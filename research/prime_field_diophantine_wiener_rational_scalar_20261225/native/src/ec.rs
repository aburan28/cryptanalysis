//! Short-Weierstrass prime-field elliptic curves `E(F_p)` and prime-order curve generation.

use crate::arith::{
    SplitMix64, add_mod_u64, is_prime_u64, isqrt_u64, mod_inv_u64, mod_sqrt_prime, mul_mod_u64,
    sample_prime_bits, sub_mod_u64,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Infinity,
    Affine { x: u64, y: u64 },
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub generator: Point,
    pub bits: u32,
}

impl Curve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Infinity => true,
            Point::Affine { x, y } => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                let lhs = mul_mod_u64(y, y, self.p);
                let x2 = mul_mod_u64(x, x, self.p);
                let x3 = mul_mod_u64(x2, x, self.p);
                let ax = mul_mod_u64(self.a, x, self.p);
                let rhs = add_mod_u64(add_mod_u64(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine { x, y } => {
                let ny = if y == 0 { 0 } else { self.p - y };
                Point::Affine { x, y: ny }
            }
        }
    }

    pub fn add(&self, p1: Point, p2: Point, ops: &mut u64) -> Point {
        match (p1, p2) {
            (Point::Infinity, q) => q,
            (p, Point::Infinity) => p,
            (Point::Affine { x: x1, y: y1 }, Point::Affine { x: x2, y: y2 }) => {
                *ops += 1;
                let p = self.p;
                let lambda = if x1 == x2 {
                    if add_mod_u64(y1, y2, p) == 0 {
                        return Point::Infinity;
                    }
                    let x1_sq = mul_mod_u64(x1, x1, p);
                    let num = add_mod_u64(mul_mod_u64(3, x1_sq, p), self.a, p);
                    let den = add_mod_u64(y1, y1, p);
                    let Some(inv) = mod_inv_u64(den, p) else {
                        return Point::Infinity;
                    };
                    mul_mod_u64(num, inv, p)
                } else {
                    let num = sub_mod_u64(y2, y1, p);
                    let den = sub_mod_u64(x2, x1, p);
                    let Some(inv) = mod_inv_u64(den, p) else {
                        return Point::Infinity;
                    };
                    mul_mod_u64(num, inv, p)
                };
                let lam2 = mul_mod_u64(lambda, lambda, p);
                let x3 = sub_mod_u64(sub_mod_u64(lam2, x1, p), x2, p);
                let y3 = sub_mod_u64(mul_mod_u64(lambda, sub_mod_u64(x1, x3, p), p), y1, p);
                Point::Affine { x: x3, y: y3 }
            }
        }
    }

    pub fn double(&self, pt: Point, ops: &mut u64) -> Point {
        self.add(pt, pt, ops)
    }

    pub fn mul(&self, mut k: u64, mut base: Point, ops: &mut u64) -> Point {
        let mut acc = Point::Infinity;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base, ops);
            }
            k >>= 1;
            if k > 0 {
                base = self.double(base, ops);
            }
        }
        acc
    }

    pub fn sample_point(&self, rng: &mut SplitMix64) -> Point {
        let p = self.p;
        loop {
            let x = rng.gen_range_u64(p);
            let x2 = mul_mod_u64(x, x, p);
            let x3 = mul_mod_u64(x2, x, p);
            let rhs = add_mod_u64(add_mod_u64(x3, mul_mod_u64(self.a, x, p), p), self.b, p);
            if let Some(mut y) = mod_sqrt_prime(rhs, p) {
                if (rng.next_u64() & 1) == 1 && y != 0 {
                    y = p - y;
                }
                return Point::Affine { x, y };
            }
        }
    }
}

/// Fast open-addressed hash table mapping `x -> index` for Hasse-interval BSGS.
struct SmallXMap {
    keys: Vec<u64>,
    vals: Vec<u32>,
    mask: usize,
}

impl SmallXMap {
    fn new(expected: usize) -> Self {
        let cap = (expected.saturating_mul(2)).max(16).next_power_of_two();
        Self {
            keys: vec![u64::MAX; cap],
            vals: vec![0; cap],
            mask: cap - 1,
        }
    }

    #[inline]
    fn slot(key: u64, mask: usize) -> usize {
        ((key.wrapping_mul(0x9e37_79b9_7f4a_7c15)) >> 32) as usize & mask
    }

    fn insert(&mut self, key: u64, val: u32) {
        let mut idx = Self::slot(key, self.mask);
        loop {
            let k = self.keys[idx];
            if k == u64::MAX {
                self.keys[idx] = key;
                self.vals[idx] = val;
                return;
            }
            if k == key {
                return;
            }
            idx = (idx + 1) & self.mask;
        }
    }

    fn get(&self, key: u64) -> Option<u32> {
        let mut idx = Self::slot(key, self.mask);
        loop {
            let k = self.keys[idx];
            if k == key {
                return Some(self.vals[idx]);
            }
            if k == u64::MAX {
                return None;
            }
            idx = (idx + 1) & self.mask;
        }
    }
}

/// Search Hasse's interval `[p + 1 - 2*sqrt(p), p + 1 + 2*sqrt(p)]` for a prime order `N`
/// satisfying `[N]G = O` (and `N != p`). By Hasse + Mestre's theorem (valid for all `p > 37`),
/// any such prime `N` is provably equal to `#E(F_p)`.
fn find_prime_order_hasse(curve: &Curve, g: Point) -> Option<u64> {
    let p = curve.p;
    assert!(p > 64);
    let two_sqrt_p = 2 * isqrt_u64(p) + 2;
    let m = isqrt_u64(two_sqrt_p) + 1;
    let mut ops = 0u64;

    let mut baby = SmallXMap::new((m as usize) + 2);
    let mut cur = Point::Infinity;
    for j in 0..=m {
        if let Point::Affine { x, .. } = cur {
            baby.insert(x, j as u32);
        }
        cur = curve.add(cur, g, &mut ops);
    }

    let step = curve.mul(2 * m, g, &mut ops);
    let neg_step = curve.neg(step);
    let m0 = curve.mul(p + 1, g, &mut ops);

    let max_i = two_sqrt_p / (2 * m) + 2;
    let mut pos_cur = m0;
    let mut neg_cur = m0;

    let check_candidate = |cand: i128, ops: &mut u64| -> Option<u64> {
        if cand <= 0 {
            return None;
        }
        let n = cand as u64;
        if n == p {
            return None;
        }
        let lo = (p + 1).saturating_sub(two_sqrt_p);
        let hi = (p + 1).saturating_add(two_sqrt_p);
        if n < lo || n > hi || !is_prime_u64(n) {
            return None;
        }
        if curve.mul(n, g, ops) == Point::Infinity {
            return Some(n);
        }
        None
    };

    for i in 0..=max_i {
        let base_shift = (2 * i * m) as i128;
        // Check pos_cur = [p + 1 + 2*i*m]G
        match pos_cur {
            Point::Infinity => {
                if let Some(n) = check_candidate((p as i128 + 1) + base_shift, &mut ops) {
                    return Some(n);
                }
            }
            Point::Affine { x, .. } => {
                if let Some(j) = baby.get(x) {
                    let j128 = j as i128;
                    if let Some(n) =
                        check_candidate((p as i128 + 1) + base_shift + j128, &mut ops)
                    {
                        return Some(n);
                    }
                    if let Some(n) =
                        check_candidate((p as i128 + 1) + base_shift - j128, &mut ops)
                    {
                        return Some(n);
                    }
                }
            }
        }
        // Check neg_cur = [p + 1 - 2*i*m]G
        if i > 0 {
            match neg_cur {
                Point::Infinity => {
                    if let Some(n) = check_candidate((p as i128 + 1) - base_shift, &mut ops) {
                        return Some(n);
                    }
                }
                Point::Affine { x, .. } => {
                    if let Some(j) = baby.get(x) {
                        let j128 = j as i128;
                        if let Some(n) =
                            check_candidate((p as i128 + 1) - base_shift + j128, &mut ops)
                        {
                            return Some(n);
                        }
                        if let Some(n) =
                            check_candidate((p as i128 + 1) - base_shift - j128, &mut ops)
                        {
                            return Some(n);
                        }
                    }
                }
            }
        }
        pos_cur = curve.add(pos_cur, step, &mut ops);
        neg_cur = curve.add(neg_cur, neg_step, &mut ops);
    }
    None
}

/// Generate a non-anomalous, non-special-`j` (`a != 0, b != 0`), verified prime-order `E(F_p)`.
pub fn generate_prime_order_curve(rng: &mut SplitMix64, bits: u32) -> Curve {
    loop {
        let p = sample_prime_bits(rng, bits);
        for _ in 0..48 {
            let a = rng.gen_inclusive_u64(1, p - 1);
            let b = rng.gen_inclusive_u64(1, p - 1);
            let a3 = mul_mod_u64(mul_mod_u64(a, a, p), a, p);
            let b2 = mul_mod_u64(b, b, p);
            let disc = add_mod_u64(mul_mod_u64(4, a3, p), mul_mod_u64(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            let tmp = Curve {
                p,
                a,
                b,
                order: 0,
                generator: Point::Infinity,
                bits,
            };
            let g = tmp.sample_point(rng);
            if let Some(order) = find_prime_order_hasse(&tmp, g) {
                // Belt-and-suspenders check on an independent second point.
                let p2 = tmp.sample_point(rng);
                let mut ops = 0u64;
                if tmp.mul(order, p2, &mut ops) == Point::Infinity {
                    let c = Curve {
                        p,
                        a,
                        b,
                        order,
                        generator: g,
                        bits,
                    };
                    debug_assert!(c.is_on_curve(g));
                    return c;
                }
            }
        }
    }
}
