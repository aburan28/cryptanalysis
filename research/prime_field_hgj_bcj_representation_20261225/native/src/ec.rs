#![forbid(unsafe_code)]

use crate::prng::SplitMix64;
use std::collections::HashMap;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Infinity,
    Affine(u64, u64),
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub prime_subgroup_order: u64,
    pub bits: u32,
    pub family: String,
    pub generator: Point,
}

#[inline]
pub fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    ((u128::from(a) + u128::from(b)) % u128::from(m)) as u64
}

#[inline]
pub fn sub_mod(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(m)) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut acc = 1u64 % m;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mul_mod(acc, base, m);
        }
        base = mul_mod(base, base, m);
        exp >>= 1;
    }
    acc
}

pub fn inv_mod(a: u64, m: u64) -> Option<u64> {
    if m == 0 || a.is_multiple_of(m) {
        return None;
    }
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (i128::from(m), i128::from(a % m));
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    if r != 1 {
        return None;
    }
    if t < 0 {
        t += i128::from(m);
    }
    Some(t as u64)
}

pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &p in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    'witness: for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if a >= n {
            continue;
        }
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mul_mod(x, x, n);
            if x == n - 1 {
                continue 'witness;
            }
        }
        return false;
    }
    true
}

pub fn legendre_symbol(a: u64, p: u64) -> i8 {
    let x = a % p;
    if x == 0 {
        return 0;
    }
    let r = pow_mod(x, (p - 1) / 2, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

pub fn sqrt_mod(a: u64, p: u64) -> Option<u64> {
    let x = a % p;
    if x == 0 {
        return Some(0);
    }
    if legendre_symbol(x, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(x, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q & 1 == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while legendre_symbol(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(x, q, p);
    let mut r = pow_mod(x, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mul_mod(t, t, p);
        while tt != 1 {
            tt = mul_mod(tt, tt, p);
            i += 1;
        }
        let b = pow_mod(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_mod(b, b, p);
        t = mul_mod(t, c, p);
        r = mul_mod(r, b, p);
    }
    Some(r)
}

impl Curve {
    #[cfg(test)]
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Infinity => true,
            Point::Affine(x, y) => {
                let lhs = mul_mod(y, y, self.p);
                let x2 = mul_mod(x, x, self.p);
                let x3 = mul_mod(x2, x, self.p);
                let ax = mul_mod(self.a, x, self.p);
                let rhs = add_mod(add_mod(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine(x, y) => {
                if y == 0 {
                    Point::Affine(x, 0)
                } else {
                    Point::Affine(x, self.p - y)
                }
            }
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Infinity, q) | (q, Point::Infinity) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, self.p) == 0 {
                        return Point::Infinity;
                    }
                    let num = add_mod(mul_mod(3, mul_mod(x1, x1, self.p), self.p), self.a, self.p);
                    let den = add_mod(y1, y1, self.p);
                    let Some(inv) = inv_mod(den, self.p) else {
                        return Point::Infinity;
                    };
                    let lam = mul_mod(num, inv, self.p);
                    let x3 = sub_mod(mul_mod(lam, lam, self.p), add_mod(x1, x1, self.p), self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, self.p);
                    let den = sub_mod(x2, x1, self.p);
                    let Some(inv) = inv_mod(den, self.p) else {
                        return Point::Infinity;
                    };
                    let lam = mul_mod(num, inv, self.p);
                    let x3 = sub_mod(mul_mod(lam, lam, self.p), add_mod(x1, x2, self.p), self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn sub(&self, p1: Point, p2: Point) -> Point {
        self.add(p1, self.neg(p2))
    }

    pub fn mul(&self, mut k: u64, mut base: Point) -> Point {
        let mut acc = Point::Infinity;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> Point {
        for _ in 0..10_000 {
            let x = rng.gen_range(self.p);
            let x2 = mul_mod(x, x, self.p);
            let x3 = mul_mod(x2, x, self.p);
            let rhs = add_mod(add_mod(x3, mul_mod(self.a, x, self.p), self.p), self.b, self.p);
            if let Some(y) = sqrt_mod(rhs, self.p) {
                let pt = if rng.next_u64() & 1 == 0 {
                    Point::Affine(x, y)
                } else {
                    Point::Affine(x, if y == 0 { 0 } else { self.p - y })
                };
                if pt != Point::Infinity {
                    return pt;
                }
            }
        }
        Point::Infinity
    }
}

fn is_nonsingular(p: u64, a: u64, b: u64) -> bool {
    let a3 = mul_mod(mul_mod(a, a, p), a, p);
    let b2 = mul_mod(b, b, p);
    let disc = add_mod(mul_mod(4, a3, p), mul_mod(27, b2, p), p);
    disc != 0
}

/// Find all integers k in Hasse interval [p+1-2*sqrt(p), p+1+2*sqrt(p)] with [k]pt == Infinity.
fn hasse_annihilators(curve: &Curve, pt: Point) -> Vec<u64> {
    let p = curve.p;
    let bound = (2.0 * (p as f64).sqrt()).ceil() as u64 + 1;
    let lo = (p + 1).saturating_sub(bound);
    let hi = p + 1 + bound;
    let width = hi - lo;
    let m = ((width as f64).sqrt().ceil() as u64).max(1);

    let mut baby: HashMap<Point, Vec<u64>> = HashMap::with_capacity(m as usize + 2);
    let mut cur = Point::Infinity;
    for j in 0..m {
        baby.entry(curve.neg(cur)).or_default().push(j);
        cur = curve.add(cur, pt);
    }
    let step = cur; // +[m]pt
    let mut gamma = curve.mul(lo, pt);
    let mut hits = Vec::new();
    let max_i = width / m + 2;
    for i in 0..=max_i {
        if let Some(js) = baby.get(&gamma) {
            for &j in js {
                let k = lo + i * m + j;
                if k >= lo && k <= hi && curve.mul(k, pt) == Point::Infinity {
                    hits.push(k);
                }
            }
        }
        gamma = curve.add(gamma, step);
    }
    hits.sort_unstable();
    hits.dedup();
    hits
}

/// Deterministically generate a strictly prime-order curve E(F_p) of bit-length `bits`.
pub fn generate_prime_order_curve(
    bits: u32,
    family: &str,
    rng: &mut SplitMix64,
    used_primes: &mut Vec<u64>,
) -> Curve {
    assert!((10..=26).contains(&bits));
    let lo_p = (1u64 << (bits - 1)) + 1;
    let hi_p = (1u64 << bits) - 1;
    let span = hi_p - lo_p;

    for _attempt in 0..200_000 {
        let mut p = lo_p + rng.gen_range(span);
        p |= 1;
        if family == "j0" && p % 3 != 1 {
            continue;
        }
        if !is_prime(p) || used_primes.contains(&p) {
            continue;
        }
        let (a, b) = if family == "j0" {
            let bv = 1 + rng.gen_range(p - 1);
            (0, bv)
        } else {
            let av = 1 + rng.gen_range(p - 1);
            let bv = 1 + rng.gen_range(p - 1);
            (av, bv)
        };
        if !is_nonsingular(p, a, b) {
            continue;
        }
        let mut curve = Curve {
            p,
            a,
            b,
            order: 0,
            prime_subgroup_order: 0,
            bits,
            family: family.to_string(),
            generator: Point::Infinity,
        };
        let pt = curve.random_point(rng);
        if pt == Point::Infinity {
            continue;
        }
        let cands = hasse_annihilators(&curve, pt);
        if cands.len() != 1 {
            continue;
        }
        let n = cands[0];
        if n < (1u64 << (bits - 1)) || n >= (1u64 << bits) || !is_prime(n) {
            continue;
        }
        // Double-check against a second independent point and verify ord(pt) == n.
        let pt2 = curve.random_point(rng);
        if curve.mul(n, pt2) != Point::Infinity {
            continue;
        }
        curve.order = n;
        curve.prime_subgroup_order = n;
        curve.generator = pt;
        used_primes.push(p);
        return curve;
    }
    panic!("failed to generate prime-order curve ({bits}b, {family})");
}

/// Deterministically generate a cyclic smooth-cofactor curve E(F_p) with
/// #E(F_p) = cofactor * N_0, where N_0 is a prime of `n0_bits` bits and `generator`
/// has exact full order cofactor * N_0 (cofactor is a power of 2 in {16, 32, 64, 128}).
pub fn generate_smooth_cofactor_curve(
    cofactor: u64,
    n0_bits: u32,
    rng: &mut SplitMix64,
    used_primes: &mut Vec<u64>,
) -> Curve {
    assert!(cofactor.is_power_of_two() && cofactor >= 2);
    let target_lo = cofactor * (1u64 << (n0_bits - 1));
    let target_hi = cofactor * (1u64 << n0_bits);
    let span = target_hi - target_lo;

    for _attempt in 0..400_000 {
        let mut p = target_lo + rng.gen_range(span);
        p |= 1;
        if !is_prime(p) || used_primes.contains(&p) {
            continue;
        }
        let a = 1 + rng.gen_range(p - 1);
        let b = 1 + rng.gen_range(p - 1);
        if !is_nonsingular(p, a, b) {
            continue;
        }
        let mut curve = Curve {
            p,
            a,
            b,
            order: 0,
            prime_subgroup_order: 0,
            bits: 64 - p.leading_zeros(),
            family: format!("smooth_M{cofactor}"),
            generator: Point::Infinity,
        };
        let pt = curve.random_point(rng);
        if pt == Point::Infinity {
            continue;
        }
        let cands = hasse_annihilators(&curve, pt);
        if cands.len() != 1 {
            continue;
        }
        let full_order = cands[0];
        if !full_order.is_multiple_of(cofactor) {
            continue;
        }
        let n0 = full_order / cofactor;
        if n0 < (1u64 << (n0_bits - 1)) || n0 >= (1u64 << n0_bits) || !is_prime(n0) {
            continue;
        }
        // Verify exact full order of `pt`: [full_order]pt = O, [full_order/2]pt != O, [cofactor]pt != O.
        if curve.mul(full_order, pt) != Point::Infinity {
            continue;
        }
        if curve.mul(full_order / 2, pt) == Point::Infinity {
            continue;
        }
        if curve.mul(cofactor, pt) == Point::Infinity {
            continue;
        }
        if curve.mul(n0, pt) == Point::Infinity {
            continue;
        }
        // Verify a second independent point is also annihilated by full_order.
        let pt2 = curve.random_point(rng);
        if curve.mul(full_order, pt2) != Point::Infinity {
            continue;
        }
        curve.order = full_order;
        curve.prime_subgroup_order = n0;
        curve.generator = pt;
        used_primes.push(p);
        return curve;
    }
    panic!("failed to generate smooth-cofactor curve M={cofactor}");
}
