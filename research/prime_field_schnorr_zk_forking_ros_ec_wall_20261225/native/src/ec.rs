//! Exact prime-field elliptic curve arithmetic `E(F_p): y^2 = x^3 + a*x + b`,
//! deterministic prime-order curve generation (exact BSGS Hasse point counting),
//! and O(1)-memory W=16 negation-map Pollard rho.

use std::collections::HashMap;

use crate::prng::SplitMix64;

#[inline]
pub fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    (s % (m as u128)) as u64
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
    (((a as u128) * (b as u128)) % (m as u128)) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut res = 1u64 % m;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mul_mod(res, base, m);
        }
        base = mul_mod(base, base, m);
        exp >>= 1;
    }
    res
}

/// Extended Euclidean modular inverse modulo `m` (`None` if `gcd(a, m) != 1`).
pub fn inv_mod(a: u64, m: u64) -> Option<u64> {
    let a = a % m;
    if a == 0 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
    let mut new_r: i128 = a as i128;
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
        t += m as i128;
    }
    Some(t as u64)
}

/// Deterministic Miller-Rabin primality test exact for all `u64`.
pub fn is_prime_u64(n: u64) -> bool {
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
    while (d & 1) == 0 {
        d >>= 1;
        s += 1;
    }
    for &a in &[2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        if a.is_multiple_of(n) {
            continue;
        }
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mul_mod(x, x, n);
            if x == n - 1 {
                composite = false;
                break;
            }
        }
        if composite {
            return false;
        }
    }
    true
}

/// Tonelli-Shanks square root modulo odd prime `p`.
pub fn sqrt_mod_prime(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if pow_mod(a, (p - 1) >> 1, p) != 1 {
        return None;
    }
    if (p & 3) == 3 {
        return Some(pow_mod(a, (p + 1) >> 2, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while pow_mod(z, (p - 1) >> 1, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(a, q, p);
    let mut r = pow_mod(a, (q + 1) >> 1, p);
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

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Infinity,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub g: Point,
    pub bits: u32,
}

impl Curve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Infinity => true,
            Point::Affine(x, y) => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                let lhs = mul_mod(y, y, self.p);
                let x2 = mul_mod(x, x, self.p);
                let x3 = mul_mod(x2, x, self.p);
                let rhs = add_mod(add_mod(x3, mul_mod(self.a, x, self.p), self.p), self.b, self.p);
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
            (Point::Infinity, q) => q,
            (p, Point::Infinity) => p,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, self.p) == 0 {
                        return Point::Infinity;
                    }
                    let num = add_mod(mul_mod(3, mul_mod(x1, x1, self.p), self.p), self.a, self.p);
                    let den = add_mod(y1, y1, self.p);
                    let lam = mul_mod(num, inv_mod(den, self.p).expect("nonzero 2y"), self.p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, self.p);
                    let den = sub_mod(x2, x1, self.p);
                    let lam = mul_mod(num, inv_mod(den, self.p).expect("x1 != x2"), self.p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn sub(&self, p1: Point, p2: Point) -> Point {
        self.add(p1, self.neg(p2))
    }

    /// Double-and-add scalar multiplication `[k]P`.
    pub fn mul(&self, mut k: u64, mut base: Point) -> Point {
        let mut acc = Point::Infinity;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    /// Exact point-count check via BSGS over Hasse interval for a candidate point `P`.
    /// Returns `Some(n)` if `n` is the unique prime order of `P` in the Hasse interval.
    fn bsgs_unique_order_in_hasse(&self, pt: Point) -> Option<u64> {
        let bound = 2 * ((self.p as f64).sqrt().ceil() as u64) + 2;
        let lo = self.p.saturating_add(1).saturating_sub(bound);
        let hi = self.p + 1 + bound;
        let width = hi - lo + 1;
        let m = ((width as f64).sqrt().ceil() as u64).max(1);

        let mut table: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 1);
        let mut cur = Point::Infinity;
        for j in 0..m {
            table.entry(self.neg(cur)).or_insert(j);
            cur = self.add(cur, pt);
        }

        let step = cur; // +[m]P, so gamma = [lo + i*m]P matches -[j]P iff [lo + i*m + j]P == O
        let mut gamma = self.mul(lo, pt);
        let mut found: Option<u64> = None;
        let giant_max = width / m + 2;
        for i in 0..=giant_max {
            if let Some(&j) = table.get(&gamma) {
                let cand = lo + i * m + j;
                if cand >= lo && cand <= hi && self.mul(cand, pt) == Point::Infinity {
                    if found.is_some() && found != Some(cand) {
                        return None; // ambiguous / small subgroup order
                    }
                    found = Some(cand);
                }
            }
            gamma = self.add(gamma, step);
        }
        found
    }

    fn random_point(&self, rng: &mut SplitMix64) -> Point {
        loop {
            let x = rng.range_u64(self.p);
            let rhs = add_mod(
                add_mod(
                    mul_mod(mul_mod(x, x, self.p), x, self.p),
                    mul_mod(self.a, x, self.p),
                    self.p,
                ),
                self.b,
                self.p,
            );
            if let Some(y) = sqrt_mod_prime(rhs, self.p) {
                let pt = Point::Affine(x, y);
                if pt != Point::Infinity {
                    return pt;
                }
            }
        }
    }
}

/// Deterministically generate a prime-order non-anomalous short-Weierstrass
/// curve `E(F_p)` with `p` having exact bit width `bits` (`2^(bits-1) < p < 2^bits`),
/// prime `#E(F_p) = N != p`, non-zero `a, b`, and verified generator `G`.
pub fn generate_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> Curve {
    assert!((10..=26).contains(&bits));
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let mut p = rng.range_in(lo, hi) | 1;
        if p >= hi {
            p = lo + 1;
        }
        while !is_prime_u64(p) {
            p += 2;
            if p >= hi {
                p = lo + 1;
            }
        }
        for _ in 0..32 {
            let a = rng.range_in(1, p);
            let b = rng.range_in(1, p);
            // Non-singular: 4 a^3 + 27 b^2 != 0 mod p
            let a3 = mul_mod(mul_mod(a, a, p), a, p);
            let b2 = mul_mod(b, b, p);
            let disc = add_mod(mul_mod(4, a3, p), mul_mod(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            let mut c = Curve {
                p,
                a,
                b,
                n: 0,
                g: Point::Infinity,
                bits,
            };
            let g = c.random_point(rng);
            if let Some(order) = c.bsgs_unique_order_in_hasse(g) {
                if order != p && is_prime_u64(order) && (order >> (bits - 1)) <= 1 {
                    // Extra independent check on a second point confirms #E(F_p) == order
                    let q_chk = c.random_point(rng);
                    if c.mul(order, q_chk) == Point::Infinity && c.mul(order, g) == Point::Infinity {
                        c.n = order;
                        c.g = g;
                        return c;
                    }
                }
            }
        }
    }
}

/// Result of a `W = 16` negation-map Pollard rho solve.
#[derive(Clone, Copy, Debug)]
pub struct RhoResult {
    pub k_rec: u64,
    pub ec_ops: u64,
    pub restarts: u64,
    pub verified: bool,
    pub walk_ram_bytes: usize,
}

/// O(1)-memory `W`-branch negation-map Pollard rho using Brent's cycle finder
/// with deterministic 2-cycle negation escape.
pub fn pollard_rho_negation(curve: &Curve, q: Point, width: usize, rng: &mut SplitMix64) -> RhoResult {
    assert!(width.is_power_of_two() && width >= 4);
    let mask = width - 1;
    let p_half = curve.p >> 1;

    let mut total_ops = 0u64;
    let mut restarts = 0u64;

    loop {
        let mut alphas = vec![0u64; width];
        let mut betas = vec![0u64; width];
        let mut steps = vec![Point::Infinity; width];
        for j in 0..width {
            let a = rng.range_in(1, curve.n);
            let b = rng.range_in(1, curve.n);
            alphas[j] = a;
            betas[j] = b;
            steps[j] = curve.add(curve.mul(a, curve.g), curve.mul(b, q));
        }

        let canonicalize = |pt: Point, a: u64, b: u64| -> (Point, u64, u64, bool) {
            match pt {
                Point::Infinity => (Point::Infinity, a, b, false),
                Point::Affine(x, y) => {
                    if y > p_half {
                        let na = if a == 0 { 0 } else { curve.n - a };
                        let nb = if b == 0 { 0 } else { curve.n - b };
                        (Point::Affine(x, curve.p - y), na, nb, true)
                    } else {
                        (pt, a, b, false)
                    }
                }
            }
        };

        let walk_step = |pt: Point, a: u64, b: u64, ops: &mut u64| -> (Point, u64, u64) {
            let j = match pt {
                Point::Infinity => 0,
                Point::Affine(x, _) => {
                    (x.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 60) as usize & mask
                }
            };
            // W=16 negation walk with 1/16 doubling branch (j == mask) to break
            // all fruitless negation-induced 2- and 4-cycles while remaining a
            // pure deterministic function of canonical x(P) with O(1) walk RAM.
            let (raw, a1, b1) = if j == mask {
                let dpt = curve.add(pt, pt);
                *ops += 1;
                (dpt, add_mod(a, a, curve.n), add_mod(b, b, curve.n))
            } else {
                let apt = curve.add(pt, steps[j]);
                *ops += 1;
                (apt, add_mod(a, alphas[j], curve.n), add_mod(b, betas[j], curve.n))
            };
            let (cp, ca, cb, was_neg) = canonicalize(raw, a1, b1);
            if was_neg && j != mask {
                if let Point::Affine(nx, _) = cp {
                    let j_next =
                        (nx.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 60) as usize & mask;
                    if j_next == j {
                        let dpt = curve.add(pt, pt);
                        *ops += 1;
                        let (cp2, ca2, cb2, _) =
                            canonicalize(dpt, add_mod(a, a, curve.n), add_mod(b, b, curve.n));
                        return (cp2, ca2, cb2);
                    }
                }
            }
            (cp, ca, cb)
        };

        let a0 = rng.range_in(1, curve.n);
        let b0 = rng.range_in(1, curve.n);
        let p0 = curve.add(curve.mul(a0, curve.g), curve.mul(b0, q));
        let (mut tort_p, mut tort_a, mut tort_b, _) = canonicalize(p0, a0, b0);
        let (mut hare_p, mut hare_a, mut hare_b) = walk_step(tort_p, tort_a, tort_b, &mut total_ops);

        let mut power = 1u64;
        let mut lam = 1u64;
        let step_cap = 20 * ((curve.n as f64).sqrt() as u64 + 64);
        let mut local_steps = 0u64;

        while tort_p != hare_p && local_steps < step_cap {
            if power == lam {
                tort_p = hare_p;
                tort_a = hare_a;
                tort_b = hare_b;
                power <<= 1;
                lam = 0;
            }
            let next = walk_step(hare_p, hare_a, hare_b, &mut total_ops);
            hare_p = next.0;
            hare_a = next.1;
            hare_b = next.2;
            lam += 1;
            local_steps += 1;
        }

        if tort_p == hare_p {
            let db = sub_mod(hare_b, tort_b, curve.n);
            if db != 0 {
                let da = sub_mod(tort_a, hare_a, curve.n);
                if let Some(inv_db) = inv_mod(db, curve.n) {
                    let k_rec = mul_mod(da, inv_db, curve.n);
                    if curve.mul(k_rec, curve.g) == q {
                        return RhoResult {
                            k_rec,
                            ec_ops: total_ops,
                            restarts,
                            verified: true,
                            // O(1) RAM: W step points + W alpha/beta + 2 walkers
                            walk_ram_bytes: (width + 2) * (std::mem::size_of::<Point>() + 16),
                        };
                    }
                }
            }
        }
        restarts += 1;
        if restarts > 64 {
            return RhoResult {
                k_rec: 0,
                ec_ops: total_ops,
                restarts,
                verified: false,
                walk_ram_bytes: (width + 2) * (std::mem::size_of::<Point>() + 16),
            };
        }
    }
}
