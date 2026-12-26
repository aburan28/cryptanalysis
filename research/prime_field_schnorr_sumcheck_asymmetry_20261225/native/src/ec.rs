//! Exact prime-field F_p arithmetic, Short Weierstrass E(F_p) curve group,
//! deterministic prime-order curve generation, and exact fmul_eq accounting.

use crate::prng::SplitMix64;
use std::collections::HashMap;

pub const INV_FMUL_EQ: u64 = 10;

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub fmul: u64,
    pub finv: u64,
    pub ec_add: u64,
    pub ec_dbl: u64,
}

impl OpCounter {
    #[inline]
    pub fn fmul_eq(&self) -> u64 {
        self.fmul + self.finv * INV_FMUL_EQ
    }

    #[inline]
    pub fn add_counter(&mut self, other: OpCounter) {
        self.fmul += other.fmul;
        self.finv += other.finv;
        self.ec_add += other.ec_add;
        self.ec_dbl += other.ec_dbl;
    }
}

#[inline]
pub fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    if s >= m as u128 {
        (s - m as u128) as u64
    } else {
        s as u64
    }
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

/// Extended Euclidean modular inverse; returns `None` iff `gcd(a, m) != 1`.
pub fn inv_mod(a: u64, m: u64) -> Option<u64> {
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
    let mut new_r: i128 = (a % m) as i128;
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

/// Deterministic Miller–Rabin primality test exact for all 64-bit unsigned integers.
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
    while d.is_multiple_of(2) {
        d /= 2;
        s += 1;
    }
    for &a in &[2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        if a % n == 0 {
            continue;
        }
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut witness = true;
        for _ in 1..s {
            x = mul_mod(x, x, n);
            if x == n - 1 {
                witness = false;
                break;
            }
        }
        if witness {
            return false;
        }
    }
    true
}

/// Legendre symbol `(a / p)` in `{-1, 0, 1}` for odd prime `p`.
pub fn legendre(a: u64, p: u64) -> i64 {
    let r = a % p;
    if r == 0 {
        return 0;
    }
    let e = pow_mod(r, (p - 1) / 2, p);
    if e == 1 {
        1
    } else {
        -1
    }
}

/// Tonelli–Shanks square root modulo odd prime `p`.
pub fn sqrt_mod(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while legendre(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(n, q, p);
    let mut r = pow_mod(n, q.div_ceil(2), p);
    loop {
        if t == 1 {
            return Some(r);
        }
        let mut i = 1u32;
        let mut t2i = mul_mod(t, t, p);
        while t2i != 1 {
            t2i = mul_mod(t2i, t2i, p);
            i += 1;
        }
        let b = pow_mod(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_mod(b, b, p);
        t = mul_mod(t, c, p);
        r = mul_mod(r, b, p);
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub id: String,
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub g: Point,
}

impl Curve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => {
                let lhs = mul_mod(y, y, self.p);
                let x2 = mul_mod(x, x, self.p);
                let x3 = mul_mod(x2, x, self.p);
                let ax = mul_mod(self.a, x, self.p);
                let rhs = add_mod(add_mod(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    #[inline]
    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => {
                if y == 0 {
                    Point::Aff(x, 0)
                } else {
                    Point::Aff(x, self.p - y)
                }
            }
        }
    }

    /// Affine point addition with exact `OpCounter` accounting.
    #[inline]
    pub fn add_counted(&self, p1: Point, p2: Point, ops: &mut OpCounter) -> Point {
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    // Point doubling: lambda = (3*x1^2 + a) / (2*y1)
                    // Costs: x1^2 (1), 3*x1^2 (0/add), inv(2*y1) (10), lambda*num (1), lam^2 (1), lam*(x1-x3) (1) -> 3 fmul + 1 finv
                    let x1_sq = mul_mod(x1, x1, self.p);
                    let three_x1_sq = add_mod(add_mod(x1_sq, x1_sq, self.p), x1_sq, self.p);
                    let num = add_mod(three_x1_sq, self.a, self.p);
                    let den = add_mod(y1, y1, self.p);
                    let inv_den = inv_mod(den, self.p).expect("prime field inversion");
                    let lam = mul_mod(num, inv_den, self.p);
                    let lam_sq = mul_mod(lam, lam, self.p);
                    let two_x1 = add_mod(x1, x1, self.p);
                    let x3 = sub_mod(lam_sq, two_x1, self.p);
                    let dx = sub_mod(x1, x3, self.p);
                    let y3 = sub_mod(mul_mod(lam, dx, self.p), y1, self.p);
                    ops.fmul += 4;
                    ops.finv += 1;
                    ops.ec_dbl += 1;
                    Point::Aff(x3, y3)
                } else {
                    // Point addition: lambda = (y2 - y1) / (x2 - x1)
                    // Costs: inv(dx) (10), lam = dy*inv (1), lam^2 (1), lam*(x1-x3) (1) -> 3 fmul + 1 finv
                    let dy = sub_mod(y2, y1, self.p);
                    let dx = sub_mod(x2, x1, self.p);
                    let inv_dx = inv_mod(dx, self.p).expect("prime field inversion");
                    let lam = mul_mod(dy, inv_dx, self.p);
                    let lam_sq = mul_mod(lam, lam, self.p);
                    let x3 = sub_mod(sub_mod(lam_sq, x1, self.p), x2, self.p);
                    let x1_x3 = sub_mod(x1, x3, self.p);
                    let y3 = sub_mod(mul_mod(lam, x1_x3, self.p), y1, self.p);
                    ops.fmul += 3;
                    ops.finv += 1;
                    ops.ec_add += 1;
                    Point::Aff(x3, y3)
                }
            }
        }
    }

    #[inline]
    pub fn add(&self, p1: Point, p2: Point) -> Point {
        let mut dummy = OpCounter::default();
        self.add_counted(p1, p2, &mut dummy)
    }

    pub fn scalar_mul_counted(&self, mut k: u64, base: Point, ops: &mut OpCounter) -> Point {
        k %= self.n;
        let mut acc = Point::Inf;
        let mut cur = base;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_counted(acc, cur, ops);
            }
            k >>= 1;
            if k > 0 {
                cur = self.add_counted(cur, cur, ops);
            }
        }
        acc
    }

    pub fn scalar_mul(&self, k: u64, base: Point) -> Point {
        let mut dummy = OpCounter::default();
        self.scalar_mul_counted(k, base, &mut dummy)
    }

    /// Raw scalar multiplication without reducing modulo `self.n` (used during order discovery).
    fn scalar_mul_raw(p: u64, a: u64, b: u64, mut k: u64, base: Point) -> Point {
        let tmp = Curve {
            id: String::new(),
            bits: 0,
            p,
            a,
            b,
            n: u64::MAX,
            g: Point::Inf,
        };
        let mut acc = Point::Inf;
        let mut cur = base;
        while k > 0 {
            if k & 1 == 1 {
                acc = tmp.add(acc, cur);
            }
            k >>= 1;
            if k > 0 {
                cur = tmp.add(cur, cur);
            }
        }
        acc
    }

    /// Exact point count `#E(F_p)` by summing Legendre symbols (fast for `p < 2^19`).
    fn count_points_exact(p: u64, a: u64, b: u64) -> u64 {
        let mut acc: i64 = (p as i64) + 1;
        for x in 0..p {
            let x2 = mul_mod(x, x, p);
            let x3 = mul_mod(x2, x, p);
            let ax = mul_mod(a, x, p);
            let rhs = add_mod(add_mod(x3, ax, p), b, p);
            acc += legendre(rhs, p);
        }
        acc as u64
    }

    /// Find prime order `n` in the Hasse interval via BSGS on a random point (for `20b..24b`).
    fn find_prime_order_bsgs(p: u64, a: u64, b: u64, pt: Point) -> Option<u64> {
        let tmp = Curve {
            id: String::new(),
            bits: 0,
            p,
            a,
            b,
            n: u64::MAX,
            g: pt,
        };
        let two_sqrt = ((2.0 * (p as f64).sqrt()).ceil() as u64) + 2;
        let lo = (p + 1).saturating_sub(two_sqrt);
        let hi = p + 1 + two_sqrt;
        let span = hi - lo + 1;
        let m = ((span as f64).sqrt().ceil() as u64) + 1;

        // Baby steps: j -> [j]P for j = 0..m
        let mut table: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 1);
        let mut cur = Point::Inf;
        for j in 0..m {
            table.entry(cur).or_insert(j);
            cur = tmp.add(cur, pt);
        }
        let neg_m_pt = tmp.neg(cur); // -[m]P

        // Giant steps starting at [lo]P: [lo + i*m]P == -[j]P => [lo + i*m + j]P == O
        // Equivalently [lo]P + i*[m]P == [0]P -> check [lo]P - j*P? Simpler:
        // [lo + i*m]P + [j]P == O  <=>  [j]P == -[lo + i*m]P
        let mut gamma = Self::scalar_mul_raw(p, a, b, lo, pt);
        let mut hits = Vec::new();
        for i in 0..=m {
            let neg_gamma = tmp.neg(gamma);
            if let Some(&j) = table.get(&neg_gamma) {
                let cand = lo + i * m + j;
                if cand >= lo && cand <= hi {
                    hits.push(cand);
                }
            }
            gamma = tmp.add(gamma, cur); // cur == [m]P
            if hits.len() > 2 {
                break;
            }
        }
        let _ = neg_m_pt;
        if hits.len() != 1 {
            return None;
        }
        let n = hits[0];
        if n == p || !is_prime_u64(n) {
            return None;
        }
        // Double-check [n]P == O
        if Self::scalar_mul_raw(p, a, b, n, pt) != Point::Inf {
            return None;
        }
        // For prime n > 4*sqrt(p) in Hasse interval, n is the unique multiple of ord(P) = n,
        // hence #E(F_p) = n is provably prime!
        if n <= 2 * two_sqrt {
            return None;
        }
        Some(n)
    }

    fn sample_point(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<Point> {
        for _ in 0..64 {
            let x = rng.gen_range(p);
            let x2 = mul_mod(x, x, p);
            let x3 = mul_mod(x2, x, p);
            let ax = mul_mod(a, x, p);
            let rhs = add_mod(add_mod(x3, ax, p), b, p);
            if let Some(y) = sqrt_mod(rhs, p) {
                if y != 0 {
                    return Some(Point::Aff(x, y));
                }
            }
        }
        None
    }

    /// Generate a deterministic non-anomalous prime-order curve of `bits`-bit prime `p`.
    pub fn generate_prime_order(id: String, bits: u32, rng: &mut SplitMix64) -> Self {
        let lo = (1u64 << (bits - 1)) | 1;
        let hi = (1u64 << bits) - 1;
        loop {
            let mut p = lo + (rng.gen_range((hi - lo) / 2) * 2);
            if p.is_multiple_of(2) {
                p |= 1;
            }
            if p < lo || p > hi || !is_prime_u64(p) {
                continue;
            }
            for _ in 0..24 {
                let a = rng.gen_nonzero(p);
                let b = rng.gen_nonzero(p);
                let a3 = mul_mod(mul_mod(a, a, p), a, p);
                let b2 = mul_mod(b, b, p);
                let disc = add_mod(mul_mod(4, a3, p), mul_mod(27, b2, p), p);
                if disc == 0 {
                    continue;
                }
                let pt = match Self::sample_point(p, a, b, rng) {
                    Some(pt) => pt,
                    None => continue,
                };
                let n_opt = if bits <= 18 {
                    let n = Self::count_points_exact(p, a, b);
                    if n != p && is_prime_u64(n) {
                        Some(n)
                    } else {
                        None
                    }
                } else {
                    Self::find_prime_order_bsgs(p, a, b, pt)
                };
                if let Some(n) = n_opt {
                    let c = Curve {
                        id: id.clone(),
                        bits,
                        p,
                        a,
                        b,
                        n,
                        g: pt,
                    };
                    if c.is_on_curve(pt) && c.scalar_mul(n, pt) == Point::Inf {
                        return c;
                    }
                }
            }
        }
    }
}
