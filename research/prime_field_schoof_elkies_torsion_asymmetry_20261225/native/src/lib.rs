#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::time::Instant;

// ---------------------------------------------------------------------------
// Deterministic SplitMix64 PRNG ("splitmix64-v1")
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    pub fn gen_range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Counted Prime-Field & Number-Theoretic Arithmetic
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, Default)]
pub struct CostCounter {
    pub fmul: u64,
    pub finv: u64,
}

impl CostCounter {
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }
}

#[inline]
pub fn add_mod(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p {
        s - p
    } else {
        s
    }
}

#[inline]
pub fn sub_mod(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + p - b
    }
}

#[inline]
pub fn neg_mod(a: u64, p: u64) -> u64 {
    if a == 0 {
        0
    } else {
        p - a
    }
}

#[inline]
pub fn mul_mod_raw(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % (p as u128)) as u64
}

#[inline]
pub fn mul_mod(a: u64, b: u64, p: u64, c: &mut CostCounter) -> u64 {
    c.fmul += 1;
    mul_mod_raw(a, b, p)
}

pub fn pow_mod_raw(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mul_mod_raw(acc, base, p);
        }
        base = mul_mod_raw(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn pow_mod(mut base: u64, mut exp: u64, p: u64, c: &mut CostCounter) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mul_mod(acc, base, p, c);
        }
        if exp > 1 {
            base = mul_mod(base, base, p, c);
        }
        exp >>= 1;
    }
    acc
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn inv_mod_general(a: u64, m: u64) -> Option<u64> {
    if m <= 1 {
        return None;
    }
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

#[inline]
pub fn inv_mod(a: u64, p: u64, c: &mut CostCounter) -> u64 {
    c.finv += 1;
    inv_mod_general(a, p).expect("nonzero element in prime field must be invertible")
}

pub fn legendre_raw(a: u64, p: u64) -> i8 {
    let r = a % p;
    if r == 0 {
        return 0;
    }
    let v = pow_mod_raw(r, (p - 1) / 2, p);
    if v == 1 {
        1
    } else {
        -1
    }
}

pub fn sqrt_mod_raw(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(a);
    }
    if legendre_raw(a, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod_raw(a, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q & 1 == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while legendre_raw(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod_raw(z, q, p);
    let mut t = pow_mod_raw(a, q, p);
    let mut r = pow_mod_raw(a, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mul_mod_raw(t, t, p);
        while tt != 1 {
            tt = mul_mod_raw(tt, tt, p);
            i += 1;
        }
        let b = pow_mod_raw(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_mod_raw(b, b, p);
        t = mul_mod_raw(t, c, p);
        r = mul_mod_raw(r, b, p);
    }
    Some(r)
}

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
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    for &a in &[2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        let a_mod = a % n;
        if a_mod == 0 {
            continue;
        }
        let mut x = pow_mod_raw(a_mod, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut comp = true;
        for _ in 1..s {
            x = mul_mod_raw(x, x, n);
            if x == n - 1 {
                comp = false;
                break;
            }
        }
        if comp {
            return false;
        }
    }
    true
}

pub fn isqrt_u64(n: u64) -> u64 {
    if n < 2 {
        return n;
    }
    let mut x = (n as f64).sqrt() as u64;
    while (x + 1).saturating_mul(x + 1) <= n {
        x += 1;
    }
    while x.saturating_mul(x) > n {
        x -= 1;
    }
    x
}

pub fn factor_small_u64(mut n: u64) -> Vec<u64> {
    let mut primes = Vec::new();
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            primes.push(d);
            while n.is_multiple_of(d) {
                n /= d;
            }
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if n > 1 {
        primes.push(n);
    }
    primes
}

pub fn crt_pair(r1: u64, m1: u64, r2: u64, m2: u64) -> (u64, u64) {
    let inv = inv_mod_general(m1 % m2, m2).expect("CRT moduli must be coprime");
    let diff = sub_mod(r2 % m2, r1 % m2, m2);
    let k = mul_mod_raw(diff, inv, m2);
    let m = m1 * m2;
    ((r1 + m1 * k) % m, m)
}

// ---------------------------------------------------------------------------
// Short-Weierstrass Elliptic Curve E: y^2 = x^3 + a*x + b over F_p
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl Curve {
    pub fn is_nonsingular(&self) -> bool {
        let p = self.p;
        let a3 = mul_mod_raw(mul_mod_raw(self.a, self.a, p), self.a, p);
        let b2 = mul_mod_raw(self.b, self.b, p);
        let disc = add_mod(mul_mod_raw(4 % p, a3, p), mul_mod_raw(27 % p, b2, p), p);
        disc != 0
    }

    #[inline]
    pub fn rhs(&self, x: u64) -> u64 {
        let p = self.p;
        let x2 = mul_mod_raw(x, x, p);
        let x3 = mul_mod_raw(x2, x, p);
        let ax = mul_mod_raw(self.a, x, p);
        add_mod(add_mod(x3, ax, p), self.b, p)
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => mul_mod_raw(y, y, self.p) == self.rhs(x),
        }
    }

    #[inline]
    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => Point::Aff(x, neg_mod(y, self.p)),
        }
    }

    pub fn add(&self, p1: Point, p2: Point, c: &mut CostCounter) -> Point {
        let p = self.p;
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, p) == 0 {
                        return Point::Inf;
                    }
                    // Point doubling
                    let x1_sq = mul_mod(x1, x1, p, c);
                    let num = add_mod(add_mod(x1_sq, add_mod(x1_sq, x1_sq, p), p), self.a, p);
                    let den = add_mod(y1, y1, p);
                    let inv_den = inv_mod(den, p, c);
                    let lam = mul_mod(num, inv_den, p, c);
                    let lam2 = mul_mod(lam, lam, p, c);
                    let x3 = sub_mod(sub_mod(lam2, x1, p), x1, p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p, c), y1, p);
                    Point::Aff(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, p);
                    let den = sub_mod(x2, x1, p);
                    let inv_den = inv_mod(den, p, c);
                    let lam = mul_mod(num, inv_den, p, c);
                    let lam2 = mul_mod(lam, lam, p, c);
                    let x3 = sub_mod(sub_mod(lam2, x1, p), x2, p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p, c), y1, p);
                    Point::Aff(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, pt: Point, mut k: u64, c: &mut CostCounter) -> Point {
        let mut acc = Point::Inf;
        let mut base = pt;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base, c);
            }
            if k > 1 {
                base = self.add(base, base, c);
            }
            k >>= 1;
        }
        acc
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> Point {
        loop {
            let x = rng.gen_range(self.p);
            let rhs = self.rhs(x);
            if let Some(y) = sqrt_mod_raw(rhs, self.p) {
                if y != 0 {
                    let y = if rng.next_u64() & 1 == 0 {
                        y
                    } else {
                        neg_mod(y, self.p)
                    };
                    return Point::Aff(x, y);
                }
            }
        }
    }

    pub fn exact_order_legendre(&self) -> u64 {
        let mut sum: i64 = (self.p as i64) + 1;
        for x in 0..self.p {
            sum += legendre_raw(self.rhs(x), self.p) as i64;
        }
        sum as u64
    }

    /// Exact group order via Mestre BSGS over the Hasse interval [p+1-2*sqrt(p), p+1+2*sqrt(p)].
    pub fn exact_order_bsgs(&self, rng: &mut SplitMix64) -> u64 {
        if self.p <= 8192 {
            return self.exact_order_legendre();
        }
        let p = self.p;
        let bound = 2 * isqrt_u64(p) + 2;
        let lo = (p + 1).saturating_sub(bound);
        let hi = p + 1 + bound;

        // Pick a non-square d for the quadratic twist E^t: y^2 = x^3 + a*d^2*x + b*d^3
        let mut d = 2u64;
        while legendre_raw(d, p) != -1 {
            d += 1;
        }
        let d2 = mul_mod_raw(d, d, p);
        let d3 = mul_mod_raw(d2, d, p);
        let twist = Curve {
            p,
            a: mul_mod_raw(self.a, d2, p),
            b: mul_mod_raw(self.b, d3, p),
        };

        let mut c = CostCounter::default();
        let mut lcm_e: u64 = 1;
        let mut lcm_t: u64 = 1;

        for round in 0..48 {
            let use_twist = round % 2 == 1;
            let cur = if use_twist { &twist } else { self };
            let pt = cur.random_point(rng);
            // BSGS to find a multiple M of ord(pt) in [lo, hi]
            let span = hi - lo + 1;
            let m = isqrt_u64(span) + 1;
            let mut baby: HashMap<u64, Vec<u64>> = HashMap::with_capacity(m as usize + 4);
            let mut acc = Point::Inf;
            for j in 0..m {
                match acc {
                    Point::Inf => baby.entry(u64::MAX).or_default().push(j),
                    Point::Aff(x, _) => baby.entry(x).or_default().push(j),
                }
                acc = cur.add(acc, pt, &mut c);
            }
            let step = cur.scalar_mul(pt, m, &mut c);
            let mut giant = cur.scalar_mul(pt, lo, &mut c);
            let mut found_mult: Option<u64> = None;
            for i in 0..=m {
                let key = match giant {
                    Point::Inf => u64::MAX,
                    Point::Aff(x, _) => x,
                };
                if let Some(js) = baby.get(&key) {
                    for &j in js {
                        let base_val = lo + i * m;
                        for cand in [base_val.wrapping_sub(j), base_val + j] {
                            if cand >= lo && cand <= hi && cur.scalar_mul(pt, cand, &mut c) == Point::Inf
                            {
                                found_mult = Some(cand);
                                break;
                            }
                        }
                        if found_mult.is_some() {
                            break;
                        }
                    }
                }
                if found_mult.is_some() {
                    break;
                }
                giant = cur.add(giant, step, &mut c);
            }
            let mut ord = found_mult.expect("Hasse interval must contain multiple of point order");
            for q in factor_small_u64(ord) {
                while ord.is_multiple_of(q) && cur.scalar_mul(pt, ord / q, &mut c) == Point::Inf {
                    ord /= q;
                }
            }
            if !use_twist {
                let g = gcd_u64(lcm_e, ord);
                lcm_e = (lcm_e / g).saturating_mul(ord);
                let first = lo.div_ceil(lcm_e) * lcm_e;
                if first <= hi && first + lcm_e > hi {
                    return first;
                }
            } else {
                let g = gcd_u64(lcm_t, ord);
                lcm_t = (lcm_t / g).saturating_mul(ord);
                let first = lo.div_ceil(lcm_t) * lcm_t;
                if first <= hi && first + lcm_t > hi {
                    return 2 * (p + 1) - first;
                }
            }
        }
        self.exact_order_legendre()
    }

    pub fn point_order(&self, pt: Point, group_order: u64) -> u64 {
        let mut c = CostCounter::default();
        let mut ord = group_order;
        for q in factor_small_u64(group_order) {
            while ord.is_multiple_of(q) && self.scalar_mul(pt, ord / q, &mut c) == Point::Inf {
                ord /= q;
            }
        }
        ord
    }
}

// ---------------------------------------------------------------------------
// Univariate Polynomials over F_p[x] (Zero-Dependency, Counted)
// ---------------------------------------------------------------------------

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Poly {
    pub coeffs: Vec<u64>,
}

impl Poly {
    pub fn zero() -> Self {
        Self { coeffs: Vec::new() }
    }

    pub fn constant(c: u64, p: u64) -> Self {
        let v = c % p;
        if v == 0 {
            Self::zero()
        } else {
            Self { coeffs: vec![v] }
        }
    }

    pub fn x_poly() -> Self {
        Self { coeffs: vec![0, 1] }
    }

    pub fn from_coeffs(mut coeffs: Vec<u64>, p: u64) -> Self {
        for v in &mut coeffs {
            *v %= p;
        }
        let mut poly = Self { coeffs };
        poly.trim();
        poly
    }

    #[inline]
    pub fn trim(&mut self) {
        while matches!(self.coeffs.last(), Some(&0)) {
            self.coeffs.pop();
        }
    }

    #[inline]
    pub fn is_zero(&self) -> bool {
        self.coeffs.is_empty()
    }

    #[inline]
    pub fn degree(&self) -> Option<usize> {
        if self.coeffs.is_empty() {
            None
        } else {
            Some(self.coeffs.len() - 1)
        }
    }

    #[inline]
    pub fn deg_i64(&self) -> i64 {
        self.coeffs.len() as i64 - 1
    }

    #[inline]
    pub fn lead(&self) -> u64 {
        *self.coeffs.last().unwrap_or(&0)
    }

    pub fn add(&self, other: &Self, p: u64) -> Self {
        let n = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = self.coeffs.get(i).copied().unwrap_or(0);
            let b = other.coeffs.get(i).copied().unwrap_or(0);
            *slot = add_mod(a, b, p);
        }
        let mut res = Self { coeffs: out };
        res.trim();
        res
    }

    pub fn sub(&self, other: &Self, p: u64) -> Self {
        let n = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = self.coeffs.get(i).copied().unwrap_or(0);
            let b = other.coeffs.get(i).copied().unwrap_or(0);
            *slot = sub_mod(a, b, p);
        }
        let mut res = Self { coeffs: out };
        res.trim();
        res
    }

    pub fn scale(&self, s: u64, p: u64, c: &mut CostCounter) -> Self {
        let s = s % p;
        if s == 0 || self.is_zero() {
            return Self::zero();
        }
        if s == 1 {
            return self.clone();
        }
        let coeffs = self.coeffs.iter().map(|&a| mul_mod(a, s, p, c)).collect();
        let mut res = Self { coeffs };
        res.trim();
        res
    }

    pub fn mul(&self, other: &Self, p: u64, c: &mut CostCounter) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u64; self.coeffs.len() + other.coeffs.len() - 1];
        for (i, &a) in self.coeffs.iter().enumerate() {
            if a == 0 {
                continue;
            }
            for (j, &b) in other.coeffs.iter().enumerate() {
                if b == 0 {
                    continue;
                }
                let prod = mul_mod(a, b, p, c);
                out[i + j] = add_mod(out[i + j], prod, p);
            }
        }
        let mut res = Self { coeffs: out };
        res.trim();
        res
    }

    pub fn monic(&self, p: u64, c: &mut CostCounter) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        let lc = self.lead();
        if lc == 1 {
            return self.clone();
        }
        let inv_lc = inv_mod(lc, p, c);
        self.scale(inv_lc, p, c)
    }

    pub fn div_rem(&self, divisor: &Self, p: u64, c: &mut CostCounter) -> (Self, Self) {
        assert!(!divisor.is_zero(), "polynomial division by zero");
        let d_deg = divisor.coeffs.len() - 1;
        if self.coeffs.len() < divisor.coeffs.len() {
            return (Self::zero(), self.clone());
        }
        let mut rem = self.coeffs.clone();
        let q_len = self.coeffs.len() - d_deg;
        let mut q = vec![0u64; q_len];
        let inv_lc = if divisor.lead() == 1 {
            1
        } else {
            inv_mod(divisor.lead(), p, c)
        };
        for i in (d_deg..self.coeffs.len()).rev() {
            let coeff = rem[i];
            if coeff == 0 {
                continue;
            }
            let factor = if inv_lc == 1 {
                coeff
            } else {
                mul_mod(coeff, inv_lc, p, c)
            };
            let shift = i - d_deg;
            q[shift] = factor;
            for (j, &dj) in divisor.coeffs.iter().enumerate() {
                if dj == 0 {
                    continue;
                }
                let sub_val = mul_mod(factor, dj, p, c);
                rem[shift + j] = sub_mod(rem[shift + j], sub_val, p);
            }
        }
        let mut qp = Self { coeffs: q };
        qp.trim();
        let mut rp = Self { coeffs: rem };
        rp.trim();
        (qp, rp)
    }

    pub fn rem(&self, modulus: &Self, p: u64, c: &mut CostCounter) -> Self {
        self.div_rem(modulus, p, c).1
    }

    pub fn mul_mod(&self, other: &Self, modulus: &Self, p: u64, c: &mut CostCounter) -> Self {
        self.mul(other, p, c).rem(modulus, p, c)
    }

    pub fn pow_mod(&self, mut exp: u64, modulus: &Self, p: u64, c: &mut CostCounter) -> Self {
        let mut acc = Self::constant(1, p).rem(modulus, p, c);
        let mut base = self.rem(modulus, p, c);
        while exp > 0 {
            if exp & 1 == 1 {
                acc = acc.mul_mod(&base, modulus, p, c);
            }
            if exp > 1 {
                base = base.mul_mod(&base, modulus, p, c);
            }
            exp >>= 1;
        }
        acc
    }

    pub fn gcd(&self, other: &Self, p: u64, c: &mut CostCounter) -> Self {
        let mut a = self.clone();
        let mut b = other.clone();
        while !b.is_zero() {
            let r = a.rem(&b, p, c);
            a = b;
            b = r;
        }
        a.monic(p, c)
    }

    /// Returns Ok(inv) with self * inv == 1 (mod modulus), or Err(g) where g = gcd(self, modulus) has deg >= 1.
    pub fn inv_mod(&self, modulus: &Self, p: u64, c: &mut CostCounter) -> Result<Self, Self> {
        let mut r0 = modulus.clone();
        let mut r1 = self.rem(modulus, p, c);
        let mut t0 = Self::zero();
        let mut t1 = Self::constant(1, p);
        while !r1.is_zero() {
            let (q, r2) = r0.div_rem(&r1, p, c);
            let t2 = t0.sub(&q.mul(&t1, p, c), p);
            r0 = r1;
            r1 = r2;
            t0 = t1;
            t1 = t2;
        }
        if r0.degree() != Some(0) {
            return Err(r0.monic(p, c));
        }
        let inv_c = inv_mod(r0.lead(), p, c);
        Ok(t0.scale(inv_c, p, c).rem(modulus, p, c))
    }

    pub fn eval_scalar(&self, x: u64, p: u64, c: &mut CostCounter) -> u64 {
        let mut acc = 0u64;
        for &coeff in self.coeffs.iter().rev() {
            acc = add_mod(mul_mod(acc, x, p, c), coeff, p);
        }
        acc
    }

    pub fn eval_scalar_raw(&self, x: u64, p: u64) -> u64 {
        let mut acc = 0u64;
        for &coeff in self.coeffs.iter().rev() {
            acc = add_mod(mul_mod_raw(acc, x, p), coeff, p);
        }
        acc
    }

    /// Evaluate self(val) mod modulus using Horner's rule inside F_p[x]/(modulus).
    pub fn compose_mod(&self, val: &Self, modulus: &Self, p: u64, c: &mut CostCounter) -> Self {
        let mut acc = Self::zero();
        for &coeff in self.coeffs.iter().rev() {
            acc = acc.mul_mod(val, modulus, p, c);
            if coeff != 0 {
                acc = acc.add(&Self::constant(coeff, p), p);
            }
        }
        acc
    }
}

/// Distinct-Degree Factorization of a square-free monic polynomial f over F_p.
/// Returns Vec<(degree_d, product_of_all_irreducible_factors_of_degree_d)>.
pub fn distinct_degree_factorization(
    f: &Poly,
    p: u64,
    c: &mut CostCounter,
) -> Vec<(usize, Poly)> {
    let mut rem = f.monic(p, c);
    let mut out = Vec::new();
    let mut h = Poly::x_poly().rem(&rem, p, c);
    let mut d = 1usize;
    while let Some(rdeg) = rem.degree() {
        if rdeg < 2 * d {
            if rdeg > 0 {
                out.push((rdeg, rem));
            }
            break;
        }
        h = h.pow_mod(p, &rem, p, c);
        let diff = h.sub(&Poly::x_poly(), p);
        let g = diff.gcd(&rem, p, c);
        if let Some(gdeg) = g.degree() {
            if gdeg > 0 {
                out.push((d, g.clone()));
                let (q, r) = rem.div_rem(&g, p, c);
                debug_assert!(r.is_zero());
                rem = q.monic(p, c);
                if rem.degree().unwrap_or(0) == 0 {
                    break;
                }
                h = h.rem(&rem, p, c);
            }
        }
        d += 1;
    }
    out
}

/// Cantor-Zassenhaus Equal-Degree Factorization: extracts one irreducible factor of degree `d`
/// from `f` (a square-free product of distinct degree-`d` irreducibles over odd prime F_p).
pub fn equal_degree_one_factor(
    f: &Poly,
    d: usize,
    p: u64,
    rng: &mut SplitMix64,
    c: &mut CostCounter,
) -> Poly {
    let mut cur = f.monic(p, c);
    while cur.degree().unwrap_or(0) > d {
        let deg_cur = cur.degree().unwrap();
        let rand_deg = 1 + (rng.gen_range(deg_cur as u64 - 1) as usize);
        let mut coeffs = vec![0u64; rand_deg + 1];
        for v in &mut coeffs {
            *v = rng.gen_range(p);
        }
        if coeffs[rand_deg] == 0 {
            coeffs[rand_deg] = 1;
        }
        let a = Poly::from_coeffs(coeffs, p);
        let g1 = a.gcd(&cur, p, c);
        if let Some(gd) = g1.degree() {
            if gd > 0 && gd < deg_cur {
                cur = if gd <= deg_cur - gd {
                    g1
                } else {
                    cur.div_rem(&g1, p, c).0.monic(p, c)
                };
                continue;
            }
        }
        // Compute a^((p^d - 1)/2) - 1 mod cur via iterative p-th powering:
        // (p^d - 1)/2 = ((p-1)/2) * (1 + p + p^2 + ... + p^{d-1})
        let mut norm_pow = a.pow_mod((p - 1) / 2, &cur, p, c);
        let mut acc = norm_pow.clone();
        for _ in 1..d {
            norm_pow = norm_pow.pow_mod(p, &cur, p, c);
            acc = acc.mul_mod(&norm_pow, &cur, p, c);
        }
        let g2 = acc.sub(&Poly::constant(1, p), p).gcd(&cur, p, c);
        if let Some(gd) = g2.degree() {
            if gd > 0 && gd < deg_cur {
                cur = if gd <= deg_cur - gd {
                    g2
                } else {
                    cur.div_rem(&g2, p, c).0.monic(p, c)
                };
            }
        }
    }
    cur
}

// ---------------------------------------------------------------------------
// Elliptic Division Polynomials & Multiplication Rational Maps
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct DivPolys {
    pub p: u64,
    pub f_curve: Poly,      // F(x) = x^3 + A*x + B
    pub psi_tilde: Vec<Poly>, // reduced psi_m(x): psi_m = psi_tilde for odd m, 2y*psi_tilde for even m
}

#[derive(Clone, Debug)]
pub struct MulMap {
    pub nx: Poly, // x([m]P) = nx(x) / dx(x)
    pub dx: Poly,
    pub ny: Poly, // y([m]P) = y * ny(x) / dy(x)
    pub dy: Poly,
}

impl DivPolys {
    pub fn build(curve: &Curve, max_m: usize, c: &mut CostCounter) -> Self {
        let p = curve.p;
        let a = curve.a;
        let b = curve.b;
        let f_curve = Poly::from_coeffs(vec![b, a, 0, 1], p);
        let f2 = f_curve.mul(&f_curve, p, c);
        let sixteen_f2 = f2.scale(16 % p, p, c);

        let len = max_m.max(4) + 1;
        let mut psi = vec![Poly::zero(); len];
        psi[0] = Poly::zero();
        psi[1] = Poly::constant(1, p);
        psi[2] = Poly::constant(1, p); // true psi_2 = 2y * 1

        // psi_3 = 3x^4 + 6Ax^2 + 12Bx - A^2
        let a2 = mul_mod(a, a, p, c);
        psi[3] = Poly::from_coeffs(
            vec![
                neg_mod(a2, p),
                mul_mod(12 % p, b, p, c),
                mul_mod(6 % p, a, p, c),
                0,
                3 % p,
            ],
            p,
        );

        // psi_tilde_4 = 2 * (x^6 + 5Ax^4 + 20Bx^3 - 5A^2 x^2 - 4ABx - 8B^2 - A^3)
        let a3 = mul_mod(a2, a, p, c);
        let ab = mul_mod(a, b, p, c);
        let b2 = mul_mod(b, b, p, c);
        let c0 = neg_mod(add_mod(mul_mod(8 % p, b2, p, c), a3, p), p);
        let c1 = neg_mod(mul_mod(4 % p, ab, p, c), p);
        let c2 = neg_mod(mul_mod(5 % p, a2, p, c), p);
        let c3 = mul_mod(20 % p, b, p, c);
        let c4 = mul_mod(5 % p, a, p, c);
        let base4 = Poly::from_coeffs(vec![c0, c1, c2, c3, c4, 0, 1], p);
        psi[4] = base4.scale(2 % p, p, c);

        for n in 5..len {
            if n % 2 == 1 {
                let m = n / 2;
                let pm2 = psi[m].mul(&psi[m], p, c);
                let pm3 = pm2.mul(&psi[m], p, c);
                let pm1_2 = psi[m + 1].mul(&psi[m + 1], p, c);
                let pm1_3 = pm1_2.mul(&psi[m + 1], p, c);
                let t1 = psi[m + 2].mul(&pm3, p, c);
                let t2 = psi[m - 1].mul(&pm1_3, p, c);
                if m % 2 == 0 {
                    psi[n] = sixteen_f2.mul(&t1, p, c).sub(&t2, p);
                } else {
                    psi[n] = t1.sub(&sixteen_f2.mul(&t2, p, c), p);
                }
            } else {
                let m = n / 2;
                let pm_minus1_sq = psi[m - 1].mul(&psi[m - 1], p, c);
                let pm_plus1_sq = psi[m + 1].mul(&psi[m + 1], p, c);
                let inner = psi[m + 2]
                    .mul(&pm_minus1_sq, p, c)
                    .sub(&psi[m - 2].mul(&pm_plus1_sq, p, c), p);
                psi[n] = psi[m].mul(&inner, p, c);
            }
        }

        Self {
            p,
            f_curve,
            psi_tilde: psi,
        }
    }

    pub fn mul_map(&self, m: usize, c: &mut CostCounter) -> MulMap {
        let p = self.p;
        assert!(m >= 1 && m + 2 < self.psi_tilde.len());
        if m == 1 {
            return MulMap {
                nx: Poly::x_poly(),
                dx: Poly::constant(1, p),
                ny: Poly::constant(1, p),
                dy: Poly::constant(1, p),
            };
        }
        let pm = &self.psi_tilde[m];
        let pm2 = pm.mul(pm, p, c);
        let pm3 = pm2.mul(pm, p, c);
        let x_poly = Poly::x_poly();
        let prod_adj = self.psi_tilde[m + 1].mul(&self.psi_tilde[m - 1], p, c);

        if m % 2 == 1 {
            let four_f = self.f_curve.scale(4 % p, p, c);
            let nx = x_poly.mul(&pm2, p, c).sub(&four_f.mul(&prod_adj, p, c), p);
            let dx = pm2;
            let t1 = self.psi_tilde[m + 2]
                .mul(&self.psi_tilde[m - 1], p, c)
                .mul(&self.psi_tilde[m - 1], p, c);
            let t2 = self.psi_tilde[m - 2]
                .mul(&self.psi_tilde[m + 1], p, c)
                .mul(&self.psi_tilde[m + 1], p, c);
            let ny = t1.sub(&t2, p);
            let dy = pm3;
            MulMap { nx, dx, ny, dy }
        } else {
            let four_f = self.f_curve.scale(4 % p, p, c);
            let dx = four_f.mul(&pm2, p, c);
            let nx = x_poly.mul(&dx, p, c).sub(&prod_adj, p);
            let inv2 = inv_mod(2, p, c);
            let ny = if m == 2 {
                self.psi_tilde[4].scale(inv2, p, c)
            } else {
                let t1 = self.psi_tilde[m + 2]
                    .mul(&self.psi_tilde[m - 1], p, c)
                    .mul(&self.psi_tilde[m - 1], p, c);
                let t2 = self.psi_tilde[m - 2]
                    .mul(&self.psi_tilde[m + 1], p, c)
                    .mul(&self.psi_tilde[m + 1], p, c);
                t1.sub(&t2, p).scale(inv2, p, c)
            };
            let f2 = self.f_curve.mul(&self.f_curve, p, c);
            let dy = f2.scale(8 % p, p, c).mul(&pm3, p, c);
            MulMap { nx, dx, ny, dy }
        }
    }
}

// ---------------------------------------------------------------------------
// Live Zero-Dep Schoof ell-Torsion Trace Recovery & Elkies Splitting
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct SchoofResult {
    pub trace_mod: Vec<(u64, u64)>, // (ell, t_E mod ell)
    pub trace_crt: i64,
    pub order_schoof: u64,
    pub fmul: u64,
    pub finv: u64,
    pub ops30: u64,
}

pub fn schoof_trace_mod_ell(
    curve: &Curve,
    div: &DivPolys,
    mul_maps: &[MulMap],
    ell: u64,
    c: &mut CostCounter,
) -> u64 {
    let p = curve.p;
    if ell == 2 {
        let xp = Poly::x_poly().pow_mod(p, &div.f_curve, p, c);
        let g = xp.sub(&Poly::x_poly(), p).gcd(&div.f_curve, p, c);
        return if g.degree().unwrap_or(0) >= 1 { 0 } else { 1 };
    }

    let m = div.psi_tilde[ell as usize].monic(p, c);
    let x1 = Poly::x_poly().pow_mod(p, &m, p, c);
    let y1 = div.f_curve.pow_mod((p - 1) / 2, &m, p, c);
    let x2 = x1.pow_mod(p, &m, p, c);
    let y1_p = y1.pow_mod(p, &m, p, c);
    let y2 = y1.mul_mod(&y1_p, &m, p, c);

    let pl = (p % ell) as usize;
    assert!(pl >= 1);
    let mp = &mul_maps[pl];
    let nxp = mp.nx.rem(&m, p, c);
    let dxp = mp.dx.rem(&m, p, c);
    let nyp = mp.ny.rem(&m, p, c);
    let dyp = mp.dy.rem(&m, p, c);

    // Check if pi^2(P) = +- [p_ell]P on a nontrivial factor of psi_ell
    let diff_x = x2.mul_mod(&dxp, &m, p, c).sub(&nxp, p);
    let gx = diff_x.gcd(&m, p, c);
    if gx.degree().unwrap_or(0) >= 1 {
        // Check pi^2(P) == -[p_ell]P => t_E == 0 mod ell
        let sum_y = y2.mul_mod(&dyp, &gx, p, c).add(&nyp.rem(&gx, p, c), p);
        let g_neg = sum_y.gcd(&gx, p, c);
        if g_neg.degree().unwrap_or(0) >= 1 {
            return 0;
        }
        // Otherwise pi^2(P) == +[p_ell]P => pi(P) == +-[w]P where w^2 == p_ell mod ell
        for w in 1..=(ell / 2) {
            if (w * w) % ell == pl as u64 {
                let mw = &mul_maps[w as usize];
                let nxw = mw.nx.rem(&gx, p, c);
                let dxw = mw.dx.rem(&gx, p, c);
                let gw = x1.mul_mod(&dxw, &gx, p, c).sub(&nxw, p).gcd(&gx, p, c);
                if gw.degree().unwrap_or(0) >= 1 {
                    let nyw = mw.ny.rem(&gw, p, c);
                    let dyw = mw.dy.rem(&gw, p, c);
                    let g_plus = y1.mul_mod(&dyw, &gw, p, c).sub(&nyw, p).gcd(&gw, p, c);
                    let two_w = (2 * w) % ell;
                    if g_plus.degree().unwrap_or(0) >= 1 {
                        return two_w;
                    } else {
                        return (ell - two_w) % ell;
                    }
                }
            }
        }
        panic!("Schoof degenerate case failed to match square root w of p mod ell");
    }

    // Generic case: compute S = (xs, ys * y) = pi^2(P) + [p_ell]P in R_ell
    let inv_dxp = dxp.inv_mod(&m, p, c).expect("D_{x,p_l} invertible mod psi_ell");
    let inv_dyp = dyp.inv_mod(&m, p, c).expect("D_{y,p_l} invertible mod psi_ell");
    let xp_val = nxp.mul_mod(&inv_dxp, &m, p, c);
    let yp_val = nyp.mul_mod(&inv_dyp, &m, p, c);

    let x_diff = x2.sub(&xp_val, p);
    let inv_xdiff = x_diff
        .inv_mod(&m, p, c)
        .expect("x2 - xp invertible after gcd check");
    let lam = y2.sub(&yp_val, p).mul_mod(&inv_xdiff, &m, p, c);
    let lam2 = lam.mul_mod(&lam, &m, p, c);
    let f_mod = div.f_curve.rem(&m, p, c);
    let xs = lam2.mul_mod(&f_mod, &m, p, c).sub(&x2, p).sub(&xp_val, p);
    let ys = lam.mul_mod(&x2.sub(&xs, p), &m, p, c).sub(&y2, p);

    // Search t in 1..=(ell-1)/2 comparing S == +-[t]pi(P)
    for t in 1..=(ell / 2) {
        let mt = &mul_maps[t as usize];
        let nxt = mt.nx.compose_mod(&x1, &m, p, c);
        let dxt = mt.dx.compose_mod(&x1, &m, p, c);
        let gt = xs.mul_mod(&dxt, &m, p, c).sub(&nxt, p).gcd(&m, p, c);
        if gt.degree().unwrap_or(0) >= 1 {
            let nyt = mt.ny.compose_mod(&x1, &gt, p, c);
            let dyt = mt.dy.compose_mod(&x1, &gt, p, c);
            let lhs = ys.mul_mod(&dyt, &gt, p, c);
            let rhs = y1.mul_mod(&nyt, &gt, p, c);
            if lhs.sub(&rhs, p).gcd(&gt, p, c).degree().unwrap_or(0) >= 1 {
                return t;
            }
            if lhs.add(&rhs, p).gcd(&gt, p, c).degree().unwrap_or(0) >= 1 {
                return ell - t;
            }
        }
    }
    panic!("Schoof failed to find t_E mod {ell}");
}

pub fn schoof_count_order(curve: &Curve, primes: &[u64]) -> SchoofResult {
    let mut c = CostCounter::default();
    let max_ell = *primes.iter().max().unwrap_or(&13) as usize;
    let div = DivPolys::build(curve, max_ell + 2, &mut c);
    let mut mul_maps = vec![
        MulMap {
            nx: Poly::zero(),
            dx: Poly::zero(),
            ny: Poly::zero(),
            dy: Poly::zero(),
        };
        max_ell
    ];
    for (m, slot) in mul_maps.iter_mut().enumerate().skip(1) {
        *slot = div.mul_map(m, &mut c);
    }

    let mut trace_mod = Vec::with_capacity(primes.len());
    let mut crt_r = 0u64;
    let mut crt_m = 1u64;
    for &ell in primes {
        let t_ell = schoof_trace_mod_ell(curve, &div, &mul_maps, ell, &mut c);
        trace_mod.push((ell, t_ell));
        let (nr, nm) = crt_pair(crt_r, crt_m, t_ell, ell);
        crt_r = nr;
        crt_m = nm;
    }

    let half = crt_m / 2;
    let trace_crt = if crt_r > half {
        crt_r as i64 - crt_m as i64
    } else {
        crt_r as i64
    };
    let order_schoof = (curve.p as i64 + 1 - trace_crt) as u64;

    SchoofResult {
        trace_mod,
        trace_crt,
        order_schoof,
        fmul: c.fmul,
        finv: c.finv,
        ops30: c.ops30(),
    }
}

#[derive(Clone, Debug)]
pub struct ElkiesPairResult {
    pub ell: u64,
    pub disc_mod_ell: u64,
    pub legendre_disc: i8, // +1 split Elkies, 0 ramified Elkies, -1 Atkin inert
    pub eigenfactors: Vec<Poly>, // monic degree-(ell-1)/2 Elkies eigenfactors (2 if +1, >=1 if 0, 0 if -1)
    pub eval_factor: Poly,       // primary degree-(ell-1)/2 eigenfactor (Elkies) or irreducible factor (Atkin)
    pub atkin_ddf_degrees: Vec<usize>,
    pub criterion_matches: bool,
}

pub fn analyze_elkies_atkin(
    curve: &Curve,
    div: &DivPolys,
    mul_maps: &[MulMap],
    ell: u64,
    t_ell: u64,
    rng: &mut SplitMix64,
) -> ElkiesPairResult {
    let p = curve.p;
    let mut c = CostCounter::default();
    let target_deg = ((ell - 1) / 2) as usize;
    let pl = p % ell;
    let disc = sub_mod(
        mul_mod_raw(t_ell, t_ell, ell),
        mul_mod_raw(4 % ell, pl, ell),
        ell,
    );
    let chi = legendre_raw(disc, ell);

    let psi_ell = div.psi_tilde[ell as usize].monic(p, &mut c);
    let x1 = Poly::x_poly().pow_mod(p, &psi_ell, p, &mut c);
    let y1 = div.f_curve.pow_mod((p - 1) / 2, &psi_ell, p, &mut c);

    if chi == 1 {
        let sq = sqrt_mod_raw(disc, ell).expect("disc is QR mod ell");
        let inv2 = inv_mod_general(2, ell).unwrap();
        let lam1 = mul_mod_raw(add_mod(t_ell, sq, ell), inv2, ell);
        let lam2 = mul_mod_raw(sub_mod(t_ell, sq, ell), inv2, ell);
        let mut factors = Vec::new();
        for lam in [lam1, lam2] {
            let k = lam.min(ell - lam) as usize;
            let mk = &mul_maps[k];
            let nxk = mk.nx.rem(&psi_ell, p, &mut c);
            let dxk = mk.dx.rem(&psi_ell, p, &mut c);
            let gx = x1.mul_mod(&dxk, &psi_ell, p, &mut c).sub(&nxk, p).gcd(&psi_ell, p, &mut c);
            let nyk = mk.ny.rem(&gx, p, &mut c);
            let dyk = mk.dy.rem(&gx, p, &mut c);
            let lhs = y1.mul_mod(&dyk, &gx, p, &mut c);
            let f = if lam == k as u64 {
                lhs.sub(&nyk, p).gcd(&gx, p, &mut c)
            } else {
                lhs.add(&nyk, p).gcd(&gx, p, &mut c)
            };
            factors.push(f.monic(p, &mut c));
        }
        let deg_ok = factors.len() == 2
            && factors[0].degree() == Some(target_deg)
            && factors[1].degree() == Some(target_deg);
        let coprime_ok = factors[0].gcd(&factors[1], p, &mut c).degree() == Some(0);
        let prod = factors[0].mul(&factors[1], p, &mut c);
        let div_ok = psi_ell.rem(&prod, p, &mut c).is_zero();
        let eval_factor = factors[0].clone();
        ElkiesPairResult {
            ell,
            disc_mod_ell: disc,
            legendre_disc: chi,
            eigenfactors: factors,
            eval_factor,
            atkin_ddf_degrees: Vec::new(),
            criterion_matches: deg_ok && coprime_ok && div_ok,
        }
    } else if chi == 0 {
        let inv2 = inv_mod_general(2, ell).unwrap();
        let lam = mul_mod_raw(t_ell, inv2, ell);
        let k = lam.min(ell - lam) as usize;
        let mk = &mul_maps[k];
        let nxk = mk.nx.rem(&psi_ell, p, &mut c);
        let dxk = mk.dx.rem(&psi_ell, p, &mut c);
        let gx = x1.mul_mod(&dxk, &psi_ell, p, &mut c).sub(&nxk, p).gcd(&psi_ell, p, &mut c);
        let nyk = mk.ny.rem(&gx, p, &mut c);
        let dyk = mk.dy.rem(&gx, p, &mut c);
        let lhs = y1.mul_mod(&dyk, &gx, p, &mut c);
        let f_raw = if lam == k as u64 {
            lhs.sub(&nyk, p).gcd(&gx, p, &mut c)
        } else {
            lhs.add(&nyk, p).gcd(&gx, p, &mut c)
        }
        .monic(p, &mut c);

        // If f_raw has exact degree (ell-1)/2 (single Jordan block), use it directly;
        // if scalar Frobenius (f_raw == psi_ell), build a degree-(ell-1)/2 factor from DDF+EDF.
        let f_eigen = if f_raw.degree() == Some(target_deg) {
            f_raw
        } else {
            let ddf = distinct_degree_factorization(&f_raw, p, &mut c);
            let mut built = Poly::constant(1, p);
            let mut rem_deg = target_deg;
            for (d, g_d) in ddf {
                let mut pool = g_d;
                while rem_deg >= d && pool.degree().unwrap_or(0) >= d {
                    let irred = equal_degree_one_factor(&pool, d, p, rng, &mut c);
                    built = built.mul(&irred, p, &mut c);
                    pool = pool.div_rem(&irred, p, &mut c).0.monic(p, &mut c);
                    rem_deg -= d;
                }
            }
            built.monic(p, &mut c)
        };
        let ok = f_eigen.degree() == Some(target_deg) && psi_ell.rem(&f_eigen, p, &mut c).is_zero();
        ElkiesPairResult {
            ell,
            disc_mod_ell: disc,
            legendre_disc: chi,
            eigenfactors: vec![f_eigen.clone()],
            eval_factor: f_eigen,
            atkin_ddf_degrees: Vec::new(),
            criterion_matches: ok,
        }
    } else {
        // Atkin inert case: verify ZERO F_p-rational factors of degree (ell-1)/2 via full DDF
        let ddf = distinct_degree_factorization(&psi_ell, p, &mut c);
        let degs: Vec<usize> = ddf.iter().map(|&(d, _)| d).collect();
        // Since all irreducible factors share a single degree d with d not dividing (ell-1)/2,
        // verify no subset sum of irreducible factor degrees equals target_deg.
        let mut reachable = vec![false; target_deg + 1];
        reachable[0] = true;
        for &(d, ref g_d) in &ddf {
            let mult = g_d.degree().unwrap_or(0) / d;
            for _ in 0..mult {
                for s in (d..=target_deg).rev() {
                    if reachable[s - d] {
                        reachable[s] = true;
                    }
                }
            }
        }
        let no_elkies_factor = !reachable[target_deg];
        let (first_d, ref first_g) = ddf[0];
        let eval_factor = equal_degree_one_factor(first_g, first_d, p, rng, &mut c);
        ElkiesPairResult {
            ell,
            disc_mod_ell: disc,
            legendre_disc: chi,
            eigenfactors: Vec::new(),
            eval_factor,
            atkin_ddf_degrees: degs,
            criterion_matches: no_elkies_factor,
        }
    }
}

// ---------------------------------------------------------------------------
// ell-Division Root Counter & Pohlig-Hellman Recovery
// ---------------------------------------------------------------------------

/// Counts exact F_p-roots of phi_ell(x) - x(Q) * den_ell(x) = 0 via deg gcd(x^p - x, P_{ell, Q}).
/// If root count == 1, also returns the unique F_p-root.
pub fn ell_division_fp_roots(
    mul_map: &MulMap,
    x_q: u64,
    p: u64,
    c: &mut CostCounter,
) -> (usize, Option<u64>) {
    let poly_q = mul_map.nx.sub(&mul_map.dx.scale(x_q, p, c), p).monic(p, c);
    let xp = Poly::x_poly().pow_mod(p, &poly_q, p, c);
    let g = xp.sub(&Poly::x_poly(), p).gcd(&poly_q, p, c);
    let deg = g.degree().unwrap_or(0);
    let unique = if deg == 1 {
        Some(neg_mod(g.coeffs[0], p))
    } else {
        None
    };
    (deg, unique)
}

/// Exact O(sqrt(ell)) Pohlig-Hellman recovery of k mod ell when ell | ord(G).
pub fn pohlig_hellman_mod_ell(
    curve: &Curve,
    g: Point,
    q: Point,
    group_order: u64,
    ell: u64,
) -> (u64, CostCounter) {
    let mut c = CostCounter::default();
    assert_eq!(group_order % ell, 0);
    let cofactor = group_order / ell;
    let g_ell = curve.scalar_mul(g, cofactor, &mut c);
    let q_ell = curve.scalar_mul(q, cofactor, &mut c);
    let m = isqrt_u64(ell) + 1;
    let mut baby: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = Point::Inf;
    for j in 0..m {
        baby.insert(cur, j);
        cur = curve.add(cur, g_ell, &mut c);
    }
    let neg_mg = curve.neg(curve.scalar_mul(g_ell, m, &mut c));
    let mut giant = q_ell;
    for i in 0..=m {
        if let Some(&j) = baby.get(&giant) {
            let r = (i * m + j) % ell;
            return (r, c);
        }
        giant = curve.add(giant, neg_mg, &mut c);
    }
    panic!("Pohlig-Hellman failed to find k mod {ell}");
}

// ---------------------------------------------------------------------------
// Cold W = 16 Teske Pollard Rho (Brent Cycle Detection, O(1) Memory)
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub k_rec: u64,
    pub verified: bool,
    pub steps: u64,
    pub fmul: u64,
    pub finv: u64,
    pub ops30: u64,
    pub wall_ms: f64,
    pub peak_bytes: usize,
}

pub fn pollard_rho_w16(
    curve: &Curve,
    g: Point,
    q: Point,
    order_n: u64,
    rng: &mut SplitMix64,
) -> RhoResult {
    const W: usize = 16;
    let t0 = Instant::now();
    let mut c = CostCounter::default();
    let mut total_steps = 0u64;

    for attempt in 0..64u64 {
        // O(W) = 14-addition Fibonacci-chain Teske W=16 table (all 16 (a_i,b_i) distinct & coprime)
        let mut r_pts = [Point::Inf; W];
        let mut r_a = [0u64; W];
        let mut r_b = [0u64; W];
        if attempt == 0 {
            r_pts[0] = g;
            r_a[0] = 1;
            r_b[0] = 0;
            r_pts[1] = q;
            r_a[1] = 0;
            r_b[1] = 1;
        } else {
            let k0 = 1 + rng.gen_range(15);
            let k1 = 1 + rng.gen_range(15);
            r_pts[0] = curve.scalar_mul(g, k0, &mut c);
            r_a[0] = k0 % order_n;
            r_b[0] = 0;
            r_pts[1] = curve.scalar_mul(q, k1, &mut c);
            r_a[1] = 0;
            r_b[1] = k1 % order_n;
        }
        for i in 2..W {
            r_pts[i] = curve.add(r_pts[i - 1], r_pts[i - 2], &mut c);
            r_a[i] = add_mod(r_a[i - 1], r_a[i - 2], order_n);
            r_b[i] = add_mod(r_b[i - 1], r_b[i - 2], order_n);
        }

        let s0 = rng.gen_range(W as u64) as usize;
        let s1 = rng.gen_range(W as u64) as usize;
        let mut cur_p = curve.add(r_pts[s0], r_pts[s1], &mut c);
        let mut cur_a = add_mod(r_a[s0], r_a[s1], order_n);
        let mut cur_b = add_mod(r_b[s0], r_b[s1], order_n);

        let mut power = 1u64;
        let mut lam = 0u64;
        let mut tort_p = cur_p;
        let mut tort_a = cur_a;
        let mut tort_b = cur_b;

        let max_steps = 40 * (isqrt_u64(order_n) + 16);
        for _ in 0..max_steps {
            if lam == power {
                tort_p = cur_p;
                tort_a = cur_a;
                tort_b = cur_b;
                power <<= 1;
                lam = 0;
            }
            let idx = match cur_p {
                Point::Inf => 0,
                Point::Aff(x, _) => (x as usize) & (W - 1),
            };
            cur_p = curve.add(cur_p, r_pts[idx], &mut c);
            cur_a = add_mod(cur_a, r_a[idx], order_n);
            cur_b = add_mod(cur_b, r_b[idx], order_n);
            lam += 1;
            total_steps += 1;

            if cur_p == tort_p {
                let da = sub_mod(tort_a, cur_a, order_n);
                let db = sub_mod(cur_b, tort_b, order_n);
                if db != 0 {
                    if let Some(inv_db) = inv_mod_general(db, order_n) {
                        let k_rec = mul_mod_raw(da, inv_db, order_n);
                        let mut vc = CostCounter::default();
                        let verified = curve.scalar_mul(g, k_rec, &mut vc) == q;
                        if verified {
                            let peak_bytes = W * (std::mem::size_of::<Point>() + 16) + 128;
                            return RhoResult {
                                k_rec,
                                verified: true,
                                steps: total_steps,
                                fmul: c.fmul,
                                finv: c.finv,
                                ops30: c.ops30(),
                                wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                                peak_bytes,
                            };
                        }
                    }
                }
                break;
            }
        }
    }
    panic!("Pollard rho failed to converge after 64 restarts");
}

// ---------------------------------------------------------------------------
// Curve Generation (Deterministic via SplitMix64)
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct PrimeCurveInstance {
    pub bits: u32,
    pub curve: Curve,
    pub order_n: u64,
    pub trace_exact: i64,
    pub generator: Point,
}

#[derive(Clone, Debug)]
pub struct CompositeCurveInstance {
    pub bits: u32,
    pub curve: Curve,
    pub order_n: u64,
    pub generator: Point,
}

pub fn sample_prime_of_bits(bits: u32, rng: &mut SplitMix64) -> u64 {
    let lo = (1u64 << (bits - 1)) + 1;
    let hi = (1u64 << bits) - 1;
    let span = (hi - lo) / 2 + 1;
    loop {
        let cand = lo + 2 * rng.gen_range(span);
        if cand > 13 && is_prime_u64(cand) {
            return cand;
        }
    }
}

pub fn generate_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> PrimeCurveInstance {
    loop {
        let p = sample_prime_of_bits(bits, rng);
        for _ in 0..64 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            let curve = Curve { p, a, b };
            if !curve.is_nonsingular() {
                continue;
            }
            let order_n = curve.exact_order_bsgs(rng);
            if order_n > 13 && is_prime_u64(order_n) {
                let g = curve.random_point(rng);
                let mut c = CostCounter::default();
                if curve.scalar_mul(g, order_n, &mut c) == Point::Inf {
                    let trace_exact = (p as i64) + 1 - (order_n as i64);
                    return PrimeCurveInstance {
                        bits,
                        curve,
                        order_n,
                        trace_exact,
                        generator: g,
                    };
                }
            }
        }
    }
}

pub fn generate_composite_curve(
    bits: u32,
    required_divisor: u64,
    rng: &mut SplitMix64,
) -> CompositeCurveInstance {
    let lo_n = 1u64 << (bits - 1);
    let hi_n = (1u64 << bits) - 1;
    let min_m = lo_n.div_ceil(required_divisor).max(1);
    let max_m = hi_n / required_divisor;
    assert!(min_m <= max_m, "no multiple of {required_divisor} in {bits}-bit range");

    loop {
        let m_mult = min_m + rng.gen_range(max_m - min_m + 1);
        let target_n = m_mult * required_divisor;
        let half_hasse = isqrt_u64(target_n).max(20);
        // Sample a prime p within [target_n - half_hasse, target_n + half_hasse] of exact bit length
        let p_lo = target_n.saturating_sub(half_hasse).max(lo_n + 1);
        let p_hi = (target_n + half_hasse).min(hi_n);
        if p_lo >= p_hi {
            continue;
        }
        let mut p = 0u64;
        for _ in 0..64 {
            let cand = (p_lo + rng.gen_range(p_hi - p_lo + 1)) | 1;
            if cand >= lo_n && cand <= hi_n && is_prime_u64(cand) {
                p = cand;
                break;
            }
        }
        if p == 0 {
            continue;
        }
        for _ in 0..400 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            let curve = Curve { p, a, b };
            if !curve.is_nonsingular() {
                continue;
            }
            // Fast pre-filter: check a random point has [target_n]P == Inf before computing full order
            let pt = curve.random_point(rng);
            let mut c = CostCounter::default();
            if curve.scalar_mul(pt, target_n, &mut c) != Point::Inf {
                continue;
            }
            let order_n = curve.exact_order_bsgs(rng);
            if !order_n.is_multiple_of(required_divisor) {
                continue;
            }
            // Verify cyclicity by finding a point of full order `order_n`
            for _ in 0..16 {
                let g = curve.random_point(rng);
                if curve.point_order(g, order_n) == order_n {
                    return CompositeCurveInstance {
                        bits,
                        curve,
                        order_n,
                        generator: g,
                    };
                }
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Statistical & OLS Helpers
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct ContingencyStats {
    pub n: usize,
    pub ell: u64,
    pub mi_bits: f64,
    pub chi2: f64,
    pub chi2_df: usize,
    pub z_chi2: f64,
    pub z_zero_vs_nonzero: f64,
    pub auc_raw_zero_vs_nonzero: f64,
    pub p_zero_class: f64,
    pub p_nonzero_class: f64,
}

/// Computes MI(binary_obs; k mod ell), Pearson chi2 (df = ell-1), two-proportion Z (k==0 vs k!=0),
/// and exact ROC AUC (Mann-Whitney U) of raw_vals for predicting k==0 mod ell vs k!=0 mod ell.
pub fn compute_blindness_stats(
    ell: u64,
    residues: &[u64],
    bin_obs: &[u8],
    raw_vals: &[u64],
) -> ContingencyStats {
    let l = ell as usize;
    let n = residues.len();
    assert_eq!(n, bin_obs.len());
    assert_eq!(n, raw_vals.len());

    let mut counts = vec![[0usize; 2]; l];
    let mut col_totals = vec![0usize; l];
    let mut row_totals = [0usize; 2];

    for i in 0..n {
        let r = residues[i] as usize;
        let b = (bin_obs[i] & 1) as usize;
        counts[r][b] += 1;
        col_totals[r] += 1;
        row_totals[b] += 1;
    }

    let nf = n as f64;
    let mut mi_bits = 0.0f64;
    let mut chi2 = 0.0f64;
    for r in 0..l {
        for (b, &rt) in row_totals.iter().enumerate() {
            let obs = counts[r][b] as f64;
            let exp = (col_totals[r] as f64) * (rt as f64) / nf;
            if exp > 0.0 {
                let diff = obs - exp;
                chi2 += (diff * diff) / exp;
                if obs > 0.0 {
                    mi_bits += (obs / nf) * (obs / exp).log2();
                }
            }
        }
    }
    let df = l - 1;
    let z_chi2 = (chi2 - df as f64) / (2.0 * df as f64).sqrt();

    // Two-proportion Z for k == 0 mod ell vs k != 0 mod ell
    let n0 = col_totals[0] as f64;
    let n1 = (n - col_totals[0]) as f64;
    let c0 = counts[0][1] as f64;
    let c1 = (row_totals[1] - counts[0][1]) as f64;
    let p0 = if n0 > 0.0 { c0 / n0 } else { 0.5 };
    let p1 = if n1 > 0.0 { c1 / n1 } else { 0.5 };
    let p_pool = (row_totals[1] as f64) / nf;
    let se = (p_pool * (1.0 - p_pool) * (1.0 / n0 + 1.0 / n1)).sqrt();
    let z_zero_vs_nonzero = if se > 0.0 { (p0 - p1) / se } else { 0.0 };

    // Exact ROC AUC (Mann-Whitney U with tie handling) on raw_vals
    let mut pairs: Vec<(u64, bool)> = raw_vals
        .iter()
        .zip(residues.iter())
        .map(|(&v, &r)| (v, r == 0))
        .collect();
    pairs.sort_unstable_by_key(|&(v, _)| v);
    let mut rank_sum_pos = 0.0f64;
    let mut i = 0usize;
    while i < n {
        let mut j = i + 1;
        while j < n && pairs[j].0 == pairs[i].0 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        for item in &pairs[i..j] {
            if item.1 {
                rank_sum_pos += avg_rank;
            }
        }
        i = j;
    }
    let u = rank_sum_pos - n0 * (n0 + 1.0) / 2.0;
    let auc = if n0 > 0.0 && n1 > 0.0 {
        u / (n0 * n1)
    } else {
        0.5
    };

    ContingencyStats {
        n,
        ell,
        mi_bits,
        chi2,
        chi2_df: df,
        z_chi2,
        z_zero_vs_nonzero,
        auc_raw_zero_vs_nonzero: auc,
        p_zero_class: p0,
        p_nonzero_class: p1,
    }
}

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub se_slope: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
    pub n: usize,
}

pub fn ols_log2_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert_eq!(n, ys.len());
    assert!(n >= 3);
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for i in 0..n {
        let dx = xs[i] - mx;
        let dy = ys[i] - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for i in 0..n {
        let pred = intercept + slope * xs[i];
        let err = ys[i] - pred;
        sse += err * err;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let df = (n - 2) as f64;
    let se_slope = ((sse / df) / sxx).sqrt();
    // Exact t_{0.975, df=22} = 2.073873; fallback 1.96 for large n
    let t_crit = match n - 2 {
        22 => 2.073873,
        18 => 2.100922,
        _ => 1.96,
    };
    OlsFit {
        slope,
        intercept,
        r2,
        se_slope,
        ci95_lo: slope - t_crit * se_slope,
        ci95_hi: slope + t_crit * se_slope,
        n,
    }
}

// ---------------------------------------------------------------------------
// Unit Tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_division_poly_mul_maps_match_scalar_mul() {
        let mut rng = SplitMix64::new(0x1234_5678_9abc_def0);
        for &bits in &[12u32, 14, 16] {
            let inst = generate_prime_order_curve(bits, &mut rng);
            let mut c = CostCounter::default();
            let div = DivPolys::build(&inst.curve, 15, &mut c);
            let pt = inst.generator;
            let (px, py) = match pt {
                Point::Aff(x, y) => (x, y),
                Point::Inf => unreachable!(),
            };
            for m in 1..=13usize {
                let map = div.mul_map(m, &mut c);
                let actual = inst.curve.scalar_mul(pt, m as u64, &mut c);
                let (ax, ay) = match actual {
                    Point::Aff(x, y) => (x, y),
                    Point::Inf => panic!("prime-order curve > 13 cannot vanish for m={m}"),
                };
                let p = inst.curve.p;
                let nx = map.nx.eval_scalar_raw(px, p);
                let dx = map.dx.eval_scalar_raw(px, p);
                let ny = map.ny.eval_scalar_raw(px, p);
                let dy = map.dy.eval_scalar_raw(px, p);
                let rx = mul_mod_raw(nx, inv_mod_general(dx, p).unwrap(), p);
                let ry = mul_mod_raw(
                    py,
                    mul_mod_raw(ny, inv_mod_general(dy, p).unwrap(), p),
                    p,
                );
                assert_eq!(rx, ax, "x([{m}]P) mismatch on {bits}-bit curve");
                assert_eq!(ry, ay, "y([{m}]P) mismatch on {bits}-bit curve");
            }
        }
    }

    #[test]
    fn test_schoof_matches_exact_order_and_elkies_criterion() {
        let mut rng = SplitMix64::new(0xfeed_face_cafe_babe);
        let primes = [2u64, 3, 5, 7, 11, 13];
        for &bits in &[12u32, 13, 14, 15, 16] {
            let inst = generate_prime_order_curve(bits, &mut rng);
            let sr = schoof_count_order(&inst.curve, &primes);
            assert_eq!(sr.order_schoof, inst.order_n, "Schoof order mismatch at {bits}b");
            assert_eq!(sr.trace_crt, inst.trace_exact);
            let mut c = CostCounter::default();
            let div = DivPolys::build(&inst.curve, 15, &mut c);
            let mut maps = vec![
                MulMap {
                    nx: Poly::zero(),
                    dx: Poly::zero(),
                    ny: Poly::zero(),
                    dy: Poly::zero(),
                };
                13
            ];
            for (m, slot) in maps.iter_mut().enumerate().skip(1) {
                *slot = div.mul_map(m, &mut c);
            }
            for &(ell, t_ell) in &sr.trace_mod {
                if ell == 2 {
                    continue;
                }
                let ea = analyze_elkies_atkin(&inst.curve, &div, &maps, ell, t_ell, &mut rng);
                assert!(
                    ea.criterion_matches,
                    "Elkies-Atkin mismatch at bits={bits} ell={ell} chi={}",
                    ea.legendre_disc
                );
            }
        }
    }

    #[test]
    fn test_composite_pohlig_hellman_and_div_root_detector() {
        let mut rng = SplitMix64::new(0x0bad_c0de_1337_4242);
        let inst = generate_composite_curve(15, 15015, &mut rng);
        let mut c = CostCounter::default();
        let div = DivPolys::build(&inst.curve, 15, &mut c);
        for &ell in &[3u64, 5, 7, 11, 13] {
            let map = div.mul_map(ell as usize, &mut c);
            // k == 0 mod ell
            let k0 = ell * (1 + rng.gen_range(inst.order_n / ell - 1));
            let q0 = inst.curve.scalar_mul(inst.generator, k0, &mut c);
            if let Point::Aff(xq0, yq0) = q0 {
                if yq0 != 0 {
                    let (r0, _) =
                        pohlig_hellman_mod_ell(&inst.curve, inst.generator, q0, inst.order_n, ell);
                    assert_eq!(r0, 0);
                    let (cnt0, _) = ell_division_fp_roots(&map, xq0, inst.curve.p, &mut c);
                    assert_eq!(cnt0, ell as usize, "expected {ell} roots when k==0 mod {ell}");
                }
            }
            // k != 0 mod ell
            let k1 = ell * (1 + rng.gen_range(inst.order_n / ell - 2)) + 1;
            let q1 = inst.curve.scalar_mul(inst.generator, k1, &mut c);
            if let Point::Aff(xq1, yq1) = q1 {
                if yq1 != 0 {
                    let (r1, _) =
                        pohlig_hellman_mod_ell(&inst.curve, inst.generator, q1, inst.order_n, ell);
                    assert_eq!(r1, 1);
                    let (cnt1, _) = ell_division_fp_roots(&map, xq1, inst.curve.p, &mut c);
                    assert_eq!(cnt1, 0, "expected 0 roots when k!=0 mod {ell}");
                }
            }
        }
    }

    #[test]
    fn test_prime_order_unique_ell_division_root_and_rho() {
        let mut rng = SplitMix64::new(0xaaaa_bbbb_cccc_dddd);
        let inst = generate_prime_order_curve(14, &mut rng);
        let mut c = CostCounter::default();
        let div = DivPolys::build(&inst.curve, 15, &mut c);
        for &ell in &[2u64, 3, 5, 7, 11, 13] {
            let map = div.mul_map(ell as usize, &mut c);
            let ell_inv = inv_mod_general(ell, inst.order_n).unwrap();
            for r in 0..ell {
                let k = (ell * 3 + r) % inst.order_n;
                if k == 0 {
                    continue;
                }
                let q = inst.curve.scalar_mul(inst.generator, k, &mut c);
                let xq = match q {
                    Point::Aff(x, _) => x,
                    Point::Inf => unreachable!(),
                };
                let (cnt, root_opt) = ell_division_fp_roots(&map, xq, inst.curve.p, &mut c);
                assert_eq!(cnt, 1, "prime-order must have exactly 1 F_p-root for ell={ell}");
                let expected = inst.curve.scalar_mul(q, ell_inv, &mut c);
                let ex = match expected {
                    Point::Aff(x, _) => x,
                    Point::Inf => unreachable!(),
                };
                assert_eq!(root_opt, Some(ex));
            }
        }
        let k_secret = 1 + rng.gen_range(inst.order_n - 1);
        let q = inst.curve.scalar_mul(inst.generator, k_secret, &mut c);
        let rho = pollard_rho_w16(&inst.curve, inst.generator, q, inst.order_n, &mut rng);
        assert!(rho.verified);
        assert_eq!(rho.k_rec, k_secret);
    }

    #[test]
    fn test_bsgs_matches_legendre_order() {
        let mut rng = SplitMix64::new(0x5555_6666_7777_8888);
        let p = sample_prime_of_bits(14, &mut rng);
        let curve = Curve { p, a: 7, b: 19 };
        assert!(curve.is_nonsingular());
        let o_leg = curve.exact_order_legendre();
        let o_bsgs = curve.exact_order_bsgs(&mut rng);
        assert_eq!(o_leg, o_bsgs);
    }
}
