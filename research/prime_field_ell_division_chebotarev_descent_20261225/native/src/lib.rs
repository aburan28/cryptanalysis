#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet};
use std::time::Instant;

/// Deterministic SplitMix64 PRNG matching `splitmix64-v1`.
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

    pub fn gen_range(&mut self, upper: u64) -> u64 {
        assert!(upper > 0);
        let zone = u64::MAX - (u64::MAX % upper);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % upper;
            }
        }
    }

    pub fn shuffle<T>(&mut self, slice: &mut [T]) {
        let n = slice.len();
        for i in (1..n).rev() {
            let j = self.gen_range((i + 1) as u64) as usize;
            slice.swap(i, j);
        }
    }
}

/// Exact counted F_p operation meter (`ops30 = fmul + 30 * finv`).
#[derive(Clone, Copy, Debug, Default)]
pub struct Cost {
    pub fmul: u64,
    pub finv: u64,
}

impl Cost {
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }

    pub fn add_assign(&mut self, other: Cost) {
        self.fmul += other.fmul;
        self.finv += other.finv;
    }
}

// ---------------------------------------------------------------------------
// Exact F_p arithmetic
// ---------------------------------------------------------------------------

#[inline]
pub fn add_mod(a: u64, b: u64, p: u64) -> u64 {
    let s = a as u128 + b as u128;
    let p128 = p as u128;
    if s >= p128 {
        (s - p128) as u64
    } else {
        s as u64
    }
}

#[inline]
pub fn sub_mod(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, p: u64) -> u64 {
    if p < (1u64 << 31) {
        (a * b) % p
    } else {
        ((a as u128 * b as u128) % p as u128) as u64
    }
}

#[inline]
pub fn mul_mod_c(a: u64, b: u64, p: u64, c: &mut Cost) -> u64 {
    c.fmul += 1;
    if p < (1u64 << 31) {
        (a * b) % p
    } else {
        ((a as u128 * b as u128) % p as u128) as u64
    }
}

pub fn pow_mod(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mul_mod(acc, base, p);
        }
        exp >>= 1;
        if exp > 0 {
            base = mul_mod(base, base, p);
        }
    }
    acc
}

pub fn pow_mod_c(mut base: u64, mut exp: u64, p: u64, c: &mut Cost) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mul_mod_c(acc, base, p, c);
        }
        exp >>= 1;
        if exp > 0 {
            base = mul_mod_c(base, base, p, c);
        }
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

#[inline]
pub fn inv_mod_c(a: u64, p: u64, c: &mut Cost) -> Option<u64> {
    c.finv += 1;
    inv_mod(a, p)
}

pub fn legendre(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let v = pow_mod(a, (p - 1) / 2, p);
    if v == 1 {
        1
    } else {
        -1
    }
}

pub fn tonelli_shanks_c(n: u64, p: u64, c: &mut Cost) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(n);
    }
    if pow_mod_c(n, (p - 1) / 2, p, c) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod_c(n, (p + 1) / 4, p, c));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q & 1 == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while pow_mod_c(z, (p - 1) / 2, p, c) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c_val = pow_mod_c(z, q, p, c);
    let mut t = pow_mod_c(n, q, p, c);
    let mut r = pow_mod_c(n, q.div_ceil(2), p, c);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mul_mod_c(t, t, p, c);
        while tt != 1 {
            tt = mul_mod_c(tt, tt, p, c);
            i += 1;
        }
        let b = pow_mod_c(c_val, 1u64 << (m - i - 1), p, c);
        m = i;
        c_val = mul_mod_c(b, b, p, c);
        t = mul_mod_c(t, c_val, p, c);
        r = mul_mod_c(r, b, p, c);
    }
    Some(r)
}

pub fn tonelli_shanks(n: u64, p: u64) -> Option<u64> {
    let mut dummy = Cost::default();
    tonelli_shanks_c(n, p, &mut dummy)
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
    for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if a.is_multiple_of(n) {
            continue;
        }
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut comp = true;
        for _ in 1..s {
            x = mul_mod(x, x, n);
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

pub fn factor_u64(mut n: u64) -> Vec<(u64, u32)> {
    let mut out = Vec::new();
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            let mut e = 0u32;
            while n.is_multiple_of(d) {
                n /= d;
                e += 1;
            }
            out.push((d, e));
        }
        d = if d == 2 { 3 } else { d + 2 };
    }
    if n > 1 {
        out.push((n, 1));
    }
    out
}

pub fn multiplicative_order(a: u64, n: u64) -> u64 {
    assert!(gcd_u64(a % n, n) == 1);
    let mut ord = n - 1; // caller uses prime n
    let factors = factor_u64(ord);
    for (q, e) in factors {
        for _ in 0..e {
            if pow_mod(a, ord / q, n) == 1 {
                ord /= q;
            } else {
                break;
            }
        }
    }
    ord
}

// ---------------------------------------------------------------------------
// Short Weierstrass Elliptic Curve over F_p
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub trace: i64,
}

impl Curve {
    pub fn is_nonsingular(p: u64, a: u64, b: u64) -> bool {
        let a3 = mul_mod(mul_mod(a, a, p), a, p);
        let b2 = mul_mod(b, b, p);
        let disc = add_mod(mul_mod(4, a3, p), mul_mod(27, b2, p), p);
        disc != 0
    }

    pub fn rhs(&self, x: u64) -> u64 {
        let x2 = mul_mod(x, x, self.p);
        let x3 = mul_mod(x2, x, self.p);
        let ax = mul_mod(self.a, x, self.p);
        add_mod(add_mod(x3, ax, self.p), self.b, self.p)
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => mul_mod(y, y, self.p) == self.rhs(x),
        }
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => {
                if y == 0 {
                    Point::Affine(x, 0)
                } else {
                    Point::Affine(x, self.p - y)
                }
            }
        }
    }

    pub fn add_c(&self, p1: Point, p2: Point, c: &mut Cost) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (q, Point::Inf) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                let p = self.p;
                if x1 == x2 {
                    if add_mod(y1, y2, p) == 0 {
                        return Point::Inf;
                    }
                    // Double
                    let x1_2 = mul_mod_c(x1, x1, p, c);
                    let num = add_mod(add_mod(x1_2, add_mod(x1_2, x1_2, p), p), self.a, p);
                    let den = add_mod(y1, y1, p);
                    let inv = inv_mod_c(den, p, c).expect("y != 0");
                    let lam = mul_mod_c(num, inv, p, c);
                    let lam2 = mul_mod_c(lam, lam, p, c);
                    let x3 = sub_mod(sub_mod(lam2, x1, p), x2, p);
                    let dx = sub_mod(x1, x3, p);
                    let y3 = sub_mod(mul_mod_c(lam, dx, p, c), y1, p);
                    Point::Affine(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, p);
                    let den = sub_mod(x2, x1, p);
                    let inv = inv_mod_c(den, p, c).expect("x1 != x2");
                    let lam = mul_mod_c(num, inv, p, c);
                    let lam2 = mul_mod_c(lam, lam, p, c);
                    let x3 = sub_mod(sub_mod(lam2, x1, p), x2, p);
                    let dx = sub_mod(x1, x3, p);
                    let y3 = sub_mod(mul_mod_c(lam, dx, p, c), y1, p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        let mut dummy = Cost::default();
        self.add_c(p1, p2, &mut dummy)
    }

    pub fn sub(&self, p1: Point, p2: Point) -> Point {
        self.add(p1, self.neg(p2))
    }

    pub fn mul_scalar_c(&self, mut base: Point, mut k: u64, c: &mut Cost) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_c(acc, base, c);
            }
            k >>= 1;
            if k > 0 {
                base = self.add_c(base, base, c);
            }
        }
        acc
    }

    pub fn mul_scalar(&self, base: Point, k: u64) -> Point {
        let mut dummy = Cost::default();
        self.mul_scalar_c(base, k, &mut dummy)
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> Point {
        loop {
            let x = rng.gen_range(self.p);
            let rhs = self.rhs(x);
            if let Some(mut y) = tonelli_shanks(rhs, self.p) {
                if y != 0 && (rng.next_u64() & 1 == 1) {
                    y = self.p - y;
                }
                return Point::Affine(x, y);
            }
        }
    }

    pub fn point_order(&self, pt: Point, group_order: u64) -> u64 {
        let mut ord = group_order;
        let factors = factor_u64(ord);
        for (q, e) in factors {
            for _ in 0..e {
                if self.mul_scalar(pt, ord / q) == Point::Inf {
                    ord /= q;
                } else {
                    break;
                }
            }
        }
        ord
    }
}

/// Exact BSGS multiple in Hasse interval `[p+1 - 2*sqrt(p), p+1 + 2*sqrt(p)]` for one point.
fn hasse_multiples_for_point(curve: &Curve, pt: Point) -> Vec<u64> {
    let p = curve.p;
    let bound = (2.0 * (p as f64).sqrt()).floor() as u64 + 1;
    let lo = (p + 1).saturating_sub(bound);
    let hi = p + 1 + bound;
    let span = hi - lo + 1;
    let m = (span as f64).sqrt().ceil() as u64 + 1;

    let mut table: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = Point::Inf;
    for j in 0..m {
        table.entry(cur).or_insert(j);
        cur = curve.add(cur, pt);
    }
    let step = curve.mul_scalar(pt, m);
    let mut giant = curve.mul_scalar(pt, lo);
    let mut found = Vec::new();
    let max_i = span / m + 2;
    for i in 0..=max_i {
        let neg_giant = curve.neg(giant);
        if let Some(&j) = table.get(&neg_giant) {
            let cand = lo + i * m + j;
            if cand >= lo && cand <= hi && curve.mul_scalar(pt, cand) == Point::Inf {
                found.push(cand);
            }
        }
        giant = curve.add(giant, step);
    }
    found.sort_unstable();
    found.dedup();
    found
}

/// Exact `#E(F_p)` using Mestre's twist-pair BSGS (fast and 100% exact).
pub fn count_curve_order_exact(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> u64 {
    let c = Curve {
        p,
        a,
        b,
        order: 0,
        trace: 0,
    };
    let bound = (2.0 * (p as f64).sqrt()).floor() as u64 + 1;
    let lo = (p + 1).saturating_sub(bound);
    let hi = p + 1 + bound;

    // Find a quadratic non-residue d for the quadratic twist E^d: y^2 = x^3 + a d^2 x + b d^3.
    let mut d = 2u64;
    while legendre(d, p) != -1 {
        d += 1;
    }
    let d2 = mul_mod(d, d, p);
    let d3 = mul_mod(d2, d, p);
    let twist = Curve {
        p,
        a: mul_mod(a, d2, p),
        b: mul_mod(b, d3, p),
        order: 0,
        trace: 0,
    };

    let mut cands: Option<Vec<u64>> = None;
    for iter in 0..64 {
        let use_twist = iter & 1 == 1;
        let cur_curve = if use_twist { &twist } else { &c };
        let pt = cur_curve.random_point(rng);
        let mults = hasse_multiples_for_point(cur_curve, pt);
        let mapped: Vec<u64> = if use_twist {
            mults
                .into_iter()
                .filter_map(|nt| {
                    let two_p1 = 2 * (p + 1);
                    if two_p1 >= nt {
                        let n = two_p1 - nt;
                        if n >= lo && n <= hi {
                            return Some(n);
                        }
                    }
                    None
                })
                .collect()
        } else {
            mults
        };
        cands = Some(match cands {
            None => mapped,
            Some(prev) => {
                let set: HashSet<u64> = mapped.into_iter().collect();
                prev.into_iter().filter(|x| set.contains(x)).collect()
            }
        });
        if let Some(ref v) = cands {
            if v.len() == 1 {
                return v[0];
            }
        }
    }
    // Deterministic fallback: exact Legendre sum (only reached if tiny p or extreme degeneracy).
    let mut total: i64 = (p + 1) as i64;
    for x in 0..p {
        total += legendre(c.rhs(x), p) as i64;
    }
    total as u64
}

pub fn count_curve_order_legendre(p: u64, a: u64, b: u64) -> u64 {
    let c = Curve {
        p,
        a,
        b,
        order: 0,
        trace: 0,
    };
    let mut total: i64 = (p + 1) as i64;
    for x in 0..p {
        total += legendre(c.rhs(x), p) as i64;
    }
    total as u64
}

// ---------------------------------------------------------------------------
// Exact Univariate Polynomials over F_p[X]
// ---------------------------------------------------------------------------

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Poly {
    pub coeffs: Vec<u64>, // little-endian: coeffs[i] is coeff of X^i
    pub p: u64,
}

impl Poly {
    pub fn zero(p: u64) -> Self {
        Self {
            coeffs: Vec::new(),
            p,
        }
    }

    pub fn constant(c: u64, p: u64) -> Self {
        let v = c % p;
        if v == 0 {
            Self::zero(p)
        } else {
            Self {
                coeffs: vec![v],
                p,
            }
        }
    }

    pub fn x_poly(p: u64) -> Self {
        Self {
            coeffs: vec![0, 1],
            p,
        }
    }

    pub fn from_coeffs(mut coeffs: Vec<u64>, p: u64) -> Self {
        for c in &mut coeffs {
            *c %= p;
        }
        let mut poly = Self { coeffs, p };
        poly.trim();
        poly
    }

    pub fn trim(&mut self) {
        while matches!(self.coeffs.last(), Some(&0)) {
            self.coeffs.pop();
        }
    }

    pub fn is_zero(&self) -> bool {
        self.coeffs.is_empty()
    }

    pub fn deg(&self) -> usize {
        if self.coeffs.is_empty() {
            0
        } else {
            self.coeffs.len() - 1
        }
    }

    pub fn lc(&self) -> u64 {
        *self.coeffs.last().unwrap_or(&0)
    }

    pub fn coeff(&self, i: usize) -> u64 {
        *self.coeffs.get(i).unwrap_or(&0)
    }

    pub fn add(&self, other: &Self) -> Self {
        let p = self.p;
        let len = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; len];
        for (i, slot) in out.iter_mut().enumerate() {
            *slot = add_mod(self.coeff(i), other.coeff(i), p);
        }
        let mut r = Self { coeffs: out, p };
        r.trim();
        r
    }

    pub fn sub(&self, other: &Self) -> Self {
        let p = self.p;
        let len = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; len];
        for (i, slot) in out.iter_mut().enumerate() {
            *slot = sub_mod(self.coeff(i), other.coeff(i), p);
        }
        let mut r = Self { coeffs: out, p };
        r.trim();
        r
    }

    pub fn scale_c(&self, s: u64, cost: &mut Cost) -> Self {
        let s = s % self.p;
        if s == 0 || self.is_zero() {
            return Self::zero(self.p);
        }
        let out: Vec<u64> = self
            .coeffs
            .iter()
            .map(|&v| mul_mod_c(v, s, self.p, cost))
            .collect();
        let mut r = Self {
            coeffs: out,
            p: self.p,
        };
        r.trim();
        r
    }

    pub fn scale(&self, s: u64) -> Self {
        let mut dummy = Cost::default();
        self.scale_c(s, &mut dummy)
    }

    pub fn mul_x(&self) -> Self {
        if self.is_zero() {
            return Self::zero(self.p);
        }
        let mut out = Vec::with_capacity(self.coeffs.len() + 1);
        out.push(0);
        out.extend_from_slice(&self.coeffs);
        Self {
            coeffs: out,
            p: self.p,
        }
    }

    pub fn mul_c(&self, other: &Self, cost: &mut Cost) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero(self.p);
        }
        let p = self.p;
        let mut out = vec![0u64; self.coeffs.len() + other.coeffs.len() - 1];
        for (i, &a) in self.coeffs.iter().enumerate() {
            if a == 0 {
                continue;
            }
            for (j, &b) in other.coeffs.iter().enumerate() {
                if b == 0 {
                    continue;
                }
                let prod = mul_mod_c(a, b, p, cost);
                out[i + j] = add_mod(out[i + j], prod, p);
            }
        }
        let mut r = Self { coeffs: out, p };
        r.trim();
        r
    }

    pub fn mul(&self, other: &Self) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero(self.p);
        }
        let p = self.p;
        if p < (1u64 << 25) && self.coeffs.len().min(other.coeffs.len()) <= 256 {
            let mut out = vec![0u64; self.coeffs.len() + other.coeffs.len() - 1];
            for (i, &a) in self.coeffs.iter().enumerate() {
                if a == 0 {
                    continue;
                }
                for (j, &b) in other.coeffs.iter().enumerate() {
                    out[i + j] += a * b;
                }
            }
            for v in &mut out {
                *v %= p;
            }
            let mut r = Self { coeffs: out, p };
            r.trim();
            return r;
        }
        let mut dummy = Cost::default();
        self.mul_c(other, &mut dummy)
    }

    pub fn make_monic_c(&self, cost: &mut Cost) -> Self {
        if self.is_zero() {
            return Self::zero(self.p);
        }
        let lc = self.lc();
        if lc == 1 {
            return self.clone();
        }
        let inv = inv_mod_c(lc, self.p, cost).expect("nonzero lc");
        self.scale_c(inv, cost)
    }

    pub fn make_monic(&self) -> Self {
        let mut dummy = Cost::default();
        self.make_monic_c(&mut dummy)
    }

    pub fn div_rem_c(&self, divisor: &Self, cost: &mut Cost) -> (Self, Self) {
        assert!(!divisor.is_zero(), "division by zero polynomial");
        let p = self.p;
        if self.is_zero() || self.coeffs.len() < divisor.coeffs.len() {
            return (Self::zero(p), self.clone());
        }
        let d_deg = divisor.deg();
        let inv_lc = if divisor.lc() == 1 {
            1
        } else {
            inv_mod_c(divisor.lc(), p, cost).expect("nonzero lc")
        };
        let mut rem = self.coeffs.clone();
        let q_len = self.coeffs.len() - divisor.coeffs.len() + 1;
        let mut quot = vec![0u64; q_len];
        for i in (0..q_len).rev() {
            let lead = rem[i + d_deg];
            if lead == 0 {
                continue;
            }
            let factor = if inv_lc == 1 {
                lead
            } else {
                mul_mod_c(lead, inv_lc, p, cost)
            };
            quot[i] = factor;
            for j in 0..=d_deg {
                let dv = divisor.coeffs[j];
                if dv == 0 {
                    continue;
                }
                let sub_val = mul_mod_c(factor, dv, p, cost);
                rem[i + j] = sub_mod(rem[i + j], sub_val, p);
            }
        }
        let mut q = Self { coeffs: quot, p };
        let mut r = Self { coeffs: rem, p };
        q.trim();
        r.trim();
        (q, r)
    }

    pub fn div_rem(&self, divisor: &Self) -> (Self, Self) {
        assert!(!divisor.is_zero(), "division by zero polynomial");
        let p = self.p;
        if self.is_zero() || self.coeffs.len() < divisor.coeffs.len() {
            return (Self::zero(p), self.clone());
        }
        let d_deg = divisor.deg();
        let q_len = self.coeffs.len() - divisor.coeffs.len() + 1;
        if p < (1u64 << 24) && q_len <= 256 {
            let inv_lc = if divisor.lc() == 1 {
                1
            } else {
                inv_mod(divisor.lc(), p).expect("nonzero lc")
            };
            let mut rem = self.coeffs.clone();
            let mut quot = vec![0u64; q_len];
            for i in (0..q_len).rev() {
                let lead = rem[i + d_deg] % p;
                rem[i + d_deg] = 0;
                if lead == 0 {
                    continue;
                }
                let factor = if inv_lc == 1 {
                    lead
                } else {
                    (lead * inv_lc) % p
                };
                quot[i] = factor;
                let neg_factor = p - factor;
                for j in 0..d_deg {
                    rem[i + j] += neg_factor * divisor.coeffs[j];
                }
            }
            for v in rem.iter_mut().take(d_deg) {
                *v %= p;
            }
            rem.truncate(d_deg);
            let mut q = Self { coeffs: quot, p };
            let mut r = Self { coeffs: rem, p };
            q.trim();
            r.trim();
            return (q, r);
        }
        let mut dummy = Cost::default();
        self.div_rem_c(divisor, &mut dummy)
    }

    pub fn rem_c(&self, divisor: &Self, cost: &mut Cost) -> Self {
        self.div_rem_c(divisor, cost).1
    }

    pub fn rem(&self, divisor: &Self) -> Self {
        self.div_rem(divisor).1
    }

    pub fn gcd_c(&self, other: &Self, cost: &mut Cost) -> Self {
        let mut a = self.clone();
        let mut b = other.clone();
        while !b.is_zero() {
            let r = a.rem_c(&b, cost);
            a = b;
            b = r;
        }
        a.make_monic_c(cost)
    }

    pub fn gcd(&self, other: &Self) -> Self {
        let mut dummy = Cost::default();
        self.gcd_c(other, &mut dummy)
    }

    pub fn eval(&self, x: u64) -> u64 {
        let mut acc = 0u64;
        for &c in self.coeffs.iter().rev() {
            acc = add_mod(mul_mod(acc, x, self.p), c, self.p);
        }
        acc
    }

    pub fn deriv(&self) -> Self {
        if self.coeffs.len() <= 1 {
            return Self::zero(self.p);
        }
        let mut out = Vec::with_capacity(self.coeffs.len() - 1);
        for (i, &c) in self.coeffs.iter().enumerate().skip(1) {
            out.push(mul_mod(c, i as u64, self.p));
        }
        let mut r = Self {
            coeffs: out,
            p: self.p,
        };
        r.trim();
        r
    }

    /// Compute `base^exp mod modulus` via binary powering.
    pub fn pow_mod_c(base: &Self, mut exp: u64, modulus: &Self, cost: &mut Cost) -> Self {
        let mut res = Self::constant(1, modulus.p);
        let mut cur = base.rem_c(modulus, cost);
        while exp > 0 {
            if exp & 1 == 1 {
                res = res.mul_c(&cur, cost).rem_c(modulus, cost);
            }
            exp >>= 1;
            if exp > 0 {
                cur = cur.mul_c(&cur, cost).rem_c(modulus, cost);
            }
        }
        res
    }

    pub fn pow_mod(base: &Self, exp: u64, modulus: &Self) -> Self {
        let mut dummy = Cost::default();
        Self::pow_mod_c(base, exp, modulus, &mut dummy)
    }

    /// Exact resultant Res(A, B) mod p via Euclidean remainder sequence.
    pub fn resultant(a: &Self, b: &Self) -> u64 {
        let p = a.p;
        if a.is_zero() || b.is_zero() {
            return 0;
        }
        let mut f = a.clone();
        let mut g = b.clone();
        let mut acc = 1u64;
        while g.deg() > 0 {
            let m = f.deg();
            let n = g.deg();
            let r = f.rem(&g);
            if r.is_zero() {
                return 0;
            }
            let r_deg = r.deg();
            if (m * n) & 1 == 1 {
                acc = sub_mod(0, acc, p);
            }
            let scale = pow_mod(g.lc(), (m - r_deg) as u64, p);
            acc = mul_mod(acc, scale, p);
            f = g;
            g = r;
        }
        // Now g is nonzero constant.
        let c0 = g.coeff(0);
        mul_mod(acc, pow_mod(c0, f.deg() as u64, p), p)
    }

    /// Exact discriminant `disc(H) = (-1)^{D(D-1)/2} * Res(H, H') / lc(H)` mod p.
    pub fn discriminant(&self) -> u64 {
        assert!(!self.is_zero() && self.deg() >= 1);
        let d = self.deg();
        let deriv = self.deriv();
        let res = Self::resultant(self, &deriv);
        let inv_lc = inv_mod(self.lc(), self.p).expect("nonzero lc");
        let mut val = mul_mod(res, inv_lc, self.p);
        if ((d * (d - 1)) / 2) & 1 == 1 {
            val = sub_mod(0, val, self.p);
        }
        val
    }

    /// Trace (sum of roots) of monic polynomial of degree D >= 1: `-coeff_{D-1} mod p`.
    pub fn trace_monic(&self) -> u64 {
        assert!(!self.is_zero() && self.deg() >= 1 && self.lc() == 1);
        let d = self.deg();
        sub_mod(0, self.coeff(d - 1), self.p)
    }
}

/// Exact Distinct-Degree Factorization (DDF) of a monic squarefree polynomial `g` over F_p[X]
/// using the exact precomputed Frobenius map matrix `R_j(X) = X^{j p} mod g(X)`.
pub fn ddf_frobenius_matrix(g: &Poly) -> Vec<(usize, Poly)> {
    assert!(!g.is_zero() && g.deg() >= 1);
    let p = g.p;
    let g_monic = g.make_monic();
    let big_d = g_monic.deg();
    let x = Poly::x_poly(p);
    let u = Poly::pow_mod(&x, p, &g_monic);

    // Precompute R_j(X) = u(X)^j mod g_monic for j = 0..big_d.
    let mut rows: Vec<Poly> = Vec::with_capacity(big_d);
    rows.push(Poly::constant(1, p));
    if big_d > 1 {
        rows.push(u.clone());
        for j in 2..big_d {
            let next = rows[j - 1].mul(&u).rem(&g_monic);
            rows.push(next);
        }
    }

    let mut f_cur = g_monic;
    let mut h = x.rem(&f_cur);
    let mut out = Vec::new();
    let mut d = 1usize;

    while !f_cur.is_zero() && f_cur.deg() >= 2 * d {
        // Compute h <- h^p mod f_cur using Frobenius rows (exact since f_cur | g_monic).
        let mut acc = vec![0u64; big_d];
        if p < (1u64 << 25) && big_d <= 256 {
            for (j, &hj) in h.coeffs.iter().enumerate() {
                if hj == 0 {
                    continue;
                }
                for (k, &rk) in rows[j].coeffs.iter().enumerate() {
                    acc[k] += hj * rk;
                }
            }
            for v in &mut acc {
                *v %= p;
            }
        } else {
            for (j, &hj) in h.coeffs.iter().enumerate() {
                if hj == 0 {
                    continue;
                }
                for (k, &rk) in rows[j].coeffs.iter().enumerate() {
                    if rk == 0 {
                        continue;
                    }
                    acc[k] = add_mod(acc[k], mul_mod(hj, rk, p), p);
                }
            }
        }
        let h_full = Poly::from_coeffs(acc, p);
        h = h_full.rem(&f_cur);

        let diff = h.sub(&x);
        let g_d = diff.gcd(&f_cur);
        if g_d.deg() > 0 {
            assert_eq!(g_d.deg() % d, 0, "DDF block degree must be multiple of d");
            let (q, rem) = f_cur.div_rem(&g_d);
            assert!(rem.is_zero());
            out.push((d, g_d));
            f_cur = q.make_monic();
            if !f_cur.is_zero() && f_cur.deg() > 0 {
                h = h.rem(&f_cur);
            }
        }
        d += 1;
    }

    if !f_cur.is_zero() && f_cur.deg() > 0 {
        out.push((f_cur.deg(), f_cur.make_monic()));
    }
    out
}

/// Direct binary-powering DDF (independent reference cross-check).
pub fn ddf_direct_powering(g: &Poly) -> Vec<(usize, Poly)> {
    assert!(!g.is_zero() && g.deg() >= 1);
    let p = g.p;
    let x = Poly::x_poly(p);
    let mut f_cur = g.make_monic();
    let mut h = x.rem(&f_cur);
    let mut out = Vec::new();
    let mut d = 1usize;

    while !f_cur.is_zero() && f_cur.deg() >= 2 * d {
        h = Poly::pow_mod(&h, p, &f_cur);
        let diff = h.sub(&x);
        let g_d = diff.gcd(&f_cur);
        if g_d.deg() > 0 {
            assert_eq!(g_d.deg() % d, 0);
            let (q, rem) = f_cur.div_rem(&g_d);
            assert!(rem.is_zero());
            out.push((d, g_d));
            f_cur = q.make_monic();
            if !f_cur.is_zero() && f_cur.deg() > 0 {
                h = h.rem(&f_cur);
            }
        }
        d += 1;
    }
    if !f_cur.is_zero() && f_cur.deg() > 0 {
        out.push((f_cur.deg(), f_cur.make_monic()));
    }
    out
}

/// Convert DDF blocks `(d, H_d)` into the sorted multiset of irreducible factor degrees.
pub fn degree_partition(blocks: &[(usize, Poly)]) -> Vec<usize> {
    let mut part = Vec::new();
    for (d, poly) in blocks {
        let count = poly.deg() / d;
        for _ in 0..count {
            part.push(*d);
        }
    }
    part.sort_unstable();
    part
}

// ---------------------------------------------------------------------------
// Exact ell-Division Polynomials for ell in {2, 3, 5, 7}
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct DivPolySet {
    pub p: u64,
    pub f: Poly,
    pub psi_reduced: Vec<Poly>, // g_0..=g_8
    pub phi_2: Poly,
    pub psi2_sq: Poly,
    pub phi_3: Poly,
    pub psi3_sq: Poly,
    pub phi_5: Poly,
    pub psi5_sq: Poly,
    pub phi_7: Poly,
    pub psi7_sq: Poly,
}

impl DivPolySet {
    pub fn build(curve: &Curve) -> Self {
        let p = curve.p;
        let a = curve.a % p;
        let b = curve.b % p;
        let f = Poly::from_coeffs(vec![b, a, 0, 1], p);
        let four_f = f.scale(4);
        let sixteen_f2 = four_f.mul(&four_f);

        let g0 = Poly::zero(p);
        let g1 = Poly::constant(1, p);
        let g2 = Poly::constant(1, p);

        // g3 = 3 X^4 + 6 A X^2 + 12 B X - A^2
        let a2 = mul_mod(a, a, p);
        let a3 = mul_mod(a2, a, p);
        let ab = mul_mod(a, b, p);
        let b2 = mul_mod(b, b, p);
        let g3 = Poly::from_coeffs(
            vec![sub_mod(0, a2, p), mul_mod(12, b, p), mul_mod(6, a, p), 0, 3],
            p,
        );

        // g4 = 2 * (X^6 + 5 A X^4 + 20 B X^3 - 5 A^2 X^2 - 4 A B X - 8 B^2 - A^3)
        let c0 = sub_mod(sub_mod(0, mul_mod(8, b2, p), p), a3, p);
        let c1 = sub_mod(0, mul_mod(4, ab, p), p);
        let c2 = sub_mod(0, mul_mod(5, a2, p), p);
        let c3 = mul_mod(20, b, p);
        let c4 = mul_mod(5, a, p);
        let g4 = Poly::from_coeffs(vec![c0, c1, c2, c3, c4, 0, 1], p).scale(2);

        // g5 = 16 f^2 g4 g2^3 - g1 g3^3
        let g3_sq = g3.mul(&g3);
        let g3_cu = g3_sq.mul(&g3);
        let g5 = sixteen_f2.mul(&g4).sub(&g3_cu);

        // g6 = g3 * (g5 g2^2 - g1 g4^2)
        let g4_sq = g4.mul(&g4);
        let g6 = g3.mul(&g5.sub(&g4_sq));

        // g7 = g5 g3^3 - 16 f^2 g2 g4^3
        let g4_cu = g4_sq.mul(&g4);
        let g7 = g5.mul(&g3_cu).sub(&sixteen_f2.mul(&g4_cu));

        // g8 = g4 * (g6 g3^2 - g2 g5^2)
        let g5_sq = g5.mul(&g5);
        let g8 = g4.mul(&g6.mul(&g3_sq).sub(&g5_sq));

        // phi_ell and psi_ell^2
        let psi2_sq = four_f.clone();
        let phi_2 = psi2_sq.mul_x().sub(&g3);

        let psi3_sq = g3_sq;
        let phi_3 = psi3_sq.mul_x().sub(&four_f.mul(&g4).mul(&g2));

        let psi5_sq = g5_sq;
        let phi_5 = psi5_sq.mul_x().sub(&four_f.mul(&g6).mul(&g4));

        let psi7_sq = g7.mul(&g7);
        let phi_7 = psi7_sq.mul_x().sub(&four_f.mul(&g8).mul(&g6));

        Self {
            p,
            f,
            psi_reduced: vec![g0, g1, g2, g3, g4, g5, g6, g7, g8],
            phi_2,
            psi2_sq,
            phi_3,
            psi3_sq,
            phi_5,
            psi5_sq,
            phi_7,
            psi7_sq,
        }
    }

    pub fn phi_and_psi_sq(&self, ell: u64) -> (&Poly, &Poly) {
        match ell {
            2 => (&self.phi_2, &self.psi2_sq),
            3 => (&self.phi_3, &self.psi3_sq),
            5 => (&self.phi_5, &self.psi5_sq),
            7 => (&self.phi_7, &self.psi7_sq),
            _ => panic!("unsupported ell={ell}"),
        }
    }

    pub fn fiber_poly_c(&self, ell: u64, x_q: u64, cost: &mut Cost) -> Poly {
        let (phi, psi_sq) = self.phi_and_psi_sq(ell);
        let scaled = psi_sq.scale_c(x_q, cost);
        phi.sub(&scaled)
    }

    pub fn fiber_poly(&self, ell: u64, x_q: u64) -> Poly {
        let mut dummy = Cost::default();
        self.fiber_poly_c(ell, x_q, &mut dummy)
    }

    /// Count F_p-rational roots via exact `deg(gcd(X^p - X, F_ell(X; x_Q)))` and return the gcd poly.
    pub fn rational_root_gcd_c(&self, ell: u64, x_q: u64, cost: &mut Cost) -> Poly {
        let f_ell = self.fiber_poly_c(ell, x_q, cost);
        let x = Poly::x_poly(self.p);
        let xp = Poly::pow_mod_c(&x, self.p, &f_ell, cost);
        let diff = xp.sub(&x);
        diff.gcd_c(&f_ell, cost)
    }

    pub fn rational_root_gcd(&self, ell: u64, x_q: u64) -> Poly {
        let mut dummy = Cost::default();
        self.rational_root_gcd_c(ell, x_q, &mut dummy)
    }

    /// Blind `[1/ell]Q` point recovery on prime-order curves without knowing N.
    pub fn blind_divide_point_c(&self, curve: &Curve, ell: u64, q: Point, cost: &mut Cost) -> Point {
        match q {
            Point::Inf => Point::Inf,
            Point::Affine(x_q, _) => {
                let g = self.rational_root_gcd_c(ell, x_q, cost);
                assert_eq!(g.deg(), 1, "prime-order blind division must yield linear gcd");
                let x0 = sub_mod(0, g.coeff(0), self.p); // g is monic: X + c0 = 0 -> x0 = -c0
                // Compute y0^2 = x0^3 + A x0 + B (counted)
                let x0_2 = mul_mod_c(x0, x0, self.p, cost);
                let x0_3 = mul_mod_c(x0_2, x0, self.p, cost);
                let ax0 = mul_mod_c(curve.a, x0, self.p, cost);
                let rhs = add_mod(add_mod(x0_3, ax0, self.p), curve.b, self.p);
                let y0 = tonelli_shanks_c(rhs, self.p, cost).expect("x0 must lift to E(F_p)");
                let cand = Point::Affine(x0, y0);
                if curve.mul_scalar_c(cand, ell, cost) == q {
                    cand
                } else {
                    let neg_cand = curve.neg(cand);
                    debug_assert_eq!(curve.mul_scalar(neg_cand, ell), q);
                    neg_cand
                }
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Curve-Only, Q-Independent GL_2(F_ell) Frobenius Orbit-Length Oracle
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct FrobOrbitOracle {
    pub class_name: &'static str,
    pub orbits: Vec<usize>,
}

fn gl2_orbits(mat: [[u64; 2]; 2], ell: u64) -> Vec<usize> {
    let mut visited = vec![false; (ell * ell) as usize];
    visited[0] = true; // exclude (0, 0)
    let mut orbits = Vec::new();
    for u in 0..ell {
        for v in 0..ell {
            let idx = (u * ell + v) as usize;
            if visited[idx] {
                continue;
            }
            let mut cu = u;
            let mut cv = v;
            let mut len = 0usize;
            while !visited[(cu * ell + cv) as usize] {
                visited[(cu * ell + cv) as usize] = true;
                let nu = (mat[0][0] * cu + mat[0][1] * cv) % ell;
                let nv = (mat[1][0] * cu + mat[1][1] * cv) % ell;
                cu = nu;
                cv = nv;
                len += 1;
            }
            orbits.push(len);
        }
    }
    orbits.sort_unstable();
    orbits
}

/// Computes the exact unsign-quotiented GL_2(F_ell) Frobenius orbit-length multiset
/// on `E[ell] \ {O}` strictly from `(curve, div_polys, ell)` — 100% independent of `Q`.
pub fn curve_only_gl2_orbit_oracle(curve: &Curve, div_polys: &DivPolySet, ell: u64) -> FrobOrbitOracle {
    let t_mod = curve.trace.rem_euclid(ell as i64) as u64;
    let p_mod = curve.p % ell;

    if ell == 2 {
        // For odd prime order N and odd p, chi_2(lam) = lam^2 + lam + 1 (irreducible).
        let mat = [[0, p_mod], [1, t_mod]];
        return FrobOrbitOracle {
            class_name: "irreducible",
            orbits: gl2_orbits(mat, 2),
        };
    }

    // Find roots of lam^2 - t_mod * lam + p_mod = 0 in F_ell.
    let mut roots = Vec::new();
    for r in 0..ell {
        let val = (r * r + p_mod + ell * ell - (t_mod * r) % ell) % ell;
        if val == 0 {
            roots.push(r);
        }
    }

    match roots.len() {
        0 => {
            // Irreducible over F_ell (nonsplit Cartan): companion matrix
            let neg_p = (ell - p_mod) % ell;
            let mat = [[0, neg_p], [1, t_mod]];
            FrobOrbitOracle {
                class_name: "irreducible",
                orbits: gl2_orbits(mat, ell),
            }
        }
        2 => {
            // Split semisimple
            let mat = [[roots[0], 0], [0, roots[1]]];
            FrobOrbitOracle {
                class_name: "split_semisimple",
                orbits: gl2_orbits(mat, ell),
            }
        }
        1 => {
            // Repeated root alpha: distinguish scalar `alpha * I` vs Jordan block
            // strictly from `psi_ell(X) | (X^{p^d} - X)` where `d = ord_{F_ell^*}(alpha)`.
            let alpha = roots[0];
            let mut d = 1usize;
            let mut pow = alpha;
            while pow != 1 {
                pow = (pow * alpha) % ell;
                d += 1;
            }
            let psi = div_polys.psi_reduced[ell as usize].make_monic();
            let x = Poly::x_poly(curve.p);
            let mut h = x.rem(&psi);
            for _ in 0..d {
                h = Poly::pow_mod(&h, curve.p, &psi);
            }
            if h == x.rem(&psi) {
                let mat = [[alpha, 0], [0, alpha]];
                FrobOrbitOracle {
                    class_name: "scalar",
                    orbits: gl2_orbits(mat, ell),
                }
            } else {
                let mat = [[alpha, 1], [0, alpha]];
                FrobOrbitOracle {
                    class_name: "jordan",
                    orbits: gl2_orbits(mat, ell),
                }
            }
        }
        _ => unreachable!(),
    }
}

// ---------------------------------------------------------------------------
// Curve Generators (Deterministic from SplitMix64)
// ---------------------------------------------------------------------------

pub fn sample_prime_of_bits(bits: u32, rng: &mut SplitMix64) -> u64 {
    let lo = 1u64 << (bits - 1);
    let span = 1u64 << (bits - 1);
    loop {
        let mut cand = lo + rng.gen_range(span);
        cand |= 1;
        if cand > 11 && is_prime_u64(cand) {
            return cand;
        }
    }
}

/// Sample a prime-order curve `E(F_p)` with `gcd(2*3*5*7, N) = 1` and `j notin {0, 1728}`.
pub fn sample_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> (Curve, Point) {
    loop {
        let p = sample_prime_of_bits(bits, rng);
        for _ in 0..24 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            if !Curve::is_nonsingular(p, a, b) {
                continue;
            }
            let order = count_curve_order_exact(p, a, b, rng);
            if order > 42 && is_prime_u64(order) && order != p {
                let trace = (p + 1) as i64 - order as i64;
                let curve = Curve {
                    p,
                    a,
                    b,
                    order,
                    trace,
                };
                // Pick deterministic generator != O
                let mut g = curve.random_point(rng);
                while g == Point::Inf {
                    g = curve.random_point(rng);
                }
                assert_eq!(curve.mul_scalar(g, order), Point::Inf);
                return (curve, g);
            }
        }
    }
}

/// Sample a non-prime-order curve with `ell | #E(F_p)` and a base point `P notin [ell]E(F_p)`
/// of order `> 4 * ell` (avoiding 2-torsion). When `want_full_torsion` is true, require
/// full `E[ell] subset E(F_p)` (`ell^2` rational roots); otherwise `E[ell](F_p) ~= Z/ell Z`.
pub fn sample_kummer_control_curve(
    bits: u32,
    ell: u64,
    want_full_torsion: bool,
    rng: &mut SplitMix64,
) -> (Curve, Point, u64, bool) {
    loop {
        let p = sample_prime_of_bits(bits, rng);
        if want_full_torsion && !(p - 1).is_multiple_of(ell) {
            continue;
        }
        for _ in 0..48 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            if !Curve::is_nonsingular(p, a, b) {
                continue;
            }
            let order = count_curve_order_exact(p, a, b, rng);
            if !order.is_multiple_of(ell) || is_prime_u64(order) {
                continue;
            }
            if want_full_torsion && !order.is_multiple_of(ell * ell) {
                continue;
            }
            let trace = (p + 1) as i64 - order as i64;
            let curve = Curve {
                p,
                a,
                b,
                order,
                trace,
            };
            let dp = DivPolySet::build(&curve);
            // Determine whether full E[ell] subset E(F_p) purely from psi_ell / f(X):
            let x = Poly::x_poly(p);
            let full_torsion = if ell == 2 {
                let xp = Poly::pow_mod(&x, p, &dp.f);
                xp.sub(&x).gcd(&dp.f).deg() == 3
            } else {
                let psi = dp.psi_reduced[ell as usize].make_monic();
                let xp = Poly::pow_mod(&x, p, &psi);
                xp.sub(&x).gcd(&psi).deg() == ((ell * ell - 1) / 2) as usize
            };
            if want_full_torsion && !full_torsion {
                continue;
            }
            if !want_full_torsion && full_torsion {
                continue;
            }
            // Pick a base point P with maximal ell-power order (non-circularly: verify order
            // and verify P notin [ell]E(F_p)).
            for _ in 0..32 {
                let pt = curve.random_point(rng);
                if let Point::Affine(_, y) = pt {
                    if y == 0 {
                        continue;
                    }
                } else {
                    continue;
                }
                let ord_p = curve.point_order(pt, order);
                if ord_p <= 4 * ell || !ord_p.is_multiple_of(ell) {
                    continue;
                }
                // Check non-membership in [ell]E(F_p):
                // If cyclic ell-Sylow (!full_torsion), P notin [ell]E iff [order / ell]P != O.
                // If full_torsion with v_ell(order) == 2, E[ell^inf] = (Z/ell)^2 so any point
                // with ell | ord_p is not in [ell]E! If v_ell(order) > 2, verify no point R in
                // E(F_p) satisfies [ell]R = P via exact root count == 0.
                let not_in_ell_e = if !full_torsion {
                    curve.mul_scalar(pt, order / ell) != Point::Inf
                } else if !order.is_multiple_of(ell * ell * ell) {
                    true
                } else {
                    let Point::Affine(xp, _) = pt else { unreachable!() };
                    dp.rational_root_gcd(ell, xp).deg() == 0
                };
                if not_in_ell_e {
                    return (curve, pt, ord_p, full_torsion);
                }
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Statistical Helpers for Panel 2B (Pearson r, Binned MI, FWHT Peak)
// ---------------------------------------------------------------------------

pub fn pearson_abs_r(xs: &[f64], ys: &[f64]) -> f64 {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut dx2 = 0.0;
    let mut dy2 = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        num += dx * dy;
        dx2 += dx * dx;
        dy2 += dy * dy;
    }
    if dx2 <= 1e-18 || dy2 <= 1e-18 {
        return 0.0;
    }
    (num / (dx2 * dy2).sqrt()).abs()
}

pub fn binned_mi_bits(k_bins: &[usize], v_bins: &[usize], nk: usize, nv: usize) -> f64 {
    let n = k_bins.len() as f64;
    let mut joint = vec![0usize; nk * nv];
    let mut ck = vec![0usize; nk];
    let mut cv = vec![0usize; nv];
    for (&kb, &vb) in k_bins.iter().zip(v_bins.iter()) {
        joint[kb * nv + vb] += 1;
        ck[kb] += 1;
        cv[vb] += 1;
    }
    let mut mi = 0.0;
    for kb in 0..nk {
        if ck[kb] == 0 {
            continue;
        }
        let pk = ck[kb] as f64 / n;
        for vb in 0..nv {
            let c = joint[kb * nv + vb];
            if c == 0 {
                continue;
            }
            let pkv = c as f64 / n;
            let pv = cv[vb] as f64 / n;
            mi += pkv * (pkv / (pk * pv)).log2();
        }
    }
    mi.max(0.0)
}

/// Exact power-of-2 Fast Walsh-Hadamard Transform peak `max_{w != 0} |W(w)| / N`.
pub fn fwht_peak(seq: &[f64]) -> f64 {
    let n = seq.len();
    assert!(n.is_power_of_two() && n >= 2);
    let mut a = seq.to_vec();
    let mut h = 1usize;
    while h < n {
        let mut i = 0;
        while i < n {
            for j in i..(i + h) {
                let x = a[j];
                let y = a[j + h];
                a[j] = x + y;
                a[j + h] = x - y;
            }
            i += 2 * h;
        }
        h <<= 1;
    }
    let mut max_abs = 0.0f64;
    for &v in a.iter().skip(1) {
        let av = v.abs();
        if av > max_abs {
            max_abs = av;
        }
    }
    max_abs / (n as f64)
}

pub fn mean_std(vals: &[f64]) -> (f64, f64) {
    let n = vals.len() as f64;
    let m = vals.iter().sum::<f64>() / n;
    let var = vals.iter().map(|&v| (v - m) * (v - m)).sum::<f64>() / (n - 1.0).max(1.0);
    (m, var.sqrt())
}

// ---------------------------------------------------------------------------
// Panel 3 Cold ECDLP Solvers (Pollard Rho W=16, ell-Div Walk Rho, ell-Pullback m=2)
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct SolveMetrics {
    pub k_rec: u64,
    pub verified: bool,
    pub steps: u64,
    pub fmul: u64,
    pub finv: u64,
    pub ops30: u64,
    pub wall_ms: f64,
    pub restarts: u64,
}

/// Standard Teske W=16 Pollard rho with Brent cycle detection.
pub fn solve_pollard_rho_w16(
    curve: &Curve,
    g: Point,
    q: Point,
    walk_width: usize,
    rng: &mut SplitMix64,
) -> SolveMetrics {
    let t0 = Instant::now();
    let n = curve.order;
    let mut cost = Cost::default();
    let mut total_steps = 0u64;
    let mut restarts = 0u64;

    loop {
        // Precompute W=16 branch multipliers M_j = a_j G + b_j Q
        let mut ma = Vec::with_capacity(walk_width);
        let mut mb = Vec::with_capacity(walk_width);
        let mut mp = Vec::with_capacity(walk_width);
        for _ in 0..walk_width {
            let aj = 1 + rng.gen_range(n - 1);
            let bj = 1 + rng.gen_range(n - 1);
            let p1 = curve.mul_scalar_c(g, aj, &mut cost);
            let p2 = curve.mul_scalar_c(q, bj, &mut cost);
            mp.push(curve.add_c(p1, p2, &mut cost));
            ma.push(aj);
            mb.push(bj);
        }

        let a0 = 1 + rng.gen_range(n - 1);
        let b0 = 1 + rng.gen_range(n - 1);
        let r0 = curve.add_c(
            curve.mul_scalar_c(g, a0, &mut cost),
            curve.mul_scalar_c(q, b0, &mut cost),
            &mut cost,
        );

        let step_fn = |pt: Point, a: u64, b: u64, c: &mut Cost| -> (Point, u64, u64) {
            let idx = match pt {
                Point::Inf => 0,
                Point::Affine(x, _) => (x as usize) % walk_width,
            };
            let next_pt = curve.add_c(pt, mp[idx], c);
            (next_pt, add_mod(a, ma[idx], n), add_mod(b, mb[idx], n))
        };

        // Brent cycle detection
        let mut power = 1u64;
        let mut lam = 1u64;
        let (mut tort_p, mut tort_a, mut tort_b) = (r0, a0, b0);
        let (mut hare_p, mut hare_a, mut hare_b) = step_fn(r0, a0, b0, &mut cost);
        total_steps += 1;

        while tort_p != hare_p {
            if power == lam {
                tort_p = hare_p;
                tort_a = hare_a;
                tort_b = hare_b;
                power <<= 1;
                lam = 0;
            }
            let next = step_fn(hare_p, hare_a, hare_b, &mut cost);
            hare_p = next.0;
            hare_a = next.1;
            hare_b = next.2;
            lam += 1;
            total_steps += 1;
        }

        let db = sub_mod(hare_b, tort_b, n);
        if db != 0 {
            let da = sub_mod(tort_a, hare_a, n);
            let inv_db = inv_mod(db, n).expect("prime order");
            let k_rec = mul_mod(da, inv_db, n);
            let verified = curve.mul_scalar(g, k_rec) == q;
            if verified {
                return SolveMetrics {
                    k_rec,
                    verified: true,
                    steps: total_steps,
                    fmul: cost.fmul,
                    finv: cost.finv,
                    ops30: cost.ops30(),
                    wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                    restarts,
                };
            }
        }
        restarts += 1;
    }
}

/// N-blind `ell`-division-augmented W=16 Pollard rho:
/// Bucket `0` computes `R -> [1/2]R` purely via `gcd(X^p - X, F_2(X; x(R)))` (blind to N);
/// Buckets `1..W-1` perform standard Teske additions `R + M_j`.
pub fn solve_ell_div_walk_rho(
    curve: &Curve,
    div_polys: &DivPolySet,
    g: Point,
    q: Point,
    walk_width: usize,
    rng: &mut SplitMix64,
) -> SolveMetrics {
    let t0 = Instant::now();
    let n = curve.order;
    let inv2_n = inv_mod(2, n).expect("odd prime order");
    let mut cost = Cost::default();
    let mut total_steps = 0u64;
    let mut restarts = 0u64;

    loop {
        let mut ma = Vec::with_capacity(walk_width);
        let mut mb = Vec::with_capacity(walk_width);
        let mut mp = Vec::with_capacity(walk_width);
        for _ in 0..walk_width {
            let aj = 1 + rng.gen_range(n - 1);
            let bj = 1 + rng.gen_range(n - 1);
            let p1 = curve.mul_scalar_c(g, aj, &mut cost);
            let p2 = curve.mul_scalar_c(q, bj, &mut cost);
            mp.push(curve.add_c(p1, p2, &mut cost));
            ma.push(aj);
            mb.push(bj);
        }

        let a0 = 1 + rng.gen_range(n - 1);
        let b0 = 1 + rng.gen_range(n - 1);
        let r0 = curve.add_c(
            curve.mul_scalar_c(g, a0, &mut cost),
            curve.mul_scalar_c(q, b0, &mut cost),
            &mut cost,
        );

        let step_fn = |pt: Point, a: u64, b: u64, c: &mut Cost| -> (Point, u64, u64) {
            let idx = match pt {
                Point::Inf => 1,
                Point::Affine(x, _) => (x as usize) % walk_width,
            };
            if idx == 0 {
                // Blind [1/2]R via polynomial GCD (zero use of N in point map!)
                let next_pt = div_polys.blind_divide_point_c(curve, 2, pt, c);
                (next_pt, mul_mod(a, inv2_n, n), mul_mod(b, inv2_n, n))
            } else {
                let next_pt = curve.add_c(pt, mp[idx], c);
                (next_pt, add_mod(a, ma[idx], n), add_mod(b, mb[idx], n))
            }
        };

        let mut power = 1u64;
        let mut lam = 1u64;
        let (mut tort_p, mut tort_a, mut tort_b) = (r0, a0, b0);
        let (mut hare_p, mut hare_a, mut hare_b) = step_fn(r0, a0, b0, &mut cost);
        total_steps += 1;

        while tort_p != hare_p {
            if power == lam {
                tort_p = hare_p;
                tort_a = hare_a;
                tort_b = hare_b;
                power <<= 1;
                lam = 0;
            }
            let next = step_fn(hare_p, hare_a, hare_b, &mut cost);
            hare_p = next.0;
            hare_a = next.1;
            hare_b = next.2;
            lam += 1;
            total_steps += 1;
        }

        let db = sub_mod(hare_b, tort_b, n);
        if db != 0 {
            let da = sub_mod(tort_a, hare_a, n);
            let inv_db = inv_mod(db, n).expect("prime order");
            let k_rec = mul_mod(da, inv_db, n);
            let verified = curve.mul_scalar(g, k_rec) == q;
            if verified {
                return SolveMetrics {
                    k_rec,
                    verified: true,
                    steps: total_steps,
                    fmul: cost.fmul,
                    finv: cost.finv,
                    ops30: cost.ops30(),
                    wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                    restarts,
                };
            }
        }
        restarts += 1;
    }
}

/// End-to-end `ell`-pullback `m = 2` factor-base ECDLP solver:
/// Builds a factor base `F` of size `B = ceil(sqrt(N))` filtered by `x([1/2]P) < p/2`
/// (computed blindly via `gcd(X^p - X, F_2(X; x(P)))`), then probes shifts `Q + [t]G`
/// to find `P_i + P_j = Q + [t]G` and recovers `k`.
pub fn solve_ell_pullback_m2(
    curve: &Curve,
    div_polys: &DivPolySet,
    g: Point,
    q: Point,
    rng: &mut SplitMix64,
) -> SolveMetrics {
    let t0 = Instant::now();
    let n = curve.order;
    let target_b = (n as f64).sqrt().ceil() as usize;
    let half_p = curve.p / 2;
    let mut cost = Cost::default();

    let mut base_pts: Vec<(Point, u64)> = Vec::with_capacity(target_b);
    let mut base_map: HashMap<Point, u64> = HashMap::with_capacity(target_b * 2);

    // Sample independent random known-log points P = [s]G and filter by blind x([1/2]P) < p/2
    let mut steps = 0u64;

    while base_pts.len() < target_b {
        let s = 1 + rng.gen_range(n - 1);
        let cur_p = curve.mul_scalar_c(g, s, &mut cost);
        if let Point::Affine(xp, _) = cur_p {
            let lin = div_polys.rational_root_gcd_c(2, xp, &mut cost);
            let x_half = sub_mod(0, lin.coeff(0), curve.p);
            steps += 1;
            if x_half < half_p && !base_map.contains_key(&cur_p) {
                base_map.insert(cur_p, s);
                base_pts.push((cur_p, s));
            }
        }
    }

    // Probe shifted targets Q_t = Q + [t]G for P_1 + P_2 = Q_t
    let mut qt = q;
    let mut t = 0u64;
    loop {
        for &(p1, s1) in &base_pts {
            let diff = curve.add_c(qt, curve.neg(p1), &mut cost);
            steps += 1;
            if let Some(&s2) = base_map.get(&diff) {
                let k_rec = sub_mod(add_mod(s1, s2, n), t, n);
                let verified = curve.mul_scalar(g, k_rec) == q;
                if verified {
                    return SolveMetrics {
                        k_rec,
                        verified: true,
                        steps,
                        fmul: cost.fmul,
                        finv: cost.finv,
                        ops30: cost.ops30(),
                        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                        restarts: 0,
                    };
                }
            }
        }
        qt = curve.add_c(qt, g, &mut cost);
        t = add_mod(t, 1, n);
    }
}

// ---------------------------------------------------------------------------
// Minimal Zero-Dep SEEDS.json Parser
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub study_id: String,
    pub streams: HashMap<String, u64>,
    pub ell_primes: Vec<u64>,
    pub panel1a_bits_per_ell: Vec<u32>,
    pub panel1a_targets_per_curve: usize,
    pub panel1b_targets_per_curve_per_ell: usize,
    pub panel2_prime_curve_bits: Vec<u32>,
    pub panel2a_points_per_curve_per_ell: usize,
    pub panel2b_curve_indices: Vec<usize>,
    pub panel2b_points_per_curve: usize,
    pub panel2b_perm_null_trials: usize,
    pub panel2b_mi_bins: usize,
    pub panel3_cost_samples: usize,
    pub panel3_relation_curve_indices: Vec<usize>,
    pub panel3_relation_queries: usize,
    pub panel3_cold_targets_per_curve: usize,
    pub panel3_rho_walk_width: usize,
}

fn find_json_u64(text: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &text[pos + needle.len()..];
    let colon = rest.find(':').expect("colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|ch: char| !ch.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end].parse::<u64>().expect("valid u64")
}

fn find_json_string(text: &str, key: &str) -> String {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &text[pos + needle.len()..];
    let colon = rest.find(':').expect("colon");
    let after = rest[colon + 1..].trim_start();
    assert!(after.starts_with('"'));
    let inner = &after[1..];
    let end = inner.find('"').expect("closing quote");
    inner[..end].to_string()
}

fn find_json_u64_array(text: &str, key: &str) -> Vec<u64> {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &text[pos + needle.len()..];
    let open = rest.find('[').expect("[");
    let close = rest[open..].find(']').expect("]");
    let body = &rest[open + 1..open + close];
    body.split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u64>().expect("array int"))
        .collect()
}

impl SeedsConfig {
    pub fn parse(text: &str) -> Self {
        let stream_keys = [
            "panel1a_kummer_curves",
            "panel1a_kummer_targets",
            "panel1b_blind_targets",
            "panel2_prime_curves",
            "panel2a_ddf_targets",
            "panel2b_pseudo_targets",
            "panel2b_perm_null",
            "panel3_relation_bases",
            "panel3_cold_solves",
            "panel3_rho_walks",
        ];
        let mut streams = HashMap::new();
        for k in stream_keys {
            streams.insert(k.to_string(), find_json_u64(text, k));
        }
        Self {
            study_id: find_json_string(text, "study_id"),
            streams,
            ell_primes: find_json_u64_array(text, "ell_primes"),
            panel1a_bits_per_ell: find_json_u64_array(text, "curve_bits_per_ell")
                .into_iter()
                .map(|x| x as u32)
                .collect(),
            panel1a_targets_per_curve: find_json_u64(text, "targets_per_curve") as usize,
            panel1b_targets_per_curve_per_ell: find_json_u64(text, "targets_per_curve_per_ell")
                as usize,
            panel2_prime_curve_bits: find_json_u64_array(text, "panel2_prime_curve_bits")
                .into_iter()
                .map(|x| x as u32)
                .collect(),
            panel2a_points_per_curve_per_ell: find_json_u64(text, "points_per_curve_per_ell")
                as usize,
            panel2b_curve_indices: find_json_u64_array(text, "curve_indices")
                .into_iter()
                .map(|x| x as usize)
                .collect(),
            panel2b_points_per_curve: find_json_u64(text, "points_per_curve") as usize,
            panel2b_perm_null_trials: find_json_u64(text, "permutation_null_trials") as usize,
            panel2b_mi_bins: find_json_u64(text, "mi_bins") as usize,
            panel3_cost_samples: find_json_u64(text, "cost_samples_per_curve_per_ell") as usize,
            panel3_relation_curve_indices: find_json_u64_array(text, "relation_curve_indices")
                .into_iter()
                .map(|x| x as usize)
                .collect(),
            panel3_relation_queries: find_json_u64(text, "relation_queries_per_curve") as usize,
            panel3_cold_targets_per_curve: find_json_u64(text, "cold_solve_targets_per_curve")
                as usize,
            panel3_rho_walk_width: find_json_u64(text, "rho_walk_width") as usize,
        }
    }
}

// ---------------------------------------------------------------------------
// Release Unit Tests (< 2 s)
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_order_bsgs_matches_legendre_exact() {
        let mut rng = SplitMix64::new(424242);
        for bits in [10u32, 11, 12, 13] {
            let p = sample_prime_of_bits(bits, &mut rng);
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            if !Curve::is_nonsingular(p, a, b) {
                continue;
            }
            let n_bsgs = count_curve_order_exact(p, a, b, &mut rng);
            let n_leg = count_curve_order_legendre(p, a, b);
            assert_eq!(n_bsgs, n_leg);
        }
    }

    #[test]
    fn test_division_polynomials_match_scalar_mult_ell_2_3_5_7() {
        let mut rng = SplitMix64::new(13371337);
        let (curve, g) = sample_prime_order_curve(14, &mut rng);
        let dp = DivPolySet::build(&curve);
        for &ell in &[2u64, 3, 5, 7] {
            let (phi, psi_sq) = dp.phi_and_psi_sq(ell);
            assert_eq!(phi.deg(), (ell * ell) as usize);
            assert_eq!(phi.lc(), 1);
            assert_eq!(psi_sq.deg(), (ell * ell - 1) as usize);
            for k in 1..=25u64 {
                let pt = curve.mul_scalar(g, k);
                let Point::Affine(xp, _) = pt else { unreachable!() };
                let lp = curve.mul_scalar(pt, ell);
                let Point::Affine(xlp, _) = lp else { unreachable!() };
                let num = phi.eval(xp);
                let den = psi_sq.eval(xp);
                assert_ne!(den, 0);
                let x_div = mul_mod(num, inv_mod(den, curve.p).unwrap(), curve.p);
                assert_eq!(x_div, xlp, "x([ell]P) mismatch for ell={ell}");
                // Also verify F_ell(x(P); x([ell]P)) == 0
                let f_ell = dp.fiber_poly(ell, xlp);
                assert_eq!(f_ell.eval(xp), 0);
            }
        }
    }

    #[test]
    fn test_ddf_frobenius_matrix_matches_direct_powering_and_gl2_oracle() {
        let mut rng = SplitMix64::new(987654321);
        for _ in 0..4 {
            let (curve, g) = sample_prime_order_curve(13, &mut rng);
            let dp = DivPolySet::build(&curve);
            for &ell in &[2u64, 3, 5, 7] {
                let oracle = curve_only_gl2_orbit_oracle(&curve, &dp, ell);
                let inv_ell = inv_mod(ell, curve.order).unwrap();
                for k in [1u64, 7, 19, 101] {
                    let q = curve.mul_scalar(g, k);
                    let Point::Affine(xq, _) = q else { unreachable!() };
                    let q0 = curve.mul_scalar(q, inv_ell);
                    let Point::Affine(xq0, _) = q0 else { unreachable!() };
                    let f_ell = dp.fiber_poly(ell, xq);
                    let lin = Poly::from_coeffs(vec![sub_mod(0, xq0, curve.p), 1], curve.p);
                    let (g_ell, rem) = f_ell.div_rem(&lin);
                    assert!(rem.is_zero());
                    assert_eq!(g_ell.deg(), (ell * ell - 1) as usize);
                    // Verify closed-form trace(G_ell) == ell^2 * xq - xq0 mod p
                    let expected_tr = sub_mod(mul_mod(ell * ell, xq, curve.p), xq0, curve.p);
                    assert_eq!(g_ell.trace_monic(), expected_tr);

                    let ddf_fast = ddf_frobenius_matrix(&g_ell);
                    let ddf_ref = ddf_direct_powering(&g_ell);
                    assert_eq!(ddf_fast, ddf_ref, "DDF mismatch for ell={ell}");
                    assert_eq!(degree_partition(&ddf_fast), oracle.orbits);

                    // Verify Stickelberger theorem on smallest nonlinear DDF block
                    let (d_min, ref h_min) = ddf_fast[0];
                    let disc = h_min.discriminant();
                    assert_ne!(disc, 0);
                    let leg = legendre(disc, curve.p);
                    let r_count = h_min.deg() / d_min;
                    let expected_leg: i8 = if (h_min.deg() - r_count) & 1 == 1 { -1 } else { 1 };
                    assert_eq!(leg, expected_leg, "Stickelberger mismatch");
                }
            }
        }
    }

    #[test]
    fn test_kummer_descent_and_blind_division_controls() {
        let mut rng = SplitMix64::new(20261225);
        for &ell in &[2u64, 3, 5, 7] {
            let (curve, base, ord_p, full) = sample_kummer_control_curve(14, ell, false, &mut rng);
            assert!(!full);
            let dp = DivPolySet::build(&curve);
            for k in 1..=20u64 {
                let q = curve.mul_scalar(base, k % ord_p);
                let Point::Affine(xq, yq) = q else { continue };
                if yq == 0 {
                    continue;
                }
                let deg = dp.rational_root_gcd(ell, xq).deg() as u64;
                if k.is_multiple_of(ell) {
                    assert_eq!(deg, ell);
                } else {
                    assert_eq!(deg, 0);
                }
            }
        }
        // Full 2-torsion control (ell^2 = 4 roots)
        let (curve2, base2, ord2, full2) = sample_kummer_control_curve(14, 2, true, &mut rng);
        assert!(full2);
        let dp2 = DivPolySet::build(&curve2);
        for k in 1..=20u64 {
            let q = curve2.mul_scalar(base2, k % ord2);
            let Point::Affine(xq, yq) = q else { continue };
            if yq == 0 {
                continue;
            }
            let deg = dp2.rational_root_gcd(2, xq).deg() as u64;
            if k.is_multiple_of(2) {
                assert_eq!(deg, 4);
            } else {
                assert_eq!(deg, 0);
            }
        }
    }

    #[test]
    fn test_resultant_discriminant_quadratic_cubic() {
        let p = 10007u64;
        // X^2 + 5X + 11 -> disc = 25 - 44 = -19 mod p
        let q = Poly::from_coeffs(vec![11, 5, 1], p);
        assert_eq!(q.discriminant(), sub_mod(25, 44, p));
        // X^3 + 7X + 13 -> disc = -(4*7^3 + 27*13^2) mod p
        let c = Poly::from_coeffs(vec![13, 7, 0, 1], p);
        let expected = sub_mod(0, (4 * 343 + 27 * 169) % p, p);
        assert_eq!(c.discriminant(), expected);
    }

    #[test]
    fn test_cold_solvers_verify_exact() {
        let mut rng = SplitMix64::new(595959);
        let (curve, g) = sample_prime_order_curve(12, &mut rng);
        let dp = DivPolySet::build(&curve);
        let k_true = 1 + rng.gen_range(curve.order - 1);
        let q = curve.mul_scalar(g, k_true);

        let s1 = solve_pollard_rho_w16(&curve, g, q, 16, &mut rng);
        let s2 = solve_ell_div_walk_rho(&curve, &dp, g, q, 16, &mut rng);
        let s3 = solve_ell_pullback_m2(&curve, &dp, g, q, &mut rng);
        assert!(s1.verified && s1.k_rec == k_true);
        assert!(s2.verified && s2.k_rec == k_true);
        assert!(s3.verified && s3.k_rec == k_true);
    }
}
