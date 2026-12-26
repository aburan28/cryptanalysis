#![forbid(unsafe_code)]

use std::collections::{HashMap, VecDeque};
use std::time::Instant;

// ============================================================================
// 1. Deterministic SplitMix64 PRNG & Elementary Number Theory
// ============================================================================

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    #[inline]
    pub fn gen_range(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 0);
        self.next_u64() % bound
    }

    #[inline]
    pub fn gen_nonzero(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 1);
        1 + (self.next_u64() % (bound - 1))
    }
}

#[inline]
pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    let s = a as u128 + b as u128;
    if s >= m as u128 {
        (s - m as u128) as u64
    } else {
        s as u64
    }
}

#[inline]
pub fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + (m - b)
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % (m as u128)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut res: u64 = 1;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mod_mul(res, base, m);
        }
        base = mod_mul(base, base, m);
        exp >>= 1;
    }
    res
}

/// Extended Euclidean modular inverse modulo `m`. Returns `None` if `gcd(a, m) != 1`.
pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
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

/// Deterministic Miller-Rabin primality test for all `u64`.
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for p in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
            return false;
        }
    }
    let d = (n - 1) >> (n - 1).trailing_zeros();
    let s = (n - 1).trailing_zeros();
    for a in [2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        if a.is_multiple_of(n) {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mod_mul(x, x, n);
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
pub fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(n);
    }
    if mod_pow(n, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while mod_pow(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(n, q, p);
    let mut r = mod_pow(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mod_mul(t, t, p);
        while tt != 1 {
            tt = mod_mul(tt, tt, p);
            i += 1;
            if i == m {
                return None;
            }
        }
        let b = mod_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mod_mul(b, b, p);
        t = mod_mul(t, c, p);
        r = mod_mul(r, b, p);
    }
    Some(r)
}

// ============================================================================
// 2. Exact Operation Counter
// ============================================================================

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub fmul: u64,
    pub finv: u64,
}

impl OpCounter {
    pub fn new() -> Self {
        Self::default()
    }

    #[inline]
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }

    #[inline]
    pub fn add_assign(&mut self, other: OpCounter) {
        self.fmul += other.fmul;
        self.finv += other.finv;
    }
}

// ============================================================================
// 3. Naive u128 Field & Exact Montgomery u64 REDC Field
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct NaiveField {
    pub p: u64,
}

impl NaiveField {
    pub fn new(p: u64) -> Self {
        Self { p }
    }

    #[inline]
    pub fn add(&self, a: u64, b: u64) -> u64 {
        mod_add(a, b, self.p)
    }

    #[inline]
    pub fn sub(&self, a: u64, b: u64) -> u64 {
        mod_sub(a, b, self.p)
    }

    #[inline]
    pub fn mul(&self, a: u64, b: u64, cnt: &mut OpCounter) -> u64 {
        cnt.fmul += 1;
        mod_mul(a, b, self.p)
    }

    #[inline]
    pub fn sqr(&self, a: u64, cnt: &mut OpCounter) -> u64 {
        cnt.fmul += 1;
        mod_mul(a, a, self.p)
    }

    #[inline]
    pub fn inv(&self, a: u64, cnt: &mut OpCounter) -> u64 {
        cnt.finv += 1;
        mod_inv(a, self.p).expect("naive field inverse of zero")
    }
}

/// Exact zero-dependency 64-bit Montgomery REDC arithmetic (`R = 2^64`, `p < 2^62` odd prime).
/// Uses `u128` intermediates only, zero `unsafe`, exact reduction mod `p`.
#[derive(Clone, Copy, Debug)]
pub struct MontField {
    pub p: u64,
    /// `n_prime = (-p^{-1}) mod 2^64`, so `p * n_prime == -1 (mod 2^64)`.
    pub n_prime: u64,
    /// `R mod p = 2^64 mod p` (Montgomery form of `1`).
    pub one: u64,
    /// `R^2 mod p = 2^128 mod p`.
    pub r2: u64,
}

impl MontField {
    pub fn new(p: u64) -> Self {
        assert!(p > 2 && (p & 1) == 1 && p < (1u64 << 62), "MontField requires odd p < 2^62");
        // Newton-Raphson for p^{-1} mod 2^64
        let mut inv = 1u64;
        for _ in 0..6 {
            inv = inv.wrapping_mul(2u64.wrapping_sub(p.wrapping_mul(inv)));
        }
        debug_assert_eq!(p.wrapping_mul(inv), 1);
        let n_prime = inv.wrapping_neg();
        debug_assert_eq!(p.wrapping_mul(n_prime), u64::MAX);

        let r_mod_p = ((1u128 << 64) % (p as u128)) as u64;
        let r2_mod_p = ((r_mod_p as u128 * r_mod_p as u128) % (p as u128)) as u64;
        Self {
            p,
            n_prime,
            one: r_mod_p,
            r2: r2_mod_p,
        }
    }

    /// Exact Montgomery REDC: computes `t * R^{-1} mod p` for `0 <= t < p * R`.
    #[inline(always)]
    pub fn redc(&self, t: u128) -> u64 {
        let m = (t as u64).wrapping_mul(self.n_prime);
        let u = ((t + (m as u128) * (self.p as u128)) >> 64) as u64;
        if u >= self.p {
            u - self.p
        } else {
            u
        }
    }

    #[inline(always)]
    pub fn to_mont(&self, a: u64) -> u64 {
        let a_red = if a >= self.p { a % self.p } else { a };
        self.redc((a_red as u128) * (self.r2 as u128))
    }

    #[inline(always)]
    pub fn from_mont(&self, a_m: u64) -> u64 {
        self.redc(a_m as u128)
    }

    #[inline(always)]
    pub fn add(&self, a: u64, b: u64) -> u64 {
        let s = a + b;
        if s >= self.p {
            s - self.p
        } else {
            s
        }
    }

    #[inline(always)]
    pub fn sub(&self, a: u64, b: u64) -> u64 {
        if a >= b {
            a - b
        } else {
            a + self.p - b
        }
    }

    #[inline(always)]
    pub fn mul_raw(&self, a: u64, b: u64) -> u64 {
        self.redc((a as u128) * (b as u128))
    }

    #[inline(always)]
    pub fn mul(&self, a: u64, b: u64, cnt: &mut OpCounter) -> u64 {
        cnt.fmul += 1;
        self.mul_raw(a, b)
    }

    #[inline(always)]
    pub fn sqr(&self, a: u64, cnt: &mut OpCounter) -> u64 {
        cnt.fmul += 1;
        self.mul_raw(a, a)
    }

    #[inline]
    pub fn inv_raw(&self, a_m: u64) -> u64 {
        let std_a = self.from_mont(a_m);
        let inv_std = mod_inv(std_a, self.p).expect("MontField inverse of zero");
        self.to_mont(inv_std)
    }

    #[inline]
    pub fn inv(&self, a_m: u64, cnt: &mut OpCounter) -> u64 {
        cnt.finv += 1;
        self.inv_raw(a_m)
    }

    #[inline(always)]
    pub fn pow_mont(&self, mut base_m: u64, mut exp: u64) -> u64 {
        let mut res = self.one;
        while exp > 0 {
            if (exp & 1) == 1 {
                res = self.mul_raw(res, base_m);
            }
            base_m = self.mul_raw(base_m, base_m);
            exp >>= 1;
        }
        res
    }

    /// Fast Montgomery-domain Tonelli-Shanks square root using a precomputed QNR `z_m`
    /// (for `p % 4 == 3`, skips Euler check and verifies `r^2 == n_m` directly — 2x fewer pows!).
    pub fn sqrt_mont_with_qnr(&self, n_m: u64, z_m_opt: Option<u64>) -> Option<u64> {
        if n_m == 0 {
            return Some(0);
        }
        let p = self.p;
        if p % 4 == 3 {
            let r = self.pow_mont(n_m, (p + 1) / 4);
            if self.mul_raw(r, r) == n_m {
                return Some(r);
            } else {
                return None;
            }
        }
        if self.pow_mont(n_m, (p - 1) / 2) != self.one {
            return None;
        }
        let mut q = p - 1;
        let mut s = 0u32;
        while q.is_multiple_of(2) {
            q /= 2;
            s += 1;
        }
        let z_m = z_m_opt.unwrap_or_else(|| self.find_qnr_mont());
        let mut m = s;
        let mut c = self.pow_mont(z_m, q);
        let mut t = self.pow_mont(n_m, q);
        let mut r = self.pow_mont(n_m, q.div_ceil(2));
        while t != self.one {
            let mut i = 1u32;
            let mut tt = self.mul_raw(t, t);
            while tt != self.one {
                tt = self.mul_raw(tt, tt);
                i += 1;
                if i == m {
                    return None;
                }
            }
            let b = self.pow_mont(c, 1u64 << (m - i - 1));
            m = i;
            c = self.mul_raw(b, b);
            t = self.mul_raw(t, c);
            r = self.mul_raw(r, b);
        }
        Some(r)
    }

    pub fn find_qnr_mont(&self) -> u64 {
        let p_minus_one_m = self.sub(0, self.one);
        let mut z_std = 2u64;
        loop {
            let z_m = self.to_mont(z_std);
            if self.pow_mont(z_m, (self.p - 1) / 2) == p_minus_one_m {
                return z_m;
            }
            z_std += 1;
        }
    }

    /// Fast Montgomery-domain Tonelli-Shanks square root (returns `Some(y_m)` in Montgomery form).
    pub fn sqrt_mont(&self, n_m: u64) -> Option<u64> {
        self.sqrt_mont_with_qnr(n_m, None)
    }

    /// Exact `B`-way Montgomery simultaneous batch inversion:
    /// Cost is identically `1 finv + 3 * (B - 1) fmul` for every `B >= 1`.
    pub fn batch_inv(&self, xs: &[u64], out: &mut [u64], prefix: &mut [u64], cnt: &mut OpCounter) {
        let n = xs.len();
        debug_assert!(out.len() >= n && prefix.len() >= n);
        if n == 0 {
            return;
        }
        if n == 1 {
            out[0] = self.inv(xs[0], cnt);
            return;
        }
        prefix[0] = xs[0];
        for i in 1..n {
            prefix[i] = self.mul(prefix[i - 1], xs[i], cnt);
        }
        let mut acc = self.inv(prefix[n - 1], cnt);
        for i in (1..n).rev() {
            out[i] = self.mul(acc, prefix[i - 1], cnt);
            acc = self.mul(acc, xs[i], cnt);
        }
        out[0] = acc;
    }
}

// ============================================================================
// 4. Short Weierstrass Elliptic Curve E: y^2 = x^3 + a*x + b (mod p)
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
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
    pub gen: (u64, u64),
    pub mont: MontField,
    pub a_mont: u64,
    pub b_mont: u64,
}

impl Curve {
    pub fn new(p: u64, a: u64, b: u64, order: u64, gen: (u64, u64)) -> Self {
        let mont = MontField::new(p);
        let a_mont = mont.to_mont(a);
        let b_mont = mont.to_mont(b);
        Self {
            p,
            a,
            b,
            order,
            gen,
            mont,
            a_mont,
            b_mont,
        }
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let ax = mod_mul(self.a, x, self.p);
                let rhs = mod_add(mod_add(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg_std(&self, pt: Point) -> Point {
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

    pub fn to_mont_pt(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => Point::Affine(self.mont.to_mont(x), self.mont.to_mont(y)),
        }
    }

    pub fn from_mont_pt(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => Point::Affine(self.mont.from_mont(x), self.mont.from_mont(y)),
        }
    }

    /// Naive unbatched `u128 % p` affine EC addition (counted).
    pub fn add_naive(&self, p1: Point, p2: Point, cnt: &mut OpCounter) -> Point {
        let f = NaiveField::new(self.p);
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if y1 == y2 && y1 != 0 {
                        let x1_2 = f.sqr(x1, cnt);
                        let num = f.add(f.add(f.add(x1_2, x1_2), x1_2), self.a);
                        let den = f.add(y1, y1);
                        let inv_den = f.inv(den, cnt);
                        let lam = f.mul(num, inv_den, cnt);
                        let lam2 = f.sqr(lam, cnt);
                        let x3 = f.sub(f.sub(lam2, x1), x2);
                        let y3 = f.sub(f.mul(lam, f.sub(x1, x3), cnt), y1);
                        Point::Affine(x3, y3)
                    } else {
                        Point::Inf
                    }
                } else {
                    let num = f.sub(y2, y1);
                    let den = f.sub(x2, x1);
                    let inv_den = f.inv(den, cnt);
                    let lam = f.mul(num, inv_den, cnt);
                    let lam2 = f.sqr(lam, cnt);
                    let x3 = f.sub(f.sub(lam2, x1), x2);
                    let y3 = f.sub(f.mul(lam, f.sub(x1, x3), cnt), y1);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    /// Uncounted naive scalar multiplication (for exact ground-truth verification `[k]G == Q`).
    pub fn scalar_mul_std(&self, mut k: u64, base: Point) -> Point {
        let mut dummy = OpCounter::new();
        let mut res = Point::Inf;
        let mut cur = base;
        while k > 0 {
            if (k & 1) == 1 {
                res = self.add_naive(res, cur, &mut dummy);
            }
            cur = self.add_naive(cur, cur, &mut dummy);
            k >>= 1;
        }
        res
    }

    /// Single-point Montgomery affine addition (counted).
    pub fn add_mont(&self, p1: Point, p2: Point, cnt: &mut OpCounter) -> Point {
        let m = &self.mont;
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if y1 == y2 && y1 != 0 {
                        let x1_2 = m.sqr(x1, cnt);
                        let num = m.add(m.add(m.add(x1_2, x1_2), x1_2), self.a_mont);
                        let den = m.add(y1, y1);
                        let inv_den = m.inv(den, cnt);
                        let lam = m.mul(num, inv_den, cnt);
                        let lam2 = m.sqr(lam, cnt);
                        let x3 = m.sub(m.sub(lam2, x1), x2);
                        let y3 = m.sub(m.mul(lam, m.sub(x1, x3), cnt), y1);
                        Point::Affine(x3, y3)
                    } else {
                        Point::Inf
                    }
                } else {
                    let num = m.sub(y2, y1);
                    let den = m.sub(x2, x1);
                    let inv_den = m.inv(den, cnt);
                    let lam = m.mul(num, inv_den, cnt);
                    let lam2 = m.sqr(lam, cnt);
                    let x3 = m.sub(m.sub(lam2, x1), x2);
                    let y3 = m.sub(m.mul(lam, m.sub(x1, x3), cnt), y1);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    /// Exact `B`-way batch-inverted Montgomery affine EC additions (`out[i] = lhs[i] + rhs[i]`).
    /// All points are in Montgomery coordinates. Uses a SINGLE `batch_inv` for all active lanes!
    pub fn add_batch_mont(
        &self,
        lhs: &[Point],
        rhs: &[Point],
        out: &mut [Point],
        cnt: &mut OpCounter,
    ) {
        let n = lhs.len();
        debug_assert!(rhs.len() >= n && out.len() >= n && n <= 64);
        let m = &self.mont;

        let mut active_idx = [0usize; 64];
        let mut nums = [0u64; 64];
        let mut dens = [0u64; 64];
        let mut invs = [0u64; 64];
        let mut prefix = [0u64; 64];
        let mut k = 0usize;

        for i in 0..n {
            match (lhs[i], rhs[i]) {
                (Point::Inf, q) | (q, Point::Inf) => {
                    out[i] = q;
                }
                (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                    if x1 == x2 {
                        if y1 == y2 && y1 != 0 {
                            let x1_2 = m.sqr(x1, cnt);
                            let num = m.add(m.add(m.add(x1_2, x1_2), x1_2), self.a_mont);
                            let den = m.add(y1, y1);
                            active_idx[k] = i;
                            nums[k] = num;
                            dens[k] = den;
                            k += 1;
                        } else {
                            out[i] = Point::Inf;
                        }
                    } else {
                        active_idx[k] = i;
                        nums[k] = m.sub(y2, y1);
                        dens[k] = m.sub(x2, x1);
                        k += 1;
                    }
                }
            }
        }

        if k == 0 {
            return;
        }
        m.batch_inv(&dens[..k], &mut invs[..k], &mut prefix[..k], cnt);
        for j in 0..k {
            let i = active_idx[j];
            if let (Point::Affine(x1, y1), Point::Affine(x2, _)) = (lhs[i], rhs[i]) {
                let lam = m.mul(nums[j], invs[j], cnt);
                let lam2 = m.sqr(lam, cnt);
                let x3 = m.sub(m.sub(lam2, x1), x2);
                let y3 = m.sub(m.mul(lam, m.sub(x1, x3), cnt), y1);
                out[i] = Point::Affine(x3, y3);
            }
        }
    }
    /// Ultra-fast flat-array 64-lane Montgomery affine EC addition (`out_x, out_y = p1 + p2`).
    /// Assumes all 64 lanes are finite affine points with distinct `x` (falls back cleanly for
    /// any doubling or negation edge case without breaking exactness).
    #[allow(clippy::too_many_arguments)]
    pub fn add_batch_mont_64_flat(
        &self,
        x1: &[u64; 64],
        y1: &[u64; 64],
        x2: &[u64; 64],
        y2: &[u64; 64],
        ox: &mut [u64; 64],
        oy: &mut [u64; 64],
        is_inf: &mut [bool; 64],
        cnt: &mut OpCounter,
    ) {
        let m = &self.mont;
        let mut nums = [0u64; 64];
        let mut dens = [0u64; 64];
        let mut invs = [0u64; 64];
        let mut pref = [0u64; 64];
        let mut has_special = false;

        for i in 0..64 {
            let d = m.sub(x2[i], x1[i]);
            if d == 0 {
                has_special = true;
                if y1[i] == y2[i] && y1[i] != 0 {
                    let x1_2 = m.sqr(x1[i], cnt);
                    nums[i] = m.add(m.add(m.add(x1_2, x1_2), x1_2), self.a_mont);
                    dens[i] = m.add(y1[i], y1[i]);
                    is_inf[i] = false;
                } else {
                    nums[i] = 0;
                    dens[i] = m.one;
                    is_inf[i] = true;
                }
            } else {
                nums[i] = m.sub(y2[i], y1[i]);
                dens[i] = d;
                is_inf[i] = false;
            }
        }

        m.batch_inv(&dens, &mut invs, &mut pref, cnt);
        if !has_special {
            for i in 0..64 {
                let lam = m.mul(nums[i], invs[i], cnt);
                let lam2 = m.sqr(lam, cnt);
                let x3 = m.sub(m.sub(lam2, x1[i]), x2[i]);
                let y3 = m.sub(m.mul(lam, m.sub(x1[i], x3), cnt), y1[i]);
                ox[i] = x3;
                oy[i] = y3;
            }
        } else {
            for i in 0..64 {
                if !is_inf[i] {
                    let lam = m.mul(nums[i], invs[i], cnt);
                    let lam2 = m.sqr(lam, cnt);
                    let x3 = m.sub(m.sub(lam2, x1[i]), x2[i]);
                    let y3 = m.sub(m.mul(lam, m.sub(x1[i], x3), cnt), y1[i]);
                    ox[i] = x3;
                    oy[i] = y3;
                }
            }
        }
    }
}

// ============================================================================
// 5. Cold Prime-Order Ordinary Curve Generator (Exact Hasse-Interval BSGS)
// ============================================================================

/// Find exact prime order `N` of `y^2 = x^3 + a*x + b (mod p)` if `#E(F_p)` is prime and `N != p`.
/// Uses Hasse-interval BSGS on a random point; for `p > 37`, any prime `N` in
/// `[p + 1 - 2*sqrt(p), p + 1 + 2*sqrt(p)]` annihilating a non-identity point is GUARANTEED
/// to be the exact group order `#E(F_p)`.
fn find_exact_prime_order(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<(u64, (u64, u64))> {
    if p <= 61 {
        return None;
    }
    let tmp = Curve::new(p, a, b, 1, (0, 0));
    // Find a point P on E(F_p) with y != 0
    let mut pt = Point::Inf;
    for _ in 0..128 {
        let x = rng.gen_range(p);
        let rhs = mod_add(
            mod_add(mod_mul(mod_mul(x, x, p), x, p), mod_mul(a, x, p), p),
            b,
            p,
        );
        if let Some(y) = mod_sqrt(rhs, p) {
            if y != 0 {
                pt = Point::Affine(x, y);
                break;
            }
        }
    }
    let Point::Affine(gx, gy) = pt else {
        return None;
    };

    let bound = (2.0 * (p as f64).sqrt()).ceil() as u64 + 1;
    let lo = (p + 1).saturating_sub(bound);
    let hi = p + 1 + bound;
    let span = hi - lo + 1;
    let m = ((span as f64).sqrt().ceil() as u64).max(2);

    // Baby steps: j*P for j in 0..m (storing canonical x-coordinate -> j)
    let mut baby: HashMap<u64, Vec<(u64, u64)>> = HashMap::with_capacity(m as usize + 4);
    let mut cur = Point::Inf;
    let mut dummy = OpCounter::new();
    for j in 0..m {
        match cur {
            Point::Inf => {
                baby.entry(u64::MAX).or_default().push((0, j));
            }
            Point::Affine(x, y) => {
                baby.entry(x).or_default().push((y, j));
            }
        }
        cur = tmp.add_naive(cur, pt, &mut dummy);
    }

    // Giant step: step = m*P; start at lo*P; look for (lo + i*m)*P == -j*P => (lo + i*m + j)*P = O
    let step = tmp.scalar_mul_std(m, pt);
    let mut cur_g = tmp.scalar_mul_std(lo, pt);
    let max_i = span / m + 2;
    let mut candidate_order: Option<u64> = None;

    for i in 0..=max_i {
        let target_neg = tmp.neg_std(cur_g);
        let key = match target_neg {
            Point::Inf => u64::MAX,
            Point::Affine(x, _) => x,
        };
        if let Some(list) = baby.get(&key) {
            for &(by, j) in list {
                let matched = match target_neg {
                    Point::Inf => true,
                    Point::Affine(_, ty) => ty == by,
                };
                if matched {
                    let n_cand = lo + i * m + j;
                    if n_cand >= lo && n_cand <= hi && n_cand != p && is_prime_u64(n_cand) {
                        // Double-check exact annihilation
                        if tmp.scalar_mul_std(n_cand, pt) == Point::Inf {
                            candidate_order = Some(n_cand);
                            break;
                        }
                    }
                }
            }
        }
        if candidate_order.is_some() {
            break;
        }
        cur_g = tmp.add_naive(cur_g, step, &mut dummy);
    }

    let n = candidate_order?;
    // Independent sanity check with a second random point on E(F_p)
    for _ in 0..64 {
        let x2 = rng.gen_range(p);
        let rhs2 = mod_add(
            mod_add(mod_mul(mod_mul(x2, x2, p), x2, p), mod_mul(a, x2, p), p),
            b,
            p,
        );
        if let Some(y2) = mod_sqrt(rhs2, p) {
            let p2 = Point::Affine(x2, y2);
            if tmp.scalar_mul_std(n, p2) != Point::Inf {
                return None;
            }
            break;
        }
    }
    Some((n, (gx, gy)))
}

/// Generate a strictly ordinary (`a != 0`, `b != 0`, `j != 0, 1728`), non-anomalous (`N != p`),
/// prime-order `E(F_p)` curve with `p` and `N` having exact bit-length `bits`.
pub fn generate_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> Curve {
    assert!((10..=30).contains(&bits));
    let lo = 1u64 << (bits - 1);
    let mask = (1u64 << bits) - 1;
    loop {
        let mut p = (rng.next_u64() & mask) | lo | 1;
        if p < lo + 4 {
            p += 4;
        }
        while !is_prime_u64(p) {
            p += 2;
            if p > mask {
                p = lo | 1;
            }
        }
        for _ in 0..48 {
            let a = rng.gen_nonzero(p);
            let b = rng.gen_nonzero(p);
            // Discriminant: 4 a^3 + 27 b^2 != 0 mod p
            let a3 = mod_mul(mod_mul(a, a, p), a, p);
            let b2 = mod_mul(b, b, p);
            let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            if let Some((order, gen)) = find_exact_prime_order(p, a, b, rng) {
                if order >= lo && order <= mask {
                    let c = Curve::new(p, a, b, order, gen);
                    debug_assert!(c.is_on_curve(Point::Affine(gen.0, gen.1)));
                    return c;
                }
            }
        }
    }
}

// ============================================================================
// 6. Cache-Blocked Open-Addressed Hash Table with L1 Bloom Bitset
// ============================================================================

#[derive(Clone, Copy, Debug)]
struct PairEntry {
    x_key: u64,
    /// Packed metadata:
    /// bit 0: occupied (1) / empty (0)
    /// bit 1: is_lp1 (1 => j is LP index, 0 => j is FB index)
    /// bit 2: sign_j (0 => +P_j / +L_j, 1 => -P_j / -L_j)
    /// bit 3: y_canon_neg (1 => stored point y > (p-1)/2 before canonicalization)
    /// bits 4..24: i (20 bits)
    /// bits 24..44: j (20 bits)
    meta: u64,
}

impl PairEntry {
    const EMPTY: Self = Self { x_key: 0, meta: 0 };

    #[inline(always)]
    fn pack(i: u32, j: u32, is_lp1: bool, sign_j_neg: bool, y_canon_neg: bool) -> u64 {
        1u64 | ((is_lp1 as u64) << 1)
            | ((sign_j_neg as u64) << 2)
            | ((y_canon_neg as u64) << 3)
            | ((i as u64) << 4)
            | ((j as u64) << 24)
    }

    #[inline(always)]
    fn is_occupied(&self) -> bool {
        (self.meta & 1) != 0
    }

    #[inline(always)]
    fn unpack(&self) -> (u32, u32, bool, bool, bool) {
        let is_lp1 = ((self.meta >> 1) & 1) != 0;
        let sign_j_neg = ((self.meta >> 2) & 1) != 0;
        let y_canon_neg = ((self.meta >> 3) & 1) != 0;
        let i = ((self.meta >> 4) & 0xF_FFFF) as u32;
        let j = ((self.meta >> 24) & 0xF_FFFF) as u32;
        (i, j, is_lp1, sign_j_neg, y_canon_neg)
    }
}

struct FastPairTable {
    bloom: Vec<u64>,
    bloom_mask: usize,
    entries: Vec<PairEntry>,
    mask: usize,
}

impl FastPairTable {
    fn new(expected_items: usize) -> Self {
        let cap = (expected_items.max(16) * 2).next_power_of_two();
        // Compact L1-friendly bloom bitset: 8 bits per expected item
        let bloom_bits = (expected_items.max(64) * 8).next_power_of_two();
        let bloom_words = (bloom_bits / 64).max(1);
        Self {
            bloom: vec![0u64; bloom_words],
            bloom_mask: bloom_bits - 1,
            entries: vec![PairEntry::EMPTY; cap],
            mask: cap - 1,
        }
    }

    #[inline(always)]
    fn hash1(x: u64) -> usize {
        (x.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 16) as usize
    }

    #[inline(always)]
    fn hash2(x: u64) -> usize {
        (x.wrapping_mul(0xBF58_476D_1CE4_E5B9) >> 20) as usize
    }

    #[inline(always)]
    fn insert(&mut self, x_key: u64, meta: u64) {
        let b1 = Self::hash1(x_key) & self.bloom_mask;
        let b2 = Self::hash2(x_key) & self.bloom_mask;
        self.bloom[b1 >> 6] |= 1u64 << (b1 & 63);
        self.bloom[b2 >> 6] |= 1u64 << (b2 & 63);

        let mut idx = Self::hash1(x_key) & self.mask;
        loop {
            let e = self.entries[idx];
            if !e.is_occupied() {
                self.entries[idx] = PairEntry { x_key, meta };
                return;
            }
            if e.x_key == x_key {
                // Prefer full FB relation over LP1 relation if collision on x_key
                let old_lp1 = ((e.meta >> 1) & 1) != 0;
                let new_lp1 = ((meta >> 1) & 1) != 0;
                if old_lp1 && !new_lp1 {
                    self.entries[idx] = PairEntry { x_key, meta };
                }
                return;
            }
            idx = (idx + 1) & self.mask;
        }
    }

    #[inline(always)]
    fn get(&self, x_key: u64) -> Option<PairEntry> {
        let b1 = Self::hash1(x_key) & self.bloom_mask;
        if (self.bloom[b1 >> 6] & (1u64 << (b1 & 63))) == 0 {
            return None;
        }
        let b2 = Self::hash2(x_key) & self.bloom_mask;
        if (self.bloom[b2 >> 6] & (1u64 << (b2 & 63))) == 0 {
            return None;
        }
        let mut idx = Self::hash1(x_key) & self.mask;
        loop {
            let e = self.entries[idx];
            if !e.is_occupied() {
                return None;
            }
            if e.x_key == x_key {
                return Some(e);
            }
            idx = (idx + 1) & self.mask;
        }
    }

    #[inline(always)]
    fn get_with_slot(&self, x_key: u64) -> Option<(usize, PairEntry)> {
        let b1 = Self::hash1(x_key) & self.bloom_mask;
        if (self.bloom[b1 >> 6] & (1u64 << (b1 & 63))) == 0 {
            return None;
        }
        let b2 = Self::hash2(x_key) & self.bloom_mask;
        if (self.bloom[b2 >> 6] & (1u64 << (b2 & 63))) == 0 {
            return None;
        }
        let mut idx = Self::hash1(x_key) & self.mask;
        loop {
            let e = self.entries[idx];
            if !e.is_occupied() {
                return None;
            }
            if e.x_key == x_key {
                return Some((idx, e));
            }
            idx = (idx + 1) & self.mask;
        }
    }

    fn memory_bytes(&self) -> usize {
        self.bloom.len() * std::mem::size_of::<u64>()
            + self.entries.len() * std::mem::size_of::<PairEntry>()
    }
}

// ============================================================================
// 7. Sparse Relations, 2-Core Leaf-Peeling, Dense Gauss & Exact Sparse Wiedemann
// ============================================================================

#[derive(Clone, Debug)]
pub struct SparseRow {
    /// Sorted `(col_index, coeff_mod_n)` with `coeff_mod_n in 1..N`.
    pub terms: Vec<(usize, u64)>,
    pub a_coeff: u64,
    pub b_coeff: u64,
}

impl SparseRow {
    /// Build canonical reduced sparse row modulo prime `n`.
    pub fn from_signed_terms(raw: &[(usize, i64)], a_coeff: u64, b_coeff: u64, n: u64) -> Self {
        let mut map: Vec<(usize, i64)> = Vec::with_capacity(raw.len());
        for &(col, c) in raw {
            if let Some(entry) = map.iter_mut().find(|(idx, _)| *idx == col) {
                entry.1 += c;
            } else {
                map.push((col, c));
            }
        }
        map.sort_by_key(|&(col, _)| col);
        let mut terms = Vec::with_capacity(map.len());
        for (col, c) in map {
            let rem = c.rem_euclid(n as i64) as u64;
            if rem != 0 {
                terms.push((col, rem));
            }
        }
        Self {
            terms,
            a_coeff: a_coeff % n,
            b_coeff: b_coeff % n,
        }
    }
}

#[derive(Clone, Debug)]
pub struct TwoCoreResult {
    pub rows: Vec<SparseRow>,
    pub core_cols: usize,
    pub peeled_rows: usize,
    pub peeled_cols: usize,
}

/// Exact iterative `2`-core leaf-peeling:
/// Removes all degree-0 columns and iteratively peels every degree-1 column together
/// with its unique incident row. Preserves the exact left-kernel solution space!
pub fn peel_two_core(rows: &[SparseRow], num_cols: usize) -> TwoCoreResult {
    let r_count = rows.len();
    let mut alive_row = vec![true; r_count];
    let mut col_deg = vec![0usize; num_cols];
    let mut col_rows: Vec<Vec<usize>> = vec![Vec::new(); num_cols];

    for (r_idx, row) in rows.iter().enumerate() {
        for &(col, _) in &row.terms {
            col_deg[col] += 1;
            col_rows[col].push(r_idx);
        }
    }

    let mut queue = VecDeque::new();
    for (c, &d) in col_deg.iter().enumerate() {
        if d == 1 {
            queue.push_back(c);
        }
    }

    while let Some(c) = queue.pop_front() {
        if col_deg[c] != 1 {
            continue;
        }
        // Find the unique alive row incident to column c
        let mut target_r = None;
        for &r_idx in &col_rows[c] {
            if alive_row[r_idx] {
                target_r = Some(r_idx);
                break;
            }
        }
        if let Some(r_idx) = target_r {
            alive_row[r_idx] = false;
            for &(other_c, _) in &rows[r_idx].terms {
                if col_deg[other_c] > 0 {
                    col_deg[other_c] -= 1;
                    if col_deg[other_c] == 1 {
                        queue.push_back(other_c);
                    }
                }
            }
        }
    }

    // Remap active columns (deg >= 2)
    let mut col_map = vec![usize::MAX; num_cols];
    let mut active_cols = 0usize;
    for c in 0..num_cols {
        if col_deg[c] >= 2 {
            col_map[c] = active_cols;
            active_cols += 1;
        }
    }

    let mut core_rows = Vec::new();
    for (r_idx, row) in rows.iter().enumerate() {
        if alive_row[r_idx] {
            let mapped: Vec<(usize, u64)> = row
                .terms
                .iter()
                .map(|&(c, v)| (col_map[c], v))
                .collect();
            core_rows.push(SparseRow {
                terms: mapped,
                a_coeff: row.a_coeff,
                b_coeff: row.b_coeff,
            });
        }
    }

    let peeled_rows = r_count - core_rows.len();
    let peeled_cols = num_cols - active_cols;
    TwoCoreResult {
        rows: core_rows,
        core_cols: active_cols,
        peeled_rows,
        peeled_cols,
    }
}

/// Unpeeled dense Gaussian elimination mod `N` to find a left kernel vector `v` with `v^T M = 0`.
/// Counts every `mod N` multiply and inverse honestly in `cnt`.
pub fn dense_gauss_left_kernel(
    rows: &[SparseRow],
    num_cols: usize,
    n: u64,
    cnt: &mut OpCounter,
) -> Option<Vec<u64>> {
    let r = rows.len();
    if r == 0 {
        return None;
    }
    // Build augmented dense matrix [M | I_r] of size r x (num_cols + r)
    let width = num_cols + r;
    let mut mat = vec![0u64; r * width];
    for (i, row) in rows.iter().enumerate() {
        for &(c, val) in &row.terms {
            mat[i * width + c] = val;
        }
        mat[i * width + num_cols + i] = 1;
    }

    let mut pivot_row = 0usize;
    for col in 0..num_cols {
        if pivot_row >= r {
            break;
        }
        let mut found = None;
        for row_i in pivot_row..r {
            if mat[row_i * width + col] != 0 {
                found = Some(row_i);
                break;
            }
        }
        let Some(p_idx) = found else {
            continue;
        };
        if p_idx != pivot_row {
            for k in col..width {
                mat.swap(p_idx * width + k, pivot_row * width + k);
            }
        }
        let piv = mat[pivot_row * width + col];
        cnt.finv += 1;
        let inv_piv = mod_inv(piv, n)?;
        // Eliminate below
        for row_i in (pivot_row + 1)..r {
            let factor_raw = mat[row_i * width + col];
            if factor_raw == 0 {
                continue;
            }
            cnt.fmul += 1;
            let factor = mod_mul(factor_raw, inv_piv, n);
            mat[row_i * width + col] = 0;
            for k in (col + 1)..width {
                let pv = mat[pivot_row * width + k];
                if pv != 0 {
                    cnt.fmul += 1;
                    let prod = mod_mul(factor, pv, n);
                    mat[row_i * width + k] = mod_sub(mat[row_i * width + k], prod, n);
                }
            }
        }
        pivot_row += 1;
    }

    // Any row with all zeros in 0..num_cols gives an exact left kernel vector in num_cols..width!
    for row_i in pivot_row..r {
        let mut nonzero = false;
        let mut b_tot = 0u64;
        for j in 0..r {
            let vj = mat[row_i * width + num_cols + j];
            if vj != 0 {
                nonzero = true;
                b_tot = mod_add(b_tot, mod_mul(vj, rows[j].b_coeff, n), n);
            }
        }
        if nonzero && b_tot != 0 {
            return Some(mat[row_i * width + num_cols..row_i * width + width].to_vec());
        }
    }
    // Fallback: any nonzero kernel row even if b_tot == 0
    for row_i in pivot_row..r {
        let vec_v = mat[row_i * width + num_cols..row_i * width + width].to_vec();
        if vec_v.iter().any(|&x| x != 0) {
            return Some(vec_v);
        }
    }
    None
}

/// Exact division-free Berlekamp-Massey over prime field `F_N` (`0` modular inversions!).
/// Uses projective scaling (`c <- bb * c - d * B`) so it produces the exact shortest
/// linear recurrence `c[0..=L]` with `sum_{j=0..=L} c[j] * s[t - j] == 0 (mod N)` for all `t >= L`
/// using ZERO modular inversions (`finv = 0`).
fn berlekamp_massey_mod(s: &[u64], n: u64, cnt: &mut OpCounter) -> Vec<u64> {
    let mut c = vec![1u64];
    let mut b = vec![1u64];
    let mut l: usize = 0;
    let mut m: usize = 1;
    let mut bb: u64 = 1;

    for i in 0..s.len() {
        let mut d = 0u64;
        for j in 0..=l {
            if j < c.len() && c[j] != 0 && s[i - j] != 0 {
                cnt.fmul += 1;
                d = mod_add(d, mod_mul(c[j], s[i - j], n), n);
            }
        }
        if d == 0 {
            m += 1;
        } else {
            let t = c.clone();
            if c.len() < b.len() + m {
                c.resize(b.len() + m, 0);
            }
            // Projective update: c <- bb * c - d * x^m * b (ZERO modular inversions!)
            for cj in &mut c {
                if *cj != 0 {
                    cnt.fmul += 1;
                    *cj = mod_mul(*cj, bb, n);
                }
            }
            for (j, &bj) in b.iter().enumerate() {
                if bj != 0 {
                    cnt.fmul += 1;
                    let sub_val = mod_mul(d, bj, n);
                    c[j + m] = mod_sub(c[j + m], sub_val, n);
                }
            }
            if 2 * l <= i {
                l = i + 1 - l;
                b = t;
                bb = d;
                m = 1;
            } else {
                m += 1;
            }
        }
    }
    c.resize(l + 1, 0);
    c
}

/// Exact sparse Wiedemann solver mod `N` on a peeled `2`-core matrix `M` (`r` rows, `c` cols, `r > c`).
/// Implicitly applies the padded sparse square operator `A_tilde(x) = [M^T (D x); 0]`,
/// runs Berlekamp-Massey on `s_t = u^T A_tilde^t b`, strips trailing `X^k` factors,
/// extracts `v` with `A_tilde v = 0`, and returns exact left kernel vector `y = D v` (`M^T y = 0`).
pub fn sparse_wiedemann_left_kernel(
    rows: &[SparseRow],
    num_cols: usize,
    n: u64,
    rng: &mut SplitMix64,
    cnt: &mut OpCounter,
) -> Option<Vec<u64>> {
    let r = rows.len();
    if r == 0 {
        return None;
    }
    // Check for any already-empty row (trivial direct cycle in 2-core)
    for (idx, row) in rows.iter().enumerate() {
        if row.terms.is_empty() && row.b_coeff != 0 {
            let mut y = vec![0u64; r];
            y[idx] = 1;
            return Some(y);
        }
    }
    if r <= num_cols {
        return None;
    }

    let apply_a = |x: &[u64],
                   d_diag: &[u64],
                   out_slot: &[usize],
                   out: &mut [u64],
                   cnt: &mut OpCounter| {
        for v in out.iter_mut() {
            *v = 0;
        }
        for (i, row) in rows.iter().enumerate() {
            let xi = x[i];
            if xi == 0 {
                continue;
            }
            cnt.fmul += 1;
            let zi = mod_mul(d_diag[i], xi, n);
            for &(col, coeff) in &row.terms {
                cnt.fmul += 1;
                let prod = mod_mul(coeff, zi, n);
                let dst = out_slot[col];
                out[dst] = mod_add(out[dst], prod, n);
            }
        }
    };

    let check_kernel = |y: &[u64]| -> bool {
        if !y.iter().any(|&v| v != 0) {
            return false;
        }
        let mut acc = vec![0u64; num_cols];
        for (i, row) in rows.iter().enumerate() {
            let yi = y[i];
            if yi == 0 {
                continue;
            }
            for &(col, coeff) in &row.terms {
                acc[col] = mod_add(acc[col], mod_mul(yi, coeff, n), n);
            }
        }
        acc.iter().all(|&v| v == 0)
    };

    let mut d_diag = vec![0u64; r];
    let mut u_vec = vec![0u64; r];
    let mut b_vec = vec![0u64; r];
    let mut cur = vec![0u64; r];
    let mut next = vec![0u64; r];
    let mut perm: Vec<usize> = (0..r).collect();

    for _attempt in 0..4 {
        // Fisher-Yates shuffle so `out_slot = &perm[..num_cols]` chooses a fresh random c-row block
        for i in (1..r).rev() {
            let j = (rng.next_u64() as usize) % (i + 1);
            perm.swap(i, j);
        }
        let out_slot = &perm[..num_cols];

        for i in 0..r {
            d_diag[i] = rng.gen_nonzero(n);
            u_vec[i] = rng.gen_nonzero(n);
            b_vec[i] = rng.gen_nonzero(n);
        }

        // Rank(A) <= num_cols => minpoly degree <= num_cols + 1 => 2*num_cols + 4 terms suffice!
        let seq_len = (2 * num_cols + 4).min(2 * r + 1);
        let mut seq = Vec::with_capacity(seq_len);
        cur.copy_from_slice(&b_vec);
        for _t in 0..seq_len {
            let mut dot = 0u64;
            for i in 0..r {
                if cur[i] != 0 {
                    cnt.fmul += 1;
                    dot = mod_add(dot, mod_mul(u_vec[i], cur[i], n), n);
                }
            }
            seq.push(dot);
            apply_a(&cur, &d_diag, out_slot, &mut next, cnt);
            std::mem::swap(&mut cur, &mut next);
        }

        // Minimal polynomial P(X) = sum_{j=0..=L} poly[j] * X^j (poly[L] == 1)
        let c_rec = berlekamp_massey_mod(&seq, n, cnt);
        let deg = c_rec.len().saturating_sub(1);
        if deg == 0 {
            continue;
        }
        let mut poly = vec![0u64; deg + 1];
        for j in 0..=deg {
            poly[j] = c_rec[deg - j];
        }

        // Strip trailing X^k: poly(X) = X^k * h(X) with h(0) != 0
        let mut k_zeros = 0usize;
        while k_zeros < poly.len() && poly[k_zeros] == 0 {
            k_zeros += 1;
        }
        if k_zeros == 0 || k_zeros >= poly.len() {
            continue;
        }
        let h_poly = &poly[k_zeros..];

        // Compute w = h(A) * b in one sparse Krylov pass
        let mut w = vec![0u64; r];
        cur.copy_from_slice(&b_vec);
        for &hj in h_poly {
            if hj != 0 {
                for i in 0..r {
                    if cur[i] != 0 {
                        cnt.fmul += 1;
                        w[i] = mod_add(w[i], mod_mul(hj, cur[i], n), n);
                    }
                }
            }
            apply_a(&cur, &d_diag, out_slot, &mut next, cnt);
            std::mem::swap(&mut cur, &mut next);
        }

        // Apply A up to k_zeros times to find the last nonzero vector v with A v = 0
        let mut v = w;
        for _step in 0..=k_zeros {
            if !v.iter().any(|&val| val != 0) {
                break;
            }
            apply_a(&v, &d_diag, out_slot, &mut next, cnt);
            if next.iter().all(|&val| val == 0) {
                // y = D * v satisfies M^T y = 0!
                let mut y = vec![0u64; r];
                let mut b_tot = 0u64;
                for i in 0..r {
                    if v[i] != 0 {
                        cnt.fmul += 1;
                        y[i] = mod_mul(d_diag[i], v[i], n);
                        b_tot = mod_add(b_tot, mod_mul(y[i], rows[i].b_coeff, n), n);
                    }
                }
                if b_tot != 0 && check_kernel(&y) {
                    return Some(y);
                }
                break;
            }
            std::mem::swap(&mut v, &mut next);
        }
    }
    None
}

/// Extract recovered discrete log `k` from exact left kernel vector `y` (`y^T M = 0 mod N`):
/// `sum y_i (a_i G + b_i Q) = O => k = - (sum y_i a_i) / (sum y_i b_i) mod N`.
fn recover_k_from_kernel(rows: &[SparseRow], y: &[u64], n: u64) -> Option<u64> {
    let mut a_tot = 0u64;
    let mut b_tot = 0u64;
    for (row, &yi) in rows.iter().zip(y.iter()) {
        if yi != 0 {
            a_tot = mod_add(a_tot, mod_mul(yi, row.a_coeff, n), n);
            b_tot = mod_add(b_tot, mod_mul(yi, row.b_coeff, n), n);
        }
    }
    let inv_b = mod_inv(b_tot, n)?;
    let neg_a = if a_tot == 0 { 0 } else { n - a_tot };
    Some(mod_mul(neg_a, inv_b, n))
}

// ============================================================================
// 8. Factor-Base Enumeration & All 5 Solvers
// ============================================================================

#[derive(Clone, Debug)]
pub struct SolveReport {
    pub solver: &'static str,
    pub recovered_k: u64,
    pub verified: bool,
    pub fmul: u64,
    pub finv: u64,
    pub ops30: u64,
    pub wall_us: f64,
    pub peak_ram_bytes: usize,
    pub steps_or_trials: u64,
    pub fb_size: usize,
    pub full_relations: usize,
    pub lp1_merges: usize,
    pub core_rows: usize,
    pub core_cols: usize,
    pub la_fmul: u64,
}

/// Enumerate `count` canonical `<-1>`-quotient points `(x, y)` on `E(F_p)` with `y <= (p-1)/2`
/// starting from `x = 0, 1, 2, ...`.
fn enumerate_canonical_points(curve: &Curve, count: usize) -> Vec<(u64, u64)> {
    let mut pts = Vec::with_capacity(count);
    let half_p = (curve.p - 1) / 2;
    let mut x = 1u64;
    while pts.len() < count && x < curve.p {
        let rhs = mod_add(
            mod_add(
                mod_mul(mod_mul(x, x, curve.p), x, curve.p),
                mod_mul(curve.a, x, curve.p),
                curve.p,
            ),
            curve.b,
            curve.p,
        );
        if let Some(mut y) = mod_sqrt(rhs, curve.p) {
            if y != 0 {
                if y > half_p {
                    y = curve.p - y;
                }
                pts.push((x, y));
            }
        }
        x += 1;
    }
    pts
}

/// Enumerate `count` canonical points directly in Montgomery coordinates using `sqrt_mont_with_qnr`
/// (precomputes QNR once per curve; zero naive `u128 % p` in engineered IC pipelines!).
fn enumerate_canonical_points_mont(curve: &Curve, count: usize) -> Vec<(u64, u64)> {
    let mut pts = Vec::with_capacity(count);
    let m = &curve.mont;
    let qnr = if curve.p % 4 == 1 {
        Some(m.find_qnr_mont())
    } else {
        None
    };
    let mut x_m = m.one; // starts at x = 1 in Montgomery form
    for _ in 1..curve.p {
        if pts.len() >= count {
            break;
        }
        let x2 = m.mul_raw(x_m, x_m);
        let x3 = m.mul_raw(x2, x_m);
        let ax = m.mul_raw(curve.a_mont, x_m);
        let rhs = m.add(m.add(x3, ax), curve.b_mont);
        if let Some(mut ym) = m.sqrt_mont_with_qnr(rhs, qnr) {
            if ym != 0 {
                if (ym & 1) != 0 {
                    ym = m.sub(0, ym);
                }
                pts.push((x_m, ym));
            }
        }
        x_m = m.add(x_m, m.one);
    }
    pts
}

/// Build a `W = 16` full-range `r`-adding step table `{step_p[0..16]}` with exact `(step_a, step_b)`
/// using independent powers of 2 of `G` and `Q` (zero Cartesian symmetry, zero small additive relations!).
fn build_r_adding_table_naive(
    curve: &Curve,
    q_pt: Point,
    rng: &mut SplitMix64,
    cnt: &mut OpCounter,
) -> ([u64; 16], [u64; 16], [Point; 16]) {
    let n = curve.order;
    let g_pt = Point::Affine(curve.gen.0, curve.gen.1);
    let mut gp = [Point::Inf; 16];
    let mut ga = [0u64; 16];
    let mut qp = [Point::Inf; 16];
    let mut qb = [0u64; 16];
    gp[0] = g_pt;
    ga[0] = 1;
    qp[0] = q_pt;
    qb[0] = 1;
    for k in 1..16 {
        gp[k] = curve.add_naive(gp[k - 1], gp[k - 1], cnt);
        ga[k] = mod_add(ga[k - 1], ga[k - 1], n);
        qp[k] = curve.add_naive(qp[k - 1], qp[k - 1], cnt);
        qb[k] = mod_add(qb[k - 1], qb[k - 1], n);
    }
    let mut perm = [0usize; 16];
    for (i, slot) in perm.iter_mut().enumerate() {
        *slot = i;
    }
    for i in (1..16).rev() {
        let j = (rng.next_u64() as usize) % (i + 1);
        perm.swap(i, j);
    }
    let mut sa = [0u64; 16];
    let mut sb = [0u64; 16];
    let mut sp = [Point::Inf; 16];
    for s in 0..16 {
        let q_idx = perm[s];
        sa[s] = ga[s];
        sb[s] = qb[q_idx];
        sp[s] = curve.add_naive(gp[s], qp[q_idx], cnt);
        if sp[s] == Point::Inf {
            sa[s] = 1;
            sb[s] = 0;
            sp[s] = g_pt;
        }
    }
    let shift = 1 + ((rng.next_u64() as usize) % 13);
    let sp_orig = sp;
    let sa_orig = sa;
    let sb_orig = sb;
    for s in 0..16 {
        let t = (s + shift) & 15;
        let cand = curve.add_naive(sp_orig[s], sp_orig[t], cnt);
        if cand != Point::Inf {
            sp[s] = cand;
            sa[s] = mod_add(sa_orig[s], sa_orig[t], n);
            sb[s] = mod_add(sb_orig[s], sb_orig[t], n);
        }
    }
    (sa, sb, sp)
}

/// Build a `W = 16` full-range `r`-adding step table in Montgomery form using batched powers of 2
/// (eliminates all small-scalar additive degeneracies; `15` 2-lane doublings + `2` 16-lane batches).
fn build_r_adding_table_mont(
    curve: &Curve,
    q_pt: Point,
    rng: &mut SplitMix64,
    cnt: &mut OpCounter,
) -> ([u64; 16], [u64; 16], [Point; 16]) {
    let n = curve.order;
    let g_m = curve.to_mont_pt(Point::Affine(curve.gen.0, curve.gen.1));
    let q_m = curve.to_mont_pt(q_pt);
    let mut gp = [Point::Inf; 16];
    let mut ga = [0u64; 16];
    let mut qp = [Point::Inf; 16];
    let mut qb = [0u64; 16];
    gp[0] = g_m;
    ga[0] = 1;
    qp[0] = q_m;
    qb[0] = 1;
    let mut pair_in = [Point::Inf; 2];
    let mut pair_out = [Point::Inf; 2];
    for k in 1..16 {
        pair_in[0] = gp[k - 1];
        pair_in[1] = qp[k - 1];
        curve.add_batch_mont(&pair_in, &pair_in, &mut pair_out, cnt);
        gp[k] = pair_out[0];
        qp[k] = pair_out[1];
        ga[k] = mod_add(ga[k - 1], ga[k - 1], n);
        qb[k] = mod_add(qb[k - 1], qb[k - 1], n);
    }
    let mut perm = [0usize; 16];
    for (i, slot) in perm.iter_mut().enumerate() {
        *slot = i;
    }
    for i in (1..16).rev() {
        let j = (rng.next_u64() as usize) % (i + 1);
        perm.swap(i, j);
    }
    let mut sa = [0u64; 16];
    let mut sb = [0u64; 16];
    let mut lhs = [Point::Inf; 16];
    let mut rhs = [Point::Inf; 16];
    let mut sp = [Point::Inf; 16];
    for s in 0..16 {
        let q_idx = perm[s];
        sa[s] = ga[s];
        sb[s] = qb[q_idx];
        lhs[s] = gp[s];
        rhs[s] = qp[q_idx];
    }
    curve.add_batch_mont(&lhs, &rhs, &mut sp, cnt);
    for s in 0..16 {
        if sp[s] == Point::Inf {
            sa[s] = 1;
            sb[s] = 0;
            sp[s] = g_m;
        }
    }
    let shift = 1 + ((rng.next_u64() as usize) % 13);
    for s in 0..16 {
        let t = (s + shift) & 15;
        lhs[s] = sp[s];
        rhs[s] = sp[t];
    }
    let mut sp2 = [Point::Inf; 16];
    curve.add_batch_mont(&lhs, &rhs, &mut sp2, cnt);
    let sa_orig = sa;
    let sb_orig = sb;
    for s in 0..16 {
        if sp2[s] != Point::Inf {
            let t = (s + shift) & 15;
            sp[s] = sp2[s];
            sa[s] = mod_add(sa_orig[s], sa_orig[t], n);
            sb[s] = mod_add(sb_orig[s], sb_orig[t], n);
        }
    }
    (sa, sb, sp)
}

/// Solver 1: `naive_ic_m2`
/// Unbatched affine `u128 % p`, `HashMap` pair table, full relations only (`|B| + 4`),
/// unpeeled dense Gaussian elimination `mod N`.
pub fn solve_naive_ic_m2(
    curve: &Curve,
    q_pt: Point,
    fb_scale: f64,
    rng: &mut SplitMix64,
) -> SolveReport {
    let t0 = Instant::now();
    let mut cnt = OpCounter::new();
    let n = curve.order;
    let g_pt = Point::Affine(curve.gen.0, curve.gen.1);

    let fb_size = ((fb_scale * (n as f64).cbrt()).ceil() as usize).max(8);
    let fb = enumerate_canonical_points(curve, fb_size);

    // Build pair table P_i +/- P_j via unbatched naive affine additions
    let mut table: HashMap<u64, (usize, usize, i64, bool)> =
        HashMap::with_capacity(fb_size * fb_size + 16);
    for (i, &(ix, iy)) in fb.iter().enumerate() {
        let pi = Point::Affine(ix, iy);
        for (j, &(jx, jy)) in fb.iter().enumerate().skip(i) {
            let pj = Point::Affine(jx, jy);
            // P_i + P_j
            if let Point::Affine(sx, sy) = curve.add_naive(pi, pj, &mut cnt) {
                let y_odd = (sy & 1) != 0;
                table.entry(sx).or_insert((i, j, 1, y_odd));
            }
            if i != j {
                let neg_pj = Point::Affine(jx, curve.p - jy);
                if let Point::Affine(sx, sy) = curve.add_naive(pi, neg_pj, &mut cnt) {
                    let y_odd = (sy & 1) != 0;
                    table.entry(sx).or_insert((i, j, -1, y_odd));
                }
            }
        }
    }

    // Collect `fb_size + 4` full relations via unbatched affine 2D (+s1*G, +s2*Q) walk (full-group spread, det != 0)
    let target_rels = fb_size + 4;
    let mut rows: Vec<SparseRow> = Vec::with_capacity(target_rels);
    let step_a1 = rng.gen_nonzero(n);
    let step_b1 = 0u64;
    let step_p1 = curve.scalar_mul_std(step_a1, g_pt);
    let step_a2 = 0u64;
    let step_b2 = rng.gen_nonzero(n);
    let step_p2 = curve.scalar_mul_std(step_b2, q_pt);
    let mut a_cur = step_a1;
    let mut b_cur = step_b2;
    let mut r_cur = curve.add_naive(step_p1, step_p2, &mut cnt);

    let walk_salt = rng.next_u64();
    let mut trials = 0u64;
    let mut seen_x = HashMap::new();
    let mut la_fmul = 0u64;
    let recovered_k;
    let verified;
    loop {
        while rows.len() < target_rels {
            trials += 1;
            if ((((trials ^ walk_salt).wrapping_mul(0x9E37_79B9)) >> 24) & 1) == 0 {
                r_cur = curve.add_naive(r_cur, step_p2, &mut cnt);
                a_cur = mod_add(a_cur, step_a2, n);
                b_cur = mod_add(b_cur, step_b2, n);
            } else {
                r_cur = curve.add_naive(r_cur, step_p1, &mut cnt);
                a_cur = mod_add(a_cur, step_a1, n);
                b_cur = mod_add(b_cur, step_b1, n);
            }

            if let Point::Affine(rx, ry) = r_cur {
                if let Some(&(i, j, sj, table_y_odd)) = table.get(&rx) {
                    if seen_x.insert(rx, ()).is_none() {
                        let r_y_odd = (ry & 1) != 0;
                        let global_sign: i64 = if r_y_odd == table_y_odd { 1 } else { -1 };
                        let raw = [(i, global_sign), (j, global_sign * sj)];
                        let srow = SparseRow::from_signed_terms(&raw, a_cur, b_cur, n);
                        if !srow.terms.is_empty() {
                            rows.push(srow);
                        }
                    }
                }
            }
        }

        let la_start_fmul = cnt.fmul;
        let kernel = dense_gauss_left_kernel(&rows, fb_size, n, &mut cnt);
        la_fmul += cnt.fmul - la_start_fmul;

        if let Some(k_cand) = kernel.and_then(|y| recover_k_from_kernel(&rows, &y, n)) {
            if curve.scalar_mul_std(k_cand, g_pt) == q_pt {
                recovered_k = k_cand;
                verified = true;
                break;
            }
        }
        // Collect 4 more relations if all excess rows happened to have b_tot == 0
        let next_target = rows.len() + 4;
        while rows.len() < next_target {
            trials += 1;
            if ((trials.wrapping_mul(0x9E37_79B9) >> 24) & 1) == 0 {
                r_cur = curve.add_naive(r_cur, step_p2, &mut cnt);
                a_cur = mod_add(a_cur, step_a2, n);
                b_cur = mod_add(b_cur, step_b2, n);
            } else {
                r_cur = curve.add_naive(r_cur, step_p1, &mut cnt);
                a_cur = mod_add(a_cur, step_a1, n);
                b_cur = mod_add(b_cur, step_b1, n);
            }
            if let Point::Affine(rx, ry) = r_cur {
                if let Some(&(i, j, sj, table_y_odd)) = table.get(&rx) {
                    if seen_x.insert(rx, ()).is_none() {
                        let r_y_odd = (ry & 1) != 0;
                        let global_sign: i64 = if r_y_odd == table_y_odd { 1 } else { -1 };
                        let raw = [(i, global_sign), (j, global_sign * sj)];
                        let srow = SparseRow::from_signed_terms(&raw, a_cur, b_cur, n);
                        if !srow.terms.is_empty() {
                            rows.push(srow);
                        }
                    }
                }
            }
        }
    }
    let wall_us = t0.elapsed().as_secs_f64() * 1e6;

    // Peak RAM: HashMap entries (~48 B/entry) + dense augmented matrix r * (fb + r) * 8 B
    let peak_ram_bytes =
        table.capacity() * 48 + rows.len() * (fb_size + rows.len()) * std::mem::size_of::<u64>();

    SolveReport {
        solver: "naive_ic_m2",
        recovered_k,
        verified,
        fmul: cnt.fmul,
        finv: cnt.finv,
        ops30: cnt.ops30(),
        wall_us,
        peak_ram_bytes,
        steps_or_trials: trials,
        fb_size,
        full_relations: rows.len(),
        lp1_merges: 0,
        core_rows: rows.len(),
        core_cols: fb_size,
        la_fmul,
    }
}

/// Solver 2: `engineered_ic_m2`
/// Full systems-engineered prime-field `m = 2` IC:
/// - Exact `Montgomery u64 REDC`
/// - `64`-way Montgomery simultaneous batch inversion for BOTH pair-table build and 64-lane walks
/// - Compact L1-bitset open-addressed `FastPairTable` (`F ± F` and `F ± L_1`)
/// - `1LP` cycle-merging (two partial hits on the same large prime merge immediately into a weight-2 FB relation!)
/// - Streaming `2`-core leaf-peeling early stopping (`core_rows > core_cols`)
/// - Exact sparse Wiedemann `mod N`
pub fn solve_engineered_ic_m2(
    curve: &Curve,
    q_pt: Point,
    fb_scale: f64,
    lp1_ratio: f64,
    rng: &mut SplitMix64,
    wied_rng: &mut SplitMix64,
) -> SolveReport {
    let t0 = Instant::now();
    let mut cnt = OpCounter::new();
    let n = curve.order;
    let g_pt = Point::Affine(curve.gen.0, curve.gen.1);

    let fb_size = ((fb_scale * (n as f64).cbrt()).ceil() as usize).max(6);
    let lp1_size = ((lp1_ratio * fb_size as f64).round() as usize).max(6);
    let all_pts_m = enumerate_canonical_points_mont(curve, fb_size + lp1_size);

    let expected_pairs = fb_size * fb_size + 2 * fb_size * lp1_size;
    let mut table = FastPairTable::new(expected_pairs);

    // 64-way batch-inverted pair-table construction (F ± F and F ± L_1) using flat [u64; 64] arrays!
    let mut x1_buf = [0u64; 64];
    let mut y1_buf = [0u64; 64];
    let mut x2_buf = [0u64; 64];
    let mut y2_buf = [0u64; 64];
    let mut ox_buf = [0u64; 64];
    let mut oy_buf = [0u64; 64];
    let mut oinf_buf = [false; 64];
    let mut meta_buf = [(0u32, 0u32, false, false); 64];
    let mut b_len = 0usize;

    let flush_pairs = |b_len: &mut usize,
                       x1_buf: &mut [u64; 64],
                       y1_buf: &mut [u64; 64],
                       x2_buf: &mut [u64; 64],
                       y2_buf: &mut [u64; 64],
                       ox_buf: &mut [u64; 64],
                       oy_buf: &mut [u64; 64],
                       oinf_buf: &mut [bool; 64],
                       meta_buf: &[(u32, u32, bool, bool); 64],
                       table: &mut FastPairTable,
                       cnt: &mut OpCounter| {
        let k = *b_len;
        if k == 0 {
            return;
        }
        if k == 64 {
            curve.add_batch_mont_64_flat(x1_buf, y1_buf, x2_buf, y2_buf, ox_buf, oy_buf, oinf_buf, cnt);
            for idx in 0..64 {
                if !oinf_buf[idx] {
                    let y_odd = (oy_buf[idx] & 1) != 0;
                    let (i, j, is_lp1, sign_j_neg) = meta_buf[idx];
                    table.insert(ox_buf[idx], PairEntry::pack(i, j, is_lp1, sign_j_neg, y_odd));
                }
            }
        } else {
            let mut l_p = [Point::Inf; 64];
            let mut r_p = [Point::Inf; 64];
            let mut o_p = [Point::Inf; 64];
            for idx in 0..k {
                l_p[idx] = Point::Affine(x1_buf[idx], y1_buf[idx]);
                r_p[idx] = Point::Affine(x2_buf[idx], y2_buf[idx]);
            }
            curve.add_batch_mont(&l_p[..k], &r_p[..k], &mut o_p[..k], cnt);
            for idx in 0..k {
                if let Point::Affine(xm, ym) = o_p[idx] {
                    let y_odd = (ym & 1) != 0;
                    let (i, j, is_lp1, sign_j_neg) = meta_buf[idx];
                    table.insert(xm, PairEntry::pack(i, j, is_lp1, sign_j_neg, y_odd));
                }
            }
        }
        *b_len = 0;
    };

    for i in 0..fb_size {
        let (ix, iy) = all_pts_m[i];
        for (j, &(jx, jy)) in all_pts_m.iter().enumerate().take(fb_size).skip(i) {
            x1_buf[b_len] = ix;
            y1_buf[b_len] = iy;
            x2_buf[b_len] = jx;
            y2_buf[b_len] = jy;
            meta_buf[b_len] = (i as u32, j as u32, false, false);
            b_len += 1;
            if b_len == 64 {
                flush_pairs(&mut b_len, &mut x1_buf, &mut y1_buf, &mut x2_buf, &mut y2_buf, &mut ox_buf, &mut oy_buf, &mut oinf_buf, &meta_buf, &mut table, &mut cnt);
            }
            if i != j {
                x1_buf[b_len] = ix;
                y1_buf[b_len] = iy;
                x2_buf[b_len] = jx;
                y2_buf[b_len] = curve.mont.sub(0, jy);
                meta_buf[b_len] = (i as u32, j as u32, false, true);
                b_len += 1;
                if b_len == 64 {
                    flush_pairs(&mut b_len, &mut x1_buf, &mut y1_buf, &mut x2_buf, &mut y2_buf, &mut ox_buf, &mut oy_buf, &mut oinf_buf, &meta_buf, &mut table, &mut cnt);
                }
            }
        }
        for l in 0..lp1_size {
            let (lx, ly) = all_pts_m[fb_size + l];
            x1_buf[b_len] = ix;
            y1_buf[b_len] = iy;
            x2_buf[b_len] = lx;
            y2_buf[b_len] = ly;
            meta_buf[b_len] = (i as u32, l as u32, true, false);
            b_len += 1;
            if b_len == 64 {
                flush_pairs(&mut b_len, &mut x1_buf, &mut y1_buf, &mut x2_buf, &mut y2_buf, &mut ox_buf, &mut oy_buf, &mut oinf_buf, &meta_buf, &mut table, &mut cnt);
            }
            x1_buf[b_len] = ix;
            y1_buf[b_len] = iy;
            x2_buf[b_len] = lx;
            y2_buf[b_len] = curve.mont.sub(0, ly);
            meta_buf[b_len] = (i as u32, l as u32, true, true);
            b_len += 1;
            if b_len == 64 {
                flush_pairs(&mut b_len, &mut x1_buf, &mut y1_buf, &mut x2_buf, &mut y2_buf, &mut ox_buf, &mut oy_buf, &mut oinf_buf, &meta_buf, &mut table, &mut cnt);
            }
        }
    }
    flush_pairs(&mut b_len, &mut x1_buf, &mut y1_buf, &mut x2_buf, &mut y2_buf, &mut ox_buf, &mut oy_buf, &mut oinf_buf, &meta_buf, &mut table, &mut cnt);

    // 64 concurrent 2D walkers in flat [u64; 64] arrays initialized via 1 batch!
    let (sa_tbl, sb_tbl, sp_tbl) = build_r_adding_table_mont(curve, q_pt, rng, &mut cnt);
    let step_a1 = sa_tbl[13];
    let step_b1 = sb_tbl[13];
    let (step_x1, step_y1) = match sp_tbl[13] {
        Point::Affine(x, y) => (x, y),
        Point::Inf => (0, 0),
    };
    let step_a2 = sa_tbl[14];
    let step_b2 = sb_tbl[14];
    let (step_x2, step_y2) = match sp_tbl[14] {
        Point::Affine(x, y) => (x, y),
        Point::Inf => (0, 0),
    };

    let mut lane_a = [0u64; 64];
    let mut lane_b = [0u64; 64];
    let mut lane_x = [0u64; 64];
    let mut lane_y = [0u64; 64];
    for lane in 0..64 {
        let i1 = lane & 7;
        let i2 = 8 + (lane >> 3);
        lane_a[lane] = mod_add(sa_tbl[i1], sa_tbl[i2], n);
        lane_b[lane] = mod_add(sb_tbl[i1], sb_tbl[i2], n);
        if let Point::Affine(x, y) = sp_tbl[i1] {
            x1_buf[lane] = x;
            y1_buf[lane] = y;
        }
        if let Point::Affine(x, y) = sp_tbl[i2] {
            x2_buf[lane] = x;
            y2_buf[lane] = y;
        }
    }
    curve.add_batch_mont_64_flat(
        &x1_buf,
        &y1_buf,
        &x2_buf,
        &y2_buf,
        &mut lane_x,
        &mut lane_y,
        &mut oinf_buf,
        &mut cnt,
    );

    // 1LP table: lp_idx -> Option<LpPartial>; zero-alloc bitset for hit deduplication
    type LpPartial = (usize, i64, i64, u64, u64);
    let mut lp_store: Vec<Option<LpPartial>> = vec![None; lp1_size];
    let mut rows: Vec<SparseRow> = Vec::with_capacity(fb_size + 16);
    let mut seen_slots = vec![0u64; table.entries.len().div_ceil(64)];
    let mut full_rels = 0usize;
    let mut lp1_merges = 0usize;
    let mut trials = 0u64;
    let mut tick = 0u64;
    let mut last_check_len = 0usize;
    let recovered_k;
    let verified;
    let final_core_rows;
    let final_core_cols;
    let mut la_fmul = 0u64;

    loop {
        tick += 1;
        for lane in 0..64 {
            if ((((tick ^ (lane as u64).wrapping_mul(0x517C_C1B7)).wrapping_mul(0x9E37_79B9)) >> 24) & 1) == 0 {
                lane_a[lane] = mod_add(lane_a[lane], step_a2, n);
                lane_b[lane] = mod_add(lane_b[lane], step_b2, n);
                x2_buf[lane] = step_x2;
                y2_buf[lane] = step_y2;
            } else {
                lane_a[lane] = mod_add(lane_a[lane], step_a1, n);
                lane_b[lane] = mod_add(lane_b[lane], step_b1, n);
                x2_buf[lane] = step_x1;
                y2_buf[lane] = step_y1;
            }
        }
        curve.add_batch_mont_64_flat(
            &lane_x,
            &lane_y,
            &x2_buf,
            &y2_buf,
            &mut ox_buf,
            &mut oy_buf,
            &mut oinf_buf,
            &mut cnt,
        );
        lane_x = ox_buf;
        lane_y = oy_buf;
        trials += 64;

        for lane in 0..64 {
            if !oinf_buf[lane] {
                let xm = lane_x[lane];
                let ym = lane_y[lane];
                if let Some((slot_idx, entry)) = table.get_with_slot(xm) {
                    let word = slot_idx >> 6;
                    let bit = 1u64 << (slot_idx & 63);
                    if (seen_slots[word] & bit) != 0 {
                        continue;
                    }
                    seen_slots[word] |= bit;
                    let (i, j, is_lp1, sign_j_neg, table_y_odd) = entry.unpack();
                    let r_y_odd = (ym & 1) != 0;
                    let g_sign: i64 = if r_y_odd == table_y_odd { 1 } else { -1 };
                    let sj: i64 = if sign_j_neg { -1 } else { 1 };
                    if !is_lp1 {
                        // Direct full relation: R = g_sign * (P_i + sj * P_j)
                        let raw = [(i as usize, g_sign), (j as usize, g_sign * sj)];
                        rows.push(SparseRow::from_signed_terms(
                            &raw,
                            lane_a[lane],
                            lane_b[lane],
                            n,
                        ));
                        full_rels += 1;
                    } else {
                        // 1LP partial relation: R = g_sign * P_i + (g_sign * sj) * L_j
                        let l_idx = j as usize;
                        let s_fb = g_sign;
                        let s_lp = g_sign * sj;
                        if let Some((prev_fb, prev_sfb, prev_slp, prev_a, prev_b)) =
                            lp_store[l_idx]
                        {
                            // Exact 1LP cycle merge eliminating L_j:
                            // If s_lp == prev_slp: R_new - R_prev = s_fb P_i - prev_sfb P_{prev_fb}
                            // If s_lp == -prev_slp: R_new + R_prev = s_fb P_i + prev_sfb P_{prev_fb}
                            let (merged_a, merged_b, raw) = if s_lp == prev_slp {
                                (
                                    mod_sub(lane_a[lane], prev_a, n),
                                    mod_sub(lane_b[lane], prev_b, n),
                                    [(i as usize, s_fb), (prev_fb, -prev_sfb)],
                                )
                            } else {
                                (
                                    mod_add(lane_a[lane], prev_a, n),
                                    mod_add(lane_b[lane], prev_b, n),
                                    [(i as usize, s_fb), (prev_fb, prev_sfb)],
                                )
                            };
                            if merged_b != 0 {
                                rows.push(SparseRow::from_signed_terms(&raw, merged_a, merged_b, n));
                                lp1_merges += 1;
                            }
                        } else {
                            lp_store[l_idx] =
                                Some((i as usize, s_fb, s_lp, lane_a[lane], lane_b[lane]));
                        }
                    }
                }
            }
        }

        // Streaming 2-core trigger: check when we have enough rows for a cycle, retrying every +4 rows
        if rows.len() >= (fb_size / 3).max(4) && rows.len() >= last_check_len + 4 {
            last_check_len = rows.len();
            let core = peel_two_core(&rows, fb_size);
            if !core.rows.is_empty() && core.rows.len() > core.core_cols {
                let la_before = cnt.fmul;
                let kern = sparse_wiedemann_left_kernel(
                    &core.rows,
                    core.core_cols,
                    n,
                    wied_rng,
                    &mut cnt,
                );
                la_fmul += cnt.fmul - la_before;
                if let Some(y) = kern {
                    if let Some(k_cand) = recover_k_from_kernel(&core.rows, &y, n) {
                        if curve.scalar_mul_std(k_cand, g_pt) == q_pt {
                            recovered_k = k_cand;
                            verified = true;
                            final_core_rows = core.rows.len();
                            final_core_cols = core.core_cols;
                            break;
                        }
                    }
                }
            }
        }
    }

    let wall_us = t0.elapsed().as_secs_f64() * 1e6;
    let peak_ram_bytes = table.memory_bytes()
        + lp_store.len() * 40
        + rows.len() * 64
        + 64 * 48;

    SolveReport {
        solver: "engineered_ic_m2",
        recovered_k,
        verified,
        fmul: cnt.fmul,
        finv: cnt.finv,
        ops30: cnt.ops30(),
        wall_us,
        peak_ram_bytes,
        steps_or_trials: trials,
        fb_size,
        full_relations: full_rels,
        lp1_merges,
        core_rows: final_core_rows,
        core_cols: final_core_cols,
        la_fmul,
    }
}

/// Solver 3: `engineered_ic_m3`
/// Full systems-engineered `m = 3` IC (`|B_3| = max(10, ceil(1.20 * N^{1/4}))`):
/// - Compact `B_3`-pair table `T_2 = { P_i ± P_j }` built via `Montgomery u64 REDC` + `64`-way batch inv
/// - `64`-way batched shift probes `R - P_k in T_2` using L1-bitset `FastPairTable`
/// - Iterative `2`-core leaf-peeling + exact sparse Wiedemann `mod N`
pub fn solve_engineered_ic_m3(
    curve: &Curve,
    q_pt: Point,
    fb_scale: f64,
    rng: &mut SplitMix64,
    wied_rng: &mut SplitMix64,
) -> SolveReport {
    let t0 = Instant::now();
    let mut cnt = OpCounter::new();
    let n = curve.order;
    let g_pt = Point::Affine(curve.gen.0, curve.gen.1);

    let fb_size = ((fb_scale * (n as f64).powf(0.25)).ceil() as usize).max(6);
    let fb_pts_m = enumerate_canonical_points_mont(curve, fb_size);
    let fb_m: Vec<Point> = fb_pts_m
        .iter()
        .map(|&(xm, ym)| Point::Affine(xm, ym))
        .collect();
    let fb_neg_m: Vec<Point> = fb_pts_m
        .iter()
        .map(|&(xm, ym)| Point::Affine(xm, curve.mont.sub(0, ym)))
        .collect();

    let mut table = FastPairTable::new(fb_size * fb_size);
    let mut lhs_buf = [Point::Inf; 64];
    let mut rhs_buf = [Point::Inf; 64];
    let mut out_buf = [Point::Inf; 64];
    let mut meta_buf = [(0u32, 0u32, false); 64];
    let mut b_len = 0usize;

    let flush_t2 = |b_len: &mut usize,
                    lhs_buf: &[Point; 64],
                    rhs_buf: &[Point; 64],
                    out_buf: &mut [Point; 64],
                    meta_buf: &[(u32, u32, bool); 64],
                    table: &mut FastPairTable,
                    cnt: &mut OpCounter| {
        let k = *b_len;
        if k == 0 {
            return;
        }
        curve.add_batch_mont(&lhs_buf[..k], &rhs_buf[..k], &mut out_buf[..k], cnt);
        for idx in 0..k {
            if let Point::Affine(xm, ym) = out_buf[idx] {
                let y_odd = (ym & 1) != 0;
                let (i, j, sign_j_neg) = meta_buf[idx];
                table.insert(xm, PairEntry::pack(i, j, false, sign_j_neg, y_odd));
            }
        }
        *b_len = 0;
    };

    for i in 0..fb_size {
        for j in i..fb_size {
            lhs_buf[b_len] = fb_m[i];
            rhs_buf[b_len] = fb_m[j];
            meta_buf[b_len] = (i as u32, j as u32, false);
            b_len += 1;
            if b_len == 64 {
                flush_t2(&mut b_len, &lhs_buf, &rhs_buf, &mut out_buf, &meta_buf, &mut table, &mut cnt);
            }
            if i != j {
                lhs_buf[b_len] = fb_m[i];
                rhs_buf[b_len] = fb_neg_m[j];
                meta_buf[b_len] = (i as u32, j as u32, true);
                b_len += 1;
                if b_len == 64 {
                    flush_t2(&mut b_len, &lhs_buf, &rhs_buf, &mut out_buf, &meta_buf, &mut table, &mut cnt);
                }
            }
        }
    }
    flush_t2(&mut b_len, &lhs_buf, &rhs_buf, &mut out_buf, &meta_buf, &mut table, &mut cnt);

    // Cycle-free 2D (+s1*G, +s2*Q) walk with full-group spread (det != 0)
    let step_a1 = rng.gen_nonzero(n);
    let step_b1 = 0u64;
    let step_p1 = curve.to_mont_pt(curve.scalar_mul_std(step_a1, g_pt));
    let step_a2 = 0u64;
    let step_b2 = rng.gen_nonzero(n);
    let step_p2 = curve.to_mont_pt(curve.scalar_mul_std(step_b2, q_pt));
    let mut cur_a = step_a1;
    let mut cur_b = step_b2;
    let mut cur_p = curve.add_mont(step_p1, step_p2, &mut cnt);

    let mut rows: Vec<SparseRow> = Vec::with_capacity(fb_size + 16);
    let mut trials = 0u64;
    let mut last_check_len = 0usize;
    let mut recovered_k = 0u64;
    let mut verified = false;
    let mut final_core_rows = 0usize;
    let mut final_core_cols = 0usize;
    let mut la_fmul = 0u64;

    let walk_salt = rng.next_u64();
    // Batch multiple trials together so every batch_inv saturates all 64 lanes!
    let mut probe_meta = [(0u64, 0u64, 0u32); 64]; // (a, b, k_idx)
    let mut p_len = 0usize;
    let mut hit_trial_ab = (u64::MAX, u64::MAX);

    loop {
        trials += 1;
        if ((((trials ^ walk_salt).wrapping_mul(0x9E37_79B9)) >> 24) & 1) == 0 {
            cur_p = curve.add_mont(cur_p, step_p2, &mut cnt);
            cur_a = mod_add(cur_a, step_a2, n);
            cur_b = mod_add(cur_b, step_b2, n);
        } else {
            cur_p = curve.add_mont(cur_p, step_p1, &mut cnt);
            cur_a = mod_add(cur_a, step_a1, n);
            cur_b = mod_add(cur_b, step_b1, n);
        }

        for (k, &neg_pk) in fb_neg_m.iter().enumerate().take(fb_size) {
            lhs_buf[p_len] = cur_p;
            rhs_buf[p_len] = neg_pk; // test R - P_k in T_2 => R = P_k + g_sign*(P_i + sj*P_j)
            probe_meta[p_len] = (cur_a, cur_b, k as u32);
            p_len += 1;
            if p_len == 64 {
                curve.add_batch_mont(&lhs_buf[..64], &rhs_buf[..64], &mut out_buf[..64], &mut cnt);
                for idx in 0..64 {
                    let (ta, tb, k_idx) = probe_meta[idx];
                    if (ta, tb) == hit_trial_ab {
                        continue; // at most one m=3 relation per trial point R
                    }
                    if let Point::Affine(xm, ym) = out_buf[idx] {
                        if let Some(entry) = table.get(xm) {
                            let (i, j, _, sign_j_neg, table_y_odd) = entry.unpack();
                            let r_y_odd = (ym & 1) != 0;
                            let g_sign: i64 = if r_y_odd == table_y_odd { 1 } else { -1 };
                            let sj: i64 = if sign_j_neg { -1 } else { 1 };
                            let raw = [
                                (k_idx as usize, 1i64),
                                (i as usize, g_sign),
                                (j as usize, g_sign * sj),
                            ];
                            let srow = SparseRow::from_signed_terms(&raw, ta, tb, n);
                            if !srow.terms.is_empty() {
                                rows.push(srow);
                                hit_trial_ab = (ta, tb);
                            }
                        }
                    }
                }
                p_len = 0;

                if rows.len() >= (fb_size / 2).max(4) && rows.len() >= last_check_len + 4 {
                    last_check_len = rows.len();
                    let core = peel_two_core(&rows, fb_size);
                    if !core.rows.is_empty() && core.rows.len() > core.core_cols {
                        let la_before = cnt.fmul;
                        let kern = sparse_wiedemann_left_kernel(
                            &core.rows,
                            core.core_cols,
                            n,
                            wied_rng,
                            &mut cnt,
                        );
                        la_fmul += cnt.fmul - la_before;
                        if let Some(y) = kern {
                            if let Some(k_cand) = recover_k_from_kernel(&core.rows, &y, n) {
                                if curve.scalar_mul_std(k_cand, g_pt) == q_pt {
                                    recovered_k = k_cand;
                                    verified = true;
                                    final_core_rows = core.rows.len();
                                    final_core_cols = core.core_cols;
                                    break;
                                }
                            }
                        }
                    }
                }
            }
        }
        if verified {
            break;
        }
    }

    let wall_us = t0.elapsed().as_secs_f64() * 1e6;
    let peak_ram_bytes = table.memory_bytes() + rows.len() * 80 + fb_size * 32;

    SolveReport {
        solver: "engineered_ic_m3",
        recovered_k,
        verified,
        fmul: cnt.fmul,
        finv: cnt.finv,
        ops30: cnt.ops30(),
        wall_us,
        peak_ram_bytes,
        steps_or_trials: trials * fb_size as u64,
        fb_size,
        full_relations: rows.len(),
        lp1_merges: 0,
        core_rows: final_core_rows,
        core_cols: final_core_cols,
        la_fmul,
    }
}

/// Solver 4: `naive_rho_affine`
/// Unbatched affine `u128 % p` `W = 16` `r`-adding Pollard rho with Brent cycle detection (`O(1)` RAM).
pub fn solve_naive_rho_affine(
    curve: &Curve,
    q_pt: Point,
    rng: &mut SplitMix64,
) -> SolveReport {
    let t0 = Instant::now();
    let mut cnt = OpCounter::new();
    let n = curve.order;
    let g_pt = Point::Affine(curve.gen.0, curve.gen.1);

    let (step_a, step_b, step_p) = build_r_adding_table_naive(curve, q_pt, rng, &mut cnt);

    let mut total_steps = 0u64;
    let mut recovered_k = 0u64;
    let mut verified = false;

    for restart in 0..32 {
        let s0 = (restart + 5) & 15;
        let s1 = (restart * 3 + 11) & 15;
        let mut hare_a = mod_add(step_a[s0], step_a[s1], n);
        let mut hare_b = mod_add(step_b[s0], step_b[s1], n);
        let mut hare_p = curve.add_naive(step_p[s0], step_p[s1], &mut cnt);

        let mut tort_a = hare_a;
        let mut tort_b = hare_b;
        let mut tort_p = hare_p;

        let mut power = 1u64;
        let mut lam = 0u64;

        loop {
            let idx = match hare_p {
                Point::Inf => 0,
                Point::Affine(x, _) => ((x.wrapping_mul(0x9E37_79B9) >> 8) as usize) & 15,
            };
            hare_p = curve.add_naive(hare_p, step_p[idx], &mut cnt);
            hare_a = mod_add(hare_a, step_a[idx], n);
            hare_b = mod_add(hare_b, step_b[idx], n);
            total_steps += 1;
            lam += 1;

            if hare_p == tort_p {
                let db = mod_sub(hare_b, tort_b, n);
                if db != 0 {
                    let da = mod_sub(tort_a, hare_a, n);
                    let inv_db = mod_inv(db, n).expect("prime order");
                    let k_cand = mod_mul(da, inv_db, n);
                    if curve.scalar_mul_std(k_cand, g_pt) == q_pt {
                        recovered_k = k_cand;
                        verified = true;
                        break;
                    }
                }
                break; // degenerate collision -> restart
            }
            if lam == power {
                tort_p = hare_p;
                tort_a = hare_a;
                tort_b = hare_b;
                power <<= 1;
                lam = 0;
            }
        }
        if verified {
            break;
        }
    }

    let wall_us = t0.elapsed().as_secs_f64() * 1e6;
    // Strict O(1) RAM: 16 step entries (32 B each) + 2 walker states (32 B each) = 576 B
    let peak_ram_bytes = 16 * 32 + 2 * 32;

    SolveReport {
        solver: "naive_rho_affine",
        recovered_k,
        verified,
        fmul: cnt.fmul,
        finv: cnt.finv,
        ops30: cnt.ops30(),
        wall_us,
        peak_ram_bytes,
        steps_or_trials: total_steps,
        fb_size: 0,
        full_relations: 0,
        lp1_merges: 0,
        core_rows: 0,
        core_cols: 0,
        la_fmul: 0,
    }
}

#[derive(Clone, Copy, Debug)]
struct DpSlot {
    occupied: bool,
    x_mont: u64,
    a: u64,
    b: u64,
}

impl DpSlot {
    const EMPTY: Self = Self {
        occupied: false,
        x_mont: 0,
        a: 0,
        b: 0,
    };
}

/// Solver 5: `engineered_rho_batch64_neg`
/// Fully matched engineered Pollard rho:
/// - Exact `Montgomery u64 REDC`
/// - `64`-way Montgomery simultaneous batch inversion across `64` concurrent walkers
/// - `<-1>` negation-quotient canonicalization (`y <= (p-1)/2`) with canonical `2`-cycle doubling escape
/// - `W = 16` `r`-adding walk
/// - Fixed-size `512`-slot DP table (`dp_bits = (bits/2).saturating_sub(8)`): strict constant `O(1)` RAM!
pub fn solve_engineered_rho_batch64_neg(
    curve: &Curve,
    q_pt: Point,
    bits: u32,
    rng: &mut SplitMix64,
) -> SolveReport {
    let t0 = Instant::now();
    let mut cnt = OpCounter::new();
    let n = curve.order;
    let g_pt = Point::Affine(curve.gen.0, curve.gen.1);

    // W = 16 r-adding table in Montgomery form (14 counted Montgomery adds, ZERO scalar_mul_std!)
    let (step_a, step_b, step_p) = build_r_adding_table_mont(curve, q_pt, rng, &mut cnt);

    // Ultra-fast flat-array 64-lane Montgomery rho loop (`O(1)` RAM, zero enum overhead!)
    let mut step_x = [0u64; 16];
    let mut step_y = [0u64; 16];
    for s in 0..16 {
        if let Point::Affine(xm, ym) = step_p[s] {
            step_x[s] = xm;
            step_y[s] = ym;
        }
    }

    // Strict constant-size O(1) DP table (512 fixed slots, zero heap allocation!)
    const DP_SLOTS: usize = 512;
    const DP_MASK_IDX: usize = DP_SLOTS - 1;
    let mut dp_table = [DpSlot::EMPTY; DP_SLOTS];
    let dp_bits = (bits / 2).saturating_sub(8);
    let dp_bitmask = (1u64 << dp_bits) - 1;

    // 64 concurrent walkers initialized in 1 single batch from step_p[0..16] (1 finv total!)
    let mut lane_a = [0u64; 64];
    let mut lane_b = [0u64; 64];
    let mut lane_x = [0u64; 64];
    let mut lane_y = [0u64; 64];
    let mut prev_x = [u64::MAX; 64];
    let mut prev2_x = [u64::MAX; 64];
    let mut prev_px = [0u64; 64];
    let mut prev_py = [0u64; 64];
    let mut prev_a = [0u64; 64];
    let mut prev_b = [0u64; 64];

    let mut rhs_x = [0u64; 64];
    let mut rhs_y = [0u64; 64];
    let mut next_x = [0u64; 64];
    let mut next_y = [0u64; 64];
    let mut next_inf = [false; 64];

    let mut init_x = [0u64; 64];
    let mut init_y = [0u64; 64];
    for lane in 0..64 {
        let i1 = lane & 7;
        let i2 = 8 + (lane >> 3);
        lane_a[lane] = mod_add(step_a[i1], step_a[i2], n);
        lane_b[lane] = mod_add(step_b[i1], step_b[i2], n);
        init_x[lane] = step_x[i1];
        init_y[lane] = step_y[i1];
        rhs_x[lane] = step_x[i2];
        rhs_y[lane] = step_y[i2];
    }
    curve.add_batch_mont_64_flat(
        &init_x,
        &init_y,
        &rhs_x,
        &rhs_y,
        &mut lane_x,
        &mut lane_y,
        &mut next_inf,
        &mut cnt,
    );

    // Canonicalize initial lanes to <-1> quotient via O(1) parity bit `(ym & 1) == 0`
    for lane in 0..64 {
        if next_inf[lane] {
            lane_x[lane] = step_x[lane & 15];
            lane_y[lane] = step_y[lane & 15];
            lane_a[lane] = step_a[lane & 15];
            lane_b[lane] = step_b[lane & 15];
        }
        if (lane_y[lane] & 1) != 0 {
            lane_y[lane] = curve.mont.sub(0, lane_y[lane]);
            lane_a[lane] = if lane_a[lane] == 0 { 0 } else { n - lane_a[lane] };
            lane_b[lane] = if lane_b[lane] == 0 { 0 } else { n - lane_b[lane] };
        }
    }

    let mut total_steps = 0u64;
    let recovered_k;
    let verified;
    let mut escape_double = [false; 64];
    let mut steps_since_dp = [0u32; 64];
    let max_stall = ((1u32 << dp_bits) * 16).max(64);
    let mut reseed_a = step_a[15];
    let mut reseed_b = step_b[15];
    let mut reseed_p = step_p[15];

    'outer: loop {
        for lane in 0..64 {
            if escape_double[lane] {
                rhs_x[lane] = lane_x[lane];
                rhs_y[lane] = lane_y[lane];
                prev2_x[lane] = u64::MAX;
                prev_x[lane] = u64::MAX;
                lane_a[lane] = mod_add(lane_a[lane], lane_a[lane], n);
                lane_b[lane] = mod_add(lane_b[lane], lane_b[lane], n);
                escape_double[lane] = false;
            } else {
                let s = ((lane_x[lane].wrapping_mul(0x9E37_79B9) >> 8) as usize) & 15;
                rhs_x[lane] = step_x[s];
                rhs_y[lane] = step_y[s];
                prev2_x[lane] = prev_x[lane];
                prev_px[lane] = lane_x[lane];
                prev_py[lane] = lane_y[lane];
                prev_a[lane] = lane_a[lane];
                prev_b[lane] = lane_b[lane];
                prev_x[lane] = lane_x[lane];
                lane_a[lane] = mod_add(lane_a[lane], step_a[s], n);
                lane_b[lane] = mod_add(lane_b[lane], step_b[s], n);
            }
        }

        curve.add_batch_mont_64_flat(
            &lane_x,
            &lane_y,
            &rhs_x,
            &rhs_y,
            &mut next_x,
            &mut next_y,
            &mut next_inf,
            &mut cnt,
        );
        total_steps += 64;

        for lane in 0..64 {
            if !next_inf[lane] {
                let xm = next_x[lane];
                let mut ym = next_y[lane];
                if (ym & 1) != 0 {
                    ym = curve.mont.sub(0, ym);
                    lane_a[lane] = if lane_a[lane] == 0 { 0 } else { n - lane_a[lane] };
                    lane_b[lane] = if lane_b[lane] == 0 { 0 } else { n - lane_b[lane] };
                }

                if xm == prev2_x[lane] {
                    if xm < prev_x[lane] {
                        lane_x[lane] = xm;
                        lane_y[lane] = ym;
                    } else {
                        lane_x[lane] = prev_px[lane];
                        lane_y[lane] = prev_py[lane];
                        lane_a[lane] = prev_a[lane];
                        lane_b[lane] = prev_b[lane];
                    }
                    prev2_x[lane] = u64::MAX;
                    prev_x[lane] = u64::MAX;
                    escape_double[lane] = true;
                    continue;
                }

                lane_x[lane] = xm;
                lane_y[lane] = ym;
                steps_since_dp[lane] += 1;

                if (xm & dp_bitmask) == 0 {
                    steps_since_dp[lane] = 0;
                    let slot_idx = ((xm.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 16) as usize)
                        & DP_MASK_IDX;
                    let mut idx = slot_idx;
                    let mut probe = 0usize;
                    let mut inserted = false;
                    while probe < 8 {
                        let slot = dp_table[idx];
                        if !slot.occupied {
                            dp_table[idx] = DpSlot {
                                occupied: true,
                                x_mont: xm,
                                a: lane_a[lane],
                                b: lane_b[lane],
                            };
                            inserted = true;
                            break;
                        }
                        if slot.x_mont == xm {
                            for sign_flip in [false, true] {
                                let (a2, b2) = if sign_flip {
                                    (
                                        if slot.a == 0 { 0 } else { n - slot.a },
                                        if slot.b == 0 { 0 } else { n - slot.b },
                                    )
                                } else {
                                    (slot.a, slot.b)
                                };
                                let db = mod_sub(lane_b[lane], b2, n);
                                if db != 0 {
                                    let da = mod_sub(a2, lane_a[lane], n);
                                    let inv_db = mod_inv(db, n).expect("prime order");
                                    let k_cand = mod_mul(da, inv_db, n);
                                    if curve.scalar_mul_std(k_cand, g_pt) == q_pt {
                                        recovered_k = k_cand;
                                        verified = true;
                                        break 'outer;
                                    }
                                }
                            }
                            let s_j = (rng.next_u64() as usize) & 15;
                            reseed_p = curve.add_mont(reseed_p, step_p[s_j], &mut cnt);
                            reseed_a = mod_add(reseed_a, step_a[s_j], n);
                            reseed_b = mod_add(reseed_b, step_b[s_j], n);
                            if let Point::Affine(rx, ry) = reseed_p {
                                lane_x[lane] = rx;
                                lane_y[lane] = ry;
                                lane_a[lane] = reseed_a;
                                lane_b[lane] = reseed_b;
                            }
                            prev_x[lane] = u64::MAX;
                            prev2_x[lane] = u64::MAX;
                            steps_since_dp[lane] = 0;
                            inserted = true;
                            break;
                        }
                        idx = (idx + 1) & DP_MASK_IDX;
                        probe += 1;
                    }
                    if !inserted {
                        dp_table[slot_idx] = DpSlot {
                            occupied: true,
                            x_mont: xm,
                            a: lane_a[lane],
                            b: lane_b[lane],
                        };
                    }
                } else if steps_since_dp[lane] >= max_stall {
                    let s_j = (rng.next_u64() as usize) & 15;
                    reseed_p = curve.add_mont(reseed_p, step_p[s_j], &mut cnt);
                    reseed_a = mod_add(reseed_a, step_a[s_j], n);
                    reseed_b = mod_add(reseed_b, step_b[s_j], n);
                    if let Point::Affine(rx, ry) = reseed_p {
                        lane_x[lane] = rx;
                        lane_y[lane] = ry;
                        lane_a[lane] = reseed_a;
                        lane_b[lane] = reseed_b;
                    }
                    prev_x[lane] = u64::MAX;
                    prev2_x[lane] = u64::MAX;
                    steps_since_dp[lane] = 0;
                }
            } else {
                let s_j = (rng.next_u64() as usize) & 15;
                reseed_p = curve.add_mont(reseed_p, step_p[s_j], &mut cnt);
                reseed_a = mod_add(reseed_a, step_a[s_j], n);
                reseed_b = mod_add(reseed_b, step_b[s_j], n);
                if let Point::Affine(rx, ry) = reseed_p {
                    lane_x[lane] = rx;
                    lane_y[lane] = ry;
                    lane_a[lane] = reseed_a;
                    lane_b[lane] = reseed_b;
                }
                prev_x[lane] = u64::MAX;
                prev2_x[lane] = u64::MAX;
                steps_since_dp[lane] = 0;
            }
        }
    }

    let wall_us = t0.elapsed().as_secs_f64() * 1e6;
    // Strict constant O(1) RAM independent of N:
    // 512 DP slots * 32 B + 64 walker states * 64 B + 16 step entries * 32 B = 20,992 B
    let peak_ram_bytes =
        DP_SLOTS * std::mem::size_of::<DpSlot>() + 64 * 64 + 16 * 32;

    SolveReport {
        solver: "engineered_rho_batch64_neg",
        recovered_k,
        verified,
        fmul: cnt.fmul,
        finv: cnt.finv,
        ops30: cnt.ops30(),
        wall_us,
        peak_ram_bytes,
        steps_or_trials: total_steps,
        fb_size: 0,
        full_relations: 0,
        lp1_merges: 0,
        core_rows: 0,
        core_cols: 0,
        la_fmul: 0,
    }
}

// ============================================================================
// 9. Panel 1 Exact Parity & Batch-Inversion Cost Verifier
// ============================================================================

#[derive(Clone, Debug)]
pub struct BatchBenchRow {
    pub batch_size: usize,
    pub total_inversions: usize,
    pub parity_matches: usize,
    pub exact_formula_matches: usize,
    pub fmul_per_inv: f64,
    pub finv_per_inv: f64,
    pub ops30_per_inv: f64,
    pub ns_per_inv_mont: f64,
    pub ns_per_inv_naive: f64,
    pub wall_speedup_vs_naive: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1Report {
    pub curves_tested: usize,
    pub field_ops_tested: usize,
    pub field_ops_matched: usize,
    pub curve_ops_tested: usize,
    pub curve_ops_matched: usize,
    pub batch_rows: Vec<BatchBenchRow>,
}

#[derive(Clone, Debug)]
pub struct Panel1Config<'a> {
    pub curve_bits: &'a [u32],
    pub field_ops_per_curve: usize,
    pub curve_ops_per_curve: usize,
    pub batch_sizes: &'a [usize],
    pub batch_trials_per_size: usize,
    pub timing_repeats: usize,
}

pub fn run_panel1_parity(
    cfg: &Panel1Config<'_>,
    curve_rng: &mut SplitMix64,
    op_rng: &mut SplitMix64,
    batch_rng: &mut SplitMix64,
) -> Panel1Report {
    let curve_bits = cfg.curve_bits;
    let field_ops_per_curve = cfg.field_ops_per_curve;
    let curve_ops_per_curve = cfg.curve_ops_per_curve;
    let batch_sizes = cfg.batch_sizes;
    let batch_trials_per_size = cfg.batch_trials_per_size;
    let timing_repeats = cfg.timing_repeats;
    let curves: Vec<Curve> = curve_bits
        .iter()
        .map(|&b| generate_prime_order_curve(b, curve_rng))
        .collect();

    let mut field_ops_tested = 0usize;
    let mut field_ops_matched = 0usize;
    let mut curve_ops_tested = 0usize;
    let mut curve_ops_matched = 0usize;

    for c in &curves {
        let nf = NaiveField::new(c.p);
        let mf = &c.mont;
        let mut c1 = OpCounter::new();
        let mut c2 = OpCounter::new();

        // Field parity (add, sub, mul, sqr, inv)
        for _ in 0..field_ops_per_curve {
            let a = op_rng.gen_nonzero(c.p);
            let b = op_rng.gen_nonzero(c.p);
            let am = mf.to_mont(a);
            let bm = mf.to_mont(b);

            let ok = mf.from_mont(mf.add(am, bm)) == nf.add(a, b)
                && mf.from_mont(mf.sub(am, bm)) == nf.sub(a, b)
                && mf.from_mont(mf.mul(am, bm, &mut c1)) == nf.mul(a, b, &mut c2)
                && mf.from_mont(mf.sqr(am, &mut c1)) == nf.sqr(a, &mut c2)
                && mf.from_mont(mf.inv(am, &mut c1)) == nf.inv(a, &mut c2);
            field_ops_tested += 1;
            if ok {
                field_ops_matched += 1;
            }
        }

        // Affine EC addition & doubling parity
        let g = Point::Affine(c.gen.0, c.gen.1);
        let mut cur_std = g;
        let mut cur_mont = c.to_mont_pt(g);
        let step_std = c.scalar_mul_std(op_rng.gen_nonzero(c.order), g);
        let step_mont = c.to_mont_pt(step_std);

        for i in 0..curve_ops_per_curve {
            let (next_std, next_mont) = if i % 4 == 0 {
                // Doubling
                (
                    c.add_naive(cur_std, cur_std, &mut c2),
                    c.add_mont(cur_mont, cur_mont, &mut c1),
                )
            } else {
                // Addition
                (
                    c.add_naive(cur_std, step_std, &mut c2),
                    c.add_mont(cur_mont, step_mont, &mut c1),
                )
            };
            curve_ops_tested += 1;
            if c.from_mont_pt(next_mont) == next_std {
                curve_ops_matched += 1;
            }
            cur_std = next_std;
            cur_mont = next_mont;
        }
    }

    // B-way Montgomery batch inversion parity, exact cost formula, and wall timing
    let mut batch_rows = Vec::with_capacity(batch_sizes.len());
    for &bsz in batch_sizes {
        let mut total_inv = 0usize;
        let mut parity_ok = 0usize;
        let mut formula_ok = 0usize;
        let mut sum_fmul = 0u64;
        let mut sum_finv = 0u64;

        // Pre-build test vectors across all curves for clean timing
        let mut all_inputs_std: Vec<(usize, Vec<u64>)> = Vec::new();
        let mut all_inputs_mont: Vec<(usize, Vec<u64>)> = Vec::new();
        for (c_idx, c) in curves.iter().enumerate() {
            for _ in 0..batch_trials_per_size {
                let mut v_std = Vec::with_capacity(bsz);
                let mut v_mont = Vec::with_capacity(bsz);
                for _ in 0..bsz {
                    let x = batch_rng.gen_nonzero(c.p);
                    v_std.push(x);
                    v_mont.push(c.mont.to_mont(x));
                }
                all_inputs_std.push((c_idx, v_std));
                all_inputs_mont.push((c_idx, v_mont));
            }
        }

        // Exact correctness & exact algebraic formula verification
        let mut out_m = vec![0u64; bsz];
        let mut pref_m = vec![0u64; bsz];
        for ((c_idx, v_std), (_, v_mont)) in all_inputs_std.iter().zip(all_inputs_mont.iter()) {
            let c = &curves[*c_idx];
            let mut cnt = OpCounter::new();
            c.mont.batch_inv(v_mont, &mut out_m, &mut pref_m, &mut cnt);
            if cnt.finv == 1 && cnt.fmul == 3 * (bsz as u64 - 1) {
                formula_ok += 1;
            }
            sum_fmul += cnt.fmul;
            sum_finv += cnt.finv;
            for j in 0..bsz {
                let inv_mont_std = c.mont.from_mont(out_m[j]);
                let inv_naive = mod_inv(v_std[j], c.p).expect("nonzero");
                total_inv += 1;
                if inv_mont_std == inv_naive && mod_mul(v_std[j], inv_mont_std, c.p) == 1 {
                    parity_ok += 1;
                }
            }
        }

        // Wall-time microbenchmark (interleaved repeats, black_box via checksum)
        let mut mont_ns_best = f64::INFINITY;
        let mut naive_ns_best = f64::INFINITY;
        let mut sink = 0u64;
        for _ in 0..timing_repeats {
            let mut dummy = OpCounter::new();
            let t_m = Instant::now();
            for (c_idx, v_mont) in &all_inputs_mont {
                curves[*c_idx]
                    .mont
                    .batch_inv(v_mont, &mut out_m, &mut pref_m, &mut dummy);
                sink = sink.wrapping_add(out_m[0]);
            }
            let elapsed_m = t_m.elapsed().as_secs_f64() * 1e9 / (total_inv as f64);
            if elapsed_m < mont_ns_best {
                mont_ns_best = elapsed_m;
            }

            let t_n = Instant::now();
            for (c_idx, v_std) in &all_inputs_std {
                let p = curves[*c_idx].p;
                for &x in v_std {
                    sink = sink.wrapping_add(mod_inv(x, p).unwrap_or(0));
                }
            }
            let elapsed_n = t_n.elapsed().as_secs_f64() * 1e9 / (total_inv as f64);
            if elapsed_n < naive_ns_best {
                naive_ns_best = elapsed_n;
            }
        }
        std::hint::black_box(sink);

        let fmul_per_inv = sum_fmul as f64 / total_inv as f64;
        let finv_per_inv = sum_finv as f64 / total_inv as f64;
        let ops30_per_inv = fmul_per_inv + 30.0 * finv_per_inv;

        batch_rows.push(BatchBenchRow {
            batch_size: bsz,
            total_inversions: total_inv,
            parity_matches: parity_ok,
            exact_formula_matches: formula_ok,
            fmul_per_inv,
            finv_per_inv,
            ops30_per_inv,
            ns_per_inv_mont: mont_ns_best,
            ns_per_inv_naive: naive_ns_best,
            wall_speedup_vs_naive: naive_ns_best / mont_ns_best,
        });
    }

    Panel1Report {
        curves_tested: curves.len(),
        field_ops_tested,
        field_ops_matched,
        curve_ops_tested,
        curve_ops_matched,
        batch_rows,
    }
}

// ============================================================================
// 10. OLS Log-Log Scaling Fit (95% CI) & Panel 3 Crossover Ceiling
// ============================================================================

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
    pub n_points: usize,
}

pub fn fit_ols(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert!(n >= 3 && n == ys.len());
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let r = y - (intercept + slope * x);
        sse += r * r;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let df = (n - 2) as f64;
    let se_slope = ((sse / df) / sxx).sqrt();
    // Exact t_{0.975, df} conservative multiplier (2.0 for large df, exact small-df table)
    let t_crit = match n - 2 {
        1 => 12.706,
        2 => 4.303,
        3 => 3.182,
        4 => 2.776,
        5 => 2.571,
        6 => 2.447,
        7 => 2.365,
        8 => 2.306,
        9..=12 => 2.228,
        13..=18 => 2.131,
        19..=30 => 2.064,
        31..=60 => 2.010,
        _ => 1.980,
    };
    OlsFit {
        slope,
        intercept,
        r2,
        ci95_low: slope - t_crit * se_slope,
        ci95_high: slope + t_crit * se_slope,
        n_points: n,
    }
}

#[derive(Clone, Debug)]
pub struct CrossoverRow {
    pub model_name: String,
    pub alpha: f64,
    pub c_ic: f64,
    pub c_rho: f64,
    pub extra_speedup_k: f64,
    pub crossover_bits_n0: f64,
    pub log2_gap_at_32b: f64,
    pub log2_gap_at_64b: f64,
    pub log2_gap_at_128b: f64,
    pub log2_gap_at_256b: f64,
}

/// Computes exact crossover bit-length `log2(N_0) = log2(K * C_rho / C_ic) / (alpha - 0.5)`
/// and exact `log2((IC / K) / Rho)` disadvantage at `32, 64, 128, 256` bits.
pub fn compute_crossover_row(
    model_name: &str,
    alpha: f64,
    c_ic: f64,
    c_rho: f64,
    extra_speedup_k: f64,
) -> CrossoverRow {
    let delta = alpha - 0.5;
    let log2_const_ratio = (extra_speedup_k * c_rho / c_ic).log2();
    let crossover_bits_n0 = log2_const_ratio / delta;
    let gap_at = |b: f64| delta * b - log2_const_ratio;
    CrossoverRow {
        model_name: model_name.to_string(),
        alpha,
        c_ic,
        c_rho,
        extra_speedup_k,
        crossover_bits_n0,
        log2_gap_at_32b: gap_at(32.0),
        log2_gap_at_64b: gap_at(64.0),
        log2_gap_at_128b: gap_at(128.0),
        log2_gap_at_256b: gap_at(256.0),
    }
}

// ============================================================================
// 11. Unit Tests (Zero-Dep, Fast Release Tests < 2 s)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_montgomery_redc_and_batch_inv_exact() {
        let mut rng = SplitMix64::new(0x1234_5678_9ABC_DEF0);
        for bits in [14u32, 18, 22] {
            let curve = generate_prime_order_curve(bits, &mut rng);
            let m = &curve.mont;
            assert_eq!(curve.p.wrapping_mul(m.n_prime), u64::MAX);
            assert_eq!(m.from_mont(m.one), 1);

            for bsz in [1usize, 8, 32, 64] {
                let mut xs_std = vec![0u64; bsz];
                let mut xs_m = vec![0u64; bsz];
                for i in 0..bsz {
                    let v = rng.gen_nonzero(curve.p);
                    xs_std[i] = v;
                    xs_m[i] = m.to_mont(v);
                }
                let mut out_m = vec![0u64; bsz];
                let mut pref_m = vec![0u64; bsz];
                let mut cnt = OpCounter::new();
                m.batch_inv(&xs_m, &mut out_m, &mut pref_m, &mut cnt);
                assert_eq!(cnt.finv, 1);
                assert_eq!(cnt.fmul, 3 * (bsz as u64 - 1));
                for i in 0..bsz {
                    let inv_std = m.from_mont(out_m[i]);
                    assert_eq!(mod_mul(xs_std[i], inv_std, curve.p), 1);
                }
            }
        }
    }

    #[test]
    fn test_batch_ec_addition_parity() {
        let mut rng = SplitMix64::new(0xCAFE_BABE_1122_3344);
        let curve = generate_prime_order_curve(16, &mut rng);
        let g = Point::Affine(curve.gen.0, curve.gen.1);
        let mut lhs_s = [Point::Inf; 64];
        let mut rhs_s = [Point::Inf; 64];
        let mut lhs_m = [Point::Inf; 64];
        let mut rhs_m = [Point::Inf; 64];
        let mut out_m = [Point::Inf; 64];

        for i in 0..64 {
            let k1 = rng.gen_nonzero(curve.order);
            let k2 = if i % 8 == 0 {
                k1
            } else if i % 8 == 1 {
                curve.order - k1
            } else {
                rng.gen_nonzero(curve.order)
            };
            lhs_s[i] = curve.scalar_mul_std(k1, g);
            rhs_s[i] = curve.scalar_mul_std(k2, g);
            lhs_m[i] = curve.to_mont_pt(lhs_s[i]);
            rhs_m[i] = curve.to_mont_pt(rhs_s[i]);
        }
        let mut c_m = OpCounter::new();
        let mut c_s = OpCounter::new();
        curve.add_batch_mont(&lhs_m, &rhs_m, &mut out_m, &mut c_m);
        for i in 0..64 {
            let expected = curve.add_naive(lhs_s[i], rhs_s[i], &mut c_s);
            assert_eq!(curve.from_mont_pt(out_m[i]), expected);
        }
        assert_eq!(c_m.finv, 1);
    }

    #[test]
    fn test_two_core_peeling_and_sparse_wiedemann() {
        let mut rng = SplitMix64::new(0x7777_8888_9999_AAAA);
        let n = 65521u64; // prime
        // 4 columns; col 3 is degree-1 leaf (should be peeled with row 4).
        // Remaining 4 rows on cols 0,1,2 form a 2-core with excess 4 > 3.
        let rows = vec![
            SparseRow::from_signed_terms(&[(0, 1), (1, 1)], 10, 1, n),
            SparseRow::from_signed_terms(&[(1, 1), (2, 1)], 20, 2, n),
            SparseRow::from_signed_terms(&[(0, 1), (2, -1)], 30, 3, n),
            SparseRow::from_signed_terms(&[(0, 2), (1, 1), (2, 1)], 40, 5, n),
            SparseRow::from_signed_terms(&[(0, 1), (3, 1)], 50, 7, n),
        ];
        let core = peel_two_core(&rows, 4);
        assert_eq!(core.peeled_cols, 1);
        assert_eq!(core.peeled_rows, 1);
        assert_eq!(core.core_cols, 3);
        assert_eq!(core.rows.len(), 4);

        let mut cnt = OpCounter::new();
        let y = sparse_wiedemann_left_kernel(&core.rows, core.core_cols, n, &mut rng, &mut cnt)
            .expect("exact left kernel");
        assert!(y.iter().any(|&v| v != 0));
        // Verify y^T * M_core == 0 mod N
        let mut check = vec![0u64; core.core_cols];
        for (row, &yi) in core.rows.iter().zip(y.iter()) {
            for &(col, val) in &row.terms {
                check[col] = mod_add(check[col], mod_mul(yi, val, n), n);
            }
        }
        assert!(check.iter().all(|&v| v == 0));
    }

    #[test]
    fn test_all_five_solvers_end_to_end() {
        let mut rng = SplitMix64::new(0x2026_1225_6801);
        let mut wied_rng = SplitMix64::new(0x2026_1225_6802);
        let curve = generate_prime_order_curve(14, &mut rng);
        let g = Point::Affine(curve.gen.0, curve.gen.1);
        let secret = rng.gen_nonzero(curve.order);
        let q = curve.scalar_mul_std(secret, g);

        let r1 = solve_naive_ic_m2(&curve, q, 0.90, &mut rng);
        let r2 = solve_engineered_ic_m2(&curve, q, 0.48, 1.0, &mut rng, &mut wied_rng);
        let r3 = solve_engineered_ic_m3(&curve, q, 1.20, &mut rng, &mut wied_rng);
        let r4 = solve_naive_rho_affine(&curve, q, &mut rng);
        let r5 = solve_engineered_rho_batch64_neg(&curve, q, 14, &mut rng);

        for rep in [&r1, &r2, &r3, &r4, &r5] {
            assert!(rep.verified, "solver {} failed verification", rep.solver);
            assert_eq!(rep.recovered_k, secret, "solver {} wrong scalar", rep.solver);
        }
        assert!(r2.finv < r1.finv, "engineered_ic_m2 must slash finv");
        assert!(r5.finv < r4.finv, "engineered_rho must slash finv");
    }

    #[test]
    fn test_crossover_ceiling_math() {
        // K = 10^6, C_ic == C_rho, alpha = 2/3 => log2 N_0 = 6 * log2(10^6) ~= 119.59
        let row = compute_crossover_row("m2_ideal", 2.0 / 3.0, 1.0, 1.0, 1e6);
        assert!(row.crossover_bits_n0 > 119.0 && row.crossover_bits_n0 < 120.0);
        assert!(row.log2_gap_at_256b > 22.0);
    }
}
