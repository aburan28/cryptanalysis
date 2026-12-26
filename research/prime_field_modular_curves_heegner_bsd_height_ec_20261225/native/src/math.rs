//! Exact prime-field arithmetic, elliptic curve operations, EEA rational reconstruction,
//! u128 integer factorization/radical, exact BigInt/BigRat arithmetic for E(Q),
//! W=16 negation Pollard rho, and statistical estimators.

use std::collections::HashMap;

// ---------------------------------------------------------------------------
// Deterministic SplitMix64 PRNG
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

    pub fn rand_range_inclusive(&mut self, lo: u64, hi: u64) -> u64 {
        let span = hi - lo + 1;
        lo + (self.next_u64() % span)
    }
}

// ---------------------------------------------------------------------------
// Modular Arithmetic (u64 / u128)
// ---------------------------------------------------------------------------

#[inline]
pub fn mod_norm_i64(a: i64, p: u64) -> u64 {
    let r = (a as i128).rem_euclid(p as i128);
    r as u64
}

#[inline]
pub fn mod_norm_i128(a: i128, p: u64) -> u64 {
    a.rem_euclid(p as i128) as u64
}

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    if s >= p as u128 {
        (s - p as u128) as u64
    } else {
        s as u64
    }
}

#[inline]
pub fn mod_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, p: u64) -> u64 {
    (((a as u128) * (b as u128)) % (p as u128)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mod_mul(res, base, p);
        }
        base = mod_mul(base, base, p);
        exp >>= 1;
    }
    res
}

pub fn mod_inv(a: u64, p: u64) -> Option<u64> {
    if a == 0 || p <= 1 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = p as i128;
    let mut new_r: i128 = (a % p) as i128;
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
        t += p as i128;
    }
    Some(t as u64)
}

pub fn legendre(a: u64, p: u64) -> i32 {
    let x = a % p;
    if x == 0 {
        return 0;
    }
    let r = mod_pow(x, (p - 1) / 2, p);
    if r == 1 {
        1
    } else {
        -1
    }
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
    while d.is_multiple_of(2) {
        d /= 2;
        s += 1;
    }
    for &a in &[2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        if a.is_multiple_of(n) {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut comp = true;
        for _ in 1..s {
            x = mod_mul(x, x, n);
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

pub fn primes_up_to(limit: usize) -> Vec<u64> {
    let mut sieve = vec![true; limit + 1];
    sieve[0] = false;
    if limit >= 1 {
        sieve[1] = false;
    }
    let mut i = 2usize;
    while i * i <= limit {
        if sieve[i] {
            let mut j = i * i;
            while j <= limit {
                sieve[j] = false;
                j += i;
            }
        }
        i += 1;
    }
    (2..=limit).filter(|&k| sieve[k]).map(|k| k as u64).collect()
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

pub fn gcd_u128(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

pub fn isqrt_u64(n: u64) -> u64 {
    let mut x = (n as f64).sqrt() as u64;
    while (x as u128) * (x as u128) > n as u128 {
        x -= 1;
    }
    while ((x as u128) + 1) * ((x as u128) + 1) <= n as u128 {
        x += 1;
    }
    x
}

pub fn isqrt_u128(n: u128) -> u128 {
    if n == 0 {
        return 0;
    }
    let mut x = 1u128 << ((128 - n.leading_zeros()).div_ceil(2));
    loop {
        let y = (x + n / x) >> 1;
        if y >= x {
            return x;
        }
        x = y;
    }
}

// ---------------------------------------------------------------------------
// Exact u128 Factorization & Squarefree Radical rad(n)
// (Used in Panel 3A for |Delta(E_lift)| up to ~60 bits)
// ---------------------------------------------------------------------------

fn mod_mul_u128(a: u128, b: u128, m: u128) -> u128 {
    // Assumes m < 2^64 (for our Panel 3A |Delta| <= 2^59, fits in u64 after reduction).
    // Safe fallback double-and-add if m >= 2^64.
    if m <= u64::MAX as u128 {
        let a64 = (a % m) as u64;
        let b64 = (b % m) as u64;
        ((a64 as u128) * (b64 as u128)) % m
    } else {
        let mut res = 0u128;
        let mut x = a % m;
        let mut y = b % m;
        while y > 0 {
            if y & 1 == 1 {
                res = if res >= m - x { res - (m - x) } else { res + x };
            }
            x = if x >= m - x { x - (m - x) } else { x + x };
            y >>= 1;
        }
        res
    }
}

fn mod_pow_u128(mut base: u128, mut exp: u128, m: u128) -> u128 {
    let mut res = 1u128 % m;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mod_mul_u128(res, base, m);
        }
        base = mod_mul_u128(base, base, m);
        exp >>= 1;
    }
    res
}

pub fn is_prime_u128(n: u128) -> bool {
    if n <= u64::MAX as u128 {
        return is_prime_u64(n as u64);
    }
    for &p in &[2u128, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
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
    for &a in &[2u128, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        let mut x = mod_pow_u128(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut comp = true;
        for _ in 1..s {
            x = mod_mul_u128(x, x, n);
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

fn pollard_rho_u128(n: u128) -> u128 {
    if n.is_multiple_of(2) {
        return 2;
    }
    for c in 1u128..64 {
        let mut x = 2u128;
        let mut y = 2u128;
        let mut d = 1u128;
        let f = |v: u128| -> u128 {
            let sq = mod_mul_u128(v, v, n);
            let s = sq + c;
            if s >= n {
                s - n
            } else {
                s
            }
        };
        while d == 1 {
            x = f(x);
            y = f(f(y));
            let diff = x.abs_diff(y);
            d = gcd_u128(diff, n);
        }
        if d != n {
            return d;
        }
    }
    n
}

fn factor_rec_u128(n: u128, out: &mut Vec<u128>) {
    if n <= 1 {
        return;
    }
    if is_prime_u128(n) {
        out.push(n);
        return;
    }
    let d = pollard_rho_u128(n);
    if d == n {
        // Fallback trial division
        let mut t = 3u128;
        while t * t <= n {
            if n.is_multiple_of(t) {
                factor_rec_u128(t, out);
                factor_rec_u128(n / t, out);
                return;
            }
            t += 2;
        }
        out.push(n);
    } else {
        factor_rec_u128(d, out);
        factor_rec_u128(n / d, out);
    }
}

pub fn factor_u128(mut n: u128) -> Vec<u128> {
    let mut factors = Vec::new();
    for &p in &[
        2u128, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79,
        83, 89, 97,
    ] {
        while n.is_multiple_of(p) {
            factors.push(p);
            n /= p;
        }
    }
    if n > 1 {
        factor_rec_u128(n, &mut factors);
    }
    factors.sort_unstable();
    factors
}

pub fn rad_u128(n: u128) -> u128 {
    if n == 0 {
        return 0;
    }
    let mut facs = factor_u128(n);
    facs.dedup();
    facs.into_iter().product()
}

// ---------------------------------------------------------------------------
// Extended Euclidean Algorithm (EEA) Rational Reconstruction
// ---------------------------------------------------------------------------

/// Standard EEA rational reconstruction: finds unique (u, v) with gcd(|u|, v) = 1,
/// |u| < B, 0 < v < B where B = floor(sqrt(p / 2)) (strict: 2*u^2 < p and 2*v^2 < p),
/// such that u == x * v (mod p). Returns (Option<(u, v)>, eea_steps).
pub fn eea_rational_reconstruct(x: u64, p: u64) -> (Option<(i64, i64)>, u64) {
    let bound = isqrt_u64(p / 2) as i128;
    let mut r0: i128 = p as i128;
    let mut r1: i128 = (x % p) as i128;
    let mut t0: i128 = 0;
    let mut t1: i128 = 1;
    let mut steps: u64 = 0;

    if r1 == 0 {
        return (Some((0, 1)), 1);
    }

    while r1 >= bound && r1 != 0 {
        let q = r0 / r1;
        let nr = r0 - q * r1;
        let nt = t0 - q * t1;
        r0 = r1;
        r1 = nr;
        t0 = t1;
        t1 = nt;
        steps += 1;
    }

    let mut u = r1;
    let mut v = t1;
    if v < 0 {
        u = -u;
        v = -v;
    }
    if v > 0 && v < bound && u.abs() < bound && gcd_u64(u.unsigned_abs() as u64, v as u64) == 1 {
        // Verify u == x * v (mod p)
        let lhs = mod_norm_i128(u, p);
        let rhs = mod_mul(x % p, (v as u64) % p, p);
        if lhs == rhs {
            return (Some((u as i64, v as i64)), steps.max(1));
        }
    }
    (None, steps.max(1))
}

/// Shortest EEA lattice vector (r, t) with r <= sqrt(p) for height-based predictor scoring.
pub fn eea_min_vector(x: u64, p: u64) -> (i64, i64, u64) {
    let bound = isqrt_u64(p) as i128;
    let mut r0: i128 = p as i128;
    let mut r1: i128 = (x % p) as i128;
    let mut t0: i128 = 0;
    let mut t1: i128 = 1;
    let mut steps: u64 = 0;
    if r1 == 0 {
        return (0, 1, 1);
    }
    while r1 > bound && r1 != 0 {
        let q = r0 / r1;
        let nr = r0 - q * r1;
        let nt = t0 - q * t1;
        r0 = r1;
        r1 = nr;
        t0 = t1;
        t1 = nt;
        steps += 1;
    }
    let mut u = r1;
    let mut v = t1;
    if v < 0 {
        u = -u;
        v = -v;
    }
    (u as i64, v as i64, steps.max(1))
}

// ---------------------------------------------------------------------------
// Long-Weierstrass Curve Point Counting & 37a1 Arithmetic over F_p
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug)]
pub struct LongWeierstrass {
    pub a1: i64,
    pub a2: i64,
    pub a3: i64,
    pub a4: i64,
    pub a6: i64,
}

impl LongWeierstrass {
    /// Exact point count #E(F_ell) for any prime ell >= 2.
    pub fn count_fp(&self, ell: u64) -> u64 {
        let a1 = mod_norm_i64(self.a1, ell);
        let a2 = mod_norm_i64(self.a2, ell);
        let a3 = mod_norm_i64(self.a3, ell);
        let a4 = mod_norm_i64(self.a4, ell);
        let a6 = mod_norm_i64(self.a6, ell);

        if ell == 2 {
            let mut cnt = 1u64;
            for x in 0..2u64 {
                let rhs = (x * x * x + a2 * x * x + a4 * x + a6) % 2;
                for y in 0..2u64 {
                    if (y * y + a1 * x * y + a3 * y) % 2 == rhs {
                        cnt += 1;
                    }
                }
            }
            return cnt;
        }

        // Complete square: (2y + a1 x + a3)^2 = 4(x^3 + a2 x^2 + a4 x + a6) + (a1 x + a3)^2
        let mut cnt = 1u64;
        for x in 0..ell {
            let x2 = mod_mul(x, x, ell);
            let x3 = mod_mul(x2, x, ell);
            let poly = mod_add(
                mod_add(x3, mod_mul(a2, x2, ell), ell),
                mod_add(mod_mul(a4, x, ell), a6, ell),
                ell,
            );
            let lin = mod_add(mod_mul(a1, x, ell), a3, ell);
            let rhs = mod_add(mod_mul(4 % ell, poly, ell), mod_mul(lin, lin, ell), ell);
            cnt += (1 + legendre(rhs, ell)) as u64;
        }
        cnt
    }
}

/// Exact affine point on 37a1: y^2 + y = x^3 - x mod p.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Pt37 {
    Inf,
    Aff(u64, u64),
}

pub fn add_37a1_fp(p1: Pt37, p2: Pt37, p: u64) -> Pt37 {
    match (p1, p2) {
        (Pt37::Inf, q) | (q, Pt37::Inf) => q,
        (Pt37::Aff(x1, y1), Pt37::Aff(x2, y2)) => {
            if x1 == x2 {
                // Negation on y^2 + y = x^3 - x is (x, -y - 1)
                if mod_add(mod_add(y1, y2, p), 1, p) == 0 {
                    return Pt37::Inf;
                }
                let num = mod_sub(mod_mul(3, mod_mul(x1, x1, p), p), 1, p);
                let den = mod_add(mod_mul(2, y1, p), 1, p);
                let inv = match mod_inv(den, p) {
                    Some(v) => v,
                    None => return Pt37::Inf,
                };
                let lam = mod_mul(num, inv, p);
                let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), x1, p), x2, p);
                let y3 = mod_sub(
                    0,
                    mod_add(mod_add(mod_mul(lam, mod_sub(x3, x1, p), p), y1, p), 1, p),
                    p,
                );
                Pt37::Aff(x3, y3)
            } else {
                let num = mod_sub(y2, y1, p);
                let den = mod_sub(x2, x1, p);
                let inv = match mod_inv(den, p) {
                    Some(v) => v,
                    None => return Pt37::Inf,
                };
                let lam = mod_mul(num, inv, p);
                let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), x1, p), x2, p);
                let y3 = mod_sub(
                    0,
                    mod_add(mod_add(mod_mul(lam, mod_sub(x3, x1, p), p), y1, p), 1, p),
                    p,
                );
                Pt37::Aff(x3, y3)
            }
        }
    }
}

pub fn mul_37a1_fp(mut k: u64, mut base: Pt37, p: u64) -> Pt37 {
    let mut acc = Pt37::Inf;
    while k > 0 {
        if k & 1 == 1 {
            acc = add_37a1_fp(acc, base, p);
        }
        base = add_37a1_fp(base, base, p);
        k >>= 1;
    }
    acc
}

// ---------------------------------------------------------------------------
// Exact Zero-Dep Arbitrary-Precision BigInt & BigRat (for 37a1(Q) k = 1..20)
// ---------------------------------------------------------------------------

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BigInt {
    neg: bool,
    limbs: Vec<u32>, // base 2^32, little-endian, no trailing zeros
}

impl BigInt {
    pub fn zero() -> Self {
        Self {
            neg: false,
            limbs: Vec::new(),
        }
    }

    pub fn from_i64(v: i64) -> Self {
        if v == 0 {
            return Self::zero();
        }
        let neg = v < 0;
        let mag = v.unsigned_abs();
        let lo = (mag & 0xffff_ffff) as u32;
        let hi = (mag >> 32) as u32;
        let limbs = if hi > 0 { vec![lo, hi] } else { vec![lo] };
        Self { neg, limbs }
    }

    pub fn from_i128(v: i128) -> Self {
        if v == 0 {
            return Self::zero();
        }
        let neg = v < 0;
        let mut mag = v.unsigned_abs();
        let mut limbs = Vec::new();
        while mag > 0 {
            limbs.push((mag & 0xffff_ffff) as u32);
            mag >>= 32;
        }
        Self { neg, limbs }
    }

    fn normalize(&mut self) {
        while self.limbs.last() == Some(&0) {
            self.limbs.pop();
        }
        if self.limbs.is_empty() {
            self.neg = false;
        }
    }

    pub fn is_zero(&self) -> bool {
        self.limbs.is_empty()
    }

    pub fn neg(&self) -> Self {
        if self.is_zero() {
            Self::zero()
        } else {
            Self {
                neg: !self.neg,
                limbs: self.limbs.clone(),
            }
        }
    }

    pub fn abs(&self) -> Self {
        Self {
            neg: false,
            limbs: self.limbs.clone(),
        }
    }

    pub fn cmp_abs(&self, other: &Self) -> std::cmp::Ordering {
        use std::cmp::Ordering;
        match self.limbs.len().cmp(&other.limbs.len()) {
            Ordering::Equal => {
                for i in (0..self.limbs.len()).rev() {
                    match self.limbs[i].cmp(&other.limbs[i]) {
                        Ordering::Equal => {}
                        ord => return ord,
                    }
                }
                Ordering::Equal
            }
            ord => ord,
        }
    }

    fn add_abs(a: &[u32], b: &[u32]) -> Vec<u32> {
        let n = a.len().max(b.len());
        let mut out = Vec::with_capacity(n + 1);
        let mut carry: u64 = 0;
        for i in 0..n {
            let av = *a.get(i).unwrap_or(&0) as u64;
            let bv = *b.get(i).unwrap_or(&0) as u64;
            let s = av + bv + carry;
            out.push((s & 0xffff_ffff) as u32);
            carry = s >> 32;
        }
        if carry > 0 {
            out.push(carry as u32);
        }
        out
    }

    // Assumes |a| >= |b|
    fn sub_abs(a: &[u32], b: &[u32]) -> Vec<u32> {
        let mut out = Vec::with_capacity(a.len());
        let mut borrow: i64 = 0;
        for (i, &av_u32) in a.iter().enumerate() {
            let av = av_u32 as i64;
            let bv = *b.get(i).unwrap_or(&0) as i64;
            let mut d = av - bv - borrow;
            if d < 0 {
                d += 1i64 << 32;
                borrow = 1;
            } else {
                borrow = 0;
            }
            out.push(d as u32);
        }
        while out.last() == Some(&0) {
            out.pop();
        }
        out
    }

    pub fn add(&self, other: &Self) -> Self {
        if self.neg == other.neg {
            let mut r = Self {
                neg: self.neg,
                limbs: Self::add_abs(&self.limbs, &other.limbs),
            };
            r.normalize();
            r
        } else {
            match self.cmp_abs(other) {
                std::cmp::Ordering::Greater | std::cmp::Ordering::Equal => {
                    let mut r = Self {
                        neg: self.neg,
                        limbs: Self::sub_abs(&self.limbs, &other.limbs),
                    };
                    r.normalize();
                    r
                }
                std::cmp::Ordering::Less => {
                    let mut r = Self {
                        neg: other.neg,
                        limbs: Self::sub_abs(&other.limbs, &self.limbs),
                    };
                    r.normalize();
                    r
                }
            }
        }
    }

    pub fn sub(&self, other: &Self) -> Self {
        self.add(&other.neg())
    }

    pub fn mul(&self, other: &Self) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u32; self.limbs.len() + other.limbs.len()];
        for i in 0..self.limbs.len() {
            let mut carry: u64 = 0;
            let a = self.limbs[i] as u64;
            for j in 0..other.limbs.len() {
                let prod = a * (other.limbs[j] as u64) + (out[i + j] as u64) + carry;
                out[i + j] = (prod & 0xffff_ffff) as u32;
                carry = prod >> 32;
            }
            out[i + other.limbs.len()] = carry as u32;
        }
        let mut r = Self {
            neg: self.neg ^ other.neg,
            limbs: out,
        };
        r.normalize();
        r
    }

    fn shl1_add_bit(&mut self, bit: u32) {
        let mut carry = bit as u64;
        for limb in &mut self.limbs {
            let v = ((*limb as u64) << 1) | carry;
            *limb = (v & 0xffff_ffff) as u32;
            carry = v >> 32;
        }
        if carry > 0 {
            self.limbs.push(carry as u32);
        }
    }

    pub fn bit_len(&self) -> usize {
        if let Some(&top) = self.limbs.last() {
            (self.limbs.len() - 1) * 32 + (32 - top.leading_zeros() as usize)
        } else {
            0
        }
    }

    fn get_bit(&self, idx: usize) -> u32 {
        let word = idx / 32;
        let bit = idx % 32;
        if word < self.limbs.len() {
            (self.limbs[word] >> bit) & 1
        } else {
            0
        }
    }

    fn set_bit(&mut self, idx: usize) {
        let word = idx / 32;
        let bit = idx % 32;
        if word >= self.limbs.len() {
            self.limbs.resize(word + 1, 0);
        }
        self.limbs[word] |= 1u32 << bit;
    }

    /// Unsigned quotient and remainder of |self| / |other| (other != 0).
    pub fn div_rem_abs(&self, other: &Self) -> (Self, Self) {
        assert!(!other.is_zero(), "BigInt division by zero");
        if self.cmp_abs(other) == std::cmp::Ordering::Less {
            return (Self::zero(), self.abs());
        }
        let nbits = self.bit_len();
        let mut q = Self::zero();
        let mut r = Self::zero();
        let d = other.abs();
        for i in (0..nbits).rev() {
            r.shl1_add_bit(self.get_bit(i));
            if r.cmp_abs(&d) != std::cmp::Ordering::Less {
                r = r.sub(&d);
                q.set_bit(i);
            }
        }
        q.normalize();
        r.normalize();
        (q, r)
    }

    pub fn gcd_abs(mut a: Self, mut b: Self) -> Self {
        a.neg = false;
        b.neg = false;
        while !b.is_zero() {
            let (_, r) = a.div_rem_abs(&b);
            a = b;
            b = r;
        }
        a
    }

    pub fn to_f64_abs(&self) -> f64 {
        let mut val = 0.0f64;
        for &limb in self.limbs.iter().rev() {
            val = val * 4_294_967_296.0 + (limb as f64);
        }
        val
    }

    pub fn to_dec_string(&self) -> String {
        if self.is_zero() {
            return "0".to_string();
        }
        let mut cur = self.abs();
        let ten_e9 = BigInt::from_i64(1_000_000_000);
        let mut chunks = Vec::new();
        while !cur.is_zero() {
            let (q, r) = cur.div_rem_abs(&ten_e9);
            let rem_u32 = *r.limbs.first().unwrap_or(&0);
            chunks.push(rem_u32);
            cur = q;
        }
        let mut s = String::new();
        if self.neg {
            s.push('-');
        }
        if let Some(&top) = chunks.last() {
            s.push_str(&top.to_string());
            for &c in chunks[..chunks.len() - 1].iter().rev() {
                s.push_str(&format!("{c:09}"));
            }
        }
        s
    }

    pub fn to_i128_opt(&self) -> Option<i128> {
        if self.bit_len() > 126 {
            return None;
        }
        let mut mag: u128 = 0;
        for &limb in self.limbs.iter().rev() {
            mag = (mag << 32) | (limb as u128);
        }
        let v = mag as i128;
        Some(if self.neg { -v } else { v })
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BigRat {
    pub num: BigInt,
    pub den: BigInt, // always > 0
}

impl BigRat {
    pub fn from_i64(n: i64, d: i64) -> Self {
        Self::new(BigInt::from_i64(n), BigInt::from_i64(d))
    }

    pub fn new(mut num: BigInt, mut den: BigInt) -> Self {
        assert!(!den.is_zero(), "BigRat zero denominator");
        if den.neg {
            num = num.neg();
            den = den.neg();
        }
        if num.is_zero() {
            return Self {
                num: BigInt::zero(),
                den: BigInt::from_i64(1),
            };
        }
        let g = BigInt::gcd_abs(num.clone(), den.clone());
        let (qn, _) = num.div_rem_abs(&g);
        let (qd, _) = den.div_rem_abs(&g);
        let mut out_num = qn;
        out_num.neg = num.neg;
        out_num.normalize();
        Self {
            num: out_num,
            den: qd,
        }
    }

    pub fn add(&self, other: &Self) -> Self {
        let n = self.num.mul(&other.den).add(&other.num.mul(&self.den));
        let d = self.den.mul(&other.den);
        Self::new(n, d)
    }

    pub fn sub(&self, other: &Self) -> Self {
        let n = self.num.mul(&other.den).sub(&other.num.mul(&self.den));
        let d = self.den.mul(&other.den);
        Self::new(n, d)
    }

    pub fn mul(&self, other: &Self) -> Self {
        Self::new(self.num.mul(&other.num), self.den.mul(&other.den))
    }

    pub fn div(&self, other: &Self) -> Self {
        assert!(!other.num.is_zero(), "BigRat div by zero");
        Self::new(self.num.mul(&other.den), self.den.mul(&other.num))
    }

    pub fn neg(&self) -> Self {
        Self {
            num: self.num.neg(),
            den: self.den.clone(),
        }
    }

    pub fn naive_height(&self) -> f64 {
        let m = self.num.to_f64_abs().max(self.den.to_f64_abs()).max(1.0);
        m.ln()
    }
}

/// Exact affine point on 37a1(Q): y^2 + y = x^3 - x.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Pt37Q {
    Inf,
    Aff(BigRat, BigRat),
}

pub fn add_37a1_q(p1: &Pt37Q, p2: &Pt37Q) -> Pt37Q {
    match (p1, p2) {
        (Pt37Q::Inf, q) | (q, Pt37Q::Inf) => q.clone(),
        (Pt37Q::Aff(x1, y1), Pt37Q::Aff(x2, y2)) => {
            let one = BigRat::from_i64(1, 1);
            let lam = if x1 == x2 {
                if y1.add(y2).add(&one).num.is_zero() {
                    return Pt37Q::Inf;
                }
                let three = BigRat::from_i64(3, 1);
                let two = BigRat::from_i64(2, 1);
                let num = three.mul(&x1.mul(x1)).sub(&one);
                let den = two.mul(y1).add(&one);
                num.div(&den)
            } else {
                y2.sub(y1).div(&x2.sub(x1))
            };
            let x3 = lam.mul(&lam).sub(x1).sub(x2);
            let y3 = lam.mul(&x3.sub(x1)).add(y1).add(&one).neg();
            Pt37Q::Aff(x3, y3)
        }
    }
}

/// Check if rational x = u/v lifts to a point on 37a1(Q): y^2 + y = x^3 - x,
/// returning the two rational y-coordinates if (2y+1)^2 = 4(u/v)^3 - 4(u/v) + 1 is a rational square.
pub fn lift_y_37a1_q(u: i64, v: i64) -> Option<[(i128, i128); 2]> {
    if v <= 0 {
        return None;
    }
    // 4 x^3 - 4 x + 1 = (4 u^3 - 4 u v^2 + v^3) / v^3
    // Multiply num & den by v: (4 u^3 v - 4 u v^3 + v^4) / v^4
    let u128 = u as i128;
    let v128 = v as i128;
    let v2 = v128.checked_mul(v128)?;
    let v3 = v2.checked_mul(v128)?;
    let v4 = v3.checked_mul(v128)?;
    let u3 = u128.checked_mul(u128)?.checked_mul(u128)?;
    let num = 4i128
        .checked_mul(u3)?
        .checked_mul(v128)?
        .checked_sub(4i128.checked_mul(u128)?.checked_mul(v3)?)?
        .checked_add(v4)?;
    if num < 0 {
        return None;
    }
    let s = isqrt_u128(num as u128);
    if s * s != num as u128 {
        return None;
    }
    let s_i = s as i128;
    // 2y + 1 = +- s / v^2  =>  y = (+- s - v^2) / (2 v^2)
    let den = 2 * v2;
    let y_plus = (s_i - v2, den);
    let y_minus = (-s_i - v2, den);
    Some([y_plus, y_minus])
}

/// Check if rational x = u/v lifts to a rational point on short Weierstrass y^2 = x^3 + a_lift*x + b_lift
/// AND reduces to (qx, qy) mod p.
pub fn check_rational_lift_short_weierstrass(
    u: i64,
    v: i64,
    a_lift: i64,
    b_lift: i64,
    qy: u64,
    p: u64,
) -> bool {
    if v <= 0 {
        return false;
    }
    // y^2 = (u^3 + a*u*v^2 + b*v^3) / v^3 = (u^3*v + a*u*v^3 + b*v^4) / v^4
    let u128 = u as i128;
    let v128 = v as i128;
    let a128 = a_lift as i128;
    let b128 = b_lift as i128;
    let Some(v2) = v128.checked_mul(v128) else {
        return false;
    };
    let Some(v3) = v2.checked_mul(v128) else {
        return false;
    };
    let Some(v4) = v3.checked_mul(v128) else {
        return false;
    };
    let Some(u3) = u128.checked_mul(u128).and_then(|t| t.checked_mul(u128)) else {
        return false;
    };
    let Some(t1) = u3.checked_mul(v128) else {
        return false;
    };
    let Some(t2) = a128.checked_mul(u128).and_then(|t| t.checked_mul(v3)) else {
        return false;
    };
    let Some(t3) = b128.checked_mul(v4) else {
        return false;
    };
    let Some(num) = t1.checked_add(t2).and_then(|t| t.checked_add(t3)) else {
        return false;
    };
    if num < 0 {
        return false;
    }
    let s = isqrt_u128(num as u128);
    if s * s != num as u128 {
        return false;
    }
    // y = +- s / v^2 mod p
    let Some(inv_v2) = mod_inv(mod_norm_i128(v2, p), p) else {
        return false;
    };
    let y_cand = mod_mul((s % (p as u128)) as u64, inv_v2, p);
    let y_neg = mod_sub(0, y_cand, p);
    y_cand == qy || y_neg == qy
}

// ---------------------------------------------------------------------------
// Short-Weierstrass E(F_p) & W=16 Negation Pollard Rho
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Pt {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct ShortCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
}

impl ShortCurve {
    pub fn on_curve(&self, pt: Pt) -> bool {
        match pt {
            Pt::Inf => true,
            Pt::Aff(x, y) => {
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let rhs = mod_add(mod_add(x3, mod_mul(self.a, x, self.p), self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn add(&self, p1: Pt, p2: Pt) -> Pt {
        match (p1, p2) {
            (Pt::Inf, q) | (q, Pt::Inf) => q,
            (Pt::Aff(x1, y1), Pt::Aff(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return Pt::Inf;
                    }
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, self.p), self.p), self.a, self.p);
                    let den = mod_mul(2, y1, self.p);
                    let Some(inv) = mod_inv(den, self.p) else {
                        return Pt::Inf;
                    };
                    let lam = mod_mul(num, inv, self.p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Pt::Aff(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_sub(x2, x1, self.p);
                    let Some(inv) = mod_inv(den, self.p) else {
                        return Pt::Inf;
                    };
                    let lam = mod_mul(num, inv, self.p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Pt::Aff(x3, y3)
                }
            }
        }
    }

    pub fn mul(&self, mut k: u64, mut base: Pt) -> Pt {
        let mut acc = Pt::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn j_invariant(&self) -> u64 {
        let a3 = mod_mul(mod_mul(self.a, self.a, self.p), self.a, self.p);
        let b2 = mod_mul(self.b, self.b, self.p);
        let num = mod_mul(1728 % self.p, mod_mul(4 % self.p, a3, self.p), self.p);
        let den = mod_add(
            mod_mul(4 % self.p, a3, self.p),
            mod_mul(27 % self.p, b2, self.p),
            self.p,
        );
        mod_mul(num, mod_inv(den, self.p).unwrap_or(0), self.p)
    }
}

#[derive(Clone, Copy, Debug)]
#[repr(C)]
pub struct WalkState {
    pub pt: Pt,
    pub a_coeff: u64,
    pub b_coeff: u64,
    pub prev_x: u64,
    pub prev_branch: u8,
}

#[derive(Clone, Copy, Debug)]
pub struct RhoResult {
    pub k_recovered: u64,
    pub verified: bool,
    pub group_ops: u64,
    pub walk_state_bytes: usize,
}

/// W=16 negation-map Pollard rho with r=32 adding branches, distinguished points,
/// and 2-cycle escape so it never stalls on negation fixed loops.
pub fn pollard_rho_w16_negation(
    curve: &ShortCurve,
    g: Pt,
    q: Pt,
    seed: u64,
) -> RhoResult {
    const W: usize = 16;
    const R: usize = 32;
    let n = curve.n;
    let mut rng = SplitMix64::new(seed);

    // Precompute r=32 adding steps: S_j = u_j*G + v_j*Q
    let mut step_pts = [Pt::Inf; R];
    let mut step_u = [0u64; R];
    let mut step_v = [0u64; R];
    for j in 0..R {
        let u = rng.rand_range_inclusive(1, n - 1);
        let v = rng.rand_range_inclusive(1, n - 1);
        step_u[j] = u;
        step_v[j] = v;
        step_pts[j] = curve.add(curve.mul(u, g), curve.mul(v, q));
    }

    // Pure distinguished-point density theta = 1 for unbiased toy-tier 12..18b O(sqrt(N)) scaling
    let dp_mask: u64 = 0;

    let mut walks = [WalkState {
        pt: Pt::Inf,
        a_coeff: 0,
        b_coeff: 0,
        prev_x: u64::MAX,
        prev_branch: 255,
    }; W];

    for w in &mut walks {
        let a = rng.rand_range_inclusive(1, n - 1);
        let b = rng.rand_range_inclusive(1, n - 1);
        w.pt = curve.add(curve.mul(a, g), curve.mul(b, q));
        w.a_coeff = a;
        w.b_coeff = b;
    }

    let mut table: HashMap<u64, (u64, u64)> = HashMap::new();
    let mut group_ops: u64 = 0;
    let walk_state_bytes = std::mem::size_of_val(&walks);

    // Hard cap to guarantee no hang (generous: 40 * sqrt(N))
    let max_iters = (40.0 * (n as f64).sqrt()) as u64 + 10_000;
    let mut total_steps: u64 = 0;

    while total_steps < max_iters {
        for w in &mut walks {
            let (x, y) = match w.pt {
                Pt::Inf => {
                    let a = rng.rand_range_inclusive(1, n - 1);
                    let b = rng.rand_range_inclusive(1, n - 1);
                    w.pt = curve.add(curve.mul(a, g), curve.mul(b, q));
                    w.a_coeff = a;
                    w.b_coeff = b;
                    w.prev_x = u64::MAX;
                    w.prev_branch = 255;
                    continue;
                }
                Pt::Aff(x, y) => (x, y),
            };

            // Canonical negation representative: choose y_can = min(y, p - y)
            let neg_y = mod_sub(0, y, curve.p);
            if neg_y < y {
                w.pt = Pt::Aff(x, neg_y);
                w.a_coeff = mod_sub(0, w.a_coeff, n);
                w.b_coeff = mod_sub(0, w.b_coeff, n);
            }

            // Check DP table keyed by canonical x
            if (x & dp_mask) == 0 {
                if let Some(&(a0, b0)) = table.get(&x) {
                    // Since x matches, either P == P0 or P == -P0.
                    // Check both signs: (a - a0)*G == (b0 - b)*Q  OR  (a + a0)*G == (-b0 - b)*Q
                    for &sign in &[1i32, -1i32] {
                        let (da, db) = if sign == 1 {
                            (mod_sub(w.a_coeff, a0, n), mod_sub(b0, w.b_coeff, n))
                        } else {
                            (
                                mod_add(w.a_coeff, a0, n),
                                mod_sub(0, mod_add(b0, w.b_coeff, n), n),
                            )
                        };
                        if db != 0 {
                            if let Some(inv_db) = mod_inv(db, n) {
                                let k_cand = mod_mul(da, inv_db, n);
                                if curve.mul(k_cand, g) == q {
                                    return RhoResult {
                                        k_recovered: k_cand,
                                        verified: true,
                                        group_ops,
                                        walk_state_bytes,
                                    };
                                }
                            }
                        }
                    }
                    // Self-collision or degenerate collision -> re-randomize this walk
                    let a = rng.rand_range_inclusive(1, n - 1);
                    let b = rng.rand_range_inclusive(1, n - 1);
                    w.pt = curve.add(curve.mul(a, g), curve.mul(b, q));
                    w.a_coeff = a;
                    w.b_coeff = b;
                    w.prev_x = u64::MAX;
                    w.prev_branch = 255;
                    continue;
                } else {
                    table.insert(x, (w.a_coeff, w.b_coeff));
                }
            }

            // Branch selection with 2-cycle negation escape
            let mut branch = ((x.wrapping_mul(0x9e37_79b9_7f4a_7c15)) >> 59) as usize;
            let next_pt = curve.add(w.pt, step_pts[branch]);
            group_ops += 1;
            total_steps += 1;
            let next_x = match next_pt {
                Pt::Inf => u64::MAX,
                Pt::Aff(nx, _) => nx,
            };
            if next_x == w.prev_x {
                // Escape 2-cycle deterministically using next branch
                branch = (branch + 1) % R;
                w.pt = curve.add(w.pt, step_pts[branch]);
                group_ops += 1;
                total_steps += 1;
            } else {
                w.pt = next_pt;
            }
            w.prev_x = x;
            w.prev_branch = branch as u8;
            w.a_coeff = mod_add(w.a_coeff, step_u[branch], n);
            w.b_coeff = mod_add(w.b_coeff, step_v[branch], n);
        }
    }

    RhoResult {
        k_recovered: 0,
        verified: false,
        group_ops,
        walk_state_bytes,
    }
}

// ---------------------------------------------------------------------------
// Statistics: OLS, R^2, ROC-AUC, Miller-Madow MI_bc
// ---------------------------------------------------------------------------

pub fn ols_slope_intercept_r2(xs: &[f64], ys: &[f64]) -> (f64, f64, f64) {
    let n = xs.len() as f64;
    if xs.len() < 2 {
        return (0.0, 0.0, 0.0);
    }
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut cov = 0.0;
    let mut vx = 0.0;
    let mut vy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        cov += dx * dy;
        vx += dx * dx;
        vy += dy * dy;
    }
    let slope = if vx > 0.0 { cov / vx } else { 0.0 };
    let intercept = my - slope * mx;
    let r2 = if vx > 0.0 && vy > 0.0 {
        (cov * cov) / (vx * vy)
    } else {
        0.0
    };
    (slope, intercept, r2)
}

pub fn roc_auc(scores: &[f64], labels: &[u8]) -> f64 {
    let mut pairs: Vec<(f64, u8)> = scores
        .iter()
        .copied()
        .zip(labels.iter().copied())
        .collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));

    let n_pos = labels.iter().filter(|&&l| l == 1).count() as f64;
    let n_neg = labels.iter().filter(|&&l| l == 0).count() as f64;
    if n_pos == 0.0 || n_neg == 0.0 {
        return 0.5;
    }

    // Average ranks for ties
    let mut rank_sum_pos = 0.0;
    let mut i = 0;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && (pairs[j].0 - pairs[i].0).abs() <= 1e-12 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        for &(_, lbl) in &pairs[i..j] {
            if lbl == 1 {
                rank_sum_pos += avg_rank;
            }
        }
        i = j;
    }
    (rank_sum_pos - n_pos * (n_pos + 1.0) / 2.0) / (n_pos * n_neg)
}

/// Miller-Madow bias-corrected mutual information (in bits) between quantile-binned score
/// and binary label.
pub fn miller_madow_mi_bits(scores: &[f64], labels: &[u8], n_bins: usize) -> f64 {
    let n = scores.len();
    if n == 0 || n_bins < 2 {
        return 0.0;
    }
    let mut sorted = scores.to_vec();
    sorted.sort_by(|a, b| a.total_cmp(b));
    let mut edges = Vec::with_capacity(n_bins - 1);
    for b in 1..n_bins {
        let idx = (b * n) / n_bins;
        edges.push(sorted[idx.min(n - 1)]);
    }

    let mut joint = vec![[0usize; 2]; n_bins];
    let mut bx = vec![0usize; n_bins];
    let mut by = [0usize; 2];
    for (&s, &l) in scores.iter().zip(labels.iter()) {
        let mut bin = 0usize;
        while bin < edges.len() && s > edges[bin] {
            bin += 1;
        }
        let y = (l & 1) as usize;
        joint[bin][y] += 1;
        bx[bin] += 1;
        by[y] += 1;
    }

    let nf = n as f64;
    let mut mi = 0.0;
    let mut nonzero_x = 0usize;
    let mut nonzero_xy = 0usize;
    for b in 0..n_bins {
        if bx[b] > 0 {
            nonzero_x += 1;
        }
        for y in 0..2 {
            let c = joint[b][y];
            if c > 0 {
                nonzero_xy += 1;
                let pxy = (c as f64) / nf;
                let px = (bx[b] as f64) / nf;
                let py = (by[y] as f64) / nf;
                mi += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    let nonzero_y = usize::from(by[0] > 0) + usize::from(by[1] > 0);
    // Miller-Madow bias correction for MI: -(m_xy - m_x - m_y + 1) / (2 * N * ln 2)
    let df = (nonzero_xy as i64) - (nonzero_x as i64) - (nonzero_y as i64) + 1;
    let bias = (df.max(0) as f64) / (2.0 * nf * std::f64::consts::LN_2);
    (mi - bias).max(0.0)
}
