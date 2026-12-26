#![forbid(unsafe_code)]

use std::cmp::Ordering;
use std::time::Instant;

// ============================================================================
// 1. Deterministic SplitMix64 PRNG & Statistics
// ============================================================================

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

    pub fn gen_range(&mut self, lo: u64, hi_excl: u64) -> u64 {
        debug_assert!(lo < hi_excl);
        let span = hi_excl - lo;
        lo + (self.next_u64() % span)
    }
}

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
    pub n: usize,
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len();
    assert!(n >= 3);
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
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut ss_res = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let e = y - (slope * x + intercept);
        ss_res += e * e;
    }
    let r2 = if syy > 0.0 { 1.0 - ss_res / syy } else { 1.0 };
    let se_slope = if n > 2 && sxx > 0.0 {
        (ss_res / ((n - 2) as f64) / sxx).sqrt()
    } else {
        0.0
    };
    // Approximate 95% t-quantile for df = n - 2
    let t95 = match n - 2 {
        1 => 12.706,
        2 => 4.303,
        3 => 3.182,
        4 => 2.776,
        5 => 2.571,
        6..=10 => 2.262,
        11..=15 => 2.145,
        16..=25 => 2.080,
        26..=50 => 2.021,
        _ => 1.998,
    };
    OlsFit {
        slope,
        intercept,
        r2,
        ci95_lo: slope - t95 * se_slope,
        ci95_hi: slope + t95 * se_slope,
        n,
    }
}

// ============================================================================
// 2. Exact Arbitrary-Precision Signed BigInt (Base 2^32, Zero Dependencies)
// ============================================================================

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct BigInt {
    neg: bool,
    limbs: Vec<u32>, // little-endian base 2^32, no trailing zeros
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
        let lo = mag as u32;
        let hi = (mag >> 32) as u32;
        let mut limbs = vec![lo];
        if hi != 0 {
            limbs.push(hi);
        }
        Self { neg, limbs }
    }

    pub fn is_zero(&self) -> bool {
        self.limbs.is_empty()
    }

    pub fn abs(&self) -> Self {
        Self {
            neg: false,
            limbs: self.limbs.clone(),
        }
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

    fn normalize(&mut self) {
        while self.limbs.last() == Some(&0) {
            self.limbs.pop();
        }
        if self.limbs.is_empty() {
            self.neg = false;
        }
    }

    fn cmp_abs(a: &[u32], b: &[u32]) -> Ordering {
        if a.len() != b.len() {
            return a.len().cmp(&b.len());
        }
        for i in (0..a.len()).rev() {
            if a[i] != b[i] {
                return a[i].cmp(&b[i]);
            }
        }
        Ordering::Equal
    }

    fn add_abs(a: &[u32], b: &[u32]) -> Vec<u32> {
        let n = a.len().max(b.len());
        let mut out = Vec::with_capacity(n + 1);
        let mut carry = 0u64;
        for i in 0..n {
            let av = *a.get(i).unwrap_or(&0) as u64;
            let bv = *b.get(i).unwrap_or(&0) as u64;
            let s = av + bv + carry;
            out.push(s as u32);
            carry = s >> 32;
        }
        if carry != 0 {
            out.push(carry as u32);
        }
        out
    }

    // Assumes a >= b
    fn sub_abs(a: &[u32], b: &[u32]) -> Vec<u32> {
        let mut out = Vec::with_capacity(a.len());
        let mut borrow = 0i64;
        for (i, &av_u) in a.iter().enumerate() {
            let av = av_u as i64;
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

    pub fn add(&self, rhs: &Self) -> Self {
        if self.neg == rhs.neg {
            let mut res = Self {
                neg: self.neg,
                limbs: Self::add_abs(&self.limbs, &rhs.limbs),
            };
            res.normalize();
            res
        } else {
            match Self::cmp_abs(&self.limbs, &rhs.limbs) {
                Ordering::Equal => Self::zero(),
                Ordering::Greater => {
                    let mut res = Self {
                        neg: self.neg,
                        limbs: Self::sub_abs(&self.limbs, &rhs.limbs),
                    };
                    res.normalize();
                    res
                }
                Ordering::Less => {
                    let mut res = Self {
                        neg: rhs.neg,
                        limbs: Self::sub_abs(&rhs.limbs, &self.limbs),
                    };
                    res.normalize();
                    res
                }
            }
        }
    }

    pub fn sub(&self, rhs: &Self) -> Self {
        self.add(&rhs.neg())
    }

    pub fn mul(&self, rhs: &Self) -> Self {
        if self.is_zero() || rhs.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u32; self.limbs.len() + rhs.limbs.len()];
        for (i, &ai) in self.limbs.iter().enumerate() {
            let mut carry = 0u64;
            for (j, &bj) in rhs.limbs.iter().enumerate() {
                let prod = (ai as u64) * (bj as u64) + (out[i + j] as u64) + carry;
                out[i + j] = prod as u32;
                carry = prod >> 32;
            }
            let mut idx = i + rhs.limbs.len();
            while carry != 0 {
                let s = (out[idx] as u64) + carry;
                out[idx] = s as u32;
                carry = s >> 32;
                idx += 1;
            }
        }
        let mut res = Self {
            neg: self.neg ^ rhs.neg,
            limbs: out,
        };
        res.normalize();
        res
    }

    pub fn bit_len(&self) -> usize {
        if let Some(&top) = self.limbs.last() {
            (self.limbs.len() - 1) * 32 + (32 - top.leading_zeros() as usize)
        } else {
            0
        }
    }

    fn get_bit(&self, idx: usize) -> bool {
        let limb_idx = idx / 32;
        let bit_idx = idx % 32;
        if limb_idx >= self.limbs.len() {
            false
        } else {
            ((self.limbs[limb_idx] >> bit_idx) & 1) != 0
        }
    }

    fn set_bit(&mut self, idx: usize) {
        let limb_idx = idx / 32;
        let bit_idx = idx % 32;
        if limb_idx >= self.limbs.len() {
            self.limbs.resize(limb_idx + 1, 0);
        }
        self.limbs[limb_idx] |= 1u32 << bit_idx;
    }

    fn shl1_add_bit(&mut self, bit: bool) {
        let mut carry = u32::from(bit);
        for l in &mut self.limbs {
            let next_carry = *l >> 31;
            *l = (*l << 1) | carry;
            carry = next_carry;
        }
        if carry != 0 {
            self.limbs.push(carry);
        }
    }

    /// Exact unsigned division of magnitudes: returns (|self| / |rhs|, |self| % |rhs|)
    pub fn div_rem_abs(&self, rhs: &Self) -> (Self, Self) {
        assert!(!rhs.is_zero(), "BigInt division by zero");
        if Self::cmp_abs(&self.limbs, &rhs.limbs) == Ordering::Less {
            return (Self::zero(), self.abs());
        }
        let nbits = self.bit_len();
        let mut q = Self::zero();
        let mut r = Self::zero();
        for i in (0..nbits).rev() {
            r.shl1_add_bit(self.get_bit(i));
            if Self::cmp_abs(&r.limbs, &rhs.limbs) != Ordering::Less {
                r.limbs = Self::sub_abs(&r.limbs, &rhs.limbs);
                q.set_bit(i);
            }
        }
        q.normalize();
        r.normalize();
        (q, r)
    }

    pub fn is_divisible_by(&self, d: &Self) -> bool {
        assert!(!d.is_zero());
        let (_, r) = self.div_rem_abs(d);
        r.is_zero()
    }

    pub fn exact_div(&self, d: &Self) -> Self {
        let (mut q, r) = self.div_rem_abs(d);
        assert!(r.is_zero(), "exact_div remainder nonzero");
        if !q.is_zero() {
            q.neg = self.neg ^ d.neg;
        }
        q
    }

    pub fn ln_abs(&self) -> f64 {
        assert!(!self.is_zero(), "ln(0)");
        let bl = self.bit_len();
        if bl <= 64 {
            let mut v = 0u64;
            for (i, &l) in self.limbs.iter().enumerate() {
                v |= (l as u64) << (32 * i);
            }
            (v as f64).ln()
        } else {
            // Extract top 64 bits
            let shift = bl - 64;
            let mut top = 0u64;
            for b in 0..64 {
                if self.get_bit(shift + b) {
                    top |= 1u64 << b;
                }
            }
            (top as f64).ln() + (shift as f64) * std::f64::consts::LN_2
        }
    }

    pub fn decimal_digits(&self) -> usize {
        if self.is_zero() {
            return 1;
        }
        (self.ln_abs() / std::f64::consts::LN_10).floor() as usize + 1
    }
}

// ============================================================================
// 3. Exact Prime-Field Arithmetic, Primality & Elliptic Curve Operations
// ============================================================================

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p {
        s - p
    } else {
        s
    }
}

#[inline]
pub fn mod_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + p - b
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

#[inline]
pub fn mod_neg(a: u64, p: u64) -> u64 {
    if a == 0 {
        0
    } else {
        p - a
    }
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
    let a = a % p;
    if a == 0 {
        return None;
    }
    let mut t = 0i128;
    let mut newt = 1i128;
    let mut r = p as i128;
    let mut newr = a as i128;
    while newr != 0 {
        let q = r / newr;
        let tmp_t = t - q * newt;
        t = newt;
        newt = tmp_t;
        let tmp_r = r - q * newr;
        r = newr;
        newr = tmp_r;
    }
    if r != 1 {
        return None;
    }
    if t < 0 {
        t += p as i128;
    }
    Some(t as u64)
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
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
        d >>= 1;
        s += 1;
    }
    for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if a % n == 0 {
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

/// Exact Jacobi symbol (a / n) for odd n > 0
pub fn jacobi(mut a: u64, mut n: u64) -> i32 {
    debug_assert!(n > 0 && n % 2 == 1);
    a %= n;
    let mut result = 1i32;
    while a != 0 {
        while a.is_multiple_of(2) {
            a >>= 1;
            let r = n & 7;
            if r == 3 || r == 5 {
                result = -result;
            }
        }
        std::mem::swap(&mut a, &mut n);
        if (a & 3) == 3 && (n & 3) == 3 {
            result = -result;
        }
        a %= n;
    }
    if n == 1 {
        result
    } else {
        0
    }
}

/// Tonelli-Shanks square root mod odd prime p
pub fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if jacobi(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while jacobi(z, p) != -1 {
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
        }
        let b = mod_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mod_mul(b, b, p);
        t = mod_mul(t, c, p);
        r = mod_mul(r, b, p);
    }
    Some(r)
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum EcPoint {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct CurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub g: EcPoint,
}

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub fmuls: u64,
    pub invs: u64,
    pub ec_steps: u64,
}

impl OpCounter {
    pub fn ops30(&self) -> u64 {
        self.fmuls + 30 * self.invs
    }
}

impl CurveFp {
    pub fn is_on_curve(&self, pt: EcPoint) -> bool {
        match pt {
            EcPoint::Inf => true,
            EcPoint::Aff(x, y) => {
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let rhs = mod_add(mod_add(x3, mod_mul(self.a, x, self.p), self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: EcPoint) -> EcPoint {
        match pt {
            EcPoint::Inf => EcPoint::Inf,
            EcPoint::Aff(x, y) => EcPoint::Aff(x, mod_neg(y, self.p)),
        }
    }

    pub fn add_counted(&self, p1: EcPoint, p2: EcPoint, ctr: &mut OpCounter) -> EcPoint {
        ctr.ec_steps += 1;
        match (p1, p2) {
            (EcPoint::Inf, q) => q,
            (p, EcPoint::Inf) => p,
            (EcPoint::Aff(x1, y1), EcPoint::Aff(x2, y2)) => {
                let p = self.p;
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return EcPoint::Inf;
                    }
                    // Doubling: 3*x1^2 + a / (2*y1) -> 3 muls + 1 inv + 2 muls = 5 muls, 1 inv
                    let x1_2 = mod_mul(x1, x1, p);
                    let num = mod_add(mod_add(mod_add(x1_2, x1_2, p), x1_2, p), self.a, p);
                    let den = mod_add(y1, y1, p);
                    let inv = mod_inv(den, p).expect("non-zero 2y");
                    let lam = mod_mul(num, inv, p);
                    let lam2 = mod_mul(lam, lam, p);
                    let x3 = mod_sub(mod_sub(lam2, x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    ctr.fmuls += 4;
                    ctr.invs += 1;
                    EcPoint::Aff(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    let inv = mod_inv(den, p).expect("non-zero dx");
                    let lam = mod_mul(num, inv, p);
                    let lam2 = mod_mul(lam, lam, p);
                    let x3 = mod_sub(mod_sub(lam2, x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    ctr.fmuls += 3;
                    ctr.invs += 1;
                    EcPoint::Aff(x3, y3)
                }
            }
        }
    }

    pub fn add(&self, p1: EcPoint, p2: EcPoint) -> EcPoint {
        let mut c = OpCounter::default();
        self.add_counted(p1, p2, &mut c)
    }

    pub fn mul(&self, mut k: u64, mut base: EcPoint) -> EcPoint {
        let mut acc = EcPoint::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn psi1234(&self, pt: EcPoint) -> [u64; 5] {
        let (x, y) = match pt {
            EcPoint::Aff(x, y) => (x, y),
            EcPoint::Inf => panic!("psi1234 on Inf"),
        };
        let p = self.p;
        let a = self.a;
        let b = self.b;
        let w1 = 1u64;
        let w2 = mod_add(y, y, p);
        let x2 = mod_mul(x, x, p);
        let x3 = mod_mul(x2, x, p);
        let x4 = mod_mul(x2, x2, p);
        let x6 = mod_mul(x4, x2, p);
        let a2 = mod_mul(a, a, p);
        let a3 = mod_mul(a2, a, p);
        let b2 = mod_mul(b, b, p);
        let ab = mod_mul(a, b, p);
        // psi_3 = 3 x^4 + 6 a x^2 + 12 b x - a^2
        let t1 = mod_mul(3, x4, p);
        let t2 = mod_mul(6, mod_mul(a, x2, p), p);
        let t3 = mod_mul(12, mod_mul(b, x, p), p);
        let w3 = mod_sub(mod_add(mod_add(t1, t2, p), t3, p), a2, p);
        // psi_4 = 4 y (x^6 + 5 a x^4 + 20 b x^3 - 5 a^2 x^2 - 4 a b x - 8 b^2 - a^3)
        let mut s = x6;
        s = mod_add(s, mod_mul(5, mod_mul(a, x4, p), p), p);
        s = mod_add(s, mod_mul(20, mod_mul(b, x3, p), p), p);
        s = mod_sub(s, mod_mul(5, mod_mul(a2, x2, p), p), p);
        s = mod_sub(s, mod_mul(4, mod_mul(ab, x, p), p), p);
        s = mod_sub(s, mod_mul(8, b2, p), p);
        s = mod_sub(s, a3, p);
        let w4 = mod_mul(mod_mul(4, y, p), s, p);
        [0, w1, w2, w3, w4]
    }
}

pub fn count_points_exact(p: u64, a: u64, b: u64) -> u64 {
    let mut sum: i64 = (p as i64) + 1;
    for x in 0..p {
        let x2 = mod_mul(x, x, p);
        let x3 = mod_mul(x2, x, p);
        let rhs = mod_add(mod_add(x3, mod_mul(a, x, p), p), b, p);
        if rhs != 0 {
            sum += jacobi(rhs, p) as i64;
        }
    }
    sum as u64
}

pub fn generate_prime_order_curve(bits: u32, rng: &mut SplitMix64, used_p: &[u64]) -> CurveFp {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let mut p = rng.gen_range(lo, hi) | 1;
        while p < hi && (!is_prime_u64(p) || p < 37 || used_p.contains(&p)) {
            p += 2;
        }
        if p >= hi {
            continue;
        }
        for _ in 0..64 {
            let a = rng.gen_range(1, p);
            let b = rng.gen_range(1, p);
            let disc = mod_add(
                mod_mul(4, mod_mul(a, mod_mul(a, a, p), p), p),
                mod_mul(27, mod_mul(b, b, p), p),
                p,
            );
            if disc == 0 {
                continue;
            }
            let n = count_points_exact(p, a, b);
            if n == p || n < 37 || !is_prime_u64(n) {
                continue;
            }
            // Pick a generator G with nonzero W_2, W_3, W_4, W_5
            for _ in 0..32 {
                let x = rng.gen_range(1, p);
                let x2 = mod_mul(x, x, p);
                let rhs = mod_add(mod_add(mod_mul(x2, x, p), mod_mul(a, x, p), p), b, p);
                if let Some(y) = mod_sqrt(rhs, p) {
                    if y == 0 {
                        continue;
                    }
                    let g = EcPoint::Aff(x, y);
                    let curve = CurveFp {
                        p,
                        a,
                        b,
                        order: n,
                        g,
                    };
                    if curve.mul(n, g) != EcPoint::Inf {
                        continue;
                    }
                    let psi = curve.psi1234(g);
                    if psi[2] == 0 || psi[3] == 0 || psi[4] == 0 {
                        continue;
                    }
                    // Also check W_5 != 0
                    let w5 = mod_sub(
                        mod_mul(psi[4], mod_pow(psi[2], 3, p), p),
                        mod_pow(psi[3], 3, p),
                        p,
                    );
                    if w5 == 0 {
                        continue;
                    }
                    return curve;
                }
            }
        }
    }
}

// ============================================================================
// 4. 1D EDS: Shipsey-Stange O(log n) Ladder, Ward/Somos-4 & Berlekamp-Massey
// ============================================================================

/// Exact O(log n) Shipsey-Stange 8-tuple binary EDS ladder.
/// Never divides by dynamic W_j; only divides by the fixed nonzero constant W_2.
pub fn eds_ladder_1d(p: u64, psi: &[u64; 5], n: u64) -> u64 {
    if n == 0 {
        return 0;
    }
    if n <= 4 {
        return psi[n as usize] % p;
    }
    let w1 = psi[1];
    let w2 = psi[2];
    let w3 = psi[3];
    let w4 = psi[4];
    let inv_w2 = mod_inv(w2, p).expect("W_2 != 0");
    let w5 = mod_sub(
        mod_mul(w4, mod_pow(w2, 3, p), p),
        mod_mul(w1, mod_pow(w3, 3, p), p),
        p,
    );
    // V_k = [W_{k-3}, W_{k-2}, W_{k-1}, W_k, W_{k+1}, W_{k+2}, W_{k+3}, W_{k+4}]
    // Start at k = 1: [W_{-2}, W_{-1}, W_0, W_1, W_2, W_3, W_4, W_5]
    let mut v = [
        mod_neg(w2, p),
        mod_neg(w1, p),
        0,
        w1,
        w2,
        w3,
        w4,
        w5,
    ];
    let top_bit = 63 - n.leading_zeros();
    for shift in (0..top_bit).rev() {
        let bit = (n >> shift) & 1;
        // Indices in v for m = k + d (d in -3..=4) is v[d + 3].
        // Odd formula: W_{2m - 1} = W_{m+1} W_{m-1}^3 - W_{m-2} W_m^3
        // Even formula: W_{2m} = W_m (W_{m+2} W_{m-1}^2 - W_{m-2} W_{m+1}^2) * inv_w2
        let odd_at = |d: isize| -> u64 {
            let i = (d + 3) as usize;
            let wm_m2 = v[i - 2];
            let wm_m1 = v[i - 1];
            let wm = v[i];
            let wm_p1 = v[i + 1];
            let wm_m1_3 = mod_mul(mod_mul(wm_m1, wm_m1, p), wm_m1, p);
            let wm_3 = mod_mul(mod_mul(wm, wm, p), wm, p);
            mod_sub(mod_mul(wm_p1, wm_m1_3, p), mod_mul(wm_m2, wm_3, p), p)
        };
        let even_at = |d: isize| -> u64 {
            let i = (d + 3) as usize;
            let wm_m2 = v[i - 2];
            let wm_m1 = v[i - 1];
            let wm = v[i];
            let wm_p1 = v[i + 1];
            let wm_p2 = v[i + 2];
            let wm_m1_2 = mod_mul(wm_m1, wm_m1, p);
            let wm_p1_2 = mod_mul(wm_p1, wm_p1, p);
            let diff = mod_sub(mod_mul(wm_p2, wm_m1_2, p), mod_mul(wm_m2, wm_p1_2, p), p);
            mod_mul(mod_mul(wm, diff, p), inv_w2, p)
        };
        if bit == 0 {
            // V_{2k} = [W_{2k-3}, W_{2k-2}, W_{2k-1}, W_{2k}, W_{2k+1}, W_{2k+2}, W_{2k+3}, W_{2k+4}]
            v = [
                odd_at(-1),
                even_at(-1),
                odd_at(0),
                even_at(0),
                odd_at(1),
                even_at(1),
                odd_at(2),
                even_at(2),
            ];
        } else {
            // V_{2k+1} = [W_{2k-2}, W_{2k-1}, W_{2k}, W_{2k+1}, W_{2k+2}, W_{2k+3}, W_{2k+4}, W_{2k+5}]
            v = [
                even_at(-1),
                odd_at(0),
                even_at(0),
                odd_at(1),
                even_at(1),
                odd_at(2),
                even_at(2),
                odd_at(3),
            ];
        }
    }
    v[3]
}

/// Build 1D EDS W_0..=len via exact doubling/odd-even Ward recurrence
pub fn build_eds_1d_ward(p: u64, psi: &[u64; 5], len: usize) -> Vec<u64> {
    let mut w = vec![0u64; len + 1];
    for i in 1..=4.min(len) {
        w[i] = psi[i] % p;
    }
    let inv_w2 = mod_inv(w[2], p).expect("W_2 != 0");
    for n in 5..=len {
        let m = n / 2;
        if n % 2 == 1 {
            let wm3 = mod_mul(mod_mul(w[m], w[m], p), w[m], p);
            let wmp1_3 = mod_mul(mod_mul(w[m + 1], w[m + 1], p), w[m + 1], p);
            w[n] = mod_sub(mod_mul(w[m + 2], wm3, p), mod_mul(w[m - 1], wmp1_3, p), p);
        } else {
            let wmm1_2 = mod_mul(w[m - 1], w[m - 1], p);
            let wmp1_2 = mod_mul(w[m + 1], w[m + 1], p);
            let diff = mod_sub(mod_mul(w[m + 2], wmm1_2, p), mod_mul(w[m - 2], wmp1_2, p), p);
            w[n] = mod_mul(mod_mul(w[m], diff, p), inv_w2, p);
        }
    }
    w
}

/// Build 1D EDS W_0..=len via sequential Somos-4 with (2,3)-shift zero fallback
pub fn build_eds_1d_somos4(p: u64, psi: &[u64; 5], len: usize) -> Vec<u64> {
    let mut w = vec![0u64; len + 1];
    for i in 1..=4.min(len) {
        w[i] = psi[i] % p;
    }
    if len <= 4 {
        return w;
    }
    let w2_2 = mod_mul(w[2], w[2], p);
    let w3_2 = mod_mul(w[3], w[3], p);
    let w5 = mod_sub(
        mod_mul(w[4], mod_mul(w2_2, w[2], p), p),
        mod_mul(w3_2, w[3], p),
        p,
    );
    w[5] = w5;
    let inv_w2_2 = mod_inv(w2_2, p).expect("W_2 != 0");
    for n in 6..=len {
        if w[n - 4] != 0 {
            let num = mod_sub(
                mod_mul(w2_2, mod_mul(w[n - 1], w[n - 3], p), p),
                mod_mul(w[3], mod_mul(w[n - 2], w[n - 2], p), p),
                p,
            );
            w[n] = mod_mul(num, mod_inv(w[n - 4], p).expect("nonzero"), p);
        } else {
            // (2,3)-shift centered at n-3: W(n) W(n-6) W_2^2 = W(n-1) W(n-5) W_3^2 - W_5 W(n-3)^2
            let num = mod_sub(
                mod_mul(w3_2, mod_mul(w[n - 1], w[n - 5], p), p),
                mod_mul(w5, mod_mul(w[n - 3], w[n - 3], p), p),
                p,
            );
            let den = mod_mul(w[n - 6], w2_2, p);
            w[n] = mod_mul(num, mod_inv(den, p).expect("zero-fallback nonzero"), p);
            let _ = inv_w2_2;
        }
    }
    w
}

/// Exact Berlekamp-Massey linear complexity over F_p
pub fn berlekamp_massey_fp(seq: &[u64], p: u64) -> usize {
    let mut c = vec![1u64];
    let mut b_poly = vec![1u64];
    let mut l = 0usize;
    let mut m = 1usize;
    let mut b = 1u64;
    for n in 0..seq.len() {
        let mut d = seq[n] % p;
        for i in 1..=l {
            d = mod_add(d, mod_mul(c[i], seq[n - i], p), p);
        }
        if d == 0 {
            m += 1;
        } else {
            let coef = mod_mul(d, mod_inv(b, p).expect("b != 0"), p);
            let t = if 2 * l <= n { Some(c.clone()) } else { None };
            if c.len() < b_poly.len() + m {
                c.resize(b_poly.len() + m, 0);
            }
            for (i, &bi) in b_poly.iter().enumerate() {
                c[i + m] = mod_sub(c[i + m], mod_mul(coef, bi, p), p);
            }
            if let Some(prev_c) = t {
                l = n + 1 - l;
                b_poly = prev_c;
                b = d;
                m = 1;
            } else {
                m += 1;
            }
        }
    }
    l
}

/// Exact F_p Gaussian elimination rank of an r x c matrix
pub fn fp_matrix_rank(mut mat: Vec<Vec<u64>>, p: u64) -> usize {
    let rows = mat.len();
    if rows == 0 {
        return 0;
    }
    let cols = mat[0].len();
    let mut rank = 0usize;
    for col in 0..cols {
        if rank == rows {
            break;
        }
        let mut pivot = None;
        for (r, row) in mat.iter().enumerate().skip(rank) {
            if row[col] != 0 {
                pivot = Some(r);
                break;
            }
        }
        let Some(piv) = pivot else {
            continue;
        };
        mat.swap(rank, piv);
        let inv_p = mod_inv(mat[rank][col], p).expect("pivot != 0");
        for entry in mat[rank].iter_mut().skip(col) {
            *entry = mod_mul(*entry, inv_p, p);
        }
        let piv_row = mat[rank].clone();
        for (r, row) in mat.iter_mut().enumerate() {
            if r != rank && row[col] != 0 {
                let factor = row[col];
                for c in col..cols {
                    row[c] = mod_sub(row[c], mod_mul(factor, piv_row[c], p), p);
                }
            }
        }
        rank += 1;
    }
    rank
}

// ============================================================================
// 5. Exact 2D Stange Elliptic Net W(a, b) mod p (Zero-Proof Propagation)
// ============================================================================

#[derive(Clone, Debug)]
pub struct StangeNet2D {
    pub p: u64,
    pub wp: Vec<u64>,
    pub wq: Vec<u64>,
    pub w_1m1: u64, // W(1, -1) = x_2 - x_1
    pub a_max: usize,
    pub b_max: usize,
    /// Stored with offset +1 in a (so a_idx = a + 1 for a in -1..=a_max)
    /// and offset +1 in b (so b_idx = b + 1 for b in -1..=b_max)
    pub grid: Vec<u64>,
    pub stride_a: usize,
    pub base_values_8: [u64; 8],
    pub fmuls: u64,
    pub invs: u64,
}

impl StangeNet2D {
    #[inline]
    pub fn get(&self, a: isize, b: isize) -> u64 {
        let ai = (a + 1) as usize;
        let bi = (b + 1) as usize;
        self.grid[bi * self.stride_a + ai]
    }

    #[inline]
    fn set(&mut self, a: isize, b: isize, val: u64) {
        let ai = (a + 1) as usize;
        let bi = (b + 1) as usize;
        self.grid[bi * self.stride_a + ai] = val;
    }

    /// Build exact 2D Stange Elliptic Net W(a, b) mod p for a in -1..=a_max, b in -1..=b_max.
    /// Initializes from the 8 canonical Stange base values W(1,0), W(2,0), W(3,0), W(4,0),
    /// W(0,1), W(1,1), W(2,1), W(-1,1) directly from P, Q, P+Q, P-Q.
    pub fn build(curve: &CurveFp, pt_p: EcPoint, pt_q: EcPoint, a_max: usize, b_max: usize) -> Option<Self> {
        let p = curve.p;
        let (x1, _y1) = match pt_p {
            EcPoint::Aff(x, y) => (x, y),
            EcPoint::Inf => return None,
        };
        let (x2, _y2) = match pt_q {
            EcPoint::Aff(x, y) => (x, y),
            EcPoint::Inf => return None,
        };
        if x1 == x2 {
            return None;
        }
        let pq = curve.add(pt_p, pt_q);
        let pmq = curve.add(pt_p, curve.neg(pt_q));
        let (x_pq, _) = match pq {
            EcPoint::Aff(x, y) => (x, y),
            EcPoint::Inf => return None,
        };
        let (x_pmq, _) = match pmq {
            EcPoint::Aff(x, y) => (x, y),
            EcPoint::Inf => return None,
        };

        let psi_p = curve.psi1234(pt_p);
        let psi_q = curve.psi1234(pt_q);
        if psi_p[2] == 0 || psi_q[2] == 0 {
            return None;
        }
        let w_m1_1 = mod_sub(x1, x2, p);
        let w_1_m1 = mod_sub(x2, x1, p);
        let w_2_1 = mod_sub(x1, x_pq, p);
        let w_1_2 = mod_sub(x2, x_pq, p);
        let w_2_m1 = mod_mul(mod_sub(x_pmq, x1, p), mod_mul(w_1_m1, w_1_m1, p), p);
        // Verify exact Stange base identity: W(1,2) == W(2,1) + W(1,-1)
        assert_eq!(w_1_2, mod_add(w_2_1, w_1_m1, p));
        if w_2_1 == 0 || w_1_2 == 0 || w_m1_1 == 0 || w_2_m1 == 0 {
            return None;
        }

        let base_values_8 = [
            psi_p[1], psi_p[2], psi_p[3], psi_p[4], psi_q[1], 1u64, w_2_1, w_m1_1,
        ];

        let wp = build_eds_1d_ward(p, &psi_p, a_max.max(6));
        let wq = build_eds_1d_ward(p, &psi_q, b_max.max(6));
        let stride_a = a_max + 2;
        let stride_b = b_max + 2;
        let mut net = Self {
            p,
            wp,
            wq,
            w_1m1: w_1_m1,
            a_max,
            b_max,
            grid: vec![0u64; stride_a * stride_b],
            stride_a,
            base_values_8,
            fmuls: 0,
            invs: 0,
        };

        // 1. Axes: row b = 0 and col a = 0
        for a in 0..=a_max {
            net.set(a as isize, 0, net.wp[a]);
        }
        net.set(-1, 0, mod_neg(net.wp[1], p));
        for b in 0..=b_max {
            net.set(0, b as isize, net.wq[b]);
        }
        net.set(0, -1, mod_neg(net.wq[1], p));

        // 2. Seed cells around origin
        net.set(-1, -1, mod_neg(1, p));
        net.set(1, 1, 1);
        net.set(-1, 1, w_m1_1);
        net.set(1, -1, w_1_m1);
        if a_max >= 2 {
            net.set(2, 1, w_2_1);
            net.set(2, -1, w_2_m1);
        }
        if b_max >= 2 {
            net.set(1, 2, w_1_2);
            // W(-1, 2) * W(-1, 0) = W(0, 1)*W(-2, 1) + W(1, -1)*W(-1, 1)^2
            let w_m2_1 = mod_neg(w_2_m1, p);
            let rhs = mod_add(
                mod_mul(1, w_m2_1, p),
                mod_mul(w_1_m1, mod_mul(w_m1_1, w_m1_1, p), p),
                p,
            );
            let w_m1_2 = mod_neg(rhs, p); // W(-1, 0) = -1
            net.set(-1, 2, w_m1_2);
        }

        let wp2_2 = mod_mul(net.wp[2], net.wp[2], p);
        let wp3 = net.wp[3];
        let wp3_2 = mod_mul(wp3, wp3, p);
        let wp5 = net.wp[5];
        let wq2_2 = mod_mul(net.wq[2], net.wq[2], p);
        let wq3 = net.wq[3];
        let wq3_2 = mod_mul(wq3, wq3, p);
        let wq5 = net.wq[5];
        let w_m2_1 = mod_neg(w_2_m1, p);
        let w_1_m2 = mod_neg(if b_max >= 2 { net.get(-1, 2) } else { 0 }, p);
        let w_m1_m2 = mod_neg(w_1_2, p);

        // 3. Fill row b = -1 for a = 3..=a_max (only needed up to a = 4, but cheap to fill all)
        // At a = 3: need W(-1, -1) = -1 != 0.
        let mut w_m2_m1 = mod_neg(w_2_1, p);
        let _ = &mut w_m2_m1;
        for a in 3..=a_max.min(4) {
            let ai = a as isize;
            let num = mod_sub(
                mod_mul(wp2_2, mod_mul(net.get(ai - 1, -1), net.get(ai - 3, -1), p), p),
                mod_mul(wp3, mod_mul(net.get(ai - 2, -1), net.get(ai - 2, -1), p), p),
                p,
            );
            let den = net.get(ai - 4, -1);
            let val = mod_mul(num, mod_inv(den, p).expect("row -1 den != 0"), p);
            net.set(ai, -1, val);
            net.fmuls += 5;
            net.invs += 1;
        }

        // 4. Fill row b = 1 for a = 3..=a_max
        for a in 3..=a_max {
            let ai = a as isize;
            let den4 = net.get(ai - 4, 1);
            if den4 != 0 {
                let num = mod_sub(
                    mod_mul(wp2_2, mod_mul(net.get(ai - 1, 1), net.get(ai - 3, 1), p), p),
                    mod_mul(wp3, mod_mul(net.get(ai - 2, 1), net.get(ai - 2, 1), p), p),
                    p,
                );
                let val = mod_mul(num, mod_inv(den4, p).expect("nonzero"), p);
                net.set(ai, 1, val);
                net.fmuls += 5;
                net.invs += 1;
            } else {
                let w_a6 = if ai == 4 { w_m2_1 } else { net.get(ai - 6, 1) };
                let num = mod_sub(
                    mod_mul(wp3_2, mod_mul(net.get(ai - 1, 1), net.get(ai - 5, 1), p), p),
                    mod_mul(wp5, mod_mul(net.get(ai - 3, 1), net.get(ai - 3, 1), p), p),
                    p,
                );
                let den = mod_mul(w_a6, wp2_2, p);
                let val = mod_mul(num, mod_inv(den, p).expect("fallback nonzero"), p);
                net.set(ai, 1, val);
                net.fmuls += 6;
                net.invs += 1;
            }
        }

        // 5. Fill col a = 1 and col a = -1 for b = 3..=b_max
        for b in 3..=b_max {
            let bi = b as isize;
            // Col a = 1
            let den4 = net.get(1, bi - 4);
            if den4 != 0 {
                let num = mod_sub(
                    mod_mul(wq2_2, mod_mul(net.get(1, bi - 1), net.get(1, bi - 3), p), p),
                    mod_mul(wq3, mod_mul(net.get(1, bi - 2), net.get(1, bi - 2), p), p),
                    p,
                );
                let val = mod_mul(num, mod_inv(den4, p).expect("nonzero"), p);
                net.set(1, bi, val);
                net.fmuls += 5;
                net.invs += 1;
            } else {
                let w_b6 = if bi == 4 { w_1_m2 } else { net.get(1, bi - 6) };
                let num = mod_sub(
                    mod_mul(wq3_2, mod_mul(net.get(1, bi - 1), net.get(1, bi - 5), p), p),
                    mod_mul(wq5, mod_mul(net.get(1, bi - 3), net.get(1, bi - 3), p), p),
                    p,
                );
                let den = mod_mul(w_b6, wq2_2, p);
                let val = mod_mul(num, mod_inv(den, p).expect("col1 fallback nonzero"), p);
                net.set(1, bi, val);
                net.fmuls += 6;
                net.invs += 1;
            }

            // Col a = -1
            let den4m = net.get(-1, bi - 4);
            if den4m != 0 {
                let num = mod_sub(
                    mod_mul(wq2_2, mod_mul(net.get(-1, bi - 1), net.get(-1, bi - 3), p), p),
                    mod_mul(wq3, mod_mul(net.get(-1, bi - 2), net.get(-1, bi - 2), p), p),
                    p,
                );
                let val = mod_mul(num, mod_inv(den4m, p).expect("nonzero"), p);
                net.set(-1, bi, val);
                net.fmuls += 5;
                net.invs += 1;
            } else {
                let w_b6 = if bi == 4 { w_m1_m2 } else { net.get(-1, bi - 6) };
                let num = mod_sub(
                    mod_mul(wq3_2, mod_mul(net.get(-1, bi - 1), net.get(-1, bi - 5), p), p),
                    mod_mul(wq5, mod_mul(net.get(-1, bi - 3), net.get(-1, bi - 3), p), p),
                    p,
                );
                let den = mod_mul(w_b6, wq2_2, p);
                let val = mod_mul(num, mod_inv(den, p).expect("col-1 fallback nonzero"), p);
                net.set(-1, bi, val);
                net.fmuls += 6;
                net.invs += 1;
            }
        }

        // 6. Fill rows b = 2..=b_max for a = 2..=a_max
        for b in 2..=b_max {
            let bi = b as isize;
            // Seed a = 2 and a = 3 using cross relation or vertical Somos-4
            for a in 2..=a_max.min(3) {
                let ai = a as isize;
                let den_cross = net.get(ai, bi - 2);
                if den_cross != 0 && a < a_max {
                    let num = mod_add(
                        mod_mul(net.get(ai + 1, bi - 1), net.get(ai - 1, bi - 1), p),
                        mod_mul(
                            w_1_m1,
                            mod_mul(net.get(ai, bi - 1), net.get(ai, bi - 1), p),
                            p,
                        ),
                        p,
                    );
                    let val = mod_mul(num, mod_inv(den_cross, p).expect("nonzero"), p);
                    net.set(ai, bi, val);
                    net.fmuls += 4;
                    net.invs += 1;
                } else {
                    // Vertical Somos-4 (b >= 3 => bi - 4 >= -1, guaranteed nonzero when W(a, b-2) == 0)
                    let den_v = net.get(ai, bi - 4);
                    let num = mod_sub(
                        mod_mul(wq2_2, mod_mul(net.get(ai, bi - 1), net.get(ai, bi - 3), p), p),
                        mod_mul(wq3, mod_mul(net.get(ai, bi - 2), net.get(ai, bi - 2), p), p),
                        p,
                    );
                    let val = mod_mul(num, mod_inv(den_v, p).expect("vert fallback nonzero"), p);
                    net.set(ai, bi, val);
                    net.fmuls += 5;
                    net.invs += 1;
                }
            }
            // Fill a = 4..=a_max horizontally via Somos-4 + (2,3)-shift fallback
            for a in 4..=a_max {
                let ai = a as isize;
                let den4 = net.get(ai - 4, bi);
                if den4 != 0 {
                    let num = mod_sub(
                        mod_mul(wp2_2, mod_mul(net.get(ai - 1, bi), net.get(ai - 3, bi), p), p),
                        mod_mul(wp3, mod_mul(net.get(ai - 2, bi), net.get(ai - 2, bi), p), p),
                        p,
                    );
                    let val = mod_mul(num, mod_inv(den4, p).expect("nonzero"), p);
                    net.set(ai, bi, val);
                    net.fmuls += 5;
                    net.invs += 1;
                } else {
                    // a >= 5 (since W(0, b) != 0), so ai - 6 >= -1!
                    let den6 = net.get(ai - 6, bi);
                    let num = mod_sub(
                        mod_mul(wp3_2, mod_mul(net.get(ai - 1, bi), net.get(ai - 5, bi), p), p),
                        mod_mul(wp5, mod_mul(net.get(ai - 3, bi), net.get(ai - 3, bi), p), p),
                        p,
                    );
                    let den = mod_mul(den6, wp2_2, p);
                    let val = mod_mul(num, mod_inv(den, p).expect("horiz fallback nonzero"), p);
                    net.set(ai, bi, val);
                    net.fmuls += 6;
                    net.invs += 1;
                }
            }
        }

        Some(net)
    }
}

/// Online 2D Stange-net zero-search over Minkowski-guaranteed box [-M+1..M-1] x [1..M-1]
/// (interleaving Quadrant I: (P, Q) and Quadrant II: (-P, Q) row by row, stopping on the
/// first nontrivial zero W(a, b) == 0 mod p).
#[derive(Clone, Debug)]
pub struct StangeZeroSearchResult {
    pub k_recovered: u64,
    pub verified: bool,
    pub zero_a: isize,
    pub zero_b: usize,
    pub quadrant: u8, // 1 for (P,Q), 2 for (-P,Q)
    pub box_m: usize,
    pub net_evals: u64,
    pub fmuls: u64,
    pub invs: u64,
    pub ops30: u64,
    pub wall_us: u64,
    pub near_zero_samples: Vec<(usize, u64)>, // (L_inf dist d in 1..=5, nonzero W mod p)
}

pub fn stange_net_zero_search(
    curve: &CurveFp,
    pt_p: EcPoint,
    pt_q: EcPoint,
    max_near_dist: usize,
) -> StangeZeroSearchResult {
    let t0 = Instant::now();
    let n = curve.order;
    let m = (n as f64).sqrt().floor() as usize + 1;
    // Build Quadrant I and Quadrant II incrementally? To measure exact stopping-time
    // work faithfully, we stream row by row up to M-1 and stop the instant W(a, b) == 0!
    // Even simpler: maintain a 4-row sliding window (rows b-4, b-3, b-2, b-1, b) OR build
    // rows incrementally in a Vec<Vec<u64>> so we only compute up to the hitting row!
    struct StreamNet {
        p: u64,
        wq: Vec<u64>,
        w_1m1: u64,
        wp2_2: u64,
        wp3: u64,
        wp3_2: u64,
        wp5: u64,
        wq2_2: u64,
        wq3: u64,
        wq3_2: u64,
        wq5: u64,
        w_1_m2: u64,
        w_m1_m2: u64,
        a_max: usize,
        rows: Vec<Vec<u64>>, // rows[bi] for b = bi as isize - 1, cols ai = a + 1
        fmuls: u64,
        invs: u64,
        evals: u64,
    }

    impl StreamNet {
        fn new(curve: &CurveFp, pt_p: EcPoint, pt_q: EcPoint, a_max: usize, b_cap: usize) -> Self {
            let p = curve.p;
            let (x1, _) = match pt_p {
                EcPoint::Aff(x, y) => (x, y),
                EcPoint::Inf => unreachable!(),
            };
            let (x2, _) = match pt_q {
                EcPoint::Aff(x, y) => (x, y),
                EcPoint::Inf => unreachable!(),
            };
            let (x_pq, _) = match curve.add(pt_p, pt_q) {
                EcPoint::Aff(x, y) => (x, y),
                EcPoint::Inf => unreachable!(),
            };
            let (x_pmq, _) = match curve.add(pt_p, curve.neg(pt_q)) {
                EcPoint::Aff(x, y) => (x, y),
                EcPoint::Inf => unreachable!(),
            };
            let psi_p = curve.psi1234(pt_p);
            let psi_q = curve.psi1234(pt_q);
            let w_m1_1 = mod_sub(x1, x2, p);
            let w_1_m1 = mod_sub(x2, x1, p);
            let w_2_1 = mod_sub(x1, x_pq, p);
            let w_1_2 = mod_sub(x2, x_pq, p);
            let w_2_m1 = mod_mul(mod_sub(x_pmq, x1, p), mod_mul(w_1_m1, w_1_m1, p), p);
            let wp = build_eds_1d_ward(p, &psi_p, a_max.max(6));
            let wq = build_eds_1d_ward(p, &psi_q, b_cap.max(6));
            let wp2_2 = mod_mul(wp[2], wp[2], p);
            let wp3 = wp[3];
            let wp3_2 = mod_mul(wp3, wp3, p);
            let wp5 = wp[5];
            let wq2_2 = mod_mul(wq[2], wq[2], p);
            let wq3 = wq[3];
            let wq3_2 = mod_mul(wq3, wq3, p);
            let wq5 = wq[5];
            let w_m2_1 = mod_neg(w_2_m1, p);
            let w_m1_2 = mod_neg(
                mod_add(w_m2_1, mod_mul(w_1_m1, mod_mul(w_m1_1, w_m1_1, p), p), p),
                p,
            );
            let w_1_m2 = mod_neg(w_m1_2, p);
            let w_m1_m2 = mod_neg(w_1_2, p);

            let width = a_max + 2;
            let mut row_m1 = vec![0u64; width];
            row_m1[0] = mod_neg(1, p); // a=-1
            row_m1[1] = mod_neg(1, p); // a=0
            row_m1[2] = w_1_m1; // a=1
            row_m1[3] = w_2_m1; // a=2
            for a in 3..=4.min(a_max) {
                let num = mod_sub(
                    mod_mul(wp2_2, mod_mul(row_m1[a], row_m1[a - 2], p), p),
                    mod_mul(wp3, mod_mul(row_m1[a - 1], row_m1[a - 1], p), p),
                    p,
                );
                row_m1[a + 1] = mod_mul(num, mod_inv(row_m1[a - 3], p).expect("nonzero"), p);
            }

            let mut row_0 = vec![0u64; width];
            row_0[0] = mod_neg(1, p);
            row_0[1..=(a_max + 1)].copy_from_slice(&wp[..=a_max]);

            let mut row_1 = vec![0u64; width];
            row_1[0] = w_m1_1;
            row_1[1] = 1;
            row_1[2] = 1;
            row_1[3] = w_2_1;

            let mut s = Self {
                p,
                wq,
                w_1m1: w_1_m1,
                wp2_2,
                wp3,
                wp3_2,
                wp5,
                wq2_2,
                wq3,
                wq3_2,
                wq5,
                w_1_m2,
                w_m1_m2,
                a_max,
                rows: vec![row_m1, row_0, row_1],
                fmuls: 0,
                invs: 0,
                evals: 0,
            };
            // Pre-store w_m1_2 and w_1_2 when computing row 2
            s.rows.reserve(b_cap + 2);
            s
        }

        fn fill_row_1(&mut self, check_limit: usize) -> Option<usize> {
            let p = self.p;
            let row = &mut self.rows[2];
            for a in 1..=2.min(check_limit) {
                self.evals += 1;
                if row[a + 1] == 0 {
                    return Some(a);
                }
            }
            for a in 3..=self.a_max {
                let den4 = row[a - 3];
                if den4 != 0 {
                    let num = mod_sub(
                        mod_mul(self.wp2_2, mod_mul(row[a], row[a - 2], p), p),
                        mod_mul(self.wp3, mod_mul(row[a - 1], row[a - 1], p), p),
                        p,
                    );
                    row[a + 1] = mod_mul(num, mod_inv(den4, p).expect("nonzero"), p);
                    self.fmuls += 5;
                    self.invs += 1;
                } else {
                    let num = mod_sub(
                        mod_mul(self.wp3_2, mod_mul(row[a], row[a - 4], p), p),
                        mod_mul(self.wp5, mod_mul(row[a - 2], row[a - 2], p), p),
                        p,
                    );
                    let den = mod_mul(row[a - 5], self.wp2_2, p);
                    row[a + 1] = mod_mul(num, mod_inv(den, p).expect("nonzero"), p);
                    self.fmuls += 6;
                    self.invs += 1;
                }
                self.evals += 1;
                if a <= check_limit && row[a + 1] == 0 {
                    return Some(a);
                }
            }
            None
        }

        fn compute_next_row(&mut self, check_limit: usize, stop_on_zero: bool) -> Option<usize> {
            let b = self.rows.len() - 1; // new b >= 2
            let p = self.p;
            let width = self.a_max + 2;
            let mut row = vec![0u64; width];
            row[1] = self.wq[b]; // a = 0

            if b == 2 {
                let w_m1_1 = self.rows[2][0];
                let w_2_m1 = self.rows[0][3];
                let w_m2_1 = mod_neg(w_2_m1, p);
                row[0] = mod_neg(
                    mod_add(
                        w_m2_1,
                        mod_mul(self.w_1m1, mod_mul(w_m1_1, w_m1_1, p), p),
                        p,
                    ),
                    p,
                );
                row[2] = mod_add(self.rows[2][3], self.w_1m1, p); // W(1,2) = W(2,1) + W(1,-1)
            } else {
                // Vertical Somos-4 for a = 1 (idx 2) and a = -1 (idx 0)
                for &col in &[2usize, 0usize] {
                    let den4 = self.rows[b - 3][col];
                    if den4 != 0 {
                        let num = mod_sub(
                            mod_mul(
                                self.wq2_2,
                                mod_mul(self.rows[b][col], self.rows[b - 2][col], p),
                                p,
                            ),
                            mod_mul(
                                self.wq3,
                                mod_mul(self.rows[b - 1][col], self.rows[b - 1][col], p),
                                p,
                            ),
                            p,
                        );
                        row[col] = mod_mul(num, mod_inv(den4, p).expect("nonzero"), p);
                        self.fmuls += 5;
                        self.invs += 1;
                    } else {
                        let w_b6 = if b == 4 {
                            if col == 2 {
                                self.w_1_m2
                            } else {
                                self.w_m1_m2
                            }
                        } else {
                            self.rows[b - 5][col]
                        };
                        let num = mod_sub(
                            mod_mul(
                                self.wq3_2,
                                mod_mul(self.rows[b][col], self.rows[b - 4][col], p),
                                p,
                            ),
                            mod_mul(
                                self.wq5,
                                mod_mul(self.rows[b - 2][col], self.rows[b - 2][col], p),
                                p,
                            ),
                            p,
                        );
                        let den = mod_mul(w_b6, self.wq2_2, p);
                        row[col] = mod_mul(num, mod_inv(den, p).expect("nonzero"), p);
                        self.fmuls += 6;
                        self.invs += 1;
                    }
                }
            }
            self.evals += 1;
            let mut found = None;
            if 1 <= check_limit && row[2] == 0 {
                found = Some(1);
                if stop_on_zero {
                    self.rows.push(row);
                    return found;
                }
            }

            // a = 2, 3 via cross relation or vertical Somos-4
            for a in 2..=3.min(self.a_max) {
                let den_cross = self.rows[b - 1][a + 1];
                if den_cross != 0 && a < self.a_max {
                    let num = mod_add(
                        mod_mul(self.rows[b][a + 2], self.rows[b][a], p),
                        mod_mul(
                            self.w_1m1,
                            mod_mul(self.rows[b][a + 1], self.rows[b][a + 1], p),
                            p,
                        ),
                        p,
                    );
                    row[a + 1] = mod_mul(num, mod_inv(den_cross, p).expect("nonzero"), p);
                    self.fmuls += 4;
                    self.invs += 1;
                } else {
                    let den_v = self.rows[b - 3][a + 1];
                    let num = mod_sub(
                        mod_mul(
                            self.wq2_2,
                            mod_mul(self.rows[b][a + 1], self.rows[b - 2][a + 1], p),
                            p,
                        ),
                        mod_mul(
                            self.wq3,
                            mod_mul(self.rows[b - 1][a + 1], self.rows[b - 1][a + 1], p),
                            p,
                        ),
                        p,
                    );
                    row[a + 1] = mod_mul(num, mod_inv(den_v, p).expect("nonzero"), p);
                    self.fmuls += 5;
                    self.invs += 1;
                }
                self.evals += 1;
                if found.is_none() && a <= check_limit && row[a + 1] == 0 {
                    found = Some(a);
                    if stop_on_zero {
                        self.rows.push(row);
                        return found;
                    }
                }
            }

            // a = 4..=a_max via horizontal Somos-4 + (2,3)-shift
            for a in 4..=self.a_max {
                let den4 = row[a - 3];
                if den4 != 0 {
                    let num = mod_sub(
                        mod_mul(self.wp2_2, mod_mul(row[a], row[a - 2], p), p),
                        mod_mul(self.wp3, mod_mul(row[a - 1], row[a - 1], p), p),
                        p,
                    );
                    row[a + 1] = mod_mul(num, mod_inv(den4, p).expect("nonzero"), p);
                    self.fmuls += 5;
                    self.invs += 1;
                } else {
                    let num = mod_sub(
                        mod_mul(self.wp3_2, mod_mul(row[a], row[a - 4], p), p),
                        mod_mul(self.wp5, mod_mul(row[a - 2], row[a - 2], p), p),
                        p,
                    );
                    let den = mod_mul(row[a - 5], self.wp2_2, p);
                    row[a + 1] = mod_mul(num, mod_inv(den, p).expect("nonzero"), p);
                    self.fmuls += 6;
                    self.invs += 1;
                }
                self.evals += 1;
                if found.is_none() && a <= check_limit && row[a + 1] == 0 {
                    found = Some(a);
                    if stop_on_zero {
                        self.rows.push(row);
                        return found;
                    }
                }
            }
            self.rows.push(row);
            found
        }
    }

    let a_lim = m - 1;
    let a_max = a_lim + max_near_dist + 2;
    let b_cap = m + max_near_dist + 2;
    let mut net_q1 = StreamNet::new(curve, pt_p, pt_q, a_max, b_cap);
    let mut net_q2 = StreamNet::new(curve, curve.neg(pt_p), pt_q, a_max, b_cap);

    let mut hit: Option<(u8, usize, usize)> = None;
    if let Some(a) = net_q1.fill_row_1(a_lim) {
        hit = Some((1, a, 1));
    } else if let Some(a) = net_q2.fill_row_1(a_lim) {
        hit = Some((2, a, 1));
    } else {
        for b in 2..m {
            if let Some(a) = net_q1.compute_next_row(a_lim, true) {
                hit = Some((1, a, b));
                break;
            }
            if let Some(a) = net_q2.compute_next_row(a_lim, true) {
                hit = Some((2, a, b));
                break;
            }
        }
    }

    let (quad, a0, b0) = hit.expect("Minkowski/Pigeonhole guarantees a nontrivial zero in [-M+1..M-1]x[1..M-1]");
    let wall_us = t0.elapsed().as_micros() as u64;
    let total_evals = net_q1.evals + net_q2.evals;
    let total_fmuls = net_q1.fmuls + net_q2.fmuls;
    let total_invs = net_q1.invs + net_q2.invs;

    let inv_b0 = mod_inv(b0 as u64, n).expect("0 < b0 < N");
    let k_rec = if quad == 1 {
        // a0 + b0 * k == 0 mod N => k = -a0 * b0^{-1} mod N
        mod_mul(mod_neg(a0 as u64 % n, n), inv_b0, n)
    } else {
        // -a0 + b0 * k == 0 mod N => k = a0 * b0^{-1} mod N
        mod_mul(a0 as u64 % n, inv_b0, n)
    };
    let verified = curve.mul(k_rec, pt_p) == pt_q;

    // Collect near-zero samples at L_inf distance d in 1..=max_near_dist around (a0, b0)
    // using a clean full net around (a0, b0) (outside timing/work accounting)
    let near_net = if quad == 1 {
        StangeNet2D::build(curve, pt_p, pt_q, a0 + max_near_dist + 2, b0 + max_near_dist + 2)
            .expect("near_net")
    } else {
        StangeNet2D::build(
            curve,
            curve.neg(pt_p),
            pt_q,
            a0 + max_near_dist + 2,
            b0 + max_near_dist + 2,
        )
        .expect("near_net")
    };
    let mut near_zero_samples = Vec::new();
    let dmax = max_near_dist as isize;
    for db in -dmax..=dmax {
        let bb = b0 as isize + db;
        if bb < 1 {
            continue;
        }
        for da in -dmax..=dmax {
            let aa = a0 as isize + da;
            if aa < 1 {
                continue;
            }
            let dist = da.unsigned_abs().max(db.unsigned_abs());
            if dist >= 1 && dist <= max_near_dist {
                let val = near_net.get(aa, bb);
                if val != 0 {
                    near_zero_samples.push((dist, val));
                }
            }
        }
    }

    StangeZeroSearchResult {
        k_recovered: k_rec,
        verified,
        zero_a: if quad == 1 { a0 as isize } else { -(a0 as isize) },
        zero_b: b0,
        quadrant: quad,
        box_m: m,
        net_evals: total_evals,
        fmuls: total_fmuls,
        invs: total_invs,
        ops30: total_fmuls + 30 * total_invs,
        wall_us,
        near_zero_samples,
    }
}

// ============================================================================
// 6. Matched W = 16 Cycle-Free Pollard Rho (Brent)
// ============================================================================

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub k_recovered: u64,
    pub verified: bool,
    pub ec_steps: u64,
    pub fmuls: u64,
    pub invs: u64,
    pub ops30: u64,
    pub restarts: u64,
    pub peak_bytes: usize,
    pub wall_us: u64,
}

pub fn pollard_rho_w16(
    curve: &CurveFp,
    pt_p: EcPoint,
    pt_q: EcPoint,
    walk_width: usize,
    rng: &mut SplitMix64,
) -> RhoResult {
    let t0 = Instant::now();
    let n = curve.order;
    let mut ctr = OpCounter::default();
    let mut restarts = 0u64;

    loop {
        let mut r_pts = Vec::with_capacity(walk_width);
        let mut r_a = Vec::with_capacity(walk_width);
        let mut r_b = Vec::with_capacity(walk_width);
        for _ in 0..walk_width {
            let ca = rng.gen_range(1, n);
            let cb = rng.gen_range(1, n);
            let pt = curve.add_counted(curve.mul(ca, pt_p), curve.mul(cb, pt_q), &mut ctr);
            r_pts.push(pt);
            r_a.push(ca);
            r_b.push(cb);
        }
        let step = |pt: EcPoint, a: u64, b: u64, ctr: &mut OpCounter| -> (EcPoint, u64, u64) {
            let idx = match pt {
                EcPoint::Inf => 0,
                EcPoint::Aff(x, _) => (x as usize) % walk_width,
            };
            let next_pt = curve.add_counted(pt, r_pts[idx], ctr);
            let na = mod_add(a, r_a[idx], n);
            let nb = mod_add(b, r_b[idx], n);
            (next_pt, na, nb)
        };

        let init_a = rng.gen_range(1, n);
        let init_b = rng.gen_range(1, n);
        let init_pt = curve.add_counted(curve.mul(init_a, pt_p), curve.mul(init_b, pt_q), &mut ctr);

        // Brent cycle detection
        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tort = (init_pt, init_a, init_b);
        let mut hare = step(init_pt, init_a, init_b, &mut ctr);

        while tort.0 != hare.0 {
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step(hare.0, hare.1, hare.2, &mut ctr);
            lam += 1;
        }

        let da = mod_sub(tort.1, hare.1, n);
        let db = mod_sub(hare.2, tort.2, n);
        if db != 0 {
            if let Some(inv_db) = mod_inv(db, n) {
                let k = mod_mul(da, inv_db, n);
                let verified = curve.mul(k, pt_p) == pt_q;
                let peak_bytes = walk_width * (std::mem::size_of::<EcPoint>() + 16) + 96;
                return RhoResult {
                    k_recovered: k,
                    verified,
                    ec_steps: ctr.ec_steps,
                    fmuls: ctr.fmuls,
                    invs: ctr.invs,
                    ops30: ctr.ops30(),
                    restarts,
                    peak_bytes,
                    wall_us: t0.elapsed().as_micros() as u64,
                };
            }
        }
        restarts += 1;
    }
}

// ============================================================================
// 7. Unit Tests (Release < 2s)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_bigint_char0_37a1_eds() {
        let mut w = vec![
            BigInt::zero(),
            BigInt::from_i64(1),
            BigInt::from_i64(1),
            BigInt::from_i64(-1),
            BigInt::from_i64(1),
        ];
        let w2 = w[2].clone();
        for n in 5..=24 {
            let m = n / 2;
            let val = if n % 2 == 1 {
                let wm3 = w[m].mul(&w[m]).mul(&w[m]);
                let wmp1_3 = w[m + 1].mul(&w[m + 1]).mul(&w[m + 1]);
                w[m + 2].mul(&wm3).sub(&w[m - 1].mul(&wmp1_3))
            } else {
                let wmm1_2 = w[m - 1].mul(&w[m - 1]);
                let wmp1_2 = w[m + 1].mul(&w[m + 1]);
                let num = w[m].mul(&w[m + 2].mul(&wmm1_2).sub(&w[m - 2].mul(&wmp1_2)));
                num.exact_div(&w2)
            };
            w.push(val);
        }
        assert_eq!(w[5], BigInt::from_i64(2));
        assert_eq!(w[8], BigInt::from_i64(-5));
        assert_eq!(w[9], BigInt::from_i64(7));
        assert_eq!(w[15], BigInt::from_i64(-314));
        for m in 1..=24 {
            let mut n = m;
            while n <= 24 {
                assert!(w[n].is_divisible_by(&w[m]), "W_{m} | W_{n} failed");
                n += m;
            }
        }
    }

    #[test]
    fn test_1d_eds_ladder_ward_somos4_and_quasi_periodicity() {
        let mut rng = SplitMix64::new(12345);
        let curve = generate_prime_order_curve(9, &mut rng, &[]);
        let psi = curve.psi1234(curve.g);
        let n = curve.order as usize;
        let w_ward = build_eds_1d_ward(curve.p, &psi, 2 * n + 2);
        let w_somos = build_eds_1d_somos4(curve.p, &psi, 2 * n + 2);
        assert_eq!(w_ward, w_somos);
        for (k, &wk) in w_ward.iter().enumerate().take(2 * n + 1).skip(1) {
            assert_eq!(wk == 0, k % n == 0);
            if k % 17 == 0 || k == n || k == n + 1 || k == 2 * n {
                assert_eq!(eds_ladder_1d(curve.p, &psi, k as u64), wk);
            }
        }
        let beta = mod_mul(
            w_ward[n + 2],
            mod_inv(mod_mul(w_ward[n + 1], w_ward[2], curve.p), curve.p).unwrap(),
            curve.p,
        );
        let alpha = mod_mul(w_ward[n + 1], mod_inv(beta, curve.p).unwrap(), curve.p);
        for k in 1..=n {
            let rhs = mod_mul(
                mod_mul(alpha, mod_pow(beta, k as u64, curve.p), curve.p),
                w_ward[k],
                curve.p,
            );
            assert_eq!(w_ward[k + n], rhs);
        }
    }

    #[test]
    fn test_bm_fibonacci_and_linear_net_rank() {
        let p = 1009u64;
        let mut fib = vec![1u64, 1u64];
        for i in 2..128 {
            fib.push(mod_add(fib[i - 1], fib[i - 2], p));
        }
        assert_eq!(berlekamp_massey_fp(&fib, p), 2);
        let c = 17u64;
        let k = 311u64;
        let r = 16usize;
        let mut mat = vec![vec![0u64; r]; r];
        for (a, row) in mat.iter_mut().enumerate() {
            for (b, cell) in row.iter_mut().enumerate() {
                *cell = mod_mul(c, mod_add(a as u64, mod_mul(k, b as u64, p), p), p);
            }
        }
        assert_eq!(fp_matrix_rank(mat, p), 2);
    }

    #[test]
    fn test_2d_stange_net_zero_locus_and_search() {
        let mut rng = SplitMix64::new(98765);
        let curve = generate_prime_order_curve(10, &mut rng, &[]);
        // Planted small k = N - 4 -> zero at (4, 1), (8, 2), (12, 3)
        let k_plant = curve.order - 4;
        let q_plant = curve.mul(k_plant, curve.g);
        let net = StangeNet2D::build(&curve, curve.g, q_plant, 18, 18).unwrap();
        let x1 = match curve.g {
            EcPoint::Aff(x, _) => x,
            EcPoint::Inf => unreachable!(),
        };
        for a in 0..=16usize {
            for b in 0..=16usize {
                let pt = curve.add(curve.mul(a as u64, curve.g), curve.mul(b as u64, q_plant));
                assert_eq!(net.get(a as isize, b as isize) == 0, pt == EcPoint::Inf);
                if let EcPoint::Aff(xr, _) = pt {
                    if a >= 1 {
                        let w_ab = net.get(a as isize, b as isize);
                        let num = mod_mul(
                            net.get(a as isize + 1, b as isize),
                            net.get(a as isize - 1, b as isize),
                            curve.p,
                        );
                        let x_rec = mod_sub(
                            x1,
                            mod_mul(num, mod_inv(mod_mul(w_ab, w_ab, curve.p), curve.p).unwrap(), curve.p),
                            curve.p,
                        );
                        assert_eq!(x_rec, xr);
                    }
                }
            }
        }

        // Random target zero-search + matched Pollard rho
        let k_rand = rng.gen_range(10, curve.order - 10);
        let q_rand = curve.mul(k_rand, curve.g);
        let zs = stange_net_zero_search(&curve, curve.g, q_rand, 5);
        assert!(zs.verified);
        assert_eq!(zs.k_recovered, k_rand);
        let rho = pollard_rho_w16(&curve, curve.g, q_rand, 16, &mut rng);
        assert!(rho.verified);
        assert_eq!(rho.k_recovered, k_rand);
    }
}
