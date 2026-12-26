#![forbid(unsafe_code)]

use std::cmp::Ordering;
use std::ops::{Add, Mul, Neg, Sub};

// ============================================================================
// 1. Deterministic PRNG (splitmix64-v1) & Basic Number Theory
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
        self.state = self.state.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }

    pub fn gen_range(&mut self, bound: u64) -> u64 {
        if bound <= 1 {
            return 0;
        }
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }
}

pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    (s % (m as u128)) as u64
}

pub fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

pub fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    (((a as u128) * (b as u128)) % (m as u128)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut acc = 1u64 % m;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mod_mul(acc, base, m);
        }
        base = mod_mul(base, base, m);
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

pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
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

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    const SMALL: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &p in &SMALL {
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
    for &a in &SMALL {
        if a >= n {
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

pub fn primes_up_to(limit: u64) -> Vec<u64> {
    if limit < 2 {
        return Vec::new();
    }
    let n = limit as usize;
    let mut is_p = vec![true; n + 1];
    is_p[0] = false;
    is_p[1] = false;
    let mut i = 2usize;
    while i * i <= n {
        if is_p[i] {
            let mut j = i * i;
            while j <= n {
                is_p[j] = false;
                j += i;
            }
        }
        i += 1;
    }
    (2..=n).filter(|&k| is_p[k]).map(|k| k as u64).collect()
}

/// Centered integer lift of `v mod p` into `(-(p-1)/2, (p-1)/2]`.
pub fn center_lift(v: u64, p: u64) -> i64 {
    let r = v % p;
    if r * 2 > p {
        (r as i64) - (p as i64)
    } else {
        r as i64
    }
}

// ============================================================================
// 2. Arbitrary-Precision Signed BigInt & Exact BigRat (Zero-Dep)
// ============================================================================

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BigInt {
    neg: bool,
    limbs: Vec<u32>, // little-endian base 2^32, no trailing zero limbs
}

impl BigInt {
    pub fn zero() -> Self {
        Self {
            neg: false,
            limbs: Vec::new(),
        }
    }

    pub fn one() -> Self {
        Self {
            neg: false,
            limbs: vec![1],
        }
    }

    pub fn from_u64(v: u64) -> Self {
        if v == 0 {
            return Self::zero();
        }
        let lo = v as u32;
        let hi = (v >> 32) as u32;
        let limbs = if hi == 0 { vec![lo] } else { vec![lo, hi] };
        Self { neg: false, limbs }
    }

    pub fn from_i64(v: i64) -> Self {
        if v == 0 {
            return Self::zero();
        }
        let neg = v < 0;
        let mag = v.unsigned_abs();
        let mut r = Self::from_u64(mag);
        r.neg = neg;
        r
    }

    pub fn from_i128(v: i128) -> Self {
        if v == 0 {
            return Self::zero();
        }
        let neg = v < 0;
        let mut mag = v.unsigned_abs();
        let mut limbs = Vec::new();
        while mag > 0 {
            limbs.push(mag as u32);
            mag >>= 32;
        }
        Self { neg, limbs }
    }

    fn normalize(&mut self) {
        while matches!(self.limbs.last(), Some(&0)) {
            self.limbs.pop();
        }
        if self.limbs.is_empty() {
            self.neg = false;
        }
    }

    pub fn is_zero(&self) -> bool {
        self.limbs.is_empty()
    }

    pub fn is_neg(&self) -> bool {
        self.neg && !self.limbs.is_empty()
    }

    pub fn is_pos(&self) -> bool {
        !self.neg && !self.limbs.is_empty()
    }

    pub fn abs(&self) -> Self {
        Self {
            neg: false,
            limbs: self.limbs.clone(),
        }
    }

    pub fn bit_len(&self) -> usize {
        if let Some(&top) = self.limbs.last() {
            (self.limbs.len() - 1) * 32 + (32 - top.leading_zeros() as usize)
        } else {
            0
        }
    }

    pub fn log2_abs_f64(&self) -> f64 {
        let bl = self.bit_len();
        if bl == 0 {
            return f64::NEG_INFINITY;
        }
        // Extract top 53 bits for high-precision log2
        let top_idx = self.limbs.len() - 1;
        let top_bits = 32 - self.limbs[top_idx].leading_zeros() as usize;
        let mut mant: f64 = self.limbs[top_idx] as f64;
        let mut scale_bits = (self.limbs.len() - 1) * 32;
        if top_idx >= 1 {
            mant = mant * 4294967296.0 + (self.limbs[top_idx - 1] as f64);
            scale_bits -= 32;
            if top_idx >= 2 && top_bits < 22 {
                mant = mant * 4294967296.0 + (self.limbs[top_idx - 2] as f64);
                scale_bits -= 32;
            }
        }
        mant.log2() + (scale_bits as f64)
    }

    pub fn to_f64_scaled(&self, shift_bits: usize) -> f64 {
        if self.is_zero() {
            return 0.0;
        }
        let bl = self.bit_len();
        if bl + 60 < shift_bits {
            return 0.0;
        }
        let log2_abs = self.log2_abs_f64() - (shift_bits as f64);
        let mag = log2_abs.exp2();
        if self.neg {
            -mag
        } else {
            mag
        }
    }

    pub fn from_f64_round(v: f64) -> Self {
        if !v.is_finite() || v.abs() < 0.5 {
            return Self::zero();
        }
        let neg = v < 0.0;
        let av = v.abs().round();
        if av < 9.0e18 {
            let mut r = Self::from_u64(av as u64);
            r.neg = neg && !r.is_zero();
            return r;
        }
        let bits = av.to_bits();
        let exp = ((bits >> 52) & 0x7ff) as i32 - 1023;
        let mant = (bits & ((1u64 << 52) - 1)) | (1u64 << 52);
        let shift = (exp - 52) as usize;
        let mut r = Self::from_u64(mant);
        let limb_shift = shift / 32;
        let bit_shift = shift % 32;
        if bit_shift > 0 {
            let mut carry = 0u32;
            for l in &mut r.limbs {
                let next_c = *l >> (32 - bit_shift);
                *l = (*l << bit_shift) | carry;
                carry = next_c;
            }
            if carry != 0 {
                r.limbs.push(carry);
            }
        }
        if limb_shift > 0 {
            let mut out = vec![0u32; limb_shift];
            out.extend_from_slice(&r.limbs);
            r.limbs = out;
        }
        r.neg = neg;
        r.normalize();
        r
    }

    pub fn to_i64_exact(&self) -> Option<i64> {
        if self.is_zero() {
            return Some(0);
        }
        if self.limbs.len() > 2 {
            return None;
        }
        let lo = self.limbs[0] as u64;
        let hi = if self.limbs.len() == 2 {
            (self.limbs[1] as u64) << 32
        } else {
            0
        };
        let mag = lo | hi;
        if self.neg {
            if mag == (i64::MIN as u64) {
                Some(i64::MIN)
            } else if mag <= (i64::MAX as u64) {
                Some(-(mag as i64))
            } else {
                None
            }
        } else if mag <= (i64::MAX as u64) {
            Some(mag as i64)
        } else {
            None
        }
    }

    fn cmp_abs_limbs(a: &[u32], b: &[u32]) -> Ordering {
        match a.len().cmp(&b.len()) {
            Ordering::Equal => {
                for (&x, &y) in a.iter().rev().zip(b.iter().rev()) {
                    match x.cmp(&y) {
                        Ordering::Equal => continue,
                        ord => return ord,
                    }
                }
                Ordering::Equal
            }
            ord => ord,
        }
    }

    pub fn cmp_abs(&self, other: &Self) -> Ordering {
        Self::cmp_abs_limbs(&self.limbs, &other.limbs)
    }

    fn add_limbs(a: &[u32], b: &[u32]) -> Vec<u32> {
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
        if carry > 0 {
            out.push(carry as u32);
        }
        out
    }

    /// Requires `a >= b`.
    fn sub_limbs(a: &[u32], b: &[u32]) -> Vec<u32> {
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
        while matches!(out.last(), Some(&0)) {
            out.pop();
        }
        out
    }

    fn mul_limbs(a: &[u32], b: &[u32]) -> Vec<u32> {
        if a.is_empty() || b.is_empty() {
            return Vec::new();
        }
        let mut out = vec![0u32; a.len() + b.len()];
        for (i, &av) in a.iter().enumerate() {
            let mut carry = 0u64;
            let av64 = av as u64;
            for (j, &bv) in b.iter().enumerate() {
                let prod = av64 * (bv as u64) + (out[i + j] as u64) + carry;
                out[i + j] = prod as u32;
                carry = prod >> 32;
            }
            out[i + b.len()] = carry as u32;
        }
        while matches!(out.last(), Some(&0)) {
            out.pop();
        }
        out
    }

    fn shl_1(&mut self) {
        let mut carry = 0u32;
        for l in &mut self.limbs {
            let next_carry = *l >> 31;
            *l = (*l << 1) | carry;
            carry = next_carry;
        }
        if carry != 0 {
            self.limbs.push(carry);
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

    pub fn div_rem_abs(a: &Self, b: &Self) -> (Self, Self) {
        assert!(!b.is_zero(), "BigInt division by zero");
        let a_abs = a.abs();
        let b_abs = b.abs();
        match a_abs.cmp_abs(&b_abs) {
            Ordering::Less => return (Self::zero(), a_abs),
            Ordering::Equal => return (Self::one(), Self::zero()),
            Ordering::Greater => {}
        }
        let nbits = a_abs.bit_len();
        let mut q = Self::zero();
        let mut r = Self::zero();
        for bit in (0..nbits).rev() {
            r.shl_1();
            if a_abs.get_bit(bit) {
                if r.limbs.is_empty() {
                    r.limbs.push(1);
                } else {
                    r.limbs[0] |= 1;
                }
            }
            if r.cmp_abs(&b_abs) != Ordering::Less {
                r.limbs = Self::sub_limbs(&r.limbs, &b_abs.limbs);
                q.set_bit(bit);
            }
        }
        q.normalize();
        r.normalize();
        (q, r)
    }

    /// Truncated division matching Rust's `/` and `%` semantics: `a = q * b + r`, `|r| < |b|`,
    /// sign of `r` matches `a` (or 0).
    pub fn div_rem(&self, other: &Self) -> (Self, Self) {
        let (mut q, mut r) = Self::div_rem_abs(self, other);
        q.neg = (self.neg ^ other.neg) && !q.is_zero();
        r.neg = self.neg && !r.is_zero();
        (q, r)
    }

    /// Nearest-integer division: returns `q` minimizing `|self - q * other|`.
    pub fn div_round(&self, other: &Self) -> Self {
        assert!(!other.is_zero());
        let (mut q, r) = self.div_rem(other);
        let two_r = &r.abs() + &r.abs();
        if two_r.cmp_abs(other) != Ordering::Less {
            if self.neg ^ other.neg {
                q = &q - &Self::one();
            } else {
                q = &q + &Self::one();
            }
        }
        q
    }

    pub fn div_exact(&self, other: &Self) -> Option<Self> {
        let (q, r) = self.div_rem(other);
        if r.is_zero() {
            Some(q)
        } else {
            None
        }
    }

    pub fn gcd(a: &Self, b: &Self) -> Self {
        let mut x = a.abs();
        let mut y = b.abs();
        while !y.is_zero() {
            let (_, r) = Self::div_rem_abs(&x, &y);
            x = y;
            y = r;
        }
        x
    }

    pub fn rem_euclid_u64(&self, m: u64) -> u64 {
        assert!(m > 0);
        let m128 = m as u128;
        let mut rem = 0u128;
        for &l in self.limbs.iter().rev() {
            rem = ((rem << 32) | (l as u128)) % m128;
        }
        let r = rem as u64;
        if self.neg && r != 0 {
            m - r
        } else {
            r
        }
    }

    pub fn is_divisible_by_u64(&self, m: u64) -> bool {
        self.rem_euclid_u64(m) == 0
    }

    pub fn pow_u32(&self, mut exp: u32) -> Self {
        let mut acc = Self::one();
        let mut base = self.clone();
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = &acc * &base;
            }
            base = &base * &base;
            exp >>= 1;
        }
        acc
    }

    pub fn sq(&self) -> Self {
        self * self
    }
}

impl Ord for BigInt {
    fn cmp(&self, other: &Self) -> Ordering {
        match (self.is_neg(), other.is_neg()) {
            (true, false) => Ordering::Less,
            (false, true) => Ordering::Greater,
            (false, false) => self.cmp_abs(other),
            (true, true) => other.cmp_abs(self),
        }
    }
}

impl PartialOrd for BigInt {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Neg for &BigInt {
    type Output = BigInt;
    fn neg(self) -> BigInt {
        if self.is_zero() {
            BigInt::zero()
        } else {
            BigInt {
                neg: !self.neg,
                limbs: self.limbs.clone(),
            }
        }
    }
}

impl Neg for BigInt {
    type Output = BigInt;
    fn neg(mut self) -> BigInt {
        if !self.is_zero() {
            self.neg = !self.neg;
        }
        self
    }
}

impl Add for &BigInt {
    type Output = BigInt;
    fn add(self, rhs: &BigInt) -> BigInt {
        if self.neg == rhs.neg {
            let mut out = BigInt {
                neg: self.neg,
                limbs: BigInt::add_limbs(&self.limbs, &rhs.limbs),
            };
            out.normalize();
            out
        } else {
            match self.cmp_abs(rhs) {
                Ordering::Equal => BigInt::zero(),
                Ordering::Greater => {
                    let mut out = BigInt {
                        neg: self.neg,
                        limbs: BigInt::sub_limbs(&self.limbs, &rhs.limbs),
                    };
                    out.normalize();
                    out
                }
                Ordering::Less => {
                    let mut out = BigInt {
                        neg: rhs.neg,
                        limbs: BigInt::sub_limbs(&rhs.limbs, &self.limbs),
                    };
                    out.normalize();
                    out
                }
            }
        }
    }
}

impl Sub for &BigInt {
    type Output = BigInt;
    fn sub(self, rhs: &BigInt) -> BigInt {
        self + &(-rhs)
    }
}

impl Mul for &BigInt {
    type Output = BigInt;
    fn mul(self, rhs: &BigInt) -> BigInt {
        if self.is_zero() || rhs.is_zero() {
            return BigInt::zero();
        }
        let mut out = BigInt {
            neg: self.neg ^ rhs.neg,
            limbs: BigInt::mul_limbs(&self.limbs, &rhs.limbs),
        };
        out.normalize();
        out
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BigRat {
    pub num: BigInt,
    pub den: BigInt, // always > 0, gcd(|num|, den) = 1
}

impl BigRat {
    pub fn from_bigint(n: BigInt) -> Self {
        Self {
            num: n,
            den: BigInt::one(),
        }
    }

    pub fn from_i64(n: i64) -> Self {
        Self::from_bigint(BigInt::from_i64(n))
    }

    pub fn new(mut num: BigInt, mut den: BigInt) -> Self {
        assert!(!den.is_zero(), "BigRat denominator zero");
        if num.is_zero() {
            return Self {
                num: BigInt::zero(),
                den: BigInt::one(),
            };
        }
        if den.is_neg() {
            num = -num;
            den = -den;
        }
        let g = BigInt::gcd(&num, &den);
        if g != BigInt::one() {
            num = num.div_exact(&g).expect("gcd divides num");
            den = den.div_exact(&g).expect("gcd divides den");
        }
        Self { num, den }
    }

    pub fn is_zero(&self) -> bool {
        self.num.is_zero()
    }

    pub fn add(&self, rhs: &Self) -> Self {
        Self::new(&(&self.num * &rhs.den) + &(&rhs.num * &self.den), &self.den * &rhs.den)
    }

    pub fn sub(&self, rhs: &Self) -> Self {
        Self::new(&(&self.num * &rhs.den) - &(&rhs.num * &self.den), &self.den * &rhs.den)
    }

    pub fn mul(&self, rhs: &Self) -> Self {
        Self::new(&self.num * &rhs.num, &self.den * &rhs.den)
    }

    pub fn div(&self, rhs: &Self) -> Self {
        assert!(!rhs.is_zero(), "BigRat division by zero");
        Self::new(&self.num * &rhs.den, &self.den * &rhs.num)
    }

    pub fn neg(&self) -> Self {
        Self {
            num: -&self.num,
            den: self.den.clone(),
        }
    }
}

// ============================================================================
// 3. Short-Weierstrass E(F_p) & Counted Arithmetic
// ============================================================================

#[derive(Clone, Copy, Debug, Default)]
pub struct FieldOps {
    pub fmul: u64,
    pub finv: u64,
}

impl FieldOps {
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum ShortPoint {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct ShortCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub g: ShortPoint,
}

impl ShortCurve {
    pub fn is_on_curve(&self, pt: ShortPoint) -> bool {
        match pt {
            ShortPoint::Inf => true,
            ShortPoint::Affine(x, y) => {
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let ax = mod_mul(self.a, x, self.p);
                let rhs = mod_add(mod_add(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: ShortPoint) -> ShortPoint {
        match pt {
            ShortPoint::Inf => ShortPoint::Inf,
            ShortPoint::Affine(x, y) => {
                if y == 0 {
                    ShortPoint::Affine(x, 0)
                } else {
                    ShortPoint::Affine(x, self.p - y)
                }
            }
        }
    }

    pub fn add(&self, p1: ShortPoint, p2: ShortPoint, ops: &mut FieldOps) -> ShortPoint {
        match (p1, p2) {
            (ShortPoint::Inf, q) | (q, ShortPoint::Inf) => q,
            (ShortPoint::Affine(x1, y1), ShortPoint::Affine(x2, y2)) => {
                let p = self.p;
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return ShortPoint::Inf;
                    }
                    // Doubling
                    let x1_2 = mod_mul(x1, x1, p);
                    ops.fmul += 1;
                    let num = mod_add(mod_add(mod_add(x1_2, x1_2, p), x1_2, p), self.a, p);
                    let den = mod_add(y1, y1, p);
                    let inv = mod_inv(den, p).expect("non-zero 2y");
                    ops.finv += 1;
                    let lam = mod_mul(num, inv, p);
                    let lam2 = mod_mul(lam, lam, p);
                    ops.fmul += 2;
                    let x3 = mod_sub(mod_sub(lam2, x1, p), x1, p);
                    let dx = mod_sub(x1, x3, p);
                    let y3 = mod_sub(mod_mul(lam, dx, p), y1, p);
                    ops.fmul += 1;
                    ShortPoint::Affine(x3, y3)
                } else {
                    let dy = mod_sub(y2, y1, p);
                    let dx = mod_sub(x2, x1, p);
                    let inv = mod_inv(dx, p).expect("distinct x");
                    ops.finv += 1;
                    let lam = mod_mul(dy, inv, p);
                    let lam2 = mod_mul(lam, lam, p);
                    ops.fmul += 2;
                    let x3 = mod_sub(mod_sub(lam2, x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    ops.fmul += 1;
                    ShortPoint::Affine(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: ShortPoint, ops: &mut FieldOps) -> ShortPoint {
        let mut acc = ShortPoint::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base, ops);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base, ops);
            }
        }
        acc
    }
}

/// Build Legendre symbol table for prime `p > 2`: `tab[r] in {-1, 0, +1}`.
pub fn legendre_table(p: u64) -> Vec<i8> {
    let mut tab = vec![-1i8; p as usize];
    tab[0] = 0;
    let half = (p - 1) / 2;
    for x in 1..=half {
        let sq = mod_mul(x, x, p) as usize;
        tab[sq] = 1;
    }
    tab
}

/// Exact point count `#E(F_p)` for short Weierstrass `y^2 = x^3 + a x + b` (`p > 3`).
pub fn count_short_curve_points(p: u64, a: u64, b: u64, leg: &[i8]) -> u64 {
    let mut sum: i64 = (p as i64) + 1;
    for x in 0..p {
        let x2 = mod_mul(x, x, p);
        let x3 = mod_mul(x2, x, p);
        let rhs = mod_add(mod_add(x3, mod_mul(a, x, p), p), b, p);
        sum += leg[rhs as usize] as i64;
    }
    sum as u64
}

/// Tonelli-Shanks square root mod odd prime `p`.
pub fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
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
        q >>= 1;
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
        }
        let b = mod_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mod_mul(b, b, p);
        t = mod_mul(t, c, p);
        r = mod_mul(r, b, p);
    }
    Some(r)
}

pub fn find_first_point(p: u64, a: u64, b: u64) -> ShortPoint {
    for x in 1..p {
        let x2 = mod_mul(x, x, p);
        let x3 = mod_mul(x2, x, p);
        let rhs = mod_add(mod_add(x3, mod_mul(a, x, p), p), b, p);
        if let Some(y) = mod_sqrt(rhs, p) {
            if y != 0 {
                return ShortPoint::Affine(x, y);
            }
        }
    }
    panic!("no affine point found on curve");
}

pub fn sample_cold_prime_order_curves(bits_list: &[u32], seed: u64) -> Vec<ShortCurve> {
    let mut rng = SplitMix64::new(seed);
    let mut curves = Vec::with_capacity(bits_list.len());
    let mut used_keys: Vec<(u64, u64, u64)> = Vec::new();
    for &bits in bits_list {
        let lo = 1u64 << (bits - 1);
        let hi = (1u64 << bits) - 1;
        let span = hi - lo + 1;
        'outer: loop {
            let mut p = lo + rng.gen_range(span);
            p |= 1;
            if p < 11 || p > hi || !is_prime_u64(p) {
                continue;
            }
            let leg = legendre_table(p);
            for _ in 0..48 {
                let a = 1 + rng.gen_range(p - 1);
                let b = 1 + rng.gen_range(p - 1);
                if used_keys.contains(&(p, a, b)) {
                    continue;
                }
                let a3 = mod_mul(mod_mul(a, a, p), a, p);
                let b2 = mod_mul(b, b, p);
                let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
                if disc == 0 {
                    continue;
                }
                let ord = count_short_curve_points(p, a, b, &leg);
                if ord == p || !is_prime_u64(ord) {
                    continue;
                }
                let g = find_first_point(p, a, b);
                let curve = ShortCurve {
                    p,
                    a,
                    b,
                    order: ord,
                    g,
                };
                let mut ops = FieldOps::default();
                assert!(curve.is_on_curve(g));
                assert_eq!(curve.scalar_mul(ord, g, &mut ops), ShortPoint::Inf);
                used_keys.push((p, a, b));
                curves.push(curve);
                break 'outer;
            }
        }
    }
    curves
}

/// Sample primes `p` of exact bit-lengths `bits_list` where `37a1_short: y^2 = x^3 - 16x + 16`
/// has strictly prime non-anomalous order `#E(F_p)`.
pub fn sample_planted_37a1_curves(bits_list: &[u32], seed: u64) -> Vec<ShortCurve> {
    let mut rng = SplitMix64::new(seed);
    let mut curves = Vec::with_capacity(bits_list.len());
    let mut used_p: Vec<u64> = Vec::new();
    for &bits in bits_list {
        let lo = 1u64 << (bits - 1);
        let hi = (1u64 << bits) - 1;
        let span = hi - lo + 1;
        loop {
            let mut p = lo + rng.gen_range(span);
            p |= 1;
            if p <= 50 || p > hi || used_p.contains(&p) || !is_prime_u64(p) {
                continue;
            }
            let a = p - 16;
            let b = 16;
            let leg = legendre_table(p);
            let ord = count_short_curve_points(p, a, b, &leg);
            if ord == p || !is_prime_u64(ord) {
                continue;
            }
            let g = ShortPoint::Affine(0, 4);
            let curve = ShortCurve {
                p,
                a,
                b,
                order: ord,
                g,
            };
            let mut ops = FieldOps::default();
            assert!(curve.is_on_curve(g));
            assert_eq!(curve.scalar_mul(ord, g, &mut ops), ShortPoint::Inf);
            used_p.push(p);
            curves.push(curve);
            break;
        }
    }
    curves
}

// ============================================================================
// 4. General Weierstrass over Z/Q and over F_q + Mestre-Nagao Sums
// ============================================================================

#[derive(Clone, Debug)]
pub struct GlobalWeierstrass {
    pub a1: BigInt,
    pub a2: BigInt,
    pub a3: BigInt,
    pub a4: BigInt,
    pub a6: BigInt,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum GlobalPoint {
    Inf,
    Affine(BigRat, BigRat),
}

impl GlobalWeierstrass {
    pub fn from_i64(a1: i64, a2: i64, a3: i64, a4: i64, a6: i64) -> Self {
        Self {
            a1: BigInt::from_i64(a1),
            a2: BigInt::from_i64(a2),
            a3: BigInt::from_i64(a3),
            a4: BigInt::from_i64(a4),
            a6: BigInt::from_i64(a6),
        }
    }

    pub fn eval_int(&self, x: &BigInt, y: &BigInt) -> BigInt {
        let lhs = &(&y.sq() + &(&(&self.a1 * x) * y)) + &(&self.a3 * y);
        let x2 = x.sq();
        let x3 = &x2 * x;
        let rhs = &(&(&x3 + &(&self.a2 * &x2)) + &(&self.a4 * x)) + &self.a6;
        &lhs - &rhs
    }

    pub fn reduces_to_short_mod_p(&self, p: u64, a: u64, b: u64) -> bool {
        self.a1.rem_euclid_u64(p) == 0
            && self.a2.rem_euclid_u64(p) == 0
            && self.a3.rem_euclid_u64(p) == 0
            && self.a4.rem_euclid_u64(p) == (a % p)
            && self.a6.rem_euclid_u64(p) == (b % p)
    }

    pub fn invariants(&self) -> (BigInt, BigInt, BigInt, BigInt, BigInt) {
        let two = BigInt::from_i64(2);
        let four = BigInt::from_i64(4);
        let eight = BigInt::from_i64(8);
        let nine = BigInt::from_i64(9);
        let twenty_seven = BigInt::from_i64(27);

        let b2 = &self.a1.sq() + &(&four * &self.a2);
        let b4 = &(&two * &self.a4) + &(&self.a1 * &self.a3);
        let b6 = &self.a3.sq() + &(&four * &self.a6);
        let b8 = &(&(&(&(&self.a1.sq() * &self.a6) + &(&(&four * &self.a2) * &self.a6))
            - &(&(&self.a1 * &self.a3) * &self.a4))
            + &(&self.a2 * &self.a3.sq()))
            - &self.a4.sq();
        let t1 = -(&(&b2.sq() * &b8));
        let t2 = &eight * &b4.pow_u32(3);
        let t3 = &twenty_seven * &b6.sq();
        let t4 = &(&(&nine * &b2) * &b4) * &b6;
        let delta = &(&(&t1 - &t2) - &t3) + &t4;
        (b2, b4, b6, b8, delta)
    }

    pub fn discriminant(&self) -> BigInt {
        self.invariants().4
    }

    pub fn max_coeff_log2(&self) -> f64 {
        let coeffs = [&self.a1, &self.a2, &self.a3, &self.a4, &self.a6];
        let mut best = 0.0f64;
        for c in coeffs {
            if !c.is_zero() {
                best = best.max(c.log2_abs_f64());
            }
        }
        best
    }

    pub fn reduce_mod_q(&self, q: u64) -> GenWeierstrassModQ {
        GenWeierstrassModQ {
            q,
            a1: self.a1.rem_euclid_u64(q),
            a2: self.a2.rem_euclid_u64(q),
            a3: self.a3.rem_euclid_u64(q),
            a4: self.a4.rem_euclid_u64(q),
            a6: self.a6.rem_euclid_u64(q),
        }
    }

    /// Exact rational negation on `E(Q)`.
    pub fn neg_q(&self, pt: &GlobalPoint) -> GlobalPoint {
        match pt {
            GlobalPoint::Inf => GlobalPoint::Inf,
            GlobalPoint::Affine(x, y) => {
                let a1 = BigRat::from_bigint(self.a1.clone());
                let a3 = BigRat::from_bigint(self.a3.clone());
                let ny = y.add(&a1.mul(x)).add(&a3).neg();
                GlobalPoint::Affine(x.clone(), ny)
            }
        }
    }

    /// Exact rational addition on `E(Q)` (general Weierstrass).
    pub fn add_q(&self, p1: &GlobalPoint, p2: &GlobalPoint) -> GlobalPoint {
        match (p1, p2) {
            (GlobalPoint::Inf, q) | (q, GlobalPoint::Inf) => q.clone(),
            (GlobalPoint::Affine(x1, y1), GlobalPoint::Affine(x2, y2)) => {
                let a1 = BigRat::from_bigint(self.a1.clone());
                let a2 = BigRat::from_bigint(self.a2.clone());
                let a3 = BigRat::from_bigint(self.a3.clone());
                let a4 = BigRat::from_bigint(self.a4.clone());
                let lam = if x1 == x2 {
                    let denom = y1.add(y2).add(&a1.mul(x1)).add(&a3);
                    if denom.is_zero() {
                        return GlobalPoint::Inf;
                    }
                    let three = BigRat::from_i64(3);
                    let two = BigRat::from_i64(2);
                    let num = three
                        .mul(&x1.mul(x1))
                        .add(&two.mul(&a2).mul(x1))
                        .add(&a4)
                        .sub(&a1.mul(y1));
                    num.div(&denom)
                } else {
                    y2.sub(y1).div(&x2.sub(x1))
                };
                let nu = y1.sub(&lam.mul(x1));
                let x3 = lam
                    .mul(&lam)
                    .add(&a1.mul(&lam))
                    .sub(&a2)
                    .sub(x1)
                    .sub(x2);
                let y3 = lam.add(&a1).mul(&x3).add(&nu).add(&a3).neg();
                GlobalPoint::Affine(x3, y3)
            }
        }
    }

    pub fn zsmul_q(&self, m: i64, pt: &GlobalPoint) -> GlobalPoint {
        if m == 0 || *pt == GlobalPoint::Inf {
            return GlobalPoint::Inf;
        }
        let mut base = if m < 0 { self.neg_q(pt) } else { pt.clone() };
        let mut k = m.unsigned_abs();
        let mut acc = GlobalPoint::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add_q(&acc, &base);
            }
            k >>= 1;
            if k > 0 {
                base = self.add_q(&base, &base);
            }
        }
        acc
    }

    pub fn verify_lincomb_zero_q(&self, coeffs: &[i64], pts: &[(BigInt, BigInt)]) -> bool {
        let mut acc = GlobalPoint::Inf;
        for (&m, (x, y)) in coeffs.iter().zip(pts.iter()) {
            if m == 0 {
                continue;
            }
            let p = GlobalPoint::Affine(BigRat::from_bigint(x.clone()), BigRat::from_bigint(y.clone()));
            let term = self.zsmul_q(m, &p);
            acc = self.add_q(&acc, &term);
        }
        acc == GlobalPoint::Inf
    }
}

#[derive(Clone, Copy, Debug)]
pub struct GenWeierstrassModQ {
    pub q: u64,
    pub a1: u64,
    pub a2: u64,
    pub a3: u64,
    pub a4: u64,
    pub a6: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ModQPoint {
    Inf,
    Affine(u64, u64),
}

impl GenWeierstrassModQ {
    pub fn is_on_curve(&self, pt: ModQPoint) -> bool {
        match pt {
            ModQPoint::Inf => true,
            ModQPoint::Affine(x, y) => {
                let q = self.q;
                let y2 = mod_mul(y, y, q);
                let a1xy = mod_mul(self.a1, mod_mul(x, y, q), q);
                let a3y = mod_mul(self.a3, y, q);
                let lhs = mod_add(mod_add(y2, a1xy, q), a3y, q);
                let x2 = mod_mul(x, x, q);
                let x3 = mod_mul(x2, x, q);
                let a2x2 = mod_mul(self.a2, x2, q);
                let a4x = mod_mul(self.a4, x, q);
                let rhs = mod_add(mod_add(mod_add(x3, a2x2, q), a4x, q), self.a6, q);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: ModQPoint) -> ModQPoint {
        match pt {
            ModQPoint::Inf => ModQPoint::Inf,
            ModQPoint::Affine(x, y) => {
                let q = self.q;
                let s = mod_add(mod_add(y, mod_mul(self.a1, x, q), q), self.a3, q);
                ModQPoint::Affine(x, if s == 0 { 0 } else { q - s })
            }
        }
    }

    pub fn add(&self, p1: ModQPoint, p2: ModQPoint) -> ModQPoint {
        match (p1, p2) {
            (ModQPoint::Inf, r) | (r, ModQPoint::Inf) => r,
            (ModQPoint::Affine(x1, y1), ModQPoint::Affine(x2, y2)) => {
                let q = self.q;
                let lam = if x1 == x2 {
                    let denom = mod_add(mod_add(y1, y2, q), mod_add(mod_mul(self.a1, x1, q), self.a3, q), q);
                    if denom == 0 {
                        return ModQPoint::Inf;
                    }
                    let x1_2 = mod_mul(x1, x1, q);
                    let num = mod_sub(
                        mod_add(
                            mod_add(mod_mul(3 % q, x1_2, q), mod_mul(mod_mul(2 % q, self.a2, q), x1, q), q),
                            self.a4,
                            q,
                        ),
                        mod_mul(self.a1, y1, q),
                        q,
                    );
                    let inv = mod_inv(denom, q).expect("invertible mod prime q");
                    mod_mul(num, inv, q)
                } else {
                    let num = mod_sub(y2, y1, q);
                    let den = mod_sub(x2, x1, q);
                    let inv = mod_inv(den, q).expect("distinct x mod prime q");
                    mod_mul(num, inv, q)
                };
                let nu = mod_sub(y1, mod_mul(lam, x1, q), q);
                let x3 = mod_sub(
                    mod_sub(
                        mod_sub(mod_add(mod_mul(lam, lam, q), mod_mul(self.a1, lam, q), q), self.a2, q),
                        x1,
                        q,
                    ),
                    x2,
                    q,
                );
                let s = mod_add(
                    mod_add(mod_mul(mod_add(lam, self.a1, q), x3, q), nu, q),
                    self.a3,
                    q,
                );
                let y3 = if s == 0 { 0 } else { q - s };
                ModQPoint::Affine(x3, y3)
            }
        }
    }

    pub fn count_points(&self, leg_opt: Option<&[i8]>) -> u64 {
        let q = self.q;
        if q <= 3 {
            let mut cnt = 1u64;
            for x in 0..q {
                for y in 0..q {
                    if self.is_on_curve(ModQPoint::Affine(x, y)) {
                        cnt += 1;
                    }
                }
            }
            return cnt;
        }
        // Complete square: (2y + a1 x + a3)^2 = 4 x^3 + b2 x^2 + 2 b4 x + b6 (mod q)
        let b2 = mod_add(mod_mul(self.a1, self.a1, q), mod_mul(4 % q, self.a2, q), q);
        let b4 = mod_add(mod_mul(2 % q, self.a4, q), mod_mul(self.a1, self.a3, q), q);
        let b6 = mod_add(mod_mul(self.a3, self.a3, q), mod_mul(4 % q, self.a6, q), q);
        let two_b4 = mod_mul(2 % q, b4, q);
        let four = 4 % q;
        let owned;
        let leg = match leg_opt {
            Some(t) => t,
            None => {
                owned = legendre_table(q);
                &owned
            }
        };
        let mut sum: i64 = (q as i64) + 1;
        for x in 0..q {
            let x2 = mod_mul(x, x, q);
            let x3 = mod_mul(x2, x, q);
            let rhs = mod_add(
                mod_add(mod_mul(four, x3, q), mod_mul(b2, x2, q), q),
                mod_add(mod_mul(two_b4, x, q), b6, q),
                q,
            );
            sum += leg[rhs as usize] as i64;
        }
        sum as u64
    }
}

pub struct PrimeLegendreCache {
    pub primes: Vec<u64>,
    pub tables: Vec<Vec<i8>>,
}

impl PrimeLegendreCache {
    pub fn up_to(limit: u64) -> Self {
        let primes = primes_up_to(limit);
        let tables = primes
            .iter()
            .map(|&q| if q <= 3 { Vec::new() } else { legendre_table(q) })
            .collect();
        Self { primes, tables }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct MestreNagaoResult {
    pub bound: u64,
    pub good_primes: usize,
    pub s_mestre: f64,
    pub s_mestre_alt: f64,
    pub s_nagao: f64,
    pub max_identity_err: f64,
}

pub fn mestre_nagao_sum(
    curve: &GlobalWeierstrass,
    delta: &BigInt,
    bound: u64,
    cache: &PrimeLegendreCache,
) -> MestreNagaoResult {
    let mut s_mestre = 0.0f64;
    let mut s_mestre_alt = 0.0f64;
    let mut s_nagao = 0.0f64;
    let mut max_err = 0.0f64;
    let mut good_primes = 0usize;
    for (idx, &q) in cache.primes.iter().enumerate() {
        if q > bound {
            break;
        }
        if delta.is_divisible_by_u64(q) {
            continue;
        }
        let eq = curve.reduce_mod_q(q);
        let leg = if q <= 3 { None } else { Some(cache.tables[idx].as_slice()) };
        let n_q = eq.count_points(leg) as f64;
        let a_q = (q as f64) + 1.0 - n_q;
        let ln_q = (q as f64).ln();
        let term1 = (1.0 - ((q as f64) - 1.0) / n_q) * ln_q;
        let term2 = ((-a_q + 2.0) / n_q) * ln_q;
        max_err = max_err.max((term1 - term2).abs());
        s_mestre += term1;
        s_mestre_alt += term2;
        s_nagao += (-a_q / n_q) * ln_q;
        good_primes += 1;
    }
    MestreNagaoResult {
        bound,
        good_primes,
        s_mestre,
        s_mestre_alt,
        s_nagao,
        max_identity_err: max_err,
    }
}

// ============================================================================
// 5. Exact Column HNF Integer Linear Solver & 4-Point Xedni Curve Lifter
// ============================================================================

/// Compute exact Column Hermite Normal Form of `m` (`rows x cols`, `rows < cols`):
/// returns `(L_full, U)` where `M * U = L_full`, `U` is unimodular `cols x cols`,
/// `L_full[r][c] == 0` for all `c > r`, and `L_full[r][r] >= 0`.
pub fn column_hnf(m: &[Vec<BigInt>]) -> (Vec<Vec<BigInt>>, Vec<Vec<BigInt>>) {
    let rows = m.len();
    let cols = m[0].len();
    let mut a: Vec<Vec<BigInt>> = m.to_vec();
    let mut u: Vec<Vec<BigInt>> = (0..cols)
        .map(|i| {
            (0..cols)
                .map(|j| if i == j { BigInt::one() } else { BigInt::zero() })
                .collect()
        })
        .collect();

    for r in 0..rows {
        loop {
            // Find column j >= r with smallest positive |a[r][j]|
            let mut pivot: Option<usize> = None;
            for j in r..cols {
                if !a[r][j].is_zero() {
                    pivot = match pivot {
                        None => Some(j),
                        Some(best) => {
                            if a[r][j].cmp_abs(&a[r][best]) == Ordering::Less {
                                Some(j)
                            } else {
                                Some(best)
                            }
                        }
                    };
                }
            }
            let Some(piv) = pivot else {
                break;
            };
            if piv != r {
                for row in &mut a {
                    row.swap(r, piv);
                }
                for row in &mut u {
                    row.swap(r, piv);
                }
            }
            if a[r][r].is_neg() {
                for row in &mut a {
                    row[r] = -&row[r];
                }
                for row in &mut u {
                    row[r] = -&row[r];
                }
            }
            let mut any_nonzero = false;
            for j in (r + 1)..cols {
                if !a[r][j].is_zero() {
                    let (q, rem) = a[r][j].div_rem(&a[r][r]);
                    if !q.is_zero() {
                        for row in &mut a {
                            let delta = &q * &row[r];
                            row[j] = &row[j] - &delta;
                        }
                        for row in &mut u {
                            let delta = &q * &row[r];
                            row[j] = &row[j] - &delta;
                        }
                    }
                    if !rem.is_zero() {
                        any_nonzero = true;
                    }
                }
            }
            if !any_nonzero {
                break;
            }
        }
    }
    (a, u)
}

/// Try to solve `M u = rhs` exactly in `BigInt` (`rows < cols`).
/// Returns `Some((u0, kernel_basis_cols))` if an exact integer solution exists and `M` has full row rank.
pub fn solve_int_system_hnf(
    m: &[Vec<BigInt>],
    rhs: &[BigInt],
) -> Option<(Vec<BigInt>, Vec<Vec<BigInt>>)> {
    let rows = m.len();
    let cols = m[0].len();
    let (l, u) = column_hnf(m);
    for (r, row) in l.iter().enumerate() {
        if row[r].is_zero() {
            return None; // rank-deficient
        }
    }
    let mut y = vec![BigInt::zero(); cols];
    for r in 0..rows {
        let mut acc = rhs[r].clone();
        for c in 0..r {
            acc = &acc - &(&l[r][c] * &y[c]);
        }
        let yr = acc.div_exact(&l[r][r])?;
        y[r] = yr;
    }
    // u0 = U * y
    let mut u0 = vec![BigInt::zero(); cols];
    for i in 0..cols {
        let mut s = BigInt::zero();
        for j in 0..rows {
            if !y[j].is_zero() && !u[i][j].is_zero() {
                s = &s + &(&u[i][j] * &y[j]);
            }
        }
        u0[i] = s;
    }
    // kernel basis = columns rows..cols of U
    let mut ker = Vec::with_capacity(cols - rows);
    for k in rows..cols {
        let col: Vec<BigInt> = u.iter().map(|row| row[k].clone()).collect();
        ker.push(col);
    }
    Some((u0, ker))
}

#[derive(Clone, Debug)]
pub struct Xedni4Lift {
    pub curve: GlobalWeierstrass,
    pub delta: BigInt,
    pub lifted_pts: Vec<(BigInt, BigInt)>,
    pub shift_attempts: u32,
    pub max_coeff_log2: f64,
    pub delta_log2: f64,
}

fn vec_norm2(v: &[BigInt]) -> BigInt {
    let mut s = BigInt::zero();
    for x in v {
        s = &s + &x.sq();
    }
    s
}

fn vec_dot(a: &[BigInt], b: &[BigInt]) -> BigInt {
    let mut s = BigInt::zero();
    for (x, y) in a.iter().zip(b.iter()) {
        s = &s + &(x * y);
    }
    s
}

/// Exact zero-dep general-Weierstrass 4-point Xedni curve solver:
/// finds `(a1, a2, a3, a4, a6) in Z^5` with `E_lift(X_i, Y_i) == 0` in `Z` for all `i = 0..4`
/// AND `E_lift mod p == E(F_p)` (`a1, a2, a3 == 0 mod p`, `a4 == A mod p`, `a6 == B mod p`).
pub fn solve_xedni_4pt(
    curve: &ShortCurve,
    pts_fp: &[(u64, u64); 4],
) -> Xedni4Lift {
    let p_big = BigInt::from_u64(curve.p);
    let a_big = BigInt::from_u64(curve.a);
    let b_big = BigInt::from_u64(curve.b);

    let base_lifts: [(BigInt, BigInt); 4] = [
        (
            BigInt::from_i64(center_lift(pts_fp[0].0, curve.p)),
            BigInt::from_i64(center_lift(pts_fp[0].1, curve.p)),
        ),
        (
            BigInt::from_i64(center_lift(pts_fp[1].0, curve.p)),
            BigInt::from_i64(center_lift(pts_fp[1].1, curve.p)),
        ),
        (
            BigInt::from_i64(center_lift(pts_fp[2].0, curve.p)),
            BigInt::from_i64(center_lift(pts_fp[2].1, curve.p)),
        ),
        (
            BigInt::from_i64(center_lift(pts_fp[3].0, curve.p)),
            BigInt::from_i64(center_lift(pts_fp[3].1, curve.p)),
        ),
    ];

    // Try attempt = 0 (pure centered lifts) first, then tiny mod-p-preserving shifts across all 4 points
    // so local parity coincidences (e.g. X_2 == X_1 mod 2 && Y_2 == Y_1 mod 2) are broken immediately.
    let mut shift_rng = SplitMix64::new(0x5845_444e_4934_u64 ^ curve.p ^ pts_fp[0].0.wrapping_mul(31));
    for attempt in 0u32..400 {
        let mut lifts = base_lifts.clone();
        if attempt > 0 {
            let max_s: i64 = if attempt < 40 { 1 } else if attempt < 150 { 2 } else { 4 };
            let span = (2 * max_s + 1) as u64;
            for pt in lifts.iter_mut().skip(1) {
                let sx = (shift_rng.gen_range(span) as i64) - max_s;
                let sy = (shift_rng.gen_range(span) as i64) - max_s;
                if sx != 0 {
                    pt.0 = &pt.0 + &(&BigInt::from_i64(sx) * &p_big);
                }
                if sy != 0 {
                    pt.1 = &pt.1 + &(&BigInt::from_i64(sy) * &p_big);
                }
            }
        }

        // Exact integer residuals R_i = (X_i^3 + A X_i + B - Y_i^2) / p
        let mut r_vec = Vec::with_capacity(4);
        for (xi, yi) in &lifts {
            let rhs = &(&(&(&xi.pow_u32(3) + &(&a_big * xi)) + &b_big) - &yi.sq());
            let ri = rhs
                .div_exact(&p_big)
                .expect("point on E(F_p) implies p divides residual");
            r_vec.push(ri);
        }

        // Row i of M: [X_i Y_i, -X_i^2, Y_i, -X_i, -1]
        // Eliminate u_6 using row 0 -> 3x4 system M3 * (u1,u2,u3,u4)^T = (R_i - R_0)
        let x0y0 = &lifts[0].0 * &lifts[0].1;
        let x0_2 = lifts[0].0.sq();
        let mut m3: Vec<Vec<BigInt>> = Vec::with_capacity(3);
        let mut dr: Vec<BigInt> = Vec::with_capacity(3);
        for i in 1..4 {
            let xiyi = &lifts[i].0 * &lifts[i].1;
            let xi2 = lifts[i].0.sq();
            m3.push(vec![
                &xiyi - &x0y0,
                &x0_2 - &xi2,
                &lifts[i].1 - &lifts[0].1,
                &lifts[0].0 - &lifts[i].0,
            ]);
            dr.push(&r_vec[i] - &r_vec[0]);
        }

        let Some((u4_0, ker4)) = solve_int_system_hnf(&m3, &dr) else {
            continue;
        };
        let v4 = &ker4[0];
        let u6_0 = &(&(&(&(&x0y0 * &u4_0[0]) - &(&x0_2 * &u4_0[1]))
            + &(&lifts[0].1 * &u4_0[2]))
            - &(&lifts[0].0 * &u4_0[3]))
            - &r_vec[0];
        let v6 = &(&(&(&x0y0 * &v4[0]) - &(&x0_2 * &v4[1])) + &(&lifts[0].1 * &v4[2]))
            - &(&lifts[0].0 * &v4[3]);

        // Full a^(0) and step vector pv = p * v
        let a0 = [
            &p_big * &u4_0[0],
            &p_big * &u4_0[1],
            &p_big * &u4_0[2],
            &a_big + &(&p_big * &u4_0[3]),
            &b_big + &(&p_big * &u6_0),
        ];
        let pv = [
            &p_big * &v4[0],
            &p_big * &v4[1],
            &p_big * &v4[2],
            &p_big * &v4[3],
            &p_big * &v6,
        ];

        // 1D exact norm minimization over t in Z
        let denom = vec_norm2(&pv);
        let numer = -vec_dot(&a0, &pv);
        let t_center = numer.div_round(&denom);

        let mut best_curve: Option<(BigInt, GlobalWeierstrass, BigInt)> = None;
        for dt in [-2i64, -1, 0, 1, 2] {
            let t = &t_center + &BigInt::from_i64(dt);
            let cand_vec: [BigInt; 5] = [
                &a0[0] + &(&t * &pv[0]),
                &a0[1] + &(&t * &pv[1]),
                &a0[2] + &(&t * &pv[2]),
                &a0[3] + &(&t * &pv[3]),
                &a0[4] + &(&t * &pv[4]),
            ];
            let gw = GlobalWeierstrass {
                a1: cand_vec[0].clone(),
                a2: cand_vec[1].clone(),
                a3: cand_vec[2].clone(),
                a4: cand_vec[3].clone(),
                a6: cand_vec[4].clone(),
            };
            let delta = gw.discriminant();
            if delta.is_zero() {
                continue;
            }
            let n2 = vec_norm2(&cand_vec);
            let better = match &best_curve {
                None => true,
                Some((bn2, _, _)) => n2 < *bn2,
            };
            if better {
                best_curve = Some((n2, gw, delta));
            }
        }

        if let Some((_, gw, delta)) = best_curve {
            // Hard invariant verification
            for (xi, yi) in &lifts {
                assert!(
                    gw.eval_int(xi, yi).is_zero(),
                    "Xedni lift failed exact E_lift(X_i, Y_i) == 0 in Z"
                );
            }
            assert!(
                gw.reduces_to_short_mod_p(curve.p, curve.a, curve.b),
                "Xedni lift failed E_lift mod p == E(F_p)"
            );
            let max_coeff_log2 = gw.max_coeff_log2();
            let delta_log2 = delta.log2_abs_f64();
            return Xedni4Lift {
                curve: gw,
                delta,
                lifted_pts: lifts.to_vec(),
                shift_attempts: attempt,
                max_coeff_log2,
                delta_log2,
            };
        }
    }
    panic!("solve_xedni_4pt exhausted shift attempts");
}

// ============================================================================
// 6. Exact 5-Point General Plane-Cubic 5D LLL Lifter (Panel 3A)
// ============================================================================

#[derive(Clone, Debug)]
pub struct Xedni5LllLift {
    pub coeffs: Vec<BigInt>, // 10 coeffs: [X^3, X^2Y, XY^2, Y^3, X^2, XY, Y^2, X, Y, 1]
    pub shift_attempts: u32,
    pub max_coeff_log2: f64,
    pub unreduced_max_coeff_log2: f64,
}

fn eval_plane_cubic(coeffs: &[BigInt], x: &BigInt, y: &BigInt) -> BigInt {
    let x2 = x.sq();
    let y2 = y.sq();
    let x3 = &x2 * x;
    let y3 = &y2 * y;
    let xy = x * y;
    let monoms = [
        x3,
        &x2 * y,
        x * &y2,
        y3,
        x2,
        xy,
        y2,
        x.clone(),
        y.clone(),
        BigInt::one(),
    ];
    let mut acc = BigInt::zero();
    for (c, m) in coeffs.iter().zip(monoms.iter()) {
        acc = &acc + &(c * m);
    }
    acc
}

struct GramSchmidt {
    bstar: Vec<Vec<f64>>,
    mu: Vec<Vec<f64>>,
    bnorm: Vec<f64>,
    shift: usize,
}

/// Gram-Schmidt orthogonalization in scaled `f64` for LLL (`d x n` integer basis),
/// immune to `f64` overflow for arbitrarily large `BigInt` entries.
fn gram_schmidt_f64(basis: &[Vec<BigInt>]) -> GramSchmidt {
    let d = basis.len();
    let n = basis[0].len();
    let max_bl = basis
        .iter()
        .flat_map(|row| row.iter())
        .map(|x| x.bit_len())
        .max()
        .unwrap_or(0);
    let shift = max_bl.saturating_sub(100);
    let bf: Vec<Vec<f64>> = basis
        .iter()
        .map(|row| row.iter().map(|x| x.to_f64_scaled(shift)).collect())
        .collect();
    let mut bstar = vec![vec![0.0f64; n]; d];
    let mut mu = vec![vec![0.0f64; d]; d];
    let mut bnorm = vec![0.0f64; d];
    for i in 0..d {
        let mut v = bf[i].clone();
        for j in 0..i {
            if bnorm[j] > 1e-300 {
                let dot: f64 = bf[i].iter().zip(bstar[j].iter()).map(|(a, b)| a * b).sum();
                mu[i][j] = dot / bnorm[j];
                for t in 0..n {
                    v[t] -= mu[i][j] * bstar[j][t];
                }
            }
        }
        bnorm[i] = v.iter().map(|x| x * x).sum();
        bstar[i] = v;
    }
    GramSchmidt {
        bstar,
        mu,
        bnorm,
        shift,
    }
}

/// Exact integer LLL reduction (scaled `f64` Gram-Schmidt guidance + exact `BigInt` row updates).
pub fn lll_reduce_bigint(basis: &mut [Vec<BigInt>]) {
    let d = basis.len();
    if d <= 1 {
        return;
    }
    let delta = 0.99f64;
    let mut k = 1usize;
    let mut steps = 0usize;
    while k < d && steps < 6000 {
        steps += 1;
        let gs = gram_schmidt_f64(basis);
        let mut mu = gs.mu;
        let bnorm = gs.bnorm;
        // Size reduction
        let mut changed = false;
        for j in (0..k).rev() {
            if mu[k][j].is_finite() && mu[k][j].abs() > 0.5 {
                let q_f = mu[k][j].round();
                let q_int = BigInt::from_f64_round(q_f);
                if !q_int.is_zero() {
                    let row_j = basis[j].clone();
                    for (bk, bj) in basis[k].iter_mut().zip(row_j.iter()) {
                        let prod = &q_int * bj;
                        *bk = &*bk - &prod;
                    }
                    let mu_j = mu[j].clone();
                    for (mk, mj) in mu[k].iter_mut().zip(mu_j.iter()).take(j + 1) {
                        *mk -= q_f * mj;
                    }
                    changed = true;
                }
            }
        }
        if changed {
            continue;
        }
        // Lovasz condition
        let lhs = bnorm[k];
        let rhs = (delta - mu[k][k - 1] * mu[k][k - 1]) * bnorm[k - 1];
        if lhs < rhs {
            basis.swap(k, k - 1);
            k = k.saturating_sub(1).max(1);
        } else {
            k += 1;
        }
    }
}

/// Babai nearest-plane reduction of `target` by integer lattice `basis` (exact `BigInt` updates).
fn babai_reduce_bigint(target: &mut [BigInt], basis: &[Vec<BigInt>]) {
    let d = basis.len();
    let gs = gram_schmidt_f64(basis);
    for _pass in 0..8 {
        let mut any = false;
        for j in (0..d).rev() {
            if gs.bnorm[j] <= 1e-300 {
                continue;
            }
            let dot: f64 = target
                .iter()
                .zip(gs.bstar[j].iter())
                .map(|(a, b)| a.to_f64_scaled(gs.shift) * b)
                .sum();
            let c_f = (dot / gs.bnorm[j]).round();
            let c_int = BigInt::from_f64_round(c_f);
            if !c_int.is_zero() {
                for (tk, bj) in target.iter_mut().zip(basis[j].iter()) {
                    let prod = &c_int * bj;
                    *tk = &*tk - &prod;
                }
                any = true;
            }
        }
        if !any {
            break;
        }
    }
}

/// Exact `r = 5` LLL-reduced general plane-cubic lift:
/// `C(X, Y) = c0 X^3 + c1 X^2 Y + c2 X Y^2 + c3 Y^3 + c4 X^2 + c5 X Y + c6 Y^2 + c7 X + c8 Y + c9`
/// satisfying `C(X_i, Y_i) == 0` in `Z` for `i = 0..5` AND `C mod p == Y^2 - X^3 - A X - B`.
pub fn solve_xedni_5pt_lll(
    curve: &ShortCurve,
    pts_fp: &[(u64, u64); 5],
) -> Xedni5LllLift {
    let p_big = BigInt::from_u64(curve.p);
    let a_big = BigInt::from_u64(curve.a);
    let b_big = BigInt::from_u64(curve.b);

    let base_lifts: Vec<(BigInt, BigInt)> = pts_fp
        .iter()
        .map(|&(x, y)| {
            (
                BigInt::from_i64(center_lift(x, curve.p)),
                BigInt::from_i64(center_lift(y, curve.p)),
            )
        })
        .collect();

    let c_base = [
        BigInt::from_i64(-1),
        BigInt::zero(),
        BigInt::zero(),
        BigInt::zero(),
        BigInt::zero(),
        BigInt::zero(),
        BigInt::one(),
        -&a_big,
        BigInt::zero(),
        -&b_big,
    ];

    let mut shift_rng = SplitMix64::new(0x5845_444e_4935_u64 ^ curve.p ^ pts_fp[0].0.wrapping_mul(37));
    for attempt in 0u32..200 {
        let mut lifts = base_lifts.clone();
        if attempt > 0 {
            let max_s: i64 = if attempt < 40 { 1 } else { 2 };
            let span = (2 * max_s + 1) as u64;
            for pt in lifts.iter_mut() {
                let sx = (shift_rng.gen_range(span) as i64) - max_s;
                let sy = (shift_rng.gen_range(span) as i64) - max_s;
                if sx != 0 {
                    pt.0 = &pt.0 + &(&BigInt::from_i64(sx) * &p_big);
                }
                if sy != 0 {
                    pt.1 = &pt.1 + &(&BigInt::from_i64(sy) * &p_big);
                }
            }
        }

        let mut m5: Vec<Vec<BigInt>> = Vec::with_capacity(5);
        let mut rhs: Vec<BigInt> = Vec::with_capacity(5);
        for (xi, yi) in &lifts {
            let x2 = xi.sq();
            let y2 = yi.sq();
            let x3 = &x2 * xi;
            let y3 = &y2 * yi;
            let xy = xi * yi;
            m5.push(vec![
                x3.clone(),
                &x2 * yi,
                xi * &y2,
                y3,
                x2,
                xy,
                y2.clone(),
                xi.clone(),
                yi.clone(),
                BigInt::one(),
            ]);
            // C_base(X_i, Y_i) + p * (M5 u)_i = 0 => (M5 u)_i = -C_base(X_i, Y_i) / p = (X_i^3 + A X_i + B - Y_i^2) / p
            let r_num = &(&(&(&x3 + &(&a_big * xi)) + &b_big) - &y2);
            rhs.push(r_num.div_exact(&p_big).expect("exact div by p"));
        }

        let Some((u0, mut ker)) = solve_int_system_hnf(&m5, &rhs) else {
            continue;
        };
        let mut coeffs: Vec<BigInt> = (0..10).map(|i| &c_base[i] + &(&p_big * &u0[i])).collect();
        let unreduced_max_coeff_log2 = coeffs
            .iter()
            .filter(|c| !c.is_zero())
            .map(|c| c.log2_abs_f64())
            .fold(0.0f64, f64::max);

        // Scale kernel basis by p so lattice lives in coefficient space
        for row in &mut ker {
            for entry in row.iter_mut() {
                *entry = &p_big * &*entry;
            }
        }
        lll_reduce_bigint(&mut ker);
        babai_reduce_bigint(&mut coeffs, &ker);

        // Verify exact vanishing at all 5 points and exact mod-p reduction
        for (xi, yi) in &lifts {
            assert!(
                eval_plane_cubic(&coeffs, xi, yi).is_zero(),
                "5-pt LLL plane cubic failed exact vanishing"
            );
        }
        for i in 0..10 {
            assert_eq!(
                coeffs[i].rem_euclid_u64(curve.p),
                c_base[i].rem_euclid_u64(curve.p),
                "5-pt LLL plane cubic failed mod-p congruence"
            );
        }

        let max_coeff_log2 = coeffs
            .iter()
            .filter(|c| !c.is_zero())
            .map(|c| c.log2_abs_f64())
            .fold(0.0f64, f64::max);

        return Xedni5LllLift {
            coeffs,
            shift_attempts: attempt,
            max_coeff_log2,
            unreduced_max_coeff_log2,
        };
    }
    panic!("solve_xedni_5pt_lll exhausted shift attempts");
}

// ============================================================================
// 7. Multi-Prime Certified Z-Linear Independence & Relation Detection
// ============================================================================

/// Canonical nontrivial vectors `m in [-bound, bound]^4 \ {0}` with first nonzero entry `> 0`.
/// For `bound = 3`: `(7^4 - 1) / 2 = 1,200`. For `bound = 4`: `(9^4 - 1) / 2 = 3,280`.
pub fn canonical_relation_vectors(bound: i64) -> Vec<[i64; 4]> {
    let mut vecs = Vec::new();
    for m0 in -bound..=bound {
        for m1 in -bound..=bound {
            for m2 in -bound..=bound {
                for m3 in -bound..=bound {
                    let v = [m0, m1, m2, m3];
                    let first_nz = v.iter().copied().find(|&c| c != 0);
                    if let Some(c) = first_nz {
                        if c > 0 {
                            vecs.push(v);
                        }
                    }
                }
            }
        }
    }
    vecs
}

#[derive(Clone, Debug)]
pub struct MultiPrimeRelationReport {
    pub good_primes: Vec<u64>,
    pub total_candidates: usize,
    pub survivors_after_prime: Vec<usize>,
    pub exact_q_relations: Vec<[i64; 4]>,
    pub ops_mod_q: u64,
}

fn select_good_aux_primes(delta: &BigInt, exclude_p: u64, min_q: u64, count: usize) -> Vec<u64> {
    let mut out = Vec::with_capacity(count);
    let mut q = min_q | 1;
    while out.len() < count {
        if q != exclude_p && is_prime_u64(q) && !delta.is_divisible_by_u64(q) {
            out.push(q);
        }
        q += 2;
    }
    out
}

/// Fast meet-in-the-middle check mod `q` for all `m` in `candidates` (with `|m_i| <= bound`).
fn filter_relations_mod_q(
    curve: &GlobalWeierstrass,
    lifted_pts: &[(BigInt, BigInt)],
    q: u64,
    bound: i64,
    candidates: &[[i64; 4]],
) -> (Vec<[i64; 4]>, u64) {
    let eq = curve.reduce_mod_q(q);
    let mut ops = 0u64;
    let span = (2 * bound + 1) as usize;

    // Precompute multiples [m]P_i for m in -bound..=bound
    let mut mults = vec![vec![ModQPoint::Inf; span]; 4];
    for i in 0..4 {
        let p_q = ModQPoint::Affine(
            lifted_pts[i].0.rem_euclid_u64(q),
            lifted_pts[i].1.rem_euclid_u64(q),
        );
        assert!(eq.is_on_curve(p_q), "reduced lifted point not on E(F_q)");
        let zero_idx = bound as usize;
        mults[i][zero_idx] = ModQPoint::Inf;
        let mut acc = ModQPoint::Inf;
        for step in 1..=(bound as usize) {
            acc = eq.add(acc, p_q);
            ops += 1;
            mults[i][zero_idx + step] = acc;
            mults[i][zero_idx - step] = eq.neg(acc);
        }
    }

    // Precompute 2D tables S12(m0, m1) and -S34(m2, m3)
    let mut s12 = vec![ModQPoint::Inf; span * span];
    let mut neg_s34 = vec![ModQPoint::Inf; span * span];
    for a in 0..span {
        for b in 0..span {
            s12[a * span + b] = eq.add(mults[0][a], mults[1][b]);
            let s34 = eq.add(mults[2][a], mults[3][b]);
            neg_s34[a * span + b] = eq.neg(s34);
            ops += 2;
        }
    }

    let mut survivors = Vec::new();
    for &m in candidates {
        let i0 = (m[0] + bound) as usize;
        let i1 = (m[1] + bound) as usize;
        let i2 = (m[2] + bound) as usize;
        let i3 = (m[3] + bound) as usize;
        if s12[i0 * span + i1] == neg_s34[i2 * span + i3] {
            survivors.push(m);
        }
    }
    (survivors, ops)
}

pub fn detect_relations_multiprime(
    lift: &Xedni4Lift,
    exclude_p: u64,
    min_q: u64,
    num_primes: usize,
    bound: i64,
    all_candidates: &[[i64; 4]],
) -> MultiPrimeRelationReport {
    let good_primes = select_good_aux_primes(&lift.delta, exclude_p, min_q, num_primes);
    let mut current: Vec<[i64; 4]> = all_candidates.to_vec();
    let mut survivors_after_prime = Vec::with_capacity(num_primes);
    let mut total_ops = 0u64;

    for &q in &good_primes {
        if current.is_empty() {
            survivors_after_prime.push(0);
            continue;
        }
        let (next, ops) = filter_relations_mod_q(&lift.curve, &lift.lifted_pts, q, bound, &current);
        total_ops += ops;
        survivors_after_prime.push(next.len());
        current = next;
    }

    // Exact verification in E_lift(Q) for any survivor across all 8 good primes
    let mut exact_q_relations = Vec::new();
    for m in current {
        if lift.curve.verify_lincomb_zero_q(&m, &lift.lifted_pts) {
            exact_q_relations.push(m);
        }
    }

    MultiPrimeRelationReport {
        good_primes,
        total_candidates: all_candidates.len(),
        survivors_after_prime,
        exact_q_relations,
        ops_mod_q: total_ops,
    }
}

/// Recover discrete log `k mod N` from a verified Mordell-Weil relation `sum m_i P_i = O`
/// where `P_i = [u_i]G + [v_i]Q`.
pub fn recover_dlog_from_relation(
    curve: &ShortCurve,
    q_pt: ShortPoint,
    uv: &[(u64, u64); 4],
    m: &[i64; 4],
) -> Option<u64> {
    let n = curve.order as i128;
    let mut su: i128 = 0;
    let mut sv: i128 = 0;
    for i in 0..4 {
        su = (su + (m[i] as i128) * (uv[i].0 as i128)).rem_euclid(n);
        sv = (sv + (m[i] as i128) * (uv[i].1 as i128)).rem_euclid(n);
    }
    let sv_u = sv as u64;
    if sv_u == 0 {
        return None;
    }
    let inv_sv = mod_inv(sv_u, curve.order)?;
    let neg_su = if su == 0 { 0 } else { curve.order - (su as u64) };
    let k_rec = mod_mul(neg_su, inv_sv, curve.order);
    let mut ops = FieldOps::default();
    if curve.scalar_mul(k_rec, curve.g, &mut ops) == q_pt {
        Some(k_rec)
    } else {
        None
    }
}

// ============================================================================
// 8. Teske W = 16 Negation Pollard Rho (O(1) RAM, 100% Verified)
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct RhoResult {
    pub k_rec: u64,
    pub verified: bool,
    pub steps: u64,
    pub restarts: u32,
    pub ops: FieldOps,
    pub peak_bytes: usize,
}

pub fn pollard_rho_w16_neg(curve: &ShortCurve, q_pt: ShortPoint, seed: u64) -> RhoResult {
    const W: usize = 16;
    let n = curve.order;
    let mut rng = SplitMix64::new(seed);
    let mut total_ops = FieldOps::default();
    let mut total_steps = 0u64;

    // Peak working-set bytes: 16 step points + 16 alpha + 16 beta + tortoise/hare states
    let peak_bytes = W * (std::mem::size_of::<ShortPoint>() + 16) + 2 * (std::mem::size_of::<ShortPoint>() + 16);

    for restart in 0u32..64 {
        let mut step_pts = [ShortPoint::Inf; W];
        let mut step_a = [0u64; W];
        let mut step_b = [0u64; W];
        // Precompute 2^k G and 2^k Q for k = 0..6 (12 doublings) to build 16 independent
        // Teske step points S_j = [a_j]G + [b_j]Q cleanly in O(W) EC ops.
        let mut g_pows = [ShortPoint::Inf; 6];
        let mut q_pows = [ShortPoint::Inf; 6];
        g_pows[0] = curve.g;
        q_pows[0] = q_pt;
        for k in 1..6 {
            g_pows[k] = curve.add(g_pows[k - 1], g_pows[k - 1], &mut total_ops);
            q_pows[k] = curve.add(q_pows[k - 1], q_pows[k - 1], &mut total_ops);
        }
        for j in 0..W {
            let a = 1 + rng.gen_range(63);
            let b = 1 + rng.gen_range(63);
            step_a[j] = a;
            step_b[j] = b;
            let mut acc = ShortPoint::Inf;
            for k in 0..6 {
                if ((a >> k) & 1) == 1 {
                    acc = curve.add(acc, g_pows[k], &mut total_ops);
                }
                if ((b >> k) & 1) == 1 {
                    acc = curve.add(acc, q_pows[k], &mut total_ops);
                }
            }
            step_pts[j] = acc;
        }

        let hash_idx = |pt: ShortPoint| -> usize {
            match pt {
                ShortPoint::Inf => 0,
                ShortPoint::Affine(x, y) => {
                    let h = x
                        .wrapping_mul(0x9e3779b97f4a7c15)
                        ^ y.wrapping_mul(0xbf58476d1ce4e5b9);
                    ((h >> 60) as usize) & (W - 1)
                }
            }
        };

        // Cycle-free Teske W = 16 adding walk; negation map is exploited at collision time
        // by matching on x-coordinate (x(T) == x(H) => T == +H or T == -H), eliminating
        // fruitless negation 2-cycles completely.
        let step_fn = |pt: ShortPoint, a: u64, b: u64, ops: &mut FieldOps| -> (ShortPoint, u64, u64) {
            let idx = hash_idx(pt);
            let next_pt = curve.add(pt, step_pts[idx], ops);
            let next_a = mod_add(a, step_a[idx], n);
            let next_b = mod_add(b, step_b[idx], n);
            (next_pt, next_a, next_b)
        };

        let same_x = |p1: ShortPoint, p2: ShortPoint| -> bool {
            match (p1, p2) {
                (ShortPoint::Inf, ShortPoint::Inf) => true,
                (ShortPoint::Affine(x1, _), ShortPoint::Affine(x2, _)) => x1 == x2,
                _ => false,
            }
        };

        let a0 = 1 + rng.gen_range(n - 1);
        let b0 = 1 + rng.gen_range(n - 1);
        let p0 = curve.add(
            curve.scalar_mul(a0, curve.g, &mut total_ops),
            curve.scalar_mul(b0, q_pt, &mut total_ops),
            &mut total_ops,
        );
        let (mut tx, mut ta, mut tb) = (p0, a0, b0);
        let (mut hx, mut ha, mut hb) = (tx, ta, tb);

        // Brent's cycle detection matching modulo negation (x(T) == x(H))
        let mut power = 1u64;
        let mut lam = 1u64;
        let (nx, na, nb) = step_fn(hx, ha, hb, &mut total_ops);
        hx = nx;
        ha = na;
        hb = nb;
        total_steps += 1;

        let max_steps = 40 * ((n as f64).sqrt().ceil() as u64 + 32);
        let mut local_steps = 1u64;
        while !same_x(tx, hx) && local_steps < max_steps {
            if power == lam {
                tx = hx;
                ta = ha;
                tb = hb;
                power <<= 1;
                lam = 0;
            }
            let (nx, na, nb) = step_fn(hx, ha, hb, &mut total_ops);
            hx = nx;
            ha = na;
            hb = nb;
            lam += 1;
            local_steps += 1;
            total_steps += 1;
        }
        if same_x(tx, hx) {
            // Check both T == +H and T == -H
            let db = mod_sub(tb, hb, n);
            let da = mod_sub(ha, ta, n);
            if db != 0 {
                if let Some(inv_db) = mod_inv(db, n) {
                    let k_cand = mod_mul(da, inv_db, n);
                    let mut vops = FieldOps::default();
                    if curve.scalar_mul(k_cand, curve.g, &mut vops) == q_pt {
                        return RhoResult {
                            k_rec: k_cand,
                            verified: true,
                            steps: total_steps,
                            restarts: restart,
                            ops: total_ops,
                            peak_bytes,
                        };
                    }
                }
            }
            let db2 = mod_add(tb, hb, n);
            let da2 = mod_sub(0, mod_add(ta, ha, n), n);
            if db2 != 0 {
                if let Some(inv_db2) = mod_inv(db2, n) {
                    let k_cand = mod_mul(da2, inv_db2, n);
                    let mut vops = FieldOps::default();
                    if curve.scalar_mul(k_cand, curve.g, &mut vops) == q_pt {
                        return RhoResult {
                            k_rec: k_cand,
                            verified: true,
                            steps: total_steps,
                            restarts: restart,
                            ops: total_ops,
                            peak_bytes,
                        };
                    }
                }
            }
        }
    }

    RhoResult {
        k_rec: 0,
        verified: false,
        steps: total_steps,
        restarts: 64,
        ops: total_ops,
        peak_bytes,
    }
}

// ============================================================================
// 9. Exact OLS Linear Regression with 95% Confidence Interval
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
    pub n: usize,
}

fn t_crit_95(df: usize) -> f64 {
    match df {
        1..=5 => 2.5706,
        6..=10 => 2.2281,
        11..=15 => 2.1314,
        16..=20 => 2.0860,
        21..=25 => 2.0595,
        26 => 2.0555,
        27..=35 => 2.0423,
        36..=100 => 1.9840,
        _ => 1.9600,
    }
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert!(n >= 3 && n == ys.len());
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
    let mut sxx = 0.0f64;
    let mut sxy = 0.0f64;
    let mut syy = 0.0f64;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0f64;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let err = y - (intercept + slope * x);
        sse += err * err;
    }
    let r2 = if syy > 1e-18 { 1.0 - sse / syy } else { 1.0 };
    let df = n - 2;
    let se = if sxx > 0.0 && df > 0 {
        ((sse / (df as f64)) / sxx).sqrt()
    } else {
        0.0
    };
    let half = t_crit_95(df) * se;
    OlsFit {
        slope,
        intercept,
        r2,
        ci95_lo: slope - half,
        ci95_hi: slope + half,
        n,
    }
}

// ============================================================================
// 10. LMFDB Calibration Curves (Panel 2)
// ============================================================================

pub fn lmfdb_calibration_curves() -> Vec<(&'static str, u32, GlobalWeierstrass, i64)> {
    vec![
        ("11a1", 0, GlobalWeierstrass::from_i64(0, -1, 1, -10, -20), -161051),
        ("37a1", 1, GlobalWeierstrass::from_i64(0, 0, 1, -1, 0), 37),
        ("389a1", 2, GlobalWeierstrass::from_i64(0, 1, 1, -2, 0), 389),
        ("5077a1", 3, GlobalWeierstrass::from_i64(0, 0, 1, -7, 6), 5077),
    ]
}

// ============================================================================
// 11. Unit Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_bigint_arithmetic_and_div_rem() {
        let a = BigInt::from_i128(-12345678901234567890123456789i128);
        let b = BigInt::from_i128(9876543210987654321i128);
        let (q, r) = a.div_rem(&b);
        assert_eq!(&(&q * &b) + &r, a);
        assert!(r.cmp_abs(&b) == Ordering::Less);
        assert_eq!(BigInt::gcd(&BigInt::from_i64(1071), &BigInt::from_i64(462)), BigInt::from_i64(21));
        assert_eq!(BigInt::from_i64(-17).rem_euclid_u64(5), 3);
    }

    #[test]
    fn test_lmfdb_discriminants_and_mestre_nagao_monotonic() {
        let cache = PrimeLegendreCache::up_to(500);
        let curves = lmfdb_calibration_curves();
        for (label, _rank, gw, expected_delta) in &curves {
            let d = gw.discriminant();
            assert_eq!(d, BigInt::from_i64(*expected_delta), "discriminant mismatch for {label}");
        }
        for bound in [100u64, 250, 500] {
            let vals: Vec<f64> = curves
                .iter()
                .map(|(_, _, gw, _)| {
                    let d = gw.discriminant();
                    let res = mestre_nagao_sum(gw, &d, bound, &cache);
                    assert!(res.max_identity_err < 1e-12);
                    res.s_mestre
                })
                .collect();
            assert!(
                vals[0] < vals[1] && vals[1] < vals[2] && vals[2] < vals[3],
                "Mestre-Nagao ordering failed at B={bound}: {vals:?}"
            );
        }
    }

    #[test]
    fn test_37a1_short_planted_xedni_recovery() {
        let curves = sample_planted_37a1_curves(&[12, 14, 16], 202612258921);
        let cands = canonical_relation_vectors(3);
        assert_eq!(cands.len(), 1200);
        let mut rng = SplitMix64::new(202612258922);
        for curve in curves {
            let k_secret = 2 + rng.gen_range(curve.order - 3);
            let mut ops = FieldOps::default();
            let q_pt = curve.scalar_mul(k_secret, curve.g, &mut ops);
            // Planted points: P1=(0,4)=[1]G, P2=(4,4)=[2]G, P3=(-4,4)=[-3]G, P4=(8,20)=[-4]G
            let planted_c: [i64; 4] = [1, 2, -3, -4];
            let pts_fp = [
                (0u64, 4u64),
                (4u64, 4u64),
                (curve.p - 4, 4u64),
                (8u64, 20u64),
            ];
            let mut uv = [(0u64, 0u64); 4];
            for i in 0..4 {
                let v = 1 + rng.gen_range(curve.order - 1);
                let c_mod = (planted_c[i] as i128).rem_euclid(curve.order as i128) as u64;
                let u = mod_sub(c_mod, mod_mul(v, k_secret, curve.order), curve.order);
                uv[i] = (u, v);
                let check = curve.add(
                    curve.scalar_mul(u, curve.g, &mut ops),
                    curve.scalar_mul(v, q_pt, &mut ops),
                    &mut ops,
                );
                assert_eq!(check, ShortPoint::Affine(pts_fp[i].0, pts_fp[i].1));
            }
            let lift = solve_xedni_4pt(&curve, &pts_fp);
            assert_eq!(lift.curve.a1, BigInt::zero());
            assert_eq!(lift.curve.a4, BigInt::from_i64(-16));
            assert_eq!(lift.curve.a6, BigInt::from_i64(16));
            let rel = detect_relations_multiprime(&lift, curve.p, 101, 8, 3, &cands);
            assert!(!rel.exact_q_relations.is_empty());
            let mut recovered = None;
            for m in &rel.exact_q_relations {
                if let Some(k_rec) = recover_dlog_from_relation(&curve, q_pt, &uv, m) {
                    recovered = Some(k_rec);
                    break;
                }
            }
            assert_eq!(recovered, Some(k_secret));
        }
    }

    #[test]
    fn test_cold_xedni_4pt_and_5pt_lll_and_rho() {
        let curves = sample_cold_prime_order_curves(&[12, 13], 202612258911);
        let mut rng = SplitMix64::new(99991);
        let cands = canonical_relation_vectors(3);
        for curve in &curves {
            let k_secret = 2 + rng.gen_range(curve.order - 3);
            let mut ops = FieldOps::default();
            let q_pt = curve.scalar_mul(k_secret, curve.g, &mut ops);
            // Rho test
            let rho = pollard_rho_w16_neg(curve, q_pt, 12345 + curve.p);
            assert!(rho.verified && rho.k_rec == k_secret);
            assert!(rho.peak_bytes < 2048);

            // Pick 5 distinct points
            let mut pts = Vec::new();
            while pts.len() < 5 {
                let s = 2 + rng.gen_range(curve.order - 3);
                if let ShortPoint::Affine(x, y) = curve.scalar_mul(s, curve.g, &mut ops) {
                    if !pts.iter().any(|&(px, _)| px == x) {
                        pts.push((x, y));
                    }
                }
            }
            let lift4 = solve_xedni_4pt(curve, &[pts[0], pts[1], pts[2], pts[3]]);
            assert!(lift4.delta_log2 / (curve.p as f64).log2() > 4.0);
            let rel = detect_relations_multiprime(&lift4, curve.p, 101, 8, 3, &cands);
            assert!(rel.exact_q_relations.is_empty());

            let lift5 = solve_xedni_5pt_lll(curve, &[pts[0], pts[1], pts[2], pts[3], pts[4]]);
            assert!(lift5.max_coeff_log2 <= lift5.unreduced_max_coeff_log2 + 1.0);
        }
    }

    #[test]
    fn test_weierstrass_weight12_scaling() {
        let gw = GlobalWeierstrass::from_i64(1, -2, 3, -5, 7);
        let d0 = gw.discriminant();
        let u = BigInt::from_i64(3);
        let scaled = GlobalWeierstrass {
            a1: &u * &gw.a1,
            a2: &u.pow_u32(2) * &gw.a2,
            a3: &u.pow_u32(3) * &gw.a3,
            a4: &u.pow_u32(4) * &gw.a4,
            a6: &u.pow_u32(6) * &gw.a6,
        };
        assert_eq!(scaled.discriminant(), &u.pow_u32(12) * &d0);
    }
}
