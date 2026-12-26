use std::cmp::Ordering;
use std::ops::{Add, Mul, Neg, Sub};

/// Exact signed arbitrary-precision integer (little-endian base 2^64 limbs).
/// Zero external dependencies, `#![forbid(unsafe_code)]`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BigInt {
    pub neg: bool,
    pub limbs: Vec<u64>,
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
            Self::zero()
        } else {
            Self {
                neg: false,
                limbs: vec![v],
            }
        }
    }

    pub fn from_i64(v: i64) -> Self {
        if v == 0 {
            Self::zero()
        } else if v < 0 {
            Self {
                neg: true,
                limbs: vec![v.unsigned_abs()],
            }
        } else {
            Self {
                neg: false,
                limbs: vec![v as u64],
            }
        }
    }

    pub fn from_u128(v: u128) -> Self {
        if v == 0 {
            Self::zero()
        } else {
            let lo = v as u64;
            let hi = (v >> 64) as u64;
            let limbs = if hi == 0 { vec![lo] } else { vec![lo, hi] };
            Self { neg: false, limbs }
        }
    }

    pub fn from_i128(v: i128) -> Self {
        if v == 0 {
            Self::zero()
        } else {
            let mag = v.unsigned_abs();
            let mut res = Self::from_u128(mag);
            res.neg = v < 0;
            res
        }
    }

    pub fn is_zero(&self) -> bool {
        self.limbs.is_empty()
    }

    pub fn is_neg(&self) -> bool {
        self.neg && !self.limbs.is_empty()
    }

    fn normalize(&mut self) {
        while self.limbs.last() == Some(&0) {
            self.limbs.pop();
        }
        if self.limbs.is_empty() {
            self.neg = false;
        }
    }

    pub fn bit_len(&self) -> usize {
        if let Some(&top) = self.limbs.last() {
            (self.limbs.len() - 1) * 64 + (64 - top.leading_zeros() as usize)
        } else {
            0
        }
    }

    pub fn abs(&self) -> Self {
        Self {
            neg: false,
            limbs: self.limbs.clone(),
        }
    }

    pub fn cmp_abs(a: &[u64], b: &[u64]) -> Ordering {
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

    fn add_abs(a: &[u64], b: &[u64]) -> Vec<u64> {
        let n = a.len().max(b.len());
        let mut out = Vec::with_capacity(n + 1);
        let mut carry: u128 = 0;
        for i in 0..n {
            let av = *a.get(i).unwrap_or(&0) as u128;
            let bv = *b.get(i).unwrap_or(&0) as u128;
            let s = av + bv + carry;
            out.push(s as u64);
            carry = s >> 64;
        }
        if carry != 0 {
            out.push(carry as u64);
        }
        out
    }

    /// Assumes a >= b.
    fn sub_abs(a: &[u64], b: &[u64]) -> Vec<u64> {
        let mut out = Vec::with_capacity(a.len());
        let mut borrow: i128 = 0;
        for (i, &a_limb) in a.iter().enumerate() {
            let av = a_limb as i128;
            let bv = *b.get(i).unwrap_or(&0) as i128;
            let mut d = av - bv - borrow;
            if d < 0 {
                d += 1_i128 << 64;
                borrow = 1;
            } else {
                borrow = 0;
            }
            out.push(d as u64);
        }
        while out.last() == Some(&0) {
            out.pop();
        }
        out
    }

    fn mul_abs(a: &[u64], b: &[u64]) -> Vec<u64> {
        if a.is_empty() || b.is_empty() {
            return Vec::new();
        }
        let mut out = vec![0u64; a.len() + b.len()];
        for (i, &av) in a.iter().enumerate() {
            let mut carry: u128 = 0;
            let av128 = av as u128;
            for (j, &bv) in b.iter().enumerate() {
                let prod = av128 * (bv as u128) + (out[i + j] as u128) + carry;
                out[i + j] = prod as u64;
                carry = prod >> 64;
            }
            out[i + b.len()] = carry as u64;
        }
        while out.last() == Some(&0) {
            out.pop();
        }
        out
    }

    pub fn pow_u32(&self, mut exp: u32) -> Self {
        let mut base = self.clone();
        let mut res = Self::one();
        while exp > 0 {
            if exp & 1 == 1 {
                res = &res * &base;
            }
            exp >>= 1;
            if exp > 0 {
                base = &base * &base;
            }
        }
        res
    }

    /// Exact division of `self` by a positive `BigInt` when divisible, or `div_rem_u64` for small divisors.
    pub fn div_exact_u64(&self, d: u64) -> Self {
        assert!(d != 0);
        if self.is_zero() {
            return Self::zero();
        }
        let mut q = vec![0u64; self.limbs.len()];
        let mut rem: u128 = 0;
        let d128 = d as u128;
        for i in (0..self.limbs.len()).rev() {
            let cur = (rem << 64) | (self.limbs[i] as u128);
            q[i] = (cur / d128) as u64;
            rem = cur % d128;
        }
        assert_eq!(rem, 0, "div_exact_u64 remainder was non-zero");
        let mut res = Self {
            neg: self.neg,
            limbs: q,
        };
        res.normalize();
        res
    }

    /// Euclidean remainder modulo a positive `u64` `m` (returns value in `[0, m-1]`).
    pub fn rem_euclid_u64(&self, m: u64) -> u64 {
        assert!(m != 0);
        if self.is_zero() {
            return 0;
        }
        let m128 = m as u128;
        let mut rem: u128 = 0;
        for &limb in self.limbs.iter().rev() {
            let cur = (rem << 64) | (limb as u128);
            rem = cur % m128;
        }
        let r = rem as u64;
        if self.neg && r != 0 {
            m - r
        } else {
            r
        }
    }

    /// Exact division by `BigInt` (requires exact divisibility by positive `divisor`).
    /// Implemented via binary long division for guaranteed exactness on arbitrary limbs.
    pub fn div_exact(&self, divisor: &Self) -> Self {
        assert!(!divisor.is_zero() && !divisor.neg);
        if self.is_zero() {
            return Self::zero();
        }
        if divisor.limbs.len() == 1 {
            return self.div_exact_u64(divisor.limbs[0]);
        }
        let nbits = self.bit_len();
        let dbits = divisor.bit_len();
        assert!(nbits >= dbits, "div_exact: dividend smaller than divisor");
        let mut rem = self.abs();
        let mut q = Self::zero();
        for shift in (0..=(nbits - dbits)).rev() {
            let shifted = divisor.shl_bits(shift);
            if rem >= shifted {
                rem = &rem - &shifted;
                q.set_bit(shift);
            }
        }
        assert!(rem.is_zero(), "div_exact: non-zero remainder");
        q.neg = self.neg;
        q.normalize();
        q
    }

    pub fn shl_bits(&self, bits: usize) -> Self {
        if self.is_zero() || bits == 0 {
            return self.clone();
        }
        let word_shift = bits / 64;
        let bit_shift = bits % 64;
        let mut out = vec![0u64; word_shift + self.limbs.len() + 1];
        if bit_shift == 0 {
            for (i, &w) in self.limbs.iter().enumerate() {
                out[word_shift + i] = w;
            }
        } else {
            let mut carry = 0u64;
            for (i, &w) in self.limbs.iter().enumerate() {
                out[word_shift + i] = (w << bit_shift) | carry;
                carry = w >> (64 - bit_shift);
            }
            out[word_shift + self.limbs.len()] = carry;
        }
        let mut res = Self {
            neg: self.neg,
            limbs: out,
        };
        res.normalize();
        res
    }

    fn set_bit(&mut self, bit: usize) {
        let word = bit / 64;
        let off = bit % 64;
        if self.limbs.len() <= word {
            self.limbs.resize(word + 1, 0);
        }
        self.limbs[word] |= 1u64 << off;
    }

    /// Convert to `f64` multiplied by `2^(-shift_bits)` with top-128-bit precision and zero overflow.
    pub fn to_f64_shifted(&self, shift_bits: i32) -> f64 {
        if self.is_zero() {
            return 0.0;
        }
        let len = self.limbs.len();
        let val: f64;
        let exp: i32;
        if len == 1 {
            val = self.limbs[0] as f64;
            exp = -shift_bits;
        } else if len == 2 {
            val = (self.limbs[1] as f64) * 18446744073709551616.0 + (self.limbs[0] as f64);
            exp = -shift_bits;
        } else {
            let top = self.limbs[len - 1] as f64;
            let mid = self.limbs[len - 2] as f64;
            let low = self.limbs[len - 3] as f64;
            val = top * 340282366920938463463374607431768211456.0
                + mid * 18446744073709551616.0
                + low;
            exp = ((len - 3) as i32) * 64 - shift_bits;
        }
        // Apply 2^exp safely via ldexp-style scaling
        let scaled = ldexp_f64(val, exp);
        if self.neg { -scaled } else { scaled }
    }

    pub fn to_f64(&self) -> f64 {
        self.to_f64_shifted(0)
    }

    /// Exact conversion of a finite integer-valued `f64` (already rounded) into `BigInt`.
    pub fn from_rounded_f64(x: f64) -> Self {
        let xr = x.round();
        if xr == 0.0 || !xr.is_finite() {
            return Self::zero();
        }
        let neg = xr < 0.0;
        let bits = xr.abs().to_bits();
        let exp_biased = ((bits >> 52) & 0x7ff) as i32;
        let frac = bits & ((1u64 << 52) - 1);
        let mantissa = (1u64 << 52) | frac;
        let shift = exp_biased - 1023 - 52;
        let mut res = if shift >= 0 {
            Self::from_u64(mantissa).shl_bits(shift as usize)
        } else {
            let rshift = (-shift) as u32;
            if rshift >= 64 {
                Self::zero()
            } else {
                Self::from_u64(mantissa >> rshift)
            }
        };
        if !res.is_zero() {
            res.neg = neg;
        }
        res
    }

    pub fn to_i128_opt(&self) -> Option<i128> {
        if self.is_zero() {
            return Some(0);
        }
        if self.limbs.len() > 2 {
            return None;
        }
        let mag = if self.limbs.len() == 1 {
            self.limbs[0] as u128
        } else {
            (self.limbs[0] as u128) | ((self.limbs[1] as u128) << 64)
        };
        if self.neg {
            if mag <= (1u128 << 127) {
                Some(mag.wrapping_neg() as i128)
            } else {
                None
            }
        } else if mag < (1u128 << 127) {
            Some(mag as i128)
        } else {
            None
        }
    }

    /// Fast helper: `|a| += q * |b|` in place.
    fn add_mul_u64_abs(a: &mut Vec<u64>, b: &[u64], q: u64) {
        if b.is_empty() || q == 0 {
            return;
        }
        let q128 = q as u128;
        if a.len() < b.len() {
            a.resize(b.len(), 0);
        }
        let mut carry: u128 = 0;
        for (i, &bl) in b.iter().enumerate() {
            let s = (a[i] as u128) + (bl as u128) * q128 + carry;
            a[i] = s as u64;
            carry = s >> 64;
        }
        let mut idx = b.len();
        while carry != 0 {
            if idx == a.len() {
                a.push(carry as u64);
                break;
            }
            let s = (a[idx] as u128) + carry;
            a[idx] = s as u64;
            carry = s >> 64;
            idx += 1;
        }
    }

    /// Exact `self -= q * other` in place with zero-allocation fast path for 64-bit `q`.
    pub fn sub_mul_assign(&mut self, q: &Self, other: &Self) {
        if q.is_zero() || other.is_zero() {
            return;
        }
        if q.limbs.len() == 1 {
            let qv = q.limbs[0];
            // We are adding `(-q) * other`, whose sign is `!(q.neg ^ other.neg)` if q>0,
            // wait: sign of `-(q * other)` is `!(q.neg ^ other.neg)`.
            let add_neg = !(q.neg ^ other.neg);
            if self.is_zero() {
                self.limbs.clear();
                Self::add_mul_u64_abs(&mut self.limbs, &other.limbs, qv);
                self.neg = add_neg;
                self.normalize();
                return;
            }
            if self.neg == add_neg {
                Self::add_mul_u64_abs(&mut self.limbs, &other.limbs, qv);
                self.normalize();
                return;
            }
            // Opposite signs: compute `q * |other|` into a small stack/vec buffer
            let mut prod = Vec::with_capacity(other.limbs.len() + 1);
            Self::add_mul_u64_abs(&mut prod, &other.limbs, qv);
            match Self::cmp_abs(&self.limbs, &prod) {
                Ordering::Equal => {
                    self.limbs.clear();
                    self.neg = false;
                }
                Ordering::Greater => {
                    self.limbs = Self::sub_abs(&self.limbs, &prod);
                    self.normalize();
                }
                Ordering::Less => {
                    self.limbs = Self::sub_abs(&prod, &self.limbs);
                    self.neg = add_neg;
                    self.normalize();
                }
            }
            return;
        }
        let prod = q * other;
        *self = &*self - &prod;
    }

    /// Compute `log2(|self|)` for positive non-zero `BigInt`.
    pub fn log2_abs(&self) -> f64 {
        let bl = self.bit_len();
        if bl == 0 {
            return f64::NEG_INFINITY;
        }
        let shift = bl as i32 - 53;
        let m = self.abs().to_f64_shifted(shift);
        m.log2() + (shift as f64)
    }
}

fn ldexp_f64(mut val: f64, mut exp: i32) -> f64 {
    while exp > 1000 {
        val *= f64::from_bits((1023u64 + 1000) << 52);
        exp -= 1000;
    }
    while exp < -1000 {
        val *= f64::from_bits((1023u64 - 1000) << 52);
        exp += 1000;
    }
    if exp != 0 {
        let scale = f64::from_bits(((1023 + exp) as u64) << 52);
        val *= scale;
    }
    val
}

impl Ord for BigInt {
    fn cmp(&self, other: &Self) -> Ordering {
        match (self.is_neg(), other.is_neg()) {
            (true, false) => Ordering::Less,
            (false, true) => Ordering::Greater,
            (false, false) => Self::cmp_abs(&self.limbs, &other.limbs),
            (true, true) => Self::cmp_abs(&other.limbs, &self.limbs),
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

impl Add for &BigInt {
    type Output = BigInt;
    fn add(self, rhs: &BigInt) -> BigInt {
        if self.is_zero() {
            return rhs.clone();
        }
        if rhs.is_zero() {
            return self.clone();
        }
        if self.neg == rhs.neg {
            let mut res = BigInt {
                neg: self.neg,
                limbs: BigInt::add_abs(&self.limbs, &rhs.limbs),
            };
            res.normalize();
            res
        } else {
            match BigInt::cmp_abs(&self.limbs, &rhs.limbs) {
                Ordering::Equal => BigInt::zero(),
                Ordering::Greater => {
                    let mut res = BigInt {
                        neg: self.neg,
                        limbs: BigInt::sub_abs(&self.limbs, &rhs.limbs),
                    };
                    res.normalize();
                    res
                }
                Ordering::Less => {
                    let mut res = BigInt {
                        neg: rhs.neg,
                        limbs: BigInt::sub_abs(&rhs.limbs, &self.limbs),
                    };
                    res.normalize();
                    res
                }
            }
        }
    }
}

impl Sub for &BigInt {
    type Output = BigInt;
    fn sub(self, rhs: &BigInt) -> BigInt {
        let neg_rhs = -rhs;
        self + &neg_rhs
    }
}

impl Mul for &BigInt {
    type Output = BigInt;
    fn mul(self, rhs: &BigInt) -> BigInt {
        if self.is_zero() || rhs.is_zero() {
            return BigInt::zero();
        }
        let mut res = BigInt {
            neg: self.neg ^ rhs.neg,
            limbs: BigInt::mul_abs(&self.limbs, &rhs.limbs),
        };
        res.normalize();
        res
    }
}
