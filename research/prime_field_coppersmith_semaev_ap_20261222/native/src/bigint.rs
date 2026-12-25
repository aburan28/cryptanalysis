//! Zero-dependency signed arbitrary-precision integers and rationals.
//! Base 2^32 limbs stored little-endian in `Vec<u32>`.

#![forbid(unsafe_code)]

use std::cmp::Ordering;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BigInt {
    /// True if strictly negative. Zero always has `neg = false` and `limbs.is_empty()`.
    pub neg: bool,
    /// Little-endian base-2^32 magnitude limbs. Top limb is nonzero when non-empty.
    pub limbs: Vec<u32>,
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

    pub fn is_zero(&self) -> bool {
        self.limbs.is_empty()
    }

    pub fn is_neg(&self) -> bool {
        self.neg && !self.limbs.is_empty()
    }

    pub fn from_i64(v: i64) -> Self {
        if v == 0 {
            return Self::zero();
        }
        let neg = v < 0;
        let mag = v.unsigned_abs();
        Self::from_u64_with_sign(mag, neg)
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

    pub fn from_u64(v: u64) -> Self {
        Self::from_u64_with_sign(v, false)
    }

    fn from_u64_with_sign(mag: u64, neg: bool) -> Self {
        if mag == 0 {
            return Self::zero();
        }
        let lo = mag as u32;
        let hi = (mag >> 32) as u32;
        if hi == 0 {
            Self {
                neg,
                limbs: vec![lo],
            }
        } else {
            Self {
                neg,
                limbs: vec![lo, hi],
            }
        }
    }

    fn normalize(&mut self) {
        while let Some(&0) = self.limbs.last() {
            self.limbs.pop();
        }
        if self.limbs.is_empty() {
            self.neg = false;
        }
    }

    pub fn abs(&self) -> Self {
        Self {
            neg: false,
            limbs: self.limbs.clone(),
        }
    }

    pub fn negate(&self) -> Self {
        if self.is_zero() {
            Self::zero()
        } else {
            Self {
                neg: !self.neg,
                limbs: self.limbs.clone(),
            }
        }
    }

    pub fn to_i64(&self) -> Option<i64> {
        if self.limbs.is_empty() {
            return Some(0);
        }
        if self.limbs.len() > 2 {
            return None;
        }
        let mut mag: u64 = self.limbs[0] as u64;
        if self.limbs.len() == 2 {
            mag |= (self.limbs[1] as u64) << 32;
        }
        if !self.neg {
            i64::try_from(mag).ok()
        } else if mag == (i64::MAX as u64) + 1 {
            Some(i64::MIN)
        } else {
            i64::try_from(mag).ok().map(|x| -x)
        }
    }

    pub fn to_f64(&self) -> f64 {
        let mut acc = 0.0f64;
        for &limb in self.limbs.iter().rev() {
            acc = acc * 4_294_967_296.0 + (limb as f64);
        }
        if self.neg { -acc } else { acc }
    }

    pub fn cmp_mag(a: &[u32], b: &[u32]) -> Ordering {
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

    pub fn cmp_val(&self, other: &Self) -> Ordering {
        match (self.is_neg(), other.is_neg()) {
            (true, false) => Ordering::Less,
            (false, true) => Ordering::Greater,
            (false, false) => Self::cmp_mag(&self.limbs, &other.limbs),
            (true, true) => Self::cmp_mag(&other.limbs, &self.limbs),
        }
    }

    fn add_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
        let n = a.len().max(b.len());
        let mut out = Vec::with_capacity(n + 1);
        let mut carry = 0u64;
        for i in 0..n {
            let av = a.get(i).copied().unwrap_or(0) as u64;
            let bv = b.get(i).copied().unwrap_or(0) as u64;
            let s = av + bv + carry;
            out.push(s as u32);
            carry = s >> 32;
        }
        if carry > 0 {
            out.push(carry as u32);
        }
        out
    }

    /// Assumes |a| >= |b|.
    fn sub_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
        let mut out = Vec::with_capacity(a.len());
        let mut borrow = 0i64;
        for (i, &av_u32) in a.iter().enumerate() {
            let av = av_u32 as i64;
            let bv = b.get(i).copied().unwrap_or(0) as i64;
            let mut d = av - bv - borrow;
            if d < 0 {
                d += 1i64 << 32;
                borrow = 1;
            } else {
                borrow = 0;
            }
            out.push(d as u32);
        }
        while let Some(&0) = out.last() {
            out.pop();
        }
        out
    }

    pub fn add(&self, other: &Self) -> Self {
        if self.neg == other.neg {
            let mut r = Self {
                neg: self.neg,
                limbs: Self::add_mag(&self.limbs, &other.limbs),
            };
            r.normalize();
            r
        } else {
            match Self::cmp_mag(&self.limbs, &other.limbs) {
                Ordering::Equal => Self::zero(),
                Ordering::Greater => {
                    let mut r = Self {
                        neg: self.neg,
                        limbs: Self::sub_mag(&self.limbs, &other.limbs),
                    };
                    r.normalize();
                    r
                }
                Ordering::Less => {
                    let mut r = Self {
                        neg: other.neg,
                        limbs: Self::sub_mag(&other.limbs, &self.limbs),
                    };
                    r.normalize();
                    r
                }
            }
        }
    }

    pub fn sub(&self, other: &Self) -> Self {
        self.add(&other.negate())
    }

    pub fn mul(&self, other: &Self) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u32; self.limbs.len() + other.limbs.len()];
        for (i, &a) in self.limbs.iter().enumerate() {
            let mut carry = 0u64;
            for (j, &b) in other.limbs.iter().enumerate() {
                let cur = out[i + j] as u64 + (a as u64) * (b as u64) + carry;
                out[i + j] = cur as u32;
                carry = cur >> 32;
            }
            let mut k = i + other.limbs.len();
            while carry > 0 {
                let cur = out[k] as u64 + carry;
                out[k] = cur as u32;
                carry = cur >> 32;
                k += 1;
            }
        }
        let mut r = Self {
            neg: self.neg ^ other.neg,
            limbs: out,
        };
        r.normalize();
        r
    }

    pub fn mul_u32(&self, m: u32) -> Self {
        if m == 0 || self.is_zero() {
            return Self::zero();
        }
        let mut out = Vec::with_capacity(self.limbs.len() + 1);
        let mut carry = 0u64;
        for &a in &self.limbs {
            let cur = (a as u64) * (m as u64) + carry;
            out.push(cur as u32);
            carry = cur >> 32;
        }
        if carry > 0 {
            out.push(carry as u32);
        }
        let mut r = Self {
            neg: self.neg,
            limbs: out,
        };
        r.normalize();
        r
    }

    pub fn shl_bits(&self, bits: usize) -> Self {
        if self.is_zero() || bits == 0 {
            return self.clone();
        }
        let word_shift = bits / 32;
        let bit_shift = bits % 32;
        let mut out = vec![0u32; word_shift];
        let mut carry = 0u32;
        for &l in &self.limbs {
            if bit_shift == 0 {
                out.push(l);
            } else {
                out.push((l << bit_shift) | carry);
                carry = l >> (32 - bit_shift);
            }
        }
        if carry > 0 {
            out.push(carry);
        }
        let mut r = Self {
            neg: self.neg,
            limbs: out,
        };
        r.normalize();
        r
    }

    pub fn shr_bits(&self, bits: usize) -> Self {
        if self.is_zero() || bits == 0 {
            return self.clone();
        }
        let word_shift = bits / 32;
        if word_shift >= self.limbs.len() {
            return Self::zero();
        }
        let bit_shift = bits % 32;
        let mut out = Vec::with_capacity(self.limbs.len() - word_shift);
        for i in word_shift..self.limbs.len() {
            if bit_shift == 0 {
                out.push(self.limbs[i]);
            } else {
                let lo = self.limbs[i] >> bit_shift;
                let hi = self
                    .limbs
                    .get(i + 1)
                    .copied()
                    .unwrap_or(0)
                    << (32 - bit_shift);
                out.push(lo | hi);
            }
        }
        let mut r = Self {
            neg: self.neg,
            limbs: out,
        };
        r.normalize();
        r
    }

    pub fn bit_len(&self) -> usize {
        if let Some(&top) = self.limbs.last() {
            (self.limbs.len() - 1) * 32 + (32 - top.leading_zeros() as usize)
        } else {
            0
        }
    }

    /// Unsigned division returning (q, r) such that |a| = q * |b| + r, 0 <= r < |b|.
    fn div_rem_mag(a: &[u32], b: &[u32]) -> (Vec<u32>, Vec<u32>) {
        assert!(!b.is_empty(), "division by zero");
        if Self::cmp_mag(a, b) == Ordering::Less {
            return (Vec::new(), a.to_vec());
        }
        if b.len() == 1 {
            let d = b[0] as u64;
            let mut q = vec![0u32; a.len()];
            let mut rem = 0u64;
            for i in (0..a.len()).rev() {
                let cur = (rem << 32) | (a[i] as u64);
                q[i] = (cur / d) as u32;
                rem = cur % d;
            }
            while let Some(&0) = q.last() {
                q.pop();
            }
            let r = if rem == 0 { Vec::new() } else { vec![rem as u32] };
            return (q, r);
        }

        // Binary long division on magnitudes (simple, exact, zero edge-case bugs).
        let a_bi = BigInt {
            neg: false,
            limbs: a.to_vec(),
        };
        let b_bi = BigInt {
            neg: false,
            limbs: b.to_vec(),
        };
        let mut q = BigInt::zero();
        let mut r = a_bi.clone();
        let shift_start = a_bi.bit_len() - b_bi.bit_len();
        let mut d = b_bi.shl_bits(shift_start);
        for s in (0..=shift_start).rev() {
            if Self::cmp_mag(&r.limbs, &d.limbs) != Ordering::Less {
                r.limbs = Self::sub_mag(&r.limbs, &d.limbs);
                r.normalize();
                let bit = BigInt::one().shl_bits(s);
                q = q.add(&bit);
            }
            if s > 0 {
                d = d.shr_bits(1);
            }
        }
        (q.limbs, r.limbs)
    }

    pub fn div_rem(&self, other: &Self) -> (Self, Self) {
        assert!(!other.is_zero(), "division by zero");
        let (ql, rl) = Self::div_rem_mag(&self.limbs, &other.limbs);
        let mut q = Self {
            neg: self.neg ^ other.neg,
            limbs: ql,
        };
        q.normalize();
        let mut r = Self {
            neg: self.neg,
            limbs: rl,
        };
        r.normalize();
        (q, r)
    }

    pub fn div_exact(&self, other: &Self) -> Self {
        let (q, r) = self.div_rem(other);
        assert!(r.is_zero(), "expected exact division");
        q
    }

    pub fn pow_u32(&self, exp: u32) -> Self {
        let mut base = self.clone();
        let mut e = exp;
        let mut acc = Self::one();
        while e > 0 {
            if e & 1 == 1 {
                acc = acc.mul(&base);
            }
            e >>= 1;
            if e > 0 {
                base = base.mul(&base);
            }
        }
        acc
    }

    pub fn gcd(&self, other: &Self) -> Self {
        let mut a = self.abs();
        let mut b = other.abs();
        while !b.is_zero() {
            let (_, r) = a.div_rem(&b);
            a = b;
            b = r;
        }
        a
    }

    /// Integer square root `floor(sqrt(self))` for non-negative `self`.
    pub fn isqrt(&self) -> Option<Self> {
        if self.is_neg() {
            return None;
        }
        if self.is_zero() {
            return Some(Self::zero());
        }
        let bits = self.bit_len();
        let mut x = Self::one().shl_bits(bits.div_ceil(2));
        loop {
            let (q, _) = self.div_rem(&x);
            let next = x.add(&q).shr_bits(1);
            if next.cmp_val(&x) != Ordering::Less {
                return Some(x);
            }
            x = next;
        }
    }

    /// Exact round-to-nearest of `self / denom` (denom > 0).
    #[allow(dead_code)]
    pub fn round_div(&self, denom: &Self) -> Self {
        assert!(!denom.is_zero() && !denom.is_neg());
        let (mut q, r) = self.abs().div_rem(denom);
        let two_r = r.shl_bits(1);
        if two_r.cmp_val(denom) != Ordering::Less {
            q = q.add(&Self::one());
        }
        if self.is_neg() && !q.is_zero() {
            q.neg = true;
        }
        q
    }
}

#[allow(dead_code)]
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BigRat {
    pub num: BigInt,
    pub den: BigInt, // Always strictly positive.
}

#[allow(dead_code)]
impl BigRat {
    pub fn zero() -> Self {
        Self {
            num: BigInt::zero(),
            den: BigInt::one(),
        }
    }

    pub fn from_int(v: BigInt) -> Self {
        Self {
            num: v,
            den: BigInt::one(),
        }
    }

    pub fn new(mut num: BigInt, mut den: BigInt) -> Self {
        assert!(!den.is_zero(), "rational denominator zero");
        if num.is_zero() {
            return Self::zero();
        }
        if den.is_neg() {
            num = num.negate();
            den = den.negate();
        }
        let g = num.gcd(&den);
        if !g.limbs.is_empty() && !(g.limbs.len() == 1 && g.limbs[0] == 1) {
            num = num.div_exact(&g);
            den = den.div_exact(&g);
        }
        Self { num, den }
    }

    pub fn add(&self, other: &Self) -> Self {
        if self.num.is_zero() {
            return other.clone();
        }
        if other.num.is_zero() {
            return self.clone();
        }
        let num = self.num.mul(&other.den).add(&other.num.mul(&self.den));
        let den = self.den.mul(&other.den);
        Self::new(num, den)
    }

    pub fn sub(&self, other: &Self) -> Self {
        let num = self.num.mul(&other.den).sub(&other.num.mul(&self.den));
        let den = self.den.mul(&other.den);
        Self::new(num, den)
    }

    pub fn mul(&self, other: &Self) -> Self {
        if self.num.is_zero() || other.num.is_zero() {
            return Self::zero();
        }
        Self::new(self.num.mul(&other.num), self.den.mul(&other.den))
    }

    pub fn div(&self, other: &Self) -> Self {
        assert!(!other.num.is_zero(), "rational division by zero");
        Self::new(self.num.mul(&other.den), self.den.mul(&other.num))
    }

    /// Round rational to nearest integer.
    pub fn round(&self) -> BigInt {
        self.num.round_div(&self.den)
    }

    /// Compare `self < rhs`.
    pub fn lt(&self, rhs: &Self) -> bool {
        self.num.mul(&rhs.den).cmp_val(&rhs.num.mul(&self.den)) == Ordering::Less
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_bigint_basic_ops() {
        let a = BigInt::from_i128(123_456_789_012_345_678_901_i128);
        let b = BigInt::from_i128(-987_654_321_098_765_i128);
        let c = a.mul(&b);
        let (q, r) = c.div_rem(&b);
        assert_eq!(q, a);
        assert!(r.is_zero());
        assert_eq!(a.add(&b).sub(&b), a);
    }

    #[test]
    fn test_bigint_isqrt_and_gcd() {
        let x = BigInt::from_i64(123456789);
        let sq = x.mul(&x);
        assert_eq!(sq.isqrt().unwrap(), x);
        let g = BigInt::from_i64(48).gcd(&BigInt::from_i64(18));
        assert_eq!(g, BigInt::from_i64(6));
    }

    #[test]
    fn test_bigrat_round() {
        let r = BigRat::new(BigInt::from_i64(7), BigInt::from_i64(4));
        assert_eq!(r.round(), BigInt::from_i64(2));
        let r2 = BigRat::new(BigInt::from_i64(-7), BigInt::from_i64(4));
        assert_eq!(r2.round(), BigInt::from_i64(-2));
        let r3 = BigRat::new(BigInt::from_i64(5), BigInt::from_i64(4));
        assert_eq!(r3.round(), BigInt::from_i64(1));
    }
}
