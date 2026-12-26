//! Zero-dependency exact arbitrary-precision signed integer arithmetic.
//! Used for overflow-proof primitive Sturm sequences and exact Z[sqrt(2)] sign checks.

use std::cmp::Ordering;

const BASE: u64 = 1 << 30;
const BASE_MASK: u32 = (BASE - 1) as u32;

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct BigInt {
    /// -1 for negative, 0 for zero, 1 for positive.
    sign: i8,
    /// Little-endian base-2^30 limbs; no trailing zeros.
    limbs: Vec<u32>,
}

impl BigInt {
    pub fn zero() -> Self {
        Self {
            sign: 0,
            limbs: Vec::new(),
        }
    }

    pub fn from_i64(v: i64) -> Self {
        if v == 0 {
            return Self::zero();
        }
        let sign = if v < 0 { -1 } else { 1 };
        let mut mag = v.unsigned_abs();
        let mut limbs = Vec::new();
        while mag > 0 {
            limbs.push((mag as u32) & BASE_MASK);
            mag >>= 30;
        }
        Self { sign, limbs }
    }

    pub fn from_i128(v: i128) -> Self {
        if v == 0 {
            return Self::zero();
        }
        let sign = if v < 0 { -1 } else { 1 };
        let mut mag = v.unsigned_abs();
        let mut limbs = Vec::new();
        while mag > 0 {
            limbs.push((mag as u32) & BASE_MASK);
            mag >>= 30;
        }
        Self { sign, limbs }
    }

    pub fn is_zero(&self) -> bool {
        self.sign == 0
    }

    pub fn signum(&self) -> i8 {
        self.sign
    }

    pub fn abs(&self) -> Self {
        Self {
            sign: if self.sign == 0 { 0 } else { 1 },
            limbs: self.limbs.clone(),
        }
    }

    pub fn neg(&self) -> Self {
        Self {
            sign: -self.sign,
            limbs: self.limbs.clone(),
        }
    }

    fn normalize(&mut self) {
        while matches!(self.limbs.last(), Some(&0)) {
            self.limbs.pop();
        }
        if self.limbs.is_empty() {
            self.sign = 0;
        }
    }

    fn cmp_abs(a: &[u32], b: &[u32]) -> Ordering {
        if a.len() != b.len() {
            return a.len().cmp(&b.len());
        }
        for (&x, &y) in a.iter().rev().zip(b.iter().rev()) {
            if x != y {
                return x.cmp(&y);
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
            let sum = av + bv + carry;
            out.push((sum as u32) & BASE_MASK);
            carry = sum >> 30;
        }
        if carry > 0 {
            out.push(carry as u32);
        }
        out
    }

    /// Precondition: a >= b.
    fn sub_abs(a: &[u32], b: &[u32]) -> Vec<u32> {
        let mut out = Vec::with_capacity(a.len());
        let mut borrow = 0i64;
        for (i, &av_u) in a.iter().enumerate() {
            let av = av_u as i64;
            let bv = *b.get(i).unwrap_or(&0) as i64;
            let mut diff = av - bv - borrow;
            if diff < 0 {
                diff += BASE as i64;
                borrow = 1;
            } else {
                borrow = 0;
            }
            out.push(diff as u32);
        }
        while matches!(out.last(), Some(&0)) {
            out.pop();
        }
        out
    }

    pub fn add(&self, other: &Self) -> Self {
        if self.sign == 0 {
            return other.clone();
        }
        if other.sign == 0 {
            return self.clone();
        }
        if self.sign == other.sign {
            let limbs = Self::add_abs(&self.limbs, &other.limbs);
            let mut res = Self {
                sign: self.sign,
                limbs,
            };
            res.normalize();
            res
        } else {
            match Self::cmp_abs(&self.limbs, &other.limbs) {
                Ordering::Equal => Self::zero(),
                Ordering::Greater => Self {
                    sign: self.sign,
                    limbs: Self::sub_abs(&self.limbs, &other.limbs),
                },
                Ordering::Less => Self {
                    sign: other.sign,
                    limbs: Self::sub_abs(&other.limbs, &self.limbs),
                },
            }
        }
    }

    pub fn sub(&self, other: &Self) -> Self {
        self.add(&other.neg())
    }

    pub fn mul(&self, other: &Self) -> Self {
        if self.sign == 0 || other.sign == 0 {
            return Self::zero();
        }
        let mut acc = vec![0u64; self.limbs.len() + other.limbs.len()];
        for (i, &a) in self.limbs.iter().enumerate() {
            let a64 = a as u64;
            let mut carry = 0u64;
            for (j, &b) in other.limbs.iter().enumerate() {
                let prod = acc[i + j] + a64 * (b as u64) + carry;
                acc[i + j] = prod & (BASE - 1);
                carry = prod >> 30;
            }
            acc[i + other.limbs.len()] += carry;
        }
        let mut limbs = Vec::with_capacity(acc.len() + 1);
        let mut carry = 0u64;
        for v in acc {
            let s = v + carry;
            limbs.push((s as u32) & BASE_MASK);
            carry = s >> 30;
        }
        while carry > 0 {
            limbs.push((carry as u32) & BASE_MASK);
            carry >>= 30;
        }
        let mut res = Self {
            sign: self.sign * other.sign,
            limbs,
        };
        res.normalize();
        res
    }

    pub fn shl_bits(&self, bits: usize) -> Self {
        if self.sign == 0 || bits == 0 {
            return self.clone();
        }
        let word_shift = bits / 30;
        let bit_shift = bits % 30;
        let mut limbs = vec![0u32; word_shift];
        let mut carry = 0u64;
        for &l in &self.limbs {
            let v = ((l as u64) << bit_shift) | carry;
            limbs.push((v as u32) & BASE_MASK);
            carry = v >> 30;
        }
        if carry > 0 {
            limbs.push(carry as u32);
        }
        let mut res = Self {
            sign: self.sign,
            limbs,
        };
        res.normalize();
        res
    }

    fn bit_len_abs(&self) -> usize {
        if self.limbs.is_empty() {
            return 0;
        }
        let top = *self.limbs.last().unwrap_or(&0);
        (self.limbs.len() - 1) * 30 + (32 - top.leading_zeros() as usize)
    }

    fn get_bit_abs(&self, idx: usize) -> bool {
        let w = idx / 30;
        let b = idx % 30;
        if w >= self.limbs.len() {
            return false;
        }
        ((self.limbs[w] >> b) & 1) != 0
    }

    fn set_bit_abs(&mut self, idx: usize) {
        let w = idx / 30;
        let b = idx % 30;
        if w >= self.limbs.len() {
            self.limbs.resize(w + 1, 0);
        }
        self.limbs[w] |= 1u32 << b;
        self.sign = 1;
    }

    /// Truncating division returning `(quotient, remainder)` with `self = q * rhs + r`.
    pub fn div_rem(&self, rhs: &Self) -> (Self, Self) {
        assert!(!rhs.is_zero(), "BigInt division by zero");
        if self.is_zero() {
            return (Self::zero(), Self::zero());
        }
        let a = self.abs();
        let b = rhs.abs();
        if Self::cmp_abs(&a.limbs, &b.limbs) == Ordering::Less {
            return (Self::zero(), self.clone());
        }
        let mut q = Self::zero();
        let mut r = Self::zero();
        let nbits = a.bit_len_abs();
        for bit in (0..nbits).rev() {
            r = r.shl_bits(1);
            if a.get_bit_abs(bit) {
                if r.is_zero() {
                    r = Self::from_i64(1);
                } else {
                    r.limbs[0] |= 1;
                }
            }
            if Self::cmp_abs(&r.limbs, &b.limbs) != Ordering::Less {
                r = Self {
                    sign: 1,
                    limbs: Self::sub_abs(&r.limbs, &b.limbs),
                };
                r.normalize();
                q.set_bit_abs(bit);
            }
        }
        q.normalize();
        if !q.is_zero() {
            q.sign = self.sign * rhs.sign;
        }
        if !r.is_zero() {
            r.sign = self.sign;
        }
        (q, r)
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
}

impl Ord for BigInt {
    fn cmp(&self, other: &Self) -> Ordering {
        if self.sign != other.sign {
            return self.sign.cmp(&other.sign);
        }
        match self.sign {
            0 => Ordering::Equal,
            1 => Self::cmp_abs(&self.limbs, &other.limbs),
            _ => Self::cmp_abs(&other.limbs, &self.limbs),
        }
    }
}

impl PartialOrd for BigInt {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

/// Exact sign of `a + b * sqrt(2)` in `{-1, 0, 1}` using pure integer arithmetic.
pub fn sign_z_sqrt2(a: &BigInt, b: &BigInt) -> i8 {
    let sa = a.signum();
    let sb = b.signum();
    if sa == 0 && sb == 0 {
        return 0;
    }
    if sa >= 0 && sb >= 0 {
        return 1;
    }
    if sa <= 0 && sb <= 0 {
        return -1;
    }
    let a2 = a.mul(a);
    let b2 = b.mul(b);
    let two_b2 = b2.add(&b2);
    if sa > 0 {
        // a > 0, b < 0 => sign(a^2 - 2 b^2)
        match a2.cmp(&two_b2) {
            Ordering::Greater => 1,
            Ordering::Less => -1,
            Ordering::Equal => 0,
        }
    } else {
        // a < 0, b > 0 => sign(2 b^2 - a^2)
        match two_b2.cmp(&a2) {
            Ordering::Greater => 1,
            Ordering::Less => -1,
            Ordering::Equal => 0,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bigint_arith_and_z_sqrt2_sign() {
        let a = BigInt::from_i128(123_456_789_012_345_678_901_234_567i128);
        let b = BigInt::from_i128(-98_765_432_109_876_543_210i128);
        let p = a.mul(&b);
        let (q, r) = p.div_rem(&b);
        assert_eq!(q, a);
        assert!(r.is_zero());

        let g = BigInt::from_i64(462).gcd(&BigInt::from_i64(1071));
        assert_eq!(g, BigInt::from_i64(21));

        // 17 - 12*sqrt(2) > 0 since 17^2 = 289 > 288 = 2*12^2
        assert_eq!(
            sign_z_sqrt2(&BigInt::from_i64(17), &BigInt::from_i64(-12)),
            1
        );
        // 19601 - 13860*sqrt(2) > 0 since 19601^2 - 2*13860^2 = 1
        assert_eq!(
            sign_z_sqrt2(&BigInt::from_i64(19601), &BigInt::from_i64(-13860)),
            1
        );
        // -19600 + 13860*sqrt(2) > 0 since 2*13860^2 = 384199200 > 384160000
        assert_eq!(
            sign_z_sqrt2(&BigInt::from_i64(-19600), &BigInt::from_i64(13860)),
            1
        );
    }
}
