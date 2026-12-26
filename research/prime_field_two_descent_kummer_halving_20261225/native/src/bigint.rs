//! Zero-dependency arbitrary-precision `BigInt` & reduced `BigRat` for exact char-0 `2`-descent on `E(Q)`.

use std::cmp::Ordering;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BigInt {
    neg: bool,
    /// Little-endian base `2^32` limbs; invariant: no trailing zeros, zero has `neg = false` and `limbs = []`.
    limbs: Vec<u32>,
}

impl BigInt {
    #[must_use]
    pub fn zero() -> Self {
        Self {
            neg: false,
            limbs: Vec::new(),
        }
    }

    #[must_use]
    pub fn from_i64(v: i64) -> Self {
        if v == 0 {
            return Self::zero();
        }
        let neg = v < 0;
        let mag = v.unsigned_abs();
        let lo = (mag & 0xffff_ffff) as u32;
        let hi = (mag >> 32) as u32;
        let mut limbs = vec![lo];
        if hi != 0 {
            limbs.push(hi);
        }
        Self { neg, limbs }
    }

    #[must_use]
    pub fn is_zero(&self) -> bool {
        self.limbs.is_empty()
    }

    fn normalize(&mut self) {
        while self.limbs.last().copied() == Some(0) {
            self.limbs.pop();
        }
        if self.limbs.is_empty() {
            self.neg = false;
        }
    }

    #[must_use]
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

    #[must_use]
    pub fn abs(&self) -> Self {
        Self {
            neg: false,
            limbs: self.limbs.clone(),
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
        let mut carry: u64 = 0;
        for i in 0..n {
            let av = u64::from(*a.get(i).unwrap_or(&0));
            let bv = u64::from(*b.get(i).unwrap_or(&0));
            let s = av + bv + carry;
            out.push((s & 0xffff_ffff) as u32);
            carry = s >> 32;
        }
        if carry > 0 {
            out.push(carry as u32);
        }
        out
    }

    /// Requires `|a| >= |b|`.
    fn sub_abs(a: &[u32], b: &[u32]) -> Vec<u32> {
        let mut out = Vec::with_capacity(a.len());
        let mut borrow: i64 = 0;
        for (i, &av) in a.iter().enumerate() {
            let bv = i64::from(*b.get(i).unwrap_or(&0));
            let mut d = i64::from(av) - bv - borrow;
            if d < 0 {
                d += 1i64 << 32;
                borrow = 1;
            } else {
                borrow = 0;
            }
            out.push(d as u32);
        }
        while out.last().copied() == Some(0) {
            out.pop();
        }
        out
    }

    #[must_use]
    pub fn add(&self, rhs: &Self) -> Self {
        if self.neg == rhs.neg {
            let mut r = Self {
                neg: self.neg,
                limbs: Self::add_abs(&self.limbs, &rhs.limbs),
            };
            r.normalize();
            r
        } else {
            match Self::cmp_abs(&self.limbs, &rhs.limbs) {
                Ordering::Equal => Self::zero(),
                Ordering::Greater => {
                    let mut r = Self {
                        neg: self.neg,
                        limbs: Self::sub_abs(&self.limbs, &rhs.limbs),
                    };
                    r.normalize();
                    r
                }
                Ordering::Less => {
                    let mut r = Self {
                        neg: rhs.neg,
                        limbs: Self::sub_abs(&rhs.limbs, &self.limbs),
                    };
                    r.normalize();
                    r
                }
            }
        }
    }

    #[must_use]
    pub fn sub(&self, rhs: &Self) -> Self {
        self.add(&rhs.neg())
    }

    #[must_use]
    pub fn mul(&self, rhs: &Self) -> Self {
        if self.is_zero() || rhs.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u32; self.limbs.len() + rhs.limbs.len()];
        for (i, &ai) in self.limbs.iter().enumerate() {
            let mut carry: u64 = 0;
            for (j, &bj) in rhs.limbs.iter().enumerate() {
                let prod = u64::from(ai) * u64::from(bj) + u64::from(out[i + j]) + carry;
                out[i + j] = (prod & 0xffff_ffff) as u32;
                carry = prod >> 32;
            }
            out[i + rhs.limbs.len()] = (u64::from(out[i + rhs.limbs.len()]) + carry) as u32;
        }
        let mut r = Self {
            neg: self.neg ^ rhs.neg,
            limbs: out,
        };
        r.normalize();
        r
    }

    fn shl1_abs(&mut self) {
        let mut carry = 0u32;
        for limb in &mut self.limbs {
            let next = *limb >> 31;
            *limb = (*limb << 1) | carry;
            carry = next;
        }
        if carry != 0 {
            self.limbs.push(carry);
        }
    }

    fn bit_len(&self) -> usize {
        match self.limbs.last() {
            None => 0,
            Some(&top) => (self.limbs.len() - 1) * 32 + (32 - top.leading_zeros() as usize),
        }
    }

    fn get_bit(&self, idx: usize) -> bool {
        let limb_idx = idx / 32;
        let bit_idx = idx % 32;
        if limb_idx >= self.limbs.len() {
            false
        } else {
            ((self.limbs[limb_idx] >> bit_idx) & 1) == 1
        }
    }

    fn set_bit(&mut self, idx: usize) {
        let limb_idx = idx / 32;
        let bit_idx = idx % 32;
        if self.limbs.len() <= limb_idx {
            self.limbs.resize(limb_idx + 1, 0);
        }
        self.limbs[limb_idx] |= 1u32 << bit_idx;
    }

    /// Unsigned quotient and remainder (`|self| / |rhs|`).
    #[must_use]
    pub fn div_rem_abs(&self, rhs: &Self) -> (Self, Self) {
        assert!(!rhs.is_zero(), "BigInt division by zero");
        let a = self.abs();
        let b = rhs.abs();
        if Self::cmp_abs(&a.limbs, &b.limbs) == Ordering::Less {
            return (Self::zero(), a);
        }
        let mut q = Self::zero();
        let mut r = Self::zero();
        for bit in (0..a.bit_len()).rev() {
            r.shl1_abs();
            if a.get_bit(bit) {
                if r.limbs.is_empty() {
                    r.limbs.push(1);
                } else {
                    r.limbs[0] |= 1;
                }
            }
            if Self::cmp_abs(&r.limbs, &b.limbs) != Ordering::Less {
                r.limbs = Self::sub_abs(&r.limbs, &b.limbs);
                r.normalize();
                q.set_bit(bit);
            }
        }
        q.normalize();
        r.normalize();
        (q, r)
    }

    #[must_use]
    pub fn div_exact(&self, rhs: &Self) -> Self {
        let (mut q, r) = self.div_rem_abs(rhs);
        assert!(r.is_zero(), "div_exact remainder nonzero");
        if !q.is_zero() {
            q.neg = self.neg ^ rhs.neg;
        }
        q
    }

    #[must_use]
    pub fn gcd(&self, rhs: &Self) -> Self {
        let mut a = self.abs();
        let mut b = rhs.abs();
        while !b.is_zero() {
            let (_, r) = a.div_rem_abs(&b);
            a = b;
            b = r;
        }
        a
    }

    /// Natural logarithm `ln(|self|)` for `self != 0`.
    #[must_use]
    pub fn ln_abs(&self) -> f64 {
        if self.is_zero() {
            return 0.0;
        }
        let bits = self.bit_len();
        if bits <= 53 {
            let mut v = 0u64;
            for (i, &limb) in self.limbs.iter().enumerate() {
                v |= u64::from(limb) << (32 * i);
            }
            return (v as f64).ln();
        }
        let shift = bits - 53;
        let mut top = 0u64;
        for bit in (shift..bits).rev() {
            top = (top << 1) | u64::from(self.get_bit(bit));
        }
        (top as f64).ln() + (shift as f64) * std::f64::consts::LN_2
    }

    #[must_use]
    pub fn rem_u64_mod(&self, p: u64) -> u64 {
        let mut acc = 0u128;
        let pm = u128::from(p);
        for &limb in self.limbs.iter().rev() {
            acc = ((acc << 32) + u128::from(limb)) % pm;
        }
        let r = acc as u64;
        if self.neg && r != 0 { p - r } else { r }
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BigRat {
    pub num: BigInt,
    pub den: BigInt,
}

impl BigRat {
    #[must_use]
    pub fn new(num: BigInt, den: BigInt) -> Self {
        assert!(!den.is_zero(), "BigRat zero denominator");
        if num.is_zero() {
            return Self {
                num: BigInt::zero(),
                den: BigInt::from_i64(1),
            };
        }
        let g = num.gcd(&den);
        let mut n = num.div_exact(&g);
        let mut d = den.div_exact(&g);
        if d.neg {
            n = n.neg();
            d = d.neg();
        }
        Self { num: n, den: d }
    }

    #[must_use]
    pub fn from_i64(v: i64) -> Self {
        Self::new(BigInt::from_i64(v), BigInt::from_i64(1))
    }

    #[must_use]
    pub fn from_frac(n: i64, d: i64) -> Self {
        Self::new(BigInt::from_i64(n), BigInt::from_i64(d))
    }

    #[must_use]
    pub fn add(&self, rhs: &Self) -> Self {
        let n = self.num.mul(&rhs.den).add(&rhs.num.mul(&self.den));
        let d = self.den.mul(&rhs.den);
        Self::new(n, d)
    }

    #[must_use]
    pub fn sub(&self, rhs: &Self) -> Self {
        let n = self.num.mul(&rhs.den).sub(&rhs.num.mul(&self.den));
        let d = self.den.mul(&rhs.den);
        Self::new(n, d)
    }

    #[must_use]
    pub fn mul(&self, rhs: &Self) -> Self {
        Self::new(self.num.mul(&rhs.num), self.den.mul(&rhs.den))
    }

    #[must_use]
    pub fn div(&self, rhs: &Self) -> Self {
        Self::new(self.num.mul(&rhs.den), self.den.mul(&rhs.num))
    }

    /// Naive logarithmic height `h(p/q) = ln(max(|p|, |q|))`.
    #[must_use]
    pub fn naive_height(&self) -> f64 {
        let a = self.num.ln_abs();
        let b = self.den.ln_abs();
        a.max(b)
    }

    #[must_use]
    pub fn reduce_mod(&self, p: u64) -> Option<u64> {
        let d = self.den.rem_u64_mod(p);
        let inv = crate::fp::inv_mod_opt(d, p)?;
        let n = self.num.rem_u64_mod(p);
        Some(crate::fp::mul_mod(n, inv, p))
    }
}
