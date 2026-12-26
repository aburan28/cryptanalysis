//! Zero-dependency exact signed arbitrary-precision integer (`BigInt`)
//! for exact Pell fundamental units and exact HNF / fixed-point distance arithmetic.

use std::cmp::Ordering;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BigInt {
    /// -1 for negative, 0 for zero, +1 for positive
    pub sign: i8,
    /// Little-endian base-2^32 limbs; empty iff sign == 0; top limb != 0
    pub limbs: Vec<u32>,
}

impl BigInt {
    pub fn zero() -> Self {
        Self {
            sign: 0,
            limbs: Vec::new(),
        }
    }

    pub fn one() -> Self {
        Self {
            sign: 1,
            limbs: vec![1],
        }
    }

    pub fn from_i64(v: i64) -> Self {
        if v == 0 {
            return Self::zero();
        }
        let sign = if v < 0 { -1 } else { 1 };
        let mag = v.unsigned_abs();
        Self::from_u128_with_sign(sign, mag as u128)
    }

    pub fn from_i128(v: i128) -> Self {
        if v == 0 {
            return Self::zero();
        }
        let sign = if v < 0 { -1 } else { 1 };
        let mag = v.unsigned_abs();
        Self::from_u128_with_sign(sign, mag)
    }

    pub fn from_u64(v: u64) -> Self {
        if v == 0 {
            Self::zero()
        } else {
            Self::from_u128_with_sign(1, v as u128)
        }
    }

    fn from_u128_with_sign(sign: i8, mut mag: u128) -> Self {
        if mag == 0 {
            return Self::zero();
        }
        let mut limbs = Vec::new();
        while mag > 0 {
            limbs.push((mag & 0xffff_ffff) as u32);
            mag >>= 32;
        }
        Self { sign, limbs }
    }

    fn normalize(&mut self) {
        while matches!(self.limbs.last(), Some(&0)) {
            self.limbs.pop();
        }
        if self.limbs.is_empty() {
            self.sign = 0;
        }
    }

    pub fn is_zero(&self) -> bool {
        self.sign == 0
    }

    pub fn is_neg(&self) -> bool {
        self.sign < 0
    }

    pub fn abs(&self) -> Self {
        if self.sign == 0 {
            Self::zero()
        } else {
            Self {
                sign: 1,
                limbs: self.limbs.clone(),
            }
        }
    }

    pub fn neg(&self) -> Self {
        Self {
            sign: -self.sign,
            limbs: self.limbs.clone(),
        }
    }

    pub fn bit_len(&self) -> usize {
        match self.limbs.last() {
            None => 0,
            Some(&top) => (self.limbs.len() - 1) * 32 + (32 - top.leading_zeros() as usize),
        }
    }

    pub fn get_bit(&self, idx: usize) -> bool {
        let word = idx / 32;
        if word >= self.limbs.len() {
            return false;
        }
        ((self.limbs[word] >> (idx % 32)) & 1) != 0
    }

    fn cmp_mag(a: &[u32], b: &[u32]) -> Ordering {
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

    pub fn cmp_abs(&self, other: &Self) -> Ordering {
        Self::cmp_mag(&self.limbs, &other.limbs)
    }

    fn add_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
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

    /// Requires a >= b in magnitude
    fn sub_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
        let mut out = Vec::with_capacity(a.len());
        let mut borrow: i64 = 0;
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

    fn mul_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
        if a.is_empty() || b.is_empty() {
            return Vec::new();
        }
        let mut out = vec![0u32; a.len() + b.len()];
        for (i, &av) in a.iter().enumerate() {
            let mut carry: u64 = 0;
            let av64 = av as u64;
            for (j, &bv) in b.iter().enumerate() {
                let prod = av64 * (bv as u64) + (out[i + j] as u64) + carry;
                out[i + j] = (prod & 0xffff_ffff) as u32;
                carry = prod >> 32;
            }
            let mut idx = i + b.len();
            while carry > 0 {
                let s = (out[idx] as u64) + carry;
                out[idx] = (s & 0xffff_ffff) as u32;
                carry = s >> 32;
                idx += 1;
            }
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
            let mut r = Self {
                sign: self.sign,
                limbs: Self::add_mag(&self.limbs, &other.limbs),
            };
            r.normalize();
            r
        } else {
            match Self::cmp_mag(&self.limbs, &other.limbs) {
                Ordering::Equal => Self::zero(),
                Ordering::Greater => {
                    let mut r = Self {
                        sign: self.sign,
                        limbs: Self::sub_mag(&self.limbs, &other.limbs),
                    };
                    r.normalize();
                    r
                }
                Ordering::Less => {
                    let mut r = Self {
                        sign: other.sign,
                        limbs: Self::sub_mag(&other.limbs, &self.limbs),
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
        if self.sign == 0 || other.sign == 0 {
            return Self::zero();
        }
        let mut r = Self {
            sign: self.sign * other.sign,
            limbs: Self::mul_mag(&self.limbs, &other.limbs),
        };
        r.normalize();
        r
    }

    pub fn mul_i64(&self, k: i64) -> Self {
        self.mul(&Self::from_i64(k))
    }

    fn shl1_mag(a: &mut Vec<u32>, bit: bool) {
        let mut carry = u32::from(bit);
        for w in a.iter_mut() {
            let next_carry = *w >> 31;
            *w = (*w << 1) | carry;
            carry = next_carry;
        }
        if carry != 0 {
            a.push(carry);
        }
    }

    fn set_bit_mag(a: &mut Vec<u32>, idx: usize) {
        let word = idx / 32;
        if word >= a.len() {
            a.resize(word + 1, 0);
        }
        a[word] |= 1u32 << (idx % 32);
    }

    /// Unsigned magnitude division: returns (q, r) with a = q * b + r, 0 <= r < b
    fn div_rem_mag(a: &[u32], b: &[u32]) -> (Vec<u32>, Vec<u32>) {
        assert!(!b.is_empty(), "BigInt division by zero");
        match Self::cmp_mag(a, b) {
            Ordering::Less => return (Vec::new(), a.to_vec()),
            Ordering::Equal => return (vec![1], Vec::new()),
            Ordering::Greater => {}
        }
        let nbits = (a.len() - 1) * 32 + (32 - a[a.len() - 1].leading_zeros() as usize);
        let mut q = Vec::new();
        let mut r = Vec::new();
        for bit_idx in (0..nbits).rev() {
            let bit = ((a[bit_idx / 32] >> (bit_idx % 32)) & 1) != 0;
            Self::shl1_mag(&mut r, bit);
            if Self::cmp_mag(&r, b) != Ordering::Less {
                r = Self::sub_mag(&r, b);
                Self::set_bit_mag(&mut q, bit_idx);
            }
        }
        while matches!(q.last(), Some(&0)) {
            q.pop();
        }
        while matches!(r.last(), Some(&0)) {
            r.pop();
        }
        (q, r)
    }

    /// Euclidean division by positive divisor `other > 0`:
    /// returns (q, r) such that self = q * other + r and 0 <= r < other.
    pub fn div_rem_euclid(&self, other: &Self) -> (Self, Self) {
        assert!(other.sign > 0, "div_rem_euclid requires positive divisor");
        if self.sign == 0 {
            return (Self::zero(), Self::zero());
        }
        let (q_mag, r_mag) = Self::div_rem_mag(&self.limbs, &other.limbs);
        let mut q = Self {
            sign: if q_mag.is_empty() { 0 } else { self.sign },
            limbs: q_mag,
        };
        let mut r = Self {
            sign: if r_mag.is_empty() { 0 } else { self.sign },
            limbs: r_mag,
        };
        if r.sign < 0 {
            q = q.sub(&Self::one());
            r = r.add(other);
        }
        q.normalize();
        r.normalize();
        (q, r)
    }

    /// Exact integer division (truncating toward zero)
    pub fn div_rem_trunc(&self, other: &Self) -> (Self, Self) {
        assert!(other.sign != 0, "division by zero");
        if self.sign == 0 {
            return (Self::zero(), Self::zero());
        }
        let (q_mag, r_mag) = Self::div_rem_mag(&self.limbs, &other.limbs);
        let mut q = Self {
            sign: if q_mag.is_empty() {
                0
            } else {
                self.sign * other.sign
            },
            limbs: q_mag,
        };
        let mut r = Self {
            sign: if r_mag.is_empty() { 0 } else { self.sign },
            limbs: r_mag,
        };
        q.normalize();
        r.normalize();
        (q, r)
    }

    /// Rounded quotient closest to self / other (for positive divisor `other > 0`)
    pub fn div_round(&self, other: &Self) -> Self {
        let (mut q, r) = self.div_rem_euclid(other);
        let two_r = r.add(&r);
        if two_r.cmp_abs(other) != Ordering::Less {
            q = q.add(&Self::one());
        }
        q
    }

    pub fn to_i64_checked(&self) -> Option<i64> {
        if self.sign == 0 {
            return Some(0);
        }
        if self.limbs.len() > 2 {
            return None;
        }
        let mag = (self.limbs[0] as u64)
            | ((*self.limbs.get(1).unwrap_or(&0) as u64) << 32);
        if self.sign > 0 {
            i64::try_from(mag).ok()
        } else if mag == (1u64 << 63) {
            Some(i64::MIN)
        } else {
            i64::try_from(mag).ok().map(|v| -v)
        }
    }

    /// Convert to f64 (returns signed mantissa * 2^exp accurately even for > 1024-bit ints via scaling).
    /// Returns `(scaled_f64, shift_bits)` so exact value = `scaled_f64 * 2^{shift_bits}`.
    pub fn to_scaled_f64(&self) -> (f64, i32) {
        if self.sign == 0 {
            return (0.0, 0);
        }
        let bl = self.bit_len();
        let shift = bl.saturating_sub(53);
        let mut acc: u64 = 0;
        for i in (shift..bl).rev() {
            acc = (acc << 1) | u64::from(self.get_bit(i));
        }
        let val = (acc as f64) * (self.sign as f64);
        (val, shift as i32)
    }

    pub fn to_f64(&self) -> f64 {
        let (m, s) = self.to_scaled_f64();
        m * (2.0_f64).powi(s)
    }

    /// Exact high-precision `ln(x + y * sqrt(d))` for positive `x, y` of arbitrary bit length.
    pub fn ln_pell_unit(x: &Self, y: &Self, d: u64) -> f64 {
        let bl = x.bit_len().max(y.bit_len());
        let shift = bl.saturating_sub(53);
        let extract = |v: &Self| -> f64 {
            let vbl = v.bit_len();
            if vbl <= shift {
                return 0.0;
            }
            let mut acc: u64 = 0;
            for i in (shift..vbl).rev() {
                acc = (acc << 1) | u64::from(v.get_bit(i));
            }
            acc as f64
        };
        let xs = extract(x);
        let ys = extract(y);
        let sum = xs + ys * (d as f64).sqrt();
        (shift as f64) * std::f64::consts::LN_2 + sum.ln()
    }

    pub fn from_f64_scaled_pow2(val: f64, pow2: i32) -> Self {
        let scaled = (val * (2.0_f64).powi(pow2)).round();
        Self::from_i128(scaled as i128)
    }

    pub fn gcd(a: &Self, b: &Self) -> Self {
        let mut x = a.abs();
        let mut y = b.abs();
        while !y.is_zero() {
            let (_, r) = x.div_rem_euclid(&y);
            x = y;
            y = r;
        }
        x
    }

    pub fn shl_bits(&self, shift: usize) -> Self {
        if self.sign == 0 || shift == 0 {
            return self.clone();
        }
        let word_shift = shift / 32;
        let bit_shift = shift % 32;
        let mut out = vec![0u32; word_shift + self.limbs.len() + 1];
        if bit_shift == 0 {
            out[word_shift..word_shift + self.limbs.len()].copy_from_slice(&self.limbs);
        } else {
            let mut carry = 0u32;
            for (i, &w) in self.limbs.iter().enumerate() {
                out[word_shift + i] = (w << bit_shift) | carry;
                carry = w >> (32 - bit_shift);
            }
            out[word_shift + self.limbs.len()] = carry;
        }
        let mut r = Self {
            sign: self.sign,
            limbs: out,
        };
        r.normalize();
        r
    }

    pub fn shr_bits(&self, shift: usize) -> Self {
        if self.sign == 0 || shift == 0 {
            return self.clone();
        }
        let word_shift = shift / 32;
        let bit_shift = shift % 32;
        if word_shift >= self.limbs.len() {
            return Self::zero();
        }
        let n = self.limbs.len() - word_shift;
        let mut out = vec![0u32; n];
        if bit_shift == 0 {
            out.copy_from_slice(&self.limbs[word_shift..]);
        } else {
            for (i, slot) in out.iter_mut().enumerate().take(n) {
                let lo = self.limbs[word_shift + i] >> bit_shift;
                let hi = if word_shift + i + 1 < self.limbs.len() {
                    self.limbs[word_shift + i + 1] << (32 - bit_shift)
                } else {
                    0
                };
                *slot = lo | hi;
            }
        }
        let mut r = Self {
            sign: self.sign,
            limbs: out,
        };
        r.normalize();
        r
    }

    pub fn to_i128_checked(&self) -> Option<i128> {
        if self.sign == 0 {
            return Some(0);
        }
        if self.limbs.len() > 4 {
            return None;
        }
        let mut mag = 0u128;
        for (i, &w) in self.limbs.iter().enumerate() {
            mag |= (w as u128) << (32 * i);
        }
        if self.sign > 0 {
            i128::try_from(mag).ok()
        } else {
            i128::try_from(mag).ok().map(|v| -v)
        }
    }

    /// Integer square root floor(sqrt(self)) for self >= 0.
    pub fn isqrt(&self) -> Self {
        assert!(!self.is_neg(), "isqrt of negative BigInt");
        if self.is_zero() {
            return Self::zero();
        }
        let bl = self.bit_len();
        let mut x = Self::one().shl_bits(bl.div_ceil(2));
        loop {
            let (q, _) = self.div_rem_euclid(&x);
            let next = x.add(&q).shr_bits(1);
            if next >= x {
                return x;
            }
            x = next;
        }
    }
}

impl Ord for BigInt {
    fn cmp(&self, other: &Self) -> Ordering {
        match self.sign.cmp(&other.sign) {
            Ordering::Equal => match self.sign {
                0 => Ordering::Equal,
                1 => Self::cmp_mag(&self.limbs, &other.limbs),
                _ => Self::cmp_mag(&other.limbs, &self.limbs),
            },
            ord => ord,
        }
    }
}

impl PartialOrd for BigInt {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
