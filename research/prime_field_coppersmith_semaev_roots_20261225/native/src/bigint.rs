//! Zero-dependency exact signed arbitrary-precision integer (`BigInt`) in base 2^64.

use std::cmp::Ordering;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BigInt {
    /// -1 for negative, 0 for zero, +1 for positive.
    sign: i8,
    /// Little-endian base-2^64 magnitude limbs; empty iff sign == 0.
    limbs: Vec<u64>,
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

    pub fn from_u64(v: u64) -> Self {
        if v == 0 {
            Self::zero()
        } else {
            Self {
                sign: 1,
                limbs: vec![v],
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
            Self { sign: 1, limbs }
        }
    }

    pub fn from_i64(v: i64) -> Self {
        if v == 0 {
            Self::zero()
        } else if v > 0 {
            Self::from_u64(v as u64)
        } else {
            Self {
                sign: -1,
                limbs: vec![v.unsigned_abs()],
            }
        }
    }

    pub fn from_i128(v: i128) -> Self {
        if v == 0 {
            Self::zero()
        } else if v > 0 {
            Self::from_u128(v as u128)
        } else {
            let mut r = Self::from_u128(v.unsigned_abs());
            r.sign = -1;
            r
        }
    }

    /// Construct exact integer `mantissa * 2^shift` for `shift >= 0`.
    pub fn from_i64_shl(mantissa: i64, shift: u32) -> Self {
        if mantissa == 0 {
            return Self::zero();
        }
        let mut r = Self::from_i64(mantissa);
        r.shl_assign(shift);
        r
    }

    pub fn is_zero(&self) -> bool {
        self.sign == 0
    }

    pub fn signum(&self) -> i8 {
        self.sign
    }

    pub fn is_negative(&self) -> bool {
        self.sign < 0
    }

    pub fn neg(&self) -> Self {
        let mut r = self.clone();
        r.sign = -r.sign;
        r
    }

    pub fn abs(&self) -> Self {
        let mut r = self.clone();
        if r.sign < 0 {
            r.sign = 1;
        }
        r
    }

    fn normalize(&mut self) {
        while self.limbs.last() == Some(&0) {
            self.limbs.pop();
        }
        if self.limbs.is_empty() {
            self.sign = 0;
        }
    }

    pub fn bit_len(&self) -> u32 {
        if self.limbs.is_empty() {
            return 0;
        }
        let top = *self.limbs.last().unwrap_or(&0);
        ((self.limbs.len() - 1) as u32) * 64 + (64 - top.leading_zeros())
    }

    pub fn shl_assign(&mut self, bits: u32) {
        if self.is_zero() || bits == 0 {
            return;
        }
        let word_shift = (bits / 64) as usize;
        let bit_shift = bits % 64;
        let old_len = self.limbs.len();
        let mut out = vec![0u64; old_len + word_shift + 1];
        if bit_shift == 0 {
            out[word_shift..word_shift + old_len].copy_from_slice(&self.limbs);
        } else {
            let mut carry = 0u64;
            for (i, &w) in self.limbs.iter().enumerate() {
                out[i + word_shift] = (w << bit_shift) | carry;
                carry = w >> (64 - bit_shift);
            }
            out[old_len + word_shift] = carry;
        }
        self.limbs = out;
        self.normalize();
    }

    fn cmp_mag(a: &[u64], b: &[u64]) -> Ordering {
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

    fn add_mag(a: &[u64], b: &[u64]) -> Vec<u64> {
        let n = a.len().max(b.len());
        let mut out = Vec::with_capacity(n + 1);
        let mut carry = 0u128;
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

    /// Requires `a >= b` in magnitude.
    fn sub_mag(a: &[u64], b: &[u64]) -> Vec<u64> {
        let mut out = Vec::with_capacity(a.len());
        let mut borrow = 0i128;
        for (i, &a_limb) in a.iter().enumerate() {
            let av = a_limb as i128;
            let bv = *b.get(i).unwrap_or(&0) as i128;
            let mut d = av - bv - borrow;
            if d < 0 {
                d += 1i128 << 64;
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
        if other.sign == 0 {
            return self.clone();
        }
        let neg_other = Self {
            sign: -other.sign,
            limbs: other.limbs.clone(),
        };
        self.add(&neg_other)
    }

    pub fn mul_u64(&self, rhs: u64) -> Self {
        if self.is_zero() || rhs == 0 {
            return Self::zero();
        }
        let mut out = Vec::with_capacity(self.limbs.len() + 1);
        let mut carry = 0u128;
        let r = rhs as u128;
        for &w in &self.limbs {
            let p = (w as u128) * r + carry;
            out.push(p as u64);
            carry = p >> 64;
        }
        if carry != 0 {
            out.push(carry as u64);
        }
        let mut res = Self {
            sign: self.sign,
            limbs: out,
        };
        res.normalize();
        res
    }

    pub fn mul_i64(&self, rhs: i64) -> Self {
        if self.is_zero() || rhs == 0 {
            return Self::zero();
        }
        let mut res = self.mul_u64(rhs.unsigned_abs());
        if rhs < 0 {
            res.sign = -res.sign;
        }
        res
    }

    pub fn mul(&self, other: &Self) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        let n = self.limbs.len();
        let m = other.limbs.len();
        let mut out = vec![0u64; n + m];
        for i in 0..n {
            let a = self.limbs[i] as u128;
            let mut carry = 0u128;
            for j in 0..m {
                let prod = a * (other.limbs[j] as u128) + (out[i + j] as u128) + carry;
                out[i + j] = prod as u64;
                carry = prod >> 64;
            }
            out[i + m] = carry as u64;
        }
        let mut res = Self {
            sign: self.sign * other.sign,
            limbs: out,
        };
        res.normalize();
        res
    }

    /// In-place `self -= q * other` (hot inner loop of LLL).
    pub fn sub_mul_i64_assign(&mut self, other: &Self, q: i64) {
        if q == 0 || other.is_zero() {
            return;
        }
        let prod = other.mul_i64(q);
        *self = self.sub(&prod);
    }

    pub fn sub_mul_bigint_assign(&mut self, other: &Self, q: &Self) {
        if q.is_zero() || other.is_zero() {
            return;
        }
        let prod = other.mul(q);
        *self = self.sub(&prod);
    }

    pub fn pow_u32(&self, mut exp: u32) -> Self {
        let mut base = self.clone();
        let mut acc = Self::one();
        while exp > 0 {
            if exp & 1 == 1 {
                acc = acc.mul(&base);
            }
            exp >>= 1;
            if exp > 0 {
                base = base.mul(&base);
            }
        }
        acc
    }

    /// Exact unsigned remainder `self mod m` in `[0, m-1]` for `m > 0`.
    pub fn rem_euclid_u64(&self, m: u64) -> u64 {
        debug_assert!(m > 0);
        if self.is_zero() {
            return 0;
        }
        let m128 = m as u128;
        let mut rem = 0u128;
        for &w in self.limbs.iter().rev() {
            rem = ((rem << 64) | (w as u128)) % m128;
        }
        let r = rem as u64;
        if self.sign > 0 || r == 0 {
            r
        } else {
            m - r
        }
    }

    /// Exact division by positive `d: u64`, returning `(quotient, remainder_of_mag)`.
    pub fn div_rem_u64(&self, d: u64) -> (Self, u64) {
        debug_assert!(d > 0);
        if self.is_zero() {
            return (Self::zero(), 0);
        }
        let d128 = d as u128;
        let mut q = vec![0u64; self.limbs.len()];
        let mut rem = 0u128;
        for i in (0..self.limbs.len()).rev() {
            let cur = (rem << 64) | (self.limbs[i] as u128);
            q[i] = (cur / d128) as u64;
            rem = cur % d128;
        }
        let mut res = Self {
            sign: self.sign,
            limbs: q,
        };
        res.normalize();
        (res, rem as u64)
    }

    /// Division by positive `BigInt` via binary long division (used only for unscaling small dims & ratios).
    pub fn div_rem_pos(&self, divisor: &Self) -> (Self, Self) {
        debug_assert!(divisor.sign > 0);
        if self.is_zero() {
            return (Self::zero(), Self::zero());
        }
        let mut q = Self::zero();
        let mut r = Self::zero();
        let total_bits = self.bit_len();
        for bit_idx in (0..total_bits).rev() {
            r.shl_assign(1);
            let limb_idx = (bit_idx / 64) as usize;
            let bit_off = bit_idx % 64;
            if ((self.limbs[limb_idx] >> bit_off) & 1) != 0 {
                if r.is_zero() {
                    r = Self::one();
                } else {
                    r.limbs[0] |= 1;
                }
            }
            if Self::cmp_mag(&r.limbs, &divisor.limbs) != Ordering::Less {
                r.limbs = Self::sub_mag(&r.limbs, &divisor.limbs);
                r.normalize();
                let mut bit_val = Self::one();
                bit_val.shl_assign(bit_idx);
                q = q.add(&bit_val);
            }
        }
        if !q.is_zero() {
            q.sign = self.sign;
        }
        if !r.is_zero() {
            r.sign = self.sign;
        }
        (q, r)
    }

    /// Convert `self / 2^shift` to `f64` without overflow for arbitrary bit-lengths.
    pub fn to_f64_shifted(&self, shift: i32) -> f64 {
        if self.is_zero() {
            return 0.0;
        }
        let bl = self.bit_len() as i32;
        // Extract top 53..64 bits into a u64
        let top_idx = self.limbs.len() - 1;
        let top_limb = self.limbs[top_idx];
        let top_bits = 64 - top_limb.leading_zeros() as i32; // in 1..=64
        let val: f64;
        let exp: i32;
        if top_idx == 0 {
            val = top_limb as f64;
            exp = -shift;
        } else {
            let next_limb = self.limbs[top_idx - 1];
            // Combine top 64 bits
            let combined: u64 = if top_bits == 64 {
                top_limb
            } else {
                (top_limb << (64 - top_bits)) | (next_limb >> top_bits)
            };
            val = combined as f64;
            exp = (bl - 64) - shift;
        }
        let scaled = val * 2.0_f64.powi(exp);
        if self.sign < 0 {
            -scaled
        } else {
            scaled
        }
    }

    pub fn to_f64(&self) -> f64 {
        self.to_f64_shifted(0)
    }

    pub fn log2_abs(&self) -> f64 {
        if self.is_zero() {
            return f64::NEG_INFINITY;
        }
        let bl = self.bit_len() as i32;
        let shifted = self.abs().to_f64_shifted(bl - 53);
        (bl - 53) as f64 + shifted.log2()
    }

    pub fn to_u64_checked(&self) -> Option<u64> {
        if self.sign < 0 || self.limbs.len() > 1 {
            return None;
        }
        Some(*self.limbs.first().unwrap_or(&0))
    }

    pub fn to_i128_checked(&self) -> Option<i128> {
        if self.limbs.len() > 2 {
            return None;
        }
        let lo = *self.limbs.first().unwrap_or(&0) as u128;
        let hi = *self.limbs.get(1).unwrap_or(&0) as u128;
        let mag = lo | (hi << 64);
        if self.sign >= 0 {
            i128::try_from(mag).ok()
        } else if mag == (i128::MAX as u128) + 1 {
            Some(i128::MIN)
        } else {
            i128::try_from(mag).ok().map(|v| -v)
        }
    }

    /// Format as decimal string (used for exact rational audit output).
    pub fn to_decimal_string(&self) -> String {
        if self.is_zero() {
            return "0".to_string();
        }
        let mut cur = self.abs();
        let mut chunks: Vec<u64> = Vec::new();
        while !cur.is_zero() {
            let (q, r) = cur.div_rem_u64(1_000_000_000);
            chunks.push(r);
            cur = q;
        }
        let mut s = String::new();
        if self.sign < 0 {
            s.push('-');
        }
        if let Some(&last) = chunks.last() {
            s.push_str(&last.to_string());
            for &c in chunks[..chunks.len() - 1].iter().rev() {
                s.push_str(&format!("{c:09}"));
            }
        }
        s
    }

    /// Compute binomial coefficient C(n, k) exactly as `BigInt`.
    pub fn binomial(n: u64, k: u64) -> Self {
        if k > n {
            return Self::zero();
        }
        let kk = k.min(n - k);
        let mut acc = Self::one();
        for i in 1..=kk {
            acc = acc.mul_u64(n - kk + i);
            let (q, rem) = acc.div_rem_u64(i);
            debug_assert_eq!(rem, 0);
            acc = q;
        }
        acc
    }

    pub fn gcd(a: &Self, b: &Self) -> Self {
        let mut x = a.abs();
        let mut y = b.abs();
        while !y.is_zero() {
            let (_, r) = x.div_rem_pos(&y);
            x = y;
            y = r;
        }
        x
    }
}

/// Convert a finite `f64` (already rounded to integer) into exact `BigInt`.
pub fn f64_int_to_bigint(v: f64) -> BigInt {
    if v == 0.0 || !v.is_finite() {
        return BigInt::zero();
    }
    let neg = v < 0.0;
    let av = v.abs();
    if av < (1u64 << 53) as f64 {
        let u = av.round() as u64;
        let r = BigInt::from_u64(u);
        return if neg { r.neg() } else { r };
    }
    let bits = av.to_bits();
    let exp = ((bits >> 52) & 0x7ff) as i32 - 1023;
    let frac = (bits & ((1u64 << 52) - 1)) | (1u64 << 52);
    // value = frac * 2^(exp - 52)
    let shift = exp - 52;
    let mut r = BigInt::from_u64(frac);
    if shift > 0 {
        r.shl_assign(shift as u32);
    }
    if neg {
        r.neg()
    } else {
        r
    }
}

/// Exact integer square root `floor(sqrt(n))` for `u128`.
pub fn isqrt_u128(n: u128) -> u128 {
    if n <= 1 {
        return n;
    }
    let mut x = 1u128 << (128 - n.leading_zeros()).div_ceil(2);
    loop {
        let next = (x + n / x) >> 1;
        if next >= x {
            return x;
        }
        x = next;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bigint_basic_ops() {
        let a = BigInt::from_i128(1_000_000_000_000_000_000_000_000_000_007);
        let b = BigInt::from_i128(-987_654_321_098_765_432_109_876_543_211);
        let c = a.mul(&b);
        let (q, r) = c.div_rem_pos(&a);
        assert_eq!(q, b);
        assert!(r.is_zero());
        assert_eq!(a.rem_euclid_u64(97), (1_000_000_000_000_000_000_000_000_000_007u128 % 97) as u64);
    }

    #[test]
    fn bigint_binomial_and_decimal() {
        assert_eq!(BigInt::binomial(10, 3).to_decimal_string(), "120");
        assert_eq!(BigInt::binomial(50, 5).to_decimal_string(), "2118760");
    }
}
