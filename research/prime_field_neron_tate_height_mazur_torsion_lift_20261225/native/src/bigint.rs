use std::cmp::Ordering;
use std::fmt;

/// Arbitrary-precision signed integer in little-endian base 2^64 limbs.
/// Invariant: no trailing zero limbs; zero has `neg == false && limbs.is_empty()`.
#[derive(Clone, Eq, PartialEq, Hash)]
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

    pub fn from_i128(v: i128) -> Self {
        if v == 0 {
            return Self::zero();
        }
        let neg = v < 0;
        let mag = v.unsigned_abs();
        let lo = mag as u64;
        let hi = (mag >> 64) as u64;
        let limbs = if hi == 0 { vec![lo] } else { vec![lo, hi] };
        Self { neg, limbs }
    }

    #[inline]
    pub fn normalize(&mut self) {
        while let Some(&0) = self.limbs.last() {
            self.limbs.pop();
        }
        if self.limbs.is_empty() {
            self.neg = false;
        }
    }

    #[inline]
    pub fn is_zero(&self) -> bool {
        self.limbs.is_empty()
    }

    #[inline]
    pub fn is_one(&self) -> bool {
        !self.neg && self.limbs.len() == 1 && self.limbs[0] == 1
    }

    #[inline]
    pub fn is_neg(&self) -> bool {
        self.neg && !self.limbs.is_empty()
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

    pub fn bit_len(&self) -> usize {
        match self.limbs.last() {
            None => 0,
            Some(&top) => (self.limbs.len() - 1) * 64 + (64 - top.leading_zeros() as usize),
        }
    }

    pub fn trailing_zeros(&self) -> usize {
        for (i, &w) in self.limbs.iter().enumerate() {
            if w != 0 {
                return i * 64 + w.trailing_zeros() as usize;
            }
        }
        0
    }

    /// Exact non-overflowing log2(|self|) for arbitrarily large integers.
    pub fn log2_abs(&self) -> f64 {
        let bl = self.bit_len();
        if bl == 0 {
            return 0.0;
        }
        if bl <= 64 {
            return (self.limbs[0] as f64).log2();
        }
        let n = self.limbs.len();
        let top = self.limbs[n - 1];
        let next = self.limbs[n - 2];
        let lz = top.leading_zeros();
        let top64: u64 = if lz == 0 {
            top
        } else {
            (top << lz) | (next >> (64 - lz))
        };
        let frac = (top64 as f64) / ((1u64 << 63) as f64); // in [1.0, 2.0)
        ((bl - 1) as f64) + frac.log2()
    }

    pub fn ln_abs(&self) -> f64 {
        self.log2_abs() * std::f64::consts::LN_2
    }

    pub fn cmp_abs(&self, other: &Self) -> Ordering {
        match self.limbs.len().cmp(&other.limbs.len()) {
            Ordering::Equal => {
                for (&a, &b) in self.limbs.iter().rev().zip(other.limbs.iter().rev()) {
                    match a.cmp(&b) {
                        Ordering::Equal => continue,
                        ord => return ord,
                    }
                }
                Ordering::Equal
            }
            ord => ord,
        }
    }

    fn add_mag(a: &[u64], b: &[u64]) -> Vec<u64> {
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

    /// Requires a >= b in magnitude.
    fn sub_mag(a: &[u64], b: &[u64]) -> Vec<u64> {
        let mut out = Vec::with_capacity(a.len());
        let mut borrow: u128 = 0;
        for (i, &av_raw) in a.iter().enumerate() {
            let av = av_raw as u128;
            let bv = (*b.get(i).unwrap_or(&0) as u128) + borrow;
            if av >= bv {
                out.push((av - bv) as u64);
                borrow = 0;
            } else {
                out.push(((1u128 << 64) + av - bv) as u64);
                borrow = 1;
            }
        }
        while let Some(&0) = out.last() {
            out.pop();
        }
        out
    }

    pub fn add(&self, other: &Self) -> Self {
        if self.is_zero() {
            return other.clone();
        }
        if other.is_zero() {
            return self.clone();
        }
        if self.neg == other.neg {
            let mut r = Self {
                neg: self.neg,
                limbs: Self::add_mag(&self.limbs, &other.limbs),
            };
            r.normalize();
            r
        } else {
            match self.cmp_abs(other) {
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
        self.add(&other.neg())
    }

    pub fn mul(&self, other: &Self) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        let n = self.limbs.len();
        let m = other.limbs.len();
        let mut out = vec![0u64; n + m];
        for i in 0..n {
            let ai = self.limbs[i] as u128;
            let mut carry: u128 = 0;
            for j in 0..m {
                let prod = ai * (other.limbs[j] as u128) + (out[i + j] as u128) + carry;
                out[i + j] = prod as u64;
                carry = prod >> 64;
            }
            out[i + m] = carry as u64;
        }
        let mut r = Self {
            neg: self.neg ^ other.neg,
            limbs: out,
        };
        r.normalize();
        r
    }

    pub fn mul_u64(&self, k: u64) -> Self {
        if self.is_zero() || k == 0 {
            return Self::zero();
        }
        if k == 1 {
            return self.clone();
        }
        let mut out = Vec::with_capacity(self.limbs.len() + 1);
        let mut carry: u128 = 0;
        let ku = k as u128;
        for &w in &self.limbs {
            let p = (w as u128) * ku + carry;
            out.push(p as u64);
            carry = p >> 64;
        }
        if carry != 0 {
            out.push(carry as u64);
        }
        Self {
            neg: self.neg,
            limbs: out,
        }
    }

    pub fn shl_bits(&self, bits: usize) -> Self {
        if self.is_zero() || bits == 0 {
            return self.clone();
        }
        let word_shift = bits / 64;
        let bit_shift = bits % 64;
        let mut out = vec![0u64; self.limbs.len() + word_shift + usize::from(bit_shift > 0)];
        if bit_shift == 0 {
            for (i, &w) in self.limbs.iter().enumerate() {
                out[i + word_shift] = w;
            }
        } else {
            let mut carry = 0u64;
            for (i, &w) in self.limbs.iter().enumerate() {
                out[i + word_shift] = (w << bit_shift) | carry;
                carry = w >> (64 - bit_shift);
            }
            if carry != 0 {
                out[self.limbs.len() + word_shift] = carry;
            }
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
        let word_shift = bits / 64;
        let bit_shift = bits % 64;
        if word_shift >= self.limbs.len() {
            return Self::zero();
        }
        let rem_len = self.limbs.len() - word_shift;
        let mut out = vec![0u64; rem_len];
        if bit_shift == 0 {
            out.copy_from_slice(&self.limbs[word_shift..]);
        } else {
            for (i, slot) in out.iter_mut().enumerate().take(rem_len) {
                let lo = self.limbs[i + word_shift] >> bit_shift;
                let hi = if i + word_shift + 1 < self.limbs.len() {
                    self.limbs[i + word_shift + 1] << (64 - bit_shift)
                } else {
                    0
                };
                *slot = lo | hi;
            }
        }
        let mut r = Self {
            neg: self.neg,
            limbs: out,
        };
        r.normalize();
        r
    }

    pub fn shr_bits_in_place(&mut self, bits: usize) {
        if self.is_zero() || bits == 0 {
            return;
        }
        let word_shift = bits / 64;
        let bit_shift = bits % 64;
        if word_shift >= self.limbs.len() {
            self.limbs.clear();
            self.neg = false;
            return;
        }
        if word_shift > 0 {
            self.limbs.drain(0..word_shift);
        }
        if bit_shift > 0 {
            let len = self.limbs.len();
            for i in 0..len {
                let lo = self.limbs[i] >> bit_shift;
                let hi = if i + 1 < len {
                    self.limbs[i + 1] << (64 - bit_shift)
                } else {
                    0
                };
                self.limbs[i] = lo | hi;
            }
        }
        self.normalize();
    }

    /// Divide magnitude by u64 > 0, returning (quotient_mag, rem).
    pub fn div_rem_u64_abs(&self, d: u64) -> (Self, u64) {
        assert!(d != 0, "division by zero");
        if self.is_zero() {
            return (Self::zero(), 0);
        }
        let du = d as u128;
        let mut q = vec![0u64; self.limbs.len()];
        let mut rem: u128 = 0;
        for i in (0..self.limbs.len()).rev() {
            let cur = (rem << 64) | (self.limbs[i] as u128);
            q[i] = (cur / du) as u64;
            rem = cur % du;
        }
        let mut q_int = Self {
            neg: false,
            limbs: q,
        };
        q_int.normalize();
        (q_int, rem as u64)
    }

    /// Exact mathematical residue in `[0, p)` for prime / positive `p > 0`.
    pub fn rem_euclid_u64(&self, p: u64) -> u64 {
        assert!(p != 0, "modulus must be nonzero");
        if self.is_zero() {
            return 0;
        }
        let pu = p as u128;
        let mut rem: u128 = 0;
        for &w in self.limbs.iter().rev() {
            rem = ((rem << 64) | (w as u128)) % pu;
        }
        let r = rem as u64;
        if self.neg && r != 0 {
            p - r
        } else {
            r
        }
    }

    /// Knuth Algorithm D on base 2^32 limbs (exact, fast, zero overflow).
    fn div_rem_mag(u_limbs: &[u64], v_limbs: &[u64]) -> (Vec<u64>, Vec<u64>) {
        if v_limbs.len() == 1 {
            let d = v_limbs[0] as u128;
            let mut q = vec![0u64; u_limbs.len()];
            let mut rem: u128 = 0;
            for i in (0..u_limbs.len()).rev() {
                let cur = (rem << 64) | (u_limbs[i] as u128);
                q[i] = (cur / d) as u64;
                rem = cur % d;
            }
            while let Some(&0) = q.last() {
                q.pop();
            }
            let r = if rem == 0 { Vec::new() } else { vec![rem as u64] };
            return (q, r);
        }

        // Convert to base 2^32 little-endian limbs
        let to_u32 = |src: &[u64]| -> Vec<u32> {
            let mut out = Vec::with_capacity(src.len() * 2);
            for &w in src {
                out.push(w as u32);
                out.push((w >> 32) as u32);
            }
            while let Some(&0) = out.last() {
                out.pop();
            }
            out
        };
        let from_u32 = |src: &[u32]| -> Vec<u64> {
            let mut out = Vec::with_capacity(src.len().div_ceil(2));
            let mut i = 0;
            while i < src.len() {
                let lo = src[i] as u64;
                let hi = (*src.get(i + 1).unwrap_or(&0) as u64) << 32;
                out.push(lo | hi);
                i += 2;
            }
            while let Some(&0) = out.last() {
                out.pop();
            }
            out
        };

        let u32_raw = to_u32(u_limbs);
        let v32_raw = to_u32(v_limbs);
        let n = v32_raw.len();
        if u32_raw.len() < n {
            return (Vec::new(), u_limbs.to_vec());
        }
        let m = u32_raw.len() - n;

        // Normalize so top bit of v[n-1] is 1
        let shift = v32_raw[n - 1].leading_zeros();
        let mut vn = vec![0u32; n];
        if shift == 0 {
            vn.copy_from_slice(&v32_raw);
        } else {
            let mut carry = 0u32;
            for i in 0..n {
                vn[i] = (v32_raw[i] << shift) | carry;
                carry = v32_raw[i] >> (32 - shift);
            }
        }
        let mut un = vec![0u32; u32_raw.len() + 1];
        if shift == 0 {
            un[..u32_raw.len()].copy_from_slice(&u32_raw);
        } else {
            let mut carry = 0u32;
            for i in 0..u32_raw.len() {
                un[i] = (u32_raw[i] << shift) | carry;
                carry = u32_raw[i] >> (32 - shift);
            }
            un[u32_raw.len()] = carry;
        }

        let base: u64 = 1u64 << 32;
        let vn1 = vn[n - 1] as u64;
        let vn2 = vn[n - 2] as u64;
        let mut q = vec![0u32; m + 1];

        for j in (0..=m).rev() {
            let num = ((un[j + n] as u64) << 32) | (un[j + n - 1] as u64);
            let mut qhat = num / vn1;
            let mut rhat = num % vn1;
            while qhat >= base || qhat * vn2 > (rhat << 32) + (un[j + n - 2] as u64) {
                qhat -= 1;
                rhat += vn1;
                if rhat >= base {
                    break;
                }
            }
            // Multiply and subtract: un[j..=j+n] -= qhat * vn[0..n]
            let mut borrow: i128 = 0;
            for i in 0..n {
                let p = qhat * (vn[i] as u64);
                let t = (un[j + i] as i128) - ((p & 0xffff_ffff) as i128) - borrow;
                un[j + i] = t as u32;
                borrow = ((p >> 32) as i128) - (t >> 32);
            }
            let t = (un[j + n] as i128) - borrow;
            un[j + n] = t as u32;
            if t < 0 {
                qhat -= 1;
                let mut carry: u64 = 0;
                for i in 0..n {
                    let s = (un[j + i] as u64) + (vn[i] as u64) + carry;
                    un[j + i] = s as u32;
                    carry = s >> 32;
                }
                un[j + n] = un[j + n].wrapping_add(carry as u32);
            }
            q[j] = qhat as u32;
        }

        // Unnormalize remainder un[0..n]
        let mut r32 = vec![0u32; n];
        if shift == 0 {
            r32.copy_from_slice(&un[..n]);
        } else {
            for i in 0..n {
                let lo = un[i] >> shift;
                let hi = if i + 1 < n {
                    un[i + 1] << (32 - shift)
                } else {
                    0
                };
                r32[i] = lo | hi;
            }
        }
        (from_u32(&q), from_u32(&r32))
    }

    /// Truncating division: `self == q * rhs + r`, sign(r) == sign(self), |r| < |rhs|.
    pub fn div_rem(&self, rhs: &Self) -> (Self, Self) {
        assert!(!rhs.is_zero(), "BigInt division by zero");
        if self.is_zero() {
            return (Self::zero(), Self::zero());
        }
        match self.cmp_abs(rhs) {
            Ordering::Less => (Self::zero(), self.clone()),
            Ordering::Equal => (
                Self {
                    neg: self.neg ^ rhs.neg,
                    limbs: vec![1],
                },
                Self::zero(),
            ),
            Ordering::Greater => {
                let (ql, rl) = Self::div_rem_mag(&self.limbs, &rhs.limbs);
                let mut q = Self {
                    neg: self.neg ^ rhs.neg,
                    limbs: ql,
                };
                let mut r = Self {
                    neg: self.neg,
                    limbs: rl,
                };
                q.normalize();
                r.normalize();
                (q, r)
            }
        }
    }

    pub fn div_exact(&self, rhs: &Self) -> Self {
        let (q, r) = self.div_rem(rhs);
        debug_assert!(r.is_zero(), "div_exact had nonzero remainder");
        q
    }

    /// Stein's binary GCD (non-negative).
    pub fn gcd(&self, other: &Self) -> Self {
        if self.is_zero() {
            return other.abs();
        }
        if other.is_zero() {
            return self.abs();
        }
        let mut u = self.abs();
        let mut v = other.abs();
        let shift = u.trailing_zeros().min(v.trailing_zeros());
        u.shr_bits_in_place(u.trailing_zeros());
        loop {
            v.shr_bits_in_place(v.trailing_zeros());
            if u.cmp_abs(&v) == Ordering::Greater {
                std::mem::swap(&mut u, &mut v);
            }
            v.limbs = Self::sub_mag(&v.limbs, &u.limbs);
            v.normalize();
            if v.is_zero() {
                break;
            }
        }
        u.shl_bits(shift)
    }

    pub fn is_divisible_by(&self, d: &Self) -> bool {
        if d.is_zero() {
            return false;
        }
        if self.is_zero() {
            return true;
        }
        let (_, r) = self.div_rem(d);
        r.is_zero()
    }

    pub fn to_i64(&self) -> Option<i64> {
        if self.is_zero() {
            return Some(0);
        }
        if self.limbs.len() > 1 {
            return None;
        }
        let mag = self.limbs[0];
        if self.neg {
            if mag == (1u64 << 63) {
                Some(i64::MIN)
            } else if mag < (1u64 << 63) {
                Some(-(mag as i64))
            } else {
                None
            }
        } else if mag <= i64::MAX as u64 {
            Some(mag as i64)
        } else {
            None
        }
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

impl fmt::Debug for BigInt {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.is_zero() {
            return write!(f, "0");
        }
        if self.neg {
            write!(f, "-")?;
        }
        if let Some(v) = self.to_i64() {
            if self.neg {
                return write!(f, "{}", v.unsigned_abs());
            } else {
                return write!(f, "{v}");
            }
        }
        write!(f, "0x{:x}", self.limbs[self.limbs.len() - 1])?;
        for &w in self.limbs[..self.limbs.len() - 1].iter().rev() {
            write!(f, "{w:016x}")?;
        }
        Ok(())
    }
}

/// Reduced exact rational number `num / den` with `den > 0` and `gcd(|num|, den) == 1`.
#[derive(Clone, Eq, PartialEq, Debug)]
pub struct BigRat {
    pub num: BigInt,
    pub den: BigInt,
}

impl BigRat {
    pub fn zero() -> Self {
        Self {
            num: BigInt::zero(),
            den: BigInt::one(),
        }
    }

    pub fn one() -> Self {
        Self {
            num: BigInt::one(),
            den: BigInt::one(),
        }
    }

    pub fn from_int(num: BigInt) -> Self {
        Self {
            num,
            den: BigInt::one(),
        }
    }

    pub fn from_i64(v: i64) -> Self {
        Self::from_int(BigInt::from_i64(v))
    }

    pub fn new(mut num: BigInt, mut den: BigInt) -> Self {
        assert!(!den.is_zero(), "BigRat zero denominator");
        if num.is_zero() {
            return Self::zero();
        }
        if den.is_neg() {
            num = num.neg();
            den = den.neg();
        }
        if den.is_one() {
            return Self { num, den };
        }
        let g = num.gcd(&den);
        if !g.is_one() {
            num = num.div_exact(&g);
            den = den.div_exact(&g);
        }
        Self { num, den }
    }

    #[inline]
    pub fn is_zero(&self) -> bool {
        self.num.is_zero()
    }

    #[inline]
    pub fn is_integer(&self) -> bool {
        self.den.is_one()
    }

    pub fn neg(&self) -> Self {
        Self {
            num: self.num.neg(),
            den: self.den.clone(),
        }
    }

    pub fn abs(&self) -> Self {
        Self {
            num: self.num.abs(),
            den: self.den.clone(),
        }
    }

    pub fn add(&self, other: &Self) -> Self {
        if self.is_zero() {
            return other.clone();
        }
        if other.is_zero() {
            return self.clone();
        }
        if self.den == other.den {
            return Self::new(self.num.add(&other.num), self.den.clone());
        }
        let g = self.den.gcd(&other.den);
        if g.is_one() {
            let num = self.num.mul(&other.den).add(&other.num.mul(&self.den));
            let den = self.den.mul(&other.den);
            Self::new(num, den)
        } else {
            let d1 = self.den.div_exact(&g);
            let d2 = other.den.div_exact(&g);
            let num = self.num.mul(&d2).add(&other.num.mul(&d1));
            let den = self.den.mul(&d2);
            Self::new(num, den)
        }
    }

    pub fn sub(&self, other: &Self) -> Self {
        self.add(&other.neg())
    }

    pub fn mul(&self, other: &Self) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        let g1 = self.num.gcd(&other.den);
        let g2 = other.num.gcd(&self.den);
        let n1 = if g1.is_one() {
            self.num.clone()
        } else {
            self.num.div_exact(&g1)
        };
        let d2 = if g1.is_one() {
            other.den.clone()
        } else {
            other.den.div_exact(&g1)
        };
        let n2 = if g2.is_one() {
            other.num.clone()
        } else {
            other.num.div_exact(&g2)
        };
        let d1 = if g2.is_one() {
            self.den.clone()
        } else {
            self.den.div_exact(&g2)
        };
        Self {
            num: n1.mul(&n2),
            den: d1.mul(&d2),
        }
    }

    pub fn inv(&self) -> Self {
        assert!(!self.is_zero(), "BigRat inverse of zero");
        if self.num.is_neg() {
            Self {
                num: self.den.neg(),
                den: self.num.abs(),
            }
        } else {
            Self {
                num: self.den.clone(),
                den: self.num.clone(),
            }
        }
    }

    pub fn div(&self, other: &Self) -> Self {
        self.mul(&other.inv())
    }

    /// Nearest integer (round half away from zero) for LLL size reduction.
    pub fn round_nearest(&self) -> BigInt {
        if self.is_zero() {
            return BigInt::zero();
        }
        if self.den.is_one() {
            return self.num.clone();
        }
        let (q, r) = self.num.abs().div_rem(&self.den);
        let two_r = r.shl_bits(1);
        let mag = if two_r.cmp_abs(&self.den) != Ordering::Less {
            q.add(&BigInt::one())
        } else {
            q
        };
        if self.num.is_neg() {
            mag.neg()
        } else {
            mag
        }
    }

    /// Base-2 naive logarithmic Weil height log_2 max(|num|, den).
    pub fn h2(&self) -> f64 {
        if self.is_zero() {
            return 0.0;
        }
        let m = if self.num.cmp_abs(&self.den) == Ordering::Greater {
            &self.num
        } else {
            &self.den
        };
        m.log2_abs()
    }

    /// Natural logarithmic Weil height ln max(|num|, den).
    pub fn h_nat(&self) -> f64 {
        self.h2() * std::f64::consts::LN_2
    }

    pub fn max_bit_len(&self) -> usize {
        self.num.bit_len().max(self.den.bit_len())
    }

    /// Reduce rational modulo prime `p`; returns `None` iff `p | den`.
    pub fn mod_prime_u64(&self, p: u64) -> Option<u64> {
        let d = self.den.rem_euclid_u64(p);
        if d == 0 {
            return None;
        }
        let n = self.num.rem_euclid_u64(p);
        let inv_d = crate::ec_fp::inv_mod(d, p)?;
        Some((((n as u128) * (inv_d as u128)) % (p as u128)) as u64)
    }
}

impl Ord for BigRat {
    fn cmp(&self, other: &Self) -> Ordering {
        let lhs = self.num.mul(&other.den);
        let rhs = other.num.mul(&self.den);
        lhs.cmp(&rhs)
    }
}

impl PartialOrd for BigRat {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
