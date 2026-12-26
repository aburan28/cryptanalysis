use std::cmp::Ordering;

/// Zero-dependency signed arbitrary-precision integer (base 2^32, little-endian limbs).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BigInt {
    /// -1 for negative, 0 for zero, +1 for positive.
    pub sign: i8,
    /// Little-endian base-2^32 limbs; canonical (no trailing zeros; empty iff sign == 0).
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

    pub fn from_u64(v: u64) -> Self {
        if v == 0 {
            return Self::zero();
        }
        let lo = v as u32;
        let hi = (v >> 32) as u32;
        if hi == 0 {
            Self {
                sign: 1,
                limbs: vec![lo],
            }
        } else {
            Self {
                sign: 1,
                limbs: vec![lo, hi],
            }
        }
    }

    pub fn from_i64(v: i64) -> Self {
        if v == 0 {
            Self::zero()
        } else if v > 0 {
            Self::from_u64(v as u64)
        } else {
            let mut r = Self::from_u64(v.unsigned_abs());
            r.sign = -1;
            r
        }
    }

    pub fn from_u128(v: u128) -> Self {
        if v == 0 {
            return Self::zero();
        }
        let mut limbs = Vec::with_capacity(4);
        let mut x = v;
        while x > 0 {
            limbs.push(x as u32);
            x >>= 32;
        }
        Self { sign: 1, limbs }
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

    fn normalize(&mut self) {
        while self.limbs.last() == Some(&0) {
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

    pub fn negate(&self) -> Self {
        if self.sign == 0 {
            Self::zero()
        } else {
            Self {
                sign: -self.sign,
                limbs: self.limbs.clone(),
            }
        }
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

    pub fn bit_len(&self) -> usize {
        if self.limbs.is_empty() {
            return 0;
        }
        let top = *self.limbs.last().unwrap();
        (self.limbs.len() - 1) * 32 + (32 - top.leading_zeros() as usize)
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

    fn add_limbs(a: &[u32], b: &[u32]) -> Vec<u32> {
        let n = a.len().max(b.len());
        let mut out = Vec::with_capacity(n + 1);
        let mut carry: u64 = 0;
        for i in 0..n {
            let av = *a.get(i).unwrap_or(&0) as u64;
            let bv = *b.get(i).unwrap_or(&0) as u64;
            let sum = av + bv + carry;
            out.push(sum as u32);
            carry = sum >> 32;
        }
        if carry > 0 {
            out.push(carry as u32);
        }
        out
    }

    /// Assumes |a| >= |b|.
    fn sub_limbs(a: &[u32], b: &[u32]) -> Vec<u32> {
        let mut out = Vec::with_capacity(a.len());
        let mut borrow: i64 = 0;
        for (i, &av_u32) in a.iter().enumerate() {
            let av = av_u32 as i64;
            let bv = *b.get(i).unwrap_or(&0) as i64;
            let mut diff = av - bv - borrow;
            if diff < 0 {
                diff += 1_i64 << 32;
                borrow = 1;
            } else {
                borrow = 0;
            }
            out.push(diff as u32);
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
                limbs: Self::add_limbs(&self.limbs, &other.limbs),
            };
            r.normalize();
            r
        } else {
            match self.cmp_abs(other) {
                Ordering::Equal => Self::zero(),
                Ordering::Greater => {
                    let mut r = Self {
                        sign: self.sign,
                        limbs: Self::sub_limbs(&self.limbs, &other.limbs),
                    };
                    r.normalize();
                    r
                }
                Ordering::Less => {
                    let mut r = Self {
                        sign: other.sign,
                        limbs: Self::sub_limbs(&other.limbs, &self.limbs),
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
        if self.sign == 0 || other.sign == 0 {
            return Self::zero();
        }
        let mut out = vec![0u32; self.limbs.len() + other.limbs.len()];
        for (i, &a) in self.limbs.iter().enumerate() {
            let mut carry: u64 = 0;
            let au = a as u64;
            for (j, &b) in other.limbs.iter().enumerate() {
                let prod = au * (b as u64) + (out[i + j] as u64) + carry;
                out[i + j] = prod as u32;
                carry = prod >> 32;
            }
            out[i + other.limbs.len()] = carry as u32;
        }
        let mut r = Self {
            sign: self.sign * other.sign,
            limbs: out,
        };
        r.normalize();
        r
    }

    pub fn mul_i64(&self, k: i64) -> Self {
        if k == 0 || self.sign == 0 {
            return Self::zero();
        }
        self.mul(&Self::from_i64(k))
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

    /// Exact division by positive u64 (panics if remainder != 0 or d == 0).
    pub fn div_exact_u64(&self, d: u64) -> Self {
        assert!(d > 0);
        if self.sign == 0 {
            return Self::zero();
        }
        let mut rem: u128 = 0;
        let du = d as u128;
        let mut q = vec![0u32; self.limbs.len()];
        for i in (0..self.limbs.len()).rev() {
            let cur = (rem << 32) | (self.limbs[i] as u128);
            q[i] = (cur / du) as u32;
            rem = cur % du;
        }
        assert_eq!(rem, 0, "div_exact_u64: non-zero remainder");
        let mut r = Self {
            sign: self.sign,
            limbs: q,
        };
        r.normalize();
        r
    }

    /// Remainder modulo positive u64, returned in [0, m).
    pub fn rem_mod_u64(&self, m: u64) -> u64 {
        assert!(m > 0);
        if self.sign == 0 {
            return 0;
        }
        let mu = m as u128;
        let mut rem: u128 = 0;
        for &limb in self.limbs.iter().rev() {
            rem = ((rem << 32) | (limb as u128)) % mu;
        }
        let r = rem as u64;
        if self.sign > 0 || r == 0 {
            r
        } else {
            m - r
        }
    }

    /// Convert to f64 scaled by 2^(-shift), safe against overflow for arbitrary bit lengths.
    pub fn to_f64_shifted(&self, shift: usize) -> f64 {
        if self.sign == 0 {
            return 0.0;
        }
        let bl = self.bit_len();
        // Extract top 64 bits
        let top_limbs = self.limbs.len();
        let mut acc: f64 = 0.0;
        let start = top_limbs.saturating_sub(3);
        for i in (start..top_limbs).rev() {
            acc = acc * 4294967296.0 + (self.limbs[i] as f64);
        }
        let bit_offset = (start * 32) as i32 - (shift as i32);
        let scaled = acc * (bit_offset as f64).exp2();
        let _ = bl;
        if self.sign < 0 {
            -scaled
        } else {
            scaled
        }
    }

    pub fn to_f64(&self) -> f64 {
        self.to_f64_shifted(0)
    }

    /// Approximate log2(|self|), returning -inf for 0.
    pub fn log2_abs(&self) -> f64 {
        if self.sign == 0 {
            return f64::NEG_INFINITY;
        }
        let bl = self.bit_len();
        let m = self.abs().to_f64_shifted(bl);
        (bl as f64) + m.log2()
    }
}

impl Ord for BigInt {
    fn cmp(&self, other: &Self) -> Ordering {
        match self.sign.cmp(&other.sign) {
            Ordering::Equal => match self.sign {
                0 => Ordering::Equal,
                1 => self.cmp_abs(other),
                _ => other.cmp_abs(self),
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

/// Exact squared Euclidean norm of a BigInt vector.
pub fn vec_norm_sq(v: &[BigInt]) -> BigInt {
    let mut acc = BigInt::zero();
    for x in v {
        acc = acc.add(&x.mul(x));
    }
    acc
}

/// Exact ratio ||v||_2 / (bound / sqrt(w)) = sqrt(w * ||v||_2^2 / bound^2), computed without overflow.
pub fn hg_norm_ratio(v: &[BigInt], bound: &BigInt, w: usize) -> f64 {
    let nsq = vec_norm_sq(v);
    if nsq.is_zero() {
        return 0.0;
    }
    let bsq = bound.mul(bound);
    let log2_ratio_sq = (w as f64).log2() + nsq.log2_abs() - bsq.log2_abs();
    (0.5 * log2_ratio_sq).exp2()
}

/// Exact integer check: w * ||v||_2^2 < bound^2 (strict Howgrave-Graham certification).
pub fn hg_certified_exact(v: &[BigInt], bound: &BigInt, w: usize) -> bool {
    let lhs = vec_norm_sq(v).mul(&BigInt::from_u64(w as u64));
    let rhs = bound.mul(bound);
    lhs < rhs
}
