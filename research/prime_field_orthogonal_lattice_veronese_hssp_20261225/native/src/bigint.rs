use std::cmp::Ordering;
use std::fmt;

/// Exact arbitrary-precision signed integer in base 2^32 (little-endian limbs).
/// Zero external dependencies, `#![forbid(unsafe_code)]`.
#[derive(Clone, Eq, PartialEq, Hash)]
pub struct BigInt {
    neg: bool,
    limbs: Vec<u32>,
}

impl fmt::Debug for BigInt {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if let Some(v) = self.to_i128() {
            write!(f, "{}", v)
        } else {
            write!(
                f,
                "{}0x[{} limbs]",
                if self.neg { "-" } else { "" },
                self.limbs.len()
            )
        }
    }
}

impl BigInt {
    #[inline]
    pub fn zero() -> Self {
        Self {
            neg: false,
            limbs: Vec::new(),
        }
    }

    #[inline]
    pub fn one() -> Self {
        Self {
            neg: false,
            limbs: vec![1],
        }
    }

    #[inline]
    pub fn from_u64(v: u64) -> Self {
        if v == 0 {
            return Self::zero();
        }
        let lo = v as u32;
        let hi = (v >> 32) as u32;
        if hi == 0 {
            Self {
                neg: false,
                limbs: vec![lo],
            }
        } else {
            Self {
                neg: false,
                limbs: vec![lo, hi],
            }
        }
    }

    #[inline]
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

    #[inline]
    pub fn from_i128(v: i128) -> Self {
        if v == 0 {
            return Self::zero();
        }
        let neg = v < 0;
        let mut mag = v.unsigned_abs();
        let mut limbs = Vec::with_capacity(4);
        while mag > 0 {
            limbs.push((mag & 0xffff_ffff) as u32);
            mag >>= 32;
        }
        Self { neg, limbs }
    }

    #[inline]
    fn normalize(&mut self) {
        while self.limbs.last() == Some(&0) {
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
    pub fn is_neg(&self) -> bool {
        self.neg && !self.limbs.is_empty()
    }

    #[inline]
    pub fn abs(&self) -> Self {
        Self {
            neg: false,
            limbs: self.limbs.clone(),
        }
    }

    #[inline]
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

    pub fn to_i128(&self) -> Option<i128> {
        if self.limbs.len() > 4 {
            return None;
        }
        let mut mag: u128 = 0;
        for &l in self.limbs.iter().rev() {
            mag = (mag << 32) | (l as u128);
        }
        if !self.neg {
            if mag <= i128::MAX as u128 {
                Some(mag as i128)
            } else {
                None
            }
        } else if mag == (i128::MAX as u128) + 1 {
            Some(i128::MIN)
        } else if mag <= i128::MAX as u128 {
            Some(-(mag as i128))
        } else {
            None
        }
    }

    pub fn to_f64(&self) -> f64 {
        let mut acc = 0.0_f64;
        for &l in self.limbs.iter().rev() {
            acc = acc * 4294967296.0 + (l as f64);
        }
        if self.neg { -acc } else { acc }
    }

    pub fn rem_u64_euclid(&self, m: u64) -> u64 {
        debug_assert!(m > 0);
        let mut rem: u128 = 0;
        let m128 = m as u128;
        for &l in self.limbs.iter().rev() {
            rem = ((rem << 32) | (l as u128)) % m128;
        }
        let r = rem as u64;
        if self.neg && r != 0 { m - r } else { r }
    }

    pub fn cmp_abs(&self, other: &Self) -> Ordering {
        if self.limbs.len() != other.limbs.len() {
            return self.limbs.len().cmp(&other.limbs.len());
        }
        for (&a, &b) in self.limbs.iter().rev().zip(other.limbs.iter().rev()) {
            if a != b {
                return a.cmp(&b);
            }
        }
        Ordering::Equal
    }

    fn add_abs(a: &[u32], b: &[u32], ops: &mut u64) -> Vec<u32> {
        let n = a.len().max(b.len());
        let mut out = Vec::with_capacity(n + 1);
        let mut carry: u64 = 0;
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
        *ops += n.max(1) as u64;
        out
    }

    /// Assumes |a| >= |b|.
    fn sub_abs(a: &[u32], b: &[u32], ops: &mut u64) -> Vec<u32> {
        let mut out = Vec::with_capacity(a.len());
        let mut borrow: i64 = 0;
        for (i, &av_u32) in a.iter().enumerate() {
            let av = av_u32 as i64;
            let bv = *b.get(i).unwrap_or(&0) as i64;
            let mut d = av - bv - borrow;
            if d < 0 {
                d += 1_i64 << 32;
                borrow = 1;
            } else {
                borrow = 0;
            }
            out.push(d as u32);
        }
        debug_assert_eq!(borrow, 0);
        while out.last() == Some(&0) {
            out.pop();
        }
        *ops += a.len().max(1) as u64;
        out
    }

    pub fn add_ops(&self, other: &Self, ops: &mut u64) -> Self {
        if self.is_zero() {
            return other.clone();
        }
        if other.is_zero() {
            return self.clone();
        }
        if self.neg == other.neg {
            let mut r = Self {
                neg: self.neg,
                limbs: Self::add_abs(&self.limbs, &other.limbs, ops),
            };
            r.normalize();
            r
        } else {
            match self.cmp_abs(other) {
                Ordering::Equal => Self::zero(),
                Ordering::Greater => {
                    let mut r = Self {
                        neg: self.neg,
                        limbs: Self::sub_abs(&self.limbs, &other.limbs, ops),
                    };
                    r.normalize();
                    r
                }
                Ordering::Less => {
                    let mut r = Self {
                        neg: other.neg,
                        limbs: Self::sub_abs(&other.limbs, &self.limbs, ops),
                    };
                    r.normalize();
                    r
                }
            }
        }
    }

    pub fn sub_ops(&self, other: &Self, ops: &mut u64) -> Self {
        if other.is_zero() {
            return self.clone();
        }
        let neg_other = Self {
            neg: !other.neg,
            limbs: other.limbs.clone(),
        };
        self.add_ops(&neg_other, ops)
    }

    pub fn mul_ops(&self, other: &Self, ops: &mut u64) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u32; self.limbs.len() + other.limbs.len()];
        for (i, &a) in self.limbs.iter().enumerate() {
            let a64 = a as u64;
            let mut carry: u64 = 0;
            for (j, &b) in other.limbs.iter().enumerate() {
                let prod = a64 * (b as u64) + (out[i + j] as u64) + carry;
                out[i + j] = prod as u32;
                carry = prod >> 32;
            }
            out[i + other.limbs.len()] = carry as u32;
        }
        *ops += (self.limbs.len() as u64) * (other.limbs.len() as u64);
        let mut r = Self {
            neg: self.neg ^ other.neg,
            limbs: out,
        };
        r.normalize();
        r
    }

    pub fn mul_u32_ops(&self, k: u32, ops: &mut u64) -> Self {
        if self.is_zero() || k == 0 {
            return Self::zero();
        }
        let k64 = k as u64;
        let mut out = Vec::with_capacity(self.limbs.len() + 1);
        let mut carry: u64 = 0;
        for &a in &self.limbs {
            let prod = (a as u64) * k64 + carry;
            out.push(prod as u32);
            carry = prod >> 32;
        }
        if carry > 0 {
            out.push(carry as u32);
        }
        *ops += self.limbs.len() as u64;
        let mut r = Self {
            neg: self.neg,
            limbs: out,
        };
        r.normalize();
        r
    }

    pub fn mul_u64_ops(&self, k: u64, ops: &mut u64) -> Self {
        if k <= u32::MAX as u64 {
            self.mul_u32_ops(k as u32, ops)
        } else {
            self.mul_ops(&Self::from_u64(k), ops)
        }
    }

    fn shl_bits_abs(limbs: &[u32], shift: u32) -> Vec<u32> {
        if limbs.is_empty() || shift == 0 {
            return limbs.to_vec();
        }
        let mut out = Vec::with_capacity(limbs.len() + 1);
        let mut carry: u32 = 0;
        for &l in limbs {
            out.push((l << shift) | carry);
            carry = l >> (32 - shift);
        }
        if carry > 0 {
            out.push(carry);
        }
        out
    }

    fn shr_bits_abs(limbs: &[u32], shift: u32) -> Vec<u32> {
        if limbs.is_empty() || shift == 0 {
            return limbs.to_vec();
        }
        let mut out = vec![0u32; limbs.len()];
        let mut carry: u32 = 0;
        for i in (0..limbs.len()).rev() {
            let l = limbs[i];
            out[i] = (l >> shift) | carry;
            carry = l << (32 - shift);
        }
        while out.last() == Some(&0) {
            out.pop();
        }
        out
    }

    /// Knuth Algorithm D unsigned division in base 2^32.
    fn div_rem_abs(u_in: &[u32], v_in: &[u32], ops: &mut u64) -> (Vec<u32>, Vec<u32>) {
        assert!(!v_in.is_empty(), "BigInt division by zero");
        if u_in.len() < v_in.len() {
            return (Vec::new(), u_in.to_vec());
        }
        if v_in.len() == 1 {
            let d = v_in[0] as u64;
            let mut q = vec![0u32; u_in.len()];
            let mut rem: u64 = 0;
            for i in (0..u_in.len()).rev() {
                let cur = (rem << 32) | (u_in[i] as u64);
                q[i] = (cur / d) as u32;
                rem = cur % d;
            }
            while q.last() == Some(&0) {
                q.pop();
            }
            *ops += u_in.len() as u64;
            let r = if rem == 0 { Vec::new() } else { vec![rem as u32] };
            return (q, r);
        }

        let n = v_in.len();
        let m = u_in.len() - n;
        let shift = v_in[n - 1].leading_zeros();

        let v = Self::shl_bits_abs(v_in, shift);
        let mut u = Self::shl_bits_abs(u_in, shift);
        if u.len() <= m + n {
            u.resize(m + n + 1, 0);
        }

        let vn1 = v[n - 1] as u64;
        let vn2 = v[n - 2] as u64;
        let base: u64 = 1u64 << 32;
        let mut q = vec![0u32; m + 1];

        for j in (0..=m).rev() {
            let num = ((u[j + n] as u64) << 32) | (u[j + n - 1] as u64);
            let mut qhat = num / vn1;
            let mut rhat = num % vn1;
            while qhat >= base || qhat * vn2 > (rhat << 32) + (u[j + n - 2] as u64) {
                qhat -= 1;
                rhat += vn1;
                if rhat >= base {
                    break;
                }
            }

            // Multiply and subtract qhat * v from u[j..=j+n]
            let mut borrow: i64 = 0;
            for i in 0..n {
                let p = qhat * (v[i] as u64);
                let sub = (u[j + i] as i64) - ((p & 0xffff_ffff) as i64) - borrow;
                u[j + i] = sub.rem_euclid(base as i64) as u32;
                borrow = (p >> 32) as i64 - sub.div_euclid(base as i64);
            }
            let sub_top = (u[j + n] as i64) - borrow;
            u[j + n] = sub_top.rem_euclid(base as i64) as u32;

            if sub_top < 0 {
                // Add back v
                qhat -= 1;
                let mut carry: u64 = 0;
                for i in 0..n {
                    let s = (u[j + i] as u64) + (v[i] as u64) + carry;
                    u[j + i] = s as u32;
                    carry = s >> 32;
                }
                u[j + n] = u[j + n].wrapping_add(carry as u32);
            }
            q[j] = qhat as u32;
        }

        *ops += ((m + 1) as u64) * (n as u64 + 1);
        while q.last() == Some(&0) {
            q.pop();
        }
        u.truncate(n);
        let mut r = Self::shr_bits_abs(&u, shift);
        while r.last() == Some(&0) {
            r.pop();
        }
        (q, r)
    }

    /// Truncating division `(q, r)` with `self = q * other + r`, `|r| < |other|`.
    pub fn div_rem_ops(&self, other: &Self, ops: &mut u64) -> (Self, Self) {
        assert!(!other.is_zero(), "BigInt division by zero");
        if self.is_zero() {
            return (Self::zero(), Self::zero());
        }
        let (ql, rl) = Self::div_rem_abs(&self.limbs, &other.limbs, ops);
        let mut q = Self {
            neg: self.neg ^ other.neg,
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

    /// Exact division asserting zero remainder.
    pub fn div_exact_ops(&self, other: &Self, ops: &mut u64) -> Self {
        let (q, r) = self.div_rem_ops(other, ops);
        debug_assert!(r.is_zero(), "expected exact division in Cohen LLL");
        q
    }

    /// Nearest-integer rounding `round(num / den)` for `den > 0`.
    /// Breaks half-way ties away from zero (`|2*r| >= den`).
    pub fn round_div_ops(num: &Self, den: &Self, ops: &mut u64) -> Self {
        debug_assert!(!den.is_zero() && !den.neg);
        if num.is_zero() {
            return Self::zero();
        }
        let (q_abs, r_abs) = Self::div_rem_abs(&num.limbs, &den.limbs, ops);
        let two_r = Self::shl_bits_abs(&r_abs, 1);
        let two_r_bi = Self {
            neg: false,
            limbs: two_r,
        };
        let mut q_bi = Self {
            neg: false,
            limbs: q_abs,
        };
        if two_r_bi.cmp_abs(den) != Ordering::Less {
            q_bi = q_bi.add_ops(&Self::one(), ops);
        }
        q_bi.neg = num.neg && !q_bi.is_zero();
        q_bi
    }

    /// Check `2 * |self| > den` for `den > 0`.
    pub fn twice_abs_gt(&self, den: &Self) -> bool {
        if self.is_zero() {
            return false;
        }
        let two_self = Self {
            neg: false,
            limbs: Self::shl_bits_abs(&self.limbs, 1),
        };
        two_self.cmp_abs(den) == Ordering::Greater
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
