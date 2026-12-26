//! Zero-dependency exact arbitrary-precision signed integer (`BigInt`) and
//! rational (`BigRat`) arithmetic for Bareiss Laplacian elimination, p-adic
//! Tate curves, and characteristic-0 E(Q) Semaev S_3/S_4 controls.

use std::cmp::Ordering;
use std::fmt;

#[derive(Clone, Eq, PartialEq)]
pub struct BigInt {
    /// Sign: -1, 0, or +1. Zero always has `sign == 0` and empty `limbs`.
    sign: i8,
    /// Little-endian base-2^32 limbs, with no trailing zero limbs.
    limbs: Vec<u32>,
}

impl fmt::Debug for BigInt {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.to_dec_string())
    }
}

impl fmt::Display for BigInt {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.to_dec_string())
    }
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
        Self::from_i128(v as i128)
    }

    pub fn from_u64(v: u64) -> Self {
        if v == 0 {
            return Self::zero();
        }
        let lo = v as u32;
        let hi = (v >> 32) as u32;
        let limbs = if hi == 0 { vec![lo] } else { vec![lo, hi] };
        Self { sign: 1, limbs }
    }

    pub fn from_i128(v: i128) -> Self {
        if v == 0 {
            return Self::zero();
        }
        let sign = if v < 0 { -1 } else { 1 };
        let mut mag = v.unsigned_abs();
        let mut limbs = Vec::new();
        while mag > 0 {
            limbs.push(mag as u32);
            mag >>= 32;
        }
        Self { sign, limbs }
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

    pub fn is_pos(&self) -> bool {
        self.sign > 0
    }

    pub fn neg(&self) -> Self {
        Self {
            sign: -self.sign,
            limbs: self.limbs.clone(),
        }
    }

    pub fn abs(&self) -> Self {
        Self {
            sign: if self.sign == 0 { 0 } else { 1 },
            limbs: self.limbs.clone(),
        }
    }

    pub fn to_u64(&self) -> Option<u64> {
        if self.sign < 0 || self.limbs.len() > 2 {
            return None;
        }
        let lo = *self.limbs.first().unwrap_or(&0) as u64;
        let hi = *self.limbs.get(1).unwrap_or(&0) as u64;
        Some(lo | (hi << 32))
    }

    pub fn to_i128(&self) -> Option<i128> {
        if self.is_zero() {
            return Some(0);
        }
        if self.limbs.len() > 4 {
            return None;
        }
        let mut mag: u128 = 0;
        for (i, &w) in self.limbs.iter().enumerate() {
            mag |= (w as u128) << (32 * i);
        }
        if self.sign > 0 {
            if mag <= i128::MAX as u128 {
                Some(mag as i128)
            } else {
                None
            }
        } else {
            let max_neg = (i128::MAX as u128) + 1;
            if mag < max_neg {
                Some(-(mag as i128))
            } else if mag == max_neg {
                Some(i128::MIN)
            } else {
                None
            }
        }
    }

    pub fn bit_len(&self) -> usize {
        match self.limbs.last() {
            None => 0,
            Some(&top) => (self.limbs.len() - 1) * 32 + (32 - top.leading_zeros() as usize),
        }
    }

    pub fn to_f64_abs(&self) -> f64 {
        let mut acc = 0.0f64;
        for &w in self.limbs.iter().rev() {
            acc = acc * 4294967296.0 + (w as f64);
        }
        acc
    }

    pub fn log2_abs(&self) -> f64 {
        if self.is_zero() {
            return f64::NEG_INFINITY;
        }
        let n = self.limbs.len();
        if n <= 3 {
            return self.to_f64_abs().log2();
        }
        let top2 = ((*self.limbs.last().unwrap() as f64) * 4294967296.0)
            + (self.limbs[n - 2] as f64);
        top2.log2() + ((n - 2) as f64) * 32.0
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

    fn add_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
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

    /// Assumes `a >= b`.
    fn sub_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
        let mut out = Vec::with_capacity(a.len());
        let mut borrow = 0i64;
        for i in 0..a.len() {
            let av = a[i] as i64;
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
            return Self {
                sign: self.sign,
                limbs: Self::add_mag(&self.limbs, &other.limbs),
            };
        }
        match Self::cmp_mag(&self.limbs, &other.limbs) {
            Ordering::Equal => Self::zero(),
            Ordering::Greater => Self {
                sign: self.sign,
                limbs: Self::sub_mag(&self.limbs, &other.limbs),
            },
            Ordering::Less => Self {
                sign: other.sign,
                limbs: Self::sub_mag(&other.limbs, &self.limbs),
            },
        }
    }

    pub fn sub(&self, other: &Self) -> Self {
        self.add(&other.neg())
    }

    pub fn mul(&self, other: &Self) -> Self {
        if self.sign == 0 || other.sign == 0 {
            return Self::zero();
        }
        let mut out = vec![0u32; self.limbs.len() + other.limbs.len()];
        for (i, &a) in self.limbs.iter().enumerate() {
            let mut carry = 0u64;
            let av = a as u64;
            for (j, &b) in other.limbs.iter().enumerate() {
                let prod = av * (b as u64) + (out[i + j] as u64) + carry;
                out[i + j] = prod as u32;
                carry = prod >> 32;
            }
            out[i + other.limbs.len()] = carry as u32;
        }
        let mut res = Self {
            sign: self.sign * other.sign,
            limbs: out,
        };
        res.normalize();
        res
    }

    pub fn mul_u32(&self, k: u32) -> Self {
        if self.sign == 0 || k == 0 {
            return Self::zero();
        }
        let mut out = Vec::with_capacity(self.limbs.len() + 1);
        let mut carry = 0u64;
        let kv = k as u64;
        for &w in &self.limbs {
            let p = (w as u64) * kv + carry;
            out.push(p as u32);
            carry = p >> 32;
        }
        if carry > 0 {
            out.push(carry as u32);
        }
        Self {
            sign: self.sign,
            limbs: out,
        }
    }

    pub fn div_rem_u32(&self, d: u32) -> (Self, u32) {
        assert!(d != 0, "division by zero");
        if self.sign == 0 {
            return (Self::zero(), 0);
        }
        let mut q = vec![0u32; self.limbs.len()];
        let mut rem = 0u64;
        let dv = d as u64;
        for i in (0..self.limbs.len()).rev() {
            let cur = (rem << 32) | (self.limbs[i] as u64);
            q[i] = (cur / dv) as u32;
            rem = cur % dv;
        }
        let mut quo = Self {
            sign: self.sign,
            limbs: q,
        };
        quo.normalize();
        (quo, rem as u32)
    }

    fn shl1(&mut self) {
        if self.sign == 0 {
            return;
        }
        let mut carry = 0u32;
        for w in &mut self.limbs {
            let next_carry = *w >> 31;
            *w = (*w << 1) | carry;
            carry = next_carry;
        }
        if carry != 0 {
            self.limbs.push(carry);
        }
    }

    fn get_bit(&self, bit: usize) -> bool {
        let word = bit / 32;
        let off = bit % 32;
        if word >= self.limbs.len() {
            false
        } else {
            ((self.limbs[word] >> off) & 1) != 0
        }
    }

    fn set_bit(&mut self, bit: usize) {
        let word = bit / 32;
        let off = bit % 32;
        if self.limbs.len() <= word {
            self.limbs.resize(word + 1, 0);
        }
        self.limbs[word] |= 1u32 << off;
        self.sign = 1;
    }

    /// Truncating division returning `(q, r)` with `self == q * rhs + r`,
    /// `|r| < |rhs|`, and `r` having the sign of `self` (or 0).
    pub fn div_rem(&self, rhs: &Self) -> (Self, Self) {
        assert!(!rhs.is_zero(), "BigInt division by zero");
        if self.is_zero() {
            return (Self::zero(), Self::zero());
        }
        if rhs.limbs.len() == 1 {
            let (mut q, r_u32) = self.div_rem_u32(rhs.limbs[0]);
            if rhs.sign < 0 {
                q = q.neg();
            }
            let r = if r_u32 == 0 {
                Self::zero()
            } else {
                Self {
                    sign: self.sign,
                    limbs: vec![r_u32],
                }
            };
            return (q, r);
        }
        let ord = Self::cmp_mag(&self.limbs, &rhs.limbs);
        if ord == Ordering::Less {
            return (Self::zero(), self.clone());
        }
        if ord == Ordering::Equal {
            let q = Self {
                sign: self.sign * rhs.sign,
                limbs: vec![1],
            };
            return (q, Self::zero());
        }

        let a_abs = self.abs();
        let b_abs = rhs.abs();
        let nbits = a_abs.bit_len();
        let mut q = Self::zero();
        let mut r = Self::zero();
        for bit in (0..nbits).rev() {
            r.shl1();
            if a_abs.get_bit(bit) {
                if r.is_zero() {
                    r = Self::one();
                } else {
                    r.limbs[0] |= 1;
                }
            }
            if Self::cmp_mag(&r.limbs, &b_abs.limbs) != Ordering::Less {
                r = Self {
                    sign: 1,
                    limbs: Self::sub_mag(&r.limbs, &b_abs.limbs),
                };
                r.normalize();
                q.set_bit(bit);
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

    pub fn div_exact(&self, rhs: &Self) -> Self {
        let (q, r) = self.div_rem(rhs);
        assert!(
            r.is_zero(),
            "div_exact remainder nonzero: {} / {} -> rem {}",
            self,
            rhs,
            r
        );
        q
    }

    /// Euclidean remainder in `[0, m - 1]` for `m > 0`.
    pub fn rem_euclid(&self, m: &Self) -> Self {
        assert!(m.is_pos(), "modulus must be positive");
        let (_, r) = self.div_rem(m);
        if r.is_neg() {
            r.add(m)
        } else {
            r
        }
    }

    pub fn gcd(a: &Self, b: &Self) -> Self {
        let mut x = a.abs();
        let mut y = b.abs();
        while !y.is_zero() {
            let (_, r) = x.div_rem(&y);
            x = y;
            y = r;
        }
        x
    }

    /// Returns `(g, x, y)` with `g >= 0` and `a*x + b*y = g`.
    pub fn extended_gcd(a: &Self, b: &Self) -> (Self, Self, Self) {
        let mut old_r = a.clone();
        let mut r = b.clone();
        let mut old_s = Self::one();
        let mut s = Self::zero();
        let mut old_t = Self::zero();
        let mut t = Self::one();
        while !r.is_zero() {
            let (q, rem) = old_r.div_rem(&r);
            old_r = r;
            r = rem;
            let ns = old_s.sub(&q.mul(&s));
            old_s = s;
            s = ns;
            let nt = old_t.sub(&q.mul(&t));
            old_t = t;
            t = nt;
        }
        if old_r.is_neg() {
            (old_r.neg(), old_s.neg(), old_t.neg())
        } else {
            (old_r, old_s, old_t)
        }
    }

    pub fn mod_inv(&self, m: &Self) -> Option<Self> {
        let (g, x, _) = Self::extended_gcd(&self.rem_euclid(m), m);
        if g == Self::one() {
            Some(x.rem_euclid(m))
        } else {
            None
        }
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

    /// Exact ell-adic valuation for prime `ell >= 2` on nonzero integer.
    pub fn v_ell(&self, ell: u32) -> i32 {
        assert!(!self.is_zero(), "v_ell(0) is infinite");
        let mut cur = self.abs();
        let mut v = 0i32;
        loop {
            let (q, r) = cur.div_rem_u32(ell);
            if r == 0 {
                v += 1;
                cur = q;
            } else {
                break;
            }
        }
        v
    }

    pub fn to_dec_string(&self) -> String {
        if self.is_zero() {
            return "0".to_string();
        }
        let mut cur = self.abs();
        let mut chunks = Vec::new();
        while !cur.is_zero() {
            let (q, rem) = cur.div_rem_u32(1_000_000_000);
            chunks.push(rem);
            cur = q;
        }
        let mut s = String::new();
        if self.sign < 0 {
            s.push('-');
        }
        if let Some(&top) = chunks.last() {
            s.push_str(&top.to_string());
        }
        for &c in chunks.iter().rev().skip(1) {
            s.push_str(&format!("{:09}", c));
        }
        s
    }
}

impl Ord for BigInt {
    fn cmp(&self, other: &Self) -> Ordering {
        if self.sign != other.sign {
            return self.sign.cmp(&other.sign);
        }
        match self.sign {
            0 => Ordering::Equal,
            1 => Self::cmp_mag(&self.limbs, &other.limbs),
            _ => Self::cmp_mag(&other.limbs, &self.limbs),
        }
    }
}

impl PartialOrd for BigInt {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

/// Exact reduced rational number `num / den` with `den > 0` and `gcd(|num|, den) == 1`.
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

    pub fn from_i64(n: i64) -> Self {
        Self {
            num: BigInt::from_i64(n),
            den: BigInt::one(),
        }
    }

    pub fn new(num: BigInt, den: BigInt) -> Self {
        assert!(!den.is_zero(), "zero denominator");
        if num.is_zero() {
            return Self::zero();
        }
        let (n, d) = if den.is_neg() {
            (num.neg(), den.neg())
        } else {
            (num, den)
        };
        let g = BigInt::gcd(&n, &d);
        if g == BigInt::one() {
            Self { num: n, den: d }
        } else {
            Self {
                num: n.div_exact(&g),
                den: d.div_exact(&g),
            }
        }
    }

    pub fn is_zero(&self) -> bool {
        self.num.is_zero()
    }

    pub fn neg(&self) -> Self {
        Self {
            num: self.num.neg(),
            den: self.den.clone(),
        }
    }

    pub fn add(&self, o: &Self) -> Self {
        Self::new(
            self.num.mul(&o.den).add(&o.num.mul(&self.den)),
            self.den.mul(&o.den),
        )
    }

    pub fn sub(&self, o: &Self) -> Self {
        Self::new(
            self.num.mul(&o.den).sub(&o.num.mul(&self.den)),
            self.den.mul(&o.den),
        )
    }

    pub fn mul(&self, o: &Self) -> Self {
        Self::new(self.num.mul(&o.num), self.den.mul(&o.den))
    }

    pub fn div(&self, o: &Self) -> Self {
        assert!(!o.is_zero(), "BigRat division by zero");
        Self::new(self.num.mul(&o.den), self.den.mul(&o.num))
    }

    pub fn pow_u32(&self, e: u32) -> Self {
        Self {
            num: self.num.pow_u32(e),
            den: self.den.pow_u32(e),
        }
    }

    pub fn v_ell(&self, ell: u32) -> i32 {
        assert!(!self.is_zero(), "v_ell(0) is infinite");
        self.num.v_ell(ell) - self.den.v_ell(ell)
    }
}
