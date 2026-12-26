#![forbid(unsafe_code)]

use std::cmp::Ordering;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BigUint {
    limbs: Vec<u64>, // little-endian base 2^64, no trailing zeros
}

impl BigUint {
    pub fn zero() -> Self {
        Self { limbs: Vec::new() }
    }

    pub fn from_u64(v: u64) -> Self {
        if v == 0 {
            Self::zero()
        } else {
            Self { limbs: vec![v] }
        }
    }

    pub fn pow2(exp: usize) -> Self {
        let word = exp / 64;
        let bit = exp % 64;
        let mut limbs = vec![0u64; word + 1];
        limbs[word] = 1u64 << bit;
        Self { limbs }
    }

    pub fn is_zero(&self) -> bool {
        self.limbs.is_empty()
    }

    pub fn is_one(&self) -> bool {
        self.limbs.len() == 1 && self.limbs[0] == 1
    }

    fn normalize(&mut self) {
        while self.limbs.last() == Some(&0) {
            self.limbs.pop();
        }
    }

    pub fn bit_len(&self) -> usize {
        if let Some(&top) = self.limbs.last() {
            (self.limbs.len() - 1) * 64 + (64 - top.leading_zeros() as usize)
        } else {
            0
        }
    }

    pub fn get_bit(&self, idx: usize) -> bool {
        let w = idx / 64;
        if w >= self.limbs.len() {
            false
        } else {
            ((self.limbs[w] >> (idx % 64)) & 1) != 0
        }
    }

    pub fn set_bit(&mut self, idx: usize) {
        let w = idx / 64;
        if w >= self.limbs.len() {
            self.limbs.resize(w + 1, 0);
        }
        self.limbs[w] |= 1u64 << (idx % 64);
    }

    pub fn shl1(&mut self) {
        let mut carry = 0u64;
        for limb in &mut self.limbs {
            let next = *limb >> 63;
            *limb = (*limb << 1) | carry;
            carry = next;
        }
        if carry != 0 {
            self.limbs.push(carry);
        }
    }

    pub fn add(&self, other: &Self) -> Self {
        let n = self.limbs.len().max(other.limbs.len());
        let mut out = Vec::with_capacity(n + 1);
        let mut carry = 0u128;
        for i in 0..n {
            let a = if i < self.limbs.len() {
                self.limbs[i] as u128
            } else {
                0
            };
            let b = if i < other.limbs.len() {
                other.limbs[i] as u128
            } else {
                0
            };
            let sum = a + b + carry;
            out.push(sum as u64);
            carry = sum >> 64;
        }
        if carry != 0 {
            out.push(carry as u64);
        }
        let mut r = Self { limbs: out };
        r.normalize();
        r
    }

    pub fn sub(&self, other: &Self) -> Self {
        assert!(self.cmp(other) != Ordering::Less, "BigUint underflow");
        let mut out = Vec::with_capacity(self.limbs.len());
        let mut borrow = 0i128;
        for i in 0..self.limbs.len() {
            let a = self.limbs[i] as i128;
            let b = if i < other.limbs.len() {
                other.limbs[i] as i128
            } else {
                0
            };
            let mut diff = a - b - borrow;
            if diff < 0 {
                diff += 1i128 << 64;
                borrow = 1;
            } else {
                borrow = 0;
            }
            out.push(diff as u64);
        }
        let mut r = Self { limbs: out };
        r.normalize();
        r
    }

    pub fn mul_u64(&self, k: u64) -> Self {
        if self.is_zero() || k == 0 {
            return Self::zero();
        }
        let mut out = Vec::with_capacity(self.limbs.len() + 1);
        let mut carry = 0u128;
        for &a in &self.limbs {
            let prod = (a as u128) * (k as u128) + carry;
            out.push(prod as u64);
            carry = prod >> 64;
        }
        if carry != 0 {
            out.push(carry as u64);
        }
        let mut r = Self { limbs: out };
        r.normalize();
        r
    }

    pub fn div_rem(&self, divisor: &Self) -> (Self, Self) {
        assert!(!divisor.is_zero(), "division by zero");
        if self.cmp(divisor) == Ordering::Less {
            return (Self::zero(), self.clone());
        }
        let mut q = Self::zero();
        let mut r = Self::zero();
        let bits = self.bit_len();
        for i in (0..bits).rev() {
            r.shl1();
            if self.get_bit(i) {
                if r.limbs.is_empty() {
                    r.limbs.push(1);
                } else {
                    r.limbs[0] |= 1;
                }
            }
            if r.cmp(divisor) != Ordering::Less {
                r = r.sub(divisor);
                q.set_bit(i);
            }
        }
        q.normalize();
        r.normalize();
        (q, r)
    }

    pub fn gcd(a: &Self, b: &Self) -> Self {
        let mut x = a.clone();
        let mut y = b.clone();
        while !y.is_zero() {
            let (_, r) = x.div_rem(&y);
            x = y;
            y = r;
        }
        x
    }

    pub fn from_dec_str(s: &str) -> Self {
        let mut acc = Self::zero();
        for ch in s.bytes() {
            assert!(ch.is_ascii_digit(), "non-digit in BigUint::from_dec_str");
            acc = acc.mul_u64(10).add(&Self::from_u64((ch - b'0') as u64));
        }
        acc
    }

    pub fn to_dec_str(&self) -> String {
        if self.is_zero() {
            return "0".to_string();
        }
        let ten_9 = Self::from_u64(1_000_000_000);
        let mut cur = self.clone();
        let mut chunks = Vec::new();
        while !cur.is_zero() {
            let (q, r) = cur.div_rem(&ten_9);
            let rv = if r.limbs.is_empty() { 0 } else { r.limbs[0] };
            chunks.push(rv);
            cur = q;
        }
        let mut out = format!("{}", chunks.pop().unwrap());
        while let Some(c) = chunks.pop() {
            out.push_str(&format!("{c:09}"));
        }
        out
    }

    pub fn to_f64(&self) -> f64 {
        let mut acc = 0.0f64;
        let two64 = 18446744073709551616.0f64;
        for &limb in self.limbs.iter().rev() {
            acc = acc * two64 + (limb as f64);
        }
        acc
    }

    pub fn log2_f64(&self) -> f64 {
        let bl = self.bit_len();
        if bl == 0 {
            return f64::NEG_INFINITY;
        }
        if bl <= 53 {
            return self.to_f64().log2();
        }
        // Extract top 53 bits for accurate log2 even for 400-bit integers
        let shift = bl - 53;
        let mut top = 0u64;
        for i in 0..53 {
            if self.get_bit(shift + i) {
                top |= 1u64 << i;
            }
        }
        (shift as f64) + (top as f64).log2()
    }
}

impl Ord for BigUint {
    fn cmp(&self, other: &Self) -> Ordering {
        match self.limbs.len().cmp(&other.limbs.len()) {
            Ordering::Equal => {
                for i in (0..self.limbs.len()).rev() {
                    match self.limbs[i].cmp(&other.limbs[i]) {
                        Ordering::Equal => continue,
                        ord => return ord,
                    }
                }
                Ordering::Equal
            }
            ord => ord,
        }
    }
}

impl PartialOrd for BigUint {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BigInt {
    neg: bool,
    mag: BigUint,
}

impl BigInt {
    pub fn from_i64(v: i64) -> Self {
        if v < 0 {
            Self {
                neg: true,
                mag: BigUint::from_u64(v.unsigned_abs()),
            }
        } else {
            Self {
                neg: false,
                mag: BigUint::from_u64(v as u64),
            }
        }
    }

    pub fn from_biguint(mag: BigUint) -> Self {
        Self { neg: false, mag }
    }

    pub fn negate(&self) -> Self {
        if self.mag.is_zero() {
            self.clone()
        } else {
            Self {
                neg: !self.neg,
                mag: self.mag.clone(),
            }
        }
    }

    pub fn add(&self, other: &Self) -> Self {
        if self.neg == other.neg {
            Self {
                neg: self.neg && !self.mag.is_zero() || other.neg && !other.mag.is_zero(),
                mag: self.mag.add(&other.mag),
            }
        } else {
            match self.mag.cmp(&other.mag) {
                Ordering::Equal => Self::from_i64(0),
                Ordering::Greater => Self {
                    neg: self.neg,
                    mag: self.mag.sub(&other.mag),
                },
                Ordering::Less => Self {
                    neg: other.neg,
                    mag: other.mag.sub(&self.mag),
                },
            }
        }
    }

    pub fn sub(&self, other: &Self) -> Self {
        self.add(&other.negate())
    }

    pub fn mul_i64(&self, k: i64) -> Self {
        if k == 0 || self.mag.is_zero() {
            return Self::from_i64(0);
        }
        Self {
            neg: self.neg ^ (k < 0),
            mag: self.mag.mul_u64(k.unsigned_abs()),
        }
    }

    pub fn to_biguint(&self) -> BigUint {
        assert!(!self.neg || self.mag.is_zero(), "negative BigInt");
        self.mag.clone()
    }
}

/// Exact Weil recursion: #E(F_{q^k}) for q = 2^q_exp and trace t over F_q.
pub fn weil_order_pow2(t: i64, q_exp: usize, k: usize) -> BigUint {
    let q = BigInt::from_biguint(BigUint::pow2(q_exp));
    let mut s_prev = BigInt::from_i64(2);
    let mut s_cur = BigInt::from_i64(t);
    let q_u64 = 1u64 << q_exp;
    assert!(q_exp < 63);
    for _ in 1..k {
        let next = s_cur.mul_i64(t).sub(&s_prev.mul_i64(q_u64 as i64));
        s_prev = s_cur;
        s_cur = next;
    }
    let _ = q;
    let qk_plus_1 = BigInt::from_biguint(BigUint::pow2(q_exp * k).add(&BigUint::from_u64(1)));
    qk_plus_1.sub(&s_cur).to_biguint()
}
