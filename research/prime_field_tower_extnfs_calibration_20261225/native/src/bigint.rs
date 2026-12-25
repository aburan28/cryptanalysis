#![forbid(unsafe_code)]

//! Zero-dependency unsigned arbitrary-precision integer arithmetic (`BigUint`)
//! with 40-base Miller-Rabin primality testing, cyclotomic `Phi_6`/`Phi_12`
//! divisibility verification, and non-pairing embedding-degree exclusion checks.

use std::cmp::Ordering;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BigUint {
    /// Little-endian base-2^32 limbs (no trailing zero limbs).
    limbs: Vec<u32>,
}

impl BigUint {
    pub fn zero() -> Self {
        Self { limbs: Vec::new() }
    }

    pub fn one() -> Self {
        Self { limbs: vec![1] }
    }

    pub fn from_u64(v: u64) -> Self {
        if v == 0 {
            Self::zero()
        } else if v <= u32::MAX as u64 {
            Self {
                limbs: vec![v as u32],
            }
        } else {
            Self {
                limbs: vec![v as u32, (v >> 32) as u32],
            }
        }
    }

    pub fn from_hex(s: &str) -> Self {
        let s = s.trim().trim_start_matches("0x").trim_start_matches("0X");
        let mut acc = Self::zero();
        for ch in s.chars() {
            let d = ch.to_digit(16).expect("valid hex digit");
            acc = acc.mul_u32(16).add_u32(d);
        }
        acc
    }

    fn trim(&mut self) {
        while self.limbs.last() == Some(&0) {
            self.limbs.pop();
        }
    }

    pub fn is_zero(&self) -> bool {
        self.limbs.is_empty()
    }

    pub fn is_one(&self) -> bool {
        self.limbs.len() == 1 && self.limbs[0] == 1
    }

    pub fn is_even(&self) -> bool {
        self.limbs.first().is_none_or(|&w| (w & 1) == 0)
    }

    pub fn bit_len(&self) -> usize {
        match self.limbs.last() {
            None => 0,
            Some(&top) => (self.limbs.len() - 1) * 32 + (32 - top.leading_zeros() as usize),
        }
    }

    pub fn bit(&self, idx: usize) -> bool {
        let w = idx / 32;
        let b = idx % 32;
        if w >= self.limbs.len() {
            false
        } else {
            ((self.limbs[w] >> b) & 1) == 1
        }
    }

    pub fn to_f64_log2(&self) -> f64 {
        let bl = self.bit_len();
        if bl == 0 {
            return f64::NEG_INFINITY;
        }
        if bl <= 64 {
            let mut val = 0u64;
            for (i, &w) in self.limbs.iter().enumerate() {
                val |= (w as u64) << (32 * i);
            }
            return (val as f64).log2();
        }
        // Take top 53 bits for high-precision log2
        let shift = bl - 53;
        let mut top = 0u64;
        for bit_pos in shift..bl {
            if self.bit(bit_pos) {
                top |= 1u64 << (bit_pos - shift);
            }
        }
        (top as f64).log2() + (shift as f64)
    }

    pub fn cmp_ref(&self, other: &Self) -> Ordering {
        if self.limbs.len() != other.limbs.len() {
            return self.limbs.len().cmp(&other.limbs.len());
        }
        for i in (0..self.limbs.len()).rev() {
            if self.limbs[i] != other.limbs[i] {
                return self.limbs[i].cmp(&other.limbs[i]);
            }
        }
        Ordering::Equal
    }

    pub fn add_u32(&self, rhs: u32) -> Self {
        let mut out = self.limbs.clone();
        let mut carry = rhs as u64;
        for w in &mut out {
            let sum = (*w as u64) + carry;
            *w = sum as u32;
            carry = sum >> 32;
            if carry == 0 {
                break;
            }
        }
        if carry > 0 {
            out.push(carry as u32);
        }
        let mut res = Self { limbs: out };
        res.trim();
        res
    }

    pub fn add(&self, other: &Self) -> Self {
        let n = self.limbs.len().max(other.limbs.len());
        let mut out = Vec::with_capacity(n + 1);
        let mut carry = 0u64;
        for i in 0..n {
            let a = *self.limbs.get(i).unwrap_or(&0) as u64;
            let b = *other.limbs.get(i).unwrap_or(&0) as u64;
            let sum = a + b + carry;
            out.push(sum as u32);
            carry = sum >> 32;
        }
        if carry > 0 {
            out.push(carry as u32);
        }
        let mut res = Self { limbs: out };
        res.trim();
        res
    }

    pub fn sub(&self, other: &Self) -> Self {
        assert!(
            self.cmp_ref(other) != Ordering::Less,
            "BigUint::sub underflow"
        );
        let mut out = Vec::with_capacity(self.limbs.len());
        let mut borrow = 0i64;
        for i in 0..self.limbs.len() {
            let a = self.limbs[i] as i64;
            let b = *other.limbs.get(i).unwrap_or(&0) as i64;
            let mut diff = a - b - borrow;
            if diff < 0 {
                diff += 1i64 << 32;
                borrow = 1;
            } else {
                borrow = 0;
            }
            out.push(diff as u32);
        }
        let mut res = Self { limbs: out };
        res.trim();
        res
    }

    pub fn mul_u32(&self, rhs: u32) -> Self {
        if self.is_zero() || rhs == 0 {
            return Self::zero();
        }
        let mut out = Vec::with_capacity(self.limbs.len() + 1);
        let mut carry = 0u64;
        for &w in &self.limbs {
            let prod = (w as u64) * (rhs as u64) + carry;
            out.push(prod as u32);
            carry = prod >> 32;
        }
        if carry > 0 {
            out.push(carry as u32);
        }
        let mut res = Self { limbs: out };
        res.trim();
        res
    }

    pub fn mul(&self, other: &Self) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u32; self.limbs.len() + other.limbs.len()];
        for (i, &a) in self.limbs.iter().enumerate() {
            let mut carry = 0u64;
            for (j, &b) in other.limbs.iter().enumerate() {
                let prod = (a as u64) * (b as u64) + (out[i + j] as u64) + carry;
                out[i + j] = prod as u32;
                carry = prod >> 32;
            }
            let mut k = i + other.limbs.len();
            while carry > 0 {
                let sum = (out[k] as u64) + carry;
                out[k] = sum as u32;
                carry = sum >> 32;
                k += 1;
            }
        }
        let mut res = Self { limbs: out };
        res.trim();
        res
    }

    pub fn shl1(&self) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        let mut out = Vec::with_capacity(self.limbs.len() + 1);
        let mut carry = 0u32;
        for &w in &self.limbs {
            out.push((w << 1) | carry);
            carry = w >> 31;
        }
        if carry > 0 {
            out.push(carry);
        }
        Self { limbs: out }
    }

    pub fn shr1(&self) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u32; self.limbs.len()];
        let mut carry = 0u32;
        for i in (0..self.limbs.len()).rev() {
            let w = self.limbs[i];
            out[i] = (w >> 1) | (carry << 31);
            carry = w & 1;
        }
        let mut res = Self { limbs: out };
        res.trim();
        res
    }

    pub fn div_rem(&self, divisor: &Self) -> (Self, Self) {
        assert!(!divisor.is_zero(), "division by zero");
        if self.cmp_ref(divisor) == Ordering::Less {
            return (Self::zero(), self.clone());
        }
        let nbits = self.bit_len();
        let mut q_limbs = vec![0u32; self.limbs.len()];
        let mut rem = Self::zero();
        for i in (0..nbits).rev() {
            rem = rem.shl1();
            if self.bit(i) {
                if rem.limbs.is_empty() {
                    rem.limbs.push(1);
                } else {
                    rem.limbs[0] |= 1;
                }
            }
            if rem.cmp_ref(divisor) != Ordering::Less {
                rem = rem.sub(divisor);
                q_limbs[i / 32] |= 1u32 << (i % 32);
            }
        }
        let mut q = Self { limbs: q_limbs };
        q.trim();
        (q, rem)
    }

    pub fn rem(&self, m: &Self) -> Self {
        self.div_rem(m).1
    }

    pub fn mul_mod(&self, other: &Self, m: &Self) -> Self {
        self.mul(other).rem(m)
    }

    pub fn mod_pow(&self, exp: &Self, m: &Self) -> Self {
        if m.is_one() {
            return Self::zero();
        }
        let mut base = self.rem(m);
        let mut res = Self::one();
        let nbits = exp.bit_len();
        for i in 0..nbits {
            if exp.bit(i) {
                res = res.mul_mod(&base, m);
            }
            base = base.mul_mod(&base, m);
        }
        res
    }

    pub fn mod_pow_u64(&self, mut exp: u64, m: &Self) -> Self {
        if m.is_one() {
            return Self::zero();
        }
        let mut base = self.rem(m);
        let mut res = Self::one();
        while exp > 0 {
            if (exp & 1) == 1 {
                res = res.mul_mod(&base, m);
            }
            base = base.mul_mod(&base, m);
            exp >>= 1;
        }
        res
    }

    /// 40-base deterministic Miller-Rabin primality test.
    pub fn is_probable_prime_mr40(&self) -> bool {
        if self.is_zero() || self.is_one() {
            return false;
        }
        let two = Self::from_u64(2);
        let three = Self::from_u64(3);
        if self == &two || self == &three {
            return true;
        }
        if self.is_even() {
            return false;
        }
        let bases: [u64; 40] = [
            2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83,
            89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157, 163, 167, 173,
        ];
        let n_minus_1 = self.sub(&Self::one());
        let mut d = n_minus_1.clone();
        let mut s = 0usize;
        while d.is_even() {
            d = d.shr1();
            s += 1;
        }
        for &a_u64 in &bases {
            let a = Self::from_u64(a_u64);
            if a.cmp_ref(self) != Ordering::Less {
                continue;
            }
            let mut x = a.mod_pow(&d, self);
            if x.is_one() || x == n_minus_1 {
                continue;
            }
            let mut composite = true;
            for _ in 1..s {
                x = x.mul_mod(&x, self);
                if x == n_minus_1 {
                    composite = false;
                    break;
                }
            }
            if composite {
                return false;
            }
        }
        true
    }
}

/// Certify pairing-curve embedding degree `k` (`k in {6, 12}`):
/// verifies `p` and `r` prime (MR40), `p^k == 1 (mod r)`, `p^j != 1 (mod r)` for proper divisors
/// `j | k`, and `Phi_k(p) == 0 (mod r)` (`p^2 - p + 1` for `k=6`, `p^4 - p^2 + 1` for `k=12`).
pub fn verify_pairing_embedding_degree(p: &BigUint, r: &BigUint, k: u64) -> (bool, bool, bool) {
    let primes_ok = p.is_probable_prime_mr40() && r.is_probable_prime_mr40();
    let pk_one = p.mod_pow_u64(k, r).is_one();
    let mut minimal = pk_one;
    for j in 1..k {
        if k.is_multiple_of(j) && p.mod_pow_u64(j, r).is_one() {
            minimal = false;
        }
    }
    let pm = p.rem(r);
    let p2 = pm.mul_mod(&pm, r);
    let phi_zero = match k {
        6 => {
            // p^2 - p + 1 == 0 (mod r) <=> p^2 + 1 == p (mod r)
            p2.add_u32(1).rem(r) == pm
        }
        12 => {
            // p^4 - p^2 + 1 == 0 (mod r) <=> p^4 + 1 == p^2 (mod r)
            let p4 = p2.mul_mod(&p2, r);
            p4.add_u32(1).rem(r) == p2
        }
        _ => false,
    };
    (primes_ok, minimal, phi_zero)
}

/// Certify non-pairing curve: checks `p` and `r` prime (MR40) and verifies
/// `p^k != 1 (mod r)` for every `1 <= k <= max_k` (incremental multiplication mod `r`).
pub fn verify_non_pairing_no_small_embedding(
    p: &BigUint,
    r: &BigUint,
    max_k: u64,
) -> (bool, bool) {
    let primes_ok = p.is_probable_prime_mr40() && r.is_probable_prime_mr40();
    let pm = p.rem(r);
    let mut cur = pm.clone();
    let mut no_hit = true;
    for _k in 1..=max_k {
        if cur.is_one() {
            no_hit = false;
            break;
        }
        cur = cur.mul_mod(&pm, r);
    }
    (primes_ok, no_hit)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_pairing_and_non_pairing_curves() {
        let p_bn =
            BigUint::from_hex("30644e72e131a029b85045b68181585d97816a916871ca8d3c208c16d87cfd47");
        let r_bn =
            BigUint::from_hex("30644e72e131a029b85045b68181585d2833e84879b9709143e1f593f0000001");
        assert_eq!(
            verify_pairing_embedding_degree(&p_bn, &r_bn, 12),
            (true, true, true)
        );

        let p_secp =
            BigUint::from_hex("fffffffffffffffffffffffffffffffffffffffffffffffffffffffefffffc2f");
        let r_secp =
            BigUint::from_hex("fffffffffffffffffffffffffffffffebaaedce6af48a03bbfd25e8cd0364141");
        assert_eq!(
            verify_non_pairing_no_small_embedding(&p_secp, &r_secp, 1024),
            (true, true)
        );
    }
}
