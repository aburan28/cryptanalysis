//! Exact arbitrary-precision signed integer (`BigInt`), reduced rational (`BigRat`),
//! and exact `E(Q)` Weierstrass elliptic-curve arithmetic for Panel 1A positive controls.

use std::cmp::Ordering;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BigInt {
    /// True if strictly negative (zero always has `neg = false` and `limbs = []`).
    neg: bool,
    /// Little-endian base-2^32 limbs, with no trailing zero limbs.
    limbs: Vec<u32>,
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

    pub fn from_i64(v: i64) -> Self {
        if v == 0 {
            return Self::zero();
        }
        let neg = v < 0;
        let mag = v.unsigned_abs();
        let lo = mag as u32;
        let hi = (mag >> 32) as u32;
        let limbs = if hi == 0 { vec![lo] } else { vec![lo, hi] };
        Self { neg, limbs }
    }

    pub fn is_zero(&self) -> bool {
        self.limbs.is_empty()
    }

    pub fn is_neg(&self) -> bool {
        self.neg && !self.limbs.is_empty()
    }

    pub fn is_one(&self) -> bool {
        !self.neg && self.limbs.len() == 1 && self.limbs[0] == 1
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

    fn normalize(&mut self) {
        while self.limbs.last() == Some(&0) {
            self.limbs.pop();
        }
        if self.limbs.is_empty() {
            self.neg = false;
        }
    }

    pub fn bit_len(&self) -> usize {
        if let Some(&top) = self.limbs.last() {
            (self.limbs.len() - 1) * 32 + (32 - top.leading_zeros() as usize)
        } else {
            0
        }
    }

    /// Natural log `ln(|self|)` for non-zero integers, accurate to `< 1e-14`.
    pub fn ln_abs(&self) -> f64 {
        if self.is_zero() {
            return 0.0;
        }
        let n = self.limbs.len();
        if n == 1 {
            return (self.limbs[0] as f64).ln();
        }
        if n == 2 {
            let val = ((self.limbs[1] as u64) << 32) | (self.limbs[0] as u64);
            return (val as f64).ln();
        }
        let top = self.limbs[n - 1] as f64;
        let mid = self.limbs[n - 2] as f64;
        let lo = self.limbs[n - 3] as f64;
        let mant = top + mid * (1.0 / 4294967296.0) + lo * (1.0 / 18446744073709551616.0);
        mant.ln() + ((n - 1) as f64) * 32.0 * std::f64::consts::LN_2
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
        let len = a.len().max(b.len());
        let mut out = Vec::with_capacity(len + 1);
        let mut carry: u64 = 0;
        for i in 0..len {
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

    /// Requires `cmp_mag(a, b) != Less`.
    fn sub_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
        let mut out = Vec::with_capacity(a.len());
        let mut borrow: i64 = 0;
        for (i, &av_u32) in a.iter().enumerate() {
            let av = av_u32 as i64;
            let bv = *b.get(i).unwrap_or(&0) as i64;
            let mut diff = av - bv - borrow;
            if diff < 0 {
                diff += 1i64 << 32;
                borrow = 1;
            } else {
                borrow = 0;
            }
            out.push(diff as u32);
        }
        while out.last() == Some(&0) {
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
            match Self::cmp_mag(&self.limbs, &other.limbs) {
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
        let mut out = vec![0u32; self.limbs.len() + other.limbs.len()];
        for (i, &av) in self.limbs.iter().enumerate() {
            let mut carry: u64 = 0;
            let a64 = av as u64;
            for (j, &bv) in other.limbs.iter().enumerate() {
                let prod = a64 * (bv as u64) + (out[i + j] as u64) + carry;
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
        let mut r = Self {
            neg: self.neg ^ other.neg,
            limbs: out,
        };
        r.normalize();
        r
    }

    fn trailing_zeros_mag(a: &[u32]) -> usize {
        for (i, &w) in a.iter().enumerate() {
            if w != 0 {
                return i * 32 + w.trailing_zeros() as usize;
            }
        }
        0
    }

    fn shr_mag(a: &[u32], bits: usize) -> Vec<u32> {
        let word_shift = bits / 32;
        let bit_shift = bits % 32;
        if word_shift >= a.len() {
            return Vec::new();
        }
        let mut out = Vec::with_capacity(a.len() - word_shift);
        if bit_shift == 0 {
            out.extend_from_slice(&a[word_shift..]);
        } else {
            let mut prev = a[word_shift] >> bit_shift;
            for &w in &a[word_shift + 1..] {
                out.push(prev | (w << (32 - bit_shift)));
                prev = w >> bit_shift;
            }
            if prev != 0 {
                out.push(prev);
            }
        }
        while out.last() == Some(&0) {
            out.pop();
        }
        out
    }

    fn shl_mag(a: &[u32], bits: usize) -> Vec<u32> {
        if a.is_empty() || bits == 0 {
            return a.to_vec();
        }
        let word_shift = bits / 32;
        let bit_shift = bits % 32;
        let mut out = vec![0u32; word_shift];
        if bit_shift == 0 {
            out.extend_from_slice(a);
        } else {
            let mut carry = 0u32;
            for &w in a {
                out.push((w << bit_shift) | carry);
                carry = w >> (32 - bit_shift);
            }
            if carry != 0 {
                out.push(carry);
            }
        }
        out
    }

    /// Binary Euclidean GCD of `|self|` and `|other|` (always non-negative).
    pub fn gcd_abs(&self, other: &Self) -> Self {
        if self.is_zero() {
            return other.abs();
        }
        if other.is_zero() {
            return self.abs();
        }
        let mut u = self.limbs.clone();
        let mut v = other.limbs.clone();
        let shift_u = Self::trailing_zeros_mag(&u);
        let shift_v = Self::trailing_zeros_mag(&v);
        let common = shift_u.min(shift_v);
        u = Self::shr_mag(&u, shift_u);
        v = Self::shr_mag(&v, shift_v);

        let mut iter = 0usize;
        let max_iters = (self.bit_len() + other.bit_len() + 64) * 4;
        while !u.is_empty() && !v.is_empty() {
            assert!(iter < max_iters, "BigInt::gcd_abs bounded cap exceeded");
            iter += 1;
            match Self::cmp_mag(&u, &v) {
                Ordering::Equal => break,
                Ordering::Greater => {
                    u = Self::sub_mag(&u, &v);
                    let tz = Self::trailing_zeros_mag(&u);
                    u = Self::shr_mag(&u, tz);
                }
                Ordering::Less => {
                    v = Self::sub_mag(&v, &u);
                    let tz = Self::trailing_zeros_mag(&v);
                    v = Self::shr_mag(&v, tz);
                }
            }
        }
        let res = if u.is_empty() { v } else { u };
        let mut out = Self {
            neg: false,
            limbs: Self::shl_mag(&res, common),
        };
        out.normalize();
        out
    }

    fn get_bit_mag(a: &[u32], bit: usize) -> bool {
        let w = bit / 32;
        if w >= a.len() {
            false
        } else {
            ((a[w] >> (bit % 32)) & 1) != 0
        }
    }

    fn set_bit_mag(a: &mut Vec<u32>, bit: usize) {
        let w = bit / 32;
        if w >= a.len() {
            a.resize(w + 1, 0);
        }
        a[w] |= 1u32 << (bit % 32);
    }

    /// Exact magnitude division `(|self| / |other|, |self| % |other|)`.
    fn div_rem_mag(n: &[u32], d: &[u32]) -> (Vec<u32>, Vec<u32>) {
        assert!(!d.is_empty(), "division by zero in BigInt");
        match Self::cmp_mag(n, d) {
            Ordering::Less => return (Vec::new(), n.to_vec()),
            Ordering::Equal => return (vec![1], Vec::new()),
            Ordering::Greater => {}
        }
        if d.len() == 1 {
            let dv = d[0] as u64;
            let mut q = vec![0u32; n.len()];
            let mut rem: u64 = 0;
            for i in (0..n.len()).rev() {
                let cur = (rem << 32) | (n[i] as u64);
                q[i] = (cur / dv) as u32;
                rem = cur % dv;
            }
            while q.last() == Some(&0) {
                q.pop();
            }
            let r = if rem == 0 { Vec::new() } else { vec![rem as u32] };
            return (q, r);
        }

        let n_bits = (n.len() - 1) * 32 + (32 - n[n.len() - 1].leading_zeros() as usize);
        let d_bits = (d.len() - 1) * 32 + (32 - d[d.len() - 1].leading_zeros() as usize);
        let mut q = Vec::new();
        let mut rem = Vec::new();
        // Fast word-aligned bit-by-bit long division (bounded by n_bits <= ~4000)
        let start = n_bits;
        let _ = d_bits;
        for bit in (0..start).rev() {
            // rem = (rem << 1) | bit_i(n)
            let mut carry = if Self::get_bit_mag(n, bit) { 1u32 } else { 0u32 };
            for w in &mut rem {
                let next_carry = *w >> 31;
                *w = (*w << 1) | carry;
                carry = next_carry;
            }
            if carry != 0 {
                rem.push(carry);
            }
            if Self::cmp_mag(&rem, d) != Ordering::Less {
                rem = Self::sub_mag(&rem, d);
                Self::set_bit_mag(&mut q, bit);
            }
        }
        while q.last() == Some(&0) {
            q.pop();
        }
        while rem.last() == Some(&0) {
            rem.pop();
        }
        (q, rem)
    }

    pub fn div_exact(&self, other: &Self) -> Self {
        let (q, r) = Self::div_rem_mag(&self.limbs, &other.limbs);
        assert!(r.is_empty(), "BigInt::div_exact remainder non-zero");
        let mut out = Self {
            neg: self.neg ^ other.neg,
            limbs: q,
        };
        out.normalize();
        out
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BigRat {
    pub num: BigInt,
    pub den: BigInt,
}

impl BigRat {
    pub fn from_i64(v: i64) -> Self {
        Self {
            num: BigInt::from_i64(v),
            den: BigInt::one(),
        }
    }

    pub fn new(mut num: BigInt, mut den: BigInt) -> Self {
        assert!(!den.is_zero(), "BigRat zero denominator");
        if num.is_zero() {
            return Self {
                num: BigInt::zero(),
                den: BigInt::one(),
            };
        }
        if den.is_neg() {
            num = num.neg();
            den = den.neg();
        }
        let g = num.gcd_abs(&den);
        if !g.is_one() {
            num = num.div_exact(&g);
            den = den.div_exact(&g);
        }
        Self { num, den }
    }

    pub fn is_zero(&self) -> bool {
        self.num.is_zero()
    }

    pub fn add(&self, other: &Self) -> Self {
        let n = self.num.mul(&other.den).add(&other.num.mul(&self.den));
        let d = self.den.mul(&other.den);
        Self::new(n, d)
    }

    pub fn sub(&self, other: &Self) -> Self {
        let n = self.num.mul(&other.den).sub(&other.num.mul(&self.den));
        let d = self.den.mul(&other.den);
        Self::new(n, d)
    }

    pub fn mul(&self, other: &Self) -> Self {
        let n = self.num.mul(&other.num);
        let d = self.den.mul(&other.den);
        Self::new(n, d)
    }

    pub fn div(&self, other: &Self) -> Self {
        assert!(!other.is_zero(), "BigRat division by zero");
        let n = self.num.mul(&other.den);
        let d = self.den.mul(&other.num);
        Self::new(n, d)
    }

    /// Naive logarithmic Weil height `h(x) = ln(max(|num|, |den|))`.
    pub fn weil_height(&self) -> f64 {
        let ln_n = self.num.ln_abs();
        let ln_d = self.den.ln_abs();
        ln_n.max(ln_d)
    }

    pub fn max_bit_len(&self) -> usize {
        self.num.bit_len().max(self.den.bit_len())
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum PointQ {
    Infinity,
    Affine { x: BigRat, y: BigRat },
}

pub fn ec_q_on_curve(p: &PointQ, a: i64, b: i64) -> bool {
    match p {
        PointQ::Infinity => true,
        PointQ::Affine { x, y } => {
            let lhs = y.mul(y);
            let x2 = x.mul(x);
            let x3 = x2.mul(x);
            let rhs = x3.add(&x.mul(&BigRat::from_i64(a))).add(&BigRat::from_i64(b));
            lhs == rhs
        }
    }
}

pub fn ec_q_add(p: &PointQ, q: &PointQ, a: i64) -> PointQ {
    match (p, q) {
        (PointQ::Infinity, _) => q.clone(),
        (_, PointQ::Infinity) => p.clone(),
        (PointQ::Affine { x: x1, y: y1 }, PointQ::Affine { x: x2, y: y2 }) => {
            if x1 == x2 {
                if y1.add(y2).is_zero() {
                    return PointQ::Infinity;
                }
                let three = BigRat::from_i64(3);
                let two = BigRat::from_i64(2);
                let num = three.mul(&x1.mul(x1)).add(&BigRat::from_i64(a));
                let den = two.mul(y1);
                let lam = num.div(&den);
                let x3 = lam.mul(&lam).sub(x1).sub(x2);
                let y3 = lam.mul(&x1.sub(&x3)).sub(y1);
                PointQ::Affine { x: x3, y: y3 }
            } else {
                let lam = y2.sub(y1).div(&x2.sub(x1));
                let x3 = lam.mul(&lam).sub(x1).sub(x2);
                let y3 = lam.mul(&x1.sub(&x3)).sub(y1);
                PointQ::Affine { x: x3, y: y3 }
            }
        }
    }
}

pub fn ec_q_mul(mut k: u64, p: &PointQ, a: i64) -> PointQ {
    let mut acc = PointQ::Infinity;
    let mut base = p.clone();
    while k > 0 {
        if (k & 1) == 1 {
            acc = ec_q_add(&acc, &base, a);
        }
        base = ec_q_add(&base, &base, a);
        k >>= 1;
    }
    acc
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_bigint_basic_and_gcd() {
        let a = BigInt::from_i64(123456789012345);
        let b = BigInt::from_i64(-987654321098765);
        let s = a.add(&b);
        assert_eq!(s, BigInt::from_i64(123456789012345 - 987654321098765));
        let p = a.mul(&BigInt::from_i64(7));
        assert_eq!(p.div_exact(&BigInt::from_i64(7)), a);
        let g = BigInt::from_i64(48 * 17).gcd_abs(&BigInt::from_i64(18 * 17));
        assert_eq!(g, BigInt::from_i64(6 * 17));
    }

    #[test]
    fn test_eq_positive_control_mordell_m2() {
        // y^2 = x^3 - 2, R = (3, 5)
        let r = PointQ::Affine {
            x: BigRat::from_i64(3),
            y: BigRat::from_i64(5),
        };
        assert!(ec_q_on_curve(&r, 0, -2));
        let p8 = ec_q_mul(8, &r, 0);
        let p16 = ec_q_add(&p8, &p8, 0);
        let p24 = ec_q_add(&p16, &p8, 0);
        assert!(ec_q_on_curve(&p8, 0, -2));
        assert!(ec_q_on_curve(&p16, 0, -2));
        assert!(ec_q_on_curve(&p24, 0, -2));
        let h8 = match &p8 {
            PointQ::Affine { x, .. } => x.weil_height(),
            _ => unreachable!(),
        };
        let h16 = match &p16 {
            PointQ::Affine { x, .. } => x.weil_height(),
            _ => unreachable!(),
        };
        let h24 = match &p24 {
            PointQ::Affine { x, .. } => x.weil_height(),
            _ => unreachable!(),
        };
        assert!((h16 / h8 - 4.0).abs() < 0.01);
        assert!((h24 / h8 - 9.0).abs() < 0.01);
    }
}
