//! Zero-dependency signed arbitrary-precision integers (`BigInt`) and rationals (`BigRat`),
//! plus exact Bareiss integer nullspace / rank and exact rational Gaussian elimination.

use std::cmp::Ordering;
use std::ops::{Add, Div, Mul, Neg, Sub};

const BASE: u64 = 1u64 << 32;

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct BigInt {
    pub neg: bool,
    pub limbs: Vec<u32>, // little-endian base 2^32, no trailing zeros; zero has neg=false, limbs=[]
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
        Self::from_i128(i128::from(v))
    }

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

    pub fn from_i128(v: i128) -> Self {
        if v == 0 {
            return Self::zero();
        }
        let neg = v < 0;
        let mut mag = v.unsigned_abs();
        let mut limbs = Vec::with_capacity(4);
        while mag > 0 {
            limbs.push((mag & 0xFFFF_FFFF) as u32);
            mag >>= 32;
        }
        Self { neg, limbs }
    }

    pub fn is_zero(&self) -> bool {
        self.limbs.is_empty()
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

    fn normalize(&mut self) {
        while self.limbs.last() == Some(&0) {
            self.limbs.pop();
        }
        if self.limbs.is_empty() {
            self.neg = false;
        }
    }

    pub fn bit_len(&self) -> usize {
        match self.limbs.last() {
            None => 0,
            Some(&top) => (self.limbs.len() - 1) * 32 + (32 - top.leading_zeros() as usize),
        }
    }

    /// Natural logarithm of `|self|` (`0.0` if `|self| <= 1`).
    pub fn log_abs(&self) -> f64 {
        if self.limbs.is_empty() {
            return 0.0;
        }
        let bl = self.bit_len();
        if bl <= 53 {
            let mut val = 0u64;
            for &l in self.limbs.iter().rev() {
                val = (val << 32) | u64::from(l);
            }
            return (val as f64).max(1.0).ln();
        }
        // Take top 2-3 limbs to form a normalized mantissa in [0.5, 1) * 2^bl
        let n = self.limbs.len();
        let top = u64::from(self.limbs[n - 1]);
        let next = if n >= 2 { u64::from(self.limbs[n - 2]) } else { 0 };
        let top_bits = 32 - (self.limbs[n - 1]).leading_zeros() as usize;
        let combined = (top << 32) | next;
        let shift = (bl - (top_bits + 32)) as f64;
        (combined as f64).ln() + shift * std::f64::consts::LN_2
    }

    pub fn rem_u64(&self, m: u64) -> u64 {
        debug_assert!(m > 0);
        let m128 = u128::from(m);
        let mut acc = 0u128;
        for &l in self.limbs.iter().rev() {
            acc = ((acc << 32) | u128::from(l)) % m128;
        }
        let r = acc as u64;
        if self.neg && r != 0 {
            m - r
        } else {
            r
        }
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
            let av = u64::from(*a.get(i).unwrap_or(&0));
            let bv = u64::from(*b.get(i).unwrap_or(&0));
            let s = av + bv + carry;
            out.push((s & 0xFFFF_FFFF) as u32);
            carry = s >> 32;
        }
        if carry > 0 {
            out.push(carry as u32);
        }
        out
    }

    /// Requires `a >= b` in magnitude.
    fn sub_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
        let mut out = Vec::with_capacity(a.len());
        let mut borrow = 0i64;
        for (i, &av_u) in a.iter().enumerate() {
            let av = i64::from(av_u);
            let bv = i64::from(*b.get(i).unwrap_or(&0));
            let mut d = av - bv - borrow;
            if d < 0 {
                d += BASE as i64;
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

    fn mul_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
        if a.is_empty() || b.is_empty() {
            return Vec::new();
        }
        let mut out = vec![0u32; a.len() + b.len()];
        for (i, &av) in a.iter().enumerate() {
            let av64 = u64::from(av);
            let mut carry = 0u64;
            for (j, &bv) in b.iter().enumerate() {
                let prod = av64 * u64::from(bv) + u64::from(out[i + j]) + carry;
                out[i + j] = (prod & 0xFFFF_FFFF) as u32;
                carry = prod >> 32;
            }
            out[i + b.len()] = carry as u32;
        }
        while out.last() == Some(&0) {
            out.pop();
        }
        out
    }

    fn shl1(&self) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        let mut limbs = Vec::with_capacity(self.limbs.len() + 1);
        let mut carry = 0u32;
        for &l in &self.limbs {
            limbs.push((l << 1) | carry);
            carry = l >> 31;
        }
        if carry != 0 {
            limbs.push(carry);
        }
        Self {
            neg: self.neg,
            limbs,
        }
    }

    fn shr1(&self) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        let mut limbs = vec![0u32; self.limbs.len()];
        let mut carry = 0u32;
        for i in (0..self.limbs.len()).rev() {
            let l = self.limbs[i];
            limbs[i] = (l >> 1) | (carry << 31);
            carry = l & 1;
        }
        let mut out = Self {
            neg: self.neg,
            limbs,
        };
        out.normalize();
        out
    }

    fn is_even(&self) -> bool {
        self.limbs.first().is_none_or(|&l| l & 1 == 0)
    }

    fn div_rem_u32_mag(a: &[u32], d: u32) -> (Vec<u32>, u32) {
        let d64 = u64::from(d);
        let mut q = vec![0u32; a.len()];
        let mut rem = 0u64;
        for i in (0..a.len()).rev() {
            let cur = (rem << 32) | u64::from(a[i]);
            q[i] = (cur / d64) as u32;
            rem = cur % d64;
        }
        while q.last() == Some(&0) {
            q.pop();
        }
        (q, rem as u32)
    }

    /// Knuth Algorithm D unsigned division on limbs.
    fn div_rem_mag(u_in: &[u32], v_in: &[u32]) -> (Vec<u32>, Vec<u32>) {
        assert!(!v_in.is_empty(), "BigInt division by zero");
        match Self::cmp_mag(u_in, v_in) {
            Ordering::Less => return (Vec::new(), u_in.to_vec()),
            Ordering::Equal => return (vec![1], Vec::new()),
            Ordering::Greater => {}
        }
        if v_in.len() == 1 {
            let (q, r) = Self::div_rem_u32_mag(u_in, v_in[0]);
            let r_vec = if r == 0 { Vec::new() } else { vec![r] };
            return (q, r_vec);
        }

        let n = v_in.len();
        let m = u_in.len() - n;
        let shift = v_in[n - 1].leading_zeros();

        // Normalize v and u
        let mut v = vec![0u32; n];
        if shift == 0 {
            v.copy_from_slice(v_in);
        } else {
            for i in (1..n).rev() {
                v[i] = (v_in[i] << shift) | (v_in[i - 1] >> (32 - shift));
            }
            v[0] = v_in[0] << shift;
        }

        let mut u = vec![0u32; u_in.len() + 1];
        if shift == 0 {
            u[..u_in.len()].copy_from_slice(u_in);
        } else {
            u[u_in.len()] = u_in[u_in.len() - 1] >> (32 - shift);
            for i in (1..u_in.len()).rev() {
                u[i] = (u_in[i] << shift) | (u_in[i - 1] >> (32 - shift));
            }
            u[0] = u_in[0] << shift;
        }

        let mut q = vec![0u32; m + 1];
        let v_hi = u64::from(v[n - 1]);
        let v_lo = u64::from(v[n - 2]);

        for j in (0..=m).rev() {
            let u_hi = (u64::from(u[j + n]) << 32) | u64::from(u[j + n - 1]);
            let mut qhat = u_hi / v_hi;
            let mut rhat = u_hi % v_hi;
            if qhat >= BASE {
                qhat = BASE - 1;
                rhat = u_hi - qhat * v_hi;
            }
            // Refine qhat (at most 2 iterations by Knuth Theorem B)
            for _ in 0..2 {
                if rhat < BASE && qhat * v_lo > (rhat << 32) | u64::from(u[j + n - 2]) {
                    qhat -= 1;
                    rhat += v_hi;
                } else {
                    break;
                }
            }

            // Multiply and subtract: u[j..=j+n] -= qhat * v[0..n]
            let mut borrow = 0i128;
            for i in 0..n {
                let p = i128::from(qhat) * i128::from(v[i]);
                let diff = i128::from(u[j + i]) - (p & 0xFFFF_FFFF) - borrow;
                u[j + i] = (diff.rem_euclid(BASE as i128)) as u32;
                borrow = (p >> 32) - (diff.div_euclid(BASE as i128));
            }
            let diff_top = i128::from(u[j + n]) - borrow;
            if diff_top < 0 {
                // qhat was 1 too large; add back v
                qhat -= 1;
                let mut carry = 0u64;
                for i in 0..n {
                    let s = u64::from(u[j + i]) + u64::from(v[i]) + carry;
                    u[j + i] = (s & 0xFFFF_FFFF) as u32;
                    carry = s >> 32;
                }
                u[j + n] = (diff_top + i128::from(carry)) as u32;
            } else {
                u[j + n] = diff_top as u32;
            }
            q[j] = qhat as u32;
        }

        // Unnormalize remainder
        let mut r = vec![0u32; n];
        if shift == 0 {
            r.copy_from_slice(&u[..n]);
        } else {
            for i in 0..n - 1 {
                r[i] = (u[i] >> shift) | (u[i + 1] << (32 - shift));
            }
            r[n - 1] = u[n - 1] >> shift;
        }
        while q.last() == Some(&0) {
            q.pop();
        }
        while r.last() == Some(&0) {
            r.pop();
        }
        (q, r)
    }

    pub fn div_rem(&self, rhs: &Self) -> (Self, Self) {
        assert!(!rhs.is_zero(), "BigInt::div_rem by zero");
        if self.is_zero() {
            return (Self::zero(), Self::zero());
        }
        let (q_limbs, r_limbs) = Self::div_rem_mag(&self.limbs, &rhs.limbs);
        let mut q = Self {
            neg: self.neg ^ rhs.neg,
            limbs: q_limbs,
        };
        let mut r = Self {
            neg: self.neg,
            limbs: r_limbs,
        };
        q.normalize();
        r.normalize();
        (q, r)
    }

    pub fn div_exact(&self, rhs: &Self) -> Self {
        let (q, r) = self.div_rem(rhs);
        debug_assert!(r.is_zero(), "BigInt::div_exact remainder was non-zero");
        q
    }

    pub fn gcd(a: &Self, b: &Self) -> Self {
        let mut x = a.abs();
        let mut y = b.abs();
        if x.is_zero() {
            return y;
        }
        if y.is_zero() {
            return x;
        }
        let mut shift = 0usize;
        while x.is_even() && y.is_even() {
            x = x.shr1();
            y = y.shr1();
            shift += 1;
        }
        // Euclidean division for large numbers (strictly bounded by bit length)
        let max_steps = (x.bit_len() + y.bit_len()) * 4 + 64;
        for _ in 0..max_steps {
            if y.is_zero() {
                break;
            }
            let (_, r) = x.div_rem(&y);
            x = y;
            y = r;
        }
        for _ in 0..shift {
            x = x.shl1();
        }
        x
    }
}

impl Ord for BigInt {
    fn cmp(&self, other: &Self) -> Ordering {
        match (self.neg, other.neg) {
            (true, false) => Ordering::Less,
            (false, true) => Ordering::Greater,
            (false, false) => Self::cmp_mag(&self.limbs, &other.limbs),
            (true, true) => Self::cmp_mag(&other.limbs, &self.limbs),
        }
    }
}

impl PartialOrd for BigInt {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Neg for &BigInt {
    type Output = BigInt;
    fn neg(self) -> BigInt {
        if self.is_zero() {
            BigInt::zero()
        } else {
            BigInt {
                neg: !self.neg,
                limbs: self.limbs.clone(),
            }
        }
    }
}

impl Neg for BigInt {
    type Output = BigInt;
    fn neg(mut self) -> BigInt {
        if !self.is_zero() {
            self.neg = !self.neg;
        }
        self
    }
}

impl Add for &BigInt {
    type Output = BigInt;
    fn add(self, rhs: &BigInt) -> BigInt {
        if self.is_zero() {
            return rhs.clone();
        }
        if rhs.is_zero() {
            return self.clone();
        }
        if self.neg == rhs.neg {
            BigInt {
                neg: self.neg,
                limbs: BigInt::add_mag(&self.limbs, &rhs.limbs),
            }
        } else {
            match BigInt::cmp_mag(&self.limbs, &rhs.limbs) {
                Ordering::Equal => BigInt::zero(),
                Ordering::Greater => BigInt {
                    neg: self.neg,
                    limbs: BigInt::sub_mag(&self.limbs, &rhs.limbs),
                },
                Ordering::Less => BigInt {
                    neg: rhs.neg,
                    limbs: BigInt::sub_mag(&rhs.limbs, &self.limbs),
                },
            }
        }
    }
}

impl Sub for &BigInt {
    type Output = BigInt;
    fn sub(self, rhs: &BigInt) -> BigInt {
        let neg_rhs = -rhs;
        self + &neg_rhs
    }
}

impl Mul for &BigInt {
    type Output = BigInt;
    fn mul(self, rhs: &BigInt) -> BigInt {
        if self.is_zero() || rhs.is_zero() {
            return BigInt::zero();
        }
        let mut out = BigInt {
            neg: self.neg ^ rhs.neg,
            limbs: BigInt::mul_mag(&self.limbs, &rhs.limbs),
        };
        out.normalize();
        out
    }
}

impl Add for BigInt {
    type Output = BigInt;
    fn add(self, rhs: BigInt) -> BigInt {
        &self + &rhs
    }
}

impl Add<&BigInt> for BigInt {
    type Output = BigInt;
    fn add(self, rhs: &BigInt) -> BigInt {
        &self + rhs
    }
}

impl Add<BigInt> for &BigInt {
    type Output = BigInt;
    fn add(self, rhs: BigInt) -> BigInt {
        self + &rhs
    }
}

impl Sub for BigInt {
    type Output = BigInt;
    fn sub(self, rhs: BigInt) -> BigInt {
        &self - &rhs
    }
}

impl Sub<&BigInt> for BigInt {
    type Output = BigInt;
    fn sub(self, rhs: &BigInt) -> BigInt {
        &self - rhs
    }
}

impl Sub<BigInt> for &BigInt {
    type Output = BigInt;
    fn sub(self, rhs: BigInt) -> BigInt {
        self - &rhs
    }
}

impl Mul for BigInt {
    type Output = BigInt;
    fn mul(self, rhs: BigInt) -> BigInt {
        &self * &rhs
    }
}

impl Mul<&BigInt> for BigInt {
    type Output = BigInt;
    fn mul(self, rhs: &BigInt) -> BigInt {
        &self * rhs
    }
}

impl Mul<BigInt> for &BigInt {
    type Output = BigInt;
    fn mul(self, rhs: BigInt) -> BigInt {
        self * &rhs
    }
}

/// Exact reduced rational number `num / den` with `den > 0` and `gcd(|num|, den) = 1`.
#[derive(Clone, Debug, Eq, PartialEq)]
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

    pub fn from_i64(v: i64) -> Self {
        Self {
            num: BigInt::from_i64(v),
            den: BigInt::one(),
        }
    }

    pub fn from_i128(v: i128) -> Self {
        Self {
            num: BigInt::from_i128(v),
            den: BigInt::one(),
        }
    }

    pub fn from_bigint(v: BigInt) -> Self {
        Self {
            num: v,
            den: BigInt::one(),
        }
    }

    pub fn new(mut num: BigInt, mut den: BigInt) -> Self {
        assert!(!den.is_zero(), "BigRat denominator cannot be zero");
        if num.is_zero() {
            return Self::zero();
        }
        if den.neg {
            num = -num;
            den = -den;
        }
        let g = BigInt::gcd(&num, &den);
        if !g.is_one() {
            num = num.div_exact(&g);
            den = den.div_exact(&g);
        }
        Self { num, den }
    }

    pub fn is_zero(&self) -> bool {
        self.num.is_zero()
    }

    pub fn inv(&self) -> Self {
        assert!(!self.is_zero(), "BigRat::inv of zero");
        Self::new(self.den.clone(), self.num.clone())
    }

    /// Naive logarithmic Weil height `log max(|num|, den)`.
    pub fn naive_log_height(&self) -> f64 {
        self.num.log_abs().max(self.den.log_abs())
    }

    /// Reduce `num / den mod p` if `gcd(den, p) == 1`.
    pub fn mod_prime(&self, p: u64) -> Option<u64> {
        let d = self.den.rem_u64(p);
        if d == 0 {
            return None;
        }
        let n = self.num.rem_u64(p);
        let dinv = mod_inv_u64(d, p)?;
        Some(((u128::from(n) * u128::from(dinv)) % u128::from(p)) as u64)
    }
}

pub fn mod_inv_u64(a: u64, p: u64) -> Option<u64> {
    if a == 0 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = i128::from(p);
    let mut new_r: i128 = i128::from(a % p);
    for _ in 0..128 {
        if new_r == 0 {
            break;
        }
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    if r != 1 {
        return None;
    }
    if t < 0 {
        t += i128::from(p);
    }
    Some(t as u64)
}

impl Neg for &BigRat {
    type Output = BigRat;
    fn neg(self) -> BigRat {
        BigRat {
            num: -&self.num,
            den: self.den.clone(),
        }
    }
}

impl Neg for BigRat {
    type Output = BigRat;
    fn neg(self) -> BigRat {
        BigRat {
            num: -self.num,
            den: self.den,
        }
    }
}

impl Add for &BigRat {
    type Output = BigRat;
    fn add(self, rhs: &BigRat) -> BigRat {
        if self.is_zero() {
            return rhs.clone();
        }
        if rhs.is_zero() {
            return self.clone();
        }
        let num = &(&self.num * &rhs.den) + &(&rhs.num * &self.den);
        let den = &self.den * &rhs.den;
        BigRat::new(num, den)
    }
}

impl Sub for &BigRat {
    type Output = BigRat;
    fn sub(self, rhs: &BigRat) -> BigRat {
        if rhs.is_zero() {
            return self.clone();
        }
        let num = &(&self.num * &rhs.den) - &(&rhs.num * &self.den);
        let den = &self.den * &rhs.den;
        BigRat::new(num, den)
    }
}

impl Mul for &BigRat {
    type Output = BigRat;
    fn mul(self, rhs: &BigRat) -> BigRat {
        if self.is_zero() || rhs.is_zero() {
            return BigRat::zero();
        }
        BigRat::new(&self.num * &rhs.num, &self.den * &rhs.den)
    }
}

impl Div for &BigRat {
    type Output = BigRat;
    fn div(self, rhs: &BigRat) -> BigRat {
        assert!(!rhs.is_zero(), "BigRat division by zero");
        if self.is_zero() {
            return BigRat::zero();
        }
        BigRat::new(&self.num * &rhs.den, &self.den * &rhs.num)
    }
}

impl Add for BigRat {
    type Output = BigRat;
    fn add(self, rhs: BigRat) -> BigRat {
        &self + &rhs
    }
}

impl Add<&BigRat> for BigRat {
    type Output = BigRat;
    fn add(self, rhs: &BigRat) -> BigRat {
        &self + rhs
    }
}

impl Add<BigRat> for &BigRat {
    type Output = BigRat;
    fn add(self, rhs: BigRat) -> BigRat {
        self + &rhs
    }
}

impl Sub for BigRat {
    type Output = BigRat;
    fn sub(self, rhs: BigRat) -> BigRat {
        &self - &rhs
    }
}

impl Sub<&BigRat> for BigRat {
    type Output = BigRat;
    fn sub(self, rhs: &BigRat) -> BigRat {
        &self - rhs
    }
}

impl Sub<BigRat> for &BigRat {
    type Output = BigRat;
    fn sub(self, rhs: BigRat) -> BigRat {
        self - &rhs
    }
}

impl Mul for BigRat {
    type Output = BigRat;
    fn mul(self, rhs: BigRat) -> BigRat {
        &self * &rhs
    }
}

impl Mul<&BigRat> for BigRat {
    type Output = BigRat;
    fn mul(self, rhs: &BigRat) -> BigRat {
        &self * rhs
    }
}

impl Mul<BigRat> for &BigRat {
    type Output = BigRat;
    fn mul(self, rhs: BigRat) -> BigRat {
        self * &rhs
    }
}

impl Div for BigRat {
    type Output = BigRat;
    fn div(self, rhs: BigRat) -> BigRat {
        &self / &rhs
    }
}

impl Div<&BigRat> for BigRat {
    type Output = BigRat;
    fn div(self, rhs: &BigRat) -> BigRat {
        &self / rhs
    }
}

impl Div<BigRat> for &BigRat {
    type Output = BigRat;
    fn div(self, rhs: BigRat) -> BigRat {
        self / &rhs
    }
}

/// Exact integer RREF via `BigRat` Gaussian elimination returning `(rank, nullspace_basis)`
/// where every nullspace vector is primitive integer (`gcd = 1`).
pub fn exact_integer_nullspace(matrix: &[Vec<BigInt>]) -> (usize, Vec<Vec<BigInt>>) {
    let rows = matrix.len();
    if rows == 0 {
        return (0, Vec::new());
    }
    let cols = matrix[0].len();
    let mut a: Vec<Vec<BigRat>> = matrix
        .iter()
        .map(|row| row.iter().map(|x| BigRat::from_bigint(x.clone())).collect())
        .collect();

    let mut pivot_cols = Vec::new();
    let mut cur_row = 0usize;
    for col in 0..cols {
        if cur_row >= rows {
            break;
        }
        let mut piv = None;
        for (r, row_r) in a.iter().enumerate().skip(cur_row) {
            if !row_r[col].is_zero() {
                piv = Some(r);
                break;
            }
        }
        let Some(pr) = piv else {
            continue;
        };
        a.swap(cur_row, pr);
        let inv_p = a[cur_row][col].inv();
        for entry in a[cur_row].iter_mut().take(cols).skip(col) {
            *entry = &*entry * &inv_p;
        }
        for r in 0..rows {
            if r == cur_row || a[r][col].is_zero() {
                continue;
            }
            let factor = a[r][col].clone();
            let pivot_tail: Vec<BigRat> = a[cur_row][col..cols].to_vec();
            for (dst, pv) in a[r][col..cols].iter_mut().zip(pivot_tail.iter()) {
                let sub = &factor * pv;
                *dst = &*dst - &sub;
            }
        }
        pivot_cols.push(col);
        cur_row += 1;
    }

    let rank = pivot_cols.len();
    let mut is_pivot = vec![false; cols];
    for &pc in &pivot_cols {
        is_pivot[pc] = true;
    }
    let mut basis = Vec::new();
    for free_col in 0..cols {
        if is_pivot[free_col] {
            continue;
        }
        let mut vec_rat = vec![BigRat::zero(); cols];
        vec_rat[free_col] = BigRat::one();
        for (r, &pc) in pivot_cols.iter().enumerate() {
            vec_rat[pc] = -&a[r][free_col];
        }
        // Clear denominators via LCM
        let mut lcm = BigInt::one();
        for entry in &vec_rat {
            let g = BigInt::gcd(&lcm, &entry.den);
            lcm = &lcm.div_exact(&g) * &entry.den;
        }
        let mut vec_int: Vec<BigInt> = vec_rat
            .iter()
            .map(|e| &e.num * &lcm.div_exact(&e.den))
            .collect();
        // Divide by global GCD
        let mut g = BigInt::zero();
        for x in &vec_int {
            if !x.is_zero() {
                g = BigInt::gcd(&g, x);
            }
        }
        if !g.is_zero() && !g.is_one() {
            for x in &mut vec_int {
                *x = x.div_exact(&g);
            }
        }
        basis.push(vec_int);
    }
    (rank, basis)
}
