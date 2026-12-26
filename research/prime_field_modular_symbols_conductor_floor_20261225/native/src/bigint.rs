//! Zero-dependency exact arbitrary-precision integers (base 10^9), rationals,
//! SplitMix64 PRNG, modular arithmetic helpers, and OLS regression.

use std::cmp::Ordering;
use std::fmt;

const BASE: u64 = 1_000_000_000;
const BASE_I128: i128 = 1_000_000_000;

/// Arbitrary-precision signed integer stored in little-endian base 10^9 limbs.
#[derive(Clone, Eq, PartialEq, Hash)]
pub struct BigInt {
    /// true if strictly negative; zero always has neg == false and limbs empty.
    neg: bool,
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
        Self::from_i128(v as i128)
    }

    pub fn from_u64(mut v: u64) -> Self {
        if v == 0 {
            return Self::zero();
        }
        let mut limbs = Vec::new();
        while v > 0 {
            limbs.push((v % BASE) as u32);
            v /= BASE;
        }
        Self { neg: false, limbs }
    }

    pub fn from_i128(v: i128) -> Self {
        if v == 0 {
            return Self::zero();
        }
        let neg = v < 0;
        let mut mag: u128 = v.unsigned_abs();
        let mut limbs = Vec::new();
        while mag > 0 {
            limbs.push((mag % (BASE as u128)) as u32);
            mag /= BASE as u128;
        }
        Self { neg, limbs }
    }

    fn normalize(&mut self) {
        while matches!(self.limbs.last(), Some(&0)) {
            self.limbs.pop();
        }
        if self.limbs.is_empty() {
            self.neg = false;
        }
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

    pub fn abs(&self) -> Self {
        Self {
            neg: false,
            limbs: self.limbs.clone(),
        }
    }

    pub fn to_i64(&self) -> Option<i64> {
        let v = self.to_i128()?;
        i64::try_from(v).ok()
    }

    pub fn to_i128(&self) -> Option<i128> {
        let mut acc: i128 = 0;
        for &limb in self.limbs.iter().rev() {
            acc = acc.checked_mul(BASE_I128)?.checked_add(limb as i128)?;
        }
        if self.neg {
            acc.checked_neg()
        } else {
            Some(acc)
        }
    }

    pub fn decimal_digits(&self) -> usize {
        if self.limbs.is_empty() {
            return 1;
        }
        let top = *self.limbs.last().unwrap_or(&0);
        let top_digits = if top >= 100_000_000 {
            9
        } else if top >= 10_000_000 {
            8
        } else if top >= 1_000_000 {
            7
        } else if top >= 100_000 {
            6
        } else if top >= 10_000 {
            5
        } else if top >= 1_000 {
            4
        } else if top >= 100 {
            3
        } else if top >= 10 {
            2
        } else {
            1
        };
        (self.limbs.len() - 1) * 9 + top_digits
    }

    pub fn approx_ln_abs(&self) -> f64 {
        if self.limbs.is_empty() {
            return f64::NEG_INFINITY;
        }
        let n = self.limbs.len();
        if n == 1 {
            return (self.limbs[0] as f64).ln();
        }
        let top = (self.limbs[n - 1] as f64) * (BASE as f64) + (self.limbs[n - 2] as f64);
        top.ln() + ((n - 2) as f64) * (BASE as f64).ln()
    }

    fn cmp_mag(a: &[u32], b: &[u32]) -> Ordering {
        match a.len().cmp(&b.len()) {
            Ordering::Equal => {
                for (&x, &y) in a.iter().rev().zip(b.iter().rev()) {
                    match x.cmp(&y) {
                        Ordering::Equal => continue,
                        ord => return ord,
                    }
                }
                Ordering::Equal
            }
            ord => ord,
        }
    }

    fn add_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
        let n = a.len().max(b.len());
        let mut out = Vec::with_capacity(n + 1);
        let mut carry = 0u64;
        for i in 0..n {
            let av = *a.get(i).unwrap_or(&0) as u64;
            let bv = *b.get(i).unwrap_or(&0) as u64;
            let s = av + bv + carry;
            if s >= BASE {
                out.push((s - BASE) as u32);
                carry = 1;
            } else {
                out.push(s as u32);
                carry = 0;
            }
        }
        if carry > 0 {
            out.push(carry as u32);
        }
        out
    }

    /// Assumes |a| >= |b|.
    fn sub_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
        let mut out = Vec::with_capacity(a.len());
        let mut borrow = 0i64;
        for (i, &av_u) in a.iter().enumerate() {
            let av = av_u as i64;
            let bv = *b.get(i).unwrap_or(&0) as i64;
            let mut diff = av - bv - borrow;
            if diff < 0 {
                diff += BASE as i64;
                borrow = 1;
            } else {
                borrow = 0;
            }
            out.push(diff as u32);
        }
        while matches!(out.last(), Some(&0)) {
            out.pop();
        }
        out
    }

    pub fn add(&self, other: &Self) -> Self {
        if self.neg == other.neg {
            let mut res = Self {
                neg: self.neg,
                limbs: Self::add_mag(&self.limbs, &other.limbs),
            };
            res.normalize();
            res
        } else {
            match Self::cmp_mag(&self.limbs, &other.limbs) {
                Ordering::Equal => Self::zero(),
                Ordering::Greater => {
                    let mut res = Self {
                        neg: self.neg,
                        limbs: Self::sub_mag(&self.limbs, &other.limbs),
                    };
                    res.normalize();
                    res
                }
                Ordering::Less => {
                    let mut res = Self {
                        neg: other.neg,
                        limbs: Self::sub_mag(&other.limbs, &self.limbs),
                    };
                    res.normalize();
                    res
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
        let mut acc = vec![0u64; self.limbs.len() + other.limbs.len()];
        for (i, &a) in self.limbs.iter().enumerate() {
            let a64 = a as u64;
            let mut carry = 0u64;
            for (j, &b) in other.limbs.iter().enumerate() {
                let prod = a64 * (b as u64) + acc[i + j] + carry;
                acc[i + j] = prod % BASE;
                carry = prod / BASE;
            }
            let mut k = i + other.limbs.len();
            while carry > 0 {
                let sum = acc[k] + carry;
                acc[k] = sum % BASE;
                carry = sum / BASE;
                k += 1;
            }
        }
        let mut res = Self {
            neg: self.neg ^ other.neg,
            limbs: acc.into_iter().map(|x| x as u32).collect(),
        };
        res.normalize();
        res
    }

    pub fn mul_u64(&self, k: u64) -> Self {
        if self.is_zero() || k == 0 {
            return Self::zero();
        }
        if k >= BASE {
            return self.mul(&Self::from_u64(k));
        }
        let mut out = Vec::with_capacity(self.limbs.len() + 1);
        let mut carry = 0u64;
        for &limb in &self.limbs {
            let prod = (limb as u64) * k + carry;
            out.push((prod % BASE) as u32);
            carry = prod / BASE;
        }
        if carry > 0 {
            out.push(carry as u32);
        }
        let mut res = Self {
            neg: self.neg,
            limbs: out,
        };
        res.normalize();
        res
    }

    pub fn div_rem_u64(&self, d: u64) -> (Self, u64) {
        assert!(d > 0 && d <= BASE);
        let mut q = vec![0u32; self.limbs.len()];
        let mut rem = 0u64;
        for i in (0..self.limbs.len()).rev() {
            let cur = rem * BASE + (self.limbs[i] as u64);
            q[i] = (cur / d) as u32;
            rem = cur % d;
        }
        let mut res = Self {
            neg: self.neg,
            limbs: q,
        };
        res.normalize();
        (res, rem)
    }

    pub fn rem_u64(&self, m: u64) -> u64 {
        assert!(m > 0);
        let mut rem: u128 = 0;
        let m128 = m as u128;
        let base128 = BASE as u128;
        for &limb in self.limbs.iter().rev() {
            rem = (rem * base128 + (limb as u128)) % m128;
        }
        let r = rem as u64;
        if self.neg && r != 0 {
            m - r
        } else {
            r
        }
    }

    /// Knuth-style unsigned division returning (q, r) with |self| = q * |other| + r, 0 <= r < |other|.
    pub fn div_rem_mag(a: &Self, b: &Self) -> (Self, Self) {
        assert!(!b.is_zero(), "BigInt division by zero");
        match Self::cmp_mag(&a.limbs, &b.limbs) {
            Ordering::Less => return (Self::zero(), a.abs()),
            Ordering::Equal => return (Self::one(), Self::zero()),
            Ordering::Greater => {}
        }
        if b.limbs.len() == 1 {
            let d = b.limbs[0] as u64;
            let (q, r) = a.abs().div_rem_u64(d);
            return (q, Self::from_u64(r));
        }

        // Normalize so top limb of divisor >= BASE / 2.
        let scale = BASE / (*b.limbs.last().unwrap() as u64 + 1);
        let u_num = a.abs().mul_u64(scale);
        let v_num = b.abs().mul_u64(scale);
        let n = v_num.limbs.len();
        let m = u_num.limbs.len() - n;

        let mut u = u_num.limbs;
        u.push(0); // extra top limb
        let v = v_num.limbs;
        let v_top = v[n - 1] as u128;
        let v_second = v[n - 2] as u128;
        let base128 = BASE as u128;

        let mut q = vec![0u32; m + 1];
        for j in (0..=m).rev() {
            let u_hi = (u[j + n] as u128) * base128 + (u[j + n - 1] as u128);
            let mut qhat = u_hi / v_top;
            let mut rhat = u_hi % v_top;
            while qhat >= base128
                || qhat * v_second > base128 * rhat + (u[j + n - 2] as u128)
            {
                qhat -= 1;
                rhat += v_top;
                if rhat >= base128 {
                    break;
                }
            }
            // Subtract qhat * v from u[j..=j+n]
            let mut borrow: i128 = 0;
            let qh = qhat as i128;
            for i in 0..n {
                let p = qh * (v[i] as i128);
                let cur = (u[j + i] as i128) - (p % BASE_I128) - borrow;
                let (digit, step_borrow) = if cur < 0 {
                    let k = (-cur + BASE_I128 - 1) / BASE_I128;
                    (cur + k * BASE_I128, k)
                } else {
                    (cur, 0)
                };
                u[j + i] = digit as u32;
                borrow = (p / BASE_I128) + step_borrow;
            }
            let top_cur = (u[j + n] as i128) - borrow;
            if top_cur < 0 {
                // qhat was 1 too large; add back v
                qhat -= 1;
                let mut carry = 0u64;
                for i in 0..n {
                    let s = (u[j + i] as u64) + (v[i] as u64) + carry;
                    u[j + i] = (s % BASE) as u32;
                    carry = s / BASE;
                }
                u[j + n] = ((top_cur + BASE_I128) as u64 + carry - BASE) as u32;
            } else {
                u[j + n] = top_cur as u32;
            }
            q[j] = qhat as u32;
        }

        let mut q_big = Self {
            neg: false,
            limbs: q,
        };
        q_big.normalize();
        let mut r_scaled = Self {
            neg: false,
            limbs: u[..n].to_vec(),
        };
        r_scaled.normalize();
        let (r_big, rem_check) = r_scaled.div_rem_u64(scale);
        debug_assert_eq!(rem_check, 0);
        (q_big, r_big)
    }

    pub fn div_trunc(&self, other: &Self) -> Self {
        let (mut q, _) = Self::div_rem_mag(self, other);
        if !q.is_zero() {
            q.neg = self.neg ^ other.neg;
        }
        q
    }

    pub fn gcd(a: &Self, b: &Self) -> Self {
        let mut x = a.abs();
        let mut y = b.abs();
        while !y.is_zero() {
            let (_, r) = Self::div_rem_mag(&x, &y);
            x = y;
            y = r;
        }
        x
    }

    /// Exact integer square root check: returns Some(s) iff self >= 0 and s^2 == self.
    pub fn exact_isqrt(&self) -> Option<Self> {
        if self.is_neg() {
            return None;
        }
        if self.is_zero() {
            return Some(Self::zero());
        }
        if self.limbs.len() <= 2 {
            let v = self.to_i128()? as u128;
            let s = u128_isqrt(v);
            if s * s == v {
                return Some(Self::from_i128(s as i128));
            }
            return None;
        }
        // Newton's method starting from upper power-of-10^9 estimate.
        let half_len = self.limbs.len().div_ceil(2);
        let mut x = Self {
            neg: false,
            limbs: {
                let mut l = vec![0u32; half_len];
                l[half_len - 1] = 1_000_000;
                l
            },
        };
        // Ensure initial estimate is >= sqrt(self).
        if x.mul(&x) < *self {
            let mut l = vec![0u32; half_len + 1];
            l[half_len] = 1;
            x = Self {
                neg: false,
                limbs: l,
            };
        }
        loop {
            let (q, _) = Self::div_rem_mag(self, &x);
            let (next, _) = x.add(&q).div_rem_u64(2);
            if next >= x {
                break;
            }
            x = next;
        }
        if x.mul(&x) == *self {
            Some(x)
        } else {
            None
        }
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

impl fmt::Display for BigInt {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.limbs.is_empty() {
            return write!(f, "0");
        }
        if self.neg {
            write!(f, "-")?;
        }
        let last = self.limbs.len() - 1;
        write!(f, "{}", self.limbs[last])?;
        for i in (0..last).rev() {
            write!(f, "{:09}", self.limbs[i])?;
        }
        Ok(())
    }
}

impl fmt::Debug for BigInt {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{self}")
    }
}

/// Exact reduced rational number num / den with den > 0 and gcd(|num|, den) = 1.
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

    pub fn from_i64(v: i64) -> Self {
        Self {
            num: BigInt::from_i64(v),
            den: BigInt::one(),
        }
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
        let g = BigInt::gcd(&num, &den);
        if !g.is_one() {
            num = num.div_trunc(&g);
            den = den.div_trunc(&g);
        }
        Self { num, den }
    }

    pub fn is_zero(&self) -> bool {
        self.num.is_zero()
    }

    pub fn is_integer(&self) -> bool {
        self.den.is_one()
    }

    pub fn to_i64(&self) -> Option<i64> {
        if self.is_integer() {
            self.num.to_i64()
        } else {
            None
        }
    }

    pub fn neg(&self) -> Self {
        Self {
            num: self.num.neg(),
            den: self.den.clone(),
        }
    }

    pub fn inv(&self) -> Self {
        assert!(!self.is_zero(), "BigRat division by zero");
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
        let num = self.num.mul(&other.den).add(&other.num.mul(&self.den));
        let den = self.den.mul(&other.den);
        Self::new(num, den)
    }

    pub fn sub(&self, other: &Self) -> Self {
        self.add(&other.neg())
    }

    pub fn mul(&self, other: &Self) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        // Cross-cancel gcds to keep intermediate products smaller.
        let g1 = BigInt::gcd(&self.num, &other.den);
        let g2 = BigInt::gcd(&other.num, &self.den);
        let n1 = if g1.is_one() {
            self.num.clone()
        } else {
            self.num.div_trunc(&g1)
        };
        let d2 = if g1.is_one() {
            other.den.clone()
        } else {
            other.den.div_trunc(&g1)
        };
        let n2 = if g2.is_one() {
            other.num.clone()
        } else {
            other.num.div_trunc(&g2)
        };
        let d1 = if g2.is_one() {
            self.den.clone()
        } else {
            self.den.div_trunc(&g2)
        };
        Self {
            num: n1.mul(&n2),
            den: d1.mul(&d2),
        }
    }

    pub fn div(&self, other: &Self) -> Self {
        self.mul(&other.inv())
    }

    pub fn naive_height_ln(&self) -> f64 {
        let a = self.num.abs();
        let m = if a >= self.den { &a } else { &self.den };
        if m.is_zero() {
            0.0
        } else {
            m.approx_ln_abs()
        }
    }

    pub fn reduce_mod_p(&self, p: u64) -> Option<u64> {
        let d = self.den.rem_u64(p);
        if d == 0 {
            return None;
        }
        let n = self.num.rem_u64(p);
        let dinv = mod_inv(d, p)?;
        Some(((n as u128 * dinv as u128) % p as u128) as u64)
    }
}

/// Deterministic SplitMix64 PRNG (`splitmix64-v1`).
#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub fn gen_range(&mut self, upper: u64) -> u64 {
        assert!(upper > 0);
        let threshold = upper.wrapping_neg() % upper;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % upper;
            }
        }
    }
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn gcd_i64(a: i64, b: i64) -> i64 {
    gcd_u64(a.unsigned_abs(), b.unsigned_abs()) as i64
}

pub fn extended_gcd_i64(a: i64, b: i64) -> (i64, i64, i64) {
    let (mut old_r, mut r) = (a, b);
    let (mut old_s, mut s) = (1i64, 0i64);
    let (mut old_t, mut t) = (0i64, 1i64);
    while r != 0 {
        let q = old_r.div_euclid(r);
        let next_r = old_r - q * r;
        let next_s = old_s - q * s;
        let next_t = old_t - q * t;
        old_r = r;
        r = next_r;
        old_s = s;
        s = next_s;
        old_t = t;
        t = next_t;
    }
    (old_r, old_s, old_t)
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut res = 1u128;
    let mut b = (base % m) as u128;
    let m128 = m as u128;
    while exp > 0 {
        if exp & 1 == 1 {
            res = (res * b) % m128;
        }
        b = (b * b) % m128;
        exp >>= 1;
    }
    base = res as u64;
    base
}

pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    if m <= 1 {
        return None;
    }
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (m as i128, (a % m) as i128);
    while new_r != 0 {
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
        t += m as i128;
    }
    Some(t as u64)
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    const SMALL: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &p in &SMALL {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d.is_multiple_of(2) {
        d /= 2;
        s += 1;
    }
    for &a in &SMALL {
        if a >= n {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = ((x as u128 * x as u128) % n as u128) as u64;
            if x == n - 1 {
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

pub fn u128_isqrt(n: u128) -> u128 {
    if n <= 1 {
        return n;
    }
    let mut x = 1u128 << ((128 - n.leading_zeros()).div_ceil(2));
    loop {
        let next = (x + n / x) >> 1;
        if next >= x {
            return x;
        }
        x = next;
    }
}

pub fn u64_isqrt(n: u64) -> u64 {
    u128_isqrt(n as u128) as u64
}

/// Ordinary least squares linear fit y = slope * x + intercept, returning (slope, intercept, r2).
pub fn ols_fit(xs: &[f64], ys: &[f64]) -> (f64, f64, f64) {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    if xs.len() < 2 {
        return (0.0, 0.0, 0.0);
    }
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    if sxx == 0.0 {
        return (0.0, my, 0.0);
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let r2 = if syy == 0.0 {
        1.0
    } else {
        (sxy * sxy) / (sxx * syy)
    };
    (slope, intercept, r2)
}
