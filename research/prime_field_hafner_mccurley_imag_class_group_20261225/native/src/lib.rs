#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::f64::consts::PI;

// ============================================================================
// 1. Deterministic SplitMix64 PRNG
// ============================================================================

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    pub fn next_range(&mut self, bound: u64) -> u64 {
        if bound <= 1 {
            return 0;
        }
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }
}

// ============================================================================
// 2. Exact Number-Theoretic Primitives
// ============================================================================

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn gcd_i128(a: i128, b: i128) -> i128 {
    let mut x = a.abs();
    let mut y = b.abs();
    while y != 0 {
        let t = x % y;
        x = y;
        y = t;
    }
    x
}

/// Extended GCD returning (g, x, y) with g >= 0 and x * a + y * b == g.
pub fn xgcd_i128(a: i128, b: i128) -> (i128, i128, i128) {
    let (mut old_r, mut r) = (a, b);
    let (mut old_s, mut s) = (1i128, 0i128);
    let (mut old_t, mut t) = (0i128, 1i128);
    while r != 0 {
        let q = old_r.div_euclid(r);
        let nr = old_r - q * r;
        old_r = r;
        r = nr;
        let ns = old_s - q * s;
        old_s = s;
        s = ns;
        let nt = old_t - q * t;
        old_t = t;
        t = nt;
    }
    if old_r < 0 {
        (-old_r, -old_s, -old_t)
    } else {
        (old_r, old_s, old_t)
    }
}

pub fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % m as u128) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut acc = 1u64;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mul_mod(acc, base, m);
        }
        base = mul_mod(base, base, m);
        exp >>= 1;
    }
    acc
}

pub fn inv_mod(a: u64, m: u64) -> Option<u64> {
    if m <= 1 {
        return None;
    }
    let (g, x, _) = xgcd_i128((a % m) as i128, m as i128);
    if g != 1 {
        None
    } else {
        Some(x.rem_euclid(m as i128) as u64)
    }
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
        d >>= 1;
        s += 1;
    }
    for &a in &SMALL {
        if a >= n {
            continue;
        }
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut comp = true;
        for _ in 1..s {
            x = mul_mod(x, x, n);
            if x == n - 1 {
                comp = false;
                break;
            }
        }
        if comp {
            return false;
        }
    }
    true
}

pub fn sieve_primes(limit: usize) -> Vec<u64> {
    if limit < 2 {
        return Vec::new();
    }
    let mut is_p = vec![true; limit + 1];
    is_p[0] = false;
    is_p[1] = false;
    let mut i = 2usize;
    while i * i <= limit {
        if is_p[i] {
            let mut j = i * i;
            while j <= limit {
                is_p[j] = false;
                j += i;
            }
        }
        i += 1;
    }
    (2..=limit).filter(|&x| is_p[x]).map(|x| x as u64).collect()
}

pub fn isqrt_u128(n: u128) -> u128 {
    if n <= 1 {
        return n;
    }
    let mut x = 1u128 << ((128 - n.leading_zeros()).div_ceil(2));
    loop {
        let nx = (x + n / x) >> 1;
        if nx >= x {
            return x;
        }
        x = nx;
    }
}

pub fn legendre_i128(a: i128, p: u64) -> i8 {
    if p == 2 {
        return if a.rem_euclid(2) == 0 { 0 } else { 1 };
    }
    let r = a.rem_euclid(p as i128) as u64;
    if r == 0 {
        return 0;
    }
    let v = pow_mod(r, (p - 1) / 2, p);
    if v == 1 {
        1
    } else {
        -1
    }
}

pub fn kronecker_disc_prime(disc: i128, p: u64) -> i8 {
    if p == 2 {
        let m = disc.rem_euclid(8);
        if m % 2 == 0 {
            0
        } else if m == 1 || m == 7 {
            1
        } else {
            -1
        }
    } else {
        legendre_i128(disc, p)
    }
}

pub fn tonelli_shanks(n_in: u64, p: u64) -> Option<u64> {
    let n = n_in % p;
    if n == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(n);
    }
    if pow_mod(n, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while pow_mod(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(n, q, p);
    let mut r = pow_mod(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut t2 = mul_mod(t, t, p);
        while t2 != 1 {
            t2 = mul_mod(t2, t2, p);
            i += 1;
            if i >= m {
                return None;
            }
        }
        let b = pow_mod(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_mod(b, b, p);
        t = mul_mod(t, c, p);
        r = mul_mod(r, b, p);
    }
    Some(r)
}

pub fn factor_u64_small(mut n: u64) -> Vec<(u64, u32)> {
    let mut out = Vec::new();
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            let mut e = 0u32;
            while n.is_multiple_of(d) {
                n /= d;
                e += 1;
            }
            out.push((d, e));
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if n > 1 {
        out.push((n, 1));
    }
    out
}

pub fn bit_len_u64(n: u64) -> u32 {
    if n == 0 {
        0
    } else {
        64 - n.leading_zeros()
    }
}

pub fn bit_len_i128(n: i128) -> u32 {
    let a = n.unsigned_abs();
    if a == 0 {
        0
    } else {
        128 - a.leading_zeros()
    }
}

// ============================================================================
// 3. Minimal Exact BigInt + Incremental Hermite Normal Form (HNF)
// ============================================================================

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BigInt {
    neg: bool,
    limbs: Vec<u64>, // little-endian base 2^64, no trailing zeros
}

impl BigInt {
    pub fn zero() -> Self {
        Self {
            neg: false,
            limbs: Vec::new(),
        }
    }

    pub fn from_i64(v: i64) -> Self {
        if v == 0 {
            return Self::zero();
        }
        Self {
            neg: v < 0,
            limbs: vec![v.unsigned_abs()],
        }
    }

    pub fn from_i128(v: i128) -> Self {
        if v == 0 {
            return Self::zero();
        }
        let mag = v.unsigned_abs();
        let lo = mag as u64;
        let hi = (mag >> 64) as u64;
        let limbs = if hi == 0 { vec![lo] } else { vec![lo, hi] };
        Self { neg: v < 0, limbs }
    }

    fn normalize(&mut self) {
        while self.limbs.last() == Some(&0) {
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
        self.neg && !self.is_zero()
    }

    pub fn negate(&self) -> Self {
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

    pub fn to_u64(&self) -> Option<u64> {
        if self.neg {
            return None;
        }
        match self.limbs.len() {
            0 => Some(0),
            1 => Some(self.limbs[0]),
            _ => None,
        }
    }

    fn cmp_mag(a: &[u64], b: &[u64]) -> std::cmp::Ordering {
        if a.len() != b.len() {
            return a.len().cmp(&b.len());
        }
        for (&x, &y) in a.iter().rev().zip(b.iter().rev()) {
            if x != y {
                return x.cmp(&y);
            }
        }
        std::cmp::Ordering::Equal
    }

    fn add_mag(a: &[u64], b: &[u64]) -> Vec<u64> {
        let n = a.len().max(b.len());
        let mut out = Vec::with_capacity(n + 1);
        let mut carry = 0u128;
        for i in 0..n {
            let av = *a.get(i).unwrap_or(&0) as u128;
            let bv = *b.get(i).unwrap_or(&0) as u128;
            let sum = av + bv + carry;
            out.push(sum as u64);
            carry = sum >> 64;
        }
        if carry > 0 {
            out.push(carry as u64);
        }
        out
    }

    /// Assumes a >= b.
    fn sub_mag(a: &[u64], b: &[u64]) -> Vec<u64> {
        let mut out = Vec::with_capacity(a.len());
        let mut borrow = 0i128;
        for (i, &av_u64) in a.iter().enumerate() {
            let av = av_u64 as i128;
            let bv = *b.get(i).unwrap_or(&0) as i128;
            let mut diff = av - bv - borrow;
            if diff < 0 {
                diff += 1i128 << 64;
                borrow = 1;
            } else {
                borrow = 0;
            }
            out.push(diff as u64);
        }
        while out.last() == Some(&0) {
            out.pop();
        }
        out
    }

    pub fn add(&self, rhs: &Self) -> Self {
        if self.neg == rhs.neg {
            let mut res = Self {
                neg: self.neg,
                limbs: Self::add_mag(&self.limbs, &rhs.limbs),
            };
            res.normalize();
            res
        } else {
            match Self::cmp_mag(&self.limbs, &rhs.limbs) {
                std::cmp::Ordering::Equal => Self::zero(),
                std::cmp::Ordering::Greater => {
                    let mut res = Self {
                        neg: self.neg,
                        limbs: Self::sub_mag(&self.limbs, &rhs.limbs),
                    };
                    res.normalize();
                    res
                }
                std::cmp::Ordering::Less => {
                    let mut res = Self {
                        neg: rhs.neg,
                        limbs: Self::sub_mag(&rhs.limbs, &self.limbs),
                    };
                    res.normalize();
                    res
                }
            }
        }
    }

    pub fn sub(&self, rhs: &Self) -> Self {
        self.add(&rhs.negate())
    }

    pub fn mul(&self, rhs: &Self) -> Self {
        if self.is_zero() || rhs.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u64; self.limbs.len() + rhs.limbs.len()];
        for (i, &a) in self.limbs.iter().enumerate() {
            let mut carry = 0u128;
            for (j, &b) in rhs.limbs.iter().enumerate() {
                let cur = out[i + j] as u128 + (a as u128) * (b as u128) + carry;
                out[i + j] = cur as u64;
                carry = cur >> 64;
            }
            out[i + rhs.limbs.len()] = (out[i + rhs.limbs.len()] as u128 + carry) as u64;
        }
        let mut res = Self {
            neg: self.neg != rhs.neg,
            limbs: out,
        };
        res.normalize();
        res
    }

    fn bit_len_mag(a: &[u64]) -> usize {
        if let Some(&top) = a.last() {
            (a.len() - 1) * 64 + (64 - top.leading_zeros() as usize)
        } else {
            0
        }
    }

    fn get_bit(a: &[u64], idx: usize) -> bool {
        let limb = idx / 64;
        let bit = idx % 64;
        if limb >= a.len() {
            false
        } else {
            ((a[limb] >> bit) & 1) == 1
        }
    }

    fn set_bit(a: &mut Vec<u64>, idx: usize) {
        let limb = idx / 64;
        let bit = idx % 64;
        if limb >= a.len() {
            a.resize(limb + 1, 0);
        }
        a[limb] |= 1u64 << bit;
    }

    fn shl1_add_bit(a: &mut Vec<u64>, bit: bool) {
        let mut carry = if bit { 1u64 } else { 0u64 };
        for limb in a.iter_mut() {
            let next_carry = *limb >> 63;
            *limb = (*limb << 1) | carry;
            carry = next_carry;
        }
        if carry != 0 {
            a.push(carry);
        }
    }

    fn div_rem_mag(a: &[u64], b: &[u64]) -> (Vec<u64>, Vec<u64>) {
        assert!(!b.is_empty(), "BigInt division by zero");
        if Self::cmp_mag(a, b) == std::cmp::Ordering::Less {
            return (Vec::new(), a.to_vec());
        }
        let bits = Self::bit_len_mag(a);
        let mut q = Vec::new();
        let mut r = Vec::new();
        for i in (0..bits).rev() {
            Self::shl1_add_bit(&mut r, Self::get_bit(a, i));
            if Self::cmp_mag(&r, b) != std::cmp::Ordering::Less {
                r = Self::sub_mag(&r, b);
                Self::set_bit(&mut q, i);
            }
        }
        while q.last() == Some(&0) {
            q.pop();
        }
        while r.last() == Some(&0) {
            r.pop();
        }
        (q, r)
    }

    /// Euclidean division: self = q * d + r with 0 <= r < |d| (assumes d > 0).
    pub fn div_rem_euclid(&self, d: &Self) -> (Self, Self) {
        assert!(!d.is_zero() && !d.neg, "divisor must be positive");
        let (q_mag, r_mag) = Self::div_rem_mag(&self.limbs, &d.limbs);
        let mut q = Self {
            neg: self.neg,
            limbs: q_mag,
        };
        q.normalize();
        let mut r = Self {
            neg: false,
            limbs: r_mag,
        };
        r.normalize();
        if self.neg && !r.is_zero() {
            q = q.sub(&Self::from_i64(1));
            r = d.sub(&r);
        }
        (q, r)
    }
}

/// Exact incremental upper-triangular Hermite Normal Form (row-style) over BigInt.
/// Maintains m x m matrix H with H[i][i] >= 0 and 0 <= H[i][j] < H[j][j] for i < j.
pub struct IncrementalHnf {
    m: usize,
    rows: Vec<Vec<BigInt>>,
}

impl IncrementalHnf {
    pub fn new(m: usize) -> Self {
        Self {
            m,
            rows: vec![vec![BigInt::zero(); m]; m],
        }
    }

    pub fn insert_row(&mut self, row_i64: &[i64]) {
        assert_eq!(row_i64.len(), self.m);
        let mut v: Vec<BigInt> = row_i64.iter().map(|&x| BigInt::from_i64(x)).collect();
        for col in 0..self.m {
            if v[col].is_zero() {
                continue;
            }
            if v[col].is_neg() {
                for x in &mut v[col..] {
                    *x = x.negate();
                }
            }
            if self.rows[col][col].is_zero() {
                self.rows[col] = v;
                self.reduce_column_above(col);
                return;
            }
            // Euclidean row reduction between self.rows[col] and v at column `col`.
            while !v[col].is_zero() {
                if v[col].is_neg() {
                    for x in &mut v[col..] {
                        *x = x.negate();
                    }
                }
                let (q, _) = self.rows[col][col].div_rem_euclid(&v[col]);
                for (dest, vj) in self.rows[col][col..self.m].iter_mut().zip(&v[col..self.m]) {
                    let prod = q.mul(vj);
                    *dest = dest.sub(&prod);
                }
                std::mem::swap(&mut self.rows[col], &mut v);
            }
            self.reduce_column_above(col);
        }
    }

    fn reduce_column_above(&mut self, col: usize) {
        let pivot = self.rows[col][col].clone();
        if pivot.is_zero() {
            return;
        }
        for i in 0..col {
            if self.rows[i][col].is_zero() {
                continue;
            }
            let (q, _) = self.rows[i][col].div_rem_euclid(&pivot);
            if !q.is_zero() {
                for j in col..self.m {
                    let prod = q.mul(&self.rows[col][j]);
                    self.rows[i][j] = self.rows[i][j].sub(&prod);
                }
            }
        }
    }

    pub fn rank(&self) -> usize {
        (0..self.m).filter(|&i| !self.rows[i][i].is_zero()).count()
    }

    pub fn determinant(&self) -> Option<BigInt> {
        if self.rank() < self.m {
            return None;
        }
        let mut det = BigInt::from_i64(1);
        for i in 0..self.m {
            det = det.mul(&self.rows[i][i]);
        }
        Some(det)
    }
}

// ============================================================================
// 4. Imaginary Quadratic Binary Quadratic Forms & Class Group Cl(Delta)
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct QForm {
    pub a: i128,
    pub b: i128,
    pub c: i128,
}

impl QForm {
    pub fn disc(&self) -> i128 {
        self.b * self.b - 4 * self.a * self.c
    }

    pub fn is_reduced(&self) -> bool {
        self.a > 0
            && self.b > -self.a
            && self.b <= self.a
            && (self.a < self.c || (self.a == self.c && self.b >= 0))
    }

    pub fn principal(disc: i128) -> Self {
        if disc.rem_euclid(2) == 0 {
            Self {
                a: 1,
                b: 0,
                c: -disc / 4,
            }
        } else {
            Self {
                a: 1,
                b: 1,
                c: (1 - disc) / 4,
            }
        }
    }

    /// Exact Lagrange reduction preserving discriminant b^2 - 4ac = Delta.
    pub fn reduce(mut self) -> Self {
        let disc = self.disc();
        loop {
            let two_a = 2 * self.a;
            if self.b <= -self.a || self.b > self.a {
                let m = (self.a - self.b).div_euclid(two_a);
                self.b += two_a * m;
                self.c = (self.b * self.b - disc) / (4 * self.a);
            }
            if self.a > self.c || (self.a == self.c && self.b < 0) {
                let na = self.c;
                let nb = -self.b;
                let nc = self.a;
                self.a = na;
                self.b = nb;
                self.c = nc;
            } else {
                break;
            }
        }
        self
    }

    pub fn inv(&self) -> Self {
        Self {
            a: self.a,
            b: -self.b,
            c: self.c,
        }
        .reduce()
    }

    /// Exact Gauss/Shanks composition followed by Lagrange reduction.
    pub fn compose(f1: Self, f2: Self) -> Self {
        let disc = f1.disc();
        let s = (f1.b + f2.b) / 2;
        let n = (f2.b - f1.b) / 2;
        let (d1, u, _v) = xgcd_i128(f1.a, f2.a);
        let (d, x, y) = xgcd_i128(d1, s);
        let v1 = f1.a / d;
        let v2 = f2.a / d;
        let k = if v2 == 1 {
            0
        } else {
            let xu = (x.rem_euclid(v2) * u.rem_euclid(v2)).rem_euclid(v2);
            let t1 = (xu * n.rem_euclid(v2)).rem_euclid(v2);
            let t2 = (y.rem_euclid(v2) * f1.c.rem_euclid(v2)).rem_euclid(v2);
            (t1 - t2).rem_euclid(v2)
        };
        let a3 = v1 * v2;
        let b3 = f1.b + 2 * v1 * k;
        let two_a3 = 2 * a3;
        let m = (a3 - b3).div_euclid(two_a3);
        let b3_norm = b3 + two_a3 * m;
        let c3 = (b3_norm * b3_norm - disc) / (4 * a3);
        Self {
            a: a3,
            b: b3_norm,
            c: c3,
        }
        .reduce()
    }

    pub fn pow(mut base: Self, mut exp: u64, disc: i128) -> Self {
        let mut acc = Self::principal(disc);
        while exp > 0 {
            if exp & 1 == 1 {
                acc = Self::compose(acc, base);
            }
            exp >>= 1;
            if exp > 0 {
                base = Self::compose(base, base);
            }
        }
        acc
    }

    pub fn pow_signed(base: Self, exp: i64, disc: i128) -> Self {
        if exp == 0 {
            Self::principal(disc)
        } else if exp > 0 {
            Self::pow(base, exp as u64, disc)
        } else {
            Self::pow(base.inv(), exp.unsigned_abs(), disc)
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct PrimeForm {
    pub q: u64,
    pub b_q: i128,
    pub form: QForm,
}

pub fn make_prime_form(q: u64, disc: i128) -> Option<PrimeForm> {
    if q == 2 {
        if disc.rem_euclid(8) != 1 {
            return None;
        }
        let b_q = 1i128;
        let c_q = (1 - disc) / 8;
        let form = QForm {
            a: 2,
            b: b_q,
            c: c_q,
        }
        .reduce();
        return Some(PrimeForm { q, b_q, form });
    }
    if legendre_i128(disc, q) != 1 {
        return None;
    }
    let mut r = tonelli_shanks(disc.rem_euclid(q as i128) as u64, q)?;
    if ((r as i128) - disc).rem_euclid(2) != 0 {
        r = q - r;
    }
    let b_q = r as i128;
    let c_q = (b_q * b_q - disc) / (4 * q as i128);
    let form = QForm {
        a: q as i128,
        b: b_q,
        c: c_q,
    }
    .reduce();
    Some(PrimeForm { q, b_q, form })
}

pub fn build_factor_base(disc: i128, target_size: usize, primes: &[u64]) -> Vec<PrimeForm> {
    let mut fb = Vec::with_capacity(target_size);
    for &q in primes {
        if fb.len() >= target_size {
            break;
        }
        if let Some(pf) = make_prime_form(q, disc) {
            fb.push(pf);
        }
    }
    fb
}

/// Factor the leading norm `a` of an arbitrary primitive form `(a, b, c)` over `fb`.
/// Returns exponent vector `e` such that `(a, b, c) == prod fb[i].form^{e[i]}`.
pub fn factor_norm_over_fb(a: i128, b: i128, fb: &[PrimeForm]) -> Option<Vec<i64>> {
    if a <= 0 {
        return None;
    }
    let mut rem = a as u64;
    let mut exps = vec![0i64; fb.len()];
    for (idx, pf) in fb.iter().enumerate() {
        let q = pf.q;
        if rem.is_multiple_of(q) {
            let mut cnt = 0i64;
            while rem.is_multiple_of(q) {
                rem /= q;
                cnt += 1;
            }
            let m = 2 * q as i128;
            if (b - pf.b_q).rem_euclid(m) == 0 {
                exps[idx] = cnt;
            } else if (b + pf.b_q).rem_euclid(m) == 0 {
                exps[idx] = -cnt;
            } else {
                return None;
            }
            if rem == 1 {
                return Some(exps);
            }
        }
    }
    if rem == 1 {
        Some(exps)
    } else {
        None
    }
}

/// Attempt ideal-norm factorization of `f` directly (norm `f.a`) or via S(f)=(f.c,-f.b,f.a).
/// Returns `(exps, used_a_directly)`.
pub fn factor_form_over_fb(f: QForm, fb: &[PrimeForm], try_s_equiv: bool) -> Option<(Vec<i64>, bool)> {
    if let Some(e) = factor_norm_over_fb(f.a, f.b, fb) {
        return Some((e, true));
    }
    if try_s_equiv {
        if let Some(e) = factor_norm_over_fb(f.c, -f.b, fb) {
            return Some((e, false));
        }
    }
    None
}

pub fn eval_fb_product(fb: &[PrimeForm], exps: &[i64], disc: i128) -> QForm {
    let mut acc = QForm::principal(disc);
    for (pf, &e) in fb.iter().zip(exps.iter()) {
        if e != 0 {
            acc = QForm::compose(acc, QForm::pow_signed(pf.form, e, disc));
        }
    }
    acc
}

// ============================================================================
// 5. Exact Class-Number Computation: Fast Enumeration + Analytic/BSGS
// ============================================================================

fn sqrt_mod_prime_power(d: i128, q: u64, e: u32) -> Vec<u64> {
    if q == 2 {
        let mut roots = vec![0u64, 1u64];
        let mut modulus = 2u64;
        for _ in 1..e {
            let next_mod = modulus * 2;
            let d_mod = d.rem_euclid(next_mod as i128) as u64;
            let mut next_roots = Vec::new();
            for &r in &roots {
                for cand in [r, r + modulus] {
                    if mul_mod(cand, cand, next_mod) == d_mod {
                        next_roots.push(cand);
                    }
                }
            }
            roots = next_roots;
            modulus = next_mod;
            if roots.is_empty() {
                break;
            }
        }
        return roots;
    }
    let d_mod_q = d.rem_euclid(q as i128) as u64;
    if d_mod_q != 0 {
        let Some(r0) = tonelli_shanks(d_mod_q, q) else {
            return Vec::new();
        };
        let mut roots = if r0 == 0 { vec![0] } else { vec![r0, q - r0] };
        let mut qk = q;
        for _ in 1..e {
            let next_qk = qk * q;
            let mut lifted = Vec::with_capacity(roots.len());
            for &r in &roots {
                let diff = (d - (r as i128) * (r as i128)) / (qk as i128);
                let inv_2r = inv_mod((2 * r) % q, q).expect("odd prime 2r invertible");
                let t = ((diff.rem_euclid(q as i128) as u64) * inv_2r) % q;
                lifted.push(r + t * qk);
            }
            roots = lifted;
            qk = next_qk;
        }
        roots
    } else if e == 1 {
        vec![0]
    } else {
        let q2 = (q as i128) * (q as i128);
        if d.rem_euclid(q2) != 0 {
            return Vec::new();
        }
        let sub = if e == 2 {
            vec![0]
        } else {
            sqrt_mod_prime_power(d / q2, q, e - 2)
        };
        let q_em1 = q.pow(e - 1);
        let mut out = Vec::with_capacity(sub.len() * q as usize);
        for r0 in sub {
            let base = r0 * q;
            for j in 0..q {
                out.push(base + j * q_em1);
            }
        }
        out
    }
}

/// Exact count of primitive reduced binary quadratic forms of discriminant `disc < 0`.
/// Runs in O(|disc|^{1/2} log |disc|) via SPF factorization + Hensel lifting + CRT.
pub fn exact_class_number_enum(disc: i128) -> u64 {
    assert!(disc < 0);
    let m4 = disc.rem_euclid(4);
    assert!(m4 == 0 || m4 == 1);
    let a_max = isqrt_u128(((-disc) / 3) as u128) as usize;
    let mut spf = vec![0u32; a_max + 1];
    for i in 2..=a_max {
        if spf[i] == 0 {
            spf[i] = i as u32;
            let mut j = i.saturating_mul(i);
            while j <= a_max {
                if spf[j] == 0 {
                    spf[j] = i as u32;
                }
                j += i;
            }
        }
    }

    let mut count = 0u64;
    let mut factors: Vec<(u64, u32)> = Vec::with_capacity(8);

    for a in 1..=a_max {
        factors.clear();
        let mut tmp = a;
        let mut e2 = 2u32;
        while tmp.is_multiple_of(2) {
            tmp /= 2;
            e2 += 1;
        }
        factors.push((2, e2));
        let mut possible = true;
        while tmp > 1 {
            let p = spf[tmp] as usize;
            let mut e = 0u32;
            while tmp.is_multiple_of(p) {
                tmp /= p;
                e += 1;
            }
            if legendre_i128(disc, p as u64) == -1 {
                possible = false;
                break;
            }
            factors.push((p as u64, e));
        }
        if !possible {
            continue;
        }

        // Combine roots mod 4*a via CRT.
        let mut crt_roots: Vec<u64> = vec![0];
        let mut crt_mod = 1u64;
        for &(q, e) in &factors {
            let qe = q.pow(e);
            let r_list = sqrt_mod_prime_power(disc, q, e);
            if r_list.is_empty() {
                crt_roots.clear();
                break;
            }
            if crt_mod == 1 {
                crt_roots = r_list;
                crt_mod = qe;
            } else {
                let inv_m = inv_mod(crt_mod % qe, qe).expect("coprime prime powers");
                let next_mod = crt_mod * qe;
                let mut next_roots = Vec::with_capacity(crt_roots.len() * r_list.len());
                for &r1 in &crt_roots {
                    for &r2 in &r_list {
                        let diff = (r2 + qe - (r1 % qe)) % qe;
                        let k = mul_mod(diff, inv_m, qe);
                        next_roots.push(r1 + crt_mod * k);
                    }
                }
                crt_roots = next_roots;
                crt_mod = next_mod;
            }
        }

        let a128 = a as i128;
        let two_a = 2 * a as u64;
        for &r in &crt_roots {
            if r >= two_a {
                continue; // each b mod 2a appears twice mod 4a (r and r + 2a)
            }
            let b = if r <= a as u64 {
                r as i128
            } else {
                (r as i128) - (two_a as i128)
            };
            let num = b * b - disc;
            let den = 4 * a128;
            if num % den != 0 {
                continue;
            }
            let c = num / den;
            if (a128 < c || (a128 == c && b >= 0)) && gcd_i128(a128, gcd_i128(b, c)) == 1 {
                count += 1;
            }
        }
    }
    count
}

pub fn analytic_class_number_est(disc: i128, primes: &[u64]) -> f64 {
    let mut l_val = 1.0f64;
    for &p in primes {
        let chi = kronecker_disc_prime(disc, p) as f64;
        l_val *= (p as f64) / ((p as f64) - chi);
    }
    ((-disc) as f64).sqrt() * l_val / PI
}

/// Find the exact order of `g` in Cl(disc) near `h_est` using a windowed BSGS search.
pub fn order_near_estimate(g: QForm, disc: i128, h_est: u64) -> Option<u64> {
    let radius = (h_est / 5).max(128);
    let m = (isqrt_u128((2 * radius + 1) as u128) as u64).max(2);
    let id = QForm::principal(disc);

    // Baby steps: g^j for j in 0..m
    let mut table: HashMap<QForm, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = id;
    for j in 0..m {
        table.entry(cur).or_insert(j);
        cur = QForm::compose(cur, g);
    }

    let step = QForm::pow(g, m, disc);
    let step_inv = step.inv();
    let base = QForm::pow(g, h_est, disc);

    // Search forward and backward around h_est
    let max_i = (radius / m) + 2;
    let mut fwd = base;
    let mut bwd = base;
    let mut multiple: Option<u64> = None;

    for i in 0..=max_i {
        if let Some(&j) = table.get(&fwd) {
            let cand = h_est + i * m - j;
            if cand > 0 {
                multiple = Some(cand);
                break;
            }
        }
        if i > 0 {
            if let Some(&j) = table.get(&bwd) {
                if h_est >= i * m + j {
                    let cand = h_est - i * m - j;
                    if cand > 0 {
                        multiple = Some(cand);
                        break;
                    }
                }
            }
        }
        fwd = QForm::compose(fwd, step);
        bwd = QForm::compose(bwd, step_inv);
    }

    let mut ord = multiple?;
    if QForm::pow(g, ord, disc) != id {
        return None;
    }
    for (p, _) in factor_u64_small(ord) {
        while ord.is_multiple_of(p) && QForm::pow(g, ord / p, disc) == id {
            ord /= p;
        }
    }
    Some(ord)
}

/// Generate a fundamental discriminant Delta = -p_D (p_D == 3 mod 4 prime) of exact bit-length `bits`
/// whose class number h(Delta) is PRIME and within `[min_h_bits, max_h_bits]`.
pub fn generate_prime_h_discriminant(
    bits: u32,
    min_h_bits: u32,
    max_h_bits: u32,
    rng: &mut SplitMix64,
    primes_euler: &[u64],
) -> (i128, u64) {
    let lo = 1u64 << (bits - 1);
    let span = 1u64 << (bits - 1);
    loop {
        let cand = (lo + rng.next_range(span)) | 3; // cand == 3 (mod 4)
        if !is_prime_u64(cand) {
            continue;
        }
        let disc = -(cand as i128);
        let h_est_f = analytic_class_number_est(disc, primes_euler);
        let h_est = h_est_f.round() as u64;
        if h_est < (1u64 << (min_h_bits - 1)) || h_est >= (1u64 << max_h_bits) {
            continue;
        }
        let fb_small = build_factor_base(disc, 12, primes_euler);
        if fb_small.len() < 8 {
            continue;
        }
        let g = fb_small[0].form;
        if let Some(ord) = order_near_estimate(g, disc, h_est) {
            if !is_prime_u64(ord) {
                continue;
            }
            let ob = bit_len_u64(ord);
            if ob < min_h_bits || ob > max_h_bits {
                continue;
            }
            let ratio = (ord as f64) / h_est_f;
            if !(0.75..=1.35).contains(&ratio) {
                continue;
            }
            let id = QForm::principal(disc);
            let all_killed = fb_small
                .iter()
                .all(|pf| QForm::pow(pf.form, ord, disc) == id);
            if all_killed {
                return (disc, ord);
            }
        }
    }
}

/// Generate a fundamental discriminant Delta = -p_D (p_D == 3 mod 4 prime) of exact bit-length `bits`.
pub fn generate_fundamental_discriminant(bits: u32, rng: &mut SplitMix64) -> i128 {
    let lo = 1u64 << (bits - 1);
    let span = 1u64 << (bits - 1);
    loop {
        let cand = (lo + rng.next_range(span)) | 3;
        if is_prime_u64(cand) {
            return -(cand as i128);
        }
    }
}

// ============================================================================
// 6. Linear Algebra Mod Prime r + Live Hafner-McCurley Cl(Delta) DLP Solver
// ============================================================================

/// Compute a 1D right nullspace vector v in F_r^m (M * v == 0 mod r) if rank(M) == m - 1.
/// Returns (Option<Vec<u64>>, rank, field_ops).
pub fn nullspace_mod_prime(rows: &[Vec<u64>], m: usize, r: u64) -> (Option<Vec<u64>>, usize, u64) {
    let mut a: Vec<Vec<u64>> = rows.to_vec();
    let nrows = a.len();
    let mut pivot_cols: Vec<usize> = Vec::with_capacity(m);
    let mut row_idx = 0usize;
    let mut field_ops = 0u64;

    for col in 0..m {
        if row_idx >= nrows {
            break;
        }
        let mut piv = None;
        for (i, row) in a.iter().enumerate().skip(row_idx) {
            if row[col] != 0 {
                piv = Some(i);
                break;
            }
        }
        let Some(p) = piv else {
            continue;
        };
        a.swap(row_idx, p);
        let inv_p = inv_mod(a[row_idx][col], r).expect("prime modulus r");
        for val in &mut a[row_idx][col..m] {
            *val = mul_mod(*val, inv_p, r);
            field_ops += 1;
        }
        for i in 0..nrows {
            if i == row_idx {
                continue;
            }
            let factor = a[i][col];
            if factor != 0 {
                let piv_row = a[row_idx][col..m].to_vec();
                for (dest, &pv) in a[i][col..m].iter_mut().zip(piv_row.iter()) {
                    let sub = mul_mod(factor, pv, r);
                    *dest = if *dest >= sub {
                        *dest - sub
                    } else {
                        *dest + r - sub
                    };
                    field_ops += 1;
                }
            }
        }
        pivot_cols.push(col);
        row_idx += 1;
    }

    let rank = pivot_cols.len();
    if rank != m - 1 {
        return (None, rank, field_ops);
    }

    let mut is_pivot = vec![false; m];
    for &c in &pivot_cols {
        is_pivot[c] = true;
    }
    let free_col = (0..m).find(|&c| !is_pivot[c]).expect("rank m-1 has 1 free col");
    let mut v = vec![0u64; m];
    v[free_col] = 1;
    for (r_i, &p_col) in pivot_cols.iter().enumerate() {
        let val = a[r_i][free_col];
        v[p_col] = if val == 0 { 0 } else { r - val };
    }
    (Some(v), rank, field_ops)
}

#[derive(Clone, Debug)]
pub struct HmcDlpResult {
    pub k_recovered: u64,
    pub verified: bool,
    pub fb_size: usize,
    pub smooth_factorizations_total: usize,
    pub smooth_factorizations_verified: usize,
    pub relations_collected: usize,
    pub walk_ops: u64,
    pub descent_ops: u64,
    pub total_group_ops: u64,
    pub linalg_ops: u64,
    pub reduced_norms_checked: usize,
    pub lagrange_bound_hits: usize,
    pub mean_log_norm_ratio: f64,
    pub max_log_norm_ratio: f64,
}

/// Live Hafner-McCurley L_{|Delta|}[1/2] DLP solver in Cl(Delta) of prime order r = h(Delta).
pub fn solve_cl_dlp_hafner_mccurley(
    disc: i128,
    r: u64,
    i_gen: QForm,
    i_target: QForm,
    primes: &[u64],
    rng: &mut SplitMix64,
) -> HmcDlpResult {
    let ln_d = ((-disc) as f64).ln();
    let l_half = (ln_d * ln_d.ln()).sqrt().exp();
    let fb_size = (0.72 * l_half.powf(0.35)).round().clamp(7.0, 30.0) as usize;
    let fb = build_factor_base(disc, fb_size, primes);
    let m = fb.len();
    let log2_abs_d = ((-disc) as f64).log2();

    let mut rel_rows_mod_r: Vec<Vec<u64>> = Vec::new();
    let mut smooth_factorizations_total = 0usize;
    let mut smooth_factorizations_verified = 0usize;
    let mut walk_ops = 0u64;
    let mut linalg_ops = 0u64;

    let mut reduced_norms_checked = 0usize;
    let mut lagrange_bound_hits = 0usize;
    let mut sum_log_ratio = 0.0f64;
    let mut max_log_ratio = 0.0f64;

    // Random walk in Cl(Delta) starting from a small combination of factor-base forms
    let mut cur = QForm::principal(disc);
    let mut cur_exp = vec![0i64; m];
    // Brief mixing seed (3 steps)
    for _ in 0..3 {
        let idx = rng.next_range(m as u64) as usize;
        cur = QForm::compose(cur, fb[idx].form);
        cur_exp[idx] += 1;
        walk_ops += 1;
    }

    let null_vec: Vec<u64> = loop {
        // Step by a random factor-base prime form (1 composition per trial)
        let idx = rng.next_range(m as u64) as usize;
        let sign = if rng.next_u64() & 1 == 0 { 1i64 } else { -1i64 };
        let step_form = if sign > 0 {
            fb[idx].form
        } else {
            fb[idx].form.inv()
        };
        cur = QForm::compose(cur, step_form);
        cur_exp[idx] += sign;
        walk_ops += 1;

        // Track Lagrange reduced-norm compression 3*a^2 <= |Delta|
        reduced_norms_checked += 1;
        if 3 * cur.a * cur.a <= -disc {
            lagrange_bound_hits += 1;
        }
        let lr = (cur.a as f64).log2() / log2_abs_d;
        sum_log_ratio += lr;
        if lr > max_log_ratio {
            max_log_ratio = lr;
        }

        if let Some((f_exp, _used_a)) = factor_form_over_fb(cur, &fb, true) {
            // Verify exact ideal-norm factorization: prod P_i^{f_exp[i]} == cur
            smooth_factorizations_total += 1;
            let check = eval_fb_product(&fb, &f_exp, disc);
            if check == cur {
                smooth_factorizations_verified += 1;
            }
            let mut row = vec![0u64; m];
            let mut non_zero = false;
            for i in 0..m {
                let diff = (cur_exp[i] - f_exp[i]).rem_euclid(r as i64) as u64;
                if diff != 0 {
                    non_zero = true;
                }
                row[i] = diff;
            }
            if non_zero {
                rel_rows_mod_r.push(row);
            }
            // Attempt nullspace solve once we have enough relations
            if rel_rows_mod_r.len() >= m + 3
                && (rel_rows_mod_r.len() == m + 3 || (rel_rows_mod_r.len() - (m + 3)).is_multiple_of(3))
            {
                let (ns_opt, _rk, fops) = nullspace_mod_prime(&rel_rows_mod_r, m, r);
                linalg_ops += fops;
                if let Some(v) = ns_opt {
                    break v;
                }
            }
        }
    };

    // Smooth descent for I_gen: find s >= 1 with I_gen^s smooth over FB
    let mut descent_ops = 0u64;
    let mut g_cur = i_gen;
    let mut s = 1u64;
    let log_gen = loop {
        if let Some((e_g, _)) = factor_form_over_fb(g_cur, &fb, true) {
            let mut dot = 0u64;
            for i in 0..m {
                let coeff = e_g[i].rem_euclid(r as i64) as u64;
                dot = (dot + mul_mod(coeff, null_vec[i], r)) % r;
            }
            if dot != 0 {
                let inv_s = inv_mod(s % r, r).expect("s coprime to prime r");
                break mul_mod(dot, inv_s, r);
            }
        }
        g_cur = QForm::compose(g_cur, i_gen);
        s += 1;
        descent_ops += 1;
    };

    // Smooth descent for I_target: find t >= 0 with I_target * I_gen^t smooth over FB
    let mut t_cur = i_target;
    let mut t = 0u64;
    let k_recovered = loop {
        if let Some((e_t, _)) = factor_form_over_fb(t_cur, &fb, true) {
            let mut dot = 0u64;
            for i in 0..m {
                let coeff = e_t[i].rem_euclid(r as i64) as u64;
                dot = (dot + mul_mod(coeff, null_vec[i], r)) % r;
            }
            let inv_lg = inv_mod(log_gen, r).expect("log_gen != 0 mod prime r");
            let total = mul_mod(dot, inv_lg, r);
            let t_mod = t % r;
            break if total >= t_mod {
                total - t_mod
            } else {
                total + r - t_mod
            };
        }
        t_cur = QForm::compose(t_cur, i_gen);
        t += 1;
        descent_ops += 1;
    };

    let verified = QForm::pow(i_gen, k_recovered, disc) == i_target;
    HmcDlpResult {
        k_recovered,
        verified,
        fb_size: m,
        smooth_factorizations_total,
        smooth_factorizations_verified,
        relations_collected: rel_rows_mod_r.len(),
        walk_ops,
        descent_ops,
        total_group_ops: walk_ops + descent_ops,
        linalg_ops,
        reduced_norms_checked,
        lagrange_bound_hits,
        mean_log_norm_ratio: sum_log_ratio / (reduced_norms_checked as f64),
        max_log_norm_ratio: max_log_ratio,
    }
}

/// Matched W=16 Pollard rho in Cl(Delta) of prime order r = h(Delta).
pub fn solve_cl_dlp_pollard_rho(
    disc: i128,
    r: u64,
    i_gen: QForm,
    i_target: QForm,
    rng: &mut SplitMix64,
) -> (u64, u64, bool) {
    const W: usize = 16;
    let mut total_ops = 0u64;

    loop {
        let mut steps_f = [QForm::principal(disc); W];
        let mut steps_a = [0u64; W];
        let mut steps_b = [0u64; W];
        for j in 0..W {
            let aj = 1 + rng.next_range(r - 1);
            let bj = 1 + rng.next_range(r - 1);
            steps_a[j] = aj;
            steps_b[j] = bj;
            steps_f[j] = QForm::compose(
                QForm::pow(i_gen, aj, disc),
                QForm::pow(i_target, bj, disc),
            );
        }

        let step = |f: QForm, a: u64, b: u64| -> (QForm, u64, u64) {
            let h = ((f.a as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15))
                ^ ((f.b as u64).wrapping_mul(0xbf58_476d_1ce4_e5b9));
            let idx = ((h ^ (h >> 32)) & 15) as usize;
            let nf = QForm::compose(f, steps_f[idx]);
            let na = (a + steps_a[idx]) % r;
            let nb = (b + steps_b[idx]) % r;
            (nf, na, nb)
        };

        let a0 = 1 + rng.next_range(r - 1);
        let start = QForm::pow(i_gen, a0, disc);
        let (mut tort, mut at, mut bt) = step(start, a0, 0);
        let (h1, ah1, bh1) = step(start, a0, 0);
        let (mut hare, mut ah, mut bh) = step(h1, ah1, bh1);
        total_ops += 3;

        while hare != tort && hare != tort.inv() {
            let (nt, nat, nbt) = step(tort, at, bt);
            tort = nt;
            at = nat;
            bt = nbt;
            let (h_mid, ah_mid, bh_mid) = step(hare, ah, bh);
            let (nh, nah, nbh) = step(h_mid, ah_mid, bh_mid);
            hare = nh;
            ah = nah;
            bh = nbh;
            total_ops += 3;
        }

        let cand = if hare == tort {
            let db = if bh >= bt { bh - bt } else { bh + r - bt };
            let da = if at >= ah { at - ah } else { at + r - ah };
            inv_mod(db, r).map(|inv_db| mul_mod(da, inv_db, r))
        } else {
            // hare == tort^{-1} => (ah + at) + (bh + bt) * k == 0 (mod r)
            let sb = (bh + bt) % r;
            let sa = (ah + at) % r;
            let neg_sa = if sa == 0 { 0 } else { r - sa };
            inv_mod(sb, r).map(|inv_sb| mul_mod(neg_sa, inv_sb, r))
        };

        if let Some(k) = cand {
            if QForm::pow(i_gen, k, disc) == i_target {
                return (k, total_ops, true);
            }
        }
    }
}

// ============================================================================
// 7. Panel 2: Exact Relation-Lattice HNF Class-Number Recovery
// ============================================================================

#[derive(Clone, Debug)]
pub struct HnfRecoveryResult {
    pub h_hnf: u64,
    pub fb_size: usize,
    pub relations_used: usize,
    pub relations_verified: usize,
    pub walk_ops: u64,
}

/// Recover exact h(Delta) directly from the exact BigInt HNF determinant of the
/// Hafner-McCurley smooth-form relation lattice, terminating purely by the analytic
/// Euler-product window [0.65 * h*, 1.35 * h*] without peeking at ground-truth h_enum.
pub fn recover_class_number_via_hnf(
    disc: i128,
    primes: &[u64],
    rng: &mut SplitMix64,
) -> HnfRecoveryResult {
    let h_est = analytic_class_number_est(disc, primes);
    let ln_d = ((-disc) as f64).ln();
    // Choose compact generating factor base (Bach/Minkowski scale)
    let fb_size = (0.42 * ln_d * ln_d / 6.0).round().clamp(8.0, 14.0) as usize;
    let fb = build_factor_base(disc, fb_size, primes);
    let m = fb.len();
    let mut hnf = IncrementalHnf::new(m);

    let mut cur = QForm::principal(disc);
    let mut cur_exp = vec![0i64; m];
    let mut walk_ops = 0u64;
    let mut relations_used = 0usize;
    let mut relations_verified = 0usize;

    // Seed walk with 4 steps
    for _ in 0..4 {
        let idx = rng.next_range(m as u64) as usize;
        cur = QForm::compose(cur, fb[idx].form);
        cur_exp[idx] += 1;
        walk_ops += 1;
    }

    let lo_bound = (0.65 * h_est).max(1.0);
    let hi_bound = 1.35 * h_est + 1.0;

    loop {
        let idx = rng.next_range(m as u64) as usize;
        let sign = if rng.next_u64() & 1 == 0 { 1i64 } else { -1i64 };
        let step_form = if sign > 0 {
            fb[idx].form
        } else {
            fb[idx].form.inv()
        };
        cur = QForm::compose(cur, step_form);
        cur_exp[idx] += sign;
        walk_ops += 1;

        if let Some((f_exp, _)) = factor_form_over_fb(cur, &fb, true) {
            if eval_fb_product(&fb, &f_exp, disc) == cur {
                relations_verified += 1;
            }
            let rel: Vec<i64> = cur_exp
                .iter()
                .zip(f_exp.iter())
                .map(|(&a, &b)| a - b)
                .collect();
            if rel.iter().any(|&x| x != 0) {
                hnf.insert_row(&rel);
                relations_used += 1;
                if relations_used >= m + 6 && relations_used.is_multiple_of(2) {
                    if let Some(det_big) = hnf.determinant() {
                        if let Some(det_u64) = det_big.to_u64() {
                            let df = det_u64 as f64;
                            if df >= lo_bound && df <= hi_bound {
                                // Run 4 more confirmation relations to ensure full lattice saturation
                                let mut confirmed = true;
                                let mut extra_found = 0usize;
                                while extra_found < 4 {
                                    let idx2 = rng.next_range(m as u64) as usize;
                                    let sign2 = if rng.next_u64() & 1 == 0 { 1i64 } else { -1i64 };
                                    let sf2 = if sign2 > 0 {
                                        fb[idx2].form
                                    } else {
                                        fb[idx2].form.inv()
                                    };
                                    cur = QForm::compose(cur, sf2);
                                    cur_exp[idx2] += sign2;
                                    walk_ops += 1;
                                    if let Some((fe2, _)) = factor_form_over_fb(cur, &fb, true) {
                                        if eval_fb_product(&fb, &fe2, disc) == cur {
                                            relations_verified += 1;
                                        }
                                        let rel2: Vec<i64> = cur_exp
                                            .iter()
                                            .zip(fe2.iter())
                                            .map(|(&a, &b)| a - b)
                                            .collect();
                                        if rel2.iter().any(|&x| x != 0) {
                                            hnf.insert_row(&rel2);
                                            relations_used += 1;
                                            extra_found += 1;
                                        }
                                    }
                                }
                                let det_after = hnf
                                    .determinant()
                                    .and_then(|d| d.to_u64())
                                    .unwrap_or(det_u64);
                                if det_after != det_u64 {
                                    confirmed = false;
                                }
                                if confirmed {
                                    return HnfRecoveryResult {
                                        h_hnf: det_after,
                                        fb_size: m,
                                        relations_used,
                                        relations_verified,
                                        walk_ops,
                                    };
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}

// ============================================================================
// 8. Prime-Order Elliptic Curve E(F_p) Engine (Panels 3 & 4)
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum EcPoint {
    Infinity,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct CurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub gen: EcPoint,
}

impl CurveFp {
    pub fn rhs(&self, x: u64) -> u64 {
        let x2 = mul_mod(x, x, self.p);
        let x3 = mul_mod(x2, x, self.p);
        let ax = mul_mod(self.a, x, self.p);
        (x3 + ax + self.b) % self.p
    }

    pub fn is_on_curve(&self, pt: EcPoint) -> bool {
        match pt {
            EcPoint::Infinity => true,
            EcPoint::Affine(x, y) => {
                x < self.p && y < self.p && mul_mod(y, y, self.p) == self.rhs(x)
            }
        }
    }

    pub fn neg(&self, pt: EcPoint) -> EcPoint {
        match pt {
            EcPoint::Infinity => EcPoint::Infinity,
            EcPoint::Affine(x, y) => {
                if y == 0 {
                    EcPoint::Affine(x, 0)
                } else {
                    EcPoint::Affine(x, self.p - y)
                }
            }
        }
    }

    pub fn add(&self, p1: EcPoint, p2: EcPoint) -> EcPoint {
        match (p1, p2) {
            (EcPoint::Infinity, q) | (q, EcPoint::Infinity) => q,
            (EcPoint::Affine(x1, y1), EcPoint::Affine(x2, y2)) => {
                let p = self.p;
                if x1 == x2 {
                    if (y1 + y2) % p == 0 {
                        return EcPoint::Infinity;
                    }
                    let num = (3 * mul_mod(x1, x1, p) + self.a) % p;
                    let den = (2 * y1) % p;
                    let inv_d = inv_mod(den, p).expect("non-zero 2*y1");
                    let lam = mul_mod(num, inv_d, p);
                    let x3 = (mul_mod(lam, lam, p) + 2 * p - x1 - x2) % p;
                    let y3 = (mul_mod(lam, (x1 + p - x3) % p, p) + p - y1) % p;
                    EcPoint::Affine(x3, y3)
                } else {
                    let num = (y2 + p - y1) % p;
                    let den = (x2 + p - x1) % p;
                    let inv_d = inv_mod(den, p).expect("x1 != x2");
                    let lam = mul_mod(num, inv_d, p);
                    let x3 = (mul_mod(lam, lam, p) + 2 * p - x1 - x2) % p;
                    let y3 = (mul_mod(lam, (x1 + p - x3) % p, p) + p - y1) % p;
                    EcPoint::Affine(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut pt: EcPoint) -> EcPoint {
        let mut acc = EcPoint::Infinity;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, pt);
            }
            k >>= 1;
            if k > 0 {
                pt = self.add(pt, pt);
            }
        }
        acc
    }

    pub fn lift_x_canonical(&self, x: u64) -> Option<EcPoint> {
        if x >= self.p {
            return None;
        }
        let r = self.rhs(x);
        let y = tonelli_shanks(r, self.p)?;
        let y_canon = y.min(self.p - y);
        Some(EcPoint::Affine(x, y_canon))
    }

    /// Exact point count via Shanks-Mestre BSGS on random point + exact verification.
    pub fn count_order_fast(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<u64> {
        let dummy = Self {
            p,
            a,
            b,
            order: 0,
            gen: EcPoint::Infinity,
        };
        let bound = (2.0 * (p as f64).sqrt()).floor() as u64;
        let lo = p + 1 - bound;
        let hi = p + 1 + bound;
        let width = hi - lo + 1;
        let m = (isqrt_u128(width as u128) as u64) + 1;

        // Pick a random point on the curve
        let mut pt = EcPoint::Infinity;
        for _ in 0..64 {
            let x = rng.next_range(p);
            if let Some(q) = dummy.lift_x_canonical(x) {
                if q != EcPoint::Infinity {
                    pt = q;
                    break;
                }
            }
        }
        if pt == EcPoint::Infinity {
            return None;
        }

        // Baby steps: [j]pt for j in 0..m
        let mut table: HashMap<EcPoint, u64> = HashMap::with_capacity(m as usize + 1);
        let mut cur = EcPoint::Infinity;
        for j in 0..m {
            table.entry(cur).or_insert(j);
            cur = dummy.add(cur, pt);
        }

        let step = dummy.scalar_mul(m, pt);
        let step_neg = dummy.neg(step);
        let mut giant = dummy.scalar_mul(p + 1, pt);
        let mut giant_back = giant;
        let mut hits: Vec<u64> = Vec::new();
        let max_i = (bound / m) + 2;

        for i in 0..=max_i {
            if let Some(&j) = table.get(&giant) {
                let c = p + 1 + i * m - j;
                if c >= lo && c <= hi && dummy.scalar_mul(c, pt) == EcPoint::Infinity {
                    hits.push(c);
                }
            }
            if let Some(&j) = table.get(&dummy.neg(giant)) {
                let c = p + 1 + i * m + j;
                if c >= lo && c <= hi && dummy.scalar_mul(c, pt) == EcPoint::Infinity {
                    hits.push(c);
                }
            }
            if i > 0 {
                if let Some(&j) = table.get(&giant_back) {
                    if p + 1 >= i * m + j {
                        let c = p + 1 - i * m - j;
                        if c >= lo && c <= hi && dummy.scalar_mul(c, pt) == EcPoint::Infinity {
                            hits.push(c);
                        }
                    }
                }
                if let Some(&j) = table.get(&dummy.neg(giant_back)) {
                    if p + 1 + j >= i * m {
                        let c = p + 1 + j - i * m;
                        if c >= lo && c <= hi && dummy.scalar_mul(c, pt) == EcPoint::Infinity {
                            hits.push(c);
                        }
                    }
                }
            }
            giant = dummy.add(giant, step);
            giant_back = dummy.add(giant_back, step_neg);
        }

        hits.sort_unstable();
        hits.dedup();
        if hits.len() == 1 {
            Some(hits[0])
        } else {
            None
        }
    }

    pub fn generate_cold_prime_order(bits: u32, rng: &mut SplitMix64) -> Self {
        let lo = 1u64 << (bits - 1);
        let span = 1u64 << (bits - 1);
        loop {
            let p = (lo + rng.next_range(span)) | 1;
            if p < 100 || !is_prime_u64(p) {
                continue;
            }
            for _ in 0..24 {
                let a = 1 + rng.next_range(p - 1);
                let b = 1 + rng.next_range(p - 1);
                let disc_c = (4 * mul_mod(mul_mod(a, a, p), a, p)
                    + 27 * mul_mod(b, b, p))
                    % p;
                if disc_c == 0 {
                    continue;
                }
                if let Some(n) = Self::count_order_fast(p, a, b, rng) {
                    if n != p && is_prime_u64(n) {
                        let mut curve = Self {
                            p,
                            a,
                            b,
                            order: n,
                            gen: EcPoint::Infinity,
                        };
                        // Pick deterministic generator on curve and double-check [n]G == O
                        for x in 1..p {
                            if let Some(g) = curve.lift_x_canonical(x) {
                                if curve.scalar_mul(n, g) == EcPoint::Infinity {
                                    curve.gen = g;
                                    // Extra check on second independent point
                                    let mut ok = true;
                                    for x2 in (x + 1)..(x + 20).min(p) {
                                        if let Some(g2) = curve.lift_x_canonical(x2) {
                                            if curve.scalar_mul(n, g2) != EcPoint::Infinity {
                                                ok = false;
                                            }
                                            break;
                                        }
                                    }
                                    if ok {
                                        return curve;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}

/// W=16 canonical negation-map Pollard rho on prime-order E(F_p) with O(1) RAM (< 2 KiB).
/// Canonicalizes every point to y <= p/2 (negating (a, b) mod N when y > p/2), working
/// directly on E(F_p)/{+-1}. Returns (k_recovered, group_ops, peak_ram_bytes, verified).
pub fn solve_ec_pollard_rho_w16_neg(
    curve: &CurveFp,
    target: EcPoint,
    rng: &mut SplitMix64,
) -> (u64, u64, usize, bool) {
    const W: usize = 16;
    let n = curve.order;
    let half_p = curve.p / 2;
    let mut total_ops = 0u64;
    let peak_ram_bytes = W * (std::mem::size_of::<EcPoint>() + 16) + 96;

    loop {
        let mut steps_p = [EcPoint::Infinity; W];
        let mut steps_a = [0u64; W];
        let mut steps_b = [0u64; W];
        for j in 0..W {
            let aj = 1 + rng.next_range(n - 1);
            let bj = 1 + rng.next_range(n - 1);
            steps_a[j] = aj;
            steps_b[j] = bj;
            steps_p[j] = curve.add(
                curve.scalar_mul(aj, curve.gen),
                curve.scalar_mul(bj, target),
            );
        }

        let canonicalize = |pt: EcPoint, a: u64, b: u64| -> (EcPoint, u64, u64) {
            match pt {
                EcPoint::Infinity => (EcPoint::Infinity, a, b),
                EcPoint::Affine(x, y) => {
                    if y > half_p {
                        let na = if a == 0 { 0 } else { n - a };
                        let nb = if b == 0 { 0 } else { n - b };
                        (EcPoint::Affine(x, curve.p - y), na, nb)
                    } else {
                        (pt, a, b)
                    }
                }
            }
        };

        let bucket = |pt: EcPoint| -> usize {
            match pt {
                EcPoint::Infinity => 0usize,
                EcPoint::Affine(x, _) => {
                    let h = x.wrapping_mul(0x9e37_79b9_7f4a_7c15);
                    ((h ^ (h >> 32)) & 15) as usize
                }
            }
        };

        let step = |pt: EcPoint, a: u64, b: u64| -> (EcPoint, u64, u64, u64) {
            let idx = bucket(pt);
            let (q, qa, qb) = canonicalize(
                curve.add(pt, steps_p[idx]),
                (a + steps_a[idx]) % n,
                (b + steps_b[idx]) % n,
            );
            // Deterministic 2-cycle escape on E(F_p)/{+-1}: if bucket(q) == idx, advance once more.
            if bucket(q) == idx {
                let idx2 = (idx + 1) & 15;
                let (q2, qa2, qb2) = canonicalize(
                    curve.add(q, steps_p[idx2]),
                    (qa + steps_a[idx2]) % n,
                    (qb + steps_b[idx2]) % n,
                );
                (q2, qa2, qb2, 2)
            } else {
                (q, qa, qb, 1)
            }
        };

        let a0 = 1 + rng.next_range(n - 1);
        let (start, sa0, sb0) = canonicalize(curve.scalar_mul(a0, curve.gen), a0, 0);
        let (mut tort, mut at, mut bt, c0) = step(start, sa0, sb0);
        let (h1, ah1, bh1, c1) = step(start, sa0, sb0);
        let (mut hare, mut ah, mut bh, c2) = step(h1, ah1, bh1);
        total_ops += c0 + c1 + c2;

        while hare != tort {
            let (nt, nat, nbt, ct) = step(tort, at, bt);
            tort = nt;
            at = nat;
            bt = nbt;
            let (h_mid, ah_mid, bh_mid, ch1) = step(hare, ah, bh);
            let (nh, nah, nbh, ch2) = step(h_mid, ah_mid, bh_mid);
            hare = nh;
            ah = nah;
            bh = nbh;
            total_ops += ct + ch1 + ch2;
        }

        let db = if bh >= bt { bh - bt } else { bh + n - bt };
        let da = if at >= ah { at - ah } else { at + n - ah };
        if let Some(inv_db) = inv_mod(db, n) {
            let k = mul_mod(da, inv_db, n);
            if curve.scalar_mul(k, curve.gen) == target {
                return (k, total_ops, peak_ram_bytes, true);
            }
        }
    }
}

/// Factor `x` over primes `<= 19`. Returns `Some(exps)` if `x > 0` is 19-smooth.
pub const SMOOTH19_PRIMES: [u64; 8] = [2, 3, 5, 7, 11, 13, 17, 19];

pub fn factor_19_smooth(x: u64) -> Option<[u32; 8]> {
    if x == 0 {
        return None;
    }
    let mut rem = x;
    let mut exps = [0u32; 8];
    for (i, &p) in SMOOTH19_PRIMES.iter().enumerate() {
        while rem.is_multiple_of(p) {
            rem /= p;
            exps[i] += 1;
        }
    }
    if rem == 1 {
        Some(exps)
    } else {
        None
    }
}

// ============================================================================
// 9. Exact Statistics: OLS, ROC AUC, Miller-Madow Bias-Corrected MI
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r_squared: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
}

pub fn fit_ols(xs: &[f64], ys: &[f64]) -> OlsFit {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut sxx = 0.0f64;
    let mut sxy = 0.0f64;
    let mut syy = 0.0f64;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0f64;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let r = y - (intercept + slope * x);
        sse += r * r;
    }
    let r_squared = if syy > 0.0 { 1.0 - sse / syy } else { 0.0 };
    let se_slope = if xs.len() > 2 && sxx > 0.0 {
        (sse / ((xs.len() - 2) as f64) / sxx).sqrt()
    } else {
        0.0
    };
    let t_crit = if xs.len() <= 20 { 2.12 } else { 2.05 };
    OlsFit {
        slope,
        intercept,
        r_squared,
        ci95_low: slope - t_crit * se_slope,
        ci95_high: slope + t_crit * se_slope,
    }
}

/// Exact ROC AUC for binary predictor `pred` in {0, 1} against binary label `label` in {0, 1}.
pub fn binary_roc_auc(preds: &[bool], labels: &[bool]) -> f64 {
    let mut tp = 0u64;
    let mut fp = 0u64;
    let mut tn = 0u64;
    let mut fn_ = 0u64;
    for (&p, &y) in preds.iter().zip(labels.iter()) {
        match (p, y) {
            (true, true) => tp += 1,
            (true, false) => fp += 1,
            (false, false) => tn += 1,
            (false, true) => fn_ += 1,
        }
    }
    let pos = tp + fn_;
    let neg = fp + tn;
    if pos == 0 || neg == 0 {
        return 0.5;
    }
    // Mann-Whitney U with exact tie half-credit for binary score:
    // concordant = tp * tn, ties = tp * fp + fn * tn
    let u = (tp as f64) * (tn as f64)
        + 0.5 * ((tp as f64) * (fp as f64) + (fn_ as f64) * (tn as f64));
    u / ((pos as f64) * (neg as f64))
}

/// Miller-Madow bias-corrected mutual information (in bits) for 2x2 contingency table.
pub fn binary_mi_bc_bits(xs: &[bool], ys: &[bool]) -> f64 {
    let mut counts = [[0u64; 2]; 2];
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        counts[usize::from(x)][usize::from(y)] += 1;
    }
    let n = xs.len() as f64;
    if n == 0.0 {
        return 0.0;
    }
    let rx = [
        (counts[0][0] + counts[0][1]) as f64,
        (counts[1][0] + counts[1][1]) as f64,
    ];
    let cy = [
        (counts[0][0] + counts[1][0]) as f64,
        (counts[0][1] + counts[1][1]) as f64,
    ];
    let mut mi = 0.0f64;
    let mut k_xy = 0usize;
    for i in 0..2 {
        for j in 0..2 {
            let c = counts[i][j] as f64;
            if c > 0.0 {
                k_xy += 1;
                mi += (c / n) * ((c * n) / (rx[i] * cy[j])).log2();
            }
        }
    }
    let k_x = rx.iter().filter(|&&v| v > 0.0).count();
    let k_y = cy.iter().filter(|&&v| v > 0.0).count();
    let df = k_xy.saturating_sub(k_x + k_y - 1);
    let bias = (df as f64) / (2.0 * n * 2.0f64.ln());
    (mi - bias).max(0.0)
}

// ============================================================================
// 10. Comprehensive Unit Tests (timeout 15 cargo test --release < 2 s)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    fn naive_class_number(disc: i128) -> u64 {
        let a_max = isqrt_u128(((-disc) / 3) as u128) as i128;
        let mut cnt = 0u64;
        for a in 1..=a_max {
            for b in (-a + 1)..=a {
                if (b - disc).rem_euclid(2) != 0 {
                    continue;
                }
                let num = b * b - disc;
                let den = 4 * a;
                if num % den == 0 {
                    let c = num / den;
                    if (a < c || (a == c && b >= 0)) && gcd_i128(a, gcd_i128(b, c)) == 1 {
                        cnt += 1;
                    }
                }
            }
        }
        cnt
    }

    #[test]
    fn test_qform_algebra_and_lagrange_bound() {
        let primes = sieve_primes(500);
        let discs = [-23i128, -47, -71, -163, -10007, -104723];
        for &d in &discs {
            let id = QForm::principal(d);
            assert_eq!(id.disc(), d);
            assert!(id.is_reduced());
            let fb = build_factor_base(d, 8, &primes);
            for i in 0..fb.len().min(5) {
                let f1 = fb[i].form;
                assert_eq!(f1.disc(), d);
                assert!(f1.is_reduced());
                assert!(3 * f1.a * f1.a <= -d);
                assert_eq!(QForm::compose(f1, f1.inv()), id);
                assert_eq!(QForm::compose(f1, id), f1);
                for j in 0..fb.len().min(5) {
                    let f2 = fb[j].form;
                    assert_eq!(QForm::compose(f1, f2), QForm::compose(f2, f1));
                    for pf3 in fb.iter().take(fb.len().min(4)) {
                        let f3 = pf3.form;
                        let lhs = QForm::compose(QForm::compose(f1, f2), f3);
                        let rhs = QForm::compose(f1, QForm::compose(f2, f3));
                        assert_eq!(lhs, rhs);
                    }
                }
            }
        }
    }

    #[test]
    fn test_exact_enum_parity_fundamental_and_nonfundamental() {
        // Test both fundamental (Delta = -p) and non-fundamental (conductor v > 1) discriminants
        let discs = [
            -23i128, -31, -47, -71, -163, -255, -399, -1007, -1024, -1728, -4091, -4096, -12347,
            -25000,
        ];
        for &d in &discs {
            assert_eq!(
                exact_class_number_enum(d),
                naive_class_number(d),
                "class number mismatch at disc={d}"
            );
        }
    }

    #[test]
    fn test_ideal_norm_factorization_exact() {
        let primes = sieve_primes(500);
        let d = -100_003i128;
        let fb = build_factor_base(d, 12, &primes);
        let mut rng = SplitMix64::new(42);
        let mut checked = 0usize;
        let mut cur = QForm::principal(d);
        for _ in 0..500 {
            let idx = rng.next_range(fb.len() as u64) as usize;
            cur = QForm::compose(cur, fb[idx].form);
            if let Some((e, _)) = factor_form_over_fb(cur, &fb, true) {
                assert_eq!(eval_fb_product(&fb, &e, d), cur);
                checked += 1;
            }
        }
        assert!(checked >= 20, "expected >= 20 smooth factorizations");
    }

    #[test]
    fn test_bigint_and_incremental_hnf() {
        let a = BigInt::from_i128(123_456_789_012_345_678_901_234i128);
        let b = BigInt::from_i128(98_765_432_109_876i128);
        let (q, r) = a.div_rem_euclid(&b);
        assert_eq!(q.mul(&b).add(&r), a);

        // Known lattice with determinant 15
        let mut hnf = IncrementalHnf::new(2);
        hnf.insert_row(&[6, 9]);
        hnf.insert_row(&[10, 20]);
        hnf.insert_row(&[3, 12]);
        let det = hnf.determinant().unwrap().to_u64().unwrap();
        assert_eq!(det, 15);
    }

    #[test]
    fn test_hnf_recovers_exact_h_small_disc() {
        let primes = sieve_primes(4000);
        let mut rng = SplitMix64::new(1337);
        for &d in &[-40003i128, -100_003, -262_139] {
            let h_true = exact_class_number_enum(d);
            let res = recover_class_number_via_hnf(d, &primes, &mut rng);
            assert_eq!(res.h_hnf, h_true, "HNF mismatch for disc={d}");
        }
    }

    #[test]
    fn test_hmc_dlp_and_cl_rho_parity() {
        let primes = sieve_primes(4000);
        let mut rng = SplitMix64::new(777);
        let (disc, h) = generate_prime_h_discriminant(24, 10, 14, &mut rng, &primes);
        let fb = build_factor_base(disc, 10, &primes);
        let gen = fb[2].form;
        let k_true = 1 + rng.next_range(h - 1);
        let target = QForm::pow(gen, k_true, disc);

        let hmc = solve_cl_dlp_hafner_mccurley(disc, h, gen, target, &primes, &mut rng);
        assert!(hmc.verified);
        assert_eq!(hmc.k_recovered, k_true);

        let (k_rho, _, ok_rho) = solve_cl_dlp_pollard_rho(disc, h, gen, target, &mut rng);
        assert!(ok_rho);
        assert_eq!(k_rho, k_true);
    }

    #[test]
    fn test_ec_group_law_and_rho() {
        let mut rng = SplitMix64::new(999);
        let curve = CurveFp::generate_cold_prime_order(14, &mut rng);
        assert!(is_prime_u64(curve.order));
        assert_eq!(curve.scalar_mul(curve.order, curve.gen), EcPoint::Infinity);
        let k_true = 1 + rng.next_range(curve.order - 1);
        let q = curve.scalar_mul(k_true, curve.gen);
        let (k_rec, _, ram, ok) = solve_ec_pollard_rho_w16_neg(&curve, q, &mut rng);
        assert!(ok);
        assert_eq!(k_rec, k_true);
        assert!(ram < 2048);
    }
}
