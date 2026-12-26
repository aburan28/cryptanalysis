#![forbid(unsafe_code)]

use std::cmp::Ordering;
use std::collections::{HashMap, HashSet};
use std::time::Instant;

// ============================================================================
// 1. Deterministic SplitMix64 PRNG & Modular Number Theory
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
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub fn next_range(&mut self, lo: u64, hi: u64) -> u64 {
        assert!(lo <= hi);
        let span = hi - lo + 1;
        if span == 0 {
            return self.next_u64();
        }
        lo + (self.next_u64() % span)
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

pub fn mod_mul_u64(a: u64, b: u64, m: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(m)) as u64
}

pub fn mod_pow_u64(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut res = 1u64;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mod_mul_u64(res, base, m);
        }
        base = mod_mul_u64(base, base, m);
        exp >>= 1;
    }
    res
}

pub fn mod_inv_u64(a: u64, m: u64) -> Option<u64> {
    if m <= 1 {
        return None;
    }
    let mut t = 0i128;
    let mut new_t = 1i128;
    let mut r = i128::from(m);
    let mut new_r = i128::from(a % m);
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
        t += i128::from(m);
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
    let d = n - 1;
    let s = d.trailing_zeros();
    let odd = d >> s;
    for &a in &SMALL {
        if a >= n {
            continue;
        }
        let mut x = mod_pow_u64(a, odd, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut witness = true;
        for _ in 1..s {
            x = mod_mul_u64(x, x, n);
            if x == n - 1 {
                witness = false;
                break;
            }
        }
        if witness {
            return false;
        }
    }
    true
}

pub fn sample_prime_bits(rng: &mut SplitMix64, bits: u32) -> u64 {
    assert!((4..=62).contains(&bits));
    let lo = 1u64 << (bits - 1);
    let mask = (1u64 << bits) - 1;
    loop {
        let cand = (rng.next_u64() & mask) | lo | 1;
        if is_prime_u64(cand) {
            return cand;
        }
    }
}

pub fn sample_rsa_modulus(rng: &mut SplitMix64, bits: u32, require_e3: bool) -> (u64, u64, u64) {
    let p_bits = bits.div_ceil(2);
    let q_bits = bits - p_bits;
    let lo_m = 1u64 << (bits - 1);
    let hi_m = (1u64 << bits) - 1;
    loop {
        let mut p = sample_prime_bits(rng, p_bits);
        let mut q = sample_prime_bits(rng, q_bits);
        if p == q {
            continue;
        }
        if p < q {
            std::mem::swap(&mut p, &mut q);
        }
        if require_e3 && ((p - 1).is_multiple_of(3) || (q - 1).is_multiple_of(3)) {
            continue;
        }
        let m128 = u128::from(p) * u128::from(q);
        if m128 >= u128::from(lo_m) && m128 <= u128::from(hi_m) {
            let m = m128 as u64;
            // Ensure balanced factors: p / sqrt(M) in [1.01, 1.35] so p > sqrt(M)
            let sqrt_m = (m as f64).sqrt();
            let ratio = (p as f64) / sqrt_m;
            if (1.01..=1.35).contains(&ratio) {
                return (m, p, q);
            }
        }
    }
}

pub fn legendre_symbol(a: u64, p: u64) -> i32 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = mod_pow_u64(a, (p - 1) >> 1, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

pub fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(n);
    }
    if legendre_symbol(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow_u64(n, (p + 1) >> 2, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q & 1 == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while legendre_symbol(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow_u64(z, q, p);
    let mut t = mod_pow_u64(n, q, p);
    let mut r = mod_pow_u64(n, (q + 1) >> 1, p);
    while t != 1 {
        let mut i = 1u32;
        let mut tmp = mod_mul_u64(t, t, p);
        while tmp != 1 {
            tmp = mod_mul_u64(tmp, tmp, p);
            i += 1;
        }
        let b = mod_pow_u64(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mod_mul_u64(b, b, p);
        t = mod_mul_u64(t, c, p);
        r = mod_mul_u64(r, b, p);
    }
    Some(r)
}

// ============================================================================
// 2. Zero-Dependency Exact Arbitrary-Precision BigInt
// ============================================================================

#[derive(Clone, Debug, Eq, PartialEq)]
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

    pub fn from_u128(v: u128) -> Self {
        if v == 0 {
            Self::zero()
        } else {
            let lo = v as u64;
            let hi = (v >> 64) as u64;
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
    }

    pub fn from_i128(v: i128) -> Self {
        if v == 0 {
            Self::zero()
        } else if v < 0 {
            let mut b = Self::from_u128(v.unsigned_abs());
            b.neg = true;
            b
        } else {
            Self::from_u128(v as u128)
        }
    }

    pub fn from_f64_round(val: f64) -> Self {
        if !val.is_finite() || val.abs() < 0.5 {
            return Self::zero();
        }
        let neg = val < 0.0;
        let a = val.abs();
        if a < (1u128 << 120) as f64 {
            let mut out = Self::from_u128(a.round() as u128);
            if !out.is_zero() {
                out.neg = neg;
            }
            return out;
        }
        let bits = a.to_bits();
        let mant = (bits & ((1u64 << 52) - 1)) | (1u64 << 52);
        let exp = (((bits >> 52) & 0x7ff) as i32) - 1023 - 52;
        assert!(exp >= 0);
        let mut out = Self::from_u64(mant).shl_bits(exp as usize);
        if !out.is_zero() {
            out.neg = neg;
        }
        out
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
        self.neg && !self.limbs.is_empty()
    }

    pub fn signum(&self) -> i32 {
        if self.is_zero() {
            0
        } else if self.neg {
            -1
        } else {
            1
        }
    }

    pub fn neg_ref(&self) -> Self {
        let mut c = self.clone();
        if !c.is_zero() {
            c.neg = !c.neg;
        }
        c
    }

    pub fn abs_ref(&self) -> Self {
        let mut c = self.clone();
        c.neg = false;
        c
    }

    pub fn bit_len(&self) -> usize {
        if let Some(&top) = self.limbs.last() {
            (self.limbs.len() - 1) * 64 + (64 - top.leading_zeros() as usize)
        } else {
            0
        }
    }

    pub fn shl_bits(&self, shift: usize) -> Self {
        if self.is_zero() || shift == 0 {
            return self.clone();
        }
        let word_shift = shift / 64;
        let bit_shift = shift % 64;
        let mut limbs = vec![0u64; word_shift];
        let mut carry = 0u64;
        for &w in &self.limbs {
            if bit_shift == 0 {
                limbs.push(w);
            } else {
                limbs.push((w << bit_shift) | carry);
                carry = w >> (64 - bit_shift);
            }
        }
        if carry != 0 {
            limbs.push(carry);
        }
        let mut res = Self {
            neg: self.neg,
            limbs,
        };
        res.normalize();
        res
    }

    fn cmp_mag(a: &[u64], b: &[u64]) -> Ordering {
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

    fn add_mag(a: &[u64], b: &[u64]) -> Vec<u64> {
        let n = a.len().max(b.len());
        let mut out = Vec::with_capacity(n + 1);
        let mut carry = 0u128;
        for i in 0..n {
            let av = u128::from(*a.get(i).unwrap_or(&0));
            let bv = u128::from(*b.get(i).unwrap_or(&0));
            let s = av + bv + carry;
            out.push(s as u64);
            carry = s >> 64;
        }
        if carry != 0 {
            out.push(carry as u64);
        }
        out
    }

    fn sub_mag(a: &[u64], b: &[u64]) -> Vec<u64> {
        // Assumes |a| >= |b|
        let mut out = Vec::with_capacity(a.len());
        let mut borrow = 0u128;
        for (i, &av_u64) in a.iter().enumerate() {
            let av = u128::from(av_u64);
            let bv = u128::from(*b.get(i).unwrap_or(&0)) + borrow;
            if av >= bv {
                out.push((av - bv) as u64);
                borrow = 0;
            } else {
                out.push(((1u128 << 64) + av - bv) as u64);
                borrow = 1;
            }
        }
        out
    }

    pub fn add_ref(&self, other: &Self) -> Self {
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

    pub fn sub_ref(&self, other: &Self) -> Self {
        self.add_ref(&other.neg_ref())
    }

    pub fn mul_ref(&self, other: &Self) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u64; self.limbs.len() + other.limbs.len()];
        for (i, &av) in self.limbs.iter().enumerate() {
            let mut carry = 0u128;
            for (j, &bv) in other.limbs.iter().enumerate() {
                let prod = u128::from(av) * u128::from(bv) + u128::from(out[i + j]) + carry;
                out[i + j] = prod as u64;
                carry = prod >> 64;
            }
            let mut k = i + other.limbs.len();
            while carry != 0 {
                let s = u128::from(out[k]) + carry;
                out[k] = s as u64;
                carry = s >> 64;
                k += 1;
            }
        }
        let mut res = Self {
            neg: self.neg != other.neg,
            limbs: out,
        };
        res.normalize();
        res
    }

    pub fn mul_u64(&self, k: u64) -> Self {
        if self.is_zero() || k == 0 {
            return Self::zero();
        }
        let mut out = Vec::with_capacity(self.limbs.len() + 1);
        let mut carry = 0u128;
        for &w in &self.limbs {
            let p = u128::from(w) * u128::from(k) + carry;
            out.push(p as u64);
            carry = p >> 64;
        }
        if carry != 0 {
            out.push(carry as u64);
        }
        let mut res = Self {
            neg: self.neg,
            limbs: out,
        };
        res.normalize();
        res
    }

    pub fn div_rem_u64(&self, d: u64) -> (Self, u64) {
        assert!(d > 0);
        if self.is_zero() {
            return (Self::zero(), 0);
        }
        let mut q = vec![0u64; self.limbs.len()];
        let mut rem = 0u128;
        let dv = u128::from(d);
        for i in (0..self.limbs.len()).rev() {
            let cur = (rem << 64) | u128::from(self.limbs[i]);
            q[i] = (cur / dv) as u64;
            rem = cur % dv;
        }
        let mut res = Self {
            neg: self.neg,
            limbs: q,
        };
        res.normalize();
        (res, rem as u64)
    }

    pub fn div_exact_pow_u64(&self, base: u64, exp: usize) -> Self {
        let mut cur = self.clone();
        for _ in 0..exp {
            let (q, r) = cur.div_rem_u64(base);
            assert_eq!(r, 0, "expected exact division by X^k during unscaling");
            cur = q;
        }
        cur
    }

    pub fn pow_u32(&self, mut exp: u32) -> Self {
        let mut res = Self::one();
        let mut base = self.clone();
        while exp > 0 {
            if exp & 1 == 1 {
                res = res.mul_ref(&base);
            }
            exp >>= 1;
            if exp > 0 {
                base = base.mul_ref(&base);
            }
        }
        res
    }

    pub fn to_f64_scaled(&self, shift_bits: i32) -> f64 {
        if self.is_zero() {
            return 0.0;
        }
        let n = self.limbs.len();
        let top_limbs = n.min(3);
        let mut acc = 0.0f64;
        for idx in (n - top_limbs)..n {
            let bit_pos = (idx as i32) * 64 - shift_bits;
            acc += (self.limbs[idx] as f64) * 2.0f64.powi(bit_pos);
        }
        if self.neg {
            -acc
        } else {
            acc
        }
    }

    pub fn log2_abs(&self) -> f64 {
        if self.is_zero() {
            return f64::NEG_INFINITY;
        }
        let bl = self.bit_len() as i32;
        let scaled = self.to_f64_scaled(bl - 53).abs();
        (bl - 53) as f64 + scaled.log2()
    }

    pub fn to_i128(&self) -> Option<i128> {
        if self.limbs.is_empty() {
            return Some(0);
        }
        if self.limbs.len() > 2 {
            return None;
        }
        let lo = u128::from(self.limbs[0]);
        let hi = u128::from(*self.limbs.get(1).unwrap_or(&0));
        let mag = lo | (hi << 64);
        if self.neg {
            if mag <= (i128::MAX as u128) + 1 {
                Some(-(mag as i128))
            } else {
                None
            }
        } else if mag <= i128::MAX as u128 {
            Some(mag as i128)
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

pub fn vec_norm_sq(v: &[BigInt]) -> BigInt {
    let mut acc = BigInt::zero();
    for x in v {
        acc = acc.add_ref(&x.mul_ref(x));
    }
    acc
}

pub fn vec_norm_ratio(norm_sq: &BigInt, threshold_sq: &BigInt) -> f64 {
    if norm_sq.is_zero() {
        return 0.0;
    }
    let log2_ratio = 0.5 * (norm_sq.log2_abs() - threshold_sq.log2_abs());
    2.0f64.powf(log2_ratio)
}

// ============================================================================
// 3. Exact BigInt + f64 Scaled Gram-Schmidt LLL Lattice Reduction
// ============================================================================

#[derive(Clone, Debug, Default)]
pub struct LllStats {
    pub swaps: u64,
    pub size_reduces: u64,
    pub gso_ops: u64,
    pub total_ops: u64,
}

fn compute_gso_scaled(
    basis: &[Vec<BigInt>],
    mu: &mut [Vec<f64>],
    b_star: &mut [Vec<f64>],
    b_star_norm: &mut [f64],
    stats: &mut LllStats,
) {
    let n = basis.len();
    let d = basis[0].len();
    let max_bl = basis
        .iter()
        .flat_map(|row| row.iter())
        .map(BigInt::bit_len)
        .max()
        .unwrap_or(0);
    let shift = (max_bl as i32) - 40;

    for i in 0..n {
        for (slot, val) in b_star[i].iter_mut().zip(basis[i].iter()) {
            *slot = val.to_f64_scaled(shift);
        }
        for j in 0..i {
            let mut dot = 0.0f64;
            for (bi, bj) in b_star[i].iter().zip(b_star[j].iter()) {
                dot += bi * bj;
            }
            stats.gso_ops += d as u64;
            let m = if b_star_norm[j] > 1e-300 {
                dot / b_star_norm[j]
            } else {
                0.0
            };
            mu[i][j] = m;
            if m != 0.0 {
                let (left, right) = b_star.split_at_mut(i);
                for (bi, bj) in right[0].iter_mut().zip(left[j].iter()) {
                    *bi -= m * bj;
                }
                stats.gso_ops += d as u64;
            }
        }
        let ns: f64 = b_star[i].iter().map(|v| v * v).sum();
        stats.gso_ops += d as u64;
        b_star_norm[i] = ns;
    }
}

pub fn lll_reduce(basis: &mut [Vec<BigInt>], delta: f64) -> LllStats {
    let mut stats = LllStats::default();
    let n = basis.len();
    if n <= 1 {
        return stats;
    }
    let d = basis[0].len();
    let mut mu = vec![vec![0.0f64; n]; n];
    let mut b_star = vec![vec![0.0f64; d]; n];
    let mut b_star_norm = vec![0.0f64; n];

    compute_gso_scaled(basis, &mut mu, &mut b_star, &mut b_star_norm, &mut stats);

    let mut k = 1usize;
    let max_swaps = 25_000u64;
    while k < n && stats.swaps < max_swaps {
        let mut pass = 0usize;
        while pass < 32 {
            let mut changed = false;
            for j in (0..k).rev() {
                let m = mu[k][j];
                if m.abs() > 0.500_001 {
                    let q = BigInt::from_f64_round(m);
                    if !q.is_zero() {
                        let row_j = basis[j].clone();
                        for (bk, rj) in basis[k].iter_mut().zip(row_j.iter()) {
                            let prod = q.mul_ref(rj);
                            *bk = bk.sub_ref(&prod);
                        }
                        stats.size_reduces += 1;
                        stats.total_ops += d as u64;
                        let q_f = m.round();
                        mu[k][j] -= q_f;
                        let (mu_lo, mu_hi) = mu.split_at_mut(k);
                        for (mk, mj) in mu_hi[0].iter_mut().zip(mu_lo[j].iter()).take(j) {
                            *mk -= q_f * mj;
                        }
                        changed = true;
                    }
                }
            }
            if !changed {
                break;
            }
            compute_gso_scaled(basis, &mut mu, &mut b_star, &mut b_star_norm, &mut stats);
            pass += 1;
        }

        let lhs = b_star_norm[k];
        let rhs = (delta - mu[k][k - 1] * mu[k][k - 1]) * b_star_norm[k - 1];
        if lhs >= rhs - 1e-12 * b_star_norm[k - 1].abs() {
            k += 1;
        } else {
            basis.swap(k, k - 1);
            stats.swaps += 1;
            stats.total_ops += d as u64;
            compute_gso_scaled(basis, &mut mu, &mut b_star, &mut b_star_norm, &mut stats);
            k = if k > 1 { k - 1 } else { 1 };
        }
    }

    // Sort basis rows by exact BigInt squared norm ascending
    let mut keyed: Vec<(BigInt, Vec<BigInt>)> = basis
        .iter()
        .cloned()
        .map(|r| (vec_norm_sq(&r), r))
        .collect();
    keyed.sort_by(|a, b| a.0.cmp(&b.0));
    for (slot, (_, row)) in basis.iter_mut().zip(keyed) {
        *slot = row;
    }

    stats.total_ops += stats.gso_ops;
    stats
}

// ============================================================================
// 4. Univariate Polynomials over Z & Rolle Derivative-Bracketed Root Finder
// ============================================================================

pub fn poly_trim(p: &mut Vec<BigInt>) {
    while p.last().is_some_and(BigInt::is_zero) {
        p.pop();
    }
}

pub fn poly_add(a: &[BigInt], b: &[BigInt]) -> Vec<BigInt> {
    let n = a.len().max(b.len());
    let mut out = vec![BigInt::zero(); n];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = a.get(i).cloned().unwrap_or_else(BigInt::zero);
        let bv = b.get(i).cloned().unwrap_or_else(BigInt::zero);
        *slot = av.add_ref(&bv);
    }
    poly_trim(&mut out);
    out
}

pub fn poly_mul(a: &[BigInt], b: &[BigInt]) -> Vec<BigInt> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![BigInt::zero(); a.len() + b.len() - 1];
    for (i, ai) in a.iter().enumerate() {
        if ai.is_zero() {
            continue;
        }
        for (j, bj) in b.iter().enumerate() {
            if bj.is_zero() {
                continue;
            }
            let prod = ai.mul_ref(bj);
            out[i + j] = out[i + j].add_ref(&prod);
        }
    }
    poly_trim(&mut out);
    out
}

pub fn poly_pow(base: &[BigInt], exp: usize) -> Vec<BigInt> {
    let mut res = vec![BigInt::one()];
    for _ in 0..exp {
        res = poly_mul(&res, base);
    }
    res
}

pub fn poly_scale_const(p: &[BigInt], c: &BigInt) -> Vec<BigInt> {
    let mut out: Vec<BigInt> = p.iter().map(|a| a.mul_ref(c)).collect();
    poly_trim(&mut out);
    out
}

pub fn poly_shift_x(p: &[BigInt], j: usize) -> Vec<BigInt> {
    if p.is_empty() {
        return Vec::new();
    }
    let mut out = vec![BigInt::zero(); j];
    out.extend_from_slice(p);
    out
}

pub fn poly_eval_i128(p: &[BigInt], x: i128) -> BigInt {
    if p.is_empty() {
        return BigInt::zero();
    }
    let xb = BigInt::from_i128(x);
    let mut acc = BigInt::zero();
    for c in p.iter().rev() {
        acc = acc.mul_ref(&xb).add_ref(c);
    }
    acc
}

pub fn poly_deriv(p: &[BigInt]) -> Vec<BigInt> {
    if p.len() <= 1 {
        return Vec::new();
    }
    let mut out = Vec::with_capacity(p.len() - 1);
    for (i, c) in p.iter().enumerate().skip(1) {
        out.push(c.mul_u64(i as u64));
    }
    poly_trim(&mut out);
    out
}

fn find_real_root_brackets(p: &[BigInt], lo: i128, hi: i128) -> Vec<i128> {
    let mut pts = vec![lo, hi];
    if p.len() <= 1 || lo >= hi {
        pts.sort_unstable();
        pts.dedup();
        return pts;
    }
    if p.len() == 2 {
        // c0 + c1*x = 0 => check sign change via binary search on [lo, hi]
        let s_lo = poly_eval_i128(p, lo).signum();
        let s_hi = poly_eval_i128(p, hi).signum();
        if s_lo != 0 && s_hi != 0 && s_lo != s_hi {
            let mut l = lo;
            let mut r = hi;
            while r - l > 1 {
                let mid = l + (r - l) / 2;
                let sm = poly_eval_i128(p, mid).signum();
                if sm == 0 {
                    pts.push(mid);
                    l = mid;
                    r = mid;
                    break;
                } else if sm == s_lo {
                    l = mid;
                } else {
                    r = mid;
                }
            }
            pts.push(l);
            pts.push(r);
        }
        pts.sort_unstable();
        pts.dedup();
        return pts;
    }
    let dp = poly_deriv(p);
    let crit = find_real_root_brackets(&dp, lo, hi);
    for w in crit.windows(2) {
        let a = w[0];
        let b = w[1];
        pts.push(a);
        pts.push(b);
        if b - a <= 1 {
            continue;
        }
        let inner_lo = a + 1;
        let inner_hi = b - 1;
        let sa = poly_eval_i128(p, inner_lo).signum();
        let sb = poly_eval_i128(p, inner_hi).signum();
        if sa == 0 {
            pts.push(inner_lo);
        }
        if sb == 0 {
            pts.push(inner_hi);
        }
        if sa != 0 && sb != 0 && sa != sb {
            let mut l = inner_lo;
            let mut r = inner_hi;
            while r - l > 1 {
                let mid = l + (r - l) / 2;
                let sm = poly_eval_i128(p, mid).signum();
                if sm == 0 {
                    pts.push(mid);
                    l = mid;
                    r = mid;
                    break;
                } else if sm == sa {
                    l = mid;
                } else {
                    r = mid;
                }
            }
            pts.push(l);
            pts.push(r);
        }
    }
    pts.sort_unstable();
    pts.dedup();
    pts
}

pub fn find_int_roots_in_range(p: &[BigInt], lo: i128, hi: i128) -> Vec<i128> {
    let mut trimmed = p.to_vec();
    poly_trim(&mut trimmed);
    if trimmed.len() <= 1 || lo > hi {
        return Vec::new();
    }
    let brackets = find_real_root_brackets(&trimmed, lo, hi);
    let mut roots = Vec::new();
    for &x in &brackets {
        if x >= lo && x <= hi && poly_eval_i128(&trimmed, x).is_zero() {
            roots.push(x);
        }
    }
    for w in brackets.windows(2) {
        let a = w[0] + 1;
        let b = w[1] - 1;
        if a > b {
            continue;
        }
        let sa = poly_eval_i128(&trimmed, a).signum();
        let sb = poly_eval_i128(&trimmed, b).signum();
        if sa == 0 {
            roots.push(a);
            continue;
        }
        if sb == 0 {
            roots.push(b);
            continue;
        }
        if sa != sb {
            let mut l = a;
            let mut r = b;
            while l <= r {
                let mid = l + (r - l) / 2;
                let sm = poly_eval_i128(&trimmed, mid).signum();
                if sm == 0 {
                    roots.push(mid);
                    break;
                } else if sm == sa {
                    l = mid + 1;
                } else {
                    r = mid - 1;
                }
            }
        }
    }
    roots.sort_unstable();
    roots.dedup();
    roots
}

// ============================================================================
// 5. Panel 1 & Panel 2: Live Coppersmith / Howgrave-Graham Solvers
// ============================================================================

#[derive(Clone, Debug)]
pub struct RsaE3Row {
    pub index: usize,
    pub bits: u32,
    pub modulus_m: u64,
    pub x_bound: u64,
    pub x_true: u64,
    pub x_recovered: Option<u64>,
    pub hg_norm_satisfied: bool,
    pub hg_norm_ratio: f64,
    pub lll_ops: u64,
    pub lll_swaps: u64,
    pub brute_force_evals: u64,
    pub wall_ms: f64,
    pub verified: bool,
}

#[allow(clippy::too_many_arguments)]
pub fn solve_rsa_e3_instance(
    index: usize,
    bits: u32,
    modulus_m: u64,
    m0: u64,
    c: u64,
    x_bound: u64,
    x_true: u64,
    hg_m: usize,
    hg_t: usize,
    lll_delta: f64,
) -> RsaE3Row {
    let t0 = Instant::now();
    // f(x) = (m0 + x)^3 - c mod M = x^3 + 3*m0*x^2 + 3*m0^2*x + (m0^3 - c) mod M
    let m128 = u128::from(modulus_m);
    let m0_128 = u128::from(m0 % modulus_m);
    let m0_sq = (m0_128 * m0_128) % m128;
    let m0_cu = (m0_sq * m0_128) % m128;
    let c0 = ((m0_cu + m128 - u128::from(c % modulus_m)) % m128) as u64;
    let c1 = ((3 * m0_sq) % m128) as u64;
    let c2 = ((3 * m0_128) % m128) as u64;
    let f_poly = vec![
        BigInt::from_u64(c0),
        BigInt::from_u64(c1),
        BigInt::from_u64(c2),
        BigInt::one(),
    ];

    let d = 3usize;
    let w = d * hg_m + hg_t;
    let m_big = BigInt::from_u64(modulus_m);
    let mut x_pows = Vec::with_capacity(w);
    let mut cur_x = BigInt::one();
    for _ in 0..w {
        x_pows.push(cur_x.clone());
        cur_x = cur_x.mul_u64(x_bound);
    }

    let mut basis: Vec<Vec<BigInt>> = Vec::with_capacity(w);
    for i in 0..hg_m {
        let m_pow = m_big.pow_u32((hg_m - i) as u32);
        let f_i = poly_pow(&f_poly, i);
        let scaled_base = poly_scale_const(&f_i, &m_pow);
        for j in 0..d {
            let p = poly_shift_x(&scaled_base, j);
            let mut row = vec![BigInt::zero(); w];
            for (k, coeff) in p.iter().enumerate() {
                row[k] = coeff.mul_ref(&x_pows[k]);
            }
            basis.push(row);
        }
    }
    let f_m = poly_pow(&f_poly, hg_m);
    for j in 0..hg_t {
        let p = poly_shift_x(&f_m, j);
        let mut row = vec![BigInt::zero(); w];
        for (k, coeff) in p.iter().enumerate() {
            row[k] = coeff.mul_ref(&x_pows[k]);
        }
        basis.push(row);
    }

    let stats = lll_reduce(&mut basis, lll_delta);

    // Exact BigInt Howgrave-Graham norm check: w * ||h(xX)||_2^2 < M^{2m}
    let norm_sq = vec_norm_sq(&basis[0]);
    let lhs = norm_sq.mul_u64(w as u64);
    let rhs = m_big.pow_u32((2 * hg_m) as u32);
    let hg_norm_satisfied = lhs < rhs;
    let hg_norm_ratio = vec_norm_ratio(&lhs, &rhs);

    let mut x_recovered = None;
    for row in basis.iter().take(3) {
        let mut h_poly: Vec<BigInt> = row
            .iter()
            .enumerate()
            .map(|(k, v)| v.div_exact_pow_u64(x_bound, k))
            .collect();
        poly_trim(&mut h_poly);
        let roots = find_int_roots_in_range(&h_poly, 0, i128::from(x_bound));
        for r in roots {
            if r >= 0 {
                let cand = r as u64;
                let msg = (m0 + cand) % modulus_m;
                let enc = mod_mul_u64(mod_mul_u64(msg, msg, modulus_m), msg, modulus_m);
                if enc == c % modulus_m {
                    x_recovered = Some(cand);
                    break;
                }
            }
        }
        if x_recovered.is_some() {
            break;
        }
    }

    let wall_ms = t0.elapsed().as_secs_f64() * 1e3;
    let verified = hg_norm_satisfied && x_recovered == Some(x_true);

    RsaE3Row {
        index,
        bits,
        modulus_m,
        x_bound,
        x_true,
        x_recovered,
        hg_norm_satisfied,
        hg_norm_ratio,
        lll_ops: stats.total_ops,
        lll_swaps: stats.swaps,
        brute_force_evals: x_true,
        wall_ms,
        verified,
    }
}

#[derive(Clone, Debug)]
pub struct RsaPartialFactorRow {
    pub index: usize,
    pub bits: u32,
    pub modulus_m: u64,
    pub p_true: u64,
    pub q_true: u64,
    pub x_bound: u64,
    pub x_true: i64,
    pub p_recovered: Option<u64>,
    pub hg_norm_satisfied: bool,
    pub hg_norm_ratio: f64,
    pub lll_ops: u64,
    pub wall_ms: f64,
    pub verified: bool,
}

#[allow(clippy::too_many_arguments)]
pub fn solve_rsa_partial_factor_instance(
    index: usize,
    bits: u32,
    modulus_m: u64,
    p_true: u64,
    q_true: u64,
    p0: u64,
    x_bound: u64,
    x_true: i64,
    hg_m: usize,
    hg_t: usize,
    lll_delta: f64,
) -> RsaPartialFactorRow {
    let t0 = Instant::now();
    // f(x) = x + p0 == 0 mod p
    let f_poly = vec![BigInt::from_u64(p0), BigInt::one()];
    let w = hg_m + hg_t;
    let m_big = BigInt::from_u64(modulus_m);
    let mut x_pows = Vec::with_capacity(w);
    let mut cur_x = BigInt::one();
    for _ in 0..w {
        x_pows.push(cur_x.clone());
        cur_x = cur_x.mul_u64(x_bound);
    }

    let mut basis: Vec<Vec<BigInt>> = Vec::with_capacity(w);
    for i in 0..hg_m {
        let m_pow = m_big.pow_u32((hg_m - i) as u32);
        let f_i = poly_pow(&f_poly, i);
        let scaled = poly_scale_const(&f_i, &m_pow);
        let mut row = vec![BigInt::zero(); w];
        for (k, coeff) in scaled.iter().enumerate() {
            row[k] = coeff.mul_ref(&x_pows[k]);
        }
        basis.push(row);
    }
    let f_m = poly_pow(&f_poly, hg_m);
    for j in 0..hg_t {
        let shifted = poly_shift_x(&f_m, j);
        let mut row = vec![BigInt::zero(); w];
        for (k, coeff) in shifted.iter().enumerate() {
            row[k] = coeff.mul_ref(&x_pows[k]);
        }
        basis.push(row);
    }

    let stats = lll_reduce(&mut basis, lll_delta);

    let norm_sq = vec_norm_sq(&basis[0]);
    let lhs = norm_sq.mul_u64(w as u64);
    let p_big = BigInt::from_u64(p_true);
    let rhs = p_big.pow_u32((2 * hg_m) as u32);
    let hg_norm_satisfied = lhs < rhs;
    let hg_norm_ratio = vec_norm_ratio(&lhs, &rhs);

    let mut p_recovered = None;
    for row in basis.iter().take(3) {
        let mut h_poly: Vec<BigInt> = row
            .iter()
            .enumerate()
            .map(|(k, v)| v.div_exact_pow_u64(x_bound, k))
            .collect();
        poly_trim(&mut h_poly);
        let roots = find_int_roots_in_range(&h_poly, -i128::from(x_bound), i128::from(x_bound));
        for r in roots {
            let cand = i128::from(p0) + r;
            if cand > 1 && cand < i128::from(modulus_m) {
                let g = gcd_u64(cand as u64, modulus_m);
                if g > 1 && g < modulus_m && modulus_m.is_multiple_of(g) {
                    p_recovered = Some(g);
                    break;
                }
            }
        }
        if p_recovered.is_some() {
            break;
        }
    }

    let wall_ms = t0.elapsed().as_secs_f64() * 1e3;
    let verified = hg_norm_satisfied
        && p_recovered.is_some_and(|pr| pr == p_true && modulus_m / pr == q_true);

    RsaPartialFactorRow {
        index,
        bits,
        modulus_m,
        p_true,
        q_true,
        x_bound,
        x_true,
        p_recovered,
        hg_norm_satisfied,
        hg_norm_ratio,
        lll_ops: stats.total_ops,
        wall_ms,
        verified,
    }
}

#[derive(Clone, Debug)]
pub struct BivariateLinearRow {
    pub index: usize,
    pub bits: u32,
    pub p: u64,
    pub bound_xy: u64,
    pub x_true: i64,
    pub y_true: i64,
    pub recovered: Option<(i64, i64)>,
    pub hg_both_satisfied: bool,
    pub hg_max_ratio: f64,
    pub lll_ops: u64,
    pub wall_ms: f64,
    pub verified: bool,
}

#[allow(clippy::too_many_arguments)]
pub fn solve_bivariate_linear_instance(
    index: usize,
    bits: u32,
    p: u64,
    a: u64,
    b: u64,
    c: u64,
    bound_xy: u64,
    x_true: i64,
    y_true: i64,
) -> BivariateLinearRow {
    let t0 = Instant::now();
    // Normalize a*x + b*y + c == 0 mod p -> x + u*y + v == 0 mod p
    let inv_a = mod_inv_u64(a, p).expect("a invertible mod p");
    let u = mod_mul_u64(b, inv_a, p);
    let v = mod_mul_u64(c, inv_a, p);
    // Monomials (1, x, y), scaled by (1, X, X)
    let p_big = BigInt::from_u64(p);
    let x_big = BigInt::from_u64(bound_xy);
    let mut basis = vec![
        vec![p_big.clone(), BigInt::zero(), BigInt::zero()],
        vec![BigInt::zero(), BigInt::zero(), p_big.mul_ref(&x_big)],
        vec![
            BigInt::from_u64(v),
            x_big.clone(),
            BigInt::from_u64(u).mul_ref(&x_big),
        ],
    ];
    let stats = lll_reduce(&mut basis, 0.99);

    let rhs = p_big.pow_u32(2);
    let lhs0 = vec_norm_sq(&basis[0]).mul_u64(3);
    let lhs1 = vec_norm_sq(&basis[1]).mul_u64(3);
    let hg_both_satisfied = lhs0 < rhs && lhs1 < rhs;
    let hg_max_ratio = vec_norm_ratio(&lhs0, &rhs).max(vec_norm_ratio(&lhs1, &rhs));

    // Unscale h0(x,y) = c0 + c1*x + c2*y and h1(x,y) = d0 + d1*x + d2*y
    let c0 = basis[0][0].to_i128().unwrap();
    let c1 = basis[0][1].div_exact_pow_u64(bound_xy, 1).to_i128().unwrap();
    let c2 = basis[0][2].div_exact_pow_u64(bound_xy, 1).to_i128().unwrap();
    let d0 = basis[1][0].to_i128().unwrap();
    let d1 = basis[1][1].div_exact_pow_u64(bound_xy, 1).to_i128().unwrap();
    let d2 = basis[1][2].div_exact_pow_u64(bound_xy, 1).to_i128().unwrap();

    let det = c1 * d2 - c2 * d1;
    let mut recovered = None;
    if det != 0 {
        let num_x = -c0 * d2 + c2 * d0;
        let num_y = -c1 * d0 + c0 * d1;
        if num_x % det == 0 && num_y % det == 0 {
            let xr = (num_x / det) as i64;
            let yr = (num_y / det) as i64;
            recovered = Some((xr, yr));
        }
    }

    let wall_ms = t0.elapsed().as_secs_f64() * 1e3;
    let verified = hg_both_satisfied && recovered == Some((x_true, y_true));

    BivariateLinearRow {
        index,
        bits,
        p,
        bound_xy,
        x_true,
        y_true,
        recovered,
        hg_both_satisfied,
        hg_max_ratio,
        lll_ops: stats.total_ops,
        wall_ms,
        verified,
    }
}

// ============================================================================
// 6. Prime-Field Elliptic Curves E(F_p), Semaev S_3 & Lagrange Interpolation
// ============================================================================

#[derive(Clone, Copy, Debug, Default)]
pub struct FieldCounter {
    pub fmul: u64,
    pub finv: u64,
}

impl FieldCounter {
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum EcPoint {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Debug)]
pub struct EcCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub g: EcPoint,
}

impl EcCurve {
    pub fn fadd(&self, x: u64, y: u64) -> u64 {
        let s = x + y;
        if s >= self.p {
            s - self.p
        } else {
            s
        }
    }

    pub fn fsub(&self, x: u64, y: u64) -> u64 {
        if x >= y {
            x - y
        } else {
            self.p - (y - x)
        }
    }

    pub fn fmul(&self, x: u64, y: u64, cnt: &mut FieldCounter) -> u64 {
        cnt.fmul += 1;
        mod_mul_u64(x, y, self.p)
    }

    pub fn finv(&self, x: u64, cnt: &mut FieldCounter) -> u64 {
        cnt.finv += 1;
        mod_inv_u64(x, self.p).expect("nonzero field element invertible")
    }

    pub fn is_on_curve(&self, pt: EcPoint) -> bool {
        match pt {
            EcPoint::Inf => true,
            EcPoint::Affine(x, y) => {
                let lhs = mod_mul_u64(y, y, self.p);
                let x2 = mod_mul_u64(x, x, self.p);
                let x3 = mod_mul_u64(x2, x, self.p);
                let ax = mod_mul_u64(self.a, x, self.p);
                let rhs = (u128::from(x3) + u128::from(ax) + u128::from(self.b)) % u128::from(self.p);
                lhs == rhs as u64
            }
        }
    }

    pub fn neg(&self, pt: EcPoint) -> EcPoint {
        match pt {
            EcPoint::Inf => EcPoint::Inf,
            EcPoint::Affine(x, y) => {
                if y == 0 {
                    EcPoint::Affine(x, 0)
                } else {
                    EcPoint::Affine(x, self.p - y)
                }
            }
        }
    }

    pub fn add(&self, p1: EcPoint, p2: EcPoint, cnt: &mut FieldCounter) -> EcPoint {
        match (p1, p2) {
            (EcPoint::Inf, q) | (q, EcPoint::Inf) => q,
            (EcPoint::Affine(x1, y1), EcPoint::Affine(x2, y2)) => {
                if x1 == x2 {
                    if y1 != y2 || y1 == 0 {
                        return EcPoint::Inf;
                    }
                    let x1_sq = self.fmul(x1, x1, cnt);
                    let num = self.fadd(self.fadd(self.fadd(x1_sq, x1_sq), x1_sq), self.a);
                    let den = self.fadd(y1, y1);
                    let inv = self.finv(den, cnt);
                    let lam = self.fmul(num, inv, cnt);
                    let lam_sq = self.fmul(lam, lam, cnt);
                    let x3 = self.fsub(self.fsub(lam_sq, x1), x2);
                    let y3 = self.fsub(self.fmul(lam, self.fsub(x1, x3), cnt), y1);
                    EcPoint::Affine(x3, y3)
                } else {
                    let num = self.fsub(y2, y1);
                    let den = self.fsub(x2, x1);
                    let inv = self.finv(den, cnt);
                    let lam = self.fmul(num, inv, cnt);
                    let lam_sq = self.fmul(lam, lam, cnt);
                    let x3 = self.fsub(self.fsub(lam_sq, x1), x2);
                    let y3 = self.fsub(self.fmul(lam, self.fsub(x1, x3), cnt), y1);
                    EcPoint::Affine(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, k: u64, base: EcPoint, cnt: &mut FieldCounter) -> EcPoint {
        let mut res = EcPoint::Inf;
        let mut acc = base;
        let mut e = k;
        while e > 0 {
            if e & 1 == 1 {
                res = self.add(res, acc, cnt);
            }
            e >>= 1;
            if e > 0 {
                acc = self.add(acc, acc, cnt);
            }
        }
        res
    }

    /// Exact Semaev S_3(x1, x2, x3) mod p.
    pub fn semaev_s3(&self, x1: u64, x2: u64, x3: u64) -> u64 {
        let p = self.p;
        let sub = |u: u64, v: u64| if u >= v { u - v } else { p - (v - u) };
        let add = |u: u64, v: u64| {
            let s = u + v;
            if s >= p {
                s - p
            } else {
                s
            }
        };
        let mul = |u: u64, v: u64| mod_mul_u64(u, v, p);

        let d12 = sub(x1, x2);
        let d12_sq = mul(d12, d12);
        let x3_sq = mul(x3, x3);
        let t1 = mul(d12_sq, x3_sq);

        let s12 = add(x1, x2);
        let p12 = mul(x1, x2);
        let inner = add(mul(s12, add(p12, self.a)), mul(2, self.b));
        let t2 = mul(mul(2, inner), x3);

        let pm = sub(p12, self.a);
        let t3 = sub(mul(pm, pm), mul(mul(4, self.b), s12));

        add(sub(t1, t2), t3)
    }

    /// Monic coefficients of S_3(x1, x2; xQ) mod p indexed by (deg_x1, deg_x2) in 0..=2 x 0..=2.
    pub fn semaev_s3_coeffs(&self, xq: u64) -> [[u64; 3]; 3] {
        let p = self.p;
        let add = |u: u64, v: u64| {
            let s = u + v;
            if s >= p {
                s - p
            } else {
                s
            }
        };
        let sub = |u: u64, v: u64| if u >= v { u - v } else { p - (v - u) };
        let mul = |u: u64, v: u64| mod_mul_u64(u, v, p);

        let xq2 = mul(xq, xq);
        let neg2xq = sub(0, mul(2, xq));
        let c11 = sub(0, mul(2, add(xq2, self.a)));
        let lin = sub(0, add(mul(mul(2, self.a), xq), mul(4, self.b)));
        let c00 = sub(mul(self.a, self.a), mul(mul(4, self.b), xq));

        [
            [c00, lin, xq2],
            [lin, c11, neg2xq],
            [xq2, neg2xq, 1],
        ]
    }
}

pub fn count_curve_points(p: u64, a: u64, b: u64) -> u64 {
    let mut total = 1u64; // infinity
    for x in 0..p {
        let x2 = mod_mul_u64(x, x, p);
        let x3 = mod_mul_u64(x2, x, p);
        let ax = mod_mul_u64(a, x, p);
        let rhs = (u128::from(x3) + u128::from(ax) + u128::from(b)) % u128::from(p);
        let leg = legendre_symbol(rhs as u64, p);
        total = (total as i64 + 1 + i64::from(leg)) as u64;
    }
    total
}

pub fn find_generator(p: u64, a: u64, b: u64, n: u64, rng: &mut SplitMix64) -> EcPoint {
    let curve = EcCurve {
        p,
        a,
        b,
        n,
        g: EcPoint::Inf,
    };
    let mut cnt = FieldCounter::default();
    loop {
        let x = rng.next_range(1, p - 1);
        let x2 = mod_mul_u64(x, x, p);
        let x3 = mod_mul_u64(x2, x, p);
        let ax = mod_mul_u64(a, x, p);
        let rhs = ((u128::from(x3) + u128::from(ax) + u128::from(b)) % u128::from(p)) as u64;
        if let Some(y) = mod_sqrt(rhs, p) {
            if y != 0 {
                let pt = EcPoint::Affine(x, y);
                if curve.scalar_mul(n, pt, &mut cnt) == EcPoint::Inf {
                    return pt;
                }
            }
        }
    }
}

pub fn sample_prime_order_curve(
    rng: &mut SplitMix64,
    p: u64,
    require_n_lt_p: bool,
) -> Option<EcCurve> {
    for _ in 0..400 {
        let a = rng.next_range(1, p - 1);
        let b = rng.next_range(1, p - 1);
        let a3 = mod_mul_u64(mod_mul_u64(a, a, p), a, p);
        let b2 = mod_mul_u64(b, b, p);
        let disc = (4 * u128::from(a3) + 27 * u128::from(b2)) % u128::from(p);
        if disc == 0 {
            continue;
        }
        let n = count_curve_points(p, a, b);
        if n == p || !is_prime_u64(n) {
            continue;
        }
        if require_n_lt_p && n >= p {
            continue;
        }
        let g = find_generator(p, a, b, n, rng);
        return Some(EcCurve { p, a, b, n, g });
    }
    None
}

pub fn sample_prime_order_curve_bits(rng: &mut SplitMix64, bits: u32) -> EcCurve {
    loop {
        let p = sample_prime_bits(rng, bits);
        if let Some(c) = sample_prime_order_curve(rng, p, false) {
            return c;
        }
    }
}

// ============================================================================
// 7. Panel 3A.1: Exact Univariate P_DLP Lagrange Interpolation Degree Wall
// ============================================================================

#[derive(Clone, Debug)]
pub struct SmallCurveDlpWallRow {
    pub index: usize,
    pub p: u64,
    pub n: u64,
    pub k_secret: u64,
    pub interp_degree: usize,
    pub deg_ratio_n_minus_1: f64,
    pub coppersmith_bound_n: f64,
    pub coppersmith_bound_p: f64,
    pub nontrivial_root_recoverable: bool,
    pub parity_verified: bool,
}

/// Exact Lagrange interpolation over F_p for points (xs[i], ys[i]) -> coefficients mod p.
pub fn lagrange_interpolate_fp(xs: &[u64], ys: &[u64], p: u64) -> Vec<u64> {
    let m = xs.len();
    assert_eq!(m, ys.len());
    let add = |u: u64, v: u64| {
        let s = u + v;
        if s >= p {
            s - p
        } else {
            s
        }
    };
    let sub = |u: u64, v: u64| if u >= v { u - v } else { p - (v - u) };

    // Build full product M(X) = prod (X - xs[i])
    let mut full = vec![1u64];
    for &xi in xs {
        let mut next = vec![0u64; full.len() + 1];
        let neg_x = sub(0, xi % p);
        for (j, &c) in full.iter().enumerate() {
            next[j] = add(next[j], mod_mul_u64(c, neg_x, p));
            next[j + 1] = add(next[j + 1], c);
        }
        full = next;
    }

    let mut acc = vec![0u64; m];
    for i in 0..m {
        if ys[i] == 0 {
            continue;
        }
        let xi = xs[i] % p;
        // Synthetic division of full(X) by (X - xi)
        let mut q = vec![0u64; m];
        q[m - 1] = full[m];
        for j in (0..(m - 1)).rev() {
            q[j] = add(full[j + 1], mod_mul_u64(q[j + 1], xi, p));
        }
        // Evaluate denominator = prod_{j != i} (xi - xj) = q(xi)
        let mut denom = 0u64;
        for &c in q.iter().rev() {
            denom = add(mod_mul_u64(denom, xi, p), c);
        }
        let scale = mod_mul_u64(ys[i] % p, mod_inv_u64(denom, p).expect("distinct xs"), p);
        for j in 0..m {
            acc[j] = add(acc[j], mod_mul_u64(q[j], scale, p));
        }
    }
    while acc.len() > 1 && acc.last() == Some(&0) {
        acc.pop();
    }
    acc
}

pub fn eval_poly_fp(poly: &[u64], x: u64, p: u64) -> u64 {
    let mut acc = 0u64;
    for &c in poly.iter().rev() {
        acc = (mod_mul_u64(acc, x, p) + c) % p;
    }
    acc
}

pub fn run_small_curve_dlp_wall(
    index: usize,
    curve: &EcCurve,
    k_secret: u64,
) -> SmallCurveDlpWallRow {
    let mut cnt = FieldCounter::default();
    let q_pt = curve.scalar_mul(k_secret, curve.g, &mut cnt);
    let xq = match q_pt {
        EcPoint::Affine(x, _) => x,
        EcPoint::Inf => unreachable!(),
    };
    let m = (curve.n - 1) as usize;
    let mut xs = Vec::with_capacity(m);
    let mut ys = Vec::with_capacity(m);
    let mut cur = curve.g;
    for k in 1..curve.n {
        if let EcPoint::Affine(xk, _) = cur {
            xs.push(k);
            ys.push(curve.fsub(xk, xq));
        }
        cur = curve.add(cur, curve.g, &mut cnt);
    }
    let poly = lagrange_interpolate_fp(&xs, &ys, curve.p);
    let mut parity_verified = true;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        if eval_poly_fp(&poly, x, curve.p) != y {
            parity_verified = false;
            break;
        }
    }
    if eval_poly_fp(&poly, k_secret, curve.p) != 0 {
        parity_verified = false;
    }
    let deg = poly.len().saturating_sub(1);
    let coppersmith_bound_n = (curve.n as f64).powf(1.0 / (deg.max(1) as f64));
    let coppersmith_bound_p = (curve.p as f64).powf(1.0 / (deg.max(1) as f64));

    SmallCurveDlpWallRow {
        index,
        p: curve.p,
        n: curve.n,
        k_secret,
        interp_degree: deg,
        deg_ratio_n_minus_1: (deg as f64) / ((curve.n - 1) as f64),
        coppersmith_bound_n,
        coppersmith_bound_p,
        nontrivial_root_recoverable: coppersmith_bound_n >= 2.0,
        parity_verified,
    }
}

// ============================================================================
// 8. Panel 3A.2 & 3B: Live S_3 Bivariate Howgrave-Graham Lattice & Cold Audit
// ============================================================================

fn is_nontrivial_mod_p(row: &[BigInt], exps: &[usize], bound_b: u64, p: u64) -> bool {
    for (val, &e) in row.iter().zip(exps.iter()) {
        if val.is_zero() {
            continue;
        }
        let unscaled = val.div_exact_pow_u64(bound_b, e);
        let (_, rem) = unscaled.div_rem_u64(p);
        if rem != 0 {
            return true;
        }
    }
    false
}

/// Build live m=1 (9x9) bivariate Howgrave-Graham shift lattice for S_3(x1, x2; xQ) mod p
/// at bound X = Y = bound_b, LLL-reduce, and return (hg_satisfied, nontrivial_norm_ratio, lll_ops).
pub fn eval_s3_hg_lattice_m1(curve: &EcCurve, xq: u64, bound_b: u64) -> (bool, f64, u64) {
    let coeffs = curve.semaev_s3_coeffs(xq);
    let b_big = BigInt::from_u64(bound_b);
    let b_pows = [
        BigInt::one(),
        b_big.clone(),
        b_big.pow_u32(2),
        b_big.pow_u32(3),
        b_big.pow_u32(4),
    ];
    let p_big = BigInt::from_u64(curve.p);
    let mut exps = [0usize; 9];
    for a in 0..3usize {
        for b in 0..3usize {
            exps[3 * a + b] = a + b;
        }
    }

    let mut basis = Vec::with_capacity(9);
    for a in 0..3usize {
        for b in 0..3usize {
            let idx = 3 * a + b;
            let mut row = vec![BigInt::zero(); 9];
            if a == 2 && b == 2 {
                for (aa, crow) in coeffs.iter().enumerate() {
                    for (bb, &cv) in crow.iter().enumerate() {
                        row[3 * aa + bb] = BigInt::from_u64(cv).mul_ref(&b_pows[aa + bb]);
                    }
                }
            } else {
                row[idx] = p_big.mul_ref(&b_pows[a + b]);
            }
            basis.push(row);
        }
    }
    let stats = lll_reduce(&mut basis, 0.99);
    let nt_row = basis
        .iter()
        .find(|r| is_nontrivial_mod_p(r, &exps, bound_b, curve.p))
        .unwrap_or(&basis[0]);
    let lhs = vec_norm_sq(nt_row).mul_u64(9);
    let rhs = p_big.pow_u32(2);
    (lhs < rhs, vec_norm_ratio(&lhs, &rhs), stats.total_ops)
}

/// Build live m=1, t=1 (16x16) Coron/Howgrave-Graham shift lattice for S_3(x1, x2; xQ) mod p.
pub fn eval_s3_hg_lattice_16(curve: &EcCurve, xq: u64, bound_b: u64) -> (bool, f64, u64) {
    let coeffs = curve.semaev_s3_coeffs(xq);
    let b_big = BigInt::from_u64(bound_b);
    let mut b_pows = Vec::with_capacity(7);
    let mut cur = BigInt::one();
    for _ in 0..7 {
        b_pows.push(cur.clone());
        cur = cur.mul_ref(&b_big);
    }
    let p_big = BigInt::from_u64(curve.p);
    let mut exps = [0usize; 16];
    for a in 0..4usize {
        for b in 0..4usize {
            exps[4 * a + b] = a + b;
        }
    }

    let mut basis = Vec::with_capacity(16);
    for a in 0..4usize {
        for b in 0..4usize {
            let mut row = vec![BigInt::zero(); 16];
            if a >= 2 && b >= 2 {
                let sa = a - 2;
                let sb = b - 2;
                for (aa, crow) in coeffs.iter().enumerate() {
                    for (bb, &cv) in crow.iter().enumerate() {
                        let ta = aa + sa;
                        let tb = bb + sb;
                        row[4 * ta + tb] = BigInt::from_u64(cv).mul_ref(&b_pows[ta + tb]);
                    }
                }
            } else {
                row[4 * a + b] = p_big.mul_ref(&b_pows[a + b]);
            }
            basis.push(row);
        }
    }
    let stats = lll_reduce(&mut basis, 0.99);
    let nt_row = basis
        .iter()
        .find(|r| is_nontrivial_mod_p(r, &exps, bound_b, curve.p))
        .unwrap_or(&basis[0]);
    let lhs = vec_norm_sq(nt_row).mul_u64(16);
    let rhs = p_big.pow_u32(2);
    (lhs < rhs, vec_norm_ratio(&lhs, &rhs), stats.total_ops)
}

#[derive(Clone, Debug)]
pub struct ColdCurveWallRow {
    pub index: usize,
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub b3: u64,
    pub b4: u64,
    pub s3_m1_b3_satisfied: bool,
    pub s3_m1_b3_ratio: f64,
    pub s3_m16_b3_satisfied: bool,
    pub s3_m16_b3_ratio: f64,
    pub s3_m1_b4_satisfied: bool,
    pub s3_m1_b4_ratio: f64,
    pub fb_size_b4: usize,
    pub exact_split_prob_b4: f64,
    pub theo_split_prob_b4: f64,
    pub obs_splits_b4: usize,
    pub exp_splits_b4: f64,
    pub optimistic_rel_work_b4: f64,
    pub fb_size_b3: usize,
    pub exact_split_prob_b3: f64,
    pub obs_splits_b3: usize,
    pub exp_splits_b3: f64,
    pub small_x_hits: usize,
    pub small_x_exp: f64,
    pub small_x_z: f64,
    pub lll_leak_auc: f64,
    pub lll_leak_mi_bc: f64,
    pub lll_leak_z: f64,
    pub rho_mean_ops30: f64,
    pub rho_mean_steps: f64,
    pub rho_peak_bytes: usize,
    pub rho_verified_count: usize,
    pub s3_ops_ratio_vs_rho: f64,
}

fn factor_base_points(curve: &EcCurve, bound_b: u64) -> Vec<EcPoint> {
    let mut pts = Vec::new();
    for x in 1..=bound_b.min(curve.p - 1) {
        let x2 = mod_mul_u64(x, x, curve.p);
        let x3 = mod_mul_u64(x2, x, curve.p);
        let ax = mod_mul_u64(curve.a, x, curve.p);
        let rhs = ((u128::from(x3) + u128::from(ax) + u128::from(curve.b)) % u128::from(curve.p)) as u64;
        if let Some(y) = mod_sqrt(rhs, curve.p) {
            if y != 0 {
                let yc = y.min(curve.p - y);
                pts.push(EcPoint::Affine(x, yc));
            }
        }
    }
    pts
}

fn exact_s3_covered_abscissas(curve: &EcCurve, fb: &[EcPoint]) -> HashSet<u64> {
    let mut covered = HashSet::new();
    let mut cnt = FieldCounter::default();
    for i in 0..fb.len() {
        for j in (i + 1)..fb.len() {
            if let EcPoint::Affine(x, _) = curve.add(fb[i], fb[j], &mut cnt) {
                covered.insert(x);
            }
            if let EcPoint::Affine(x, _) = curve.add(fb[i], curve.neg(fb[j]), &mut cnt) {
                covered.insert(x);
            }
        }
    }
    covered
}

/// Exact Mann-Whitney ROC AUC for continuous scores vs binary labels.
pub fn roc_auc(scores: &[f64], labels: &[bool]) -> f64 {
    let mut pairs: Vec<(f64, bool)> = scores
        .iter()
        .copied()
        .zip(labels.iter().copied())
        .collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let n_pos = labels.iter().filter(|&&b| b).count();
    let n_neg = labels.len() - n_pos;
    if n_pos == 0 || n_neg == 0 {
        return 0.5;
    }
    let mut rank_sum_pos = 0.0f64;
    let mut i = 0usize;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && (pairs[j].0 - pairs[i].0).abs() <= 1e-15 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + (j as f64));
        for item in &pairs[i..j] {
            if item.1 {
                rank_sum_pos += avg_rank;
            }
        }
        i = j;
    }
    let u = rank_sum_pos - (n_pos * (n_pos + 1)) as f64 / 2.0;
    u / ((n_pos * n_neg) as f64)
}

/// Miller-Madow bias-corrected 4x4 quantile mutual information in bits.
pub fn mi_bc_4x4(xs: &[f64], ys: &[f64]) -> f64 {
    let n = xs.len();
    if n < 16 {
        return 0.0;
    }
    let bin_of = |vals: &[f64]| -> Vec<usize> {
        let mut idx: Vec<usize> = (0..vals.len()).collect();
        idx.sort_by(|&a, &b| vals[a].total_cmp(&vals[b]));
        let mut bins = vec![0usize; vals.len()];
        for (rank, &pos) in idx.iter().enumerate() {
            bins[pos] = ((rank * 4) / vals.len()).min(3);
        }
        bins
    };
    let bx = bin_of(xs);
    let by = bin_of(ys);
    let mut joint = [[0usize; 4]; 4];
    let mut mx = [0usize; 4];
    let mut my = [0usize; 4];
    for i in 0..n {
        joint[bx[i]][by[i]] += 1;
        mx[bx[i]] += 1;
        my[by[i]] += 1;
    }
    let nf = n as f64;
    let mut mi = 0.0f64;
    let mut nz_joint = 0usize;
    let mut nz_x = 0usize;
    let mut nz_y = 0usize;
    for c in mx {
        if c > 0 {
            nz_x += 1;
        }
    }
    for c in my {
        if c > 0 {
            nz_y += 1;
        }
    }
    for i in 0..4 {
        for j in 0..4 {
            let c = joint[i][j];
            if c > 0 {
                nz_joint += 1;
                let pxy = (c as f64) / nf;
                let px = (mx[i] as f64) / nf;
                let py = (my[j] as f64) / nf;
                mi += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    // Miller-Madow bias correction in bits
    let df = (nz_joint as isize) - (nz_x as isize) - (nz_y as isize) + 1;
    let bias = if df > 0 {
        (df as f64) / (2.0 * nf * std::f64::consts::LN_2)
    } else {
        0.0
    };
    (mi - bias).max(0.0)
}

/// Pearson correlation Z-score (r * sqrt(n - 2) / sqrt(1 - r^2)).
pub fn pearson_z(xs: &[f64], ys: &[f64]) -> f64 {
    let n = xs.len() as f64;
    if xs.len() < 4 {
        return 0.0;
    }
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut dx2 = 0.0;
    let mut dy2 = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        num += dx * dy;
        dx2 += dx * dx;
        dy2 += dy * dy;
    }
    if dx2 <= 1e-30 || dy2 <= 1e-30 {
        return 0.0;
    }
    let r = (num / (dx2 * dy2).sqrt()).clamp(-0.999_999, 0.999_999);
    r * ((n - 2.0) / (1.0 - r * r)).sqrt()
}

// ============================================================================
// 9. Panel 4: W = 16 Negation-Aware Teske Pollard Rho (O(1) RAM)
// ============================================================================

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub k_recovered: u64,
    pub verified: bool,
    pub steps: u64,
    pub ops30: u64,
    pub peak_bytes: usize,
}

pub fn solve_pollard_rho_w16(
    curve: &EcCurve,
    q: EcPoint,
    seed: u64,
) -> RhoResult {
    const W: usize = 16;
    let mut rng = SplitMix64::new(seed);
    let mut cnt = FieldCounter::default();
    let mut total_steps = 0u64;

    // Precompute W=16 adding-walk offsets R_j = [a_j]G + [b_j]Q using O(W) incremental adds
    // (avoids 32 full scalar_muls dominating 12..14b walk cost).
    let mut g_mults = [EcPoint::Inf; 5];
    let mut q_mults = [EcPoint::Inf; 5];
    g_mults[1] = curve.g;
    q_mults[1] = q;
    for m in 2..=4 {
        g_mults[m] = curve.add(g_mults[m - 1], curve.g, &mut cnt);
        q_mults[m] = curve.add(q_mults[m - 1], q, &mut cnt);
    }
    let mut add_pts = [EcPoint::Inf; W];
    let mut add_a = [0u64; W];
    let mut add_b = [0u64; W];
    for j in 0..W {
        let ga = (j % 4) + 1;
        let qb = (j / 4) + 1;
        add_a[j] = ga as u64;
        add_b[j] = qb as u64;
        add_pts[j] = curve.add(g_mults[ga], q_mults[qb], &mut cnt);
    }

    let step = |pt: EcPoint, a: u64, b: u64, cnt: &mut FieldCounter| -> (EcPoint, u64, u64) {
        let idx = match pt {
            EcPoint::Inf => 0,
            EcPoint::Affine(x, _) => (x as usize) & (W - 1),
        };
        let np = curve.add(pt, add_pts[idx], cnt);
        let na = (a + add_a[idx]) % curve.n;
        let nb = (b + add_b[idx]) % curve.n;
        (np, na, nb)
    };

    let peak_bytes = std::mem::size_of_val(&add_pts)
        + std::mem::size_of_val(&add_a)
        + std::mem::size_of_val(&add_b)
        + 128;

    let mut attempt = 0u64;
    loop {
        let init_a = rng.next_range(1, 4);
        let init_b = rng.next_range(1, 4);
        let init_pt = curve.add(g_mults[init_a as usize], q_mults[init_b as usize], &mut cnt);

        // Brent's cycle detection with negation-aware x-coordinate collision check
        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tort = (init_pt, init_a, init_b);
        let mut hare = step(init_pt, init_a, init_b, &mut cnt);
        total_steps += 1;

        let max_attempt_steps = (curve.n as f64).sqrt() as u64 * 40 + 512;
        let mut local_steps = 1u64;
        while local_steps < max_attempt_steps {
            let hit = match (tort.0, hare.0) {
                (EcPoint::Affine(x1, y1), EcPoint::Affine(x2, y2)) if x1 == x2 => {
                    Some(y1 == y2)
                }
                _ => None,
            };
            if let Some(same_sign) = hit {
                let (da, db) = if same_sign {
                    (
                        (tort.1 + curve.n - hare.1) % curve.n,
                        (hare.2 + curve.n - tort.2) % curve.n,
                    )
                } else {
                    (
                        (tort.1 + hare.1) % curve.n,
                        (curve.n - ((tort.2 + hare.2) % curve.n)) % curve.n,
                    )
                };
                if db != 0 {
                    if let Some(inv_db) = mod_inv_u64(db, curve.n) {
                        let k_rec = mod_mul_u64(da, inv_db, curve.n);
                        let mut vcnt = FieldCounter::default();
                        let ok = curve.scalar_mul(k_rec, curve.g, &mut vcnt) == q;
                        if ok {
                            return RhoResult {
                                k_recovered: k_rec,
                                verified: true,
                                steps: total_steps,
                                ops30: cnt.ops30(),
                                peak_bytes,
                            };
                        }
                    }
                }
                break; // degenerate collision; restart with fresh seed
            }
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step(hare.0, hare.1, hare.2, &mut cnt);
            lam += 1;
            total_steps += 1;
            local_steps += 1;
        }
        attempt += 1;
        assert!(attempt < 64, "Pollard rho exceeded max restarts");
    }
}

// ============================================================================
// 10. OLS Log-Log Regression with 95% Confidence Intervals
// ============================================================================

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub n: usize,
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
}

fn t_crit_95(df: usize) -> f64 {
    match df {
        0..=1 => 12.706,
        2 => 4.303,
        3 => 3.182,
        4 => 2.776,
        5 => 2.571,
        6 => 2.447,
        7 => 2.365,
        8 => 2.306,
        9 => 2.262,
        10 => 2.228,
        11..=14 => 2.160,
        15..=19 => 2.101,
        20..=24 => 2.074,
        25..=30 => 2.056,
        _ => 1.960,
    }
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert_eq!(n, ys.len());
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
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
    let slope = if sxx > 1e-30 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let resid = y - (intercept + slope * x);
        sse += resid * resid;
    }
    let r2 = if syy > 1e-30 {
        (1.0 - sse / syy).clamp(0.0, 1.0)
    } else {
        1.0
    };
    let df = n.saturating_sub(2);
    let se_slope = if df > 0 && sxx > 1e-30 {
        ((sse / (df as f64)) / sxx).sqrt()
    } else {
        0.0
    };
    let t = t_crit_95(df);
    OlsFit {
        n,
        slope,
        intercept,
        r2,
        ci95_low: slope - t * se_slope,
        ci95_high: slope + t * se_slope,
    }
}

// ============================================================================
// 11. End-to-End Cold Curve Audit Driver (Panels 3A.2, 3B, 4)
// ============================================================================

#[allow(clippy::too_many_arguments)]
pub fn run_cold_curve_audit(
    index: usize,
    bits: u32,
    curve: &EcCurve,
    cold_targets_n: usize,
    lll_targets_n: usize,
    rho_targets_n: usize,
    rng_cold: &mut SplitMix64,
    rng_lll: &mut SplitMix64,
    rng_rho: &mut SplitMix64,
    rho_walk_seed_base: u64,
) -> ColdCurveWallRow {
    let b3 = (curve.p as f64).powf(1.0 / 3.0).ceil() as u64;
    let b4 = (curve.p as f64).powf(0.25).ceil() as u64;

    // 1. Live S_3 bivariate Howgrave-Graham shift lattices at B3 and B4
    let mut cnt = FieldCounter::default();
    let k_probe = rng_cold.next_range(2, curve.n - 2);
    let q_probe = curve.scalar_mul(k_probe, curve.g, &mut cnt);
    let xq_probe = match q_probe {
        EcPoint::Affine(x, _) => x,
        EcPoint::Inf => unreachable!(),
    };
    let (s3_m1_b3_satisfied, s3_m1_b3_ratio, lll_ops_b3) = eval_s3_hg_lattice_m1(curve, xq_probe, b3);
    let (s3_m16_b3_satisfied, s3_m16_b3_ratio, _) = eval_s3_hg_lattice_16(curve, xq_probe, b3);
    let (s3_m1_b4_satisfied, s3_m1_b4_ratio, _) = eval_s3_hg_lattice_m1(curve, xq_probe, b4);

    // 2. Exact curve-wide S_3 split densities at B4 and B3
    let fb_b4 = factor_base_points(curve, b4);
    let cov_b4 = exact_s3_covered_abscissas(curve, &fb_b4);
    let fb_b3 = factor_base_points(curve, b3);
    let cov_b3 = exact_s3_covered_abscissas(curve, &fb_b3);

    let total_abscissas = ((curve.n - 1) / 2) as f64;
    let exact_split_prob_b4 = (cov_b4.len() as f64) / total_abscissas;
    let theo_split_prob_b4 = ((b4 as f64) * (b4 as f64)) / (2.0 * (curve.p as f64));
    let exact_split_prob_b3 = (cov_b3.len() as f64) / total_abscissas;

    // Optimistic relation-harvesting work at B4:
    // Collecting |FB_b4| relations requires |FB_b4| / p_exact(B4) trials.
    // Even if we only charge the bare EC/S3 trial cost (10 ops30/trial) without LLL, or pure trial count:
    let optimistic_rel_work_b4 = if exact_split_prob_b4 > 0.0 {
        (fb_b4.len() as f64) / exact_split_prob_b4
    } else {
        (curve.p as f64) / (b4.max(1) as f64)
    };

    // 3. Cold target audit (1,000 cold targets/curve)
    let mut obs_splits_b4 = 0usize;
    let mut obs_splits_b3 = 0usize;
    let mut small_x_hits = 0usize;
    for _ in 0..cold_targets_n {
        let k = rng_cold.next_range(1, curve.n - 1);
        if let EcPoint::Affine(x, _) = curve.scalar_mul(k, curve.g, &mut cnt) {
            if cov_b4.contains(&x) {
                obs_splits_b4 += 1;
            }
            if cov_b3.contains(&x) {
                obs_splits_b3 += 1;
            }
            if x <= b3 {
                small_x_hits += 1;
            }
        }
    }
    let exp_splits_b4 = (cold_targets_n as f64) * exact_split_prob_b4;
    let exp_splits_b3 = (cold_targets_n as f64) * exact_split_prob_b3;
    let p_small_x = (fb_b3.len() as f64) / total_abscissas;
    let small_x_exp = (cold_targets_n as f64) * p_small_x;
    let small_x_sd = (small_x_exp * (1.0 - p_small_x)).max(1e-9).sqrt();
    let small_x_z = ((small_x_hits as f64) - small_x_exp) / small_x_sd;

    // 4. Panel 3B: Live S_3 LLL short-vector log-norm scalar leakage audit (200 cold targets/curve)
    // Uses folded scalar k_fold = min(k, N - k) since x([k]G) = x([N-k]G) is sign-invariant.
    let mut norm_scores = Vec::with_capacity(lll_targets_n);
    let mut scalar_fracs = Vec::with_capacity(lll_targets_n);
    let mut msb_labels = Vec::with_capacity(lll_targets_n);
    let half_n = curve.n / 2;
    let quarter_n = curve.n / 4;
    for _ in 0..lll_targets_n {
        let k = rng_lll.next_range(1, curve.n - 1);
        let k_fold = k.min(curve.n - k);
        if let EcPoint::Affine(x, _) = curve.scalar_mul(k, curve.g, &mut cnt) {
            let (_, ratio, _) = eval_s3_hg_lattice_m1(curve, x, b3);
            norm_scores.push(ratio.max(1e-12).log2());
            scalar_fracs.push((k_fold as f64) / (half_n as f64));
            msb_labels.push(k_fold >= quarter_n);
        }
    }
    let lll_leak_auc = roc_auc(&norm_scores, &msb_labels);
    let lll_leak_mi_bc = mi_bc_4x4(&norm_scores, &scalar_fracs);
    let lll_leak_z = pearson_z(&norm_scores, &scalar_fracs);

    // 5. Panel 4: W = 16 negation-aware Pollard rho (4 cold targets/curve)
    let mut rho_ops_sum = 0.0;
    let mut rho_steps_sum = 0.0;
    let mut rho_peak_bytes = 0usize;
    let mut rho_verified_count = 0usize;
    for t_idx in 0..rho_targets_n {
        let k = rng_rho.next_range(2, curve.n - 2);
        let q = curve.scalar_mul(k, curve.g, &mut cnt);
        let wseed = rho_walk_seed_base
            .wrapping_add((index as u64) * 97)
            .wrapping_add(t_idx as u64);
        let res = solve_pollard_rho_w16(curve, q, wseed);
        if res.verified && res.k_recovered == k {
            rho_verified_count += 1;
        }
        rho_ops_sum += res.ops30 as f64;
        rho_steps_sum += res.steps as f64;
        rho_peak_bytes = rho_peak_bytes.max(res.peak_bytes);
    }
    let rho_mean_ops30 = rho_ops_sum / (rho_targets_n as f64);
    let rho_mean_steps = rho_steps_sum / (rho_targets_n as f64);

    // Total cold S_3 Coppersmith optimistic ops (harvesting |FB| relations at B4 * 1 LLL per trial)
    let s3_total_optimistic_ops = optimistic_rel_work_b4 * (lll_ops_b3.max(1) as f64);
    let s3_ops_ratio_vs_rho = s3_total_optimistic_ops / rho_mean_ops30.max(1.0);

    ColdCurveWallRow {
        index,
        bits,
        p: curve.p,
        n: curve.n,
        b3,
        b4,
        s3_m1_b3_satisfied,
        s3_m1_b3_ratio,
        s3_m16_b3_satisfied,
        s3_m16_b3_ratio,
        s3_m1_b4_satisfied,
        s3_m1_b4_ratio,
        fb_size_b4: fb_b4.len(),
        exact_split_prob_b4,
        theo_split_prob_b4,
        obs_splits_b4,
        exp_splits_b4,
        optimistic_rel_work_b4,
        fb_size_b3: fb_b3.len(),
        exact_split_prob_b3,
        obs_splits_b3,
        exp_splits_b3,
        small_x_hits,
        small_x_exp,
        small_x_z,
        lll_leak_auc,
        lll_leak_mi_bc,
        lll_leak_z,
        rho_mean_ops30,
        rho_mean_steps,
        rho_peak_bytes,
        rho_verified_count,
        s3_ops_ratio_vs_rho,
    }
}

pub fn format_f64(v: f64) -> String {
    if v.is_finite() {
        format!("{v:.6}")
    } else {
        "null".to_string()
    }
}

pub fn parse_seeds_kv(text: &str) -> HashMap<String, u64> {
    let mut map = HashMap::new();
    for line in text.lines() {
        let trimmed = line.trim().trim_end_matches(',');
        if let Some((k, v)) = trimmed.split_once(':') {
            let key = k.trim().trim_matches('"').to_string();
            let val = v.trim();
            if let Ok(num) = val.parse::<u64>() {
                map.insert(key, num);
            }
        }
    }
    map
}

// ============================================================================
// 12. Unit Tests (Zero-Dep, Fast, Exact Parity & Positive/Negative Controls)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_bigint_arithmetic_and_exact_division() {
        let a = BigInt::from_i128(-123_456_789_012_345_678_901i128);
        let b = BigInt::from_i128(98_765_432_109_876_543i128);
        let sum = a.add_ref(&b);
        assert_eq!(
            sum.to_i128(),
            Some(-123_456_789_012_345_678_901i128 + 98_765_432_109_876_543i128)
        );
        let prod = BigInt::from_u64(1_000_000_007).pow_u32(5);
        let unscaled = prod.div_exact_pow_u64(1_000_000_007, 3);
        assert_eq!(unscaled, BigInt::from_u64(1_000_000_007).pow_u32(2));
        let large = BigInt::from_f64_round(-1.5e25);
        assert!(large.is_neg());
        assert!(large.bit_len() >= 80);
    }

    #[test]
    fn test_rolle_root_finder_exact_integer_roots() {
        // (x - 7) * (x + 13) * (x - 1024)
        let p1 = vec![BigInt::from_i128(-7), BigInt::one()];
        let p2 = vec![BigInt::from_i128(13), BigInt::one()];
        let p3 = vec![BigInt::from_i128(-1024), BigInt::one()];
        let poly = poly_mul(&poly_mul(&p1, &p2), &p3);
        let roots = find_int_roots_in_range(&poly, -5000, 5000);
        assert_eq!(roots, vec![-13, 7, 1024]);
    }

    #[test]
    fn test_positive_control_rsa_e3_coppersmith() {
        let mut rng = SplitMix64::new(424242);
        for bits in [36u32, 44, 52] {
            let (m, _, _) = sample_rsa_modulus(&mut rng, bits, true);
            let x_bound = ((m as f64).powf(1.0 / 3.0 - 0.08).floor() as u64).max(8);
            let m0 = rng.next_range(m / 4, (3 * m) / 4);
            let x_true = rng.next_range(1, x_bound);
            let msg = (m0 + x_true) % m;
            let c = mod_mul_u64(mod_mul_u64(msg, msg, m), msg, m);
            let row = solve_rsa_e3_instance(0, bits, m, m0, c, x_bound, x_true, 3, 3, 0.99);
            assert!(row.hg_norm_satisfied, "HG norm failed at {}b", bits);
            assert_eq!(row.x_recovered, Some(x_true), "root recovery failed at {}b", bits);
            assert!(row.verified);
        }
    }

    #[test]
    fn test_positive_control_rsa_partial_factor_coppersmith() {
        let mut rng = SplitMix64::new(777777);
        for bits in [36u32, 44, 52] {
            let (m, p, q) = sample_rsa_modulus(&mut rng, bits, false);
            let x_bound = ((m as f64).powf(0.25 - 0.05).floor() as u64).max(8);
            let x_mag = rng.next_range(1, x_bound) as i64;
            let x_true = if rng.next_u64() & 1 == 0 { x_mag } else { -x_mag };
            let p0 = (i128::from(p) - i128::from(x_true)) as u64;
            let row = solve_rsa_partial_factor_instance(
                0, bits, m, p, q, p0, x_bound, x_true, 5, 5, 0.99,
            );
            assert!(row.hg_norm_satisfied, "partial-factor HG norm failed at {}b", bits);
            assert_eq!(row.p_recovered, Some(p), "factor recovery failed at {}b", bits);
            assert!(row.verified);
        }
    }

    #[test]
    fn test_positive_control_bivariate_linear_coppersmith() {
        let mut rng = SplitMix64::new(999999);
        for bits in [36u32, 44, 52] {
            let p = sample_prime_bits(&mut rng, bits);
            let bound_xy = ((p as f64).powf(1.0 / 3.0).floor() as u64).max(8);
            let a = rng.next_range(2, p - 2);
            let b = rng.next_range(2, p - 2);
            let x_true = rng.next_range(1, bound_xy - 1) as i64;
            let y_true = rng.next_range(1, bound_xy - 1) as i64;
            let ax = mod_mul_u64(a, x_true as u64, p);
            let by = mod_mul_u64(b, y_true as u64, p);
            let s = (ax + by) % p;
            let c = if s == 0 { 0 } else { p - s };
            let row = solve_bivariate_linear_instance(0, bits, p, a, b, c, bound_xy, x_true, y_true);
            assert!(row.hg_both_satisfied, "bivariate HG failed at {}b", bits);
            assert_eq!(row.recovered, Some((x_true, y_true)));
            assert!(row.verified);
        }
    }

    #[test]
    fn test_semaev_s3_identity_and_coeffs_match() {
        let mut rng = SplitMix64::new(1234567);
        let curve = sample_prime_order_curve_bits(&mut rng, 12);
        let mut cnt = FieldCounter::default();
        for _ in 0..32 {
            let k1 = rng.next_range(1, curve.n - 1);
            let k2 = rng.next_range(1, curve.n - 1);
            if k1 == k2 || (k1 + k2).is_multiple_of(curve.n) {
                continue;
            }
            let p1 = curve.scalar_mul(k1, curve.g, &mut cnt);
            let p2 = curve.scalar_mul(k2, curve.g, &mut cnt);
            let p3 = curve.add(p1, p2, &mut cnt);
            if let (EcPoint::Affine(x1, _), EcPoint::Affine(x2, _), EcPoint::Affine(x3, _)) =
                (p1, p2, p3)
            {
                assert_eq!(curve.semaev_s3(x1, x2, x3), 0);
                let coeffs = curve.semaev_s3_coeffs(x3);
                let mut eval = 0u64;
                for (a, crow) in coeffs.iter().enumerate() {
                    let x1a = mod_pow_u64(x1, a as u64, curve.p);
                    for (b, &cv) in crow.iter().enumerate() {
                        let x2b = mod_pow_u64(x2, b as u64, curve.p);
                        let term = mod_mul_u64(cv, mod_mul_u64(x1a, x2b, curve.p), curve.p);
                        eval = (eval + term) % curve.p;
                    }
                }
                assert_eq!(eval, 0);
            }
        }
    }

    #[test]
    fn test_small_curve_dlp_wall_and_rho() {
        let mut rng = SplitMix64::new(314159);
        let curve = sample_prime_order_curve(&mut rng, 199, true).expect("prime-order curve");
        let row = run_small_curve_dlp_wall(0, &curve, 37 % (curve.n - 2) + 2);
        assert!(row.parity_verified);
        assert!(!row.nontrivial_root_recoverable);
        assert!(row.coppersmith_bound_n < 2.0);

        let mut cnt = FieldCounter::default();
        let k = rng.next_range(2, curve.n - 2);
        let q = curve.scalar_mul(k, curve.g, &mut cnt);
        let rho = solve_pollard_rho_w16(&curve, q, 2026);
        assert!(rho.verified);
        assert_eq!(rho.k_recovered, k);
    }
}
