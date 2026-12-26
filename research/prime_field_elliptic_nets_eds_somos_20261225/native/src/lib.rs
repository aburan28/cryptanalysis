#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::time::Instant;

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

    pub fn gen_range(&mut self, lo: u64, hi_excl: u64) -> u64 {
        debug_assert!(lo < hi_excl);
        let span = hi_excl - lo;
        lo + (self.next_u64() % span)
    }
}

// ============================================================================
// 2. Counted Prime-Field Arithmetic (F_p and F_{p^2})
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

#[inline]
pub fn add_mod(a: u64, b: u64, p: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    if s >= p as u128 {
        (s - p as u128) as u64
    } else {
        s as u64
    }
}

#[inline]
pub fn sub_mod(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn neg_mod(a: u64, p: u64) -> u64 {
    if a == 0 {
        0
    } else {
        p - a
    }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, p: u64, ctr: &mut FieldCounter) -> u64 {
    ctr.fmul += 1;
    (((a as u128) * (b as u128)) % (p as u128)) as u64
}

#[inline]
pub fn sq_mod(a: u64, p: u64, ctr: &mut FieldCounter) -> u64 {
    mul_mod(a, a, p, ctr)
}

#[inline]
pub fn mul_mod_raw(a: u64, b: u64, p: u64) -> u64 {
    (((a as u128) * (b as u128)) % (p as u128)) as u64
}

pub fn pow_mod_raw(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mul_mod_raw(acc, base, p);
        }
        base = mul_mod_raw(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn pow_mod(mut base: u64, mut exp: u64, p: u64, ctr: &mut FieldCounter) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mul_mod(acc, base, p, ctr);
        }
        exp >>= 1;
        if exp > 0 {
            base = sq_mod(base, p, ctr);
        }
    }
    acc
}

pub fn inv_mod_raw(a: u64, p: u64) -> Option<u64> {
    if a == 0 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = p as i128;
    let mut new_r: i128 = (a % p) as i128;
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
        t += p as i128;
    }
    Some(t as u64)
}

pub fn inv_mod(a: u64, p: u64, ctr: &mut FieldCounter) -> Option<u64> {
    ctr.finv += 1;
    inv_mod_raw(a, p)
}

pub fn batch_inv_mod(vals: &[u64], p: u64, ctr: &mut FieldCounter) -> Vec<u64> {
    let n = vals.len();
    if n == 0 {
        return Vec::new();
    }
    let mut pref = vec![1u64; n];
    let mut acc = 1u64;
    for i in 0..n {
        pref[i] = acc;
        if vals[i] != 0 {
            acc = mul_mod(acc, vals[i], p, ctr);
        }
    }
    let mut inv_acc = inv_mod(acc, p, ctr).unwrap_or(0);
    let mut out = vec![0u64; n];
    for i in (0..n).rev() {
        if vals[i] != 0 {
            out[i] = mul_mod(inv_acc, pref[i], p, ctr);
            inv_acc = mul_mod(inv_acc, vals[i], p, ctr);
        }
    }
    out
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &sp in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == sp {
            return true;
        }
        if n.is_multiple_of(sp) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while (d & 1) == 0 {
        d >>= 1;
        s += 1;
    }
    let witnesses = [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    'outer: for &a in &witnesses {
        if a % n == 0 {
            continue;
        }
        let mut x = pow_mod_raw(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mul_mod_raw(x, x, n);
            if x == n - 1 {
                continue 'outer;
            }
        }
        return false;
    }
    true
}

pub fn sqrt_mod(a: u64, p: u64) -> Option<u64> {
    if a == 0 {
        return Some(0);
    }
    if pow_mod_raw(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod_raw(a, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while pow_mod_raw(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod_raw(z, q, p);
    let mut t = pow_mod_raw(a, q, p);
    let mut r = pow_mod_raw(a, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut t2 = mul_mod_raw(t, t, p);
        while t2 != 1 {
            t2 = mul_mod_raw(t2, t2, p);
            i += 1;
            if i == m {
                return None;
            }
        }
        let b = pow_mod_raw(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_mod_raw(b, b, p);
        t = mul_mod_raw(t, c, p);
        r = mul_mod_raw(r, b, p);
    }
    Some(r)
}

pub fn isqrt_u64(n: u64) -> u64 {
    let mut x = (n as f64).sqrt() as u64;
    while (x as u128 + 1) * (x as u128 + 1) <= n as u128 {
        x += 1;
    }
    while (x as u128) * (x as u128) > n as u128 {
        x -= 1;
    }
    x
}

pub fn ceil_sqrt_u64(n: u64) -> u64 {
    let s = isqrt_u64(n);
    if s * s == n {
        s
    } else {
        s + 1
    }
}

// Quadratic extension F_{p^2} = F_p[i] / (i^2 + 1) for p == 3 (mod 4)
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Fp2 {
    pub c0: u64,
    pub c1: u64,
}

impl Fp2 {
    pub const ZERO: Self = Self { c0: 0, c1: 0 };
    pub const ONE: Self = Self { c0: 1, c1: 0 };

    pub fn from_fp(x: u64) -> Self {
        Self { c0: x, c1: 0 }
    }

    pub fn is_zero(self) -> bool {
        self.c0 == 0 && self.c1 == 0
    }

    pub fn add(self, o: Self, p: u64) -> Self {
        Self {
            c0: add_mod(self.c0, o.c0, p),
            c1: add_mod(self.c1, o.c1, p),
        }
    }

    pub fn sub(self, o: Self, p: u64) -> Self {
        Self {
            c0: sub_mod(self.c0, o.c0, p),
            c1: sub_mod(self.c1, o.c1, p),
        }
    }

    pub fn neg(self, p: u64) -> Self {
        Self {
            c0: neg_mod(self.c0, p),
            c1: neg_mod(self.c1, p),
        }
    }

    pub fn mul(self, o: Self, p: u64, ctr: &mut FieldCounter) -> Self {
        // Karatsuba: 3 base F_p multiplications
        let a0b0 = mul_mod(self.c0, o.c0, p, ctr);
        let a1b1 = mul_mod(self.c1, o.c1, p, ctr);
        let s1 = add_mod(self.c0, self.c1, p);
        let s2 = add_mod(o.c0, o.c1, p);
        let prod = mul_mod(s1, s2, p, ctr);
        Self {
            c0: sub_mod(a0b0, a1b1, p),
            c1: sub_mod(sub_mod(prod, a0b0, p), a1b1, p),
        }
    }

    pub fn sq(self, p: u64, ctr: &mut FieldCounter) -> Self {
        // (c0 + c1)(c0 - c1) + i*(2*c0*c1): 2 base F_p multiplications
        let sum = add_mod(self.c0, self.c1, p);
        let diff = sub_mod(self.c0, self.c1, p);
        let r0 = mul_mod(sum, diff, p, ctr);
        let t = mul_mod(self.c0, self.c1, p, ctr);
        let r1 = add_mod(t, t, p);
        Self { c0: r0, c1: r1 }
    }

    pub fn inv(self, p: u64, ctr: &mut FieldCounter) -> Option<Self> {
        let n0 = sq_mod(self.c0, p, ctr);
        let n1 = sq_mod(self.c1, p, ctr);
        let norm = add_mod(n0, n1, p);
        let inv_n = inv_mod(norm, p, ctr)?;
        Some(Self {
            c0: mul_mod(self.c0, inv_n, p, ctr),
            c1: mul_mod(neg_mod(self.c1, p), inv_n, p, ctr),
        })
    }

    pub fn pow_u128(mut self, mut exp: u128, p: u64, ctr: &mut FieldCounter) -> Self {
        let mut acc = Self::ONE;
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = acc.mul(self, p, ctr);
            }
            exp >>= 1;
            if exp > 0 {
                self = self.sq(p, ctr);
            }
        }
        acc
    }
}

// ============================================================================
// 3. Exact Signed BigInt (Base 2^32, Zero-Dep) for Char-0 Z-EDS Divisibility
// ============================================================================

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BigInt {
    neg: bool,
    limbs: Vec<u32>, // little-endian base 2^32, trimmed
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

    pub fn bit_len(&self) -> usize {
        if let Some(&top) = self.limbs.last() {
            (self.limbs.len() - 1) * 32 + (32 - top.leading_zeros() as usize)
        } else {
            0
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

    fn cmp_mag(a: &[u32], b: &[u32]) -> std::cmp::Ordering {
        if a.len() != b.len() {
            return a.len().cmp(&b.len());
        }
        for i in (0..a.len()).rev() {
            if a[i] != b[i] {
                return a[i].cmp(&b[i]);
            }
        }
        std::cmp::Ordering::Equal
    }

    fn add_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
        let len = a.len().max(b.len());
        let mut out = Vec::with_capacity(len + 1);
        let mut carry = 0u64;
        for i in 0..len {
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

    fn sub_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
        // assumes |a| >= |b|
        let mut out = Vec::with_capacity(a.len());
        let mut borrow = 0i64;
        for (i, &av_u32) in a.iter().enumerate() {
            let av = av_u32 as i64;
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

    pub fn add(&self, o: &Self) -> Self {
        if self.neg == o.neg {
            let mut res = Self {
                neg: self.neg,
                limbs: Self::add_mag(&self.limbs, &o.limbs),
            };
            res.normalize();
            res
        } else {
            match Self::cmp_mag(&self.limbs, &o.limbs) {
                std::cmp::Ordering::Equal => Self::zero(),
                std::cmp::Ordering::Greater => {
                    let mut res = Self {
                        neg: self.neg,
                        limbs: Self::sub_mag(&self.limbs, &o.limbs),
                    };
                    res.normalize();
                    res
                }
                std::cmp::Ordering::Less => {
                    let mut res = Self {
                        neg: o.neg,
                        limbs: Self::sub_mag(&o.limbs, &self.limbs),
                    };
                    res.normalize();
                    res
                }
            }
        }
    }

    pub fn sub(&self, o: &Self) -> Self {
        self.add(&o.neg())
    }

    pub fn mul(&self, o: &Self) -> Self {
        if self.is_zero() || o.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u32; self.limbs.len() + o.limbs.len()];
        for (i, &av) in self.limbs.iter().enumerate() {
            let mut carry = 0u64;
            for (j, &bv) in o.limbs.iter().enumerate() {
                let prod = (av as u64) * (bv as u64) + (out[i + j] as u64) + carry;
                out[i + j] = prod as u32;
                carry = prod >> 32;
            }
            out[i + o.limbs.len()] = carry as u32;
        }
        let mut res = Self {
            neg: self.neg != o.neg,
            limbs: out,
        };
        res.normalize();
        res
    }

    pub fn sq(&self) -> Self {
        self.mul(self)
    }

    fn shl1_add_bit(limbs: &mut Vec<u32>, bit: u32) {
        let mut carry = bit;
        for w in limbs.iter_mut() {
            let next = (*w) >> 31;
            *w = ((*w) << 1) | carry;
            carry = next;
        }
        if carry != 0 {
            limbs.push(carry);
        }
    }

    fn set_bit(limbs: &mut Vec<u32>, idx: usize) {
        let wi = idx / 32;
        let bi = idx % 32;
        if limbs.len() <= wi {
            limbs.resize(wi + 1, 0);
        }
        limbs[wi] |= 1u32 << bi;
    }

    fn get_bit(limbs: &[u32], idx: usize) -> u32 {
        let wi = idx / 32;
        let bi = idx % 32;
        if wi >= limbs.len() {
            0
        } else {
            (limbs[wi] >> bi) & 1
        }
    }

    pub fn div_rem(&self, d: &Self) -> (Self, Self) {
        assert!(!d.is_zero(), "BigInt division by zero");
        if self.is_zero() {
            return (Self::zero(), Self::zero());
        }
        if Self::cmp_mag(&self.limbs, &d.limbs) == std::cmp::Ordering::Less {
            return (Self::zero(), self.clone());
        }
        let bits = self.bit_len();
        let mut q_limbs = Vec::new();
        let mut r_limbs = Vec::new();
        for bit_idx in (0..bits).rev() {
            Self::shl1_add_bit(&mut r_limbs, Self::get_bit(&self.limbs, bit_idx));
            if Self::cmp_mag(&r_limbs, &d.limbs) != std::cmp::Ordering::Less {
                r_limbs = Self::sub_mag(&r_limbs, &d.limbs);
                Self::set_bit(&mut q_limbs, bit_idx);
            }
        }
        let mut q = Self {
            neg: self.neg != d.neg,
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

    pub fn divides(&self, target: &Self) -> bool {
        if self.is_zero() {
            return target.is_zero();
        }
        let (_, r) = target.div_rem(self);
        r.is_zero()
    }
}

#[derive(Clone, Debug)]
pub struct Char0EdsReport {
    pub label: String,
    pub num_terms: usize,
    pub max_bit_len: usize,
    pub ward_checks: usize,
    pub ward_passed: usize,
    pub div_pairs: usize,
    pub div_passed: usize,
}

#[derive(Clone, Copy, Debug)]
pub struct Char0CurveSpec<'a> {
    pub label: &'a str,
    pub a1: i64,
    pub a2: i64,
    pub a3: i64,
    pub a4: i64,
    pub a6: i64,
    pub px: i64,
    pub py: i64,
}

/// Exact char-0 Z-EDS from general Weierstrass curve y^2 + a1*x*y + a3*y = x^3 + a2*x^2 + a4*x + a6
pub fn run_char0_eds_curve(spec: Char0CurveSpec<'_>, n_terms: usize) -> Char0EdsReport {
    let Char0CurveSpec {
        label,
        a1,
        a2,
        a3,
        a4,
        a6,
        px,
        py,
    } = spec;
    // Verify point lies on curve
    let lhs = py * py + a1 * px * py + a3 * py;
    let rhs = px * px * px + a2 * px * px + a4 * px + a6;
    assert_eq!(lhs, rhs, "Char-0 point not on curve {}", label);

    let b2 = a1 * a1 + 4 * a2;
    let b4 = 2 * a4 + a1 * a3;
    let b6 = a3 * a3 + 4 * a6;
    let b8 = a1 * a1 * a6 + 4 * a2 * a6 - a1 * a3 * a4 + a2 * a3 * a3 - a4 * a4;

    let x = BigInt::from_i64(px);
    let x2 = x.sq();
    let x3 = x2.mul(&x);
    let x4 = x2.sq();
    let x5 = x4.mul(&x);
    let x6 = x4.mul(&x2);

    let w0 = BigInt::zero();
    let w1 = BigInt::from_i64(1);
    let w2 = BigInt::from_i64(2 * py + a1 * px + a3);
    // psi_3 = 3 x^4 + b2 x^3 + 3 b4 x^2 + 3 b6 x + b8
    let w3 = BigInt::from_i64(3)
        .mul(&x4)
        .add(&BigInt::from_i64(b2).mul(&x3))
        .add(&BigInt::from_i64(3 * b4).mul(&x2))
        .add(&BigInt::from_i64(3 * b6).mul(&x))
        .add(&BigInt::from_i64(b8));
    // psi_4 = psi_2 * (2 x^6 + b2 x^5 + 5 b4 x^4 + 10 b6 x^3 + 10 b8 x^2 + (b2 b8 - b4 b6) x + (b4 b8 - b6^2))
    let p4_inner = BigInt::from_i64(2)
        .mul(&x6)
        .add(&BigInt::from_i64(b2).mul(&x5))
        .add(&BigInt::from_i64(5 * b4).mul(&x4))
        .add(&BigInt::from_i64(10 * b6).mul(&x3))
        .add(&BigInt::from_i64(10 * b8).mul(&x2))
        .add(&BigInt::from_i64(b2 * b8 - b4 * b6).mul(&x))
        .add(&BigInt::from_i64(b4 * b8 - b6 * b6));
    let w4 = w2.mul(&p4_inner);

    let mut w = vec![BigInt::zero(); n_terms + 1];
    w[0] = w0;
    w[1] = w1;
    w[2] = w2;
    w[3] = w3;
    w[4] = w4;

    for k in 5..=n_terms {
        if k % 2 == 1 {
            let m = k / 2;
            let t1 = w[m + 2].mul(&w[m].sq().mul(&w[m]));
            let t2 = w[m - 1].mul(&w[m + 1].sq().mul(&w[m + 1]));
            w[k] = t1.sub(&t2);
        } else {
            let m = k / 2;
            let t1 = w[m + 2].mul(&w[m - 1].sq());
            let t2 = w[m - 2].mul(&w[m + 1].sq());
            let num = w[m].mul(&t1.sub(&t2));
            let (q, rem) = num.div_rem(&w[2]);
            assert!(rem.is_zero(), "Char-0 W_{} not divisible by W_2 on {}", k, label);
            w[k] = q;
        }
    }

    let mut ward_checks = 0usize;
    let mut ward_passed = 0usize;
    for m in 2..n_terms {
        for n in 1..m {
            if m + n <= n_terms {
                ward_checks += 1;
                let lhs = w[m + n].mul(&w[m - n]);
                let rhs = w[m + 1]
                    .mul(&w[m - 1])
                    .mul(&w[n].sq())
                    .sub(&w[n + 1].mul(&w[n - 1]).mul(&w[m].sq()));
                if lhs == rhs {
                    ward_passed += 1;
                }
            }
        }
    }

    let mut div_pairs = 0usize;
    let mut div_passed = 0usize;
    for m in 1..=n_terms {
        for n in (2 * m..=n_terms).step_by(m) {
            div_pairs += 1;
            if w[m].divides(&w[n]) {
                div_passed += 1;
            }
        }
    }

    let max_bit_len = w.iter().map(BigInt::bit_len).max().unwrap_or(0);
    Char0EdsReport {
        label: label.to_string(),
        num_terms: n_terms,
        max_bit_len,
        ward_checks,
        ward_passed,
        div_pairs,
        div_passed,
    }
}

// ============================================================================
// 4. Short Weierstrass Elliptic Curves over F_p and F_{p^2}
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct PointFp {
    pub x: u64,
    pub y: u64,
    pub inf: bool,
}

impl PointFp {
    pub const INF: Self = Self {
        x: 0,
        y: 0,
        inf: true,
    };

    pub fn new(x: u64, y: u64) -> Self {
        Self { x, y, inf: false }
    }
}

impl CurveFp {
    pub fn is_on_curve(&self, pt: PointFp) -> bool {
        if pt.inf {
            return true;
        }
        let mut dummy = FieldCounter::default();
        let lhs = sq_mod(pt.y, self.p, &mut dummy);
        let x2 = sq_mod(pt.x, self.p, &mut dummy);
        let x3 = mul_mod(x2, pt.x, self.p, &mut dummy);
        let ax = mul_mod(self.a, pt.x, self.p, &mut dummy);
        let rhs = add_mod(add_mod(x3, ax, self.p), self.b, self.p);
        lhs == rhs
    }

    pub fn neg(&self, pt: PointFp) -> PointFp {
        if pt.inf {
            PointFp::INF
        } else {
            PointFp::new(pt.x, neg_mod(pt.y, self.p))
        }
    }

    pub fn add(&self, p1: PointFp, p2: PointFp, ctr: &mut FieldCounter) -> PointFp {
        if p1.inf {
            return p2;
        }
        if p2.inf {
            return p1;
        }
        if p1.x == p2.x {
            if add_mod(p1.y, p2.y, self.p) == 0 {
                return PointFp::INF;
            }
            let x2 = sq_mod(p1.x, self.p, ctr);
            let num = add_mod(add_mod(add_mod(x2, x2, self.p), x2, self.p), self.a, self.p);
            let den = add_mod(p1.y, p1.y, self.p);
            let inv_d = match inv_mod(den, self.p, ctr) {
                Some(v) => v,
                None => return PointFp::INF,
            };
            let lam = mul_mod(num, inv_d, self.p, ctr);
            let lam2 = sq_mod(lam, self.p, ctr);
            let x3 = sub_mod(sub_mod(lam2, p1.x, self.p), p1.x, self.p);
            let dx = sub_mod(p1.x, x3, self.p);
            let y3 = sub_mod(mul_mod(lam, dx, self.p, ctr), p1.y, self.p);
            PointFp::new(x3, y3)
        } else {
            let num = sub_mod(p2.y, p1.y, self.p);
            let den = sub_mod(p2.x, p1.x, self.p);
            let inv_d = inv_mod(den, self.p, ctr).expect("distinct x must be invertible");
            let lam = mul_mod(num, inv_d, self.p, ctr);
            let lam2 = sq_mod(lam, self.p, ctr);
            let x3 = sub_mod(sub_mod(lam2, p1.x, self.p), p2.x, self.p);
            let dx = sub_mod(p1.x, x3, self.p);
            let y3 = sub_mod(mul_mod(lam, dx, self.p, ctr), p1.y, self.p);
            PointFp::new(x3, y3)
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: PointFp, ctr: &mut FieldCounter) -> PointFp {
        let mut acc = PointFp::INF;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base, ctr);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base, ctr);
            }
        }
        acc
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> PointFp {
        let mut dummy = FieldCounter::default();
        loop {
            let x = rng.gen_range(1, self.p);
            let x2 = sq_mod(x, self.p, &mut dummy);
            let x3 = mul_mod(x2, x, self.p, &mut dummy);
            let rhs = add_mod(add_mod(x3, mul_mod(self.a, x, self.p, &mut dummy), self.p), self.b, self.p);
            if let Some(y) = sqrt_mod(rhs, self.p) {
                if y != 0 {
                    let y_use = if (rng.next_u64() & 1) == 1 {
                        neg_mod(y, self.p)
                    } else {
                        y
                    };
                    return PointFp::new(x, y_use);
                }
            }
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct PointFp2 {
    pub x: Fp2,
    pub y: Fp2,
    pub inf: bool,
}

impl PointFp2 {
    pub const INF: Self = Self {
        x: Fp2::ZERO,
        y: Fp2::ZERO,
        inf: true,
    };

    pub fn new(x: Fp2, y: Fp2) -> Self {
        Self { x, y, inf: false }
    }

    pub fn from_fp(pt: PointFp) -> Self {
        if pt.inf {
            Self::INF
        } else {
            Self::new(Fp2::from_fp(pt.x), Fp2::from_fp(pt.y))
        }
    }
}

impl CurveFp {
    pub fn add_fp2(&self, p1: PointFp2, p2: PointFp2, ctr: &mut FieldCounter) -> PointFp2 {
        if p1.inf {
            return p2;
        }
        if p2.inf {
            return p1;
        }
        let p = self.p;
        if p1.x == p2.x {
            if p1.y.add(p2.y, p).is_zero() {
                return PointFp2::INF;
            }
            let x2 = p1.x.sq(p, ctr);
            let num = x2.add(x2, p).add(x2, p).add(Fp2::from_fp(self.a), p);
            let den = p1.y.add(p1.y, p);
            let inv_d = match den.inv(p, ctr) {
                Some(v) => v,
                None => return PointFp2::INF,
            };
            let lam = num.mul(inv_d, p, ctr);
            let lam2 = lam.sq(p, ctr);
            let x3 = lam2.sub(p1.x, p).sub(p1.x, p);
            let y3 = lam.mul(p1.x.sub(x3, p), p, ctr).sub(p1.y, p);
            PointFp2::new(x3, y3)
        } else {
            let num = p2.y.sub(p1.y, p);
            let den = p2.x.sub(p1.x, p);
            let inv_d = den.inv(p, ctr).expect("distinct x in Fp2");
            let lam = num.mul(inv_d, p, ctr);
            let lam2 = lam.sq(p, ctr);
            let x3 = lam2.sub(p1.x, p).sub(p2.x, p);
            let y3 = lam.mul(p1.x.sub(x3, p), p, ctr).sub(p1.y, p);
            PointFp2::new(x3, y3)
        }
    }

    pub fn scalar_mul_fp2(&self, mut k: u64, mut base: PointFp2, ctr: &mut FieldCounter) -> PointFp2 {
        let mut acc = PointFp2::INF;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add_fp2(acc, base, ctr);
            }
            k >>= 1;
            if k > 0 {
                base = self.add_fp2(base, base, ctr);
            }
        }
        acc
    }

    /// Distortion map phi(x, y) = (-x, i*y) for supersingular E: y^2 = x^3 + x over F_p (p == 3 mod 4)
    pub fn distortion_phi(&self, pt: PointFp) -> PointFp2 {
        if pt.inf {
            PointFp2::INF
        } else {
            PointFp2::new(
                Fp2 {
                    c0: neg_mod(pt.x, self.p),
                    c1: 0,
                },
                Fp2 { c0: 0, c1: pt.y },
            )
        }
    }
}

/// Fast Hasse-interval BSGS order finder for prime-order curve screening.
/// If a point has prime order N > 4*sqrt(p) inside the Hasse interval, N is guaranteed exact #E(F_p).
pub fn find_prime_order_hasse(curve: CurveFp, pt: PointFp) -> Option<u64> {
    let p = curve.p;
    let bound = 2 * isqrt_u64(p) + 2;
    let lo = (p + 1).saturating_sub(bound);
    let hi = p + 1 + bound;
    let width = hi - lo + 1;
    let m = ceil_sqrt_u64(width);
    let mut ctr = FieldCounter::default();

    let mut baby: HashMap<u64, u64> = HashMap::with_capacity(m as usize + 2);
    let mut cur = PointFp::INF;
    for j in 0..=m {
        if cur.inf {
            baby.entry(u64::MAX).or_insert(j);
        } else {
            baby.entry(cur.x).or_insert(j);
        }
        cur = curve.add(cur, pt, &mut ctr);
    }

    let step = curve.scalar_mul(m, pt, &mut ctr);
    let mut giant = curve.scalar_mul(lo, pt, &mut ctr);
    let mut found: Option<u64> = None;

    for i in 0..=m {
        let base_k = lo + i * m;
        let key = if giant.inf { u64::MAX } else { giant.x };
        if let Some(&j) = baby.get(&key) {
            for cand in [base_k.wrapping_sub(j), base_k + j] {
                if cand >= lo
                    && cand <= hi
                    && cand > 2 * bound
                    && is_prime_u64(cand)
                    && curve.scalar_mul(cand, pt, &mut ctr).inf
                {
                    if found.is_some() && found != Some(cand) {
                        return None;
                    }
                    found = Some(cand);
                }
            }
        }
        giant = curve.add(giant, step, &mut ctr);
    }
    found
}

pub fn exact_point_count_legendre(curve: CurveFp) -> u64 {
    let p = curve.p;
    let mut count = 1u64; // point at infinity
    for x in 0..p {
        let x2 = mul_mod_raw(x, x, p);
        let x3 = mul_mod_raw(x2, x, p);
        let rhs = add_mod(add_mod(x3, mul_mod_raw(curve.a, x, p), p), curve.b, p);
        if rhs == 0 {
            count += 1;
        } else if pow_mod_raw(rhs, (p - 1) / 2, p) == 1 {
            count += 2;
        }
    }
    count
}

#[derive(Clone, Debug)]
pub struct ColdCurveInstance {
    pub bits: u32,
    pub curve: CurveFp,
    pub generator: PointFp,
}

pub fn generate_cold_prime_curve(bits: u32, rng: &mut SplitMix64) -> ColdCurveInstance {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let cand_p = rng.gen_range(lo, hi) | 1;
        if !is_prime_u64(cand_p) || cand_p <= 11 {
            continue;
        }
        let a = rng.gen_range(1, cand_p);
        let b = rng.gen_range(1, cand_p);
        // Non-singular & j not in {0, 1728}: a != 0, b != 0, 4a^3 + 27b^2 != 0
        let a3 = mul_mod_raw(mul_mod_raw(a, a, cand_p), a, cand_p);
        let b2 = mul_mod_raw(b, b, cand_p);
        let disc = add_mod(
            mul_mod_raw(4, a3, cand_p),
            mul_mod_raw(27, b2, cand_p),
            cand_p,
        );
        if disc == 0 {
            continue;
        }
        let tmp_curve = CurveFp {
            p: cand_p,
            a,
            b,
            order: 0,
        };
        let g = tmp_curve.random_point(rng);
        if let Some(n) = find_prime_order_hasse(tmp_curve, g) {
            if n != cand_p {
                let mut ctr = FieldCounter::default();
                let mut curve = tmp_curve;
                curve.order = n;
                // Ensure generator has W_2 != 0, W_3 != 0, W_4 != 0
                if !curve.scalar_mul(2, g, &mut ctr).inf
                    && !curve.scalar_mul(3, g, &mut ctr).inf
                    && !curve.scalar_mul(4, g, &mut ctr).inf
                {
                    return ColdCurveInstance {
                        bits,
                        curve,
                        generator: g,
                    };
                }
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct K2SupersingularInstance {
    pub bits: u32,
    pub curve: CurveFp, // y^2 = x^3 + x over F_p (p == 3 mod 4), order = N (prime subgroup order)
    pub cofactor: u64,  // (p + 1) / N
    pub generator: PointFp,
}

pub fn generate_k2_supersingular_curve(bits: u32, rng: &mut SplitMix64) -> K2SupersingularInstance {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let n = rng.gen_range(lo, hi) | 1;
        if !is_prime_u64(n) || n < 17 {
            continue;
        }
        // Find smallest even cofactor c >= 4 with p = c*n - 1 prime and p == 3 (mod 4)
        let mut found_p = None;
        for c in (4u64..200).step_by(2) {
            let p = c * n - 1;
            if p % 4 == 3 && is_prime_u64(p) {
                found_p = Some((p, c));
                break;
            }
        }
        let (p, c) = match found_p {
            Some(v) => v,
            None => continue,
        };
        let curve = CurveFp {
            p,
            a: 1,
            b: 0,
            order: n,
        };
        let mut ctr = FieldCounter::default();
        for _ in 0..32 {
            let r = curve.random_point(rng);
            let g = curve.scalar_mul(c, r, &mut ctr);
            if !g.inf && curve.scalar_mul(n, g, &mut ctr).inf && g.y != 0 {
                return K2SupersingularInstance {
                    bits,
                    curve,
                    cofactor: c,
                    generator: g,
                };
            }
        }
    }
}

// ============================================================================
// 5. 1D Elliptic Divisibility Sequence: Division Poly, Ward/Somos-4, Shipsey
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct Eds1DInit {
    pub p: u64,
    pub w2: u64,
    pub w3: u64,
    pub w4: u64,
    pub w5: u64,
    pub w2_inv: u64,
    pub w2_sq: u64,
}

impl Eds1DInit {
    pub fn from_point(curve: CurveFp, pt: PointFp, ctr: &mut FieldCounter) -> Self {
        let p = curve.p;
        let x = pt.x;
        let y = pt.y;
        let a = curve.a;
        let b = curve.b;

        let x2 = sq_mod(x, p, ctr);
        let x3 = mul_mod(x2, x, p, ctr);
        let x4 = sq_mod(x2, p, ctr);
        let x6 = mul_mod(x4, x2, p, ctr);
        let a2 = sq_mod(a, p, ctr);
        let a3 = mul_mod(a2, a, p, ctr);
        let b2 = sq_mod(b, p, ctr);

        let w2 = add_mod(y, y, p);
        let w2_inv = inv_mod(w2, p, ctr).expect("W_2 = 2y must be nonzero");
        let w2_sq = sq_mod(w2, p, ctr);

        // psi_3 = 3x^4 + 6Ax^2 + 12Bx - A^2
        let t1 = mul_mod(3, x4, p, ctr);
        let t2 = mul_mod(mul_mod(6, a, p, ctr), x2, p, ctr);
        let t3 = mul_mod(mul_mod(12, b, p, ctr), x, p, ctr);
        let w3 = sub_mod(add_mod(add_mod(t1, t2, p), t3, p), a2, p);

        // psi_4 = 4y * (x^6 + 5Ax^4 + 20Bx^3 - 5A^2 x^2 - 4ABx - 8B^2 - A^3)
        let u1 = x6;
        let u2 = mul_mod(mul_mod(5, a, p, ctr), x4, p, ctr);
        let u3 = mul_mod(mul_mod(20, b, p, ctr), x3, p, ctr);
        let u4 = mul_mod(mul_mod(5, a2, p, ctr), x2, p, ctr);
        let u5 = mul_mod(mul_mod(4, mul_mod(a, b, p, ctr), p, ctr), x, p, ctr);
        let u6 = mul_mod(8, b2, p, ctr);
        let pos = add_mod(add_mod(u1, u2, p), u3, p);
        let neg_sum = add_mod(add_mod(add_mod(u4, u5, p), u6, p), a3, p);
        let inner = sub_mod(pos, neg_sum, p);
        let four_y = add_mod(w2, w2, p);
        let w4 = mul_mod(four_y, inner, p, ctr);

        // psi_5 = psi_4 * psi_2^3 - psi_3^3
        let w2_3 = mul_mod(w2_sq, w2, p, ctr);
        let w3_3 = mul_mod(sq_mod(w3, p, ctr), w3, p, ctr);
        let w5 = sub_mod(mul_mod(w4, w2_3, p, ctr), w3_3, p);

        Self {
            p,
            w2,
            w3,
            w4,
            w5,
            w2_inv,
            w2_sq,
        }
    }
}

/// Division polynomial sequence psi_0(P) .. psi_{max_k}(P) mod p
pub fn eds_division_poly_seq(curve: CurveFp, pt: PointFp, max_k: usize) -> Vec<u64> {
    let mut ctr = FieldCounter::default();
    let init = Eds1DInit::from_point(curve, pt, &mut ctr);
    let p = curve.p;
    let mut w = vec![0u64; max_k.max(5) + 1];
    w[0] = 0;
    w[1] = 1;
    w[2] = init.w2;
    w[3] = init.w3;
    w[4] = init.w4;
    w[5] = init.w5;

    for k in 6..=max_k {
        if k % 2 == 1 {
            let m = k / 2;
            let wm_3 = mul_mod(sq_mod(w[m], p, &mut ctr), w[m], p, &mut ctr);
            let wm1_3 = mul_mod(sq_mod(w[m + 1], p, &mut ctr), w[m + 1], p, &mut ctr);
            let t1 = mul_mod(w[m + 2], wm_3, p, &mut ctr);
            let t2 = mul_mod(w[m - 1], wm1_3, p, &mut ctr);
            w[k] = sub_mod(t1, t2, p);
        } else {
            let m = k / 2;
            let t1 = mul_mod(w[m + 2], sq_mod(w[m - 1], p, &mut ctr), p, &mut ctr);
            let t2 = mul_mod(w[m - 2], sq_mod(w[m + 1], p, &mut ctr), p, &mut ctr);
            let diff = sub_mod(t1, t2, p);
            let prod = mul_mod(w[m], diff, p, &mut ctr);
            w[k] = mul_mod(prod, init.w2_inv, p, &mut ctr);
        }
    }
    w.truncate(max_k + 1);
    w
}

/// Sequential Ward/Somos-4 recurrence W_{k+2} = (W_2^2 W_{k+1} W_{k-1} - W_3 W_k^2) / W_{k-2}
/// with automatic Ward-step fallback when W_{k-2} == 0 (across rank-of-apparition multiples).
pub fn eds_ward_somos4_seq(
    curve: CurveFp,
    pt: PointFp,
    max_k: usize,
    ctr: &mut FieldCounter,
) -> Vec<u64> {
    let init = Eds1DInit::from_point(curve, pt, ctr);
    let p = curve.p;
    let mut w = vec![0u64; max_k.max(5) + 1];
    w[0] = 0;
    w[1] = 1;
    w[2] = init.w2;
    w[3] = init.w3;
    w[4] = init.w4;
    w[5] = init.w5;

    for idx in 6..=max_k {
        let m = idx - 2;
        if w[m - 2] != 0 {
            let t1 = mul_mod(init.w2_sq, mul_mod(w[m + 1], w[m - 1], p, ctr), p, ctr);
            let t2 = mul_mod(init.w3, sq_mod(w[m], p, ctr), p, ctr);
            let num = sub_mod(t1, t2, p);
            let inv_d = inv_mod(w[m - 2], p, ctr).unwrap();
            w[idx] = mul_mod(num, inv_d, p, ctr);
        } else {
            // Fallback: Ward recurrence with n = 3 (or division-poly doubling if needed)
            let m3 = idx - 3;
            if m3 >= 4 && w[m3 - 3] != 0 {
                let t1 = mul_mod(
                    mul_mod(w[m3 + 1], w[m3 - 1], p, ctr),
                    sq_mod(w[3], p, ctr),
                    p,
                    ctr,
                );
                let t2 = mul_mod(
                    mul_mod(w[4], w[2], p, ctr),
                    sq_mod(w[m3], p, ctr),
                    p,
                    ctr,
                );
                let num = sub_mod(t1, t2, p);
                let inv_d = inv_mod(w[m3 - 3], p, ctr).unwrap();
                w[idx] = mul_mod(num, inv_d, p, ctr);
            } else if idx % 2 == 1 {
                let h = idx / 2;
                let t1 = mul_mod(w[h + 2], mul_mod(sq_mod(w[h], p, ctr), w[h], p, ctr), p, ctr);
                let t2 = mul_mod(
                    w[h - 1],
                    mul_mod(sq_mod(w[h + 1], p, ctr), w[h + 1], p, ctr),
                    p,
                    ctr,
                );
                w[idx] = sub_mod(t1, t2, p);
            } else {
                let h = idx / 2;
                let t1 = mul_mod(w[h + 2], sq_mod(w[h - 1], p, ctr), p, ctr);
                let t2 = mul_mod(w[h - 2], sq_mod(w[h + 1], p, ctr), p, ctr);
                w[idx] = mul_mod(mul_mod(w[h], sub_mod(t1, t2, p), p, ctr), init.w2_inv, p, ctr);
            }
        }
    }
    w.truncate(max_k + 1);
    w
}

/// Shipsey O(log k) 8-term block V(k) = [W_{k-3}, W_{k-2}, W_{k-1}, W_k, W_{k+1}, W_{k+2}, W_{k+3}, W_{k+4}]
pub type ShipseyBlock = [u64; 8];

fn shipsey_odd(v: &ShipseyBlock, i_slot: usize, p: u64, ctr: &mut FieldCounter) -> u64 {
    // W_{2i+1} = W_{i+2} W_i^3 - W_{i-1} W_{i+1}^3
    let wi = v[i_slot];
    let wi1 = v[i_slot + 1];
    let wi_m1 = v[i_slot - 1];
    let wi_p2 = v[i_slot + 2];
    let wi_3 = mul_mod(sq_mod(wi, p, ctr), wi, p, ctr);
    let wi1_3 = mul_mod(sq_mod(wi1, p, ctr), wi1, p, ctr);
    sub_mod(mul_mod(wi_p2, wi_3, p, ctr), mul_mod(wi_m1, wi1_3, p, ctr), p)
}

fn shipsey_even(
    v: &ShipseyBlock,
    i_slot: usize,
    w2_inv: u64,
    p: u64,
    ctr: &mut FieldCounter,
) -> u64 {
    // W_{2i} = W_2^{-1} * W_i * (W_{i+2} W_{i-1}^2 - W_{i-2} W_{i+1}^2)
    let wi = v[i_slot];
    let wi_m1 = v[i_slot - 1];
    let wi_p1 = v[i_slot + 1];
    let wi_m2 = v[i_slot - 2];
    let wi_p2 = v[i_slot + 2];
    let t1 = mul_mod(wi_p2, sq_mod(wi_m1, p, ctr), p, ctr);
    let t2 = mul_mod(wi_m2, sq_mod(wi_p1, p, ctr), p, ctr);
    let prod = mul_mod(wi, sub_mod(t1, t2, p), p, ctr);
    mul_mod(prod, w2_inv, p, ctr)
}

pub fn shipsey_double_step(
    v: &ShipseyBlock,
    bit: bool,
    w2_inv: u64,
    p: u64,
    ctr: &mut FieldCounter,
) -> ShipseyBlock {
    // v[3] is W_k. Slots: 0->k-3, 1->k-2, 2->k-1, 3->k, 4->k+1, 5->k+2, 6->k+3, 7->k+4
    if !bit {
        // V(2k): indices 2k-3 .. 2k+4
        [
            shipsey_odd(v, 1, p, ctr),          // 2(k-2)+1 = 2k-3
            shipsey_even(v, 2, w2_inv, p, ctr), // 2(k-1)   = 2k-2
            shipsey_odd(v, 2, p, ctr),          // 2(k-1)+1 = 2k-1
            shipsey_even(v, 3, w2_inv, p, ctr), // 2k
            shipsey_odd(v, 3, p, ctr),          // 2k+1
            shipsey_even(v, 4, w2_inv, p, ctr), // 2k+2
            shipsey_odd(v, 4, p, ctr),          // 2k+3
            shipsey_even(v, 5, w2_inv, p, ctr), // 2k+4
        ]
    } else {
        // V(2k+1): indices 2k-2 .. 2k+5
        [
            shipsey_even(v, 2, w2_inv, p, ctr), // 2k-2
            shipsey_odd(v, 2, p, ctr),          // 2k-1
            shipsey_even(v, 3, w2_inv, p, ctr), // 2k
            shipsey_odd(v, 3, p, ctr),          // 2k+1
            shipsey_even(v, 4, w2_inv, p, ctr), // 2k+2
            shipsey_odd(v, 4, p, ctr),          // 2k+3
            shipsey_even(v, 5, w2_inv, p, ctr), // 2k+4
            shipsey_odd(v, 5, p, ctr),          // 2k+5
        ]
    }
}

pub fn shipsey_eval_block(init: &Eds1DInit, k: u64, ctr: &mut FieldCounter) -> ShipseyBlock {
    let p = init.p;
    let mut v: ShipseyBlock = [
        neg_mod(init.w2, p),
        neg_mod(1, p),
        0,
        1,
        init.w2,
        init.w3,
        init.w4,
        init.w5,
    ];
    if k <= 1 {
        return v;
    }
    let msb = 63 - k.leading_zeros();
    for shift in (0..msb).rev() {
        let bit = ((k >> shift) & 1) == 1;
        v = shipsey_double_step(&v, bit, init.w2_inv, p, ctr);
    }
    v
}

pub fn shipsey_eval(init: &Eds1DInit, k: u64, ctr: &mut FieldCounter) -> u64 {
    if k == 0 {
        return 0;
    }
    shipsey_eval_block(init, k, ctr)[3]
}

// ============================================================================
// 6. Stange's 2D Elliptic Net over F_p and F_{p^2} (O(log k) Double-and-Add)
// ============================================================================

#[derive(Clone, Debug)]
pub struct StangeNetFp {
    pub curve: CurveFp,
    pub p_pt: PointFp,
    pub q_pt: PointFp,
    pub eds_p: Eds1DInit,
    pub w1_m1: u64,     // W(1, -1) = x_Q - x_P
    pub w2_1: u64,      // W(2, 1)  = x_P - x(P + Q)
    pub w2_m1: u64,     // W(2, -1) = (x(P - Q) - x_P) * (x_Q - x_P)^2
    pub w1_m1_inv: u64, // W(1, -1)^{-1}
    pub w2_m1_inv: u64, // W(2, -1)^{-1}
}

impl StangeNetFp {
    pub fn new(curve: CurveFp, p_pt: PointFp, q_pt: PointFp, ctr: &mut FieldCounter) -> Option<Self> {
        let p = curve.p;
        if p_pt.inf || q_pt.inf || p_pt.x == q_pt.x || p_pt.y == 0 || q_pt.y == 0 {
            return None;
        }
        let eds_p = Eds1DInit::from_point(curve, p_pt, ctr);
        let w1_m1 = sub_mod(q_pt.x, p_pt.x, p);
        let w1_m1_inv = inv_mod(w1_m1, p, ctr)?;
        let dy = sub_mod(q_pt.y, p_pt.y, p);
        let lam = mul_mod(dy, w1_m1_inv, p, ctr);
        let lam2 = sq_mod(lam, p, ctr);
        // x(P + Q) = lam^2 - x1 - x2; W(2,1) = x1 - x(P+Q) = 2*x1 + x2 - lam^2
        let two_x1_x2 = add_mod(add_mod(p_pt.x, p_pt.x, p), q_pt.x, p);
        let w2_1 = sub_mod(two_x1_x2, lam2, p);
        // W(2,-1) = (y1 + y2)^2 - (2*x1 + x2)*(x2 - x1)^2
        let y_sum = add_mod(p_pt.y, q_pt.y, p);
        let w1_m1_sq = sq_mod(w1_m1, p, ctr);
        let w2_m1 = sub_mod(sq_mod(y_sum, p, ctr), mul_mod(two_x1_x2, w1_m1_sq, p, ctr), p);
        let w2_m1_inv = inv_mod(w2_m1, p, ctr)?;
        Some(Self {
            curve,
            p_pt,
            q_pt,
            eds_p,
            w1_m1,
            w2_1,
            w2_m1,
            w1_m1_inv,
            w2_m1_inv,
        })
    }

    /// Stange O(log k) 2D block double-and-add returning (A(k), B(k))
    /// where A(k)[3] = W(k, 0), A(k)[4] = W(k+1, 0), B(k) = [W(k-1, 1), W(k, 1), W(k+1, 1)]
    pub fn eval_block_k(&self, k: u64, ctr: &mut FieldCounter) -> (ShipseyBlock, [u64; 3]) {
        let p = self.curve.p;
        let mut a: ShipseyBlock = [
            neg_mod(self.eds_p.w2, p),
            neg_mod(1, p),
            0,
            1,
            self.eds_p.w2,
            self.eds_p.w3,
            self.eds_p.w4,
            self.eds_p.w5,
        ];
        let mut b: [u64; 3] = [1, 1, self.w2_1];
        if k == 0 {
            return (
                [
                    neg_mod(self.eds_p.w3, p),
                    neg_mod(self.eds_p.w2, p),
                    neg_mod(1, p),
                    0,
                    1,
                    self.eds_p.w2,
                    self.eds_p.w3,
                    self.eds_p.w4,
                ],
                [neg_mod(self.w1_m1, p), 1, 1],
            );
        }
        if k == 1 {
            return (a, b);
        }
        let msb = 63 - k.leading_zeros();
        for shift in (0..msb).rev() {
            let bit = ((k >> shift) & 1) == 1;
            // Precompute shared squares/products from current A(i) and B(i)
            // a[1]=W(i-2,0), a[2]=W(i-1,0), a[3]=W(i,0), a[4]=W(i+1,0), a[5]=W(i+2,0), a[6]=W(i+3,0)
            // b[0]=W(i-1,1), b[1]=W(i,1), b[2]=W(i+1,1)
            let b_prod = mul_mod(b[2], b[0], p, ctr);
            let b1_sq = sq_mod(b[1], p, ctr);

            // W(2i, 1) = W(i+1,1)W(i-1,1)W(i,0)^2 - W(i+1,0)W(i-1,0)W(i,1)^2
            let w_2i_1 = sub_mod(
                mul_mod(b_prod, sq_mod(a[3], p, ctr), p, ctr),
                mul_mod(mul_mod(a[4], a[2], p, ctr), b1_sq, p, ctr),
                p,
            );
            // W(2i+1, 1) = W(1,-1)^{-1} * (W(i+2,0)W(i,0)W(i,1)^2 - W(i+1,1)W(i-1,1)W(i+1,0)^2)
            let w_2ip1_1 = mul_mod(
                self.w1_m1_inv,
                sub_mod(
                    mul_mod(mul_mod(a[5], a[3], p, ctr), b1_sq, p, ctr),
                    mul_mod(b_prod, sq_mod(a[4], p, ctr), p, ctr),
                    p,
                ),
                p,
                ctr,
            );
            let next_b = if !bit {
                // W(2i-1, 1) = W(i+1,1)W(i-1,1)W(i-1,0)^2 - W(i,0)W(i-2,0)W(i,1)^2
                let w_2im1_1 = sub_mod(
                    mul_mod(b_prod, sq_mod(a[2], p, ctr), p, ctr),
                    mul_mod(mul_mod(a[3], a[1], p, ctr), b1_sq, p, ctr),
                    p,
                );
                [w_2im1_1, w_2i_1, w_2ip1_1]
            } else {
                // W(2i+2, 1) = W(2,-1)^{-1} * (W(i+3,0)W(i+1,0)W(i,1)^2 - W(i+1,1)W(i-1,1)W(i+2,0)^2)
                let w_2ip2_1 = mul_mod(
                    self.w2_m1_inv,
                    sub_mod(
                        mul_mod(mul_mod(a[6], a[4], p, ctr), b1_sq, p, ctr),
                        mul_mod(b_prod, sq_mod(a[5], p, ctr), p, ctr),
                        p,
                    ),
                    p,
                    ctr,
                );
                [w_2i_1, w_2ip1_1, w_2ip2_1]
            };
            a = shipsey_double_step(&a, bit, self.eds_p.w2_inv, p, ctr);
            b = next_b;
        }
        (a, b)
    }

    /// Evaluate W_{P, Q}(a, 1) for ANY signed a in Z (including negative a!) in O(log |a|)
    pub fn eval_row1_signed(&self, a: i64, ctr: &mut FieldCounter) -> Option<u64> {
        if a >= 0 {
            Some(self.eval_block_k(a as u64, ctr).1[1])
        } else {
            let m = (-a) as u64;
            let p = self.curve.p;
            let neg_q = self.curve.neg(self.q_pt);
            let net_neg = StangeNetFp::new(self.curve, self.p_pt, neg_q, ctr)?;
            let val = net_neg.eval_block_k(m, ctr).1[1];
            let scale = pow_mod(neg_mod(self.w1_m1, p), m, p, ctr);
            Some(mul_mod(scale, val, p, ctr))
        }
    }

    /// Evaluate W_{P, Q}(a, b) for arbitrary a in Z and small b >= 0 via triangle from rows 0 and 1
    pub fn eval_arbitrary_small_b(&self, a: i64, b: usize, ctr: &mut FieldCounter) -> Option<u64> {
        let p = self.curve.p;
        if b == 0 {
            return if a >= 0 {
                Some(shipsey_eval(&self.eds_p, a as u64, ctr))
            } else {
                Some(neg_mod(shipsey_eval(&self.eds_p, (-a) as u64, ctr), p))
            };
        }
        if b == 1 {
            return self.eval_row1_signed(a, ctr);
        }
        // Build triangle rows r = 0..=b over horizontal span [a - b .. a + b]
        let span = 2 * b + 1;
        let a_min = a - (b as i64);
        let mut rows = vec![vec![0u64; span]; b + 1];
        let neg_q = self.curve.neg(self.q_pt);
        let net_neg = StangeNetFp::new(self.curve, self.p_pt, neg_q, ctr);
        let neg_w1_m1 = neg_mod(self.w1_m1, p);

        let (r0_slice, rest) = rows.split_at_mut(1);
        for (idx, (r0_cell, r1_cell)) in r0_slice[0]
            .iter_mut()
            .zip(rest[0].iter_mut())
            .enumerate()
            .take(span)
        {
            let x = a_min + idx as i64;
            *r0_cell = if x >= 0 {
                shipsey_eval(&self.eds_p, x as u64, ctr)
            } else {
                neg_mod(shipsey_eval(&self.eds_p, (-x) as u64, ctr), p)
            };
            *r1_cell = if x >= 0 {
                self.eval_block_k(x as u64, ctr).1[1]
            } else {
                let m = (-x) as u64;
                let nn = net_neg.as_ref()?;
                let val = nn.eval_block_k(m, ctr).1[1];
                mul_mod(pow_mod(neg_w1_m1, m, p, ctr), val, p, ctr)
            };
        }

        for r in 2..=b {
            let margin = r - 1;
            for idx in margin..(span - margin) {
                let den = rows[r - 2][idx];
                if den != 0 {
                    let num = add_mod(
                        mul_mod(rows[r - 1][idx + 1], rows[r - 1][idx - 1], p, ctr),
                        mul_mod(self.w1_m1, sq_mod(rows[r - 1][idx], p, ctr), p, ctr),
                        p,
                    );
                    rows[r][idx] = mul_mod(num, inv_mod(den, p, ctr)?, p, ctr);
                } else {
                    // Fallback: compute via curve addition when intermediate row hit a zero!
                    // Using 2D net identity with q = (1, 1), r_vec = (1, 0):
                    // W(x, r) W(x-2, r-2) = W(x-1, r-1)^2 * W(2, 1) - ... simpler: use q = (1, 1)
                    // Wait: p=(x-1,r-1), q=(1,1), r_vec=(1,0):
                    // W(x,r)W(x-2,r-2)W(1,0)^2 + W(2,1)W(0,1)W(x-1,r-1)^2 + W(x,r-1)W(2-x,1-r)W(1,1)^2 = 0
                    // => W(x,r) W(x-2,r-2) = W(x,r-1)W(x-2,r-1) - W(2,1)*W(x-1,r-1)^2
                    if idx >= 2 && rows[r - 2][idx - 2] != 0 {
                        let num = sub_mod(
                            mul_mod(rows[r - 1][idx], rows[r - 1][idx - 2], p, ctr),
                            mul_mod(self.w2_1, sq_mod(rows[r - 1][idx - 1], p, ctr), p, ctr),
                            p,
                        );
                        rows[r][idx] = mul_mod(num, inv_mod(rows[r - 2][idx - 2], p, ctr)?, p, ctr);
                    } else if idx + 2 < span && rows[r - 2][idx + 2] != 0 {
                        // Mirror with q = (-1, 1), r_vec = (1, 0):
                        // p=(x+1,r-1), q=(-1,1), r_vec=(1,0):
                        // W(x,r)W(x+2,r-2) + W(0,1)W(-2,1)W(x+1,r-1)^2 + W(x+2,r-1)W(-x,1-r)W(-1,1)^2 = 0
                        // W(-2,1) = -W(2,-1), W(-1,1) = -W(1,-1)
                        let t1 = mul_mod(
                            mul_mod(rows[r - 1][idx + 2], rows[r - 1][idx], p, ctr),
                            sq_mod(self.w1_m1, p, ctr),
                            p,
                            ctr,
                        );
                        let t2 = mul_mod(self.w2_m1, sq_mod(rows[r - 1][idx + 1], p, ctr), p, ctr);
                        let num = add_mod(t1, t2, p);
                        rows[r][idx] = mul_mod(num, inv_mod(rows[r - 2][idx + 2], p, ctr)?, p, ctr);
                    } else {
                        return None;
                    }
                }
            }
        }
        Some(rows[b][b])
    }

    /// Build full 2D grid W(a, b) for a in [-bound..=bound], b in [-bound..=bound]
    pub fn build_grid(&self, bound: usize) -> Option<Vec<Vec<u64>>> {
        let mut ctr = FieldCounter::default();
        let p = self.curve.p;
        let pad = 2 * bound + 2;
        let dim = 2 * pad + 1;
        let mut grid = vec![vec![0u64; dim]; dim];
        let to_idx = |v: i64| -> usize { (v + pad as i64) as usize };

        let neg_q = self.curve.neg(self.q_pt);
        let net_neg = StangeNetFp::new(self.curve, self.p_pt, neg_q, &mut ctr)?;
        let neg_w1_m1 = neg_mod(self.w1_m1, p);

        // Fill row b = 0 and row b = 1 across full padded horizontal span [-pad..=pad]
        for a in -(pad as i64)..=(pad as i64) {
            let ai = to_idx(a);
            let w0 = if a >= 0 {
                shipsey_eval(&self.eds_p, a as u64, &mut ctr)
            } else {
                neg_mod(shipsey_eval(&self.eds_p, (-a) as u64, &mut ctr), p)
            };
            grid[to_idx(0)][ai] = w0;

            let w1 = if a >= 0 {
                self.eval_block_k(a as u64, &mut ctr).1[1]
            } else {
                let m = (-a) as u64;
                let val = net_neg.eval_block_k(m, &mut ctr).1[1];
                mul_mod(pow_mod(neg_w1_m1, m, p, &mut ctr), val, p, &mut ctr)
            };
            grid[to_idx(1)][ai] = w1;
            grid[to_idx(-1)][to_idx(-a)] = neg_mod(w1, p);
        }

        // Fill column a = 0 via 1D EDS of Q
        let eds_q = Eds1DInit::from_point(self.curve, self.q_pt, &mut ctr);
        for b in 1..=(bound as i64) {
            let wb = shipsey_eval(&eds_q, b as u64, &mut ctr);
            grid[to_idx(b)][to_idx(0)] = wb;
            grid[to_idx(-b)][to_idx(0)] = neg_mod(wb, p);
        }

        // Fill rows b = 2..=bound inside exact causal pyramid |a| <= pad - b
        for b in 2..=(bound as i64) {
            let bi = to_idx(b);
            let bm1 = to_idx(b - 1);
            let bm2 = to_idx(b - 2);
            let a_lim = (pad as i64) - b;
            for a in -a_lim..=a_lim {
                if a == 0 {
                    continue;
                }
                let ai = to_idx(a);
                let den = grid[bm2][ai];
                let val = if den != 0 {
                    let num = add_mod(
                        mul_mod(grid[bm1][ai + 1], grid[bm1][ai - 1], p, &mut ctr),
                        mul_mod(self.w1_m1, sq_mod(grid[bm1][ai], p, &mut ctr), p, &mut ctr),
                        p,
                    );
                    mul_mod(num, inv_mod(den, p, &mut ctr)?, p, &mut ctr)
                } else if a - 2 >= -(a_lim + 1) && grid[bm2][ai - 2] != 0 {
                    let num = sub_mod(
                        mul_mod(grid[bm1][ai], grid[bm1][ai - 2], p, &mut ctr),
                        mul_mod(self.w2_1, sq_mod(grid[bm1][ai - 1], p, &mut ctr), p, &mut ctr),
                        p,
                    );
                    mul_mod(num, inv_mod(grid[bm2][ai - 2], p, &mut ctr)?, p, &mut ctr)
                } else if a + 2 <= (a_lim + 1) && grid[bm2][ai + 2] != 0 {
                    let t1 = mul_mod(
                        mul_mod(grid[bm1][ai + 2], grid[bm1][ai], p, &mut ctr),
                        sq_mod(self.w1_m1, p, &mut ctr),
                        p,
                        &mut ctr,
                    );
                    let t2 = mul_mod(self.w2_m1, sq_mod(grid[bm1][ai + 1], p, &mut ctr), p, &mut ctr);
                    mul_mod(add_mod(t1, t2, p), inv_mod(grid[bm2][ai + 2], p, &mut ctr)?, p, &mut ctr)
                } else {
                    return None;
                };
                grid[bi][ai] = val;
                grid[to_idx(-b)][to_idx(-a)] = neg_mod(val, p);
            }
        }

        // Crop to [-bound..=bound] x [-bound..=bound]
        let out_dim = 2 * bound + 1;
        let off = pad - bound;
        let mut out = vec![vec![0u64; out_dim]; out_dim];
        for r in 0..out_dim {
            for c in 0..out_dim {
                out[r][c] = grid[r + off][c + off];
            }
        }
        Some(out)
    }
}

// Stange 2D Elliptic Net over F_{p^2} for Net-Only Tate Pairing (ZERO Miller line functions!)
#[derive(Clone, Debug)]
pub struct StangeNetFp2 {
    pub curve: CurveFp,
    pub w2: Fp2,
    pub w3: Fp2,
    pub w4: Fp2,
    pub w5: Fp2,
    pub w2_inv: Fp2,
    pub w1_m1: Fp2,
    pub w2_1: Fp2,
    pub w2_m1: Fp2,
    pub w1_m1_inv: Fp2,
    pub w2_m1_inv: Fp2,
}

impl StangeNetFp2 {
    pub fn new(curve: CurveFp, p_pt: PointFp2, q_pt: PointFp2, ctr: &mut FieldCounter) -> Option<Self> {
        let p = curve.p;
        if p_pt.inf || q_pt.inf || p_pt.x == q_pt.x || p_pt.y.is_zero() || q_pt.y.is_zero() {
            return None;
        }
        let x = p_pt.x;
        let y = p_pt.y;
        let a = Fp2::from_fp(curve.a);
        let b = Fp2::from_fp(curve.b);

        let x2 = x.sq(p, ctr);
        let x3 = x2.mul(x, p, ctr);
        let x4 = x2.sq(p, ctr);
        let x6 = x4.mul(x2, p, ctr);
        let a2 = a.sq(p, ctr);
        let a3 = a2.mul(a, p, ctr);
        let b2 = b.sq(p, ctr);

        let w2 = y.add(y, p);
        let w2_inv = w2.inv(p, ctr)?;
        let w2_sq = w2.sq(p, ctr);

        let w3 = Fp2::from_fp(3)
            .mul(x4, p, ctr)
            .add(Fp2::from_fp(6).mul(a, p, ctr).mul(x2, p, ctr), p)
            .add(Fp2::from_fp(12).mul(b, p, ctr).mul(x, p, ctr), p)
            .sub(a2, p);

        let u1 = x6;
        let u2 = Fp2::from_fp(5).mul(a, p, ctr).mul(x4, p, ctr);
        let u3 = Fp2::from_fp(20).mul(b, p, ctr).mul(x3, p, ctr);
        let u4 = Fp2::from_fp(5).mul(a2, p, ctr).mul(x2, p, ctr);
        let u5 = Fp2::from_fp(4).mul(a.mul(b, p, ctr), p, ctr).mul(x, p, ctr);
        let u6 = Fp2::from_fp(8).mul(b2, p, ctr);
        let inner = u1.add(u2, p).add(u3, p).sub(u4.add(u5, p).add(u6, p).add(a3, p), p);
        let w4 = w2.add(w2, p).mul(inner, p, ctr);

        let w5 = w4
            .mul(w2_sq.mul(w2, p, ctr), p, ctr)
            .sub(w3.sq(p, ctr).mul(w3, p, ctr), p);

        let w1_m1 = q_pt.x.sub(p_pt.x, p);
        let w1_m1_inv = w1_m1.inv(p, ctr)?;
        let lam = q_pt.y.sub(p_pt.y, p).mul(w1_m1_inv, p, ctr);
        let two_x1_x2 = p_pt.x.add(p_pt.x, p).add(q_pt.x, p);
        let w2_1 = two_x1_x2.sub(lam.sq(p, ctr), p);
        let y_sum = p_pt.y.add(q_pt.y, p);
        let w2_m1 = y_sum.sq(p, ctr).sub(two_x1_x2.mul(w1_m1.sq(p, ctr), p, ctr), p);
        let w2_m1_inv = w2_m1.inv(p, ctr)?;

        Some(Self {
            curve,
            w2,
            w3,
            w4,
            w5,
            w2_inv,
            w1_m1,
            w2_1,
            w2_m1,
            w1_m1_inv,
            w2_m1_inv,
        })
    }

    fn odd_fp2(v: &[Fp2; 8], slot: usize, p: u64, ctr: &mut FieldCounter) -> Fp2 {
        let wi = v[slot];
        let wi1 = v[slot + 1];
        let t1 = v[slot + 2].mul(wi.sq(p, ctr).mul(wi, p, ctr), p, ctr);
        let t2 = v[slot - 1].mul(wi1.sq(p, ctr).mul(wi1, p, ctr), p, ctr);
        t1.sub(t2, p)
    }

    fn even_fp2(v: &[Fp2; 8], slot: usize, w2_inv: Fp2, p: u64, ctr: &mut FieldCounter) -> Fp2 {
        let t1 = v[slot + 2].mul(v[slot - 1].sq(p, ctr), p, ctr);
        let t2 = v[slot - 2].mul(v[slot + 1].sq(p, ctr), p, ctr);
        v[slot].mul(t1.sub(t2, p), p, ctr).mul(w2_inv, p, ctr)
    }

    pub fn eval_block_k(&self, k: u64, ctr: &mut FieldCounter) -> ([Fp2; 8], [Fp2; 3]) {
        let p = self.curve.p;
        let mut a: [Fp2; 8] = [
            self.w2.neg(p),
            Fp2::ONE.neg(p),
            Fp2::ZERO,
            Fp2::ONE,
            self.w2,
            self.w3,
            self.w4,
            self.w5,
        ];
        let mut b: [Fp2; 3] = [Fp2::ONE, Fp2::ONE, self.w2_1];
        if k <= 1 {
            return (a, b);
        }
        let msb = 63 - k.leading_zeros();
        for shift in (0..msb).rev() {
            let bit = ((k >> shift) & 1) == 1;
            let b_prod = b[2].mul(b[0], p, ctr);
            let b1_sq = b[1].sq(p, ctr);

            let w_2i_1 = b_prod
                .mul(a[3].sq(p, ctr), p, ctr)
                .sub(a[4].mul(a[2], p, ctr).mul(b1_sq, p, ctr), p);
            let w_2ip1_1 = self.w1_m1_inv.mul(
                a[5].mul(a[3], p, ctr)
                    .mul(b1_sq, p, ctr)
                    .sub(b_prod.mul(a[4].sq(p, ctr), p, ctr), p),
                p,
                ctr,
            );
            let next_b = if !bit {
                let w_2im1_1 = b_prod
                    .mul(a[2].sq(p, ctr), p, ctr)
                    .sub(a[3].mul(a[1], p, ctr).mul(b1_sq, p, ctr), p);
                [w_2im1_1, w_2i_1, w_2ip1_1]
            } else {
                let w_2ip2_1 = self.w2_m1_inv.mul(
                    a[6].mul(a[4], p, ctr)
                        .mul(b1_sq, p, ctr)
                        .sub(b_prod.mul(a[5].sq(p, ctr), p, ctr), p),
                    p,
                    ctr,
                );
                [w_2i_1, w_2ip1_1, w_2ip2_1]
            };

            let next_a = if !bit {
                [
                    Self::odd_fp2(&a, 1, p, ctr),
                    Self::even_fp2(&a, 2, self.w2_inv, p, ctr),
                    Self::odd_fp2(&a, 2, p, ctr),
                    Self::even_fp2(&a, 3, self.w2_inv, p, ctr),
                    Self::odd_fp2(&a, 3, p, ctr),
                    Self::even_fp2(&a, 4, self.w2_inv, p, ctr),
                    Self::odd_fp2(&a, 4, p, ctr),
                    Self::even_fp2(&a, 5, self.w2_inv, p, ctr),
                ]
            } else {
                [
                    Self::even_fp2(&a, 2, self.w2_inv, p, ctr),
                    Self::odd_fp2(&a, 2, p, ctr),
                    Self::even_fp2(&a, 3, self.w2_inv, p, ctr),
                    Self::odd_fp2(&a, 3, p, ctr),
                    Self::even_fp2(&a, 4, self.w2_inv, p, ctr),
                    Self::odd_fp2(&a, 4, p, ctr),
                    Self::even_fp2(&a, 5, self.w2_inv, p, ctr),
                    Self::odd_fp2(&a, 5, p, ctr),
                ]
            };
            a = next_a;
            b = next_b;
        }
        (a, b)
    }

    /// Net-only reduced Tate pairing e_N(P, Q) = (W(N+1, 1) / W(N+1, 0))^((p^2 - 1) / N)
    pub fn tate_pairing(
        curve: CurveFp,
        p_pt: PointFp2,
        q_pt: PointFp2,
        n: u64,
        ctr: &mut FieldCounter,
    ) -> Option<Fp2> {
        let net = Self::new(curve, p_pt, q_pt, ctr)?;
        let (a_blk, b_blk) = net.eval_block_k(n, ctr);
        // a_blk[3] == W(N, 0) == 0; a_blk[4] == W(N+1, 0); b_blk[2] == W(N+1, 1)
        let w_np1_0 = a_blk[4];
        let w_np1_1 = b_blk[2];
        let raw = w_np1_1.mul(w_np1_0.inv(curve.p, ctr)?, curve.p, ctr);
        let p_u128 = curve.p as u128;
        let exp = (p_u128 * p_u128 - 1) / (n as u128);
        Some(raw.pow_u128(exp, curve.p, ctr))
    }
}

/// Solve alpha^k = beta in mu_N subset F_{p^2}^* via BSGS
pub fn fp2_bsgs_dlog(alpha: Fp2, beta: Fp2, n: u64, p: u64, ctr: &mut FieldCounter) -> Option<u64> {
    let m = ceil_sqrt_u64(n);
    let mut baby: HashMap<Fp2, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = Fp2::ONE;
    for j in 0..m {
        baby.insert(cur, j);
        cur = cur.mul(alpha, p, ctr);
    }
    let alpha_m_inv = alpha.pow_u128(m as u128, p, ctr).inv(p, ctr)?;
    let mut gamma = beta;
    for i in 0..=m {
        if let Some(&j) = baby.get(&gamma) {
            let k = (i * m + j) % n;
            return Some(k);
        }
        gamma = gamma.mul(alpha_m_inv, p, ctr);
    }
    None
}

#[derive(Clone, Debug)]
pub struct MovSolveResult {
    pub k_rec: u64,
    pub verified: bool,
    pub pairing_fmul: u64,
    pub pairing_finv: u64,
    pub total_fmul: u64,
    pub total_finv: u64,
    pub total_ops30: u64,
    pub wall_ns: u64,
    pub peak_bytes: usize,
}

pub fn stange_net_k2_mov_solve(
    curve: CurveFp,
    p_pt: PointFp,
    q_pt: PointFp,
) -> Option<MovSolveResult> {
    let t0 = Instant::now();
    let n = curve.order;
    let mut pair_ctr = FieldCounter::default();
    let phi_p = curve.distortion_phi(p_pt);
    let alpha = StangeNetFp2::tate_pairing(curve, PointFp2::from_fp(p_pt), phi_p, n, &mut pair_ctr)?;
    let beta = StangeNetFp2::tate_pairing(curve, PointFp2::from_fp(q_pt), phi_p, n, &mut pair_ctr)?;

    let mut dlog_ctr = FieldCounter::default();
    let k_rec = fp2_bsgs_dlog(alpha, beta, n, curve.p, &mut dlog_ctr)?;
    let wall_ns = t0.elapsed().as_nanos() as u64;

    let mut ver_ctr = FieldCounter::default();
    let verified = curve.scalar_mul(k_rec, p_pt, &mut ver_ctr) == q_pt;
    let m = ceil_sqrt_u64(n) as usize;
    let total_fmul = pair_ctr.fmul + dlog_ctr.fmul;
    let total_finv = pair_ctr.finv + dlog_ctr.finv;
    Some(MovSolveResult {
        k_rec,
        verified,
        pairing_fmul: pair_ctr.fmul,
        pairing_finv: pair_ctr.finv,
        total_fmul,
        total_finv,
        total_ops30: total_fmul + 30 * total_finv,
        wall_ns,
        peak_bytes: m * 32,
    })
}

// ============================================================================
// 7. Exact F_p Berlekamp-Massey & Hankel Matrix Rank
// ============================================================================

/// Exact Berlekamp-Massey algorithm over F_p returning minimal LFSR length L
pub fn berlekamp_massey_fp(seq: &[u64], p: u64) -> usize {
    let n = seq.len();
    let mut c = vec![0u64; n + 1];
    let mut b = vec![0u64; n + 1];
    c[0] = 1;
    b[0] = 1;
    let mut l = 0usize;
    let mut m = 1usize;
    let mut bb = 1u64;

    for i in 0..n {
        let mut d = seq[i] % p;
        for j in 1..=l {
            d = add_mod(d, mul_mod_raw(c[j], seq[i - j], p), p);
        }
        if d == 0 {
            m += 1;
        } else {
            let t = c.clone();
            let coef = mul_mod_raw(d, inv_mod_raw(bb, p).unwrap(), p);
            for j in 0..=(n - m) {
                if b[j] != 0 {
                    c[j + m] = sub_mod(c[j + m], mul_mod_raw(coef, b[j], p), p);
                }
            }
            if 2 * l <= i {
                l = i + 1 - l;
                b = t;
                bb = d;
                m = 1;
            } else {
                m += 1;
            }
        }
    }
    l
}

/// Exact Gaussian elimination rank over F_p of the m x m Hankel matrix H_{i,j} = seq[i+j]
pub fn hankel_rank_fp(seq: &[u64], m: usize, p: u64) -> usize {
    debug_assert!(seq.len() >= 2 * m - 1);
    let mut mat = vec![vec![0u64; m]; m];
    for i in 0..m {
        for j in 0..m {
            mat[i][j] = seq[i + j] % p;
        }
    }
    let mut rank = 0usize;
    for col in 0..m {
        let mut pivot = None;
        for (r, row) in mat.iter().enumerate().skip(rank) {
            if row[col] != 0 {
                pivot = Some(r);
                break;
            }
        }
        let piv_r = match pivot {
            Some(r) => r,
            None => continue,
        };
        mat.swap(rank, piv_r);
        let inv_p = inv_mod_raw(mat[rank][col], p).unwrap();
        for cell in mat[rank].iter_mut().skip(col) {
            *cell = mul_mod_raw(*cell, inv_p, p);
        }
        let piv_row = mat[rank].clone();
        for row in mat.iter_mut().skip(rank + 1) {
            let f = row[col];
            if f != 0 {
                for (cell, &pv) in row[col..].iter_mut().zip(piv_row[col..].iter()) {
                    let sub_v = mul_mod_raw(f, pv, p);
                    *cell = sub_mod(*cell, sub_v, p);
                }
            }
        }
        rank += 1;
    }
    rank
}

// ============================================================================
// 8. Statistical Leakage Metrics (AUC, Pearson corr, Bias-Corrected MI, Z)
// ============================================================================

#[derive(Clone, Debug)]
pub struct LeakageMetric {
    pub feature: String,
    pub target: String,
    pub n: usize,
    pub corr: f64,
    pub auc: f64,
    pub z_auc: f64,
    pub mi_bc_bits: f64,
}

pub fn compute_leakage_metric(
    feature: &str,
    target: &str,
    xs: &[f64],
    ys: &[u8],
) -> LeakageMetric {
    let n = xs.len();
    debug_assert_eq!(n, ys.len());
    let nf = n as f64;

    // Pearson correlation
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().map(|&v| v as f64).sum::<f64>() / nf;
    let mut num = 0.0;
    let mut vx = 0.0;
    let mut vy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y as f64 - my;
        num += dx * dy;
        vx += dx * dx;
        vy += dy * dy;
    }
    let corr = if vx > 0.0 && vy > 0.0 {
        num / (vx * vy).sqrt()
    } else {
        0.0
    };

    // ROC AUC via average-rank Mann-Whitney U
    let mut order: Vec<(f64, u8)> = xs.iter().copied().zip(ys.iter().copied()).collect();
    order.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut n0 = 0usize;
    let mut n1 = 0usize;
    let mut rank_sum_1 = 0.0;
    let mut i = 0usize;
    while i < n {
        let mut j = i + 1;
        while j < n && order[j].0 == order[i].0 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) + j) as f64;
        for item in &order[i..j] {
            if item.1 == 1 {
                n1 += 1;
                rank_sum_1 += avg_rank;
            } else {
                n0 += 1;
            }
        }
        i = j;
    }
    let (auc, z_auc) = if n0 > 0 && n1 > 0 {
        let u1 = rank_sum_1 - (n1 as f64 * (n1 as f64 + 1.0)) / 2.0;
        let auc_val = u1 / (n0 as f64 * n1 as f64);
        let se = ((n0 as f64 + n1 as f64 + 1.0) / (12.0 * n0 as f64 * n1 as f64)).sqrt();
        (auc_val, (auc_val - 0.5) / se)
    } else {
        (0.5, 0.0)
    };

    // Miller-Madow bias-corrected MI using 8-bin quantile discretization
    let bins = 8usize;
    let mut counts = [[0usize; 2]; 8];
    let mut x_tot = [0usize; 8];
    let mut y_tot = [0usize; 2];
    for (rank, &(_, y)) in order.iter().enumerate() {
        let b = (rank * bins) / n;
        let yi = (y & 1) as usize;
        counts[b][yi] += 1;
        x_tot[b] += 1;
        y_tot[yi] += 1;
    }
    let mut mi_raw = 0.0;
    let mut active_x = 0usize;
    for b in 0..bins {
        if x_tot[b] > 0 {
            active_x += 1;
        }
        for yi in 0..2 {
            let c = counts[b][yi];
            if c > 0 {
                let pxy = c as f64 / nf;
                let px = x_tot[b] as f64 / nf;
                let py = y_tot[yi] as f64 / nf;
                mi_raw += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    let active_y = y_tot.iter().filter(|&&c| c > 0).count();
    let mm_bias = if active_x > 0 && active_y > 0 {
        ((active_x - 1) * (active_y - 1)) as f64 / (2.0 * nf * std::f64::consts::LN_2)
    } else {
        0.0
    };
    let mi_bc_bits = (mi_raw - mm_bias).max(0.0);

    LeakageMetric {
        feature: feature.to_string(),
        target: target.to_string(),
        n,
        corr,
        auc,
        z_auc,
        mi_bc_bits,
    }
}

// ============================================================================
// 9. Cold Prime-Field E2E ECDLP Solvers
// ============================================================================

#[derive(Clone, Debug)]
pub struct EcdlpSolveResult {
    pub k_rec: u64,
    pub verified: bool,
    pub steps: u64,
    pub fmul: u64,
    pub finv: u64,
    pub ops30: u64,
    pub wall_ns: u64,
    pub peak_bytes: usize,
    pub restarts: u64,
}

/// Matched cold <-1>-equivalence-class Pollard rho (W = 16, Brent cycle detection, O(1) RAM)
pub fn solve_pollard_rho_neg_w16(
    curve: CurveFp,
    g: PointFp,
    q: PointFp,
    seed: u64,
) -> EcdlpSolveResult {
    let t0 = Instant::now();
    let n = curve.order;
    let p = curve.p;
    let half_p = p / 2;
    let mut ctr = FieldCounter::default();
    let mut rng = SplitMix64::new(seed);

    const W: usize = 16;
    let canon = |pt: PointFp, a: u64, b: u64| -> (PointFp, u64, u64) {
        if !pt.inf && pt.y > half_p {
            (
                PointFp::new(pt.x, neg_mod(pt.y, p)),
                neg_mod(a, n),
                neg_mod(b, n),
            )
        } else {
            (pt, a, b)
        }
    };

    let bucket = |x: u64| -> usize {
        ((x.wrapping_mul(0x9e37_79b9_7f4a_7c15)) >> 60) as usize & (W - 1)
    };

    let mut total_steps = 0u64;
    let mut restarts = 0u64;
    let peak_bytes = W * 40 + 128; // 16 step entries + Brent state = 768 bytes (< 2 KiB)

    let bits = (64 - n.leading_zeros()) as usize;
    // Precompute [2^t]G and [2^t]Q once (2*bits doublings)
    let mut pow2_g = Vec::with_capacity(bits);
    let mut pow2_q = Vec::with_capacity(bits);
    let mut pow2_e = Vec::with_capacity(bits);
    let mut cg = g;
    let mut cq = q;
    let mut ce = 1u64;
    for _ in 0..bits {
        pow2_g.push(cg);
        pow2_q.push(cq);
        pow2_e.push(ce);
        cg = curve.add(cg, cg, &mut ctr);
        cq = curve.add(cq, cq, &mut ctr);
        ce = add_mod(ce, ce, n);
    }

    loop {
        // Precompute W = 16 Teske adding steps using 3-sparse random bit combinations of [2^t]G and [2^t]Q
        let mut step_pts = [PointFp::INF; W];
        let mut step_a = [0u64; W];
        let mut step_b = [0u64; W];
        let mut used_pairs = [(0usize, 0usize); W];
        for j in 0..W {
            // Pick 16 distinct (t1, t2) bit-index pairs for G and Q (1 EC add per step, zero duplicate buckets)
            let (t1, t2) = loop {
                let c1 = (rng.next_u64() as usize) % bits;
                let c2 = (rng.next_u64() as usize) % bits;
                if !used_pairs[..j].contains(&(c1, c2)) {
                    break (c1, c2);
                }
            };
            used_pairs[j] = (t1, t2);
            let mut sp = curve.add(pow2_g[t1], pow2_q[t2], &mut ctr);
            let mut sa = pow2_e[t1];
            let mut sb = pow2_e[t2];
            if sp.inf {
                sp = g;
                sa = 1;
                sb = 0;
            }
            step_pts[j] = sp;
            step_a[j] = sa;
            step_b[j] = sb;
        }

        // Deterministic <-1>-class step with full 2-cycle escape (zero 2-cycle traps)
        let step_fn = |pt: PointFp, a: u64, b: u64, ctr: &mut FieldCounter| -> (PointFp, u64, u64) {
            let h0 = bucket(pt.x);
            for delta in 0..W {
                let h = (h0 + delta) & (W - 1);
                let np = curve.add(pt, step_pts[h], ctr);
                let na = add_mod(a, step_a[h], n);
                let nb = add_mod(b, step_b[h], n);
                let (cp, ca, cb) = canon(np, na, nb);
                if cp.inf || np.y <= half_p || bucket(cp.x) != h {
                    return (cp, ca, cb);
                }
            }
            // Fallback doubling step
            let dp = curve.add(pt, pt, ctr);
            canon(dp, add_mod(a, a, n), add_mod(b, b, n))
        };

        let s1 = (rng.next_u64() as usize) % bits;
        let s2 = (rng.next_u64() as usize) % bits;
        let init_a = pow2_e[s1];
        let init_b = pow2_e[s2];
        let p0 = curve.add(pow2_g[s1], pow2_q[s2], &mut ctr);
        let (mut tort_p, mut tort_a, mut tort_b) = canon(p0, init_a, init_b);
        let (mut hare_p, mut hare_a, mut hare_b) = step_fn(tort_p, tort_a, tort_b, &mut ctr);
        total_steps += 1;

        let mut power = 1u64;
        let mut lam = 1u64;
        let max_walk = (24 * ceil_sqrt_u64(n)).max(256);
        let mut walk_steps = 1u64;

        while tort_p.x != hare_p.x && walk_steps < max_walk {
            if power == lam {
                tort_p = hare_p;
                tort_a = hare_a;
                tort_b = hare_b;
                power <<= 1;
                lam = 0;
            }
            let next = step_fn(hare_p, hare_a, hare_b, &mut ctr);
            hare_p = next.0;
            hare_a = next.1;
            hare_b = next.2;
            lam += 1;
            walk_steps += 1;
            total_steps += 1;
        }

        if tort_p.x == hare_p.x && !tort_p.inf && !hare_p.inf {
            for sign_neg in [false, true] {
                let (ha, hb) = if sign_neg {
                    (neg_mod(hare_a, n), neg_mod(hare_b, n))
                } else {
                    (hare_a, hare_b)
                };
                let db = sub_mod(hb, tort_b, n);
                if db != 0 {
                    let da = sub_mod(tort_a, ha, n);
                    let k_cand = mul_mod_raw(da, inv_mod_raw(db, n).unwrap(), n);
                    let mut vctr = FieldCounter::default();
                    if curve.scalar_mul(k_cand, g, &mut vctr) == q {
                        let wall_ns = t0.elapsed().as_nanos() as u64;
                        return EcdlpSolveResult {
                            k_rec: k_cand,
                            verified: true,
                            steps: total_steps,
                            fmul: ctr.fmul,
                            finv: ctr.finv,
                            ops30: ctr.ops30(),
                            wall_ns,
                            peak_bytes,
                            restarts,
                        };
                    }
                }
            }
        }
        restarts += 1;
    }
}

/// Sequential 2D Elliptic Net Zero-Scan Solver: scan W_{P, Q}(-a, 1) == 0 via Somos-4 recurrence (Omega(N))
pub fn solve_eds_zero_scan(curve: CurveFp, g: PointFp, q: PointFp) -> EcdlpSolveResult {
    let t0 = Instant::now();
    let p = curve.p;
    let n = curve.order;
    let mut ctr = FieldCounter::default();

    // Check small k in {1, 2, N-1} directly (where Stange net setup degenerates if Q == +-P or Q == 2P)
    if q == g {
        return EcdlpSolveResult {
            k_rec: 1,
            verified: true,
            steps: 1,
            fmul: ctr.fmul,
            finv: ctr.finv,
            ops30: ctr.ops30(),
            wall_ns: t0.elapsed().as_nanos() as u64,
            peak_bytes: 64,
            restarts: 0,
        };
    }
    if q == curve.neg(g) {
        return EcdlpSolveResult {
            k_rec: n - 1,
            verified: true,
            steps: 1,
            fmul: ctr.fmul,
            finv: ctr.finv,
            ops30: ctr.ops30(),
            wall_ns: t0.elapsed().as_nanos() as u64,
            peak_bytes: 64,
            restarts: 0,
        };
    }
    let g2 = curve.add(g, g, &mut ctr);
    if q == g2 {
        return EcdlpSolveResult {
            k_rec: 2,
            verified: true,
            steps: 2,
            fmul: ctr.fmul,
            finv: ctr.finv,
            ops30: ctr.ops30(),
            wall_ns: t0.elapsed().as_nanos() as u64,
            peak_bytes: 64,
            restarts: 0,
        };
    }

    // Use net on (P = G, Q_neg = -Q), so W_{G, -Q}(a, 1) == 0 <=> [a]G - Q == O <=> k = a!
    let neg_q = curve.neg(q);
    let net = StangeNetFp::new(curve, g, neg_q, &mut ctr).expect("valid Stange net for zero scan");
    let w2_sq = net.eds_p.w2_sq;
    let w3 = net.eds_p.w3;

    // Initial values U_a = W_{G, -Q}(a, 1) for a = -1, 0, 1, 2, 3
    let u_m1 = neg_mod(net.w1_m1, p);
    let u_0 = 1u64;
    let u_1 = 1u64;
    let u_2 = net.w2_1;
    // U_3 = W(1,-1)^{-1} * (W(3,0) - W(2,1) * W(2,0)^2)
    let u_3 = mul_mod(
        net.w1_m1_inv,
        sub_mod(w3, mul_mod(u_2, w2_sq, p, &mut ctr), p),
        p,
        &mut ctr,
    );

    if u_2 == 0 {
        let mut vctr = FieldCounter::default();
        return EcdlpSolveResult {
            k_rec: 2,
            verified: curve.scalar_mul(2, g, &mut vctr) == q,
            steps: 2,
            fmul: ctr.fmul,
            finv: ctr.finv,
            ops30: ctr.ops30(),
            wall_ns: t0.elapsed().as_nanos() as u64,
            peak_bytes: 64,
            restarts: 0,
        };
    }
    if u_3 == 0 {
        let mut vctr = FieldCounter::default();
        return EcdlpSolveResult {
            k_rec: 3,
            verified: curve.scalar_mul(3, g, &mut vctr) == q,
            steps: 3,
            fmul: ctr.fmul,
            finv: ctr.finv,
            ops30: ctr.ops30(),
            wall_ns: t0.elapsed().as_nanos() as u64,
            peak_bytes: 64,
            restarts: 0,
        };
    }

    // Ring window [U_{a-4}, U_{a-3}, U_{a-2}, U_{a-1}] -> compute U_a via Somos-4:
    // U_a = (W_2^2 * U_{a-1} * U_{a-3} - W_3 * U_{a-2}^2) / U_{a-4}
    let mut win = [u_0, u_1, u_2, u_3];
    let _ = u_m1;
    for a in 4..n {
        let num = sub_mod(
            mul_mod(w2_sq, mul_mod(win[3], win[1], p, &mut ctr), p, &mut ctr),
            mul_mod(w3, sq_mod(win[2], p, &mut ctr), p, &mut ctr),
            p,
        );
        let inv_d = inv_mod(win[0], p, &mut ctr).expect("prior window entry nonzero before first zero");
        let u_a = mul_mod(num, inv_d, p, &mut ctr);
        if u_a == 0 {
            let wall_ns = t0.elapsed().as_nanos() as u64;
            let mut vctr = FieldCounter::default();
            let verified = curve.scalar_mul(a, g, &mut vctr) == q;
            return EcdlpSolveResult {
                k_rec: a,
                verified,
                steps: a,
                fmul: ctr.fmul,
                finv: ctr.finv,
                ops30: ctr.ops30(),
                wall_ns,
                peak_bytes: 64,
                restarts: 0,
            };
        }
        win[0] = win[1];
        win[1] = win[2];
        win[2] = win[3];
        win[3] = u_a;
    }

    unreachable!("Prime-order target must hit zero in 1..N");
}

/// Pure Elliptic-Net 2D BSGS Solver:
/// - Baby steps: 1D EDS W_j(G) via Somos-4 + Montgomery-batched x([j]G) = x(G) - W_{j-1}W_{j+1}/W_j^2
/// - Giant steps: 2D net W_{R, -Q}(i, 1) (R = [m]G) via 2D Somos-4 + x([i]R - Q) = x(R) - U_{i-1}U_{i+1}/U_i^2
pub fn solve_elliptic_net_2d_bsgs(curve: CurveFp, g: PointFp, q: PointFp) -> EcdlpSolveResult {
    let t0 = Instant::now();
    let p = curve.p;
    let n = curve.order;
    let m = ceil_sqrt_u64(n) as usize;
    let mut ctr = FieldCounter::default();

    // 1. Baby steps: compute W_0 .. W_{m+1} via Somos-4
    let w = eds_ward_somos4_seq(curve, g, m + 1, &mut ctr);
    // Extract x([j]G) = x(G) - W_{j-1} W_{j+1} / W_j^2 via Montgomery batch inversion
    let mut w_sq = vec![0u64; m];
    for j in 1..=m {
        w_sq[j - 1] = sq_mod(w[j], p, &mut ctr);
    }
    let inv_w_sq = batch_inv_mod(&w_sq, p, &mut ctr);
    let mut baby: HashMap<u64, u64> = HashMap::with_capacity(m + 2);
    for j in 1..=m {
        if w[j] != 0 {
            let num = mul_mod(w[j - 1], w[j + 1], p, &mut ctr);
            let frac = mul_mod(num, inv_w_sq[j - 1], p, &mut ctr);
            let xj = sub_mod(g.x, frac, p);
            baby.entry(xj).or_insert(j as u64);
        }
    }

    // Quick check i = 0 (Q itself in baby table)
    if let Some(&j) = baby.get(&q.x) {
        let mut vctr = FieldCounter::default();
        for cand in [j, n - j] {
            if curve.scalar_mul(cand, g, &mut vctr) == q {
                return EcdlpSolveResult {
                    k_rec: cand,
                    verified: true,
                    steps: m as u64,
                    fmul: ctr.fmul,
                    finv: ctr.finv,
                    ops30: ctr.ops30(),
                    wall_ns: t0.elapsed().as_nanos() as u64,
                    peak_bytes: (m + 2) * 8 + m * 24,
                    restarts: 0,
                };
            }
        }
    }

    // 2. Giant steps via 2D net on (R = [m]G, Q_neg = -Q): U_i = W_{R, -Q}(i, 1)
    // Note: [i]R - Q = O <=> U_i = 0 <=> k = i*m
    // And x([i]R - Q) = x(R) - U_{i-1} U_{i+1} / U_i^2 matches x([j]G) => [i]R - Q = +- [j]G => k = i*m +- j!
    let r_pt = curve.scalar_mul(m as u64, g, &mut ctr);
    let neg_q = curve.neg(q);

    // Handle edge case where Q == +- R or Q == 2R directly
    if q == r_pt {
        return EcdlpSolveResult {
            k_rec: m as u64,
            verified: true,
            steps: (m + 1) as u64,
            fmul: ctr.fmul,
            finv: ctr.finv,
            ops30: ctr.ops30(),
            wall_ns: t0.elapsed().as_nanos() as u64,
            peak_bytes: (m + 2) * 8 + m * 24,
            restarts: 0,
        };
    }
    if q == curve.neg(r_pt) {
        return EcdlpSolveResult {
            k_rec: n - (m as u64),
            verified: true,
            steps: (m + 1) as u64,
            fmul: ctr.fmul,
            finv: ctr.finv,
            ops30: ctr.ops30(),
            wall_ns: t0.elapsed().as_nanos() as u64,
            peak_bytes: (m + 2) * 8 + m * 24,
            restarts: 0,
        };
    }
    if q == curve.add(r_pt, r_pt, &mut ctr) {
        return EcdlpSolveResult {
            k_rec: (2 * m as u64) % n,
            verified: true,
            steps: (m + 2) as u64,
            fmul: ctr.fmul,
            finv: ctr.finv,
            ops30: ctr.ops30(),
            wall_ns: t0.elapsed().as_nanos() as u64,
            peak_bytes: (m + 2) * 8 + m * 24,
            restarts: 0,
        };
    }

    let net = StangeNetFp::new(curve, r_pt, neg_q, &mut ctr).expect("valid 2D net for BSGS");
    let w2_sq = net.eds_p.w2_sq;
    let w3 = net.eds_p.w3;

    // Build giant-step net values U_0 .. U_{m+2} (stopping early as soon as match found!)
    let mut u = Vec::with_capacity(m + 4);
    u.push(1u64); // U_0
    u.push(1u64); // U_1
    u.push(net.w2_1); // U_2
    let u3 = mul_mod(
        net.w1_m1_inv,
        sub_mod(w3, mul_mod(net.w2_1, w2_sq, p, &mut ctr), p),
        p,
        &mut ctr,
    );
    u.push(u3);

    let peak_bytes = (m + 2) * 8 + m * 24 + (m + 4) * 8;

    for i in 1..=(m + 1) {
        // Ensure u[i + 1] is computed
        while u.len() <= i + 1 {
            let idx = u.len();
            let num = sub_mod(
                mul_mod(w2_sq, mul_mod(u[idx - 1], u[idx - 3], p, &mut ctr), p, &mut ctr),
                mul_mod(w3, sq_mod(u[idx - 2], p, &mut ctr), p, &mut ctr),
                p,
            );
            let inv_d = inv_mod(u[idx - 4], p, &mut ctr).unwrap();
            u.push(mul_mod(num, inv_d, p, &mut ctr));
        }
        let steps = (m + i) as u64;

        if u[i] == 0 {
            let k_cand = ((i as u64) * (m as u64)) % n;
            let mut vctr = FieldCounter::default();
            if curve.scalar_mul(k_cand, g, &mut vctr) == q {
                return EcdlpSolveResult {
                    k_rec: k_cand,
                    verified: true,
                    steps,
                    fmul: ctr.fmul,
                    finv: ctr.finv,
                    ops30: ctr.ops30(),
                    wall_ns: t0.elapsed().as_nanos() as u64,
                    peak_bytes,
                    restarts: 0,
                };
            }
        } else {
            let inv_ui_sq = inv_mod(sq_mod(u[i], p, &mut ctr), p, &mut ctr).unwrap();
            let frac = mul_mod(mul_mod(u[i - 1], u[i + 1], p, &mut ctr), inv_ui_sq, p, &mut ctr);
            let x_giant = sub_mod(r_pt.x, frac, p);
            if let Some(&j) = baby.get(&x_giant) {
                let im = ((i as u64) * (m as u64)) % n;
                let mut vctr = FieldCounter::default();
                for cand in [add_mod(im, j, n), sub_mod(im, j, n)] {
                    if curve.scalar_mul(cand, g, &mut vctr) == q {
                        return EcdlpSolveResult {
                            k_rec: cand,
                            verified: true,
                            steps,
                            fmul: ctr.fmul,
                            finv: ctr.finv,
                            ops30: ctr.ops30(),
                            wall_ns: t0.elapsed().as_nanos() as u64,
                            peak_bytes,
                            restarts: 0,
                        };
                    }
                }
            }
        }
    }

    unreachable!("BSGS over prime-order curve must find discrete log");
}

// ============================================================================
// 10. OLS Log-Log Regression with 95% CI
// ============================================================================

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub n: usize,
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci_lo: f64,
    pub ci_hi: f64,
}

fn t_crit_95(df: usize) -> f64 {
    match df {
        1..=5 => 2.5706,
        6..=10 => 2.2281,
        11..=15 => 2.1314,
        16..=20 => 2.0860,
        21..=26 => 2.0555,
        27..=35 => 2.0423,
        _ => 1.9600,
    }
}

pub fn ols_log2(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert!(n >= 3 && n == ys.len());
    let lx: Vec<f64> = xs.iter().map(|v| v.log2()).collect();
    let ly: Vec<f64> = ys.iter().map(|v| v.max(1.0).log2()).collect();
    let nf = n as f64;
    let mx = lx.iter().sum::<f64>() / nf;
    let my = ly.iter().sum::<f64>() / nf;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in lx.iter().zip(ly.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in lx.iter().zip(ly.iter()) {
        let e = y - (slope * x + intercept);
        sse += e * e;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let df = n - 2;
    let se_slope = (sse / (df as f64) / sxx).sqrt();
    let tc = t_crit_95(df);
    OlsFit {
        n,
        slope,
        intercept,
        r2,
        ci_lo: slope - tc * se_slope,
        ci_hi: slope + tc * se_slope,
    }
}

// ============================================================================
// 11. Unit Tests (< 2 s in --release)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_char0_eds_divisibility_and_ward() {
        let r37 = run_char0_eds_curve(
            Char0CurveSpec { label: "37a1", a1: 0, a2: 0, a3: 1, a4: -1, a6: 0, px: 0, py: 0 },
            32,
        );
        assert_eq!(r37.ward_checks, r37.ward_passed);
        assert_eq!(r37.div_pairs, r37.div_passed);
        assert!(r37.div_pairs >= 70);

        let r43 = run_char0_eds_curve(
            Char0CurveSpec { label: "43a1", a1: 0, a2: 1, a3: 1, a4: 0, a6: 0, px: 0, py: 0 },
            32,
        );
        assert_eq!(r43.ward_checks, r43.ward_passed);
        assert_eq!(r43.div_pairs, r43.div_passed);

        let rm = run_char0_eds_curve(
            Char0CurveSpec { label: "mordell_m2", a1: 0, a2: 0, a3: 0, a4: 0, a6: -2, px: 3, py: 5 },
            24,
        );
        assert_eq!(rm.ward_checks, rm.ward_passed);
        assert_eq!(rm.div_pairs, rm.div_passed);
    }

    #[test]
    fn test_eds1d_shipsey_ward_quasi_periodicity() {
        let mut rng = SplitMix64::new(42);
        let inst = generate_cold_prime_curve(13, &mut rng);
        let curve = inst.curve;
        let g = inst.generator;
        let n = curve.order;
        assert_eq!(exact_point_count_legendre(curve), n);

        let mut ctr = FieldCounter::default();
        let init = Eds1DInit::from_point(curve, g, &mut ctr);
        let psi = eds_division_poly_seq(curve, g, 256);
        let ward = eds_ward_somos4_seq(curve, g, 256, &mut ctr);
        for k in 0..=256 {
            assert_eq!(psi[k], ward[k], "psi vs ward mismatch at k={}", k);
            assert_eq!(psi[k], shipsey_eval(&init, k as u64, &mut ctr), "shipsey mismatch at k={}", k);
        }
        // Rank of apparition: W_N == 0, W_{N-1} != 0, W_{N+1} != 0
        assert_eq!(shipsey_eval(&init, n, &mut ctr), 0);
        let w_nm1 = shipsey_eval(&init, n - 1, &mut ctr);
        let w_np1 = shipsey_eval(&init, n + 1, &mut ctr);
        let w_np2 = shipsey_eval(&init, n + 2, &mut ctr);
        assert_ne!(w_nm1, 0);
        assert_ne!(w_np1, 0);
        // Quasi-periodicity: W_{k+N} == u * v^k * W_k
        let v = mul_mod_raw(w_np2, inv_mod_raw(mul_mod_raw(init.w2, w_np1, curve.p), curve.p).unwrap(), curve.p);
        let u = mul_mod_raw(w_np1, inv_mod_raw(v, curve.p).unwrap(), curve.p);
        assert_eq!(mul_mod_raw(u, u, curve.p), neg_mod(mul_mod_raw(w_np1, w_nm1, curve.p), curve.p));
        let mut vk = 1u64;
        for k in 1..=128u64 {
            vk = mul_mod_raw(vk, v, curve.p);
            let lhs = shipsey_eval(&init, k + n, &mut ctr);
            let rhs = mul_mod_raw(mul_mod_raw(u, vk, curve.p), psi[k as usize], curve.p);
            assert_eq!(lhs, rhs, "quasi-periodicity failed at k={}", k);
        }
    }

    #[test]
    fn test_stange_2d_net_tate_pairing_and_mov() {
        let mut rng = SplitMix64::new(777);
        let inst = generate_k2_supersingular_curve(12, &mut rng);
        let curve = inst.curve;
        let p_pt = inst.generator;
        let phi_p = curve.distortion_phi(p_pt);
        let mut ctr = FieldCounter::default();

        let e_base = StangeNetFp2::tate_pairing(curve, PointFp2::from_fp(p_pt), phi_p, curve.order, &mut ctr).unwrap();
        assert_ne!(e_base, Fp2::ONE);
        assert_eq!(e_base.pow_u128(curve.order as u128, curve.p, &mut ctr), Fp2::ONE);

        for (a, b) in [(3u64, 5u64), (17, 29), (101, 211)] {
            let ap = curve.scalar_mul(a, p_pt, &mut ctr);
            let bq = curve.scalar_mul_fp2(b, phi_p, &mut ctr);
            let e_ab = StangeNetFp2::tate_pairing(curve, PointFp2::from_fp(ap), bq, curve.order, &mut ctr).unwrap();
            let expected = e_base.pow_u128((a as u128) * (b as u128), curve.p, &mut ctr);
            assert_eq!(e_ab, expected, "Tate bilinearity failed for ({}, {})", a, b);
        }

        let k_secret = rng.gen_range(2, curve.order - 2);
        let q_pt = curve.scalar_mul(k_secret, p_pt, &mut ctr);
        let mov = stange_net_k2_mov_solve(curve, p_pt, q_pt).unwrap();
        assert!(mov.verified);
        assert_eq!(mov.k_rec, k_secret);
    }

    #[test]
    fn test_2d_net_zero_equivalence_and_bm_hankel() {
        let mut rng = SplitMix64::new(999);
        let inst = generate_cold_prime_curve(12, &mut rng);
        let curve = inst.curve;
        let g = inst.generator;
        let n = curve.order;
        let mut ctr = FieldCounter::default();
        let k_secret = rng.gen_range(5, n - 5);
        let q = curve.scalar_mul(k_secret, g, &mut ctr);

        let net = StangeNetFp::new(curve, g, q, &mut ctr).unwrap();
        let bound = 16usize;
        let grid = net.build_grid(bound).unwrap();
        for b in -(bound as i64)..=(bound as i64) {
            for a in -(bound as i64)..=(bound as i64) {
                let w = grid[(b + bound as i64) as usize][(a + bound as i64) as usize];
                let lin = (((a as i128) + (b as i128) * (k_secret as i128)).rem_euclid(n as i128)) as u64;
                assert_eq!(w == 0, lin == 0, "zero equivalence failed at ({}, {})", a, b);
            }
        }
        // Planted exact zero with b = 5
        let b_p = 5i64;
        let a_p = ((n as i128) - ((b_p as i128 * k_secret as i128).rem_euclid(n as i128))) as i64;
        assert_eq!(net.eval_arbitrary_small_b(a_p, b_p as usize, &mut ctr).unwrap(), 0);
        assert_ne!(net.eval_arbitrary_small_b(a_p + 1, b_p as usize, &mut ctr).unwrap(), 0);

        // BM + Hankel on EDS vs LFSR-8 control
        let psi = eds_division_poly_seq(curve, g, 260);
        let l_eds = berlekamp_massey_fp(&psi[1..=128], curve.p);
        assert!((60..=68).contains(&l_eds), "unexpected EDS BM length {}", l_eds);
        assert_eq!(hankel_rank_fp(&psi[1..=128], 32, curve.p), 32);

        // LFSR-8 control
        let coeffs = [3u64, 5, 7, 11, 13, 17, 19, 23];
        let mut lfsr = vec![1u64, 2, 3, 5, 8, 13, 21, 34];
        for i in 8..128 {
            let mut acc = 0u64;
            for j in 0..8 {
                acc = add_mod(acc, mul_mod_raw(coeffs[j], lfsr[i - 1 - j], curve.p), curve.p);
            }
            lfsr.push(acc);
        }
        assert_eq!(berlekamp_massey_fp(&lfsr, curve.p), 8);
        assert_eq!(hankel_rank_fp(&lfsr, 32, curve.p), 8);
    }

    #[test]
    fn test_all_three_cold_ecdlp_solvers() {
        let mut rng = SplitMix64::new(12345);
        let inst = generate_cold_prime_curve(13, &mut rng);
        let curve = inst.curve;
        let g = inst.generator;
        let mut ctr = FieldCounter::default();
        let k_secret = rng.gen_range(10, curve.order - 10);
        let q = curve.scalar_mul(k_secret, g, &mut ctr);

        let r_rho = solve_pollard_rho_neg_w16(curve, g, q, 555);
        assert!(r_rho.verified && r_rho.k_rec == k_secret);

        let r_scan = solve_eds_zero_scan(curve, g, q);
        assert!(r_scan.verified && r_scan.k_rec == k_secret);

        let r_bsgs = solve_elliptic_net_2d_bsgs(curve, g, q);
        assert!(r_bsgs.verified && r_bsgs.k_rec == k_secret);
    }
}
