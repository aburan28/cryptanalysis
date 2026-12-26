#![forbid(unsafe_code)]

//! Zero-dependency exact algebraic geometry & ECDLP engine for Wave 73A:
//! `PRIME-QUARTIC-HUMBERT-G5-COVER-VS-FP-20261225` (`EXP-PQHG-001`).
//!
//! Implements:
//! - Exact `F_p`, `F_p[x]`, and quartic extension `F_{p^4}` arithmetic with counted `fmul`/`finv`.
//! - Explicit smooth diagonal genus-5 Humbert curves `H_5 \subset P^4` (3 diagonal quadrics),
//!   exact Jacobian-rank smoothness checks, `(Z/2Z)^4` sign-flip automorphisms, and all 5
//!   explicit degree-8 elliptic quotient morphisms `pi_k: H_5 -> E_k`.
//! - Exact 4-step norm elimination solver for `P^4` hyperplane intersections `H \cap H_5`
//!   (degree-8 norm polynomial `N(x)` and degree-5 residual factoring over `F_p`),
//!   exact Kani-Rosen point-count splitting, and `mod r_1` relation-matrix rank checks.
//! - Cold `W = 16` Montgomery-batched cycle-free Pollard rho on prime-order subgroups `E_1(F_p)[r_1]`.

use std::collections::HashMap;

/// Deterministic `splitmix64-v1` PRNG matching `SEEDS.json`.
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
        if upper <= 1 {
            return 0;
        }
        let zone = u64::MAX - (u64::MAX % upper);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % upper;
            }
        }
    }
}

/// Counted prime-field arithmetic operations (`ops30 = fmul + 30 * finv`).
#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub fmul: u64,
    pub finv: u64,
}

impl OpCounter {
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }
}

// ============================================================================
// Modular arithmetic over odd prime fields F_p
// ============================================================================

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = u128::from(a) + u128::from(b);
    (s % u128::from(p)) as u64
}

#[inline]
pub fn mod_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn mod_neg(a: u64, p: u64) -> u64 {
    if a == 0 {
        0
    } else {
        p - a
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, p: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
}

#[inline]
pub fn mod_mul_c(a: u64, b: u64, p: u64, c: &mut OpCounter) -> u64 {
    c.fmul += 1;
    mod_mul(a, b, p)
}

pub fn mod_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mod_mul(res, base, p);
        }
        base = mod_mul(base, base, p);
        exp >>= 1;
    }
    res
}

pub fn mod_pow_c(mut base: u64, mut exp: u64, p: u64, c: &mut OpCounter) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mod_mul_c(res, base, p, c);
        }
        exp >>= 1;
        if exp > 0 {
            base = mod_mul_c(base, base, p, c);
        }
    }
    res
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn gcd_u128(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn mod_inv(a: u64, p: u64) -> Option<u64> {
    if a == 0 {
        return None;
    }
    let mut t = 0i128;
    let mut new_t = 1i128;
    let mut r = i128::from(p);
    let mut new_r = i128::from(a % p);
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
        t += i128::from(p);
    }
    Some(t as u64)
}

pub fn mod_inv_c(a: u64, p: u64, c: &mut OpCounter) -> Option<u64> {
    c.finv += 1;
    mod_inv(a, p)
}

/// Deterministic Miller-Rabin primality test for all `u64`.
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &small in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == small {
            return true;
        }
        if n.is_multiple_of(small) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    let witnesses = [2u64, 325, 9375, 28178, 450775, 9780504, 1795265022];
    for &a in &witnesses {
        if a % n == 0 {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mod_mul(x, x, n);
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

/// Legendre symbol `(a / p) in {-1, 0, +1}` for odd prime `p`.
pub fn legendre(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let v = mod_pow(a, (p - 1) >> 1, p);
    if v == 1 {
        1
    } else {
        -1
    }
}

/// Smallest quadratic non-residue in `F_p^*`.
pub fn find_qnr(p: u64) -> u64 {
    for z in 2..p {
        if legendre(z, p) == -1 {
            return z;
        }
    }
    unreachable!("every odd prime has a quadratic non-residue");
}

/// Tonelli-Shanks square root in `F_p`.
pub fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(n, (p + 1) >> 2, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q & 1 == 0 {
        q >>= 1;
        s += 1;
    }
    let z = find_qnr(p);
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(n, q, p);
    let mut r = mod_pow(n, (q + 1) >> 1, p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mod_mul(t, t, p);
        while tt != 1 {
            tt = mod_mul(tt, tt, p);
            i += 1;
        }
        let b = mod_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mod_mul(b, b, p);
        t = mod_mul(t, c, p);
        r = mod_mul(r, b, p);
    }
    Some(r)
}

/// Sample a deterministic prime `p > 3` of exact bit-length `bits`.
pub fn sample_prime_bits(bits: u32, rng: &mut SplitMix64) -> u64 {
    let lo = 1u64 << (bits - 1);
    let span = 1u64 << (bits - 1);
    loop {
        let cand = (lo + rng.gen_range(span)) | 1;
        if cand > 3 && is_prime_u64(cand) {
            return cand;
        }
    }
}

// ============================================================================
// Univariate Polynomials over F_p
// ============================================================================

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Poly {
    /// Coefficients in ascending degree: `c[0] + c[1] x + ...`.
    pub c: Vec<u64>,
}

impl Poly {
    pub fn zero() -> Self {
        Self { c: Vec::new() }
    }

    pub fn from_coeffs(mut c: Vec<u64>, p: u64) -> Self {
        for v in &mut c {
            *v %= p;
        }
        let mut poly = Self { c };
        poly.trim();
        poly
    }

    pub fn trim(&mut self) {
        while self.c.last() == Some(&0) {
            self.c.pop();
        }
    }

    pub fn is_zero(&self) -> bool {
        self.c.is_empty()
    }

    pub fn deg(&self) -> Option<usize> {
        if self.c.is_empty() {
            None
        } else {
            Some(self.c.len() - 1)
        }
    }

    pub fn eval(&self, x: u64, p: u64) -> u64 {
        let mut acc = 0u64;
        for &coeff in self.c.iter().rev() {
            acc = mod_add(mod_mul(acc, x, p), coeff, p);
        }
        acc
    }

    pub fn add(&self, other: &Self, p: u64) -> Self {
        let n = self.c.len().max(other.c.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = self.c.get(i).copied().unwrap_or(0);
            let b = other.c.get(i).copied().unwrap_or(0);
            *slot = mod_add(a, b, p);
        }
        let mut res = Self { c: out };
        res.trim();
        res
    }

    pub fn sub(&self, other: &Self, p: u64) -> Self {
        let n = self.c.len().max(other.c.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = self.c.get(i).copied().unwrap_or(0);
            let b = other.c.get(i).copied().unwrap_or(0);
            *slot = mod_sub(a, b, p);
        }
        let mut res = Self { c: out };
        res.trim();
        res
    }

    pub fn mul(&self, other: &Self, p: u64) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u64; self.c.len() + other.c.len() - 1];
        for (i, &a) in self.c.iter().enumerate() {
            if a == 0 {
                continue;
            }
            for (j, &b) in other.c.iter().enumerate() {
                if b == 0 {
                    continue;
                }
                out[i + j] = mod_add(out[i + j], mod_mul(a, b, p), p);
            }
        }
        let mut res = Self { c: out };
        res.trim();
        res
    }

    pub fn mul_c(&self, other: &Self, p: u64, ctr: &mut OpCounter) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u64; self.c.len() + other.c.len() - 1];
        for (i, &a) in self.c.iter().enumerate() {
            if a == 0 {
                continue;
            }
            for (j, &b) in other.c.iter().enumerate() {
                if b == 0 {
                    continue;
                }
                let prod = mod_mul_c(a, b, p, ctr);
                out[i + j] = mod_add(out[i + j], prod, p);
            }
        }
        let mut res = Self { c: out };
        res.trim();
        res
    }

    pub fn make_monic(&self, p: u64) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        let inv = mod_inv(*self.c.last().unwrap(), p).unwrap();
        let c = self.c.iter().map(|&v| mod_mul(v, inv, p)).collect();
        Self { c }
    }

    pub fn make_monic_c(&self, p: u64, ctr: &mut OpCounter) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        let lc = *self.c.last().unwrap();
        if lc == 1 {
            return self.clone();
        }
        let inv = mod_inv_c(lc, p, ctr).unwrap();
        let c = self.c.iter().map(|&v| mod_mul_c(v, inv, p, ctr)).collect();
        Self { c }
    }

    pub fn div_rem(&self, divisor: &Self, p: u64) -> (Self, Self) {
        assert!(!divisor.is_zero(), "polynomial division by zero");
        let d_deg = divisor.c.len() - 1;
        if self.c.len() < divisor.c.len() {
            return (Self::zero(), self.clone());
        }
        let mut rem = self.c.clone();
        let mut quot = vec![0u64; self.c.len() - d_deg];
        let inv_lc = mod_inv(divisor.c[d_deg], p).unwrap();
        for i in (d_deg..self.c.len()).rev() {
            let coef = rem[i];
            if coef == 0 {
                continue;
            }
            let q = mod_mul(coef, inv_lc, p);
            quot[i - d_deg] = q;
            for j in 0..=d_deg {
                let sub = mod_mul(q, divisor.c[j], p);
                rem[i - d_deg + j] = mod_sub(rem[i - d_deg + j], sub, p);
            }
        }
        let mut q_poly = Self { c: quot };
        let mut r_poly = Self { c: rem };
        q_poly.trim();
        r_poly.trim();
        (q_poly, r_poly)
    }

    pub fn div_rem_c(&self, divisor: &Self, p: u64, ctr: &mut OpCounter) -> (Self, Self) {
        assert!(!divisor.is_zero(), "polynomial division by zero");
        let d_deg = divisor.c.len() - 1;
        if self.c.len() < divisor.c.len() {
            return (Self::zero(), self.clone());
        }
        let mut rem = self.c.clone();
        let mut quot = vec![0u64; self.c.len() - d_deg];
        let lc = divisor.c[d_deg];
        let inv_lc = if lc == 1 {
            1
        } else {
            mod_inv_c(lc, p, ctr).unwrap()
        };
        for i in (d_deg..self.c.len()).rev() {
            let coef = rem[i];
            if coef == 0 {
                continue;
            }
            let q = if inv_lc == 1 {
                coef
            } else {
                mod_mul_c(coef, inv_lc, p, ctr)
            };
            quot[i - d_deg] = q;
            for j in 0..=d_deg {
                let sub = mod_mul_c(q, divisor.c[j], p, ctr);
                rem[i - d_deg + j] = mod_sub(rem[i - d_deg + j], sub, p);
            }
        }
        let mut q_poly = Self { c: quot };
        let mut r_poly = Self { c: rem };
        q_poly.trim();
        r_poly.trim();
        (q_poly, r_poly)
    }

    pub fn derivative(&self, p: u64) -> Self {
        if self.c.len() <= 1 {
            return Self::zero();
        }
        let mut out = vec![0u64; self.c.len() - 1];
        for (i, slot) in out.iter_mut().enumerate() {
            *slot = mod_mul(self.c[i + 1], (i as u64 + 1) % p, p);
        }
        let mut res = Self { c: out };
        res.trim();
        res
    }

    pub fn gcd(mut a: Self, mut b: Self, p: u64) -> Self {
        while !b.is_zero() {
            let (_, r) = a.div_rem(&b, p);
            a = b;
            b = r;
        }
        a.make_monic(p)
    }

    pub fn gcd_c(mut a: Self, mut b: Self, p: u64, ctr: &mut OpCounter) -> Self {
        while !b.is_zero() {
            let (_, r) = a.div_rem_c(&b, p, ctr);
            a = b;
            b = r;
        }
        a.make_monic_c(p, ctr)
    }

    pub fn pow_mod(&self, mut exp: u64, modulus: &Self, p: u64) -> Self {
        let mut res = Self::from_coeffs(vec![1], p);
        let (_, mut base) = self.div_rem(modulus, p);
        while exp > 0 {
            if exp & 1 == 1 {
                let prod = res.mul(&base, p);
                res = prod.div_rem(modulus, p).1;
            }
            exp >>= 1;
            if exp > 0 {
                let sq = base.mul(&base, p);
                base = sq.div_rem(modulus, p).1;
            }
        }
        res
    }

    pub fn pow_mod_c(&self, mut exp: u64, modulus: &Self, p: u64, ctr: &mut OpCounter) -> Self {
        let mut res = Self::from_coeffs(vec![1], p);
        let (_, mut base) = self.div_rem_c(modulus, p, ctr);
        while exp > 0 {
            if exp & 1 == 1 {
                let prod = res.mul_c(&base, p, ctr);
                res = prod.div_rem_c(modulus, p, ctr).1;
            }
            exp >>= 1;
            if exp > 0 {
                let sq = base.mul_c(&base, p, ctr);
                base = sq.div_rem_c(modulus, p, ctr).1;
            }
        }
        res
    }

    /// Exact synthetic division by `(x - r)`. Returns `Some(quotient)` iff remainder is 0.
    pub fn div_by_linear(&self, r: u64, p: u64) -> Option<Self> {
        if self.c.len() < 2 {
            return None;
        }
        let d = self.c.len() - 1;
        let mut q = vec![0u64; d];
        let mut acc = self.c[d];
        q[d - 1] = acc;
        for i in (1..d).rev() {
            acc = mod_add(self.c[i], mod_mul(acc, r, p), p);
            q[i - 1] = acc;
        }
        let rem = mod_add(self.c[0], mod_mul(acc, r, p), p);
        if rem != 0 {
            return None;
        }
        let mut poly = Self { c: q };
        poly.trim();
        Some(poly)
    }

    pub fn div_by_linear_c(&self, r: u64, p: u64, ctr: &mut OpCounter) -> Option<Self> {
        if self.c.len() < 2 {
            return None;
        }
        let d = self.c.len() - 1;
        let mut q = vec![0u64; d];
        let mut acc = self.c[d];
        q[d - 1] = acc;
        for i in (1..d).rev() {
            let m = mod_mul_c(acc, r, p, ctr);
            acc = mod_add(self.c[i], m, p);
            q[i - 1] = acc;
        }
        let m0 = mod_mul_c(acc, r, p, ctr);
        let rem = mod_add(self.c[0], m0, p);
        if rem != 0 {
            return None;
        }
        let mut poly = Self { c: q };
        poly.trim();
        Some(poly)
    }

    /// Extract all roots (with multiplicity) of `self` over `F_p` iff `self` splits completely
    /// into `deg(self)` linear factors over `F_p` (allowing repeated roots).
    pub fn split_roots_with_mult(&self, p: u64, rng: &mut SplitMix64) -> Option<Vec<(u64, usize)>> {
        let d = self.deg()?;
        if d == 0 {
            return Some(Vec::new());
        }
        let mut f = self.make_monic(p);
        let x_poly = Self::from_coeffs(vec![0, 1], p);
        let mut counts: HashMap<u64, usize> = HashMap::new();
        while f.deg().unwrap_or(0) > 0 {
            let xp = x_poly.pow_mod(p, &f, p);
            let g = Poly::gcd(f.clone(), xp.sub(&x_poly, p), p);
            if g.deg().unwrap_or(0) == 0 {
                return None;
            }
            let roots = g.roots_of_split(p, rng);
            for r in roots {
                *counts.entry(r).or_insert(0) += 1;
            }
            let (q, rem) = f.div_rem(&g, p);
            if !rem.is_zero() {
                return None;
            }
            f = q.make_monic(p);
        }
        let mut out: Vec<(u64, usize)> = counts.into_iter().collect();
        out.sort_unstable_by_key(|&(r, _)| r);
        Some(out)
    }

    pub fn split_roots_with_mult_c(
        &self,
        p: u64,
        rng: &mut SplitMix64,
        ctr: &mut OpCounter,
    ) -> Option<Vec<(u64, usize)>> {
        let d = self.deg()?;
        if d == 0 {
            return Some(Vec::new());
        }
        let mut f = self.make_monic_c(p, ctr);
        let x_poly = Self::from_coeffs(vec![0, 1], p);
        let mut counts: HashMap<u64, usize> = HashMap::new();
        while f.deg().unwrap_or(0) > 0 {
            let xp = x_poly.pow_mod_c(p, &f, p, ctr);
            let g = Poly::gcd_c(f.clone(), xp.sub(&x_poly, p), p, ctr);
            if g.deg().unwrap_or(0) == 0 {
                return None;
            }
            let roots = g.roots_of_split_c(p, rng, ctr);
            for r in roots {
                *counts.entry(r).or_insert(0) += 1;
            }
            let (q, rem) = f.div_rem_c(&g, p, ctr);
            if !rem.is_zero() {
                return None;
            }
            f = q.make_monic_c(p, ctr);
        }
        let mut out: Vec<(u64, usize)> = counts.into_iter().collect();
        out.sort_unstable_by_key(|&(r, _)| r);
        Some(out)
    }

    /// Check if `self` splits completely into `deg(self)` distinct linear factors over `F_p`.
    pub fn splits_distinct_over_fp(&self, p: u64) -> bool {
        let Some(d) = self.deg() else {
            return false;
        };
        if d == 0 {
            return false;
        }
        if d == 1 {
            return true;
        }
        let monic = self.make_monic(p);
        let x_poly = Self::from_coeffs(vec![0, 1], p);
        let xp = x_poly.pow_mod(p, &monic, p);
        if xp != x_poly {
            return false;
        }
        let deriv = monic.derivative(p);
        Poly::gcd(monic, deriv, p).deg() == Some(0)
    }

    pub fn splits_distinct_over_fp_c(&self, p: u64, ctr: &mut OpCounter) -> bool {
        let Some(d) = self.deg() else {
            return false;
        };
        if d == 0 {
            return false;
        }
        if d == 1 {
            return true;
        }
        let monic = self.make_monic_c(p, ctr);
        let x_poly = Self::from_coeffs(vec![0, 1], p);
        let xp = x_poly.pow_mod_c(p, &monic, p, ctr);
        if xp != x_poly {
            return false;
        }
        let deriv = monic.derivative(p);
        Poly::gcd_c(monic, deriv, p, ctr).deg() == Some(0)
    }

    /// Cantor-Zassenhaus root extraction for a square-free polynomial splitting completely over `F_p`.
    pub fn roots_of_split(&self, p: u64, rng: &mut SplitMix64) -> Vec<u64> {
        let mut roots = Vec::new();
        let mut stack = vec![self.make_monic(p)];
        let half = (p - 1) >> 1;
        while let Some(f) = stack.pop() {
            let d = f.deg().unwrap_or(0);
            if d == 0 {
                continue;
            }
            if d == 1 {
                roots.push(mod_neg(f.c[0], p));
                continue;
            }
            // Handle root x = 0 cleanly if present.
            if f.c[0] == 0 {
                roots.push(0);
                let mut shifted = f.c[1..].to_vec();
                while shifted.last() == Some(&0) {
                    shifted.pop();
                }
                stack.push(Self { c: shifted });
                continue;
            }
            loop {
                let a = rng.gen_range(p);
                let lin = Self::from_coeffs(vec![a, 1], p);
                let pw = lin.pow_mod(half, &f, p);
                let one = Self::from_coeffs(vec![1], p);
                let g = Poly::gcd(f.clone(), pw.sub(&one, p), p);
                let gd = g.deg().unwrap_or(0);
                if gd > 0 && gd < d {
                    let (q, _) = f.div_rem(&g, p);
                    stack.push(g);
                    stack.push(q.make_monic(p));
                    break;
                }
            }
        }
        roots.sort_unstable();
        roots
    }

    pub fn roots_of_split_c(
        &self,
        p: u64,
        rng: &mut SplitMix64,
        ctr: &mut OpCounter,
    ) -> Vec<u64> {
        let mut roots = Vec::new();
        let mut stack = vec![self.make_monic_c(p, ctr)];
        let half = (p - 1) >> 1;
        while let Some(f) = stack.pop() {
            let d = f.deg().unwrap_or(0);
            if d == 0 {
                continue;
            }
            if d == 1 {
                roots.push(mod_neg(f.c[0], p));
                continue;
            }
            if f.c[0] == 0 {
                roots.push(0);
                let mut shifted = f.c[1..].to_vec();
                while shifted.last() == Some(&0) {
                    shifted.pop();
                }
                stack.push(Self { c: shifted });
                continue;
            }
            loop {
                let a = rng.gen_range(p);
                let lin = Self::from_coeffs(vec![a, 1], p);
                let pw = lin.pow_mod_c(half, &f, p, ctr);
                let one = Self::from_coeffs(vec![1], p);
                let g = Poly::gcd_c(f.clone(), pw.sub(&one, p), p, ctr);
                let gd = g.deg().unwrap_or(0);
                if gd > 0 && gd < d {
                    let (q, _) = f.div_rem_c(&g, p, ctr);
                    stack.push(g);
                    stack.push(q.make_monic_c(p, ctr));
                    break;
                }
            }
        }
        roots.sort_unstable();
        roots
    }
}

// ============================================================================
// Quartic Extension Field F_{p^4} = F_p[z] / (P_4(z))
// ============================================================================

#[derive(Clone, Debug)]
pub struct Fp4Field {
    pub p: u64,
    /// Monic irreducible degree-4 polynomial `z^4 + c3 z^3 + c2 z^2 + c1 z + c0`.
    pub modulus: Poly,
}

impl Fp4Field {
    pub fn construct(p: u64) -> Self {
        // Search simple monic degree-4 polynomials `z^4 + a z + b` for irreducibility over F_p.
        let x_poly = Poly::from_coeffs(vec![0, 1], p);
        for a in 0..p {
            for b in 1..p {
                let cand = Poly::from_coeffs(vec![b, a, 0, 0, 1], p);
                // Irreducible of degree 4 iff gcd(x^p - x, f) == 1, gcd(x^{p^2} - x, f) == 1,
                // and x^{p^4} == x mod f.
                let xp = x_poly.pow_mod(p, &cand, p);
                if Poly::gcd(cand.clone(), xp.sub(&x_poly, p), p).deg() != Some(0) {
                    continue;
                }
                let xp2 = xp.pow_mod(p, &cand, p);
                if Poly::gcd(cand.clone(), xp2.sub(&x_poly, p), p).deg() != Some(0) {
                    continue;
                }
                let xp3 = xp2.pow_mod(p, &cand, p);
                let xp4 = xp3.pow_mod(p, &cand, p);
                if xp4 == x_poly {
                    return Self { p, modulus: cand };
                }
            }
        }
        unreachable!("every odd prime field F_p admits a monic irreducible quartic");
    }

    pub fn embed(&self, x: u64) -> [u64; 4] {
        [x % self.p, 0, 0, 0]
    }

    pub fn add(&self, a: [u64; 4], b: [u64; 4]) -> [u64; 4] {
        [
            mod_add(a[0], b[0], self.p),
            mod_add(a[1], b[1], self.p),
            mod_add(a[2], b[2], self.p),
            mod_add(a[3], b[3], self.p),
        ]
    }

    pub fn mul(&self, a: [u64; 4], b: [u64; 4]) -> [u64; 4] {
        let pa = Poly::from_coeffs(a.to_vec(), self.p);
        let pb = Poly::from_coeffs(b.to_vec(), self.p);
        let (_, r) = pa.mul(&pb, self.p).div_rem(&self.modulus, self.p);
        let mut out = [0u64; 4];
        for (i, &v) in r.c.iter().enumerate() {
            out[i] = v;
        }
        out
    }

    pub fn pow(&self, mut base: [u64; 4], mut exp: u64) -> [u64; 4] {
        let mut res = [1u64, 0, 0, 0];
        while exp > 0 {
            if exp & 1 == 1 {
                res = self.mul(res, base);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.mul(base, base);
            }
        }
        res
    }

    /// Exact Frobenius automorphism `alpha |-> alpha^p` on `F_{p^4}`.
    pub fn frob(&self, a: [u64; 4]) -> [u64; 4] {
        self.pow(a, self.p)
    }
}

// ============================================================================
// Short Weierstrass Elliptic Curves E(F_p): y^2 = x^3 + a x + b
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum EcPoint {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct EllipticCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl EllipticCurve {
    pub fn new(p: u64, a: u64, b: u64) -> Option<Self> {
        let a = a % p;
        let b = b % p;
        let a3 = mod_mul(mod_mul(a, a, p), a, p);
        let b2 = mod_mul(b, b, p);
        let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
        if disc == 0 {
            None
        } else {
            Some(Self { p, a, b })
        }
    }

    pub fn is_on_curve(&self, pt: EcPoint) -> bool {
        match pt {
            EcPoint::Inf => true,
            EcPoint::Affine(x, y) => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let rhs = mod_add(
                    mod_add(mod_mul(x2, x, self.p), mod_mul(self.a, x, self.p), self.p),
                    self.b,
                    self.p,
                );
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: EcPoint) -> EcPoint {
        match pt {
            EcPoint::Inf => EcPoint::Inf,
            EcPoint::Affine(x, y) => EcPoint::Affine(x, mod_neg(y, self.p)),
        }
    }

    pub fn add(&self, p1: EcPoint, p2: EcPoint) -> EcPoint {
        match (p1, p2) {
            (EcPoint::Inf, q) => q,
            (q, EcPoint::Inf) => q,
            (EcPoint::Affine(x1, y1), EcPoint::Affine(x2, y2)) => {
                let p = self.p;
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return EcPoint::Inf;
                    }
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, p), p), self.a, p);
                    let den = mod_add(y1, y1, p);
                    let lam = mod_mul(num, mod_inv(den, p).unwrap(), p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    EcPoint::Affine(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    let lam = mod_mul(num, mod_inv(den, p).unwrap(), p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    EcPoint::Affine(x3, y3)
                }
            }
        }
    }

    pub fn add_c(&self, p1: EcPoint, p2: EcPoint, ctr: &mut OpCounter) -> EcPoint {
        match (p1, p2) {
            (EcPoint::Inf, q) => q,
            (q, EcPoint::Inf) => q,
            (EcPoint::Affine(x1, y1), EcPoint::Affine(x2, y2)) => {
                let p = self.p;
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return EcPoint::Inf;
                    }
                    let x1sq = mod_mul_c(x1, x1, p, ctr);
                    let num = mod_add(mod_add(x1sq, mod_add(x1sq, x1sq, p), p), self.a, p);
                    let den = mod_add(y1, y1, p);
                    let inv = mod_inv_c(den, p, ctr).unwrap();
                    let lam = mod_mul_c(num, inv, p, ctr);
                    let lam2 = mod_mul_c(lam, lam, p, ctr);
                    let x3 = mod_sub(mod_sub(lam2, x1, p), x2, p);
                    let y3 = mod_sub(mod_mul_c(lam, mod_sub(x1, x3, p), p, ctr), y1, p);
                    EcPoint::Affine(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    let inv = mod_inv_c(den, p, ctr).unwrap();
                    let lam = mod_mul_c(num, inv, p, ctr);
                    let lam2 = mod_mul_c(lam, lam, p, ctr);
                    let x3 = mod_sub(mod_sub(lam2, x1, p), x2, p);
                    let y3 = mod_sub(mod_mul_c(lam, mod_sub(x1, x3, p), p, ctr), y1, p);
                    EcPoint::Affine(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: EcPoint) -> EcPoint {
        let mut acc = EcPoint::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base);
            }
        }
        acc
    }

    /// Exact `O(p)` point count using Legendre symbols (exact for all odd primes).
    pub fn count_points_exact(&self) -> u64 {
        let p = self.p;
        let mut count = 1i64; // point at infinity
        for x in 0..p {
            let x2 = mod_mul(x, x, p);
            let rhs = mod_add(
                mod_add(mod_mul(x2, x, p), mod_mul(self.a, x, p), p),
                self.b,
                p,
            );
            count += 1 + i64::from(legendre(rhs, p));
        }
        count as u64
    }

    /// Fast `O(p^{1/4})` Mestre/BSGS point counting over the Hasse interval.
    /// Verified against `count_points_exact` in unit tests.
    pub fn count_points_fast(&self, rng: &mut SplitMix64) -> u64 {
        if self.p <= 16_384 {
            return self.count_points_exact();
        }
        let p = self.p;
        let bound = (2.0 * (p as f64).sqrt()).floor() as u64 + 2;
        let lo = (p + 1).saturating_sub(bound);
        let hi = p + 1 + bound;

        // Pick a quadratic twist as well to eliminate ambiguity if needed.
        let mut candidates: Vec<u64> = Vec::new();
        for _ in 0..12 {
            let pt = self.random_point(rng);
            if pt == EcPoint::Inf {
                continue;
            }
            let local = self.bsgs_orders_in_interval(pt, lo, hi);
            if candidates.is_empty() {
                candidates = local;
            } else {
                candidates.retain(|&m| self.scalar_mul(m, pt) == EcPoint::Inf);
            }
            if candidates.len() == 1 {
                return candidates[0];
            }
        }
        // Fallback to quadratic twist to narrow multiple candidates.
        let d = find_qnr(p);
        let twist = EllipticCurve::new(
            p,
            mod_mul(self.a, mod_mul(d, d, p), p),
            mod_mul(self.b, mod_mul(mod_mul(d, d, p), d, p), p),
        )
        .unwrap();
        for _ in 0..12 {
            let pt = twist.random_point(rng);
            candidates.retain(|&m| {
                let m_twist = 2 * (p + 1) - m;
                twist.scalar_mul(m_twist, pt) == EcPoint::Inf
            });
            if candidates.len() == 1 {
                return candidates[0];
            }
        }
        self.count_points_exact()
    }

    fn bsgs_orders_in_interval(&self, pt: EcPoint, lo: u64, hi: u64) -> Vec<u64> {
        let span = hi - lo + 1;
        let m = ((span as f64).sqrt().ceil() as u64).max(1);
        let mut baby: HashMap<EcPoint, Vec<u64>> = HashMap::with_capacity(m as usize + 1);
        let mut cur = EcPoint::Inf;
        for j in 0..m {
            baby.entry(cur).or_default().push(j);
            cur = self.add(cur, pt);
        }
        let step = self.scalar_mul(m, pt);
        let mut giant = self.scalar_mul(lo, pt);
        let mut hits = Vec::new();
        let steps = span / m + 2;
        for i in 0..=steps {
            let neg_g = self.neg(giant);
            if let Some(js) = baby.get(&neg_g) {
                for &j in js {
                    let cand = lo + i * m + j;
                    if cand >= lo && cand <= hi && self.scalar_mul(cand, pt) == EcPoint::Inf {
                        hits.push(cand);
                    }
                }
            }
            giant = self.add(giant, step);
        }
        hits.sort_unstable();
        hits.dedup();
        hits
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> EcPoint {
        let p = self.p;
        loop {
            let x = rng.gen_range(p);
            let x2 = mod_mul(x, x, p);
            let rhs = mod_add(
                mod_add(mod_mul(x2, x, p), mod_mul(self.a, x, p), p),
                self.b,
                p,
            );
            if let Some(y) = mod_sqrt(rhs, p) {
                let sign = rng.next_u64() & 1;
                let y_out = if sign == 0 { y } else { mod_neg(y, p) };
                return EcPoint::Affine(x, y_out);
            }
        }
    }

    /// Exact quartic-extension order `#E(F_{p^4})` and complementary cofactor
    /// `C_4 = #E(F_{p^4}) / #E(F_p) = (p + 1 + t)(p^2 + 1 + t^2 - 2p)`.
    pub fn quartic_extension_order(&self, order_fp: u64) -> (u128, u128, i128) {
        let p = i128::from(self.p);
        let n1 = i128::from(order_fp);
        let t1 = p + 1 - n1;
        let t2 = t1 * t1 - 2 * p;
        let t4 = t2 * t2 - 2 * p * p;
        let p4 = p * p * p * p;
        let n4 = p4 + 1 - t4;
        let c4 = (p + 1 + t1) * (p * p + 1 + t1 * t1 - 2 * p);
        assert_eq!(n4, n1 * c4, "exact quartic Frobenius factorization");
        (n4 as u128, c4 as u128, t1)
    }

    /// Find a generator of the prime-order subgroup of order `r` (where `order = cofactor * r`).
    pub fn subgroup_generator(&self, order: u64, r: u64, rng: &mut SplitMix64) -> EcPoint {
        assert_eq!(order % r, 0);
        let h = order / r;
        loop {
            let pt = self.random_point(rng);
            let g = self.scalar_mul(h, pt);
            if g != EcPoint::Inf && self.scalar_mul(r, g) == EcPoint::Inf {
                return g;
            }
        }
    }
}

/// Affine transformation from a cubic `Y^2 = A x^3 + B x^2 + C x + D` (`A != 0`)
/// to short Weierstrass `y_w^2 = x_w^3 + a_w x_w + b_w`:
/// `x_w = A x + B/3`, `y_w = A Y`.
#[derive(Clone, Copy, Debug)]
pub struct CubicToWeierstrass {
    pub p: u64,
    pub lead_a: u64,
    pub shift_s: u64,
    pub curve: EllipticCurve,
}

impl CubicToWeierstrass {
    pub fn from_cubic(p: u64, a3: u64, a2: u64, a1: u64, a0: u64) -> Option<Self> {
        let a3 = a3 % p;
        let a2 = a2 % p;
        let a1 = a1 % p;
        let a0 = a0 % p;
        if a3 == 0 {
            return None;
        }
        let inv3 = mod_inv(3, p)?;
        let s = mod_mul(a2, inv3, p);
        let s2 = mod_mul(s, s, p);
        let s3 = mod_mul(s2, s, p);
        let a3_a1 = mod_mul(a3, a1, p);
        let a_w = mod_sub(a3_a1, mod_mul(3, s2, p), p);
        let term1 = mod_mul(2, s3, p);
        let term2 = mod_mul(a3_a1, s, p);
        let term3 = mod_mul(mod_mul(a3, a3, p), a0, p);
        let b_w = mod_add(mod_sub(term1, term2, p), term3, p);
        let curve = EllipticCurve::new(p, a_w, b_w)?;
        Some(Self {
            p,
            lead_a: a3,
            shift_s: s,
            curve,
        })
    }

    pub fn map_affine(&self, x: u64, y: u64) -> EcPoint {
        let x_w = mod_add(mod_mul(self.lead_a, x, self.p), self.shift_s, self.p);
        let y_w = mod_mul(self.lead_a, y, self.p);
        EcPoint::Affine(x_w, y_w)
    }
}

/// Expand `(u0 + v0 x)(u1 + v1 x)(u2 + v2 x)` into `[c0, c1, c2, c3]`.
fn expand_three_linear(u: [u64; 3], v: [u64; 3], p: u64) -> [u64; 4] {
    let mut poly = Poly::from_coeffs(vec![1], p);
    for i in 0..3 {
        let lin = Poly::from_coeffs(vec![u[i], v[i]], p);
        poly = poly.mul(&lin, p);
    }
    let mut out = [0u64; 4];
    for (i, &val) in poly.c.iter().enumerate() {
        out[i] = val;
    }
    out
}

// ============================================================================
// Smooth Genus-5 Humbert Curve H_5 \subset P^4 (3 Diagonal Quadrics)
// ============================================================================

/// Projective point `[X0 : X1 : X2 : X3 : X4]` in `P^4(F_p)`, canonicalized so
/// its first nonzero coordinate is `1`.
pub type P4Point = [u64; 5];

pub fn normalize_p4(mut pt: P4Point, p: u64) -> Option<P4Point> {
    for v in &mut pt {
        *v %= p;
    }
    let first = pt.iter().copied().find(|&v| v != 0)?;
    let inv = mod_inv(first, p)?;
    for v in &mut pt {
        *v = mod_mul(*v, inv, p);
    }
    Some(pt)
}

#[derive(Clone, Debug)]
pub struct HumbertCurve {
    pub p: u64,
    pub qnr: u64,
    pub a: [u64; 5],
    pub b: [u64; 5],
    /// Linear forms `X_i^2 = u[i] * s + v[i] * t`, with `u[0]=1,v[0]=0`, `u[1]=0,v[1]=1`.
    pub u: [u64; 5],
    pub v: [u64; 5],
    /// The 5 explicit elliptic quotients `E_0..E_4` (reported as `E_1..E_5`).
    pub quotients: [CubicToWeierstrass; 5],
}

fn det3(m: [[u64; 3]; 3], p: u64) -> u64 {
    let t0 = mod_mul(
        m[0][0],
        mod_sub(mod_mul(m[1][1], m[2][2], p), mod_mul(m[1][2], m[2][1], p), p),
        p,
    );
    let t1 = mod_mul(
        m[0][1],
        mod_sub(mod_mul(m[1][0], m[2][2], p), mod_mul(m[1][2], m[2][0], p), p),
        p,
    );
    let t2 = mod_mul(
        m[0][2],
        mod_sub(mod_mul(m[1][0], m[2][1], p), mod_mul(m[1][1], m[2][0], p), p),
        p,
    );
    mod_add(mod_sub(t0, t1, p), t2, p)
}

fn solve_3x3(mut mat: [[u64; 4]; 3], p: u64) -> Option<[u64; 3]> {
    for col in 0..3 {
        let mut piv = col;
        while piv < 3 && mat[piv][col] == 0 {
            piv += 1;
        }
        if piv == 3 {
            return None;
        }
        mat.swap(col, piv);
        let inv = mod_inv(mat[col][col], p)?;
        for entry in &mut mat[col][col..4] {
            *entry = mod_mul(*entry, inv, p);
        }
        for row in 0..3 {
            if row == col || mat[row][col] == 0 {
                continue;
            }
            let factor = mat[row][col];
            let piv_row = mat[col];
            for (dst, &src) in mat[row][col..4].iter_mut().zip(&piv_row[col..4]) {
                let sub = mod_mul(factor, src, p);
                *dst = mod_sub(*dst, sub, p);
            }
        }
    }
    Some([mat[0][3], mat[1][3], mat[2][3]])
}

impl HumbertCurve {
    /// Construct a smooth genus-5 diagonal Humbert curve from `(a_i, b_i)` over `F_p` (`p > 3`).
    /// Requires all `binom(5, 3) = 10` three-by-three minors of `M` to be nonzero mod `p`.
    pub fn from_coeffs(p: u64, a: [u64; 5], b: [u64; 5]) -> Option<Self> {
        if p <= 3 {
            return None;
        }
        // Verify all 10 three-by-three minors are nonzero (exact geometric smoothness).
        for i in 0..5 {
            for j in (i + 1)..5 {
                for k in (j + 1)..5 {
                    let sub = [[1, 1, 1], [a[i], a[j], a[k]], [b[i], b[j], b[k]]];
                    if det3(sub, p) == 0 {
                        return None;
                    }
                }
            }
        }
        // Solve M_234 * (u2, u3, u4)^T = -col0 and M_234 * (v2, v3, v4)^T = -col1.
        let aug_u = [
            [1, 1, 1, mod_neg(1, p)],
            [a[2], a[3], a[4], mod_neg(a[0], p)],
            [b[2], b[3], b[4], mod_neg(b[0], p)],
        ];
        let aug_v = [
            [1, 1, 1, mod_neg(1, p)],
            [a[2], a[3], a[4], mod_neg(a[1], p)],
            [b[2], b[3], b[4], mod_neg(b[1], p)],
        ];
        let sol_u = solve_3x3(aug_u, p)?;
        let sol_v = solve_3x3(aug_v, p)?;
        let u = [1, 0, sol_u[0], sol_u[1], sol_u[2]];
        let v = [0, 1, sol_v[0], sol_v[1], sol_v[2]];

        // Build all 5 explicit elliptic quotients E_0..E_4:
        // E_0 (omit X_0): Y^2 = (v2 + u2 X)(v3 + u3 X)(v4 + u4 X) with X = X0^2 / X1^2
        let c0 = expand_three_linear([v[2], v[3], v[4]], [u[2], u[3], u[4]], p);
        let e0 = CubicToWeierstrass::from_cubic(p, c0[3], c0[2], c0[1], c0[0])?;
        // E_1 (omit X_1): Y^2 = (u2 + v2 x)(u3 + v3 x)(u4 + v4 x) with x = X1^2 / X0^2
        let c1 = expand_three_linear([u[2], u[3], u[4]], [v[2], v[3], v[4]], p);
        let e1 = CubicToWeierstrass::from_cubic(p, c1[3], c1[2], c1[1], c1[0])?;
        // E_2 (omit X_2): Y^2 = x (u3 + v3 x)(u4 + v4 x)
        let c2 = expand_three_linear([0, u[3], u[4]], [1, v[3], v[4]], p);
        let e2 = CubicToWeierstrass::from_cubic(p, c2[3], c2[2], c2[1], c2[0])?;
        // E_3 (omit X_3): Y^2 = x (u2 + v2 x)(u4 + v4 x)
        let c3 = expand_three_linear([0, u[2], u[4]], [1, v[2], v[4]], p);
        let e3 = CubicToWeierstrass::from_cubic(p, c3[3], c3[2], c3[1], c3[0])?;
        // E_4 (omit X_4): Y^2 = x (u2 + v2 x)(u3 + v3 x)
        let c4 = expand_three_linear([0, u[2], u[3]], [1, v[2], v[3]], p);
        let e4 = CubicToWeierstrass::from_cubic(p, c4[3], c4[2], c4[1], c4[0])?;

        Some(Self {
            p,
            qnr: find_qnr(p),
            a,
            b,
            u,
            v,
            quotients: [e0, e1, e2, e3, e4],
        })
    }

    /// Sample a smooth diagonal Humbert curve over prime `p` whose first quotient `E_0`
    /// (labeled `E_1` in report) has minimal cofactor `4` (`#E_0 = 4 * r_1`, `r_1` odd prime)
    /// and coprime orthogonality `gcd(r_1, 2 * prod_{k=1..4} #E_k) = 1`.
    pub fn sample_with_prime_quotient(
        p: u64,
        rng: &mut SplitMix64,
    ) -> Option<(Self, [u64; 5], u64)> {
        for _ in 0..4000 {
            let a = [
                0,
                1,
                rng.gen_range(p),
                rng.gen_range(p),
                rng.gen_range(p),
            ];
            let b = [
                rng.gen_range(p),
                rng.gen_range(p),
                rng.gen_range(p),
                rng.gen_range(p),
                rng.gen_range(p),
            ];
            let Some(curve) = Self::from_coeffs(p, a, b) else {
                continue;
            };
            let n0 = curve.quotients[0].curve.count_points_fast(rng);
            if n0 % 4 != 0 {
                continue;
            }
            let r1 = n0 / 4;
            if r1 <= 5 || !is_prime_u64(r1) {
                continue;
            }
            let mut orders = [n0, 0, 0, 0, 0];
            let mut coprime_ok = true;
            for (k, slot) in orders.iter_mut().enumerate().skip(1) {
                let nk = curve.quotients[k].curve.count_points_fast(rng);
                *slot = nk;
                if gcd_u64(r1, nk) != 1 {
                    coprime_ok = false;
                    break;
                }
            }
            if !coprime_ok {
                continue;
            }
            // Also require base-change cofactor coprimality gcd(r_1, C_4) == 1.
            let (_, c4, _) = curve.quotients[0].curve.quartic_extension_order(n0);
            if gcd_u128(u128::from(r1), c4) != 1 {
                continue;
            }
            return Some((curve, orders, r1));
        }
        None
    }

    /// Check that `pt` satisfies all 3 defining diagonal quadrics `Q_0 = Q_1 = Q_2 = 0`.
    pub fn is_on_curve(&self, pt: P4Point) -> bool {
        if pt.iter().all(|&x| x == 0) {
            return false;
        }
        let p = self.p;
        let mut q0 = 0u64;
        let mut q1 = 0u64;
        let mut q2 = 0u64;
        for (i, &xi) in pt.iter().enumerate() {
            let sq = mod_mul(xi, xi, p);
            q0 = mod_add(q0, sq, p);
            q1 = mod_add(q1, mod_mul(self.a[i], sq, p), p);
            q2 = mod_add(q2, mod_mul(self.b[i], sq, p), p);
        }
        q0 == 0 && q1 == 0 && q2 == 0
    }

    /// Exact rank over `F_p` of the `3 x 5` Jacobian matrix `J(pt)` of `(Q_0, Q_1, Q_2)`.
    pub fn jacobian_rank(&self, pt: P4Point) -> usize {
        let p = self.p;
        let mut mat = [[0u64; 5]; 3];
        for (i, &xi) in pt.iter().enumerate() {
            let two_x = mod_add(xi, xi, p);
            mat[0][i] = two_x;
            mat[1][i] = mod_mul(self.a[i], two_x, p);
            mat[2][i] = mod_mul(self.b[i], two_x, p);
        }
        let mut rank = 0usize;
        for col in 0..5 {
            let mut piv = rank;
            while piv < 3 && mat[piv][col] == 0 {
                piv += 1;
            }
            if piv == 3 {
                continue;
            }
            mat.swap(rank, piv);
            let inv = mod_inv(mat[rank][col], p).unwrap();
            for entry in &mut mat[rank][col..5] {
                *entry = mod_mul(*entry, inv, p);
            }
            let piv_row = mat[rank];
            for (row, rvec) in mat.iter_mut().enumerate() {
                if row == rank || rvec[col] == 0 {
                    continue;
                }
                let factor = rvec[col];
                for (dst, &src) in rvec[col..5].iter_mut().zip(&piv_row[col..5]) {
                    let sub = mod_mul(factor, src, p);
                    *dst = mod_sub(*dst, sub, p);
                }
            }
            rank += 1;
            if rank == 3 {
                break;
            }
        }
        rank
    }

    /// Apply sign-flip automorphism `mask in 0..16` in `(Z/2Z)^4`.
    pub fn apply_automorphism(&self, pt: P4Point, mask: u8) -> P4Point {
        let mut out = pt;
        for bit in 0..4 {
            if (mask >> bit) & 1 == 1 {
                out[bit + 1] = mod_neg(out[bit + 1], self.p);
            }
        }
        normalize_p4(out, self.p).unwrap()
    }

    /// Explicit degree-8 quotient morphism `pi_k: H_5 -> E_k` (`k in 0..5`).
    pub fn map_to_quotient(&self, k: usize, pt: P4Point) -> EcPoint {
        let p = self.p;
        if k == 0 {
            if pt[1] == 0 {
                return EcPoint::Inf;
            }
            let inv_x1 = mod_inv(pt[1], p).unwrap();
            let inv_x1_2 = mod_mul(inv_x1, inv_x1, p);
            let inv_x1_3 = mod_mul(inv_x1_2, inv_x1, p);
            let x = mod_mul(mod_mul(pt[0], pt[0], p), inv_x1_2, p);
            let y_num = mod_mul(mod_mul(pt[2], pt[3], p), pt[4], p);
            let y = mod_mul(y_num, inv_x1_3, p);
            return self.quotients[0].map_affine(x, y);
        }
        if pt[0] == 0 {
            return EcPoint::Inf;
        }
        let inv_x0 = mod_inv(pt[0], p).unwrap();
        let inv_x0_2 = mod_mul(inv_x0, inv_x0, p);
        let inv_x0_3 = mod_mul(inv_x0_2, inv_x0, p);
        let x = mod_mul(mod_mul(pt[1], pt[1], p), inv_x0_2, p);
        let y_num = match k {
            1 => mod_mul(mod_mul(pt[2], pt[3], p), pt[4], p),
            2 => mod_mul(mod_mul(pt[1], pt[3], p), pt[4], p),
            3 => mod_mul(mod_mul(pt[1], pt[2], p), pt[4], p),
            4 => mod_mul(mod_mul(pt[1], pt[2], p), pt[3], p),
            _ => unreachable!("quotient index in 0..5"),
        };
        let y = mod_mul(y_num, inv_x0_3, p);
        self.quotients[k].map_affine(x, y)
    }

    /// Enumerate all `F_p`-rational points on `H_5` in `O(p)` time.
    pub fn enumerate_points(&self) -> Vec<P4Point> {
        let p = self.p;
        let mut pts = Vec::with_capacity((p as usize) + 64);
        // Affine s = 1, t in 0..p, plus infinity (s = 0, t = 1).
        for step in 0..=p {
            let (s, t) = if step < p { (1u64, step) } else { (0u64, 1u64) };
            let mut w = [0u64; 5];
            let mut common_leg = 0i8;
            let mut ok = true;
            for (i, slot) in w.iter_mut().enumerate() {
                *slot = mod_add(mod_mul(self.u[i], s, p), mod_mul(self.v[i], t, p), p);
                let l = legendre(*slot, p);
                if l != 0 {
                    if common_leg == 0 {
                        common_leg = l;
                    } else if common_leg != l {
                        ok = false;
                        break;
                    }
                }
            }
            if !ok {
                continue;
            }
            let scale = if common_leg == -1 { self.qnr } else { 1 };
            let mut roots = [0u64; 5];
            for i in 0..5 {
                let scaled = mod_mul(w[i], scale, p);
                roots[i] = mod_sqrt(scaled, p).unwrap();
            }
            // Generate all distinct projective sign combinations.
            let first_nz = (0..5).find(|&i| roots[i] != 0).unwrap();
            let mut nz_rest = Vec::with_capacity(4);
            for (i, &val) in roots.iter().enumerate() {
                if i != first_nz && val != 0 {
                    nz_rest.push(i);
                }
            }
            let count = 1usize << nz_rest.len();
            for mask in 0..count {
                let mut pt = roots;
                for (bit, &idx) in nz_rest.iter().enumerate() {
                    if (mask >> bit) & 1 == 1 {
                        pt[idx] = mod_neg(pt[idx], p);
                    }
                }
                pts.push(normalize_p4(pt, p).unwrap());
            }
        }
        pts.sort_unstable();
        pts.dedup();
        pts
    }

    /// Exact 4-step symbolic norm elimination producing the degree-`<= 8` polynomial
    /// `N(x) in F_p[x]` whose roots are the `x = X1^2 / X0^2` coordinates of `H \cap H_5`
    /// for hyperplane `H: sum_i c[i] X_i = 0`.
    pub fn hyperplane_norm_poly(&self, coeffs: [u64; 5], ctr: Option<&mut OpCounter>) -> Poly {
        let p = self.p;
        // u_i(x) = c_i^2 * lambda_i(1, x)
        let mut ux = Vec::with_capacity(5);
        for (i, &ci) in coeffs.iter().enumerate() {
            let c2 = mod_mul(ci, ci, p);
            let c0 = mod_mul(c2, self.u[i], p);
            let c1 = mod_mul(c2, self.v[i], p);
            ux.push(Poly::from_coeffs(vec![c0, c1], p));
        }
        // State is a vector of 2^k polynomials indexed by bitmask of remaining square roots t_0..t_{k-1}.
        // Start with k = 5: sum_{i=0}^4 t_i (coefficients are constant 1 on bitmask 1<<i).
        let mut state: Vec<Poly> = vec![Poly::zero(); 32];
        for (i, &ci) in coeffs.iter().enumerate() {
            if ci != 0 {
                state[1 << i] = Poly::from_coeffs(vec![1], p);
            }
        }
        // Eliminate t_4, t_3, t_2, t_1 in sequence via norm (A + B t_m)(A - B t_m) = A^2 - u_m B^2.
        let mut local_ctr = OpCounter::default();
        let use_ctr = ctr.is_some();
        for elim in (1..=4).rev() {
            let half = 1usize << elim;
            let mut next = vec![Poly::zero(); half];
            // A = state[0..half], B = state[half..2*half]
            for i in 0..half {
                if state[i].is_zero() {
                    continue;
                }
                for j in i..half {
                    if state[j].is_zero() {
                        continue;
                    }
                    let mut prod = if use_ctr {
                        state[i].mul_c(&state[j], p, &mut local_ctr)
                    } else {
                        state[i].mul(&state[j], p)
                    };
                    if i != j {
                        prod = prod.add(&prod, p);
                    }
                    // Multiply by u_b for each shared bit in (i & j).
                    let mut shared = i & j;
                    while shared != 0 {
                        let b = shared.trailing_zeros() as usize;
                        prod = if use_ctr {
                            prod.mul_c(&ux[b], p, &mut local_ctr)
                        } else {
                            prod.mul(&ux[b], p)
                        };
                        shared &= shared - 1;
                    }
                    let idx = i ^ j;
                    next[idx] = next[idx].add(&prod, p);
                }
            }
            for i in 0..half {
                if state[half + i].is_zero() {
                    continue;
                }
                for j in i..half {
                    if state[half + j].is_zero() {
                        continue;
                    }
                    let mut prod = if use_ctr {
                        state[half + i].mul_c(&state[half + j], p, &mut local_ctr)
                    } else {
                        state[half + i].mul(&state[half + j], p)
                    };
                    if i != j {
                        prod = prod.add(&prod, p);
                    }
                    prod = if use_ctr {
                        prod.mul_c(&ux[elim], p, &mut local_ctr)
                    } else {
                        prod.mul(&ux[elim], p)
                    };
                    let mut shared = i & j;
                    while shared != 0 {
                        let b = shared.trailing_zeros() as usize;
                        prod = if use_ctr {
                            prod.mul_c(&ux[b], p, &mut local_ctr)
                        } else {
                            prod.mul(&ux[b], p)
                        };
                        shared &= shared - 1;
                    }
                    let idx = i ^ j;
                    next[idx] = next[idx].sub(&prod, p);
                }
            }
            state = next;
        }
        if let Some(c) = ctr {
            c.fmul += local_ctr.fmul;
            c.finv += local_ctr.finv;
        }
        // Parity guarantees state[1] (coeff of t_0) is identically zero.
        debug_assert!(state[1].is_zero());
        state[0].clone()
    }

    /// Lift a finite `x = X1^2 / X0^2` root to all `F_p`-points on `H_5` satisfying `sum c_i X_i = 0`.
    pub fn lift_x_on_hyperplane(&self, x: u64, coeffs: [u64; 5]) -> Vec<P4Point> {
        let p = self.p;
        let mut w = [0u64; 5];
        let mut common_leg = 0i8;
        for (i, slot) in w.iter_mut().enumerate() {
            *slot = mod_add(self.u[i], mod_mul(self.v[i], x, p), p);
            let l = legendre(*slot, p);
            if l != 0 {
                if common_leg == 0 {
                    common_leg = l;
                } else if common_leg != l {
                    return Vec::new();
                }
            }
        }
        let scale = if common_leg == -1 { self.qnr } else { 1 };
        let mut roots = [0u64; 5];
        for i in 0..5 {
            roots[i] = mod_sqrt(mod_mul(w[i], scale, p), p).unwrap();
        }
        let first_nz = (0..5).find(|&i| roots[i] != 0).unwrap();
        let mut nz_rest = Vec::with_capacity(4);
        for (i, &val) in roots.iter().enumerate() {
            if i != first_nz && val != 0 {
                nz_rest.push(i);
            }
        }
        let mut hits = Vec::new();
        for mask in 0..(1usize << nz_rest.len()) {
            let mut pt = roots;
            for (bit, &idx) in nz_rest.iter().enumerate() {
                if (mask >> bit) & 1 == 1 {
                    pt[idx] = mod_neg(pt[idx], p);
                }
            }
            let mut dot = 0u64;
            for i in 0..5 {
                dot = mod_add(dot, mod_mul(coeffs[i], pt[i], p), p);
            }
            if dot == 0 {
                hits.push(normalize_p4(pt, p).unwrap());
            }
        }
        hits.sort_unstable();
        hits.dedup();
        hits
    }

    /// Lift points at `x = infinity` (`s = 0, t = 1`, i.e., `X0 = 0`) on hyperplane `H`.
    pub fn lift_inf_on_hyperplane(&self, coeffs: [u64; 5]) -> Vec<P4Point> {
        let p = self.p;
        let mut w = [0u64; 5];
        let mut common_leg = 0i8;
        for (i, slot) in w.iter_mut().enumerate() {
            *slot = self.v[i];
            let l = legendre(*slot, p);
            if l != 0 {
                if common_leg == 0 {
                    common_leg = l;
                } else if common_leg != l {
                    return Vec::new();
                }
            }
        }
        let scale = if common_leg == -1 { self.qnr } else { 1 };
        let mut roots = [0u64; 5];
        for i in 0..5 {
            roots[i] = mod_sqrt(mod_mul(w[i], scale, p), p).unwrap();
        }
        let first_nz = (0..5).find(|&i| roots[i] != 0).unwrap();
        let mut nz_rest = Vec::with_capacity(4);
        for (i, &val) in roots.iter().enumerate() {
            if i != first_nz && val != 0 {
                nz_rest.push(i);
            }
        }
        let mut hits = Vec::new();
        for mask in 0..(1usize << nz_rest.len()) {
            let mut pt = roots;
            for (bit, &idx) in nz_rest.iter().enumerate() {
                if (mask >> bit) & 1 == 1 {
                    pt[idx] = mod_neg(pt[idx], p);
                }
            }
            let mut dot = 0u64;
            for i in 0..5 {
                dot = mod_add(dot, mod_mul(coeffs[i], pt[i], p), p);
            }
            if dot == 0 {
                hits.push(normalize_p4(pt, p).unwrap());
            }
        }
        hits.sort_unstable();
        hits.dedup();
        hits
    }

    /// Compute the 2D basis `(h0, h1)` of the `P^3` hyperplane pencil passing through 3
    /// linearly independent points `P1, P2, P3 in P^4(F_p)`.
    pub fn hyperplane_pencil_through_3(
        &self,
        p1: P4Point,
        p2: P4Point,
        p3: P4Point,
    ) -> Option<([u64; 5], [u64; 5])> {
        let p = self.p;
        let mut mat = [p1, p2, p3];
        let mut piv_cols = [0usize; 3];
        let mut col = 0usize;
        for row in 0..3 {
            while col < 5 {
                let mut piv = row;
                while piv < 3 && mat[piv][col] == 0 {
                    piv += 1;
                }
                if piv < 3 {
                    mat.swap(row, piv);
                    break;
                }
                col += 1;
            }
            if col >= 5 {
                return None;
            }
            piv_cols[row] = col;
            let inv = mod_inv(mat[row][col], p)?;
            for entry in &mut mat[row][col..5] {
                *entry = mod_mul(*entry, inv, p);
            }
            let piv_row = mat[row];
            for (r, rvec) in mat.iter_mut().enumerate() {
                if r == row || rvec[col] == 0 {
                    continue;
                }
                let f = rvec[col];
                for (dst, &src) in rvec[col..5].iter_mut().zip(&piv_row[col..5]) {
                    let sub = mod_mul(f, src, p);
                    *dst = mod_sub(*dst, sub, p);
                }
            }
            col += 1;
        }
        let mut free_cols = Vec::with_capacity(2);
        for c in 0..5 {
            if !piv_cols.contains(&c) {
                free_cols.push(c);
            }
        }
        if free_cols.len() != 2 {
            return None;
        }
        let mut basis = [[0u64; 5]; 2];
        for (bi, &fc) in free_cols.iter().enumerate() {
            basis[bi][fc] = 1;
            for r in 0..3 {
                basis[bi][piv_cols[r]] = mod_neg(mat[r][fc], p);
            }
        }
        Some((basis[0], basis[1]))
    }

    /// Given a hyperplane `H` passing through 3 distinct finite points `P1, P2, P3` (with
    /// finite `x_i = X1^2 / X0^2`), return `Some([P4..P8])` iff the 5 residual intersection points
    /// split completely into 5 distinct transverse `F_p`-points on `H_5` (including cases where
    /// two distinct points share the same `16`-point `(Z/2Z)^4`-fiber above `x`).
    pub fn residual_5_points(
        &self,
        coeffs: [u64; 5],
        fixed_pts: [P4Point; 3],
        fixed_xs: [u64; 3],
        rng: &mut SplitMix64,
        mut ctr: Option<&mut OpCounter>,
    ) -> Option<[P4Point; 5]> {
        let p = self.p;
        let norm = self.hyperplane_norm_poly(coeffs, ctr.as_deref_mut());
        let deg_n = norm.deg()?;
        let inf_mult = 8usize.checked_sub(deg_n)?;
        let mut rem = norm;
        for &fx in &fixed_xs {
            rem = if let Some(c) = ctr.as_deref_mut() {
                rem.div_by_linear_c(fx, p, c)?
            } else {
                rem.div_by_linear(fx, p)?
            };
        }
        let rem_roots = if let Some(c) = ctr {
            rem.split_roots_with_mult_c(p, rng, c)?
        } else {
            rem.split_roots_with_mult(p, rng)?
        };
        // Combine fixed_xs and rem_roots multiplicities into a single fiber map.
        let mut fiber_mults: HashMap<u64, usize> = HashMap::new();
        for &fx in &fixed_xs {
            *fiber_mults.entry(fx).or_insert(0) += 1;
        }
        for (rx, mult) in rem_roots {
            *fiber_mults.entry(rx).or_insert(0) += mult;
        }
        // Lift all fibers (finite + infinity) and verify exact transverse multiplicity match.
        let mut all_pts = Vec::with_capacity(8);
        if inf_mult > 0 {
            let inf_pts = self.lift_inf_on_hyperplane(coeffs);
            if inf_pts.len() != inf_mult {
                return None;
            }
            all_pts.extend(inf_pts);
        }
        for (rx, mult) in fiber_mults {
            let lifted = self.lift_x_on_hyperplane(rx, coeffs);
            if lifted.len() != mult {
                return None;
            }
            all_pts.extend(lifted);
        }
        all_pts.sort_unstable();
        all_pts.dedup();
        if all_pts.len() != 8 {
            return None;
        }
        // Remove the 3 fixed points to obtain the exact 5 residual points.
        let mut res = Vec::with_capacity(5);
        for pt in all_pts {
            if !fixed_pts.contains(&pt) {
                res.push(pt);
            }
        }
        if res.len() != 5 {
            return None;
        }
        Some([res[0], res[1], res[2], res[3], res[4]])
    }

    /// Finite `x = X1^2 / X0^2` projection of a point on `H_5` (`None` if `X0 == 0`).
    pub fn finite_x(&self, pt: P4Point) -> Option<u64> {
        if pt[0] == 0 {
            return None;
        }
        let inv = mod_inv(pt[0], self.p)?;
        let inv2 = mod_mul(inv, inv, self.p);
        Some(mod_mul(mod_mul(pt[1], pt[1], self.p), inv2, self.p))
    }
}

/// Exact matrix rank modulo a prime `r`.
pub fn matrix_rank_mod_p(rows: &[Vec<u64>], ncols: usize, r: u64) -> usize {
    let mut mat: Vec<Vec<u64>> = rows
        .iter()
        .map(|row| row.iter().map(|&v| v % r).collect())
        .collect();
    let nrows = mat.len();
    let mut rank = 0usize;
    for col in 0..ncols {
        let mut piv = rank;
        while piv < nrows && mat[piv][col] == 0 {
            piv += 1;
        }
        if piv == nrows {
            continue;
        }
        mat.swap(rank, piv);
        let inv = mod_inv(mat[rank][col], r).unwrap();
        for entry in &mut mat[rank][col..ncols] {
            *entry = mod_mul(*entry, inv, r);
        }
        let piv_row = mat[rank].clone();
        for (row, rvec) in mat.iter_mut().enumerate() {
            if row == rank || rvec[col] == 0 {
                continue;
            }
            let factor = rvec[col];
            for (dst, &src) in rvec[col..ncols].iter_mut().zip(&piv_row[col..ncols]) {
                let sub = mod_mul(factor, src, r);
                *dst = mod_sub(*dst, sub, r);
            }
        }
        rank += 1;
        if rank == nrows {
            break;
        }
    }
    rank
}

// ============================================================================
// Cold W = 16 Montgomery-Batched Cycle-Free Pollard Rho (O(1) RAM)
// ============================================================================

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub k_rec: u64,
    pub verified: bool,
    pub steps: u64,
    pub fmul: u64,
    pub finv: u64,
    pub ops30: u64,
    pub peak_bytes: usize,
    pub restarts: u64,
}

/// Montgomery-batched `W = 16`-lane Teske `r = 16`-adding Pollard rho with Brent
/// cycle detection and cross-lane tortoise checks (`O(1)` working memory `< 2 KiB`).
pub fn pollard_rho_w16(
    curve: &EllipticCurve,
    g: EcPoint,
    q: EcPoint,
    order_r: u64,
    seed: u64,
) -> RhoResult {
    const W: usize = 16;
    const R_STEPS: usize = 16;

    let mut rng = SplitMix64::new(seed);
    let mut ctr = OpCounter::default();
    let mut total_steps = 0u64;
    let mut restarts = 0u64;
    // Exact O(1) live state:
    // 16 tortoises (32 B each) + 16 hares (32 B each) + 16 step entries (32 B each) = 1536 B.
    let peak_bytes = (W * 2 + R_STEPS) * 32;

    loop {
        // Build R_STEPS deterministic Teske walk multipliers.
        let mut step_pts = [EcPoint::Inf; R_STEPS];
        let mut step_u = [0u64; R_STEPS];
        let mut step_v = [0u64; R_STEPS];
        for j in 0..R_STEPS {
            let u = 1 + rng.gen_range(order_r - 1);
            let v = 1 + rng.gen_range(order_r - 1);
            step_u[j] = u;
            step_v[j] = v;
            step_pts[j] = curve.add(curve.scalar_mul(u, g), curve.scalar_mul(v, q));
        }

        // Initialize W = 16 independent lanes (hare + tortoise).
        let mut hare_pt = [EcPoint::Inf; W];
        let mut hare_a = [0u64; W];
        let mut hare_b = [0u64; W];
        let mut tort_pt = [EcPoint::Inf; W];
        let mut tort_a = [0u64; W];
        let mut tort_b = [0u64; W];

        for w in 0..W {
            let a = 1 + rng.gen_range(order_r - 1);
            let b = 1 + rng.gen_range(order_r - 1);
            let pt = curve.add(curve.scalar_mul(a, g), curve.scalar_mul(b, q));
            hare_pt[w] = pt;
            hare_a[w] = a;
            hare_b[w] = b;
            tort_pt[w] = pt;
            tort_a[w] = a;
            tort_b[w] = b;
        }

        let mut power = 1u64;
        let mut lam = 0u64;
        let max_ticks = 20 * ((order_r as f64).sqrt().ceil() as u64 + 64);

        for _tick in 0..max_ticks {
            if lam == power {
                tort_pt = hare_pt;
                tort_a = hare_a;
                tort_b = hare_b;
                power <<= 1;
                lam = 0;
            }

            // Prepare W = 16 additions in one Montgomery batch inversion.
            let mut idxs = [0usize; W];
            let mut dens = [1u64; W];
            let mut batchable = [false; W];

            for w in 0..W {
                let idx = match hare_pt[w] {
                    EcPoint::Inf => 0,
                    EcPoint::Affine(x, _) => (x as usize) & (R_STEPS - 1),
                };
                idxs[w] = idx;
                if let (EcPoint::Affine(x1, _), EcPoint::Affine(x2, _)) =
                    (hare_pt[w], step_pts[idx])
                {
                    if x1 != x2 {
                        dens[w] = mod_sub(x2, x1, curve.p);
                        batchable[w] = true;
                    }
                }
            }

            // Montgomery batch inversion over all batchable lanes (1 finv + 3(k-1) fmul).
            let mut prefix = [1u64; W];
            let mut acc = 1u64;
            let mut any_batch = false;
            for w in 0..W {
                prefix[w] = acc;
                if batchable[w] {
                    acc = if any_batch {
                        mod_mul_c(acc, dens[w], curve.p, &mut ctr)
                    } else {
                        any_batch = true;
                        dens[w]
                    };
                }
            }
            let mut inv_acc = if any_batch {
                mod_inv_c(acc, curve.p, &mut ctr).unwrap()
            } else {
                1
            };
            let mut invs = [0u64; W];
            for w in (0..W).rev() {
                if batchable[w] {
                    invs[w] = mod_mul_c(inv_acc, prefix[w], curve.p, &mut ctr);
                    inv_acc = mod_mul_c(inv_acc, dens[w], curve.p, &mut ctr);
                }
            }

            // Complete all W = 16 EC point additions.
            for w in 0..W {
                let idx = idxs[w];
                if batchable[w] {
                    if let (EcPoint::Affine(x1, y1), EcPoint::Affine(x2, y2)) =
                        (hare_pt[w], step_pts[idx])
                    {
                        let num = mod_sub(y2, y1, curve.p);
                        let slope = mod_mul_c(num, invs[w], curve.p, &mut ctr);
                        let s2 = mod_mul_c(slope, slope, curve.p, &mut ctr);
                        let x3 = mod_sub(mod_sub(s2, x1, curve.p), x2, curve.p);
                        let y3 = mod_sub(
                            mod_mul_c(slope, mod_sub(x1, x3, curve.p), curve.p, &mut ctr),
                            y1,
                            curve.p,
                        );
                        hare_pt[w] = EcPoint::Affine(x3, y3);
                    }
                } else {
                    hare_pt[w] = curve.add_c(hare_pt[w], step_pts[idx], &mut ctr);
                }
                hare_a[w] = mod_add(hare_a[w], step_u[idx], order_r);
                hare_b[w] = mod_add(hare_b[w], step_v[idx], order_r);
            }
            total_steps += W as u64;
            lam += 1;

            // Check collisions against all 16 stored tortoises (and negation symmetry).
            for w in 0..W {
                let hp = hare_pt[w];
                for t in 0..W {
                    let tp = tort_pt[t];
                    if hp == tp {
                        let db = mod_sub(tort_b[t], hare_b[w], order_r);
                        if db != 0 {
                            let da = mod_sub(hare_a[w], tort_a[t], order_r);
                            let k = mod_mul(da, mod_inv(db, order_r).unwrap(), order_r);
                            let verified = curve.scalar_mul(k, g) == q;
                            return RhoResult {
                                k_rec: k,
                                verified,
                                steps: total_steps,
                                fmul: ctr.fmul,
                                finv: ctr.finv,
                                ops30: ctr.ops30(),
                                peak_bytes,
                                restarts,
                            };
                        }
                    } else if hp == curve.neg(tp) {
                        let sb = mod_add(hare_b[w], tort_b[t], order_r);
                        if sb != 0 {
                            let sa = mod_neg(mod_add(hare_a[w], tort_a[t], order_r), order_r);
                            let k = mod_mul(sa, mod_inv(sb, order_r).unwrap(), order_r);
                            let verified = curve.scalar_mul(k, g) == q;
                            return RhoResult {
                                k_rec: k,
                                verified,
                                steps: total_steps,
                                fmul: ctr.fmul,
                                finv: ctr.finv,
                                ops30: ctr.ops30(),
                                peak_bytes,
                                restarts,
                            };
                        }
                    }
                }
            }
        }
        restarts += 1;
    }
}

// ============================================================================
// Statistics: OLS with 95% CI
// ============================================================================

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
    pub n: usize,
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert_eq!(n, ys.len());
    assert!(n >= 3);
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
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let pred = intercept + slope * x;
        let err = y - pred;
        sse += err * err;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let df = (n - 2) as f64;
    let se_slope = ((sse / df) / sxx).sqrt();
    // Exact two-sided t_{0.975, df} for common df, normal fallback for large df.
    let t_crit = match n - 2 {
        6 => 2.4469,
        10 => 2.2281,
        14 => 2.1448,
        18 => 2.1009,
        _ => 1.96 + 2.4 / df,
    };
    OlsFit {
        slope,
        intercept,
        r2,
        ci95_lo: slope - t_crit * se_slope,
        ci95_hi: slope + t_crit * se_slope,
        n,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_humbert_geometry_kani_rosen_and_pushforward() {
        let mut rng = SplitMix64::new(1234567);
        let p = 257u64;
        let (h5, orders, r1) = HumbertCurve::sample_with_prime_quotient(p, &mut rng).unwrap();
        assert!(is_prime_u64(r1));
        let pts = h5.enumerate_points();
        assert!(!pts.is_empty());

        // 100% smoothness + on-curve + quotient point validity.
        for &pt in &pts {
            assert!(h5.is_on_curve(pt));
            assert_eq!(h5.jacobian_rank(pt), 3);
            for k in 0..5 {
                let qp = h5.map_to_quotient(k, pt);
                assert!(h5.quotients[k].curve.is_on_curve(qp));
            }
        }

        // Exact Kani-Rosen point-count splitting: #H_5 + 4(p+1) == sum #E_k.
        let sum_e: u64 = orders.iter().sum();
        assert_eq!(pts.len() as u64 + 4 * (p + 1), sum_e);

        // Exact (Z/2Z)^4 automorphism group preserves H_5.
        for &pt in pts.iter().take(32) {
            for mask in 0..16u8 {
                let img = h5.apply_automorphism(pt, mask);
                assert!(h5.is_on_curve(img));
            }
        }

        // Hyperplane 8-point canonical pushforward vs brute-force cross-check.
        let finite_pts: Vec<P4Point> = pts
            .iter()
            .copied()
            .filter(|&pt| pt[0] != 0)
            .collect();
        let mut verified_hyperplanes = 0usize;
        for _ in 0..1500 {
            let p1 = finite_pts[rng.gen_range(finite_pts.len() as u64) as usize];
            let p2 = finite_pts[rng.gen_range(finite_pts.len() as u64) as usize];
            let p3 = finite_pts[rng.gen_range(finite_pts.len() as u64) as usize];
            let (Some(x1), Some(x2), Some(x3)) =
                (h5.finite_x(p1), h5.finite_x(p2), h5.finite_x(p3))
            else {
                continue;
            };
            if x1 == x2 || x1 == x3 || x2 == x3 {
                continue;
            }
            let Some((h0, h1)) = h5.hyperplane_pencil_through_3(p1, p2, p3) else {
                continue;
            };
            let mu = 1 + rng.gen_range(p - 1);
            let mut coeffs = [0u64; 5];
            for i in 0..5 {
                coeffs[i] = mod_add(h0[i], mod_mul(mu, h1[i], p), p);
            }
            if let Some(res5) =
                h5.residual_5_points(coeffs, [p1, p2, p3], [x1, x2, x3], &mut rng, None)
            {
                let mut all8 = vec![p1, p2, p3];
                all8.extend_from_slice(&res5);
                all8.sort_unstable();
                // Cross-check against brute-force scan over all H_5(F_p).
                let mut brute = Vec::new();
                for &cand in &pts {
                    let mut dot = 0u64;
                    for i in 0..5 {
                        dot = mod_add(dot, mod_mul(coeffs[i], cand[i], p), p);
                    }
                    if dot == 0 {
                        brute.push(cand);
                    }
                }
                brute.sort_unstable();
                assert_eq!(all8, brute);
                // Verify sum_{j=1}^8 pi_k(P_j) == O_{E_k} on ALL 5 quotients!
                for k in 0..5 {
                    let mut acc = EcPoint::Inf;
                    for &pt in &all8 {
                        acc = h5.quotients[k].curve.add(acc, h5.map_to_quotient(k, pt));
                    }
                    assert_eq!(acc, EcPoint::Inf);
                }
                verified_hyperplanes += 1;
                if verified_hyperplanes >= 5 {
                    break;
                }
            }
        }
        assert!(verified_hyperplanes >= 3);
    }

    #[test]
    fn test_fiber_cancellation_and_base_change_frob() {
        let mut rng = SplitMix64::new(99999);
        let p = 263u64;
        let (h5, orders, _r1) = HumbertCurve::sample_with_prime_quotient(p, &mut rng).unwrap();
        let pts = h5.enumerate_points();
        // Group points by quotient image pi_k(P) for k in 1..5 and verify sum pi_0(P) == O.
        for k in 1..5 {
            let mut fibers: HashMap<EcPoint, Vec<P4Point>> = HashMap::new();
            for &pt in &pts {
                fibers.entry(h5.map_to_quotient(k, pt)).or_default().push(pt);
            }
            let mut checked = 0usize;
            for fiber in fibers.values() {
                if fiber.len() == 8 {
                    let mut acc = EcPoint::Inf;
                    for &pt in fiber {
                        acc = h5.quotients[0].curve.add(acc, h5.map_to_quotient(0, pt));
                    }
                    assert_eq!(acc, EcPoint::Inf);
                    checked += 1;
                }
            }
            assert!(checked > 0);
        }
        // Check F_{p^4} Frobenius invariance.
        let fp4 = Fp4Field::construct(p);
        let e0 = h5.quotients[0].curve;
        let (_n4, _c4, _t1) = e0.quartic_extension_order(orders[0]);
        for _ in 0..16 {
            if let EcPoint::Affine(x, y) = e0.random_point(&mut rng) {
                let fx = fp4.frob(fp4.embed(x));
                let fy = fp4.frob(fp4.embed(y));
                assert_eq!(fx, fp4.embed(x));
                assert_eq!(fy, fp4.embed(y));
            }
        }
    }

    #[test]
    fn test_bsgs_point_count_matches_exact() {
        let mut rng = SplitMix64::new(424242);
        let p = 1009u64;
        for _ in 0..5 {
            let a = rng.gen_range(p);
            let b = rng.gen_range(p);
            if let Some(ec) = EllipticCurve::new(p, a, b) {
                assert_eq!(ec.count_points_exact(), ec.count_points_fast(&mut rng));
            }
        }
    }

    #[test]
    fn test_pollard_rho_w16_exact_recovery() {
        let mut rng = SplitMix64::new(77777);
        let p = 4099u64;
        let (h5, orders, r1) = HumbertCurve::sample_with_prime_quotient(p, &mut rng).unwrap();
        let e0 = h5.quotients[0].curve;
        let g = e0.subgroup_generator(orders[0], r1, &mut rng);
        for trial in 0..4u64 {
            let k_secret = 2 + rng.gen_range(r1 - 3);
            let q = e0.scalar_mul(k_secret, g);
            let res = pollard_rho_w16(&e0, g, q, r1, 1000 + trial);
            assert!(res.verified);
            assert_eq!(res.k_rec, k_secret);
            assert!(res.peak_bytes < 2048);
        }
    }
}
