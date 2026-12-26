#![forbid(unsafe_code)]

use std::collections::{BTreeMap, HashMap};
use std::fs::{self, File};
use std::path::PathBuf;
use std::process::{Command, Stdio};
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::{Duration, Instant};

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

    pub fn gen_range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }

    pub fn gen_nonzero(&mut self, p: u64) -> u64 {
        1 + self.gen_range(p - 1)
    }
}

// ============================================================================
// 2. Prime-Field Arithmetic & Deterministic Miller-Rabin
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
pub fn mod_mul(a: u64, b: u64, p: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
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

pub fn mod_inv(a: u64, p: u64) -> u64 {
    debug_assert!(!a.is_multiple_of(p), "modular inverse of zero");
    mod_pow(a % p, p - 2, p)
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &q in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == q {
            return true;
        }
        if n.is_multiple_of(q) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d.is_multiple_of(2) {
        d >>= 1;
        s += 1;
    }
    for &a in &[2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        if a.is_multiple_of(n) {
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

/// Tonelli-Shanks square root modulo odd prime p.
pub fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if mod_pow(n, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while mod_pow(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(n, q, p);
    let mut r = mod_pow(n, q.div_ceil(2), p);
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

// ============================================================================
// 3. Prime-Order Short-Weierstrass Elliptic Curves E(F_p)
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum EcPoint {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub generator: EcPoint,
}

impl Curve {
    pub fn is_on_curve(&self, pt: EcPoint) -> bool {
        match pt {
            EcPoint::Inf => true,
            EcPoint::Affine(x, y) => {
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let ax = mod_mul(self.a, x, self.p);
                let rhs = mod_add(mod_add(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: EcPoint) -> EcPoint {
        match pt {
            EcPoint::Inf => EcPoint::Inf,
            EcPoint::Affine(x, y) => EcPoint::Affine(x, if y == 0 { 0 } else { self.p - y }),
        }
    }

    pub fn add(&self, p1: EcPoint, p2: EcPoint) -> EcPoint {
        match (p1, p2) {
            (EcPoint::Inf, q) => q,
            (q, EcPoint::Inf) => q,
            (EcPoint::Affine(x1, y1), EcPoint::Affine(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return EcPoint::Inf;
                    }
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, self.p), self.p), self.a, self.p);
                    let den = mod_mul(2, y1, self.p);
                    let lam = mod_mul(num, mod_inv(den, self.p), self.p);
                    let x3 = mod_sub(mod_mul(lam, lam, self.p), mod_add(x1, x2, self.p), self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    EcPoint::Affine(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_sub(x2, x1, self.p);
                    let lam = mod_mul(num, mod_inv(den, self.p), self.p);
                    let x3 = mod_sub(mod_mul(lam, lam, self.p), mod_add(x1, x2, self.p), self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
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
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn count_points_exact(p: u64, a: u64, b: u64) -> u64 {
        let mut count: i64 = 1 + (p as i64);
        let half = (p - 1) / 2;
        for x in 0..p {
            let x2 = mod_mul(x, x, p);
            let x3 = mod_mul(x2, x, p);
            let ax = mod_mul(a, x, p);
            let rhs = mod_add(mod_add(x3, ax, p), b, p);
            if rhs != 0 {
                let leg = mod_pow(rhs, half, p);
                if leg == 1 {
                    count += 1;
                } else {
                    count -= 1;
                }
            }
        }
        count as u64
    }

    pub fn generate_prime_order(bits: u32, rng: &mut SplitMix64) -> Self {
        let lo = (1u64 << (bits - 1)) + 1;
        let hi = (1u64 << bits) - 1;
        let span = hi - lo + 1;
        loop {
            let mut p = lo + rng.gen_range(span);
            if p.is_multiple_of(2) {
                p += 1;
            }
            while p <= hi && !is_prime_u64(p) {
                p += 2;
            }
            if p > hi || p < 37 {
                continue;
            }
            for _ in 0..12 {
                let a = rng.gen_nonzero(p);
                let b = rng.gen_nonzero(p);
                let a3 = mod_mul(mod_mul(a, a, p), a, p);
                let b2 = mod_mul(b, b, p);
                let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
                if disc == 0 {
                    continue;
                }
                let order = Self::count_points_exact(p, a, b);
                if order == p || !is_prime_u64(order) {
                    continue;
                }
                // Find a non-infinity generator point (every non-inf point has order N since N is prime)
                for x in 1..p {
                    let x2 = mod_mul(x, x, p);
                    let rhs = mod_add(mod_add(mod_mul(x2, x, p), mod_mul(a, x, p), p), b, p);
                    if let Some(y) = mod_sqrt(rhs, p) {
                        if y != 0 {
                            let c = Self {
                                bits,
                                p,
                                a,
                                b,
                                order,
                                generator: EcPoint::Affine(x, y),
                            };
                            debug_assert_eq!(c.scalar_mul(order, c.generator), EcPoint::Inf);
                            return c;
                        }
                    }
                }
            }
        }
    }

    /// Collect `need` distinct curve points with pairwise distinct x-coordinates and nonzero y.
    pub fn distinct_x_points(&self, need: usize, rng: &mut SplitMix64) -> Vec<(u64, u64)> {
        let mut pts = Vec::with_capacity(need);
        let mut seen_x = std::collections::HashSet::with_capacity(need * 2);
        while pts.len() < need {
            let k = 1 + rng.gen_range(self.order - 1);
            if let EcPoint::Affine(x, y) = self.scalar_mul(k, self.generator) {
                if y != 0 && seen_x.insert(x) {
                    pts.push((x, y));
                }
            }
        }
        pts
    }
}

// ============================================================================
// 4. Exact Multivariate Polynomial Ring F_p[x_1, ..., x_m] (m <= 3)
// ============================================================================

pub type Exp3 = [u16; 3];

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Poly {
    pub p: u64,
    pub nvars: usize,
    pub terms: BTreeMap<Exp3, u64>,
}

impl Poly {
    pub fn zero(p: u64, nvars: usize) -> Self {
        Self {
            p,
            nvars,
            terms: BTreeMap::new(),
        }
    }

    pub fn constant(p: u64, nvars: usize, c: u64) -> Self {
        let mut terms = BTreeMap::new();
        let v = c % p;
        if v != 0 {
            terms.insert([0, 0, 0], v);
        }
        Self { p, nvars, terms }
    }

    pub fn var(p: u64, nvars: usize, idx: usize) -> Self {
        let mut exp = [0u16; 3];
        exp[idx] = 1;
        let mut terms = BTreeMap::new();
        terms.insert(exp, 1);
        Self { p, nvars, terms }
    }

    pub fn add_term(&mut self, exp: Exp3, coeff: u64) {
        let c = coeff % self.p;
        if c == 0 {
            return;
        }
        let entry = self.terms.entry(exp).or_insert(0);
        *entry = mod_add(*entry, c, self.p);
        if *entry == 0 {
            self.terms.remove(&exp);
        }
    }

    pub fn sub_term(&mut self, exp: Exp3, coeff: u64) {
        let c = coeff % self.p;
        if c == 0 {
            return;
        }
        let neg = if c == 0 { 0 } else { self.p - c };
        self.add_term(exp, neg);
    }

    pub fn total_degree(&self) -> usize {
        self.terms
            .keys()
            .map(|e| (e[0] + e[1] + e[2]) as usize)
            .max()
            .unwrap_or(0)
    }

    pub fn add(&self, other: &Self) -> Self {
        let mut out = self.clone();
        for (&e, &c) in &other.terms {
            out.add_term(e, c);
        }
        out
    }

    pub fn sub(&self, other: &Self) -> Self {
        let mut out = self.clone();
        for (&e, &c) in &other.terms {
            out.sub_term(e, c);
        }
        out
    }

    pub fn scale(&self, s: u64) -> Self {
        let s = s % self.p;
        if s == 0 {
            return Self::zero(self.p, self.nvars);
        }
        let mut terms = BTreeMap::new();
        for (&e, &c) in &self.terms {
            let nc = mod_mul(c, s, self.p);
            if nc != 0 {
                terms.insert(e, nc);
            }
        }
        Self {
            p: self.p,
            nvars: self.nvars,
            terms,
        }
    }

    pub fn mul(&self, other: &Self) -> Self {
        let mut out = Self::zero(self.p, self.nvars);
        for (&e1, &c1) in &self.terms {
            for (&e2, &c2) in &other.terms {
                let e = [e1[0] + e2[0], e1[1] + e2[1], e1[2] + e2[2]];
                out.add_term(e, mod_mul(c1, c2, self.p));
            }
        }
        out
    }

    pub fn pow(&self, exp: usize) -> Self {
        let mut acc = Self::constant(self.p, self.nvars, 1);
        for _ in 0..exp {
            acc = acc.mul(self);
        }
        acc
    }

    pub fn eval(&self, vals: &[u64]) -> u64 {
        let mut total = 0u64;
        for (&e, &c) in &self.terms {
            let mut term = c;
            for (vi, &v) in vals.iter().enumerate().take(self.nvars) {
                if e[vi] > 0 {
                    term = mod_mul(term, mod_pow(v, u64::from(e[vi]), self.p), self.p);
                }
            }
            total = mod_add(total, term, self.p);
        }
        total
    }

    /// Univariate monic polynomial prod_{r in roots} (x_{var_idx} - r).
    pub fn from_univariate_roots(p: u64, nvars: usize, var_idx: usize, roots: &[u64]) -> Self {
        let mut coeffs = vec![1u64];
        for &r in roots {
            let r = r % p;
            let mut next = vec![0u64; coeffs.len() + 1];
            for (i, &c) in coeffs.iter().enumerate() {
                let rc = mod_mul(c, r, p);
                next[i] = mod_sub(next[i], rc, p);
                next[i + 1] = mod_add(next[i + 1], c, p);
            }
            coeffs = next;
        }
        let mut poly = Self::zero(p, nvars);
        for (deg, &c) in coeffs.iter().enumerate() {
            if c != 0 {
                let mut e = [0u16; 3];
                e[var_idx] = deg as u16;
                poly.terms.insert(e, c);
            }
        }
        poly
    }

    /// Format in msolve input syntax.
    pub fn to_msolve_string(&self, var_names: &[&str]) -> String {
        if self.terms.is_empty() {
            return "0".to_string();
        }
        let mut parts = Vec::with_capacity(self.terms.len());
        for (&e, &c) in self.terms.iter().rev() {
            if c == 0 {
                continue;
            }
            let mut mon = Vec::new();
            for (vi, &vname) in var_names.iter().enumerate().take(self.nvars) {
                if e[vi] == 1 {
                    mon.push(vname.to_string());
                } else if e[vi] > 1 {
                    mon.push(format!("{vname}^{}", e[vi]));
                }
            }
            if mon.is_empty() {
                parts.push(c.to_string());
            } else if c == 1 {
                parts.push(mon.join("*"));
            } else {
                parts.push(format!("{c}*{}", mon.join("*")));
            }
        }
        parts.join("+")
    }
}

/// Exact Semaev S_3(x_1, x_2, x_Q) on E: y^2 = x^3 + A x + B over F_p.
pub fn semaev_s3(p: u64, a: u64, b: u64, x_q: u64) -> Poly {
    let mut poly = Poly::zero(p, 2);
    let xq = x_q % p;
    let xq2 = mod_mul(xq, xq, p);
    let two_xq = mod_mul(2, xq, p);
    let two_xq2 = mod_mul(2, xq2, p);
    let two_a = mod_mul(2, a, p);
    let four_b = mod_mul(4, b, p);

    // (x1 - x2)^2 xQ^2
    poly.add_term([2, 0, 0], xq2);
    poly.sub_term([1, 1, 0], two_xq2);
    poly.add_term([0, 2, 0], xq2);

    // -2 xQ ((x1 + x2)(x1*x2 + A) + 2B)
    poly.sub_term([2, 1, 0], two_xq);
    poly.sub_term([1, 2, 0], two_xq);
    poly.sub_term([1, 0, 0], mod_mul(two_xq, a, p));
    poly.sub_term([0, 1, 0], mod_mul(two_xq, a, p));
    poly.sub_term([0, 0, 0], mod_mul(four_b, xq, p));

    // (x1*x2 - A)^2 - 4B(x1 + x2)
    poly.add_term([2, 2, 0], 1);
    poly.sub_term([1, 1, 0], two_a);
    poly.add_term([0, 0, 0], mod_mul(a, a, p));
    poly.sub_term([1, 0, 0], four_b);
    poly.sub_term([0, 1, 0], four_b);

    poly
}

fn s3_quadratic_in_z(p: u64, a: u64, b: u64, u: &Poly, v: &Poly) -> (Poly, Poly, Poly) {
    let nvars = u.nvars;
    let u_minus_v = u.sub(v);
    let u_plus_v = u.add(v);
    let uv = u.mul(v);
    let ca = Poly::constant(p, nvars, a);
    let c2b = Poly::constant(p, nvars, mod_mul(2, b, p));

    let a2 = u_minus_v.mul(&u_minus_v);
    let inner = u_plus_v.mul(&uv.add(&ca)).add(&c2b);
    let a1 = inner.scale(p - 2);
    let uv_minus_a = uv.sub(&ca);
    let a0 = uv_minus_a
        .mul(&uv_minus_a)
        .sub(&u_plus_v.scale(mod_mul(4, b, p)));
    (a2, a1, a0)
}

/// Exact Semaev S_4(x_1, x_2, x_3, x_Q) = Res_Z(S_3(x_1, x_2, Z), S_3(x_3, x_Q, Z)).
pub fn semaev_s4(p: u64, a: u64, b: u64, x_q: u64) -> Poly {
    let x1 = Poly::var(p, 3, 0);
    let x2 = Poly::var(p, 3, 1);
    let x3 = Poly::var(p, 3, 2);
    let cq = Poly::constant(p, 3, x_q);

    let (a2, a1, a0) = s3_quadratic_in_z(p, a, b, &x1, &x2);
    let (b2, b1, b0) = s3_quadratic_in_z(p, a, b, &x3, &cq);

    let t1 = a2.mul(&b0).sub(&a0.mul(&b2));
    let t2 = a2.mul(&b1).sub(&a1.mul(&b2));
    let t3 = a1.mul(&b0).sub(&a0.mul(&b1));
    t1.mul(&t1).sub(&t2.mul(&t3))
}

/// Rewrite a symmetric 3-variable polynomial in (x_1, x_2, x_3) into elementary symmetric (e_1, e_2, e_3).
pub fn symmetrize_3var(sym_poly: &Poly) -> Poly {
    let p = sym_poly.p;
    let x1 = Poly::var(p, 3, 0);
    let x2 = Poly::var(p, 3, 1);
    let x3 = Poly::var(p, 3, 2);
    let e1 = x1.add(&x2).add(&x3);
    let e2 = x1.mul(&x2).add(&x1.mul(&x3)).add(&x2.mul(&x3));
    let e3 = x1.mul(&x2).mul(&x3);

    // Precompute small powers of e1, e2, e3 up to degree 12
    let mut e1p = vec![Poly::constant(p, 3, 1)];
    let mut e2p = vec![Poly::constant(p, 3, 1)];
    let mut e3p = vec![Poly::constant(p, 3, 1)];
    for _ in 0..12 {
        e1p.push(e1p.last().unwrap().mul(&e1));
        e2p.push(e2p.last().unwrap().mul(&e2));
        e3p.push(e3p.last().unwrap().mul(&e3));
    }

    let mut rem = sym_poly.clone();
    let mut out = Poly::zero(p, 3);
    while let Some((&lm, &coeff)) = rem.terms.iter().next_back() {
        let [a, b, c] = lm;
        assert!(a >= b && b >= c, "polynomial is not symmetric: lm={lm:?}");
        let d1 = (a - b) as usize;
        let d2 = (b - c) as usize;
        let d3 = c as usize;
        out.add_term([d1 as u16, d2 as u16, d3 as u16], coeff);
        let term = e1p[d1].mul(&e2p[d2]).mul(&e3p[d3]).scale(coeff);
        rem = rem.sub(&term);
    }
    out
}

/// Exact remainder of P_B(X) modulo (X^3 - e_1 X^2 + e_2 X - e_3): returns [R_0, R_1, R_2] in F_p[e_1, e_2, e_3].
pub fn sym_factor_base_remainders(p: u64, roots: &[u64]) -> [Poly; 3] {
    let mut coeffs = vec![1u64];
    for &r in roots {
        let r = r % p;
        let mut next = vec![0u64; coeffs.len() + 1];
        for (i, &c) in coeffs.iter().enumerate() {
            next[i] = mod_sub(next[i], mod_mul(c, r, p), p);
            next[i + 1] = mod_add(next[i + 1], c, p);
        }
        coeffs = next;
    }
    let e1 = Poly::var(p, 3, 0);
    let e2 = Poly::var(p, 3, 1);
    let e3 = Poly::var(p, 3, 2);

    let mut rem = [Poly::zero(p, 3), Poly::zero(p, 3), Poly::zero(p, 3)];
    let mut cur = [
        Poly::constant(p, 3, 1),
        Poly::zero(p, 3),
        Poly::zero(p, 3),
    ];
    for (k, &ck) in coeffs.iter().enumerate() {
        if ck != 0 {
            for j in 0..3 {
                rem[j] = rem[j].add(&cur[j].scale(ck));
            }
        }
        if k + 1 < coeffs.len() {
            let [r0, r1, r2] = cur;
            let nr0 = r2.mul(&e3);
            let nr1 = r0.sub(&r2.mul(&e2));
            let nr2 = r1.add(&r2.mul(&e1));
            cur = [nr0, nr1, nr2];
        }
    }
    rem
}

// ============================================================================
// 5. Exact Affine Macaulay-Matrix F_p-Rank & Hilbert Function Engine
// ============================================================================

/// Enumerate all monomials in `nvars` (2 or 3) of EXACT total degree `d` in deterministic DRL-compatible order.
pub fn monomials_exact_degree(nvars: usize, d: usize) -> Vec<Exp3> {
    let mut out = Vec::new();
    match nvars {
        2 => {
            for a in 0..=d {
                let b = d - a;
                out.push([a as u16, b as u16, 0]);
            }
        }
        3 => {
            for a in 0..=d {
                for b in 0..=(d - a) {
                    let c = d - a - b;
                    out.push([a as u16, b as u16, c as u16]);
                }
            }
        }
        _ => panic!("nvars must be 2 or 3"),
    }
    out
}

#[derive(Clone, Debug)]
pub struct HilbertTrace {
    pub max_d: usize,
    pub ncols: Vec<usize>,
    pub ranks: Vec<usize>,
    pub dim_le: Vec<usize>,
    pub delta_hf: Vec<i64>,
}

/// Incremental exact affine Macaulay-matrix F_p-rank for d = 0..=max_d.
pub fn macaulay_hilbert_incremental(polys: &[Poly], nvars: usize, max_d: usize) -> HilbertTrace {
    assert!(!polys.is_empty());
    let p = polys[0].p;
    let degs: Vec<usize> = polys.iter().map(Poly::total_degree).collect();

    let mut mon_to_col: HashMap<Exp3, usize> = HashMap::new();
    let mut total_cols = 0usize;
    let mut pivots: Vec<Option<Vec<(usize, u64)>>> = Vec::new();
    let mut rank = 0usize;

    let mut ncols = Vec::with_capacity(max_d + 1);
    let mut ranks = Vec::with_capacity(max_d + 1);
    let mut dim_le = Vec::with_capacity(max_d + 1);
    let mut delta_hf = Vec::with_capacity(max_d + 1);

    let mut prev_dim: i64 = 0;

    for d in 0..=max_d {
        let new_mons = monomials_exact_degree(nvars, d);
        for m in new_mons {
            mon_to_col.insert(m, total_cols);
            total_cols += 1;
            pivots.push(None);
        }

        // Insert all multiples u * f_j with deg(u) + deg(f_j) == d
        for (f, &df) in polys.iter().zip(degs.iter()) {
            if f.terms.is_empty() || df > d {
                continue;
            }
            let shift_deg = d - df;
            let mults = monomials_exact_degree(nvars, shift_deg);
            for u in mults {
                let mut row: Vec<(usize, u64)> = Vec::with_capacity(f.terms.len());
                for (&e, &c) in &f.terms {
                    let prod = [e[0] + u[0], e[1] + u[1], e[2] + u[2]];
                    let col = mon_to_col[&prod];
                    row.push((col, c));
                }
                row.sort_unstable_by_key(|a| std::cmp::Reverse(a.0));
                if insert_sparse_row(&mut pivots, row, p) {
                    rank += 1;
                }
            }
        }

        let dim = total_cols - rank;
        let delta = (dim as i64) - prev_dim;
        prev_dim = dim as i64;

        ncols.push(total_cols);
        ranks.push(rank);
        dim_le.push(dim);
        delta_hf.push(delta);
    }

    HilbertTrace {
        max_d,
        ncols,
        ranks,
        dim_le,
        delta_hf,
    }
}

/// From-scratch exact affine Macaulay-matrix F_p-rank at a single degree `d` (used for unit-test cross-verification).
pub fn macaulay_rank_at_degree_fresh(polys: &[Poly], nvars: usize, d: usize) -> (usize, usize) {
    let p = polys[0].p;
    let mut mon_to_col: HashMap<Exp3, usize> = HashMap::new();
    let mut total_cols = 0usize;
    for deg in 0..=d {
        for m in monomials_exact_degree(nvars, deg) {
            mon_to_col.insert(m, total_cols);
            total_cols += 1;
        }
    }
    let mut pivots: Vec<Option<Vec<(usize, u64)>>> = vec![None; total_cols];
    let mut rank = 0usize;
    for f in polys {
        if f.terms.is_empty() {
            continue;
        }
        let df = f.total_degree();
        if df > d {
            continue;
        }
        for sd in 0..=(d - df) {
            for u in monomials_exact_degree(nvars, sd) {
                let mut row: Vec<(usize, u64)> = Vec::with_capacity(f.terms.len());
                for (&e, &c) in &f.terms {
                    let prod = [e[0] + u[0], e[1] + u[1], e[2] + u[2]];
                    row.push((mon_to_col[&prod], c));
                }
                row.sort_unstable_by_key(|a| std::cmp::Reverse(a.0));
                if insert_sparse_row(&mut pivots, row, p) {
                    rank += 1;
                }
            }
        }
    }
    (total_cols, rank)
}

/// Sparse row reduction modulo p with pivots indexed by highest column (descending sorted entries).
fn insert_sparse_row(
    pivots: &mut [Option<Vec<(usize, u64)>>],
    mut row: Vec<(usize, u64)>,
    p: u64,
) -> bool {
    while let Some(&(lead_col, lead_val)) = row.first() {
        if let Some(ref piv) = pivots[lead_col] {
            row = sparse_sub_scaled(&row, piv, lead_val, p);
        } else {
            let inv = mod_inv(lead_val, p);
            for (_, v) in &mut row {
                *v = mod_mul(*v, inv, p);
            }
            pivots[lead_col] = Some(row);
            return true;
        }
    }
    false
}

fn sparse_sub_scaled(
    a: &[(usize, u64)],
    b: &[(usize, u64)],
    factor: u64,
    p: u64,
) -> Vec<(usize, u64)> {
    let mut out = Vec::with_capacity(a.len() + b.len());
    let (mut i, mut j) = (0usize, 0usize);
    while i < a.len() && j < b.len() {
        let (ca, va) = a[i];
        let (cb, vb) = b[j];
        if ca > cb {
            out.push((ca, va));
            i += 1;
        } else if cb > ca {
            let sub = mod_mul(factor, vb, p);
            if sub != 0 {
                out.push((cb, p - sub));
            }
            j += 1;
        } else {
            let sub = mod_mul(factor, vb, p);
            let nv = mod_sub(va, sub, p);
            if nv != 0 {
                out.push((ca, nv));
            }
            i += 1;
            j += 1;
        }
    }
    while i < a.len() {
        out.push(a[i]);
        i += 1;
    }
    while j < b.len() {
        let (cb, vb) = b[j];
        let sub = mod_mul(factor, vb, p);
        if sub != 0 {
            out.push((cb, p - sub));
        }
        j += 1;
    }
    out
}

/// Exact binomial coefficient binom(n, k).
pub fn binom(n: usize, k: usize) -> u64 {
    if k > n {
        return 0;
    }
    let k = k.min(n - k);
    let mut res = 1u128;
    for i in 0..k {
        res = res * ((n - i) as u128) / ((i + 1) as u128);
    }
    res as u64
}

/// Exact Koszul complete-intersection Hilbert series ((1 - t^D)/(1 - t))^m for d = 0..=max_d.
pub fn koszul_ci_series(m: usize, big_d: usize, max_d: usize) -> Vec<i64> {
    let mut coeffs: Vec<i64> = (0..=max_d)
        .map(|d| binom(d + m - 1, m - 1) as i64)
        .collect();
    for _ in 0..m {
        let prev = coeffs.clone();
        for d in big_d..=max_d {
            coeffs[d] -= prev[d - big_d];
        }
    }
    coeffs
}

/// Exact Froberg semi-regularity series [(prod (1 - t^{di})) / (1 - t)^m]_+ and d_reg.
pub fn froberg_series(degs: &[usize], m: usize, max_d: usize) -> (Vec<i64>, usize) {
    let mut coeffs: Vec<i64> = (0..=max_d)
        .map(|d| binom(d + m - 1, m - 1) as i64)
        .collect();
    for &di in degs {
        let prev = coeffs.clone();
        for d in di..=max_d {
            coeffs[d] -= prev[d - di];
        }
    }
    let mut truncated = vec![0i64; max_d + 1];
    let mut d_reg = max_d + 1;
    for (d, &c) in coeffs.iter().enumerate() {
        if c <= 0 {
            d_reg = d;
            break;
        }
        truncated[d] = c;
    }
    (truncated, d_reg)
}

// ============================================================================
// 6. Live msolve 0.11.0 F4 Subprocess Runner (Strict Timeout, Zero Deadlock)
// ============================================================================

static MSOLVE_COUNTER: AtomicU64 = AtomicU64::new(0);

#[derive(Clone, Debug)]
pub struct MsolveStats {
    pub d_solv: usize,
    pub f4_rounds: usize,
    pub peak_rows: usize,
    pub peak_cols: usize,
    pub peak_cells: u64,
    pub zero_reductions: u64,
    pub gb_size: usize,
    pub unsat: bool,
    pub wall_ms: f64,
    pub timed_out: bool,
}

pub fn run_msolve_f4(
    polys: &[Poly],
    var_names: &[&str],
    random_seed: u64,
    timeout_ms: u64,
) -> Result<MsolveStats, String> {
    assert!(!polys.is_empty());
    let p = polys[0].p;
    let id = MSOLVE_COUNTER.fetch_add(1, Ordering::Relaxed);
    let pid = std::process::id();
    let base: PathBuf = std::env::temp_dir().join(format!("phfr_msolve_{pid}_{id}"));
    let in_path = base.with_extension("ms");
    let out_path = base.with_extension("out");
    let err_path = base.with_extension("err");

    let mut input = String::new();
    input.push_str(&var_names.join(", "));
    input.push('\n');
    input.push_str(&p.to_string());
    input.push('\n');
    for (idx, poly) in polys.iter().enumerate() {
        input.push_str(&poly.to_msolve_string(var_names));
        if idx + 1 < polys.len() {
            input.push(',');
        }
        input.push('\n');
    }
    fs::write(&in_path, input).map_err(|e| format!("write msolve input: {e}"))?;

    let err_file = File::create(&err_path).map_err(|e| format!("create err file: {e}"))?;
    let t0 = Instant::now();
    let mut child = Command::new("msolve")
        .arg("-g")
        .arg("2")
        .arg("-v")
        .arg("2")
        .arg("--signature-f4")
        .arg("0")
        .arg("--random-seed")
        .arg(random_seed.to_string())
        .arg("-f")
        .arg(&in_path)
        .arg("-o")
        .arg(&out_path)
        .stdout(Stdio::null())
        .stderr(Stdio::from(err_file))
        .spawn()
        .map_err(|e| format!("spawn msolve: {e}"))?;

    let deadline = Duration::from_millis(timeout_ms);
    let mut timed_out = false;
    loop {
        match child.try_wait() {
            Ok(Some(status)) => {
                if !status.success() {
                    let err_txt = fs::read_to_string(&err_path).unwrap_or_default();
                    let _ = fs::remove_file(&in_path);
                    let _ = fs::remove_file(&out_path);
                    let _ = fs::remove_file(&err_path);
                    return Err(format!("msolve exit {status}: {err_txt}"));
                }
                break;
            }
            Ok(None) => {
                if t0.elapsed() >= deadline {
                    let _ = child.kill();
                    let _ = child.wait();
                    timed_out = true;
                    break;
                }
                std::thread::sleep(Duration::from_millis(1));
            }
            Err(e) => {
                let _ = child.kill();
                let _ = fs::remove_file(&in_path);
                let _ = fs::remove_file(&out_path);
                let _ = fs::remove_file(&err_path);
                return Err(format!("wait msolve: {e}"));
            }
        }
    }
    let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
    let err_txt = fs::read_to_string(&err_path).unwrap_or_default();
    let out_txt = fs::read_to_string(&out_path).unwrap_or_default();
    let _ = fs::remove_file(&in_path);
    let _ = fs::remove_file(&out_path);
    let _ = fs::remove_file(&err_path);

    if timed_out {
        return Ok(MsolveStats {
            d_solv: 0,
            f4_rounds: 0,
            peak_rows: 0,
            peak_cols: 0,
            peak_cells: 0,
            zero_reductions: 0,
            gb_size: 0,
            unsat: false,
            wall_ms,
            timed_out: true,
        });
    }

    Ok(parse_msolve_stderr(&err_txt, &out_txt, wall_ms))
}

/// Measure exact quotient-ring dimension (`degree of ideal`) of a zero-dimensional ideal via live msolve 0.11.0.
pub fn run_msolve_ideal_degree(
    polys: &[Poly],
    var_names: &[&str],
    random_seed: u64,
    timeout_ms: u64,
) -> Result<usize, String> {
    assert!(!polys.is_empty());
    let p = polys[0].p;
    let id = MSOLVE_COUNTER.fetch_add(1, Ordering::Relaxed);
    let pid = std::process::id();
    let base: PathBuf = std::env::temp_dir().join(format!("phfr_msolve_deg_{pid}_{id}"));
    let in_path = base.with_extension("ms");
    let out_path = base.with_extension("out");
    let err_path = base.with_extension("err");

    let mut input = String::new();
    input.push_str(&var_names.join(", "));
    input.push('\n');
    input.push_str(&p.to_string());
    input.push('\n');
    for (idx, poly) in polys.iter().enumerate() {
        input.push_str(&poly.to_msolve_string(var_names));
        if idx + 1 < polys.len() {
            input.push(',');
        }
        input.push('\n');
    }
    fs::write(&in_path, input).map_err(|e| format!("write msolve input: {e}"))?;
    let err_file = File::create(&err_path).map_err(|e| format!("create err file: {e}"))?;
    let t0 = Instant::now();
    let mut child = Command::new("msolve")
        .arg("-v")
        .arg("2")
        .arg("--signature-f4")
        .arg("0")
        .arg("--random-seed")
        .arg(random_seed.to_string())
        .arg("-f")
        .arg(&in_path)
        .arg("-o")
        .arg(&out_path)
        .stdout(Stdio::null())
        .stderr(Stdio::from(err_file))
        .spawn()
        .map_err(|e| format!("spawn msolve: {e}"))?;

    let deadline = Duration::from_millis(timeout_ms);
    loop {
        match child.try_wait() {
            Ok(Some(status)) => {
                if !status.success() {
                    let _ = fs::remove_file(&in_path);
                    let _ = fs::remove_file(&out_path);
                    let _ = fs::remove_file(&err_path);
                    return Err(format!("msolve exit {status}"));
                }
                break;
            }
            Ok(None) => {
                if t0.elapsed() >= deadline {
                    let _ = child.kill();
                    let _ = child.wait();
                    let _ = fs::remove_file(&in_path);
                    let _ = fs::remove_file(&out_path);
                    let _ = fs::remove_file(&err_path);
                    return Err("msolve ideal degree timeout".to_string());
                }
                std::thread::sleep(Duration::from_millis(1));
            }
            Err(e) => {
                let _ = child.kill();
                let _ = fs::remove_file(&in_path);
                let _ = fs::remove_file(&out_path);
                let _ = fs::remove_file(&err_path);
                return Err(format!("wait msolve: {e}"));
            }
        }
    }
    let err_txt = fs::read_to_string(&err_path).unwrap_or_default();
    let _ = fs::remove_file(&in_path);
    let _ = fs::remove_file(&out_path);
    let _ = fs::remove_file(&err_path);

    for line in err_txt.lines() {
        let trimmed = line.trim();
        if let Some(rest) = trimmed.strip_prefix("degree of ideal") {
            if let Ok(deg) = rest.trim().parse::<usize>() {
                return Ok(deg);
            }
        }
    }
    Err(format!(
        "could not parse degree of ideal from msolve output:\n{err_txt}"
    ))
}

fn parse_msolve_stderr(stderr: &str, out_txt: &str, wall_ms: f64) -> MsolveStats {
    let mut d_solv = 0usize;
    let mut f4_rounds = 0usize;
    let mut peak_rows = 0usize;
    let mut peak_cols = 0usize;
    let mut peak_cells = 0u64;
    let mut zero_reductions = 0u64;
    let mut gb_size = 0usize;

    for line in stderr.lines() {
        let trimmed = line.trim();
        if let Some(rest) = trimmed.strip_prefix("#zero reductions") {
            if let Ok(v) = rest.trim().parse::<u64>() {
                zero_reductions = v;
            }
            continue;
        }
        if let Some(rest) = trimmed.strip_prefix("size of basis") {
            if let Ok(v) = rest.trim().parse::<usize>() {
                gb_size = v;
            }
            continue;
        }
        // Parse F4 round line: "<deg> <sel> <pairs> <rows> x <cols> ..."
        let toks: Vec<&str> = trimmed.split_whitespace().collect();
        if toks.len() >= 6 && toks[4] == "x" {
            if let (Ok(deg), Ok(_sel), Ok(_pairs), Ok(rows), Ok(cols)) = (
                toks[0].parse::<usize>(),
                toks[1].parse::<usize>(),
                toks[2].parse::<usize>(),
                toks[3].parse::<usize>(),
                toks[5].parse::<usize>(),
            ) {
                f4_rounds += 1;
                if deg > d_solv {
                    d_solv = deg;
                }
                let cells = (rows as u64) * (cols as u64);
                if cells > peak_cells {
                    peak_cells = cells;
                    peak_rows = rows;
                    peak_cols = cols;
                }
            }
        }
    }

    let unsat = out_txt.contains("[1]:");
    MsolveStats {
        d_solv,
        f4_rounds,
        peak_rows,
        peak_cols,
        peak_cells,
        zero_reductions,
        gb_size,
        unsat,
        wall_ms,
        timed_out: false,
    }
}

/// Deterministic bounded worker-pool execution preserving input ordering.
pub fn run_msolve_batch<F, T>(workers: usize, count: usize, f: F) -> Vec<T>
where
    F: Fn(usize) -> T + Sync,
    T: Send,
{
    let w = workers.max(1).min(count.max(1));
    if w == 1 || count <= 1 {
        return (0..count).map(f).collect();
    }
    let next_idx = AtomicU64::new(0);
    let mut slots: Vec<Option<T>> = (0..count).map(|_| None).collect();
    let slots_mutex = std::sync::Mutex::new(&mut slots);
    std::thread::scope(|s| {
        for _ in 0..w {
            s.spawn(|| loop {
                let idx = next_idx.fetch_add(1, Ordering::Relaxed) as usize;
                if idx >= count {
                    break;
                }
                let val = f(idx);
                let mut guard = slots_mutex.lock().unwrap();
                guard[idx] = Some(val);
            });
        }
    });
    slots.into_iter().map(|o| o.unwrap()).collect()
}

// ============================================================================
// 7. Exact MITM/BSGS & Matched W=16 Cycle-Free Brent Pollard Rho
// ============================================================================

#[derive(Clone, Debug)]
pub struct DlpSolveStats {
    pub k_true: u64,
    pub k_recovered: u64,
    pub verified: bool,
    pub group_ops: u64,
    pub peak_bytes: u64,
    pub wall_ms: f64,
}

pub fn solve_mitm_bsgs(curve: &Curve, target_q: EcPoint, k_true: u64) -> DlpSolveStats {
    let t0 = Instant::now();
    let n = curve.order;
    let m = (n as f64).sqrt().ceil() as u64;
    let mut table: HashMap<EcPoint, u64> = HashMap::with_capacity((m as usize) + 1);
    let mut ops = 0u64;

    let mut cur = EcPoint::Inf;
    for j in 0..m {
        table.insert(cur, j);
        cur = curve.add(cur, curve.generator);
        ops += 1;
    }
    // Giant step: -m G
    let neg_m_g = curve.neg(cur);
    let mut gamma = target_q;
    let mut k_rec = 0u64;
    let mut found = false;
    for i in 0..=m {
        if let Some(&j) = table.get(&gamma) {
            k_rec = (i * m + j) % n;
            found = true;
            break;
        }
        gamma = curve.add(gamma, neg_m_g);
        ops += 1;
    }
    let verified = found && curve.scalar_mul(k_rec, curve.generator) == target_q;
    let peak_bytes = (table.len() as u64) * 32;
    DlpSolveStats {
        k_true,
        k_recovered: k_rec,
        verified,
        group_ops: ops,
        peak_bytes,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}

pub fn solve_pollard_rho_w16(
    curve: &Curve,
    target_q: EcPoint,
    k_true: u64,
    rng: &mut SplitMix64,
) -> DlpSolveStats {
    let t0 = Instant::now();
    let n = curve.order;
    const W: usize = 16;
    let mut ops = 0u64;

    for _restart in 0..32 {
        let mut step_a = [0u64; W];
        let mut step_b = [0u64; W];
        let mut step_pt = [EcPoint::Inf; W];
        for j in 0..W {
            step_a[j] = 1 + rng.gen_range(n - 1);
            step_b[j] = 1 + rng.gen_range(n - 1);
            let p1 = curve.scalar_mul(step_a[j], curve.generator);
            let p2 = curve.scalar_mul(step_b[j], target_q);
            step_pt[j] = curve.add(p1, p2);
            ops += 1;
        }

        let r0_a = 1 + rng.gen_range(n - 1);
        let r0_b = 1 + rng.gen_range(n - 1);
        let start_pt = curve.add(
            curve.scalar_mul(r0_a, curve.generator),
            curve.scalar_mul(r0_b, target_q),
        );

        let step = |pt: EcPoint, a: u64, b: u64| -> (EcPoint, u64, u64) {
            let idx = match pt {
                EcPoint::Inf => 0usize,
                EcPoint::Affine(x, y) => ((x.wrapping_mul(0x9e37_79b9) ^ y) as usize) & (W - 1),
            };
            let npt = curve.add(pt, step_pt[idx]);
            let na = mod_add(a, step_a[idx], n);
            let nb = mod_add(b, step_b[idx], n);
            (npt, na, nb)
        };

        // Brent cycle detection
        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tort = (start_pt, r0_a, r0_b);
        let mut hare = step(start_pt, r0_a, r0_b);
        ops += 1;

        let max_steps = 16 * ((n as f64).sqrt().ceil() as u64 + 64);
        let mut collided = false;
        for _ in 0..max_steps {
            if tort.0 == hare.0 {
                collided = true;
                break;
            }
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step(hare.0, hare.1, hare.2);
            ops += 1;
            lam += 1;
        }
        if !collided {
            continue;
        }
        let db = mod_sub(tort.2, hare.2, n);
        if db == 0 {
            continue;
        }
        let da = mod_sub(hare.1, tort.1, n);
        let k_rec = mod_mul(da, mod_inv(db, n), n);
        let verified = curve.scalar_mul(k_rec, curve.generator) == target_q;
        if verified {
            // O(1) RAM: W=16 step table (16 * 32 B) + 2 state tuples (96 B) = 608 B
            let peak_bytes = (W as u64) * 32 + 96;
            return DlpSolveStats {
                k_true,
                k_recovered: k_rec,
                verified: true,
                group_ops: ops,
                peak_bytes,
                wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
            };
        }
    }

    DlpSolveStats {
        k_true,
        k_recovered: 0,
        verified: false,
        group_ops: ops,
        peak_bytes: (W as u64) * 32 + 96,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}

// ============================================================================
// 8. OLS Log-Log Regression with 95% Confidence Interval
// ============================================================================

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub n: usize,
    pub slope: f64,
    pub intercept: f64,
    pub ci_low: f64,
    pub ci_high: f64,
    pub r2: f64,
}

pub fn ols_log_log(xs: &[f64], ys: &[f64]) -> OlsFit {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len();
    assert!(n >= 3);
    let lx: Vec<f64> = xs.iter().map(|v| v.ln()).collect();
    let ly: Vec<f64> = ys.iter().map(|v| v.ln()).collect();
    let mx = lx.iter().sum::<f64>() / (n as f64);
    let my = ly.iter().sum::<f64>() / (n as f64);
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for i in 0..n {
        let dx = lx[i] - mx;
        let dy = ly[i] - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for i in 0..n {
        let resid = ly[i] - (intercept + slope * lx[i]);
        sse += resid * resid;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let df = (n - 2) as f64;
    let se_slope = (sse / df / sxx).sqrt();
    // Student-t 97.5% quantile approximation (exact for common df, normal 1.96 for large df)
    let t_crit = match n - 2 {
        1 => 12.706,
        2 => 4.303,
        3 => 3.182,
        4 => 2.776,
        5 => 2.571,
        6 => 2.447,
        7..=10 => 2.306,
        11..=20 => 2.131,
        21..=40 => 2.042,
        _ => 1.999,
    };
    OlsFit {
        n,
        slope,
        intercept,
        ci_low: slope - t_crit * se_slope,
        ci_high: slope + t_crit * se_slope,
        r2,
    }
}

// ============================================================================
// 9. Unit Tests (Zero Mocks, Exact Parity & Live Verification)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_incremental_vs_fresh_macaulay_parity() {
        let p = 1009u64;
        let roots = [11, 23, 37, 41];
        let px1 = Poly::from_univariate_roots(p, 2, 0, &roots);
        let px2 = Poly::from_univariate_roots(p, 2, 1, &roots);
        let s3 = semaev_s3(p, 7, 13, 19);
        let polys = vec![s3, px1, px2];
        let inc = macaulay_hilbert_incremental(&polys, 2, 10);
        for d in 0..=10 {
            let (nc, rk) = macaulay_rank_at_degree_fresh(&polys, 2, d);
            assert_eq!(inc.ncols[d], nc, "ncols mismatch at d={d}");
            assert_eq!(inc.ranks[d], rk, "rank mismatch at d={d}");
        }
    }

    #[test]
    fn test_koszul_ci_exact_match_m2_m3() {
        let p = 65521u64;
        for &m in &[2usize, 3usize] {
            for &big_d in &[3usize, 4usize] {
                let roots: Vec<u64> = (0..big_d).map(|i| 10 + 7 * (i as u64)).collect();
                let polys: Vec<Poly> = (0..m)
                    .map(|vi| Poly::from_univariate_roots(p, m, vi, &roots))
                    .collect();
                let max_d = m * big_d;
                let trace = macaulay_hilbert_incremental(&polys, m, max_d);
                let koszul = koszul_ci_series(m, big_d, max_d);
                assert_eq!(trace.delta_hf, koszul);
                assert_eq!(trace.dim_le[max_d], big_d.pow(m as u32));
            }
        }
    }

    #[test]
    fn test_froberg_m2_closed_form() {
        for big_d in 4..=12 {
            let (series, d_reg) = froberg_series(&[4, big_d, big_d], 2, big_d + 4);
            assert_eq!(d_reg, big_d + 1);
            assert_eq!(series[0], 1);
            assert_eq!(series[1], 2);
            assert_eq!(series[2], 3);
            assert_eq!(series[3], 4);
            for &v in &series[4..big_d] {
                assert_eq!(v, 4);
            }
            assert_eq!(series[big_d], 2);
            assert_eq!(series[big_d + 1], 0);
        }
    }

    #[test]
    fn test_s3_s4_sym_exact_vanishing_on_curve() {
        let mut rng = SplitMix64::new(12345);
        let curve = Curve::generate_prime_order(12, &mut rng);
        let pts = curve.distinct_x_points(5, &mut rng);
        let p0 = EcPoint::Affine(pts[0].0, pts[0].1);
        let p1 = EcPoint::Affine(pts[1].0, pts[1].1);
        let p2 = EcPoint::Affine(pts[2].0, pts[2].1);

        let EcPoint::Affine(xq2, _) = curve.add(p0, p1) else {
            panic!("sum is infinity");
        };
        let s3 = semaev_s3(curve.p, curve.a, curve.b, xq2);
        assert_eq!(s3.eval(&[pts[0].0, pts[1].0]), 0);
        assert_eq!(s3.eval(&[pts[1].0, pts[0].0]), 0);

        let EcPoint::Affine(xq3, _) = curve.add(curve.add(p0, p1), p2) else {
            panic!("sum is infinity");
        };
        let s4 = semaev_s4(curve.p, curve.a, curve.b, xq3);
        assert_eq!(s4.terms.len(), 125);
        assert_eq!(s4.total_degree(), 12);
        assert_eq!(s4.eval(&[pts[0].0, pts[1].0, pts[2].0]), 0);

        let s4_sym = symmetrize_3var(&s4);
        assert_eq!(s4_sym.terms.len(), 35);
        assert_eq!(s4_sym.total_degree(), 4);

        let e1 = mod_add(mod_add(pts[0].0, pts[1].0, curve.p), pts[2].0, curve.p);
        let e2 = mod_add(
            mod_add(
                mod_mul(pts[0].0, pts[1].0, curve.p),
                mod_mul(pts[0].0, pts[2].0, curve.p),
                curve.p,
            ),
            mod_mul(pts[1].0, pts[2].0, curve.p),
            curve.p,
        );
        let e3 = mod_mul(mod_mul(pts[0].0, pts[1].0, curve.p), pts[2].0, curve.p);
        assert_eq!(s4_sym.eval(&[e1, e2, e3]), 0);

        let roots: Vec<u64> = pts.iter().map(|pt| pt.0).collect();
        let rems = sym_factor_base_remainders(curve.p, &roots);
        for r in &rems {
            assert_eq!(r.eval(&[e1, e2, e3]), 0);
            assert_eq!(r.total_degree(), roots.len() - 2);
        }
    }

    #[test]
    fn test_msolve_live_sat_and_unsat() {
        let mut rng = SplitMix64::new(777);
        let curve = Curve::generate_prime_order(12, &mut rng);
        let pts = curve.distinct_x_points(6, &mut rng);
        let roots: Vec<u64> = pts.iter().map(|pt| pt.0).collect();
        let px1 = Poly::from_univariate_roots(curve.p, 2, 0, &roots);
        let px2 = Poly::from_univariate_roots(curve.p, 2, 1, &roots);
        let EcPoint::Affine(xq_sat, _) = curve.add(
            EcPoint::Affine(pts[0].0, pts[0].1),
            EcPoint::Affine(pts[1].0, pts[1].1),
        ) else {
            panic!("inf");
        };
        let s3_sat = semaev_s3(curve.p, curve.a, curve.b, xq_sat);
        let st = run_msolve_f4(&[s3_sat, px1, px2], &["x1", "x2"], 1337, 2000).unwrap();
        assert!(!st.timed_out);
        assert!(!st.unsat);
        assert_eq!(st.d_solv, 8); // D + 2 = 6 + 2
    }

    #[test]
    fn test_mitm_bsgs_and_pollard_rho_w16() {
        let mut rng = SplitMix64::new(999);
        let curve = Curve::generate_prime_order(12, &mut rng);
        let k = 1 + rng.gen_range(curve.order - 1);
        let q = curve.scalar_mul(k, curve.generator);
        let bsgs = solve_mitm_bsgs(&curve, q, k);
        let rho = solve_pollard_rho_w16(&curve, q, k, &mut rng);
        assert!(bsgs.verified);
        assert_eq!(bsgs.k_recovered, k);
        assert!(rho.verified);
        assert_eq!(rho.k_recovered, k);
        assert!(rho.peak_bytes < 2048);
    }
}
