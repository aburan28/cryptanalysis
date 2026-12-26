use std::collections::HashMap;
use std::fs;
use std::path::Path;
use std::process::{Command, Stdio};
use std::thread;
use std::time::{Duration, Instant};

use crate::field_ec::{
    fp_add, fp_inv, fp_mul_uncounted, fp_neg, fp_sub, Curve, OpCounts, Pt, Rng,
};
use crate::poly_circuits::{expand_target_binom, split_all_fp_roots, PolyFp};

/// Sparse multivariate polynomial over F_p in up to 4 variables `(s_1, ..., s_n)`.
/// Monomial key packs `[e0, e1, e2, e3]` (each `< 64`, total degree `< 256`) into `u32`:
/// `(tot_deg << 24) | (e0 << 18) | (e1 << 12) | (e2 << 6) | e3`.
#[derive(Clone, Debug)]
pub struct MultiPoly {
    pub nvars: usize,
    pub terms: Vec<(u32, u64)>, // sorted by key descending
}

#[inline]
pub fn pack_mono(exps: &[u8; 4]) -> u32 {
    let tot = (exps[0] as u32) + (exps[1] as u32) + (exps[2] as u32) + (exps[3] as u32);
    (tot << 24)
        | ((exps[0] as u32) << 18)
        | ((exps[1] as u32) << 12)
        | ((exps[2] as u32) << 6)
        | (exps[3] as u32)
}

#[inline]
pub fn unpack_mono(key: u32) -> [u8; 4] {
    [
        ((key >> 18) & 0x3F) as u8,
        ((key >> 12) & 0x3F) as u8,
        ((key >> 6) & 0x3F) as u8,
        (key & 0x3F) as u8,
    ]
}

#[inline]
pub fn mono_total_deg(key: u32) -> usize {
    (key >> 24) as usize
}

impl MultiPoly {
    pub fn zero(nvars: usize) -> Self {
        Self {
            nvars,
            terms: Vec::new(),
        }
    }

    pub fn constant(nvars: usize, c: u64, p: u64) -> Self {
        let c = c % p;
        if c == 0 {
            Self::zero(nvars)
        } else {
            Self {
                nvars,
                terms: vec![(0, c)],
            }
        }
    }

    pub fn var(nvars: usize, idx: usize) -> Self {
        assert!(idx < nvars && nvars <= 4);
        let mut e = [0u8; 4];
        e[idx] = 1;
        Self {
            nvars,
            terms: vec![(pack_mono(&e), 1)],
        }
    }

    pub fn is_zero(&self) -> bool {
        self.terms.is_empty()
    }

    pub fn max_deg(&self) -> usize {
        self.terms
            .first()
            .map(|&(k, _)| mono_total_deg(k))
            .unwrap_or(0)
    }

    pub fn scale(&self, c: u64, p: u64) -> Self {
        let c = c % p;
        if c == 0 || self.is_zero() {
            return Self::zero(self.nvars);
        }
        if c == 1 {
            return self.clone();
        }
        let mut out = Vec::with_capacity(self.terms.len());
        for &(k, v) in &self.terms {
            let nv = fp_mul_uncounted(v, c, p);
            if nv != 0 {
                out.push((k, nv));
            }
        }
        Self {
            nvars: self.nvars,
            terms: out,
        }
    }

    pub fn neg(&self, p: u64) -> Self {
        let out = self
            .terms
            .iter()
            .map(|&(k, v)| (k, fp_neg(v, p)))
            .collect();
        Self {
            nvars: self.nvars,
            terms: out,
        }
    }

    pub fn add(&self, rhs: &MultiPoly, p: u64) -> Self {
        debug_assert_eq!(self.nvars, rhs.nvars);
        let mut out = Vec::with_capacity(self.terms.len() + rhs.terms.len());
        let (mut i, mut j) = (0usize, 0usize);
        while i < self.terms.len() && j < rhs.terms.len() {
            let (ka, va) = self.terms[i];
            let (kb, vb) = rhs.terms[j];
            if ka > kb {
                out.push((ka, va));
                i += 1;
            } else if kb > ka {
                out.push((kb, vb));
                j += 1;
            } else {
                let s = fp_add(va, vb, p);
                if s != 0 {
                    out.push((ka, s));
                }
                i += 1;
                j += 1;
            }
        }
        if i < self.terms.len() {
            out.extend_from_slice(&self.terms[i..]);
        }
        if j < rhs.terms.len() {
            out.extend_from_slice(&rhs.terms[j..]);
        }
        Self {
            nvars: self.nvars,
            terms: out,
        }
    }

    pub fn sub(&self, rhs: &MultiPoly, p: u64) -> Self {
        self.add(&rhs.neg(p), p)
    }

    pub fn mul(&self, rhs: &MultiPoly, p: u64) -> Self {
        debug_assert_eq!(self.nvars, rhs.nvars);
        if self.is_zero() || rhs.is_zero() {
            return Self::zero(self.nvars);
        }
        let mut acc: HashMap<u32, u64> =
            HashMap::with_capacity((self.terms.len() * rhs.terms.len()).min(4096));
        for &(ka, va) in &self.terms {
            for &(kb, vb) in &rhs.terms {
                // Component exponents never exceed 63 (max deg <= 32), so direct u32 addition works!
                let k_sum = ka + kb;
                let prod = fp_mul_uncounted(va, vb, p);
                let entry = acc.entry(k_sum).or_insert(0);
                *entry = fp_add(*entry, prod, p);
            }
        }
        let mut terms: Vec<(u32, u64)> = acc.into_iter().filter(|&(_, v)| v != 0).collect();
        terms.sort_unstable_by_key(|a| std::cmp::Reverse(a.0));
        Self {
            nvars: self.nvars,
            terms,
        }
    }

    pub fn sqr(&self, p: u64) -> Self {
        if self.is_zero() {
            return Self::zero(self.nvars);
        }
        let n = self.terms.len();
        let mut acc: HashMap<u32, u64> = HashMap::with_capacity((n * (n + 1) / 2).min(4096));
        for idx in 0..n {
            let (ka, va) = self.terms[idx];
            let sq = fp_mul_uncounted(va, va, p);
            let e_diag = acc.entry(ka + ka).or_insert(0);
            *e_diag = fp_add(*e_diag, sq, p);
            for jdx in (idx + 1)..n {
                let (kb, vb) = self.terms[jdx];
                let prod = fp_mul_uncounted(va, vb, p);
                let two_prod = fp_add(prod, prod, p);
                let e_off = acc.entry(ka + kb).or_insert(0);
                *e_off = fp_add(*e_off, two_prod, p);
            }
        }
        let mut terms: Vec<(u32, u64)> = acc.into_iter().filter(|&(_, v)| v != 0).collect();
        terms.sort_unstable_by_key(|a| std::cmp::Reverse(a.0));
        Self {
            nvars: self.nvars,
            terms,
        }
    }

    pub fn eval(&self, s: &[u64], p: u64) -> u64 {
        let mut sum = 0u64;
        for &(k, coeff) in &self.terms {
            let exps = unpack_mono(k);
            let mut term = coeff;
            for i in 0..self.nvars {
                let mut e = exps[i];
                let mut base = s[i] % p;
                while e > 0 {
                    if (e & 1) == 1 {
                        term = fp_mul_uncounted(term, base, p);
                    }
                    e >>= 1;
                    if e > 0 {
                        base = fp_mul_uncounted(base, base, p);
                    }
                }
            }
            sum = fp_add(sum, term, p);
        }
        sum
    }

    pub fn to_msolve_string(&self) -> String {
        if self.is_zero() {
            return "0".to_string();
        }
        let mut parts = Vec::with_capacity(self.terms.len());
        for &(k, coeff) in &self.terms {
            let exps = unpack_mono(k);
            let mut factors = vec![coeff.to_string()];
            for (idx, &e) in exps.iter().enumerate().take(self.nvars) {
                if e == 1 {
                    factors.push(format!("s{}", idx + 1));
                } else if e > 1 {
                    factors.push(format!("s{}^{}", idx + 1, e));
                }
            }
            parts.push(factors.join("*"));
        }
        parts.join(" + ")
    }
}

/// Build the symbolic monic degree-`k` polynomial `U_s(X) = X^k + u_{k-1}(s) X^{k-1} + ... + u_0(s)`
/// over `F_p[s_1, ..., s_{k-1}]` matching `SharedCoeffL6O.lean` and `SectionEval::build`.
pub fn symbolic_u_coeffs(curve: &Curve, r_pt: Pt, k: usize) -> Vec<MultiPoly> {
    let p = curve.p;
    let nvars = k - 1;
    let c = |v: u64| MultiPoly::constant(nvars, v % p, p);
    let a = curve.a;
    let b = curve.b;
    let xr = r_pt.x;
    let yr = r_pt.y;
    let xr2 = fp_mul_uncounted(xr, xr, p);
    let xr3 = fp_mul_uncounted(xr2, xr, p);
    let xr4 = fp_mul_uncounted(xr3, xr, p);
    let xr5 = fp_mul_uncounted(xr4, xr, p);

    match k {
        2 => {
            let s1 = MultiPoly::var(1, 0);
            let s1_2 = s1.sqr(p);
            let u0 = c(fp_add(a, xr2, p))
                .add(&s1_2.scale(xr, p), p)
                .add(&s1.scale(fp_add(yr, yr, p), p), p);
            let u1 = c(xr).sub(&s1_2, p);
            vec![u0, u1, c(1)]
        }
        3 => {
            let s1 = MultiPoly::var(2, 0);
            let s2 = MultiPoly::var(2, 1);
            let s1_2 = s1.sqr(p);
            let s2_2 = s2.sqr(p);
            let s1_s2 = s1.mul(&s2, p);
            let u2 = s1.scale(2 % p, p).sub(&s2_2, p).add(&c(xr), p);
            let u1 = s1_2
                .sub(&s2_2.scale(xr, p), p)
                .sub(&s2.scale(fp_add(yr, yr, p), p), p)
                .sub(&c(xr2), p);
            let pos = s2_2
                .scale(fp_add(a, xr2, p), p)
                .add(&s1_2.scale(xr, p), p)
                .add(&s1_s2.scale(fp_add(yr, yr, p), p), p)
                .add(&s1.scale(fp_add(xr2, xr2, p), p), p)
                .add(&s2.scale(fp_mul_uncounted(2 % p, fp_mul_uncounted(xr, yr, p), p), p), p)
                .add(&c(xr3), p);
            let u0 = pos.neg(p);
            vec![u0, u1, u2, c(1)]
        }
        4 => {
            let s1 = MultiPoly::var(3, 0);
            let s2 = MultiPoly::var(3, 1);
            let s3 = MultiPoly::var(3, 2);
            let s1_2 = s1.sqr(p);
            let s2_2 = s2.sqr(p);
            let s3_2 = s3.sqr(p);
            let s1_s2 = s1.mul(&s2, p);
            let s1_s3 = s1.mul(&s3, p);
            let s2_s3 = s2.mul(&s3, p);
            let two_yr = fp_add(yr, yr, p);
            let two_xr = fp_add(xr, xr, p);

            let u3 = s3.scale(2 % p, p).add(&c(xr), p).sub(&s2_2, p);
            let u2 = c(fp_add(a, xr2, p))
                .sub(&s1_s2.scale(2 % p, p), p)
                .sub(&s2_2.scale(xr, p), p)
                .add(&s3_2, p)
                .add(&s3.scale(two_xr, p), p);
            let u1_const = fp_add(fp_add(fp_mul_uncounted(a, xr, p), b, p), xr3, p);
            let u1 = c(u1_const)
                .add(&s3.scale(fp_add(fp_add(a, a, p), fp_add(xr2, xr2, p), p), p), p)
                .sub(&s1_2, p)
                .add(&s2_2.scale(xr2, p), p)
                .add(&s2_s3.scale(two_yr, p), p)
                .add(&s2.scale(fp_mul_uncounted(two_xr, yr, p), p), p)
                .add(&s3_2.scale(xr, p), p);
            let u0_const = fp_add(
                fp_add(fp_mul_uncounted(a, xr2, p), fp_mul_uncounted(b, xr, p), p),
                xr4,
                p,
            );
            let s3_lin_c = fp_add(
                fp_add(fp_mul_uncounted(two_xr, a, p), fp_add(b, b, p), p),
                fp_add(xr3, xr3, p),
                p,
            );
            let u0 = c(u0_const)
                .add(&s3_2.scale(fp_add(a, xr2, p), p), p)
                .add(&s3.scale(s3_lin_c, p), p)
                .add(&s1_2.scale(xr, p), p)
                .add(&s1_s2.scale(fp_add(xr2, xr2, p), p), p)
                .add(&s1_s3.scale(two_yr, p), p)
                .add(&s1.scale(fp_mul_uncounted(two_xr, yr, p), p), p)
                .add(&s2_2.scale(xr3, p), p)
                .add(&s2_s3.scale(fp_mul_uncounted(two_xr, yr, p), p), p)
                .add(&s2.scale(fp_mul_uncounted(fp_add(xr2, xr2, p), yr, p), p), p);
            vec![u0, u1, u2, u3, c(1)]
        }
        5 => {
            let s1 = MultiPoly::var(4, 0);
            let s2 = MultiPoly::var(4, 1);
            let s3 = MultiPoly::var(4, 2);
            let s4 = MultiPoly::var(4, 3);
            let s1_2 = s1.sqr(p);
            let s2_2 = s2.sqr(p);
            let s3_2 = s3.sqr(p);
            let s4_2 = s4.sqr(p);
            let s1_s2 = s1.mul(&s2, p);
            let s1_s3 = s1.mul(&s3, p);
            let s1_s4 = s1.mul(&s4, p);
            let s2_s3 = s2.mul(&s3, p);
            let s2_s4 = s2.mul(&s4, p);
            let s3_s4 = s3.mul(&s4, p);
            let two_xr = fp_add(xr, xr, p);
            let two_yr = fp_add(yr, yr, p);
            let two_xr_yr = fp_mul_uncounted(two_xr, yr, p);
            let two_xr2_yr = fp_mul_uncounted(fp_add(xr2, xr2, p), yr, p);
            let two_xr3_yr = fp_mul_uncounted(fp_add(xr3, xr3, p), yr, p);

            let u4 = s2.scale(2 % p, p).sub(&s4_2, p).add(&c(xr), p);
            let u3 = s1
                .scale(2 % p, p)
                .add(&s2_2, p)
                .add(&s2.scale(two_xr, p), p)
                .sub(&s3_s4.scale(2 % p, p), p)
                .sub(&s4_2.scale(xr, p), p)
                .add(&c(xr2), p);
            let u2_neg = s4_2
                .scale(fp_add(a, xr2, p), p)
                .add(&s3_2, p)
                .add(&s3_s4.scale(two_xr, p), p)
                .add(&s3.scale(two_yr, p), p)
                .add(&s4.scale(two_xr_yr, p), p)
                .add(&c(xr3), p);
            let u2 = s1_s2
                .scale(2 % p, p)
                .add(&s2_2.scale(xr, p), p)
                .sub(&u2_neg, p);
            let u1_neg = s3_s4
                .scale(fp_add(fp_add(a, a, p), fp_add(xr2, xr2, p), p), p)
                .add(
                    &s4_2.scale(
                        fp_add(fp_add(fp_mul_uncounted(a, xr, p), b, p), xr3, p),
                        p,
                    ),
                    p,
                )
                .add(&s2_2.scale(xr2, p), p)
                .add(&s2_s3.scale(two_yr, p), p)
                .add(&s2_s4.scale(two_xr_yr, p), p)
                .add(&s2.scale(fp_add(xr3, xr3, p), p), p)
                .add(&s3_2.scale(xr, p), p)
                .add(&s3.scale(two_xr_yr, p), p)
                .add(&s4.scale(two_xr2_yr, p), p)
                .add(&c(xr4), p);
            let u1 = s1_2.sub(&u1_neg, p);
            let u0_neg = s3_2
                .scale(fp_add(a, xr2, p), p)
                .add(
                    &s3_s4.scale(
                        fp_add(
                            fp_add(fp_mul_uncounted(two_xr, a, p), fp_add(b, b, p), p),
                            fp_add(xr3, xr3, p),
                            p,
                        ),
                        p,
                    ),
                    p,
                )
                .add(
                    &s4_2.scale(
                        fp_add(
                            fp_add(fp_mul_uncounted(a, xr2, p), fp_mul_uncounted(b, xr, p), p),
                            xr4,
                            p,
                        ),
                        p,
                    ),
                    p,
                )
                .add(&s1_2.scale(xr, p), p)
                .add(&s1_s2.scale(fp_add(xr2, xr2, p), p), p)
                .add(&s1_s3.scale(two_yr, p), p)
                .add(&s1_s4.scale(two_xr_yr, p), p)
                .add(&s1.scale(fp_add(xr3, xr3, p), p), p)
                .add(&s2_2.scale(xr3, p), p)
                .add(&s2_s3.scale(two_xr_yr, p), p)
                .add(&s2_s4.scale(two_xr2_yr, p), p)
                .add(&s2.scale(fp_add(xr4, xr4, p), p), p)
                .add(&s3.scale(two_xr2_yr, p), p)
                .add(&s4.scale(two_xr3_yr, p), p)
                .add(&c(xr5), p);
            let u0 = u0_neg.neg(p);
            vec![u0, u1, u2, u3, u4, c(1)]
        }
        _ => panic!("unsupported arity k = {}", k),
    }
}

/// Symbolically expand the `k` polynomial equations `U_s^{(t)}(X) - (X - c0)^k = 0` over `F_p[s_1, ..., s_{k-1}]`.
pub fn expand_graeffe_system(curve: &Curve, r_pt: Pt, k: usize, t: u32, c0: u64) -> Vec<MultiPoly> {
    let p = curve.p;
    let nvars = k - 1;
    let mut cur = symbolic_u_coeffs(curve, r_pt, k);
    let odd_k = (k & 1) == 1;
    for _ in 0..t {
        // Parity-split symbolic Graeffe: (-1)^k * (E(Y)^2 - Y * O(Y)^2)
        let e_len = k / 2 + 1;
        let o_len = k.div_ceil(2);
        let mut e2 = vec![MultiPoly::zero(nvars); 2 * e_len - 1];
        for i in 0..e_len {
            let sq = cur[2 * i].sqr(p);
            e2[2 * i] = e2[2 * i].add(&sq, p);
            for j in (i + 1)..e_len {
                let prod = cur[2 * i].mul(&cur[2 * j], p).scale(2 % p, p);
                e2[i + j] = e2[i + j].add(&prod, p);
            }
        }
        let mut o2 = vec![MultiPoly::zero(nvars); (2 * o_len).saturating_sub(1).max(1)];
        for i in 0..o_len {
            let sq = cur[2 * i + 1].sqr(p);
            o2[2 * i] = o2[2 * i].add(&sq, p);
            for j in (i + 1)..o_len {
                let prod = cur[2 * i + 1].mul(&cur[2 * j + 1], p).scale(2 % p, p);
                o2[i + j] = o2[i + j].add(&prod, p);
            }
        }
        let mut nxt = vec![MultiPoly::zero(nvars); k + 1];
        for (idx, poly) in e2.into_iter().enumerate() {
            if idx <= k {
                nxt[idx] = poly;
            }
        }
        for (idx, poly) in o2.into_iter().enumerate() {
            if idx < k {
                nxt[idx + 1] = nxt[idx + 1].sub(&poly, p);
            }
        }
        if odd_k {
            for poly in &mut nxt {
                *poly = poly.neg(p);
            }
        }
        cur = nxt;
    }
    let mut ops_dummy = OpCounts::default();
    let target = expand_target_binom(k, c0, p, &mut ops_dummy);
    let mut eqs = Vec::with_capacity(k);
    for j in 0..k {
        eqs.push(cur[j].sub(&MultiPoly::constant(nvars, target[j], p), p));
    }
    eqs
}

/// Symbolically expand the `k` polynomial equations `(X^(2^t) - c0) rem U_s(X) = 0` over `F_p[s_1, ..., s_{k-1}]`.
pub fn expand_quotient_system(curve: &Curve, r_pt: Pt, k: usize, t: u32, c0: u64) -> Vec<MultiPoly> {
    let p = curve.p;
    let nvars = k - 1;
    let u = symbolic_u_coeffs(curve, r_pt, k);
    let mut rem = vec![MultiPoly::zero(nvars); k];
    if k == 1 {
        rem[0] = u[0].neg(p);
    } else {
        rem[1] = MultiPoly::constant(nvars, 1, p);
    }
    for _ in 0..t {
        // Square degree-(k-1) polynomial `rem(X)` symmetrically -> degree <= 2k - 2
        let mut sq = vec![MultiPoly::zero(nvars); 2 * k - 1];
        for i in 0..k {
            if rem[i].is_zero() {
                continue;
            }
            let s_ii = rem[i].sqr(p);
            sq[2 * i] = sq[2 * i].add(&s_ii, p);
            for j in (i + 1)..k {
                if rem[j].is_zero() {
                    continue;
                }
                let prod2 = rem[i].mul(&rem[j], p).scale(2 % p, p);
                sq[i + j] = sq[i + j].add(&prod2, p);
            }
        }
        // Reduce `sq(X)` modulo monic `U_s(X)`
        for idx in (k..(2 * k - 1)).rev() {
            if sq[idx].is_zero() {
                continue;
            }
            let lead = std::mem::replace(&mut sq[idx], MultiPoly::zero(nvars));
            let shift = idx - k;
            for j in 0..k {
                let prod = lead.mul(&u[j], p);
                sq[shift + j] = sq[shift + j].sub(&prod, p);
            }
        }
        sq.truncate(k);
        rem = sq;
    }
    rem[0] = rem[0].sub(&MultiPoly::constant(nvars, c0, p), p);
    rem
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum MsolveStatus {
    Solved,
    CensoredTimeout,
}

#[derive(Clone, Debug)]
pub struct MsolveRunResult {
    pub status: MsolveStatus,
    pub input_max_deg: usize,
    pub input_total_terms: usize,
    pub f4_rounds: usize,
    pub d_reg: usize,
    pub max_rows: usize,
    pub max_cols: usize,
    pub f4_sparse_ops: u64,
    pub f4_dense_ops: u64,
    pub ideal_degree: i64,
    pub fp_solutions: Vec<Vec<u64>>,
    pub wall_ns: u64,
}

/// Parse brackets/tokens from `msolve` output for `p >= 2^15` (rational parametrization)
/// and `p < 2^15` (lex Gröbner basis), returning `(ideal_degree, verified_fp_solutions)`.
fn parse_msolve_solutions(
    raw_out: &str,
    eqs: &[MultiPoly],
    nvars: usize,
    p: u64,
) -> (i64, Vec<Vec<u64>>) {
    let trimmed = raw_out.trim().trim_end_matches(':').trim();
    if trimmed.starts_with("[-1]") {
        return (0, Vec::new());
    }
    if trimmed.starts_with("[1,") {
        return (-1, Vec::new());
    }
    if !trimmed.starts_with("[0,") {
        return (0, Vec::new());
    }

    let mut rng = Rng::new(0xA5A5_5A5A_1234_5678 ^ p);
    let mut dummy_ops = OpCounts::default();

    if p < 32768 {
        // Lex Groebner basis format:
        // `[0, [p, nvars, deg, ['s1', ...], [l0, ...], [poly_last, ..., poly_first]]]`
        let header_nums: Vec<u64> = trimmed
            .split(|ch: char| !ch.is_ascii_digit())
            .filter(|s| !s.is_empty())
            .take(4)
            .filter_map(|s| s.parse::<u64>().ok())
            .collect();
        let ideal_deg = header_nums.get(2).copied().unwrap_or(0) as i64;
        // Extract final `[...]` containing comma-separated lex GB polynomials
        if let Some(vars_end) = trimmed.rfind("],") {
            let after = trimmed[vars_end + 2..].trim();
            let inner = after
                .trim_start_matches('[')
                .trim_end_matches(']')
                .trim();
            let poly_strs: Vec<&str> = inner.split(',').map(|s| s.trim()).filter(|s| !s.is_empty()).collect();
            let candidates = solve_triangular_lex_gb(&poly_strs, nvars, p, &mut rng, &mut dummy_ops);
            let verified: Vec<Vec<u64>> = candidates
                .into_iter()
                .filter(|sol| eqs.iter().all(|eq| eq.eval(sol, p) == 0))
                .collect();
            return (ideal_deg, verified);
        }
        return (ideal_deg, Vec::new());
    }

    // Rational parametrization format for p >= 2^15: parse recursive nested list of ints/strings!
    let ast = match parse_nested_list(trimmed) {
        Some(v) => v,
        None => return (0, Vec::new()),
    };
    let root_items = match ast.as_list() {
        Some(v) if v.len() >= 2 => v,
        _ => return (0, Vec::new()),
    };
    let inner = match root_items[1].as_list() {
        Some(v) if v.len() >= 6 => v,
        _ => return (0, Vec::new()),
    };
    let ideal_deg = inner[2].as_u64().unwrap_or(0) as i64;
    let linform: Vec<u64> = inner[4]
        .as_list()
        .map(|ls| ls.iter().filter_map(|x| x.as_u64()).collect())
        .unwrap_or_default();
    let param_outer = match inner[5].as_list() {
        Some(v) if v.len() >= 2 => v,
        _ => return (ideal_deg, Vec::new()),
    };
    let param_list = match param_outer[1].as_list() {
        Some(v) if v.len() >= 3 => v,
        _ => return (ideal_deg, Vec::new()),
    };
    let elim_coeffs = extract_tagged_poly(&param_list[0]);
    let den_coeffs = extract_tagged_poly(&param_list[1]);
    if elim_coeffs.is_empty() {
        return (ideal_deg, Vec::new());
    }
    let elim_poly = PolyFp::from_vec(elim_coeffs).make_monic(p, &mut dummy_ops);
    let den_poly = PolyFp::from_vec(den_coeffs);
    // Find all F_p roots of `elim_poly(t) == 0` via gcd(t^p - t, elim_poly) + CZ!
    let t_roots = all_distinct_fp_roots(&elim_poly, p, &mut rng, &mut dummy_ops);
    let coord_entries = param_list[2].as_list().cloned().unwrap_or_default();

    let mut verified = Vec::new();
    for t_val in t_roots {
        if nvars == 1 {
            let sol = vec![t_val];
            if eqs.iter().all(|eq| eq.eval(&sol, p) == 0) && !verified.contains(&sol) {
                verified.push(sol);
            }
            continue;
        }
        let den_val = den_poly.eval(t_val, p, &mut dummy_ops);
        if den_val == 0 {
            continue;
        }
        let inv_den = match fp_inv(den_val, p, &mut dummy_ops) {
            Some(v) => v,
            None => continue,
        };
        if coord_entries.len() < nvars - 1 {
            continue;
        }
        let mut sol = vec![0u64; nvars];
        let mut ok = true;
        for i in 0..(nvars - 1) {
            // coord_entries[i] is `[[deg, [coeffs...]]]` (or `[[deg, [coeffs...]], c_int]`)
            let c_list = match coord_entries[i].as_list() {
                Some(v) if !v.is_empty() => v,
                _ => {
                    ok = false;
                    break;
                }
            };
            let v_coeffs = extract_tagged_poly(&c_list[0]);
            let v_val = PolyFp::from_vec(v_coeffs).eval(t_val, p, &mut dummy_ops);
            // msolve F_p convention: d(t) * s_i + v_i(t) = 0 => s_i = -v_i(t) / d(t)
            sol[i] = fp_neg(fp_mul_uncounted(v_val, inv_den, p), p);
        }
        if !ok {
            continue;
        }
        // Recover last variable s_{nvars} from separating linear form `t = sum_{i=0}^{nvars-1} l_i * s_i`
        if linform.len() == nvars && linform[nvars - 1] != 0 {
            let mut sum_prev = 0u64;
            for i in 0..(nvars - 1) {
                let prod = fp_mul_uncounted(linform[i] % p, sol[i], p);
                sum_prev = fp_add(sum_prev, prod, p);
            }
            let inv_last = fp_inv(linform[nvars - 1] % p, p, &mut dummy_ops).unwrap_or(1);
            sol[nvars - 1] = fp_mul_uncounted(fp_sub(t_val, sum_prev, p), inv_last, p);
        } else {
            sol[nvars - 1] = t_val;
        }
        if eqs.iter().all(|eq| eq.eval(&sol, p) == 0) && !verified.contains(&sol) {
            verified.push(sol);
        }
    }
    (ideal_deg, verified)
}

/// Find ALL distinct F_p roots of `f` (even when `f` also has non-rational irreducible factors!)
/// via `g(X) = gcd(X^p - X mod f(X), f(X))` followed by Cantor-Zassenhaus on `g`.
fn all_distinct_fp_roots(f_monic: &PolyFp, p: u64, rng: &mut Rng, ops: &mut OpCounts) -> Vec<u64> {
    if f_monic.deg().unwrap_or(0) == 0 {
        return Vec::new();
    }
    if f_monic.deg() == Some(1) {
        return vec![fp_neg(f_monic.coeffs[0], p)];
    }
    let xp = crate::poly_circuits::poly_pow_linear_mod(0, p, f_monic, p, ops);
    let xp_minus_x = xp.sub(&PolyFp::from_vec(vec![0, 1]), p);
    let g = f_monic.gcd(&xp_minus_x, p, ops);
    if g.deg().unwrap_or(0) == 0 {
        return Vec::new();
    }
    let mut roots = split_all_fp_roots(&g, p, rng, ops).unwrap_or_default();
    roots.sort_unstable();
    roots.dedup();
    roots
}

fn solve_triangular_lex_gb(
    poly_strs: &[&str],
    nvars: usize,
    p: u64,
    rng: &mut Rng,
    ops: &mut OpCounts,
) -> Vec<Vec<u64>> {
    // Parse each lex GB string `c*s1^e1*s2^e2 + ...` into a MultiPoly!
    let mut gb_polys = Vec::with_capacity(poly_strs.len());
    for &s in poly_strs {
        gb_polys.push(parse_msolve_poly_str(s, nvars, p));
    }
    // Backtracking assignment from variable `nvars - 1` down to `0`
    let mut assignments: Vec<Vec<u64>> = vec![vec![0u64; nvars]];
    for var_idx in (0..nvars).rev() {
        let mut next_assigns = Vec::new();
        for partial in &assignments {
            // Specialize every GB polynomial whose highest/unassigned variable is `var_idx`
            // (all variables `< var_idx` must have exponent 0 in that GB polynomial)
            let mut g_uni: Option<PolyFp> = None;
            for mp in &gb_polys {
                let uses_lower = mp.terms.iter().any(|&(k, _)| {
                    let exps = unpack_mono(k);
                    (0..var_idx).any(|lo| exps[lo] > 0)
                });
                if uses_lower {
                    continue;
                }
                // Evaluate variables `> var_idx` at `partial` to obtain a univariate polynomial in `s_{var_idx}`
                let mut coeffs = Vec::new();
                for &(k, c) in &mp.terms {
                    let exps = unpack_mono(k);
                    let deg_v = exps[var_idx] as usize;
                    let mut factor = c;
                    for hi in (var_idx + 1)..nvars {
                        for _ in 0..exps[hi] {
                            factor = fp_mul_uncounted(factor, partial[hi], p);
                        }
                    }
                    if coeffs.len() <= deg_v {
                        coeffs.resize(deg_v + 1, 0);
                    }
                    coeffs[deg_v] = fp_add(coeffs[deg_v], factor, p);
                }
                let uni = PolyFp::from_vec(coeffs);
                if uni.is_zero() {
                    continue;
                }
                let monic = uni.make_monic(p, ops);
                g_uni = Some(match g_uni {
                    None => monic,
                    Some(prev) => prev.gcd(&monic, p, ops),
                });
            }
            if let Some(f_var) = g_uni {
                for r_val in all_distinct_fp_roots(&f_var, p, rng, ops) {
                    let mut nxt = partial.clone();
                    nxt[var_idx] = r_val;
                    next_assigns.push(nxt);
                }
            }
        }
        assignments = next_assigns;
    }
    assignments
}

fn parse_msolve_poly_str(s: &str, nvars: usize, p: u64) -> MultiPoly {
    let mut acc = MultiPoly::zero(nvars);
    // Normalize `-` into `+-` for splitting terms
    let norm = s.replace('-', "+-");
    for raw_term in norm.split('+') {
        let t = raw_term.trim();
        if t.is_empty() {
            continue;
        }
        let mut neg = false;
        let t_clean = if let Some(rest) = t.strip_prefix('-') {
            neg = true;
            rest.trim()
        } else {
            t
        };
        let mut coeff = 1u64;
        let mut exps = [0u8; 4];
        for fac in t_clean.split('*') {
            let f = fac.trim();
            if let Some(rest) = f.strip_prefix('s') {
                let (v_str, e_str) = match rest.split_once('^') {
                    Some((v, e)) => (v.trim(), e.trim()),
                    None => (rest.trim(), "1"),
                };
                if let (Ok(v_idx), Ok(e_val)) = (v_str.parse::<usize>(), e_str.parse::<u8>()) {
                    if (1..=4).contains(&v_idx) {
                        exps[v_idx - 1] = exps[v_idx - 1].saturating_add(e_val);
                    }
                }
            } else if let Ok(c_val) = f.parse::<u64>() {
                coeff = fp_mul_uncounted(coeff, c_val % p, p);
            }
        }
        if neg {
            coeff = fp_neg(coeff, p);
        }
        if coeff != 0 {
            let single = MultiPoly {
                nvars,
                terms: vec![(pack_mono(&exps), coeff)],
            };
            acc = acc.add(&single, p);
        }
    }
    acc
}

#[derive(Clone, Debug)]
enum AstNode {
    Num(i64),
    Str,
    List(Vec<AstNode>),
}

impl AstNode {
    fn as_list(&self) -> Option<&Vec<AstNode>> {
        match self {
            AstNode::List(v) => Some(v),
            _ => None,
        }
    }

    fn as_u64(&self) -> Option<u64> {
        match self {
            AstNode::Num(n) if *n >= 0 => Some(*n as u64),
            _ => None,
        }
    }
}

fn extract_tagged_poly(node: &AstNode) -> Vec<u64> {
    let items = match node.as_list() {
        Some(v) if v.len() >= 2 => v,
        _ => return Vec::new(),
    };
    items[1]
        .as_list()
        .map(|ls| ls.iter().filter_map(|x| x.as_u64()).collect())
        .unwrap_or_default()
}

fn parse_nested_list(s: &str) -> Option<AstNode> {
    let bytes = s.as_bytes();
    let mut pos = 0usize;
    parse_node(bytes, &mut pos)
}

fn skip_ws_and_commas(bytes: &[u8], pos: &mut usize) {
    while *pos < bytes.len() {
        let b = bytes[*pos];
        if b.is_ascii_whitespace() || b == b',' {
            *pos += 1;
        } else {
            break;
        }
    }
}

fn parse_node(bytes: &[u8], pos: &mut usize) -> Option<AstNode> {
    skip_ws_and_commas(bytes, pos);
    if *pos >= bytes.len() {
        return None;
    }
    match bytes[*pos] {
        b'[' => {
            *pos += 1;
            let mut items = Vec::new();
            loop {
                skip_ws_and_commas(bytes, pos);
                if *pos >= bytes.len() {
                    return None;
                }
                if bytes[*pos] == b']' {
                    *pos += 1;
                    break;
                }
                items.push(parse_node(bytes, pos)?);
            }
            Some(AstNode::List(items))
        }
        b'\'' | b'"' => {
            let quote = bytes[*pos];
            *pos += 1;
            while *pos < bytes.len() && bytes[*pos] != quote {
                *pos += 1;
            }
            if *pos < bytes.len() {
                *pos += 1;
            }
            Some(AstNode::Str)
        }
        b'-' | b'0'..=b'9' => {
            let start = *pos;
            if bytes[*pos] == b'-' {
                *pos += 1;
            }
            while *pos < bytes.len() && bytes[*pos].is_ascii_digit() {
                *pos += 1;
            }
            let sub = std::str::from_utf8(&bytes[start..*pos]).ok()?;
            let val = sub.parse::<i64>().ok()?;
            Some(AstNode::Num(val))
        }
        _ => None,
    }
}

/// Parse `-v 2` F4 round degrees, matrix dimensions, and sparse/dense op counts.
fn parse_msolve_verbose_log(log: &str, input_max_deg: usize) -> (usize, usize, usize, usize, u64, u64) {
    let mut f4_rounds = 0usize;
    let mut max_deg = 0usize;
    let mut max_rows = 0usize;
    let mut max_cols = 0usize;
    let mut sparse_ops = 0u64;
    let mut dense_ops = 0u64;
    let mut in_f4_table = false;

    for line in log.lines() {
        let trim = line.trim();
        if trim.starts_with("deg") && trim.contains("pairs") && trim.contains("mat") {
            in_f4_table = true;
            continue;
        }
        if in_f4_table {
            if trim.starts_with("---------------- TIMINGS") || trim.starts_with("fglm steps") {
                in_f4_table = false;
                continue;
            }
            // Check F4 step row: `<deg> <sel> <pairs> <rows> x <cols> <density>% ...`
            let toks: Vec<&str> = trim.split_whitespace().collect();
            if toks.len() >= 7 && toks[4] == "x" {
                if let (Ok(deg), Ok(rows), Ok(cols)) = (
                    toks[0].parse::<usize>(),
                    toks[3].parse::<usize>(),
                    toks[5].parse::<usize>(),
                ) {
                    f4_rounds += 1;
                    max_deg = max_deg.max(deg);
                    max_rows = max_rows.max(rows);
                    max_cols = max_cols.max(cols);
                    let dens_pct = toks[6]
                        .trim_end_matches('%')
                        .parse::<f64>()
                        .unwrap_or(100.0);
                    let nz_entries = ((rows as f64) * (cols as f64) * (dens_pct / 100.0)).ceil() as u64;
                    // Sparse row-echelon elimination costs >= nz_entries * min(rows, cols)^{0.5} -> conservatively charge nz_entries * rows.min(cols).max(1) / 2 + nz_entries
                    let pivot_span = (rows.min(cols) as u64).max(1);
                    sparse_ops = sparse_ops.saturating_add(nz_entries.saturating_mul(pivot_span));
                    dense_ops = dense_ops.saturating_add(
                        (rows as u64)
                            .saturating_mul(cols as u64)
                            .saturating_mul(cols as u64),
                    );
                }
            }
        }
        if let Some(rest) = trim.strip_prefix("max. matrix data") {
            let toks: Vec<&str> = rest.split_whitespace().collect();
            if toks.len() >= 3 && toks[1] == "x" {
                if let (Ok(r), Ok(c)) = (toks[0].parse::<usize>(), toks[2].parse::<usize>()) {
                    max_rows = max_rows.max(r);
                    max_cols = max_cols.max(c);
                    if sparse_ops == 0 && r > 0 && c > 0 {
                        let dens_pct = toks
                            .get(3)
                            .map(|s| s.trim_matches(|ch| ch == '(' || ch == ')' || ch == '%'))
                            .and_then(|s| s.parse::<f64>().ok())
                            .unwrap_or(50.0);
                        let nz = ((r as f64) * (c as f64) * (dens_pct / 100.0)).ceil() as u64;
                        sparse_ops = nz.saturating_mul((r.min(c) as u64).max(1));
                        dense_ops = (r as u64).saturating_mul(c as u64).saturating_mul(c as u64);
                    }
                }
            }
        }
    }
    let d_reg = if max_deg > 0 { max_deg } else { input_max_deg };
    (f4_rounds, d_reg, max_rows, max_cols, sparse_ops, dense_ops)
}

/// Execute `/home/adamburan/.local/bin/msolve` on `eqs` over `F_p[s_1, ..., s_{nvars}]`
/// with a strict wall-clock timeout cap `timeout_ms`.
pub fn run_msolve_system(
    msolve_bin: &str,
    eqs: &[MultiPoly],
    nvars: usize,
    p: u64,
    timeout_ms: u64,
    work_tag: u64,
) -> MsolveRunResult {
    let input_max_deg = eqs.iter().map(|e| e.max_deg()).max().unwrap_or(0);
    let input_total_terms: usize = eqs.iter().map(|e| e.terms.len()).sum();

    let tmp_dir = std::env::temp_dir();
    let pid = std::process::id();
    let in_path = tmp_dir.join(format!("shared_coeff_{}_{}_in.ms", pid, work_tag));
    let out_path = tmp_dir.join(format!("shared_coeff_{}_{}_out.ms", pid, work_tag));
    let log_path = tmp_dir.join(format!("shared_coeff_{}_{}_log.txt", pid, work_tag));

    let vars_line = (1..=nvars)
        .map(|i| format!("s{}", i))
        .collect::<Vec<_>>()
        .join(", ");
    let mut content = String::with_capacity(input_total_terms * 18 + 64);
    content.push_str(&vars_line);
    content.push('\n');
    content.push_str(&p.to_string());
    content.push('\n');
    for (idx, eq) in eqs.iter().enumerate() {
        content.push_str(&eq.to_msolve_string());
        if idx + 1 < eqs.len() {
            content.push_str(",\n");
        } else {
            content.push('\n');
        }
    }
    fs::write(&in_path, content).expect("write msolve input");
    let log_file = fs::File::create(&log_path).expect("create msolve log");
    let log_err = log_file.try_clone().expect("clone log handle");

    let t0 = Instant::now();
    let mut child = Command::new(msolve_bin)
        .args([
            "-f",
            in_path.to_str().unwrap(),
            "-o",
            out_path.to_str().unwrap(),
            "-v",
            "2",
            "--signature-f4",
            "0",
        ])
        .stdout(Stdio::from(log_file))
        .stderr(Stdio::from(log_err))
        .spawn()
        .expect("spawn msolve");

    let deadline = Duration::from_millis(timeout_ms);
    let mut timed_out = false;
    loop {
        if let Some(_exit) = child.try_wait().expect("try_wait msolve") {
            break;
        }
        if t0.elapsed() >= deadline {
            let _ = child.kill();
            let _ = child.wait();
            timed_out = true;
            break;
        }
        thread::sleep(Duration::from_micros(400));
    }
    let wall_ns = t0.elapsed().as_nanos() as u64;

    if timed_out {
        cleanup_files(&[&in_path, &out_path, &log_path]);
        return MsolveRunResult {
            status: MsolveStatus::CensoredTimeout,
            input_max_deg,
            input_total_terms,
            f4_rounds: 0,
            d_reg: input_max_deg,
            max_rows: 0,
            max_cols: 0,
            f4_sparse_ops: 0,
            f4_dense_ops: 0,
            ideal_degree: 0,
            fp_solutions: Vec::new(),
            wall_ns,
        };
    }

    let log_text = fs::read_to_string(&log_path).unwrap_or_default();
    let out_text = fs::read_to_string(&out_path).unwrap_or_default();
    cleanup_files(&[&in_path, &out_path, &log_path]);

    let (f4_rounds, d_reg, max_rows, max_cols, f4_sparse_ops, f4_dense_ops) =
        parse_msolve_verbose_log(&log_text, input_max_deg);
    let (ideal_degree, fp_solutions) = parse_msolve_solutions(&out_text, eqs, nvars, p);

    MsolveRunResult {
        status: MsolveStatus::Solved,
        input_max_deg,
        input_total_terms,
        f4_rounds,
        d_reg,
        max_rows,
        max_cols,
        f4_sparse_ops,
        f4_dense_ops,
        ideal_degree,
        fp_solutions,
        wall_ns,
    }
}

fn cleanup_files(paths: &[&Path]) {
    for p in paths {
        let _ = fs::remove_file(p);
    }
}
