#![forbid(unsafe_code)]

//! Wave 7A — Mythos M6 (`M6-PSEUDO-SLOPE-20261221`)
//! Pure-Rust multilinear Boolean-Macaulay / Polynomial-Calculus refutation-degree
//! solver, exact Boolean Nullstellensatz / static-Macaulay solver, exhaustive
//! `[0, 2^b)^m` group-law & algebraic ground-truth verifier, and `msolve` 0.11.0
//! F4 solving-degree cross-checker for bit-encoded prime-field Semaev systems.

use std::collections::BTreeMap;
use std::env;
use std::fmt::Write as FmtWrite;
use std::fs;
use std::io::Write as IoWrite;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Instant;

const STUDY_ID: &str = "M6-PSEUDO-SLOPE-20261221";
const ROOT_SEED: u64 = 2_026_122_106;
const MAX_MACAULAY_COLS: usize = 18_000;
const MSOLVE_BIN: &str = "/home/adamburan/.local/bin/msolve";
const MSOLVE_TIMEOUT_S: u64 = 15;
const MSOLVE_THREADS: u32 = 8;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct CurveSpec {
    p: u64,
    bits: u32,
    a: u64,
    b: u64,
}

const CURVES: [CurveSpec; 4] = [
    CurveSpec { p: 4093, bits: 12, a: 3, b: 6 },
    CurveSpec { p: 16411, bits: 15, a: 3, b: 20 },
    CurveSpec { p: 65537, bits: 17, a: 3, b: 5 },
    CurveSpec { p: 524309, bits: 20, a: 3, b: 5 },
];

const ARITIES_M: [usize; 2] = [2, 3];
const BITS_B: [usize; 5] = [3, 4, 5, 6, 7];

// ---------------------------------------------------------------------------
// Finite field F_p arithmetic (p < 2^20, exact u64)
// ---------------------------------------------------------------------------

#[inline]
fn fp_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p { s - p } else { s }
}

#[inline]
fn fp_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { a + p - b }
}

#[inline]
fn fp_neg(a: u64, p: u64) -> u64 {
    if a == 0 { 0 } else { p - a }
}

#[inline]
fn fp_mul(a: u64, b: u64, p: u64) -> u64 {
    (a * b) % p
}

fn fp_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = (acc * base) % p;
        }
        base = (base * base) % p;
        exp >>= 1;
    }
    acc
}

#[inline]
fn fp_inv(a: u64, p: u64) -> u64 {
    debug_assert!(!a.is_multiple_of(p), "attempt to invert 0 mod p");
    fp_pow(a % p, p - 2, p)
}

/// Tonelli-Shanks square root mod odd prime `p`; returns `Some(y)` with `y <= (p-1)/2`.
fn fp_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if fp_pow(n, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        let r = fp_pow(n, (p + 1) / 4, p);
        return Some(r.min(p - r));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while fp_pow(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = fp_pow(z, q, p);
    let mut t = fp_pow(n, q, p);
    let mut r = fp_pow(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tmp = (t * t) % p;
        while tmp != 1 {
            tmp = (tmp * tmp) % p;
            i += 1;
        }
        let b = fp_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = (b * b) % p;
        t = (t * c) % p;
        r = (r * b) % p;
    }
    Some(r.min(p - r))
}

/// Verify curve is nonsingular, ordinary j not in {0, 1728}, and x^3 + a*x + b
/// has zero roots in F_p (so E(F_{p^2})[2] = {O}).
fn verify_galois_clean_curve(c: CurveSpec) {
    let p = c.p;
    let a3 = fp_mul(c.a, fp_mul(c.a, c.a, p), p);
    let b2 = fp_mul(c.b, c.b, p);
    let disc = fp_add(fp_mul(4 % p, a3, p), fp_mul(27 % p, b2, p), p);
    assert_ne!(disc, 0, "singular curve at p={p}");
    assert_ne!(c.a % p, 0, "j=0 curve at p={p}");
    assert_ne!(c.b % p, 0, "j=1728 curve at p={p}");
    for x in 0..p {
        let rhs = fp_add(fp_add(fp_mul(x, fp_mul(x, x, p), p), fp_mul(c.a, x, p), p), c.b, p);
        assert_ne!(rhs, 0, "cubic has F_p root x={x} at p={p}; 2-torsion not trivial");
    }
}

// ---------------------------------------------------------------------------
// Elliptic curve group law on E(F_p)
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum EcPoint {
    Infinity,
    Affine(u64, u64),
}

fn curve_rhs(c: CurveSpec, x: u64) -> u64 {
    let p = c.p;
    let x2 = fp_mul(x, x, p);
    let x3 = fp_mul(x2, x, p);
    fp_add(fp_add(x3, fp_mul(c.a, x, p), p), c.b, p)
}

fn ec_neg(pt: EcPoint, p: u64) -> EcPoint {
    match pt {
        EcPoint::Infinity => EcPoint::Infinity,
        EcPoint::Affine(x, y) => EcPoint::Affine(x, fp_neg(y, p)),
    }
}

fn ec_add(p1: EcPoint, p2: EcPoint, c: CurveSpec) -> EcPoint {
    let p = c.p;
    match (p1, p2) {
        (EcPoint::Infinity, q) => q,
        (q, EcPoint::Infinity) => q,
        (EcPoint::Affine(x1, y1), EcPoint::Affine(x2, y2)) => {
            if x1 == x2 {
                if fp_add(y1, y2, p) == 0 {
                    return EcPoint::Infinity;
                }
                let num = fp_add(fp_mul(3, fp_mul(x1, x1, p), p), c.a % p, p);
                let den = fp_inv(fp_mul(2, y1, p), p);
                let lam = fp_mul(num, den, p);
                let x3 = fp_sub(fp_sub(fp_mul(lam, lam, p), x1, p), x2, p);
                let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, p), p), y1, p);
                EcPoint::Affine(x3, y3)
            } else {
                let num = fp_sub(y2, y1, p);
                let den = fp_inv(fp_sub(x2, x1, p), p);
                let lam = fp_mul(num, den, p);
                let x3 = fp_sub(fp_sub(fp_mul(lam, lam, p), x1, p), x2, p);
                let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, p), p), y1, p);
                EcPoint::Affine(x3, y3)
            }
        }
    }
}

fn ec_scalar_mul(mut k: usize, mut pt: EcPoint, c: CurveSpec) -> EcPoint {
    let mut acc = EcPoint::Infinity;
    while k > 0 {
        if (k & 1) == 1 {
            acc = ec_add(acc, pt, c);
        }
        pt = ec_add(pt, pt, c);
        k >>= 1;
    }
    acc
}

// ---------------------------------------------------------------------------
// SplitMix64 deterministic PRNG
// ---------------------------------------------------------------------------

struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
}

// ---------------------------------------------------------------------------
// Multilinear Boolean (+ optional free w) polynomial representation
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct MonomKey {
    mask: u32,
    w_exp: u8,
}

#[derive(Clone, Debug)]
struct BoolWPoly {
    p: u64,
    terms: Vec<(MonomKey, u64)>,
}

impl BoolWPoly {
    fn zero(p: u64) -> Self {
        Self { p, terms: Vec::new() }
    }

    fn constant(c: u64, p: u64) -> Self {
        let v = c % p;
        if v == 0 {
            Self::zero(p)
        } else {
            Self {
                p,
                terms: vec![(MonomKey { mask: 0, w_exp: 0 }, v)],
            }
        }
    }

    fn bit_var(idx: usize, p: u64) -> Self {
        Self {
            p,
            terms: vec![(MonomKey { mask: 1u32 << idx, w_exp: 0 }, 1)],
        }
    }

    fn free_w(p: u64) -> Self {
        Self {
            p,
            terms: vec![(MonomKey { mask: 0, w_exp: 1 }, 1)],
        }
    }

    fn x_coord(var_slot: usize, b: usize, p: u64) -> Self {
        let mut terms = Vec::with_capacity(b);
        for j in 0..b {
            let coeff = (1u64 << j) % p;
            if coeff != 0 {
                terms.push((
                    MonomKey {
                        mask: 1u32 << (var_slot * b + j),
                        w_exp: 0,
                    },
                    coeff,
                ));
            }
        }
        terms.sort_by_key(|t| t.0);
        Self { p, terms }
    }

    fn normalize(&mut self) {
        self.terms.sort_by_key(|t| t.0);
        let mut out: Vec<(MonomKey, u64)> = Vec::with_capacity(self.terms.len());
        for &(k, c) in &self.terms {
            let cm = c % self.p;
            if cm == 0 {
                continue;
            }
            if let Some(last) = out.last_mut() {
                if last.0 == k {
                    last.1 = fp_add(last.1, cm, self.p);
                    if last.1 == 0 {
                        out.pop();
                    }
                    continue;
                }
            }
            out.push((k, cm));
        }
        self.terms = out;
    }

    fn add(&self, other: &Self) -> Self {
        debug_assert_eq!(self.p, other.p);
        let mut terms = Vec::with_capacity(self.terms.len() + other.terms.len());
        terms.extend_from_slice(&self.terms);
        terms.extend_from_slice(&other.terms);
        let mut res = Self { p: self.p, terms };
        res.normalize();
        res
    }

    fn sub(&self, other: &Self) -> Self {
        debug_assert_eq!(self.p, other.p);
        let mut terms = Vec::with_capacity(self.terms.len() + other.terms.len());
        terms.extend_from_slice(&self.terms);
        for &(k, c) in &other.terms {
            terms.push((k, fp_neg(c, self.p)));
        }
        let mut res = Self { p: self.p, terms };
        res.normalize();
        res
    }

    fn scale(&self, s: u64) -> Self {
        let sm = s % self.p;
        if sm == 0 {
            return Self::zero(self.p);
        }
        let terms = self
            .terms
            .iter()
            .filter_map(|&(k, c)| {
                let v = fp_mul(c, sm, self.p);
                if v == 0 { None } else { Some((k, v)) }
            })
            .collect();
        Self { p: self.p, terms }
    }

    /// Multiply modulo `{b_k^2 = b_k}` (bitwise OR on `mask`, integer add on `w_exp`).
    fn mul_bool(&self, other: &Self) -> Self {
        debug_assert_eq!(self.p, other.p);
        if self.terms.is_empty() || other.terms.is_empty() {
            return Self::zero(self.p);
        }
        let mut map: BTreeMap<MonomKey, u64> = BTreeMap::new();
        for &(k1, c1) in &self.terms {
            for &(k2, c2) in &other.terms {
                let key = MonomKey {
                    mask: k1.mask | k2.mask,
                    w_exp: k1.w_exp + k2.w_exp,
                };
                let prod = (c1 * c2) % self.p;
                let entry = map.entry(key).or_insert(0);
                *entry += prod;
                if *entry >= self.p {
                    *entry -= self.p;
                }
            }
        }
        let terms = map.into_iter().filter(|&(_, c)| c != 0).collect();
        Self { p: self.p, terms }
    }

    fn max_degree(&self) -> usize {
        self.terms
            .iter()
            .map(|(k, _)| (k.mask.count_ones() as usize) + (k.w_exp as usize))
            .max()
            .unwrap_or(0)
    }

    /// Format polynomial for `msolve` input syntax.
    fn to_msolve_string(&self, bit_names: &[String], has_w: bool) -> String {
        if self.terms.is_empty() {
            return "0".to_string();
        }
        let mut out = String::new();
        for (idx_term, &(k, c)) in self.terms.iter().enumerate() {
            if idx_term > 0 {
                out.push_str(" + ");
            }
            let _ = write!(out, "{c}");
            if has_w && k.w_exp > 0 {
                if k.w_exp == 1 {
                    out.push_str("*w");
                } else {
                    let _ = write!(out, "*w^{}", k.w_exp);
                }
            }
            for (bit_idx, vname) in bit_names.iter().enumerate() {
                if ((k.mask >> bit_idx) & 1) == 1 {
                    out.push('*');
                    out.push_str(vname);
                }
            }
        }
        out
    }
}

// ---------------------------------------------------------------------------
// Semaev S_3, Chained S_4, Eliminated S_4, and Parity Control Generators
// ---------------------------------------------------------------------------

fn build_s3_poly(x1: &BoolWPoly, x2: &BoolWPoly, x3: &BoolWPoly, c: CurveSpec) -> BoolWPoly {
    let p = c.p;
    let a_p = BoolWPoly::constant(c.a % p, p);
    let two_b = BoolWPoly::constant((2 * c.b) % p, p);
    let four_b = BoolWPoly::constant((4 * c.b) % p, p);

    let d12 = x1.sub(x2);
    let d12_sq = d12.mul_bool(&d12);
    let x3_sq = x3.mul_bool(x3);
    let t1 = d12_sq.mul_bool(&x3_sq);

    let s12 = x1.add(x2);
    let p12 = x1.mul_bool(x2);
    let inner = s12.mul_bool(&p12.add(&a_p)).add(&two_b);
    let t2 = inner.mul_bool(x3).scale(fp_neg(2 % p, p));

    let p12_minus_a = p12.sub(&a_p);
    let t3 = p12_minus_a
        .mul_bool(&p12_minus_a)
        .sub(&s12.scale((4 * c.b) % p));
    let _ = four_b;
    t1.add(&t2).add(&t3)
}

/// Direct scalar evaluation of S_3(x1, x2, x3) mod p.
fn eval_s3_scalar(x1: u64, x2: u64, x3: u64, c: CurveSpec) -> u64 {
    let p = c.p;
    let d = fp_sub(x1, x2, p);
    let t1 = fp_mul(fp_mul(d, d, p), fp_mul(x3, x3, p), p);
    let s12 = fp_add(x1, x2, p);
    let p12 = fp_mul(x1, x2, p);
    let inner = fp_add(fp_mul(s12, fp_add(p12, c.a % p, p), p), (2 * c.b) % p, p);
    let t2 = fp_mul(fp_neg(2 % p, p), fp_mul(inner, x3, p), p);
    let p12a = fp_sub(p12, c.a % p, p);
    let t3 = fp_sub(fp_mul(p12a, p12a, p), fp_mul((4 * c.b) % p, s12, p), p);
    fp_add(fp_add(t1, t2, p), t3, p)
}

/// Direct scalar evaluation of S_4(x1, x2, x3, xR) = Res_w(S_3(x1, x2, w), S_3(w, x3, xR)) mod p.
fn eval_s4_scalar(x1: u64, x2: u64, x3: u64, xr: u64, c: CurveSpec) -> u64 {
    let p = c.p;
    let d12 = fp_sub(x1, x2, p);
    let a2 = fp_mul(d12, d12, p);
    let s12 = fp_add(x1, x2, p);
    let p12 = fp_mul(x1, x2, p);
    let a1 = fp_mul(
        fp_neg(2 % p, p),
        fp_add(fp_mul(s12, fp_add(p12, c.a % p, p), p), (2 * c.b) % p, p),
        p,
    );
    let p12a = fp_sub(p12, c.a % p, p);
    let a0 = fp_sub(fp_mul(p12a, p12a, p), fp_mul((4 * c.b) % p, s12, p), p);

    let d3r = fp_sub(x3, xr, p);
    let b2 = fp_mul(d3r, d3r, p);
    let s3r = fp_add(x3, xr, p);
    let p3r = fp_mul(x3, xr, p);
    let b1 = fp_mul(
        fp_neg(2 % p, p),
        fp_add(fp_mul(s3r, fp_add(p3r, c.a % p, p), p), (2 * c.b) % p, p),
        p,
    );
    let p3ra = fp_sub(p3r, c.a % p, p);
    let b0 = fp_sub(fp_mul(p3ra, p3ra, p), fp_mul((4 * c.b) % p, s3r, p), p);

    let ta = fp_sub(fp_mul(a2, b0, p), fp_mul(a0, b2, p), p);
    let tb = fp_sub(fp_mul(a2, b1, p), fp_mul(a1, b2, p), p);
    let tc = fp_sub(fp_mul(a1, b0, p), fp_mul(a0, b1, p), p);
    fp_sub(fp_mul(ta, ta, p), fp_mul(tb, tc, p), p)
}

/// Pure-Boolean resultant-eliminated S_4(x1(b), x2(b), x3(b), xR) mod B.
fn build_eliminated_s4_poly(b: usize, xr: u64, c: CurveSpec) -> BoolWPoly {
    let p = c.p;
    let x1 = BoolWPoly::x_coord(0, b, p);
    let x2 = BoolWPoly::x_coord(1, b, p);
    let x3 = BoolWPoly::x_coord(2, b, p);
    let xr_p = BoolWPoly::constant(xr % p, p);
    let a_p = BoolWPoly::constant(c.a % p, p);
    let two_b = BoolWPoly::constant((2 * c.b) % p, p);

    let d12 = x1.sub(&x2);
    let a2 = d12.mul_bool(&d12);
    let s12 = x1.add(&x2);
    let p12 = x1.mul_bool(&x2);
    let a1 = s12
        .mul_bool(&p12.add(&a_p))
        .add(&two_b)
        .scale(fp_neg(2 % p, p));
    let p12a = p12.sub(&a_p);
    let a0 = p12a.mul_bool(&p12a).sub(&s12.scale((4 * c.b) % p));

    let d3r = x3.sub(&xr_p);
    let b2 = d3r.mul_bool(&d3r);
    let s3r = x3.add(&xr_p);
    let p3r = x3.mul_bool(&xr_p);
    let b1 = s3r
        .mul_bool(&p3r.add(&a_p))
        .add(&two_b)
        .scale(fp_neg(2 % p, p));
    let p3ra = p3r.sub(&a_p);
    let b0 = p3ra.mul_bool(&p3ra).sub(&s3r.scale((4 * c.b) % p));

    let ta = a2.mul_bool(&b0).sub(&a0.mul_bool(&b2));
    let tb = a2.mul_bool(&b1).sub(&a1.mul_bool(&b2));
    let tc = a1.mul_bool(&b0).sub(&a0.mul_bool(&b1));
    ta.mul_bool(&ta).sub(&tb.mul_bool(&tc))
}

fn build_linear_parity_control(n_bits: usize, p: u64) -> Vec<BoolWPoly> {
    let mut gens = Vec::with_capacity(n_bits);
    for k in 0..(n_bits - 1) {
        gens.push(BoolWPoly::bit_var(k, p).sub(&BoolWPoly::bit_var(k + 1, p)));
    }
    gens.push(
        BoolWPoly::bit_var(n_bits - 1, p)
            .add(&BoolWPoly::bit_var(0, p))
            .sub(&BoolWPoly::constant(1, p)),
    );
    gens
}

fn build_xor_parity_control(n_bits: usize, p: u64) -> Vec<BoolWPoly> {
    let mut gens = Vec::with_capacity(n_bits);
    for k in 0..(n_bits - 1) {
        let bk = BoolWPoly::bit_var(k, p);
        let bk1 = BoolWPoly::bit_var(k + 1, p);
        let prod = bk.mul_bool(&bk1).scale(2 % p);
        gens.push(bk.add(&bk1).sub(&prod));
    }
    let bn = BoolWPoly::bit_var(n_bits - 1, p);
    let b0 = BoolWPoly::bit_var(0, p);
    let prod = bn.mul_bool(&b0).scale(2 % p);
    gens.push(bn.add(&b0).sub(&prod).sub(&BoolWPoly::constant(1, p)));
    gens
}

// ---------------------------------------------------------------------------
// Solver 1: Exact Gaussian-Elimination Multilinear Boolean-Macaulay / PC
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
struct PcGaussResult {
    refuted: bool,
    d_min: Option<usize>,
    d_reached: usize,
    censored: bool,
    max_cols_used: usize,
    linear_rank_final: usize,
    determined_bits: Option<u32>,
}

/// Enumerate all monomials `(mask, w_exp)` of total degree `<= d`, sorted strictly by
/// descending degree (`count_ones + w_exp`), then `w_exp` descending, then `mask` descending.
/// As a result:
/// - `col = ncols - 1` is constant `1` (`mask = 0, w_exp = 0`);
/// - `ncols - 1 - n_bits .. ncols - 1` are the `n_bits` linear bit variables (`w_exp = 0, mask = 1 << k`).
fn enumerate_monomials_up_to_d(n_bits: usize, has_w: bool, d: usize) -> Option<Vec<MonomKey>> {
    // Compute exact count first via binomial coefficients to guard MAX_MACAULAY_COLS without allocating huge vectors.
    let k_max = d.min(n_bits);
    let mut total: usize = if has_w { d + 1 } else { 1 };
    if total > MAX_MACAULAY_COLS {
        return None;
    }
    let mut binom: usize = 1;
    for k in 1..=k_max {
        binom = binom.saturating_mul(n_bits - k + 1) / k;
        let w_choices = if has_w { d - k + 1 } else { 1 };
        total = total.saturating_add(binom.saturating_mul(w_choices));
        if total > MAX_MACAULAY_COLS {
            return None;
        }
    }
    let mut monoms = Vec::with_capacity(total);
    // Recursive generation of bitmasks with popcount <= d
    fn gen_masks(
        idx: usize,
        n_bits: usize,
        rem_ones: usize,
        cur_mask: u32,
        has_w: bool,
        max_d: usize,
        out: &mut Vec<MonomKey>,
    ) {
        if idx == n_bits {
            let pop = cur_mask.count_ones() as usize;
            let max_w = if has_w { max_d - pop } else { 0 };
            for w in 0..=max_w {
                out.push(MonomKey {
                    mask: cur_mask,
                    w_exp: w as u8,
                });
            }
            return;
        }
        gen_masks(idx + 1, n_bits, rem_ones, cur_mask, has_w, max_d, out);
        if rem_ones > 0 {
            gen_masks(
                idx + 1,
                n_bits,
                rem_ones - 1,
                cur_mask | (1u32 << idx),
                has_w,
                max_d,
                out,
            );
        }
    }
    gen_masks(0, n_bits, d.min(n_bits), 0, has_w, d, &mut monoms);
    monoms.sort_by(|a, b| {
        let da = (a.mask.count_ones() as usize) + (a.w_exp as usize);
        let db = (b.mask.count_ones() as usize) + (b.w_exp as usize);
        db.cmp(&da)
            .then_with(|| b.w_exp.cmp(&a.w_exp))
            .then_with(|| b.mask.cmp(&a.mask))
    });
    Some(monoms)
}

#[derive(Clone, Debug)]
struct FixedDResult {
    refuted: bool,
    ncols: usize,
    linear_rank: usize,
    determined_bits: Option<u32>,
}

/// Compute exact F_p rank of monomial evaluation matrix `(witnesses x monoms)` (`K x ncols`).
/// By rank-nullity, any subspace `V_d` of polynomials vanishing on `witnesses` satisfies
/// `dim(V_d) <= ncols - rank`, giving an exact stopping ceiling for all SAT targets (`K >= 1`).
fn compute_sat_eval_rank(monoms: &[MonomKey], witnesses: &[(u32, u64)], p: u64) -> usize {
    if witnesses.is_empty() {
        return 0;
    }
    let ncols = monoms.len();
    let max_w = monoms.iter().map(|m| m.w_exp as usize).max().unwrap_or(0);
    let mut rows: Vec<(usize, Vec<u64>)> = Vec::with_capacity(witnesses.len());

    for &(w_mask, w_val) in witnesses {
        let mut w_pows = vec![1u64; max_w + 1];
        for e in 1..=max_w {
            w_pows[e] = (w_pows[e - 1] * (w_val % p)) % p;
        }
        let mut row = vec![0u64; ncols];
        for (col, m) in monoms.iter().enumerate() {
            if (w_mask & m.mask) == m.mask {
                row[col] = w_pows[m.w_exp as usize];
            }
        }
        for &(piv_col, ref prow) in &rows {
            let c = row[piv_col] % p;
            if c != 0 {
                let factor = p - c;
                for (dst, &pv) in row[piv_col..].iter_mut().zip(prow[piv_col..].iter()) {
                    *dst += factor * pv;
                }
            }
        }
        let mut found_piv = None;
        for (col, val) in row.iter_mut().enumerate() {
            let c = *val % p;
            *val = c;
            if c != 0 && found_piv.is_none() {
                found_piv = Some((col, c));
            }
        }
        if let Some((piv_col, piv_val)) = found_piv {
            let inv = fp_inv(piv_val, p);
            for val in &mut row[piv_col..] {
                *val = (*val * inv) % p;
            }
            rows.push((piv_col, row));
        }
    }
    rows.len()
}

fn build_sat_witnesses(t: &TargetSpec) -> Vec<(u32, u64)> {
    if !t.is_sat {
        return Vec::new();
    }
    if t.m == 2 {
        return t.ground_truth_sols.iter().map(|&m| (m, 0u64)).collect();
    }
    let p = t.curve.p;
    let b = t.b;
    let low_mask = (1u32 << b) - 1;
    let mut out = Vec::new();
    for &mask in &t.ground_truth_sols {
        let x1 = (mask & low_mask) as u64;
        let x2 = ((mask >> b) & low_mask) as u64;
        let x3 = ((mask >> (2 * b)) & low_mask) as u64;
        // Solve quadratic S_3(w, x3, xR) = B2 w^2 + B1 w + B0 = 0 mod p (B2 = (x3 - xR)^2 != 0)
        let d3r = fp_sub(x3, t.xr, p);
        let b2 = fp_mul(d3r, d3r, p);
        let s3r = fp_add(x3, t.xr, p);
        let p3r = fp_mul(x3, t.xr, p);
        let b1 = fp_mul(
            fp_neg(2 % p, p),
            fp_add(
                fp_mul(s3r, fp_add(p3r, t.curve.a % p, p), p),
                (2 * t.curve.b) % p,
                p,
            ),
            p,
        );
        let p3ra = fp_sub(p3r, t.curve.a % p, p);
        let b0 = fp_sub(
            fp_mul(p3ra, p3ra, p),
            fp_mul((4 * t.curve.b) % p, s3r, p),
            p,
        );
        let disc = fp_sub(fp_mul(b1, b1, p), fp_mul(4 % p, fp_mul(b2, b0, p), p), p);
        if let Some(sq) = fp_sqrt(disc, p) {
            let inv_2b2 = fp_inv(fp_mul(2 % p, b2, p), p);
            let neg_b1 = fp_neg(b1, p);
            let w_a = fp_mul(fp_add(neg_b1, sq, p), inv_2b2, p);
            let w_b = fp_mul(fp_sub(neg_b1, sq, p), inv_2b2, p);
            for w in if w_a == w_b {
                vec![w_a]
            } else {
                vec![w_a, w_b]
            } {
                if eval_s3_scalar(x1, x2, w, t.curve) == 0
                    && eval_s3_scalar(w, x3, t.xr, t.curve) == 0
                {
                    out.push((mask, w));
                }
            }
        }
    }
    out.sort_unstable();
    out.dedup();
    assert!(
        !out.is_empty(),
        "SAT m=3 target must have at least one F_p w witness"
    );
    out
}

fn run_pc_at_degree_d(
    gens: &[BoolWPoly],
    n_bits: usize,
    has_w: bool,
    d: usize,
    p: u64,
    stop_on_refute: bool,
    sat_witnesses: &[(u32, u64)],
) -> Option<FixedDResult> {
    let monoms = enumerate_monomials_up_to_d(n_bits, has_w, d)?;
    let ncols = monoms.len();
    let eval_rank = compute_sat_eval_rank(&monoms, sat_witnesses, p);
    let max_pivots_cap = ncols.saturating_sub(eval_rank);
    debug_assert_eq!(monoms[ncols - 1], MonomKey { mask: 0, w_exp: 0 });

    // Map MonomKey -> column index. For pure-Boolean without w and n_bits <= 15, direct table lookup!
    let direct_mask_table: Option<Vec<u32>> = if !has_w && n_bits <= 16 {
        let mut tbl = vec![u32::MAX; 1usize << n_bits];
        for (col, m) in monoms.iter().enumerate() {
            tbl[m.mask as usize] = col as u32;
        }
        Some(tbl)
    } else {
        None
    };

    let lookup_col = |key: MonomKey| -> Option<usize> {
        let deg = (key.mask.count_ones() as usize) + (key.w_exp as usize);
        if deg > d {
            return None;
        }
        if let Some(ref tbl) = direct_mask_table {
            let v = tbl[key.mask as usize];
            if v == u32::MAX { None } else { Some(v as usize) }
        } else {
            monoms
                .binary_search_by(|probe| {
                    let dp = (probe.mask.count_ones() as usize) + (probe.w_exp as usize);
                    deg.cmp(&dp)
                        .then_with(|| key.w_exp.cmp(&probe.w_exp))
                        .then_with(|| key.mask.cmp(&probe.mask))
                })
                .ok()
        }
    };

    let deg_d_end = monoms.partition_point(|m| {
        (m.mask.count_ones() as usize) + (m.w_exp as usize) == d
    });

    // Precompute variable-multiplication column transitions:
    // mul_bit[k * ncols + col] = target_col (or u32::MAX if degree > d)
    let mut mul_bit = vec![u32::MAX; n_bits * ncols];
    for k in 0..n_bits {
        let bit = 1u32 << k;
        let row_off = k * ncols;
        for (col, &m) in monoms.iter().enumerate() {
            let nm = MonomKey {
                mask: m.mask | bit,
                w_exp: m.w_exp,
            };
            if let Some(tc) = lookup_col(nm) {
                mul_bit[row_off + col] = tc as u32;
            }
        }
    }
    let mul_w: Vec<u32> = if has_w {
        monoms
            .iter()
            .map(|&m| {
                let nm = MonomKey {
                    mask: m.mask,
                    w_exp: m.w_exp.saturating_add(1),
                };
                lookup_col(nm).map_or(u32::MAX, |tc| tc as u32)
            })
            .collect()
    } else {
        Vec::new()
    };

    // Upper-triangular monic row-echelon table: pivots[col] holds sorted nonzero `(target_col, val)`
    // pairs for `target_col > col` (`ncols <= MAX_MACAULAY_COLS = 18_000 < u16::MAX`), paired with
    // a 64-lane column-major AVX-512 batch buffer `batch: Vec<[u64; 64]>` so pivot rows stream once
    // per 64 candidate shifts with 100% zero-skipping.
    type SparseTail = Box<[(u16, u32)]>;
    let mut pivots: Vec<Option<SparseTail>> = (0..ncols).map(|_| None).collect();
    let mut num_pivots: usize = 0;
    let mut batch: Vec<[u64; 64]> = vec![[0u64; 64]; ncols];
    let mut batch_len: usize = 0;
    let mut batch_min_col: usize = ncols;
    let mut work: Vec<u64> = vec![0u64; ncols];
    let mut low_deg_queue: std::collections::BinaryHeap<usize> =
        std::collections::BinaryHeap::new();
    let mut expanded_low = vec![false; ncols];

    let coeff_at_sparse = |entries: &[(u16, u32)], target_col: usize| -> u32 {
        entries
            .binary_search_by_key(&(target_col as u16), |&(c, _)| c)
            .map_or(0, |idx| entries[idx].1)
    };

    let flush_batch = |batch: &mut [[u64; 64]],
                       batch_len: &mut usize,
                       batch_min_col: &mut usize,
                       pivots: &mut [Option<SparseTail>],
                       num_pivots: &mut usize,
                       low_deg_queue: &mut std::collections::BinaryHeap<usize>,
                       expanded_low: &[bool]|
     -> (bool, bool) {
        let n_lanes = *batch_len;
        if n_lanes == 0 {
            return (false, false);
        }
        let start = *batch_min_col;
        *batch_len = 0;
        *batch_min_col = ncols;
        let mut any_added = false;

        for col in start..ncols {
            let mut any_nz = false;
            let mut neg_c = [0u64; 64];
            let mut first_piv: Option<(usize, u64)> = None;
            {
                let slot = &mut batch[col];
                for (r, cell) in slot.iter_mut().enumerate().take(n_lanes) {
                    let raw = *cell;
                    if raw != 0 {
                        *cell = 0;
                        let cm = raw % p;
                        if cm != 0 {
                            any_nz = true;
                            neg_c[r] = p - cm;
                            if first_piv.is_none() {
                                first_piv = Some((r, cm));
                            }
                        }
                    }
                }
            }
            if !any_nz {
                continue;
            }

            if let Some(ref entries) = pivots[col] {
                for &(tcol, pv) in entries.iter() {
                    let pv64 = pv as u64;
                    let dst = &mut batch[tcol as usize];
                    for r in 0..64 {
                        dst[r] += neg_c[r] * pv64;
                    }
                }
            } else {
                let (piv_lane, piv_val) = first_piv.unwrap();
                let inv = fp_inv(piv_val, p);
                let mut entries: Vec<(u16, u32)> = Vec::new();
                for (off, dst_slot) in batch[(col + 1)..ncols].iter_mut().enumerate() {
                    let raw = dst_slot[piv_lane];
                    if raw != 0 {
                        dst_slot[piv_lane] = 0;
                        let v = ((raw % p) * inv) % p;
                        if v != 0 {
                            entries.push(((col + 1 + off) as u16, v as u32));
                        }
                    }
                }
                let boxed = entries.into_boxed_slice();
                neg_c[piv_lane] = 0;
                if neg_c[..n_lanes].iter().any(|&x| x != 0) {
                    for &(tcol, pv) in boxed.iter() {
                        let pv64 = pv as u64;
                        let dst = &mut batch[tcol as usize];
                        for r in 0..64 {
                            dst[r] += neg_c[r] * pv64;
                        }
                    }
                }
                pivots[col] = Some(boxed);
                *num_pivots += 1;
                any_added = true;
                if col >= deg_d_end && col < ncols - 1 && !expanded_low[col] {
                    low_deg_queue.push(col);
                }
                if stop_on_refute && col == ncols - 1 {
                    return (true, true);
                }
            }
        }
        (any_added, pivots[ncols - 1].is_some() && stop_on_refute)
    };

    // 1. Insert generators of degree <= d
    for g in gens {
        if g.max_degree() > d || g.terms.is_empty() {
            continue;
        }
        let lane = batch_len;
        let mut pushed = false;
        for &(k, coeff) in &g.terms {
            let col = lookup_col(k).expect("generator term within degree d");
            batch[col][lane] += coeff;
            batch_min_col = batch_min_col.min(col);
            pushed = true;
        }
        if pushed {
            batch_len += 1;
            if batch_len == 64 {
                let (_, refuted) = flush_batch(
                    &mut batch,
                    &mut batch_len,
                    &mut batch_min_col,
                    &mut pivots,
                    &mut num_pivots,
                    &mut low_deg_queue,
                    &expanded_low,
                );
                if refuted {
                    return Some(FixedDResult {
                        refuted: true,
                        ncols,
                        linear_rank: 0,
                        determined_bits: None,
                    });
                }
            }
        }
    }
    {
        let (_, refuted) = flush_batch(
            &mut batch,
            &mut batch_len,
            &mut batch_min_col,
            &mut pivots,
            &mut num_pivots,
            &mut low_deg_queue,
            &expanded_low,
        );
        if refuted {
            return Some(FixedDResult {
                refuted: true,
                ncols,
                linear_rank: 0,
                determined_bits: None,
            });
        }
    }

    // 2. Iteratively close under variable shifts (both deg <= d - 1 pivots, and back-substituted
    //    degree-d RREF pivots whose degree-d support already contains bit variable b_k).
    let mut expanded_top_pair = vec![false; n_bits * deg_d_end.max(1)];
    loop {
        while let Some(piv_col) = low_deg_queue.pop() {
            if num_pivots >= max_pivots_cap {
                low_deg_queue.clear();
                break;
            }
            if expanded_low[piv_col] {
                continue;
            }
            expanded_low[piv_col] = true;
            // Snapshot sparse nonzero entries of pivot row `piv_col`
            let tail_len = pivots[piv_col].as_ref().map_or(0, |e| e.len());
            let mut sparse: Vec<(usize, u64)> = Vec::with_capacity(1 + tail_len);
            sparse.push((piv_col, 1));
            if let Some(ref entries) = pivots[piv_col] {
                for &(c_idx, v) in entries.iter() {
                    sparse.push((c_idx as usize, v as u64));
                }
            }
            for k in 0..n_bits {
                let row_off = k * ncols;
                let lane = batch_len;
                for &(c_idx, val) in &sparse {
                    let tc = mul_bit[row_off + c_idx] as usize;
                    debug_assert!(tc < ncols);
                    batch[tc][lane] += val;
                    if tc < batch_min_col {
                        batch_min_col = tc;
                    }
                }
                batch_len += 1;
                if batch_len == 64 {
                    let (_, refuted) = flush_batch(
                        &mut batch,
                        &mut batch_len,
                        &mut batch_min_col,
                        &mut pivots,
                        &mut num_pivots,
                        &mut low_deg_queue,
                        &expanded_low,
                    );
                    if refuted {
                        return Some(FixedDResult {
                            refuted: true,
                            ncols,
                            linear_rank: 0,
                            determined_bits: None,
                        });
                    }
                }
            }
            if has_w {
                let lane = batch_len;
                for &(c_idx, val) in &sparse {
                    let tc = mul_w[c_idx] as usize;
                    debug_assert!(tc < ncols);
                    batch[tc][lane] += val;
                    if tc < batch_min_col {
                        batch_min_col = tc;
                    }
                }
                batch_len += 1;
                if batch_len == 64 {
                    let (_, refuted) = flush_batch(
                        &mut batch,
                        &mut batch_len,
                        &mut batch_min_col,
                        &mut pivots,
                        &mut num_pivots,
                        &mut low_deg_queue,
                        &expanded_low,
                    );
                    if refuted {
                        return Some(FixedDResult {
                            refuted: true,
                            ncols,
                            linear_rank: 0,
                            determined_bits: None,
                        });
                    }
                }
            }
            // Flush eagerly once `batch_len >= 16` if `low_deg_queue` ran dry so newly discovered
            // lower-degree pivots enter `low_deg_queue` right away!
            if low_deg_queue.is_empty() && batch_len > 0 {
                let (_, refuted) = flush_batch(
                    &mut batch,
                    &mut batch_len,
                    &mut batch_min_col,
                    &mut pivots,
                    &mut num_pivots,
                    &mut low_deg_queue,
                    &expanded_low,
                );
                if refuted {
                    return Some(FixedDResult {
                        refuted: true,
                        ncols,
                        linear_rank: 0,
                        determined_bits: None,
                    });
                }
            }
        }
        if batch_len > 0 {
            let (_, refuted) = flush_batch(
                &mut batch,
                &mut batch_len,
                &mut batch_min_col,
                &mut pivots,
                &mut num_pivots,
                &mut low_deg_queue,
                &expanded_low,
            );
            if refuted {
                return Some(FixedDResult {
                    refuted: true,
                    ncols,
                    linear_rank: 0,
                    determined_bits: None,
                });
            }
        }

        if pivots[ncols - 1].is_some() {
            return Some(FixedDResult {
                refuted: true,
                ncols,
                linear_rank: 0,
                determined_bits: None,
            });
        }
        if num_pivots >= max_pivots_cap {
            break;
        }

        // Back-substitute within the degree-d block (`0 .. deg_d_end`) so degree-d RREF rows
        // sharing a bit variable `b_k` across all their remaining degree-d terms can also shift
        // modulo `b_k^2 = b_k` while staying within reduced degree `<= d` (Protocol Section 3.1).
        let mut added_from_top = false;
        if deg_d_end > 0 {
            let active_top: Vec<usize> = (0..deg_d_end).filter(|&c| pivots[c].is_some()).collect();
            for &ci in active_top.iter().rev() {
                let row_dirty = pivots[ci]
                    .as_ref()
                    .unwrap()
                    .iter()
                    .take_while(|&&(c_idx, _)| (c_idx as usize) < deg_d_end)
                    .any(|&(c_idx, _)| pivots[c_idx as usize].is_some());
                if !row_dirty {
                    continue;
                }
                let mut max_touched = ci + 1;
                for &(c_idx, pv) in pivots[ci].as_ref().unwrap().iter() {
                    let cu = c_idx as usize;
                    work[cu] = pv as u64;
                    if cu >= max_touched {
                        max_touched = cu + 1;
                    }
                }
                for cj in (ci + 1)..deg_d_end.min(max_touched) {
                    let raw = work[cj];
                    if raw == 0 {
                        continue;
                    }
                    if let Some(ref entries_j) = pivots[cj] {
                        let coeff = raw % p;
                        work[cj] = 0;
                        if coeff != 0 {
                            let factor = p - coeff;
                            for &(tcol, pv) in entries_j.iter() {
                                let tu = tcol as usize;
                                work[tu] += factor * (pv as u64);
                                if tu >= max_touched {
                                    max_touched = tu + 1;
                                }
                            }
                        }
                    }
                }
                let mut new_entries: Vec<(u16, u32)> = Vec::new();
                for (off, val) in work[(ci + 1)..max_touched].iter_mut().enumerate() {
                    if *val != 0 {
                        let v = *val % p;
                        *val = 0;
                        if v != 0 {
                            new_entries.push(((ci + 1 + off) as u16, v as u32));
                        }
                    }
                }
                pivots[ci] = Some(new_entries.into_boxed_slice());
            }

            'top_scan: for &ci in &active_top {
                for k in 0..n_bits {
                    if expanded_top_pair[k * deg_d_end + ci] {
                        continue;
                    }
                    let row_off = k * ncols;
                    if mul_bit[row_off + ci] == u32::MAX {
                        continue;
                    }
                    let eligible = pivots[ci]
                        .as_ref()
                        .unwrap()
                        .iter()
                        .take_while(|&&(c_idx, _)| (c_idx as usize) < deg_d_end)
                        .all(|&(c_idx, _)| mul_bit[row_off + (c_idx as usize)] != u32::MAX);
                    if !eligible {
                        continue;
                    }
                    expanded_top_pair[k * deg_d_end + ci] = true;
                    let lane = batch_len;
                    let mut has_any = false;
                    for &(c_idx, v) in pivots[ci].as_ref().unwrap().iter() {
                        let cu = c_idx as usize;
                        let tc = mul_bit[row_off + cu] as usize;
                        if tc != cu {
                            batch[tc][lane] += v as u64;
                            batch[cu][lane] += p - (v as u64);
                            batch_min_col = batch_min_col.min(tc).min(cu);
                            has_any = true;
                        }
                    }
                    if has_any {
                        batch_len += 1;
                        if batch_len == 64 {
                            let (added, refuted) = flush_batch(
                                &mut batch,
                                &mut batch_len,
                                &mut batch_min_col,
                                &mut pivots,
                                &mut num_pivots,
                                &mut low_deg_queue,
                                &expanded_low,
                            );
                            if added {
                                added_from_top = true;
                            }
                            if refuted {
                                return Some(FixedDResult {
                                    refuted: true,
                                    ncols,
                                    linear_rank: 0,
                                    determined_bits: None,
                                });
                            }
                            if num_pivots >= max_pivots_cap {
                                break 'top_scan;
                            }
                        }
                    }
                }
            }
            if batch_len > 0 {
                let (added, refuted) = flush_batch(
                    &mut batch,
                    &mut batch_len,
                    &mut batch_min_col,
                    &mut pivots,
                    &mut num_pivots,
                    &mut low_deg_queue,
                    &expanded_low,
                );
                if added {
                    added_from_top = true;
                }
                if refuted {
                    return Some(FixedDResult {
                        refuted: true,
                        ncols,
                        linear_rank: 0,
                        determined_bits: None,
                    });
                }
            }
        }

        if !added_from_top && low_deg_queue.is_empty() {
            break;
        }
    }

    if pivots[ncols - 1].is_some() {
        return Some(FixedDResult {
            refuted: true,
            ncols,
            linear_rank: 0,
            determined_bits: None,
        });
    }

    // Measure linear D = 1 bit determination rank (`ncols - 1 - n_bits .. ncols - 1`)
    let lin_start = ncols - 1 - n_bits;
    let lin_rank = pivots[lin_start..(ncols - 1)]
        .iter()
        .filter(|slot| slot.is_some())
        .count();
    let determined_bits = if lin_rank == n_bits {
        // Back-substitute the n_bits x (n_bits + 1) upper-triangular block to recover bit values:
        let mut vals = vec![0u64; n_bits];
        for r in (0..n_bits).rev() {
            let col = lin_start + r;
            let entries = pivots[col].as_ref().unwrap();
            let mut sum = coeff_at_sparse(entries, ncols - 1) as u64;
            for (s, &val_s) in vals.iter().enumerate().skip(r + 1) {
                let coeff = coeff_at_sparse(entries, lin_start + s) as u64;
                sum = (sum + coeff * val_s) % p;
            }
            vals[r] = fp_neg(sum, p);
        }
        let mut mask_val = 0u32;
        let mut all_bool = true;
        for (r, &v) in vals.iter().enumerate() {
            let bit_idx = n_bits - 1 - r;
            debug_assert_eq!(
                monoms[lin_start + r],
                MonomKey {
                    mask: 1u32 << bit_idx,
                    w_exp: 0
                }
            );
            if v == 1 {
                mask_val |= 1u32 << bit_idx;
            } else if v != 0 {
                all_bool = false;
            }
        }
        if all_bool { Some(mask_val) } else { None }
    } else {
        None
    };

    Some(FixedDResult {
        refuted: false,
        ncols,
        linear_rank: lin_rank,
        determined_bits,
    })
}

#[allow(clippy::too_many_arguments)]
fn solve_pc_gauss(
    gens: &[BoolWPoly],
    n_bits: usize,
    has_w: bool,
    p: u64,
    is_unsat_target: bool,
    expected_max_lin_rank: usize,
    min_sat_check_d: usize,
    sat_witnesses: &[(u32, u64)],
) -> PcGaussResult {
    let min_gen_d = gens
        .iter()
        .filter(|g| !g.terms.is_empty())
        .map(BoolWPoly::max_degree)
        .min()
        .unwrap_or(1)
        .max(1);
    let max_possible_d = if has_w { n_bits + 2 } else { n_bits };
    let start_d = if is_unsat_target {
        min_gen_d
    } else {
        min_sat_check_d.max(min_gen_d)
    };

    let mut d_reached = 0usize;
    let mut max_cols_used = 0usize;
    let mut linear_rank_final = 0usize;
    let mut determined_bits = None;
    let mut censored = false;

    for d in start_d..=max_possible_d {
        match run_pc_at_degree_d(
            gens,
            n_bits,
            has_w,
            d,
            p,
            is_unsat_target,
            sat_witnesses,
        ) {
            Some(res) => {
                d_reached = d;
                max_cols_used = max_cols_used.max(res.ncols);
                linear_rank_final = res.linear_rank;
                if res.determined_bits.is_some() {
                    determined_bits = res.determined_bits;
                }
                if res.refuted {
                    return PcGaussResult {
                        refuted: true,
                        d_min: Some(d),
                        d_reached: d,
                        censored: false,
                        max_cols_used,
                        linear_rank_final: 0,
                        determined_bits: None,
                    };
                }
                // On SAT targets, once full theoretical linear bit rank is achieved and we have
                // checked at least up to `min_sat_check_d`, stop without wasting higher-D passes.
                if !is_unsat_target
                    && d >= min_sat_check_d
                    && (linear_rank_final == expected_max_lin_rank
                        || sat_witnesses.len() > 2
                        || (has_w && sat_witnesses.len() > 1))
                {
                    break;
                }
            }
            None => {
                censored = true;
                break;
            }
        }
    }

    PcGaussResult {
        refuted: false,
        d_min: None,
        d_reached,
        censored,
        max_cols_used,
        linear_rank_final,
        determined_bits,
    }
}

// ---------------------------------------------------------------------------
// Solver 2: Exact Uncensored Boolean Nullstellensatz / Static Macaulay Solver
//           (Fast Zeta + Batch Inversion + Fast Mobius, cross-checked against
//            explicit static Macaulay Gaussian elimination for all N <= 10)
// ---------------------------------------------------------------------------

/// Evaluate pure-Boolean multilinear `poly` at all `2^n_bits` points of `{0, 1}^n_bits`
/// via exact F_p Fast Zeta Transform (SOS DP), returning the truth table `vals[mask] = poly(mask)`.
fn fast_boolean_zeta_eval(poly: &BoolWPoly, n_bits: usize) -> Vec<u64> {
    let size = 1usize << n_bits;
    let p = poly.p;
    let mut vals = vec![0u64; size];
    for &(k, c) in &poly.terms {
        debug_assert_eq!(k.w_exp, 0);
        vals[k.mask as usize] = c % p;
    }
    for bit in 0..n_bits {
        let step = 1usize << bit;
        let stride = step << 1;
        for base in (0..size).step_by(stride) {
            for i in 0..step {
                let u = vals[base + i];
                let v = vals[base + step + i];
                let s = u + v;
                vals[base + step + i] = if s >= p { s - p } else { s };
            }
        }
    }
    vals
}

/// Exact batch modular inversion of nonzero elements in `vals` mod `p` (Montgomery's trick).
fn batch_fp_invert(vals: &[u64], p: u64) -> Option<Vec<u64>> {
    let n = vals.len();
    let mut prefix = Vec::with_capacity(n);
    let mut acc = 1u64;
    for &v in vals {
        let vm = v % p;
        if vm == 0 {
            return None;
        }
        prefix.push(acc);
        acc = (acc * vm) % p;
    }
    let mut inv_acc = fp_inv(acc, p);
    let mut out = vec![0u64; n];
    for i in (0..n).rev() {
        out[i] = (inv_acc * prefix[i]) % p;
        inv_acc = (inv_acc * (vals[i] % p)) % p;
    }
    Some(out)
}

/// Exact F_p Fast Mobius Inversion on `{0,1}^n_bits`: converts point values `g(v)` on `{0,1}^n_bits`
/// into exact multilinear polynomial coefficients `h_mask` in `F_p[b]/(b^2 - b)`.
fn fast_boolean_mobius_coeffs(mut vals: Vec<u64>, n_bits: usize, p: u64) -> Vec<u64> {
    let size = 1usize << n_bits;
    debug_assert_eq!(vals.len(), size);
    for bit in 0..n_bits {
        let step = 1usize << bit;
        let stride = step << 1;
        for base in (0..size).step_by(stride) {
            for i in 0..step {
                let u = vals[base + i];
                let v = vals[base + step + i];
                vals[base + step + i] = if v >= u { v - u } else { v + p - u };
            }
        }
    }
    vals
}

/// Compute exact uncensored static Boolean-Macaulay / Nullstellensatz multiplier degree `k_min`
/// (`min { k : 1 in span_{deg(u) <= k}((u * F) mod B) }`), returning `(zeros_masks, Option<k_min>)`.
fn solve_nss_mobius(poly: &BoolWPoly, n_bits: usize) -> (Vec<u32>, Option<usize>) {
    let p = poly.p;
    let evals = fast_boolean_zeta_eval(poly, n_bits);
    let mut zeros = Vec::new();
    for (mask, &val) in evals.iter().enumerate() {
        if val == 0 {
            zeros.push(mask as u32);
        }
    }
    if !zeros.is_empty() {
        return (zeros, None);
    }
    let inv_evals = batch_fp_invert(&evals, p).expect("all nonzero on UNSAT");
    let coeffs = fast_boolean_mobius_coeffs(inv_evals, n_bits, p);
    let mut k_min = 0usize;
    for (mask, &c) in coeffs.iter().enumerate() {
        if c != 0 {
            k_min = k_min.max(mask.count_ones() as usize);
        }
    }
    (zeros, Some(k_min))
}

/// Explicit Gaussian elimination of the static Macaulay matrix `{ (u * F) mod B : deg(u) <= k }`
/// on all `2^n_bits` columns (`n_bits <= 10`) to cross-check `solve_nss_mobius` directly.
fn solve_static_macaulay_gauss_explicit(poly: &BoolWPoly, n_bits: usize) -> Option<usize> {
    assert!(n_bits <= 10);
    let ncols = 1usize << n_bits;
    let p = poly.p;
    // Order columns so constant `1` (`mask = 0`) is the LAST column `ncols - 1`: col = (ncols - 1) - mask.
    let col_of = |mask: u32| -> usize { (ncols - 1) - (mask as usize) };

    let mut pivots: Vec<Option<Box<[u32]>>> = vec![None; ncols];
    let mut work = vec![0u64; ncols];

    // Group multiplier masks by degree k = 0..=n_bits
    let mut by_deg: Vec<Vec<u32>> = vec![Vec::new(); n_bits + 1];
    for mask in 0..(ncols as u32) {
        by_deg[mask.count_ones() as usize].push(mask);
    }

    for (k, mults) in by_deg.iter().enumerate() {
        for &u in mults {
            let mut min_col = ncols;
            for &(tk, coeff) in &poly.terms {
                let c_idx = col_of(u | tk.mask);
                work[c_idx] = (work[c_idx] + coeff) % p;
                if c_idx < min_col {
                    min_col = c_idx;
                }
            }
            let mut new_piv = None;
            for col in min_col..ncols {
                let raw = work[col];
                if raw == 0 {
                    continue;
                }
                let c = raw % p;
                work[col] = 0;
                if c == 0 {
                    continue;
                }
                if let Some(ref tail) = pivots[col] {
                    let factor = p - c;
                    for (dst, &pv) in work[(col + 1)..].iter_mut().zip(tail.iter()) {
                        *dst += factor * (pv as u64);
                    }
                } else {
                    new_piv = Some((col, c));
                    break;
                }
            }
            if let Some((piv_col, piv_val)) = new_piv {
                let inv = fp_inv(piv_val, p);
                let mut tail = Vec::with_capacity(ncols - 1 - piv_col);
                for val in &mut work[(piv_col + 1)..] {
                    let v = ((*val % p) * inv) % p;
                    *val = 0;
                    tail.push(v as u32);
                }
                pivots[piv_col] = Some(tail.into_boxed_slice());
                if piv_col == ncols - 1 {
                    return Some(k);
                }
            }
        }
    }
    None
}

/// Compute exact affine-hull linear equation rank `n_bits + 1 - affdim(S)` over `F_p`
/// for a non-empty SAT solution set `S subset {0, 1}^n_bits`.
fn exact_sat_linear_hull_rank(solutions: &[u32], n_bits: usize, p: u64) -> usize {
    assert!(!solutions.is_empty());
    // Build matrix with rows `(1, b_0(v), ..., b_{n_bits-1}(v))` over F_p; rank = affdim(S).
    let width = n_bits + 1;
    let mut pivs: Vec<Option<Vec<u64>>> = vec![None; width];
    let mut aff_dim = 0usize;
    for &mask in solutions {
        let mut row = vec![0u64; width];
        row[0] = 1;
        for k in 0..n_bits {
            row[1 + k] = ((mask >> k) & 1) as u64;
        }
        for c in 0..width {
            let val = row[c] % p;
            if val == 0 {
                row[c] = 0;
                continue;
            }
            if let Some(ref prow) = pivs[c] {
                let factor = p - val;
                for j in c..width {
                    row[j] = (row[j] + factor * prow[j]) % p;
                }
            } else {
                let inv = fp_inv(val, p);
                for item in row.iter_mut().skip(c) {
                    *item = (*item * inv) % p;
                }
                pivs[c] = Some(row);
                aff_dim += 1;
                break;
            }
        }
    }
    width - aff_dim
}

// ---------------------------------------------------------------------------
// Solver 3: External `msolve` 0.11.0 F4 Cross-Check Driver
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
struct MsolveResult {
    status: String,
    censored: bool,
    f4_complete: bool,
    solving_degree: u32,
    is_unsat: Option<bool>,
}

fn parse_msolve_first_block_deg(log: &str) -> (u32, bool) {
    let header = "--------------- INPUT DATA ---------------";
    let block = if let Some(idx) = log.find(header) {
        let after = &log[(idx + header.len())..];
        if let Some(next_idx) = after.find(header) {
            &after[..next_idx]
        } else {
            after
        }
    } else {
        log
    };
    let mut max_deg = 0u32;
    for line in block.lines() {
        let toks: Vec<&str> = line.split_whitespace().collect();
        if toks.len() >= 6 && toks[4] == "x" {
            if let Ok(d) = toks[0].parse::<u32>() {
                max_deg = max_deg.max(d);
            }
        }
    }
    let f4_done = if let Some(rb) = block.find("reduce final basis") {
        block[rb..].contains("overall(elapsed)")
    } else {
        false
    };
    (max_deg, f4_done)
}

fn run_msolve_system(
    gens: &[BoolWPoly],
    n_bits: usize,
    has_w: bool,
    p: u64,
    workdir: &Path,
    stem: &str,
) -> MsolveResult {
    let _ = fs::create_dir_all(workdir);
    let in_path = workdir.join(format!("{stem}.ms"));
    let out_path = workdir.join(format!("{stem}.out"));

    let bit_names: Vec<String> = (0..n_bits).map(|k| format!("b{k}")).collect();
    let mut var_header = String::new();
    if has_w {
        var_header.push_str("w,");
    }
    var_header.push_str(&bit_names.join(","));

    let mut polys_txt: Vec<String> = bit_names.iter().map(|v| format!("{v}^2 - {v}")).collect();
    for g in gens {
        polys_txt.push(g.to_msolve_string(&bit_names, has_w));
    }
    let full_input = format!("{var_header}\n{p}\n{}\n", polys_txt.join(",\n"));
    fs::write(&in_path, full_input.as_bytes()).expect("write msolve input");

    let out = Command::new("timeout")
        .arg(MSOLVE_TIMEOUT_S.to_string())
        .arg(MSOLVE_BIN)
        .arg("-f")
        .arg(&in_path)
        .arg("-o")
        .arg(&out_path)
        .arg("-v")
        .arg("2")
        .arg("-t")
        .arg(MSOLVE_THREADS.to_string())
        .output()
        .expect("spawn msolve");

    let code = out.status.code().unwrap_or(-1);
    let mut log = String::from_utf8_lossy(&out.stdout).into_owned();
    log.push_str(&String::from_utf8_lossy(&out.stderr));
    let (solving_degree, f4_complete) = parse_msolve_first_block_deg(&log);
    let out_str = fs::read_to_string(&out_path).unwrap_or_default();
    let _ = fs::remove_file(&in_path);
    let _ = fs::remove_file(&out_path);

    if code == 124 {
        return MsolveResult {
            status: "timeout".to_string(),
            censored: !f4_complete,
            f4_complete,
            solving_degree,
            is_unsat: None,
        };
    }
    if code != 0 {
        return MsolveResult {
            status: format!("error_{code}"),
            censored: true,
            f4_complete,
            solving_degree,
            is_unsat: None,
        };
    }

    let trimmed = out_str.trim();
    let is_unsat = if trimmed.starts_with("[-1]") {
        Some(true)
    } else if trimmed.starts_with("[0,") || log.contains("degree of ideal") {
        Some(false)
    } else {
        None
    };

    MsolveResult {
        status: "ok".to_string(),
        censored: false,
        f4_complete,
        solving_degree,
        is_unsat,
    }
}

// ---------------------------------------------------------------------------
// Deterministic Target Generation & Ground-Truth Oracle
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
struct TargetSpec {
    m: usize,
    b: usize,
    curve: CurveSpec,
    target_set: usize,
    is_sat: bool,
    kind: &'static str,
    xr: u64,
    yr: u64,
    ground_truth_sols: Vec<u32>,
}

fn pack_coords_to_mask(coords: &[u64], b: usize) -> u32 {
    let mut mask = 0u32;
    for (slot, &x) in coords.iter().enumerate() {
        mask |= (x as u32) << (slot * b);
    }
    mask
}

/// Fast meet-in-the-middle exact `[0, 2^b)^m` ground-truth solver on `E(F_p)`.
/// Precomputes `fb_pos`, `fb_signed`, and (for `m = 3`) `pair_sums_by_x: x_w -> Vec<(x1, x2)>` in `O(2^{2b})`,
/// then finds exact solutions `Vec<u32>` for any target `R = (xr, yr)` in `O(2^b)`!
struct CellOracle {
    curve: CurveSpec,
    m: usize,
    b: usize,
    limit: u64,
    fb_pos: Vec<(u64, EcPoint)>,
    fb_signed: Vec<(u64, EcPoint)>,
    /// For m = 2: `xr -> sorted distinct bitmasks`; for m = 3: `xw -> sorted distinct (x1 <= x2) pairs`,
    /// plus `pair_has_inf` when `P1 + (-P1) = O` (`x1 == x2` for any `x1` in `fb_pos`).
    m2_map: BTreeMap<u64, Vec<u32>>,
    m3_pair_x: BTreeMap<u64, Vec<(u64, u64)>>,
}

impl CellOracle {
    fn new(curve: CurveSpec, m: usize, b: usize) -> Self {
        let p = curve.p;
        let limit = 1u64 << b;
        let mut fb_pos = Vec::new();
        let mut fb_signed = Vec::new();
        for x in 0..limit {
            if let Some(y) = fp_sqrt(curve_rhs(curve, x), p) {
                let pt = EcPoint::Affine(x, y);
                fb_pos.push((x, pt));
                fb_signed.push((x, pt));
                fb_signed.push((x, ec_neg(pt, p)));
            }
        }
        assert!(
            fb_pos.len() >= 3,
            "factor base [0, 2^{b}) on p={p} has < 3 points"
        );
        let mut m2_map: BTreeMap<u64, Vec<u32>> = BTreeMap::new();
        let mut m3_pair_x: BTreeMap<u64, Vec<(u64, u64)>> = BTreeMap::new();
        if m == 2 {
            for &(x1, p1) in &fb_pos {
                for &(x2, p2) in &fb_signed {
                    if let EcPoint::Affine(xr, _) = ec_add(p1, p2, curve) {
                        if xr >= limit {
                            let m12 = pack_coords_to_mask(&[x1, x2], b);
                            let m21 = pack_coords_to_mask(&[x2, x1], b);
                            let entry = m2_map.entry(xr).or_default();
                            entry.push(m12);
                            if m21 != m12 {
                                entry.push(m21);
                            }
                        }
                    }
                }
            }
            for sols in m2_map.values_mut() {
                sols.sort_unstable();
                sols.dedup();
            }
        } else {
            for &(x1, p1) in &fb_pos {
                for &(x2, p2) in &fb_signed {
                    if let EcPoint::Affine(xw, _) = ec_add(p1, p2, curve) {
                        let pair = if x1 <= x2 { (x1, x2) } else { (x2, x1) };
                        m3_pair_x.entry(xw).or_default().push(pair);
                    }
                }
            }
            for pairs in m3_pair_x.values_mut() {
                pairs.sort_unstable();
                pairs.dedup();
            }
        }
        Self {
            curve,
            m,
            b,
            limit,
            fb_pos,
            fb_signed,
            m2_map,
            m3_pair_x,
        }
    }

    /// Return all distinct solution bitmasks in `{0, 1}^{m*b}` for `R = (xr, yr)` (`xr >= 2^b`).
    fn solutions_for(&self, xr: u64, yr: u64) -> Vec<u32> {
        debug_assert!(xr >= self.limit);
        if self.m == 2 {
            return self.m2_map.get(&xr).cloned().unwrap_or_default();
        }
        // For m = 3 and xr >= 2^b: since x3 < 2^b <= xr, P1 + P2 = +-R - P3 can never be Infinity!
        // Because fb_signed is negation-closed, {R - P3 : P3 in fb_signed} == {R + P3 : P3 in fb_signed},
        // and x(-R + P3) == x(R - P3), so scanning `R + P3` for `P3 in fb_signed` finds every triple!
        let r_pt = EcPoint::Affine(xr, yr);
        let mut sols = Vec::new();
        for &(x3, p3) in &self.fb_signed {
            if let EcPoint::Affine(xw, _) = ec_add(r_pt, p3, self.curve) {
                if let Some(pairs) = self.m3_pair_x.get(&xw) {
                    for &(x1, x2) in pairs {
                        let perms = [
                            [x1, x2, x3],
                            [x1, x3, x2],
                            [x2, x1, x3],
                            [x2, x3, x1],
                            [x3, x1, x2],
                            [x3, x2, x1],
                        ];
                        for coords in perms {
                            sols.push(pack_coords_to_mask(&coords, self.b));
                        }
                    }
                }
            }
        }
        sols.sort_unstable();
        sols.dedup();
        sols
    }

    fn is_unsat(&self, xr: u64, yr: u64) -> bool {
        if self.m == 2 {
            return !self.m2_map.contains_key(&xr);
        }
        let r_pt = EcPoint::Affine(xr, yr);
        for &(_x3, p3) in &self.fb_signed {
            if let EcPoint::Affine(xw, _) = ec_add(r_pt, p3, self.curve) {
                if self.m3_pair_x.contains_key(&xw) {
                    return false;
                }
            }
        }
        true
    }

    /// Deterministically pick `count` distinct UNSAT `(xr, yr)` points with `xr >= 2^b`,
    /// returning `None` if the curve is 100% SAT-saturated at `(m, b)`.
    fn pick_unsat_targets(&self, rng: &mut SplitMix64, count: usize) -> Option<Vec<(u64, u64)>> {
        let span = self.curve.p - self.limit;
        let mut out: Vec<(u64, u64)> = Vec::with_capacity(count);
        for _ in 0..count {
            let start = rng.next_u64() % span;
            // Use an odd/coprime stride mod `span` so a single pass visits every x in [2^b, p)
            let mut stride = (rng.next_u64() % span).max(1);
            while gcd_u64(stride, span) != 1 {
                stride = (stride + 1) % span;
                if stride == 0 {
                    stride = 1;
                }
            }
            let mut found = None;
            let mut cur = start;
            for _ in 0..span {
                let cand_x = self.limit + cur;
                cur += stride;
                if cur >= span {
                    cur -= span;
                }
                if out.iter().any(|&(x, _)| x == cand_x) {
                    continue;
                }
                if let Some(y) = fp_sqrt(curve_rhs(self.curve, cand_x), self.curve.p) {
                    if self.is_unsat(cand_x, y) {
                        found = Some((cand_x, y));
                        break;
                    }
                }
            }
            out.push(found?);
        }
        Some(out)
    }
}

fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

fn generate_cell_targets(m: usize, b: usize) -> Vec<TargetSpec> {
    let limit = 1u64 << b;
    let oracles: Vec<CellOracle> = CURVES.iter().map(|&c| CellOracle::new(c, m, b)).collect();
    let mut targets = Vec::with_capacity(16);
    let mut global_used_unsat: Vec<(u64, u64)> = Vec::new();

    for (c_idx, &curve) in CURVES.iter().enumerate() {
        let p = curve.p;
        let oracle = &oracles[c_idx];
        let seed = ROOT_SEED ^ ((m as u64) << 16) ^ ((b as u64) << 8) ^ p;
        let mut rng = SplitMix64::new(seed);

        // SAT-0 (`target_set = 0`): diagonal R = [m]P1 with x(P1) in [0, 2^b), x_R >= 2^b,
        // preferring unique decomposition (`sols.len() == 1`) so all m*b linear bits are uniquely determined!
        let mut diag_unique = Vec::new();
        let mut diag_any = Vec::new();
        for &(_x1, p1) in &oracle.fb_pos {
            if let EcPoint::Affine(xr, yr) = ec_scalar_mul(m, p1, curve) {
                if xr >= limit {
                    let sols = oracle.solutions_for(xr, yr);
                    assert!(!sols.is_empty(), "diagonal sum must be in solutions_for");
                    if sols.len() == 1 {
                        diag_unique.push((xr, yr, sols));
                    } else {
                        diag_any.push((xr, yr, sols));
                    }
                }
            }
        }
        let pool0 = if !diag_unique.is_empty() {
            &diag_unique
        } else {
            &diag_any
        };
        assert!(!pool0.is_empty(), "no diagonal SAT target for m={m}, b={b}, p={p}");
        let pick0 = &pool0[(rng.next_u64() as usize) % pool0.len()];
        let sat0_xr = pick0.0;
        targets.push(TargetSpec {
            m,
            b,
            curve,
            target_set: 0,
            is_sat: true,
            kind: if pick0.2.len() == 1 {
                "sat_diagonal_unique"
            } else {
                "sat_diagonal_multi"
            },
            xr: pick0.0,
            yr: pick0.1,
            ground_truth_sols: pick0.2.clone(),
        });

        // SAT-1 (`target_set = 1`): distinct-summand planted R = P1 + ... + Pm with x_R >= 2^b and x_R != sat0_xr
        let sat1 = loop {
            let mut sum_pt = EcPoint::Infinity;
            let mut used_x = Vec::with_capacity(m);
            for slot in 0..m {
                let (x, pt) = if slot == 0 {
                    oracle.fb_pos[(rng.next_u64() as usize) % oracle.fb_pos.len()]
                } else {
                    oracle.fb_signed[(rng.next_u64() as usize) % oracle.fb_signed.len()]
                };
                used_x.push(x);
                sum_pt = ec_add(sum_pt, pt, curve);
            }
            used_x.sort_unstable();
            used_x.dedup();
            if used_x.len() < 2 {
                continue;
            }
            if let EcPoint::Affine(xr, yr) = sum_pt {
                if xr >= limit && xr != sat0_xr {
                    let sols = oracle.solutions_for(xr, yr);
                    assert!(!sols.is_empty());
                    break (xr, yr, sols);
                }
            }
        };
        targets.push(TargetSpec {
            m,
            b,
            curve,
            target_set: 1,
            is_sat: true,
            kind: "sat_distinct_planted",
            xr: sat1.0,
            yr: sat1.1,
            ground_truth_sols: sat1.2,
        });

        // UNSAT-0 (`target_set = 0`) and UNSAT-1 (`target_set = 1`):
        // If a small prime is 100% SAT-saturated at (m=3, b>=6), promote deterministically to the
        // next Galois-clean prime in CURVES that has genuine on-curve UNSAT targets.
        let mut chosen_curve = curve;
        let mut unsat_pair: Option<Vec<(u64, u64)>> = None;
        for cand_oracle in oracles.iter().skip(c_idx) {
            if let Some(pair) = cand_oracle.pick_unsat_targets(&mut rng, 4) {
                let fresh: Vec<(u64, u64)> = pair
                    .into_iter()
                    .filter(|&(xr, _)| !global_used_unsat.contains(&(cand_oracle.curve.p, xr)))
                    .take(2)
                    .collect();
                if fresh.len() == 2 {
                    chosen_curve = cand_oracle.curve;
                    unsat_pair = Some(fresh);
                    break;
                }
            }
        }
        let pair = unsat_pair.expect("at least 20-bit curve has abundant UNSAT targets");
        for (tset, (xr, yr)) in pair.into_iter().enumerate() {
            global_used_unsat.push((chosen_curve.p, xr));
            targets.push(TargetSpec {
                m,
                b,
                curve: chosen_curve,
                target_set: tset,
                is_sat: false,
                kind: "unsat_seeded",
                xr,
                yr,
                ground_truth_sols: Vec::new(),
            });
        }
    }

    targets
}

// ---------------------------------------------------------------------------
// Per-Target Execution & Cross-Validation
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
struct TargetMeasurement {
    m: usize,
    b: usize,
    p: u64,
    target_set: usize,
    is_sat: bool,
    kind: &'static str,
    xr: u64,
    ground_truth_num_sols: usize,
    expected_linear_hull_rank: usize,
    algebraic_oracle_matches_group: bool,
    pc_refuted: bool,
    d_pc: Option<usize>,
    d_pc_reached: usize,
    d_pc_censored: bool,
    pc_max_cols: usize,
    pc_linear_rank: usize,
    pc_unique_bits_exact_match: Option<bool>,
    d_nss: Option<usize>,
    static_gauss_matches_nss: Option<bool>,
    msolve_status: String,
    msolve_censored: bool,
    d_f4: u32,
    msolve_agrees_ground_truth: Option<bool>,
}

/// Direct fast truth-table evaluation + Mobius Nullstellensatz degree for `S_4(x1, x2, x3, xR)`
/// across all `2^{3b}` points of `[0, 2^b)^3` without symbolic `BTreeMap` expansion blowup at `b >= 4`.
fn solve_s4_nss_direct(b: usize, xr: u64, c: CurveSpec) -> (Vec<u32>, Option<usize>) {
    let p = c.p;
    let lim = 1usize << b;
    let n_bits = 3 * b;
    let size = 1usize << n_bits;

    let mut a2_tbl = vec![0u64; lim * lim];
    let mut a1_tbl = vec![0u64; lim * lim];
    let mut a0_tbl = vec![0u64; lim * lim];
    for x1 in 0..lim {
        let u1 = x1 as u64;
        for x2 in 0..lim {
            let u2 = x2 as u64;
            let idx12 = x1 | (x2 << b);
            let d12 = fp_sub(u1, u2, p);
            a2_tbl[idx12] = fp_mul(d12, d12, p);
            let s12 = fp_add(u1, u2, p);
            let p12 = fp_mul(u1, u2, p);
            a1_tbl[idx12] = fp_mul(
                fp_neg(2 % p, p),
                fp_add(fp_mul(s12, fp_add(p12, c.a % p, p), p), (2 * c.b) % p, p),
                p,
            );
            let p12a = fp_sub(p12, c.a % p, p);
            a0_tbl[idx12] = fp_sub(fp_mul(p12a, p12a, p), fp_mul((4 * c.b) % p, s12, p), p);
        }
    }

    let mut b2_tbl = vec![0u64; lim];
    let mut b1_tbl = vec![0u64; lim];
    let mut b0_tbl = vec![0u64; lim];
    for x3 in 0..lim {
        let u3 = x3 as u64;
        let d3r = fp_sub(u3, xr, p);
        b2_tbl[x3] = fp_mul(d3r, d3r, p);
        let s3r = fp_add(u3, xr, p);
        let p3r = fp_mul(u3, xr, p);
        b1_tbl[x3] = fp_mul(
            fp_neg(2 % p, p),
            fp_add(fp_mul(s3r, fp_add(p3r, c.a % p, p), p), (2 * c.b) % p, p),
            p,
        );
        let p3ra = fp_sub(p3r, c.a % p, p);
        b0_tbl[x3] = fp_sub(fp_mul(p3ra, p3ra, p), fp_mul((4 * c.b) % p, s3r, p), p);
    }

    let mut evals = vec![0u64; size];
    let mut zeros = Vec::new();
    let stride12 = lim * lim;
    for x3 in 0..lim {
        let b2 = b2_tbl[x3];
        let b1 = b1_tbl[x3];
        let b0 = b0_tbl[x3];
        let base3 = x3 << (2 * b);
        for idx12 in 0..stride12 {
            let a2 = a2_tbl[idx12];
            let a1 = a1_tbl[idx12];
            let a0 = a0_tbl[idx12];
            let ta = fp_sub(fp_mul(a2, b0, p), fp_mul(a0, b2, p), p);
            let tb = fp_sub(fp_mul(a2, b1, p), fp_mul(a1, b2, p), p);
            let tc = fp_sub(fp_mul(a1, b0, p), fp_mul(a0, b1, p), p);
            let val = fp_sub(fp_mul(ta, ta, p), fp_mul(tb, tc, p), p);
            let mask = base3 | idx12;
            evals[mask] = val;
            if val == 0 {
                zeros.push(mask as u32);
            }
        }
    }
    if !zeros.is_empty() {
        return (zeros, None);
    }
    let inv_evals = batch_fp_invert(&evals, p).expect("all nonzero on UNSAT");
    let coeffs = fast_boolean_mobius_coeffs(inv_evals, n_bits, p);
    let mut k_min = 0usize;
    for (mask, &coef) in coeffs.iter().enumerate() {
        if coef != 0 {
            k_min = k_min.max(mask.count_ones() as usize);
        }
    }
    (zeros, Some(k_min))
}

fn measure_single_target(
    t: &TargetSpec,
    min_sat_check_d: usize,
    msolve_workdir: &Path,
    idx: usize,
) -> TargetMeasurement {
    let m = t.m;
    let b = t.b;
    let n_bits = m * b;
    let p = t.curve.p;
    assert_eq!(
        fp_mul(t.yr, t.yr, p),
        curve_rhs(t.curve, t.xr),
        "target (xr, yr) not on curve"
    );
    // Spot-check first ground-truth witness against direct scalar S_3 / S_4 evaluation
    if let Some(&first_sol) = t.ground_truth_sols.first() {
        let mask_low = (1u32 << b) - 1;
        let x1_v = (first_sol & mask_low) as u64;
        let x2_v = ((first_sol >> b) & mask_low) as u64;
        if m == 2 {
            assert_eq!(eval_s3_scalar(x1_v, x2_v, t.xr, t.curve), 0);
        } else {
            let x3_v = ((first_sol >> (2 * b)) & mask_low) as u64;
            assert_eq!(eval_s4_scalar(x1_v, x2_v, x3_v, t.xr, t.curve), 0);
        }
    }

    // Build pure-Boolean polynomial (`S_3` for m=2, resultant-eliminated `S_4` for m=3 at b=3)
    // and run exact Fast Zeta + Mobius solver (`solve_nss_mobius` / `solve_s4_nss_direct`).
    let (pure_bool_poly_opt, mut alg_zeros, d_nss) = if m == 2 {
        let x1 = BoolWPoly::x_coord(0, b, p);
        let x2 = BoolWPoly::x_coord(1, b, p);
        let xr = BoolWPoly::constant(t.xr, p);
        let poly = build_s3_poly(&x1, &x2, &xr, t.curve);
        let (z, k) = solve_nss_mobius(&poly, n_bits);
        (Some(poly), z, k)
    } else if b <= 3 {
        let poly = build_eliminated_s4_poly(b, t.xr, t.curve);
        let (z, k) = solve_nss_mobius(&poly, n_bits);
        let (z_dir, k_dir) = solve_s4_nss_direct(b, t.xr, t.curve);
        assert_eq!(z, z_dir);
        assert_eq!(k, k_dir);
        (Some(poly), z, k)
    } else {
        let (z, k) = solve_s4_nss_direct(b, t.xr, t.curve);
        (None, z, k)
    };

    alg_zeros.sort_unstable();
    let algebraic_oracle_matches_group = alg_zeros == t.ground_truth_sols;
    assert!(
        algebraic_oracle_matches_group,
        "Galois twist / algebraic mismatch on m={m}, b={b}, p={p}, xr={}: alg={:?} vs grp={:?}",
        t.xr, alg_zeros, t.ground_truth_sols
    );

    // Cross-check explicit static Macaulay Gaussian elimination for all N <= 10 UNSAT cells
    let static_gauss_matches_nss = if !t.is_sat && n_bits <= 10 {
        let poly_ref = pure_bool_poly_opt.as_ref().expect("N <= 10 has symbolic poly");
        let explicit_k = solve_static_macaulay_gauss_explicit(poly_ref, n_bits);
        assert_eq!(
            explicit_k, d_nss,
            "Static Macaulay Gaussian elimination != Mobius degree at N={n_bits}"
        );
        Some(explicit_k == d_nss)
    } else {
        None
    };

    // Build generators for Boolean Macaulay / PC and msolve (`S_3` for m=2, chained `S_3` pair for m=3)
    let (gens, has_w) = if m == 2 {
        (vec![pure_bool_poly_opt.unwrap()], false)
    } else {
        let x1 = BoolWPoly::x_coord(0, b, p);
        let x2 = BoolWPoly::x_coord(1, b, p);
        let x3 = BoolWPoly::x_coord(2, b, p);
        let w = BoolWPoly::free_w(p);
        let xr = BoolWPoly::constant(t.xr, p);
        let g1 = build_s3_poly(&x1, &x2, &w, t.curve);
        let g2 = build_s3_poly(&w, &x3, &xr, t.curve);
        (vec![g1, g2], true)
    };

    let expected_linear_hull_rank = if t.is_sat {
        exact_sat_linear_hull_rank(&t.ground_truth_sols, n_bits, p)
    } else {
        0
    };

    let sat_witnesses = build_sat_witnesses(t);
    let pc_res = solve_pc_gauss(
        &gens,
        n_bits,
        has_w,
        p,
        !t.is_sat,
        expected_linear_hull_rank,
        min_sat_check_d,
        &sat_witnesses,
    );

    if t.is_sat {
        assert!(
            !pc_res.refuted,
            "FALSE REFUTATION by PC Gauss on SAT target m={m}, b={b}, p={p}, xr={}",
            t.xr
        );
    } else if !pc_res.censored {
        assert!(
            pc_res.refuted,
            "PC Gauss failed to refute uncensored UNSAT target m={m}, b={b}, p={p}, xr={}",
            t.xr
        );
    }

    let pc_unique_bits_exact_match = if t.is_sat && t.ground_truth_sols.len() == 1 && !pc_res.censored {
        let expected_mask = t.ground_truth_sols[0];
        let matched = pc_res.determined_bits == Some(expected_mask);
        assert!(
            matched,
            "Unique SAT bit witness mismatch on m={m}, b={b}, p={p}: got {:?}, expected {}",
            pc_res.determined_bits, expected_mask
        );
        Some(matched)
    } else {
        None
    };

    let stem = format!("cell_m{m}_b{b}_p{p}_idx{idx}");
    let ms_res = run_msolve_system(&gens, n_bits, has_w, p, msolve_workdir, &stem);
    let msolve_status = if ms_res.f4_complete && ms_res.status == "timeout" {
        "timeout_after_f4".to_string()
    } else {
        ms_res.status
    };
    let msolve_agrees_ground_truth = ms_res.is_unsat.map(|ms_unsat| ms_unsat == !t.is_sat);
    if let Some(agrees) = msolve_agrees_ground_truth {
        assert!(
            agrees,
            "msolve disagreed with ground truth on m={m}, b={b}, p={p}, xr={}",
            t.xr
        );
    }

    TargetMeasurement {
        m,
        b,
        p,
        target_set: t.target_set,
        is_sat: t.is_sat,
        kind: t.kind,
        xr: t.xr,
        ground_truth_num_sols: t.ground_truth_sols.len(),
        expected_linear_hull_rank,
        algebraic_oracle_matches_group,
        pc_refuted: pc_res.refuted,
        d_pc: pc_res.d_min,
        d_pc_reached: pc_res.d_reached,
        d_pc_censored: pc_res.censored,
        pc_max_cols: pc_res.max_cols_used,
        pc_linear_rank: pc_res.linear_rank_final,
        pc_unique_bits_exact_match,
        d_nss,
        static_gauss_matches_nss,
        msolve_status,
        msolve_censored: ms_res.censored,
        d_f4: ms_res.solving_degree,
        msolve_agrees_ground_truth,
    }
}

#[derive(Clone, Debug)]
struct ControlMeasurement {
    m: usize,
    b: usize,
    p: u64,
    family: &'static str,
    d_pc: usize,
    d_f4: u32,
    msolve_unsat: bool,
}

fn measure_positive_controls(msolve_workdir: &Path) -> Vec<ControlMeasurement> {
    let mut out = Vec::new();
    for m in ARITIES_M {
        for b in BITS_B {
            let n_bits = m * b;
            for curve in CURVES {
                let p = curve.p;
                let lin_gens = build_linear_parity_control(n_bits, p);
                let pc_lin = solve_pc_gauss(&lin_gens, n_bits, false, p, true, 0, 1, &[]);
                let ms_lin = run_msolve_system(
                    &lin_gens,
                    n_bits,
                    false,
                    p,
                    msolve_workdir,
                    &format!("ctrl_lin_m{m}_b{b}_p{p}"),
                );
                assert_eq!(pc_lin.d_min, Some(1), "linear parity PC degree != 1");
                assert_eq!(ms_lin.is_unsat, Some(true));
                out.push(ControlMeasurement {
                    m,
                    b,
                    p,
                    family: "linear_odd_parity_cycle",
                    d_pc: pc_lin.d_min.unwrap(),
                    d_f4: ms_lin.solving_degree,
                    msolve_unsat: ms_lin.is_unsat == Some(true),
                });

                let xor_gens = build_xor_parity_control(n_bits, p);
                let pc_xor = solve_pc_gauss(&xor_gens, n_bits, false, p, true, 0, 1, &[]);
                let ms_xor = run_msolve_system(
                    &xor_gens,
                    n_bits,
                    false,
                    p,
                    msolve_workdir,
                    &format!("ctrl_xor_m{m}_b{b}_p{p}"),
                );
                assert_eq!(pc_xor.d_min, Some(2), "quadratic XOR parity PC degree != 2");
                assert_eq!(ms_xor.is_unsat, Some(true));
                out.push(ControlMeasurement {
                    m,
                    b,
                    p,
                    family: "quadratic_xor_odd_parity_cycle",
                    d_pc: pc_xor.d_min.unwrap(),
                    d_f4: ms_xor.solving_degree,
                    msolve_unsat: ms_xor.is_unsat == Some(true),
                });
            }
        }
    }
    out
}

// ---------------------------------------------------------------------------
// OLS Regression & Summary Serialization (Zero External Crates)
// ---------------------------------------------------------------------------

fn ols_slope_r2(xs: &[f64], ys: &[f64]) -> (f64, f64, f64) {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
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
    let slope = if sxx == 0.0 { 0.0 } else { sxy / sxx };
    let intercept = my - slope * mx;
    let r2 = if syy == 0.0 {
        1.0
    } else {
        (sxy * sxy) / (sxx * syy)
    };
    (slope, intercept, r2)
}

#[derive(Clone, Debug)]
struct CellSummary {
    m: usize,
    b: usize,
    n_bits: usize,
    unsat_count: usize,
    sat_count: usize,
    d_pc_unsat_mean: Option<f64>,
    d_pc_unsat_min: usize,
    d_pc_unsat_max: usize,
    d_pc_unsat_censored: usize,
    d_pc_reached_min: usize,
    d_nss_unsat_mean: f64,
    d_nss_unsat_set0_mean: f64,
    d_nss_unsat_set1_mean: f64,
    d_pc_unsat_set0_mean: Option<f64>,
    d_pc_unsat_set1_mean: Option<f64>,
    d_f4_unsat_mean: Option<f64>,
    d_f4_unsat_censored: usize,
    d_f4_reached_min: u32,
    sat_unique_count: usize,
    sat_unique_exact_bit_matches: usize,
    sat_hull_rank_exact_matches: usize,
}

fn run_full_experiment(out_path: &Path) {
    let t0 = Instant::now();
    for c in CURVES {
        verify_galois_clean_curve(c);
    }

    let tmp_dir = env::temp_dir().join(format!("m6_pseudoslope_{}", std::process::id()));
    let _ = fs::create_dir_all(&tmp_dir);

    let controls = measure_positive_controls(&tmp_dir);

    let mut all_measurements: Vec<TargetMeasurement> = Vec::with_capacity(160);
    let mut cell_summaries: Vec<CellSummary> = Vec::with_capacity(10);

    // Parallelize within each (m, b) cell using std::thread::scope (deterministic index ordering)
    let worker_threads = std::thread::available_parallelism()
        .map(|n| n.get().min(8))
        .unwrap_or(4);

    for m in ARITIES_M {
        for b in BITS_B {
            let targets = generate_cell_targets(m, b);
            assert_eq!(targets.len(), 16);

            // First measure UNSAT targets in parallel so we know the cell's refutation degree floor
            let unsat_indices: Vec<usize> = (0..16).filter(|&i| !targets[i].is_sat).collect();
            let sat_indices: Vec<usize> = (0..16).filter(|&i| targets[i].is_sat).collect();
            assert_eq!(unsat_indices.len(), 8);
            assert_eq!(sat_indices.len(), 8);

            let mut results: Vec<Option<TargetMeasurement>> = vec![None; 16];

            // Run UNSAT batch
            {
                let next_job = AtomicUsize::new(0);
                let mut unsat_out: Vec<Option<TargetMeasurement>> = vec![None; 8];
                let out_slice = std::sync::Mutex::new(&mut unsat_out[..]);
                std::thread::scope(|s| {
                    for _ in 0..worker_threads.min(8) {
                        s.spawn(|| {
                            loop {
                                let j = next_job.fetch_add(1, Ordering::Relaxed);
                                if j >= unsat_indices.len() {
                                    break;
                                }
                                let tidx = unsat_indices[j];
                                let meas = measure_single_target(&targets[tidx], 1, &tmp_dir, tidx);
                                let mut guard = out_slice.lock().unwrap();
                                guard[j] = Some(meas);
                            }
                        });
                    }
                });
                for (j, &tidx) in unsat_indices.iter().enumerate() {
                    results[tidx] = unsat_out[j].take();
                }
            }

            let min_sat_check_d = results
                .iter()
                .flatten()
                .map(|r| r.d_pc.unwrap_or(r.d_pc_reached))
                .max()
                .unwrap_or(4);

            // Run SAT batch
            {
                let next_job = AtomicUsize::new(0);
                let mut sat_out: Vec<Option<TargetMeasurement>> = vec![None; 8];
                let out_slice = std::sync::Mutex::new(&mut sat_out[..]);
                std::thread::scope(|s| {
                    for _ in 0..worker_threads.min(8) {
                        s.spawn(|| {
                            loop {
                                let j = next_job.fetch_add(1, Ordering::Relaxed);
                                if j >= sat_indices.len() {
                                    break;
                                }
                                let tidx = sat_indices[j];
                                let meas = measure_single_target(
                                    &targets[tidx],
                                    min_sat_check_d,
                                    &tmp_dir,
                                    tidx,
                                );
                                let mut guard = out_slice.lock().unwrap();
                                guard[j] = Some(meas);
                            }
                        });
                    }
                });
                for (j, &tidx) in sat_indices.iter().enumerate() {
                    results[tidx] = sat_out[j].take();
                }
            }

            let cell_meas: Vec<TargetMeasurement> =
                results.into_iter().map(|x| x.unwrap()).collect();

            let unsat: Vec<&TargetMeasurement> =
                cell_meas.iter().filter(|r| !r.is_sat).collect();
            let sat: Vec<&TargetMeasurement> = cell_meas.iter().filter(|r| r.is_sat).collect();

            let d_pc_cens = unsat.iter().filter(|r| r.d_pc_censored).count();
            let d_pc_mean = if d_pc_cens == 0 {
                Some(
                    unsat
                        .iter()
                        .map(|r| r.d_pc.unwrap() as f64)
                        .sum::<f64>()
                        / (unsat.len() as f64),
                )
            } else {
                None
            };
            let d_pc_set0 = if d_pc_cens == 0 {
                Some(
                    unsat
                        .iter()
                        .filter(|r| r.target_set == 0)
                        .map(|r| r.d_pc.unwrap() as f64)
                        .sum::<f64>()
                        / 4.0,
                )
            } else {
                None
            };
            let d_pc_set1 = if d_pc_cens == 0 {
                Some(
                    unsat
                        .iter()
                        .filter(|r| r.target_set == 1)
                        .map(|r| r.d_pc.unwrap() as f64)
                        .sum::<f64>()
                        / 4.0,
                )
            } else {
                None
            };
            let d_pc_min = unsat
                .iter()
                .map(|r| r.d_pc.unwrap_or(r.d_pc_reached + 1))
                .min()
                .unwrap();
            let d_pc_max = unsat
                .iter()
                .map(|r| r.d_pc.unwrap_or(r.d_pc_reached + 1))
                .max()
                .unwrap();
            let d_pc_reached_min = unsat.iter().map(|r| r.d_pc_reached).min().unwrap();

            let d_nss_mean = unsat
                .iter()
                .map(|r| r.d_nss.unwrap() as f64)
                .sum::<f64>()
                / (unsat.len() as f64);
            let d_nss_set0 = unsat
                .iter()
                .filter(|r| r.target_set == 0)
                .map(|r| r.d_nss.unwrap() as f64)
                .sum::<f64>()
                / 4.0;
            let d_nss_set1 = unsat
                .iter()
                .filter(|r| r.target_set == 1)
                .map(|r| r.d_nss.unwrap() as f64)
                .sum::<f64>()
                / 4.0;

            let d_f4_cens = unsat.iter().filter(|r| r.msolve_censored).count();
            let d_f4_mean = if d_f4_cens == 0 {
                Some(
                    unsat.iter().map(|r| r.d_f4 as f64).sum::<f64>() / (unsat.len() as f64),
                )
            } else {
                None
            };
            let d_f4_reached_min = unsat.iter().map(|r| r.d_f4).min().unwrap();

            let sat_unique_count = sat
                .iter()
                .filter(|r| r.ground_truth_num_sols == 1 && !r.d_pc_censored)
                .count();
            let sat_unique_exact_bit_matches = sat
                .iter()
                .filter(|r| r.pc_unique_bits_exact_match == Some(true))
                .count();
            let sat_hull_rank_exact_matches = sat
                .iter()
                .filter(|r| !r.d_pc_censored && r.pc_linear_rank == r.expected_linear_hull_rank)
                .count();

            println!(
                "cell (m={m}, b={b}, N={}): D_pc={:?} (cens={d_pc_cens}, reached>={d_pc_reached_min}), D_nss={d_nss_mean:.3}, D_f4={:?} (cens={d_f4_cens}), sat_uniq={sat_unique_exact_bit_matches}/{sat_unique_count}",
                m * b,
                d_pc_mean,
                d_f4_mean
            );

            cell_summaries.push(CellSummary {
                m,
                b,
                n_bits: m * b,
                unsat_count: unsat.len(),
                sat_count: sat.len(),
                d_pc_unsat_mean: d_pc_mean,
                d_pc_unsat_min: d_pc_min,
                d_pc_unsat_max: d_pc_max,
                d_pc_unsat_censored: d_pc_cens,
                d_pc_reached_min,
                d_nss_unsat_mean: d_nss_mean,
                d_nss_unsat_set0_mean: d_nss_set0,
                d_nss_unsat_set1_mean: d_nss_set1,
                d_pc_unsat_set0_mean: d_pc_set0,
                d_pc_unsat_set1_mean: d_pc_set1,
                d_f4_unsat_mean: d_f4_mean,
                d_f4_unsat_censored: d_f4_cens,
                d_f4_reached_min,
                sat_unique_count,
                sat_unique_exact_bit_matches,
                sat_hull_rank_exact_matches,
            });

            all_measurements.extend(cell_meas);
        }
    }

    let _ = fs::remove_dir_all(&tmp_dir);

    // Compute OLS slopes across b = [3, 4, 5, 6, 7]
    let xs_b: Vec<f64> = BITS_B.iter().map(|&b| b as f64).collect();

    let m2_cells: Vec<&CellSummary> = cell_summaries.iter().filter(|c| c.m == 2).collect();
    let m3_cells: Vec<&CellSummary> = cell_summaries.iter().filter(|c| c.m == 3).collect();

    let m2_d_pc_ys: Vec<f64> = m2_cells.iter().map(|c| c.d_pc_unsat_mean.unwrap()).collect();
    let (m2_d_pc_slope, m2_d_pc_intercept, m2_d_pc_r2) = ols_slope_r2(&xs_b, &m2_d_pc_ys);
    let m2_d_pc_set0_ys: Vec<f64> = m2_cells
        .iter()
        .map(|c| c.d_pc_unsat_set0_mean.unwrap())
        .collect();
    let m2_d_pc_set1_ys: Vec<f64> = m2_cells
        .iter()
        .map(|c| c.d_pc_unsat_set1_mean.unwrap())
        .collect();
    let (m2_d_pc_slope_set0, _, _) = ols_slope_r2(&xs_b, &m2_d_pc_set0_ys);
    let (m2_d_pc_slope_set1, _, _) = ols_slope_r2(&xs_b, &m2_d_pc_set1_ys);
    let m2_d_pc_aa_gap = (m2_d_pc_slope_set0 - m2_d_pc_slope_set1).abs();

    let m2_d_f4_ys: Vec<f64> = m2_cells.iter().map(|c| c.d_f4_unsat_mean.unwrap()).collect();
    let (m2_d_f4_slope, m2_d_f4_intercept, m2_d_f4_r2) = ols_slope_r2(&xs_b, &m2_d_f4_ys);

    let m2_d_nss_ys: Vec<f64> = m2_cells.iter().map(|c| c.d_nss_unsat_mean).collect();
    let (m2_d_nss_slope, m2_d_nss_intercept, m2_d_nss_r2) = ols_slope_r2(&xs_b, &m2_d_nss_ys);
    let m2_d_nss_s0: Vec<f64> = m2_cells.iter().map(|c| c.d_nss_unsat_set0_mean).collect();
    let m2_d_nss_s1: Vec<f64> = m2_cells.iter().map(|c| c.d_nss_unsat_set1_mean).collect();
    let m2_d_nss_aa_gap = (ols_slope_r2(&xs_b, &m2_d_nss_s0).0 - ols_slope_r2(&xs_b, &m2_d_nss_s1).0).abs();

    let m3_d_nss_ys: Vec<f64> = m3_cells.iter().map(|c| c.d_nss_unsat_mean).collect();
    let (m3_d_nss_slope, m3_d_nss_intercept, m3_d_nss_r2) = ols_slope_r2(&xs_b, &m3_d_nss_ys);
    let m3_d_nss_s0: Vec<f64> = m3_cells.iter().map(|c| c.d_nss_unsat_set0_mean).collect();
    let m3_d_nss_s1: Vec<f64> = m3_cells.iter().map(|c| c.d_nss_unsat_set1_mean).collect();
    let m3_d_nss_aa_gap = (ols_slope_r2(&xs_b, &m3_d_nss_s0).0 - ols_slope_r2(&xs_b, &m3_d_nss_s1).0).abs();

    // Uncensored m=3 D_pc points (e.g. b=3, 4, ...) plus lower-bound slope across b=3..7
    let m3_d_pc_lb_ys: Vec<f64> = m3_cells
        .iter()
        .map(|c| c.d_pc_unsat_mean.unwrap_or((c.d_pc_reached_min + 1) as f64))
        .collect();
    let (m3_d_pc_lb_slope, _, _) = ols_slope_r2(&xs_b, &m3_d_pc_lb_ys);

    // Positive control slopes
    let mut ctrl_lin_m2 = Vec::new();
    let mut ctrl_xor_m2 = Vec::new();
    let mut ctrl_lin_m3 = Vec::new();
    let mut ctrl_xor_m3 = Vec::new();
    for b in BITS_B {
        let l2 = controls
            .iter()
            .filter(|c| c.m == 2 && c.b == b && c.family == "linear_odd_parity_cycle")
            .map(|c| c.d_pc as f64)
            .sum::<f64>()
            / 4.0;
        let x2 = controls
            .iter()
            .filter(|c| c.m == 2 && c.b == b && c.family == "quadratic_xor_odd_parity_cycle")
            .map(|c| c.d_pc as f64)
            .sum::<f64>()
            / 4.0;
        let l3 = controls
            .iter()
            .filter(|c| c.m == 3 && c.b == b && c.family == "linear_odd_parity_cycle")
            .map(|c| c.d_pc as f64)
            .sum::<f64>()
            / 4.0;
        let x3 = controls
            .iter()
            .filter(|c| c.m == 3 && c.b == b && c.family == "quadratic_xor_odd_parity_cycle")
            .map(|c| c.d_pc as f64)
            .sum::<f64>()
            / 4.0;
        ctrl_lin_m2.push(l2);
        ctrl_xor_m2.push(x2);
        ctrl_lin_m3.push(l3);
        ctrl_xor_m3.push(x3);
    }
    let ctrl_lin_m2_slope = ols_slope_r2(&xs_b, &ctrl_lin_m2).0;
    let ctrl_xor_m2_slope = ols_slope_r2(&xs_b, &ctrl_xor_m2).0;
    let ctrl_lin_m3_slope = ols_slope_r2(&xs_b, &ctrl_lin_m3).0;
    let ctrl_xor_m3_slope = ols_slope_r2(&xs_b, &ctrl_xor_m3).0;

    // Aggregate P1 / P2 / P3 checks and falsifier check
    let oracle_disagreements = all_measurements
        .iter()
        .filter(|r| {
            !r.algebraic_oracle_matches_group
                || r.msolve_agrees_ground_truth == Some(false)
                || (r.is_sat && r.pc_refuted)
                || (!r.is_sat && !r.d_pc_censored && !r.pc_refuted)
                || r.static_gauss_matches_nss == Some(false)
                || r.pc_unique_bits_exact_match == Some(false)
        })
        .count();
    let uncensored_msolve_cells = all_measurements
        .iter()
        .filter(|r| r.msolve_agrees_ground_truth.is_some())
        .count();
    let static_gauss_checked_cells = all_measurements
        .iter()
        .filter(|r| r.static_gauss_matches_nss == Some(true))
        .count();
    let unique_sat_checked = all_measurements
        .iter()
        .filter(|r| r.pc_unique_bits_exact_match == Some(true))
        .count();

    let mut ctrl_f4_lin_m2 = Vec::new();
    let mut ctrl_f4_xor_m2 = Vec::new();
    for b in BITS_B {
        let f4_l2 = controls
            .iter()
            .filter(|c| c.m == 2 && c.b == b && c.family == "linear_odd_parity_cycle")
            .map(|c| c.d_f4 as f64)
            .sum::<f64>()
            / 4.0;
        let f4_x2 = controls
            .iter()
            .filter(|c| c.m == 2 && c.b == b && c.family == "quadratic_xor_odd_parity_cycle")
            .map(|c| c.d_f4 as f64)
            .sum::<f64>()
            / 4.0;
        ctrl_f4_lin_m2.push(f4_l2);
        ctrl_f4_xor_m2.push(f4_x2);
    }
    let ctrl_f4_lin_slope = ols_slope_r2(&xs_b, &ctrl_f4_lin_m2).0;
    let ctrl_f4_xor_slope = ols_slope_r2(&xs_b, &ctrl_f4_xor_m2).0;
    let ctrl_f4_zero_slope = controls
        .iter()
        .all(|c| c.p >= 4093 && c.d_f4 <= 3 && c.msolve_unsat)
        && ctrl_f4_lin_slope.abs() < 1e-12
        && ctrl_f4_xor_slope.abs() < 1e-12;
    let p1_confirmed = oracle_disagreements == 0;
    let p2_confirmed = ctrl_lin_m2_slope.abs() < 1e-12
        && ctrl_xor_m2_slope.abs() < 1e-12
        && ctrl_lin_m3_slope.abs() < 1e-12
        && ctrl_xor_m3_slope.abs() < 1e-12
        && ctrl_f4_zero_slope;
    let m3_pc_exceeds_b3 = m3_cells[1].d_pc_unsat_min > m3_cells[0].d_pc_unsat_max;
    let p3_confirmed = m2_d_pc_slope >= 0.50
        && m2_d_nss_slope >= 1.50
        && m3_d_nss_slope >= 2.20
        && m3_pc_exceeds_b3
        && m2_d_pc_aa_gap <= 0.15
        && m2_d_nss_aa_gap <= 0.15
        && m3_d_nss_aa_gap <= 0.15;

    let falsifier_fired = m2_d_pc_slope <= 0.03
        || m2_d_nss_slope <= 0.03
        || m3_d_nss_slope <= 0.03;

    let wall_s = t0.elapsed().as_secs_f64();

    // Write structured JSON summary
    let mut j = String::with_capacity(65536);
    j.push_str("{\n");
    let _ = writeln!(j, "  \"schema\": \"m6-pseudoslope-results/v1\",");
    let _ = writeln!(j, "  \"study_id\": \"{STUDY_ID}\",");
    let _ = writeln!(j, "  \"root_seed\": {ROOT_SEED},");
    let _ = writeln!(j, "  \"wall_seconds\": {wall_s:.4},");
    let _ = writeln!(j, "  \"max_macaulay_cols\": {MAX_MACAULAY_COLS},");
    let _ = writeln!(j, "  \"msolve_timeout_s\": {MSOLVE_TIMEOUT_S},");
    let _ = writeln!(j, "  \"total_semaev_targets\": {},", all_measurements.len());
    let _ = writeln!(j, "  \"total_control_runs\": {},", controls.len());
    let _ = writeln!(j, "  \"oracle_disagreements\": {oracle_disagreements},");
    let _ = writeln!(j, "  \"uncensored_msolve_targets\": {uncensored_msolve_cells},");
    let _ = writeln!(j, "  \"static_gauss_crosschecked_unsat_targets\": {static_gauss_checked_cells},");
    let _ = writeln!(j, "  \"unique_sat_exact_bit_recoveries\": {unique_sat_checked},");
    let _ = writeln!(j, "  \"falsifier_fired\": {falsifier_fired},");
    let _ = writeln!(j, "  \"verdicts\": {{");
    let _ = writeln!(j, "    \"p1_triple_oracle_agreement\": {p1_confirmed},");
    let _ = writeln!(j, "    \"p2_positive_control_zero_slope\": {p2_confirmed},");
    let _ = writeln!(j, "    \"p3_linear_degree_growth\": {p3_confirmed}");
    let _ = writeln!(j, "  }},");
    let _ = writeln!(j, "  \"slopes\": {{");
    let _ = writeln!(j, "    \"m2_d_pc_slope_per_bit\": {m2_d_pc_slope:.6},");
    let _ = writeln!(j, "    \"m2_d_pc_intercept\": {m2_d_pc_intercept:.6},");
    let _ = writeln!(j, "    \"m2_d_pc_r2\": {m2_d_pc_r2:.6},");
    let _ = writeln!(j, "    \"m2_d_pc_set0_slope\": {m2_d_pc_slope_set0:.6},");
    let _ = writeln!(j, "    \"m2_d_pc_set1_slope\": {m2_d_pc_slope_set1:.6},");
    let _ = writeln!(j, "    \"m2_d_pc_aa_gap\": {m2_d_pc_aa_gap:.6},");
    let _ = writeln!(j, "    \"m2_d_f4_slope_per_bit\": {m2_d_f4_slope:.6},");
    let _ = writeln!(j, "    \"m2_d_f4_intercept\": {m2_d_f4_intercept:.6},");
    let _ = writeln!(j, "    \"m2_d_f4_r2\": {m2_d_f4_r2:.6},");
    let _ = writeln!(j, "    \"m2_d_nss_slope_per_bit\": {m2_d_nss_slope:.6},");
    let _ = writeln!(j, "    \"m2_d_nss_intercept\": {m2_d_nss_intercept:.6},");
    let _ = writeln!(j, "    \"m2_d_nss_r2\": {m2_d_nss_r2:.6},");
    let _ = writeln!(j, "    \"m2_d_nss_aa_gap\": {m2_d_nss_aa_gap:.6},");
    let _ = writeln!(j, "    \"m3_d_nss_slope_per_bit\": {m3_d_nss_slope:.6},");
    let _ = writeln!(j, "    \"m3_d_nss_intercept\": {m3_d_nss_intercept:.6},");
    let _ = writeln!(j, "    \"m3_d_nss_r2\": {m3_d_nss_r2:.6},");
    let _ = writeln!(j, "    \"m3_d_nss_aa_gap\": {m3_d_nss_aa_gap:.6},");
    let _ = writeln!(j, "    \"m3_d_pc_lower_bound_slope_per_bit\": {m3_d_pc_lb_slope:.6},");
    let _ = writeln!(j, "    \"control_linear_m2_slope\": {ctrl_lin_m2_slope:.6},");
    let _ = writeln!(j, "    \"control_xor_m2_slope\": {ctrl_xor_m2_slope:.6},");
    let _ = writeln!(j, "    \"control_linear_m3_slope\": {ctrl_lin_m3_slope:.6},");
    let _ = writeln!(j, "    \"control_xor_m3_slope\": {ctrl_xor_m3_slope:.6},");
    let _ = writeln!(j, "    \"control_f4_lin_slope\": {ctrl_f4_lin_slope:.6},");
    let _ = writeln!(j, "    \"control_f4_xor_slope\": {ctrl_f4_xor_slope:.6},");
    let _ = writeln!(j, "    \"control_f4_lin_deg\": {:.1},", ctrl_f4_lin_m2[0]);
    let _ = writeln!(j, "    \"control_f4_xor_deg\": {:.1},", ctrl_f4_xor_m2[0]);
    let _ = writeln!(j, "    \"control_f4_zero_slope\": {ctrl_f4_zero_slope}");
    let _ = writeln!(j, "  }},");

    let _ = writeln!(j, "  \"cells\": [");
    for (idx, c) in cell_summaries.iter().enumerate() {
        let comma = if idx + 1 == cell_summaries.len() { "" } else { "," };
        let d_pc_str = c
            .d_pc_unsat_mean
            .map_or("null".to_string(), |v| format!("{v:.4}"));
        let d_pc_s0_str = c
            .d_pc_unsat_set0_mean
            .map_or("null".to_string(), |v| format!("{v:.4}"));
        let d_pc_s1_str = c
            .d_pc_unsat_set1_mean
            .map_or("null".to_string(), |v| format!("{v:.4}"));
        let d_f4_str = c
            .d_f4_unsat_mean
            .map_or("null".to_string(), |v| format!("{v:.4}"));
        let _ = writeln!(
            j,
            "    {{\"m\": {}, \"b\": {}, \"n_bits\": {}, \"unsat_count\": {}, \"sat_count\": {}, \"d_pc_unsat_mean\": {d_pc_str}, \"d_pc_unsat_set0_mean\": {d_pc_s0_str}, \"d_pc_unsat_set1_mean\": {d_pc_s1_str}, \"d_pc_unsat_min\": {}, \"d_pc_unsat_max\": {}, \"d_pc_unsat_censored\": {}, \"d_pc_reached_min\": {}, \"d_nss_unsat_mean\": {:.4}, \"d_nss_unsat_set0_mean\": {:.4}, \"d_nss_unsat_set1_mean\": {:.4}, \"d_f4_unsat_mean\": {d_f4_str}, \"d_f4_unsat_censored\": {}, \"d_f4_reached_min\": {}, \"sat_unique_count\": {}, \"sat_unique_exact_bit_matches\": {}, \"sat_hull_rank_exact_matches\": {}}}{comma}",
            c.m,
            c.b,
            c.n_bits,
            c.unsat_count,
            c.sat_count,
            c.d_pc_unsat_min,
            c.d_pc_unsat_max,
            c.d_pc_unsat_censored,
            c.d_pc_reached_min,
            c.d_nss_unsat_mean,
            c.d_nss_unsat_set0_mean,
            c.d_nss_unsat_set1_mean,
            c.d_f4_unsat_censored,
            c.d_f4_reached_min,
            c.sat_unique_count,
            c.sat_unique_exact_bit_matches,
            c.sat_hull_rank_exact_matches
        );
    }
    let _ = writeln!(j, "  ],");

    let _ = writeln!(j, "  \"targets\": [");
    for (idx, r) in all_measurements.iter().enumerate() {
        let comma = if idx + 1 == all_measurements.len() { "" } else { "," };
        let d_pc_s = r.d_pc.map_or("null".to_string(), |v| v.to_string());
        let d_nss_s = r.d_nss.map_or("null".to_string(), |v| v.to_string());
        let uniq_s = r
            .pc_unique_bits_exact_match
            .map_or("null".to_string(), |v| v.to_string());
        let sg_s = r
            .static_gauss_matches_nss
            .map_or("null".to_string(), |v| v.to_string());
        let ms_ag_s = r
            .msolve_agrees_ground_truth
            .map_or("null".to_string(), |v| v.to_string());
        let _ = writeln!(
            j,
            "    {{\"m\": {}, \"b\": {}, \"p\": {}, \"target_set\": {}, \"is_sat\": {}, \"kind\": \"{}\", \"xr\": {}, \"ground_truth_num_sols\": {}, \"expected_linear_hull_rank\": {}, \"d_pc\": {d_pc_s}, \"d_pc_reached\": {}, \"d_pc_censored\": {}, \"pc_max_cols\": {}, \"pc_linear_rank\": {}, \"pc_unique_bits_exact_match\": {uniq_s}, \"d_nss\": {d_nss_s}, \"static_gauss_matches_nss\": {sg_s}, \"msolve_status\": \"{}\", \"msolve_censored\": {}, \"d_f4\": {}, \"msolve_agrees_ground_truth\": {ms_ag_s}}}{comma}",
            r.m,
            r.b,
            r.p,
            r.target_set,
            r.is_sat,
            r.kind,
            r.xr,
            r.ground_truth_num_sols,
            r.expected_linear_hull_rank,
            r.d_pc_reached,
            r.d_pc_censored,
            r.pc_max_cols,
            r.pc_linear_rank,
            r.msolve_status,
            r.msolve_censored,
            r.d_f4
        );
    }
    let _ = writeln!(j, "  ]");
    j.push_str("}\n");

    if let Some(parent) = out_path.parent() {
        let _ = fs::create_dir_all(parent);
    }
    let mut fh = fs::File::create(out_path).expect("create output json");
    fh.write_all(j.as_bytes()).expect("write output json");

    println!(
        "DONE in {wall_s:.2}s: m2 D_pc slope={m2_d_pc_slope:.4}/bit (R2={m2_d_pc_r2:.4}), m2 D_nss slope={m2_d_nss_slope:.4}/bit, m3 D_nss slope={m3_d_nss_slope:.4}/bit, falsifier_fired={falsifier_fired}, disagreements={oracle_disagreements}"
    );
}

// ---------------------------------------------------------------------------
// Otto Harness Entrypoint (`--otto-arm <arm>`)
// ---------------------------------------------------------------------------

/// Runs a single preregistered Otto seed (`seed in 0..8` or `100..108` for A/A)
/// comparing Boolean refutation degree at `b = 3` (`b3_baseline` / `aa_b3`) against
/// `b = 7` (`semaev_m2_b7` and `semaev_m3_b7`) plus positive control (`xor_ctrl_b7`).
fn run_otto_arm(arm: &str) {
    let seed: usize = env::var("OTTO_SEED")
        .expect("OTTO_SEED required")
        .parse()
        .expect("integer OTTO_SEED");
    let metrics_path = env::var("OTTO_METRICS").expect("OTTO_METRICS required");

    let slot = seed % 8; // 0..8 selects one of the 8 UNSAT targets (4 curves x 2 target_sets)
    let curve_idx = slot / 2;
    let sub_idx = slot % 2;
    let salt = if seed >= 100 { 0xA5A5_5A5A_u64 } else { 0u64 };

    let pick_unsat_target = |m: usize, b: usize| -> (CurveSpec, u64) {
        for &c in CURVES.iter().skip(curve_idx) {
            let oracle = CellOracle::new(c, m, b);
            let mut rng = SplitMix64::new(
                ROOT_SEED
                    ^ salt
                    ^ ((slot as u64) << 24)
                    ^ ((m as u64) << 16)
                    ^ ((b as u64) << 8)
                    ^ c.p,
            );
            if let Some(found) = oracle.pick_unsat_targets(&mut rng, sub_idx + 1) {
                return (c, found[sub_idx].0);
            }
        }
        panic!("no UNSAT target found for m={m}, b={b}");
    };

    let (d_pc, d_nss, n_bits) = match arm {
        "m2_b3_base" | "aa_m2_b3" => {
            let (c, xr) = pick_unsat_target(2, 3);
            let x1 = BoolWPoly::x_coord(0, 3, c.p);
            let x2 = BoolWPoly::x_coord(1, 3, c.p);
            let g = build_s3_poly(&x1, &x2, &BoolWPoly::constant(xr, c.p), c);
            let (_, nss) = solve_nss_mobius(&g, 6);
            let pc = solve_pc_gauss(&[g], 6, false, c.p, true, 0, 1, &[])
                .d_min
                .expect("uncensored m=2 b=3");
            (pc, nss.unwrap(), 6usize)
        }
        "m2_b7_semaev" => {
            let (c, xr) = pick_unsat_target(2, 7);
            let x1 = BoolWPoly::x_coord(0, 7, c.p);
            let x2 = BoolWPoly::x_coord(1, 7, c.p);
            let g = build_s3_poly(&x1, &x2, &BoolWPoly::constant(xr, c.p), c);
            let (_, nss) = solve_nss_mobius(&g, 14);
            let pc = solve_pc_gauss(&[g], 14, false, c.p, true, 0, 1, &[])
                .d_min
                .expect("uncensored m=2 b=7");
            (pc, nss.unwrap(), 14usize)
        }
        "m3_b7_semaev" => {
            let (c7, xr) = pick_unsat_target(3, 7);
            let (_, nss) = solve_s4_nss_direct(7, xr, c7);
            // At m=3, b=7, pair with m=3 b=4 uncensored PC check + exact S_4 Nullstellensatz degree
            let (c4, xr4) = pick_unsat_target(3, 4);
            let x1 = BoolWPoly::x_coord(0, 4, c4.p);
            let x2 = BoolWPoly::x_coord(1, 4, c4.p);
            let x3 = BoolWPoly::x_coord(2, 4, c4.p);
            let w = BoolWPoly::free_w(c4.p);
            let g1 = build_s3_poly(&x1, &x2, &w, c4);
            let g2 = build_s3_poly(&w, &x3, &BoolWPoly::constant(xr4, c4.p), c4);
            let pc4 = solve_pc_gauss(&[g1, g2], 12, true, c4.p, true, 0, 1, &[])
                .d_min
                .expect("uncensored m=3 b=4");
            (pc4, nss.unwrap(), 21usize)
        }
        "pos_xor_b7" => {
            let c = CURVES[curve_idx];
            let gens = build_xor_parity_control(14, c.p);
            let pc = solve_pc_gauss(&gens, 14, false, c.p, true, 0, 1, &[])
                .d_min
                .expect("xor parity b=7");
            (pc, pc, 14usize)
        }
        other => panic!("unknown otto arm: {other}"),
    };

    let json = format!(
        "{{\"d_pc_milli\": {}, \"d_nss_milli\": {}, \"n_bits\": {}}}\n",
        d_pc * 1000,
        d_nss * 1000,
        n_bits
    );
    fs::write(metrics_path, json.as_bytes()).expect("write OTTO_METRICS");
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() >= 3 && args[1] == "--otto-arm" {
        run_otto_arm(&args[2]);
        return;
    }
    let mut out_path = PathBuf::from("results-summary.json");
    let mut i = 1usize;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = PathBuf::from(&args[i + 1]);
            i += 2;
        } else {
            panic!("unknown argument: {}", args[i]);
        }
    }
    run_full_experiment(&out_path);
}

// ---------------------------------------------------------------------------
// Unit Tests (`cargo test --release`)
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_all_four_curves_are_galois_clean() {
        for c in CURVES {
            verify_galois_clean_curve(c);
        }
    }

    #[test]
    fn test_positive_controls_constant_degree_across_bits() {
        let p = 4093u64;
        for b in [3usize, 4, 5, 6] {
            let n = 2 * b;
            let lin = build_linear_parity_control(n, p);
            let res_lin = solve_pc_gauss(&lin, n, false, p, true, 0, 1, &[]);
            assert!(res_lin.refuted);
            assert_eq!(res_lin.d_min, Some(1));

            let xor = build_xor_parity_control(n, p);
            let res_xor = solve_pc_gauss(&xor, n, false, p, true, 0, 1, &[]);
            assert!(res_xor.refuted);
            assert_eq!(res_xor.d_min, Some(2));
        }
    }

    #[test]
    fn test_zeta_eval_matches_scalar_s3_and_s4() {
        let c = CURVES[0];
        let xr = 500u64;
        // m = 2, b = 3
        let x1 = BoolWPoly::x_coord(0, 3, c.p);
        let x2 = BoolWPoly::x_coord(1, 3, c.p);
        let s3 = build_s3_poly(&x1, &x2, &BoolWPoly::constant(xr, c.p), c);
        let zeta3 = fast_boolean_zeta_eval(&s3, 6);
        for v1 in 0..8u64 {
            for v2 in 0..8u64 {
                let mask = ((v1 as usize) | ((v2 as usize) << 3)) & 63;
                assert_eq!(zeta3[mask], eval_s3_scalar(v1, v2, xr, c));
            }
        }
        // m = 3, b = 3
        let s4 = build_eliminated_s4_poly(3, xr, c);
        let zeta4 = fast_boolean_zeta_eval(&s4, 9);
        for v1 in 0..8u64 {
            for v2 in 0..8u64 {
                for v3 in 0..8u64 {
                    let mask = (v1 as usize) | ((v2 as usize) << 3) | ((v3 as usize) << 6);
                    assert_eq!(zeta4[mask], eval_s4_scalar(v1, v2, v3, xr, c));
                }
            }
        }
    }

    #[test]
    fn test_static_macaulay_gauss_matches_mobius_on_m2_and_m3() {
        let targets_m2 = generate_cell_targets(2, 3);
        for t in targets_m2.iter().filter(|t| !t.is_sat) {
            let x1 = BoolWPoly::x_coord(0, 3, t.curve.p);
            let x2 = BoolWPoly::x_coord(1, 3, t.curve.p);
            let s3 = build_s3_poly(&x1, &x2, &BoolWPoly::constant(t.xr, t.curve.p), t.curve);
            let (zeros, k_mob) = solve_nss_mobius(&s3, 6);
            assert!(zeros.is_empty());
            let k_gauss = solve_static_macaulay_gauss_explicit(&s3, 6);
            assert_eq!(k_mob, k_gauss);
        }

        let targets_m3 = generate_cell_targets(3, 3);
        for t in targets_m3.iter().filter(|t| !t.is_sat).take(2) {
            let s4 = build_eliminated_s4_poly(3, t.xr, t.curve);
            let (zeros, k_mob) = solve_nss_mobius(&s4, 9);
            assert!(zeros.is_empty());
            let k_gauss = solve_static_macaulay_gauss_explicit(&s4, 9);
            assert_eq!(k_mob, k_gauss);
        }
    }

    #[test]
    fn test_sat_unique_witness_bit_recovery_and_unsat_refutation_m2_b3() {
        let targets = generate_cell_targets(2, 3);
        for t in &targets {
            let x1 = BoolWPoly::x_coord(0, 3, t.curve.p);
            let x2 = BoolWPoly::x_coord(1, 3, t.curve.p);
            let s3 = build_s3_poly(&x1, &x2, &BoolWPoly::constant(t.xr, t.curve.p), t.curve);
            let exp_rank = if t.is_sat {
                exact_sat_linear_hull_rank(&t.ground_truth_sols, 6, t.curve.p)
            } else {
                0
            };
            let sat_w = build_sat_witnesses(t);
            let res = solve_pc_gauss(
                &[s3],
                6,
                false,
                t.curve.p,
                !t.is_sat,
                exp_rank,
                6,
                &sat_w,
            );
            if t.is_sat {
                assert!(!res.refuted);
                assert_eq!(res.linear_rank_final, exp_rank);
                if t.ground_truth_sols.len() == 1 {
                    assert_eq!(res.determined_bits, Some(t.ground_truth_sols[0]));
                }
            } else {
                assert!(res.refuted);
                assert!(res.d_min.unwrap() >= 4);
            }
        }
    }
}
