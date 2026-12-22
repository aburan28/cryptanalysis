//! # Cover search: covers `C → E` of a given elliptic curve, by genus.
//!
//! Given `E: y² = F(x)`, `F` a monic squarefree cubic over `K = F_{p^k}`
//! (`p ≥ 5`, `q = p^k < 2^64`), this module enumerates covers of `E` up to
//! a genus bound in two families and verifies each one it emits. It
//! constructs; it is not a discrete-logarithm solver and makes no speed
//! claim (`[pcc:unverified]`).
//!
//! ## Same-field rational pullback ([`pullback_for_genus`])
//!
//! For coprime `N, D ∈ K[u]` with `d = deg N > e = deg D`, the curve
//!
//! ```text
//!   C: v² = G(u) = D(u)⁴ · F(N(u)/D(u))
//!              = D · (N³ + c₂ N² D + c₁ N D² + c₀ D³)
//! ```
//!
//! maps to `E` by `(u, v) ↦ (N/D, v/D²)`, of degree `d`. When `G` is
//! squarefree, `C` is hyperelliptic of genus `⌊(3d + e − 1)/2⌋`, so every
//! genus `≥ 2` is reached (`d = 2, e = 0` is the catalog's
//! `prime_quadratic_pullback_v1`; `d = 2, e = 1` is `H_γ`). These covers
//! live over the same field as `E`: `Jac(C) ⊇ E` up to isogeny, the group
//! only grows, and index calculus on `Jac(C)` costs about `q^{2 − 2/g}`
//! against rho's `q^{1/2}` on `E`. The ledger reports that distance; the
//! construction is exact and usable as a transfer, never as a speed-up.
//!
//! ## Frobenius fibre-product descent ([`kummer_descent`])
//!
//! For a tower `F_q ⊂ K = F_{q^n}` (`n | k`, `σ = Frob_q`) take the
//! conjugate cubics `F_i = σ^i(F)` and the normalization `C'` of
//! `E ×_{P¹} E^σ ×_{P¹} … ×_{P¹} E^{σ^{n−1}}` over the `x`-line. `σ`
//! permutes the factors, so `C'` descends to a curve `C/F_q` with
//! `C ⊗ K ≅ C'` and `Jac(C) ⊇ Res_{K/F_q} E` up to isogeny (GHS, Diem,
//! Momose–Chao). `C'` is the `(Z/2)^m` Kummer cover of `P¹` cut out by the
//! square classes of the `F_i`:
//!
//! * `m` (the magic number) is `log₂` of the number of distinct squarefree
//!   parts of the subset products `∏_{i ∈ S} F_i`;
//! * every ramified place has tame inertia of order two, so Riemann–Hurwitz
//!   gives `g(C') = 1 + 2^{m−2} (r − 4)` with `r` the number of geometric
//!   branch points (`deg rad(∏ F_i)`, plus `∞` when some class has odd
//!   degree, which the cubic `F_0` always has);
//! * by Kani–Rosen `Jac(C') ~ ∏_{χ ≠ 1} Jac(H_χ)` over the nontrivial
//!   characters, `H_χ: v² = sqf(∏_{i ∈ S_χ} F_i)`, so `g(C') = Σ g(H_χ)`
//!   (checked) and `L_{C'/K}(T) = ∏ L_{H_χ/K}(T)` (computed when the point
//!   counting fits the work cap, and checked for the factor `L_E(T)^{n'}`,
//!   `n'` the number of distinct conjugates);
//! * `C'` is hyperelliptic when a nonzero `τ` of the Galois group `(Z/2)^m`
//!   has a genus-zero quotient, i.e. `g(H_χ) = 0` for every `χ` with
//!   `χ(τ) = 0`; every `τ` is tested. A hyperelliptic involution outside
//!   the Kummer group is not detected, so "false" means undetermined;
//! * `σ` permutes the characters; an orbit of length `ℓ` is a quotient
//!   `H_χ` defined over `F_{q^ℓ}` (reported). The explicit descended model
//!   of `C` over `F_q` and `L_{C/F_q}` are **not** emitted in this phase:
//!   the model given is the fibre-product system over `K` with the
//!   projection `(x, y_0, …) ↦ (x, y_0)` as the map to `E`.
//!
//! The genus depends on the `x`-function, not only on `E`: the Scholten /
//! Joux–Vitse form `y² = x(x − α)(x − α^q)` over `F_{q^3}` has `m = 3`,
//! `r = 5`, genus 3, while the same curve in short Weierstrass form has
//! `r = 10` and genus 13. [`shift_search`] runs the oracle over the
//! translations `x ↦ x + s`, the first of Hess's variations; Möbius
//! changes with a root at infinity, isogenous curves and degree-3 base
//! functions are the next phase.
//!
//! The distance to rho for a descent is `(2 − 2/g) − n/2` in units of
//! `log₂ q` (`1 − n/2` for a non-hyperelliptic genus-3 curve, Diem's Õ(q)),
//! negative when the cover route is cheaper; a model exponent, not a
//! measurement.
//!
//! ## Binary fields
//!
//! `E: y² + xy = x³ + a x² + b` over `F_{2^N}` is screened through the
//! Artin–Schreier magic number of [`crate::cryptanalysis::ec_trapdoor`]
//! (every tower `N = n·l`), genus `2^{m−1}` or `2^{m−1} − 1`; no model is
//! constructed in this phase and the MMT descent condition (8) is not
//! checked here, so the rows are candidates.
//!
//! Positive controls in the tests: the Scholten form gives genus 3 and is
//! hyperelliptic (as `highgenus::ghs_cover` derives), a generic cubic over
//! `F_{q^3}` gives genus 13 (crypto `research/ghs_cubic_cover_census_20261012`),
//! and the quadratic tower gives `g = r − 3` with the Kani–Rosen sum.

use std::collections::{BTreeMap, HashMap, HashSet};

pub mod hess;
pub mod twisted;
pub mod velu;

pub use hess::{CocycleOutcome, Mobius, MobiusRow};
pub use twisted::TwistedCounts;
pub use velu::IsogenyStep;

/// Fallback pseudo-random source for the deterministic parts of the search
/// (polynomial factoring needs one; the results do not depend on it).
fn search_rng() -> rand::rngs::StdRng {
    use rand::SeedableRng;
    rand::rngs::StdRng::seed_from_u64(0x5eed_c0de_5ea7_c400)
}

use num_bigint::{BigInt, BigUint};
use num_traits::{One, Zero};
use serde::Serialize;

use crate::binary_ecc::{F2mElement, IrreduciblePoly};
use crate::cryptanalysis::ec_trapdoor;
use crate::highgenus::fp::{Fe, Fp};
use crate::highgenus::poly::Poly;
use crate::highgenus::zeta::{counting_work, l_poly_from_counts, points_over};
use crate::highgenus::HgError;

/// Default cap on point-counting work for the L-polynomial checks.
pub const DEFAULT_COUNT_WORK: u128 = 1 << 30;

/// The elliptic curve `y² = F(x)`, `F = x³ + c₂x² + c₁x + c₀` monic
/// squarefree over `F_{p^k}`, `p ≥ 5`.
#[derive(Clone, Debug)]
pub struct EllipticInput {
    pub field: Fp,
    /// `F`, ascending coefficients, monic of degree 3.
    pub cubic: Poly,
}

impl EllipticInput {
    /// Short Weierstrass `y² = x³ + a x + b`; `a`, `b` as element indices of
    /// [`Fp::element`] (the integer itself on a prime field, base-`p`
    /// digits on an extension).
    pub fn new(p: u64, k: u32, a: u64, b: u64) -> Result<Self, HgError> {
        Self::from_cubic(p, k, &[b, a, 0])
    }

    /// General monic cubic `x³ + c₂x² + c₁x + c₀`, `c = [c₀, c₁, c₂]` as
    /// element indices.
    pub fn from_cubic(p: u64, k: u32, c: &[u64; 3]) -> Result<Self, HgError> {
        if p < 5 {
            return Err(HgError::Unsupported(
                "characteristic at least 5; use the binary GHS screen for p = 2",
            ));
        }
        let field = Fp::new_ext(&BigUint::from(p), k)?;
        let q = field
            .q_u64()
            .ok_or(HgError::Unsupported("q must be below 2^64"))?;
        if c.iter().any(|&ci| ci >= q) {
            return Err(HgError::BadCurve("coefficient index out of range"));
        }
        let cubic = Poly::from_fe(
            vec![
                field.element(c[0]),
                field.element(c[1]),
                field.element(c[2]),
                Fe::ONE,
            ],
            &field,
        );
        Self::from_poly(field, cubic)
    }

    /// From an explicit monic cubic over `field`.
    pub fn from_poly(field: Fp, cubic: Poly) -> Result<Self, HgError> {
        if cubic.degree() != Some(3) || !cubic.is_monic() {
            return Err(HgError::BadCurve("F must be monic of degree 3"));
        }
        if !cubic.is_squarefree(&field) {
            return Err(HgError::BadCurve("singular: F has a repeated root"));
        }
        Ok(Self { field, cubic })
    }

    /// `y² = F(x + s)`, the same curve with the `x`-coordinate translated.
    pub fn shifted(&self, s: Fe) -> Self {
        Self {
            field: self.field,
            cubic: self.cubic.shift(s, &self.field),
        }
    }

    /// `#E(K)` by enumeration (`q` elements); `None` above the work cap.
    pub fn order(&self, max_work: u128) -> Option<BigUint> {
        let f = &self.field;
        let q = f.q_u64()?;
        if u128::from(q) > max_work {
            return None;
        }
        let mut n: i128 = 1;
        for i in 0..q {
            let v = self.cubic.eval(f.element(i), f);
            n += 1 + i128::from(f.legendre(v));
        }
        Some(BigUint::from(n.unsigned_abs()))
    }

    /// `L_E(T) = 1 − t T + q T²` from `#E(K)`.
    pub fn l_polynomial(&self, max_work: u128) -> Option<Vec<BigInt>> {
        let n = BigInt::from(self.order(max_work)?);
        let q = BigInt::from(self.field.q_big());
        let t = &q + BigInt::one() - n;
        Some(vec![BigInt::one(), -t, q])
    }

    /// Is `(x, y)` on `E`?
    pub fn contains(&self, x: Fe, y: Fe) -> bool {
        let f = &self.field;
        f.sqr(y) == self.cubic.eval(x, f)
    }
}

fn fe_hex(x: Fe) -> String {
    format!("0x{:x}", x.to_biguint())
}

fn poly_hex(p: &Poly) -> Vec<String> {
    match p.degree() {
        None => Vec::new(),
        Some(d) => (0..=d).map(|i| fe_hex(p.coeff(i))).collect(),
    }
}

fn poly_frobenius(p: &Poly, f: &Fp, q: u64) -> Poly {
    match p.degree() {
        None => Poly::zero(),
        Some(d) => Poly::from_fe((0..=d).map(|i| f.pow(p.coeff(i), q)).collect(), f),
    }
}

/// Product of the squarefree factors with odd multiplicity, monic: the class
/// of `p` modulo squares.
fn squarefree_part(p: &Poly, f: &Fp) -> Poly {
    let mut out = Poly::one();
    for (g, e) in p.squarefree_decomposition(f) {
        if e % 2 == 1 {
            out = out.mul(&g, f);
        }
    }
    out.monic(f)
}

/// Product of the distinct irreducible factors, monic.
fn radical(p: &Poly, f: &Fp) -> Poly {
    let mut out = Poly::one();
    for (g, _) in p.squarefree_decomposition(f) {
        out = out.mul(&g, f);
    }
    out.monic(f)
}

fn hyperelliptic_genus(deg: usize) -> u32 {
    if deg < 3 {
        0
    } else {
        ((deg - 1) / 2) as u32
    }
}

// ---------------------------------------------------------------- Z[T] ----

fn zpoly_mul(a: &[BigInt], b: &[BigInt]) -> Vec<BigInt> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![BigInt::zero(); a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            out[i + j] += x * y;
        }
    }
    out
}

/// Exact quotient `a / b` in `Z[T]`, `None` when `b` does not divide `a`.
pub fn zpoly_div_exact(a: &[BigInt], b: &[BigInt]) -> Option<Vec<BigInt>> {
    let mut b = b.to_vec();
    while b.last().is_some_and(|c| c.is_zero()) {
        b.pop();
    }
    let lead = b.last()?.clone();
    let mut r = a.to_vec();
    while r.last().is_some_and(|c| c.is_zero()) {
        r.pop();
    }
    if r.len() < b.len() {
        return if r.is_empty() { Some(vec![]) } else { None };
    }
    let mut qv = vec![BigInt::zero(); r.len() - b.len() + 1];
    for i in (0..qv.len()).rev() {
        let top = r[i + b.len() - 1].clone();
        if top.is_zero() {
            continue;
        }
        if (&top % &lead) != BigInt::zero() {
            return None;
        }
        let c = &top / &lead;
        for (j, bj) in b.iter().enumerate() {
            r[i + j] -= &c * bj;
        }
        qv[i] = c;
    }
    if r.iter().all(|c| c.is_zero()) {
        Some(qv)
    } else {
        None
    }
}

fn zpoly_strings(p: &[BigInt]) -> Vec<String> {
    p.iter().map(|c| c.to_string()).collect()
}

/// `#C(F_{K^d})` for `v² = G(u)` over `K`, both parities of `deg G`
/// (`points_over` counts one rational point at infinity; an even-degree
/// model has two over `F_{K^d}` when the leading coefficient is a square
/// there, else none).
fn hyperelliptic_points_over(field: &Fp, g_poly: &Poly, d: usize) -> u64 {
    let n = points_over(field, 2, g_poly, None, d);
    let deg = g_poly.degree().unwrap_or(0);
    if deg % 2 == 1 {
        return n;
    }
    let lc_square = d.is_multiple_of(2) || field.is_square(g_poly.leading());
    // `points_over` always counts one point at infinity, so `n >= 1`;
    // saturate anyway so a count can never wrap into the L-polynomial.
    n.saturating_sub(1) + if lc_square { 2 } else { 0 }
}

/// L-polynomial of `v² = G(u)` over `K` when the counting fits `max_work`.
fn hyperelliptic_l_poly(field: &Fp, g_poly: &Poly, max_work: u128) -> Option<Vec<BigInt>> {
    let q = field.q_u64()?;
    let deg = g_poly.degree()?;
    let genus = hyperelliptic_genus(deg);
    if genus == 0 {
        return Some(vec![BigInt::one()]);
    }
    if counting_work(q, genus, deg) > max_work {
        return None;
    }
    let counts: Vec<BigUint> = (1..=genus as usize)
        .map(|d| BigUint::from(hyperelliptic_points_over(field, g_poly, d)))
        .collect();
    l_poly_from_counts(&BigUint::from(q), &counts).ok()
}

// --------------------------------------------------------------- ledger ----

/// Model exponents, in units of `log₂ q` of the field the Jacobian lives
/// over: `ic = 2 − 2/g` (Gaudry–Thomé–Thériault–Diem; `1` for a genus 3
/// known to be non-hyperelliptic, Diem), `rho = n/2` for the group the
/// cover actually carries, `E(F_{q^n})`. `gap_bits = (ic − rho) · log₂ q`:
/// positive means the cover route is slower than matched rho on `E`.
/// Exponents only, not measurements. Below genus 2 there is no
/// index-calculus model: `ic_exponent` and `gap_bits` are `None`.
#[derive(Clone, Debug, Serialize)]
pub struct CostLedger {
    pub base_field_bits: f64,
    pub ic_exponent: Option<f64>,
    pub rho_exponent: f64,
    pub gap_bits: Option<f64>,
    pub note: &'static str,
}

/// Which index-calculus exponent applies to the Jacobian.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum IcModel {
    /// `2 − 2/g` (double large prime, Gaudry–Thomé–Thériault–Diem).
    Hyperelliptic,
    /// Diem's exponent `1` for a non-hyperelliptic genus-3 curve; only when
    /// non-hyperellipticity is established, never when it is undetermined.
    NonHyperellipticGenus3,
}

impl CostLedger {
    /// `n` is the degree over `F_q` of the field whose rational points the
    /// cover carries (the distinct-conjugate count `n'` for a descent, not
    /// the tower degree when `E` is defined over a subfield).
    pub fn new(genus: u32, n: u32, log2_q: f64, model: IcModel) -> Self {
        let rho = f64::from(n) / 2.0;
        let ic = match (genus, model) {
            (0 | 1, _) => None,
            (3, IcModel::NonHyperellipticGenus3) => Some(1.0),
            (g, _) => Some(2.0 - 2.0 / f64::from(g)),
        };
        Self {
            base_field_bits: log2_q,
            ic_exponent: ic,
            rho_exponent: rho,
            gap_bits: ic.map(|ic| (ic - rho) * log2_q),
            note: if ic.is_some() {
                "model exponents (q^ic vs q^rho), not a measurement; positive gap = slower than rho"
            } else {
                "genus below 2: no index-calculus model; Jac(C) is E itself or trivial"
            },
        }
    }
}

// ------------------------------------------------------------- pullback ----

/// A same-field rational pullback cover.
#[derive(Clone, Debug, Serialize)]
pub struct PullbackCover {
    pub family: &'static str,
    pub genus: u32,
    pub degree: usize,
    /// `deg N`, `deg D`.
    pub d: usize,
    pub e: usize,
    /// Ascending coefficients, hex.
    pub numerator: Vec<String>,
    pub denominator: Vec<String>,
    /// `G(u)`, the right-hand side of `v² = G(u)`.
    pub rhs: Vec<String>,
    pub map: String,
    pub squarefree: bool,
    pub infinity_points: &'static str,
    /// Sampled affine points of `C` pushed to `E` and checked there.
    pub sampled_points_checked: usize,
    pub sampled_points_failed: usize,
    pub l_poly_c: Option<Vec<String>>,
    pub l_poly_e: Option<Vec<String>>,
    /// `L_E | L_C` over `Z[T]` (the Jacobian of `C` contains `E` up to isogeny).
    pub l_e_divides_l_c: Option<bool>,
    pub ledger: CostLedger,
}

/// The `(d, e)` with `⌊(3d + e − 1)/2⌋ = g`, `d > e ≥ 0`, `d ≥ 2`, odd total
/// degree first (one point at infinity).
pub fn pullback_shapes(genus: u32) -> Vec<(usize, usize)> {
    let mut out = Vec::new();
    for d in 2..=(genus as usize + 2) {
        for e in 0..d {
            if hyperelliptic_genus(3 * d + e) == genus {
                out.push((d, e));
            }
        }
    }
    out.sort_by_key(|&(d, e)| ((3 * d + e).is_multiple_of(2), d, e));
    out
}

/// Build `v² = D⁴ F(N/D)` of the requested genus, searching `N = u^d + s`,
/// `D = u^e + t` (`D = 1` when `e = 0`) over small element indices until
/// `gcd(N, D) = 1` and the right-hand side is squarefree.
pub fn pullback_for_genus(
    e_in: &EllipticInput,
    genus: u32,
    max_tries: u64,
    max_work: u128,
) -> Option<PullbackCover> {
    if genus < 2 {
        return None;
    }
    let f = &e_in.field;
    let q = f.q_u64()?;
    let c = &e_in.cubic;
    let p = f.p_u64()?;
    for (d, e) in pullback_shapes(genus) {
        // With N = u^d + s, D = u^e + t and p | d, p | e (e = 0 included),
        // G'(u) = 0 identically: G is never squarefree, so skip the shape.
        if (d as u64).is_multiple_of(p) && (e as u64).is_multiple_of(p) {
            continue;
        }
        let mut tries = 0u64;
        'outer: for s_idx in 0..q {
            let t_range = if e == 0 { 0..1 } else { 1..q };
            for t_idx in t_range {
                tries += 1;
                if tries > max_tries {
                    break 'outer;
                }
                let n_poly = Poly::monomial(d, Fe::ONE).add(&Poly::constant(f.element(s_idx)), f);
                let d_poly = if e == 0 {
                    Poly::one()
                } else {
                    Poly::monomial(e, Fe::ONE).add(&Poly::constant(f.element(t_idx)), f)
                };
                if !n_poly.gcd(&d_poly, f).is_constant() {
                    continue;
                }
                // D⁴ F(N/D) = Σ c_i N^i D^{3−i} · D, with c₃ = 1.
                let mut inner = Poly::zero();
                for (i, ci) in [c.coeff(0), c.coeff(1), c.coeff(2), Fe::ONE]
                    .into_iter()
                    .enumerate()
                {
                    if ci.is_zero() {
                        continue;
                    }
                    let mut term = Poly::constant(ci);
                    for _ in 0..i {
                        term = term.mul(&n_poly, f);
                    }
                    for _ in 0..(3 - i) {
                        term = term.mul(&d_poly, f);
                    }
                    inner = inner.add(&term, f);
                }
                let g_poly = d_poly.mul(&inner, f);
                if g_poly.degree() != Some(3 * d + e) || !g_poly.is_squarefree(f) {
                    continue;
                }
                return Some(describe_pullback(
                    e_in, genus, d, e, n_poly, d_poly, g_poly, max_work,
                ));
            }
        }
    }
    None
}

#[allow(clippy::too_many_arguments)]
fn describe_pullback(
    e_in: &EllipticInput,
    genus: u32,
    d: usize,
    e: usize,
    n_poly: Poly,
    d_poly: Poly,
    g_poly: Poly,
    max_work: u128,
) -> PullbackCover {
    let f = &e_in.field;
    let q = f.q_u64().unwrap_or(u64::MAX);
    let (mut checked, mut failed) = (0usize, 0usize);
    for i in 0..q.min(256) {
        let u = f.element(i);
        let gu = g_poly.eval(u, f);
        let du = d_poly.eval(u, f);
        if du.is_zero() {
            continue;
        }
        let Some(v) = f.sqrt(gu) else { continue };
        let du_inv = f.inv(du).expect("nonzero");
        let x = f.mul(n_poly.eval(u, f), du_inv);
        let y = f.mul(v, f.sqr(du_inv));
        checked += 1;
        if !e_in.contains(x, y) {
            failed += 1;
        }
    }
    let l_c = hyperelliptic_l_poly(f, &g_poly, max_work);
    let l_e = e_in.l_polynomial(max_work);
    let divides = match (&l_c, &l_e) {
        (Some(c), Some(e)) => Some(zpoly_div_exact(c, e).is_some()),
        _ => None,
    };
    let log2_q = f.q_f64().log2();
    PullbackCover {
        family: "same_field_rational_pullback",
        genus,
        degree: d,
        d,
        e,
        numerator: poly_hex(&n_poly),
        denominator: poly_hex(&d_poly),
        rhs: poly_hex(&g_poly),
        map: "(u, v) -> (x, y) = (N(u)/D(u), v/D(u)^2)".into(),
        squarefree: true,
        infinity_points: if (3 * d + e) % 2 == 1 {
            "one rational"
        } else {
            "two (rational iff lc(G) is a square)"
        },
        sampled_points_checked: checked,
        sampled_points_failed: failed,
        l_poly_c: l_c.as_deref().map(zpoly_strings),
        l_poly_e: l_e.as_deref().map(zpoly_strings),
        l_e_divides_l_c: divides,
        ledger: CostLedger::new(genus, 1, log2_q, IcModel::Hyperelliptic),
    }
}

// -------------------------------------------------------------- descent ----

/// The combinatorial core of a Kummer descent: conjugates, square classes,
/// magic number, branch points and genus. Cheap (no point counting).
#[derive(Clone, Debug)]
pub struct KummerCore {
    pub q_base: u64,
    pub n: u32,
    pub conjugates: Vec<Poly>,
    /// Nontrivial classes by coordinate vector in the chosen `F_2` basis,
    /// with the first subset mask realising each.
    pub classes: BTreeMap<u32, (Poly, u32)>,
    pub magic_number: u32,
    pub branch_points: u32,
    pub infinity_ramified: bool,
    pub genus: u32,
}

/// Largest tower degree the Kummer enumeration accepts: `2^n` subset
/// products and an `O(4^m)` involution scan, `m <= n`.
pub const MAX_DESCENT_DEGREE: u32 = 12;

/// Square classes, magic number and Riemann–Hurwitz genus of the descent of
/// `E/K` along `F_q ⊂ K`, `[K : F_q] = n`, for the Weierstrass x-function.
pub fn kummer_core(e_in: &EllipticInput, n: u32) -> Result<KummerCore, HgError> {
    kummer_core_poly(&e_in.field, &e_in.cubic, n)
}

/// [`kummer_core`] for an arbitrary squarefree base model `y² = G(x)` of
/// degree 3 or 4 over `K` (a quartic model is `E` with another degree-2
/// x-function, see [`hess`]).
pub fn kummer_core_poly(f: &Fp, base: &Poly, n: u32) -> Result<KummerCore, HgError> {
    if !matches!(base.degree(), Some(3) | Some(4)) || !base.is_squarefree(f) {
        return Err(HgError::BadCurve(
            "base model must be squarefree of degree 3 or 4",
        ));
    }
    let k = f.degree();
    if n < 2 || !k.is_multiple_of(n) {
        return Err(HgError::Unsupported(
            "tower degree n must divide k with n >= 2",
        ));
    }
    if n > MAX_DESCENT_DEGREE {
        return Err(HgError::Unsupported(
            "tower degree n above MAX_DESCENT_DEGREE: the (Z/2)^m enumeration is exponential in n",
        ));
    }
    let p = f.p_u64().ok_or(HgError::Unsupported("p must fit u64"))?;
    let q_base = p
        .checked_pow(k / n)
        .ok_or(HgError::Unsupported("q overflow"))?;

    // Conjugates (the orbit closes early when E is defined over a subfield).
    let f0 = base.clone();
    let mut conj = vec![f0.clone()];
    loop {
        let next = poly_frobenius(conj.last().unwrap(), f, q_base);
        if next == f0 || conj.len() as u32 >= n {
            break;
        }
        conj.push(next);
    }
    let n_distinct = conj.len() as u32;

    // Classes modulo squares of all subset products: the group (Z/2)^m.
    let mut first_mask: HashMap<Poly, u32> = HashMap::new();
    let mut in_order: Vec<Poly> = Vec::with_capacity(1 << n_distinct);
    for mask in 0..(1u32 << n_distinct) {
        let mut prod = Poly::one();
        for (i, fi) in conj.iter().enumerate() {
            if mask & (1 << i) != 0 {
                prod = prod.mul(fi, f);
            }
        }
        let cls = squarefree_part(&prod, f);
        first_mask.entry(cls.clone()).or_insert(mask);
        in_order.push(cls);
    }
    let count = first_mask.len();
    if !count.is_power_of_two() {
        return Err(HgError::BadCurve("square classes do not form a 2-group"));
    }
    let m = count.trailing_zeros();

    // F_2 basis and coordinates of every class.
    let mut coords: HashMap<Poly, u32> = HashMap::new();
    coords.insert(Poly::one(), 0);
    let mut rank = 0u32;
    for cls in &in_order {
        if coords.contains_key(cls) {
            continue;
        }
        let bit = 1u32 << rank;
        rank += 1;
        let existing: Vec<(Poly, u32)> = coords.iter().map(|(a, b)| (a.clone(), *b)).collect();
        for (c, v) in existing {
            coords.insert(squarefree_part(&c.mul(cls, f), f), v | bit);
        }
    }
    if rank != m {
        return Err(HgError::BadCurve(
            "square-class basis rank differs from the magic number",
        ));
    }
    let mut classes = BTreeMap::new();
    for (cls, v) in &coords {
        if *v != 0 {
            classes.insert(*v, (cls.clone(), first_mask[cls]));
        }
    }

    // Branch points and genus.
    let mut prod_all = Poly::one();
    for fi in &conj {
        prod_all = prod_all.mul(fi, f);
    }
    let rad = radical(&prod_all, f);
    let inf_ram = coords
        .keys()
        .any(|c| c.degree().is_some_and(|d| d % 2 == 1));
    let r = rad.degree().unwrap_or(0) as u32 + u32::from(inf_ram);
    let genus = if m >= 2 {
        (1i64 + i64::from(1u32 << (m - 2)) * (i64::from(r) - 4)).max(0) as u32
    } else {
        1
    };
    Ok(KummerCore {
        q_base,
        n,
        conjugates: conj,
        classes,
        magic_number: m,
        branch_points: r,
        infinity_ramified: inf_ram,
        genus,
    })
}

/// One nontrivial character of the Kummer group: a quotient
/// `H_χ: v² = sqf(∏_{i ∈ S} F_i)`.
#[derive(Clone, Debug, Serialize)]
pub struct QuotientCurve {
    /// A subset of conjugate indices realising the class, as a bitmask.
    pub subset_mask: u32,
    /// Coordinates in the chosen `F_2`-basis of the class group.
    pub class_vector: u32,
    pub rhs: Vec<String>,
    pub degree: usize,
    pub genus: u32,
    /// Length of the Frobenius orbit of this class; `H_χ` is defined over `F_{q^ℓ}`.
    pub orbit_length: u32,
    pub l_poly_over_k: Option<Vec<String>>,
}

/// The Frobenius fibre-product descent of `E/F_{q^n}` to `F_q`.
#[derive(Clone, Debug, Serialize)]
pub struct DescentCover {
    pub family: &'static str,
    /// `[K : F_q]`.
    pub n: u32,
    /// `log₂ q` of the base field.
    pub base_field_bits: f64,
    /// Number of distinct conjugate cubics (`n` unless `E` descends to a subfield).
    pub distinct_conjugates: u32,
    /// The base model `G` as used (after any shift or Möbius change), ascending hex coefficients.
    pub cubic: Vec<String>,
    /// `deg G`: 3 for a Weierstrass x-function, 4 for a general degree-2 x-function.
    pub base_degree: usize,
    /// Which x-function produced the base model.
    pub x_function: String,
    /// Isogeny path from the input curve to the curve this descent covers (empty: the input itself).
    pub isogeny_path: Vec<IsogenyStep>,
    /// Conjugate models `G_i`.
    pub conjugates: Vec<Vec<String>>,
    pub magic_number: u32,
    pub branch_points: u32,
    pub infinity_ramified: bool,
    pub genus: u32,
    pub kani_rosen_genus_sum: u32,
    pub kani_rosen_consistent: bool,
    /// Some(τ) when the quotient by the Kummer involution `τ` has genus 0.
    pub hyperelliptic_involution: Option<u32>,
    /// `Some(true)` when a Kummer involution proves `C'` hyperelliptic;
    /// `None` when undetermined (a non-Kummer involution is not ruled out).
    pub hyperelliptic: Option<bool>,
    pub quotients: Vec<QuotientCurve>,
    pub model: String,
    pub map: String,
    pub l_poly_c_over_k: Option<Vec<String>>,
    pub l_poly_e: Option<Vec<String>>,
    /// `L_E(T)^{n'} | L_{C'/K}(T)`.
    pub res_e_divides: Option<bool>,
    /// `L_{C/F_q}(T)` from the twisted point counts of the descended curve
    /// (see [`twisted`]); `None` when outside the work cap or unsupported.
    pub l_poly_c_over_fq: Option<Vec<String>>,
    /// `#C(F_{q^j})`, `j = 1..g`.
    pub twisted_counts: Option<Vec<u64>>,
    /// `#Jac(C)(F_q) = L_{C/F_q}(1)`.
    pub jac_order_fq: Option<String>,
    /// `L_E(T^{n}) | L_{C/F_q}(T)`: `Res_{K/F_q} E` is an isogeny factor of `Jac(C)`.
    pub res_e_divides_fq: Option<bool>,
    /// Lifting `L_{C/F_q}` to `K` reproduces the Kani–Rosen product `L_{C'/K}`.
    pub l_poly_k_consistent: Option<bool>,
    pub ledger: CostLedger,
    pub notes: Vec<&'static str>,
}

/// The full descent profile: [`kummer_core`] plus quotient curves, Frobenius
/// orbits, the hyperelliptic test and the L-polynomial checks, for the
/// Weierstrass x-function of `E`.
pub fn kummer_descent(
    e_in: &EllipticInput,
    n: u32,
    max_work: u128,
) -> Result<DescentCover, HgError> {
    kummer_descent_poly(
        &e_in.field,
        &e_in.cubic,
        n,
        max_work,
        e_in.l_polynomial(max_work),
        "weierstrass x".to_string(),
        Vec::new(),
    )
}

/// [`kummer_descent`] for a base model `G` of degree 3 or 4 (`E` with the
/// x-function named by `x_function`, reached by `isogeny_path`), with
/// `L_E` supplied by the caller (an isogeny invariant).
pub fn kummer_descent_poly(
    f: &Fp,
    base: &Poly,
    n: u32,
    max_work: u128,
    l_e: Option<Vec<BigInt>>,
    x_function: String,
    isogeny_path: Vec<IsogenyStep>,
) -> Result<DescentCover, HgError> {
    let core = kummer_core_poly(f, base, n)?;
    let q_base = core.q_base;
    let n_distinct = core.conjugates.len() as u32;
    let log2_q = (q_base as f64).log2();

    let sigma_class = |c: &Poly| squarefree_part(&poly_frobenius(c, f, q_base), f);
    let mut quotients = Vec::new();
    let mut l_total: Vec<BigInt> = vec![BigInt::one()];
    let mut l_known = true;
    let mut genus_sum = 0u32;
    for (v, (cls, mask)) in &core.classes {
        // `cls` is the monic (geometric) class; the quotient curve over `K`
        // keeps the constant: `∏_{i∈S} lc(G_i)`, a nonsquare of which is a
        // quadratic twist that changes `L_{H_χ/K}` (irrelevant to the genus).
        let lc = (0..core.conjugates.len())
            .filter(|i| mask & (1 << i) != 0)
            .fold(Fe::ONE, |acc, i| f.mul(acc, core.conjugates[i].leading()));
        let cls = &cls.mul_scalar(lc, f);
        let deg = cls.degree().unwrap_or(0);
        let g_chi = hyperelliptic_genus(deg);
        genus_sum += g_chi;
        // σ permutes the class group and σ^n = id, so the orbit closes within n.
        let mut orbit = 1u32;
        let cls_monic = cls.monic(f);
        let mut cur = sigma_class(cls);
        while cur != cls_monic && orbit <= n {
            cur = sigma_class(&cur);
            orbit += 1;
        }
        if orbit > n {
            return Err(HgError::BadCurve(
                "Frobenius orbit of a square class did not close",
            ));
        }
        let l_chi = hyperelliptic_l_poly(f, cls, max_work);
        match &l_chi {
            Some(l) => l_total = zpoly_mul(&l_total, l),
            None => l_known = false,
        }
        quotients.push(QuotientCurve {
            subset_mask: *mask,
            class_vector: *v,
            rhs: poly_hex(cls),
            degree: deg,
            genus: g_chi,
            orbit_length: orbit,
            l_poly_over_k: l_chi.as_deref().map(zpoly_strings),
        });
    }

    // A Kummer involution with genus-0 quotient makes C' hyperelliptic.
    let m = core.magic_number;
    let involution = (core.genus >= 2)
        .then(|| {
            (1..(1u32 << m)).find(|&tau| {
                quotients
                    .iter()
                    .filter(|qc| (qc.class_vector & tau).count_ones() % 2 == 0)
                    .map(|qc| qc.genus)
                    .sum::<u32>()
                    == 0
            })
        })
        .flatten();

    let res_e_divides = match (&l_e, l_known) {
        (Some(le), true) => {
            let mut pow = vec![BigInt::one()];
            for _ in 0..n_distinct {
                pow = zpoly_mul(&pow, le);
            }
            Some(zpoly_div_exact(&l_total, &pow).is_some())
        }
        _ => None,
    };

    let mut notes = vec![
        "genus by Riemann-Hurwitz on the (Z/2)^m Kummer cover; Kani-Rosen sum checked",
        "explicit descended model over F_q not emitted; L_{C/F_q} comes from twisted counts when within the work cap",
    ];
    if n_distinct < n {
        notes.push("E is defined over a proper subfield of K: fewer than n distinct conjugates");
    }
    if m < 2 {
        notes.push("m = 1: all conjugates coincide; the descent is the trace map, genus 1");
    }
    if n_distinct < n {
        notes.push(
            "ledger prices rho on E(F_{q^n'}), the group the cover carries, not on E(F_{q^n})",
        );
    }
    if core.genus == 3 {
        notes.push(
            "genus 3 priced at 2 - 2/g; Diem's exponent 1 needs non-hyperellipticity, undetermined here",
        );
    }
    let genus = core.genus;
    // L_{C/F_q} from the twisted counts, and its two cross-checks.
    let twisted = if genus >= 1 && max_work > 0 {
        twisted::descended_l_poly(
            f,
            &core.conjugates,
            core.magic_number,
            q_base,
            n,
            genus,
            max_work,
        )?
    } else {
        None
    };
    if genus >= 1 && max_work > 0 && twisted.is_none() && core.magic_number < n {
        notes.push(
            "magic number below n: the full fibre product is reducible, so L_{C/F_q} from twisted counts is not computed",
        );
    }
    if !isogeny_path.is_empty() || x_function.starts_with("mobius") {
        notes.push(
            "θ and the kernel polynomials are recorded; the composed map E' -> E and x-function are not verified by point pushforward here",
        );
    }
    let res_e_divides_fq = match (&twisted, &l_e) {
        (Some(t), Some(le)) => {
            let spread = twisted::spread(le, n);
            Some(zpoly_div_exact(&t.l_poly, &spread).is_some())
        }
        _ => None,
    };
    let l_poly_k_consistent = match (&twisted, l_known) {
        (Some(t), true) => Some(crate::highgenus::zeta::lift_l_poly(&t.l_poly, n) == l_total),
        _ => None,
    };
    if twisted.is_some() {
        notes.push("L_{C/F_q} from twisted point counts of the normalized fibre product (no explicit F_q model)");
    }
    Ok(DescentCover {
        family: "frobenius_fibre_product_kummer_descent",
        n,
        base_field_bits: log2_q,
        distinct_conjugates: n_distinct,
        cubic: poly_hex(base),
        base_degree: base.degree().unwrap_or(0),
        x_function,
        isogeny_path,
        conjugates: core.conjugates.iter().map(poly_hex).collect(),
        magic_number: m,
        branch_points: core.branch_points,
        infinity_ramified: core.infinity_ramified,
        genus,
        kani_rosen_genus_sum: genus_sum,
        kani_rosen_consistent: genus_sum == genus,
        hyperelliptic_involution: involution,
        hyperelliptic: involution.map(|_| true),
        quotients,
        model: format!(
            "normalization of {{ y_i^2 = F_i(x) : i < {n_distinct} }} over K, (Z/2)^{m} cover of P^1"
        ),
        map: "(x, y_0, ..., y_{n'-1}) -> (x, y_0) on E, degree 2^(m-1)".into(),
        l_poly_c_over_k: if l_known { Some(zpoly_strings(&l_total)) } else { None },
        l_poly_e: l_e.as_deref().map(zpoly_strings),
        res_e_divides,
        l_poly_c_over_fq: twisted.as_ref().map(|t| zpoly_strings(&t.l_poly)),
        twisted_counts: twisted.as_ref().map(|t| t.counts.clone()),
        jac_order_fq: twisted.as_ref().map(|t| t.jac_order_fq.to_string()),
        res_e_divides_fq,
        l_poly_k_consistent,
        ledger: CostLedger::new(genus, n_distinct, log2_q, IcModel::Hyperelliptic),
        notes,
    })
}

/// Hess's x-function variation over Möbius cocycles (see [`hess`]): every
/// candidate `ν` from identifications of `K`-rational branch points of `E`
/// with those of `E^σ`, solved to a base model `G = den(θ)⁴ F(θ(x'))` and
/// priced by the genus oracle. Returns the rows and the full descent of
/// the best (lowest-genus, `≥ 2` preferred) base model.
pub fn mobius_search(
    e_in: &EllipticInput,
    n: u32,
    max_candidates: usize,
    max_work: u128,
) -> Result<(Vec<MobiusRow>, Option<DescentCover>, &'static str), HgError> {
    let f = &e_in.field;
    let k = f.degree();
    if n < 2 || !k.is_multiple_of(n) {
        return Err(HgError::Unsupported(
            "tower degree n must divide k with n >= 2",
        ));
    }
    let p = f.p_u64().ok_or(HgError::Unsupported("p must fit u64"))?;
    let q = p
        .checked_pow(k / n)
        .ok_or(HgError::Unsupported("q overflow"))?;
    let (cands, note) = hess::candidate_cocycles(&e_in.cubic, f, q, n, max_candidates.max(1));
    let mut rows = Vec::new();
    let mut best: Option<(u32, Poly, String)> = None;
    let mut norm_unsolved = 0usize;
    for (nu, ids) in cands {
        let (theta, g) = match hess::base_model_for_cocycle(&e_in.cubic, &nu, f, q, n)? {
            CocycleOutcome::Model(theta, g) => (theta, g),
            CocycleOutcome::NormUnsolved => {
                norm_unsolved += 1;
                continue;
            }
            _ => continue,
        };
        let core = kummer_core_poly(f, &g, n)?;
        let row = MobiusRow {
            theta: theta.hex(f),
            cocycle: nu.hex(f),
            identifications: ids
                .iter()
                .map(|(a, b)| (hess::p1_hex(*a, f), hess::p1_hex(*b, f)))
                .collect(),
            base_model: poly_hex(&g),
            base_degree: g.degree().unwrap_or(0),
            magic_number: core.magic_number,
            branch_points: core.branch_points,
            genus: core.genus,
        };
        let better = match &best {
            None => true,
            Some((bg, _, _)) => {
                // Prefer a genus ≥ 2 (a genus-1 "descent" is E over a subfield).
                (core.genus >= 2 && (*bg < 2 || core.genus < *bg)) || (*bg < 2 && core.genus < *bg)
            }
        };
        if better {
            let label = format!("mobius theta=[{}]", row.theta.join(","));
            best = Some((core.genus, g.clone(), label));
        }
        rows.push(row);
    }
    rows.sort_by_key(|r| r.genus);
    let subfield_input = kummer_core(e_in, n)?.conjugates.len() < n as usize;
    let d = match best {
        Some((_, g, label)) => {
            let mut d = kummer_descent_poly(
                f,
                &g,
                n,
                max_work,
                e_in.l_polynomial(max_work),
                label,
                Vec::new(),
            )?;
            if subfield_input && d.distinct_conjugates == n {
                d.notes.push(
                    "input curve is defined over a proper subfield: this x-function covers E(K), a larger group than the input's E over the subfield",
                );
            }
            if norm_unsolved > 0 {
                d.notes.push(
                    "some Möbius cocycle candidates were dropped: the norm equation for the exact rescaling was not solved within the trial cap",
                );
            }
            Some(d)
        }
        None => None,
    };
    Ok((rows, d, note))
}

/// One curve of the isogeny walk and its descent genus (Weierstrass
/// x-function, and the best Möbius x-function when `mobius > 0`).
#[derive(Clone, Debug, Serialize)]
pub struct IsogenyRow {
    pub path: Vec<IsogenyStep>,
    pub cubic: Vec<String>,
    pub j_invariant: Option<String>,
    pub magic_number: u32,
    pub branch_points: u32,
    pub genus: u32,
    /// Lowest genus over the Möbius candidates, when they were tried.
    pub mobius_genus: Option<u32>,
}

/// Walk the `K`-rational isogeny graph of `E` (primes `2, 3, 5, 7` up to
/// `max_prime`, breadth first to `depth`) and price the descent of every
/// curve met. The DLP transfers along every step, so the cheapest cover in
/// the class is the one that counts. Returns the rows and the full descent
/// of the best curve and x-function found off the input curve.
pub fn isogeny_search(
    e_in: &EllipticInput,
    n: u32,
    max_prime: u32,
    depth: u32,
    mobius: usize,
    max_work: u128,
) -> Result<(Vec<IsogenyRow>, Option<DescentCover>), HgError> {
    let f = &e_in.field;
    let k = f.degree();
    if n < 2 || !k.is_multiple_of(n) {
        return Err(HgError::Unsupported(
            "tower degree n must divide k with n >= 2",
        ));
    }
    let p = f.p_u64().ok_or(HgError::Unsupported("p must fit u64"))?;
    let q = p
        .checked_pow(k / n)
        .ok_or(HgError::Unsupported("q overflow"))?;
    let primes: Vec<u32> = [2u32, 3, 5, 7]
        .into_iter()
        .filter(|&l| l <= max_prime)
        .collect();
    if p < 5 {
        return Err(HgError::Unsupported(
            "isogeny walk needs p >= 5 (short Weierstrass form)",
        ));
    }
    if !matches!(max_prime, 0 | 2 | 3 | 5 | 7) {
        return Err(HgError::Unsupported(
            "isogeny_max_prime must be one of 0, 2, 3, 5, 7",
        ));
    }
    let subfield_input = kummer_core(e_in, n)?.conjugates.len() < n as usize;
    let mut rng = search_rng();
    let mut seen: HashSet<(Option<Fe>, u8, Fe, Fe)> = HashSet::new();
    seen.insert(velu::iso_class_key(&e_in.cubic, f));
    let mut frontier: Vec<(Vec<IsogenyStep>, Poly)> = vec![(Vec::new(), e_in.cubic.clone())];
    let mut rows = Vec::new();
    let mut best: Option<(u32, Poly, String, Vec<IsogenyStep>)> = None;
    let l_e = e_in.l_polynomial(max_work);
    for _level in 0..depth {
        let mut next = Vec::new();
        for (path, cubic) in &frontier {
            for (step, c2) in velu::neighbours(cubic, f, &primes, &mut rng)? {
                let key = velu::iso_class_key(&c2, f);
                if !seen.insert(key) {
                    continue;
                }
                let mut path2 = path.clone();
                path2.push(step);
                let core = kummer_core_poly(f, &c2, n)?;
                let mut cand: Vec<(u32, Poly, String)> =
                    vec![(core.genus, c2.clone(), "weierstrass x".to_string())];
                let mut mobius_genus = None;
                if mobius > 0 {
                    let (cands, _) = hess::candidate_cocycles(&c2, f, q, n, mobius);
                    for (nu, _) in cands {
                        if let CocycleOutcome::Model(theta, g) =
                            hess::base_model_for_cocycle(&c2, &nu, f, q, n)?
                        {
                            let cg = kummer_core_poly(f, &g, n)?.genus;
                            mobius_genus = Some(mobius_genus.map_or(cg, |m: u32| m.min(cg)));
                            cand.push((
                                cg,
                                g,
                                format!("mobius theta=[{}]", theta.hex(f).join(",")),
                            ));
                        }
                    }
                }
                for (g, model, label) in cand {
                    let better = match &best {
                        None => g >= 2,
                        Some((bg, _, _, _)) => g >= 2 && g < *bg,
                    };
                    if better {
                        best = Some((g, model, label, path2.clone()));
                    }
                }
                rows.push(IsogenyRow {
                    path: path2.clone(),
                    cubic: poly_hex(&c2),
                    j_invariant: velu::j_invariant(&c2, f).map(fe_hex),
                    magic_number: core.magic_number,
                    branch_points: core.branch_points,
                    genus: core.genus,
                    mobius_genus,
                });
                next.push((path2, c2));
            }
        }
        frontier = next;
        if frontier.is_empty() {
            break;
        }
    }
    let d = match best {
        Some((_, model, label, path)) => {
            let mut d = kummer_descent_poly(f, &model, n, max_work, l_e, label, path)?;
            if subfield_input && d.distinct_conjugates == n {
                d.notes.push(
                    "input curve is defined over a proper subfield: this cover carries E'(K), a larger group than the input's E over the subfield",
                );
            }
            Some(d)
        }
        None => None,
    };
    Ok((rows, d))
}

/// One translation `x ↦ x + s` and the descent genus it gives.
#[derive(Clone, Debug, Serialize)]
pub struct ShiftRow {
    pub shift: String,
    pub magic_number: u32,
    pub branch_points: u32,
    pub genus: u32,
}

/// Run the genus oracle over the translations `x ↦ x + s`, one `s` per
/// coset of `F_q` in `K` (a translation by `F_q` commutes with `σ` and
/// leaves the branch configuration, hence the genus, unchanged), up to
/// `max_shifts` cosets, and return the rows sorted by genus plus the full
/// descent at the best shift. The first of Hess's variations of the
/// `x`-function. Two shifts lie in one coset iff `σ(s) − s` agrees, so that
/// difference is the coset key.
pub fn shift_search(
    e_in: &EllipticInput,
    n: u32,
    max_shifts: u64,
    max_work: u128,
) -> Result<(Vec<ShiftRow>, DescentCover), HgError> {
    let f = &e_in.field;
    let q = f
        .q_u64()
        .ok_or(HgError::Unsupported("q must be below 2^64"))?;
    let k = f.degree();
    if n < 2 || !k.is_multiple_of(n) {
        return Err(HgError::Unsupported(
            "tower degree n must divide k with n >= 2",
        ));
    }
    let q_base = f
        .p_u64()
        .and_then(|p| p.checked_pow(k / n))
        .ok_or(HgError::Unsupported("q overflow"))?;
    let mut rows = Vec::new();
    let mut best: Option<(u32, Fe)> = None;
    // At least the untranslated model is always tried.
    let max_shifts = max_shifts.max(1);
    let mut cosets: HashSet<Fe> = HashSet::new();
    for i in 0..q {
        if cosets.len() as u64 >= max_shifts {
            break;
        }
        let s = f.element(i);
        if !cosets.insert(f.sub(f.pow(s, q_base), s)) {
            continue;
        }
        let core = kummer_core(&e_in.shifted(s), n)?;
        if best.is_none_or(|(g, _)| core.genus < g) {
            best = Some((core.genus, s));
        }
        rows.push(ShiftRow {
            shift: fe_hex(s),
            magic_number: core.magic_number,
            branch_points: core.branch_points,
            genus: core.genus,
        });
    }
    rows.sort_by_key(|r| r.genus);
    let (_, s) = best.ok_or(HgError::Unsupported("no shift tried"))?;
    let shifted = e_in.shifted(s);
    let d = kummer_descent_poly(
        f,
        &shifted.cubic,
        n,
        max_work,
        e_in.l_polynomial(max_work),
        format!("x + {}", fe_hex(s)),
        Vec::new(),
    )?;
    Ok((rows, d))
}

// --------------------------------------------------------------- binary ----

/// One tower row of the binary Artin–Schreier screen.
#[derive(Clone, Debug, Serialize)]
pub struct BinaryGhsRow {
    pub n: u32,
    pub l: u32,
    pub magic_number: u32,
    pub genus: u32,
    pub type_i: bool,
    pub ledger: CostLedger,
}

/// Screen `y² + xy = x³ + a x² + b` over `F_{2^N}` (modulus given by the bit
/// positions of its terms below `z^N`, `a`, `b` in hex) through every tower
/// `N = n · l`. Candidates only: no model, no MMT descent-condition check.
pub fn binary_ghs_screen(
    big_n: u32,
    low_terms: &[u32],
    a_hex: &str,
    b_hex: &str,
) -> Result<Vec<BinaryGhsRow>, HgError> {
    if !(2..=4096).contains(&big_n) {
        return Err(HgError::Unsupported("N must be in 2..=4096"));
    }
    if low_terms.is_empty() || !low_terms.contains(&0) {
        return Err(HgError::BadPrime(
            "modulus needs a constant term (bit 0) to be irreducible".into(),
        ));
    }
    if low_terms.iter().any(|&t| t >= big_n) {
        return Err(HgError::BadPrime(
            "modulus term at or above the degree N".into(),
        ));
    }
    let mut sorted = low_terms.to_vec();
    sorted.sort_unstable();
    sorted.dedup();
    if sorted.len() != low_terms.len() {
        return Err(HgError::BadPrime("repeated modulus term".into()));
    }
    let irr = IrreduciblePoly {
        degree: big_n,
        low_terms: low_terms.to_vec(),
    };
    let strip = |h: &str| -> Result<String, HgError> {
        let t = h.trim();
        let t = t
            .strip_prefix("0x")
            .or_else(|| t.strip_prefix("0X"))
            .unwrap_or(t);
        if t.is_empty() || !t.chars().all(|c| c.is_ascii_hexdigit()) {
            return Err(HgError::BadCurve("coefficient is not a hex string"));
        }
        Ok(t.to_string())
    };
    let a = F2mElement::from_hex(&strip(a_hex)?, big_n);
    let b = F2mElement::from_hex(&strip(b_hex)?, big_n);
    if b.is_zero() {
        return Err(HgError::BadCurve("b = 0 is singular"));
    }
    Ok(ec_trapdoor::audit_curve(big_n, &irr, &a, &b)
        .into_iter()
        .map(|row| BinaryGhsRow {
            ledger: CostLedger::new(row.genus, row.n, f64::from(row.l), IcModel::Hyperelliptic),
            n: row.n,
            l: row.l,
            magic_number: row.magic_m,
            genus: row.genus,
            type_i: row.type_i,
        })
        .collect())
}

// --------------------------------------------------------------- search ----

/// Which families to enumerate.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Mode {
    SameField,
    Descent,
    All,
}

/// A search result: every cover found up to the genus bound, by genus.
#[derive(Clone, Debug, Serialize)]
pub struct SearchReport {
    pub field: String,
    pub cubic: Vec<String>,
    pub genus_max: u32,
    pub pullbacks: Vec<PullbackCover>,
    pub descents: Vec<DescentCover>,
    /// Towers `n | k` whose descent genus is outside `2..=genus_max`: `(n, genus)`.
    pub descents_outside_bound: Vec<(u32, u32)>,
    /// Per tower, the shift rows when a shift search ran: `(n, rows)`.
    pub shift_rows: Vec<(u32, Vec<ShiftRow>)>,
    /// Per tower, the Möbius x-function rows when that search ran.
    pub mobius_rows: Vec<(u32, Vec<MobiusRow>)>,
    /// Per tower, the isogeny-walk rows when that search ran.
    pub isogeny_rows: Vec<(u32, Vec<IsogenyRow>)>,
    pub first_found_genus: Option<u32>,
    pub notes: Vec<&'static str>,
}

/// Search options.
#[derive(Clone, Copy, Debug)]
pub struct SearchOptions {
    pub genus_max: u32,
    pub mode: Mode,
    /// Stop the same-field enumeration at the first genus found.
    pub first_only: bool,
    /// Translations `x ↦ x + s` to try per tower (0: none).
    pub shifts: u64,
    /// Möbius cocycle candidates to try per tower and curve (0: none).
    pub mobius: usize,
    /// Isogeny walk: largest prime degree (0: none; 2, 3, 5 or 7).
    pub isogeny_max_prime: u32,
    /// Isogeny walk depth.
    pub isogeny_depth: u32,
    pub max_work: u128,
}

/// Enumerate covers of `E` with genus in `2..=genus_max`.
pub fn search(e_in: &EllipticInput, opt: SearchOptions) -> Result<SearchReport, HgError> {
    let f = &e_in.field;
    let mut report = SearchReport {
        field: f.name(),
        cubic: poly_hex(&e_in.cubic),
        genus_max: opt.genus_max,
        pullbacks: Vec::new(),
        descents: Vec::new(),
        descents_outside_bound: Vec::new(),
        shift_rows: Vec::new(),
        mobius_rows: Vec::new(),
        isogeny_rows: Vec::new(),
        first_found_genus: None,
        notes: vec![
            "same-field covers enlarge the group: their IC exponent 2-2/g never reaches rho's 1/2",
            "descent covers exist for E over F_{q^n}, n >= 2, with genus fixed by the magic number and the x-function",
        ],
    };
    if matches!(opt.mode, Mode::Descent | Mode::All) {
        let k = f.degree();
        for n in 2..=k {
            if !k.is_multiple_of(n) {
                continue;
            }
            // The genus oracle alone decides the bound; the full descent
            // (quotients, orbits, point counts) runs only inside it.
            let in_bound = |g: u32| (2..=opt.genus_max).contains(&g);
            // Candidates: the Weierstrass x-function, then each variation
            // that was asked for; the lowest genus >= 2 is reported in full.
            let mut candidates: Vec<DescentCover> = Vec::new();
            let mut genera_seen: Vec<u32> = Vec::new();
            if opt.shifts > 0 {
                let (rows, d) = shift_search(e_in, n, opt.shifts, opt.max_work)?;
                report.shift_rows.push((n, rows));
                genera_seen.push(d.genus);
                candidates.push(d);
            } else {
                let core = kummer_core(e_in, n)?;
                genera_seen.push(core.genus);
                if in_bound(core.genus) {
                    candidates.push(kummer_descent(e_in, n, opt.max_work)?);
                }
            }
            if opt.mobius > 0 {
                let (rows, d, note) = mobius_search(e_in, n, opt.mobius, opt.max_work)?;
                if !report.notes.contains(&note) {
                    report.notes.push(note);
                }
                report.mobius_rows.push((n, rows));
                if let Some(d) = d {
                    genera_seen.push(d.genus);
                    candidates.push(d);
                }
            }
            if opt.isogeny_depth > 0 && opt.isogeny_max_prime >= 2 {
                let (rows, d) = isogeny_search(
                    e_in,
                    n,
                    opt.isogeny_max_prime,
                    opt.isogeny_depth,
                    opt.mobius,
                    opt.max_work,
                )?;
                report.isogeny_rows.push((n, rows));
                if let Some(d) = d {
                    genera_seen.push(d.genus);
                    candidates.push(d);
                }
            }
            candidates.retain(|d| in_bound(d.genus));
            candidates.sort_by_key(|d| d.genus);
            match candidates.into_iter().next() {
                Some(d) => report.descents.push(d),
                None => {
                    let g = genera_seen.iter().copied().min().unwrap_or(0);
                    report.descents_outside_bound.push((n, g));
                }
            }
        }
        report.descents.sort_by_key(|d| d.genus);
    }
    if matches!(opt.mode, Mode::SameField | Mode::All) {
        for g in 2..=opt.genus_max {
            if let Some(c) = pullback_for_genus(e_in, g, 4096, opt.max_work) {
                report.pullbacks.push(c);
                if opt.first_only {
                    break;
                }
            }
        }
    }
    report.first_found_genus = report
        .descents
        .iter()
        .map(|d| d.genus)
        .chain(report.pullbacks.iter().map(|c| c.genus))
        .min();
    Ok(report)
}

/// Sorted quotient genera, for tests and summaries.
pub fn quotient_genera(d: &DescentCover) -> Vec<u32> {
    let mut v: Vec<u32> = d.quotients.iter().map(|q| q.genus).collect();
    v.sort_unstable();
    v
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pullback_shapes_cover_every_genus() {
        for g in 2..=12 {
            let shapes = pullback_shapes(g);
            assert!(!shapes.is_empty(), "genus {g}");
            for (d, e) in shapes {
                assert!(d > e && d >= 2);
                assert_eq!(hyperelliptic_genus(3 * d + e), g);
            }
        }
        // Genus 2 is the catalog family (d = 2, e = 0); genus 3 is H_gamma (2, 1).
        assert_eq!(pullback_shapes(2), vec![(2, 0)]);
        assert_eq!(pullback_shapes(3), vec![(2, 1)]);
        assert!(pullback_shapes(4).contains(&(3, 0)));
    }

    #[test]
    fn pullback_genus_2_to_12_over_f101() {
        let e = EllipticInput::new(101, 1, 1, 46).unwrap();
        for g in 2..=12 {
            let c = pullback_for_genus(&e, g, 4096, 0).unwrap_or_else(|| panic!("genus {g}"));
            assert_eq!(c.genus, g);
            assert_eq!(c.rhs.len(), 3 * c.d + c.e + 1);
            assert!(c.squarefree);
            assert!(c.sampled_points_checked > 0);
            assert_eq!(c.sampled_points_failed, 0, "genus {g}");
            assert!(c.ledger.gap_bits.unwrap() > 0.0);
        }
    }

    #[test]
    fn pullback_l_polynomial_divisibility_over_f13() {
        let e = EllipticInput::new(13, 1, 1, 4).unwrap();
        let l_e = e.l_polynomial(DEFAULT_COUNT_WORK).unwrap();
        assert_eq!(l_e.len(), 3);
        for g in 2..=5 {
            let c = pullback_for_genus(&e, g, 4096, DEFAULT_COUNT_WORK).unwrap();
            assert_eq!(c.l_e_divides_l_c, Some(true), "genus {g}: {:?}", c.l_poly_c);
            assert_eq!(c.l_poly_c.as_ref().unwrap().len(), 2 * g as usize + 1);
        }
    }

    #[test]
    fn pullback_general_cubic_over_extension_field() {
        let e = EllipticInput::from_cubic(7, 2, &[3, 9, 5]).unwrap();
        let c = pullback_for_genus(&e, 2, 4096, DEFAULT_COUNT_WORK).unwrap();
        assert_eq!(c.l_e_divides_l_c, Some(true));
        assert_eq!(c.sampled_points_failed, 0);
        let c3 = pullback_for_genus(&e, 3, 4096, DEFAULT_COUNT_WORK).unwrap();
        assert_eq!(c3.l_e_divides_l_c, Some(true));
    }

    #[test]
    fn rejects_singular_and_small_characteristic() {
        assert!(EllipticInput::new(101, 1, 0, 0).is_err());
        assert!(EllipticInput::new(3, 1, 1, 1).is_err());
        assert!(EllipticInput::new(101, 1, 101, 1).is_err());
    }

    #[test]
    fn zpoly_division() {
        let a: Vec<BigInt> = [1, -3, 3, -1].iter().map(|&x| BigInt::from(x)).collect();
        let b: Vec<BigInt> = [1, -1].iter().map(|&x| BigInt::from(x)).collect();
        let q = zpoly_div_exact(&a, &b).unwrap();
        assert_eq!(
            q,
            [1, -2, 1]
                .iter()
                .map(|&x| BigInt::from(x))
                .collect::<Vec<_>>()
        );
        let c: Vec<BigInt> = [1, 1].iter().map(|&x| BigInt::from(x)).collect();
        assert!(zpoly_div_exact(&a, &c).is_none());
    }

    /// Scholten / Joux–Vitse form over F_{q^3}: `y² = x (x − α)(x − α^q)`.
    fn scholten(p: u64) -> EllipticInput {
        let f = Fp::new_ext(&BigUint::from(p), 3).unwrap();
        let alpha = f.element(p); // the generator t, outside F_p
        let alpha_q = f.pow(alpha, p);
        let lin = |r: Fe| Poly::from_fe(vec![f.neg(r), Fe::ONE], &f);
        let cubic = lin(Fe::ZERO).mul(&lin(alpha), &f).mul(&lin(alpha_q), &f);
        EllipticInput::from_poly(f, cubic).unwrap()
    }

    #[test]
    fn scholten_form_descends_to_genus_3_hyperelliptic() {
        let e = scholten(7);
        let d = kummer_descent(&e, 3, DEFAULT_COUNT_WORK).unwrap();
        assert_eq!(d.distinct_conjugates, 3);
        assert_eq!(d.magic_number, 3);
        assert_eq!(d.branch_points, 5, "roots 0, α, α^q, α^(q²) and ∞");
        assert_eq!(d.genus, 3);
        assert!(d.kani_rosen_consistent);
        assert_eq!(quotient_genera(&d), vec![0, 0, 0, 0, 1, 1, 1]);
        assert_eq!(d.hyperelliptic, Some(true));
        assert_eq!(d.res_e_divides, Some(true));
        assert_eq!(d.l_poly_c_over_k.as_ref().unwrap().len(), 7);
        // The three conjugate elliptic quotients form one Frobenius orbit.
        assert_eq!(
            d.quotients
                .iter()
                .filter(|q| q.genus == 1 && q.orbit_length == 3)
                .count(),
            3
        );
        assert!((d.ledger.ic_exponent.unwrap() - (2.0 - 2.0 / 3.0)).abs() < 1e-12);
        assert!((d.ledger.rho_exponent - 1.5).abs() < 1e-12);
        assert!(
            d.ledger.gap_bits.unwrap() < 0.0,
            "genus-3 descent beats rho's exponent at n = 3"
        );
    }

    #[test]
    fn short_weierstrass_model_of_scholten_form_has_genus_13_and_shift_recovers_3() {
        // Translating x destroys the shared-root configuration: the oracle
        // depends on the x-function, and shift_search finds the good one back.
        let e = scholten(7);
        let f = &e.field;
        let s = f.mul(e.cubic.coeff(2), f.inv(f.element(3)).unwrap()); // c2/3
        let sw = e.shifted(f.neg(s));
        assert!(sw.cubic.coeff(2).is_zero(), "short Weierstrass");
        let core = kummer_core(&sw, 3).unwrap();
        assert_eq!(core.magic_number, 3);
        assert!(
            core.branch_points > 5,
            "the shared-root configuration is lost: r = {}",
            core.branch_points
        );
        assert!(core.genus > 3, "genus {}", core.genus);
        assert_eq!(core.genus, 1 + 2 * (core.branch_points - 4));
        let (rows, best) = shift_search(&sw, 3, 400, 0).unwrap();
        // One representative per coset of F_7 in F_{7^3}: 343 / 7 = 49.
        assert_eq!(rows.len(), 49);
        assert_eq!(rows[0].genus, 3);
        assert_eq!(best.genus, 3);
        assert_eq!(best.hyperelliptic, Some(true));
        // Capping at fewer cosets still tests distinct cosets, not F_7 shifts.
        let (one, _) = shift_search(&sw, 3, 0, 0).unwrap();
        assert_eq!(one.len(), 1, "max_shifts = 0 still tries s = 0");
        let (few, _) = shift_search(&sw, 3, 5, 0).unwrap();
        assert_eq!(few.len(), 5);
        let shifts: std::collections::BTreeSet<_> = few.iter().map(|r| r.shift.clone()).collect();
        assert_eq!(shifts.len(), 5);
    }

    #[test]
    fn generic_cubic_over_f_q3_has_genus_13() {
        // Census control: generic E/F_{q^3} has m = 3, 9 finite branch points + ∞, g = 13.
        let f = Fp::new_ext(&BigUint::from(11u64), 3).unwrap();
        let e = (1..200u64)
            .filter_map(|b| EllipticInput::new(11, 3, 1, b).ok())
            .find(|e| e.cubic.is_irreducible(&f))
            .expect("an irreducible cubic");
        let d = kummer_descent(&e, 3, 0).unwrap();
        assert_eq!(d.magic_number, 3);
        assert_eq!(d.branch_points, 10);
        assert_eq!(d.genus, 13);
        assert!(d.kani_rosen_consistent);
        assert!(d.l_poly_c_over_k.is_none(), "work cap 0 skips counting");
    }

    #[test]
    fn curve_over_subfield_descends_as_genus_1() {
        // a, b in F_5 inside F_{5^2}: one conjugate, m = 1, trace map.
        let e = EllipticInput::new(5, 2, 1, 1).unwrap();
        let d = kummer_descent(&e, 2, 0).unwrap();
        assert_eq!(d.distinct_conjugates, 1);
        assert_eq!(d.magic_number, 1);
        assert_eq!(d.genus, 1);
        assert_eq!(
            d.hyperelliptic, None,
            "no hyperelliptic claim below genus 2"
        );
        assert_eq!(d.ledger.ic_exponent, None, "no IC model below genus 2");
        assert_eq!(d.ledger.gap_bits, None);
        assert!(
            (d.ledger.rho_exponent - 0.5).abs() < 1e-12,
            "rho priced on E(F_q), n' = 1"
        );
    }

    #[test]
    fn subfield_curve_in_a_quartic_tower_is_priced_on_the_subfield() {
        // E over F_{7^2} seen inside F_{7^4}: n = 4 but n' = 2, so the cover
        // carries E(F_{q^2}) and rho is priced at n'/2 = 1, not 2.
        let f4 = Fp::new_ext(&BigUint::from(7u64), 4).unwrap();
        let f2 = Fp::new_ext(&BigUint::from(7u64), 2).unwrap();
        // An element of F_{7^2} inside F_{7^4}: a root of the same minimal
        // polynomial; take g = t^((q^4-1)/(q^2-1)) · ... simplest: use a
        // generic element and force it into the subfield by x ↦ x^{q^2} + x.
        let t = f4.element(7);
        let sub = f4.add(f4.pow(t, 49), t); // trace to F_{49}: σ²-invariant
        assert_eq!(f4.pow(sub, 49), sub);
        assert!(f2.q_u64().unwrap() == 49);
        let cubic = Poly::from_fe(vec![sub, Fe::ONE, Fe::ZERO, Fe::ONE], &f4);
        let Ok(e) = EllipticInput::from_poly(f4, cubic) else {
            panic!("singular toy cubic; pick another b");
        };
        let d = kummer_descent(&e, 4, 0).unwrap();
        assert_eq!(d.n, 4);
        assert_eq!(d.distinct_conjugates, 2);
        assert!((d.ledger.rho_exponent - 1.0).abs() < 1e-12);
        assert!(d.notes.iter().any(|n| n.contains("n'")));
    }

    #[test]
    fn negative_controls_wrong_curve_and_bad_point() {
        // The verifiers must fail on wrong inputs, not only pass on right ones.
        let e = EllipticInput::new(13, 1, 1, 4).unwrap();
        let other = EllipticInput::new(13, 1, 2, 3).unwrap();
        let l_e = e.l_polynomial(DEFAULT_COUNT_WORK).unwrap();
        let l_other = other.l_polynomial(DEFAULT_COUNT_WORK).unwrap();
        assert_ne!(l_e, l_other, "controls need curves of different order");
        let c = pullback_for_genus(&e, 2, 4096, DEFAULT_COUNT_WORK).unwrap();
        let l_c: Vec<BigInt> = c
            .l_poly_c
            .as_ref()
            .unwrap()
            .iter()
            .map(|s| s.parse().unwrap())
            .collect();
        assert!(zpoly_div_exact(&l_c, &l_e).is_some());
        assert!(
            zpoly_div_exact(&l_c, &l_other).is_none(),
            "L of an unrelated curve must not divide L_C"
        );
        // A point off the curve is rejected by the membership check.
        let f = &e.field;
        let x = f.element(2);
        let y2 = e.cubic.eval(x, f);
        let y = f.sqrt(y2);
        if let Some(y) = y {
            assert!(e.contains(x, y));
            assert!(!e.contains(x, f.add(y, Fe::ONE)));
        }
        // Scholten form: dropping the shared-root structure breaks L_E^3 | L_C'
        // only if the oracle is honest; here check the Kani-Rosen sum catches
        // a corrupted genus.
        let d = kummer_descent(&scholten(7), 3, 0).unwrap();
        let corrupted: u32 = d.quotients.iter().map(|q| q.genus).sum::<u32>() + 1;
        assert_ne!(corrupted, d.genus);
    }

    #[test]
    fn quadratic_descent_genus_is_branch_points_minus_3() {
        // n = 2: m = 2 and g = 1 + (r − 4) = r − 3, Kani–Rosen: 1 + 1 + g(sqf(F F^σ)).
        let mut seen = std::collections::BTreeSet::new();
        for b in 7..60u64 {
            let Ok(e) = EllipticInput::new(7, 2, 2, b) else {
                continue;
            };
            let d = kummer_descent(&e, 2, DEFAULT_COUNT_WORK).unwrap();
            if d.distinct_conjugates < 2 {
                continue;
            }
            assert_eq!(d.magic_number, 2);
            assert_eq!(d.genus, d.branch_points - 3);
            assert!(d.kani_rosen_consistent, "{d:?}");
            assert_eq!(d.res_e_divides, Some(true));
            seen.insert(d.genus);
        }
        assert!(
            seen.contains(&4),
            "generic quadratic descent has genus 4: {seen:?}"
        );
    }

    #[test]
    fn search_reports_both_families() {
        let e = scholten(7);
        let opt = SearchOptions {
            genus_max: 4,
            mode: Mode::All,
            first_only: false,
            shifts: 0,
            mobius: 0,
            isogeny_max_prime: 0,
            isogeny_depth: 0,
            max_work: DEFAULT_COUNT_WORK,
        };
        let r = search(&e, opt).unwrap();
        assert_eq!(r.descents.len(), 1);
        assert_eq!(r.descents[0].genus, 3);
        assert_eq!(
            r.pullbacks.iter().map(|c| c.genus).collect::<Vec<_>>(),
            vec![2, 3, 4]
        );
        assert_eq!(r.first_found_genus, Some(2));
        let r2 = search(
            &e,
            SearchOptions {
                genus_max: 9,
                mode: Mode::Descent,
                first_only: true,
                shifts: 0,
                mobius: 0,
                isogeny_max_prime: 0,
                isogeny_depth: 0,
                max_work: 0,
            },
        )
        .unwrap();
        assert!(r2.pullbacks.is_empty());
        assert_eq!(r2.first_found_genus, Some(3));
    }

    #[test]
    fn descent_degree_guard_and_binary_input_validation() {
        let f = Fp::new_ext(&BigUint::from(5u64), 13).unwrap();
        let cubic = Poly::from_fe(vec![f.element(7), Fe::ONE, Fe::ZERO, Fe::ONE], &f);
        if let Ok(e) = EllipticInput::from_poly(f, cubic) {
            assert!(matches!(kummer_core(&e, 13), Err(HgError::Unsupported(_))));
        }
        assert!(
            binary_ghs_screen(8, &[1, 3, 4], "1", "3").is_err(),
            "no constant term"
        );
        assert!(
            binary_ghs_screen(8, &[0, 1, 3, 8], "1", "3").is_err(),
            "term >= N"
        );
        assert!(
            binary_ghs_screen(8, &[0, 1, 1, 3], "1", "3").is_err(),
            "repeated term"
        );
        assert!(
            binary_ghs_screen(8, &[0, 1, 3, 4], "0xzz", "3").is_err(),
            "bad hex"
        );
        assert!(
            binary_ghs_screen(8, &[0, 1, 3, 4], "1", "").is_err(),
            "empty hex"
        );
    }

    #[test]
    fn binary_screen_toy() {
        // F_{2^8} with z^8 + z^4 + z^3 + z + 1; towers 8 = 2·4 = 4·2 = 8·1.
        let rows = binary_ghs_screen(8, &[0, 1, 3, 4], "0x1", "0x3").unwrap();
        assert_eq!(rows.len(), 3);
        for r in &rows {
            assert_eq!(r.n * r.l, 8);
            assert!(r.magic_number >= 1 && r.magic_number <= r.n);
        }
    }

    #[test]
    fn scholten_descended_l_polynomial_is_l_e_of_t_cubed() {
        // Jac(C) ~ Res_{K/F_q} E for the Scholten curve, so L_{C/F_q}(T) = L_E(T^3),
        // #Jac(C)(F_q) = #E(K), and the lift to K is the Kani–Rosen product.
        for p in [5u64, 7, 11] {
            let e = scholten(p);
            let d = kummer_descent(&e, 3, DEFAULT_COUNT_WORK).unwrap();
            let l_fq = d
                .l_poly_c_over_fq
                .clone()
                .expect("twisted counts within work cap");
            let l_e = d.l_poly_e.clone().unwrap();
            assert_eq!(l_fq.len(), 7, "{p}");
            let mut spread = vec!["0".to_string(); 7];
            spread[0] = l_e[0].clone();
            spread[3] = l_e[1].clone();
            spread[6] = l_e[2].clone();
            assert_eq!(l_fq, spread, "p = {p}");
            assert_eq!(d.res_e_divides_fq, Some(true));
            assert_eq!(d.l_poly_k_consistent, Some(true));
            let counts = d.twisted_counts.clone().unwrap();
            assert_eq!(counts[0], p + 1, "#C(F_q) = #P^1(F_q) + (traceless)");
            assert_eq!(counts[1], p * p + 1);
            assert_eq!(
                d.jac_order_fq.as_deref(),
                Some(e.order(DEFAULT_COUNT_WORK).unwrap().to_string().as_str())
            );
        }
    }

    #[test]
    fn quadratic_descent_l_polynomial_lifts_to_the_kani_rosen_product() {
        // n = 2, genus r − 3: L_{C/F_q} from twisted counts must lift to L_{C'/K}
        // and be divisible by L_E(T^2); negative control: a perturbed conjugate
        // breaks both (the counts then are not a curve's, or lift elsewhere).
        let mut checked = 0;
        for b in 7..40u64 {
            let Ok(e) = EllipticInput::new(7, 2, 2, b) else {
                continue;
            };
            let d = kummer_descent(&e, 2, DEFAULT_COUNT_WORK).unwrap();
            if d.distinct_conjugates < 2 || d.l_poly_c_over_k.is_none() {
                continue;
            }
            assert_eq!(d.l_poly_k_consistent, Some(true), "b = {b}: {d:?}");
            assert_eq!(d.res_e_divides_fq, Some(true), "b = {b}");
            checked += 1;
        }
        assert!(checked >= 5, "{checked}");
        // Negative control: conjugates that are not a Frobenius orbit.
        let e = EllipticInput::new(7, 2, 2, 9).unwrap();
        let core = kummer_core(&e, 2).unwrap();
        let mut bad = core.conjugates.clone();
        bad[1] = e.shifted(e.field.element(3)).cubic;
        let r =
            twisted::descended_l_poly(&e.field, &bad, core.magic_number, 7, 2, core.genus, 1 << 30);
        // The corruption is detected one of two ways, each asserted: the
        // twisted counts of the wrong pair are not those of a genus-g curve
        // (the fixed points of a Φ that is no longer a descent datum), or
        // they are and the lift then differs from L_{C'/K}. A None (budget or
        // field construction) would be an unrelated failure and fails here.
        match r {
            Err(HgError::BadCurve(msg)) => {
                assert!(msg.contains("not those of a curve"), "{msg}");
            }
            Err(e) => panic!("unexpected error {e:?}"),
            Ok(None) => panic!("the count was skipped"),
            Ok(Some(t)) => {
                let d = kummer_descent(&e, 2, DEFAULT_COUNT_WORK).unwrap();
                let lifted = Some(zpoly_strings(&crate::highgenus::zeta::lift_l_poly(
                    &t.l_poly, 2,
                )));
                assert!(d.l_poly_c_over_k.is_some());
                assert_ne!(lifted, d.l_poly_c_over_k);
            }
        }
    }

    #[test]
    fn mobius_search_recovers_the_scholten_x_function() {
        // The short-Weierstrass model of the Scholten form has genus 13; a
        // Möbius change of x-function (here a translation, found as the cocycle
        // fixed by three branch-point identifications) brings it back to 3.
        let e = scholten(7);
        let f = &e.field;
        let third = f.inv(f.reduce_u64(3)).unwrap();
        let s = f.mul(e.cubic.coeff(2), third);
        let sw = e.shifted(f.neg(s));
        assert!(kummer_core(&sw, 3).unwrap().genus > 3);
        let (rows, best, _) = mobius_search(&sw, 3, 1024, DEFAULT_COUNT_WORK).unwrap();
        assert!(rows.iter().any(|r| r.genus == 3), "{rows:?}");
        let best = best.unwrap();
        assert_eq!(best.genus, 3);
        assert!(best.x_function.starts_with("mobius"));
        assert_eq!(best.res_e_divides, Some(true));
        assert_eq!(best.res_e_divides_fq, Some(true));
        // Quartic base models appear too (a root sent to infinity).
        assert!(rows.iter().any(|r| r.base_degree == 4));
        // The search through `search` picks it up inside the genus bound.
        let r = search(
            &sw,
            SearchOptions {
                genus_max: 9,
                mode: Mode::Descent,
                first_only: true,
                shifts: 0,
                mobius: 1024,
                isogeny_max_prime: 0,
                isogeny_depth: 0,
                max_work: 0,
            },
        )
        .unwrap();
        assert_eq!(r.first_found_genus, Some(3));
        assert_eq!(r.mobius_rows.len(), 1);
    }

    #[test]
    fn isogeny_walk_prices_every_neighbour_and_keeps_the_order() {
        // y² = x(x − 1)(x − 3) over F_{7^2}: full rational 2-torsion, three
        // 2-isogenous curves at depth 1; each has #E' = #E and a descent genus.
        // λ = 3 gives λ² − λ + 1 ≡ 0 (mod 7), so j(E) = 0 and the
        // automorphisms of order 3 (F_49 has cube roots of unity) permute the
        // three 2-torsion points: the three 2-isogenous curves are
        // K-isomorphic and the isomorphism-class dedup keeps one row.
        let f = Fp::new_ext(&BigUint::from(7u64), 2).unwrap();
        let c = Poly::from_fe(
            vec![Fe::ZERO, f.element(3), f.neg(f.element(4)), Fe::ONE],
            &f,
        );
        let e = EllipticInput::from_poly(f, c).unwrap();
        let n_e = e.order(DEFAULT_COUNT_WORK).unwrap();
        assert_eq!(velu::j_invariant(&e.cubic, &f), Some(Fe::ZERO));
        let (rows, best) = isogeny_search(&e, 2, 3, 2, 0, DEFAULT_COUNT_WORK).unwrap();
        assert!(!rows.is_empty(), "{rows:?}");
        assert_eq!(
            rows.iter()
                .filter(|r| r.path.len() == 1 && r.path[0].ell == 2)
                .count(),
            1,
            "{rows:?}"
        );
        for r in &rows {
            assert_eq!(
                r.genus,
                r.branch_points.saturating_sub(3).max(1),
                "n = 2: g = r - 3"
            );
        }
        // The same neighbours, directly: every one keeps #E.
        let mut rng = search_rng();
        let nb = velu::neighbours(&e.cubic, &f, &[2, 3], &mut rng).unwrap();
        // Three 2-isogenous curves, one K-isomorphism class.
        assert_eq!(nb.iter().filter(|(s, _)| s.ell == 2).count(), 3);
        let keys: HashSet<_> = nb
            .iter()
            .filter(|(s, _)| s.ell == 2)
            .map(|(_, c)| velu::iso_class_key(c, &f))
            .collect();
        assert_eq!(keys.len(), 1, "{keys:?}");
        assert!(nb.len() >= rows.iter().filter(|r| r.path.len() == 1).count());
        for (_, c) in nb {
            let e2 = EllipticInput::from_poly(f, c).unwrap();
            assert_eq!(e2.order(DEFAULT_COUNT_WORK).unwrap(), n_e);
        }
        if let Some(d) = best {
            assert!(!d.isogeny_path.is_empty());
            assert!(d.genus >= 2);
            assert_eq!(d.res_e_divides, Some(true));
        }
    }

    #[test]
    fn isogeny_and_mobius_together_beat_translations_alone() {
        // y² = x³ + x + 9 over F_{7^3}: every translation gives genus 9, the
        // Möbius candidates of the curve itself give 9, its 2-isogenous
        // neighbour's Weierstrass x gives 9, but a Möbius x-function on a
        // curve two isogeny steps away gives genus 3 (found by the CLI scan
        // recorded in the session log; pinned here as the Phase 2 control).
        let e = EllipticInput::new(7, 3, 1, 9).unwrap();
        let (_, shifted) = shift_search(&e, 3, 400, 0).unwrap();
        assert_eq!(shifted.genus, 9);
        let (_, mob, _) = mobius_search(&e, 3, 2048, 0).unwrap();
        assert_eq!(mob.unwrap().genus, 9);
        let r = search(
            &e,
            SearchOptions {
                genus_max: 60,
                mode: Mode::Descent,
                first_only: true,
                shifts: 0,
                mobius: 2048,
                isogeny_max_prime: 3,
                isogeny_depth: 2,
                max_work: 0,
            },
        )
        .unwrap();
        assert_eq!(r.first_found_genus, Some(3), "{:?}", r.isogeny_rows);
        let d = &r.descents[0];
        assert!(!d.isogeny_path.is_empty());
        assert!(d.x_function.starts_with("mobius"));
        assert_eq!(d.base_degree, 4);
        assert!(d.kani_rosen_consistent);
        // With the L-polynomial checks on: the quartic base model has a
        // nonsquare leading coefficient, so the genus-1 quotients are only
        // E up to the constant; keeping it, L_{C'/K} = L_E^3 and the twisted
        // L_{C/F_q} = L_E(T^3) lifts to it. (This caught the monic-class
        // twist bug.)
        let r = search(
            &e,
            SearchOptions {
                genus_max: 60,
                mode: Mode::Descent,
                first_only: true,
                shifts: 0,
                mobius: 2048,
                isogeny_max_prime: 3,
                isogeny_depth: 2,
                max_work: 100_000_000,
            },
        )
        .unwrap();
        let d = &r.descents[0];
        assert_eq!(d.genus, 3);
        assert_eq!(d.res_e_divides, Some(true), "{:?}", d.l_poly_c_over_k);
        assert_eq!(d.res_e_divides_fq, Some(true));
        assert_eq!(
            d.l_poly_k_consistent,
            Some(true),
            "{:?} vs {:?}",
            d.l_poly_c_over_fq,
            d.l_poly_c_over_k
        );
        assert!(
            d.quotients
                .iter()
                .any(|q| q.rhs.last().is_some_and(|lc| lc != "0x1")),
            "a non-monic quotient model is present"
        );
    }
}
