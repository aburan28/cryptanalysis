//! General smooth plane quartics `F(X, Y, Z) = 0` over `F_q` (genus 3,
//! non-hyperelliptic) with no hyperflex required: `Pic⁰` arithmetic on the
//! canonical model and the index-calculus hooks (places, decomposition and
//! Diem's line relations).
//!
//! ## Group law
//!
//! A port of the canonical `Pic⁰` engine of
//! `experiments/chained-transfer-public-target/beta-rational-lift/quadratic-picard-engine`
//! (odd primes below `2^31`, `u32` arithmetic) to every field of this engine
//! ([`Fp`]: prime fields, `F_{2^k}` and odd `F_{p^k}`, `q < 2^256`).
//! `K` is the canonical class (the line section), `P₀` a rational base point
//! and `D_∞ ~ K − P₀`. A class `x ∈ Pic⁰(C)(F_q)` is stored through
//! `x + D_∞`, of degree 3: by Riemann–Roch it has `h⁰ = 1` (a unique
//! effective divisor `D`, not collinear) or `h⁰ = 2` (`x + D_∞ = K − P` for
//! a unique rational point `P`). The canonical forms are [`QClass::Typ`],
//! the reduced row-echelon basis of the conics through `D`, and
//! [`QClass::Exc`], the normalised point `P`; zero is `Exc(P₀)`. Divisors
//! are carried by generating spaces of forms in `R = F_q[X,Y,Z]/(F)`: sums
//! are products of generating spaces and residuals ideal quotients, so every
//! step is `F_q`-linear algebra. Addition reduces the degree-6 divisor
//! `D_x + D_y` through the cubics through it and `P₀`; negation takes the
//! conic through `D_x + 2P₀`.
//!
//! ## Coordinates and places
//!
//! The curve is first moved by a projective change of coordinates so that
//! the line `Z = 0` carries no rational point of `C` ([`QuarticCurve::new`]
//! keeps the input coordinates when that line already qualifies). Then
//! `(0:1:0) ∉ C`, every rational point is affine, and places are keyed as in
//! the other engines by `(π(x), y mod π)` in the chart `Z = 1`. The class of
//! a place `P` of degree `d` is `[P − d·P₀]`.
//!
//! ## Relations
//!
//! With `κ = [4P₀ − K]`, carried as a pseudo-place of the factor base with
//! the key `(0, 0)`:
//!
//! - a walk point `Typ(D)` is `Σ [P_i − P₀] + κ` over the places of `D`; an
//!   exceptional class `Exc(P) = [P₀ − P]` is `Σ_{P' ∈ B} [P' − P₀] + κ`,
//!   `B` the residual pair of the line through `P` and `P₀`;
//! - a line `y = ax + b` meets `C` in four affine points (its point at
//!   infinity is rational, hence not on `C`), so `Σ [P_i − P₀] + κ = 0`:
//!   Diem's relation, with residual degree `2 = g − 1` once two places are
//!   prescribed;
//! - a vertical `π(x)` with four places above it: `Σ [P − d·P₀] + d·κ = 0`.
//!
//! Everything here measures and verifies; no speed claim. `[pcc:unverified]`.

use std::cell::Cell;

use rand::RngCore;

use super::ext::{ExtPoly, Fq};
use super::fp::{Fe, Fp};
use super::ic::{check_enumeration, IndexCalculusCurve, Place, PlaceKey};
use super::poly::Poly;
use super::{HgError, JacobianGroup};

/// A projective point of `P²(F_q)`, first nonzero coordinate 1.
pub type Pt = [Fe; 3];

/// Highest degree of the coordinate-ring tables.
const MAXD: usize = 8;

/// Monomials `X^a Y^b Z^c` of degree `n`, `a` then `b` descending.
pub fn mons_of_degree(n: usize) -> Vec<(u8, u8, u8)> {
    let mut v = Vec::new();
    for a in (0..=n).rev() {
        for b in (0..=n - a).rev() {
            v.push((a as u8, b as u8, (n - a - b) as u8));
        }
    }
    v
}

/// Position of `X^a Y^b Z^{n−a−b}` in [`mons_of_degree`]`(n)`.
fn mon_index(n: usize, a: usize, b: usize) -> usize {
    (n - a) * (n - a + 1) / 2 + (n - a - b)
}

/// The key of the pseudo-place `κ = [4P₀ − K]`.
pub fn kappa_key() -> PlaceKey {
    PlaceKey {
        pi: Poly::zero(),
        r: Poly::zero(),
    }
}

/// A class of `Pic⁰(C)(F_q)` in canonical form.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub enum QClass {
    /// `h⁰ = 2`: the class `x` with `x + D_∞ = K − P`, `P` normalised.
    Exc(Pt),
    /// `h⁰ = 1`: reduced echelon basis of the conics through the unique
    /// effective degree-3 divisor in `x + D_∞`.
    Typ(Box<[[Fe; 6]; 3]>),
}

/// Forms of degree `k` (vectors of `R_k`) whose common zero scheme on `C`
/// is a divisor; not necessarily all of them.
#[derive(Clone, Debug)]
pub struct Gen {
    pub k: usize,
    pub rows: Vec<Vec<Fe>>,
}

/// Echelon data of a subspace `W ⊂ R_n`, for reducing vectors modulo `W`.
#[derive(Clone, Debug)]
struct Quot {
    rows: Vec<Vec<Fe>>,
    free_rank: Vec<Option<usize>>,
    red: Vec<Vec<Fe>>,
    qdim: usize,
}

/// A smooth plane quartic with a rational base point.
#[derive(Clone, Debug)]
pub struct QuarticCurve {
    pub field: Fp,
    /// The input `F`, coefficients in the order of [`mons_of_degree`]`(4)`.
    pub input: [Fe; 15],
    /// `F` in the working coordinates.
    pub f: [Fe; 15],
    /// Input coordinates `= M · working coordinates` (`M` row by row).
    pub to_input: [[Fe; 3]; 3],
    mons: Vec<Vec<(u8, u8, u8)>>,
    dim: Vec<usize>,
    std_mon: Vec<Vec<usize>>,
    nf: Vec<Vec<Vec<(usize, Fe)>>>,
    prod: Vec<Vec<Vec<usize>>>,
    /// The base point (working coordinates).
    pub p0: Pt,
    p0_vals: Vec<Vec<Fe>>,
    lines_p0: Gen,
    cons2p0: Gen,
    /// `F(x, y, 1) = Σ_j fy[j](x) y^j` (`deg_y = 4`).
    fy: Vec<Poly>,
    /// `F(x, 0, 1)`.
    rhs0: Poly,
    kappa: QClass,
    neg_kappa: QClass,
    neg_two_kappa: QClass,
    ops: Cell<u64>,
}

// ── Forms without a curve ────────────────────────────────────────────────

/// Reduced row echelon form in place; returns the pivot columns.
fn rref(k: &Fp, rows: &mut Vec<Vec<Fe>>, ncols: usize) -> Vec<usize> {
    let mut piv = Vec::new();
    let mut r = 0;
    for col in 0..ncols {
        if r == rows.len() {
            break;
        }
        let Some(p) = (r..rows.len()).find(|&i| !rows[i][col].is_zero()) else {
            continue;
        };
        rows.swap(r, p);
        if !rows[r][col].is_one() {
            let iv = k.inv(rows[r][col]).expect("nonzero pivot");
            rows[r][col] = Fe::ONE;
            for c in col + 1..ncols {
                if !rows[r][c].is_zero() {
                    rows[r][c] = k.mul(rows[r][c], iv);
                }
            }
        }
        let prow = rows[r].clone();
        for i in 0..rows.len() {
            if i == r {
                continue;
            }
            let fct = rows[i][col];
            if fct.is_zero() {
                continue;
            }
            rows[i][col] = Fe::ZERO;
            for c in col + 1..ncols {
                if !prow[c].is_zero() {
                    let t = k.mul(fct, prow[c]);
                    rows[i][c] = k.sub(rows[i][c], t);
                }
            }
        }
        piv.push(col);
        r += 1;
    }
    rows.truncate(r);
    piv
}

/// Basis of `{x : A x = 0}` for the equation rows `eqs` (length `n` each).
fn nullspace(k: &Fp, mut eqs: Vec<Vec<Fe>>, n: usize) -> Vec<Vec<Fe>> {
    let piv = rref(k, &mut eqs, n);
    let mut is_piv = vec![false; n];
    for &p in &piv {
        is_piv[p] = true;
    }
    let mut out = Vec::new();
    for f in 0..n {
        if is_piv[f] {
            continue;
        }
        let mut x = vec![Fe::ZERO; n];
        x[f] = Fe::ONE;
        for (r, &p) in piv.iter().enumerate() {
            x[p] = k.neg(eqs[r][f]);
        }
        out.push(x);
    }
    out
}

/// Product of two ternary forms (dense, no reduction modulo `F`).
fn tern_mul(k: &Fp, a: &[Fe], da: usize, b: &[Fe], db: usize) -> Vec<Fe> {
    let ma = mons_of_degree(da);
    let mb = mons_of_degree(db);
    let n = da + db;
    let mut out = vec![Fe::ZERO; (n + 1) * (n + 2) / 2];
    for (i, &x) in a.iter().enumerate() {
        if x.is_zero() {
            continue;
        }
        for (j, &y) in b.iter().enumerate() {
            if y.is_zero() {
                continue;
            }
            let (p, q) = (ma[i], mb[j]);
            let idx = mon_index(n, (p.0 + q.0) as usize, (p.1 + q.1) as usize);
            out[idx] = k.add(out[idx], k.mul(x, y));
        }
    }
    out
}

/// The partial derivative of a degree-`n` form in variable `v`.
fn tern_derivative(k: &Fp, f: &[Fe], n: usize, v: usize) -> Vec<Fe> {
    let ms = mons_of_degree(n);
    let mut out = vec![Fe::ZERO; n * (n + 1) / 2];
    for (i, &c) in f.iter().enumerate() {
        let m = [ms[i].0 as usize, ms[i].1 as usize, ms[i].2 as usize];
        if c.is_zero() || m[v] == 0 {
            continue;
        }
        let mut e = m;
        e[v] -= 1;
        let idx = mon_index(n - 1, e[0], e[1]);
        out[idx] = k.add(out[idx], k.mul(c, k.reduce_u64(m[v] as u64)));
    }
    out
}

/// `F(p)` for a ternary form of degree `n`.
fn tern_eval(k: &Fp, f: &[Fe], n: usize, p: &Pt) -> Fe {
    let ms = mons_of_degree(n);
    let mut s = Fe::ZERO;
    for (i, &c) in f.iter().enumerate() {
        if c.is_zero() {
            continue;
        }
        let (a, b, cc) = ms[i];
        let t = k.mul(
            k.mul(k.pow(p[0], a as u64), k.pow(p[1], b as u64)),
            k.pow(p[2], cc as u64),
        );
        s = k.add(s, k.mul(c, t));
    }
    s
}

/// `F(s·A + B)` as a polynomial in `s` (degree `≤ n`).
fn tern_restrict(k: &Fp, f: &[Fe], n: usize, a: &Pt, b: &Pt) -> Poly {
    let ms = mons_of_degree(n);
    let lin: Vec<Poly> = (0..3).map(|i| Poly::from_fe(vec![b[i], a[i]], k)).collect();
    let mut out = Poly::zero();
    for (i, &c) in f.iter().enumerate() {
        if c.is_zero() {
            continue;
        }
        let e = [ms[i].0, ms[i].1, ms[i].2];
        let mut t = Poly::constant(c);
        for v in 0..3 {
            for _ in 0..e[v] {
                t = t.mul(&lin[v], k);
            }
        }
        out = out.add(&t, k);
    }
    out
}

/// `F(M·(X', Y', Z'))`: the quartic in new coordinates, `M` row by row.
fn tern_substitute(k: &Fp, f: &[Fe; 15], m: &[[Fe; 3]; 3]) -> [Fe; 15] {
    let out = tern_substitute_n(k, f, 4, m);
    let mut a = [Fe::ZERO; 15];
    a.copy_from_slice(&out);
    a
}

/// A form `f` of degree `n` in new coordinates: `f(M·(X', Y', Z'))`.
fn tern_substitute_n(k: &Fp, f: &[Fe], n: usize, m: &[[Fe; 3]; 3]) -> Vec<Fe> {
    let ms = mons_of_degree(n);
    // Linear forms X_i = Σ_j m[i][j] X'_j in the basis X', Y', Z'.
    let lin: Vec<Vec<Fe>> = (0..3).map(|i| m[i].to_vec()).collect();
    let mut out = vec![Fe::ZERO; ms.len()];
    for (i, &c) in f.iter().enumerate() {
        if c.is_zero() {
            continue;
        }
        let e = [ms[i].0, ms[i].1, ms[i].2];
        let mut t = vec![c];
        let mut deg = 0usize;
        for v in 0..3 {
            for _ in 0..e[v] {
                t = tern_mul(k, &t, deg, &lin[v], 1);
                deg += 1;
            }
        }
        for (j, &x) in t.iter().enumerate() {
            out[j] = k.add(out[j], x);
        }
    }
    out
}

/// `M · p`.
fn mat_vec(k: &Fp, m: &[[Fe; 3]; 3], p: &Pt) -> Pt {
    std::array::from_fn(|i| {
        k.add(
            k.add(k.mul(m[i][0], p[0]), k.mul(m[i][1], p[1])),
            k.mul(m[i][2], p[2]),
        )
    })
}

/// The inverse of an invertible `3 × 3` matrix (adjugate over the determinant).
fn inv3(k: &Fp, m: &[[Fe; 3]; 3]) -> [[Fe; 3]; 3] {
    let c = |i: usize, j: usize| -> Fe {
        // Cofactor of entry (i, j).
        let (r0, r1) = ((i + 1) % 3, (i + 2) % 3);
        let (c0, c1) = ((j + 1) % 3, (j + 2) % 3);
        k.sub(k.mul(m[r0][c0], m[r1][c1]), k.mul(m[r0][c1], m[r1][c0]))
    };
    let det = (0..3).fold(Fe::ZERO, |acc, j| k.add(acc, k.mul(m[0][j], c(0, j))));
    let id = k.inv(det).expect("invertible coordinate change");
    std::array::from_fn(|i| std::array::from_fn(|j| k.mul(c(j, i), id)))
}

/// Is the quartic smooth over `F̄_q`? Exact certificate valid in every
/// characteristic: `C` is smooth iff `F, F_X, F_Y, F_Z` have no common
/// projective zero, iff the ideal they generate contains all forms of
/// degree 10 (three general members of its degree-4 part are then a regular
/// sequence of quartics, whose ideal contains `S_10`; a common zero keeps
/// every degree short of full rank).
pub fn smooth_quartic(k: &Fp, f: &[Fe; 15]) -> bool {
    if f.iter().all(|c| c.is_zero()) {
        return false;
    }
    let n = 10usize;
    let ncols = (n + 1) * (n + 2) / 2;
    let mut rows: Vec<Vec<Fe>> = Vec::new();
    for m in mons_of_degree(6) {
        let mut e = vec![Fe::ZERO; 28];
        e[mon_index(6, m.0 as usize, m.1 as usize)] = Fe::ONE;
        rows.push(tern_mul(k, f, 4, &e, 6));
    }
    for v in 0..3 {
        let d = tern_derivative(k, f, 4, v);
        for m in mons_of_degree(7) {
            let mut e = vec![Fe::ZERO; 36];
            e[mon_index(7, m.0 as usize, m.1 as usize)] = Fe::ONE;
            rows.push(tern_mul(k, &d, 3, &e, 7));
        }
    }
    rref(k, &mut rows, ncols).len() == ncols
}

/// Coefficients `c_0..c_14` in the order of [`mons_of_degree`]`(4)`
/// (`X⁴, X³Y, X³Z, X²Y², X²YZ, X²Z², XY³, XY²Z, XYZ², XZ³, Y⁴, Y³Z, Y²Z², YZ³,
/// Z⁴`), comma-separated.
pub fn parse_coefficients(text: &str) -> Option<Vec<Fe>> {
    let v: Vec<Fe> = text
        .split(',')
        .map(|s| Fe::parse(s.trim()))
        .collect::<Option<Vec<_>>>()?;
    (v.len() == 15).then_some(v)
}

fn mix64(mut h: u64) -> u64 {
    h ^= h >> 33;
    h = h.wrapping_mul(0xff51_afd7_ed55_8ccd);
    h ^= h >> 33;
    h = h.wrapping_mul(0xc4ce_b9fe_1a85_ec53);
    h ^= h >> 33;
    h
}

fn hash_fes<'a>(seed: u64, it: impl Iterator<Item = &'a Fe>) -> u64 {
    let mut h = seed;
    for c in it {
        for &limb in &c.0 {
            h = mix64(h ^ limb);
        }
    }
    h
}

impl QuarticCurve {
    // ── Construction ────────────────────────────────────────────────────

    /// A smooth quartic `F` (coefficients in [`mons_of_degree`]`(4)` order,
    /// reduced into the field) with a working model whose line `Z = 0`
    /// carries no rational point, and a rational base point. Fails when `F`
    /// is singular, when every line meets `C` in a rational point (very small
    /// fields) or when no rational point is found.
    pub fn new(field: Fp, f: &[Fe], rng: &mut impl RngCore) -> Result<Self, HgError> {
        Self::new_free_over(field, f, 1, rng)
    }

    /// [`Self::new`] with the line `Z = 0` free of points over `F_{q^n}`
    /// (for a curve that is base-changed to `F_{q^n}` later).
    pub fn new_free_over(
        field: Fp,
        f: &[Fe],
        n: u32,
        rng: &mut impl RngCore,
    ) -> Result<Self, HgError> {
        let k = field;
        if f.len() != 15 {
            return Err(HgError::BadCurve("a plane quartic has 15 coefficients"));
        }
        let mut input = [Fe::ZERO; 15];
        for (i, &c) in f.iter().enumerate() {
            input[i] = k.canon(c);
        }
        if !smooth_quartic(&k, &input) {
            return Err(HgError::BadCurve("the quartic is singular (or zero)"));
        }
        let m = Self::free_line(&k, &input, n, rng).ok_or(HgError::Unsupported(
            "no line of the field misses the quartic's points over the field (or its extension)",
        ))?;
        let work = tern_substitute(&k, &input, &m);
        let mut c = Self::tables(k, input, work, m);
        let p0 = c.find_rational_point(rng).ok_or(HgError::Unsupported(
            "no rational point found on the quartic",
        ))?;
        c.p0 = c.normalize_point(p0);
        c.setup_base_point();
        c.setup_kappa();
        Ok(c)
    }

    /// A random smooth quartic over `field` (redrawn until [`Self::new`]
    /// accepts it).
    pub fn random(field: Fp, rng: &mut impl RngCore) -> Result<Self, HgError> {
        Self::random_free_over(field, 1, rng)
    }

    /// [`Self::random`] with [`Self::new_free_over`].
    pub fn random_free_over(field: Fp, n: u32, rng: &mut impl RngCore) -> Result<Self, HgError> {
        for _ in 0..256 {
            let f: Vec<Fe> = (0..15).map(|_| field.random(rng)).collect();
            if let Ok(c) = Self::new_free_over(field, &f, n, rng) {
                return Ok(c);
            }
        }
        Err(HgError::Exhausted("no usable random quartic in 256 draws"))
    }

    /// The same curve over `F_{p^n}` (`self` over a prime field `F_p`):
    /// coefficients, coordinate change and base point embedded, so the
    /// `p`-power Frobenius acts on classes coefficientwise. Needs the line
    /// `Z = 0` free over `F_{p^n}` ([`Self::new_free_over`] with this `n`).
    pub fn base_change(&self, big: Fp, rng: &mut impl RngCore) -> Result<Self, HgError> {
        if !self.field.is_prime_field() || big.p() != self.field.p() {
            return Err(HgError::Unsupported("base change from F_p to F_{p^n} only"));
        }
        let emb = |x: Fe| big.reduce_big(&x.to_biguint());
        let input: [Fe; 15] = std::array::from_fn(|i| emb(self.input[i]));
        let f: [Fe; 15] = std::array::from_fn(|i| emb(self.f[i]));
        let m: [[Fe; 3]; 3] =
            std::array::from_fn(|i| std::array::from_fn(|j| emb(self.to_input[i][j])));
        let a: Pt = [m[0][0], m[1][0], m[2][0]];
        let b: Pt = [m[0][1], m[1][1], m[2][1]];
        if tern_eval(&big, &input, 4, &a).is_zero()
            || !tern_restrict(&big, &input, 4, &a, &b)
                .roots(&big)
                .is_empty()
        {
            return Err(HgError::Unsupported(
                "the line Z = 0 meets the quartic over the extension",
            ));
        }
        let _ = rng;
        let mut c = Self::tables(big, input, f, m);
        c.p0 = [emb(self.p0[0]), emb(self.p0[1]), emb(self.p0[2])];
        c.setup_base_point();
        c.setup_kappa();
        Ok(c)
    }

    /// `M` (input = `M` · working) whose line `Z' = 0` carries no rational
    /// point of `C`: the identity when `Z = 0` already qualifies, else a
    /// line found by search (exhaustive over small fields).
    fn free_line(k: &Fp, f: &[Fe; 15], n: u32, rng: &mut impl RngCore) -> Option<[[Fe; 3]; 3]> {
        let one = Fe::ONE;
        let zero = Fe::ZERO;
        let unit = |i: usize| -> Pt {
            let mut p = [zero; 3];
            p[i] = one;
            p
        };
        // A line through A and B is free when F(A) ≠ 0 and F(sA + B) has no
        // root in F_q.
        let free = |a: &Pt, b: &Pt| -> bool {
            if tern_eval(k, f, 4, a).is_zero() {
                return false;
            }
            let g = tern_restrict(k, f, 4, a, b);
            if n == 1 {
                return g.roots(k).is_empty();
            }
            // No irreducible factor of a degree dividing n.
            g.monic(k)
                .squarefree_decomposition(k)
                .iter()
                .flat_map(|(h, _)| h.distinct_degree_factorization(k))
                .all(|(d, h)| h.degree().unwrap_or(0) == 0 || !n.is_multiple_of(d as u32))
        };
        let build = |a: Pt, b: Pt, c: Pt| -> [[Fe; 3]; 3] {
            // Columns A, B, C.
            [[a[0], b[0], c[0]], [a[1], b[1], c[1]], [a[2], b[2], c[2]]]
        };
        if free(&unit(0), &unit(1)) {
            return Some(build(unit(0), unit(1), unit(2)));
        }
        // Lines l·X = 0; a basis of {X : l·X = 0} and a complement.
        let try_line = |l: [Fe; 3]| -> Option<[[Fe; 3]; 3]> {
            let ns = nullspace(k, vec![l.to_vec()], 3);
            if ns.len() != 2 {
                return None;
            }
            let a = [ns[0][0], ns[0][1], ns[0][2]];
            let b = [ns[1][0], ns[1][1], ns[1][2]];
            let c = (0..3).map(unit).find(|u| {
                let s = k.add(
                    k.add(k.mul(l[0], u[0]), k.mul(l[1], u[1])),
                    k.mul(l[2], u[2]),
                );
                !s.is_zero()
            })?;
            for (x, y) in [(a, b), (b, a)] {
                if free(&x, &y) {
                    return Some(build(x, y, c));
                }
            }
            None
        };
        if let Some(q) = k.q_u64().filter(|&q| q <= 64) {
            for i in 0..q {
                for j in 0..q {
                    for l in [[one, k.element(i), k.element(j)], [zero, one, k.element(i)]] {
                        if let Some(m) = try_line(l) {
                            return Some(m);
                        }
                    }
                }
            }
            return try_line([zero, zero, one]);
        }
        for _ in 0..512 {
            let l = [k.random(rng), k.random(rng), k.random(rng)];
            if l.iter().all(|c| c.is_zero()) {
                continue;
            }
            if let Some(m) = try_line(l) {
                return Some(m);
            }
        }
        None
    }

    /// Coordinate-ring tables for the working quartic `f` (no base point).
    fn tables(field: Fp, input: [Fe; 15], f: [Fe; 15], m: [[Fe; 3]; 3]) -> Self {
        let k = field;
        let mons: Vec<Vec<(u8, u8, u8)>> = (0..=MAXD).map(mons_of_degree).collect();
        let m4 = &mons[4];
        let lead_i = (0..15).find(|&i| !f[i].is_zero()).expect("F ≠ 0");
        let lead = m4[lead_i];
        let ilc = k.inv(f[lead_i]).expect("nonzero");
        let mut dim = vec![0usize; MAXD + 1];
        let mut std_mon: Vec<Vec<usize>> = vec![vec![]; MAXD + 1];
        let mut nf: Vec<Vec<Vec<(usize, Fe)>>> = vec![vec![]; MAXD + 1];
        for n in 0..=MAXD {
            let ms = &mons[n];
            let is_std =
                |mm: &(u8, u8, u8)| !(n >= 4 && mm.0 >= lead.0 && mm.1 >= lead.1 && mm.2 >= lead.2);
            let mut pos = vec![usize::MAX; ms.len()];
            for (i, mm) in ms.iter().enumerate() {
                if is_std(mm) {
                    pos[i] = std_mon[n].len();
                    std_mon[n].push(i);
                }
            }
            dim[n] = std_mon[n].len();
            let mut tab: Vec<Vec<(usize, Fe)>> = vec![vec![]; ms.len()];
            for i in (0..ms.len()).rev() {
                let mm = ms[i];
                if is_std(&mm) {
                    tab[i] = vec![(pos[i], Fe::ONE)];
                } else {
                    let t = (mm.0 - lead.0, mm.1 - lead.1);
                    let mut acc = vec![Fe::ZERO; dim[n]];
                    for (fi, &fm) in m4.iter().enumerate() {
                        if fi == lead_i || f[fi].is_zero() {
                            continue;
                        }
                        let mi = mon_index(n, (fm.0 + t.0) as usize, (fm.1 + t.1) as usize);
                        debug_assert!(mi > i);
                        let coef = k.mul(k.neg(f[fi]), ilc);
                        for &(p, cf) in &tab[mi] {
                            acc[p] = k.add(acc[p], k.mul(coef, cf));
                        }
                    }
                    tab[i] = acc
                        .iter()
                        .enumerate()
                        .filter(|(_, c)| !c.is_zero())
                        .map(|(p, &c)| (p, c))
                        .collect();
                }
            }
            nf[n] = tab;
        }
        let mut prod: Vec<Vec<Vec<usize>>> = vec![vec![vec![]; MAXD + 1]; MAXD + 1];
        for i in 0..=MAXD {
            for j in 0..=MAXD - i {
                let n = i + j;
                let mut t = Vec::with_capacity(dim[i] * dim[j]);
                for &xi in &std_mon[i] {
                    let a = mons[i][xi];
                    for &yj in &std_mon[j] {
                        let b = mons[j][yj];
                        t.push(mon_index(n, (a.0 + b.0) as usize, (a.1 + b.1) as usize));
                    }
                }
                prod[i][j] = t;
            }
        }
        // F(x, y, 1) by powers of y.
        let mut fy = vec![Poly::zero(); 5];
        for (i, &(a, b, _c)) in m4.iter().enumerate() {
            if f[i].is_zero() {
                continue;
            }
            let t = Poly::monomial(a as usize, f[i]);
            fy[b as usize] = fy[b as usize].add(&t, &k);
        }
        let rhs0 = fy[0].clone();
        QuarticCurve {
            field: k,
            input,
            f,
            to_input: m,
            mons,
            dim,
            std_mon,
            nf,
            prod,
            p0: [Fe::ZERO; 3],
            p0_vals: vec![],
            lines_p0: Gen { k: 1, rows: vec![] },
            cons2p0: Gen { k: 2, rows: vec![] },
            fy,
            rhs0,
            kappa: QClass::Exc([Fe::ZERO; 3]),
            neg_kappa: QClass::Exc([Fe::ZERO; 3]),
            neg_two_kappa: QClass::Exc([Fe::ZERO; 3]),
            ops: Cell::new(0),
        }
    }

    /// A rational point (affine: none lies on `Z = 0`). Small fields: the
    /// first by `x` then `y`; otherwise random `x`.
    fn find_rational_point(&self, rng: &mut impl RngCore) -> Option<Pt> {
        let k = &self.field;
        let at = |x: Fe| -> Option<Pt> {
            let g = Poly::from_fe(self.fy.iter().map(|c| c.eval(x, k)).collect(), k);
            let mut roots = g.roots(k);
            roots.sort();
            roots.first().map(|&y| [x, y, Fe::ONE])
        };
        if let Some(q) = k.q_u64().filter(|&q| q <= 1 << 16) {
            return (0..q).find_map(|i| at(k.element(i)));
        }
        (0..4096).find_map(|_| at(k.random(rng)))
    }

    // ── Coordinate ring ─────────────────────────────────────────────────

    /// `F` at a point of the working model.
    pub fn eval_f(&self, p: &Pt) -> Fe {
        tern_eval(&self.field, &self.f, 4, p)
    }

    /// Normalise a projective point (first nonzero coordinate 1).
    pub fn normalize_point(&self, p: Pt) -> Pt {
        let k = &self.field;
        let Some(i) = (0..3).find(|&i| !p[i].is_zero()) else {
            return [Fe::ZERO; 3];
        };
        let iv = k.inv(p[i]).expect("nonzero");
        [k.mul(p[0], iv), k.mul(p[1], iv), k.mul(p[2], iv)]
    }

    /// The standard monomials of `R_n` evaluated at `p`.
    fn std_values(&self, n: usize, p: &Pt) -> Vec<Fe> {
        let k = &self.field;
        self.std_mon[n]
            .iter()
            .map(|&mi| {
                let (a, b, c) = self.mons[n][mi];
                k.mul(
                    k.mul(k.pow(p[0], a as u64), k.pow(p[1], b as u64)),
                    k.pow(p[2], c as u64),
                )
            })
            .collect()
    }

    /// A dense form of `S_n` (in [`mons_of_degree`] order) as a vector of `R_n`.
    fn to_r(&self, n: usize, s: &[Fe]) -> Vec<Fe> {
        let k = &self.field;
        let mut out = vec![Fe::ZERO; self.dim[n]];
        for (i, &c) in s.iter().enumerate() {
            if c.is_zero() {
                continue;
            }
            for &(p, cf) in &self.nf[n][i] {
                out[p] = k.add(out[p], k.mul(c, cf));
            }
        }
        out
    }

    fn quot_from(&self, mut rows: Vec<Vec<Fe>>, n: usize) -> Quot {
        let k = &self.field;
        let piv = rref(k, &mut rows, n);
        let mut free_rank = vec![None; n];
        let mut free = Vec::new();
        let mut is_piv = vec![false; n];
        for &p in &piv {
            is_piv[p] = true;
        }
        for i in 0..n {
            if !is_piv[i] {
                free_rank[i] = Some(free.len());
                free.push(i);
            }
        }
        let mut red = vec![vec![]; n];
        for (r, &p) in piv.iter().enumerate() {
            red[p] = free.iter().map(|&f| k.neg(rows[r][f])).collect();
        }
        Quot {
            rows,
            free_rank,
            red,
            qdim: free.len(),
        }
    }

    fn quot_apply(&self, qt: &Quot, v: &[Fe]) -> Vec<Fe> {
        let k = &self.field;
        let mut out = vec![Fe::ZERO; qt.qdim];
        for (i, &vi) in v.iter().enumerate() {
            if vi.is_zero() {
                continue;
            }
            if let Some(j) = qt.free_rank[i] {
                out[j] = k.add(out[j], vi);
            } else {
                for (j, &rj) in qt.red[i].iter().enumerate() {
                    if !rj.is_zero() {
                        out[j] = k.add(out[j], k.mul(vi, rj));
                    }
                }
            }
        }
        out
    }

    fn quot_apply_sparse(&self, qt: &Quot, v: &[(usize, Fe)]) -> Vec<Fe> {
        let k = &self.field;
        let mut out = vec![Fe::ZERO; qt.qdim];
        for &(i, vi) in v {
            if let Some(j) = qt.free_rank[i] {
                out[j] = k.add(out[j], vi);
            } else {
                for (j, &rj) in qt.red[i].iter().enumerate() {
                    if !rj.is_zero() {
                        out[j] = k.add(out[j], k.mul(vi, rj));
                    }
                }
            }
        }
        out
    }

    /// Product in the coordinate ring: `a ∈ R_i`, `b ∈ R_j` → `R_{i+j}`.
    pub fn mul_forms(&self, i: usize, a: &[Fe], j: usize, b: &[Fe]) -> Vec<Fe> {
        let k = &self.field;
        let n = i + j;
        let mut res = vec![Fe::ZERO; self.dim[n]];
        let pt = &self.prod[i][j];
        let dj = self.dim[j];
        for (x, &ax) in a.iter().enumerate() {
            if ax.is_zero() {
                continue;
            }
            for (y, &by) in b.iter().enumerate() {
                if by.is_zero() {
                    continue;
                }
                let t = k.mul(ax, by);
                for &(pos, cf) in &self.nf[n][pt[x * dj + y]] {
                    res[pos] = k.add(res[pos], k.mul(t, cf));
                }
            }
        }
        res
    }

    fn unit(&self, n: usize, i: usize) -> Vec<Fe> {
        let mut v = vec![Fe::ZERO; self.dim[n]];
        v[i] = Fe::ONE;
        v
    }

    /// `e ∈ R_m` with `e·x ∈ W` for every `x ∈ R_{k−m}`, where `W` is all of
    /// `H⁰(kK − Z)` with `deg(kK − Z) ≥ 6`: equivalently `div(e) ≥ Z`.
    fn forms_through(&self, w: &Quot, k: usize, m: usize) -> Vec<Vec<Fe>> {
        let t = k - m;
        let nm = self.dim[m];
        let nt = self.dim[t];
        let qd = w.qdim;
        let pt = &self.prod[m][t];
        let mut eqs = vec![vec![Fe::ZERO; nm]; nt * qd];
        for j in 0..nm {
            for s in 0..nt {
                let img = self.quot_apply_sparse(w, &self.nf[k][pt[j * nt + s]]);
                for (r, &v) in img.iter().enumerate() {
                    eqs[s * qd + r][j] = v;
                }
            }
        }
        nullspace(&self.field, eqs, nm)
    }

    /// `e ∈ R_m` with `e·v ∈ c·R_{m+vk−cn}` for every `v` in `vs` (which
    /// generate the ideal of `Z`): `div(e) ≥ div(c) − Z`.
    fn colon(&self, c: &[Fe], cn: usize, vs: &[Vec<Fe>], vk: usize, m: usize) -> Vec<Vec<Fe>> {
        let n = m + vk;
        let t = n - cn;
        let crows: Vec<Vec<Fe>> = (0..self.dim[t])
            .map(|i| self.mul_forms(cn, c, t, &self.unit(t, i)))
            .collect();
        let qt = self.quot_from(crows, self.dim[n]);
        assert_eq!(
            qt.rows.len(),
            self.dim[t],
            "multiplication by c not injective"
        );
        let nm = self.dim[m];
        let qd = qt.qdim;
        let mut eqs = vec![vec![Fe::ZERO; nm]; vs.len() * qd];
        for j in 0..nm {
            let uj = self.unit(m, j);
            for (s, v) in vs.iter().enumerate() {
                let prod = self.mul_forms(m, &uj, vk, v);
                let img = self.quot_apply(&qt, &prod);
                for (r, &val) in img.iter().enumerate() {
                    eqs[s * qd + r][j] = val;
                }
            }
        }
        nullspace(&self.field, eqs, nm)
    }

    /// Solve `Σ_j x_j cols[j] = rhs[s]` for each `s`; `None` unless unique.
    fn solve_multi(&self, cols: &[Vec<Fe>], rhs: &[Vec<Fe>]) -> Option<Vec<Vec<Fe>>> {
        let u = cols.len();
        let nr = cols[0].len();
        let width = u + rhs.len();
        let mut rows = vec![vec![Fe::ZERO; width]; nr];
        for r in 0..nr {
            for (j, c) in cols.iter().enumerate() {
                rows[r][j] = c[r];
            }
            for (s, b) in rhs.iter().enumerate() {
                rows[r][u + s] = b[r];
            }
        }
        let piv = rref(&self.field, &mut rows, width);
        if piv.iter().any(|&p| p >= u) || piv.len() != u {
            return None;
        }
        let mut out = vec![vec![Fe::ZERO; u]; rhs.len()];
        for (r, &p) in piv.iter().enumerate() {
            for s in 0..rhs.len() {
                out[s][p] = rows[r][u + s];
            }
        }
        Some(out)
    }

    /// Product of two generating spaces (generates the ideal of `Z_a + Z_b`).
    pub fn gen_mul(&self, a: &Gen, b: &Gen) -> Gen {
        let k = a.k + b.k;
        let mut rows = Vec::with_capacity(a.rows.len() * b.rows.len());
        for x in &a.rows {
            for y in &b.rows {
                rows.push(self.mul_forms(a.k, x, b.k, y));
            }
        }
        let n = self.dim[k];
        rref(&self.field, &mut rows, n);
        Gen { k, rows }
    }

    fn all_lines(&self) -> Gen {
        Gen {
            k: 1,
            rows: (0..3).map(|i| self.unit(1, i)).collect(),
        }
    }

    /// Lift a generating space of a divisor of degree `dz` to the lowest
    /// degree `k` where it spans all of `H⁰(kK − Z)` with `4k − dz ≥ 6`.
    fn complete(&self, g: Gen, dz: usize) -> (usize, Quot) {
        let mut g = g;
        loop {
            let k = g.k;
            let expect = self.dim[k] as isize - dz as isize;
            let n = self.dim[k];
            let mut rows = g.rows.clone();
            let r = rref(&self.field, &mut rows, n).len();
            if 4 * k as isize - dz as isize >= 6 && r as isize == expect {
                return (k, self.quot_from(rows, n));
            }
            assert!(
                (r as isize) <= expect.max(0),
                "generating space too large: rank {r} > {expect} at degree {k} for a degree-{dz} divisor"
            );
            assert!(
                k + 1 < MAXD,
                "generating space did not complete by degree {}",
                MAXD - 1
            );
            g = self.gen_mul(&Gen { k, rows }, &self.all_lines());
        }
    }

    fn eval_p0(&self, n: usize, v: &[Fe]) -> Fe {
        let k = &self.field;
        let mut s = Fe::ZERO;
        for (i, &vi) in v.iter().enumerate() {
            if !vi.is_zero() {
                s = k.add(s, k.mul(vi, self.p0_vals[n][i]));
            }
        }
        s
    }

    /// `∇F` at a point of the working model.
    fn gradient(&self, p: &Pt) -> [Fe; 3] {
        let k = &self.field;
        let mut g = [Fe::ZERO; 3];
        for (v, gv) in g.iter_mut().enumerate() {
            let d = tern_derivative(k, &self.f, 4, v);
            *gv = tern_eval(k, &d, 3, p);
        }
        g
    }

    fn setup_base_point(&mut self) {
        let k = self.field;
        let p0 = self.p0;
        self.p0_vals = (0..=MAXD).map(|n| self.std_values(n, &p0)).collect();
        let ls = nullspace(&k, vec![self.p0_vals[1].clone()], 3);
        assert_eq!(ls.len(), 2);
        self.lines_p0 = Gen { k: 1, rows: ls };
        let grad = self.gradient(&p0);
        assert!(grad.iter().any(|c| !c.is_zero()), "singular base point");
        let tau = self.tangent_direction(&p0, &grad);
        // Conics e with e(P₀) = 0 and ∇e(P₀)·τ = 0: through 2P₀ on C.
        let m2 = mons_of_degree(2);
        let mut r1 = vec![Fe::ZERO; 6];
        let mut r2 = vec![Fe::ZERO; 6];
        for (i, &(a, b, c)) in m2.iter().enumerate() {
            let mut e = vec![Fe::ZERO; 6];
            e[i] = Fe::ONE;
            r1[i] = self.p0_vals[2][i];
            let _ = (a, b, c);
            let mut d = Fe::ZERO;
            for (v, &tv) in tau.iter().enumerate() {
                let dv = tern_derivative(&k, &e, 2, v);
                d = k.add(d, k.mul(tern_eval(&k, &dv, 1, &p0), tv));
            }
            r2[i] = d;
        }
        let ns = nullspace(&k, vec![r1, r2], 6);
        assert_eq!(ns.len(), 4);
        self.cons2p0 = Gen { k: 2, rows: ns };
    }

    /// A tangent vector at `p`: `∇F·τ = 0`, `τ` not proportional to `p`.
    fn tangent_direction(&self, p: &Pt, grad: &[Fe; 3]) -> Pt {
        let k = &self.field;
        let ns = nullspace(k, vec![grad.to_vec()], 3);
        let pn = self.normalize_point(*p);
        ns.iter()
            .map(|v| [v[0], v[1], v[2]])
            .find(|v| self.normalize_point(*v) != pn)
            .expect("tangent direction")
    }

    /// `κ = [4P₀ − K]`: `Typ` of the conics through `3P₀` unless `P₀` is a
    /// flex, where `3P₀ ~ K − P` with `P` the fourth point of the tangent.
    /// `κ = [4P₀ − K]`, the class `x` with `x + D_∞ = 3P₀`: `Typ` of the
    /// conics through `3P₀`, or `Exc(P)` when `P₀` is a flex and `P` is the
    /// fourth point of its tangent (`P₀` itself at a hyperflex: `κ = 0`).
    fn setup_kappa(&mut self) {
        let t = self.pad_p0(&self.lines_p0.clone(), 1, 2);
        self.kappa = self.class_of_degree3(&t);
        self.neg_kappa = self.neg_with(&self.kappa.clone(), 0);
        let two = self.add_with(&self.kappa.clone(), &self.kappa.clone(), 0, 0);
        self.neg_two_kappa = self.neg_with(&two, 0);
        self.ops.set(0);
    }

    // ── Classes ─────────────────────────────────────────────────────────

    fn bump(&self) {
        self.ops.set(self.ops.get() + 1);
    }

    /// The zero class `Exc(P₀)`.
    pub fn zero(&self) -> QClass {
        QClass::Exc(self.p0)
    }

    pub fn is_zero(&self, x: &QClass) -> bool {
        matches!(x, QClass::Exc(p) if *p == self.p0)
    }

    /// `κ = [4P₀ − K]`.
    pub fn kappa(&self) -> &QClass {
        &self.kappa
    }

    /// Canonical class from three independent conics through a non-collinear
    /// effective degree-3 divisor.
    fn class_from_conics(&self, rows: Vec<Vec<Fe>>) -> QClass {
        let mut r = rows;
        let piv = rref(&self.field, &mut r, 6);
        assert_eq!(
            piv.len(),
            3,
            "conic space of a degree-3 divisor must have dimension 3"
        );
        let mut m = [[Fe::ZERO; 6]; 3];
        for i in 0..3 {
            m[i].copy_from_slice(&r[i]);
        }
        QClass::Typ(Box::new(m))
    }

    /// Generating space of an effective degree-3 divisor in `x + D_∞`.
    fn gen_of_with(&self, x: &QClass, variant: u64) -> Gen {
        let k = &self.field;
        match x {
            QClass::Typ(m) => Gen {
                k: 2,
                rows: m.iter().map(|r| r.to_vec()).collect(),
            },
            QClass::Exc(p) => {
                let vals = self.std_values(1, p);
                let ls = nullspace(k, vec![vals], 3);
                let mut l = ls[0].clone();
                if variant != 0 {
                    let v = k.reduce_u64(variant);
                    for i in 0..3 {
                        l[i] = k.add(l[i], k.mul(v, ls[1][i]));
                    }
                }
                let mut rows = self.colon(&l, 1, &ls, 1, 3);
                rref(k, &mut rows, self.dim[3]);
                assert_eq!(rows.len(), 7, "cubics through a line residual");
                Gen { k: 3, rows }
            }
        }
    }

    /// Group addition with explicit line-section variants for exceptional
    /// operands (the result does not depend on them).
    pub fn add_with(&self, x: &QClass, y: &QClass, vx: u64, vy: u64) -> QClass {
        if self.is_zero(x) {
            return y.clone();
        }
        if self.is_zero(y) {
            return x.clone();
        }
        let gx = self.gen_of_with(x, vx);
        let z6 = if x == y && vx == vy && gx.k == 2 {
            // Doubling: the six products of a conic space span only six
            // quartics (eight are needed), so go to degree 5 directly.
            let g2 = self.gen_mul(&gx, &gx);
            self.gen_mul(&g2, &self.all_lines())
        } else {
            let gy = self.gen_of_with(y, vy);
            self.gen_mul(&gx, &gy)
        };
        self.reduce_deg6(&z6, 0)
    }

    /// The class `[Z − 2D_∞]` of an effective degree-6 divisor `Z` given by a
    /// generating space; `aux` (0..3) picks the auxiliary cubic (the result
    /// does not depend on it).
    pub fn reduce_deg6(&self, z6: &Gen, aux: usize) -> QClass {
        let k = &self.field;
        self.bump();
        let (kk, w) = self.complete(z6.clone(), 6);
        let u4 = self.forms_through(&w, kk, 3);
        assert_eq!(u4.len(), 4, "cubics through a degree-6 divisor");
        let in_supp = w.rows.iter().all(|r| self.eval_p0(kk, r).is_zero());
        let mut e7: Option<(usize, Quot)> = None;
        let v3: Vec<Vec<Fe>> = if !in_supp {
            let vals: Vec<Fe> = u4.iter().map(|u| self.eval_p0(3, u)).collect();
            let ker = nullspace(k, vec![vals], 4);
            ker.iter()
                .map(|c| {
                    let mut v = vec![Fe::ZERO; self.dim[3]];
                    for (j, &cj) in c.iter().enumerate() {
                        if cj.is_zero() {
                            continue;
                        }
                        for (t, &ut) in u4[j].iter().enumerate() {
                            if !ut.is_zero() {
                                v[t] = k.add(v[t], k.mul(cj, ut));
                            }
                        }
                    }
                    v
                })
                .collect()
        } else {
            let g = self.gen_mul(
                &Gen {
                    k: kk,
                    rows: w.rows.clone(),
                },
                &self.lines_p0,
            );
            let (k2, w2) = self.complete(g, 7);
            let v = self.forms_through(&w2, k2, 3);
            e7 = Some((k2, w2));
            v
        };
        assert_eq!(v3.len(), 3, "cubics through E7");
        let v3q = self.quot_from(v3, self.dim[3]);
        assert_eq!(v3q.rows.len(), 3);
        let conics = self.forms_through(&v3q, 3, 2);
        if conics.len() == 1 {
            // E7 ~ 2K − P.
            let (k2, w2) = match e7 {
                Some(x) => x,
                None => {
                    let g = self.gen_mul(
                        &Gen {
                            k: kk,
                            rows: w.rows.clone(),
                        },
                        &self.lines_p0,
                    );
                    self.complete(g, 7)
                }
            };
            let ls = self.colon(&conics[0], 2, &w2.rows, k2, 1);
            assert_eq!(ls.len(), 2, "lines through the residual point");
            let p = self.normalize_point(self.cross(&ls[0], &ls[1]));
            debug_assert!(self.eval_f(&p).is_zero());
            return QClass::Exc(p);
        }
        assert_eq!(conics.len(), 0, "more than one conic through E7");
        let c = v3q.rows[aux].clone();
        let others: Vec<Vec<Fe>> = (0..3)
            .filter(|&i| i != aux)
            .map(|i| v3q.rows[i].clone())
            .collect();
        let qp = self.colon(&c, 3, &others, 3, 2);
        assert_eq!(qp.len(), 1, "conic through R5");
        let q1 = qp[0].clone();
        let cols: Vec<Vec<Fe>> = (0..self.dim[2])
            .map(|j| self.mul_forms(3, &c, 2, &self.unit(2, j)))
            .collect();
        let rhs: Vec<Vec<Fe>> = others
            .iter()
            .map(|v| self.mul_forms(2, &q1, 3, v))
            .collect();
        let gs = self
            .solve_multi(&cols, &rhs)
            .expect("g_v exist and are unique");
        let mut rows = vec![q1];
        rows.extend(gs);
        self.class_from_conics(rows)
    }

    fn cross(&self, a: &[Fe], b: &[Fe]) -> Pt {
        let k = &self.field;
        [
            k.sub(k.mul(a[1], b[2]), k.mul(a[2], b[1])),
            k.sub(k.mul(a[2], b[0]), k.mul(a[0], b[2])),
            k.sub(k.mul(a[0], b[1]), k.mul(a[1], b[0])),
        ]
    }

    /// Negation with an explicit line-section variant for an exceptional
    /// operand.
    pub fn neg_with(&self, x: &QClass, vx: u64) -> QClass {
        let k = &self.field;
        if self.is_zero(x) {
            return x.clone();
        }
        self.bump();
        let gx = self.gen_of_with(x, vx);
        let g = self.gen_mul(&gx, &self.cons2p0);
        let (kk, w) = self.complete(g, 5);
        let conics = self.forms_through(&w, kk, 2);
        match conics.len() {
            1 => {
                let q1 = conics[0].clone();
                let v = self.forms_through(&w, kk, 3);
                assert_eq!(v.len(), 5, "cubics through D_x + 2P0");
                let rows = self.colon(&q1, 2, &v, 3, 2);
                self.class_from_conics(rows)
            }
            2 => {
                // A pencil L·l_i of conics through D_x + 2P₀: P = l₁ ∧ l₂.
                let (q1, q2) = (&conics[0], &conics[1]);
                let mut cols: Vec<Vec<Fe>> = Vec::new();
                for j in 0..3 {
                    let col = self.mul_forms(2, q2, 1, &self.unit(1, j));
                    cols.push(col.iter().map(|&c| k.neg(c)).collect());
                }
                for j in 0..3 {
                    cols.push(self.mul_forms(2, q1, 1, &self.unit(1, j)));
                }
                let nr = self.dim[3];
                let mut eqs = vec![vec![Fe::ZERO; 6]; nr];
                for (j, c) in cols.iter().enumerate() {
                    for r in 0..nr {
                        eqs[r][j] = c[r];
                    }
                }
                let ns = nullspace(k, eqs, 6);
                assert_eq!(ns.len(), 1, "common line factor of a pencil");
                let p = self.normalize_point(self.cross(&ns[0][0..3], &ns[0][3..6]));
                debug_assert!(self.eval_f(&p).is_zero());
                QClass::Exc(p)
            }
            n => panic!("{n} conics through D_x + 2P0"),
        }
    }

    // ── Divisors and places ─────────────────────────────────────────────

    /// The class `[E − e·P₀]` of an effective divisor `E` of degree
    /// `e ≤ 6` given by a generating space: `[E + (6−e)P₀ − 2D_∞] − 2κ`.
    pub fn class_of_effective(&self, g: &Gen, e: usize) -> QClass {
        assert!(e <= 6, "effective divisors of degree ≤ 6");
        if e <= 3 {
            // [E − eP₀] = x − κ with x + D_∞ = E + (3 − e)P₀.
            let x = self.class_of_degree3(&self.pad_p0(g, e, 3 - e));
            self.add_with(&x, &self.neg_kappa.clone(), 0, 0)
        } else {
            // [E − eP₀] = [E + (6 − e)P₀ − 2D_∞] − 2κ.
            let x = self.reduce_deg6(&self.pad_p0(g, e, 6 - e), 0);
            self.add_with(&x, &self.neg_two_kappa.clone(), 0, 0)
        }
    }

    /// A generating space of `E + j·P₀` from one of `E` (degree `e`): one
    /// `P₀` at a time, completing in between (products of complete spaces
    /// generate the sum in low degree; powers of the lines through `P₀` do
    /// not).
    fn pad_p0(&self, g: &Gen, e: usize, j: usize) -> Gen {
        let mut z = g.clone();
        for i in 0..j {
            let (k, w) = self.complete(z, e + i);
            z = self.gen_mul(&Gen { k, rows: w.rows }, &self.lines_p0);
        }
        z
    }

    /// The class `x` with `x + D_∞ = T` for an effective divisor `T` of
    /// degree 3 given by a generating space: `Typ` of the conics through
    /// `T`, or `Exc(P)` when `T` lies on a line whose fourth point is `P`
    /// (then `T ~ K − P`).
    fn class_of_degree3(&self, g: &Gen) -> QClass {
        let (k, w) = self.complete(g.clone(), 3);
        let lines = self.forms_through(&w, k, 1);
        match lines.len() {
            0 => self.class_from_conics(self.forms_through(&w, k, 2)),
            1 => {
                let ls = self.colon(&lines[0], 1, &w.rows, k, 1);
                assert_eq!(ls.len(), 2, "lines through the fourth point");
                let p = self.normalize_point(self.cross(&ls[0], &ls[1]));
                debug_assert!(self.eval_f(&p).is_zero());
                QClass::Exc(p)
            }
            n => panic!("{n} independent lines through a degree-3 divisor"),
        }
    }

    /// Generating space of the place `(π, y − r)` (affine chart `Z = 1`).
    pub fn place_gen(&self, pi: &Poly, r: &Poly) -> Gen {
        let k = &self.field;
        let d = pi.degree().expect("π ≠ 0").max(1);
        let len = |n: usize| (n + 1) * (n + 2) / 2;
        // π_h(X, Z) = Σ π_i X^i Z^{d−i}.
        let mut pih = vec![Fe::ZERO; len(d)];
        for (i, &c) in pi.c.iter().enumerate() {
            pih[mon_index(d, i, 0)] = c;
        }
        // Y Z^{e−1} − r_h(X, Z), e = max(1, deg r).
        let e = r.degree().unwrap_or(0).max(1);
        let mut ymr = vec![Fe::ZERO; len(e)];
        ymr[mon_index(e, 0, 1)] = Fe::ONE;
        for (i, &c) in r.c.iter().enumerate() {
            let idx = mon_index(e, i, 0);
            ymr[idx] = k.sub(ymr[idx], c);
        }
        let mut rows = vec![self.to_r(d, &pih)];
        for m in mons_of_degree(d - e) {
            let mut mm = vec![Fe::ZERO; len(d - e)];
            mm[mon_index(d - e, m.0 as usize, m.1 as usize)] = Fe::ONE;
            rows.push(self.to_r(d, &tern_mul(k, &ymr, e, &mm, d - e)));
        }
        Gen { k: d, rows }
    }

    /// `[P − deg P·P₀]` for the place `(π, r)`.
    pub fn place_class(&self, pi: &Poly, r: &Poly) -> QClass {
        let d = pi.degree().expect("π ≠ 0");
        self.class_of_effective(&self.place_gen(pi, r), d)
    }

    /// `[P − P₀]` for a rational point of the working model.
    pub fn point_class(&self, p: &Pt) -> QClass {
        let k = &self.field;
        let p = self.normalize_point(*p);
        let iz = k.inv(p[2]).expect("no rational point at infinity");
        let x = k.mul(p[0], iz);
        let y = k.mul(p[1], iz);
        let pi = Poly::from_fe(vec![k.neg(x), Fe::ONE], k);
        self.place_class(&pi, &Poly::constant(y))
    }

    /// `F(θ, Y)` over `F_q[x]/π`.
    fn fiber(&self, fq: &Fq) -> ExtPoly {
        ExtPoly::from_coeffs(self.fy.iter().map(|c| fq.reduce(c)).collect(), fq)
    }

    /// Places `(π, r)` above `π`: the distinct roots `r` of `F(θ, Y)` in
    /// `F_q[x]/π`.
    pub fn places_above(&self, pi: &Poly, rng: &mut impl RngCore) -> Vec<Poly> {
        let fq = Fq::new(self.field, pi.clone());
        self.fiber(&fq).roots(&fq, rng)
    }

    /// A form of `R_n` (`n ≤ 3`, so a plain ternary form) at `(θ, Y, 1)`
    /// as a polynomial in `Y` over `F_q[x]/π`.
    fn form_fiber(&self, n: usize, v: &[Fe], fq: &Fq) -> ExtPoly {
        let k = &self.field;
        let mut c = vec![Poly::zero(); n + 1];
        for (i, &coef) in v.iter().enumerate() {
            if coef.is_zero() {
                continue;
            }
            let (a, b, _) = self.mons[n][self.std_mon[n][i]];
            let t = fq.reduce(&Poly::monomial(a as usize, coef));
            c[b as usize] = fq.add(&c[b as usize], &t);
        }
        let _ = k;
        ExtPoly::from_coeffs(c, fq)
    }

    /// Places of an effective divisor `E` of degree `e ≤ 3` given by a
    /// generating space, when they are all affine, of degree `≤ bound`, of
    /// residue degree one over their `π`, and have distinct `x`-coordinates
    /// (the product of the vertical lines through `E` is then the only
    /// `Y`-free form of degree `e` through `E`). Multiplicities above one
    /// are checked by recomputing the conics through the candidate divisor.
    pub fn split_divisor(
        &self,
        g: &Gen,
        e: usize,
        bound: usize,
        rng: &mut impl RngCore,
    ) -> Option<Vec<(PlaceKey, u32)>> {
        let k = &self.field;
        if e == 0 {
            return Some(Vec::new());
        }
        assert!(e <= 3);
        let (mut kk, mut w) = self.complete(g.clone(), e);
        if kk < 3 {
            let lifted = self.gen_mul(
                &Gen {
                    k: kk,
                    rows: w.rows,
                },
                &self.all_lines(),
            );
            (kk, w) = self.complete(lifted, e);
        }
        let through_e = self.forms_through(&w, kk, e);
        // Y-free members: combinations whose Y-monomial coefficients vanish.
        let ycols: Vec<usize> = (0..self.dim[e])
            .filter(|&i| self.mons[e][self.std_mon[e][i]].1 > 0)
            .collect();
        let eqs: Vec<Vec<Fe>> = ycols
            .iter()
            .map(|&c| through_e.iter().map(|row| row[c]).collect())
            .collect();
        let ker = nullspace(k, eqs, through_e.len());
        if ker.len() != 1 {
            return None;
        }
        // p(x) = the Y-free form at (x, 1).
        let mut pc = vec![Fe::ZERO; e + 1];
        for (j, &cj) in ker[0].iter().enumerate() {
            if cj.is_zero() {
                continue;
            }
            for (i, &v) in through_e[j].iter().enumerate() {
                if v.is_zero() {
                    continue;
                }
                let (a, b, _) = self.mons[e][self.std_mon[e][i]];
                debug_assert_eq!(b, 0);
                if b == 0 {
                    pc[a as usize] = k.add(pc[a as usize], k.mul(cj, v));
                }
            }
        }
        let p = Poly::from_fe(pc, k);
        if p.degree() != Some(e) || !p.is_smooth(bound, k) {
            return None;
        }
        // The cubics through E cut out exactly E (|3K − E| is base-point
        // free), so over each π their gcd with F(θ, Y) is Y − r.
        let gens = self.forms_through(&w, kk, 3);
        let mut out = Vec::new();
        let mut repeated = false;
        for (pi, mult) in p.factor(k, rng) {
            let fq = Fq::new(*k, pi.clone());
            let mut gg = self.fiber(&fq);
            for row in &gens {
                if gg.deg() <= 1 {
                    break;
                }
                gg = gg.gcd(&self.form_fiber(3, row, &fq), &fq);
            }
            if gg.deg() != 1 {
                return None;
            }
            let g1 = gg.monic(&fq);
            let r = fq.sub(&Poly::zero(), &g1.c[0]);
            if mult > 1 {
                repeated = true;
            }
            out.push((PlaceKey { pi, r }, mult as u32));
        }
        if repeated {
            // Check: the forms of degree e through the candidate divisor.
            let mut cand: Option<Gen> = None;
            for (key, mult) in &out {
                let pg = self.place_gen(&key.pi, &key.r);
                for _ in 0..*mult {
                    cand = Some(match cand {
                        None => pg.clone(),
                        Some(c) => self.gen_mul(&c, &pg),
                    });
                }
            }
            let (k2, w2) = self.complete(cand?, e);
            let mut a = self.forms_through(&w2, k2, e);
            let mut b = through_e.clone();
            rref(k, &mut a, self.dim[e]);
            rref(k, &mut b, self.dim[e]);
            if a != b {
                return None;
            }
        }
        Some(out)
    }

    /// The residual pair `B` of the line through `p` and `P₀` (the tangent at
    /// `P₀` when `p = P₀`): `P + P₀ + B ~ K`.
    fn line_residual_gen(&self, p: &Pt) -> Gen {
        let k = &self.field;
        let lp = nullspace(k, vec![self.std_values(1, p)], 3);
        let line = if self.normalize_point(*p) == self.p0 {
            let grad = self.gradient(p);
            grad.to_vec()
        } else {
            let both = nullspace(k, vec![self.std_values(1, p), self.p0_vals[1].clone()], 3);
            both[0].clone()
        };
        let z = self.gen_mul(&Gen { k: 1, rows: lp }, &self.lines_p0);
        let rows = self.colon(&line, 1, &z.rows, z.k, 2);
        Gen { k: 2, rows }
    }

    /// Mumford-free random class: `[P₁ + P₂ + P₃ − 3P₀]` for random places
    /// of degree `≤ max_degree`.
    pub fn random_element(&self, max_degree: usize, rng: &mut impl RngCore) -> QClass {
        let k = &self.field;
        let mut acc = self.zero();
        let mut left = 3usize;
        while left > 0 {
            let d = 1 + (rng.next_u64() as usize) % max_degree.clamp(1, left);
            let pi = Poly::random_irreducible(d, k, rng);
            let roots = self.places_above(&pi, rng);
            if roots.is_empty() {
                continue;
            }
            let r = &roots[(rng.next_u64() as usize) % roots.len()];
            let c = self.place_class(&pi, r);
            acc = self.add_with(&acc, &c, 0, 0);
            left -= d;
        }
        acc
    }

    // ── Targets in input coordinates ────────────────────────────────────

    /// The base point `P₀` in input coordinates (normalised).
    pub fn base_point_input(&self) -> Pt {
        self.normalize_point(mat_vec(&self.field, &self.to_input, &self.p0))
    }

    /// Re-base the engine at `p`, a rational point of the input model:
    /// classes become `[D − deg D·p]`. `κ` and the tables at `P₀` are
    /// rebuilt; call before any arithmetic.
    pub fn set_base_point(&mut self, p: &Pt) -> Result<(), HgError> {
        let k = self.field;
        let w = self.normalize_point(mat_vec(&k, &inv3(&k, &self.to_input), p));
        if w == [Fe::ZERO; 3] || !self.eval_f(&w).is_zero() {
            return Err(HgError::BadDivisor("the base point is not on the quartic"));
        }
        self.p0 = w;
        self.setup_base_point();
        self.setup_kappa();
        Ok(())
    }

    /// `F(x, v(x), 1) mod u`, the input quartic on the graph `y = v(x)`.
    fn input_on_graph(&self, u: &Poly, v: &Poly) -> Poly {
        let k = &self.field;
        let mut acc = Poly::zero();
        let ms = &self.mons[4];
        let vpow: Vec<Poly> = (0..=4)
            .scan(Poly::one(), |pw, _| {
                let cur = pw.clone();
                *pw = pw.mul(v, k).rem(u, k);
                Some(cur)
            })
            .collect();
        for (i, &(a, b, _)) in ms.iter().enumerate() {
            if self.input[i].is_zero() {
                continue;
            }
            let t = vpow[b as usize].mul(&Poly::monomial(a as usize, self.input[i]), k);
            acc = acc.add(&t, k);
        }
        acc.rem(u, k)
    }

    /// The class `[D − deg u·P₀]` of `D = {u(x) = 0, y = v(x)}` on the input
    /// model (chart `Z = 1`): the divisor of the ideal `(u, y − v)`, which
    /// needs `u` monic and `u | F(x, v(x), 1)`. Pieces of degree at most 6
    /// go through [`Self::class_of_effective`]; a place of degree above 6
    /// is refused.
    pub fn typical_class(&self, u: &Poly, v: &Poly) -> Result<QClass, HgError> {
        let k = &self.field;
        let d = u
            .degree()
            .ok_or(HgError::BadDivisor("u must be a nonzero monic polynomial"))?;
        if !u.is_monic() {
            return Err(HgError::BadDivisor("u must be monic"));
        }
        let v = v.rem(u, k);
        if d == 0 {
            return Ok(self.zero());
        }
        if !self.input_on_graph(u, &v).is_zero() {
            return Err(HgError::BadDivisor(
                "u does not divide F(x, v(x), 1): (u, y - v) is not a divisor of the quartic",
            ));
        }
        if d <= 6 {
            return Ok(self.effective_class_input(u, &v, d));
        }
        // Prime-power pieces of degree at most 6, packed into chunks of
        // degree at most 6 (two pieces of one prime never fit together).
        use rand::SeedableRng;
        let mut rng = rand::rngs::StdRng::seed_from_u64(0x7a_29_e1);
        let mut pieces: Vec<Poly> = Vec::new();
        for (pi, e) in u.factor(k, &mut rng) {
            let dp = pi.degree().unwrap_or(0);
            if dp > 6 {
                return Err(HgError::Unsupported(
                    "a place of degree above 6 in D: split the target into places of degree <= 6",
                ));
            }
            let per = 6 / dp;
            let mut left = e;
            while left > 0 {
                let a = left.min(per);
                pieces.push((0..a).fold(Poly::one(), |acc, _| acc.mul(&pi, k)));
                left -= a;
            }
        }
        pieces.sort_by_key(|p| std::cmp::Reverse(p.degree()));
        let mut chunks: Vec<Poly> = Vec::new();
        for pc in pieces {
            let dp = pc.degree().unwrap_or(0);
            match chunks
                .iter_mut()
                .find(|c| c.degree().unwrap_or(0) + dp <= 6)
            {
                Some(c) => *c = c.mul(&pc, k),
                None => chunks.push(pc),
            }
        }
        let mut acc = self.zero();
        for c in chunks {
            let dc = c.degree().unwrap_or(0);
            let x = self.effective_class_input(&c, &v.rem(&c, k), dc);
            acc = self.add_with(&acc, &x, 0, 0);
        }
        Ok(acc)
    }

    /// `[D − d·P₀]` for `D = (u, y − v)` of degree `d ≤ 6` (checked): the
    /// cubics through `D` are the cubics `G` with `G(x, v(x), 1) ≡ 0 mod u`
    /// (`R_3 = S_3`, and `3K − D` is base-point free of degree `≥ 6`), moved
    /// to the working coordinates.
    fn effective_class_input(&self, u: &Poly, v: &Poly, d: usize) -> QClass {
        let k = &self.field;
        let ms = &self.mons[3];
        let pows = |b: &Poly| -> Vec<Poly> {
            (0..=3)
                .scan(Poly::one(), |pw, _| {
                    let cur = pw.clone();
                    *pw = pw.mul(b, k).rem(u, k);
                    Some(cur)
                })
                .collect()
        };
        let xp = pows(&Poly::x().rem(u, k));
        let vp = pows(v);
        let mut eqs = vec![vec![Fe::ZERO; ms.len()]; d];
        for (j, &(a, b, _)) in ms.iter().enumerate() {
            let t = xp[a as usize].mul(&vp[b as usize], k).rem(u, k);
            for (i, &c) in t.c.iter().enumerate() {
                eqs[i][j] = c;
            }
        }
        let cubics = nullspace(k, eqs, ms.len());
        assert_eq!(
            cubics.len(),
            10 - d,
            "cubics through a divisor of degree {d}"
        );
        let rows = cubics
            .iter()
            .map(|g| self.to_r(3, &tern_substitute_n(k, g, 3, &self.to_input)))
            .collect();
        self.class_of_effective(&Gen { k: 3, rows }, d)
    }

    /// The pair `(u, v)` of input coordinates with `x = [D − deg u·P₀]`
    /// and `D = (u, y − v)`, when one is found:
    ///
    /// - `deg u ≤ 3`: `D` is the effective divisor of degree 3 in
    ///   `x + 3P₀ = (x + κ) + D_∞`, or, when that system is a pencil
    ///   `|K − P|`, the residual pair `B` of the line through `P` and `P₀`
    ///   (`x = [B − 2P₀]`);
    /// - else `deg u ≤ 4`: `x = y + [P − P₀]` for an affine rational point
    ///   `P` of the input model (the first few by `x`-coordinate) where `y`
    ///   has a pair prime to `x − x(P)`.
    ///
    /// The first fails when `D` meets the input line `Z = 0` or two of its
    /// points share an `x`-coordinate. Every pair is checked by rebuilding
    /// the class. Counts no group operations.
    pub fn typical_of(&self, x: &QClass) -> Option<(Poly, Poly)> {
        let saved = self.ops.get();
        let out = self.direct_pair(x).or_else(|| self.pair_with_a_point(x));
        self.ops.set(saved);
        out
    }

    fn direct_pair(&self, x: &QClass) -> Option<(Poly, Poly)> {
        if self.is_zero(x) {
            return Some((Poly::one(), Poly::zero()));
        }
        let y = self.add_with(x, &self.kappa.clone(), 0, 0);
        let (g, e) = match &y {
            QClass::Typ(m) => (
                Gen {
                    k: 2,
                    rows: m.iter().map(|r| r.to_vec()).collect(),
                },
                3,
            ),
            QClass::Exc(p) => (self.line_residual_gen(p), 2),
        };
        let pair = self.input_pair(&g, e)?;
        let rebuilt = self.typical_class(&pair.0, &pair.1).ok()?;
        (rebuilt == *x).then_some(pair)
    }

    fn pair_with_a_point(&self, x: &QClass) -> Option<(Poly, Poly)> {
        let k = &self.field;
        let tries = k.q_u64().map_or(16, |q| q.min(16));
        for i in 0..tries {
            let a = k.element(i);
            let lin = Poly::from_fe(vec![k.neg(a), Fe::ONE], k);
            for b in self.input_fiber(a).roots(k) {
                let Ok(z) = self.typical_class(&lin, &Poly::constant(b)) else {
                    continue;
                };
                let y = self.add_with(x, &self.neg_with(&z, 0), 0, 0);
                let Some((uy, vy)) = self.direct_pair(&y) else {
                    continue;
                };
                let ua = uy.eval(a, k);
                let Some(ia) = k.inv(ua) else {
                    continue;
                };
                // v ≡ v_y mod u_y and v ≡ b mod (x − a).
                let t = k.mul(k.sub(b, vy.eval(a, k)), ia);
                let v = vy.add(&uy.mul_scalar(t, k), k);
                let u = uy.mul(&lin, k);
                if self.typical_class(&u, &v).is_ok_and(|r| r == *x) {
                    return Some((u, v));
                }
            }
        }
        None
    }

    /// `F(a, Y, 1)` of the input model.
    fn input_fiber(&self, a: Fe) -> Poly {
        let k = &self.field;
        let mut c = vec![Fe::ZERO; 5];
        for (i, &(ea, eb, _)) in self.mons[4].iter().enumerate() {
            if !self.input[i].is_zero() {
                let t = k.mul(self.input[i], k.pow(a, ea as u64));
                c[eb as usize] = k.add(c[eb as usize], t);
            }
        }
        Poly::from_fe(c, k)
    }

    /// `(u, v)` in input coordinates for an effective divisor `E` of degree
    /// `e ≤ 3` (working generating space): `u` from the only `Y`-free form
    /// of degree `e` through `E`, `v` from a form `Y Z^{e−1} − v_h(X, Z)`
    /// through `E`.
    fn input_pair(&self, g: &Gen, e: usize) -> Option<(Poly, Poly)> {
        let k = &self.field;
        let (mut kk, mut w) = self.complete(g.clone(), e);
        if kk < 3 {
            let lifted = self.gen_mul(
                &Gen {
                    k: kk,
                    rows: w.rows,
                },
                &self.all_lines(),
            );
            (kk, w) = self.complete(lifted, e);
        }
        let back = inv3(k, &self.to_input);
        let forms: Vec<Vec<Fe>> = self
            .forms_through(&w, kk, e)
            .iter()
            .map(|f| tern_substitute_n(k, f, e, &back))
            .collect();
        let ms = mons_of_degree(e);
        let y_lin = mon_index(e, 0, 1);
        // Combinations with every Y-monomial coefficient zero (`Y-free`), or
        // every one but Y Z^{e−1}.
        let kernel = |keep: Option<usize>| -> Vec<Vec<Fe>> {
            let eqs: Vec<Vec<Fe>> = (0..ms.len())
                .filter(|&i| ms[i].1 > 0 && Some(i) != keep)
                .map(|i| forms.iter().map(|f| f[i]).collect())
                .collect();
            nullspace(k, eqs, forms.len())
        };
        let combine = |c: &[Fe]| -> Vec<Fe> {
            let mut out = vec![Fe::ZERO; ms.len()];
            for (j, &cj) in c.iter().enumerate() {
                for (i, &f) in forms[j].iter().enumerate() {
                    out[i] = k.add(out[i], k.mul(cj, f));
                }
            }
            out
        };
        // The Y-free part of a form at (x, 1).
        let y_free = |f: &[Fe]| -> Poly {
            let mut c = vec![Fe::ZERO; e + 1];
            for (i, &(a, b, _)) in ms.iter().enumerate() {
                if b == 0 {
                    c[a as usize] = f[i];
                }
            }
            Poly::from_fe(c, k)
        };
        let free = kernel(None);
        if free.len() != 1 {
            return None;
        }
        let uh = y_free(&combine(&free[0]));
        if uh.degree() != Some(e) {
            return None;
        }
        let u = uh.monic(k);
        let with_y = kernel(Some(y_lin));
        let lead = with_y
            .iter()
            .map(|c| combine(c))
            .find(|f| !f[y_lin].is_zero())?;
        let s = k.inv(lead[y_lin]).expect("nonzero");
        let v = y_free(&lead).mul_scalar(k.neg(s), k).rem(&u, k);
        Some((u, v))
    }

    // ── Point counting ──────────────────────────────────────────────────

    /// `#C(F_{q^d})`, `d ≤ 3`: the points of `Z = 0` (roots of
    /// `F(1, Y, 0)`), then the affine points by distinct roots of `F(x, Y)`
    /// over `F_{q^d}` — for `x ∈ F_q` directly, and for `x` of degree `d`
    /// once per Frobenius orbit (one monic irreducible `π` of degree `d`,
    /// counted `d` times). Threads over the `x` values.
    pub fn points_over(&self, d: usize, rng: &mut impl RngCore) -> u64 {
        use rayon::prelude::*;
        assert!((1..=3).contains(&d), "point counts over F_{{q^d}}, d <= 3");
        let k = self.field;
        let q = k.q_u64().expect("counting needs a small field");
        let pi_d = if d == 1 {
            Poly::x()
        } else {
            Poly::random_irreducible(d, &k, rng)
        };
        let fq_d = Fq::new(k, pi_d);
        // F(1, Y, 0): the monomials X^{4−b} Y^b.
        let m4 = mons_of_degree(4);
        let mut inf = vec![Poly::zero(); 5];
        for (i, &(_a, b, c)) in m4.iter().enumerate() {
            if c == 0 {
                inf[b as usize] = Poly::constant(self.f[i]);
            }
        }
        let at_infinity = ExtPoly::from_coeffs(inf, &fq_d).distinct_root_count(&fq_d) as u64;
        let fy = self.fy.clone();
        let roots_at = |fq: &Fq, coeffs: Vec<Poly>| -> u64 {
            ExtPoly::from_coeffs(coeffs, fq).distinct_root_count(fq) as u64
        };
        let rational: u64 = (0..q)
            .into_par_iter()
            .map(|i| {
                let x = k.element(i);
                let c = fy.iter().map(|c| Poly::constant(c.eval(x, &k))).collect();
                roots_at(&fq_d, c)
            })
            .sum();
        let orbits: u64 = if d == 1 {
            0
        } else {
            Poly::all_monic_irreducibles(d, &k)
                .par_iter()
                .map(|pi| {
                    let fq = Fq::new(k, pi.clone());
                    let c = fy.iter().map(|c| fq.reduce(c)).collect();
                    roots_at(&fq, c)
                })
                .sum()
        };
        at_infinity + rational + d as u64 * orbits
    }

    /// Estimated cost of [`Self::l_polynomial`] in the pipeline's units
    /// (the same scale as the `c34` engine).
    pub fn counting_work(&self) -> u128 {
        let q = self.field.q_u64().unwrap_or(u64::MAX) as u128;
        let lg = 128 - q.leading_zeros() as u128;
        // About q^d/d root counts over F_{q^d} for each d (Frobenius orbits).
        (1..=3u32)
            .map(|d| q.saturating_pow(d).saturating_mul(d as u128 * lg * 128))
            .fold(0u128, |a, b| a.saturating_add(b))
    }

    /// Exact L-polynomial and `#Jac(F_q)` by counting over `F_{q^d}`, `d ≤ 3`.
    pub fn l_polynomial(&self, max_work: u128) -> Result<super::zeta::ZetaReport, HgError> {
        use num_bigint::{BigInt, BigUint};
        use num_traits::Signed;
        use rand::SeedableRng;
        let q = self
            .field
            .q_u64()
            .ok_or(HgError::Unsupported("point counting needs q < 2^64"))?;
        let work = self.counting_work();
        if work > max_work {
            return Err(HgError::Unsupported(
                "point counting over F_{q^d}, d ≤ 3, is above the work cap",
            ));
        }
        let mut rng = rand::rngs::StdRng::seed_from_u64(0x44);
        let counts: Vec<BigUint> = (1..=3)
            .map(|d| BigUint::from(self.points_over(d, &mut rng)))
            .collect();
        let a = super::zeta::l_poly_from_counts(&BigUint::from(q), &counts)?;
        let total: BigInt = a.iter().sum();
        if !total.is_positive() {
            return Err(HgError::BadCurve("L(1) is not positive"));
        }
        Ok(super::zeta::ZetaReport {
            point_counts: counts,
            l_poly: a,
            jacobian_order: total.to_biguint().expect("positive"),
            work,
        })
    }

    /// `F(x, L(x), 1)`: the norm of the line `y = L(x)`.
    pub fn f_at(&self, l: &Poly) -> Poly {
        let k = &self.field;
        let mut acc = Poly::zero();
        for c in self.fy.iter().rev() {
            acc = acc.mul(l, k).add(c, k);
        }
        acc
    }

    /// The class with every coefficient raised to the `p`-th power.
    pub fn frobenius_class(&self, x: &QClass) -> QClass {
        let k = &self.field;
        match x {
            QClass::Exc(p) => {
                QClass::Exc([k.frobenius(p[0]), k.frobenius(p[1]), k.frobenius(p[2])])
            }
            QClass::Typ(m) => {
                let mut o = [[Fe::ZERO; 6]; 3];
                for i in 0..3 {
                    for j in 0..6 {
                        o[i][j] = k.frobenius(m[i][j]);
                    }
                }
                QClass::Typ(Box::new(o))
            }
        }
    }

    /// The input and working models and the base point, for reports.
    pub fn describe(&self) -> String {
        let show = |f: &[Fe; 15]| -> String {
            let ms = mons_of_degree(4);
            let names = ["X", "Y", "Z"];
            let mut parts = Vec::new();
            for (i, &c) in f.iter().enumerate() {
                if c.is_zero() {
                    continue;
                }
                let e = [ms[i].0, ms[i].1, ms[i].2];
                let mut mon = String::new();
                for v in 0..3 {
                    match e[v] {
                        0 => {}
                        1 => mon.push_str(names[v]),
                        n => mon.push_str(&format!("{}^{n}", names[v])),
                    }
                }
                let cs = format!("{c}");
                parts.push(if cs == "1" {
                    mon
                } else {
                    format!("{cs}*{mon}")
                });
            }
            parts.join(" + ")
        };
        let moved = self.to_input
            != [
                [Fe::ONE, Fe::ZERO, Fe::ZERO],
                [Fe::ZERO, Fe::ONE, Fe::ZERO],
                [Fe::ZERO, Fe::ZERO, Fe::ONE],
            ];
        let mut s = format!("{} = 0 over {}", show(&self.input), self.field.name());
        if moved {
            s.push_str(&format!(
                " (working model {} = 0, Z = 0 free of rational points)",
                show(&self.f)
            ));
        }
        let k = &self.field;
        let iz = k.inv(self.p0[2]).expect("P0 is affine");
        s.push_str(&format!(
            "; base point P0 = ({}, {})",
            k.mul(self.p0[0], iz),
            k.mul(self.p0[1], iz)
        ));
        s
    }
}

// ── Engine traits ─────────────────────────────────────────────────────────

impl JacobianGroup for QuarticCurve {
    type Elem = QClass;

    fn identity(&self) -> QClass {
        self.zero()
    }

    fn add(&self, a: &QClass, b: &QClass) -> QClass {
        self.add_with(a, b, 0, 0)
    }

    fn neg(&self, a: &QClass) -> QClass {
        self.neg_with(a, 0)
    }

    fn is_identity(&self, a: &QClass) -> bool {
        self.is_zero(a)
    }

    fn hash64(&self, a: &QClass) -> u64 {
        match a {
            QClass::Exc(p) => hash_fes(0x45, p.iter()),
            QClass::Typ(m) => hash_fes(0x54, m.iter().flat_map(|r| r.iter())),
        }
    }

    fn is_negation_representative(&self, a: &QClass) -> bool {
        self.hash64(a) <= self.hash64(&self.neg_with(a, 0))
    }

    fn group_ops(&self) -> u64 {
        self.ops.get()
    }

    fn set_group_ops(&self, n: u64) {
        self.ops.set(n);
    }
}

impl IndexCalculusCurve for QuarticCurve {
    fn field(&self) -> &Fp {
        &self.field
    }

    fn genus(&self) -> u32 {
        3
    }

    /// `κ` first (degree 1, key `(0, 0)`), then every place `(π, r)` with
    /// `deg π ≤ bound` and `r` a root of `F(θ, Y)` in `F_q[x]/π`.
    fn enumerate_places(
        &self,
        bound: usize,
        rng: &mut impl RngCore,
    ) -> Result<Vec<Place<QClass>>, HgError> {
        let k = &self.field;
        check_enumeration(k, bound)?;
        let mut out = vec![Place {
            key: kappa_key(),
            degree: 1,
            elem: self.kappa.clone(),
        }];
        for d in 1..=bound {
            for pi in Poly::all_monic_irreducibles(d, k) {
                for r in self.places_above(&pi, rng) {
                    let elem = self.place_class(&pi, &r);
                    out.push(Place {
                        key: PlaceKey { pi: pi.clone(), r },
                        degree: d,
                        elem,
                    });
                }
            }
        }
        Ok(out)
    }

    fn decompose(
        &self,
        e: &QClass,
        bound: usize,
        rng: &mut impl RngCore,
    ) -> Option<Vec<(PlaceKey, u32)>> {
        if self.is_zero(e) {
            return Some(Vec::new());
        }
        let mut out = match e {
            QClass::Typ(m) => {
                let g = Gen {
                    k: 2,
                    rows: m.iter().map(|r| r.to_vec()).collect(),
                };
                self.split_divisor(&g, 3, bound, rng)?
            }
            QClass::Exc(p) => self.split_divisor(&self.line_residual_gen(p), 2, bound, rng)?,
        };
        out.push((kappa_key(), 1));
        Some(out)
    }
}

impl super::lines::LineModel for QuarticCurve {
    fn y_exponent(&self) -> u32 {
        4
    }

    fn rhs(&self) -> &Poly {
        &self.rhs0
    }

    fn rhs_degree(&self) -> usize {
        4
    }

    fn line_norm(&self, l: &Poly) -> Poly {
        self.f_at(l)
    }

    fn ramified_over(&self, _pi: &Poly) -> bool {
        false
    }

    fn line_place_r(&self, pi: &Poly, l: &Poly) -> Poly {
        l.rem(pi, &self.field)
    }

    fn polar_place(&self) -> Option<PlaceKey> {
        Some(kappa_key())
    }

    /// A function with a norm of degree `4ℓ` has polar divisor `ℓ·H ~ ℓK`,
    /// so its zeros satisfy `Σ [P − deg P·P₀] + ℓκ = 0`.
    fn polar_coefficient(&self, norm_degree: usize) -> i64 {
        (norm_degree / 4) as i64
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::highgenus::ic::build_factor_base;
    use crate::highgenus::lines::{collect_line_relations, relation_holds, LineParams};
    use num_bigint::BigUint;
    use rand::rngs::StdRng;
    use rand::SeedableRng;
    use std::collections::HashSet;

    fn order(c: &QuarticCurve) -> BigUint {
        c.l_polynomial(u128::MAX).expect("counted").jacobian_order
    }

    fn curves() -> Vec<QuarticCurve> {
        let mut rng = StdRng::seed_from_u64(15);
        let mut out = Vec::new();
        for (p, k) in [(13u64, 1u32), (31, 1), (2, 4), (3, 2), (5, 1)] {
            let f = Fp::new_ext(&BigUint::from(p), k).unwrap();
            out.push(QuarticCurve::random(f, &mut rng).unwrap());
        }
        out
    }

    #[test]
    fn group_law_and_counted_order() {
        let mut rng = StdRng::seed_from_u64(16);
        for c in curves() {
            let h = order(&c);
            for _ in 0..4 {
                let a = c.random_element(2, &mut rng);
                let b = c.random_element(1, &mut rng);
                let z = c.zero();
                assert_eq!(c.add(&a, &z), a);
                assert_eq!(c.add(&a, &c.neg(&a)), z, "{}", c.describe());
                assert_eq!(c.add(&a, &b), c.add(&b, &a));
                let ab = c.add(&a, &b);
                assert_eq!(c.add(&c.add(&ab, &a), &b), c.add(&ab, &ab));
                assert_eq!(c.scalar_mul(&h, &a), z, "h·a ≠ 0 on {}", c.describe());
                assert_eq!(c.neg(&c.neg(&a)), a);
            }
            // κ = [4P₀ − K] and the line relation through P₀'s tangent.
            assert_eq!(c.scalar_mul(&h, c.kappa()), c.zero());
        }
    }

    #[test]
    fn point_counts_match_brute_force() {
        let mut rng = StdRng::seed_from_u64(17);
        for c in curves() {
            let k = &c.field;
            let q = k.q_u64().unwrap();
            let mut n = 0u64;
            for x in 0..q {
                for y in 0..q {
                    if c.eval_f(&[k.element(x), k.element(y), Fe::ONE]).is_zero() {
                        n += 1;
                    }
                }
            }
            for y in 0..q {
                if c.eval_f(&[Fe::ONE, k.element(y), Fe::ZERO]).is_zero() {
                    n += 1;
                }
            }
            if c.eval_f(&[Fe::ZERO, Fe::ONE, Fe::ZERO]).is_zero() {
                n += 1;
            }
            assert_eq!(c.points_over(1, &mut rng), n);
            // The same count on the input model, and working points map to it.
            let mut n_in = 0u64;
            let ev = |p: &Pt| tern_eval(k, &c.input, 4, p);
            for x in 0..q {
                for y in 0..q {
                    n_in += ev(&[k.element(x), k.element(y), Fe::ONE]).is_zero() as u64;
                }
                n_in += ev(&[Fe::ONE, k.element(x), Fe::ZERO]).is_zero() as u64;
            }
            n_in += ev(&[Fe::ZERO, Fe::ONE, Fe::ZERO]).is_zero() as u64;
            assert_eq!(n_in, n);
            let m = &c.to_input;
            for x in 0..q.min(8) {
                let pi = Poly::from_fe(vec![k.neg(k.element(x)), Fe::ONE], k);
                for r in c.places_above(&pi, &mut rng) {
                    let w = [k.element(x), r.coeff(0), Fe::ONE];
                    let inp: Pt = std::array::from_fn(|i| {
                        (0..3).fold(Fe::ZERO, |acc, j| k.add(acc, k.mul(m[i][j], w[j])))
                    });
                    assert!(ev(&inp).is_zero());
                }
            }
            // No rational point on Z = 0 in the working model.
            assert!((0..q).all(|y| !c.eval_f(&[Fe::ONE, k.element(y), Fe::ZERO]).is_zero()));
        }
    }

    #[test]
    fn places_decompose_and_lines_hold() {
        let mut rng = StdRng::seed_from_u64(18);
        for c in curves() {
            let fb = build_factor_base(&c, 1, &mut rng).unwrap();
            // Every place class decomposes back to itself plus κ... via the
            // walk: a sum of three places decomposes to those places.
            let pts: Vec<usize> = (1..fb.len()).collect();
            let mut decomposed = 0;
            // Degree-1 places: [P − P₀] = −Exc(P).
            for place in fb.places.iter().skip(1) {
                let k = &c.field;
                let x = place.key.pi.c[0];
                let p = [k.neg(x), place.key.r.coeff(0), Fe::ONE];
                assert_eq!(place.elem, c.neg(&QClass::Exc(c.normalize_point(p))));
            }
            for r in crate::highgenus::lines::vertical_relations(&c, &fb) {
                assert!(relation_holds(&c, &fb, &r, None), "vertical relation fails");
            }
            if pts.len() >= 3 {
                for t in 0..6 {
                    let i = pts[(t * 7) % pts.len()];
                    let j = pts[(t * 11 + 1) % pts.len()];
                    let l = pts[(t * 13 + 2) % pts.len()];
                    let s = c.add(
                        &c.add(&fb.places[i].elem, &fb.places[j].elem),
                        &fb.places[l].elem,
                    );
                    if let Some(dec) = c.decompose(&s, 1, &mut rng) {
                        decomposed += 1;
                        // Σ places + κ (with multiplicities) equals s.
                        let mut acc = c.zero();
                        for (key, m) in dec {
                            let idx = fb.index[&key];
                            for _ in 0..m {
                                acc = c.add(&acc, &fb.places[idx].elem);
                            }
                        }
                        assert_eq!(acc, s, "decomposition replays on {}", c.describe());
                    }
                }
                assert!(decomposed > 0, "no sum of three points decomposed");
            }
            let mut seen = HashSet::new();
            let params = LineParams {
                degree: Some(1),
                prescribed_max_degree: 1,
                max_trials: 20_000,
            };
            if fb.len() < 4 {
                continue;
            }
            let (rels, _) =
                collect_line_relations(&c, &fb, 10, &params, &mut seen, None, &mut rng).unwrap();
            assert!(!rels.is_empty(), "no line relation on {}", c.describe());
            for r in &rels {
                assert!(
                    relation_holds(&c, &fb, r, None),
                    "line relation fails on {}",
                    c.describe()
                );
            }
        }
    }

    #[test]
    fn orbit_counts_match_enumeration_over_extensions() {
        let mut rng = StdRng::seed_from_u64(20);
        for (p, k) in [(5u64, 1u32), (7, 1), (2, 2)] {
            let f = Fp::new_ext(&BigUint::from(p), k).unwrap();
            let c = QuarticCurve::random(f, &mut rng).unwrap();
            let q = f.q_u64().unwrap();
            for d in 2..=3usize {
                // Every x of F_{q^d} = F_q[t]/π, one at a time.
                let pi = Poly::random_irreducible(d, &f, &mut rng);
                let fq = Fq::new(f, pi);
                let mut n = 0u64;
                let mut digits = vec![0u64; d];
                loop {
                    let x = Poly::from_fe(digits.iter().map(|&i| f.element(i)).collect(), &f);
                    let coeffs =
                        c.fy.iter()
                            .map(|cy| {
                                let mut acc = Poly::zero();
                                for &co in cy.c.iter().rev() {
                                    acc = fq.add(&fq.mul(&acc, &x), &Poly::constant(co));
                                }
                                acc
                            })
                            .collect();
                    n += ExtPoly::from_coeffs(coeffs, &fq).distinct_root_count(&fq) as u64;
                    let mut i = 0;
                    while i < d {
                        digits[i] += 1;
                        if digits[i] < q {
                            break;
                        }
                        digits[i] = 0;
                        i += 1;
                    }
                    if i == d {
                        break;
                    }
                }
                let m4 = mons_of_degree(4);
                let mut inf = vec![Poly::zero(); 5];
                for (i, &(_a, b, cc)) in m4.iter().enumerate() {
                    if cc == 0 {
                        inf[b as usize] = Poly::constant(c.f[i]);
                    }
                }
                n += ExtPoly::from_coeffs(inf, &fq).distinct_root_count(&fq) as u64;
                assert_eq!(c.points_over(d, &mut rng), n, "d = {d} on {}", c.describe());
            }
        }
    }

    #[test]
    fn exceptional_classes_decompose() {
        let mut rng = StdRng::seed_from_u64(19);
        let f = Fp::new(101).unwrap();
        let c = QuarticCurve::random(f, &mut rng).unwrap();
        let fb = build_factor_base(&c, 2, &mut rng).unwrap();
        let mut checked = 0;
        for place in fb.places.iter().skip(1).filter(|p| p.degree == 1).take(40) {
            // −[P − P₀] = Exc(P).
            let x = c.neg(&place.elem);
            assert!(matches!(x, QClass::Exc(_)));
            if let Some(dec) = c.decompose(&x, 2, &mut rng) {
                let mut acc = c.zero();
                for (key, m) in dec {
                    let idx = fb.index[&key];
                    for _ in 0..m {
                        acc = c.add(&acc, &fb.places[idx].elem);
                    }
                }
                assert_eq!(acc, x);
                checked += 1;
            }
        }
        assert!(checked > 0);
    }

    /// The rational points `(x, y)` of the input model's chart `Z = 1`.
    fn input_points(c: &QuarticCurve) -> Vec<(Fe, Fe)> {
        let k = &c.field;
        let q = k.q_u64().unwrap();
        let mut out = Vec::new();
        for i in 0..q {
            let x = k.element(i);
            for j in 0..q {
                let y = k.element(j);
                if tern_eval(k, &c.input, 4, &[x, y, Fe::ONE]).is_zero() {
                    out.push((x, y));
                }
            }
        }
        out
    }

    #[test]
    fn supplied_targets_in_input_coordinates() {
        let mut rng = StdRng::seed_from_u64(21);
        for c in curves() {
            let k = c.field;
            let pts = input_points(&c);
            let lin = |x: Fe| Poly::from_fe(vec![k.neg(x), Fe::ONE], &k);
            let back = inv3(&k, &c.to_input);
            // A rational point as (x − a, b) is [P − P₀], the same class the
            // working model's places give (an independent path).
            for &(x, y) in pts.iter().take(6) {
                let pw = mat_vec(&k, &back, &[x, y, Fe::ONE]);
                let got = c.typical_class(&lin(x), &Poly::constant(y)).unwrap();
                assert_eq!(got, c.point_class(&pw), "{}", c.describe());
            }
            // Off the curve: refused.
            let (x, _) = pts[0];
            let q = k.q_u64().unwrap();
            let off = (0..q)
                .map(|j| k.element(j))
                .find(|&y| !tern_eval(&k, &c.input, 4, &[x, y, Fe::ONE]).is_zero())
                .unwrap();
            assert!(c.typical_class(&lin(x), &Poly::constant(off)).is_err());
            // Additivity over points with distinct x, through the chunked
            // path above degree 6: u = Π (x − a_i), v by interpolation.
            let mut seen = HashSet::new();
            let distinct: Vec<(Fe, Fe)> = pts
                .iter()
                .copied()
                .filter(|p| seen.insert(p.0))
                .take(8)
                .collect();
            if distinct.len() >= 7 {
                let mut u = Poly::one();
                let mut v = Poly::zero();
                let mut sum = c.zero();
                for &(a, b) in &distinct {
                    // CRT: v ≡ old v mod u, v ≡ b mod (x − a).
                    let at = v.eval(a, &k);
                    let ua = u.eval(a, &k);
                    let t = k.mul(k.sub(b, at), k.inv(ua).unwrap());
                    v = v.add(&u.mul_scalar(t, &k), &k);
                    u = u.mul(&lin(a), &k);
                    sum = c.add(&sum, &c.typical_class(&lin(a), &Poly::constant(b)).unwrap());
                }
                assert_eq!(c.typical_class(&u, &v).unwrap(), sum, "{}", c.describe());
            }
            // Round trips: a class's pair rebuilds it; most classes have one.
            let mut typical = 0;
            for _ in 0..24 {
                let x = c.random_element(2, &mut rng);
                if let Some((u, v)) = c.typical_of(&x) {
                    assert!(u.is_monic() && u.degree().unwrap() <= 4);
                    assert_eq!(c.typical_class(&u, &v).unwrap(), x);
                    typical += 1;
                }
                let y = c.neg(&x);
                if let Some((u, v)) = c.typical_of(&y) {
                    assert_eq!(c.typical_class(&u, &v).unwrap(), y);
                }
            }
            assert!(typical >= 8, "{typical}/24 typical on {}", c.describe());
            assert_eq!(c.typical_of(&c.zero()), Some((Poly::one(), Poly::zero())));
        }
    }

    #[test]
    fn base_point_moves_targets_consistently() {
        let mut rng = StdRng::seed_from_u64(22);
        let f = Fp::new(101).unwrap();
        let c1 = QuarticCurve::random(f, &mut rng).unwrap();
        let k = c1.field;
        let pts = input_points(&c1);
        let lin = |x: Fe| Poly::from_fe(vec![k.neg(x), Fe::ONE], &k);
        let (qx, qy) = pts[pts.len() / 2];
        let mut c2 = c1.clone();
        c2.set_base_point(&[qx, qy, Fe::ONE]).unwrap();
        assert_eq!(c2.base_point_input(), c1.normalize_point([qx, qy, Fe::ONE]));
        let off = (0..101)
            .map(|j| k.element(j))
            .find(|&y| !tern_eval(&k, &c1.input, 4, &[qx, y, Fe::ONE]).is_zero())
            .unwrap();
        assert!(c1.clone().set_base_point(&[qx, off, Fe::ONE]).is_err());
        // Q itself is zero at its own base point.
        assert_eq!(
            c2.typical_class(&lin(qx), &Poly::constant(qy)).unwrap(),
            c2.zero()
        );
        let h = order(&c1);
        assert_eq!(order(&c2), h);
        let q1 = c1.typical_class(&lin(qx), &Poly::constant(qy)).unwrap();
        for &(px, py) in pts.iter().take(5) {
            // x = 5·[P − Q] on c2, read back as [D − deg D·Q], equals
            // [D − deg D·P₀] − deg D·[Q − P₀] on c1.
            let p2 = c2.typical_class(&lin(px), &Poly::constant(py)).unwrap();
            let x2 = c2.scalar_mul(&BigUint::from(5u32), &p2);
            let Some((u, v)) = c2.typical_of(&x2) else {
                continue;
            };
            let d = u.degree().unwrap() as u32;
            let lhs = c1.add(
                &c1.typical_class(&u, &v).unwrap(),
                &c1.neg(&c1.scalar_mul(&BigUint::from(d), &q1)),
            );
            let p1 = c1.typical_class(&lin(px), &Poly::constant(py)).unwrap();
            let rhs = c1.scalar_mul(&BigUint::from(5u32), &c1.add(&p1, &c1.neg(&q1)));
            assert_eq!(lhs, rhs);
        }
    }

    #[test]
    fn smoothness_certificate_rejects_singular_quartics() {
        let f = Fp::new(31).unwrap();
        // X^4 + Y^4 + Z^4 is smooth for p ∤ 2; (X^2 − YZ)^2 is not.
        let mut fermat = vec![Fe::ZERO; 15];
        fermat[0] = Fe::ONE;
        fermat[10] = Fe::ONE;
        fermat[14] = Fe::ONE;
        let mut a = [Fe::ZERO; 15];
        a.copy_from_slice(&fermat);
        assert!(smooth_quartic(&f, &a));
        // (X^2 − YZ)^2 = X^4 − 2X^2YZ + Y^2Z^2.
        let mut b = [Fe::ZERO; 15];
        b[0] = Fe::ONE;
        b[4] = f.reduce_i64(-2);
        b[12] = Fe::ONE;
        assert!(!smooth_quartic(&f, &b));
        // In characteristic 2, X^4 + Y^4 + Z^4 = (X + Y + Z)^4 is singular.
        let f2 = Fp::new(2).unwrap();
        assert!(!smooth_quartic(&f2, &a));
    }
}
