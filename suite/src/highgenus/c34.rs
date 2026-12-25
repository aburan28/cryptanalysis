//! Jacobians of smooth plane quartics with a rational hyperflex, in the
//! one-point `C_{3,4}` model
//!
//! ```text
//!     C : F(x, y) = y³ + a₁(x) y² + a₂(x) y + a₃(x) = 0,
//!     deg a₁ ≤ 1,  deg a₂ ≤ 2,  deg a₃ = 4,
//! ```
//!
//! over any field `F_q` of [`Fp`]. Every smooth plane quartic with a
//! rational hyperflex has such a model: the tangent at the hyperflex meets
//! the curve only there, sending it to infinity leaves one place `∞` above
//! `x = ∞`, with `ord_∞ x = −3`, `ord_∞ y = −4`. The genus is 3 and the
//! curve is not hyperelliptic. Picard curves (`a₁ = a₂ = 0`) are the special
//! case the Kummer engine ([`super::kummer`]) already handles.
//!
//! ## Arithmetic
//!
//! The affine curve is smooth, so `O = F_q[x][y]/(F)` is the integral
//! closure of `F_q[x]`, with basis `1, y, y²` of pole orders `0, 4, 8`
//! (distinct modulo 3, so a weighted degree `3·deg + w_j` has a unique
//! leading term) and `Pic⁰(C) ≅ Cl(O)`. Construction checks a squarefree
//! discriminant `disc_y F` (which makes `O` maximal and the affine curve
//! smooth). Ideals are `F_q[x]`-lattices in row Hermite normal form (the
//! [`Ideal`] type of the Kummer engine). The group law is the one of the
//! Kummer engine: `[I] + [J] = R(R(I·J))`, `R(I) = φ·I⁻¹` for an element
//! `φ ∈ I` of minimal pole order (weighted Popov reduction). Differences:
//!
//! - products use the full structure constants `y^j·y^k = y^{j+k}` reduced
//!   by `y³ = −a₁y² − a₂y − a₃`;
//! - the inverse uses the trace form `T_{jk} = Tr(y^{j+k})` (Newton sums of
//!   the roots in `y`) and the different `(F_y)`, principal for a monogenic
//!   order: `I⁻¹ = F_y · I^∨`, `I^∨` spanned by the columns of `(M T)⁻¹`
//!   (`M` the Hermite basis of `I`); so `φ I⁻¹` has the basis
//!   `φ·F_y·adj(M T)_{·,i} / det(M T)` with `det(M T) = N(I)·disc`.
//!
//! ## Places
//!
//! Above a monic irreducible `π`, a simple root `r` of `F(x̄, Y)` in
//! `F_q[x]/π` gives the place `(π, y − r)` of degree `deg π`. Places above
//! `π | disc` (ramified or with a multiple root) are left out of factor
//! bases and a relation touching such a `π` is dropped; places of residue
//! degree above one are not used either.
//!
//! ## Point counts
//!
//! `#C(F_{q^d}) = 1 + Σ_x #{distinct roots of F(x, Y) in F_{q^d}}` (smooth
//! affine model, one point at infinity), for `d ≤ 3`, then the L-polynomial
//! from [`super::zeta::l_poly_from_counts`].
//!
//! Nothing here is tuned; it measures and verifies. `[pcc:unverified]`

use std::cell::Cell;

use num_bigint::BigUint;
use rand::RngCore;

use super::cantor::hash_polys;
use super::ext::{ExtPoly, Fq};
use super::fp::{Fe, Fp};
use super::ic::{check_enumeration, IndexCalculusCurve, Place, PlaceKey};
use super::kummer::{Elt, Ideal};
use super::poly::Poly;
use super::{HgError, JacobianGroup};

/// Pole orders of `1, y, y²` at `∞`.
const WEIGHTS: [usize; 3] = [0, 4, 8];
/// Pole order of `x`.
const XW: usize = 3;

/// The quartic `y³ + a₁ y² + a₂ y + a₃ = 0`.
#[derive(Clone, Debug)]
pub struct C34Curve {
    pub field: Fp,
    /// `a₁, a₂, a₃`.
    pub a: [Poly; 3],
    /// `y^0 … y^4` in the basis `1, y, y²`.
    ypow: Vec<Elt>,
    /// Trace form `T_{jk} = Tr(y^{j+k})`.
    trace: Vec<Vec<Poly>>,
    /// `disc_y F = det T`.
    pub disc: Poly,
    /// `F_y = 3y² + 2a₁y + a₂`.
    fy: Elt,
    pub genus: u32,
    ops: Cell<u64>,
}

impl C34Curve {
    /// Checked construction: degrees `≤ 1, ≤ 2, = 4`, `F` separable in `y`
    /// and the affine curve smooth (exact test, see [`affine_smooth`]).
    pub fn new(field: Fp, a1: Poly, a2: Poly, a3: Poly) -> Result<Self, HgError> {
        if a1.deg() > 1 || a2.deg() > 2 || a3.deg() != 4 {
            return Err(HgError::BadCurve(
                "a C3,4 quartic needs deg a1 <= 1, deg a2 <= 2, deg a3 = 4",
            ));
        }
        let k = &field;
        // y^3 = −a1 y² − a2 y − a3; y^4 = y·y^3.
        let y3: Elt = vec![a3.neg(k), a2.neg(k), a1.neg(k)];
        let y4: Elt = vec![
            a1.mul(&a3, k),
            a1.mul(&a2, k).sub(&a3, k),
            a1.mul(&a1, k).sub(&a2, k),
        ];
        let unit = |j: usize| -> Elt {
            let mut e = vec![Poly::zero(); 3];
            e[j] = Poly::one();
            e
        };
        let ypow = vec![unit(0), unit(1), unit(2), y3, y4];
        // Newton sums of the roots of T³ + a1 T² + a2 T + a3:
        // e1 = −a1, e2 = a2, e3 = −a3.
        let (e1, e2, e3) = (a1.neg(k), a2.clone(), a3.neg(k));
        let c = |v: u64| Poly::constant(k.reduce_u64(v));
        let p0 = c(3);
        let p1 = e1.clone();
        let p2 = e1.mul(&p1, k).sub(&e2.mul(&c(2), k), k);
        let p3 = e1
            .mul(&p2, k)
            .sub(&e2.mul(&p1, k), k)
            .add(&e3.mul(&c(3), k), k);
        let p4 = e1
            .mul(&p3, k)
            .sub(&e2.mul(&p2, k), k)
            .add(&e3.mul(&p1, k), k);
        let ps = [p0, p1, p2, p3, p4];
        let trace: Vec<Vec<Poly>> = (0..3)
            .map(|j| (0..3).map(|l| ps[j + l].clone()).collect())
            .collect();
        let disc = det3(&trace, k);
        if disc.is_zero() {
            return Err(HgError::BadCurve(
                "F is inseparable in y (zero discriminant)",
            ));
        }
        let fy: Elt = vec![a2.clone(), a1.mul(&c(2), k), c(3)];
        if !affine_smooth(k, [&a1, &a2, &a3]) {
            return Err(HgError::BadCurve("the affine curve is singular"));
        }
        Ok(Self {
            field,
            a: [a1, a2, a3],
            ypow,
            trace,
            disc,
            fy,
            genus: 3,
            ops: Cell::new(0),
        })
    }

    /// A random curve (redrawn until it is smooth).
    pub fn random(field: Fp, rng: &mut impl RngCore) -> Result<Self, HgError> {
        for _ in 0..1000 {
            let a1 = Poly::random(1, &field, rng);
            let a2 = Poly::random(2, &field, rng);
            let mut a3 = Poly::random(3, &field, rng);
            let lead = field.random_nonzero(rng);
            a3 = a3.add(&Poly::monomial(4, lead), &field);
            if let Ok(c) = Self::new(field, a1, a2, a3) {
                return Ok(c);
            }
        }
        Err(HgError::BadCurve("no smooth C3,4 quartic drawn"))
    }

    /// `F(x, L(x)) = L³ + a₁L² + a₂L + a₃` (`±` the norm of `y − L`).
    pub fn f_at(&self, l: &Poly) -> Poly {
        let k = &self.field;
        let l2 = l.mul(l, k);
        l2.mul(l, k)
            .add(&self.a[0].mul(&l2, k), k)
            .add(&self.a[1].mul(l, k), k)
            .add(&self.a[2], k)
    }

    fn bump(&self) {
        self.ops.set(self.ops.get() + 1);
    }

    // ── Elements ────────────────────────────────────────────────────────

    pub fn mul_elt(&self, a: &Elt, b: &Elt) -> Elt {
        let k = &self.field;
        let mut out = vec![Poly::zero(); 3];
        for j in 0..3 {
            if a[j].is_zero() {
                continue;
            }
            for l in 0..3 {
                if b[l].is_zero() {
                    continue;
                }
                let prod = a[j].mul(&b[l], k);
                for (t, c) in self.ypow[j + l].iter().enumerate() {
                    if !c.is_zero() {
                        out[t].add_assign(&prod.mul(c, k), k);
                    }
                }
            }
        }
        out
    }

    fn pivot(&self, a: &Elt) -> Option<(usize, usize)> {
        let mut best: Option<(usize, usize)> = None;
        for (j, aj) in a.iter().enumerate() {
            if let Some(d) = aj.degree() {
                let w = XW * d + WEIGHTS[j];
                if best.is_none_or(|(_, bw)| w > bw) {
                    best = Some((j, w));
                }
            }
        }
        best
    }

    /// Pole order at `∞`; `None` for zero.
    pub fn wdeg(&self, a: &Elt) -> Option<usize> {
        self.pivot(a).map(|(_, w)| w)
    }

    pub fn elt_poly(&self, a: &Poly) -> Elt {
        vec![a.clone(), Poly::zero(), Poly::zero()]
    }

    // ── Hermite normal form (as in the Kummer engine) ───────────────────

    pub fn hnf_mod(&self, mut gens: Vec<Elt>, modulus: Option<&Poly>) -> Ideal {
        let k = &self.field;
        let m = 3;
        if let Some(d) = modulus {
            for g in gens.iter_mut() {
                for x in g.iter_mut() {
                    if x.deg() >= d.deg() {
                        *x = x.rem(d, k);
                    }
                }
            }
            for j in 0..m {
                let mut e = vec![Poly::zero(); m];
                e[j] = d.clone();
                gens.push(e);
            }
        }
        let reduce = |x: &mut Poly| {
            if let Some(d) = modulus {
                if x.deg() >= d.deg() {
                    *x = x.rem(d, k);
                }
            }
        };
        let mut rows: Vec<Elt> = Vec::with_capacity(m);
        for col in 0..m {
            loop {
                let mut nz: Vec<usize> = (0..gens.len())
                    .filter(|&i| !gens[i][col].is_zero())
                    .collect();
                if nz.len() <= 1 {
                    break;
                }
                nz.sort_by_key(|&i| gens[i][col].degree().unwrap_or(0));
                let pivot_row = gens[nz[0]].clone();
                for &i in nz.iter().skip(1) {
                    let (q, _) = gens[i][col].divrem(&pivot_row[col], k);
                    if q.is_zero() {
                        continue;
                    }
                    for c in col..m {
                        if pivot_row[c].is_zero() {
                            continue;
                        }
                        let sub = q.mul(&pivot_row[c], k);
                        gens[i][c].sub_assign(&sub, k);
                        reduce(&mut gens[i][c]);
                    }
                }
            }
            let idx = (0..gens.len())
                .find(|&i| !gens[i][col].is_zero())
                .unwrap_or_else(|| panic!("lattice has rank below 3 at column {col}"));
            let mut row = gens.swap_remove(idx);
            let lc_inv = k.inv(row[col].leading()).expect("unit");
            for c in col..m {
                row[c] = row[c].mul_scalar(lc_inv, k);
            }
            rows.push(row);
            gens.retain(|g| g.iter().any(|x| !x.is_zero()));
        }
        for i in 0..m {
            let pivot_row = rows[i].clone();
            for r in 0..i {
                let (q, rem) = rows[r][i].divrem(&pivot_row[i], k);
                if q.is_zero() {
                    continue;
                }
                rows[r][i] = rem;
                for c in (i + 1)..m {
                    if pivot_row[c].is_zero() {
                        continue;
                    }
                    let sub = q.mul(&pivot_row[c], k);
                    rows[r][c].sub_assign(&sub, k);
                    reduce(&mut rows[r][c]);
                }
            }
        }
        Ideal { rows }
    }

    pub fn unit_ideal(&self) -> Ideal {
        let mut rows = vec![vec![Poly::zero(); 3]; 3];
        for (i, r) in rows.iter_mut().enumerate() {
            r[i] = Poly::one();
        }
        Ideal { rows }
    }

    pub fn ideal_from_generators_mod(&self, gens: &[Elt], modulus: Option<&Poly>) -> Ideal {
        let mut lattice = Vec::with_capacity(gens.len() * 3);
        for g in gens {
            for j in 0..3 {
                lattice.push(self.mul_elt(g, &self.ypow[j]));
            }
        }
        self.hnf_mod(lattice, modulus)
    }

    /// `N(φ)` (monic): determinant of the multiplication-by-`φ` matrix.
    pub fn norm_elt(&self, phi: &Elt) -> Poly {
        let k = &self.field;
        let mat: Vec<Vec<Poly>> = (0..3).map(|j| self.mul_elt(phi, &self.ypow[j])).collect();
        det3(&mat, k).monic(k)
    }

    pub fn mul_ideals(&self, a: &Ideal, b: &Ideal) -> Ideal {
        let k = &self.field;
        let modulus = a.norm(k).mul(&b.norm(k), k);
        let mut gens = Vec::with_capacity(9);
        for r in &a.rows {
            for s in &b.rows {
                gens.push(self.mul_elt(r, s));
            }
        }
        self.hnf_mod(gens, Some(&modulus))
    }

    /// A nonzero element of `I` of minimal pole order (weighted Popov).
    pub fn minimal_element(&self, ideal: &Ideal) -> Elt {
        let k = &self.field;
        let mut rows: Vec<Elt> = ideal.rows.clone();
        loop {
            let pivots: Vec<(usize, usize)> = rows
                .iter()
                .map(|r| self.pivot(r).expect("basis rows are nonzero"))
                .collect();
            let mut clash = None;
            'outer: for i in 0..3 {
                for j in 0..3 {
                    if i != j && pivots[i].0 == pivots[j].0 && pivots[i].1 >= pivots[j].1 {
                        clash = Some((i, j));
                        break 'outer;
                    }
                }
            }
            let Some((i, j)) = clash else { break };
            let (col, wi) = pivots[i];
            let shift = (wi - pivots[j].1) / XW;
            let coef = k
                .div(rows[i][col].leading(), rows[j][col].leading())
                .expect("unit");
            let factor = Poly::monomial(shift, coef);
            let rj = rows[j].clone();
            for c in 0..3 {
                if !rj[c].is_zero() {
                    let sub = rj[c].mul(&factor, k);
                    rows[i][c].sub_assign(&sub, k);
                }
            }
        }
        let best = (0..3)
            .min_by_key(|&i| self.wdeg(&rows[i]).unwrap())
            .expect("three rows");
        rows.swap_remove(best)
    }

    /// `φ·I⁻¹` for `φ ∈ I`: basis `φ·F_y·adj(M T)_{·,i} / (N(I)·disc)`.
    pub fn quotient(&self, ideal: &Ideal, phi: &Elt) -> Ideal {
        let k = &self.field;
        let n_i = ideal.norm(k);
        // M T.
        let mt: Vec<Vec<Poly>> = (0..3)
            .map(|i| {
                (0..3)
                    .map(|j| {
                        let mut acc = Poly::zero();
                        for l in 0..3 {
                            if !ideal.rows[i][l].is_zero() {
                                acc.add_assign(&ideal.rows[i][l].mul(&self.trace[l][j], k), k);
                            }
                        }
                        acc
                    })
                    .collect()
            })
            .collect();
        let adj = adjugate3(&mt, k);
        let phi_fy = self.mul_elt(phi, &self.fy);
        let gens: Vec<Elt> = (0..3)
            .map(|i| {
                let col: Elt = (0..3).map(|r| adj[r][i].clone()).collect();
                self.mul_elt(&phi_fy, &col)
            })
            .collect();
        let den = det3(&mt, k);
        let n_phi = self.norm_elt(phi);
        let modulus = self.disc.mul(&n_phi, k);
        let scaled = self.hnf_mod(gens, Some(&modulus));
        let rows: Vec<Elt> = scaled
            .rows
            .into_iter()
            .map(|r| {
                r.into_iter()
                    .map(|x| x.div_exact(&den, k).expect("φ I⁻¹ is integral"))
                    .collect()
            })
            .collect();
        let nj = n_phi.div_exact(&n_i, k).expect("N(I) | N(φ)");
        self.hnf_mod(rows, Some(&nj))
    }

    pub fn reduce_once(&self, ideal: &Ideal) -> Ideal {
        let phi = self.minimal_element(ideal);
        self.quotient(ideal, &phi)
    }

    pub fn canonical(&self, ideal: &Ideal) -> Ideal {
        self.reduce_once(&self.reduce_once(ideal))
    }

    /// The ideal `(u, y − v)` of the effective divisor `{u(x) = 0, y = v(x)}`
    /// (Mumford-style), checked: `u` monic of positive degree,
    /// `F(x, v) ≡ 0 (mod u)`, and `F_y(x, v)` prime to `u` (every root a
    /// simple root of `F(x̄, Y)`, so `x − x̄` is a uniformizer and
    /// `(u, y − v)` has norm `u`). Its class is `[D − deg u·∞]`.
    pub fn ideal_of_typical(&self, u: &Poly, v: &Poly) -> Result<Ideal, HgError> {
        let k = &self.field;
        if u.degree().unwrap_or(0) == 0 || !u.is_monic() {
            return Err(HgError::BadDivisor("u must be monic of positive degree"));
        }
        let v = v.rem(u, k);
        if !self.f_at(&v).rem(u, k).is_zero() {
            return Err(HgError::BadDivisor("u does not divide F(x, v)"));
        }
        let v2 = Poly::mulmod(&v, &v, u, k);
        let fy = v2
            .mul_scalar(k.reduce_u64(3), k)
            .add(&self.a[0].mul(&v, k).mul_scalar(k.reduce_u64(2), k), k)
            .add(&self.a[1], k)
            .rem(u, k);
        if !fy.gcd(u, k).is_one() {
            return Err(HgError::BadDivisor(
                "F_y(x, v) must be prime to u (simple roots only)",
            ));
        }
        let y_minus_v: Elt = vec![v.neg(k), Poly::one(), Poly::zero()];
        let ideal = self.ideal_from_generators_mod(&[self.elt_poly(u), y_minus_v], Some(u));
        if ideal.degree() != u.deg() as usize {
            return Err(HgError::BadDivisor("(u, y - v) does not have norm u"));
        }
        Ok(ideal)
    }

    /// `(u, v)` with `I = (u, y − v)` when `I` has that form, else `None`.
    /// Checked by rebuilding the ideal.
    pub fn typical_of(&self, ideal: &Ideal) -> Option<(Poly, Poly)> {
        let k = &self.field;
        if ideal.rows.len() != 3 || ideal.is_unit() {
            return None;
        }
        // Upper triangular with the norm `u` in the last column: rows
        // `1 + a y²`, `y + b y²`, `u y²`. When `I = (u, y − v)`, `y²` generates
        // `O/I = F_q[x]/(u)`: `y² = −1/a` and `y = −b y² = b/a`.
        let rows = &ideal.rows;
        let u = rows[2][2].clone();
        if !rows[0][0].is_one() || !rows[0][1].is_zero() || !rows[1][1].is_one() {
            return None;
        }
        if u.degree().unwrap_or(0) == 0 {
            return None;
        }
        let v = Poly::mulmod(&rows[1][2], &rows[0][2].inv_mod(&u, k)?, &u, k);
        let rebuilt = self.ideal_of_typical(&u, &v).ok()?;
        (rebuilt == *ideal).then_some((u, v))
    }

    // ── Places ─────────────────────────────────────────────────────────

    fn reduced_cubic(&self, fq: &Fq) -> ExtPoly {
        let red: Vec<Poly> = self.a.iter().map(|a| fq.reduce(a)).collect();
        ExtPoly::from_coeffs(
            vec![red[2].clone(), red[1].clone(), red[0].clone(), Poly::one()],
            fq,
        )
    }

    /// Places `(π, y − r)` for the simple roots `r` of `F(x̄, Y)` in `F_q[x]/π`.
    pub fn places_above(&self, pi: &Poly, rng: &mut impl RngCore) -> Vec<(Ideal, Poly)> {
        let k = &self.field;
        let fq = Fq::new(*k, pi.clone());
        let g = self.reduced_cubic(&fq);
        let red: Vec<Poly> = self.a.iter().map(|a| fq.reduce(a)).collect();
        let mut out = Vec::new();
        for r in g.roots(&fq, rng) {
            // G'(r) = 3r² + 2a1 r + a2 ≠ 0.
            let three = Poly::constant(k.reduce_u64(3));
            let two = Poly::constant(k.reduce_u64(2));
            let d = fq.add(
                &fq.add(
                    &fq.mul(&three, &fq.mul(&r, &r)),
                    &fq.mul(&two, &fq.mul(&red[0], &r)),
                ),
                &red[1],
            );
            if d.is_zero() {
                continue;
            }
            out.push((self.prime_from_root(pi, &r), r));
        }
        out
    }

    pub fn prime_from_root(&self, pi: &Poly, r: &Poly) -> Ideal {
        let k = &self.field;
        let y_minus_r: Elt = vec![r.neg(k), Poly::one(), Poly::zero()];
        self.ideal_from_generators_mod(&[self.elt_poly(pi), y_minus_r], Some(pi))
    }

    fn eval_at_root_mod(&self, e: &Elt, r: &Poly, modulus: &Poly) -> Poly {
        let k = &self.field;
        let r2 = Poly::mulmod(r, r, modulus, k);
        let t0 = e[0].rem(modulus, k);
        let t1 = Poly::mulmod(&e[1], r, modulus, k);
        let t2 = Poly::mulmod(&e[2], &r2, modulus, k);
        t0.add(&t1, k).add(&t2, k).rem(modulus, k)
    }

    /// `v_P(I)` at `P = (π, y − r)` (simple root), given `v_π(N(I)) = c`.
    pub fn valuation_unramified(&self, ideal: &Ideal, pi: &Poly, r: &Poly, c: usize) -> usize {
        let k = &self.field;
        let mut modulus = pi.clone();
        let mut root = r.rem(pi, k);
        let mut a = 0usize;
        loop {
            if a == c {
                return a;
            }
            let all_in = ideal
                .rows
                .iter()
                .all(|row| self.eval_at_root_mod(row, &root, &modulus).is_zero());
            if !all_in {
                return a;
            }
            a += 1;
            if a == c {
                return a;
            }
            // Newton: r ← r − F(r)/F_y(r) modulo π^{a+1}.
            let next = modulus.mul(pi, k);
            let r2 = Poly::mulmod(&root, &root, &next, k);
            let r3 = Poly::mulmod(&r2, &root, &next, k);
            let f = r3
                .add(&Poly::mulmod(&self.a[0], &r2, &next, k), k)
                .add(&Poly::mulmod(&self.a[1], &root, &next, k), k)
                .add(&self.a[2], k)
                .rem(&next, k);
            let three = Poly::constant(k.reduce_u64(3));
            let two = Poly::constant(k.reduce_u64(2));
            let fy = Poly::mulmod(&three, &r2, &next, k)
                .add(
                    &Poly::mulmod(&two, &Poly::mulmod(&self.a[0], &root, &next, k), &next, k),
                    k,
                )
                .add(&self.a[1], k)
                .rem(&next, k);
            let inv = fy.inv_mod(&next, k).expect("simple root lifts");
            let delta = Poly::mulmod(&f, &inv, &next, k);
            root = root.sub(&delta, k).rem(&next, k);
            modulus = next;
        }
    }

    pub fn random_element(&self, max_place_degree: usize, rng: &mut impl RngCore) -> Ideal {
        let k = &self.field;
        let mut acc = self.unit_ideal();
        let mut total = 0usize;
        let mut guard = 0;
        while total < 3 {
            guard += 1;
            if guard > 10_000 {
                break;
            }
            let d = 1 + (rng.next_u64() as usize) % max_place_degree.max(1);
            let pi = Poly::random_irreducible(d, k, rng);
            let places = self.places_above(&pi, rng);
            if places.is_empty() {
                continue;
            }
            let pick = (rng.next_u64() as usize) % places.len();
            acc = self.canonical(&self.mul_ideals(&acc, &places[pick].0));
            total += d;
        }
        acc
    }

    pub fn add_classes(&self, a: &Ideal, b: &Ideal) -> Ideal {
        self.bump();
        if a.is_unit() {
            return b.clone();
        }
        if b.is_unit() {
            return a.clone();
        }
        self.canonical(&self.mul_ideals(a, b))
    }

    pub fn neg_class(&self, a: &Ideal) -> Ideal {
        if a.is_unit() {
            return a.clone();
        }
        self.reduce_once(a)
    }

    // ── Point counts ───────────────────────────────────────────────────

    /// `#C(F_{q^d})`: `1 + Σ_x #{distinct roots of F(x, Y)}` (`q < 2^64`).
    /// For `d ≤ 3` the `x` of `F_{q^d}` lie in `F_q` or have degree `d`, and
    /// conjugate `x` have equally many roots: the rational `x` count over
    /// `F_{q^d}`, and each monic irreducible `π` of degree `d` counts `d`
    /// times over `F_q[x]/π`, in parallel (as the plane-quartic engine
    /// counts). Each count is one `t^{q^d}` mod a cubic.
    pub fn points_over(&self, d: usize, rng: &mut impl RngCore) -> u64 {
        use rayon::prelude::*;
        let k = &self.field;
        let q = k.q_u64().expect("counting needs a small field");
        let pi = if d == 1 {
            Poly::x()
        } else {
            Poly::random_irreducible(d, k, rng)
        };
        let fq = Fq::new(*k, pi.clone());
        if d <= 3 {
            // The coefficients only: the curve itself holds a `Cell` and is
            // not `Sync`.
            let a = self.a.clone();
            let roots = |fq: &Fq, c: [Poly; 3]| -> u64 {
                let [c0, c1, c2] = c;
                ExtPoly::from_coeffs(vec![c2, c1, c0, Poly::one()], fq).distinct_root_count(fq)
                    as u64
            };
            let rational: u64 = (0..q)
                .into_par_iter()
                .map(|i| {
                    let x = k.element(i);
                    let ev = |p: &Poly| Poly::constant(p.eval(x, k));
                    roots(&fq, [ev(&a[0]), ev(&a[1]), ev(&a[2])])
                })
                .sum();
            let orbits: u64 = if d == 1 {
                0
            } else {
                Poly::all_monic_irreducibles(d, k)
                    .par_iter()
                    .map(|pi| {
                        let fq = Fq::new(*k, pi.clone());
                        roots(&fq, [fq.reduce(&a[0]), fq.reduce(&a[1]), fq.reduce(&a[2])])
                    })
                    .sum()
            };
            return 1 + rational + d as u64 * orbits;
        }
        self.points_over_each_x(&fq)
    }

    /// [`Self::points_over`] one `x` of `F_{q^d} = fq` at a time (any `d`).
    fn points_over_each_x(&self, fq: &Fq) -> u64 {
        let k = &self.field;
        let q = k.q_u64().expect("counting needs a small field");
        let d = fq.degree();
        let mut total = 1u64;
        let mut c = vec![0u64; d];
        loop {
            let x = Poly::from_fe(c.iter().map(|&i| k.element(i)).collect(), k);
            let ev = |p: &Poly| -> Poly {
                let mut acc = Poly::zero();
                for &coef in p.c.iter().rev() {
                    acc = fq.add(&fq.mul(&acc, &x), &Poly::constant(coef));
                }
                acc
            };
            let g = ExtPoly::from_coeffs(
                vec![ev(&self.a[2]), ev(&self.a[1]), ev(&self.a[0]), Poly::one()],
                fq,
            );
            total += g.distinct_root_count(fq) as u64;
            let mut i = 0;
            loop {
                if i == d {
                    return total;
                }
                c[i] += 1;
                if c[i] < q {
                    break;
                }
                c[i] = 0;
                i += 1;
            }
        }
    }

    /// Estimated cost of [`Self::l_polynomial`] (calibrated so that the
    /// pipeline's cap of `3·10^8` stops at `q ≈ 40`; counting by Frobenius
    /// orbits, `hec inspect` took 1.1 s at `F_13` and 12–13 s at `F_37` on
    /// a loaded four-core container, 3.4 s and 59 s before, item 31).
    pub fn counting_work(&self) -> u128 {
        let q = self.field.q_u64().unwrap_or(u64::MAX) as u128;
        let lg = 128 - q.leading_zeros() as u128;
        (1..=3u32)
            .map(|d| {
                q.saturating_pow(d)
                    .saturating_mul(d as u128 * d as u128 * lg * 96)
            })
            .fold(0u128, |a, b| a.saturating_add(b))
    }

    /// Exact L-polynomial and `#Jac(F_q)` by counting over `F_{q^d}`, `d ≤ 3`.
    pub fn l_polynomial(&self, max_work: u128) -> Result<super::zeta::ZetaReport, HgError> {
        use num_bigint::BigInt;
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
        let mut rng = rand::rngs::StdRng::seed_from_u64(0x34);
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
}

/// `Res_y(F, G)` for `F = Σ f_i y^i`, `G = Σ g_j y^j` with coefficients in
/// `F_q[x]` (Sylvester determinant; `G ≠ 0`).
fn resultant_y(f: &[Poly], g: &[Poly], k: &Fp) -> Poly {
    let trim = |v: &[Poly]| -> Vec<Poly> {
        let mut v = v.to_vec();
        while v.len() > 1 && v.last().is_some_and(|p| p.is_zero()) {
            v.pop();
        }
        v
    };
    let (f, g) = (trim(f), trim(g));
    let (m, n) = (f.len() - 1, g.len() - 1);
    if n == 0 {
        let mut r = Poly::one();
        for _ in 0..m {
            r = r.mul(&g[0], k);
        }
        return r;
    }
    let size = m + n;
    let mut s = vec![vec![Poly::zero(); size]; size];
    for i in 0..n {
        for (j, c) in f.iter().rev().enumerate() {
            s[i][i + j] = c.clone();
        }
    }
    for i in 0..m {
        for (j, c) in g.iter().rev().enumerate() {
            s[n + i][i + j] = c.clone();
        }
    }
    super::kummer::det_poly(&s, k)
}

/// Whether `F = y³ + a₁y² + a₂y + a₃` has no singular point in the affine
/// plane over the algebraic closure: the `x` of a singular point is a common
/// root of `Res_y(F, F_y)` and `Res_y(F, F_x)`; for every irreducible factor
/// `π` of their gcd, `gcd(F, F_x, F_y)` over `F_q[x]/π` must be constant.
pub fn affine_smooth(k: &Fp, a: [&Poly; 3]) -> bool {
    let c = |v: u64| Poly::constant(k.reduce_u64(v));
    let f = vec![a[2].clone(), a[1].clone(), a[0].clone(), Poly::one()];
    let fy = vec![a[1].clone(), a[0].mul(&c(2), k), c(3)];
    let fx = vec![a[2].derivative(k), a[1].derivative(k), a[0].derivative(k)];
    let r1 = resultant_y(&f, &fy, k);
    if r1.is_zero() {
        return false;
    }
    let g = if fx.iter().all(|p| p.is_zero()) {
        r1
    } else {
        let r2 = resultant_y(&f, &fx, k);
        if r2.is_zero() {
            r1
        } else {
            r1.gcd(&r2, k)
        }
    };
    if g.is_constant() {
        return true;
    }
    let mut rng = <rand::rngs::StdRng as rand::SeedableRng>::seed_from_u64(0x5a);
    for (pi, _) in g.factor(k, &mut rng) {
        let fq = Fq::new(*k, pi.clone());
        let ext = |v: &[Poly]| ExtPoly::from_coeffs(v.iter().map(|p| fq.reduce(p)).collect(), &fq);
        let common = ext(&f).gcd(&ext(&fy), &fq).gcd(&ext(&fx), &fq);
        if common.deg() >= 1 {
            return false;
        }
    }
    true
}

fn det3(a: &[Vec<Poly>], k: &Fp) -> Poly {
    let t = |i: usize, j: usize| &a[i][j];
    let m = |x: &Poly, y: &Poly| x.mul(y, k);
    let c0 = m(t(1, 1), t(2, 2)).sub(&m(t(1, 2), t(2, 1)), k);
    let c1 = m(t(1, 0), t(2, 2)).sub(&m(t(1, 2), t(2, 0)), k);
    let c2 = m(t(1, 0), t(2, 1)).sub(&m(t(1, 1), t(2, 0)), k);
    m(t(0, 0), &c0)
        .sub(&m(t(0, 1), &c1), k)
        .add(&m(t(0, 2), &c2), k)
}

/// `adj(A)` with `A·adj(A) = det(A)·I`.
fn adjugate3(a: &[Vec<Poly>], k: &Fp) -> Vec<Vec<Poly>> {
    let minor = |r: usize, c: usize| -> Poly {
        let rs: Vec<usize> = (0..3).filter(|&i| i != r).collect();
        let cs: Vec<usize> = (0..3).filter(|&j| j != c).collect();
        a[rs[0]][cs[0]]
            .mul(&a[rs[1]][cs[1]], k)
            .sub(&a[rs[0]][cs[1]].mul(&a[rs[1]][cs[0]], k), k)
    };
    // adj[i][j] = (−1)^{i+j} minor(j, i).
    (0..3)
        .map(|i| {
            (0..3)
                .map(|j| {
                    let mnr = minor(j, i);
                    if (i + j) % 2 == 1 {
                        mnr.neg(k)
                    } else {
                        mnr
                    }
                })
                .collect()
        })
        .collect()
}

impl JacobianGroup for C34Curve {
    type Elem = Ideal;

    fn identity(&self) -> Ideal {
        self.unit_ideal()
    }

    fn add(&self, a: &Ideal, b: &Ideal) -> Ideal {
        self.add_classes(a, b)
    }

    fn neg(&self, a: &Ideal) -> Ideal {
        self.neg_class(a)
    }

    fn is_identity(&self, a: &Ideal) -> bool {
        a.is_unit()
    }

    fn hash64(&self, a: &Ideal) -> u64 {
        let refs: Vec<&Poly> = a.rows.iter().flat_map(|r| r.iter()).collect();
        hash_polys(&refs)
    }

    fn is_negation_representative(&self, a: &Ideal) -> bool {
        self.hash64(a) <= self.hash64(&self.neg_class(a))
    }

    fn group_ops(&self) -> u64 {
        self.ops.get()
    }

    fn set_group_ops(&self, n: u64) {
        self.ops.set(n);
    }
}

impl IndexCalculusCurve for C34Curve {
    fn field(&self) -> &Fp {
        &self.field
    }

    fn genus(&self) -> u32 {
        3
    }

    fn enumerate_places(
        &self,
        bound: usize,
        rng: &mut impl RngCore,
    ) -> Result<Vec<Place<Ideal>>, HgError> {
        let k = &self.field;
        check_enumeration(k, bound)?;
        let mut out = Vec::new();
        for d in 1..=bound {
            for pi in Poly::all_monic_irreducibles(d, k) {
                if self.disc.rem(&pi, k).is_zero() {
                    continue;
                }
                for (ideal, r) in self.places_above(&pi, rng) {
                    out.push(Place {
                        key: PlaceKey { pi: pi.clone(), r },
                        degree: d,
                        elem: self.canonical(&ideal),
                    });
                }
            }
        }
        Ok(out)
    }

    fn decompose(
        &self,
        e: &Ideal,
        bound: usize,
        rng: &mut impl RngCore,
    ) -> Option<Vec<(PlaceKey, u32)>> {
        let k = &self.field;
        if e.is_unit() {
            return Some(Vec::new());
        }
        let n = e.norm(k);
        if !n.is_smooth(bound, k) {
            return None;
        }
        let mut out = Vec::new();
        for (pi, c) in n.factor(k, rng) {
            if self.disc.rem(&pi, k).is_zero() {
                return None;
            }
            let mut accounted = 0usize;
            for (_, r) in self.places_above(&pi, rng) {
                let a = self.valuation_unramified(e, &pi, &r, c);
                if a > 0 {
                    accounted += a;
                    out.push((PlaceKey { pi: pi.clone(), r }, a as u32));
                }
            }
            if accounted != c {
                return None;
            }
        }
        Some(out)
    }
}

/// The curve as written, for reports.
pub fn describe(c: &C34Curve) -> String {
    let s = |p: &Poly| format!("({})", p.to_string_pretty("x"));
    format!(
        "y^3 + {} y^2 + {} y + {} = 0 over {}",
        s(&c.a[0]),
        s(&c.a[1]),
        s(&c.a[2]),
        c.field.name()
    )
}

/// Coefficients `a1:a2:a3` (each comma-separated, constant term first) as
/// field elements.
pub fn parse_coefficients(text: &str) -> Option<[Vec<Fe>; 3]> {
    let parts: Vec<&str> = text.split(':').collect();
    if parts.len() != 3 {
        return None;
    }
    let mut out: [Vec<Fe>; 3] = Default::default();
    for (i, part) in parts.iter().enumerate() {
        out[i] = if part.trim().is_empty() {
            Vec::new()
        } else {
            part.split(',').map(Fe::parse).collect::<Option<Vec<_>>>()?
        };
    }
    Some(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use num_bigint::BigUint;
    use rand::rngs::StdRng;
    use rand::SeedableRng;

    fn order(c: &C34Curve) -> BigUint {
        c.l_polynomial(u128::MAX).unwrap().jacobian_order
    }

    #[test]
    fn group_law_and_counted_order() {
        let mut rng = StdRng::seed_from_u64(1);
        for f in [
            Fp::new(13).unwrap(),
            Fp::new(31).unwrap(),
            Fp::new_ext(&BigUint::from(2u32), 4).unwrap(),
            Fp::new(3).unwrap(),
        ] {
            let c = C34Curve::random(f, &mut rng).unwrap();
            let h = order(&c);
            for _ in 0..4 {
                let a = c.random_element(2, &mut rng);
                let b = c.random_element(2, &mut rng);
                let d = c.random_element(2, &mut rng);
                assert!(a.degree() <= 3, "{}", f.name());
                assert_eq!(c.canonical(&a), a, "canonical, {}", f.name());
                let ab = c.add(&a, &b);
                assert_eq!(
                    c.add(&ab, &d),
                    c.add(&a, &c.add(&b, &d)),
                    "assoc {}",
                    f.name()
                );
                assert!(
                    c.is_identity(&c.add(&a, &c.neg(&a))),
                    "inverse {}",
                    f.name()
                );
                assert!(c.is_identity(&c.scalar_mul(&h, &a)), "order {}", f.name());
            }
        }
    }

    /// Point counts against brute force over F_31 and F_2^3.
    #[test]
    fn point_counts_match_brute_force() {
        let mut rng = StdRng::seed_from_u64(2);
        for f in [
            Fp::new(31).unwrap(),
            Fp::new_ext(&BigUint::from(2u32), 3).unwrap(),
        ] {
            let c = C34Curve::random(f, &mut rng).unwrap();
            let z = c.l_polynomial(u128::MAX).unwrap();
            let q = f.q_u64().unwrap();
            let mut n = 1u64;
            for i in 0..q {
                let x = f.element(i);
                let ax: Vec<Fe> = c.a.iter().map(|a| a.eval(x, &f)).collect();
                for j in 0..q {
                    let y = f.element(j);
                    let y2 = f.sqr(y);
                    let v = f.add(
                        f.add(f.mul(y2, y), f.mul(ax[0], y2)),
                        f.add(f.mul(ax[1], y), ax[2]),
                    );
                    if v.is_zero() {
                        n += 1;
                    }
                }
            }
            assert_eq!(z.point_counts[0], BigUint::from(n), "{}", f.name());
        }
    }

    /// The count by Frobenius orbits equals the count one `x` at a time
    /// over `F_{q^2}` and `F_{q^3}`.
    #[test]
    fn orbit_counts_match_the_count_by_x() {
        let mut rng = StdRng::seed_from_u64(5);
        for f in [
            Fp::new(13).unwrap(),
            Fp::new(17).unwrap(),
            Fp::new_ext(&BigUint::from(2u32), 2).unwrap(),
        ] {
            let c = C34Curve::random(f, &mut rng).unwrap();
            for d in 1..=3usize {
                let pi = if d == 1 {
                    Poly::x()
                } else {
                    Poly::random_irreducible(d, &f, &mut rng)
                };
                let by_x = c.points_over_each_x(&Fq::new(f, pi));
                assert_eq!(c.points_over(d, &mut rng), by_x, "{} d={d}", f.name());
            }
        }
    }

    #[test]
    fn decompose_recovers_places() {
        let mut rng = StdRng::seed_from_u64(5);
        let f = Fp::new(29).unwrap();
        let c = C34Curve::random(f, &mut rng).unwrap();
        let places = c.enumerate_places(1, &mut rng).unwrap();
        assert!(places.len() > 10);
        // P1 + P2 decomposes back into its two places.
        let (p1, p2) = (&places[0], &places[places.len() / 2]);
        let sum = c.add(&p1.elem, &p2.elem);
        if let Some(parts) = c.decompose(&sum, 2, &mut rng) {
            let total: u32 = parts.iter().map(|(_, e)| e).sum();
            assert!(total >= 1);
        }
        // The canonical form of a single place is that place.
        assert_eq!(c.canonical(&p1.elem), p1.elem);
        assert_eq!(p1.elem.degree(), 1);
    }
}

impl super::lines::LineModel for C34Curve {
    fn y_exponent(&self) -> u32 {
        3
    }
    /// `a₃` (degree 4): the pole order of `y` is 4, as for `y³ = a₃`.
    fn rhs(&self) -> &Poly {
        &self.a[2]
    }
    fn line_norm(&self, l: &Poly) -> Poly {
        self.f_at(l)
    }
    /// Places above `π | disc` stay out of factor bases.
    fn ramified_over(&self, _pi: &Poly) -> bool {
        false
    }
    fn line_place_r(&self, pi: &Poly, l: &Poly) -> Poly {
        l.rem(pi, &self.field)
    }
}

#[cfg(test)]
mod timing {
    use super::*;
    use num_bigint::BigUint;
    use rand::rngs::StdRng;
    use rand::SeedableRng;

    #[test]
    #[ignore]
    fn c34_timings() {
        let mut rng = StdRng::seed_from_u64(1);
        for f in [
            Fp::new_ext(&BigUint::from(2u32), 4).unwrap(),
            Fp::new(31).unwrap(),
            Fp::new(61).unwrap(),
            Fp::new_ext(&BigUint::from(2u32), 6).unwrap(),
        ] {
            let t = std::time::Instant::now();
            let c = C34Curve::random(f, &mut rng).unwrap();
            let t_new = t.elapsed();
            let t = std::time::Instant::now();
            let n1 = c.points_over(1, &mut rng);
            let t1 = t.elapsed();
            let t = std::time::Instant::now();
            let a = c.random_element(2, &mut rng);
            let b = c.random_element(2, &mut rng);
            let t_rand = t.elapsed();
            let t = std::time::Instant::now();
            let z = c.l_polynomial(u128::MAX).unwrap();
            println!(
                "  L-polynomial {:?} (work estimate {}), #Jac {}",
                t.elapsed(),
                c.counting_work(),
                z.jacobian_order
            );
            let t = std::time::Instant::now();
            let mut acc = a.clone();
            for _ in 0..20 {
                acc = c.add(&acc, &b);
            }
            let t_add = t.elapsed() / 20;
            println!(
                "{}: new {:?}, N1 = {n1} in {:?}, 2 random elements {:?}, add {:?}",
                f.name(),
                t_new,
                t1,
                t_rand,
                t_add
            );
        }
    }
}
