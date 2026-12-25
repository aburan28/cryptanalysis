//! Folding a curve automorphism into the index-calculus factor base.
//!
//! A one-point model carries a group automorphism `σ` that fixes the point
//! at infinity: the hyperelliptic involution `ι : (x, y) ↦ (x, −y − h)` on
//! `y² + h y = f` (order 2), and the cover automorphism `τ : (x, y) ↦
//! (x, ζ_m y)` on a superelliptic model `y^m = F` when `ζ_m ∈ F_q`
//! (order `m`). `σ` permutes the factor-base places in orbits `{σ^i P}`,
//! and on the prime-order subgroup `⟨D₁⟩` it acts as multiplication by an
//! `m`-th root of unity `λ`, so
//!
//! ```text
//!     y_{σ^i P} = λ^i · y_P        (mod N).
//! ```
//!
//! Hence every orbit `{P, σP, …, σ^{t−1}P}` needs only **one** column: a
//! place `σ^i P` used with coefficient `c` contributes `c · λ^i (mod N)` to
//! the representative's column. Folding shrinks the linear system by the
//! orbit size — up to `×2` for hyperelliptic curves (`λ = −1`) and up to
//! `×m` for the plane quartics (Picard `y³ = f`, `y⁴ = f`) — which is where
//! the quadratic linear-algebra phase dominates the cost. The recovered
//! logarithm is still verified by a scalar multiplication, so an invalid
//! fold can never pass as a result.
//!
//! The eigenvalue `λ` is read off from `σ(D₁) = [λ]D₁` by testing the
//! `m`-th roots of unity modulo `N`; if none matches (for example `σ` is
//! not `F_q`-rational, or it does not act as a scalar on the subgroup),
//! folding is declined and the caller runs the unfolded solve. Everything
//! here measures and verifies; no speed claim. `[pcc:unverified]`.

use std::collections::HashMap;

use num_bigint::BigUint;
use num_integer::Integer;
use num_traits::{One, Zero};

use super::c34::C34Curve;
use super::cantor::{Divisor, HyperellipticCurve};
use super::fp::{Fe, Fp};
use super::ic::{FactorBase, PlaceKey};
use super::kummer::SuperellipticCurve;
use super::pipeline::IndexCalculusCurveExt;
use super::poly::Poly;
use super::rho::mod_inverse;

use super::sparse::WeightedRelation;
use super::{HgError, JacobianGroup};

/// A curve automorphism `σ` used to fold the factor base.
pub trait Foldable: IndexCalculusCurveExt {
    /// Order of `σ` (`1` means no folding automorphism is available).
    fn fold_order(&self) -> u32 {
        1
    }
    /// `σ` applied to a place key, or `None` when `σ` is not available or
    /// not `F_q`-rational.
    fn fold_key(&self, _key: &PlaceKey) -> Option<PlaceKey> {
        None
    }
    /// `σ` applied to a group element.
    fn fold_elem(&self, e: &Self::Elem) -> Self::Elem {
        e.clone()
    }
    /// The order-14 fold `σ = ι∘ρ`, `(x, y) ↦ (ζ₇x, −y)` for point decomposition,
    /// when this curve is `y² = f(x)` with `f(ζ₇x) = f(x)` and `σ` acts on the
    /// prime-order subgroup `⟨D₁⟩` as a primitive 14th root of unity mod `n`;
    /// otherwise the reason it does not apply.
    fn orbit_fold(&self, _n: &BigUint, _d1: &Self::Elem) -> Result<super::orbit::OrbitFold, String> {
        Err("this curve model has no x-scaling automorphism of order 7".into())
    }
    /// `ρ(e)` for `ρ = ι∘σ : (x, y) ↦ (ζ₇x, y)` (order 7), the map the class
    /// walk of `--rho-automorphism` applies; only called when
    /// [`Foldable::orbit_fold`] succeeded.
    fn orbit_rho_map(&self, _of: &super::orbit::OrbitFold, e: &Self::Elem) -> Self::Elem {
        e.clone()
    }
    /// Order of the prime-subfield Frobenius endomorphism `Frob_p` when the
    /// curve is defined over `F_p` and considered over `F_{p^k}` (`k >= 2`);
    /// `1` when Frobenius folding does not apply (`G8-C`).
    fn frobenius_order(&self) -> u32 {
        1
    }
    /// `Frob_p` applied to a place key, or `None` when not subfield-defined.
    fn frobenius_key(&self, _key: &PlaceKey) -> Option<PlaceKey> {
        None
    }
    /// `Frob_p` applied to a group element, or `None` when not subfield-defined.
    fn frobenius_elem(&self, _e: &Self::Elem) -> Option<Self::Elem> {
        None
    }
}

fn poly_frobenius(p: &Poly, k: &Fp) -> Poly {
    let c: Vec<Fe> = p.c.iter().map(|&a| k.frobenius(a)).collect();
    Poly::from_fe(c, k)
}

fn poly_is_subfield(p: &Poly, k: &Fp) -> bool {
    p.c.iter().all(|&a| k.frobenius(a) == a)
}

// ── The automorphism per model ─────────────────────────────────────────

impl Foldable for HyperellipticCurve {
    fn fold_order(&self) -> u32 {
        2
    }

    fn fold_key(&self, key: &PlaceKey) -> Option<PlaceKey> {
        // ι: v ↦ −v (odd model) or −(v + h) (Artin–Schreier model).
        let k = &self.field;
        let v = if self.h.is_zero() {
            key.r.neg(k)
        } else {
            key.r.add(&self.h, k).neg(k)
        };
        Some(PlaceKey {
            pi: key.pi.clone(),
            r: v.rem(&key.pi, k),
        })
    }

    fn fold_elem(&self, e: &<Self as JacobianGroup>::Elem) -> <Self as JacobianGroup>::Elem {
        self.neg(e)
    }

    fn orbit_fold(
        &self,
        n: &BigUint,
        d1: &<Self as JacobianGroup>::Elem,
    ) -> Result<super::orbit::OrbitFold, String> {
        super::orbit::OrbitFold::detect(self, n, d1)
    }

    fn orbit_rho_map(
        &self,
        of: &super::orbit::OrbitFold,
        e: &<Self as JacobianGroup>::Elem,
    ) -> <Self as JacobianGroup>::Elem {
        self.neg(&of.sigma(&self.field, e))
    }

    fn frobenius_order(&self) -> u32 {
        let k = &self.field;
        let deg = k.degree();
        if deg >= 2 && poly_is_subfield(&self.f, k) && poly_is_subfield(&self.h, k) {
            deg
        } else {
            1
        }
    }

    fn frobenius_key(&self, key: &PlaceKey) -> Option<PlaceKey> {
        if self.frobenius_order() < 2 {
            return None;
        }
        let k = &self.field;
        Some(PlaceKey {
            pi: poly_frobenius(&key.pi, k),
            r: poly_frobenius(&key.r, k),
        })
    }

    fn frobenius_elem(
        &self,
        e: &<Self as JacobianGroup>::Elem,
    ) -> Option<<Self as JacobianGroup>::Elem> {
        if self.frobenius_order() < 2 {
            return None;
        }
        let k = &self.field;
        Some(Divisor {
            u: poly_frobenius(&e.u, k),
            v: poly_frobenius(&e.v, k),
        })
    }
}

impl Foldable for C34Curve {
    // A general C3,4 quartic y³ + a₁y² + a₂y + a₃ = 0 carries no y ↦ ζy
    // automorphism (a₁, a₂ ≠ 0), so there is nothing to fold.
}

impl Foldable for super::quartic::QuarticCurve {
    // A general smooth plane quartic F(X, Y, Z) = 0 carries no distinguished
    // automorphism, so there is nothing to fold (the default fold_order = 1).
}

impl SuperellipticCurve {
    /// A primitive `m`-th root of unity in `F_q`, and its powers `ζ^0..ζ^{m−1}`,
    /// when `m | q − 1` and the field is small enough to find a generator
    /// cheaply; `None` otherwise.
    fn zeta_powers(&self) -> Option<Vec<Fe>> {
        let k = &self.field;
        let m = self.m as u64;
        // Only attempt where a generator is cheap (toy index-calculus range).
        let q = k.q_u64()?;
        if q > (1u64 << 32) {
            return None;
        }
        let qm1 = BigUint::from(q - 1);
        let mb = BigUint::from(m);
        if (&qm1 % &mb) != BigUint::zero() {
            return None;
        }
        let g = k.primitive_root();
        let zeta = k.pow_big(g, &(&qm1 / &mb));
        if zeta.is_one() {
            return None;
        }
        let mut pows = Vec::with_capacity(self.m as usize);
        let mut cur = k.reduce_u64(1);
        for _ in 0..self.m {
            pows.push(cur);
            cur = k.mul(cur, zeta);
        }
        Some(pows)
    }
}

impl Foldable for SuperellipticCurve {
    fn fold_order(&self) -> u32 {
        if self.zeta_powers().is_some() {
            self.m
        } else {
            1
        }
    }

    fn fold_key(&self, key: &PlaceKey) -> Option<PlaceKey> {
        // The automorphism folded on group elements is `scale_y` (scaling
        // the j-th coordinate by ζ^j), whose action on the ideal
        // `(π, y − r)` sends it to `(π, y − ζ^{−1} r)` — the pullback. The
        // place key must move the same way, so a place with y-root `r` maps
        // to the one with y-root `ζ^{−1} r = ζ^{m−1} r`.
        let k = &self.field;
        let pows = self.zeta_powers()?;
        let zeta_inv = *pows.get(self.m as usize - 1)?;
        Some(PlaceKey {
            pi: key.pi.clone(),
            r: key.r.mul_scalar(zeta_inv, k).rem(&key.pi, k),
        })
    }

    fn fold_elem(&self, e: &<Self as JacobianGroup>::Elem) -> <Self as JacobianGroup>::Elem {
        match self.zeta_powers() {
            Some(pows) => self.scale_y(e, &pows),
            None => e.clone(),
        }
    }
}

// ── The fold plan ────────────────────────────────────────────────────────

/// The result of folding: how every factor-base column maps to an orbit
/// representative, and the eigenvalue `λ` with its powers.
#[derive(Clone, Debug)]
pub struct FoldPlan {
    pub order: u32,
    /// Number of representative columns after folding.
    pub reps: usize,
    pub original_columns: usize,
    pub lambda: BigUint,
    /// `λ^i mod N`, `i = 0..order`.
    lambda_pow: Vec<BigUint>,
    /// `orig column → Some((representative column, i))` with `P = σ^i(rep)`,
    /// or `None` when a stabilized orbit has `λ^s ≠ 1 (mod N)` (forcing its
    /// projection onto `⟨D₁⟩` to be `0`).
    col_map: Vec<Option<(usize, usize)>>,
    /// Orbit-size histogram (`orbit_hist[s]` orbits of size `s`).
    pub orbit_hist: Vec<usize>,
}

/// `d`-th roots of unity modulo the prime `n` (`d = gcd(order, n − 1)`),
/// found without factoring `n − 1`.
fn roots_of_unity(n: &BigUint, order: u32) -> Vec<BigUint> {
    let one = BigUint::one();
    let nm1 = n - &one;
    let d = nm1.gcd(&BigUint::from(order)); // number of order-th roots of unity
    if d <= one {
        return vec![one];
    }
    let du = d.to_u32_digits()[0];
    let exp = &nm1 / &d;
    // Primes dividing d (d ≤ order ≤ a few), for an order check.
    let mut dprimes = Vec::new();
    let mut dd = du;
    let mut p = 2u32;
    while p * p <= dd {
        if dd % p == 0 {
            dprimes.push(p);
            while dd % p == 0 {
                dd /= p;
            }
        }
        p += 1;
    }
    if dd > 1 {
        dprimes.push(dd);
    }
    // Find ω of exact order d.
    for a in 2u64..2000 {
        let omega = BigUint::from(a).modpow(&exp, n);
        if omega.is_one() {
            continue;
        }
        let exact = dprimes
            .iter()
            .all(|&r| omega.modpow(&BigUint::from(du / r), n) != one);
        if exact {
            let mut out = Vec::with_capacity(du as usize);
            let mut cur = one.clone();
            for _ in 0..du {
                out.push(cur.clone());
                cur = (&cur * &omega) % n;
            }
            return out;
        }
    }
    vec![one]
}

/// Build a fold plan for `curve`'s automorphism on `fb`, or `None` when no
/// valid fold is available (no automorphism, a missing conjugate place, or
/// no eigenvalue `λ` with `σ(D₁) = [λ]D₁`).
pub fn build_fold<C: Foldable>(
    curve: &C,
    fb: &FactorBase<C::Elem>,
    n: &BigUint,
    d1: &C::Elem,
) -> Option<FoldPlan> {
    let order = curve.fold_order();
    if order < 2 || fb.is_empty() {
        return None;
    }

    // Eigenvalue λ from σ(D₁) = [λ]D₁, tested over the roots of unity.
    let target = curve.fold_elem(d1);
    let mut lambda: Option<BigUint> = None;
    for cand in roots_of_unity(n, order) {
        if cand.is_one() {
            continue;
        }
        if curve.scalar_mul(&cand, d1) == target {
            lambda = Some(cand);
            break;
        }
    }
    let lambda = lambda?;
    let mut lambda_pow = Vec::with_capacity(order as usize);
    let mut cur = BigUint::one();
    for _ in 0..order {
        lambda_pow.push(cur.clone());
        cur = (&cur * &lambda) % n;
    }

    // Orbits of the places under σ.
    let len = fb.len();
    let mut col_map: Vec<Option<(usize, usize)>> = vec![None; len];
    let mut reps = 0usize;
    let mut orbit_hist = vec![0usize; order as usize + 1];
    for start in 0..len {
        if col_map[start].is_some() {
            continue;
        }
        // Walk the orbit start, σ(start), … until it returns to start.
        let mut orbit = vec![start];
        let mut cur = start;
        loop {
            let img = curve.fold_key(&fb.places[cur].key)?;
            let &j = fb.index.get(&img)?; // a conjugate place must be present
            if j == start {
                break;
            }
            if orbit.contains(&j) {
                // σ has smaller order on this orbit than expected; stop.
                break;
            }
            orbit.push(j);
            cur = j;
            if orbit.len() > order as usize {
                return None; // inconsistent orbit
            }
        }
        for (i, &place) in orbit.iter().enumerate() {
            col_map[place] = Some((reps, i));
        }
        orbit_hist[orbit.len()] += 1;
        reps += 1;
    }
    if col_map.iter().any(|entry| entry.is_none()) {
        return None;
    }

    Some(FoldPlan {
        order,
        reps,
        original_columns: len,
        lambda,
        lambda_pow,
        col_map,
        orbit_hist,
    })
}

/// Build a Frobenius-orbit fold plan (`G8-C`, `--frobenius-fold`) for a curve
/// defined over a proper subfield `F_p` and considered over `F_{p^k}` (`k >= 2`).
/// Verifies that `Frob_p(D₁) = [λ]D₁` for a `k`-th root of unity `λ mod N`
/// (including `λ = 1` for subfield-rational `D₁`); declines with a descriptive
/// reason on non-subfield curves or non-scalar `D₁` controls.
pub fn build_frobenius_fold<C: Foldable>(
    curve: &C,
    fb: &FactorBase<C::Elem>,
    n: &BigUint,
    d1: &C::Elem,
) -> Result<FoldPlan, String> {
    let order = curve.frobenius_order();
    if order < 2 {
        return Err("curve is not defined over a proper prime subfield".into());
    }
    if fb.is_empty() {
        return Err("empty factor base".into());
    }
    let target = curve
        .frobenius_elem(d1)
        .ok_or_else(|| "Frobenius map unavailable on this curve".to_string())?;
    let mut lambda: Option<BigUint> = None;
    for cand in roots_of_unity(n, order) {
        if curve.scalar_mul(&cand, d1) == target {
            lambda = Some(cand);
            break;
        }
    }
    let lambda = lambda.ok_or_else(|| {
        "Frobenius does not act as a scalar multiple on <D1> (non-eigenspace target)".to_string()
    })?;
    let mut lambda_pow = Vec::with_capacity(order as usize);
    let mut cur = BigUint::one();
    for _ in 0..order {
        lambda_pow.push(cur.clone());
        cur = (&cur * &lambda) % n;
    }

    let len = fb.len();
    let mut visited = vec![false; len];
    let mut col_map: Vec<Option<(usize, usize)>> = vec![None; len];
    let mut reps = 0usize;
    let mut orbit_hist = vec![0usize; order as usize + 1];
    for start in 0..len {
        if visited[start] {
            continue;
        }
        let mut orbit = vec![start];
        let mut cur_idx = start;
        loop {
            let img = curve
                .frobenius_key(&fb.places[cur_idx].key)
                .ok_or_else(|| "Frobenius key map unavailable".to_string())?;
            let &j = fb
                .index
                .get(&img)
                .ok_or_else(|| "factor base is not closed under Frobenius".to_string())?;
            if j == start {
                break;
            }
            if orbit.contains(&j) {
                return Err("inconsistent Frobenius orbit closure".into());
            }
            orbit.push(j);
            cur_idx = j;
            if orbit.len() > order as usize {
                return Err("Frobenius orbit exceeded extension degree".into());
            }
        }
        let sz = orbit.len();
        orbit_hist[sz] += 1;
        // If Frob^sz(P) = P and λ^sz != 1 (mod N), then (λ^sz - 1)·y_P ≡ 0 (mod N)
        // forces y_P ≡ 0 (mod N), so this orbit contributes zero to <D1>.
        let stab_ok = lambda_pow[sz % order as usize].is_one();
        for (i, &place) in orbit.iter().enumerate() {
            visited[place] = true;
            if stab_ok {
                col_map[place] = Some((reps, i));
            }
        }
        if stab_ok {
            reps += 1;
        }
    }

    if reps == 0 {
        return Err("all factor-base orbits have trivial projection onto <D1>".into());
    }

    Ok(FoldPlan {
        order,
        reps,
        original_columns: len,
        lambda,
        lambda_pow,
        col_map,
        orbit_hist,
    })
}

/// Exact rank modulo prime `n` of the homogeneous column part of `relations`
/// (ignoring `alpha`/`beta`), using sparse row-echelon elimination over `F_n`.
/// Used by `--rank-fold` (G2-C / G3-C) to check whether folded relations have
/// reached full representative rank `plan.reps`.
pub fn folded_rank_mod_n(
    relations: &[WeightedRelation],
    cols: usize,
    n: &BigUint,
) -> usize {
    if cols == 0 || relations.is_empty() {
        return 0;
    }
    // Pivot rows keyed by leading (smallest) column index; each pivot row is
    // normalized so its leading coefficient is 1 mod n.
    let mut pivots: HashMap<usize, Vec<(usize, BigUint)>> = HashMap::new();
    for rel in relations {
        let mut row: HashMap<usize, BigUint> = HashMap::new();
        for &(c, ref v) in &rel.coeffs {
            if c >= cols {
                continue;
            }
            let vm = v % n;
            if !vm.is_zero() {
                let e = row.entry(c).or_insert_with(BigUint::zero);
                *e = (&*e + &vm) % n;
            }
        }
        row.retain(|_, v| !v.is_zero());
        while let Some(&lead) = row.keys().min() {
            if let Some(piv) = pivots.get(&lead) {
                let factor = row.remove(&lead).expect("lead present");
                for &(pc, ref pv) in piv {
                    if pc == lead {
                        continue;
                    }
                    let sub = (&factor * pv) % n;
                    if sub.is_zero() {
                        continue;
                    }
                    let e = row.entry(pc).or_insert_with(BigUint::zero);
                    *e = if *e >= sub {
                        &*e - &sub
                    } else {
                        (&*e + n) - &sub
                    };
                    if e.is_zero() {
                        row.remove(&pc);
                    }
                }
            } else {
                let lead_val = row[&lead].clone();
                let Some(inv) = mod_inverse(&lead_val, n) else {
                    break;
                };
                let mut norm: Vec<(usize, BigUint)> = row
                    .into_iter()
                    .map(|(c, v)| (c, (v * &inv) % n))
                    .filter(|(_, v)| !v.is_zero())
                    .collect();
                norm.sort_unstable_by_key(|(c, _)| *c);
                pivots.insert(lead, norm);
                break;
            }
        }
        if pivots.len() == cols {
            break;
        }
    }
    pivots.len()
}

/// Fold ordinary relations into weighted relations over the representative
/// columns: a place `σ^i P` with integer coefficient `c` contributes
/// `c · λ^i (mod n)` to `P`'s representative column.
pub fn fold_relations(
    relations: &[super::ic::Relation],
    plan: &FoldPlan,
    n: &BigUint,
) -> Result<Vec<WeightedRelation>, HgError> {
    let mut out = Vec::with_capacity(relations.len());
    for r in relations {
        let mut acc: HashMap<usize, BigUint> = HashMap::new();
        for &(i, c) in &r.coeffs {
            let entry = *plan
                .col_map
                .get(i)
                .ok_or(HgError::Unsupported("relation column out of range for fold"))?;
            let Some((rep, idx)) = entry else {
                // Stabilized orbit forced to 0 mod N.
                continue;
            };
            // c mod n (c may be negative), times λ^idx.
            let c_mod = if c >= 0 {
                BigUint::from(c as u64) % n
            } else {
                n - (BigUint::from((-c) as u64) % n)
            };
            let term = (&c_mod * &plan.lambda_pow[idx]) % n;
            let e = acc.entry(rep).or_insert_with(BigUint::zero);
            *e = (&*e + &term) % n;
        }
        let coeffs: Vec<(usize, BigUint)> = acc
            .into_iter()
            .filter(|(_, v)| !v.is_zero())
            .collect();
        out.push(WeightedRelation {
            coeffs,
            alpha: r.alpha.clone(),
            beta: r.beta.clone(),
        });
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::highgenus::ic::Relation;

    /// `roots_of_unity(n, order)` returns exactly the `gcd(order, n−1)`
    /// roots of unity modulo the prime `n`, each a genuine root, all distinct.
    #[test]
    fn roots_of_unity_are_genuine_and_complete() {
        // n = 97, n − 1 = 96 = 2^5·3.
        let n = BigUint::from(97u32);
        for (order, want) in [(2u32, 2usize), (3, 3), (4, 4), (6, 6)] {
            let rs = roots_of_unity(&n, order);
            assert_eq!(rs.len(), want, "order {order}: count");
            let d = BigUint::from(gcd_u32(order, 96));
            for w in &rs {
                assert_eq!(w.modpow(&d, &n), BigUint::one(), "order {order}: w^d = 1");
            }
            let mut s = rs.clone();
            s.sort();
            s.dedup();
            assert_eq!(s.len(), want, "order {order}: distinct");
        }
    }

    /// With no root of the requested order (gcd = 1) only `1` is returned.
    #[test]
    fn roots_of_unity_trivial_without_a_divisor() {
        // n = 5, n − 1 = 4; order 3 shares no factor with 4.
        assert_eq!(roots_of_unity(&BigUint::from(5u32), 3), vec![BigUint::one()]);
    }

    fn gcd_u32(mut a: u32, mut b: u32) -> u32 {
        while b != 0 {
            (a, b) = (b, a % b);
        }
        a
    }

    /// A place `σ^i P` with coefficient `c` contributes `c·λ^i (mod n)` to its
    /// orbit representative's column, summed over the relation.
    #[test]
    fn fold_relations_weights_by_lambda_power() {
        let n = BigUint::from(97u32);
        let lambda = BigUint::from(96u32); // −1 mod 97
        let plan = FoldPlan {
            order: 2,
            reps: 2,
            original_columns: 3,
            lambda: lambda.clone(),
            lambda_pow: vec![BigUint::one(), lambda],
            // columns 0,1 share orbit (rep 0, positions 0,1); column 2 is rep 1.
            col_map: vec![Some((0, 0)), Some((0, 1)), Some((1, 0))],
            orbit_hist: vec![0, 1, 1],
        };
        let rel = Relation {
            coeffs: vec![(0, 3), (1, 5), (2, 2)],
            alpha: BigUint::from(7u32),
            beta: BigUint::zero(),
        };
        let folded = fold_relations(&[rel], &plan, &n).unwrap();
        assert_eq!(folded.len(), 1);
        let mut got = folded[0].coeffs.clone();
        got.sort_by_key(|(i, _)| *i);
        // rep 0: 3·λ^0 + 5·λ^1 = 3 − 5 = −2 ≡ 95; rep 1: 2·λ^0 = 2.
        assert_eq!(
            got,
            vec![(0, BigUint::from(95u32)), (1, BigUint::from(2u32))]
        );
        assert_eq!(folded[0].alpha, BigUint::from(7u32));
    }

    /// A relation supported on a single λ = −1 orbit as `P + P̄` folds to the
    /// trivial row `λ^0 + λ^1 = 0`, which is dropped.
    #[test]
    fn fold_relations_drops_a_canceling_orbit() {
        let n = BigUint::from(97u32);
        let lambda = BigUint::from(96u32);
        let plan = FoldPlan {
            order: 2,
            reps: 1,
            original_columns: 2,
            lambda: lambda.clone(),
            lambda_pow: vec![BigUint::one(), lambda],
            col_map: vec![Some((0, 0)), Some((0, 1))],
            orbit_hist: vec![0, 0, 1],
        };
        let rel = Relation {
            coeffs: vec![(0, 1), (1, 1)],
            alpha: BigUint::zero(),
            beta: BigUint::zero(),
        };
        let folded = fold_relations(&[rel], &plan, &n).unwrap();
        assert!(
            folded[0].coeffs.is_empty(),
            "a full ±1 orbit cancels to the trivial row"
        );
    }

    /// For a 3rd root of unity `ω`, folding `c·P` at orbit positions 0,1,2
    /// gives `c, c·ω, c·ω²`, and a balanced `P + σP + σ²P` cancels.
    #[test]
    fn fold_relations_cubic_orbit() {
        let n = BigUint::from(97u32); // 96 = 2^5·3, has a primitive cube root
        let omega = roots_of_unity(&n, 3)
            .into_iter()
            .find(|w| !w.is_one())
            .unwrap();
        let w2 = (&omega * &omega) % &n;
        let plan = FoldPlan {
            order: 3,
            reps: 1,
            original_columns: 3,
            lambda: omega.clone(),
            lambda_pow: vec![BigUint::one(), omega.clone(), w2.clone()],
            col_map: vec![Some((0, 0)), Some((0, 1)), Some((0, 2))],
            orbit_hist: vec![0, 0, 0, 1],
        };
        // 1 + ω + ω² = 0 for a primitive cube root, so this folds away.
        let rel = Relation {
            coeffs: vec![(0, 1), (1, 1), (2, 1)],
            alpha: BigUint::zero(),
            beta: BigUint::zero(),
        };
        assert!(fold_relations(&[rel], &plan, &n).unwrap()[0]
            .coeffs
            .is_empty());
    }

    #[test]
    fn folded_rank_mod_n_exact() {
        let n = BigUint::from(97u32);
        let mk = |v: &[(usize, u64)]| WeightedRelation {
            coeffs: v.iter().map(|&(c, w)| (c, BigUint::from(w))).collect(),
            alpha: BigUint::zero(),
            beta: BigUint::zero(),
        };
        // Row 2 = Row 0 + 2 * Row 1 -> rank 2.
        let rels = vec![
            mk(&[(0, 1), (1, 2), (2, 3)]),
            mk(&[(1, 5), (2, 7)]),
            mk(&[(0, 1), (1, 12), (2, 17)]),
        ];
        assert_eq!(folded_rank_mod_n(&rels, 3, &n), 2);
        // Add an independent 3rd row -> rank 3.
        let mut rels3 = rels;
        rels3.push(mk(&[(2, 1)]));
        assert_eq!(folded_rank_mod_n(&rels3, 3, &n), 3);
    }

    #[test]
    fn frobenius_fold_on_subfield_curve_and_non_scalar_decline() {
        use crate::highgenus::ic::build_factor_base;
        use rand::rngs::StdRng;
        use rand::SeedableRng;

        let mut rng = StdRng::seed_from_u64(88);
        let ext = Fp::new_ext(&BigUint::from(5u32), 2).unwrap();
        // Subfield-defined genus-2 curve y^2 = x^5 + x + 1 over F_5 lifted to F_{5^2}.
        let f_sub = Poly::from_coeffs(vec![1, 1, 0, 0, 0, 1], &ext);
        let curve = HyperellipticCurve::new(ext.clone(), f_sub).unwrap();
        assert_eq!(curve.frobenius_order(), 2);
        let fb = build_factor_base(&curve, 1, &mut rng).unwrap();
        let n = BigUint::from(101u32);

        // Subfield-rational divisor D1 = (x, 1): Frob(D1) = D1 => λ = 1 accepted.
        let d1_sub = curve.reduce(
            Poly::from_coeffs(vec![0, 1], &ext),
            Poly::from_coeffs(vec![1], &ext),
        );
        let plan = build_frobenius_fold(&curve, &fb, &n, &d1_sub).expect("subfield D1 folds");
        assert_eq!(plan.order, 2);
        assert_eq!(plan.lambda, BigUint::one());
        assert!(plan.reps < plan.original_columns, "orbits should fold columns");

        // Non-scalar control: pick a place over F_{5^2} \ F_5 where Frob(P) != ±P.
        let non_sub = fb
            .places
            .iter()
            .find(|pl| {
                let fp = curve.frobenius_elem(&pl.elem).unwrap();
                fp != pl.elem && fp != curve.neg(&pl.elem)
            })
            .expect("should have non-subfield place");
        let err = build_frobenius_fold(&curve, &fb, &n, &non_sub.elem).unwrap_err();
        assert!(
            err.contains("scalar"),
            "non-scalar control should decline cleanly: {err}"
        );

        // Non-subfield curve control: constant term in F_{5^2} \ F_5.
        let non_sub_fe = ext.element(5); // 0 + 1*t in F_{5^2}
        let f_ext = Poly::from_fe(
            vec![non_sub_fe, Fe::ONE, Fe::ZERO, Fe::ZERO, Fe::ZERO, Fe::ONE],
            &ext,
        );
        let curve_ext = HyperellipticCurve::new(ext, f_ext).unwrap();
        assert_eq!(curve_ext.frobenius_order(), 1);
        let err2 = build_frobenius_fold(&curve_ext, &fb, &n, &d1_sub).unwrap_err();
        assert!(err2.contains("subfield"), "{err2}");
    }
}
