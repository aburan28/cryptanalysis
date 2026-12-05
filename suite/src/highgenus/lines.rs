//! Line and interpolation relations (Diem's plane-curve relations, and their
//! hyperelliptic analogue) for one-point models `y^m = F(x)`, `deg F = n`,
//! `gcd(m, n) = 1`: hyperelliptic curves (`m = 2`, the Cantor engine) and
//! superelliptic curves (the ideal engine), plane quartics among them
//! (Picard curves `y³ = F₄(x)` and `y⁴ = F₃(x)`, genus 3).
//!
//! ## The relation
//!
//! For `L ∈ F_p[x]` of degree `ℓ`, the function `y − L(x)` has its only pole
//! at `∞`, of order `d = max(mℓ, n)` (`ord_∞ x = −m`, `ord_∞ y = −n`, and
//! `mℓ ≠ n` because `gcd(m, n) = 1`). Its norm is
//! `N(y − L) = ∏_ζ (ζy − L) = ±(L^m − F)`, of degree `d`. For an
//! irreducible factor `π` of `N` with `π ∤ F`, the only place above `π` on
//! which `y − L` vanishes is `(π, y − (L mod π))`, of residue degree one
//! over `π`, so it carries the whole `π`-valuation of `N`; above `π | F`
//! there is one (totally ramified) place. Hence, when `N` factors over
//! places in the factor base,
//!
//! ```text
//!     Σ_π v_π(N) · [P_π − deg π · ∞] = [div(y − L)] = 0     in Pic⁰(C),
//! ```
//!
//! a homogeneous relation (`α = β = 0`) whose support is the zeros of one
//! function: no group operation is spent to find it.
//!
//! ## Why it helps on plane models
//!
//! Prescribing places of total degree `ℓ + 1` (CRT: `L ≡ r_i mod π_i`)
//! leaves a residual of degree `r(ℓ) = max(mℓ, n) − ℓ − 1` that must split
//! over the factor base. A random reduced divisor has degree `g`, so the
//! walk needs a degree-`g` polynomial to split. For `m = 2` the best `ℓ` is
//! `g` and `r = g`: the same smoothness as the walk, but without the group
//! operation. For plane quartics (`(m, n) = (3, 4)` or `(4, 3)`) lines
//! through two factor-base points leave `r = 2 = g − 1`, a split
//! probability of about `1/2` rather than `1/6` — Diem's observation, the
//! source of the `Õ(q)` (rather than `Õ(q^{4/3})`) bound for
//! non-hyperelliptic genus 3 with double large primes. For other
//! superelliptic models [`best_line_degree`] picks the `ℓ` that minimizes
//! `r`; the trigonal `y³ = F` with `n ≫ 3` gets `r ≈ 2g/3`.
//!
//! ## Vertical relations
//!
//! `div(π(x)) = Σ_{P | π} e_P f_P P − m·deg π·∞`. When every place above
//! `π` is in the factor base — `π` totally split (`m` places of residue
//! degree one) or ramified (one place, `e = m`) — this is a free relation:
//! `Σ_P [P] = 0`, respectively `m·[P] = 0`. [`vertical_relations`] lists
//! them; for hyperelliptic curves they say `[P̄] = −[P]`.
//!
//! Everything here measures and verifies; no speed claim.
//! `[pcc:unverified]`.

use std::collections::{HashMap, HashSet};

use num_bigint::BigUint;
use num_traits::Zero;
use rand::RngCore;

use super::cantor::HyperellipticCurve;
use super::ic::{resolve_places, FactorBase, IndexCalculusCurve, LargePrimes, PlaceKey, Relation};
use super::kummer::SuperellipticCurve;
use super::poly::Poly;
use super::HgError;

/// A curve with a one-point plane model `y^m = F(x)`.
pub trait LineModel: IndexCalculusCurve {
    /// The exponent `m` of `y`.
    fn y_exponent(&self) -> u32;
    /// The right-hand side `F` (degree `n`, coprime to `m`).
    fn rhs(&self) -> &Poly;
    /// `n = deg F`.
    fn rhs_degree(&self) -> usize {
        self.rhs().degree().unwrap_or(0)
    }
    /// `h(x)` of a hyperelliptic `y² + h y = F` when nonzero.
    fn h_poly(&self) -> Option<&Poly> {
        None
    }
    /// `±N(y − L)`: `L^m − F`.
    fn line_norm(&self, l: &Poly) -> Poly {
        norm_of_line(l, self.y_exponent(), self.rhs(), self.field())
    }
    /// Whether the places above `π` are ramified (one place, `e = m`).
    fn ramified_over(&self, pi: &Poly) -> bool {
        self.rhs().rem(pi, self.field()).is_zero()
    }
    /// The key `r` of the place above `π | N(y − L)` where `y − L`
    /// vanishes: `0` at a ramified place of the Kummer model, `L mod π`
    /// otherwise.
    fn line_place_r(&self, pi: &Poly, l: &Poly) -> Poly {
        if self.ramified_over(pi) {
            Poly::zero()
        } else {
            l.rem(pi, self.field())
        }
    }
    /// A pseudo-place of the factor base carrying the class of the polar
    /// divisor, for models whose divisor at infinity is not a multiple of
    /// one rational point (the general plane quartic: `κ = [4P₀ − K]`).
    /// It is never prescribed and never grouped into a vertical relation.
    fn polar_place(&self) -> Option<PlaceKey> {
        None
    }
    /// Its coefficient in the relation of a function whose norm has degree
    /// `norm_degree` (`0` without a polar place).
    fn polar_coefficient(&self, _norm_degree: usize) -> i64 {
        0
    }
}

impl LineModel for HyperellipticCurve {
    fn y_exponent(&self) -> u32 {
        2
    }
    fn rhs(&self) -> &Poly {
        &self.f
    }
    fn h_poly(&self) -> Option<&Poly> {
        (!self.h.is_zero()).then_some(&self.h)
    }
    /// `(y − L)(−h − y − L) = −(f − hL − L²)`: the norm is `L² + hL − f`.
    fn line_norm(&self, l: &Poly) -> Poly {
        let k = &self.field;
        let mut r = l.sqr(k);
        if !self.h.is_zero() {
            r = r.add(&self.h.mul(l, k), k);
        }
        r.sub(&self.f, k)
    }
    /// Ramified above `π` when `π | 4f + h²` (odd characteristic) or
    /// `π | h` (characteristic 2).
    fn ramified_over(&self, pi: &Poly) -> bool {
        let k = &self.field;
        if self.h.is_zero() {
            return self.f.rem(pi, k).is_zero();
        }
        if k.char_two() {
            return self.h.rem(pi, k).is_zero();
        }
        let disc = self.f.mul_scalar(k.reduce_u64(4), k).add(&self.h.sqr(k), k);
        disc.rem(pi, k).is_zero()
    }
    /// Places are keyed by `v mod π`, ramified ones included.
    fn line_place_r(&self, pi: &Poly, l: &Poly) -> Poly {
        l.rem(pi, &self.field)
    }
}

impl LineModel for SuperellipticCurve {
    fn y_exponent(&self) -> u32 {
        self.m
    }
    fn rhs(&self) -> &Poly {
        &self.big_f
    }
}

/// Residual degree `r(ℓ) = max(mℓ, n) − ℓ − 1` of a function `y − L`,
/// `deg L = ℓ`, through prescribed places of total degree `ℓ + 1`.
pub fn residual_degree(m: u32, n: usize, ell: usize) -> usize {
    (m as usize * ell).max(n).saturating_sub(ell + 1)
}

/// The interpolation degree `ℓ ∈ 1..=n` that minimizes the residual degree
/// (smallest `ℓ` on ties), with that residual degree. `ℓ = 0` (horizontal
/// lines `y = c`) is left out: there are only `p` of them, too few to fill
/// a factor base.
pub fn best_line_degree(m: u32, n: usize) -> (usize, usize) {
    (1..=n.max(1))
        .map(|ell| (ell, residual_degree(m, n, ell)))
        .min_by_key(|&(ell, r)| (r, ell))
        .expect("non-empty range")
}

/// Parameters of a line-relation search.
#[derive(Clone, Debug)]
pub struct LineParams {
    /// Interpolation degree `ℓ` (`deg L ≤ ℓ`); `None` = [`best_line_degree`].
    pub degree: Option<usize>,
    /// Largest degree of a prescribed place (`≤` the factor-base bound).
    pub prescribed_max_degree: usize,
    /// Give up after this many candidate functions.
    pub max_trials: u64,
}

impl Default for LineParams {
    fn default() -> Self {
        Self {
            degree: None,
            prescribed_max_degree: 1,
            max_trials: 50_000_000,
        }
    }
}

/// Counters of a line-relation search.
#[derive(Clone, Debug, Default, serde::Serialize)]
pub struct LineStats {
    pub degree: usize,
    pub residual_degree: usize,
    /// Candidate functions `y − L` tried.
    pub trials: u64,
    /// Residuals that were smooth at the factor-base bound.
    pub smooth: u64,
    /// Smooth functions with a place outside a reduced factor base.
    pub outside_factor_base: u64,
    pub duplicates: u64,
    /// Candidates abandoned because the prescribed places could not be
    /// chosen (too few distinct `π` of small degree).
    pub degenerate: u64,
    pub exhausted: bool,
    /// The search stopped because new relations stopped appearing (every
    /// smooth function was a duplicate): the family of lines is used up.
    pub stalled: bool,
}

impl LineStats {
    pub fn smooth_rate(&self) -> f64 {
        if self.trials == 0 {
            0.0
        } else {
            self.smooth as f64 / self.trials as f64
        }
    }
}

/// The free vertical relations of the factor base (see the module docs).
pub fn vertical_relations<C: LineModel>(curve: &C, fb: &FactorBase<C::Elem>) -> Vec<Relation> {
    let m = curve.y_exponent() as usize;
    let mut by_pi: HashMap<&Poly, Vec<usize>> = HashMap::new();
    for (i, place) in fb.places.iter().enumerate() {
        by_pi.entry(&place.key.pi).or_default().push(i);
    }
    let mut out = Vec::new();
    let polar = curve.polar_place();
    let mut keys: Vec<&Poly> = by_pi
        .keys()
        .copied()
        .filter(|pi| polar.as_ref().is_none_or(|k| &k.pi != *pi))
        .collect();
    keys.sort_by(|a, b| (a.degree(), &a.c).cmp(&(b.degree(), &b.c)));
    for pi in keys {
        let idx = &by_pi[pi];
        let ramified = curve.ramified_over(pi);
        let coeffs: Vec<(usize, i64)> = if ramified {
            if idx.len() != 1 {
                continue;
            }
            vec![(idx[0], m as i64)]
        } else if idx.len() == m {
            let mut v: Vec<(usize, i64)> = idx.iter().map(|&i| (i, 1)).collect();
            if let Some(key) = &polar {
                let c = curve.polar_coefficient(m * pi.degree().unwrap_or(0));
                match fb.index.get(key) {
                    Some(&j) if c != 0 => v.push((j, c)),
                    Some(_) => {}
                    None => continue,
                }
            }
            v.sort_unstable();
            v
        } else {
            continue;
        };
        out.push(Relation {
            coeffs,
            alpha: BigUint::zero(),
            beta: BigUint::zero(),
        });
    }
    // A place whose class is the identity (the base point of a model that
    // measures classes against a rational point, as the general plane
    // quartic does): the one-term relation. Without it every principal
    // relation obeys the degree balance of the polar term and the lattice
    // stays one short of full rank.
    for (i, place) in fb.places.iter().enumerate() {
        if curve.is_identity(&place.elem) {
            out.push(Relation {
                coeffs: vec![(i, 1)],
                alpha: BigUint::zero(),
                beta: BigUint::zero(),
            });
        }
    }
    out
}

/// Trials without a new relation after which the search is declared stalled.
pub const STALL_TRIALS: u64 = 200_000;
/// Smooth lines in a row that were all duplicates: the family is used up.
const STALL_DUPLICATES: u64 = 2_000;

/// `L^m − F`.
fn norm_of_line(l: &Poly, m: u32, f: &Poly, k: &super::fp::Fp) -> Poly {
    let mut acc = Poly::one();
    for _ in 0..m {
        acc = acc.mul(l, k);
    }
    acc.sub(f, k)
}

/// Collect `count` distinct line relations over `fb` (homogeneous rows).
///
/// Prescribed places are drawn from the factor-base places of degree
/// `≤ params.prescribed_max_degree` with pairwise distinct `π` and total
/// degree `ℓ + 1`; when that total cannot be met exactly the remaining
/// coefficients of `L` are random. A candidate is kept when `L^m − F`
/// factors over places of the factor base.
pub fn collect_line_relations<C: LineModel>(
    curve: &C,
    fb: &FactorBase<C::Elem>,
    count: usize,
    params: &LineParams,
    seen: &mut HashSet<Vec<(usize, i64)>>,
    mut lp: Option<&mut LargePrimes>,
    rng: &mut impl RngCore,
) -> Result<(Vec<Relation>, LineStats), HgError> {
    if fb.is_empty() {
        return Err(HgError::Unsupported("empty factor base"));
    }
    let k = curve.field();
    let m = curve.y_exponent();
    let n = curve.rhs_degree();
    let (best, _) = best_line_degree(m, n);
    let ell = params.degree.unwrap_or(best);
    let mut stats = LineStats {
        degree: ell,
        residual_degree: residual_degree(m, n, ell),
        ..Default::default()
    };
    let pres_max = params.prescribed_max_degree.max(1);
    let polar = curve.polar_place();
    let candidates: Vec<usize> = (0..fb.len())
        .filter(|&i| fb.places[i].degree <= pres_max)
        .filter(|&i| polar.as_ref() != Some(&fb.places[i].key))
        .collect();
    if candidates.is_empty() {
        return Err(HgError::Unsupported(
            "no factor-base place of a degree usable for prescribing",
        ));
    }
    let mut out = Vec::with_capacity(count);
    let bound = fb.bound;
    let mut since_new = 0u64;
    let mut duplicate_streak = 0u64;
    while out.len() < count {
        if stats.trials >= params.max_trials {
            stats.exhausted = true;
            break;
        }
        if duplicate_streak >= STALL_DUPLICATES
            || since_new > STALL_TRIALS.max(64 * (out.len() as u64 + fb.len() as u64))
        {
            stats.exhausted = true;
            stats.stalled = true;
            break;
        }
        stats.trials += 1;
        since_new += 1;
        // Prescribed places with distinct π, total degree ≤ ℓ + 1.
        let target = ell + 1;
        let mut total = 0usize;
        let mut chosen: Vec<usize> = Vec::with_capacity(target);
        let mut guard = 0;
        while total < target && guard < 8 * target + 16 {
            guard += 1;
            let i = candidates[(rng.next_u64() as usize) % candidates.len()];
            let place = &fb.places[i];
            if total + place.degree > target
                || chosen.iter().any(|&j| fb.places[j].key.pi == place.key.pi)
            {
                continue;
            }
            total += place.degree;
            chosen.push(i);
        }
        if chosen.is_empty() {
            stats.degenerate += 1;
            continue;
        }
        // CRT: L ≡ r_i (mod π_i), then free coefficients up to degree ℓ.
        let mut l = Poly::zero();
        let mut modulus = Poly::one();
        let mut ok = true;
        for &i in &chosen {
            let PlaceKey { pi, r } = &fb.places[i].key;
            // l + modulus·t ≡ r (mod π): t = (r − l)·modulus⁻¹ mod π.
            let Some(minv) = modulus.rem(pi, k).inv_mod(pi, k) else {
                ok = false;
                break;
            };
            let diff = r.sub(&l.rem(pi, k), k);
            let t = Poly::mulmod(&diff, &minv, pi, k);
            l = l.add(&modulus.mul(&t, k), k);
            modulus = modulus.mul(pi, k);
        }
        if !ok {
            stats.degenerate += 1;
            continue;
        }
        if total < target {
            let free = Poly::random(target - total - 1, k, rng);
            l = l.add(&modulus.mul(&free, k), k);
        }
        let norm = curve.line_norm(&l);
        if norm.is_zero() {
            stats.degenerate += 1;
            continue;
        }
        let Some(residual) = norm.div_exact(&modulus, k) else {
            stats.degenerate += 1;
            continue;
        };
        if residual.degree().unwrap_or(0) > 0 && !residual.is_smooth(bound, k) {
            continue;
        }
        stats.smooth += 1;
        let mut places: Vec<(PlaceKey, i64)> = norm
            .factor(k, rng)
            .into_iter()
            .map(|(pi, e)| {
                let r = curve.line_place_r(&pi, &l);
                (PlaceKey { pi, r }, e as i64)
            })
            .collect();
        if let Some(key) = &polar {
            let c = curve.polar_coefficient(norm.degree().unwrap_or(0));
            if c != 0 {
                places.push((key.clone(), c));
            }
        }
        let Some(resolved) = resolve_places(fb, lp.as_deref_mut(), places) else {
            stats.outside_factor_base += 1;
            continue;
        };
        let mut coeffs: HashMap<usize, i64> = HashMap::new();
        for (i, c) in resolved {
            *coeffs.entry(i).or_insert(0) += c;
        }
        let mut v: Vec<(usize, i64)> = coeffs.into_iter().collect();
        v.sort_unstable();
        if !seen.insert(v.clone()) {
            stats.duplicates += 1;
            duplicate_streak += 1;
            continue;
        }
        since_new = 0;
        duplicate_streak = 0;
        out.push(Relation {
            coeffs: v,
            alpha: BigUint::zero(),
            beta: BigUint::zero(),
        });
    }
    Ok((out, stats))
}

/// Replay `relation` in the group: `Σ c_P·[P] − α·D₁ − β·D₂ = 0`.
pub fn relation_holds<C: IndexCalculusCurve>(
    curve: &C,
    fb: &FactorBase<C::Elem>,
    relation: &Relation,
    d1: Option<(&C::Elem, &C::Elem)>,
) -> bool {
    relation_holds_with(curve, relation, d1, |i| {
        fb.places.get(i).map(|place| place.elem.clone())
    })
}

/// [`relation_holds`] with the class of each column given by `elem`
/// (factor-base and large-prime columns alike).
pub fn relation_holds_with<C: IndexCalculusCurve>(
    curve: &C,
    relation: &Relation,
    d1: Option<(&C::Elem, &C::Elem)>,
    mut elem: impl FnMut(usize) -> Option<C::Elem>,
) -> bool {
    let mut lhs = curve.identity();
    for &(index, c) in &relation.coeffs {
        let Some(place) = elem(index) else {
            return false;
        };
        let term = curve.scalar_mul(&BigUint::from(c.unsigned_abs()), &place);
        lhs = curve.add(&lhs, &if c < 0 { curve.neg(&term) } else { term });
    }
    let rhs = match d1 {
        Some((a, b)) => curve.add(
            &curve.scalar_mul(&relation.alpha, a),
            &curve.scalar_mul(&relation.beta, b),
        ),
        None => curve.identity(),
    };
    lhs == rhs
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::highgenus::fp::Fp;
    use crate::highgenus::ic::build_factor_base;
    use rand::rngs::StdRng;
    use rand::SeedableRng;

    #[test]
    fn residual_degrees_match_the_plane_models() {
        // Hyperelliptic: r = g at ℓ = g.
        for g in 1..=32usize {
            assert_eq!(best_line_degree(2, 2 * g + 1), (g, g), "g = {g}");
        }
        // Plane quartics: lines through two points leave two.
        assert_eq!(best_line_degree(3, 4), (1, 2));
        assert_eq!(best_line_degree(4, 3).1, 2);
        // Trigonal y³ = F₇ (g = 6): ℓ = 2, r = 4.
        assert_eq!(best_line_degree(3, 7), (2, 4));
    }

    #[test]
    fn line_relations_hold_in_the_group_on_both_engines() {
        let mut rng = StdRng::seed_from_u64(11);
        let field = Fp::new(101).unwrap();
        // Hyperelliptic genus 3.
        let hec = HyperellipticCurve::random(field, 3, &mut rng).unwrap();
        let fb = build_factor_base(&hec, 1, &mut rng).unwrap();
        let mut seen = HashSet::new();
        let (rels, stats) = collect_line_relations(
            &hec,
            &fb,
            40,
            &LineParams::default(),
            &mut seen,
            None,
            &mut rng,
        )
        .unwrap();
        assert_eq!(rels.len(), 40, "{stats:?}");
        assert_eq!(stats.residual_degree, 3);
        for r in &rels {
            assert!(relation_holds(&hec, &fb, r, None), "{r:?}");
        }
        for r in vertical_relations(&hec, &fb) {
            assert!(relation_holds(&hec, &fb, &r, None), "{r:?}");
        }
        // Picard curve y³ = F₄ (genus 3, a smooth plane quartic).
        let field = Fp::new(109).unwrap();
        let f = Poly::random_squarefree_monic(4, &field, &mut rng);
        let pic = SuperellipticCurve::from_squarefree(field, 3, f).unwrap();
        assert_eq!(pic.genus, 3);
        let fb = build_factor_base(&pic, 1, &mut rng).unwrap();
        let mut seen = HashSet::new();
        let (rels, stats) = collect_line_relations(
            &pic,
            &fb,
            30,
            &LineParams::default(),
            &mut seen,
            None,
            &mut rng,
        )
        .unwrap();
        assert_eq!(rels.len(), 30, "{stats:?}");
        assert_eq!(stats.residual_degree, 2);
        // About half of the lines through two points split.
        assert!(stats.smooth_rate() > 0.25, "{stats:?}");
        for r in &rels {
            assert!(relation_holds(&pic, &fb, r, None), "{r:?}");
        }
        for r in vertical_relations(&pic, &fb) {
            assert!(relation_holds(&pic, &fb, &r, None), "{r:?}");
        }
        // y⁴ = F₃ (genus 3).
        let field = Fp::new(113).unwrap();
        let f = Poly::random_squarefree_monic(3, &field, &mut rng);
        let q4 = SuperellipticCurve::from_squarefree(field, 4, f).unwrap();
        assert_eq!(q4.genus, 3);
        let fb = build_factor_base(&q4, 1, &mut rng).unwrap();
        let mut seen = HashSet::new();
        let (rels, _) = collect_line_relations(
            &q4,
            &fb,
            20,
            &LineParams::default(),
            &mut seen,
            None,
            &mut rng,
        )
        .unwrap();
        for r in &rels {
            assert!(relation_holds(&q4, &fb, r, None), "{r:?}");
        }
    }

    #[test]
    fn higher_degree_places_are_prescribed_by_crt() {
        // Genus 6 over F_5 with places of degree ≤ 2: L through a mix of
        // degree-1 and degree-2 places.
        let mut rng = StdRng::seed_from_u64(5);
        let field = Fp::new(5).unwrap();
        let hec = HyperellipticCurve::random(field, 6, &mut rng).unwrap();
        let fb = build_factor_base(&hec, 3, &mut rng).unwrap();
        let params = LineParams {
            prescribed_max_degree: 2,
            max_trials: 2_000_000,
            ..Default::default()
        };
        let mut seen = HashSet::new();
        let (rels, stats) =
            collect_line_relations(&hec, &fb, 10, &params, &mut seen, None, &mut rng).unwrap();
        assert_eq!(rels.len(), 10, "{stats:?}");
        for r in &rels {
            assert!(relation_holds(&hec, &fb, r, None), "{r:?}");
        }
    }
}
