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
use super::fp::{Fe, Fp};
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
    /// Use Montgomery-batched degree-1 line intersections (`--batch-lines`,
    /// G3-M) when `ℓ = 1` and prescribed places have degree 1 (all plane
    /// quartics: `plane-quartic`, `c34`, `picard`, `quartic-y4`). Off by default.
    pub batch_lines: bool,
}

impl Default for LineParams {
    fn default() -> Self {
        Self {
            degree: None,
            prescribed_max_degree: 1,
            max_trials: 50_000_000,
            batch_lines: false,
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

/// Montgomery's batch inversion: computes `vals[i]^{-1}` for all nonzero
/// `vals[i]` using one field inversion and `3*(n - 1)` multiplications.
fn batch_invert(vals: &[Fe], f: &Fp) -> Vec<Fe> {
    let n = vals.len();
    if n == 0 {
        return Vec::new();
    }
    let mut prefix = Vec::with_capacity(n);
    let mut acc = Fe::ONE;
    for &v in vals {
        acc = f.mul(acc, v);
        prefix.push(acc);
    }
    let mut inv_acc = f.inv(acc).expect("all batch_invert inputs must be nonzero");
    let mut out = vec![Fe::ZERO; n];
    for i in (1..n).rev() {
        out[i] = f.mul(inv_acc, prefix[i - 1]);
        inv_acc = f.mul(inv_acc, vals[i]);
    }
    out[0] = inv_acc;
    out
}

/// Batched degree-1 line-relation collector (`G3-M`, `--batch-lines`):
/// precomputes rational coordinates `(x_i, y_i)` of degree-1 factor-base
/// places, samples pairs `(i, j)` with `x_i != x_j` in batches of 64,
/// computes all slopes with one Montgomery batch inversion, divides out
/// `(x - x_i)(x - x_j)` directly without generic CRT, screens the degree-2
/// residual with `is_1_smooth_fast` / `is_smooth_staged`, and retains the
/// polar-divisor (`κ`) column on general plane quartics (`plane-quartic`,
/// `c34`, `picard`, `quartic-y4`).
pub fn collect_line_relations_batched<C: LineModel>(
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
    let ell = 1usize;
    let mut stats = LineStats {
        degree: ell,
        residual_degree: residual_degree(m, n, ell),
        ..Default::default()
    };
    let polar = curve.polar_place();
    // Precompute (fb_index, x_i, y_i) for all degree-1 non-polar places.
    let pts: Vec<(usize, Fe, Fe)> = (0..fb.len())
        .filter(|&i| fb.places[i].degree == 1 && polar.as_ref() != Some(&fb.places[i].key))
        .map(|i| {
            let key = &fb.places[i].key;
            let xi = k.neg(key.pi.coeff(0));
            let yi = key.r.coeff(0);
            (i, xi, yi)
        })
        .collect();
    if pts.len() < 2 {
        return Err(HgError::Unsupported(
            "need at least two degree-1 factor-base places for batched lines",
        ));
    }
    let mut out = Vec::with_capacity(count);
    let decomp_bound = lp
        .as_deref()
        .map_or(fb.bound, |l| l.decomp_bound(fb.bound));
    let mut since_new = 0u64;
    let mut duplicate_streak = 0u64;
    const BATCH_SIZE: usize = 64;
    let mut pairs: Vec<(usize, usize)> = Vec::with_capacity(BATCH_SIZE);
    let mut dxs: Vec<Fe> = Vec::with_capacity(BATCH_SIZE);

    'outer: while out.len() < count {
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
        pairs.clear();
        dxs.clear();
        let remaining_budget = (params.max_trials - stats.trials) as usize;
        let batch_target = BATCH_SIZE.min(remaining_budget.max(1));
        let mut draw_guard = 0usize;
        while pairs.len() < batch_target && draw_guard < batch_target * 16 {
            draw_guard += 1;
            let raw_a = (rng.next_u64() as usize) % pts.len();
            let raw_b = (rng.next_u64() as usize) % pts.len();
            let (a, b) = if raw_a <= raw_b {
                (raw_a, raw_b)
            } else {
                (raw_b, raw_a)
            };
            let dx = k.sub(pts[b].1, pts[a].1);
            if dx.is_zero() || pairs.contains(&(a, b)) {
                continue;
            }
            pairs.push((a, b));
            dxs.push(dx);
        }
        if pairs.is_empty() {
            stats.degenerate += 1;
            stats.exhausted = true;
            stats.stalled = true;
            break;
        }
        let dx_invs = batch_invert(&dxs, k);
        for (&(a, b), &dx_inv) in pairs.iter().zip(dx_invs.iter()) {
            if out.len() >= count {
                break 'outer;
            }
            if stats.trials >= params.max_trials {
                stats.exhausted = true;
                break 'outer;
            }
            stats.trials += 1;
            since_new += 1;
            let (idx_a, xa, ya) = pts[a];
            let (idx_b, xb, yb) = pts[b];
            let slope = k.mul(k.sub(yb, ya), dx_inv);
            let intercept = k.sub(ya, k.mul(slope, xa));
            let l = Poly::from_fe(vec![intercept, slope], k);
            let norm = curve.line_norm(&l);
            if norm.is_zero() {
                stats.degenerate += 1;
                continue;
            }
            // Known quadratic factor (x - xa)(x - xb) = x^2 - (xa + xb)x + xa*xb.
            let known_quad = Poly::from_fe(
                vec![k.mul(xa, xb), k.neg(k.add(xa, xb)), Fe::ONE],
                k,
            );
            let Some(residual) = norm.div_exact(&known_quad, k) else {
                stats.degenerate += 1;
                continue;
            };
            let res_deg = residual.degree().unwrap_or(0);
            if res_deg > 0 {
                let smooth = if decomp_bound == 1 {
                    residual
                        .is_1_smooth_fast(k)
                        .unwrap_or_else(|| residual.is_smooth_staged(1, k))
                } else {
                    residual.is_smooth_staged(decomp_bound, k)
                };
                if !smooth {
                    continue;
                }
            }
            stats.smooth += 1;
            let mut places: Vec<(PlaceKey, i64)> = Vec::with_capacity(res_deg + 3);
            let pi_a = &fb.places[idx_a].key.pi;
            let pi_b = &fb.places[idx_b].key.pi;
            places.push((
                PlaceKey {
                    pi: pi_a.clone(),
                    r: curve.line_place_r(pi_a, &l),
                },
                1,
            ));
            places.push((
                PlaceKey {
                    pi: pi_b.clone(),
                    r: curve.line_place_r(pi_b, &l),
                },
                1,
            ));
            if res_deg > 0 {
                for (pi, e) in residual.factor(k, rng) {
                    let r = curve.line_place_r(&pi, &l);
                    places.push((PlaceKey { pi, r }, e as i64));
                }
            }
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
            let mut v: Vec<(usize, i64)> = coeffs.into_iter().filter(|&(_, c)| c != 0).collect();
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
    }
    Ok((out, stats))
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
    let pres_max = params.prescribed_max_degree.max(1);
    if params.batch_lines && ell == 1 && pres_max == 1 {
        return collect_line_relations_batched(curve, fb, count, params, seen, lp, rng);
    }
    let mut stats = LineStats {
        degree: ell,
        residual_degree: residual_degree(m, n, ell),
        ..Default::default()
    };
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
    let bound = lp
        .as_deref()
        .map_or(fb.bound, |l| l.decomp_bound(fb.bound));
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

    #[test]
    fn batched_line_relations_hold_on_all_plane_quartics() {
        use crate::highgenus::c34::C34Curve;
        use crate::highgenus::quartic::QuarticCurve;

        let mut rng = StdRng::seed_from_u64(31415);
        let params = LineParams {
            degree: Some(1),
            prescribed_max_degree: 1,
            max_trials: 50_000,
            batch_lines: true,
        };
        // 1. General smooth plane quartic (retains polar κ column).
        let f_pq = Fp::new(67).unwrap();
        let pq = QuarticCurve::random(f_pq, &mut rng).unwrap();
        let fb_pq = build_factor_base(&pq, 1, &mut rng).unwrap();
        let mut seen = HashSet::new();
        let (rels, stats) =
            collect_line_relations(&pq, &fb_pq, 25, &params, &mut seen, None, &mut rng).unwrap();
        assert_eq!(rels.len(), 25, "plane-quartic batched: {stats:?}");
        for r in &rels {
            assert!(relation_holds(&pq, &fb_pq, r, None), "plane-quartic: {r:?}");
        }

        // 2. Picard quartic y^3 = F_4.
        let f_pic = Fp::new(109).unwrap();
        let f4 = Poly::random_squarefree_monic(4, &f_pic, &mut rng);
        let pic = SuperellipticCurve::from_squarefree(f_pic, 3, f4).unwrap();
        let fb_pic = build_factor_base(&pic, 1, &mut rng).unwrap();
        let mut seen = HashSet::new();
        let (rels, stats) =
            collect_line_relations(&pic, &fb_pic, 30, &params, &mut seen, None, &mut rng).unwrap();
        assert_eq!(rels.len(), 30, "picard batched: {stats:?}");
        for r in &rels {
            assert!(relation_holds(&pic, &fb_pic, r, None), "picard: {r:?}");
        }

        // 3. y^4 = F_3 quartic.
        let f_q4 = Fp::new(113).unwrap();
        let f3 = Poly::random_squarefree_monic(3, &f_q4, &mut rng);
        let q4 = SuperellipticCurve::from_squarefree(f_q4, 4, f3).unwrap();
        let fb_q4 = build_factor_base(&q4, 1, &mut rng).unwrap();
        let mut seen = HashSet::new();
        let (rels, stats) =
            collect_line_relations(&q4, &fb_q4, 20, &params, &mut seen, None, &mut rng).unwrap();
        assert_eq!(rels.len(), 20, "quartic-y4 batched: {stats:?}");
        for r in &rels {
            assert!(relation_holds(&q4, &fb_q4, r, None), "quartic-y4: {r:?}");
        }

        // 4. C34 hyperflex quartic.
        let f_c34 = Fp::new(43).unwrap();
        let c34 = C34Curve::random(f_c34, &mut rng).unwrap();
        let fb_c34 = build_factor_base(&c34, 1, &mut rng).unwrap();
        let mut seen = HashSet::new();
        let (rels, stats) =
            collect_line_relations(&c34, &fb_c34, 20, &params, &mut seen, None, &mut rng).unwrap();
        assert_eq!(rels.len(), 20, "c34 batched: {stats:?}");
        for r in &rels {
            assert!(relation_holds(&c34, &fb_c34, r, None), "c34: {r:?}");
        }
    }
}
