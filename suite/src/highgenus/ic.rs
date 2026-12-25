//! Large-genus index calculus (Enge–Gaudry) on any curve that can
//! enumerate and recognise its places of small degree.
//!
//! Factor base: every place of degree `≤ B` (hyperelliptic: `(π, ±v)`;
//! superelliptic: the residue-degree-one primes `(π, y − r)` and the
//! ramified primes). Relations: an `r`-adding walk whose steps are single
//! factor-base places (plus, in DLP mode, multiples of the base `D₁` and
//! target `D₂`); every reduced walk point is decomposed over the factor
//! base, and a smooth one yields `Σ (c_P − e_P) P = α D₁ + β D₂`.
//!
//! Two modes:
//!
//! - **order**: `α = β = 0`; the sampled relations span a lattice
//!   `L ⊆ ker(Z^{|FB|} -> ⟨FB⟩)`. If full rank, its index is a multiple
//!   of `#⟨FB⟩`, not necessarily equal to it. The gcd of a few sampled
//!   maximal minors (reconstructed exactly by CRT) is likewise only a
//!   candidate multiple. Random `h·R = 0` checks and the Hasse–Weil
//!   interval do not certify `h = #Jac(F_p)` or full factor-base generation.
//!   See `suite/docs/highgenus/ORDER_CERTIFICATION_AUDIT.md`.
//!   Reported order candidates remain `[pcc:unverified]` without an
//!   independent order certificate.
//! - **dlp**: the subgroup order `N` (prime) is known; the system
//!   `Σ r_{iP} y_P − β_i x ≡ α_i (mod N)` is solved by dense elimination
//!   modulo `N` (`N < 2^63`), and `x = log_{D₁} D₂` is **verified** by a
//!   scalar multiplication before it is returned. The relations hold in the
//!   whole group, hence in its projection to the cyclic `N`-part, so the
//!   factor base need not lie in `⟨D₁⟩` (it suffices that `N ∥ #Jac`).
//!
//! Costs: trials and group operations (from the group's counter), the
//! smoothness rate, and the linear-algebra wall time; no speed claim.

use std::collections::{BTreeMap, HashMap, HashSet, VecDeque};
use std::sync::Arc;
use std::time::Instant;

use num_bigint::{BigInt, BigUint};
use num_integer::Integer;
use num_traits::{One, Signed, ToPrimitive, Zero};
use rand::rngs::StdRng;
use rand::{RngCore, SeedableRng};
use rayon::prelude::*;

use super::cantor::{Divisor, HyperellipticCurve};
use super::fp::{is_prime_u64, Fp};
use super::kummer::{Ideal, SuperellipticCurve};
use super::orbit::OrbitFold;
use super::poly::Poly;
use super::rho::{mod_inverse, random_below};
use super::{HgError, JacobianGroup};

/// Identifies a place: the monic irreducible `π` below it and the residue
/// `r` of `y` (reduced modulo `π`; `0` for a ramified place).
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct PlaceKey {
    pub pi: Poly,
    pub r: Poly,
}

/// A factor-base place.
#[derive(Clone, Debug)]
pub struct Place<E> {
    pub key: PlaceKey,
    pub degree: usize,
    pub elem: E,
}

/// What index calculus needs from a curve beyond the group law.
pub trait IndexCalculusCurve: JacobianGroup {
    fn field(&self) -> &Fp;
    fn genus(&self) -> u32;
    /// Use the fast degree-1 place enumeration where the curve has one
    /// (`--fast-places`): the same places and the same random draws. A no-op
    /// for a curve without one.
    fn set_fast_places(&self, _on: bool) {}
    /// Use the fast per-trial `1`-smoothness test where the curve supports one
    /// (`--fast-smooth`): the same accept/reject decision and the same random
    /// draws. A no-op for a curve without one.
    fn set_fast_smooth(&self, _on: bool) {}
    /// Use the exact staged smoothness test (`--staged-smooth`, G8-R): the same
    /// accept/reject decision as `is_smooth`. A no-op for a curve without one.
    fn set_staged_smooth(&self, _on: bool) {}
    /// Kummer-level (sign-invariant) smoothness screen before signed divisor
    /// reconstruction (`--kummer-filter`, G2-M). Returns `Some(true)` if the
    /// sign-invariant projection is `bound`-smooth, `Some(false)` to reject
    /// before touching signed coordinates, or `None` if the curve has no
    /// Kummer projection.
    fn kummer_filter_smooth(&self, _e: &Self::Elem, _bound: usize) -> Option<bool> {
        None
    }
    /// Reconstruct signed divisor places for an element that has already passed
    /// [`Self::kummer_filter_smooth`], avoiding a redundant smoothness test on
    /// survivors (`--kummer-filter`, G2-M). Defaults to [`Self::decompose`].
    fn decompose_after_kummer(
        &self,
        e: &Self::Elem,
        bound: usize,
        rng: &mut impl RngCore,
    ) -> Option<Vec<(PlaceKey, u32)>> {
        self.decompose(e, bound, rng)
    }
    /// Use the explicit genus-3 addition and doubling formulas for the group
    /// law where the curve has them (`--explicit-add`): the same divisors and
    /// the same group-operation count. A no-op for a curve without them.
    fn set_explicit_add(&self, _on: bool) {}
    /// Number of group operations that fell back from the explicit genus-3
    /// formulas to the generic Cantor path (non-generic configuration). Zero
    /// when `--explicit-add` is off or the curve has no explicit path.
    fn explicit_fallbacks(&self) -> u64 {
        0
    }
    /// All places of degree `≤ bound`, as canonical group elements.
    fn enumerate_places(
        &self,
        bound: usize,
        rng: &mut impl RngCore,
    ) -> Result<Vec<Place<Self::Elem>>, HgError>;
    /// [`enumerate_places`](Self::enumerate_places) with an explicit cap on
    /// the enumeration cost `Σ q^d` instead of [`DEFAULT_MAX_ENUMERATION`].
    /// `enumerate_places` is this with the default cap on the models that
    /// override it ([`HyperellipticCurve`], [`SuperellipticCurve`]). The
    /// default body serves a model that has not been given the cap: a cap
    /// at or below the default is checked here and the model's own
    /// enumeration runs; a cost above the default is refused with a clear
    /// error rather than silently capped at the old limit.
    fn enumerate_places_capped(
        &self,
        bound: usize,
        max_enumeration: f64,
        rng: &mut impl RngCore,
    ) -> Result<Vec<Place<Self::Elem>>, HgError> {
        check_enumeration_cap(self.field(), bound, max_enumeration)?;
        check_enumeration_cap(self.field(), bound, DEFAULT_MAX_ENUMERATION).map_err(|_| {
            HgError::Unsupported(
                "enumeration above the default cap is not implemented for this curve model",
            )
        })?;
        self.enumerate_places(bound, rng)
    }
    /// Decompose a canonical element over the places of degree `≤ bound`,
    /// or `None` when some prime in its support has degree `> bound` (or
    /// residue degree above one for the superelliptic model).
    fn decompose(
        &self,
        e: &Self::Elem,
        bound: usize,
        rng: &mut impl RngCore,
    ) -> Option<Vec<(PlaceKey, u32)>>;
}

/// Default guard on the enumeration cost `Σ_d q^d` of the factor base
/// (`q` the field size). Every entry point that takes no explicit cap uses
/// this value; the `*_capped` variants take their own.
pub const DEFAULT_MAX_ENUMERATION: f64 = 1.0e8;

/// [`check_enumeration_cap`] with [`DEFAULT_MAX_ENUMERATION`]: the check the
/// curve models without a cap parameter still call.
pub(crate) fn check_enumeration(field: &Fp, bound: usize) -> Result<(), HgError> {
    check_enumeration_cap(field, bound, DEFAULT_MAX_ENUMERATION)
}

/// Refuse a factor base whose enumeration cost `Σ_{d ≤ bound} q^d` exceeds
/// `max_enumeration` (`q` the field size). The cap must be a positive
/// number (`f64::INFINITY` lifts the guard); a NaN or non-positive cap is
/// refused rather than read as "no limit". The cost equal to the cap passes.
pub fn check_enumeration_cap(
    field: &Fp,
    bound: usize,
    max_enumeration: f64,
) -> Result<(), HgError> {
    if max_enumeration.is_nan() || max_enumeration <= 0.0 {
        return Err(HgError::Unsupported(
            "the enumeration cap must be a positive number",
        ));
    }
    let p = field.q_f64();
    let mut total = 0f64;
    for d in 1..=bound {
        total += p.powi(d as i32);
    }
    if total > max_enumeration {
        return Err(HgError::Unsupported(
            "factor-base enumeration p^B too large",
        ));
    }
    Ok(())
}

impl IndexCalculusCurve for HyperellipticCurve {
    fn field(&self) -> &Fp {
        &self.field
    }

    fn genus(&self) -> u32 {
        self.genus
    }

    fn set_fast_places(&self, on: bool) {
        HyperellipticCurve::set_fast_places(self, on);
    }

    fn set_fast_smooth(&self, on: bool) {
        HyperellipticCurve::set_fast_smooth(self, on);
    }

    fn set_staged_smooth(&self, on: bool) {
        HyperellipticCurve::set_staged_smooth(self, on);
    }

    fn kummer_filter_smooth(&self, e: &Divisor, bound: usize) -> Option<bool> {
        let k = &self.field;
        if e.is_identity() {
            return Some(true);
        }
        // Sign-invariant Kummer support check: screens Mumford u(x) alone
        // without reconstructing signed y-residues v(x) mod π.
        let smooth = if bound == 1 && self.fast_smooth_applies() {
            e.u.is_1_smooth_fast(k).unwrap_or_else(|| {
                if self.staged_smooth_enabled() {
                    e.u.is_smooth_staged(bound, k)
                } else {
                    e.u.is_smooth(bound, k)
                }
            })
        } else if self.staged_smooth_enabled() {
            e.u.is_smooth_staged(bound, k)
        } else {
            e.u.is_smooth(bound, k)
        };
        Some(smooth)
    }

    fn decompose_after_kummer(
        &self,
        e: &Divisor,
        _bound: usize,
        rng: &mut impl RngCore,
    ) -> Option<Vec<(PlaceKey, u32)>> {
        let k = &self.field;
        if e.is_identity() {
            return Some(Vec::new());
        }
        // `kummer_filter_smooth` already certified that `e.u` is `bound`-smooth;
        // go directly to factoring `e.u` and reconstructing signed residues `v mod π`.
        let mut out = Vec::new();
        for (pi, c) in e.u.factor(k, rng) {
            let r = e.v.rem(&pi, k);
            out.push((PlaceKey { pi, r }, c as u32));
        }
        Some(out)
    }

    fn set_explicit_add(&self, on: bool) {
        HyperellipticCurve::set_explicit_add(self, on);
    }

    fn explicit_fallbacks(&self) -> u64 {
        HyperellipticCurve::explicit_fallbacks(self)
    }

    fn enumerate_places(
        &self,
        bound: usize,
        rng: &mut impl RngCore,
    ) -> Result<Vec<Place<Divisor>>, HgError> {
        self.enumerate_places_capped(bound, DEFAULT_MAX_ENUMERATION, rng)
    }

    fn enumerate_places_capped(
        &self,
        bound: usize,
        max_enumeration: f64,
        rng: &mut impl RngCore,
    ) -> Result<Vec<Place<Divisor>>, HgError> {
        let k = &self.field;
        check_enumeration_cap(k, bound, max_enumeration)?;
        let mut out = Vec::new();
        for d in 1..=bound {
            if d == 1 && self.fast_places_applies() {
                for (pi, roots) in self.fast_degree_one_places(rng) {
                    for v in roots {
                        let elem = self.reduce(pi.clone(), v.clone());
                        out.push(Place {
                            key: PlaceKey { pi: pi.clone(), r: v },
                            degree: 1,
                            elem,
                        });
                    }
                }
                continue;
            }
            for pi in Poly::all_monic_irreducibles(d, k) {
                for place in self.places_above(&pi, rng) {
                    let key = PlaceKey {
                        pi: pi.clone(),
                        r: place.v.clone(),
                    };
                    let elem = self.reduce(place.u.clone(), place.v.clone());
                    out.push(Place {
                        key,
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
        e: &Divisor,
        bound: usize,
        rng: &mut impl RngCore,
    ) -> Option<Vec<(PlaceKey, u32)>> {
        let k = &self.field;
        if e.is_identity() {
            return Some(Vec::new());
        }
        // The fast test (`--fast-smooth`) returns the same boolean as
        // `is_smooth(bound, k)` for degree-1 smoothness, without the generic
        // Frobenius where a discriminant settles the factorization type, and
        // draws no randomness. `factor` below is unchanged, so the random
        // stream and every relation are identical. Falls back when the fast
        // path declines (`None`): a non-squarefree u, degree > 3, or a field
        // it does not cover.
        let smooth = if bound == 1 && self.fast_smooth_applies() {
            e.u.is_1_smooth_fast(k).unwrap_or_else(|| {
                if self.staged_smooth_enabled() {
                    e.u.is_smooth_staged(bound, k)
                } else {
                    e.u.is_smooth(bound, k)
                }
            })
        } else if self.staged_smooth_enabled() {
            e.u.is_smooth_staged(bound, k)
        } else {
            e.u.is_smooth(bound, k)
        };
        if !smooth {
            return None;
        }
        let mut out = Vec::new();
        for (pi, c) in e.u.factor(k, rng) {
            let r = e.v.rem(&pi, k);
            out.push((PlaceKey { pi, r }, c as u32));
        }
        Some(out)
    }
}

impl IndexCalculusCurve for SuperellipticCurve {
    fn field(&self) -> &Fp {
        &self.field
    }

    fn genus(&self) -> u32 {
        self.genus
    }

    fn enumerate_places(
        &self,
        bound: usize,
        rng: &mut impl RngCore,
    ) -> Result<Vec<Place<Ideal>>, HgError> {
        self.enumerate_places_capped(bound, DEFAULT_MAX_ENUMERATION, rng)
    }

    fn enumerate_places_capped(
        &self,
        bound: usize,
        max_enumeration: f64,
        rng: &mut impl RngCore,
    ) -> Result<Vec<Place<Ideal>>, HgError> {
        let k = &self.field;
        check_enumeration_cap(k, bound, max_enumeration)?;
        let mut out = Vec::new();
        for d in 1..=bound {
            for pi in Poly::all_monic_irreducibles(d, k) {
                for (ideal, r) in self.places_above(&pi, rng) {
                    let key = PlaceKey { pi: pi.clone(), r };
                    let elem = self.canonical(&ideal);
                    out.push(Place {
                        key,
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
            if self.big_f.rem(&pi, k).is_zero() {
                out.push((
                    PlaceKey {
                        pi,
                        r: Poly::zero(),
                    },
                    c as u32,
                ));
                continue;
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
                return None; // a prime of residue degree > 1 is involved
            }
        }
        Some(out)
    }
}

/// The factor base with its index.
#[derive(Clone, Debug)]
pub struct FactorBase<E> {
    pub places: Vec<Place<E>>,
    pub index: HashMap<PlaceKey, usize>,
    pub bound: usize,
}

impl<E> FactorBase<E> {
    pub fn len(&self) -> usize {
        self.places.len()
    }

    pub fn is_empty(&self) -> bool {
        self.places.is_empty()
    }
}

/// Build the factor base of places of degree `≤ bound`.
pub fn build_factor_base<C: IndexCalculusCurve>(
    curve: &C,
    bound: usize,
    rng: &mut impl RngCore,
) -> Result<FactorBase<C::Elem>, HgError> {
    build_factor_base_capped(curve, bound, DEFAULT_MAX_ENUMERATION, rng)
}

/// [`build_factor_base`] with an explicit cap on the enumeration cost
/// `Σ_{d ≤ bound} q^d` (default [`DEFAULT_MAX_ENUMERATION`], `1e8`). The
/// enumeration itself is unchanged, so with the default cap the factor base
/// is identical to [`build_factor_base`]'s.
pub fn build_factor_base_capped<C: IndexCalculusCurve>(
    curve: &C,
    bound: usize,
    max_enumeration: f64,
    rng: &mut impl RngCore,
) -> Result<FactorBase<C::Elem>, HgError> {
    let places = curve.enumerate_places_capped(bound, max_enumeration, rng)?;
    let mut index = HashMap::with_capacity(places.len());
    for (i, pl) in places.iter().enumerate() {
        index.insert(pl.key.clone(), i);
    }
    Ok(FactorBase {
        places,
        index,
        bound,
    })
}

/// Parameters of the relation search.
#[derive(Clone, Debug)]
pub struct IcParams {
    /// Relations beyond the factor-base size.
    pub extra_relations: usize,
    /// Walk branches.
    pub branches: usize,
    /// Maximum walk trials (decompositions) before giving up.
    pub max_trials: u64,
    /// Re-randomise the walk after this many smooth hits (0 = never).
    pub restart_every: u64,
    /// Walk restarts in DLP mode (`collect_relations_lp` with `dlp`,
    /// `collect_relations_decomp`) start from `αD₁ + βD₂` with fresh uniform
    /// `(α, β)`. `0` computes it with two double-and-add scalar multiplications
    /// (about `1.5·bits` group operations each); `w > 0` uses a fixed-base
    /// windowed comb with `w`-bit digits ([`FixedBase`]): tables of
    /// `d·2^{wi}·D` built once (counted in the setup operations), then at most
    /// about `bits/w` additions per scalar. The start is the same group element
    /// for the same `(α, β)`, so the walks, relations, logarithm and trial
    /// count are identical; only group operations and time change. Off by default.
    pub restart_comb: usize,
    /// Restart the walk once its accumulated support (distinct places in the
    /// running combination) would exceed this many places (0 = unbounded, the
    /// classic Enge–Gaudry walk). A small cap bounds each relation's row weight
    /// to about `weight_cap + genus`, trading walk amortisation for sparse rows
    /// (a smaller dense linear-algebra core). Never forced below the genus, so
    /// the fresh start always has room.
    pub weight_cap: usize,
    /// Decomposition relations only (`collect_relations_decomp`): fold the
    /// hyperelliptic involution into the columns. A place `P = (x₀, y₀)` and its
    /// conjugate `P̄ = (x₀, −y₀)` have opposite classes, so `log P̄ = −log P`:
    /// every place is replaced by its canonical representative with a sign
    /// (see [`canonical_place`]) and the factor base must be the folded one
    /// ([`fold_factor_base`]). Off by default.
    pub fold_conjugate: bool,
    /// Decomposition relations only: fold the order-14 automorphism
    /// `σ = ι∘ρ` (see [`super::orbit`]) into the columns. Every degree-1 place
    /// becomes its orbit representative with coefficient `μ^k · c (mod N)`, the
    /// factor base must be the orbit one ([`fold_factor_base_orbit`]), and each
    /// row is scaled so its first coefficient is 1 (rows that differ by a unit
    /// are one relation). Takes precedence over `fold_conjugate`. Off by default.
    pub fold_orbit: Option<Arc<OrbitFold>>,
    /// Screen the sign-invariant Kummer projection (`u(x)` support) before
    /// reconstructing signed divisor places (`--kummer-filter`, G2-M). Off by
    /// default.
    pub kummer_filter: bool,
    pub seed: u64,
}

impl Default for IcParams {
    fn default() -> Self {
        Self {
            extra_relations: 16,
            branches: 32,
            max_trials: 50_000_000,
            restart_every: 8,
            restart_comb: 0,
            weight_cap: 0,
            fold_conjugate: false,
            fold_orbit: None,
            kummer_filter: false,
            seed: 1,
        }
    }
}

/// One relation `Σ coeffs[i]·P_i = alpha·D₁ + beta·D₂`.
#[derive(Clone, Debug)]
pub struct Relation {
    pub coeffs: Vec<(usize, i64)>,
    pub alpha: BigUint,
    pub beta: BigUint,
}

/// Singleton-pruned large-prime graph and cycle-yield diagnostics (G3-R, G5-C).
#[derive(Clone, Debug, Default, serde::Serialize)]
pub struct LpGraphDiagnostics {
    /// Total distinct large-prime vertices admitted to the pool.
    pub total_lp_vertices: usize,
    /// Relations touching at least one large-prime column.
    pub relations_with_lp: usize,
    /// Large-prime vertices remaining after iterative degree-1 singleton peeling.
    pub pruned_vertices: usize,
    /// Large-prime relations remaining after singleton peeling.
    pub pruned_edges: usize,
    /// Connected components among the surviving large-prime vertices.
    pub connected_components: usize,
    /// Excess cycle rank (`pruned_edges - pruned_vertices + connected_components`
    /// clamped at 0) available for recombination.
    pub cycle_rank: usize,
}

/// Places outside the factor base admitted as large primes. Each gets an
/// extra column `base + i` of the linear system the first time it occurs in
/// an accepted relation; the sparse solve removes the ones that stay
/// singletons and eliminates the rest, which covers the single and double
/// large-prime variations without a cycle search.
#[derive(Clone, Debug, Default)]
pub struct LargePrimes {
    /// Largest number of distinct large places in one relation.
    pub max_per_relation: usize,
    /// Maximum degree of a large prime place (`0` = same as `fb.bound`).
    /// Setting `max_degree > fb.bound` (e.g. degree-2 large primes over a
    /// degree-1 factor base, G2-R) lets higher-degree places enter the LP pool.
    pub max_degree: usize,
    /// Maximum number of distinct large-prime vertices admitted (`0` = uncapped,
    /// G2-R / G5-C). Once full, relations referencing already-seen large primes
    /// are still accepted while relations needing unseen large primes are dropped.
    pub pool_cap: usize,
    /// First extra column (the factor-base size).
    pub base: usize,
    pub keys: Vec<PlaceKey>,
    pub index: HashMap<PlaceKey, usize>,
    /// Accepted relations by their number of distinct large places.
    pub accepted_by_count: Vec<u64>,
    /// Relations rejected for exceeding `max_per_relation` distinct large primes.
    pub rejected_by_count: u64,
    /// Relations rejected because admitting their unseen large primes would
    /// exceed `pool_cap`.
    pub rejected_by_cap: u64,
}

impl LargePrimes {
    pub fn new(base: usize, max_per_relation: usize) -> Self {
        Self::with_limits(base, max_per_relation, 0, 0)
    }

    /// Construct a large-prime registry with explicit degree and pool-size caps.
    pub fn with_limits(
        base: usize,
        max_per_relation: usize,
        max_degree: usize,
        pool_cap: usize,
    ) -> Self {
        Self {
            max_per_relation,
            max_degree,
            pool_cap,
            base,
            accepted_by_count: vec![0; max_per_relation + 1],
            ..Default::default()
        }
    }

    /// Effective smoothness bound for decomposition: `max(fb_bound, max_degree)`.
    pub fn decomp_bound(&self, fb_bound: usize) -> usize {
        fb_bound.max(self.max_degree)
    }

    /// Number of columns: factor base plus large primes seen so far.
    pub fn columns(&self) -> usize {
        self.base + self.keys.len()
    }

    fn column(&mut self, key: &PlaceKey) -> usize {
        if let Some(&c) = self.index.get(key) {
            return c;
        }
        let c = self.base + self.keys.len();
        self.keys.push(key.clone());
        self.index.insert(key.clone(), c);
        c
    }

    /// Compute singleton-pruned graph and cycle-yield diagnostics on the
    /// large-prime columns touched by `relations` (G3-R, G5-C).
    ///
    /// A 1-LP relation `{v}` is modelled as an edge `{v, R}` to a distinguished
    /// factor-base root vertex `R = n_lp` (never peeled), so `cycle_rank =
    /// E - V_graph + C` accurately counts eliminated full relations for both
    /// 1-LP and 2-LP graphs (for example, two 1-LP relations on a single LP `v`
    /// form two parallel `{v, R}` edges with `V_graph = 2, E = 2, C = 1` and
    /// `cycle_rank = 1`).
    pub fn graph_diagnostics(&self, relations: &[Relation]) -> LpGraphDiagnostics {
        let n_lp = self.keys.len();
        let root = n_lp;
        let mut lp_edges: Vec<Vec<usize>> = Vec::new();
        for rel in relations {
            let mut lps: Vec<usize> = rel
                .coeffs
                .iter()
                .filter_map(|&(col, c)| (c != 0).then(|| col.checked_sub(self.base)).flatten())
                .filter(|&v| v < n_lp)
                .collect();
            if !lps.is_empty() {
                lps.sort_unstable();
                lps.dedup();
                if lps.len() == 1 {
                    // Connect 1-LP relation to the shared factor-base root vertex.
                    lps.push(root);
                }
                lp_edges.push(lps);
            }
        }
        let relations_with_lp = lp_edges.len();
        if n_lp == 0 || relations_with_lp == 0 {
            return LpGraphDiagnostics {
                total_lp_vertices: n_lp,
                relations_with_lp,
                ..Default::default()
            };
        }
        // Build incidence lists over 0..=n_lp (root = n_lp is never peeled).
        let n_verts = n_lp + 1;
        let mut deg = vec![0usize; n_verts];
        let mut v_to_edges: Vec<Vec<usize>> = vec![Vec::new(); n_verts];
        for (ei, verts) in lp_edges.iter().enumerate() {
            for &v in verts {
                deg[v] += 1;
                v_to_edges[v].push(ei);
            }
        }
        let mut edge_alive = vec![true; relations_with_lp];
        let mut queue: VecDeque<usize> = (0..n_lp).filter(|&v| deg[v] == 1).collect();
        while let Some(v) = queue.pop_front() {
            if deg[v] != 1 {
                continue;
            }
            for &ei in &v_to_edges[v] {
                if !edge_alive[ei] {
                    continue;
                }
                edge_alive[ei] = false;
                for &u in &lp_edges[ei] {
                    if deg[u] > 0 {
                        deg[u] -= 1;
                        if u < n_lp && deg[u] == 1 {
                            queue.push_back(u);
                        }
                    }
                }
            }
        }
        let pruned_vertices = (0..n_lp).filter(|&v| deg[v] > 0).count();
        let root_alive = deg[root] > 0;
        let v_graph = pruned_vertices + usize::from(root_alive);
        let pruned_edges = edge_alive.iter().filter(|&&a| a).count();
        // Count connected components over surviving vertices (including root if alive).
        let mut visited = vec![false; n_verts];
        let mut components = 0usize;
        for start in 0..n_verts {
            if deg[start] == 0 || visited[start] {
                continue;
            }
            components += 1;
            let mut bfs = VecDeque::new();
            visited[start] = true;
            bfs.push_back(start);
            while let Some(v) = bfs.pop_front() {
                for &ei in &v_to_edges[v] {
                    if !edge_alive[ei] {
                        continue;
                    }
                    for &u in &lp_edges[ei] {
                        if deg[u] > 0 && !visited[u] {
                            visited[u] = true;
                            bfs.push_back(u);
                        }
                    }
                }
            }
        }
        let cycle_rank = (pruned_edges + components).saturating_sub(v_graph);
        LpGraphDiagnostics {
            total_lp_vertices: n_lp,
            relations_with_lp,
            pruned_vertices,
            pruned_edges,
            connected_components: components,
            cycle_rank,
        }
    }
}

/// The conjugate of a hyperelliptic place under `y → −y`: the same prime `π`,
/// the residue `−r`. Its class is the negative of the place's class, so
/// `log P̄ = −log P` in every quotient of the group; a ramified place
/// (`r = 0`, a Weierstrass point) is its own conjugate.
pub fn conjugate_place(f: &Fp, key: &PlaceKey) -> PlaceKey {
    PlaceKey {
        pi: key.pi.clone(),
        r: key.r.neg(f),
    }
}

/// Canonical representative of `{P, P̄}` (the one with the smaller residue
/// coefficients) and the sign `s` with `class(P) = s·class(canonical)`.
/// A ramified place is its own representative with sign `+1`; it keeps an
/// ordinary column, so no assumption about the group order enters.
pub fn canonical_place(f: &Fp, key: &PlaceKey) -> (PlaceKey, i64) {
    let conj = conjugate_place(f, key);
    if conj.r.c == key.r.c || key.r.c < conj.r.c {
        (key.clone(), 1)
    } else {
        (conj, -1)
    }
}

/// Keep one place per conjugate pair: the canonical representatives. The
/// result has about half the places of `fb`, with the same coverage of
/// `x`-coordinates.
pub fn fold_factor_base<E: Clone>(f: &Fp, fb: FactorBase<E>) -> FactorBase<E> {
    let places: Vec<Place<E>> = fb
        .places
        .into_iter()
        .filter(|pl| canonical_place(f, &pl.key).0 == pl.key)
        .collect();
    let index = places
        .iter()
        .enumerate()
        .map(|(i, p)| (p.key.clone(), i))
        .collect();
    FactorBase {
        places,
        index,
        bound: fb.bound,
    }
}

/// [`resolve_places`] with the conjugate folded in: every place becomes its
/// canonical representative and its coefficient is multiplied by the sign, so
/// the factor base must be the folded one. A place and its conjugate in one
/// relation share a column (their coefficients combine in the caller) and count
/// as one large prime.
pub fn resolve_places_folded<E>(
    f: &Fp,
    fb: &FactorBase<E>,
    lp: Option<&mut LargePrimes>,
    places: Vec<(PlaceKey, i64)>,
) -> Option<Vec<(usize, i64)>> {
    let canon = places
        .into_iter()
        .map(|(k, c)| {
            let (ck, s) = canonical_place(f, &k);
            (ck, c * s)
        })
        .collect();
    resolve_places(fb, lp, canon)
}

/// Keep one place per σ-orbit of the order-14 fold: the canonical
/// representatives. About `|fb|/14` places remain, covering the same
/// `x`-coordinates up to `ζ₇`-scaling. A place with a non-trivial stabiliser
/// cannot have a non-zero class and never occurs on a curve with a Jacobian of
/// prime order; it would be dropped here and counted by the caller as the
/// difference between `|fb|` and 14 times the result.
pub fn fold_factor_base_orbit<E: Clone>(f: &Fp, fb: FactorBase<E>, of: &OrbitFold) -> FactorBase<E> {
    let places: Vec<Place<E>> = fb
        .places
        .into_iter()
        .filter(|pl| matches!(of.canonical(f, &pl.key), Some((rep, _)) if rep == pl.key))
        .collect();
    let index = places
        .iter()
        .enumerate()
        .map(|(i, p)| (p.key.clone(), i))
        .collect();
    FactorBase {
        places,
        index,
        bound: fb.bound,
    }
}

/// [`resolve_places`] with the order-14 fold: every degree-1 place becomes its
/// orbit representative and its coefficient `c` becomes `c · μ^k mod N`
/// (a residue in `[0, N)`, `N < 2^60`), so the factor base must be the orbit
/// one. `None` rejects the relation, also when a place has a non-trivial
/// stabiliser or is not of degree 1.
pub fn resolve_places_orbit<E>(
    f: &Fp,
    fb: &FactorBase<E>,
    lp: Option<&mut LargePrimes>,
    of: &OrbitFold,
    places: Vec<(PlaceKey, i64)>,
) -> Option<Vec<(usize, i64)>> {
    let mut canon = Vec::with_capacity(places.len());
    for (key, c) in places {
        let (rep, k) = of.canonical(f, &key)?;
        let w = of.weight(k) as i128;
        let cw = (c as i128 * w).rem_euclid(of.n as i128) as i64;
        canon.push((rep, cw));
    }
    resolve_places(fb, lp, canon)
}

/// A relation row with its overall sign fixed (first coefficient positive):
/// `R` and `−R` give the same equation once the conjugate is folded.
fn sign_normalised(v: &[(usize, i64)]) -> Vec<(usize, i64)> {
    match v.first() {
        Some(&(_, c)) if c < 0 => v.iter().map(|&(i, c)| (i, -c)).collect(),
        _ => v.to_vec(),
    }
}

/// Map decomposed places to columns: factor-base places to theirs, other
/// places to large-prime columns when `lp` admits them (at most
/// `max_per_relation` distinct ones). `None` rejects the relation.
pub fn resolve_places<E>(
    fb: &FactorBase<E>,
    lp: Option<&mut LargePrimes>,
    places: Vec<(PlaceKey, i64)>,
) -> Option<Vec<(usize, i64)>> {
    let mut out = Vec::with_capacity(places.len());
    let mut large: Vec<(PlaceKey, i64)> = Vec::new();
    for (key, c) in places {
        match fb.index.get(&key) {
            Some(&i) => out.push((i, c)),
            None => large.push((key, c)),
        }
    }
    if large.is_empty() {
        if let Some(lp) = lp {
            lp.accepted_by_count[0] += 1;
        }
        return Some(out);
    }
    let lp = lp?;
    let mut distinct: Vec<&PlaceKey> = large.iter().map(|(k, _)| k).collect();
    distinct.sort_by(|a, b| (&a.pi.c, &a.r.c).cmp(&(&b.pi.c, &b.r.c)));
    distinct.dedup();
    if distinct.len() > lp.max_per_relation {
        lp.rejected_by_count += 1;
        return None;
    }
    if lp.pool_cap > 0 {
        let new_keys = distinct
            .iter()
            .filter(|k| !lp.index.contains_key(*k))
            .count();
        if lp.keys.len() + new_keys > lp.pool_cap {
            lp.rejected_by_cap += 1;
            return None;
        }
    }
    lp.accepted_by_count[distinct.len()] += 1;
    for (key, c) in large {
        out.push((lp.column(&key), c));
    }
    Some(out)
}

/// Statistics of a relation search.
#[derive(Clone, Debug, Default)]
pub struct SearchStats {
    /// The trial cap was reached before `count` relations were found.
    pub exhausted: bool,
    pub trials: u64,
    pub smooth: u64,
    pub duplicates: u64,
    pub walk_ops: u64,
    pub setup_ops: u64,
    pub walks: u64,
    /// Kummer-level filter trials, rejections, and survivors (`--kummer-filter`, G2-M).
    pub kummer_tested: u64,
    pub kummer_rejected: u64,
    pub kummer_survivors: u64,
}

impl SearchStats {
    pub fn smooth_rate(&self) -> f64 {
        if self.trials == 0 {
            0.0
        } else {
            self.smooth as f64 / self.trials as f64
        }
    }
}

struct Step<E> {
    places: Vec<(usize, i64)>,
    alpha: BigUint,
    beta: BigUint,
    elem: E,
}

/// Number of recent walk points remembered for cycle detection.
const CYCLE_WINDOW: usize = 64;

/// Fixed-base windowed comb for `k·B`, `B` known in advance.
///
/// With `w`-bit digits `kᵢ` of `k`, `k·B = Σᵢ kᵢ·(2^{wi}·B)`, and the multiples
/// `d·2^{wi}·B` (`1 ≤ d < 2^w`) are computed once. A scalar of `bits` bits then
/// costs at most `⌈bits/w⌉ − 1` additions instead of about `1.5·bits`
/// double-and-add operations. Elements are canonical, so the result equals
/// [`JacobianGroup::scalar_mul`] exactly. `[pcc:unverified]`.
pub struct FixedBase<E> {
    window: usize,
    /// `tables[i][d − 1] = d·2^{w·i}·B`.
    tables: Vec<Vec<E>>,
}

impl<E: Clone> FixedBase<E> {
    /// Tables for scalars below `2^bits`; `window` in `1..=8`. Costs about
    /// `⌈bits/window⌉ · (2^window − 1)` group additions, all counted by `g`.
    pub fn new<G: JacobianGroup<Elem = E>>(g: &G, base: &E, bits: u64, window: usize) -> Self {
        assert!((1..=8).contains(&window), "comb window must be 1..=8");
        let windows = (bits as usize).div_ceil(window).max(1);
        let mut tables = Vec::with_capacity(windows);
        let mut b = base.clone();
        for i in 0..windows {
            let mut row: Vec<E> = Vec::with_capacity((1usize << window) - 1);
            row.push(b.clone());
            for d in 2..(1usize << window) {
                let next = g.add(&row[d - 2], &b);
                row.push(next);
            }
            if i + 1 < windows {
                // 2^w · b = (2^w − 1)·b + b.
                b = g.add(row.last().expect("window ≥ 1 gives a row"), &b);
            }
            tables.push(row);
        }
        Self { window, tables }
    }

    /// `acc + k·B` (`acc = None` is the identity, so no addition with it is
    /// counted). `k` must be below `2^bits` of the constructor.
    pub fn accumulate<G: JacobianGroup<Elem = E>>(
        &self,
        g: &G,
        k: &BigUint,
        mut acc: Option<E>,
    ) -> Option<E> {
        assert!(
            k.bits() as usize <= self.tables.len() * self.window,
            "scalar wider than the comb tables"
        );
        for (i, row) in self.tables.iter().enumerate() {
            let mut d = 0usize;
            for j in 0..self.window {
                if k.bit((i * self.window + j) as u64) {
                    d |= 1 << j;
                }
            }
            if d != 0 {
                let t = &row[d - 1];
                acc = Some(match acc {
                    None => t.clone(),
                    Some(a) => g.add(&a, t),
                });
            }
        }
        acc
    }

    /// `k·B`.
    pub fn mul<G: JacobianGroup<Elem = E>>(&self, g: &G, k: &BigUint) -> E {
        self.accumulate(g, k, None).unwrap_or_else(|| g.identity())
    }
}

/// The two combs of a DLP instance, for the walk restarts `αD₁ + βD₂`.
pub(crate) struct RestartComb<E> {
    d1: FixedBase<E>,
    d2: FixedBase<E>,
}

impl<E: Clone> RestartComb<E> {
    /// `None` when `window == 0` (classic double-and-add restarts).
    pub(crate) fn new<G: JacobianGroup<Elem = E>>(
        g: &G,
        d1: &E,
        d2: &E,
        n: &BigUint,
        window: usize,
    ) -> Option<Self> {
        (window > 0).then(|| Self {
            d1: FixedBase::new(g, d1, n.bits(), window),
            d2: FixedBase::new(g, d2, n.bits(), window),
        })
    }

    /// `α·D₁ + β·D₂` (the same element as two scalar multiplications and an addition).
    pub(crate) fn start<G: JacobianGroup<Elem = E>>(&self, g: &G, alpha: &BigUint, beta: &BigUint) -> E {
        let acc = self.d1.accumulate(g, alpha, None);
        self.d2.accumulate(g, beta, acc).unwrap_or_else(|| g.identity())
    }
}

/// Collect `count` distinct relations. In order mode pass `dlp = None`;
/// in DLP mode pass `(D₁, D₂, N)` and the walk also moves by random
/// multiples of them.
pub fn collect_relations<C: IndexCalculusCurve>(
    curve: &C,
    fb: &FactorBase<C::Elem>,
    dlp: Option<(&C::Elem, &C::Elem, &BigUint)>,
    count: usize,
    params: &IcParams,
    rng: &mut impl RngCore,
) -> Result<(Vec<Relation>, SearchStats), HgError> {
    collect_relations_lp(curve, fb, dlp, count, params, None, rng)
}

/// [`collect_relations`] that also keeps relations with places outside the
/// factor base, as columns of `lp` (the large-prime variation).
pub fn collect_relations_lp<C: IndexCalculusCurve>(
    curve: &C,
    fb: &FactorBase<C::Elem>,
    dlp: Option<(&C::Elem, &C::Elem, &BigUint)>,
    count: usize,
    params: &IcParams,
    mut lp: Option<&mut LargePrimes>,
    rng: &mut impl RngCore,
) -> Result<(Vec<Relation>, SearchStats), HgError> {
    if fb.is_empty() {
        return Err(HgError::Unsupported("empty factor base"));
    }
    let mut stats = SearchStats::default();
    let ops0 = curve.group_ops();
    // Steps: small random combinations of places (2–3 distinct places, so no
    // step is the negative of another), with (α, β) in DLP mode.
    let mut steps: Vec<Step<C::Elem>> = Vec::with_capacity(params.branches);
    for _ in 0..params.branches.max(4) {
        let width = 2 + (rng.next_u64() % 2) as usize;
        let mut places: Vec<(usize, i64)> = Vec::with_capacity(width);
        let mut elem = curve.identity();
        while places.len() < width.min(fb.len()) {
            let idx = (rng.next_u64() as usize) % fb.len();
            if places.iter().any(|&(i, _)| i == idx) {
                continue;
            }
            places.push((idx, 1));
            elem = curve.add(&elem, &fb.places[idx].elem);
        }
        let (alpha, beta) = match dlp {
            Some((d1, d2, n)) => {
                let a = random_below(rng, n);
                let b = random_below(rng, n);
                elem = curve.add(
                    &elem,
                    &curve.add(&curve.scalar_mul(&a, d1), &curve.scalar_mul(&b, d2)),
                );
                (a, b)
            }
            None => (BigUint::zero(), BigUint::zero()),
        };
        steps.push(Step {
            places,
            alpha,
            beta,
            elem,
        });
    }
    // Fixed-base tables for the walk restarts in DLP mode (counted as setup).
    let comb = dlp.and_then(|(d1, d2, n)| RestartComb::new(curve, d1, d2, n, params.restart_comb));
    stats.setup_ops = curve.group_ops() - ops0;
    let walk0 = curve.group_ops();
    let r = steps.len() as u64;
    let n_mod = dlp.map(|(_, _, n)| n.clone());

    let mut relations: Vec<Relation> = Vec::with_capacity(count);
    let mut seen: HashSet<Vec<(usize, i64)>> = HashSet::new();
    // An r-adding walk on a group of order about p^g closes a rho cycle
    // after about sqrt(p^g) steps; a cycle longer than CYCLE_WINDOW is not
    // seen by the window, so a walk is also restarted after a share of
    // that length (it used to loop for ever on small Jacobians).
    let max_walk_len =
        (curve.field().q_f64().powf(curve.genus() as f64 / 2.0) / 16.0).clamp(256.0, 1.0e6) as u64;
    // Support cap: restart the walk before the accumulated combination grows
    // past this many distinct places, so each recorded relation stays sparse.
    // Never below the genus (the fresh start already seeds that many places),
    // and `0` leaves it unbounded (the classic walk).
    let support_cap = if params.weight_cap == 0 {
        usize::MAX
    } else {
        params.weight_cap.max(curve.genus() as usize + 1)
    };

    'walks: loop {
        stats.walks += 1;
        // Fresh start: a random combination of a few places (+ αD₁ + βD₂ in DLP mode).
        let mut expo: HashMap<usize, i64> = HashMap::new();
        let mut x = curve.identity();
        let g = curve.genus() as usize;
        for _ in 0..g.clamp(1, 8) {
            let idx = (rng.next_u64() as usize) % fb.len();
            *expo.entry(idx).or_insert(0) += 1;
            x = curve.add(&x, &fb.places[idx].elem);
        }
        let (mut alpha, mut beta) = match dlp {
            Some((d1, d2, n)) => {
                let a = random_below(rng, n);
                let b = random_below(rng, n);
                let start = match &comb {
                    Some(c) => c.start(curve, &a, &b),
                    None => curve.add(&curve.scalar_mul(&a, d1), &curve.scalar_mul(&b, d2)),
                };
                x = curve.add(&x, &start);
                (a, b)
            }
            None => (BigUint::zero(), BigUint::zero()),
        };
        let mut hits_this_walk = 0u64;
        let mut steps_this_walk = 0u64;
        let mut recent: std::collections::VecDeque<u64> =
            std::collections::VecDeque::with_capacity(CYCLE_WINDOW);
        loop {
            if relations.len() >= count {
                break 'walks;
            }
            steps_this_walk += 1;
            if steps_this_walk > max_walk_len {
                continue 'walks;
            }
            if stats.trials >= params.max_trials {
                stats.exhausted = true;
                break 'walks;
            }
            let hx = curve.hash64(&x);
            if recent.contains(&hx) {
                continue 'walks; // cycle: restart from a fresh random point
            }
            if recent.len() == CYCLE_WINDOW {
                recent.pop_front();
            }
            recent.push_back(hx);
            stats.trials += 1;
            if stats.trials.is_multiple_of(100_000) && std::env::var_os("HG_VERBOSE").is_some() {
                eprintln!(
                    "[ic] trials {} smooth {} relations {}/{} walks {} ops {}",
                    stats.trials,
                    stats.smooth,
                    relations.len(),
                    count,
                    stats.walks,
                    curve.group_ops() - walk0
                );
            }
            let decomp_bound = lp
                .as_deref()
                .map_or(fb.bound, |l| l.decomp_bound(fb.bound));
            let dec_opt = if params.kummer_filter {
                match curve.kummer_filter_smooth(&x, decomp_bound) {
                    Some(true) => {
                        stats.kummer_tested += 1;
                        stats.kummer_survivors += 1;
                        curve.decompose_after_kummer(&x, decomp_bound, rng)
                    }
                    Some(false) => {
                        stats.kummer_tested += 1;
                        stats.kummer_rejected += 1;
                        None
                    }
                    None => curve.decompose(&x, decomp_bound, rng),
                }
            } else {
                curve.decompose(&x, decomp_bound, rng)
            };
            if let Some(dec) = dec_opt {
                stats.smooth += 1;
                // Relation: Σ (c_P − e_P) P = α D₁ + β D₂.
                let mut coeffs: HashMap<usize, i64> = expo.iter().map(|(&i, &e)| (i, -e)).collect();
                // A place of allowed degree outside the base: a large prime
                // when `lp` admits it, otherwise the relation is dropped.
                let places = dec.into_iter().map(|(k, c)| (k, c as i64)).collect();
                let resolved = resolve_places(fb, lp.as_deref_mut(), places);
                let ok = resolved.is_some();
                for (i, c) in resolved.unwrap_or_default() {
                    *coeffs.entry(i).or_insert(0) += c;
                }
                if ok {
                    let mut v: Vec<(usize, i64)> =
                        coeffs.into_iter().filter(|&(_, c)| c != 0).collect();
                    v.sort_unstable();
                    let trivial = v.is_empty() && alpha.is_zero() && beta.is_zero();
                    if !trivial && seen.insert(v.clone()) {
                        relations.push(Relation {
                            coeffs: v,
                            alpha: alpha.clone(),
                            beta: beta.clone(),
                        });
                    } else {
                        stats.duplicates += 1;
                    }
                }
                hits_this_walk += 1;
                if params.restart_every > 0 && hits_this_walk >= params.restart_every {
                    continue 'walks;
                }
            }
            // Step.
            let j = (hx % r) as usize;
            let st = &steps[j];
            for &(idx, e) in &st.places {
                *expo.entry(idx).or_insert(0) += e;
            }
            if let Some(n) = &n_mod {
                alpha = (&alpha + &st.alpha) % n;
                beta = (&beta + &st.beta) % n;
            }
            x = curve.add(&x, &st.elem);
            // Bound the accumulated support so the next recorded relation stays
            // sparse; a fresh walk then re-seeds from a few places.
            if expo.values().filter(|&&e| e != 0).count() > support_cap {
                continue 'walks;
            }
        }
    }
    stats.walk_ops = curve.group_ops() - walk0;
    Ok((relations, stats))
}

/// One precomputed step class of the decomposition walk: `elem = u·D₁ + w·D₂`
/// with the exponents `(u, w)` kept so the running `(α, β)` can be advanced
/// by one group addition per trial.
struct DecompStep<E> {
    u: BigUint,
    w: BigUint,
    elem: E,
}

/// Collect `count` distinct **decomposition** relations for the DLP
/// `D₂ = k·D₁` in the prime-order-`n` subgroup (Nagao / Gaudry true point
/// decomposition). Unlike the Enge–Gaudry walk this does not accumulate a
/// running combination of factor-base places: a relation is a *single*
/// reduced class `R = a·D₁ + b·D₂` that happens to split entirely over the
/// degree-1 factor base. `decompose(R, fb.bound)` returns `Σ_{i≤g} Pᵢ`, and
/// the recorded row is exactly
///
/// ```text
///     Σ_i cᵢ Pᵢ  =  a·D₁ + b·D₂            (coeffs: +cᵢ, alpha = a, beta = b)
/// ```
///
/// in the same [`Relation`] representation the walk uses and the solver and
/// group-replay verifier already consume (the solver reads a row as
/// `Σ cᵢ y_{Pᵢ} − β·x ≡ α (mod n)` with `x = log_{D₁} D₂`, which is this
/// identity in logarithms). Each success is one sparse row of weight `≤ g`
/// in the factor-base columns plus the two target columns; there is no walk
/// accumulation, so the matrix stays sparse by construction.
///
/// Amortisation (recorded design choice). Forming a fresh `R` would cost two
/// scalar multiplications per trial. Instead, as the walk does, we precompute
/// `branches` random step classes `Sⱼ = uⱼ·D₁ + wⱼ·D₂` once, start each
/// sub-walk from a single fresh `a₀·D₁ + b₀·D₂`, and then advance by a single
/// group addition per trial — `R += Sⱼ`, `α += uⱼ`, `β += wⱼ (mod n)`, with
/// `j = hash64(R) mod branches`. The invariant `R = α·D₁ + β·D₂` is
/// maintained exactly at every step, so every recorded relation holds in the
/// group regardless of the amortisation. Short sub-walks (a cycle window, a
/// length cap and `restart_every`) keep the stream from looping on the
/// order-`n` subgroup.
///
/// With `lp = Some(reg)` the reduced-base / large-prime arm is active: a
/// degree-1 place outside the (reduced) factor base becomes a large-prime
/// column through the shared [`resolve_places`], exactly as the walk's
/// large-prime path; a relation with more than `reg.max_per_relation`
/// distinct outside places is dropped. With `lp = None` every place must lie
/// in the factor base or the relation is dropped. Statistics reuse
/// [`SearchStats`] (`trials`, `smooth` = decomposition successes, hence
/// `smooth_rate` = the decomposition success rate, `duplicates`, `walks`,
/// `walk_ops`, `setup_ops`) so the pipeline's `WalkTotals` consumes them
/// unchanged. `[pcc:unverified]`.
#[allow(clippy::too_many_arguments)]
pub fn collect_relations_decomp<C: IndexCalculusCurve>(
    curve: &C,
    fb: &FactorBase<C::Elem>,
    d1: &C::Elem,
    d2: &C::Elem,
    n: &BigUint,
    count: usize,
    params: &IcParams,
    mut lp: Option<&mut LargePrimes>,
    rng: &mut impl RngCore,
) -> Result<(Vec<Relation>, SearchStats), HgError> {
    if fb.is_empty() {
        return Err(HgError::Unsupported("empty factor base"));
    }
    let mut stats = SearchStats::default();
    let ops0 = curve.group_ops();
    // Precompute the random step classes Sⱼ = uⱼ·D₁ + wⱼ·D₂ (two scalar
    // multiplications each, once) so each trial costs one group addition.
    let branches = params.branches.max(4);
    let mut steps: Vec<DecompStep<C::Elem>> = Vec::with_capacity(branches);
    for _ in 0..branches {
        let u = random_below(rng, n);
        let w = random_below(rng, n);
        let elem = curve.add(&curve.scalar_mul(&u, d1), &curve.scalar_mul(&w, d2));
        steps.push(DecompStep { u, w, elem });
    }
    // Fixed-base tables for the walk restarts (their additions are counted here).
    let comb = RestartComb::new(curve, d1, d2, n, params.restart_comb);
    stats.setup_ops = curve.group_ops() - ops0;
    let walk0 = curve.group_ops();
    let r = steps.len() as u64;

    let mut relations: Vec<Relation> = Vec::with_capacity(count);
    let mut seen: HashSet<Vec<(usize, i64)>> = HashSet::new();
    // A sub-walk on the order-`n` subgroup closes a rho cycle after about
    // √n steps; cap each sub-walk at a share of that so it re-seeds instead
    // of looping (the cycle window catches shorter loops).
    let max_walk_len = {
        let approx = 2f64.powf(n.bits() as f64 / 2.0);
        (approx / 4.0).clamp(64.0, 1.0e6) as u64
    };

    'walks: loop {
        stats.walks += 1;
        // Fresh start: one pair of scalar multiplications.
        let mut alpha = random_below(rng, n);
        let mut beta = random_below(rng, n);
        let mut x = match &comb {
            Some(c) => c.start(curve, &alpha, &beta),
            None => curve.add(
                &curve.scalar_mul(&alpha, d1),
                &curve.scalar_mul(&beta, d2),
            ),
        };
        let mut hits_this_walk = 0u64;
        let mut steps_this_walk = 0u64;
        let mut recent: VecDeque<u64> = VecDeque::with_capacity(CYCLE_WINDOW);
        loop {
            if relations.len() >= count {
                break 'walks;
            }
            if stats.trials >= params.max_trials {
                stats.exhausted = true;
                break 'walks;
            }
            steps_this_walk += 1;
            if steps_this_walk > max_walk_len {
                continue 'walks;
            }
            let hx = curve.hash64(&x);
            if recent.contains(&hx) {
                continue 'walks; // cycle: re-seed from a fresh random class
            }
            if recent.len() == CYCLE_WINDOW {
                recent.pop_front();
            }
            recent.push_back(hx);
            stats.trials += 1;
            if stats.trials.is_multiple_of(100_000) && std::env::var_os("HG_VERBOSE").is_some() {
                eprintln!(
                    "[ic/decomp] trials {} smooth {} relations {}/{} walks {} ops {}",
                    stats.trials,
                    stats.smooth,
                    relations.len(),
                    count,
                    stats.walks,
                    curve.group_ops() - walk0
                );
            }
            // 1-smoothness oracle: R splits over the degree-`decomp_bound` places.
            let decomp_bound = lp
                .as_deref()
                .map_or(fb.bound, |l| l.decomp_bound(fb.bound));
            let dec_opt = if params.kummer_filter {
                match curve.kummer_filter_smooth(&x, decomp_bound) {
                    Some(true) => {
                        stats.kummer_tested += 1;
                        stats.kummer_survivors += 1;
                        curve.decompose_after_kummer(&x, decomp_bound, rng)
                    }
                    Some(false) => {
                        stats.kummer_tested += 1;
                        stats.kummer_rejected += 1;
                        None
                    }
                    None => curve.decompose(&x, decomp_bound, rng),
                }
            } else {
                curve.decompose(&x, decomp_bound, rng)
            };
            if let Some(dec) = dec_opt {
                stats.smooth += 1;
                // Relation: Σ (+cᵢ) Pᵢ = α·D₁ + β·D₂.
                let places: Vec<(PlaceKey, i64)> =
                    dec.into_iter().map(|(k, c)| (k, c as i64)).collect();
                let resolved = if let Some(of) = params.fold_orbit.as_deref() {
                    resolve_places_orbit(curve.field(), fb, lp.as_deref_mut(), of, places)
                } else if params.fold_conjugate {
                    resolve_places_folded(curve.field(), fb, lp.as_deref_mut(), places)
                } else {
                    resolve_places(fb, lp.as_deref_mut(), places)
                };
                if let Some(resolved) = resolved {
                    let (mut rel_alpha, mut rel_beta) = (alpha.clone(), beta.clone());
                    let v: Vec<(usize, i64)>;
                    if let Some(of) = params.fold_orbit.as_deref() {
                        // Residues mod N: merge repeated columns (orbit-mates in
                        // one relation), drop zero sums, then scale the row so its
                        // first coefficient is 1 (the relation holds in a group of
                        // prime order N, so the right-hand side scales with it and
                        // the rows of one σ-orbit of divisors coincide).
                        let nn = of.n as i128;
                        let mut coeffs: HashMap<usize, i128> = HashMap::new();
                        for (i, c) in resolved {
                            let e = coeffs.entry(i).or_insert(0);
                            *e = (*e + c as i128) % nn;
                        }
                        let mut w: Vec<(usize, i64)> = coeffs
                            .into_iter()
                            .filter(|&(_, c)| c != 0)
                            .map(|(i, c)| (i, c as i64))
                            .collect();
                        w.sort_unstable();
                        if let Some(&(_, c0)) = w.first() {
                            let nb = BigUint::from(of.n);
                            let u = mod_inverse(&BigUint::from(c0 as u64), &nb)
                                .expect("N is prime and c0 is a non-zero residue");
                            let u64v = u.to_u64().expect("u < N < 2^60");
                            for e in w.iter_mut() {
                                e.1 = ((e.1 as u128 * u64v as u128) % of.n as u128) as i64;
                            }
                            rel_alpha = (&rel_alpha * &u) % &nb;
                            rel_beta = (&rel_beta * &u) % &nb;
                        }
                        v = w;
                    } else {
                        // Merge any repeated columns (multiplicities; with the
                        // conjugate folded, a place and its conjugate combine).
                        let mut coeffs: HashMap<usize, i64> = HashMap::new();
                        for (i, c) in resolved {
                            *coeffs.entry(i).or_insert(0) += c;
                        }
                        let mut w: Vec<(usize, i64)> =
                            coeffs.into_iter().filter(|&(_, c)| c != 0).collect();
                        w.sort_unstable();
                        v = w;
                    }
                    // R = identity with α = β = 0 is the empty relation.
                    let trivial = v.is_empty() && rel_alpha.is_zero() && rel_beta.is_zero();
                    let dedup_key = if params.fold_conjugate && params.fold_orbit.is_none() {
                        sign_normalised(&v)
                    } else {
                        v.clone()
                    };
                    if !trivial && seen.insert(dedup_key) {
                        relations.push(Relation {
                            coeffs: v,
                            alpha: rel_alpha,
                            beta: rel_beta,
                        });
                    } else {
                        stats.duplicates += 1;
                    }
                }
                hits_this_walk += 1;
                if params.restart_every > 0 && hits_this_walk >= params.restart_every {
                    continue 'walks;
                }
            }
            // Step by one precomputed class: a single group addition, with the
            // exponents tracked so R = α·D₁ + β·D₂ stays exact.
            let j = (hx % r) as usize;
            let st = &steps[j];
            alpha = (&alpha + &st.u) % n;
            beta = (&beta + &st.w) % n;
            x = curve.add(&x, &st.elem);
        }
    }
    stats.walk_ops = curve.group_ops() - walk0;
    Ok((relations, stats))
}

// ── Order from the relation lattice ─────────────────────────────────────

/// Primes just below `2^61` for Chinese remaindering.
pub(crate) fn crt_primes(count: usize) -> Vec<u64> {
    let mut out = Vec::with_capacity(count);
    let mut c = (1u64 << 61) - 1;
    while out.len() < count {
        if is_prime_u64(c) {
            out.push(c);
        }
        c -= 2;
    }
    out
}

fn mulmod64(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % m as u128) as u64
}

fn powmod64(mut a: u64, mut e: u64, m: u64) -> u64 {
    let mut r = 1u64;
    a %= m;
    while e > 0 {
        if e & 1 == 1 {
            r = mulmod64(r, a, m);
        }
        a = mulmod64(a, a, m);
        e >>= 1;
    }
    r
}

fn inv64(a: u64, m: u64) -> u64 {
    powmod64(a, m - 2, m)
}

/// Multiplications mod `m` in [`inv64`]: one squaring per bit of `m − 2`
/// and one product per set bit.
pub(crate) fn inv64_mulmods(m: u64) -> u64 {
    let e = m - 2;
    (64 - e.leading_zeros() + e.count_ones()) as u64
}

/// Determinant of a square integer matrix modulo a prime `m`.
pub(crate) fn det_mod(rows: &[Vec<i64>], m: u64) -> u64 {
    det_mod_counted(rows, m).0
}

/// [`det_mod`] and the multiplications mod `m` it made: the pivots into
/// the determinant, the pivot inverses (Fermat) and the elimination.
pub(crate) fn det_mod_counted(rows: &[Vec<i64>], m: u64) -> (u64, u64) {
    let n = rows.len();
    let mut mulmods = 0u64;
    let mut a: Vec<Vec<u64>> = rows
        .iter()
        .map(|r| {
            r.iter()
                .map(|&x| ((x % m as i64 + m as i64) % m as i64) as u64)
                .collect()
        })
        .collect();
    let mut det = 1u64;
    for c in 0..n {
        let Some(piv) = (c..n).find(|&r| a[r][c] != 0) else {
            return (0, mulmods);
        };
        if piv != c {
            a.swap(piv, c);
            det = m - det;
            if det == m {
                det = 0;
            }
        }
        det = mulmod64(det, a[c][c], m);
        let inv = inv64(a[c][c], m);
        mulmods += 1 + inv64_mulmods(m);
        let pivot_row = a[c].clone();
        for r in c + 1..n {
            if a[r][c] == 0 {
                continue;
            }
            let f = mulmod64(a[r][c], inv, m);
            mulmods += 1 + (n - c) as u64;
            let row = &mut a[r];
            for k in c..n {
                let sub = mulmod64(f, pivot_row[k], m);
                row[k] = if row[k] >= sub {
                    row[k] - sub
                } else {
                    row[k] + m - sub
                };
            }
        }
    }
    (det, mulmods)
}

/// Exact determinant of a square integer matrix (Hadamard bound + CRT).
pub fn det_exact(rows: &[Vec<i64>]) -> BigInt {
    let n = rows.len();
    if n == 0 {
        return BigInt::one();
    }
    let mut bits = 1.0f64;
    for r in rows {
        let norm2: f64 = r.iter().map(|&x| (x as f64) * (x as f64)).sum();
        bits += 0.5 * norm2.max(1.0).log2();
    }
    let count = ((bits + 2.0) / 60.0).ceil() as usize + 1;
    let primes = crt_primes(count);
    let residues: Vec<u64> = primes.par_iter().map(|&m| det_mod(rows, m)).collect();
    // Garner / incremental CRT in BigInt, symmetric range.
    let mut x = BigInt::zero();
    let mut modulus = BigInt::one();
    for (&m, &r) in primes.iter().zip(residues.iter()) {
        let mb = BigInt::from(m);
        // Find t with x + modulus·t ≡ r (mod m).
        let cur = ((&x % &mb) + &mb) % &mb;
        let diff = ((BigInt::from(r) - cur) % &mb + &mb) % &mb;
        let modinv = {
            let mm = (&modulus % &mb).to_u64().unwrap_or(0);
            inv64(mm, m)
        };
        let t = (diff * BigInt::from(modinv)) % &mb;
        x += &modulus * t;
        modulus *= &mb;
    }
    let half = &modulus >> 1u32;
    if x > half {
        x -= &modulus;
    }
    x
}

/// The first rows, in the given order, that are linearly independent modulo
/// `2^61 − 1` (greedy elimination); at most `ncols` of them.
fn independent_rows(dense: &[Vec<i64>], ncols: usize, order: &[usize]) -> Vec<usize> {
    let m = (1u64 << 61) - 1;
    let mut pivots: Vec<Option<Vec<u64>>> = vec![None; ncols];
    let mut chosen = Vec::with_capacity(ncols);
    for &ri in order {
        let mut row: Vec<u64> = dense[ri]
            .iter()
            .map(|&x| ((x % m as i64 + m as i64) % m as i64) as u64)
            .collect();
        let mut lead = None;
        for c in 0..ncols {
            if row[c] == 0 {
                continue;
            }
            match &pivots[c] {
                Some(p) => {
                    let f = row[c];
                    for k in c..ncols {
                        let sub = mulmod64(f, p[k], m);
                        row[k] = if row[k] >= sub {
                            row[k] - sub
                        } else {
                            row[k] + m - sub
                        };
                    }
                }
                None => {
                    lead = Some(c);
                    break;
                }
            }
        }
        if let Some(c) = lead {
            let inv = inv64(row[c], m);
            for x in row.iter_mut().skip(c) {
                *x = mulmod64(*x, inv, m);
            }
            pivots[c] = Some(row);
            chosen.push(ri);
            if chosen.len() == ncols {
                break;
            }
        }
    }
    chosen
}

/// The index of the lattice spanned by the relation rows in `Z^{fb_size}`:
/// gcd of the determinants of `minors` random maximal minors.
///
/// This is a **candidate**, not a certified order. With `φ: Z^m → G` the
/// evaluation map, `K = ker φ` and `L ⊆ K` the lattice of the collected
/// (verified) relations, `[Z^m : L] = |⟨FB⟩| · [K : L]`: always a multiple
/// of the order of the subgroup generated by the factor base, equal to it
/// exactly when the relations span all of `K`, and in general neither `|G|`
/// nor `#Jac`. The gcd of a few sampled minors is a multiple of `[Z^m : L]`
/// and can carry a further spurious common factor. See
/// `docs/highgenus/ORDER_CERTIFICATION_AUDIT.md`.
pub fn lattice_index(
    relations: &[Relation],
    fb_size: usize,
    minors: usize,
    seed: u64,
) -> Result<BigUint, HgError> {
    // Places that occur in no relation are unconstrained: drop their
    // columns and compute the index of the lattice of the places that do
    // occur (the order of the subgroup they generate).
    let mut used = vec![false; fb_size];
    for r in relations {
        for &(i, _) in &r.coeffs {
            used[i] = true;
        }
    }
    let mut col_of = vec![usize::MAX; fb_size];
    let mut ncols = 0;
    for i in 0..fb_size {
        if used[i] {
            col_of[i] = ncols;
            ncols += 1;
        }
    }
    let fb_size = ncols;
    if relations.len() < fb_size {
        return Err(HgError::Unsupported(
            "fewer relations than factor-base elements",
        ));
    }
    let dense: Vec<Vec<i64>> = relations
        .iter()
        .map(|r| {
            let mut row = vec![0i64; fb_size];
            for &(i, c) in &r.coeffs {
                row[col_of[i]] = c;
            }
            row
        })
        .collect();
    let mut rng = StdRng::seed_from_u64(seed);
    let mut acc = BigInt::zero();
    let mut tried = 0;
    let mut used = 0;
    while used < minors && tried < 4 * minors + 8 {
        tried += 1;
        // A random order of the rows; the first `fb_size` rows that are
        // independent modulo a 61-bit prime form a maximal minor that is
        // nonsingular by construction (a plain random subset is mostly
        // singular when rows repeat or relations are few, and then the gcd
        // of the few nonsingular minors is a meaningless huge multiple).
        let mut idx: Vec<usize> = (0..dense.len()).collect();
        for i in (1..idx.len()).rev() {
            let j = (rng.next_u64() as usize) % (i + 1);
            idx.swap(i, j);
        }
        let chosen = independent_rows(&dense, fb_size, &idx);
        if chosen.len() < fb_size {
            return Err(HgError::Exhausted(
                "the relations do not span the factor base (rank below the number of places)",
            ));
        }
        let sub: Vec<Vec<i64>> = chosen.iter().map(|&i| dense[i].clone()).collect();
        let d = det_exact(&sub);
        if d.is_zero() {
            continue;
        }
        used += 1;
        acc = acc.gcd(&d);
    }
    if used == 0 {
        return Err(HgError::Exhausted(
            "every sampled minor was singular (relations do not span)",
        ));
    }
    acc.abs().to_biguint().ok_or(HgError::Exhausted("gcd"))
}

/// Order report. `order` is the **candidate** lattice index of the collected
/// relations: a multiple of the factor-base subgroup's order, equal to it
/// only when the collected lattice is complete, and not a certified `#Jac`;
/// see [`lattice_index`].
#[derive(Clone, Debug)]
pub struct OrderReport {
    pub order: BigUint,
    pub fb_size: usize,
    pub stats: SearchStats,
    pub relations: usize,
    pub la_ms: u128,
    /// `h·R = 0` held for every random `R` tried.
    pub annihilates_random: bool,
    pub within_hasse_weil: bool,
}

/// Compute the order of the subgroup generated by the factor base.
pub fn index_calculus_group_order<C: IndexCalculusCurve>(
    curve: &C,
    fb: &FactorBase<C::Elem>,
    params: &IcParams,
) -> Result<OrderReport, HgError> {
    let mut rng = StdRng::seed_from_u64(params.seed);
    let count = fb.len() + params.extra_relations.max(fb.len() / 4);
    let (relations, stats) = collect_relations(curve, fb, None, count, params, &mut rng)?;
    if stats.exhausted {
        return Err(HgError::Exhausted("relation search trials (order mode)"));
    }
    let t0 = Instant::now();
    let order = lattice_index(&relations, fb.len(), 3, params.seed ^ 0xabcd)?;
    let la_ms = t0.elapsed().as_millis();
    let mut annihilates = true;
    for _ in 0..3 {
        let idx = (rng.next_u64() as usize) % fb.len();
        let r = &fb.places[idx].elem;
        if !curve.is_identity(&curve.scalar_mul(&order, r)) {
            annihilates = false;
        }
    }
    let within = hasse_weil_contains(curve.field().q_f64(), curve.genus(), &order);
    Ok(OrderReport {
        order,
        fb_size: fb.len(),
        stats,
        relations: relations.len(),
        la_ms,
        annihilates_random: annihilates,
        within_hasse_weil: within,
    })
}

/// `(√p − 1)^{2g} ≤ h ≤ (√p + 1)^{2g}` in floating point.
pub fn hasse_weil_contains(p: f64, genus: u32, h: &BigUint) -> bool {
    let lh = h.bits() as f64; // coarse: log2 within 1 bit
    let s = p.sqrt();
    let lo = 2.0 * genus as f64 * (s - 1.0).max(1e-9).log2();
    let hi = 2.0 * genus as f64 * (s + 1.0).log2();
    lh + 1.0 >= lo && lh - 1.0 <= hi
}

// ── DLP mod N ───────────────────────────────────────────────────────────

/// DLP report.
#[derive(Clone, Debug)]
pub struct DlpReport {
    pub k: BigUint,
    pub fb_size: usize,
    pub stats: SearchStats,
    pub relations: usize,
    pub la_ms: u128,
    /// Dense system dimension after dropping unused columns.
    pub la_dim: usize,
}

/// Solve `D₂ = k·D₁` in the subgroup of prime order `n < 2^63`.
pub fn index_calculus_dlp<C: IndexCalculusCurve>(
    curve: &C,
    fb: &FactorBase<C::Elem>,
    d1: &C::Elem,
    d2: &C::Elem,
    n: &BigUint,
    params: &IcParams,
) -> Result<DlpReport, HgError> {
    index_calculus_dlp_with_seed_relations(curve, fb, d1, d2, n, &[], params)
}

/// DLP solve with additional relations supplied by a geometric collector.
/// Each seed row is checked in the curve group before it enters the modular
/// system. The reported relation count includes seeds; search statistics only
/// cover the random-walk relations collected by this function.
pub fn index_calculus_dlp_with_seed_relations<C: IndexCalculusCurve>(
    curve: &C,
    fb: &FactorBase<C::Elem>,
    d1: &C::Elem,
    d2: &C::Elem,
    n: &BigUint,
    seeds: &[Relation],
    params: &IcParams,
) -> Result<DlpReport, HgError> {
    let n64 = n
        .to_u64()
        .filter(|&v| v < (1u64 << 63) && is_prime_u64(v))
        .ok_or(HgError::Unsupported("N must be a prime below 2^63"))?;
    dlp_core(curve, fb, d1, d2, n, seeds, params, |all, fb_size| {
        let (sol, dim) = solve_log_mod_n(all, fb_size, n64);
        (sol.map(BigUint::from), dim)
    })
}

/// [`index_calculus_dlp`] for a prime `N` of any size `5 ≤ N < 2^256`
/// ([`solve_log_mod_n_wide`] for the linear algebra, the scalar-multiplication
/// check unchanged). For `N < 2^63` it returns the same logarithm as
/// [`index_calculus_dlp`]. Not available with `params.fold_orbit` (the orbit
/// fold reduces its coefficients modulo a `u64` `N`).
pub fn index_calculus_dlp_wide<C: IndexCalculusCurve>(
    curve: &C,
    fb: &FactorBase<C::Elem>,
    d1: &C::Elem,
    d2: &C::Elem,
    n: &BigUint,
    params: &IcParams,
) -> Result<DlpReport, HgError> {
    index_calculus_dlp_wide_with_seed_relations(curve, fb, d1, d2, n, &[], params)
}

/// [`index_calculus_dlp_with_seed_relations`] for a prime `5 ≤ N < 2^256`.
pub fn index_calculus_dlp_wide_with_seed_relations<C: IndexCalculusCurve>(
    curve: &C,
    fb: &FactorBase<C::Elem>,
    d1: &C::Elem,
    d2: &C::Elem,
    n: &BigUint,
    seeds: &[Relation],
    params: &IcParams,
) -> Result<DlpReport, HgError> {
    if !wide_modulus_ok(n) {
        return Err(HgError::Unsupported("N must be a prime in 5..2^256"));
    }
    if params.fold_orbit.is_some() {
        return Err(HgError::Unsupported(
            "the orbit fold needs N below 2^60; use the narrow solver",
        ));
    }
    dlp_core(curve, fb, d1, d2, n, seeds, params, |all, fb_size| {
        solve_log_mod_n_wide(all, fb_size, n)
    })
}

/// The DLP loop shared by the narrow and wide entry points: replay the seed
/// rows in the group, collect relations, call `solve`, and accept a
/// logarithm only if `k·D₁ = D₂` in the curve group.
#[allow(clippy::too_many_arguments)]
fn dlp_core<C: IndexCalculusCurve>(
    curve: &C,
    fb: &FactorBase<C::Elem>,
    d1: &C::Elem,
    d2: &C::Elem,
    n: &BigUint,
    seeds: &[Relation],
    params: &IcParams,
    solve: impl Fn(&[Relation], usize) -> (Option<BigUint>, usize),
) -> Result<DlpReport, HgError> {
    for relation in seeds {
        let mut lhs = curve.identity();
        for &(index, coefficient) in &relation.coeffs {
            let place = fb.places.get(index).ok_or(HgError::BadDivisor(
                "seed relation factor-base index out of range",
            ))?;
            let term = curve.scalar_mul(&BigUint::from(coefficient.unsigned_abs()), &place.elem);
            lhs = curve.add(
                &lhs,
                &if coefficient < 0 {
                    curve.neg(&term)
                } else {
                    term
                },
            );
        }
        let rhs = curve.add(
            &curve.scalar_mul(&relation.alpha, d1),
            &curve.scalar_mul(&relation.beta, d2),
        );
        if lhs != rhs {
            return Err(HgError::BadDivisor("seed relation fails group replay"));
        }
    }
    let mut rng = StdRng::seed_from_u64(params.seed);
    let mut count = fb.len() + params.extra_relations;
    let mut all: Vec<Relation> = seeds.to_vec();
    let mut stats_total = SearchStats::default();
    for _round in 0..4 {
        if all.len() < count {
            let (rels, stats) = collect_relations(
                curve,
                fb,
                Some((d1, d2, n)),
                count - all.len(),
                params,
                &mut rng,
            )?;
            let exhausted = stats.exhausted;
            stats_total.trials += stats.trials;
            stats_total.smooth += stats.smooth;
            stats_total.duplicates += stats.duplicates;
            stats_total.walk_ops += stats.walk_ops;
            stats_total.setup_ops += stats.setup_ops;
            stats_total.walks += stats.walks;
            all.extend(rels);
            if exhausted {
                return Err(HgError::Exhausted("relation search trials (dlp mode)"));
            }
        }
        let t0 = Instant::now();
        if std::env::var_os("HG_VERBOSE").is_some() {
            eprintln!(
                "[ic] solving with {} relations over {} places",
                all.len(),
                fb.len()
            );
        }
        let (sol, dim) = solve(&all, fb.len());
        let la_ms = t0.elapsed().as_millis();
        if std::env::var_os("HG_VERBOSE").is_some() {
            eprintln!("[ic] solve {la_ms} ms dim {dim} -> {sol:?}");
        }
        if let Some(k) = sol {
            if curve.scalar_mul(&k, d1) == *d2 {
                return Ok(DlpReport {
                    k,
                    fb_size: fb.len(),
                    stats: stats_total,
                    relations: all.len(),
                    la_ms,
                    la_dim: dim,
                });
            }
            // A wrong solution means the N-part assumption failed; gather more relations and retry.
        }
        count += fb.len() / 4 + 16;
    }
    Err(HgError::Exhausted(
        "index calculus: no verified logarithm from the collected relations",
    ))
}

/// Solve for `x = log D₂` from relations `Σ r_P y_P − β x ≡ α (mod n)`.
/// Singleton factor-base columns are removed with their unique row: their
/// unknown log can satisfy that row for any assignment of the other unknowns.
/// Returns `(x, dimension of the remaining dense system)`.
/// `n` must be prime.
pub fn solve_log_mod_n(relations: &[Relation], fb_size: usize, n: u64) -> (Option<u64>, usize) {
    // Reduce and combine each row first. Repeated place indices can cancel
    // modulo n; only nonzero coefficients count toward singleton filtering.
    let red = |v: i64| -> u64 { (v as i128).rem_euclid(n as i128) as u64 };
    let sparse: Vec<Vec<(usize, u64)>> = relations
        .iter()
        .map(|r| {
            let mut row = BTreeMap::<usize, u64>::new();
            for &(i, c) in &r.coeffs {
                let entry = row.entry(i).or_default();
                *entry = ((*entry as u128 + red(c) as u128) % n as u128) as u64;
            }
            row.into_iter().filter(|&(_, c)| c != 0).collect()
        })
        .collect();
    let mut column_rows = vec![Vec::new(); fb_size];
    for (r, row) in sparse.iter().enumerate() {
        for &(i, _) in row {
            column_rows[i].push(r);
        }
    }
    let mut degree: Vec<usize> = column_rows.iter().map(Vec::len).collect();
    let mut active = vec![true; relations.len()];
    let mut queue: VecDeque<usize> = degree
        .iter()
        .enumerate()
        .filter_map(|(i, &d)| (d == 1).then_some(i))
        .collect();
    while let Some(c) = queue.pop_front() {
        if degree[c] != 1 {
            continue;
        }
        let Some(&r) = column_rows[c].iter().find(|&&r| active[r]) else {
            continue;
        };
        active[r] = false;
        for &(i, _) in &sparse[r] {
            degree[i] -= 1;
            if degree[i] == 1 {
                queue.push_back(i);
            }
        }
    }
    // Columns: used factor-base places (compressed), then x.
    let mut col_of = vec![usize::MAX; fb_size];
    let mut ncols = 0;
    for i in 0..fb_size {
        if degree[i] != 0 {
            col_of[i] = ncols;
            ncols += 1;
        }
    }
    let xcol = ncols;
    let width = ncols + 2; // + x + rhs
    let mut mat: Vec<Vec<u64>> = relations
        .iter()
        .zip(&sparse)
        .zip(&active)
        .filter_map(|((r, coeffs), &keep)| {
            if !keep {
                return None;
            }
            let mut row = vec![0u64; width];
            for &(i, c) in coeffs {
                row[col_of[i]] = c;
            }
            let beta = (&r.beta % n).to_u64().unwrap_or(0);
            row[xcol] = if beta == 0 { 0 } else { n - beta };
            row[xcol + 1] = (&r.alpha % n).to_u64().unwrap_or(0);
            Some(row)
        })
        .collect();
    let rows = mat.len();
    let mut pivot_row = 0usize;
    for c in 0..=xcol {
        if pivot_row >= rows {
            break;
        }
        let Some(piv) = (pivot_row..rows).find(|&r| mat[r][c] != 0) else {
            continue;
        };
        mat.swap(piv, pivot_row);
        let inv = inv64(mat[pivot_row][c], n);
        for k in c..width {
            mat[pivot_row][k] = mulmod64(mat[pivot_row][k], inv, n);
        }
        let prow = mat[pivot_row].clone();
        let (above, rest) = mat.split_at_mut(pivot_row);
        let below = &mut rest[1..];
        let eliminate = |row: &mut Vec<u64>| {
            if row[c] == 0 {
                return;
            }
            let f = row[c];
            for k in c..width {
                if prow[k] == 0 {
                    continue;
                }
                let sub = mulmod64(f, prow[k], n);
                row[k] = if row[k] >= sub {
                    row[k] - sub
                } else {
                    row[k] + n - sub
                };
            }
        };
        if c == xcol {
            above.par_iter_mut().for_each(eliminate);
        }
        below.par_iter_mut().for_each(eliminate);
        pivot_row += 1;
    }
    // Find a row with a pivot at x and zeros elsewhere.
    for row in &mat {
        if row[xcol] == 1 && row[..xcol].iter().all(|&v| v == 0) {
            return (Some(row[xcol + 1]), ncols + 1);
        }
    }
    (None, ncols + 1)
}

/// Whether `n` is a modulus [`solve_log_mod_n_wide`] accepts: a (probable)
/// prime with `5 ≤ n < 2^256`.
pub fn wide_modulus_ok(n: &BigUint) -> bool {
    if n < &BigUint::from(5u32) || n.bits() > 256 {
        return false;
    }
    match n.to_u64() {
        Some(v) => is_prime_u64(v),
        None => super::fp::is_probable_prime(n),
    }
}

/// [`solve_log_mod_n`] for a prime modulus of any size `5 ≤ n < 2^256`:
/// the same system `Σ r_P y_P − β x ≡ α (mod n)`, solved by
/// [`super::sparse::solve_log_sparse`] (structured elimination with a dense
/// or Wiedemann finish, in `u64`, 128/192-bit or 256-bit Montgomery
/// arithmetic as `n` requires). Returns `(x, columns + 1)`, `columns` being
/// the number of factor-base columns that occur; `x` is `None` for a
/// modulus that is not accepted ([`wide_modulus_ok`]), an underdetermined
/// system or an inconsistent one. As for the narrow solver the caller must
/// verify `x` by a scalar multiplication in the group; this only solves.
pub fn solve_log_mod_n_wide(
    relations: &[Relation],
    fb_size: usize,
    n: &BigUint,
) -> (Option<BigUint>, usize) {
    if !wide_modulus_ok(n) {
        return (None, 0);
    }
    let solved = super::sparse::solve_log_sparse(relations, fb_size, n);
    let dim = solved.stats.columns_in + 1;
    (solved.x, dim)
}

/// Largest prime factor of `h` found by trial division and Brent rho,
/// with the cofactor; `None` if a composite cofactor above the rho budget
/// remains unfactored.
pub fn largest_prime_factor(h: &BigUint, rho_budget: u64) -> Option<(BigUint, BigUint)> {
    let one = BigUint::one();
    let mut rest = h.clone();
    let mut primes: Vec<BigUint> = Vec::new();
    // Trial division to 2^16.
    let mut d = 2u64;
    while d < 65_536 && rest > one {
        let db = BigUint::from(d);
        if (&rest % &db).is_zero() {
            primes.push(db.clone());
            while (&rest % &db).is_zero() {
                rest /= &db;
            }
        }
        d += if d == 2 { 1 } else { 2 };
    }
    let mut stack = vec![rest];
    while let Some(c) = stack.pop() {
        if c <= one {
            continue;
        }
        if super::jacobi::is_probable_prime_big(&c) {
            primes.push(c);
            continue;
        }
        let f = brent_rho(&c, rho_budget)?;
        let g = &c / &f;
        stack.push(f);
        stack.push(g);
    }
    let n = primes.into_iter().max()?;
    let cof = h / &n;
    Some((n, cof))
}

fn brent_rho(n: &BigUint, budget: u64) -> Option<BigUint> {
    let two = BigUint::from(2u32);
    if (n % &two).is_zero() {
        return Some(two);
    }
    let mut rng = StdRng::seed_from_u64(n.bits());
    for _ in 0..8 {
        let c = random_below(&mut rng, n);
        let mut x = random_below(&mut rng, n);
        let mut y = x.clone();
        let mut d = BigUint::one();
        let mut steps = 0u64;
        let f = |v: &BigUint| (v * v + &c) % n;
        while d.is_one() && steps < budget {
            x = f(&x);
            y = f(&f(&y));
            let diff = if x > y { &x - &y } else { &y - &x };
            d = diff.gcd(n);
            steps += 1;
        }
        if !d.is_one() && d != *n {
            return Some(d);
        }
    }
    None
}

/// Shared helper: `a⁻¹ mod n` as `BigUint`.
pub fn inverse_mod(a: &BigUint, n: &BigUint) -> Option<BigUint> {
    mod_inverse(a, n)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::highgenus::cantor::HyperellipticCurve;

    /// `--fast-places`: the fast degree-1 enumeration gives the places of
    /// the generic one (same keys, degrees and divisors, same order) and
    /// leaves the random stream in the same state, so every later draw (the
    /// relation stream) is unchanged. Covers `p ≡ 1` and `3 (mod 4)`,
    /// genera 1–3, bounds 1 and 2 (the generic degree-2 places follow the
    /// fast degree-1 ones on one stream) and curves with `f(a) = 0`.
    #[test]
    fn fast_places_match_the_generic_enumeration_and_stream() {
        use rand::rngs::StdRng;
        use rand::{RngCore, SeedableRng};
        let mut zero_roots = 0usize;
        let mut cases = 0usize;
        for &p in &[3u64, 5, 7, 11, 13, 17, 29, 101, 103, 257, 1009] {
            let field = Fp::new(p).unwrap();
            for genus in 1..=3u32 {
                for trial in 0..3u64 {
                    let mut crng = StdRng::seed_from_u64(p * 131 + u64::from(genus) * 7 + trial);
                    let Ok(curve) = HyperellipticCurve::random(field, genus, &mut crng) else {
                        continue;
                    };
                    for bound in 1..=2usize {
                        if bound == 2 && p > 103 {
                            continue;
                        }
                        let seed = 0xfa57 ^ p ^ (trial << 8) ^ ((bound as u64) << 16);
                        let mut r_gen = StdRng::seed_from_u64(seed);
                        let mut r_fast = StdRng::seed_from_u64(seed);
                        curve.set_fast_places(false);
                        let a = curve.enumerate_places(bound, &mut r_gen).unwrap();
                        curve.set_fast_places(true);
                        assert!(curve.fast_places_applies());
                        let b = curve.enumerate_places(bound, &mut r_fast).unwrap();
                        assert_eq!(a.len(), b.len(), "p={p} g={genus} B={bound}");
                        for (x, y) in a.iter().zip(&b) {
                            assert_eq!(x.key, y.key, "p={p} g={genus} B={bound}");
                            assert_eq!(x.degree, y.degree);
                            assert_eq!(x.elem, y.elem);
                        }
                        let tail_gen: Vec<u64> = (0..8).map(|_| r_gen.next_u64()).collect();
                        let tail_fast: Vec<u64> = (0..8).map(|_| r_fast.next_u64()).collect();
                        assert_eq!(tail_gen, tail_fast, "stream p={p} g={genus} B={bound}");
                        zero_roots += a
                            .iter()
                            .filter(|x| x.degree == 1 && x.key.r.is_zero())
                            .count();
                        cases += 1;
                    }
                }
            }
        }
        assert!(cases >= 60, "{cases} cases");
        assert!(zero_roots > 0, "no place with y = 0 was exercised");
    }

    /// `--fast-places` over odd **extension** base fields `F_{p^k}` (the
    /// lever of study `hec-fq2-20261208`, centred on `F_{p²}`): the fast
    /// degree-1 enumeration must give the generic one's places (same keys,
    /// degrees, divisors) and leave the random stream in the same state, so
    /// every later draw is unchanged. Covers `F_{p²}` (even degree, the
    /// Vitse–Joux base field) and `F_{p³}` with `p ≡ 1` and `3 (mod 4)` (odd
    /// degree, where `legendre(−1)` can be `−1` — the branch that proves the
    /// replay is sign-correct for any odd `q`). Bound 1 only (degree-1 is what
    /// the lever changes; the enumeration cost is `q = p^k`, kept small).
    #[test]
    fn fast_places_match_over_extension_fields() {
        use num_bigint::BigUint;
        use rand::rngs::StdRng;
        use rand::{RngCore, SeedableRng};
        let mut zero_roots = 0usize;
        let mut cases = 0usize;
        // (p, k): F_{p^2} for several p, and F_{p^3} for p ≡ 1 and 3 (mod 4).
        for &(p, k) in &[
            (3u64, 2u32),
            (5, 2),
            (7, 2),
            (11, 2),
            (13, 2),
            (17, 2),
            (3, 3),  // p ≡ 3 (mod 4), odd degree: q = 27 ≡ 3 (mod 4)
            (7, 3),  // p ≡ 3 (mod 4)
            (5, 3),  // p ≡ 1 (mod 4)
        ] {
            let field = Fp::new_ext(&BigUint::from(p), k).unwrap();
            for genus in 1..=3u32 {
                for trial in 0..3u64 {
                    let mut crng =
                        StdRng::seed_from_u64(p * 2131 + u64::from(k) * 97 + u64::from(genus) * 7 + trial);
                    let Ok(curve) = HyperellipticCurve::random(field, genus, &mut crng) else {
                        continue;
                    };
                    let seed = 0xf12a7 ^ p ^ (u64::from(k) << 8) ^ (trial << 16);
                    let mut r_gen = StdRng::seed_from_u64(seed);
                    let mut r_fast = StdRng::seed_from_u64(seed);
                    curve.set_fast_places(false);
                    let a = curve.enumerate_places(1, &mut r_gen).unwrap();
                    curve.set_fast_places(true);
                    assert!(
                        curve.fast_places_applies(),
                        "fast places should apply over F_{p}^{k}"
                    );
                    let b = curve.enumerate_places(1, &mut r_fast).unwrap();
                    assert_eq!(a.len(), b.len(), "count p={p} k={k} g={genus}");
                    for (x, y) in a.iter().zip(&b) {
                        assert_eq!(x.key, y.key, "key p={p} k={k} g={genus}");
                        assert_eq!(x.degree, y.degree);
                        assert_eq!(x.elem, y.elem, "elem p={p} k={k} g={genus}");
                    }
                    // The random stream must be left in the same state.
                    let tail_gen: Vec<u64> = (0..8).map(|_| r_gen.next_u64()).collect();
                    let tail_fast: Vec<u64> = (0..8).map(|_| r_fast.next_u64()).collect();
                    assert_eq!(tail_gen, tail_fast, "stream p={p} k={k} g={genus}");
                    zero_roots += a.iter().filter(|x| x.key.r.is_zero()).count();
                    cases += 1;
                }
            }
        }
        assert!(cases >= 60, "{cases} cases");
        assert!(zero_roots > 0, "no place with y = 0 was exercised");
    }

    /// The counted determinant: the value of `det_mod`, one product and a
    /// Fermat inverse per pivot, and `1 + (n − c)` per eliminated row.
    #[test]
    fn det_mod_counts_its_multiplications() {
        let m = crt_primes(1)[0];
        let inv = inv64_mulmods(m);
        let diag = vec![vec![3, 0, 0], vec![0, 5, 0], vec![0, 0, 7]];
        assert_eq!(det_mod_counted(&diag, m), (105, 3 * (1 + inv)));
        // [[1, 2], [3, 4]]: one row below the first pivot, two columns.
        let a = vec![vec![1, 2], vec![3, 4]];
        assert_eq!(det_mod_counted(&a, m), (m - 2, 2 * (1 + inv) + 3));
        assert_eq!(det_mod(&a, m), m - 2);
        assert_eq!(det_mod_counted(&[vec![0, 1], vec![0, 2]], m).0, 0);
    }

    /// `solve_log_mod_n` at the top of the accepted range, n = 2^63 − 25
    /// (prime). A coefficient 30 made the old `(v % n) + n` overflow i64.
    #[test]
    fn solve_log_mod_n_near_2p63() {
        let n: u64 = (1u64 << 63) - 25;
        let x0 = 12_345u64;
        let rels = vec![
            // y0 = 7
            Relation {
                coeffs: vec![(0, 1)],
                alpha: BigUint::from(7u32),
                beta: BigUint::zero(),
            },
            // 30·y0 − x = 210 − x0
            Relation {
                coeffs: vec![(0, 30)],
                alpha: BigUint::from(n - (x0 - 210)),
                beta: BigUint::one(),
            },
            // −5·y1 = −35  (negative coefficient)
            Relation {
                coeffs: vec![(1, -5)],
                alpha: BigUint::from(n - 35),
                beta: BigUint::zero(),
            },
        ];
        let (sol, dim) = solve_log_mod_n(&rels, 2, n);
        assert_eq!(sol, Some(x0));
        assert_eq!(dim, 2); // y1 and its unique row are peeled.
    }

    #[test]
    fn singleton_chain_and_cancelled_column_preserve_log() {
        let rels = vec![
            // a + b = 11, b - x = 5; neither can constrain x after a is peeled.
            Relation {
                coeffs: vec![(0, 1), (1, 1)],
                alpha: 11u32.into(),
                beta: BigUint::zero(),
            },
            Relation {
                coeffs: vec![(1, 1)],
                alpha: 5u32.into(),
                beta: BigUint::one(),
            },
            // The repeated index cancels, leaving -x = -4.
            Relation {
                coeffs: vec![(2, 1), (2, -1)],
                alpha: 97u32.into(),
                beta: BigUint::one(),
            },
        ];
        let (sol, dim) = solve_log_mod_n(&rels, 3, 101);
        assert_eq!(sol, Some(4));
        assert_eq!(dim, 1);
    }

    #[test]
    fn det_exact_matches_small_cases() {
        let m = vec![vec![2i64, 1], vec![7, 4]];
        assert_eq!(det_exact(&m), BigInt::from(1));
        let m = vec![vec![0i64, 1, 0], vec![1, 0, 0], vec![0, 0, 5]];
        assert_eq!(det_exact(&m), BigInt::from(-5));
        // A 12×12 matrix with a known determinant: diagonal 3 with ones above.
        let n = 12;
        let mut m = vec![vec![0i64; n]; n];
        for i in 0..n {
            m[i][i] = 3;
            if i + 1 < n {
                m[i][i + 1] = 1;
            }
        }
        assert_eq!(det_exact(&m), BigInt::from(3i64.pow(12)));
    }

    fn rank_mod(rows: &[Vec<i64>], m: u64) -> usize {
        let mut a: Vec<Vec<u64>> = rows
            .iter()
            .map(|r| {
                r.iter()
                    .map(|&x| ((x % m as i64 + m as i64) % m as i64) as u64)
                    .collect()
            })
            .collect();
        let n = a.first().map(|r| r.len()).unwrap_or(0);
        let mut rank = 0;
        for c in 0..n {
            let Some(piv) = (rank..a.len()).find(|&r| a[r][c] != 0) else {
                continue;
            };
            a.swap(piv, rank);
            let inv = inv64(a[rank][c], m);
            let prow: Vec<u64> = a[rank].iter().map(|&v| mulmod64(v, inv, m)).collect();
            for r in 0..a.len() {
                if r != rank && a[r][c] != 0 {
                    let f = a[r][c];
                    for k in 0..n {
                        let sub = mulmod64(f, prow[k], m);
                        a[r][k] = if a[r][k] >= sub {
                            a[r][k] - sub
                        } else {
                            a[r][k] + m - sub
                        };
                    }
                }
            }
            rank += 1;
        }
        rank
    }

    #[test]
    fn relation_lattice_has_full_rank() {
        let k = Fp::new(23).unwrap();
        let c = HyperellipticCurve::new(k, Poly::from_coeffs(vec![1, 1, 2, 3, 0, 1], &k)).unwrap();
        let mut rng = StdRng::seed_from_u64(11);
        let fb = build_factor_base(&c, 1, &mut rng).unwrap();
        let params = IcParams {
            extra_relations: 12,
            seed: 3,
            ..Default::default()
        };
        let (rels, stats) =
            collect_relations(&c, &fb, None, fb.len() + 12, &params, &mut rng).unwrap();
        assert!(stats.smooth >= rels.len() as u64);
        let dense: Vec<Vec<i64>> = rels
            .iter()
            .map(|r| {
                let mut row = vec![0i64; fb.len()];
                for &(i, v) in &r.coeffs {
                    row[i] = v;
                }
                row
            })
            .collect();
        assert_eq!(
            rank_mod(&dense, (1u64 << 61) - 1),
            fb.len(),
            "relations span the lattice"
        );
        // Check each relation actually holds in the group.
        for r in rels.iter().take(20) {
            let mut acc = c.identity();
            for &(i, v) in &r.coeffs {
                let e = if v >= 0 {
                    c.scalar_mul(&BigUint::from(v as u64), &fb.places[i].elem)
                } else {
                    c.neg(&c.scalar_mul(&BigUint::from((-v) as u64), &fb.places[i].elem))
                };
                acc = c.add(&acc, &e);
            }
            assert!(
                c.is_identity(&acc),
                "relation does not hold: {:?}",
                r.coeffs
            );
        }
    }

    #[test]
    fn weight_cap_bounds_row_weight_and_relations_hold() {
        // Same genus-2 toy. With a small support cap every recorded relation
        // must still hold in the group and have bounded row weight.
        let k = Fp::new(23).unwrap();
        let c = HyperellipticCurve::new(k, Poly::from_coeffs(vec![1, 1, 2, 3, 0, 1], &k)).unwrap();
        let mut rng = StdRng::seed_from_u64(11);
        let fb = build_factor_base(&c, 1, &mut rng).unwrap();
        let cap = 4usize;
        let params = IcParams {
            extra_relations: 12,
            weight_cap: cap,
            seed: 3,
            ..Default::default()
        };
        let (rels, _stats) =
            collect_relations(&c, &fb, None, fb.len() + 12, &params, &mut rng).unwrap();
        assert!(!rels.is_empty(), "capped walk still yields relations");
        let support_cap = cap.max(c.genus() as usize + 1);
        let bound = support_cap + c.genus() as usize; // expo (<= cap) + decomposition (<= g)
        for r in &rels {
            assert!(
                r.coeffs.len() <= bound,
                "row weight {} exceeds cap bound {}: {:?}",
                r.coeffs.len(),
                bound,
                r.coeffs
            );
            // Relation holds in the group: Σ c_i P_i = 0 (no DLP target here).
            let mut acc = c.identity();
            for &(i, v) in &r.coeffs {
                let e = if v >= 0 {
                    c.scalar_mul(&BigUint::from(v as u64), &fb.places[i].elem)
                } else {
                    c.neg(&c.scalar_mul(&BigUint::from((-v) as u64), &fb.places[i].elem))
                };
                acc = c.add(&acc, &e);
            }
            assert!(
                c.is_identity(&acc),
                "capped relation does not hold: {:?}",
                r.coeffs
            );
        }
    }

    #[test]
    fn order_and_dlp_on_a_genus_two_toy() {
        // y² = x⁵ + 3x³ + 2x² + x + 1 over F_23.
        let k = Fp::new(23).unwrap();
        let c = HyperellipticCurve::new(k, Poly::from_coeffs(vec![1, 1, 2, 3, 0, 1], &k)).unwrap();
        let mut rng = StdRng::seed_from_u64(11);
        let fb = build_factor_base(&c, 1, &mut rng).unwrap();
        assert!(fb.len() > 5);
        let params = IcParams {
            extra_relations: 12,
            seed: 3,
            ..Default::default()
        };
        let rep = index_calculus_group_order(&c, &fb, &params).unwrap();
        assert!(rep.annihilates_random, "{rep:?}");
        assert!(rep.within_hasse_weil, "{rep:?}");
        // Cross-check against the BigUint reference's brute-force order.
        let big_f = crate::prime_hyperelliptic::FpPoly::from_coeffs(
            c.f.c.iter().map(|x| x.to_biguint()).collect(),
            BigUint::from(23u32),
        );
        let cb = crate::prime_hyperelliptic::HyperellipticCurveP::try_new(
            BigUint::from(23u32),
            big_f,
            2,
        )
        .unwrap();
        let brute = crate::prime_hyperelliptic::brute_force_jac_order(&cb);
        assert_eq!(rep.order, brute);
        // DLP in the largest prime-order subgroup.
        let (n, cof) = largest_prime_factor(&rep.order, 1_000_000).unwrap();
        let mut d1 = c.identity();
        while c.is_identity(&d1) {
            d1 = c.scalar_mul(&cof, &c.random_element(2, &mut rng));
        }
        let kk = BigUint::from(1234567u32) % &n;
        let d2 = c.scalar_mul(&kk, &d1);
        let rep = index_calculus_dlp(&c, &fb, &d1, &d2, &n, &params).unwrap();
        assert_eq!(rep.k, kk);
    }

    /// A random consistent system `Σ c_i y_i − β x ≡ α (mod n)` with planted
    /// `y` and `x`: returns the relations and `x`.
    fn synthetic_system(
        n: &BigUint,
        cols: usize,
        rows: usize,
        seed: u64,
    ) -> (Vec<Relation>, BigUint) {
        let mut rng = StdRng::seed_from_u64(seed);
        let y: Vec<BigUint> = (0..cols).map(|_| random_below(&mut rng, n)).collect();
        let x = random_below(&mut rng, n);
        let nn = BigInt::from(n.clone());
        let mut rels = Vec::new();
        for _ in 0..rows {
            let width = 2 + (rng.next_u64() % 3) as usize;
            let mut coeffs: Vec<(usize, i64)> = Vec::new();
            while coeffs.len() < width {
                let col = (rng.next_u64() as usize) % cols;
                if coeffs.iter().any(|&(i, _)| i == col) {
                    continue;
                }
                let mut c = (rng.next_u64() % 11) as i64 - 5;
                if c == 0 {
                    c = 7;
                }
                coeffs.push((col, c));
            }
            let beta = random_below(&mut rng, n);
            let mut acc = -(BigInt::from(beta.clone()) * BigInt::from(x.clone()));
            for &(i, c) in &coeffs {
                acc += BigInt::from(c) * BigInt::from(y[i].clone());
            }
            let alpha = acc.mod_floor(&nn).to_biguint().unwrap();
            rels.push(Relation {
                coeffs,
                alpha,
                beta,
            });
        }
        (rels, x)
    }

    /// The wide solver recovers a planted logarithm modulo primes of 65,
    /// 130, 255 and 256 bits (all beyond the narrow solver's `2^63`).
    #[test]
    fn solve_log_mod_n_wide_recovers_the_log_beyond_64_bits() {
        let two = BigUint::from(2u32);
        let moduli = [
            two.pow(64) + 13u32,  // 65 bits
            two.pow(129) + 17u32, // 130 bits
            two.pow(255) - 19u32, // 255 bits
            two.pow(256) - 189u32, // largest prime below 2^256
        ];
        for (idx, n) in moduli.iter().enumerate() {
            assert!(wide_modulus_ok(n), "test modulus {idx} must be prime");
            assert!(n.to_u64().is_none(), "test modulus {idx} must not fit u64");
            let (rels, x) = synthetic_system(n, 10, 40, 100 + idx as u64);
            let (sol, dim) = solve_log_mod_n_wide(&rels, 10, n);
            assert_eq!(sol, Some(x), "modulus {idx} ({} bits)", n.bits());
            assert!(dim >= 1 && dim <= 11, "dim {dim}");
        }
    }

    /// Below `2^63` the wide and narrow solvers return the same logarithm
    /// (this fails if either one's convention for `α`, `β` or signs drifts).
    #[test]
    fn wide_and_narrow_solvers_agree_below_2p63() {
        let primes: [u64; 5] = [101, 1_000_003, 4_294_967_311, (1u64 << 61) - 1, (1u64 << 63) - 25];
        for (idx, &n64) in primes.iter().enumerate() {
            let n = BigUint::from(n64);
            let (rels, x) = synthetic_system(&n, 10, 40, 7 + idx as u64);
            let (narrow, _) = solve_log_mod_n(&rels, 10, n64);
            let (wide, _) = solve_log_mod_n_wide(&rels, 10, &n);
            assert_eq!(narrow.map(BigUint::from), wide, "N = {n64}");
            assert_eq!(wide, Some(x), "N = {n64}");
        }
    }

    /// Moduli outside `5 ≤ N < 2^256`, composites and an inconsistent system
    /// are refused by the wide solver instead of giving a wrong logarithm.
    #[test]
    fn wide_solver_refuses_bad_moduli_and_inconsistent_systems() {
        let two = BigUint::from(2u32);
        let (rels, _) = synthetic_system(&BigUint::from(101u32), 4, 12, 1);
        for bad in [
            BigUint::from(0u32),
            BigUint::from(2u32),
            BigUint::from(3u32),
            BigUint::from(4u32),
            BigUint::from(100u32),
            two.pow(130) + 1u32, // divisible by 5
            two.pow(256),        // 257 bits
            two.pow(256) + 297u32,
        ] {
            assert!(!wide_modulus_ok(&bad), "{bad}");
            assert_eq!(solve_log_mod_n_wide(&rels, 4, &bad), (None, 0), "{bad}");
        }
        assert!(wide_modulus_ok(&BigUint::from(5u32)));
        assert!(wide_modulus_ok(&(two.pow(255) - 19u32)));
        // Same system, one right-hand side shifted: x is not determined.
        let n = two.pow(129) + 17u32;
        let (mut rels, _) = synthetic_system(&n, 4, 30, 5);
        rels[0].alpha = (&rels[0].alpha + 1u32) % &n;
        let (sol, _) = solve_log_mod_n_wide(&rels, 4, &n);
        assert_eq!(sol, None, "an inconsistent system must not give a log");
    }

    /// End to end on the genus-2 toy: the wide DLP entry point finds the
    /// same logarithm as the narrow one, and refuses a modulus outside its range.
    #[test]
    fn index_calculus_dlp_wide_agrees_with_narrow_on_a_genus_two_toy() {
        let k = Fp::new(23).unwrap();
        let c = HyperellipticCurve::new(k, Poly::from_coeffs(vec![1, 1, 2, 3, 0, 1], &k)).unwrap();
        let mut rng = StdRng::seed_from_u64(11);
        let fb = build_factor_base(&c, 1, &mut rng).unwrap();
        let params = IcParams {
            extra_relations: 12,
            seed: 3,
            ..Default::default()
        };
        let rep = index_calculus_group_order(&c, &fb, &params).unwrap();
        let (n, cof) = largest_prime_factor(&rep.order, 1_000_000).unwrap();
        let mut d1 = c.identity();
        while c.is_identity(&d1) {
            d1 = c.scalar_mul(&cof, &c.random_element(2, &mut rng));
        }
        let kk = BigUint::from(1234567u32) % &n;
        let d2 = c.scalar_mul(&kk, &d1);
        let narrow = index_calculus_dlp(&c, &fb, &d1, &d2, &n, &params).unwrap();
        let wide = index_calculus_dlp_wide(&c, &fb, &d1, &d2, &n, &params).unwrap();
        assert_eq!(narrow.k, kk);
        assert_eq!(wide.k, kk);
        // Same collection stream, same relations.
        assert_eq!(wide.relations, narrow.relations);
        // Out-of-range moduli: the narrow API still refuses 2^63 and above,
        // the wide one refuses what is not a prime in 5..2^256.
        let big = BigUint::from(2u32).pow(129) + 17u32;
        assert!(index_calculus_dlp(&c, &fb, &d1, &d2, &big, &params).is_err());
        let composite = &n * 2u32;
        assert!(index_calculus_dlp_wide(&c, &fb, &d1, &d2, &composite, &params).is_err());
        assert!(
            index_calculus_dlp_wide(&c, &fb, &d1, &d2, &BigUint::from(3u32), &params).is_err()
        );
    }

    /// The enumeration cap: the default refuses just above `1e8`, an explicit
    /// higher cap accepts the same field and bound, the boundary is
    /// inclusive, and a NaN or non-positive cap is refused.
    #[test]
    fn enumeration_cap_default_refuses_above_1e8_and_a_higher_cap_accepts() {
        // 9973 + 9973² = 99 470 702 < 1e8; 10007 + 10007² = 100 150 056 > 1e8.
        let below = Fp::new(9973).unwrap();
        let above = Fp::new(10007).unwrap();
        assert_eq!(DEFAULT_MAX_ENUMERATION, 1.0e8);
        assert!(check_enumeration(&below, 2).is_ok());
        assert!(matches!(
            check_enumeration(&above, 2),
            Err(HgError::Unsupported(_))
        ));
        assert!(check_enumeration_cap(&above, 2, DEFAULT_MAX_ENUMERATION).is_err());
        assert!(check_enumeration_cap(&above, 2, 1.0e9).is_ok());
        assert!(check_enumeration_cap(&above, 2, f64::INFINITY).is_ok());
        // A lower cap also works.
        assert!(check_enumeration_cap(&below, 2, 5.0e7).is_err());
        // Inclusive boundary: 31 + 31² = 992.
        let f31 = Fp::new(31).unwrap();
        assert!(check_enumeration_cap(&f31, 2, 991.0).is_err());
        assert!(check_enumeration_cap(&f31, 2, 992.0).is_ok());
        for bad in [f64::NAN, 0.0, -1.0] {
            assert!(check_enumeration_cap(&f31, 1, bad).is_err(), "{bad}");
        }
    }

    /// `build_factor_base` (and so every old caller) keeps the `1e8` cap and
    /// the same factor base; `build_factor_base_capped` with the default is
    /// identical, a lower cap refuses before enumerating, and a cap raised
    /// above the default is honoured by the hyperelliptic and superelliptic
    /// models while the trait default refuses a model without the override.
    #[test]
    fn build_factor_base_capped_keeps_the_old_paths_and_threads_the_cap() {
        let k = Fp::new(31).unwrap();
        let c = HyperellipticCurve::new(k, Poly::from_coeffs(vec![1, 1, 2, 3, 0, 1], &k)).unwrap();
        let old = build_factor_base(&c, 2, &mut StdRng::seed_from_u64(0)).unwrap();
        let same = build_factor_base_capped(
            &c,
            2,
            DEFAULT_MAX_ENUMERATION,
            &mut StdRng::seed_from_u64(0),
        )
        .unwrap();
        assert!(old.len() > 31, "degree-2 places enumerated");
        assert_eq!(old.len(), same.len());
        assert_eq!(crate::highgenus::relfile::fb_digest(&old), crate::highgenus::relfile::fb_digest(&same));
        // Cap 991 < 992 = 31 + 31²: refused before any enumeration; 992 passes.
        assert!(build_factor_base_capped(&c, 2, 991.0, &mut StdRng::seed_from_u64(0)).is_err());
        let exact = build_factor_base_capped(&c, 2, 992.0, &mut StdRng::seed_from_u64(0)).unwrap();
        assert_eq!(exact.len(), old.len());
        // A prime too large for the default: refused by the old entry points
        // (p = 10007, bound 2 would enumerate 1e8 polynomials) without
        // enumerating; the capped one refuses it as well when the cap is the default.
        let kb = Fp::new(10007).unwrap();
        let cb = HyperellipticCurve::new(kb, Poly::from_coeffs(vec![1, 1, 2, 3, 0, 1], &kb)).unwrap();
        let mut rng = StdRng::seed_from_u64(0);
        assert!(build_factor_base(&cb, 2, &mut rng).is_err());
        assert!(build_factor_base_capped(&cb, 2, DEFAULT_MAX_ENUMERATION, &mut rng).is_err());
        assert!(cb.enumerate_places(2, &mut rng).is_err());
        // The trait default (a model with no override: the C_{3,4} curve)
        // checks a lower cap itself and refuses a cost above the default
        // rather than ignoring the raised cap.
        let c34 = crate::highgenus::c34::C34Curve::random(kb, &mut StdRng::seed_from_u64(1)).unwrap();
        let e = c34
            .enumerate_places_capped(2, 1.0e9, &mut StdRng::seed_from_u64(0))
            .unwrap_err();
        assert!(
            matches!(e, HgError::Unsupported(m) if m.contains("not implemented")),
            "{e:?}"
        );
        assert!(c34
            .enumerate_places_capped(2, 5.0e7, &mut StdRng::seed_from_u64(0))
            .is_err());
        assert!(c34.enumerate_places(2, &mut StdRng::seed_from_u64(0)).is_err());
    }

    /// Remap a relation set to its used columns, so the iterative Wiedemann
    /// solver (which pays for and must determine every column) sees no all-zero
    /// column from a place the sample never hit. Returns the compacted
    /// relations and the number of distinct columns. The target logarithm is in
    /// `alpha`/`beta`, not in a column, so it is untouched.
    fn compress_columns(rels: &[Relation]) -> (Vec<Relation>, usize) {
        let mut map: HashMap<usize, usize> = HashMap::new();
        for r in rels {
            for &(i, _) in &r.coeffs {
                let next = map.len();
                map.entry(i).or_insert(next);
            }
        }
        let out = rels
            .iter()
            .map(|r| Relation {
                coeffs: r.coeffs.iter().map(|&(i, c)| (map[&i], c)).collect(),
                alpha: r.alpha.clone(),
                beta: r.beta.clone(),
            })
            .collect();
        (out, map.len())
    }

    /// Find a genus-`genus` hyperelliptic toy over `F_p` whose factor-base
    /// subgroup `⟨FB⟩` has prime order `n` (cofactor 1) that is comfortably
    /// larger than the factor base, plant `D₂ = k·D₁` with `D₁` of order `n`,
    /// and return `(curve, degree-1 factor base, n, D₁, D₂, k)`.
    ///
    /// The prime-order requirement matters for decomposition: `R = a·D₁ + b·D₂`
    /// lies in `⟨D₁⟩`, so the relations only ever sample the smooth classes of
    /// that subgroup. With `⟨D₁⟩ = ⟨FB⟩` of prime order `n ≫ |FB|`, every
    /// place's class lies in it and there are far more than `|FB|` smooth
    /// classes to draw, so the system is solvable.
    fn find_toy(
        p: u64,
        genus: usize,
        k_plant: u64,
        seed: u64,
    ) -> (HyperellipticCurve, FactorBase<Divisor>, BigUint, Divisor, Divisor, BigUint) {
        let k = Fp::new(p).unwrap();
        let deg = 2 * genus + 1;
        for trial in 0..96u64 {
            let mut rng = StdRng::seed_from_u64(seed ^ trial.wrapping_mul(0x9E37_79B9_7F4A_7C15));
            let mut coeffs: Vec<u64> = (0..deg).map(|_| rng.next_u64() % p).collect();
            if coeffs[0] == 0 {
                coeffs[0] = 1;
            }
            coeffs.push(1); // monic, degree 2g+1
            let Ok(c) = HyperellipticCurve::new(k, Poly::from_coeffs(coeffs, &k)) else {
                continue;
            };
            if c.genus() as usize != genus {
                continue;
            }
            let Ok(fb) = build_factor_base(&c, 1, &mut rng) else {
                continue;
            };
            if fb.len() < genus + 4 {
                continue;
            }
            let params = IcParams {
                extra_relations: 16,
                seed: seed ^ 0x51 ^ trial,
                ..Default::default()
            };
            let Ok(rep) = index_calculus_group_order(&c, &fb, &params) else {
                continue;
            };
            let Some((n, cof)) = largest_prime_factor(&rep.order, 1_000_000) else {
                continue;
            };
            // Prime factor-base group (cof = 1) that dwarfs the factor base.
            if cof != BigUint::one() || n < BigUint::from(20u64 * fb.len() as u64) {
                continue;
            }
            // D₁ = a random factor-base combination; in ⟨FB⟩ of prime order n,
            // so ord(D₁) = n unless D₁ = 0.
            let mut d1 = c.identity();
            for _ in 0..16 {
                if !c.is_identity(&d1) {
                    break;
                }
                let mut base = c.identity();
                for _ in 0..(genus + 2) {
                    let i = (rng.next_u64() as usize) % fb.len();
                    base = c.add(&base, &fb.places[i].elem);
                }
                d1 = base;
            }
            if c.is_identity(&d1) || !c.is_identity(&c.scalar_mul(&n, &d1)) {
                continue;
            }
            let kk = BigUint::from(k_plant) % &n;
            let d2 = c.scalar_mul(&kk, &d1);
            return (c, fb, n, d1, d2, kk);
        }
        panic!("find_toy: no prime-order toy instance for p={p} genus={genus}");
    }

    /// Stage 1: every `collect_relations_decomp` relation holds in the group,
    /// row weight is bounded by the genus (mean ≤ g+2), the structured
    /// (dense-fallback) solver recovers the planted `k`, and the iterative
    /// Wiedemann solver — the decomposition path's main solver — recovers `k`
    /// on at least one collection, never contradicts it, and builds no dense
    /// core. Mirrors `weight_cap_bounds_row_weight_and_relations_hold`.
    fn check_decomposition_stage1(
        c: &HyperellipticCurve,
        fb: &FactorBase<Divisor>,
        n: &BigUint,
        d1: &Divisor,
        d2: &Divisor,
        kk: &BigUint,
    ) {
        use crate::highgenus::sparse::{solve_log_sparse, solve_log_wiedemann};
        let g = c.genus() as usize;
        let target = 3 * fb.len() + 32;
        let mut wiedemann_successes = 0usize;
        let mut dense_ok = false;
        let mut validated_rows = false;
        for coll_seed in 0..3u64 {
            let params = IcParams {
                branches: 24,
                // Safety cap: a wrong instance fails fast instead of spinning.
                max_trials: 400_000,
                seed: coll_seed ^ 0xa11ce,
                ..Default::default()
            };
            let mut crng = StdRng::seed_from_u64(coll_seed);
            let (rels, stats) =
                collect_relations_decomp(c, fb, d1, d2, n, target, &params, None, &mut crng)
                    .unwrap();
            assert!(!stats.exhausted, "collector exhausted its trial cap: {stats:?}");
            assert!(rels.len() >= target, "collected {} of {target}", rels.len());
            assert!(stats.smooth >= rels.len() as u64);
            if !validated_rows {
                let mut weight_sum = 0usize;
                for r in &rels {
                    assert!(
                        r.coeffs.len() <= g,
                        "decomposition row weight {} exceeds genus {}: {:?}",
                        r.coeffs.len(),
                        g,
                        r.coeffs
                    );
                    weight_sum += r.coeffs.len();
                    // Relation holds in the group: Σ cᵢ Pᵢ = α·D₁ + β·D₂.
                    let mut lhs = c.identity();
                    for &(i, v) in &r.coeffs {
                        let term = c.scalar_mul(&BigUint::from(v.unsigned_abs()), &fb.places[i].elem);
                        lhs = c.add(&lhs, &if v < 0 { c.neg(&term) } else { term });
                    }
                    let rhs = c.add(&c.scalar_mul(&r.alpha, d1), &c.scalar_mul(&r.beta, d2));
                    assert_eq!(lhs, rhs, "decomposition relation does not hold: {:?}", r.coeffs);
                }
                let mean = weight_sum as f64 / rels.len() as f64;
                assert!(mean <= (g + 2) as f64, "mean row weight {mean} exceeds g+2");
                validated_rows = true;
            }
            // Over the used columns: dense fallback and iterative Wiedemann.
            let (compact, ncols) = compress_columns(&rels);
            let dense = solve_log_sparse(&compact, ncols, n);
            if let Some(v) = dense.x {
                assert_eq!(c.scalar_mul(&v, d1), *d2, "dense solve verifies in the group");
                assert_eq!(&(v % n), kk, "dense solve matches the planted k");
                dense_ok = true;
            }
            let w = solve_log_wiedemann(&compact, ncols, n);
            assert_eq!(w.stats.dense_rows, 0, "Wiedemann must not build a dense core");
            assert!(w.stats.input_nonzeros > 0);
            if let Some(v) = w.x {
                assert!(w.stats.consistent);
                assert_eq!(c.scalar_mul(&v, d1), *d2, "Wiedemann solve verifies in the group");
                assert_eq!(&(v % n), kk, "Wiedemann solve matches the planted k");
                wiedemann_successes += 1;
            }
        }
        assert!(dense_ok, "structured elimination recovered the planted log");
        assert!(
            wiedemann_successes >= 1,
            "iterative Wiedemann recovered the planted log on at least one collection"
        );
    }

    /// Stage 2: a reduced degree-1 factor base with the off-base places admitted
    /// as up to two large primes per relation, recombined by the structured
    /// solver's singleton elimination (GTTD, reusing the shared `LargePrimes`
    /// registry). Every produced relation must hold in the group and the planted
    /// `k` must be recovered.
    fn check_decomposition_stage2(
        c: &HyperellipticCurve,
        full_fb: &FactorBase<Divisor>,
        n: &BigUint,
        d1: &Divisor,
        d2: &Divisor,
        kk: &BigUint,
    ) {
        use crate::highgenus::sparse::solve_log_sparse;
        let reduced_len = (full_fb.len() * 2 / 3).max(c.genus() as usize + 2);
        let reduced_fb = {
            let mut places = full_fb.places.clone();
            places.truncate(reduced_len);
            let index = places
                .iter()
                .enumerate()
                .map(|(i, pl)| (pl.key.clone(), i))
                .collect();
            FactorBase {
                places,
                index,
                bound: full_fb.bound,
            }
        };
        assert!(reduced_fb.len() < full_fb.len(), "base is actually reduced");

        let mut lp_success = 0usize;
        let mut validated = false;
        for coll_seed in 0..3u64 {
            let mut lp = LargePrimes::new(reduced_fb.len(), 2);
            let params = IcParams {
                branches: 24,
                max_trials: 800_000,
                seed: coll_seed ^ 0xb0b,
                ..Default::default()
            };
            let mut crng = StdRng::seed_from_u64(coll_seed);
            let (rels, stats) = collect_relations_decomp(
                c,
                &reduced_fb,
                d1,
                d2,
                n,
                6 * reduced_fb.len() + 64,
                &params,
                Some(&mut lp),
                &mut crng,
            )
            .unwrap();
            assert!(!rels.is_empty());
            assert!(stats.smooth >= rels.len() as u64);
            // Column → place element: reduced-base columns directly, large-prime
            // columns via the full degree-1 base (which holds every such place).
            let elem_of = |col: usize| -> Divisor {
                if col < reduced_fb.len() {
                    reduced_fb.places[col].elem.clone()
                } else {
                    let key = &lp.keys[col - reduced_fb.len()];
                    full_fb.places[full_fb.index[key]].elem.clone()
                }
            };
            if !validated {
                for r in &rels {
                    let large = r.coeffs.iter().filter(|&&(i, _)| i >= reduced_fb.len()).count();
                    assert!(large <= 2, "more than two large primes: {:?}", r.coeffs);
                    let mut lhs = c.identity();
                    for &(i, v) in &r.coeffs {
                        let e = elem_of(i);
                        let term = c.scalar_mul(&BigUint::from(v.unsigned_abs()), &e);
                        lhs = c.add(&lhs, &if v < 0 { c.neg(&term) } else { term });
                    }
                    let rhs = c.add(&c.scalar_mul(&r.alpha, d1), &c.scalar_mul(&r.beta, d2));
                    assert_eq!(lhs, rhs, "large-prime relation does not hold: {:?}", r.coeffs);
                }
                validated = true;
            }
            // Structured elimination recombines the large primes (singleton
            // filtering) and recovers k.
            let solved = solve_log_sparse(&rels, lp.columns(), n);
            if let Some(v) = solved.x {
                assert_eq!(c.scalar_mul(&v, d1), *d2, "LP solve verifies in the group");
                assert_eq!(&(v % n), kk, "LP solve matches the planted k");
                lp_success += 1;
            }
        }
        assert!(validated, "validated the relations of at least one collection");
        assert!(
            lp_success >= 1,
            "structured elimination recovered k through the large-prime columns"
        );
    }

    /// Genus-3 hyperelliptic toy, known answer: both arms on one instance.
    #[test]
    fn decomposition_genus_three_known_answer_and_wiedemann() {
        let (c, fb, n, d1, d2, kk) = find_toy(31, 3, 987_654, 7);
        assert_eq!(c.genus(), 3);
        check_decomposition_stage1(&c, &fb, &n, &d1, &d2, &kk);
        check_decomposition_stage2(&c, &fb, &n, &d1, &d2, &kk);
    }

    /// The order-14 fold on `y² = x⁷ + a`: the orbit base has one place per 14,
    /// every relation (plain, and with the reduced base and large primes) holds in
    /// the group with the residue coefficients `μ^k·c mod N`, rows are normalised
    /// (first coefficient 1), and the sparse solver recovers the planted log from
    /// the system 14 times smaller. The unfolded and the order-2 folded runs on
    /// the same instance recover the same log.
    #[test]
    fn decomposition_orbit_fold_divides_the_columns_by_14_and_recovers_the_log() {
        use crate::highgenus::orbit::{testkit::toy_orbit_instance, OrbitFold};
        use crate::highgenus::sparse::solve_log_sparse;
        let (c, n, d1, d2, kk, p) = toy_orbit_instance(200, 0xf14);
        let f = c.field();
        let mut brng = StdRng::seed_from_u64(9);
        let full_fb = build_factor_base(&c, 1, &mut brng).unwrap();
        let of = Arc::new(OrbitFold::detect(&c, &n, &d1).expect("the fold applies"));
        let fb = fold_factor_base_orbit(f, full_fb.clone(), &of);
        assert_eq!(fb.len() * 14, full_fb.len(), "p = {p}: one column per orbit of 14 places");
        let nn = n.to_u64().unwrap();

        // Residue coefficients: Σ c_i · class(column i) = α D₁ + β D₂.
        let holds = |rels: &[Relation], elem_of: &dyn Fn(usize) -> Divisor| {
            for r in rels {
                assert!(r.coeffs.iter().all(|&(_, v)| v > 0 && (v as u64) < nn), "residues in (0, N)");
                if let Some(&(_, v)) = r.coeffs.first() {
                    assert_eq!(v, 1, "first coefficient normalised");
                }
                let mut lhs = c.identity();
                for &(i, v) in &r.coeffs {
                    lhs = c.add(&lhs, &c.scalar_mul(&BigUint::from(v as u64), &elem_of(i)));
                }
                let rhs = c.add(&c.scalar_mul(&r.alpha, &d1), &c.scalar_mul(&r.beta, &d2));
                assert_eq!(lhs, rhs, "orbit-folded relation does not hold: {:?}", r.coeffs);
            }
        };

        // Plain arm: every orbit a column.
        let mut plain_ok = false;
        let mut plain_rels = 0usize;
        for coll_seed in 0..3u64 {
            let params = IcParams {
                branches: 24,
                max_trials: 400_000,
                fold_orbit: Some(of.clone()),
                seed: coll_seed ^ 0x14,
                ..Default::default()
            };
            let mut crng = StdRng::seed_from_u64(coll_seed);
            let (rels, _stats) = collect_relations_decomp(
                &c, &fb, &d1, &d2, &n, fb.len() + 24, &params, None, &mut crng,
            )
            .unwrap();
            assert!(!rels.is_empty());
            holds(&rels, &|i| fb.places[i].elem.clone());
            let solved = solve_log_sparse(&rels, fb.len(), &n);
            if let Some(v) = solved.x {
                assert_eq!(c.scalar_mul(&v, &d1), d2, "orbit-folded solve verifies in the group");
                assert_eq!(v % &n, kk, "orbit-folded solve matches the planted k");
                plain_ok = true;
                plain_rels = rels.len();
            }
        }
        assert!(plain_ok, "the orbit-folded system recovered k");

        // Unfolded run on the same instance recovers the same k, with more relations.
        let params = IcParams {
            branches: 24,
            max_trials: 800_000,
            seed: 0x14,
            ..Default::default()
        };
        let mut crng = StdRng::seed_from_u64(1);
        let (urels, _s) = collect_relations_decomp(
            &c, &full_fb, &d1, &d2, &n, full_fb.len() + 24, &params, None, &mut crng,
        )
        .unwrap();
        let us = solve_log_sparse(&urels, full_fb.len(), &n);
        if let Some(v) = us.x {
            assert_eq!(v % &n, kk, "the unfolded run recovers the same k");
        }
        assert!(plain_rels < urels.len(), "fewer relations than the unfolded system");

        // Reduced orbit base + large primes (the GTTD arm), residues through the lp columns.
        let reduced_len = (fb.len() * 2 / 3).max(c.genus() as usize + 2);
        let reduced_fb = {
            let mut places = fb.places.clone();
            places.truncate(reduced_len);
            let index = places.iter().enumerate().map(|(i, pl)| (pl.key.clone(), i)).collect();
            FactorBase { places, index, bound: fb.bound }
        };
        assert!(reduced_fb.len() < fb.len());
        let mut lp_ok = false;
        for coll_seed in 0..3u64 {
            let mut lp = LargePrimes::new(reduced_fb.len(), 2);
            let params = IcParams {
                branches: 24,
                max_trials: 800_000,
                fold_orbit: Some(of.clone()),
                seed: coll_seed ^ 0xb14,
                ..Default::default()
            };
            let mut crng = StdRng::seed_from_u64(coll_seed);
            let (rels, _s) = collect_relations_decomp(
                &c, &reduced_fb, &d1, &d2, &n, 6 * reduced_fb.len() + 64, &params, Some(&mut lp), &mut crng,
            )
            .unwrap();
            assert!(!rels.is_empty());
            let elem_of = |col: usize| -> Divisor {
                if col < reduced_fb.len() {
                    reduced_fb.places[col].elem.clone()
                } else {
                    // A large-prime column is a canonical representative: in the orbit base.
                    let key = &lp.keys[col - reduced_fb.len()];
                    fb.places[fb.index[key]].elem.clone()
                }
            };
            holds(&rels, &elem_of);
            if let Some(v) = solve_log_sparse(&rels, lp.columns(), &n).x {
                assert_eq!(c.scalar_mul(&v, &d1), d2);
                assert_eq!(v % &n, kk);
                lp_ok = true;
            }
        }
        assert!(lp_ok, "structured elimination recovered k through the orbit large-prime columns");
    }

    /// Folding the hyperelliptic involution (`log P̄ = −log P`): the folded base
    /// keeps one place per conjugate pair, every folded relation (plain and with
    /// large primes) holds in the group with the signs applied, and both solvers
    /// recover the planted log from the halved system.
    #[test]
    fn decomposition_fold_halves_the_columns_and_recovers_the_log() {
        use crate::highgenus::sparse::{solve_log_sparse, solve_log_wiedemann};
        let (c, full_fb, n, d1, d2, kk) = find_toy(31, 3, 987_654, 7);
        let f = c.field();
        let fb = fold_factor_base(f, full_fb.clone());
        let ramified = full_fb.places.iter().filter(|p| p.key.r.c.is_empty()).count();
        assert_eq!(fb.len(), (full_fb.len() - ramified) / 2 + ramified, "one column per pair");
        assert!(fb.len() < full_fb.len());
        // class(P) = sign · class(canonical(P)) for every place of the full base.
        for pl in &full_fb.places {
            let (ck, s) = canonical_place(f, &pl.key);
            let e = &fb.places[fb.index[&ck]].elem;
            let expect = if s < 0 { c.neg(e) } else { e.clone() };
            assert_eq!(pl.elem, expect, "conjugate place is the negative class");
        }
        let hold = |rels: &[Relation], elem_of: &dyn Fn(usize) -> Divisor| {
            for r in rels {
                let mut lhs = c.identity();
                for &(i, v) in &r.coeffs {
                    let term = c.scalar_mul(&BigUint::from(v.unsigned_abs()), &elem_of(i));
                    lhs = c.add(&lhs, &if v < 0 { c.neg(&term) } else { term });
                }
                let rhs = c.add(&c.scalar_mul(&r.alpha, &d1), &c.scalar_mul(&r.beta, &d2));
                assert_eq!(lhs, rhs, "folded relation does not hold: {:?}", r.coeffs);
            }
        };
        let (mut dense_ok, mut wied_ok, mut lp_ok) = (false, false, false);
        for coll_seed in 0..3u64 {
            // Plain arm: every degree-1 place (folded), Wiedemann and dense solve.
            let params = IcParams {
                branches: 24,
                max_trials: 400_000,
                fold_conjugate: true,
                seed: coll_seed ^ 0xf01d,
                ..Default::default()
            };
            let mut crng = StdRng::seed_from_u64(coll_seed);
            let target = 3 * fb.len() + 32;
            let (rels, stats) =
                collect_relations_decomp(&c, &fb, &d1, &d2, &n, target, &params, None, &mut crng)
                    .unwrap();
            assert!(!stats.exhausted, "collector exhausted its trial cap: {stats:?}");
            assert!(rels.len() >= target);
            assert!(rels.iter().all(|r| r.coeffs.len() <= 3), "weight stays <= g");
            hold(&rels, &|i| fb.places[i].elem.clone());
            let (compact, ncols) = compress_columns(&rels);
            if let Some(v) = solve_log_sparse(&compact, ncols, &n).x {
                assert_eq!(c.scalar_mul(&v, &d1), d2);
                assert_eq!(&(v % &n), &kk);
                dense_ok = true;
            }
            let w = solve_log_wiedemann(&compact, ncols, &n);
            if let Some(v) = w.x {
                assert_eq!(c.scalar_mul(&v, &d1), d2);
                assert_eq!(&(v % &n), &kk);
                wied_ok = true;
            }
            // Large-prime arm on a reduced folded base.
            let reduced_len = (fb.len() * 2 / 3).max(5);
            let mut places = fb.places.clone();
            places.truncate(reduced_len);
            let index = places.iter().enumerate().map(|(i, p)| (p.key.clone(), i)).collect();
            let rfb = FactorBase { places, index, bound: fb.bound };
            let mut lp = LargePrimes::new(rfb.len(), 2);
            let params = IcParams { max_trials: 800_000, ..params };
            let (rels, _) = collect_relations_decomp(
                &c, &rfb, &d1, &d2, &n, 6 * rfb.len() + 64, &params, Some(&mut lp), &mut crng,
            )
            .unwrap();
            let elem_of = |col: usize| -> Divisor {
                if col < rfb.len() {
                    rfb.places[col].elem.clone()
                } else {
                    fb.places[fb.index[&lp.keys[col - rfb.len()]]].elem.clone()
                }
            };
            hold(&rels, &elem_of);
            if let Some(v) = solve_log_sparse(&rels, lp.columns(), &n).x {
                assert_eq!(c.scalar_mul(&v, &d1), d2);
                assert_eq!(&(v % &n), &kk);
                lp_ok = true;
            }
        }
        assert!(dense_ok, "dense solve recovered k from the folded system");
        assert!(wied_ok, "Wiedemann recovered k from the folded system");
        assert!(lp_ok, "structured elimination recovered k through folded large primes");
    }

    /// Genus-2 toy as a second check of the decomposition collector + solvers.
    #[test]
    fn decomposition_genus_two_known_answer() {
        let (c, fb, n, d1, d2, kk) = find_toy(23, 2, 1_234_567, 11);
        assert_eq!(c.genus(), 2);
        check_decomposition_stage1(&c, &fb, &n, &d1, &d2, &kk);
    }

    #[test]
    fn lattice_index_survives_repeated_rows() {
        // Z^12 with the generators e_0..e_10 and 6·e_11, plus 45 copies of
        // e_0, e_1, e_2: the lattice has index 6, and almost every random
        // 12-subset of the 57 rows is singular.
        let mut rels = Vec::new();
        let mk = |i: usize, c: i64| Relation {
            coeffs: vec![(i, c)],
            alpha: BigUint::zero(),
            beta: BigUint::zero(),
        };
        for i in 0..11 {
            rels.push(mk(i, 1));
        }
        rels.push(mk(11, 6));
        for _ in 0..15 {
            for i in 0..3 {
                rels.push(mk(i, 1));
            }
        }
        let h = lattice_index(&rels, 12, 3, 5).unwrap();
        assert_eq!(h, BigUint::from(6u32));
        // Rank below the number of places is an error, not a huge number.
        let deficient: Vec<Relation> = rels
            .iter()
            .filter(|r| r.coeffs[0].0 != 5)
            .cloned()
            .collect();
        assert!(
            lattice_index(&deficient, 12, 3, 5).is_err() || {
                // place 5 occurs in no relation, so it is dropped and the rest has index 6
                lattice_index(&deficient, 12, 3, 5).unwrap() == BigUint::from(6u32)
            }
        );
    }
    #[test]
    fn order_relations_plus_a_few_dlp_rows_determine_the_log() {
        // Order-mode relations are DLP rows with alpha = beta = 0 and fix the
        // factor-base logarithms up to a scale; a handful of rows with
        // targets fixes the scale and the logarithm.
        let k = Fp::new(23).unwrap();
        let c = HyperellipticCurve::new(k, Poly::from_coeffs(vec![1, 1, 2, 3, 0, 1], &k)).unwrap();
        let mut rng = StdRng::seed_from_u64(21);
        let fb = build_factor_base(&c, 1, &mut rng).unwrap();
        let params = IcParams {
            seed: 5,
            ..Default::default()
        };
        let (order_rels, _) =
            collect_relations(&c, &fb, None, fb.len() + 40, &params, &mut rng).unwrap();
        let h = lattice_index(&order_rels, fb.len(), 3, 9).unwrap();
        let (n, cof) = largest_prime_factor(&h, 1_000_000).unwrap();
        let mut d1 = c.identity();
        while c.is_identity(&d1) {
            let i = (rng.next_u64() as usize) % fb.len();
            d1 = c.scalar_mul(&cof, &fb.places[i].elem);
        }
        let kk = BigUint::from(1234567u32) % &n;
        let d2 = c.scalar_mul(&kk, &d1);
        let (dlp_rels, _) =
            collect_relations(&c, &fb, Some((&d1, &d2, &n)), 10, &params, &mut rng).unwrap();
        let mut all = order_rels;
        all.extend(dlp_rels);
        let n64 = n.to_u64().unwrap();
        let (sol, _) = solve_log_mod_n(&all, fb.len(), n64);
        let x = BigUint::from(sol.expect("the system pins the logarithm"));
        assert_eq!(c.scalar_mul(&x, &d1), d2);
        assert_eq!(x, kk);
    }

    /// The fixed-base comb returns exactly `k·B` (canonical elements, so equal
    /// as values) for every window width and for edge and random scalars, in
    /// fewer group operations than double-and-add. `[pcc:unverified]`.
    #[test]
    fn fixed_base_comb_equals_scalar_mul_in_fewer_ops() {
        let (c, _fb, n, d1, _d2, _kk) = find_toy(31, 3, 987_654, 7);
        let mut rng = StdRng::seed_from_u64(0xc0b);
        for window in 1..=6usize {
            let comb = FixedBase::new(&c, &d1, n.bits(), window);
            let mut ks: Vec<BigUint> = vec![
                BigUint::zero(),
                BigUint::one(),
                BigUint::from(2u32),
                &n - 1u32,
                (&n - 1u32) / 2u32,
            ];
            for _ in 0..24 {
                ks.push(random_below(&mut rng, &n));
            }
            let (mut comb_ops, mut dbl_ops) = (0u64, 0u64);
            for k in &ks {
                let g0 = c.group_ops();
                let a = comb.mul(&c, k);
                comb_ops += c.group_ops() - g0;
                let g1 = c.group_ops();
                let b = c.scalar_mul(k, &d1);
                dbl_ops += c.group_ops() - g1;
                assert_eq!(a, b, "comb window {window} differs from scalar_mul for k = {k}");
            }
            assert!(comb_ops < dbl_ops, "window {window}: {comb_ops} ops against {dbl_ops}");
        }
        // The two-base start is the sum of two scalar multiplications.
        let (c, _fb, n, d1, d2, _kk) = find_toy(31, 3, 987_654, 7);
        let rc = RestartComb::new(&c, &d1, &d2, &n, 4).expect("window 4 builds the combs");
        assert!(RestartComb::new(&c, &d1, &d2, &n, 0).is_none());
        for _ in 0..16 {
            let (a, b) = (random_below(&mut rng, &n), random_below(&mut rng, &n));
            assert_eq!(
                rc.start(&c, &a, &b),
                c.add(&c.scalar_mul(&a, &d1), &c.scalar_mul(&b, &d2))
            );
        }
        assert_eq!(rc.start(&c, &BigUint::zero(), &BigUint::zero()), c.identity());
    }

    /// With the comb on, both walk collectors (`collect_relations_lp` in DLP
    /// mode and `collect_relations_decomp`) produce the very same relations,
    /// trial, smooth and walk counts as without it, from the same RNG stream,
    /// in fewer group operations in the walk. `[pcc:unverified]`.
    #[test]
    fn restart_comb_gives_identical_relations_in_fewer_group_ops() {
        let (c, fb, n, d1, d2, _kk) = find_toy(31, 3, 987_654, 7);
        let target = 2 * fb.len() + 16;
        for window in [0usize, 2, 4, 6] {
            let mut runs = Vec::new();
            for restart_comb in [0usize, window] {
                let params = IcParams {
                    branches: 24,
                    max_trials: 400_000,
                    restart_comb,
                    seed: 0x5eed,
                    ..Default::default()
                };
                let mut r1 = StdRng::seed_from_u64(11);
                let dec = collect_relations_decomp(
                    &c, &fb, &d1, &d2, &n, target, &params, None, &mut r1,
                )
                .unwrap();
                let mut r2 = StdRng::seed_from_u64(12);
                let lp = collect_relations_lp(
                    &c, &fb, Some((&d1, &d2, &n)), target, &params, None, &mut r2,
                )
                .unwrap();
                runs.push((dec, lp));
            }
            let same = |a: &[Relation], b: &[Relation]| {
                a.len() == b.len()
                    && a.iter().zip(b).all(|(x, y)| {
                        x.coeffs == y.coeffs && x.alpha == y.alpha && x.beta == y.beta
                    })
            };
            let ((d_off, ds_off), (l_off, ls_off)) = (&runs[0].0, &runs[0].1);
            let ((d_on, ds_on), (l_on, ls_on)) = (&runs[1].0, &runs[1].1);
            assert!(same(d_off, d_on), "decomposition relations differ at window {window}");
            assert!(same(l_off, l_on), "walk relations differ at window {window}");
            for (a, b) in [(ds_off, ds_on), (ls_off, ls_on)] {
                assert_eq!(
                    (a.trials, a.smooth, a.duplicates, a.walks, a.exhausted),
                    (b.trials, b.smooth, b.duplicates, b.walks, b.exhausted),
                    "search statistics differ at window {window}"
                );
            }
            assert!(ds_off.walks > 8 && ls_off.walks > 8, "the test needs restarts to mean anything");
            if window > 0 {
                assert!(
                    ds_on.walk_ops < ds_off.walk_ops && ls_on.walk_ops < ls_off.walk_ops,
                    "window {window}: walk ops {} / {} against {} / {}",
                    ds_on.walk_ops, ls_on.walk_ops, ds_off.walk_ops, ls_off.walk_ops
                );
            } else {
                assert_eq!(ds_off.walk_ops, ds_on.walk_ops);
            }
        }
    }

    #[test]
    fn kummer_filter_has_zero_false_negatives_and_positives() {
        let mut rng = StdRng::seed_from_u64(2026);
        for (p, g) in [(19u64, 2u32), (17, 3)] {
            let field = Fp::new(p).unwrap();
            let curve = HyperellipticCurve::random(field, g, &mut rng).unwrap();
            let fb = build_factor_base(&curve, 1, &mut rng).unwrap();
            let mut cur = fb.places[0].elem.clone();
            for bound in [1usize, 2] {
                for step in 0..250 {
                    let pick = &fb.places[(step * 7 + 3) % fb.len()].elem;
                    cur = curve.add(&cur, pick);
                    let kf = curve.kummer_filter_smooth(&cur, bound);
                    let dec = curve.decompose(&cur, bound, &mut rng).is_some();
                    assert_eq!(
                        kf,
                        Some(dec),
                        "p={p} g={g} bound={bound} step={step} u={:?}",
                        cur.u
                    );
                }
            }
        }
    }

    #[test]
    fn large_primes_cap_and_graph_diagnostics() {
        let f = Fp::new(101).unwrap();
        let pk = |a: u64| PlaceKey {
            pi: Poly::from_coeffs(vec![a, 1], &f),
            r: Poly::from_coeffs(vec![1], &f),
        };
        let fb: FactorBase<Divisor> = FactorBase {
            places: Vec::new(),
            index: HashMap::new(),
            bound: 1,
        };
        let mut lp = LargePrimes::with_limits(0, 2, 2, 3);
        assert_eq!(lp.decomp_bound(1), 2);
        // Admit 3 vertices: 0, 1, 2 forming a triangle (3 edges, 3 vertices => cycle_rank = 1).
        let e01 = resolve_places(&fb, Some(&mut lp), vec![(pk(1), 1), (pk(2), 1)]).unwrap();
        let e12 = resolve_places(&fb, Some(&mut lp), vec![(pk(2), 1), (pk(3), 1)]).unwrap();
        let e20 = resolve_places(&fb, Some(&mut lp), vec![(pk(3), 1), (pk(1), 1)]).unwrap();
        // Attempting to admit a 4th unseen vertex must be rejected by pool_cap = 3.
        assert!(resolve_places(&fb, Some(&mut lp), vec![(pk(4), 1)]).is_none());
        assert_eq!(lp.rejected_by_cap, 1);
        assert_eq!(lp.keys.len(), 3);
        // Exceeding max_per_relation = 2 must be rejected by count.
        assert!(
            resolve_places(&fb, Some(&mut lp), vec![(pk(1), 1), (pk(2), 1), (pk(3), 1)]).is_none()
        );
        assert_eq!(lp.rejected_by_count, 1);

        let mk_rel = |coeffs: Vec<(usize, i64)>| Relation {
            coeffs,
            alpha: BigUint::zero(),
            beta: BigUint::zero(),
        };
        let rels = vec![mk_rel(e01), mk_rel(e12), mk_rel(e20)];
        let diag = lp.graph_diagnostics(&rels);
        assert_eq!(diag.total_lp_vertices, 3);
        assert_eq!(diag.relations_with_lp, 3);
        assert_eq!(diag.pruned_vertices, 3);
        assert_eq!(diag.pruned_edges, 3);
        assert_eq!(diag.connected_components, 1);
        assert_eq!(diag.cycle_rank, 1);

        // Two 1-LP relations on a single LP vertex must yield cycle_rank == 1
        // (edges {v, R} and {v, R} to the shared factor-base root R).
        let mut lp1 = LargePrimes::with_limits(0, 1, 2, 0);
        let r1 = resolve_places(&fb, Some(&mut lp1), vec![(pk(7), 1)]).unwrap();
        let r2 = resolve_places(&fb, Some(&mut lp1), vec![(pk(7), 1)]).unwrap();
        let diag1 = lp1.graph_diagnostics(&[mk_rel(r1), mk_rel(r2)]);
        assert_eq!(diag1.pruned_vertices, 1);
        assert_eq!(diag1.pruned_edges, 2);
        assert_eq!(diag1.connected_components, 1);
        assert_eq!(diag1.cycle_rank, 1);
    }
}
