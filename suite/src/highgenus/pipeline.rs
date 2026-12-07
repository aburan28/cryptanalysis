//! End-to-end index calculus on higher-genus Jacobians, for the `ic hec`
//! command line: hyperelliptic curves of every genus (2–32 is the supported
//! CLI range), plane quartics (Picard `y³ = F₄`, `y⁴ = F₃`, genus 3) and the
//! other one-point superelliptic models of the [`super::kummer`] engine.
//!
//! One run is: a curve and a planted instance `D₂ = k·D₁` in a subgroup of
//! prime order `N < 2^256` → a factor base of places of degree `≤ B`
//! (chosen from exact smooth-polynomial counts unless given) → relations
//! (free vertical relations, then line relations [`super::lines`] with a few
//! walk relations to tie in `D₁, D₂`, or the Enge–Gaudry walk alone) →
//! the sparse solve [`super::sparse`] → `x` checked by `x·D₁ = D₂`.
//! Optionally Pollard rho runs on the same instance.
//!
//! Instance sources:
//!
//! - `jacobi`: the Jacobi-sum families of [`super::instances`], exact
//!   `#Jac` (needs `p ≡ 1 mod 2(2g+1)` for hyperelliptic curves, so `p`
//!   grows with the genus);
//! - `random`: a random curve over a chosen small `p`; `#Jac` exact from
//!   the L-polynomial ([`super::zeta`]) when counting is cheap, otherwise
//!   a multiple of `#⟨FB⟩` from the relation lattice (the index of sampled
//!   maximal minors, as in [`super::ic::lattice_index`]), and `D₁` is then
//!   drawn inside `⟨FB⟩`;
//! - `custom`: `y^m = F(x)` with the coefficients given, the order given or
//!   computed as for `random`;
//! - `supersingular`: closed-form orders over any `p < 2^256`
//!   ([`super::supersingular`]), `N` built first when it is well below `p`.
//!
//! Index calculus and rho refuse up front when their predicted cost is out
//! of reach (factor-base cap, enumeration cap, `max_seconds`).
//!
//! The planted `k` is never used by the solver; the reported logarithm is
//! verified by a scalar multiplication. Costs are group operations from the
//! engines' counters, trials, and wall times. No speed claim:
//! `[pcc:unverified]`.

use std::collections::{HashMap, HashSet};
use std::time::Instant;

use num_bigint::BigUint;
use num_traits::{One, ToPrimitive, Zero};
use rand::rngs::StdRng;
use rand::{RngCore, SeedableRng};
use serde_json::{json, Value};

use super::c34::C34Curve;
use super::cantor::{Divisor, HyperellipticCurve};
use super::fastwalk::{checkpoint_header, load_checkpoint, read_checkpoint_header, FastWalkParams};
use super::fp::{field_ops, is_prime_u64, is_probable_prime, Fe, Fp};
use super::ic::{
    build_factor_base, collect_relations, collect_relations_decomp, collect_relations_lp,
    largest_prime_factor, FactorBase, IcParams, IndexCalculusCurve, LargePrimes, PlaceKey, Relation,
    SearchStats,
};
use super::instances::{
    hyperelliptic_instance, superelliptic_power_instance, three_point_instance,
};
use super::kummer::{Ideal, SuperellipticCurve};
use super::lines::{
    best_line_degree, collect_line_relations, relation_holds_with, residual_degree,
    vertical_relations, LineModel, LineParams, LineStats,
};
use super::poly::Poly;
use super::rho::{pollard_rho_classes, random_below, Automorphism, RhoParams};
use super::fold;
use super::sparse::{solve_log_sparse, solve_log_sparse_weighted, solve_log_wiedemann, SparseStats};
use super::supersingular;
use super::zeta::{counting_work, l_polynomial_h};
use super::{HgError, JacobianGroup};

/// The curve models the CLI runs.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Model {
    Hyperelliptic,
    Picard,
    QuarticY4,
    Superelliptic,
    Trigonal,
    ThreePoint,
    /// `y³ + a₁(x)y² + a₂(x)y + a₃(x) = 0`: a smooth plane quartic with a
    /// rational hyperflex ([`super::c34`]).
    C34,
}

impl Model {
    pub const ALL: [Model; 7] = [
        Model::Hyperelliptic,
        Model::Picard,
        Model::QuarticY4,
        Model::C34,
        Model::Superelliptic,
        Model::Trigonal,
        Model::ThreePoint,
    ];

    pub fn name(self) -> &'static str {
        match self {
            Model::Hyperelliptic => "hyperelliptic",
            Model::Picard => "picard",
            Model::QuarticY4 => "quartic-y4",
            Model::Superelliptic => "superelliptic",
            Model::Trigonal => "trigonal",
            Model::ThreePoint => "three-point",
            Model::C34 => "c34",
        }
    }

    pub fn parse(s: &str) -> Result<Self, String> {
        match s.to_ascii_lowercase().as_str() {
            "hyperelliptic" | "hec" | "hyper" => Ok(Model::Hyperelliptic),
            "picard" => Ok(Model::Picard),
            "quartic-y4" | "y4" => Ok(Model::QuarticY4),
            "superelliptic" | "super" => Ok(Model::Superelliptic),
            "trigonal" => Ok(Model::Trigonal),
            "three-point" | "threepoint" => Ok(Model::ThreePoint),
            "c34" | "hyperflex" | "general-quartic" | "quartic" => Ok(Model::C34),
            other => Err(format!(
                "usage: unknown model {other:?}; one of {}",
                Model::ALL.map(Model::name).join(", ")
            )),
        }
    }

    pub fn equation(self) -> &'static str {
        match self {
            Model::Hyperelliptic => "y^2 = f(x), deg f = 2g+1 (imaginary model)",
            Model::Picard => "y^3 = f(x), deg f = 4: smooth plane quartic, genus 3",
            Model::QuarticY4 => "y^4 = f(x), deg f = 3: smooth plane quartic, genus 3",
            Model::Superelliptic => "y^m = f(x), deg f = n, gcd(m, n) = 1, g = (m-1)(n-1)/2",
            Model::Trigonal => "y^3 = f1(x) f2(x)^2, any genus (non-hyperelliptic for g >= 5)",
            Model::ThreePoint => "y^(2g+1) = x (1-x)^b (Jacobi-sum family)",
            Model::C34 => {
                "y^3 + a1(x) y^2 + a2(x) y + a3(x) = 0, deg a1 <= 1, deg a2 <= 2, deg a3 = 4: \
                 smooth plane quartic with a rational hyperflex, genus 3"
            }
        }
    }

    /// Whether the model is a smooth plane quartic.
    pub fn plane_quartic(self) -> bool {
        matches!(self, Model::Picard | Model::QuarticY4 | Model::C34)
    }

    pub fn sources(self) -> &'static [Source] {
        match self {
            Model::Trigonal => &[Source::Random],
            Model::ThreePoint => &[Source::Jacobi],
            Model::C34 => &[Source::Random, Source::Custom, Source::Subfield],
            Model::Superelliptic => &[Source::Jacobi, Source::Random, Source::Custom],
            _ => &[
                Source::Jacobi,
                Source::Random,
                Source::Custom,
                Source::Supersingular,
                Source::Subfield,
            ],
        }
    }
}

/// Where the curve and its group order come from.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Source {
    Jacobi,
    Random,
    Custom,
    /// Supersingular closed-form orders over any `p < 2^256`
    /// ([`super::supersingular`]).
    Supersingular,
    /// A curve defined over a small prime field `F_p`, taken over
    /// `F_{p^n}`: the exact order lifted from the L-polynomial over `F_p`.
    Subfield,
}

impl Source {
    pub fn name(self) -> &'static str {
        match self {
            Source::Jacobi => "jacobi",
            Source::Random => "random",
            Source::Custom => "custom",
            Source::Supersingular => "supersingular",
            Source::Subfield => "subfield",
        }
    }

    pub fn parse(s: &str) -> Result<Self, String> {
        match s.to_ascii_lowercase().as_str() {
            "jacobi" => Ok(Source::Jacobi),
            "random" => Ok(Source::Random),
            "custom" => Ok(Source::Custom),
            "supersingular" => Ok(Source::Supersingular),
            "subfield" => Ok(Source::Subfield),
            other => Err(format!(
                "usage: unknown source {other:?}; one of jacobi, random, custom, supersingular, \
                 subfield"
            )),
        }
    }
}

/// Which relations feed the linear algebra.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RelationSource {
    /// Lines when they beat the walk's smoothness degree, else the walk.
    Auto,
    Walk,
    Lines,
    /// True point decomposition: each relation is one reduced class
    /// `R = a·D₁ + b·D₂` that splits over the degree-1 factor base
    /// (`Σ Pᵢ = a·D₁ + b·D₂`); no walk accumulation, sparse rows solved
    /// iteratively.
    Decomposition,
}

impl RelationSource {
    pub fn name(self) -> &'static str {
        match self {
            RelationSource::Auto => "auto",
            RelationSource::Walk => "walk",
            RelationSource::Lines => "lines",
            RelationSource::Decomposition => "decomposition",
        }
    }

    pub fn parse(s: &str) -> Result<Self, String> {
        match s.to_ascii_lowercase().as_str() {
            "auto" => Ok(RelationSource::Auto),
            "walk" => Ok(RelationSource::Walk),
            "lines" | "line" => Ok(RelationSource::Lines),
            "decomposition" | "decomp" => Ok(RelationSource::Decomposition),
            other => Err(format!(
                "usage: unknown relation source {other:?}; one of auto, walk, lines, decomposition"
            )),
        }
    }
}

/// What curve to build.
#[derive(Clone, Debug)]
pub struct CurveSpec {
    pub model: Model,
    pub genus: Option<u32>,
    /// Superelliptic exponents (`y^m = f`, `deg f = n`).
    pub m: Option<u32>,
    pub n: Option<u32>,
    pub source: Option<Source>,
    /// Field for `random` / `custom` (an odd prime below `2^256`).
    pub p: Option<BigUint>,
    /// Lower bound on `p` for `jacobi`.
    pub min_p: Option<u64>,
    /// Ascending coefficients of `f` (`custom`).
    pub f: Option<Vec<Fe>>,
    /// A multiple of the group order (`custom` / `random`).
    pub order: Option<BigUint>,
    /// A caller-supplied target `D₂ = k·D₁` (hyperelliptic, Mumford `(u, v)`
    /// as ascending coefficients); the logarithm is unknown to the run.
    pub d1: Option<(Vec<Fe>, Vec<Fe>)>,
    pub d2: Option<(Vec<Fe>, Vec<Fe>)>,
    /// Bit range of the prime subgroup order `N`.
    pub n_bits: (u32, u32),
    /// Bits of `p` for the `supersingular` source (default: `N`'s top
    /// bits plus 16, at most 256).
    pub p_bits: Option<u32>,
    /// Extension degree `k` of the field `F_{p^k}` (1: the prime field).
    pub ext_degree: u32,
    /// Ascending coefficients of `h` in `y² + h(x) y = f(x)`
    /// (hyperelliptic; needed in characteristic 2).
    pub h: Option<Vec<Fe>>,
    /// Plant `D₁` of its full order (composite in general, solved by
    /// Pohlig–Hellman) instead of a prime subgroup.
    pub full_subgroup: bool,
    /// `--challenge LABEL`: `D₂` drawn from a generator seeded with
    /// SHA-256 of the label, so its logarithm is unknown to everyone.
    pub challenge: Option<String>,
    /// `a₁, a₂, a₃` of a `c34` quartic (custom source).
    pub c34: Option<[Vec<Fe>; 3]>,
    pub seed: u64,
}

impl CurveSpec {
    pub fn new(model: Model) -> Self {
        Self {
            model,
            genus: None,
            m: None,
            n: None,
            source: None,
            p: None,
            min_p: None,
            f: None,
            order: None,
            d1: None,
            d2: None,
            n_bits: (16, 40),
            p_bits: None,
            ext_degree: 1,
            h: None,
            full_subgroup: false,
            challenge: None,
            c34: None,
            seed: 1,
        }
    }
}

/// A planted instance `D₂ = k·D₁`, `D₁` of prime order `n`.
#[derive(Clone, Debug)]
pub struct Planted<E> {
    pub d1: E,
    pub d2: E,
    pub n: BigUint,
    /// The planted logarithm (`None` for a target supplied by the caller).
    pub k: Option<BigUint>,
}

/// A curve ready for a run.
#[derive(Clone, Debug)]
pub struct Prepared<C: JacobianGroup> {
    pub curve: C,
    pub model: Model,
    pub source: Source,
    pub genus: u32,
    /// The characteristic.
    pub p: Fe,
    pub m: u32,
    pub description: String,
    /// `#Jac(F_p)` or a multiple of a subgroup order, with how it was found.
    pub order: Option<BigUint>,
    pub order_source: Option<&'static str>,
    pub planted: Option<Planted<C::Elem>>,
    pub seed: u64,
    pub n_bits: (u32, u32),
    /// The `p`-power Frobenius of a curve defined over `F_p`, when known:
    /// its order `m` on `Jac(F_{p^m})` and its eigenvalue `λ` on the
    /// planted subgroup (rho then walks on Frobenius classes).
    pub frobenius: Option<FrobeniusInfo>,
}

/// The Frobenius of a subfield curve on the planted subgroup.
#[derive(Clone, Debug)]
pub struct FrobeniusInfo {
    pub lambda: BigUint,
    pub order: u32,
}

/// Either engine.
pub enum AnyPrepared {
    Hec(Prepared<HyperellipticCurve>),
    Super(Prepared<SuperellipticCurve>),
    Quartic(Prepared<C34Curve>),
}

/// JSON for group elements.
pub trait ElemJson: JacobianGroup {
    fn elem_json(&self, e: &Self::Elem) -> Value;
}

impl ElemJson for HyperellipticCurve {
    fn elem_json(&self, e: &Divisor) -> Value {
        json!({"mumford": {"u": e.u.c, "v": e.v.c}})
    }
}

impl ElemJson for SuperellipticCurve {
    fn elem_json(&self, e: &Ideal) -> Value {
        let rows: Vec<Vec<Vec<Fe>>> = e
            .rows
            .iter()
            .map(|r| r.iter().map(|p| p.c.clone()).collect())
            .collect();
        json!({"ideal_hnf": rows})
    }
}

/// Smallest `m ≥ 3` and `n` with `(m−1)(n−1) = 2g`, `gcd(m, n) = 1`.
pub fn superelliptic_shape_for_genus(g: u32) -> Option<(u32, u32)> {
    (3..=(2 * g + 1)).find_map(|m| {
        if !(2 * g).is_multiple_of(m - 1) {
            return None;
        }
        let n = 2 * g / (m - 1) + 1;
        (n >= 2 && gcd(m as u64, n as u64) == 1).then_some((m, n))
    })
}

fn gcd(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

/// Supported genera of the command line.
pub const GENUS_RANGE: (u32, u32) = (1, 64);

/// `(m, n, g)` of the model; `n` is `0` when it is only known after the
/// curve is drawn (trigonal).
fn resolve_shape(spec: &CurveSpec) -> Result<(u32, u32, u32), String> {
    let check = |g: u32| -> Result<u32, String> {
        if !(GENUS_RANGE.0..=GENUS_RANGE.1).contains(&g) {
            return Err(format!(
                "usage: genus {g} is outside {}..={}",
                GENUS_RANGE.0, GENUS_RANGE.1
            ));
        }
        Ok(g)
    };
    let fdeg = spec.f.as_ref().map(|c| c.len().saturating_sub(1) as u32);
    match spec.model {
        Model::Hyperelliptic => {
            let g = match (spec.genus, fdeg) {
                (_, Some(d)) => {
                    if d < 3 || d.is_multiple_of(2) {
                        return Err("usage: a hyperelliptic f needs odd degree 2g+1 >= 3".into());
                    }
                    let g = (d - 1) / 2;
                    if spec.genus.is_some_and(|x| x != g) {
                        return Err(format!("usage: deg f = {d} gives genus {g}"));
                    }
                    g
                }
                (Some(g), None) => g,
                (None, None) => return Err("usage: hyperelliptic needs --genus".into()),
            };
            Ok((2, 2 * check(g)? + 1, g))
        }
        Model::C34 => {
            if spec.genus.is_some_and(|g| g != 3) {
                return Err("usage: c34 curves are plane quartics of genus 3".into());
            }
            if spec.f.is_some() {
                return Err("usage: c34 curves take --c34 a1:a2:a3, not --f".into());
            }
            Ok((3, 4, 3))
        }
        Model::Picard | Model::QuarticY4 => {
            let (m, n) = if spec.model == Model::Picard {
                (3, 4)
            } else {
                (4, 3)
            };
            if spec.genus.is_some_and(|g| g != 3) {
                return Err(format!(
                    "usage: {} curves are plane quartics of genus 3",
                    spec.model.name()
                ));
            }
            if fdeg.is_some_and(|d| d != n) {
                return Err(format!("usage: {} needs deg f = {n}", spec.model.name()));
            }
            Ok((m, n, 3))
        }
        Model::Superelliptic => {
            let (m, n) =
                match (spec.m, spec.n.or(fdeg), spec.genus) {
                    (Some(m), Some(n), _) => (m, n),
                    (None, None, Some(g)) => superelliptic_shape_for_genus(g).ok_or(format!(
                        "usage: no superelliptic y^m = x^n shape with m >= 3 has genus {g} \
                     (genus 2 curves are all hyperelliptic)"
                    ))?,
                    (Some(m), None, Some(g)) => {
                        if m < 2 || !(2 * g).is_multiple_of(m - 1) {
                            return Err(format!("usage: no n gives genus {g} with m = {m}"));
                        }
                        (m, 2 * g / (m - 1) + 1)
                    }
                    _ => return Err(
                        "usage: superelliptic needs --m and --n, or --genus (and optionally --m)"
                            .into(),
                    ),
                };
            if m < 2 || n < 2 || gcd(m as u64, n as u64) != 1 {
                return Err(format!(
                    "usage: need m, n >= 2 with gcd(m, n) = 1 (m={m}, n={n})"
                ));
            }
            let g = (m - 1) * (n - 1) / 2;
            if spec.genus.is_some_and(|x| x != g) {
                return Err(format!("usage: y^{m} = f, deg f = {n} has genus {g}"));
            }
            Ok((m, n, check(g)?))
        }
        Model::Trigonal => {
            let g = spec.genus.ok_or("usage: trigonal needs --genus")?;
            Ok((3, 0, check(g)?))
        }
        Model::ThreePoint => {
            let g = spec.genus.ok_or("usage: three-point needs --genus")?;
            if g < 2 {
                return Err("usage: the three-point family needs genus >= 2".into());
            }
            Ok((2 * g + 1, 0, check(g)?))
        }
    }
}

/// The default source: the exact Jacobi-sum family while its forced
/// characteristic keeps the factor base small, a random curve over a small
/// field beyond that (the Enge–Gaudry regime).
pub fn default_source(model: Model, genus: u32, has_f: bool) -> Source {
    if has_f {
        return Source::Custom;
    }
    match model {
        Model::Trigonal | Model::C34 => Source::Random,
        Model::ThreePoint => Source::Jacobi,
        _ if genus <= 8 => Source::Jacobi,
        _ => Source::Random,
    }
}

/// Smallest prime `p ≥ start` with `p ∤ m` and `p` odd.
fn next_usable_prime(start: u64, m: u32, avoid_three: bool) -> Option<u64> {
    let mut p = start.max(3);
    while p < (1u64 << 32) {
        if is_prime_u64(p) && !(m as u64).is_multiple_of(p) && !(avoid_three && p == 3) {
            return Some(p);
        }
        p += 1;
    }
    None
}

/// The default field of a random curve: the smallest usable odd prime with
/// `p^g ≥ 2^(lo + 4)`, so that `#Jac` has room for a prime subgroup of at
/// least `lo` bits (curves are redrawn until one has it).
pub fn default_random_p(m: u32, genus: u32, lo_bits: u32, avoid_three: bool) -> u64 {
    let target = (lo_bits as f64 + 4.0) / genus.max(1) as f64;
    let start = 2f64.powf(target).ceil().max(3.0) as u64;
    next_usable_prime(start, m, avoid_three).unwrap_or(3)
}

/// Build the curve (and, when the source fixes it, the planted instance);
/// with `full_subgroup`, plant `D₁` of its full order instead.
pub fn prepare(spec: &CurveSpec) -> Result<AnyPrepared, String> {
    let prep = prepare_inner(spec)?;
    if let Some(label) = &spec.challenge {
        if spec.full_subgroup || spec.d2.is_some() {
            return Err("usage: --challenge draws its own D2 (no --d2 or --subgroup full)".into());
        }
        return Ok(match prep {
            AnyPrepared::Hec(mut p) => {
                challenge_target(&mut p, label)?;
                AnyPrepared::Hec(p)
            }
            AnyPrepared::Super(mut p) => {
                challenge_target(&mut p, label)?;
                AnyPrepared::Super(p)
            }
            AnyPrepared::Quartic(mut p) => {
                challenge_target(&mut p, label)?;
                AnyPrepared::Quartic(p)
            }
        });
    }
    if !spec.full_subgroup {
        return Ok(prep);
    }
    if spec.d1.is_some() {
        return Err("usage: --subgroup full plants its own target (no --d1/--d2)".into());
    }
    let mut rng = StdRng::seed_from_u64(spec.seed ^ 0xf011_5eed);
    Ok(match prep {
        AnyPrepared::Hec(mut p) => {
            replant_full(&mut p, &mut rng)?;
            AnyPrepared::Hec(p)
        }
        AnyPrepared::Super(mut p) => {
            replant_full(&mut p, &mut rng)?;
            AnyPrepared::Super(p)
        }
        AnyPrepared::Quartic(mut p) => {
            replant_full(&mut p, &mut rng)?;
            AnyPrepared::Quartic(p)
        }
    })
}

/// Seed of the fast walk's worker streams in a solve round. Round 1 of a run
/// that starts without relations on file keeps the run seed itself (so
/// earlier reports replay unchanged); a later round or a resumed run mixes
/// in the round and the number of relations it resumed, so it does not
/// regenerate walks whose relations it already holds.
pub fn walk_stream_seed(run_seed: u64, round: usize, resumed: usize) -> u64 {
    if round <= 1 && resumed == 0 {
        return run_seed;
    }
    // SplitMix64 finalizer of (round, resumed).
    let mut z = ((round as u64) << 40 ^ resumed as u64).wrapping_add(0x9e37_79b9_7f4a_7c15);
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    run_seed ^ z ^ (z >> 31)
}

/// The seed of a challenge target: SHA-256 of `ic.hec.challenge/v1`, a
/// newline and the label.
pub fn challenge_seed(label: &str) -> [u8; 32] {
    use sha2::{Digest, Sha256};
    Sha256::digest(format!("ic.hec.challenge/v1\n{label}").as_bytes()).into()
}

/// Replace the planted `D₂` by `h/N · R`, `R` the first non-trivial random
/// class drawn from a generator seeded with [`challenge_seed`]; nobody knows
/// `log_{D₁} D₂`. `N` must divide the order exactly once, so the `N`-part is
/// cyclic and `D₂ ∈ ⟨D₁⟩`.
fn challenge_target<C: IndexCalculusCurveExt>(
    prep: &mut Prepared<C>,
    label: &str,
) -> Result<(), String> {
    let h = prep
        .order
        .clone()
        .ok_or("usage: --challenge needs a known group order")?;
    let planted = prep
        .planted
        .as_mut()
        .ok_or("usage: --challenge needs a planted base D1")?;
    let n = planted.n.clone();
    let mut cof = h.clone();
    let mut v = 0u32;
    while !cof.is_zero() && (&cof % &n).is_zero() {
        cof /= &n;
        v += 1;
    }
    if v != 1 {
        return Err(format!(
            "usage: --challenge needs N to divide the order exactly once (N^{v} divides {h})"
        ));
    }
    let mut rng = StdRng::from_seed(challenge_seed(label));
    for _ in 0..32 {
        let r = random_class(&prep.curve, prep.genus, &mut rng);
        let d2 = prep.curve.scalar_mul(&cof, &r);
        if prep.curve.is_identity(&d2) {
            continue;
        }
        if !prep.curve.is_identity(&prep.curve.scalar_mul(&n, &d2)) {
            return Err("the challenge target is not killed by N".into());
        }
        planted.d2 = d2;
        planted.k = None;
        return Ok(());
    }
    Err("every challenge draw was the identity".into())
}

/// `D₁` a random class, `N` its exact order (from a factorable multiple
/// `h` of the group order), `D₂ = k·D₁`.
fn replant_full<C: IndexCalculusCurveExt>(
    prep: &mut Prepared<C>,
    rng: &mut StdRng,
) -> Result<(), String> {
    let h = prep
        .order
        .clone()
        .ok_or("usage: --subgroup full needs a known group order")?;
    if factor_order(&h).is_none() {
        return Err(format!(
            "usage: --subgroup full needs a factorable group order; {h} was not factored"
        ));
    }
    for _ in 0..16 {
        let d1 = random_class(&prep.curve, prep.genus, rng);
        let n = element_order(&prep.curve, &d1, &h);
        if n < BigUint::from(2u32) {
            continue;
        }
        let k = loop {
            let k = random_below(rng, &n);
            if !k.is_zero() {
                break k;
            }
        };
        let d2 = prep.curve.scalar_mul(&k, &d1);
        prep.planted = Some(Planted {
            d1,
            d2,
            n,
            k: Some(k),
        });
        return Ok(());
    }
    Err("every random class was the identity".into())
}

fn prepare_inner(spec: &CurveSpec) -> Result<AnyPrepared, String> {
    let (m, n, genus) = resolve_shape(spec)?;
    let source = spec.source.unwrap_or_else(|| {
        default_source(spec.model, genus, spec.f.is_some() || spec.c34.is_some())
    });
    if !spec.model.sources().contains(&source) {
        return Err(format!(
            "usage: model {} supports source(s) {}",
            spec.model.name(),
            spec.model
                .sources()
                .iter()
                .map(|s| s.name())
                .collect::<Vec<_>>()
                .join(", ")
        ));
    }
    if spec.model == Model::C34 {
        if source == Source::Custom && spec.c34.is_none() {
            return Err("usage: --source custom for c34 needs --c34 a1:a2:a3".into());
        }
        if source != Source::Custom && spec.c34.is_some() {
            return Err("usage: --c34 implies --source custom".into());
        }
    } else {
        if spec.c34.is_some() {
            return Err("usage: --c34 is for --model c34".into());
        }
        if source == Source::Custom && spec.f.is_none() {
            return Err("usage: --source custom needs --f".into());
        }
        if source != Source::Custom && spec.f.is_some() {
            return Err("usage: --f implies --source custom".into());
        }
    }
    let err = |e: HgError| e.to_string();
    let seed = spec.seed;
    let mut rng = StdRng::seed_from_u64(seed ^ 0xc0ffee);
    match source {
        Source::Jacobi if spec.p_bits.is_some() => {
            prepare_jacobi_large(spec, genus, m, n, &mut rng)
        }
        Source::Jacobi => {
            let lo = spec.n_bits.0;
            let min_p = spec.min_p.unwrap_or_else(|| {
                2f64.powf((lo as f64 + 2.0) / genus as f64).ceil().max(3.0) as u64
            });
            let wrap_super = |inst: super::instances::Instance<SuperellipticCurve>| {
                AnyPrepared::Super(Prepared {
                    p: Fe::from_u64(inst.p),
                    genus: inst.genus,
                    m: inst.group.m,
                    description: inst.description.clone(),
                    order: Some(inst.jacobian_order.clone()),
                    order_source: Some("jacobi-sum (exact #Jac)"),
                    planted: Some(Planted {
                        d1: inst.d1,
                        d2: inst.d2,
                        n: inst.n,
                        k: Some(inst.k),
                    }),
                    curve: inst.group,
                    model: spec.model,
                    source,
                    seed,
                    n_bits: spec.n_bits,
                    frobenius: None,
                })
            };
            match spec.model {
                Model::Hyperelliptic => {
                    let inst =
                        hyperelliptic_instance(genus, min_p, spec.n_bits, seed).map_err(err)?;
                    Ok(AnyPrepared::Hec(Prepared {
                        p: Fe::from_u64(inst.p),
                        genus: inst.genus,
                        m: 2,
                        description: inst.description.clone(),
                        order: Some(inst.jacobian_order.clone()),
                        order_source: Some("jacobi-sum (exact #Jac)"),
                        planted: Some(Planted {
                            d1: inst.d1,
                            d2: inst.d2,
                            n: inst.n,
                            k: Some(inst.k),
                        }),
                        curve: inst.group,
                        model: spec.model,
                        source,
                        seed,
                        n_bits: spec.n_bits,
                        frobenius: None,
                    }))
                }
                Model::ThreePoint => Ok(wrap_super(
                    three_point_instance(genus, min_p, spec.n_bits, seed).map_err(err)?,
                )),
                _ => Ok(wrap_super(
                    superelliptic_power_instance(m, n, min_p, spec.n_bits, seed).map_err(err)?,
                )),
            }
        }
        Source::Supersingular => prepare_supersingular(spec, genus, &mut rng),
        Source::Subfield => prepare_subfield(spec, genus, m, &mut rng),
        Source::Random | Source::Custom => {
            let avoid_three = spec.model == Model::Trigonal;
            let p: BigUint = match (source, &spec.p) {
                (_, Some(p)) => p.clone(),
                (Source::Random, None) => {
                    BigUint::from(default_random_p(m, genus, spec.n_bits.0, avoid_three))
                }
                (_, None) => return Err("usage: --source custom needs --p".into()),
            };
            let field = Fp::new_ext(&p, spec.ext_degree).map_err(|e| format!("usage: {e}"))?;
            // Characteristic 2 is allowed for y² + h y = f; the Kummer models
            // need p ∤ m.
            let hyp2 = (spec.model == Model::Hyperelliptic && field.char_two())
                || spec.model == Model::C34;
            if !hyp2 && field.reduce_u64(m as u64).is_zero() {
                return Err(format!(
                    "usage: the characteristic {p} must not divide m = {m}"
                ));
            }
            if spec.h.is_some() && spec.model != Model::Hyperelliptic {
                return Err("usage: --h is for hyperelliptic curves".into());
            }
            if avoid_three && field.p() == 3 {
                return Err("usage: the trigonal model needs p != 3".into());
            }
            // A hyperelliptic f that is not monic is moved to the isomorphic
            // monic model (x = X/c, y = Y/c^g, c = lead f); supplied
            // targets move with it.
            let normalized_spec;
            let mut model_note = String::new();
            let spec: &CurveSpec = match (spec.model, &spec.f) {
                (Model::Hyperelliptic, Some(fc))
                    if !Poly::from_fe(fc.clone(), &field).is_monic() =>
                {
                    let (ns, note) = monic_hyperelliptic_spec(spec, &field)?;
                    normalized_spec = ns;
                    model_note = note;
                    &normalized_spec
                }
                _ => spec,
            };
            let poly = spec.f.as_ref().map(|c| Poly::from_fe(c.clone(), &field));
            let p = field.p();
            if let Some(f) = &poly {
                if !f.is_monic() {
                    return Err("usage: f must be monic (leading coefficient 1)".into());
                }
                // Hyperelliptic curves are checked for nonsingularity when
                // built (4f + h^2 squarefree, or gcd(h, f'^2 + h'^2 f) = 1 in
                // characteristic 2, where f need not be squarefree).
                if spec.model != Model::Hyperelliptic && !f.is_squarefree(&field) {
                    return Err("usage: f must be squarefree over F_p".into());
                }
            }
            // A random curve is drawn again (up to 32 times) while its order
            // is known and has no prime factor of at least `lo` bits; a
            // custom curve is taken as it is.
            let draws = if poly.is_some() { 1 } else { 32 };
            let lo = spec.n_bits.0 as u64;
            let mut best: Option<AnyPrepared> = None;
            let mut last_err = String::new();
            for _ in 0..draws {
                let attempt: Result<AnyPrepared, String> = match spec.model {
                    Model::C34 => {
                        let curve = match &spec.c34 {
                            Some(a) => {
                                let poly = |c: &Vec<Fe>| Poly::from_fe(c.clone(), &field);
                                C34Curve::new(field, poly(&a[0]), poly(&a[1]), poly(&a[2]))
                                    .map_err(err)?
                            }
                            None => C34Curve::random(field, &mut rng).map_err(err)?,
                        };
                        let description = super::c34::describe(&curve);
                        finish_custom(curve, spec, source, 3, 3, p, description, &mut rng)
                            .map(AnyPrepared::Quartic)
                    }
                    Model::Hyperelliptic => {
                        let curve = match &poly {
                            Some(f) => {
                                let h = spec
                                    .h
                                    .as_ref()
                                    .map(|c| Poly::from_fe(c.clone(), &field))
                                    .unwrap_or_else(Poly::zero);
                                HyperellipticCurve::with_h(field, h, f.clone()).map_err(err)?
                            }
                            None => {
                                HyperellipticCurve::random(field, genus, &mut rng).map_err(err)?
                            }
                        };
                        let description =
                            format!("{}{model_note}", hyperelliptic_description(&curve));
                        finish_custom(curve, spec, source, genus, 2, p, description, &mut rng)
                            .map(AnyPrepared::Hec)
                    }
                    _ => {
                        let curve = match (spec.model, &poly) {
                            (_, Some(f)) => {
                                SuperellipticCurve::from_squarefree(field, m, f.clone())
                                    .map_err(err)?
                            }
                            (Model::Trigonal, None) => {
                                SuperellipticCurve::random_trigonal(field, genus, &mut rng)
                                    .map_err(err)?
                            }
                            (_, None) => SuperellipticCurve::random_superelliptic(
                                field, m, n as usize, &mut rng,
                            )
                            .map_err(err)?,
                        };
                        if curve.genus != genus {
                            return Err(format!(
                                "internal: built genus {} instead of {genus}",
                                curve.genus
                            ));
                        }
                        let rhs: Vec<String> = curve
                            .factors
                            .iter()
                            .map(|(f, e)| {
                                if *e == 1 {
                                    format!("({})", f.to_string_pretty("x"))
                                } else {
                                    format!("({})^{e}", f.to_string_pretty("x"))
                                }
                            })
                            .collect();
                        let description =
                            format!("y^{m} = {} over {}", rhs.join(" "), field.name());
                        finish_custom(curve, spec, source, genus, m, p, description, &mut rng)
                            .map(AnyPrepared::Super)
                    }
                };
                match attempt {
                    Ok(prep) => {
                        let n_bits = planted_bits(&prep);
                        match n_bits {
                            // Order unknown until relations: take the curve.
                            None => return Ok(prep),
                            Some(b) if b >= lo => return Ok(prep),
                            Some(b) => {
                                if best
                                    .as_ref()
                                    .and_then(planted_bits)
                                    .is_none_or(|old| b > old)
                                {
                                    best = Some(prep);
                                }
                            }
                        }
                    }
                    Err(e) => last_err = e,
                }
            }
            let any = best.ok_or(if last_err.is_empty() {
                "no curve with a usable prime subgroup".to_string()
            } else {
                last_err
            })?;
            Ok(any)
        }
    }
}

/// The `supersingular` source: a closed-form order over any `p < 2^256`,
/// `N` built first when it is well below `p`.
fn prepare_supersingular(
    spec: &CurveSpec,
    genus: u32,
    rng: &mut StdRng,
) -> Result<AnyPrepared, String> {
    if spec.f.is_some() || spec.order.is_some() || spec.d1.is_some() {
        return Err(
            "usage: --source supersingular builds its own curve and order (no --f, --order, \
             --d1/--d2)"
                .into(),
        );
    }
    let p_bits = spec
        .p_bits
        .unwrap_or_else(|| (spec.n_bits.1 + 16).clamp(8, 256));
    let p_given = spec.p.as_ref();
    let ss = match spec.model {
        Model::Hyperelliptic => {
            supersingular::hyperelliptic(genus, p_given, p_bits, spec.n_bits, spec.seed)?
        }
        Model::Picard => supersingular::quartic(3, p_given, p_bits, spec.n_bits, spec.seed)?,
        Model::QuarticY4 => supersingular::quartic(4, p_given, p_bits, spec.n_bits, spec.seed)?,
        other => {
            return Err(format!(
                "usage: the supersingular source covers hyperelliptic, picard and quartic-y4, \
                 not {}",
                other.name()
            ))
        }
    };
    let field = Fp::new_big(&ss.p).map_err(|e| format!("usage: {e}"))?;
    let mut coeffs = vec![Fe::ZERO; ss.deg as usize + 1];
    coeffs[0] = Fe::from_biguint(&ss.a).expect("a < p");
    coeffs[ss.deg as usize] = Fe::ONE;
    let f = Poly::from_fe(coeffs, &field);
    let p = field.p();
    let notes = |kind: &str| {
        format!(
            "{kind}, {} construction; supersingular, so the embedding degree is at most 2g \
             (a known-order test instance, not a hard one)",
            ss.construction
        )
    };
    let order_source: &'static str = if ss.m == 2 {
        "supersingular closed form #Jac = p^g + 1, checked by h·R = 0"
    } else {
        "supersingular closed form #Jac = (p + 1)^3, checked by h·R = 0"
    };
    let err = |e: HgError| e.to_string();
    match spec.model {
        Model::Hyperelliptic => {
            let curve = HyperellipticCurve::new(field, f).map_err(err)?;
            let description = format!("y^2 = {} over F_{p}", curve.f.to_string_pretty("x"));
            let planted = plant_known(&curve, genus, &KnownOrder::of(&ss), rng)?;
            Ok(AnyPrepared::Hec(Prepared {
                curve,
                model: spec.model,
                source: Source::Supersingular,
                genus,
                p,
                m: 2,
                description: format!("{description} [{}]", notes(ss.formula)),
                order: Some(ss.order.clone()),
                order_source: Some(order_source),
                planted: Some(planted),
                seed: spec.seed,
                n_bits: spec.n_bits,
                frobenius: None,
            }))
        }
        _ => {
            let curve = SuperellipticCurve::from_squarefree(field, ss.m, f).map_err(err)?;
            if curve.genus != 3 {
                return Err(format!(
                    "internal: built genus {} instead of 3",
                    curve.genus
                ));
            }
            let description = format!(
                "y^{} = x^{} + {} over F_{p} [{}]",
                ss.m,
                ss.deg,
                ss.a,
                notes(ss.formula)
            );
            let planted = plant_known(&curve, 3, &KnownOrder::of(&ss), rng)?;
            Ok(AnyPrepared::Super(Prepared {
                curve,
                model: spec.model,
                source: Source::Supersingular,
                genus: 3,
                p,
                m: ss.m,
                description,
                order: Some(ss.order.clone()),
                order_source: Some(order_source),
                planted: Some(planted),
                seed: spec.seed,
                n_bits: spec.n_bits,
                frobenius: None,
            }))
        }
    }
}

/// An exactly known group order with a prime `n`, `n^valuation ‖ order`.
struct KnownOrder {
    order: BigUint,
    n: BigUint,
    valuation: u32,
    formula: String,
}

impl KnownOrder {
    fn of(ss: &supersingular::SsCurve) -> Self {
        KnownOrder {
            order: ss.order.clone(),
            n: ss.n.clone(),
            valuation: ss.valuation,
            formula: ss.formula.to_string(),
        }
    }
}

/// Check `h·R = 0` on four random classes, then plant `D₂ = k·D₁` with
/// `D₁` of order exactly `N` (`N^v ‖ h`: `D₁ = (h/N^v)·R`, multiplied by `N`
/// while that is not zero).
fn plant_known<C: IndexCalculusCurveExt>(
    curve: &C,
    genus: u32,
    known: &KnownOrder,
    rng: &mut StdRng,
) -> Result<Planted<C::Elem>, String> {
    let h = &known.order;
    for _ in 0..4 {
        let r = random_class(curve, genus, rng);
        if !curve.is_identity(&curve.scalar_mul(h, &r)) {
            return Err(format!(
                "the order {h} does not annihilate a random class ({})",
                known.formula
            ));
        }
    }
    let n = &known.n;
    let cof = h / n.pow(known.valuation);
    for _ in 0..32 {
        let mut d1 = curve.scalar_mul(&cof, &random_class(curve, genus, rng));
        if curve.is_identity(&d1) {
            continue;
        }
        for _ in 0..known.valuation {
            let next = curve.scalar_mul(n, &d1);
            if curve.is_identity(&next) {
                break;
            }
            d1 = next;
        }
        if !curve.is_identity(&curve.scalar_mul(n, &d1)) {
            return Err("N^v does not annihilate the cofactor multiple".into());
        }
        let k = loop {
            let k = random_below(rng, n);
            if !k.is_zero() {
                break k;
            }
        };
        let d2 = curve.scalar_mul(&k, &d1);
        return Ok(Planted {
            d1,
            d2,
            n: n.clone(),
            k: Some(k),
        });
    }
    Err("every cofactor multiple of a random class was zero".into())
}

/// The `jacobi` source at large `p` (`--p-bits`): `y^m = x^n + a` over a
/// random `p_bits`-bit prime `p ≡ 1 (mod mn)`, `#Jac` from the Jacobi sums
/// recovered by [`super::cm_jacobi`] (Stickelberger ideal, LLL, root of
/// unity by congruences), the candidate that kills four random classes,
/// `N` the largest prime in `--n-bits` found in the Galois-orbit norms.
fn prepare_jacobi_large(
    spec: &CurveSpec,
    genus: u32,
    m: u32,
    n: u32,
    rng: &mut StdRng,
) -> Result<AnyPrepared, String> {
    use super::jacobi::{find_prime_subgroup_order, JacobiSumCurve};
    let p_bits = spec.p_bits.expect("caller checked");
    if !(8..=256).contains(&p_bits) {
        return Err(format!("usage: --p-bits must be 8..=256 (got {p_bits})"));
    }
    if spec.f.is_some() || spec.order.is_some() || spec.d1.is_some() || spec.p.is_some() {
        return Err(
            "usage: --source jacobi --p-bits draws its own p and curve (no --p, --f, --order, \
             --d1/--d2)"
                .into(),
        );
    }
    if spec.model == Model::ThreePoint {
        return Err("usage: --p-bits covers the y^m = x^n + a family, not three-point".into());
    }
    let l = (m as u64) * (n as u64);
    let lo = BigUint::one() << spec.n_bits.0;
    let hi = BigUint::one() << spec.n_bits.1;
    let mut last = String::new();
    for _draw in 0..48 {
        // p ≡ 1 mod L of p_bits bits.
        let p = loop {
            let mut bytes = vec![0u8; p_bits.div_ceil(8) as usize];
            rng.fill_bytes(&mut bytes);
            let mut x = BigUint::from_bytes_le(&bytes) & ((BigUint::one() << p_bits) - 1u32);
            x |= BigUint::one() << (p_bits - 1);
            let cand = &x - (&x % l) + 1u32;
            if cand.bits() == p_bits as u64 && is_probable_prime(&cand) {
                break cand;
            }
        };
        let a = 1 + rng.next_u64() % ((1u64 << 62) - 1);
        let jc = JacobiSumCurve::PowerSum { m, n, a };
        let orbits = match super::cm_jacobi::candidate_orbit_norms(&jc, &p) {
            Ok(o) => o,
            Err(e) => {
                last = e.to_string();
                continue;
            }
        };
        let field = Fp::new_big(&p).map_err(|e| e.to_string())?;
        let mut coeffs = vec![Fe::ZERO; n as usize + 1];
        coeffs[0] = field.reduce_u64(a);
        coeffs[n as usize] = Fe::ONE;
        let f = Poly::from_fe(coeffs, &field);
        // Candidate orders: one norm per orbit (usually a single choice).
        let mut combos: Vec<(BigUint, Vec<BigUint>)> = vec![(BigUint::one(), Vec::new())];
        for (_, _, norms) in &orbits {
            let mut next = Vec::new();
            for (h, ns) in &combos {
                for nm in norms {
                    let mut v = ns.clone();
                    v.push(nm.clone());
                    next.push((h * nm, v));
                }
            }
            if next.len() > 4096 {
                return Err("too many candidate orders".into());
            }
            combos = next;
        }
        // A usable N first (cheap), then the group check (expensive).
        let viable: Vec<(BigUint, BigUint)> = combos
            .iter()
            .filter_map(|(h, norms)| {
                find_prime_subgroup_order(h, norms, &lo, &hi, 200_000)
                    .map(|(nn, _)| (h.clone(), nn))
            })
            .collect();
        if viable.is_empty() {
            last = format!(
                "no prime subgroup of {}..{} bits found in the orbit norms (an N far below \
                 #Jac must come from trial division or a short rho; a larger one must be a \
                 whole orbit norm's prime part)",
                spec.n_bits.0, spec.n_bits.1
            );
            continue;
        }
        macro_rules! finish {
            ($curve:expr, $wrap:path, $g:expr) => {{
                let curve = $curve;
                let samples: Vec<_> = (0..4).map(|_| random_class(&curve, $g, rng)).collect();
                let good: Vec<(BigUint, BigUint)> = viable
                    .iter()
                    .filter(|(h, _)| {
                        samples
                            .iter()
                            .all(|r| curve.is_identity(&curve.scalar_mul(h, r)))
                    })
                    .cloned()
                    .collect();
                let Some((order, nn)) = good.into_iter().next() else {
                    last = "no candidate order annihilates random classes".into();
                    continue;
                };
                let known = KnownOrder {
                    valuation: supersingular::valuation(&order, &nn),
                    n: nn,
                    order: order.clone(),
                    formula: "Jacobi sums by Stickelberger and LLL".into(),
                };
                let planted = plant_known(&curve, $g, &known, rng)?;
                let description = format!(
                    "y^{m} = x^{n} + {a} over F_{p} [Jacobi sums from their Stickelberger ideal \
                     by LLL in Z[zeta_{l}], {} Galois orbit(s)]",
                    orbits.len()
                );
                return Ok($wrap(Prepared {
                    p: field.p(),
                    genus: $g,
                    m,
                    description,
                    order: Some(order),
                    order_source: Some(
                        "jacobi-sum: Jacobi sums by Stickelberger + LLL (cm_jacobi), checked by h·R = 0",
                    ),
                    planted: Some(planted),
                    curve,
                    model: spec.model,
                    source: Source::Jacobi,
                    seed: spec.seed,
                    n_bits: spec.n_bits,
                    frobenius: None,
                }));
            }};
        }
        if m == 2 {
            let curve = HyperellipticCurve::new(field, f).map_err(|e| e.to_string())?;
            finish!(curve, AnyPrepared::Hec, genus);
        } else {
            let curve =
                SuperellipticCurve::from_squarefree(field, m, f).map_err(|e| e.to_string())?;
            finish!(curve, AnyPrepared::Super, genus);
        }
    }
    Err(format!(
        "no {p_bits}-bit Jacobi-sum instance with a prime subgroup in range after 48 draws: {last}"
    ))
}

/// `y^2 [+ (h) y] = f over F_q`.
/// The isomorphic monic model of `y² + h(x)y = f(x)`, `deg f = 2g + 1`,
/// `c = lead f ≠ 1`: with `x = X/c`, `y = Y/c^g`,
/// `Y² + H(X)Y = F(X)`, `F(X) = c^{2g} f(X/c)` (monic), `H(X) = c^g h(X/c)`;
/// a divisor `(u, v)` maps to `(c^{deg u} u(X/c), c^g v(X/c))`. The map is
/// an isomorphism over `F_q`, so it preserves the Jacobian, the group
/// order and every discrete logarithm.
fn monic_hyperelliptic_spec(spec: &CurveSpec, field: &Fp) -> Result<(CurveSpec, String), String> {
    let f = Poly::from_fe(spec.f.clone().unwrap_or_default(), field);
    let d = f.degree().ok_or("usage: f is zero")?;
    if d < 3 || d % 2 == 0 {
        return Err("usage: deg f must be odd and at least 3".into());
    }
    let g = (d - 1) / 2;
    let c = f.leading();
    let pow = |e: usize| field.pow(c, e as u64);
    // coefficient i scaled by c^(top - i), top >= i.
    let scale = |coeffs: &[Fe], top: usize| -> Vec<Fe> {
        coeffs
            .iter()
            .enumerate()
            .map(|(i, &a)| field.mul(field.canon(a), pow(top - i)))
            .collect()
    };
    let mut fc: Vec<Fe> = scale(&f.c[..d], 2 * g);
    fc.push(Fe::ONE);
    let mut out = spec.clone();
    out.f = Some(fc);
    if let Some(h) = &spec.h {
        let hp = Poly::from_fe(h.clone(), field);
        if hp.deg() > g as isize {
            return Err("usage: deg h must be at most the genus".into());
        }
        out.h = Some(scale(&hp.c, g));
    }
    let map_div = |dv: &(Vec<Fe>, Vec<Fe>)| -> Result<(Vec<Fe>, Vec<Fe>), String> {
        let u = Poly::from_fe(dv.0.clone(), field);
        let v = Poly::from_fe(dv.1.clone(), field);
        let du = u.degree().ok_or("usage: a target u is zero")?;
        if du > g || !u.is_monic() {
            return Err("usage: a target u must be monic of degree at most g".into());
        }
        Ok((scale(&u.c, du), scale(&v.c, g)))
    };
    out.d1 = spec.d1.as_ref().map(map_div).transpose()?;
    out.d2 = spec.d2.as_ref().map(map_div).transpose()?;
    let note = format!(
        " [isomorphic monic model of the given curve with lead(f) = {}: X = c x, Y = c^{g} y, c = {}; given f = {}{}]",
        c.to_biguint(),
        c.to_biguint(),
        f.to_string_pretty("x"),
        spec.h
            .as_ref()
            .map(|h| format!(", h = {}", Poly::from_fe(h.clone(), field).to_string_pretty("x")))
            .unwrap_or_default()
    );
    Ok((out, note))
}

fn hyperelliptic_description(c: &HyperellipticCurve) -> String {
    let field = c.field.name();
    if c.h.is_zero() {
        format!("y^2 = {} over {field}", c.f.to_string_pretty("x"))
    } else {
        format!(
            "y^2 + ({}) y = {} over {field}",
            c.h.to_string_pretty("x"),
            c.f.to_string_pretty("x")
        )
    }
}

/// The `subfield` source: a curve over the prime field `F_p` (`p` from
/// `--field p^n`), taken over `F_{p^n}`; `#Jac(F_{p^n})` lifted from the
/// L-polynomial over `F_p`, `N` the largest prime in range found in the part
/// of the order that is new over `F_{p^n}`
/// (`∏_{e | n} #Jac(F_{p^e})^{μ(n/e)}`). Curves are redrawn (64 at most)
/// until one has such an `N`.
fn prepare_subfield(
    spec: &CurveSpec,
    genus: u32,
    m: u32,
    rng: &mut StdRng,
) -> Result<AnyPrepared, String> {
    use super::zeta::lift_l_poly;
    if spec.f.is_some() || spec.order.is_some() || spec.d1.is_some() || spec.h.is_some() {
        return Err(
            "usage: --source subfield draws its own curve over F_p (no --f, --h, --order, \
             --d1/--d2)"
                .into(),
        );
    }
    let n = spec.ext_degree;
    let p = spec
        .p
        .clone()
        .ok_or("usage: --source subfield needs --field p^n (n >= 2)")?;
    if n < 2 {
        return Err("usage: --source subfield needs --field p^n with n >= 2".into());
    }
    let pv = p.to_u64().filter(|&v| v < (1 << 16)).ok_or(
        "usage: --source subfield needs a prime p below 2^16 (the curve is counted over F_p)",
    )?;
    let base = Fp::new(pv).map_err(|e| format!("usage: {e}"))?;
    let big = Fp::new_ext(&p, n).map_err(|e| format!("usage: {e}"))?;
    let hyp = spec.model == Model::Hyperelliptic;
    if !(hyp && base.char_two()) && spec.model != Model::C34 && base.reduce_u64(m as u64).is_zero()
    {
        return Err(format!(
            "usage: the characteristic {pv} must not divide m = {m}"
        ));
    }
    if !matches!(
        spec.model,
        Model::Hyperelliptic | Model::Picard | Model::QuarticY4 | Model::C34
    ) {
        return Err(
            "usage: the subfield source covers hyperelliptic, picard, quartic-y4 and c34".into(),
        );
    }
    let small = supersingular::trial_primes();
    let budget = supersingular::rho_budget(spec.n_bits);
    let divisors: Vec<u32> = (1..=n).filter(|e| n.is_multiple_of(*e)).collect();
    let mut last = String::new();
    for _draw in 0..64 {
        // The curve over F_p.
        let mut c34_base: Option<C34Curve> = None;
        let (rhs, h0, m_eff): (Poly, Option<Poly>, u32) = if spec.model == Model::C34 {
            let c = C34Curve::random(base, rng).map_err(|e| e.to_string())?;
            let rhs = c.a[2].clone();
            c34_base = Some(c);
            (rhs, None, 3)
        } else if hyp {
            let c = HyperellipticCurve::random(base, genus, rng).map_err(|e| e.to_string())?;
            (c.f.clone(), (!c.h.is_zero()).then_some(c.h.clone()), 2)
        } else {
            let (mm, deg) = if spec.model == Model::Picard {
                (3, 4)
            } else {
                (4, 3)
            };
            let c = SuperellipticCurve::random_superelliptic(base, mm, deg, rng)
                .map_err(|e| e.to_string())?;
            (c.big_f.clone(), None, mm)
        };
        let counted = match &c34_base {
            Some(c) => c.l_polynomial(COUNTING_CAP),
            None => l_polynomial_h(&base, m_eff, &rhs, h0.as_ref(), genus, COUNTING_CAP),
        };
        let z = match counted {
            Ok(z) => z,
            Err(e) => {
                last = e.to_string();
                continue;
            }
        };
        let order_at = |e: u32| -> BigUint {
            let l: num_bigint::BigInt = lift_l_poly(&z.l_poly, e).iter().sum();
            l.to_biguint().expect("positive")
        };
        let order = order_at(n);
        // New part: ∏_{e | n} #Jac(F_{p^e})^{μ(n/e)}.
        let mut num = BigUint::one();
        let mut den = BigUint::one();
        for &e in &divisors {
            match super::poly::mobius((n / e) as usize) {
                1 => num *= order_at(e),
                -1 => den *= order_at(e),
                _ => {}
            }
        }
        let new_part = if (&num % &den).is_zero() {
            num / den
        } else {
            order.clone()
        };
        let mut found = Vec::new();
        supersingular::light_factors(new_part, &small, budget, &mut found);
        let Some(nn) = found
            .into_iter()
            .filter(|q| supersingular::in_range(q, spec.n_bits) && (&order % q).is_zero())
            .max()
        else {
            last = format!(
                "no prime factor of {}..={} bits found in the new part of #Jac(F_{pv}^{n})",
                spec.n_bits.0, spec.n_bits.1
            );
            continue;
        };
        let known = KnownOrder {
            valuation: supersingular::valuation(&order, &nn),
            n: nn,
            order,
            formula: format!("#Jac(F_{pv}^{n}) lifted from the L-polynomial over F_{pv} (exact)"),
        };
        let embed =
            |q: &Poly| -> Poly { Poly::from_coeffs(q.c.iter().map(|x| x.lo()).collect(), &big) };
        let lpoly: Vec<String> = z.l_poly.iter().map(|a| a.to_string()).collect();
        let order_source: &'static str =
            "subfield: L-polynomial over F_p by point counting, lifted to F_{p^n} (exact #Jac)";
        let note = format!(
            "defined over F_{pv}, L(T) over F_{pv} = [{}]",
            lpoly.join(", ")
        );
        if let Some(c0) = &c34_base {
            let curve = C34Curve::new(big, embed(&c0.a[0]), embed(&c0.a[1]), embed(&c0.a[2]))
                .map_err(|e| e.to_string())?;
            let description = format!("{} [{note}]", super::c34::describe(&curve));
            let planted = plant_known(&curve, 3, &known, rng)?;
            let frob = frobenius_eigenvalue(&curve, &planted, &z.l_poly, n);
            return Ok(AnyPrepared::Quartic(Prepared {
                p: big.p(),
                genus: 3,
                m: 3,
                description,
                order: Some(known.order.clone()),
                order_source: Some(order_source),
                planted: Some(planted),
                curve,
                model: spec.model,
                source: Source::Subfield,
                seed: spec.seed,
                n_bits: spec.n_bits,
                frobenius: frob,
            }));
        }
        return if hyp {
            let curve = HyperellipticCurve::with_h(
                big,
                h0.as_ref().map(embed).unwrap_or_else(Poly::zero),
                embed(&rhs),
            )
            .map_err(|e| e.to_string())?;
            let description = format!("{} [{note}]", hyperelliptic_description(&curve));
            let planted = plant_known(&curve, genus, &known, rng)?;
            let frob = frobenius_eigenvalue(&curve, &planted, &z.l_poly, n);
            Ok(AnyPrepared::Hec(Prepared {
                p: big.p(),
                genus,
                m: 2,
                description,
                order: Some(known.order.clone()),
                order_source: Some(order_source),
                planted: Some(planted),
                curve,
                model: spec.model,
                source: Source::Subfield,
                seed: spec.seed,
                n_bits: spec.n_bits,
                frobenius: frob,
            }))
        } else {
            let curve = SuperellipticCurve::from_squarefree(big, m_eff, embed(&rhs))
                .map_err(|e| e.to_string())?;
            let description = format!(
                "y^{m_eff} = {} over {} [{note}]",
                curve.big_f.to_string_pretty("x"),
                big.name()
            );
            let planted = plant_known(&curve, 3, &known, rng)?;
            let frob = frobenius_eigenvalue(&curve, &planted, &z.l_poly, n);
            Ok(AnyPrepared::Super(Prepared {
                p: big.p(),
                genus: 3,
                m: m_eff,
                description,
                order: Some(known.order.clone()),
                order_source: Some(order_source),
                planted: Some(planted),
                curve,
                model: spec.model,
                source: Source::Subfield,
                seed: spec.seed,
                n_bits: spec.n_bits,
                frobenius: frob,
            }))
        };
    }
    Err(format!(
        "no curve over F_{pv} in 64 draws had a usable subgroup over F_{pv}^{n}: {last}; try \
         another --n-bits or --seed"
    ))
}

/// The eigenvalue `λ` of the `p`-power Frobenius on the planted subgroup
/// of a curve defined over `F_p`: the root of `P(T) = T^{2g} L(1/T)` mod `N`
/// with `σ(D₁) = λ·D₁` (and `λ^m = 1`, `m` the extension degree).
fn frobenius_eigenvalue<C: IndexCalculusCurveExt>(
    curve: &C,
    planted: &Planted<C::Elem>,
    l_poly: &[num_bigint::BigInt],
    m: u32,
) -> Option<FrobeniusInfo> {
    use num_bigint::BigInt;
    use num_integer::Integer;
    let n = &planted.n;
    if !solver_prime(n) {
        return None;
    }
    let field = Fp::new_big(n).ok()?;
    let nb = BigInt::from(n.clone());
    let two_g = l_poly.len() - 1;
    let coeffs: Vec<Fe> = (0..=two_g)
        .map(|j| {
            let a = l_poly[two_g - j].mod_floor(&nb);
            Fe::from_biguint(&a.to_biguint().expect("non-negative")).expect("below N")
        })
        .collect();
    let poly = Poly::from_fe(coeffs, &field);
    let sigma = curve.frobenius(&planted.d1);
    for r in poly.roots(&field) {
        let lam = r.to_biguint();
        if lam.modpow(&BigUint::from(m), n) != BigUint::one() {
            continue;
        }
        if curve.scalar_mul(&lam, &planted.d1) == sigma {
            return Some(FrobeniusInfo {
                lambda: lam,
                order: m,
            });
        }
    }
    None
}

/// Bits of the planted subgroup order, when an instance is planted.
fn planted_bits(prep: &AnyPrepared) -> Option<u64> {
    match prep {
        AnyPrepared::Hec(p) => p.planted.as_ref().map(|x| x.n.bits()),
        AnyPrepared::Super(p) => p.planted.as_ref().map(|x| x.n.bits()),
        AnyPrepared::Quartic(p) => p.planted.as_ref().map(|x| x.n.bits()),
    }
}

/// Work cap for exact point counting, in the field multiplications of
/// [`counting_work`] (about a second or two on four cores).
pub const COUNTING_CAP: u128 = 300_000_000;

#[allow(clippy::too_many_arguments)]
fn finish_custom<C: IndexCalculusCurveExt>(
    curve: C,
    spec: &CurveSpec,
    source: Source,
    genus: u32,
    m: u32,
    p: Fe,
    description: String,
    rng: &mut StdRng,
) -> Result<Prepared<C>, String> {
    let mut prep = Prepared {
        curve,
        model: spec.model,
        source,
        genus,
        p,
        m,
        description,
        order: None,
        order_source: None,
        planted: None,
        seed: spec.seed,
        n_bits: spec.n_bits,
        frobenius: None,
    };
    if let Some(h) = &spec.order {
        prep.order = Some(h.clone());
        prep.order_source = Some("given (a multiple of the class order, checked by h·R = 0)");
    } else if let Some(z) = prep.curve.count_l_polynomial(genus, m, COUNTING_CAP) {
        let z = z.map_err(|e| e.to_string())?;
        prep.order = Some(z.jacobian_order);
        prep.order_source =
            Some("L-polynomial by point counting over F_{q^d}, d <= g (exact #Jac)");
    }
    if let (Some(d1), Some(d2)) = (&spec.d1, &spec.d2) {
        let h = prep.order.clone().ok_or(
            "usage: a supplied target needs the group order: give --order, or a curve small \
             enough to count",
        )?;
        let curve = &prep.curve;
        let e1 = curve.parse_elem(&d1.0, &d1.1)?;
        let e2 = curve.parse_elem(&d2.0, &d2.1)?;
        if !curve.is_identity(&curve.scalar_mul(&h, &e1)) {
            return Err("the group order does not annihilate D1".into());
        }
        let n = element_order(curve, &e1, &h);
        if n.is_one() {
            return Err("D1 is the identity".into());
        }
        if !solver_prime(&n) && factor_order(&n).is_none() {
            return Err(format!(
                "D1 has order {n}, which could not be factored for Pohlig-Hellman"
            ));
        }
        if !curve.is_identity(&curve.scalar_mul(&n, &e2)) {
            return Err("D2 is not killed by the order of D1".into());
        }
        prep.planted = Some(Planted {
            d1: e1,
            d2: e2,
            n,
            k: None,
        });
        return Ok(prep);
    }
    if spec.d1.is_some() || spec.d2.is_some() {
        return Err("usage: give both --d1 and --d2".into());
    }
    if let Some(h) = prep.order.clone() {
        // R random in Jac: h annihilates it when h is a multiple of #Jac.
        let curve = &prep.curve;
        for _ in 0..3 {
            let r = random_class(curve, genus, rng);
            if !curve.is_identity(&curve.scalar_mul(&h, &r)) {
                return Err(
                    "the group order (given or counted) does not annihilate a random class".into(),
                );
            }
        }
        let planted = plant_from_order(curve, &h, |rng| random_class(curve, genus, rng), rng)?;
        prep.planted = Some(planted);
    }
    Ok(prep)
}

fn random_class<C: IndexCalculusCurveExt>(curve: &C, genus: u32, rng: &mut StdRng) -> C::Elem {
    curve.random_class(genus, rng)
}

/// Random elements for both engines.
pub trait IndexCalculusCurveExt: LineModel {
    fn random_class(&self, genus: u32, rng: &mut StdRng) -> Self::Elem;
    /// The `p`-power Frobenius applied to every coefficient of a class (an
    /// automorphism of the Jacobian when the curve is defined over `F_p`).
    fn frobenius(&self, e: &Self::Elem) -> Self::Elem;
    /// The exact L-polynomial by point counting when it fits under `cap`
    /// (`None` when the field or the work is too large).
    fn count_l_polynomial(
        &self,
        genus: u32,
        m: u32,
        cap: u128,
    ) -> Option<Result<super::zeta::ZetaReport, HgError>> {
        let q = self.field().q_u64()?;
        if counting_work(q, genus, self.rhs_degree()) > cap {
            return None;
        }
        Some(l_polynomial_h(
            self.field(),
            m,
            self.rhs(),
            self.h_poly(),
            genus,
            cap,
        ))
    }
    /// The class `[P − deg P·∞]` of the place with key `(π, r)`.
    fn place_element(&self, key: &PlaceKey) -> Self::Elem;
    /// A class given as Mumford coefficients `(u, v)` (hyperelliptic only).
    fn parse_elem(&self, u: &[Fe], v: &[Fe]) -> Result<Self::Elem, String>;
    /// The parallel DLP relation search on a faster engine, when this
    /// curve has one (`None`: use the generic walk).
    #[allow(clippy::too_many_arguments)]
    fn collect_dlp_fast(
        &self,
        _fb: &FactorBase<Self::Elem>,
        _d1: &Self::Elem,
        _d2: &Self::Elem,
        _n: &BigUint,
        _count: usize,
        _ic: &IcParams,
        _fast: &FastWalkParams,
        _lp: Option<&mut LargePrimes>,
        _seen: &mut HashSet<Vec<(usize, i64)>>,
        _header: Option<&Value>,
    ) -> Option<Result<(Vec<Relation>, SearchStats), HgError>> {
        None
    }
    /// Name of the engine [`Self::collect_dlp_fast`] would use.
    fn fast_engine(&self) -> Option<String> {
        None
    }
}

impl IndexCalculusCurveExt for HyperellipticCurve {
    fn collect_dlp_fast(
        &self,
        fb: &FactorBase<Divisor>,
        d1: &Divisor,
        d2: &Divisor,
        n: &BigUint,
        count: usize,
        ic: &IcParams,
        fast: &FastWalkParams,
        lp: Option<&mut LargePrimes>,
        seen: &mut HashSet<Vec<(usize, i64)>>,
        header: Option<&Value>,
    ) -> Option<Result<(Vec<Relation>, SearchStats), HgError>> {
        let bc = super::binfast::BinCurve::from_curve(self)?;
        Some(super::fastwalk::collect_dlp_relations(
            self, &bc, fb, d1, d2, n, count, ic, fast, lp, seen, header,
        ))
    }

    fn fast_engine(&self) -> Option<String> {
        let bc = super::binfast::BinCurve::from_curve(self)?;
        Some(format!(
            "binfast: byte coefficients over F_2^{}, {} kernel, parallel walk",
            bc.gf.k,
            if bc.gf.uses_simd() { "AVX2" } else { "table" }
        ))
    }

    fn random_class(&self, genus: u32, rng: &mut StdRng) -> Divisor {
        self.random_element((genus as usize).min(3), rng)
    }

    fn frobenius(&self, e: &Divisor) -> Divisor {
        let k = &self.field;
        let map = |p: &Poly| Poly::from_fe(p.c.iter().map(|&c| k.frobenius(c)).collect(), k);
        Divisor {
            u: map(&e.u),
            v: map(&e.v),
        }
    }

    fn place_element(&self, key: &PlaceKey) -> Divisor {
        self.reduce(key.pi.clone(), key.r.clone())
    }

    fn parse_elem(&self, u: &[Fe], v: &[Fe]) -> Result<Divisor, String> {
        let k = &self.field;
        let red = |c: &[Fe]| Poly::from_fe(c.to_vec(), k);
        let d = Divisor {
            u: red(u),
            v: red(v),
        };
        self.validate(&d).map_err(|e| format!("usage: {e}"))?;
        Ok(d)
    }
}

impl IndexCalculusCurveExt for C34Curve {
    fn random_class(&self, _genus: u32, rng: &mut StdRng) -> Ideal {
        self.random_element(2, rng)
    }

    fn frobenius(&self, e: &Ideal) -> Ideal {
        let k = &self.field;
        Ideal {
            rows: e
                .rows
                .iter()
                .map(|row| {
                    row.iter()
                        .map(|p| Poly::from_fe(p.c.iter().map(|&c| k.frobenius(c)).collect(), k))
                        .collect()
                })
                .collect(),
        }
    }

    fn count_l_polynomial(
        &self,
        _genus: u32,
        _m: u32,
        cap: u128,
    ) -> Option<Result<super::zeta::ZetaReport, HgError>> {
        self.field.q_u64()?;
        if self.counting_work() > cap {
            return None;
        }
        Some(self.l_polynomial(cap))
    }

    fn place_element(&self, key: &PlaceKey) -> Ideal {
        self.canonical(&self.prime_from_root(&key.pi, &key.r))
    }

    fn parse_elem(&self, _u: &[Fe], _v: &[Fe]) -> Result<Ideal, String> {
        Err("usage: --d1/--d2 take Mumford pairs and are for hyperelliptic curves only".into())
    }
}

impl ElemJson for C34Curve {
    fn elem_json(&self, e: &Ideal) -> Value {
        let rows: Vec<Vec<Vec<Fe>>> = e
            .rows
            .iter()
            .map(|r| r.iter().map(|p| p.c.clone()).collect())
            .collect();
        json!({"ideal_hnf": rows})
    }
}

impl IndexCalculusCurveExt for SuperellipticCurve {
    fn random_class(&self, _genus: u32, rng: &mut StdRng) -> Ideal {
        self.random_element(2, rng)
    }

    fn frobenius(&self, e: &Ideal) -> Ideal {
        let k = &self.field;
        Ideal {
            rows: e
                .rows
                .iter()
                .map(|row| {
                    row.iter()
                        .map(|p| Poly::from_fe(p.c.iter().map(|&c| k.frobenius(c)).collect(), k))
                        .collect()
                })
                .collect(),
        }
    }

    fn place_element(&self, key: &PlaceKey) -> Ideal {
        let k = &self.field;
        if self.big_f.rem(&key.pi, k).is_zero() {
            // Ramified: diag(π, 1, …, 1), as in `places_above`.
            let m = self.m as usize;
            let mut rows = vec![vec![Poly::zero(); m]; m];
            for (i, row) in rows.iter_mut().enumerate() {
                row[i] = if i == 0 { key.pi.clone() } else { Poly::one() };
            }
            self.canonical(&Ideal { rows })
        } else {
            self.canonical(&self.prime_from_root(&key.pi, &key.r))
        }
    }

    fn parse_elem(&self, _u: &[Fe], _v: &[Fe]) -> Result<Ideal, String> {
        Err("usage: --d1/--d2 take Mumford pairs and are for hyperelliptic curves only".into())
    }
}

/// All prime factors of `h` (trial division and Brent rho).
fn prime_factors(h: &BigUint) -> Vec<BigUint> {
    let mut rest = h.clone();
    let mut out = Vec::new();
    while rest > BigUint::one() {
        let Some((q, _)) = largest_prime_factor(&rest, 8_000_000) else {
            break;
        };
        while (&rest % &q).is_zero() {
            rest /= &q;
        }
        out.push(q);
    }
    out
}

/// The order of `e`, given a multiple `h` of it.
fn element_order<C: JacobianGroup>(curve: &C, e: &C::Elem, h: &BigUint) -> BigUint {
    let mut n = h.clone();
    for q in prime_factors(h) {
        while (&n % &q).is_zero() && curve.is_identity(&curve.scalar_mul(&(&n / &q), e)) {
            n /= &q;
        }
    }
    n
}

/// Prime factors of `h` that fit the solver, largest first.
fn usable_primes(h: &BigUint) -> Vec<BigUint> {
    let mut rest = h.clone();
    let mut out = Vec::new();
    for _ in 0..64 {
        if rest <= BigUint::one() {
            break;
        }
        let Some((q, _)) = largest_prime_factor(&rest, 8_000_000) else {
            break;
        };
        while (&rest % &q).is_zero() {
            rest /= &q;
        }
        if q.bits() <= MAX_SUBGROUP_BITS {
            out.push(q);
        }
    }
    out
}

/// Widest prime subgroup order the solver and rho accept: `N < 2^256`.
pub const MAX_SUBGROUP_BITS: u64 = 256;

/// `N` is a prime with `5 <= N < 2^256` (probable prime above `2^64`).
pub fn solver_prime(n: &BigUint) -> bool {
    n.bits() <= MAX_SUBGROUP_BITS && *n > BigUint::from(3u32) && is_probable_prime(n)
}

/// Plant `D₂ = k·D₁` with `D₁ = (h/N)·R` of prime order `N`, the largest
/// prime factor of `h` below `2^256`; `sample` draws `R`.
fn plant_from_order<C: JacobianGroup>(
    curve: &C,
    h: &BigUint,
    mut sample: impl FnMut(&mut StdRng) -> C::Elem,
    rng: &mut StdRng,
) -> Result<Planted<C::Elem>, String> {
    let primes = usable_primes(h);
    for n in primes.iter().take(3) {
        if n.bits() < 8 {
            break;
        }
        let cof = h / n;
        for _ in 0..16 {
            let d1 = curve.scalar_mul(&cof, &sample(rng));
            if curve.is_identity(&d1) {
                continue;
            }
            if !curve.is_identity(&curve.scalar_mul(n, &d1)) {
                return Err("h is not a multiple of the order of the sampled class".into());
            }
            let k = loop {
                let k = random_below(rng, n);
                if !k.is_zero() {
                    break k;
                }
            };
            let d2 = curve.scalar_mul(&k, &d1);
            return Ok(Planted {
                d1,
                d2,
                n: n.clone(),
                k: Some(k),
            });
        }
    }
    Err(format!(
        "no prime subgroup of at least 8 bits and below 2^256 in a class of order dividing {h}"
    ))
}

/// Shape of a relation-lattice computation.
#[derive(Clone, Debug, Default)]
struct LatticeWork {
    minors: usize,
    primes: usize,
}

/// A multiple of the exponent of the subgroup generated by the *core*
/// factor-base places: those that occur in some relation with more than two
/// terms (a line or walk relation). A conjugate pair seen only in its
/// vertical relation `P + P̄ = 0` has an unconstrained order, so it is left
/// out, with every relation that touches it.
///
/// `h` is the gcd of the determinants of three maximal minors, each built
/// from rows chosen independent modulo a 61-bit prime (in a random order, so
/// each minor is nonsingular by construction) and reconstructed by CRT until
/// two further primes leave it unchanged. The result is certified, not
/// trusted: `h·P = 0` is checked for every core place. Returns
/// `(h, core places, work)`; `None` when the core relations do not have full
/// rank yet or the check fails.
fn lattice_multiple<C: IndexCalculusCurveExt>(
    curve: &C,
    fb: &FactorBase<C::Elem>,
    relations: &[Relation],
    seed: u64,
) -> Option<(BigUint, Vec<usize>, LatticeWork)> {
    use num_bigint::BigInt;
    use num_integer::Integer;
    let verbose = std::env::var_os("HG_VERBOSE").is_some();
    let mut strong = vec![false; fb.len()];
    for r in relations {
        if r.coeffs.len() > 2 {
            for &(i, _) in &r.coeffs {
                strong[i] = true;
            }
        }
    }
    let rows: Vec<&Relation> = relations
        .iter()
        .filter(|r| r.coeffs.iter().all(|&(i, _)| strong[i]))
        .collect();
    let mut col_of = vec![usize::MAX; fb.len()];
    let mut used = Vec::new();
    for r in &rows {
        for &(i, _) in &r.coeffs {
            if col_of[i] == usize::MAX {
                col_of[i] = used.len();
                used.push(i);
            }
        }
    }
    let ncols = used.len();
    if verbose {
        eprintln!(
            "[lattice] {} of {} relations over {} core of {} places",
            rows.len(),
            relations.len(),
            ncols,
            fb.len()
        );
    }
    if ncols == 0 || rows.len() < ncols {
        return None;
    }
    let dense: Vec<Vec<i64>> = rows
        .iter()
        .map(|r| {
            let mut row = vec![0i64; ncols];
            for &(i, c) in &r.coeffs {
                row[col_of[i]] += c;
            }
            row
        })
        .collect();
    let primes = super::ic::crt_primes(64);
    let mut rng = StdRng::seed_from_u64(seed);
    let mut acc = BigInt::zero();
    let mut work = LatticeWork::default();
    for _attempt in 0..6 {
        if work.minors >= 3 {
            break;
        }
        let mut order: Vec<usize> = (0..dense.len()).collect();
        for i in (1..order.len()).rev() {
            let j = (rng.next_u64() as usize) % (i + 1);
            order.swap(i, j);
        }
        let Some(pick) = independent_rows(&dense, ncols, primes[0], &order) else {
            if verbose {
                eprintln!("[lattice] core relations are not of full rank yet");
            }
            return None;
        };
        let sub: Vec<Vec<i64>> = pick.iter().map(|&i| dense[i].clone()).collect();
        // Early-terminating CRT of det(sub), nonzero modulo primes[0].
        let mut x = BigInt::zero();
        let mut modulus = BigInt::one();
        let mut stable = 0;
        let mut value: Option<BigInt> = None;
        for (count, &q) in primes.iter().enumerate() {
            work.primes += 1;
            let r = super::ic::det_mod(&sub, q);
            let qb = BigInt::from(q);
            let cur = x.mod_floor(&qb);
            let inv = (&modulus % &qb)
                .to_biguint()
                .and_then(|m| super::rho::mod_inverse(&m, &BigUint::from(q)))?;
            let t = ((BigInt::from(r) - cur).mod_floor(&qb) * BigInt::from(inv)).mod_floor(&qb);
            let half = &modulus >> 1u32;
            let before = if x > half { &x - &modulus } else { x.clone() };
            x += &modulus * t;
            modulus *= &qb;
            let half = &modulus >> 1u32;
            let sym = if x > half { &x - &modulus } else { x.clone() };
            if count > 0 && sym == before {
                stable += 1;
                if stable >= 2 {
                    value = Some(sym);
                    break;
                }
            } else {
                stable = 0;
            }
        }
        if verbose {
            eprintln!(
                "[lattice] minor {}: {:?} bits",
                work.minors + 1,
                value.as_ref().map(|v| v.bits())
            );
        }
        let Some(d) = value else { continue };
        if d.is_zero() {
            continue;
        }
        work.minors += 1;
        acc = acc.gcd(&d);
    }
    if work.minors == 0 {
        return None;
    }
    let h = acc.magnitude().clone();
    for &i in &used {
        if !curve.is_identity(&curve.scalar_mul(&h, &fb.places[i].elem)) {
            if verbose {
                eprintln!("[lattice] h = {h} does not kill place {i}");
            }
            return None;
        }
    }
    Some((h, used, work))
}

/// Rows of `dense` (taken in `order`) that are independent modulo the prime
/// `q`, `ncols` of them, or `None` when the rank is lower.
fn independent_rows(
    dense: &[Vec<i64>],
    ncols: usize,
    q: u64,
    order: &[usize],
) -> Option<Vec<usize>> {
    let mulmod = |a: u64, b: u64| ((a as u128 * b as u128) % q as u128) as u64;
    let inv = |a: u64| {
        let (mut r, mut b, mut e) = (1u64, a, q - 2);
        while e > 0 {
            if e & 1 == 1 {
                r = mulmod(r, b);
            }
            b = mulmod(b, b);
            e >>= 1;
        }
        r
    };
    let mut basis: Vec<(usize, Vec<u64>)> = Vec::new();
    let mut chosen = Vec::new();
    for &ri in order {
        let mut v: Vec<u64> = dense[ri]
            .iter()
            .map(|&x| x.rem_euclid(q as i64) as u64)
            .collect();
        for (pc, b) in &basis {
            let f = v[*pc];
            if f == 0 {
                continue;
            }
            for k in 0..ncols {
                if b[k] != 0 {
                    v[k] = (v[k] + q - mulmod(f, b[k])) % q;
                }
            }
        }
        if let Some(pc) = v.iter().position(|&x| x != 0) {
            let s = inv(v[pc]);
            for x in v.iter_mut() {
                *x = mulmod(*x, s);
            }
            basis.push((pc, v));
            chosen.push(ri);
            if chosen.len() == ncols {
                return Some(chosen);
            }
        }
    }
    None
}

// ── Predictions ─────────────────────────────────────────────────────────

/// `I_k / p^k`, the share of monic polynomials of degree `k` that are
/// irreducible: `(1/k) Σ_{e|k} μ(e) p^{k/e − k}`, without forming `p^k`.
pub fn irreducible_density(k: usize, p: f64) -> f64 {
    let mut s = 0f64;
    for e in 1..=k {
        if k.is_multiple_of(e) {
            let mu = super::poly::mobius(e);
            if mu != 0 {
                s += mu as f64 * p.powf((k / e) as f64 - k as f64);
            }
        }
    }
    s / k as f64
}

/// Above this the place-level corrections of [`divisor_smooth_probability`]
/// are `O(1/p)` and the polynomial model is used.
const EXACT_MODEL_P: f64 = 16_777_216.0;

/// Probability that a random monic polynomial of degree `d` over `F_p` has
/// every irreducible factor of degree `≤ b` (exact count over `p^d`; `p`
/// may be any size).
pub fn smooth_probability(p: f64, d: usize, b: usize) -> f64 {
    if d == 0 || b >= d {
        return 1.0;
    }
    let mut c = vec![0f64; d + 1];
    c[0] = 1.0;
    for k in 1..=b {
        let dens = irreducible_density(k, p);
        let pk = p.powi(k as i32);
        let mut next = vec![0f64; d + 1];
        // term_t = C(I_k + t − 1, t) / p^{kt} = term_{t−1}·(I_k/p^k + (t−1)/p^k)/t
        let tmax = d / k;
        let mut terms = vec![1f64; tmax + 1];
        for t in 1..=tmax {
            terms[t] = terms[t - 1] * (dens + (t as f64 - 1.0) / pk) / t as f64;
        }
        for (j, slot) in next.iter_mut().enumerate() {
            let mut acc = 0f64;
            for (t, term) in terms.iter().enumerate().take(j / k + 1) {
                acc += c[j - k * t] * term;
            }
            *slot = acc;
        }
        c = next;
    }
    c[d].min(1.0)
}

/// Which relations a smoothness prediction is for.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SmoothKind {
    /// The canonical (reduced) representative of a random class: no
    /// conjugate pair `P + P̄`, more generally no full fibre `div(π)`.
    Walk,
    /// The residual zeros of `y − L`: at most one place above each `π`.
    Line,
}

/// Predicted probability that a degree-`d` divisor of the given kind is
/// supported on places of degree `≤ b`, on `y^m = F` over `F_p`.
///
/// A monic irreducible `π` of degree `k ∤`-dividing nothing in `F` carries
/// `g_k = gcd(m, p^k − 1)` places of degree `k` with probability `1/g_k`
/// (none otherwise). Divisors are counted by
/// `∏_k [(1 − [g_k = m] t^{mk}) / (1 − t^k)^{g_k}]^{P_k/g_k}` (walk) or
/// `∏_k (1 + g_k t^k/(1 − t^k))^{P_k/g_k}` (line residual), with `P_k` the
/// number of places of degree `k` — counted when `places` gives them,
/// `≈ I_k` (monic irreducibles) otherwise — and the probability is the
/// coefficient of `t^d` over degrees `≤ b` divided by that over all degrees.
/// At `m = 1` both reduce to [`smooth_probability`]. A model for planning,
/// compared with the measured rate in every report; not a bound.
pub fn divisor_smooth_probability(
    p: f64,
    m: u32,
    d: usize,
    b: usize,
    kind: SmoothKind,
    places: Option<&[usize]>,
) -> f64 {
    if d == 0 || b >= d {
        return 1.0;
    }
    if p > EXACT_MODEL_P {
        return smooth_probability(p, d, b);
    }
    let pf = p;
    let p = p as u64;
    let mut total_b = vec![0f64; d + 1];
    let mut total_all = vec![0f64; d + 1];
    for k in 1..=d {
        // g_k = gcd(m, p^k − 1).
        let mut pk_mod = 1u64;
        for _ in 0..k {
            pk_mod = pk_mod * (p % m as u64) % m as u64;
        }
        // Artin–Schreier in characteristic 2 (y² + hy = f): two places or
        // none above an unramified π, as for a Kummer extension of degree 2.
        let gk = if m == 2 && p.is_multiple_of(2) {
            2
        } else {
            gcd(m as u64, (pk_mod + m as u64 - 1) % m as u64).max(1)
        };
        let ik = Poly::count_monic_irreducibles(k, p) as f64;
        let pk = match places {
            Some(v) if k < v.len() && k <= b => v[k] as f64,
            _ => ik,
        };
        let e = pk / gk as f64;
        // log of the per-π factor, as a series in t (coefficients scaled by p^{-n}).
        let mut log = vec![0f64; d + 1];
        match kind {
            SmoothKind::Walk => {
                for j in 1..=d / k {
                    log[k * j] += gk as f64 * pf.powi(-((k * j) as i32)) / j as f64;
                }
                if m >= 2 && gk == m as u64 {
                    for j in 1..=d / (m as usize * k) {
                        let n = m as usize * k * j;
                        log[n] -= pf.powi(-(n as i32)) / j as f64;
                    }
                }
            }
            SmoothKind::Line => {
                let mut a = vec![0f64; d + 1];
                for j in 1..=d / k {
                    a[k * j] = gk as f64 * pf.powi(-((k * j) as i32));
                }
                for n in 1..=d {
                    let mut acc = n as f64 * a[n];
                    for i in 1..n {
                        acc -= i as f64 * log[i] * a[n - i];
                    }
                    log[n] = acc / n as f64;
                }
            }
        }
        for n in 0..=d {
            total_all[n] += e * log[n];
            if k <= b {
                total_b[n] += e * log[n];
            }
        }
    }
    let exp = |t: &[f64]| -> f64 {
        let mut ex = vec![0f64; d + 1];
        ex[0] = 1.0;
        for n in 1..=d {
            let mut acc = 0f64;
            for i in 1..=n {
                acc += i as f64 * t[i] * ex[n - i];
            }
            ex[n] = acc / n as f64;
        }
        ex[d]
    };
    let num = exp(&total_b);
    let den = exp(&total_all);
    if den > 0.0 {
        (num / den).clamp(0.0, 1.0)
    } else {
        0.0
    }
}

/// Estimated number of places of degree `≤ b` (one per monic irreducible
/// on average, plus the ramified ones, ignored here); may be infinite.
pub fn places_estimate(p: f64, b: usize) -> f64 {
    (1..=b)
        .map(|k| irreducible_density(k, p) * p.powi(k as i32))
        .sum()
}

/// One row of the bound plan.
#[derive(Clone, Debug, serde::Serialize)]
pub struct BoundCandidate {
    pub bound: usize,
    pub places_estimate: f64,
    /// Smoothness of a degree-`g` divisor (walk) and of the line residual.
    pub walk_smooth_probability: f64,
    pub line_smooth_probability: Option<f64>,
    /// Expected number of distinct lines `y − L(x)` (`deg L ≤ ℓ`) whose
    /// whole zero divisor lies on places of degree `≤ B`:
    /// `p^(ℓ+1) ·` P(a degree-`max(mℓ, n)` zero divisor splits).
    pub line_capacity: Option<f64>,
    /// Lines leave fewer points than a reduced divisor (`r < g`), their
    /// family is large enough (`≥ 2×` the relations needed) and they need
    /// fewer trials than the walk.
    pub use_lines: bool,
    pub predicted_trials: f64,
    /// `predicted_trials + places²/256`: the relation search against a
    /// proxy for the sparse solve. A heuristic for choosing `B`, not a cost
    /// model.
    pub score: f64,
    pub admissible: bool,
}

/// Shape of the line relations for [`plan_bounds`]: residual degree `r`,
/// interpolation degree `ℓ` and full zero-divisor degree `max(mℓ, n)`.
#[derive(Clone, Copy, Debug)]
pub struct LineShape {
    pub residual: usize,
    pub degree: usize,
    pub full_degree: usize,
}

/// Score `B = 1, 2, …` for a run; the admissible minimum is the plan.
#[allow(clippy::too_many_arguments)]
pub fn plan_bounds(
    p: f64,
    genus: u32,
    m: u32,
    lines: Option<LineShape>,
    extra: usize,
    anchors: usize,
    fb_cap: usize,
    max_bound: usize,
) -> Vec<BoundCandidate> {
    let g = genus as usize;
    let mut out = Vec::new();
    let mut enumeration = 0f64;
    for b in 1..=max_bound.max(1) {
        enumeration += p.powi(b as i32);
        let places = places_estimate(p, b);
        let walk = divisor_smooth_probability(p, m, g, b, SmoothKind::Walk, None);
        let line =
            lines.map(|l| divisor_smooth_probability(p, m, l.residual, b, SmoothKind::Line, None));
        let capacity = lines.map(|l| {
            // In logs: p^(ℓ+1) may overflow while the probability underflows.
            let prob = divisor_smooth_probability(p, m, l.full_degree, b, SmoothKind::Line, None);
            ((l.degree as f64 + 1.0) * p.ln() + prob.ln()).exp()
        });
        // Vertical relations cover about a 1/m share of the unknowns.
        let needed = places * (1.0 - 1.0 / m as f64) + extra as f64;
        let walk_trials = needed / walk;
        let line_trials =
            line.map(|lp| (needed - anchors as f64).max(1.0) / lp + anchors as f64 / walk);
        let use_lines = match (lines, line_trials, capacity) {
            (Some(l), Some(t), Some(c)) => l.residual < g && c >= 2.0 * needed && t < walk_trials,
            _ => false,
        };
        let trials = if use_lines {
            line_trials.unwrap_or(walk_trials)
        } else {
            walk_trials
        };
        let admissible =
            enumeration <= 1.0e8 && places <= fb_cap as f64 && places >= (g + 2) as f64;
        out.push(BoundCandidate {
            bound: b,
            places_estimate: places,
            walk_smooth_probability: walk,
            line_smooth_probability: line,
            line_capacity: capacity,
            use_lines,
            predicted_trials: trials,
            score: trials + places * places / 256.0,
            admissible,
        });
        if enumeration > 1.0e8 || places > fb_cap as f64 * 4.0 {
            break;
        }
    }
    out
}

/// Why no factor-base bound is admissible, with the predicted cost of the
/// smallest one.
fn ic_refusal<C: IndexCalculusCurveExt>(
    plan: &[BoundCandidate],
    prep: &Prepared<C>,
    cap: usize,
) -> String {
    let n_bits = prep.planted.as_ref().map(|pl| pl.n.bits());
    let rho_hint = match n_bits {
        Some(b) => format!(
            "; Pollard rho on the planted N of {b} bits needs about 2^{:.1} group operations \
             (ic hec rho)",
            rho_expected_ops(&prep.planted.as_ref().expect("planted").n, prep.m == 2).log2()
        ),
        None => String::new(),
    };
    match plan.first() {
        Some(c) => format!(
            "refused: index calculus over {} (q of {} bits), genus {}: the smallest factor \
             base (B = 1) has about 2^{:.1} places (cap {cap}) and needs about 2^{:.1} \
             relation trials{rho_hint}; give a smaller field, or --bound with --force",
            prep.curve.field().name(),
            prep.curve.field().bits(),
            prep.genus,
            c.places_estimate.log2(),
            c.predicted_trials.log2(),
        ),
        None => format!(
            "refused: no factor-base bound fits the cap of {cap} places over {} (q of {} \
             bits), genus {}{rho_hint}",
            prep.curve.field().name(),
            prep.curve.field().bits(),
            prep.genus
        ),
    }
}

fn chosen_bound(plan: &[BoundCandidate]) -> Option<usize> {
    plan.iter()
        .filter(|c| c.admissible)
        .min_by(|a, b| a.score.total_cmp(&b.score))
        .map(|c| c.bound)
}

// ── The run ─────────────────────────────────────────────────────────────

/// Parameters of a run.
#[derive(Clone, Debug)]
pub struct RunParams {
    pub bound: Option<usize>,
    pub relations: RelationSource,
    pub line_degree: Option<usize>,
    /// Keep only this many places (degree first): Gaudry's reduced base.
    pub fb_limit: usize,
    pub extra: usize,
    pub anchors: usize,
    pub max_trials: u64,
    pub branches: usize,
    pub seed: u64,
    pub replay: usize,
    pub index_calculus: bool,
    pub rho: bool,
    /// Factor-base cap for the automatic bound.
    pub fb_cap: usize,
    /// Factor-base cap when the order must come from the relation lattice.
    pub lattice_fb_cap: usize,
    /// Large places allowed per relation (0 = off): places of degree `≤ B`
    /// outside a reduced factor base, as extra columns.
    pub large_primes: usize,
    /// Refuse a relation-lattice instance whose prime subgroup has fewer
    /// bits (0 accepts any); [`run_spec`] redraws the curve instead.
    pub min_subgroup_bits: u32,
    /// Refuse a rho run whose predicted time (expected group operations
    /// times the measured cost of one) is above this many seconds.
    pub max_seconds: f64,
    /// Run even when the prediction is above the limits.
    pub force: bool,
    /// Let rho walk on Frobenius classes when the curve is defined over a
    /// subfield (`--no-frobenius` turns it off for the plain reference).
    pub frobenius: bool,
    /// Worker threads of the parallel relation search (0: every core).
    pub threads: usize,
    /// Use the byte engine and parallel walk when the curve qualifies
    /// (hyperelliptic over `F_{2^k}`, `k ≤ 8`, genus `≤ 63`).
    pub fast: bool,
    /// JSON-lines file the walk relations are appended to and resumed from.
    pub relations_file: Option<String>,
    /// A relation file of a solved run on the same curve, `D₁` and bound,
    /// and the logarithm `K` of its `D₂`: its relations become rows in
    /// `D₁` alone (`α + βK`), so a new target needs only a few fresh ones.
    pub reuse_relations: Option<String>,
    pub reuse_log: Option<BigUint>,
    /// Progress lines on stderr about every this many seconds (0: off).
    pub progress_seconds: f64,
    /// Fold the curve automorphism into the index-calculus columns
    /// (`--no-fold` turns it off). Ignored with a reduced factor base or
    /// large primes.
    pub fold: bool,
    /// Pohlig–Hellman solves a prime `q < 2^ph_bsgs_bits` (or `q < 5`) by
    /// baby-step giant-step, a larger one by a sub-run of the asked methods.
    pub ph_bsgs_bits: u32,
    /// Solve the relation system with the iterative Wiedemann solver instead
    /// of structured Gaussian elimination (`--wiedemann`). Diagnostic arm for
    /// the dense-core bottleneck; ignored with folding or large primes.
    pub wiedemann: bool,
    /// Restart the Enge–Gaudry walk before its accumulated support exceeds this
    /// many places (`--weight-cap`, 0 = the classic unbounded walk). Bounds each
    /// relation's row weight to about `weight_cap + genus`, shrinking the dense
    /// linear-algebra core at the cost of walk amortisation.
    pub weight_cap: usize,
    /// Reduced-factor-base exponent α for the `decomposition` source: keep
    /// about `q^α` of the ≈ `q` degree-1 places (`--decomp-fb-alpha`, `0` =
    /// off, the plain arm with every degree-1 place). The GTTD double-large-
    /// prime regime uses α = 2/3 (sweep 0.6, 0.7); combine with
    /// `--large-primes 1|2` so a decomposition with up to that many places
    /// outside the reduced base is still kept, through the shared large-prime
    /// columns. Ignored for every other relation source.
    pub decomp_fb_alpha: f64,
    /// Absolute reduced-factor-base size for the `decomposition` source
    /// (`--decomp-fb`, `0` = off); overrides `decomp_fb_alpha` when set.
    pub decomp_fb: usize,
}

impl Default for RunParams {
    fn default() -> Self {
        Self {
            bound: None,
            relations: RelationSource::Auto,
            line_degree: None,
            fb_limit: 0,
            extra: 24,
            anchors: 6,
            max_trials: 20_000_000,
            branches: 32,
            seed: 1,
            replay: 16,
            index_calculus: true,
            rho: false,
            fb_cap: 12_000,
            lattice_fb_cap: 600,
            large_primes: 0,
            min_subgroup_bits: 0,
            max_seconds: 3600.0,
            force: false,
            frobenius: true,
            threads: 0,
            fast: true,
            relations_file: None,
            reuse_relations: None,
            reuse_log: None,
            progress_seconds: 0.0,
            fold: true,
            ph_bsgs_bits: PH_BSGS_BITS,
            wiedemann: false,
            weight_cap: 0,
            decomp_fb_alpha: 0.0,
            decomp_fb: 0,
        }
    }
}

/// Largest `Σ_{d ≤ B} p^d` (monic polynomials enumerated to build the
/// factor base) a given `--bound` may cost without `--force`.
pub const ENUMERATION_CAP: f64 = 1.0e9;

/// Expected group operations of parallel-collision rho on a prime-order
/// subgroup of order `n`: `sqrt(π n / 2)`, divided by `sqrt 2` with the
/// negation map.
pub fn rho_expected_ops(n: &BigUint, negation_map: bool) -> f64 {
    let nf = big_to_f64(n);
    let base = (std::f64::consts::PI * nf / 2.0).sqrt();
    if negation_map {
        base / std::f64::consts::SQRT_2
    } else {
        base
    }
}

fn big_to_f64(n: &BigUint) -> f64 {
    let bits = n.bits();
    if bits <= 1000 {
        let shift = bits.saturating_sub(53);
        let top = (n >> shift).to_string().parse::<f64>().unwrap_or(0.0);
        top * 2f64.powi(shift as i32)
    } else {
        f64::INFINITY
    }
}

/// Seconds per group operation on this curve, from 64 additions.
fn seconds_per_op<C: JacobianGroup>(curve: &C, a: &C::Elem, b: &C::Elem) -> f64 {
    let t = Instant::now();
    let mut acc = a.clone();
    for _ in 0..64 {
        acc = curve.add(&acc, b);
    }
    std::hint::black_box(&acc);
    t.elapsed().as_secs_f64() / 64.0
}

/// The rho prediction for a planted instance; `Err` with the numbers when
/// it is above `params.max_seconds` and `params.force` is off.
fn rho_feasibility<C: IndexCalculusCurveExt>(
    curve: &C,
    planted: &Planted<C::Elem>,
    negation_map: bool,
    aut_order: u32,
    params: &RunParams,
) -> Result<Value, String> {
    let m = aut_order.max(1) as f64;
    let ops = rho_expected_ops(&planted.n, negation_map) / m.sqrt();
    let per_op = seconds_per_op(curve, &planted.d1, &planted.d2);
    // A class walk also applies the automorphism m times per step.
    let per_aut = if aut_order > 1 {
        let t = Instant::now();
        let mut e = planted.d1.clone();
        for _ in 0..16 {
            e = curve.frobenius(&e);
        }
        std::hint::black_box(&e);
        t.elapsed().as_secs_f64() / 16.0
    } else {
        0.0
    };
    let per_step = per_op + m * per_aut * if aut_order > 1 { 1.0 } else { 0.0 };
    let seconds = ops * per_step;
    let refused = seconds > params.max_seconds;
    let v = json!({
        "expected_group_ops": ops, "log2_expected_group_ops": ops.log2(),
        "seconds_per_group_op": per_op, "seconds_per_frobenius": per_aut,
        "class_size": if negation_map { 2.0 * m } else { m },
        "predicted_seconds": seconds,
        "limit_seconds": params.max_seconds, "over_limit": refused, "forced": refused && params.force,
        "model": "sqrt(pi N / 2) group operations, / sqrt 2 with the negation map, / sqrt m on Frobenius classes of order m; time per step = one group operation (64 additions measured) + m Frobenius applications",
    });
    if refused && !params.force {
        return Err(format!(
            "refused: Pollard rho on N of {} bits needs about 2^{:.1} group operations, \
             predicted {} at {:.2} us per operation (measured); the limit is {} \
             (--max-seconds); pass --force to run anyway",
            planted.n.bits(),
            ops.log2(),
            human_seconds(seconds),
            per_op * 1e6,
            human_seconds(params.max_seconds)
        ));
    }
    Ok(v)
}

/// `12.3 s`, `4.1 h`, `2.0e9 years`.
pub fn human_seconds(s: f64) -> String {
    if !s.is_finite() {
        "forever".into()
    } else if s < 120.0 {
        format!("{s:.1} s")
    } else if s < 7200.0 {
        format!("{:.1} min", s / 60.0)
    } else if s < 2.0 * 86400.0 {
        format!("{:.1} h", s / 3600.0)
    } else if s < 2.0 * 31_557_600.0 {
        format!("{:.1} days", s / 86400.0)
    } else {
        format!("{:.3e} years", s / 31_557_600.0)
    }
}

fn line_stats_add(acc: &mut LineStats, s: &LineStats) {
    acc.degree = s.degree;
    acc.residual_degree = s.residual_degree;
    acc.trials += s.trials;
    acc.smooth += s.smooth;
    acc.outside_factor_base += s.outside_factor_base;
    acc.duplicates += s.duplicates;
    acc.degenerate += s.degenerate;
    acc.exhausted |= s.exhausted;
    acc.stalled |= s.stalled;
}

#[derive(Default)]
struct WalkTotals {
    trials: u64,
    smooth: u64,
    duplicates: u64,
    walk_ops: u64,
    setup_ops: u64,
    walks: u64,
    exhausted: bool,
}

impl WalkTotals {
    fn add(&mut self, s: &super::ic::SearchStats) {
        self.trials += s.trials;
        self.smooth += s.smooth;
        self.duplicates += s.duplicates;
        self.walk_ops += s.walk_ops;
        self.setup_ops += s.setup_ops;
        self.walks += s.walks;
        self.exhausted |= s.exhausted;
    }

    fn json(&self) -> Value {
        json!({
            "trials": self.trials, "smooth": self.smooth, "duplicates": self.duplicates,
            "smooth_rate": if self.trials == 0 { 0.0 } else { self.smooth as f64 / self.trials as f64 },
            "walk_group_ops": self.walk_ops, "setup_group_ops": self.setup_ops,
            "walks": self.walks, "exhausted": self.exhausted
        })
    }
}

/// Model data for reports and plans.
pub fn shape_json<C: LineModel>(prep: &Prepared<C>) -> Value {
    let n = prep.curve.rhs_degree();
    let (ell, r) = best_line_degree(prep.m, n);
    json!({
        "model": prep.model.name(), "equation": prep.model.equation(),
        "plane_quartic": prep.model.plane_quartic(),
        "genus": prep.genus, "p": prep.p, "m": prep.m, "deg_f": n,
        "field": prep.curve.field().name(), "ext_degree": prep.curve.field().degree(),
        "q": prep.curve.field().q_big().to_string(),
        "modulus": (!prep.curve.field().is_prime_field()).then(|| prep.curve.field().modulus_coeffs()),
        "h": prep.curve.h_poly().map(|h| h.c.clone()),
        "curve": prep.description, "source": prep.source.name(),
        "line_degree": ell, "line_residual_degree": r,
        "lines_beat_walk": r < prep.genus as usize,
    })
}

fn ordered_factor_base<E: Clone>(fb: FactorBase<E>, limit: usize) -> FactorBase<E> {
    if limit == 0 || fb.len() <= limit {
        return fb;
    }
    let mut places = fb.places;
    places.sort_by(|a, b| {
        (a.degree, &a.key.pi.c, &a.key.r.c).cmp(&(b.degree, &b.key.pi.c, &b.key.r.c))
    });
    places.truncate(limit);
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

/// Cheap calibration of the decomposition cost model: field products
/// (`Fp::mul` and friends) per group addition (`c_J`) and per `decompose(.,1)`
/// call (`C_dec`). Both are otherwise only estimated, and every cost
/// prediction scales with them. Measured on the calling thread (deterministic
/// for these single-threaded phases) and `[pcc:unverified]`.
fn measure_decomp_constants<C: IndexCalculusCurve>(
    curve: &C,
    fb: &FactorBase<C::Elem>,
    d1: &C::Elem,
    n: &BigUint,
    rng: &mut impl RngCore,
) -> Value {
    if fb.is_empty() {
        return Value::Null;
    }
    // c_J: products per group addition.
    let mut acc = fb.places[0].elem.clone();
    let f0 = field_ops();
    let o0 = curve.group_ops();
    let add_samples = 128usize;
    for i in 0..add_samples {
        acc = curve.add(&acc, &fb.places[i % fb.len()].elem);
    }
    let add_ops = curve.group_ops() - o0;
    let add_muls = field_ops().since(f0).mul;
    let c_j = if add_ops > 0 {
        add_muls as f64 / add_ops as f64
    } else {
        0.0
    };
    // C_dec: products per decompose(.,1) call over random classes (the mix of
    // smooth and non-smooth a trial actually sees). The class setup is excluded
    // from the count: only the decompose call itself is measured.
    let g = curve.genus() as usize;
    let mut dec_muls = 0u64;
    let mut dec_smooth = 0usize;
    let dec_samples = 64usize;
    for _ in 0..dec_samples {
        let mut x = curve.identity();
        for _ in 0..g.max(1) {
            let idx = (rng.next_u64() as usize) % fb.len();
            x = curve.add(&x, &fb.places[idx].elem);
        }
        let a = random_below(rng, n);
        x = curve.add(&x, &curve.scalar_mul(&a, d1));
        let f = field_ops();
        if curve.decompose(&x, 1, rng).is_some() {
            dec_smooth += 1;
        }
        dec_muls += field_ops().since(f).mul;
    }
    let c_dec = dec_muls as f64 / dec_samples as f64;
    json!({
        "c_J_field_muls_per_jac_add": c_j,
        "c_J_add_samples": add_ops,
        "C_dec_field_muls_per_decompose": c_dec,
        "C_dec_samples": dec_samples,
        "C_dec_sampled_smooth_rate": dec_smooth as f64 / dec_samples as f64,
        "note": "measured field products per group add (c_J) and per decompose(.,1) trial \
                 (C_dec); the c_J*group_ops and C_dec*trials products estimate collection \
                 mulmods to pair with linear_algebra.stats.mulmods; [pcc:unverified]",
    })
}

/// Run index calculus (and optionally rho) on a prepared curve.
pub fn run<C: IndexCalculusCurveExt + ElemJson + Clone + fold::Foldable>(
    mut prep: Prepared<C>,
    params: &RunParams,
) -> Result<Value, String> {
    let t_all = Instant::now();
    let err = |e: HgError| e.to_string();
    // A composite (or tiny) subgroup order goes through Pohlig–Hellman.
    if prep.planted.as_ref().is_some_and(|pl| !solver_prime(&pl.n)) {
        return run_pohlig_hellman(prep, params, t_all);
    }
    // Refuse an infeasible rho before any other work.
    let rho_plan = match (&prep.planted, params.rho) {
        (Some(pl), true) => Some(rho_feasibility(
            &prep.curve,
            pl,
            prep.m == 2,
            aut_order(&prep, params),
            params,
        )?),
        _ => None,
    };
    if !params.index_calculus && prep.planted.is_some() {
        return run_rho_only(prep, params, rho_plan, t_all);
    }
    let mut rng = StdRng::seed_from_u64(params.seed ^ 0x1c_5eed);
    let g = prep.genus as usize;
    let p = prep.curve.field().q_f64();
    let deg_f = prep.curve.rhs_degree();
    let (ell_best, _) = best_line_degree(prep.m, deg_f);
    let ell = params.line_degree.unwrap_or(ell_best);
    let r_line = residual_degree(prep.m, deg_f, ell);
    let shape = LineShape {
        residual: r_line,
        degree: ell,
        full_degree: (prep.m as usize * ell).max(deg_f),
    };
    let need_lattice = prep.planted.is_none();
    let cap = if need_lattice {
        params.lattice_fb_cap
    } else {
        params.fb_cap
    };
    let plan = plan_bounds(
        p,
        prep.genus,
        prep.m,
        (params.relations != RelationSource::Walk).then_some(shape),
        params.extra,
        params.anchors,
        cap,
        g.max(2) + 2,
    );
    // True point decomposition forces the factor base to the degree-1 places
    // (B = 1): a relation is one reduced class that splits over them, so a
    // larger base would only make smoothness rarer.
    let is_decomp = params.relations == RelationSource::Decomposition;
    let mut bound = if is_decomp {
        1
    } else {
        match params.bound {
            Some(b) => {
                let enumeration: f64 = (1..=b as i32).map(|d| p.powi(d)).sum();
                if enumeration > ENUMERATION_CAP && !params.force {
                    return Err(format!(
                        "refused: --bound {b} over {} (q of {} bits) enumerates about 2^{:.1} \
                         monic polynomials for the factor base (about 2^{:.1} places; the limit \
                         is 2^{:.1}); pass --force to run anyway",
                        prep.curve.field().name(),
                        prep.curve.field().bits(),
                        enumeration.log2(),
                        places_estimate(p, b).log2(),
                        ENUMERATION_CAP.log2()
                    ));
                }
                b
            }
            None => chosen_bound(&plan).ok_or_else(|| ic_refusal(&plan, &prep, cap))?,
        }
    };
    // Auto: lines where the plan finds their family large enough and their
    // trials fewer than the walk's at this bound.
    let source = match params.relations {
        RelationSource::Auto if plan.iter().any(|c| c.bound == bound && c.use_lines) => {
            RelationSource::Lines
        }
        RelationSource::Auto => RelationSource::Walk,
        s => s,
    };
    let mut notes: Vec<String> = Vec::new();
    let mut fb = build_factor_base(&prep.curve, bound, &mut rng).map_err(err)?;
    if params.bound.is_none() && !is_decomp {
        // The plan assumes about one place per monic irreducible; a special
        // curve (y^2 = x^(2g+1) + a over a small p, say) can have far fewer.
        for _ in 0..3 {
            if fb.len() >= 2 * (g + 2) {
                break;
            }
            let Ok(bigger) = build_factor_base(&prep.curve, bound + 1, &mut rng) else {
                break;
            };
            if bigger.len() > cap {
                break;
            }
            notes.push(format!(
                "raised B from {bound} to {}: only {} places of degree <= {bound}",
                bound + 1,
                fb.len()
            ));
            bound += 1;
            fb = bigger;
        }
    }
    let mut report = json!({
        "schema_version": 1, "schema": "ic.hec.run/v1", "operation": "hec-run",
        "shape": shape_json(&prep), "seed": prep.seed, "run_seed": params.seed,
        "pcc": "unverified",
    });

    // Factor base.
    let t = Instant::now();
    let ops0 = prep.curve.group_ops();
    let fb_full = fb.len();
    // The decomposition source may use the GTTD reduced base: keep about
    // `q^α` (or an absolute `--decomp-fb`) of the degree-1 places (degree-first,
    // so deterministic) and let the shared large-prime columns admit the rest.
    // The plain arm (α = 0, decomp_fb = 0) keeps every place.
    let decomp_fb_target = if is_decomp {
        if params.decomp_fb > 0 {
            Some(params.decomp_fb)
        } else if params.decomp_fb_alpha > 0.0 {
            let q = prep.curve.field().q_f64();
            Some((q.powf(params.decomp_fb_alpha).ceil() as usize).max(g + 2))
        } else {
            None
        }
    } else {
        None
    };
    let fb_limit_eff = match decomp_fb_target {
        Some(t) if t < fb_full => t,
        _ => params.fb_limit,
    };
    let fb = ordered_factor_base(fb, fb_limit_eff);
    let mut by_degree = vec![0usize; bound + 1];
    for place in &fb.places {
        by_degree[place.degree] += 1;
    }
    let fb_seconds = t.elapsed().as_secs_f64();
    let fb_ops = prep.curve.group_ops() - ops0;
    if fb.len() < 2 {
        return Err(format!(
            "the factor base at bound {bound} has {} place(s); raise --bound",
            fb.len()
        ));
    }

    // Homogeneous relations: vertical, then lines (or the order-mode walk).
    let t_rel = Instant::now();
    let ops_rel0 = prep.curve.group_ops();
    // Decomposition relations each tie D₁/D₂ (they carry α, β), so they are
    // all "anchored"; the homogeneous vertical relations are not used, keeping
    // the instrument exactly one sparse row per successful decomposition.
    let mut homogeneous = if is_decomp {
        Vec::new()
    } else {
        vertical_relations(&prep.curve, &fb)
    };
    let vertical = homogeneous.len();
    let mut line_totals = LineStats::default();
    let mut walk_totals = WalkTotals::default();
    let mut anchor_rows: Vec<Relation> = Vec::new();
    let mut line_seen: HashSet<Vec<(usize, i64)>> = HashSet::new();
    let line_params = LineParams {
        degree: Some(ell),
        prescribed_max_degree: bound,
        max_trials: params.max_trials,
    };
    let ic_params = IcParams {
        extra_relations: params.extra,
        branches: params.branches,
        max_trials: params.max_trials,
        restart_every: 8,
        weight_cap: params.weight_cap,
        seed: params.seed,
    };
    let target = fb.len() + params.extra;

    // Order from the relation lattice when the source did not fix it.
    let mut order_json = Value::Null;
    if need_lattice {
        if fb.len() > params.lattice_fb_cap {
            return Err(format!(
                "the group order is unknown and the factor base ({} places) is above the \
                 relation-lattice cap ({}); give --order, a smaller --bound or a smaller --p",
                fb.len(),
                params.lattice_fb_cap
            ));
        }
        let t_order = Instant::now();
        let mut h: Option<(BigUint, Vec<usize>, LatticeWork)> = None;
        for round in 0..6 {
            let want = target + round * (fb.len() / 4 + 8);
            if homogeneous.len() < want {
                let more = want - homogeneous.len();
                // Lines whatever the DLP source: their rows are short, which
                // keeps the determinants of the sampled minors small.
                if params.relations != RelationSource::Walk && !line_totals.stalled {
                    let (rels, stats) = collect_line_relations(
                        &prep.curve,
                        &fb,
                        more,
                        &line_params,
                        &mut line_seen,
                        None,
                        &mut rng,
                    )
                    .map_err(err)?;
                    line_stats_add(&mut line_totals, &stats);
                    homogeneous.extend(rels);
                    if stats.exhausted && !stats.stalled {
                        break;
                    }
                }
                if params.relations == RelationSource::Walk
                    || (line_totals.stalled && homogeneous.len() < want)
                {
                    let more = want.saturating_sub(homogeneous.len());
                    let (rels, stats) =
                        collect_relations(&prep.curve, &fb, None, more, &ic_params, &mut rng)
                            .map_err(err)?;
                    walk_totals.add(&stats);
                    homogeneous.extend(rels);
                    if stats.exhausted {
                        break;
                    }
                }
            }
            if let Some(found) =
                lattice_multiple(&prep.curve, &fb, &homogeneous, params.seed ^ round as u64)
            {
                h = Some(found);
                break;
            }
        }
        let (h, used, lattice) = h.ok_or(
            "the relation lattice did not give a certified multiple of #<FB> within the trial budget",
        )?;
        let curve = &prep.curve;
        let fbr = &fb;
        let gg = prep.genus as usize;
        let planted = plant_from_order(
            curve,
            &h,
            |rng| {
                // R inside the subgroup generated by the places h annihilates.
                let mut acc = curve.identity();
                for _ in 0..gg.max(2) + 1 {
                    let i = used[(rng.next_u64() as usize) % used.len()];
                    acc = curve.add(&acc, &fbr.places[i].elem);
                }
                acc
            },
            &mut rng,
        )?;
        if planted.n.bits() < params.min_subgroup_bits as u64 {
            return Err(format!(
                "subgroup too small: N = {} has {} bits, below {}",
                planted.n,
                planted.n.bits(),
                params.min_subgroup_bits
            ));
        }
        prep.order = Some(h.clone());
        prep.order_source = Some(
            "relation lattice: gcd of sampled minors, checked to annihilate every factor-base place \
             (a multiple of the exponent of <FB>, not #Jac)",
        );
        prep.planted = Some(planted);
        order_json = json!({
            "seconds": t_order.elapsed().as_secs_f64(), "relations": homogeneous.len(),
            "columns": used.len(), "minors": lattice.minors, "crt_primes": lattice.primes,
            "annihilation_checks": used.len(),
        });
        notes.push(
            "group order from the relation lattice: D1 is drawn inside the subgroup the factor \
             base generates; every factor-base place was checked to be killed by h"
                .into(),
        );
    }
    let planted = prep.planted.clone().expect("planted by now");
    let n_ok = solver_prime(&planted.n);
    report["group"] = json!({
        "order": prep.order.as_ref().map(|h| h.to_string()),
        "order_bits": prep.order.as_ref().map(|h| h.bits()),
        "order_source": prep.order_source,
        "order_phase": order_json,
        "n": planted.n.to_string(), "n_bits": planted.n.bits(),
    });
    report["instance"] = json!({
        "d1": prep.curve.elem_json(&planted.d1),
        "d2": prep.curve.elem_json(&planted.d2),
        "planted_k": planted.k.as_ref().map(|k| k.to_string()),
    });
    report["plan"] = json!({
        "relation_source": source.name(), "relation_source_requested": params.relations.name(),
        "bound": bound, "bound_source": if params.bound.is_some() { "given" } else { "auto" },
        "line_degree": ell, "line_residual_degree": r_line, "walk_degree": g,
        "candidates": plan,
    });
    if !params.index_calculus {
        report["index_calculus"] = Value::Null;
    } else {
        if !n_ok {
            return Err(
                "the subgroup order must be a prime 5 <= N < 2^256 for index calculus".into(),
            );
        }
        let mut solve_stats: Option<SparseStats> = None;
        let mut la_seconds = 0f64;
        let mut x: Option<BigUint> = None;
        let mut rounds = 0;
        let mut anchors_wanted = params.anchors.max(2);
        let lp_reg_base = fb.len();
        let mut lp_reg = LargePrimes::new(lp_reg_base, params.large_primes);
        let lp_on = params.large_primes > 0;
        // Fold the curve automorphism into the columns when it applies: the
        // full factor base (no reduced base, no large primes), folding on.
        // The recovered logarithm is verified regardless, so an invalid
        // fold cannot pass.
        //
        // Folding halves (hyperelliptic) or thirds/quarters (plane quartics)
        // the unknown count, so proportionally fewer relations are needed.
        // Measured (genus 3, paired A/B, A/A noise floor 1-3.5%): for the
        // line-relation plane quartics, where relation collection dominates
        // the wall, this is a verified ~1.2x total-time speed-up (picard;
        // smaller on quartic-y4). For walk relations (hyperelliptic), the
        // cost is the dense linear-algebra core, which is the irreducible
        // relation tangle at ~8.5% of the factor base regardless of q and is
        // not shrunk by the involution's ±1 relabelling, so folding there is
        // null-to-mixed (mean op-count ratio ~1.0, seed-dependent). The
        // automatic fold is therefore enabled only for the collection-bound
        // line-relation regime; `--no-fold` disables it. `[pcc:unverified]`.
        let fold_plan = if params.fold
            && !lp_on
            && params.fb_limit == 0
            && source == RelationSource::Lines
        {
            fold::build_fold(&prep.curve, &fb, &planted.n, &planted.d1)
        } else {
            None
        };
        // Unknowns the solve must determine: folded representatives, else
        // the full factor base. The relation target follows this count, so
        // a fold collects proportionally fewer relations. Vertical
        // relations fold to the trivial `Σλ^i = 0`, so when folding they
        // are added back to the target (they no longer constrain).
        let solve_cols = fold_plan.as_ref().map(|p| p.reps).unwrap_or(fb.len());
        let fold_dead_rows = if fold_plan.is_some() { vertical } else { 0 };
        let mut target_now = solve_cols + params.extra + fold_dead_rows;
        // The large-prime decomposition arm needs the off-base places to
        // recur before the structured solver can recombine them, so it may
        // take several collection rounds and a higher ceiling than the walk.
        let max_rounds = if is_decomp && lp_on {
            24
        } else if lp_on {
            12
        } else {
            5
        };
        // Pipeline-level dedup for the decomposition collector: each call keeps
        // only its own `seen`, but column indices are stable across calls
        // because the factor base and the large-prime registry persist, so the
        // sorted coefficient vector identifies a class across rounds.
        let mut decomp_seen: HashSet<Vec<(usize, i64)>> = HashSet::new();
        // Stated relation ceiling for the large-prime decomposition arm: three
        // times the full degree-1 base. If the system still does not solve by
        // then, the outcome is a measured negative, not a reason to collect
        // without end.
        let decomp_rel_cap = 3 * fb_full;
        // Fast parallel walk (hyperelliptic over small binary fields) and
        // its relation checkpoint.
        let fast_params = FastWalkParams {
            threads: params.threads,
            checkpoint: params.relations_file.as_ref().map(std::path::PathBuf::from),
            progress_seconds: params.progress_seconds,
        };
        let fast_engine = if params.fast {
            prep.curve.fast_engine()
        } else {
            None
        };
        let use_fast = fast_engine.is_some();
        let mut walk_seen: HashSet<Vec<(usize, i64)>> = HashSet::new();
        let header = checkpoint_header(
            &prep.description,
            &planted.n,
            &prep.curve.elem_json(&planted.d1),
            &prep.curve.elem_json(&planted.d2),
            bound,
        );
        let mut resumed = 0usize;
        if let Some(path) = &params.relations_file {
            if !use_fast {
                return Err(
                    "usage: --relations-file needs the fast walk (hyperelliptic over F_2^k, k <= 8, \
                     without --no-fast)"
                        .into(),
                );
            }
            let (rels, skipped) = load_checkpoint(
                std::path::Path::new(path),
                &header,
                prep.curve.field(),
                &fb,
                lp_on.then_some(&mut lp_reg),
                &mut walk_seen,
            )?;
            resumed = rels.len();
            if resumed > 0 || skipped > 0 {
                notes.push(format!(
                    "resumed {resumed} relations from {path} ({skipped} unreadable lines skipped)"
                ));
            }
            anchor_rows.extend(rels);
        }
        let mut reused = 0usize;
        if let Some(path) = &params.reuse_relations {
            let k_old = params.reuse_log.as_ref().ok_or(
                "usage: --reuse-relations needs --reuse-log (the logarithm of that file's D2)",
            )?;
            let k_old = k_old % &planted.n;
            let file_header = read_checkpoint_header(std::path::Path::new(path))?;
            for key in ["schema", "curve", "n", "d1", "bound"] {
                if file_header[key] != header[key] {
                    return Err(format!(
                        "usage: {path} was collected for another curve, base or bound ({key} differs)"
                    ));
                }
            }
            let old_d2 = prep.curve.scalar_mul(&k_old, &planted.d1);
            if prep.curve.elem_json(&old_d2) != file_header["d2"] {
                return Err(format!(
                    "usage: --reuse-log does not give the D2 of {path} (K·D1 differs from it)"
                ));
            }
            let mut old_header = header.clone();
            old_header["d2"] = file_header["d2"].clone();
            let (rels, skipped) = load_checkpoint(
                std::path::Path::new(path),
                &old_header,
                prep.curve.field(),
                &fb,
                lp_on.then_some(&mut lp_reg),
                &mut walk_seen,
            )?;
            reused = rels.len();
            for mut r in rels {
                // Σ c·P = α D₁ + β D₂' = (α + βK) D₁.
                r.alpha = (&r.alpha + &r.beta * &k_old) % &planted.n;
                r.beta = BigUint::zero();
                anchor_rows.push(r);
            }
            anchors_wanted = anchors_wanted.max(8);
            notes.push(format!(
                "reused {reused} relations of {path} as rows in D1 alone (its D2 = K·D1 checked; \
                 {skipped} unreadable lines skipped)"
            ));
        }
        while rounds < max_rounds {
            rounds += 1;
            if is_decomp {
                // True point decomposition: one sparse relation per successful
                // 1-smooth class R = a·D₁ + b·D₂. The plain arm collects to the
                // slack target and solves with Wiedemann. The reduced-base /
                // large-prime arm (GTTD, --decomp-fb-alpha + --large-primes)
                // needs the off-base degree-1 places to RECUR so the structured
                // solver's singleton elimination can recombine them: with
                // ~q^α base columns and a pool of ~q off-base places, a relation
                // count near the base size leaves almost every large prime a
                // singleton (every row is then peeled and nothing solves). So
                // collect in rounds until the row count clears the realised
                // large-prime column count by a base-sized margin, the collector
                // exhausts the reachable classes, or the stated relation cap is
                // reached; the outer loop then solves and, on failure, enlarges
                // the target and retries.
                let margin = 2 * fb.len() + params.extra;
                loop {
                    let have = anchor_rows.len();
                    let want = if lp_on {
                        (lp_reg.columns() + margin)
                            .max(target_now)
                            .min(decomp_rel_cap)
                    } else {
                        target_now
                    };
                    if have >= want {
                        break;
                    }
                    let mut round_ic = ic_params.clone();
                    round_ic.seed = walk_stream_seed(params.seed, rounds, have);
                    let (rels, stats) = collect_relations_decomp(
                        &prep.curve,
                        &fb,
                        &planted.d1,
                        &planted.d2,
                        &planted.n,
                        want - have,
                        &round_ic,
                        lp_on.then_some(&mut lp_reg),
                        &mut rng,
                    )
                    .map_err(err)?;
                    let exhausted = stats.exhausted;
                    walk_totals.add(&stats);
                    let before = anchor_rows.len();
                    for r in rels {
                        if decomp_seen.insert(r.coeffs.clone()) {
                            anchor_rows.push(r);
                        }
                    }
                    let added = anchor_rows.len() - before;
                    // The plain arm has a fixed column set, so one pass reaches
                    // the target. The large-prime arm re-evaluates `want` because
                    // collecting revealed new columns; stop when the collector
                    // runs dry or the cap is hit.
                    if !lp_on || exhausted || added == 0 || anchor_rows.len() >= decomp_rel_cap {
                        break;
                    }
                }
            } else {
            if source == RelationSource::Lines && !line_totals.stalled {
                {
                    let want = target_now.saturating_sub(anchors_wanted);
                    if homogeneous.len() < want {
                        let (rels, stats) = collect_line_relations(
                            &prep.curve,
                            &fb,
                            want - homogeneous.len(),
                            &line_params,
                            &mut line_seen,
                            lp_on.then_some(&mut lp_reg),
                            &mut rng,
                        )
                        .map_err(err)?;
                        line_stats_add(&mut line_totals, &stats);
                        homogeneous.extend(rels);
                        if stats.stalled {
                            notes.push(format!(
                                "the family of lines ran out after {} relations (every new \
                                 smooth line was a duplicate); the walk fills the rest",
                                homogeneous.len()
                            ));
                        }
                    }
                }
            }
            let have = homogeneous.len() + anchor_rows.len();
            // Rows that involve D₂ (reused rows are in D₁ alone).
            let fresh = anchor_rows.len() - reused;
            let walk_needed = match source {
                RelationSource::Lines if !line_totals.stalled => {
                    anchors_wanted.saturating_sub(fresh)
                }
                _ => target_now
                    .saturating_sub(have)
                    .max(anchors_wanted.saturating_sub(fresh)),
            };
            if walk_needed > 0 {
                // The fast walk restarts its worker streams from the seed on
                // every call: a later round, or a run resumed from a relation
                // file, takes fresh streams so that it does not repeat walks
                // whose relations are already in hand.
                let mut round_ic = ic_params.clone();
                round_ic.seed = walk_stream_seed(params.seed, rounds, resumed);
                let fast_result = if use_fast {
                    prep.curve.collect_dlp_fast(
                        &fb,
                        &planted.d1,
                        &planted.d2,
                        &planted.n,
                        walk_needed,
                        &round_ic,
                        &fast_params,
                        lp_on.then_some(&mut lp_reg),
                        &mut walk_seen,
                        Some(&header),
                    )
                } else {
                    None
                };
                let (rels, stats) = match fast_result {
                    Some(r) => r.map_err(err)?,
                    None => collect_relations_lp(
                        &prep.curve,
                        &fb,
                        Some((&planted.d1, &planted.d2, &planted.n)),
                        walk_needed,
                        &ic_params,
                        lp_on.then_some(&mut lp_reg),
                        &mut rng,
                    )
                    .map_err(err)?,
                };
                walk_totals.add(&stats);
                anchor_rows.extend(rels);
            }
            }
            let mut all = homogeneous.clone();
            all.extend(anchor_rows.iter().cloned());
            let t_la = Instant::now();
            // Decomposition rows are sparse by construction, so the plain arm
            // (no large primes) uses the iterative Wiedemann solver with no
            // dense core; the large-prime arm keeps structured elimination,
            // whose singleton filtering recombines the large-prime columns.
            let solved = if (params.wiedemann || is_decomp) && fold_plan.is_none() && !lp_on {
                solve_log_wiedemann(&all, lp_reg.columns(), &planted.n)
            } else {
                match &fold_plan {
                    Some(plan) => match fold::fold_relations(&all, plan, &planted.n) {
                        Ok(w) => solve_log_sparse_weighted(&w, plan.reps, &planted.n),
                        Err(_) => solve_log_sparse(&all, lp_reg.columns(), &planted.n),
                    },
                    None => solve_log_sparse(&all, lp_reg.columns(), &planted.n),
                }
            };
            la_seconds += t_la.elapsed().as_secs_f64();
            solve_stats = Some(solved.stats.clone());
            if let Some(v) = solved.x {
                if prep.curve.scalar_mul(&v, &planted.d1) == planted.d2 {
                    x = Some(v);
                    break;
                }
                notes.push(format!(
                    "round {rounds}: solution failed verification; collecting more relations"
                ));
            }
            if walk_totals.exhausted || (line_totals.exhausted && !line_totals.stalled) {
                break;
            }
            if is_decomp && lp_on {
                // The inner loop already chased the large-prime columns; a
                // failed solve means more recurrence is needed, so raise the
                // target toward the cap. Once there, stop — this is a measured
                // negative, not a reason to keep collecting.
                if anchor_rows.len() >= decomp_rel_cap {
                    break;
                }
                target_now = (anchor_rows.len() + fb.len()).min(decomp_rel_cap);
            } else {
                target_now += if lp_on {
                    fb.len() / 4 + 16
                } else {
                    solve_cols / 8 + 16
                };
            }
            anchors_wanted *= 2;
        }
        let rel_seconds = t_rel.elapsed().as_secs_f64() - la_seconds;
        // The fast walk counts its group operations itself.
        let rel_ops =
            prep.curve.group_ops() - ops_rel0 + if use_fast { walk_totals.walk_ops } else { 0 };
        // Replay a sample of the rows in the group.
        let ops_replay0 = prep.curve.group_ops();
        let mut replayed = 0usize;
        let mut replay_failures = 0usize;
        let pick = |len: usize, want: usize| -> Vec<usize> {
            if len <= want {
                (0..len).collect()
            } else {
                (0..want).map(|i| i * len / want).collect()
            }
        };
        let column_elem = |i: usize| -> Option<C::Elem> {
            if i < fb.len() {
                Some(fb.places[i].elem.clone())
            } else {
                lp_reg
                    .keys
                    .get(i - fb.len())
                    .map(|key| prep.curve.place_element(key))
            }
        };
        for i in pick(homogeneous.len(), params.replay) {
            replayed += 1;
            if !relation_holds_with(&prep.curve, &homogeneous[i], None, column_elem) {
                replay_failures += 1;
            }
        }
        for i in pick(anchor_rows.len(), params.replay.div_ceil(2)) {
            replayed += 1;
            if !relation_holds_with(
                &prep.curve,
                &anchor_rows[i],
                Some((&planted.d1, &planted.d2)),
                column_elem,
            ) {
                replay_failures += 1;
            }
        }
        let replay_ops = prep.curve.group_ops() - ops_replay0;
        let verified = x.is_some() && replay_failures == 0;
        // Mean row weight over every relation that entered the solve (factor-base
        // nonzeros per row; the D₁/D₂ targets live in α, β, i.e. one further
        // solver column for an anchored row). For decomposition this is the
        // ≈ g + (large primes) figure the plan predicts.
        let total_rows = homogeneous.len() + anchor_rows.len();
        let row_weight_sum: usize = homogeneous
            .iter()
            .chain(anchor_rows.iter())
            .map(|r| r.coeffs.len())
            .sum();
        let mean_row_weight = if total_rows > 0 {
            row_weight_sum as f64 / total_rows as f64
        } else {
            0.0
        };
        let measured_line_rate = line_totals.smooth_rate();
        let predicted = plan.iter().find(|c| c.bound == bound);
        // The decomposition oracle splits a class over EVERY degree-1 place,
        // not only the (reduced) factor base, so its smoothness prediction must
        // use the full degree-1 count; `by_degree` counts the reduced columns
        // and would understate the rate by orders of magnitude (the reduced-base
        // arm's measured rate is the full-base split rate followed by the
        // large-prime filter).
        let pred_by_degree: Vec<usize> = if is_decomp && by_degree.len() > 1 {
            let mut v = by_degree.clone();
            v[1] = fb_full;
            v
        } else {
            by_degree.clone()
        };
        let from_places_walk =
            divisor_smooth_probability(p, prep.m, g, bound, SmoothKind::Walk, Some(&pred_by_degree));
        let from_places_line = divisor_smooth_probability(
            p,
            prep.m,
            r_line,
            bound,
            SmoothKind::Line,
            Some(&by_degree),
        );
        report["factor_base"] = json!({
            "bound": bound, "size": fb.len(), "size_before_limit": fb_full,
            "limit": params.fb_limit, "by_degree": by_degree,
            "seconds": fb_seconds, "group_ops": fb_ops,
        });
        report["relations"] = json!({
            "source": source.name(), "vertical": vertical,
            "homogeneous": homogeneous.len(), "anchored": anchor_rows.len(),
            "total": homogeneous.len() + anchor_rows.len(),
            "lines": if line_totals.trials > 0 { serde_json::to_value(&line_totals).unwrap() } else { Value::Null },
            "line_smooth_rate": measured_line_rate,
            "line_smooth_rate_predicted": predicted.and_then(|c| c.line_smooth_probability),
            "line_smooth_rate_predicted_from_places": from_places_line,
            "walk": walk_totals.json(),
            "mean_row_weight": mean_row_weight,
            "walk_engine": fast_engine.clone().unwrap_or_else(|| "generic (single thread)".into()),
            "walk_threads": if use_fast { fast_params.worker_count() } else { 1 },
            "resumed_from_file": resumed,
            "reused_from_file": reused,
            "walk_smooth_rate_predicted": predicted.map(|c| c.walk_smooth_probability),
            "walk_smooth_rate_predicted_from_places": from_places_walk,
            "replayed_in_group": replayed, "replay_failures": replay_failures,
            "seconds": rel_seconds, "group_ops": rel_ops, "replay_group_ops": replay_ops,
        });
        report["decomposition"] = if is_decomp {
            let mut crng = StdRng::seed_from_u64(params.seed ^ 0xdec0_0de0);
            let constants =
                measure_decomp_constants(&prep.curve, &fb, &planted.d1, &planted.n, &mut crng);
            let trials = walk_totals.trials;
            let successes = walk_totals.smooth;
            json!({
                "note": "true point decomposition: each relation is one reduced class \
                         R = a*D1 + b*D2 that splits over the degree-1 factor base \
                         (Sum P_i = a*D1 + b*D2); no walk accumulation",
                "factor_base_full": fb_full,
                "factor_base_reduced": fb.len(),
                "fb_alpha": params.decomp_fb_alpha,
                "fb_absolute": params.decomp_fb,
                "reduced_base": fb.len() < fb_full,
                "large_primes_per_relation": params.large_primes,
                "trials": trials,
                "successes": successes,
                "success_rate": if trials > 0 { successes as f64 / trials as f64 } else { 0.0 },
                // Predicted over the FULL degree-1 base (what the oracle splits
                // over); the reduced-base columns the large-prime filter keeps
                // are a separate step. The `relations.walk_smooth_rate_predicted
                // _from_places` field now carries this same corrected value.
                "smooth_rate_predicted": from_places_walk,
                "relations_by_large_prime_count": lp_reg.accepted_by_count,
                "large_prime_columns": lp_reg.keys.len(),
                "relations_collected": anchor_rows.len(),
                "duplicates": walk_totals.duplicates,
                "mean_row_weight": mean_row_weight,
                "collection_group_ops": rel_ops,
                "setup_group_ops": walk_totals.setup_ops,
                "linear_algebra_mulmods": solve_stats.as_ref().map(|s| s.mulmods),
                "constants": constants,
            })
        } else {
            Value::Null
        };
        report["large_primes"] = if lp_on {
            json!({
                "max_per_relation": params.large_primes,
                "columns": lp_reg.keys.len(),
                "accepted_by_count": lp_reg.accepted_by_count,
                "note": "large places are extra columns; singleton filtering drops unmatched partial relations and the elimination combines the rest",
            })
        } else {
            Value::Null
        };
        report["fold"] = match &fold_plan {
            Some(plan) => json!({
                "applied": true,
                "automorphism_order": plan.order,
                "lambda_bits": plan.lambda.bits(),
                "original_columns": plan.original_columns,
                "representative_columns": plan.reps,
                "column_reduction": if plan.reps > 0 {
                    plan.original_columns as f64 / plan.reps as f64
                } else { 0.0 },
                "orbit_histogram": plan.orbit_hist,
                "note": "y_{sigma^i P} = lambda^i y_P; each automorphism orbit folds to one column",
            }),
            None => json!({"applied": false}),
        };
        let solver_name = if (params.wiedemann || is_decomp) && fold_plan.is_none() && !lp_on {
            "iterative Wiedemann mod N (no fill, matrix-vector products)"
        } else if solve_stats.as_ref().is_some_and(|s| s.wiedemann_dim > 0) {
            "structured Gaussian elimination mod N, Wiedemann finish"
        } else {
            "structured Gaussian elimination mod N, dense core"
        };
        report["linear_algebra"] = json!({
            "solver": solver_name,
            "rounds": rounds, "seconds": la_seconds, "stats": solve_stats,
        });
        report["index_calculus"] = json!({
            "recovered": x.as_ref().map(|v| v.to_string()),
            "verified": verified,
            "matches_planted": x.as_ref().zip(planted.k.as_ref()).map(|(v, k)| v == k),
            "group_ops": fb_ops + rel_ops,
            "trials": line_totals.trials + walk_totals.trials,
        });
        if replay_failures > 0 {
            notes.push(format!(
                "{replay_failures} replayed relation(s) failed in the group"
            ));
        }
    }
    report["rho"] = if params.rho {
        rho_section(&prep, &planted, params, rho_plan)?
    } else {
        Value::Null
    };
    let ic_ok = !params.index_calculus || report["index_calculus"]["verified"] == true;
    let rho_ok = !params.rho || report["rho"]["verified"] == true;
    report["status"] = json!(if ic_ok && rho_ok {
        "complete"
    } else {
        "failed"
    });
    report["seconds_total"] = json!(t_all.elapsed().as_secs_f64());
    report["notes"] = json!(notes);
    Ok(report)
}

/// `n = ∏ q^e`, every prime found (trial division and Brent rho), or `None`.
fn factor_order(n: &BigUint) -> Option<Vec<(BigUint, u32)>> {
    let mut rest = n.clone();
    let mut out = Vec::new();
    for q in prime_factors(n) {
        let mut e = 0u32;
        while (&rest % &q).is_zero() {
            rest /= &q;
            e += 1;
        }
        out.push((q, e));
    }
    rest.is_one().then(|| {
        out.sort();
        out
    })
}

/// Largest prime solved by baby-step giant-step inside Pohlig–Hellman.
const PH_BSGS_MAX: u64 = 1 << 24;

/// Default for [`RunParams::ph_bsgs_bits`].
pub const PH_BSGS_BITS: u32 = 24;

/// `log_g t` in a subgroup of prime order `q < 2^b` by baby-step
/// giant-step; `None` when `t ∉ ⟨g⟩`.
fn bsgs<C: JacobianGroup>(curve: &C, g: &C::Elem, t: &C::Elem, q: u64) -> Option<u64> {
    let m = ((q as f64).sqrt().ceil() as u64).max(1);
    let mut table: HashMap<C::Elem, u64> = HashMap::with_capacity(m as usize);
    let mut cur = curve.identity();
    for j in 0..m {
        table.entry(cur.clone()).or_insert(j);
        cur = curve.add(&cur, g);
    }
    // giant = −m·g
    let giant = curve.neg(&curve.scalar_mul(&BigUint::from(m), g));
    let mut gamma = t.clone();
    for i in 0..=m {
        if let Some(&j) = table.get(&gamma) {
            return Some((i * m + j) % q);
        }
        gamma = curve.add(&gamma, &giant);
    }
    None
}

/// `x` with `x ≡ r_i (mod m_i)`, pairwise coprime moduli.
fn crt(parts: &[(BigUint, BigUint)]) -> BigUint {
    use num_bigint::BigInt;
    use num_integer::Integer;
    let mut x = BigInt::zero();
    let mut m = BigInt::one();
    for (r, mi) in parts {
        let (r, mi) = (BigInt::from(r.clone()), BigInt::from(mi.clone()));
        // x + m·t ≡ r (mod mi)
        let e = m.extended_gcd(&mi);
        let inv = e.x.mod_floor(&mi);
        let t = ((&r - &x) * inv).mod_floor(&mi);
        x += &m * t;
        m *= mi;
        x = x.mod_floor(&m);
    }
    x.to_biguint().expect("non-negative")
}

/// Pohlig–Hellman on the planted (or supplied) instance of composite order
/// `n = ∏ q^e`: for each prime power, `x mod q^e` digit by digit, each digit
/// a logarithm in the subgroup of order `q` (baby-step giant-step for
/// `q < 2^b`, `b` = [`RunParams::ph_bsgs_bits`], 24 by default; otherwise a
/// sub-run of index calculus and/or rho as asked,
/// with the usual refusals), then CRT and the check `x·D₁ = D₂`.
fn run_pohlig_hellman<C: IndexCalculusCurveExt + ElemJson + Clone + fold::Foldable>(
    prep: Prepared<C>,
    params: &RunParams,
    t_all: Instant,
) -> Result<Value, String> {
    let planted = prep.planted.clone().expect("caller checked");
    let n = planted.n.clone();
    let factors = factor_order(&n).ok_or_else(|| {
        format!("the subgroup order {n} could not be factored for Pohlig-Hellman")
    })?;
    let curve = &prep.curve;
    let ops0 = curve.group_ops();
    let bsgs_below = 1u64 << params.ph_bsgs_bits.min(62);
    // Methods: the primary one (index calculus, else rho) and rho as a
    // second, independent solve when both are asked.
    let methods: Vec<&str> = match (params.index_calculus, params.rho) {
        (true, true) => vec!["index_calculus", "rho"],
        (true, false) => vec!["index_calculus"],
        _ => vec!["rho"],
    };
    let mut subs: Vec<Value> = Vec::new();
    let mut residues: HashMap<&str, Vec<(BigUint, BigUint)>> = HashMap::new();
    let mut method_ops: HashMap<&str, u64> = HashMap::new();
    for (q, e) in &factors {
        let qe = q.pow(*e);
        let cof = &n / &qe;
        let h1 = curve.scalar_mul(&cof, &planted.d1);
        let h2 = curve.scalar_mul(&cof, &planted.d2);
        let gamma = curve.scalar_mul(&q.pow(e - 1), &h1);
        for &method in &methods {
            let mut x = BigUint::zero();
            for k in 0..*e {
                // t = q^{e−1−k}·(h2 − x·h1), of order dividing q.
                let shifted = curve.add(&h2, &curve.neg(&curve.scalar_mul(&x, &h1)));
                let t = curve.scalar_mul(&q.pow(e - 1 - k), &shifted);
                let t0 = Instant::now();
                let ops_before = curve.group_ops();
                let (digit, how, detail) = if let Some(qs) = q.to_u64().filter(|&v| v < bsgs_below || v < 5)
                {
                    let d = bsgs(curve, &gamma, &t, qs).ok_or_else(|| {
                        format!("baby-step giant-step found no logarithm modulo {q}")
                    })?;
                    (BigUint::from(d), "bsgs", Value::Null)
                } else {
                    let mut sub = prep.clone();
                    sub.frobenius = None;
                    sub.planted = Some(Planted {
                        d1: gamma.clone(),
                        d2: t.clone(),
                        n: q.clone(),
                        k: None,
                    });
                    let mut sp = params.clone();
                    sp.index_calculus = method == "index_calculus";
                    sp.rho = method == "rho";
                    let report = run(sub, &sp)?;
                    if report[method]["verified"] != true {
                        return Err(format!(
                            "the {method} sub-run modulo {q} did not verify (status {})",
                            report["status"]
                        ));
                    }
                    let rec = report[method]["recovered"]
                        .as_str()
                        .and_then(|s| s.parse::<BigUint>().ok())
                        .ok_or_else(|| {
                            format!("the {method} sub-run modulo {q} recovered nothing")
                        })?;
                    let detail = json!({
                        "status": report["status"],
                        "factor_base": report["factor_base"]["size"],
                        "relations": report["relations"]["total"],
                        "group_ops": report[method]["group_ops"],
                        "seconds": report["seconds_total"],
                    });
                    (rec, method, detail)
                };
                let used = curve.group_ops() - ops_before;
                *method_ops.entry(method).or_insert(0) += used;
                x += &digit * q.pow(k);
                subs.push(json!({
                    "q": q.to_string(), "q_bits": q.bits(), "exponent": e, "digit_index": k,
                    "for": method, "solver": how, "digit": digit.to_string(),
                    "seconds": t0.elapsed().as_secs_f64(), "group_ops_here": used,
                    "sub_run": detail,
                }));
            }
            residues.entry(method).or_default().push((x, qe.clone()));
        }
    }
    let mut report = json!({
        "schema_version": 1, "schema": "ic.hec.run/v1", "operation": "hec-run",
        "shape": shape_json(&prep), "seed": prep.seed, "run_seed": params.seed,
        "pcc": "unverified",
    });
    report["group"] = json!({
        "order": prep.order.as_ref().map(|h| h.to_string()),
        "order_bits": prep.order.as_ref().map(|h| h.bits()),
        "order_source": prep.order_source,
        "n": n.to_string(), "n_bits": n.bits(),
        "factorization": factors.iter().map(|(q, e)| json!({"q": q.to_string(), "e": e})).collect::<Vec<_>>(),
    });
    report["instance"] = json!({
        "d1": prep.curve.elem_json(&planted.d1),
        "d2": prep.curve.elem_json(&planted.d2),
        "planted_k": planted.k.as_ref().map(|k| k.to_string()),
    });
    report["plan"] = Value::Null;
    report["pohlig_hellman"] = json!({
        "subproblems": subs,
        "bsgs_below": bsgs_below,
        "note": "x mod q^e digit by digit in the subgroup of order q; CRT over the prime powers",
    });
    let mut ok_all = true;
    for key in ["index_calculus", "rho"] {
        report[key] = match residues.get(key) {
            Some(parts) => {
                let x = crt(parts);
                let verified = prep.curve.scalar_mul(&x, &planted.d1) == planted.d2;
                ok_all &= verified;
                json!({
                    "recovered": x.to_string(), "verified": verified,
                    "matches_planted": planted.k.as_ref().map(|k| (k % &n) == x),
                    "group_ops": method_ops.get(key).copied().unwrap_or(0),
                    "via": "pohlig-hellman",
                })
            }
            None => Value::Null,
        };
    }
    report["status"] = json!(if ok_all { "complete" } else { "failed" });
    report["group_ops_total"] = json!(prep.curve.group_ops() - ops0);
    report["seconds_total"] = json!(t_all.elapsed().as_secs_f64());
    report["notes"] = json!(vec![format!(
        "Pohlig-Hellman over {} prime power(s) of N",
        factors.len()
    )]);
    Ok(report)
}

/// Pollard rho on the planted instance, after the feasibility check
/// (`plan`, when the caller already made it).
fn rho_section<C: IndexCalculusCurveExt>(
    prep: &Prepared<C>,
    planted: &Planted<C::Elem>,
    params: &RunParams,
    plan: Option<Value>,
) -> Result<Value, String> {
    let kummer = prep.m != 2;
    let m = aut_order(prep, params);
    let plan = match plan {
        Some(v) => v,
        None => rho_feasibility(&prep.curve, planted, !kummer, m, params)?,
    };
    let t_rho = Instant::now();
    let ops0 = prep.curve.group_ops();
    let rp = RhoParams {
        seed: params.seed,
        branches: if kummer { 8 } else { 32 },
        negation_map: !kummer,
        ..Default::default()
    };
    let map = |e: &C::Elem| prep.curve.frobenius(e);
    let aut = (m > 1).then(|| Automorphism {
        map: &map,
        lambda: prep.frobenius.as_ref().expect("m > 1").lambda.clone(),
        order: m,
    });
    let res = pollard_rho_classes(
        &prep.curve,
        &planted.d1,
        &planted.d2,
        &planted.n,
        &rp,
        aut.as_ref(),
    );
    let wall = t_rho.elapsed().as_secs_f64();
    let all_ops = prep.curve.group_ops() - ops0;
    let automorphism = (m > 1).then(|| {
        json!({
            "frobenius_order": m,
            "lambda": prep.frobenius.as_ref().map(|f| f.lambda.to_string()),
            "class_size": if rp.negation_map { 2 * m } else { m },
        })
    });
    Ok(match res {
        Ok((r, cs)) => {
            let ok = prep.curve.scalar_mul(&r.k, &planted.d1) == planted.d2;
            json!({
                "recovered": r.k.to_string(), "verified": ok,
                "walk_group_ops": r.walk_ops, "setup_group_ops": r.setup_ops,
                "group_ops": all_ops, "s_walk": r.s_walk,
                "negation_map": rp.negation_map, "seconds": wall,
                "automorphism": automorphism,
                "frobenius_applications": cs.automorphism_applications,
                "prediction": plan,
            })
        }
        Err(e) => json!({"error": e.to_string(), "seconds": wall, "prediction": plan}),
    })
}

/// Order of the Frobenius used by the rho walk (1 = none).
fn aut_order<C: JacobianGroup>(prep: &Prepared<C>, params: &RunParams) -> u32 {
    match &prep.frobenius {
        Some(f) if params.frobenius => f.order,
        _ => 1,
    }
}

/// Rho alone on a planted instance: no factor base, no relations.
fn run_rho_only<C: IndexCalculusCurveExt + ElemJson>(
    prep: Prepared<C>,
    params: &RunParams,
    plan: Option<Value>,
    t_all: Instant,
) -> Result<Value, String> {
    let planted = prep.planted.clone().expect("caller checked");
    let mut report = json!({
        "schema_version": 1, "schema": "ic.hec.run/v1", "operation": "hec-run",
        "shape": shape_json(&prep), "seed": prep.seed, "run_seed": params.seed,
        "pcc": "unverified",
    });
    report["group"] = json!({
        "order": prep.order.as_ref().map(|h| h.to_string()),
        "order_bits": prep.order.as_ref().map(|h| h.bits()),
        "order_source": prep.order_source,
        "order_phase": Value::Null,
        "n": planted.n.to_string(), "n_bits": planted.n.bits(),
    });
    report["instance"] = json!({
        "d1": prep.curve.elem_json(&planted.d1),
        "d2": prep.curve.elem_json(&planted.d2),
        "planted_k": planted.k.as_ref().map(|k| k.to_string()),
    });
    report["plan"] = Value::Null;
    report["index_calculus"] = Value::Null;
    report["rho"] = rho_section(&prep, &planted, params, plan)?;
    let ok = report["rho"]["verified"] == true;
    report["status"] = json!(if ok { "complete" } else { "failed" });
    report["seconds_total"] = json!(t_all.elapsed().as_secs_f64());
    report["notes"] = json!(Vec::<String>::new());
    Ok(report)
}

/// `run` on either engine.
pub fn run_any(prep: AnyPrepared, params: &RunParams) -> Result<Value, String> {
    match prep {
        AnyPrepared::Hec(p) => run(p, params),
        AnyPrepared::Super(p) => run(p, params),
        AnyPrepared::Quartic(p) => run(p, params),
    }
}

/// Prepare and run, drawing a random curve again (seed + 1, + 2, …, six
/// draws) while its prime subgroup is missing or below `spec.n_bits.0`
/// bits; when none reaches it, the draw with the largest subgroup is run
/// again accepting it. The report records the seed used and the draws.
pub fn run_spec(spec: &CurveSpec, params: &RunParams) -> Result<Value, String> {
    const DRAWS: u64 = 6;
    let mut last_err = String::new();
    // The refused draw with the largest subgroup, rerun at the end if no
    // draw reaches the requested size.
    let mut best_small: Option<(u64, u64)> = None;
    for draw in 0..DRAWS {
        let mut s = spec.clone();
        s.seed = spec.seed.wrapping_add(draw);
        let prep = prepare(&s)?;
        let random = match &prep {
            AnyPrepared::Hec(p) => p.source == Source::Random,
            AnyPrepared::Super(p) => p.source == Source::Random,
            AnyPrepared::Quartic(p) => p.source == Source::Random,
        };
        let mut pr = params.clone();
        if random {
            pr.min_subgroup_bits = spec.n_bits.0;
        }
        match run_any(prep, &pr) {
            Ok(mut v) => {
                v["curve_draws"] = json!(draw + 1);
                return Ok(v);
            }
            Err(e) if random && e.starts_with("subgroup too small") => {
                let bits = e
                    .split(" has ")
                    .nth(1)
                    .and_then(|t| t.split(' ').next())
                    .and_then(|t| t.parse::<u64>().ok())
                    .unwrap_or(0);
                if best_small.is_none_or(|(_, b)| bits > b) {
                    best_small = Some((s.seed, bits));
                }
                last_err = e;
            }
            Err(e) if random && e.starts_with("no prime subgroup") => last_err = e,
            Err(e) => return Err(e),
        }
    }
    if let Some((seed, _)) = best_small {
        let mut s = spec.clone();
        s.seed = seed;
        let mut pr = params.clone();
        pr.min_subgroup_bits = 0;
        let mut v = run_any(prepare(&s)?, &pr)?;
        v["curve_draws"] = json!(DRAWS + 1);
        if let Some(n) = v["notes"].as_array_mut() {
            n.push(json!(format!(
                "no draw reached a {}-bit subgroup; rerun the draw with the largest one",
                spec.n_bits.0
            )));
        }
        return Ok(v);
    }
    Err(last_err)
}

/// Curve facts and the bound plan, without solving.
pub fn inspect<C: IndexCalculusCurveExt>(prep: &Prepared<C>, params: &RunParams) -> Value {
    let g = prep.genus as usize;
    let deg_f = prep.curve.rhs_degree();
    let (ell, r) = best_line_degree(prep.m, deg_f);
    let shape = LineShape {
        residual: r,
        degree: ell,
        full_degree: (prep.m as usize * ell).max(deg_f),
    };
    let pf = prep.curve.field().q_f64();
    let plan_walk = plan_bounds(
        pf,
        prep.genus,
        prep.m,
        None,
        params.extra,
        params.anchors,
        params.fb_cap,
        g.max(2) + 2,
    );
    let plan_lines = plan_bounds(
        pf,
        prep.genus,
        prep.m,
        Some(shape),
        params.extra,
        params.anchors,
        params.fb_cap,
        g.max(2) + 2,
    );
    let profile = if prep.m == 2 && (2..=4).contains(&prep.genus) && prep.curve.field().bits() <= 24
    {
        super::instances::cartier_manin_profile(prep.curve.rhs(), prep.curve.field())
            .ok()
            .map(|c| json!({"p_rank": c.p_rank, "one_step_rank": c.one_step_rank, "l_mod_p": c.l_mod_p}))
    } else {
        None
    };
    json!({
        "schema_version": 1, "schema": "ic.hec.inspect/v1", "operation": "hec-inspect",
        "status": "complete",
        "shape": shape_json(prep),
        "order": prep.order.as_ref().map(|h| h.to_string()),
        "order_bits": prep.order.as_ref().map(|h| h.bits()),
        "order_source": prep.order_source,
        "subgroup": prep.planted.as_ref().map(|pl| json!({"n": pl.n.to_string(), "n_bits": pl.n.bits()})),
        "counting_work": prep.curve.field().q_u64().map(|q| counting_work(q, prep.genus, prep.curve.rhs_degree()).to_string()),
        "counting_cap": COUNTING_CAP.to_string(),
        "cartier_manin": profile,
        "line_relations": {"degree": ell, "residual_degree": r, "walk_degree": g,
            "note": if r < g { "lines leave fewer points to split than a reduced divisor has: use --relations lines (the auto choice)" } else { "lines leave as many points as the walk: no smoothness gain, but no group operation per trial" }},
        "reduced_factor_base": (g <= 4).then(|| json!({
            "fb_limit": pf.powf(1.0 - 1.0 / g as f64).round(),
            "large_primes": 2,
            "note": "Gaudry–Thomé–Thériault–Diem double large primes: a base of about p^(1-1/g) degree-1 places, the other degree-1 places as large primes (run with --bound 1 --fb-limit N --large-primes 2)",
        })),
        "plan_walk": plan_walk, "plan_lines": plan_lines,
        "bound_walk": chosen_bound(&plan_walk), "bound_lines": chosen_bound(&plan_lines),
        "rho": prep.planted.as_ref().map(|pl| {
            let ops = rho_expected_ops(&pl.n, prep.m == 2);
            let per_op = seconds_per_op(&prep.curve, &pl.d1, &pl.d2);
            json!({"expected_group_ops": ops, "log2_expected_group_ops": ops.log2(),
                "seconds_per_group_op": per_op, "predicted_seconds": ops * per_op,
                "predicted": human_seconds(ops * per_op)})
        }),
        "pcc": "unverified",
    })
}

/// `inspect` on either engine.
pub fn inspect_any(prep: &AnyPrepared, params: &RunParams) -> Value {
    match prep {
        AnyPrepared::Hec(p) => inspect(p, params),
        AnyPrepared::Super(p) => inspect(p, params),
        AnyPrepared::Quartic(p) => inspect(p, params),
    }
}

/// The planted instance as JSON (`None` when the order is not known yet).
pub fn instance_json<C: IndexCalculusCurveExt + ElemJson>(prep: &Prepared<C>) -> Value {
    json!({
        "schema_version": 1, "schema": "ic.hec.instance/v1", "operation": "hec-instance",
        "status": if prep.planted.is_some() { "complete" } else { "stopped" },
        "shape": shape_json(prep),
        "field": prep.p,
        "f": prep.curve.rhs().c,
        "order": prep.order.as_ref().map(|h| h.to_string()),
        "order_source": prep.order_source,
        "instance": prep.planted.as_ref().map(|pl| json!({
            "n": pl.n.to_string(), "n_bits": pl.n.bits(),
            "d1": prep.curve.elem_json(&pl.d1), "d2": prep.curve.elem_json(&pl.d2),
            "planted_k": pl.k.as_ref().map(|k| k.to_string()),
        })),
        "note": if prep.planted.is_some() { Value::Null } else {
            json!("the group order is not known before relations are collected (it comes from the relation lattice): use `ic hec run`")
        },
    })
}

/// `instance_json` on either engine.
pub fn instance_any(prep: &AnyPrepared) -> Value {
    match prep {
        AnyPrepared::Hec(p) => instance_json(p),
        AnyPrepared::Super(p) => instance_json(p),
        AnyPrepared::Quartic(p) => instance_json(p),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Round 1 of a fresh run keeps the run seed; later rounds and resumed
    /// runs take distinct streams.
    #[test]
    fn walk_streams_are_fresh_after_round_one() {
        assert_eq!(walk_stream_seed(7, 1, 0), 7);
        let seeds = [
            walk_stream_seed(7, 2, 0),
            walk_stream_seed(7, 3, 0),
            walk_stream_seed(7, 1, 25_101),
            walk_stream_seed(7, 2, 25_101),
            walk_stream_seed(8, 2, 0),
        ];
        for (i, a) in seeds.iter().enumerate() {
            assert_ne!(*a, 7);
            for b in &seeds[i + 1..] {
                assert_ne!(a, b);
            }
        }
    }

    /// The isomorphic monic model (`X = c x`, `Y = c^g y`) of a curve with
    /// a non-monic `f`: the scaled curve is accepted, and two points put on
    /// the given curve map to a divisor `(U, V)` with `U | V² + HV − F`,
    /// over `F_1009` and over `F_{2^3}`.
    #[test]
    fn monic_model_maps_curve_and_divisors() {
        let fields = [
            Fp::new(1009).unwrap(),
            Fp::new_ext(&BigUint::from(2u32), 3).unwrap(),
        ];
        for field in fields {
            let mut rng = StdRng::seed_from_u64(77);
            for _ in 0..20 {
                let rnd = |rng: &mut StdRng| field.random(rng);
                let g = 2usize;
                let mut f: Vec<Fe> = (0..=2 * g + 1).map(|_| rnd(&mut rng)).collect();
                let lead = loop {
                    let c = rnd(&mut rng);
                    if !field.canon(c).is_zero() && field.canon(c) != Fe::ONE {
                        break c;
                    }
                };
                f[2 * g + 1] = lead;
                let h: Vec<Fe> = (0..=g).map(|_| rnd(&mut rng)).collect();
                let hp = Poly::from_fe(h.clone(), &field);
                // Points (x0, y0), (x1, y1): solve for f0, f1.
                let (x0, x1) = loop {
                    let (a, b) = (rnd(&mut rng), rnd(&mut rng));
                    if a != b {
                        break (a, b);
                    }
                };
                let (y0, y1) = (rnd(&mut rng), rnd(&mut rng));
                let rest = |x: Fe, f: &[Fe]| {
                    let mut t = f.to_vec();
                    t[0] = Fe::ZERO;
                    t[1] = Fe::ZERO;
                    Poly::from_fe(t, &field).eval(x, &field)
                };
                let need = |x: Fe, y: Fe, f: &[Fe]| {
                    let lhs = field.add(field.mul(y, y), field.mul(hp.eval(x, &field), y));
                    field.sub(lhs, rest(x, f))
                };
                let (r0, r1) = (need(x0, y0, &f), need(x1, y1, &f));
                // f0 + f1 x = r at both points.
                let f1 = field.div(field.sub(r1, r0), field.sub(x1, x0)).unwrap();
                let f0 = field.sub(r0, field.mul(f1, x0));
                f[0] = f0;
                f[1] = f1;
                let fp = Poly::from_fe(f.clone(), &field);
                if HyperellipticCurve::with_h(field, hp.clone(), fp.clone()).is_err() {
                    continue;
                }
                // u = (x − x0)(x − x1), v through both points.
                let u = Poly::from_fe(vec![field.neg(x0), Fe::ONE], &field)
                    .mul(&Poly::from_fe(vec![field.neg(x1), Fe::ONE], &field), &field);
                let slope = field.div(field.sub(y1, y0), field.sub(x1, x0)).unwrap();
                let v = Poly::from_fe(vec![field.sub(y0, field.mul(slope, x0)), slope], &field);
                let mut spec = CurveSpec::new(Model::Hyperelliptic);
                spec.f = Some(f.clone());
                spec.h = Some(h.clone());
                spec.d1 = Some((u.c.clone(), v.c.clone()));
                let (out, note) = monic_hyperelliptic_spec(&spec, &field).unwrap();
                assert!(note.contains("isomorphic monic model"));
                let big_f = Poly::from_fe(out.f.clone().unwrap(), &field);
                let big_h = Poly::from_fe(out.h.clone().unwrap(), &field);
                assert!(big_f.is_monic() && big_f.degree() == Some(2 * g + 1));
                HyperellipticCurve::with_h(field, big_h.clone(), big_f.clone()).unwrap();
                let (uu, vv) = out.d1.clone().unwrap();
                let (big_u, big_v) = (Poly::from_fe(uu, &field), Poly::from_fe(vv, &field));
                assert!(big_u.is_monic() && big_u.degree() == Some(2));
                let w = big_v
                    .sqr(&field)
                    .add(&big_h.mul(&big_v, &field), &field)
                    .sub(&big_f, &field);
                assert!(
                    w.rem(&big_u, &field).is_zero(),
                    "U does not divide V^2 + HV - F"
                );
                // The roots move by c: U(c·x0) = 0.
                assert!(field
                    .canon(big_u.eval(field.mul(lead, x0), &field))
                    .is_zero());
            }
        }
    }

    fn quick(model: Model, genus: Option<u32>, source: Option<Source>) -> Value {
        let mut spec = CurveSpec::new(model);
        spec.genus = genus;
        spec.source = source;
        spec.n_bits = (12, 30);
        let prep = prepare(&spec).unwrap();
        let params = RunParams {
            rho: true,
            ..Default::default()
        };
        run_any(prep, &params).unwrap()
    }

    #[test]
    fn pohlig_hellman_helpers() {
        let n = BigUint::from(2u32 * 2 * 3 * 1_000_003u32) * BigUint::from(65_537u32);
        let f = factor_order(&n).unwrap();
        let back: BigUint = f.iter().map(|(q, e)| q.pow(*e)).product();
        assert_eq!(back, n);
        assert_eq!(f[0], (BigUint::from(2u32), 2));
        // CRT: x = 123456789 mod (4 · 3 · 1000003 · 65537).
        let x = BigUint::from(123_456_789u64);
        let parts: Vec<(BigUint, BigUint)> = f
            .iter()
            .map(|(q, e)| {
                let m = q.pow(*e);
                (&x % &m, m)
            })
            .collect();
        assert_eq!(crt(&parts), &x % &n);
        // BSGS in a prime-order subgroup of a small Jacobian.
        let field = Fp::new(1009).unwrap();
        let f = Poly::from_coeffs(vec![1, 1, 2, 3, 0, 1], &field);
        let c = HyperellipticCurve::new(field, f).unwrap();
        let mut rng = StdRng::seed_from_u64(3);
        let h = z_order(&c);
        let (q, _) = factor_order(&h).unwrap().pop().unwrap();
        let g = loop {
            let r = c.random_element(2, &mut rng);
            let g = c.scalar_mul(&(&h / &q), &r);
            if !c.is_identity(&g) {
                break g;
            }
        };
        let k = 12_345u64 % q.to_u64().unwrap();
        let t = c.scalar_mul(&BigUint::from(k), &g);
        assert_eq!(bsgs(&c, &g, &t, q.to_u64().unwrap()), Some(k));
    }

    fn z_order(c: &HyperellipticCurve) -> BigUint {
        crate::highgenus::zeta::l_polynomial(&c.field, 2, &c.f, 2, 1_000_000_000)
            .unwrap()
            .jacobian_order
    }

    #[test]
    fn smooth_probability_matches_small_cases() {
        // Degree 2 over F_p: split polynomials are (p² + p)/2 of p².
        let p = 7u64;
        let want = (p * p + p) as f64 / 2.0 / (p * p) as f64;
        assert!((smooth_probability(p as f64, 2, 1) - want).abs() < 1e-12);
        assert_eq!(smooth_probability(p as f64, 3, 3), 1.0);
        // Degree 3, B = 1: C(p + 2, 3) / p³ splitting polynomials.
        let want = ((p + 2) * (p + 1) * p) as f64 / 6.0 / (p * p * p) as f64;
        assert!((smooth_probability(p as f64, 3, 1) - want).abs() < 1e-12);
    }

    #[test]
    fn divisor_model_reduces_to_polynomials_and_counts_reduced_divisors() {
        // m = 1: plain polynomial smoothness.
        for (p, d, b) in [(7u64, 3usize, 1usize), (3, 10, 3), (101, 4, 2)] {
            let a = divisor_smooth_probability(p as f64, 1, d, b, SmoothKind::Walk, None);
            let c = divisor_smooth_probability(p as f64, 1, d, b, SmoothKind::Line, None);
            let want = smooth_probability(p as f64, d, b);
            assert!(
                (a - want).abs() < 1e-9 && (c - want).abs() < 1e-9,
                "{p} {d} {b}"
            );
        }
        // Genus 2, B = 1: reduced divisors of degree 2 with both points
        // rational are {P, Q} with Q ≠ P̄ — about half of p² classes.
        let v = divisor_smooth_probability(1009.0, 2, 2, 1, SmoothKind::Walk, None);
        assert!((v - 0.5).abs() < 0.01, "{v}");
    }

    #[test]
    fn hyperelliptic_genus_two_and_three_solve_and_verify() {
        for g in [2u32, 3] {
            let v = quick(Model::Hyperelliptic, Some(g), None);
            assert_eq!(v["status"], "complete", "{v:#}");
            assert_eq!(v["index_calculus"]["matches_planted"], true);
            assert_eq!(v["rho"]["verified"], true);
        }
    }

    #[test]
    fn plane_quartics_solve_with_line_relations() {
        for model in [Model::Picard, Model::QuarticY4] {
            let mut spec = CurveSpec::new(model);
            spec.n_bits = (16, 40);
            let v = run_any(prepare(&spec).unwrap(), &RunParams::default()).unwrap();
            assert_eq!(v["status"], "complete", "{v:#}");
            assert_eq!(v["plan"]["relation_source"], "lines");
            assert_eq!(v["plan"]["line_residual_degree"], 2);
            assert_eq!(v["index_calculus"]["matches_planted"], true);
        }
    }

    #[test]
    fn random_curves_get_exact_or_lattice_orders() {
        // Genus 3 over a small field: exact L-polynomial order.
        let v = quick(Model::Hyperelliptic, Some(3), Some(Source::Random));
        assert_eq!(v["status"], "complete", "{v:#}");
        assert!(v["group"]["order_source"]
            .as_str()
            .unwrap()
            .starts_with("L-polynomial"));
        // Genus 20 over F_3: counting is above the cap, so the order comes
        // from the relation lattice (a small cap keeps the test quick).
        let mut spec = CurveSpec::new(Model::Hyperelliptic);
        spec.genus = Some(20);
        spec.n_bits = (8, 30);
        let prep = prepare(&spec).unwrap();
        let params = RunParams {
            lattice_fb_cap: 120,
            ..Default::default()
        };
        let v = run_any(prep, &params).unwrap();
        assert_eq!(v["status"], "complete", "{v:#}");
        assert!(v["group"]["order_source"]
            .as_str()
            .unwrap()
            .starts_with("relation lattice"));
    }
}
