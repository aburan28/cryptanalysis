//! **Where the `sqrt12` of Zhang's L[1/2] sphere-sum ECDLP algorithm comes
//! from, and what would have to change for it to fall.**
//!
//! Study directory: `ecdlp-ideas/zhang-l-half-sphere-sums-20261216/constant-map/`.
//! Companion of [`super::zhang_sphere_sum`], which is the Stage A
//! falsification instrument for the same paper's search layer (Sections 3-4).
//! This module touches no curve and no group: it is an exact re-derivation of
//! the paper's own **cost model**, so that each stage exponent in it can be
//! moved and the resulting time constant read off.
//!
//! Source: K. Zhang, *Elliptic Curve Discrete Logarithms in L[1/2] Time*,
//! research preprint, 16 December 2026, `kzoacn/math`, `paper.pdf`
//! (421,050 bytes). Equation numbers below are the preprint's.
//!
//! # The model
//!
//! The paper's schedule (10.5) bounds the one-tape transition count by
//!
//! ```text
//!     T <= D* ( Y^10 + Y^6 n^{d/2} ),      D* = 2^{O(sqrt n)},
//! ```
//!
//! where `n = 3 + ceil(log2 q)`, `d` is the dimension of the lattice Gaussian
//! sums of Appendix A, and `Y = B^g` is the level of the local evaluation.
//! The two terms are products of the bounds in (10.4) through the one-tape
//! interface (10.3), `(G + N0)(1 + S + S0) + N0 (L0 + 1)(1 + S0)`:
//!
//! | term | factors | paper |
//! |---|---|---|
//! | `Y^10` | `G <= D* Y^8` outer record operations (Lemma 10.1, from `D* K^4` with `K <= D* Y^2`) times `S <= D* Y^2` live bits | `8 + 2` |
//! | `Y^6 n^{d/2}` | `N0 <= D* Y^2` node calls (7.4) times `D* Y^4` frequency tuples per node (Lemma 10.3) times `D* n^{d/2}` per tuple (10.2) | `2 + 4` |
//!
//! The parameter rule (4.1) fixes `a = ceil(sqrt n)`, `A_rad = 2^ceil(n/(2a))`,
//! `B = A_rad^2 + 1`, `g = ceil(a/d)`, `Y = B^g`, and the covering conditions
//! `B^a > 2^n`, `Y^d >= B^a` force `log2 Y = n/d + O(sqrt n)`. Writing
//! `d ~ alpha sqrt(n / log2 n)` and `X_n = sqrt(n log2 n)`, the paper's
//! Section 10.5 reaches
//!
//! ```text
//!     limsup log2 T / X_n  <=  max( 10/alpha, 6/alpha + alpha/2 ),
//! ```
//!
//! minimised at `alpha = sqrt12`, where the second branch equals `sqrt12` and
//! the first is strictly smaller. That is the whole provenance of the
//! constant: **`sqrt12 = 2 sqrt(6/2)` is the sextic term's own optimum**, and
//! the decic term is slack.
//!
//! # What this module generalises
//!
//! [`Schedule`] replaces the four fixed numbers by
//!
//! * `e_outer` - the exponent of `Y` in the bookkeeping term (paper: 10),
//! * `e_local` - the exponent of `Y` in the local-evaluation term (paper: 6),
//! * `nu` - the per-tuple local cost is `n^{d/nu}` (paper: 2),
//! * `kappa` - the digit packing, `log2 Y = n/(kappa d)` (paper: 1).
//!
//! and [`Schedule::constant`] returns `limsup log2 T / X_n` under that
//! schedule, i.e. the `c` of `L_q[1/2, c] = exp((c ln 2 + o(1)) X_n)`. Only
//! the product `rho = kappa * nu` matters, not the two factors separately
//! ([`Schedule::rho`]), and the closed form is
//!
//! ```text
//!     c = 2 sqrt(e_local / rho)                   if e_outer <= 2 e_local,
//!     c = e_outer / sqrt(rho (e_outer - e_local)) otherwise.
//! ```
//!
//! The first case is the paper's. Its boundary `e_outer = 2 e_local` is the
//! useful fact: with `e_local = 6` the bookkeeping term may be anything up to
//! `Y^12` **for free**, so no reduction of the `Y^10` term alone - a random
//! access machine, a GPU, an NTT for the series arithmetic - moves the
//! constant at all. The constant is the sextic term's, and only `e_local` and
//! `rho` move it.
//!
//! Nothing here is a claim about any curve, any implementation or any
//! measured time. `D* = 2^{O(sqrt n)}` is unbounded in the paper and is
//! excluded from `c` by construction, so a smaller `c` is an asymptotic
//! statement only. `[pcc:unverified]`

use std::f64::consts::PI;

/// Stage exponents of the paper's schedule (10.4)/(10.5), generalised.
///
/// The paper is [`Schedule::PAPER`]: `e_outer = 10`, `e_local = 6`, `nu = 2`,
/// `kappa = 1`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Schedule {
    /// Exponent of `Y` in the outer bookkeeping term `Y^{e_outer}`.
    pub e_outer: f64,
    /// Exponent of `Y` in the local-evaluation term `Y^{e_local} n^{d/nu}`.
    pub e_local: f64,
    /// Per-frequency-tuple local cost is `n^{d/nu}`.
    pub nu: f64,
    /// Digit packing: `log2 Y = n / (kappa d)`.
    pub kappa: f64,
}

impl Schedule {
    /// The preprint's own schedule: `T <= D*(Y^10 + Y^6 n^{d/2})`, `log2 Y = n/d`.
    pub const PAPER: Self = Self { e_outer: 10.0, e_local: 6.0, nu: 2.0, kappa: 1.0 };

    /// The only combination of `kappa` and `nu` that the constant sees.
    #[must_use]
    pub fn rho(&self) -> f64 {
        self.kappa * self.nu
    }

    /// `max(e_outer/(kappa alpha), e_local/(kappa alpha) + alpha/nu)`, the
    /// normalised logarithm `log2 T / X_n` at dimension `d ~ alpha sqrt(n/log2 n)`.
    #[must_use]
    pub fn normalized_cost(&self, alpha: f64) -> f64 {
        let outer = self.e_outer / (self.kappa * alpha);
        let local = self.e_local / (self.kappa * alpha) + alpha / self.nu;
        outer.max(local)
    }

    /// Whether the schedule respects the covering identity `d log2 Y >= n`,
    /// i.e. `kappa <= 1`.
    ///
    /// The two conditions of (4.1), `B^a > 2^n` (the radix-`B` digits cover
    /// the search range) and `Y^d >= B^a` (the level covers the digits), give
    /// `d log2 Y >= a log2 B > n` whatever shape `B` has. So `log2 Y = n/(kappa d)`
    /// with `kappa > 1` is not a parameter choice but a violation: it would
    /// represent more search range than the digit vectors carry. A schedule
    /// with `kappa > 1` still has a well-defined [`Schedule::constant`] - it is
    /// what that cost model *would* give - but it is not reachable by any
    /// choice of `(a, d, g, B)`, and [`tuned_params`] exhibits this by
    /// returning the same bound as at `kappa = 1`.
    #[must_use]
    pub fn covering_ok(&self) -> bool {
        self.kappa <= 1.0 + 1e-12
    }

    /// True when the bookkeeping term binds, i.e. `e_outer > 2 e_local`.
    ///
    /// False for the paper (`10 <= 12`): its `Y^10` term is slack.
    #[must_use]
    pub fn outer_binds(&self) -> bool {
        self.e_outer > 2.0 * self.e_local
    }

    /// The minimising `alpha` of [`Schedule::normalized_cost`].
    #[must_use]
    pub fn optimal_alpha(&self) -> f64 {
        let beta = if self.outer_binds() {
            (self.rho() * (self.e_outer - self.e_local)).sqrt()
        } else {
            (self.rho() * self.e_local).sqrt()
        };
        beta / self.kappa
    }

    /// The time constant `c` with `L_q[1/2, c]`, in the paper's normalisation
    /// `limsup log2 T / X_n` (so the paper returns `sqrt12`).
    #[must_use]
    pub fn constant(&self) -> f64 {
        if self.outer_binds() {
            self.e_outer / (self.rho() * (self.e_outer - self.e_local)).sqrt()
        } else {
            2.0 * (self.e_local / self.rho()).sqrt()
        }
    }

    /// Independent check of [`Schedule::constant`]: a grid search over
    /// `alpha`, returning `(alpha, cost)`. Agrees with the closed form.
    #[must_use]
    pub fn constant_by_grid(&self, steps: u32, alpha_max: f64) -> (f64, f64) {
        let mut best = (f64::NAN, f64::INFINITY);
        for i in 1..=steps {
            let alpha = alpha_max * f64::from(i) / f64::from(steps);
            let cost = self.normalized_cost(alpha);
            if cost < best.1 {
                best = (alpha, cost);
            }
        }
        best
    }
}

/// `X_n = sqrt(n log2 n)`, the paper's normalising scale (Section 10.5).
#[must_use]
pub fn x_n(n: u64) -> f64 {
    let n = n as f64;
    (n * n.log2()).sqrt()
}

/// `n = 3 + ceil(log2 q)` for a `bits`-bit field (paper, Section 1).
#[must_use]
pub fn n_of_bits(bits: u32) -> u64 {
    3 + u64::from(bits)
}

/// `log2` of the matched Pollard rho cost `sqrt(pi N / 4)` group operations
/// with `N ~ q = 2^bits`.
#[must_use]
pub fn log2_rho_ops(bits: u32) -> f64 {
    f64::from(bits) / 2.0 + (PI / 4.0).log2() / 2.0
}

/// The largest constant `c` whose asymptotic form `c X_n` still beats matched
/// rho at `bits` bits.
#[must_use]
pub fn required_constant(bits: u32) -> f64 {
    log2_rho_ops(bits) / x_n(n_of_bits(bits))
}

/// The integer parameter rule (4.1), generalised to a schedule.
///
/// The paper's `d = floor(sqrt(12 n / ceil(log2 n)))` is recovered exactly,
/// because `12 = rho * e_local` for [`Schedule::PAPER`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct IntegerParams {
    /// `n = 3 + ceil(log2 q)`.
    pub n: u64,
    /// `a = ceil(sqrt n)`, the digit count bound.
    pub a: u64,
    /// `d`, the Gaussian-sum dimension.
    pub d: u64,
    /// `g = ceil(a/d)`.
    pub g: u64,
    /// `e` with `A_rad = 2^e`, `e = ceil(n/(2a))`.
    pub arad_log2: u32,
    /// `log2 B` with `B = A_rad^2 + 1`.
    pub log2_b: f64,
    /// `log2 Y` with `Y = B^g`.
    pub log2_y: f64,
}

/// Integer square root (floor), exact.
#[must_use]
fn isqrt(v: u64) -> u64 {
    if v == 0 {
        return 0;
    }
    let mut x = (v as f64).sqrt() as u64;
    while x > 0 && x.saturating_mul(x) > v {
        x -= 1;
    }
    while (x + 1).saturating_mul(x + 1) <= v {
        x += 1;
    }
    x
}

/// `ceil(log2 n)` for `n >= 1`, exact.
#[must_use]
fn ceil_log2(n: u64) -> u32 {
    if n <= 1 {
        return 0;
    }
    u64::BITS - (n - 1).leading_zeros()
}

/// Evaluate (4.1) at `n` under `sched`.
///
/// `d = floor(sqrt(alpha^2 n / ceil(log2 n)))` with `alpha` the schedule's
/// optimal dimension scale; every other line is the paper's verbatim.
#[must_use]
pub fn integer_params(n: u64, sched: &Schedule) -> IntegerParams {
    assert!(n >= 2, "n must be at least 2");
    let a = {
        let r = isqrt(n);
        if r * r == n { r } else { r + 1 }
    };
    let lg = u64::from(ceil_log2(n)).max(1);
    let alpha = sched.optimal_alpha();
    // floor(sqrt(alpha^2 * n / ceil(log2 n))) by exact integer comparison on
    // the rational alpha^2 = numerically evaluated square.
    let d = {
        let target = alpha * alpha * (n as f64) / (lg as f64);
        let mut v = target.sqrt().floor() as u64;
        while v > 0 && ((v * v) as f64) > target {
            v -= 1;
        }
        while (((v + 1) * (v + 1)) as f64) <= target {
            v += 1;
        }
        v.max(1)
    };
    let g = a.div_ceil(d);
    let arad_log2 = u32::try_from((n).div_ceil(2 * a)).expect("exponent fits u32");
    // log2(A_rad^2 + 1) = 2e + log2(1 + 2^{-2e}), computed without forming B.
    let two_e = f64::from(2 * arad_log2);
    let log2_b = two_e + (1.0 + (-two_e * std::f64::consts::LN_2).exp()).log2();
    IntegerParams { n, a, d, g, arad_log2, log2_b, log2_y: (g as f64) * log2_b }
}

/// `log2` of the schedule's bound at the integer parameters of (4.1):
/// `log2(Y^{e_outer} + Y^{e_local} n^{d/nu})`.
#[must_use]
pub fn log2_time_integer(n: u64, sched: &Schedule) -> f64 {
    let p = integer_params(n, sched);
    let t_outer = sched.e_outer * p.log2_y;
    let t_local = sched.e_local * p.log2_y + ((p.d as f64) / sched.nu) * (n as f64).log2();
    let hi = t_outer.max(t_local);
    let lo = t_outer.min(t_local);
    hi + (1.0 + (2.0_f64).powf(lo - hi)).log2()
}

/// `log2` of the asymptotic form `c X_n` of the schedule's bound.
#[must_use]
pub fn log2_time_asymptotic(n: u64, sched: &Schedule) -> f64 {
    sched.constant() * x_n(n)
}

/// The best integer parameters for `n` under a schedule, searched rather than
/// taken from the closed-form rule (4.1).
///
/// (4.1) fixes `a = ceil(sqrt n)` and `d` by a formula in `n`, then takes
/// `g = ceil(a/d)`. At every size the lab measures, that `ceil` is the
/// dominant inaccuracy: `g` jumps from 1 to 2 and the bound doubles, and `d`
/// overshoots `a` so that `log2 Y` stops falling at `n/a` while the `n^{d/nu}`
/// factor keeps growing. The only conditions the schedule actually needs are
/// the covering conditions of (4.1),
///
/// ```text
///     B^a > 2^n   (the radix-B digits cover the search range)
///     Y^d >= B^a  (the level covers the digits), i.e. g d >= a,
/// ```
///
/// so this searches `(A_rad = 2^e, g)` directly, taking the least `a` and `d`
/// each pair allows. It changes no mathematics in the paper: same schedule,
/// same stage exponents, same `D*`.
///
/// A schedule's `kappa` is read here as a **finer radix grid**, not as denser
/// packing: the effective radix is `B^{1/kappa}` and the search still takes
/// the least `a` with `(B^{1/kappa})^a > 2^n`, so the covering identity
/// `d log2 Y >= n` holds at every candidate (unit test
/// `the_covering_identity_holds_at_both_parameter_rules`). Denser packing
/// itself has no realisation in `(a, d, g, B)` at all - see
/// [`Schedule::covering_ok`]. `[pcc:unverified]`
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TunedParams {
    /// `n = 3 + ceil(log2 q)`.
    pub n: u64,
    /// Least digit count with `B^a > 2^n`.
    pub a: u64,
    /// `d = ceil(a/g)`, the least dimension with `g d >= a`.
    pub d: u64,
    /// Repetition `g` with `Y = B^g`.
    pub g: u64,
    /// `e` with `A_rad = 2^e`.
    pub arad_log2: u32,
    /// `log2 B`, divided by `kappa` when the schedule packs better.
    pub log2_b: f64,
    /// `log2 Y = g log2 B`.
    pub log2_y: f64,
    /// `log2` of the schedule's bound at these parameters.
    pub log2_t: f64,
}

/// `log2(A_rad^2 + 1)` for `A_rad = 2^e`, without forming `A_rad`.
#[must_use]
fn log2_b_of(e: u32) -> f64 {
    let two_e = f64::from(2 * e);
    two_e + (1.0 + (-two_e * std::f64::consts::LN_2).exp()).log2()
}

/// Combine the schedule's two terms at a given `log2 Y` and `d`.
#[must_use]
fn log2_sum(log2_y: f64, d: u64, n: u64, sched: &Schedule) -> f64 {
    let t_outer = sched.e_outer * log2_y;
    let t_local = sched.e_local * log2_y + ((d as f64) / sched.nu) * (n as f64).log2();
    let hi = t_outer.max(t_local);
    let lo = t_outer.min(t_local);
    hi + (1.0 + (2.0_f64).powf(lo - hi)).log2()
}

/// Search `(e, g)` for the least bound at `n` under `sched`.
#[must_use]
pub fn tuned_params(n: u64, sched: &Schedule) -> TunedParams {
    assert!(n >= 2, "n must be at least 2");
    let mut best: Option<TunedParams> = None;
    let e_max = u32::try_from(n.min(4096)).expect("n fits u32");
    for e in 1..=e_max {
        let log2_b = log2_b_of(e) / sched.kappa;
        if log2_b <= 0.0 {
            continue;
        }
        let a = ((n as f64) / log2_b).ceil() as u64;
        let a = a.max(1);
        let g_max = a.min(256);
        for g in 1..=g_max {
            let d = a.div_ceil(g);
            let log2_y = (g as f64) * log2_b;
            let log2_t = log2_sum(log2_y, d, n, sched);
            if best.is_none_or(|b| log2_t < b.log2_t) {
                best = Some(TunedParams {
                    n,
                    a,
                    d,
                    g,
                    arad_log2: e,
                    log2_b,
                    log2_y,
                    log2_t,
                });
            }
        }
    }
    best.expect("at least one candidate")
}

/// Which bound to compare against rho in [`crossover_bits`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Form {
    /// The integer rule (4.1) with the schedule's two terms.
    Integer,
    /// The smoothed asymptotic form `c X_n`.
    Asymptotic,
    /// The same schedule at the searched integer parameters of [`tuned_params`].
    Tuned,
}

/// The first field size in `range` at which the schedule's bound (with
/// `D* = 1`) falls below matched rho, or `None` if it does not in `range`.
#[must_use]
pub fn crossover_bits(sched: &Schedule, form: Form, range: std::ops::Range<u32>) -> Option<u32> {
    range.into_iter().find(|&bits| {
        let n = n_of_bits(bits);
        let t = match form {
            Form::Integer => log2_time_integer(n, sched),
            Form::Asymptotic => log2_time_asymptotic(n, sched),
            Form::Tuned => tuned_params(n, sched).log2_t,
        };
        t < log2_rho_ops(bits)
    })
}


// ---------------------------------------------------------------------------
// The trunk model's option lattice
// ---------------------------------------------------------------------------

/// Machine model for array access (trunk option axis `outer.access`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Access {
    /// `single-tape`: `Y^2` head movement per record operation (paper, 10.4).
    SingleTape,
    /// `ram-or-multitape`: polylog access.
    RamOrMultitape,
}

/// How the truncated series and the interpolation are computed
/// (trunk option axis `outer.series-arithmetic`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Series {
    /// `schoolbook-horner`: `D* K^4 + N^3` record operations, i.e. `Y^8`.
    SchoolbookHorner,
    /// `fast-series`, conservative end of the trunk's "about `Y^4` to `Y^6`".
    Fast,
    /// `fast-series`, optimistic end.
    FastOptimistic,
}

/// Which solution-supported weight is summed (trunk option axis `weights.weight`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum WeightOption {
    /// `net-omega`: Stange net, node count exponent 2 by (7.4).
    NetOmega,
    /// `linear-degree-weight`: linear degree growth, node count exponent 1.
    LinearDegree,
}

/// How many frequency tuples a node needs (trunk option axis `nodes.tuples`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TupleOption {
    /// `all-tuples`: `D* Y^4` per node (paper, Lemma 10.3, Prop. 8.1).
    AllTuples,
    /// `fewer-levels`: one digit level per group instead of `2g`, `(B^2)^g = Y^2`.
    FewerLevels,
    /// `tuple-pruning` at the optimistic end of the trunk's "`Y^4 -> Y^2` or `Y`".
    TuplePruning,
}

/// How the up-to-`d` interval restrictions are evaluated
/// (trunk option axis `nodes.intervals`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum IntervalOption {
    /// `joint-affine-intervals`: `D* n^{d/2}` per tuple (paper, Thm 9.1).
    JointAffine,
    /// `smooth-cutoffs`: Gaussian-damped cutoffs, `n^{d/2} -> n^{d/4}`.
    SmoothCutoffs,
}

/// One cell of the trunk model's option lattice
/// (`workspace:docs/decompositions/zhang-sphere-sum/model.json`).
///
/// The `short-weight-tables` option is **not** an axis here: ZS-1a measured
/// the per-level Fourier period as `Theta(B^2)` (fitted exponent `1.97` on
/// `B >= 65`), so it is killed and the tuple exponent stays `2 x levels`
/// (`cryptanalysis:ecdlp-ideas/zhang-l-half-sphere-sums-20261216/zs1a-weight-tables/RESULT.md`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Options {
    /// Access model.
    pub access: Access,
    /// Series arithmetic and interpolation.
    pub series: Series,
    /// The summed weight.
    pub weight: WeightOption,
    /// Frequency tuples per node.
    pub tuples: TupleOption,
    /// Interval evaluation.
    pub intervals: IntervalOption,
}

impl Options {
    /// The preprint as written.
    pub const PAPER: Self = Self {
        access: Access::SingleTape,
        series: Series::SchoolbookHorner,
        weight: WeightOption::NetOmega,
        tuples: TupleOption::AllTuples,
        intervals: IntervalOption::JointAffine,
    };

    /// `e_outer = record operations + access`, `e_local = nodes + tuples`.
    #[must_use]
    pub fn schedule(&self) -> Schedule {
        let record_ops = match self.series {
            Series::SchoolbookHorner => 8.0,
            Series::Fast => 6.0,
            Series::FastOptimistic => 4.0,
        };
        let access = match self.access {
            Access::SingleTape => 2.0,
            Access::RamOrMultitape => 0.0,
        };
        let nodes = match self.weight {
            WeightOption::NetOmega => 2.0,
            WeightOption::LinearDegree => 1.0,
        };
        let tuples = match self.tuples {
            TupleOption::AllTuples => 4.0,
            TupleOption::FewerLevels => 2.0,
            TupleOption::TuplePruning => 1.0,
        };
        let nu = match self.intervals {
            IntervalOption::JointAffine => 2.0,
            IntervalOption::SmoothCutoffs => 4.0,
        };
        Schedule { e_outer: record_ops + access, e_local: nodes + tuples, nu, kappa: 1.0 }
    }

    /// How many axes differ from the preprint.
    #[must_use]
    pub fn changed_axes(&self) -> usize {
        usize::from(self.access != Options::PAPER.access)
            + usize::from(self.series != Options::PAPER.series)
            + usize::from(self.weight != Options::PAPER.weight)
            + usize::from(self.tuples != Options::PAPER.tuples)
            + usize::from(self.intervals != Options::PAPER.intervals)
    }

    /// The axes that differ from the preprint, by their trunk option names.
    #[must_use]
    pub fn changed_names(&self) -> Vec<&'static str> {
        let mut v = Vec::new();
        if self.access == Access::RamOrMultitape {
            v.push("ram-or-multitape");
        }
        match self.series {
            Series::SchoolbookHorner => {}
            Series::Fast => v.push("fast-series(Y^6)"),
            Series::FastOptimistic => v.push("fast-series(Y^4)"),
        }
        if self.weight == WeightOption::LinearDegree {
            v.push("linear-degree-weight");
        }
        match self.tuples {
            TupleOption::AllTuples => {}
            TupleOption::FewerLevels => v.push("fewer-levels"),
            TupleOption::TuplePruning => v.push("tuple-pruning(Y)"),
        }
        if self.intervals == IntervalOption::SmoothCutoffs {
            v.push("smooth-cutoffs");
        }
        v
    }
}

/// Every cell of the lattice: 2 x 3 x 2 x 3 x 2 = 72.
#[must_use]
pub fn all_options() -> Vec<Options> {
    let mut out = Vec::with_capacity(72);
    for access in [Access::SingleTape, Access::RamOrMultitape] {
        for series in [Series::SchoolbookHorner, Series::Fast, Series::FastOptimistic] {
            for weight in [WeightOption::NetOmega, WeightOption::LinearDegree] {
                for tuples in
                    [TupleOption::AllTuples, TupleOption::FewerLevels, TupleOption::TuplePruning]
                {
                    for intervals in [IntervalOption::JointAffine, IntervalOption::SmoothCutoffs] {
                        out.push(Options { access, series, weight, tuples, intervals });
                    }
                }
            }
        }
    }
    out
}

/// The cells whose constant is strictly below `target`, fewest changed axes
/// first and then smallest constant. `sqrt6` is the owner's goal.
#[must_use]
pub fn options_below(target: f64) -> Vec<Options> {
    let mut v: Vec<Options> =
        all_options().into_iter().filter(|o| o.schedule().constant() < target).collect();
    v.sort_by(|a, b| {
        (a.changed_axes(), a.schedule().constant().to_bits())
            .cmp(&(b.changed_axes(), b.schedule().constant().to_bits()))
    });
    v
}

/// How a lever stands against the paper's own statements.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Status {
    /// Nothing in the paper forbids it; it is an open question.
    Open,
    /// It changes nothing: the exponent it moves is slack at the optimum.
    NoEffect,
    /// It contradicts a choice the paper states, so it needs that section
    /// redesigned rather than tightened.
    InTension,
    /// It is impossible: the covering conditions of (4.1) forbid it.
    RuledOut,
}

/// A named structural change to the schedule, with the paper location that
/// fixes the exponent it moves.
#[derive(Debug, Clone, Copy)]
pub struct Lever {
    /// How it stands against the paper.
    pub status: Status,
    /// Short identifier used in the study's tables.
    pub id: &'static str,
    /// What would have to become true.
    pub what: &'static str,
    /// The paper location that currently fixes it.
    pub source: &'static str,
    /// The schedule after the change.
    pub schedule: Schedule,
}

/// The levers scored in the study. Each is a hypothetical change to the
/// paper's schedule, not a result and not an implementation. `[pcc:unverified]`
#[must_use]
pub fn levers() -> Vec<Lever> {
    let p = Schedule::PAPER;
    vec![
        Lever {
            status: Status::Open,
            id: "paper",
            what: "the preprint as written",
            source: "(10.5)",
            schedule: p,
        },
        Lever {
            status: Status::NoEffect,
            id: "ram-or-multitape",
            what: "random access: drop the one-tape S factor from the outer term (Y^10 -> Y^8)",
            source: "Lemma 10.4, first term of (10.3)",
            schedule: Schedule { e_outer: 8.0, ..p },
        },
        Lever {
            status: Status::NoEffect,
            id: "fast-series",
            what: "subquadratic series arithmetic and fast interpolation: G from D* K^4 + N^3 to D* K^2 + N log^2 N (Y^10 -> Y^4)",
            source: "Lemma 10.1 proof, D* K^4 + N K + N^3 + K + N <= D* Y^8",
            schedule: Schedule { e_outer: 4.0, ..p },
        },
        Lever {
            status: Status::InTension,
            id: "linear-degree-weight",
            what: "half the interpolation nodes: N0 from D* Y^2 to D* Y (e_local 6 -> 5, e_outer 10 -> 9)",
            source: "(7.4) with K >= 4Y^2 chosen in (5.2) and indices of order Y^2 D* in (5.8)",
            schedule: Schedule { e_outer: 9.0, e_local: 5.0, ..p },
        },
        Lever {
            status: Status::Open,
            id: "fewer-levels",
            what: "quadratic frequency tuples per node: D* Y^4 -> D* Y^2 (e_local 6 -> 4)",
            source: "Proposition 8.1, N_f <= D* (B^2 n^{O(1)})^{2g} <= D* Y^4",
            schedule: Schedule { e_local: 4.0, ..p },
        },
        Lever {
            status: Status::Open,
            id: "fewer-levels+ram",
            what: "L4 together with L1 or L2 (e_outer 8, e_local 4)",
            source: "Proposition 8.1 with Lemma 10.4",
            schedule: Schedule { e_outer: 8.0, e_local: 4.0, ..p },
        },
        Lever {
            status: Status::Open,
            id: "smooth-cutoffs",
            what: "the d dyadic scale decompositions share instead of multiplying: n^{d/2} -> n^{d/4}",
            source: "(10.2): d intervals, log2(2L) = O(X_n) scales each, counts multiply",
            schedule: Schedule { nu: 4.0, ..p },
        },
        Lever {
            status: Status::RuledOut,
            id: "denser-packing",
            what: "denser digits: log2 Y = n/(2d). RULED OUT - (4.1)'s covering conditions give d log2 Y >= n for every B, so kappa <= 1",
            source: "(4.1): B^a > 2^n and Y^d >= B^a",
            schedule: Schedule { kappa: 2.0, ..p },
        },
        Lever {
            status: Status::Open,
            id: "fewer-levels+smooth-cutoffs",
            what: "L4 and L6 together (e_local 4, nu 4)",
            source: "Proposition 8.1 with (10.2)",
            schedule: Schedule { e_local: 4.0, nu: 4.0, ..p },
        },
        Lever {
            status: Status::Open,
            id: "fast+fewer-levels+smooth-cutoffs",
            what: "L2, L4 and L6 together (e_outer 4, e_local 4, nu 4)",
            source: "all of the admissible levers above",
            schedule: Schedule { e_outer: 4.0, e_local: 4.0, nu: 4.0, kappa: 1.0 },
        },
    ]
}

#[cfg(test)]
mod tests {
    use super::*;

    const EPS: f64 = 1e-9;

    #[test]
    fn paper_constant_is_sqrt12_at_alpha_sqrt12() {
        let p = Schedule::PAPER;
        assert!(!p.outer_binds(), "the paper's Y^10 term must be slack: 10 <= 12");
        assert!((p.optimal_alpha() - 12.0_f64.sqrt()).abs() < EPS);
        assert!((p.constant() - 12.0_f64.sqrt()).abs() < EPS);
        // Section 10.5: "For alpha = sqrt12 the second term is sqrt12 and the
        // first is strictly smaller."
        let a = 12.0_f64.sqrt();
        assert!((6.0 / a + a / 2.0 - a).abs() < EPS);
        assert!(10.0 / a < a - 1e-6);
    }

    #[test]
    fn paper_excess_formula_matches_section_10_5() {
        // "The excess of 6/alpha + alpha/2 over sqrt12 is (alpha - sqrt12)^2/(2 alpha)."
        for &alpha in &[0.5, 1.0, 2.0, 3.0, 3.4641016, 4.0, 7.5] {
            let branch = 6.0 / alpha + alpha / 2.0;
            let excess = (alpha - 12.0_f64.sqrt()).powi(2) / (2.0 * alpha);
            assert!((branch - 12.0_f64.sqrt() - excess).abs() < 1e-9, "alpha={alpha}");
        }
    }

    #[test]
    fn closed_form_agrees_with_grid_search() {
        let panel = [
            Schedule::PAPER,
            Schedule { e_outer: 8.0, ..Schedule::PAPER },
            Schedule { e_outer: 13.0, ..Schedule::PAPER },
            Schedule { e_local: 4.0, ..Schedule::PAPER },
            Schedule { e_local: 3.0, nu: 3.0, ..Schedule::PAPER },
            Schedule { kappa: 2.0, nu: 4.0, e_local: 5.0, e_outer: 7.0 },
            Schedule { e_outer: 20.0, e_local: 2.0, nu: 1.0, kappa: 1.0 },
        ];
        for s in panel {
            let (_, grid) = s.constant_by_grid(4_000_000, 40.0);
            assert!(
                (s.constant() - grid).abs() < 1e-4,
                "closed form {} vs grid {} for {s:?}",
                s.constant(),
                grid
            );
        }
    }

    #[test]
    fn integer_rule_reproduces_paper_4_1() {
        // (4.1): d = floor(sqrt(12 n / ceil(log2 n))) must come out of the
        // optimiser for the paper's schedule, at every size.
        for bits in [16_u32, 24, 32, 48, 64, 128, 256, 384, 512, 1024] {
            let n = n_of_bits(bits);
            let lg = u64::from(ceil_log2(n));
            let want = isqrt(12 * n / lg).min({
                // floor of the real square root of the rational 12n/lg
                let t = 12.0 * (n as f64) / (lg as f64);
                t.sqrt().floor() as u64
            });
            let got = integer_params(n, &Schedule::PAPER).d;
            assert_eq!(got, want, "bits={bits} n={n}");
        }
    }

    #[test]
    fn integer_rule_matches_the_published_assessment_table() {
        // Rows of ecdlp-ideas/zhang-l-half-sphere-sums-20261216/ASSESSMENT.md
        // section 4 (a, d, g, log2 Y, log2 T, log2 rho).
        let rows: [(u32, u64, u64, f64, f64); 5] = [
            // bits, a, d, log2 Y, log2 T
            (16, 5, 6, 4.1, 41.0),
            (24, 6, 8, 6.0, 60.3),
            (128, 12, 14, 12.0, 121.7),
            (256, 17, 18, 16.0, 168.2),
            (1024, 33, 33, 32.0, 357.1),
        ];
        for (bits, a, d, log2y, log2t) in rows {
            let n = n_of_bits(bits);
            let p = integer_params(n, &Schedule::PAPER);
            assert_eq!(p.a, a, "a at {bits} bits");
            assert_eq!(p.d, d, "d at {bits} bits");
            assert!((p.log2_y - log2y).abs() < 0.05, "log2 Y at {bits}: {}", p.log2_y);
            let t = log2_time_integer(n, &Schedule::PAPER);
            assert!((t - log2t).abs() < 0.05, "log2 T at {bits}: {t}");
        }
    }

    #[test]
    fn published_crossovers_are_reproduced() {
        assert_eq!(
            crossover_bits(&Schedule::PAPER, Form::Integer, 8..4000),
            Some(488),
            "integer-parameter crossover with D*=1"
        );
        assert_eq!(
            crossover_bits(&Schedule::PAPER, Form::Asymptotic, 8..4000),
            Some(423),
            "asymptotic-form crossover"
        );
    }

    #[test]
    fn outer_term_is_slack_up_to_twice_the_local_exponent() {
        // The headline negative result: nothing that only touches the Y^10
        // term can move the constant, and the term may even grow to Y^12.
        let base = Schedule::PAPER.constant();
        for e_outer in [0.0, 1.0, 6.0, 8.0, 10.0, 11.9, 12.0] {
            let s = Schedule { e_outer, ..Schedule::PAPER };
            assert!((s.constant() - base).abs() < EPS, "e_outer={e_outer}");
        }
        let s = Schedule { e_outer: 13.0, ..Schedule::PAPER };
        assert!(s.constant() > base + 1e-6, "e_outer=13 must bind");
    }

    #[test]
    fn constant_is_monotone_in_the_two_levers_that_matter() {
        // Decreasing in rho, increasing in e_local, for the non-binding branch.
        let mut last = f64::INFINITY;
        for rho in [1.0_f64, 1.5, 2.0, 3.0, 4.0, 8.0] {
            let c = Schedule { nu: rho, ..Schedule::PAPER }.constant();
            assert!(c < last, "rho={rho}");
            last = c;
        }
        let mut last = 0.0_f64;
        for e_local in [1.0_f64, 2.0, 3.0, 4.0, 5.0, 6.0] {
            let c = Schedule { e_local, e_outer: 2.0 * e_local, ..Schedule::PAPER }.constant();
            assert!(c > last, "e_local={e_local}");
            last = c;
        }
    }

    #[test]
    fn kappa_and_nu_act_only_through_their_product() {
        for (kappa, nu) in [(1.0, 4.0), (2.0, 2.0), (4.0, 1.0), (0.5, 8.0)] {
            let s = Schedule { kappa, nu, ..Schedule::PAPER };
            assert!((s.rho() - 4.0).abs() < EPS);
            assert!(
                (s.constant() - 2.0 * (6.0_f64 / 4.0).sqrt()).abs() < EPS,
                "kappa={kappa} nu={nu}"
            );
        }
    }

    #[test]
    fn required_constant_brackets_the_known_targets() {
        // c must be below this to beat matched rho at the size.
        let c256 = required_constant(256);
        let c131 = required_constant(131);
        assert!((c256 - 2.805).abs() < 0.01, "{c256}");
        assert!((c131 - 2.123).abs() < 0.01, "{c131}");
        // The paper's sqrt12 is above both, as section 4 of the assessment says.
        assert!(Schedule::PAPER.constant() > c256);
    }

    #[test]
    fn lever_panel_is_well_formed_and_ordered() {
        let ls = levers();
        assert_eq!(ls[0].id, "paper");
        assert!((ls[0].schedule.constant() - 12.0_f64.sqrt()).abs() < EPS);
        // Every lever's constant is at most the paper's.
        for l in &ls {
            assert!(
                l.schedule.constant() <= 12.0_f64.sqrt() + EPS,
                "{} raised the constant",
                l.id
            );
        }
        // Every lever marked NoEffect must leave the constant exactly where
        // it was, and every other one must move it.
        for l in &ls {
            let same = (l.schedule.constant() - 12.0_f64.sqrt()).abs() < EPS;
            match l.status {
                Status::NoEffect => assert!(same, "{} is marked NoEffect but moved c", l.id),
                _ if l.id == "paper" => assert!(same),
                _ => assert!(!same, "{} is not marked NoEffect but left c alone", l.id),
            }
        }
        // Exactly the schedules with kappa > 1 are ruled out.
        for l in &ls {
            assert_eq!(
                l.status == Status::RuledOut,
                !l.schedule.covering_ok(),
                "{} status does not match its covering admissibility",
                l.id
            );
        }
    }

    #[test]
    fn the_covering_identity_holds_at_both_parameter_rules() {
        // d log2 Y >= n at every size, under (4.1) and under the search:
        // this is why kappa <= 1 and L7 is not a lever.
        for bits in [16_u32, 24, 32, 48, 64, 96, 128, 192, 256, 384, 512, 768, 1024] {
            let n = n_of_bits(bits);
            let r = integer_params(n, &Schedule::PAPER);
            assert!(
                (r.d as f64) * r.log2_y >= (n as f64) - 1e-6,
                "(4.1) at {bits} bits: d log2 Y = {}",
                (r.d as f64) * r.log2_y
            );
            let t = tuned_params(n, &Schedule::PAPER);
            assert!(
                (t.d as f64) * t.log2_y >= (n as f64) - 1e-6,
                "search at {bits} bits: d log2 Y = {}",
                (t.d as f64) * t.log2_y
            );
        }
    }

    #[test]
    fn a_denser_packing_buys_nothing_once_the_parameters_are_searched() {
        // The kappa = 2 schedule's asymptotic constant is 2 sqrt(6/4) = 2.449,
        // a large apparent gain. At searched integer parameters it buys
        // nothing of consequence: all it can do is offer the radix grid
        // B^{1/2} instead of B, worth at most a couple of bits, and the
        // crossover with rho does not move at all. The asymptotic gain was an
        // artefact of the rule-(4.1) parametrisation, as covering_ok() says.
        let dense_sched = Schedule { kappa: 2.0, ..Schedule::PAPER };
        let mut worst = 0.0_f64;
        for bits in [32_u32, 64, 128, 256, 512, 1024] {
            let n = n_of_bits(bits);
            let base = tuned_params(n, &Schedule::PAPER).log2_t;
            let dense = tuned_params(n, &dense_sched).log2_t;
            assert!(dense <= base + 1e-9, "bits={bits}: finer grid lost: {dense} > {base}");
            worst = worst.max(base - dense);
        }
        assert!(worst < 3.0, "the finer radix grid gained {worst} bits, expected under 3");
        assert_eq!(
            crossover_bits(&dense_sched, Form::Tuned, 8..8000),
            crossover_bits(&Schedule::PAPER, Form::Tuned, 8..8000),
            "the crossover must not move"
        );
        // ... while the asymptotic model claims a 238-bit improvement.
        assert!(dense_sched.constant() < 12.0_f64.sqrt());
        assert!(!dense_sched.covering_ok());
        assert!(
            crossover_bits(&dense_sched, Form::Asymptotic, 8..8000)
                < crossover_bits(&Schedule::PAPER, Form::Asymptotic, 8..8000)
        );
    }

    #[test]
    fn tuning_the_integer_parameters_never_loses_to_rule_4_1() {
        // Same schedule, same exponents: only the choice of (a, d, g, B) moves.
        for bits in [16_u32, 24, 32, 64, 128, 192, 256, 384, 512, 768, 1024] {
            let n = n_of_bits(bits);
            for sched in [
                Schedule::PAPER,
                Schedule { e_local: 4.0, ..Schedule::PAPER },
                Schedule { nu: 4.0, ..Schedule::PAPER },
                Schedule { kappa: 2.0, ..Schedule::PAPER },
                Schedule { e_outer: 8.0, e_local: 4.0, nu: 4.0, kappa: 2.0 },
            ] {
                let tuned = tuned_params(n, &sched).log2_t;
                let rule = log2_time_integer(n, &sched);
                assert!(
                    tuned <= rule + 1e-9,
                    "bits={bits} sched={sched:?}: tuned {tuned} > rule {rule}"
                );
            }
        }
    }

    #[test]
    fn tuning_respects_the_covering_conditions() {
        for bits in [16_u32, 64, 256, 1024] {
            let n = n_of_bits(bits);
            let t = tuned_params(n, &Schedule::PAPER);
            // B^a > 2^n and g d >= a.
            assert!(
                (t.a as f64) * t.log2_b > (n as f64) - 1e-9,
                "coverage at {bits}: a log2 B = {}",
                (t.a as f64) * t.log2_b
            );
            assert!(t.g * t.d >= t.a, "g d >= a at {bits}");
            assert!(t.d >= 1 && t.g >= 1);
        }
    }

    #[test]
    fn tuning_recovers_most_of_the_asymptotic_promise_at_256_bits() {
        // The paper's own rule gives 168.2 at 256 bits against an asymptotic
        // 157.8. Searching the same schedule's integer parameters must land
        // between the two, much closer to the asymptotic.
        let n = n_of_bits(256);
        let rule = log2_time_integer(n, &Schedule::PAPER);
        let tuned = tuned_params(n, &Schedule::PAPER).log2_t;
        let asym = log2_time_asymptotic(n, &Schedule::PAPER);
        assert!((rule - 168.2).abs() < 0.1, "rule {rule}");
        assert!(tuned < rule - 5.0, "tuned {tuned} vs rule {rule}");
        assert!(tuned > asym - 1.0, "tuned {tuned} below asymptotic {asym}");
    }

    const SQRT6: f64 = 2.449_489_742_783_178;

    #[test]
    fn the_paper_cell_of_the_lattice_is_the_preprint() {
        assert_eq!(Options::PAPER.changed_axes(), 0);
        assert!(Options::PAPER.changed_names().is_empty());
        let s = Options::PAPER.schedule();
        assert_eq!(s, Schedule::PAPER);
        assert!((s.constant() - 12.0_f64.sqrt()).abs() < EPS);
        assert_eq!(all_options().len(), 72);
        assert!((SQRT6 - 6.0_f64.sqrt()).abs() < 1e-12);
    }

    #[test]
    fn no_single_axis_change_reaches_strictly_below_sqrt6() {
        // The owner's goal is c strictly below sqrt6 = 2.4495.
        for o in all_options().into_iter().filter(|o| o.changed_axes() == 1) {
            assert!(
                o.schedule().constant() >= SQRT6 - 1e-12,
                "{:?} reached {} with one axis",
                o.changed_names(),
                o.schedule().constant()
            );
        }
        // smooth-cutoffs alone lands exactly on the target, not below it.
        let smooth = Options { intervals: IntervalOption::SmoothCutoffs, ..Options::PAPER };
        assert_eq!(smooth.changed_axes(), 1);
        assert!((smooth.schedule().constant() - SQRT6).abs() < 1e-12);
    }

    #[test]
    fn every_two_axis_route_below_sqrt6_uses_smooth_cutoffs() {
        let two: Vec<Options> =
            options_below(SQRT6).into_iter().filter(|o| o.changed_axes() == 2).collect();
        assert!(!two.is_empty(), "no two-axis route at all");
        for o in &two {
            assert_eq!(
                o.intervals,
                IntervalOption::SmoothCutoffs,
                "{:?} reaches below sqrt6 in two axes without smooth-cutoffs",
                o.changed_names()
            );
        }
        // Exactly the three pairings of smooth-cutoffs with a node-term axis.
        let mut cs: Vec<f64> = two.iter().map(|o| o.schedule().constant()).collect();
        cs.sort_by(f64::total_cmp);
        assert_eq!(cs.len(), 3, "{two:?}");
        for (got, want) in cs.iter().zip([1.889_822_365, 2.041_241_452, 2.236_067_977]) {
            assert!((got - want).abs() < 1e-6, "{cs:?}");
        }
    }

    #[test]
    fn without_smooth_cutoffs_three_axes_are_needed() {
        let best = options_below(SQRT6)
            .into_iter()
            .filter(|o| o.intervals == IntervalOption::JointAffine)
            .map(|o| o.changed_axes())
            .min();
        assert_eq!(best, Some(3), "cheapest joint-affine route");
    }

    #[test]
    fn the_owner_stretch_target_of_two_is_reachable_in_two_axes() {
        let v = options_below(2.0 + 1e-12);
        assert!(!v.is_empty());
        assert_eq!(v[0].changed_axes(), 2);
        assert_eq!(v[0].intervals, IntervalOption::SmoothCutoffs);
        assert_eq!(v[0].tuples, TupleOption::TuplePruning);
        assert!((v[0].schedule().constant() - 1.889_822_365).abs() < 1e-6);
    }

    #[test]
    fn isqrt_and_ceil_log2_are_exact() {
        for v in [0_u64, 1, 2, 3, 4, 8, 15, 16, 17, 99, 100, 101, 259, 1027, 1_000_000] {
            let r = isqrt(v);
            assert!(r * r <= v && (r + 1) * (r + 1) > v, "isqrt({v}) = {r}");
        }
        assert_eq!(ceil_log2(1), 0);
        assert_eq!(ceil_log2(2), 1);
        assert_eq!(ceil_log2(255), 8);
        assert_eq!(ceil_log2(256), 8);
        assert_eq!(ceil_log2(257), 9);
        assert_eq!(ceil_log2(259), 9);
    }
}
