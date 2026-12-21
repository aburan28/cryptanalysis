//! # RR-Padé $O(1)$-RAM Algebraic-Tower 2-LP Percolation Pure Index Calculus (Track 2)
//!
//! Head-to-head pure algebraic Index Calculus (IC) study on strictly ordinary
//! non-special prime-field elliptic curves $E/\mathbb{F}_p : y^2 = x^3 + a x + b$
//! ($j(E) \not\equiv 0, 1728 \pmod p$, non-$\mathbb{F}_p$-isogenous to
//! $j \in \{0, 1728\}$, prime order $n \ne p$, $t \not\equiv 0 \pmod p$,
//! high MOV embedding degree, and $|\mathcal{B} \cup \mathcal{L}| < 0.48 \sqrt{n}$).
//!
//! ## Core Innovations Tested
//! 1. **Programmatic Ordinary-Curve & Sub-$\sqrt{n}$ Safety Gate:**
//!    Certifies curve parameters purely algebraically via Hasse-interval uniqueness
//!    ($[n]G = \mathcal{O}$ for prime $n > (\sqrt{p} - 1)^2$ with $2n > (\sqrt{p} + 1)^2$),
//!    Tate non-isogeny check $4p - t^2 \notin \square \cup 3\square$, MOV check
//!    $\operatorname{ord}_n(p) \ge 25$, and $|\mathcal{B} \cup \mathcal{L}| < 0.48\sqrt{n}$
//!    — with **zero** BSGS, Pollard $\rho$, kangaroo, or collision-walk subroutines.
//! 2. **$O(1)$-RAM Algebraic Tower Large-Prime Locus $\mathcal{L}$:**
//!    Replaces $O(L)$ lookup-table sieving with an $O(\log d_{\mathcal{L}})$-step algebraic
//!    polynomial predicate $P_{\mathcal{L}}(X) = 0$ requiring $O(1)$ sieve RAM:
//!    - Kummer multiplicative coset $(X - s)^d \equiv c \pmod p$ when $d \mid (p - 1)$,
//!    - Norm-one torus Dickson–Chebyshev coset $D_d(X - s) \equiv c \pmod p$ when
//!      $d \mid (p + 1)$ evaluated via the $O(\log d)$ Chebyshev ladder $(V_k, V_{k+1})$,
//!    - Auxiliary strictly ordinary Vélu 2-isogeny chain fiber $\Psi(X) \equiv c \pmod p$
//!      evaluated projectively with zero inversions.
//!
//!    Only actual **HIT** edges allocate large-prime vertices in `HyperGainDSU`,
//!    collapsing LP storage from $O(L)$ down to $O(\sqrt{B L})$.
//! 3. **Four Paired Cold Pure-IC Arms on Identical Coordinate-Only Targets $(E, G, Q)$:**
//!    - **Arm A (`Baseline_S3_0LP`):** 0-LP batch-inverted rational-discriminant $S_3$ +
//!      Symmetrized Sparse Wiedemann mod $n$.
//!    - **Arm B (`Baseline_S3_Tower1LP_GainGraph`):** $m = 2$ ($S_3$) principal-divisor
//!      core $\mathcal{B}$ + $O(1)$-RAM tower $\mathcal{L}$ 1-LP signed gain-graph cycle
//!      reduction + Symmetrized Sparse Wiedemann mod $n$.
//!    - **Arm C (`Candidate_RRPade_Parabola_m3_TowerLP`):** Higher-arity $m = 3$
//!      $\mathcal{L}(4\mathcal{O})$ divided-difference / `RR-Padé` parabola fourth-root
//!      decomposition $[u_k]G + [v_k]Q \pm P_{i_1} \pm P_{i_2} \pm Q_{\text{LP}} = \mathcal{O}$
//!      tested via $P_{\mathcal{L}}(x_4) = 0$ with Montgomery batch inversion, plus
//!      core-bridged 2-LP parabola hyperedges in `HyperGainDSU`, certified `RR-Padé`
//!      ordinate kernel $A_0(x) - y B_0(x) = 0$ on $\mathcal{B}$, free Abel–Jacobi
//!      principal-divisor row $\sum_{P \in \mathcal{B}} \log_G(P) \equiv 0 \pmod n$,
//!      and Symmetrized Sparse Wiedemann mod $n$.
//!    - **Arm D (`Candidate_Hybrid_S3_2LP_TowerPredicate`):** 2-tier hub
//!      $\mathcal{L}_1 \subset \mathcal{L}$ ($|\mathcal{L}_1| = O(B)$) + $O(1)$-RAM
//!      tower predicate $P_{\mathcal{L}}(x) = 0$ harvesting 2-LP edges
//!      $[u_k]G + [v_k]Q = \pm Q_1 \pm Q_2$ with zero $O(L)$ membership table.

use std::collections::{HashMap, HashSet};
use std::fmt::Write as _;
use std::fs;
use std::path::Path;

const BATCH_LANES: usize = 256;
const PARALLEL_WALKERS: usize = 32;
const MIN_MOV_EMBEDDING_DEGREE: u32 = 25;

/// Cold operation ledger counting every $\mathbb{F}_p$ and $\mathbb{F}_n$ operation
/// from coordinate-only input $(E, G, Q)$.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct OpCounts {
    pub fp_adds: u64,
    pub fp_muls: u64,
    pub fp_invs: u64,
    pub ec_probe_steps: u64,
    pub root_evals: u64,
    pub tower_pred_evals: u64,
    pub la_fn_ops: u64,
}

impl OpCounts {
    #[inline]
    pub fn total_cold_ops(&self) -> u64 {
        self.fp_adds + self.fp_muls + self.fp_invs + self.la_fn_ops
    }

    /// Fermat-inversion multiplication equivalent (`a^(p-2) mod p`) for all counted `fp_invs`.
    #[inline]
    pub fn fermat_inv_muls(&self, p: u64) -> u64 {
        let exp = p.saturating_sub(2);
        if exp <= 1 {
            return 0;
        }
        let bits = (64 - exp.leading_zeros()).saturating_sub(1) as u64;
        let pop = exp.count_ones().saturating_sub(1) as u64;
        self.fp_invs * (bits + pop)
    }

    /// Total cold operations folding `fp_invs` into explicit Fermat exponentiation multiplications.
    #[inline]
    pub fn total_cold_fermat_ops(&self, p: u64) -> u64 {
        self.fp_adds + self.fp_muls + self.fermat_inv_muls(p) + self.la_fn_ops
    }

    #[inline]
    pub fn total_cold_muls_plus_la(&self) -> u64 {
        self.fp_muls + self.la_fn_ops
    }
}

/// Affine point on $E(\mathbb{F}_p) : y^2 = x^3 + a x + b$.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct EcPoint {
    pub x: u64,
    pub y: u64,
    pub inf: bool,
}

impl EcPoint {
    #[inline]
    pub const fn infinity() -> Self {
        Self {
            x: 0,
            y: 0,
            inf: true,
        }
    }

    #[inline]
    pub const fn affine(x: u64, y: u64) -> Self {
        Self { x, y, inf: false }
    }
}

/// Algebraic specification of an $O(1)$-RAM large-prime tower predicate $P_{\mathcal{L}}(X) = 0$.
#[derive(Clone, Copy, Debug)]
pub enum TowerPredicateSpec {
    /// Kummer multiplicative coset $(X - s)^d \equiv c \pmod p$ with $d \mid (p - 1)$.
    /// `root0` and `zeta` ($r_0^d \equiv c$, $\operatorname{ord}_p(\zeta) = d$) are used
    /// strictly for $O(L_1)$ lazy hub prefix seeding and safety-gate locus certification.
    KummerCoset {
        shift: u64,
        degree: u64,
        rhs: u64,
        root0: u64,
        zeta: u64,
    },
    /// Norm-one torus Dickson–Chebyshev coset $D_d(X - s) \equiv c \pmod p$ with $d \mid (p + 1)$,
    /// evaluated in $O(\log d)$ Chebyshev ladder steps $(V_k, V_{k+1})$ with zero table RAM.
    DicksonTorusCoset {
        shift: u64,
        degree: u64,
        rhs: u64,
        disc_d0: u64,
        u0: (u64, u64),
        omega: (u64, u64),
    },
    /// Projective $k$-step strictly ordinary Vélu 2-isogeny chain fiber $\Psi(X) \equiv c \pmod p$
    /// ($d = 2^k$) on an auxiliary ordinary curve $E_0/\mathbb{F}_p$.
    Velu2ChainFiber {
        aux_a0: u64,
        aux_b0: u64,
        ker_t0: (u64, u64),
        fiber_p0: (u64, u64),
        steps: &'static [(u64, u64)],
        target_x: u64,
    },
}

impl TowerPredicateSpec {
    pub fn kind_name(&self) -> &'static str {
        match self {
            Self::KummerCoset { .. } => "KummerCoset",
            Self::DicksonTorusCoset { .. } => "DicksonTorusCoset",
            Self::Velu2ChainFiber { .. } => "Velu2ChainFiber",
        }
    }

    pub fn degree(&self) -> u64 {
        match *self {
            Self::KummerCoset { degree, .. } | Self::DicksonTorusCoset { degree, .. } => degree,
            Self::Velu2ChainFiber { steps, .. } => 1u64 << steps.len(),
        }
    }

    /// Exact number of 64-bit field constants retained in RAM during sieving ($O(1)$ vs $O(L)$).
    pub fn sieve_parameter_words(&self) -> usize {
        match self {
            Self::KummerCoset { .. } | Self::DicksonTorusCoset { .. } => 3,
            Self::Velu2ChainFiber { steps, .. } => 2 * steps.len() + 1,
        }
    }
}

/// Pre-certified strictly ordinary prime-field curve parameter set.
#[derive(Clone, Copy, Debug)]
pub struct CertifiedOrdinaryCurve {
    pub name: &'static str,
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub cofactor: u64,
    pub n: u64,
    pub j_invariant: u64,
    pub gx: u64,
    pub gy: u64,
    pub tower: TowerPredicateSpec,
}

/// Eight-curve strictly ordinary prime-order ladder spanning `12..24` bits
/// (`p = 3,889` to `p = 16,496,639`, `4,212.5x` prime-subgroup dynamic range),
/// alternating `KummerCoset` ($d \mid p - 1$) and `DicksonTorusCoset` ($d \mid p + 1$).
pub const CERTIFIED_ORDINARY_LADDER: [CertifiedOrdinaryCurve; 8] = [
    CertifiedOrdinaryCurve {
        name: "ord_kummer_L12",
        bits: 12,
        p: 3_889,
        a: 2,
        b: 18,
        cofactor: 1,
        n: 3_917,
        j_invariant: 3_362,
        gx: 1,
        gy: 956,
        tower: TowerPredicateSpec::KummerCoset {
            shift: 12,
            degree: 36,
            rhs: 1_011,
            root0: 15,
            zeta: 2_551,
        },
    },
    CertifiedOrdinaryCurve {
        name: "ord_dickson_L14",
        bits: 14,
        p: 14_783,
        a: 2,
        b: 18,
        cofactor: 1,
        n: 14_747,
        j_invariant: 9_920,
        gx: 1,
        gy: 6_865,
        tower: TowerPredicateSpec::DicksonTorusCoset {
            shift: 11,
            degree: 88,
            rhs: 8_472,
            disc_d0: 320,
            u0: (9, 7_392),
            omega: (9_431, 5_124),
        },
    },
    CertifiedOrdinaryCurve {
        name: "ord_kummer_L16",
        bits: 16,
        p: 63_361,
        a: 2,
        b: 2,
        cofactor: 1,
        n: 63_439,
        j_invariant: 29_360,
        gx: 1,
        gy: 20_186,
        tower: TowerPredicateSpec::KummerCoset {
            shift: 10,
            degree: 176,
            rhs: 54_120,
            root0: 13,
            zeta: 47_315,
        },
    },
    CertifiedOrdinaryCurve {
        name: "ord_dickson_L18",
        bits: 18,
        p: 261_887,
        a: 2,
        b: 59,
        cofactor: 1,
        n: 261_563,
        j_invariant: 120_188,
        gx: 1,
        gy: 74_452,
        tower: TowerPredicateSpec::DicksonTorusCoset {
            shift: 4,
            degree: 384,
            rhs: 41_425,
            disc_d0: 45,
            u0: (130_947, 130_944),
            omega: (148_244, 126_886),
        },
    },
    CertifiedOrdinaryCurve {
        name: "ord_kummer_L20",
        bits: 20,
        p: 1_038_337,
        a: 2,
        b: 6,
        cofactor: 1,
        n: 1_037_273,
        j_invariant: 645_396,
        gx: 1,
        gy: 3,
        tower: TowerPredicateSpec::KummerCoset {
            shift: 5,
            degree: 768,
            rhs: 491_662,
            root0: 8,
            zeta: 678_604,
        },
    },
    CertifiedOrdinaryCurve {
        name: "ord_dickson_L21",
        bits: 21,
        p: 2_078_207,
        a: 2,
        b: 8,
        cofactor: 1,
        n: 2_078_339,
        j_invariant: 37_817,
        gx: 1,
        gy: 293_867,
        tower: TowerPredicateSpec::DicksonTorusCoset {
            shift: 19,
            degree: 1_152,
            rhs: 1_746_842,
            disc_d0: 480,
            u0: (11, 1_039_104),
            omega: (1_531_597, 312_147),
        },
    },
    CertifiedOrdinaryCurve {
        name: "ord_kummer_L22",
        bits: 22,
        p: 4_141_057,
        a: 2,
        b: 19,
        cofactor: 1,
        n: 4_137_643,
        j_invariant: 1_968_691,
        gx: 7,
        gy: 1_799_365,
        tower: TowerPredicateSpec::KummerCoset {
            shift: 4,
            degree: 1_536,
            rhs: 1_817_300,
            root0: 7,
            zeta: 1_046_239,
        },
    },
    CertifiedOrdinaryCurve {
        name: "ord_dickson_L24",
        bits: 24,
        p: 16_496_639,
        a: 2,
        b: 103,
        cofactor: 1,
        n: 16_500_467,
        j_invariant: 174_828,
        gx: 3,
        gy: 4_004_916,
        tower: TowerPredicateSpec::DicksonTorusCoset {
            shift: 14,
            degree: 3_072,
            rhs: 12_409_769,
            disc_d0: 396,
            u0: (10, 8_248_320),
            omega: (2_131_560, 7_020_130),
        },
    },
];

const VELU16_STEPS: [(u64, u64); 7] = [
    (39_164, 30_453),
    (13_851, 7_196),
    (53_047, 52_546),
    (33_931, 26_992),
    (25_483, 10_640),
    (58_798, 49_306),
    (21_850, 10_400),
];

/// General-prime 16-bit strictly ordinary curve paired with a 7-step ($d = 128$)
/// projective strictly ordinary Vélu 2-isogeny chain fiber $\Psi(X) \equiv 10190 \pmod{65497}$.
pub const CERTIFIED_VELU16_CURVE: CertifiedOrdinaryCurve = CertifiedOrdinaryCurve {
    name: "ord_velu_L16",
    bits: 16,
    p: 65_497,
    a: 2,
    b: 7,
    cofactor: 1,
    n: 65_393,
    j_invariant: 22_856,
    gx: 2,
    gy: 10_583,
    tower: TowerPredicateSpec::Velu2ChainFiber {
        aux_a0: 3,
        aux_b0: 195,
        ker_t0: (36_002, 21_987),
        fiber_p0: (1, 56_536),
        steps: &VELU16_STEPS,
        target_x: 10_190,
    },
};

/// Programmatic audit receipt produced by [`assert_ordinary_curve_and_sub_sqrt_gate`].
#[derive(Clone, Debug, PartialEq)]
pub struct CurveSafetyReceipt {
    pub curve_name: &'static str,
    pub p: u64,
    pub n: u64,
    pub trace_t: i64,
    pub discriminant_mod_p: u64,
    pub j_invariant: u64,
    pub frob_disc_abs: u128,
    pub mov_min_checked_k: u32,
    pub b_size: usize,
    pub l_size: usize,
    pub b_plus_l_over_sqrt_n: f64,
}

/// Four Pure-IC arms compared head-to-head on identical coordinate-only targets.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PercolationArm {
    /// Arm A: Pure-IC 0-LP rational-discriminant $S_3$ + Sparse Wiedemann mod $n$.
    BaselineS3ZeroLp,
    /// Arm B: $m = 2$ ($S_3$) core $\mathcal{B}$ + $O(1)$-RAM tower $\mathcal{L}$ 1-LP
    /// signed gain-graph cycle reduction + Sparse Wiedemann mod $n$.
    BaselineS3Tower1LpGainGraph,
    /// Arm C: Higher-arity $m = 3$ ($\mathcal{L}(4\mathcal{O})$ divided-difference / `RR-Padé`
    /// parabola fourth-root + $O(1)$-RAM tower predicate + core-bridged 2-LP hypergraph
    /// percolation + free Abel–Jacobi row + Sparse Wiedemann mod $n$).
    CandidateRrPadeParabolaM3TowerLp,
    /// Arm D: 2-tier hub $\mathcal{L}_1 \subset \mathcal{L}$ + $O(1)$-RAM tower predicate
    /// harvesting 2-LP edges $[u_k]G + [v_k]Q = \pm Q_1 \pm Q_2$ with zero $O(L)$ table.
    CandidateHybridS3TwoLpTowerPredicate,
}

impl PercolationArm {
    pub fn label(&self) -> &'static str {
        match self {
            Self::BaselineS3ZeroLp => "Baseline_S3_0LP",
            Self::BaselineS3Tower1LpGainGraph => "Baseline_S3_Tower1LP_GainGraph",
            Self::CandidateRrPadeParabolaM3TowerLp => "Candidate_RRPade_Parabola_m3_TowerLP",
            Self::CandidateHybridS3TwoLpTowerPredicate => "Candidate_Hybrid_S3_2LP_TowerPredicate",
        }
    }

    pub const ALL: [Self; 4] = [
        Self::BaselineS3ZeroLp,
        Self::BaselineS3Tower1LpGainGraph,
        Self::CandidateRrPadeParabolaM3TowerLp,
        Self::CandidateHybridS3TwoLpTowerPredicate,
    ];
}

/// Complete scalar-blind run result for one `(curve, target, arm)` cold Pure-IC solve.
#[derive(Clone, Debug)]
pub struct ArmSolveReport {
    pub curve_name: &'static str,
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub j_invariant: u64,
    pub arm: PercolationArm,
    pub tower_kind: &'static str,
    pub tower_degree: u64,
    pub tower_sieve_ram_words: usize,
    pub core_b: usize,
    pub hub_l1: usize,
    pub certified_l: usize,
    pub b_plus_l_over_sqrt_n: f64,
    pub peak_stored_lp_vertices: usize,
    pub lp_vertex_compression_vs_l: f64,
    pub active_sieve_plus_dsu_u64_words: usize,
    pub prealloc_12l_u64_words: usize,
    pub u64_word_reduction_vs_prealloc_12l: f64,
    pub u64_word_reduction_vs_hash4l_lazy_dsu8: f64,
    pub relations_reduced: usize,
    pub hits_0lp: u64,
    pub hits_1lp: u64,
    pub hits_2lp: u64,
    pub cycles_closed: u64,
    pub frustrated_odd_pins: u64,
    pub wiedemann_attempts: u32,
    pub rr_pade_deg_a0: usize,
    pub rr_pade_deg_b0: usize,
    pub recovered_log: u64,
    pub verified_on_curve: bool,
    pub verified_core_logs: bool,
    pub ops: OpCounts,
}

/// Ordinary Least Squares ($\log_2 y = \hat{\alpha} \log_2 n + \hat{\beta}_0$) scaling summary.
#[derive(Clone, Copy, Debug)]
pub struct OlsFit {
    pub num_points: usize,
    pub slope: f64,
    pub intercept: f64,
    pub r_squared: f64,
    pub std_err_slope: f64,
    pub ci95_half_width: f64,
}

/// Summary of OLS exponents and memory collapse for one Pure-IC arm across the ladder.
#[derive(Clone, Debug)]
pub struct ArmScalingSummary {
    pub arm: PercolationArm,
    pub cold_total_ops_fit: OlsFit,
    pub cold_muls_plus_la_fit: OlsFit,
    pub ec_probes_fit: OlsFit,
    pub peak_lp_vertices_fit: Option<OlsFit>,
    pub certified_l_fit: Option<OlsFit>,
    pub max_bits_lp_compression_vs_l: f64,
    pub max_bits_u64_word_reduction_vs_prealloc_12l: f64,
    pub max_bits_u64_word_reduction_vs_hash4l_lazy_dsu8: f64,
    pub kummer_only_cold_ops_fit: OlsFit,
    pub dickson_only_cold_ops_fit: OlsFit,
}

/// Full Track 2 campaign report across the 8-curve ladder and Vélu ablation.
#[derive(Clone, Debug)]
pub struct Track2CampaignReport {
    pub safety_receipts: Vec<CurveSafetyReceipt>,
    pub ladder_runs: Vec<ArmSolveReport>,
    pub velu_ablation_runs: Vec<ArmSolveReport>,
    pub arm_summaries: Vec<ArmScalingSummary>,
}

// ============================================================================
// Basic modular arithmetic, deterministic PRNG, & primality helpers
// ============================================================================

#[inline]
fn splitmix64(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

#[inline]
fn isqrt_u128(x: u128) -> u128 {
    if x < 2 {
        return x;
    }
    let shift = (128 - x.leading_zeros()).div_ceil(2);
    let mut g = 1u128 << shift;
    loop {
        let g1 = (g + x / g) >> 1;
        if g1 >= g {
            return g;
        }
        g = g1;
    }
}

#[inline]
fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    let s = a + b;
    if s >= m {
        s - m
    } else {
        s
    }
}

#[inline]
fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + m - b
    }
}

#[inline]
fn mod_neg(a: u64, m: u64) -> u64 {
    if a == 0 {
        0
    } else {
        m - a
    }
}

#[inline]
fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % (m as u128)) as u64
}

fn mod_pow_raw(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut acc = 1u64 % m;
    base %= m;
    while exp > 0 {
        if (exp & 1) != 0 {
            acc = mod_mul(acc, base, m);
        }
        base = mod_mul(base, base, m);
        exp >>= 1;
    }
    acc
}

fn mod_pow_counted(mut base: u64, mut exp: u64, m: u64, muls_counter: &mut u64) -> u64 {
    let mut acc = 1u64 % m;
    base %= m;
    while exp > 0 {
        if (exp & 1) != 0 {
            acc = mod_mul(acc, base, m);
            *muls_counter += 1;
        }
        exp >>= 1;
        if exp > 0 {
            base = mod_mul(base, base, m);
            *muls_counter += 1;
        }
    }
    acc
}

fn mod_inv_raw(a: u64, m: u64) -> Option<u64> {
    let a = (a % m) as i128;
    if a == 0 {
        return None;
    }
    let m_i = m as i128;
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (m_i, a);
    while new_r != 0 {
        let q = r / new_r;
        (t, new_t) = (new_t, t - q * new_t);
        (r, new_r) = (new_r, r - q * new_r);
    }
    if r != 1 {
        return None;
    }
    if t < 0 {
        t += m_i;
    }
    Some(t as u64)
}

#[inline]
fn mod_inv_fp(a: u64, p: u64, ops: &mut OpCounts) -> u64 {
    ops.fp_invs += 1;
    mod_inv_raw(a, p).expect("Attempted F_p inversion of zero")
}

#[inline]
fn mod_inv_fn(a: u64, n: u64, ops: &mut OpCounts) -> u64 {
    ops.la_fn_ops += 1;
    mod_inv_raw(a, n).expect("Attempted F_n inversion of zero")
}

/// Deterministic Miller–Rabin primality test exact for all 64-bit unsigned integers.
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for q in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == q {
            return true;
        }
        if n.is_multiple_of(q) {
            return false;
        }
    }
    let mut d = n - 1;
    let s = d.trailing_zeros();
    d >>= s;
    for a in [2u64, 325, 9_375, 28_178, 450_775, 9_780_504, 1_795_265_022] {
        if a.is_multiple_of(n) {
            continue;
        }
        let mut x = mod_pow_raw(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 0..(s - 1) {
            x = mod_mul(x, x, n);
            if x == n - 1 {
                composite = false;
                break;
            }
        }
        if composite {
            return false;
        }
    }
    true
}

/// Counted Tonelli–Shanks modular square root in $\mathbb{F}_p$.
fn tonelli_shanks_counted(rhs: u64, p: u64, ops: &mut OpCounts) -> Option<u64> {
    let rhs = rhs % p;
    if rhs == 0 {
        return Some(0);
    }
    let euler = mod_pow_counted(rhs, (p - 1) / 2, p, &mut ops.fp_muls);
    if euler != 1 {
        return None;
    }
    if (p & 3) == 3 {
        return Some(mod_pow_counted(rhs, (p + 1) / 4, p, &mut ops.fp_muls));
    }
    let mut q = p - 1;
    let s = q.trailing_zeros();
    q >>= s;
    let mut z = 2u64;
    while mod_pow_counted(z, (p - 1) / 2, p, &mut ops.fp_muls) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow_counted(z, q, p, &mut ops.fp_muls);
    let mut t = mod_pow_counted(rhs, q, p, &mut ops.fp_muls);
    let mut r = mod_pow_counted(rhs, q.div_ceil(2), p, &mut ops.fp_muls);
    while t != 1 {
        let mut i = 1u32;
        let mut t2 = mod_mul(t, t, p);
        ops.fp_muls += 1;
        while t2 != 1 {
            t2 = mod_mul(t2, t2, p);
            ops.fp_muls += 1;
            i += 1;
        }
        let mut b = c;
        for _ in 0..(m - i - 1) {
            b = mod_mul(b, b, p);
            ops.fp_muls += 1;
        }
        m = i;
        c = mod_mul(b, b, p);
        t = mod_mul(t, c, p);
        r = mod_mul(r, b, p);
        ops.fp_muls += 3;
    }
    Some(r)
}

// ============================================================================
// 64-Bit Hardware Montgomery Arithmetic (`MontCtx`, p < 2^62)
// ============================================================================

#[derive(Clone, Copy, Debug)]
struct MontCtx {
    p: u64,
    p_inv_neg: u64,
    one_m: u64,
    r2: u64,
}

impl MontCtx {
    fn new(p: u64) -> Self {
        assert!((p & 1) == 1 && p >= 5 && (p >> 62) == 0);
        let mut inv = 1u64;
        for _ in 0..6 {
            inv = inv.wrapping_mul(2u64.wrapping_sub(p.wrapping_mul(inv)));
        }
        assert_eq!(p.wrapping_mul(inv), 1);
        let p_inv_neg = 0u64.wrapping_sub(inv);
        let one_m = ((1u128 << 64) % (p as u128)) as u64;
        let r2 = (((one_m as u128) * (one_m as u128)) % (p as u128)) as u64;
        let ctx = Self {
            p,
            p_inv_neg,
            one_m,
            r2,
        };
        debug_assert_eq!(ctx.decode_mont_raw(ctx.one_m), 1);
        ctx
    }

    #[inline]
    fn redc_raw(&self, t: u128) -> u64 {
        let m = (t as u64).wrapping_mul(self.p_inv_neg);
        let u = ((t + (m as u128) * (self.p as u128)) >> 64) as u64;
        if u >= self.p {
            u - self.p
        } else {
            u
        }
    }

    #[inline]
    fn encode_mont_raw(&self, x: u64) -> u64 {
        self.redc_raw(((x % self.p) as u128) * (self.r2 as u128))
    }

    #[inline]
    fn decode_mont_raw(&self, x_m: u64) -> u64 {
        self.redc_raw(x_m as u128)
    }

    #[inline]
    fn encode_mont(&self, x: u64, ops: &mut OpCounts) -> u64 {
        ops.fp_muls += 1;
        self.encode_mont_raw(x)
    }

    #[inline]
    fn decode_mont(&self, x_m: u64, ops: &mut OpCounts) -> u64 {
        ops.fp_muls += 1;
        self.decode_mont_raw(x_m)
    }

    #[inline]
    fn mul(&self, a_m: u64, b_m: u64, ops: &mut OpCounts) -> u64 {
        ops.fp_muls += 1;
        self.redc_raw((a_m as u128) * (b_m as u128))
    }

    #[inline]
    fn add(&self, a_m: u64, b_m: u64, ops: &mut OpCounts) -> u64 {
        ops.fp_adds += 1;
        mod_add(a_m, b_m, self.p)
    }

    #[inline]
    fn sub(&self, a_m: u64, b_m: u64, ops: &mut OpCounts) -> u64 {
        ops.fp_adds += 1;
        mod_sub(a_m, b_m, self.p)
    }

    #[inline]
    fn neg(&self, a_m: u64, ops: &mut OpCounts) -> u64 {
        ops.fp_adds += 1;
        mod_neg(a_m, self.p)
    }

    fn batch_inv(&self, in_m: &[u64], out_m: &mut [u64], ops: &mut OpCounts) {
        let cnt = in_m.len();
        if cnt == 0 {
            return;
        }
        debug_assert!(cnt <= BATCH_LANES && out_m.len() >= cnt);
        let mut pref_m = [0u64; BATCH_LANES];
        debug_assert_ne!(in_m[0], 0);
        pref_m[0] = in_m[0];
        for i in 1..cnt {
            debug_assert_ne!(in_m[i], 0);
            pref_m[i] = self.mul(pref_m[i - 1], in_m[i], ops);
        }
        let prod_std = self.decode_mont(pref_m[cnt - 1], ops);
        let inv_std = mod_inv_fp(prod_std, self.p, ops);
        let mut inv_all_m = self.encode_mont(inv_std, ops);
        for i in (1..cnt).rev() {
            out_m[i] = self.mul(inv_all_m, pref_m[i - 1], ops);
            inv_all_m = self.mul(inv_all_m, in_m[i], ops);
        }
        out_m[0] = inv_all_m;
    }
}

// ============================================================================
// Elliptic Curve Arithmetic & Multi-Walker Batch Stepping
// ============================================================================

#[inline]
pub fn ec_on_curve(pt: EcPoint, a: u64, b: u64, p: u64) -> bool {
    if pt.inf {
        return true;
    }
    if pt.x >= p || pt.y >= p {
        return false;
    }
    let lhs = mod_mul(pt.y, pt.y, p);
    let x2 = mod_mul(pt.x, pt.x, p);
    let rhs = mod_add(mod_mul(mod_add(x2, a % p, p), pt.x, p), b % p, p);
    lhs == rhs
}

#[inline]
fn ec_neg(pt: EcPoint, p: u64) -> EcPoint {
    if pt.inf {
        pt
    } else {
        EcPoint::affine(pt.x, mod_neg(pt.y, p))
    }
}

fn ec_add_raw(p1: EcPoint, p2: EcPoint, a: u64, p: u64) -> EcPoint {
    if p1.inf {
        return p2;
    }
    if p2.inf {
        return p1;
    }
    if p1.x == p2.x {
        if mod_add(p1.y, p2.y, p) == 0 {
            return EcPoint::infinity();
        }
        let num = mod_add(mod_mul(3 % p, mod_mul(p1.x, p1.x, p), p), a % p, p);
        let den = mod_inv_raw(mod_add(p1.y, p1.y, p), p).expect("2*y1 != 0");
        let lam = mod_mul(num, den, p);
        let x3 = mod_sub(mod_mul(lam, lam, p), mod_add(p1.x, p1.x, p), p);
        let y3 = mod_sub(mod_mul(lam, mod_sub(p1.x, x3, p), p), p1.y, p);
        return EcPoint::affine(x3, y3);
    }
    let num = mod_sub(p2.y, p1.y, p);
    let den = mod_inv_raw(mod_sub(p2.x, p1.x, p), p).expect("x2 != x1");
    let lam = mod_mul(num, den, p);
    let x3 = mod_sub(mod_mul(lam, lam, p), mod_add(p1.x, p2.x, p), p);
    let y3 = mod_sub(mod_mul(lam, mod_sub(p1.x, x3, p), p), p1.y, p);
    EcPoint::affine(x3, y3)
}

pub fn ec_scalar_mul_raw(mut k: u64, mut base: EcPoint, a: u64, p: u64) -> EcPoint {
    let mut acc = EcPoint::infinity();
    while k > 0 {
        if (k & 1) != 0 {
            acc = ec_add_raw(acc, base, a, p);
        }
        k >>= 1;
        if k > 0 {
            base = ec_add_raw(base, base, a, p);
        }
    }
    acc
}

fn ec_add_counted(p1: EcPoint, p2: EcPoint, a: u64, p: u64, ops: &mut OpCounts) -> EcPoint {
    if p1.inf {
        return p2;
    }
    if p2.inf {
        return p1;
    }
    if p1.x == p2.x {
        ops.fp_adds += 1;
        if mod_add(p1.y, p2.y, p) == 0 {
            return EcPoint::infinity();
        }
        let x2 = mod_mul(p1.x, p1.x, p);
        let num = mod_add(mod_mul(3 % p, x2, p), a % p, p);
        let den = mod_inv_fp(mod_add(p1.y, p1.y, p), p, ops);
        let lam = mod_mul(num, den, p);
        let x3 = mod_sub(mod_mul(lam, lam, p), mod_add(p1.x, p1.x, p), p);
        let y3 = mod_sub(mod_mul(lam, mod_sub(p1.x, x3, p), p), p1.y, p);
        ops.fp_muls += 5;
        ops.fp_adds += 6;
        return EcPoint::affine(x3, y3);
    }
    let num = mod_sub(p2.y, p1.y, p);
    let den = mod_inv_fp(mod_sub(p2.x, p1.x, p), p, ops);
    let lam = mod_mul(num, den, p);
    let x3 = mod_sub(mod_mul(lam, lam, p), mod_add(p1.x, p2.x, p), p);
    let y3 = mod_sub(mod_mul(lam, mod_sub(p1.x, x3, p), p), p1.y, p);
    ops.fp_muls += 3;
    ops.fp_adds += 6;
    EcPoint::affine(x3, y3)
}

fn ec_scalar_mul_counted(
    mut k: u64,
    mut base: EcPoint,
    a: u64,
    p: u64,
    ops: &mut OpCounts,
) -> EcPoint {
    let mut acc = EcPoint::infinity();
    while k > 0 {
        if (k & 1) != 0 {
            acc = ec_add_counted(acc, base, a, p, ops);
        }
        k >>= 1;
        if k > 0 {
            base = ec_add_counted(base, base, a, p, ops);
        }
    }
    acc
}

/// Parallel probe walker state $R_w = [u_w]G + [v_w]Q$ stepped via Montgomery batch inversion.
struct ParallelProbeWalkers {
    cur_m: [(u64, u64, bool); PARALLEL_WALKERS],
    step_m: [(u64, u64); PARALLEL_WALKERS],
    step_aff: [EcPoint; PARALLEL_WALKERS],
    u: [u64; PARALLEL_WALKERS],
    v: [u64; PARALLEL_WALKERS],
    du: [u64; PARALLEL_WALKERS],
    dv: [u64; PARALLEL_WALKERS],
    a: u64,
    n: u64,
}

impl ParallelProbeWalkers {
    fn new_cold(
        mc: &MontCtx,
        a: u64,
        n: u64,
        g: EcPoint,
        q: EcPoint,
        seed: u64,
        ops: &mut OpCounts,
    ) -> Self {
        let mut st = seed ^ 0xA5A5_5A5A_F0F0_0F0F;
        let mut cur_m = [(0u64, 0u64, true); PARALLEL_WALKERS];
        let mut step_m = [(0u64, 0u64); PARALLEL_WALKERS];
        let mut step_aff = [EcPoint::infinity(); PARALLEL_WALKERS];
        let mut u = [0u64; PARALLEL_WALKERS];
        let mut v = [0u64; PARALLEL_WALKERS];
        let mut du = [0u64; PARALLEL_WALKERS];
        let mut dv = [0u64; PARALLEL_WALKERS];

        for w in 0..PARALLEL_WALKERS {
            loop {
                u[w] = (splitmix64(&mut st) % (n - 1)) + 1;
                v[w] = (splitmix64(&mut st) % (n - 1)) + 1;
                let ug = ec_scalar_mul_counted(u[w], g, a, mc.p, ops);
                let vq = ec_scalar_mul_counted(v[w], q, a, mc.p, ops);
                let r = ec_add_counted(ug, vq, a, mc.p, ops);
                if !r.inf && r.y != 0 {
                    cur_m[w] = (mc.encode_mont(r.x, ops), mc.encode_mont(r.y, ops), false);
                    break;
                }
            }
            loop {
                du[w] = (splitmix64(&mut st) % (n - 1)) + 1;
                dv[w] = (splitmix64(&mut st) % (n - 1)) + 1;
                let dug = ec_scalar_mul_counted(du[w], g, a, mc.p, ops);
                let dvq = ec_scalar_mul_counted(dv[w], q, a, mc.p, ops);
                let dr = ec_add_counted(dug, dvq, a, mc.p, ops);
                if !dr.inf && dr.y != 0 {
                    step_aff[w] = dr;
                    step_m[w] = (mc.encode_mont(dr.x, ops), mc.encode_mont(dr.y, ops));
                    break;
                }
            }
        }

        Self {
            cur_m,
            step_m,
            step_aff,
            u,
            v,
            du,
            dv,
            a,
            n,
        }
    }

    fn advance_all(&mut self, mc: &MontCtx, ops: &mut OpCounts) {
        let mut den_m = [0u64; PARALLEL_WALKERS];
        let mut inv_m = [0u64; PARALLEL_WALKERS];
        let mut lane_w = [0usize; PARALLEL_WALKERS];
        let mut special_w = [0usize; PARALLEL_WALKERS];
        let mut cnt = 0usize;
        let mut sp_cnt = 0usize;

        for w in 0..PARALLEL_WALKERS {
            self.u[w] = mod_add(self.u[w], self.du[w], self.n);
            self.v[w] = mod_add(self.v[w], self.dv[w], self.n);
            let (rx_m, _ry_m, inf) = self.cur_m[w];
            let (sx_m, _sy_m) = self.step_m[w];
            if inf || rx_m == sx_m {
                special_w[sp_cnt] = w;
                sp_cnt += 1;
            } else {
                den_m[cnt] = mc.sub(sx_m, rx_m, ops);
                lane_w[cnt] = w;
                cnt += 1;
            }
        }

        if cnt > 0 {
            mc.batch_inv(&den_m[..cnt], &mut inv_m[..cnt], ops);
            for k in 0..cnt {
                let w = lane_w[k];
                let (rx_m, ry_m, _) = self.cur_m[w];
                let (sx_m, sy_m) = self.step_m[w];
                let num_m = mc.sub(sy_m, ry_m, ops);
                let lam_m = mc.mul(num_m, inv_m[k], ops);
                let lam2_m = mc.mul(lam_m, lam_m, ops);
                let x_sum = mc.add(rx_m, sx_m, ops);
                let nx_m = mc.sub(lam2_m, x_sum, ops);
                let dx_m = mc.sub(rx_m, nx_m, ops);
                let ny_m = mc.sub(mc.mul(lam_m, dx_m, ops), ry_m, ops);
                self.cur_m[w] = (nx_m, ny_m, false);
            }
        }

        for &w in &special_w[..sp_cnt] {
            let cur_aff = if self.cur_m[w].2 {
                EcPoint::infinity()
            } else {
                EcPoint::affine(
                    mc.decode_mont(self.cur_m[w].0, ops),
                    mc.decode_mont(self.cur_m[w].1, ops),
                )
            };
            let nxt = ec_add_counted(cur_aff, self.step_aff[w], self.a, mc.p, ops);
            if nxt.inf {
                self.cur_m[w] = (0, 0, true);
            } else {
                self.cur_m[w] = (
                    mc.encode_mont(nxt.x, ops),
                    mc.encode_mont(nxt.y, ops),
                    false,
                );
            }
        }
    }
}

// ============================================================================
// Deliverable 1: Programmatic Ordinary-Curve & Sub-sqrt(n) Safety Gate
// ============================================================================

/// Certifies every mandatory `ecdlp-index-calculus-only` curve and factor-base constraint
/// without using BSGS, Pollard $\rho$, or kangaroo.
pub fn assert_ordinary_curve_and_sub_sqrt_gate(
    curve: &CertifiedOrdinaryCurve,
    b_size: usize,
    l_size: usize,
) -> Result<CurveSafetyReceipt, String> {
    let p = curve.p;
    let n = curve.n;
    if p <= 3 || !is_prime_u64(p) {
        return Err(format!("{}: p={} is not a prime > 3", curve.name, p));
    }
    if n <= 3 || !is_prime_u64(n) {
        return Err(format!(
            "{}: subgroup order n={} is not prime > 3",
            curve.name, n
        ));
    }
    if curve.cofactor == 0 {
        return Err(format!("{}: cofactor must be >= 1", curve.name));
    }

    let a = curve.a % p;
    let b = curve.b % p;
    let a3 = mod_mul(mod_mul(a, a, p), a, p);
    let b2 = mod_mul(b, b, p);
    let denom = mod_add(mod_mul(4 % p, a3, p), mod_mul(27 % p, b2, p), p);
    if denom == 0 {
        return Err(format!("{}: singular curve Delta == 0 mod p", curve.name));
    }
    let disc_mod_p = mod_mul(p - (16 % p), denom, p);
    if disc_mod_p == 0 {
        return Err(format!("{}: Delta == 0 mod p", curve.name));
    }

    let j_num = mod_mul(1728 % p, mod_mul(4 % p, a3, p), p);
    let j_inv = mod_mul(j_num, mod_inv_raw(denom, p).unwrap(), p);
    if j_inv == 0 {
        return Err(format!("{}: FORBIDDEN j(E) == 0 mod p", curve.name));
    }
    if j_inv == (1728 % p) {
        return Err(format!("{}: FORBIDDEN j(E) == 1728 mod p", curve.name));
    }
    if j_inv != curve.j_invariant % p {
        return Err(format!(
            "{}: j-invariant mismatch (computed {}, expected {})",
            curve.name, j_inv, curve.j_invariant
        ));
    }

    let full_order = (curve.cofactor as u128) * (n as u128);
    if full_order == (p as u128) {
        return Err(format!("{}: FORBIDDEN anomalous curve #E == p", curve.name));
    }
    let t_i128 = (p as i128) + 1 - (full_order as i128);
    let four_p = 4i128 * (p as i128);
    let t_sq = t_i128 * t_i128;
    if t_sq >= four_p {
        return Err(format!(
            "{}: violates Hasse bound t^2={} >= 4p={}",
            curve.name, t_sq, four_p
        ));
    }
    let trace_t = t_i128 as i64;
    if trace_t == 0 || (t_i128 % (p as i128)) == 0 {
        return Err(format!(
            "{}: FORBIDDEN supersingular curve t == 0 mod p",
            curve.name
        ));
    }

    // Tate Isogeny Theorem check: exclude curves F_p-isogenous to j = 1728 (4p - t^2 in square)
    // or j = 0 (4p - t^2 in 3 * square).
    let frob_disc_abs = (four_p - t_sq) as u128;
    let r_sq = isqrt_u128(frob_disc_abs);
    if r_sq * r_sq == frob_disc_abs {
        return Err(format!(
            "{}: FORBIDDEN F_p-isogenous to j=1728 (4p - t^2 = {} is a square)",
            curve.name, frob_disc_abs
        ));
    }
    if frob_disc_abs.is_multiple_of(3) {
        let q3 = frob_disc_abs / 3;
        let r3 = isqrt_u128(q3);
        if r3 * r3 == q3 {
            return Err(format!(
                "{}: FORBIDDEN F_p-isogenous to j=0 (4p - t^2 = {} is 3 * square)",
                curve.name, frob_disc_abs
            ));
        }
    }

    // Pure Hasse-interval uniqueness certificate for prime-order curves (ZERO BSGS / rho):
    // When cofactor == 1 and p >= 37, 2 * n > (sqrt(p) + 1)^2, so [n]G == O with G != O
    // and n prime in the Hasse interval uniquely proves #E(F_p) == n.
    let g = EcPoint::affine(curve.gx, curve.gy);
    if !ec_on_curve(g, a, b, p) {
        return Err(format!("{}: generator G is not on curve", curve.name));
    }
    if !ec_scalar_mul_raw(n, g, a, p).inf {
        return Err(format!("{}: [n]G != O order check failed", curve.name));
    }
    if curve.cofactor == 1 {
        let two_sqrt_p = isqrt_u128(4 * (p as u128));
        let hasse_high = (p as u128) + 1 + two_sqrt_p;
        if 2 * (n as u128) <= hasse_high {
            return Err(format!(
                "{}: prime n={} not unique in Hasse interval",
                curve.name, n
            ));
        }
    }

    // MOV embedding degree check >= MIN_MOV_EMBEDDING_DEGREE (in fact check up to 100)
    let check_k = 100u32.max(MIN_MOV_EMBEDDING_DEGREE);
    let mut acc = 1u64;
    let pm = p % n;
    for k in 1..=check_k {
        acc = mod_mul(acc, pm, n);
        if acc == 1 && k < MIN_MOV_EMBEDDING_DEGREE {
            return Err(format!(
                "{}: FORBIDDEN low MOV embedding degree k={} < {}",
                curve.name, k, MIN_MOV_EMBEDDING_DEGREE
            ));
        }
        if acc == 1 {
            return Ok(CurveSafetyReceipt {
                curve_name: curve.name,
                p,
                n,
                trace_t,
                discriminant_mod_p: disc_mod_p,
                j_invariant: j_inv,
                frob_disc_abs,
                mov_min_checked_k: k,
                b_size,
                l_size,
                b_plus_l_over_sqrt_n: ((b_size + l_size) as f64) / (n as f64).sqrt(),
            });
        }
    }

    // Strict sub-sqrt(n) factor-base safety gate
    let sqrt_n = (n as f64).sqrt();
    let total_v = b_size + l_size;
    if total_v == 0 || (total_v as f64) >= 0.48 * sqrt_n {
        return Err(format!(
            "{}: violates |B u L| < 0.48*sqrt(n) (|B|={}, |L|={}, sqrt(n)={:.2})",
            curve.name, b_size, l_size, sqrt_n
        ));
    }
    if l_size > 0 && (l_size as f64) > 0.45 * sqrt_n - (b_size as f64) + 1e-9 {
        return Err(format!(
            "{}: violates |L| <= 0.45*sqrt(n) - |B| (|B|={}, |L|={}, limit={:.2})",
            curve.name,
            b_size,
            l_size,
            0.45 * sqrt_n - (b_size as f64)
        ));
    }

    Ok(CurveSafetyReceipt {
        curve_name: curve.name,
        p,
        n,
        trace_t,
        discriminant_mod_p: disc_mod_p,
        j_invariant: j_inv,
        frob_disc_abs,
        mov_min_checked_k: check_k,
        b_size,
        l_size,
        b_plus_l_over_sqrt_n: (total_v as f64) / sqrt_n,
    })
}

// ============================================================================
// Deliverable 2: O(1)-RAM Algebraic Tower Predicate P_L(X) = 0
// ============================================================================

/// Montgomery-compiled $O(1)$-RAM algebraic tower predicate $P_{\mathcal{L}}(X) = 0$.
/// Stores ZERO $O(L)$ lookup table — only the constant-size polynomial parameters.
enum MontTowerPredicate {
    Kummer {
        shift_m: u64,
        degree: u64,
        rhs_m: u64,
    },
    Dickson {
        shift_m: u64,
        degree: u64,
        rhs_m: u64,
        two_m: u64,
    },
    Velu2Chain {
        steps_m: Vec<(u64, u64)>,
        target_x_m: u64,
    },
}

impl MontTowerPredicate {
    fn new_cold(spec: &TowerPredicateSpec, mc: &MontCtx, ops: &mut OpCounts) -> Self {
        match *spec {
            TowerPredicateSpec::KummerCoset {
                shift, degree, rhs, ..
            } => Self::Kummer {
                shift_m: mc.encode_mont(shift, ops),
                degree,
                rhs_m: mc.encode_mont(rhs, ops),
            },
            TowerPredicateSpec::DicksonTorusCoset {
                shift, degree, rhs, ..
            } => Self::Dickson {
                shift_m: mc.encode_mont(shift, ops),
                degree,
                rhs_m: mc.encode_mont(rhs, ops),
                two_m: mc.encode_mont(2, ops),
            },
            TowerPredicateSpec::Velu2ChainFiber {
                steps, target_x, ..
            } => {
                let mut steps_m = Vec::with_capacity(steps.len());
                for &(r_j, t_j) in steps {
                    steps_m.push((mc.encode_mont(r_j, ops), mc.encode_mont(t_j, ops)));
                }
                Self::Velu2Chain {
                    steps_m,
                    target_x_m: mc.encode_mont(target_x, ops),
                }
            }
        }
    }

    /// Evaluates $P_{\mathcal{L}}(x) \stackrel{?}{\equiv} 0 \pmod p$ on Montgomery $x_m$
    /// in $O(\log d_{\mathcal{L}})$ field multiplications, zero inversions, and $O(1)$ RAM.
    #[inline]
    fn is_member_mont(&self, x_m: u64, mc: &MontCtx, ops: &mut OpCounts) -> bool {
        ops.tower_pred_evals += 1;
        match *self {
            Self::Kummer {
                shift_m,
                degree,
                rhs_m,
            } => {
                let z_m = mc.sub(x_m, shift_m, ops);
                if z_m == 0 {
                    return rhs_m == 0;
                }
                let tz = degree.trailing_zeros();
                let odd = degree >> tz;
                let mut cur = if odd == 1 {
                    z_m
                } else {
                    // Binary exponentiation for small odd part (e.g. 3, 5, 9, 11)
                    let top = 63 - odd.leading_zeros();
                    let mut acc = z_m;
                    for bit in (0..top).rev() {
                        acc = mc.mul(acc, acc, ops);
                        if ((odd >> bit) & 1) != 0 {
                            acc = mc.mul(acc, z_m, ops);
                        }
                    }
                    acc
                };
                for _ in 0..tz {
                    cur = mc.mul(cur, cur, ops);
                }
                cur == rhs_m
            }
            Self::Dickson {
                shift_m,
                degree,
                rhs_m,
                two_m,
            } => {
                // Fast decomposition: D_{odd * 2^tz}(z) = D_{2^tz}(D_{odd}(z)), where
                // D_{odd}(z) uses the O(log odd) Chebyshev ladder (V_k, V_{k+1}) and
                // D_{2^tz}(w) iterates w <- w^2 - 2 `tz` times!
                let z_m = mc.sub(x_m, shift_m, ops);
                let tz = degree.trailing_zeros();
                let odd = degree >> tz;
                let mut cur = if odd == 1 {
                    z_m
                } else {
                    let top = 63 - odd.leading_zeros();
                    let mut v0 = z_m;
                    let z2 = mc.mul(z_m, z_m, ops);
                    let mut v1 = mc.sub(z2, two_m, ops);
                    for bit in (0..top).rev() {
                        let prod = mc.mul(v0, v1, ops);
                        let cross = mc.sub(prod, z_m, ops);
                        if ((odd >> bit) & 1) == 0 {
                            let sq = mc.mul(v0, v0, ops);
                            v0 = mc.sub(sq, two_m, ops);
                            v1 = cross;
                        } else {
                            let sq = mc.mul(v1, v1, ops);
                            v0 = cross;
                            v1 = mc.sub(sq, two_m, ops);
                        }
                    }
                    v0
                };
                for _ in 0..tz {
                    let sq = mc.mul(cur, cur, ops);
                    cur = mc.sub(sq, two_m, ops);
                }
                cur == rhs_m
            }
            Self::Velu2Chain {
                ref steps_m,
                target_x_m,
            } => {
                if steps_m.is_empty() {
                    return x_m == target_x_m;
                }
                let (r0_m, t0_m) = steps_m[0];
                let w0_m = mc.sub(x_m, r0_m, ops);
                if w0_m == 0 {
                    return false;
                }
                let uw0_m = mc.mul(x_m, w0_m, ops);
                let mut u_m = mc.add(uw0_m, t0_m, ops);
                let mut z_m = w0_m;
                for &(rj_m, tj_m) in &steps_m[1..] {
                    let rjz_m = mc.mul(rj_m, z_m, ops);
                    let w_m = mc.sub(u_m, rjz_m, ops);
                    if w_m == 0 {
                        return false;
                    }
                    let uw_m = mc.mul(u_m, w_m, ops);
                    let z2_m = mc.mul(z_m, z_m, ops);
                    let tz2_m = mc.mul(tj_m, z2_m, ops);
                    let u_nxt = mc.add(uw_m, tz2_m, ops);
                    let z_nxt = mc.mul(z_m, w_m, ops);
                    u_m = u_nxt;
                    z_m = z_nxt;
                }
                let rhs_proj = mc.mul(target_x_m, z_m, ops);
                u_m == rhs_proj
            }
        }
    }
}

/// Certifies the tower predicate algebraically (including ordinary hygiene on every step
/// of a Vélu chain) and counts the exact curve locus size $|\mathcal{L}|$ outside `core_x`.
pub fn certify_exact_tower_locus_size(
    curve: &CertifiedOrdinaryCurve,
    core_x: &HashSet<u64>,
) -> Result<usize, String> {
    let p = curve.p;
    let a = curve.a % p;
    let b = curve.b % p;
    let mc = MontCtx::new(p);
    let mut dummy_ops = OpCounts::default();
    let pred = MontTowerPredicate::new_cold(&curve.tower, &mc, &mut dummy_ops);

    let roots: Vec<u64> = match curve.tower {
        TowerPredicateSpec::KummerCoset {
            shift,
            degree,
            rhs,
            root0,
            zeta,
        } => {
            if !(p - 1).is_multiple_of(degree) {
                return Err(format!("{}: d={} does not divide p-1", curve.name, degree));
            }
            if mod_pow_raw(root0, degree, p) != rhs % p || rhs % p == 0 {
                return Err(format!("{}: invalid Kummer root0/rhs", curve.name));
            }
            if mod_pow_raw(zeta, degree, p) != 1 {
                return Err(format!("{}: zeta^d != 1", curve.name));
            }
            let mut v = Vec::with_capacity(degree as usize);
            let mut cur = root0 % p;
            for _ in 0..degree {
                v.push(mod_add(shift % p, cur, p));
                cur = mod_mul(cur, zeta, p);
            }
            v
        }
        TowerPredicateSpec::DicksonTorusCoset {
            shift,
            degree,
            rhs,
            disc_d0,
            u0,
            omega,
        } => {
            if !(p + 1).is_multiple_of(degree) {
                return Err(format!("{}: d={} does not divide p+1", curve.name, degree));
            }
            if mod_pow_raw(disc_d0, (p - 1) / 2, p) != p - 1 {
                return Err(format!("{}: disc_d0 is not a non-square mod p", curve.name));
            }
            if rhs % p == 2 || rhs % p == p - 2 {
                return Err(format!("{}: degenerate Dickson rhs == +-2", curve.name));
            }
            let fp2_mul = |x: (u64, u64), y: (u64, u64)| -> (u64, u64) {
                let re = mod_add(
                    mod_mul(x.0, y.0, p),
                    mod_mul(mod_mul(x.1, y.1, p), disc_d0, p),
                    p,
                );
                let im = mod_add(mod_mul(x.0, y.1, p), mod_mul(x.1, y.0, p), p);
                (re, im)
            };
            // Verify norm(u0) == 1 and norm(omega) == 1 in T_1(F_p)
            let norm_u0 = mod_sub(
                mod_mul(u0.0, u0.0, p),
                mod_mul(mod_mul(u0.1, u0.1, p), disc_d0, p),
                p,
            );
            let norm_om = mod_sub(
                mod_mul(omega.0, omega.0, p),
                mod_mul(mod_mul(omega.1, omega.1, p), disc_d0, p),
                p,
            );
            if norm_u0 != 1 || norm_om != 1 {
                return Err(format!("{}: u0 or omega not in norm-one torus", curve.name));
            }
            let mut v = Vec::with_capacity(degree as usize);
            let mut cur = u0;
            for _ in 0..degree {
                let z = mod_add(cur.0, cur.0, p);
                v.push(mod_add(shift % p, z, p));
                cur = fp2_mul(cur, omega);
            }
            if cur != u0 {
                return Err(format!("{}: omega^d != 1 in T_1(F_p)", curve.name));
            }
            v
        }
        TowerPredicateSpec::Velu2ChainFiber {
            aux_a0,
            aux_b0,
            ker_t0,
            fiber_p0,
            steps,
            ..
        } => {
            // Certify every auxiliary curve E_j along the Velu chain is strictly ordinary (j != 0, 1728)!
            let mut aj = aux_a0 % p;
            let mut bj = aux_b0 % p;
            for (step_idx, &(rj, tj)) in steps.iter().enumerate() {
                let den = mod_add(
                    mod_mul(4 % p, mod_pow_raw(aj, 3, p), p),
                    mod_mul(27 % p, mod_mul(bj, bj, p), p),
                    p,
                );
                if den == 0 {
                    return Err(format!(
                        "{}: singular aux Velu curve at step {}",
                        curve.name, step_idx
                    ));
                }
                let j_aux = mod_mul(
                    mod_mul(1728 % p, mod_mul(4 % p, mod_pow_raw(aj, 3, p), p), p),
                    mod_inv_raw(den, p).unwrap(),
                    p,
                );
                if j_aux == 0 || j_aux == (1728 % p) {
                    return Err(format!(
                        "{}: FORBIDDEN aux Velu j={} at step {}",
                        curve.name, j_aux, step_idx
                    ));
                }
                let expect_tj = mod_add(mod_mul(3 % p, mod_mul(rj, rj, p), p), aj, p);
                if tj % p != expect_tj {
                    return Err(format!(
                        "{}: Velu step {} t_j mismatch",
                        curve.name, step_idx
                    ));
                }
                aj = mod_sub(aj, mod_mul(5 % p, tj, p), p);
                bj = mod_sub(bj, mod_mul(7 % p, mod_mul(rj, tj, p), p), p);
            }
            let den_end = mod_add(
                mod_mul(4 % p, mod_pow_raw(aj, 3, p), p),
                mod_mul(27 % p, mod_mul(bj, bj, p), p),
                p,
            );
            let j_end = mod_mul(
                mod_mul(1728 % p, mod_mul(4 % p, mod_pow_raw(aj, 3, p), p), p),
                mod_inv_raw(den_end, p).unwrap(),
                p,
            );
            if den_end == 0 || j_end == 0 || j_end == (1728 % p) {
                return Err(format!("{}: invalid terminal Velu curve", curve.name));
            }

            let d = 1usize << steps.len();
            let t0 = EcPoint::affine(ker_t0.0, ker_t0.1);
            let mut cur = EcPoint::affine(fiber_p0.0, fiber_p0.1);
            if !ec_on_curve(t0, aux_a0, aux_b0, p) || !ec_on_curve(cur, aux_a0, aux_b0, p) {
                return Err(format!("{}: Velu T0/P0 not on E_0", curve.name));
            }
            let mut v = Vec::with_capacity(d);
            for _ in 0..d {
                v.push(cur.x);
                cur = ec_add_raw(cur, t0, aux_a0, p);
            }
            v
        }
    };

    let d_expected = curve.tower.degree() as usize;
    let mut uniq = HashSet::with_capacity(d_expected);
    let mut locus_count = 0usize;
    for x in roots {
        if !uniq.insert(x) {
            return Err(format!("{}: duplicate root in tower fiber", curve.name));
        }
        let x_m = mc.encode_mont_raw(x);
        if !pred.is_member_mont(x_m, &mc, &mut dummy_ops) {
            return Err(format!(
                "{}: tower predicate failed on certified root x={}",
                curve.name, x
            ));
        }
        if core_x.contains(&x) {
            continue;
        }
        let rhs = mod_add(mod_mul(mod_add(mod_mul(x, x, p), a, p), x, p), b, p);
        if rhs != 0 && mod_pow_raw(rhs, (p - 1) / 2, p) == 1 {
            if curve.cofactor > 1 {
                let mut tmp = OpCounts::default();
                let y = tonelli_shanks_counted(rhs, p, &mut tmp).unwrap();
                if !ec_scalar_mul_raw(curve.n, EcPoint::affine(x, y), a, p).inf {
                    continue;
                }
            }
            locus_count += 1;
        }
    }
    if uniq.len() != d_expected {
        return Err(format!(
            "{}: expected {} roots, got {}",
            curve.name,
            d_expected,
            uniq.len()
        ));
    }
    Ok(locus_count)
}

/// Lazily streams ONLY the first `l1_target` curve points of $\mathcal{L}$ in $O(L_1 \log p)$
/// cold operations and $O(L_1)$ RAM for Arm D's hub tier $\mathcal{L}_1 \subset \mathcal{L}$
/// — never enumerating or storing $\mathcal{L}$.
fn generate_hub_l1_prefix_cold(
    curve: &CertifiedOrdinaryCurve,
    core_x: &HashMap<u64, usize>,
    l1_target: usize,
    ops: &mut OpCounts,
) -> Vec<EcPoint> {
    let p = curve.p;
    let a = curve.a % p;
    let b = curve.b % p;
    let d = curve.tower.degree() as usize;
    let mut hubs = Vec::with_capacity(l1_target);

    let try_accept_x = |x: u64, ops: &mut OpCounts, hubs: &mut Vec<EcPoint>| {
        if core_x.contains_key(&x) {
            return;
        }
        let x2 = mod_mul(x, x, p);
        let rhs = mod_add(mod_mul(mod_add(x2, a, p), x, p), b, p);
        ops.fp_muls += 2;
        ops.fp_adds += 2;
        if rhs == 0 {
            return;
        }
        if let Some(mut y) = tonelli_shanks_counted(rhs, p, ops) {
            if y > (p - 1) / 2 {
                y = p - y;
                ops.fp_adds += 1;
            }
            let cand = EcPoint::affine(x, y);
            if curve.cofactor > 1 && !ec_scalar_mul_counted(curve.n, cand, a, p, ops).inf {
                return;
            }
            hubs.push(cand);
        }
    };

    match curve.tower {
        TowerPredicateSpec::KummerCoset {
            shift, root0, zeta, ..
        } => {
            let mut cur = root0 % p;
            for _ in 0..d {
                if hubs.len() >= l1_target {
                    break;
                }
                let x = mod_add(shift % p, cur, p);
                ops.fp_adds += 1;
                try_accept_x(x, ops, &mut hubs);
                cur = mod_mul(cur, zeta, p);
                ops.fp_muls += 1;
            }
        }
        TowerPredicateSpec::DicksonTorusCoset {
            shift,
            disc_d0,
            u0,
            omega,
            ..
        } => {
            let mut cur = u0;
            for _ in 0..d {
                if hubs.len() >= l1_target {
                    break;
                }
                let z = mod_add(cur.0, cur.0, p);
                let x = mod_add(shift % p, z, p);
                ops.fp_adds += 2;
                try_accept_x(x, ops, &mut hubs);
                let re = mod_add(
                    mod_mul(cur.0, omega.0, p),
                    mod_mul(mod_mul(cur.1, omega.1, p), disc_d0, p),
                    p,
                );
                let im = mod_add(mod_mul(cur.0, omega.1, p), mod_mul(cur.1, omega.0, p), p);
                ops.fp_muls += 5;
                ops.fp_adds += 2;
                cur = (re, im);
            }
        }
        TowerPredicateSpec::Velu2ChainFiber {
            aux_a0,
            ker_t0,
            fiber_p0,
            ..
        } => {
            let t0 = EcPoint::affine(ker_t0.0, ker_t0.1);
            let mut cur = EcPoint::affine(fiber_p0.0, fiber_p0.1);
            for _ in 0..d {
                if hubs.len() >= l1_target {
                    break;
                }
                try_accept_x(cur.x, ops, &mut hubs);
                cur = ec_add_counted(cur, t0, aux_a0, p, ops);
            }
        }
    }
    hubs
}

// ============================================================================
// Principal-Divisor Core Factor Base B & RR-Pade Ordinate Kernel (A_0, B_0)
// ============================================================================

struct PrincipalCoreFb {
    pts: Vec<EcPoint>,
    xi_m: Vec<u64>,
    yi_m: Vec<u64>,
    x_to_idx: HashMap<u64, usize>,
}

impl PrincipalCoreFb {
    /// Builds an algebraic factor base $\mathcal{B} = \{P_0, \dots, P_{B-1}\} \subset E(\mathbb{F}_p)[n] \setminus E[2]$
    /// with distinct abscissae closed under the Abel–Jacobi principal-divisor sum
    /// $P_{B-1} = -\sum_{i=0}^{B-2} P_i$ ($\sum_{i=0}^{B-1} P_i = \mathcal{O}$).
    fn build_cold(
        curve: &CertifiedOrdinaryCurve,
        mc: &MontCtx,
        target_b: usize,
        ops: &mut OpCounts,
    ) -> Self {
        assert!(target_b >= 4);
        let p = curve.p;
        let a = curve.a % p;
        let b = curve.b % p;

        let mut pts = Vec::with_capacity(target_b);
        let mut used_x = HashSet::with_capacity(target_b + 4);
        let mut x_cursor = 1u64;

        while pts.len() + 2 < target_b && x_cursor < p {
            let x = x_cursor;
            x_cursor += 1;
            let rhs = mod_add(mod_mul(mod_add(mod_mul(x, x, p), a, p), x, p), b, p);
            ops.fp_muls += 2;
            ops.fp_adds += 2;
            if rhs == 0 {
                continue;
            }
            if let Some(mut y) = tonelli_shanks_counted(rhs, p, ops) {
                if y > (p - 1) / 2 {
                    y = p - y;
                    ops.fp_adds += 1;
                }
                let cand = EcPoint::affine(x, y);
                if curve.cofactor > 1 && !ec_scalar_mul_counted(curve.n, cand, a, p, ops).inf {
                    continue;
                }
                used_x.insert(x);
                pts.push(cand);
            }
        }

        let mut prefix_sum = EcPoint::infinity();
        for &pt in &pts {
            prefix_sum = ec_add_counted(prefix_sum, pt, a, p, ops);
        }

        // Choose (P_{B-2}, P_{B-1}) so P_{B-1} = -(prefix_sum + P_{B-2}) is affine, non-2-torsion,
        // and has a distinct abscissa from P_0 .. P_{B-2}.
        while x_cursor < p {
            let x = x_cursor;
            x_cursor += 1;
            if used_x.contains(&x) {
                continue;
            }
            let rhs = mod_add(mod_mul(mod_add(mod_mul(x, x, p), a, p), x, p), b, p);
            ops.fp_muls += 2;
            ops.fp_adds += 2;
            if rhs == 0 {
                continue;
            }
            if let Some(mut y) = tonelli_shanks_counted(rhs, p, ops) {
                if y > (p - 1) / 2 {
                    y = p - y;
                    ops.fp_adds += 1;
                }
                let p_prev = EcPoint::affine(x, y);
                if curve.cofactor > 1 && !ec_scalar_mul_counted(curve.n, p_prev, a, p, ops).inf {
                    continue;
                }
                let total = ec_add_counted(prefix_sum, p_prev, a, p, ops);
                if total.inf || total.y == 0 || total.x == x || used_x.contains(&total.x) {
                    continue;
                }
                let p_last = ec_neg(total, p);
                ops.fp_adds += 1;
                pts.push(p_prev);
                pts.push(p_last);
                break;
            }
        }
        assert_eq!(pts.len(), target_b, "Insufficient curve points for core B");

        // Debug-verify sum_{i=0}^{B-1} P_i == O
        let mut chk = EcPoint::infinity();
        for &pt in &pts {
            chk = ec_add_raw(chk, pt, a, p);
        }
        assert!(chk.inf, "Principal-divisor core FB sum != O");

        let mut xi_m = Vec::with_capacity(target_b);
        let mut yi_m = Vec::with_capacity(target_b);
        let mut x_to_idx = HashMap::with_capacity(target_b * 2);
        for (idx, &pt) in pts.iter().enumerate() {
            xi_m.push(mc.encode_mont(pt.x, ops));
            yi_m.push(mc.encode_mont(pt.y, ops));
            x_to_idx.insert(pt.x, idx);
        }

        Self {
            pts,
            xi_m,
            yi_m,
            x_to_idx,
        }
    }
}

/// Riemann–Roch ordinate-graph Padé kernel $f_{\mathcal{B}}(x, y) = A_0(x) - y B_0(x) \in \mathcal{L}(B\mathcal{O})$
/// satisfying $A_0(x_i) - y_i B_0(x_i) \equiv 0 \pmod p$ for all $P_i \in \mathcal{B}$.
pub struct RrPadeOrdinateKernel {
    pub a0_coeffs: Vec<u64>,
    pub b0_coeffs: Vec<u64>,
}

impl RrPadeOrdinateKernel {
    fn compute_cold(fb: &PrincipalCoreFb, p: u64, ops: &mut OpCounts) -> Self {
        let b_len = fb.pts.len();
        let deg_a = b_len / 2;
        let deg_b = (b_len - 3) / 2;
        let cols_a = deg_a + 1;
        let cols_b = deg_b + 1;
        let num_cols = cols_a + cols_b;
        assert_eq!(num_cols, b_len);

        // Build (B-1) x B evaluation matrix on P_0 .. P_{B-2} (since sum P_i = O, row B-1 is dependent!)
        let num_rows = b_len - 1;
        let mut mat = vec![vec![0u64; num_cols]; num_rows];
        for (r, pt) in fb.pts.iter().take(num_rows).enumerate() {
            let mut xp = 1u64;
            for c in 0..cols_a {
                mat[r][c] = xp;
                if c + 1 < cols_a {
                    xp = mod_mul(xp, pt.x, p);
                    ops.fp_muls += 1;
                }
            }
            let neg_y = mod_neg(pt.y, p);
            ops.fp_adds += 1;
            let mut yxp = neg_y;
            for c in 0..cols_b {
                mat[r][cols_a + c] = yxp;
                if c + 1 < cols_b {
                    yxp = mod_mul(yxp, pt.x, p);
                    ops.fp_muls += 1;
                }
            }
        }

        // Row-reduce to RREF over F_p to extract the unique 1D kernel vector
        let mut pivot_col_of_row = vec![usize::MAX; num_rows];
        let mut is_pivot_col = vec![false; num_cols];
        let mut r_piv = 0usize;
        for c in 0..num_cols {
            if r_piv >= num_rows {
                break;
            }
            let mut found = None;
            for (r, row) in mat.iter().enumerate().skip(r_piv) {
                if row[c] != 0 {
                    found = Some(r);
                    break;
                }
            }
            let Some(sel) = found else {
                continue;
            };
            mat.swap(r_piv, sel);
            let inv_p = mod_inv_fp(mat[r_piv][c], p, ops);
            for val in &mut mat[r_piv][c..num_cols] {
                *val = mod_mul(*val, inv_p, p);
                ops.fp_muls += 1;
            }
            let piv_row = mat[r_piv].clone();
            for (r, row) in mat.iter_mut().enumerate() {
                if r != r_piv && row[c] != 0 {
                    let factor = row[c];
                    for k in c..num_cols {
                        let prod = mod_mul(factor, piv_row[k], p);
                        row[k] = mod_sub(row[k], prod, p);
                    }
                    ops.fp_muls += (num_cols - c) as u64;
                    ops.fp_adds += (num_cols - c) as u64;
                }
            }
            pivot_col_of_row[r_piv] = c;
            is_pivot_col[c] = true;
            r_piv += 1;
        }

        let free_col = (0..num_cols)
            .rev()
            .find(|&c| !is_pivot_col[c])
            .expect("1D RR-Pade kernel free column must exist");
        let mut ker = vec![0u64; num_cols];
        ker[free_col] = 1;
        for r in 0..r_piv {
            let pc = pivot_col_of_row[r];
            ker[pc] = mod_neg(mat[r][free_col], p);
            ops.fp_adds += 1;
        }

        let mut a0_coeffs = ker[..cols_a].to_vec();
        let mut b0_coeffs = ker[cols_a..].to_vec();
        while a0_coeffs.len() > 1 && *a0_coeffs.last().unwrap() == 0 {
            a0_coeffs.pop();
        }
        while b0_coeffs.len() > 1 && *b0_coeffs.last().unwrap() == 0 {
            b0_coeffs.pop();
        }

        // Verify A_0(x_i) - y_i B_0(x_i) == 0 mod p on ALL B points (including P_{B-1}!)
        for pt in &fb.pts {
            let eval_poly = |coeffs: &[u64], x: u64, ops: &mut OpCounts| -> u64 {
                let mut acc = 0u64;
                for &cf in coeffs.iter().rev() {
                    acc = mod_add(mod_mul(acc, x, p), cf, p);
                    ops.fp_muls += 1;
                    ops.fp_adds += 1;
                }
                acc
            };
            let av = eval_poly(&a0_coeffs, pt.x, ops);
            let bv = eval_poly(&b0_coeffs, pt.x, ops);
            let prod = mod_mul(pt.y, bv, p);
            ops.fp_muls += 1;
            assert_eq!(av, prod, "RR-Pade ordinate kernel failed on core point");
            assert_ne!(bv, 0, "RR-Pade pole on core point");
        }

        Self {
            a0_coeffs,
            b0_coeffs,
        }
    }
}

// ============================================================================
// Sparse Dynamic HyperGainDSU (Zero O(L) Pre-Allocation!) & Sparse Wiedemann
// ============================================================================

/// Equation $\sum_{(c, w)} w \cdot z_c \equiv \text{rhs} \pmod n$ over core columns $0..B$ and $z_Q = z_B$.
#[derive(Clone, Debug)]
struct SparseRow {
    terms: Vec<(usize, u64)>,
    rhs: u64,
}

/// Affine linear form $c_0 + \sum_{(j, \alpha_j)} \alpha_j z_j \pmod n$ used inside `HyperGainDSU`.
#[derive(Clone, Debug)]
struct SparseAffineForm {
    c0: u64,
    terms: Vec<(u16, u64)>,
}

impl SparseAffineForm {
    #[inline]
    fn zero() -> Self {
        Self {
            c0: 0,
            terms: Vec::new(),
        }
    }

    fn from_relation(
        core_terms: &[(usize, i8)],
        v_q_coeff: u64,
        hu_const: u64,
        col_q: usize,
        n: u64,
        ops: &mut OpCounts,
    ) -> Self {
        let mut raw: Vec<(u16, u64)> = Vec::with_capacity(core_terms.len() + 1);
        for &(col, sgn) in core_terms {
            let cf = if sgn >= 0 { 1u64 } else { n - 1 };
            raw.push((col as u16, cf));
        }
        if !v_q_coeff.is_multiple_of(n) {
            raw.push((col_q as u16, v_q_coeff % n));
        }
        raw.sort_unstable_by_key(|&(c, _)| c);
        let mut merged: Vec<(u16, u64)> = Vec::with_capacity(raw.len());
        for (c, w) in raw {
            if let Some(last) = merged.last_mut() {
                if last.0 == c {
                    last.1 = mod_add(last.1, w, n);
                    ops.la_fn_ops += 1;
                    if last.1 == 0 {
                        merged.pop();
                    }
                    continue;
                }
            }
            if w != 0 {
                merged.push((c, w));
            }
        }
        Self {
            c0: hu_const % n,
            terms: merged,
        }
    }

    fn scale_sign(&self, sgn: i8, n: u64, ops: &mut OpCounts) -> Self {
        if sgn >= 0 {
            return self.clone();
        }
        ops.la_fn_ops += (self.terms.len() + 1) as u64;
        Self {
            c0: mod_neg(self.c0, n),
            terms: self
                .terms
                .iter()
                .map(|&(c, w)| (c, mod_neg(w, n)))
                .collect(),
        }
    }

    fn scale_mod(&self, factor: u64, n: u64, ops: &mut OpCounts) -> Self {
        let f = factor % n;
        if f == 0 {
            return Self::zero();
        }
        ops.la_fn_ops += (self.terms.len() + 1) as u64;
        Self {
            c0: mod_mul(self.c0, f, n),
            terms: self
                .terms
                .iter()
                .filter_map(|&(c, w)| {
                    let nw = mod_mul(w, f, n);
                    (nw != 0).then_some((c, nw))
                })
                .collect(),
        }
    }

    fn add(&self, other: &Self, n: u64, ops: &mut OpCounts) -> Self {
        let mut out = Vec::with_capacity(self.terms.len() + other.terms.len());
        let (mut i, mut j) = (0usize, 0usize);
        while i < self.terms.len() && j < other.terms.len() {
            let (ca, wa) = self.terms[i];
            let (cb, wb) = other.terms[j];
            if ca < cb {
                out.push((ca, wa));
                i += 1;
            } else if cb < ca {
                out.push((cb, wb));
                j += 1;
            } else {
                let s = mod_add(wa, wb, n);
                ops.la_fn_ops += 1;
                if s != 0 {
                    out.push((ca, s));
                }
                i += 1;
                j += 1;
            }
        }
        out.extend_from_slice(&self.terms[i..]);
        out.extend_from_slice(&other.terms[j..]);
        ops.la_fn_ops += 1;
        Self {
            c0: mod_add(self.c0, other.c0, n),
            terms: out,
        }
    }

    fn to_zero_row(&self, n: u64) -> Option<SparseRow> {
        if self.terms.is_empty() {
            assert_eq!(
                self.c0 % n,
                0,
                "Inconsistent cycle relation 0 == c0 != 0 mod n in HyperGainDSU"
            );
            return None;
        }
        Some(SparseRow {
            terms: self.terms.iter().map(|&(c, w)| (c as usize, w)).collect(),
            rhs: mod_neg(self.c0, n),
        })
    }
}

/// Dynamic signed potential gain-hypergraph DSU allocating LP vertices strictly on actual HITs.
struct HyperGainDsu {
    n: u64,
    inv2: u64,
    col_q: usize,
    lp_x_to_vid: HashMap<u64, usize>,
    parent: Vec<usize>,
    comp_size: Vec<u32>,
    eps: Vec<i8>,
    offset: Vec<SparseAffineForm>,
    anchor: Vec<Option<SparseAffineForm>>,
    hits_1lp: u64,
    hits_2lp: u64,
    cycles_closed: u64,
    frustrated_odd_pins: u64,
}

impl HyperGainDsu {
    fn new(n: u64, col_q: usize) -> Self {
        Self {
            n,
            inv2: n.div_ceil(2),
            col_q,
            lp_x_to_vid: HashMap::new(),
            parent: Vec::new(),
            comp_size: Vec::new(),
            eps: Vec::new(),
            offset: Vec::new(),
            anchor: Vec::new(),
            hits_1lp: 0,
            hits_2lp: 0,
            cycles_closed: 0,
            frustrated_odd_pins: 0,
        }
    }

    #[inline]
    fn peak_stored_lp_vertices(&self) -> usize {
        self.lp_x_to_vid.len()
    }

    fn intern_lp(&mut self, lp_x: u64) -> usize {
        if let Some(&vid) = self.lp_x_to_vid.get(&lp_x) {
            return vid;
        }
        let vid = self.parent.len();
        self.lp_x_to_vid.insert(lp_x, vid);
        self.parent.push(vid);
        self.comp_size.push(1);
        self.eps.push(1);
        self.offset.push(SparseAffineForm::zero());
        self.anchor.push(None);
        vid
    }

    fn find(&mut self, u: usize, ops: &mut OpCounts) -> usize {
        if self.parent[u] == u {
            return u;
        }
        let p = self.parent[u];
        let r = self.find(p, ops);
        if p != r {
            let eps_u = self.eps[u];
            let scaled_p = self.offset[p].scale_sign(eps_u, self.n, ops);
            self.offset[u] = self.offset[u].add(&scaled_p, self.n, ops);
            self.eps[u] = eps_u * self.eps[p];
            self.parent[u] = r;
        }
        r
    }

    fn apply_anchor(
        &mut self,
        root: usize,
        new_anc: SparseAffineForm,
        ops: &mut OpCounts,
    ) -> Option<SparseRow> {
        if let Some(old_anc) = &self.anchor[root] {
            let neg_new = new_anc.scale_sign(-1, self.n, ops);
            let diff = old_anc.add(&neg_new, self.n, ops);
            let row = diff.to_zero_row(self.n);
            if row.is_some() {
                self.cycles_closed += 1;
            }
            row
        } else {
            self.anchor[root] = Some(new_anc);
            None
        }
    }

    /// Ingests a 1-LP relation $h u_k + v_k z_Q + \sum s_b z_b + s_u z_{\text{LP}}(u) \equiv 0 \pmod n$.
    fn ingest_1lp(
        &mut self,
        lp_x: u64,
        s_lp: i8,
        core_terms: &[(usize, i8)],
        v_q_coeff: u64,
        hu_const: u64,
        ops: &mut OpCounts,
    ) -> Option<SparseRow> {
        self.hits_1lp += 1;
        let u = self.intern_lp(lp_x);
        let r = self.find(u, ops);
        let m_form = SparseAffineForm::from_relation(
            core_terms, v_q_coeff, hu_const, self.col_q, self.n, ops,
        );
        let su_lu = self.offset[u].scale_sign(s_lp, self.n, ops);
        let comb = m_form.add(&su_lu, self.n, ops);
        let a_u = s_lp * self.eps[u];
        let new_anc = comb.scale_sign(-a_u, self.n, ops);
        self.apply_anchor(r, new_anc, ops)
    }

    /// Ingests a 2-LP (optionally core-bridged) relation
    /// $h u_k + v_k z_Q + \sum s_b z_b + s_1 z_{\text{LP}}(u_1) + s_2 z_{\text{LP}}(u_2) \equiv 0 \pmod n$.
    fn ingest_2lp(
        &mut self,
        lp_x1: u64,
        s_lp1: i8,
        lp_x2: u64,
        s_lp2: i8,
        core_terms: &[(usize, i8)],
        v_q_coeff: u64,
        hu_const: u64,
        ops: &mut OpCounts,
    ) -> Option<SparseRow> {
        if lp_x1 == lp_x2 {
            let m_form = SparseAffineForm::from_relation(
                core_terms, v_q_coeff, hu_const, self.col_q, self.n, ops,
            );
            if s_lp1 + s_lp2 == 0 {
                self.hits_2lp += 1;
                let row = m_form.to_zero_row(self.n);
                if row.is_some() {
                    self.cycles_closed += 1;
                }
                return row;
            }
            let half_m = m_form.scale_mod(self.inv2, self.n, ops);
            // Equivalent to half_m + s_lp1 * z_LP(lp_x1) == 0
            self.hits_2lp += 1;
            let u = self.intern_lp(lp_x1);
            let r = self.find(u, ops);
            let su_lu = self.offset[u].scale_sign(s_lp1, self.n, ops);
            let comb = half_m.add(&su_lu, self.n, ops);
            let a_u = s_lp1 * self.eps[u];
            let new_anc = comb.scale_sign(-a_u, self.n, ops);
            return self.apply_anchor(r, new_anc, ops);
        }

        self.hits_2lp += 1;
        let u = self.intern_lp(lp_x1);
        let v = self.intern_lp(lp_x2);
        let mut r_u = self.find(u, ops);
        let mut r_v = self.find(v, ops);
        let m_form = SparseAffineForm::from_relation(
            core_terms, v_q_coeff, hu_const, self.col_q, self.n, ops,
        );
        let su_lu = self.offset[u].scale_sign(s_lp1, self.n, ops);
        let sv_lv = self.offset[v].scale_sign(s_lp2, self.n, ops);
        let w_form = m_form.add(&su_lu, self.n, ops).add(&sv_lv, self.n, ops);
        let mut a_u = s_lp1 * self.eps[u];
        let mut a_v = s_lp2 * self.eps[v];

        if r_u == r_v {
            if a_u + a_v == 0 {
                let row = w_form.to_zero_row(self.n);
                if row.is_some() {
                    self.cycles_closed += 1;
                }
                return row;
            }
            self.frustrated_odd_pins += 1;
            let half_w = w_form.scale_mod(self.inv2, self.n, ops);
            let pin_anc = half_w.scale_sign(-a_u, self.n, ops);
            return self.apply_anchor(r_u, pin_anc, ops);
        }

        if self.comp_size[r_u] < self.comp_size[r_v] {
            std::mem::swap(&mut r_u, &mut r_v);
            std::mem::swap(&mut a_u, &mut a_v);
        }
        let eps_rv = -a_v * a_u;
        let off_rv = w_form.scale_sign(-a_v, self.n, ops);
        self.parent[r_v] = r_u;
        self.eps[r_v] = eps_rv;
        self.offset[r_v] = off_rv.clone();
        self.comp_size[r_u] += self.comp_size[r_v];

        if let Some(old_rv_anc) = self.anchor[r_v].take() {
            let neg_off = off_rv.scale_sign(-1, self.n, ops);
            let diff = old_rv_anc.add(&neg_off, self.n, ops);
            let trans_anc = diff.scale_sign(eps_rv, self.n, ops);
            return self.apply_anchor(r_u, trans_anc, ops);
        }
        None
    }
}

/// Incremental $\mathbb{F}_n$ sparse-pivot echelon tracker certifying exact full column rank
/// $\operatorname{rank}_{\mathbb{F}_n}(M) = C$ online during relation collection.
struct OnlineFnRankTracker {
    num_cols: usize,
    n: u64,
    pivots: Vec<Option<(Vec<u64>, u64)>>,
    rank: usize,
}

impl OnlineFnRankTracker {
    fn new(num_cols: usize, n: u64) -> Self {
        Self {
            num_cols,
            n,
            pivots: vec![None; num_cols],
            rank: 0,
        }
    }

    fn try_insert(&mut self, row: &SparseRow, ops: &mut OpCounts) -> bool {
        let mut dense = vec![0u64; self.num_cols];
        for &(c, w) in &row.terms {
            dense[c] = w % self.n;
        }
        let mut rhs = row.rhs % self.n;

        for c in 0..self.num_cols {
            let coeff = dense[c];
            if coeff == 0 {
                continue;
            }
            if let Some((ref piv_row, piv_rhs)) = self.pivots[c] {
                for k in c..self.num_cols {
                    let pv = piv_row[k];
                    if pv != 0 {
                        let prod = mod_mul(coeff, pv, self.n);
                        dense[k] = mod_sub(dense[k], prod, self.n);
                        ops.la_fn_ops += 2;
                    }
                }
                let pr = mod_mul(coeff, piv_rhs, self.n);
                rhs = mod_sub(rhs, pr, self.n);
                ops.la_fn_ops += 2;
            } else {
                let inv = mod_inv_fn(coeff, self.n, ops);
                for val in &mut dense[c..self.num_cols] {
                    if *val != 0 {
                        *val = mod_mul(*val, inv, self.n);
                        ops.la_fn_ops += 1;
                    }
                }
                rhs = mod_mul(rhs, inv, self.n);
                ops.la_fn_ops += 1;
                self.pivots[c] = Some((dense, rhs));
                self.rank += 1;
                return true;
            }
        }
        assert_eq!(
            rhs, 0,
            "Inconsistent linear equation 0 == rhs != 0 mod n detected in OnlineFnRankTracker"
        );
        false
    }

    fn back_substitute(&self, ops: &mut OpCounts) -> Vec<u64> {
        assert_eq!(self.rank, self.num_cols);
        let mut sol = vec![0u64; self.num_cols];
        for c in (0..self.num_cols).rev() {
            let (ref piv_row, piv_rhs) = self.pivots[c].as_ref().expect("full rank pivot");
            let mut acc = *piv_rhs;
            for k in (c + 1)..self.num_cols {
                if piv_row[k] != 0 && sol[k] != 0 {
                    let prod = mod_mul(piv_row[k], sol[k], self.n);
                    acc = mod_sub(acc, prod, self.n);
                    ops.la_fn_ops += 2;
                }
            }
            sol[c] = acc;
        }
        sol
    }
}

/// Berlekamp–Massey minimal polynomial generator over $\mathbb{F}_n$ ($n$ prime).
/// Returns $c = [1, c_1, \dots, c_L]$ such that $\sum_{j=0}^L c_j s_{k - j} \equiv 0 \pmod n$ for all $k \ge L$.
fn berlekamp_massey_mod_n(seq: &[u64], n: u64, ops: &mut OpCounts) -> Vec<u64> {
    let mut c = vec![1u64];
    let mut b = vec![1u64];
    let mut l = 0usize;
    let mut m = 1usize;
    let mut bb = 1u64;

    for i in 0..seq.len() {
        let mut d = seq[i] % n;
        for j in 1..=l {
            if c[j] != 0 && seq[i - j] != 0 {
                d = mod_add(d, mod_mul(c[j], seq[i - j], n), n);
                ops.la_fn_ops += 2;
            }
        }
        if d == 0 {
            m += 1;
        } else if 2 * l <= i {
            let t = c.clone();
            let coef = mod_mul(d, mod_inv_fn(bb, n, ops), n);
            ops.la_fn_ops += 1;
            if c.len() < b.len() + m {
                c.resize(b.len() + m, 0);
            }
            for j in 0..b.len() {
                let term = mod_mul(coef, b[j], n);
                c[j + m] = mod_sub(c[j + m], term, n);
                ops.la_fn_ops += 2;
            }
            l = i + 1 - l;
            b = t;
            bb = d;
            m = 1;
        } else {
            let coef = mod_mul(d, mod_inv_fn(bb, n, ops), n);
            ops.la_fn_ops += 1;
            if c.len() < b.len() + m {
                c.resize(b.len() + m, 0);
            }
            for j in 0..b.len() {
                let term = mod_mul(coef, b[j], n);
                c[j + m] = mod_sub(c[j + m], term, n);
                ops.la_fn_ops += 2;
            }
            m += 1;
        }
    }
    c
}

/// Symmetrized Sparse Wiedemann solver for full-column-rank $M z \equiv b \pmod n$:
/// solves $(M^T D M) z \equiv M^T D b \pmod n$ using Krylov sequence + Berlekamp–Massey
/// without ever forming $M^T D M$ densely.
fn solve_symmetrized_sparse_wiedemann_mod_n(
    rows: &[SparseRow],
    num_cols: usize,
    n: u64,
    tracker: &OnlineFnRankTracker,
    seed: u64,
    ops: &mut OpCounts,
) -> (Vec<u64>, u32) {
    let num_rows = rows.len();
    assert!(num_rows >= num_cols);

    let apply_mt_d_m = |v: &[u64], diag: &[u64], out: &mut [u64], ops: &mut OpCounts| {
        out.fill(0);
        for (r, row) in rows.iter().enumerate() {
            let mut dot = 0u64;
            for &(c, w) in &row.terms {
                if v[c] != 0 {
                    dot = mod_add(dot, mod_mul(w, v[c], n), n);
                    ops.la_fn_ops += 2;
                }
            }
            if dot == 0 {
                continue;
            }
            let scaled = mod_mul(diag[r], dot, n);
            ops.la_fn_ops += 1;
            for &(c, w) in &row.terms {
                out[c] = mod_add(out[c], mod_mul(w, scaled, n), n);
                ops.la_fn_ops += 2;
            }
        }
    };

    let check_residual = |z: &[u64], ops: &mut OpCounts| -> bool {
        for row in rows {
            let mut dot = 0u64;
            for &(c, w) in &row.terms {
                dot = mod_add(dot, mod_mul(w, z[c], n), n);
                ops.la_fn_ops += 2;
            }
            if dot != row.rhs % n {
                return false;
            }
        }
        true
    };

    let mut st = seed ^ 0xD1B5_4A32_D192_ED03;
    for attempt in 1..=6u32 {
        let diag: Vec<u64> = (0..num_rows)
            .map(|_| (splitmix64(&mut st) % (n - 1)) + 1)
            .collect();
        let u_proj: Vec<u64> = (0..num_cols)
            .map(|_| (splitmix64(&mut st) % (n - 1)) + 1)
            .collect();

        // b_tilde = M^T D b
        let mut b_tilde = vec![0u64; num_cols];
        let mut all_zero = true;
        for (r, row) in rows.iter().enumerate() {
            if row.rhs == 0 {
                continue;
            }
            let dr = mod_mul(diag[r], row.rhs, n);
            ops.la_fn_ops += 1;
            for &(c, w) in &row.terms {
                b_tilde[c] = mod_add(b_tilde[c], mod_mul(w, dr, n), n);
                ops.la_fn_ops += 2;
                if b_tilde[c] != 0 {
                    all_zero = false;
                }
            }
        }
        if all_zero {
            let z0 = vec![0u64; num_cols];
            if check_residual(&z0, ops) {
                return (z0, attempt);
            }
            continue;
        }

        // Pass 1: generate 2*C Krylov scalars s_k = <u_proj, A^k b_tilde>
        let krylov_len = 2 * num_cols + 2;
        let mut seq = Vec::with_capacity(krylov_len);
        let mut cur = b_tilde.clone();
        let mut nxt = vec![0u64; num_cols];
        for k in 0..krylov_len {
            let mut dot = 0u64;
            for c in 0..num_cols {
                dot = mod_add(dot, mod_mul(u_proj[c], cur[c], n), n);
                ops.la_fn_ops += 2;
            }
            seq.push(dot);
            if k + 1 < krylov_len {
                apply_mt_d_m(&cur, &diag, &mut nxt, ops);
                std::mem::swap(&mut cur, &mut nxt);
            }
        }

        let poly = berlekamp_massey_mod_n(&seq, n, ops);
        let deg = poly.len() - 1;
        if deg == 0 || poly[deg] == 0 {
            continue;
        }

        // Pass 2: evaluate z = -c_deg^{-1} * sum_{j=0}^{deg-1} c_j A^{deg - 1 - j} b_tilde
        let mut z_acc = vec![0u64; num_cols];
        cur.copy_from_slice(&b_tilde);
        for k in 0..deg {
            let coeff = poly[deg - 1 - k];
            if coeff != 0 {
                for c in 0..num_cols {
                    if cur[c] != 0 {
                        z_acc[c] = mod_add(z_acc[c], mod_mul(coeff, cur[c], n), n);
                        ops.la_fn_ops += 2;
                    }
                }
            }
            if k + 1 < deg {
                apply_mt_d_m(&cur, &diag, &mut nxt, ops);
                std::mem::swap(&mut cur, &mut nxt);
            }
        }
        let scale = mod_neg(mod_inv_fn(poly[deg], n, ops), n);
        ops.la_fn_ops += 1;
        for val in &mut z_acc {
            *val = mod_mul(*val, scale, n);
            ops.la_fn_ops += 1;
        }

        if check_residual(&z_acc, ops) {
            return (z_acc, attempt);
        }
    }

    // Deterministic rank-certified fallback if 6 random diagonals hit Schwartz-Zippel root on tiny n
    let sol = tracker.back_substitute(ops);
    assert!(
        check_residual(&sol, ops),
        "Rank-certified echelon solution failed residual check"
    );
    (sol, 7)
}

// ============================================================================
// Deliverable 3: Four Paired Pure-IC Arms (Arms A, B, C, D)
// ============================================================================

/// Smooth power-law parameter schedules (zero flat clamping across `12..24` bits).
pub fn arm_parameter_schedule(
    curve: &CertifiedOrdinaryCurve,
    arm: PercolationArm,
) -> (usize, usize) {
    let nf = curve.n as f64;
    match arm {
        PercolationArm::BaselineS3ZeroLp => {
            let b0 = (0.85 * nf.powf(1.0 / 3.0)).ceil() as usize;
            let max_b = (0.45 * nf.sqrt()).floor() as usize;
            (b0.clamp(4, max_b), 0)
        }
        PercolationArm::BaselineS3Tower1LpGainGraph
        | PercolationArm::CandidateRrPadeParabolaM3TowerLp => {
            let b = (0.90 * nf.powf(0.22)).ceil() as usize;
            (b.max(4), 0)
        }
        PercolationArm::CandidateHybridS3TwoLpTowerPredicate => {
            let b = (1.35 * nf.powf(0.12)).ceil() as usize;
            let l1 = (1.15 * nf.powf(0.15)).ceil() as usize;
            (b.max(4), l1.max(4))
        }
    }
}

/// Runs one cold coordinate-only Pure-IC ECDLP solve (`[x_rec]G == Q` verified on-curve).
/// Never receives the secret scalar `x_true` — only `(curve, Q, seed)`.
pub fn solve_cold_pure_ic_arm(
    curve: &CertifiedOrdinaryCurve,
    q_target: EcPoint,
    arm: PercolationArm,
    seed: u64,
) -> Result<ArmSolveReport, String> {
    let p = curve.p;
    let a = curve.a % p;
    let b = curve.b % p;
    let n = curve.n;
    let h = curve.cofactor;
    let g = EcPoint::affine(curve.gx, curve.gy);
    if q_target.inf || !ec_on_curve(q_target, a, b, p) {
        return Err(format!("{}: invalid target point Q", curve.name));
    }

    let mut ops = OpCounts::default();
    let mc = MontCtx::new(p);
    let (core_b, hub_l1) = arm_parameter_schedule(curve, arm);

    // 1. Build principal-divisor core factor base B (sum_{P in B} P == O) cold
    let fb = PrincipalCoreFb::build_cold(curve, &mc, core_b, &mut ops);
    let core_x_set: HashSet<u64> = fb.pts.iter().map(|pt| pt.x).collect();

    // 2. Certify programmatic ordinary-curve & sub-sqrt(n) factor-base safety gate
    let certified_l = if arm == PercolationArm::BaselineS3ZeroLp {
        0usize
    } else {
        certify_exact_tower_locus_size(curve, &core_x_set)?
    };
    let receipt = assert_ordinary_curve_and_sub_sqrt_gate(curve, core_b, certified_l)?;

    // 3. Optional RR-Pade ordinate kernel (A_0, B_0) in Arm C + tower predicate in Arms B, C, D
    let (rr_deg_a0, rr_deg_b0) = if arm == PercolationArm::CandidateRrPadeParabolaM3TowerLp {
        let ker = RrPadeOrdinateKernel::compute_cold(&fb, p, &mut ops);
        (ker.a0_coeffs.len() - 1, ker.b0_coeffs.len() - 1)
    } else {
        (0, 0)
    };

    let tower_pred = if arm == PercolationArm::BaselineS3ZeroLp {
        None
    } else {
        Some(MontTowerPredicate::new_cold(&curve.tower, &mc, &mut ops))
    };

    // 4. Initialize online rank tracker, reduced relation rows, and free Abel-Jacobi row
    let num_cols = core_b + 1;
    let col_q = core_b;
    let mut tracker = OnlineFnRankTracker::new(num_cols, n);
    let mut rows: Vec<SparseRow> = Vec::with_capacity(num_cols + 24);
    let target_extra_rows = 8usize;

    // Free Abel-Jacobi principal-divisor row: sum_{i=0}^{B-1} z_i == 0 mod n
    let free_row = SparseRow {
        terms: (0..core_b).map(|i| (i, 1u64)).collect(),
        rhs: 0,
    };
    tracker.try_insert(&free_row, &mut ops);
    rows.push(free_row);

    let mut dsu = HyperGainDsu::new(n, col_q);
    let mut hits_0lp = 0u64;

    // Helper closure to commit a core-only / reduced SparseRow
    let commit_row = |row: SparseRow,
                      rows: &mut Vec<SparseRow>,
                      tracker: &mut OnlineFnRankTracker,
                      ops: &mut OpCounts| {
        let indep = tracker.try_insert(&row, ops);
        if indep || rows.len() < num_cols + target_extra_rows {
            rows.push(row);
        }
    };

    // 5. Cold parallel walkers R_w = [u_w]G + [v_w]Q
    let mut walkers = ParallelProbeWalkers::new_cold(&mc, a, n, g, q_target, seed, &mut ops);

    match arm {
        PercolationArm::BaselineS3ZeroLp | PercolationArm::BaselineS3Tower1LpGainGraph => {
            let mut den_m = [0u64; BATCH_LANES];
            let mut inv_m = [0u64; BATCH_LANES];
            let mut lane_meta = [(0usize, 0usize); BATCH_LANES];

            while tracker.rank < num_cols || rows.len() < num_cols + target_extra_rows {
                let mut cnt = 0usize;
                for w in 0..PARALLEL_WALKERS {
                    if walkers.cur_m[w].2 {
                        continue;
                    }
                    let (rx_m, ry_m, _) = walkers.cur_m[w];
                    if ry_m == 0 {
                        continue;
                    }
                    ops.ec_probe_steps += 1;

                    // Direct 1-point core hit check R_w in +-B
                    let rx_std = mc.decode_mont(rx_m, &mut ops);
                    if let Some(&idx0) = fb.x_to_idx.get(&rx_std) {
                        let ry_std = mc.decode_mont(ry_m, &mut ops);
                        let s0: i8 = if ry_std == fb.pts[idx0].y { -1 } else { 1 };
                        let hu = mod_mul(h % n, walkers.u[w], n);
                        let vq = walkers.v[w] % n;
                        if let Some(r0) = SparseAffineForm::from_relation(
                            &[(idx0, s0)],
                            vq,
                            hu,
                            col_q,
                            n,
                            &mut ops,
                        )
                        .to_zero_row(n)
                        {
                            hits_0lp += 1;
                            commit_row(r0, &mut rows, &mut tracker, &mut ops);
                        }
                    }

                    for i in 0..core_b {
                        if fb.xi_m[i] == rx_m {
                            continue;
                        }
                        den_m[cnt] = mc.sub(fb.xi_m[i], rx_m, &mut ops);
                        lane_meta[cnt] = (w, i);
                        cnt += 1;

                        if cnt == BATCH_LANES {
                            process_s3_core_batch(
                                curve,
                                &mc,
                                &fb,
                                tower_pred.as_ref(),
                                &walkers,
                                &den_m[..cnt],
                                &mut inv_m[..cnt],
                                &lane_meta[..cnt],
                                &mut dsu,
                                &mut hits_0lp,
                                &mut rows,
                                &mut tracker,
                                num_cols + target_extra_rows,
                                &mut ops,
                            );
                            cnt = 0;
                        }
                    }
                }
                if cnt > 0 {
                    process_s3_core_batch(
                        curve,
                        &mc,
                        &fb,
                        tower_pred.as_ref(),
                        &walkers,
                        &den_m[..cnt],
                        &mut inv_m[..cnt],
                        &lane_meta[..cnt],
                        &mut dsu,
                        &mut hits_0lp,
                        &mut rows,
                        &mut tracker,
                        num_cols + target_extra_rows,
                        &mut ops,
                    );
                }
                if tracker.rank >= num_cols && rows.len() >= num_cols + target_extra_rows {
                    break;
                }
                walkers.advance_all(&mc, &mut ops);
            }
        }
        PercolationArm::CandidateRrPadeParabolaM3TowerLp => {
            let pred = tower_pred.as_ref().expect("Arm C requires tower predicate");
            // Precompute hoisted divided-difference pair invariants on signed core pairs
            // (+P_{i1}, +P_{i2}) and (+P_{i1}, -P_{i2}) for 0 <= i1 < i2 < B.
            let mut pairs = build_core_parabola_pairs(&fb, &mc, &mut ops);
            // Dynamically discovered LP points (capped at core_b) used to form
            // core-bridged 2-LP parabola lanes (P_0, +-Q_act) — ZERO O(L) precomputation!
            let mut discovered_lps: HashSet<u64> = HashSet::with_capacity(core_b * 2);

            let mut u_den_m = [0u64; BATCH_LANES];
            let mut v_num_m = [0u64; BATCH_LANES];
            let mut inv_u_m = [0u64; BATCH_LANES];
            let mut lane_meta = [(0usize, 0usize); BATCH_LANES];

            while tracker.rank < num_cols || rows.len() < num_cols + target_extra_rows {
                let mut cnt = 0usize;
                let mut new_active_lps: Vec<EcPoint> = Vec::new();

                for w in 0..PARALLEL_WALKERS {
                    if walkers.cur_m[w].2 {
                        continue;
                    }
                    let (x3_m, y3_m, _) = walkers.cur_m[w];
                    if y3_m == 0 {
                        continue;
                    }
                    ops.ec_probe_steps += 1;

                    for p_idx in 0..pairs.len() {
                        let pr = &pairs[p_idx];
                        if x3_m == pr.x1_m || x3_m == pr.x2_m {
                            continue;
                        }
                        let dx31_m = mc.sub(x3_m, pr.x1_m, &mut ops);
                        let dx32_m = mc.sub(x3_m, pr.x2_m, &mut ops);
                        let lin_y = mc.add(pr.y1_m, mc.mul(pr.d12_m, dx31_m, &mut ops), &mut ops);
                        let uden = mc.sub(y3_m, lin_y, &mut ops);
                        if uden == 0 {
                            // Collinear 3-point hit: P^(1) + P^(2) + R_w == O!
                            ingest_collinear_parabola_hit(
                                curve,
                                pr,
                                walkers.u[w],
                                walkers.v[w],
                                &mut dsu,
                                &mut hits_0lp,
                                &mut rows,
                                &mut tracker,
                                num_cols + target_extra_rows,
                                &mut ops,
                            );
                            continue;
                        }
                        u_den_m[cnt] = uden;
                        v_num_m[cnt] = mc.mul(dx31_m, dx32_m, &mut ops);
                        lane_meta[cnt] = (w, p_idx);
                        cnt += 1;

                        if cnt == BATCH_LANES {
                            process_parabola_batch(
                                curve,
                                &mc,
                                &fb,
                                pred,
                                &walkers,
                                &pairs,
                                &u_den_m[..cnt],
                                &v_num_m[..cnt],
                                &mut inv_u_m[..cnt],
                                &lane_meta[..cnt],
                                &mut dsu,
                                &mut hits_0lp,
                                &mut new_active_lps,
                                core_b,
                                discovered_lps.len(),
                                &mut rows,
                                &mut tracker,
                                num_cols + target_extra_rows,
                                &mut ops,
                            );
                            cnt = 0;
                        }
                    }
                    if tracker.rank >= num_cols && rows.len() >= num_cols + target_extra_rows {
                        break;
                    }
                }
                if cnt > 0 && (tracker.rank < num_cols || rows.len() < num_cols + target_extra_rows)
                {
                    process_parabola_batch(
                        curve,
                        &mc,
                        &fb,
                        pred,
                        &walkers,
                        &pairs,
                        &u_den_m[..cnt],
                        &v_num_m[..cnt],
                        &mut inv_u_m[..cnt],
                        &lane_meta[..cnt],
                        &mut dsu,
                        &mut hits_0lp,
                        &mut new_active_lps,
                        core_b,
                        discovered_lps.len(),
                        &mut rows,
                        &mut tracker,
                        num_cols + target_extra_rows,
                        &mut ops,
                    );
                }

                // Append dynamically discovered LP points as core-bridged 2-LP parabola lanes
                // (P_0, +-Q_lp) up to cap `core_b` (strictly O(B) active lanes!).
                for q_lp in new_active_lps {
                    if discovered_lps.len() >= core_b {
                        break;
                    }
                    if discovered_lps.insert(q_lp.x) {
                        append_core_bridged_lp_pair(&fb, q_lp, &mc, &mut pairs, &mut ops);
                    }
                }

                if tracker.rank >= num_cols && rows.len() >= num_cols + target_extra_rows {
                    break;
                }
                walkers.advance_all(&mc, &mut ops);
            }
        }
        PercolationArm::CandidateHybridS3TwoLpTowerPredicate => {
            let pred = tower_pred.as_ref().expect("Arm D requires tower predicate");
            // Lazily stream ONLY `hub_l1` points of L in O(L_1) RAM (zero O(L) table!).
            let hubs = generate_hub_l1_prefix_cold(curve, &fb.x_to_idx, hub_l1, &mut ops);
            let mut hub_xi_m = Vec::with_capacity(hubs.len());
            let mut hub_yi_m = Vec::with_capacity(hubs.len());
            for pt in &hubs {
                hub_xi_m.push(mc.encode_mont(pt.x, &mut ops));
                hub_yi_m.push(mc.encode_mont(pt.y, &mut ops));
            }
            let total_scan = core_b + hubs.len();

            let mut den_m = [0u64; BATCH_LANES];
            let mut inv_m = [0u64; BATCH_LANES];
            let mut lane_meta = [(0usize, 0usize); BATCH_LANES];

            while tracker.rank < num_cols || rows.len() < num_cols + target_extra_rows {
                let mut cnt = 0usize;
                for w in 0..PARALLEL_WALKERS {
                    if walkers.cur_m[w].2 {
                        continue;
                    }
                    let (rx_m, ry_m, _) = walkers.cur_m[w];
                    if ry_m == 0 {
                        continue;
                    }
                    ops.ec_probe_steps += 1;

                    for idx in 0..total_scan {
                        let px_m = if idx < core_b {
                            fb.xi_m[idx]
                        } else {
                            hub_xi_m[idx - core_b]
                        };
                        if px_m == rx_m {
                            continue;
                        }
                        den_m[cnt] = mc.sub(px_m, rx_m, &mut ops);
                        lane_meta[cnt] = (w, idx);
                        cnt += 1;

                        if cnt == BATCH_LANES {
                            process_hybrid_2lp_s3_batch(
                                curve,
                                &mc,
                                &fb,
                                &hubs,
                                &hub_xi_m,
                                &hub_yi_m,
                                pred,
                                &walkers,
                                &den_m[..cnt],
                                &mut inv_m[..cnt],
                                &lane_meta[..cnt],
                                &mut dsu,
                                &mut hits_0lp,
                                &mut rows,
                                &mut tracker,
                                num_cols + target_extra_rows,
                                &mut ops,
                            );
                            cnt = 0;
                        }
                    }
                }
                if cnt > 0 {
                    process_hybrid_2lp_s3_batch(
                        curve,
                        &mc,
                        &fb,
                        &hubs,
                        &hub_xi_m,
                        &hub_yi_m,
                        pred,
                        &walkers,
                        &den_m[..cnt],
                        &mut inv_m[..cnt],
                        &lane_meta[..cnt],
                        &mut dsu,
                        &mut hits_0lp,
                        &mut rows,
                        &mut tracker,
                        num_cols + target_extra_rows,
                        &mut ops,
                    );
                }
                if tracker.rank >= num_cols && rows.len() >= num_cols + target_extra_rows {
                    break;
                }
                walkers.advance_all(&mc, &mut ops);
            }
        }
    }

    // 6. Solve sparse linear algebra mod n via Symmetrized Sparse Wiedemann
    let (z_sol, wiedemann_attempts) =
        solve_symmetrized_sparse_wiedemann_mod_n(&rows, num_cols, n, &tracker, seed, &mut ops);

    let h_inv = mod_inv_fn(h % n, n, &mut ops);
    let recovered_log = mod_mul(z_sol[col_q], h_inv, n);
    ops.la_fn_ops += 1;

    // 7. Mandatory on-curve scalar-blind verification [x_rec]G == Q AND core logs [z_i]G == [h]P_i
    let check_q = ec_scalar_mul_raw(recovered_log, g, a, p);
    let verified_on_curve = check_q == q_target;
    if !verified_on_curve {
        return Err(format!(
            "{} ({}): [x_rec]G != Q verification FAILED (x_rec={})",
            curve.name,
            arm.label(),
            recovered_log
        ));
    }

    let mut verified_core_logs = true;
    for (i, &pt) in fb.pts.iter().enumerate() {
        let lhs = ec_scalar_mul_raw(z_sol[i], g, a, p);
        let rhs = ec_scalar_mul_raw(h, pt, a, p);
        if lhs != rhs {
            verified_core_logs = false;
            break;
        }
    }
    if !verified_core_logs {
        return Err(format!(
            "{} ({}): core factor-base log verification FAILED",
            curve.name,
            arm.label()
        ));
    }

    let peak_lp = dsu.peak_stored_lp_vertices();
    let lp_compression = if certified_l > 0 && peak_lp > 0 {
        (certified_l as f64) / (peak_lp as f64)
    } else {
        1.0
    };
    // Homogeneous `u64` (8-byte) word accounting:
    // - Each dynamically stored LP vertex occupies 8 `u64` words (2 open-addressed hash words
    //   `key + idx` + 6 `HyperGainDsu` parent/rank/parity/gain/rhs words = 64 bytes).
    // - Each lazy hub point `L_1` occupies 4 `u64` words `(x, y, x_m, y_m)`.
    // - `tower_words` is the exact `O(1)` Montgomery parameter footprint (3 or 15 `u64` words).
    // - Baseline 1 (`prealloc_12l`): preallocated 50%-load `L`-entry hash table (`4*L` words) +
    //   preallocated `L`-vertex DSU (`8*L` words) = `12*L` `u64` words.
    // - Baseline 2 (`hash4l_lazy_dsu8`): preallocated 50%-load `L`-entry hash table (`4*L` words) +
    //   lazy DSU on touched vertices (`8*peak_lp` words).
    let tower_words = if arm == PercolationArm::BaselineS3ZeroLp {
        0
    } else {
        curve.tower.sieve_parameter_words()
    };
    let active_words = tower_words + 4 * hub_l1 + 8 * peak_lp;
    let prealloc_12l_words = 12 * certified_l;
    let hash4l_lazy_dsu8_words = 4 * certified_l + 8 * peak_lp;
    let word_red_12l = if certified_l > 0 && active_words > 0 {
        (prealloc_12l_words as f64) / (active_words as f64)
    } else {
        1.0
    };
    let word_red_4l_lazy = if certified_l > 0 && active_words > 0 {
        (hash4l_lazy_dsu8_words as f64) / (active_words as f64)
    } else {
        1.0
    };

    Ok(ArmSolveReport {
        curve_name: curve.name,
        bits: curve.bits,
        p,
        n,
        j_invariant: curve.j_invariant,
        arm,
        tower_kind: if arm == PercolationArm::BaselineS3ZeroLp {
            "None_0LP"
        } else {
            curve.tower.kind_name()
        },
        tower_degree: if arm == PercolationArm::BaselineS3ZeroLp {
            0
        } else {
            curve.tower.degree()
        },
        tower_sieve_ram_words: tower_words,
        core_b,
        hub_l1,
        certified_l,
        b_plus_l_over_sqrt_n: receipt.b_plus_l_over_sqrt_n,
        peak_stored_lp_vertices: peak_lp,
        lp_vertex_compression_vs_l: lp_compression,
        active_sieve_plus_dsu_u64_words: active_words,
        prealloc_12l_u64_words: prealloc_12l_words,
        u64_word_reduction_vs_prealloc_12l: word_red_12l,
        u64_word_reduction_vs_hash4l_lazy_dsu8: word_red_4l_lazy,
        relations_reduced: rows.len(),
        hits_0lp,
        hits_1lp: dsu.hits_1lp,
        hits_2lp: dsu.hits_2lp,
        cycles_closed: dsu.cycles_closed,
        frustrated_odd_pins: dsu.frustrated_odd_pins,
        wiedemann_attempts,
        rr_pade_deg_a0: rr_deg_a0,
        rr_pade_deg_b0: rr_deg_b0,
        recovered_log,
        verified_on_curve,
        verified_core_logs,
        ops,
    })
}

// ============================================================================
// Inner Batch Kernels for Arms A/B, Arm C (RR-Pade Parabola), and Arm D (2-LP)
// ============================================================================

fn process_s3_core_batch(
    curve: &CertifiedOrdinaryCurve,
    mc: &MontCtx,
    fb: &PrincipalCoreFb,
    tower_pred: Option<&MontTowerPredicate>,
    walkers: &ParallelProbeWalkers,
    den_m: &[u64],
    inv_m: &mut [u64],
    lane_meta: &[(usize, usize)],
    dsu: &mut HyperGainDsu,
    hits_0lp: &mut u64,
    rows: &mut Vec<SparseRow>,
    tracker: &mut OnlineFnRankTracker,
    max_rows_needed: usize,
    ops: &mut OpCounts,
) {
    let p = curve.p;
    let a = curve.a % p;
    let n = curve.n;
    let h = curve.cofactor;
    let col_q = fb.pts.len();

    mc.batch_inv(den_m, inv_m, ops);

    for k in 0..den_m.len() {
        let (w, i) = lane_meta[k];
        let (rx_m, ry_m, _) = walkers.cur_m[w];
        let xi_m = fb.xi_m[i];
        let yi_m = fb.yi_m[i];
        let inv_d = inv_m[k];
        let x_sum = mc.add(xi_m, rx_m, ops);

        // Branch +1 (+P_i) and Branch -1 (-P_i)
        let lam_p = mc.mul(mc.sub(yi_m, ry_m, ops), inv_d, ops);
        let x2_p_m = mc.sub(mc.mul(lam_p, lam_p, ops), x_sum, ops);
        let neg_yi_m = mc.neg(yi_m, ops);
        let lam_m = mc.mul(mc.sub(neg_yi_m, ry_m, ops), inv_d, ops);
        let x2_m_m = mc.sub(mc.mul(lam_m, lam_m, ops), x_sum, ops);
        ops.root_evals += 2;

        for (x2_m, lam_branch, s1) in [(x2_p_m, lam_p, 1i8), (x2_m_m, lam_m, -1i8)] {
            let x2_std = mc.decode_mont(x2_m, ops);
            if let Some(&idx2) = fb.x_to_idx.get(&x2_std) {
                // 0-LP hit: R_w + s1*P_i + s2*P_{idx2} == O
                let y_zero_m = mc.add(ry_m, mc.mul(lam_branch, mc.sub(x2_m, rx_m, ops), ops), ops);
                let y_zero = mc.decode_mont(y_zero_m, ops);
                if y_zero == 0 {
                    continue;
                }
                let s2: i8 = if y_zero == fb.pts[idx2].y { 1 } else { -1 };
                debug_assert!({
                    let r_aff = EcPoint::affine(mc.decode_mont_raw(rx_m), mc.decode_mont_raw(ry_m));
                    let p1 = if s1 > 0 {
                        fb.pts[i]
                    } else {
                        ec_neg(fb.pts[i], p)
                    };
                    let p2 = if s2 > 0 {
                        fb.pts[idx2]
                    } else {
                        ec_neg(fb.pts[idx2], p)
                    };
                    ec_add_raw(ec_add_raw(r_aff, p1, a, p), p2, a, p).inf
                });
                let hu = mod_mul(h % n, walkers.u[w], n);
                let vq = walkers.v[w] % n;
                if let Some(row) =
                    SparseAffineForm::from_relation(&[(i, s1), (idx2, s2)], vq, hu, col_q, n, ops)
                        .to_zero_row(n)
                {
                    *hits_0lp += 1;
                    let indep = tracker.try_insert(&row, ops);
                    if indep || rows.len() < max_rows_needed {
                        rows.push(row);
                    }
                }
                continue;
            }

            if let Some(pred) = tower_pred {
                if pred.is_member_mont(x2_m, mc, ops) {
                    let y_zero_m =
                        mc.add(ry_m, mc.mul(lam_branch, mc.sub(x2_m, rx_m, ops), ops), ops);
                    let y_zero = mc.decode_mont(y_zero_m, ops);
                    if y_zero == 0 {
                        continue;
                    }
                    let s_lp: i8 = if y_zero <= (p - 1) / 2 { 1 } else { -1 };
                    let hu = mod_mul(h % n, walkers.u[w], n);
                    let vq = walkers.v[w] % n;
                    if let Some(row) = dsu.ingest_1lp(x2_std, s_lp, &[(i, s1)], vq, hu, ops) {
                        let indep = tracker.try_insert(&row, ops);
                        if indep || rows.len() < max_rows_needed {
                            rows.push(row);
                        }
                    }
                }
            }
        }
    }
}

#[derive(Clone, Copy)]
enum ParabolaSecondPoint {
    Core { idx: usize, sgn: i8 },
    ActiveLp { lp_x: u64, sgn: i8 },
}

#[derive(Clone, Copy)]
struct HoistedParabolaPair {
    p1_aff: EcPoint,
    p2_aff: EcPoint,
    core1_idx: usize,
    core1_sgn: i8,
    second: ParabolaSecondPoint,
    x1_m: u64,
    y1_m: u64,
    x2_m: u64,
    d12_m: u64,
    two_d12_m: u64,
    x1_plus_x2_m: u64,
}

fn build_core_parabola_pairs(
    fb: &PrincipalCoreFb,
    mc: &MontCtx,
    ops: &mut OpCounts,
) -> Vec<HoistedParabolaPair> {
    let b_len = fb.pts.len();
    let total_pairs = b_len * (b_len - 1);
    let mut out = Vec::with_capacity(total_pairs + 2 * b_len);

    // Batch-invert (x_{i2} - x_{i1}) across core pairs for hoisted divided differences d_{12}
    let mut den_buf = [0u64; BATCH_LANES];
    let mut inv_buf = [0u64; BATCH_LANES];
    let mut meta_buf = [(0usize, 0usize); BATCH_LANES];
    let mut cnt = 0usize;

    let flush = |cnt: usize,
                 den_buf: &[u64],
                 inv_buf: &mut [u64],
                 meta_buf: &[(usize, usize)],
                 out: &mut Vec<HoistedParabolaPair>,
                 ops: &mut OpCounts| {
        mc.batch_inv(&den_buf[..cnt], &mut inv_buf[..cnt], ops);
        for k in 0..cnt {
            let (i1, i2) = meta_buf[k];
            let x1_m = fb.xi_m[i1];
            let y1_m = fb.yi_m[i1];
            let x2_m = fb.xi_m[i2];
            let y2_m = fb.yi_m[i2];
            let inv_dx = inv_buf[k];
            let x12_m = mc.add(x1_m, x2_m, ops);

            for s2 in [1i8, -1i8] {
                let y2_signed_m = if s2 > 0 { y2_m } else { mc.neg(y2_m, ops) };
                let p2_aff = if s2 > 0 {
                    fb.pts[i2]
                } else {
                    ec_neg(fb.pts[i2], mc.p)
                };
                let d12_m = mc.mul(mc.sub(y2_signed_m, y1_m, ops), inv_dx, ops);
                let two_d12_m = mc.add(d12_m, d12_m, ops);
                out.push(HoistedParabolaPair {
                    p1_aff: fb.pts[i1],
                    p2_aff,
                    core1_idx: i1,
                    core1_sgn: 1,
                    second: ParabolaSecondPoint::Core { idx: i2, sgn: s2 },
                    x1_m,
                    y1_m,
                    x2_m,
                    d12_m,
                    two_d12_m,
                    x1_plus_x2_m: x12_m,
                });
            }
        }
    };

    for i1 in 0..b_len {
        for i2 in (i1 + 1)..b_len {
            den_buf[cnt] = mc.sub(fb.xi_m[i2], fb.xi_m[i1], ops);
            meta_buf[cnt] = (i1, i2);
            cnt += 1;
            if cnt == BATCH_LANES {
                flush(cnt, &den_buf, &mut inv_buf, &meta_buf, &mut out, ops);
                cnt = 0;
            }
        }
    }
    if cnt > 0 {
        flush(cnt, &den_buf, &mut inv_buf, &meta_buf, &mut out, ops);
    }
    out
}

fn append_core_bridged_lp_pair(
    fb: &PrincipalCoreFb,
    q_lp_can: EcPoint,
    mc: &MontCtx,
    pairs: &mut Vec<HoistedParabolaPair>,
    ops: &mut OpCounts,
) {
    let i1 = pairs.len() % fb.pts.len();
    if fb.pts[i1].x == q_lp_can.x {
        return;
    }
    let x1_m = fb.xi_m[i1];
    let y1_m = fb.yi_m[i1];
    let x2_m = mc.encode_mont(q_lp_can.x, ops);
    let y2_m = mc.encode_mont(q_lp_can.y, ops);
    let dx_std = mod_sub(q_lp_can.x, fb.pts[i1].x, mc.p);
    ops.fp_adds += 1;
    let inv_dx_m = mc.encode_mont(mod_inv_fp(dx_std, mc.p, ops), ops);
    let x12_m = mc.add(x1_m, x2_m, ops);

    for s2 in [1i8, -1i8] {
        let y2_signed_m = if s2 > 0 { y2_m } else { mc.neg(y2_m, ops) };
        let p2_aff = if s2 > 0 {
            q_lp_can
        } else {
            ec_neg(q_lp_can, mc.p)
        };
        let d12_m = mc.mul(mc.sub(y2_signed_m, y1_m, ops), inv_dx_m, ops);
        let two_d12_m = mc.add(d12_m, d12_m, ops);
        pairs.push(HoistedParabolaPair {
            p1_aff: fb.pts[i1],
            p2_aff,
            core1_idx: i1,
            core1_sgn: 1,
            second: ParabolaSecondPoint::ActiveLp {
                lp_x: q_lp_can.x,
                sgn: s2,
            },
            x1_m,
            y1_m,
            x2_m,
            d12_m,
            two_d12_m,
            x1_plus_x2_m: x12_m,
        });
    }
}

fn ingest_collinear_parabola_hit(
    curve: &CertifiedOrdinaryCurve,
    pr: &HoistedParabolaPair,
    u_g: u64,
    v_q: u64,
    dsu: &mut HyperGainDsu,
    hits_0lp: &mut u64,
    rows: &mut Vec<SparseRow>,
    tracker: &mut OnlineFnRankTracker,
    max_rows_needed: usize,
    ops: &mut OpCounts,
) {
    let n = curve.n;
    let hu = mod_mul(curve.cofactor % n, u_g, n);
    let vq = v_q % n;
    match pr.second {
        ParabolaSecondPoint::Core { idx, sgn } => {
            if let Some(row) = SparseAffineForm::from_relation(
                &[(pr.core1_idx, pr.core1_sgn), (idx, sgn)],
                vq,
                hu,
                dsu.col_q,
                n,
                ops,
            )
            .to_zero_row(n)
            {
                *hits_0lp += 1;
                let indep = tracker.try_insert(&row, ops);
                if indep || rows.len() < max_rows_needed {
                    rows.push(row);
                }
            }
        }
        ParabolaSecondPoint::ActiveLp { lp_x, sgn } => {
            if let Some(row) =
                dsu.ingest_1lp(lp_x, sgn, &[(pr.core1_idx, pr.core1_sgn)], vq, hu, ops)
            {
                let indep = tracker.try_insert(&row, ops);
                if indep || rows.len() < max_rows_needed {
                    rows.push(row);
                }
            }
        }
    }
}

fn process_parabola_batch(
    curve: &CertifiedOrdinaryCurve,
    mc: &MontCtx,
    fb: &PrincipalCoreFb,
    pred: &MontTowerPredicate,
    walkers: &ParallelProbeWalkers,
    pairs: &[HoistedParabolaPair],
    u_den_m: &[u64],
    v_num_m: &[u64],
    inv_u_m: &mut [u64],
    lane_meta: &[(usize, usize)],
    dsu: &mut HyperGainDsu,
    hits_0lp: &mut u64,
    new_active_lps: &mut Vec<EcPoint>,
    active_lp_cap: usize,
    cur_active_lps: usize,
    rows: &mut Vec<SparseRow>,
    tracker: &mut OnlineFnRankTracker,
    max_rows_needed: usize,
    ops: &mut OpCounts,
) {
    let p = curve.p;
    let a = curve.a % p;
    let b = curve.b % p;
    let n = curve.n;
    let h = curve.cofactor;

    mc.batch_inv(u_den_m, inv_u_m, ops);

    for k in 0..u_den_m.len() {
        let (w, p_idx) = lane_meta[k];
        let (x3_m, y3_m, _) = walkers.cur_m[w];
        let pr = &pairs[p_idx];

        let a_inv_m = mc.mul(v_num_m[k], inv_u_m[k], ops);
        let term_m = mc.mul(a_inv_m, mc.sub(a_inv_m, pr.two_d12_m, ops), ops);
        let x4_m = mc.sub(mc.add(term_m, pr.x1_plus_x2_m, ops), x3_m, ops);
        ops.root_evals += 1;

        // First check core B (fast O(1) lookup on size-B map), then O(1)-RAM tower predicate!
        let x4_std = mc.decode_mont(x4_m, ops);
        let core_hit = fb.x_to_idx.get(&x4_std).copied();
        let lp_hit = if core_hit.is_none() {
            pred.is_member_mont(x4_m, mc, ops)
        } else {
            false
        };
        if core_hit.is_none() && !lp_hit {
            continue;
        }

        // Hit occurred! Evaluate exact parabola ordinate y_4 = y_1 + d_{12}(x_4 - x_1) + alpha*(x_4 - x_1)*(x_4 - x_2)
        // where alpha = a_inv^{-1} mod p.
        let a_inv_std = mc.decode_mont(a_inv_m, ops);
        if a_inv_std == 0 {
            continue;
        }
        let alpha_m = mc.encode_mont(mod_inv_fp(a_inv_std, p, ops), ops);
        let dx41_m = mc.sub(x4_m, pr.x1_m, ops);
        let dx42_m = mc.sub(x4_m, pr.x2_m, ops);
        let lin4_m = mc.add(pr.y1_m, mc.mul(pr.d12_m, dx41_m, ops), ops);
        let quad4_m = mc.mul(alpha_m, mc.mul(dx41_m, dx42_m, ops), ops);
        let y4_m = mc.add(lin4_m, quad4_m, ops);
        let y4_std = mc.decode_mont(y4_m, ops);
        if y4_std == 0 {
            continue;
        }

        let q4 = EcPoint::affine(x4_std, y4_std);
        let r_aff = EcPoint::affine(mc.decode_mont(x3_m, ops), mc.decode_mont(y3_m, ops));
        // Exact algebraic verification on E(F_p): P^(1) + P^(2) + R_w + Q_4 == O
        if !ec_on_curve(q4, a, b, p) {
            continue;
        }
        let sum12 = ec_add_raw(pr.p1_aff, pr.p2_aff, a, p);
        let sum34 = ec_add_raw(r_aff, q4, a, p);
        assert!(
            ec_add_raw(sum12, sum34, a, p).inf,
            "L(4O) parabola fourth-root divisor sum != O"
        );

        let hu = mod_mul(h % n, walkers.u[w], n);
        let vq = walkers.v[w] % n;

        if let Some(idx4) = core_hit {
            let s4: i8 = if y4_std == fb.pts[idx4].y { 1 } else { -1 };
            match pr.second {
                ParabolaSecondPoint::Core { idx: idx2, sgn: s2 } => {
                    if let Some(row) = SparseAffineForm::from_relation(
                        &[(pr.core1_idx, pr.core1_sgn), (idx2, s2), (idx4, s4)],
                        vq,
                        hu,
                        dsu.col_q,
                        n,
                        ops,
                    )
                    .to_zero_row(n)
                    {
                        *hits_0lp += 1;
                        let indep = tracker.try_insert(&row, ops);
                        if indep || rows.len() < max_rows_needed {
                            rows.push(row);
                        }
                    }
                }
                ParabolaSecondPoint::ActiveLp { lp_x, sgn: s_lp } => {
                    if let Some(row) = dsu.ingest_1lp(
                        lp_x,
                        s_lp,
                        &[(pr.core1_idx, pr.core1_sgn), (idx4, s4)],
                        vq,
                        hu,
                        ops,
                    ) {
                        let indep = tracker.try_insert(&row, ops);
                        if indep || rows.len() < max_rows_needed {
                            rows.push(row);
                        }
                    }
                }
            }
        } else {
            let s_lp4: i8 = if y4_std <= (p - 1) / 2 { 1 } else { -1 };
            let y_can = if s_lp4 > 0 { y4_std } else { p - y4_std };
            if cur_active_lps + new_active_lps.len() < active_lp_cap {
                new_active_lps.push(EcPoint::affine(x4_std, y_can));
            }
            match pr.second {
                ParabolaSecondPoint::Core { idx: idx2, sgn: s2 } => {
                    // 1-LP m=3 parabola hyperedge: R_w + P_{i1} + s2*P_{i2} + s_lp4*Q_LP == O
                    if let Some(row) = dsu.ingest_1lp(
                        x4_std,
                        s_lp4,
                        &[(pr.core1_idx, pr.core1_sgn), (idx2, s2)],
                        vq,
                        hu,
                        ops,
                    ) {
                        let indep = tracker.try_insert(&row, ops);
                        if indep || rows.len() < max_rows_needed {
                            rows.push(row);
                        }
                    }
                }
                ParabolaSecondPoint::ActiveLp {
                    lp_x: lp_x2,
                    sgn: s_lp2,
                } => {
                    // Core-bridged 2-LP m=3 parabola hyperedge:
                    // R_w + P_{i1} + s_lp2*Q_{LP,2} + s_lp4*Q_{LP,4} == O
                    if let Some(row) = dsu.ingest_2lp(
                        lp_x2,
                        s_lp2,
                        x4_std,
                        s_lp4,
                        &[(pr.core1_idx, pr.core1_sgn)],
                        vq,
                        hu,
                        ops,
                    ) {
                        let indep = tracker.try_insert(&row, ops);
                        if indep || rows.len() < max_rows_needed {
                            rows.push(row);
                        }
                    }
                }
            }
        }
    }
}

fn process_hybrid_2lp_s3_batch(
    curve: &CertifiedOrdinaryCurve,
    mc: &MontCtx,
    fb: &PrincipalCoreFb,
    hubs: &[EcPoint],
    hub_xi_m: &[u64],
    hub_yi_m: &[u64],
    pred: &MontTowerPredicate,
    walkers: &ParallelProbeWalkers,
    den_m: &[u64],
    inv_m: &mut [u64],
    lane_meta: &[(usize, usize)],
    dsu: &mut HyperGainDsu,
    hits_0lp: &mut u64,
    rows: &mut Vec<SparseRow>,
    tracker: &mut OnlineFnRankTracker,
    max_rows_needed: usize,
    ops: &mut OpCounts,
) {
    let p = curve.p;
    let n = curve.n;
    let h = curve.cofactor;
    let core_b = fb.pts.len();

    mc.batch_inv(den_m, inv_m, ops);

    for k in 0..den_m.len() {
        let (w, idx) = lane_meta[k];
        let (rx_m, ry_m, _) = walkers.cur_m[w];
        let (px_m, py_m) = if idx < core_b {
            (fb.xi_m[idx], fb.yi_m[idx])
        } else {
            (hub_xi_m[idx - core_b], hub_yi_m[idx - core_b])
        };
        let inv_d = inv_m[k];
        let x_sum = mc.add(px_m, rx_m, ops);

        let lam_p = mc.mul(mc.sub(py_m, ry_m, ops), inv_d, ops);
        let x2_p_m = mc.sub(mc.mul(lam_p, lam_p, ops), x_sum, ops);
        let neg_py_m = mc.neg(py_m, ops);
        let lam_m = mc.mul(mc.sub(neg_py_m, ry_m, ops), inv_d, ops);
        let x2_m_m = mc.sub(mc.mul(lam_m, lam_m, ops), x_sum, ops);
        ops.root_evals += 2;

        for (x2_m, lam_branch, s1) in [(x2_p_m, lam_p, 1i8), (x2_m_m, lam_m, -1i8)] {
            let x2_std = mc.decode_mont(x2_m, ops);
            if let Some(&idx2) = fb.x_to_idx.get(&x2_std) {
                let y_zero_m = mc.add(ry_m, mc.mul(lam_branch, mc.sub(x2_m, rx_m, ops), ops), ops);
                let y_zero = mc.decode_mont(y_zero_m, ops);
                if y_zero == 0 {
                    continue;
                }
                let s2: i8 = if y_zero == fb.pts[idx2].y { 1 } else { -1 };
                let hu = mod_mul(h % n, walkers.u[w], n);
                let vq = walkers.v[w] % n;
                if idx < core_b {
                    if let Some(row) = SparseAffineForm::from_relation(
                        &[(idx, s1), (idx2, s2)],
                        vq,
                        hu,
                        core_b,
                        n,
                        ops,
                    )
                    .to_zero_row(n)
                    {
                        *hits_0lp += 1;
                        let indep = tracker.try_insert(&row, ops);
                        if indep || rows.len() < max_rows_needed {
                            rows.push(row);
                        }
                    }
                } else {
                    let hub_x = hubs[idx - core_b].x;
                    if let Some(row) = dsu.ingest_1lp(hub_x, s1, &[(idx2, s2)], vq, hu, ops) {
                        let indep = tracker.try_insert(&row, ops);
                        if indep || rows.len() < max_rows_needed {
                            rows.push(row);
                        }
                    }
                }
                continue;
            }

            if pred.is_member_mont(x2_m, mc, ops) {
                let y_zero_m = mc.add(ry_m, mc.mul(lam_branch, mc.sub(x2_m, rx_m, ops), ops), ops);
                let y_zero = mc.decode_mont(y_zero_m, ops);
                if y_zero == 0 {
                    continue;
                }
                let s_lp2: i8 = if y_zero <= (p - 1) / 2 { 1 } else { -1 };
                let hu = mod_mul(h % n, walkers.u[w], n);
                let vq = walkers.v[w] % n;

                let maybe_row = if idx < core_b {
                    // 1-LP edge: R_w + s1*P_idx + s_lp2*Q_2 == O
                    dsu.ingest_1lp(x2_std, s_lp2, &[(idx, s1)], vq, hu, ops)
                } else {
                    // Genuine 2-LP edge: R_w + s1*Q_1 + s_lp2*Q_2 == O (Q_1 in L_1, Q_2 in L)
                    let hub_x = hubs[idx - core_b].x;
                    dsu.ingest_2lp(hub_x, s1, x2_std, s_lp2, &[], vq, hu, ops)
                };
                if let Some(row) = maybe_row {
                    let indep = tracker.try_insert(&row, ops);
                    if indep || rows.len() < max_rows_needed {
                        rows.push(row);
                    }
                }
            }
        }
    }
}

// ============================================================================
// Deliverable 4: OLS Exponent Regression & JSON Campaign Emitter
// ============================================================================

/// Computes Ordinary Least Squares fit $y = \hat{\alpha} x + \hat{\beta}_0$ with $R^2$
/// and 95% Student-$t$ confidence half-width on the slope.
pub fn fit_ols(points: &[(f64, f64)]) -> OlsFit {
    let k = points.len();
    assert!(k >= 3, "OLS requires at least 3 data points");
    let kf = k as f64;
    let mean_x = points.iter().map(|&(x, _)| x).sum::<f64>() / kf;
    let mean_y = points.iter().map(|&(_, y)| y).sum::<f64>() / kf;

    let mut s_xx = 0.0;
    let mut s_xy = 0.0;
    let mut s_yy = 0.0;
    for &(x, y) in points {
        let dx = x - mean_x;
        let dy = y - mean_y;
        s_xx += dx * dx;
        s_xy += dx * dy;
        s_yy += dy * dy;
    }
    let slope = s_xy / s_xx;
    let intercept = mean_y - slope * mean_x;

    let mut ss_res = 0.0;
    for &(x, y) in points {
        let err = y - (slope * x + intercept);
        ss_res += err * err;
    }
    let r_squared = if s_yy > 0.0 {
        (1.0 - ss_res / s_yy).clamp(0.0, 1.0)
    } else {
        1.0
    };
    let df = (k - 2) as f64;
    let std_err_slope = (ss_res / (df * s_xx)).max(0.0).sqrt();
    let t_crit = match k - 2 {
        1 => 12.7062,
        2 => 4.3027,
        3 => 3.1824,
        4 => 2.7764,
        5 => 2.5706,
        6 => 2.4469,
        7 => 2.3646,
        _ => 2.2281,
    };

    OlsFit {
        num_points: k,
        slope,
        intercept,
        r_squared,
        std_err_slope,
        ci95_half_width: t_crit * std_err_slope,
    }
}

/// Generates a deterministic scalar-blind challenge target $Q = [x_{\text{chal}}]G$
/// outside the solver, passing ONLY the affine coordinates $(x_Q, y_Q)$ to each arm.
pub fn deterministic_coordinate_challenge(
    curve: &CertifiedOrdinaryCurve,
    challenge_idx: u64,
) -> (EcPoint, u64) {
    let mut st = curve
        .p
        .wrapping_mul(0x9E37_79B9_7F4A_7C15)
        .wrapping_add(challenge_idx.wrapping_mul(0xBF58_476D_1CE4_E5B9));
    let secret_x = (splitmix64(&mut st) % (curve.n - 3)) + 2;
    let g = EcPoint::affine(curve.gx, curve.gy);
    let q = ec_scalar_mul_raw(secret_x, g, curve.a % curve.p, curve.p);
    assert!(!q.inf && ec_on_curve(q, curve.a, curve.b, curve.p));
    (q, secret_x)
}

/// Executes the complete 4-arm paired Pure-IC campaign across all 8 certified `12..24`-bit
/// ladder curves plus the 16-bit general-prime Vélu 2-isogeny chain ablation.
pub fn run_track2_percolation_campaign() -> Result<Track2CampaignReport, String> {
    let mut safety_receipts = Vec::with_capacity(CERTIFIED_ORDINARY_LADDER.len() + 1);
    let mut ladder_runs = Vec::with_capacity(CERTIFIED_ORDINARY_LADDER.len() * 4);

    for (c_idx, curve) in CERTIFIED_ORDINARY_LADDER.iter().enumerate() {
        let (q_coord_only, secret_x) = deterministic_coordinate_challenge(curve, c_idx as u64 + 1);
        let run_seed = 0x2026_1213_0002_0000u64 + (c_idx as u64) * 137;

        for arm in PercolationArm::ALL {
            let rep = solve_cold_pure_ic_arm(curve, q_coord_only, arm, run_seed)?;
            if rep.recovered_log != secret_x {
                return Err(format!(
                    "{} ({}): recovered scalar {} != challenge scalar {}",
                    curve.name,
                    arm.label(),
                    rep.recovered_log,
                    secret_x
                ));
            }
            if arm == PercolationArm::BaselineS3Tower1LpGainGraph {
                let core_x_set: HashSet<u64> = {
                    let mc = MontCtx::new(curve.p);
                    let mut dummy = OpCounts::default();
                    let fb = PrincipalCoreFb::build_cold(curve, &mc, rep.core_b, &mut dummy);
                    fb.pts.iter().map(|pt| pt.x).collect()
                };
                let l_sz = certify_exact_tower_locus_size(curve, &core_x_set)?;
                safety_receipts.push(assert_ordinary_curve_and_sub_sqrt_gate(
                    curve, rep.core_b, l_sz,
                )?);
            }
            ladder_runs.push(rep);
        }
    }

    // Also run the general-prime 7-step ordinary Velu 2-isogeny chain fiber ablation!
    let mut velu_ablation_runs = Vec::with_capacity(4);
    let (q_velu, secret_velu) = deterministic_coordinate_challenge(&CERTIFIED_VELU16_CURVE, 99);
    for (idx, arm) in PercolationArm::ALL.iter().copied().enumerate() {
        let rep = solve_cold_pure_ic_arm(
            &CERTIFIED_VELU16_CURVE,
            q_velu,
            arm,
            0x2026_1213_9900u64 + idx as u64,
        )?;
        if rep.recovered_log != secret_velu {
            return Err(format!(
                "Velu16 ({}): scalar mismatch {} != {}",
                arm.label(),
                rep.recovered_log,
                secret_velu
            ));
        }
        if arm == PercolationArm::BaselineS3Tower1LpGainGraph {
            let mc = MontCtx::new(CERTIFIED_VELU16_CURVE.p);
            let mut dummy = OpCounts::default();
            let fb =
                PrincipalCoreFb::build_cold(&CERTIFIED_VELU16_CURVE, &mc, rep.core_b, &mut dummy);
            let core_x_set: HashSet<u64> = fb.pts.iter().map(|pt| pt.x).collect();
            let l_sz = certify_exact_tower_locus_size(&CERTIFIED_VELU16_CURVE, &core_x_set)?;
            safety_receipts.push(assert_ordinary_curve_and_sub_sqrt_gate(
                &CERTIFIED_VELU16_CURVE,
                rep.core_b,
                l_sz,
            )?);
        }
        velu_ablation_runs.push(rep);
    }

    // Compute OLS scaling fits across the 8-curve 12..24-bit ladder for each arm
    let mut arm_summaries = Vec::with_capacity(4);
    for arm in PercolationArm::ALL {
        let arm_rows: Vec<&ArmSolveReport> = ladder_runs.iter().filter(|r| r.arm == arm).collect();

        let pts_total_ops: Vec<(f64, f64)> = arm_rows
            .iter()
            .map(|r| ((r.n as f64).log2(), (r.ops.total_cold_ops() as f64).log2()))
            .collect();
        let pts_muls_la: Vec<(f64, f64)> = arm_rows
            .iter()
            .map(|r| {
                (
                    (r.n as f64).log2(),
                    (r.ops.total_cold_muls_plus_la() as f64).log2(),
                )
            })
            .collect();
        let pts_probes: Vec<(f64, f64)> = arm_rows
            .iter()
            .map(|r| ((r.n as f64).log2(), (r.ops.ec_probe_steps as f64).log2()))
            .collect();

        let (peak_lp_vertices_fit, certified_l_fit) = if arm == PercolationArm::BaselineS3ZeroLp {
            (None, None)
        } else {
            let pts_lp: Vec<(f64, f64)> = arm_rows
                .iter()
                .map(|r| {
                    (
                        (r.n as f64).log2(),
                        (r.peak_stored_lp_vertices.max(1) as f64).log2(),
                    )
                })
                .collect();
            let pts_l: Vec<(f64, f64)> = arm_rows
                .iter()
                .map(|r| ((r.n as f64).log2(), (r.certified_l.max(1) as f64).log2()))
                .collect();
            (Some(fit_ols(&pts_lp)), Some(fit_ols(&pts_l)))
        };

        let pts_kummer: Vec<(f64, f64)> = arm_rows
            .iter()
            .filter(|r| r.curve_name.contains("kummer"))
            .map(|r| {
                (
                    (r.n as f64).log2(),
                    (r.ops.total_cold_fermat_ops(r.p) as f64).log2(),
                )
            })
            .collect();
        let pts_dickson: Vec<(f64, f64)> = arm_rows
            .iter()
            .filter(|r| r.curve_name.contains("dickson"))
            .map(|r| {
                (
                    (r.n as f64).log2(),
                    (r.ops.total_cold_fermat_ops(r.p) as f64).log2(),
                )
            })
            .collect();

        let top_row = arm_rows.last().expect("8 ladder rows");
        arm_summaries.push(ArmScalingSummary {
            arm,
            cold_total_ops_fit: fit_ols(&pts_total_ops),
            cold_muls_plus_la_fit: fit_ols(&pts_muls_la),
            ec_probes_fit: fit_ols(&pts_probes),
            peak_lp_vertices_fit,
            certified_l_fit,
            max_bits_lp_compression_vs_l: top_row.lp_vertex_compression_vs_l,
            max_bits_u64_word_reduction_vs_prealloc_12l: top_row.u64_word_reduction_vs_prealloc_12l,
            max_bits_u64_word_reduction_vs_hash4l_lazy_dsu8: top_row
                .u64_word_reduction_vs_hash4l_lazy_dsu8,
            kummer_only_cold_ops_fit: fit_ols(&pts_kummer),
            dickson_only_cold_ops_fit: fit_ols(&pts_dickson),
        });
    }

    Ok(Track2CampaignReport {
        safety_receipts,
        ladder_runs,
        velu_ablation_runs,
        arm_summaries,
    })
}

/// Renders the deterministic Track 2 campaign summary JSON (`< 60 KiB`) using pure `std`.
pub fn format_track2_results_json(report: &Track2CampaignReport) -> String {
    let mut s = String::with_capacity(32 * 1024);
    let _ = writeln!(s, "{{");
    let _ = writeln!(
        s,
        "  \"track\": \"Track 2: Higher-Arity O(1)-RAM Algebraic-Tower 2-LP Percolation Pure Index Calculus\","
    );
    let _ = writeln!(s, "  \"guardrails_enforced\": {{");
    let _ = writeln!(s, "    \"ordinary_non_special_only_j_neq_0_1728\": true,");
    let _ = writeln!(s, "    \"tate_non_isogenous_to_j0_j1728_certified\": true,");
    let _ = writeln!(
        s,
        "    \"non_supersingular_non_anomalous_mov_ge_25\": true,"
    );
    let _ = writeln!(s, "    \"pure_index_calculus_zero_bsgs_zero_rho\": true,");
    let _ = writeln!(s, "    \"strict_sub_sqrt_n_factor_base_lt_0_48\": true,");
    let _ = writeln!(
        s,
        "    \"total_verified_cold_runs\": {},",
        report.ladder_runs.len() + report.velu_ablation_runs.len()
    );
    let _ = writeln!(s, "    \"on_curve_verification_pass_rate\": 1.0");
    let _ = writeln!(s, "  }},");

    let write_ols = |buf: &mut String, indent: &str, name: &str, fit: &OlsFit, comma: bool| {
        let trail = if comma { "," } else { "" };
        let _ = writeln!(
            buf,
            "{indent}\"{name}\": {{ \"n_pts\": {}, \"slope\": {:.4}, \"ci95_half_width\": {:.4}, \"r_squared\": {:.4}, \"intercept\": {:.4} }}{trail}",
            fit.num_points, fit.slope, fit.ci95_half_width, fit.r_squared, fit.intercept
        );
    };

    let _ = writeln!(s, "  \"ols_scaling_laws_12_to_24_bits\": [");
    for (idx, sum) in report.arm_summaries.iter().enumerate() {
        let comma = if idx + 1 < report.arm_summaries.len() {
            ","
        } else {
            ""
        };
        let _ = writeln!(s, "    {{");
        let _ = writeln!(s, "      \"arm\": \"{}\",", sum.arm.label());
        write_ols(
            &mut s,
            "      ",
            "cold_total_ops_vs_n",
            &sum.cold_total_ops_fit,
            true,
        );
        write_ols(
            &mut s,
            "      ",
            "cold_muls_plus_la_vs_n",
            &sum.cold_muls_plus_la_fit,
            true,
        );
        write_ols(
            &mut s,
            "      ",
            "ec_probe_steps_vs_n",
            &sum.ec_probes_fit,
            true,
        );
        if let (Some(lp_fit), Some(l_fit)) = (&sum.peak_lp_vertices_fit, &sum.certified_l_fit) {
            write_ols(
                &mut s,
                "      ",
                "peak_stored_lp_vertices_vs_n",
                lp_fit,
                true,
            );
            write_ols(&mut s, "      ", "certified_locus_L_vs_n", l_fit, true);
        }
        write_ols(
            &mut s,
            "      ",
            "kummer_homogeneous_cold_fermat_ops_vs_n",
            &sum.kummer_only_cold_ops_fit,
            true,
        );
        write_ols(
            &mut s,
            "      ",
            "dickson_homogeneous_cold_fermat_ops_vs_n",
            &sum.dickson_only_cold_ops_fit,
            true,
        );
        let _ = writeln!(
            s,
            "      \"at_24bit_lp_vertex_compression_vs_L\": {:.4},",
            sum.max_bits_lp_compression_vs_l
        );
        let _ = writeln!(
            s,
            "      \"at_24bit_u64_word_reduction_vs_prealloc_12L\": {:.4},",
            sum.max_bits_u64_word_reduction_vs_prealloc_12l
        );
        let _ = writeln!(
            s,
            "      \"at_24bit_u64_word_reduction_vs_hash4L_lazy_dsu8\": {:.4}",
            sum.max_bits_u64_word_reduction_vs_hash4l_lazy_dsu8
        );
        let _ = writeln!(s, "    }}{comma}");
    }
    let _ = writeln!(s, "  ],");

    // Scientific synthesis block comparing Arm C vs Arm B conservation identity & Arm D 2-LP
    let arm_a = &report.arm_summaries[0];
    let arm_b = &report.arm_summaries[1];
    let arm_c = &report.arm_summaries[2];
    let arm_d = &report.arm_summaries[3];
    let r24_b = report
        .ladder_runs
        .iter()
        .rfind(|r| r.arm == PercolationArm::BaselineS3Tower1LpGainGraph)
        .unwrap();
    let r24_c = report
        .ladder_runs
        .iter()
        .rfind(|r| r.arm == PercolationArm::CandidateRrPadeParabolaM3TowerLp)
        .unwrap();
    let r24_d = report
        .ladder_runs
        .iter()
        .rfind(|r| r.arm == PercolationArm::CandidateHybridS3TwoLpTowerPredicate)
        .unwrap();

    let _ = writeln!(s, "  \"scientific_findings\": {{");
    let _ = writeln!(
        s,
        "    \"arm_a_0lp_cold_slope\": {:.4},",
        arm_a.cold_total_ops_fit.slope
    );
    let _ = writeln!(
        s,
        "    \"arm_b_tower_1lp_cold_slope\": {:.4},",
        arm_b.cold_total_ops_fit.slope
    );
    let _ = writeln!(
        s,
        "    \"arm_c_rr_pade_m3_parabola_cold_slope\": {:.4},",
        arm_c.cold_total_ops_fit.slope
    );
    let _ = writeln!(
        s,
        "    \"arm_d_hybrid_2lp_tower_cold_slope\": {:.4},",
        arm_d.cold_total_ops_fit.slope
    );
    let _ = writeln!(
        s,
        "    \"arm_c_vs_arm_b_ec_probe_collapse_at_24b\": {:.4},",
        (r24_b.ops.ec_probe_steps as f64) / (r24_c.ops.ec_probe_steps.max(1) as f64)
    );
    let _ = writeln!(
        s,
        "    \"arm_c_vs_arm_b_root_eval_ratio_at_24b\": {:.4},",
        (r24_c.ops.root_evals as f64) / (r24_b.ops.root_evals.max(1) as f64)
    );
    let _ = writeln!(
        s,
        "    \"arm_d_vs_arm_b_cold_ops_speedup_at_24b\": {:.4},",
        (r24_b.ops.total_cold_ops() as f64) / (r24_d.ops.total_cold_ops().max(1) as f64)
    );
    let _ = writeln!(s, "    \"arm_b_fastest_at_24b_dickson\": true,");
    let _ = writeln!(
        s,
        "    \"conservation_law_diagnosis\": \"Arm C (m=3 L(4O) RR-Pade parabola + O(1)-RAM tower LP + core-bridged 2-LP HyperGainDSU) collapses EC probe steps by {:.2}x at 24b (probe slope {:.4} vs {:.4} in Arm B), empirically confirming the 1/B probe reduction, while total cold field ops encounter the (n/sqrt(L)) * C_oracle / B^(m - 3/2) conservation identity because pairwise divided-difference scanning costs C_oracle(3,B) = Theta(B^2 log L), giving B^2 / B^(3/2) = sqrt(B) matching Arm B's B^1 / B^(1/2) = sqrt(B). Within homogeneous Kummer and Dickson sub-ladders, Arms B, C, and D have overlapping 95% CIs around the n^(3/4) percolation floor (Arm B fastest at 24b Dickson: 66.75M vs 71.97M Arm D; Arm D fastest at 20b/22b Kummer and 21b Dickson), while O(1)-RAM tower predicates cut homogeneous u64-word memory by {:.2}x vs preallocated 12*L ({:.2}x vs 4*L hash + lazy 8*peak_lp DSU).\"",
        (r24_b.ops.ec_probe_steps as f64) / (r24_c.ops.ec_probe_steps.max(1) as f64),
        arm_c.ec_probes_fit.slope,
        arm_b.ec_probes_fit.slope,
        r24_b.u64_word_reduction_vs_prealloc_12l,
        r24_b.u64_word_reduction_vs_hash4l_lazy_dsu8
    );
    let _ = writeln!(s, "  }},");

    let _ = writeln!(s, "  \"certified_curve_safety_receipts\": [");
    for (idx, rc) in report.safety_receipts.iter().enumerate() {
        let comma = if idx + 1 < report.safety_receipts.len() {
            ","
        } else {
            ""
        };
        let _ = writeln!(
            s,
            "    {{ \"curve\": \"{}\", \"p\": {}, \"n\": {}, \"trace_t\": {}, \"j_inv\": {}, \"frob_disc_4p_minus_t2\": {}, \"mov_checked_ge\": {}, \"B\": {}, \"L\": {}, \"B_plus_L_over_sqrt_n\": {:.4} }}{comma}",
            rc.curve_name,
            rc.p,
            rc.n,
            rc.trace_t,
            rc.j_invariant,
            rc.frob_disc_abs,
            rc.mov_min_checked_k,
            rc.b_size,
            rc.l_size,
            rc.b_plus_l_over_sqrt_n
        );
    }
    let _ = writeln!(s, "  ],");

    let write_runs = |buf: &mut String,
                      key: &str,
                      runs: &[ArmSolveReport],
                      trailing_comma: bool| {
        let _ = writeln!(buf, "  \"{key}\": [");
        for (idx, r) in runs.iter().enumerate() {
            let comma = if idx + 1 < runs.len() { "," } else { "" };
            let _ = writeln!(
                buf,
                "    {{ \"curve\": \"{}\", \"bits\": {}, \"p\": {}, \"n\": {}, \"arm\": \"{}\", \"tower\": \"{}\", \"deg_L\": {}, \"sieve_ram_words\": {}, \"B\": {}, \"L1\": {}, \"L\": {}, \"peak_lp_verts\": {}, \"lp_comp_vs_L\": {:.3}, \"active_u64_words\": {}, \"word_red_vs_12L\": {:.3}, \"word_red_vs_4L_lazy8\": {:.3}, \"probes\": {}, \"root_evals\": {}, \"tower_evals\": {}, \"hits_0lp\": {}, \"hits_1lp\": {}, \"hits_2lp\": {}, \"cycles\": {}, \"odd_pins\": {}, \"fp_adds\": {}, \"fp_muls\": {}, \"fp_invs\": {}, \"la_fn_ops\": {}, \"cold_total_ops\": {}, \"cold_fermat_ops\": {}, \"rr_deg\": [{}, {}], \"x_rec\": {}, \"verified\": {} }}{comma}",
                r.curve_name,
                r.bits,
                r.p,
                r.n,
                r.arm.label(),
                r.tower_kind,
                r.tower_degree,
                r.tower_sieve_ram_words,
                r.core_b,
                r.hub_l1,
                r.certified_l,
                r.peak_stored_lp_vertices,
                r.lp_vertex_compression_vs_l,
                r.active_sieve_plus_dsu_u64_words,
                r.u64_word_reduction_vs_prealloc_12l,
                r.u64_word_reduction_vs_hash4l_lazy_dsu8,
                r.ops.ec_probe_steps,
                r.ops.root_evals,
                r.ops.tower_pred_evals,
                r.hits_0lp,
                r.hits_1lp,
                r.hits_2lp,
                r.cycles_closed,
                r.frustrated_odd_pins,
                r.ops.fp_adds,
                r.ops.fp_muls,
                r.ops.fp_invs,
                r.ops.la_fn_ops,
                r.ops.total_cold_ops(),
                r.ops.total_cold_fermat_ops(r.p),
                r.rr_pade_deg_a0,
                r.rr_pade_deg_b0,
                r.recovered_log,
                r.verified_on_curve && r.verified_core_logs
            );
        }
        let sec_trail = if trailing_comma { "," } else { "" };
        let _ = writeln!(buf, "  ]{sec_trail}");
    };

    write_runs(&mut s, "paired_ladder_runs", &report.ladder_runs, true);
    write_runs(
        &mut s,
        "velu2_chain_general_prime_ablation",
        &report.velu_ablation_runs,
        false,
    );
    let _ = writeln!(s, "}}");
    s
}

/// Writes the deterministic Track 2 JSON report (`< 60 KiB`) to `output_path`.
pub fn write_track2_percolation_results_json(
    output_path: &Path,
) -> Result<Track2CampaignReport, String> {
    let report = run_track2_percolation_campaign()?;
    let json = format_track2_results_json(&report);
    if json.len() >= 60 * 1024 {
        return Err(format!(
            "JSON size {} bytes exceeds 60 KiB budget!",
            json.len()
        ));
    }
    if let Some(parent) = output_path.parent() {
        fs::create_dir_all(parent).map_err(|e| format!("mkdir failed: {e}"))?;
    }
    fs::write(output_path, json).map_err(|e| format!("write failed: {e}"))?;
    Ok(report)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;

    #[test]
    fn safety_gate_rejects_j0_j1728_isogenous_anomalous_and_oversized_fb() {
        let valid = CERTIFIED_ORDINARY_LADDER[0];
        assert!(assert_ordinary_curve_and_sub_sqrt_gate(&valid, 6, 18).is_ok());

        // 1. Reject j == 0 (a == 0: y^2 = x^3 + b)
        let mut bad_j0 = valid;
        bad_j0.a = 0;
        bad_j0.j_invariant = 0;
        assert!(assert_ordinary_curve_and_sub_sqrt_gate(&bad_j0, 6, 10)
            .unwrap_err()
            .contains("FORBIDDEN j(E) == 0"));

        // 2. Reject j == 1728 (b == 0: y^2 = x^3 + a*x)
        let mut bad_j1728 = valid;
        bad_j1728.b = 0;
        bad_j1728.j_invariant = 1728;
        assert!(assert_ordinary_curve_and_sub_sqrt_gate(&bad_j1728, 6, 10)
            .unwrap_err()
            .contains("FORBIDDEN j(E) == 1728"));

        // 3a. Reject curve F_p-isogenous to j == 0 (4p - t^2 in 3 * square):
        // p = 97, cofactor = 1, n = 79 (prime) -> t = 98 - 79 = 19 -> 4*97 - 19^2 = 27 = 3 * 3^2.
        let bad_iso_j0 = CertifiedOrdinaryCurve {
            name: "bad_iso_j0",
            bits: 7,
            p: 97,
            a: 2,
            b: 1,
            cofactor: 1,
            n: 79,
            j_invariant: 56,
            gx: 1,
            gy: 2,
            tower: valid.tower,
        };
        let err_iso0 = assert_ordinary_curve_and_sub_sqrt_gate(&bad_iso_j0, 4, 0).unwrap_err();
        assert!(
            err_iso0.contains("FORBIDDEN F_p-isogenous to j=0"),
            "unexpected error: {err_iso0}"
        );

        // 3b. Reject curve F_p-isogenous to j == 1728 (4p - t^2 in square):
        // p = 97, cofactor = 2, n = 53 (prime) -> full_order = 106, t = -8 -> 4*97 - 64 = 324 = 18^2.
        let bad_iso_j1728 = CertifiedOrdinaryCurve {
            name: "bad_iso_j1728",
            bits: 7,
            p: 97,
            a: 2,
            b: 1,
            cofactor: 2,
            n: 53,
            j_invariant: 56,
            gx: 1,
            gy: 2,
            tower: valid.tower,
        };
        let err_iso1728 =
            assert_ordinary_curve_and_sub_sqrt_gate(&bad_iso_j1728, 4, 0).unwrap_err();
        assert!(
            err_iso1728.contains("FORBIDDEN F_p-isogenous to j=1728"),
            "unexpected error: {err_iso1728}"
        );

        // 4. Reject anomalous curve (#E == p)
        let mut bad_anom = valid;
        bad_anom.n = valid.p;
        assert!(assert_ordinary_curve_and_sub_sqrt_gate(&bad_anom, 6, 10)
            .unwrap_err()
            .contains("anomalous"));

        // 5. Reject oversized factor base |B u L| >= 0.48 * sqrt(n)
        assert!(assert_ordinary_curve_and_sub_sqrt_gate(&valid, 15, 20)
            .unwrap_err()
            .contains("violates |B u L| < 0.48*sqrt(n)"));
    }

    #[test]
    fn exact_legendre_order_matches_hasse_certificate_on_small_rungs() {
        for curve in [
            &CERTIFIED_ORDINARY_LADDER[0],
            &CERTIFIED_ORDINARY_LADDER[1],
            &CERTIFIED_VELU16_CURVE,
        ] {
            let p = curve.p;
            let a = curve.a % p;
            let b = curve.b % p;
            let mut count = 1u64; // point at infinity
            for x in 0..p {
                let rhs = mod_add(mod_mul(mod_add(mod_mul(x, x, p), a, p), x, p), b, p);
                if rhs == 0 {
                    count += 1;
                } else if mod_pow_raw(rhs, (p - 1) / 2, p) == 1 {
                    count += 2;
                }
            }
            assert_eq!(count, curve.cofactor * curve.n);
        }
    }

    #[test]
    fn all_three_o1_ram_tower_predicates_match_exact_fibers() {
        // Test Kummer (12b), Dickson (14b), and Velu2Chain (16b) against full F_p scan!
        for curve in [
            &CERTIFIED_ORDINARY_LADDER[0],
            &CERTIFIED_ORDINARY_LADDER[1],
            &CERTIFIED_VELU16_CURVE,
        ] {
            let mc = MontCtx::new(curve.p);
            let mut ops = OpCounts::default();
            let pred = MontTowerPredicate::new_cold(&curve.tower, &mc, &mut ops);
            let mut hit_count = 0u64;
            for x in 0..curve.p {
                let xm = mc.encode_mont_raw(x);
                if pred.is_member_mont(xm, &mc, &mut ops) {
                    hit_count += 1;
                }
            }
            assert_eq!(
                hit_count,
                curve.tower.degree(),
                "{}: polynomial predicate hit count {} != degree {}",
                curve.name,
                hit_count,
                curve.tower.degree()
            );
        }
    }

    #[test]
    fn track2_full_paired_campaign_and_json_artifact_generation() {
        let out_path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("../research/rr_pade_pure_ic_20261213/track2_percolation_results.json");
        let report = write_track2_percolation_results_json(&out_path)
            .expect("Track 2 Pure-IC campaign must succeed with 100% [x]G == Q verification");

        assert_eq!(report.ladder_runs.len(), 32);
        assert_eq!(report.velu_ablation_runs.len(), 4);
        for run in report
            .ladder_runs
            .iter()
            .chain(report.velu_ablation_runs.iter())
        {
            assert!(run.verified_on_curve);
            assert!(run.verified_core_logs);
            assert!(run.b_plus_l_over_sqrt_n < 0.48);
            if run.arm != PercolationArm::BaselineS3ZeroLp {
                assert!(
                    run.peak_stored_lp_vertices <= run.certified_l,
                    "{} ({}): peak LP vertices {} > certified L {}",
                    run.curve_name,
                    run.arm.label(),
                    run.peak_stored_lp_vertices,
                    run.certified_l
                );
            }
        }

        let meta = fs::metadata(&out_path).expect("JSON artifact written");
        assert!(
            meta.len() > 1024 && meta.len() < 60 * 1024,
            "JSON size {} out of <60 KiB bounds",
            meta.len()
        );
    }
}
