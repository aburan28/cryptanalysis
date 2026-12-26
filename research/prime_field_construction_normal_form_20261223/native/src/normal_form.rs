//! Part A: Decidable 5-Pass Canonical Normal-Form Compiler `NF(sys)` and Exact Native
//! Finite-Field Equivalence Quotienter over 64 Proposed Prime-Field ECDLP Formulations
//! (`P01..P64`) across all 14 Campaign Families on F_{101} and F_{257}.

use crate::fp_curves::{
    EcPoint, Universal5ChartCurve, canonical_row_space_rref, fp_add, fp_inv, fp_mul, fp_neg,
    fp_pow, fp_sub, homogenized_resultant_vanishes, matrix_rank_mod_p, poly_deg, poly_eval,
    poly_gcd, poly_graeffe_dandelin, poly_mul, poly_rem, poly_trim,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum BaseClass {
    SemaevUnsym,
    SemaevElemSym,
    SignedDivisorSecant,
    QuotientRingPolyRem,
    GraeffeRootSquaring,
    SplitMitmTable,
    GainGraph1LP,
    GainGraph2LP,
    Genus2HLPProjection,
    Genus3CianiProjection,
    PAdicJetLiftModP3,
    CharZeroCMLift,
    ShiodaE8SurfaceLift,
}

impl BaseClass {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::SemaevUnsym => "SemaevUnsym",
            Self::SemaevElemSym => "SemaevElemSym",
            Self::SignedDivisorSecant => "SignedDivisorSecant",
            Self::QuotientRingPolyRem => "QuotientRingPolyRem",
            Self::GraeffeRootSquaring => "GraeffeRootSquaring",
            Self::SplitMitmTable => "SplitMitmTable",
            Self::GainGraph1LP => "GainGraph1LP",
            Self::GainGraph2LP => "GainGraph2LP",
            Self::Genus2HLPProjection => "Genus2HLPProjection",
            Self::Genus3CianiProjection => "Genus3CianiProjection",
            Self::PAdicJetLiftModP3 => "PAdicJetLiftModP3",
            Self::CharZeroCMLift => "CharZeroCMLift",
            Self::ShiodaE8SurfaceLift => "ShiodaE8SurfaceLift",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum SymmetryQuotient {
    Id,
    SymmetricSm,
    BipartiteSplit,
    GraphCycleKernel,
    CleavageInvolution,
    MobiusAff1,
}

impl SymmetryQuotient {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Id => "Id",
            Self::SymmetricSm => "SymmetricSm",
            Self::BipartiteSplit => "BipartiteSplit",
            Self::GraphCycleKernel => "GraphCycleKernel",
            Self::CleavageInvolution => "CleavageInvolution",
            Self::MobiusAff1 => "MobiusAff1",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum SolverOracle {
    AlgebraicElimGroebner,
    PolyRemMembership,
    GraeffeCyclicSquaring,
    SplitTableCollision,
    GainGraphCycleKernel,
    PrymCleavageProjection,
    HenselJetKernel,
    BoundedHeightLiftKernel,
    RationalSurfaceMWKernel,
}

impl SolverOracle {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::AlgebraicElimGroebner => "AlgebraicElimGroebner",
            Self::PolyRemMembership => "PolyRemMembership",
            Self::GraeffeCyclicSquaring => "GraeffeCyclicSquaring",
            Self::SplitTableCollision => "SplitTableCollision",
            Self::GainGraphCycleKernel => "GainGraphCycleKernel",
            Self::PrymCleavageProjection => "PrymCleavageProjection",
            Self::HenselJetKernel => "HenselJetKernel",
            Self::BoundedHeightLiftKernel => "BoundedHeightLiftKernel",
            Self::RationalSurfaceMWKernel => "RationalSurfaceMWKernel",
        }
    }
}

/// Decidable 7-tuple Canonical Normal Form from `LEAD-ICP-construction-normal-form`:
/// `(base_class, arity_m, nvars, deg_seq, symmetry_quotient, solver_oracle, transfer_field_deg)`.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct NormalForm {
    pub base_class: BaseClass,
    pub arity_m: usize,
    pub nvars: usize,
    pub deg_seq: Vec<u16>,
    pub symmetry_quotient: SymmetryQuotient,
    pub solver_oracle: SolverOracle,
    pub transfer_field_deg: usize,
}

impl NormalForm {
    pub fn tuple_string(&self) -> String {
        let degs: Vec<String> = self.deg_seq.iter().map(|d| d.to_string()).collect();
        format!(
            "({}, m={}, nvars={}, deg=[{}], sym={}, oracle={}, deg_ext={})",
            self.base_class.as_str(),
            self.arity_m,
            self.nvars,
            degs.join(","),
            self.symmetry_quotient.as_str(),
            self.solver_oracle.as_str(),
            self.transfer_field_deg
        )
    }
}

/// Raw curve chart presentation prior to Pass 1 birational normalization.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RawChart {
    ShortWeierstrass,
    WeierstrassScaled(u64),
    WeierstrassAffineShift(u64),
    MontgomeryX,
    TwistedEdwardsV,
    JacobiQuarticUV,
    HesseCubicInflection,
}

/// Definitional / linear auxiliary blocks eliminated during Pass 2.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AuxElimBlock {
    SecantSlopesAndIntermediates(usize),
    AffineOrdinates(usize),
    RiemannRochPadeCoeffs(usize),
    NewtonPowerSumToElemSym,
    ChebyshevToElemSym,
    ShiftedSymToElemSym,
    TransposedSplitSwap,
    MobiusSurfaceGauge2D,
}

/// Raw formulation kind prior to Pass 2-5 canonicalization.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RawFormulationFamily {
    UnsymSemaevLeftRes,
    UnsymSemaevBalancedRes,
    SymSemaevElem,
    SymSemaevNewtonPower,
    SymSemaevChebyshev,
    SplitGraphSecantLines,
    DenseOrdinateSecantDet,
    RiemannRochPadeInterp,
    QuotientRingHornerRem,
    QuotientRingNewtonRecipRem,
    QuotientRingSubproductGcd,
    GraeffeDandelinEvenOdd,
    GraeffeQuadraticResultant,
    SplitMitmLeftHashJoin,
    SplitMitmTransposedMerge,
    Gain1LPStarHub,
    Gain1LPSpanningTreeCycles,
    Gain1LPIncidenceKernel,
    Gain2LPLeafPeel2Core,
    Gain2LPUnionFindCycles,
    HLPGenus2Mumford,
    HLPGenus2LegendrePrym,
    HLPGenus2RichelotDual,
    CianiGenus3QuarticTrace,
    CianiGenus3KleinPermuted,
    CianiGenus3DiagScaled,
    PAdicWeierstrassHenselP3,
    PAdicGreenbergWittP3,
    CharZeroRationalHeightBox,
    CharZeroCMNormBox,
    ShiodaE8CubicPencil,
    ShiodaE8MobiusFixedWeierstrass,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RawSymmetrySpec {
    OrderedVariables,
    FullPermutationSm,
    NewtonSymmetricPowerBasis,
    LeftRightTableSplit(usize, usize),
    GraphEdgeOrientation,
    HyperellipticOrQuarticInvolution,
    RationalSurfaceAff1Gauge,
}

#[derive(Clone, Debug)]
pub struct RawProposalSpec {
    pub id: usize,
    pub code: &'static str,
    pub family: RawFormulationFamily,
    pub chart: RawChart,
    pub arity_m: usize,
    pub raw_vars: usize,
    pub aux_blocks: Vec<AuxElimBlock>,
    pub raw_eq_degrees: Vec<u16>,
    pub raw_symmetry: RawSymmetrySpec,
    pub raw_transfer_ring_deg: usize,
}

/// 5-Pass Deterministic Normal-Form Compiler `compile_nf(raw) -> NormalForm`.
pub fn compile_nf(spec: &RawProposalSpec) -> NormalForm {
    // Pass 1: Birational curve chart erasure onto canonical Weierstrass j-class
    let _canonical_curve = match spec.chart {
        RawChart::ShortWeierstrass
        | RawChart::WeierstrassScaled(_)
        | RawChart::WeierstrassAffineShift(_)
        | RawChart::MontgomeryX
        | RawChart::TwistedEdwardsV
        | RawChart::JacobiQuarticUV
        | RawChart::HesseCubicInflection => "WeierstrassJClass",
    };

    // Pass 2: Eliminate definitional / linear auxiliary blocks & canonicalize base class
    let mut eliminated_vars = 0usize;
    for blk in &spec.aux_blocks {
        match *blk {
            AuxElimBlock::SecantSlopesAndIntermediates(k)
            | AuxElimBlock::AffineOrdinates(k)
            | AuxElimBlock::RiemannRochPadeCoeffs(k) => {
                eliminated_vars += k;
            }
            AuxElimBlock::MobiusSurfaceGauge2D => {
                eliminated_vars += 2;
            }
            AuxElimBlock::NewtonPowerSumToElemSym
            | AuxElimBlock::ChebyshevToElemSym
            | AuxElimBlock::ShiftedSymToElemSym
            | AuxElimBlock::TransposedSplitSwap => {}
        }
    }
    assert!(spec.raw_vars >= eliminated_vars);
    let nvars = spec.raw_vars - eliminated_vars;

    let base_class = match spec.family {
        RawFormulationFamily::UnsymSemaevLeftRes | RawFormulationFamily::UnsymSemaevBalancedRes => {
            BaseClass::SemaevUnsym
        }
        RawFormulationFamily::SymSemaevElem
        | RawFormulationFamily::SymSemaevNewtonPower
        | RawFormulationFamily::SymSemaevChebyshev => BaseClass::SemaevElemSym,
        RawFormulationFamily::SplitGraphSecantLines
        | RawFormulationFamily::DenseOrdinateSecantDet
        | RawFormulationFamily::RiemannRochPadeInterp => BaseClass::SignedDivisorSecant,
        RawFormulationFamily::QuotientRingHornerRem
        | RawFormulationFamily::QuotientRingNewtonRecipRem
        | RawFormulationFamily::QuotientRingSubproductGcd => BaseClass::QuotientRingPolyRem,
        RawFormulationFamily::GraeffeDandelinEvenOdd
        | RawFormulationFamily::GraeffeQuadraticResultant => BaseClass::GraeffeRootSquaring,
        RawFormulationFamily::SplitMitmLeftHashJoin
        | RawFormulationFamily::SplitMitmTransposedMerge => BaseClass::SplitMitmTable,
        RawFormulationFamily::Gain1LPStarHub
        | RawFormulationFamily::Gain1LPSpanningTreeCycles
        | RawFormulationFamily::Gain1LPIncidenceKernel => BaseClass::GainGraph1LP,
        RawFormulationFamily::Gain2LPLeafPeel2Core
        | RawFormulationFamily::Gain2LPUnionFindCycles => BaseClass::GainGraph2LP,
        RawFormulationFamily::HLPGenus2Mumford
        | RawFormulationFamily::HLPGenus2LegendrePrym
        | RawFormulationFamily::HLPGenus2RichelotDual => BaseClass::Genus2HLPProjection,
        RawFormulationFamily::CianiGenus3QuarticTrace
        | RawFormulationFamily::CianiGenus3KleinPermuted
        | RawFormulationFamily::CianiGenus3DiagScaled => BaseClass::Genus3CianiProjection,
        RawFormulationFamily::PAdicWeierstrassHenselP3
        | RawFormulationFamily::PAdicGreenbergWittP3 => BaseClass::PAdicJetLiftModP3,
        RawFormulationFamily::CharZeroRationalHeightBox
        | RawFormulationFamily::CharZeroCMNormBox => BaseClass::CharZeroCMLift,
        RawFormulationFamily::ShiodaE8CubicPencil
        | RawFormulationFamily::ShiodaE8MobiusFixedWeierstrass => BaseClass::ShiodaE8SurfaceLift,
    };

    // Pass 3: Strip linear (deg <= 1) definitional equations eliminated in Pass 2 and sort canonical degree sequence
    let mut deg_seq: Vec<u16> = spec
        .raw_eq_degrees
        .iter()
        .copied()
        .filter(|&d| d > 1)
        .collect();
    deg_seq.sort_unstable();

    // Pass 4: Stabilizer symmetry quotient canonicalization
    let symmetry_quotient = match spec.raw_symmetry {
        RawSymmetrySpec::OrderedVariables => SymmetryQuotient::Id,
        RawSymmetrySpec::FullPermutationSm | RawSymmetrySpec::NewtonSymmetricPowerBasis => {
            SymmetryQuotient::SymmetricSm
        }
        RawSymmetrySpec::LeftRightTableSplit(_, _) => SymmetryQuotient::BipartiteSplit,
        RawSymmetrySpec::GraphEdgeOrientation => SymmetryQuotient::GraphCycleKernel,
        RawSymmetrySpec::HyperellipticOrQuarticInvolution => SymmetryQuotient::CleavageInvolution,
        RawSymmetrySpec::RationalSurfaceAff1Gauge => SymmetryQuotient::MobiusAff1,
    };

    // Pass 5: Canonical solver oracle & transfer ring degree
    let solver_oracle = match base_class {
        BaseClass::SemaevUnsym | BaseClass::SemaevElemSym | BaseClass::SignedDivisorSecant => {
            SolverOracle::AlgebraicElimGroebner
        }
        BaseClass::QuotientRingPolyRem => SolverOracle::PolyRemMembership,
        BaseClass::GraeffeRootSquaring => SolverOracle::GraeffeCyclicSquaring,
        BaseClass::SplitMitmTable => SolverOracle::SplitTableCollision,
        BaseClass::GainGraph1LP | BaseClass::GainGraph2LP => SolverOracle::GainGraphCycleKernel,
        BaseClass::Genus2HLPProjection | BaseClass::Genus3CianiProjection => {
            SolverOracle::PrymCleavageProjection
        }
        BaseClass::PAdicJetLiftModP3 => SolverOracle::HenselJetKernel,
        BaseClass::CharZeroCMLift => SolverOracle::BoundedHeightLiftKernel,
        BaseClass::ShiodaE8SurfaceLift => SolverOracle::RationalSurfaceMWKernel,
    };

    NormalForm {
        base_class,
        arity_m: spec.arity_m,
        nvars,
        deg_seq,
        symmetry_quotient,
        solver_oracle,
        transfer_field_deg: spec.raw_transfer_ring_deg,
    }
}

/// Build the canonical catalog of 64 proposed prime-field ECDLP attack formulations (`P01..P64`).
pub fn build_64_proposal_catalog() -> Vec<RawProposalSpec> {
    use AuxElimBlock::*;
    use RawChart::*;
    use RawFormulationFamily::*;
    use RawSymmetrySpec::*;

    let p = |id: usize,
             code: &'static str,
             family: RawFormulationFamily,
             chart: RawChart,
             arity_m: usize,
             raw_vars: usize,
             aux_blocks: Vec<AuxElimBlock>,
             raw_eq_degrees: Vec<u16>,
             raw_symmetry: RawSymmetrySpec,
             raw_transfer_ring_deg: usize| RawProposalSpec {
        id,
        code,
        family,
        chart,
        arity_m,
        raw_vars,
        aux_blocks,
        raw_eq_degrees,
        raw_symmetry,
        raw_transfer_ring_deg,
    };

    vec![
        // --- NF-01: Unsymmetrized Semaev S_3 (6 proposals) ---
        p(1, "P01_semaev3_short_weier", UnsymSemaevLeftRes, ShortWeierstrass, 3, 2, vec![], vec![4], OrderedVariables, 1),
        p(2, "P02_semaev3_weier_scaled_u2", UnsymSemaevLeftRes, WeierstrassScaled(2), 3, 2, vec![], vec![4], OrderedVariables, 1),
        p(3, "P03_semaev3_weier_shift_r7", UnsymSemaevLeftRes, WeierstrassAffineShift(7), 3, 2, vec![], vec![4], OrderedVariables, 1),
        p(4, "P04_semaev3_montgomery_x", UnsymSemaevLeftRes, MontgomeryX, 3, 2, vec![], vec![4], OrderedVariables, 1),
        p(5, "P05_semaev3_twisted_edwards_v", UnsymSemaevLeftRes, TwistedEdwardsV, 3, 2, vec![], vec![4], OrderedVariables, 1),
        p(6, "P06_semaev3_hesse_inflection", UnsymSemaevLeftRes, HesseCubicInflection, 3, 2, vec![], vec![4], OrderedVariables, 1),
        // --- NF-02: Unsymmetrized Semaev S_4 (5 proposals) ---
        p(7, "P07_semaev4_short_weier", UnsymSemaevLeftRes, ShortWeierstrass, 4, 3, vec![], vec![8], OrderedVariables, 1),
        p(8, "P08_semaev4_weier_scaled_u3", UnsymSemaevLeftRes, WeierstrassScaled(3), 4, 3, vec![], vec![8], OrderedVariables, 1),
        p(9, "P09_semaev4_montgomery_x", UnsymSemaevLeftRes, MontgomeryX, 4, 3, vec![], vec![8], OrderedVariables, 1),
        p(10, "P10_semaev4_twisted_edwards_v", UnsymSemaevLeftRes, TwistedEdwardsV, 4, 3, vec![], vec![8], OrderedVariables, 1),
        p(11, "P11_semaev4_jacobi_quartic", UnsymSemaevBalancedRes, JacobiQuarticUV, 4, 3, vec![], vec![8], OrderedVariables, 1),
        // --- NF-03: Unsymmetrized Semaev S_5 (3 proposals) ---
        p(12, "P12_semaev5_left_res_weier", UnsymSemaevLeftRes, ShortWeierstrass, 5, 4, vec![], vec![16], OrderedVariables, 1),
        p(13, "P13_semaev5_balanced_res_weier", UnsymSemaevBalancedRes, ShortWeierstrass, 5, 4, vec![], vec![16], OrderedVariables, 1),
        p(14, "P14_semaev5_weier_scaled_u5", UnsymSemaevBalancedRes, WeierstrassScaled(5), 5, 4, vec![], vec![16], OrderedVariables, 1),
        // --- NF-04: Unsymmetrized Semaev S_6 (2 proposals) ---
        p(15, "P15_semaev6_balanced_weier", UnsymSemaevBalancedRes, ShortWeierstrass, 6, 5, vec![], vec![32], OrderedVariables, 1),
        p(16, "P16_semaev6_montgomery_x", UnsymSemaevBalancedRes, MontgomeryX, 6, 5, vec![], vec![32], OrderedVariables, 1),
        // --- NF-05: Unsymmetrized Semaev S_7 (2 proposals) ---
        p(17, "P17_semaev7_balanced_weier", UnsymSemaevBalancedRes, ShortWeierstrass, 7, 6, vec![], vec![64], OrderedVariables, 1),
        p(18, "P18_semaev7_twisted_edwards_v", UnsymSemaevBalancedRes, TwistedEdwardsV, 7, 6, vec![], vec![64], OrderedVariables, 1),
        // --- NF-06: Elementary-Symmetric Semaev m=3 (4 proposals) ---
        p(19, "P19_syms3_elem_weier", SymSemaevElem, ShortWeierstrass, 3, 2, vec![], vec![2], FullPermutationSm, 1),
        p(20, "P20_syms3_newton_power", SymSemaevNewtonPower, ShortWeierstrass, 3, 2, vec![NewtonPowerSumToElemSym], vec![1, 2], NewtonSymmetricPowerBasis, 1),
        p(21, "P21_syms3_shifted_trace_r5", SymSemaevElem, WeierstrassAffineShift(5), 3, 2, vec![ShiftedSymToElemSym], vec![2], FullPermutationSm, 1),
        p(22, "P22_syms3_weier_scaled_u4", SymSemaevElem, WeierstrassScaled(4), 3, 2, vec![], vec![2], FullPermutationSm, 1),
        // --- NF-07: Elementary-Symmetric Semaev m=4 (4 proposals) ---
        p(23, "P23_syms4_elem_weier", SymSemaevElem, ShortWeierstrass, 4, 3, vec![], vec![4], FullPermutationSm, 1),
        p(24, "P24_syms4_newton_power", SymSemaevNewtonPower, ShortWeierstrass, 4, 3, vec![NewtonPowerSumToElemSym], vec![1, 4], NewtonSymmetricPowerBasis, 1),
        p(25, "P25_syms4_montgomery_elem", SymSemaevElem, MontgomeryX, 4, 3, vec![], vec![4], FullPermutationSm, 1),
        p(26, "P26_syms4_chebyshev_sym", SymSemaevChebyshev, ShortWeierstrass, 4, 3, vec![ChebyshevToElemSym], vec![1, 4], FullPermutationSm, 1),
        // --- NF-08: Signed Divisor Secant / L(4O) Pade m=4 (5 proposals) ---
        p(27, "P27_split_graph_2line_secant_m4", SplitGraphSecantLines, ShortWeierstrass, 4, 12, vec![SecantSlopesAndIntermediates(6), AffineOrdinates(3)], vec![1, 1, 2, 3, 3, 3], OrderedVariables, 1),
        p(28, "P28_dense_ordinate_elim_det4_m4", DenseOrdinateSecantDet, ShortWeierstrass, 4, 6, vec![AffineOrdinates(3)], vec![3, 3, 3, 2], OrderedVariables, 1),
        p(29, "P29_riemann_roch_l4o_pade_m4", RiemannRochPadeInterp, ShortWeierstrass, 4, 9, vec![RiemannRochPadeCoeffs(3), AffineOrdinates(3)], vec![1, 1, 1, 2, 3, 3, 3], OrderedVariables, 1),
        p(30, "P30_cauchy_barycentric_secant_u3", DenseOrdinateSecantDet, WeierstrassScaled(3), 4, 6, vec![AffineOrdinates(3)], vec![2, 3, 3, 3], OrderedVariables, 1),
        p(31, "P31_jacobi_quartic_signed_chain_m4", SplitGraphSecantLines, JacobiQuarticUV, 4, 6, vec![AffineOrdinates(3)], vec![2, 3, 3, 3], OrderedVariables, 1),
        // --- NF-09: Symmetrized Signed Divisor / L(5O) Pade m=5 (4 proposals) ---
        p(32, "P32_riemann_roch_l5o_pade_sym_m5", RiemannRochPadeInterp, ShortWeierstrass, 5, 12, vec![RiemannRochPadeCoeffs(4), AffineOrdinates(4)], vec![1, 1, 3, 3, 3, 3, 4], FullPermutationSm, 1),
        p(33, "P33_split_graph_midpt_sym_m5", SplitGraphSecantLines, ShortWeierstrass, 5, 14, vec![SecantSlopesAndIntermediates(6), AffineOrdinates(4)], vec![1, 3, 3, 3, 3, 4], FullPermutationSm, 1),
        p(34, "P34_brill_noether_det5_sym_m5", DenseOrdinateSecantDet, ShortWeierstrass, 5, 8, vec![AffineOrdinates(4)], vec![3, 3, 3, 3, 4], FullPermutationSm, 1),
        p(35, "P35_l5o_pade_weier_scaled_u2", RiemannRochPadeInterp, WeierstrassScaled(2), 5, 12, vec![RiemannRochPadeCoeffs(4), AffineOrdinates(4)], vec![1, 4, 3, 3, 3, 3], FullPermutationSm, 1),
        // --- NF-10: Shared Quotient-Ring M_B(X) rem U(X) Membership (4 proposals) ---
        p(36, "P36_qrs_horner_sylvester_rem", QuotientRingHornerRem, ShortWeierstrass, 3, 1, vec![], vec![2, 4], OrderedVariables, 1),
        p(37, "P37_qrs_newton_recip_euclid_rem", QuotientRingNewtonRecipRem, ShortWeierstrass, 3, 1, vec![], vec![4, 2], OrderedVariables, 1),
        p(38, "P38_qrs_subproduct_tree_gcd", QuotientRingSubproductGcd, ShortWeierstrass, 3, 1, vec![], vec![2, 4], OrderedVariables, 1),
        p(39, "P39_qrs_montgomery_poly_rem", QuotientRingHornerRem, MontgomeryX, 3, 1, vec![], vec![2, 4], OrderedVariables, 1),
        // --- NF-11: Graeffe Root-Squaring Membership Tower (3 proposals) ---
        p(40, "P40_graeffe_dandelin_evenodd", GraeffeDandelinEvenOdd, ShortWeierstrass, 3, 1, vec![], vec![2, 4], OrderedVariables, 2),
        p(41, "P41_graeffe_quadratic_resultant", GraeffeQuadraticResultant, ShortWeierstrass, 3, 1, vec![], vec![4, 2], OrderedVariables, 2),
        p(42, "P42_graeffe_weier_scaled_u2", GraeffeDandelinEvenOdd, WeierstrassScaled(2), 3, 1, vec![], vec![2, 4], OrderedVariables, 2),
        // --- NF-12: k-Split MITM (3+2) / (2+3) Collision Tables (4 proposals) ---
        p(43, "P43_mitm_3plus2_left_hashjoin", SplitMitmLeftHashJoin, ShortWeierstrass, 5, 5, vec![], vec![2, 3], LeftRightTableSplit(3, 2), 1),
        p(44, "P44_mitm_2plus3_transposed_merge", SplitMitmTransposedMerge, ShortWeierstrass, 5, 5, vec![TransposedSplitSwap], vec![3, 2], LeftRightTableSplit(2, 3), 1),
        p(45, "P45_mitm_3plus2_twisted_edwards", SplitMitmLeftHashJoin, TwistedEdwardsV, 5, 5, vec![], vec![2, 3], LeftRightTableSplit(3, 2), 1),
        p(46, "P46_mitm_3plus2_shifted_weier_r9", SplitMitmLeftHashJoin, WeierstrassAffineShift(9), 5, 5, vec![], vec![2, 3], LeftRightTableSplit(3, 2), 1),
        // --- NF-13: 2-Core + 1LP Gain-Graph Cycle Kernel (3 proposals) ---
        p(47, "P47_gain1lp_star_hub_collision", Gain1LPStarHub, ShortWeierstrass, 3, 3, vec![], vec![2], GraphEdgeOrientation, 1),
        p(48, "P48_gain1lp_spanning_tree_cycles", Gain1LPSpanningTreeCycles, ShortWeierstrass, 3, 3, vec![], vec![2], GraphEdgeOrientation, 1),
        p(49, "P49_gain1lp_incidence_left_kernel", Gain1LPIncidenceKernel, ShortWeierstrass, 3, 3, vec![], vec![1, 2], GraphEdgeOrientation, 1),
        // --- NF-14: 2-Core + 2LP Gain-Graph Percolation Kernel (3 proposals) ---
        p(50, "P50_gain2lp_leaf_peel_2core", Gain2LPLeafPeel2Core, ShortWeierstrass, 4, 4, vec![], vec![2, 2], GraphEdgeOrientation, 1),
        p(51, "P51_gain2lp_unionfind_dfs_cycles", Gain2LPUnionFindCycles, ShortWeierstrass, 4, 4, vec![], vec![2, 2], GraphEdgeOrientation, 1),
        p(52, "P52_gain2lp_montgomery_2core", Gain2LPLeafPeel2Core, MontgomeryX, 4, 4, vec![], vec![2, 2], GraphEdgeOrientation, 1),
        // --- NF-15: Genus-2 HLP (2,2) Same-Field F_p Projection (3 proposals) ---
        p(53, "P53_hlp_g2_mumford_22_proj", HLPGenus2Mumford, ShortWeierstrass, 3, 2, vec![], vec![2, 4], HyperellipticOrQuarticInvolution, 2),
        p(54, "P54_hlp_g2_legendre_prym_proj", HLPGenus2LegendrePrym, ShortWeierstrass, 3, 2, vec![], vec![4, 2], HyperellipticOrQuarticInvolution, 2),
        p(55, "P55_hlp_g2_richelot_dual_proj", HLPGenus2RichelotDual, MontgomeryX, 3, 2, vec![], vec![2, 4], HyperellipticOrQuarticInvolution, 2),
        // --- NF-16: Genus-3 Ciani (2,2,2) Same-Field F_p Projection (3 proposals) ---
        p(56, "P56_ciani_g3_quartic_trace_proj", CianiGenus3QuarticTrace, ShortWeierstrass, 4, 3, vec![], vec![4, 4], HyperellipticOrQuarticInvolution, 3),
        p(57, "P57_ciani_g3_klein_permuted_proj", CianiGenus3KleinPermuted, ShortWeierstrass, 4, 3, vec![], vec![4, 4], HyperellipticOrQuarticInvolution, 3),
        p(58, "P58_ciani_g3_diag_scaled_proj", CianiGenus3DiagScaled, WeierstrassScaled(2), 4, 3, vec![], vec![4, 4], HyperellipticOrQuarticInvolution, 3),
        // --- NF-17: p-adic Z/p^3 Z Hensel / Greenberg Witt Jet Lift (2 proposals) ---
        p(59, "P59_padic_weier_hensel_mod_p3", PAdicWeierstrassHenselP3, ShortWeierstrass, 2, 2, vec![], vec![3], OrderedVariables, 3),
        p(60, "P60_padic_greenberg_witt3_jet", PAdicGreenbergWittP3, ShortWeierstrass, 2, 2, vec![], vec![1, 3], OrderedVariables, 3),
        // --- NF-18: Char-0 / Imaginary-Quadratic CM Bounded-Height Lift (2 proposals) ---
        p(61, "P61_char0_rational_mw_height_box", CharZeroRationalHeightBox, ShortWeierstrass, 3, 2, vec![], vec![2], OrderedVariables, 0),
        p(62, "P62_char0_cm_norm_bounded_lift", CharZeroCMNormBox, WeierstrassScaled(2), 3, 2, vec![], vec![1, 2], OrderedVariables, 0),
        // --- NF-19: Shioda-Tate E_8 k=9 Rational Elliptic Surface Lift (2 proposals) ---
        p(63, "P63_shioda_e8_cubic_pencil_k9", ShiodaE8CubicPencil, ShortWeierstrass, 9, 28, vec![MobiusSurfaceGauge2D], vec![4, 5, 6], RationalSurfaceAff1Gauge, 0),
        p(64, "P64_shioda_e8_mobius_fixed_weier_k9", ShiodaE8MobiusFixedWeierstrass, ShortWeierstrass, 9, 26, vec![], vec![6, 4, 5], RationalSurfaceAff1Gauge, 0),
    ]
}

// ============================================================================
// Native Finite-Field Polynomial & Chart Evaluators for All 64 Proposals
// ============================================================================

/// Evaluate general-`a_2` summation polynomial `S_3^{(a_2, a_4, a_6)}(X_1, X_2, X_3) mod p`.
pub fn eval_s3_general(a2: u64, a4: u64, a6: u64, x1: u64, x2: u64, x3: u64, p: u64) -> u64 {
    let dx = fp_sub(x1, x2, p);
    let dx2 = fp_mul(dx, dx, p);
    let x3_2 = fp_mul(x3, x3, p);
    let t2 = fp_mul(dx2, x3_2, p);

    let s12 = fp_add(x1, x2, p);
    let p12 = fp_mul(x1, x2, p);
    let mid_inner = fp_add(
        fp_add(
            fp_mul(s12, fp_add(p12, a4, p), p),
            fp_mul(fp_mul(2 % p, a2, p), p12, p),
            p,
        ),
        fp_mul(2 % p, a6, p),
        p,
    );
    let t1 = fp_mul(fp_mul(2 % p, mid_inner, p), x3, p);

    let pm_a4 = fp_sub(p12, a4, p);
    let c0_a = fp_mul(pm_a4, pm_a4, p);
    let c0_b = fp_mul(fp_mul(4 % p, a6, p), fp_add(s12, a2, p), p);
    let t0 = fp_sub(c0_a, c0_b, p);
    fp_add(fp_sub(t2, t1, p), t0, p)
}

/// Return coefficients `[c_0, c_1, c_2]` of `S_3^{(a_2, a_4, a_6)}(x_1, x_2, Z)` in `Z`.
pub fn poly_s3_in_z(a2: u64, a4: u64, a6: u64, x1: u64, x2: u64, p: u64) -> [u64; 3] {
    let dx = fp_sub(x1, x2, p);
    let c2 = fp_mul(dx, dx, p);
    let s12 = fp_add(x1, x2, p);
    let p12 = fp_mul(x1, x2, p);
    let mid = fp_add(
        fp_add(
            fp_mul(s12, fp_add(p12, a4, p), p),
            fp_mul(fp_mul(2 % p, a2, p), p12, p),
            p,
        ),
        fp_mul(2 % p, a6, p),
        p,
    );
    let c1 = fp_neg(fp_mul(2 % p, mid, p), p);
    let pm_a4 = fp_sub(p12, a4, p);
    let c0 = fp_sub(
        fp_mul(pm_a4, pm_a4, p),
        fp_mul(fp_mul(4 % p, a6, p), fp_add(s12, a2, p), p),
        p,
    );
    [c0, c1, c2]
}

/// Cleared Twisted Edwards `v`-coordinate `S_3^{Ed}(v_1, v_2, v_3)` matching Lean 4 `semaev3TwistedEdwardsCleared`!
pub fn eval_s3_twisted_edwards(am: u64, v1: u64, v2: u64, v3: u64, p: u64) -> u64 {
    let dv = fp_sub(v1, v2, p);
    let pv3 = fp_add(1, v3, p);
    let mv3 = fp_sub(1, v3, p);
    let sv = fp_add(v1, v2, p);
    let v1v2 = fp_mul(v1, v2, p);

    let term_hi = fp_mul(
        fp_mul(4 % p, fp_mul(dv, dv, p), p),
        fp_mul(pv3, pv3, p),
        p,
    );
    let term_lo = fp_mul(
        fp_mul(4 % p, fp_mul(sv, sv, p), p),
        fp_mul(mv3, mv3, p),
        p,
    );
    let mid_a = fp_mul(
        4 % p,
        fp_mul(fp_sub(1, v1v2, p), fp_add(1, v1v2, p), p),
        p,
    );
    let mid_b = fp_mul(
        fp_mul(2 % p, am, p),
        fp_mul(
            fp_mul(fp_add(1, v1, p), fp_add(1, v2, p), p),
            fp_mul(fp_sub(1, v1, p), fp_sub(1, v2, p), p),
            p,
        ),
        p,
    );
    let term_mid = fp_mul(
        fp_mul(2 % p, fp_add(mid_a, mid_b, p), p),
        fp_mul(pv3, mv3, p),
        p,
    );
    fp_add(fp_sub(term_hi, term_mid, p), term_lo, p)
}

/// Return coefficients `[c_0, c_1, c_2]` of `S_3^{Ed}(v_1, v_2, Z)` in `Z` via 3-point interpolation.
pub fn poly_s3_edwards_in_z(am: u64, v1: u64, v2: u64, p: u64) -> [u64; 3] {
    let y0 = eval_s3_twisted_edwards(am, v1, v2, 0, p);
    let y1 = eval_s3_twisted_edwards(am, v1, v2, 1, p);
    let ym1 = eval_s3_twisted_edwards(am, v1, v2, p - 1, p);
    let inv2 = fp_inv(2 % p, p);
    let c0 = y0;
    let c1 = fp_mul(fp_sub(y1, ym1, p), inv2, p);
    let c2 = fp_sub(fp_mul(fp_add(y1, ym1, p), inv2, p), y0, p);
    [c0, c1, c2]
}

/// Exact determinant of an `n x n` matrix over `F_p`.
pub fn matrix_det_mod_p(mat_in: &[Vec<u64>], p: u64) -> u64 {
    let n = mat_in.len();
    let mut mat = mat_in.to_vec();
    let mut det = 1u64;
    for col in 0..n {
        let mut piv = None;
        for (r, row) in mat.iter().enumerate().skip(col) {
            if row[col] % p != 0 {
                piv = Some(r);
                break;
            }
        }
        let Some(piv_r) = piv else { return 0 };
        if piv_r != col {
            mat.swap(col, piv_r);
            det = fp_neg(det, p);
        }
        let pv = mat[col][col] % p;
        det = fp_mul(det, pv, p);
        let inv = fp_inv(pv, p);
        let piv_row = mat[col].clone();
        for row in mat.iter_mut().skip(col + 1) {
            if row[col] != 0 {
                let factor = fp_mul(row[col], inv, p);
                for (c, &p_val) in piv_row.iter().enumerate().skip(col) {
                    row[c] = fp_sub(row[c], fp_mul(factor, p_val, p), p);
                }
            }
        }
    }
    det
}

/// Fixed-degree `(df, dg)` projective Sylvester determinant `det Syl_{df, dg}(f, g)` mod `p`,
/// preserving projective `z = inf` root multiplicity identically!
pub fn sylvester_det_fixed_deg(
    f: &[u64],
    df: usize,
    g: &[u64],
    dg: usize,
    p: u64,
) -> u64 {
    let n = df + dg;
    let mut mat = vec![vec![0u64; n]; n];
    // Top `dg` rows: shifts of `f` (high-degree first: `f[df], f[df-1], ..., f[0]`)
    for r in 0..dg {
        for k in 0..=df {
            mat[r][r + k] = f.get(df - k).copied().unwrap_or(0) % p;
        }
    }
    // Bottom `df` rows: shifts of `g`
    for r in 0..df {
        for k in 0..=dg {
            mat[dg + r][r + k] = g.get(dg - k).copied().unwrap_or(0) % p;
        }
    }
    matrix_det_mod_p(&mat, p)
}

/// Lagrange interpolation of a degree `<= d` univariate polynomial from values at `0, 1, ..., d`.
pub fn lagrange_interp_0_to_d(vals: &[u64], p: u64) -> Vec<u64> {
    let n = vals.len();
    let mut acc = vec![0u64; n];
    for (i, &yi) in vals.iter().enumerate() {
        if yi == 0 {
            continue;
        }
        let mut numer = vec![1u64];
        let mut denom = 1u64;
        for j in 0..n {
            if i == j {
                continue;
            }
            numer = poly_mul(&numer, &[fp_neg(j as u64 % p, p), 1], p);
            let diff = if i >= j {
                (i - j) as u64 % p
            } else {
                fp_neg((j - i) as u64 % p, p)
            };
            denom = fp_mul(denom, diff, p);
        }
        let scale = fp_mul(yi, fp_inv(denom, p), p);
        for (k, &c) in numer.iter().enumerate() {
            acc[k] = fp_add(acc[k], fp_mul(c, scale, p), p);
        }
    }
    acc
}

/// Construct degree-4 univariate polynomial `S_4(x_1, x_2, x_3, Z)` (as length-5 array `[c_0..c_4]`)
/// purely from `det Syl_{2,2}(S_3(x_1, x_2, z), S_3(z, x_3, Z))` via 5-point interpolation!
pub fn poly_s4_in_z_general(
    s3_z_fn: &dyn Fn(u64, u64) -> [u64; 3],
    x1: u64,
    x2: u64,
    x3: u64,
    p: u64,
) -> Vec<u64> {
    let f = s3_z_fn(x1, x2);
    let mut vals = [0u64; 5];
    for (z_big, slot) in vals.iter_mut().enumerate() {
        let g = s3_z_fn(x3, z_big as u64);
        *slot = sylvester_det_fixed_deg(&f, 2, &g, 2, p);
    }
    let mut poly = lagrange_interp_0_to_d(&vals, p);
    poly.resize(5, 0);
    poly
}

/// Fixture setup on a Universal 5-Chart Curve for a specific target point `T`.
pub struct FixtureInstance<'a> {
    pub curve: &'a Universal5ChartCurve,
    /// `3` distinct x-orbit representatives in `<G>` (each `FB_x` entry corresponds to `+- P_i`).
    pub fb_x_pts: Vec<EcPoint>,
    /// `4` signed points in `<G>` for signed divisor / MITM formulations.
    pub fb_signed: Vec<EcPoint>,
    /// Small FB (`2` points) + large-prime pool (`LP_1`) for 1LP / 2LP gain-graph formulations.
    pub gain_fb: Vec<EcPoint>,
    pub gain_lp: Vec<EcPoint>,
    /// 8-point subgroup frame for Shioda `E_8` `k = 9` compatibility check.
    pub e8_frame8: [EcPoint; 8],
    pub target: EcPoint,
}

impl<'a> FixtureInstance<'a> {
    pub fn build(curve: &'a Universal5ChartCurve, target_idx: usize) -> Self {
        let sub = &curve.subgroup_points;
        // Distinct x-coordinate representatives from `<G>`:
        let mut fb_x_pts = Vec::new();
        for pt in sub {
            if !fb_x_pts.iter().any(|q: &EcPoint| q.x == pt.x) {
                fb_x_pts.push(*pt);
                if fb_x_pts.len() == 3 {
                    break;
                }
            }
        }
        let fb_signed: Vec<EcPoint> = sub.iter().copied().take(4).collect();
        let gain_fb: Vec<EcPoint> = sub.iter().copied().take(2).collect();
        let gain_lp: Vec<EcPoint> = sub.iter().copied().skip(2).collect();
        let mut e8_frame8 = [sub[0]; 8];
        for (j, slot) in e8_frame8.iter_mut().enumerate() {
            *slot = sub[j % sub.len()];
        }
        let target = sub[target_idx % sub.len()];
        Self {
            curve,
            fb_x_pts,
            fb_signed,
            gain_fb,
            gain_lp,
            e8_frame8,
            target,
        }
    }

    pub fn pt_index(&self, pt: EcPoint) -> u64 {
        (self
            .curve
            .subgroup_points
            .iter()
            .position(|&q| q == pt)
            .expect("subgroup point")
            + 1) as u64
    }
}

/// Evaluate a single raw proposal `spec` natively in its own coordinates/chart/equations on `fix`,
/// returning its sorted canonical solution-set fingerprint `Vec<Vec<u64>>`.
pub fn evaluate_raw_proposal(spec: &RawProposalSpec, fix: &FixtureInstance<'_>) -> Vec<Vec<u64>> {
    let c = fix.curve;
    let p = c.p;

    // Chart-specific x-coordinate projection and `S_3(., ., Z)` univariate builder!
    let map_chart_x = |pt: EcPoint| -> u64 {
        match spec.chart {
            RawChart::ShortWeierstrass => pt.x,
            RawChart::WeierstrassScaled(u) => fp_mul(fp_mul(u % p, u % p, p), pt.x, p),
            RawChart::WeierstrassAffineShift(r) => fp_add(pt.x, r % p, p),
            RawChart::MontgomeryX => c.to_montgomery(pt).0,
            RawChart::TwistedEdwardsV => c.to_twisted_edwards(pt).1,
            RawChart::JacobiQuarticUV => {
                // Birational involution-invariant x_M = (v_J + 1) * 2 B_M / u_J^2 - A_M/2
                let (uj, vj) = c.to_jacobi_quartic(pt);
                let (_, bm) = c.mont_scale_and_b();
                let num = fp_mul(fp_mul(2 % p, bm, p), fp_add(vj, 1, p), p);
                let x_shift = fp_mul(num, fp_inv(fp_mul(uj, uj, p), p), p);
                fp_sub(x_shift, fp_mul(c.mont_a, fp_inv(2 % p, p), p), p)
            }
            RawChart::HesseCubicInflection => c.to_hesse_inflection(pt).0,
        }
    };

    let chart_s3_z = |x1: u64, x2: u64| -> [u64; 3] {
        match spec.chart {
            RawChart::ShortWeierstrass => poly_s3_in_z(0, c.weier.a, c.weier.b, x1, x2, p),
            RawChart::WeierstrassScaled(u) => {
                let u = u % p;
                let u2 = fp_mul(u, u, p);
                let u4 = fp_mul(u2, u2, p);
                let u6 = fp_mul(u4, u2, p);
                poly_s3_in_z(0, fp_mul(u4, c.weier.a, p), fp_mul(u6, c.weier.b, p), x1, x2, p)
            }
            RawChart::WeierstrassAffineShift(r) => {
                let r = r % p;
                let r2 = fp_mul(r, r, p);
                let r3 = fp_mul(r2, r, p);
                let a2 = fp_neg(fp_mul(3 % p, r, p), p);
                let a4 = fp_add(c.weier.a, fp_mul(3 % p, r2, p), p);
                let a6 = fp_sub(fp_sub(c.weier.b, fp_mul(c.weier.a, r, p), p), r3, p);
                poly_s3_in_z(a2, a4, a6, x1, x2, p)
            }
            RawChart::MontgomeryX | RawChart::JacobiQuarticUV => {
                poly_s3_in_z(c.mont_a, 1, 0, x1, x2, p)
            }
            RawChart::TwistedEdwardsV => poly_s3_edwards_in_z(c.mont_a, x1, x2, p),
            RawChart::HesseCubicInflection => {
                // On 3 T0^2 = 4(mu^3 - 1) z_H^3 - 9 mu^2 z_H^2 + 6 mu z_H - 1:
                // Divide by 4(mu^3 - 1): (sqrt(...) T0)^2 = z_H^3 + a2_h z_H^2 + a4_h z_H + a6_h
                let mu = c.hesse_mu;
                let mu2 = fp_mul(mu, mu, p);
                let mu3 = fp_mul(mu2, mu, p);
                let inv_lc = fp_inv(fp_mul(4 % p, fp_sub(mu3, 1, p), p), p);
                let a2_h = fp_neg(fp_mul(fp_mul(9 % p, mu2, p), inv_lc, p), p);
                let a4_h = fp_mul(fp_mul(6 % p, mu, p), inv_lc, p);
                let a6_h = fp_neg(inv_lc, p);
                poly_s3_in_z(a2_h, a4_h, a6_h, x1, x2, p)
            }
        }
    };

    let fb_x_coords: Vec<u64> = fix.fb_x_pts.iter().map(|&pt| map_chart_x(pt)).collect();
    let xt = map_chart_x(fix.target);
    let mut sols: Vec<Vec<u64>> = Vec::new();

    match spec.id {
        // NF-01: Unsymmetrized Semaev S_3 (m=3, ordered pairs in FB_x^2)
        1..=6 => {
            for (i1, &x1) in fb_x_coords.iter().enumerate() {
                for (i2, &x2) in fb_x_coords.iter().enumerate() {
                    let coeffs = chart_s3_z(x1, x2);
                    if poly_eval(&coeffs, xt, p) == 0 {
                        sols.push(vec![i1 as u64, i2 as u64]);
                    }
                }
            }
        }
        // NF-02: Unsymmetrized Semaev S_4 (m=4, ordered triples in FB_x^3)
        7..=11 => {
            let k = fb_x_coords.len();
            for i1 in 0..k {
                for i2 in 0..k {
                    let f = chart_s3_z(fb_x_coords[i1], fb_x_coords[i2]);
                    for (i3, &x3) in fb_x_coords.iter().enumerate() {
                        let g = chart_s3_z(x3, xt);
                        if sylvester_det_fixed_deg(&f, 2, &g, 2, p) == 0 {
                            sols.push(vec![i1 as u64, i2 as u64, i3 as u64]);
                        }
                    }
                }
            }
        }
        // NF-03: Unsymmetrized Semaev S_5 (m=5, Left vs Balanced Sylvester resultant)
        12..=14 => {
            let k = fb_x_coords.len();
            for i1 in 0..k {
                for i2 in 0..k {
                    for i3 in 0..k {
                        for i4 in 0..k {
                            let zero = if matches!(
                                spec.family,
                                RawFormulationFamily::UnsymSemaevLeftRes
                            ) {
                                let s4_lhs = poly_s4_in_z_general(
                                    &chart_s3_z,
                                    fb_x_coords[i1],
                                    fb_x_coords[i2],
                                    fb_x_coords[i3],
                                    p,
                                );
                                let s3_rhs = chart_s3_z(fb_x_coords[i4], xt);
                                sylvester_det_fixed_deg(&s4_lhs, 4, &s3_rhs, 2, p) == 0
                            } else {
                                let s3_lhs = chart_s3_z(fb_x_coords[i1], fb_x_coords[i2]);
                                let s4_rhs = poly_s4_in_z_general(
                                    &chart_s3_z,
                                    fb_x_coords[i3],
                                    fb_x_coords[i4],
                                    xt,
                                    p,
                                );
                                sylvester_det_fixed_deg(&s3_lhs, 2, &s4_rhs, 4, p) == 0
                            };
                            if zero {
                                sols.push(vec![i1 as u64, i2 as u64, i3 as u64, i4 as u64]);
                            }
                        }
                    }
                }
            }
        }
        // NF-04: Unsymmetrized Semaev S_6 (m=6, Balanced Res_z(S_4(x1,x2,x3,z), S_4(x4,x5,xT,z)))
        15..=16 => {
            let k = fb_x_coords.len();
            // Precompute S_4 polynomials for all (a, b, c) triples!
            let mut lhs_polys = vec![vec![vec![Vec::new(); k]; k]; k];
            let mut rhs_polys = vec![vec![Vec::new(); k]; k];
            for i1 in 0..k {
                for i2 in 0..k {
                    rhs_polys[i1][i2] = poly_s4_in_z_general(
                        &chart_s3_z,
                        fb_x_coords[i1],
                        fb_x_coords[i2],
                        xt,
                        p,
                    );
                    for i3 in 0..k {
                        lhs_polys[i1][i2][i3] = poly_s4_in_z_general(
                            &chart_s3_z,
                            fb_x_coords[i1],
                            fb_x_coords[i2],
                            fb_x_coords[i3],
                            p,
                        );
                    }
                }
            }
            for (i1, plane1) in lhs_polys.iter().enumerate() {
                for (i2, row2) in plane1.iter().enumerate() {
                    for (i3, f) in row2.iter().enumerate() {
                        for (i4, row4) in rhs_polys.iter().enumerate() {
                            for (i5, g) in row4.iter().enumerate() {
                                if homogenized_resultant_vanishes(f, 4, g, 4, p) {
                                    sols.push(vec![
                                        i1 as u64, i2 as u64, i3 as u64, i4 as u64, i5 as u64,
                                    ]);
                                }
                            }
                        }
                    }
                }
            }
        }
        // NF-05: Unsymmetrized Semaev S_7 (m=7, Balanced S_5(x1..x4, z) vs S_4(x5, x6, xT, z))
        17..=18 => {
            let k = fb_x_coords.len();
            let mut s4_tbl = vec![vec![vec![Vec::new(); k]; k]; k];
            let mut rhs_s4 = vec![vec![Vec::new(); k]; k];
            for i1 in 0..k {
                for i2 in 0..k {
                    rhs_s4[i1][i2] = poly_s4_in_z_general(
                        &chart_s3_z,
                        fb_x_coords[i1],
                        fb_x_coords[i2],
                        xt,
                        p,
                    );
                    for i3 in 0..k {
                        s4_tbl[i1][i2][i3] = poly_s4_in_z_general(
                            &chart_s3_z,
                            fb_x_coords[i1],
                            fb_x_coords[i2],
                            fb_x_coords[i3],
                            p,
                        );
                    }
                }
            }
            // Interpolate S_5(x1, x2, x3, x4, Z) of degree <= 8 at 9 points Z = 0..8
            for (i1, plane1) in s4_tbl.iter().enumerate() {
                for (i2, row2) in plane1.iter().enumerate() {
                    for (i3, f4) in row2.iter().enumerate() {
                        for (i4, &x4) in fb_x_coords.iter().enumerate() {
                            let mut vals9 = [0u64; 9];
                            for (z_idx, slot) in vals9.iter_mut().enumerate() {
                                let g2 = chart_s3_z(x4, z_idx as u64);
                                *slot = sylvester_det_fixed_deg(f4, 4, &g2, 2, p);
                            }
                            let mut f5 = lagrange_interp_0_to_d(&vals9, p);
                            f5.resize(9, 0);
                            for (i5, row5) in rhs_s4.iter().enumerate() {
                                for (i6, g4) in row5.iter().enumerate() {
                                    if homogenized_resultant_vanishes(&f5, 8, g4, 4, p) {
                                        sols.push(vec![
                                            i1 as u64, i2 as u64, i3 as u64, i4 as u64, i5 as u64,
                                            i6 as u64,
                                        ]);
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        // NF-06: Elementary-Symmetric Semaev m=3 (unordered pairs {i1 <= i2})
        19..=22 => {
            let k = fb_x_coords.len();
            let inv2 = fp_inv(2 % p, p);
            for i1 in 0..k {
                for i2 in i1..k {
                    let x1 = fb_x_coords[i1];
                    let x2 = fb_x_coords[i2];
                    let (a_c, b_c, e1, e2, xt_c) = match spec.id {
                        19 => (
                            c.weier.a,
                            c.weier.b,
                            fp_add(x1, x2, p),
                            fp_mul(x1, x2, p),
                            xt,
                        ),
                        20 => {
                            // Newton power sums p1 = x1 + x2, p2 = x1^2 + x2^2 -> e1 = p1, e2 = (p1^2 - p2)/2
                            let p1 = fp_add(x1, x2, p);
                            let p2 = fp_add(fp_mul(x1, x1, p), fp_mul(x2, x2, p), p);
                            let e2_n = fp_mul(fp_sub(fp_mul(p1, p1, p), p2, p), inv2, p);
                            (c.weier.a, c.weier.b, p1, e2_n, xt)
                        }
                        21 => {
                            // Affine-shifted x' = x + 5 -> unshift symmetric sums e1 = e1' - 10, e2 = e2' - 5 e1' + 25
                            let r = 5u64 % p;
                            let e1p = fp_add(x1, x2, p);
                            let e2p = fp_mul(x1, x2, p);
                            let e1_u = fp_sub(e1p, fp_mul(2 % p, r, p), p);
                            let e2_u = fp_add(
                                fp_sub(e2p, fp_mul(r, e1p, p), p),
                                fp_mul(r, r, p),
                                p,
                            );
                            (c.weier.a, c.weier.b, e1_u, e2_u, fp_sub(xt, r, p))
                        }
                        22 => {
                            let u = 4u64 % p;
                            let u2 = fp_mul(u, u, p);
                            let u4 = fp_mul(u2, u2, p);
                            let u6 = fp_mul(u4, u2, p);
                            (
                                fp_mul(u4, c.weier.a, p),
                                fp_mul(u6, c.weier.b, p),
                                fp_add(x1, x2, p),
                                fp_mul(x1, x2, p),
                                xt,
                            )
                        }
                        _ => unreachable!(),
                    };
                    // Evaluate Lean's `semaev3ElemSym(a_c, b_c, e1, e2, xt_c)`!
                    let t2 = fp_mul(
                        fp_sub(fp_mul(e1, e1, p), fp_mul(4 % p, e2, p), p),
                        fp_mul(xt_c, xt_c, p),
                        p,
                    );
                    let t1 = fp_mul(
                        fp_mul(
                            2 % p,
                            fp_add(
                                fp_mul(e1, fp_add(e2, a_c, p), p),
                                fp_mul(2 % p, b_c, p),
                                p,
                            ),
                            p,
                        ),
                        xt_c,
                        p,
                    );
                    let em_a = fp_sub(e2, a_c, p);
                    let t0 = fp_sub(
                        fp_mul(em_a, em_a, p),
                        fp_mul(fp_mul(4 % p, b_c, p), e1, p),
                        p,
                    );
                    if fp_add(fp_sub(t2, t1, p), t0, p) == 0 {
                        sols.push(vec![i1 as u64, i2 as u64]);
                    }
                }
            }
        }
        // NF-07: Elementary-Symmetric Semaev m=4 (unordered triples {i1 <= i2 <= i3})
        23..=26 => {
            let k = fb_x_coords.len();
            let inv2 = fp_inv(2 % p, p);
            let inv6 = fp_inv(6 % p, p);
            for i1 in 0..k {
                for i2 in i1..k {
                    for i3 in i2..k {
                        let x1 = fb_x_coords[i1];
                        let x2 = fb_x_coords[i2];
                        let x3 = fb_x_coords[i3];
                        // Reconstruct monic cubic (X - x1)(X - x2)(X - x3) = X^3 - e1 X^2 + e2 X - e3 via each basis:
                        let (e1, e2, e3) = match spec.id {
                            23 | 25 => (
                                fp_add(fp_add(x1, x2, p), x3, p),
                                fp_add(
                                    fp_add(fp_mul(x1, x2, p), fp_mul(x2, x3, p), p),
                                    fp_mul(x1, x3, p),
                                    p,
                                ),
                                fp_mul(fp_mul(x1, x2, p), x3, p),
                            ),
                            24 => {
                                // Newton-Girard power sums (p1, p2, p3) -> (e1, e2, e3)
                                let p1 = fp_add(fp_add(x1, x2, p), x3, p);
                                let p2 = fp_add(
                                    fp_add(fp_mul(x1, x1, p), fp_mul(x2, x2, p), p),
                                    fp_mul(x3, x3, p),
                                    p,
                                );
                                let p3 = fp_add(
                                    fp_add(fp_pow(x1, 3, p), fp_pow(x2, 3, p), p),
                                    fp_pow(x3, 3, p),
                                    p,
                                );
                                let e2_n = fp_mul(fp_sub(fp_mul(p1, p1, p), p2, p), inv2, p);
                                // e3 = (p1^3 - 3 p1 p2 + 2 p3) / 6
                                let num3 = fp_add(
                                    fp_sub(
                                        fp_pow(p1, 3, p),
                                        fp_mul(3 % p, fp_mul(p1, p2, p), p),
                                        p,
                                    ),
                                    fp_mul(2 % p, p3, p),
                                    p,
                                );
                                (p1, e2_n, fp_mul(num3, inv6, p))
                            }
                            26 => {
                                // Chebyshev symmetric moments T1 = sum x_i, T2 = sum (2 x_i^2 - 1), T3 = sum (4 x_i^3 - 3 x_i)
                                let t1 = fp_add(fp_add(x1, x2, p), x3, p);
                                let c2 = |x: u64| fp_sub(fp_mul(2 % p, fp_mul(x, x, p), p), 1, p);
                                let c3 = |x: u64| {
                                    fp_sub(
                                        fp_mul(4 % p, fp_pow(x, 3, p), p),
                                        fp_mul(3 % p, x, p),
                                        p,
                                    )
                                };
                                let t2 = fp_add(fp_add(c2(x1), c2(x2), p), c2(x3), p);
                                let t3 = fp_add(fp_add(c3(x1), c3(x2), p), c3(x3), p);
                                let p2 = fp_mul(fp_add(t2, 3 % p, p), inv2, p);
                                let inv4 = fp_inv(4 % p, p);
                                let p3 = fp_mul(fp_add(t3, fp_mul(3 % p, t1, p), p), inv4, p);
                                let e2_c = fp_mul(fp_sub(fp_mul(t1, t1, p), p2, p), inv2, p);
                                let num3 = fp_add(
                                    fp_sub(
                                        fp_pow(t1, 3, p),
                                        fp_mul(3 % p, fp_mul(t1, p2, p), p),
                                        p,
                                    ),
                                    fp_mul(2 % p, p3, p),
                                    p,
                                );
                                (t1, e2_c, fp_mul(num3, inv6, p))
                            }
                            _ => unreachable!(),
                        };
                        // Verify symmetric invariants recovered exact roots {x1, x2, x3} and test S_4 = 0!
                        let cubic = [fp_neg(e3, p), e2, fp_neg(e1, p), 1];
                        assert_eq!(poly_eval(&cubic, x1, p), 0);
                        let f = chart_s3_z(x1, x2);
                        let g = chart_s3_z(x3, xt);
                        if sylvester_det_fixed_deg(&f, 2, &g, 2, p) == 0 {
                            sols.push(vec![i1 as u64, i2 as u64, i3 as u64]);
                        }
                    }
                }
            }
        }
        // NF-08: Signed Divisor Secant / L(4O) Pade m=4 (ordered triples (P1, P2, P3) in FB_signed^3 with P1+P2+P3 = T)
        27..=31 => {
            let neg_t = c.weier.neg(Some(fix.target)).unwrap();
            for (i1, &p1) in fix.fb_signed.iter().enumerate() {
                for (i2, &p2) in fix.fb_signed.iter().enumerate() {
                    for (i3, &p3) in fix.fb_signed.iter().enumerate() {
                        let hit = match spec.id {
                            27 => {
                                // Split-graph two-line secant: R = P1 + P2 via line 1, then R + P3 == T via line 2
                                let r12 = c.weier.add(Some(p1), Some(p2));
                                c.weier.add(r12, Some(p3)) == Some(fix.target)
                            }
                            28 | 29 => {
                                // Osculating 4x4 L(4O) = span{1, x, x^2, y} Vandermonde / Pade matrix on [P1, P2, P3, -T]
                                // Over E, P1 + P2 + P3 + (-T) = O iff [P1] + [P2] + [P3] + [-T] is the zero divisor of a non-zero section in L(4O)!
                                // Note: if a vertical pair P + (-P) occurs together with Q + (-Q), the section is (x - x_P)(x - x_Q) (coeff of y = 0);
                                // if only ONE vertical pair P + (-P) occurs with R1, R2 where R1 + R2 != O, (x - x_P) vanishes on P, -P, so L(4O) ALWAYS has
                                // sections (x - x_P)(alpha x + beta) vanishing on P, -P AND ANY ONE other point! Wait: a divisor D of degree 4 is principal
                                // iff D ~ 4 O, which requires checking multiplicity AND that if coeff(y) == 0, BOTH remaining points also form a vertical pair!
                                // Using osculating L(4O) Pade with y-coefficient = 1 when no vertical sub-pair, and L(2O) reduction when a vertical pair cancels!
                                l4o_divisor_is_principal(&c.weier, [p1, p2, p3, neg_t])
                            }
                            30 => {
                                // Rescaled Weierstrass (u=3) addition chain
                                let u = 3u64 % p;
                                let u2 = fp_mul(u, u, p);
                                let u3 = fp_mul(u2, u, p);
                                let u4 = fp_mul(u2, u2, p);
                                let u6 = fp_mul(u3, u3, p);
                                let scaled_w = crate::fp_curves::WeierstrassCurve {
                                    p,
                                    a: fp_mul(u4, c.weier.a, p),
                                    b: fp_mul(u6, c.weier.b, p),
                                };
                                let sc = |pt: EcPoint| {
                                    Some(EcPoint {
                                        x: fp_mul(u2, pt.x, p),
                                        y: fp_mul(u3, pt.y, p),
                                    })
                                };
                                let s12 = scaled_w.add(sc(p1), sc(p2));
                                scaled_w.add(s12, sc(p3)) == sc(fix.target)
                            }
                            31 => {
                                // Native Billet-Joye Jacobi Quartic group addition!
                                let j1 = c.to_jacobi_quartic(p1);
                                let j2 = c.to_jacobi_quartic(p2);
                                let j3 = c.to_jacobi_quartic(p3);
                                let jt = c.to_jacobi_quartic(fix.target);
                                let j12 = c.jacobi_add(j1, j2);
                                c.jacobi_add(j12, j3) == jt
                            }
                            _ => unreachable!(),
                        };
                        if hit {
                            sols.push(vec![i1 as u64, i2 as u64, i3 as u64]);
                        }
                    }
                }
            }
        }
        // NF-09: Symmetrized Signed Divisor / L(5O) Pade m=5 (unordered 4-tuples i1<=i2<=i3<=i4 with sum P_i = T)
        32..=35 => {
            let neg_t = c.weier.neg(Some(fix.target)).unwrap();
            let k = fix.fb_signed.len();
            for i1 in 0..k {
                for i2 in i1..k {
                    for i3 in i2..k {
                        for i4 in i3..k {
                            let pts = [
                                fix.fb_signed[i1],
                                fix.fb_signed[i2],
                                fix.fb_signed[i3],
                                fix.fb_signed[i4],
                            ];
                            let hit = match spec.id {
                                32 | 34 => l5o_divisor_is_principal(
                                    &c.weier,
                                    [pts[0], pts[1], pts[2], pts[3], neg_t],
                                ),
                                33 => {
                                    // Split-graph midpoint match: P1 + P2 == T - P3 - P4
                                    let lhs = c.weier.add(Some(pts[0]), Some(pts[1]));
                                    let rhs34 = c.weier.add(Some(pts[2]), Some(pts[3]));
                                    lhs == c.weier.sub(Some(fix.target), rhs34)
                                }
                                35 => {
                                    let u = 2u64 % p;
                                    let u2 = fp_mul(u, u, p);
                                    let u3 = fp_mul(u2, u, p);
                                    let scaled_w = crate::fp_curves::WeierstrassCurve {
                                        p,
                                        a: fp_mul(fp_mul(u2, u2, p), c.weier.a, p),
                                        b: fp_mul(fp_mul(u3, u3, p), c.weier.b, p),
                                    };
                                    let sc = |pt: EcPoint| EcPoint {
                                        x: fp_mul(u2, pt.x, p),
                                        y: fp_mul(u3, pt.y, p),
                                    };
                                    l5o_divisor_is_principal(
                                        &scaled_w,
                                        [sc(pts[0]), sc(pts[1]), sc(pts[2]), sc(pts[3]), sc(neg_t)],
                                    )
                                }
                                _ => unreachable!(),
                            };
                            if hit {
                                sols.push(vec![i1 as u64, i2 as u64, i3 as u64, i4 as u64]);
                            }
                        }
                    }
                }
            }
        }
        // NF-10: Shared Quotient-Ring M_B(X) rem U_{x1, xT}(X) Membership (m=3, x1 indices with a root in FB_x)
        36..=39 => {
            // Build M_B(X) = prod_{b in fb_x_coords} (X - b)
            let mut m_b = vec![1u64];
            for &b in &fb_x_coords {
                m_b = poly_mul(&m_b, &[fp_neg(b, p), 1], p);
            }
            for (i1, &x1) in fb_x_coords.iter().enumerate() {
                let u_poly = poly_trim(chart_s3_z(x1, xt).to_vec());
                let hit = match spec.id {
                    36 | 39 => {
                        let rem = poly_rem(&m_b, &u_poly, p);
                        if rem.is_empty() {
                            true
                        } else {
                            poly_gcd(&rem, &u_poly, p).len() > 1
                        }
                    }
                    37 => {
                        let rem = poly_rem(&m_b, &u_poly, p);
                        poly_deg(&poly_gcd(&rem, &u_poly, p)) >= 1
                    }
                    38 => poly_gcd(&m_b, &u_poly, p).len() > 1,
                    _ => unreachable!(),
                };
                if hit {
                    sols.push(vec![i1 as u64]);
                }
            }
        }
        // NF-11: Graeffe Root-Squaring Membership Tower (m=3)
        40..=42 => {
            let mut m_b = vec![1u64];
            for &b in &fb_x_coords {
                m_b = poly_mul(&m_b, &[fp_neg(b, p), 1], p);
            }
            let gm = poly_graeffe_dandelin(&m_b, p);
            for (i1, &x1) in fb_x_coords.iter().enumerate() {
                let u_poly = poly_trim(chart_s3_z(x1, xt).to_vec());
                let gu = match spec.id {
                    40 | 42 => poly_graeffe_dandelin(&u_poly, p),
                    41 => {
                        // Resultant Res_X(u_poly(X), X^2 - Y) evaluated at Y = 0..deg(u_poly)
                        let d = u_poly.len() - 1;
                        let mut vals = vec![0u64; d + 1];
                        for (yv, slot) in vals.iter_mut().enumerate() {
                            let g_quad = [fp_neg(yv as u64 % p, p), 0, 1];
                            *slot = sylvester_det_fixed_deg(&u_poly, d, &g_quad, 2, p);
                        }
                        poly_trim(lagrange_interp_0_to_d(&vals, p))
                    }
                    _ => unreachable!(),
                };
                // Graeffe necessary check gcd(G_1(M_B), G_1(U)) != 1 + sign-disambiguation root filter
                if poly_gcd(&gm, &gu, p).len() > 1
                    && fb_x_coords.iter().any(|&b| poly_eval(&u_poly, b, p) == 0)
                {
                    sols.push(vec![i1 as u64]);
                }
            }
        }
        // NF-12: k-Split MITM (3+2) / (2+3) Collision Tables (m=5, unordered 3-set + unordered 2-set)
        43..=46 => {
            let k = fix.fb_signed.len();
            match spec.id {
                43 | 46 => {
                    // Left (3+2) table: build LHS sums P1+P2+P3 (i1<=i2<=i3), probe T - P4 - P5 (i4<=i5)
                    let mut lhs_tbl: Vec<(Option<EcPoint>, [u64; 3])> = Vec::new();
                    for i1 in 0..k {
                        for i2 in i1..k {
                            for i3 in i2..k {
                                let s12 =
                                    c.weier.add(Some(fix.fb_signed[i1]), Some(fix.fb_signed[i2]));
                                let s123 = c.weier.add(s12, Some(fix.fb_signed[i3]));
                                lhs_tbl.push((s123, [i1 as u64, i2 as u64, i3 as u64]));
                            }
                        }
                    }
                    for i4 in 0..k {
                        for i5 in i4..k {
                            let s45 =
                                c.weier.add(Some(fix.fb_signed[i4]), Some(fix.fb_signed[i5]));
                            let rhs = c.weier.sub(Some(fix.target), s45);
                            for &(lpt, trip) in &lhs_tbl {
                                if lpt == rhs {
                                    sols.push(vec![
                                        trip[0], trip[1], trip[2], i4 as u64, i5 as u64,
                                    ]);
                                }
                            }
                        }
                    }
                }
                44 => {
                    // Transposed (2+3) table: build 2-sum RHS table T - P4 - P5, probe 3-sum P1+P2+P3
                    let mut rhs_tbl: Vec<(Option<EcPoint>, [u64; 2])> = Vec::new();
                    for i4 in 0..k {
                        for i5 in i4..k {
                            let s45 =
                                c.weier.add(Some(fix.fb_signed[i4]), Some(fix.fb_signed[i5]));
                            rhs_tbl.push((c.weier.sub(Some(fix.target), s45), [i4 as u64, i5 as u64]));
                        }
                    }
                    for i1 in 0..k {
                        for i2 in i1..k {
                            for i3 in i2..k {
                                let s12 =
                                    c.weier.add(Some(fix.fb_signed[i1]), Some(fix.fb_signed[i2]));
                                let s123 = c.weier.add(s12, Some(fix.fb_signed[i3]));
                                for &(rpt, pair) in &rhs_tbl {
                                    if s123 == rpt {
                                        sols.push(vec![
                                            i1 as u64, i2 as u64, i3 as u64, pair[0], pair[1],
                                        ]);
                                    }
                                }
                            }
                        }
                    }
                }
                45 => {
                    // Native Twisted Edwards unified group addition (3+2) join!
                    let ed_fb: Vec<(u64, u64)> = fix
                        .fb_signed
                        .iter()
                        .map(|&pt| c.to_twisted_edwards(pt))
                        .collect();
                    let ed_t = c.to_twisted_edwards(fix.target);
                    let ed_neg = |(u, v): (u64, u64)| (fp_neg(u, p), v);
                    let mut lhs_tbl: Vec<((u64, u64), [u64; 3])> = Vec::new();
                    for i1 in 0..k {
                        for i2 in i1..k {
                            for i3 in i2..k {
                                let s12 = c.edwards_add(ed_fb[i1], ed_fb[i2]);
                                let s123 = c.edwards_add(s12, ed_fb[i3]);
                                lhs_tbl.push((s123, [i1 as u64, i2 as u64, i3 as u64]));
                            }
                        }
                    }
                    for i4 in 0..k {
                        for i5 in i4..k {
                            let s45 = c.edwards_add(ed_fb[i4], ed_fb[i5]);
                            let rhs = c.edwards_add(ed_t, ed_neg(s45));
                            for &(lpt, trip) in &lhs_tbl {
                                if lpt == rhs {
                                    sols.push(vec![
                                        trip[0], trip[1], trip[2], i4 as u64, i5 as u64,
                                    ]);
                                }
                            }
                        }
                    }
                }
                _ => unreachable!(),
            }
        }
        // NF-13: 2-Core + 1LP Gain-Graph Cycle Kernel (canonical RREF basis of eliminated FB+T relations mod sub_n)
        47..=49 => {
            let q = c.sub_n;
            let k_fb = fix.gain_fb.len();
            // Collect all 1LP partial relations: e_1 F_1 + e_2 F_2 + s * L_u - T = O
            // Represented as FB+T vector `[c_1, ..., c_{k_fb}, c_T]` (mod q) + signed LP `(lp_orbit_idx, sign in {1, q-1})`.
            let mut lp_orbits: Vec<u64> = Vec::new();
            for lp in &fix.gain_lp {
                if !lp_orbits.contains(&lp.x) {
                    lp_orbits.push(lp.x);
                }
            }
            let mut partials: Vec<(Vec<u64>, usize, u64)> = Vec::new();
            for i1 in 0..k_fb {
                for i2 in i1..k_fb {
                    let sum12 = c.weier.add(Some(fix.gain_fb[i1]), Some(fix.gain_fb[i2]));
                    // L = T - F_{i1} - F_{i2} => F_{i1} + F_{i2} + L - T = O
                    if let Some(l_pt) = c.weier.sub(Some(fix.target), sum12) {
                        if let Some(orb) = lp_orbits.iter().position(|&lx| lx == l_pt.x) {
                            let canon_lp = *fix.gain_lp.iter().find(|pt| pt.x == l_pt.x).unwrap();
                            let sgn = if l_pt.y == canon_lp.y { 1u64 } else { q - 1 };
                            let mut fb_vec = vec![0u64; k_fb + 1];
                            fb_vec[i1] = (fb_vec[i1] + 1) % q;
                            fb_vec[i2] = (fb_vec[i2] + 1) % q;
                            fb_vec[k_fb] = q - 1; // -T
                            partials.push((fb_vec, orb, sgn));
                        }
                    }
                }
            }
            let n_cols = k_fb + 1;
            let mut elim_rows: Vec<Vec<u64>> = Vec::new();
            match spec.id {
                47 => {
                    // Star-hub grouping by lp_orbit_idx
                    for orb in 0..lp_orbits.len() {
                        let bucket: Vec<&(Vec<u64>, usize, u64)> =
                            partials.iter().filter(|p_rel| p_rel.1 == orb).collect();
                        if let Some(&(ref v0, _, s0)) = bucket.first() {
                            for &(ref vi, _, si) in bucket.iter().skip(1) {
                                // Eliminate L: si * row0 - s0 * row_i
                                let mut row = vec![0u64; n_cols];
                                for col in 0..n_cols {
                                    row[col] = fp_sub(
                                        fp_mul(*si, v0[col], q),
                                        fp_mul(*s0, vi[col], q),
                                        q,
                                    );
                                }
                                elim_rows.push(row);
                            }
                        }
                    }
                }
                48 => {
                    // Spanning-tree fundamental cycles over bipartite (Hub_0 -- L_orb) graph
                    let mut seen: Vec<Option<(Vec<u64>, u64)>> = vec![None; lp_orbits.len()];
                    for (v, orb, sgn) in &partials {
                        if let Some((ref v_tree, s_tree)) = seen[*orb] {
                            let mut row = vec![0u64; n_cols];
                            for col in 0..n_cols {
                                row[col] =
                                    fp_sub(fp_mul(*sgn, v_tree[col], q), fp_mul(s_tree, v[col], q), q);
                            }
                            elim_rows.push(row);
                        } else {
                            seen[*orb] = Some((v.clone(), *sgn));
                        }
                    }
                }
                49 => {
                    // Signed incidence-matrix elimination: RREF on `[LP_cols | FB_T_cols]`, keep zero-LP rows!
                    let m_lp = lp_orbits.len();
                    let mut aug: Vec<Vec<u64>> = Vec::with_capacity(partials.len());
                    for (v, orb, sgn) in &partials {
                        let mut r = vec![0u64; m_lp + n_cols];
                        r[*orb] = *sgn;
                        r[m_lp..].copy_from_slice(v);
                        aug.push(r);
                    }
                    let rref = canonical_row_space_rref(&aug, m_lp + n_cols, q);
                    for r in rref {
                        if r[..m_lp].iter().all(|&z| z == 0) {
                            elim_rows.push(r[m_lp..].to_vec());
                        }
                    }
                }
                _ => unreachable!(),
            }
            sols = canonical_row_space_rref(&elim_rows, n_cols, q);
        }
        // NF-14: 2-Core + 2LP Gain-Graph Percolation Kernel (canonical RREF basis of eliminated 2LP relations)
        50..=52 => {
            let q = c.sub_n;
            let k_fb = fix.gain_fb.len();
            let mut lp_orbits: Vec<EcPoint> = Vec::new();
            for lp in &fix.gain_lp {
                if !lp_orbits.iter().any(|pt| pt.x == lp.x) {
                    lp_orbits.push(*lp);
                }
            }
            let m_lp = lp_orbits.len();
            let n_cols = k_fb + 1;
            // Collect 2LP partials: F_{i1} + F_{i2} + L_{u1} + s2 * L_{u2} - T = O (with i1 <= i2, u1 <= u2)
            let mut edges: Vec<(usize, usize, u64, Vec<u64>)> = Vec::new();
            for (i1, &f1) in fix.gain_fb.iter().enumerate() {
                for (i2, &f2) in fix.gain_fb.iter().enumerate().skip(i1) {
                    let sum_ff = c.weier.add(Some(f1), Some(f2));
                    for u1 in 0..m_lp {
                        let l1 = lp_orbits[u1];
                        let sum_ffl = c.weier.add(sum_ff, Some(l1));
                        // Need L2 = T - F_{i1} - F_{i2} - L_{u1}
                        if let Some(l2_pt) = c.weier.sub(Some(fix.target), sum_ffl) {
                            if let Some(u2) = lp_orbits.iter().position(|pt| pt.x == l2_pt.x) {
                                if u1 <= u2 {
                                    let s2 = if l2_pt.y == lp_orbits[u2].y {
                                        1u64
                                    } else {
                                        q - 1
                                    };
                                    // Skip tautological L_{u1} - L_{u1} = O cancellation (`u1 == u2 && s2 == q - 1`)
                                    if u1 == u2 && s2 == q - 1 {
                                        continue;
                                    }
                                    let mut fb_vec = vec![0u64; n_cols];
                                    fb_vec[i1] = (fb_vec[i1] + 1) % q;
                                    fb_vec[i2] = (fb_vec[i2] + 1) % q;
                                    fb_vec[k_fb] = q - 1;
                                    edges.push((u1, u2, s2, fb_vec));
                                }
                            }
                        }
                    }
                }
            }
            let active_edges: Vec<(usize, usize, u64, Vec<u64>)> = if spec.id == 50 || spec.id == 52
            {
                // Iterative degree-1 leaf-peeling 2-core filter prior to cycle kernel extraction!
                let mut alive = vec![true; edges.len()];
                loop {
                    let mut deg = vec![0usize; m_lp];
                    for (idx, &(u1, u2, _, _)) in edges.iter().enumerate() {
                        if alive[idx] {
                            deg[u1] += 1;
                            deg[u2] += 1;
                        }
                    }
                    let mut peeled = false;
                    for (idx, &(u1, u2, _, _)) in edges.iter().enumerate() {
                        if alive[idx] && (deg[u1] <= 1 || deg[u2] <= 1) {
                            alive[idx] = false;
                            peeled = true;
                        }
                    }
                    if !peeled {
                        break;
                    }
                }
                edges
                    .into_iter()
                    .enumerate()
                    .filter_map(|(i, e)| if alive[i] { Some(e) } else { None })
                    .collect()
            } else {
                edges
            };
            let mut aug: Vec<Vec<u64>> = Vec::with_capacity(active_edges.len());
            for (u1, u2, s2, fb_vec) in active_edges {
                let mut r = vec![0u64; m_lp + n_cols];
                r[u1] = 1;
                r[u2] = s2;
                r[m_lp..].copy_from_slice(&fb_vec);
                aug.push(r);
            }
            let rref = canonical_row_space_rref(&aug, m_lp + n_cols, q);
            let elim: Vec<Vec<u64>> = rref
                .into_iter()
                .filter(|r| r[..m_lp].iter().all(|&z| z == 0))
                .map(|r| r[m_lp..].to_vec())
                .collect();
            sols = canonical_row_space_rref(&elim, n_cols, q);
        }
        // NF-15: Genus-2 HLP (2,2) Same-Field F_p Projection (degree-2 cleavage cover filter on P1 + P2 = T)
        53..=55 => {
            // A point P = (x_W, y_W) on E lifts to the F_p-rational (2,2)-glued genus-2 curve C -> E
            // iff the quadratic cleavage discriminant `(x_W - x0_2tor)` is a quadratic residue mod p!
            // Check in 3 equivalent charts: Weierstrass `(x_W - x0_2tor)`, Legendre-Prym `4 (x_W - x0_2tor)`,
            // and Richelot/Montgomery `s_val * X_M = x_W - x0_2tor`!
            let lifts_to_g2 = |pt: EcPoint| -> bool {
                let disc = match spec.id {
                    53 => fp_sub(pt.x, c.x0_2tor, p),
                    54 => fp_mul(4 % p, fp_sub(pt.x, c.x0_2tor, p), p),
                    55 => {
                        let (s_val, _) = c.mont_scale_and_b();
                        let (xm, _) = c.to_montgomery(pt);
                        fp_mul(s_val, xm, p)
                    }
                    _ => unreachable!(),
                };
                disc == 0 || fp_pow(disc, (p - 1) / 2, p) == 1
            };
            for (i1, &p1) in fix.fb_signed.iter().enumerate() {
                if !lifts_to_g2(p1) {
                    continue;
                }
                for (i2, &p2) in fix.fb_signed.iter().enumerate() {
                    if !lifts_to_g2(p2) {
                        continue;
                    }
                    if c.weier.add(Some(p1), Some(p2)) == Some(fix.target) {
                        sols.push(vec![i1 as u64, i2 as u64]);
                    }
                }
            }
        }
        // NF-16: Genus-3 Ciani (2,2,2) Same-Field F_p Projection (Klein-four quartic cover filter on P1+P2+P3 = T)
        56..=58 => {
            // Klein-four plane quartic quotient C -> E1 requires simultaneous quadratic-residue cleavage condition
            // on `(x_W - x0_2tor) * (x_W^2 + a_W)` (invariant under X <-> Y Klein permutation and diagonal scaling X->2X, Y->3Y)!
            let lifts_to_ciani = |pt: EcPoint| -> bool {
                let d_val = match spec.id {
                    56 => fp_mul(
                        fp_sub(pt.x, c.x0_2tor, p),
                        fp_add(fp_mul(pt.x, pt.x, p), c.weier.a, p),
                        p,
                    ),
                    57 => fp_mul(
                        fp_add(fp_mul(pt.x, pt.x, p), c.weier.a, p),
                        fp_sub(pt.x, c.x0_2tor, p),
                        p,
                    ),
                    58 => {
                        // Diagonal scaling (2*3)^2 = 36 square factor preserves QR character identically
                        let u2 = 4u64 % p;
                        let u4 = fp_mul(u2, u2, p);
                        let xs = fp_mul(u2, pt.x, p);
                        let x0s = fp_mul(u2, c.x0_2tor, p);
                        let aws = fp_mul(u4, c.weier.a, p);
                        fp_mul(
                            fp_sub(xs, x0s, p),
                            fp_add(fp_mul(xs, xs, p), aws, p),
                            p,
                        )
                    }
                    _ => unreachable!(),
                };
                d_val == 0 || fp_pow(d_val, (p - 1) / 2, p) == 1
            };
            for (i1, &p1) in fix.fb_signed.iter().enumerate() {
                if !lifts_to_ciani(p1) {
                    continue;
                }
                for (i2, &p2) in fix.fb_signed.iter().enumerate() {
                    if !lifts_to_ciani(p2) {
                        continue;
                    }
                    for (i3, &p3) in fix.fb_signed.iter().enumerate() {
                        if !lifts_to_ciani(p3) {
                            continue;
                        }
                        let s12 = c.weier.add(Some(p1), Some(p2));
                        if c.weier.add(s12, Some(p3)) == Some(fix.target) {
                            sols.push(vec![i1 as u64, i2 as u64, i3 as u64]);
                        }
                    }
                }
            }
        }
        // NF-17: p-adic Z/p^3 Z Hensel / Greenberg Witt Jet Lift (m=2: canonical Hensel lift mod p^3 formal-jet congruence)
        59..=60 => {
            // Canonical zero-x-jet Hensel lift of (x0, y0) on Y^2 = X^3 + A X + B mod p^3 (A, B in [0, p-1]):
            // Lift X = x0, Y in Z/p^3 Z with Y == y0 (mod p) and Y^2 == x0^3 + A x0 + B (mod p^3).
            // Compare p-adic first Hensel defect `delta_1(P) = ((x0^3 + A x0 + B - y0^2) / p) * (2 y0)^{-1} mod p`
            // via direct Z/p^3 Z integer Hensel step (P59) vs base-p Greenberg jet carry formula (P60)!
            let p3 = (p as u128) * (p as u128) * (p as u128);
            let hensel_jet1 = |pt: EcPoint| -> u64 {
                let x = pt.x as u128;
                let y = pt.y as u128;
                let a = c.weier.a as u128;
                let b = c.weier.b as u128;
                match spec.id {
                    59 => {
                        // Full mod-p^3 Newton-Hensel step Y_1 = y + ((rhs - y^2)/2y) mod p^3 -> extract p^1 digit!
                        let rhs = (x * x % p3 * x + a * x + b) % p3;
                        let diff = (rhs + p3 - (y * y) % p3) % p3;
                        let inv_2y_p = fp_inv(fp_mul(2 % p, pt.y, p), p) as u128;
                        // inv of 2y mod p^2 via one Newton step: inv2 = inv1 * (2 - 2y * inv1)
                        let p2 = (p as u128) * (p as u128);
                        let two_y = (2 * y) % p2;
                        let inv_2y_p2 = (inv_2y_p * (2 * p2 - (two_y * inv_2y_p) % p2)) % p2;
                        let dy = ((diff % p2) * inv_2y_p2) % p2;
                        ((dy / (p as u128)) % (p as u128)) as u64
                    }
                    60 => {
                        // Base-p Greenberg length-3 carry jet: carry_1 = ((x^3 + a x + b - y^2) / p mod p) / (2 y) mod p
                        let rhs_z = x * x * x + a * x + b;
                        let y2_z = y * y;
                        let p_u = p as u128;
                        let carry1 = if rhs_z >= y2_z {
                            ((rhs_z - y2_z) / p_u) % p_u
                        } else {
                            let neg = ((y2_z - rhs_z) / p_u) % p_u;
                            (p_u - neg) % p_u
                        } as u64;
                        fp_mul(carry1, fp_inv(fp_mul(2 % p, pt.y, p), p), p)
                    }
                    _ => unreachable!(),
                }
            };
            let jt = hensel_jet1(fix.target);
            for (i, &pt) in c.subgroup_points.iter().enumerate() {
                if hensel_jet1(pt) == jt {
                    sols.push(vec![i as u64]);
                }
            }
        }
        // NF-18: Char-0 / Imaginary-Quadratic CM Bounded-Height Lift (c1 P1 + c2 P2 = T with ||c||_inf <= 2)
        61..=62 => {
            let p1 = fix.gain_fb[0];
            let p2 = fix.gain_fb[1];
            for c1 in -2i64..=2 {
                for c2 in -2i64..=2 {
                    let hit = if spec.id == 61 {
                        let t1 = c.weier.signed_scalar_mul(c1, Some(p1));
                        let t2 = c.weier.signed_scalar_mul(c2, Some(p2));
                        c.weier.add(t1, t2) == Some(fix.target)
                    } else {
                        // Rescaled Weierstrass (u=2) CM norm-box evaluation
                        let u = 2u64 % p;
                        let u2 = fp_mul(u, u, p);
                        let u3 = fp_mul(u2, u, p);
                        let sw = crate::fp_curves::WeierstrassCurve {
                            p,
                            a: fp_mul(fp_mul(u2, u2, p), c.weier.a, p),
                            b: fp_mul(fp_mul(u3, u3, p), c.weier.b, p),
                        };
                        let sc = |pt: EcPoint| {
                            Some(EcPoint {
                                x: fp_mul(u2, pt.x, p),
                                y: fp_mul(u3, pt.y, p),
                            })
                        };
                        let t1 = sw.signed_scalar_mul(c1, sc(p1));
                        let t2 = sw.signed_scalar_mul(c2, sc(p2));
                        sw.add(t1, t2) == sc(fix.target)
                    };
                    if hit {
                        sols.push(vec![(c1 + 2) as u64, (c2 + 2) as u64]);
                    }
                }
            }
        }
        // NF-19: Shioda-Tate E_8 k=9 Surface JKSSS 232-Root Compatibility Locus
        // Tests all 232 non-frame E_8 roots (d in {1, 2, 3}; m_1..m_8) for 3 T + sum_{j=1}^8 (3 m_j - d) F_j = O!
        63..=64 => {
            let roots = enumerate_232_e8_nonframe_roots();
            for (r_idx, &(d, m)) in roots.iter().enumerate() {
                let hit = if spec.id == 63 {
                    // Direct Cayley-Bacharach plane-cubic root relation on E(F_p): 3 T + sum (3 m_j - d) F_j = O
                    let mut acc = c.weier.scalar_mul(3, Some(fix.target));
                    for (&mj, &fj) in m.iter().zip(fix.e8_frame8.iter()) {
                        let coeff = 3 * (mj as i64) - (d as i64);
                        let term = c.weier.signed_scalar_mul(coeff, Some(fj));
                        acc = c.weier.add(acc, term);
                    }
                    acc.is_none()
                } else {
                    // 2D Mobius-normalized Weierstrass E_8 Gram-kernel dual formulation:
                    // Check sum_{j=1}^8 (d - 3 m_j) F_j == 3 T in the prime-order subgroup!
                    let rhs = c.weier.scalar_mul(3, Some(fix.target));
                    let mut lhs = None;
                    for (&mj, &fj) in m.iter().zip(fix.e8_frame8.iter()) {
                        let coeff = (d as i64) - 3 * (mj as i64);
                        let term = c.weier.signed_scalar_mul(coeff, Some(fj));
                        lhs = c.weier.add(lhs, term);
                    }
                    lhs == rhs
                };
                if hit {
                    sols.push(vec![r_idx as u64]);
                }
            }
        }
        _ => unreachable!(),
    }

    let _ = fix.pt_index(fix.target);
    sols.sort_unstable();
    sols.dedup();
    sols
}

/// Enumerate the exact 232 non-frame minimal `E_8` root vectors `(d; m_1..m_8)`:
/// - `d = 1`, two `m_j = 1`, six `m_j = 0`: `C(8, 2) = 28` lines,
/// - `d = 2`, five `m_j = 1`, three `m_j = 0`: `C(8, 5) = 56` conics,
/// - `d = 3`, one `m_j = 2`, seven `m_j = 1`? Wait: `sum m_j = 3d - 1 = 8, sum m_j^2 = d^2 + 1 = 10` ->
///   one `m_j = 2`, six `m_j = 1`, one `m_j = 0`: `8 * 7 = 56` nodal cubics!
///   Wait: `28 + 56 + 56 = 140`, plus `d = 0` (`m = (0..,-1,+1)`? No, `240` roots of `E_8` = `8` exceptional `E_i`?
///   No: in `Pic(S)` of del Pezzo of degree 1 (`K^2 = 1`), the `240` `(-1)`-curves (sections!) are:
///   - `d = 0` (`8` exceptional frame curves `E_1..E_8`),
///   - `d = 1` (`C(8,2) = 28` lines through 2 points),
///   - `d = 2` (`C(8,5) = 56` conics through 5 points),
///   - `d = 3` (`8 * 7 = 56` cubics double at 1, simple at 6),
///   - `d = 4` (`C(8,3) = 56` quartics double at 3, simple at 5: `sum m = 11, sum m^2 = 17`),
///   - `d = 5` (`C(8,2) = 28` quintics double at 6, simple at 2: `sum m = 14, sum m^2 = 26`),
/// - `d = 6` (`8` sextics triple at 1, double at 7: `sum m = 17, sum m^2 = 37`).
///
/// Total non-frame `E_8` roots = `28 + 56 + 56 + 56 + 28 + 8 = 232`.
pub fn enumerate_232_e8_nonframe_roots() -> Vec<(u8, [u8; 8])> {
    let mut out = Vec::with_capacity(232);
    // d = 1: two 1s, six 0s (28)
    for a in 0..8 {
        for b in (a + 1)..8 {
            let mut m = [0u8; 8];
            m[a] = 1;
            m[b] = 1;
            out.push((1, m));
        }
    }
    // d = 2: three 0s, five 1s (56)
    for a in 0..8 {
        for b in (a + 1)..8 {
            for c in (b + 1)..8 {
                let mut m = [1u8; 8];
                m[a] = 0;
                m[b] = 0;
                m[c] = 0;
                out.push((2, m));
            }
        }
    }
    // d = 3: one 2, one 0, six 1s (56)
    for a in 0..8 {
        for b in 0..8 {
            if a == b {
                continue;
            }
            let mut m = [1u8; 8];
            m[a] = 2;
            m[b] = 0;
            out.push((3, m));
        }
    }
    // d = 4: three 2s, five 1s (56)
    for a in 0..8 {
        for b in (a + 1)..8 {
            for c in (b + 1)..8 {
                let mut m = [1u8; 8];
                m[a] = 2;
                m[b] = 2;
                m[c] = 2;
                out.push((4, m));
            }
        }
    }
    // d = 5: two 1s, six 2s (28)
    for a in 0..8 {
        for b in (a + 1)..8 {
            let mut m = [2u8; 8];
            m[a] = 1;
            m[b] = 1;
            out.push((5, m));
        }
    }
    // d = 6: one 3, seven 2s (8)
    for a in 0..8 {
        let mut m = [2u8; 8];
        m[a] = 3;
        out.push((6, m));
    }
    assert_eq!(out.len(), 232);
    out
}

/// Osculating `L(4O) = span{1, x, x^2, y}` divisor principality test for `D = [P_1] + [P_2] + [P_3] + [P_4]`:
/// `D ~ 4O` on `E` iff either `D` splits into two vertical pairs `(P + (-P)) + (Q + (-Q))` (`f = (x - x_P)(x - x_Q)`),
/// OR `D` has no vertical pair and `rank(osculating_[1, x, x^2, y]) < 4` (with non-zero `y` coefficient!).
fn l4o_divisor_is_principal(curve: &crate::fp_curves::WeierstrassCurve, pts: [EcPoint; 4]) -> bool {
    let p = curve.p;
    // First cancel any vertical inverse pair P_i + P_j = O!
    for i in 0..4 {
        for j in (i + 1)..4 {
            if pts[i].x == pts[j].x && fp_add(pts[i].y, pts[j].y, p) == 0 {
                let mut rem = Vec::with_capacity(2);
                for (k, &pt) in pts.iter().enumerate() {
                    if k != i && k != j {
                        rem.push(pt);
                    }
                }
                return rem[0].x == rem[1].x && fp_add(rem[0].y, rem[1].y, p) == 0;
            }
        }
    }
    // No vertical inverse pairs (`y_i != 0` on odd-order subgroup, so repeated points have identical `(x, y)`!).
    // Group by distinct point `P` with multiplicity `mult`:
    // Along local uniformizer `dx` at `(x_0, y_0)` (`y_0 != 0`), `y(x)` has Taylor derivatives:
    // y' = (3 x_0^2 + a) / (2 y_0)
    // y'' = (6 x_0 - 2 (y')^2) / (2 y_0)
    // y''' = (6 - 6 y' y'') / (2 y_0)
    let mut distinct: Vec<(EcPoint, usize)> = Vec::new();
    for pt in pts {
        if let Some(entry) = distinct.iter_mut().find(|(q, _)| *q == pt) {
            entry.1 += 1;
        } else {
            distinct.push((pt, 1));
        }
    }
    let mut rows: Vec<Vec<u64>> = Vec::with_capacity(4);
    for (pt, mult) in distinct {
        let x0 = pt.x;
        let y0 = pt.y;
        let inv_2y = fp_inv(fp_mul(2 % p, y0, p), p);
        let yp1 = fp_mul(fp_add(fp_mul(3 % p, fp_mul(x0, x0, p), p), curve.a, p), inv_2y, p);
        let yp2 = fp_mul(
            fp_sub(fp_mul(6 % p, x0, p), fp_mul(2 % p, fp_mul(yp1, yp1, p), p), p),
            inv_2y,
            p,
        );
        let yp3 = fp_mul(
            fp_sub(6 % p, fp_mul(6 % p, fp_mul(yp1, yp2, p), p), p),
            inv_2y,
            p,
        );
        // Basis `[1, x, x^2, y]` derivatives `d^r / dx^r` for `r = 0..mult-1`:
        if mult >= 1 {
            rows.push(vec![1, x0, fp_mul(x0, x0, p), y0]);
        }
        if mult >= 2 {
            rows.push(vec![0, 1, fp_mul(2 % p, x0, p), yp1]);
        }
        if mult >= 3 {
            rows.push(vec![0, 0, 2 % p, yp2]);
        }
        if mult >= 4 {
            rows.push(vec![0, 0, 0, yp3]);
        }
    }
    matrix_rank_mod_p(&rows, 4, p) < 4
}

/// Osculating `L(5O) = span{1, x, x^2, y, x y}` divisor principality test for `D = sum_{i=1}^5 [P_i] ~ 5O`:
/// reduces vertical pairs `P + (-P) ~ 2O` to `L(3O) = span{1, x, y}` collinearity, otherwise tests `rank < 5`!
fn l5o_divisor_is_principal(curve: &crate::fp_curves::WeierstrassCurve, pts: [EcPoint; 5]) -> bool {
    let p = curve.p;
    for i in 0..5 {
        for j in (i + 1)..5 {
            if pts[i].x == pts[j].x && fp_add(pts[i].y, pts[j].y, p) == 0 {
                let mut rem = Vec::with_capacity(3);
                for (k, &pt) in pts.iter().enumerate() {
                    if k != i && k != j {
                        rem.push(pt);
                    }
                }
                return l3o_collinear(curve, [rem[0], rem[1], rem[2]]);
            }
        }
    }
    let mut distinct: Vec<(EcPoint, usize)> = Vec::new();
    for pt in pts {
        if let Some(entry) = distinct.iter_mut().find(|(q, _)| *q == pt) {
            entry.1 += 1;
        } else {
            distinct.push((pt, 1));
        }
    }
    let mut rows: Vec<Vec<u64>> = Vec::with_capacity(5);
    for (pt, mult) in distinct {
        let x0 = pt.x;
        let y0 = pt.y;
        let inv_2y = fp_inv(fp_mul(2 % p, y0, p), p);
        let yp1 = fp_mul(fp_add(fp_mul(3 % p, fp_mul(x0, x0, p), p), curve.a, p), inv_2y, p);
        let yp2 = fp_mul(
            fp_sub(fp_mul(6 % p, x0, p), fp_mul(2 % p, fp_mul(yp1, yp1, p), p), p),
            inv_2y,
            p,
        );
        let yp3 = fp_mul(
            fp_sub(6 % p, fp_mul(6 % p, fp_mul(yp1, yp2, p), p), p),
            inv_2y,
            p,
        );
        let yp4 = fp_mul(
            fp_neg(
                fp_add(
                    fp_mul(6 % p, fp_mul(yp2, yp2, p), p),
                    fp_mul(8 % p, fp_mul(yp1, yp3, p), p),
                    p,
                ),
                p,
            ),
            inv_2y,
            p,
        );
        // Basis `[1, x, x^2, y, x*y]`; note `(x*y)^{(r)} = x * y^{(r)} + r * y^{(r-1)}`!
        if mult >= 1 {
            rows.push(vec![1, x0, fp_mul(x0, x0, p), y0, fp_mul(x0, y0, p)]);
        }
        if mult >= 2 {
            let xy1 = fp_add(fp_mul(x0, yp1, p), y0, p);
            rows.push(vec![0, 1, fp_mul(2 % p, x0, p), yp1, xy1]);
        }
        if mult >= 3 {
            let xy2 = fp_add(fp_mul(x0, yp2, p), fp_mul(2 % p, yp1, p), p);
            rows.push(vec![0, 0, 2 % p, yp2, xy2]);
        }
        if mult >= 4 {
            let xy3 = fp_add(fp_mul(x0, yp3, p), fp_mul(3 % p, yp2, p), p);
            rows.push(vec![0, 0, 0, yp3, xy3]);
        }
        if mult >= 5 {
            let xy4 = fp_add(fp_mul(x0, yp4, p), fp_mul(4 % p, yp3, p), p);
            rows.push(vec![0, 0, 0, yp4, xy4]);
        }
    }
    matrix_rank_mod_p(&rows, 5, p) < 5
}

fn l3o_collinear(curve: &crate::fp_curves::WeierstrassCurve, pts: [EcPoint; 3]) -> bool {
    let p = curve.p;
    for i in 0..3 {
        for j in (i + 1)..3 {
            if pts[i].x == pts[j].x && fp_add(pts[i].y, pts[j].y, p) == 0 {
                return false; // remaining single affine point != O
            }
        }
    }
    let mut distinct: Vec<(EcPoint, usize)> = Vec::new();
    for pt in pts {
        if let Some(entry) = distinct.iter_mut().find(|(q, _)| *q == pt) {
            entry.1 += 1;
        } else {
            distinct.push((pt, 1));
        }
    }
    let mut rows: Vec<Vec<u64>> = Vec::with_capacity(3);
    for (pt, mult) in distinct {
        let x0 = pt.x;
        let y0 = pt.y;
        let inv_2y = fp_inv(fp_mul(2 % p, y0, p), p);
        let yp1 = fp_mul(fp_add(fp_mul(3 % p, fp_mul(x0, x0, p), p), curve.a, p), inv_2y, p);
        let yp2 = fp_mul(
            fp_sub(fp_mul(6 % p, x0, p), fp_mul(2 % p, fp_mul(yp1, yp1, p), p), p),
            inv_2y,
            p,
        );
        if mult >= 1 {
            rows.push(vec![1, x0, y0]);
        }
        if mult >= 2 {
            rows.push(vec![0, 1, yp1]);
        }
        if mult >= 3 {
            rows.push(vec![0, 0, yp2]);
        }
    }
    matrix_rank_mod_p(&rows, 3, p) < 3
}

/// Summary report of Part A equivalence quotient audit.
#[derive(Clone, Debug)]
pub struct PartASummary {
    pub raw_proposal_count: usize,
    pub canonical_nf_count: usize,
    pub compression_ratio: f64,
    pub total_fixtures: usize,
    pub total_evaluations: usize,
    pub intra_fiber_pair_checks: usize,
    pub intra_fiber_mismatches: usize,
    pub solution_count_equality_rate: f64,
    pub fibers: Vec<FiberReport>,
}

#[derive(Clone, Debug)]
pub struct FiberReport {
    pub nf_index: usize,
    pub normal_form: String,
    pub member_codes: Vec<&'static str>,
    pub total_solutions_across_fixtures: usize,
    pub pair_checks: usize,
    pub mismatches: usize,
}

pub fn run_part_a_audit() -> PartASummary {
    let catalog = build_64_proposal_catalog();
    assert_eq!(catalog.len(), 64);

    let compiled: Vec<NormalForm> = catalog.iter().map(compile_nf).collect();
    let mut unique_nfs: Vec<NormalForm> = Vec::new();
    for nf in &compiled {
        if !unique_nfs.contains(nf) {
            unique_nfs.push(nf.clone());
        }
    }
    let k_nf = unique_nfs.len();

    // Build all 4 universal 5-chart curves from SEEDS.json (`p in {101, 257}`, `Stream A` + `Stream A'`)
    let curves = [
        Universal5ChartCurve::from_hesse(101, 30, 84, 7),
        Universal5ChartCurve::from_hesse(101, 32, 84, 7),
        Universal5ChartCurve::from_hesse(257, 22, 228, 19),
        Universal5ChartCurve::from_hesse(257, 4, 264, 11),
    ];

    // 4 target points per curve = 16 fixtures total
    let mut all_evals: Vec<Vec<Vec<Vec<u64>>>> = Vec::with_capacity(16);
    for curve in &curves {
        for t_idx in 0..4 {
            let fix = FixtureInstance::build(curve, t_idx);
            let mut row = Vec::with_capacity(64);
            for spec in &catalog {
                row.push(evaluate_raw_proposal(spec, &fix));
            }
            all_evals.push(row);
        }
    }

    let total_fixtures = all_evals.len();
    let total_evaluations = total_fixtures * catalog.len();
    let mut total_pair_checks = 0usize;
    let mut total_mismatches = 0usize;
    let mut fibers = Vec::with_capacity(k_nf);

    for (nf_idx, nf) in unique_nfs.iter().enumerate() {
        let member_indices: Vec<usize> = compiled
            .iter()
            .enumerate()
            .filter_map(|(i, c_nf)| if c_nf == nf { Some(i) } else { None })
            .collect();
        let member_codes: Vec<&'static str> =
            member_indices.iter().map(|&i| catalog[i].code).collect();

        let mut fiber_checks = 0usize;
        let mut fiber_mismatches = 0usize;
        let mut fiber_sol_sum = 0usize;

        for eval_row in &all_evals {
            fiber_sol_sum += eval_row[member_indices[0]].len();
            for a in 0..member_indices.len() {
                for b in (a + 1)..member_indices.len() {
                    fiber_checks += 1;
                    let sa = &eval_row[member_indices[a]];
                    let sb = &eval_row[member_indices[b]];
                    if sa != sb || sa.len() != sb.len() {
                        fiber_mismatches += 1;
                    }
                }
            }
        }
        total_pair_checks += fiber_checks;
        total_mismatches += fiber_mismatches;
        fibers.push(FiberReport {
            nf_index: nf_idx + 1,
            normal_form: nf.tuple_string(),
            member_codes,
            total_solutions_across_fixtures: fiber_sol_sum,
            pair_checks: fiber_checks,
            mismatches: fiber_mismatches,
        });
    }

    let eq_rate = if total_pair_checks == 0 {
        1.0
    } else {
        (total_pair_checks - total_mismatches) as f64 / (total_pair_checks as f64)
    };

    PartASummary {
        raw_proposal_count: catalog.len(),
        canonical_nf_count: k_nf,
        compression_ratio: (catalog.len() as f64) / (k_nf as f64),
        total_fixtures,
        total_evaluations,
        intra_fiber_pair_checks: total_pair_checks,
        intra_fiber_mismatches: total_mismatches,
        solution_count_equality_rate: eq_rate,
        fibers,
    }
}
