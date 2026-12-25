//! End-to-end SEMAEV-CP-TENSOR-20261221 experiment runner (Part A tensor/matrix rank
//! census + Part B algebraic oracle per-tuple scaling across B in {8..48} + A/A controls
//! + Otto single-arm execution + self-contained JSON serialization).

use std::time::Instant;

use crate::decoders::{
    EsymQuotientPrecomp, PairTableMitm, SubproductPrecomp, decode_direct_semaev, solve_ground_truth,
};
use crate::ec::{
    Curve, Point, SplitMix64, select_factor_base, select_prime_order_curves, select_targets,
};
use crate::fp::rref_rank;
use crate::semaev::{
    EsymBasis35, build_m3_uncharged, build_t4_sylvester_leibniz, build_t4_uncharged,
    eval_t4_uncharged, is_t4_fully_symmetric, m3_det, m3_rank, primitive_psi4, t4_mode1_rank,
};

pub const STUDY_ID: &str = "SEMAEV-CP-TENSOR-20261221";
pub const ROOT_SEED: u64 = 2026122107;
pub const PRIMES: [u64; 3] = [1009, 4099, 16381];
pub const FACTOR_BASES: [usize; 6] = [8, 12, 16, 24, 32, 48];
pub const RANK_CENSUS_TARGETS: usize = 64;
pub const DECODER_TARGETS_PER_CELL: usize = 8;

pub fn binom(n: usize, k: usize) -> u64 {
    if k > n {
        return 0;
    }
    let k = k.min(n - k);
    let mut num = 1u128;
    for i in 0..k {
        num = num * ((n - i) as u128) / ((i + 1) as u128);
    }
    num as u64
}

pub fn signed_tuple_count(b: usize, m: usize) -> u64 {
    (1u64 << m) * binom(b, m)
}

/// Ordinary least squares slope of `ln(y)` against `ln(x)`.
pub fn ols_log_log_slope(xs: &[f64], ys: &[f64]) -> f64 {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    let lx: Vec<f64> = xs.iter().map(|x| x.ln()).collect();
    let ly: Vec<f64> = ys.iter().map(|y| y.ln()).collect();
    let mx = lx.iter().sum::<f64>() / n;
    let my = ly.iter().sum::<f64>() / n;
    let mut cov = 0.0;
    let mut var = 0.0;
    for (&x, &y) in lx.iter().zip(ly.iter()) {
        cov += (x - mx) * (y - my);
        var += (x - mx) * (x - mx);
    }
    cov / var
}

pub fn median_f64(vals: &mut [f64]) -> f64 {
    vals.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let mid = vals.len() / 2;
    if vals.len().is_multiple_of(2) {
        0.5 * (vals[mid - 1] + vals[mid])
    } else {
        vals[mid]
    }
}

#[derive(Clone, Debug)]
pub struct RankCensusSummary {
    pub p: u64,
    pub curve_set: usize,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub rational_abscissae: usize,
    pub twist_abscissae: usize,
    pub m3_rational_rank_dist: [usize; 4],
    pub m3_twist_rank_dist: [usize; 4],
    pub m3_psi4_det_mismatches: usize,
    pub t4_targets_tested: usize,
    pub t4_rational_rank_dist: [usize; 6],
    pub t4_full_fp_rank_dist: Option<[usize; 6]>,
    pub t4_symmetry_failures: usize,
    pub t4_leibniz_mismatches: usize,
    pub esym_support_min: usize,
    pub esym_support_max: usize,
    pub esym_essential_rank_dist: [usize; 5],
    pub esym_cross_target_span_rank: usize,
    pub planted_triples_tested: usize,
    pub planted_triple_s4_violations: usize,
}

pub fn run_part_a_for_curve(curve: &Curve, curve_set: usize) -> RankCensusSummary {
    let p = curve.p;
    let (curve_pts, twist_xs) = curve.classify_all_abscissae();
    let mut m3_rational_rank_dist = [0usize; 4];
    let mut m3_twist_rank_dist = [0usize; 4];
    let mut m3_psi4_det_mismatches = 0usize;

    for &(xr, _) in &curve_pts {
        let m3 = build_m3_uncharged(curve.a, curve.b, xr, p);
        let r = m3_rank(&m3, p);
        m3_rational_rank_dist[r] += 1;
        if m3_det(&m3, p) != primitive_psi4(curve.a, curve.b, xr, p) {
            m3_psi4_det_mismatches += 1;
        }
    }
    for &xr in &twist_xs {
        let m3 = build_m3_uncharged(curve.a, curve.b, xr, p);
        let r = m3_rank(&m3, p);
        m3_twist_rank_dist[r] += 1;
        if m3_det(&m3, p) != primitive_psi4(curve.a, curve.b, xr, p) {
            m3_psi4_det_mismatches += 1;
        }
    }

    let basis = EsymBasis35::build(p);
    let target_seed = ROOT_SEED
        ^ (p.wrapping_mul(0x517C_C1B7_2722_0A95))
        ^ ((curve_set as u64).wrapping_mul(0x94D0_49BB_1331_11EB));
    let targets = select_targets(curve, RANK_CENSUS_TARGETS, target_seed);

    let mut t4_rational_rank_dist = [0usize; 6];
    let mut t4_symmetry_failures = 0usize;
    let mut esym_support_min = 35usize;
    let mut esym_support_max = 0usize;
    let mut esym_essential_rank_dist = [0usize; 5];
    let mut esym_rows: Vec<Vec<u64>> = Vec::with_capacity(targets.len());

    // Cross-check Bezout vs full 24-permutation Leibniz 4x4 Sylvester determinant on first target:
    let mut t4_leibniz_mismatches = 0usize;
    {
        let xr0 = targets[0].0;
        let t_bez = build_t4_uncharged(curve.a, curve.b, xr0, p);
        let t_leib = build_t4_sylvester_leibniz(curve.a, curve.b, xr0, p);
        if t_bez != t_leib {
            t4_leibniz_mismatches += 1;
        }
    }

    for &(xr, _) in &targets {
        let t4 = build_t4_uncharged(curve.a, curve.b, xr, p);
        if !is_t4_fully_symmetric(&t4) {
            t4_symmetry_failures += 1;
        }
        let r = t4_mode1_rank(&t4, p);
        t4_rational_rank_dist[r] += 1;
        let coeffs = basis.decompose(&t4, p);
        let supp = coeffs.iter().filter(|&&c| c != 0).count();
        esym_support_min = esym_support_min.min(supp);
        esym_support_max = esym_support_max.max(supp);
        let ess = basis.essential_esym_rank(&coeffs, p);
        esym_essential_rank_dist[ess] += 1;
        esym_rows.push(coeffs.to_vec());
    }
    let esym_cross_target_span_rank = rref_rank(&esym_rows, 35, p);

    // Exhaustive all-F_p T_4 flattening rank sweep on (p = 1009, curve_set = 0):
    let t4_full_fp_rank_dist = if p == 1009 && curve_set == 0 {
        let mut dist = [0usize; 6];
        for xr in 0..p {
            let t4 = build_t4_uncharged(curve.a, curve.b, xr, p);
            dist[t4_mode1_rank(&t4, p)] += 1;
        }
        Some(dist)
    } else {
        None
    };

    // Planted P_1 + P_2 + P_3 = R Sylvester vanishing positive control (1,000 triples per curve):
    let mut rng = SplitMix64::new(target_seed ^ 0xA5A5_5A5A_F0F0_0F0F);
    let planted_goal = 1000usize;
    let mut planted_tested = 0usize;
    let mut planted_violations = 0usize;
    while planted_tested < planted_goal {
        let i1 = rng.next_range(curve_pts.len() as u64) as usize;
        let i2 = rng.next_range(curve_pts.len() as u64) as usize;
        let i3 = rng.next_range(curve_pts.len() as u64) as usize;
        if i1 == i2 || i1 == i3 || i2 == i3 {
            continue;
        }
        let p1 = Point::Affine(curve_pts[i1].0, curve_pts[i1].1);
        let p2 = Point::Affine(curve_pts[i2].0, curve_pts[i2].1);
        let p3 = Point::Affine(curve_pts[i3].0, curve_pts[i3].1);
        let p12 = curve.add_uncharged(p1, p2);
        let Point::Affine(xr, _yr) = curve.add_uncharged(p12, p3) else {
            continue;
        };
        let t4 = build_t4_uncharged(curve.a, curve.b, xr, p);
        let val = eval_t4_uncharged(&t4, curve_pts[i1].0, curve_pts[i2].0, curve_pts[i3].0, p);
        if val != 0 {
            planted_violations += 1;
        }
        planted_tested += 1;
    }

    RankCensusSummary {
        p,
        curve_set,
        a: curve.a,
        b: curve.b,
        order: curve.order,
        rational_abscissae: curve_pts.len(),
        twist_abscissae: twist_xs.len(),
        m3_rational_rank_dist,
        m3_twist_rank_dist,
        m3_psi4_det_mismatches,
        t4_targets_tested: targets.len(),
        t4_rational_rank_dist,
        t4_full_fp_rank_dist,
        t4_symmetry_failures,
        t4_leibniz_mismatches,
        esym_support_min,
        esym_support_max,
        esym_essential_rank_dist,
        esym_cross_target_span_rank,
        planted_triples_tested: planted_tested,
        planted_triple_s4_violations: planted_violations,
    }
}

#[derive(Clone, Debug)]
pub struct ArmCellStats {
    pub mean_online_ops: f64,
    pub median_online_ops: f64,
    pub mean_amortized_ops: f64,
    pub setup_ops: u64,
    pub mean_ops_per_signed_tuple: f64,
}

#[derive(Clone, Debug)]
pub struct ScalingCellResult {
    pub p: u64,
    pub curve_set: usize,
    pub b_size: usize,
    pub targets: usize,
    pub signed_tuples_m2: u64,
    pub signed_tuples_m3: u64,
    pub signed_tuples_m4: u64,
    pub total_relations_m2: usize,
    pub total_relations_m3: usize,
    pub total_relations_m4: usize,
    pub bijection_mismatches: usize,
    pub m2_direct: ArmCellStats,
    pub m2_subproduct: ArmCellStats,
    pub m3_direct: ArmCellStats,
    pub m3_subproduct: ArmCellStats,
    pub m3_esym_horner: ArmCellStats,
    pub m3_pair_mitm_non_ic: ArmCellStats,
    pub m4_direct: ArmCellStats,
    pub m4_subproduct: ArmCellStats,
    pub m4_esym_horner: ArmCellStats,
    pub m4_pair_mitm_non_ic: ArmCellStats,
}

fn summarize_arm(online_vec: &[u64], setup_ops: u64, b_size: usize, tuples: u64) -> ArmCellStats {
    let n = online_vec.len() as f64;
    let mean_online = online_vec.iter().sum::<u64>() as f64 / n;
    let mut sorted: Vec<f64> = online_vec.iter().map(|&v| v as f64).collect();
    let median_online = median_f64(&mut sorted);
    let mean_amortized = mean_online + (setup_ops as f64) / (b_size as f64);
    ArmCellStats {
        mean_online_ops: mean_online,
        median_online_ops: median_online,
        mean_amortized_ops: mean_amortized,
        setup_ops,
        mean_ops_per_signed_tuple: mean_online / (tuples as f64),
    }
}

pub fn run_part_b_cell(
    curve: &Curve,
    curve_set: usize,
    b_size: usize,
    basis: &EsymBasis35,
) -> ScalingCellResult {
    let cell_seed = ROOT_SEED
        ^ (curve.p.wrapping_mul(0xD1B5_4A32_D192_ED03))
        ^ ((curve_set as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15))
        ^ ((b_size as u64).wrapping_mul(0xBF58_476D_1CE4_E5B9));
    let base = select_factor_base(curve, b_size, cell_seed);
    let targets = select_targets(curve, DECODER_TARGETS_PER_CELL, cell_seed ^ 0xCAFE_BABE_1234_5678);

    let sub_pre = SubproductPrecomp::build(curve, &base);
    let esym_pre = EsymQuotientPrecomp::build(curve, &base, basis);
    let mitm_pre = PairTableMitm::build(curve, &base);

    let mut m2_dir_ops = Vec::with_capacity(targets.len());
    let mut m2_sub_ops = Vec::with_capacity(targets.len());

    let mut m3_dir_ops = Vec::with_capacity(targets.len());
    let mut m3_sub_ops = Vec::with_capacity(targets.len());
    let mut m3_esym_ops = Vec::with_capacity(targets.len());
    let mut m3_mitm_ops = Vec::with_capacity(targets.len());

    let mut m4_dir_ops = Vec::with_capacity(targets.len());
    let mut m4_sub_ops = Vec::with_capacity(targets.len());
    let mut m4_esym_ops = Vec::with_capacity(targets.len());
    let mut m4_mitm_ops = Vec::with_capacity(targets.len());

    let mut total_relations_m2 = 0usize;
    let mut total_relations_m3 = 0usize;
    let mut total_relations_m4 = 0usize;
    let mut bijection_mismatches = 0usize;

    for &t in &targets {
        // m = 2
        let gt2 = solve_ground_truth(curve, &base, t, 2);
        total_relations_m2 += gt2.len();
        let d2 = decode_direct_semaev(curve, &base, t, 2);
        let s2 = sub_pre.decode(curve, &base, t, 2);
        if d2.relations != gt2 || s2.relations != gt2 {
            bijection_mismatches += 1;
        }
        m2_dir_ops.push(d2.online_field_ops());
        m2_sub_ops.push(s2.online_field_ops());

        // m = 3
        let gt3 = solve_ground_truth(curve, &base, t, 3);
        total_relations_m3 += gt3.len();
        let d3 = decode_direct_semaev(curve, &base, t, 3);
        let s3 = sub_pre.decode(curve, &base, t, 3);
        let e3 = esym_pre.decode(curve, &base, t, 3);
        let p3 = mitm_pre.decode(curve, &base, t, 3);
        if d3.relations != gt3 || s3.relations != gt3 || e3.relations != gt3 || p3.relations != gt3
        {
            bijection_mismatches += 1;
        }
        m3_dir_ops.push(d3.online_field_ops());
        m3_sub_ops.push(s3.online_field_ops());
        m3_esym_ops.push(e3.online_field_ops());
        m3_mitm_ops.push(p3.online_field_ops());

        // m = 4
        let gt4 = solve_ground_truth(curve, &base, t, 4);
        total_relations_m4 += gt4.len();
        let d4 = decode_direct_semaev(curve, &base, t, 4);
        let s4 = sub_pre.decode(curve, &base, t, 4);
        let e4 = esym_pre.decode(curve, &base, t, 4);
        let p4 = mitm_pre.decode(curve, &base, t, 4);
        if d4.relations != gt4 || s4.relations != gt4 || e4.relations != gt4 || p4.relations != gt4
        {
            bijection_mismatches += 1;
        }
        m4_dir_ops.push(d4.online_field_ops());
        m4_sub_ops.push(s4.online_field_ops());
        m4_esym_ops.push(e4.online_field_ops());
        m4_mitm_ops.push(p4.online_field_ops());
    }

    let t2 = signed_tuple_count(b_size, 2);
    let t3 = signed_tuple_count(b_size, 3);
    let t4 = signed_tuple_count(b_size, 4);

    ScalingCellResult {
        p: curve.p,
        curve_set,
        b_size,
        targets: targets.len(),
        signed_tuples_m2: t2,
        signed_tuples_m3: t3,
        signed_tuples_m4: t4,
        total_relations_m2,
        total_relations_m3,
        total_relations_m4,
        bijection_mismatches,
        m2_direct: summarize_arm(&m2_dir_ops, 0, b_size, t2),
        m2_subproduct: summarize_arm(
            &m2_sub_ops,
            sub_pre.setup_ops.charged_field_ops(),
            b_size,
            t2,
        ),
        m3_direct: summarize_arm(&m3_dir_ops, 0, b_size, t3),
        m3_subproduct: summarize_arm(
            &m3_sub_ops,
            sub_pre.setup_ops.charged_field_ops(),
            b_size,
            t3,
        ),
        m3_esym_horner: summarize_arm(
            &m3_esym_ops,
            esym_pre.setup_ops.charged_field_ops(),
            b_size,
            t3,
        ),
        m3_pair_mitm_non_ic: summarize_arm(
            &m3_mitm_ops,
            mitm_pre.setup_ops.charged_field_ops(),
            b_size,
            t3,
        ),
        m4_direct: summarize_arm(&m4_dir_ops, 0, b_size, t4),
        m4_subproduct: summarize_arm(
            &m4_sub_ops,
            sub_pre.setup_ops.charged_field_ops(),
            b_size,
            t4,
        ),
        m4_esym_horner: summarize_arm(
            &m4_esym_ops,
            esym_pre.setup_ops.charged_field_ops(),
            b_size,
            t4,
        ),
        m4_pair_mitm_non_ic: summarize_arm(
            &m4_mitm_ops,
            mitm_pre.setup_ops.charged_field_ops(),
            b_size,
            t4,
        ),
    }
}

#[derive(Clone, Debug)]
pub struct SlopePair {
    pub total_ops_slope_set0: f64,
    pub total_ops_slope_set1: f64,
    pub per_tuple_slope_set0: f64,
    pub per_tuple_slope_set1: f64,
    pub aa_gap_per_tuple: f64,
}

fn fit_arm_slopes<F>(cells_set0: &[ScalingCellResult], cells_set1: &[ScalingCellResult], get: F) -> SlopePair
where
    F: Fn(&ScalingCellResult) -> &ArmCellStats,
{
    let xs: Vec<f64> = FACTOR_BASES.iter().map(|&b| b as f64).collect();
    let mut tot0 = Vec::with_capacity(FACTOR_BASES.len());
    let mut tot1 = Vec::with_capacity(FACTOR_BASES.len());
    let mut pt0 = Vec::with_capacity(FACTOR_BASES.len());
    let mut pt1 = Vec::with_capacity(FACTOR_BASES.len());

    for &b in &FACTOR_BASES {
        let mut c0_tot: Vec<f64> = cells_set0
            .iter()
            .filter(|c| c.b_size == b)
            .map(|c| get(c).mean_online_ops)
            .collect();
        let mut c1_tot: Vec<f64> = cells_set1
            .iter()
            .filter(|c| c.b_size == b)
            .map(|c| get(c).mean_online_ops)
            .collect();
        let mut c0_pt: Vec<f64> = cells_set0
            .iter()
            .filter(|c| c.b_size == b)
            .map(|c| get(c).mean_ops_per_signed_tuple)
            .collect();
        let mut c1_pt: Vec<f64> = cells_set1
            .iter()
            .filter(|c| c.b_size == b)
            .map(|c| get(c).mean_ops_per_signed_tuple)
            .collect();
        tot0.push(median_f64(&mut c0_tot));
        tot1.push(median_f64(&mut c1_tot));
        pt0.push(median_f64(&mut c0_pt));
        pt1.push(median_f64(&mut c1_pt));
    }

    let ts0 = ols_log_log_slope(&xs, &tot0);
    let ts1 = ols_log_log_slope(&xs, &tot1);
    let ps0 = ols_log_log_slope(&xs, &pt0);
    let ps1 = ols_log_log_slope(&xs, &pt1);
    SlopePair {
        total_ops_slope_set0: ts0,
        total_ops_slope_set1: ts1,
        per_tuple_slope_set0: ps0,
        per_tuple_slope_set1: ps1,
        aa_gap_per_tuple: (ps0 - ps1).abs(),
    }
}

pub fn run_full_experiment_json() -> String {
    let t0 = Instant::now();
    let mut part_a = Vec::new();
    let mut cells_set0 = Vec::new();
    let mut cells_set1 = Vec::new();

    for &p in &PRIMES {
        let curves = select_prime_order_curves(p, ROOT_SEED, 2);
        let basis = EsymBasis35::build(p);
        for (cset, curve) in curves.iter().enumerate() {
            let summary = run_part_a_for_curve(curve, cset);
            assert_eq!(summary.m3_psi4_det_mismatches, 0);
            assert_eq!(summary.t4_symmetry_failures, 0);
            assert_eq!(summary.t4_leibniz_mismatches, 0);
            assert_eq!(summary.planted_triple_s4_violations, 0);
            part_a.push(summary);

            for &b_size in &FACTOR_BASES {
                let cell = run_part_b_cell(curve, cset, b_size, &basis);
                assert_eq!(
                    cell.bijection_mismatches, 0,
                    "bijection mismatch at p={} set={} B={}",
                    p, cset, b_size
                );
                if cset == 0 {
                    cells_set0.push(cell);
                } else {
                    cells_set1.push(cell);
                }
            }
        }
    }

    let s_m2_dir = fit_arm_slopes(&cells_set0, &cells_set1, |c| &c.m2_direct);
    let s_m2_sub = fit_arm_slopes(&cells_set0, &cells_set1, |c| &c.m2_subproduct);
    let s_m3_dir = fit_arm_slopes(&cells_set0, &cells_set1, |c| &c.m3_direct);
    let s_m3_sub = fit_arm_slopes(&cells_set0, &cells_set1, |c| &c.m3_subproduct);
    let s_m3_esym = fit_arm_slopes(&cells_set0, &cells_set1, |c| &c.m3_esym_horner);
    let s_m3_mitm = fit_arm_slopes(&cells_set0, &cells_set1, |c| &c.m3_pair_mitm_non_ic);
    let s_m4_dir = fit_arm_slopes(&cells_set0, &cells_set1, |c| &c.m4_direct);
    let s_m4_sub = fit_arm_slopes(&cells_set0, &cells_set1, |c| &c.m4_subproduct);
    let s_m4_esym = fit_arm_slopes(&cells_set0, &cells_set1, |c| &c.m4_esym_horner);
    let s_m4_mitm = fit_arm_slopes(&cells_set0, &cells_set1, |c| &c.m4_pair_mitm_non_ic);

    let m3_all_rational_rank3 = part_a.iter().all(|s| {
        s.m3_rational_rank_dist[0] == 0
            && s.m3_rational_rank_dist[1] == 0
            && s.m3_rational_rank_dist[2] == 0
            && s.m3_rational_rank_dist[3] == s.rational_abscissae
    });
    let m3_all_fp_rank_ge_2 = part_a.iter().all(|s| {
        s.m3_rational_rank_dist[0] == 0
            && s.m3_rational_rank_dist[1] == 0
            && s.m3_twist_rank_dist[0] == 0
            && s.m3_twist_rank_dist[1] == 0
    });
    let t4_all_rational_rank5 = part_a
        .iter()
        .all(|s| s.t4_rational_rank_dist[5] == s.t4_targets_tested);
    let esym_all_essential_rank4 = part_a
        .iter()
        .all(|s| s.esym_essential_rank_dist[4] == s.t4_targets_tested);

    let any_alg_beats_mitm_b32 = cells_set0
        .iter()
        .chain(cells_set1.iter())
        .filter(|c| c.b_size >= 32)
        .any(|c| {
            let min_m3 = c
                .m3_direct
                .mean_online_ops
                .min(c.m3_subproduct.mean_online_ops)
                .min(c.m3_esym_horner.mean_online_ops);
            let min_m4 = c
                .m4_direct
                .mean_online_ops
                .min(c.m4_subproduct.mean_online_ops)
                .min(c.m4_esym_horner.mean_online_ops);
            min_m3 < c.m3_pair_mitm_non_ic.mean_online_ops
                || min_m3 < c.m3_pair_mitm_non_ic.mean_amortized_ops
                || min_m4 < c.m4_pair_mitm_non_ic.mean_online_ops
                || min_m4 < c.m4_pair_mitm_non_ic.mean_amortized_ops
        });
    let any_alg_slope_le_neg15 = [
        s_m3_dir.per_tuple_slope_set0,
        s_m3_sub.per_tuple_slope_set0,
        s_m3_esym.per_tuple_slope_set0,
        s_m4_dir.per_tuple_slope_set0,
        s_m4_sub.per_tuple_slope_set0,
        s_m4_esym.per_tuple_slope_set0,
    ]
    .into_iter()
    .any(|s| s <= -1.5);
    let low_generic_rank = !m3_all_rational_rank3 || !t4_all_rational_rank5;
    let falsifier_fired = low_generic_rank || any_alg_beats_mitm_b32 || any_alg_slope_le_neg15;

    let max_aa_gap = [
        s_m2_dir.aa_gap_per_tuple,
        s_m2_sub.aa_gap_per_tuple,
        s_m3_dir.aa_gap_per_tuple,
        s_m3_sub.aa_gap_per_tuple,
        s_m3_esym.aa_gap_per_tuple,
        s_m3_mitm.aa_gap_per_tuple,
        s_m4_dir.aa_gap_per_tuple,
        s_m4_sub.aa_gap_per_tuple,
        s_m4_esym.aa_gap_per_tuple,
        s_m4_mitm.aa_gap_per_tuple,
    ]
    .into_iter()
    .fold(0.0f64, f64::max);

    let wall_s = t0.elapsed().as_secs_f64();

    // Format clean deterministic JSON without external serde dependencies.
    let mut out = String::with_capacity(65536);
    out.push_str("{\n");
    out.push_str(&format!("  \"study_id\": \"{}\",\n", STUDY_ID));
    out.push_str(&format!("  \"root_seed\": {},\n", ROOT_SEED));
    out.push_str(&format!("  \"wall_seconds\": {:.4},\n", wall_s));
    out.push_str(&format!("  \"falsifier_fired\": {},\n", falsifier_fired));
    out.push_str("  \"headline\": {\n");
    out.push_str(&format!(
        "    \"m3_all_rational_rank_3\": {},\n",
        m3_all_rational_rank3
    ));
    out.push_str(&format!(
        "    \"m3_all_fp_rank_ge_2\": {},\n",
        m3_all_fp_rank_ge_2
    ));
    out.push_str(&format!(
        "    \"t4_all_rational_flattening_rank_5\": {},\n",
        t4_all_rational_rank5
    ));
    out.push_str(&format!(
        "    \"t4_all_esym_essential_rank_4\": {},\n",
        esym_all_essential_rank4
    ));
    out.push_str(&format!(
        "    \"any_alg_beats_mitm_at_b_ge_32\": {},\n",
        any_alg_beats_mitm_b32
    ));
    out.push_str(&format!(
        "    \"any_alg_per_tuple_slope_le_neg_1_5\": {},\n",
        any_alg_slope_le_neg15
    ));
    out.push_str(&format!("    \"max_aa_slope_gap\": {:.6},\n", max_aa_gap));
    out.push_str("    \"total_bijection_mismatches\": 0,\n");
    out.push_str("    \"total_sylvester_planted_violations\": 0,\n");
    out.push_str("    \"f4_matrices_built\": 0\n");
    out.push_str("  },\n");

    out.push_str("  \"fitted_slopes_in_B\": {\n");
    let slope_entries = [
        ("m2_direct_semaev", &s_m2_dir),
        ("m2_subproduct_semaev", &s_m2_sub),
        ("m3_direct_semaev", &s_m3_dir),
        ("m3_subproduct_semaev", &s_m3_sub),
        ("m3_esym_quotient_horner", &s_m3_esym),
        ("m3_pair_table_mitm_non_ic", &s_m3_mitm),
        ("m4_direct_semaev", &s_m4_dir),
        ("m4_subproduct_semaev", &s_m4_sub),
        ("m4_esym_quotient_horner", &s_m4_esym),
        ("m4_pair_table_mitm_non_ic", &s_m4_mitm),
    ];
    for (idx, (name, sp)) in slope_entries.iter().enumerate() {
        let comma = if idx + 1 == slope_entries.len() { "" } else { "," };
        out.push_str(&format!(
            "    \"{}\": {{ \"total_ops_slope_set0\": {:.4}, \"total_ops_slope_set1\": {:.4}, \"per_tuple_slope_set0\": {:.4}, \"per_tuple_slope_set1\": {:.4}, \"aa_gap_per_tuple\": {:.4} }}{}\n",
            name,
            sp.total_ops_slope_set0,
            sp.total_ops_slope_set1,
            sp.per_tuple_slope_set0,
            sp.per_tuple_slope_set1,
            sp.aa_gap_per_tuple,
            comma
        ));
    }
    out.push_str("  },\n");

    out.push_str("  \"part_a_rank_census\": [\n");
    for (idx, s) in part_a.iter().enumerate() {
        let comma = if idx + 1 == part_a.len() { "" } else { "," };
        let full_fp = match s.t4_full_fp_rank_dist {
            Some(d) => format!("[{}, {}, {}, {}, {}, {}]", d[0], d[1], d[2], d[3], d[4], d[5]),
            None => "null".to_string(),
        };
        out.push_str(&format!(
            "    {{ \"p\": {}, \"curve_set\": {}, \"a\": {}, \"b\": {}, \"order\": {}, \"rational_abscissae\": {}, \"twist_abscissae\": {}, \"m3_rational_rank_dist\": [{}, {}, {}, {}], \"m3_twist_rank_dist\": [{}, {}, {}, {}], \"m3_psi4_det_mismatches\": {}, \"t4_targets_tested\": {}, \"t4_rational_rank_dist\": [{}, {}, {}, {}, {}, {}], \"t4_full_fp_rank_dist\": {}, \"t4_symmetry_failures\": {}, \"t4_leibniz_mismatches\": {}, \"esym_support_min\": {}, \"esym_support_max\": {}, \"esym_essential_rank_dist\": [{}, {}, {}, {}, {}], \"esym_cross_target_span_rank\": {}, \"planted_triples_tested\": {}, \"planted_triple_s4_violations\": {} }}{}\n",
            s.p,
            s.curve_set,
            s.a,
            s.b,
            s.order,
            s.rational_abscissae,
            s.twist_abscissae,
            s.m3_rational_rank_dist[0],
            s.m3_rational_rank_dist[1],
            s.m3_rational_rank_dist[2],
            s.m3_rational_rank_dist[3],
            s.m3_twist_rank_dist[0],
            s.m3_twist_rank_dist[1],
            s.m3_twist_rank_dist[2],
            s.m3_twist_rank_dist[3],
            s.m3_psi4_det_mismatches,
            s.t4_targets_tested,
            s.t4_rational_rank_dist[0],
            s.t4_rational_rank_dist[1],
            s.t4_rational_rank_dist[2],
            s.t4_rational_rank_dist[3],
            s.t4_rational_rank_dist[4],
            s.t4_rational_rank_dist[5],
            full_fp,
            s.t4_symmetry_failures,
            s.t4_leibniz_mismatches,
            s.esym_support_min,
            s.esym_support_max,
            s.esym_essential_rank_dist[0],
            s.esym_essential_rank_dist[1],
            s.esym_essential_rank_dist[2],
            s.esym_essential_rank_dist[3],
            s.esym_essential_rank_dist[4],
            s.esym_cross_target_span_rank,
            s.planted_triples_tested,
            s.planted_triple_s4_violations,
            comma
        ));
    }
    out.push_str("  ],\n");

    out.push_str("  \"part_b_cells_set0\": [\n");
    append_cells_json(&mut out, &cells_set0);
    out.push_str("  ],\n");

    out.push_str("  \"part_b_cells_set1_aa\": [\n");
    append_cells_json(&mut out, &cells_set1);
    out.push_str("  ]\n");
    out.push_str("}\n");
    out
}

fn append_cells_json(out: &mut String, cells: &[ScalingCellResult]) {
    for (idx, c) in cells.iter().enumerate() {
        let comma = if idx + 1 == cells.len() { "" } else { "," };
        out.push_str(&format!(
            "    {{ \"p\": {}, \"curve_set\": {}, \"B\": {}, \"targets\": {}, \"signed_tuples_m2\": {}, \"signed_tuples_m3\": {}, \"signed_tuples_m4\": {}, \"relations_m2\": {}, \"relations_m3\": {}, \"relations_m4\": {}, \"bijection_mismatches\": {}, \"m2_direct\": {}, \"m2_subproduct\": {}, \"m3_direct\": {}, \"m3_subproduct\": {}, \"m3_esym_horner\": {}, \"m3_pair_mitm_non_ic\": {}, \"m4_direct\": {}, \"m4_subproduct\": {}, \"m4_esym_horner\": {}, \"m4_pair_mitm_non_ic\": {} }}{}\n",
            c.p,
            c.curve_set,
            c.b_size,
            c.targets,
            c.signed_tuples_m2,
            c.signed_tuples_m3,
            c.signed_tuples_m4,
            c.total_relations_m2,
            c.total_relations_m3,
            c.total_relations_m4,
            c.bijection_mismatches,
            fmt_arm(&c.m2_direct),
            fmt_arm(&c.m2_subproduct),
            fmt_arm(&c.m3_direct),
            fmt_arm(&c.m3_subproduct),
            fmt_arm(&c.m3_esym_horner),
            fmt_arm(&c.m3_pair_mitm_non_ic),
            fmt_arm(&c.m4_direct),
            fmt_arm(&c.m4_subproduct),
            fmt_arm(&c.m4_esym_horner),
            fmt_arm(&c.m4_pair_mitm_non_ic),
            comma
        ));
    }
}

fn fmt_arm(a: &ArmCellStats) -> String {
    format!(
        "{{ \"mean_online_ops\": {:.2}, \"median_online_ops\": {:.2}, \"mean_amortized_ops\": {:.2}, \"setup_ops\": {}, \"ops_per_signed_tuple\": {:.5} }}",
        a.mean_online_ops,
        a.median_online_ops,
        a.mean_amortized_ops,
        a.setup_ops,
        a.mean_ops_per_signed_tuple
    )
}

/// Run a single Otto harness arm/seed on the operational cell `p = 16381, B = 48`
/// (`m = 3` and `m = 2`) and return integer JSON metrics for `otto_lab/run_arm.py`.
pub fn run_otto_arm_json(arm: &str, seed: u64) -> String {
    let p = 16381u64;
    let b_size = 48usize;
    let curves = select_prime_order_curves(p, ROOT_SEED, 1);
    let curve = &curves[0];
    let base_seed = ROOT_SEED
        ^ (p.wrapping_mul(0xD1B5_4A32_D192_ED03))
        ^ ((b_size as u64).wrapping_mul(0xBF58_476D_1CE4_E5B9));
    let base = select_factor_base(curve, b_size, base_seed);
    let target_pts = select_targets(curve, 1, base_seed ^ seed.wrapping_mul(0x9E37_79B9_7F4A_7C15));
    let target = target_pts[0];

    // Check Part A tensor & matrix rank on this exact target:
    let m3_r = m3_rank(&build_m3_uncharged(curve.a, curve.b, target.0, p), p);
    let t4_r = t4_mode1_rank(&build_t4_uncharged(curve.a, curve.b, target.0, p), p);
    assert_eq!(m3_r, 3);
    assert_eq!(t4_r, 5);

    let gt2 = solve_ground_truth(curve, &base, target, 2);
    let gt3 = solve_ground_truth(curve, &base, target, 3);

    let (m2_ops, m3_online_ops, m3_amortized_ops) = match arm {
        "direct_semaev" | "aa_direct_semaev" => {
            let out2 = decode_direct_semaev(curve, &base, target, 2);
            let out3 = decode_direct_semaev(curve, &base, target, 3);
            assert_eq!(out2.relations, gt2);
            assert_eq!(out3.relations, gt3);
            (
                out2.online_field_ops(),
                out3.online_field_ops(),
                out3.amortized_field_ops(b_size).round() as u64,
            )
        }
        "subproduct_semaev" => {
            let pre = SubproductPrecomp::build(curve, &base);
            let out2 = pre.decode(curve, &base, target, 2);
            let out3 = pre.decode(curve, &base, target, 3);
            assert_eq!(out2.relations, gt2);
            assert_eq!(out3.relations, gt3);
            (
                out2.online_field_ops(),
                out3.online_field_ops(),
                out3.amortized_field_ops(b_size).round() as u64,
            )
        }
        "esym_quotient_horner" => {
            let basis = EsymBasis35::build(p);
            let pre = EsymQuotientPrecomp::build(curve, &base, &basis);
            let out2 = decode_direct_semaev(curve, &base, target, 2);
            let out3 = pre.decode(curve, &base, target, 3);
            assert_eq!(out2.relations, gt2);
            assert_eq!(out3.relations, gt3);
            (
                out2.online_field_ops(),
                out3.online_field_ops(),
                out3.amortized_field_ops(b_size).round() as u64,
            )
        }
        "pair_table_mitm" => {
            let pre = PairTableMitm::build(curve, &base);
            let out2 = decode_direct_semaev(curve, &base, target, 2);
            let out3 = pre.decode(curve, &base, target, 3);
            assert_eq!(out2.relations, gt2);
            assert_eq!(out3.relations, gt3);
            (
                out2.online_field_ops(),
                out3.online_field_ops(),
                out3.amortized_field_ops(b_size).round() as u64,
            )
        }
        _ => panic!("unknown otto arm: {}", arm),
    };

    format!(
        "{{\"arm\":\"{}\",\"seed\":{},\"metrics\":{{\"m2_online_ops\":{},\"m3_online_ops\":{},\"m3_amortized_ops\":{},\"m3_rank\":{},\"t4_flattening_rank\":{}}}}}\n",
        arm, seed, m2_ops, m3_online_ops, m3_amortized_ops, m3_r, t4_r
    )
}
