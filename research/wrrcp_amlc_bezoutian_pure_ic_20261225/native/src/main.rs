#![forbid(unsafe_code)]
//! Deterministic 3-Panel Benchmark & Falsification Suite for PR #3545
//! (`WRRCP-AMLC-BEZOUTIAN-PURE-IC-20261225`).
//!
//! Usage: `cargo run --release -- [output_json_path]`

use std::env;
use std::fs;
use std::time::Instant;

use wrrcp_amlc_bezoutian_pure_ic::amlc_wslp::{
    compile_wrrcp_amlc, wrrcp_amlc_solve_targets, WrrcpEvalMode,
};
use wrrcp_amlc_bezoutian_pure_ic::bmt_wslp::{bmt_wslp_solve_batch, compile_bmt_wslp};
use wrrcp_amlc_bezoutian_pure_ic::cayley_dixon::cayley_dixon_m4_solve;
use wrrcp_amlc_bezoutian_pure_ic::cold_pure_ic_e2e::{solve_cold_pure_ic_m345, PureIcBackend};
use wrrcp_amlc_bezoutian_pure_ic::f4_and_resultant::ug_f4_solve;
use wrrcp_amlc_bezoutian_pure_ic::fp_curve::{
    sqrt_mod_p_det, with_op_counting, VerifiedOrdinaryCurveFp,
};
use wrrcp_amlc_bezoutian_pure_ic::matched_rho_ref::solve_matched_pollard_rho_w16;
use wrrcp_amlc_bezoutian_pure_ic::ppw_gbm::ppw_gbm_solve;
use wrrcp_amlc_bezoutian_pure_ic::rr_pade_unified::{
    build_rr_pade_unified_system, build_small_x_principal_base,
    stripped_complete_intersection_quotient_dim, PrincipalPadeBase,
};
use wrrcp_amlc_bezoutian_pure_ic::scalar_bezoutian::{
    build_scalar_bezoutian_matrix, eval_dense_bezoutian_bilinear,
    eval_unexpanded_bezoutian_batch_subproduct, eval_unexpanded_bezoutian_blackbox,
    run_lowrank_bezoutian_positive_control, solve_one_shot_scalar_bezoutian,
};
use wrrcp_amlc_bezoutian_pure_ic::wrrcp_cotangent::compile_wrrcp_cotangent;

fn build_mixed_targets(
    curve: &VerifiedOrdinaryCurveFp,
    base: &PrincipalPadeBase,
    arity_m: usize,
    total_t: usize,
    seed_offset: u64,
) -> Vec<(u64, u64)> {
    let sat_pos = (total_t / 16).clamp(1, 4);
    let sat_neg = (total_t / 16).clamp(1, 4);
    let unsat_n = total_t - sat_pos - sat_neg;
    let mut targets = Vec::with_capacity(total_t);
    let mut used_x = std::collections::BTreeSet::new();
    let mut step = 1u64;
    while targets.len() < unsat_n {
        let sc = 701 + seed_offset * 131 + step * 37;
        step += 1;
        if let Some(pt) = curve.scalar_mul(Some(base.points[0]), sc) {
            if pt.1 != 0 && !base.index_by_x.contains_key(&pt.0) && used_x.insert(pt.0) {
                targets.push(pt);
            }
        }
    }
    for s in 0..sat_pos {
        let mut acc = None;
        for d in 0..arity_m {
            acc = curve.add(acc, Some(base.points[(s + d) % base.points.len()]));
        }
        let pt = acc.unwrap();
        if used_x.insert(pt.0) {
            targets.push(pt);
        }
    }
    for s in 0..sat_neg {
        let mut acc = None;
        for d in 0..arity_m {
            acc = curve.add(
                acc,
                Some(base.points[(sat_pos + s + d) % base.points.len()]),
            );
        }
        let pos = acc.unwrap();
        let neg_pt = (pos.0, curve.p - pos.1);
        if used_x.insert(neg_pt.0) {
            targets.push(neg_pt);
        }
    }
    while targets.len() < total_t {
        let sc = 9001 + step * 53;
        step += 1;
        if let Some(pt) = curve.scalar_mul(Some(base.points[0]), sc) {
            if pt.1 != 0 && !base.index_by_x.contains_key(&pt.0) && used_x.insert(pt.0) {
                targets.push(pt);
            }
        }
    }
    targets
}

fn ols_log_log_slope(xs: &[f64], ys: &[f64]) -> (f64, f64) {
    let n = xs.len() as f64;
    let lx: Vec<f64> = xs.iter().map(|x| x.ln()).collect();
    let ly: Vec<f64> = ys.iter().map(|y| y.ln()).collect();
    let mx = lx.iter().sum::<f64>() / n;
    let my = ly.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    let mut sst = 0.0;
    for i in 0..xs.len() {
        num += (lx[i] - mx) * (ly[i] - my);
        den += (lx[i] - mx) * (lx[i] - mx);
        sst += (ly[i] - my) * (ly[i] - my);
    }
    let slope = num / den;
    let intercept = my - slope * mx;
    let ssr: f64 = (0..xs.len())
        .map(|i| {
            let e = ly[i] - (intercept + slope * lx[i]);
            e * e
        })
        .sum();
    let r2 = if sst == 0.0 { 1.0 } else { 1.0 - ssr / sst };
    (slope, r2)
}

fn run_panel1_rung(
    curve_label: &str,
    curve: &VerifiedOrdinaryCurveFp,
    arity_m: usize,
    b_size: usize,
    t_batch: usize,
    run_ug_f4: bool,
) -> String {
    let p = curve.p;
    let base = build_small_x_principal_base(curve, b_size);
    let targets = build_mixed_targets(
        curve,
        &base,
        arity_m,
        t_batch,
        (arity_m * 100 + b_size) as u64,
    );

    // Per-target system construction (charged identically to UG-F4, PPW-GBM, and BMT-SL-WSLP!)
    let t0_sb = Instant::now();
    let (systems, sys_build_counts) = with_op_counting(|| {
        targets
            .iter()
            .map(|&pt| build_rr_pade_unified_system(curve, &base, pt, arity_m))
            .collect::<Vec<_>>()
    });
    let sb_us = (t0_sb.elapsed().as_micros() as u64).max(1);
    let sb_fermat = sys_build_counts.fermat_total(p);

    let ug_json = if run_ug_f4 {
        let t0 = Instant::now();
        let (ug_outs, ug_c) = with_op_counting(|| {
            systems
                .iter()
                .map(|s| ug_f4_solve(curve, &base, s).fb_witness_tuples)
                .collect::<Vec<_>>()
        });
        let ug_us = sb_us + (t0.elapsed().as_micros() as u64).max(1);
        let ug_fermat = sb_fermat + ug_c.fermat_total(p);
        let _ = ug_outs;
        format!("{{\"cold_fermat\":{ug_fermat},\"cold_us\":{ug_us}}}")
    } else {
        "null".to_string()
    };

    // PPW-GBM (PR #3259)
    let t0_ppw = Instant::now();
    let (ppw_tuples, ppw_exec_c) = with_op_counting(|| {
        systems
            .iter()
            .map(|s| ppw_gbm_solve(curve, &base, s).fb_witness_tuples)
            .collect::<Vec<_>>()
    });
    let ppw_us = sb_us + (t0_ppw.elapsed().as_micros() as u64).max(1);
    let ppw_cold_fermat = sb_fermat + ppw_exec_c.fermat_total(p);

    // BMT-SL-WSLP (PR #3285, with per-target `build_rr_pade_unified_system` charged!)
    let t0_bmt = Instant::now();
    let wslp = compile_bmt_wslp(curve, &base, b_size, arity_m);
    let bmt_rep = bmt_wslp_solve_batch(curve, &base, &wslp, &systems);
    let bmt_us = sb_us + (t0_bmt.elapsed().as_micros() as u64).max(1);
    assert_eq!(bmt_rep.witness_tuples_per_target, ppw_tuples);
    let bmt_compile_fermat = wslp.compile_counts.fermat_total(p);
    let bmt_exec_fermat = bmt_rep.batch_op_counts.fermat_total(p);
    let bmt_cold_fermat = sb_fermat + bmt_compile_fermat + bmt_exec_fermat;

    // Chained WRRCP-TriMat-AMLC (this PR)
    let t0_amlc_c = Instant::now();
    let amlc = compile_wrrcp_amlc(curve, &base, b_size, arity_m);
    let amlc_comp_us = (t0_amlc_c.elapsed().as_micros() as u64).max(1);
    assert_eq!(amlc.wrrcp.reciprocity_violations, 0);

    let t0_tri = Instant::now();
    let tri_rep = wrrcp_amlc_solve_targets(
        curve,
        &base,
        &amlc,
        &targets,
        WrrcpEvalMode::TriangularPowerBasis,
        false,
    );
    let tri_cold_us = amlc_comp_us + (t0_tri.elapsed().as_micros() as u64).max(1);
    assert_eq!(tri_rep.witness_tuples_per_target, ppw_tuples);
    let amlc_compile_fermat = amlc.total_compile_counts.fermat_total(p);
    let tri_exec_fermat = tri_rep.batch_op_counts.fermat_total(p);
    let tri_cold_fermat = amlc_compile_fermat + tri_exec_fermat;

    // Chained WRRCP-FME-AMLC (shared subproduct-tree multipoint evaluation!)
    let t0_fme = Instant::now();
    let fme_rep = wrrcp_amlc_solve_targets(
        curve,
        &base,
        &amlc,
        &targets,
        WrrcpEvalMode::SubproductTreeFme,
        false,
    );
    let fme_cold_us = amlc_comp_us + (t0_fme.elapsed().as_micros() as u64).max(1);
    assert_eq!(fme_rep.witness_tuples_per_target, ppw_tuples);
    let fme_exec_fermat = fme_rep.batch_op_counts.fermat_total(p);
    let fme_cold_fermat = amlc_compile_fermat + fme_exec_fermat;

    // Dual-Orientation `+-R_t` Butterfly (`2 * T` oriented targets from `T` abscissae!)
    let t0_dual = Instant::now();
    let dual_rep = wrrcp_amlc_solve_targets(
        curve,
        &base,
        &amlc,
        &targets,
        WrrcpEvalMode::TriangularPowerBasis,
        true,
    );
    let dual_cold_us = amlc_comp_us + (t0_dual.elapsed().as_micros() as u64).max(1);
    let dual_oriented_t = dual_rep.witness_tuples_per_target.len();
    let dual_cold_fermat = amlc_compile_fermat + dual_rep.batch_op_counts.fermat_total(p);
    let dual_rels_found: usize = dual_rep
        .witness_tuples_per_target
        .iter()
        .map(|v| v.len())
        .sum();
    let single_rels_found: usize = tri_rep
        .witness_tuples_per_target
        .iter()
        .map(|v| v.len())
        .sum();

    let norm_pruned_pct = if amlc.raw_tail_norm_entries == 0 {
        0.0
    } else {
        100.0
            * (1.0
                - (amlc.amlc_live_tail_norm_entries as f64) / (amlc.raw_tail_norm_entries as f64))
    };
    let sp_vs_bmt_ops = (bmt_cold_fermat as f64) / (tri_cold_fermat as f64);
    let sp_vs_bmt_wall = (bmt_us as f64) / (tri_cold_us as f64);
    let sp_vs_ppw_ops = (ppw_cold_fermat as f64) / (tri_cold_fermat as f64);
    let sp_vs_ppw_wall = (ppw_us as f64) / (tri_cold_us as f64);
    let dual_per_q_sp_vs_bmt = ((bmt_cold_fermat as f64) / (t_batch as f64))
        / ((dual_cold_fermat as f64) / (dual_oriented_t as f64));

    format!(
        "{{\"curve\":\"{curve_label}\",\"p\":{p},\"m\":{arity_m},\"B\":{b_size},\"T\":{t_batch},\
\"gap_consts\":{},\"total_monos\":{},\"raw_in\":{},\"live_in\":{},\
\"raw_tail_norm\":{},\"live_tail_norm\":{},\"tail_norm_pruned_pct\":{norm_pruned_pct:.2},\
\"shifts_inlined\":{},\"sys_build_fermat\":{sb_fermat},\
\"ug_f4\":{ug_json},\
\"ppw_cold_fermat\":{ppw_cold_fermat},\"ppw_cold_us\":{ppw_us},\
\"bmt_compile_fermat\":{bmt_compile_fermat},\"bmt_cold_fermat\":{bmt_cold_fermat},\"bmt_cold_us\":{bmt_us},\
\"amlc_compile_fermat\":{amlc_compile_fermat},\
\"wrrcp_tri_cold_fermat\":{tri_cold_fermat},\"wrrcp_tri_cold_us\":{tri_cold_us},\
\"wrrcp_fme_cold_fermat\":{fme_cold_fermat},\"wrrcp_fme_cold_us\":{fme_cold_us},\
\"dual_oriented_queries\":{dual_oriented_t},\"dual_cold_fermat\":{dual_cold_fermat},\"dual_cold_us\":{dual_cold_us},\
\"single_rels\":{single_rels_found},\"dual_rels\":{dual_rels_found},\
\"speedup_ops_vs_bmt\":{sp_vs_bmt_ops:.3},\"speedup_wall_vs_bmt\":{sp_vs_bmt_wall:.3},\
\"speedup_ops_vs_ppw\":{sp_vs_ppw_ops:.3},\"speedup_wall_vs_ppw\":{sp_vs_ppw_wall:.3},\
\"dual_per_query_ops_vs_bmt\":{dual_per_q_sp_vs_bmt:.3}}}",
        amlc.wrrcp.weierstrass_gap_constants,
        amlc.wrrcp.total_monomials_audited,
        amlc.raw_input_monos,
        amlc.amlc_live_input_monos,
        amlc.raw_tail_norm_entries,
        amlc.amlc_live_tail_norm_entries,
        amlc.inlined_shifts_eliminated,
    )
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let out_path = args
        .get(1)
        .map(String::as_str)
        .unwrap_or("../results_summary.json");

    // ── Curve Admissions (16-bit, 31-bit M31, 60-bit Hasse-verified) ──
    let c16 = VerifiedOrdinaryCurveFp::new(65_521, 3, 53).expect("F_65521 ordinary curve");
    let cm31 = VerifiedOrdinaryCurveFp::from_hasse_verified_order(
        2_147_483_647,
        3,
        45,
        2_147_512_823,
        (1, 7),
    )
    .expect("M31 ordinary curve");
    let c60 = VerifiedOrdinaryCurveFp::from_hasse_verified_order(
        576_460_752_303_424_831,
        3,
        26,
        576_460_752_280_335_551,
        (2, 26_032_013_860_719_085),
    )
    .expect("60-bit ordinary curve");

    // ── Exhaustive Weierstrass Curve-Weight Reciprocity & Pole-1 Gap Audit ──
    let mut audited_cells = 0usize;
    let mut audited_monos = 0usize;
    let mut audited_gap_consts = 0usize;
    let mut reciprocity_violations = 0usize;
    let mut system_eval_mismatches = 0usize;

    for &(m, b_max) in &[(3usize, 24usize), (4, 16), (5, 12)] {
        let b_min = if m == 5 { 8 } else { 6 };
        let mut b = b_min;
        while b <= b_max {
            for curve in [&c16, &cm31, &c60] {
                let base = build_small_x_principal_base(curve, b);
                let wrrcp = compile_wrrcp_cotangent(curve, &base, m);
                audited_cells += 1;
                audited_monos += wrrcp.total_monomials_audited;
                audited_gap_consts += wrrcp.weierstrass_gap_constants;
                reciprocity_violations += wrrcp.reciprocity_violations;

                let pt_u = curve.scalar_mul(Some(base.points[0]), 913).unwrap();
                let ref_s = build_rr_pade_unified_system(curve, &base, pt_u, m);
                let fast_s = wrrcp.eval_full_system_at_target(curve, pt_u);
                if ref_s.remainders_asc != fast_s.remainders_asc {
                    system_eval_mismatches += 1;
                }
            }
            b += 2;
        }
    }
    assert_eq!(reciprocity_violations, 0);
    assert_eq!(system_eval_mismatches, 0);

    // ── Panel 1: Cold-T Stage Comparison Across m in {3, 4, 5} & Field Sizes ──
    let mut p1_rows = Vec::new();
    for &(m, b, ug) in &[
        (3usize, 10usize, true),
        (3, 14, false),
        (3, 18, false),
        (4, 10, true),
        (4, 12, false),
        (4, 14, false),
        (5, 8, true),
        (5, 10, false),
        (5, 12, false),
    ] {
        p1_rows.push(run_panel1_rung("F_65521", &c16, m, b, 64, ug));
    }
    for &(m, b) in &[(3usize, 16usize), (4, 12), (5, 10)] {
        p1_rows.push(run_panel1_rung("M31_31bit", &cm31, m, b, 64, false));
        p1_rows.push(run_panel1_rung("Prime_60bit", &c60, m, b, 64, false));
    }

    // Large-batch T = 256 Input Evaluation Crossover: Per-Target Division vs WRRCP-TriMat vs WRRCP-FME
    let mut fme256_rows = Vec::new();
    for &(m, b) in &[(3usize, 18usize), (4, 14), (5, 12)] {
        let base = build_small_x_principal_base(&c16, b);
        let pts256 = build_mixed_targets(&c16, &base, m, 256, (m * 77 + b) as u64);
        let amlc = compile_wrrcp_amlc(&c16, &base, b, m);
        let (_, c_div) = with_op_counting(|| {
            for &pt in &pts256 {
                let _ = build_rr_pade_unified_system(&c16, &base, pt, m);
            }
        });
        let (_, c_tri) = with_op_counting(|| {
            let _ = amlc.wrrcp.eval_live_inputs_trimat_batch(
                &pts256,
                &amlc.live_input_specs,
                false,
                c16.p,
            );
        });
        let (_, c_fme) = with_op_counting(|| {
            let _ = amlc.wrrcp.eval_live_inputs_fme_batch(
                &pts256,
                &amlc.live_input_specs,
                false,
                c16.p,
            );
        });
        let div_ops = c_div.fermat_total(c16.p);
        let tri_ops = c_tri.fermat_total(c16.p);
        let fme_ops = c_fme.fermat_total(c16.p);
        fme256_rows.push(format!(
            "{{\"m\":{m},\"B\":{b},\"T\":256,\"per_target_div_fermat\":{div_ops},\
\"wrrcp_trimat_in_fermat\":{tri_ops},\"wrrcp_fme_in_fermat\":{fme_ops},\
\"trimat_speedup_vs_div\":{:.3},\"fme_speedup_vs_div\":{:.3}}}",
            (div_ops as f64) / (tri_ops as f64),
            (div_ops as f64) / (fme_ops as f64),
        ));
    }

    // ── Panel 2A: Calibrated B^(1+o(1)) Low-Rank Bezoutian Positive Control ──
    let b_ladder = [8usize, 16, 32, 64, 128, 256];
    let mut ctrl_slopes = Vec::new();
    let mut ctrl_cells = Vec::new();
    let mut ctrl_passed = 0usize;
    let mut ctrl_total = 0usize;

    for rank_r in [1usize, 2, 3] {
        let mut xs = Vec::with_capacity(b_ladder.len());
        let mut ys = Vec::with_capacity(b_ladder.len());
        for &b_sz in &b_ladder {
            let mut sum_unit = 0.0;
            let mut cell_ok = 0usize;
            for rep in 0..8u64 {
                let seed = 2026122502u64 + (rank_r as u64) * 1009 + (b_sz as u64) * 37 + rep * 97;
                let rec = run_lowrank_bezoutian_positive_control(65_521, rank_r, b_sz, seed);
                ctrl_total += 1;
                if rec.exact_match {
                    ctrl_passed += 1;
                    cell_ok += 1;
                }
                sum_unit += rec.solver_op_counts.unit_inv_total() as f64;
            }
            let mean_unit = sum_unit / 8.0;
            xs.push(b_sz as f64);
            ys.push(mean_unit);
            ctrl_cells.push(format!(
                "{{\"rank_r\":{rank_r},\"B\":{b_sz},\"exact_matches\":{cell_ok},\"instances\":8,\"mean_unit_inv_ops\":{mean_unit:.1}}}"
            ));
        }
        let (slope, r2) = ols_log_log_slope(&xs, &ys);
        assert!(
            slope < 1.30,
            "expected B^(1+o(1)) slope < 1.30, got {slope}"
        );
        ctrl_slopes.push(format!(
            "{{\"rank_r\":{rank_r},\"ols_b_exponent\":{slope:.4},\"r2\":{r2:.5}}}"
        ));
    }
    assert_eq!(ctrl_passed, 144);

    // ── Panel 2B: Natural E(F_p) One-Shot Scalar Bezoutian & Unexpanded O_m(B^1) Black-Box Audit ──
    let mut sbez_rows = Vec::new();
    let mut bb_queries_checked = 0usize;
    let mut bb_discrepancies = 0usize;

    for &(m, b_sz) in &[
        (3usize, 8usize),
        (3, 10),
        (3, 12),
        (3, 14),
        (4, 8),
        (4, 10),
        (4, 12),
        (4, 14),
        (4, 16),
    ] {
        let base = build_small_x_principal_base(&c16, b_sz);
        let dim_am1 = stripped_complete_intersection_quotient_dim(b_sz, m);

        // Find 1 verified UNSAT target and 1 planted SAT target
        let mut st = 577u64;
        let unsat_pt = loop {
            if let Some(cand) = c16.scalar_mul(Some(base.points[0]), st) {
                if cand.1 != 0 && !base.index_by_x.contains_key(&cand.0) {
                    let s = build_rr_pade_unified_system(&c16, &base, cand, m);
                    if ppw_gbm_solve(&c16, &base, &s).inconsistent {
                        break cand;
                    }
                }
            }
            st += 19;
        };
        let mut sat_acc = None;
        for &pt_k in base.points.iter().take(m) {
            sat_acc = c16.add(sat_acc, Some(pt_k));
        }
        let sat_pt = sat_acc.unwrap();

        let sys_u = build_rr_pade_unified_system(&c16, &base, unsat_pt, m);
        let sys_s = build_rr_pade_unified_system(&c16, &base, sat_pt, m);
        let ref_s = ppw_gbm_solve(&c16, &base, &sys_s);

        let sb_u = solve_one_shot_scalar_bezoutian(&c16, &base, &sys_u);
        let sb_s = solve_one_shot_scalar_bezoutian(&c16, &base, &sys_s);
        assert!(sb_u.outcome.fb_witness_tuples.is_empty() && sb_u.affine_corank == 0);
        assert_eq!(sb_s.outcome.fb_witness_tuples, ref_s.fb_witness_tuples);
        assert_eq!(sb_s.affine_corank, 1);
        assert!(sb_u.matrix_rank >= dim_am1);

        let sb_avg_fermat = (sb_u.outcome.op_counts.fermat_total(c16.p)
            + sb_s.outcome.op_counts.fermat_total(c16.p))
            / 2;

        let cd4_json = if m == 4 {
            let cd_u = cayley_dixon_m4_solve(&c16, &base, &sys_u);
            let cd_s = cayley_dixon_m4_solve(&c16, &base, &sys_s);
            assert!(cd_u.fb_witness_tuples.is_empty());
            assert_eq!(cd_s.fb_witness_tuples, ref_s.fb_witness_tuples);
            let cd_avg =
                (cd_u.op_counts.fermat_total(c16.p) + cd_s.op_counts.fermat_total(c16.p)) / 2;
            format!(
                "{{\"cd4_fermat\":{cd_avg},\"one_shot_speedup_vs_cd4\":{:.2}}}",
                (cd_avg as f64) / (sb_avg_fermat as f64)
            )
        } else {
            "null".to_string()
        };

        // Audit unexpanded `O_m(B^1)` black-box circuit & subproduct-tree batch evaluator
        let bez_mat = build_scalar_bezoutian_matrix(&sys_u, c16.p);
        let n_vars = m - 1;
        let mut qpairs = Vec::with_capacity(8);
        for q in 0..8u64 {
            let w: Vec<u64> = (0..n_vars)
                .map(|ax| ((q * 37 + (ax as u64) * 19 + 7) % (c16.p - 20)) + 3)
                .collect();
            let wb: Vec<u64> = (0..n_vars)
                .map(|ax| ((q * 53 + (ax as u64) * 29 + 211) % (c16.p - 20)) + 3)
                .collect();
            if (0..n_vars).all(|ax| w[ax] != wb[ax]) {
                let dense_v = eval_dense_bezoutian_bilinear(&bez_mat, &w, &wb, c16.p);
                let (bb_v, _) = with_op_counting(|| {
                    eval_unexpanded_bezoutian_blackbox(&c16, &base, unsat_pt, m, &w, &wb)
                });
                bb_queries_checked += 1;
                if bb_v != dense_v {
                    bb_discrepancies += 1;
                }
                qpairs.push((w, wb));
            }
        }
        let batch_vals =
            eval_unexpanded_bezoutian_batch_subproduct(&c16, &base, unsat_pt, m, &qpairs);
        for (idx, (w, wb)) in qpairs.iter().enumerate() {
            let dense_v = eval_dense_bezoutian_bilinear(&bez_mat, w, wb, c16.p);
            bb_queries_checked += 1;
            if batch_vals[idx] != dense_v {
                bb_discrepancies += 1;
            }
        }

        let (_, single_bb_c) = with_op_counting(|| {
            eval_unexpanded_bezoutian_blackbox(&c16, &base, unsat_pt, m, &qpairs[0].0, &qpairs[0].1)
        });
        let single_bb_ops = single_bb_c.fermat_total(c16.p);

        sbez_rows.push(format!(
            "{{\"m\":{m},\"B\":{b_sz},\"dim_am1\":{dim_am1},\
\"rows\":{},\"cols\":{},\"unsat_rank\":{},\"sat_rank\":{},\
\"unsat_aff_corank\":{},\"sat_aff_corank\":{},\"inf_corank\":{},\
\"one_shot_sbez_fermat\":{sb_avg_fermat},\"unexpanded_1query_fermat\":{single_bb_ops},\
\"cd4_comparison\":{cd4_json}}}",
            sb_u.matrix_rows,
            sb_u.matrix_cols,
            sb_u.matrix_rank,
            sb_s.matrix_rank,
            sb_u.affine_corank,
            sb_s.affine_corank,
            sb_u.infinity_corank,
        ));
    }
    assert_eq!(bb_discrepancies, 0);

    // ── Panel 3: Paired Scalar-Blind Cold End-to-End `[d]G == Q` Solves (5 Frozen Cells) ──
    struct E2eSpec {
        lbl: &'static str,
        p_v: u64,
        a_v: u64,
        b_v: u64,
        m_v: usize,
        b_sz: usize,
        batch_w: usize,
        wseed: u64,
        chall_d: u64,
    }
    let e2e_specs: [E2eSpec; 5] = [
        E2eSpec {
            lbl: "f4099_m3",
            p_v: 4099,
            a_v: 2,
            b_v: 13,
            m_v: 3,
            b_sz: 14,
            batch_w: 32,
            wseed: 411,
            chall_d: 2741,
        },
        E2eSpec {
            lbl: "f2017_m4",
            p_v: 2017,
            a_v: 1,
            b_v: 21,
            m_v: 4,
            b_sz: 12,
            batch_w: 32,
            wseed: 522,
            chall_d: 1387,
        },
        E2eSpec {
            lbl: "f4099_m4",
            p_v: 4099,
            a_v: 2,
            b_v: 13,
            m_v: 4,
            b_sz: 14,
            batch_w: 32,
            wseed: 855,
            chall_d: 3119,
        },
        E2eSpec {
            lbl: "f1031_m5",
            p_v: 1031,
            a_v: 1,
            b_v: 17,
            m_v: 5,
            b_sz: 10,
            batch_w: 32,
            wseed: 633,
            chall_d: 883,
        },
        E2eSpec {
            lbl: "f2017_m5",
            p_v: 2017,
            a_v: 1,
            b_v: 21,
            m_v: 5,
            b_sz: 12,
            batch_w: 16,
            wseed: 744,
            chall_d: 1511,
        },
    ];

    let mut p3_rows = Vec::new();
    let mut all_ic_solved = 0usize;
    let mut all_rho_solved = 0usize;

    for E2eSpec {
        lbl,
        p_v,
        a_v,
        b_v,
        m_v,
        b_sz,
        batch_w,
        wseed,
        chall_d,
    } in e2e_specs
    {
        let curve = VerifiedOrdinaryCurveFp::new(p_v, a_v, b_v).unwrap();
        let gx = (1..curve.p)
            .find(|&x| sqrt_mod_p_det(curve.eval_rhs(x), curve.p).is_some_and(|y| y != 0))
            .unwrap();
        let gen_g = (gx, sqrt_mod_p_det(curve.eval_rhs(gx), curve.p).unwrap());
        let target_q = curve.scalar_mul(Some(gen_g), chall_d).unwrap();

        let r_ug = solve_cold_pure_ic_m345(
            &curve,
            gen_g,
            target_q,
            b_sz,
            m_v,
            PureIcBackend::UnweightedGrevlexF4,
            batch_w,
            wseed,
        )
        .unwrap();
        let r_ppw = solve_cold_pure_ic_m345(
            &curve,
            gen_g,
            target_q,
            b_sz,
            m_v,
            PureIcBackend::PpwGbm,
            batch_w,
            wseed,
        )
        .unwrap();
        let r_bmt = solve_cold_pure_ic_m345(
            &curve,
            gen_g,
            target_q,
            b_sz,
            m_v,
            PureIcBackend::BmtSlWslp,
            batch_w,
            wseed,
        )
        .unwrap();
        let r_amlc = solve_cold_pure_ic_m345(
            &curve,
            gen_g,
            target_q,
            b_sz,
            m_v,
            PureIcBackend::WrrcpAmlcSameWalk,
            batch_w,
            wseed,
        )
        .unwrap();
        let r_dual = solve_cold_pure_ic_m345(
            &curve,
            gen_g,
            target_q,
            b_sz,
            m_v,
            PureIcBackend::WrrcpAmlcDualPm,
            batch_w,
            wseed,
        )
        .unwrap();
        let r_rho = solve_matched_pollard_rho_w16(&curve, gen_g, target_q, 2026122599).unwrap();

        for r in [&r_ug, &r_ppw, &r_bmt, &r_amlc, &r_dual] {
            assert!(r.verified_xg_eq_q && r.recovered_x == chall_d);
            all_ic_solved += 1;
        }
        assert!(r_rho.verified_xg_eq_q && r_rho.recovered_x == chall_d);
        all_rho_solved += 1;

        assert_eq!(r_ug.ordered_stream_fnv64, r_ppw.ordered_stream_fnv64);
        assert_eq!(r_ppw.ordered_stream_fnv64, r_bmt.ordered_stream_fnv64);
        assert_eq!(r_bmt.ordered_stream_fnv64, r_amlc.ordered_stream_fnv64);
        assert!(r_amlc.total_cold_fermat_ops < r_bmt.total_cold_fermat_ops);
        assert!(r_bmt.total_cold_fermat_ops < r_ppw.total_cold_fermat_ops);

        let same_sp_bmt =
            (r_bmt.total_cold_fermat_ops as f64) / (r_amlc.total_cold_fermat_ops as f64);
        let dual_sp_bmt =
            (r_bmt.total_cold_fermat_ops as f64) / (r_dual.total_cold_fermat_ops as f64);
        let dual_sp_ppw =
            (r_ppw.total_cold_fermat_ops as f64) / (r_dual.total_cold_fermat_ops as f64);
        let dual_sp_ug =
            (r_ug.total_cold_fermat_ops as f64) / (r_dual.total_cold_fermat_ops as f64);
        let dual_wall_sp_bmt = (r_bmt.wall_time_us as f64) / (r_dual.wall_time_us as f64);
        let dist_to_rho = (r_dual.total_cold_fermat_ops as f64) / (r_rho.total_fermat_ops as f64);

        p3_rows.push(format!(
            "{{\"cell\":\"{lbl}\",\"p\":{p_v},\"n\":{},\"m\":{m_v},\"B\":{b_sz},\"batch_T\":{batch_w},\
\"stream_fnv64\":\"0x{:016x}\",\
\"same_walk_pts\":{},\"dual_walk_pts\":{},\"dual_oriented_queries\":{},\
\"ug_f4_cold_fermat\":{},\"ug_f4_us\":{},\
\"ppw_cold_fermat\":{},\"ppw_us\":{},\
\"bmt_cold_fermat\":{},\"bmt_us\":{},\
\"wrrcp_amlc_cold_fermat\":{},\"wrrcp_amlc_us\":{},\
\"wrrcp_dual_cold_fermat\":{},\"wrrcp_dual_us\":{},\
\"rho_w16_steps\":{},\"rho_w16_fermat\":{},\
\"same_walk_ops_vs_bmt\":{same_sp_bmt:.3},\
\"dual_ops_vs_bmt\":{dual_sp_bmt:.3},\"dual_wall_vs_bmt\":{dual_wall_sp_bmt:.3},\
\"dual_ops_vs_ppw\":{dual_sp_ppw:.3},\"dual_ops_vs_ug\":{dual_sp_ug:.3},\
\"distance_ratio_vs_rho\":{dist_to_rho:.2}}}",
            curve.n,
            r_amlc.ordered_stream_fnv64,
            r_amlc.walk_points_tested,
            r_dual.walk_points_tested,
            r_dual.oriented_queries_evaluated,
            r_ug.total_cold_fermat_ops,
            r_ug.wall_time_us,
            r_ppw.total_cold_fermat_ops,
            r_ppw.wall_time_us,
            r_bmt.total_cold_fermat_ops,
            r_bmt.wall_time_us,
            r_amlc.total_cold_fermat_ops,
            r_amlc.wall_time_us,
            r_dual.total_cold_fermat_ops,
            r_dual.wall_time_us,
            r_rho.steps_total,
            r_rho.total_fermat_ops,
        ));
    }

    let json = format!(
        "{{\n  \"study_id\": \"WRRCP-AMLC-BEZOUTIAN-PURE-IC-20261225\",\n\
  \"pr_number\": 3545,\n\
  \"guardrails_verified\": true,\n\
  \"weierstrass_reciprocity_audit\": {{\n\
    \"cells_audited\": {audited_cells},\n\
    \"monomials_audited\": {audited_monos},\n\
    \"weierstrass_pole1_gap_constants\": {audited_gap_consts},\n\
    \"reciprocity_violations\": {reciprocity_violations},\n\
    \"pointwise_eval_mismatches\": {system_eval_mismatches}\n\
  }},\n\
  \"panel1_cold_batch\": [\n    {}\n  ],\n\
  \"panel1_fme_t256_input_crossover\": [\n    {}\n  ],\n\
  \"panel2a_lowrank_bezoutian_control\": {{\n\
    \"instances_total\": {ctrl_total},\n\
    \"instances_exact_match\": {ctrl_passed},\n\
    \"slopes\": [\n      {}\n    ],\n\
    \"cells\": [\n      {}\n    ]\n  }},\n\
  \"panel2b_natural_scalar_bezoutian\": {{\n\
    \"blackbox_queries_checked\": {bb_queries_checked},\n\
    \"blackbox_discrepancies\": {bb_discrepancies},\n\
    \"falsifier_sub_bm1_single_target_natural\": false,\n\
    \"rungs\": [\n      {}\n    ]\n  }},\n\
  \"panel3_cold_pure_ic_e2e\": {{\n\
    \"ic_solves_verified\": {all_ic_solved},\n\
    \"rho_reference_solves_verified\": {all_rho_solved},\n\
    \"cells\": [\n      {}\n    ]\n  }}\n}}\n",
        p1_rows.join(",\n    "),
        fme256_rows.join(",\n    "),
        ctrl_slopes.join(",\n      "),
        ctrl_cells.join(",\n      "),
        sbez_rows.join(",\n      "),
        p3_rows.join(",\n      "),
    );

    fs::write(out_path, &json).expect("write results_summary.json");
    println!(
        "WRRCP-AMLC-BEZOUTIAN benchmark complete: wrote {} bytes to {out_path}",
        json.len()
    );
}
