//! Deterministic JSON benchmark generator (`results_summary.json`) for:
//! - Panel 1: Unified `m = 3` (`S_4`) Stripped `(2, 1)`-Weighted `PPW-GBM-3` & `BMT-SL-WSLP-3`
//!   vs `RR-Padé-S4-Res` Resultant and `UG-F4` (`B in {6..24}`, `T = 64`, `E/F_65521`).
//! - Panel 2: Higher-Arity `m = 4` (`S_5`, `B in {8..20}`, `T = 64`) & `m = 5` (`S_6`, `B in {8..14}`, `T = 32..64`)
//!   `BMT-SL-WSLP` Multi-Target Amortization vs `PPW-GBM` and `UG-F4` (`E/F_65521`).
//! - Panel 3: Cryptographic-Word-Size 60-Bit Strictly Ordinary Prime-Field Curve
//!   (`p = 576460752303424831`, `n = 576460752280335551`, `j = 74600803239266753`, `66` Fermat muls/inv,
//!   order computed offline via PARI/GP `ellcard` / SEA and verified online in `O(log n)` via Hasse uniqueness).
//! - Panel 4: Paired Cold End-to-End `[x]G == Q` Pure-IC ECDLP Solves across `m in {3, 4, 5}`
//!   comparing `UG-F4`, `PPW-GBM`, and Cold-Compiled `BMT-SL-WSLP` (`12/12` verified solves,
//!   recording full total cold ops, stream parity hashes, and wall-clock microseconds).

use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use bmt_wslp_multipoint_ic::bmt_wslp::{bmt_wslp_solve_batch, compile_bmt_wslp};
use bmt_wslp_multipoint_ic::cold_batch_pure_ic::{solve_cold_pure_ic_m345, PureIcBackend};
use bmt_wslp_multipoint_ic::f4_and_resultant::{rr_pade_s4_resultant_m3_solve, ug_f4_solve};
use bmt_wslp_multipoint_ic::fp_curve::{
    fermat_inv_muls, sqrt_mod_p_det, FieldOpCounts, VerifiedOrdinaryCurveFp,
};
use bmt_wslp_multipoint_ic::ppw_gbm::ppw_gbm_solve;
use bmt_wslp_multipoint_ic::rr_pade_unified::{
    build_rr_pade_unified_system, build_small_x_principal_base,
    stripped_complete_intersection_quotient_dim, PrincipalPadeBase, RrPadeUnifiedSystem,
};

fn build_mixed_batch(
    curve: &VerifiedOrdinaryCurveFp,
    base: &PrincipalPadeBase,
    walk_origin: (u64, u64),
    arity_m: usize,
    t_batch: usize,
    n_sat: usize,
) -> Vec<RrPadeUnifiedSystem> {
    let n_unsat = t_batch - n_sat;
    let mut targets = Vec::with_capacity(t_batch);
    let mut step = 1u64;
    while targets.len() < n_unsat {
        if let Some(pt) = curve.scalar_mul(Some(walk_origin), 700 + step * 41) {
            if pt.1 != 0 && !base.index_by_x.contains_key(&pt.0) {
                targets.push(pt);
            }
        }
        step += 1;
    }
    let span = base.points.len() + 1 - arity_m;
    for s_idx in 0..n_sat {
        let i0 = s_idx % span;
        let mut acc = None;
        for d in 0..arity_m {
            acc = curve.add(acc, Some(base.points[i0 + d]));
        }
        targets.push(acc.expect("planted SAT target"));
    }
    targets
        .into_iter()
        .map(|pt| build_rr_pade_unified_system(curve, base, pt, arity_m))
        .collect()
}

fn main() {
    let out_path = env::args()
        .nth(1)
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from("../results_summary.json"));

    let c65521 = VerifiedOrdinaryCurveFp::new(65521, 3, 53).expect("E/F_65521");
    let g60 = (2u64, 26_032_013_860_719_085u64);
    let c60 = VerifiedOrdinaryCurveFp::from_hasse_verified_order(
        576_460_752_303_424_831,
        3,
        26,
        576_460_752_280_335_551,
        g60,
    )
    .expect("60-bit Hasse-verified ordinary curve");

    let mut json_lines = Vec::new();
    json_lines.push("{".to_string());
    json_lines.push("  \"schema\": \"cryptanalysis.bmt_wslp_multipoint_ic/v2\",".to_string());
    json_lines.push(
        "  \"guardrails\": {\"pure_ic_only\": true, \"excluded_j_invariants\": [0, 1728], \"tate_non_isogenous\": true, \"mov_min_k\": 25, \"sub_sqrt_fb_gate\": 0.48, \"zero_bsgs_rho_mitm_solver_scans\": true},".to_string(),
    );
    json_lines.push(format!(
        "  \"curve_16bit\": {{\"p\": {}, \"a\": {}, \"b\": {}, \"n\": {}, \"trace\": {}, \"j_invariant\": {}, \"fermat_inv_muls\": {}}},",
        c65521.p, c65521.a, c65521.b, c65521.n, c65521.trace, c65521.j_invariant, fermat_inv_muls(c65521.p)
    ));
    json_lines.push(format!(
        "  \"curve_60bit\": {{\"p\": {}, \"a\": {}, \"b\": {}, \"n\": {}, \"trace\": {}, \"j_invariant\": {}, \"fermat_inv_muls\": {}, \"order_provenance\": \"PARI/GP ellcard (SEA) offline; O(log n) Hasse uniqueness verified online\"}},",
        c60.p, c60.a, c60.b, c60.n, c60.trace, c60.j_invariant, fermat_inv_muls(c60.p)
    ));

    // ── Panel 1: Unified m = 3 (S_4) Ladder on E/F_65521 (T = 64: 56 UNSAT + 8 SAT) ──
    println!("Running Panel 1: Unified m = 3 (S_4) Ladder on E/F_65521...");
    json_lines.push("  \"panel1_m3_unified_f65521\": [".to_string());
    let m3_bs = [6usize, 8, 10, 12, 14, 16, 20, 24];
    for (idx_b, &b_size) in m3_bs.iter().enumerate() {
        let base = build_small_x_principal_base(&c65521, b_size);
        let t_comp = Instant::now();
        let wslp = compile_bmt_wslp(&c65521, &base, b_size, 3);
        let comp_us = t_comp.elapsed().as_micros() as u64;
        let systems = build_mixed_batch(&c65521, &base, base.points[0], 3, 64, 8);

        let mut res_c = FieldOpCounts::default();
        let mut ug_c = FieldOpCounts::default();
        let mut ppw_c = FieldOpCounts::default();
        let mut ref_w = Vec::with_capacity(64);
        let t_ppw0 = Instant::now();
        for sys in &systems {
            let o_ppw = ppw_gbm_solve(&c65521, &base, sys);
            ppw_c = ppw_c.plus(o_ppw.op_counts);
            ref_w.push(o_ppw.fb_witness_tuples);
        }
        let ppw_wall_us = (t_ppw0.elapsed().as_micros() as u64).max(1);
        for (idx_s, sys) in systems.iter().enumerate() {
            let o_ug = ug_f4_solve(&c65521, &base, sys);
            ug_c = ug_c.plus(o_ug.op_counts);
            assert_eq!(o_ug.fb_witness_tuples, ref_w[idx_s]);
            if b_size <= 20 {
                let o_res = rr_pade_s4_resultant_m3_solve(&c65521, &base, sys);
                res_c = res_c.plus(o_res.op_counts);
                assert_eq!(o_res.fb_witness_tuples, ref_w[idx_s]);
            }
        }
        let t_bmt0 = Instant::now();
        let bmt = bmt_wslp_solve_batch(&c65521, &base, &wslp, &systems);
        let bmt_exec_us = (t_bmt0.elapsed().as_micros() as u64).max(1);
        assert_eq!(bmt.witness_tuples_per_target, ref_w);

        let res_u = if b_size <= 20 {
            Some(res_c.unit_inv_total() / 64)
        } else {
            None
        };
        let ug_u = ug_c.unit_inv_total() / 64;
        let ppw_u = ppw_c.unit_inv_total() / 64;
        let bmt_u = bmt.batch_op_counts.unit_inv_total() / 64;
        let bmt_cold64_u = bmt
            .batch_op_counts
            .plus(wslp.compile_counts)
            .unit_inv_total()
            / 64;
        let ppw_f256 = ppw_c.fermat_256_equiv() / 64;
        let bmt_f256 = bmt.batch_op_counts.fermat_256_equiv() / 64;
        let vs_res_str = match res_u {
            Some(ru) => format!("{:.2}", (ru as f64) / (bmt_u as f64)),
            None => "null".to_string(),
        };
        let res_u_str = match res_u {
            Some(ru) => ru.to_string(),
            None => "null".to_string(),
        };
        let comma = if idx_b + 1 == m3_bs.len() { "" } else { "," };
        println!(
            "  m=3 B={:2} | Res={} | UG={} | PPW-3={} ({}us) | BMT-3={} cold64={} ({}us+{}us) | vs Res={}x | vs PPW={:.2}x (cold64 {:.2}x)",
            b_size, res_u_str, ug_u, ppw_u, ppw_wall_us, bmt_u, bmt_cold64_u, bmt_exec_us, comp_us,
            vs_res_str, (ppw_u as f64) / (bmt_u as f64), (ppw_u as f64) / (bmt_cold64_u as f64)
        );
        json_lines.push(format!(
            "    {{\"B\": {}, \"m3_stripped_quot_dim\": {}, \"probe_spolys\": {}, \"kept_spolys\": {}, \"probe_pivs\": {}, \"kept_shifts\": {}, \"rr_pade_s4_res_ops\": {}, \"ug_f4_ops\": {}, \"ppw_gbm_ops\": {}, \"bmt_wslp_amort_ops\": {}, \"bmt_wslp_cold64_ops\": {}, \"ppw_f256_ops\": {}, \"bmt_f256_ops\": {}, \"batch_invs_64\": {}, \"ppw_invs_64\": {}, \"ppw_batch_wall_us\": {}, \"bmt_exec_wall_us\": {}, \"bmt_compile_wall_us\": {}, \"fast_unsat\": {}, \"fast_sat\": {}, \"fallbacks\": {}, \"speedup_vs_s4_res\": {}, \"speedup_vs_ug\": {:.2}, \"speedup_vs_ppw_unit\": {:.2}, \"speedup_vs_ppw_cold64\": {:.2}, \"speedup_vs_ppw_f256\": {:.2}}}{}",
            b_size,
            stripped_complete_intersection_quotient_dim(b_size, 3),
            wslp.total_probe_spolys,
            wslp.kept_spolys,
            wslp.total_probe_pivs,
            wslp.kept_shifts,
            res_u_str,
            ug_u,
            ppw_u,
            bmt_u,
            bmt_cold64_u,
            ppw_f256,
            bmt_f256,
            bmt.batch_op_counts.invs,
            ppw_c.invs,
            ppw_wall_us,
            bmt_exec_us,
            comp_us,
            bmt.fast_unsat_count,
            bmt.fast_sat_count,
            bmt.fallback_count,
            vs_res_str,
            (ug_u as f64) / (bmt_u as f64),
            (ppw_u as f64) / (bmt_u as f64),
            (ppw_u as f64) / (bmt_cold64_u as f64),
            (ppw_f256 as f64) / (bmt_f256 as f64),
            comma
        ));
    }
    json_lines.push("  ],".to_string());

    // ── Panel 2: Higher-Arity m = 4 (S_5) & m = 5 (S_6) on E/F_65521 ──
    println!("Running Panel 2: Higher-Arity m in {{4, 5}} on E/F_65521...");
    json_lines.push("  \"panel2_m4_m5_f65521\": [".to_string());
    let m45_cells = [
        (4usize, 8usize, 64usize, 8usize),
        (4, 10, 64, 8),
        (4, 12, 64, 8),
        (4, 14, 64, 8),
        (4, 16, 64, 8),
        (4, 20, 64, 8),
        (5, 8, 64, 8),
        (5, 10, 64, 8),
        (5, 12, 32, 4),
        (5, 14, 32, 4),
    ];
    for (idx_c, &(arity_m, b_size, t_batch, n_sat)) in m45_cells.iter().enumerate() {
        let base = build_small_x_principal_base(&c65521, b_size);
        let t_comp = Instant::now();
        let wslp = compile_bmt_wslp(&c65521, &base, b_size, arity_m);
        let comp_us = t_comp.elapsed().as_micros() as u64;
        let systems = build_mixed_batch(&c65521, &base, base.points[0], arity_m, t_batch, n_sat);

        let do_ug = !(arity_m == 4 && b_size == 20);
        let mut ug_c = FieldOpCounts::default();
        let mut ppw_c = FieldOpCounts::default();
        let mut ref_w = Vec::with_capacity(t_batch);
        let t_ppw0 = Instant::now();
        for sys in &systems {
            let o_ppw = ppw_gbm_solve(&c65521, &base, sys);
            ppw_c = ppw_c.plus(o_ppw.op_counts);
            ref_w.push(o_ppw.fb_witness_tuples);
        }
        let ppw_wall_us = (t_ppw0.elapsed().as_micros() as u64).max(1);
        if do_ug {
            for (idx_s, sys) in systems.iter().enumerate() {
                let o_ug = ug_f4_solve(&c65521, &base, sys);
                ug_c = ug_c.plus(o_ug.op_counts);
                assert_eq!(o_ug.fb_witness_tuples, ref_w[idx_s]);
            }
        }
        let t_bmt0 = Instant::now();
        let bmt = bmt_wslp_solve_batch(&c65521, &base, &wslp, &systems);
        let bmt_exec_us = (t_bmt0.elapsed().as_micros() as u64).max(1);
        assert_eq!(bmt.witness_tuples_per_target, ref_w);

        let tb = t_batch as u64;
        let ppw_u = ppw_c.unit_inv_total() / tb;
        let bmt_u = bmt.batch_op_counts.unit_inv_total() / tb;
        let bmt_cold_u = bmt
            .batch_op_counts
            .plus(wslp.compile_counts)
            .unit_inv_total()
            / tb;
        let ppw_f256 = ppw_c.fermat_256_equiv() / tb;
        let bmt_f256 = bmt.batch_op_counts.fermat_256_equiv() / tb;
        let (ug_str, vs_ug_str) = if do_ug {
            let u = ug_c.unit_inv_total() / tb;
            (u.to_string(), format!("{:.2}", (u as f64) / (bmt_u as f64)))
        } else {
            ("null".to_string(), "null".to_string())
        };
        let comma = if idx_c + 1 == m45_cells.len() {
            ""
        } else {
            ","
        };
        println!(
            "  m={} B={:2} | UG={} | PPW={} ({}us) | BMT={} coldT={} ({}us+{}us) | vs PPW={:.2}x (coldT {:.2}x) | fb={}",
            arity_m, b_size, ug_str, ppw_u, ppw_wall_us, bmt_u, bmt_cold_u, bmt_exec_us, comp_us,
            (ppw_u as f64) / (bmt_u as f64), (ppw_u as f64) / (bmt_cold_u as f64), bmt.fallback_count
        );
        json_lines.push(format!(
            "    {{\"arity_m\": {}, \"B\": {}, \"batch_T\": {}, \"probe_spolys\": {}, \"kept_spolys\": {}, \"probe_pivs\": {}, \"kept_shifts\": {}, \"ug_f4_ops\": {}, \"ppw_gbm_ops\": {}, \"bmt_wslp_amort_ops\": {}, \"bmt_wslp_coldT_ops\": {}, \"ppw_f256_ops\": {}, \"bmt_f256_ops\": {}, \"batch_invs\": {}, \"ppw_invs\": {}, \"ppw_batch_wall_us\": {}, \"bmt_exec_wall_us\": {}, \"bmt_compile_wall_us\": {}, \"fast_unsat\": {}, \"fast_sat\": {}, \"fallbacks\": {}, \"speedup_vs_ug\": {}, \"speedup_vs_ppw_unit\": {:.2}, \"speedup_vs_ppw_coldT\": {:.2}, \"speedup_vs_ppw_f256\": {:.2}}}{}",
            arity_m,
            b_size,
            t_batch,
            wslp.total_probe_spolys,
            wslp.kept_spolys,
            wslp.total_probe_pivs,
            wslp.kept_shifts,
            ug_str,
            ppw_u,
            bmt_u,
            bmt_cold_u,
            ppw_f256,
            bmt_f256,
            bmt.batch_op_counts.invs,
            ppw_c.invs,
            ppw_wall_us,
            bmt_exec_us,
            comp_us,
            bmt.fast_unsat_count,
            bmt.fast_sat_count,
            bmt.fallback_count,
            vs_ug_str,
            (ppw_u as f64) / (bmt_u as f64),
            (ppw_u as f64) / (bmt_cold_u as f64),
            (ppw_f256 as f64) / (bmt_f256 as f64),
            comma
        ));
    }
    json_lines.push("  ],".to_string());

    // ── Panel 3: 60-Bit Strictly Ordinary Prime-Field Curve (`p = 576460752303424831`) ──
    println!("Running Panel 3: 60-Bit Verified Ordinary Curve Benchmark...");
    json_lines.push("  \"panel3_60bit_ordinary_curve\": [".to_string());
    let p60_cells = [
        (3usize, 10usize),
        (3, 14),
        (3, 20),
        (4, 10),
        (4, 12),
        (4, 14),
        (5, 8),
        (5, 10),
        (5, 12),
    ];
    for (idx_p, &(arity_m, b_size)) in p60_cells.iter().enumerate() {
        let base = build_small_x_principal_base(&c60, b_size);
        let t_comp = Instant::now();
        let wslp = compile_bmt_wslp(&c60, &base, b_size, arity_m);
        let comp_us = t_comp.elapsed().as_micros() as u64;
        let t_batch = if arity_m == 5 && b_size == 12 { 32 } else { 64 };
        let n_sat = if t_batch == 64 { 4 } else { 2 };
        let systems = build_mixed_batch(&c60, &base, g60, arity_m, t_batch, n_sat);

        let mut ug_c = FieldOpCounts::default();
        let mut ppw_c = FieldOpCounts::default();
        let mut ref_w = Vec::with_capacity(t_batch);
        let t_ppw0 = Instant::now();
        for sys in &systems {
            let o_ppw = ppw_gbm_solve(&c60, &base, sys);
            ppw_c = ppw_c.plus(o_ppw.op_counts);
            ref_w.push(o_ppw.fb_witness_tuples);
        }
        let ppw_wall_us = (t_ppw0.elapsed().as_micros() as u64).max(1);
        for (idx_s, sys) in systems.iter().enumerate() {
            let o_ug = ug_f4_solve(&c60, &base, sys);
            ug_c = ug_c.plus(o_ug.op_counts);
            assert_eq!(o_ug.fb_witness_tuples, ref_w[idx_s]);
        }
        let t_bmt0 = Instant::now();
        let bmt = bmt_wslp_solve_batch(&c60, &base, &wslp, &systems);
        let bmt_exec_us = (t_bmt0.elapsed().as_micros() as u64).max(1);
        assert_eq!(bmt.witness_tuples_per_target, ref_w);

        let tb = t_batch as u64;
        let ug_fermat = ug_c.fermat_total(c60.p) / tb;
        let ppw_fermat = ppw_c.fermat_total(c60.p) / tb;
        let bmt_fermat = bmt.batch_op_counts.fermat_total(c60.p) / tb;
        let bmt_cold_fermat = bmt
            .batch_op_counts
            .plus(wslp.compile_counts)
            .fermat_total(c60.p)
            / tb;
        let ppw_u = ppw_c.unit_inv_total() / tb;
        let bmt_u = bmt.batch_op_counts.unit_inv_total() / tb;
        let comma = if idx_p + 1 == p60_cells.len() {
            ""
        } else {
            ","
        };
        println!(
            "  60-bit m={} B={:2} | UG_f={} | PPW_f={} ({}us) | BMT_f={} coldT={} ({}us+{}us, invs {}/{})",
            arity_m, b_size, ug_fermat, ppw_fermat, ppw_wall_us, bmt_fermat, bmt_cold_fermat,
            bmt_exec_us, comp_us, bmt.batch_op_counts.invs, ppw_c.invs
        );
        json_lines.push(format!(
            "    {{\"arity_m\": {}, \"B\": {}, \"batch_T\": {}, \"ug_fermat_ops\": {}, \"ppw_fermat_ops\": {}, \"bmt_fermat_ops\": {}, \"bmt_coldT_fermat_ops\": {}, \"ppw_unit_ops\": {}, \"bmt_unit_ops\": {}, \"ppw_invs\": {}, \"bmt_invs\": {}, \"inv_compression_ratio\": {:.2}, \"ppw_batch_wall_us\": {}, \"bmt_exec_wall_us\": {}, \"bmt_compile_wall_us\": {}, \"fallbacks\": {}, \"fermat_speedup_vs_ppw\": {:.2}, \"coldT_fermat_speedup_vs_ppw\": {:.2}, \"fermat_speedup_vs_ug\": {:.2}}}{}",
            arity_m,
            b_size,
            t_batch,
            ug_fermat,
            ppw_fermat,
            bmt_fermat,
            bmt_cold_fermat,
            ppw_u,
            bmt_u,
            ppw_c.invs,
            bmt.batch_op_counts.invs,
            (ppw_c.invs as f64) / (bmt.batch_op_counts.invs.max(1) as f64),
            ppw_wall_us,
            bmt_exec_us,
            comp_us,
            bmt.fallback_count,
            (ppw_fermat as f64) / (bmt_fermat as f64),
            (ppw_fermat as f64) / (bmt_cold_fermat as f64),
            (ug_fermat as f64) / (bmt_fermat as f64),
            comma
        ));
    }
    json_lines.push("  ],".to_string());

    // ── Panel 4: Paired Cold End-to-End `[x]G == Q` Pure-IC ECDLP Solves (`12/12` Verified) ──
    println!("Running Panel 4: Paired Cold End-to-End [x]G == Q Solves across m in {{3, 4, 5}}...");
    json_lines.push("  \"panel4_cold_end_to_end_solves\": [".to_string());
    let c1031 = VerifiedOrdinaryCurveFp::new(1031, 1, 17).unwrap();
    let c2017 = VerifiedOrdinaryCurveFp::new(2017, 1, 21).unwrap();
    let c4099 = (1..200u64)
        .find_map(|b_try| VerifiedOrdinaryCurveFp::new(4099, 2, b_try).ok())
        .expect("verified prime-order ordinary curve over F_4099");

    let first_gen = |c: &VerifiedOrdinaryCurveFp| -> (u64, u64) {
        let x = (1..c.p)
            .find(|&x| sqrt_mod_p_det(c.eval_rhs(x), c.p).is_some_and(|y| y != 0))
            .unwrap();
        (x, sqrt_mod_p_det(c.eval_rhs(x), c.p).unwrap())
    };
    let g1031 = first_gen(&c1031);
    let g2017 = first_gen(&c2017);
    let g4099 = first_gen(&c4099);

    let e2e_cases = [
        (&c4099, g4099, 3usize, 14usize, 32usize, 2741u64, 411u64),
        (&c2017, g2017, 4, 12, 32, 1387, 522),
        (&c1031, g1031, 5, 10, 32, 883, 633),
        (&c2017, g2017, 5, 12, 16, 1511, 744),
    ];

    for (idx_e, &(curve_ref, gen_pt, arity_m, b_size, batch_w, secret_x, seed)) in
        e2e_cases.iter().enumerate()
    {
        let target_q = curve_ref.scalar_mul(Some(gen_pt), secret_x).unwrap();
        let r_ug = solve_cold_pure_ic_m345(
            curve_ref,
            gen_pt,
            target_q,
            b_size,
            arity_m,
            PureIcBackend::UnweightedGrevlexF4,
            batch_w,
            seed,
        )
        .expect("UG-F4 cold solve");
        let r_ppw = solve_cold_pure_ic_m345(
            curve_ref,
            gen_pt,
            target_q,
            b_size,
            arity_m,
            PureIcBackend::PpwGbm,
            batch_w,
            seed,
        )
        .expect("PPW-GBM cold solve");
        let r_bmt = solve_cold_pure_ic_m345(
            curve_ref,
            gen_pt,
            target_q,
            b_size,
            arity_m,
            PureIcBackend::BmtSlWslp,
            batch_w,
            seed,
        )
        .expect("BMT-SL-WSLP cold solve");

        assert!(r_ug.verified_xg_eq_q && r_ug.recovered_x == secret_x);
        assert!(r_ppw.verified_xg_eq_q && r_ppw.recovered_x == secret_x);
        assert!(r_bmt.verified_xg_eq_q && r_bmt.recovered_x == secret_x);
        assert_eq!(r_ug.ordered_stream_fnv64, r_ppw.ordered_stream_fnv64);
        assert_eq!(r_ppw.ordered_stream_fnv64, r_bmt.ordered_stream_fnv64);

        let comma = if idx_e + 1 == e2e_cases.len() {
            ""
        } else {
            ","
        };
        println!(
            "  E2E m={} E(y^2=x^3+{}x+{})/F_{} B={} | tr={} rels={} | TotalCold UG={} PPW={} ({}us) BMT={} ({}us) | total vs PPW={:.2}x (f256 {:.2}x) | x={}",
            arity_m, curve_ref.a, curve_ref.b, curve_ref.p, b_size,
            r_bmt.trials, r_bmt.relations_collected,
            r_ug.total_cold_fermat_ops, r_ppw.total_cold_fermat_ops, r_ppw.wall_time_us,
            r_bmt.total_cold_fermat_ops, r_bmt.wall_time_us,
            (r_ppw.total_cold_fermat_ops as f64) / (r_bmt.total_cold_fermat_ops as f64),
            (r_ppw.total_cold_f256_equiv_ops as f64) / (r_bmt.total_cold_f256_equiv_ops as f64),
            r_bmt.recovered_x
        );
        json_lines.push(format!(
            "    {{\"arity_m\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"n\": {}, \"j\": {}, \"B\": {}, \"batch_T\": {}, \"trials\": {}, \"relations\": {}, \"stream_fnv64\": \"0x{:016x}\", \"ug_total_cold_fermat_ops\": {}, \"ppw_total_cold_fermat_ops\": {}, \"bmt_total_cold_fermat_ops\": {}, \"ug_decomp_fermat_ops\": {}, \"ppw_decomp_fermat_ops\": {}, \"bmt_decomp_fermat_ops\": {}, \"ppw_total_cold_f256_ops\": {}, \"bmt_total_cold_f256_ops\": {}, \"ug_la_zn_ops\": {}, \"ppw_la_zn_ops\": {}, \"bmt_la_zn_ops\": {}, \"ug_wall_us\": {}, \"ppw_wall_us\": {}, \"bmt_wall_us\": {}, \"total_cold_fermat_speedup_vs_ppw\": {:.2}, \"total_cold_f256_speedup_vs_ppw\": {:.2}, \"total_cold_fermat_speedup_vs_ug\": {:.2}, \"wall_speedup_vs_ppw\": {:.2}, \"recovered_x\": {}, \"verified_xg_eq_q\": true}}{}",
            arity_m,
            curve_ref.p,
            curve_ref.a,
            curve_ref.b,
            curve_ref.n,
            curve_ref.j_invariant,
            b_size,
            batch_w,
            r_bmt.trials,
            r_bmt.relations_collected,
            r_bmt.ordered_stream_fnv64,
            r_ug.total_cold_fermat_ops,
            r_ppw.total_cold_fermat_ops,
            r_bmt.total_cold_fermat_ops,
            r_ug.decomp_fermat_ops,
            r_ppw.decomp_fermat_ops,
            r_bmt.decomp_fermat_ops,
            r_ppw.total_cold_f256_equiv_ops,
            r_bmt.total_cold_f256_equiv_ops,
            r_ug.linear_algebra_zn_ops,
            r_ppw.linear_algebra_zn_ops,
            r_bmt.linear_algebra_zn_ops,
            r_ug.wall_time_us,
            r_ppw.wall_time_us,
            r_bmt.wall_time_us,
            (r_ppw.total_cold_fermat_ops as f64) / (r_bmt.total_cold_fermat_ops as f64),
            (r_ppw.total_cold_f256_equiv_ops as f64) / (r_bmt.total_cold_f256_equiv_ops as f64),
            (r_ug.total_cold_fermat_ops as f64) / (r_bmt.total_cold_fermat_ops as f64),
            (r_ppw.wall_time_us as f64) / (r_bmt.wall_time_us as f64),
            r_bmt.recovered_x,
            comma
        ));
    }
    json_lines.push("  ]".to_string());
    json_lines.push("}".to_string());

    let content = json_lines.join("\n") + "\n";
    fs::write(&out_path, content).expect("write results_summary.json");
    println!("Wrote {}", out_path.display());
}
