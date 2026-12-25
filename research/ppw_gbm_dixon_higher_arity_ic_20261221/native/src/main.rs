//! Deterministic benchmark runner for `PPW-GBM` and `(3, 2, 1)`-Weighted
//! Cayley-Dixon Higher-Arity (`m in {4, 5}`) Pure Index Calculus.
//!
//! Writes `<study>/results_summary.json` (`< 25 KiB`) including wall-clock timings,
//! M31 (`p = 2147483647`) Hasse O(log n) admission verification, and complete cold
//! op accounting + query-stream parity digests.

use std::collections::BTreeSet;
use std::env;
use std::fmt::Write as _;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use ppw_gbm_dixon_higher_arity_ic::fp_curve::{
    fermat_inv_muls, sqrt_mod_p_det, CertifiedOrdinaryCurveFp,
};
use ppw_gbm_dixon_higher_arity_ic::pure_ic_ecdlp::{
    solve_cold_higher_arity_pure_ic, PureIcBackend,
};
use ppw_gbm_dixon_higher_arity_ic::rr_pade_system::{
    audit_m4_monic_anchors, build_rr_pade_higher_system, build_small_x_principal_base,
};
use ppw_gbm_dixon_higher_arity_ic::solvers::{
    cayley_dixon_m4_solve, ppw_gbm_solve, ug_f4_solve, wp_f4_solve,
};

fn pick_unsat_target(
    curve: &CertifiedOrdinaryCurveFp,
    fb_xs: &BTreeSet<u64>,
    avoid_pt: (u64, u64),
    start_x: u64,
) -> (u64, u64) {
    for x in start_x..curve.p {
        if fb_xs.contains(&x) || x == avoid_pt.0 {
            continue;
        }
        if let Some(y) = sqrt_mod_p_det(curve.eval_rhs(x), curve.p) {
            if y != 0 {
                return (x, y);
            }
        }
    }
    panic!("no UNSAT candidate point found");
}

fn main() {
    let out_path = env::args()
        .nth(1)
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from("../results_summary.json"));

    let c7681 = CertifiedOrdinaryCurveFp::new(7681, 1, 6).expect("E/F_7681");
    let c1031 = CertifiedOrdinaryCurveFp::new(1031, 1, 17).expect("E/F_1031");
    let c2017 = CertifiedOrdinaryCurveFp::new(2017, 1, 21).expect("E/F_2017");
    let cm31 = CertifiedOrdinaryCurveFp::from_hasse_verified_order(
        2_147_483_647,
        3,
        45,
        2_147_512_823,
        (1, 7),
    )
    .expect("M31 Hasse-verified ordinary curve");

    let mut json = String::with_capacity(20_480);
    let _ = writeln!(json, "{{");
    let _ = writeln!(
        json,
        "  \"schema\": \"cryptanalysis.ppw_gbm_dixon_higher_arity_ic/v2\","
    );
    let _ = writeln!(
        json,
        "  \"guardrails\": {{\"pure_ic_only\": true, \"excluded_j_invariants\": [0, 1728], \"tate_non_isogenous\": true, \"mov_min_k\": 25, \"sub_sqrt_fb_gate\": 0.48, \"zero_bsgs_rho_mitm_solver_scans\": true, \"per_query_fresh_piv_cache\": true}},"
    );
    let _ = writeln!(
        json,
        "  \"primary_curve\": {{\"p\": {}, \"a\": {}, \"b\": {}, \"n\": {}, \"trace\": {}, \"j_invariant\": {}, \"fermat_inv_muls\": {}}},\n  \"m31_verified_curve\": {{\"p\": {}, \"a\": {}, \"b\": {}, \"n\": {}, \"trace\": {}, \"j_invariant\": {}, \"fermat_inv_muls\": {}, \"order_provenance\": \"PARI/GP ellcard offline; O(log n) Hasse uniqueness verified online\"}},\n  \"panel1_m4_ladder_f7681\": [",
        c7681.p,
        c7681.a,
        c7681.b,
        c7681.n,
        c7681.trace,
        c7681.j_invariant,
        fermat_inv_muls(c7681.p),
        cm31.p,
        cm31.a,
        cm31.b,
        cm31.n,
        cm31.trace,
        cm31.j_invariant,
        fermat_inv_muls(cm31.p),
    );

    let m4_bs = [6usize, 8, 10, 12, 14, 16, 20];
    for (b_idx, &b_size) in m4_bs.iter().enumerate() {
        let base = build_small_x_principal_base(&c7681, b_size);
        let fb_xs: BTreeSet<u64> = base.points.iter().map(|&(x, _)| x).collect();
        let mut sat_acc = None;
        for idx in 0..4 {
            sat_acc = c7681.add(sat_acc, Some(base.points[idx]));
        }
        let sat_r = sat_acc.expect("planted m=4 SAT point");
        let mut unsat_r = pick_unsat_target(&c7681, &fb_xs, sat_r, 250);
        loop {
            let sys_chk = build_rr_pade_higher_system(&c7681, &base, unsat_r, 4);
            let out_chk = ppw_gbm_solve(&c7681, &base, &sys_chk);
            if out_chk.fb_witness_tuples.is_empty() {
                break;
            }
            unsat_r = pick_unsat_target(&c7681, &fb_xs, sat_r, unsat_r.0 + 1);
        }

        let sys_u = build_rr_pade_higher_system(&c7681, &base, unsat_r, 4);
        let sys_s = build_rr_pade_higher_system(&c7681, &base, sat_r, 4);
        let anchor = audit_m4_monic_anchors(&sys_s, b_size);

        let t0 = Instant::now();
        let ug_u = ug_f4_solve(&c7681, &base, &sys_u);
        let ug_u_us = (t0.elapsed().as_micros() as u64).max(1);
        let t1 = Instant::now();
        let ug_s = ug_f4_solve(&c7681, &base, &sys_s);
        let ug_s_us = (t1.elapsed().as_micros() as u64).max(1);
        let wp_u = wp_f4_solve(&c7681, &base, &sys_u);
        let wp_s = wp_f4_solve(&c7681, &base, &sys_s);
        let t2 = Instant::now();
        let ppw_u = ppw_gbm_solve(&c7681, &base, &sys_u);
        let ppw_u_us = (t2.elapsed().as_micros() as u64).max(1);
        let t3 = Instant::now();
        let ppw_s = ppw_gbm_solve(&c7681, &base, &sys_s);
        let ppw_s_us = (t3.elapsed().as_micros() as u64).max(1);

        assert!(ug_u.fb_witness_tuples.is_empty() && ppw_u.fb_witness_tuples.is_empty());
        assert_eq!(ug_s.fb_witness_tuples, ppw_s.fb_witness_tuples);
        assert!(ppw_s.fb_witness_tuples.contains(&vec![0, 1, 2, 3]));

        let (dix_deg, dix_rk, dix_u_ops, dix_s_ops, dix_u_ferm, dix_s_ferm) = if b_size <= 16 {
            let dx_u = cayley_dixon_m4_solve(&c7681, &base, &sys_u);
            let dx_s = cayley_dixon_m4_solve(&c7681, &base, &sys_s);
            assert!(dx_u.fb_witness_tuples.is_empty());
            assert_eq!(dx_s.fb_witness_tuples, ppw_s.fb_witness_tuples);
            (
                format!("{}", dx_s.max_degree_metric),
                format!("{}", dx_s.max_cols_or_pivots),
                format!("{}", dx_u.op_counts.unit_inv_total()),
                format!("{}", dx_s.op_counts.unit_inv_total()),
                format!("{}", dx_u.op_counts.fermat_total(c7681.p)),
                format!("{}", dx_s.op_counts.fermat_total(c7681.p)),
            )
        } else {
            (
                "null".into(),
                "null".into(),
                "null".into(),
                "null".into(),
                "null".into(),
                "null".into(),
            )
        };

        let sp_u = ug_u.op_counts.unit_inv_total() as f64 / ppw_u.op_counts.unit_inv_total() as f64;
        let sp_s = ug_s.op_counts.unit_inv_total() as f64 / ppw_s.op_counts.unit_inv_total() as f64;
        let sp_u_f = ug_u.op_counts.fermat_total(c7681.p) as f64
            / ppw_u.op_counts.fermat_total(c7681.p) as f64;
        let sp_s_f = ug_s.op_counts.fermat_total(c7681.p) as f64
            / ppw_s.op_counts.fermat_total(c7681.p) as f64;
        let comma = if b_idx + 1 == m4_bs.len() { "" } else { "," };
        let _ = writeln!(
            json,
            "    {{\"B\": {b_size}, \"wdegs\": [{}, {}, {}, {}], \"u1_anchor\": \"{}^{}\", \"bezout_c_bm2_3\": {}, \"ug_f4_d_reg\": {}, \"ug_f4_cols_unsat\": {}, \"ug_f4_cols_sat\": {}, \"ug_f4_ops_unsat\": {}, \"ug_f4_ops_sat\": {}, \"ug_f4_fermat_unsat\": {}, \"ug_f4_fermat_sat\": {}, \"ug_wall_us_unsat\": {ug_u_us}, \"ug_wall_us_sat\": {ug_s_us}, \"wp_f4_w_max\": {}, \"wp_f4_cols\": {}, \"wp_f4_ops_unsat\": {}, \"wp_f4_ops_sat\": {}, \"dixon_minor_rk\": {dix_rk}, \"dixon_actual_det_deg\": {dix_deg}, \"dixon_ops_unsat\": {dix_u_ops}, \"dixon_ops_sat\": {dix_s_ops}, \"dixon_fermat_unsat\": {dix_u_ferm}, \"dixon_fermat_sat\": {dix_s_ferm}, \"ppw_gbm_w_max_unsat\": {}, \"ppw_gbm_w_max_sat\": {}, \"ppw_gbm_pivs_unsat\": {}, \"ppw_gbm_pivs_sat\": {}, \"ppw_gbm_spolys_unsat\": {}, \"ppw_gbm_spolys_sat\": {}, \"ppw_gbm_ops_unsat\": {}, \"ppw_gbm_ops_sat\": {}, \"ppw_gbm_fermat_unsat\": {}, \"ppw_gbm_fermat_sat\": {}, \"ppw_wall_us_unsat\": {ppw_u_us}, \"ppw_wall_us_sat\": {ppw_s_us}, \"ppw_speedup_vs_ug_unsat\": {sp_u:.2}, \"ppw_speedup_vs_ug_sat\": {sp_s:.2}, \"ppw_fermat_speedup_unsat\": {sp_u_f:.2}, \"ppw_fermat_speedup_sat\": {sp_s_f:.2}}}{comma}",
            anchor.wdegs_r0t_r1_r2_r3[0],
            anchor.wdegs_r0t_r1_r2_r3[1],
            anchor.wdegs_r0t_r1_r2_r3[2],
            anchor.wdegs_r0t_r1_r2_r3[3],
            anchor.u1_anchor_eq,
            anchor.u1_anchor_exp,
            anchor.theoretical_bezout_quotient_dim,
            ug_u.max_degree_metric,
            ug_u.max_cols_or_pivots,
            ug_s.max_cols_or_pivots,
            ug_u.op_counts.unit_inv_total(),
            ug_s.op_counts.unit_inv_total(),
            ug_u.op_counts.fermat_total(c7681.p),
            ug_s.op_counts.fermat_total(c7681.p),
            wp_u.max_degree_metric,
            wp_s.max_cols_or_pivots,
            wp_u.op_counts.unit_inv_total(),
            wp_s.op_counts.unit_inv_total(),
            ppw_u.max_degree_metric,
            ppw_s.max_degree_metric,
            ppw_u.max_cols_or_pivots,
            ppw_s.max_cols_or_pivots,
            ppw_u.steps_or_nodes,
            ppw_s.steps_or_nodes,
            ppw_u.op_counts.unit_inv_total(),
            ppw_s.op_counts.unit_inv_total(),
            ppw_u.op_counts.fermat_total(c7681.p),
            ppw_s.op_counts.fermat_total(c7681.p),
        );
    }
    let _ = writeln!(json, "  ],\n  \"panel2_m5_ladder_f7681\": [");

    let m5_bs = [8usize, 10, 12, 14];
    for (b_idx, &b_size) in m5_bs.iter().enumerate() {
        let base = build_small_x_principal_base(&c7681, b_size);
        let fb_xs: BTreeSet<u64> = base.points.iter().map(|&(x, _)| x).collect();
        let mut sat_acc = None;
        for idx in 0..5 {
            sat_acc = c7681.add(sat_acc, Some(base.points[idx]));
        }
        let sat_r = sat_acc.expect("planted m=5 SAT point");
        let mut unsat_r = pick_unsat_target(&c7681, &fb_xs, sat_r, 300);
        loop {
            let sys_chk = build_rr_pade_higher_system(&c7681, &base, unsat_r, 5);
            let out_chk = ppw_gbm_solve(&c7681, &base, &sys_chk);
            if out_chk.fb_witness_tuples.is_empty() {
                break;
            }
            unsat_r = pick_unsat_target(&c7681, &fb_xs, sat_r, unsat_r.0 + 1);
        }

        let sys_u = build_rr_pade_higher_system(&c7681, &base, unsat_r, 5);
        let sys_s = build_rr_pade_higher_system(&c7681, &base, sat_r, 5);

        let t0 = Instant::now();
        let ug_u = ug_f4_solve(&c7681, &base, &sys_u);
        let ug_u_us = (t0.elapsed().as_micros() as u64).max(1);
        let t1 = Instant::now();
        let ug_s = ug_f4_solve(&c7681, &base, &sys_s);
        let ug_s_us = (t1.elapsed().as_micros() as u64).max(1);
        let wp_u = wp_f4_solve(&c7681, &base, &sys_u);
        let wp_s = wp_f4_solve(&c7681, &base, &sys_s);
        let t2 = Instant::now();
        let ppw_u = ppw_gbm_solve(&c7681, &base, &sys_u);
        let ppw_u_us = (t2.elapsed().as_micros() as u64).max(1);
        let t3 = Instant::now();
        let ppw_s = ppw_gbm_solve(&c7681, &base, &sys_s);
        let ppw_s_us = (t3.elapsed().as_micros() as u64).max(1);

        assert!(ug_u.fb_witness_tuples.is_empty() && ppw_u.fb_witness_tuples.is_empty());
        assert_eq!(ug_s.fb_witness_tuples, ppw_s.fb_witness_tuples);
        assert!(ppw_s.fb_witness_tuples.contains(&vec![0, 1, 2, 3, 4]));

        let sp_u = ug_u.op_counts.unit_inv_total() as f64 / ppw_u.op_counts.unit_inv_total() as f64;
        let sp_s = ug_s.op_counts.unit_inv_total() as f64 / ppw_s.op_counts.unit_inv_total() as f64;
        let sp_u_f = ug_u.op_counts.fermat_total(c7681.p) as f64
            / ppw_u.op_counts.fermat_total(c7681.p) as f64;
        let sp_s_f = ug_s.op_counts.fermat_total(c7681.p) as f64
            / ppw_s.op_counts.fermat_total(c7681.p) as f64;
        let comma = if b_idx + 1 == m5_bs.len() { "" } else { "," };
        let _ = writeln!(
            json,
            "    {{\"B\": {b_size}, \"wdegs_4321\": [{}, {}, {}, {}, {}], \"ug_f4_d_reg\": {}, \"ug_f4_cols_unsat\": {}, \"ug_f4_cols_sat\": {}, \"ug_f4_ops_unsat\": {}, \"ug_f4_ops_sat\": {}, \"ug_f4_fermat_unsat\": {}, \"ug_f4_fermat_sat\": {}, \"ug_wall_us_unsat\": {ug_u_us}, \"ug_wall_us_sat\": {ug_s_us}, \"wp_f4_w_max\": {}, \"wp_f4_cols\": {}, \"wp_f4_ops_unsat\": {}, \"wp_f4_ops_sat\": {}, \"ppw_gbm_w_max_unsat\": {}, \"ppw_gbm_w_max_sat\": {}, \"ppw_gbm_pivs_unsat\": {}, \"ppw_gbm_pivs_sat\": {}, \"ppw_gbm_spolys_unsat\": {}, \"ppw_gbm_spolys_sat\": {}, \"ppw_gbm_ops_unsat\": {}, \"ppw_gbm_ops_sat\": {}, \"ppw_gbm_fermat_unsat\": {}, \"ppw_gbm_fermat_sat\": {}, \"ppw_wall_us_unsat\": {ppw_u_us}, \"ppw_wall_us_sat\": {ppw_s_us}, \"ppw_speedup_vs_ug_unsat\": {sp_u:.2}, \"ppw_speedup_vs_ug_sat\": {sp_s:.2}, \"ppw_fermat_speedup_unsat\": {sp_u_f:.2}, \"ppw_fermat_speedup_sat\": {sp_s_f:.2}}}{comma}",
            sys_s.weighted_degrees_asc[0],
            sys_s.weighted_degrees_asc[1],
            sys_s.weighted_degrees_asc[2],
            sys_s.weighted_degrees_asc[3],
            sys_s.weighted_degrees_asc[4],
            ug_u.max_degree_metric,
            ug_u.max_cols_or_pivots,
            ug_s.max_cols_or_pivots,
            ug_u.op_counts.unit_inv_total(),
            ug_s.op_counts.unit_inv_total(),
            ug_u.op_counts.fermat_total(c7681.p),
            ug_s.op_counts.fermat_total(c7681.p),
            wp_u.max_degree_metric,
            wp_s.max_cols_or_pivots,
            wp_u.op_counts.unit_inv_total(),
            wp_s.op_counts.unit_inv_total(),
            ppw_u.max_degree_metric,
            ppw_s.max_degree_metric,
            ppw_u.max_cols_or_pivots,
            ppw_s.max_cols_or_pivots,
            ppw_u.steps_or_nodes,
            ppw_s.steps_or_nodes,
            ppw_u.op_counts.unit_inv_total(),
            ppw_s.op_counts.unit_inv_total(),
            ppw_u.op_counts.fermat_total(c7681.p),
            ppw_s.op_counts.fermat_total(c7681.p),
        );
    }
    let _ = writeln!(json, "  ],\n  \"panel3_cold_end_to_end_pure_ic_solves\": [");

    let solve_cases = [
        (&c1031, 10usize, 4usize, 719u64, 0x2026_1221_0410u64),
        (&c2017, 14usize, 4usize, 1387u64, 0x2026_1221_0414u64),
        (&c1031, 10usize, 5usize, 883u64, 0x2026_1221_0510u64),
        (&c2017, 12usize, 5usize, 1511u64, 0x2026_1221_0512u64),
    ];

    let mut solve_entries = Vec::new();
    for &(curve, b_size, arity_m, secret_x, seed) in &solve_cases {
        let gen_g = curve.first_generator();
        let target_q = curve.scalar_mul(Some(gen_g), secret_x).unwrap();
        let ppw_rec = solve_cold_higher_arity_pure_ic(
            curve,
            gen_g,
            target_q,
            b_size,
            arity_m,
            PureIcBackend::PpwGbm,
            seed,
        )
        .expect("PPW-GBM cold Pure-IC solve");
        let ug_rec = solve_cold_higher_arity_pure_ic(
            curve,
            gen_g,
            target_q,
            b_size,
            arity_m,
            PureIcBackend::UnweightedGrevlexF4,
            seed,
        )
        .expect("UG-F4 cold Pure-IC solve");
        assert_eq!(ppw_rec.recovered_x, secret_x);
        assert_eq!(ug_rec.recovered_x, secret_x);
        assert!(ppw_rec.verified_xg_eq_q && ug_rec.verified_xg_eq_q);
        assert_eq!(ug_rec.trials, ppw_rec.trials);
        assert_eq!(ug_rec.ordered_stream_fnv64, ppw_rec.ordered_stream_fnv64);

        let sp_decomp_ferm = ug_rec.decomp_fermat_ops as f64 / ppw_rec.decomp_fermat_ops as f64;
        let sp_total_ferm =
            ug_rec.total_cold_fermat_ops as f64 / ppw_rec.total_cold_fermat_ops as f64;
        let sp_wall = ug_rec.wall_time_us as f64 / ppw_rec.wall_time_us as f64;
        solve_entries.push(format!(
            "    {{\"arity_m\": {arity_m}, \"p\": {}, \"a\": {}, \"b\": {}, \"n\": {}, \"j\": {}, \"B\": {b_size}, \"trials\": {}, \"relations\": {}, \"stream_fnv64\": \"0x{:016x}\", \"ug_f4_total_cold_fermat_ops\": {}, \"ppw_gbm_total_cold_fermat_ops\": {}, \"ug_f4_decomp_fermat_ops\": {}, \"ppw_gbm_decomp_fermat_ops\": {}, \"ug_la_zn_ops\": {}, \"ppw_la_zn_ops\": {}, \"ug_wall_us\": {}, \"ppw_wall_us\": {}, \"decomp_fermat_speedup\": {sp_decomp_ferm:.2}, \"total_cold_fermat_speedup\": {sp_total_ferm:.2}, \"wall_speedup\": {sp_wall:.2}, \"recovered_x\": {}, \"verified_xg_eq_q\": true}}",
            curve.p,
            curve.a,
            curve.b,
            curve.n,
            curve.j_invariant,
            ppw_rec.trials,
            ppw_rec.relations_collected,
            ppw_rec.ordered_stream_fnv64,
            ug_rec.total_cold_fermat_ops,
            ppw_rec.total_cold_fermat_ops,
            ug_rec.decomp_fermat_ops,
            ppw_rec.decomp_fermat_ops,
            ug_rec.linear_algebra_zn_ops,
            ppw_rec.linear_algebra_zn_ops,
            ug_rec.wall_time_us,
            ppw_rec.wall_time_us,
            ppw_rec.recovered_x,
        ));
    }
    let _ = writeln!(json, "{}", solve_entries.join(",\n"));
    let _ = writeln!(json, "  ]");
    let _ = writeln!(json, "}}");

    fs::write(&out_path, &json).expect("write results_summary.json");
    println!("Wrote {} ({} bytes)", out_path.display(), json.len());
}
