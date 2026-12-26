#![forbid(unsafe_code)]

mod groebner_s6;
mod oakley_field;
mod pricing;
mod sat_arm;
mod tower5;

use groebner_s6::{run_panel2, S6Templates};
use oakley_field::run_panel1;
use pricing::run_panel4;
use sat_arm::run_panel3;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn fmt_f64(v: f64) -> String {
    if v.is_finite() {
        format!("{v:.6}")
    } else {
        "null".to_string()
    }
}

fn jstr(s: &str) -> String {
    format!("\"{}\"", s.replace('\\', "\\\\").replace('"', "\\\""))
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path = String::from("results/measurements.json");
    let mut i = 1usize;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = args[i + 1].clone();
            i += 2;
        } else {
            i += 1;
        }
    }

    let t0 = Instant::now();

    // Panel 1: RFC 2409 Oakley Group 3 & Group 4 Audit + Non-Transfer Controls
    let p1 = run_panel1();

    // Panel 2: Stage-0 F_17 Identity + S_6 Frobenius Reduction + Boolean & Algebraic msolve Ladder + K_5
    let s6 = S6Templates::build();
    let p2 = run_panel2(&s6, 1000);

    // Panel 3: Live SAT/CDCL Arm (cadical & kissat) across p in {2,3,4,5} + n=3 bridge + V_rand control
    let p3 = run_panel3(
        1000,
        250_000,
        p2.k5_calibration.k5_frob_sparse_rho_log2,
        p2.k5_calibration.k5_unred_sparse_rho_log2,
    );

    // Panel 4: Three-Metric Pricing vs GHS Genus-16 Transfer & Matched Rho
    let p4 = run_panel4(&p1.oakley_rows, &p2.k5_calibration, &p3);

    let elapsed_s = t0.elapsed().as_secs_f64();

    // Emit clean deterministic JSON (zero external serde deps)
    let mut j = String::new();
    j.push_str("{\n");
    j.push_str("  \"experiment\": \"BIN-OAKLEY-QUINTIC-N5-20261225\",\n");
    j.push_str(&format!("  \"elapsed_s\": {},\n", fmt_f64(elapsed_s)));
    j.push_str(&format!(
        "  \"panel1_oakley_verified_count\": {},\n",
        p1.oakley_verified_count
    ));
    j.push_str(&format!(
        "  \"transfers_to_prime_field_fp\": {},\n",
        p1.transfers_to_prime_field_fp
    ));
    j.push_str(&format!(
        "  \"panel2_stage0_f17_disagreements\": {},\n",
        p2.stage0.disagreement_count
    ));
    j.push_str(&format!(
        "  \"panel2_stage0_f17_quadruples\": {},\n",
        p2.stage0.ordered_quadruples
    ));
    j.push_str(&format!(
        "  \"panel2_stage0_f17_planted_ok\": {},\n",
        p2.stage0.planted_ok
    ));
    j.push_str(&format!(
        "  \"panel2_char2_n5_identity_checked\": {},\n",
        p2.stage0.char2_n5_identity_checked
    ));
    j.push_str(&format!(
        "  \"panel2_char2_n5_identity_mismatches\": {},\n",
        p2.stage0.char2_n5_identity_mismatches
    ));
    j.push_str(&format!(
        "  \"panel2_s6_e_terms\": {},\n",
        p2.s6_e_terms
    ));
    j.push_str(&format!(
        "  \"panel2_s6_e_max_deg_x1\": {},\n",
        p2.s6_e_max_deg_x1
    ));
    j.push_str(&format!(
        "  \"panel2_s6_e1_to_e5_all_even\": {},\n",
        p2.s6_e1_to_e5_all_even
    ));
    j.push_str(&format!(
        "  \"panel2_s6_red_total_terms\": {},\n",
        p2.s6_red_total_terms
    ));
    j.push_str(&format!(
        "  \"panel2_s6_red_distinct_mons\": {},\n",
        p2.s6_red_distinct_mons
    ));
    j.push_str(&format!(
        "  \"panel2_msolve_algebraic_agreement\": {},\n",
        p2.msolve_algebraic_agreement
    ));
    j.push_str(&format!(
        "  \"panel2_d5_unreduced\": {},\n",
        p2.k5_calibration.d5_unreduced
    ));
    j.push_str(&format!(
        "  \"panel2_d5_frob_reduced\": {},\n",
        p2.k5_calibration.d5_frob_reduced
    ));
    j.push_str(&format!(
        "  \"panel2_k5_frob_sparse_rho_log2\": {},\n",
        fmt_f64(p2.k5_calibration.k5_frob_sparse_rho_log2)
    ));
    j.push_str(&format!(
        "  \"panel2_k5_frob_dense_rho_log2\": {},\n",
        fmt_f64(p2.k5_calibration.k5_frob_dense_rho_log2)
    ));
    j.push_str(&format!(
        "  \"panel2_k5_unred_sparse_rho_log2\": {},\n",
        fmt_f64(p2.k5_calibration.k5_unred_sparse_rho_log2)
    ));
    j.push_str(&format!(
        "  \"panel2_k5_unred_dense_rho_log2\": {},\n",
        fmt_f64(p2.k5_calibration.k5_unred_dense_rho_log2)
    ));
    j.push_str(&format!(
        "  \"panel3_sat_planted_solved\": {},\n",
        p3.total_planted_solved
    ));
    j.push_str(&format!(
        "  \"panel3_sat_planted_verified\": {},\n",
        p3.total_planted_verified
    ));
    j.push_str(&format!(
        "  \"panel3_sat_witness_accuracy\": {},\n",
        fmt_f64(p3.witness_accuracy)
    ));
    j.push_str(&format!(
        "  \"panel3_sat_false_sat_count\": {},\n",
        p3.total_false_sat
    ));
    j.push_str(&format!(
        "  \"panel3_cadical_n5_unsat_slope_k\": {},\n",
        fmt_f64(p3.cadical_n5_unsat_slope_k)
    ));
    j.push_str(&format!(
        "  \"panel3_kissat_n5_unsat_slope_k\": {},\n",
        fmt_f64(p3.kissat_n5_unsat_slope_k)
    ));
    j.push_str(&format!(
        "  \"panel3_cadical_n3_bridge_slope_k\": {},\n",
        fmt_f64(p3.cadical_n3_bridge_slope_k)
    ));
    j.push_str(&format!(
        "  \"panel3_kissat_n3_bridge_slope_k\": {},\n",
        fmt_f64(p3.kissat_n3_bridge_slope_k)
    ));
    j.push_str(&format!(
        "  \"panel3_crossover_p_vs_k5_frob\": {},\n",
        fmt_f64(p3.crossover_p_vs_k5_frob)
    ));
    j.push_str(&format!(
        "  \"panel3_crossover_p_vs_k5_unred\": {},\n",
        fmt_f64(p3.crossover_p_vs_k5_unred)
    ));
    j.push_str(&format!(
        "  \"panel4_best_direct_vs_ghs_m0_margin\": {},\n",
        fmt_f64(p4.best_direct_vs_ghs_m0_margin)
    ));
    j.push_str(&format!(
        "  \"panel4_best_direct_vs_ghs_m1_margin\": {},\n",
        fmt_f64(p4.best_direct_vs_ghs_m1_margin)
    ));
    j.push_str(&format!(
        "  \"panel4_best_direct_vs_ghs_m2_margin\": {},\n",
        fmt_f64(p4.best_direct_vs_ghs_m2_margin)
    ));
    j.push_str(&format!(
        "  \"panel4_best_direct_vs_rho_m0_margin\": {},\n",
        fmt_f64(p4.best_direct_vs_rho_m0_margin)
    ));
    j.push_str(&format!(
        "  \"panel4_closure_verdict\": {},\n",
        jstr(&p4.closure_verdict)
    ));

    // Detailed arrays
    j.push_str("  \"panel1_oakley_rows\": [\n");
    for (idx, r) in p1.oakley_rows.iter().enumerate() {
        let comma = if idx + 1 < p1.oakley_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"name\": {}, \"rfc_group_id\": {}, \"m\": {}, \"n\": {}, \"p\": {}, \"poly_irreducible\": {}, \"b_in_f2p\": {}, \"b_in_f2_5\": {}, \"cofactor\": {}, \"subgroup_order_hex\": {}, \"subgroup_bits\": {}, \"subgroup_log2\": {}, \"subgroup_is_prime\": {}, \"hasse_bound_ok\": {}, \"generator_lifts\": {}, \"full_order_annihilates_g\": {}, \"prime_order_annihilates_cof_g\": {}, \"cof_g_nontrivial\": {}, \"ghs_magic_number\": {}, \"ghs_trace_zero\": {}, \"ghs_genus\": {}, \"subfield_curve_exists\": {}, \"subfield_base_size_log2\": {}, \"rho_step_fq_mults_batched\": {}, \"all_verified\": {}}}{comma}\n",
            jstr(&r.name), r.rfc_group_id, r.m, r.n, r.p, r.poly_irreducible, r.b_in_f2p, r.b_in_f2_5,
            r.cofactor, jstr(&r.subgroup_order_hex), r.subgroup_bits, fmt_f64(r.subgroup_log2),
            r.subgroup_is_prime, r.hasse_bound_ok, r.generator_lifts, r.full_order_annihilates_g,
            r.prime_order_annihilates_cof_g, r.cof_g_nontrivial, r.ghs_magic_number,
            r.ghs_trace_zero, r.ghs_genus, r.subfield_curve_exists, r.subfield_base_size_log2,
            fmt_f64(r.rho_step_fq_mults_batched), r.all_verified
        ));
    }
    j.push_str("  ],\n");

    j.push_str("  \"panel1_non_transfer_controls\": [\n");
    for (idx, r) in p1.non_transfer_controls.iter().enumerate() {
        let comma = if idx + 1 < p1.non_transfer_controls.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"name\": {}, \"field_kind\": {}, \"extension_degree\": {}, \"proper_subfields\": {}, \"has_quintic_tower\": {}, \"char2_frob_sq_exists\": {}, \"transfers_gaudry_n5\": {}}}{comma}\n",
            jstr(&r.name), jstr(&r.field_kind), r.extension_degree, r.proper_subfields,
            r.has_quintic_tower, r.char2_frob_sq_exists, r.transfers_gaudry_n5
        ));
    }
    j.push_str("  ],\n");

    j.push_str("  \"panel2_boolean_head_to_head\": [\n");
    for (idx, r) in p2.boolean_head_to_head.iter().enumerate() {
        let comma = if idx + 1 < p2.boolean_head_to_head.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"p\": {}, \"field_bits\": {}, \"instance_kind\": {}, \"instance_idx\": {}, \"formulation\": {}, \"n_vars\": {}, \"timed_out\": {}, \"is_unsat\": {}, \"d_solv\": {}, \"gb_size\": {}, \"peak_rows\": {}, \"peak_cols\": {}, \"wall_ms\": {}, \"matches_ground_truth\": {}}}{comma}\n",
            r.p, r.field_bits, jstr(&r.instance_kind), r.instance_idx, jstr(&r.formulation),
            r.n_vars, r.timed_out, r.is_unsat, r.d_solv, r.gb_size, r.peak_rows, r.peak_cols,
            fmt_f64(r.wall_ms), r.matches_ground_truth
        ));
    }
    j.push_str("  ],\n");

    j.push_str("  \"panel2_algebraic_ladder\": [\n");
    for (idx, r) in p2.algebraic_ladder.iter().enumerate() {
        let comma = if idx + 1 < p2.algebraic_ladder.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"label\": {}, \"n\": {}, \"reduced\": {}, \"nvars\": {}, \"native_d_solv\": {}, \"msolve_d_solv\": {}, \"native_gb_size\": {}, \"msolve_gb_size\": {}, \"native_qdim\": {}, \"msolve_qdim\": {}, \"msolve_peak_rows\": {}, \"msolve_peak_cols\": {}, \"msolve_wall_ms\": {}, \"native_f4_fq_muls\": {}, \"exact_agreement\": {}}}{comma}\n",
            jstr(&r.label), r.n, r.reduced, r.nvars, r.native_d_solv, r.msolve_d_solv,
            r.native_gb_size, r.msolve_gb_size, r.native_qdim, r.msolve_qdim,
            r.msolve_peak_rows, r.msolve_peak_cols, fmt_f64(r.msolve_wall_ms),
            r.native_f4_fq_muls, r.exact_agreement
        ));
    }
    j.push_str("  ],\n");

    j.push_str("  \"panel3_sat_rung_summaries\": [\n");
    for (idx, r) in p3.rung_summaries.iter().enumerate() {
        let comma = if idx + 1 < p3.rung_summaries.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"p\": {}, \"n_summands\": {}, \"subspace_kind\": {}, \"solver\": {}, \"planted_total\": {}, \"planted_solved\": {}, \"planted_verified\": {}, \"unsat_total\": {}, \"unsat_refuted\": {}, \"unsat_false_sat\": {}, \"mean_planted_conflicts\": {}, \"mean_unsat_conflicts\": {}, \"mean_unsat_decisions\": {}, \"mean_wall_ms\": {}}}{comma}\n",
            r.p, r.n_summands, jstr(&r.subspace_kind), jstr(&r.solver), r.planted_total,
            r.planted_solved, r.planted_verified, r.unsat_total, r.unsat_refuted,
            r.unsat_false_sat, fmt_f64(r.mean_planted_conflicts), fmt_f64(r.mean_unsat_conflicts),
            fmt_f64(r.mean_unsat_decisions), fmt_f64(r.mean_wall_ms)
        ));
    }
    j.push_str("  ],\n");

    j.push_str("  \"panel4_pricing_rows\": [\n");
    for (idx, r) in p4.rows.iter().enumerate() {
        let comma = if idx + 1 < p4.rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"oakley_group\": {}, \"m\": {}, \"p\": {}, \"r_log2\": {}, \"route\": {}, \"log2_ctrial\": {}, \"worker_state_bits\": {}, \"m0_time_bits\": {}, \"m1_mesh_at_bits\": {}, \"m2_txm_p0_bits\": {}, \"m2_txm_best_bits\": {}, \"margin_vs_rho_m0\": {}, \"margin_vs_rho_m1\": {}, \"margin_vs_rho_m2_p0\": {}, \"margin_vs_ghs_m0\": {}, \"margin_vs_ghs_m1\": {}, \"margin_vs_ghs_m2_p0\": {}}}{comma}\n",
            jstr(&r.oakley_group), r.m, r.p, fmt_f64(r.r_log2), jstr(&r.route),
            fmt_f64(r.log2_ctrial), fmt_f64(r.worker_state_bits), fmt_f64(r.m0_time_bits),
            fmt_f64(r.m1_mesh_at_bits), fmt_f64(r.m2_txm_p0_bits), fmt_f64(r.m2_txm_best_bits),
            fmt_f64(r.margin_vs_rho_m0), fmt_f64(r.margin_vs_rho_m1), fmt_f64(r.margin_vs_rho_m2_p0),
            fmt_f64(r.margin_vs_ghs_m0), fmt_f64(r.margin_vs_ghs_m1), fmt_f64(r.margin_vs_ghs_m2_p0)
        ));
    }
    j.push_str("  ],\n");

    j.push_str("  \"panel4_breakevens\": [\n");
    for (idx, r) in p4.breakevens.iter().enumerate() {
        let comma = if idx + 1 < p4.breakevens.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"oakley_group\": {}, \"p\": {}, \"rho_m0_bits\": {}, \"ghs_m0_bits\": {}, \"min_trials_2lp_log2\": {}, \"k5_breakeven_vs_rho_m0_log2\": {}, \"k5_breakeven_vs_ghs_m0_log2\": {}, \"measured_k5_frob_sparse_log2\": {}, \"gap_frob_sparse_vs_ghs_m0_bits\": {}}}{comma}\n",
            jstr(&r.oakley_group), r.p, fmt_f64(r.rho_m0_bits), fmt_f64(r.ghs_m0_bits),
            fmt_f64(r.min_trials_2lp_log2), fmt_f64(r.k5_breakeven_vs_rho_m0_log2),
            fmt_f64(r.k5_breakeven_vs_ghs_m0_log2), fmt_f64(r.measured_k5_frob_sparse_log2),
            fmt_f64(r.gap_frob_sparse_vs_ghs_m0_bits)
        ));
    }
    j.push_str("  ]\n");
    j.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create results dir");
        }
    }
    fs::write(&out_path, &j).expect("write measurements.json");

    println!("=== BIN-OAKLEY-QUINTIC-N5-20261225 ({elapsed_s:.2}s) ===");
    println!(
        "Panel 1: oakley_verified={}/2, transfers_to_prime_field_fp={}",
        p1.oakley_verified_count, p1.transfers_to_prime_field_fp
    );
    println!(
        "Panel 2: stage0_F17_disagree={}/{}, S6_E_terms={}, e1..e4_even={}, msolve_alg_agree={}, K5_frob_sparse=2^{:.2}b, K5_unred_dense=2^{:.2}b",
        p2.stage0.disagreement_count,
        p2.stage0.ordered_quadruples,
        p2.s6_e_terms,
        p2.s6_e1_to_e5_all_even,
        p2.msolve_algebraic_agreement,
        p2.k5_calibration.k5_frob_sparse_rho_log2,
        p2.k5_calibration.k5_unred_dense_rho_log2,
    );
    println!(
        "Panel 3: SAT planted_verified={}/{} ({:.1}%), false_sat={}, cadical_n5_k={:.2}, kissat_n5_k={:.2}, cadical_n3_k={:.2}, kissat_n3_k={:.2}",
        p3.total_planted_verified,
        p3.total_planted_solved,
        p3.witness_accuracy * 100.0,
        p3.total_false_sat,
        p3.cadical_n5_unsat_slope_k,
        p3.kissat_n5_unsat_slope_k,
        p3.cadical_n3_bridge_slope_k,
        p3.kissat_n3_bridge_slope_k,
    );
    println!(
        "Panel 4: best_direct_vs_GHS M0={:+.2}b, M1={:+.2}b, M2={:+.2}b | best_vs_rho M0={:+.2}b | verdict={}",
        p4.best_direct_vs_ghs_m0_margin,
        p4.best_direct_vs_ghs_m1_margin,
        p4.best_direct_vs_ghs_m2_margin,
        p4.best_direct_vs_rho_m0_margin,
        p4.closure_verdict,
    );
    println!("Wrote {out_path}");
}
