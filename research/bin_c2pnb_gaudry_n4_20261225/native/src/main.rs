#![forbid(unsafe_code)]

mod arm_a_c;
mod arm_b_dlp;
mod bigint;
mod cost_model;
mod gf2;
mod s5_solver;

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn escape_json(s: &str) -> String {
    s.replace('\\', "\\\\").replace('"', "\\\"")
}

fn main() {
    let t0 = Instant::now();
    let args: Vec<String> = env::args().collect();
    let mut out_path = String::from("results/measurements.json");
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = args[i + 1].clone();
            i += 2;
        } else {
            i += 1;
        }
    }

    let arm_a = arm_a_c::run_arm_a();
    let arm_b = arm_b_dlp::run_arm_b(2026122547);
    let arm_c = arm_a_c::run_arm_c();
    let arm_d = cost_model::run_arm_d(&arm_b.extrapolated);
    let elapsed_s = t0.elapsed().as_secs_f64();

    let falsifier_triggered = arm_a.verified_count != 5
        || !arm_a.toy_subfield_control_pass
        || !arm_b.msolve_all_agree
        || (arm_b.dlp_recovery_rate - 1.0).abs() > 1e-12
        || !arm_c.arm_c_pass
        || !arm_d.t0_repro_pass;

    let ext304 = &arm_b.extrapolated[3];
    let ext368 = &arm_b.extrapolated[4];

    // Serialize structured JSON cleanly (zero external dependencies!)
    let mut j = String::with_capacity(65536);
    j.push_str("{\n");
    j.push_str("  \"experiment\": \"BIN-C2PNB-GAUDRY-N4-20261225\",\n");
    j.push_str("  \"atlas_leads\": [\"LEAD-ICB-composite-degree-c2pnb\"],\n");
    j.push_str("  \"hypotheses\": [\"H-BINSTD-307b43\", \"H-BINSTD-e241a8\"],\n");
    j.push_str(&format!("  \"elapsed_s\": {:.4},\n", elapsed_s));
    j.push_str(&format!("  \"falsifier_triggered\": {},\n", falsifier_triggered));
    j.push_str(&format!("  \"arm_a_c2pnb_verified_count\": {},\n", arm_a.verified_count));
    j.push_str(&format!("  \"arm_a_toy_subfield_g_hits\": {},\n", arm_a.toy_subfield_g_hits));
    j.push_str(&format!("  \"arm_a_toy_subfield_cofactor_hits\": {},\n", arm_a.toy_subfield_cofactor_hits));
    j.push_str(&format!("  \"arm_a_toy_subfield_control_pass\": {},\n", arm_a.toy_subfield_control_pass));
    j.push_str(&format!("  \"arm_b_s5_total_terms\": {},\n", arm_b.s5_total_terms));
    j.push_str(&format!("  \"arm_b_s5_e123_all_even\": {},\n", arm_b.s5_e123_all_even));
    j.push_str(&format!("  \"arm_b_unreduced_d_solv\": {},\n", arm_b.unreduced_d_solv));
    j.push_str(&format!("  \"arm_b_unreduced_quotient_dim\": {},\n", arm_b.unreduced_quotient_dim));
    j.push_str(&format!("  \"arm_b_frob_d_solv\": {},\n", arm_b.frob_d_solv));
    j.push_str(&format!("  \"arm_b_frob_quotient_dim\": {},\n", arm_b.frob_quotient_dim));
    j.push_str(&format!("  \"arm_b_msolve_agreement\": {},\n", arm_b.msolve_all_agree));
    j.push_str(&format!("  \"arm_b_dlp_recovery_rate\": {:.6},\n", arm_b.dlp_recovery_rate));
    j.push_str(&format!("  \"arm_b_ctrial_frob_sparse_304_log2\": {:.4},\n", ext304.frob_sparse_log2));
    j.push_str(&format!("  \"arm_b_ctrial_frob_sparse_304_ci_lo\": {:.4},\n", ext304.frob_sparse_ci_lo));
    j.push_str(&format!("  \"arm_b_ctrial_frob_sparse_304_ci_hi\": {:.4},\n", ext304.frob_sparse_ci_hi));
    j.push_str(&format!("  \"arm_b_ctrial_frob_dense_304_log2\": {:.4},\n", ext304.frob_dense_log2));
    j.push_str(&format!("  \"arm_b_ctrial_frob_cons_xor_304_log2\": {:.4},\n", ext304.frob_conservative_xor_log2));
    j.push_str(&format!("  \"arm_b_ctrial_unreduced_sparse_304_log2\": {:.4},\n", ext304.unreduced_sparse_log2));
    j.push_str(&format!("  \"arm_b_ctrial_unreduced_dense_304_log2\": {:.4},\n", ext304.unreduced_dense_log2));
    j.push_str(&format!("  \"arm_b_ctrial_frob_sparse_368_log2\": {:.4},\n", ext368.frob_sparse_log2));
    j.push_str(&format!("  \"arm_b_scaling_intercept_sparse_fq\": {:.2},\n", arm_b.scaling_intercept_sparse_fq));
    j.push_str(&format!("  \"arm_b_scaling_slope_root_fq_per_bit\": {:.2},\n", arm_b.scaling_slope_root_fq_per_bit));
    j.push_str(&format!("  \"arm_c_null_pass\": {},\n", arm_c.arm_c_pass));
    j.push_str(&format!("  \"arm_c_all_zero_subfields\": {},\n", arm_c.all_zero_subfields));
    j.push_str(&format!("  \"arm_c_all_zero_quartic_towers\": {},\n", arm_c.all_zero_quartic_towers));
    j.push_str(&format!("  \"arm_c_holdn_primitive_separation_ok\": {},\n", arm_c.holdn_primitive_separation_ok));
    j.push_str(&format!("  \"transfers_to_prime_field_fp\": {},\n", arm_c.transfers_to_prime_field_fp));
    j.push_str(&format!("  \"arm_d_t0_repro_pass\": {},\n", arm_d.t0_repro_pass));
    j.push_str(&format!("  \"arm_d_t0_max_diff_bits\": {:.6},\n", arm_d.t0_max_diff_bits));
    j.push_str(&format!("  \"arm_d_m1_mesh_a_304_margin\": {:.4},\n", arm_d.m1_mesh_a_304_frob_sparse_margin));
    j.push_str(&format!("  \"arm_d_m1_mesh_a_368_margin\": {:.4},\n", arm_d.m1_mesh_a_368_frob_sparse_margin));
    j.push_str(&format!("  \"arm_d_m1_mesh_a_304_dense_margin\": {:.4},\n", arm_d.m1_mesh_a_304_frob_dense_margin));
    j.push_str(&format!("  \"arm_d_m2_txm_p0_max_margin\": {:.4},\n", arm_d.m2_txm_p0_max_margin_all_regimes));
    j.push_str(&format!("  \"arm_d_m2_mm1_a_max_margin\": {:.4},\n", arm_d.m2_mm1_a_max_margin_all_regimes));
    j.push_str(&format!("  \"arm_d_breakeven_mesh_a_304_d4096\": {:.4},\n", arm_d.breakeven_mesh_a_304_d4096));
    j.push_str(&format!("  \"arm_d_breakeven_mesh_a_368_d4096\": {:.4},\n", arm_d.breakeven_mesh_a_368_d4096));
    j.push_str(&format!("  \"arm_d_breakeven_mesh_a_304_d512\": {:.4},\n", arm_d.breakeven_mesh_a_304_d512));
    j.push_str(&format!("  \"arm_d_breakeven_mesh_a_368_d512\": {:.4},\n", arm_d.breakeven_mesh_a_368_d512));
    j.push_str(&format!("  \"gate_ctrial_le_2p27_frob_reduced\": {},\n", arm_d.gate_ctrial_le_2p27_frob_reduced));
    j.push_str(&format!("  \"gate_ctrial_le_2p27_unreduced_dense\": {},\n", arm_d.gate_ctrial_le_2p27_unreduced_dense));

    // Arm A rows
    j.push_str("  \"arm_a_rows\": [\n");
    for (idx, r) in arm_a.rows.iter().enumerate() {
        let comma = if idx + 1 < arm_a.rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"name\": \"{}\", \"m\": {}, \"k\": {}, \"t\": {}, \"h\": {}, \"r_log2\": {:.4}, \"rho_orbit\": {}, \"matched_rho_bits\": {:.4}, \"rho_diff\": {:.5}, \"ord_k_q16\": {}, \"phi_factors\": {}, \"phi_subspaces\": {}, \"gcd_h_r_is_one\": {}, \"subfield_empty\": {}, \"pass\": {}}}{}\n",
            escape_json(&r.name), r.m_deg, r.k, r.trace_t, r.h_cofactor, r.r_log2,
            r.rho_orbit_size, r.matched_rho_bits, r.rho_diff_from_frozen,
            r.ord_k_q16, r.phi_stable_factors, r.phi_stable_subspaces,
            r.gcd_h_r_is_one, r.subfield_base_empty_in_g, r.all_checks_pass, comma
        ));
    }
    j.push_str("  ],\n");

    // Arm B rungs
    j.push_str("  \"arm_b_rungs\": [\n");
    for (idx, r) in arm_b.rungs.iter().enumerate() {
        let comma = if idx + 1 < arm_b.rungs.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"k\": {}, \"field_bits\": {}, \"q_log2\": {}, \"r_subgroup\": {}, \"fb_x_count\": {}, \"orbit_count_n\": {}, \"live_trials\": {}, \"live_planted_verified\": {}, \"d_solv\": {}, \"quotient_dim\": {}, \"peak_rows\": {}, \"peak_cols\": {}, \"mul_mat_nnz_mean\": {:.1}, \"minpoly_deg_mean\": {:.1}, \"f4_fq_muls_mean\": {:.1}, \"mat_build_fq_muls_mean\": {:.1}, \"sparse_fglm_fq_muls_mean\": {:.1}, \"root_find_fq_muls_mean\": {:.1}, \"total_sparse_fq_muls_mean\": {:.1}, \"total_dense_fq_muls_mean\": {:.1}, \"rho_fq_batched\": {:.2}, \"rho_fq_unbatched\": {:.2}, \"ctrial_sparse_rho_log2\": {:.4}, \"ctrial_dense_rho_log2\": {:.4}, \"ctrial_sparse_bitops_log2\": {:.4}, \"peak_mem_bytes\": {}, \"mitm_trials\": {}, \"mitm_decompositions\": {}, \"empirical_p_dec\": {:.5}, \"orbit_chi2_per_dof\": {:.4}, \"mitm_f4_parity_checked\": {}, \"mitm_f4_parity_passed\": {}}}{}\n",
            r.k, r.field_bits, r.q_log2, r.r_subgroup, r.fb_x_count, r.orbit_count_n,
            r.live_trials_run, r.live_planted_verified, r.d_solv_frob, r.quotient_dim_frob,
            r.peak_rows_frob, r.peak_cols_frob, r.mul_mat_nnz_mean, r.minpoly_deg_mean,
            r.f4_fq_muls_mean, r.mat_build_fq_muls_mean, r.sparse_fglm_fq_muls_mean,
            r.root_find_fq_muls_mean, r.total_sparse_fq_muls_mean, r.total_dense_fq_muls_mean,
            r.rho_step_fq_muls_batched, r.rho_step_fq_muls_unbatched,
            r.ctrial_sparse_rho_log2, r.ctrial_dense_rho_log2, r.ctrial_sparse_bitops_log2,
            r.peak_mem_bytes, r.mitm_trials, r.mitm_decompositions, r.empirical_p_dec,
            r.orbit_chi2_per_dof, r.mitm_f4_parity_checked, r.mitm_f4_parity_passed, comma
        ));
    }
    j.push_str("  ],\n");

    // msolve cross-checks
    j.push_str("  \"arm_b_msolve_crosschecks\": [\n");
    for (idx, c) in arm_b.msolve_crosschecks.iter().enumerate() {
        let comma = if idx + 1 < arm_b.msolve_crosschecks.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"label\": \"{}\", \"reduced\": {}, \"msolve_d_solv\": {}, \"native_d_solv\": {}, \"msolve_gb_size\": {}, \"native_gb_size\": {}, \"msolve_quotient_dim\": {}, \"native_quotient_dim\": {}, \"msolve_peak_rows\": {}, \"msolve_peak_cols\": {}, \"exact_agreement\": {}}}{}\n",
            escape_json(&c.label), c.reduced, c.msolve_d_solv, c.native_d_solv,
            c.msolve_gb_size, c.native_gb_size, c.msolve_quotient_dim, c.native_quotient_dim,
            c.msolve_peak_rows, c.msolve_peak_cols, c.exact_agreement, comma
        ));
    }
    j.push_str("  ],\n");

    // DLP solves
    j.push_str("  \"arm_b_dlp_solves\": [\n");
    for (idx, d) in arm_b.dlp_solves.iter().enumerate() {
        let comma = if idx + 1 < arm_b.dlp_solves.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"k\": {}, \"seed\": {}, \"r\": {}, \"secret_d\": {}, \"recovered_d_ic\": {}, \"recovered_d_rho\": {}, \"ic_verified\": {}, \"rho_verified\": {}, \"ic_relations_used\": {}, \"ic_orbit_cols\": {}, \"rho_steps\": {}}}{}\n",
            d.k, d.seed, d.r, d.secret_d, d.recovered_d_ic, d.recovered_d_rho,
            d.ic_verified, d.rho_verified, d.ic_relations_used, d.ic_orbit_cols, d.rho_steps, comma
        ));
    }
    j.push_str("  ],\n");

    // Percolation
    j.push_str("  \"arm_b_percolation\": [\n");
    for (idx, p) in arm_b.percolation_points.iter().enumerate() {
        let comma = if idx + 1 < arm_b.percolation_points.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"n_vertices\": {}, \"s_small\": {}, \"edges_needed\": {}, \"kappa_empirical\": {:.4}}}{}\n",
            p.n_vertices, p.s_small, p.edges_needed, p.kappa_empirical, comma
        ));
    }
    j.push_str("  ],\n");

    // Extrapolated c_trial
    j.push_str("  \"arm_b_extrapolated\": [\n");
    for (idx, e) in arm_b.extrapolated.iter().enumerate() {
        let comma = if idx + 1 < arm_b.extrapolated.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"curve\": \"{}\", \"k\": {}, \"log2_q\": {}, \"frob_sparse_log2\": {:.4}, \"frob_sparse_ci_lo\": {:.4}, \"frob_sparse_ci_hi\": {:.4}, \"frob_dense_log2\": {:.4}, \"frob_dense_ci_lo\": {:.4}, \"frob_dense_ci_hi\": {:.4}, \"frob_conservative_xor_log2\": {:.4}, \"unreduced_sparse_log2\": {:.4}, \"unreduced_dense_log2\": {:.4}}}{}\n",
            escape_json(&e.curve_name), e.k_deployed, e.log2_q_deployed,
            e.frob_sparse_log2, e.frob_sparse_ci_lo, e.frob_sparse_ci_hi,
            e.frob_dense_log2, e.frob_dense_ci_lo, e.frob_dense_ci_hi,
            e.frob_conservative_xor_log2, e.unreduced_sparse_log2, e.unreduced_dense_log2, comma
        ));
    }
    j.push_str("  ],\n");

    // Arm C
    j.push_str("  \"arm_c_prime_nulls\": [\n");
    let all_nulls: Vec<_> = arm_c
        .toy_prime_rows
        .iter()
        .chain(arm_c.deployed_c2tnb_rows.iter())
        .collect();
    for (idx, r) in all_nulls.iter().enumerate() {
        let comma = if idx + 1 < all_nulls.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"p\": {}, \"category\": \"{}\", \"is_prime\": {}, \"proper_subfields\": {}, \"has_quartic_n4_tower\": {}, \"ord_p_2\": {}, \"frob_stable_factors\": {}, \"is_primitive_prime_holdn\": {}, \"boolean_weil_eqs\": {}, \"s4_boolean_vars_m3\": {}}}{}\n",
            r.p_deg, escape_json(&r.category), r.is_prime, r.proper_subfields,
            r.has_quartic_n4_tower, r.ord_p_2, r.frob_stable_factors,
            r.is_primitive_prime_holdn, r.boolean_weil_eqs, r.s4_boolean_vars_m3, comma
        ));
    }
    j.push_str("  ],\n");

    j.push_str("  \"arm_c_prime_field_controls\": [\n");
    for (idx, c) in arm_c.prime_field_controls.iter().enumerate() {
        let comma = if idx + 1 < arm_c.prime_field_controls.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"curve\": \"{}\", \"extension_deg_n\": {}, \"proper_subfields\": {}, \"frob_order\": {}, \"has_char2_square_reduction\": {}, \"transfers_gaudry_n4\": {}}}{}\n",
            escape_json(&c.curve_name), c.extension_deg_n, c.proper_subfields,
            c.frob_order, c.has_char2_square_reduction, c.transfers_gaudry_n4, comma
        ));
    }
    j.push_str("  ],\n");

    // Arm D cost table
    j.push_str("  \"arm_d_cost_table\": [\n");
    for (idx, r) in arm_d.rows.iter().enumerate() {
        let comma = if idx + 1 < arm_d.rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"curve\": \"{}\", \"regime\": \"{}\", \"d_fglm\": {}, \"log2_ctrial\": {:.4}, \"m0_time_margin\": {:.4}, \"m1_mesh_a_margin\": {:.4}, \"m1_mesh_b_margin\": {:.4}, \"m2_txm_a_p0_margin\": {:.4}, \"m2_txm_b_p0_margin\": {:.4}, \"m2_txm_a_best_margin\": {:.4}, \"m2_txm_b_best_margin\": {:.4}, \"m2_mm1_a_margin\": {:.4}}}{}\n",
            escape_json(&r.curve_name), escape_json(&r.regime), r.d_fglm, r.log2_ctrial,
            r.m0_time_margin, r.m1_mesh_a_margin, r.m1_mesh_b_margin,
            r.m2_txm_a_p0_margin, r.m2_txm_b_p0_margin,
            r.m2_txm_a_best_margin, r.m2_txm_b_best_margin, r.m2_mm1_a_margin, comma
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

    println!(
        "BIN-C2PNB-GAUDRY-N4 DONE in {:.3}s | ArmA={}/5 | msolve_agree={} (D={}, D_red={}) | c_trial_304(frob_sparse)={:.2}b, c_trial_304(frob_dense)={:.2}b, c_trial_304(unred_dense)={:.2}b | DLP={:.0}% | ArmC_pass={} (fp_transfer={}) | M1_304={:+.2}b | M2_p0_max={:+.2}b | falsifier={}",
        elapsed_s,
        arm_a.verified_count,
        arm_b.msolve_all_agree,
        arm_b.unreduced_quotient_dim,
        arm_b.frob_quotient_dim,
        ext304.frob_sparse_log2,
        ext304.frob_dense_log2,
        ext304.unreduced_dense_log2,
        arm_b.dlp_recovery_rate * 100.0,
        arm_c.arm_c_pass,
        arm_c.transfers_to_prime_field_fp,
        arm_d.m1_mesh_a_304_frob_sparse_margin,
        arm_d.m2_txm_p0_max_margin_all_regimes,
        falsifier_triggered
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_arm_a_five_c2pnb_rows_and_toy_control() {
        let a = arm_a_c::run_arm_a();
        assert_eq!(a.verified_count, 5);
        assert!(a.toy_subfield_control_pass);
        assert_eq!(a.toy_subfield_g_hits, 0);
        assert!(a.toy_subfield_cofactor_hits > 0);
    }

    #[test]
    fn test_gf2k_and_tower4_arithmetic() {
        for k in [4, 5, 7, 9, 11, 13] {
            assert!(arm_b_dlp::verify_gf2k_field_sanity(k));
        }
        let curve = gf2::BinCurve::new(5, 0, 9);
        let fb = curve.factor_base_x();
        assert!(fb.len() >= 14);
        let p = fb[0].1;
        assert!(curve.is_on_curve(p));
        let p2 = curve.add(p, p);
        assert!(curve.is_on_curve(p2));
        let f5 = (0..5).fold(p, |acc, _| curve.frob4(acc));
        assert_eq!(f5, p);
    }

    #[test]
    fn test_s5_frobenius_square_structure_and_planted_solve() {
        let tmpl = s5_solver::S5Templates::build();
        assert_eq!(tmpl.total_terms, 100);
        assert!(tmpl.e123_all_even);

        let curve = gf2::BinCurve::new(5, 0, 9);
        let fb = curve.factor_base_x();
        let target = curve.add(
            curve.add(fb[0].1, fb[1].1),
            curve.add(fb[2].1, curve.neg(fb[3].1)),
        );
        let res = s5_solver::run_live_frob_reduced_trial(&curve, &tmpl, target, 42);
        assert_eq!(res.quotient_dim, 512);
        assert_eq!(res.d_solv, 14);
        assert!(res.decomposed, "must recover planted 4-point decomposition");
    }

    #[test]
    fn test_arm_c_c2tnb_null_and_prime_field_non_transfer() {
        let c = arm_a_c::run_arm_c();
        assert!(c.arm_c_pass);
        assert!(c.all_zero_subfields);
        assert!(c.all_zero_quartic_towers);
        assert!(c.holdn_primitive_separation_ok);
        assert!(!c.transfers_to_prime_field_fp);
    }

    #[test]
    fn test_arm_d_t0_program_reproduction() {
        let dummy: Vec<arm_b_dlp::ExtrapolatedCtrial> = arm_a_c::C2PNB_SPECS
            .iter()
            .map(|s| arm_b_dlp::ExtrapolatedCtrial {
                curve_name: s.name.to_string(),
                k_deployed: s.k,
                log2_q_deployed: 4 * s.k,
                frob_sparse_log2: 21.5,
                frob_sparse_ci_lo: 21.0,
                frob_sparse_ci_hi: 22.0,
                frob_dense_log2: 23.8,
                frob_dense_ci_lo: 23.5,
                frob_dense_ci_hi: 24.0,
                frob_conservative_xor_log2: 22.8,
                unreduced_sparse_log2: 28.0,
                unreduced_dense_log2: 32.4,
            })
            .collect();
        let d = cost_model::run_arm_d(&dummy);
        assert!(d.t0_repro_pass);
        assert!(d.t0_max_diff_bits <= 0.05);
    }
}
