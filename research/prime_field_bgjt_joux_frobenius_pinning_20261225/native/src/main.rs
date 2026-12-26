#![forbid(unsafe_code)]

use prime_bgjt_joux_pinning::{
    generate_cold_prime_order_curves, ols_fit, parse_seeds_json, run_panel_a_field,
    run_panel_b_field, run_panel_c, run_panel_d, SplitMix64,
};
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn fmt_ols(fit: &prime_bgjt_joux_pinning::OlsFit) -> String {
    format!(
        "{{\"n\":{},\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"se_slope\":{:.6},\"ci95_low\":{:.6},\"ci95_high\":{:.6}}}",
        fit.n, fit.slope, fit.intercept, fit.r2, fit.se_slope, fit.ci95_low, fit.ci95_high
    )
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = args[i].clone();
            }
            "--out" => {
                i += 1;
                out_path = args[i].clone();
            }
            other => panic!("unknown arg {other}"),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty() && !out_path.is_empty(), "usage: --seeds <path> --out <path>");

    let t_total = Instant::now();
    let seeds_text = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");
    let cfg = parse_seeds_json(&seeds_text);

    // ------------------------------------------------------------------------
    // Panels A & B: Exact Joux (2013) PGL_2 Pinning + BGJT (2014) Descent
    // ------------------------------------------------------------------------
    let mut pa_tgt_rng = SplitMix64::new(cfg.stream_panel_a_targets);
    let mut pa_rho_rng = SplitMix64::new(cfg.stream_panel_a_rho);
    let mut pb_rng = SplitMix64::new(cfg.stream_panel_b_quads);

    let mut panel_a_rows = Vec::with_capacity(cfg.panel_a_fields.len());
    let mut panel_b_rows = Vec::with_capacity(cfg.panel_a_fields.len() + 1);

    // Extra q=5 warm control (ensuring all q in {5, 7, 11, 13, 17, 19} are live-verified!)
    let (rep_q5, db_q5, res_q5) = run_panel_a_field(
        &cfg.panel_a_extra_q5,
        cfg.panel_a_targets_per_field,
        cfg.panel_a_rho_width,
        &mut pa_tgt_rng,
        &mut pa_rho_rng,
    );
    let mut dummy_rng_b = SplitMix64::new(cfg.stream_panel_b_quads ^ 0x5555);
    let (glog_q5, _, _, _) = prime_bgjt_joux_pinning::run_panel_a_field_glog(&rep_q5, &db_q5, &mut dummy_rng_b);
    let pb_q5 = run_panel_b_field(&rep_q5, &db_q5, glog_q5, cfg.panel_b_quadratics_per_field, &mut pb_rng);
    panel_b_rows.push(pb_q5);

    for spec in &cfg.panel_a_fields {
        let (rep, db, res) = run_panel_a_field(
            spec,
            cfg.panel_a_targets_per_field,
            cfg.panel_a_rho_width,
            &mut pa_tgt_rng,
            &mut pa_rho_rng,
        );
        let (glog, _, _, _) = prime_bgjt_joux_pinning::run_panel_a_field_glog(&rep, &db, &mut dummy_rng_b);
        let pb = run_panel_b_field(&rep, &db, glog, cfg.panel_b_quadratics_per_field, &mut pb_rng);
        panel_a_rows.push(res);
        panel_b_rows.push(pb);
    }

    let pa_xs: Vec<f64> = panel_a_rows.iter().map(|r| (r.ell as f64).log2()).collect();
    let pa_joux_cold_ys: Vec<f64> = panel_a_rows
        .iter()
        .map(|r| r.joux_cold_ext_mul_equiv.log2())
        .collect();
    let pa_joux_tgt_ys: Vec<f64> = panel_a_rows
        .iter()
        .map(|r| r.joux_per_target_ext_mul_equiv.max(1e-6).log2())
        .collect();
    let pa_rho_ys: Vec<f64> = panel_a_rows.iter().map(|r| r.rho_mean_ext_muls.log2()).collect();
    let ols_joux_cold = ols_fit(&pa_xs, &pa_joux_cold_ys);
    let ols_joux_tgt = ols_fit(&pa_xs, &pa_joux_tgt_ys);
    let ols_fq_rho = ols_fit(&pa_xs, &pa_rho_ys);

    let pa_total_solves: usize =
        panel_a_rows.iter().map(|r| r.joux_solves).sum::<usize>() + res_q5.joux_solves;
    let pa_total_joux_ver: usize =
        panel_a_rows.iter().map(|r| r.joux_verified).sum::<usize>() + res_q5.joux_verified;
    let pa_total_rho_ver: usize =
        panel_a_rows.iter().map(|r| r.rho_verified).sum::<usize>() + res_q5.rho_verified;
    let pa_full_rank_count: usize =
        panel_a_rows.iter().filter(|r| r.full_rank).count() + usize::from(res_q5.full_rank);
    let pa_total_verified_rels: usize = panel_a_rows
        .iter()
        .map(|r| r.verified_identities)
        .sum::<usize>()
        + res_q5.verified_identities;
    let upper_rows: Vec<_> = panel_a_rows.iter().filter(|r| r.ell_bits >= 25).collect();
    let upper_ops_wins = upper_rows.iter().filter(|r| r.ops_speedup_vs_rho > 1.0).count();
    let upper_wall_wins = upper_rows.iter().filter(|r| r.wall_speedup_vs_rho > 1.0).count();
    let top_row = panel_a_rows.last().unwrap();

    let pb_tested: usize = panel_b_rows.iter().map(|r| r.quadratics_tested).sum();
    let pb_solved: usize = panel_b_rows.iter().map(|r| r.linear_system_solved).sum();
    let pb_mult_ver: usize = panel_b_rows.iter().map(|r| r.mult_identity_verified).sum();
    let pb_dlog_ver: usize = panel_b_rows.iter().map(|r| r.dlog_consistency_verified).sum();

    // ------------------------------------------------------------------------
    // Panel C & D: Cold Prime-Order E(F_p) Audit (36 curves, 12..20b)
    // ------------------------------------------------------------------------
    let curves = generate_cold_prime_order_curves(&cfg.panel_c_curve_bits, cfg.stream_panel_c_curves);
    let panel_c = run_panel_c(&cfg, &curves);
    let panel_d = run_panel_d(&cfg, &curves);

    let pd_xs: Vec<f64> = panel_d.iter().map(|r| (r.order as f64).log2()).collect();
    let pd_rho_ys: Vec<f64> = panel_d.iter().map(|r| r.rho_mean_ops.log2()).collect();
    let pd_s3_ys: Vec<f64> = panel_d.iter().map(|r| r.s3_ic_group_ops.log2()).collect();
    let pd_s3_tot_ys: Vec<f64> = panel_d
        .iter()
        .map(|r| (r.s3_ic_group_ops + r.s3_ic_la_ops).log2())
        .collect();
    let ols_ec_rho = ols_fit(&pd_xs, &pd_rho_ys);
    let ols_ec_s3 = ols_fit(&pd_xs, &pd_s3_ys);
    let ols_ec_s3_total = ols_fit(&pd_xs, &pd_s3_tot_ys);

    let pd_rho_total: usize = panel_d.iter().map(|r| r.rho_solves).sum();
    let pd_rho_ver: usize = panel_d.iter().map(|r| r.rho_verified).sum();
    let pd_s3_total: usize = panel_d.iter().map(|r| r.s3_ic_solves).sum();
    let pd_s3_ver: usize = panel_d.iter().map(|r| r.s3_ic_verified).sum();
    let pd_s3_loses_count: usize = panel_d.iter().filter(|r| r.s3_loss_factor_vs_rho > 1.0).count();
    let pd_s3_roots_total: usize = panel_d.iter().map(|r| r.s3_ic_verified_roots).sum();
    let pd_20b_rows: Vec<_> = panel_d.iter().filter(|r| r.bits == 20).collect();
    let pd_20b_mean_loss =
        pd_20b_rows.iter().map(|r| r.s3_loss_factor_vs_rho).sum::<f64>() / (pd_20b_rows.len() as f64);

    let wall_s = t_total.elapsed().as_secs_f64();

    // Serialize clean JSON
    let mut json = String::with_capacity(65536);
    json.push_str("{\n");
    json.push_str("  \"study_id\": \"PRIME-BGJT-JOUX-FROBENIUS-PINNING-VS-EC-20261225\",\n");
    json.push_str(&format!("  \"wall_s\": {:.4},\n", wall_s));

    // panel_a_summary
    json.push_str("  \"panel_a_summary\": {\n");
    json.push_str(&format!("    \"primary_fields\": {},\n", panel_a_rows.len()));
    json.push_str(&format!("    \"total_fields_including_q5\": {},\n", panel_a_rows.len() + 1));
    json.push_str(&format!("    \"full_rank_fields\": {},\n", pa_full_rank_count));
    json.push_str(&format!("    \"total_verified_pinning_relations\": {},\n", pa_total_verified_rels));
    json.push_str(&format!("    \"total_joux_solves\": {},\n", pa_total_solves));
    json.push_str(&format!("    \"total_joux_verified\": {},\n", pa_total_joux_ver));
    json.push_str(&format!("    \"total_rho_verified\": {},\n", pa_total_rho_ver));
    json.push_str(&format!("    \"ols_joux_cold_ops\": {},\n", fmt_ols(&ols_joux_cold)));
    json.push_str(&format!("    \"ols_joux_target_ops\": {},\n", fmt_ols(&ols_joux_tgt)));
    json.push_str(&format!("    \"ols_fq_rho_ops\": {},\n", fmt_ols(&ols_fq_rho)));
    json.push_str(&format!("    \"upper_25_29b_fields\": {},\n", upper_rows.len()));
    json.push_str(&format!("    \"upper_25_29b_ops_wins\": {},\n", upper_ops_wins));
    json.push_str(&format!("    \"upper_25_29b_wall_wins\": {},\n", upper_wall_wins));
    json.push_str(&format!("    \"top_29b_ops_speedup\": {:.4},\n", top_row.ops_speedup_vs_rho));
    json.push_str(&format!("    \"top_29b_wall_speedup\": {:.4}\n", top_row.wall_speedup_vs_rho));
    json.push_str("  },\n");

    // panel_a_extra_q5
    json.push_str(&format!(
        "  \"panel_a_extra_q5\": {{\"q\":{},\"n\":{},\"ell\":{},\"ell_bits\":{},\"fb1_size\":{},\"cosets\":{},\"smooth_rels\":{},\"verified_ids\":{},\"rank\":{},\"full_rank\":{},\"joux_verified\":{},\"rho_verified\":{},\"joux_cold_ops\":{:.2},\"rho_mean_ops\":{:.2}}},\n",
        res_q5.q, res_q5.n, res_q5.ell, res_q5.ell_bits, res_q5.fb1_size, res_q5.total_cosets,
        res_q5.smooth_relations, res_q5.verified_identities, res_q5.rank, res_q5.full_rank,
        res_q5.joux_verified, res_q5.rho_verified, res_q5.joux_cold_ext_mul_equiv, res_q5.rho_mean_ext_muls
    ));

    // panel_a_fields
    json.push_str("  \"panel_a_fields\": [\n");
    for (idx, r) in panel_a_rows.iter().enumerate() {
        let comma = if idx + 1 < panel_a_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"q\":{},\"n\":{},\"fb1_size\":{},\"ell\":{},\"ell_bits\":{},\"cosets\":{},\"smooth_rels\":{},\"verified_ids\":{},\"rank\":{},\"full_rank\":{},\"fb2_bgjt_size\":{},\"joux_verified\":{},\"rho_verified\":{},\"joux_cold_ops\":{:.3},\"joux_target_ops\":{:.3},\"rho_mean_ops\":{:.3},\"joux_cold_wall_us\":{:.2},\"rho_mean_wall_us\":{:.2},\"ops_speedup\":{:.4},\"wall_speedup\":{:.4},\"bgjt_quads_used\":{}}}{}\n",
            r.q, r.n, r.fb1_size, r.ell, r.ell_bits, r.total_cosets, r.smooth_relations,
            r.verified_identities, r.rank, r.full_rank, r.fb2_bgjt_size, r.joux_verified,
            r.rho_verified, r.joux_cold_ext_mul_equiv, r.joux_per_target_ext_mul_equiv,
            r.rho_mean_ext_muls, r.joux_cold_wall_us, r.rho_mean_wall_us, r.ops_speedup_vs_rho,
            r.wall_speedup_vs_rho, r.bgjt_quads_used_in_descent, comma
        ));
    }
    json.push_str("  ],\n");

    // panel_b_summary
    json.push_str("  \"panel_b_summary\": {\n");
    json.push_str(&format!("    \"fields_tested\": {},\n", panel_b_rows.len()));
    json.push_str(&format!("    \"quadratics_tested\": {},\n", pb_tested));
    json.push_str(&format!("    \"linear_system_solved\": {},\n", pb_solved));
    json.push_str(&format!("    \"mult_identity_verified\": {},\n", pb_mult_ver));
    json.push_str(&format!("    \"dlog_consistency_verified\": {}\n", pb_dlog_ver));
    json.push_str("  },\n");

    // panel_c_summary
    let q127_density = panel_c
        .binomial_rows
        .last()
        .map(|r| r.support_density)
        .unwrap_or(0.0);
    json.push_str("  \"panel_c_summary\": {\n");
    json.push_str(&format!("    \"total_curves\": {},\n", panel_c.curves.len()));
    json.push_str(&format!("    \"total_frob_probes\": {},\n", panel_c.total_frob_probes));
    json.push_str(&format!("    \"total_frob_fixed\": {},\n", panel_c.total_frob_fixed));
    json.push_str(&format!("    \"binomial_primes_verified\": {},\n", panel_c.binomial_rows.len()));
    json.push_str(&format!("    \"binomial_q127_density\": {:.6},\n", q127_density));
    json.push_str(&format!("    \"mean_pb_density_all\": {:.6},\n", panel_c.mean_pb_density_all));
    json.push_str(&format!("    \"mean_pb_density_128\": {:.6},\n", panel_c.mean_pb_density_128));
    json.push_str(&format!(
        "    \"sparsity_chasm_ratio_128\": {:.3},\n",
        panel_c.mean_pb_density_128 / q127_density.max(1e-9)
    ));
    json.push_str(&format!("    \"total_pgl2_probes\": {},\n", panel_c.total_pgl2_probes));
    json.push_str(&format!(
        "    \"total_pgl2_systematic_relations\": {},\n",
        panel_c.total_pgl2_systematic_relations
    ));
    json.push_str(&format!(
        "    \"total_pgl2_cardinality_preserved\": {},\n",
        panel_c.total_pgl2_cardinality_preserved
    ));
    json.push_str(&format!("    \"pooled_pgl2_fb_hits\": {},\n", panel_c.pooled_pgl2_fb_hits));
    json.push_str(&format!("    \"pooled_pgl2_fb_expected\": {:.3},\n", panel_c.pooled_pgl2_fb_expected));
    json.push_str(&format!("    \"pooled_pgl2_fb_z\": {:.4},\n", panel_c.pooled_pgl2_fb_z));
    json.push_str(&format!(
        "    \"max_band_pgl2_fb_abs_z\": {:.4},\n",
        panel_c.max_band_pgl2_fb_abs_z
    ));
    json.push_str(&format!("    \"total_s3_base_hits\": {},\n", panel_c.total_s3_base_hits));
    json.push_str(&format!("    \"total_s3_pinned_hits\": {},\n", panel_c.total_s3_pinned_hits));
    json.push_str(&format!("    \"pooled_s3_yield_ratio\": {:.5},\n", panel_c.pooled_s3_yield_ratio));
    json.push_str(&format!("    \"total_s3_verified_roots\": {}\n", panel_c.total_s3_verified_roots));
    json.push_str("  },\n");

    // panel_c_binomial_collapse
    json.push_str("  \"panel_c_binomial_collapse\": [\n");
    for (idx, r) in panel_c.binomial_rows.iter().enumerate() {
        let comma = if idx + 1 < panel_c.binomial_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"q\":{},\"nonzero\":{},\"total\":{},\"density\":{:.6},\"exact\":{}}}{}\n",
            r.q, r.nonzero_monomials, r.total_possible_monomials, r.support_density, r.exact_xq_minus_x, comma
        ));
    }
    json.push_str("  ],\n");

    // panel_d_summary
    json.push_str("  \"panel_d_summary\": {\n");
    json.push_str(&format!("    \"total_curves\": {},\n", panel_d.len()));
    json.push_str(&format!("    \"ec_rho_total_solves\": {},\n", pd_rho_total));
    json.push_str(&format!("    \"ec_rho_verified\": {},\n", pd_rho_ver));
    json.push_str(&format!("    \"ec_s3_ic_total_solves\": {},\n", pd_s3_total));
    json.push_str(&format!("    \"ec_s3_ic_verified\": {},\n", pd_s3_ver));
    json.push_str(&format!("    \"ec_s3_ic_loses_to_rho_curves\": {},\n", pd_s3_loses_count));
    json.push_str(&format!("    \"ec_s3_ic_verified_roots\": {},\n", pd_s3_roots_total));
    json.push_str(&format!("    \"ols_ec_rho_ops\": {},\n", fmt_ols(&ols_ec_rho)));
    json.push_str(&format!("    \"ols_ec_s3_ic_ops\": {},\n", fmt_ols(&ols_ec_s3)));
    json.push_str(&format!("    \"ols_ec_s3_ic_total_ops\": {},\n", fmt_ols(&ols_ec_s3_total)));
    json.push_str(&format!("    \"bits_20_mean_s3_loss_vs_rho\": {:.3}\n", pd_20b_mean_loss));
    json.push_str("  },\n");

    // panel_d_curves (compact per-curve rows)
    json.push_str("  \"panel_d_curves\": [\n");
    for (idx, (pc, pd)) in panel_c.curves.iter().zip(panel_d.iter()).enumerate() {
        let comma = if idx + 1 < panel_d.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"bits\":{},\"p\":{},\"order\":{},\"trace\":{},\"pb_d128\":{:.5},\"pgl2_z\":{:.3},\"s3_pin_ratio\":{:.4},\"rho_ops\":{:.2},\"rho_us\":{:.1},\"s3_ops\":{:.2},\"s3_us\":{:.1},\"s3_loss\":{:.3}}}{}\n",
            pd.bits, pd.p, pd.order, pc.trace, pc.pb_density_128, pc.pgl2_fb_z, pc.s3_yield_ratio,
            pd.rho_mean_ops, pd.rho_mean_wall_us, pd.s3_ic_group_ops, pd.s3_ic_wall_us,
            pd.s3_loss_factor_vs_rho, comma
        ));
    }
    json.push_str("  ]\n");
    json.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(&out_path, &json).expect("failed to write results.json");

    println!(
        "Wave 79B complete in {:.3}s | Panel A: alpha_joux={:.4} vs alpha_fq_rho={:.4} (29b speedup: {:.2}x ops, {:.2}x wall) | Panel B: {}/{} BGJT verified | Panel C: {}/{} Frob fixed, P_B(128)={:.5}, PGL2 rels={}, Z={:.3}, S3_pin={:.4}x | Panel D: alpha_ec_rho={:.4} vs alpha_ec_s3={:.4} ({}/{} S3 loses)",
        wall_s,
        ols_joux_cold.slope,
        ols_fq_rho.slope,
        top_row.ops_speedup_vs_rho,
        top_row.wall_speedup_vs_rho,
        pb_dlog_ver,
        pb_tested,
        panel_c.total_frob_fixed,
        panel_c.total_frob_probes,
        panel_c.mean_pb_density_128,
        panel_c.total_pgl2_systematic_relations,
        panel_c.pooled_pgl2_fb_z,
        panel_c.pooled_s3_yield_ratio,
        ols_ec_rho.slope,
        ols_ec_s3_total.slope,
        pd_s3_loses_count,
        panel_d.len()
    );
}
