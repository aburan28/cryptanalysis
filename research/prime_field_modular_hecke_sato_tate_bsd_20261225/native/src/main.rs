#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use prime_modular_hecke_bsd::{
    harvest_80_curves, parse_seed_config, run_panel1, run_panel2, run_panel3, run_panel4,
    Panel1Report, Panel2Report, Panel3Report, Panel4Report,
};

fn fmt_f64(v: f64) -> String {
    if v.is_finite() {
        format!("{:.6}", v)
    } else {
        "0.0".to_string()
    }
}

fn serialize_results_json(
    p1: &Panel1Report,
    p2: &Panel2Report,
    p3: &Panel3Report,
    p4: &Panel4Report,
    total_wall_s: f64,
) -> String {
    let mut s = String::with_capacity(65536);
    s.push_str("{\n");
    s.push_str("  \"study_id\": \"PRIME-MODULAR-FORM-HECKE-SATO-TATE-BSD-RANK-20261225\",\n");
    s.push_str("  \"expspec_id\": \"EXP-PMHF-001\",\n");
    s.push_str(&format!("  \"total_wall_s\": {},\n", fmt_f64(total_wall_s)));

    // Panel 1
    s.push_str("  \"panel1_modularity_sato_tate\": {\n");
    s.push_str(&format!("    \"modularity_primes_tested\": {},\n", p1.modularity_primes_tested));
    s.push_str(&format!("    \"modularity_exact_matches\": {},\n", p1.modularity_exact_matches));
    s.push_str(&format!("    \"hecke_coprime_pairs_tested\": {},\n", p1.hecke_coprime_pairs_tested));
    s.push_str(&format!("    \"hecke_coprime_exact_matches\": {},\n", p1.hecke_coprime_exact_matches));
    s.push_str(&format!("    \"hecke_prime_sq_tested\": {},\n", p1.hecke_prime_sq_tested));
    s.push_str(&format!("    \"hecke_prime_sq_exact_matches\": {},\n", p1.hecke_prime_sq_exact_matches));
    s.push_str(&format!("    \"bad_prime_11_sq_holds\": {},\n", p1.bad_prime_11_sq_holds));
    s.push_str(&format!("    \"cm_vs_noncm_zero_spike_z\": {},\n", fmt_f64(p1.cm_vs_noncm_zero_spike_z)));
    s.push_str(&format!("    \"cm_vs_noncm_ks_gap\": {},\n", fmt_f64(p1.cm_vs_noncm_ks_gap)));
    s.push_str("    \"first_12_primes_sample\": [");
    for (i, &(p, ap, np)) in p1.first_12_primes_sample.iter().enumerate() {
        if i > 0 { s.push_str(", "); }
        s.push_str(&format!("{{\"p\": {}, \"a_p\": {}, \"n_p\": {}}}", p, ap, np));
    }
    s.push_str("],\n");
    s.push_str("    \"sato_tate_curves\": [\n");
    for (i, st) in p1.sato_tate_curves.iter().enumerate() {
        let comma = if i + 1 < p1.sato_tate_curves.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"label\": \"{}\", \"rank\": {}, \"is_cm\": {}, \"num_primes\": {}, \"ks_vs_sato_tate\": {}, \"ks_abs_vs_sato_tate\": {}, \"moment_x2\": {}, \"moment_x4\": {}, \"zero_trace_frac\": {}, \"mean_x\": {}}}{}\n",
            st.label, st.rank, st.is_cm, st.num_primes,
            fmt_f64(st.ks_vs_sato_tate), fmt_f64(st.ks_abs_vs_sato_tate), fmt_f64(st.moment_x2), fmt_f64(st.moment_x4),
            fmt_f64(st.zero_trace_frac), fmt_f64(st.mean_x), comma
        ));
    }
    s.push_str("    ]\n");
    s.push_str("  },\n");

    // Panel 2
    s.push_str("  \"panel2_planted_height_cliff\": {\n");
    s.push_str(&format!("    \"height_quad_c\": {},\n", fmt_f64(p2.height_quad_c)));
    s.push_str(&format!("    \"height_quad_d\": {},\n", fmt_f64(p2.height_quad_d)));
    s.push_str(&format!("    \"height_quad_r2\": {},\n", fmt_f64(p2.height_quad_r2)));
    s.push_str(&format!("    \"cliff_first_fail_k_16b\": {},\n", p2.cliff_first_fail_k_16b));
    s.push_str(&format!("    \"cliff_first_fail_k_20b\": {},\n", p2.cliff_first_fail_k_20b));
    s.push_str(&format!("    \"cliff_first_fail_k_24b\": {},\n", p2.cliff_first_fail_k_24b));
    s.push_str(&format!("    \"planted_tiny_total\": {},\n", p2.planted_tiny_total));
    s.push_str(&format!("    \"planted_tiny_recovered\": {},\n", p2.planted_tiny_recovered));
    s.push_str(&format!("    \"min_tiny_speedup\": {},\n", fmt_f64(p2.min_tiny_speedup)));
    s.push_str(&format!("    \"median_tiny_speedup\": {},\n", fmt_f64(p2.median_tiny_speedup)));
    s.push_str(&format!("    \"max_tiny_speedup\": {},\n", fmt_f64(p2.max_tiny_speedup)));
    s.push_str("    \"primes_37a1\": [");
    for (i, &(b, p, n)) in p2.primes_37a1.iter().enumerate() {
        if i > 0 { s.push_str(", "); }
        s.push_str(&format!("{{\"bits\": {}, \"p\": {}, \"n_order\": {}}}", b, p, n));
    }
    s.push_str("],\n");
    s.push_str("    \"height_sweep_37a1\": [\n");
    for (i, r) in p2.height_sweep_37a1.iter().enumerate() {
        let comma = if i + 1 < p2.height_sweep_37a1.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"k\": {}, \"num_bits\": {}, \"den_bits\": {}, \"naive_height_bits\": {}, \"lifted_16b\": {}, \"lifted_20b\": {}, \"lifted_24b\": {}}}{}\n",
            r.k, r.num_bits, r.den_bits, fmt_f64(r.naive_height_bits), r.lifted_16b, r.lifted_20b, r.lifted_24b, comma
        ));
    }
    s.push_str("    ],\n");
    s.push_str("    \"planted_controls\": [\n");
    for (i, r) in p2.planted_controls.iter().enumerate() {
        let comma = if i + 1 < p2.planted_controls.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"curve_label\": \"{}\", \"rank\": {}, \"prime_bits\": {}, \"p\": {}, \"n_order\": {}, \"target_desc\": \"{}\", \"height_bits\": {}, \"threshold_bits\": {}, \"lift_recovered\": {}, \"lift_ops30\": {}, \"rho_verified\": {}, \"rho_ops30\": {}, \"speedup_vs_rho\": {}}}{}\n",
            r.curve_label, r.rank, r.prime_bits, r.p, r.n_order, r.target_desc,
            fmt_f64(r.height_bits), fmt_f64(r.threshold_bits), r.lift_recovered,
            r.lift_ops30, r.rho_verified, r.rho_ops30, fmt_f64(r.speedup_vs_rho), comma
        ));
    }
    s.push_str("    ]\n");
    s.push_str("  },\n");

    // Panel 3
    s.push_str("  \"panel3_cold_audit\": {\n");
    s.push_str(&format!("    \"total_curves\": {},\n", p3.total_curves));
    s.push_str(&format!("    \"total_cold_lift_targets\": {},\n", p3.total_cold_lift_targets));
    s.push_str(&format!("    \"total_cold_lifts\": {},\n", p3.total_cold_lifts));
    s.push_str(&format!("    \"overall_cold_lift_rate\": {},\n", fmt_f64(p3.overall_cold_lift_rate)));
    s.push_str(&format!("    \"total_leakage_targets\": {},\n", p3.total_leakage_targets));
    s.push_str(&format!("    \"max_abs_auc_dev\": {},\n", fmt_f64(p3.max_abs_auc_dev)));
    s.push_str(&format!("    \"max_mi_bc_bits\": {},\n", fmt_f64(p3.max_mi_bc_bits)));
    s.push_str("    \"family_cold_lifts\": [\n");
    for (i, r) in p3.family_cold_lifts.iter().enumerate() {
        let comma = if i + 1 < p3.family_cold_lifts.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"family\": \"{}\", \"rank\": {}, \"targets_tested\": {}, \"valid_lifts\": {}, \"lift_rate\": {}}}{}\n",
            r.family, r.rank, r.targets_tested, r.valid_lifts, fmt_f64(r.lift_rate), comma
        ));
    }
    s.push_str("    ],\n");
    s.push_str("    \"leakage_metrics\": [\n");
    for (i, r) in p3.leakage_metrics.iter().enumerate() {
        let comma = if i + 1 < p3.leakage_metrics.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"feature\": \"{}\", \"target_bit\": \"{}\", \"auc\": {}, \"mi_bc_bits\": {}}}{}\n",
            r.feature, r.target_bit, fmt_f64(r.auc), fmt_f64(r.mi_bc_bits), comma
        ));
    }
    s.push_str("    ]\n");
    s.push_str("  },\n");

    // Panel 4
    s.push_str("  \"panel4_ecdlp_benchmarks\": {\n");
    s.push_str(&format!("    \"total_rho_solves\": {},\n", p4.total_rho_solves));
    s.push_str(&format!("    \"total_rho_verified\": {},\n", p4.total_rho_verified));
    s.push_str(&format!("    \"total_s3_solves\": {},\n", p4.total_s3_solves));
    s.push_str(&format!("    \"total_s3_verified\": {},\n", p4.total_s3_verified));
    s.push_str(&format!("    \"total_s3_roots_verified\": {},\n", p4.total_s3_roots_verified));
    s.push_str(&format!("    \"rho_beats_s3_count\": {},\n", p4.rho_beats_s3_count));
    s.push_str(&format!("    \"max_abs_welch_z\": {},\n", fmt_f64(p4.max_abs_welch_z)));
    s.push_str(&format!("    \"corr_rank_vs_s_rho\": {},\n", fmt_f64(p4.corr_rank_vs_s_rho)));
    s.push_str(&format!("    \"corr_abs_xp_vs_s_rho\": {},\n", fmt_f64(p4.corr_abs_xp_vs_s_rho)));
    s.push_str("    \"family_summaries\": [\n");
    for (i, f) in p4.family_summaries.iter().enumerate() {
        let comma = if i + 1 < p4.family_summaries.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"family\": \"{}\", \"rank\": {}, \"num_curves\": {}, \"rho_solves\": {}, \"rho_verified\": {}, \"s3_solves\": {}, \"s3_verified\": {}, \"rho_gae_ols_slope\": {}, \"rho_gae_ols_ci_lo\": {}, \"rho_gae_ols_ci_hi\": {}, \"rho_gae_ols_r2\": {}, \"s3_ops30_ols_slope\": {}, \"mean_s_rho\": {}, \"std_s_rho\": {}, \"ratio_vs_cold_random\": {}, \"mean_s3_over_rho_ops30\": {}}}{}\n",
            f.family, f.rank, f.num_curves, f.rho_solves, f.rho_verified, f.s3_solves, f.s3_verified,
            fmt_f64(f.rho_gae_ols_slope), fmt_f64(f.rho_gae_ols_ci_lo), fmt_f64(f.rho_gae_ols_ci_hi),
            fmt_f64(f.rho_gae_ols_r2), fmt_f64(f.s3_ops30_ols_slope),
            fmt_f64(f.mean_s_rho), fmt_f64(f.std_s_rho), fmt_f64(f.ratio_vs_cold_random),
            fmt_f64(f.mean_s3_over_rho_ops30), comma
        ));
    }
    s.push_str("    ],\n");
    s.push_str("    \"pairwise_z\": [\n");
    for (i, z) in p4.pairwise_z.iter().enumerate() {
        let comma = if i + 1 < p4.pairwise_z.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"fam_a\": \"{}\", \"fam_b\": \"{}\", \"mean_a\": {}, \"mean_b\": {}, \"ratio_a_over_b\": {}, \"welch_z\": {}}}{}\n",
            z.fam_a, z.fam_b, fmt_f64(z.mean_a), fmt_f64(z.mean_b), fmt_f64(z.ratio_a_over_b), fmt_f64(z.welch_z), comma
        ));
    }
    s.push_str("    ],\n");
    s.push_str("    \"curve_rows\": [\n");
    for (i, r) in p4.curve_rows.iter().enumerate() {
        let comma = if i + 1 < p4.curve_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"family\": \"{}\", \"rank\": {}, \"subgroup_bits\": {}, \"p\": {}, \"n_order\": {}, \"xp\": {}, \"rho_mean_gae\": {}, \"rho_mean_ops30\": {}, \"rho_mean_s\": {}, \"rho_mean_ms\": {}, \"rho_verified\": {}, \"s3_gae\": {}, \"s3_ops30\": {}, \"s3_ms\": {}, \"s3_verified\": {}, \"s3_roots_verified\": {}, \"rho_beats_s3\": {}}}{}\n",
            r.family, r.rank, r.subgroup_bits, r.p, r.n_order, fmt_f64(r.xp),
            fmt_f64(r.rho_mean_gae), fmt_f64(r.rho_mean_ops30), fmt_f64(r.rho_mean_s), fmt_f64(r.rho_mean_ms),
            r.rho_verified, r.s3_gae, r.s3_ops30, fmt_f64(r.s3_ms), r.s3_verified, r.s3_roots_verified, r.rho_beats_s3, comma
        ));
    }
    s.push_str("    ]\n");
    s.push_str("  }\n");
    s.push_str("}\n");
    s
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
            other => panic!("unknown arg: {}", other),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty(), "--seeds is required");
    assert!(!out_path.is_empty(), "--out is required");

    let t0 = Instant::now();
    let seeds_json = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");
    let cfg = parse_seed_config(&seeds_json);

    let p1 = run_panel1(&cfg);
    eprintln!(
        "[Panel 1] modularity {}/{}, Hecke coprime {}/{}, p^2 {}/{}, CM vs non-CM Z={:.2}",
        p1.modularity_exact_matches,
        p1.modularity_primes_tested,
        p1.hecke_coprime_exact_matches,
        p1.hecke_coprime_pairs_tested,
        p1.hecke_prime_sq_exact_matches,
        p1.hecke_prime_sq_tested,
        p1.cm_vs_noncm_zero_spike_z
    );

    let p2 = run_panel2(&cfg);
    eprintln!(
        "[Panel 2] 37a1 height R^2={:.5} (c={:.4}), cliffs k=({},{},{}), tiny lifts {}/{} (speedup {:.1}x..{:.1}x)",
        p2.height_quad_r2,
        p2.height_quad_c,
        p2.cliff_first_fail_k_16b,
        p2.cliff_first_fail_k_20b,
        p2.cliff_first_fail_k_24b,
        p2.planted_tiny_recovered,
        p2.planted_tiny_total,
        p2.min_tiny_speedup,
        p2.max_tiny_speedup
    );

    let cohort = harvest_80_curves(&cfg);
    let p3 = run_panel3(&cfg, &cohort);
    eprintln!(
        "[Panel 3] cold lifts {}/{} ({:.5}%), leakage 16k max|AUC-0.5|={:.5}, max MI_bc={:.6} bits",
        p3.total_cold_lifts,
        p3.total_cold_lift_targets,
        p3.overall_cold_lift_rate * 100.0,
        p3.max_abs_auc_dev,
        p3.max_mi_bc_bits
    );

    let p4 = run_panel4(&cfg, &cohort);
    eprintln!(
        "[Panel 4] rho {}/{}, S3 {}/{} ({} roots), rho>S3 {}/80, max|Z|={:.3}, corr(r,S)={:.3}",
        p4.total_rho_verified,
        p4.total_rho_solves,
        p4.total_s3_verified,
        p4.total_s3_solves,
        p4.total_s3_roots_verified,
        p4.rho_beats_s3_count,
        p4.max_abs_welch_z,
        p4.corr_rank_vs_s_rho
    );

    let total_wall_s = t0.elapsed().as_secs_f64();
    let json = serialize_results_json(&p1, &p2, &p3, &p4, total_wall_s);
    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(&out_path, json).expect("failed to write results.json");
    eprintln!("[Done] total_wall_s={:.3}s -> {}", total_wall_s, out_path);
}
