#![forbid(unsafe_code)]

//! CLI runner for Wave 63D (`PRIME-KUPERBERG-COLLIMATION-PHASE-BARRIER-20261225`).
//! Usage: prime_kuperberg_collim --seeds <SEEDS.json> --out <results.json>

use prime_kuperberg_collim::{
    generate_even_order_curves, generate_prime_order_curves, run_panel1a, run_panel1b, run_panel2,
    run_panel3, OlsFit, SeedsManifest,
};
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn fmt_ols(f: &OlsFit) -> String {
    format!(
        "{{\"slope\":{:.6},\"intercept\":{:.6},\"r_squared\":{:.6},\"ci95_low\":{:.6},\"ci95_high\":{:.6},\"n\":{}}}",
        f.slope, f.intercept, f.r_squared, f.ci95_low, f.ci95_high, f.n
    )
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = None;
    let mut out_path = None;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = args.get(i).cloned();
            }
            "--out" => {
                i += 1;
                out_path = args.get(i).cloned();
            }
            other => {
                eprintln!("Unknown argument: {}", other);
                std::process::exit(2);
            }
        }
        i += 1;
    }
    let seeds_path = seeds_path.expect("--seeds <path> required");
    let out_path = out_path.expect("--out <path> required");

    let t_total = Instant::now();
    let seeds_src = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");
    let seeds = SeedsManifest::from_json_str(&seeds_src).expect("failed to parse SEEDS.json");

    let t1a = Instant::now();
    let p1a = run_panel1a(&seeds);
    let p1a_ms = t1a.elapsed().as_secs_f64() * 1000.0;

    let t1b = Instant::now();
    let p1b = run_panel1b(&seeds);
    let p1b_ms = t1b.elapsed().as_secs_f64() * 1000.0;

    let t_gen = Instant::now();
    let prime_curves =
        generate_prime_order_curves(&seeds.p2_prime_curve_bits, seeds.stream_p2_prime_curves);
    let even_curves =
        generate_even_order_curves(&seeds.p2_even_curve_bits, seeds.stream_p2_even_curves);
    let gen_ms = t_gen.elapsed().as_secs_f64() * 1000.0;

    let t2 = Instant::now();
    let p2 = run_panel2(&seeds, &prime_curves, &even_curves);
    let p2_ms = t2.elapsed().as_secs_f64() * 1000.0;

    let t3 = Instant::now();
    let p3 = run_panel3(&seeds, &prime_curves);
    let p3_ms = t3.elapsed().as_secs_f64() * 1000.0;

    let total_s = t_total.elapsed().as_secs_f64();

    // Serialize complete JSON report
    let mut j = String::with_capacity(65536);
    j.push_str("{\n");
    j.push_str(&format!("  \"study_id\": \"{}\",\n", seeds.study_id));
    j.push_str(&format!("  \"master_seed\": {},\n", seeds.master_seed));
    j.push_str(&format!(
        "  \"timings_ms\": {{\"panel1a\":{:.2},\"panel1b\":{:.2},\"curve_gen\":{:.2},\"panel2\":{:.2},\"panel3\":{:.2},\"total_s\":{:.4}}},\n",
        p1a_ms, p1b_ms, gen_ms, p2_ms, p3_ms, total_s
    ));

    // Panel 1A
    j.push_str("  \"panel1a_kuperberg\": {\n");
    j.push_str(&format!(
        "    \"total_single_bit_trials\": {},\n    \"total_single_bit_exact\": {},\n",
        p1a.total_single_bit_trials, p1a.total_single_bit_exact
    ));
    j.push_str(&format!(
        "    \"total_full_s_trials\": {},\n    \"total_full_s_exact\": {},\n",
        p1a.total_full_s_trials, p1a.total_full_s_exact
    ));
    j.push_str(&format!("    \"max_phase_err\": {:.3e},\n", p1a.max_phase_err));
    j.push_str(&format!(
        "    \"ols_log2q_vs_b\": {},\n",
        fmt_ols(&p1a.ols_log2q_vs_b)
    ));
    j.push_str(&format!(
        "    \"ols_log2q_vs_sqrt_b\": {},\n",
        fmt_ols(&p1a.ols_log2q_vs_sqrt_b)
    ));
    j.push_str(&format!("    \"speedup_b24\": {:.4},\n", p1a.speedup_b24));
    j.push_str(&format!("    \"speedup_b28\": {:.4},\n", p1a.speedup_b28));
    j.push_str("    \"single_bit_rows\": [\n");
    for (idx, r) in p1a.single_bit_rows.iter().enumerate() {
        let comma = if idx + 1 < p1a.single_bit_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "      {{\"b\":{},\"trials\":{},\"exact_matches\":{},\"mean_queries\":{:.3},\"median_queries\":{:.1},\"mean_cnots\":{:.3},\"birthday_bound\":{:.1},\"speedup_vs_birthday\":{:.4},\"max_phase_err\":{:.3e}}}{}\n",
            r.b, r.trials, r.exact_matches, r.mean_queries, r.median_queries, r.mean_cnots, r.birthday_bound, r.speedup_vs_birthday, r.max_phase_err, comma
        ));
    }
    j.push_str("    ],\n");
    j.push_str("    \"full_s_rows\": [\n");
    for (idx, r) in p1a.full_s_rows.iter().enumerate() {
        let comma = if idx + 1 < p1a.full_s_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "      {{\"b\":{},\"trials\":{},\"exact_recoveries\":{},\"mean_total_queries\":{:.2},\"max_phase_err\":{:.3e}}}{}\n",
            r.b, r.trials, r.exact_recoveries, r.mean_total_queries, r.max_phase_err, comma
        ));
    }
    j.push_str("    ]\n  },\n");

    // Panel 1B
    j.push_str("  \"panel1b_wagner\": {\n");
    j.push_str(&format!(
        "    \"total_trials\": {},\n    \"total_exact\": {},\n",
        p1b.total_trials, p1b.total_exact
    ));
    j.push_str(&format!(
        "    \"total_level1_checked\": {},\n    \"total_level1_inherited\": {},\n",
        p1b.total_level1_checked, p1b.total_level1_inherited
    ));
    j.push_str(&format!(
        "    \"ols_ops_vs_b\": {},\n",
        fmt_ols(&p1b.ols_ops_vs_b)
    ));
    j.push_str("    \"rows\": [\n");
    for (idx, r) in p1b.rows.iter().enumerate() {
        let comma = if idx + 1 < p1b.rows.len() { "," } else { "" };
        j.push_str(&format!(
            "      {{\"b\":{},\"m\":{},\"trials\":{},\"exact_solutions\":{},\"level1_checked\":{},\"level1_inherited\":{},\"mean_ops\":{:.2},\"birthday_bound\":{:.1},\"speedup_vs_birthday\":{:.4}}}{}\n",
            r.b, r.m, r.trials, r.exact_solutions, r.level1_pairs_checked, r.level1_pairs_inherited, r.mean_ops, r.birthday_bound, r.speedup_vs_birthday, comma
        ));
    }
    j.push_str("    ]\n  },\n");

    // Panel 2
    j.push_str("  \"panel2_scalar_collimation\": {\n");
    j.push_str(&format!(
        "    \"even_control_curves\": {},\n    \"even_control_targets\": {},\n    \"even_control_exact_parity\": {},\n    \"even_control_mean_mi\": {:.6},\n    \"even_control_nontrivial_kernel_curves\": {},\n",
        p2.even_control_curves, p2.even_control_targets, p2.even_control_exact_parity, p2.even_control_mean_mi, p2.even_control_nontrivial_kernel_curves
    ));
    j.push_str(&format!(
        "    \"prime_curves_count\": {},\n    \"prime_total_two_torsion\": {},\n    \"prime_bijectivity_passed\": {},\n    \"prime_bijectivity_total\": {},\n    \"max_abs_pooled_z\": {:.6},\n",
        p2.prime_curves_count, p2.prime_total_two_torsion, p2.prime_bijectivity_passed, p2.prime_bijectivity_total, p2.max_abs_pooled_z
    ));
    j.push_str("    \"pooled_metrics\": [\n");
    for (idx, m) in p2.pooled_metrics.iter().enumerate() {
        let comma = if idx + 1 < p2.pooled_metrics.len() { "," } else { "" };
        j.push_str(&format!(
            "      {{\"name\":\"{}\",\"observed\":{:.8},\"perm_mean\":{:.8},\"perm_std\":{:.8},\"pooled_z\":{:.6},\"empirical_p\":{:.6}}}{}\n",
            m.name, m.observed, m.perm_mean, m.perm_std, m.pooled_z, m.empirical_p, comma
        ));
    }
    j.push_str("    ],\n");
    j.push_str("    \"curve_rows\": [\n");
    for (idx, r) in p2.curve_rows.iter().enumerate() {
        let comma = if idx + 1 < p2.curve_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "      {{\"index\":{},\"bits\":{},\"p\":{},\"order\":{},\"two_torsion\":{},\"bij_passed\":{},\"bij_total\":{},\"mean_mi_parity\":{:.6},\"mean_abs_lsb_r\":{:.6},\"mean_fwht_parity_energy\":{:.6},\"max_fwht_norm\":{:.6}}}{}\n",
            r.index, r.bits, r.p, r.order, r.two_torsion_count, r.bijectivity_checks_passed, r.bijectivity_checks_total, r.mean_mi_parity, r.mean_abs_lsb_r, r.mean_fwht_parity_energy, r.max_fwht_norm, comma
        ));
    }
    j.push_str("    ]\n  },\n");

    // Panel 3
    j.push_str("  \"panel3_x_lsb_collimation\": {\n");
    j.push_str(&format!(
        "    \"total_matched_pairs\": {},\n    \"max_abs_z_vs_unif\": {:.6},\n    \"max_abs_z_vs_ctrl\": {:.6},\n",
        p3.total_matched_pairs, p3.max_abs_z_vs_unif, p3.max_abs_z_vs_ctrl
    ));
    j.push_str("    \"lsb_rows\": [\n");
    for (idx, r) in p3.lsb_rows.iter().enumerate() {
        let comma = if idx + 1 < p3.lsb_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "      {{\"m\":{},\"total_pairs\":{},\"diff_hits\":{},\"sum_hits\":{},\"ctrl_diff_hits\":{},\"ctrl_sum_hits\":{},\"emp_p_diff\":{:.8},\"emp_p_sum\":{:.8},\"ctrl_p_diff\":{:.8},\"ctrl_p_sum\":{:.8},\"uniform_p\":{:.8},\"z_diff_vs_unif\":{:.6},\"z_sum_vs_unif\":{:.6},\"z_diff_vs_ctrl\":{:.6},\"z_sum_vs_ctrl\":{:.6}}}{}\n",
            r.m, r.total_pairs, r.diff_hits, r.sum_hits, r.ctrl_diff_hits, r.ctrl_sum_hits, r.emp_p_diff, r.emp_p_sum, r.ctrl_p_diff, r.ctrl_p_sum, r.uniform_p, r.z_diff_vs_unif, r.z_sum_vs_unif, r.z_diff_vs_ctrl, r.z_sum_vs_ctrl, comma
        ));
    }
    j.push_str("    ],\n");
    j.push_str(&format!(
        "    \"total_cold_targets\": {},\n    \"rho_verified_count\": {},\n    \"collim_verified_count\": {},\n    \"strict_verified_count\": {},\n",
        p3.total_cold_targets, p3.rho_verified_count, p3.collim_verified_count, p3.strict_verified_count
    ));
    j.push_str(&format!(
        "    \"ols_rho_ops30\": {},\n    \"ols_collim_ops30\": {},\n    \"ols_strict_ops30\": {},\n",
        fmt_ols(&p3.ols_rho_ops30), fmt_ols(&p3.ols_collim_ops30), fmt_ols(&p3.ols_strict_ops30)
    ));
    j.push_str(&format!(
        "    \"mean_ratio_collim_vs_rho_ops30\": {:.6},\n    \"mean_ratio_strict_vs_rho_ops30\": {:.6},\n    \"max_rho_peak_bytes\": {},\n    \"max_collim_peak_bytes\": {},\n",
        p3.mean_ratio_collim_vs_rho_ops30, p3.mean_ratio_strict_vs_rho_ops30, p3.max_rho_peak_bytes, p3.max_collim_peak_bytes
    ));
    j.push_str("    \"cold_rows\": [\n");
    for (idx, r) in p3.cold_rows.iter().enumerate() {
        let comma = if idx + 1 < p3.cold_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "      {{\"curve_index\":{},\"target_index\":{},\"bits\":{},\"order\":{},\"rho_ec_ops\":{},\"rho_ops30\":{},\"rho_wall_ms\":{:.4},\"rho_peak_bytes\":{},\"rho_verified\":{},\"collim_ec_ops\":{},\"collim_ops30\":{},\"collim_wall_ms\":{:.4},\"collim_peak_bytes\":{},\"collim_verified\":{},\"strict_ec_ops\":{},\"strict_ops30\":{},\"strict_wall_ms\":{:.4},\"strict_peak_bytes\":{},\"strict_verified\":{}}}{}\n",
            r.curve_index, r.target_index, r.bits, r.order, r.rho_ec_ops, r.rho_ops30, r.rho_wall_ms, r.rho_peak_bytes, r.rho_verified, r.collim_ec_ops, r.collim_ops30, r.collim_wall_ms, r.collim_peak_bytes, r.collim_verified, r.strict_ec_ops, r.strict_ops30, r.strict_wall_ms, r.strict_peak_bytes, r.strict_verified, comma
        ));
    }
    j.push_str("    ]\n  }\n}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(&out_path, j).expect("failed to write results.json");

    eprintln!(
        "Wave 63D complete in {:.3}s | P1A Kuperberg: {}/{} (slope={:.4}, b28_speedup={:.2}x) | P1B Wagner: {}/{} (slope={:.4}) | P2 max|Z|={:.3} | P3 max|Z|_unif={:.3}, max|Z|_ctrl={:.3}, cold={}/{} (collim/rho={:.2}x, strict/rho={:.2}x)",
        total_s,
        p1a.total_single_bit_exact,
        p1a.total_single_bit_trials,
        p1a.ols_log2q_vs_b.slope,
        p1a.speedup_b28,
        p1b.total_exact,
        p1b.total_trials,
        p1b.ols_ops_vs_b.slope,
        p2.max_abs_pooled_z,
        p3.max_abs_z_vs_unif,
        p3.max_abs_z_vs_ctrl,
        p3.collim_verified_count,
        p3.total_cold_targets,
        p3.mean_ratio_collim_vs_rho_ops30,
        p3.mean_ratio_strict_vs_rho_ops30
    );
}
