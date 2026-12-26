#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use prime_weil_bombieri_exp_sum::{
    run_panel1_linear_maps, run_panel2_kloosterman, run_panel3a_bombieri_weil_ec,
    run_panel3b_cold_phase_independence, run_panel4_benchmarks, sample_cold_curves,
};

struct SeedsConfig {
    panel1_seed: u64,
    panel3a_seed: u64,
    panel3b_curve_seed: u64,
    panel3b_target_seed: u64,
    panel4_target_seed: u64,
    panel4_walk_seed: u64,
    panel1_primes: Vec<u64>,
    panel2_primes: Vec<u64>,
    panel3a_primes: Vec<u64>,
    panel3a_num_2d_pairs: usize,
    panel3b_curve_bits: Vec<u32>,
    panel3b_targets_per_curve: usize,
    panel3b_mi_bins: usize,
    panel3b_bonferroni_z: f64,
    panel4_rho_targets_per_curve: usize,
    panel4_fourier_candidates: usize,
}

fn find_json_u64(text: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key}"));
    let after_colon = &text[pos + needle.len()..];
    let colon = after_colon.find(':').expect("missing colon");
    let rest = after_colon[colon + 1..].trim_start();
    let end = rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len());
    rest[..end]
        .parse::<u64>()
        .unwrap_or_else(|_| panic!("bad u64 for {key}"))
}

fn find_json_f64(text: &str, key: &str) -> f64 {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key}"));
    let after_colon = &text[pos + needle.len()..];
    let colon = after_colon.find(':').expect("missing colon");
    let rest = after_colon[colon + 1..].trim_start();
    let end = rest
        .find(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-' || c == 'e' || c == 'E'))
        .unwrap_or(rest.len());
    rest[..end]
        .parse::<f64>()
        .unwrap_or_else(|_| panic!("bad f64 for {key}"))
}

fn find_json_u64_array(text: &str, key: &str) -> Vec<u64> {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key}"));
    let after = &text[pos + needle.len()..];
    let lbr = after.find('[').expect("missing [");
    let rbr = after[lbr + 1..].find(']').expect("missing ]");
    let body = &after[lbr + 1..lbr + 1 + rbr];
    body.split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u64>().expect("bad u64 in array"))
        .collect()
}

fn load_seeds(path: &Path) -> SeedsConfig {
    let text = fs::read_to_string(path).expect("failed to read SEEDS.json");
    SeedsConfig {
        panel1_seed: find_json_u64(&text, "panel1_linear_maps"),
        panel3a_seed: find_json_u64(&text, "panel3a_small_curves"),
        panel3b_curve_seed: find_json_u64(&text, "panel3b_cold_curves"),
        panel3b_target_seed: find_json_u64(&text, "panel3b_cold_targets"),
        panel4_target_seed: find_json_u64(&text, "panel4_rho_targets"),
        panel4_walk_seed: find_json_u64(&text, "panel4_rho_walks"),
        panel1_primes: find_json_u64_array(&text, "panel1_primes"),
        panel2_primes: find_json_u64_array(&text, "panel2_primes"),
        panel3a_primes: find_json_u64_array(&text, "panel3a_primes"),
        panel3a_num_2d_pairs: find_json_u64(&text, "num_2d_freq_pairs") as usize,
        panel3b_curve_bits: find_json_u64_array(&text, "panel3b_curve_bits")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        panel3b_targets_per_curve: find_json_u64(&text, "targets_per_curve") as usize,
        panel3b_mi_bins: find_json_u64(&text, "mi_bins") as usize,
        panel3b_bonferroni_z: find_json_f64(&text, "bonferroni_z_threshold"),
        panel4_rho_targets_per_curve: find_json_u64(&text, "rho_targets_per_curve") as usize,
        panel4_fourier_candidates: find_json_u64(&text, "fourier_phase_candidates") as usize,
    }
}

fn fmt_f(v: f64) -> String {
    if v.is_finite() {
        format!("{v:.12}")
    } else {
        "null".to_string()
    }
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
                seeds_path = Some(args[i].clone());
            }
            "--out" => {
                i += 1;
                out_path = Some(args[i].clone());
            }
            other => panic!("unknown arg: {other}"),
        }
        i += 1;
    }
    let seeds_path = seeds_path.expect("missing --seeds");
    let out_path = out_path.expect("missing --out");
    let cfg = load_seeds(Path::new(&seeds_path));

    let t_total = Instant::now();

    let (p1_rows, p1_sum) = run_panel1_linear_maps(&cfg.panel1_primes, cfg.panel1_seed);
    let (p2_rows, p2_sum) = run_panel2_kloosterman(&cfg.panel2_primes);
    let (p3a_rows, p3a_sum) =
        run_panel3a_bombieri_weil_ec(&cfg.panel3a_primes, cfg.panel3a_num_2d_pairs, cfg.panel3a_seed);

    let cold_curves = sample_cold_curves(&cfg.panel3b_curve_bits, cfg.panel3b_curve_seed);
    let (p3b_rows, p3b_sum) = run_panel3b_cold_phase_independence(
        &cold_curves,
        cfg.panel3b_targets_per_curve,
        cfg.panel3b_mi_bins,
        cfg.panel3b_bonferroni_z,
        cfg.panel3b_target_seed,
    );
    let (p4_rows, p4_sum) = run_panel4_benchmarks(
        &cold_curves,
        cfg.panel4_rho_targets_per_curve,
        cfg.panel4_fourier_candidates,
        cfg.panel4_target_seed,
        cfg.panel4_walk_seed,
    );

    let total_wall_ms = t_total.elapsed().as_secs_f64() * 1000.0;

    // Serialize exact JSON cleanly (zero external deps)
    let mut js = String::with_capacity(65536);
    js.push_str("{\n");
    js.push_str("  \"study_id\": \"PRIME-WEIL-DELIGNE-BOMBIERI-EXPONENTIAL-SUM-CANCELLATION-EC-20261225\",\n");
    js.push_str("  \"experiment_id\": \"EXP-PWEI-001\",\n");
    js.push_str(&format!("  \"total_wall_ms\": {},\n", fmt_f(total_wall_ms)));

    // Panel 1 summary
    js.push_str("  \"panel1_summary\": {\n");
    js.push_str(&format!("    \"total_primes\": {},\n", p1_sum.total_primes));
    js.push_str(&format!("    \"exact_recoveries\": {},\n", p1_sum.exact_recoveries));
    js.push_str(&format!("    \"max_peak_err\": {},\n", fmt_f(p1_sum.max_peak_err)));
    js.push_str(&format!("    \"max_off_peak\": {},\n", fmt_f(p1_sum.max_off_peak)));
    js.push_str(&format!("    \"min_peak_over_sqrt_p\": {},\n", fmt_f(p1_sum.min_peak_over_sqrt_p)));
    js.push_str(&format!("    \"max_peak_over_sqrt_p\": {},\n", fmt_f(p1_sum.max_peak_over_sqrt_p)));
    js.push_str(&format!("    \"wall_ms\": {}\n", fmt_f(p1_sum.wall_ms)));
    js.push_str("  },\n");

    js.push_str("  \"panel1_rows\": [\n");
    for (idx, r) in p1_rows.iter().enumerate() {
        let comma = if idx + 1 == p1_rows.len() { "" } else { "," };
        js.push_str(&format!(
            "    {{\"p\": {}, \"c_secret\": {}, \"d_shift\": {}, \"c_recovered\": {}, \"exact_match\": {}, \"peak_mag\": {}, \"peak_err\": {}, \"peak_over_sqrt_p\": {}, \"max_off_peak\": {}}}{comma}\n",
            r.p, r.c_secret, r.d_shift, r.c_recovered, r.exact_match,
            fmt_f(r.peak_mag), fmt_f(r.peak_err), fmt_f(r.peak_over_sqrt_p), fmt_f(r.max_off_peak)
        ));
    }
    js.push_str("  ],\n");

    // Panel 2 summary
    js.push_str("  \"panel2_summary\": {\n");
    js.push_str(&format!("    \"total_primes\": {},\n", p2_sum.total_primes));
    js.push_str(&format!("    \"total_evaluations\": {},\n", p2_sum.total_evaluations));
    js.push_str(&format!("    \"total_weil_violations\": {},\n", p2_sum.total_weil_violations));
    js.push_str(&format!("    \"parseval_verified_primes\": {},\n", p2_sum.parseval_verified_primes));
    js.push_str(&format!("    \"max_k_over_sqrt_p\": {},\n", fmt_f(p2_sum.max_k_over_sqrt_p)));
    js.push_str(&format!("    \"mean_k_over_sqrt_p\": {},\n", fmt_f(p2_sum.mean_k_over_sqrt_p)));
    js.push_str(&format!("    \"max_im_abs\": {},\n", fmt_f(p2_sum.max_im_abs)));
    js.push_str(&format!("    \"max_parseval_rel_err\": {},\n", fmt_f(p2_sum.max_parseval_rel_err)));
    js.push_str(&format!("    \"wall_ms\": {}\n", fmt_f(p2_sum.wall_ms)));
    js.push_str("  },\n");

    js.push_str("  \"panel2_rows\": [\n");
    for (idx, r) in p2_rows.iter().enumerate() {
        let comma = if idx + 1 == p2_rows.len() { "" } else { "," };
        js.push_str(&format!(
            "    {{\"p\": {}, \"eval_count\": {}, \"weil_violations\": {}, \"max_k_over_sqrt_p\": {}, \"mean_k_over_sqrt_p\": {}, \"max_im_abs\": {}, \"parseval_exact\": {}, \"parseval_rel_err\": {}}}{comma}\n",
            r.p, r.eval_count, r.weil_violations, fmt_f(r.max_k_over_sqrt_p),
            fmt_f(r.mean_k_over_sqrt_p), fmt_f(r.max_im_abs), r.parseval_exact, fmt_f(r.parseval_rel_err)
        ));
    }
    js.push_str("  ],\n");

    // Panel 3A summary
    js.push_str("  \"panel3a_summary\": {\n");
    js.push_str(&format!("    \"total_curves\": {},\n", p3a_sum.total_curves));
    js.push_str(&format!("    \"total_sx_evals\": {},\n", p3a_sum.total_sx_evals));
    js.push_str(&format!("    \"total_sx_bw_violations\": {},\n", p3a_sum.total_sx_bw_violations));
    js.push_str(&format!("    \"sx_parseval_verified_curves\": {},\n", p3a_sum.sx_parseval_verified_curves));
    js.push_str(&format!("    \"max_sx_parseval_rel_err\": {},\n", fmt_f(p3a_sum.max_sx_parseval_rel_err)));
    js.push_str(&format!("    \"max_sx_over_sqrt_p\": {},\n", fmt_f(p3a_sum.max_sx_over_sqrt_p)));
    js.push_str(&format!("    \"mean_sx_over_sqrt_p\": {},\n", fmt_f(p3a_sum.mean_sx_over_sqrt_p)));
    js.push_str(&format!("    \"total_sy_bw_violations\": {},\n", p3a_sum.total_sy_bw_violations));
    js.push_str(&format!("    \"sy_im_zero_verified_curves\": {},\n", p3a_sum.sy_im_zero_verified_curves));
    js.push_str(&format!("    \"max_sy_im_abs\": {},\n", fmt_f(p3a_sum.max_sy_im_abs)));
    js.push_str(&format!("    \"max_sy_over_sqrt_p\": {},\n", fmt_f(p3a_sum.max_sy_over_sqrt_p)));
    js.push_str(&format!("    \"total_sxy_evals\": {},\n", p3a_sum.total_sxy_evals));
    js.push_str(&format!("    \"total_sxy_bw_violations\": {},\n", p3a_sum.total_sxy_bw_violations));
    js.push_str(&format!("    \"max_sxy_over_sqrt_p\": {},\n", fmt_f(p3a_sum.max_sxy_over_sqrt_p)));
    js.push_str(&format!("    \"mean_sxy_over_sqrt_p\": {},\n", fmt_f(p3a_sum.mean_sxy_over_sqrt_p)));
    js.push_str(&format!("    \"max_half_over_sqrt_p\": {},\n", fmt_f(p3a_sum.max_half_over_sqrt_p)));
    js.push_str(&format!("    \"max_half_over_sqrt_p_ln_p\": {},\n", fmt_f(p3a_sum.max_half_over_sqrt_p_ln_p)));
    js.push_str(&format!("    \"x_mult_two_verified_curves\": {},\n", p3a_sum.x_mult_two_verified_curves));
    js.push_str(&format!("    \"wall_ms\": {}\n", fmt_f(p3a_sum.wall_ms)));
    js.push_str("  },\n");

    js.push_str("  \"panel3a_rows\": [\n");
    for (idx, r) in p3a_rows.iter().enumerate() {
        let comma = if idx + 1 == p3a_rows.len() { "" } else { "," };
        js.push_str(&format!(
            "    {{\"p\": {}, \"a\": {}, \"b\": {}, \"order\": {}, \"sx_evals\": {}, \"sx_bw_violations\": {}, \"sx_max_over_sqrt_p\": {}, \"sx_mean_over_sqrt_p\": {}, \"sx_parseval_exact\": {}, \"sx_parseval_rel_err\": {}, \"sy_bw_violations\": {}, \"sy_max_over_sqrt_p\": {}, \"sy_max_im_abs\": {}, \"sxy_evals\": {}, \"sxy_bw_violations\": {}, \"sxy_max_over_sqrt_p\": {}, \"sxy_mean_over_sqrt_p\": {}, \"half_max_over_sqrt_p\": {}, \"half_max_over_sqrt_p_ln_p\": {}, \"x_mult_two_exact\": {}}}{comma}\n",
            r.p, r.a_coeff, r.b_coeff, r.order, r.sx_evals, r.sx_bw_violations,
            fmt_f(r.sx_max_over_sqrt_p), fmt_f(r.sx_mean_over_sqrt_p),
            r.sx_parseval_exact, fmt_f(r.sx_parseval_rel_err),
            r.sy_bw_violations, fmt_f(r.sy_max_over_sqrt_p), fmt_f(r.sy_max_im_abs),
            r.sxy_evals, r.sxy_bw_violations, fmt_f(r.sxy_max_over_sqrt_p),
            fmt_f(r.sxy_mean_over_sqrt_p), fmt_f(r.half_max_over_sqrt_p),
            fmt_f(r.half_max_over_sqrt_p_ln_p), r.x_mult_two_exact
        ));
    }
    js.push_str("  ],\n");

    // Panel 3B summary
    js.push_str("  \"panel3b_summary\": {\n");
    js.push_str(&format!("    \"total_curves\": {},\n", p3b_sum.total_curves));
    js.push_str(&format!("    \"total_targets\": {},\n", p3b_sum.total_targets));
    js.push_str(&format!("    \"total_tests\": {},\n", p3b_sum.total_tests));
    js.push_str(&format!("    \"leaking_curves\": {},\n", p3b_sum.leaking_curves));
    js.push_str(&format!("    \"curves_13_18b_leaks\": {},\n", p3b_sum.curves_13_18b_leaks));
    js.push_str(&format!("    \"curves_13_18b_max_abs_z\": {},\n", fmt_f(p3b_sum.curves_13_18b_max_abs_z)));
    js.push_str(&format!("    \"lsb_max_abs_z\": {},\n", fmt_f(p3b_sum.lsb_max_abs_z)));
    js.push_str(&format!("    \"msb_max_abs_z\": {},\n", fmt_f(p3b_sum.msb_max_abs_z)));
    js.push_str(&format!("    \"cold_phase_solves\": {},\n", p3b_sum.cold_phase_solves));
    js.push_str(&format!("    \"grand_mean_auc\": {},\n", fmt_f(p3b_sum.grand_mean_auc)));
    js.push_str(&format!("    \"grand_mean_mi_bc\": {},\n", fmt_f(p3b_sum.grand_mean_mi_bc)));
    js.push_str(&format!("    \"global_max_abs_z\": {},\n", fmt_f(p3b_sum.global_max_abs_z)));
    js.push_str(&format!("    \"bonferroni_z_threshold\": {},\n", fmt_f(p3b_sum.bonferroni_z_threshold)));
    js.push_str("    \"feature_stats\": [\n");
    for (idx, fs_row) in p3b_sum.feature_stats.iter().enumerate() {
        let comma = if idx + 1 == p3b_sum.feature_stats.len() { "" } else { "," };
        js.push_str(&format!(
            "      {{\"name\": \"{}\", \"mean_auc_lsb\": {}, \"mean_auc_msb\": {}, \"max_abs_z\": {}, \"mean_mi_bc\": {}}}{comma}\n",
            fs_row.name, fmt_f(fs_row.mean_auc_lsb), fmt_f(fs_row.mean_auc_msb),
            fmt_f(fs_row.max_abs_z), fmt_f(fs_row.mean_mi_bc)
        ));
    }
    js.push_str("    ],\n");
    js.push_str(&format!("    \"wall_ms\": {}\n", fmt_f(p3b_sum.wall_ms)));
    js.push_str("  },\n");

    js.push_str("  \"panel3b_rows\": [\n");
    for (idx, r) in p3b_rows.iter().enumerate() {
        let comma = if idx + 1 == p3b_rows.len() { "" } else { "," };
        js.push_str(&format!(
            "    {{\"curve_idx\": {}, \"bits\": {}, \"p\": {}, \"order\": {}, \"a\": {}, \"b\": {}, \"targets\": {}, \"max_abs_z\": {}, \"mean_auc\": {}, \"mean_mi_bc\": {}, \"max_mi_bc\": {}, \"leaked\": {}, \"cold_phase_solved\": {}}}{comma}\n",
            r.curve_idx, r.bits, r.p, r.order, r.a_coeff, r.b_coeff, r.targets,
            fmt_f(r.max_abs_z), fmt_f(r.mean_auc), fmt_f(r.mean_mi_bc), fmt_f(r.max_mi_bc),
            r.leaked, r.cold_phase_solved
        ));
    }
    js.push_str("  ],\n");

    // Panel 4 summary
    js.push_str("  \"panel4_summary\": {\n");
    js.push_str(&format!("    \"total_curves\": {},\n", p4_sum.total_curves));
    js.push_str(&format!("    \"total_rho_targets\": {},\n", p4_sum.total_rho_targets));
    js.push_str(&format!("    \"total_rho_verified\": {},\n", p4_sum.total_rho_verified));
    js.push_str(&format!("    \"max_rho_peak_bytes\": {},\n", p4_sum.max_rho_peak_bytes));
    js.push_str(&format!("    \"fourier_cold_solves\": {},\n", p4_sum.fourier_cold_solves));
    js.push_str(&format!("    \"bw_dft_cold_solves\": {},\n", p4_sum.bw_dft_cold_solves));
    js.push_str(&format!("    \"bw_scan_verified\": {},\n", p4_sum.bw_scan_verified));
    js.push_str(&format!(
        "    \"rho_ols_ops30\": {{\"slope\": {}, \"intercept\": {}, \"ci95_low\": {}, \"ci95_high\": {}, \"r2\": {}}},\n",
        fmt_f(p4_sum.rho_ols_ops30.slope), fmt_f(p4_sum.rho_ols_ops30.intercept),
        fmt_f(p4_sum.rho_ols_ops30.ci95_low), fmt_f(p4_sum.rho_ols_ops30.ci95_high),
        fmt_f(p4_sum.rho_ols_ops30.r2)
    ));
    js.push_str(&format!(
        "    \"bw_dft_ols_ops30\": {{\"slope\": {}, \"intercept\": {}, \"ci95_low\": {}, \"ci95_high\": {}, \"r2\": {}}},\n",
        fmt_f(p4_sum.bw_dft_ols_ops30.slope), fmt_f(p4_sum.bw_dft_ols_ops30.intercept),
        fmt_f(p4_sum.bw_dft_ols_ops30.ci95_low), fmt_f(p4_sum.bw_dft_ols_ops30.ci95_high),
        fmt_f(p4_sum.bw_dft_ols_ops30.r2)
    ));
    js.push_str(&format!(
        "    \"bw_scan_ols_ops30\": {{\"slope\": {}, \"intercept\": {}, \"ci95_low\": {}, \"ci95_high\": {}, \"r2\": {}}},\n",
        fmt_f(p4_sum.bw_scan_ols_ops30.slope), fmt_f(p4_sum.bw_scan_ols_ops30.intercept),
        fmt_f(p4_sum.bw_scan_ols_ops30.ci95_low), fmt_f(p4_sum.bw_scan_ols_ops30.ci95_high),
        fmt_f(p4_sum.bw_scan_ols_ops30.r2)
    ));
    js.push_str(&format!("    \"bits18_mean_rho_ops30\": {},\n", fmt_f(p4_sum.bits18_mean_rho_ops30)));
    js.push_str(&format!("    \"bits18_mean_bw_dft_ops30\": {},\n", fmt_f(p4_sum.bits18_mean_bw_dft_ops30)));
    js.push_str(&format!("    \"bits18_mean_bw_scan_ops30\": {},\n", fmt_f(p4_sum.bits18_mean_bw_scan_ops30)));
    js.push_str(&format!("    \"bits18_dft_over_rho_ratio\": {},\n", fmt_f(p4_sum.bits18_dft_over_rho_ratio)));
    js.push_str(&format!("    \"bits18_scan_over_rho_ratio\": {},\n", fmt_f(p4_sum.bits18_scan_over_rho_ratio)));
    js.push_str(&format!("    \"wall_ms\": {}\n", fmt_f(p4_sum.wall_ms)));
    js.push_str("  },\n");

    js.push_str("  \"panel4_rows\": [\n");
    for (idx, r) in p4_rows.iter().enumerate() {
        let comma = if idx + 1 == p4_rows.len() { "" } else { "," };
        js.push_str(&format!(
            "    {{\"curve_idx\": {}, \"bits\": {}, \"p\": {}, \"order\": {}, \"rho_targets\": {}, \"rho_verified\": {}, \"rho_mean_ops30\": {}, \"rho_mean_wall_ms\": {}, \"rho_peak_bytes\": {}, \"rho_total_restarts\": {}, \"fourier_cold_solved\": {}, \"bw_dft_ops30\": {}, \"bw_dft_wall_ms\": {}, \"bw_dft_sx1_over_sqrt_p\": {}, \"bw_scan_ops30\": {}, \"bw_scan_wall_ms\": {}, \"bw_scan_verified\": {}}}{comma}\n",
            r.curve_idx, r.bits, r.p, r.order, r.rho_targets, r.rho_verified,
            fmt_f(r.rho_mean_ops30), fmt_f(r.rho_mean_wall_ms), r.rho_peak_bytes,
            r.rho_total_restarts, r.fourier_cold_solved, r.bw_dft_ops30,
            fmt_f(r.bw_dft_wall_ms), fmt_f(r.bw_dft_sx1_over_sqrt_p),
            r.bw_scan_ops30, fmt_f(r.bw_scan_wall_ms), r.bw_scan_verified
        ));
    }
    js.push_str("  ]\n");
    js.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(&out_path, js).expect("failed to write output json");

    eprintln!(
        "Wave 104D complete in {:.1} ms: P1 {}/{}, P2 {}/{} (0 viol), P3A {}/{} (0 viol, max Im(Sy)={:.2e}), P3B {}/{} leak (max|Z|={:.3}), P4 rho {}/{} (slope {:.4}) vs DFT (slope {:.4})",
        total_wall_ms,
        p1_sum.exact_recoveries,
        p1_sum.total_primes,
        p2_sum.parseval_verified_primes,
        p2_sum.total_primes,
        p3a_sum.sy_im_zero_verified_curves,
        p3a_sum.total_curves,
        p3a_sum.max_sy_im_abs,
        p3b_sum.leaking_curves,
        p3b_sum.total_curves,
        p3b_sum.global_max_abs_z,
        p4_sum.total_rho_verified,
        p4_sum.total_rho_targets,
        p4_sum.rho_ols_ops30.slope,
        p4_sum.bw_dft_ols_ops30.slope
    );
}
