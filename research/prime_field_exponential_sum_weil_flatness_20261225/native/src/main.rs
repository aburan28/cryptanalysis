#![forbid(unsafe_code)]

use prime_expsum_weil_flatness::{
    prng::SeedConfig,
    run_panel1, run_panel2, run_panel3a, run_panel3b, run_panel4,
    stats::OlsResult,
};
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn fmt_ols(o: &OlsResult) -> String {
    format!(
        "{{\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"ci95_low\":{:.6},\"ci95_high\":{:.6},\"n\":{}}}",
        o.slope, o.intercept, o.r2, o.ci95_low, o.ci95_high, o.n
    )
}

fn fmt_f64_vec(v: &[f64]) -> String {
    let parts: Vec<String> = v.iter().map(|x| format!("{x:.6}")).collect();
    format!("[{}]", parts.join(","))
}

fn main() -> Result<(), String> {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path: Option<String> = None;
    let mut out_path: Option<String> = None;
    let mut i = 1usize;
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
            other => return Err(format!("unknown argument: {other}")),
        }
        i += 1;
    }
    let seeds_path = seeds_path.ok_or("missing --seeds <path>")?;
    let out_path = out_path.ok_or("missing --out <path>")?;

    let seeds_text = fs::read_to_string(&seeds_path)
        .map_err(|e| format!("failed to read {seeds_path}: {e}"))?;
    let cfg = SeedConfig::from_json(&seeds_text)?;

    let t_total = Instant::now();
    let p1 = run_panel1(&cfg);
    let p2 = run_panel2(&cfg);
    let p3a = run_panel3a(&cfg);
    let p3b = run_panel3b(&cfg);
    let p4 = run_panel4(&cfg, &p3b.curves);
    let total_wall_s = t_total.elapsed().as_secs_f64();

    // Serialize JSON cleanly (deterministic, no NaN/Inf)
    let mut j = String::with_capacity(65536);
    j.push_str("{\n");
    j.push_str("  \"study_id\": \"PRIME-EXPONENTIAL-SUM-KLOOSTERMAN-GAUSS-WEIL-BOUND-20261225\",\n");
    j.push_str("  \"expspec_id\": \"EXP-PKSW-001\",\n");
    j.push_str(&format!("  \"total_wall_s\": {total_wall_s:.4},\n"));

    // Panel 1
    j.push_str("  \"panel1_summary\": {\n");
    j.push_str(&format!(
        "    \"gauss_total\": {}, \"gauss_passed\": {}, \"gauss_max_abs_err\": {:.3e},\n",
        p1.gauss_rows.len(),
        p1.gauss_passed,
        p1.gauss_max_abs_err
    ));
    j.push_str(&format!(
        "    \"kloosterman_total\": {}, \"kloosterman_weil_passed\": {}, \"kloosterman_weil_violations\": {},\n",
        p1.kloosterman.total_triples, p1.kloosterman.weil_passed, p1.kloosterman.weil_violations
    ));
    j.push_str(&format!(
        "    \"kloosterman_max_abs_im\": {:.3e}, \"kloosterman_max_ratio_2sqrtp\": {:.6},\n",
        p1.kloosterman.max_abs_im, p1.kloosterman.max_ratio_2sqrtp
    ));
    j.push_str(&format!(
        "    \"kloosterman_symmetry_checked\": {}, \"kloosterman_symmetry_max_err\": {:.3e},\n",
        p1.kloosterman.symmetry_checked, p1.kloosterman.symmetry_max_err
    ));
    j.push_str(&format!(
        "    \"kloosterman_scaling_checked\": {}, \"kloosterman_scaling_max_err\": {:.3e},\n",
        p1.kloosterman.scaling_checked, p1.kloosterman.scaling_max_err
    ));
    j.push_str(&format!(
        "    \"sato_tate_mean\": {:.6}, \"sato_tate_var\": {:.6}, \"sato_tate_m4\": {:.6}, \"sato_tate_ks\": {:.6},\n",
        p1.kloosterman.st_mean, p1.kloosterman.st_var, p1.kloosterman.st_m4, p1.kloosterman.st_ks_stat
    ));
    j.push_str(&format!(
        "    \"sato_tate_hist_10\": {},\n    \"sato_tate_theory_10\": {},\n",
        fmt_f64_vec(&p1.kloosterman.st_hist_10),
        fmt_f64_vec(&p1.kloosterman.st_theory_10)
    ));
    j.push_str(&format!(
        "    \"fp_additive_total\": {}, \"fp_additive_verified\": {}, \"fp_min_norm_amp\": {:.9}, \"fp_max_norm_amp_err\": {:.3e}, \"fp_min_peak_over_sqrtp\": {:.4}, \"fp_max_peak_over_sqrtp\": {:.4}, \"fp_min_z_rayleigh\": {:.4}\n",
        p1.fp_additive_rows.len(),
        p1.fp_additive_verified,
        p1.fp_min_norm_amp,
        p1.fp_max_norm_amp_err,
        p1.fp_min_peak_over_sqrtp,
        p1.fp_max_peak_over_sqrtp,
        p1.fp_min_z_rayleigh
    ));
    j.push_str("  },\n");

    j.push_str("  \"panel1_gauss_rows\": [\n");
    for (idx, r) in p1.gauss_rows.iter().enumerate() {
        let comma = if idx + 1 < p1.gauss_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"p\":{},\"mod4\":{},\"re\":{:.6},\"im\":{:.6},\"norm_sq\":{:.9},\"abs_err\":{:.3e},\"passed\":{}}}{}\n",
            r.p, r.mod4, r.re, r.im, r.norm_sq, r.abs_err, r.passed, comma
        ));
    }
    j.push_str("  ],\n");

    j.push_str("  \"panel1_fp_additive_rows\": [\n");
    for (idx, r) in p1.fp_additive_rows.iter().enumerate() {
        let comma = if idx + 1 < p1.fp_additive_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"bits\":{},\"p\":{},\"g\":{},\"k_secret\":{},\"k_rec\":{},\"verified\":{},\"peak_freq\":{},\"norm_amp\":{:.9},\"peak_over_sqrtp\":{:.4},\"wall_ms\":{:.3}}}{}\n",
            r.bits, r.p, r.g, r.k_secret, r.k_rec, r.verified, r.peak_freq, r.norm_amp, r.peak_over_sqrtp, r.wall_ms, comma
        ));
    }
    j.push_str("  ],\n");

    // Panel 2
    j.push_str("  \"panel2_summary\": {\n");
    j.push_str(&format!(
        "    \"total_curves\": {}, \"exact_rec_count\": {}, \"harmonic_peak_count\": {}, \"min_fx_z_rayleigh\": {:.4}, \"min_coset_z_rayleigh\": {:.4}, \"min_auc\": {:.6}, \"mean_auc\": {:.6}, \"total_auc_targets\": {}\n",
        p2.rows.len(),
        p2.exact_rec_count,
        p2.harmonic_peak_count,
        p2.min_fx_z_rayleigh,
        p2.min_coset_z_rayleigh,
        p2.min_auc,
        p2.mean_auc,
        p2.total_auc_targets
    ));
    j.push_str("  },\n");

    j.push_str("  \"panel2_rows\": [\n");
    for (idx, r) in p2.rows.iter().enumerate() {
        let comma = if idx + 1 < p2.rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"bits\":{},\"p\":{},\"n\":{},\"d\":{},\"r\":{},\"k_mod_d_true\":{},\"k_mod_d_rec\":{},\"exact_rec\":{},\"fx_peak_freq\":{},\"fx_peak_is_harmonic\":{},\"fx_peak_over_sqrtn\":{:.4},\"fx_peak_z_rayleigh\":{:.4},\"coset_peak_mag\":{:.4},\"coset_peak_z_rayleigh\":{:.4},\"auc\":{:.6},\"wall_ms\":{:.3}}}{}\n",
            r.bits, r.p, r.n, r.d, r.r, r.k_mod_d_true, r.k_mod_d_rec, r.exact_rec, r.fx_peak_freq, r.fx_peak_is_harmonic, r.fx_peak_over_sqrtn, r.fx_peak_z_rayleigh, r.coset_peak_mag, r.coset_peak_z_rayleigh, r.auc, r.wall_ms, comma
        ));
    }
    j.push_str("  ],\n");

    // Panel 3A
    j.push_str("  \"panel3a_summary\": {\n");
    j.push_str(&format!(
        "    \"total_curves\": {}, \"total_additive_spectra\": {}, \"total_legendre_spectra\": {}, \"parseval_passed\": {}, \"max_parseval_rel_err\": {:.3e}, \"max_bluestein_direct_err\": {:.3e},\n",
        p3a.rows.len(), p3a.total_additive_spectra, p3a.total_legendre_spectra, p3a.parseval_passed, p3a.max_parseval_rel_err, p3a.max_bluestein_direct_err
    ));
    j.push_str(&format!(
        "    \"min_max_s_over_sqrtn\": {:.4}, \"max_max_s_over_sqrtn\": {:.4}, \"min_max_l_over_sqrtn\": {:.4}, \"max_max_l_over_sqrtn\": {:.4}, \"total_macroscopic_spikes_gt5\": {},\n",
        p3a.min_max_s_over_sqrtn, p3a.max_max_s_over_sqrtn, p3a.min_max_l_over_sqrtn, p3a.max_max_l_over_sqrtn, p3a.total_macroscopic_spikes_gt5
    ));
    j.push_str(&format!(
        "    \"ols_max_s_over_n\": {},\n    \"ols_mean_s_over_n\": {},\n    \"ols_max_l_over_n\": {}\n",
        fmt_ols(&p3a.ols_max_s_over_n),
        fmt_ols(&p3a.ols_mean_s_over_n),
        fmt_ols(&p3a.ols_max_l_over_n)
    ));
    j.push_str("  },\n");

    j.push_str("  \"panel3a_rows\": [\n");
    for (idx, r) in p3a.rows.iter().enumerate() {
        let comma = if idx + 1 < p3a.rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"bits\":{},\"p\":{},\"n\":{},\"parseval_max_rel_err\":{:.3e},\"bluestein_vs_direct_max_err\":{:.3e},\"max_s_over_sqrtn\":{:.4},\"mean_mult_max_s_over_sqrtn\":{:.4},\"max_s_over_n\":{:.6},\"mean_s_over_n\":{:.6},\"max_l_over_sqrtn\":{:.4},\"max_l_over_n\":{:.6},\"gumbel_pred_over_sqrtn\":{:.4},\"macroscopic_spikes_gt5\":{}}}{}\n",
            r.bits, r.p, r.n, r.parseval_max_rel_err, r.bluestein_vs_direct_max_err, r.max_s_over_sqrtn, r.mean_mult_max_s_over_sqrtn, r.max_s_over_n, r.mean_s_over_n, r.max_l_over_sqrtn, r.max_l_over_n, r.gumbel_pred_over_sqrtn, r.macroscopic_spikes_gt5, comma
        ));
    }
    j.push_str("  ],\n");

    // Panel 3B
    j.push_str("  \"panel3b_summary\": {\n");
    j.push_str(&format!(
        "    \"total_curves\": {}, \"total_targets\": {}, \"mc_samples_m\": {}, \"min_auc\": {:.6}, \"max_auc\": {:.6}, \"max_mi_bc_bits\": {:.6}, \"mean_mc_emp_var\": {:.6}, \"inv_m_theory\": {:.6},\n",
        p3b.curve_rows.len(), p3b.total_targets, p3b.mc_samples_m, p3b.min_auc, p3b.max_auc, p3b.max_mi_bc_bits, p3b.mean_mc_emp_var, p3b.inv_m_theory
    ));
    j.push_str(&format!(
        "    \"ols_snr_vs_log2n\": {}\n",
        fmt_ols(&p3b.ols_snr_vs_log2n)
    ));
    j.push_str("  },\n");

    j.push_str("  \"panel3b_observables\": [\n");
    for (idx, o) in p3b.observables.iter().enumerate() {
        let comma = if idx + 1 < p3b.observables.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"observable\":\"{}\",\"target\":\"{}\",\"auc\":{:.6},\"mi_raw_bits\":{:.6},\"mi_bc_bits\":{:.6}}}{}\n",
            o.observable, o.target, o.auc, o.mi_raw_bits, o.mi_bc_bits, comma
        ));
    }
    j.push_str("  ],\n");

    j.push_str("  \"panel3b_curve_rows\": [\n");
    for (idx, r) in p3b.curve_rows.iter().enumerate() {
        let comma = if idx + 1 < p3b.curve_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"bits\":{},\"p\":{},\"n\":{},\"mc_emp_var\":{:.6},\"theory_inv_m\":{:.6},\"theory_inv_n\":{:.8},\"emp_snr\":{:.6},\"auc_leg_parity\":{:.4},\"auc_kloo_parity\":{:.4},\"auc_walsh_parity\":{:.4},\"auc_mc_parity\":{:.4}}}{}\n",
            r.bits, r.p, r.n, r.mc_emp_var, r.theory_inv_m, r.theory_inv_n, r.emp_snr, r.auc_leg_parity, r.auc_kloo_parity, r.auc_walsh_parity, r.auc_mc_parity, comma
        ));
    }
    j.push_str("  ],\n");

    // Panel 4
    j.push_str("  \"panel4_summary\": {\n");
    j.push_str(&format!(
        "    \"total_curves\": {}, \"additive_control_verified\": {}, \"composite_control_verified\": {},\n",
        p4.curve_rows.len(), p1.fp_additive_verified, p2.exact_rec_count
    ));
    j.push_str(&format!(
        "    \"rho_total_solves\": {}, \"rho_verified\": {}, \"char_rho_total_solves\": {}, \"char_rho_verified\": {}, \"scan_total_solves\": {}, \"scan_verified\": {},\n",
        p4.rho_total_solves, p4.rho_verified, p4.char_rho_total_solves, p4.char_rho_verified, p4.scan_total_solves, p4.scan_verified
    ));
    j.push_str(&format!(
        "    \"rho_max_peak_bytes\": {}, \"mean_char_rho_fmul_overhead\": {:.4}, \"min_char_rho_fmul_overhead\": {:.4}, \"scan_loses_to_rho_count\": {},\n",
        p4.rho_max_peak_bytes, p4.mean_char_rho_fmul_overhead, p4.min_char_rho_fmul_overhead, p4.scan_loses_to_rho_count
    ));
    j.push_str(&format!(
        "    \"bits18_scan_vs_rho_ops30_ratio\": {:.2}, \"bits18_scan_vs_rho_steps_ratio\": {:.2}, \"bits18_char_rho_fmul_overhead\": {:.4},\n",
        p4.bits18_scan_vs_rho_ops30_ratio, p4.bits18_scan_vs_rho_steps_ratio, p4.bits18_char_rho_fmul_overhead
    ));
    j.push_str(&format!(
        "    \"ols_rho_ops30\": {},\n    \"ols_rho_fmul\": {},\n    \"ols_rho_steps\": {},\n    \"ols_char_rho_ops30\": {},\n    \"ols_char_rho_fmul\": {},\n    \"ols_char_rho_steps\": {},\n    \"ols_scan_ops30\": {},\n    \"ols_scan_fmul\": {},\n    \"ols_scan_steps\": {}\n",
        fmt_ols(&p4.ols_rho_ops30),
        fmt_ols(&p4.ols_rho_fmul),
        fmt_ols(&p4.ols_rho_steps),
        fmt_ols(&p4.ols_char_rho_ops30),
        fmt_ols(&p4.ols_char_rho_fmul),
        fmt_ols(&p4.ols_char_rho_steps),
        fmt_ols(&p4.ols_scan_ops30),
        fmt_ols(&p4.ols_scan_fmul),
        fmt_ols(&p4.ols_scan_steps)
    ));
    j.push_str("  },\n");

    j.push_str("  \"panel4_curve_rows\": [\n");
    for (idx, r) in p4.curve_rows.iter().enumerate() {
        let comma = if idx + 1 < p4.curve_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"bits\":{},\"p\":{},\"n\":{},\"rho_mean_steps\":{:.2},\"rho_mean_fmul\":{:.2},\"rho_mean_ops30\":{:.2},\"rho_mean_wall_ms\":{:.3},\"rho_peak_bytes\":{},\"char_rho_mean_steps\":{:.2},\"char_rho_mean_fmul\":{:.2},\"char_rho_mean_ops30\":{:.2},\"char_rho_mean_wall_ms\":{:.3},\"char_rho_fmul_overhead\":{:.4},\"scan_steps\":{},\"scan_fmul\":{},\"scan_ops30\":{},\"scan_wall_ms\":{:.3},\"scan_vs_rho_ops30_ratio\":{:.2},\"scan_vs_rho_steps_ratio\":{:.2}}}{}\n",
            r.bits, r.p, r.n, r.rho_mean_steps, r.rho_mean_fmul, r.rho_mean_ops30, r.rho_mean_wall_ms, r.rho_peak_bytes, r.char_rho_mean_steps, r.char_rho_mean_fmul, r.char_rho_mean_ops30, r.char_rho_mean_wall_ms, r.char_rho_fmul_overhead, r.scan_steps, r.scan_fmul, r.scan_ops30, r.scan_wall_ms, r.scan_vs_rho_ops30_ratio, r.scan_vs_rho_steps_ratio, comma
        ));
    }
    j.push_str("  ]\n");
    j.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).map_err(|e| format!("failed to create output dir: {e}"))?;
    }
    fs::write(&out_path, j).map_err(|e| format!("failed to write {out_path}: {e}"))?;

    println!(
        "Wave 84C complete in {:.3}s | P1 Gauss {}/{} Kl {}/{} Fp+ {}/{} | P2 Comp {}/{} minAUC={:.4} | P3A Parseval {}/{} max|S|/sqrtN=[{:.2},{:.2}] slope={:.4} | P3B AUC=[{:.4},{:.4}] maxMI={:.6} SNR_slope={:.4} | P4 Rho {}/{} CharRho {}/{} ({:.2}x fmul) Scan {}/{} (18b {:.1}x)",
        total_wall_s,
        p1.gauss_passed, p1.gauss_rows.len(),
        p1.kloosterman.weil_passed, p1.kloosterman.total_triples,
        p1.fp_additive_verified, p1.fp_additive_rows.len(),
        p2.exact_rec_count, p2.rows.len(), p2.min_auc,
        p3a.parseval_passed, p3a.total_additive_spectra,
        p3a.min_max_s_over_sqrtn, p3a.max_max_s_over_sqrtn, p3a.ols_max_s_over_n.slope,
        p3b.min_auc, p3b.max_auc, p3b.max_mi_bc_bits, p3b.ols_snr_vs_log2n.slope,
        p4.rho_verified, p4.rho_total_solves,
        p4.char_rho_verified, p4.char_rho_total_solves, p4.mean_char_rho_fmul_overhead,
        p4.scan_verified, p4.scan_total_solves, p4.bits18_scan_vs_rho_ops30_ratio,
    );
    Ok(())
}
