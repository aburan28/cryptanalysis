#![forbid(unsafe_code)]

use prime_shor_qft_decoherence::{
    generate_curve_bits, generate_curve_exact_order, ols_fit, ols_log2, run_panel1_curve,
    run_panel2_curve, run_panel3_curve, OlsFit, Panel1Row, Panel2CurveRow, Panel3Row, SplitMix64,
};
use std::env;
use std::fs;
use std::path::PathBuf;

// Minimal zero-dependency JSON extractor for SEEDS.json
fn extract_u64_field(text: &str, key: &str) -> u64 {
    let pat = format!("\"{key}\"");
    let pos = text
        .find(&pat)
        .unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &text[pos + pat.len()..];
    let colon = rest.find(':').expect("colon");
    let num_str = rest[colon + 1..].trim_start();
    let end = num_str
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(num_str.len());
    num_str[..end].parse::<u64>().expect("parse u64")
}

fn extract_u64_array(text: &str, key: &str) -> Vec<u64> {
    let pat = format!("\"{key}\"");
    let pos = text
        .find(&pat)
        .unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &text[pos + pat.len()..];
    let open = rest.find('[').expect("open [");
    let close = rest[open..].find(']').expect("close ]");
    let inner = &rest[open + 1..open + close];
    inner
        .split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u64>().expect("parse array u64"))
        .collect()
}

fn extract_f64_array(text: &str, key: &str) -> Vec<f64> {
    let pat = format!("\"{key}\"");
    let pos = text
        .find(&pat)
        .unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &text[pos + pat.len()..];
    let open = rest.find('[').expect("open [");
    let close = rest[open..].find(']').expect("close ]");
    let inner = &rest[open + 1..open + close];
    inner
        .split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<f64>().expect("parse array f64"))
        .collect()
}

fn fmt_ols(f: &OlsFit) -> String {
    format!(
        "{{\"n\": {}, \"slope\": {:.6}, \"intercept\": {:.6}, \"r_squared\": {:.6}, \"ci95_low\": {:.6}, \"ci95_high\": {:.6}}}",
        f.n, f.slope, f.intercept, f.r_squared, f.ci95_low, f.ci95_high
    )
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;
    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = Some(PathBuf::from(&args[i]));
            }
            "--out" => {
                i += 1;
                out_path = Some(PathBuf::from(&args[i]));
            }
            other => panic!("unknown arg: {other}"),
        }
        i += 1;
    }
    let seeds_path = seeds_path.expect("missing --seeds");
    let out_path = out_path.expect("missing --out");
    let seeds_text = fs::read_to_string(&seeds_path).expect("read SEEDS.json");

    let s_p1_curve = extract_u64_field(&seeds_text, "panel1_curve_gen");
    let s_p1_k = extract_u64_field(&seeds_text, "panel1_target_k");
    let s_p1_c = extract_u64_field(&seeds_text, "panel1_coset_c");
    let s_p1_shots = extract_u64_field(&seeds_text, "panel1_shor_shots");
    let s_p2_coset = extract_u64_field(&seeds_text, "panel2_mc_coset");
    let s_p2_single = extract_u64_field(&seeds_text, "panel2_mc_single_bin");
    let s_p2_bday = extract_u64_field(&seeds_text, "panel2_mc_birthday");
    let s_p3_curve = extract_u64_field(&seeds_text, "panel3_curve_gen");
    let s_p3_targets = extract_u64_field(&seeds_text, "panel3_rho_targets");
    let s_p3_walks = extract_u64_field(&seeds_text, "panel3_rho_walks");

    let target_primes = extract_u64_array(&seeds_text, "panel1_target_primes");
    let gamma_grid = extract_f64_array(&seeds_text, "gamma_grid");
    let pz_grid = extract_f64_array(&seeds_text, "pz_grid");
    let coset_s_grid: Vec<usize> = extract_u64_array(&seeds_text, "coset_mc_sample_counts")
        .into_iter()
        .map(|v| v as usize)
        .collect();
    let coset_trials = extract_u64_field(&seeds_text, "coset_mc_trials") as usize;
    let single_trials = extract_u64_field(&seeds_text, "single_bin_mc_trials") as usize;
    let bday_trials = extract_u64_field(&seeds_text, "birthday_mc_trials") as usize;
    let panel3_bits: Vec<u32> = extract_u64_array(&seeds_text, "panel3_curve_bits")
        .into_iter()
        .map(|v| v as u32)
        .collect();
    let p1_rho_targets = extract_u64_field(&seeds_text, "panel1_rho_targets_per_curve") as usize;
    let ladder_rho_targets =
        extract_u64_field(&seeds_text, "ladder_rho_targets_per_curve") as usize;
    let grover_max_bits = extract_u64_field(&seeds_text, "grover_live_statevector_max_bits") as u32;

    let mut rng_p1_curve = SplitMix64::new(s_p1_curve);
    let mut rng_p1_k = SplitMix64::new(s_p1_k);
    let mut rng_p1_c = SplitMix64::new(s_p1_c);
    let mut rng_p1_shots = SplitMix64::new(s_p1_shots);
    let mut rng_p2_coset = SplitMix64::new(s_p2_coset);
    let mut rng_p2_single = SplitMix64::new(s_p2_single);
    let mut rng_p2_bday = SplitMix64::new(s_p2_bday);
    let mut rng_p3_curve = SplitMix64::new(s_p3_curve);
    let mut rng_p3_targets = SplitMix64::new(s_p3_targets);
    let mut rng_p3_walks = SplitMix64::new(s_p3_walks);

    // ========================================================================
    // Panels 1 & 2 (12 prime-order curves N in [13, 199]) + Panel 3 small-N
    // ========================================================================
    let mut p1_rows: Vec<Panel1Row> = Vec::with_capacity(target_primes.len());
    let mut p2_rows: Vec<Panel2CurveRow> = Vec::with_capacity(target_primes.len());
    let mut p3_small_rows: Vec<Panel3Row> = Vec::with_capacity(target_primes.len());

    for (idx, &target_n) in target_primes.iter().enumerate() {
        let curve = generate_curve_exact_order(target_n, &mut rng_p1_curve);
        let k_secret = 2 + rng_p1_k.gen_range(curve.n - 3);
        let c_coset = rng_p1_c.gen_range(curve.n);
        let (row1, pure_probs_n) = run_panel1_curve(idx, &curve, k_secret, c_coset, &mut rng_p1_shots);
        let row2 = run_panel2_curve(
            idx,
            &curve,
            k_secret,
            c_coset,
            &pure_probs_n,
            &gamma_grid,
            &pz_grid,
            &coset_s_grid,
            coset_trials,
            single_trials,
            bday_trials,
            &mut rng_p2_coset,
            &mut rng_p2_single,
            &mut rng_p2_bday,
        );
        let row3 = run_panel3_curve(
            "panel1_small",
            idx,
            &curve,
            k_secret,
            p1_rho_targets,
            true,
            &mut rng_p3_targets,
            &mut rng_p3_walks,
        );
        p1_rows.push(row1);
        p2_rows.push(row2);
        p3_small_rows.push(row3);
    }

    // ========================================================================
    // Panel 3 Extended Scaling Ladder (14 prime-order curves, 8..20b)
    // ========================================================================
    let mut p3_ladder_rows: Vec<Panel3Row> = Vec::with_capacity(panel3_bits.len());
    for (idx, &bits) in panel3_bits.iter().enumerate() {
        let curve = generate_curve_bits(bits, &mut rng_p3_curve);
        let k_primary = 2 + rng_p3_targets.gen_range(curve.n - 3);
        let live_sv = bits <= grover_max_bits;
        let row = run_panel3_curve(
            "ladder_8_20b",
            idx,
            &curve,
            k_primary,
            ladder_rho_targets,
            live_sv,
            &mut rng_p3_targets,
            &mut rng_p3_walks,
        );
        p3_ladder_rows.push(row);
    }

    // ========================================================================
    // Summary Aggregations & OLS Fits
    // ========================================================================
    let p1_qft_n_verified = p1_rows.iter().filter(|r| r.qft_n_verified).count();
    let p1_qft_2m_verified = p1_rows.iter().filter(|r| r.qft_2m_verified).count();
    let p1_min_qft_n_mass = p1_rows
        .iter()
        .map(|r| r.qft_n_dual_line_mass)
        .fold(f64::INFINITY, f64::min);
    let p1_max_off_ridge = p1_rows
        .iter()
        .map(|r| r.qft_n_max_off_ridge_prob)
        .fold(0.0f64, f64::max);
    let p1_min_2m_exact_mass = p1_rows
        .iter()
        .map(|r| r.qft_2m_exact_rounded_ridge_mass)
        .fold(f64::INFINITY, f64::min);
    let p1_min_2m_near_mass = p1_rows
        .iter()
        .map(|r| r.qft_2m_near_ridge_pm1_mass)
        .fold(f64::INFINITY, f64::min);
    let p1_mean_qft_n_queries =
        p1_rows.iter().map(|r| r.qft_n_expected_queries).sum::<f64>() / (p1_rows.len() as f64);
    let p1_mean_qft_2m_queries =
        p1_rows.iter().map(|r| r.qft_2m_expected_queries).sum::<f64>() / (p1_rows.len() as f64);

    // Panel 2 summaries
    let p2_ns: Vec<u64> = p2_rows.iter().map(|r| r.n).collect();
    let p2_l1_1d: Vec<f64> = p2_rows.iter().map(|r| r.qft_1d_l1_over_l2).collect();
    let p2_l1_2d: Vec<f64> = p2_rows.iter().map(|r| r.qft_2d_l1_over_l2).collect();
    let p2_single_mean: Vec<f64> = p2_rows.iter().map(|r| r.single_bin_mc_s_req_mean).collect();
    let p2_single_med: Vec<f64> = p2_rows
        .iter()
        .map(|r| r.single_bin_mc_s_req_median)
        .collect();
    let p2_bday_mean: Vec<f64> = p2_rows.iter().map(|r| r.birthday_mc_s_req_mean).collect();
    let p2_bday_med: Vec<f64> = p2_rows.iter().map(|r| r.birthday_mc_s_req_median).collect();

    let ols_l1_1d = ols_log2(&p2_ns, &p2_l1_1d);
    let ols_l1_2d = ols_log2(&p2_ns, &p2_l1_2d);
    let ols_single_mean = ols_log2(&p2_ns, &p2_single_mean);
    let ols_single_med = ols_log2(&p2_ns, &p2_single_med);
    let ols_bday_mean = ols_log2(&p2_ns, &p2_bday_mean);
    let ols_bday_med = ols_log2(&p2_ns, &p2_bday_med);

    let max_depol_err = p2_rows
        .iter()
        .flat_map(|r| r.depol_sweep.iter().map(|d| d.abs_err))
        .fold(0.0f64, f64::max);
    let max_gamma1_mi = p2_rows
        .iter()
        .map(|r| r.depol_sweep.last().unwrap().mutual_info_bits)
        .fold(0.0f64, f64::max);
    let max_gamma1_tvd = p2_rows
        .iter()
        .map(|r| r.depol_sweep.last().unwrap().tvd_to_uniform)
        .fold(0.0f64, f64::max);
    let max_pz05_vis = p2_rows
        .iter()
        .map(|r| r.per_qubit_sweep.last().unwrap().coset_visibility.abs())
        .fold(0.0f64, f64::max);

    // Exponential decay fit of ln(coset_visibility) vs m_qubits at p_z = 0.10 (index 3)
    let pz_idx_10 = pz_grid
        .iter()
        .position(|&v| (v - 0.10).abs() < 1e-9)
        .expect("p_z=0.10");
    let ms_f64: Vec<f64> = p2_rows.iter().map(|r| r.m_qubits as f64).collect();
    let ln_vis_pz10: Vec<f64> = p2_rows
        .iter()
        .map(|r| r.per_qubit_sweep[pz_idx_10].coset_visibility.ln())
        .collect();
    let ols_per_qubit_pz10 = ols_fit(&ms_f64, &ln_vis_pz10);
    let theory_ln_rate_pz10 = (1.0 - 2.0 * 0.10f64).ln();

    // Mean coset MC variance ratio across all curves & S
    let mut coset_var_ratios = Vec::new();
    for r in &p2_rows {
        for c in &r.coset_mc_variance {
            coset_var_ratios.push(c.ratio_emp_over_theory);
        }
    }
    let mean_coset_var_ratio =
        coset_var_ratios.iter().sum::<f64>() / (coset_var_ratios.len() as f64);

    // Panel 3 summaries (ladder + combined)
    let all_p3: Vec<&Panel3Row> = p3_small_rows.iter().chain(p3_ladder_rows.iter()).collect();
    let lad_ns: Vec<u64> = p3_ladder_rows.iter().map(|r| r.n).collect();
    let lad_shor: Vec<f64> = p3_ladder_rows
        .iter()
        .map(|r| r.shor_expected_queries)
        .collect();
    let lad_grover: Vec<f64> = p3_ladder_rows
        .iter()
        .map(|r| r.grover_expected_queries)
        .collect();
    let lad_rho: Vec<f64> = p3_ladder_rows.iter().map(|r| r.rho_mean_steps).collect();
    let lad_ratio: Vec<f64> = p3_ladder_rows
        .iter()
        .map(|r| r.rho_over_grover_ratio)
        .collect();

    let all_ns: Vec<u64> = all_p3.iter().map(|r| r.n).collect();
    let all_shor: Vec<f64> = all_p3.iter().map(|r| r.shor_expected_queries).collect();
    let all_grover: Vec<f64> = all_p3.iter().map(|r| r.grover_expected_queries).collect();
    let all_rho: Vec<f64> = all_p3.iter().map(|r| r.rho_mean_steps).collect();
    let all_ratio: Vec<f64> = all_p3.iter().map(|r| r.rho_over_grover_ratio).collect();

    let ols_lad_shor = ols_log2(&lad_ns, &lad_shor);
    let ols_lad_grover = ols_log2(&lad_ns, &lad_grover);
    let ols_lad_rho = ols_log2(&lad_ns, &lad_rho);
    let ols_lad_ratio = ols_log2(&lad_ns, &lad_ratio);

    let ols_all_shor = ols_log2(&all_ns, &all_shor);
    let ols_all_grover = ols_log2(&all_ns, &all_grover);
    let ols_all_rho = ols_log2(&all_ns, &all_rho);
    let ols_all_ratio = ols_log2(&all_ns, &all_ratio);

    let total_rho_targets: usize = all_p3.iter().map(|r| r.rho_targets).sum();
    let total_rho_verified: usize = all_p3.iter().map(|r| r.rho_verified).sum();
    let max_grover_err = all_p3
        .iter()
        .map(|r| r.grover_abs_err)
        .fold(0.0f64, f64::max);
    let live_grover_curves = all_p3.iter().filter(|r| r.grover_live_full_sv).count();
    let mean_lad_rho_over_grover = lad_ratio.iter().sum::<f64>() / (lad_ratio.len() as f64);

    // ========================================================================
    // Serialize exact JSON output
    // ========================================================================
    let mut json = String::new();
    json.push_str("{\n");
    json.push_str("  \"study_id\": \"PRIME-SHOR-QFT-DECOHERENCE-SIGNPROBLEM-20261225\",\n");
    json.push_str("  \"expspec_id\": \"EXP-PSQD-001\",\n");

    // Panel 1 Summary
    json.push_str("  \"panel1_summary\": {\n");
    json.push_str(&format!("    \"total_curves\": {},\n", p1_rows.len()));
    json.push_str(&format!("    \"qft_n_verified\": {},\n", p1_qft_n_verified));
    json.push_str(&format!(
        "    \"qft_2m_verified\": {},\n",
        p1_qft_2m_verified
    ));
    json.push_str(&format!(
        "    \"min_qft_n_dual_line_mass\": {:.12},\n",
        p1_min_qft_n_mass
    ));
    json.push_str(&format!(
        "    \"max_qft_n_off_ridge_prob\": {:.3e},\n",
        p1_max_off_ridge
    ));
    json.push_str(&format!(
        "    \"min_qft_2m_exact_rounded_ridge_mass\": {:.6},\n",
        p1_min_2m_exact_mass
    ));
    json.push_str(&format!(
        "    \"min_qft_2m_near_ridge_pm1_mass\": {:.6},\n",
        p1_min_2m_near_mass
    ));
    json.push_str(&format!(
        "    \"mean_qft_n_expected_queries\": {:.6},\n",
        p1_mean_qft_n_queries
    ));
    json.push_str(&format!(
        "    \"mean_qft_2m_expected_queries\": {:.6}\n",
        p1_mean_qft_2m_queries
    ));
    json.push_str("  },\n");

    // Panel 1 Rows
    json.push_str("  \"panel1_rows\": [\n");
    for (idx, r) in p1_rows.iter().enumerate() {
        let comma = if idx + 1 < p1_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"curve_idx\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"n\": {}, \"m_qubits\": {}, \"m_fft_size\": {}, \"k_secret\": {}, \"c_coset\": {}, \"coset_size_verified\": {}, \"qft_n_state_norm_sq\": {:.12}, \"qft_n_dual_line_mass\": {:.12}, \"qft_n_max_off_ridge_prob\": {:.3e}, \"qft_n_single_shot_success_prob\": {:.6}, \"qft_n_expected_queries\": {:.6}, \"qft_n_shots_taken\": {}, \"qft_n_k_recovered\": {}, \"qft_n_verified\": {}, \"qft_2m_exact_rounded_ridge_mass\": {:.6}, \"qft_2m_near_ridge_pm1_mass\": {:.6}, \"qft_2m_cf_single_shot_success_prob\": {:.6}, \"qft_2m_expected_queries\": {:.6}, \"qft_2m_shots_taken\": {}, \"qft_2m_k_recovered\": {}, \"qft_2m_verified\": {}}}{}\n",
            r.curve_idx, r.p, r.a, r.b, r.n, r.m_qubits, r.m_fft_size, r.k_secret, r.c_coset,
            r.coset_size_verified, r.qft_n_state_norm_sq, r.qft_n_dual_line_mass,
            r.qft_n_max_off_ridge_prob, r.qft_n_single_shot_success_prob, r.qft_n_expected_queries,
            r.qft_n_shots_taken, r.qft_n_k_recovered, r.qft_n_verified,
            r.qft_2m_exact_rounded_ridge_mass, r.qft_2m_near_ridge_pm1_mass,
            r.qft_2m_cf_single_shot_success_prob, r.qft_2m_expected_queries,
            r.qft_2m_shots_taken, r.qft_2m_k_recovered, r.qft_2m_verified, comma
        ));
    }
    json.push_str("  ],\n");

    // Panel 2 Summary
    json.push_str("  \"panel2_summary\": {\n");
    json.push_str(&format!("    \"total_curves\": {},\n", p2_rows.len()));
    json.push_str(&format!(
        "    \"max_depol_visibility_err\": {:.3e},\n",
        max_depol_err
    ));
    json.push_str(&format!(
        "    \"max_gamma1_mutual_info_bits\": {:.3e},\n",
        max_gamma1_mi
    ));
    json.push_str(&format!(
        "    \"max_gamma1_tvd_to_uniform\": {:.3e},\n",
        max_gamma1_tvd
    ));
    json.push_str(&format!(
        "    \"max_pz05_coset_visibility\": {:.3e},\n",
        max_pz05_vis
    ));
    json.push_str(&format!(
        "    \"per_qubit_pz10_ln_decay_ols\": {},\n",
        fmt_ols(&ols_per_qubit_pz10)
    ));
    json.push_str(&format!(
        "    \"per_qubit_pz10_theory_ln_rate\": {:.6},\n",
        theory_ln_rate_pz10
    ));
    json.push_str(&format!(
        "    \"mean_coset_mc_var_over_theory\": {:.6},\n",
        mean_coset_var_ratio
    ));
    json.push_str(&format!(
        "    \"ols_qft_1d_l1_over_l2\": {},\n",
        fmt_ols(&ols_l1_1d)
    ));
    json.push_str(&format!(
        "    \"ols_qft_2d_l1_over_l2\": {},\n",
        fmt_ols(&ols_l1_2d)
    ));
    json.push_str(&format!(
        "    \"ols_single_bin_mc_mean\": {},\n",
        fmt_ols(&ols_single_mean)
    ));
    json.push_str(&format!(
        "    \"ols_single_bin_mc_median\": {},\n",
        fmt_ols(&ols_single_med)
    ));
    json.push_str(&format!(
        "    \"ols_birthday_mc_mean\": {},\n",
        fmt_ols(&ols_bday_mean)
    ));
    json.push_str(&format!(
        "    \"ols_birthday_mc_median\": {}\n",
        fmt_ols(&ols_bday_med)
    ));
    json.push_str("  },\n");

    // Panel 2 Rows
    json.push_str("  \"panel2_rows\": [\n");
    for (idx, r) in p2_rows.iter().enumerate() {
        let comma = if idx + 1 < p2_rows.len() { "," } else { "" };
        let depol_s: Vec<String> = r
            .depol_sweep
            .iter()
            .map(|d| {
                format!(
                    "{{\"gamma\": {:.2}, \"p_ridge\": {:.8}, \"visibility\": {:.8}, \"theory_visibility\": {:.8}, \"abs_err\": {:.3e}, \"tvd_to_uniform\": {:.8}, \"mutual_info_bits\": {:.8}}}",
                    d.gamma, d.p_ridge, d.visibility, d.theory_visibility, d.abs_err, d.tvd_to_uniform, d.mutual_info_bits
                )
            })
            .collect();
        let pq_s: Vec<String> = r
            .per_qubit_sweep
            .iter()
            .map(|d| {
                format!(
                    "{{\"p_z\": {:.2}, \"p_ridge\": {:.8}, \"coset_visibility\": {:.8}, \"parity_coherence_theory\": {:.8}, \"fourier_peak_theory\": {:.8}}}",
                    d.p_z, d.p_ridge, d.coset_visibility, d.parity_coherence_theory, d.fourier_peak_theory
                )
            })
            .collect();
        let mc_s: Vec<String> = r
            .coset_mc_variance
            .iter()
            .map(|d| {
                format!(
                    "{{\"s_samples\": {}, \"empirical_off_ridge_var\": {:.8}, \"theory_var_1_over_s\": {:.8}, \"ratio_emp_over_theory\": {:.6}}}",
                    d.s_samples, d.empirical_off_ridge_var, d.theory_var_1_over_s, d.ratio_emp_over_theory
                )
            })
            .collect();
        json.push_str(&format!(
            "    {{\"curve_idx\": {}, \"n\": {}, \"m_qubits\": {}, \"qft_1d_l1_over_l2\": {:.6}, \"qft_2d_l1_over_l2\": {:.6}, \"off_ridge_l1_sum\": {:.6}, \"off_ridge_abs_amp\": {:.3e}, \"single_bin_mc_s_req_median\": {:.2}, \"single_bin_mc_s_req_mean\": {:.2}, \"birthday_mc_s_req_median\": {:.2}, \"birthday_mc_s_req_mean\": {:.2}, \"depol_sweep\": [{}], \"per_qubit_sweep\": [{}], \"coset_mc_variance\": [{}]}}{}\n",
            r.curve_idx, r.n, r.m_qubits, r.qft_1d_l1_over_l2, r.qft_2d_l1_over_l2,
            r.off_ridge_l1_sum, r.off_ridge_abs_amp, r.single_bin_mc_s_req_median,
            r.single_bin_mc_s_req_mean, r.birthday_mc_s_req_median, r.birthday_mc_s_req_mean,
            depol_s.join(", "), pq_s.join(", "), mc_s.join(", "), comma
        ));
    }
    json.push_str("  ],\n");

    // Panel 3 Summary
    json.push_str("  \"panel3_summary\": {\n");
    json.push_str(&format!("    \"total_curves\": {},\n", all_p3.len()));
    json.push_str(&format!(
        "    \"live_statevector_grover_curves\": {},\n",
        live_grover_curves
    ));
    json.push_str(&format!(
        "    \"max_grover_analytic_err\": {:.3e},\n",
        max_grover_err
    ));
    json.push_str(&format!(
        "    \"total_rho_targets\": {},\n",
        total_rho_targets
    ));
    json.push_str(&format!(
        "    \"total_rho_verified\": {},\n",
        total_rho_verified
    ));
    json.push_str(&format!(
        "    \"ladder_mean_rho_over_grover\": {:.6},\n",
        mean_lad_rho_over_grover
    ));
    json.push_str(&format!(
        "    \"ladder_ols_shor\": {},\n",
        fmt_ols(&ols_lad_shor)
    ));
    json.push_str(&format!(
        "    \"ladder_ols_grover\": {},\n",
        fmt_ols(&ols_lad_grover)
    ));
    json.push_str(&format!(
        "    \"ladder_ols_rho\": {},\n",
        fmt_ols(&ols_lad_rho)
    ));
    json.push_str(&format!(
        "    \"ladder_ols_rho_over_grover\": {},\n",
        fmt_ols(&ols_lad_ratio)
    ));
    json.push_str(&format!(
        "    \"combined_ols_shor\": {},\n",
        fmt_ols(&ols_all_shor)
    ));
    json.push_str(&format!(
        "    \"combined_ols_grover\": {},\n",
        fmt_ols(&ols_all_grover)
    ));
    json.push_str(&format!(
        "    \"combined_ols_rho\": {},\n",
        fmt_ols(&ols_all_rho)
    ));
    json.push_str(&format!(
        "    \"combined_ols_rho_over_grover\": {}\n",
        fmt_ols(&ols_all_ratio)
    ));
    json.push_str("  },\n");

    // Panel 3 Rows
    json.push_str("  \"panel3_rows\": [\n");
    for (idx, r) in all_p3.iter().enumerate() {
        let comma = if idx + 1 < all_p3.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"corpus\": \"{}\", \"curve_idx\": {}, \"bits\": {}, \"p\": {}, \"n\": {}, \"shor_expected_queries\": {:.6}, \"grover_live_full_sv\": {}, \"grover_t_star\": {}, \"grover_p_hit_sim\": {:.10}, \"grover_p_hit_analytic\": {:.10}, \"grover_abs_err\": {:.3e}, \"grover_expected_queries\": {:.6}, \"rho_targets\": {}, \"rho_verified\": {}, \"rho_restarts\": {}, \"rho_mean_steps\": {:.4}, \"rho_median_steps\": {:.4}, \"rho_over_grover_ratio\": {:.6}, \"rho_over_sqrt_n\": {:.6}}}{}\n",
            r.corpus, r.curve_idx, r.bits, r.p, r.n, r.shor_expected_queries,
            r.grover_live_full_sv, r.grover_t_star, r.grover_p_hit_sim, r.grover_p_hit_analytic,
            r.grover_abs_err, r.grover_expected_queries, r.rho_targets, r.rho_verified,
            r.rho_restarts, r.rho_mean_steps, r.rho_median_steps, r.rho_over_grover_ratio,
            r.rho_over_sqrt_n, comma
        ));
    }
    json.push_str("  ]\n");
    json.push_str("}\n");

    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("create output parent dir");
    }
    fs::write(&out_path, json).expect("write results.json");

    eprintln!(
        "Wave 71A complete: P1 QFT_N {}/{} (min mass {:.9}), QFT_2m {}/{} (min near {:.4}); P2 depol err {:.2e}, gamma=1 MI {:.2e}, L1 slope {:.4}, single MC slope {:.4}, bday MC slope {:.4}; P3 Shor {:.4} vs Grover {:.4} vs Rho {:.4} ({}/{} verified)",
        p1_qft_n_verified,
        p1_rows.len(),
        p1_min_qft_n_mass,
        p1_qft_2m_verified,
        p1_rows.len(),
        p1_min_2m_near_mass,
        max_depol_err,
        max_gamma1_mi,
        ols_l1_1d.slope,
        ols_single_mean.slope,
        ols_bday_mean.slope,
        ols_all_shor.slope,
        ols_all_grover.slope,
        ols_all_rho.slope,
        total_rho_verified,
        total_rho_targets
    );
}
