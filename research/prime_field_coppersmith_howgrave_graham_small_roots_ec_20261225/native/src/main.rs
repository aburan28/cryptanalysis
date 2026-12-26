#![forbid(unsafe_code)]

use prime_coppersmith_hg_ec::{
    format_f64, is_prime_u64, mod_mul_u64, ols_fit, parse_seeds_kv, run_cold_curve_audit,
    run_small_curve_dlp_wall, sample_prime_bits, sample_prime_order_curve,
    sample_prime_order_curve_bits, sample_rsa_modulus, solve_bivariate_linear_instance,
    solve_rsa_e3_instance, solve_rsa_partial_factor_instance, BivariateLinearRow, ColdCurveWallRow,
    OlsFit, RsaE3Row, RsaPartialFactorRow, SmallCurveDlpWallRow, SplitMix64,
};
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn fmt_ols_json(o: &OlsFit) -> String {
    format!(
        "{{\"n\":{},\"slope\":{},\"intercept\":{},\"r2\":{},\"ci95_low\":{},\"ci95_high\":{}}}",
        o.n,
        format_f64(o.slope),
        format_f64(o.intercept),
        format_f64(o.r2),
        format_f64(o.ci95_low),
        format_f64(o.ci95_high)
    )
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1usize;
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
            _ => {}
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty(), "usage: --seeds <SEEDS.json> --out <results.json>");
    assert!(!out_path.is_empty(), "usage: --seeds <SEEDS.json> --out <results.json>");

    let t_total = Instant::now();
    let seeds_text = fs::read_to_string(&seeds_path).expect("read SEEDS.json");
    let seeds = parse_seeds_kv(&seeds_text);
    let get_seed = |k: &str| *seeds.get(k).unwrap_or_else(|| panic!("missing seed {k}"));

    // ------------------------------------------------------------------------
    // Panel 1: 24 Stereotyped e = 3 RSA Moduli (36..54b)
    // ------------------------------------------------------------------------
    let rsa_bits: [u32; 24] = [
        36, 36, 38, 38, 40, 40, 42, 42, 44, 44, 44, 46, 46, 46, 48, 48, 48, 50, 50, 50, 52, 52, 54,
        54,
    ];
    let mut rng_p1 = SplitMix64::new(get_seed("panel1_rsa_e3_gen"));
    let mut p1_rows: Vec<RsaE3Row> = Vec::with_capacity(24);
    for (idx, &bits) in rsa_bits.iter().enumerate() {
        let (m, _, _) = sample_rsa_modulus(&mut rng_p1, bits, true);
        let x_bound = ((m as f64).powf(1.0 / 3.0 - 0.08).floor() as u64).max(8);
        let m0 = rng_p1.next_range(m / 4, (3 * m) / 4);
        let x_true = rng_p1.next_range(1, x_bound);
        let msg = (m0 + x_true) % m;
        let c = mod_mul_u64(mod_mul_u64(msg, msg, m), msg, m);
        p1_rows.push(solve_rsa_e3_instance(
            idx, bits, m, m0, c, x_bound, x_true, 3, 3, 0.99,
        ));
    }

    let p1_xs: Vec<f64> = p1_rows.iter().map(|r| (r.modulus_m as f64).log2()).collect();
    let p1_lll_ys: Vec<f64> = p1_rows.iter().map(|r| (r.lll_ops.max(1) as f64).log2()).collect();
    let p1_bf_ys: Vec<f64> = p1_rows
        .iter()
        .map(|r| (r.brute_force_evals.max(1) as f64).log2())
        .collect();
    let p1_lll_ols = ols_fit(&p1_xs, &p1_lll_ys);
    let p1_bf_ols = ols_fit(&p1_xs, &p1_bf_ys);
    let p1_norm_ok = p1_rows.iter().filter(|r| r.hg_norm_satisfied).count();
    let p1_verified = p1_rows.iter().filter(|r| r.verified).count();
    let p1_max_ratio = p1_rows
        .iter()
        .map(|r| r.hg_norm_ratio)
        .fold(0.0f64, f64::max);

    // ------------------------------------------------------------------------
    // Panel 2A: 24 Partial-Factor RSA Moduli (36..54b, |x| < M^(1/4 - 0.05))
    // ------------------------------------------------------------------------
    let mut rng_p2a = SplitMix64::new(get_seed("panel2_rsa_factor_gen"));
    let mut p2a_rows: Vec<RsaPartialFactorRow> = Vec::with_capacity(24);
    for (idx, &bits) in rsa_bits.iter().enumerate() {
        let (m, p, q) = sample_rsa_modulus(&mut rng_p2a, bits, false);
        let x_bound = ((m as f64).powf(0.25 - 0.05).floor() as u64).max(8);
        let mag = rng_p2a.next_range(1, x_bound) as i64;
        let x_true = if rng_p2a.next_u64() & 1 == 0 { mag } else { -mag };
        let p0 = (i128::from(p) - i128::from(x_true)) as u64;
        p2a_rows.push(solve_rsa_partial_factor_instance(
            idx, bits, m, p, q, p0, x_bound, x_true, 5, 5, 0.99,
        ));
    }
    let p2a_xs: Vec<f64> = p2a_rows.iter().map(|r| (r.modulus_m as f64).log2()).collect();
    let p2a_lll_ys: Vec<f64> = p2a_rows
        .iter()
        .map(|r| (r.lll_ops.max(1) as f64).log2())
        .collect();
    let p2a_lll_ols = ols_fit(&p2a_xs, &p2a_lll_ys);
    let p2a_verified = p2a_rows.iter().filter(|r| r.verified).count();
    let p2a_norm_ok = p2a_rows.iter().filter(|r| r.hg_norm_satisfied).count();

    // ------------------------------------------------------------------------
    // Panel 2B: 24 Bivariate Linear Congruences mod p (36..54b, |x|,|y| < p^(1/3))
    // ------------------------------------------------------------------------
    let mut rng_p2b = SplitMix64::new(get_seed("panel2_biv_gen"));
    let mut p2b_rows: Vec<BivariateLinearRow> = Vec::with_capacity(24);
    for (idx, &bits) in rsa_bits.iter().enumerate() {
        let p = sample_prime_bits(&mut rng_p2b, bits);
        let bound_xy = ((p as f64).powf(1.0 / 3.0).floor() as u64).max(8);
        let a = rng_p2b.next_range(2, p - 2);
        let b = rng_p2b.next_range(2, p - 2);
        let x_true = rng_p2b.next_range(1, bound_xy - 1) as i64;
        let y_true = rng_p2b.next_range(1, bound_xy - 1) as i64;
        let ax = mod_mul_u64(a, x_true as u64, p);
        let by = mod_mul_u64(b, y_true as u64, p);
        let s = (ax + by) % p;
        let c = if s == 0 { 0 } else { p - s };
        p2b_rows.push(solve_bivariate_linear_instance(
            idx, bits, p, a, b, c, bound_xy, x_true, y_true,
        ));
    }
    let p2b_verified = p2b_rows.iter().filter(|r| r.verified).count();
    let p2b_norm_ok = p2b_rows.iter().filter(|r| r.hg_both_satisfied).count();

    // ------------------------------------------------------------------------
    // Panel 3A.1: 16 Small Prime-Order Curves (p in [101, 509]) P_DLP Degree Wall
    // ------------------------------------------------------------------------
    let mut rng_p3a_small = SplitMix64::new(get_seed("panel3a_small_curves"));
    let small_primes: Vec<u64> = (101u64..=509).filter(|&p| is_prime_u64(p)).collect();
    let step = small_primes.len() / 16;
    let mut p3a_small_rows: Vec<SmallCurveDlpWallRow> = Vec::with_capacity(16);
    for idx in 0..16usize {
        let mut chosen = None;
        for offset in 0..step.max(1) + 4 {
            let p = small_primes[(idx * step + offset) % small_primes.len()];
            if let Some(c) = sample_prime_order_curve(&mut rng_p3a_small, p, true) {
                chosen = Some(c);
                break;
            }
        }
        let curve = chosen.expect("small prime-order curve with N < p");
        let k_secret = rng_p3a_small.next_range(2, curve.n - 2);
        p3a_small_rows.push(run_small_curve_dlp_wall(idx, &curve, k_secret));
    }
    let p3a_small_parity_ok = p3a_small_rows.iter().filter(|r| r.parity_verified).count();
    let p3a_small_collapsed = p3a_small_rows
        .iter()
        .filter(|r| !r.nontrivial_root_recoverable)
        .count();
    let p3a_small_max_bound_n = p3a_small_rows
        .iter()
        .map(|r| r.coppersmith_bound_n)
        .fold(0.0f64, f64::max);
    let p3a_small_min_deg_ratio = p3a_small_rows
        .iter()
        .map(|r| r.deg_ratio_n_minus_1)
        .fold(1.0f64, f64::min);

    // ------------------------------------------------------------------------
    // Panels 3A.2, 3B & 4: 28 Cold Prime-Order Curves (12..18b)
    // ------------------------------------------------------------------------
    let cold_bits: [u32; 28] = [
        12, 12, 12, 12, 13, 13, 13, 13, 14, 14, 14, 14, 15, 15, 15, 15, 16, 16, 16, 16, 17, 17, 17,
        17, 18, 18, 18, 18,
    ];
    let mut rng_curves = SplitMix64::new(get_seed("panel3_cold_curves"));
    let mut rng_cold = SplitMix64::new(get_seed("panel3_cold_targets"));
    let mut rng_lll = SplitMix64::new(get_seed("panel3b_lll_targets"));
    let mut rng_rho = SplitMix64::new(get_seed("panel4_rho_targets"));
    let rho_walk_seed_base = get_seed("panel4_rho_walks");

    let mut cold_rows: Vec<ColdCurveWallRow> = Vec::with_capacity(28);
    for (idx, &bits) in cold_bits.iter().enumerate() {
        let curve = sample_prime_order_curve_bits(&mut rng_curves, bits);
        cold_rows.push(run_cold_curve_audit(
            idx,
            bits,
            &curve,
            1000,
            200,
            4,
            &mut rng_cold,
            &mut rng_lll,
            &mut rng_rho,
            rho_walk_seed_base,
        ));
    }

    let cold_xs: Vec<f64> = cold_rows.iter().map(|r| (r.p as f64).log2()).collect();
    let cold_n_xs: Vec<f64> = cold_rows.iter().map(|r| (r.n as f64).log2()).collect();
    let s3_rel_work_ys: Vec<f64> = cold_rows
        .iter()
        .map(|r| r.optimistic_rel_work_b4.log2())
        .collect();
    let rho_ops_ys: Vec<f64> = cold_rows
        .iter()
        .map(|r| r.rho_mean_ops30.log2())
        .collect();
    let s3_rel_work_ols = ols_fit(&cold_xs, &s3_rel_work_ys);
    let rho_ops_ols = ols_fit(&cold_n_xs, &rho_ops_ys);

    let s3_m1_b3_ok = cold_rows.iter().filter(|r| r.s3_m1_b3_satisfied).count();
    let s3_m16_b3_ok = cold_rows.iter().filter(|r| r.s3_m16_b3_satisfied).count();
    let s3_m1_b4_ok = cold_rows.iter().filter(|r| r.s3_m1_b4_satisfied).count();
    let min_b3_m1_ratio = cold_rows
        .iter()
        .map(|r| r.s3_m1_b3_ratio)
        .fold(f64::INFINITY, f64::min);
    let min_b3_m16_ratio = cold_rows
        .iter()
        .map(|r| r.s3_m16_b3_ratio)
        .fold(f64::INFINITY, f64::min);

    let total_obs_b4: usize = cold_rows.iter().map(|r| r.obs_splits_b4).sum();
    let total_exp_b4: f64 = cold_rows.iter().map(|r| r.exp_splits_b4).sum();
    let total_obs_b3: usize = cold_rows.iter().map(|r| r.obs_splits_b3).sum();
    let total_exp_b3: f64 = cold_rows.iter().map(|r| r.exp_splits_b3).sum();
    let mean_exact_over_theo_b4: f64 = cold_rows
        .iter()
        .map(|r| r.exact_split_prob_b4 / r.theo_split_prob_b4)
        .sum::<f64>()
        / (cold_rows.len() as f64);

    let small_x_sig_curves = cold_rows.iter().filter(|r| r.small_x_z.abs() >= 3.5).count();
    let max_small_x_abs_z = cold_rows
        .iter()
        .map(|r| r.small_x_z.abs())
        .fold(0.0f64, f64::max);
    let mean_lll_auc =
        cold_rows.iter().map(|r| r.lll_leak_auc).sum::<f64>() / (cold_rows.len() as f64);
    let mean_lll_mi_bc =
        cold_rows.iter().map(|r| r.lll_leak_mi_bc).sum::<f64>() / (cold_rows.len() as f64);
    let max_lll_abs_z = cold_rows
        .iter()
        .map(|r| r.lll_leak_z.abs())
        .fold(0.0f64, f64::max);
    let lll_sig_curves = cold_rows
        .iter()
        .filter(|r| r.lll_leak_z.abs() >= 3.5)
        .count();

    let total_rho_verified: usize = cold_rows.iter().map(|r| r.rho_verified_count).sum();
    let max_rho_peak_bytes: usize = cold_rows
        .iter()
        .map(|r| r.rho_peak_bytes)
        .max()
        .unwrap_or(0);
    let rho_beats_s3_curves = cold_rows
        .iter()
        .filter(|r| r.s3_ops_ratio_vs_rho > 1.0)
        .count();

    let wall_s = t_total.elapsed().as_secs_f64();

    // ------------------------------------------------------------------------
    // Serialize Exact JSON Results
    // ------------------------------------------------------------------------
    let mut out = String::with_capacity(65_536);
    out.push_str("{\n");
    out.push_str("  \"study_id\": \"PRIME-COPPERSMITH-HOWGRAVE-GRAHAM-SMALL-ROOTS-LLL-EC-WALL-20261225\",\n");
    out.push_str("  \"experiment_id\": \"EXP-PCOP-001\",\n");
    out.push_str(&format!("  \"wall_s\": {},\n", format_f64(wall_s)));

    // Panel 1 summary
    out.push_str("  \"panel1_summary\": {\n");
    out.push_str(&format!("    \"total_moduli\": {},\n", p1_rows.len()));
    out.push_str(&format!("    \"hg_norm_satisfied\": {},\n", p1_norm_ok));
    out.push_str(&format!("    \"verified_recoveries\": {},\n", p1_verified));
    out.push_str(&format!("    \"max_hg_norm_ratio\": {},\n", format_f64(p1_max_ratio)));
    out.push_str(&format!("    \"lll_ops_ols\": {},\n", fmt_ols_json(&p1_lll_ols)));
    out.push_str(&format!("    \"brute_force_ols\": {}\n", fmt_ols_json(&p1_bf_ols)));
    out.push_str("  },\n");

    // Panel 2 summary
    out.push_str("  \"panel2_summary\": {\n");
    out.push_str(&format!("    \"factor_total\": {},\n", p2a_rows.len()));
    out.push_str(&format!("    \"factor_hg_norm_satisfied\": {},\n", p2a_norm_ok));
    out.push_str(&format!("    \"factor_verified\": {},\n", p2a_verified));
    out.push_str(&format!("    \"factor_lll_ops_ols\": {},\n", fmt_ols_json(&p2a_lll_ols)));
    out.push_str(&format!("    \"biv_total\": {},\n", p2b_rows.len()));
    out.push_str(&format!("    \"biv_hg_both_satisfied\": {},\n", p2b_norm_ok));
    out.push_str(&format!("    \"biv_verified\": {}\n", p2b_verified));
    out.push_str("  },\n");

    // Panel 3A summary
    out.push_str("  \"panel3a_summary\": {\n");
    out.push_str(&format!("    \"small_curves_total\": {},\n", p3a_small_rows.len()));
    out.push_str(&format!("    \"small_curves_parity_ok\": {},\n", p3a_small_parity_ok));
    out.push_str(&format!("    \"small_curves_collapsed_lt_2\": {},\n", p3a_small_collapsed));
    out.push_str(&format!(
        "    \"small_curves_max_coppersmith_bound_n\": {},\n",
        format_f64(p3a_small_max_bound_n)
    ));
    out.push_str(&format!(
        "    \"small_curves_min_deg_ratio\": {},\n",
        format_f64(p3a_small_min_deg_ratio)
    ));
    out.push_str(&format!("    \"cold_curves_total\": {},\n", cold_rows.len()));
    out.push_str(&format!("    \"s3_m1_b3_satisfied\": {},\n", s3_m1_b3_ok));
    out.push_str(&format!("    \"s3_m16_b3_satisfied\": {},\n", s3_m16_b3_ok));
    out.push_str(&format!("    \"s3_m1_b4_satisfied\": {},\n", s3_m1_b4_ok));
    out.push_str(&format!("    \"min_b3_m1_norm_ratio\": {},\n", format_f64(min_b3_m1_ratio)));
    out.push_str(&format!("    \"min_b3_m16_norm_ratio\": {},\n", format_f64(min_b3_m16_ratio)));
    out.push_str(&format!("    \"total_obs_splits_b4\": {},\n", total_obs_b4));
    out.push_str(&format!("    \"total_exp_splits_b4\": {},\n", format_f64(total_exp_b4)));
    out.push_str(&format!(
        "    \"obs_over_exp_b4\": {},\n",
        format_f64((total_obs_b4 as f64) / total_exp_b4.max(1e-9))
    ));
    out.push_str(&format!("    \"total_obs_splits_b3\": {},\n", total_obs_b3));
    out.push_str(&format!("    \"total_exp_splits_b3\": {},\n", format_f64(total_exp_b3)));
    out.push_str(&format!(
        "    \"obs_over_exp_b3\": {},\n",
        format_f64((total_obs_b3 as f64) / total_exp_b3.max(1e-9))
    ));
    out.push_str(&format!(
        "    \"mean_exact_over_theo_b4\": {},\n",
        format_f64(mean_exact_over_theo_b4)
    ));
    out.push_str(&format!(
        "    \"s3_b4_optimistic_rel_work_ols\": {}\n",
        fmt_ols_json(&s3_rel_work_ols)
    ));
    out.push_str("  },\n");

    // Panel 3B summary
    out.push_str("  \"panel3b_summary\": {\n");
    out.push_str(&format!("    \"total_cold_targets\": {},\n", cold_rows.len() * 1000));
    out.push_str(&format!("    \"total_lll_leakage_targets\": {},\n", cold_rows.len() * 200));
    out.push_str(&format!("    \"small_x_sig_curves\": {},\n", small_x_sig_curves));
    out.push_str(&format!("    \"max_small_x_abs_z\": {},\n", format_f64(max_small_x_abs_z)));
    out.push_str(&format!("    \"mean_lll_auc\": {},\n", format_f64(mean_lll_auc)));
    out.push_str(&format!("    \"mean_lll_mi_bc\": {},\n", format_f64(mean_lll_mi_bc)));
    out.push_str(&format!("    \"max_lll_abs_z\": {},\n", format_f64(max_lll_abs_z)));
    out.push_str(&format!("    \"lll_sig_curves\": {}\n", lll_sig_curves));
    out.push_str("  },\n");

    // Panel 4 summary
    out.push_str("  \"panel4_summary\": {\n");
    out.push_str(&format!("    \"rho_total_targets\": {},\n", cold_rows.len() * 4));
    out.push_str(&format!("    \"rho_verified\": {},\n", total_rho_verified));
    out.push_str(&format!("    \"rho_max_peak_bytes\": {},\n", max_rho_peak_bytes));
    out.push_str(&format!("    \"rho_ops30_ols\": {},\n", fmt_ols_json(&rho_ops_ols)));
    out.push_str(&format!("    \"rho_beats_s3_curves\": {}\n", rho_beats_s3_curves));
    out.push_str("  },\n");

    // Detailed rows
    out.push_str("  \"panel1_rows\": [\n");
    for (idx, r) in p1_rows.iter().enumerate() {
        let comma = if idx + 1 < p1_rows.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"index\":{},\"bits\":{},\"modulus_m\":{},\"x_bound\":{},\"x_true\":{},\"x_recovered\":{},\"hg_norm_satisfied\":{},\"hg_norm_ratio\":{},\"lll_ops\":{},\"lll_swaps\":{},\"brute_force_evals\":{},\"wall_ms\":{},\"verified\":{}}}{}\n",
            r.index, r.bits, r.modulus_m, r.x_bound, r.x_true,
            r.x_recovered.map_or_else(|| "null".to_string(), |v| v.to_string()),
            r.hg_norm_satisfied, format_f64(r.hg_norm_ratio),
            r.lll_ops, r.lll_swaps, r.brute_force_evals, format_f64(r.wall_ms), r.verified, comma
        ));
    }
    out.push_str("  ],\n");

    out.push_str("  \"panel2_factor_rows\": [\n");
    for (idx, r) in p2a_rows.iter().enumerate() {
        let comma = if idx + 1 < p2a_rows.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"index\":{},\"bits\":{},\"modulus_m\":{},\"p_true\":{},\"q_true\":{},\"x_bound\":{},\"x_true\":{},\"p_recovered\":{},\"hg_norm_satisfied\":{},\"hg_norm_ratio\":{},\"lll_ops\":{},\"wall_ms\":{},\"verified\":{}}}{}\n",
            r.index, r.bits, r.modulus_m, r.p_true, r.q_true, r.x_bound, r.x_true,
            r.p_recovered.map_or_else(|| "null".to_string(), |v| v.to_string()),
            r.hg_norm_satisfied, format_f64(r.hg_norm_ratio), r.lll_ops, format_f64(r.wall_ms), r.verified, comma
        ));
    }
    out.push_str("  ],\n");

    out.push_str("  \"panel2_biv_rows\": [\n");
    for (idx, r) in p2b_rows.iter().enumerate() {
        let comma = if idx + 1 < p2b_rows.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"index\":{},\"bits\":{},\"p\":{},\"bound_xy\":{},\"x_true\":{},\"y_true\":{},\"hg_both_satisfied\":{},\"hg_max_ratio\":{},\"lll_ops\":{},\"wall_ms\":{},\"verified\":{}}}{}\n",
            r.index, r.bits, r.p, r.bound_xy, r.x_true, r.y_true,
            r.hg_both_satisfied, format_f64(r.hg_max_ratio), r.lll_ops, format_f64(r.wall_ms), r.verified, comma
        ));
    }
    out.push_str("  ],\n");

    out.push_str("  \"panel3a_small_rows\": [\n");
    for (idx, r) in p3a_small_rows.iter().enumerate() {
        let comma = if idx + 1 < p3a_small_rows.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"index\":{},\"p\":{},\"n\":{},\"k_secret\":{},\"interp_degree\":{},\"deg_ratio_n_minus_1\":{},\"coppersmith_bound_n\":{},\"coppersmith_bound_p\":{},\"nontrivial_root_recoverable\":{},\"parity_verified\":{}}}{}\n",
            r.index, r.p, r.n, r.k_secret, r.interp_degree,
            format_f64(r.deg_ratio_n_minus_1), format_f64(r.coppersmith_bound_n),
            format_f64(r.coppersmith_bound_p), r.nontrivial_root_recoverable, r.parity_verified, comma
        ));
    }
    out.push_str("  ],\n");

    out.push_str("  \"cold_curve_rows\": [\n");
    for (idx, r) in cold_rows.iter().enumerate() {
        let comma = if idx + 1 < cold_rows.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"index\":{},\"bits\":{},\"p\":{},\"n\":{},\"b3\":{},\"b4\":{},\"s3_m1_b3_satisfied\":{},\"s3_m1_b3_ratio\":{},\"s3_m16_b3_satisfied\":{},\"s3_m16_b3_ratio\":{},\"s3_m1_b4_satisfied\":{},\"s3_m1_b4_ratio\":{},\"fb_size_b4\":{},\"exact_split_prob_b4\":{},\"theo_split_prob_b4\":{},\"obs_splits_b4\":{},\"exp_splits_b4\":{},\"optimistic_rel_work_b4\":{},\"fb_size_b3\":{},\"exact_split_prob_b3\":{},\"obs_splits_b3\":{},\"exp_splits_b3\":{},\"small_x_hits\":{},\"small_x_exp\":{},\"small_x_z\":{},\"lll_leak_auc\":{},\"lll_leak_mi_bc\":{},\"lll_leak_z\":{},\"rho_mean_ops30\":{},\"rho_mean_steps\":{},\"rho_peak_bytes\":{},\"rho_verified_count\":{},\"s3_ops_ratio_vs_rho\":{}}}{}\n",
            r.index, r.bits, r.p, r.n, r.b3, r.b4,
            r.s3_m1_b3_satisfied, format_f64(r.s3_m1_b3_ratio),
            r.s3_m16_b3_satisfied, format_f64(r.s3_m16_b3_ratio),
            r.s3_m1_b4_satisfied, format_f64(r.s3_m1_b4_ratio),
            r.fb_size_b4, format_f64(r.exact_split_prob_b4), format_f64(r.theo_split_prob_b4),
            r.obs_splits_b4, format_f64(r.exp_splits_b4), format_f64(r.optimistic_rel_work_b4),
            r.fb_size_b3, format_f64(r.exact_split_prob_b3),
            r.obs_splits_b3, format_f64(r.exp_splits_b3),
            r.small_x_hits, format_f64(r.small_x_exp), format_f64(r.small_x_z),
            format_f64(r.lll_leak_auc), format_f64(r.lll_leak_mi_bc), format_f64(r.lll_leak_z),
            format_f64(r.rho_mean_ops30), format_f64(r.rho_mean_steps),
            r.rho_peak_bytes, r.rho_verified_count, format_f64(r.s3_ops_ratio_vs_rho), comma
        ));
    }
    out.push_str("  ]\n");
    out.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create output dir");
    }
    fs::write(&out_path, out).expect("write results.json");

    eprintln!(
        "Wave 103A done in {:.3}s | P1 e=3 RSA {}/24 (OLS {:.4}) | P2 factor {}/24 (OLS {:.4}), biv {}/24 | P3A small {}/16 collapsed (max N^(1/d)={:.4}), cold S3 m1/m16 B3 {}/{}/28, B4 rel-work OLS {:.4} | P3B AUC {:.4} MI {:.4} max|Z| {:.2} | P4 rho {}/112 (OLS {:.4}, beats S3 {}/28)",
        wall_s,
        p1_verified, p1_lll_ols.slope,
        p2a_verified, p2a_lll_ols.slope, p2b_verified,
        p3a_small_collapsed, p3a_small_max_bound_n,
        s3_m1_b3_ok, s3_m16_b3_ok, s3_rel_work_ols.slope,
        mean_lll_auc, mean_lll_mi_bc, max_lll_abs_z,
        total_rho_verified, rho_ops_ols.slope, rho_beats_s3_curves
    );
}
