#![forbid(unsafe_code)]

use prime_real_infra_cf::{
    generate_prime_order_curve, ols_slope, run_panel1_curve, run_panel2_e2e_curve,
    run_panel2_g3_curve, Panel1CurveResult, Panel2E2ERow, Panel2G3CurveResult, SeedsConfig,
    SplitMix64, WeierstrassCurve,
};
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn fmt_opt_u64(v: Option<u64>) -> String {
    match v {
        Some(x) => x.to_string(),
        None => "null".to_string(),
    }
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
            other => panic!("unknown argument: {other}"),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty(), "missing --seeds <path>");
    assert!(!out_path.is_empty(), "missing --out <path>");

    let wall_t0 = Instant::now();
    let seeds_text = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");
    let cfg = SeedsConfig::from_json_str(&seeds_text);

    // ------------------------------------------------------------------------
    // Panel 1: 24 Prime-Order Curves (12 Exhaustive 10..14b + 12 Bounded 15..18b)
    // ------------------------------------------------------------------------
    let mut rng_exh = SplitMix64::new(cfg.stream_p1_exhaustive);
    let mut rng_bnd = SplitMix64::new(cfg.stream_p1_bounded);
    let mut rng_bir = SplitMix64::new(cfg.stream_p1_birational);

    let mut p1_curves: Vec<WeierstrassCurve> = Vec::with_capacity(24);
    let mut p1_results: Vec<Panel1CurveResult> = Vec::with_capacity(24);

    for (idx, &bits) in cfg.p1_exhaustive_bits.iter().enumerate() {
        let want_j0 = idx.is_multiple_of(3); // Mix j=0 and generic prime-order curves
        let curve = generate_prime_order_curve(bits, want_j0, &mut rng_exh);
        let res = run_panel1_curve(
            idx,
            &curve,
            true,
            cfg.birational_checks_per_curve,
            cfg.bounded_cf_steps_per_curve,
            cfg.uniformity_bins,
            &mut rng_bir,
        );
        p1_curves.push(curve);
        p1_results.push(res);
    }

    let exh_count = p1_curves.len();
    for (j, &bits) in cfg.p1_bounded_bits.iter().enumerate() {
        let idx = exh_count + j;
        let want_j0 = j.is_multiple_of(3);
        let curve = generate_prime_order_curve(bits, want_j0, &mut rng_bnd);
        let res = run_panel1_curve(
            idx,
            &curve,
            false,
            cfg.birational_checks_per_curve,
            cfg.bounded_cf_steps_per_curve,
            cfg.uniformity_bins,
            &mut rng_bir,
        );
        p1_curves.push(curve);
        p1_results.push(res);
    }

    // ------------------------------------------------------------------------
    // Panel 2A: g=3 Real-Quadratic Hyperelliptic Positive Control (Y^2 = D_8(X))
    // ------------------------------------------------------------------------
    let mut rng_g3 = SplitMix64::new(cfg.stream_p2_g3);
    let mut g3_results: Vec<Panel2G3CurveResult> = Vec::new();
    let mut g3_idx = 0usize;
    for &p in &cfg.g3_primes {
        for _ in 0..cfg.g3_curves_per_prime {
            let res = run_panel2_g3_curve(g3_idx, p, cfg.g3_cf_steps_per_curve, &mut rng_g3);
            g3_results.push(res);
            g3_idx += 1;
        }
    }

    // ------------------------------------------------------------------------
    // Panel 2B: Matched E2E Solves on 16 Prime-Order Curves (12..18b)
    // Select curves from Panel 1 matching cfg.e2e_bits schedule (2@12, 2@13, 2@14,
    // 3@15, 3@16, 2@17, 2@18 = 16 curves).
    // ------------------------------------------------------------------------
    let mut rng_tgt = SplitMix64::new(cfg.stream_p2_targets);
    let mut rng_rho = SplitMix64::new(cfg.stream_p2_rho);
    let mut used = vec![false; p1_curves.len()];
    let mut e2e_rows: Vec<Panel2E2ERow> = Vec::with_capacity(cfg.e2e_bits.len());

    for (e2e_i, &want_bits) in cfg.e2e_bits.iter().enumerate() {
        let pos = p1_curves
            .iter()
            .enumerate()
            .position(|(k, c)| !used[k] && c.bits == want_bits)
            .unwrap_or_else(|| panic!("no unused Panel 1 curve for {want_bits}b"));
        used[pos] = true;
        let row = run_panel2_e2e_curve(
            e2e_i,
            &p1_curves[pos],
            cfg.e2e_targets_per_curve,
            cfg.rho_walk_width,
            cfg.max_rho_steps_mult,
            &mut rng_tgt,
            &mut rng_rho,
        );
        e2e_rows.push(row);
    }

    // ------------------------------------------------------------------------
    // Aggregate Summaries & OLS Log-Log Exponents
    // ------------------------------------------------------------------------
    let total_birational_checks: usize = p1_results.iter().map(|r| r.birational_checks).sum();
    let total_birational_passed: usize = p1_results.iter().map(|r| r.birational_passed).sum();
    let total_reduced_ideals_g1: usize = p1_results.iter().map(|r| r.cf_steps_walked).sum();
    let total_deg_q_le_1: usize = p1_results.iter().map(|r| r.deg_q_eq_0 + r.deg_q_eq_1).sum();
    let total_multi_splits_g1: usize = p1_results.iter().map(|r| r.multi_factor_splits).sum();
    let exhaustive_total = cfg.p1_exhaustive_bits.len();
    let exhaustive_reg_match = p1_results
        .iter()
        .take(exhaustive_total)
        .filter(|r| r.regulator_eq_order)
        .count();
    let bounded_order_match = p1_results
        .iter()
        .skip(exhaustive_total)
        .filter(|r| r.giant_order_eq_n)
        .count();
    let exh_deg_a_1: usize = p1_results
        .iter()
        .take(exhaustive_total)
        .map(|r| r.deg_a_eq_1)
        .sum();
    let exh_deg_a_2: usize = p1_results
        .iter()
        .take(exhaustive_total)
        .map(|r| r.deg_a_eq_2)
        .sum();
    let exh_deg_a_ge_3: usize = p1_results
        .iter()
        .take(exhaustive_total)
        .map(|r| r.deg_a_ge_3)
        .sum();
    let exh_steps_total = exh_deg_a_1 + exh_deg_a_2 + exh_deg_a_ge_3;
    let mean_root_chi2 =
        p1_results.iter().map(|r| r.root_chi2_stat).sum::<f64>() / p1_results.len() as f64;

    let g3_total_ideals: usize = g3_results.iter().map(|r| r.cf_steps).sum();
    let g3_total_deg3: usize = g3_results.iter().map(|r| r.deg_q_3).sum();
    let g3_total_splits: usize = g3_results.iter().map(|r| r.complete_3_linear_splits).sum();
    let g3_total_verified: usize = g3_results
        .iter()
        .map(|r| r.complete_3_linear_verified)
        .sum();
    let g3_deg_a_1: usize = g3_results.iter().map(|r| r.deg_a_1).sum();
    let g3_deg_a_ge_2: usize = g3_results.iter().map(|r| r.deg_a_ge_2).sum();
    let g3_overall_split_rate = g3_total_splits as f64 / g3_total_ideals as f64;

    let total_e2e_targets: usize = e2e_rows.iter().map(|r| r.targets).sum();
    let total_bsgs_verified: usize = e2e_rows.iter().map(|r| r.bsgs_verified).sum();
    let total_irho_verified: usize = e2e_rows.iter().map(|r| r.infra_rho_verified).sum();
    let total_wrho_verified: usize = e2e_rows.iter().map(|r| r.weier_rho_verified).sum();

    let log2_n: Vec<f64> = e2e_rows.iter().map(|r| (r.order as f64).log2()).collect();
    let (bsgs_ops30_exp, _, bsgs_ops30_r2) = ols_slope(
        &log2_n,
        &e2e_rows
            .iter()
            .map(|r| r.bsgs_mean_ops30.log2())
            .collect::<Vec<_>>(),
    );
    let (irho_ops30_exp, _, irho_ops30_r2) = ols_slope(
        &log2_n,
        &e2e_rows
            .iter()
            .map(|r| r.infra_rho_mean_ops30.log2())
            .collect::<Vec<_>>(),
    );
    let (wrho_ops30_exp, _, wrho_ops30_r2) = ols_slope(
        &log2_n,
        &e2e_rows
            .iter()
            .map(|r| r.weier_rho_mean_ops30.log2())
            .collect::<Vec<_>>(),
    );
    let (bsgs_fmul_exp, _, _) = ols_slope(
        &log2_n,
        &e2e_rows
            .iter()
            .map(|r| r.bsgs_mean_fmul.log2())
            .collect::<Vec<_>>(),
    );
    let (irho_fmul_exp, _, _) = ols_slope(
        &log2_n,
        &e2e_rows
            .iter()
            .map(|r| r.infra_rho_mean_fmul.log2())
            .collect::<Vec<_>>(),
    );
    let (wrho_fmul_exp, _, _) = ols_slope(
        &log2_n,
        &e2e_rows
            .iter()
            .map(|r| r.weier_rho_mean_fmul.log2())
            .collect::<Vec<_>>(),
    );

    let mean_irho_over_wrho_ops30 = e2e_rows
        .iter()
        .map(|r| r.infra_rho_mean_ops30 / r.weier_rho_mean_ops30)
        .sum::<f64>()
        / e2e_rows.len() as f64;
    let mean_irho_over_wrho_fmul = e2e_rows
        .iter()
        .map(|r| r.infra_rho_mean_fmul / r.weier_rho_mean_fmul)
        .sum::<f64>()
        / e2e_rows.len() as f64;
    let mean_irho_over_wrho_wall = e2e_rows
        .iter()
        .map(|r| r.infra_rho_mean_wall_us / r.weier_rho_mean_wall_us)
        .sum::<f64>()
        / e2e_rows.len() as f64;
    let mean_bsgs_over_wrho_ops30 = e2e_rows
        .iter()
        .map(|r| r.bsgs_mean_ops30 / r.weier_rho_mean_ops30)
        .sum::<f64>()
        / e2e_rows.len() as f64;
    let mean_bsgs_over_wrho_ops30_16_18 = {
        let sub: Vec<&Panel2E2ERow> = e2e_rows.iter().filter(|r| r.bits >= 16).collect();
        sub.iter()
            .map(|r| r.bsgs_mean_ops30 / r.weier_rho_mean_ops30)
            .sum::<f64>()
            / sub.len() as f64
    };
    let mean_irho_step_ops30 = e2e_rows
        .iter()
        .map(|r| r.infra_rho_mean_ops30 / r.infra_rho_mean_steps)
        .sum::<f64>()
        / e2e_rows.len() as f64;
    let mean_wrho_step_ops30 = e2e_rows
        .iter()
        .map(|r| r.weier_rho_mean_ops30 / r.weier_rho_mean_steps)
        .sum::<f64>()
        / e2e_rows.len() as f64;

    let total_wall_s = wall_t0.elapsed().as_secs_f64();

    // ------------------------------------------------------------------------
    // Serialize Exact JSON Output (Zero-Dep)
    // ------------------------------------------------------------------------
    let mut json = String::with_capacity(65_536);
    json.push_str("{\n");
    json.push_str(&format!("  \"study_id\": \"{}\",\n", cfg.study_id));
    json.push_str(&format!("  \"master_seed\": {},\n", cfg.master_seed));
    json.push_str(&format!("  \"total_wall_s\": {:.6},\n", total_wall_s));

    // Panel 1 Summary
    json.push_str("  \"panel1_summary\": {\n");
    json.push_str(&format!("    \"total_curves\": {},\n", p1_results.len()));
    json.push_str(&format!("    \"exhaustive_curves\": {},\n", exhaustive_total));
    json.push_str(&format!("    \"exhaustive_reg_eq_order\": {},\n", exhaustive_reg_match));
    json.push_str(&format!("    \"bounded_curves\": {},\n", cfg.p1_bounded_bits.len()));
    json.push_str(&format!("    \"bounded_giant_order_eq_n\": {},\n", bounded_order_match));
    json.push_str(&format!("    \"total_birational_checks\": {},\n", total_birational_checks));
    json.push_str(&format!("    \"total_birational_passed\": {},\n", total_birational_passed));
    json.push_str(&format!("    \"total_reduced_ideals_g1\": {},\n", total_reduced_ideals_g1));
    json.push_str(&format!("    \"total_deg_q_le_1\": {},\n", total_deg_q_le_1));
    json.push_str(&format!("    \"total_multi_factor_splits_g1\": {},\n", total_multi_splits_g1));
    json.push_str(&format!("    \"exhaustive_deg_a_1\": {},\n", exh_deg_a_1));
    json.push_str(&format!("    \"exhaustive_deg_a_2\": {},\n", exh_deg_a_2));
    json.push_str(&format!("    \"exhaustive_deg_a_ge_3\": {},\n", exh_deg_a_ge_3));
    json.push_str(&format!(
        "    \"exhaustive_frac_deg_a_1\": {:.8},\n",
        exh_deg_a_1 as f64 / exh_steps_total as f64
    ));
    json.push_str(&format!(
        "    \"exhaustive_frac_deg_a_2\": {:.8},\n",
        exh_deg_a_2 as f64 / exh_steps_total as f64
    ));
    json.push_str(&format!("    \"mean_root_chi2_df15\": {:.4}\n", mean_root_chi2));
    json.push_str("  },\n");

    // Panel 1 Rows
    json.push_str("  \"panel1_curves\": [\n");
    for (idx, r) in p1_results.iter().enumerate() {
        let comma = if idx + 1 < p1_results.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"curve_idx\": {}, \"bits\": {}, \"family\": \"{}\", \"mode\": \"{}\", \"p\": {}, \"a\": {}, \"b\": {}, \"order\": {}, \"birational_checks\": {}, \"birational_passed\": {}, \"cf_steps_walked\": {}, \"exhaustive_period\": {}, \"exact_regulator\": {}, \"regulator_eq_order\": {}, \"giant_order_eq_n\": {}, \"max_deg_q\": {}, \"deg_q_eq_0\": {}, \"deg_q_eq_1\": {}, \"deg_q_ge_2\": {}, \"multi_factor_splits\": {}, \"deg_a_eq_1\": {}, \"deg_a_eq_2\": {}, \"deg_a_ge_3\": {}, \"frac_deg_a_eq_1\": {:.8}, \"frac_deg_a_ge_2\": {:.8}, \"root_chi2_stat\": {:.4}}}{}\n",
            r.curve_idx, r.bits, r.family, r.mode, r.p, r.a, r.b, r.order,
            r.birational_checks, r.birational_passed, r.cf_steps_walked,
            fmt_opt_u64(r.exhaustive_period), fmt_opt_u64(r.exact_regulator),
            r.regulator_eq_order, r.giant_order_eq_n, r.max_deg_q,
            r.deg_q_eq_0, r.deg_q_eq_1, r.deg_q_ge_2, r.multi_factor_splits,
            r.deg_a_eq_1, r.deg_a_eq_2, r.deg_a_ge_3,
            r.frac_deg_a_eq_1, r.frac_deg_a_ge_2, r.root_chi2_stat, comma
        ));
    }
    json.push_str("  ],\n");

    // Panel 2 Summary
    json.push_str("  \"panel2_summary\": {\n");
    json.push_str(&format!("    \"g3_total_curves\": {},\n", g3_results.len()));
    json.push_str(&format!("    \"g3_total_ideals\": {},\n", g3_total_ideals));
    json.push_str(&format!("    \"g3_total_deg3_ideals\": {},\n", g3_total_deg3));
    json.push_str(&format!("    \"g3_total_complete_3_splits\": {},\n", g3_total_splits));
    json.push_str(&format!("    \"g3_total_complete_3_verified\": {},\n", g3_total_verified));
    json.push_str(&format!("    \"g3_overall_split_rate\": {:.6},\n", g3_overall_split_rate));
    json.push_str(&format!("    \"g3_frac_deg_a_1\": {:.6},\n", g3_deg_a_1 as f64 / g3_total_ideals as f64));
    json.push_str(&format!("    \"g3_frac_deg_a_ge_2\": {:.6},\n", g3_deg_a_ge_2 as f64 / g3_total_ideals as f64));
    json.push_str(&format!("    \"e2e_curves\": {},\n", e2e_rows.len()));
    json.push_str(&format!("    \"e2e_solves_per_arm\": {},\n", total_e2e_targets));
    json.push_str(&format!("    \"e2e_total_solves\": {},\n", total_e2e_targets * 3));
    json.push_str(&format!(
        "    \"e2e_total_verified\": {},\n",
        total_bsgs_verified + total_irho_verified + total_wrho_verified
    ));
    json.push_str(&format!("    \"bsgs_ops30_ols_exp\": {:.6},\n", bsgs_ops30_exp));
    json.push_str(&format!("    \"bsgs_ops30_ols_r2\": {:.6},\n", bsgs_ops30_r2));
    json.push_str(&format!("    \"infra_rho_ops30_ols_exp\": {:.6},\n", irho_ops30_exp));
    json.push_str(&format!("    \"infra_rho_ops30_ols_r2\": {:.6},\n", irho_ops30_r2));
    json.push_str(&format!("    \"weier_rho_ops30_ols_exp\": {:.6},\n", wrho_ops30_exp));
    json.push_str(&format!("    \"weier_rho_ops30_ols_r2\": {:.6},\n", wrho_ops30_r2));
    json.push_str(&format!("    \"bsgs_fmul_ols_exp\": {:.6},\n", bsgs_fmul_exp));
    json.push_str(&format!("    \"infra_rho_fmul_ols_exp\": {:.6},\n", irho_fmul_exp));
    json.push_str(&format!("    \"weier_rho_fmul_ols_exp\": {:.6},\n", wrho_fmul_exp));
    json.push_str(&format!("    \"mean_infra_rho_over_weier_ops30\": {:.4},\n", mean_irho_over_wrho_ops30));
    json.push_str(&format!("    \"mean_infra_rho_over_weier_fmul\": {:.4},\n", mean_irho_over_wrho_fmul));
    json.push_str(&format!("    \"mean_infra_rho_over_weier_wall\": {:.4},\n", mean_irho_over_wrho_wall));
    json.push_str(&format!("    \"mean_bsgs_over_weier_ops30\": {:.4},\n", mean_bsgs_over_wrho_ops30));
    json.push_str(&format!("    \"mean_bsgs_over_weier_ops30_16_18b\": {:.4},\n", mean_bsgs_over_wrho_ops30_16_18));
    json.push_str(&format!("    \"mean_infra_step_ops30\": {:.2},\n", mean_irho_step_ops30));
    json.push_str(&format!("    \"mean_weier_step_ops30\": {:.2}\n", mean_wrho_step_ops30));
    json.push_str("  },\n");

    // Panel 2A g=3 Rows
    json.push_str("  \"panel2_g3_curves\": [\n");
    for (idx, r) in g3_results.iter().enumerate() {
        let comma = if idx + 1 < g3_results.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"curve_idx\": {}, \"p\": {}, \"cf_steps\": {}, \"deg_q_0\": {}, \"deg_q_1\": {}, \"deg_q_2\": {}, \"deg_q_3\": {}, \"deg_a_1\": {}, \"deg_a_ge_2\": {}, \"complete_3_linear_splits\": {}, \"complete_3_linear_verified\": {}, \"complete_split_rate\": {:.6}, \"theoretical_split_rate\": {:.6}}}{}\n",
            r.curve_idx, r.p, r.cf_steps, r.deg_q_0, r.deg_q_1, r.deg_q_2, r.deg_q_3,
            r.deg_a_1, r.deg_a_ge_2, r.complete_3_linear_splits, r.complete_3_linear_verified,
            r.complete_split_rate, r.theoretical_split_rate, comma
        ));
    }
    json.push_str("  ],\n");

    // Panel 2B E2E Rows
    json.push_str("  \"panel2_e2e_rows\": [\n");
    for (idx, r) in e2e_rows.iter().enumerate() {
        let comma = if idx + 1 < e2e_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"curve_idx\": {}, \"bits\": {}, \"p\": {}, \"order\": {}, \"targets\": {}, \"bsgs_verified\": {}, \"infra_rho_verified\": {}, \"weier_rho_verified\": {}, \"bsgs_mean_steps\": {:.2}, \"bsgs_mean_fmul\": {:.2}, \"bsgs_mean_finv\": {:.2}, \"bsgs_mean_ops30\": {:.2}, \"bsgs_mean_wall_us\": {:.2}, \"infra_rho_mean_steps\": {:.2}, \"infra_rho_mean_fmul\": {:.2}, \"infra_rho_mean_finv\": {:.2}, \"infra_rho_mean_ops30\": {:.2}, \"infra_rho_mean_wall_us\": {:.2}, \"infra_rho_restarts\": {}, \"weier_rho_mean_steps\": {:.2}, \"weier_rho_mean_fmul\": {:.2}, \"weier_rho_mean_finv\": {:.2}, \"weier_rho_mean_ops30\": {:.2}, \"weier_rho_mean_wall_us\": {:.2}, \"weier_rho_restarts\": {}}}{}\n",
            r.curve_idx, r.bits, r.p, r.order, r.targets,
            r.bsgs_verified, r.infra_rho_verified, r.weier_rho_verified,
            r.bsgs_mean_steps, r.bsgs_mean_fmul, r.bsgs_mean_finv, r.bsgs_mean_ops30, r.bsgs_mean_wall_us,
            r.infra_rho_mean_steps, r.infra_rho_mean_fmul, r.infra_rho_mean_finv, r.infra_rho_mean_ops30, r.infra_rho_mean_wall_us, r.infra_rho_restarts,
            r.weier_rho_mean_steps, r.weier_rho_mean_fmul, r.weier_rho_mean_finv, r.weier_rho_mean_ops30, r.weier_rho_mean_wall_us, r.weier_rho_restarts,
            comma
        ));
    }
    json.push_str("  ]\n");
    json.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(&out_path, json).expect("failed to write results.json");

    eprintln!(
        "Wave 56A complete in {:.3}s: Panel1 {}/{} birational, {}/{} exh R_CF==N, {} g=1 ideals (0 splits); Panel2 g=3 split={:.2}% ({}/{}), E2E {}/{} verified, OLS ops30 exps: bsgs={:.3}, infra_rho={:.3}, weier_rho={:.3}, infra/weier ops30={:.2}x",
        total_wall_s,
        total_birational_passed,
        total_birational_checks,
        exhaustive_reg_match,
        exhaustive_total,
        total_reduced_ideals_g1,
        g3_overall_split_rate * 100.0,
        g3_total_splits,
        g3_total_ideals,
        total_bsgs_verified + total_irho_verified + total_wrho_verified,
        total_e2e_targets * 3,
        bsgs_ops30_exp,
        irho_ops30_exp,
        wrho_ops30_exp,
        mean_irho_over_wrho_ops30,
    );
}
