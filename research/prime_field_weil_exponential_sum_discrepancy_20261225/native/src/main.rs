#![forbid(unsafe_code)]

use prime_weil_exp_discrepancy::{
    parse_json, run_panel1a, run_panel1b, run_panel1c, run_panel2, run_panel3, Panel2Config,
    Panel3Config, SplitMix64,
};
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn fmt_f(v: f64) -> String {
    if !v.is_finite() {
        panic!("non-finite float in JSON output");
    }
    format!("{v:.6}")
}

fn fmt_e(v: f64) -> String {
    if !v.is_finite() {
        panic!("non-finite float in JSON output");
    }
    format!("{v:.3e}")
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
            other => panic!("unknown argument: {other}"),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty(), "missing --seeds");
    assert!(!out_path.is_empty(), "missing --out");

    let t0 = Instant::now();
    let raw_seeds = fs::read_to_string(&seeds_path).expect("read SEEDS.json");
    let cfg = parse_json(&raw_seeds).expect("parse SEEDS.json");
    let streams = cfg.get("streams").expect("streams");

    let mut rng_1a = SplitMix64::new(streams.get("panel1a_cm_primes").unwrap().as_u64());
    let mut rng_1b = SplitMix64::new(streams.get("panel1b_linear_anomalous").unwrap().as_u64());
    let mut rng_1c = SplitMix64::new(streams.get("panel1c_weil_bombieri").unwrap().as_u64());
    let mut rng_2c = SplitMix64::new(streams.get("panel2_cold_curves").unwrap().as_u64());
    let mut rng_2p = SplitMix64::new(streams.get("panel2_null_perms").unwrap().as_u64());
    let mut rng_3p = SplitMix64::new(streams.get("panel3_peak_search").unwrap().as_u64());
    let mut rng_3rc = SplitMix64::new(streams.get("panel3_rho_curves").unwrap().as_u64());
    let mut rng_3rt = SplitMix64::new(streams.get("panel3_rho_targets").unwrap().as_u64());
    let mut rng_3rw = SplitMix64::new(streams.get("panel3_rho_walks").unwrap().as_u64());

    let p1a_bits = cfg.get("panel1a_cm_bits").unwrap().as_vec_u32();
    let p1b_bits = cfg.get("panel1b_bits").unwrap().as_vec_u32();
    let p1b_params = cfg.get("panel1b_params").unwrap();
    let p1c_bits = cfg.get("panel1c_bits").unwrap().as_vec_u32();
    let p1c_freqs = cfg
        .get("panel1c_params")
        .unwrap()
        .get("freqs_per_curve")
        .unwrap()
        .as_usize();

    let p2_bits = cfg.get("panel2_curve_bits").unwrap().as_vec_u32();
    let p2_params = cfg.get("panel2_params").unwrap();
    let p2_u = p2_params.get("weyl_u_max").unwrap().as_usize();
    let p2_v = p2_params.get("weyl_v_max").unwrap().as_usize();
    let p2_ks = p2_params.get("box_grid_ks").unwrap().as_vec_usize();
    let p2_null = p2_params
        .get("null_permutations_per_curve")
        .unwrap()
        .as_usize();
    let p2_exps = p2_params.get("incomplete_exponents").unwrap().as_vec_f64();
    let p2_add_f = p2_params
        .get("incomplete_additive_freqs")
        .unwrap()
        .as_usize();
    let p2_leg_s = p2_params
        .get("incomplete_legendre_shifts")
        .unwrap()
        .as_usize();

    let p3_peak_bits = cfg.get("panel3_peak_bits").unwrap().as_vec_u32();
    let p3_rho_bits = cfg.get("panel3_rho_bits").unwrap().as_vec_u32();
    let p3_params = cfg.get("panel3_params").unwrap();
    let p3_ptargets = p3_params.get("peak_targets_per_curve").unwrap().as_usize();
    let p3_pexps = p3_params
        .get("peak_sample_exponents")
        .unwrap()
        .as_vec_f64();
    let p3_pfreqs = p3_params.get("peak_freqs_tested").unwrap().as_usize();
    let p3_rtargets = p3_params.get("rho_targets_per_curve").unwrap().as_usize();

    let p1a = run_panel1a(&mut rng_1a, &p1a_bits);
    let p1b = run_panel1b(
        &mut rng_1b,
        &p1b_bits,
        p1b_params.get("weyl_u_max").unwrap().as_usize(),
        p1b_params.get("weyl_v_max").unwrap().as_usize(),
    );
    let p1c = run_panel1c(&mut rng_1c, &p1c_bits, p1c_freqs);
    let p2_cfg = Panel2Config {
        bits_list: &p2_bits,
        u_max: p2_u,
        v_max: p2_v,
        box_ks: &p2_ks,
        n_null: p2_null,
        inc_exps: &p2_exps,
        n_add_freqs: p2_add_f,
        n_leg_shifts: p2_leg_s,
    };
    let p2 = run_panel2(&mut rng_2c, &mut rng_2p, &p2_cfg);
    let p3_cfg = Panel3Config {
        peak_bits: &p3_peak_bits,
        rho_bits: &p3_rho_bits,
        peak_targets_per_curve: p3_ptargets,
        peak_exps: &p3_pexps,
        peak_freqs: p3_pfreqs,
        rho_targets_per_curve: p3_rtargets,
    };
    let p3 = run_panel3(
        &mut rng_3p,
        &mut rng_3rc,
        &mut rng_3rt,
        &mut rng_3rw,
        &p3_cfg,
    );

    let wall_s = t0.elapsed().as_secs_f64();

    // Serialize exact deterministic JSON
    let mut s = String::new();
    s.push_str("{\n");
    s.push_str("  \"study_id\": \"PRIME-WEIL-EXPONENTIAL-SUM-DISCREPANCY-20261225\",\n");
    s.push_str(&format!("  \"wall_s\": {},\n", fmt_f(wall_s)));

    // Panel 1A
    s.push_str("  \"panel1a_summary\": {\n");
    s.push_str(&format!("    \"total\": {},\n", p1a.total));
    s.push_str(&format!("    \"exact_traces\": {},\n", p1a.exact_traces));
    s.push_str(&format!("    \"exact_norms\": {},\n", p1a.exact_norms));
    s.push_str(&format!(
        "    \"max_gauss_jacobi_err\": {}\n",
        fmt_e(p1a.max_gauss_jacobi_err)
    ));
    s.push_str("  },\n");
    s.push_str("  \"panel1a_rows\": [\n");
    for (idx, r) in p1a.rows.iter().enumerate() {
        let comma = if idx + 1 < p1a.rows.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"kind\": \"{}\", \"p\": {}, \"bits\": {}, \"param\": {}, \"direct_order\": {}, \"direct_trace\": {}, \"jacobi_trace\": {}, \"trace_exact\": {}, \"jacobi_norm_sq\": {}, \"norm_exact\": {}, \"gauss_jacobi_err\": {}}}{}\n",
            r.kind, r.p, r.bits, r.param, r.direct_order, r.direct_trace, r.jacobi_trace,
            r.trace_exact, r.jacobi_norm_sq, r.norm_exact, fmt_e(r.gauss_jacobi_err), comma
        ));
    }
    s.push_str("  ],\n");

    // Panel 1B
    s.push_str("  \"panel1b_summary\": {\n");
    s.push_str(&format!("    \"total\": {},\n", p1b.total));
    s.push_str(&format!(
        "    \"exact_resonance_count\": {},\n",
        p1b.exact_resonance_count
    ));
    s.push_str(&format!(
        "    \"smart_exact_lift_count\": {},\n",
        p1b.smart_exact_lift_count
    ));
    s.push_str(&format!(
        "    \"min_peak_ratio\": {},\n",
        fmt_f(p1b.min_peak_ratio)
    ));
    s.push_str(&format!(
        "    \"min_sigma_12b\": {},\n",
        fmt_f(p1b.min_sigma_12b)
    ));
    s.push_str(&format!(
        "    \"mean_box8_linf\": {},\n",
        fmt_f(p1b.mean_box8_linf)
    ));
    s.push_str(&format!(
        "    \"mean_box8_chi2\": {}\n",
        fmt_f(p1b.mean_box8_chi2)
    ));
    s.push_str("  },\n");
    s.push_str("  \"panel1b_rows\": [\n");
    for (idx, r) in p1b.rows.iter().enumerate() {
        let comma = if idx + 1 < p1b.rows.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"kind\": \"{}\", \"p\": {}, \"bits\": {}, \"smart_all_exact\": {}, \"peak_ratio_n_minus_1\": {}, \"peak_sigma_above_sqrt\": {}, \"box8_linf\": {}, \"box8_chi2\": {}, \"box16_linf\": {}, \"box16_chi2\": {}}}{}\n",
            r.kind, r.p, r.bits, r.smart_all_exact, fmt_f(r.peak_ratio_n_minus_1),
            fmt_f(r.peak_sigma_above_sqrt), fmt_f(r.box8_linf), fmt_f(r.box8_chi2),
            fmt_f(r.box16_linf), fmt_f(r.box16_chi2), comma
        ));
    }
    s.push_str("  ],\n");

    // Panel 1C
    s.push_str("  \"panel1c_summary\": {\n");
    s.push_str(&format!("    \"total_curves\": {},\n", p1c.total_curves));
    s.push_str(&format!("    \"total_x_sums\": {},\n", p1c.total_x_sums));
    s.push_str(&format!("    \"total_y_sums\": {},\n", p1c.total_y_sums));
    s.push_str(&format!(
        "    \"hasse_compliant\": {},\n",
        p1c.hasse_compliant
    ));
    s.push_str(&format!(
        "    \"sx_sharp_3_compliant\": {},\n",
        p1c.sx_sharp_3_compliant
    ));
    s.push_str(&format!(
        "    \"sy_sharp_4_compliant\": {},\n",
        p1c.sy_sharp_4_compliant
    ));
    s.push_str(&format!("    \"sx_in_2_to_3\": {},\n", p1c.sx_in_2_to_3));
    s.push_str(&format!("    \"sy_in_3_to_4\": {},\n", p1c.sy_in_3_to_4));
    s.push_str(&format!(
        "    \"global_max_sx_over_sqrt_p\": {},\n",
        fmt_f(p1c.global_max_sx_over_sqrt_p)
    ));
    s.push_str(&format!(
        "    \"global_max_sy_over_sqrt_p\": {},\n",
        fmt_f(p1c.global_max_sy_over_sqrt_p)
    ));
    s.push_str(&format!(
        "    \"mean_rms_sx\": {},\n",
        fmt_f(p1c.mean_rms_sx)
    ));
    s.push_str(&format!(
        "    \"mean_rms_sy\": {}\n",
        fmt_f(p1c.mean_rms_sy)
    ));
    s.push_str("  },\n");
    s.push_str("  \"panel1c_rows\": [\n");
    for (idx, r) in p1c.rows.iter().enumerate() {
        let comma = if idx + 1 < p1c.rows.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"p\": {}, \"n\": {}, \"bits\": {}, \"abs_trace_over_sqrt_p\": {}, \"max_sx_over_sqrt_p\": {}, \"rms_sx_over_sqrt_p\": {}, \"sx_exceeding_2\": {}, \"sx_exceeding_3\": {}, \"max_sy_over_sqrt_p\": {}, \"rms_sy_over_sqrt_p\": {}, \"sy_exceeding_3\": {}, \"sy_exceeding_4\": {}}}{}\n",
            r.p, r.n, r.bits, fmt_f(r.abs_trace_over_sqrt_p), fmt_f(r.max_sx_over_sqrt_p),
            fmt_f(r.rms_sx_over_sqrt_p), r.sx_exceeding_2, r.sx_exceeding_3,
            fmt_f(r.max_sy_over_sqrt_p), fmt_f(r.rms_sy_over_sqrt_p),
            r.sy_exceeding_3, r.sy_exceeding_4, comma
        ));
    }
    s.push_str("  ],\n");

    // Panel 2
    s.push_str("  \"panel2_summary\": {\n");
    s.push_str(&format!("    \"total_curves\": {},\n", p2.total_curves));
    s.push_str(&format!(
        "    \"total_weyl_sums\": {},\n",
        p2.total_weyl_sums
    ));
    s.push_str(&format!(
        "    \"total_incomplete_add_sums\": {},\n",
        p2.total_incomplete_add_sums
    ));
    s.push_str(&format!(
        "    \"total_incomplete_leg_sums\": {},\n",
        p2.total_incomplete_leg_sums
    ));
    s.push_str(&format!(
        "    \"null_perms_per_curve\": {},\n",
        p2.null_perms_per_curve
    ));
    s.push_str(&format!(
        "    \"max_abs_pooled_z\": {},\n",
        fmt_f(p2.max_abs_pooled_z)
    ));
    s.push_str(&format!(
        "    \"max_abs_spatial_incomplete_z\": {},\n",
        fmt_f(p2.max_abs_spatial_incomplete_z)
    ));
    s.push_str(&format!(
        "    \"weyl_resonance_spikes\": {},\n",
        p2.weyl_resonance_spikes
    ));
    s.push_str(&format!(
        "    \"ec_weyl_exceeding_3sqrt_p\": {},\n",
        p2.ec_weyl_exceeding_3sqrt_p
    ));
    s.push_str(&format!(
        "    \"null_weyl_exceeding_3sqrt_p\": {},\n",
        p2.null_weyl_exceeding_3sqrt_p
    ));
    s.push_str(&format!(
        "    \"ec_global_max_weyl_over_sqrt_p\": {},\n",
        fmt_f(p2.ec_global_max_weyl_over_sqrt_p)
    ));
    s.push_str(&format!(
        "    \"null_global_max_weyl_over_sqrt_p\": {},\n",
        fmt_f(p2.null_global_max_weyl_over_sqrt_p)
    ));
    s.push_str("    \"metrics\": [\n");
    for (idx, m) in p2.metrics.iter().enumerate() {
        let comma = if idx + 1 < p2.metrics.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"name\": \"{}\", \"ec_mean\": {}, \"null_mean\": {}, \"null_sd_curve\": {}, \"stouffer_z\": {}, \"max_curve_abs_z\": {}}}{}\n",
            m.name, fmt_f(m.ec_mean), fmt_f(m.null_mean), fmt_f(m.null_sd_curve),
            fmt_f(m.stouffer_z), fmt_f(m.max_curve_abs_z), comma
        ));
    }
    s.push_str("    ]\n");
    s.push_str("  },\n");
    s.push_str("  \"panel2_rows\": [\n");
    for (idx, r) in p2.rows.iter().enumerate() {
        let comma = if idx + 1 < p2.rows.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"p\": {}, \"n\": {}, \"bits\": {}, \"weyl_mean_norm\": {}, \"weyl_l2\": {}, \"weyl_peak_sqrt_n_ln\": {}, \"weyl_max_raw_ratio\": {}, \"null_weyl_mean_norm\": {}, \"null_weyl_l2\": {}, \"null_weyl_peak_sqrt_n_ln\": {}, \"full_box8_chi2\": {}, \"full_box8_linf\": {}, \"half_box8_chi2\": {}, \"half_box8_linf\": {}, \"half_star_disc\": {}, \"half_nn_spacing\": {}, \"null_half_nn_spacing\": {}, \"inc_m25_add\": {}, \"inc_m50_add\": {}, \"inc_m75_add\": {}, \"inc_m25_leg\": {}, \"inc_m50_leg\": {}, \"inc_m75_leg\": {}}}{}\n",
            r.p, r.n, r.bits, fmt_f(r.weyl_mean_norm), fmt_f(r.weyl_l2),
            fmt_f(r.weyl_peak_sqrt_n_ln), fmt_f(r.weyl_max_raw_ratio),
            fmt_f(r.null_weyl_mean_norm), fmt_f(r.null_weyl_l2),
            fmt_f(r.null_weyl_peak_sqrt_n_ln), fmt_f(r.full_box8_chi2),
            fmt_f(r.full_box8_linf), fmt_f(r.half_box8_chi2), fmt_f(r.half_box8_linf),
            fmt_f(r.half_star_disc), fmt_f(r.half_nn_spacing), fmt_f(r.null_half_nn_spacing),
            fmt_f(r.inc_m25_add), fmt_f(r.inc_m50_add), fmt_f(r.inc_m75_add),
            fmt_f(r.inc_m25_leg), fmt_f(r.inc_m50_leg), fmt_f(r.inc_m75_leg), comma
        ));
    }
    s.push_str("  ],\n");

    // Panel 3
    s.push_str("  \"panel3_summary\": {\n");
    s.push_str(&format!(
        "    \"total_peak_targets\": {},\n",
        p3.total_peak_targets
    ));
    s.push_str(&format!(
        "    \"total_ec_rec_m25\": {},\n",
        p3.total_ec_rec_m25
    ));
    s.push_str(&format!(
        "    \"total_ec_rec_m50\": {},\n",
        p3.total_ec_rec_m50
    ));
    s.push_str(&format!(
        "    \"total_ec_rec_m75\": {},\n",
        p3.total_ec_rec_m75
    ));
    s.push_str(&format!(
        "    \"total_ctrl_rec_m4\": {},\n",
        p3.total_ctrl_rec_m4
    ));
    s.push_str(&format!(
        "    \"mean_snr_m25\": {},\n",
        fmt_f(p3.mean_snr_m25)
    ));
    s.push_str(&format!(
        "    \"mean_snr_m50\": {},\n",
        fmt_f(p3.mean_snr_m50)
    ));
    s.push_str(&format!(
        "    \"mean_snr_m75\": {},\n",
        fmt_f(p3.mean_snr_m75)
    ));
    s.push_str(&format!(
        "    \"mean_m_req_over_n\": {},\n",
        fmt_f(p3.mean_m_req_over_n)
    ));
    s.push_str(&format!(
        "    \"total_rho_solves\": {},\n",
        p3.total_rho_solves
    ));
    s.push_str(&format!(
        "    \"total_rho_verified\": {},\n",
        p3.total_rho_verified
    ));
    s.push_str(&format!(
        "    \"rho_mean_s\": {},\n",
        fmt_f(p3.rho_mean_s)
    ));
    s.push_str(&format!(
        "    \"rho_max_peak_bytes\": {},\n",
        p3.rho_max_peak_bytes
    ));
    s.push_str(&format!(
        "    \"rho_ols_steps\": {{\"slope\": {}, \"intercept\": {}, \"r2\": {}, \"ci_low\": {}, \"ci_high\": {}}}\n",
        fmt_f(p3.rho_ols_steps.slope), fmt_f(p3.rho_ols_steps.intercept),
        fmt_f(p3.rho_ols_steps.r2), fmt_f(p3.rho_ols_steps.ci_low),
        fmt_f(p3.rho_ols_steps.ci_high)
    ));
    s.push_str("  },\n");
    s.push_str("  \"panel3_peak_rows\": [\n");
    for (idx, r) in p3.peak_rows.iter().enumerate() {
        let comma = if idx + 1 < p3.peak_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"p\": {}, \"n\": {}, \"bits\": {}, \"peak_w_norm\": {}, \"required_samples_m_req\": {}, \"m_req_over_n\": {}, \"snr_m25\": {}, \"snr_m50\": {}, \"snr_m75\": {}, \"ec_recovered_m25\": {}, \"ec_recovered_m50\": {}, \"ec_recovered_m75\": {}, \"ctrl_linear_recovered_m4\": {}}}{}\n",
            r.p, r.n, r.bits, fmt_f(r.peak_w_norm), fmt_f(r.required_samples_m_req),
            fmt_f(r.m_req_over_n), fmt_f(r.snr_m25), fmt_f(r.snr_m50), fmt_f(r.snr_m75),
            r.ec_recovered_m25, r.ec_recovered_m50, r.ec_recovered_m75,
            r.ctrl_linear_recovered_m4, comma
        ));
    }
    s.push_str("  ],\n");
    s.push_str("  \"panel3_rho_rows\": [\n");
    for (idx, r) in p3.rho_rows.iter().enumerate() {
        let comma = if idx + 1 < p3.rho_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"p\": {}, \"n\": {}, \"bits\": {}, \"targets\": {}, \"verified\": {}, \"mean_steps\": {}, \"mean_s_rho\": {}, \"peak_bytes\": {}}}{}\n",
            r.p, r.n, r.bits, r.targets, r.verified, fmt_f(r.mean_steps),
            fmt_f(r.mean_s_rho), r.peak_bytes, comma
        ));
    }
    s.push_str("  ]\n");
    s.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create output parent dir");
    }
    fs::write(&out_path, s).expect("write results.json");

    eprintln!(
        "Wave 69D complete in {wall_s:.3}s | P1A: {}/{} CM traces (err={:.2e}) | P1B: {}/{} spikes (min={:.6}) | P1C: {}/{} Sx<=3sqrt(p), {}/{} Sy<=4sqrt(p) | P2: {} Weyl sums, max|Z|={:.3} | P3: {}/{} ctrl vs {}/{}/{} EC, {}/{} rho (slope={:.4})",
        p1a.exact_traces, p1a.total, p1a.max_gauss_jacobi_err,
        p1b.exact_resonance_count, p1b.total, p1b.min_peak_ratio,
        p1c.sx_sharp_3_compliant, p1c.total_x_sums, p1c.sy_sharp_4_compliant, p1c.total_y_sums,
        p2.total_weyl_sums, p2.max_abs_pooled_z,
        p3.total_ctrl_rec_m4, p3.total_peak_targets,
        p3.total_ec_rec_m25, p3.total_ec_rec_m50, p3.total_ec_rec_m75,
        p3.total_rho_verified, p3.total_rho_solves, p3.rho_ols_steps.slope,
    );
}
