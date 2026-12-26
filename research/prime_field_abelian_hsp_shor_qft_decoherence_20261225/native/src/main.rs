#![forbid(unsafe_code)]

use prime_hsp_shor_qft::*;
use std::env;
use std::f64::consts::PI;
use std::fs;
use std::path::Path;

fn fmt_f(x: f64) -> String {
    if !x.is_finite() {
        "0.0".to_string()
    } else if x != 0.0 && x.abs() < 1e-9 {
        format!("{x:.6e}")
    } else {
        format!("{x:.12}")
    }
}

fn fmt_ols(fit: &OlsFit) -> String {
    format!(
        "{{\"slope\":{},\"intercept\":{},\"r_squared\":{},\"se_slope\":{},\"ci95_lo\":{},\"ci95_hi\":{},\"n\":{}}}",
        fmt_f(fit.slope),
        fmt_f(fit.intercept),
        fmt_f(fit.r_squared),
        fmt_f(fit.se_slope),
        fmt_f(fit.ci95_lo),
        fmt_f(fit.ci95_hi),
        fit.n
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
            other => panic!("unknown argument: {other}"),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty() && !out_path.is_empty(), "usage: --seeds SEEDS.json --out results.json");

    let seeds_raw = fs::read_to_string(&seeds_path).expect("read SEEDS.json");
    let seeds = parse_json(&seeds_raw).expect("parse SEEDS.json");

    let streams = seeds.get("streams").expect("streams");
    let mut rng_p1_curves = SplitMix64::new(streams.get("panel1_small_curve_gen").unwrap().as_u64().unwrap());
    let mut rng_p1_targets = SplitMix64::new(streams.get("panel1_small_targets").unwrap().as_u64().unwrap());
    let mut rng_p2_cf = SplitMix64::new(streams.get("panel2_cf_sampling").unwrap().as_u64().unwrap());
    let mut rng_p3b_curves = SplitMix64::new(streams.get("panel3b_cold_curve_gen").unwrap().as_u64().unwrap());
    let mut rng_p3b_targets = SplitMix64::new(streams.get("panel3b_cold_targets").unwrap().as_u64().unwrap());
    let mut rng_p3b_queries = SplitMix64::new(streams.get("panel3b_qft_queries").unwrap().as_u64().unwrap());
    let mut rng_p3b_probes = SplitMix64::new(streams.get("panel3b_probe_pairs").unwrap().as_u64().unwrap());
    let mut rng_p4_small_t = SplitMix64::new(streams.get("panel4_rho_small_targets").unwrap().as_u64().unwrap());
    let mut rng_p4_cold_t = SplitMix64::new(streams.get("panel4_rho_cold_targets").unwrap().as_u64().unwrap());
    let mut rng_p4_walks = SplitMix64::new(streams.get("panel4_rho_walks").unwrap().as_u64().unwrap());

    let target_orders: Vec<u64> = seeds
        .get("panel1_target_orders")
        .unwrap()
        .as_arr()
        .unwrap()
        .iter()
        .map(|v| v.as_u64().unwrap())
        .collect();
    let p1_params = seeds.get("panel1_params").unwrap();
    let timing_repeats = p1_params.get("timing_repeats").unwrap().as_usize().unwrap();
    let explicit_max_n = p1_params.get("explicit_density_matrix_max_n").unwrap().as_u64().unwrap();

    let p2_params = seeds.get("panel2_params").unwrap();
    let min_2d_oversample = p2_params.get("min_2d_oversample_factor").unwrap().as_usize().unwrap();
    let min_1d_n2_factor = p2_params.get("min_1d_n2_factor").unwrap().as_u64().unwrap();
    let mc_shots = p2_params.get("mc_sample_shots").unwrap().as_usize().unwrap();

    let gammas: Vec<f64> = seeds
        .get("panel3a_gammas")
        .unwrap()
        .as_arr()
        .unwrap()
        .iter()
        .map(|v| v.as_f64().unwrap())
        .collect();

    let cold_bits: Vec<u32> = seeds
        .get("panel3b_cold_bits")
        .unwrap()
        .as_arr()
        .unwrap()
        .iter()
        .map(|v| v.as_u64().unwrap() as u32)
        .collect();
    let k_list: Vec<usize> = seeds
        .get("panel3b_k_queries")
        .unwrap()
        .as_arr()
        .unwrap()
        .iter()
        .map(|v| v.as_usize().unwrap())
        .collect();
    let p3b_params = seeds.get("panel3b_params").unwrap();
    let probe_pairs_per_class = p3b_params.get("probe_pairs_per_class").unwrap().as_usize().unwrap();
    let mi_bins = p3b_params.get("mi_bins").unwrap().as_usize().unwrap();
    let blind_candidates = p3b_params.get("blind_candidate_count").unwrap().as_usize().unwrap();

    let resource_bits: Vec<u32> = seeds
        .get("panel3c_resource_bits")
        .unwrap()
        .as_arr()
        .unwrap()
        .iter()
        .map(|v| v.as_u64().unwrap() as u32)
        .collect();

    let p4_params = seeds.get("panel4_params").unwrap();
    let rho_walk_width = p4_params.get("rho_walk_width").unwrap().as_usize().unwrap();
    let rho_small_targets = p4_params.get("rho_targets_per_small_curve").unwrap().as_usize().unwrap();
    let rho_cold_targets = p4_params.get("rho_targets_per_cold_curve").unwrap().as_usize().unwrap();

    let t_total = std::time::Instant::now();

    // ------------------------------------------------------------------------
    // Panel 1: 16 Genuine Prime-Order Curves + Exact QFT_{N x N}
    // ------------------------------------------------------------------------
    let mut p1_results = Vec::with_capacity(target_orders.len());
    for &n in &target_orders {
        let curve = generate_small_curve_with_order(n, &mut rng_p1_curves);
        let secret_k = 2 + rng_p1_targets.gen_range(n - 3);
        let coset_r = rng_p1_targets.gen_range(n);
        let r = run_panel1_curve(&curve, secret_k, coset_r, timing_repeats, &mut rng_p1_targets);
        assert!(r.key_verified, "Panel 1 recovery failed for N={n}");
        assert!(r.unitarity_err < 1e-10, "Panel 1 unitarity failed for N={n}");
        assert!(r.dual_line_err < 1e-10, "Panel 1 dual line failed for N={n}");
        assert!(r.max_offline_prob < 1e-12, "Panel 1 off-line leakage for N={n}");
        p1_results.push(r);
    }

    // ------------------------------------------------------------------------
    // Panel 2: Power-of-2 QFT_{2^m x 2^m} & 1D QFT_{2^m} + Continued Fractions
    // ------------------------------------------------------------------------
    let mut p2_results = Vec::with_capacity(p1_results.len());
    for r1 in &p1_results {
        let r2 = run_panel2_curve(r1, min_2d_oversample, min_1d_n2_factor, mc_shots, &mut rng_p2_cf);
        assert!(r2.qft_2d_verified && r2.cf_verified, "Panel 2 recovery failed for N={}", r2.order);
        assert!(r2.cf_exact_single_shot_prob > 0.80, "Panel 2 CF rate <= 0.80 for N={}", r2.order);
        p2_results.push(r2);
    }

    // ------------------------------------------------------------------------
    // Panel 3A: Continuous Phase Decoherence Sweep (16 x 6 = 96 evaluations)
    // ------------------------------------------------------------------------
    let p3a_points = run_panel3a_decoherence(&p1_results, &gammas, explicit_max_n);
    let p3a_max_err = p3a_points.iter().map(|x| x.abs_err).fold(0.0f64, f64::max);
    let p3a_max_trace_err = p3a_points
        .iter()
        .filter_map(|x| x.density_trace_max_err)
        .fold(0.0f64, f64::max);
    assert!(p3a_max_err < 1e-12);
    assert!(p3a_max_trace_err < 1e-12);

    // ------------------------------------------------------------------------
    // Panel 3B: 28 Cold Prime-Order Curves (12b..18b) + Sub-Sampled K-Query QFT
    // ------------------------------------------------------------------------
    let mut cold_curves = Vec::with_capacity(cold_bits.len());
    for &bits in &cold_bits {
        let curve = generate_cold_curve(bits, &mut rng_p3b_curves);
        let secret_k = 2 + rng_p3b_targets.gen_range(curve.order - 3);
        let q_pt = curve.scalar_mul(secret_k, curve.g);
        cold_curves.push(ColdCurveInstance {
            bits,
            curve,
            secret_k,
            q_pt,
        });
    }
    let p3b_results = run_panel3b_cold_qft_probes(
        &cold_curves,
        &k_list,
        probe_pairs_per_class,
        mi_bins,
        blind_candidates,
        &mut rng_p3b_queries,
        &mut rng_p3b_probes,
    );

    // ------------------------------------------------------------------------
    // Panel 4: Live End-to-End W = 16 Negation-Map Pollard Rho Benchmarks
    // ------------------------------------------------------------------------
    struct SmallBenchRow {
        order: u64,
        shor_quantum_queries: u64,
        sv_amps: u64,
        sim_qft_ops: u64,
        sim_qft_wall_ms: f64,
        rho_verified: usize,
        rho_targets: usize,
        rho_mean_steps: f64,
        rho_mean_ops30: f64,
        rho_mean_wall_ms: f64,
        rho_peak_bytes: usize,
        sim_ops_over_rho_steps: f64,
        sim_ops_over_rho_ops30: f64,
    }
    let mut p4_small_rows = Vec::with_capacity(p1_results.len());
    for r1 in &p1_results {
        let mut steps_sum = 0u64;
        let mut ops30_sum = 0u64;
        let mut wall_sum = 0.0f64;
        let mut verified = 0usize;
        let mut peak_bytes = 0usize;
        for _ in 0..rho_small_targets {
            let k = 2 + rng_p4_small_t.gen_range(r1.curve.order - 3);
            let q = r1.curve.scalar_mul(k, r1.curve.g);
            let rho = solve_pollard_rho_w16_neg(&r1.curve, q, rho_walk_width, &mut rng_p4_walks);
            if rho.verified && rho.recovered_k == k {
                verified += 1;
            }
            steps_sum += rho.steps;
            ops30_sum += rho.ops30;
            wall_sum += rho.wall_ms;
            peak_bytes = peak_bytes.max(rho.peak_bytes);
        }
        assert_eq!(verified, rho_small_targets);
        let mean_steps = (steps_sum as f64) / (rho_small_targets as f64);
        let mean_ops30 = (ops30_sum as f64) / (rho_small_targets as f64);
        let mean_wall = wall_sum / (rho_small_targets as f64);
        p4_small_rows.push(SmallBenchRow {
            order: r1.curve.order,
            shor_quantum_queries: r1.shor_quantum_queries,
            sv_amps: r1.statevector_amplitudes,
            sim_qft_ops: r1.classical_sim_qft_2d_ops,
            sim_qft_wall_ms: r1.median_wall_ms,
            rho_verified: verified,
            rho_targets: rho_small_targets,
            rho_mean_steps: mean_steps,
            rho_mean_ops30: mean_ops30,
            rho_mean_wall_ms: mean_wall,
            rho_peak_bytes: peak_bytes,
            sim_ops_over_rho_steps: (r1.classical_sim_qft_2d_ops as f64) / mean_steps,
            sim_ops_over_rho_ops30: (r1.classical_sim_qft_2d_ops as f64) / mean_ops30,
        });
    }

    struct ColdBenchRow {
        bits: u32,
        p: u64,
        order: u64,
        rho_verified: usize,
        rho_targets: usize,
        rho_mean_steps: f64,
        rho_mean_ops30: f64,
        rho_mean_wall_ms: f64,
        rho_peak_bytes: usize,
    }
    let mut p4_cold_rows = Vec::with_capacity(cold_curves.len());
    for inst in &cold_curves {
        let mut steps_sum = 0u64;
        let mut ops30_sum = 0u64;
        let mut wall_sum = 0.0f64;
        let mut verified = 0usize;
        let mut peak_bytes = 0usize;
        for _ in 0..rho_cold_targets {
            let k = 2 + rng_p4_cold_t.gen_range(inst.curve.order - 3);
            let q = inst.curve.scalar_mul(k, inst.curve.g);
            let rho = solve_pollard_rho_w16_neg(&inst.curve, q, rho_walk_width, &mut rng_p4_walks);
            if rho.verified && rho.recovered_k == k {
                verified += 1;
            }
            steps_sum += rho.steps;
            ops30_sum += rho.ops30;
            wall_sum += rho.wall_ms;
            peak_bytes = peak_bytes.max(rho.peak_bytes);
        }
        assert_eq!(verified, rho_cold_targets);
        p4_cold_rows.push(ColdBenchRow {
            bits: inst.bits,
            p: inst.curve.p,
            order: inst.curve.order,
            rho_verified: verified,
            rho_targets: rho_cold_targets,
            rho_mean_steps: (steps_sum as f64) / (rho_cold_targets as f64),
            rho_mean_ops30: (ops30_sum as f64) / (rho_cold_targets as f64),
            rho_mean_wall_ms: wall_sum / (rho_cold_targets as f64),
            rho_peak_bytes: peak_bytes,
        });
    }

    // ------------------------------------------------------------------------
    // Panel 3C: OLS Scaling Fits & 256-Bit Resource Audit
    // ------------------------------------------------------------------------
    let p1_log2_n: Vec<f64> = p1_results.iter().map(|r| (r.curve.order as f64).log2()).collect();
    let ols_sv_amps = ols_log2_fit(
        &p1_log2_n,
        &p1_results.iter().map(|r| (r.statevector_amplitudes as f64).log2()).collect::<Vec<_>>(),
    );
    let ols_sim_ops = ols_log2_fit(
        &p1_log2_n,
        &p1_results.iter().map(|r| (r.classical_sim_qft_2d_ops as f64).log2()).collect::<Vec<_>>(),
    );
    let ols_sim_fft_ops = ols_log2_fit(
        &p1_log2_n,
        &p1_results.iter().map(|r| (r.fft_2d_equiv_ops as f64).log2()).collect::<Vec<_>>(),
    );
    let ols_sim_wall = ols_log2_fit(
        &p1_log2_n,
        &p1_results.iter().map(|r| r.median_wall_ms.max(1e-6).log2()).collect::<Vec<_>>(),
    );
    let ols_small_rho_steps = ols_log2_fit(
        &p1_log2_n,
        &p4_small_rows.iter().map(|r| r.rho_mean_steps.log2()).collect::<Vec<_>>(),
    );

    let cold_log2_n: Vec<f64> = p4_cold_rows.iter().map(|r| (r.order as f64).log2()).collect();
    let ols_cold_rho_steps = ols_log2_fit(
        &cold_log2_n,
        &p4_cold_rows.iter().map(|r| r.rho_mean_steps.log2()).collect::<Vec<_>>(),
    );
    let ols_cold_rho_ops30 = ols_log2_fit(
        &cold_log2_n,
        &p4_cold_rows.iter().map(|r| r.rho_mean_ops30.log2()).collect::<Vec<_>>(),
    );
    let ols_cold_rho_wall = ols_log2_fit(
        &cold_log2_n,
        &p4_cold_rows.iter().map(|r| r.rho_mean_wall_ms.max(1e-6).log2()).collect::<Vec<_>>(),
    );

    let resource_rows = build_resource_audit_table(&resource_bits);
    let total_wall_s = t_total.elapsed().as_secs_f64();

    // ------------------------------------------------------------------------
    // Aggregate Summaries & JSON Serialization
    // ------------------------------------------------------------------------
    let p1_max_unitarity_err = p1_results.iter().map(|r| r.unitarity_err).fold(0.0f64, f64::max);
    let p1_max_dual_err = p1_results.iter().map(|r| r.dual_line_err).fold(0.0f64, f64::max);
    let p1_max_offline = p1_results.iter().map(|r| r.max_offline_prob).fold(0.0f64, f64::max);
    let p1_verified_keys = p1_results.iter().filter(|r| r.key_verified).count();
    let p1_total_coset_pts: usize = p1_results.iter().map(|r| r.coset_size).sum();
    let p1_verified_coset_pts: usize = p1_results.iter().map(|r| r.coset_verified_count).sum();

    let p2_2d_verified = p2_results.iter().filter(|r| r.qft_2d_verified).count();
    let p2_cf_verified = p2_results.iter().filter(|r| r.cf_verified).count();
    let p2_min_cf_exact = p2_results.iter().map(|r| r.cf_exact_single_shot_prob).fold(1.0f64, f64::min);
    let p2_mean_cf_exact = p2_results.iter().map(|r| r.cf_exact_single_shot_prob).sum::<f64>() / (p2_results.len() as f64);
    let p2_min_2d_prob = p2_results.iter().map(|r| r.qft_2d_single_shot_prob).fold(1.0f64, f64::min);
    let p2_mean_2d_prob = p2_results.iter().map(|r| r.qft_2d_single_shot_prob).sum::<f64>() / (p2_results.len() as f64);
    let p2_min_nearest = p2_results.iter().map(|r| r.dirichlet_nearest_bin_prob).fold(1.0f64, f64::min);
    let p2_min_two_bin = p2_results.iter().map(|r| r.dirichlet_two_bin_prob).fold(1.0f64, f64::min);

    let p3a_gamma0_mean: f64 = p3a_points.iter().filter(|p| p.gamma == 0.0).map(|p| p.p_dual_num).sum::<f64>() / (p1_results.len() as f64);
    let p3a_gamma1_mean: f64 = p3a_points.iter().filter(|p| (p.gamma - 1.0).abs() < 1e-12).map(|p| p.p_dual_num).sum::<f64>() / (p1_results.len() as f64);
    let p3a_gamma1_n127 = p3a_points.iter().find(|p| p.order == 127 && (p.gamma - 1.0).abs() < 1e-12).unwrap().p_dual_num;

    let p3b_k256 = p3b_results.iter().find(|r| r.k_queries == 256).unwrap();
    let p3b_min_auc = p3b_results.iter().map(|r| r.auc_phase_weighted).fold(1.0f64, f64::min);
    let p3b_max_auc = p3b_results.iter().map(|r| r.auc_phase_weighted).fold(0.0f64, f64::max);
    let p3b_max_mi = p3b_results.iter().map(|r| r.mi_bc_phase_weighted).fold(0.0f64, f64::max);
    let p3b_total_blind_rec: usize = p3b_results.iter().map(|r| r.blind_recoveries).sum();

    let p4_small_verified: usize = p4_small_rows.iter().map(|r| r.rho_verified).sum();
    let p4_small_total: usize = p4_small_rows.iter().map(|r| r.rho_targets).sum();
    let p4_cold_verified: usize = p4_cold_rows.iter().map(|r| r.rho_verified).sum();
    let p4_cold_total: usize = p4_cold_rows.iter().map(|r| r.rho_targets).sum();
    let p4_max_rho_ram = p4_cold_rows.iter().map(|r| r.rho_peak_bytes).max().unwrap_or(0);
    let p4_n127_row = p4_small_rows.iter().find(|r| r.order == 127).unwrap();

    let mut json = String::with_capacity(65536);
    json.push_str("{\n");
    json.push_str("  \"study_id\": \"PRIME-ABELIAN-HSP-SHOR-QFT-DECOHERENCE-VS-CLASSICAL-20261225\",\n");
    json.push_str("  \"expspec_id\": \"EXP-PQHS-001\",\n");
    json.push_str(&format!("  \"total_wall_s\": {},\n", fmt_f(total_wall_s)));

    // Panel 1 summary & rows
    json.push_str("  \"panel1_summary\": {\n");
    json.push_str(&format!("    \"total_curves\": {},\n", p1_results.len()));
    json.push_str(&format!("    \"verified_keys\": {},\n", p1_verified_keys));
    json.push_str(&format!("    \"total_coset_points\": {},\n", p1_total_coset_pts));
    json.push_str(&format!("    \"verified_coset_points\": {},\n", p1_verified_coset_pts));
    json.push_str(&format!("    \"max_unitarity_err\": {},\n", fmt_f(p1_max_unitarity_err)));
    json.push_str(&format!("    \"max_dual_line_err\": {},\n", fmt_f(p1_max_dual_err)));
    json.push_str(&format!("    \"max_offline_prob\": {},\n", fmt_f(p1_max_offline)));
    json.push_str("    \"shor_quantum_queries_per_curve\": 1\n");
    json.push_str("  },\n");
    json.push_str("  \"panel1_rows\": [\n");
    for (idx, r) in p1_results.iter().enumerate() {
        let comma = if idx + 1 < p1_results.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"p\":{},\"a\":{},\"b\":{},\"order\":{},\"secret_k\":{},\"coset_r\":{},\"coset_size\":{},\"coset_verified\":{},\"unitarity_err\":{},\"dual_line_prob\":{},\"max_offline_prob\":{},\"single_shot_recover_prob\":{},\"expected_recover_prob\":{},\"sampled_u\":{},\"sampled_v\":{},\"recovered_k\":{},\"key_verified\":{},\"statevector_amplitudes\":{},\"classical_sim_qft_2d_ops\":{},\"fft_2d_equiv_ops\":{},\"median_wall_ms\":{}}}{}\n",
            r.curve.p, r.curve.a, r.curve.b, r.curve.order, r.secret_k, r.coset_r,
            r.coset_size, r.coset_verified_count,
            fmt_f(r.unitarity_err), fmt_f(r.dual_line_prob), fmt_f(r.max_offline_prob),
            fmt_f(r.single_shot_recover_prob), fmt_f(r.expected_recover_prob),
            r.sampled_u, r.sampled_v, r.recovered_k, r.key_verified,
            r.statevector_amplitudes, r.classical_sim_qft_2d_ops, r.fft_2d_equiv_ops,
            fmt_f(r.median_wall_ms), comma
        ));
    }
    json.push_str("  ],\n");

    // Panel 2 summary & rows
    json.push_str("  \"panel2_summary\": {\n");
    json.push_str(&format!("    \"total_curves\": {},\n", p2_results.len()));
    json.push_str(&format!("    \"qft_2d_verified\": {},\n", p2_2d_verified));
    json.push_str(&format!("    \"cf_1d_verified\": {},\n", p2_cf_verified));
    json.push_str(&format!("    \"dirichlet_4_over_pi2\": {},\n", fmt_f(4.0 / (PI * PI))));
    json.push_str(&format!("    \"dirichlet_8_over_pi2\": {},\n", fmt_f(8.0 / (PI * PI))));
    json.push_str(&format!("    \"min_dirichlet_nearest_bin_prob\": {},\n", fmt_f(p2_min_nearest)));
    json.push_str(&format!("    \"min_dirichlet_two_bin_prob\": {},\n", fmt_f(p2_min_two_bin)));
    json.push_str(&format!("    \"min_cf_exact_single_shot_prob\": {},\n", fmt_f(p2_min_cf_exact)));
    json.push_str(&format!("    \"mean_cf_exact_single_shot_prob\": {},\n", fmt_f(p2_mean_cf_exact)));
    json.push_str(&format!("    \"min_qft_2d_single_shot_prob\": {},\n", fmt_f(p2_min_2d_prob)));
    json.push_str(&format!("    \"mean_qft_2d_single_shot_prob\": {}\n", fmt_f(p2_mean_2d_prob)));
    json.push_str("  },\n");
    json.push_str("  \"panel2_rows\": [\n");
    for (idx, r) in p2_results.iter().enumerate() {
        let comma = if idx + 1 < p2_results.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"order\":{},\"m_2d\":{},\"unitarity_2d_err\":{},\"qft_2d_single_shot_prob\":{},\"qft_2d_verified\":{},\"m_1d\":{},\"unitarity_1d_err\":{},\"dirichlet_nearest_bin_prob\":{},\"dirichlet_two_bin_prob\":{},\"cf_exact_single_shot_prob\":{},\"cf_mc_single_shot_rate\":{},\"cf_recovered_k\":{},\"cf_verified\":{},\"wall_ms\":{}}}{}\n",
            r.order, r.m_2d, fmt_f(r.unitarity_2d_err), fmt_f(r.qft_2d_single_shot_prob),
            r.qft_2d_verified, r.m_1d, fmt_f(r.unitarity_1d_err),
            fmt_f(r.dirichlet_nearest_bin_prob), fmt_f(r.dirichlet_two_bin_prob),
            fmt_f(r.cf_exact_single_shot_prob), fmt_f(r.cf_mc_single_shot_rate),
            r.cf_recovered_k, r.cf_verified, fmt_f(r.wall_ms), comma
        ));
    }
    json.push_str("  ],\n");

    // Panel 3A summary & rows
    json.push_str("  \"panel3a_summary\": {\n");
    json.push_str(&format!("    \"total_evaluations\": {},\n", p3a_points.len()));
    json.push_str(&format!("    \"max_abs_err\": {},\n", fmt_f(p3a_max_err)));
    json.push_str(&format!("    \"max_explicit_density_trace_err\": {},\n", fmt_f(p3a_max_trace_err)));
    json.push_str(&format!("    \"mean_p_dual_gamma0\": {},\n", fmt_f(p3a_gamma0_mean)));
    json.push_str(&format!("    \"mean_p_dual_gamma1\": {},\n", fmt_f(p3a_gamma1_mean)));
    json.push_str(&format!("    \"n127_p_dual_gamma1\": {}\n", fmt_f(p3a_gamma1_n127)));
    json.push_str("  },\n");
    json.push_str("  \"panel3a_gamma_curve\": [\n");
    for (gi, &g) in gammas.iter().enumerate() {
        let pts: Vec<&DecoherencePoint> = p3a_points.iter().filter(|p| (p.gamma - g).abs() < 1e-12).collect();
        let mean_num = pts.iter().map(|p| p.p_dual_num).sum::<f64>() / (pts.len() as f64);
        let mean_exact = pts.iter().map(|p| p.p_dual_exact).sum::<f64>() / (pts.len() as f64);
        let n17 = pts.iter().find(|p| p.order == 17).unwrap().p_dual_num;
        let n127 = pts.iter().find(|p| p.order == 127).unwrap().p_dual_num;
        let max_err = pts.iter().map(|p| p.abs_err).fold(0.0f64, f64::max);
        let comma = if gi + 1 < gammas.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"gamma\":{},\"mean_p_dual_num\":{},\"mean_p_dual_exact\":{},\"n17_p_dual\":{},\"n127_p_dual\":{},\"max_abs_err\":{}}}{}\n",
            fmt_f(g), fmt_f(mean_num), fmt_f(mean_exact), fmt_f(n17), fmt_f(n127), fmt_f(max_err), comma
        ));
    }
    json.push_str("  ],\n");

    // Panel 3B summary & rows
    json.push_str("  \"panel3b_summary\": {\n");
    json.push_str(&format!("    \"total_cold_curves\": {},\n", cold_curves.len()));
    json.push_str(&format!("    \"min_auc_phase_weighted\": {},\n", fmt_f(p3b_min_auc)));
    json.push_str(&format!("    \"max_auc_phase_weighted\": {},\n", fmt_f(p3b_max_auc)));
    json.push_str(&format!("    \"max_mi_bc_phase_weighted\": {},\n", fmt_f(p3b_max_mi)));
    json.push_str(&format!("    \"k256_auc_phase_weighted\": {},\n", fmt_f(p3b_k256.auc_phase_weighted)));
    json.push_str(&format!("    \"k256_mi_bc_phase_weighted\": {},\n", fmt_f(p3b_k256.mi_bc_phase_weighted)));
    json.push_str(&format!("    \"k256_blind_recoveries\": {},\n", p3b_k256.blind_recoveries));
    json.push_str(&format!("    \"total_blind_recoveries_all_k\": {}\n", p3b_total_blind_rec));
    json.push_str("  },\n");
    json.push_str("  \"panel3b_rows\": [\n");
    for (idx, r) in p3b_results.iter().enumerate() {
        let comma = if idx + 1 < p3b_results.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"k_queries\":{},\"n_pos\":{},\"n_neg\":{},\"auc_phase_weighted\":{},\"mi_bc_phase_weighted\":{},\"auc_unweighted\":{},\"mi_bc_unweighted\":{},\"mean_online_score\":{},\"mean_offline_score\":{},\"blind_recoveries\":{},\"total_curves\":{}}}{}\n",
            r.k_queries, r.n_pos, r.n_neg,
            fmt_f(r.auc_phase_weighted), fmt_f(r.mi_bc_phase_weighted),
            fmt_f(r.auc_unweighted), fmt_f(r.mi_bc_unweighted),
            fmt_f(r.mean_online_score), fmt_f(r.mean_offline_score),
            r.blind_recoveries, r.total_curves, comma
        ));
    }
    json.push_str("  ],\n");

    // Panel 3C scaling & resource audit
    json.push_str("  \"panel3c_scaling\": {\n");
    json.push_str(&format!("    \"ols_statevector_amplitudes\": {},\n", fmt_ols(&ols_sv_amps)));
    json.push_str(&format!("    \"ols_classical_sim_qft_2d_ops\": {},\n", fmt_ols(&ols_sim_ops)));
    json.push_str(&format!("    \"ols_classical_sim_fft_2d_ops\": {},\n", fmt_ols(&ols_sim_fft_ops)));
    json.push_str(&format!("    \"ols_classical_sim_wall_ms\": {},\n", fmt_ols(&ols_sim_wall)));
    json.push_str(&format!("    \"ols_small_rho_steps\": {},\n", fmt_ols(&ols_small_rho_steps)));
    json.push_str(&format!("    \"ols_cold_rho_steps\": {},\n", fmt_ols(&ols_cold_rho_steps)));
    json.push_str(&format!("    \"ols_cold_rho_ops30\": {},\n", fmt_ols(&ols_cold_rho_ops30)));
    json.push_str(&format!("    \"ols_cold_rho_wall_ms\": {}\n", fmt_ols(&ols_cold_rho_wall)));
    json.push_str("  },\n");
    json.push_str("  \"panel3c_resource_audit\": [\n");
    for (idx, r) in resource_rows.iter().enumerate() {
        let comma = if idx + 1 < resource_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"bits\":{},\"roetteler_logical_qubits\":{},\"haener_logical_qubits\":{},\"roetteler_toffoli_gates\":{},\"roetteler_log2_toffoli\":{},\"haener_log2_toffoli\":{},\"classical_rho_log2_ec_ops\":{},\"classical_qft_statevector_log2_amps\":{},\"classical_qft_2d_fft_log2_ops\":{},\"classical_qft_vs_rho_log2_penalty\":{}}}{}\n",
            r.bits, r.roetteler_logical_qubits, r.haener_logical_qubits,
            fmt_f(r.roetteler_toffoli_gates), fmt_f(r.roetteler_log2_toffoli),
            fmt_f(r.haener_log2_toffoli), fmt_f(r.classical_rho_log2_ec_ops),
            fmt_f(r.classical_qft_statevector_log2_amps), fmt_f(r.classical_qft_2d_fft_log2_ops),
            fmt_f(r.classical_qft_vs_rho_log2_penalty), comma
        ));
    }
    json.push_str("  ],\n");

    // Panel 4 summary & rows
    json.push_str("  \"panel4_summary\": {\n");
    json.push_str(&format!("    \"small_rho_verified\": {},\n", p4_small_verified));
    json.push_str(&format!("    \"small_rho_total\": {},\n", p4_small_total));
    json.push_str(&format!("    \"cold_rho_verified\": {},\n", p4_cold_verified));
    json.push_str(&format!("    \"cold_rho_total\": {},\n", p4_cold_total));
    json.push_str(&format!("    \"cold_k256_qft_recoveries\": {},\n", p3b_k256.blind_recoveries));
    json.push_str(&format!("    \"max_rho_peak_bytes\": {},\n", p4_max_rho_ram));
    json.push_str(&format!("    \"n127_sim_ops_over_rho_steps\": {},\n", fmt_f(p4_n127_row.sim_ops_over_rho_steps)));
    json.push_str(&format!("    \"n127_sim_ops_over_rho_ops30\": {}\n", fmt_f(p4_n127_row.sim_ops_over_rho_ops30)));
    json.push_str("  },\n");
    json.push_str("  \"panel4_small_rows\": [\n");
    for (idx, r) in p4_small_rows.iter().enumerate() {
        let comma = if idx + 1 < p4_small_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"order\":{},\"shor_quantum_queries\":{},\"sv_amps\":{},\"sim_qft_ops\":{},\"sim_qft_wall_ms\":{},\"rho_verified\":{},\"rho_targets\":{},\"rho_mean_steps\":{},\"rho_mean_ops30\":{},\"rho_mean_wall_ms\":{},\"rho_peak_bytes\":{},\"sim_ops_over_rho_steps\":{},\"sim_ops_over_rho_ops30\":{}}}{}\n",
            r.order, r.shor_quantum_queries, r.sv_amps, r.sim_qft_ops, fmt_f(r.sim_qft_wall_ms),
            r.rho_verified, r.rho_targets, fmt_f(r.rho_mean_steps), fmt_f(r.rho_mean_ops30),
            fmt_f(r.rho_mean_wall_ms), r.rho_peak_bytes,
            fmt_f(r.sim_ops_over_rho_steps), fmt_f(r.sim_ops_over_rho_ops30), comma
        ));
    }
    json.push_str("  ],\n");
    json.push_str("  \"panel4_cold_rows\": [\n");
    for (idx, r) in p4_cold_rows.iter().enumerate() {
        let comma = if idx + 1 < p4_cold_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"bits\":{},\"p\":{},\"order\":{},\"rho_verified\":{},\"rho_targets\":{},\"rho_mean_steps\":{},\"rho_mean_ops30\":{},\"rho_mean_wall_ms\":{},\"rho_peak_bytes\":{}}}{}\n",
            r.bits, r.p, r.order, r.rho_verified, r.rho_targets,
            fmt_f(r.rho_mean_steps), fmt_f(r.rho_mean_ops30), fmt_f(r.rho_mean_wall_ms),
            r.rho_peak_bytes, comma
        ));
    }
    json.push_str("  ]\n");
    json.push_str("}\n");

    let p_out = Path::new(&out_path);
    if let Some(parent) = p_out.parent() {
        fs::create_dir_all(parent).expect("create output directory");
    }
    fs::write(p_out, json).expect("write results.json");
    eprintln!(
        "Wave 88C complete in {:.3} s: P1 {}/{} verified (max_off={:.2e}), P2 {}/{} CF verified (min_rate={:.4}), P3A max_err={:.2e}, P3B AUC=[{:.4},{:.4}] MI_max={:.6} rec={}/28, P4 rho {}/{} small + {}/{} cold (cold slope={:.4})",
        total_wall_s,
        p1_verified_keys, p1_results.len(), p1_max_offline,
        p2_cf_verified, p2_results.len(), p2_min_cf_exact,
        p3a_max_err,
        p3b_min_auc, p3b_max_auc, p3b_max_mi, p3b_k256.blind_recoveries,
        p4_small_verified, p4_small_total,
        p4_cold_verified, p4_cold_total,
        ols_cold_rho_ops30.slope
    );
}
