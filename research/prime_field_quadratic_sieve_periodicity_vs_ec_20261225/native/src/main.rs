#![forbid(unsafe_code)]

use prime_qs_periodicity_vs_ec::*;
use std::collections::BTreeMap;
use std::env;
use std::fmt::Write as FmtWrite;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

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
    let seeds_path = seeds_path.expect("--seeds required");
    let out_path = out_path.expect("--out required");

    let t_total = Instant::now();
    let seeds_text = fs::read_to_string(&seeds_path).expect("read SEEDS.json");
    let cfg = parse_json(&seeds_text);
    let streams = cfg.get("streams");

    // ------------------------------------------------------------------------
    // Panel 1: Positive Control A — Live QS Factoring (24 Semiprimes 24..48b)
    // ------------------------------------------------------------------------
    let p1_bits = cfg.get("panel1_semiprime_bits").as_u32_vec();
    let p1_params = cfg.get("panel1_params");
    let min_ratio = p1_params.get("min_p_ratio_sqrt_m").as_f64();
    let max_ratio = p1_params.get("max_p_ratio_sqrt_m").as_f64();
    let fb_bounds = p1_params.get("fb_bounds_by_bits").as_u64_map();
    let block_lens = p1_params.get("block_len_by_bits").as_u64_map();
    let p1_excess = p1_params.get("kernel_excess_relations").as_u64() as usize;

    let mut rng_p1 = SplitMix64::new(streams.get("panel1_semiprime_gen").as_u64());
    let mut p1_rows = Vec::with_capacity(p1_bits.len());
    for &bits in &p1_bits {
        let spec = sample_balanced_semiprime(&mut rng_p1, bits, min_ratio, max_ratio);
        let fb_b = fb_bounds[&bits];
        let blk = block_lens[&bits] as usize;
        let res = qs_factor_semiprime(&spec, fb_b, blk, p1_excess);
        assert!(res.verified, "Panel 1 QS failed on M={}", spec.m);
        assert_eq!(res.q_stride_misses, 0, "Panel 1 q-stride miss on M={}", spec.m);
        p1_rows.push(res);
    }

    let p1_log_m: Vec<f64> = p1_rows.iter().map(|r| (r.m as f64).log2()).collect();
    let p1_log_qs_ops: Vec<f64> = p1_rows.iter().map(|r| (r.qs_total_ops as f64).log2()).collect();
    let p1_log_td_ops: Vec<f64> = p1_rows.iter().map(|r| (r.td_ops as f64).log2()).collect();
    let p1_qs_ols = fit_ols(&p1_log_m, &p1_log_qs_ops);
    let p1_td_ols = fit_ols(&p1_log_m, &p1_log_td_ops);
    let p1_48_rows: Vec<&QsFactorResult> = p1_rows.iter().filter(|r| r.bits == 48).collect();
    let p1_48_mean_ops_speedup = p1_48_rows.iter().map(|r| r.ops_speedup).sum::<f64>()
        / (p1_48_rows.len() as f64);
    let p1_48_mean_wall_speedup = p1_48_rows.iter().map(|r| r.wall_speedup).sum::<f64>()
        / (p1_48_rows.len() as f64);
    let p1_total_stride_checks: u64 = p1_rows.iter().map(|r| r.q_stride_checks).sum();
    let p1_total_stride_misses: u64 = p1_rows.iter().map(|r| r.q_stride_misses).sum();

    // ------------------------------------------------------------------------
    // Panel 2: Positive Control B — q-Stride Log-Sieve vs Trial Division
    // ------------------------------------------------------------------------
    let p2_params = cfg.get("panel2_params");
    let p2_bits = p2_params.get("semiprime_bits").as_u64() as u32;
    let p2_lens = p2_params.get("interval_lengths").as_u64_vec();
    let p2_bounds = p2_params.get("fb_bounds").as_u64_vec();
    let p2_repeats = p2_params.get("timing_repeats").as_u64() as usize;
    let mut rng_p2 = SplitMix64::new(streams.get("panel2_semiprime_gen").as_u64());
    let p2_spec = sample_balanced_semiprime(&mut rng_p2, p2_bits, 0.74, 0.96);

    let mut p2_cells = Vec::with_capacity(p2_lens.len() * p2_bounds.len());
    for &len in &p2_lens {
        for &b in &p2_bounds {
            let cell = run_panel2_cell(p2_spec.m, len as usize, b, p2_repeats);
            assert!(cell.exact_set_match, "Panel 2 recall != 100% at L={len}, B={b}");
            p2_cells.push(cell);
        }
    }
    let p2_min_recall = p2_cells.iter().map(|c| c.recall).fold(1.0f64, f64::min);
    let p2_min_op_red = p2_cells.iter().map(|c| c.op_reduction).fold(f64::INFINITY, f64::min);
    let p2_max_op_red = p2_cells.iter().map(|c| c.op_reduction).fold(0.0f64, f64::max);
    let p2_b512_mean_op_red = p2_cells
        .iter()
        .filter(|c| c.fb_bound == 512)
        .map(|c| c.op_reduction)
        .sum::<f64>()
        / (p2_lens.len() as f64);

    // ------------------------------------------------------------------------
    // Panel 3: Core Cold E(F_p) Non-Sievability & Smooth-x Kernel Decoupling
    // ------------------------------------------------------------------------
    let p3_bits = cfg.get("panel3_curve_bits").as_u32_vec();
    let p3_params = cfg.get("panel3_params");
    let primes_q = p3_params.get("primes_q").as_u64_vec();
    let seq_len = p3_params.get("sequence_len").as_u64() as usize;
    let max_lag = p3_params.get("max_lag").as_u64() as usize;
    let smooth_bounds = p3_params.get("smooth_bound_by_bits").as_u64_map();
    let kernel_fb_sizes: BTreeMap<u32, usize> = p3_params
        .get("kernel_fb_size_by_bits")
        .as_u64_map()
        .into_iter()
        .map(|(k, v)| (k, v as usize))
        .collect();
    let p3_kernel_excess = p3_params.get("kernel_excess").as_u64() as usize;

    let mut rng_p3 = SplitMix64::new(streams.get("panel3_curve_gen").as_u64());
    let mut curves = Vec::with_capacity(p3_bits.len());
    for (idx, &bits) in p3_bits.iter().enumerate() {
        curves.push(sample_prime_order_curve(&mut rng_p3, idx, bits));
    }

    let p3 = run_panel3(
        &curves,
        &primes_q,
        seq_len,
        max_lag,
        &smooth_bounds,
        &kernel_fb_sizes,
        p3_kernel_excess,
        p2_spec.m,
    );

    // ------------------------------------------------------------------------
    // Panel 4: End-to-End Live Benchmarks on the 28 Cold Prime-Order Curves
    // ------------------------------------------------------------------------
    let p4_params = cfg.get("panel4_params");
    let rho_w = p4_params.get("rho_walk_width").as_u64() as usize;
    let rho_seeds_per_curve = p4_params.get("rho_seeds_per_curve").as_u64() as usize;
    let s3_fb_coeff = p4_params.get("s3_ic_fb_coeff").as_f64();
    let s3_excess = p4_params.get("s3_ic_excess_relations").as_u64() as usize;

    let mut rng_q = SplitMix64::new(streams.get("panel4_target_q").as_u64());
    let mut rng_rho = SplitMix64::new(streams.get("panel4_rho_seeds").as_u64());
    let mut rng_s3 = SplitMix64::new(streams.get("panel4_s3_ic_stream").as_u64());
    let mut rng_f2 = SplitMix64::new(streams.get("panel4_f2_probe_stream").as_u64());

    struct CurveP4Row {
        curve_id: usize,
        bits: u32,
        p: u64,
        n: u64,
        rho_mean_ops30: f64,
        rho_mean_steps: f64,
        rho_mean_wall_ms: f64,
        rho_peak_bytes: usize,
        rho_verified_count: usize,
        s3_ops30: u64,
        s3_wall_ms: f64,
        s3_fb_size: usize,
        s3_rels: usize,
        s3_checks: usize,
        s3_verified: bool,
        s3_peak_bytes: usize,
        f2_kernels: usize,
        f2_exact_squares: usize,
        f2_recovered: bool,
        f2_ops30: u64,
        s3_over_rho_ops30: f64,
    }

    let mut p4_rows = Vec::with_capacity(curves.len());
    let mut total_rho_solves = 0usize;
    let mut total_rho_verified = 0usize;
    let mut total_s3_verified = 0usize;
    let mut total_s3_checks = 0usize;
    let mut total_f2_recovered = 0usize;
    let mut rho_beats_s3_count = 0usize;
    let mut max_rho_peak_bytes = 0usize;

    for curve in &curves {
        // Primary target Q for S3 IC, F2 probe, and first Rho seed.
        let secret_primary = 2 + rng_q.gen_range(curve.n - 3);
        let q_primary = curve.scalar_mul(secret_primary, curve.g);

        // 4 Rho seeds/targets per curve = 112 total verified solves.
        let mut rho_ops_sum = 0.0;
        let mut rho_steps_sum = 0.0;
        let mut rho_wall_sum = 0.0;
        let mut rho_ver_c = 0usize;
        let mut rho_mem = 0usize;
        for s_idx in 0..rho_seeds_per_curve {
            let (sec, q_pt) = if s_idx == 0 {
                (secret_primary, q_primary)
            } else {
                let k = 2 + rng_q.gen_range(curve.n - 3);
                (k, curve.scalar_mul(k, curve.g))
            };
            let wseed = rng_rho.next_u64();
            let r = solve_cold_ec_pollard_rho_w16_neg(curve, q_pt, rho_w, wseed);
            assert!(r.verified && r.k_rec == sec);
            total_rho_solves += 1;
            if r.verified {
                total_rho_verified += 1;
                rho_ver_c += 1;
            }
            rho_ops_sum += r.ops30 as f64;
            rho_steps_sum += r.steps as f64;
            rho_wall_sum += r.wall_ms;
            rho_mem = rho_mem.max(r.peak_bytes);
        }
        max_rho_peak_bytes = max_rho_peak_bytes.max(rho_mem);
        let rho_mean_ops30 = rho_ops_sum / (rho_seeds_per_curve as f64);
        let rho_mean_steps = rho_steps_sum / (rho_seeds_per_curve as f64);
        let rho_mean_wall_ms = rho_wall_sum / (rho_seeds_per_curve as f64);

        // Unsievable m=2 S_3 index calculus.
        let s3_seed = rng_s3.next_u64();
        let s3 = solve_ec_s3_unsievable_harvest_ic(curve, q_primary, s3_fb_coeff, s3_excess, s3_seed);
        assert!(s3.verified && s3.k_rec == secret_primary);
        if s3.verified {
            total_s3_verified += 1;
        }
        total_s3_checks += s3.s3_checks_verified;

        // Direct QS smooth-x F_2 kernel probe on mixed target combinations.
        let fb_sz = kernel_fb_sizes[&curve.bits];
        let f2_seed = rng_f2.next_u64();
        let f2 = run_ec_qs_smooth_x_f2_probe(curve, q_primary, fb_sz, p3_kernel_excess, f2_seed);
        if f2.cold_recovered {
            total_f2_recovered += 1;
        }

        let ratio = (s3.ops30 as f64) / rho_mean_ops30;
        if (s3.ops30 as f64) > rho_mean_ops30 {
            rho_beats_s3_count += 1;
        }

        p4_rows.push(CurveP4Row {
            curve_id: curve.id,
            bits: curve.bits,
            p: curve.p,
            n: curve.n,
            rho_mean_ops30,
            rho_mean_steps,
            rho_mean_wall_ms,
            rho_peak_bytes: rho_mem,
            rho_verified_count: rho_ver_c,
            s3_ops30: s3.ops30,
            s3_wall_ms: s3.wall_ms,
            s3_fb_size: s3.fb_size,
            s3_rels: s3.relations_harvested,
            s3_checks: s3.s3_checks_verified,
            s3_verified: s3.verified,
            s3_peak_bytes: s3.peak_bytes,
            f2_kernels: f2.kernel_vectors,
            f2_exact_squares: f2.exact_squares,
            f2_recovered: f2.cold_recovered,
            f2_ops30: f2.ops30,
            s3_over_rho_ops30: ratio,
        });
    }

    let p4_log_n: Vec<f64> = p4_rows.iter().map(|r| (r.n as f64).log2()).collect();
    let p4_log_rho: Vec<f64> = p4_rows.iter().map(|r| r.rho_mean_ops30.log2()).collect();
    let p4_log_rho_steps: Vec<f64> = p4_rows.iter().map(|r| r.rho_mean_steps.log2()).collect();
    let p4_log_s3: Vec<f64> = p4_rows.iter().map(|r| (r.s3_ops30 as f64).log2()).collect();
    let p4_rho_ols = fit_ols(&p4_log_n, &p4_log_rho);
    let p4_rho_steps_ols = fit_ols(&p4_log_n, &p4_log_rho_steps);
    let p4_s3_ols = fit_ols(&p4_log_n, &p4_log_s3);
    let p4_18_rows: Vec<&CurveP4Row> = p4_rows.iter().filter(|r| r.bits == 18).collect();
    let p4_18_s3_over_rho = p4_18_rows.iter().map(|r| r.s3_over_rho_ops30).sum::<f64>()
        / (p4_18_rows.len() as f64);

    let total_wall_s = t_total.elapsed().as_secs_f64();

    // ------------------------------------------------------------------------
    // Emit Exact JSON Output
    // ------------------------------------------------------------------------
    let mut j = String::with_capacity(65536);
    writeln!(j, "{{").unwrap();
    writeln!(j, "  \"study_id\": \"PRIME-QUADRATIC-SIEVE-PERIODICITY-VS-EC-20261225\",").unwrap();
    writeln!(j, "  \"expspec_id\": \"EXP-PQSV-001\",").unwrap();
    writeln!(j, "  \"wall_s\": {:.6},", total_wall_s).unwrap();

    // Panel 1 summary
    writeln!(j, "  \"panel1_summary\": {{").unwrap();
    writeln!(j, "    \"total_semiprimes\": {},", p1_rows.len()).unwrap();
    writeln!(j, "    \"verified_factors\": {},", p1_rows.iter().filter(|r| r.verified).count()).unwrap();
    writeln!(j, "    \"total_q_stride_checks\": {},", p1_total_stride_checks).unwrap();
    writeln!(j, "    \"total_q_stride_misses\": {},", p1_total_stride_misses).unwrap();
    writeln!(j, "    \"q_stride_persistence_rate\": {:.6},", 1.0 - (p1_total_stride_misses as f64 / p1_total_stride_checks as f64)).unwrap();
    writeln!(j, "    \"bits_48_mean_ops_speedup\": {:.4},", p1_48_mean_ops_speedup).unwrap();
    writeln!(j, "    \"bits_48_mean_wall_speedup\": {:.4},", p1_48_mean_wall_speedup).unwrap();
    write_ols(&mut j, "    \"qs_ops_ols\"", &p1_qs_ols, true);
    write_ols(&mut j, "    \"td_ops_ols\"", &p1_td_ols, false);
    writeln!(j, "  }},").unwrap();

    // Panel 1 rows
    writeln!(j, "  \"panel1_rows\": [").unwrap();
    for (idx, r) in p1_rows.iter().enumerate() {
        let comma = if idx + 1 < p1_rows.len() { "," } else { "" };
        writeln!(
            j,
            "    {{\"bits\": {}, \"m\": {}, \"p1\": {}, \"p2\": {}, \"verified\": {}, \"fb_bound\": {}, \"fb_size\": {}, \"smooths\": {}, \"sieve_span\": {}, \"qs_sieve_ops\": {}, \"qs_trial_ops\": {}, \"qs_gauss_ops\": {}, \"qs_total_ops\": {}, \"qs_wall_ms\": {:.4}, \"td_ops\": {}, \"td_wall_ms\": {:.4}, \"ops_speedup\": {:.4}, \"wall_speedup\": {:.4}, \"q_stride_checks\": {}, \"q_stride_misses\": {}, \"kernels_tested\": {}}}{}",
            r.bits, r.m, r.factor_p1, r.factor_p2, r.verified, r.fb_bound, r.fb_size,
            r.smooths_collected, r.sieve_span, r.qs_sieve_ops, r.qs_trial_ops,
            r.qs_gauss_ops, r.qs_total_ops, r.qs_wall_ms, r.td_ops, r.td_wall_ms,
            r.ops_speedup, r.wall_speedup, r.q_stride_checks, r.q_stride_misses,
            r.kernel_vectors_tested, comma
        ).unwrap();
    }
    writeln!(j, "  ],").unwrap();

    // Panel 2 summary & cells
    writeln!(j, "  \"panel2_summary\": {{").unwrap();
    writeln!(j, "    \"semiprime_m\": {},", p2_spec.m).unwrap();
    writeln!(j, "    \"semiprime_bits\": {},", p2_spec.bits).unwrap();
    writeln!(j, "    \"total_cells\": {},", p2_cells.len()).unwrap();
    writeln!(j, "    \"exact_match_cells\": {},", p2_cells.iter().filter(|c| c.exact_set_match).count()).unwrap();
    writeln!(j, "    \"min_recall\": {:.6},", p2_min_recall).unwrap();
    writeln!(j, "    \"min_op_reduction\": {:.4},", p2_min_op_red).unwrap();
    writeln!(j, "    \"max_op_reduction\": {:.4},", p2_max_op_red).unwrap();
    writeln!(j, "    \"b512_mean_op_reduction\": {:.4}", p2_b512_mean_op_red).unwrap();
    writeln!(j, "  }},").unwrap();

    writeln!(j, "  \"panel2_cells\": [").unwrap();
    for (idx, c) in p2_cells.iter().enumerate() {
        let comma = if idx + 1 < p2_cells.len() { "," } else { "" };
        writeln!(
            j,
            "    {{\"interval_len\": {}, \"fb_bound\": {}, \"fb_size\": {}, \"trial_smooths\": {}, \"sieve_smooths\": {}, \"recall\": {:.6}, \"exact_set_match\": {}, \"sieve_ops\": {}, \"trial_ops\": {}, \"op_reduction\": {:.4}, \"sieve_wall_ms\": {:.4}, \"trial_wall_ms\": {:.4}, \"wall_speedup\": {:.4}, \"sieve_candidates_checked\": {}}}{}",
            c.interval_len, c.fb_bound, c.fb_size, c.trial_smooths, c.sieve_smooths,
            c.recall, c.exact_set_match, c.sieve_ops, c.trial_ops, c.op_reduction,
            c.sieve_wall_ms, c.trial_wall_ms, c.wall_speedup, c.sieve_candidates_checked, comma
        ).unwrap();
    }
    writeln!(j, "  ],").unwrap();

    // Panel 3 summary & sub-tables
    writeln!(j, "  \"panel3_summary\": {{").unwrap();
    writeln!(j, "    \"total_curves\": {},", curves.len()).unwrap();
    writeln!(j, "    \"total_3a_pairs\": {},", p3.pairs_3a.len()).unwrap();
    writeln!(j, "    \"total_stride_evals\": {},", p3.total_stride_evals).unwrap();
    writeln!(j, "    \"total_hits\": {},", p3.total_hits).unwrap();
    writeln!(j, "    \"total_persists\": {},", p3.total_persists).unwrap();
    writeln!(j, "    \"pooled_weighted_ratio\": {:.6},", p3.pooled_weighted_ratio).unwrap();
    writeln!(j, "    \"pooled_overall_z\": {:.4},", p3.pooled_overall_z).unwrap();
    writeln!(j, "    \"pooled_mean_ratio\": {:.6},", p3.pooled_mean_ratio).unwrap();
    writeln!(j, "    \"max_pooled_q_abs_z\": {:.4},", p3.max_pooled_q_abs_z).unwrap();
    writeln!(j, "    \"max_pair_abs_z\": {:.4},", p3.max_pair_abs_z).unwrap();
    writeln!(j, "    \"qs_vs_ec_sep_sigma\": {:.2},", p3.qs_vs_ec_sep_sigma).unwrap();
    writeln!(j, "    \"max_abs_smooth_r\": {:.6},", p3.max_abs_smooth_r).unwrap();
    writeln!(j, "    \"min_smooth_auc\": {:.6},", p3.min_smooth_auc).unwrap();
    writeln!(j, "    \"max_smooth_auc\": {:.6},", p3.max_smooth_auc).unwrap();
    writeln!(j, "    \"max_smooth_mi_bc\": {:.6},", p3.max_smooth_mi_bc).unwrap();
    writeln!(j, "    \"max_abs_small_r\": {:.6},", p3.max_abs_small_r).unwrap();
    writeln!(j, "    \"min_small_auc\": {:.6},", p3.min_small_auc).unwrap();
    writeln!(j, "    \"max_small_auc\": {:.6},", p3.max_small_auc).unwrap();
    writeln!(j, "    \"max_small_mi_bc\": {:.6},", p3.max_small_mi_bc).unwrap();
    writeln!(j, "    \"max_abs_qs_ctrl_r\": {:.6},", p3.max_abs_qs_ctrl_r).unwrap();
    writeln!(j, "    \"total_kernel_vectors\": {},", p3.total_kernel_vectors).unwrap();
    writeln!(j, "    \"total_exact_squares\": {},", p3.total_exact_squares).unwrap();
    writeln!(j, "    \"curves_with_ec_relation\": {}", p3.curves_with_ec_relation).unwrap();
    writeln!(j, "  }},").unwrap();

    writeln!(j, "  \"panel3a_pooled_by_q\": [").unwrap();
    for (idx, s) in p3.pooled_3a_by_q.iter().enumerate() {
        let comma = if idx + 1 < p3.pooled_3a_by_q.len() { "," } else { "" };
        writeln!(
            j,
            "    {{\"q\": {}, \"n_hit\": {}, \"n_persist\": {}, \"obs_p\": {:.6}, \"exp_p\": {:.6}, \"ratio\": {:.6}, \"z_score\": {:.4}}}{}",
            s.q, s.n_hit, s.n_persist, s.obs_p, s.exp_p, s.ratio, s.z_score, comma
        ).unwrap();
    }
    writeln!(j, "  ],").unwrap();

    writeln!(j, "  \"panel3b_lags\": [").unwrap();
    for (idx, l) in p3.lags_3b.iter().enumerate() {
        let comma = if idx + 1 < p3.lags_3b.len() { "," } else { "" };
        writeln!(
            j,
            "    {{\"lag\": {}, \"smooth_r\": {:.6}, \"smooth_auc\": {:.6}, \"smooth_mi_bc\": {:.6}, \"small_r\": {:.6}, \"small_auc\": {:.6}, \"small_mi_bc\": {:.6}, \"qs_ctrl_r\": {:.6}, \"qs_ctrl_auc\": {:.6}, \"qs_ctrl_mi_bc\": {:.6}}}{}",
            l.lag, l.smooth_r, l.smooth_auc, l.smooth_mi_bc,
            l.small_r, l.small_auc, l.small_mi_bc,
            l.qs_ctrl_r, l.qs_ctrl_auc, l.qs_ctrl_mi_bc, comma
        ).unwrap();
    }
    writeln!(j, "  ],").unwrap();

    writeln!(j, "  \"panel3c_kernels\": [").unwrap();
    for (idx, k) in p3.kernels_3c.iter().enumerate() {
        let comma = if idx + 1 < p3.kernels_3c.len() { "," } else { "" };
        writeln!(
            j,
            "    {{\"curve_id\": {}, \"bits\": {}, \"p\": {}, \"n\": {}, \"fb_size\": {}, \"smooths_harvested\": {}, \"smooths_exact_verified\": {}, \"kernel_vectors\": {}, \"exact_square_products\": {}, \"ec_unsigned_relations\": {}, \"ec_canonical_relations\": {}}}{}",
            k.curve_id, k.bits, k.p, k.n, k.fb_size, k.smooths_harvested,
            k.smooths_exact_verified, k.kernel_vectors, k.exact_square_products,
            k.ec_unsigned_relations, k.ec_canonical_relations, comma
        ).unwrap();
    }
    writeln!(j, "  ],").unwrap();

    // Panel 4 summary & rows
    writeln!(j, "  \"panel4_summary\": {{").unwrap();
    writeln!(j, "    \"total_curves\": {},", curves.len()).unwrap();
    writeln!(j, "    \"total_rho_solves\": {},", total_rho_solves).unwrap();
    writeln!(j, "    \"total_rho_verified\": {},", total_rho_verified).unwrap();
    writeln!(j, "    \"max_rho_peak_bytes\": {},", max_rho_peak_bytes).unwrap();
    writeln!(j, "    \"total_s3_verified\": {},", total_s3_verified).unwrap();
    writeln!(j, "    \"total_s3_checks_verified\": {},", total_s3_checks).unwrap();
    writeln!(j, "    \"rho_beats_s3_count\": {},", rho_beats_s3_count).unwrap();
    writeln!(j, "    \"bits_18_s3_over_rho_ops30\": {:.4},", p4_18_s3_over_rho).unwrap();
    writeln!(j, "    \"f2_probe_cold_recovered\": {},", total_f2_recovered).unwrap();
    write_ols(&mut j, "    \"rho_ops30_ols\"", &p4_rho_ols, true);
    write_ols(&mut j, "    \"rho_steps_ols\"", &p4_rho_steps_ols, true);
    write_ols(&mut j, "    \"s3_ic_ops30_ols\"", &p4_s3_ols, false);
    writeln!(j, "  }},").unwrap();

    writeln!(j, "  \"panel4_rows\": [").unwrap();
    for (idx, r) in p4_rows.iter().enumerate() {
        let comma = if idx + 1 < p4_rows.len() { "," } else { "" };
        writeln!(
            j,
            "    {{\"curve_id\": {}, \"bits\": {}, \"p\": {}, \"n\": {}, \"rho_mean_ops30\": {:.2}, \"rho_mean_steps\": {:.2}, \"rho_mean_wall_ms\": {:.4}, \"rho_peak_bytes\": {}, \"rho_verified_count\": {}, \"s3_ops30\": {}, \"s3_wall_ms\": {:.4}, \"s3_fb_size\": {}, \"s3_rels\": {}, \"s3_checks\": {}, \"s3_verified\": {}, \"s3_peak_bytes\": {}, \"f2_kernels\": {}, \"f2_exact_squares\": {}, \"f2_recovered\": {}, \"f2_ops30\": {}, \"s3_over_rho_ops30\": {:.4}}}{}",
            r.curve_id, r.bits, r.p, r.n, r.rho_mean_ops30, r.rho_mean_steps, r.rho_mean_wall_ms,
            r.rho_peak_bytes, r.rho_verified_count, r.s3_ops30, r.s3_wall_ms,
            r.s3_fb_size, r.s3_rels, r.s3_checks, r.s3_verified, r.s3_peak_bytes,
            r.f2_kernels, r.f2_exact_squares, r.f2_recovered, r.f2_ops30,
            r.s3_over_rho_ops30, comma
        ).unwrap();
    }
    writeln!(j, "  ]").unwrap();
    writeln!(j, "}}").unwrap();

    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("create output dir");
    }
    fs::write(&out_path, &j).expect("write results json");

    eprintln!(
        "Wave 87A done in {:.3}s | P1 QS slope={:.4} vs TD={:.4} (48b {:.1}x) | P2 recall={:.4} max_red={:.1}x | P3A ratio={:.4} max|Z|={:.2} sep={:.1}sig | P3B max|r|={:.4}/{:.4} | P3C rels={}/{} | P4 rho={:.4} s3={:.4} f2={}/{}",
        total_wall_s,
        p1_qs_ols.slope,
        p1_td_ols.slope,
        p1_48_mean_ops_speedup,
        p2_min_recall,
        p2_max_op_red,
        p3.pooled_mean_ratio,
        p3.max_pooled_q_abs_z,
        p3.qs_vs_ec_sep_sigma,
        p3.max_abs_smooth_r,
        p3.max_abs_small_r,
        p3.curves_with_ec_relation,
        curves.len(),
        p4_rho_ols.slope,
        p4_s3_ols.slope,
        total_f2_recovered,
        curves.len()
    );
}

fn write_ols(j: &mut String, label: &str, fit: &OlsFit, trailing_comma: bool) {
    let comma = if trailing_comma { "," } else { "" };
    writeln!(
        j,
        "{}: {{\"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}, \"se_slope\": {:.6}, \"ci95_low\": {:.6}, \"ci95_high\": {:.6}, \"n\": {}}}{}",
        label, fit.slope, fit.intercept, fit.r2, fit.se_slope, fit.ci95_low, fit.ci95_high, fit.n, comma
    )
    .unwrap();
}
