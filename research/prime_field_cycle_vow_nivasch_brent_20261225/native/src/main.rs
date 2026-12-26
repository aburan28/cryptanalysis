#![forbid(unsafe_code)]

use prime_cycle_vow::{
    choose_dp_bits_single, choose_dp_bits_vow, generate_prime_order_curve, ols_fit,
    run_golden_vs_any_contrast, solve_brent, solve_dp_single, solve_floyd, solve_nivasch,
    solve_oracle, solve_vow_parallel, Curve, OlsFit, Rng64, SeedsConfig, WalkSpec,
};
use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

fn fmt_ols(o: &OlsFit) -> String {
    format!(
        "{{\"n\":{},\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"se_slope\":{:.6},\"ci95_lo\":{:.6},\"ci95_hi\":{:.6}}}",
        o.n, o.slope, o.intercept, o.r2, o.se_slope, o.ci95_lo, o.ci95_hi
    )
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;
    let mut i = 1;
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
            other => {
                eprintln!("Unknown argument: {other}");
                std::process::exit(2);
            }
        }
        i += 1;
    }

    let seeds_path = seeds_path.expect("missing --seeds PATH");
    let out_path = out_path.expect("missing --out PATH");
    let seeds_text = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");
    let cfg = SeedsConfig::parse(&seeds_text).expect("failed to parse SEEDS.json");

    let t_total = Instant::now();

    // ========================================================================
    // PANEL 1: Exact Functional-Graph Oracle Verification (10..14b, 512 starts)
    // ========================================================================
    let t_p1 = Instant::now();
    let mut p1_curve_rng = Rng64::new(cfg.stream_p1_curve_gen);
    let mut p1_start_rng = Rng64::new(cfg.stream_p1_starts);
    let mut p1_table_rng = Rng64::new(cfg.stream_p1_walk_tables);

    let p1_curves: Vec<Curve> = cfg
        .p1_curve_bits
        .iter()
        .map(|&b| generate_prime_order_curve(b, &mut p1_curve_rng))
        .collect();

    let mut p1_curve_rows_json = Vec::new();
    let mut p1_total_starts = 0usize;
    let mut p1_oracle_verified = 0usize;
    let mut p1_floyd_verified = 0usize;
    let mut p1_brent_verified = 0usize;
    let mut p1_niv1_verified = 0usize;
    let mut p1_niv4_verified = 0usize;
    let mut p1_niv16_verified = 0usize;
    let mut p1_dp_verified = 0usize;
    let mut p1_dp_same_cycle = 0usize;

    // Accumulate pooled exact ratio sums (sum(steps)/sum(rho) and sum(steps/sqrt(M_eff))/N).
    let mut sum_rho = 0.0f64;
    let mut sum_floyd = 0.0f64;
    let mut sum_brent = 0.0f64;
    let mut sum_niv1 = 0.0f64;
    let mut sum_niv4 = 0.0f64;
    let mut sum_niv16 = 0.0f64;
    let mut sum_dp_all = 0.0f64;
    let mut sum_dp_same_steps = 0.0f64;
    let mut sum_dp_same_rho = 0.0f64;

    let mut sum_rho_over_sqrtm = 0.0f64;
    let mut sum_floyd_over_sqrtm = 0.0f64;
    let mut sum_brent_over_sqrtm = 0.0f64;
    let mut sum_niv1_over_sqrtm = 0.0f64;
    let mut sum_niv4_over_sqrtm = 0.0f64;
    let mut sum_niv16_over_sqrtm = 0.0f64;
    let mut sum_dp_over_sqrtm = 0.0f64;
    let mut sum_niv1_peak_stack = 0.0f64;
    let mut sum_niv1_ln_rho = 0.0f64;
    let mut sum_niv4_peak_stack = 0.0f64;
    let mut sum_niv16_peak_stack = 0.0f64;
    let mut sum_dp_peak_entries = 0.0f64;
    let mut p1_total_escapes = 0u64;

    for (c_idx, curve) in p1_curves.iter().enumerate() {
        let k_sec = 2 + p1_start_rng.next_range(curve.order - 3);
        let q_pt = curve.scalar_mul(k_sec, curve.g);
        let spec = WalkSpec::build(curve, q_pt, p1_table_rng.next_u64());
        let dp_bits = choose_dp_bits_single(curve, cfg.p1_dp_target_ratio);
        let dp_salt = p1_table_rng.next_u64();
        let sqrt_m = (curve.quotient_size() as f64).sqrt();

        let mut c_rho = 0.0f64;
        let mut c_floyd = 0.0f64;
        let mut c_brent = 0.0f64;
        let mut c_niv1 = 0.0f64;
        let mut c_niv4 = 0.0f64;
        let mut c_niv16 = 0.0f64;
        let mut c_dp = 0.0f64;
        let mut c_niv1_stack = 0.0f64;

        let mut done = 0usize;
        while done < cfg.p1_starts_per_curve {
            let start = spec.random_start(&mut p1_start_rng);
            let Some(ora) = solve_oracle(&spec, &start) else {
                continue;
            };
            if !ora.verified || ora.k_rec != k_sec {
                continue;
            }
            let fl = solve_floyd(&spec, &start, &mut p1_start_rng);
            let br = solve_brent(&spec, &start, &mut p1_start_rng);
            let n1 = solve_nivasch(&spec, &start, cfg.p1_nivasch_ks[0], dp_salt ^ 1, &mut p1_start_rng);
            let n4 = solve_nivasch(&spec, &start, cfg.p1_nivasch_ks[1], dp_salt ^ 4, &mut p1_start_rng);
            let n16 = solve_nivasch(&spec, &start, cfg.p1_nivasch_ks[2], dp_salt ^ 16, &mut p1_start_rng);
            let dp = solve_dp_single(&spec, &start, dp_bits, dp_salt, &mut p1_start_rng);

            assert!(fl.verified && fl.k_rec == k_sec);
            assert!(br.verified && br.k_rec == k_sec);
            assert!(n1.verified && n1.k_rec == k_sec);
            assert!(n4.verified && n4.k_rec == k_sec);
            assert!(n16.verified && n16.k_rec == k_sec);
            assert!(dp.verified && dp.k_rec == k_sec);

            p1_total_starts += 1;
            p1_oracle_verified += 1;
            p1_floyd_verified += 1;
            p1_brent_verified += 1;
            p1_niv1_verified += 1;
            p1_niv4_verified += 1;
            p1_niv16_verified += 1;
            p1_dp_verified += 1;
            p1_total_escapes += ora.escape_steps;

            let r = ora.rho as f64;
            sum_rho += r;
            sum_floyd += fl.steps as f64;
            sum_brent += br.steps as f64;
            sum_niv1 += n1.steps as f64;
            sum_niv4 += n4.steps as f64;
            sum_niv16 += n16.steps as f64;
            sum_dp_all += dp.steps as f64;
            if dp.same_cycle {
                p1_dp_same_cycle += 1;
                sum_dp_same_steps += dp.steps as f64;
                sum_dp_same_rho += r;
            }

            sum_rho_over_sqrtm += r / sqrt_m;
            sum_floyd_over_sqrtm += (fl.steps as f64) / sqrt_m;
            sum_brent_over_sqrtm += (br.steps as f64) / sqrt_m;
            sum_niv1_over_sqrtm += (n1.steps as f64) / sqrt_m;
            sum_niv4_over_sqrtm += (n4.steps as f64) / sqrt_m;
            sum_niv16_over_sqrtm += (n16.steps as f64) / sqrt_m;
            sum_dp_over_sqrtm += (dp.steps as f64) / sqrt_m;

            sum_niv1_peak_stack += n1.peak_entries as f64;
            sum_niv1_ln_rho += r.max(1.0).ln();
            sum_niv4_peak_stack += n4.peak_entries as f64;
            sum_niv16_peak_stack += n16.peak_entries as f64;
            sum_dp_peak_entries += dp.peak_entries as f64;

            c_rho += r;
            c_floyd += fl.steps as f64;
            c_brent += br.steps as f64;
            c_niv1 += n1.steps as f64;
            c_niv4 += n4.steps as f64;
            c_niv16 += n16.steps as f64;
            c_dp += dp.steps as f64;
            c_niv1_stack += n1.peak_entries as f64;
            done += 1;
        }

        let sf = cfg.p1_starts_per_curve as f64;
        p1_curve_rows_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"order\":{},\"quotient_size\":{},\"dp_bits\":{},\"starts\":{},\"mean_rho\":{:.3},\"floyd_over_rho\":{:.4},\"brent_over_rho\":{:.4},\"niv1_over_rho\":{:.4},\"niv4_over_rho\":{:.4},\"niv16_over_rho\":{:.4},\"dp_over_rho\":{:.4},\"floyd_over_sqrtm\":{:.4},\"brent_over_sqrtm\":{:.4},\"niv1_over_sqrtm\":{:.4},\"niv4_over_sqrtm\":{:.4},\"niv16_over_sqrtm\":{:.4},\"dp_over_sqrtm\":{:.4},\"niv1_mean_peak_stack\":{:.3}}}",
            c_idx,
            curve.bits,
            curve.p,
            curve.order,
            curve.quotient_size(),
            dp_bits,
            cfg.p1_starts_per_curve,
            c_rho / sf,
            c_floyd / c_rho,
            c_brent / c_rho,
            c_niv1 / c_rho,
            c_niv4 / c_rho,
            c_niv16 / c_rho,
            c_dp / c_rho,
            (c_floyd / sf) / sqrt_m,
            (c_brent / sf) / sqrt_m,
            (c_niv1 / sf) / sqrt_m,
            (c_niv4 / sf) / sqrt_m,
            (c_niv16 / sf) / sqrt_m,
            (c_dp / sf) / sqrt_m,
            c_niv1_stack / sf
        ));
    }
    let p1_wall_ms = t_p1.elapsed().as_secs_f64() * 1000.0;
    let p1_nf = p1_total_starts as f64;

    // ========================================================================
    // PANEL 2: Medium-Scale Single-Walk Shootout (16..26b, 16 curves, 640 solves)
    // ========================================================================
    let t_p2 = Instant::now();
    let mut p2_curve_rng = Rng64::new(cfg.stream_p2_curve_gen);
    let mut p2_target_rng = Rng64::new(cfg.stream_p2_targets);
    let mut p2_table_rng = Rng64::new(cfg.stream_p2_walk_tables);

    let p2_curves: Vec<Curve> = cfg
        .p2_curve_bits
        .iter()
        .map(|&b| generate_prime_order_curve(b, &mut p2_curve_rng))
        .collect();

    // Pre-sample deterministic targets and WalkSpecs shared across Panels 2 & 3!
    let mut p2_targets: Vec<Vec<(u64, prime_cycle_vow::Pt, u64)>> = Vec::with_capacity(p2_curves.len());
    for curve in &p2_curves {
        let mut tlist = Vec::with_capacity(cfg.p2_targets_per_curve);
        for _ in 0..cfg.p2_targets_per_curve {
            let k_sec = 2 + p2_target_rng.next_range(curve.order - 3);
            let q_pt = curve.scalar_mul(k_sec, curve.g);
            let walk_seed = p2_table_rng.next_u64();
            tlist.push((k_sec, q_pt, walk_seed));
        }
        p2_targets.push(tlist);
    }

    let mut p2_rows_json = Vec::new();
    let mut p2_total_solves = 0usize;
    let mut p2_total_verified = 0usize;
    let mut p2_hierarchy_strict_floyd_gt_brent = 0usize;
    let mut p2_hierarchy_strict_brent_gt_n1 = 0usize;
    let mut p2_hierarchy_strict_n1_gt_n8 = 0usize;
    let mut p2_hierarchy_strict_n1_gt_dp = 0usize;
    let mut p2_hierarchy_full_order = 0usize;

    let mut xs_log2_n = Vec::new();
    let mut ys_floyd_steps = Vec::new();
    let mut ys_brent_steps = Vec::new();
    let mut ys_niv1_steps = Vec::new();
    let mut ys_niv8_steps = Vec::new();
    let mut ys_dp_steps = Vec::new();

    let mut ys_floyd_ops30 = Vec::new();
    let mut ys_brent_ops30 = Vec::new();
    let mut ys_niv1_ops30 = Vec::new();
    let mut ys_niv8_ops30 = Vec::new();
    let mut ys_dp_ops30 = Vec::new();

    let mut p2_ratio_floyd_sqrtm = 0.0f64;
    let mut p2_ratio_brent_sqrtm = 0.0f64;
    let mut p2_ratio_niv1_sqrtm = 0.0f64;
    let mut p2_ratio_niv8_sqrtm = 0.0f64;
    let mut p2_ratio_dp_sqrtm = 0.0f64;

    let mut p2_max_bytes_floyd = 0usize;
    let mut p2_max_bytes_brent = 0usize;
    let mut p2_max_bytes_niv1 = 0usize;
    let mut p2_max_bytes_niv8 = 0usize;
    let mut p2_max_bytes_dp = 0usize;

    for (c_idx, curve) in p2_curves.iter().enumerate() {
        let dp_bits = choose_dp_bits_single(curve, cfg.p2_dp_target_ratio);
        let sqrt_m = (curve.quotient_size() as f64).sqrt();
        let mut fl_s = 0.0;
        let mut br_s = 0.0;
        let mut n1_s = 0.0;
        let mut n8_s = 0.0;
        let mut dp_s = 0.0;

        let mut fl_o = 0.0;
        let mut br_o = 0.0;
        let mut n1_o = 0.0;
        let mut n8_o = 0.0;
        let mut dp_o = 0.0;

        let mut fl_ms = 0.0;
        let mut br_ms = 0.0;
        let mut n1_ms = 0.0;
        let mut n8_ms = 0.0;
        let mut dp_ms = 0.0;

        let mut fl_b = 0usize;
        let mut br_b = 0usize;
        let mut n1_b = 0usize;
        let mut n8_b = 0usize;
        let mut dp_b = 0usize;

        for &(k_sec, q_pt, walk_seed) in &p2_targets[c_idx] {
            let spec = WalkSpec::build(curve, q_pt, walk_seed);
            let start = spec.random_start(&mut p2_target_rng);
            let dp_salt = walk_seed ^ 0xa5a5_5a5a_f0f0_0f0f;

            let fl = solve_floyd(&spec, &start, &mut p2_target_rng);
            let br = solve_brent(&spec, &start, &mut p2_target_rng);
            let n1 = solve_nivasch(&spec, &start, cfg.p2_nivasch_ks[0], dp_salt ^ 1, &mut p2_target_rng);
            let n8 = solve_nivasch(&spec, &start, cfg.p2_nivasch_ks[1], dp_salt ^ 8, &mut p2_target_rng);
            let dp = solve_dp_single(&spec, &start, dp_bits, dp_salt, &mut p2_target_rng);

            for r in [&fl, &br, &n1, &n8, &dp] {
                p2_total_solves += 1;
                assert!(r.verified && r.k_rec == k_sec);
                p2_total_verified += 1;
            }

            fl_s += fl.steps as f64;
            br_s += br.steps as f64;
            n1_s += n1.steps as f64;
            n8_s += n8.steps as f64;
            dp_s += dp.steps as f64;

            fl_o += fl.ops30 as f64;
            br_o += br.ops30 as f64;
            n1_o += n1.ops30 as f64;
            n8_o += n8.ops30 as f64;
            dp_o += dp.ops30 as f64;

            fl_ms += (fl.wall_ns as f64) / 1e6;
            br_ms += (br.wall_ns as f64) / 1e6;
            n1_ms += (n1.wall_ns as f64) / 1e6;
            n8_ms += (n8.wall_ns as f64) / 1e6;
            dp_ms += (dp.wall_ns as f64) / 1e6;

            fl_b = fl_b.max(fl.peak_bytes);
            br_b = br_b.max(br.peak_bytes);
            n1_b = n1_b.max(n1.peak_bytes);
            n8_b = n8_b.max(n8.peak_bytes);
            dp_b = dp_b.max(dp.peak_bytes);
        }

        let tf = cfg.p2_targets_per_curve as f64;
        fl_s /= tf;
        br_s /= tf;
        n1_s /= tf;
        n8_s /= tf;
        dp_s /= tf;

        fl_o /= tf;
        br_o /= tf;
        n1_o /= tf;
        n8_o /= tf;
        dp_o /= tf;

        fl_ms /= tf;
        br_ms /= tf;
        n1_ms /= tf;
        n8_ms /= tf;
        dp_ms /= tf;

        if fl_s > br_s {
            p2_hierarchy_strict_floyd_gt_brent += 1;
        }
        if br_s > n1_s {
            p2_hierarchy_strict_brent_gt_n1 += 1;
        }
        if n1_s > n8_s {
            p2_hierarchy_strict_n1_gt_n8 += 1;
        }
        if n1_s > dp_s {
            p2_hierarchy_strict_n1_gt_dp += 1;
        }
        if dp_s <= n8_s * 1.15 && n8_s < n1_s && n1_s < br_s && br_s < fl_s {
            p2_hierarchy_full_order += 1;
        }

        p2_ratio_floyd_sqrtm += fl_s / sqrt_m;
        p2_ratio_brent_sqrtm += br_s / sqrt_m;
        p2_ratio_niv1_sqrtm += n1_s / sqrt_m;
        p2_ratio_niv8_sqrtm += n8_s / sqrt_m;
        p2_ratio_dp_sqrtm += dp_s / sqrt_m;

        p2_max_bytes_floyd = p2_max_bytes_floyd.max(fl_b);
        p2_max_bytes_brent = p2_max_bytes_brent.max(br_b);
        p2_max_bytes_niv1 = p2_max_bytes_niv1.max(n1_b);
        p2_max_bytes_niv8 = p2_max_bytes_niv8.max(n8_b);
        p2_max_bytes_dp = p2_max_bytes_dp.max(dp_b);

        xs_log2_n.push((curve.order as f64).log2());
        ys_floyd_steps.push(fl_s.log2());
        ys_brent_steps.push(br_s.log2());
        ys_niv1_steps.push(n1_s.log2());
        ys_niv8_steps.push(n8_s.log2());
        ys_dp_steps.push(dp_s.log2());

        ys_floyd_ops30.push(fl_o.log2());
        ys_brent_ops30.push(br_o.log2());
        ys_niv1_ops30.push(n1_o.log2());
        ys_niv8_ops30.push(n8_o.log2());
        ys_dp_ops30.push(dp_o.log2());

        p2_rows_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"order\":{},\"quotient_size\":{},\"dp_bits\":{},\"targets\":{},\"floyd\":{{\"mean_steps\":{:.2},\"mean_ops30\":{:.2},\"mean_ms\":{:.4},\"peak_bytes\":{},\"over_sqrtm\":{:.4}}},\"brent\":{{\"mean_steps\":{:.2},\"mean_ops30\":{:.2},\"mean_ms\":{:.4},\"peak_bytes\":{},\"over_sqrtm\":{:.4}}},\"nivasch_k1\":{{\"mean_steps\":{:.2},\"mean_ops30\":{:.2},\"mean_ms\":{:.4},\"peak_bytes\":{},\"over_sqrtm\":{:.4}}},\"nivasch_k8\":{{\"mean_steps\":{:.2},\"mean_ops30\":{:.2},\"mean_ms\":{:.4},\"peak_bytes\":{},\"over_sqrtm\":{:.4}}},\"dp_vow_m1\":{{\"mean_steps\":{:.2},\"mean_ops30\":{:.2},\"mean_ms\":{:.4},\"peak_bytes\":{},\"over_sqrtm\":{:.4}}}}}",
            c_idx,
            curve.bits,
            curve.p,
            curve.order,
            curve.quotient_size(),
            dp_bits,
            cfg.p2_targets_per_curve,
            fl_s, fl_o, fl_ms, fl_b, fl_s / sqrt_m,
            br_s, br_o, br_ms, br_b, br_s / sqrt_m,
            n1_s, n1_o, n1_ms, n1_b, n1_s / sqrt_m,
            n8_s, n8_o, n8_ms, n8_b, n8_s / sqrt_m,
            dp_s, dp_o, dp_ms, dp_b, dp_s / sqrt_m
        ));
    }
    let p2_wall_ms = t_p2.elapsed().as_secs_f64() * 1000.0;
    let p2_nc = p2_curves.len() as f64;

    let ols_p2_steps_floyd = ols_fit(&xs_log2_n, &ys_floyd_steps);
    let ols_p2_steps_brent = ols_fit(&xs_log2_n, &ys_brent_steps);
    let ols_p2_steps_niv1 = ols_fit(&xs_log2_n, &ys_niv1_steps);
    let ols_p2_steps_niv8 = ols_fit(&xs_log2_n, &ys_niv8_steps);
    let ols_p2_steps_dp = ols_fit(&xs_log2_n, &ys_dp_steps);

    let ols_p2_ops30_floyd = ols_fit(&xs_log2_n, &ys_floyd_ops30);
    let ols_p2_ops30_brent = ols_fit(&xs_log2_n, &ys_brent_ops30);
    let ols_p2_ops30_niv1 = ols_fit(&xs_log2_n, &ys_niv1_ops30);
    let ols_p2_ops30_niv8 = ols_fit(&xs_log2_n, &ys_niv8_ops30);
    let ols_p2_ops30_dp = ols_fit(&xs_log2_n, &ys_dp_ops30);

    // ========================================================================
    // PANEL 3: Live vOW Parallel DP Scaling, Work Conservation & Golden Contrast
    // ========================================================================
    let t_p3 = Instant::now();
    let mut p3_tuned_rng = Rng64::new(cfg.stream_p3_vow_tuned);
    let mut p3_sparse_rng = Rng64::new(cfg.stream_p3_vow_sparse);

    let mut p3_tuned_solves = 0usize;
    let mut p3_tuned_verified = 0usize;
    let mut p3_tuned_rows_json = Vec::new();

    // Per-M arrays across the 16 curves for OLS(log2(W_total) vs log2(N)) and pooled speedups.
    let m_list = &cfg.p3_processors_m;
    let mut ys_vow_work_by_m: Vec<Vec<f64>> = vec![Vec::new(); m_list.len()];
    let mut ys_vow_wall_by_m: Vec<Vec<f64>> = vec![Vec::new(); m_list.len()];
    let mut work_over_birthday_sum = vec![0.0f64; m_list.len()];
    let mut work_over_m1_sum = vec![0.0f64; m_list.len()];
    let mut speedup_vs_m1_sum = vec![0.0f64; m_list.len()];
    // Also track the 4 largest curves (24..26b) where M=64 has plenty of headroom.
    let mut hi_speedup_vs_m1_sum = vec![0.0f64; m_list.len()];
    let mut hi_work_over_m1_sum = vec![0.0f64; m_list.len()];
    let mut hi_count = 0usize;

    for (c_idx, curve) in p2_curves.iter().enumerate() {
        let w_birthday = (std::f64::consts::PI * (curve.order as f64) / 4.0).sqrt();
        let mut m_entries_json = Vec::new();
        let mut wall_m1 = 0.0f64;
        let mut work_m1 = 0.0f64;
        let is_hi = curve.bits >= 24;
        if is_hi {
            hi_count += 1;
        }

        let max_m = *m_list.iter().max().unwrap_or(&64);
        let shared_dp_bits = choose_dp_bits_vow(curve, max_m, cfg.p3_tuned_dp_tail_budget);

        for (mi, &m_procs) in m_list.iter().enumerate() {
            let dp_bits = shared_dp_bits;
            let mut sum_wall = 0.0f64;
            let mut sum_work = 0.0f64;
            let mut sum_ops = 0.0f64;
            let mut max_bytes = 0usize;

            for &(k_sec, q_pt, walk_seed) in
                p2_targets[c_idx].iter().take(cfg.p3_tuned_targets_per_curve)
            {
                let spec = WalkSpec::build(curve, q_pt, walk_seed);
                let dp_salt = walk_seed ^ 0x3333_7777_bbbb_ffff;
                let run_seed = p3_tuned_rng.next_u64();
                let res = solve_vow_parallel(&spec, m_procs, dp_bits, dp_salt, run_seed);
                p3_tuned_solves += 1;
                assert!(res.verified && res.k_rec == k_sec);
                p3_tuned_verified += 1;

                sum_wall += res.wall_rounds as f64;
                sum_work += res.total_work as f64;
                sum_ops += res.ops30 as f64;
                max_bytes = max_bytes.max(res.peak_bytes);
            }
            let tf = cfg.p3_tuned_targets_per_curve as f64;
            let mean_wall = sum_wall / tf;
            let mean_work = sum_work / tf;
            let mean_ops = sum_ops / tf;
            if mi == 0 {
                wall_m1 = mean_wall;
                work_m1 = mean_work;
            }
            let speedup = wall_m1 / mean_wall;
            let work_ratio_m1 = mean_work / work_m1;
            let work_ratio_bday = mean_work / w_birthday;

            ys_vow_work_by_m[mi].push(mean_work.log2());
            ys_vow_wall_by_m[mi].push(mean_wall.log2());
            work_over_birthday_sum[mi] += work_ratio_bday;
            work_over_m1_sum[mi] += work_ratio_m1;
            speedup_vs_m1_sum[mi] += speedup;
            if is_hi {
                hi_speedup_vs_m1_sum[mi] += speedup;
                hi_work_over_m1_sum[mi] += work_ratio_m1;
            }

            m_entries_json.push(format!(
                "{{\"m\":{},\"dp_bits\":{},\"mean_wall_rounds\":{:.3},\"mean_total_work\":{:.2},\"mean_ops30\":{:.2},\"speedup_vs_m1\":{:.4},\"work_over_m1\":{:.4},\"work_over_birthday\":{:.4},\"peak_bytes\":{}}}",
                m_procs, dp_bits, mean_wall, mean_work, mean_ops, speedup, work_ratio_m1, work_ratio_bday, max_bytes
            ));
        }

        p3_tuned_rows_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"order\":{},\"birthday_sqrt_pi_n_4\":{:.3},\"m_runs\":[{}]}}",
            c_idx,
            curve.bits,
            curve.order,
            w_birthday,
            m_entries_json.join(",")
        ));
    }

    // Fit pooled OLS of log2(T_wall) vs log2(M) across normalized curves (using log2(T_wall(M)/T_wall(1))).
    let mut xs_log2_m_all = Vec::new();
    let mut ys_log2_rel_wall_all = Vec::new();
    let mut xs_log2_m_hi = Vec::new();
    let mut ys_log2_rel_wall_hi = Vec::new();
    for (c_idx, curve) in p2_curves.iter().enumerate() {
        let base_wall = ys_vow_wall_by_m[0][c_idx];
        for (mi, &m_procs) in m_list.iter().enumerate() {
            let lm = (m_procs as f64).log2();
            let rel_lw = ys_vow_wall_by_m[mi][c_idx] - base_wall;
            xs_log2_m_all.push(lm);
            ys_log2_rel_wall_all.push(rel_lw);
            if curve.bits >= 24 {
                xs_log2_m_hi.push(lm);
                ys_log2_rel_wall_hi.push(rel_lw);
            }
        }
    }
    let ols_p3_latency_vs_m_all = ols_fit(&xs_log2_m_all, &ys_log2_rel_wall_all);
    let ols_p3_latency_vs_m_hi = ols_fit(&xs_log2_m_hi, &ys_log2_rel_wall_hi);

    let ols_p3_work_vs_n: Vec<OlsFit> = ys_vow_work_by_m
        .iter()
        .map(|ys| ols_fit(&xs_log2_n, ys))
        .collect();

    // Panel 3b: Fixed-Sparse-Theta Overhead Ablation (4 largest curves, 24..26b, dp_bits = 8 -> 1/theta = 256)
    let mut p3_sparse_solves = 0usize;
    let mut p3_sparse_verified = 0usize;
    let mut p3_sparse_rows_json = Vec::new();
    let mut sparse_work_over_m1_sum = vec![0.0f64; m_list.len()];
    let mut sparse_speedup_sum = vec![0.0f64; m_list.len()];
    let mut sparse_theory_work_sum = vec![0.0f64; m_list.len()];
    let mut sparse_obs_work_sum = vec![0.0f64; m_list.len()];

    for &c_idx in &cfg.p3_sparse_curve_indices {
        let curve = &p2_curves[c_idx];
        let w_birthday = (std::f64::consts::PI * (curve.order as f64) / 4.0).sqrt();
        let inv_theta = (1u64 << cfg.p3_sparse_dp_bits) as f64;
        let mut m_entries = Vec::new();
        let mut wall_m1 = 0.0f64;
        let mut work_m1 = 0.0f64;

        for (mi, &m_procs) in m_list.iter().enumerate() {
            let mut sum_wall = 0.0f64;
            let mut sum_work = 0.0f64;
            for &(k_sec, q_pt, walk_seed) in
                p2_targets[c_idx].iter().take(cfg.p3_sparse_targets_per_curve)
            {
                let spec = WalkSpec::build(curve, q_pt, walk_seed);
                let dp_salt = walk_seed ^ 0x9999_1111_5555_dddd;
                let run_seed = p3_sparse_rng.next_u64();
                let res =
                    solve_vow_parallel(&spec, m_procs, cfg.p3_sparse_dp_bits, dp_salt, run_seed);
                p3_sparse_solves += 1;
                assert!(res.verified && res.k_rec == k_sec);
                p3_sparse_verified += 1;
                sum_wall += res.wall_rounds as f64;
                sum_work += res.total_work as f64;
            }
            let tf = cfg.p3_sparse_targets_per_curve as f64;
            let mean_wall = sum_wall / tf;
            let mean_work = sum_work / tf;
            let theory_work = w_birthday + (m_procs as f64) * inv_theta;
            if mi == 0 {
                wall_m1 = mean_wall;
                work_m1 = mean_work;
            }
            sparse_work_over_m1_sum[mi] += mean_work / work_m1;
            sparse_speedup_sum[mi] += wall_m1 / mean_wall;
            sparse_theory_work_sum[mi] += theory_work;
            sparse_obs_work_sum[mi] += mean_work;
            m_entries.push(format!(
                "{{\"m\":{},\"dp_bits\":{},\"mean_wall_rounds\":{:.3},\"mean_total_work\":{:.2},\"theory_total_work\":{:.2},\"work_over_m1\":{:.4},\"speedup_vs_m1\":{:.4}}}",
                m_procs, cfg.p3_sparse_dp_bits, mean_wall, mean_work, theory_work, mean_work / work_m1, wall_m1 / mean_wall
            ));
        }
        p3_sparse_rows_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"order\":{},\"birthday_sqrt_pi_n_4\":{:.3},\"m_runs\":[{}]}}",
            c_idx,
            curve.bits,
            curve.order,
            w_birthday,
            m_entries.join(",")
        ));
    }
    let sp_nc = cfg.p3_sparse_curve_indices.len() as f64;

    // Panel 3c: Golden-Collision vs Any-Collision Contrast
    let golden_rows = run_golden_vs_any_contrast(
        &cfg.p3_golden_domain_bits,
        cfg.p3_golden_trials_per_bit,
        cfg.stream_p3_golden_contrast,
    );
    let xs_gold_b: Vec<f64> = golden_rows.iter().map(|r| r.bits as f64).collect();
    let ys_any_steps: Vec<f64> = golden_rows.iter().map(|r| r.any_mean_steps.log2()).collect();
    let ys_gold_steps: Vec<f64> = golden_rows
        .iter()
        .map(|r| r.golden_mean_steps.log2())
        .collect();
    let ols_any_collision = ols_fit(&xs_gold_b, &ys_any_steps);
    let ols_golden_collision = ols_fit(&xs_gold_b, &ys_gold_steps);
    let p3_wall_ms = t_p3.elapsed().as_secs_f64() * 1000.0;
    let total_wall_ms = t_total.elapsed().as_secs_f64() * 1000.0;

    let golden_rows_json: Vec<String> = golden_rows
        .iter()
        .map(|r| {
            format!(
                "{{\"bits\":{},\"domain_n\":{},\"dp_table_w\":{},\"trials\":{},\"any_verified\":{},\"golden_verified\":{},\"any_mean_steps\":{:.3},\"golden_mean_steps\":{:.3},\"golden_over_any_ratio\":{:.3},\"golden_mean_versions\":{:.3}}}",
                r.bits,
                r.domain_n,
                r.dp_table_w,
                r.trials,
                r.any_verified,
                r.golden_verified,
                r.any_mean_steps,
                r.golden_mean_steps,
                r.golden_over_any_ratio,
                r.golden_mean_versions
            )
        })
        .collect();

    let p3_m_summary_json: Vec<String> = m_list
        .iter()
        .enumerate()
        .map(|(mi, &m)| {
            format!(
                "{{\"m\":{},\"mean_speedup_all16\":{:.4},\"mean_speedup_24_26b\":{:.4},\"mean_work_over_m1_all16\":{:.4},\"mean_work_over_m1_24_26b\":{:.4},\"mean_work_over_birthday_all16\":{:.4},\"ols_work_vs_log2n\":{},\"sparse_mean_work_over_m1\":{:.4},\"sparse_mean_speedup\":{:.4},\"sparse_obs_over_theory_work\":{:.4}}}",
                m,
                speedup_vs_m1_sum[mi] / p2_nc,
                hi_speedup_vs_m1_sum[mi] / (hi_count as f64),
                work_over_m1_sum[mi] / p2_nc,
                hi_work_over_m1_sum[mi] / (hi_count as f64),
                work_over_birthday_sum[mi] / p2_nc,
                fmt_ols(&ols_p3_work_vs_n[mi]),
                sparse_work_over_m1_sum[mi] / sp_nc,
                sparse_speedup_sum[mi] / sp_nc,
                sparse_obs_work_sum[mi] / sparse_theory_work_sum[mi]
            )
        })
        .collect();

    // Emit structured JSON output
    let json = format!(
        "{{\n\
  \"study_id\": \"{}\",\n\
  \"master_seed\": {},\n\
  \"walk_branches_r\": {},\n\
  \"total_wall_ms\": {:.3},\n\
  \"panel1_summary\": {{\n\
    \"total_curves\": {},\n\
    \"total_starts\": {},\n\
    \"oracle_verified\": {},\n\
    \"floyd_verified\": {},\n\
    \"brent_verified\": {},\n\
    \"nivasch_k1_verified\": {},\n\
    \"nivasch_k4_verified\": {},\n\
    \"nivasch_k16_verified\": {},\n\
    \"dp_single_verified\": {},\n\
    \"dp_same_cycle_count\": {},\n\
    \"total_escape_steps\": {},\n\
    \"wall_ms\": {:.3},\n\
    \"ratio_over_rho\": {{\n\
      \"oracle\": 1.0000,\n\
      \"floyd\": {:.6},\n\
      \"brent\": {:.6},\n\
      \"nivasch_k1\": {:.6},\n\
      \"nivasch_k4\": {:.6},\n\
      \"nivasch_k16\": {:.6},\n\
      \"dp_single_all\": {:.6},\n\
      \"dp_single_same_cycle\": {:.6}\n\
    }},\n\
    \"ratio_over_sqrt_meff\": {{\n\
      \"oracle\": {:.6},\n\
      \"floyd\": {:.6},\n\
      \"brent\": {:.6},\n\
      \"nivasch_k1\": {:.6},\n\
      \"nivasch_k4\": {:.6},\n\
      \"nivasch_k16\": {:.6},\n\
      \"dp_single\": {:.6}\n\
    }},\n\
    \"mean_peak_entries\": {{\n\
      \"nivasch_k1\": {:.4},\n\
      \"nivasch_k1_mean_ln_rho\": {:.4},\n\
      \"nivasch_k4\": {:.4},\n\
      \"nivasch_k16\": {:.4},\n\
      \"dp_single\": {:.4}\n\
    }}\n\
  }},\n\
  \"panel1_rows\": [{}],\n\
  \"panel2_summary\": {{\n\
    \"total_curves\": {},\n\
    \"targets_per_curve\": {},\n\
    \"total_solves\": {},\n\
    \"total_verified\": {},\n\
    \"wall_ms\": {:.3},\n\
    \"curves_floyd_gt_brent\": {},\n\
    \"curves_brent_gt_nivasch_k1\": {},\n\
    \"curves_nivasch_k1_gt_nivasch_k8\": {},\n\
    \"curves_nivasch_k1_gt_dp\": {},\n\
    \"curves_full_hierarchy\": {},\n\
    \"mean_ratio_over_sqrt_meff\": {{\n\
      \"floyd\": {:.6},\n\
      \"brent\": {:.6},\n\
      \"nivasch_k1\": {:.6},\n\
      \"nivasch_k8\": {:.6},\n\
      \"dp_vow_m1\": {:.6}\n\
    }},\n\
    \"floyd_over_dp_ratio\": {:.6},\n\
    \"floyd_over_nivasch_k8_ratio\": {:.6},\n\
    \"max_peak_bytes\": {{\n\
      \"floyd\": {},\n\
      \"brent\": {},\n\
      \"nivasch_k1\": {},\n\
      \"nivasch_k8\": {},\n\
      \"dp_vow_m1\": {}\n\
    }},\n\
    \"ols_steps\": {{\n\
      \"floyd\": {},\n\
      \"brent\": {},\n\
      \"nivasch_k1\": {},\n\
      \"nivasch_k8\": {},\n\
      \"dp_vow_m1\": {}\n\
    }},\n\
    \"ols_ops30\": {{\n\
      \"floyd\": {},\n\
      \"brent\": {},\n\
      \"nivasch_k1\": {},\n\
      \"nivasch_k8\": {},\n\
      \"dp_vow_m1\": {}\n\
    }}\n\
  }},\n\
  \"panel2_rows\": [{}],\n\
  \"panel3_summary\": {{\n\
    \"total_curves\": {},\n\
    \"tuned_solves\": {},\n\
    \"tuned_verified\": {},\n\
    \"sparse_solves\": {},\n\
    \"sparse_verified\": {},\n\
    \"total_vow_solves\": {},\n\
    \"total_vow_verified\": {},\n\
    \"wall_ms\": {:.3},\n\
    \"ols_latency_vs_log2m_all16\": {},\n\
    \"ols_latency_vs_log2m_24_26b\": {},\n\
    \"by_m\": [{}],\n\
    \"golden_contrast\": {{\n\
      \"total_trials\": {},\n\
      \"any_verified\": {},\n\
      \"golden_verified\": {},\n\
      \"ols_any_collision\": {},\n\
      \"ols_golden_collision\": {},\n\
      \"max_bits_golden_over_any\": {:.4}\n\
    }}\n\
  }},\n\
  \"panel3_tuned_rows\": [{}],\n\
  \"panel3_sparse_rows\": [{}],\n\
  \"panel3_golden_rows\": [{}]\n\
}}\n",
        cfg.study_id,
        cfg.master_seed,
        cfg.walk_branches_r,
        total_wall_ms,
        p1_curves.len(),
        p1_total_starts,
        p1_oracle_verified,
        p1_floyd_verified,
        p1_brent_verified,
        p1_niv1_verified,
        p1_niv4_verified,
        p1_niv16_verified,
        p1_dp_verified,
        p1_dp_same_cycle,
        p1_total_escapes,
        p1_wall_ms,
        sum_floyd / sum_rho,
        sum_brent / sum_rho,
        sum_niv1 / sum_rho,
        sum_niv4 / sum_rho,
        sum_niv16 / sum_rho,
        sum_dp_all / sum_rho,
        sum_dp_same_steps / sum_dp_same_rho.max(1.0),
        sum_rho_over_sqrtm / p1_nf,
        sum_floyd_over_sqrtm / p1_nf,
        sum_brent_over_sqrtm / p1_nf,
        sum_niv1_over_sqrtm / p1_nf,
        sum_niv4_over_sqrtm / p1_nf,
        sum_niv16_over_sqrtm / p1_nf,
        sum_dp_over_sqrtm / p1_nf,
        sum_niv1_peak_stack / p1_nf,
        sum_niv1_ln_rho / p1_nf,
        sum_niv4_peak_stack / p1_nf,
        sum_niv16_peak_stack / p1_nf,
        sum_dp_peak_entries / p1_nf,
        p1_curve_rows_json.join(","),
        p2_curves.len(),
        cfg.p2_targets_per_curve,
        p2_total_solves,
        p2_total_verified,
        p2_wall_ms,
        p2_hierarchy_strict_floyd_gt_brent,
        p2_hierarchy_strict_brent_gt_n1,
        p2_hierarchy_strict_n1_gt_n8,
        p2_hierarchy_strict_n1_gt_dp,
        p2_hierarchy_full_order,
        p2_ratio_floyd_sqrtm / p2_nc,
        p2_ratio_brent_sqrtm / p2_nc,
        p2_ratio_niv1_sqrtm / p2_nc,
        p2_ratio_niv8_sqrtm / p2_nc,
        p2_ratio_dp_sqrtm / p2_nc,
        (p2_ratio_floyd_sqrtm / p2_nc) / (p2_ratio_dp_sqrtm / p2_nc),
        (p2_ratio_floyd_sqrtm / p2_nc) / (p2_ratio_niv8_sqrtm / p2_nc),
        p2_max_bytes_floyd,
        p2_max_bytes_brent,
        p2_max_bytes_niv1,
        p2_max_bytes_niv8,
        p2_max_bytes_dp,
        fmt_ols(&ols_p2_steps_floyd),
        fmt_ols(&ols_p2_steps_brent),
        fmt_ols(&ols_p2_steps_niv1),
        fmt_ols(&ols_p2_steps_niv8),
        fmt_ols(&ols_p2_steps_dp),
        fmt_ols(&ols_p2_ops30_floyd),
        fmt_ols(&ols_p2_ops30_brent),
        fmt_ols(&ols_p2_ops30_niv1),
        fmt_ols(&ols_p2_ops30_niv8),
        fmt_ols(&ols_p2_ops30_dp),
        p2_rows_json.join(","),
        p2_curves.len(),
        p3_tuned_solves,
        p3_tuned_verified,
        p3_sparse_solves,
        p3_sparse_verified,
        p3_tuned_solves + p3_sparse_solves,
        p3_tuned_verified + p3_sparse_verified,
        p3_wall_ms,
        fmt_ols(&ols_p3_latency_vs_m_all),
        fmt_ols(&ols_p3_latency_vs_m_hi),
        p3_m_summary_json.join(","),
        golden_rows.iter().map(|r| r.trials).sum::<usize>(),
        golden_rows.iter().map(|r| r.any_verified).sum::<usize>(),
        golden_rows.iter().map(|r| r.golden_verified).sum::<usize>(),
        fmt_ols(&ols_any_collision),
        fmt_ols(&ols_golden_collision),
        golden_rows.last().map_or(0.0, |r| r.golden_over_any_ratio),
        p3_tuned_rows_json.join(","),
        p3_sparse_rows_json.join(","),
        golden_rows_json.join(",")
    );

    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(&out_path, &json).expect("failed to write results.json");

    eprintln!(
        "Wave 66A complete in {:.3}s | P1: {}/{} | P2: {}/{} | P3: {}/{} + {} golden trials",
        total_wall_ms / 1000.0,
        p1_oracle_verified,
        p1_total_starts,
        p2_total_verified,
        p2_total_solves,
        p3_tuned_verified + p3_sparse_verified,
        p3_tuned_solves + p3_sparse_solves,
        golden_rows.iter().map(|r| r.trials).sum::<usize>()
    );
}
