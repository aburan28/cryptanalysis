#![forbid(unsafe_code)]

use prime_time_space_ec::{
    build_dp_table, ceil_root_u64, eval_compact_advice_sketch, gen_prime_order_curve,
    gen_smooth_cyclic_curve, ols_fit, solve_bsgs_variable, solve_dp_online,
    solve_pohlig_hellman_tiny_bsgs, solve_pollard_rho_neg_w16, Curve, OlsFit, SplitMix64,
    POLLARD_RHO_NEG_W16_RAM_BYTES,
};
use std::collections::HashSet;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

struct SeedsConfig {
    panel1a_curves: u64,
    panel1a_targets: u64,
    panel1b_curves: u64,
    panel1b_tables: u64,
    panel1b_targets: u64,
    panel2_smooth_curves: u64,
    panel2_smooth_targets: u64,
    panel3_cold_curves: u64,
    panel3a_targets: u64,
    panel3a_rho_walks: u64,
    panel3a_dp_tables: u64,
    panel3b_train: u64,
    panel3b_test: u64,
    panel1a_curve_bits: Vec<u32>,
    panel1a_targets_per_curve: usize,
    panel1b_curve_bits: Vec<u32>,
    panel1b_targets_per_curve: usize,
    panel2_smooth_bits: Vec<u32>,
    panel2_q_max_bound: u64,
    panel3_curve_bits: Vec<u32>,
    panel3a_targets_per_curve: usize,
    panel3b_train_points: usize,
    panel3b_test_targets: usize,
}

fn extract_u64(json: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let after = &json[pos + needle.len()..];
    let colon = after.find(':').expect("colon");
    let rest = after[colon + 1..].trim_start();
    let end = rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len());
    rest[..end].parse::<u64>().expect("parse u64")
}

fn extract_u32_array(json: &str, key: &str) -> Vec<u32> {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let after = &json[pos + needle.len()..];
    let lb = after.find('[').expect("[");
    let rb = after[lb..].find(']').expect("]");
    let inner = &after[lb + 1..lb + rb];
    inner
        .split(',')
        .filter_map(|s| {
            let t = s.trim();
            if t.is_empty() {
                None
            } else {
                Some(t.parse::<u32>().expect("parse u32"))
            }
        })
        .collect()
}

fn load_seeds(path: &str) -> SeedsConfig {
    let text = fs::read_to_string(path).expect("read SEEDS.json");
    SeedsConfig {
        panel1a_curves: extract_u64(&text, "panel1a_curves"),
        panel1a_targets: extract_u64(&text, "panel1a_targets"),
        panel1b_curves: extract_u64(&text, "panel1b_curves"),
        panel1b_tables: extract_u64(&text, "panel1b_tables"),
        panel1b_targets: extract_u64(&text, "panel1b_targets"),
        panel2_smooth_curves: extract_u64(&text, "panel2_smooth_curves"),
        panel2_smooth_targets: extract_u64(&text, "panel2_smooth_targets"),
        panel3_cold_curves: extract_u64(&text, "panel3_cold_curves"),
        panel3a_targets: extract_u64(&text, "panel3a_targets"),
        panel3a_rho_walks: extract_u64(&text, "panel3a_rho_walks"),
        panel3a_dp_tables: extract_u64(&text, "panel3a_dp_tables"),
        panel3b_train: extract_u64(&text, "panel3b_train"),
        panel3b_test: extract_u64(&text, "panel3b_test"),
        panel1a_curve_bits: extract_u32_array(&text, "panel1a_curve_bits"),
        panel1a_targets_per_curve: extract_u64(&text, "targets_per_curve") as usize,
        panel1b_curve_bits: extract_u32_array(&text, "panel1b_curve_bits"),
        panel1b_targets_per_curve: {
            let p1b_pos = text.find("\"panel1b_params\"").expect("panel1b_params");
            extract_u64(&text[p1b_pos..], "targets_per_curve") as usize
        },
        panel2_smooth_bits: extract_u32_array(&text, "panel2_smooth_bits"),
        panel2_q_max_bound: extract_u64(&text, "q_max_bound"),
        panel3_curve_bits: extract_u32_array(&text, "panel3_curve_bits"),
        panel3a_targets_per_curve: {
            let p3a_pos = text.find("\"panel3a_params\"").expect("panel3a_params");
            extract_u64(&text[p3a_pos..], "targets_per_curve") as usize
        },
        panel3b_train_points: extract_u64(&text, "train_points_per_curve") as usize,
        panel3b_test_targets: extract_u64(&text, "test_targets_per_curve") as usize,
    }
}

fn fmt_ols(f: &OlsFit) -> String {
    format!(
        "{{\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"ci_lo\":{:.6},\"ci_hi\":{:.6},\"n\":{}}}",
        f.slope, f.intercept, f.r2, f.ci_lo, f.ci_hi, f.n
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
                seeds_path = args[i + 1].clone();
                i += 2;
            }
            "--out" => {
                out_path = args[i + 1].clone();
                i += 2;
            }
            other => panic!("unknown arg: {other}"),
        }
    }
    assert!(!seeds_path.is_empty(), "--seeds required");
    assert!(!out_path.is_empty(), "--out required");

    let t_total = Instant::now();
    let cfg = load_seeds(&seeds_path);

    // =========================================================================
    // PANEL 1A: Exact Variable-Space BSGS AM-GM U-Curve (24 curves, 12..18b)
    // =========================================================================
    let t_p1a = Instant::now();
    let mut rng_p1a_c = SplitMix64::new(cfg.panel1a_curves);
    let mut rng_p1a_t = SplitMix64::new(cfg.panel1a_targets);
    let p1a_exps: [(&str, u32, u32); 5] = [
        ("N^(1/6)", 1, 6),
        ("N^(1/4)", 1, 4),
        ("N^(1/3)", 1, 3),
        ("N^(1/2)", 1, 2),
        ("N^(2/3)", 2, 3),
    ];

    let mut p1a_cells_total = 0usize;
    let mut p1a_cells_verified = 0usize;
    let mut p1a_solves_total = 0usize;
    let mut p1a_solves_verified = 0usize;
    let mut p1a_bound_violations = 0usize;
    let mut p1a_ts_over_n_sum = 0.0f64;
    let mut p1a_unique_min_sqrt = 0usize;
    let mut p1a_rows_json = Vec::new();
    let mut p1a_curve_log2n = Vec::new();
    let mut p1a_sched_log2w: [Vec<f64>; 5] = Default::default();
    let mut p1a_sched_norm_w: [Vec<f64>; 5] = Default::default();

    for (c_idx, &bits) in cfg.panel1a_curve_bits.iter().enumerate() {
        let curve = gen_prime_order_curve(bits, &mut rng_p1a_c);
        let targets: Vec<u64> = (0..cfg.panel1a_targets_per_curve)
            .map(|_| rng_p1a_t.gen_nonzero(curve.order))
            .collect();
        let target_pts: Vec<_> = targets
            .iter()
            .map(|&k| curve.mul(k, curve.generator))
            .collect();

        let sqrt_n = (curve.order as f64).sqrt();
        let log2_n = (curve.order as f64).log2();
        p1a_curve_log2n.push(log2_n);

        let mut sched_mean_w = [0.0f64; 5];
        let mut sched_entries = Vec::new();

        for (s_idx, &(label, num, den)) in p1a_exps.iter().enumerate() {
            let s_val = ceil_root_u64(curve.order, num, den);
            let bound = curve.order.div_ceil(s_val);
            let mut cell_ok = true;
            let mut sum_t = 0.0f64;
            let mut sum_w = 0.0f64;
            let mut max_t = 0u64;
            let mut sum_ts_n = 0.0f64;

            for (&k, &q) in targets.iter().zip(target_pts.iter()) {
                let res = solve_bsgs_variable(&curve, q, s_val);
                p1a_solves_total += 1;
                if res.verified && res.k_rec == k {
                    p1a_solves_verified += 1;
                } else {
                    cell_ok = false;
                }
                if res.online_steps > bound {
                    p1a_bound_violations += 1;
                }
                sum_t += res.online_steps as f64;
                sum_w += res.total_work as f64;
                max_t = max_t.max(res.online_steps);
                sum_ts_n += (res.online_steps as f64) * (s_val as f64) / (curve.order as f64);
            }
            p1a_cells_total += 1;
            if cell_ok {
                p1a_cells_verified += 1;
            }
            let nf = targets.len() as f64;
            let mean_t = sum_t / nf;
            let mean_w = sum_w / nf;
            let mean_ts_n = sum_ts_n / nf;
            p1a_ts_over_n_sum += mean_ts_n;
            sched_mean_w[s_idx] = mean_w;
            p1a_sched_log2w[s_idx].push(mean_w.log2());
            p1a_sched_norm_w[s_idx].push(mean_w / sqrt_n);
            sched_entries.push(format!(
                "{{\"schedule\":\"{label}\",\"s\":{s_val},\"bound\":{bound},\"mean_t_online\":{mean_t:.3},\"max_t_online\":{max_t},\"mean_w_tot\":{mean_w:.3},\"w_over_sqrt_n\":{:.5},\"mean_ts_over_n\":{mean_ts_n:.5}}}",
                mean_w / sqrt_n
            ));
        }

        // Strict unique global minimum at index 3 (S = ceil(sqrt(N)))
        let w_sqrt = sched_mean_w[3];
        let is_unique_min = [0, 1, 2, 4].iter().all(|&j| w_sqrt < sched_mean_w[j]);
        if is_unique_min {
            p1a_unique_min_sqrt += 1;
        }
        p1a_rows_json.push(format!(
            "{{\"idx\":{c_idx},\"bits\":{bits},\"p\":{},\"order\":{},\"unique_min_at_sqrt\":{is_unique_min},\"schedules\":[{}]}}",
            curve.p,
            curve.order,
            sched_entries.join(",")
        ));
    }
    let p1a_mean_ts_over_n = p1a_ts_over_n_sum / (p1a_cells_total as f64);
    let p1a_ols: Vec<OlsFit> = (0..5)
        .map(|j| ols_fit(&p1a_curve_log2n, &p1a_sched_log2w[j]))
        .collect();
    let p1a_mean_norm_w: Vec<f64> = (0..5)
        .map(|j| p1a_sched_norm_w[j].iter().sum::<f64>() / p1a_sched_norm_w[j].len() as f64)
        .collect();
    let p1a_wall_ms = t_p1a.elapsed().as_secs_f64() * 1000.0;

    // =========================================================================
    // PANEL 1B: Amortized Multi-Target (K = 32) DP Precomputed Table (16 curves, 12..15b)
    // =========================================================================
    let t_p1b = Instant::now();
    let mut rng_p1b_c = SplitMix64::new(cfg.panel1b_curves);
    let mut rng_p1b_tbl = SplitMix64::new(cfg.panel1b_tables);
    let mut rng_p1b_t = SplitMix64::new(cfg.panel1b_targets);

    let mut p1b_n14_verified = 0usize;
    let mut p1b_n13_verified = 0usize;
    let mut p1b_total_per_s = 0usize;
    let mut p1b_n14_online_sum = 0.0f64;
    let mut p1b_n13_online_sum = 0.0f64;
    let mut p1b_n14_cgk_sum = 0.0f64;
    let mut p1b_n13_cgk_sum = 0.0f64;
    let mut p1b_n14_cgk_min = f64::INFINITY;
    let mut p1b_n13_cgk_min = f64::INFINITY;
    let mut p1b_n14_single_ge_sqrt = 0usize;
    let mut p1b_n13_single_ge_sqrt = 0usize;
    let mut p1b_n13_faster_online_curves = 0usize;
    let mut p1b_n14_hit_rate_sum = 0.0f64;
    let mut p1b_n13_hit_rate_sum = 0.0f64;
    let mut p1b_rows_json = Vec::new();

    for (c_idx, &bits) in cfg.panel1b_curve_bits.iter().enumerate() {
        let curve = gen_prime_order_curve(bits, &mut rng_p1b_c);
        let k_targets = cfg.panel1b_targets_per_curve;
        let targets: Vec<u64> = (0..k_targets)
            .map(|_| rng_p1b_t.gen_nonzero(curve.order))
            .collect();
        let target_pts: Vec<_> = targets
            .iter()
            .map(|&k| curve.mul(k, curve.generator))
            .collect();
        let sqrt_n = (curve.order as f64).sqrt();

        let s14 = ceil_root_u64(curve.order, 1, 4);
        let s13 = ceil_root_u64(curve.order, 1, 3);
        let tbl14 = build_dp_table(&curve, s14, &mut rng_p1b_tbl);
        let tbl13 = build_dp_table(&curve, s13, &mut rng_p1b_tbl);

        let mut on14_sum = 0.0f64;
        let mut on13_sum = 0.0f64;
        let mut hits14 = 0usize;
        let mut hits13 = 0usize;

        for (&k, &q) in targets.iter().zip(target_pts.iter()) {
            p1b_total_per_s += 1;
            let r14 = solve_dp_online(&tbl14, q, &mut rng_p1b_t);
            if r14.verified && r14.k_rec == k {
                p1b_n14_verified += 1;
            }
            if r14.hit_table {
                hits14 += 1;
            }
            on14_sum += r14.online_steps as f64;

            let r13 = solve_dp_online(&tbl13, q, &mut rng_p1b_t);
            if r13.verified && r13.k_rec == k {
                p1b_n13_verified += 1;
            }
            if r13.hit_table {
                hits13 += 1;
            }
            on13_sum += r13.online_steps as f64;
        }

        let mean_on14 = on14_sum / (k_targets as f64);
        let mean_on13 = on13_sum / (k_targets as f64);
        let single14 = tbl14.prep_steps as f64 + mean_on14;
        let single13 = tbl13.prep_steps as f64 + mean_on13;
        let amort14 = tbl14.prep_steps as f64 / (k_targets as f64) + mean_on14;
        let amort13 = tbl13.prep_steps as f64 / (k_targets as f64) + mean_on13;
        let cgk14 = (tbl14.dp_map.len() as f64) * mean_on14 * mean_on14 / (curve.order as f64);
        let cgk13 = (tbl13.dp_map.len() as f64) * mean_on13 * mean_on13 / (curve.order as f64);

        if single14 >= sqrt_n {
            p1b_n14_single_ge_sqrt += 1;
        }
        if single13 >= sqrt_n {
            p1b_n13_single_ge_sqrt += 1;
        }
        if mean_on13 < mean_on14 {
            p1b_n13_faster_online_curves += 1;
        }
        p1b_n14_online_sum += mean_on14;
        p1b_n13_online_sum += mean_on13;
        p1b_n14_cgk_sum += cgk14;
        p1b_n13_cgk_sum += cgk13;
        p1b_n14_cgk_min = p1b_n14_cgk_min.min(cgk14);
        p1b_n13_cgk_min = p1b_n13_cgk_min.min(cgk13);
        p1b_n14_hit_rate_sum += hits14 as f64 / k_targets as f64;
        p1b_n13_hit_rate_sum += hits13 as f64 / k_targets as f64;

        p1b_rows_json.push(format!(
            "{{\"idx\":{c_idx},\"bits\":{bits},\"order\":{},\"s_n14\":{},\"prep_n14\":{},\"mean_online_n14\":{mean_on14:.3},\"amort_n14\":{amort14:.3},\"single_over_sqrt_n14\":{:.4},\"cgk_n14\":{cgk14:.4},\"s_n13\":{},\"prep_n13\":{},\"mean_online_n13\":{mean_on13:.3},\"amort_n13\":{amort13:.3},\"single_over_sqrt_n13\":{:.4},\"cgk_n13\":{cgk13:.4}}}",
            curve.order,
            tbl14.dp_map.len(),
            tbl14.prep_steps,
            single14 / sqrt_n,
            tbl13.dp_map.len(),
            tbl13.prep_steps,
            single13 / sqrt_n,
        ));
    }
    let p1b_nc = cfg.panel1b_curve_bits.len() as f64;
    let p1b_mean_online_n14 = p1b_n14_online_sum / p1b_nc;
    let p1b_mean_online_n13 = p1b_n13_online_sum / p1b_nc;
    let p1b_online_speedup = p1b_mean_online_n14 / p1b_mean_online_n13;
    let p1b_wall_ms = t_p1b.elapsed().as_secs_f64() * 1000.0;

    // =========================================================================
    // PANEL 2: Positive Control B — Smooth-Subgroup Space Compression (24 curves, 12..20b)
    // =========================================================================
    let t_p2 = Instant::now();
    let mut rng_p2_c = SplitMix64::new(cfg.panel2_smooth_curves);
    let mut rng_p2_t = SplitMix64::new(cfg.panel2_smooth_targets);
    let mut used_smooth_p = HashSet::new();

    let mut p2_verified = 0usize;
    let mut p2_max_q = 0u64;
    let mut p2_max_table = 0u64;
    let mut p2_log2n = Vec::new();
    let mut p2_log2ops = Vec::new();
    let mut p2_rows_json = Vec::new();

    for (c_idx, &bits) in cfg.panel2_smooth_bits.iter().enumerate() {
        let (curve, factors) =
            gen_smooth_cyclic_curve(bits, cfg.panel2_q_max_bound, &mut rng_p2_c, &mut used_smooth_p);
        let k = rng_p2_t.gen_nonzero(curve.order);
        let q = curve.mul(k, curve.generator);
        let res = solve_pohlig_hellman_tiny_bsgs(&curve, q, &factors);
        if res.verified && res.k_rec == k {
            p2_verified += 1;
        }
        p2_max_q = p2_max_q.max(res.max_prime_factor);
        p2_max_table = p2_max_table.max(res.peak_table_entries);
        p2_log2n.push((curve.order as f64).log2());
        p2_log2ops.push((res.total_group_ops as f64).log2());
        p2_rows_json.push(format!(
            "{{\"idx\":{c_idx},\"bits\":{bits},\"p\":{},\"order\":{},\"q_max\":{},\"peak_table_entries\":{},\"peak_ram_bytes\":{},\"total_group_ops\":{},\"ops30\":{},\"verified\":{}}}",
            curve.p,
            curve.order,
            res.max_prime_factor,
            res.peak_table_entries,
            res.peak_ram_bytes,
            res.total_group_ops,
            res.ops30,
            res.verified
        ));
    }
    let p2_ols = ols_fit(&p2_log2n, &p2_log2ops);
    let p2_wall_ms = t_p2.elapsed().as_secs_f64() * 1000.0;

    // =========================================================================
    // PANEL 3A & PANEL 4: Cold Prime-Order Single-Target Wall Across 6 Regimes (28 curves, 12..18b)
    // =========================================================================
    let t_p3a = Instant::now();
    let mut rng_p3_c = SplitMix64::new(cfg.panel3_cold_curves);
    let mut rng_p3a_t = SplitMix64::new(cfg.panel3a_targets);
    let mut rng_p3a_rho = SplitMix64::new(cfg.panel3a_rho_walks);
    let mut rng_p3a_dp = SplitMix64::new(cfg.panel3a_dp_tables);

    let cold_curves: Vec<(u32, Curve)> = cfg
        .panel3_curve_bits
        .iter()
        .map(|&bits| (bits, gen_prime_order_curve(bits, &mut rng_p3_c)))
        .collect();

    let mut p3a_log2n = Vec::new();
    let mut rho_log2w = Vec::new();
    let mut b14_log2w = Vec::new();
    let mut b13_log2w = Vec::new();
    let mut b12_log2w = Vec::new();
    let mut b23_log2w = Vec::new();
    let mut dp13_log2w = Vec::new();

    let mut b12_log2ram = Vec::new();
    let mut b13_log2ram = Vec::new();
    let mut dp13_log2ram = Vec::new();

    let mut ver_counts = [0usize; 6];
    let mut total_solves_per_regime = 0usize;
    let mut rho_beats_b14 = 0usize;
    let mut rho_beats_b13 = 0usize;
    let mut rho_beats_b23 = 0usize;
    let mut rho_beats_dp13 = 0usize;
    let mut sub_rho_curves = 0usize;

    let mut wall_ms_regimes = [0.0f64; 6];
    let mut ops30_sum_regimes = [0.0f64; 6];
    let mut p3a_rows_json = Vec::new();

    let mut sum_18b_w = [0.0f64; 6];
    let mut sum_18b_ram = [0.0f64; 6];
    let mut count_18b = 0usize;

    for (c_idx, &(bits, curve)) in cold_curves.iter().enumerate() {
        let targets: Vec<u64> = (0..cfg.panel3a_targets_per_curve)
            .map(|_| rng_p3a_t.gen_nonzero(curve.order))
            .collect();
        let target_pts: Vec<_> = targets
            .iter()
            .map(|&k| curve.mul(k, curve.generator))
            .collect();

        let s14 = ceil_root_u64(curve.order, 1, 4);
        let s13 = ceil_root_u64(curve.order, 1, 3);
        let s12 = ceil_root_u64(curve.order, 1, 2);
        let s23 = ceil_root_u64(curve.order, 2, 3);
        let nf = targets.len() as f64;
        let sqrt_n = (curve.order as f64).sqrt();

        let mut w_sums = [0.0f64; 6];
        let mut ram_vals = [0u64; 6];

        for (&k, &q) in targets.iter().zip(target_pts.iter()) {
            total_solves_per_regime += 1;

            // 0: O(1)-RAM W=16 negation Pollard rho
            let t0 = Instant::now();
            let r_rho = solve_pollard_rho_neg_w16(&curve, q, &mut rng_p3a_rho);
            wall_ms_regimes[0] += t0.elapsed().as_secs_f64() * 1000.0;
            if r_rho.verified && r_rho.k_rec == k {
                ver_counts[0] += 1;
            }
            w_sums[0] += r_rho.steps as f64;
            ram_vals[0] = r_rho.peak_ram_bytes;
            ops30_sum_regimes[0] += r_rho.ops30 as f64;

            // 1: S = N^(1/4) BSGS
            let t1 = Instant::now();
            let r_b14 = solve_bsgs_variable(&curve, q, s14);
            wall_ms_regimes[1] += t1.elapsed().as_secs_f64() * 1000.0;
            if r_b14.verified && r_b14.k_rec == k {
                ver_counts[1] += 1;
            }
            w_sums[1] += r_b14.total_work as f64;
            ram_vals[1] = r_b14.peak_ram_bytes;
            ops30_sum_regimes[1] += r_b14.ops30 as f64;

            // 2: S = N^(1/3) BSGS
            let t2 = Instant::now();
            let r_b13 = solve_bsgs_variable(&curve, q, s13);
            wall_ms_regimes[2] += t2.elapsed().as_secs_f64() * 1000.0;
            if r_b13.verified && r_b13.k_rec == k {
                ver_counts[2] += 1;
            }
            w_sums[2] += r_b13.total_work as f64;
            ram_vals[2] = r_b13.peak_ram_bytes;
            ops30_sum_regimes[2] += r_b13.ops30 as f64;

            // 3: S = N^(1/2) BSGS
            let t3 = Instant::now();
            let r_b12 = solve_bsgs_variable(&curve, q, s12);
            wall_ms_regimes[3] += t3.elapsed().as_secs_f64() * 1000.0;
            if r_b12.verified && r_b12.k_rec == k {
                ver_counts[3] += 1;
            }
            w_sums[3] += r_b12.total_work as f64;
            ram_vals[3] = r_b12.peak_ram_bytes;
            ops30_sum_regimes[3] += r_b12.ops30 as f64;

            // 4: S = N^(2/3) BSGS
            let t4 = Instant::now();
            let r_b23 = solve_bsgs_variable(&curve, q, s23);
            wall_ms_regimes[4] += t4.elapsed().as_secs_f64() * 1000.0;
            if r_b23.verified && r_b23.k_rec == k {
                ver_counts[4] += 1;
            }
            w_sums[4] += r_b23.total_work as f64;
            ram_vals[4] = r_b23.peak_ram_bytes;
            ops30_sum_regimes[4] += r_b23.ops30 as f64;

            // 5: S = N^(1/3) single-target (K = 1) DP precomputation
            let t5 = Instant::now();
            let tbl = build_dp_table(&curve, s13, &mut rng_p3a_dp);
            let r_dp = solve_dp_online(&tbl, q, &mut rng_p3a_dp);
            wall_ms_regimes[5] += t5.elapsed().as_secs_f64() * 1000.0;
            if r_dp.verified && r_dp.k_rec == k {
                ver_counts[5] += 1;
            }
            w_sums[5] += (tbl.prep_steps + r_dp.online_steps) as f64;
            ram_vals[5] = tbl.peak_ram_bytes;
            ops30_sum_regimes[5] += (tbl.prep_ops30 + r_dp.online_ops30) as f64;
        }

        let mean_w: [f64; 6] = [
            w_sums[0] / nf,
            w_sums[1] / nf,
            w_sums[2] / nf,
            w_sums[3] / nf,
            w_sums[4] / nf,
            w_sums[5] / nf,
        ];

        if mean_w[0] < mean_w[1] {
            rho_beats_b14 += 1;
        }
        if mean_w[0] < mean_w[2] {
            rho_beats_b13 += 1;
        }
        if mean_w[0] < mean_w[4] {
            rho_beats_b23 += 1;
        }
        if mean_w[0] < mean_w[5] {
            rho_beats_dp13 += 1;
        }
        // Check if any regime achieves sub-rho work < 0.5 * sqrt(N)
        if mean_w.iter().any(|&w| w < 0.5 * sqrt_n) {
            sub_rho_curves += 1;
        }

        p3a_log2n.push((curve.order as f64).log2());
        rho_log2w.push(mean_w[0].log2());
        b14_log2w.push(mean_w[1].log2());
        b13_log2w.push(mean_w[2].log2());
        b12_log2w.push(mean_w[3].log2());
        b23_log2w.push(mean_w[4].log2());
        dp13_log2w.push(mean_w[5].log2());

        b12_log2ram.push((ram_vals[3] as f64).log2());
        b13_log2ram.push((ram_vals[2] as f64).log2());
        dp13_log2ram.push((ram_vals[5] as f64).log2());

        if bits == 18 {
            count_18b += 1;
            for j in 0..6 {
                sum_18b_w[j] += mean_w[j];
                sum_18b_ram[j] += ram_vals[j] as f64;
            }
        }

        p3a_rows_json.push(format!(
            "{{\"idx\":{c_idx},\"bits\":{bits},\"p\":{},\"order\":{},\"rho_w\":{:.3},\"bsgs_n14_w\":{:.3},\"bsgs_n13_w\":{:.3},\"bsgs_n12_w\":{:.3},\"bsgs_n23_w\":{:.3},\"dp_n13_k1_w\":{:.3},\"rho_ram\":{},\"bsgs_n12_ram\":{},\"bsgs_n13_ram\":{},\"dp_n13_ram\":{}}}",
            curve.p,
            curve.order,
            mean_w[0],
            mean_w[1],
            mean_w[2],
            mean_w[3],
            mean_w[4],
            mean_w[5],
            ram_vals[0],
            ram_vals[3],
            ram_vals[2],
            ram_vals[5]
        ));
    }

    let ols_rho = ols_fit(&p3a_log2n, &rho_log2w);
    let ols_b14 = ols_fit(&p3a_log2n, &b14_log2w);
    let ols_b13 = ols_fit(&p3a_log2n, &b13_log2w);
    let ols_b12 = ols_fit(&p3a_log2n, &b12_log2w);
    let ols_b23 = ols_fit(&p3a_log2n, &b23_log2w);
    let ols_dp13 = ols_fit(&p3a_log2n, &dp13_log2w);
    let ols_b12_ram = ols_fit(&p3a_log2n, &b12_log2ram);
    let ols_b13_ram = ols_fit(&p3a_log2n, &b13_log2ram);
    let ols_dp13_ram = ols_fit(&p3a_log2n, &dp13_log2ram);
    let p3a_wall_ms = t_p3a.elapsed().as_secs_f64() * 1000.0;

    // =========================================================================
    // PANEL 3B: Compact Bit-Advice / Coordinate-Sketch Wall (28 curves, 28,000 targets)
    // =========================================================================
    let t_p3b = Instant::now();
    let mut rng_p3b_tr = SplitMix64::new(cfg.panel3b_train);
    let mut rng_p3b_te = SplitMix64::new(cfg.panel3b_test);

    let mut p3b_total_targets = 0usize;
    let mut p3b_leaking_curves = 0usize;
    let mut p3b_cgk_violations = 0usize;
    let mut p3b_hash_auc_sum = 0.0f64;
    let mut p3b_pref_auc_sum = 0.0f64;
    let mut p3b_hash_mi_sum = 0.0f64;
    let mut p3b_pref_mi_sum = 0.0f64;
    let mut p3b_max_abs_z = 0.0f64;
    let mut p3b_min_cgk_ratio = f64::INFINITY;
    let mut p3b_rows_json = Vec::new();

    for (c_idx, &(bits, curve)) in cold_curves.iter().enumerate() {
        let m = eval_compact_advice_sketch(
            &curve,
            cfg.panel3b_train_points,
            cfg.panel3b_test_targets,
            &mut rng_p3b_tr,
            &mut rng_p3b_te,
        );
        p3b_total_targets += m.test_count;
        if m.leaks {
            p3b_leaking_curves += 1;
        }
        if m.beats_cgk {
            p3b_cgk_violations += 1;
        }
        p3b_hash_auc_sum += m.hash_roc_auc;
        p3b_pref_auc_sum += m.prefix_roc_auc;
        p3b_hash_mi_sum += m.hash_mi_bc_bits;
        p3b_pref_mi_sum += m.prefix_mi_bc_bits;
        p3b_max_abs_z = p3b_max_abs_z.max(m.max_abs_z);
        p3b_min_cgk_ratio = p3b_min_cgk_ratio.min(m.implied_cgk_ratio);

        p3b_rows_json.push(format!(
            "{{\"idx\":{c_idx},\"bits\":{bits},\"order\":{},\"sketch_entries\":{},\"hash_roc_auc\":{:.6},\"hash_z\":{:.4},\"hash_mi_bc\":{:.6},\"prefix_roc_auc\":{:.6},\"prefix_z\":{:.4},\"prefix_mi_bc\":{:.6},\"max_abs_z\":{:.4},\"leaks\":{},\"beats_cgk\":{},\"implied_cgk_ratio\":{:.6}}}",
            curve.order,
            m.sketch_entries,
            m.hash_roc_auc,
            m.hash_z_score,
            m.hash_mi_bc_bits,
            m.prefix_roc_auc,
            m.prefix_z_score,
            m.prefix_mi_bc_bits,
            m.max_abs_z,
            m.leaks,
            m.beats_cgk,
            m.implied_cgk_ratio
        ));
    }
    let nc3 = cold_curves.len() as f64;
    let p3b_mean_hash_auc = p3b_hash_auc_sum / nc3;
    let p3b_mean_pref_auc = p3b_pref_auc_sum / nc3;
    let p3b_mean_hash_mi = p3b_hash_mi_sum / nc3;
    let p3b_mean_pref_mi = p3b_pref_mi_sum / nc3;
    let p3b_wall_ms = t_p3b.elapsed().as_secs_f64() * 1000.0;
    let total_wall_ms = t_total.elapsed().as_secs_f64() * 1000.0;

    let c18 = count_18b.max(1) as f64;
    let n_solves_f = total_solves_per_regime as f64;

    let out_json = format!(
        r#"{{
  "study_id": "PRIME-BRANCHING-PROGRAM-TIME-SPACE-TRADEOFF-BEAME-BSGS-RHO-EC-20261225",
  "experiment_id": "EXP-PBPT-001",
  "total_wall_ms": {total_wall_ms:.3},
  "panel1a_summary": {{
    "num_curves": {},
    "cells_total": {p1a_cells_total},
    "cells_verified": {p1a_cells_verified},
    "solves_total": {p1a_solves_total},
    "solves_verified": {p1a_solves_verified},
    "bound_violations": {p1a_bound_violations},
    "mean_ts_over_n": {p1a_mean_ts_over_n:.6},
    "unique_global_min_at_sqrt_curves": {p1a_unique_min_sqrt},
    "schedule_mean_w_over_sqrt_n": [{:.5}, {:.5}, {:.5}, {:.5}, {:.5}],
    "ols_n16": {},
    "ols_n14": {},
    "ols_n13": {},
    "ols_n12": {},
    "ols_n23": {},
    "wall_ms": {p1a_wall_ms:.3}
  }},
  "panel1b_summary": {{
    "num_curves": {},
    "targets_per_curve": {},
    "total_solves_per_s": {p1b_total_per_s},
    "n14_verified": {p1b_n14_verified},
    "n13_verified": {p1b_n13_verified},
    "mean_online_n14": {p1b_mean_online_n14:.4},
    "mean_online_n13": {p1b_mean_online_n13:.4},
    "online_speedup_n13_over_n14": {p1b_online_speedup:.4},
    "curves_n13_faster_online": {p1b_n13_faster_online_curves},
    "curves_n14_single_ge_sqrt": {p1b_n14_single_ge_sqrt},
    "curves_n13_single_ge_sqrt": {p1b_n13_single_ge_sqrt},
    "mean_cgk_n14": {:.5},
    "mean_cgk_n13": {:.5},
    "min_cgk_n14": {p1b_n14_cgk_min:.5},
    "min_cgk_n13": {p1b_n13_cgk_min:.5},
    "mean_table_hit_rate_n14": {:.5},
    "mean_table_hit_rate_n13": {:.5},
    "wall_ms": {p1b_wall_ms:.3}
  }},
  "panel2_summary": {{
    "num_curves": {},
    "verified_solves": {p2_verified},
    "max_q_factor": {p2_max_q},
    "max_table_entries": {p2_max_table},
    "ols_total_ops": {},
    "wall_ms": {p2_wall_ms:.3}
  }},
  "panel3a_summary": {{
    "num_curves": {},
    "targets_per_curve": {},
    "total_solves_per_regime": {total_solves_per_regime},
    "verified_rho": {},
    "verified_bsgs_n14": {},
    "verified_bsgs_n13": {},
    "verified_bsgs_n12": {},
    "verified_bsgs_n23": {},
    "verified_dp_n13_k1": {},
    "sub_rho_curves": {sub_rho_curves},
    "rho_ram_bytes": {POLLARD_RHO_NEG_W16_RAM_BYTES},
    "rho_beats_bsgs_n14_curves": {rho_beats_b14},
    "rho_beats_bsgs_n13_curves": {rho_beats_b13},
    "rho_beats_bsgs_n23_curves": {rho_beats_b23},
    "rho_beats_dp_n13_k1_curves": {rho_beats_dp13},
    "ols_rho": {},
    "ols_bsgs_n14": {},
    "ols_bsgs_n13": {},
    "ols_bsgs_n12": {},
    "ols_bsgs_n23": {},
    "ols_dp_n13_k1": {},
    "ols_bsgs_n12_ram": {},
    "ols_bsgs_n13_ram": {},
    "ols_dp_n13_ram": {},
    "wall_ms": {p3a_wall_ms:.3}
  }},
  "panel3b_summary": {{
    "num_curves": {},
    "train_points_per_curve": {},
    "test_targets_per_curve": {},
    "total_heldout_targets": {p3b_total_targets},
    "leaking_curves": {p3b_leaking_curves},
    "cgk_violation_curves": {p3b_cgk_violations},
    "mean_hash_roc_auc": {p3b_mean_hash_auc:.6},
    "mean_prefix_roc_auc": {p3b_mean_pref_auc:.6},
    "mean_hash_mi_bc_bits": {p3b_mean_hash_mi:.6},
    "mean_prefix_mi_bc_bits": {p3b_mean_pref_mi:.6},
    "max_abs_z": {p3b_max_abs_z:.4},
    "min_implied_cgk_ratio": {p3b_min_cgk_ratio:.6},
    "wall_ms": {p3b_wall_ms:.3}
  }},
  "panel4_head_to_head": {{
    "solves_per_arm": {total_solves_per_regime},
    "arms": [
      {{"name":"pollard_rho_neg_w16","verified":{},"ols_slope":{:.6},"ram_18b_bytes":{:.1},"w_18b":{:.2},"mean_ops30":{:.2},"total_wall_ms":{:.3}}},
      {{"name":"bsgs_n12","verified":{},"ols_slope":{:.6},"ram_18b_bytes":{:.1},"w_18b":{:.2},"mean_ops30":{:.2},"total_wall_ms":{:.3}}},
      {{"name":"bsgs_n13","verified":{},"ols_slope":{:.6},"ram_18b_bytes":{:.1},"w_18b":{:.2},"mean_ops30":{:.2},"total_wall_ms":{:.3}}},
      {{"name":"dp_precomp_n13_k1","verified":{},"ols_slope":{:.6},"ram_18b_bytes":{:.1},"w_18b":{:.2},"mean_ops30":{:.2},"total_wall_ms":{:.3}}}
    ]
  }},
  "panel1a_rows": [{}],
  "panel1b_rows": [{}],
  "panel2_rows": [{}],
  "panel3a_rows": [{}],
  "panel3b_rows": [{}]
}}
"#,
        cfg.panel1a_curve_bits.len(),
        p1a_mean_norm_w[0],
        p1a_mean_norm_w[1],
        p1a_mean_norm_w[2],
        p1a_mean_norm_w[3],
        p1a_mean_norm_w[4],
        fmt_ols(&p1a_ols[0]),
        fmt_ols(&p1a_ols[1]),
        fmt_ols(&p1a_ols[2]),
        fmt_ols(&p1a_ols[3]),
        fmt_ols(&p1a_ols[4]),
        cfg.panel1b_curve_bits.len(),
        cfg.panel1b_targets_per_curve,
        p1b_n14_cgk_sum / p1b_nc,
        p1b_n13_cgk_sum / p1b_nc,
        p1b_n14_hit_rate_sum / p1b_nc,
        p1b_n13_hit_rate_sum / p1b_nc,
        cfg.panel2_smooth_bits.len(),
        fmt_ols(&p2_ols),
        cold_curves.len(),
        cfg.panel3a_targets_per_curve,
        ver_counts[0],
        ver_counts[1],
        ver_counts[2],
        ver_counts[3],
        ver_counts[4],
        ver_counts[5],
        fmt_ols(&ols_rho),
        fmt_ols(&ols_b14),
        fmt_ols(&ols_b13),
        fmt_ols(&ols_b12),
        fmt_ols(&ols_b23),
        fmt_ols(&ols_dp13),
        fmt_ols(&ols_b12_ram),
        fmt_ols(&ols_b13_ram),
        fmt_ols(&ols_dp13_ram),
        cold_curves.len(),
        cfg.panel3b_train_points,
        cfg.panel3b_test_targets,
        ver_counts[0],
        ols_rho.slope,
        sum_18b_ram[0] / c18,
        sum_18b_w[0] / c18,
        ops30_sum_regimes[0] / n_solves_f,
        wall_ms_regimes[0],
        ver_counts[3],
        ols_b12.slope,
        sum_18b_ram[3] / c18,
        sum_18b_w[3] / c18,
        ops30_sum_regimes[3] / n_solves_f,
        wall_ms_regimes[3],
        ver_counts[2],
        ols_b13.slope,
        sum_18b_ram[2] / c18,
        sum_18b_w[2] / c18,
        ops30_sum_regimes[2] / n_solves_f,
        wall_ms_regimes[2],
        ver_counts[5],
        ols_dp13.slope,
        sum_18b_ram[5] / c18,
        sum_18b_w[5] / c18,
        ops30_sum_regimes[5] / n_solves_f,
        wall_ms_regimes[5],
        p1a_rows_json.join(","),
        p1b_rows_json.join(","),
        p2_rows_json.join(","),
        p3a_rows_json.join(","),
        p3b_rows_json.join(","),
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create parent dir");
    }
    fs::write(&out_path, out_json).expect("write results.json");

    println!(
        "Wave 106D complete in {:.3} s: P1A {}/{} ({}/{} unique min @sqrt(N), mean T*S/N={:.4}); P1B {}/{} & {}/{} (online speedup {:.3}x, CGK {:.3}/{:.3}); P2 {}/{} (q_max={}, S_max={}, OLS {:.4}); P3A 6x{}/{} (rho={:.4}, b14={:.4}, b13={:.4}, b12={:.4}, b23={:.4}, dp13={:.4}; rho beats {}/{}/{}/{}); P3B {} targets ({} leaks, AUC={:.4}/{:.4}, max|Z|={:.3})",
        total_wall_ms / 1000.0,
        p1a_cells_verified,
        p1a_cells_total,
        p1a_unique_min_sqrt,
        cfg.panel1a_curve_bits.len(),
        p1a_mean_ts_over_n,
        p1b_n14_verified,
        p1b_total_per_s,
        p1b_n13_verified,
        p1b_total_per_s,
        p1b_online_speedup,
        p1b_n14_cgk_sum / p1b_nc,
        p1b_n13_cgk_sum / p1b_nc,
        p2_verified,
        cfg.panel2_smooth_bits.len(),
        p2_max_q,
        p2_max_table,
        p2_ols.slope,
        ver_counts[0],
        total_solves_per_regime,
        ols_rho.slope,
        ols_b14.slope,
        ols_b13.slope,
        ols_b12.slope,
        ols_b23.slope,
        ols_dp13.slope,
        rho_beats_b14,
        rho_beats_b13,
        rho_beats_b23,
        rho_beats_dp13,
        p3b_total_targets,
        p3b_leaking_curves,
        p3b_mean_hash_auc,
        p3b_mean_pref_auc,
        p3b_max_abs_z
    );
}
