#![forbid(unsafe_code)]

use prime_spectral_kangaroo::{
    isqrt_u64, mean_f64, ols_log2, pearson_r, quantile_f64, sample_prime_order_curve,
    solve_kang_2, solve_kang_4_gs, solve_kang_neg_gr, solve_kang_swarm, solve_rho_neg_w16,
    std_f64, welch_z, Kang2Cfg, OlsFit, PartitionMode, SplitMix64,
};
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

struct SeedConfig {
    panel1_curve_gen: u64,
    panel1_targets: u64,
    panel2_curve_gen: u64,
    panel2_targets: u64,
    panel3_curve_gen: u64,
    panel3_targets: u64,
    kangaroo_jumps: u64,
    rho_walks: u64,
    panel1_bits: Vec<u32>,
    panel2_bits: Vec<u32>,
    panel3_bits: Vec<u32>,
    c_grid: Vec<f64>,
    swarm_sizes: Vec<usize>,
}

fn extract_u64(text: &str, key: &str) -> u64 {
    let needle = format!("\"{}\":", key);
    let pos = text.find(&needle).unwrap_or_else(|| panic!("missing key {}", key));
    let rest = &text[pos + needle.len()..];
    let digits: String = rest
        .chars()
        .skip_while(|c| c.is_whitespace())
        .take_while(|c| c.is_ascii_digit())
        .collect();
    digits.parse::<u64>().unwrap_or_else(|_| panic!("bad u64 for {}", key))
}

fn extract_u32_vec(text: &str, key: &str) -> Vec<u32> {
    let needle = format!("\"{}\":", key);
    let pos = text.find(&needle).unwrap_or_else(|| panic!("missing array {}", key));
    let rest = &text[pos + needle.len()..];
    let lb = rest.find('[').unwrap();
    let rb = rest.find(']').unwrap();
    rest[lb + 1..rb]
        .split(',')
        .filter_map(|s| {
            let t = s.trim();
            if t.is_empty() { None } else { Some(t.parse::<u32>().unwrap()) }
        })
        .collect()
}

fn extract_f64_vec(text: &str, key: &str) -> Vec<f64> {
    let needle = format!("\"{}\":", key);
    let pos = text.find(&needle).unwrap_or_else(|| panic!("missing array {}", key));
    let rest = &text[pos + needle.len()..];
    let lb = rest.find('[').unwrap();
    let rb = rest.find(']').unwrap();
    rest[lb + 1..rb]
        .split(',')
        .filter_map(|s| {
            let t = s.trim();
            if t.is_empty() { None } else { Some(t.parse::<f64>().unwrap()) }
        })
        .collect()
}

fn load_seeds(path: &str) -> SeedConfig {
    let text = fs::read_to_string(path).expect("failed to read SEEDS.json");
    SeedConfig {
        panel1_curve_gen: extract_u64(&text, "panel1_curve_gen"),
        panel1_targets: extract_u64(&text, "panel1_targets"),
        panel2_curve_gen: extract_u64(&text, "panel2_curve_gen"),
        panel2_targets: extract_u64(&text, "panel2_targets"),
        panel3_curve_gen: extract_u64(&text, "panel3_curve_gen"),
        panel3_targets: extract_u64(&text, "panel3_targets"),
        kangaroo_jumps: extract_u64(&text, "kangaroo_jumps"),
        rho_walks: extract_u64(&text, "rho_walks"),
        panel1_bits: extract_u32_vec(&text, "panel1_curve_bits"),
        panel2_bits: extract_u32_vec(&text, "panel2_curve_bits"),
        panel3_bits: extract_u32_vec(&text, "panel3_curve_bits"),
        c_grid: extract_f64_vec(&text, "c_grid"),
        swarm_sizes: extract_u32_vec(&text, "swarm_sizes")
            .into_iter()
            .map(|v| v as usize)
            .collect(),
    }
}

fn fmt_ols(f: &OlsFit) -> String {
    format!(
        "{{\"n\":{},\"slope\":{:.6},\"intercept\":{:.6},\"ci_low\":{:.6},\"ci_high\":{:.6},\"r2\":{:.6}}}",
        f.n, f.slope, f.intercept, f.ci_low, f.ci_high, f.r2
    )
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::from("SEEDS.json");
    let mut out_path = String::from("results.json");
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

    let t_global = Instant::now();
    let cfg = load_seeds(&seeds_path);

    // =========================================================================
    // PANEL 1: Positive Control A — Narrow-Interval W = floor(sqrt(N))
    // 24 curves (14..22b), 4 targets/curve = 96 targets across 4 engines
    // =========================================================================
    let mut rng_p1_c = SplitMix64::new(cfg.panel1_curve_gen);
    let mut rng_p1_t = SplitMix64::new(cfg.panel1_targets);
    let mut p1_rows_json = Vec::new();
    let mut p1_n_xs = Vec::new();
    let mut p1_k2_ops = Vec::new();
    let mut p1_k4_ops = Vec::new();
    let mut p1_kn_ops = Vec::new();
    let mut p1_rho_ops = Vec::new();
    let mut p1_k2_ops30 = Vec::new();
    let mut p1_k4_ops30 = Vec::new();
    let mut p1_kn_ops30 = Vec::new();
    let mut p1_rho_ops30 = Vec::new();
    let mut p1_ver_k2 = 0usize;
    let mut p1_ver_k4 = 0usize;
    let mut p1_ver_kn = 0usize;
    let mut p1_ver_rho = 0usize;
    let mut p1_22b_speedup_k2 = Vec::new();
    let mut p1_22b_speedup_k4 = Vec::new();
    let mut p1_22b_speedup_kn = Vec::new();

    for (ci, &bits) in cfg.panel1_bits.iter().enumerate() {
        let curve = sample_prime_order_curve(bits, &mut rng_p1_c);
        let w = isqrt_u64(curve.n);
        let mut c_k2 = Vec::new();
        let mut c_k4 = Vec::new();
        let mut c_kn = Vec::new();
        let mut c_rh = Vec::new();
        let mut c_k2_30 = Vec::new();
        let mut c_k4_30 = Vec::new();
        let mut c_kn_30 = Vec::new();
        let mut c_rh_30 = Vec::new();
        for ti in 0..4usize {
            let a = 1 + rng_p1_t.gen_range(curve.n - w - 2);
            let k = a + rng_p1_t.gen_range(w + 1);
            let q = curve.mul(k, curve.g);
            let s_base = cfg.kangaroo_jumps ^ ((ci as u64) << 16) ^ (ti as u64);

            let o2 = solve_kang_2(
                &curve,
                q,
                k,
                Kang2Cfg {
                    a,
                    w,
                    c_ratio: 0.50,
                    mode: PartitionMode::HashOfX,
                    narrow_mode: true,
                    seed: s_base ^ 0x11,
                },
            );
            let o4 = solve_kang_4_gs(&curve, q, k, a, w, true, s_base ^ 0x22);
            let on = solve_kang_neg_gr(&curve, q, k, a, w, true, s_base ^ 0x33);
            let orh = solve_rho_neg_w16(&curve, q, k, cfg.rho_walks ^ ((ci as u64) << 16) ^ (ti as u64));

            assert!(o2.verified, "Panel 1 kang_2 failed on curve {} target {}", ci, ti);
            assert!(o4.verified, "Panel 1 kang_4 failed on curve {} target {}", ci, ti);
            assert!(on.verified, "Panel 1 kang_neg failed on curve {} target {}", ci, ti);
            assert!(orh.verified, "Panel 1 rho_full failed on curve {} target {}", ci, ti);

            p1_ver_k2 += 1;
            p1_ver_k4 += 1;
            p1_ver_kn += 1;
            p1_ver_rho += 1;

            c_k2.push(o2.group_ops as f64);
            c_k4.push(o4.group_ops as f64);
            c_kn.push(on.group_ops as f64);
            c_rh.push(orh.group_ops as f64);
            c_k2_30.push(o2.ops30 as f64);
            c_k4_30.push(o4.ops30 as f64);
            c_kn_30.push(on.ops30 as f64);
            c_rh_30.push(orh.ops30 as f64);
        }
        let mk2 = mean_f64(&c_k2);
        let mk4 = mean_f64(&c_k4);
        let mkn = mean_f64(&c_kn);
        let mrh = mean_f64(&c_rh);
        let mk2_30 = mean_f64(&c_k2_30);
        let mk4_30 = mean_f64(&c_k4_30);
        let mkn_30 = mean_f64(&c_kn_30);
        let mrh_30 = mean_f64(&c_rh_30);

        p1_n_xs.push(curve.n as f64);
        p1_k2_ops.push(mk2);
        p1_k4_ops.push(mk4);
        p1_kn_ops.push(mkn);
        p1_rho_ops.push(mrh);
        p1_k2_ops30.push(mk2_30);
        p1_k4_ops30.push(mk4_30);
        p1_kn_ops30.push(mkn_30);
        p1_rho_ops30.push(mrh_30);

        if bits == 22 {
            p1_22b_speedup_k2.push(mrh / mk2);
            p1_22b_speedup_k4.push(mrh / mk4);
            p1_22b_speedup_kn.push(mrh / mkn);
        }

        p1_rows_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"n\":{},\"w\":{},\"k2_ops\":{:.2},\"k4_ops\":{:.2},\"kneg_ops\":{:.2},\"rho_full_ops\":{:.2},\"speedup_k2\":{:.2},\"speedup_kneg\":{:.2}}}",
            ci, bits, curve.p, curve.n, w, mk2, mk4, mkn, mrh, mrh / mk2, mrh / mkn
        ));
    }

    // t_crit for df = 22 (n = 24): 2.0739
    let p1_ols_k2 = ols_log2(&p1_n_xs, &p1_k2_ops, 2.0739);
    let p1_ols_k4 = ols_log2(&p1_n_xs, &p1_k4_ops, 2.0739);
    let p1_ols_kn = ols_log2(&p1_n_xs, &p1_kn_ops, 2.0739);
    let p1_ols_rho = ols_log2(&p1_n_xs, &p1_rho_ops, 2.0739);
    let p1_ols30_k2 = ols_log2(&p1_n_xs, &p1_k2_ops30, 2.0739);
    let p1_ols30_k4 = ols_log2(&p1_n_xs, &p1_k4_ops30, 2.0739);
    let p1_ols30_kn = ols_log2(&p1_n_xs, &p1_kn_ops30, 2.0739);
    let p1_ols30_rho = ols_log2(&p1_n_xs, &p1_rho_ops30, 2.0739);

    // =========================================================================
    // PANEL 2: Positive Control B — AM-GM U-Curve & Multi-Kangaroo Compression
    // 16 curves (14..18b), 4 full-interval targets/curve = 64 targets
    // =========================================================================
    let mut rng_p2_c = SplitMix64::new(cfg.panel2_curve_gen);
    let mut rng_p2_t = SplitMix64::new(cfg.panel2_targets);
    let mut p2_curves = Vec::new();
    let mut p2_targets = Vec::new();
    for &bits in &cfg.panel2_bits {
        let curve = sample_prime_order_curve(bits, &mut rng_p2_c);
        let mut ks = Vec::new();
        for _ in 0..4 {
            let k = 1 + rng_p2_t.gen_range(curve.n - 2);
            let q = curve.mul(k, curve.g);
            ks.push((k, q));
        }
        p2_curves.push(curve);
        p2_targets.push(ks);
    }

    let mut p2_ucurve_json = Vec::new();
    let mut p2_ucurve_bounded_json = Vec::new();
    let mut p2_ucurve_verified = 0usize;
    let mut p2_ucurve_bounded_verified = 0usize;
    for (ci_c, &c_val) in cfg.c_grid.iter().enumerate() {
        let mut s_vals = Vec::new();
        let mut s_vals_b = Vec::new();
        for (i_c, curve) in p2_curves.iter().enumerate() {
            let sn = (curve.n as f64).sqrt();
            let wb = (curve.n / 8).max(64);
            let swb = (wb as f64).sqrt();
            for (ti, &(k, q)) in p2_targets[i_c].iter().enumerate() {
                let s_seed = cfg.kangaroo_jumps ^ 0x2000_0000 ^ ((ci_c as u64) << 20) ^ ((i_c as u64) << 8) ^ (ti as u64);
                let out = solve_kang_2(
                    curve,
                    q,
                    k,
                    Kang2Cfg {
                        a: 0,
                        w: curve.n,
                        c_ratio: c_val,
                        mode: PartitionMode::HashOfX,
                        narrow_mode: false,
                        seed: s_seed,
                    },
                );
                assert!(out.verified, "Panel 2 U-curve (W=N) failed at c={}", c_val);
                p2_ucurve_verified += 1;
                s_vals.push((out.group_ops as f64) / sn);

                // Non-wrapping bounded interval W = N/8 (eliminates Z/NZ wraparound at large c!)
                let ab = (k % (curve.n - wb - 2)).max(1);
                let kb = ab + (k % (wb + 1));
                let qb = curve.mul(kb, curve.g);
                let out_b = solve_kang_2(
                    curve,
                    qb,
                    kb,
                    Kang2Cfg {
                        a: ab,
                        w: wb,
                        c_ratio: c_val,
                        mode: PartitionMode::HashOfX,
                        narrow_mode: false,
                        seed: s_seed ^ 0x7F7F_7F7F,
                    },
                );
                assert!(out_b.verified, "Panel 2 U-curve (bounded W=N/8) failed at c={}", c_val);
                p2_ucurve_bounded_verified += 1;
                s_vals_b.push((out_b.group_ops as f64) / swb);
            }
        }
        let emp_mean = mean_f64(&s_vals);
        let emp_std = std_f64(&s_vals);
        let emp_mean_b = mean_f64(&s_vals_b);
        let emp_std_b = std_f64(&s_vals_b);
        let theo = 2.0 * c_val + 1.0 / (2.0 * c_val);
        p2_ucurve_json.push(format!(
            "{{\"c\":{:.3},\"mean_s\":{:.4},\"std_s\":{:.4},\"theo_amgm\":{:.4},\"n\":{}}}",
            c_val, emp_mean, emp_std, theo, s_vals.len()
        ));
        p2_ucurve_bounded_json.push(format!(
            "{{\"c\":{:.3},\"mean_s\":{:.4},\"std_s\":{:.4},\"theo_amgm\":{:.4},\"n\":{}}}",
            c_val, emp_mean_b, emp_std_b, theo, s_vals_b.len()
        ));
    }

    // Constant compression on the same 64 targets: 2-kang (c=0.50) vs 4-kang vs neg-kang
    let mut p2_s_k2 = Vec::new();
    let mut p2_s_k4 = Vec::new();
    let mut p2_s_kn = Vec::new();
    let mut p2_comp_verified = 0usize;
    for (i_c, curve) in p2_curves.iter().enumerate() {
        let sn = (curve.n as f64).sqrt();
        for (ti, &(k, q)) in p2_targets[i_c].iter().enumerate() {
            let s_seed = cfg.kangaroo_jumps ^ 0x2200_0000 ^ ((i_c as u64) << 8) ^ (ti as u64);
            let o2 = solve_kang_2(
                curve,
                q,
                k,
                Kang2Cfg {
                    a: 0,
                    w: curve.n,
                    c_ratio: 0.50,
                    mode: PartitionMode::HashOfX,
                    narrow_mode: false,
                    seed: s_seed ^ 1,
                },
            );
            let o4 = solve_kang_4_gs(curve, q, k, 0, curve.n, false, s_seed ^ 2);
            let on = solve_kang_neg_gr(curve, q, k, 0, curve.n, false, s_seed ^ 3);
            assert!(o2.verified && o4.verified && on.verified);
            p2_comp_verified += 3;
            p2_s_k2.push((o2.group_ops as f64) / sn);
            p2_s_k4.push((o4.group_ops as f64) / sn);
            p2_s_kn.push((on.group_ops as f64) / sn);
        }
    }

    // Multi-kangaroo swarm M in {2, 4, 8} total-work invariance on the same 64 targets
    let mut p2_swarm_json = Vec::new();
    let mut p2_swarm_verified = 0usize;
    for &m_sz in &cfg.swarm_sizes {
        let mut s_total = Vec::new();
        let mut s_wall = Vec::new();
        for (i_c, curve) in p2_curves.iter().enumerate() {
            let sn = (curve.n as f64).sqrt();
            for (ti, &(k, q)) in p2_targets[i_c].iter().enumerate() {
                let s_seed = cfg.kangaroo_jumps ^ 0x2400_0000 ^ ((m_sz as u64) << 16) ^ ((i_c as u64) << 8) ^ (ti as u64);
                let out = solve_kang_swarm(curve, q, k, 0, curve.n, m_sz, s_seed);
                assert!(out.verified, "Panel 2 swarm M={} failed", m_sz);
                p2_swarm_verified += 1;
                s_total.push((out.group_ops as f64) / sn);
                s_wall.push((out.wall_steps as f64) / sn);
            }
        }
        p2_swarm_json.push(format!(
            "{{\"m\":{},\"mean_total_s\":{:.4},\"mean_wall_s\":{:.4},\"std_total_s\":{:.4},\"n\":{}}}",
            m_sz,
            mean_f64(&s_total),
            mean_f64(&s_wall),
            std_f64(&s_total),
            s_total.len()
        ));
    }

    // =========================================================================
    // PANELS 3A, 3B, 4: Cold Full-Interval Lock (28 curves, 12..18b, 4 targets/curve = 112)
    // 4 kangaroo families (448 verified kangaroo solves) + W=16 negation Pollard rho (112 solves)
    // =========================================================================
    let mut rng_p3_c = SplitMix64::new(cfg.panel3_curve_gen);
    let mut rng_p3_t = SplitMix64::new(cfg.panel3_targets);

    let mut p3_n_xs = Vec::new();
    let mut p3_k2h_curve_ops = Vec::new();
    let mut p3_k4_curve_ops = Vec::new();
    let mut p3_kn_curve_ops = Vec::new();
    let mut p3_k2c_curve_ops = Vec::new();
    let mut p3_rho_curve_ops = Vec::new();

    let mut p3_k2h_curve_30 = Vec::new();
    let mut p3_k4_curve_30 = Vec::new();
    let mut p3_kn_curve_30 = Vec::new();
    let mut p3_k2c_curve_30 = Vec::new();
    let mut p3_rho_curve_30 = Vec::new();

    let mut all_s_k2h = Vec::new();
    let mut all_s_k4 = Vec::new();
    let mut all_s_kn = Vec::new();
    let mut all_s_k2c = Vec::new();
    let mut all_s_rho = Vec::new();

    let mut all_ops30_s_k2h = Vec::new();
    let mut all_ops30_s_k4 = Vec::new();
    let mut all_ops30_s_kn = Vec::new();
    let mut all_ops30_s_k2c = Vec::new();
    let mut all_ops30_s_rho = Vec::new();

    let mut all_k_norm = Vec::new();
    let mut all_excess_k2h = Vec::new();
    let mut all_chi2_k2h = Vec::new();
    let mut all_chi2_k2c = Vec::new();
    let mut max_dp_bytes_k2h = 0usize;
    let mut max_dp_bytes_k4 = 0usize;
    let mut max_dp_bytes_kn = 0usize;
    let mut max_dp_bytes_k2c = 0usize;
    let mut max_dp_bytes_rho = 0usize;

    let mut p3_ver_k2h = 0usize;
    let mut p3_ver_k4 = 0usize;
    let mut p3_ver_kn = 0usize;
    let mut p3_ver_k2c = 0usize;
    let mut p3_ver_rho = 0usize;

    let mut p3_rows_json = Vec::new();
    let mut curve_s_k2h_means = Vec::new();

    for (ci, &bits) in cfg.panel3_bits.iter().enumerate() {
        let curve = sample_prime_order_curve(bits, &mut rng_p3_c);
        let sn = (curve.n as f64).sqrt();
        let m_opt = (0.50 * sn).round().max(2.0);

        let mut c_k2h = Vec::new();
        let mut c_k4 = Vec::new();
        let mut c_kn = Vec::new();
        let mut c_k2c = Vec::new();
        let mut c_rho = Vec::new();

        let mut c_k2h_30 = Vec::new();
        let mut c_k4_30 = Vec::new();
        let mut c_kn_30 = Vec::new();
        let mut c_k2c_30 = Vec::new();
        let mut c_rho_30 = Vec::new();

        let mut c_s_k2h = Vec::new();

        for ti in 0..4usize {
            let k = 1 + rng_p3_t.gen_range(curve.n - 2);
            let q = curve.mul(k, curve.g);
            let s_base = cfg.kangaroo_jumps ^ 0x3000_0000 ^ ((ci as u64) << 16) ^ (ti as u64);

            let o2h = solve_kang_2(
                &curve,
                q,
                k,
                Kang2Cfg {
                    a: 0,
                    w: curve.n,
                    c_ratio: 0.50,
                    mode: PartitionMode::HashOfX,
                    narrow_mode: false,
                    seed: s_base ^ 0xA1,
                },
            );
            let o4 = solve_kang_4_gs(&curve, q, k, 0, curve.n, false, s_base ^ 0xB2);
            let on = solve_kang_neg_gr(&curve, q, k, 0, curve.n, false, s_base ^ 0xC3);
            let o2c = solve_kang_2(
                &curve,
                q,
                k,
                Kang2Cfg {
                    a: 0,
                    w: curve.n,
                    c_ratio: 0.50,
                    mode: PartitionMode::CoordinateStructured,
                    narrow_mode: false,
                    seed: s_base ^ 0xD4,
                },
            );
            let orh = solve_rho_neg_w16(&curve, q, k, cfg.rho_walks ^ 0x3000_0000 ^ ((ci as u64) << 16) ^ (ti as u64));

            assert!(o2h.verified && o4.verified && on.verified && o2c.verified && orh.verified);
            p3_ver_k2h += 1;
            p3_ver_k4 += 1;
            p3_ver_kn += 1;
            p3_ver_k2c += 1;
            p3_ver_rho += 1;

            max_dp_bytes_k2h = max_dp_bytes_k2h.max(o2h.peak_bytes);
            max_dp_bytes_k4 = max_dp_bytes_k4.max(o4.peak_bytes);
            max_dp_bytes_kn = max_dp_bytes_kn.max(on.peak_bytes);
            max_dp_bytes_k2c = max_dp_bytes_k2c.max(o2c.peak_bytes);
            max_dp_bytes_rho = max_dp_bytes_rho.max(orh.peak_bytes);

            c_k2h.push(o2h.group_ops as f64);
            c_k4.push(o4.group_ops as f64);
            c_kn.push(on.group_ops as f64);
            c_k2c.push(o2c.group_ops as f64);
            c_rho.push(orh.group_ops as f64);

            c_k2h_30.push(o2h.ops30 as f64);
            c_k4_30.push(o4.ops30 as f64);
            c_kn_30.push(on.ops30 as f64);
            c_k2c_30.push(o2c.ops30 as f64);
            c_rho_30.push(orh.ops30 as f64);

            let sk2h = (o2h.group_ops as f64) / sn;
            c_s_k2h.push(sk2h);
            all_s_k2h.push(sk2h);
            all_s_k4.push((o4.group_ops as f64) / sn);
            all_s_kn.push((on.group_ops as f64) / sn);
            all_s_k2c.push((o2c.group_ops as f64) / sn);
            all_s_rho.push((orh.group_ops as f64) / sn);

            all_ops30_s_k2h.push((o2h.ops30 as f64) / sn);
            all_ops30_s_k4.push((o4.ops30 as f64) / sn);
            all_ops30_s_kn.push((on.ops30 as f64) / sn);
            all_ops30_s_k2c.push((o2c.ops30 as f64) / sn);
            all_ops30_s_rho.push((orh.ops30 as f64) / sn);

            let knorm = (k as f64) / (curve.n as f64);
            all_k_norm.push(knorm);
            let gap = ((k as f64) - 0.5 * (curve.n as f64)).abs();
            let gap_ops = 2.0 * gap / m_opt;
            all_excess_k2h.push(((o2h.group_ops as f64) - gap_ops) / sn);
            all_chi2_k2h.push(o2h.bucket_chi2);
            all_chi2_k2c.push(o2c.bucket_chi2);
        }

        let mk2h = mean_f64(&c_k2h);
        let mk4 = mean_f64(&c_k4);
        let mkn = mean_f64(&c_kn);
        let mk2c = mean_f64(&c_k2c);
        let mrho = mean_f64(&c_rho);

        p3_n_xs.push(curve.n as f64);
        p3_k2h_curve_ops.push(mk2h);
        p3_k4_curve_ops.push(mk4);
        p3_kn_curve_ops.push(mkn);
        p3_k2c_curve_ops.push(mk2c);
        p3_rho_curve_ops.push(mrho);

        p3_k2h_curve_30.push(mean_f64(&c_k2h_30));
        p3_k4_curve_30.push(mean_f64(&c_k4_30));
        p3_kn_curve_30.push(mean_f64(&c_kn_30));
        p3_k2c_curve_30.push(mean_f64(&c_k2c_30));
        p3_rho_curve_30.push(mean_f64(&c_rho_30));

        curve_s_k2h_means.push(mean_f64(&c_s_k2h));

        p3_rows_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"n\":{},\"k2_hash_ops\":{:.2},\"k4_gs_ops\":{:.2},\"kneg_gr_ops\":{:.2},\"k2_coord_ops\":{:.2},\"rho_neg_ops\":{:.2}}}",
            ci, bits, curve.p, curve.n, mk2h, mk4, mkn, mk2c, mrho
        ));
    }

    // t_crit for df = 26 (n = 28): 2.0555
    let p3_ols_k2h = ols_log2(&p3_n_xs, &p3_k2h_curve_ops, 2.0555);
    let p3_ols_k4 = ols_log2(&p3_n_xs, &p3_k4_curve_ops, 2.0555);
    let p3_ols_kn = ols_log2(&p3_n_xs, &p3_kn_curve_ops, 2.0555);
    let p3_ols_k2c = ols_log2(&p3_n_xs, &p3_k2c_curve_ops, 2.0555);
    let p3_ols_rho = ols_log2(&p3_n_xs, &p3_rho_curve_ops, 2.0555);

    let p3_ols30_k2h = ols_log2(&p3_n_xs, &p3_k2h_curve_30, 2.0555);
    let p3_ols30_k4 = ols_log2(&p3_n_xs, &p3_k4_curve_30, 2.0555);
    let p3_ols30_kn = ols_log2(&p3_n_xs, &p3_kn_curve_30, 2.0555);
    let p3_ols30_k2c = ols_log2(&p3_n_xs, &p3_k2c_curve_30, 2.0555);
    let p3_ols30_rho = ols_log2(&p3_n_xs, &p3_rho_curve_30, 2.0555);

    let coord_vs_hash_z = welch_z(&all_s_k2c, &all_s_k2h);
    let coord_vs_hash_ratio = mean_f64(&all_s_k2c) / mean_f64(&all_s_k2h);

    // Non-homing audit: Pearson r(k/N, S) and per-curve homing Z-scores (|Z| >= 3.0)
    let r_k_vs_k2h = pearson_r(&all_k_norm, &all_s_k2h);
    let r_k_vs_excess = pearson_r(&all_k_norm, &all_excess_k2h);
    let r_k_vs_k4 = pearson_r(&all_k_norm, &all_s_k4);
    let r_k_vs_kn = pearson_r(&all_k_norm, &all_s_kn);
    let r_k_vs_k2c = pearson_r(&all_k_norm, &all_s_k2c);

    let global_s_mean = mean_f64(&all_s_k2h);
    let global_s_std = std_f64(&all_s_k2h);
    let curve_se = global_s_std / 2.0; // sqrt(4 targets/curve) = 2
    let mut anomalous_homing_curves = 0usize;
    let mut slow_tail_curves = 0usize;
    let mut min_curve_z = 0.0f64;
    let mut max_curve_z = 0.0f64;
    for &cm in &curve_s_k2h_means {
        let z = (cm - global_s_mean) / curve_se;
        if z < min_curve_z {
            min_curve_z = z;
        }
        if z > max_curve_z {
            max_curve_z = z;
        }
        if z <= -3.0 {
            anomalous_homing_curves += 1;
        }
        if z >= 3.0 {
            slow_tail_curves += 1;
        }
    }

    let dist_json = |name: &str, xs: &[f64], ops30_s: &[f64], max_b: usize| -> String {
        let m = mean_f64(xs);
        let sd = std_f64(xs);
        format!(
            "\"{}\":{{\"mean_s\":{:.4},\"median_s\":{:.4},\"std_s\":{:.4},\"cv\":{:.4},\"p90_s\":{:.4},\"mean_ops30_per_sqrt_n\":{:.2},\"max_peak_bytes\":{}}}",
            name,
            m,
            quantile_f64(xs, 0.50),
            sd,
            if m > 0.0 { sd / m } else { 0.0 },
            quantile_f64(xs, 0.90),
            mean_f64(ops30_s),
            max_b
        )
    };

    let total_wall_s = t_global.elapsed().as_secs_f64();

    let json = format!(
        concat!(
            "{{\n",
            "  \"study_id\": \"PRIME-ELLIPTIC-CURVE-SPECTRAL-KANGAROO-TAME-WILD-MIXING-WALL-20261225\",\n",
            "  \"experiment_id\": \"EXP-PKNG-001\",\n",
            "  \"total_wall_s\": {:.4},\n",
            "  \"panel1_narrow_interval\": {{\n",
            "    \"total_curves\": {},\n",
            "    \"total_targets\": {},\n",
            "    \"verified\": {{\"kang_2\":{},\"kang_4\":{},\"kang_neg\":{},\"rho_full\":{}}},\n",
            "    \"ols_group_ops\": {{\"kang_2\":{},\"kang_4\":{},\"kang_neg\":{},\"rho_full\":{}}},\n",
            "    \"ols_ops30\": {{\"kang_2\":{},\"kang_4\":{},\"kang_neg\":{},\"rho_full\":{}}},\n",
            "    \"bits22_mean_speedup_vs_rho\": {{\"kang_2\":{:.3},\"kang_4\":{:.3},\"kang_neg\":{:.3}}},\n",
            "    \"curves\": [{}]\n",
            "  }},\n",
            "  \"panel2_ucurve_and_swarms\": {{\n",
            "    \"total_curves\": {},\n",
            "    \"targets_per_curve\": 4,\n",
            "    \"ucurve_verified\": {},\n",
            "    \"ucurve_bounded_verified\": {},\n",
            "    \"compression_verified\": {},\n",
            "    \"swarm_verified\": {},\n",
            "    \"ucurve_full_n\": [{}],\n",
            "    \"ucurve_bounded\": [{}],\n",
            "    \"compression_means\": {{\"kang_2\":{:.4},\"kang_4\":{:.4},\"kang_neg\":{:.4}}},\n",
            "    \"swarms\": [{}]\n",
            "  }},\n",
            "  \"panel3_cold_full_interval\": {{\n",
            "    \"total_curves\": {},\n",
            "    \"targets_per_curve\": 4,\n",
            "    \"verified\": {{\"kang_2_hash\":{},\"kang_4_gs\":{},\"kang_neg_gr\":{},\"kang_2_coord\":{},\"rho_neg_w16\":{}}},\n",
            "    \"ols_group_ops\": {{\"kang_2_hash\":{},\"kang_4_gs\":{},\"kang_neg_gr\":{},\"kang_2_coord\":{},\"rho_neg_w16\":{}}},\n",
            "    \"ols_ops30\": {{\"kang_2_hash\":{},\"kang_4_gs\":{},\"kang_neg_gr\":{},\"kang_2_coord\":{},\"rho_neg_w16\":{}}},\n",
            "    \"coord_vs_hash\": {{\"welch_z\":{:.4},\"mean_ratio\":{:.4},\"mean_chi2_hash\":{:.2},\"mean_chi2_coord\":{:.2}}},\n",
            "    \"distributions\": {{{},{},{},{},{}}},\n",
            "    \"non_homing\": {{\"r_k_vs_k2h\":{:.4},\"r_k_vs_excess\":{:.4},\"r_k_vs_k4\":{:.4},\"r_k_vs_kneg\":{:.4},\"r_k_vs_k2c\":{:.4},\"anomalous_homing_curves_le_neg3sigma\":{},\"slow_tail_curves_ge_pos3sigma\":{},\"min_curve_z\":{:.4},\"max_curve_z\":{:.4}}},\n",
            "    \"constant_ordering_holds\": {},\n",
            "    \"curves\": [{}]\n",
            "  }}\n",
            "}}\n"
        ),
        total_wall_s,
        cfg.panel1_bits.len(),
        cfg.panel1_bits.len() * 4,
        p1_ver_k2, p1_ver_k4, p1_ver_kn, p1_ver_rho,
        fmt_ols(&p1_ols_k2), fmt_ols(&p1_ols_k4), fmt_ols(&p1_ols_kn), fmt_ols(&p1_ols_rho),
        fmt_ols(&p1_ols30_k2), fmt_ols(&p1_ols30_k4), fmt_ols(&p1_ols30_kn), fmt_ols(&p1_ols30_rho),
        mean_f64(&p1_22b_speedup_k2), mean_f64(&p1_22b_speedup_k4), mean_f64(&p1_22b_speedup_kn),
        p1_rows_json.join(","),
        cfg.panel2_bits.len(),
        p2_ucurve_verified,
        p2_ucurve_bounded_verified,
        p2_comp_verified,
        p2_swarm_verified,
        p2_ucurve_json.join(","),
        p2_ucurve_bounded_json.join(","),
        mean_f64(&p2_s_k2), mean_f64(&p2_s_k4), mean_f64(&p2_s_kn),
        p2_swarm_json.join(","),
        cfg.panel3_bits.len(),
        p3_ver_k2h, p3_ver_k4, p3_ver_kn, p3_ver_k2c, p3_ver_rho,
        fmt_ols(&p3_ols_k2h), fmt_ols(&p3_ols_k4), fmt_ols(&p3_ols_kn), fmt_ols(&p3_ols_k2c), fmt_ols(&p3_ols_rho),
        fmt_ols(&p3_ols30_k2h), fmt_ols(&p3_ols30_k4), fmt_ols(&p3_ols30_kn), fmt_ols(&p3_ols30_k2c), fmt_ols(&p3_ols30_rho),
        coord_vs_hash_z, coord_vs_hash_ratio, mean_f64(&all_chi2_k2h), mean_f64(&all_chi2_k2c),
        dist_json("kang_2_hash", &all_s_k2h, &all_ops30_s_k2h, max_dp_bytes_k2h),
        dist_json("kang_4_gs", &all_s_k4, &all_ops30_s_k4, max_dp_bytes_k4),
        dist_json("kang_neg_gr", &all_s_kn, &all_ops30_s_kn, max_dp_bytes_kn),
        dist_json("kang_2_coord", &all_s_k2c, &all_ops30_s_k2c, max_dp_bytes_k2c),
        dist_json("rho_neg_w16", &all_s_rho, &all_ops30_s_rho, max_dp_bytes_rho),
        r_k_vs_k2h, r_k_vs_excess, r_k_vs_k4, r_k_vs_kn, r_k_vs_k2c,
        anomalous_homing_curves, slow_tail_curves, min_curve_z, max_curve_z,
        mean_f64(&all_s_rho) <= mean_f64(&all_s_kn)
            && mean_f64(&all_s_kn) <= mean_f64(&all_s_k4)
            && mean_f64(&all_s_k4) <= mean_f64(&all_s_k2h),
        p3_rows_json.join(","),
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("failed to create output dir");
        }
    }
    fs::write(&out_path, &json).expect("failed to write results JSON");

    println!(
        "EXP-PKNG-001 complete in {:.3}s | P1 OLS: k2={:.4}, k4={:.4}, kneg={:.4}, rho={:.4} (22b speedup {:.1}x/{:.1}x/{:.1}x) | P3 OLS: k2h={:.4}, k4={:.4}, kneg={:.4}, k2c={:.4}, rho={:.4} | P3 mean S: rho={:.3} <= kneg={:.3} <= k4={:.3} <= k2h={:.3} (coord Z={:+.2})",
        total_wall_s,
        p1_ols_k2.slope, p1_ols_k4.slope, p1_ols_kn.slope, p1_ols_rho.slope,
        mean_f64(&p1_22b_speedup_k2), mean_f64(&p1_22b_speedup_k4), mean_f64(&p1_22b_speedup_kn),
        p3_ols_k2h.slope, p3_ols_k4.slope, p3_ols_kn.slope, p3_ols_k2c.slope, p3_ols_rho.slope,
        mean_f64(&all_s_rho), mean_f64(&all_s_kn), mean_f64(&all_s_k4), mean_f64(&all_s_k2h),
        coord_vs_hash_z
    );
}
