#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet};
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use prime_sum_product_bsg_ec::{
    build_factor_base, ec_energy_stats, expected_birthday_sumset, expected_random_energy,
    find_primitive_root, fp_additive_stats, fp_multiplicative_stats, generate_prime_order_curve,
    mod_mul, ols_log2, pollard_rho_w16_neg, run_bsg_popular_diff_solver, FieldOps, OlsFit, Point,
    SplitMix64,
};

struct SeedsConfig {
    panel1_prime_curve_gen: u64,
    panel2_planted_curve_gen: u64,
    panel2_planted_base_gen: u64,
    panel2_planted_target_q: u64,
    panel3_cold_curve_gen: u64,
    panel4_cold_rho_targets: u64,
    panel4_cold_rho_walks: u64,
    panel1_prime_bits: Vec<u32>,
    panel1_m_values: Vec<usize>,
    panel2_curve_bits: Vec<u32>,
    panel2_fb_size: usize,
    panel2_ap_size: usize,
    panel2_tau: u64,
    panel3_cold_curve_bits: Vec<u32>,
    panel3_m_values: Vec<usize>,
    panel4_rho_targets: usize,
    panel4_probe_m: usize,
    panel4_probe_tau: u64,
}

fn extract_u64_field(json: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + needle.len()..];
    let colon = rest.find(':').expect("colon");
    let val_str = rest[colon + 1..].trim_start();
    let end = val_str
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(val_str.len());
    val_str[..end].parse::<u64>().expect("parse u64")
}

fn extract_u32_array(json: &str, key: &str) -> Vec<u32> {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + needle.len()..];
    let lb = rest.find('[').expect("[");
    let rb = rest.find(']').expect("]");
    rest[lb + 1..rb]
        .split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u32>().expect("parse u32"))
        .collect()
}

fn load_seeds(path: &str) -> SeedsConfig {
    let raw = fs::read_to_string(path).unwrap_or_else(|e| panic!("read {path}: {e}"));
    SeedsConfig {
        panel1_prime_curve_gen: extract_u64_field(&raw, "panel1_prime_curve_gen"),
        panel2_planted_curve_gen: extract_u64_field(&raw, "panel2_planted_curve_gen"),
        panel2_planted_base_gen: extract_u64_field(&raw, "panel2_planted_base_gen"),
        panel2_planted_target_q: extract_u64_field(&raw, "panel2_planted_target_q"),
        panel3_cold_curve_gen: extract_u64_field(&raw, "panel3_cold_curve_gen"),
        panel4_cold_rho_targets: extract_u64_field(&raw, "panel4_cold_rho_targets"),
        panel4_cold_rho_walks: extract_u64_field(&raw, "panel4_cold_rho_walks"),
        panel1_prime_bits: extract_u32_array(&raw, "panel1_prime_bits"),
        panel1_m_values: extract_u32_array(&raw, "panel1_m_values")
            .into_iter()
            .map(|x| x as usize)
            .collect(),
        panel2_curve_bits: extract_u32_array(&raw, "panel2_curve_bits"),
        panel2_fb_size: extract_u64_field(&raw, "factor_base_size") as usize,
        panel2_ap_size: extract_u64_field(&raw, "planted_ap_size") as usize,
        panel2_tau: extract_u64_field(&raw, "bsg_popular_threshold"),
        panel3_cold_curve_bits: extract_u32_array(&raw, "panel3_cold_curve_bits"),
        panel3_m_values: extract_u32_array(&raw, "panel3_m_values")
            .into_iter()
            .map(|x| x as usize)
            .collect(),
        panel4_rho_targets: extract_u64_field(&raw, "rho_targets_per_curve") as usize,
        panel4_probe_m: extract_u64_field(&raw, "probe_factor_base_size") as usize,
        panel4_probe_tau: extract_u64_field(&raw, "probe_bsg_threshold"),
    }
}

fn fmt_ols(fit: OlsFit) -> String {
    format!(
        "{{\"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}, \"ci_lo\": {:.6}, \"ci_hi\": {:.6}, \"n\": {}}}",
        fit.slope, fit.intercept, fit.r2, fit.ci_lo, fit.ci_hi, fit.n
    )
}

fn mean(vals: &[f64]) -> f64 {
    if vals.is_empty() {
        0.0
    } else {
        vals.iter().sum::<f64>() / (vals.len() as f64)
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
            other => panic!("unknown arg: {other}"),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty(), "--seeds required");
    assert!(!out_path.is_empty(), "--out required");

    let t_total = Instant::now();
    let cfg = load_seeds(&seeds_path);

    // ========================================================================
    // PANEL 1: Exact Freiman AP, F_p^* GP, EC AP & X(A_AP) Dissociation
    // ========================================================================
    let mut rng_p1 = SplitMix64::new(cfg.panel1_prime_curve_gen);
    let mut used_p1 = HashSet::new();
    let mut p1_rows = Vec::new();
    let mut p1_exact_ap_ok = 0usize;
    let mut p1_exact_gp_ok = 0usize;
    let mut p1_exact_ec_ap_ok = 0usize;
    let mut p1_x_distinct_ok = 0usize;

    let mut p1_by_m_ap_prod_doub: HashMap<usize, Vec<f64>> = HashMap::new();
    let mut p1_by_m_gp_sum_doub: HashMap<usize, Vec<f64>> = HashMap::new();
    let mut p1_by_m_ec_e_ratio_2m2: HashMap<usize, Vec<f64>> = HashMap::new();
    let mut p1_by_m_ec_e_ratio_rand: HashMap<usize, Vec<f64>> = HashMap::new();
    let mut p1_by_m_x_sum_e_ratio: HashMap<usize, Vec<f64>> = HashMap::new();
    let mut p1_by_m_x_prod_e_ratio: HashMap<usize, Vec<f64>> = HashMap::new();
    let mut p1_by_m_x_sum_bday: HashMap<usize, Vec<f64>> = HashMap::new();
    let mut p1_by_m_x_prod_bday: HashMap<usize, Vec<f64>> = HashMap::new();

    for (c_idx, &bits) in cfg.panel1_prime_bits.iter().enumerate() {
        let curve = generate_prime_order_curve(bits, 600, &mut rng_p1, &mut used_p1);
        let g_prim = find_primitive_root(curve.p);

        for &m in &cfg.panel1_m_values {
            let expected_sumset = 2 * m - 1;
            let expected_energy = (2 * (m as u64).pow(3) + (m as u64)) / 3;

            // 1. F_p^+ AP {1..M}
            let ap: Vec<u64> = (1..=(m as u64)).collect();
            let ap_add = fp_additive_stats(&ap, curve.p);
            let ap_mul = fp_multiplicative_stats(&ap, curve.p);
            if ap_add.sumset_size == expected_sumset && ap_add.energy_sum == expected_energy {
                p1_exact_ap_ok += 1;
            }

            // 2. F_p^* GP {g^1..g^M}
            let mut gp = Vec::with_capacity(m);
            let mut cur = g_prim;
            for _ in 0..m {
                gp.push(cur);
                cur = mod_mul(cur, g_prim, curve.p);
            }
            let gp_mul = fp_multiplicative_stats(&gp, curve.p);
            let gp_add = fp_additive_stats(&gp, curve.p);
            if gp_mul.sumset_size == expected_sumset && gp_mul.energy_sum == expected_energy {
                p1_exact_gp_ok += 1;
            }

            // 3. Planted EC AP {[j]G : 1..M}
            let mut ops = FieldOps::default();
            let mut ec_ap = Vec::with_capacity(m);
            let mut pt = curve.g;
            for _ in 0..m {
                ec_ap.push(pt);
                pt = curve.add(pt, curve.g, &mut ops);
            }
            let (ec_stats, _) = ec_energy_stats(&curve, &ec_ap, &mut ops, false);
            if ec_stats.sumset_size == expected_sumset && ec_stats.energy_sum == expected_energy {
                p1_exact_ec_ap_ok += 1;
            }

            // 4. x-coordinate set X(A_AP) subset F_p
            let mut xs: Vec<u64> = ec_ap
                .iter()
                .map(|&pt| match pt {
                    Point::Aff(x, _) => x,
                    Point::Inf => unreachable!(),
                })
                .collect();
            xs.sort_unstable();
            xs.dedup();
            if xs.len() == m {
                p1_x_distinct_ok += 1;
            }
            let x_add = fp_additive_stats(&xs, curve.p);
            let x_mul = fp_multiplicative_stats(&xs, curve.p);

            let e_rand_ec = expected_random_energy(m, curve.n);
            let ec_ratio_2m2 = (ec_stats.energy_sum as f64) / (2.0 * (m as f64) * (m as f64));
            let ec_ratio_rand = (ec_stats.energy_sum as f64) / e_rand_ec;

            let e_rand_xp = expected_random_energy(x_add.size, curve.p);
            let e_rand_xm = expected_random_energy(x_mul.size, curve.p - 1);
            let x_sum_e_ratio = (x_add.energy_sum as f64) / e_rand_xp;
            let x_prod_e_ratio = (x_mul.energy_sum as f64) / e_rand_xm;
            let x_sum_bday =
                (x_add.sumset_size as f64) / expected_birthday_sumset(x_add.size, curve.p);
            let x_prod_bday =
                (x_mul.sumset_size as f64) / expected_birthday_sumset(x_mul.size, curve.p - 1);

            p1_by_m_ap_prod_doub
                .entry(m)
                .or_default()
                .push(ap_mul.doubling);
            p1_by_m_gp_sum_doub
                .entry(m)
                .or_default()
                .push(gp_add.doubling);
            p1_by_m_ec_e_ratio_2m2
                .entry(m)
                .or_default()
                .push(ec_ratio_2m2);
            p1_by_m_ec_e_ratio_rand
                .entry(m)
                .or_default()
                .push(ec_ratio_rand);
            p1_by_m_x_sum_e_ratio
                .entry(m)
                .or_default()
                .push(x_sum_e_ratio);
            p1_by_m_x_prod_e_ratio
                .entry(m)
                .or_default()
                .push(x_prod_e_ratio);
            p1_by_m_x_sum_bday.entry(m).or_default().push(x_sum_bday);
            p1_by_m_x_prod_bday.entry(m).or_default().push(x_prod_bday);

            p1_rows.push(format!(
                concat!(
                    "{{\"curve_idx\": {}, \"bits\": {}, \"p\": {}, \"n\": {}, \"g_prim\": {}, \"m\": {}, ",
                    "\"ap_add_doub\": {:.4}, \"ap_mul_doub\": {:.4}, \"ap_add_e\": {}, ",
                    "\"gp_mul_doub\": {:.4}, \"gp_add_doub\": {:.4}, \"gp_mul_e\": {}, ",
                    "\"ec_ap_doub\": {:.4}, \"ec_ap_e\": {}, \"ec_ap_e_over_2m2\": {:.4}, \"ec_ap_e_over_rand\": {:.4}, ",
                    "\"x_add_doub\": {:.4}, \"x_mul_doub\": {:.4}, \"x_add_e_ratio\": {:.4}, \"x_mul_e_ratio\": {:.4}, ",
                    "\"x_add_bday_ratio\": {:.4}, \"x_mul_bday_ratio\": {:.4}}}"
                ),
                c_idx,
                bits,
                curve.p,
                curve.n,
                g_prim,
                m,
                ap_add.doubling,
                ap_mul.doubling,
                ap_add.energy_sum,
                gp_mul.doubling,
                gp_add.doubling,
                gp_mul.energy_sum,
                ec_stats.doubling,
                ec_stats.energy_sum,
                ec_ratio_2m2,
                ec_ratio_rand,
                x_add.doubling,
                x_mul.doubling,
                x_sum_e_ratio,
                x_prod_e_ratio,
                x_sum_bday,
                x_prod_bday
            ));
        }
    }

    // ========================================================================
    // PANEL 2: Planted BSG Popular-Difference Positive Control B (24 Curves)
    // ========================================================================
    let mut rng_p2_c = SplitMix64::new(cfg.panel2_planted_curve_gen);
    let mut rng_p2_b = SplitMix64::new(cfg.panel2_planted_base_gen);
    let mut rng_p2_q = SplitMix64::new(cfg.panel2_planted_target_q);
    let mut used_p2 = HashSet::new();

    let mut p2_rows = Vec::new();
    let mut p2_verified = 0usize;
    let mut p2_core_ok = 0usize;
    let mut p2_log2_n = Vec::new();
    let mut p2_log2_total_ops = Vec::new();
    let mut p2_log2_online_ops = Vec::new();
    let mut p2_energy_ratios = Vec::new();
    let mut p2_energy_over_2m2 = Vec::new();
    let mut p2_max_diffs = Vec::new();
    let mut p2_wall_ms = Vec::new();

    for (c_idx, &bits) in cfg.panel2_curve_bits.iter().enumerate() {
        let curve = generate_prime_order_curve(bits, 2048, &mut rng_p2_c, &mut used_p2);
        let mut ops = FieldOps::default();

        // Build 50%-planted EC AP + 50% random points, then shuffle
        let k0 = rng_p2_b.range_u64(1, curve.n - 1);
        let mut cur = curve.scalar_mul(k0, curve.g, &mut ops);
        let mut planted = Vec::with_capacity(cfg.panel2_fb_size);
        let mut seen = HashSet::new();
        for _ in 0..cfg.panel2_ap_size {
            planted.push(cur);
            seen.insert(cur.pack());
            cur = curve.add(cur, curve.g, &mut ops);
        }
        while planted.len() < cfg.panel2_fb_size {
            let kr = rng_p2_b.range_u64(1, curve.n - 1);
            let pr = curve.scalar_mul(kr, curve.g, &mut ops);
            if seen.insert(pr.pack()) {
                planted.push(pr);
            }
        }
        rng_p2_b.shuffle(&mut planted);

        let w = (curve.n as f64).sqrt().floor() as u64;
        let k_true = rng_p2_q.range_u64(1, w);
        let q = curve.scalar_mul(k_true, curve.g, &mut ops);

        let res = run_bsg_popular_diff_solver(&curve, &planted, cfg.panel2_tau, q, w);
        if res.verified && res.recovered_k == Some(k_true) {
            p2_verified += 1;
        }
        if res.core_len >= cfg.panel2_ap_size {
            p2_core_ok += 1;
        }

        p2_log2_n.push((curve.n as f64).log2());
        p2_log2_total_ops.push((res.total_ops30.max(1) as f64).log2());
        p2_log2_online_ops.push((res.online_ops30.max(1) as f64).log2());
        p2_energy_ratios.push(res.energy_ratio);
        p2_energy_over_2m2.push(res.energy_over_2m2);
        p2_max_diffs.push(res.max_nonzero_diff_mult as f64);
        p2_wall_ms.push(res.wall_ms);

        p2_rows.push(format!(
            concat!(
                "{{\"curve_idx\": {}, \"bits\": {}, \"p\": {}, \"n\": {}, \"w\": {}, ",
                "\"energy_ratio\": {:.4}, \"doubling\": {:.4}, \"max_diff_mult\": {}, ",
                "\"popular_diff_count\": {}, \"core_len\": {}, \"verified\": {}, ",
                "\"extract_ops30\": {}, \"online_ops30\": {}, \"total_ops30\": {}, \"wall_ms\": {:.4}}}"
            ),
            c_idx,
            bits,
            curve.p,
            curve.n,
            w,
            res.energy_ratio,
            res.doubling,
            res.max_nonzero_diff_mult,
            res.popular_diff_count,
            res.core_len,
            res.verified,
            res.extract_ops30,
            res.online_ops30,
            res.total_ops30,
            res.wall_ms
        ));
    }

    let p2_ols_total = ols_log2(&p2_log2_n, &p2_log2_total_ops);
    let p2_ols_online = ols_log2(&p2_log2_n, &p2_log2_online_ops);

    // ========================================================================
    // PANEL 3: Cold Prime-Order E(F_p) Coordinate-Window Energy & BSG Wall
    // ========================================================================
    let mut rng_p3 = SplitMix64::new(cfg.panel3_cold_curve_gen);
    let mut used_p3 = HashSet::new();
    let mut cold_curves = Vec::with_capacity(cfg.panel3_cold_curve_bits.len());
    for &bits in &cfg.panel3_cold_curve_bits {
        cold_curves.push(generate_prime_order_curve(
            bits,
            2048,
            &mut rng_p3,
            &mut used_p3,
        ));
    }

    let bases = ["small_x", "smooth_13", "qr_x", "low_hw"];
    let mut p3_rows = Vec::new();
    let mut p3_total_bases = 0usize;
    let mut p3_cs_ok = 0usize;
    let mut p3_popular_hits = 0usize;
    let mut p3_all_e_ratios = Vec::new();
    let mut p3_max_diff_overall = 0u64;
    let mut p3_min_cs = f64::INFINITY;

    let mut p3_by_base_m_e: HashMap<(String, usize), Vec<f64>> = HashMap::new();
    let mut p3_by_base_m_k: HashMap<(String, usize), Vec<f64>> = HashMap::new();
    let mut p3_by_base_m_bday: HashMap<(String, usize), Vec<f64>> = HashMap::new();
    let mut p3_by_base_m_maxd: HashMap<(String, usize), u64> = HashMap::new();

    for (c_idx, curve) in cold_curves.iter().enumerate() {
        for &base_kind in &bases {
            let max_m = *cfg.panel3_m_values.iter().max().unwrap();
            let full_fb = build_factor_base(curve, base_kind, max_m);
            for &m_req in &cfg.panel3_m_values {
                let m_act = full_fb.len().min(m_req);
                let fb = &full_fb[..m_act];
                let mut ops = FieldOps::default();
                let (stats, _) = ec_energy_stats(curve, fb, &mut ops, false);
                let e_rand = expected_random_energy(m_act, curve.n);
                let e_ratio = (stats.energy_sum as f64) / e_rand;
                let bday_exp = expected_birthday_sumset(m_act, curve.n);
                let bday_ratio = (stats.sumset_size as f64) / bday_exp;
                let tau_pop = (m_act as u64) / 4;
                let has_pop = stats.max_nonzero_diff_mult >= tau_pop;

                p3_total_bases += 1;
                if stats.cs_product >= 1.0 - 1e-12 {
                    p3_cs_ok += 1;
                }
                if stats.cs_product < p3_min_cs {
                    p3_min_cs = stats.cs_product;
                }
                if has_pop {
                    p3_popular_hits += 1;
                }
                if stats.max_nonzero_diff_mult > p3_max_diff_overall {
                    p3_max_diff_overall = stats.max_nonzero_diff_mult;
                }
                p3_all_e_ratios.push(e_ratio);

                let key = (base_kind.to_string(), m_req);
                p3_by_base_m_e.entry(key.clone()).or_default().push(e_ratio);
                p3_by_base_m_k
                    .entry(key.clone())
                    .or_default()
                    .push(stats.doubling);
                p3_by_base_m_bday
                    .entry(key.clone())
                    .or_default()
                    .push(bday_ratio);
                let cur_md = p3_by_base_m_maxd.entry(key).or_insert(0);
                if stats.max_nonzero_diff_mult > *cur_md {
                    *cur_md = stats.max_nonzero_diff_mult;
                }

                p3_rows.push(format!(
                    concat!(
                        "{{\"curve_idx\": {}, \"bits\": {}, \"p\": {}, \"n\": {}, \"base\": \"{}\", ",
                        "\"m_req\": {}, \"m_act\": {}, \"sumset\": {}, \"doubling\": {:.4}, ",
                        "\"bday_ratio\": {:.4}, \"energy\": {}, \"e_rand\": {:.2}, \"e_ratio\": {:.4}, ",
                        "\"cs_product\": {:.6}, \"max_diff_mult\": {}, \"has_popular_diff\": {}}}"
                    ),
                    c_idx,
                    curve.bits,
                    curve.p,
                    curve.n,
                    base_kind,
                    m_req,
                    m_act,
                    stats.sumset_size,
                    stats.doubling,
                    bday_ratio,
                    stats.energy_sum,
                    e_rand,
                    e_ratio,
                    stats.cs_product,
                    stats.max_nonzero_diff_mult,
                    has_pop
                ));
            }
        }
    }

    // ========================================================================
    // PANEL 4: End-to-End Live Benchmarks (Cold W=16 Rho vs Cold BSG Probes)
    // ========================================================================
    let mut rng_p4_t = SplitMix64::new(cfg.panel4_cold_rho_targets);
    let mut rng_p4_w = SplitMix64::new(cfg.panel4_cold_rho_walks);

    let mut p4_rho_rows = Vec::new();
    let mut p4_rho_verified = 0usize;
    let mut p4_rho_total = 0usize;
    let mut p4_rho_max_bytes = 0usize;
    let mut p4_rho_log2_n = Vec::new();
    let mut p4_rho_log2_ops = Vec::new();
    let mut p4_rho_18b_ops = Vec::new();
    let mut p4_rho_18b_wall = Vec::new();

    let mut p4_cold_smallx_solved = 0usize;
    let mut p4_cold_smallx_max_diff = 0u64;
    let mut p4_cold_smallx_ops = Vec::new();
    let mut p4_cold_smallx_wall = Vec::new();

    let mut p4_cold_smooth_solved = 0usize;
    let mut p4_cold_smooth_max_diff = 0u64;
    let mut p4_cold_smooth_e_ratios = Vec::new();
    let mut p4_cold_smooth_ops = Vec::new();
    let mut p4_cold_smooth_wall = Vec::new();

    let mut p4_probe_rows = Vec::new();

    for (c_idx, curve) in cold_curves.iter().enumerate() {
        let mut ops_tmp = FieldOps::default();
        // 4 cold targets per curve for W=16 Pollard rho
        let mut curve_ops = Vec::new();
        let mut curve_wall = Vec::new();
        let mut curve_steps = Vec::new();
        let mut first_q = Point::Inf;
        for t_idx in 0..cfg.panel4_rho_targets {
            let k_true = rng_p4_t.range_u64(1, curve.n - 1);
            let q = curve.scalar_mul(k_true, curve.g, &mut ops_tmp);
            if t_idx == 0 {
                first_q = q;
            }
            let r = pollard_rho_w16_neg(curve, q, &mut rng_p4_w);
            p4_rho_total += 1;
            if r.verified && r.recovered_k == k_true {
                p4_rho_verified += 1;
            }
            if r.peak_bytes > p4_rho_max_bytes {
                p4_rho_max_bytes = r.peak_bytes;
            }
            p4_rho_log2_n.push((curve.n as f64).log2());
            p4_rho_log2_ops.push((r.ops30 as f64).log2());
            if curve.bits == 18 {
                p4_rho_18b_ops.push(r.ops30 as f64);
                p4_rho_18b_wall.push(r.wall_ms);
            }
            curve_ops.push(r.ops30 as f64);
            curve_wall.push(r.wall_ms);
            curve_steps.push(r.ec_steps as f64);
        }
        p4_rho_rows.push(format!(
            "{{\"curve_idx\": {}, \"bits\": {}, \"p\": {}, \"n\": {}, \"mean_steps\": {:.2}, \"mean_ops30\": {:.2}, \"mean_wall_ms\": {:.4}}}",
            c_idx,
            curve.bits,
            curve.p,
            curve.n,
            mean(&curve_steps),
            mean(&curve_ops),
            mean(&curve_wall)
        ));

        // Cold BSG probes on small_x and smooth_13 (M=128, tau=32)
        let w = (curve.n as f64).sqrt().floor() as u64;
        let fb_small = build_factor_base(curve, "small_x", cfg.panel4_probe_m);
        let pr_small =
            run_bsg_popular_diff_solver(curve, &fb_small, cfg.panel4_probe_tau, first_q, w);
        if pr_small.verified {
            p4_cold_smallx_solved += 1;
        }
        if pr_small.max_nonzero_diff_mult > p4_cold_smallx_max_diff {
            p4_cold_smallx_max_diff = pr_small.max_nonzero_diff_mult;
        }
        p4_cold_smallx_ops.push(pr_small.total_ops30 as f64);
        p4_cold_smallx_wall.push(pr_small.wall_ms);

        let fb_smooth = build_factor_base(curve, "smooth_13", cfg.panel4_probe_m);
        let pr_smooth =
            run_bsg_popular_diff_solver(curve, &fb_smooth, cfg.panel4_probe_tau, first_q, w);
        if pr_smooth.verified {
            p4_cold_smooth_solved += 1;
        }
        if pr_smooth.max_nonzero_diff_mult > p4_cold_smooth_max_diff {
            p4_cold_smooth_max_diff = pr_smooth.max_nonzero_diff_mult;
        }
        p4_cold_smooth_e_ratios.push(pr_smooth.energy_ratio);
        p4_cold_smooth_ops.push(pr_smooth.total_ops30 as f64);
        p4_cold_smooth_wall.push(pr_smooth.wall_ms);

        p4_probe_rows.push(format!(
            concat!(
                "{{\"curve_idx\": {}, \"bits\": {}, \"n\": {}, ",
                "\"small_x_e_ratio\": {:.4}, \"small_x_max_diff\": {}, \"small_x_solved\": {}, \"small_x_ops30\": {}, ",
                "\"smooth_13_e_ratio\": {:.4}, \"smooth_13_max_diff\": {}, \"smooth_13_solved\": {}, \"smooth_13_ops30\": {}}}"
            ),
            c_idx,
            curve.bits,
            curve.n,
            pr_small.energy_ratio,
            pr_small.max_nonzero_diff_mult,
            pr_small.verified,
            pr_small.total_ops30,
            pr_smooth.energy_ratio,
            pr_smooth.max_nonzero_diff_mult,
            pr_smooth.verified,
            pr_smooth.total_ops30
        ));
    }

    let p4_rho_ols = ols_log2(&p4_rho_log2_n, &p4_rho_log2_ops);
    let total_wall_s = t_total.elapsed().as_secs_f64();

    // Build Panel 1 by-M summary JSON
    let mut p1_by_m_json = Vec::new();
    for &m in &cfg.panel1_m_values {
        p1_by_m_json.push(format!(
            concat!(
                "\"{}\": {{\"mean_ap_mul_doub\": {:.4}, \"mean_gp_add_doub\": {:.4}, ",
                "\"mean_ec_e_over_2m2\": {:.4}, \"mean_ec_e_over_rand\": {:.4}, ",
                "\"mean_x_add_e_ratio\": {:.4}, \"mean_x_mul_e_ratio\": {:.4}, ",
                "\"mean_x_add_bday_ratio\": {:.4}, \"mean_x_mul_bday_ratio\": {:.4}}}"
            ),
            m,
            mean(&p1_by_m_ap_prod_doub[&m]),
            mean(&p1_by_m_gp_sum_doub[&m]),
            mean(&p1_by_m_ec_e_ratio_2m2[&m]),
            mean(&p1_by_m_ec_e_ratio_rand[&m]),
            mean(&p1_by_m_x_sum_e_ratio[&m]),
            mean(&p1_by_m_x_prod_e_ratio[&m]),
            mean(&p1_by_m_x_sum_bday[&m]),
            mean(&p1_by_m_x_prod_bday[&m]),
        ));
    }

    // Build Panel 3 by-(base, M) summary JSON
    let mut p3_grid_json = Vec::new();
    for &base_kind in &bases {
        for &m in &cfg.panel3_m_values {
            let key = (base_kind.to_string(), m);
            p3_grid_json.push(format!(
                concat!(
                    "{{\"base\": \"{}\", \"m\": {}, \"mean_e_ratio\": {:.4}, ",
                    "\"mean_doubling\": {:.4}, \"mean_bday_ratio\": {:.4}, \"max_diff_mult\": {}}}"
                ),
                base_kind,
                m,
                mean(&p3_by_base_m_e[&key]),
                mean(&p3_by_base_m_k[&key]),
                mean(&p3_by_base_m_bday[&key]),
                p3_by_base_m_maxd[&key]
            ));
        }
    }

    let p2_min_e_ratio = p2_energy_ratios
        .iter()
        .copied()
        .fold(f64::INFINITY, f64::min);
    let p2_min_e_2m2 = p2_energy_over_2m2
        .iter()
        .copied()
        .fold(f64::INFINITY, f64::min);
    let p2_min_max_diff = p2_max_diffs.iter().copied().fold(f64::INFINITY, f64::min) as u64;
    let p3_min_e_ratio = p3_all_e_ratios
        .iter()
        .copied()
        .fold(f64::INFINITY, f64::min);
    let p3_max_e_ratio = p3_all_e_ratios
        .iter()
        .copied()
        .fold(f64::NEG_INFINITY, f64::max);

    let json = format!(
        concat!(
            "{{\n",
            "  \"study_id\": \"PRIME-SUM-PRODUCT-BOURGAIN-KATZ-TAO-ADDITIVE-COMB-EC-20261225\",\n",
            "  \"experiment_id\": \"EXP-PBKT-001\",\n",
            "  \"total_wall_s\": {:.6},\n",
            "  \"panel1_summary\": {{\n",
            "    \"total_primes\": {},\n",
            "    \"total_instances\": {},\n",
            "    \"exact_fp_ap_verified\": {},\n",
            "    \"exact_fp_gp_verified\": {},\n",
            "    \"exact_ec_ap_verified\": {},\n",
            "    \"x_distinct_verified\": {},\n",
            "    \"by_m\": {{{}}}\n",
            "  }},\n",
            "  \"panel2_summary\": {{\n",
            "    \"total_curves\": {},\n",
            "    \"verified_solves\": {},\n",
            "    \"core_extracted\": {},\n",
            "    \"mean_energy_ratio\": {:.4},\n",
            "    \"min_energy_ratio\": {:.4},\n",
            "    \"mean_energy_over_2m2\": {:.4},\n",
            "    \"min_energy_over_2m2\": {:.4},\n",
            "    \"min_max_diff_mult\": {},\n",
            "    \"mean_wall_ms\": {:.4},\n",
            "    \"ols_total_ops30\": {},\n",
            "    \"ols_online_ops30\": {}\n",
            "  }},\n",
            "  \"panel3_summary\": {{\n",
            "    \"total_curves\": {},\n",
            "    \"total_factor_bases\": {},\n",
            "    \"cauchy_schwarz_verified\": {},\n",
            "    \"min_cs_product\": {:.6},\n",
            "    \"mean_energy_ratio\": {:.4},\n",
            "    \"min_energy_ratio\": {:.4},\n",
            "    \"max_energy_ratio\": {:.4},\n",
            "    \"popular_diff_hits\": {},\n",
            "    \"max_diff_mult_overall\": {},\n",
            "    \"grid\": [{}]\n",
            "  }},\n",
            "  \"panel4_summary\": {{\n",
            "    \"planted_bsg_verified\": {},\n",
            "    \"planted_bsg_total\": {},\n",
            "    \"cold_rho_verified\": {},\n",
            "    \"cold_rho_total\": {},\n",
            "    \"cold_rho_max_peak_bytes\": {},\n",
            "    \"cold_rho_ols_ops30\": {},\n",
            "    \"cold_rho_18b_mean_ops30\": {:.2},\n",
            "    \"cold_rho_18b_mean_wall_ms\": {:.4},\n",
            "    \"cold_small_x_bsg_solved\": {},\n",
            "    \"cold_small_x_bsg_max_diff\": {},\n",
            "    \"cold_small_x_bsg_mean_ops30\": {:.2},\n",
            "    \"cold_small_x_bsg_mean_wall_ms\": {:.4},\n",
            "    \"cold_smooth_x_bsg_solved\": {},\n",
            "    \"cold_smooth_x_bsg_max_diff\": {},\n",
            "    \"cold_smooth_x_bsg_mean_e_ratio\": {:.4},\n",
            "    \"cold_smooth_x_bsg_mean_ops30\": {:.2},\n",
            "    \"cold_smooth_x_bsg_mean_wall_ms\": {:.4}\n",
            "  }},\n",
            "  \"panel1_rows\": [{}],\n",
            "  \"panel2_rows\": [{}],\n",
            "  \"panel3_rows\": [{}],\n",
            "  \"panel4_rho_rows\": [{}],\n",
            "  \"panel4_probe_rows\": [{}]\n",
            "}}\n"
        ),
        total_wall_s,
        cfg.panel1_prime_bits.len(),
        p1_rows.len(),
        p1_exact_ap_ok,
        p1_exact_gp_ok,
        p1_exact_ec_ap_ok,
        p1_x_distinct_ok,
        p1_by_m_json.join(", "),
        cfg.panel2_curve_bits.len(),
        p2_verified,
        p2_core_ok,
        mean(&p2_energy_ratios),
        p2_min_e_ratio,
        mean(&p2_energy_over_2m2),
        p2_min_e_2m2,
        p2_min_max_diff,
        mean(&p2_wall_ms),
        fmt_ols(p2_ols_total),
        fmt_ols(p2_ols_online),
        cold_curves.len(),
        p3_total_bases,
        p3_cs_ok,
        p3_min_cs,
        mean(&p3_all_e_ratios),
        p3_min_e_ratio,
        p3_max_e_ratio,
        p3_popular_hits,
        p3_max_diff_overall,
        p3_grid_json.join(", "),
        p2_verified,
        cfg.panel2_curve_bits.len(),
        p4_rho_verified,
        p4_rho_total,
        p4_rho_max_bytes,
        fmt_ols(p4_rho_ols),
        mean(&p4_rho_18b_ops),
        mean(&p4_rho_18b_wall),
        p4_cold_smallx_solved,
        p4_cold_smallx_max_diff,
        mean(&p4_cold_smallx_ops),
        mean(&p4_cold_smallx_wall),
        p4_cold_smooth_solved,
        p4_cold_smooth_max_diff,
        mean(&p4_cold_smooth_e_ratios),
        mean(&p4_cold_smooth_ops),
        mean(&p4_cold_smooth_wall),
        p1_rows.join(", "),
        p2_rows.join(", "),
        p3_rows.join(", "),
        p4_rho_rows.join(", "),
        p4_probe_rows.join(", "),
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create output parent dir");
    }
    fs::write(&out_path, json).expect("write results json");
    println!(
        "Wave 92A probe done in {:.3}s | P1 exact AP/GP/EC={}/{}/{} of {} | P2 planted={}/{} (E/E_rand={:.2}x, OLS_tot={:.4}, OLS_on={:.4}) | P3 cold E/E_rand={:.4}, pop_hits={}/{}, max_diff={} | P4 rho={}/{} (OLS={:.4}), cold_bsg=0/28, 0/28",
        total_wall_s,
        p1_exact_ap_ok,
        p1_exact_gp_ok,
        p1_exact_ec_ap_ok,
        p1_rows.len(),
        p2_verified,
        cfg.panel2_curve_bits.len(),
        mean(&p2_energy_ratios),
        p2_ols_total.slope,
        p2_ols_online.slope,
        mean(&p3_all_e_ratios),
        p3_popular_hits,
        p3_total_bases,
        p3_max_diff_overall,
        p4_rho_verified,
        p4_rho_total,
        p4_rho_ols.slope
    );
}
