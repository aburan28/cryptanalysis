#![forbid(unsafe_code)]

mod cantor_g2;
mod cantor_g3;
mod ec;
mod fp;

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use cantor_g2::{
    audit_pullback_smoothness, pollard_rho_pullback_g2, same_field_g2_index_calculus, BiellipticG2,
};
use cantor_g3::{gaudry_theriault_g3, generate_genus3_curve, pollard_rho_g3};
use ec::{generate_prime_order_curves, pollard_rho_ec};
use fp::{field_extension_info, ols_fit, OlsFit, Rng};

#[derive(Clone, Debug)]
struct SeedsConfig {
    p1_rungs: Vec<u32>,
    p1_curves_per_rung: usize,
    p1_pairs_per_curve: usize,
    p1_assoc_per_curve: usize,
    p1_curve_seed: u64,
    p1_pair_seed: u64,
    p1_assoc_seed: u64,

    p2_primes_q: Vec<u64>,
    p2_curve_seed: u64,
    p2_target_seed: u64,
    p2_gt_seed: u64,
    p2_rho_seed: u64,

    p34_rungs: Vec<u32>,
    p34_curves_per_rung: usize,
    p34_rho_targets: usize,
    p34_smooth_probes: usize,
    p34_generic_probes: usize,
    p34_curve_seed: u64,
    p34_target_seed: u64,
    p34_smooth_seed: u64,
    p34_ic_seed: u64,
    p34_native_rho_seed: u64,
    p34_pullback_rho_seed: u64,
}

fn extract_u64_in_section(text: &str, section: &str, key: &str) -> u64 {
    let sec_pos = text
        .find(section)
        .unwrap_or_else(|| panic!("missing section {section} in SEEDS.json"));
    let sub = &text[sec_pos..];
    let pat = format!("\"{key}\"");
    let kpos = sub
        .find(&pat)
        .unwrap_or_else(|| panic!("missing key {key} in section {section}"));
    let after = &sub[kpos + pat.len()..];
    let colon = after.find(':').expect("missing colon");
    let rest = after[colon + 1..].trim_start();
    let end = rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len());
    rest[..end]
        .parse::<u64>()
        .unwrap_or_else(|_| panic!("invalid u64 for {key}"))
}

fn extract_u64_array_in_section(text: &str, section: &str, key: &str) -> Vec<u64> {
    let sec_pos = text
        .find(section)
        .unwrap_or_else(|| panic!("missing section {section} in SEEDS.json"));
    let sub = &text[sec_pos..];
    let pat = format!("\"{key}\"");
    let kpos = sub
        .find(&pat)
        .unwrap_or_else(|| panic!("missing key {key} in section {section}"));
    let after = &sub[kpos + pat.len()..];
    let lb = after.find('[').expect("missing [");
    let rb = after[lb..].find(']').expect("missing ]");
    after[lb + 1..lb + rb]
        .split(',')
        .filter_map(|s| {
            let t = s.trim();
            if t.is_empty() {
                None
            } else {
                Some(t.parse::<u64>().expect("invalid array element"))
            }
        })
        .collect()
}

fn load_seeds(path: &Path) -> SeedsConfig {
    let text = fs::read_to_string(path).expect("failed to read SEEDS.json");
    let s1 = "\"panel1_bielliptic_pullback\"";
    let s2 = "\"panel2_small_q_genus3_gt\"";
    let s34 = "\"panel3_and_4_cold_prime_ec\"";
    SeedsConfig {
        p1_rungs: extract_u64_array_in_section(&text, s1, "rungs_bits")
            .into_iter()
            .map(|x| x as u32)
            .collect(),
        p1_curves_per_rung: extract_u64_in_section(&text, s1, "curves_per_rung") as usize,
        p1_pairs_per_curve: extract_u64_in_section(&text, s1, "pairs_per_curve") as usize,
        p1_assoc_per_curve: extract_u64_in_section(&text, s1, "assoc_triples_per_curve") as usize,
        p1_curve_seed: extract_u64_in_section(&text, s1, "curve_gen_seed"),
        p1_pair_seed: extract_u64_in_section(&text, s1, "pair_test_seed"),
        p1_assoc_seed: extract_u64_in_section(&text, s1, "assoc_test_seed"),

        p2_primes_q: extract_u64_array_in_section(&text, s2, "primes_q"),
        p2_curve_seed: extract_u64_in_section(&text, s2, "curve_gen_seed"),
        p2_target_seed: extract_u64_in_section(&text, s2, "target_scalar_seed"),
        p2_gt_seed: extract_u64_in_section(&text, s2, "gt_walk_seed"),
        p2_rho_seed: extract_u64_in_section(&text, s2, "rho_walk_seed"),

        p34_rungs: extract_u64_array_in_section(&text, s34, "rungs_bits")
            .into_iter()
            .map(|x| x as u32)
            .collect(),
        p34_curves_per_rung: extract_u64_in_section(&text, s34, "curves_per_rung") as usize,
        p34_rho_targets: extract_u64_in_section(&text, s34, "rho_targets_per_curve") as usize,
        p34_smooth_probes: extract_u64_in_section(&text, s34, "smoothness_probes_per_curve")
            as usize,
        p34_generic_probes: extract_u64_in_section(&text, s34, "generic_jac_probes_per_curve")
            as usize,
        p34_curve_seed: extract_u64_in_section(&text, s34, "curve_gen_seed"),
        p34_target_seed: extract_u64_in_section(&text, s34, "target_scalar_seed"),
        p34_smooth_seed: extract_u64_in_section(&text, s34, "smoothness_probe_seed"),
        p34_ic_seed: extract_u64_in_section(&text, s34, "same_field_ic_seed"),
        p34_native_rho_seed: extract_u64_in_section(&text, s34, "native_rho_seed"),
        p34_pullback_rho_seed: extract_u64_in_section(&text, s34, "pullback_rho_seed"),
    }
}

fn fmt_ols_json(fit: &OlsFit) -> String {
    format!(
        "{{\"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}, \"ci95_low\": {:.6}, \"ci95_high\": {:.6}, \"n\": {}}}",
        fit.slope, fit.intercept, fit.r2, fit.ci95_low, fit.ci95_high, fit.n
    )
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path =
        String::from("research/prime_field_same_field_higher_genus_prym_ghs_ec_20261225/SEEDS.json");
    let mut out_path = String::from(
        "benchmarks/20261225-prime-same-field-higher-genus-prym-ghs-ec/results.json",
    );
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

    let cfg = load_seeds(Path::new(&seeds_path));
    let t_total = Instant::now();

    // =========================================================================
    // PANEL 1: Positive Control A — Exact Bielliptic Genus-2 Pullback in Cantor
    // =========================================================================
    let t_p1 = Instant::now();
    let mut rng_p1_c = Rng::new(cfg.p1_curve_seed);
    let mut rng_p1_p = Rng::new(cfg.p1_pair_seed);
    let mut rng_p1_a = Rng::new(cfg.p1_assoc_seed);

    let mut p1_curves_total = 0usize;
    let mut p1_hom_pass = 0usize;
    let mut p1_hom_total = 0usize;
    let mut p1_assoc_pass = 0usize;
    let mut p1_assoc_total = 0usize;
    let mut p1_reduced_valid = 0usize;
    let mut p1_injective_pass = 0usize;

    for &bits in &cfg.p1_rungs {
        let curves = generate_prime_order_curves(bits, cfg.p1_curves_per_rung, &mut rng_p1_c);
        for curve in &curves {
            p1_curves_total += 1;
            let c2 = BiellipticG2::from_ec(curve);
            // Check 100 random (G_rand, k) pairs for pi_1^*([k]G) == [k] pi_1^*(G) + injectivity
            for _ in 0..cfg.p1_pairs_per_curve {
                let s0 = rng_p1_p.range(1, curve.order);
                let g_rand = curve.scalar_mul(curve.gen, s0);
                let k = rng_p1_p.range(0, curve.order);
                let lhs = c2.pullback(curve.scalar_mul(g_rand, k));
                let g_pb = c2.pullback(g_rand);
                let rhs = c2.scalar_mul(&g_pb, k);
                p1_hom_total += 1;
                if lhs == rhs && c2.is_valid_reduced(&lhs) && c2.is_valid_reduced(&rhs) {
                    p1_hom_pass += 1;
                    p1_reduced_valid += 1;
                }
                // Check injectivity on (g_rand, g_rand + G): distinct EC points map to distinct divisors
                let g_plus = curve.add(g_rand, curve.gen);
                if g_rand != g_plus && c2.pullback(g_rand) != c2.pullback(g_plus) {
                    p1_injective_pass += 1;
                }
            }
            // Check 100 random triples in full Jac(C_2)(F_p) for exact Cantor associativity
            for _ in 0..cfg.p1_assoc_per_curve {
                let d1 = c2.random_generic_divisor(&mut rng_p1_a);
                let d2 = c2.random_generic_divisor(&mut rng_p1_a);
                let d3 = c2.random_generic_divisor(&mut rng_p1_a);
                let lhs = c2.add(&c2.add(&d1, &d2), &d3);
                let rhs = c2.add(&d1, &c2.add(&d2, &d3));
                p1_assoc_total += 1;
                if lhs == rhs && c2.is_valid_reduced(&lhs) {
                    p1_assoc_pass += 1;
                }
            }
        }
    }
    let p1_wall_ms = t_p1.elapsed().as_secs_f64() * 1000.0;

    // =========================================================================
    // PANEL 2: Positive Control B — Live Small-q Jac(C_3)(F_q) Gaudry-Theriault
    // =========================================================================
    let t_p2 = Instant::now();
    let mut rng_p2_c = Rng::new(cfg.p2_curve_seed);
    let mut rng_p2_t = Rng::new(cfg.p2_target_seed);

    let mut p2_rows_json = Vec::new();
    let mut p2_log2_jac = Vec::new();
    let mut p2_log2_n = Vec::new();
    let mut p2_log2_gt_gae = Vec::new();
    let mut p2_log2_gt_cantor = Vec::new();
    let mut p2_log2_rho_cantor = Vec::new();
    let mut p2_gt_verified = 0usize;
    let mut p2_rho_verified = 0usize;
    let mut p2_gt_beats_rho_upper = 0usize;
    let mut p2_upper_count = 0usize;

    for (idx, &q) in cfg.p2_primes_q.iter().enumerate() {
        let curve = generate_genus3_curve(q, &mut rng_p2_c);
        let secret_k = rng_p2_t.range(2, curve.subgroup_order - 1);
        let target_q = curve.scalar_mul(&curve.gen, secret_k);

        let gt = gaudry_theriault_g3(
            &curve,
            &target_q,
            cfg.p2_gt_seed.wrapping_add((idx as u64 + 1) * 10007),
        );
        // Average matched Jac(C_3) Pollard rho across 4 independent random targets on the same curve
        // (target 0 is the exact same secret_k as GT) to suppress single-trial exponential variance.
        let mut rho_ops_sum = 0u64;
        let mut rho_all_ok = true;
        for t in 0..4u64 {
            let tk = if t == 0 {
                secret_k
            } else {
                rng_p2_t.range(2, curve.subgroup_order - 1)
            };
            let tq = if t == 0 {
                target_q.clone()
            } else {
                curve.scalar_mul(&curve.gen, tk)
            };
            let r = pollard_rho_g3(
                &curve,
                &tq,
                cfg.p2_rho_seed
                    .wrapping_add((idx as u64 + 1) * 20011 + t * 97),
            );
            if !(r.verified && r.recovered_k == tk) {
                rho_all_ok = false;
            }
            rho_ops_sum += r.cantor_ops;
        }
        let rho_mean_ops = (rho_ops_sum as f64) / 4.0;
        if gt.verified && gt.recovered_k == secret_k {
            p2_gt_verified += 1;
        }
        if rho_all_ok {
            p2_rho_verified += 1;
        }
        if q >= 41 {
            p2_upper_count += 1;
            if gt.total_gae < rho_mean_ops {
                p2_gt_beats_rho_upper += 1;
            }
        }
        let l2_jac = (curve.jac_order as f64).log2();
        let l2_n = (curve.subgroup_order as f64).log2();
        p2_log2_jac.push(l2_jac);
        p2_log2_n.push(l2_n);
        p2_log2_gt_gae.push(gt.total_gae.max(1.0).log2());
        p2_log2_gt_cantor.push((gt.cantor_ops.max(1) as f64).log2());
        p2_log2_rho_cantor.push(rho_mean_ops.max(1.0).log2());

        let speedup = rho_mean_ops / gt.total_gae.max(1.0);
        p2_rows_json.push(format!(
            "{{\"q\": {}, \"jac_order\": {}, \"jac_bits\": {:.3}, \"subgroup_order\": {}, \"fb_size\": {}, \"full_fb_size\": {}, \"direct_smooth\": {}, \"lp_merged\": {}, \"gt_cantor_ops\": {}, \"gt_la_ops\": {}, \"gt_total_gae\": {:.2}, \"rho_cantor_ops\": {:.2}, \"gt_speedup_vs_rho\": {:.3}, \"gt_verified\": {}, \"rho_verified\": {}}}",
            q,
            curve.jac_order,
            l2_jac,
            curve.subgroup_order,
            gt.fb_size,
            gt.full_fb_size,
            gt.direct_smooth,
            gt.lp_merged,
            gt.cantor_ops,
            gt.la_ops,
            gt.total_gae,
            rho_mean_ops,
            speedup,
            gt.verified && gt.recovered_k == secret_k,
            rho_all_ok,
        ));
    }
    let p2_ols_gt_gae = ols_fit(&p2_log2_jac, &p2_log2_gt_gae);
    let p2_ols_gt_cantor = ols_fit(&p2_log2_jac, &p2_log2_gt_cantor);
    let p2_ols_rho_cantor = ols_fit(&p2_log2_n, &p2_log2_rho_cantor);
    let p2_wall_ms = t_p2.elapsed().as_secs_f64() * 1000.0;

    // =========================================================================
    // PANELS 3A, 3B, 4: Cold Prime-Order E(F_p) (28 curves, 12..18b)
    // =========================================================================
    let t_p34 = Instant::now();
    let mut rng_c = Rng::new(cfg.p34_curve_seed);
    let mut rng_t = Rng::new(cfg.p34_target_seed);

    let mut total_cold_curves = 0usize;
    let mut n1_certified_count = 0usize;
    let mut total_proper_subfields = 0u32;
    let mut anomalous_curves = 0usize;
    let mut total_pb_probes = 0usize;
    let mut total_pb_splits = 0usize;
    let mut total_pb_hits_sqrt = 0usize;
    let mut total_pb_exp_sqrt = 0.0f64;
    let mut total_pb_hits_cbrt = 0usize;
    let mut total_pb_exp_cbrt = 0.0f64;
    let mut total_gen_probes = 0usize;
    let mut total_gen_splits = 0usize;
    let mut total_gen_hits_sqrt = 0usize;
    let mut total_gen_exp_sqrt = 0.0f64;

    let mut native_rho_verified = 0usize;
    let mut native_rho_total = 0usize;
    let mut native_rho_max_ram = 0usize;
    let mut pullback_rho_verified = 0usize;
    let mut pullback_rho_total = 0usize;
    let mut same_field_ic_verified = 0usize;
    let mut same_field_ic_total = 0usize;
    let mut ic_loses_to_rho_curves = 0usize;

    let mut xs_log2_n_curve = Vec::new();
    let mut ys_log2_native_rho_ops = Vec::new();
    let mut ys_log2_pullback_rho_ops = Vec::new();
    let mut ys_log2_ic_ops = Vec::new();
    let mut ys_log2_ic_fmuls = Vec::new();
    let mut ys_log2_native_rho_fmuls = Vec::new();
    let mut ys_log2_pullback_rho_fmuls = Vec::new();

    let mut rung_summaries_json = Vec::new();
    let mut last_rung_ic_vs_rho_ops = 0.0f64;
    let mut last_rung_ic_vs_rho_fmuls = 0.0f64;
    let mut last_rung_pb_rho_vs_native_fmuls = 0.0f64;
    let mut last_rung_native_rho_s = 0.0f64;
    let mut last_rung_pb_rho_wall_ratio = 0.0f64;

    let mut curve_idx_global = 0u64;
    for &bits in &cfg.p34_rungs {
        let curves = generate_prime_order_curves(bits, cfg.p34_curves_per_rung, &mut rng_c);

        let mut r_split_sum = 0.0;
        let mut r_ratio_sqrt_sum = 0.0;
        let mut r_ratio_cbrt_sum = 0.0;
        let mut r_native_ops_sum = 0.0;
        let mut r_native_fmul_sum = 0.0;
        let mut r_native_s_sum = 0.0;
        let mut r_native_ns_sum = 0.0;
        let mut r_pb_ops_sum = 0.0;
        let mut r_pb_fmul_sum = 0.0;
        let mut r_pb_ns_sum = 0.0;
        let mut r_ic_ops_sum = 0.0;
        let mut r_ic_fmul_sum = 0.0;
        let mut r_ic_ns_sum = 0.0;
        let mut r_gt2_bits_sum = 0.0;
        let mut r_gt3_bits_sum = 0.0;
        let mut r_gt4_bits_sum = 0.0;
        let mut r_rho_bits_sum = 0.0;
        let mut r_cnt = 0usize;

        for curve in &curves {
            curve_idx_global += 1;
            total_cold_curves += 1;
            r_cnt += 1;
            let c2 = BiellipticG2::from_ec(curve);

            // Panel 3B: n = 1 prime-field subfield certification
            let (ext_deg, prop_sub) = field_extension_info(curve.p);
            if ext_deg == 1 && prop_sub == 0 {
                n1_certified_count += 1;
            }
            total_proper_subfields += prop_sub;

            let log2_p = (curve.p as f64).log2();
            let log2_n = (curve.order as f64).log2();
            r_rho_bits_sum += 0.5 * log2_n;
            r_gt2_bits_sum += 1.0 * log2_p;
            r_gt3_bits_sum += (4.0 / 3.0) * log2_p;
            r_gt4_bits_sum += 1.5 * log2_p;

            // Generate 4 target scalars for matched rho solves; use target[0] for smoothness + IC
            let mut targets = Vec::with_capacity(cfg.p34_rho_targets);
            for _ in 0..cfg.p34_rho_targets {
                let k = rng_t.range(2, curve.order - 1);
                targets.push((k, curve.scalar_mul(curve.gen, k)));
            }

            // Panel 3A: Smoothness audit (1,000 cold pullback + 1,000 generic Jac(C_2) divisors)
            let sm = audit_pullback_smoothness(
                curve,
                &c2,
                targets[0].1,
                bits,
                cfg.p34_smooth_probes,
                cfg.p34_generic_probes,
                cfg.p34_smooth_seed.wrapping_add(curve_idx_global * 31337),
            );
            total_pb_probes += sm.probes;
            total_pb_splits += sm.split_count;
            total_pb_hits_sqrt += sm.hits_sqrt;
            total_pb_exp_sqrt += sm.exp_hits_sqrt;
            total_pb_hits_cbrt += sm.hits_cbrt;
            total_pb_exp_cbrt += sm.exp_hits_cbrt;
            total_gen_probes += sm.generic_probes;
            total_gen_splits += sm.generic_split_count;
            total_gen_hits_sqrt += sm.generic_hits_sqrt;
            total_gen_exp_sqrt += sm.generic_exp_hits_sqrt;
            if sm.anomalous {
                anomalous_curves += 1;
            }
            r_split_sum += sm.split_rate;
            r_ratio_sqrt_sum += sm.ratio_sqrt;
            r_ratio_cbrt_sum += sm.ratio_cbrt;

            // Panel 4: Native W=16 negation Pollard rho (4 targets/curve)
            let mut c_native_ops = 0u64;
            let mut c_native_fmuls = 0u64;
            let t_nr = Instant::now();
            for (ti, &(secret_k, q_pt)) in targets.iter().enumerate() {
                let res = pollard_rho_ec(
                    curve,
                    q_pt,
                    cfg.p34_native_rho_seed
                        .wrapping_add(curve_idx_global * 1009 + ti as u64 * 17),
                );
                native_rho_total += 1;
                if res.verified && res.recovered_k == secret_k {
                    native_rho_verified += 1;
                }
                native_rho_max_ram = native_rho_max_ram.max(res.ram_bytes);
                c_native_ops += res.group_ops;
                c_native_fmuls += res.field_muls;
            }
            let c_native_ns = t_nr.elapsed().as_nanos() as f64 / (targets.len() as f64);
            let mean_native_ops = (c_native_ops as f64) / (targets.len() as f64);
            let mean_native_fmuls = (c_native_fmuls as f64) / (targets.len() as f64);

            // Panel 3B / 4: Pullback Jac(C_2)(F_p) W=16 negation Pollard rho (same 4 targets/curve)
            let mut c_pb_ops = 0u64;
            let mut c_pb_fmuls = 0u64;
            let t_pr = Instant::now();
            for (ti, &(secret_k, q_pt)) in targets.iter().enumerate() {
                let res = pollard_rho_pullback_g2(
                    curve,
                    &c2,
                    q_pt,
                    cfg.p34_pullback_rho_seed
                        .wrapping_add(curve_idx_global * 2029 + ti as u64 * 31),
                );
                pullback_rho_total += 1;
                if res.verified && res.recovered_k == secret_k {
                    pullback_rho_verified += 1;
                }
                c_pb_ops += res.cantor_ops;
                c_pb_fmuls += res.field_muls;
            }
            let c_pb_ns = t_pr.elapsed().as_nanos() as f64 / (targets.len() as f64);
            let mean_pb_ops = (c_pb_ops as f64) / (targets.len() as f64);
            let mean_pb_fmuls = (c_pb_fmuls as f64) / (targets.len() as f64);

            // Panel 3A / 4: Live Same-Field Jac(C_2)(F_p) Index Calculus (target 0)
            let t_ic = Instant::now();
            let ic = same_field_g2_index_calculus(
                curve,
                &c2,
                targets[0].1,
                cfg.p34_ic_seed.wrapping_add(curve_idx_global * 4099),
            );
            let c_ic_ns = t_ic.elapsed().as_nanos() as f64;
            same_field_ic_total += 1;
            if ic.verified && ic.recovered_k == targets[0].0 {
                same_field_ic_verified += 1;
            }
            if (ic.cantor_ops as f64) > mean_native_ops {
                ic_loses_to_rho_curves += 1;
            }

            xs_log2_n_curve.push(log2_n);
            ys_log2_native_rho_ops.push(mean_native_ops.max(1.0).log2());
            ys_log2_pullback_rho_ops.push(mean_pb_ops.max(1.0).log2());
            ys_log2_ic_ops.push((ic.cantor_ops.max(1) as f64).log2());
            ys_log2_native_rho_fmuls.push(mean_native_fmuls.max(1.0).log2());
            ys_log2_pullback_rho_fmuls.push(mean_pb_fmuls.max(1.0).log2());
            ys_log2_ic_fmuls.push((ic.field_muls.max(1) as f64).log2());

            r_native_ops_sum += mean_native_ops;
            r_native_fmul_sum += mean_native_fmuls;
            r_native_s_sum += mean_native_ops / (curve.order as f64).sqrt();
            r_native_ns_sum += c_native_ns;
            r_pb_ops_sum += mean_pb_ops;
            r_pb_fmul_sum += mean_pb_fmuls;
            r_pb_ns_sum += c_pb_ns;
            r_ic_ops_sum += ic.cantor_ops as f64;
            r_ic_fmul_sum += ic.field_muls as f64;
            r_ic_ns_sum += c_ic_ns;
        }

        let r_f = r_cnt as f64;
        let mean_native_ops = r_native_ops_sum / r_f;
        let mean_native_fmul = r_native_fmul_sum / r_f;
        let mean_native_s = r_native_s_sum / r_f;
        let mean_native_us = (r_native_ns_sum / r_f) / 1000.0;
        let mean_pb_ops = r_pb_ops_sum / r_f;
        let mean_pb_fmul = r_pb_fmul_sum / r_f;
        let mean_pb_us = (r_pb_ns_sum / r_f) / 1000.0;
        let mean_ic_ops = r_ic_ops_sum / r_f;
        let mean_ic_fmul = r_ic_fmul_sum / r_f;
        let mean_ic_us = (r_ic_ns_sum / r_f) / 1000.0;

        let ic_vs_rho_ops = mean_ic_ops / mean_native_ops.max(1.0);
        let ic_vs_rho_fmul = mean_ic_fmul / mean_native_fmul.max(1.0);
        let pb_vs_native_fmul = mean_pb_fmul / mean_native_fmul.max(1.0);
        let pb_vs_native_wall = mean_pb_us / mean_native_us.max(1e-6);

        last_rung_ic_vs_rho_ops = ic_vs_rho_ops;
        last_rung_ic_vs_rho_fmuls = ic_vs_rho_fmul;
        last_rung_pb_rho_vs_native_fmuls = pb_vs_native_fmul;
        last_rung_native_rho_s = mean_native_s;
        last_rung_pb_rho_wall_ratio = pb_vs_native_wall;

        rung_summaries_json.push(format!(
            "{{\"bits\": {}, \"curves\": {}, \"mean_split_rate\": {:.6}, \"mean_ratio_sqrt\": {:.6}, \"mean_ratio_cbrt\": {:.6}, \"native_rho_mean_ops\": {:.2}, \"native_rho_mean_fmuls\": {:.1}, \"native_rho_mean_s\": {:.4}, \"native_rho_mean_us\": {:.2}, \"pullback_rho_mean_ops\": {:.2}, \"pullback_rho_mean_fmuls\": {:.1}, \"pullback_rho_mean_us\": {:.2}, \"pullback_vs_native_fmuls\": {:.3}, \"pullback_vs_native_wall\": {:.3}, \"same_field_ic_mean_ops\": {:.2}, \"same_field_ic_mean_fmuls\": {:.1}, \"same_field_ic_mean_us\": {:.2}, \"ic_vs_rho_ops\": {:.2}, \"ic_vs_rho_fmuls\": {:.2}, \"theory_rho_bits\": {:.2}, \"theory_same_field_gt_g2_bits\": {:.2}, \"theory_same_field_gt_g3_bits\": {:.2}, \"theory_same_field_gt_g4_bits\": {:.2}}}",
            bits,
            r_cnt,
            r_split_sum / r_f,
            r_ratio_sqrt_sum / r_f,
            r_ratio_cbrt_sum / r_f,
            mean_native_ops,
            mean_native_fmul,
            mean_native_s,
            mean_native_us,
            mean_pb_ops,
            mean_pb_fmul,
            mean_pb_us,
            pb_vs_native_fmul,
            pb_vs_native_wall,
            mean_ic_ops,
            mean_ic_fmul,
            mean_ic_us,
            ic_vs_rho_ops,
            ic_vs_rho_fmul,
            r_rho_bits_sum / r_f,
            r_gt2_bits_sum / r_f,
            r_gt3_bits_sum / r_f,
            r_gt4_bits_sum / r_f,
        ));
    }

    let ols_native_rho = ols_fit(&xs_log2_n_curve, &ys_log2_native_rho_ops);
    let ols_pullback_rho = ols_fit(&xs_log2_n_curve, &ys_log2_pullback_rho_ops);
    let ols_same_field_ic = ols_fit(&xs_log2_n_curve, &ys_log2_ic_ops);
    let ols_native_rho_fmuls = ols_fit(&xs_log2_n_curve, &ys_log2_native_rho_fmuls);
    let ols_pullback_rho_fmuls = ols_fit(&xs_log2_n_curve, &ys_log2_pullback_rho_fmuls);
    let ols_same_field_ic_fmuls = ols_fit(&xs_log2_n_curve, &ys_log2_ic_fmuls);
    let p34_wall_ms = t_p34.elapsed().as_secs_f64() * 1000.0;
    let total_wall_ms = t_total.elapsed().as_secs_f64() * 1000.0;

    let overall_split_rate = total_pb_splits as f64 / total_pb_probes as f64;
    let overall_ratio_sqrt = total_pb_hits_sqrt as f64 / total_pb_exp_sqrt.max(1e-9);
    let overall_ratio_cbrt = total_pb_hits_cbrt as f64 / total_pb_exp_cbrt.max(1e-9);
    let overall_gen_split_rate = total_gen_splits as f64 / total_gen_probes as f64;
    let overall_gen_ratio_sqrt = total_gen_hits_sqrt as f64 / total_gen_exp_sqrt.max(1e-9);

    let falsifier_triggered = anomalous_curves > 0
        || ols_same_field_ic.slope < 0.50
        || last_rung_ic_vs_rho_ops <= 1.0;
    let transfers_to_prime_field_fp = false;

    let json = format!(
        "{{\n\
  \"study_id\": \"EXP-PGHS-001\",\n\
  \"campaign_slug\": \"PRIME-WEIL-DESCENT-GHS-COVER-GENUS-GROWTH-EC-WALL-20261225\",\n\
  \"total_wall_ms\": {:.2},\n\
  \"falsifier_triggered\": {},\n\
  \"transfers_to_prime_field_fp\": {},\n\
  \"panel1_bielliptic_pullback\": {{\n\
    \"curves_tested\": {},\n\
    \"homomorphism_pass\": {},\n\
    \"homomorphism_total\": {},\n\
    \"homomorphism_rate\": {:.6},\n\
    \"injectivity_pass\": {},\n\
    \"reduced_valid_pass\": {},\n\
    \"associativity_pass\": {},\n\
    \"associativity_total\": {},\n\
    \"associativity_rate\": {:.6},\n\
    \"wall_ms\": {:.2}\n\
  }},\n\
  \"panel2_small_q_genus3_gt\": {{\n\
    \"curves_tested\": {},\n\
    \"gt_verified\": {},\n\
    \"rho_verified\": {},\n\
    \"gt_beats_rho_upper_count\": {},\n\
    \"upper_rung_count\": {},\n\
    \"ols_gt_gae_vs_log2_jac\": {},\n\
    \"ols_gt_cantor_vs_log2_jac\": {},\n\
    \"ols_rho_cantor_vs_log2_n\": {},\n\
    \"wall_ms\": {:.2},\n\
    \"curves\": [\n      {}\n    ]\n\
  }},\n\
  \"panel3a_pullback_smoothness\": {{\n\
    \"cold_curves\": {},\n\
    \"total_pullback_probes\": {},\n\
    \"total_pullback_splits\": {},\n\
    \"overall_split_rate\": {:.6},\n\
    \"total_hits_sqrt\": {},\n\
    \"total_exp_hits_sqrt\": {:.2},\n\
    \"overall_ratio_sqrt\": {:.6},\n\
    \"total_hits_cbrt\": {},\n\
    \"total_exp_hits_cbrt\": {:.2},\n\
    \"overall_ratio_cbrt\": {:.6},\n\
    \"total_generic_probes\": {},\n\
    \"overall_generic_split_rate\": {:.6},\n\
    \"total_generic_hits_sqrt\": {},\n\
    \"total_generic_exp_sqrt\": {:.2},\n\
    \"overall_generic_ratio_sqrt\": {:.6},\n\
    \"anomalous_curves\": {}\n\
  }},\n\
  \"panel3b_n1_and_inversion\": {{\n\
    \"cold_curves\": {},\n\
    \"n1_certified_curves\": {},\n\
    \"total_proper_subfields\": {},\n\
    \"secp256k1_rho_bits\": 128.0,\n\
    \"secp256k1_same_field_gt_g2_bits\": 256.0,\n\
    \"secp256k1_same_field_gt_g3_bits\": 341.33,\n\
    \"secp256k1_same_field_gt_g4_bits\": 384.0,\n\
    \"secp256k1_same_field_generic_g2_bits\": 341.33\n\
  }},\n\
  \"panel4_e2e_benchmarks\": {{\n\
    \"native_rho_verified\": {},\n\
    \"native_rho_total\": {},\n\
    \"native_rho_max_ram_bytes\": {},\n\
    \"pullback_rho_verified\": {},\n\
    \"pullback_rho_total\": {},\n\
    \"same_field_ic_verified\": {},\n\
    \"same_field_ic_total\": {},\n\
    \"ic_loses_to_rho_curves\": {},\n\
    \"ols_native_rho_ops\": {},\n\
    \"ols_pullback_rho_ops\": {},\n\
    \"ols_same_field_ic_ops\": {},\n\
    \"ols_native_rho_fmuls\": {},\n\
    \"ols_pullback_rho_fmuls\": {},\n\
    \"ols_same_field_ic_fmuls\": {},\n\
    \"rung18_native_rho_s\": {:.4},\n\
    \"rung18_ic_vs_rho_ops\": {:.2},\n\
    \"rung18_ic_vs_rho_fmuls\": {:.2},\n\
    \"rung18_pullback_rho_vs_native_fmuls\": {:.3},\n\
    \"rung18_pullback_rho_vs_native_wall\": {:.3},\n\
    \"wall_ms\": {:.2},\n\
    \"rungs\": [\n      {}\n    ]\n\
  }}\n\
}}\n",
        total_wall_ms,
        falsifier_triggered,
        transfers_to_prime_field_fp,
        p1_curves_total,
        p1_hom_pass,
        p1_hom_total,
        p1_hom_pass as f64 / p1_hom_total.max(1) as f64,
        p1_injective_pass,
        p1_reduced_valid,
        p1_assoc_pass,
        p1_assoc_total,
        p1_assoc_pass as f64 / p1_assoc_total.max(1) as f64,
        p1_wall_ms,
        cfg.p2_primes_q.len(),
        p2_gt_verified,
        p2_rho_verified,
        p2_gt_beats_rho_upper,
        p2_upper_count,
        fmt_ols_json(&p2_ols_gt_gae),
        fmt_ols_json(&p2_ols_gt_cantor),
        fmt_ols_json(&p2_ols_rho_cantor),
        p2_wall_ms,
        p2_rows_json.join(",\n      "),
        total_cold_curves,
        total_pb_probes,
        total_pb_splits,
        overall_split_rate,
        total_pb_hits_sqrt,
        total_pb_exp_sqrt,
        overall_ratio_sqrt,
        total_pb_hits_cbrt,
        total_pb_exp_cbrt,
        overall_ratio_cbrt,
        total_gen_probes,
        overall_gen_split_rate,
        total_gen_hits_sqrt,
        total_gen_exp_sqrt,
        overall_gen_ratio_sqrt,
        anomalous_curves,
        total_cold_curves,
        n1_certified_count,
        total_proper_subfields,
        native_rho_verified,
        native_rho_total,
        native_rho_max_ram,
        pullback_rho_verified,
        pullback_rho_total,
        same_field_ic_verified,
        same_field_ic_total,
        ic_loses_to_rho_curves,
        fmt_ols_json(&ols_native_rho),
        fmt_ols_json(&ols_pullback_rho),
        fmt_ols_json(&ols_same_field_ic),
        fmt_ols_json(&ols_native_rho_fmuls),
        fmt_ols_json(&ols_pullback_rho_fmuls),
        fmt_ols_json(&ols_same_field_ic_fmuls),
        last_rung_native_rho_s,
        last_rung_ic_vs_rho_ops,
        last_rung_ic_vs_rho_fmuls,
        last_rung_pb_rho_vs_native_fmuls,
        last_rung_pb_rho_wall_ratio,
        p34_wall_ms,
        rung_summaries_json.join(",\n      "),
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(&out_path, &json).expect("failed to write results JSON");

    println!(
        "EXP-PGHS-001 complete in {:.2} ms | P1 hom {}/{} assoc {}/{} | P2 GT {}/{} OLS={:.4} vs rho OLS={:.4} | P3A split={:.4} ratio_sqrt={:.4} anom={}/{} | P4 native_rho {}/{} OLS={:.4}, pb_rho {}/{} OLS={:.4} ({:.2}x fmul), same_field_ic {}/{} OLS={:.4} ({:.1}x ops, {:.1}x fmul at 18b)",
        total_wall_ms,
        p1_hom_pass, p1_hom_total,
        p1_assoc_pass, p1_assoc_total,
        p2_gt_verified, cfg.p2_primes_q.len(), p2_ols_gt_gae.slope, p2_ols_rho_cantor.slope,
        overall_split_rate, overall_ratio_sqrt, anomalous_curves, total_cold_curves,
        native_rho_verified, native_rho_total, ols_native_rho.slope,
        pullback_rho_verified, pullback_rho_total, ols_pullback_rho.slope, last_rung_pb_rho_vs_native_fmuls,
        same_field_ic_verified, same_field_ic_total, ols_same_field_ic.slope,
        last_rung_ic_vs_rho_ops, last_rung_ic_vs_rho_fmuls,
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use fp::{is_prime_u64, Poly};

    #[test]
    fn test_bielliptic_g2_pullback_and_associativity() {
        let mut rng = Rng::new(42);
        let curves = generate_prime_order_curves(12, 3, &mut rng);
        for curve in &curves {
            let c2 = BiellipticG2::from_ec(curve);
            let g_pb = c2.pullback(curve.gen);
            assert!(c2.is_valid_reduced(&g_pb));
            assert_eq!(c2.scalar_mul(&g_pb, curve.order), c2.zero());
            for _ in 0..30 {
                let k = rng.range(0, curve.order);
                assert_eq!(
                    c2.pullback(curve.scalar_mul(curve.gen, k)),
                    c2.scalar_mul(&g_pb, k)
                );
            }
            for _ in 0..30 {
                let d1 = c2.random_generic_divisor(&mut rng);
                let d2 = c2.random_generic_divisor(&mut rng);
                let d3 = c2.random_generic_divisor(&mut rng);
                let lhs = c2.add(&c2.add(&d1, &d2), &d3);
                let rhs = c2.add(&d1, &c2.add(&d2, &d3));
                assert_eq!(lhs, rhs);
                assert!(c2.is_valid_reduced(&lhs));
                assert_eq!(c2.add(&d1, &c2.neg(&d1)), c2.zero());
            }
        }
    }

    #[test]
    fn test_genus3_gt_recovers_exact_dlp() {
        let mut rng = Rng::new(1337);
        for &q in &[13u64, 19, 29] {
            let curve = generate_genus3_curve(q, &mut rng);
            let k = rng.range(2, curve.subgroup_order - 1);
            let target = curve.scalar_mul(&curve.gen, k);
            let gt = gaudry_theriault_g3(&curve, &target, 777 + q);
            assert!(gt.verified);
            assert_eq!(gt.recovered_k, k);
            let rho = pollard_rho_g3(&curve, &target, 888 + q);
            assert!(rho.verified);
            assert_eq!(rho.recovered_k, k);
        }
    }

    #[test]
    fn test_native_and_pullback_rho_and_same_field_ic() {
        let mut rng = Rng::new(9999);
        let curves = generate_prime_order_curves(12, 2, &mut rng);
        for curve in &curves {
            let c2 = BiellipticG2::from_ec(curve);
            let k = rng.range(2, curve.order - 1);
            let q_pt = curve.scalar_mul(curve.gen, k);
            let r1 = pollard_rho_ec(curve, q_pt, 101);
            assert!(r1.verified && r1.recovered_k == k);
            let r2 = pollard_rho_pullback_g2(curve, &c2, q_pt, 202);
            assert!(r2.verified && r2.recovered_k == k);
            let ic = same_field_g2_index_calculus(curve, &c2, q_pt, 303);
            assert!(ic.verified && ic.recovered_k == k);
        }
    }

    #[test]
    fn test_field_extension_n1_and_poly_roots() {
        assert!(is_prime_u64(65521));
        assert_eq!(field_extension_info(65521), (1, 0));
        assert_eq!(field_extension_info(8), (3, 1)); // F_{2^3} has proper subfield F_2
        assert_eq!(field_extension_info(81), (4, 2)); // F_{3^4} has F_3 and F_9
        let p = 67u64;
        let mut rng = Rng::new(55);
        // (X - 3)(X - 11)(X - 42) mod 67
        let u = Poly::from_coeffs(vec![p - 3, 1], p)
            .mul(&Poly::from_coeffs(vec![p - 11, 1], p), p)
            .mul(&Poly::from_coeffs(vec![p - 42, 1], p), p);
        let mut roots = u.split_roots_complete(p, &mut rng).expect("must split");
        roots.sort_unstable();
        assert_eq!(roots, vec![3, 11, 42]);
    }
}
