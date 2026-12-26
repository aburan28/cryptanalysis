#![forbid(unsafe_code)]

use prime_galois_twist::*;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn parse_u64_field(json: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + needle.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end]
        .parse::<u64>()
        .unwrap_or_else(|e| panic!("failed parsing {key}: {e}"))
}

fn parse_f64_field(json: &str, key: &str) -> f64 {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + needle.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-'))
        .unwrap_or(after.len());
    after[..end]
        .parse::<f64>()
        .unwrap_or_else(|e| panic!("failed parsing {key}: {e}"))
}

fn parse_u32_array(json: &str, key: &str) -> Vec<u32> {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + needle.len()..];
    let open = rest.find('[').expect("missing [");
    let close = rest[open..].find(']').expect("missing ]");
    let inside = &rest[open + 1..open + close];
    inside
        .split(',')
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u32>().expect("bad u32 in array"))
        .collect()
}

fn ols_json(f: &OlsFit) -> String {
    format!(
        "{{\"slope\": {:.6}, \"intercept\": {:.6}, \"ci95_low\": {:.6}, \"ci95_high\": {:.6}, \"r2\": {:.6}, \"n\": {}}}",
        f.slope, f.intercept, f.ci95_low, f.ci95_high, f.r2, f.n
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
            other => panic!("unknown arg: {other}"),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty() && !out_path.is_empty(), "usage: --seeds <path> --out <path>");

    let t_total = Instant::now();
    let seeds_text = fs::read_to_string(&seeds_path).expect("read SEEDS.json");

    let s_p1_laws = parse_u64_field(&seeds_text, "panel1_twist_law_primes");
    let s_p1_curves = parse_u64_field(&seeds_text, "panel1_smooth_curves");
    let s_p1_targets = parse_u64_field(&seeds_text, "panel1_targets");
    let s_p1_rho = parse_u64_field(&seeds_text, "panel1_rho_walks");
    let s_p2_psi = parse_u64_field(&seeds_text, "panel2_psi_pairs");
    let s_p2_lang = parse_u64_field(&seeds_text, "panel2_lang_curves");
    let s_p3_s = parse_u64_field(&seeds_text, "panel3_cohort_s_gen");
    let s_p3_h = parse_u64_field(&seeds_text, "panel3_cohort_h_gen");
    let s_p3_targets = parse_u64_field(&seeds_text, "panel3_cold_targets");
    let s_p4_targets = parse_u64_field(&seeds_text, "panel4_bench_targets");
    let s_p4_walks = parse_u64_field(&seeds_text, "panel4_rho_walks");

    let p1_law_count = parse_u64_field(&seeds_text, "panel1_twist_law_prime_count") as usize;
    let p1_bits = parse_u32_array(&seeds_text, "panel1_active_curve_bits");
    let p1_max_lpf = parse_u64_field(&seeds_text, "max_twist_lpf");
    let p1_max_idx = parse_u64_field(&seeds_text, "max_cyclic_index");
    let p1_rho_targets = parse_u64_field(&seeds_text, "rho_targets_per_curve") as usize;

    let p2_psi_pairs = parse_u64_field(&seeds_text, "psi_pairs_per_curve") as usize;
    let p2_lang_count = parse_u64_field(&seeds_text, "lang_small_curve_count") as usize;

    let p3_bits = parse_u32_array(&seeds_text, "panel3_cohort_bits");
    let p3_s_lpf = parse_u64_field(&seeds_text, "cohort_s_max_twist_lpf");
    let p3_s_idx = parse_u64_field(&seeds_text, "cohort_s_max_cyclic_index");
    let p3_h_div = parse_u64_field(&seeds_text, "cohort_h_min_lpf_divisor");
    let p3_cold_targets = parse_u64_field(&seeds_text, "cold_targets_per_curve") as usize;
    let p3_mi_bins = parse_u64_field(&seeds_text, "mi_quantile_bins") as usize;
    let p3_fb_coeff = parse_f64_field(&seeds_text, "s3_factor_base_coeff");

    // ------------------------------------------------------------------------
    // PANEL 1A: Exact H^1(G_{F_p}, Aut(E)) Twist Order Laws (36 primes)
    // ------------------------------------------------------------------------
    let p1a_rows = run_panel1a_twist_laws(p1_law_count, s_p1_laws);
    let p1a_gen_ok = p1a_rows.iter().filter(|r| r.generic_ok).count();
    let p1a_quart_ok = p1a_rows.iter().filter(|r| r.quartic_ok).count();
    let p1a_sext_ok = p1a_rows.iter().filter(|r| r.sextic_ok).count();

    // ------------------------------------------------------------------------
    // PANEL 1B: Live Active x-Only Smooth-Twist PH vs Matched W=16 <-1>-Rho (24 curves 12b..22b)
    // ------------------------------------------------------------------------
    let mut rng_p1c = SplitMix64::new(s_p1_curves);
    let mut rng_p1t = SplitMix64::new(s_p1_targets);
    let mut rng_p1r = SplitMix64::new(s_p1_rho);

    let mut p1b_json_rows = Vec::with_capacity(p1_bits.len());
    let mut p1b_log_n = Vec::with_capacity(p1_bits.len());
    let mut p1b_log_ph_ops30 = Vec::with_capacity(p1_bits.len());
    let mut p1b_log_ph_ec = Vec::with_capacity(p1_bits.len());
    let mut p1b_log_rho_ops30 = Vec::with_capacity(p1_bits.len());
    let mut p1b_log_rho_ec = Vec::with_capacity(p1_bits.len());
    let mut p1b_ph_verified = 0usize;
    let mut p1b_rho_verified = 0usize;
    let mut p1b_rho_total = 0usize;
    let mut p1b_speedup_18b_ops30 = Vec::new();
    let mut p1b_speedup_20b_ops30 = Vec::new();
    let mut p1b_speedup_22b_ops30 = Vec::new();

    for (idx, &bits) in p1_bits.iter().enumerate() {
        let inst = generate_smooth_twist_curve(bits, p1_max_lpf, p1_max_idx, &mut rng_p1c);
        let k_secret = rng_p1t.gen_range(2, inst.order_n - 1);
        let q = inst.curve.mul(inst.g, k_secret);

        let ph_res = solve_active_smooth_twist_oracle_ph(&inst, q, k_secret, rng_p1r.next_u64());
        if ph_res.verified && ph_res.k_rec == k_secret {
            p1b_ph_verified += 1;
        }

        let mut rho_ops30_sum = 0.0;
        let mut rho_ec_sum = 0.0;
        let mut rho_ms_sum = 0.0;
        for t in 0..p1_rho_targets {
            let kt = if t == 0 {
                k_secret
            } else {
                rng_p1t.gen_range(2, inst.order_n - 1)
            };
            let qt = inst.curve.mul(inst.g, kt);
            let r_res = solve_cold_rho_w16(&inst.curve, inst.g, qt, inst.order_n, rng_p1r.next_u64());
            p1b_rho_total += 1;
            if r_res.verified && r_res.k_rec == kt {
                p1b_rho_verified += 1;
            }
            rho_ops30_sum += r_res.ops.ops30() as f64;
            rho_ec_sum += r_res.ops.ec_ops as f64;
            rho_ms_sum += r_res.wall_ms;
        }
        let mean_rho_ops30 = rho_ops30_sum / (p1_rho_targets as f64);
        let mean_rho_ec = rho_ec_sum / (p1_rho_targets as f64);
        let mean_rho_ms = rho_ms_sum / (p1_rho_targets as f64);
        let speedup_ops30 = mean_rho_ops30 / (ph_res.ops.ops30().max(1) as f64);

        if bits == 18 {
            p1b_speedup_18b_ops30.push(speedup_ops30);
        } else if bits == 20 {
            p1b_speedup_20b_ops30.push(speedup_ops30);
        } else if bits == 22 {
            p1b_speedup_22b_ops30.push(speedup_ops30);
        }

        p1b_log_n.push((inst.order_n as f64).log2());
        p1b_log_ph_ops30.push((ph_res.ops.ops30().max(1) as f64).log2());
        p1b_log_ph_ec.push((ph_res.ops.ec_ops.max(1) as f64).log2());
        p1b_log_rho_ops30.push(mean_rho_ops30.log2());
        p1b_log_rho_ec.push(mean_rho_ec.log2());

        p1b_json_rows.push(format!(
            "    {{\"idx\": {}, \"bits\": {}, \"p\": {}, \"n\": {}, \"n_prime\": {}, \"twist_lpf\": {}, \"max_m\": {}, \"ph_ops30\": {}, \"ph_ec_ops\": {}, \"ph_wall_ms\": {:.4}, \"rho_mean_ops30\": {:.2}, \"rho_mean_ec_ops\": {:.2}, \"rho_mean_wall_ms\": {:.4}, \"speedup_ops30\": {:.2}, \"verified\": {}}}",
            idx, bits, inst.curve.p, inst.order_n, inst.twist_order_n_prime, inst.twist_lpf, inst.twist_max_cyclic_m,
            ph_res.ops.ops30(), ph_res.ops.ec_ops, ph_res.wall_ms, mean_rho_ops30, mean_rho_ec, mean_rho_ms,
            speedup_ops30, ph_res.verified
        ));
    }

    let p1b_ph_ops30_ols = ols_log2(&p1b_log_n, &p1b_log_ph_ops30);
    let p1b_ph_ec_ols = ols_log2(&p1b_log_n, &p1b_log_ph_ec);
    let p1b_rho_ops30_ols = ols_log2(&p1b_log_n, &p1b_log_rho_ops30);
    let p1b_rho_ec_ols = ols_log2(&p1b_log_n, &p1b_log_rho_ec);
    let mean_18b_speedup = p1b_speedup_18b_ops30.iter().sum::<f64>() / p1b_speedup_18b_ops30.len() as f64;
    let mean_20b_speedup = p1b_speedup_20b_ops30.iter().sum::<f64>() / p1b_speedup_20b_ops30.len() as f64;
    let mean_22b_speedup = p1b_speedup_22b_ops30.iter().sum::<f64>() / p1b_speedup_22b_ops30.len() as f64;

    // ------------------------------------------------------------------------
    // Generate Cohort S (28 smooth-twist) and Cohort H (28 hard-twist) for Panels 2, 3, 4
    // ------------------------------------------------------------------------
    let mut rng_s = SplitMix64::new(s_p3_s);
    let mut rng_h = SplitMix64::new(s_p3_h);
    let cohort_s: Vec<TwistCurveInstance> = p3_bits
        .iter()
        .map(|&b| generate_smooth_twist_curve(b, p3_s_lpf, p3_s_idx, &mut rng_s))
        .collect();
    let cohort_h: Vec<TwistCurveInstance> = p3_bits
        .iter()
        .map(|&b| generate_hard_twist_curve(b, p3_h_div, &mut rng_h))
        .collect();

    // ------------------------------------------------------------------------
    // PANEL 2: Exact F_{p^2} Twist Isomorphism psi & Constructive Lang Sequence
    // ------------------------------------------------------------------------
    let p2_psi_rows = run_panel2_psi_audit(&cohort_s, p2_psi_pairs, s_p2_psi);
    let p2_total_pairs: usize = p2_psi_rows.iter().map(|r| r.pairs_tested).sum();
    let p2_hom_exact: usize = p2_psi_rows.iter().map(|r| r.hom_exact).sum();
    let p2_anti_exact: usize = p2_psi_rows.iter().map(|r| r.anti_rat_exact).sum();
    let p2_disj_exact: usize = p2_psi_rows.iter().map(|r| r.disjoint_exact).sum();

    let p2_lang_rows = run_panel2_lang_exact_sequence(p2_lang_count, s_p2_lang);
    let p2_lang_exact = p2_lang_rows.iter().filter(|r| r.direct_sum_exact).count();
    let p2_lang_total_pts: usize = p2_lang_rows.iter().map(|r| r.fp2_total_points).sum();

    // ------------------------------------------------------------------------
    // PANEL 3: Core Cold Prime-Field E(F_p) Cohort Comparison (28 S vs 28 H)
    // ------------------------------------------------------------------------
    let p3_s = run_panel3_cohort_audit(&cohort_s, p3_cold_targets, p3_mi_bins, p3_fb_coeff, s_p3_targets);
    let p3_h = run_panel3_cohort_audit(&cohort_h, p3_cold_targets, p3_mi_bins, p3_fb_coeff, s_p3_targets ^ 0x55aa_55aa_55aa_55aa);
    let p3_s3_ratio = p3_s.s3_density / p3_h.s3_density;

    // ------------------------------------------------------------------------
    // PANEL 4: End-to-End Live Benchmarks (Cohort S vs Cohort H + psi-Lifted F_{p^2} Rho)
    // ------------------------------------------------------------------------
    let mut rng_p4t = SplitMix64::new(s_p4_targets);
    let mut rng_p4w = SplitMix64::new(s_p4_walks);
    let p4_rho_targets = 4usize;

    let mut p4_active_verified = 0usize;
    let mut p4_cold_s_verified = 0usize;
    let mut p4_cold_h_verified = 0usize;
    let mut p4_lift_verified = 0usize;
    let mut p4_exact_ec_parity_count = 0usize;

    let mut p4_log_n_s = Vec::with_capacity(cohort_s.len());
    let mut p4_log_n_h = Vec::with_capacity(cohort_h.len());
    let mut p4_log_active_ops30 = Vec::with_capacity(cohort_s.len());
    let mut p4_log_cold_s_ops30 = Vec::with_capacity(cohort_s.len());
    let mut p4_log_cold_h_ops30 = Vec::with_capacity(cohort_h.len());
    let mut p4_log_lift_ops30 = Vec::with_capacity(cohort_s.len());

    let mut p4_norm_s_ec = Vec::with_capacity(cohort_s.len() * p4_rho_targets);
    let mut p4_norm_h_ec = Vec::with_capacity(cohort_h.len() * p4_rho_targets);
    let mut p4_lift_ec_ratios = Vec::with_capacity(cohort_s.len() * p4_rho_targets);
    let mut p4_lift_fmul_ratios = Vec::with_capacity(cohort_s.len() * p4_rho_targets);
    let mut p4_lift_ops30_ratios = Vec::with_capacity(cohort_s.len() * p4_rho_targets);
    let mut p4_json_rows = Vec::with_capacity(cohort_s.len());

    for idx in 0..cohort_s.len() {
        let cs = &cohort_s[idx];
        let ch = &cohort_h[idx];

        let ks0 = rng_p4t.gen_range(2, cs.order_n - 1);
        let qs0 = cs.curve.mul(cs.g, ks0);
        let active_res = solve_active_smooth_twist_oracle_ph(cs, qs0, ks0, rng_p4w.next_u64());
        if active_res.verified && active_res.k_rec == ks0 {
            p4_active_verified += 1;
        }

        let mut cold_s_ops30_sum = 0.0;
        let mut cold_s_ec_sum = 0.0;
        let mut cold_s_fmul_sum = 0.0;
        let mut lift_ops30_sum = 0.0;
        let mut lift_ec_sum = 0.0;
        let mut lift_fmul_sum = 0.0;
        let mut cold_h_ops30_sum = 0.0;
        let mut cold_h_ec_sum = 0.0;

        for t in 0..p4_rho_targets {
            let ks = if t == 0 {
                ks0
            } else {
                rng_p4t.gen_range(2, cs.order_n - 1)
            };
            let qs = cs.curve.mul(cs.g, ks);
            let pair_seed = rng_p4w.next_u64();
            let pr = run_paired_fp_vs_fp2_rho(cs, qs, pair_seed);
            if pr.verified_fp && pr.k_rec == ks {
                p4_cold_s_verified += 1;
            }
            if pr.verified_fp2 && pr.k_rec == ks {
                p4_lift_verified += 1;
            }
            if pr.fp_walk_ec_ops == pr.fp2_walk_ec_ops {
                p4_exact_ec_parity_count += 1;
            }
            cold_s_ops30_sum += pr.fp_walk_ops30 as f64;
            cold_s_ec_sum += pr.fp_walk_ec_ops as f64;
            cold_s_fmul_sum += pr.fp_walk_fmul as f64;
            lift_ops30_sum += pr.fp2_walk_ops30 as f64;
            lift_ec_sum += pr.fp2_walk_ec_ops as f64;
            lift_fmul_sum += pr.fp2_walk_fmul as f64;

            p4_norm_s_ec.push(pr.fp_walk_ec_ops as f64 / (cs.order_n as f64).sqrt());
            p4_lift_ec_ratios.push(pr.fp2_walk_ec_ops as f64 / pr.fp_walk_ec_ops as f64);
            p4_lift_fmul_ratios.push(pr.fp2_walk_fmul as f64 / pr.fp_walk_fmul as f64);
            p4_lift_ops30_ratios.push(pr.fp2_walk_ops30 as f64 / pr.fp_walk_ops30 as f64);

            // Matched Cohort H cold walk (using same walk-only counter via paired runner's fp path)
            let kh = rng_p4t.gen_range(2, ch.order_n - 1);
            let qh = ch.curve.mul(ch.g, kh);
            let rh = solve_cold_rho_w16(&ch.curve, ch.g, qh, ch.order_n, rng_p4w.next_u64());
            if rh.verified && rh.k_rec == kh {
                p4_cold_h_verified += 1;
            }
            // Also measure walk-only on Cohort H for exact apples-to-apples ratio vs Cohort S!
            // Note: solve_cold_rho_w16 counts setup + walk; let's measure walk-only on Cohort H too:
            let pr_h = run_paired_fp_vs_fp2_rho(ch, qh, rng_p4w.next_u64());
            cold_h_ops30_sum += pr_h.fp_walk_ops30 as f64;
            cold_h_ec_sum += pr_h.fp_walk_ec_ops as f64;
            p4_norm_h_ec.push(pr_h.fp_walk_ec_ops as f64 / (ch.order_n as f64).sqrt());
        }

        let f_t = p4_rho_targets as f64;
        let cs_ops30 = cold_s_ops30_sum / f_t;
        let ch_ops30 = cold_h_ops30_sum / f_t;
        let lf_ops30 = lift_ops30_sum / f_t;

        p4_log_n_s.push((cs.order_n as f64).log2());
        p4_log_n_h.push((ch.order_n as f64).log2());
        p4_log_active_ops30.push((active_res.ops.ops30().max(1) as f64).log2());
        p4_log_cold_s_ops30.push(cs_ops30.log2());
        p4_log_cold_h_ops30.push(ch_ops30.log2());
        p4_log_lift_ops30.push(lf_ops30.log2());

        p4_json_rows.push(format!(
            "    {{\"idx\": {}, \"bits\": {}, \"s_p\": {}, \"s_n\": {}, \"s_n_prime\": {}, \"s_lpf\": {}, \"h_p\": {}, \"h_n\": {}, \"h_n_prime\": {}, \"h_lpf\": {}, \"active_ops30\": {}, \"cold_s_ops30\": {:.2}, \"cold_h_ops30\": {:.2}, \"lift_fp2_ops30\": {:.2}, \"cold_s_ec\": {:.2}, \"cold_h_ec\": {:.2}, \"lift_fp2_ec\": {:.2}, \"cold_s_fmul\": {:.2}, \"lift_fp2_fmul\": {:.2}}}",
            idx, cs.bits, cs.curve.p, cs.order_n, cs.twist_order_n_prime, cs.twist_lpf,
            ch.curve.p, ch.order_n, ch.twist_order_n_prime, ch.twist_lpf,
            active_res.ops.ops30(), cs_ops30, ch_ops30, lf_ops30,
            cold_s_ec_sum / f_t, cold_h_ec_sum / f_t, lift_ec_sum / f_t,
            cold_s_fmul_sum / f_t, lift_fmul_sum / f_t
        ));
    }

    let p4_active_ols = ols_log2(&p4_log_n_s, &p4_log_active_ops30);
    let p4_cold_s_ols = ols_log2(&p4_log_n_s, &p4_log_cold_s_ops30);
    let p4_cold_h_ols = ols_log2(&p4_log_n_h, &p4_log_cold_h_ops30);
    let p4_lift_ols = ols_log2(&p4_log_n_s, &p4_log_lift_ops30);

    let mean_norm_s = p4_norm_s_ec.iter().sum::<f64>() / p4_norm_s_ec.len() as f64;
    let mean_norm_h = p4_norm_h_ec.iter().sum::<f64>() / p4_norm_h_ec.len() as f64;
    let cohort_s_over_h_ratio = mean_norm_s / mean_norm_h;
    let cohort_welch_z = welch_z(&p4_norm_s_ec, &p4_norm_h_ec);
    let lift_mean_ec_ratio = p4_lift_ec_ratios.iter().sum::<f64>() / p4_lift_ec_ratios.len() as f64;
    let lift_mean_fmul_ratio = p4_lift_fmul_ratios.iter().sum::<f64>() / p4_lift_fmul_ratios.len() as f64;
    let lift_mean_ops30_ratio = p4_lift_ops30_ratios.iter().sum::<f64>() / p4_lift_ops30_ratios.len() as f64;

    let total_wall_s = t_total.elapsed().as_secs_f64();

    // Format JSON output
    let p1a_json_rows: Vec<String> = p1a_rows
        .iter()
        .map(|r| {
            format!(
                "    {{\"p\": {}, \"generic_e\": {}, \"generic_twist\": {}, \"generic_ok\": {}, \"quartic_orders\": {:?}, \"quartic_ok\": {}, \"sextic_orders\": {:?}, \"sextic_ok\": {}}}",
                r.p, r.generic_e, r.generic_twist, r.generic_ok, r.quartic_orders, r.quartic_ok, r.sextic_orders, r.sextic_ok
            )
        })
        .collect();
    let p2_lang_json_rows: Vec<String> = p2_lang_rows
        .iter()
        .map(|r| {
            format!(
                "    {{\"p\": {}, \"n\": {}, \"n_prime\": {}, \"fp2_total_points\": {}, \"ker_size\": {}, \"im_size\": {}, \"minus_eigenspace_size\": {}, \"direct_sum_exact\": {}}}",
                r.p, r.n, r.n_prime, r.fp2_total_points, r.ker_size, r.im_size, r.minus_eigenspace_size, r.direct_sum_exact
            )
        })
        .collect();

    let json = format!(
        r#"{{
  "study_id": "PRIME-GALOIS-COHOMOLOGY-WEIL-CHATELET-TWIST-20261225",
  "expspec_id": "EXP-PGCW-001",
  "total_wall_s": {total_wall_s:.4},
  "panel1_summary": {{
    "twist_law_primes": {p1_law_count},
    "generic_2twist_exact": {p1a_gen_ok},
    "quartic_4twist_exact": {p1a_quart_ok},
    "sextic_6twist_exact": {p1a_sext_ok},
    "active_curves": {p1b_cnt},
    "active_ph_verified": {p1b_ph_verified},
    "matched_rho_total": {p1b_rho_total},
    "matched_rho_verified": {p1b_rho_verified},
    "active_ph_ops30_ols": {p1b_ph_ops30_ols_j},
    "active_ph_ec_ols": {p1b_ph_ec_ols_j},
    "matched_rho_ops30_ols": {p1b_rho_ops30_ols_j},
    "matched_rho_ec_ols": {p1b_rho_ec_ols_j},
    "mean_18b_ops30_speedup": {mean_18b_speedup:.4},
    "mean_20b_ops30_speedup": {mean_20b_speedup:.4},
    "mean_22b_ops30_speedup": {mean_22b_speedup:.4}
  }},
  "panel2_summary": {{
    "psi_curves": {p2_curves},
    "psi_total_pairs": {p2_total_pairs},
    "psi_hom_exact": {p2_hom_exact},
    "psi_anti_rational_exact": {p2_anti_exact},
    "psi_disjoint_exact": {p2_disj_exact},
    "lang_curves": {p2_lang_count},
    "lang_exact_sequence_verified": {p2_lang_exact},
    "lang_total_fp2_points_audited": {p2_lang_total_pts}
  }},
  "panel3_summary": {{
    "cohort_s_curves": {cs_cnt},
    "cohort_h_curves": {ch_cnt},
    "cohort_s_coprime": {cs_cop},
    "cohort_h_coprime": {ch_cop},
    "total_cold_targets": {tot_cold},
    "rhs_legendre_plus_one_all": {rhs_plus_all},
    "cohort_s": {{
      "targets": {cs_t},
      "auc_twist_curve_leg": {cs_auc_leg:.6},
      "mi_bc_twist_curve_leg": {cs_mi_leg:.6},
      "auc_twist_x_smooth": {cs_auc_sm:.6},
      "mi_bc_twist_x_smooth": {cs_mi_sm:.6},
      "auc_psi_fp2_norm": {cs_auc_nm:.6},
      "mi_bc_psi_fp2_norm": {cs_mi_nm:.6},
      "s3_hits": {cs_s3_h},
      "s3_hits_verified": {cs_s3_v},
      "s3_density": {cs_s3_d:.6}
    }},
    "cohort_h": {{
      "targets": {ch_t},
      "auc_twist_curve_leg": {ch_auc_leg:.6},
      "mi_bc_twist_curve_leg": {ch_mi_leg:.6},
      "auc_twist_x_smooth": {ch_auc_sm:.6},
      "mi_bc_twist_x_smooth": {ch_mi_sm:.6},
      "auc_psi_fp2_norm": {ch_auc_nm:.6},
      "mi_bc_psi_fp2_norm": {ch_mi_nm:.6},
      "s3_hits": {ch_s3_h},
      "s3_hits_verified": {ch_s3_v},
      "s3_density": {ch_s3_d:.6}
    }},
    "s3_density_ratio_s_over_h": {p3_s3_ratio:.6}
  }},
  "panel4_summary": {{
    "cohort_s_curves": {p4_cs_cnt},
    "cohort_h_curves": {p4_ch_cnt},
    "active_ph_verified": {p4_active_verified},
    "cold_rho_s_verified": {p4_cold_s_verified},
    "cold_rho_h_verified": {p4_cold_h_verified},
    "twist_lift_fp2_verified": {p4_lift_verified},
    "exact_ec_ops_parity_solves": {p4_exact_ec_parity_count},
    "active_ph_ops30_ols": {p4_active_ols_j},
    "cold_rho_s_ops30_ols": {p4_cold_s_ols_j},
    "cold_rho_h_ops30_ols": {p4_cold_h_ols_j},
    "twist_lift_fp2_ops30_ols": {p4_lift_ols_j},
    "mean_norm_ec_s": {mean_norm_s:.6},
    "mean_norm_ec_h": {mean_norm_h:.6},
    "cohort_s_over_h_ec_ratio": {cohort_s_over_h_ratio:.6},
    "cohort_s_vs_h_welch_z": {cohort_welch_z:.6},
    "twist_lift_ec_ops_ratio": {lift_mean_ec_ratio:.6},
    "twist_lift_fmul_ratio": {lift_mean_fmul_ratio:.6},
    "twist_lift_ops30_ratio": {lift_mean_ops30_ratio:.6}
  }},
  "panel1a_twist_law_rows": [
{p1a_rows_s}
  ],
  "panel1b_active_attack_rows": [
{p1b_rows_s}
  ],
  "panel2_lang_rows": [
{p2_lang_s}
  ],
  "panel4_rows": [
{p4_rows_s}
  ]
}}
"#,
        p1b_cnt = p1_bits.len(),
        p1b_ph_ops30_ols_j = ols_json(&p1b_ph_ops30_ols),
        p1b_ph_ec_ols_j = ols_json(&p1b_ph_ec_ols),
        p1b_rho_ops30_ols_j = ols_json(&p1b_rho_ops30_ols),
        p1b_rho_ec_ols_j = ols_json(&p1b_rho_ec_ols),
        p2_curves = cohort_s.len(),
        cs_cnt = p3_s.curves_count,
        ch_cnt = p3_h.curves_count,
        cs_cop = p3_s.coprime_count,
        ch_cop = p3_h.coprime_count,
        tot_cold = p3_s.total_targets + p3_h.total_targets,
        rhs_plus_all = p3_s.rhs_legendre_plus_one + p3_h.rhs_legendre_plus_one,
        cs_t = p3_s.total_targets,
        cs_auc_leg = p3_s.auc_twist_curve_leg,
        cs_mi_leg = p3_s.mi_bc_twist_curve_leg,
        cs_auc_sm = p3_s.auc_twist_x_smooth,
        cs_mi_sm = p3_s.mi_bc_twist_x_smooth,
        cs_auc_nm = p3_s.auc_psi_fp2_norm,
        cs_mi_nm = p3_s.mi_bc_psi_fp2_norm,
        cs_s3_h = p3_s.s3_hits,
        cs_s3_v = p3_s.s3_hits_verified,
        cs_s3_d = p3_s.s3_density,
        ch_t = p3_h.total_targets,
        ch_auc_leg = p3_h.auc_twist_curve_leg,
        ch_mi_leg = p3_h.mi_bc_twist_curve_leg,
        ch_auc_sm = p3_h.auc_twist_x_smooth,
        ch_mi_sm = p3_h.mi_bc_twist_x_smooth,
        ch_auc_nm = p3_h.auc_psi_fp2_norm,
        ch_mi_nm = p3_h.mi_bc_psi_fp2_norm,
        ch_s3_h = p3_h.s3_hits,
        ch_s3_v = p3_h.s3_hits_verified,
        ch_s3_d = p3_h.s3_density,
        p4_cs_cnt = cohort_s.len(),
        p4_ch_cnt = cohort_h.len(),
        p4_active_ols_j = ols_json(&p4_active_ols),
        p4_cold_s_ols_j = ols_json(&p4_cold_s_ols),
        p4_cold_h_ols_j = ols_json(&p4_cold_h_ols),
        p4_lift_ols_j = ols_json(&p4_lift_ols),
        p1a_rows_s = p1a_json_rows.join(",\n"),
        p1b_rows_s = p1b_json_rows.join(",\n"),
        p2_lang_s = p2_lang_json_rows.join(",\n"),
        p4_rows_s = p4_json_rows.join(",\n"),
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create out parent dir");
    }
    fs::write(&out_path, json).expect("write results.json");
    eprintln!(
        "Wave 83D complete in {:.3} s: P1a {}/{}/{}, P1b active {}/{} (slope {:.4} vs rho {:.4}, 22b speedup {:.1}x), P2 psi {}/{} & Lang {}/{}, P3 S3 ratio {:.4}, P4 lift ec={:.4}x fmul={:.2}x",
        total_wall_s,
        p1a_gen_ok,
        p1a_quart_ok,
        p1a_sext_ok,
        p1b_ph_verified,
        p1_bits.len(),
        p1b_ph_ops30_ols.slope,
        p1b_rho_ops30_ols.slope,
        mean_22b_speedup,
        p2_hom_exact,
        p2_total_pairs,
        p2_lang_exact,
        p2_lang_count,
        p3_s3_ratio,
        lift_mean_ec_ratio,
        lift_mean_fmul_ratio
    );
}
