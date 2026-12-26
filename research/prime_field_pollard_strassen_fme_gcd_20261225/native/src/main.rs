#![forbid(unsafe_code)]

use prime_ps_fme_gcd::*;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn parse_u64_field(text: &str, key: &str) -> u64 {
    let needle = format!("\"{}\":", key);
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {}", key));
    let rest = &text[pos + needle.len()..];
    let num_str: String = rest
        .trim_start()
        .chars()
        .take_while(|c| c.is_ascii_digit())
        .collect();
    num_str.parse::<u64>().expect("valid u64")
}

fn parse_u32_array(text: &str, key: &str) -> Vec<u32> {
    let needle = format!("\"{}\":", key);
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing array key {}", key));
    let rest = &text[pos + needle.len()..];
    let lb = rest.find('[').expect("array [");
    let rb = rest[lb..].find(']').expect("array ]");
    let inner = &rest[lb + 1..lb + rb];
    inner
        .split(',')
        .filter_map(|tok| {
            let t = tok.trim();
            if t.is_empty() {
                None
            } else {
                Some(t.parse::<u32>().expect("valid u32"))
            }
        })
        .collect()
}

fn median_f64(vals: &mut [f64]) -> f64 {
    vals.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = vals.len();
    if n % 2 == 1 {
        vals[n / 2]
    } else {
        0.5 * (vals[n / 2 - 1] + vals[n / 2])
    }
}

fn fmt_ols(o: &OlsFit) -> String {
    format!(
        "{{\"slope\":{:.6},\"intercept\":{:.6},\"ci95_lo\":{:.6},\"ci95_hi\":{:.6},\"r_squared\":{:.6}}}",
        o.slope, o.intercept, o.ci95_lo, o.ci95_hi, o.r_squared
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
            other => panic!("unexpected argument: {}", other),
        }
    }
    assert!(!seeds_path.is_empty() && !out_path.is_empty(), "usage: --seeds <path> --out <path>");

    let seeds_text = fs::read_to_string(&seeds_path).expect("read SEEDS.json");
    let p1_seed = parse_u64_field(&seeds_text, "panel1_semiprime_gen");
    let p2_curve_seed = parse_u64_field(&seeds_text, "panel2_curve_gen");
    let p2_q_seed = parse_u64_field(&seeds_text, "panel2_target_q");
    let p2_rho_t_seed = parse_u64_field(&seeds_text, "panel2_rho_targets");
    let p2_rho_w_seed = parse_u64_field(&seeds_text, "panel2_rho_walks");
    let p2_s3_seed = parse_u64_field(&seeds_text, "panel2_s3_factor_base");
    let p2_ntt_seed = parse_u64_field(&seeds_text, "panel2_ntt_crosscheck");

    let p1_bits = parse_u32_array(&seeds_text, "panel1_semiprime_bits");
    let p2_bits = parse_u32_array(&seeds_text, "panel2_curve_bits");
    let repeats = parse_u64_field(&seeds_text, "timing_repeats") as usize;
    let hgcd_thresh = parse_u64_field(&seeds_text, "hgcd_base_threshold") as usize;
    let rho_targets_per_curve = parse_u64_field(&seeds_text, "rho_targets_per_curve") as usize;
    let ntt_check_deg = parse_u64_field(&seeds_text, "ntt_crosscheck_degree") as usize;

    let total_t0 = Instant::now();

    // ========================================================================
    // PANEL 1: Live O(N^{1/4} log^2 N) Pollard-Strassen vs Trial Division
    // ========================================================================
    let semis = generate_balanced_semiprimes(&p1_bits, p1_seed);
    let mut p1_rows_json = Vec::with_capacity(semis.len());
    let mut p1_ns = Vec::with_capacity(semis.len());
    let mut p1_ps_ops = Vec::with_capacity(semis.len());
    let mut p1_td_ops = Vec::with_capacity(semis.len());
    let mut p1_ps_ms = Vec::with_capacity(semis.len());
    let mut p1_td_ms = Vec::with_capacity(semis.len());
    let mut p1_verified = 0usize;
    let mut p1_32_40_ops_wins = 0usize;
    let mut p1_32_40_wall_wins = 0usize;
    let mut p1_32_40_total = 0usize;

    for (idx, &(bits, n, p_true, q_true)) in semis.iter().enumerate() {
        let mut ps_times = Vec::with_capacity(repeats);
        let mut ps_res = None;
        for _ in 0..repeats {
            let t = Instant::now();
            let r = pollard_strassen_factor(n);
            ps_times.push(t.elapsed().as_secs_f64() * 1e3);
            ps_res = Some(r);
        }
        let ps = ps_res.unwrap();
        let ps_ms = median_f64(&mut ps_times);

        let mut td_times = Vec::with_capacity(repeats);
        let mut td_res = None;
        for _ in 0..repeats {
            let t = Instant::now();
            let r = trial_division_factor(n);
            td_times.push(t.elapsed().as_secs_f64() * 1e3);
            td_res = Some(r);
        }
        let td = td_res.unwrap();
        let td_ms = median_f64(&mut td_times);

        let ok = ps.factor_p == p_true
            && ps.factor_q == q_true
            && td.factor_p == p_true
            && td.factor_q == q_true
            && ps.factor_p * ps.factor_q == n;
        assert!(ok, "Panel 1 factor mismatch on N={}", n);
        p1_verified += 1;

        let ops_speedup = (td.ops as f64) / (ps.ops as f64);
        let wall_speedup = td_ms / ps_ms.max(1e-6);
        if bits >= 32 {
            p1_32_40_total += 1;
            if ps.ops < td.ops {
                p1_32_40_ops_wins += 1;
            }
            if ps_ms < td_ms {
                p1_32_40_wall_wins += 1;
            }
        }

        p1_ns.push(n as f64);
        p1_ps_ops.push(ps.ops as f64);
        p1_td_ops.push(td.ops as f64);
        p1_ps_ms.push(ps_ms);
        p1_td_ms.push(td_ms);

        p1_rows_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"n\":{},\"p\":{},\"q\":{},\"b_param\":{},\"m_param\":{},\"ps_ops\":{},\"td_ops\":{},\"ps_wall_ms\":{:.4},\"td_wall_ms\":{:.4},\"ops_speedup\":{:.4},\"wall_speedup\":{:.4},\"verified\":true}}",
            idx, bits, n, p_true, q_true, ps.b_param, ps.m_param, ps.ops, td.ops, ps_ms, td_ms, ops_speedup, wall_speedup
        ));
    }

    let p1_ps_ops_ols = ols_log2_fit(&p1_ns, &p1_ps_ops);
    let p1_td_ops_ols = ols_log2_fit(&p1_ns, &p1_td_ops);
    let p1_ps_wall_ols = ols_log2_fit(&p1_ns, &p1_ps_ms);
    let p1_td_wall_ols = ols_log2_fit(&p1_ns, &p1_td_ms);

    // ========================================================================
    // PANEL 2: Prime-Order NTT-Friendly E(F_p) Solvers (14..22b)
    // ========================================================================
    let curves = generate_ntt_prime_order_curves(&p2_bits, p2_curve_seed);
    let mut q_rng = SplitMix64::new(p2_q_seed);
    let mut rho_t_rng = SplitMix64::new(p2_rho_t_seed);
    let mut rho_w_rng = SplitMix64::new(p2_rho_w_seed);
    let mut s3_rng = SplitMix64::new(p2_s3_seed);
    let mut ntt_rng = SplitMix64::new(p2_ntt_seed);

    let mut p2_rows_json = Vec::with_capacity(curves.len());
    let mut p2_orders = Vec::with_capacity(curves.len());

    let mut fme_bsgs_ops30 = Vec::new();
    let mut fme_gcd_ops30 = Vec::new();
    let mut hash_bsgs_ops30 = Vec::new();
    let mut rho_mean_ops30 = Vec::new();
    let mut sub_sqrt_ops30 = Vec::new();
    let mut s3_m2_ops30 = Vec::new();

    let mut fme_bsgs_fmul = Vec::new();
    let mut fme_gcd_fmul = Vec::new();
    let mut hash_bsgs_fmul = Vec::new();
    let mut rho_mean_fmul = Vec::new();
    let mut sub_sqrt_fmul = Vec::new();
    let mut s3_m2_fmul = Vec::new();

    let mut fme_bsgs_ms = Vec::new();
    let mut fme_gcd_ms = Vec::new();
    let mut hash_bsgs_ms = Vec::new();
    let mut rho_mean_ms = Vec::new();
    let mut sub_sqrt_ms = Vec::new();
    let mut s3_m2_ms = Vec::new();

    let mut ntt_verified_curves = 0usize;
    let mut total_matched_verified = 0usize;
    let mut total_rho_solves = 0usize;
    let mut total_rho_verified = 0usize;
    let mut total_s3_roots_verified = 0u64;
    let mut fme_bsgs_slower_than_hash_and_rho = 0usize;
    let mut fme_gcd_slower_than_hash_and_rho = 0usize;
    let mut s3_slower_than_hash_and_rho = 0usize;
    let mut max_rho_bytes = 0usize;

    for (idx, c) in curves.iter().enumerate() {
        // Verify exact radix-2 NTT over F_p against schoolbook multiplication
        let mut chk_ctx = FpCtx::new(c.p, c.prim_root);
        let pa: Vec<u64> = (0..ntt_check_deg).map(|_| ntt_rng.gen_range(0, c.p)).collect();
        let pb: Vec<u64> = (0..ntt_check_deg).map(|_| ntt_rng.gen_range(0, c.p)).collect();
        let sb = chk_ctx.poly_mul_schoolbook(&pa, &pb);
        let nt = chk_ctx.poly_mul_ntt(&pa, &pb);
        assert_eq!(sb, nt, "NTT vs schoolbook mismatch on curve {}", idx);
        ntt_verified_curves += 1;

        let k_secret = q_rng.gen_range(2, c.order - 2);
        let q_pt = c.scalar_mul_uncounted(k_secret, c.gen);

        let r_fme_bsgs = solve_fme_bsgs_poly(c, q_pt);
        let r_fme_gcd = solve_fme_gcd_poly(c, q_pt, hgcd_thresh, rho_w_rng.next_u64());
        let r_hash_bsgs = solve_hash_bsgs(c, q_pt);
        let r_rho_primary = solve_pollard_rho_w16(c, q_pt, rho_w_rng.next_u64());
        let r_sub_sqrt = solve_sub_sqrt_fme(c, q_pt);
        let (r_s3_m2, s3_roots_v) = solve_s3_fme_m2(c, q_pt, s3_rng.next_u64());
        total_s3_roots_verified += s3_roots_v;

        for m in [
            &r_fme_bsgs,
            &r_fme_gcd,
            &r_hash_bsgs,
            &r_rho_primary,
            &r_sub_sqrt,
            &r_s3_m2,
        ] {
            assert!(m.verified && m.k_recovered == k_secret);
            total_matched_verified += 1;
        }

        // Additional rho targets for low-variance S_rho estimation (total 4 per curve = 80 solves)
        let mut rho_ops30_sum = r_rho_primary.ops30 as f64;
        let mut rho_fmul_sum = r_rho_primary.fmul as f64;
        let mut rho_ms_sum = r_rho_primary.wall_ms;
        let mut rho_steps_sum = r_rho_primary.extra_count as f64;
        total_rho_solves += 1;
        if r_rho_primary.verified {
            total_rho_verified += 1;
        }
        max_rho_bytes = max_rho_bytes.max(r_rho_primary.peak_bytes);

        for _ in 1..rho_targets_per_curve {
            let kr = rho_t_rng.gen_range(2, c.order - 2);
            let qr = c.scalar_mul_uncounted(kr, c.gen);
            let rr = solve_pollard_rho_w16(c, qr, rho_w_rng.next_u64());
            assert!(rr.verified && rr.k_recovered == kr);
            total_rho_solves += 1;
            total_rho_verified += 1;
            rho_ops30_sum += rr.ops30 as f64;
            rho_fmul_sum += rr.fmul as f64;
            rho_ms_sum += rr.wall_ms;
            rho_steps_sum += rr.extra_count as f64;
            max_rho_bytes = max_rho_bytes.max(rr.peak_bytes);
        }
        let rho_avg_ops30 = rho_ops30_sum / (rho_targets_per_curve as f64);
        let rho_avg_fmul = rho_fmul_sum / (rho_targets_per_curve as f64);
        let rho_avg_ms = rho_ms_sum / (rho_targets_per_curve as f64);
        let rho_avg_steps = rho_steps_sum / (rho_targets_per_curve as f64);
        let s_rho = rho_avg_steps / (c.order as f64).sqrt();

        if r_fme_bsgs.ops30 > r_hash_bsgs.ops30
            && (r_fme_bsgs.ops30 as f64) > rho_avg_ops30
            && r_fme_bsgs.wall_ms > r_hash_bsgs.wall_ms
            && r_fme_bsgs.wall_ms > rho_avg_ms
        {
            fme_bsgs_slower_than_hash_and_rho += 1;
        }
        if r_fme_gcd.ops30 > r_hash_bsgs.ops30
            && (r_fme_gcd.ops30 as f64) > rho_avg_ops30
            && r_fme_gcd.wall_ms > r_hash_bsgs.wall_ms
            && r_fme_gcd.wall_ms > rho_avg_ms
        {
            fme_gcd_slower_than_hash_and_rho += 1;
        }
        if r_s3_m2.ops30 > r_hash_bsgs.ops30
            && (r_s3_m2.ops30 as f64) > rho_avg_ops30
            && r_s3_m2.wall_ms > r_hash_bsgs.wall_ms
            && r_s3_m2.wall_ms > rho_avg_ms
        {
            s3_slower_than_hash_and_rho += 1;
        }

        p2_orders.push(c.order as f64);
        fme_bsgs_ops30.push(r_fme_bsgs.ops30 as f64);
        fme_gcd_ops30.push(r_fme_gcd.ops30 as f64);
        hash_bsgs_ops30.push(r_hash_bsgs.ops30 as f64);
        rho_mean_ops30.push(rho_avg_ops30);
        sub_sqrt_ops30.push(r_sub_sqrt.ops30 as f64);
        s3_m2_ops30.push(r_s3_m2.ops30 as f64);

        fme_bsgs_fmul.push(r_fme_bsgs.fmul as f64);
        fme_gcd_fmul.push(r_fme_gcd.fmul as f64);
        hash_bsgs_fmul.push(r_hash_bsgs.fmul as f64);
        rho_mean_fmul.push(rho_avg_fmul);
        sub_sqrt_fmul.push(r_sub_sqrt.fmul as f64);
        s3_m2_fmul.push(r_s3_m2.fmul as f64);

        fme_bsgs_ms.push(r_fme_bsgs.wall_ms);
        fme_gcd_ms.push(r_fme_gcd.wall_ms);
        hash_bsgs_ms.push(r_hash_bsgs.wall_ms);
        rho_mean_ms.push(rho_avg_ms);
        sub_sqrt_ms.push(r_sub_sqrt.wall_ms);
        s3_m2_ms.push(r_s3_m2.wall_ms);

        p2_rows_json.push(format!(
            concat!(
                "{{\"idx\":{},\"bits\":{},\"p\":{},\"two_adicity\":{},\"a\":{},\"b\":{},\"order\":{},",
                "\"fme_bsgs\":{{\"fmul\":{},\"finv\":{},\"ops30\":{},\"wall_ms\":{:.4},\"peak_bytes\":{},\"b\":{},\"m\":{}}},",
                "\"fme_gcd\":{{\"fmul\":{},\"finv\":{},\"ops30\":{},\"wall_ms\":{:.4},\"peak_bytes\":{},\"gcd_deg\":{}}},",
                "\"hash_bsgs\":{{\"fmul\":{},\"finv\":{},\"ops30\":{},\"wall_ms\":{:.4},\"peak_bytes\":{}}},",
                "\"pollard_rho_w16\":{{\"primary_ops30\":{},\"mean_fmul\":{:.2},\"mean_ops30\":{:.2},\"mean_wall_ms\":{:.4},\"peak_bytes\":{},\"s_rho\":{:.4}}},",
                "\"sub_sqrt_fme\":{{\"fmul\":{},\"finv\":{},\"ops30\":{},\"wall_ms\":{:.4},\"peak_bytes\":{},\"b\":{},\"m\":{},\"batches\":{}}},",
                "\"s3_fme_m2\":{{\"fmul\":{},\"finv\":{},\"ops30\":{},\"wall_ms\":{:.4},\"peak_bytes\":{},\"trials\":{},\"s3_roots_verified\":{}}}}}"
            ),
            idx, c.bits, c.p, c.two_adicity, c.a, c.b, c.order,
            r_fme_bsgs.fmul, r_fme_bsgs.finv, r_fme_bsgs.ops30, r_fme_bsgs.wall_ms, r_fme_bsgs.peak_bytes, r_fme_bsgs.b_param, r_fme_bsgs.m_param,
            r_fme_gcd.fmul, r_fme_gcd.finv, r_fme_gcd.ops30, r_fme_gcd.wall_ms, r_fme_gcd.peak_bytes, r_fme_gcd.extra_count,
            r_hash_bsgs.fmul, r_hash_bsgs.finv, r_hash_bsgs.ops30, r_hash_bsgs.wall_ms, r_hash_bsgs.peak_bytes,
            r_rho_primary.ops30, rho_avg_fmul, rho_avg_ops30, rho_avg_ms, r_rho_primary.peak_bytes, s_rho,
            r_sub_sqrt.fmul, r_sub_sqrt.finv, r_sub_sqrt.ops30, r_sub_sqrt.wall_ms, r_sub_sqrt.peak_bytes, r_sub_sqrt.b_param, r_sub_sqrt.m_param, r_sub_sqrt.extra_count,
            r_s3_m2.fmul, r_s3_m2.finv, r_s3_m2.ops30, r_s3_m2.wall_ms, r_s3_m2.peak_bytes, r_s3_m2.extra_count, s3_roots_v
        ));
    }

    let total_wall_s = total_t0.elapsed().as_secs_f64();

    // Compute 22b ratios for summary
    let idx_22b: Vec<usize> = curves
        .iter()
        .enumerate()
        .filter(|(_, c)| c.bits == 22)
        .map(|(i, _)| i)
        .collect();
    let mean_ratio = |num: &[f64], den: &[f64], idxs: &[usize]| -> f64 {
        let s: f64 = idxs.iter().map(|&i| num[i] / den[i]).sum();
        s / idxs.len() as f64
    };
    let fme_bsgs_over_hash_22b = mean_ratio(&fme_bsgs_ops30, &hash_bsgs_ops30, &idx_22b);
    let fme_gcd_over_hash_22b = mean_ratio(&fme_gcd_ops30, &hash_bsgs_ops30, &idx_22b);
    let sub_sqrt_over_hash_22b = mean_ratio(&sub_sqrt_ops30, &hash_bsgs_ops30, &idx_22b);
    let s3_over_hash_22b = mean_ratio(&s3_m2_ops30, &hash_bsgs_ops30, &idx_22b);

    let p1_40b_idxs: Vec<usize> = semis
        .iter()
        .enumerate()
        .filter(|(_, s)| s.0 == 40)
        .map(|(i, _)| i)
        .collect();
    let p1_40b_ops_speedup = mean_ratio(&p1_td_ops, &p1_ps_ops, &p1_40b_idxs);
    let p1_40b_wall_speedup = mean_ratio(&p1_td_ms, &p1_ps_ms, &p1_40b_idxs);

    let json_out = format!(
        concat!(
            "{{\n",
            "  \"study_id\": \"PRIME-POLLARD-STRASSEN-FME-GCD-20261225\",\n",
            "  \"total_wall_s\": {:.4},\n",
            "  \"panel1_summary\": {{\n",
            "    \"total_semiprimes\": {},\n",
            "    \"verified_factors\": {},\n",
            "    \"ps_ops_ols\": {},\n",
            "    \"td_ops_ols\": {},\n",
            "    \"ps_wall_ols\": {},\n",
            "    \"td_wall_ols\": {},\n",
            "    \"bits_32_40_total\": {},\n",
            "    \"bits_32_40_ops_wins\": {},\n",
            "    \"bits_32_40_wall_wins\": {},\n",
            "    \"bits_40_mean_ops_speedup\": {:.4},\n",
            "    \"bits_40_mean_wall_speedup\": {:.4}\n",
            "  }},\n",
            "  \"panel2_summary\": {{\n",
            "    \"total_curves\": {},\n",
            "    \"ntt_verified_curves\": {},\n",
            "    \"total_matched_solves\": {},\n",
            "    \"total_matched_verified\": {},\n",
            "    \"total_rho_solves\": {},\n",
            "    \"total_rho_verified\": {},\n",
            "    \"total_s3_roots_verified\": {},\n",
            "    \"max_rho_peak_bytes\": {},\n",
            "    \"fme_bsgs_slower_than_hash_and_rho\": {},\n",
            "    \"fme_gcd_slower_than_hash_and_rho\": {},\n",
            "    \"s3_slower_than_hash_and_rho\": {},\n",
            "    \"bits_22_fme_bsgs_over_hash_ops30\": {:.4},\n",
            "    \"bits_22_fme_gcd_over_hash_ops30\": {:.4},\n",
            "    \"bits_22_sub_sqrt_over_hash_ops30\": {:.4},\n",
            "    \"bits_22_s3_over_hash_ops30\": {:.4},\n",
            "    \"ols_ops30\": {{\n",
            "      \"fme_bsgs_poly\": {},\n",
            "      \"fme_gcd_poly\": {},\n",
            "      \"hash_bsgs\": {},\n",
            "      \"pollard_rho_w16\": {},\n",
            "      \"sub_sqrt_fme\": {},\n",
            "      \"s3_fme_m2\": {}\n",
            "    }},\n",
            "    \"ols_fmul\": {{\n",
            "      \"fme_bsgs_poly\": {},\n",
            "      \"fme_gcd_poly\": {},\n",
            "      \"hash_bsgs\": {},\n",
            "      \"pollard_rho_w16\": {},\n",
            "      \"sub_sqrt_fme\": {},\n",
            "      \"s3_fme_m2\": {}\n",
            "    }},\n",
            "    \"ols_wall_ms\": {{\n",
            "      \"fme_bsgs_poly\": {},\n",
            "      \"fme_gcd_poly\": {},\n",
            "      \"hash_bsgs\": {},\n",
            "      \"pollard_rho_w16\": {},\n",
            "      \"sub_sqrt_fme\": {},\n",
            "      \"s3_fme_m2\": {}\n",
            "    }}\n",
            "  }},\n",
            "  \"panel1_rows\": [\n    {}\n  ],\n",
            "  \"panel2_rows\": [\n    {}\n  ]\n",
            "}}\n"
        ),
        total_wall_s,
        semis.len(),
        p1_verified,
        fmt_ols(&p1_ps_ops_ols),
        fmt_ols(&p1_td_ops_ols),
        fmt_ols(&p1_ps_wall_ols),
        fmt_ols(&p1_td_wall_ols),
        p1_32_40_total,
        p1_32_40_ops_wins,
        p1_32_40_wall_wins,
        p1_40b_ops_speedup,
        p1_40b_wall_speedup,
        curves.len(),
        ntt_verified_curves,
        curves.len() * 6,
        total_matched_verified,
        total_rho_solves,
        total_rho_verified,
        total_s3_roots_verified,
        max_rho_bytes,
        fme_bsgs_slower_than_hash_and_rho,
        fme_gcd_slower_than_hash_and_rho,
        s3_slower_than_hash_and_rho,
        fme_bsgs_over_hash_22b,
        fme_gcd_over_hash_22b,
        sub_sqrt_over_hash_22b,
        s3_over_hash_22b,
        fmt_ols(&ols_log2_fit(&p2_orders, &fme_bsgs_ops30)),
        fmt_ols(&ols_log2_fit(&p2_orders, &fme_gcd_ops30)),
        fmt_ols(&ols_log2_fit(&p2_orders, &hash_bsgs_ops30)),
        fmt_ols(&ols_log2_fit(&p2_orders, &rho_mean_ops30)),
        fmt_ols(&ols_log2_fit(&p2_orders, &sub_sqrt_ops30)),
        fmt_ols(&ols_log2_fit(&p2_orders, &s3_m2_ops30)),
        fmt_ols(&ols_log2_fit(&p2_orders, &fme_bsgs_fmul)),
        fmt_ols(&ols_log2_fit(&p2_orders, &fme_gcd_fmul)),
        fmt_ols(&ols_log2_fit(&p2_orders, &hash_bsgs_fmul)),
        fmt_ols(&ols_log2_fit(&p2_orders, &rho_mean_fmul)),
        fmt_ols(&ols_log2_fit(&p2_orders, &sub_sqrt_fmul)),
        fmt_ols(&ols_log2_fit(&p2_orders, &s3_m2_fmul)),
        fmt_ols(&ols_log2_fit(&p2_orders, &fme_bsgs_ms)),
        fmt_ols(&ols_log2_fit(&p2_orders, &fme_gcd_ms)),
        fmt_ols(&ols_log2_fit(&p2_orders, &hash_bsgs_ms)),
        fmt_ols(&ols_log2_fit(&p2_orders, &rho_mean_ms)),
        fmt_ols(&ols_log2_fit(&p2_orders, &sub_sqrt_ms)),
        fmt_ols(&ols_log2_fit(&p2_orders, &s3_m2_ms)),
        p1_rows_json.join(",\n    "),
        p2_rows_json.join(",\n    ")
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create out parent dir");
    }
    fs::write(&out_path, json_out).expect("write results.json");
    eprintln!(
        "DONE in {:.3}s | P1 ps_ops_slope={:.4} vs td={:.4} (40b ops speedup={:.2}x, wall={:.2}x) | P2 fme_bsgs_slope={:.4}, fme_gcd={:.4}, hash={:.4}, rho={:.4}, sub_sqrt={:.4}, s3={:.4}",
        total_wall_s,
        p1_ps_ops_ols.slope,
        p1_td_ops_ols.slope,
        p1_40b_ops_speedup,
        p1_40b_wall_speedup,
        ols_log2_fit(&p2_orders, &fme_bsgs_ops30).slope,
        ols_log2_fit(&p2_orders, &fme_gcd_ops30).slope,
        ols_log2_fit(&p2_orders, &hash_bsgs_ops30).slope,
        ols_log2_fit(&p2_orders, &rho_mean_ops30).slope,
        ols_log2_fit(&p2_orders, &sub_sqrt_ops30).slope,
        ols_log2_fit(&p2_orders, &s3_m2_ops30).slope
    );
}
