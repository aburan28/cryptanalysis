#![forbid(unsafe_code)]
//! CLI runner for Wave 83A (PRIME-CM-HILBERT-CLASS-POLY-BRAUER-SIEGEL-EC-20261225).
//! Reads SEEDS.json, executes Panels 1..4 deterministically, verifies every invariant,
//! and writes structured JSON to --out.

use prime_cm_hilbert_bs::*;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn parse_u64_field(json: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + needle.len()..];
    let colon = rest.find(':').expect("colon");
    let tail = rest[colon + 1..].trim_start();
    let end = tail
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(tail.len());
    tail[..end].parse::<u64>().expect("parse u64")
}

fn parse_u32_array(json: &str, key: &str) -> Vec<u32> {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + needle.len()..];
    let lbr = rest.find('[').expect("[");
    let rbr = rest[lbr..].find(']').expect("]");
    let inner = &rest[lbr + 1..lbr + rbr];
    inner
        .split(',')
        .filter_map(|tok| {
            let t = tok.trim();
            if t.is_empty() {
                None
            } else {
                Some(t.parse::<u32>().expect("parse u32"))
            }
        })
        .collect()
}

fn fmt_ols(o: &OlsFit) -> String {
    format!(
        "{{\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"ci95_lo\":{:.6},\"ci95_hi\":{:.6},\"n\":{}}}",
        o.slope, o.intercept, o.r2, o.ci95_lo, o.ci95_hi, o.n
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
    assert!(!seeds_path.is_empty() && !out_path.is_empty(), "usage: --seeds PATH --out PATH");

    let t_total = Instant::now();
    let seeds_text = fs::read_to_string(&seeds_path).expect("read SEEDS.json");

    let s_p1_cm = parse_u64_field(&seeds_text, "panel1_cm_primes");
    let s_p1_ecpp = parse_u64_field(&seeds_text, "panel1_ecpp_primes");
    let s_p2_j0 = parse_u64_field(&seeds_text, "panel2_cm_j0_curves");
    let s_p2_j1728 = parse_u64_field(&seeds_text, "panel2_cm_j1728_curves");
    let s_p2_targets = parse_u64_field(&seeds_text, "panel2_cm_targets");
    let s_p2_glv = parse_u64_field(&seeds_text, "panel2_glv_short_scalars");
    let s_p3_cold = parse_u64_field(&seeds_text, "panel3_cold_curves");
    let s_p4_targets = parse_u64_field(&seeds_text, "panel4_cold_targets");
    let s_p4_rho = parse_u64_field(&seeds_text, "panel4_rho_walks");
    let s_p4_s3 = parse_u64_field(&seeds_text, "panel4_s3_ic_walks");
    let s_boot = parse_u64_field(&seeds_text, "bootstrap_ci");

    let p1_cm_bits = parse_u32_array(&seeds_text, "panel1_cm_prime_bits");
    let p1_ecpp_bits = parse_u32_array(&seeds_text, "panel1_ecpp_prime_bits");
    let p1_base_lim = parse_u64_field(&seeds_text, "panel1_ecpp_base_prime_limit");
    let p2_j0_bits = parse_u32_array(&seeds_text, "panel2_j0_curve_bits");
    let p2_j1728_bits = parse_u32_array(&seeds_text, "panel2_j1728_curve_bits");
    let p2_rho_seeds = parse_u64_field(&seeds_text, "panel2_rho_seeds_per_curve") as usize;
    let p3_cold_bits = parse_u32_array(&seeds_text, "panel3_cold_curve_bits");
    let p4_cold_count = parse_u64_field(&seeds_text, "panel4_cold_bench_count") as usize;
    let p4_rho_seeds = parse_u64_field(&seeds_text, "panel4_rho_seeds_per_curve") as usize;
    let boot_resamples = parse_u64_field(&seeds_text, "bootstrap_resamples") as usize;

    // ------------------------------------------------------------------------
    // PANEL 1: Exact Cornacchia, H_D(X) (13 h=1 + 7 h=2), & Live Atkin-Morain ECPP
    // ------------------------------------------------------------------------
    let mut rng_p1_cm = SplitMix64::new(s_p1_cm);
    let cm_rows = run_panel1_cm_constructions(&mut rng_p1_cm, &p1_cm_bits);
    let cm_verified = cm_rows.iter().filter(|r| r.verified).count();
    assert_eq!(cm_verified, cm_rows.len());

    let mut rng_p1_ecpp = SplitMix64::new(s_p1_ecpp);
    let mut ecpp_certs: Vec<EcppCert> = Vec::with_capacity(p1_ecpp_bits.len());
    for (idx, &bits) in p1_ecpp_bits.iter().enumerate() {
        let p = sample_prime_bits(&mut rng_p1_ecpp, bits);
        let cert = ecpp_prove(p, p1_base_lim, s_p1_ecpp.wrapping_add(idx as u64 * 997))
            .expect("ECPP prove must succeed");
        assert!(cert.verified, "ECPP independent verify failed for p={p}");
        ecpp_certs.push(cert);
    }
    let ecpp_verified = ecpp_certs.iter().filter(|c| c.verified).count();
    let ecpp_total_links: usize = ecpp_certs.iter().map(|c| c.links.len()).sum();
    let ecpp_total_trials: u64 = ecpp_certs
        .iter()
        .flat_map(|c| c.links.iter())
        .map(|l| l.curve_trials)
        .sum();
    let ecpp_mean_depth = (ecpp_total_links as f64) / (ecpp_certs.len() as f64);
    let ecpp_max_depth = ecpp_certs.iter().map(|c| c.links.len()).max().unwrap_or(0);
    let ecpp_mean_trials_per_step = (ecpp_total_trials as f64) / (ecpp_total_links as f64);
    let ecpp_mean_prove_ms =
        ecpp_certs.iter().map(|c| c.prove_ms).sum::<f64>() / (ecpp_certs.len() as f64);
    let ecpp_mean_verify_ms =
        ecpp_certs.iter().map(|c| c.verify_ms).sum::<f64>() / (ecpp_certs.len() as f64);

    // ------------------------------------------------------------------------
    // PANEL 2: 24 Matched CM Curves (12 j=0, 12 j=1728, 12b..18b)
    // ------------------------------------------------------------------------
    let mut rng_j0 = SplitMix64::new(s_p2_j0);
    let mut rng_j1728 = SplitMix64::new(s_p2_j1728);
    let mut cm_curves: Vec<CmCurveInstance> = Vec::with_capacity(p2_j0_bits.len() + p2_j1728_bits.len());
    for &b in &p2_j0_bits {
        cm_curves.push(sample_cm_j0_curve(&mut rng_j0, b));
    }
    for &b in &p2_j1728_bits {
        cm_curves.push(sample_cm_j1728_curve(&mut rng_j1728, b));
    }
    assert!(cm_curves.iter().all(|c| c.hilbert_zero_ok && c.endo_verified));

    let mut rng_cm_tgt = SplitMix64::new(s_p2_targets);
    let mut rng_glv = SplitMix64::new(s_p2_glv);

    struct CmBenchRow {
        cm: CmCurveInstance,
        std_mean_steps: f64,
        neg_mean_steps: f64,
        orb_mean_steps: f64,
        std_mean_fmul_eq: f64,
        neg_mean_fmul_eq: f64,
        orb_mean_fmul_eq: f64,
        std_mean_ms: f64,
        neg_mean_ms: f64,
        orb_mean_ms: f64,
        step_speedup_vs_std: f64,
        step_speedup_vs_neg: f64,
        fmul_speedup_vs_std: f64,
        fmul_speedup_vs_neg: f64,
        glv_short_fmul_eq: u64,
        glv_short_bound: u64,
        glv_short_ms: f64,
        glv_cold_fmul_eq: u64,
        glv_cold_bound: u64,
        glv_cold_ms: f64,
        solves_verified: usize,
    }

    let mut cm_bench_rows: Vec<CmBenchRow> = Vec::with_capacity(cm_curves.len());
    let mut cm_total_orb_solves = 0usize;
    let mut cm_total_orb_verified = 0usize;
    let mut cm_std_restarts = 0u64;
    let mut cm_neg_restarts = 0u64;
    let mut cm_orb_restarts = 0u64;

    for (idx, cm) in cm_curves.iter().enumerate() {
        let mode = match cm.family {
            CmFamily::J0 => RhoOrbitMode::CmMu6 {
                beta: cm.endo_fp_const,
                beta2: mul_mod(cm.endo_fp_const, cm.endo_fp_const, cm.curve.p),
                lam: cm.endo_lambda,
                lam2: mul_mod(cm.endo_lambda, cm.endo_lambda, cm.prime_order),
            },
            CmFamily::J1728 => RhoOrbitMode::CmMu4 {
                i_fp: cm.endo_fp_const,
                lam: cm.endo_lambda,
            },
        };

        let mut std_steps = 0.0;
        let mut neg_steps = 0.0;
        let mut orb_steps = 0.0;
        let mut std_fe = 0.0;
        let mut neg_fe = 0.0;
        let mut orb_fe = 0.0;
        let mut std_ms = 0.0;
        let mut neg_ms = 0.0;
        let mut orb_ms = 0.0;
        let mut ver = 0usize;

        for s in 0..p2_rho_seeds {
            let k_sec = rng_cm_tgt.gen_range(2, cm.prime_order - 1);
            let q = cm.curve.scalar_mul(cm.generator, k_sec);
            let wseed = s_p4_rho
                .wrapping_add((idx as u64) * 1009)
                .wrapping_add((s as u64) * 100_003);

            let r_std = pollard_rho_w16(&cm.curve, cm.prime_order, cm.generator, q, RhoOrbitMode::Std, wseed);
            let r_neg = pollard_rho_w16(&cm.curve, cm.prime_order, cm.generator, q, RhoOrbitMode::Neg, wseed);
            let r_orb = pollard_rho_w16(&cm.curve, cm.prime_order, cm.generator, q, mode, wseed);

            assert!(r_std.verified && r_std.k_rec == k_sec);
            assert!(r_neg.verified && r_neg.k_rec == k_sec);
            assert!(r_orb.verified && r_orb.k_rec == k_sec);
            ver += 1;
            cm_total_orb_solves += 1;
            cm_total_orb_verified += 1;
            cm_std_restarts += r_std.restarts;
            cm_neg_restarts += r_neg.restarts;
            cm_orb_restarts += r_orb.restarts;

            std_steps += r_std.steps as f64;
            neg_steps += r_neg.steps as f64;
            orb_steps += r_orb.steps as f64;
            std_fe += r_std.fmul_eq as f64;
            neg_fe += r_neg.fmul_eq as f64;
            orb_fe += r_orb.fmul_eq as f64;
            std_ms += r_std.wall_ms;
            neg_ms += r_neg.wall_ms;
            orb_ms += r_orb.wall_ms;
        }
        let denom = p2_rho_seeds as f64;
        std_steps /= denom;
        neg_steps /= denom;
        orb_steps /= denom;
        std_fe /= denom;
        neg_fe /= denom;
        orb_fe /= denom;
        std_ms /= denom;
        neg_ms /= denom;
        orb_ms /= denom;

        // 2D-GLV planted short-box vs cold uniform scalar
        let b_short = ((cm.prime_order as f64).powf(0.25).floor() as u64).max(2);
        let k1 = rng_glv.gen_range(1, b_short + 1);
        let k2 = rng_glv.gen_range(1, b_short + 1);
        let k_short = add_mod(k1, mul_mod(k2, cm.endo_lambda, cm.prime_order), cm.prime_order);
        let q_short = cm.curve.scalar_mul(cm.generator, k_short);
        let res_short = glv_2d_bsgs(cm, q_short, b_short, false);
        assert!(res_short.verified && res_short.k_rec == k_short);

        let k_cold = rng_glv.gen_range(2, cm.prime_order - 1);
        let q_cold = cm.curve.scalar_mul(cm.generator, k_cold);
        let b_cold = glv_cold_box_bound(cm.prime_order, cm.endo_lambda);
        let res_cold = glv_2d_bsgs(cm, q_cold, b_cold, true);
        assert!(res_cold.verified && res_cold.k_rec == k_cold);

        cm_bench_rows.push(CmBenchRow {
            cm: cm.clone(),
            std_mean_steps: std_steps,
            neg_mean_steps: neg_steps,
            orb_mean_steps: orb_steps,
            std_mean_fmul_eq: std_fe,
            neg_mean_fmul_eq: neg_fe,
            orb_mean_fmul_eq: orb_fe,
            std_mean_ms: std_ms,
            neg_mean_ms: neg_ms,
            orb_mean_ms: orb_ms,
            step_speedup_vs_std: std_steps / orb_steps,
            step_speedup_vs_neg: neg_steps / orb_steps,
            fmul_speedup_vs_std: std_fe / orb_fe,
            fmul_speedup_vs_neg: neg_fe / orb_fe,
            glv_short_fmul_eq: res_short.fmul_eq,
            glv_short_bound: b_short,
            glv_short_ms: res_short.wall_ms,
            glv_cold_fmul_eq: res_cold.fmul_eq,
            glv_cold_bound: b_cold,
            glv_cold_ms: res_cold.wall_ms,
            solves_verified: ver,
        });
    }

    // ------------------------------------------------------------------------
    // PANEL 3: 32 Cold Prime-Order Curves (12b..20b), D_0, Exact h(D_0), Brauer-Siegel
    // ------------------------------------------------------------------------
    let sieve = SpfSieve::new(1 << 22);
    let mut rng_cold = SplitMix64::new(s_p3_cold);
    let mut cold_curves: Vec<ColdCurveInstance> = Vec::with_capacity(p3_cold_bits.len());
    for &bits in &p3_cold_bits {
        cold_curves.push(sample_cold_prime_order_curve(&mut rng_cold, bits, &sieve));
    }

    let small_d_hits = cold_curves.iter().filter(|c| c.small_d_hit).count();
    let small_d0_hits = cold_curves.iter().filter(|c| c.small_d0_hit).count();
    let p3_log2_p: Vec<f64> = cold_curves.iter().map(|c| (c.curve.p as f64).log2()).collect();
    let p3_log2_d: Vec<f64> = cold_curves.iter().map(|c| ((-c.disc) as f64).log2()).collect();
    let p3_log2_d0: Vec<f64> = cold_curves.iter().map(|c| ((-c.d0) as f64).log2()).collect();
    let p3_log2_h: Vec<f64> = cold_curves.iter().map(|c| (c.h_d0 as f64).log2()).collect();
    let p3_log2_hd: Vec<f64> = cold_curves.iter().map(|c| (c.h_d as f64).log2()).collect();
    let p3_log2_modp_bits: Vec<f64> = cold_curves.iter().map(|c| c.mod_p_bits.log2()).collect();
    let p3_log2_total_bits: Vec<f64> = cold_curves.iter().map(|c| c.total_hilbert_bits.log2()).collect();
    let p3_log2_total_bits_order: Vec<f64> = cold_curves.iter().map(|c| c.total_hilbert_bits_order.log2()).collect();

    let ols_d = ols_with_bootstrap_ci(&p3_log2_p, &p3_log2_d, boot_resamples, s_boot);
    let ols_d0 = ols_with_bootstrap_ci(&p3_log2_p, &p3_log2_d0, boot_resamples, s_boot + 1);
    let ols_h_d0 = ols_with_bootstrap_ci(&p3_log2_p, &p3_log2_h, boot_resamples, s_boot + 2);
    let ols_h_d = ols_with_bootstrap_ci(&p3_log2_p, &p3_log2_hd, boot_resamples, s_boot + 5);
    let ols_modp_bits = ols_with_bootstrap_ci(&p3_log2_p, &p3_log2_modp_bits, boot_resamples, s_boot + 3);
    let ols_total_bits = ols_with_bootstrap_ci(&p3_log2_p, &p3_log2_total_bits, boot_resamples, s_boot + 4);
    let ols_total_bits_order = ols_with_bootstrap_ci(&p3_log2_p, &p3_log2_total_bits_order, boot_resamples, s_boot + 6);

    // Exact v=1 (D == D_0) subset OLS to quantify conductor-outlier variance transparently
    let v1_lp: Vec<f64> = cold_curves.iter().filter(|c| c.conductor == 1).map(|c| (c.curve.p as f64).log2()).collect();
    let v1_ld0: Vec<f64> = cold_curves.iter().filter(|c| c.conductor == 1).map(|c| ((-c.d0) as f64).log2()).collect();
    let v1_lh0: Vec<f64> = cold_curves.iter().filter(|c| c.conductor == 1).map(|c| (c.h_d0 as f64).log2()).collect();
    let v1_lbits: Vec<f64> = cold_curves.iter().filter(|c| c.conductor == 1).map(|c| c.total_hilbert_bits.log2()).collect();
    let ols_v1_d0 = ols_with_bootstrap_ci(&v1_lp, &v1_ld0, boot_resamples, s_boot + 21);
    let ols_v1_h0 = ols_with_bootstrap_ci(&v1_lp, &v1_lh0, boot_resamples, s_boot + 22);
    let ols_v1_bits = ols_with_bootstrap_ci(&v1_lp, &v1_lbits, boot_resamples, s_boot + 23);

    let mut conductors: Vec<u64> = cold_curves.iter().map(|c| c.conductor).collect();
    conductors.sort_unstable();
    let median_conductor = conductors[conductors.len() / 2];

    // ------------------------------------------------------------------------
    // PANEL 4: Head-to-Head Live ECDLP Benchmarks (28 Cold 12b..18b + 24 CM)
    // ------------------------------------------------------------------------
    struct ColdBenchRow {
        bits: u32,
        p: u64,
        order: u64,
        h_d0: u64,
        std_rho_mean_steps: f64,
        std_rho_mean_fmul_eq: f64,
        std_rho_mean_ms: f64,
        neg_rho_mean_steps: f64,
        neg_rho_mean_fmul_eq: f64,
        neg_rho_mean_ms: f64,
        neg_s_rho: f64,
        class_enum_plus_tree_fmul_eq: u64,
        class_enum_plus_tree_ms: f64,
        s3_fb_size: usize,
        s3_probes: u64,
        s3_relations: u64,
        s3_fmul_eq: u64,
        s3_ms: f64,
        s3_verified: bool,
        s3_loses_to_rho: bool,
    }

    let mut rng_cold_tgt = SplitMix64::new(s_p4_targets);
    let mut cold_bench_rows: Vec<ColdBenchRow> = Vec::with_capacity(p4_cold_count);
    let mut cold_rho_solves = 0usize;
    let mut cold_rho_verified = 0usize;
    let mut cold_std_restarts = 0u64;
    let mut cold_neg_restarts = 0u64;
    let mut s3_total_verified = 0usize;
    let mut s3_total_s3_rels = 0u64;
    let mut s3_loses_count = 0usize;

    for (idx, cold) in cold_curves.iter().take(p4_cold_count).enumerate() {
        let mut std_steps = 0.0;
        let mut std_fe = 0.0;
        let mut std_ms = 0.0;
        let mut neg_steps = 0.0;
        let mut neg_fe = 0.0;
        let mut neg_ms = 0.0;

        let mut primary_k = 0u64;
        let mut primary_q = Point::Inf;

        for s in 0..p4_rho_seeds {
            let k_sec = rng_cold_tgt.gen_range(2, cold.order - 1);
            let q = cold.curve.scalar_mul(cold.generator, k_sec);
            if s == 0 {
                primary_k = k_sec;
                primary_q = q;
            }
            let wseed = s_p4_rho
                .wrapping_add(500_000)
                .wrapping_add((idx as u64) * 2003)
                .wrapping_add((s as u64) * 200_003);
            let r_std = pollard_rho_w16(&cold.curve, cold.order, cold.generator, q, RhoOrbitMode::Std, wseed);
            let r_neg = pollard_rho_w16(&cold.curve, cold.order, cold.generator, q, RhoOrbitMode::Neg, wseed);
            assert!(r_std.verified && r_std.k_rec == k_sec);
            assert!(r_neg.verified && r_neg.k_rec == k_sec);
            cold_rho_solves += 1;
            cold_rho_verified += 1;
            cold_std_restarts += r_std.restarts;
            cold_neg_restarts += r_neg.restarts;

            std_steps += r_std.steps as f64;
            std_fe += r_std.fmul_eq as f64;
            std_ms += r_std.wall_ms;
            neg_steps += r_neg.steps as f64;
            neg_fe += r_neg.fmul_eq as f64;
            neg_ms += r_neg.wall_ms;
        }
        let d = p4_rho_seeds as f64;
        std_steps /= d;
        std_fe /= d;
        std_ms /= d;
        neg_steps /= d;
        neg_fe /= d;
        neg_ms /= d;
        let neg_s_rho = neg_steps / (cold.order as f64).sqrt();

        // Full reduced-form enumeration + counted degree-h(D) Frobenius-order Hilbert polynomial product-tree build mod p
        let (tree_fe, tree_ms) = hilbert_poly_tree_build_cost(cold.curve.p, cold.h_d, s_p4_s3 + idx as u64);
        let cg_total_fe = cold.form_enum_ops + tree_fe;
        let cg_total_ms = cold.form_enum_ms + tree_ms;

        // Genuine prime-field S_3 m=2 index calculus (signed-graph cycle closure)
        let s3_res = s3_ic_m2_solve(
            &cold.curve,
            cold.order,
            cold.generator,
            primary_q,
            s_p4_s3.wrapping_add((idx as u64) * 7919),
        );
        assert!(s3_res.verified && s3_res.k_rec == primary_k);
        s3_total_verified += 1;
        s3_total_s3_rels += s3_res.s3_verified_relations;
        let s3_loses = (s3_res.fmul_eq as f64) > neg_fe;
        if s3_loses {
            s3_loses_count += 1;
        }

        cold_bench_rows.push(ColdBenchRow {
            bits: cold.bits,
            p: cold.curve.p,
            order: cold.order,
            h_d0: cold.h_d0,
            std_rho_mean_steps: std_steps,
            std_rho_mean_fmul_eq: std_fe,
            std_rho_mean_ms: std_ms,
            neg_rho_mean_steps: neg_steps,
            neg_rho_mean_fmul_eq: neg_fe,
            neg_rho_mean_ms: neg_ms,
            neg_s_rho,
            class_enum_plus_tree_fmul_eq: cg_total_fe,
            class_enum_plus_tree_ms: cg_total_ms,
            s3_fb_size: s3_res.fb_size,
            s3_probes: s3_res.probes,
            s3_relations: s3_res.relations,
            s3_fmul_eq: s3_res.fmul_eq,
            s3_ms: s3_res.wall_ms,
            s3_verified: s3_res.verified,
            s3_loses_to_rho: s3_loses,
        });
    }

    // Correlation between h(D_0) / sqrt(p) and normalized cold Pollard-rho work S_rho
    let norm_h: Vec<f64> = cold_bench_rows
        .iter()
        .map(|r| (r.h_d0 as f64) / (r.p as f64).sqrt())
        .collect();
    let s_rhos: Vec<f64> = cold_bench_rows.iter().map(|r| r.neg_s_rho).collect();
    let corr_h_vs_rho = pearson_r(&norm_h, &s_rhos);

    // OLS scaling fits with 2000-resample bootstrap 95% CIs
    let cold_log2_n: Vec<f64> = cold_bench_rows.iter().map(|r| (r.order as f64).log2()).collect();
    let cold_neg_log2_fe: Vec<f64> = cold_bench_rows.iter().map(|r| r.neg_rho_mean_fmul_eq.log2()).collect();
    let cold_std_log2_fe: Vec<f64> = cold_bench_rows.iter().map(|r| r.std_rho_mean_fmul_eq.log2()).collect();
    let cg_log2_fe: Vec<f64> = cold_bench_rows
        .iter()
        .map(|r| (r.class_enum_plus_tree_fmul_eq as f64).log2())
        .collect();
    let s3_log2_fe: Vec<f64> = cold_bench_rows.iter().map(|r| (r.s3_fmul_eq as f64).log2()).collect();

    let cm_log2_n: Vec<f64> = cm_bench_rows.iter().map(|r| (r.cm.prime_order as f64).log2()).collect();
    let cm_orb_log2_fe: Vec<f64> = cm_bench_rows.iter().map(|r| r.orb_mean_fmul_eq.log2()).collect();
    let cm_std_log2_fe: Vec<f64> = cm_bench_rows.iter().map(|r| r.std_mean_fmul_eq.log2()).collect();
    let glv_short_log2_fe: Vec<f64> = cm_bench_rows.iter().map(|r| (r.glv_short_fmul_eq as f64).log2()).collect();
    let glv_cold_log2_fe: Vec<f64> = cm_bench_rows.iter().map(|r| (r.glv_cold_fmul_eq as f64).log2()).collect();

    let ols_cold_neg = ols_with_bootstrap_ci(&cold_log2_n, &cold_neg_log2_fe, boot_resamples, s_boot + 11);
    let ols_cold_std = ols_with_bootstrap_ci(&cold_log2_n, &cold_std_log2_fe, boot_resamples, s_boot + 12);
    let ols_cm_orb = ols_with_bootstrap_ci(&cm_log2_n, &cm_orb_log2_fe, boot_resamples, s_boot + 13);
    let ols_cm_std = ols_with_bootstrap_ci(&cm_log2_n, &cm_std_log2_fe, boot_resamples, s_boot + 14);
    let ols_cg_cost = ols_with_bootstrap_ci(&cold_log2_n, &cg_log2_fe, boot_resamples, s_boot + 15);
    let ols_s3_ic = ols_with_bootstrap_ci(&cold_log2_n, &s3_log2_fe, boot_resamples, s_boot + 16);
    let ols_glv_short = ols_with_bootstrap_ci(&cm_log2_n, &glv_short_log2_fe, boot_resamples, s_boot + 17);
    let ols_glv_cold = ols_with_bootstrap_ci(&cm_log2_n, &glv_cold_log2_fe, boot_resamples, s_boot + 18);

    // CM speedup means separated by j=0 (mu_6) vs j=1728 (mu_4)
    let j0_rows: Vec<&CmBenchRow> = cm_bench_rows.iter().filter(|r| r.cm.family == CmFamily::J0).collect();
    let j1728_rows: Vec<&CmBenchRow> = cm_bench_rows.iter().filter(|r| r.cm.family == CmFamily::J1728).collect();
    let j0_x: Vec<f64> = j0_rows.iter().map(|r| (r.cm.prime_order as f64).log2()).collect();
    let j0_y_orb: Vec<f64> = j0_rows.iter().map(|r| r.orb_mean_fmul_eq.log2()).collect();
    let j1728_x: Vec<f64> = j1728_rows.iter().map(|r| (r.cm.prime_order as f64).log2()).collect();
    let j1728_y_orb: Vec<f64> = j1728_rows.iter().map(|r| r.orb_mean_fmul_eq.log2()).collect();
    let ols_cm_orb_j0 = ols_with_bootstrap_ci(&j0_x, &j0_y_orb, boot_resamples, s_boot + 24);
    let ols_cm_orb_j1728 = ols_with_bootstrap_ci(&j1728_x, &j1728_y_orb, boot_resamples, s_boot + 25);

    // High-statistics 32-seed confirmation on the 12 j=0 curves (confirms 4-seed dip -> 0.50)
    let mut j0_32_y: Vec<f64> = Vec::with_capacity(j0_rows.len());
    let mut rng_32 = SplitMix64::new(s_p2_targets ^ 0x5555_aaaa_3333_cccc);
    for (idx, r) in j0_rows.iter().enumerate() {
        let cm = &r.cm;
        let mode = RhoOrbitMode::CmMu6 {
            beta: cm.endo_fp_const,
            beta2: mul_mod(cm.endo_fp_const, cm.endo_fp_const, cm.curve.p),
            lam: cm.endo_lambda,
            lam2: mul_mod(cm.endo_lambda, cm.endo_lambda, cm.prime_order),
        };
        let mut fe_sum = 0.0;
        for t in 0..32usize {
            let k = rng_32.gen_range(2, cm.prime_order - 1);
            let q = cm.curve.scalar_mul(cm.generator, k);
            let ws = s_p4_rho
                .wrapping_add(900_000)
                .wrapping_add((idx as u64) * 4099)
                .wrapping_add((t as u64) * 31337);
            let res = pollard_rho_w16(&cm.curve, cm.prime_order, cm.generator, q, mode, ws);
            assert!(res.verified && res.k_rec == k);
            fe_sum += res.fmul_eq as f64;
        }
        j0_32_y.push((fe_sum / 32.0).log2());
    }
    let ols_cm_orb_j0_32seed = ols_with_bootstrap_ci(&j0_x, &j0_32_y, boot_resamples, s_boot + 26);
    let mean_f = |it: Vec<f64>| it.iter().sum::<f64>() / (it.len() as f64);

    let j0_step_vs_std = mean_f(j0_rows.iter().map(|r| r.step_speedup_vs_std).collect());
    let j0_step_vs_neg = mean_f(j0_rows.iter().map(|r| r.step_speedup_vs_neg).collect());
    let j0_fmul_vs_std = mean_f(j0_rows.iter().map(|r| r.fmul_speedup_vs_std).collect());
    let j0_fmul_vs_neg = mean_f(j0_rows.iter().map(|r| r.fmul_speedup_vs_neg).collect());
    let j1728_step_vs_std = mean_f(j1728_rows.iter().map(|r| r.step_speedup_vs_std).collect());
    let j1728_step_vs_neg = mean_f(j1728_rows.iter().map(|r| r.step_speedup_vs_neg).collect());
    let j1728_fmul_vs_std = mean_f(j1728_rows.iter().map(|r| r.fmul_speedup_vs_std).collect());
    let j1728_fmul_vs_neg = mean_f(j1728_rows.iter().map(|r| r.fmul_speedup_vs_neg).collect());

    let bits18_cold: Vec<&ColdBenchRow> = cold_bench_rows.iter().filter(|r| r.bits == 18).collect();
    let b18_rho_fe = mean_f(bits18_cold.iter().map(|r| r.neg_rho_mean_fmul_eq).collect());
    let b18_cg_fe = mean_f(bits18_cold.iter().map(|r| r.class_enum_plus_tree_fmul_eq as f64).collect());
    let b18_s3_fe = mean_f(bits18_cold.iter().map(|r| r.s3_fmul_eq as f64).collect());

    let wall_total_s = t_total.elapsed().as_secs_f64();

    // ------------------------------------------------------------------------
    // Serialize complete JSON output
    // ------------------------------------------------------------------------
    let mut out = String::with_capacity(65536);
    out.push_str("{\n");
    out.push_str("  \"study_id\": \"PRIME-CM-HILBERT-CLASS-POLY-BRAUER-SIEGEL-EC-20261225\",\n");
    out.push_str("  \"expspec_id\": \"EXP-PCMH-001\",\n");
    out.push_str(&format!("  \"total_wall_s\": {:.4},\n", wall_total_s));

    // Panel 1 summary
    out.push_str("  \"panel1_summary\": {\n");
    out.push_str(&format!("    \"cm_discriminants_total\": {},\n", HILBERT_POLYS_H1_H2.len()));
    out.push_str("    \"cm_h1_count\": 13,\n");
    out.push_str("    \"cm_h2_count\": 7,\n");
    out.push_str(&format!("    \"cm_constructions_total\": {},\n", cm_rows.len()));
    out.push_str(&format!("    \"cm_constructions_verified\": {},\n", cm_verified));
    out.push_str(&format!("    \"ecpp_primes_total\": {},\n", ecpp_certs.len()));
    out.push_str(&format!("    \"ecpp_primes_verified\": {},\n", ecpp_verified));
    out.push_str(&format!("    \"ecpp_total_links\": {},\n", ecpp_total_links));
    out.push_str(&format!("    \"ecpp_mean_depth\": {:.4},\n", ecpp_mean_depth));
    out.push_str(&format!("    \"ecpp_max_depth\": {},\n", ecpp_max_depth));
    out.push_str(&format!("    \"ecpp_mean_trials_per_step\": {:.4},\n", ecpp_mean_trials_per_step));
    out.push_str(&format!("    \"ecpp_mean_prove_ms\": {:.4},\n", ecpp_mean_prove_ms));
    out.push_str(&format!("    \"ecpp_mean_verify_ms\": {:.4}\n", ecpp_mean_verify_ms));
    out.push_str("  },\n");

    // Panel 1 ECPP rows
    out.push_str("  \"panel1_ecpp_rows\": [\n");
    for (idx, c) in ecpp_certs.iter().enumerate() {
        let trials: u64 = c.links.iter().map(|l| l.curve_trials).sum();
        let comma = if idx + 1 == ecpp_certs.len() { "" } else { "," };
        out.push_str(&format!(
            "    {{\"bits\":{},\"prime\":{},\"depth\":{},\"total_trials\":{},\"mean_trials_per_step\":{:.3},\"base_prime\":{},\"prove_ms\":{:.4},\"verify_ms\":{:.4},\"verified\":{}}}{}\n",
            c.bits,
            c.prime,
            c.links.len(),
            trials,
            (trials as f64) / (c.links.len().max(1) as f64),
            c.base_prime,
            c.prove_ms,
            c.verify_ms,
            c.verified,
            comma
        ));
    }
    out.push_str("  ],\n");

    // Panel 2 summary
    out.push_str("  \"panel2_summary\": {\n");
    out.push_str(&format!("    \"cm_curves_total\": {},\n", cm_bench_rows.len()));
    out.push_str(&format!("    \"j0_curves\": {},\n", j0_rows.len()));
    out.push_str(&format!("    \"j1728_curves\": {},\n", j1728_rows.len()));
    out.push_str(&format!("    \"hilbert_zero_verified\": {},\n", cm_curves.iter().filter(|c| c.hilbert_zero_ok).count()));
    out.push_str(&format!("    \"endo_verified\": {},\n", cm_curves.iter().filter(|c| c.endo_verified).count()));
    out.push_str(&format!("    \"cm_orbit_solves_total\": {},\n", cm_total_orb_solves));
    out.push_str(&format!("    \"cm_orbit_solves_verified\": {},\n", cm_total_orb_verified));
    out.push_str(&format!("    \"cm_std_restarts\": {},\n", cm_std_restarts));
    out.push_str(&format!("    \"cm_neg_restarts\": {},\n", cm_neg_restarts));
    out.push_str(&format!("    \"cm_orb_restarts\": {},\n", cm_orb_restarts));
    out.push_str(&format!("    \"j0_mean_step_speedup_vs_std\": {:.4},\n", j0_step_vs_std));
    out.push_str(&format!("    \"j0_mean_step_speedup_vs_neg\": {:.4},\n", j0_step_vs_neg));
    out.push_str(&format!("    \"j0_mean_fmul_speedup_vs_std\": {:.4},\n", j0_fmul_vs_std));
    out.push_str(&format!("    \"j0_mean_fmul_speedup_vs_neg\": {:.4},\n", j0_fmul_vs_neg));
    out.push_str(&format!("    \"j1728_mean_step_speedup_vs_std\": {:.4},\n", j1728_step_vs_std));
    out.push_str(&format!("    \"j1728_mean_step_speedup_vs_neg\": {:.4},\n", j1728_step_vs_neg));
    out.push_str(&format!("    \"j1728_mean_fmul_speedup_vs_std\": {:.4},\n", j1728_fmul_vs_std));
    out.push_str(&format!("    \"j1728_mean_fmul_speedup_vs_neg\": {:.4},\n", j1728_fmul_vs_neg));
    out.push_str(&format!("    \"ols_cm_orbit_rho_fmul_eq\": {},\n", fmt_ols(&ols_cm_orb)));
    out.push_str(&format!("    \"ols_cm_orbit_rho_j0\": {},\n", fmt_ols(&ols_cm_orb_j0)));
    out.push_str(&format!("    \"ols_cm_orbit_rho_j0_32seed\": {},\n", fmt_ols(&ols_cm_orb_j0_32seed)));
    out.push_str(&format!("    \"ols_cm_orbit_rho_j1728\": {},\n", fmt_ols(&ols_cm_orb_j1728)));
    out.push_str(&format!("    \"ols_cm_std_rho_fmul_eq\": {},\n", fmt_ols(&ols_cm_std)));
    out.push_str(&format!("    \"ols_glv_short_fmul_eq\": {},\n", fmt_ols(&ols_glv_short)));
    out.push_str(&format!("    \"ols_glv_cold_fmul_eq\": {}\n", fmt_ols(&ols_glv_cold)));
    out.push_str("  },\n");

    // Panel 2 rows
    out.push_str("  \"panel2_cm_rows\": [\n");
    for (idx, r) in cm_bench_rows.iter().enumerate() {
        let fam = if r.cm.family == CmFamily::J0 { "j0" } else { "j1728" };
        let comma = if idx + 1 == cm_bench_rows.len() { "" } else { "," };
        out.push_str(&format!(
            "    {{\"family\":\"{}\",\"bits\":{},\"p\":{},\"prime_order\":{},\"cofactor\":{},\"aut_order\":{},\"std_steps\":{:.2},\"neg_steps\":{:.2},\"orb_steps\":{:.2},\"std_fmul_eq\":{:.1},\"neg_fmul_eq\":{:.1},\"orb_fmul_eq\":{:.1},\"std_ms\":{:.4},\"neg_ms\":{:.4},\"orb_ms\":{:.4},\"step_speedup_vs_std\":{:.4},\"step_speedup_vs_neg\":{:.4},\"fmul_speedup_vs_std\":{:.4},\"fmul_speedup_vs_neg\":{:.4},\"glv_short_bound\":{},\"glv_short_fmul_eq\":{},\"glv_short_ms\":{:.4},\"glv_cold_bound\":{},\"glv_cold_fmul_eq\":{},\"glv_cold_ms\":{:.4},\"solves_verified\":{}}}{}\n",
            fam,
            r.cm.bits,
            r.cm.curve.p,
            r.cm.prime_order,
            r.cm.cofactor,
            r.cm.aut_order(),
            r.std_mean_steps,
            r.neg_mean_steps,
            r.orb_mean_steps,
            r.std_mean_fmul_eq,
            r.neg_mean_fmul_eq,
            r.orb_mean_fmul_eq,
            r.std_mean_ms,
            r.neg_mean_ms,
            r.orb_mean_ms,
            r.step_speedup_vs_std,
            r.step_speedup_vs_neg,
            r.fmul_speedup_vs_std,
            r.fmul_speedup_vs_neg,
            r.glv_short_bound,
            r.glv_short_fmul_eq,
            r.glv_short_ms,
            r.glv_cold_bound,
            r.glv_cold_fmul_eq,
            r.glv_cold_ms,
            r.solves_verified,
            comma
        ));
    }
    out.push_str("  ],\n");

    // Panel 3 summary
    out.push_str("  \"panel3_summary\": {\n");
    out.push_str(&format!("    \"cold_curves_total\": {},\n", cold_curves.len()));
    out.push_str(&format!("    \"small_d_hits_le_163\": {},\n", small_d_hits));
    out.push_str(&format!("    \"small_d0_hits_le_163\": {},\n", small_d0_hits));
    out.push_str(&format!("    \"median_conductor_v\": {},\n", median_conductor));
    out.push_str(&format!("    \"max_h_d0\": {},\n", cold_curves.iter().map(|c| c.h_d0).max().unwrap_or(0)));
    out.push_str(&format!("    \"min_h_d0\": {},\n", cold_curves.iter().map(|c| c.h_d0).min().unwrap_or(0)));
    out.push_str(&format!("    \"ols_log2_abs_d_vs_log2_p\": {},\n", fmt_ols(&ols_d)));
    out.push_str(&format!("    \"ols_log2_abs_d0_vs_log2_p\": {},\n", fmt_ols(&ols_d0)));
    out.push_str(&format!("    \"ols_log2_h_d0_vs_log2_p\": {},\n", fmt_ols(&ols_h_d0)));
    out.push_str(&format!("    \"ols_log2_h_d_vs_log2_p\": {},\n", fmt_ols(&ols_h_d)));
    out.push_str(&format!("    \"ols_log2_modp_bits_vs_log2_p\": {},\n", fmt_ols(&ols_modp_bits)));
    out.push_str(&format!("    \"ols_log2_total_hilbert_bits_vs_log2_p\": {},\n", fmt_ols(&ols_total_bits)));
    out.push_str(&format!("    \"ols_log2_total_hilbert_bits_order_vs_log2_p\": {},\n", fmt_ols(&ols_total_bits_order)));
    out.push_str(&format!("    \"v1_subset_count\": {},\n", v1_lp.len()));
    out.push_str(&format!("    \"ols_v1_abs_d0_vs_log2_p\": {},\n", fmt_ols(&ols_v1_d0)));
    out.push_str(&format!("    \"ols_v1_h_d0_vs_log2_p\": {},\n", fmt_ols(&ols_v1_h0)));
    out.push_str(&format!("    \"ols_v1_total_bits_vs_log2_p\": {},\n", fmt_ols(&ols_v1_bits)));
    out.push_str(&format!("    \"pearson_r_h_norm_vs_s_rho\": {:.6}\n", corr_h_vs_rho));
    out.push_str("  },\n");

    // Panel 3 rows
    out.push_str("  \"panel3_cold_rows\": [\n");
    for (idx, c) in cold_curves.iter().enumerate() {
        let comma = if idx + 1 == cold_curves.len() { "" } else { "," };
        out.push_str(&format!(
            "    {{\"bits\":{},\"p\":{},\"order\":{},\"trace\":{},\"disc\":{},\"d0\":{},\"conductor\":{},\"h_d0\":{},\"h_d\":{},\"j_inv\":{},\"enge_height_bits\":{:.2},\"mod_p_bits\":{:.2},\"total_hilbert_bits\":{:.2},\"total_hilbert_bits_order\":{:.2},\"small_d_hit\":{},\"form_enum_ops\":{},\"form_enum_ms\":{:.4}}}{}\n",
            c.bits,
            c.curve.p,
            c.order,
            c.trace,
            c.disc,
            c.d0,
            c.conductor,
            c.h_d0,
            c.h_d,
            c.j_inv,
            c.enge_height_bits,
            c.mod_p_bits,
            c.total_hilbert_bits,
            c.total_hilbert_bits_order,
            c.small_d_hit,
            c.form_enum_ops,
            c.form_enum_ms,
            comma
        ));
    }
    out.push_str("  ],\n");

    // Panel 4 summary
    out.push_str("  \"panel4_summary\": {\n");
    out.push_str(&format!("    \"cold_bench_curves\": {},\n", cold_bench_rows.len()));
    out.push_str(&format!("    \"cold_rho_solves_total\": {},\n", cold_rho_solves));
    out.push_str(&format!("    \"cold_rho_solves_verified\": {},\n", cold_rho_verified));
    out.push_str(&format!("    \"cold_std_restarts\": {},\n", cold_std_restarts));
    out.push_str(&format!("    \"cold_neg_restarts\": {},\n", cold_neg_restarts));
    out.push_str(&format!("    \"cm_orbit_solves_verified\": {},\n", cm_total_orb_verified));
    out.push_str("    \"cm_class_group_dlp_relations\": 0,\n");
    out.push_str(&format!("    \"s3_ic_m2_verified\": {},\n", s3_total_verified));
    out.push_str(&format!("    \"s3_ic_m2_verified_relations\": {},\n", s3_total_s3_rels));
    out.push_str(&format!("    \"s3_ic_m2_loses_to_rho\": {},\n", s3_loses_count));
    out.push_str(&format!("    \"bits18_mean_cold_rho_neg_fmul_eq\": {:.1},\n", b18_rho_fe));
    out.push_str(&format!("    \"bits18_mean_cg_tree_fmul_eq\": {:.1},\n", b18_cg_fe));
    out.push_str(&format!("    \"bits18_mean_s3_ic_fmul_eq\": {:.1},\n", b18_s3_fe));
    out.push_str(&format!("    \"bits18_s3_over_rho_ratio\": {:.3},\n", b18_s3_fe / b18_rho_fe));
    out.push_str(&format!("    \"bits18_cg_tree_over_rho_ratio\": {:.3},\n", b18_cg_fe / b18_rho_fe));
    out.push_str(&format!("    \"ols_cold_pollard_rho_w16_neg\": {},\n", fmt_ols(&ols_cold_neg)));
    out.push_str(&format!("    \"ols_cold_pollard_rho_w16_std\": {},\n", fmt_ols(&ols_cold_std)));
    out.push_str(&format!("    \"ols_cm_orbit_rho_w16\": {},\n", fmt_ols(&ols_cm_orb)));
    out.push_str(&format!("    \"ols_cm_class_group_form_enum_cost\": {},\n", fmt_ols(&ols_cg_cost)));
    out.push_str(&format!("    \"ols_s3_ic_m2\": {}\n", fmt_ols(&ols_s3_ic)));
    out.push_str("  },\n");

    // Panel 4 rows
    out.push_str("  \"panel4_bench_rows\": [\n");
    for (idx, r) in cold_bench_rows.iter().enumerate() {
        let comma = if idx + 1 == cold_bench_rows.len() { "" } else { "," };
        out.push_str(&format!(
            "    {{\"bits\":{},\"p\":{},\"order\":{},\"h_d0\":{},\"std_rho_steps\":{:.2},\"std_rho_fmul_eq\":{:.1},\"std_rho_ms\":{:.4},\"neg_rho_steps\":{:.2},\"neg_rho_fmul_eq\":{:.1},\"neg_rho_ms\":{:.4},\"neg_s_rho\":{:.4},\"cg_tree_fmul_eq\":{},\"cg_tree_ms\":{:.4},\"s3_fb_size\":{},\"s3_probes\":{},\"s3_relations\":{},\"s3_fmul_eq\":{},\"s3_ms\":{:.4},\"s3_verified\":{},\"s3_loses_to_rho\":{}}}{}\n",
            r.bits,
            r.p,
            r.order,
            r.h_d0,
            r.std_rho_mean_steps,
            r.std_rho_mean_fmul_eq,
            r.std_rho_mean_ms,
            r.neg_rho_mean_steps,
            r.neg_rho_mean_fmul_eq,
            r.neg_rho_mean_ms,
            r.neg_s_rho,
            r.class_enum_plus_tree_fmul_eq,
            r.class_enum_plus_tree_ms,
            r.s3_fb_size,
            r.s3_probes,
            r.s3_relations,
            r.s3_fmul_eq,
            r.s3_ms,
            r.s3_verified,
            r.s3_loses_to_rho,
            comma
        ));
    }
    out.push_str("  ]\n");
    out.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create out parent");
    }
    fs::write(&out_path, &out).expect("write results.json");

    println!("Wave 83A complete in {:.3}s", wall_total_s);
    println!(
        "  P1: CM {}/{} verified | ECPP {}/{} verified (mean depth {:.2}, mean trials/step {:.2})",
        cm_verified,
        cm_rows.len(),
        ecpp_verified,
        ecpp_certs.len(),
        ecpp_mean_depth,
        ecpp_mean_trials_per_step
    );
    println!(
        "  P2: j=0 step speedup {:.3}x vs std ({:.3}x vs neg) | j=1728 {:.3}x vs std ({:.3}x vs neg) | restarts std/neg/orb={}/{}/{} | GLV short {:.4} vs cold {:.4}",
        j0_step_vs_std, j0_step_vs_neg, j1728_step_vs_std, j1728_step_vs_neg, cm_std_restarts, cm_neg_restarts, cm_orb_restarts, ols_glv_short.slope, ols_glv_cold.slope
    );
    println!(
        "  P3: small-|D| hits={} | |D| slope {:.4} | |D_0| slope {:.4} | h(D) slope {:.4} [{:.4},{:.4}] | h(D_0) slope {:.4} | order_bits slope {:.4} | r(h/sqrt(p), S_rho)={:.4}",
        small_d_hits, ols_d.slope, ols_d0.slope, ols_h_d.slope, ols_h_d.ci95_lo, ols_h_d.ci95_hi, ols_h_d0.slope, ols_total_bits_order.slope, corr_h_vs_rho
    );
    println!(
        "  P4: cold_rho_neg {:.4} (restarts={}) | cm_orbit_rho {:.4} | cg_tree {:.4} (0 rels) | s3_ic_m2 {:.4} (loses {}/{})",
        ols_cold_neg.slope, cold_neg_restarts, ols_cm_orb.slope, ols_cg_cost.slope, ols_s3_ic.slope, s3_loses_count, cold_bench_rows.len()
    );
}
