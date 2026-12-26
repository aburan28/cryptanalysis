#![forbid(unsafe_code)]

use prime_monsky_washnitzer_coleman::{
    compute_six_channel_stats, generate_anomalous_curve, kedlaya_frobenius_matrix, mod_add,
    mod_inv, mod_mul, ols_slope_ci95, pollard_rho_w16, pollard_rho_w16_ram_bytes, unit_root_mod_pk,
    FpCurve, FpPoint, SeedsConfig, SixChannelStats, SplitMix64, ZpkCurve,
};
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn fmt_f64(v: f64) -> String {
    if v.is_finite() {
        format!("{v:.8}")
    } else {
        "0.0".to_string()
    }
}

fn stats_to_json(label: &str, s: &SixChannelStats) -> String {
    format!(
        "{{\"recipe\":\"{label}\",\"n_points\":{},\"lsb_z\":{},\"msb_z\":{},\"half_z\":{},\"pearson_r\":{},\"pearson_z\":{},\"auc\":{},\"auc_z\":{},\"mi_raw_bits\":{},\"mi_bias_corrected_bits\":{},\"mi_z\":{},\"max_abs_z\":{}}}",
        s.n_points,
        fmt_f64(s.lsb_z),
        fmt_f64(s.msb_z),
        fmt_f64(s.half_z),
        fmt_f64(s.pearson_r),
        fmt_f64(s.pearson_z),
        fmt_f64(s.auc),
        fmt_f64(s.auc_z),
        fmt_f64(s.mi_raw_bits),
        fmt_f64(s.mi_bias_corrected_bits),
        fmt_f64(s.mi_z),
        fmt_f64(s.max_abs_z),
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
    assert!(!seeds_path.is_empty(), "--seeds is required");
    assert!(!out_path.is_empty(), "--out is required");

    let t_total = Instant::now();
    let seeds_text = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");
    let cfg = SeedsConfig::parse(&seeds_text);

    // -----------------------------------------------------------------------
    // Panel 1A: Exact Kedlaya / Monsky-Washnitzer 2x2 Frobenius Matrix M_F mod p^3
    // -----------------------------------------------------------------------
    let t_p1a = Instant::now();
    let mut rng_p1a = SplitMix64::new(cfg.stream_p1a_curves);
    let mut p1a_rows = Vec::with_capacity(cfg.panel1a_primes.len());
    let mut p1a_trace_ok = 0usize;
    let mut p1a_det_ok = 0usize;
    let mut p1a_ur_ok = 0usize;
    let mut p1a_ch_ok = 0usize;
    let mut p1a_m4_zero = 0usize;

    for &p in &cfg.panel1a_primes {
        let curve = FpCurve::generate_for_prime(p, &mut rng_p1a);
        let t_curve = Instant::now();
        let res = kedlaya_frobenius_matrix(&curve, cfg.panel1a_k, cfg.panel1a_work_k, cfg.panel1a_terms);
        let ms = t_curve.elapsed().as_secs_f64() * 1000.0;
        assert!(res.trace_ok, "Kedlaya trace mismatch at p={p}");
        assert!(res.det_ok, "Kedlaya det mismatch at p={p}");
        assert!(res.unit_root_ok, "Kedlaya unit-root mismatch at p={p}");
        assert!(res.cayley_hamilton_ok, "Cayley-Hamilton mismatch at p={p}");
        p1a_trace_ok += usize::from(res.trace_ok);
        p1a_det_ok += usize::from(res.det_ok);
        p1a_ur_ok += usize::from(res.unit_root_ok);
        p1a_ch_ok += usize::from(res.cayley_hamilton_ok);
        p1a_m4_zero += usize::from(res.m4_term_vanishes_mod_p3);

        p1a_rows.push(format!(
            "{{\"p\":{},\"a\":{},\"b\":{},\"order\":{},\"trace_exact\":{},\"m00\":{},\"m01\":{},\"m10\":{},\"m11\":{},\"trace_mod_p3\":{},\"det_mod_p3\":{},\"unit_root_mod_p3\":{},\"trace_ok\":{},\"det_ok\":{},\"unit_root_ok\":{},\"cayley_hamilton_ok\":{},\"m4_vanishes\":{},\"wall_ms\":{}}}",
            res.p,
            res.a,
            res.b,
            res.order,
            res.trace_exact,
            res.m00,
            res.m01,
            res.m10,
            res.m11,
            res.trace_mod_p3,
            res.det_mod_p3,
            res.unit_root_mod_p3,
            res.trace_ok,
            res.det_ok,
            res.unit_root_ok,
            res.cayley_hamilton_ok,
            res.m4_term_vanishes_mod_p3,
            fmt_f64(ms),
        ));
    }
    let p1a_wall_s = t_p1a.elapsed().as_secs_f64();

    // -----------------------------------------------------------------------
    // Panel 1B: Live Anomalous #E(F_p) = p Coleman-Integral O(1) DLP Solver
    // -----------------------------------------------------------------------
    let t_p1b = Instant::now();
    let mut rng_p1b_c = SplitMix64::new(cfg.stream_p1b_curves);
    let mut rng_p1b_t = SplitMix64::new(cfg.stream_p1b_targets);
    let mut p1b_rows = Vec::with_capacity(cfg.panel1b_bits.len());
    let mut p1b_add_total = 0usize;
    let mut p1b_add_ok = 0usize;
    let mut p1b_solves_total = 0usize;
    let mut p1b_solves_ok = 0usize;
    let mut p1b_total_solve_ms = 0.0f64;

    for (idx, &bits) in cfg.panel1b_bits.iter().enumerate() {
        let curve = generate_anomalous_curve(bits, idx, &mut rng_p1b_c);
        assert_eq!(curve.order, curve.p);
        let mut lift_shift = 0u64;
        let zpk = loop {
            let cand = ZpkCurve::new(
                curve.p,
                cfg.panel1b_k,
                curve.a + lift_shift * curve.p,
                curve.b,
            );
            if cand.coleman_integral_anomalous(curve.generator) != 0 {
                break cand;
            }
            lift_shift += 1;
            assert!(lift_shift < curve.p);
        };
        let p2 = zpk.pk;
        let lg = zpk.coleman_integral_anomalous(curve.generator);
        assert_ne!(lg, 0);
        assert_eq!(lg % curve.p, 0);
        let lg_div_p = lg / curve.p;
        let inv_lg = mod_inv(lg_div_p, curve.p).expect("L(G)/p invertible mod p");

        // Exact additivity L(P + Q) == L(P) + L(Q) mod p^2
        let mut c_add_ok = 0usize;
        for _ in 0..cfg.panel1b_add_pairs {
            let k1 = rng_p1b_t.gen_range(1, curve.p);
            let k2 = rng_p1b_t.gen_range(1, curve.p);
            let pt1 = curve.mul(curve.generator, k1);
            let pt2 = curve.mul(curve.generator, k2);
            let pt_sum = curve.add(pt1, pt2);
            let l1 = zpk.coleman_integral_anomalous(pt1);
            let l2 = zpk.coleman_integral_anomalous(pt2);
            let l_sum = zpk.coleman_integral_anomalous(pt_sum);
            let ok = l_sum == mod_add(l1, l2, p2);
            assert!(ok, "anomalous additivity failed");
            c_add_ok += usize::from(ok);
        }
        p1b_add_total += cfg.panel1b_add_pairs;
        p1b_add_ok += c_add_ok;

        // O(1) DLP recovery k == L(Q) / L(G) mod p
        let mut c_solves_ok = 0usize;
        let t_solves = Instant::now();
        for _ in 0..cfg.panel1b_targets {
            let k_secret = rng_p1b_t.gen_range(1, curve.p);
            let q = curve.mul(curve.generator, k_secret);
            let lq = zpk.coleman_integral_anomalous(q);
            assert_eq!(lq % curve.p, 0);
            let k_rec = mod_mul(lq / curve.p, inv_lg, curve.p);
            let verified = k_rec == k_secret && curve.mul(curve.generator, k_rec) == q;
            assert!(verified, "anomalous Coleman DLP solve failed");
            c_solves_ok += usize::from(verified);
        }
        let solve_ms = t_solves.elapsed().as_secs_f64() * 1000.0;
        p1b_total_solve_ms += solve_ms;
        p1b_solves_total += cfg.panel1b_targets;
        p1b_solves_ok += c_solves_ok;

        p1b_rows.push(format!(
            "{{\"bits\":{},\"p\":{},\"a\":{},\"b\":{},\"order\":{},\"lift_shift\":{},\"additivity_ok\":{},\"additivity_total\":{},\"solves_ok\":{},\"solves_total\":{},\"mean_solve_ms\":{}}}",
            bits,
            curve.p,
            curve.a,
            curve.b,
            curve.order,
            lift_shift,
            c_add_ok,
            cfg.panel1b_add_pairs,
            c_solves_ok,
            cfg.panel1b_targets,
            fmt_f64(solve_ms / cfg.panel1b_targets as f64),
        ));
    }
    let p1b_wall_s = t_p1b.elapsed().as_secs_f64();

    // -----------------------------------------------------------------------
    // Panel 2: Torsion Annihilation & Perturbation-Only Decomposition (16 Curves)
    // -----------------------------------------------------------------------
    let t_p2 = Instant::now();
    let mut rng_p2_c = SplitMix64::new(cfg.stream_p2_curves);
    let mut rng_p2_pairs = SplitMix64::new(cfg.stream_p2_pairs);
    let mut rng_p2_pts = SplitMix64::new(cfg.stream_p2_points);

    let mut p2_ntor_ok = 0usize;
    let mut p2_hom_ok = 0usize;
    let mut p2_lift_indep_ok = 0usize;
    let mut p2_pairs_total = 0usize;

    let mut p2_annihil_ok = 0usize;
    let mut p2_annihil_total = 0usize;

    let mut p2_decomp_ok = 0usize;
    let mut p2_nmul_eq_ok = 0usize;
    let mut p2_decomp_total = 0usize;

    let recipe_names = ["min_x", "centered_x", "unit_root_aligned"];
    let mut rec_l_norm: [Vec<f64>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    let mut rec_k_norm: [Vec<f64>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    let mut rec_lsb: [Vec<bool>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    let mut rec_msb: [Vec<bool>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    let mut rec_half: [Vec<bool>; 3] = [Vec::new(), Vec::new(), Vec::new()];

    let mut p2_curve_rows = Vec::with_capacity(cfg.panel2_bits.len());

    for &bits in &cfg.panel2_bits {
        let curve = FpCurve::generate_for_bits(bits, &mut rng_p2_c);
        let zpk = ZpkCurve::new(curve.p, cfg.panel2_k, curve.a, curve.b);
        let alpha_ur = unit_root_mod_pk(curve.trace, curve.p, cfg.panel2_k);
        let alpha_d1 = (alpha_ur / curve.p) % curve.p;
        let alpha_d2 = (alpha_ur / (curve.p * curve.p)) % curve.p;

        // 2A: Canonical Teichmuller homomorphism, N-torsion, lift-independence
        let mut c_ntor = 0usize;
        let mut c_hom = 0usize;
        let mut c_indep = 0usize;
        for _ in 0..cfg.panel2_hom_pairs {
            let k1 = rng_p2_pairs.gen_range(1, curve.order);
            let k2 = rng_p2_pairs.gen_range(1, curve.order);
            let p1 = curve.mul(curve.generator, k1);
            let p2 = curve.mul(curve.generator, k2);
            let p12 = curve.add(p1, p2);

            let tau1 = zpk.teichmuller_lift(p1, curve.order);
            let tau2 = zpk.teichmuller_lift(p2, curve.order);
            let tau12 = zpk.teichmuller_lift(p12, curve.order);

            let ntor = zpk.is_zero(zpk.mul(tau1, curve.order));
            let hom = zpk.eq_proj(zpk.add(tau1, tau2), tau12);

            // Second distinct O(p) lift of p1
            let indep = if let FpPoint::Aff(x0, y0) = p1 {
                let shift = rng_p2_pairs.gen_range(1, curve.p * curve.p);
                let x_alt = mod_add(x0, mod_mul(shift, curve.p, zpk.pk), zpk.pk);
                let tilde_alt = zpk.lift_point_with_x(x_alt, y0);
                let tau_alt = zpk.project_to_teichmuller(tilde_alt, curve.order);
                zpk.eq_proj(tau1, tau_alt)
            } else {
                true
            };

            assert!(ntor && hom && indep);
            c_ntor += usize::from(ntor);
            c_hom += usize::from(hom);
            c_indep += usize::from(indep);
        }
        p2_ntor_ok += c_ntor;
        p2_hom_ok += c_hom;
        p2_lift_indep_ok += c_indep;
        p2_pairs_total += cfg.panel2_hom_pairs;

        // 2B: Torsion annihilation & 3-recipe perturbation-only decomposition
        let mut c_annihil = 0usize;
        let mut c_decomp = 0usize;
        let mut c_nmul = 0usize;
        let msb_thresh = 1u64 << (63 - curve.order.leading_zeros());
        let half_thresh = curve.order / 2;

        // Sample `panel2_points` DISTINCT scalars k in 1..curve.order without replacement
        // for torsion annihilation and independently per lift recipe so pooled statistics
        // across all 24,576 points have zero cross-recipe duplicate-sample correlation.
        assert!(
            (curve.order as usize) > cfg.panel2_points,
            "curve order {} must exceed sample size {}",
            curve.order,
            cfg.panel2_points
        );
        let sample_distinct_ks = |rng: &mut SplitMix64| -> Vec<u64> {
            let mut used_k = std::collections::HashSet::with_capacity(cfg.panel2_points * 2);
            let mut ks = Vec::with_capacity(cfg.panel2_points);
            while ks.len() < cfg.panel2_points {
                let k = rng.gen_range(1, curve.order);
                if used_k.insert(k) {
                    ks.push(k);
                }
            }
            ks
        };

        for r_idx in 0..3 {
            let distinct_ks = sample_distinct_ks(&mut rng_p2_pts);
            for k in distinct_ks {
                let pt = curve.mul(curve.generator, k);
                let FpPoint::Aff(x0, y0) = pt else { continue };
                let tau_p = zpk.teichmuller_lift(pt, curve.order);

                if r_idx == 0 {
                    // Exact torsion annihilation L(tau(P)) == 0 mod p^3
                    let l_tau = zpk.coleman_integral_ordinary(tau_p, curve.order);
                    assert_eq!(l_tau, 0, "L(tau(P)) must vanish identically mod p^3");
                    c_annihil += 1;
                }

                let x_tilde = match r_idx {
                    0 => x0, // min_x
                    1 => {
                        // centered_x
                        if x0 > curve.p / 2 {
                            zpk.pk - (curve.p - x0)
                        } else {
                            x0
                        }
                    }
                    _ => {
                        // unit_root_aligned
                        let d1 = mod_mul(alpha_d1, x0, curve.p);
                        let d2 = mod_mul(alpha_d2, y0, curve.p);
                        mod_add(
                            x0,
                            mod_add(
                                mod_mul(d1, curve.p, zpk.pk),
                                mod_mul(d2, curve.p * curve.p, zpk.pk),
                                zpk.pk,
                            ),
                            zpk.pk,
                        )
                    }
                };

                let tilde_p = zpk.lift_point_with_x(x_tilde, y0);
                let e_p = zpk.sub(tilde_p, tau_p);
                assert!(zpk.is_in_kernel_e1(e_p));

                let l_tilde = zpk.coleman_integral_ordinary(tilde_p, curve.order);
                let l_e = zpk.formal_group_log(e_p);
                assert_eq!(l_tilde, l_e, "L(tilde_P) != L(e_P) mod p^3");

                // Also verify [N]tilde_P == [N]e_P mod p^3
                let n_tilde = zpk.mul(tilde_p, curve.order);
                let n_e = zpk.mul(e_p, curve.order);
                assert!(zpk.eq_proj(n_tilde, n_e), "[N]tilde_P != [N]e_P mod p^3");

                c_decomp += 1;
                c_nmul += 1;

                let k_f = (k as f64) / (curve.order as f64);
                let is_lsb = (k & 1) == 1;
                let is_msb = k >= msb_thresh;
                let is_lt_half = k < half_thresh;

                let l1 = (l_tilde / curve.p) % curve.p;
                let l_f = (l1 as f64) / (curve.p as f64);
                rec_l_norm[r_idx].push(l_f);
                rec_k_norm[r_idx].push(k_f);
                rec_lsb[r_idx].push(is_lsb);
                rec_msb[r_idx].push(is_msb);
                rec_half[r_idx].push(is_lt_half);
            }
        }
        p2_annihil_ok += c_annihil;
        p2_annihil_total += cfg.panel2_points;
        p2_decomp_ok += c_decomp;
        p2_nmul_eq_ok += c_nmul;
        p2_decomp_total += 3 * cfg.panel2_points;

        p2_curve_rows.push(format!(
            "{{\"bits\":{},\"p\":{},\"a\":{},\"b\":{},\"order\":{},\"trace\":{},\"unit_root_mod_p3\":{},\"ntor_ok\":{},\"hom_ok\":{},\"indep_ok\":{},\"annihil_ok\":{},\"decomp_ok\":{}}}",
            bits,
            curve.p,
            curve.a,
            curve.b,
            curve.order,
            curve.trace,
            alpha_ur,
            c_ntor,
            c_hom,
            c_indep,
            c_annihil,
            c_decomp,
        ));
    }

    let mut recipe_stats_vec = Vec::with_capacity(3);
    let mut pooled_l = Vec::with_capacity(p2_decomp_total);
    let mut pooled_k = Vec::with_capacity(p2_decomp_total);
    let mut pooled_lsb = Vec::with_capacity(p2_decomp_total);
    let mut pooled_msb = Vec::with_capacity(p2_decomp_total);
    let mut pooled_half = Vec::with_capacity(p2_decomp_total);

    for r_idx in 0..3 {
        let st = compute_six_channel_stats(
            &rec_l_norm[r_idx],
            &rec_k_norm[r_idx],
            &rec_lsb[r_idx],
            &rec_msb[r_idx],
            &rec_half[r_idx],
            cfg.panel2_mi_bins,
        );
        recipe_stats_vec.push((recipe_names[r_idx], st));
        pooled_l.extend_from_slice(&rec_l_norm[r_idx]);
        pooled_k.extend_from_slice(&rec_k_norm[r_idx]);
        pooled_lsb.extend_from_slice(&rec_lsb[r_idx]);
        pooled_msb.extend_from_slice(&rec_msb[r_idx]);
        pooled_half.extend_from_slice(&rec_half[r_idx]);
    }
    let pooled_stats = compute_six_channel_stats(
        &pooled_l,
        &pooled_k,
        &pooled_lsb,
        &pooled_msb,
        &pooled_half,
        cfg.panel2_mi_bins,
    );
    let max_recipe_abs_z = recipe_stats_vec
        .iter()
        .map(|(_, s)| s.max_abs_z)
        .fold(0.0f64, f64::max);
    let p2_wall_s = t_p2.elapsed().as_secs_f64();

    // -----------------------------------------------------------------------
    // Panel 3: Cold W = 16 Pollard Rho Baseline (12..20b, 64/64 Verified Solves)
    // -----------------------------------------------------------------------
    let t_p3 = Instant::now();
    let mut rng_p3_c = SplitMix64::new(cfg.stream_p3_curves);
    let mut rng_p3_t = SplitMix64::new(cfg.stream_p3_targets);
    let mut rng_p3_w = SplitMix64::new(cfg.stream_p3_walks);

    let mut p3_rows = Vec::with_capacity(cfg.panel3_bits.len());
    let mut p3_solves_total = 0usize;
    let mut p3_solves_ok = 0usize;
    let mut p3_log2_n = Vec::new();
    let mut p3_log2_steps = Vec::new();
    let mut p3_s_rho_vals = Vec::new();
    let mut p3_restarts_total = 0u64;

    for &bits in &cfg.panel3_bits {
        let curve = FpCurve::generate_for_bits(bits, &mut rng_p3_c);
        let mut c_ok = 0usize;
        let mut c_steps_sum = 0u64;
        let mut c_restarts = 0u32;
        let t_c = Instant::now();
        for _ in 0..cfg.panel3_targets {
            let k_secret = rng_p3_t.gen_range(2, curve.order - 1);
            let q = curve.mul(curve.generator, k_secret);
            let res = pollard_rho_w16(&curve, q, &mut rng_p3_w);
            assert!(res.verified && res.recovered_k == k_secret);
            c_ok += 1;
            c_steps_sum += res.steps;
            c_restarts += res.restarts;
            p3_log2_n.push((curve.order as f64).log2());
            p3_log2_steps.push((res.steps as f64).log2());
            p3_s_rho_vals.push((res.steps as f64) / (curve.order as f64).sqrt());
        }
        let c_ms = t_c.elapsed().as_secs_f64() * 1000.0;
        p3_solves_total += cfg.panel3_targets;
        p3_solves_ok += c_ok;
        p3_restarts_total += c_restarts as u64;

        let mean_steps = c_steps_sum as f64 / cfg.panel3_targets as f64;
        let mean_s_rho = mean_steps / (curve.order as f64).sqrt();
        p3_rows.push(format!(
            "{{\"bits\":{},\"p\":{},\"order\":{},\"solves_ok\":{},\"solves_total\":{},\"mean_steps\":{},\"mean_s_rho\":{},\"restarts\":{},\"ram_bytes\":{},\"mean_solve_ms\":{}}}",
            bits,
            curve.p,
            curve.order,
            c_ok,
            cfg.panel3_targets,
            fmt_f64(mean_steps),
            fmt_f64(mean_s_rho),
            c_restarts,
            pollard_rho_w16_ram_bytes(),
            fmt_f64(c_ms / cfg.panel3_targets as f64),
        ));
    }
    let (alpha_rho, alpha_intercept, alpha_ci95) = ols_slope_ci95(&p3_log2_n, &p3_log2_steps);
    let mean_s_rho_all = p3_s_rho_vals.iter().sum::<f64>() / p3_s_rho_vals.len() as f64;
    let p3_wall_s = t_p3.elapsed().as_secs_f64();
    let total_wall_s = t_total.elapsed().as_secs_f64();

    let recipe_stats_json: Vec<String> = recipe_stats_vec
        .iter()
        .map(|(name, st)| stats_to_json(name, st))
        .collect();

    let json = format!(
        "{{\n\
  \"study_id\": \"{}\",\n\
  \"master_seed\": {},\n\
  \"wall_s\": {},\n\
  \"panel1a_summary\": {{\n\
    \"total_curves\": {},\n\
    \"trace_ok\": {},\n\
    \"det_ok\": {},\n\
    \"unit_root_ok\": {},\n\
    \"cayley_hamilton_ok\": {},\n\
    \"m4_vanishes_count\": {},\n\
    \"k_precision\": {},\n\
    \"work_precision\": {},\n\
    \"wall_s\": {}\n\
  }},\n\
  \"panel1a_curves\": [\n    {}\n  ],\n\
  \"panel1b_summary\": {{\n\
    \"total_curves\": {},\n\
    \"additivity_ok\": {},\n\
    \"additivity_total\": {},\n\
    \"solves_ok\": {},\n\
    \"solves_total\": {},\n\
    \"mean_solve_ms\": {},\n\
    \"wall_s\": {}\n\
  }},\n\
  \"panel1b_curves\": [\n    {}\n  ],\n\
  \"panel2_summary\": {{\n\
    \"total_curves\": {},\n\
    \"k_precision\": {},\n\
    \"pairs_total\": {},\n\
    \"ntor_ok\": {},\n\
    \"hom_ok\": {},\n\
    \"lift_indep_ok\": {},\n\
    \"annihil_ok\": {},\n\
    \"annihil_total\": {},\n\
    \"decomp_ok\": {},\n\
    \"nmul_eq_ok\": {},\n\
    \"decomp_total\": {},\n\
    \"max_recipe_abs_z\": {},\n\
    \"pooled_stats\": {},\n\
    \"recipe_stats\": [\n      {}\n    ],\n\
    \"wall_s\": {}\n\
  }},\n\
  \"panel2_curves\": [\n    {}\n  ],\n\
  \"panel3_summary\": {{\n\
    \"total_curves\": {},\n\
    \"solves_ok\": {},\n\
    \"solves_total\": {},\n\
    \"restarts_total\": {},\n\
    \"ram_bytes\": {},\n\
    \"alpha_rho\": {},\n\
    \"alpha_rho_ci95_lo\": {},\n\
    \"alpha_rho_ci95_hi\": {},\n\
    \"alpha_rho_intercept\": {},\n\
    \"mean_s_rho\": {},\n\
    \"wall_s\": {}\n\
  }},\n\
  \"panel3_curves\": [\n    {}\n  ]\n\
}}\n",
        cfg.study_id,
        cfg.master_seed,
        fmt_f64(total_wall_s),
        cfg.panel1a_primes.len(),
        p1a_trace_ok,
        p1a_det_ok,
        p1a_ur_ok,
        p1a_ch_ok,
        p1a_m4_zero,
        cfg.panel1a_k,
        cfg.panel1a_work_k,
        fmt_f64(p1a_wall_s),
        p1a_rows.join(",\n    "),
        cfg.panel1b_bits.len(),
        p1b_add_ok,
        p1b_add_total,
        p1b_solves_ok,
        p1b_solves_total,
        fmt_f64(p1b_total_solve_ms / p1b_solves_total as f64),
        fmt_f64(p1b_wall_s),
        p1b_rows.join(",\n    "),
        cfg.panel2_bits.len(),
        cfg.panel2_k,
        p2_pairs_total,
        p2_ntor_ok,
        p2_hom_ok,
        p2_lift_indep_ok,
        p2_annihil_ok,
        p2_annihil_total,
        p2_decomp_ok,
        p2_nmul_eq_ok,
        p2_decomp_total,
        fmt_f64(max_recipe_abs_z),
        stats_to_json("pooled_all_3_recipes", &pooled_stats),
        recipe_stats_json.join(",\n      "),
        fmt_f64(p2_wall_s),
        p2_curve_rows.join(",\n    "),
        cfg.panel3_bits.len(),
        p3_solves_ok,
        p3_solves_total,
        p3_restarts_total,
        pollard_rho_w16_ram_bytes(),
        fmt_f64(alpha_rho),
        fmt_f64(alpha_rho - alpha_ci95),
        fmt_f64(alpha_rho + alpha_ci95),
        fmt_f64(alpha_intercept),
        fmt_f64(mean_s_rho_all),
        fmt_f64(p3_wall_s),
        p3_rows.join(",\n    "),
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(&out_path, json).expect("failed to write results JSON");

    println!(
        "Wave 74C OK in {:.3}s | P1A Kedlaya {}/{} tr/det/ur/CH | P1B Anomalous {}/{} add, {}/{} O(1) solves | P2 {}/{} ntor, {}/{} annihil, {}/{} L(tilde)=L(e), pooled AUC={:.4} MI_bc={:.5} max|Z|={:.3} | P3 Rho {}/{} solves, alpha={:.4}, S_rho={:.3}, RAM={}B",
        total_wall_s,
        p1a_trace_ok,
        cfg.panel1a_primes.len(),
        p1b_add_ok,
        p1b_add_total,
        p1b_solves_ok,
        p1b_solves_total,
        p2_ntor_ok,
        p2_pairs_total,
        p2_annihil_ok,
        p2_annihil_total,
        p2_decomp_ok,
        p2_decomp_total,
        pooled_stats.auc,
        pooled_stats.mi_bias_corrected_bits,
        pooled_stats.max_abs_z,
        p3_solves_ok,
        p3_solves_total,
        alpha_rho,
        mean_s_rho_all,
        pollard_rho_w16_ram_bytes(),
    );
}
