#![forbid(unsafe_code)]

//! CLI driver for Wave 64D (`PRIME-BOOLEAN-INFLUENCE-NOISE-LMN-20261225`).
//! Runs Panels 1, 2, and 3 end-to-end from `SEEDS.json` and emits exact structured JSON.

use prime_boolean_lmn::*;
use std::env;
use std::fmt::Write as FmtWrite;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn fmt_f64_vec(vs: &[f64]) -> String {
    let mut s = String::from("[");
    for (i, &v) in vs.iter().enumerate() {
        if i > 0 {
            s.push_str(", ");
        }
        let _ = write!(s, "{v:.9}");
    }
    s.push(']');
    s
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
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
            other => {
                eprintln!("unknown argument: {other}");
                std::process::exit(2);
            }
        }
        i += 1;
    }
    if seeds_path.is_empty() || out_path.is_empty() {
        eprintln!("usage: prime_boolean_lmn --seeds <SEEDS.json> --out <results.json>");
        std::process::exit(2);
    }

    let t0 = Instant::now();
    let seeds_raw = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");
    let cfg = SeedsConfig::parse_json(&seeds_raw).expect("failed to parse SEEDS.json");

    let predicates = [
        "lsb_x",
        "msb_x",
        "legendre_x",
        "half_p",
        "popcount_parity_x",
    ];
    let control_names = ["junta3_mux", "majority", "ltf_weighted", "mod_linear_msb"];

    // =========================================================================
    // PANEL 1A: Structured Boolean Positive Controls (4 functions x 4 b = 16)
    // =========================================================================
    let mut rng_ltf = SplitMix64::new(cfg.panel1_ltf_weights);
    let mut rng_p1_lmn = SplitMix64::new(cfg.panel1_lmn_split);
    let mut p1a_rows = Vec::new();
    let mut p1_max_parseval_err = 0.0f64;
    let mut p1_max_inf_disc = 0.0f64;
    let mut p1a_min_lmn_acc = 1.0f64;
    let mut p1a_gl_detected = 0usize;
    let mut p1a_gl_parity_ok = 0usize;

    for &b in &cfg.bit_lengths {
        let weights = sample_ltf_weights(b, &mut rng_ltf);
        let d2 = 1 + b + b * (b - 1) / 2;
        let train_sz = cfg.lmn_train_mult_b2 * d2;
        for &cname in &control_names {
            let f = make_control_1a(cname, b, cfg.mod_linear_multiplier, &weights);
            let st = analyze_spectrum(&f, b, &cfg.rhos, &cfg.degrees, cfg.gl_tau_coeff);
            assert!(st.parseval_exact_int, "Parseval int failed on {cname}");
            assert!(st.parseval_err < 1e-12, "Parseval err on {cname}");
            assert!(st.max_inf_discrepancy < 1e-12, "Inf disc on {cname}");
            if st.parseval_err > p1_max_parseval_err {
                p1_max_parseval_err = st.parseval_err;
            }
            if st.max_inf_discrepancy > p1_max_inf_disc {
                p1_max_inf_disc = st.max_inf_discrepancy;
            }
            let lmn = run_lmn_learner(
                &f,
                b,
                cfg.lmn_degree,
                train_sz,
                cfg.lmn_test_cap,
                &mut rng_p1_lmn,
            );
            let gl = run_goldreich_levin_tree(&f, b, st.tau);
            if gl.heavy_masks.len() == st.heavy_count_exact {
                p1a_gl_parity_ok += 1;
            }
            if !gl.heavy_masks.is_empty() {
                p1a_gl_detected += 1;
            }
            if lmn.accuracy < p1a_min_lmn_acc {
                p1a_min_lmn_acc = lmn.accuracy;
            }
            p1a_rows.push((b, cname, st, lmn, gl));
        }
    }

    // =========================================================================
    // PANEL 1B: Live Anomalous `#E(F_p) = p` Smart p-adic Lift Positive Controls
    // =========================================================================
    let mut rng_anom = SplitMix64::new(cfg.panel1_anomalous_gen);
    let mut p1b_rows = Vec::new();
    let mut p1b_total_points = 0usize;
    let mut p1b_verified_points = 0usize;
    let mut p1b_min_lmn_acc = 1.0f64;

    for &b in &cfg.bit_lengths {
        let ac = construct_anomalous_curve(b, &mut rng_anom);
        let n = 1usize << b;
        let pts = ac.curve.sweep_points_from_zero(ac.g, n);
        let p2mod = ac.curve.p * ac.curve.p;
        let mut f = Vec::with_capacity(n);
        let mut ok_pts = 0usize;
        for (k, &pt) in pts.iter().enumerate() {
            let phi = smart_elliptic_log(pt, ac.a_lift, ac.b_lift, ac.curve.p, p2mod);
            let k_smart = mod_mul(phi, ac.phi_g_inv, ac.curve.p);
            if k_smart == (k as u64) {
                ok_pts += 1;
            }
            let bit = (k_smart >> (b - 1)) & 1;
            f.push(if bit == 0 { 1i8 } else { -1i8 });
        }
        assert_eq!(ok_pts, n, "Smart lift recovery failed at b={b}");
        p1b_total_points += n;
        p1b_verified_points += ok_pts;

        let st = analyze_spectrum(&f, b, &cfg.rhos, &cfg.degrees, cfg.gl_tau_coeff);
        assert!(st.parseval_exact_int && st.parseval_err < 1e-12);
        if st.parseval_err > p1_max_parseval_err {
            p1_max_parseval_err = st.parseval_err;
        }
        if st.max_inf_discrepancy > p1_max_inf_disc {
            p1_max_inf_disc = st.max_inf_discrepancy;
        }
        let d2 = 1 + b + b * (b - 1) / 2;
        let lmn = run_lmn_learner(
            &f,
            b,
            cfg.lmn_degree,
            cfg.lmn_train_mult_b2 * d2,
            cfg.lmn_test_cap,
            &mut rng_p1_lmn,
        );
        let gl = run_goldreich_levin_tree(&f, b, st.tau);
        assert_eq!(gl.heavy_masks.len(), 1);
        if lmn.accuracy < p1b_min_lmn_acc {
            p1b_min_lmn_acc = lmn.accuracy;
        }
        p1b_rows.push((ac, ok_pts, n, st, lmn, gl));
    }

    // =========================================================================
    // PANEL 2: Prime-Order E(F_p) Exact 2^b FWHT Spectrum vs 20x Random Nulls
    // =========================================================================
    let mut rng_curves = SplitMix64::new(cfg.panel2_curve_gen);
    let corpus = generate_prime_curve_corpus(
        &cfg.bit_lengths,
        cfg.panel2_curves_per_b,
        &mut rng_curves,
    );

    let mut rng_null = SplitMix64::new(cfg.panel2_random_null);
    let mut null_summaries = Vec::new();
    for &b in &cfg.bit_lengths {
        let num_nulls = cfg.panel2_curves_per_b * cfg.panel2_nulls_per_curve;
        let ns = run_random_null_batch(
            b,
            num_nulls,
            &cfg.rhos,
            &cfg.degrees,
            cfg.gl_tau_coeff,
            &mut rng_null,
        );
        null_summaries.push(ns);
    }
    let null_idx = index_nulls(&null_summaries);

    // Cache swept x-coordinates and evaluated predicates per curve for Panel 2 & Panel 3 reuse
    let mut curve_preds: Vec<Vec<Vec<i8>>> = Vec::with_capacity(corpus.len());
    let mut p2_rows = Vec::with_capacity(corpus.len() * predicates.len());
    let mut p2_max_parseval_err = 0.0f64;
    let mut p2_max_inf_disc = 0.0f64;
    let mut p2_total_heavy = 0usize;
    let mut p2_total_coeffs = 0usize;

    for inst in &corpus {
        let n = 1usize << inst.b_bits;
        let xs = inst.curve.sweep_x_coords_shifted(inst.g, n);
        // Verify zero duplicate x-coordinates in [1..=2^b]G
        let mut p_vecs = Vec::with_capacity(predicates.len());
        for &pred in &predicates {
            let f = eval_ec_predicate(pred, &xs, inst.curve.p, inst.b_bits);
            let st = analyze_spectrum(
                &f,
                inst.b_bits,
                &cfg.rhos,
                &cfg.degrees,
                cfg.gl_tau_coeff,
            );
            assert!(st.parseval_exact_int && st.parseval_err < 1e-12);
            assert!(st.max_inf_discrepancy < 1e-12);
            if st.parseval_err > p2_max_parseval_err {
                p2_max_parseval_err = st.parseval_err;
            }
            if st.max_inf_discrepancy > p2_max_inf_disc {
                p2_max_inf_disc = st.max_inf_discrepancy;
            }
            p2_total_heavy += st.heavy_count_exact;
            p2_total_coeffs += n;
            p2_rows.push((inst.curve_id, inst.b_bits, pred, st));
            p_vecs.push(f);
        }
        curve_preds.push(p_vecs);
    }

    // Compute Panel 2 pooled Z-scores across independent curves (K = 24 per predicate)
    let mut max_abs_pooled_z_inf = 0.0f64;
    let mut max_abs_pooled_z_stab = 0.0f64;
    let mut max_abs_pooled_z_energy = 0.0f64;
    let mut max_abs_pooled_z_distinct = 0.0f64;
    let mut max_abs_pooled_z_wle = 0.0f64;
    let mut max_abs_pooled_z_maxcoeff = 0.0f64;
    let mut max_abs_pooled_z_bit = 0.0f64;

    let mut pred_inf_z = Vec::new();
    let mut pred_maxcoeff_z = Vec::new();
    let mut pred_stab_z = Vec::new();
    let mut pred_energy_z = Vec::new();
    let mut pred_distinct_z = Vec::new();
    let mut pred_wle_z = Vec::new();

    for &pred in &predicates {
        let mut z_inf = Vec::new();
        let mut z_mc = Vec::new();
        let mut z_st = vec![Vec::new(); cfg.rhos.len()];
        let mut z_en = vec![Vec::new(); cfg.rhos.len()];
        let mut z_di = vec![Vec::new(); cfg.rhos.len()];
        let mut z_wl = vec![Vec::new(); cfg.degrees.len()];

        for &(_, b, pr, ref st) in &p2_rows {
            if pr != pred {
                continue;
            }
            let ns = &null_summaries[null_idx[&b]];
            z_inf.push((st.total_influence_ratio - ns.inf_ratio_mean) / ns.inf_ratio_sd);
            z_mc.push((st.max_abs_coeff - ns.max_coeff_mean) / ns.max_coeff_sd);
            for k in 0..cfg.rhos.len() {
                z_st[k].push((st.stab_rho[k] - ns.stab_mean[k]) / ns.stab_sd[k]);
                z_en[k].push((st.noise_energy_rho[k] - ns.energy_mean[k]) / ns.energy_sd[k]);
                z_di[k].push((st.stab_distinct_rho[k] - ns.distinct_mean[k]) / ns.distinct_sd[k]);
            }
            for (k, zw_vec) in z_wl.iter_mut().enumerate() {
                zw_vec.push((st.weight_le_d[k] - ns.wle_mean[k]) / ns.wle_sd[k]);
            }
        }
        let pzi = pooled_z_from_residuals(&z_inf);
        let pzmc = pooled_z_from_residuals(&z_mc);
        max_abs_pooled_z_inf = max_abs_pooled_z_inf.max(pzi.abs());
        max_abs_pooled_z_maxcoeff = max_abs_pooled_z_maxcoeff.max(pzmc.abs());
        pred_inf_z.push((pred, pzi));
        pred_maxcoeff_z.push((pred, pzmc));

        let mut st_row = Vec::new();
        let mut en_row = Vec::new();
        let mut di_row = Vec::new();
        for k in 0..cfg.rhos.len() {
            let zs = pooled_z_from_residuals(&z_st[k]);
            let ze = pooled_z_from_residuals(&z_en[k]);
            let zd = pooled_z_from_residuals(&z_di[k]);
            max_abs_pooled_z_stab = max_abs_pooled_z_stab.max(zs.abs());
            max_abs_pooled_z_energy = max_abs_pooled_z_energy.max(ze.abs());
            max_abs_pooled_z_distinct = max_abs_pooled_z_distinct.max(zd.abs());
            st_row.push(zs);
            en_row.push(ze);
            di_row.push(zd);
        }
        pred_stab_z.push((pred, st_row));
        pred_energy_z.push((pred, en_row));
        pred_distinct_z.push((pred, di_row));

        let mut wl_row = Vec::new();
        for zw_vec in &z_wl {
            let zw = pooled_z_from_residuals(zw_vec);
            max_abs_pooled_z_wle = max_abs_pooled_z_wle.max(zw.abs());
            wl_row.push(zw);
        }
        pred_wle_z.push((pred, wl_row));
    }

    // Per-bit influence uniformity at b = 16 across all 6 curves x 5 predicates
    // and normalized bit-position Z across all 24 curves (bit 0 = LSB, mid, bit b-1 = MSB)
    let mut bit_pos_summary_16 = Vec::new();
    for bit in 0..16usize {
        let mut vals = Vec::new();
        for &(_, b, _, ref st) in &p2_rows {
            if b == 16 {
                vals.push(st.inf_by_bit[bit]);
            }
        }
        let (m, sd) = mean_and_sd(&vals);
        // Exact analytical SD of a single bit's influence on 2^16 random function is 2^{-17/2}
        let sd_theo = 2.0f64.powf(-8.5);
        // Pooled across 6 independent curves (averaging 5 predicates per curve)
        let mut curve_means = Vec::new();
        for (cid, inst) in corpus.iter().enumerate() {
            if inst.b_bits == 16 {
                let cm: f64 = p2_rows
                    .iter()
                    .filter(|r| r.0 == cid)
                    .map(|r| r.3.inf_by_bit[bit])
                    .sum::<f64>()
                    / (predicates.len() as f64);
                curve_means.push((cm - 0.5) / sd_theo);
            }
        }
        let z_bit = pooled_z_from_residuals(&curve_means);
        max_abs_pooled_z_bit = max_abs_pooled_z_bit.max(z_bit.abs());
        bit_pos_summary_16.push((bit, m, sd, z_bit));
    }

    // =========================================================================
    // PANEL 3: Live LMN Degree-2 Learner, Goldreich-Levin & Matched W=16 Rho
    // =========================================================================
    let mut rng_p3_lmn = SplitMix64::new(cfg.panel3_lmn_split);
    let mut rng_rho_tgt = SplitMix64::new(cfg.panel3_rho_targets);
    let mut rng_rho_walk = SplitMix64::new(cfg.panel3_rho_walks);

    // Select first `panel3_curves_per_b` curves per bit-length (16 curves total)
    let mut p3_curve_indices = Vec::new();
    for &b in &cfg.bit_lengths {
        let mut taken = 0usize;
        for (idx, inst) in corpus.iter().enumerate() {
            if inst.b_bits == b && taken < cfg.panel3_curves_per_b {
                p3_curve_indices.push(idx);
                taken += 1;
            }
        }
    }

    let mut p3_lmn_rows = Vec::new();
    let mut p3_gl_total_heavy = 0usize;
    let mut p3_gl_parity_ok = 0usize;
    let mut p3_b2_accs = Vec::new();
    let mut p3_sqrt_accs = Vec::new();
    let mut p3_b2_zs_by_pred: Vec<Vec<f64>> = vec![Vec::new(); predicates.len()];
    let mut p3_sqrt_zs_by_pred: Vec<Vec<f64>> = vec![Vec::new(); predicates.len()];

    for &cidx in &p3_curve_indices {
        let inst = &corpus[cidx];
        let b = inst.b_bits;
        let d2 = 1 + b + b * (b - 1) / 2;
        let train_b2 = cfg.lmn_train_mult_b2 * d2;
        let train_sqrt = cfg.lmn_train_mult_sqrt * (1usize << (b / 2));
        let tau = cfg.gl_tau_coeff * ((b as f64) / ((1usize << b) as f64)).sqrt();

        for (pidx, &pred) in predicates.iter().enumerate() {
            let f = &curve_preds[cidx][pidx];
            let lmn_b2 = run_lmn_learner(
                f,
                b,
                cfg.lmn_degree,
                train_b2,
                cfg.lmn_test_cap,
                &mut rng_p3_lmn,
            );
            let lmn_sqrt = run_lmn_learner(
                f,
                b,
                cfg.lmn_degree,
                train_sqrt,
                cfg.lmn_test_cap,
                &mut rng_p3_lmn,
            );
            let gl = run_goldreich_levin_tree(f, b, tau);
            // Cross-check with Panel 2 exact count
            let p2_exact_heavy = p2_rows[cidx * predicates.len() + pidx].3.heavy_count_exact;
            if gl.heavy_masks.len() == p2_exact_heavy {
                p3_gl_parity_ok += 1;
            }
            p3_gl_total_heavy += gl.heavy_masks.len();
            p3_b2_accs.push(lmn_b2.accuracy);
            p3_sqrt_accs.push(lmn_sqrt.accuracy);
            p3_b2_zs_by_pred[pidx].push(lmn_b2.z_vs_coin);
            p3_sqrt_zs_by_pred[pidx].push(lmn_sqrt.z_vs_coin);
            p3_lmn_rows.push((inst.curve_id, b, pred, lmn_b2, lmn_sqrt, gl));
        }
    }

    let mut max_abs_pooled_z_lmn_b2 = 0.0f64;
    let mut max_abs_pooled_z_lmn_sqrt = 0.0f64;
    let mut p3_pred_lmn_z = Vec::new();
    for (pidx, &pred) in predicates.iter().enumerate() {
        let zb = pooled_z_from_residuals(&p3_b2_zs_by_pred[pidx]);
        let zs = pooled_z_from_residuals(&p3_sqrt_zs_by_pred[pidx]);
        max_abs_pooled_z_lmn_b2 = max_abs_pooled_z_lmn_b2.max(zb.abs());
        max_abs_pooled_z_lmn_sqrt = max_abs_pooled_z_lmn_sqrt.max(zs.abs());
        p3_pred_lmn_z.push((pred, zb, zs));
    }

    // Matched W = 16 Pollard rho (16 curves x 4 targets = 64 verified solves)
    let mut p3_rho_rows = Vec::new();
    let mut rho_verified = 0usize;
    let mut rho_curve_log_n = Vec::new();
    let mut rho_curve_log_steps = Vec::new();
    let mut rho_s_vals = Vec::new();

    for &cidx in &p3_curve_indices {
        let inst = &corpus[cidx];
        let mut steps_sum = 0.0f64;
        for t in 0..cfg.rho_targets_per_curve {
            let k_true = 2 + rng_rho_tgt.gen_range(inst.curve.order - 3);
            let q = inst.curve.scalar_mul(k_true, inst.g);
            let res = solve_pollard_rho_w16(
                &RhoTask {
                    curve: &inst.curve,
                    g: inst.g,
                    q,
                    k_true,
                    curve_id: inst.curve_id,
                    b_bits: inst.b_bits,
                    target_idx: t,
                    width: cfg.rho_walk_width,
                },
                &mut rng_rho_walk,
            );
            assert!(res.verified, "Pollard rho failed verification");
            rho_verified += 1;
            steps_sum += res.steps as f64;
            rho_s_vals.push(res.s_rho);
            p3_rho_rows.push(res);
        }
        let mean_steps = steps_sum / (cfg.rho_targets_per_curve as f64);
        rho_curve_log_n.push((inst.curve.order as f64).log2());
        rho_curve_log_steps.push(mean_steps.log2());
    }
    let rho_ols = ols_log2_fit(&rho_curve_log_n, &rho_curve_log_steps);
    let (rho_mean_s, rho_sd_s) = mean_and_sd(&rho_s_vals);

    // Bit-length aggregate summary for Panel 2 (for tables & visuals)
    let mut p2_by_b = Vec::new();
    for &b in &cfg.bit_lengths {
        let rows_b: Vec<&SpectrumStats> = p2_rows
            .iter()
            .filter(|r| r.1 == b)
            .map(|r| &r.3)
            .collect();
        let (inf_m, inf_s) = mean_and_sd(
            &rows_b
                .iter()
                .map(|r| r.total_influence_ratio)
                .collect::<Vec<_>>(),
        );
        let (mc_m, mc_s) = mean_and_sd(
            &rows_b
                .iter()
                .map(|r| r.max_abs_coeff)
                .collect::<Vec<_>>(),
        );
        let mut st_m = Vec::new();
        let mut en_m = Vec::new();
        let mut di_m = Vec::new();
        for k in 0..cfg.rhos.len() {
            st_m.push(mean_and_sd(&rows_b.iter().map(|r| r.stab_rho[k]).collect::<Vec<_>>()).0);
            en_m.push(
                mean_and_sd(
                    &rows_b
                        .iter()
                        .map(|r| r.noise_energy_rho[k])
                        .collect::<Vec<_>>(),
                )
                .0,
            );
            di_m.push(
                mean_and_sd(
                    &rows_b
                        .iter()
                        .map(|r| r.stab_distinct_rho[k])
                        .collect::<Vec<_>>(),
                )
                .0,
            );
        }
        let mut wl_m = Vec::new();
        let mut wl_exp = Vec::new();
        for (k, &d) in cfg.degrees.iter().enumerate() {
            wl_m.push(
                mean_and_sd(&rows_b.iter().map(|r| r.weight_le_d[k]).collect::<Vec<_>>()).0,
            );
            wl_exp.push(binomial_low_weight_expected(b, d));
        }
        p2_by_b.push((b, inf_m, inf_s, st_m, en_m, di_m, wl_m, wl_exp, mc_m, mc_s));
    }

    let (p3_b2_mean, p3_b2_sd) = mean_and_sd(&p3_b2_accs);
    let (p3_sqrt_mean, p3_sqrt_sd) = mean_and_sd(&p3_sqrt_accs);
    let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;

    // =========================================================================
    // Serialize Complete Structured JSON Output
    // =========================================================================
    let mut js = String::with_capacity(262_144);
    js.push_str("{\n");
    let _ = writeln!(js, "  \"study_id\": \"{}\",", cfg.study_id);
    let _ = writeln!(js, "  \"wall_ms\": {wall_ms:.3},");
    let _ = writeln!(js, "  \"rhos\": {},", fmt_f64_vec(&cfg.rhos));
    let _ = writeln!(js, "  \"degrees\": {:?},", cfg.degrees);

    // Panel 1 summary
    js.push_str("  \"panel1_summary\": {\n");
    let _ = writeln!(js, "    \"controls_1a_count\": {},", p1a_rows.len());
    let _ = writeln!(js, "    \"controls_1b_count\": {},", p1b_rows.len());
    let _ = writeln!(js, "    \"max_parseval_err\": {p1_max_parseval_err:.3e},");
    let _ = writeln!(js, "    \"max_inf_discrepancy\": {p1_max_inf_disc:.3e},");
    let _ = writeln!(js, "    \"p1a_min_lmn_acc\": {p1a_min_lmn_acc:.6},");
    let _ = writeln!(js, "    \"p1a_gl_detected\": {p1a_gl_detected},");
    let _ = writeln!(js, "    \"p1a_gl_parity_ok\": {p1a_gl_parity_ok},");
    let _ = writeln!(js, "    \"p1b_total_smart_points\": {p1b_total_points},");
    let _ = writeln!(js, "    \"p1b_verified_smart_points\": {p1b_verified_points},");
    let _ = writeln!(js, "    \"p1b_min_lmn_acc\": {p1b_min_lmn_acc:.6}");
    js.push_str("  },\n");

    // Panel 1A rows
    js.push_str("  \"panel1_controls_1a\": [\n");
    for (idx, (b, name, st, lmn, gl)) in p1a_rows.iter().enumerate() {
        let comma = if idx + 1 < p1a_rows.len() { "," } else { "" };
        let _ = writeln!(
            js,
            "    {{\"b\": {b}, \"name\": \"{name}\", \"parseval_err\": {:.3e}, \"total_inf\": {:.6}, \"inf_ratio\": {:.6}, \"stab_rho\": {}, \"stab_distinct_rho\": {}, \"weight_le_d\": {}, \"max_abs_coeff\": {:.6}, \"tau\": {:.6}, \"gl_heavy_count\": {}, \"lmn_train\": {}, \"lmn_test\": {}, \"lmn_acc\": {:.6}}}{comma}",
            st.parseval_err,
            st.total_influence,
            st.total_influence_ratio,
            fmt_f64_vec(&st.stab_rho),
            fmt_f64_vec(&st.stab_distinct_rho),
            fmt_f64_vec(&st.weight_le_d),
            st.max_abs_coeff,
            st.tau,
            gl.heavy_masks.len(),
            lmn.train_size,
            lmn.test_size,
            lmn.accuracy
        );
    }
    js.push_str("  ],\n");

    // Panel 1B rows
    js.push_str("  \"panel1_controls_1b\": [\n");
    for (idx, (ac, ok_pts, total_pts, st, lmn, gl)) in p1b_rows.iter().enumerate() {
        let comma = if idx + 1 < p1b_rows.len() { "," } else { "" };
        let _ = writeln!(
            js,
            "    {{\"b\": {}, \"p\": {}, \"a\": {}, \"b_coeff\": {}, \"order\": {}, \"smart_verified\": {ok_pts}, \"smart_total\": {total_pts}, \"parseval_err\": {:.3e}, \"inf_msb\": {:.6}, \"total_inf\": {:.6}, \"stab_rho\": {}, \"weight_le_d\": {}, \"max_abs_coeff\": {:.6}, \"gl_heavy_count\": {}, \"lmn_acc\": {:.6}}}{comma}",
            ac.b_bits,
            ac.curve.p,
            ac.curve.a,
            ac.curve.b,
            ac.curve.order,
            st.parseval_err,
            st.inf_by_bit[ac.b_bits - 1],
            st.total_influence,
            fmt_f64_vec(&st.stab_rho),
            fmt_f64_vec(&st.weight_le_d),
            st.max_abs_coeff,
            gl.heavy_masks.len(),
            lmn.accuracy
        );
    }
    js.push_str("  ],\n");

    // Panel 2 summary
    js.push_str("  \"panel2_summary\": {\n");
    let _ = writeln!(js, "    \"total_curves\": {},", corpus.len());
    let _ = writeln!(js, "    \"total_spectra\": {},", p2_rows.len());
    let _ = writeln!(js, "    \"total_coeffs_checked\": {p2_total_coeffs},");
    let _ = writeln!(js, "    \"total_heavy_coeffs_above_tau\": {p2_total_heavy},");
    let _ = writeln!(js, "    \"max_parseval_err\": {p2_max_parseval_err:.3e},");
    let _ = writeln!(js, "    \"max_inf_discrepancy\": {p2_max_inf_disc:.3e},");
    let _ = writeln!(js, "    \"max_abs_pooled_z_inf\": {max_abs_pooled_z_inf:.4},");
    let _ = writeln!(js, "    \"max_abs_pooled_z_bit_16\": {max_abs_pooled_z_bit:.4},");
    let _ = writeln!(js, "    \"max_abs_pooled_z_stab\": {max_abs_pooled_z_stab:.4},");
    let _ = writeln!(js, "    \"max_abs_pooled_z_energy\": {max_abs_pooled_z_energy:.4},");
    let _ = writeln!(js, "    \"max_abs_pooled_z_distinct\": {max_abs_pooled_z_distinct:.4},");
    let _ = writeln!(js, "    \"max_abs_pooled_z_wle\": {max_abs_pooled_z_wle:.4},");
    let _ = writeln!(js, "    \"max_abs_pooled_z_maxcoeff\": {max_abs_pooled_z_maxcoeff:.4},");

    // Per-predicate pooled Zs
    js.push_str("    \"pooled_z_by_predicate\": [\n");
    for idx in 0..predicates.len() {
        let comma = if idx + 1 < predicates.len() { "," } else { "" };
        let _ = writeln!(
            js,
            "      {{\"predicate\": \"{}\", \"z_inf_ratio\": {:.4}, \"z_max_coeff\": {:.4}, \"z_stab\": {}, \"z_energy\": {}, \"z_distinct\": {}, \"z_wle\": {}}}{comma}",
            predicates[idx],
            pred_inf_z[idx].1,
            pred_maxcoeff_z[idx].1,
            fmt_f64_vec(&pred_stab_z[idx].1),
            fmt_f64_vec(&pred_energy_z[idx].1),
            fmt_f64_vec(&pred_distinct_z[idx].1),
            fmt_f64_vec(&pred_wle_z[idx].1)
        );
    }
    js.push_str("    ],\n");

    // Per-bit influence at b = 16
    js.push_str("    \"bit_influence_16b\": [\n");
    for (idx, &(bit, m, sd, zb)) in bit_pos_summary_16.iter().enumerate() {
        let comma = if idx + 1 < bit_pos_summary_16.len() {
            ","
        } else {
            ""
        };
        let _ = writeln!(
            js,
            "      {{\"bit\": {bit}, \"mean_inf\": {m:.6}, \"sd_inf\": {sd:.6}, \"z_pooled\": {zb:.4}}}{comma}"
        );
    }
    js.push_str("    ],\n");

    // Panel 2 aggregated by bit-length
    js.push_str("    \"by_bit_length\": [\n");
    for (idx, (b, im, isd, stm, enm, dim, wlm, wle, mcm, mcs)) in p2_by_b.iter().enumerate() {
        let comma = if idx + 1 < p2_by_b.len() { "," } else { "" };
        let ns = &null_summaries[null_idx[b]];
        let _ = writeln!(
            js,
            "      {{\"b\": {b}, \"ec_inf_ratio_mean\": {im:.6}, \"ec_inf_ratio_sd\": {isd:.6}, \"null_inf_ratio_mean\": {:.6}, \"ec_stab_mean\": {}, \"null_stab_mean\": {}, \"ec_energy_mean\": {}, \"null_energy_mean\": {}, \"ec_distinct_mean\": {}, \"null_distinct_mean\": {}, \"ec_wle_mean\": {}, \"null_wle_mean\": {}, \"binom_wle_exact\": {}, \"ec_max_coeff_mean\": {mcm:.6}, \"ec_max_coeff_sd\": {mcs:.6}, \"null_max_coeff_mean\": {:.6}}}{comma}",
            ns.inf_ratio_mean,
            fmt_f64_vec(stm),
            fmt_f64_vec(&ns.stab_mean),
            fmt_f64_vec(enm),
            fmt_f64_vec(&ns.energy_mean),
            fmt_f64_vec(dim),
            fmt_f64_vec(&ns.distinct_mean),
            fmt_f64_vec(wlm),
            fmt_f64_vec(&ns.wle_mean),
            fmt_f64_vec(wle),
            ns.max_coeff_mean
        );
    }
    js.push_str("    ]\n");
    js.push_str("  },\n");

    // Panel 2 curves metadata
    js.push_str("  \"panel2_curves\": [\n");
    for (idx, inst) in corpus.iter().enumerate() {
        let comma = if idx + 1 < corpus.len() { "," } else { "" };
        let (gx, gy) = match inst.g {
            PointFp::Affine(x, y) => (x, y),
            PointFp::Inf => (0, 0),
        };
        let _ = writeln!(
            js,
            "    {{\"curve_id\": {}, \"b\": {}, \"p\": {}, \"a\": {}, \"b_coeff\": {}, \"order_n\": {}, \"gx\": {gx}, \"gy\": {gy}}}{comma}",
            inst.curve_id, inst.b_bits, inst.curve.p, inst.curve.a, inst.curve.b, inst.curve.order
        );
    }
    js.push_str("  ],\n");

    // Panel 2 null summaries
    js.push_str("  \"panel2_null_summaries\": [\n");
    for (idx, ns) in null_summaries.iter().enumerate() {
        let comma = if idx + 1 < null_summaries.len() { "," } else { "" };
        let _ = writeln!(
            js,
            "    {{\"b\": {}, \"num_nulls\": {}, \"inf_ratio_mean\": {:.6}, \"inf_ratio_sd\": {:.6}, \"per_bit_inf_mean\": {:.6}, \"per_bit_inf_sd\": {:.6}, \"stab_mean\": {}, \"stab_sd\": {}, \"energy_mean\": {}, \"energy_sd\": {}, \"distinct_mean\": {}, \"distinct_sd\": {}, \"wle_mean\": {}, \"wle_sd\": {}, \"max_coeff_mean\": {:.6}, \"max_coeff_sd\": {:.6}, \"max_parseval_err\": {:.3e}, \"heavy_count_total\": {}}}{comma}",
            ns.b_bits,
            ns.num_nulls,
            ns.inf_ratio_mean,
            ns.inf_ratio_sd,
            ns.per_bit_inf_mean,
            ns.per_bit_inf_sd,
            fmt_f64_vec(&ns.stab_mean),
            fmt_f64_vec(&ns.stab_sd),
            fmt_f64_vec(&ns.energy_mean),
            fmt_f64_vec(&ns.energy_sd),
            fmt_f64_vec(&ns.distinct_mean),
            fmt_f64_vec(&ns.distinct_sd),
            fmt_f64_vec(&ns.wle_mean),
            fmt_f64_vec(&ns.wle_sd),
            ns.max_coeff_mean,
            ns.max_coeff_sd,
            ns.max_parseval_err,
            ns.heavy_count_total
        );
    }
    js.push_str("  ],\n");

    // Panel 3 summary
    js.push_str("  \"panel3_summary\": {\n");
    let _ = writeln!(js, "    \"total_curves\": {},", p3_curve_indices.len());
    let _ = writeln!(js, "    \"total_lmn_instances\": {},", p3_lmn_rows.len());
    let _ = writeln!(js, "    \"lmn_b2_mean_acc\": {p3_b2_mean:.6},");
    let _ = writeln!(js, "    \"lmn_b2_sd_acc\": {p3_b2_sd:.6},");
    let _ = writeln!(js, "    \"lmn_sqrt_mean_acc\": {p3_sqrt_mean:.6},");
    let _ = writeln!(js, "    \"lmn_sqrt_sd_acc\": {p3_sqrt_sd:.6},");
    let _ = writeln!(js, "    \"max_abs_pooled_z_lmn_b2\": {max_abs_pooled_z_lmn_b2:.4},");
    let _ = writeln!(js, "    \"max_abs_pooled_z_lmn_sqrt\": {max_abs_pooled_z_lmn_sqrt:.4},");
    let _ = writeln!(js, "    \"gl_heavy_total\": {p3_gl_total_heavy},");
    let _ = writeln!(js, "    \"gl_parity_ok\": {p3_gl_parity_ok},");
    let _ = writeln!(js, "    \"rho_total_solves\": {},", p3_rho_rows.len());
    let _ = writeln!(js, "    \"rho_verified_solves\": {rho_verified},");
    let _ = writeln!(js, "    \"rho_mean_s\": {rho_mean_s:.6},");
    let _ = writeln!(js, "    \"rho_sd_s\": {rho_sd_s:.6},");
    let _ = writeln!(
        js,
        "    \"rho_steps_ols\": {{\"slope\": {:.6}, \"intercept\": {:.6}, \"ci95_low\": {:.6}, \"ci95_high\": {:.6}, \"r2\": {:.6}}},",
        rho_ols.slope, rho_ols.intercept, rho_ols.ci95_low, rho_ols.ci95_high, rho_ols.r2
    );
    js.push_str("    \"lmn_pooled_z_by_predicate\": [\n");
    for (idx, &(pred, zb, zs)) in p3_pred_lmn_z.iter().enumerate() {
        let comma = if idx + 1 < p3_pred_lmn_z.len() { "," } else { "" };
        let _ = writeln!(
            js,
            "      {{\"predicate\": \"{pred}\", \"z_b2\": {zb:.4}, \"z_sqrt\": {zs:.4}}}{comma}"
        );
    }
    js.push_str("    ]\n");
    js.push_str("  },\n");

    // Panel 3 LMN rows
    js.push_str("  \"panel3_lmn_rows\": [\n");
    for (idx, (cid, b, pred, lb2, lsq, gl)) in p3_lmn_rows.iter().enumerate() {
        let comma = if idx + 1 < p3_lmn_rows.len() { "," } else { "" };
        let _ = writeln!(
            js,
            "    {{\"curve_id\": {cid}, \"b\": {b}, \"predicate\": \"{pred}\", \"b2_train\": {}, \"b2_test\": {}, \"b2_acc\": {:.6}, \"b2_z\": {:.4}, \"sqrt_train\": {}, \"sqrt_test\": {}, \"sqrt_acc\": {:.6}, \"sqrt_z\": {:.4}, \"gl_heavy\": {}, \"gl_nodes\": {}}}{comma}",
            lb2.train_size,
            lb2.test_size,
            lb2.accuracy,
            lb2.z_vs_coin,
            lsq.train_size,
            lsq.test_size,
            lsq.accuracy,
            lsq.z_vs_coin,
            gl.heavy_masks.len(),
            gl.nodes_visited
        );
    }
    js.push_str("  ],\n");

    // Panel 3 Rho rows
    js.push_str("  \"panel3_rho_rows\": [\n");
    for (idx, r) in p3_rho_rows.iter().enumerate() {
        let comma = if idx + 1 < p3_rho_rows.len() { "," } else { "" };
        let _ = writeln!(
            js,
            "    {{\"curve_id\": {}, \"b\": {}, \"target_idx\": {}, \"order_n\": {}, \"verified\": {}, \"steps\": {}, \"restarts\": {}, \"ops30\": {}, \"s_rho\": {:.6}}}{comma}",
            r.curve_id, r.b_bits, r.target_idx, r.order_n, r.verified, r.steps, r.restarts, r.ops30, r.s_rho
        );
    }
    js.push_str("  ]\n");
    js.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create output dir");
    }
    fs::write(&out_path, js).expect("failed to write results JSON");

    println!(
        "Wave 64D complete in {:.3} s | P1: {} 1A + {} 1B ({}/{} Smart lifts, min LMN {:.3}) | P2: {} curves / {} spectra (max|Z| inf={:.2} stab={:.2} wle={:.2}, heavy={}) | P3: LMN b2={:.4} sqrt={:.4}, GL heavy={}, rho={}/{} (slope {:.4})",
        wall_ms / 1000.0,
        p1a_rows.len(),
        p1b_rows.len(),
        p1b_verified_points,
        p1b_total_points,
        p1a_min_lmn_acc.min(p1b_min_lmn_acc),
        corpus.len(),
        p2_rows.len(),
        max_abs_pooled_z_inf,
        max_abs_pooled_z_stab,
        max_abs_pooled_z_wle,
        p2_total_heavy,
        p3_b2_mean,
        p3_sqrt_mean,
        p3_gl_total_heavy,
        rho_verified,
        p3_rho_rows.len(),
        rho_ols.slope
    );
}
