#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use prime_hardcore_bit_goldreich_levin::sealed_oracle::{
    NoisyGlOracle, NoisyLsbOracle, NoisyMsbOracle, TrackedPoint,
};
use prime_hardcore_bit_goldreich_levin::{
    compute_binary_cell_stats, eval_all_coord_predictors, generate_prime_order_curve,
    goldreich_levin_fwht, lsb_halving_reduction, msb_binary_search_reduction,
    msb_binary_search_shifted, ols_fit, solve_pollard_rho_w, CoordBitOracle, CoordGlOracle, Curve,
    OlsFit, SplitMix64, PREDICTOR_NAMES,
};

/// Minimal zero-dep extractor for integer fields from SEEDS.json.
fn parse_u64_field(text: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &text[pos + needle.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end]
        .parse::<u64>()
        .unwrap_or_else(|e| panic!("failed to parse u64 for {key}: {e}"))
}

fn parse_u32_array(text: &str, key: &str) -> Vec<u32> {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing array {key}"));
    let rest = &text[pos + needle.len()..];
    let lb = rest.find('[').expect("missing [");
    let rb = rest[lb..].find(']').expect("missing ]");
    rest[lb + 1..lb + rb]
        .split(',')
        .map(|s| s.trim().parse::<u32>().expect("bad u32"))
        .collect()
}

fn parse_f64_array(text: &str, key: &str) -> Vec<f64> {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing array {key}"));
    let rest = &text[pos + needle.len()..];
    let lb = rest.find('[').expect("missing [");
    let rb = rest[lb..].find(']').expect("missing ]");
    rest[lb + 1..lb + rb]
        .split(',')
        .map(|s| s.trim().parse::<f64>().expect("bad f64"))
        .collect()
}

fn fmt_ols_json(fit: &OlsFit) -> String {
    format!(
        "{{\"slope\":{:.6},\"intercept\":{:.6},\"ci95_low\":{:.6},\"ci95_high\":{:.6},\"r2\":{:.6},\"n\":{}}}",
        fit.slope, fit.intercept, fit.ci95_low, fit.ci95_high, fit.r2, fit.n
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
    assert!(!seeds_path.is_empty(), "missing --seeds");
    assert!(!out_path.is_empty(), "missing --out");

    let seeds_txt = fs::read_to_string(&seeds_path).expect("read SEEDS.json");

    // Extract streams
    let s_p1_curves = parse_u64_field(&seeds_txt, "panel1_curve_gen");
    let s_p1_targets = parse_u64_field(&seeds_txt, "panel1_targets");
    let s_p1_lsb = parse_u64_field(&seeds_txt, "panel1_lsb_oracle");
    let s_p1_msb = parse_u64_field(&seeds_txt, "panel1_msb_oracle");
    let s_p1_rho = parse_u64_field(&seeds_txt, "panel1_rho_walks");

    let s_p2_targets = parse_u64_field(&seeds_txt, "panel2_targets");
    let s_p2_basis = parse_u64_field(&seeds_txt, "panel2_gl_basis");
    let s_p2_oracle = parse_u64_field(&seeds_txt, "panel2_gl_oracle");

    let s_p3_curves = parse_u64_field(&seeds_txt, "panel3_curve_gen");
    let s_p3_audit = parse_u64_field(&seeds_txt, "panel3_audit_targets");
    let s_p3_masks = parse_u64_field(&seeds_txt, "panel3_gl_masks");
    let s_p3_plug_t = parse_u64_field(&seeds_txt, "panel3_plugin_targets");
    let s_p3_plug_o = parse_u64_field(&seeds_txt, "panel3_plugin_oracle");
    let s_p3_plug_r = parse_u64_field(&seeds_txt, "panel3_plugin_rho");

    let p1_section = &seeds_txt[seeds_txt.find("\"panel1_params\"").unwrap()..];
    let p1_curve_bits = parse_u32_array(p1_section, "curve_bits");
    let p1_targets_per_curve = parse_u64_field(p1_section, "targets_per_curve") as usize;
    let p1_p_errs = parse_f64_array(p1_section, "p_err_levels");
    let p1_rho_w = parse_u64_field(p1_section, "rho_walk_width") as usize;

    let p2_section = &seeds_txt[seeds_txt.find("\"panel2_params\"").unwrap()..];
    let p2_targets_per_curve = parse_u64_field(p2_section, "targets_per_curve") as usize;
    let p2_eps_levels = parse_f64_array(p2_section, "eps_levels");
    let p2_gl_m = parse_u64_field(p2_section, "gl_m") as u32;
    let p2_gl_top = parse_u64_field(p2_section, "gl_top_candidates") as usize;

    let p3_section = &seeds_txt[seeds_txt.find("\"panel3_params\"").unwrap()..];
    let p3_curve_bits = parse_u32_array(p3_section, "curve_bits");
    let p3_audit_per_curve = parse_u64_field(p3_section, "audit_targets_per_curve") as usize;
    let p3_plugin_per_curve = parse_u64_field(p3_section, "plugin_targets_per_curve") as usize;
    let p3_rho_w = parse_u64_field(p3_section, "rho_walk_width") as usize;

    let total_t0 = Instant::now();

    // =========================================================================
    // PANEL 1: Live Positive Control A (Noisy LSB Halving & Noisy MSB Bisection)
    // =========================================================================
    let p1_t0 = Instant::now();
    let mut rng_p1_c = SplitMix64::new(s_p1_curves);
    let mut rng_p1_t = SplitMix64::new(s_p1_targets);
    let mut rng_p1_lsb = SplitMix64::new(s_p1_lsb);
    let mut rng_p1_msb = SplitMix64::new(s_p1_msb);
    let mut rng_p1_rho = SplitMix64::new(s_p1_rho);

    let p1_curves: Vec<Curve> = p1_curve_bits
        .iter()
        .map(|&b| generate_prime_order_curve(b, &mut rng_p1_c))
        .collect();

    let n_p1 = p1_curves.len();
    let n_noise = p1_p_errs.len();

    let mut lsb_total = 0u64;
    let mut lsb_verified = 0u64;
    let mut msb_total = 0u64;
    let mut msb_verified = 0u64;
    let mut rho_total = 0u64;
    let mut rho_verified = 0u64;
    let mut rho_restarts = 0u64;

    // Per-curve means: [noise_idx][curve_idx]
    let mut lsb_curve_queries = vec![vec![0.0f64; n_p1]; n_noise];
    let mut msb_curve_queries = vec![vec![0.0f64; n_p1]; n_noise];
    let mut msb_curve_ec_ops = vec![vec![0.0f64; n_p1]; n_noise];
    let mut rho_curve_steps = vec![0.0f64; n_p1];

    let mut p1_curve_rows = Vec::with_capacity(n_p1);

    for (ci, curve) in p1_curves.iter().enumerate() {
        let mut ks = Vec::with_capacity(p1_targets_per_curve);
        for _ in 0..p1_targets_per_curve {
            ks.push(1 + rng_p1_t.next_range(curve.n - 1));
        }

        // Matched W=16 <-1>-quotient Pollard rho
        let mut rho_sum = 0u64;
        for &k in &ks {
            let q = curve.mul(k, curve.g);
            let res = solve_pollard_rho_w(curve, q, p1_rho_w, &mut rng_p1_rho);
            rho_total += 1;
            if res.verified && res.recovered == k {
                rho_verified += 1;
            }
            rho_restarts += u64::from(res.restarts);
            rho_sum += res.steps;
        }
        rho_curve_steps[ci] = (rho_sum as f64) / (p1_targets_per_curve as f64);

        // Noisy LSB & MSB across all 4 noise levels
        for (ni, &p_err) in p1_p_errs.iter().enumerate() {
            let eps = 0.5 - p_err;
            let mut lsb_q_sum = 0u64;
            let mut msb_q_sum = 0u64;
            let mut msb_op_sum = 0u64;
            for &k in &ks {
                let q_tr = TrackedPoint::target(curve, k);

                let mut l_oracle = NoisyLsbOracle::new(p_err, rng_p1_lsb.next_u64());
                let l_res =
                    lsb_halving_reduction(curve, &q_tr, eps, &mut l_oracle, &mut rng_p1_lsb, 6);
                lsb_total += 1;
                if l_res.verified && l_res.recovered == Some(k) {
                    lsb_verified += 1;
                }
                lsb_q_sum += l_res.queries;

                let mut m_oracle = NoisyMsbOracle::new(curve.n, p_err, rng_p1_msb.next_u64());
                let m_res = msb_binary_search_reduction(curve, &q_tr, eps, &mut m_oracle, 6);
                msb_total += 1;
                if m_res.verified && m_res.recovered == Some(k) {
                    msb_verified += 1;
                }
                msb_q_sum += m_res.queries;
                msb_op_sum += m_res.group_ops;
            }
            lsb_curve_queries[ni][ci] = (lsb_q_sum as f64) / (p1_targets_per_curve as f64);
            msb_curve_queries[ni][ci] = (msb_q_sum as f64) / (p1_targets_per_curve as f64);
            msb_curve_ec_ops[ni][ci] = (msb_op_sum as f64) / (p1_targets_per_curve as f64);
        }

        p1_curve_rows.push(format!(
            "{{\"curve_idx\":{},\"bits\":{},\"p\":{},\"n\":{},\"rho_steps\":{:.3},\"lsb_q_p0\":{:.3},\"lsb_q_p15\":{:.3},\"lsb_q_p25\":{:.3},\"lsb_q_p30\":{:.3},\"msb_q_p0\":{:.3},\"msb_q_p15\":{:.3},\"msb_q_p25\":{:.3},\"msb_q_p30\":{:.3},\"msb_ec_p25\":{:.3}}}",
            ci,
            curve.bits,
            curve.p,
            curve.n,
            rho_curve_steps[ci],
            lsb_curve_queries[0][ci],
            lsb_curve_queries[1][ci],
            lsb_curve_queries[2][ci],
            lsb_curve_queries[3][ci],
            msb_curve_queries[0][ci],
            msb_curve_queries[1][ci],
            msb_curve_queries[2][ci],
            msb_curve_queries[3][ci],
            msb_curve_ec_ops[2][ci],
        ));
    }

    let log_n_p1: Vec<f64> = p1_curves.iter().map(|c| (c.n as f64).ln()).collect();
    let log_rho_p1: Vec<f64> = rho_curve_steps.iter().map(|&v| v.ln()).collect();
    let ols_rho_p1 = ols_fit(&log_n_p1, &log_rho_p1);

    let mut p1_noise_summaries = Vec::with_capacity(n_noise);
    let mut max_alpha_lsb = 0.0f64;
    let mut max_alpha_msb = 0.0f64;
    let mut speedup_22b_lsb_p0 = 0.0f64;
    let mut speedup_22b_lsb_p25 = 0.0f64;
    let mut speedup_22b_msb_p0 = 0.0f64;
    let mut speedup_22b_msb_p25 = 0.0f64;

    // 22b curves are indices where curve.bits == 22
    let idx_22b: Vec<usize> = p1_curves
        .iter()
        .enumerate()
        .filter(|(_, c)| c.bits == 22)
        .map(|(i, _)| i)
        .collect();
    let mean_rho_22b: f64 =
        idx_22b.iter().map(|&i| rho_curve_steps[i]).sum::<f64>() / (idx_22b.len() as f64);

    let idx_20_22b: Vec<usize> = p1_curves
        .iter()
        .enumerate()
        .filter(|(_, c)| c.bits >= 20)
        .map(|(i, _)| i)
        .collect();
    let mean_rho_20_22b: f64 =
        idx_20_22b.iter().map(|&i| rho_curve_steps[i]).sum::<f64>() / (idx_20_22b.len() as f64);

    for (ni, &p_err) in p1_p_errs.iter().enumerate() {
        let eps = 0.5 - p_err;
        let ly_lsb: Vec<f64> = lsb_curve_queries[ni].iter().map(|&v| v.ln()).collect();
        let ly_msb: Vec<f64> = msb_curve_queries[ni].iter().map(|&v| v.ln()).collect();
        let fit_lsb = ols_fit(&log_n_p1, &ly_lsb);
        let fit_msb = ols_fit(&log_n_p1, &ly_msb);
        max_alpha_lsb = max_alpha_lsb.max(fit_lsb.slope);
        max_alpha_msb = max_alpha_msb.max(fit_msb.slope);

        let mean_lsb_22b = idx_22b
            .iter()
            .map(|&i| lsb_curve_queries[ni][i])
            .sum::<f64>()
            / (idx_22b.len() as f64);
        let mean_msb_22b = idx_22b
            .iter()
            .map(|&i| msb_curve_queries[ni][i])
            .sum::<f64>()
            / (idx_22b.len() as f64);
        let mean_msb_ec_22b = idx_22b
            .iter()
            .map(|&i| msb_curve_ec_ops[ni][i])
            .sum::<f64>()
            / (idx_22b.len() as f64);
        let sp_lsb_22b = mean_rho_22b / mean_lsb_22b;
        let sp_msb_22b = mean_rho_22b / mean_msb_22b;
        let sp_msb_ec_22b = mean_rho_22b / mean_msb_ec_22b;

        let mean_lsb_20_22b = idx_20_22b
            .iter()
            .map(|&i| lsb_curve_queries[ni][i])
            .sum::<f64>()
            / (idx_20_22b.len() as f64);
        let mean_msb_20_22b = idx_20_22b
            .iter()
            .map(|&i| msb_curve_queries[ni][i])
            .sum::<f64>()
            / (idx_20_22b.len() as f64);

        if ni == 0 {
            speedup_22b_lsb_p0 = sp_lsb_22b;
            speedup_22b_msb_p0 = sp_msb_22b;
        }
        if ni == 2 {
            speedup_22b_lsb_p25 = sp_lsb_22b;
            speedup_22b_msb_p25 = sp_msb_22b;
        }

        p1_noise_summaries.push(format!(
            "{{\"p_err\":{:.2},\"eps\":{:.2},\"accuracy\":{:.2},\"ols_lsb\":{},\"ols_msb\":{},\"mean_lsb_q_22b\":{:.3},\"mean_msb_q_22b\":{:.3},\"mean_msb_ec_22b\":{:.3},\"mean_rho_steps_22b\":{:.3},\"speedup_lsb_22b\":{:.3},\"speedup_msb_22b\":{:.3},\"speedup_msb_ec_22b\":{:.3},\"speedup_lsb_20_22b\":{:.3},\"speedup_msb_20_22b\":{:.3}}}",
            p_err,
            eps,
            1.0 - p_err,
            fmt_ols_json(&fit_lsb),
            fmt_ols_json(&fit_msb),
            mean_lsb_22b,
            mean_msb_22b,
            mean_msb_ec_22b,
            mean_rho_22b,
            sp_lsb_22b,
            sp_msb_22b,
            sp_msb_ec_22b,
            mean_rho_20_22b / mean_lsb_20_22b,
            mean_rho_20_22b / mean_msb_20_22b,
        ));
    }
    let p1_wall_s = p1_t0.elapsed().as_secs_f64();

    // =========================================================================
    // PANEL 2: Live Positive Control B (Goldreich-Levin m=8 FWHT List Decoding)
    // =========================================================================
    let p2_t0 = Instant::now();
    let mut rng_p2_t = SplitMix64::new(s_p2_targets);
    let mut rng_p2_b = SplitMix64::new(s_p2_basis);
    let mut rng_p2_o = SplitMix64::new(s_p2_oracle);

    let n_eps = p2_eps_levels.len();
    let mut gl_total = 0u64;
    let mut gl_verified = 0u64;
    let mut gl_rank1_hits = 0u64;
    let mut gl_curve_queries = vec![vec![0.0f64; n_p1]; n_eps];
    let mut gl_eps_snr_sum = vec![0.0f64; n_eps];
    let mut gl_eps_rank1 = vec![0u64; n_eps];
    let mut gl_eps_count = vec![0u64; n_eps];
    let mut gl_curve_rows = Vec::with_capacity(n_p1);

    for (ci, curve) in p1_curves.iter().enumerate() {
        let mut ks = Vec::with_capacity(p2_targets_per_curve);
        for _ in 0..p2_targets_per_curve {
            ks.push(1 + rng_p2_t.next_range(curve.n - 1));
        }
        for (ei, &eps) in p2_eps_levels.iter().enumerate() {
            let p_err = 0.5 - eps;
            let mut q_sum = 0u64;
            for &k in &ks {
                let q_pt = curve.mul(k, curve.g);
                let mut gl_o = NoisyGlOracle::new(k, p_err, rng_p2_o.next_u64());
                let res = goldreich_levin_fwht(
                    curve,
                    q_pt,
                    p2_gl_m,
                    p2_gl_top,
                    &mut gl_o,
                    &mut rng_p2_b,
                    4,
                );
                gl_total += 1;
                gl_eps_count[ei] += 1;
                if res.verified && res.recovered == Some(k) {
                    gl_verified += 1;
                }
                if res.candidate_rank == 1 {
                    gl_rank1_hits += 1;
                    gl_eps_rank1[ei] += 1;
                }
                gl_eps_snr_sum[ei] += res.peak_snr;
                q_sum += res.queries;
            }
            gl_curve_queries[ei][ci] = (q_sum as f64) / (p2_targets_per_curve as f64);
        }

        gl_curve_rows.push(format!(
            "{{\"curve_idx\":{},\"bits\":{},\"n\":{},\"gl_q_eps35\":{:.1},\"gl_q_eps25\":{:.1},\"gl_q_eps20\":{:.1}}}",
            ci,
            curve.bits,
            curve.n,
            gl_curve_queries[0][ci],
            gl_curve_queries[1][ci],
            gl_curve_queries[2][ci],
        ));
    }

    let mut p2_eps_summaries = Vec::with_capacity(n_eps);
    let mut max_alpha_gl = 0.0f64;
    for (ei, &eps) in p2_eps_levels.iter().enumerate() {
        let ly: Vec<f64> = gl_curve_queries[ei].iter().map(|&v| v.ln()).collect();
        let fit = ols_fit(&log_n_p1, &ly);
        max_alpha_gl = max_alpha_gl.max(fit.slope);
        let mean_snr = gl_eps_snr_sum[ei] / (gl_eps_count[ei] as f64);
        let mean_q_22b = idx_22b
            .iter()
            .map(|&i| gl_curve_queries[ei][i])
            .sum::<f64>()
            / (idx_22b.len() as f64);
        p2_eps_summaries.push(format!(
            "{{\"eps\":{:.2},\"accuracy\":{:.2},\"verified\":{},\"total\":{},\"rank1_hits\":{},\"mean_peak_snr\":{:.4},\"mean_q_22b\":{:.1},\"ols_gl\":{}}}",
            eps,
            0.5 + eps,
            gl_eps_count[ei],
            gl_eps_count[ei],
            gl_eps_rank1[ei],
            mean_snr,
            mean_q_22b,
            fmt_ols_json(&fit),
        ));
    }
    let p2_wall_s = p2_t0.elapsed().as_secs_f64();

    // =========================================================================
    // PANEL 3: Core Cold Coordinate-Only Single-Bit Bias Audit (32 curves, 38,400 targets)
    //          + Live 64-Target Contrapositive Reduction Plug-In Null
    // =========================================================================
    let p3_t0 = Instant::now();
    let mut rng_p3_c = SplitMix64::new(s_p3_curves);
    let mut rng_p3_a = SplitMix64::new(s_p3_audit);
    let mut rng_p3_m = SplitMix64::new(s_p3_masks);
    let mut rng_p3_pt = SplitMix64::new(s_p3_plug_t);
    let mut rng_p3_po = SplitMix64::new(s_p3_plug_o);
    let mut rng_p3_pr = SplitMix64::new(s_p3_plug_r);

    let p3_curves: Vec<Curve> = p3_curve_bits
        .iter()
        .map(|&b| generate_prime_order_curve(b, &mut rng_p3_c))
        .collect();

    // 12 predictors x 3 hard-core bits -> contingency counts [pred][bit][p_val * 2 + y_val]
    let mut counts = [[[0u64; 4]; 3]; 12];
    let mut total_audit_targets = 0u64;

    for curve in &p3_curves {
        let b = curve.order_bits();
        let mask_b = (1u64 << b) - 1;
        let mut r_curve = rng_p3_m.next_u64() & mask_b;
        if r_curve == 0 {
            r_curve = 1;
        }
        for _ in 0..p3_audit_per_curve {
            let k = 1 + rng_p3_a.next_range(curve.n - 1);
            let q = curve.mul(k, curve.g);
            let y_bits = [
                (k & 1) == 1,
                u128::from(k) * 2 >= u128::from(curve.n),
                ((k & r_curve).count_ones() & 1) == 1,
            ];
            let preds = eval_all_coord_predictors(curve, q);
            for pi in 0..12 {
                let p_idx = usize::from(preds[pi]) << 1;
                for bi in 0..3 {
                    let cell_slot = p_idx | usize::from(y_bits[bi]);
                    counts[pi][bi][cell_slot] += 1;
                }
            }
            total_audit_targets += 1;
        }
    }

    let bit_names = ["lsb_k", "msb_k", "gl_inner_prod"];
    let mut matrix_rows = Vec::with_capacity(36);
    let mut min_auc = 1.0f64;
    let mut max_auc = 0.0f64;
    let mut max_mi_bc = 0.0f64;
    let mut max_abs_z_acc = 0.0f64;
    let mut max_abs_z_phi = 0.0f64;
    let mut max_abs_bias = 0.0f64;

    // Best coordinate predictor per hard-core bit (by largest |z_phi|)
    let mut best_pred_for_bit = [0usize; 3];
    let mut best_z_for_bit = [-1.0f64; 3];

    for pi in 0..12 {
        for bi in 0..3 {
            let c = counts[pi][bi];
            let st = compute_binary_cell_stats(c[0], c[1], c[2], c[3]);
            min_auc = min_auc.min(st.auc);
            max_auc = max_auc.max(st.auc);
            max_mi_bc = max_mi_bc.max(st.mi_bc_bits);
            max_abs_z_acc = max_abs_z_acc.max(st.z_acc.abs());
            max_abs_z_phi = max_abs_z_phi.max(st.z_phi.abs());
            max_abs_bias = max_abs_bias.max(st.abs_bias);
            if st.z_phi.abs() > best_z_for_bit[bi] {
                best_z_for_bit[bi] = st.z_phi.abs();
                best_pred_for_bit[bi] = pi;
            }
            matrix_rows.push(format!(
                "{{\"predictor\":\"{}\",\"pred_idx\":{},\"bit\":\"{}\",\"bit_idx\":{},\"total\":{},\"acc\":{:.6},\"abs_bias\":{:.6},\"z_acc\":{:.4},\"z_phi\":{:.4},\"auc\":{:.6},\"mi_raw_bits\":{:.7},\"mi_bc_bits\":{:.7}}}",
                PREDICTOR_NAMES[pi],
                pi,
                bit_names[bi],
                bi,
                st.total,
                st.acc,
                st.abs_bias,
                st.z_acc,
                st.z_phi,
                st.auc,
                st.mi_raw_bits,
                st.mi_bc_bits,
            ));
        }
    }

    // Live 64-Target Contrapositive Plug-In Test
    let mut plugin_total = 0u64;
    let mut cold_lsb_rec = 0u64;
    let mut cold_msb_rec = 0u64;
    let mut cold_gl_rec = 0u64;
    let mut ctrl_lsb_rec = 0u64;
    let mut ctrl_msb_rec = 0u64;
    let mut ctrl_gl_rec = 0u64;
    let mut plug_rho_rec = 0u64;
    let mut plug_rho_restarts = 0u64;
    let mut plug_rho_curve_steps = Vec::with_capacity(p3_curves.len());
    let mut plug_log_n = Vec::with_capacity(p3_curves.len());

    let ctrl_eps = 0.20;
    let ctrl_p_err = 0.5 - ctrl_eps;

    for curve in &p3_curves {
        let mut rho_sum = 0u64;
        for _ in 0..p3_plugin_per_curve {
            let k = 1 + rng_p3_pt.next_range(curve.n - 1);
            let q_tr = TrackedPoint::target(curve, k);
            let q_pt = q_tr.pt();
            plugin_total += 1;

            // 1. Cold top coordinate predictors plugged directly into live reductions
            let mut c_lsb_o = CoordBitOracle::new(curve, best_pred_for_bit[0]);
            let r_cl = lsb_halving_reduction(curve, &q_tr, ctrl_eps, &mut c_lsb_o, &mut rng_p3_po, 1);
            if r_cl.verified && r_cl.recovered == Some(k) {
                cold_lsb_rec += 1;
            }

            let mut c_msb_o = CoordBitOracle::new(curve, best_pred_for_bit[1]);
            let r_cm = msb_binary_search_shifted(curve, &q_tr, 64, &mut c_msb_o, &mut rng_p3_po);
            if r_cm.verified && r_cm.recovered == Some(k) {
                cold_msb_rec += 1;
            }

            let mut c_gl_o = CoordGlOracle::new(curve, q_pt, best_pred_for_bit[2]);
            let r_cg = goldreich_levin_fwht(curve, q_pt, p2_gl_m, 1, &mut c_gl_o, &mut rng_p3_po, 1);
            if r_cg.verified && r_cg.recovered == Some(k) {
                cold_gl_rec += 1;
            }

            // 2. Genuine eps = 0.20 noisy oracles on the EXACT same 64 targets
            let mut g_lsb_o = NoisyLsbOracle::new(ctrl_p_err, rng_p3_po.next_u64());
            let r_gl_s = lsb_halving_reduction(curve, &q_tr, ctrl_eps, &mut g_lsb_o, &mut rng_p3_po, 6);
            if r_gl_s.verified && r_gl_s.recovered == Some(k) {
                ctrl_lsb_rec += 1;
            }

            let mut g_msb_o = NoisyMsbOracle::new(curve.n, ctrl_p_err, rng_p3_po.next_u64());
            let r_gm_s = msb_binary_search_reduction(curve, &q_tr, ctrl_eps, &mut g_msb_o, 6);
            if r_gm_s.verified && r_gm_s.recovered == Some(k) {
                ctrl_msb_rec += 1;
            }

            let mut g_gl_o = NoisyGlOracle::new(k, ctrl_p_err, rng_p3_po.next_u64());
            let r_gg_s = goldreich_levin_fwht(curve, q_pt, p2_gl_m, p2_gl_top, &mut g_gl_o, &mut rng_p3_po, 4);
            if r_gg_s.verified && r_gg_s.recovered == Some(k) {
                ctrl_gl_rec += 1;
            }

            // 3. Matched cold W = 16 <-1>-quotient Pollard rho
            let r_rho = solve_pollard_rho_w(curve, q_pt, p3_rho_w, &mut rng_p3_pr);
            if r_rho.verified && r_rho.recovered == k {
                plug_rho_rec += 1;
            }
            plug_rho_restarts += u64::from(r_rho.restarts);
            rho_sum += r_rho.steps;
        }
        plug_log_n.push((curve.n as f64).ln());
        plug_rho_curve_steps.push(((rho_sum as f64) / (p3_plugin_per_curve as f64)).ln());
    }
    let ols_plug_rho = ols_fit(&plug_log_n, &plug_rho_curve_steps);
    let p3_wall_s = p3_t0.elapsed().as_secs_f64();
    let total_wall_s = total_t0.elapsed().as_secs_f64();

    // Emit clean deterministic JSON
    let json = format!(
        "{{\n\
  \"study_id\": \"PRIME-HARDCORE-BIT-GOLDREICH-LEVIN-REDUCTION-20261225\",\n\
  \"expspec_id\": \"EXP-PHGL-001\",\n\
  \"total_wall_s\": {:.6},\n\
  \"panel1_summary\": {{\n\
    \"wall_s\": {:.6},\n\
    \"total_curves\": {},\n\
    \"lsb_total\": {},\n\
    \"lsb_verified\": {},\n\
    \"msb_total\": {},\n\
    \"msb_verified\": {},\n\
    \"rho_total\": {},\n\
    \"rho_verified\": {},\n\
    \"rho_restarts\": {},\n\
    \"ols_rho\": {},\n\
    \"max_alpha_lsb\": {:.6},\n\
    \"max_alpha_msb\": {:.6},\n\
    \"mean_rho_steps_22b\": {:.3},\n\
    \"speedup_22b_lsb_p0\": {:.3},\n\
    \"speedup_22b_lsb_p25\": {:.3},\n\
    \"speedup_22b_msb_p0\": {:.3},\n\
    \"speedup_22b_msb_p25\": {:.3}\n\
  }},\n\
  \"panel1_noise_summaries\": [\n    {}\n  ],\n\
  \"panel1_curves\": [\n    {}\n  ],\n\
  \"panel2_summary\": {{\n\
    \"wall_s\": {:.6},\n\
    \"total_curves\": {},\n\
    \"gl_m\": {},\n\
    \"gl_points\": {},\n\
    \"gl_total\": {},\n\
    \"gl_verified\": {},\n\
    \"gl_rank1_hits\": {},\n\
    \"max_alpha_gl\": {:.6}\n\
  }},\n\
  \"panel2_eps_summaries\": [\n    {}\n  ],\n\
  \"panel2_curves\": [\n    {}\n  ],\n\
  \"panel3_summary\": {{\n\
    \"wall_s\": {:.6},\n\
    \"total_curves\": {},\n\
    \"total_audit_targets\": {},\n\
    \"num_predictors\": 12,\n\
    \"num_bits\": 3,\n\
    \"num_cells\": 36,\n\
    \"min_auc\": {:.6},\n\
    \"max_auc\": {:.6},\n\
    \"max_abs_bias\": {:.6},\n\
    \"max_abs_z_acc\": {:.4},\n\
    \"max_abs_z_phi\": {:.4},\n\
    \"max_mi_bc_bits\": {:.7},\n\
    \"bonferroni_z_crit_005\": 3.197,\n\
    \"best_lsb_predictor\": \"{}\",\n\
    \"best_msb_predictor\": \"{}\",\n\
    \"best_gl_predictor\": \"{}\",\n\
    \"plugin_total\": {},\n\
    \"cold_plugin_lsb_recovered\": {},\n\
    \"cold_plugin_msb_recovered\": {},\n\
    \"cold_plugin_gl_recovered\": {},\n\
    \"ctrl_eps20_lsb_recovered\": {},\n\
    \"ctrl_eps20_msb_recovered\": {},\n\
    \"ctrl_eps20_gl_recovered\": {},\n\
    \"plugin_rho_recovered\": {},\n\
    \"plugin_rho_restarts\": {},\n\
    \"ols_plugin_rho\": {}\n\
  }},\n\
  \"panel3_matrix\": [\n    {}\n  ]\n\
}}\n",
        total_wall_s,
        p1_wall_s,
        n_p1,
        lsb_total,
        lsb_verified,
        msb_total,
        msb_verified,
        rho_total,
        rho_verified,
        rho_restarts,
        fmt_ols_json(&ols_rho_p1),
        max_alpha_lsb,
        max_alpha_msb,
        mean_rho_22b,
        speedup_22b_lsb_p0,
        speedup_22b_lsb_p25,
        speedup_22b_msb_p0,
        speedup_22b_msb_p25,
        p1_noise_summaries.join(",\n    "),
        p1_curve_rows.join(",\n    "),
        p2_wall_s,
        n_p1,
        p2_gl_m,
        1u64 << p2_gl_m,
        gl_total,
        gl_verified,
        gl_rank1_hits,
        max_alpha_gl,
        p2_eps_summaries.join(",\n    "),
        gl_curve_rows.join(",\n    "),
        p3_wall_s,
        p3_curves.len(),
        total_audit_targets,
        min_auc,
        max_auc,
        max_abs_bias,
        max_abs_z_acc,
        max_abs_z_phi,
        max_mi_bc,
        PREDICTOR_NAMES[best_pred_for_bit[0]],
        PREDICTOR_NAMES[best_pred_for_bit[1]],
        PREDICTOR_NAMES[best_pred_for_bit[2]],
        plugin_total,
        cold_lsb_rec,
        cold_msb_rec,
        cold_gl_rec,
        ctrl_lsb_rec,
        ctrl_msb_rec,
        ctrl_gl_rec,
        plug_rho_rec,
        plug_rho_restarts,
        fmt_ols_json(&ols_plug_rho),
        matrix_rows.join(",\n    "),
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create output directory");
    }
    fs::write(&out_path, json).expect("write results.json");

    eprintln!(
        "Wave 80B complete in {:.3}s | P1: LSB {}/{} (max_a={:.4}, 22b_p25={:.1}x), MSB {}/{} (max_a={:.4}, 22b_p25={:.1}x), Rho {}/{} (a={:.4}) | P2: GL {}/{} (rank1 {}/{}, max_a={:.4}) | P3: 36 cells AUC=[{:.4},{:.4}] max|Z_phi|={:.3} maxMI_bc={:.6}, plug-in cold {}/{}/{}/{} vs eps20 {}/{}/{}/{}",
        total_wall_s,
        lsb_verified, lsb_total, max_alpha_lsb, speedup_22b_lsb_p25,
        msb_verified, msb_total, max_alpha_msb, speedup_22b_msb_p25,
        rho_verified, rho_total, ols_rho_p1.slope,
        gl_verified, gl_total, gl_rank1_hits, gl_total, max_alpha_gl,
        min_auc, max_auc, max_abs_z_phi, max_mi_bc,
        cold_lsb_rec, cold_msb_rec, cold_gl_rec, plugin_total,
        ctrl_lsb_rec, ctrl_msb_rec, ctrl_gl_rec, plugin_total,
    );
}
