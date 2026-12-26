#![forbid(unsafe_code)]

use prime_rq_infra_vs_ec::ec::{
    compute_mi_bc_bits, probe_ec_smooth_x_ic, probe_panel3_curve, sample_cold_curve,
    solve_ec_pollard_rho_w16_neg_batch4, FieldCounters, RhoPartition,
};
use prime_rq_infra_vs_ec::infra::{
    compose_reduce, disc_of, is_reduced, lag1_autocorrelation, sample_disc_prime_3mod4,
    solve_infra_bsgs, solve_infra_ic, walk_pell_cycle, InfraExp, SplitMix64,
};
use prime_rq_infra_vs_ec::{ols_fit, OlsFit};
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

struct SeedsConfig {
    study_id: String,
    panel1_disc_gen: u64,
    panel1_pair_gen: u64,
    panel2_disc_gen: u64,
    panel2_target_gen: u64,
    panel2_ic_walk: u64,
    panel3_curve_gen: u64,
    panel3_metric_samples: u64,
    panel4_ec_targets: u64,
    panel4_rho_walks: u64,
    panel4_smooth_ic_probe: u64,
    panel1_disc_bits: Vec<u32>,
    pairs_per_disc: usize,
    max_rho_steps: usize,
    max_reduce_steps: usize,
    panel2_disc_bits: Vec<u32>,
    ic_extra_relations: usize,
    ic_walk_len: usize,
    ic_max_trials: usize,
    bsgs_max_steps: usize,
    panel3_curve_bits: Vec<u32>,
    consec_pairs: usize,
    add_pairs: usize,
    mi_bins: usize,
    rho_seeds_per_curve: usize,
    cfrac_depth: usize,
    smooth_ic_bound: u64,
    smooth_ic_extra: usize,
}

fn extract_u64(text: &str, key: &str) -> u64 {
    let pat = format!("\"{key}\"");
    let pos = text
        .find(&pat)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &text[pos + pat.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end].parse::<u64>().expect("parse u64")
}

fn extract_str(text: &str, key: &str) -> String {
    let pat = format!("\"{key}\"");
    let pos = text
        .find(&pat)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &text[pos + pat.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    assert!(after.starts_with('"'));
    let inner = &after[1..];
    let end = inner.find('"').expect("closing quote");
    inner[..end].to_string()
}

fn extract_u32_array(text: &str, key: &str) -> Vec<u32> {
    let pat = format!("\"{key}\"");
    let pos = text
        .find(&pat)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &text[pos + pat.len()..];
    let lb = rest.find('[').expect("missing [");
    let rb = rest.find(']').expect("missing ]");
    rest[lb + 1..rb]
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
        study_id: extract_str(&text, "study_id"),
        panel1_disc_gen: extract_u64(&text, "panel1_disc_gen"),
        panel1_pair_gen: extract_u64(&text, "panel1_pair_gen"),
        panel2_disc_gen: extract_u64(&text, "panel2_disc_gen"),
        panel2_target_gen: extract_u64(&text, "panel2_target_gen"),
        panel2_ic_walk: extract_u64(&text, "panel2_ic_walk"),
        panel3_curve_gen: extract_u64(&text, "panel3_curve_gen"),
        panel3_metric_samples: extract_u64(&text, "panel3_metric_samples"),
        panel4_ec_targets: extract_u64(&text, "panel4_ec_targets"),
        panel4_rho_walks: extract_u64(&text, "panel4_rho_walks"),
        panel4_smooth_ic_probe: extract_u64(&text, "panel4_smooth_ic_probe"),
        panel1_disc_bits: extract_u32_array(&text, "panel1_disc_bits"),
        pairs_per_disc: extract_u64(&text, "pairs_per_disc") as usize,
        max_rho_steps: extract_u64(&text, "max_rho_steps") as usize,
        max_reduce_steps: extract_u64(&text, "max_reduce_steps") as usize,
        panel2_disc_bits: extract_u32_array(&text, "panel2_disc_bits"),
        ic_extra_relations: extract_u64(&text, "ic_extra_relations") as usize,
        ic_walk_len: extract_u64(&text, "ic_walk_len") as usize,
        ic_max_trials: extract_u64(&text, "ic_max_trials") as usize,
        bsgs_max_steps: extract_u64(&text, "bsgs_max_steps") as usize,
        panel3_curve_bits: extract_u32_array(&text, "panel3_curve_bits"),
        consec_pairs: extract_u64(&text, "consecutive_pairs_per_curve") as usize,
        add_pairs: extract_u64(&text, "addition_pairs_per_curve") as usize,
        mi_bins: extract_u64(&text, "mi_bins") as usize,
        rho_seeds_per_curve: extract_u64(&text, "rho_seeds_per_curve") as usize,
        cfrac_depth: extract_u64(&text, "cfrac_depth") as usize,
        smooth_ic_bound: extract_u64(&text, "smooth_ic_bound"),
        smooth_ic_extra: extract_u64(&text, "smooth_ic_extra_relations") as usize,
    }
}

fn fmt_ols(o: &OlsFit) -> String {
    format!(
        "{{\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"se_slope\":{:.6},\"ci95_lo\":{:.6},\"ci95_hi\":{:.6},\"n\":{}}}",
        o.slope, o.intercept, o.r2, o.se_slope, o.ci95_lo, o.ci95_hi, o.n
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

    let cfg = load_seeds(&seeds_path);
    let wall_start = Instant::now();

    // =========================================================================
    // PANEL 1: Positive Control A — Exact Shanks Infrastructure & Pell Units
    // =========================================================================
    let mut rng_p1_d = SplitMix64::new(cfg.panel1_disc_gen);
    let mut rng_p1_p = SplitMix64::new(cfg.panel1_pair_gen);
    let mut used_p1 = Vec::new();

    let mut p1_rows_json = Vec::new();
    let mut p1_pell_ok = 0usize;
    let mut p1_reg_ok = 0usize;
    let mut p1_pairs_total = 0usize;
    let mut p1_pairs_cycle_ok = 0usize;
    let mut p1_pairs_add_ok = 0usize;
    let mut p1_pairs_drift_ok = 0usize;
    let mut p1_pairs_norm_mult_ok = 0usize;
    let mut p1_max_reg_err = 0.0f64;
    let mut p1_max_add_err = 0.0f64;
    let mut p1_max_drift_over_ln_d = 0.0f64;
    let mut p1_min_r1 = 1.0f64;
    let mut p1_all_mono = true;
    let mut p1_all_compressed = true;
    let mut p1_norm_ratios = Vec::new();

    for &dbits in &cfg.panel1_disc_bits {
        let (d_rad, delta) = sample_disc_prime_3mod4(&mut rng_p1_d, dbits, &mut used_p1);
        let cyc = walk_pell_cycle(d_rad, cfg.max_rho_steps);
        let s = prime_rq_infra_vs_ec::infra::isqrt_u64(delta as u64) as i64;
        let sqrt_d = (delta as f64).sqrt();
        let ln_d = (delta as f64).ln();

        if cyc.pell_verified {
            p1_pell_ok += 1;
        }
        if cyc.r_abs_err < 1e-8 {
            p1_reg_ok += 1;
        }
        p1_max_reg_err = p1_max_reg_err.max(cyc.r_abs_err);
        p1_min_r1 = p1_min_r1.min(cyc.lag1_autocorr);
        if !cyc.all_steps_strictly_monotone {
            p1_all_mono = false;
        }
        if !cyc.all_reduced_norm_compressed {
            p1_all_compressed = false;
        }
        p1_norm_ratios.push(cyc.mean_norm_bit_ratio);

        let mut pair_add_ok = 0usize;
        let mut pair_max_err = 0.0f64;
        let mut pair_max_drift = 0.0f64;
        for _ in 0..cfg.pairs_per_disc {
            let idx1 = rng_p1_p.gen_range(cyc.forms.len() as u64) as usize;
            let idx2 = rng_p1_p.gen_range(cyc.forms.len() as u64) as usize;
            let (f1, d1) = cyc.forms[idx1];
            let (f2, d2) = cyc.forms[idx2];
            let (prod, dd, _, g) =
                compose_reduce(&f1, &f2, delta, s, sqrt_d, cfg.max_reduce_steps);
            p1_pairs_total += 1;
            // Verify unreduced ideal norm multiplicativity a3 * g^2 == a1 * a2
            let (raw_prod, raw_g) = prime_rq_infra_vs_ec::infra::compose_forms(&f1, &f2, delta, s);
            if (raw_prod.a as i128) * (raw_g as i128) * (raw_g as i128)
                == (f1.a as i128) * (f2.a as i128)
                && g == raw_g
            {
                p1_pairs_norm_mult_ok += 1;
            }
            assert!(is_reduced(&prod, s) && disc_of(&prod) == delta as i128);
            if let Some((_, true_d)) = cyc.forms.iter().find(|(f, _)| *f == prod) {
                p1_pairs_cycle_ok += 1;
                let pred = (d1 + d2 + dd).rem_euclid(cyc.r_cycle);
                let mut err = (true_d - pred).abs();
                if err > cyc.r_cycle * 0.5 {
                    err = (cyc.r_cycle - err).abs();
                }
                pair_max_err = pair_max_err.max(err);
                p1_max_add_err = p1_max_add_err.max(err);
                if err < 1e-8 {
                    pair_add_ok += 1;
                    p1_pairs_add_ok += 1;
                }
                let drift = dd.abs();
                pair_max_drift = pair_max_drift.max(drift);
                p1_max_drift_over_ln_d = p1_max_drift_over_ln_d.max(drift / ln_d);
                if drift <= ln_d {
                    p1_pairs_drift_ok += 1;
                }
            }
        }

        p1_rows_json.push(format!(
            "{{\"bits\":{},\"d\":{},\"delta\":{},\"cycle_len\":{},\"r_cycle\":{:.10},\"r_pell\":{:.10},\"r_abs_err\":{:.3e},\"pell_verified\":{},\"x_bits\":{},\"y_bits\":{},\"lag1_r1\":{:.6},\"mean_norm_bit_ratio\":{:.6},\"pairs_ok\":{},\"pair_max_err\":{:.3e},\"pair_max_drift\":{:.6},\"ln_delta\":{:.6}}}",
            dbits, d_rad, delta, cyc.cycle_len, cyc.r_cycle, cyc.r_pell, cyc.r_abs_err,
            cyc.pell_verified, cyc.x_bits, cyc.y_bits, cyc.lag1_autocorr,
            cyc.mean_norm_bit_ratio, pair_add_ok, pair_max_err, pair_max_drift, ln_d
        ));
    }
    let p1_mean_norm_ratio =
        p1_norm_ratios.iter().sum::<f64>() / (p1_norm_ratios.len() as f64);

    // =========================================================================
    // PANEL 2: Positive Control B — Live L_D[1/2] Infrastructure IC vs Shanks BSGS
    // =========================================================================
    let mut rng_p2_d = SplitMix64::new(cfg.panel2_disc_gen);
    let mut rng_p2_t = SplitMix64::new(cfg.panel2_target_gen);
    let mut rng_p2_ic = SplitMix64::new(cfg.panel2_ic_walk);
    let mut used_p2 = Vec::new();

    let mut p2_rows_json = Vec::new();
    let mut p2_log_r = Vec::new();
    let mut p2_log_ic_ops = Vec::new();
    let mut p2_log_bsgs_ops = Vec::new();
    let mut p2_log_ic_ms = Vec::new();
    let mut p2_log_bsgs_ms = Vec::new();
    let mut p2_ic_verified = 0usize;
    let mut p2_bsgs_verified = 0usize;
    let mut p2_top4_ic_ops = Vec::new();
    let mut p2_top4_bsgs_ops = Vec::new();
    let mut p2_top4_ic_ms = Vec::new();
    let mut p2_top4_bsgs_ms = Vec::new();

    for (idx, &dbits) in cfg.panel2_disc_bits.iter().enumerate() {
        let (d_rad, delta) = sample_disc_prime_3mod4(&mut rng_p2_d, dbits, &mut used_p2);
        // Generate deterministic secret target distance at scale ~ 0.3..0.8 * sqrt(Delta)
        // (and reduce mod R_D implicitly by walking via giant-step jump)
        let sqrt_d = (delta as f64).sqrt();
        let frac = 0.25 + 0.55 * ((rng_p2_t.next_u64() as f64) / (u64::MAX as f64));
        let raw_target_d = (frac * sqrt_d).max(40.0);
        let exp = InfraExp::new(delta, raw_target_d * 2.0 + 100.0, cfg.max_reduce_steps);
        let (target_form, _, _, _) = exp.jump_near(raw_target_d, None);

        let ic = solve_infra_ic(
            d_rad,
            target_form,
            cfg.ic_extra_relations,
            cfg.ic_walk_len,
            cfg.ic_max_trials,
            cfg.max_reduce_steps,
            &mut rng_p2_ic,
        );
        let bsgs = solve_infra_bsgs(d_rad, target_form, cfg.bsgs_max_steps, cfg.max_reduce_steps);

        if ic.regulator_verified && ic.target_verified {
            p2_ic_verified += 1;
        }
        if bsgs.target_verified {
            p2_bsgs_verified += 1;
        }

        let r_true = ic.recovered_regulator;
        let ops_speedup = (bsgs.ideal_ops as f64) / (ic.ideal_ops.max(1) as f64);
        let wall_speedup = bsgs.wall_ms / ic.wall_ms.max(1e-6);

        p2_log_r.push(r_true.log2());
        p2_log_ic_ops.push((ic.ideal_ops.max(1) as f64).log2());
        p2_log_bsgs_ops.push((bsgs.ideal_ops.max(1) as f64).log2());
        p2_log_ic_ms.push(ic.wall_ms.max(1e-4).log2());
        p2_log_bsgs_ms.push(bsgs.wall_ms.max(1e-4).log2());

        if idx >= cfg.panel2_disc_bits.len().saturating_sub(4) {
            p2_top4_ic_ops.push(ic.ideal_ops as f64);
            p2_top4_bsgs_ops.push(bsgs.ideal_ops as f64);
            p2_top4_ic_ms.push(ic.wall_ms);
            p2_top4_bsgs_ms.push(bsgs.wall_ms);
        }

        p2_rows_json.push(format!(
            "{{\"bits\":{},\"d\":{},\"delta\":{},\"r_delta\":{:.6},\"log2_r\":{:.6},\"fb_bound\":{},\"fb_size\":{},\"ic_relations\":{},\"ic_ideal_ops\":{},\"ic_la_ops\":{},\"ic_wall_ms\":{:.4},\"ic_verified\":{},\"bsgs_baby\":{},\"bsgs_giant\":{},\"bsgs_ideal_ops\":{},\"bsgs_wall_ms\":{:.4},\"bsgs_verified\":{},\"ops_speedup\":{:.4},\"wall_speedup\":{:.4}}}",
            dbits, d_rad, delta, r_true, r_true.log2(), ic.fb_bound, ic.fb_size,
            ic.relations_collected, ic.ideal_ops, ic.la_ops, ic.wall_ms,
            ic.regulator_verified && ic.target_verified, bsgs.baby_steps, bsgs.giant_steps,
            bsgs.ideal_ops, bsgs.wall_ms, bsgs.target_verified, ops_speedup, wall_speedup
        ));
    }

    let p2_ic_ops_ols = ols_fit(&p2_log_r, &p2_log_ic_ops);
    let p2_bsgs_ops_ols = ols_fit(&p2_log_r, &p2_log_bsgs_ops);
    let p2_ic_wall_ols = ols_fit(&p2_log_r, &p2_log_ic_ms);
    let p2_bsgs_wall_ols = ols_fit(&p2_log_r, &p2_log_bsgs_ms);
    let p2_top4_ops_speedup = (p2_top4_bsgs_ops.iter().sum::<f64>())
        / (p2_top4_ic_ops.iter().sum::<f64>().max(1.0));
    let p2_top4_wall_speedup =
        (p2_top4_bsgs_ms.iter().sum::<f64>()) / (p2_top4_ic_ms.iter().sum::<f64>().max(1e-9));

    // =========================================================================
    // PANEL 3: Core Cold Prime-Field E(F_p) Metric & Norm-Factorization Obstruction
    // =========================================================================
    let mut rng_p3_c = SplitMix64::new(cfg.panel3_curve_gen);
    let mut rng_p3_m = SplitMix64::new(cfg.panel3_metric_samples);
    let mut used_p3_p = Vec::new();
    let mut curves = Vec::new();
    for &cbits in &cfg.panel3_curve_bits {
        curves.push(sample_cold_curve(&mut rng_p3_c, cbits, &mut used_p3_p));
    }

    let mut p3_rows_json = Vec::new();
    let mut pooled_consec: Vec<(f64, f64)> = Vec::new();
    let mut pooled_steps: Vec<f64> = Vec::new();
    let mut pooled_xs_a: Vec<f64> = Vec::new();
    let mut pooled_xs_b: Vec<f64> = Vec::new();
    let mut pooled_inc = 0u64;
    let mut p3_total_exact_int_mult = 0u64;
    let mut p3_total_mod_p_mult = 0u64;
    let mut p3_total_smooth_rel = 0u64;
    let mut p3_total_half_bit_hits = 0u64;
    let mut p3_sum_log_ratio = 0.0f64;
    let mut p3_max_curve_abs_z = 0.0f64;

    for curve in &curves {
        let st = probe_panel3_curve(
            curve,
            cfg.consec_pairs,
            cfg.add_pairs,
            cfg.mi_bins,
            &mut rng_p3_m,
        );
        p3_max_curve_abs_z = p3_max_curve_abs_z.max(st.step_z.abs());
        p3_total_exact_int_mult += st.exact_int_mult_hits;
        p3_total_mod_p_mult += st.mod_p_mult_hits;
        p3_total_smooth_rel += st.smooth_rel_hits;
        p3_total_half_bit_hits += st.half_bit_norm_hits;
        p3_sum_log_ratio += st.mean_log_x_over_log_p;

        for &(u1, u2) in &st.raw_consec_x {
            pooled_consec.push((u1, u2));
            pooled_steps.push((u2 - u1).abs());
            pooled_xs_a.push(u1);
            pooled_xs_b.push(u2);
            if u2 > u1 {
                pooled_inc += 1;
            }
        }

        p3_rows_json.push(format!(
            "{{\"bits\":{},\"p\":{},\"order\":{},\"step_mean\":{:.6},\"step_var\":{:.6},\"step_z\":{:.4},\"lag1_r1\":{:.6},\"ordering_auc\":{:.6},\"mi_bc_bits\":{:.6},\"exact_int_mult_hits\":{},\"mod_p_mult_hits\":{},\"smooth_rel_hits\":{},\"half_bit_norm_hits\":{},\"mean_log_x_over_log_p\":{:.6}}}",
            st.bits, st.p, st.order, st.step_mean, st.step_var, st.step_z, st.lag1_r1,
            st.ordering_auc, st.mi_bc_bits, st.exact_int_mult_hits, st.mod_p_mult_hits,
            st.smooth_rel_hits, st.half_bit_norm_hits, st.mean_log_x_over_log_p
        ));
    }

    let n_pooled = pooled_steps.len() as f64;
    let p3_pooled_mean = pooled_steps.iter().sum::<f64>() / n_pooled;
    let p3_pooled_var = pooled_steps
        .iter()
        .map(|&v| (v - p3_pooled_mean) * (v - p3_pooled_mean))
        .sum::<f64>()
        / n_pooled;
    let tri_sd = (1.0f64 / 18.0f64).sqrt();
    let p3_pooled_z = (p3_pooled_mean - 1.0 / 3.0) / (tri_sd / n_pooled.sqrt());
    // Pooled Pearson correlation between x(P) and x(P+G)
    let p3_pooled_r1 = {
        let ma = pooled_xs_a.iter().sum::<f64>() / n_pooled;
        let mb = pooled_xs_b.iter().sum::<f64>() / n_pooled;
        let mut num = 0.0;
        let mut va = 0.0;
        let mut vb = 0.0;
        for i in 0..pooled_xs_a.len() {
            let da = pooled_xs_a[i] - ma;
            let db = pooled_xs_b[i] - mb;
            num += da * db;
            va += da * da;
            vb += db * db;
        }
        num / (va * vb).sqrt()
    };
    let p3_pooled_auc = (pooled_inc as f64) / n_pooled;
    let p3_pooled_mi_bc = compute_mi_bc_bits(&pooled_consec, cfg.mi_bins);
    let p3_mean_log_ratio = p3_sum_log_ratio / (curves.len() as f64);
    let _ = lag1_autocorrelation(&[0.0, 1.0, 2.0]);

    // =========================================================================
    // PANEL 4: End-to-End Live Benchmarks (Cold EC Rho, CF-Rho, Smooth-x IC)
    // =========================================================================
    let mut rng_p4_t = SplitMix64::new(cfg.panel4_ec_targets);
    let mut rng_p4_w = SplitMix64::new(cfg.panel4_rho_walks);
    let mut rng_p4_s = SplitMix64::new(cfg.panel4_smooth_ic_probe);

    let mut p4_rows_json = Vec::new();
    let mut p4_log_n = Vec::new();
    let mut p4_log_rho_ops30 = Vec::new();
    let mut p4_log_cf_ops30 = Vec::new();
    let mut p4_log_rho_ms = Vec::new();
    let mut p4_log_cf_ms = Vec::new();

    let mut p4_rho_verified = 0usize;
    let mut p4_cf_verified = 0usize;
    let mut p4_total_targets = 0usize;
    let mut p4_max_rho_ram = 0usize;
    let mut p4_total_rho_ms = 0.0f64;
    let mut p4_total_cf_ms = 0.0f64;
    let mut p4_total_cf_divs = 0u64;
    let mut p4_total_rho_finv = 0u64;
    let mut p4_total_cf_finv = 0u64;
    let mut p4_total_rho_steps = 0u64;
    let mut p4_total_cf_steps = 0u64;
    let mut p4_smooth_ic_recovered = 0usize;
    let mut p4_smooth_ic_extra_checked = 0usize;
    let mut p4_smooth_ic_extra_consistent = 0usize;

    for curve in &curves {
        let mut fc = FieldCounters::default();
        let mut rho_ops_curve = 0.0f64;
        let mut cf_ops_curve = 0.0f64;
        let mut rho_ms_curve = 0.0f64;
        let mut cf_ms_curve = 0.0f64;
        let mut rho_steps_curve = 0u64;
        let mut cf_steps_curve = 0u64;
        let mut cf_divs_curve = 0u64;
        let mut primary_q = curve.gen;

        let mut targets = Vec::with_capacity(cfg.rho_seeds_per_curve);
        let mut wseeds = Vec::with_capacity(cfg.rho_seeds_per_curve);
        for seed_idx in 0..cfg.rho_seeds_per_curve {
            let k_secret = 2 + rng_p4_t.gen_range(curve.order - 3);
            let target_q = curve.scalar_mul(k_secret, curve.gen, &mut fc);
            if seed_idx == 0 {
                primary_q = target_q;
            }
            let wseed = rng_p4_w.next_u64();
            targets.push((k_secret, target_q));
            wseeds.push(wseed);
        }

        let res_std = solve_ec_pollard_rho_w16_neg_batch4(
            curve,
            &targets,
            RhoPartition::Bitwise,
            &wseeds,
        );
        let res_cf = solve_ec_pollard_rho_w16_neg_batch4(
            curve,
            &targets,
            RhoPartition::Cfrac {
                depth: cfg.cfrac_depth,
            },
            &wseeds,
        );

        for (r_std, r_cf) in res_std.iter().zip(res_cf.iter()) {
            p4_total_targets += 1;
            if r_std.verified {
                p4_rho_verified += 1;
            }
            if r_cf.verified {
                p4_cf_verified += 1;
            }
            p4_max_rho_ram = p4_max_rho_ram.max(r_std.peak_bytes);
            rho_ops_curve += r_std.ops30 as f64;
            cf_ops_curve += r_cf.ops30 as f64;
            rho_ms_curve += r_std.wall_ms;
            cf_ms_curve += r_cf.wall_ms;
            rho_steps_curve += r_std.group_steps;
            cf_steps_curve += r_cf.group_steps;
            cf_divs_curve += r_cf.cfrac_divs;
            p4_total_rho_finv += r_std.finv;
            p4_total_cf_finv += r_cf.finv;
        }

        let sc = cfg.rho_seeds_per_curve as f64;
        let mean_rho_ops = rho_ops_curve / sc;
        let mean_cf_ops = cf_ops_curve / sc;
        let mean_rho_ms = rho_ms_curve / sc;
        let mean_cf_ms = cf_ms_curve / sc;

        p4_total_rho_ms += rho_ms_curve;
        p4_total_cf_ms += cf_ms_curve;
        p4_total_cf_divs += cf_divs_curve;
        p4_total_rho_steps += rho_steps_curve;
        p4_total_cf_steps += cf_steps_curve;

        p4_log_n.push((curve.order as f64).log2());
        p4_log_rho_ops30.push(mean_rho_ops.log2());
        p4_log_cf_ops30.push(mean_cf_ops.log2());
        p4_log_rho_ms.push(mean_rho_ms.max(1e-5).log2());
        p4_log_cf_ms.push(mean_cf_ms.max(1e-5).log2());

        let sm = probe_ec_smooth_x_ic(
            curve,
            primary_q,
            cfg.smooth_ic_bound,
            cfg.smooth_ic_extra,
            &mut rng_p4_s,
        );
        if sm.recovered {
            p4_smooth_ic_recovered += 1;
        }
        p4_smooth_ic_extra_checked += sm.extra_rows_checked;
        p4_smooth_ic_extra_consistent += sm.extra_rows_consistent;

        p4_rows_json.push(format!(
            "{{\"bits\":{},\"p\":{},\"order\":{},\"rho_mean_ops30\":{:.2},\"rho_mean_ms\":{:.4},\"rho_total_steps\":{},\"cf_mean_ops30\":{:.2},\"cf_mean_ms\":{:.4},\"cf_total_steps\":{},\"cf_total_divs\":{},\"cf_over_rho_wall\":{:.4},\"smooth_ic_rank\":{},\"smooth_ic_extra_consistent\":{},\"smooth_ic_recovered\":{}}}",
            curve.bits, curve.p, curve.order, mean_rho_ops, mean_rho_ms, rho_steps_curve,
            mean_cf_ops, mean_cf_ms, cf_steps_curve, cf_divs_curve,
            cf_ms_curve / rho_ms_curve.max(1e-6), sm.linear_rank, sm.extra_rows_consistent,
            sm.recovered
        ));
    }

    let p4_rho_ops30_ols = ols_fit(&p4_log_n, &p4_log_rho_ops30);
    let p4_cf_ops30_ols = ols_fit(&p4_log_n, &p4_log_cf_ops30);
    let p4_rho_wall_ols = ols_fit(&p4_log_n, &p4_log_rho_ms);
    let p4_cf_wall_ols = ols_fit(&p4_log_n, &p4_log_cf_ms);
    let p4_cf_wall_ratio = p4_total_cf_ms / p4_total_rho_ms.max(1e-9);
    let p4_cf_ns_per_step = (p4_total_cf_ms * 1e6) / (p4_total_cf_steps.max(1) as f64);
    let p4_rho_ns_per_step = (p4_total_rho_ms * 1e6) / (p4_total_rho_steps.max(1) as f64);
    let p4_cf_per_step_overhead = p4_cf_ns_per_step / p4_rho_ns_per_step.max(1e-9);
    let p4_cf_div_inv_overhead = ((p4_total_cf_finv + p4_total_cf_divs) as f64 / p4_total_cf_steps.max(1) as f64)
        / (p4_total_rho_finv.max(1) as f64 / p4_total_rho_steps.max(1) as f64);
    let total_wall_s = wall_start.elapsed().as_secs_f64();

    // Emit clean JSON
    let json = format!(
        "{{\n  \"study_id\": \"{}\",\n  \"total_wall_s\": {:.4},\n  \"panel1_summary\": {{\n    \"total_discriminants\": {},\n    \"pell_verified\": {},\n    \"regulator_verified\": {},\n    \"max_regulator_abs_err\": {:.3e},\n    \"total_pairs\": {},\n    \"pairs_cycle_ok\": {},\n    \"pairs_additivity_ok\": {},\n    \"pairs_drift_le_ln_d_ok\": {},\n    \"pairs_norm_mult_ok\": {},\n    \"max_additivity_err\": {:.3e},\n    \"max_drift_over_ln_delta\": {:.6},\n    \"all_steps_monotone\": {},\n    \"all_reduced_norm_compressed\": {},\n    \"min_lag1_autocorr\": {:.6},\n    \"mean_norm_bit_ratio\": {:.6}\n  }},\n  \"panel1_rows\": [\n    {}\n  ],\n  \"panel2_summary\": {{\n    \"total_discriminants\": {},\n    \"ic_verified\": {},\n    \"bsgs_verified\": {},\n    \"ic_ops_ols\": {},\n    \"bsgs_ops_ols\": {},\n    \"ic_wall_ols\": {},\n    \"bsgs_wall_ols\": {},\n    \"top4_ops_speedup\": {:.4},\n    \"top4_wall_speedup\": {:.4}\n  }},\n  \"panel2_rows\": [\n    {}\n  ],\n  \"panel3_summary\": {{\n    \"total_curves\": {},\n    \"total_consec_pairs\": {},\n    \"total_addition_pairs\": {},\n    \"pooled_step_mean\": {:.6},\n    \"pooled_step_var\": {:.6},\n    \"pooled_step_z\": {:.4},\n    \"max_curve_abs_z\": {:.4},\n    \"pooled_lag1_r1\": {:.6},\n    \"pooled_ordering_auc\": {:.6},\n    \"pooled_mi_bc_bits\": {:.6},\n    \"exact_int_mult_hits\": {},\n    \"mod_p_mult_hits\": {},\n    \"smooth_rel_hits\": {},\n    \"half_bit_norm_hits\": {},\n    \"mean_log_x_over_log_p\": {:.6}\n  }},\n  \"panel3_rows\": [\n    {}\n  ],\n  \"panel4_summary\": {{\n    \"total_curves\": {},\n    \"total_rho_targets\": {},\n    \"rho_w16_verified\": {},\n    \"cfrac_rho_w16_verified\": {},\n    \"max_rho_peak_bytes\": {},\n    \"rho_ops30_ols\": {},\n    \"cfrac_rho_ops30_ols\": {},\n    \"rho_wall_ols\": {},\n    \"cfrac_rho_wall_ols\": {},\n    \"total_rho_ms\": {:.4},\n    \"total_cfrac_ms\": {:.4},\n    \"cfrac_over_rho_wall_ratio\": {:.4},\n    \"cfrac_over_rho_per_step_overhead\": {:.4},\n    \"cfrac_over_rho_div_inv_overhead\": {:.4},\n    \"total_cfrac_divs\": {},\n    \"smooth_x_ic_recovered\": {},\n    \"smooth_x_ic_extra_checked\": {},\n    \"smooth_x_ic_extra_consistent\": {}\n  }},\n  \"panel4_rows\": [\n    {}\n  ]\n}}\n",
        cfg.study_id,
        total_wall_s,
        cfg.panel1_disc_bits.len(),
        p1_pell_ok,
        p1_reg_ok,
        p1_max_reg_err,
        p1_pairs_total,
        p1_pairs_cycle_ok,
        p1_pairs_add_ok,
        p1_pairs_drift_ok,
        p1_pairs_norm_mult_ok,
        p1_max_add_err,
        p1_max_drift_over_ln_d,
        p1_all_mono,
        p1_all_compressed,
        p1_min_r1,
        p1_mean_norm_ratio,
        p1_rows_json.join(",\n    "),
        cfg.panel2_disc_bits.len(),
        p2_ic_verified,
        p2_bsgs_verified,
        fmt_ols(&p2_ic_ops_ols),
        fmt_ols(&p2_bsgs_ops_ols),
        fmt_ols(&p2_ic_wall_ols),
        fmt_ols(&p2_bsgs_wall_ols),
        p2_top4_ops_speedup,
        p2_top4_wall_speedup,
        p2_rows_json.join(",\n    "),
        curves.len(),
        pooled_steps.len(),
        curves.len() * cfg.add_pairs,
        p3_pooled_mean,
        p3_pooled_var,
        p3_pooled_z,
        p3_max_curve_abs_z,
        p3_pooled_r1,
        p3_pooled_auc,
        p3_pooled_mi_bc,
        p3_total_exact_int_mult,
        p3_total_mod_p_mult,
        p3_total_smooth_rel,
        p3_total_half_bit_hits,
        p3_mean_log_ratio,
        p3_rows_json.join(",\n    "),
        curves.len(),
        p4_total_targets,
        p4_rho_verified,
        p4_cf_verified,
        p4_max_rho_ram,
        fmt_ols(&p4_rho_ops30_ols),
        fmt_ols(&p4_cf_ops30_ols),
        fmt_ols(&p4_rho_wall_ols),
        fmt_ols(&p4_cf_wall_ols),
        p4_total_rho_ms,
        p4_total_cf_ms,
        p4_cf_wall_ratio,
        p4_cf_per_step_overhead,
        p4_cf_div_inv_overhead,
        p4_total_cf_divs,
        p4_smooth_ic_recovered,
        p4_smooth_ic_extra_checked,
        p4_smooth_ic_extra_consistent,
        p4_rows_json.join(",\n    "),
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create out dir");
    }
    fs::write(&out_path, json).expect("write results.json");

    println!(
        "Wave 85C done in {:.3}s | P1: {}/{} Pell, {}/{} pairs | P2: IC {}/{} slope {:.4} vs BSGS {}/{} slope {:.4} (top4 {:.2}x ops, {:.2}x wall) | P3: mean={:.5} Z={:.2} r1={:.5} AUC={:.5} MI={:.6}b mult={} | P4: rho {}/{} ({:.4}) cf {}/{} ({:.4}, {:.2}x wall, {:.2}x/step, {:.2}x div/inv) smoothIC={}/{}",
        total_wall_s,
        p1_pell_ok, cfg.panel1_disc_bits.len(),
        p1_pairs_add_ok, p1_pairs_total,
        p2_ic_verified, cfg.panel2_disc_bits.len(), p2_ic_ops_ols.slope,
        p2_bsgs_verified, cfg.panel2_disc_bits.len(), p2_bsgs_ops_ols.slope,
        p2_top4_ops_speedup, p2_top4_wall_speedup,
        p3_pooled_mean, p3_pooled_z, p3_pooled_r1, p3_pooled_auc, p3_pooled_mi_bc,
        p3_total_exact_int_mult,
        p4_rho_verified, p4_total_targets, p4_rho_ops30_ols.slope,
        p4_cf_verified, p4_total_targets, p4_cf_ops30_ols.slope,
        p4_cf_wall_ratio, p4_cf_per_step_overhead, p4_cf_div_inv_overhead,
        p4_smooth_ic_recovered, curves.len()
    );
}
