#![forbid(unsafe_code)]

use prime_cgk_rainbow::{
    build_fp_factor_base_table, ols_fit, primitive_root_safe_prime, sample_prime_order_curve,
    sample_safe_prime, solve_fp_online, solve_kuhn_struik_multitarget, BernsteinLangeDpTable,
    Curve, OechslinRainbowFull, OechslinRainbowKStage, OlsFit, OpsCounter, Point, SeedsConfig,
    SmallXLookupTable, SplitMix64,
};
use std::collections::HashSet;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn fmt_ols(o: &OlsFit) -> String {
    format!(
        "{{\"n\":{},\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"se_slope\":{:.6},\"ci95_lo\":{:.6},\"ci95_hi\":{:.6}}}",
        o.n, o.slope, o.intercept, o.r2, o.se_slope, o.ci95_lo, o.ci95_hi
    )
}

fn mean_f64(v: &[f64]) -> f64 {
    if v.is_empty() {
        0.0
    } else {
        v.iter().sum::<f64>() / (v.len() as f64)
    }
}

fn min_f64(v: &[f64]) -> f64 {
    v.iter().copied().fold(f64::INFINITY, f64::min)
}

fn max_f64(v: &[f64]) -> f64 {
    v.iter().copied().fold(f64::NEG_INFINITY, f64::max)
}

#[derive(Clone, Debug)]
struct ArchCell {
    verified: usize,
    total: usize,
    build_steps: u64,
    build_ops30: u64,
    mean_online_steps: f64,
    mean_online_ops30: f64,
    mean_online_us: f64,
    cgk_steps_over_n: f64,
    cgk_ops30_over_n: f64,
    cold_over_sqrt_n: f64,
}

impl ArchCell {
    fn to_json(&self) -> String {
        format!(
            "{{\"verified\":{},\"total\":{},\"build_steps\":{},\"build_ops30\":{},\"mean_online_steps\":{:.4},\"mean_online_ops30\":{:.2},\"mean_online_us\":{:.3},\"cgk_steps_over_n\":{:.6},\"cgk_ops30_over_n\":{:.4},\"cold_over_sqrt_n\":{:.6}}}",
            self.verified,
            self.total,
            self.build_steps,
            self.build_ops30,
            self.mean_online_steps,
            self.mean_online_ops30,
            self.mean_online_us,
            self.cgk_steps_over_n,
            self.cgk_ops30_over_n,
            self.cold_over_sqrt_n
        )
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
            other => {
                eprintln!("Unknown argument: {}", other);
                std::process::exit(2);
            }
        }
        i += 1;
    }
    if seeds_path.is_empty() || out_path.is_empty() {
        eprintln!("Usage: prime_cgk_rainbow --seeds <SEEDS.json> --out <results.json>");
        std::process::exit(2);
    }

    let t_total = Instant::now();
    let seeds_text = fs::read_to_string(&seeds_path).expect("read seeds");
    let cfg = SeedsConfig::from_json(&seeds_text).expect("parse seeds");

    // =========================================================================
    // PANEL 1A: Non-Generic F_p^* Factor-Base Preprocessing (12 Safe Primes)
    // =========================================================================
    let mut rng_p1a_gen = SplitMix64::new(cfg.panel1a_safe_prime_gen);
    let mut rng_p1a_rel = SplitMix64::new(cfg.panel1a_fb_relations);
    let mut rng_p1a_q = SplitMix64::new(cfg.panel1a_cold_targets);
    let mut used_safe_p = HashSet::new();

    let mut p1a_rows_json = Vec::new();
    let mut p1a_log_r = Vec::new();
    let mut p1a_log_cgk_grp = Vec::new();
    let mut p1a_log_cgk_ops = Vec::new();
    let mut p1a_fb_verified = 0usize;
    let mut p1a_total_solves = 0usize;
    let mut p1a_verified_solves = 0usize;
    let mut p1a_24_cgk_grp = Vec::new();
    let mut p1a_32_cgk_grp = Vec::new();
    let mut p1a_32_cgk_p = Vec::new();
    let mut p1a_32_cgk_ops = Vec::new();

    for (idx, &bits) in cfg.panel1a_safe_prime_bits.iter().enumerate() {
        let fb_size = cfg.panel1a_fb_sizes[idx];
        let (p, r) = sample_safe_prime(bits, &mut rng_p1a_gen, &mut used_safe_p);
        let g = primitive_root_safe_prime(p, r);
        let tbl = build_fp_factor_base_table(
            p,
            r,
            g,
            fb_size,
            cfg.panel1a_extra_relations,
            &mut rng_p1a_rel,
        );
        assert!(tbl.all_fb_verified, "Panel 1A factor base verification failed");
        p1a_fb_verified += 1;

        let mut t_grps = Vec::with_capacity(cfg.panel1a_targets_per_prime);
        let mut t_opss = Vec::with_capacity(cfg.panel1a_targets_per_prime);
        let mut wall_uss = Vec::with_capacity(cfg.panel1a_targets_per_prime);
        let mut ver = 0usize;
        for _ in 0..cfg.panel1a_targets_per_prime {
            let k_secret = 2 + rng_p1a_q.next_range(p - 3);
            let offset = rng_p1a_q.next_range(p - 1);
            let s = solve_fp_online(&tbl, k_secret, offset);
            assert!(s.verified && s.k_rec == k_secret, "Panel 1A online verify failed");
            ver += 1;
            t_grps.push(s.t_grp as f64);
            t_opss.push(s.t_ops as f64);
            wall_uss.push(s.wall_us);
        }
        p1a_total_solves += cfg.panel1a_targets_per_prime;
        p1a_verified_solves += ver;

        let mean_t_grp = mean_f64(&t_grps);
        let mean_t_ops = mean_f64(&t_opss);
        let mean_us = mean_f64(&wall_uss);
        let s_f = fb_size as f64;
        let cgk_grp_r = s_f * mean_t_grp * mean_t_grp / (r as f64);
        let cgk_grp_p = s_f * mean_t_grp * mean_t_grp / (p as f64);
        let cgk_ops_r = s_f * mean_t_ops * mean_t_ops / (r as f64);

        p1a_log_r.push((r as f64).log2());
        p1a_log_cgk_grp.push(cgk_grp_r.log2());
        p1a_log_cgk_ops.push(cgk_ops_r.log2());
        if bits == 24 {
            p1a_24_cgk_grp.push(cgk_grp_r);
        }
        if bits == 32 {
            p1a_32_cgk_grp.push(cgk_grp_r);
            p1a_32_cgk_p.push(cgk_grp_p);
            p1a_32_cgk_ops.push(cgk_ops_r);
        }

        p1a_rows_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"r\":{},\"g\":{},\"s_fb\":{},\"all_fb_verified\":{},\"build_relations\":{},\"build_candidates\":{},\"build_ops\":{},\"build_wall_ms\":{:.4},\"targets_solved\":{},\"targets_verified\":{},\"mean_t_grp\":{:.4},\"mean_t_ops\":{:.2},\"mean_wall_us\":{:.3},\"cgk_grp_over_r\":{:.8},\"cgk_grp_over_p\":{:.8},\"cgk_ops_over_r\":{:.6}}}",
            idx,
            bits,
            p,
            r,
            g,
            fb_size,
            tbl.all_fb_verified,
            tbl.build_relations,
            tbl.build_candidates,
            tbl.build_ops,
            tbl.build_wall_ms,
            cfg.panel1a_targets_per_prime,
            ver,
            mean_t_grp,
            mean_t_ops,
            mean_us,
            cgk_grp_r,
            cgk_grp_p,
            cgk_ops_r
        ));
    }

    let p1a_ols_grp = ols_fit(&p1a_log_r, &p1a_log_cgk_grp);
    let p1a_ols_ops = ols_fit(&p1a_log_r, &p1a_log_cgk_ops);

    // =========================================================================
    // PANEL 1B & PANEL 2: 16 Prime-Order E(F_p) Curves (14..20b), S in {4..256}
    // =========================================================================
    let mut rng_curve = SplitMix64::new(cfg.panel1b_curve_gen);
    let mut rng_dp = SplitMix64::new(cfg.panel1b_dp_table);
    let mut rng_q = SplitMix64::new(cfg.panel1b_cold_targets);
    let mut rng_rb = SplitMix64::new(cfg.panel2_rainbow_table);
    let mut rng_sx = SplitMix64::new(cfg.panel2_small_x_probes);
    let mut used_p = HashSet::new();

    let mut curves: Vec<(u32, Curve)> = Vec::with_capacity(cfg.panel1b_curve_bits.len());
    for &bits in &cfg.panel1b_curve_bits {
        let c = sample_prime_order_curve(bits, &mut rng_curve, &mut used_p);
        curves.push((bits, c));
    }

    let max_s = *cfg.panel1b_s_grid.iter().max().unwrap();

    let mut p2_rows_json = Vec::new();
    let mut p1b_log_s = Vec::new();
    let mut p1b_log_t_over_sqrtn = Vec::new();
    let mut p1b_log_n = Vec::new();
    let mut p1b_log_cgk = Vec::new();
    let mut p1b_cgk_vals = Vec::new();
    let mut p1b_cold_vals = Vec::new();
    let mut p1b_s4_t_norm = Vec::new();
    let mut p1b_s256_t_norm = Vec::new();
    let mut p1b_rho1_t_norm = Vec::new();

    let mut p2_cgk_bl = Vec::new();
    let mut p2_cgk_rk4 = Vec::new();
    let mut p2_cgk_rfull = Vec::new();
    let mut p2_cgk_sx = Vec::new();

    let mut p2_log_n_all = Vec::new();
    let mut p2_log_cgk_rk4 = Vec::new();
    let mut p2_log_cgk_rfull = Vec::new();
    let mut p2_log_cgk_sx = Vec::new();

    let mut p2_20b_cgk_bl = Vec::new();
    let mut p2_20b_cgk_rk4 = Vec::new();
    let mut p2_20b_cgk_rfull = Vec::new();
    let mut p2_20b_cgk_sx = Vec::new();
    let mut p2_20b_ops_bl = Vec::new();
    let mut p2_20b_ops_rk4 = Vec::new();
    let mut p2_20b_ops_rfull = Vec::new();
    let mut p2_20b_ops_sx = Vec::new();

    let mut bl_beats_rk4_curves = 0usize;
    let mut bl_beats_rfull_curves = 0usize;
    let mut bl_beats_sx_curves = 0usize;
    let mut rk4_beats_sx_18_20_curves = 0usize;
    let mut rk4_beats_rfull_18_20_curves = 0usize;
    let mut curves_18_20_count = 0usize;
    let mut p2_total_solves = 0usize;
    let mut p2_verified_solves = 0usize;

    for (c_idx, &(bits, curve)) in curves.iter().enumerate() {
        let n_f = curve.order as f64;
        let sqrt_n = n_f.sqrt();

        // Single-target S=1 Pollard rho reference on this curve (16 cold targets)
        let mut dummy_ctr = OpsCounter::default();
        let mut rho1_steps = Vec::new();
        for _ in 0..16 {
            let k = 2 + rng_q.next_range(curve.order - 3);
            let q = curve.scalar_mul(curve.g, k, &mut dummy_ctr);
            let ks = solve_kuhn_struik_multitarget(curve, &[q], cfg.panel1b_walk_width, &mut rng_dp);
            assert_eq!(ks.verified_count, 1);
            rho1_steps.push(ks.total_steps as f64);
        }
        let mean_rho1_steps = mean_f64(&rho1_steps);
        p1b_rho1_t_norm.push(mean_rho1_steps / sqrt_n);

        // Pre-scan curve once for exact small-x table
        let (sorted_small_x, sx_scan_steps, sx_scan_ops30, sx_scan_ms) =
            SmallXLookupTable::scan_curve_smallest(curve, max_s);

        let mut curve_bl_cgk = Vec::new();
        let mut curve_rk4_cgk = Vec::new();
        let mut curve_rfull_cgk = Vec::new();
        let mut curve_sx_cgk = Vec::new();
        let mut curve_cells_json = Vec::new();

        for &s_mem in &cfg.panel1b_s_grid {
            let s_f = s_mem as f64;

            // Sample matched cold targets for this (curve, S) cell
            let mut targets: Vec<(u64, Point)> =
                Vec::with_capacity(cfg.panel1b_targets_per_curve_s);
            for _ in 0..cfg.panel1b_targets_per_curve_s {
                let k = 2 + rng_q.next_range(curve.order - 3);
                let q = curve.scalar_mul(curve.g, k, &mut dummy_ctr);
                targets.push((k, q));
            }

            // Build all 4 preprocessing tables of matched memory S
            let dp_tbl =
                BernsteinLangeDpTable::build(curve, s_mem, cfg.panel1b_walk_width, &mut rng_dp);
            let rk4_tbl = OechslinRainbowKStage::build(
                curve,
                s_mem,
                cfg.panel2_rainbow_k_colors,
                cfg.panel2_rainbow_step_pool,
                &mut rng_rb,
            );
            let rfull_tbl = OechslinRainbowFull::build(
                curve,
                s_mem,
                cfg.panel2_rainbow_full_max_t,
                cfg.panel2_rainbow_step_pool,
                &mut rng_rb,
            );
            let sx_tbl = SmallXLookupTable::from_sorted_smallest(
                curve,
                &sorted_small_x,
                s_mem,
                sx_scan_steps,
                sx_scan_ops30,
                sx_scan_ms,
            );

            // Evaluate all 4 architectures on identical targets
            let eval_arch = |build_steps: u64,
                             build_ops30: u64,
                             solves: Vec<prime_cgk_rainbow::EcSolveResult>|
             -> ArchCell {
                let total = solves.len();
                let verified = solves.iter().filter(|s| s.verified).count();
                let steps: Vec<f64> = solves.iter().map(|s| s.online_steps as f64).collect();
                let ops30: Vec<f64> = solves.iter().map(|s| s.online_ops30 as f64).collect();
                let uss: Vec<f64> = solves.iter().map(|s| s.wall_us).collect();
                let mean_steps = mean_f64(&steps);
                let mean_ops30 = mean_f64(&ops30);
                let mean_us = mean_f64(&uss);
                let cgk_steps = s_f * mean_steps * mean_steps / n_f;
                let cgk_ops = s_f * mean_ops30 * mean_ops30 / n_f;
                let cold_norm = ((build_steps as f64) + mean_steps) / sqrt_n;
                ArchCell {
                    verified,
                    total,
                    build_steps,
                    build_ops30,
                    mean_online_steps: mean_steps,
                    mean_online_ops30: mean_ops30,
                    mean_online_us: mean_us,
                    cgk_steps_over_n: cgk_steps,
                    cgk_ops30_over_n: cgk_ops,
                    cold_over_sqrt_n: cold_norm,
                }
            };

            let bl_solves: Vec<_> = targets
                .iter()
                .map(|&(k, q)| {
                    let res = dp_tbl.solve_online(q, &mut rng_dp);
                    assert!(res.verified && res.k_rec == k, "bl_dp verify failed");
                    res
                })
                .collect();
            let rk4_solves: Vec<_> = targets
                .iter()
                .map(|&(k, q)| {
                    let res = rk4_tbl.solve_online(q, &mut rng_rb);
                    assert!(res.verified && res.k_rec == k, "rk4 verify failed");
                    res
                })
                .collect();
            let rfull_solves: Vec<_> = targets
                .iter()
                .map(|&(k, q)| {
                    let res = rfull_tbl.solve_online(q, &mut rng_rb);
                    assert!(res.verified && res.k_rec == k, "rfull verify failed");
                    res
                })
                .collect();
            let sx_solves: Vec<_> = targets
                .iter()
                .map(|&(k, q)| {
                    let res = sx_tbl.solve_online(q, &mut rng_sx);
                    assert!(res.verified && res.k_rec == k, "small_x verify failed");
                    res
                })
                .collect();

            let cell_bl = eval_arch(dp_tbl.build_steps, dp_tbl.build_ops30, bl_solves);
            let cell_rk4 = eval_arch(rk4_tbl.build_steps, rk4_tbl.build_ops30, rk4_solves);
            let cell_rfull = eval_arch(rfull_tbl.build_steps, rfull_tbl.build_ops30, rfull_solves);
            let cell_sx = eval_arch(sx_tbl.build_steps, sx_tbl.build_ops30, sx_solves);

            p2_total_solves += cell_bl.total + cell_rk4.total + cell_rfull.total + cell_sx.total;
            p2_verified_solves +=
                cell_bl.verified + cell_rk4.verified + cell_rfull.verified + cell_sx.verified;

            // Collect Panel 1B stats
            p1b_log_s.push(s_f.log2());
            p1b_log_t_over_sqrtn.push((cell_bl.mean_online_steps / sqrt_n).log2());
            p1b_log_n.push(n_f.log2());
            p1b_log_cgk.push(cell_bl.cgk_steps_over_n.log2());
            p1b_cgk_vals.push(cell_bl.cgk_steps_over_n);
            p1b_cold_vals.push(cell_bl.cold_over_sqrt_n);
            if s_mem == 4 {
                p1b_s4_t_norm.push(cell_bl.mean_online_steps / sqrt_n);
            }
            if s_mem == 256 {
                p1b_s256_t_norm.push(cell_bl.mean_online_steps / sqrt_n);
            }

            // Collect Panel 2 stats
            p2_cgk_bl.push(cell_bl.cgk_steps_over_n);
            p2_cgk_rk4.push(cell_rk4.cgk_steps_over_n);
            p2_cgk_rfull.push(cell_rfull.cgk_steps_over_n);
            p2_cgk_sx.push(cell_sx.cgk_steps_over_n);

            p2_log_n_all.push(n_f.log2());
            p2_log_cgk_rk4.push(cell_rk4.cgk_steps_over_n.log2());
            p2_log_cgk_rfull.push(cell_rfull.cgk_steps_over_n.log2());
            p2_log_cgk_sx.push(cell_sx.cgk_steps_over_n.log2());

            curve_bl_cgk.push(cell_bl.cgk_steps_over_n);
            curve_rk4_cgk.push(cell_rk4.cgk_steps_over_n);
            curve_rfull_cgk.push(cell_rfull.cgk_steps_over_n);
            curve_sx_cgk.push(cell_sx.cgk_steps_over_n);

            if bits == 20 {
                p2_20b_cgk_bl.push(cell_bl.cgk_steps_over_n);
                p2_20b_cgk_rk4.push(cell_rk4.cgk_steps_over_n);
                p2_20b_cgk_rfull.push(cell_rfull.cgk_steps_over_n);
                p2_20b_cgk_sx.push(cell_sx.cgk_steps_over_n);
                p2_20b_ops_bl.push(cell_bl.cgk_ops30_over_n);
                p2_20b_ops_rk4.push(cell_rk4.cgk_ops30_over_n);
                p2_20b_ops_rfull.push(cell_rfull.cgk_ops30_over_n);
                p2_20b_ops_sx.push(cell_sx.cgk_ops30_over_n);
            }

            curve_cells_json.push(format!(
                "{{\"s_mem\":{},\"dp_mod\":{},\"rk4_stage_dp_mod\":{},\"rfull_chain_len\":{},\"small_x_max_x\":{},\"bl_dp\":{},\"oechslin_rainbow_k4\":{},\"oechslin_rainbow_full\":{},\"small_x_lookup\":{}}}",
                s_mem,
                dp_tbl.dp_mod,
                rk4_tbl.stage_dp_mod,
                rfull_tbl.chain_len,
                sx_tbl.max_x_in_table,
                cell_bl.to_json(),
                cell_rk4.to_json(),
                cell_rfull.to_json(),
                cell_sx.to_json()
            ));
        }

        if mean_f64(&curve_bl_cgk) < mean_f64(&curve_rk4_cgk) {
            bl_beats_rk4_curves += 1;
        }
        if mean_f64(&curve_bl_cgk) < mean_f64(&curve_rfull_cgk) {
            bl_beats_rfull_curves += 1;
        }
        if mean_f64(&curve_bl_cgk) < mean_f64(&curve_sx_cgk) {
            bl_beats_sx_curves += 1;
        }
        if bits >= 18 {
            curves_18_20_count += 1;
            if mean_f64(&curve_rk4_cgk) < mean_f64(&curve_sx_cgk) {
                rk4_beats_sx_18_20_curves += 1;
            }
            if mean_f64(&curve_rk4_cgk) < mean_f64(&curve_rfull_cgk) {
                rk4_beats_rfull_18_20_curves += 1;
            }
        }

        p2_rows_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"a\":{},\"b\":{},\"order\":{},\"mean_rho1_steps\":{:.4},\"cells\":[{}]}}",
            c_idx,
            bits,
            curve.p,
            curve.a,
            curve.b,
            curve.order,
            mean_rho1_steps,
            curve_cells_json.join(",")
        ));
    }

    let p1b_ols_t_vs_s = ols_fit(&p1b_log_s, &p1b_log_t_over_sqrtn);
    let p1b_ols_cgk_vs_n = ols_fit(&p1b_log_n, &p1b_log_cgk);
    let p2_ols_rk4_cgk_vs_n = ols_fit(&p2_log_n_all, &p2_log_cgk_rk4);
    let p2_ols_rfull_cgk_vs_n = ols_fit(&p2_log_n_all, &p2_log_cgk_rfull);
    let p2_ols_sx_cgk_vs_n = ols_fit(&p2_log_n_all, &p2_log_cgk_sx);

    let bl_s256_speedup_vs_s4 = mean_f64(&p1b_s4_t_norm) / mean_f64(&p1b_s256_t_norm);
    let bl_s256_speedup_vs_rho1 = mean_f64(&p1b_rho1_t_norm) / mean_f64(&p1b_s256_t_norm);

    let arch_violations_below_1 = p2_cgk_bl
        .iter()
        .chain(p2_cgk_rk4.iter())
        .chain(p2_cgk_rfull.iter())
        .chain(p2_cgk_sx.iter())
        .filter(|&&v| v < 1.0)
        .count();
    let arch_violations_below_half = p2_cgk_bl
        .iter()
        .chain(p2_cgk_rk4.iter())
        .chain(p2_cgk_rfull.iter())
        .chain(p2_cgk_sx.iter())
        .filter(|&&v| v < 0.5)
        .count();

    // =========================================================================
    // PANEL 3: Multi-Target Amortization & Live Kuhn-Struik Rho (10 Curves 14..18b)
    // =========================================================================
    let mut rng_p3_tbl = SplitMix64::new(cfg.panel3_multitarget_tables);
    let mut rng_p3_q = SplitMix64::new(cfg.panel3_multitarget_q);
    let mut rng_p3_ks = SplitMix64::new(cfg.panel3_kuhn_struik_rho);

    let p3_curves = &curves[..cfg.panel3_curve_count];
    let n_l = cfg.panel3_l_grid.len();
    let n_s = cfg.panel3_s_grid.len();

    // Grid accumulators: [l_idx][s_idx] -> Vec<cold_over_sqrt_ln>
    let mut grid_cold: Vec<Vec<Vec<f64>>> = vec![vec![Vec::new(); n_s]; n_l];
    let mut grid_build: Vec<Vec<Vec<f64>>> = vec![vec![Vec::new(); n_s]; n_l];
    let mut grid_online: Vec<Vec<Vec<f64>>> = vec![vec![Vec::new(); n_s]; n_l];
    // Per-(curve, l_idx, s_idx) mean total cold steps (for optimal S* & OLS)
    let mut curve_l_s_cold: Vec<Vec<Vec<f64>>> =
        vec![vec![vec![0.0; n_s]; n_l]; p3_curves.len()];
    let mut ks_grid: Vec<Vec<f64>> = vec![Vec::new(); n_l];
    let mut ks_log_ln = Vec::new();
    let mut ks_log_steps = Vec::new();

    let mut p3_dp_total_solves = 0usize;
    let mut p3_dp_verified_solves = 0usize;
    let mut p3_ks_total_solves = 0usize;
    let mut p3_ks_verified_solves = 0usize;
    let mut p3_all_cell_ratios = Vec::new();
    let mut p3_rows_json = Vec::new();

    for (c_idx, &(bits, curve)) in p3_curves.iter().enumerate() {
        let mut dummy_ctr = OpsCounter::default();
        let n_f = curve.order as f64;

        // 3A: Preprocessing DP amortization across S and disjoint L batches
        let mut s_entries_json = Vec::new();
        for (s_idx, &s_mem) in cfg.panel3_s_grid.iter().enumerate() {
            let mut l_cold_trials: Vec<Vec<f64>> = vec![Vec::new(); n_l];
            let mut l_ratio_trials: Vec<Vec<f64>> = vec![Vec::new(); n_l];

            for _trial in 0..cfg.panel3_trials_per_curve_s {
                let dp_tbl = BernsteinLangeDpTable::build(
                    curve,
                    s_mem,
                    cfg.panel1b_walk_width,
                    &mut rng_p3_tbl,
                );
                let build_s = dp_tbl.build_steps as f64;

                for (l_idx, &l_val) in cfg.panel3_l_grid.iter().enumerate() {
                    let mut sum_online = 0.0;
                    for _ in 0..l_val {
                        let k = 2 + rng_p3_q.next_range(curve.order - 3);
                        let q = curve.scalar_mul(curve.g, k, &mut dummy_ctr);
                        let res = dp_tbl.solve_online(q, &mut rng_p3_tbl);
                        assert!(res.verified && res.k_rec == k, "panel3 dp verify failed");
                        p3_dp_total_solves += 1;
                        p3_dp_verified_solves += 1;
                        sum_online += res.online_steps as f64;
                    }
                    let denom = ((l_val as f64) * n_f).sqrt();
                    let cold = build_s + sum_online;
                    let ratio = cold / denom;
                    l_cold_trials[l_idx].push(cold);
                    l_ratio_trials[l_idx].push(ratio);
                    grid_cold[l_idx][s_idx].push(ratio);
                    grid_build[l_idx][s_idx].push(build_s / denom);
                    grid_online[l_idx][s_idx].push(sum_online / denom);
                }
            }

            let mut l_json = Vec::new();
            for (l_idx, &l_val) in cfg.panel3_l_grid.iter().enumerate() {
                let mean_cold = mean_f64(&l_cold_trials[l_idx]);
                let mean_ratio = mean_f64(&l_ratio_trials[l_idx]);
                curve_l_s_cold[c_idx][l_idx][s_idx] = mean_cold;
                p3_all_cell_ratios.push(mean_ratio);
                l_json.push(format!(
                    "{{\"l\":{},\"mean_cold_steps\":{:.2},\"cold_over_sqrt_ln\":{:.6}}}",
                    l_val, mean_cold, mean_ratio
                ));
            }
            s_entries_json.push(format!("{{\"s_mem\":{},\"by_l\":[{}]}}", s_mem, l_json.join(",")));
        }

        // 3B: Live Kuhn-Struik multi-target DP Pollard rho baseline
        let mut ks_curve_json = Vec::new();
        for (l_idx, &l_val) in cfg.panel3_l_grid.iter().enumerate() {
            let mut ks_steps_trials = Vec::new();
            for _trial in 0..cfg.panel3_kuhn_struik_trials {
                let mut targs = Vec::with_capacity(l_val);
                for _ in 0..l_val {
                    let k = 2 + rng_p3_q.next_range(curve.order - 3);
                    targs.push(curve.scalar_mul(curve.g, k, &mut dummy_ctr));
                }
                let ks = solve_kuhn_struik_multitarget(
                    curve,
                    &targs,
                    cfg.panel1b_walk_width,
                    &mut rng_p3_ks,
                );
                assert_eq!(ks.verified_count, l_val, "kuhn-struik verify failed");
                p3_ks_total_solves += l_val;
                p3_ks_verified_solves += ks.verified_count;
                ks_steps_trials.push(ks.total_steps as f64);
            }
            let mean_ks = mean_f64(&ks_steps_trials);
            let denom = ((l_val as f64) * n_f).sqrt();
            let ks_ratio = mean_ks / denom;
            ks_grid[l_idx].push(ks_ratio);
            ks_log_ln.push(((l_val as f64) * n_f).log2());
            ks_log_steps.push(mean_ks.log2());
            ks_curve_json.push(format!(
                "{{\"l\":{},\"mean_ks_steps\":{:.2},\"ks_over_sqrt_ln\":{:.6}}}",
                l_val, mean_ks, ks_ratio
            ));
        }

        p3_rows_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"order\":{},\"by_s\":[{}],\"kuhn_struik\":[{}]}}",
            c_idx,
            bits,
            curve.order,
            s_entries_json.join(","),
            ks_curve_json.join(",")
        ));
    }

    // Aggregate Panel 3 grid + optimal S*(L) + OLS of opt cold work vs L*N
    let mut p3_opt_log_ln = Vec::new();
    let mut p3_opt_log_cold = Vec::new();
    let mut p3_by_l_summary_json = Vec::new();
    let mut s_opt_list = Vec::new();

    for (l_idx, &l_val) in cfg.panel3_l_grid.iter().enumerate() {
        let mut best_s_idx = 0usize;
        let mut best_ratio = f64::INFINITY;
        let mut s_cells = Vec::new();
        for (s_idx, &s_mem) in cfg.panel3_s_grid.iter().enumerate() {
            let m_cold = mean_f64(&grid_cold[l_idx][s_idx]);
            let min_c = min_f64(&grid_cold[l_idx][s_idx]);
            let m_build = mean_f64(&grid_build[l_idx][s_idx]);
            let m_online = mean_f64(&grid_online[l_idx][s_idx]);
            if m_cold < best_ratio {
                best_ratio = m_cold;
                best_s_idx = s_idx;
            }
            s_cells.push(format!(
                "{{\"s_mem\":{},\"mean_cold_over_sqrt_ln\":{:.6},\"min_cold_over_sqrt_ln\":{:.6},\"mean_build_over_sqrt_ln\":{:.6},\"mean_online_over_sqrt_ln\":{:.6}}}",
                s_mem, m_cold, min_c, m_build, m_online
            ));
        }
        let s_opt = cfg.panel3_s_grid[best_s_idx];
        s_opt_list.push(s_opt);
        let ks_mean_ratio = mean_f64(&ks_grid[l_idx]);

        for (c_idx, &(_, curve)) in p3_curves.iter().enumerate() {
            let opt_cold = curve_l_s_cold[c_idx][l_idx][best_s_idx];
            p3_opt_log_ln.push(((l_val as f64) * (curve.order as f64)).log2());
            p3_opt_log_cold.push(opt_cold.log2());
        }

        p3_by_l_summary_json.push(format!(
            "{{\"l\":{},\"s_opt\":{},\"opt_cold_over_sqrt_ln\":{:.6},\"ks_rho_over_sqrt_ln\":{:.6},\"opt_over_ks_ratio\":{:.6},\"by_s\":[{}]}}",
            l_val,
            s_opt,
            best_ratio,
            ks_mean_ratio,
            best_ratio / ks_mean_ratio,
            s_cells.join(",")
        ));
    }

    let p3_ols_opt_cold = ols_fit(&p3_opt_log_ln, &p3_opt_log_cold);
    let p3_ols_ks = ols_fit(&ks_log_ln, &ks_log_steps);
    let s_opt_monotonic = s_opt_list.windows(2).all(|w| w[0] <= w[1])
        && s_opt_list.last().unwrap() > s_opt_list.first().unwrap();

    let total_wall_s = t_total.elapsed().as_secs_f64();

    // Assemble final JSON document
    let json_out = format!(
        "{{\n  \"study_id\": \"{}\",\n  \"total_wall_s\": {:.4},\n  \"panel1a_rows\": [\n    {}\n  ],\n  \"panel1a_summary\": {{\n    \"total_primes\": {},\n    \"all_fb_verified_count\": {},\n    \"total_solves\": {},\n    \"verified_solves\": {},\n    \"bits_24_mean_cgk_grp_r\": {:.8},\n    \"bits_32_mean_cgk_grp_r\": {:.8},\n    \"bits_32_mean_cgk_grp_p\": {:.8},\n    \"bits_32_mean_cgk_ops_r\": {:.6},\n    \"ols_log2_cgk_grp_vs_log2_r\": {},\n    \"ols_log2_cgk_ops_vs_log2_r\": {}\n  }},\n  \"panel1b_summary\": {{\n    \"total_curves\": {},\n    \"total_cells\": {},\n    \"total_solves\": {},\n    \"verified_solves\": {},\n    \"ols_log2_t_over_sqrtn_vs_log2_s\": {},\n    \"ols_log2_cgk_vs_log2_n\": {},\n    \"bl_dp_cgk_min\": {:.6},\n    \"bl_dp_cgk_mean\": {:.6},\n    \"bl_dp_cgk_max\": {:.6},\n    \"bl_dp_s256_speedup_vs_s4\": {:.4},\n    \"bl_dp_s256_speedup_vs_rho1\": {:.4},\n    \"bl_dp_min_cold_over_sqrtn\": {:.6},\n    \"bl_dp_mean_cold_over_sqrtn\": {:.6}\n  }},\n  \"panel1b_panel2_rows\": [\n    {}\n  ],\n  \"panel2_summary\": {{\n    \"total_solves_all_4_arch\": {},\n    \"verified_solves_all_4_arch\": {},\n    \"arch_violations_below_1\": {},\n    \"arch_violations_below_half\": {},\n    \"bl_dp_beats_rk4_curves\": {},\n    \"bl_dp_beats_rfull_curves\": {},\n    \"bl_dp_beats_sx_curves\": {},\n    \"curves_18_20_count\": {},\n    \"rk4_beats_sx_18_20_curves\": {},\n    \"rk4_beats_rfull_18_20_curves\": {},\n    \"bl_dp_cgk_mean\": {:.6},\n    \"bl_dp_cgk_min\": {:.6},\n    \"rk4_cgk_mean\": {:.6},\n    \"rk4_cgk_min\": {:.6},\n    \"rfull_cgk_mean\": {:.6},\n    \"rfull_cgk_min\": {:.6},\n    \"sx_cgk_mean\": {:.6},\n    \"sx_cgk_min\": {:.6},\n    \"bits_20_bl_dp_cgk_mean\": {:.6},\n    \"bits_20_rk4_cgk_mean\": {:.6},\n    \"bits_20_rfull_cgk_mean\": {:.6},\n    \"bits_20_sx_cgk_mean\": {:.6},\n    \"bits_20_bl_dp_ops30_cgk_mean\": {:.2},\n    \"bits_20_rk4_ops30_cgk_mean\": {:.2},\n    \"bits_20_rfull_ops30_cgk_mean\": {:.2},\n    \"bits_20_sx_ops30_cgk_mean\": {:.2},\n    \"ols_rk4_log2_cgk_vs_log2_n\": {},\n    \"ols_rfull_log2_cgk_vs_log2_n\": {},\n    \"ols_sx_log2_cgk_vs_log2_n\": {}\n  }},\n  \"panel3_rows\": [\n    {}\n  ],\n  \"panel3_summary\": {{\n    \"total_curves\": {},\n    \"dp_total_solves\": {},\n    \"dp_verified_solves\": {},\n    \"ks_total_solves\": {},\n    \"ks_verified_solves\": {},\n    \"min_cold_over_sqrt_ln_all_cells\": {:.6},\n    \"sub_ks_shortcut_cells\": {},\n    \"s_opt_by_l\": {:?},\n    \"s_opt_monotonic\": {},\n    \"ols_opt_cold_vs_ln\": {},\n    \"ols_ks_rho_vs_ln\": {},\n    \"by_l\": [\n      {}\n    ]\n  }}\n}}\n",
        cfg.study_id,
        total_wall_s,
        p1a_rows_json.join(",\n    "),
        cfg.panel1a_safe_prime_bits.len(),
        p1a_fb_verified,
        p1a_total_solves,
        p1a_verified_solves,
        mean_f64(&p1a_24_cgk_grp),
        mean_f64(&p1a_32_cgk_grp),
        mean_f64(&p1a_32_cgk_p),
        mean_f64(&p1a_32_cgk_ops),
        fmt_ols(&p1a_ols_grp),
        fmt_ols(&p1a_ols_ops),
        curves.len(),
        p1b_cgk_vals.len(),
        curves.len() * cfg.panel1b_s_grid.len() * cfg.panel1b_targets_per_curve_s,
        curves.len() * cfg.panel1b_s_grid.len() * cfg.panel1b_targets_per_curve_s,
        fmt_ols(&p1b_ols_t_vs_s),
        fmt_ols(&p1b_ols_cgk_vs_n),
        min_f64(&p1b_cgk_vals),
        mean_f64(&p1b_cgk_vals),
        max_f64(&p1b_cgk_vals),
        bl_s256_speedup_vs_s4,
        bl_s256_speedup_vs_rho1,
        min_f64(&p1b_cold_vals),
        mean_f64(&p1b_cold_vals),
        p2_rows_json.join(",\n    "),
        p2_total_solves,
        p2_verified_solves,
        arch_violations_below_1,
        arch_violations_below_half,
        bl_beats_rk4_curves,
        bl_beats_rfull_curves,
        bl_beats_sx_curves,
        curves_18_20_count,
        rk4_beats_sx_18_20_curves,
        rk4_beats_rfull_18_20_curves,
        mean_f64(&p2_cgk_bl),
        min_f64(&p2_cgk_bl),
        mean_f64(&p2_cgk_rk4),
        min_f64(&p2_cgk_rk4),
        mean_f64(&p2_cgk_rfull),
        min_f64(&p2_cgk_rfull),
        mean_f64(&p2_cgk_sx),
        min_f64(&p2_cgk_sx),
        mean_f64(&p2_20b_cgk_bl),
        mean_f64(&p2_20b_cgk_rk4),
        mean_f64(&p2_20b_cgk_rfull),
        mean_f64(&p2_20b_cgk_sx),
        mean_f64(&p2_20b_ops_bl),
        mean_f64(&p2_20b_ops_rk4),
        mean_f64(&p2_20b_ops_rfull),
        mean_f64(&p2_20b_ops_sx),
        fmt_ols(&p2_ols_rk4_cgk_vs_n),
        fmt_ols(&p2_ols_rfull_cgk_vs_n),
        fmt_ols(&p2_ols_sx_cgk_vs_n),
        p3_rows_json.join(",\n    "),
        p3_curves.len(),
        p3_dp_total_solves,
        p3_dp_verified_solves,
        p3_ks_total_solves,
        p3_ks_verified_solves,
        min_f64(&p3_all_cell_ratios),
        p3_all_cell_ratios.iter().filter(|&&v| v < 1.0).count(),
        s_opt_list,
        s_opt_monotonic,
        fmt_ols(&p3_ols_opt_cold),
        fmt_ols(&p3_ols_ks),
        p3_by_l_summary_json.join(",\n      ")
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create out dir");
    }
    fs::write(&out_path, json_out).expect("write results json");
    println!(
        "Wave 63B complete in {:.3}s | P1A: {}/{} (32b CGK={:.6}, slope={:.4}) | P1B: 2048/2048 (T vs S slope={:.4}, CGK mean={:.3}, 256/rho1={:.2}x) | P2: {}/{} (20b CGK: BL={:.2}, RK4={:.2}, RFull={:.1}, SmallX={:.1}) | P3: {}/{} DP + {}/{} KS (min cold/sqrt(LN)={:.3}, S*={:?})",
        total_wall_s,
        p1a_verified_solves,
        p1a_total_solves,
        mean_f64(&p1a_32_cgk_grp),
        p1a_ols_grp.slope,
        p1b_ols_t_vs_s.slope,
        mean_f64(&p1b_cgk_vals),
        bl_s256_speedup_vs_rho1,
        p2_verified_solves,
        p2_total_solves,
        mean_f64(&p2_20b_cgk_bl),
        mean_f64(&p2_20b_cgk_rk4),
        mean_f64(&p2_20b_cgk_rfull),
        mean_f64(&p2_20b_cgk_sx),
        p3_dp_verified_solves,
        p3_dp_total_solves,
        p3_ks_verified_solves,
        p3_ks_total_solves,
        min_f64(&p3_all_cell_ratios),
        s_opt_list
    );
}
