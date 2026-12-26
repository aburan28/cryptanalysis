#![forbid(unsafe_code)]

use prime_mcmc_landscape::*;
use std::collections::HashSet;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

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
            other => panic!("Unknown arg: {}", other),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty() && !out_path.is_empty(), "usage: --seeds PATH --out PATH");

    let t_total = Instant::now();
    let seeds_text = fs::read_to_string(&seeds_path).expect("read SEEDS.json");
    let cfg = SeedsConfig::parse(&seeds_text);

    // ========================================================================
    // PANEL 1A: Smooth / Monotone Controls (L_ham_k and L_mod, 16..32b)
    // ========================================================================
    let mut rng_p1a_gen = SplitMix64::new(cfg.streams["panel1a_smooth_gen"]);
    let mut rng_p1a_opt = SplitMix64::new(cfg.streams["panel1a_opt_rng"]);

    let mut p1a_rows_json = Vec::new();
    let mut p1a_ham_bits = Vec::new();
    let mut p1a_ham_hc = Vec::new();
    let mut p1a_ham_sa = Vec::new();
    let mut p1a_ham_pt = Vec::new();
    let mut p1a_ham_ga = Vec::new();
    let mut p1a_mod_hc = Vec::new();
    let mut p1a_mod_sa = Vec::new();
    let mut p1a_mod_pt = Vec::new();
    let mut p1a_mod_ga = Vec::new();
    let mut p1a_verified = 0usize;
    let mut p1a_total = 0usize;
    let mut p1a_min_fdc = 1.0f64;
    let mut p1a_max_rho1_err = 0.0f64;
    let mut p1a_32b_rho1 = Vec::new();
    let mut p1a_32b_hc = Vec::new();
    let mut p1a_32b_sa = Vec::new();
    let mut p1a_32b_pt = Vec::new();
    let mut p1a_32b_ga = Vec::new();

    for (idx, &bits) in cfg.panel1a_bits.iter().enumerate() {
        let k_star = rng_p1a_gen.gen_range_inclusive(1, (1u64 << bits) - 2);
        let lh = SmoothHammingLandscape { bits, k_star };
        let lm = SmoothModularLandscape { bits, k_star };

        let (rho1_ham, fdc_ham) =
            measure_smooth_hamming_diagnostics(bits, k_star, cfg.autocorr_samples, &mut rng_p1a_gen);
        let (rho1_mod_cyc1, rho1_mod_stride, fdc_mod) =
            measure_smooth_mod_diagnostics(bits, k_star, cfg.autocorr_samples, &mut rng_p1a_gen);
        let rho1_exact = 1.0 - 2.0 / (bits as f64);
        p1a_max_rho1_err = p1a_max_rho1_err.max((rho1_ham - rho1_exact).abs());
        p1a_min_fdc = p1a_min_fdc.min(fdc_ham).min(fdc_mod);

        let h_hc = run_hill_climb(&lh, None, 200_000, &mut rng_p1a_opt);
        let h_sa = run_simulated_annealing(&lh, None, 200_000, &mut rng_p1a_opt);
        let h_pt = run_parallel_tempering(&lh, cfg.pt_replicas, None, 200_000, &mut rng_p1a_opt);
        let h_ga = run_genetic_algorithm(&lh, cfg.ga_pop_size, false, None, 200_000, &mut rng_p1a_opt);

        let m_hc = run_hill_climb(&lm, None, 200_000, &mut rng_p1a_opt);
        let m_sa = run_simulated_annealing(&lm, None, 200_000, &mut rng_p1a_opt);
        let m_pt = run_parallel_tempering(&lm, cfg.pt_replicas, None, 200_000, &mut rng_p1a_opt);
        let m_ga = run_genetic_algorithm(&lm, cfg.ga_pop_size, true, None, 200_000, &mut rng_p1a_opt);

        for r in [&h_hc, &h_sa, &h_pt, &h_ga, &m_hc, &m_sa, &m_pt, &m_ga] {
            p1a_total += 1;
            if r.found && r.k_found == k_star {
                p1a_verified += 1;
            }
        }

        p1a_ham_bits.push(bits as f64);
        p1a_ham_hc.push((h_hc.evals as f64).log2());
        p1a_ham_sa.push((h_sa.evals as f64).log2());
        p1a_ham_pt.push((h_pt.evals as f64).log2());
        p1a_ham_ga.push((h_ga.evals as f64).log2());
        p1a_mod_hc.push((m_hc.evals as f64).log2());
        p1a_mod_sa.push((m_sa.evals as f64).log2());
        p1a_mod_pt.push((m_pt.evals as f64).log2());
        p1a_mod_ga.push((m_ga.evals as f64).log2());

        if bits == 32 {
            p1a_32b_rho1.push(rho1_ham);
            p1a_32b_hc.push(h_hc.evals as f64);
            p1a_32b_sa.push(h_sa.evals as f64);
            p1a_32b_pt.push(h_pt.evals as f64);
            p1a_32b_ga.push(h_ga.evals as f64);
        }

        p1a_rows_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"k_star\":{},\"rho1_ham\":{:.6},\"rho1_exact\":{:.6},\"fdc_ham\":{:.6},\"rho1_mod_cyc1\":{:.6},\"rho1_mod_stride\":{:.6},\"fdc_mod\":{:.6},\"ham_evals\":{{\"hc\":{},\"sa\":{},\"pt\":{},\"ga\":{}}},\"mod_evals\":{{\"hc\":{},\"sa\":{},\"pt\":{},\"ga\":{}}}}}",
            idx, bits, k_star, rho1_ham, rho1_exact, fdc_ham, rho1_mod_cyc1, rho1_mod_stride, fdc_mod,
            h_hc.evals, h_sa.evals, h_pt.evals, h_ga.evals,
            m_hc.evals, m_sa.evals, m_pt.evals, m_ga.evals
        ));
    }

    let p1a_ols_ham_hc = ols_fit(&p1a_ham_bits, &p1a_ham_hc);
    let p1a_ols_ham_sa = ols_fit(&p1a_ham_bits, &p1a_ham_sa);
    let p1a_ols_ham_pt = ols_fit(&p1a_ham_bits, &p1a_ham_pt);
    let p1a_ols_ham_ga = ols_fit(&p1a_ham_bits, &p1a_ham_ga);
    let p1a_ols_mod_hc = ols_fit(&p1a_ham_bits, &p1a_mod_hc);
    let p1a_ols_mod_sa = ols_fit(&p1a_ham_bits, &p1a_mod_sa);
    let p1a_ols_mod_pt = ols_fit(&p1a_ham_bits, &p1a_mod_pt);
    let p1a_ols_mod_ga = ols_fit(&p1a_ham_bits, &p1a_mod_ga);

    // ========================================================================
    // PANEL 1B: Live Smart Anomalous #E(F_p)=p p-Adic Funnel (16..24b)
    // ========================================================================
    let mut rng_p1b_gen = SplitMix64::new(cfg.streams["panel1b_smart_gen"]);
    let mut rng_p1b_opt = SplitMix64::new(cfg.streams["panel1b_opt_rng"]);

    let mut p1b_rows_json = Vec::new();
    let mut p1b_verified = 0usize;
    let mut p1b_total = 0usize;
    let mut p1b_total_spurious = 0usize;
    let mut p1b_total_probes = 0usize;
    let mut p1b_min_fdc = 1.0f64;
    let mut p1b_min_rho1 = 1.0f64;
    let mut p1b_bits_vec = Vec::new();
    let mut p1b_hc_vec = Vec::new();
    let mut p1b_sa_vec = Vec::new();

    for (idx, &bits) in cfg.panel1b_smart_bits.iter().enumerate() {
        let sac = SmartAnomalousCurve::generate(bits, idx, &mut rng_p1b_gen);
        let k_star = rng_p1b_gen.gen_range_inclusive(2, sac.curve.p - 2);
        let q = sac.curve.scalar_mul_raw(sac.curve.g, k_star);
        let phi_q = sac.phi_smart(q);
        assert_eq!(phi_q, k_star);

        let (rho1, fdc, spurious) = measure_smart_diagnostics(
            &sac,
            k_star,
            phi_q,
            cfg.autocorr_samples,
            cfg.smart_descent_probes,
            &mut rng_p1b_gen,
        );
        p1b_total_spurious += spurious;
        p1b_total_probes += cfg.smart_descent_probes;
        p1b_min_fdc = p1b_min_fdc.min(fdc);
        p1b_min_rho1 = p1b_min_rho1.min(rho1);

        let land = SmartAnomalousLandscape { sac: &sac, phi_q };
        let r_hc = run_hill_climb(&land, None, 200_000, &mut rng_p1b_opt);
        let r_sa = run_simulated_annealing(&land, None, 200_000, &mut rng_p1b_opt);
        let r_pt = run_parallel_tempering(&land, cfg.pt_replicas, None, 200_000, &mut rng_p1b_opt);
        let r_ga = run_genetic_algorithm(&land, cfg.ga_pop_size, false, None, 200_000, &mut rng_p1b_opt);

        for r in [&r_hc, &r_sa, &r_pt, &r_ga] {
            p1b_total += 1;
            if r.found && sac.curve.scalar_mul_raw(sac.curve.g, r.k_found) == q {
                p1b_verified += 1;
            }
        }
        p1b_bits_vec.push((sac.curve.p as f64).log2());
        p1b_hc_vec.push((r_hc.evals as f64).log2());
        p1b_sa_vec.push((r_sa.evals as f64).log2());

        p1b_rows_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"cm_disc\":{},\"k_star\":{},\"rho1\":{:.6},\"fdc\":{:.6},\"spurious_local_min\":{},\"evals\":{{\"hc\":{},\"sa\":{},\"pt\":{},\"ga\":{}}}}}",
            idx, bits, sac.curve.p, sac.cm_disc, k_star, rho1, fdc, spurious,
            r_hc.evals, r_sa.evals, r_pt.evals, r_ga.evals
        ));
    }
    let p1b_ols_hc = ols_fit(&p1b_bits_vec, &p1b_hc_vec);
    let p1b_ols_sa = ols_fit(&p1b_bits_vec, &p1b_sa_vec);

    // ========================================================================
    // PANEL 2: Cold Prime-Order E(F_p) Fitness-Landscape Geometry (24 Curves 10..18b)
    // ========================================================================
    let mut rng_p2_gen = SplitMix64::new(cfg.streams["panel2_curve_gen"]);
    let mut rng_p2_q = SplitMix64::new(cfg.streams["panel2_target_q"]);
    let mut rng_p2_walk = SplitMix64::new(cfg.streams["panel2_walk_rng"]);
    let mut rng_p2_perm = SplitMix64::new(cfg.streams["panel2_perm_null"]);

    let mut curves = Vec::with_capacity(cfg.panel2_curve_bits.len());
    let mut seen_curves = HashSet::new();
    for &bits in &cfg.panel2_curve_bits {
        loop {
            let c = generate_cold_prime_curve(bits, cfg.min_order_ratio_pow2, &mut rng_p2_gen);
            if unique_curve_signature(&c, &mut seen_curves) {
                curves.push(c);
                break;
            }
        }
    }

    // Accumulators per objective (index 0..5)
    let mut sum_rho1_ham = [0.0f64; 5];
    let mut sum_rho2_ham = [0.0f64; 5];
    let mut sum_z_rho1_ham = [0.0f64; 5];
    let mut sum_rho1_cyc = [0.0f64; 5];
    let mut sum_rho2_cyc = [0.0f64; 5];
    let mut sum_z_rho1_cyc = [0.0f64; 5];
    let mut sum_rho1_cyc1 = [0.0f64; 5];
    let mut sum_fdc_cyc = [0.0f64; 5];
    let mut sum_z_fdc_cyc = [0.0f64; 5];
    let mut sum_fdc_ham = [0.0f64; 5];
    let mut sum_z_fdc_ham = [0.0f64; 5];

    // Exhaustive 10..13b accumulators per objective
    let mut exh_n = 0usize;
    let mut sum_hyp_ratio = [0.0f64; 5];
    let mut sum_hyp_tb_ratio = [0.0f64; 5];
    let mut sum_hyp_z_null = [0.0f64; 5];
    let mut sum_hyp_z_law = [0.0f64; 5];
    let mut sum_cyc1_ratio = [0.0f64; 5];
    let mut sum_cyc1_tb_ratio = [0.0f64; 5];
    let mut sum_cyc1_z_null = [0.0f64; 5];
    let mut sum_cyc1_z_law = [0.0f64; 5];
    let mut sum_opt_basin_hyp = [0.0f64; 5];
    let mut sum_opt_basin_frac_hyp = [0.0f64; 5];
    let mut sum_mean_basin_hyp = [0.0f64; 5];
    let mut sum_opt_basin_cyc1 = [0.0f64; 5];
    let mut sum_mean_basin_cyc1 = [0.0f64; 5];
    let mut p2_13b_opt_basin_frac_max = 0.0f64;

    let mut p2_rows_json = Vec::new();

    for (ci, c) in curves.iter().enumerate() {
        let k_star = rng_p2_q.gen_range_inclusive(2, c.n - 2);
        let q = c.scalar_mul_raw(c.g, k_star);
        let geoms = analyze_curve_geometry(
            c,
            k_star,
            q,
            cfg.exhaustive_max_bits,
            cfg.perm_null_trials,
            cfg.sample_walk_steps,
            cfg.sample_fdc_points,
            &mut rng_p2_walk,
            &mut rng_p2_perm,
        );
        if c.bits <= cfg.exhaustive_max_bits {
            exh_n += 1;
        }
        let mut obj_entries = Vec::new();
        for (oi, (obj, g)) in geoms.iter().enumerate() {
            sum_rho1_ham[oi] += g.rho1_ham;
            sum_rho2_ham[oi] += g.rho2_ham;
            sum_z_rho1_ham[oi] += g.z_rho1_ham;
            sum_rho1_cyc[oi] += g.rho1_cyc;
            sum_rho2_cyc[oi] += g.rho2_cyc;
            sum_z_rho1_cyc[oi] += g.z_rho1_cyc;
            sum_rho1_cyc1[oi] += g.rho1_cyc1;
            sum_fdc_cyc[oi] += g.r_fdc_cyc;
            sum_z_fdc_cyc[oi] += g.z_fdc_cyc;
            sum_fdc_ham[oi] += g.r_fdc_ham;
            sum_z_fdc_ham[oi] += g.z_fdc_ham;

            let exh_json = if let Some(ex) = &g.exhaustive {
                let hyp_ratio = ex.hyp_strict_min_density / ex.exact_hyp_expected_density;
                let hyp_tb_ratio = ex.hyp_tiebreak_min_density / ex.exact_hyp_expected_density;
                let cyc1_ratio = ex.cyc1_strict_min_density * 3.0;
                let cyc1_tb_ratio = ex.cyc1_tiebreak_min_density * 3.0;
                let opt_frac = ex.global_opt_basin_hyp as f64 / (ex.n_domain as f64);
                sum_hyp_ratio[oi] += hyp_ratio;
                sum_hyp_tb_ratio[oi] += hyp_tb_ratio;
                sum_hyp_z_null[oi] += ex.hyp_z_vs_null;
                sum_hyp_z_law[oi] += ex.hyp_z_vs_law;
                sum_cyc1_ratio[oi] += cyc1_ratio;
                sum_cyc1_tb_ratio[oi] += cyc1_tb_ratio;
                sum_cyc1_z_null[oi] += ex.cyc1_z_vs_null;
                sum_cyc1_z_law[oi] += ex.cyc1_z_vs_law;
                sum_opt_basin_hyp[oi] += ex.global_opt_basin_hyp as f64;
                sum_opt_basin_frac_hyp[oi] += opt_frac;
                sum_mean_basin_hyp[oi] += ex.mean_basin_hyp;
                sum_opt_basin_cyc1[oi] += ex.global_opt_basin_cyc1 as f64;
                sum_mean_basin_cyc1[oi] += ex.mean_basin_cyc1;
                if c.bits == cfg.exhaustive_max_bits {
                    p2_13b_opt_basin_frac_max = p2_13b_opt_basin_frac_max.max(opt_frac);
                }
                format!(
                    "{{\"n_domain\":{},\"hyp_strict_count\":{},\"hyp_strict_density\":{:.6},\"hyp_expected_density\":{:.6},\"hyp_asymp_density\":{:.6},\"hyp_tb_density\":{:.6},\"hyp_z_null\":{:.4},\"hyp_z_law\":{:.4},\"cyc1_strict_count\":{},\"cyc1_strict_density\":{:.6},\"cyc1_tb_density\":{:.6},\"cyc1_z_null\":{:.4},\"cyc1_z_law\":{:.4},\"global_opt_basin_hyp\":{},\"global_zero_basin_hyp\":{},\"mean_basin_hyp\":{:.3},\"max_trap_basin_hyp\":{},\"global_opt_basin_cyc1\":{},\"mean_basin_cyc1\":{:.3}}}",
                    ex.n_domain, ex.hyp_strict_min_count, ex.hyp_strict_min_density,
                    ex.exact_hyp_expected_density, ex.asymp_hyp_density, ex.hyp_tiebreak_min_density,
                    ex.hyp_z_vs_null, ex.hyp_z_vs_law,
                    ex.cyc1_strict_min_count, ex.cyc1_strict_min_density, ex.cyc1_tiebreak_min_density,
                    ex.cyc1_z_vs_null, ex.cyc1_z_vs_law,
                    ex.global_opt_basin_hyp, ex.global_zero_basin_hyp, ex.mean_basin_hyp,
                    ex.max_trap_basin_hyp, ex.global_opt_basin_cyc1, ex.mean_basin_cyc1
                )
            } else {
                "null".to_string()
            };

            obj_entries.push(format!(
                "\"{}\":{{\"rho1_ham\":{:.6},\"rho2_ham\":{:.6},\"z_rho1_ham\":{:.4},\"rho1_cyc\":{:.6},\"rho2_cyc\":{:.6},\"z_rho1_cyc\":{:.4},\"rho1_cyc1\":{:.6},\"r_fdc_cyc\":{:.6},\"z_fdc_cyc\":{:.4},\"r_fdc_ham\":{:.6},\"z_fdc_ham\":{:.4},\"exhaustive\":{}}}",
                obj.name(), g.rho1_ham, g.rho2_ham, g.z_rho1_ham,
                g.rho1_cyc, g.rho2_cyc, g.z_rho1_cyc, g.rho1_cyc1,
                g.r_fdc_cyc, g.z_fdc_cyc, g.r_fdc_ham, g.z_fdc_ham, exh_json
            ));
        }

        p2_rows_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"a\":{},\"b\":{},\"order\":{},\"k_star\":{},\"objectives\":{{{}}}}}",
            ci, c.bits, c.p, c.a, c.b, c.n, k_star, obj_entries.join(",")
        ));
    }

    let nc = curves.len() as f64;
    let sqrt_nc = nc.sqrt();
    let sqrt_exh = (exh_n as f64).sqrt();
    let mut p2_pooled_json = Vec::new();
    let mut p2_max_abs_pooled_z_rho1 = 0.0f64;
    let mut p2_max_abs_pooled_z_fdc = 0.0f64;
    let mut p2_max_abs_pooled_z_locmin_null = 0.0f64;
    let mut p2_max_abs_pooled_z_locmin_law = 0.0f64;
    let mut p2_max_abs_mean_rho1 = 0.0f64;
    let mut p2_max_abs_mean_fdc = 0.0f64;

    for (oi, &obj) in EcObjective::ALL.iter().enumerate() {
        let m_rho1_ham = sum_rho1_ham[oi] / nc;
        let m_rho2_ham = sum_rho2_ham[oi] / nc;
        let z_rho1_ham = sum_z_rho1_ham[oi] / sqrt_nc;
        let m_rho1_cyc = sum_rho1_cyc[oi] / nc;
        let m_rho2_cyc = sum_rho2_cyc[oi] / nc;
        let z_rho1_cyc = sum_z_rho1_cyc[oi] / sqrt_nc;
        let m_rho1_cyc1 = sum_rho1_cyc1[oi] / nc;
        let m_fdc_cyc = sum_fdc_cyc[oi] / nc;
        let z_fdc_cyc = sum_z_fdc_cyc[oi] / sqrt_nc;
        let m_fdc_ham = sum_fdc_ham[oi] / nc;
        let z_fdc_ham = sum_z_fdc_ham[oi] / sqrt_nc;

        let z_hyp_null = sum_hyp_z_null[oi] / sqrt_exh;
        let z_hyp_law = sum_hyp_z_law[oi] / sqrt_exh;
        let z_cyc1_null = sum_cyc1_z_null[oi] / sqrt_exh;
        let z_cyc1_law = sum_cyc1_z_law[oi] / sqrt_exh;

        p2_max_abs_pooled_z_rho1 = p2_max_abs_pooled_z_rho1.max(z_rho1_ham.abs()).max(z_rho1_cyc.abs());
        p2_max_abs_pooled_z_fdc = p2_max_abs_pooled_z_fdc.max(z_fdc_cyc.abs()).max(z_fdc_ham.abs());
        p2_max_abs_pooled_z_locmin_null = p2_max_abs_pooled_z_locmin_null
            .max(z_hyp_null.abs())
            .max(z_cyc1_null.abs());
        p2_max_abs_pooled_z_locmin_law = p2_max_abs_pooled_z_locmin_law
            .max(z_hyp_law.abs())
            .max(z_cyc1_law.abs());
        p2_max_abs_mean_rho1 = p2_max_abs_mean_rho1
            .max(m_rho1_ham.abs())
            .max(m_rho1_cyc.abs());
        p2_max_abs_mean_fdc = p2_max_abs_mean_fdc
            .max(m_fdc_cyc.abs())
            .max(m_fdc_ham.abs());

        p2_pooled_json.push(format!(
            "\"{}\":{{\"mean_rho1_ham\":{:.6},\"mean_rho2_ham\":{:.6},\"pooled_z_rho1_ham\":{:.4},\"mean_rho1_cyc\":{:.6},\"mean_rho2_cyc\":{:.6},\"pooled_z_rho1_cyc\":{:.4},\"mean_rho1_cyc1\":{:.6},\"mean_r_fdc_cyc\":{:.6},\"pooled_z_fdc_cyc\":{:.4},\"mean_r_fdc_ham\":{:.6},\"pooled_z_fdc_ham\":{:.4},\"exh_hyp_ratio\":{:.5},\"exh_hyp_tb_ratio\":{:.5},\"pooled_z_hyp_null\":{:.4},\"pooled_z_hyp_law\":{:.4},\"exh_cyc1_ratio\":{:.5},\"exh_cyc1_tb_ratio\":{:.5},\"pooled_z_cyc1_null\":{:.4},\"pooled_z_cyc1_law\":{:.4},\"mean_opt_basin_hyp\":{:.3},\"mean_opt_basin_frac_hyp\":{:.6},\"mean_basin_hyp\":{:.3},\"mean_opt_basin_cyc1\":{:.3},\"mean_basin_cyc1\":{:.3}}}",
            obj.name(),
            m_rho1_ham, m_rho2_ham, z_rho1_ham,
            m_rho1_cyc, m_rho2_cyc, z_rho1_cyc, m_rho1_cyc1,
            m_fdc_cyc, z_fdc_cyc, m_fdc_ham, z_fdc_ham,
            sum_hyp_ratio[oi] / (exh_n as f64),
            sum_hyp_tb_ratio[oi] / (exh_n as f64),
            z_hyp_null, z_hyp_law,
            sum_cyc1_ratio[oi] / (exh_n as f64),
            sum_cyc1_tb_ratio[oi] / (exh_n as f64),
            z_cyc1_null, z_cyc1_law,
            sum_opt_basin_hyp[oi] / (exh_n as f64),
            sum_opt_basin_frac_hyp[oi] / (exh_n as f64),
            sum_mean_basin_hyp[oi] / (exh_n as f64),
            sum_opt_basin_cyc1[oi] / (exh_n as f64),
            sum_mean_basin_cyc1[oi] / (exh_n as f64),
        ));
    }

    // ========================================================================
    // PANEL 3: Live Metaheuristics Shootout vs Cold W=16 Pollard Rho (10..18b)
    // ========================================================================
    let mut rng_p3_tgt = SplitMix64::new(cfg.streams["panel3_targets"]);
    let mut rng_p3_opt = SplitMix64::new(cfg.streams["panel3_opt_rng"]);
    let mut rng_p3_rho = SplitMix64::new(cfg.streams["panel3_rho_rng"]);
    let mut rng_p3_bgt = SplitMix64::new(cfg.streams["panel3_budget_rng"]);

    let mut p3_exact_rows = Vec::new();
    let mut p3_exact_total = 0usize;
    let mut p3_exact_verified = 0usize;
    let mut p3_max_rho_bytes = 0usize;

    let mut log_n_exact = Vec::new();
    let mut log_ops30_rho = Vec::new();
    let mut log_ops30_hc = Vec::new();
    let mut log_ops30_sa = Vec::new();
    let mut log_ops30_pt = Vec::new();
    let mut log_ops30_ga = Vec::new();
    let mut log_evals_rho = Vec::new();
    let mut log_evals_hc = Vec::new();
    let mut log_evals_sa = Vec::new();
    let mut log_evals_pt = Vec::new();
    let mut log_evals_ga = Vec::new();

    let mut b14_rho_ops = Vec::new();
    let mut b14_hc_ops = Vec::new();
    let mut b14_sa_ops = Vec::new();
    let mut b14_pt_ops = Vec::new();
    let mut b14_ga_ops = Vec::new();
    let mut b15_rho_ops = Vec::new();
    let mut b15_hc_ops = Vec::new();
    let mut b15_sa_ops = Vec::new();
    let mut b15_pt_ops = Vec::new();
    let mut b15_ga_ops = Vec::new();

    for (ci, c) in curves.iter().enumerate() {
        if c.bits > cfg.exact_max_bits {
            continue;
        }
        let n_t = cfg.exact_targets_per_curve;
        let max_evals = 25 * c.n;

        let mut rho_ops = 0.0;
        let mut rho_ev = 0.0;
        let mut rho_ms = 0.0;
        let mut hc_ops = 0.0;
        let mut hc_ev = 0.0;
        let mut hc_ms = 0.0;
        let mut sa_ops = 0.0;
        let mut sa_ev = 0.0;
        let mut sa_ms = 0.0;
        let mut pt_ops = 0.0;
        let mut pt_ev = 0.0;
        let mut pt_ms = 0.0;
        let mut ga_ops = 0.0;
        let mut ga_ev = 0.0;
        let mut ga_ms = 0.0;

        for _ in 0..n_t {
            let k_star = rng_p3_tgt.gen_range_inclusive(2, c.n - 2);
            let q = c.scalar_mul_raw(c.g, k_star);
            let land = ColdEcAbsLandscape { curve: c, q };

            let r_rho = run_pollard_rho_w16(c, q, &mut rng_p3_rho);
            p3_max_rho_bytes = p3_max_rho_bytes.max(r_rho.peak_bytes);
            let r_hc = run_hill_climb(&land, None, max_evals, &mut rng_p3_opt);
            let r_sa = run_simulated_annealing(&land, None, max_evals, &mut rng_p3_opt);
            let r_pt = run_parallel_tempering(&land, cfg.pt_replicas, None, max_evals, &mut rng_p3_opt);
            let r_ga = run_genetic_algorithm(&land, cfg.ga_pop_size, false, None, max_evals, &mut rng_p3_opt);

            p3_exact_total += 5;
            if r_rho.found && r_rho.k_found == k_star {
                p3_exact_verified += 1;
            }
            for r in [&r_hc, &r_sa, &r_pt, &r_ga] {
                if r.found && resolve_and_verify_ecdlp(c, q, r.k_found) == Some(k_star) {
                    p3_exact_verified += 1;
                }
            }

            rho_ops += r_rho.ops30 as f64;
            rho_ev += r_rho.evals as f64;
            rho_ms += r_rho.wall_ms;
            hc_ops += r_hc.ops30 as f64;
            hc_ev += r_hc.evals as f64;
            hc_ms += r_hc.wall_ms;
            sa_ops += r_sa.ops30 as f64;
            sa_ev += r_sa.evals as f64;
            sa_ms += r_sa.wall_ms;
            pt_ops += r_pt.ops30 as f64;
            pt_ev += r_pt.evals as f64;
            pt_ms += r_pt.wall_ms;
            ga_ops += r_ga.ops30 as f64;
            ga_ev += r_ga.evals as f64;
            ga_ms += r_ga.wall_ms;
        }
        let nf = n_t as f64;
        rho_ops /= nf;
        rho_ev /= nf;
        rho_ms /= nf;
        hc_ops /= nf;
        hc_ev /= nf;
        hc_ms /= nf;
        sa_ops /= nf;
        sa_ev /= nf;
        sa_ms /= nf;
        pt_ops /= nf;
        pt_ev /= nf;
        pt_ms /= nf;
        ga_ops /= nf;
        ga_ev /= nf;
        ga_ms /= nf;

        log_n_exact.push((c.n as f64).log2());
        log_ops30_rho.push(rho_ops.log2());
        log_ops30_hc.push(hc_ops.log2());
        log_ops30_sa.push(sa_ops.log2());
        log_ops30_pt.push(pt_ops.log2());
        log_ops30_ga.push(ga_ops.log2());
        log_evals_rho.push(rho_ev.log2());
        log_evals_hc.push(hc_ev.log2());
        log_evals_sa.push(sa_ev.log2());
        log_evals_pt.push(pt_ev.log2());
        log_evals_ga.push(ga_ev.log2());

        if c.bits == 14 {
            b14_rho_ops.push(rho_ops);
            b14_hc_ops.push(hc_ops);
            b14_sa_ops.push(sa_ops);
            b14_pt_ops.push(pt_ops);
            b14_ga_ops.push(ga_ops);
        } else if c.bits == 15 {
            b15_rho_ops.push(rho_ops);
            b15_hc_ops.push(hc_ops);
            b15_sa_ops.push(sa_ops);
            b15_pt_ops.push(pt_ops);
            b15_ga_ops.push(ga_ops);
        }

        p3_exact_rows.push(format!(
            "{{\"idx\":{},\"bits\":{},\"order\":{},\"rho\":{{\"evals\":{:.1},\"ops30\":{:.1},\"wall_ms\":{:.3}}},\"hc\":{{\"evals\":{:.1},\"ops30\":{:.1},\"wall_ms\":{:.3}}},\"sa\":{{\"evals\":{:.1},\"ops30\":{:.1},\"wall_ms\":{:.3}}},\"pt\":{{\"evals\":{:.1},\"ops30\":{:.1},\"wall_ms\":{:.3}}},\"ga\":{{\"evals\":{:.1},\"ops30\":{:.1},\"wall_ms\":{:.3}}}}}",
            ci, c.bits, c.n,
            rho_ev, rho_ops, rho_ms,
            hc_ev, hc_ops, hc_ms,
            sa_ev, sa_ops, sa_ms,
            pt_ev, pt_ops, pt_ms,
            ga_ev, ga_ops, ga_ms
        ));
    }

    let p3_ols_ops30_rho = ols_fit(&log_n_exact, &log_ops30_rho);
    let p3_ols_ops30_hc = ols_fit(&log_n_exact, &log_ops30_hc);
    let p3_ols_ops30_sa = ols_fit(&log_n_exact, &log_ops30_sa);
    let p3_ols_ops30_pt = ols_fit(&log_n_exact, &log_ops30_pt);
    let p3_ols_ops30_ga = ols_fit(&log_n_exact, &log_ops30_ga);
    let p3_ols_evals_rho = ols_fit(&log_n_exact, &log_evals_rho);
    let p3_ols_evals_hc = ols_fit(&log_n_exact, &log_evals_hc);
    let p3_ols_evals_sa = ols_fit(&log_n_exact, &log_evals_sa);
    let p3_ols_evals_pt = ols_fit(&log_n_exact, &log_evals_pt);
    let p3_ols_evals_ga = ols_fit(&log_n_exact, &log_evals_ga);

    // Fixed-budget hit-rate audit at 16..18b (10x Pollard rho's mean ops30 budget)
    let mut log_n_rho_all = log_n_exact.clone();
    let mut log_ops30_rho_all = log_ops30_rho.clone();
    let mut p3_budget_rows = Vec::new();
    let mut p3_bgt_rho_total = 0usize;
    let mut p3_bgt_rho_verified = 0usize;
    let mut p3_bgt_18b_meta_trials = 0usize;
    let mut p3_bgt_18b_meta_hits = 0usize;

    for (ci, c) in curves.iter().enumerate() {
        if c.bits < cfg.budget_min_bits {
            continue;
        }
        let n_t = cfg.budget_targets_per_curve;
        let mut targets = Vec::with_capacity(n_t);
        let mut rho_ops_sum = 0.0;
        let mut rho_steps_sum = 0.0;
        for _ in 0..n_t {
            let k_star = rng_p3_tgt.gen_range_inclusive(2, c.n - 2);
            let q = c.scalar_mul_raw(c.g, k_star);
            let r_rho = run_pollard_rho_w16(c, q, &mut rng_p3_rho);
            p3_max_rho_bytes = p3_max_rho_bytes.max(r_rho.peak_bytes);
            p3_bgt_rho_total += 1;
            if r_rho.found && r_rho.k_found == k_star {
                p3_bgt_rho_verified += 1;
            }
            rho_ops_sum += r_rho.ops30 as f64;
            rho_steps_sum += r_rho.evals as f64;
            targets.push((k_star, q));
        }
        let mean_rho_ops = rho_ops_sum / (n_t as f64);
        let mean_rho_steps = rho_steps_sum / (n_t as f64);
        log_n_rho_all.push((c.n as f64).log2());
        log_ops30_rho_all.push(mean_rho_ops.log2());
        let ops_budget = (mean_rho_ops * cfg.budget_rho_multiplier).round() as u64;

        let mut hc_hits = 0usize;
        let mut sa_hits = 0usize;
        let mut pt_hits = 0usize;
        let mut ga_hits = 0usize;

        for &(k_star, q) in &targets {
            let land = ColdEcAbsLandscape { curve: c, q };
            let r_hc = run_hill_climb(&land, Some(ops_budget), 5_000_000, &mut rng_p3_bgt);
            let r_sa = run_simulated_annealing(&land, Some(ops_budget), 5_000_000, &mut rng_p3_bgt);
            let r_pt = run_parallel_tempering(&land, cfg.pt_replicas, Some(ops_budget), 5_000_000, &mut rng_p3_bgt);
            let r_ga = run_genetic_algorithm(&land, cfg.ga_pop_size, false, Some(ops_budget), 5_000_000, &mut rng_p3_bgt);
            if r_hc.found && resolve_and_verify_ecdlp(c, q, r_hc.k_found) == Some(k_star) {
                hc_hits += 1;
            }
            if r_sa.found && resolve_and_verify_ecdlp(c, q, r_sa.k_found) == Some(k_star) {
                sa_hits += 1;
            }
            if r_pt.found && resolve_and_verify_ecdlp(c, q, r_pt.k_found) == Some(k_star) {
                pt_hits += 1;
            }
            if r_ga.found && resolve_and_verify_ecdlp(c, q, r_ga.k_found) == Some(k_star) {
                ga_hits += 1;
            }
        }
        if c.bits == 18 {
            p3_bgt_18b_meta_trials += 4 * n_t;
            p3_bgt_18b_meta_hits += hc_hits + sa_hits + pt_hits + ga_hits;
        }
        p3_budget_rows.push(format!(
            "{{\"idx\":{},\"bits\":{},\"order\":{},\"targets\":{},\"rho_mean_steps\":{:.1},\"rho_mean_ops30\":{:.1},\"meta_ops30_budget\":{},\"rho_hits\":{},\"hc_hits\":{},\"sa_hits\":{},\"pt_hits\":{},\"ga_hits\":{}}}",
            ci, c.bits, c.n, n_t, mean_rho_steps, mean_rho_ops, ops_budget,
            n_t, hc_hits, sa_hits, pt_hits, ga_hits
        ));
    }

    let p3_ols_rho_all = ols_fit(&log_n_rho_all, &log_ops30_rho_all);
    let mean_v = |v: &[f64]| v.iter().sum::<f64>() / (v.len().max(1) as f64);
    let b14_rho = mean_v(&b14_rho_ops);
    let b15_rho = mean_v(&b15_rho_ops);
    let wall_total_s = t_total.elapsed().as_secs_f64();

    let json = format!(
        "{{\n  \"study_id\": \"{}\",\n  \"wall_total_s\": {:.4},\n  \"panel1a_summary\": {{\n    \"total_solves\": {},\n    \"verified_solves\": {},\n    \"min_r_fdc\": {:.6},\n    \"max_rho1_err_vs_exact\": {:.6},\n    \"bits_32_mean_rho1_ham\": {:.6},\n    \"bits_32_mean_evals\": {{\"hc\":{:.1},\"sa\":{:.1},\"pt\":{:.1},\"ga\":{:.1}}},\n    \"ols_ham_evals\": {{\"hc\":{},\"sa\":{},\"pt\":{},\"ga\":{}}},\n    \"ols_mod_evals\": {{\"hc\":{},\"sa\":{},\"pt\":{},\"ga\":{}}}\n  }},\n  \"panel1a_rows\": [{}],\n  \"panel1b_summary\": {{\n    \"total_curves\": {},\n    \"total_solves\": {},\n    \"verified_solves\": {},\n    \"min_r_fdc\": {:.6},\n    \"min_rho1\": {:.6},\n    \"total_descent_probes\": {},\n    \"total_spurious_local_min\": {},\n    \"ols_hc_evals\": {},\n    \"ols_sa_evals\": {}\n  }},\n  \"panel1b_rows\": [{}],\n  \"panel2_summary\": {{\n    \"total_curves\": {},\n    \"exhaustive_curves\": {},\n    \"max_abs_mean_rho1\": {:.6},\n    \"max_abs_mean_r_fdc\": {:.6},\n    \"max_abs_pooled_z_rho1\": {:.4},\n    \"max_abs_pooled_z_r_fdc\": {:.4},\n    \"max_abs_pooled_z_locmin_null\": {:.4},\n    \"max_abs_pooled_z_locmin_law\": {:.4},\n    \"bits_13_max_opt_basin_frac\": {:.6},\n    \"pooled_by_objective\": {{{}}}\n  }},\n  \"panel2_rows\": [{}],\n  \"panel3_summary\": {{\n    \"exact_curves\": {},\n    \"exact_total_solves\": {},\n    \"exact_verified_solves\": {},\n    \"max_rho_peak_bytes\": {},\n    \"ols_ops30\": {{\"pollard_rho_w16\":{},\"pollard_rho_w16_10_18b\":{},\"hill_climb\":{},\"simulated_annealing\":{},\"parallel_tempering\":{},\"genetic_algorithm\":{}}},\n    \"ols_evals\": {{\"pollard_rho_w16\":{},\"hill_climb\":{},\"simulated_annealing\":{},\"parallel_tempering\":{},\"genetic_algorithm\":{}}},\n    \"bits_14_ops30_ratio_vs_rho\": {{\"hc\":{:.2},\"sa\":{:.2},\"pt\":{:.2},\"ga\":{:.2}}},\n    \"bits_15_ops30_ratio_vs_rho\": {{\"hc\":{:.2},\"sa\":{:.2},\"pt\":{:.2},\"ga\":{:.2}}},\n    \"budget_rho_total\": {},\n    \"budget_rho_verified\": {},\n    \"budget_18b_meta_trials\": {},\n    \"budget_18b_meta_hits\": {}\n  }},\n  \"panel3_exact_rows\": [{}],\n  \"panel3_budget_rows\": [{}]\n}}\n",
        cfg.study_id,
        wall_total_s,
        p1a_total,
        p1a_verified,
        p1a_min_fdc,
        p1a_max_rho1_err,
        mean_v(&p1a_32b_rho1),
        mean_v(&p1a_32b_hc),
        mean_v(&p1a_32b_sa),
        mean_v(&p1a_32b_pt),
        mean_v(&p1a_32b_ga),
        fmt_ols(&p1a_ols_ham_hc),
        fmt_ols(&p1a_ols_ham_sa),
        fmt_ols(&p1a_ols_ham_pt),
        fmt_ols(&p1a_ols_ham_ga),
        fmt_ols(&p1a_ols_mod_hc),
        fmt_ols(&p1a_ols_mod_sa),
        fmt_ols(&p1a_ols_mod_pt),
        fmt_ols(&p1a_ols_mod_ga),
        p1a_rows_json.join(","),
        cfg.panel1b_smart_bits.len(),
        p1b_total,
        p1b_verified,
        p1b_min_fdc,
        p1b_min_rho1,
        p1b_total_probes,
        p1b_total_spurious,
        fmt_ols(&p1b_ols_hc),
        fmt_ols(&p1b_ols_sa),
        p1b_rows_json.join(","),
        curves.len(),
        exh_n,
        p2_max_abs_mean_rho1,
        p2_max_abs_mean_fdc,
        p2_max_abs_pooled_z_rho1,
        p2_max_abs_pooled_z_fdc,
        p2_max_abs_pooled_z_locmin_null,
        p2_max_abs_pooled_z_locmin_law,
        p2_13b_opt_basin_frac_max,
        p2_pooled_json.join(","),
        p2_rows_json.join(","),
        log_n_exact.len(),
        p3_exact_total,
        p3_exact_verified,
        p3_max_rho_bytes,
        fmt_ols(&p3_ols_ops30_rho),
        fmt_ols(&p3_ols_rho_all),
        fmt_ols(&p3_ols_ops30_hc),
        fmt_ols(&p3_ols_ops30_sa),
        fmt_ols(&p3_ols_ops30_pt),
        fmt_ols(&p3_ols_ops30_ga),
        fmt_ols(&p3_ols_evals_rho),
        fmt_ols(&p3_ols_evals_hc),
        fmt_ols(&p3_ols_evals_sa),
        fmt_ols(&p3_ols_evals_pt),
        fmt_ols(&p3_ols_evals_ga),
        mean_v(&b14_hc_ops) / b14_rho,
        mean_v(&b14_sa_ops) / b14_rho,
        mean_v(&b14_pt_ops) / b14_rho,
        mean_v(&b14_ga_ops) / b14_rho,
        mean_v(&b15_hc_ops) / b15_rho,
        mean_v(&b15_sa_ops) / b15_rho,
        mean_v(&b15_pt_ops) / b15_rho,
        mean_v(&b15_ga_ops) / b15_rho,
        p3_bgt_rho_total,
        p3_bgt_rho_verified,
        p3_bgt_18b_meta_trials,
        p3_bgt_18b_meta_hits,
        p3_exact_rows.join(","),
        p3_budget_rows.join(","),
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create out dir");
    }
    fs::write(&out_path, json).expect("write results.json");
    println!(
        "Wave 70A complete in {:.3}s: P1A {}/{}, P1B {}/{} (spurious={}), P2 max|Z|_rho1={:.3} max|Z|_fdc={:.3} max|Z|_locmin_null={:.3}, P3 exact {}/{} (14b ratios HC={:.1}x SA={:.1}x PT={:.1}x GA={:.1}x; 18b hits {}/{})",
        wall_total_s,
        p1a_verified, p1a_total,
        p1b_verified, p1b_total, p1b_total_spurious,
        p2_max_abs_pooled_z_rho1, p2_max_abs_pooled_z_fdc, p2_max_abs_pooled_z_locmin_null,
        p3_exact_verified, p3_exact_total,
        mean_v(&b14_hc_ops) / b14_rho,
        mean_v(&b14_sa_ops) / b14_rho,
        mean_v(&b14_pt_ops) / b14_rho,
        mean_v(&b14_ga_ops) / b14_rho,
        p3_bgt_18b_meta_hits, p3_bgt_18b_meta_trials
    );
}
