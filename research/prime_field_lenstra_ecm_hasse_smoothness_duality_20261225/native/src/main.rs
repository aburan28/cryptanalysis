#![forbid(unsafe_code)]

use prime_ecm_hasse_duality::*;
use std::env;
use std::fmt::Write as _;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn fmt_ols_json(fit: &OlsFit) -> String {
    format!(
        "{{\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"ci95_lo\":{:.6},\"ci95_hi\":{:.6},\"n\":{}}}",
        fit.slope, fit.intercept, fit.r2, fit.ci95_lo, fit.ci95_hi, fit.n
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
    assert!(!seeds_path.is_empty(), "missing --seeds");
    assert!(!out_path.is_empty(), "missing --out");

    let t_total = Instant::now();
    let seeds_text = fs::read_to_string(&seeds_path).expect("read SEEDS.json");
    let cfg = SeedsConfig::from_json_str(&seeds_text);

    // ========================================================================
    // PANEL 1A: Balanced 24..44b Semiprimes — Stage-1+2 Montgomery ECM vs Brent Rho
    // ========================================================================
    let mut rng_bal = SplitMix64::new(cfg.streams["panel1_balanced_gen"]);
    let mut rng_ecm_base = SplitMix64::new(cfg.streams["panel1_ecm_curves"]);
    let mut rng_rho_base = SplitMix64::new(cfg.streams["panel1_rho_params"]);

    let mut p1_rows_json = Vec::new();
    let mut p1_log2_qmin = Vec::new();
    let mut p1_log2_ecm_ops = Vec::new();
    let mut p1_log2_rho_ops = Vec::new();
    let mut p1_verified_ecm = 0usize;
    let mut p1_verified_rho = 0usize;
    let mut p1_stage1_hits = 0usize;
    let mut p1_stage2_hits = 0usize;
    let mut p1_setup_hits = 0usize;

    // Aggregate per bit-length for crossover reporting (mean_ecm_ops, mean_rho_ops, ecm_ms, rho_ms, mean_curves)
    type BitBucket = (f64, f64, f64, f64, f64);
    let mut by_bits: std::collections::BTreeMap<u32, Vec<BitBucket>> =
        std::collections::BTreeMap::new();
    const P1_TRIALS: usize = 8;

    for (idx, &bits) in cfg.panel1_balanced_bits.iter().enumerate() {
        let (m, q1, q2) = gen_balanced_semiprime(
            bits,
            cfg.min_q_ratio_sqrt_m,
            cfg.max_q_ratio_sqrt_m,
            &mut rng_bal,
        );
        let &(b1, b2, d_step) = cfg
            .panel1_ecm_schedule
            .get(&bits)
            .unwrap_or_else(|| panic!("missing ecm schedule for {bits}b"));

        let mut ecm_ops_sum = 0u64;
        let mut ecm_muls_sum = 0u64;
        let mut ecm_gcds_sum = 0u64;
        let mut ecm_curves_sum = 0u64;
        let mut ecm_ms_sum = 0.0;
        let mut ecm_first_factor = 0u64;
        let mut ecm_first_stage = 0u8;

        for trial in 0..P1_TRIALS {
            let ecm_seed = rng_ecm_base.next_u64();
            let mut r = SplitMix64::new(ecm_seed);
            let t0 = Instant::now();
            let ecm = ecm_factor_stage12(m, b1, b2, d_step, cfg.ecm_max_curves, &mut r)
                .expect("ECM failed on balanced semiprime");
            ecm_ms_sum += t0.elapsed().as_secs_f64() * 1e3;
            let ecm_ok = ecm.factor > 1 && ecm.factor < m && m.is_multiple_of(ecm.factor);
            assert!(ecm_ok, "ECM invalid factor for M={m}");
            if trial == 0 {
                ecm_first_factor = ecm.factor;
                ecm_first_stage = ecm.stage_hit;
            }
            match ecm.stage_hit {
                0 => p1_setup_hits += 1,
                1 => p1_stage1_hits += 1,
                _ => p1_stage2_hits += 1,
            }
            ecm_ops_sum += ecm.ops.total_ops().max(1);
            ecm_muls_sum += ecm.ops.mod_muls;
            ecm_gcds_sum += ecm.ops.gcds;
            ecm_curves_sum += ecm.curves_tried;
        }
        p1_verified_ecm += 1;

        let mut rho_ops_sum = 0u64;
        let mut rho_muls_sum = 0u64;
        let mut rho_gcds_sum = 0u64;
        let mut rho_steps_sum = 0u64;
        let mut rho_ms_sum = 0.0;
        let mut rho_first_factor = 0u64;

        for trial in 0..P1_TRIALS {
            let rho_seed = rng_rho_base.next_u64();
            let mut r = SplitMix64::new(rho_seed);
            let t0 = Instant::now();
            let rho = pollard_rho_brent(m, cfg.rho_batch_gcd, &mut r)
                .expect("Brent rho failed on balanced semiprime");
            rho_ms_sum += t0.elapsed().as_secs_f64() * 1e3;
            let rho_ok = rho.factor > 1 && rho.factor < m && m.is_multiple_of(rho.factor);
            assert!(rho_ok, "Brent rho invalid factor for M={m}");
            if trial == 0 {
                rho_first_factor = rho.factor;
            }
            rho_ops_sum += rho.ops.total_ops().max(1);
            rho_muls_sum += rho.ops.mod_muls;
            rho_gcds_sum += rho.ops.gcds;
            rho_steps_sum += rho.steps;
        }
        p1_verified_rho += 1;

        let tf = P1_TRIALS as f64;
        let mean_ecm_ops = (ecm_ops_sum as f64) / tf;
        let mean_rho_ops = (rho_ops_sum as f64) / tf;
        let mean_ecm_ms = ecm_ms_sum / tf;
        let mean_rho_ms = rho_ms_sum / tf;
        let mean_curves = (ecm_curves_sum as f64) / tf;

        let q_min = q1.min(q2);
        p1_log2_qmin.push((q_min as f64).log2());
        p1_log2_ecm_ops.push(mean_ecm_ops.log2());
        p1_log2_rho_ops.push(mean_rho_ops.log2());
        by_bits
            .entry(bits)
            .or_default()
            .push((mean_ecm_ops, mean_rho_ops, mean_ecm_ms, mean_rho_ms, mean_curves));

        p1_rows_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"m\":{},\"q1\":{},\"q2\":{},\"b1\":{},\"b2\":{},\"d_step\":{},\"trials\":{},\"ecm_factor\":{},\"ecm_stage_hit\":{},\"ecm_mean_curves\":{:.2},\"ecm_mean_mod_muls\":{:.2},\"ecm_mean_gcds\":{:.2},\"ecm_mean_ops\":{:.2},\"ecm_ms\":{:.5},\"rho_factor\":{},\"rho_mean_steps\":{:.2},\"rho_mean_mod_muls\":{:.2},\"rho_mean_gcds\":{:.2},\"rho_mean_ops\":{:.2},\"rho_ms\":{:.5},\"ops_speedup_rho_over_ecm\":{:.4}}}",
            idx,
            bits,
            m,
            q1,
            q2,
            b1,
            b2,
            d_step,
            P1_TRIALS,
            ecm_first_factor,
            ecm_first_stage,
            mean_curves,
            (ecm_muls_sum as f64) / tf,
            (ecm_gcds_sum as f64) / tf,
            mean_ecm_ops,
            mean_ecm_ms,
            rho_first_factor,
            (rho_steps_sum as f64) / tf,
            (rho_muls_sum as f64) / tf,
            (rho_gcds_sum as f64) / tf,
            mean_rho_ops,
            mean_rho_ms,
            mean_rho_ops / mean_ecm_ops
        ));
    }

    let ecm_ols = ols_fit(&p1_log2_qmin, &p1_log2_ecm_ops);
    let rho_ols = ols_fit(&p1_log2_qmin, &p1_log2_rho_ops);

    let mut p1_by_bits_json = Vec::new();
    let mut ecm_ops_36_44 = 0.0;
    let mut rho_ops_36_44 = 0.0;
    let mut cnt_36_44 = 0usize;
    let mut mean_speedup_44b = 0.0;
    for (&bits, vals) in &by_bits {
        let nf = vals.len() as f64;
        let mean_ecm_ops = vals.iter().map(|v| v.0).sum::<f64>() / nf;
        let mean_rho_ops = vals.iter().map(|v| v.1).sum::<f64>() / nf;
        let mean_ecm_ms = vals.iter().map(|v| v.2).sum::<f64>() / nf;
        let mean_rho_ms = vals.iter().map(|v| v.3).sum::<f64>() / nf;
        let mean_curves = vals.iter().map(|v| v.4).sum::<f64>() / nf;
        let speedup = mean_rho_ops / mean_ecm_ops;
        if bits >= 36 {
            ecm_ops_36_44 += mean_ecm_ops;
            rho_ops_36_44 += mean_rho_ops;
            cnt_36_44 += 1;
        }
        if bits == 44 {
            mean_speedup_44b = speedup;
        }
        p1_by_bits_json.push(format!(
            "{{\"bits\":{},\"n\":{},\"mean_ecm_ops\":{:.2},\"mean_rho_ops\":{:.2},\"mean_ecm_ms\":{:.5},\"mean_rho_ms\":{:.5},\"mean_ecm_curves\":{:.2},\"ops_speedup_rho_over_ecm\":{:.4}}}",
            bits,
            vals.len(),
            mean_ecm_ops,
            mean_rho_ops,
            mean_ecm_ms,
            mean_rho_ms,
            mean_curves,
            speedup
        ));
    }
    let speedup_36_44 = if cnt_36_44 > 0 {
        rho_ops_36_44 / ecm_ops_36_44
    } else {
        0.0
    };

    // ========================================================================
    // PANEL 1B: Pollard p-1 Smooth Controls vs Safe-Prime Semiprimes
    // ========================================================================
    let mut rng_pm1 = SplitMix64::new(cfg.streams["panel1_pm1_smooth_gen"]);
    let mut rng_safe = SplitMix64::new(cfg.streams["panel1_safe_prime_gen"]);
    let mut p1_controls_json = Vec::new();
    let mut pm1_smooth_recovered = 0usize;
    let mut pm1_safe_recovered = 0usize;
    let mut ecm_safe_recovered = 0usize;
    let mut ecm_smooth_recovered = 0usize;

    for (idx, &bits) in cfg.panel1_control_bits.iter().enumerate() {
        let (m, q1, q2) = gen_pm1_smooth_semiprime(bits, cfg.pm1_smooth_bound, &mut rng_pm1);
        let &(b1, b2, d_step) = cfg.panel1_ecm_schedule.get(&bits).unwrap();
        let pm1 = pollard_pm1(m, cfg.pm1_b1, cfg.pm1_b2);
        let pm1_ok = pm1
            .factor
            .map(|f| f > 1 && f < m && m.is_multiple_of(f))
            .unwrap_or(false);
        if pm1_ok {
            pm1_smooth_recovered += 1;
        }
        let mut r_ecm = SplitMix64::new(rng_ecm_base.next_u64());
        let ecm = ecm_factor_stage12(m, b1, b2, d_step, cfg.ecm_max_curves, &mut r_ecm);
        let ecm_ok = ecm
            .as_ref()
            .map(|res| res.factor > 1 && res.factor < m && m.is_multiple_of(res.factor))
            .unwrap_or(false);
        if ecm_ok {
            ecm_smooth_recovered += 1;
        }
        let mut r_rho = SplitMix64::new(rng_rho_base.next_u64());
        let rho = pollard_rho_brent(m, cfg.rho_batch_gcd, &mut r_rho).unwrap();
        p1_controls_json.push(format!(
            "{{\"kind\":\"pm1_smooth\",\"idx\":{},\"bits\":{},\"m\":{},\"q1\":{},\"q2\":{},\"q1_minus_1_lpf\":{},\"pm1_recovered\":{},\"pm1_ops\":{},\"ecm_recovered\":{},\"ecm_ops\":{},\"ecm_curves\":{},\"rho_ops\":{}}}",
            idx,
            bits,
            m,
            q1,
            q2,
            largest_prime_factor(q1 - 1),
            pm1_ok,
            pm1.ops.total_ops(),
            ecm_ok,
            ecm.as_ref().map(|x| x.ops.total_ops()).unwrap_or(0),
            ecm.as_ref().map(|x| x.curves_tried).unwrap_or(0),
            rho.ops.total_ops()
        ));
    }

    for (idx, &bits) in cfg.panel1_control_bits.iter().enumerate() {
        let (m, q1, q2) = gen_safe_prime_semiprime(bits, &mut rng_safe);
        let &(b1, b2, d_step) = cfg.panel1_ecm_schedule.get(&bits).unwrap();
        let pm1 = pollard_pm1(m, cfg.pm1_b1, cfg.pm1_b2);
        let pm1_ok = pm1
            .factor
            .map(|f| f > 1 && f < m && m.is_multiple_of(f))
            .unwrap_or(false);
        if pm1_ok {
            pm1_safe_recovered += 1;
        }
        let mut r_ecm = SplitMix64::new(rng_ecm_base.next_u64());
        let ecm = ecm_factor_stage12(m, b1, b2, d_step, cfg.ecm_max_curves, &mut r_ecm);
        let ecm_ok = ecm
            .as_ref()
            .map(|res| res.factor > 1 && res.factor < m && m.is_multiple_of(res.factor))
            .unwrap_or(false);
        if ecm_ok {
            ecm_safe_recovered += 1;
        }
        let mut r_rho = SplitMix64::new(rng_rho_base.next_u64());
        let rho = pollard_rho_brent(m, cfg.rho_batch_gcd, &mut r_rho).unwrap();
        p1_controls_json.push(format!(
            "{{\"kind\":\"safe_prime\",\"idx\":{},\"bits\":{},\"m\":{},\"q1\":{},\"q2\":{},\"q1_minus_1_lpf\":{},\"pm1_recovered\":{},\"pm1_ops\":{},\"ecm_recovered\":{},\"ecm_ops\":{},\"ecm_curves\":{},\"rho_ops\":{}}}",
            idx,
            bits,
            m,
            q1,
            q2,
            largest_prime_factor(q1 - 1),
            pm1_ok,
            pm1.ops.total_ops(),
            ecm_ok,
            ecm.as_ref().map(|x| x.ops.total_ops()).unwrap_or(0),
            ecm.as_ref().map(|x| x.curves_tried).unwrap_or(0),
            rho.ops.total_ops()
        ));
    }

    // ========================================================================
    // PANEL 2 & PANEL 3: Shared 16 Prime Fields (14..24b)
    // ========================================================================
    let mut rng_p = SplitMix64::new(cfg.streams["panel2_prime_gen"]);
    let mut rng_hasse = SplitMix64::new(cfg.streams["panel2_hasse_census"]);
    let mut rng_pcurve = SplitMix64::new(cfg.streams["panel2_prime_order_curve"]);
    let mut rng_velu = SplitMix64::new(cfg.streams["panel2_velu_verify"]);
    let mut rng_sm_tgt = SplitMix64::new(cfg.streams["panel3_smooth_targets"]);
    let mut rng_rho_tgt = SplitMix64::new(cfg.streams["panel3_rho_targets"]);
    let mut rng_rho_walk = SplitMix64::new(cfg.streams["panel3_rho_walks"]);

    let mut p2_rows_json = Vec::new();
    let mut p3_rows_json = Vec::new();

    let mut total_census_curves = 0usize;
    let mut total_u2_smooth = 0usize;
    let mut total_u3_smooth = 0usize;
    let mut total_u4_smooth = 0usize;
    let mut total_int_u2_smooth = 0usize;
    let mut total_int_u3_smooth = 0usize;
    let mut total_int_u4_smooth = 0usize;
    let mut p2_log2_p = Vec::new();
    let mut p2_rate_u2 = Vec::new();
    let mut p2_rate_u3 = Vec::new();
    let mut p2_rate_u4 = Vec::new();

    let mut total_velu_isogenies = 0usize;
    let mut total_velu_order_invariant = 0usize;
    let mut total_velu_hom_verified = 0usize;
    let mut total_velu_smooth_escapes = 0usize;
    let mut total_non_transfer_pairs = 0usize;
    let mut total_coprime_pairs = 0usize;
    let mut total_factorial_nonvanish_checks = 0usize;
    let mut total_factorial_nonvanish_ok = 0usize;
    let mut total_nonzero_hom = 0usize;

    let mut p3_ph_solves = 0usize;
    let mut p3_ph_verified = 0usize;
    let mut p3_rho_solves = 0usize;
    let mut p3_rho_verified = 0usize;
    let mut p3_rho_restarts = 0u64;
    let mut p3_max_rho_bytes = 0usize;

    let mut p3_log2_ph_ord = Vec::new();
    let mut p3_log2_ph_ops = Vec::new();
    let mut p3_log2_rho_ord = Vec::new();
    let mut p3_log2_rho_ops = Vec::new();
    let mut p3_24b_ph_ops = Vec::new();
    let mut p3_24b_rho_ops = Vec::new();

    let mut used_primes = Vec::new();

    for (cidx, &bits) in cfg.panel2_prime_bits.iter().enumerate() {
        let lo = 1u64 << (bits - 1);
        let hi = 1u64 << bits;
        let p = loop {
            let cand = gen_prime_in_range(lo, hi, &mut rng_p);
            if cand > 100 && !used_primes.contains(&cand) {
                used_primes.push(cand);
                break cand;
            }
        };

        let b_u2 = (p as f64).powf(1.0 / 2.0).ceil() as u64;
        let b_u3 = (p as f64).powf(1.0 / 3.0).ceil() as u64;
        let b_u4 = (p as f64).powf(1.0 / 4.0).ceil() as u64;

        // 2A: Hasse-interval smoothness census over S = 1000 random curves
        let mut u2_cnt = 0usize;
        let mut u3_cnt = 0usize;
        let mut u4_cnt = 0usize;
        let mut smooth_u3_curves: Vec<(CurveFp, u64, u64)> = Vec::new(); // (curve, order, lpf)
        let mut u3_candidates: Vec<(CurveFp, u64, u64)> = Vec::new();

        for _ in 0..cfg.hasse_census_curves_per_prime {
            let c = loop {
                let cand = CurveFp {
                    p,
                    a: rng_hasse.gen_range(0, p),
                    b: rng_hasse.gen_range(0, p),
                };
                if cand.is_nonsingular() {
                    break cand;
                }
            };
            let ord = c.count_points_mestre(&mut rng_hasse);
            let lpf = largest_prime_factor(ord);
            if lpf <= b_u2 {
                u2_cnt += 1;
            }
            if lpf <= b_u3 {
                u3_cnt += 1;
                if smooth_u3_curves.len() < cfg.non_transfer_max_smooth_pairs {
                    smooth_u3_curves.push((c, ord, lpf));
                }
                u3_candidates.push((c, ord, lpf));
            }
            if lpf <= b_u4 {
                u4_cnt += 1;
            }
        }
        u3_candidates.sort_by_key(|&(_, _, lpf)| lpf);
        let s_cnt = cfg.hasse_census_curves_per_prime;
        total_census_curves += s_cnt;
        total_u2_smooth += u2_cnt;
        total_u3_smooth += u3_cnt;
        total_u4_smooth += u4_cnt;
        // Matched uniform integer smoothness baseline inside the exact Hasse interval [p+1-2sqrt(p), p+1+2sqrt(p)]
        let hasse_h = 2 * isqrt_u64(p);
        let hasse_lo = (p + 1).saturating_sub(hasse_h);
        let hasse_hi = p + 1 + hasse_h;
        let mut int_u2 = 0usize;
        let mut int_u3 = 0usize;
        let mut int_u4 = 0usize;
        for _ in 0..s_cnt {
            let n_int = rng_hasse.gen_range(hasse_lo, hasse_hi + 1);
            let lpf = largest_prime_factor(n_int);
            if lpf <= b_u2 {
                int_u2 += 1;
            }
            if lpf <= b_u3 {
                int_u3 += 1;
            }
            if lpf <= b_u4 {
                int_u4 += 1;
            }
        }
        total_int_u2_smooth += int_u2;
        total_int_u3_smooth += int_u3;
        total_int_u4_smooth += int_u4;
        let int_rate_u2 = (int_u2 as f64) / (s_cnt as f64);
        let int_rate_u3 = (int_u3 as f64) / (s_cnt as f64);
        let int_rate_u4 = (int_u4 as f64) / (s_cnt as f64);

        let rate_u2 = (u2_cnt as f64) / (s_cnt as f64);
        let rate_u3 = (u3_cnt as f64) / (s_cnt as f64);
        let rate_u4 = (u4_cnt as f64) / (s_cnt as f64);
        p2_log2_p.push((p as f64).log2());
        p2_rate_u2.push(rate_u2);
        p2_rate_u3.push(rate_u3);
        p2_rate_u4.push(rate_u4);

        // 2B: Select prime-order curve E(F_p) with >= 1 Elkies prime in {3, 5, 7}
        let (prime_curve, ord_n) = loop {
            let c = CurveFp {
                p,
                a: rng_pcurve.gen_range(1, p),
                b: rng_pcurve.gen_range(1, p),
            };
            if !c.is_nonsingular() {
                continue;
            }
            let ord = c.count_points_mestre(&mut rng_pcurve);
            if is_prime_u64(ord)
                && cfg
                    .velu_primes
                    .iter()
                    .any(|&ell| is_elkies_split(p, ord, ell))
            {
                break (c, ord);
            }
        };

        // Explicit Kohel-Velu ell-isogenies for every Elkies-split ell in {3, 5, 7}
        let mut curve_velu_count = 0usize;
        let mut curve_velu_invar = 0usize;
        let mut curve_velu_ells = Vec::new();
        for &ell in &cfg.velu_primes {
            if !is_elkies_split(p, ord_n, ell) {
                continue;
            }
            let isos = find_velu_isogenies(prime_curve, ell, cfg.velu_hom_check_points, &mut rng_velu);
            for iso in isos {
                curve_velu_count += 1;
                total_velu_isogenies += 1;
                total_velu_hom_verified += 1;
                let ord_cod = iso.codomain.count_points_mestre(&mut rng_velu);
                if ord_cod == ord_n {
                    curve_velu_invar += 1;
                    total_velu_order_invariant += 1;
                }
                if is_b_smooth(ord_cod, b_u2) {
                    total_velu_smooth_escapes += 1;
                }
                curve_velu_ells.push(ell);
            }
        }
        assert!(
            curve_velu_count > 0 && curve_velu_invar == curve_velu_count,
            "Velu isogeny check failed on p={p}"
        );

        // 2C: Non-transferability against same-field u=3 smooth curves
        let g_prime = loop {
            let pt = prime_curve.random_point(&mut rng_pcurve);
            if pt != EcPoint::Infinity {
                break pt;
            }
        };
        assert_eq!(prime_curve.scalar_mul(ord_n, g_prime), EcPoint::Infinity);

        let mut pairs_checked = 0usize;
        let mut pairs_coprime = 0usize;
        for &(_, ord_sm, _) in &smooth_u3_curves {
            pairs_checked += 1;
            total_non_transfer_pairs += 1;
            if gcd_u64(ord_n, ord_sm) == 1 {
                pairs_coprime += 1;
                total_coprime_pairs += 1;
            } else {
                total_nonzero_hom += 1;
            }
        }
        // Verify [B!]G != O on E(F_p) for B in {b_u4, b_u3, b_u2} (all < ord_n)
        let mut fact_ok_curve = 0usize;
        for &b_bound in &[b_u4, b_u3, b_u2] {
            assert!(b_bound < ord_n);
            let mut b_fact_mod_n = 1u64;
            for k in 2..=b_bound {
                b_fact_mod_n = mod_mul(b_fact_mod_n, k % ord_n, ord_n);
            }
            let img = prime_curve.scalar_mul(b_fact_mod_n, g_prime);
            total_factorial_nonvanish_checks += 1;
            if b_fact_mod_n != 0 && img != EcPoint::Infinity {
                total_factorial_nonvanish_ok += 1;
                fact_ok_curve += 1;
            }
        }

        p2_rows_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"b_u2\":{},\"b_u3\":{},\"b_u4\":{},\"census_n\":{},\"u2_count\":{},\"u3_count\":{},\"u4_count\":{},\"rate_u2\":{:.6},\"rate_u3\":{:.6},\"rate_u4\":{:.6},\"hasse_int_rate_u2\":{:.6},\"hasse_int_rate_u3\":{:.6},\"hasse_int_rate_u4\":{:.6},\"prime_curve_a\":{},\"prime_curve_b\":{},\"prime_order_n\":{},\"velu_isogenies\":{},\"velu_order_invariant\":{},\"velu_ells\":{:?},\"non_transfer_pairs\":{},\"coprime_pairs\":{},\"factorial_nonvanish_ok\":{}}}",
            cidx,
            bits,
            p,
            b_u2,
            b_u3,
            b_u4,
            s_cnt,
            u2_cnt,
            u3_cnt,
            u4_cnt,
            rate_u2,
            rate_u3,
            rate_u4,
            int_rate_u2,
            int_rate_u3,
            int_rate_u4,
            prime_curve.a,
            prime_curve.b,
            ord_n,
            curve_velu_count,
            curve_velu_invar,
            curve_velu_ells,
            pairs_checked,
            pairs_coprime,
            fact_ok_curve
        ));

        // ====================================================================
        // PANEL 3: Smooth-Curve Pohlig-Hellman vs Prime-Order W=16 Pollard Rho
        // ====================================================================
        // Pick the smoothest u=3 curve from Panel 2's Hasse census with a large cyclic generator (>= ord/4).
        let mut chosen_smooth = None;
        for &(cand_c, cand_ord, cand_lpf) in &u3_candidates {
            let facs = factor_u64(cand_ord);
            let mut g_best = EcPoint::Infinity;
            let mut o_best = 0u64;
            for _ in 0..24 {
                let pt = cand_c.random_point(&mut rng_sm_tgt);
                let o = cand_c.point_order(pt, cand_ord, &facs);
                if o > o_best {
                    g_best = pt;
                    o_best = o;
                }
                if o_best >= cand_ord / 4 {
                    break;
                }
            }
            if o_best >= cand_ord / 4 {
                chosen_smooth = Some((cand_c, cand_ord, cand_lpf, g_best, o_best));
                break;
            }
        }
        let (smooth_curve, ord_sm, lpf_sm, g_sm, ord_g_sm) =
            chosen_smooth.expect("expected smooth curve with cyclic generator >= ord/4");

        let mut ph_ops_sum = 0u64;
        let mut ph_ms_sum = 0.0;
        let mut ph_ver_curve = 0usize;
        for _ in 0..cfg.targets_per_curve {
            let k = rng_sm_tgt.gen_range(1, ord_g_sm);
            let q = smooth_curve.scalar_mul(k, g_sm);
            let t0 = Instant::now();
            let res = pohlig_hellman_solve(&smooth_curve, g_sm, q, ord_g_sm);
            ph_ms_sum += t0.elapsed().as_secs_f64() * 1e3;
            assert!(res.verified && res.k_recovered == k, "PH verify failed");
            p3_ph_solves += 1;
            p3_ph_verified += 1;
            ph_ver_curve += 1;
            ph_ops_sum += res.ec_ops;
            p3_log2_ph_ord.push((ord_g_sm as f64).log2());
            p3_log2_ph_ops.push((res.ec_ops.max(1) as f64).log2());
            if bits == 24 {
                p3_24b_ph_ops.push(res.ec_ops as f64);
            }
        }

        let mut rho_ops_sum = 0u64;
        let mut rho_ms_sum = 0.0;
        let mut rho_ver_curve = 0usize;
        let mut rho_peak_curve = 0usize;
        for _ in 0..cfg.targets_per_curve {
            let k = rng_rho_tgt.gen_range(1, ord_n);
            let q = prime_curve.scalar_mul(k, g_prime);
            let t0 = Instant::now();
            let res = pollard_rho_w16_solve(&prime_curve, g_prime, q, ord_n, &mut rng_rho_walk);
            rho_ms_sum += t0.elapsed().as_secs_f64() * 1e3;
            assert!(res.verified && res.k_recovered == k, "Rho verify failed");
            p3_rho_solves += 1;
            p3_rho_verified += 1;
            rho_ver_curve += 1;
            p3_rho_restarts += res.restarts;
            rho_ops_sum += res.ec_ops;
            rho_peak_curve = rho_peak_curve.max(res.peak_bytes);
            p3_max_rho_bytes = p3_max_rho_bytes.max(res.peak_bytes);
            p3_log2_rho_ord.push((ord_n as f64).log2());
            p3_log2_rho_ops.push((res.ec_ops.max(1) as f64).log2());
            if bits == 24 {
                p3_24b_rho_ops.push(res.ec_ops as f64);
            }
        }

        let mean_ph_ops = (ph_ops_sum as f64) / (cfg.targets_per_curve as f64);
        let mean_rho_ops = (rho_ops_sum as f64) / (cfg.targets_per_curve as f64);
        let mean_ph_ms = ph_ms_sum / (cfg.targets_per_curve as f64);
        let mean_rho_ms = rho_ms_sum / (cfg.targets_per_curve as f64);
        p3_rows_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"smooth_curve_a\":{},\"smooth_curve_b\":{},\"smooth_order\":{},\"smooth_gen_order\":{},\"smooth_lpf\":{},\"prime_order_n\":{},\"ph_verified\":{},\"mean_ph_ec_ops\":{:.2},\"mean_ph_ms\":{:.5},\"rho_verified\":{},\"mean_rho_ec_ops\":{:.2},\"mean_rho_ms\":{:.5},\"rho_peak_bytes\":{},\"speedup_rho_over_ph\":{:.4}}}",
            cidx,
            bits,
            p,
            smooth_curve.a,
            smooth_curve.b,
            ord_sm,
            ord_g_sm,
            lpf_sm,
            ord_n,
            ph_ver_curve,
            mean_ph_ops,
            mean_ph_ms,
            rho_ver_curve,
            mean_rho_ops,
            mean_rho_ms,
            rho_peak_curve,
            mean_rho_ops / mean_ph_ops
        ));
    }

    // Panel 2 Dickman summary & flatness OLS
    const RHO2: f64 = 0.3068528194;
    const RHO3: f64 = 0.0486083883;
    const RHO4: f64 = 0.0049109256;
    let emp_u2 = (total_u2_smooth as f64) / (total_census_curves as f64);
    let emp_u3 = (total_u3_smooth as f64) / (total_census_curves as f64);
    let emp_u4 = (total_u4_smooth as f64) / (total_census_curves as f64);
    let int_u2_all = (total_int_u2_smooth as f64) / (total_census_curves as f64);
    let int_u3_all = (total_int_u3_smooth as f64) / (total_census_curves as f64);
    let int_u4_all = (total_int_u4_smooth as f64) / (total_census_curves as f64);
    let flat_u2_ols = ols_fit(&p2_log2_p, &p2_rate_u2);
    let flat_u3_ols = ols_fit(&p2_log2_p, &p2_rate_u3);
    let flat_u4_ols = ols_fit(&p2_log2_p, &p2_rate_u4);

    // Panel 3 OLS fits & 24b speedup
    let ph_ols = ols_fit(&p3_log2_ph_ord, &p3_log2_ph_ops);
    let p3_rho_ols = ols_fit(&p3_log2_rho_ord, &p3_log2_rho_ops);
    let mean_24b_ph = p3_24b_ph_ops.iter().sum::<f64>() / (p3_24b_ph_ops.len() as f64);
    let mean_24b_rho = p3_24b_rho_ops.iter().sum::<f64>() / (p3_24b_rho_ops.len() as f64);
    let speedup_24b_ph = mean_24b_rho / mean_24b_ph;

    let wall_s = t_total.elapsed().as_secs_f64();

    // Emit clean JSON
    let mut json = String::with_capacity(65536);
    writeln!(json, "{{").unwrap();
    writeln!(
        json,
        "  \"study_id\": \"PRIME-LENSTRA-ECM-HASSE-SMOOTHNESS-DUALITY-20261225\","
    )
    .unwrap();
    writeln!(json, "  \"master_seed\": {},", cfg.master_seed).unwrap();
    writeln!(json, "  \"wall_s\": {:.4},", wall_s).unwrap();
    writeln!(json, "  \"panel1_summary\": {{").unwrap();
    writeln!(
        json,
        "    \"total_balanced_semiprimes\": {},",
        cfg.panel1_balanced_bits.len()
    )
    .unwrap();
    writeln!(json, "    \"verified_ecm\": {},", p1_verified_ecm).unwrap();
    writeln!(json, "    \"verified_rho\": {},", p1_verified_rho).unwrap();
    writeln!(json, "    \"ecm_setup_hits\": {},", p1_setup_hits).unwrap();
    writeln!(json, "    \"ecm_stage1_hits\": {},", p1_stage1_hits).unwrap();
    writeln!(json, "    \"ecm_stage2_hits\": {},", p1_stage2_hits).unwrap();
    writeln!(json, "    \"ecm_ops_ols\": {},", fmt_ols_json(&ecm_ols)).unwrap();
    writeln!(json, "    \"rho_ops_ols\": {},", fmt_ols_json(&rho_ols)).unwrap();
    writeln!(json, "    \"speedup_36_44b_rho_over_ecm\": {:.4},", speedup_36_44).unwrap();
    writeln!(json, "    \"speedup_44b_rho_over_ecm\": {:.4},", mean_speedup_44b).unwrap();
    writeln!(
        json,
        "    \"controls_per_kind\": {},",
        cfg.panel1_control_bits.len()
    )
    .unwrap();
    writeln!(json, "    \"pm1_smooth_recovered\": {},", pm1_smooth_recovered).unwrap();
    writeln!(json, "    \"pm1_safe_recovered\": {},", pm1_safe_recovered).unwrap();
    writeln!(json, "    \"ecm_smooth_recovered\": {},", ecm_smooth_recovered).unwrap();
    writeln!(json, "    \"ecm_safe_recovered\": {}", ecm_safe_recovered).unwrap();
    writeln!(json, "  }},").unwrap();

    writeln!(json, "  \"panel1_by_bits\": [").unwrap();
    for (i, row) in p1_by_bits_json.iter().enumerate() {
        let comma = if i + 1 < p1_by_bits_json.len() { "," } else { "" };
        writeln!(json, "    {row}{comma}").unwrap();
    }
    writeln!(json, "  ],").unwrap();

    writeln!(json, "  \"panel1_rows\": [").unwrap();
    for (i, row) in p1_rows_json.iter().enumerate() {
        let comma = if i + 1 < p1_rows_json.len() { "," } else { "" };
        writeln!(json, "    {row}{comma}").unwrap();
    }
    writeln!(json, "  ],").unwrap();

    writeln!(json, "  \"panel1_controls\": [").unwrap();
    for (i, row) in p1_controls_json.iter().enumerate() {
        let comma = if i + 1 < p1_controls_json.len() { "," } else { "" };
        writeln!(json, "    {row}{comma}").unwrap();
    }
    writeln!(json, "  ],").unwrap();

    writeln!(json, "  \"panel2_summary\": {{").unwrap();
    writeln!(json, "    \"total_primes\": {},", cfg.panel2_prime_bits.len()).unwrap();
    writeln!(json, "    \"total_census_curves\": {},", total_census_curves).unwrap();
    writeln!(json, "    \"u2_empirical_rate\": {:.6},", emp_u2).unwrap();
    writeln!(json, "    \"u2_hasse_int_rate\": {:.6},", int_u2_all).unwrap();
    writeln!(json, "    \"u2_ratio_curve_to_int\": {:.4},", emp_u2 / int_u2_all).unwrap();
    writeln!(json, "    \"u2_dickman_rho\": {:.6},", RHO2).unwrap();
    writeln!(json, "    \"u2_ratio_emp_to_rho\": {:.4},", emp_u2 / RHO2).unwrap();
    writeln!(json, "    \"u3_empirical_rate\": {:.6},", emp_u3).unwrap();
    writeln!(json, "    \"u3_hasse_int_rate\": {:.6},", int_u3_all).unwrap();
    writeln!(json, "    \"u3_ratio_curve_to_int\": {:.4},", emp_u3 / int_u3_all).unwrap();
    writeln!(json, "    \"u3_dickman_rho\": {:.6},", RHO3).unwrap();
    writeln!(json, "    \"u3_ratio_emp_to_rho\": {:.4},", emp_u3 / RHO3).unwrap();
    writeln!(json, "    \"u4_empirical_rate\": {:.6},", emp_u4).unwrap();
    writeln!(json, "    \"u4_hasse_int_rate\": {:.6},", int_u4_all).unwrap();
    writeln!(json, "    \"u4_ratio_curve_to_int\": {:.4},", emp_u4 / int_u4_all).unwrap();
    writeln!(json, "    \"u4_dickman_rho\": {:.6},", RHO4).unwrap();
    writeln!(json, "    \"u4_ratio_emp_to_rho\": {:.4},", emp_u4 / RHO4).unwrap();
    writeln!(json, "    \"u2_flatness_ols\": {},", fmt_ols_json(&flat_u2_ols)).unwrap();
    writeln!(json, "    \"u3_flatness_ols\": {},", fmt_ols_json(&flat_u3_ols)).unwrap();
    writeln!(json, "    \"u4_flatness_ols\": {},", fmt_ols_json(&flat_u4_ols)).unwrap();
    writeln!(json, "    \"total_velu_isogenies\": {},", total_velu_isogenies).unwrap();
    writeln!(
        json,
        "    \"total_velu_hom_verified\": {},",
        total_velu_hom_verified
    )
    .unwrap();
    writeln!(
        json,
        "    \"total_velu_order_invariant\": {},",
        total_velu_order_invariant
    )
    .unwrap();
    writeln!(
        json,
        "    \"total_velu_smooth_escapes\": {},",
        total_velu_smooth_escapes
    )
    .unwrap();
    writeln!(
        json,
        "    \"total_non_transfer_pairs\": {},",
        total_non_transfer_pairs
    )
    .unwrap();
    writeln!(json, "    \"total_coprime_pairs\": {},", total_coprime_pairs).unwrap();
    writeln!(
        json,
        "    \"total_factorial_nonvanish_checks\": {},",
        total_factorial_nonvanish_checks
    )
    .unwrap();
    writeln!(
        json,
        "    \"total_factorial_nonvanish_ok\": {},",
        total_factorial_nonvanish_ok
    )
    .unwrap();
    writeln!(json, "    \"total_nonzero_hom\": {}", total_nonzero_hom).unwrap();
    writeln!(json, "  }},").unwrap();

    writeln!(json, "  \"panel2_rows\": [").unwrap();
    for (i, row) in p2_rows_json.iter().enumerate() {
        let comma = if i + 1 < p2_rows_json.len() { "," } else { "" };
        writeln!(json, "    {row}{comma}").unwrap();
    }
    writeln!(json, "  ],").unwrap();

    writeln!(json, "  \"panel3_summary\": {{").unwrap();
    writeln!(json, "    \"total_ph_solves\": {},", p3_ph_solves).unwrap();
    writeln!(json, "    \"verified_ph_solves\": {},", p3_ph_verified).unwrap();
    writeln!(json, "    \"total_rho_solves\": {},", p3_rho_solves).unwrap();
    writeln!(json, "    \"verified_rho_solves\": {},", p3_rho_verified).unwrap();
    writeln!(json, "    \"rho_restarts\": {},", p3_rho_restarts).unwrap();
    writeln!(json, "    \"max_rho_peak_bytes\": {},", p3_max_rho_bytes).unwrap();
    writeln!(json, "    \"rho_walk_width\": {},", cfg.rho_walk_width).unwrap();
    writeln!(json, "    \"ph_ec_ops_ols\": {},", fmt_ols_json(&ph_ols)).unwrap();
    writeln!(
        json,
        "    \"rho_ec_ops_ols\": {},",
        fmt_ols_json(&p3_rho_ols)
    )
    .unwrap();
    writeln!(json, "    \"mean_24b_ph_ec_ops\": {:.2},", mean_24b_ph).unwrap();
    writeln!(json, "    \"mean_24b_rho_ec_ops\": {:.2},", mean_24b_rho).unwrap();
    writeln!(json, "    \"speedup_24b_rho_over_ph\": {:.4}", speedup_24b_ph).unwrap();
    writeln!(json, "  }},").unwrap();

    writeln!(json, "  \"panel3_rows\": [").unwrap();
    for (i, row) in p3_rows_json.iter().enumerate() {
        let comma = if i + 1 < p3_rows_json.len() { "," } else { "" };
        writeln!(json, "    {row}{comma}").unwrap();
    }
    writeln!(json, "  ]").unwrap();
    writeln!(json, "}}").unwrap();

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create out dir");
    }
    fs::write(&out_path, json).expect("write results.json");

    eprintln!(
        "Wave 71D complete in {:.3}s | P1: ECM slope={:.4} vs Rho={:.4}, 36..44b speedup={:.2}x, 44b={:.2}x | P2: u2={:.4} u3={:.4} u4={:.4}, Velu={}/{} invar | P3: PH slope={:.4} vs Rho={:.4}, 24b speedup={:.1}x",
        wall_s,
        ecm_ols.slope,
        rho_ols.slope,
        speedup_36_44,
        mean_speedup_44b,
        emp_u2,
        emp_u3,
        emp_u4,
        total_velu_order_invariant,
        total_velu_isogenies,
        ph_ols.slope,
        p3_rho_ols.slope,
        speedup_24b_ph
    );
}
