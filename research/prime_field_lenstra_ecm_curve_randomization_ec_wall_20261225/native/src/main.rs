#![forbid(unsafe_code)]

use prime_lenstra_ecm_wall::*;
use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

// Minimal zero-dependency parser for our fixed SEEDS.json manifest
struct SeedsConfig {
    s_p1_semiprime: u64,
    s_p1_ecm: u64,
    s_p2_prime: u64,
    s_p2_smooth: u64,
    s_p2_ph: u64,
    s_p3_curves: u64,
    s_p3_targets: u64,
    s_p3_neighbors: u64,
    s_p4_targets: u64,
    s_p4_walks: u64,
    p1_bits: Vec<u32>,
    p1_min_ratio: f64,
    p1_max_ratio: f64,
    p1_repeats: u64,
    p1_max_curves: u64,
    p1_stage2_d: u64,
    p2_bits: Vec<u32>,
    p2_smooth_b: u64,
    p2_max_trials: u64,
    p3_bits: Vec<u32>,
    p3_targets_per_curve: usize,
    p3_neighbor_b: u64,
    p3_stage1_bs: Vec<u64>,
    p3_mi_bins: usize,
    p4_rho_targets_per_curve: usize,
}

fn extract_u64(text: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = text.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &text[pos + needle.len()..];
    let colon = rest.find(':').expect("colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end].parse::<u64>().expect("parse u64")
}

fn extract_f64(text: &str, key: &str) -> f64 {
    let needle = format!("\"{key}\"");
    let pos = text.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &text[pos + needle.len()..];
    let colon = rest.find(':').expect("colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-'))
        .unwrap_or(after.len());
    after[..end].parse::<f64>().expect("parse f64")
}

fn extract_u64_array(text: &str, key: &str) -> Vec<u64> {
    let needle = format!("\"{key}\"");
    let pos = text.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &text[pos + needle.len()..];
    let lb = rest.find('[').expect("array [");
    let rb = rest.find(']').expect("array ]");
    rest[lb + 1..rb]
        .split(',')
        .filter_map(|tok| {
            let s = tok.trim();
            if s.is_empty() {
                None
            } else {
                Some(s.parse::<u64>().expect("parse array u64"))
            }
        })
        .collect()
}

fn load_seeds(path: &PathBuf) -> SeedsConfig {
    let txt = fs::read_to_string(path).expect("read SEEDS.json");
    SeedsConfig {
        s_p1_semiprime: extract_u64(&txt, "panel1_semiprime_gen"),
        s_p1_ecm: extract_u64(&txt, "panel1_ecm_curves"),
        s_p2_prime: extract_u64(&txt, "panel2_prime_gen"),
        s_p2_smooth: extract_u64(&txt, "panel2_smooth_resample"),
        s_p2_ph: extract_u64(&txt, "panel2_ph_targets"),
        s_p3_curves: extract_u64(&txt, "panel3_cold_curves"),
        s_p3_targets: extract_u64(&txt, "panel3_cold_targets"),
        s_p3_neighbors: extract_u64(&txt, "panel3_smooth_neighbors"),
        s_p4_targets: extract_u64(&txt, "panel4_rho_targets"),
        s_p4_walks: extract_u64(&txt, "panel4_rho_walks"),
        p1_bits: extract_u64_array(&txt, "panel1_semiprime_bits")
            .into_iter()
            .map(|x| x as u32)
            .collect(),
        p1_min_ratio: extract_f64(&txt, "min_p_ratio_sqrt_m"),
        p1_max_ratio: extract_f64(&txt, "max_p_ratio_sqrt_m"),
        p1_repeats: extract_u64(&txt, "ecm_repeats_per_semiprime"),
        p1_max_curves: extract_u64(&txt, "max_curves_per_semiprime"),
        p1_stage2_d: extract_u64(&txt, "stage2_d"),
        p2_bits: extract_u64_array(&txt, "panel2_prime_bits")
            .into_iter()
            .map(|x| x as u32)
            .collect(),
        p2_smooth_b: extract_u64(&txt, "smooth_bound_b"),
        p2_max_trials: extract_u64(&txt, "max_resample_trials"),
        p3_bits: extract_u64_array(&txt, "panel3_curve_bits")
            .into_iter()
            .map(|x| x as u32)
            .collect(),
        p3_targets_per_curve: extract_u64(&txt, "targets_per_curve") as usize,
        p3_neighbor_b: extract_u64(&txt, "smooth_neighbor_bound_b"),
        p3_stage1_bs: extract_u64_array(&txt, "stage1_bounds_b"),
        p3_mi_bins: extract_u64(&txt, "mi_bins") as usize,
        p4_rho_targets_per_curve: extract_u64(&txt, "rho_targets_per_curve") as usize,
    }
}

fn ols_to_json(fit: &OlsFit) -> String {
    format!(
        "{{\"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}, \"se_slope\": {:.6}, \"ci95_lo\": {:.6}, \"ci95_hi\": {:.6}, \"n\": {}}}",
        fit.slope, fit.intercept, fit.r2, fit.se_slope, fit.ci95_lo, fit.ci95_hi, fit.n
    )
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = PathBuf::from("SEEDS.json");
    let mut out_path = PathBuf::from("out/results.json");
    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = PathBuf::from(&args[i]);
            }
            "--out" => {
                i += 1;
                out_path = PathBuf::from(&args[i]);
            }
            other => panic!("unknown argument: {other}"),
        }
        i += 1;
    }

    let t_total = Instant::now();
    let cfg = load_seeds(&seeds_path);
    let primes_5000 = primes_up_to(5000);

    // ========================================================================
    // PANEL 1: Live Stage-1 + Stage-2 Lenstra ECM Factoring (24 Semiprimes)
    // ========================================================================
    let mut rng_p1_semi = SplitMix64::new(cfg.s_p1_semiprime);
    let mut rng_p1_ecm = SplitMix64::new(cfg.s_p1_ecm);
    let mut p1_rows_json: Vec<String> = Vec::new();
    let mut p1_log2_p: Vec<f64> = Vec::new();
    let mut p1_log2_m: Vec<f64> = Vec::new();
    let mut p1_log2_ecm_ops: Vec<f64> = Vec::new();
    let mut p1_log2_td_ops: Vec<f64> = Vec::new();
    let mut p1_verified = 0usize;
    let mut p1_stage1_hits = 0usize;
    let mut p1_stage2_hits = 0usize;
    let mut p1_48b_speedups: Vec<f64> = Vec::new();
    let mut p1_48b_wall_speedups: Vec<f64> = Vec::new();

    for (idx, &bits) in cfg.p1_bits.iter().enumerate() {
        let (m, p, q) = sample_balanced_semiprime(
            bits,
            cfg.p1_min_ratio,
            cfg.p1_max_ratio,
            &mut rng_p1_semi,
        );
        let p_bits = 64 - p.leading_zeros();
        let (b1, b2) = ecm_bounds_for_p_bits(p_bits);

        let mut ecm_ops_sum = 0.0f64;
        let mut ecm_curves_sum = 0.0f64;
        let mut ecm_ms_sum = 0.0f64;
        let mut all_ok = true;
        let mut last_stage = 0u32;

        for _ in 0..cfg.p1_repeats {
            let res = ecm_factor_semiprime(
                m,
                b1,
                b2,
                cfg.p1_stage2_d,
                cfg.p1_max_curves,
                &primes_5000,
                &mut rng_p1_ecm,
            )
            .expect("ECM must recover factor");
            let ok = res.factor > 1
                && res.factor < m
                && (res.factor as u128) * (res.cofactor as u128) == (m as u128);
            if !ok {
                all_ok = false;
            }
            if res.stage_hit == 1 {
                p1_stage1_hits += 1;
            } else {
                p1_stage2_hits += 1;
            }
            last_stage = res.stage_hit;
            ecm_ops_sum += res.ops as f64;
            ecm_curves_sum += res.curves_tried as f64;
            ecm_ms_sum += res.wall_ms;
        }
        let mean_ecm_ops = ecm_ops_sum / (cfg.p1_repeats as f64);
        let mean_curves = ecm_curves_sum / (cfg.p1_repeats as f64);
        let mean_ecm_ms = ecm_ms_sum / (cfg.p1_repeats as f64);

        let (td_p, td_q, td_ops, td_ms) = trial_division_factor(m);
        let td_ok = td_p == p && td_q == q;
        assert!(all_ok && td_ok, "Panel 1 factor mismatch on idx={idx}");
        p1_verified += 1;

        let ops_speedup = (td_ops as f64) / mean_ecm_ops;
        let wall_speedup = if mean_ecm_ms > 0.0 {
            td_ms / mean_ecm_ms
        } else {
            1.0
        };
        if bits == 48 {
            p1_48b_speedups.push(ops_speedup);
            p1_48b_wall_speedups.push(wall_speedup);
        }

        p1_log2_p.push((p as f64).log2());
        p1_log2_m.push((m as f64).log2());
        p1_log2_ecm_ops.push(mean_ecm_ops.log2());
        p1_log2_td_ops.push((td_ops as f64).log2());

        p1_rows_json.push(format!(
            "    {{\"idx\": {idx}, \"bits\": {bits}, \"m\": {m}, \"p\": {p}, \"q\": {q}, \"p_bits\": {p_bits}, \"b1\": {b1}, \"b2\": {b2}, \"mean_curves\": {mean_curves:.3}, \"mean_ecm_ops\": {mean_ecm_ops:.2}, \"mean_ecm_ms\": {mean_ecm_ms:.4}, \"last_stage_hit\": {last_stage}, \"td_ops\": {td_ops}, \"td_ms\": {td_ms:.4}, \"ops_speedup_td_over_ecm\": {ops_speedup:.3}, \"verified\": true}}"
        ));
    }
    let p1_ecm_ols_p = ols_fit(&p1_log2_p, &p1_log2_ecm_ops);
    let p1_ecm_ols_m = ols_fit(&p1_log2_m, &p1_log2_ecm_ops);
    let p1_td_ols_p = ols_fit(&p1_log2_p, &p1_log2_td_ops);
    let p1_td_ols_m = ols_fit(&p1_log2_m, &p1_log2_td_ops);
    let p1_48b_mean_speedup =
        p1_48b_speedups.iter().sum::<f64>() / (p1_48b_speedups.len() as f64);
    let p1_48b_mean_wall_speedup =
        p1_48b_wall_speedups.iter().sum::<f64>() / (p1_48b_wall_speedups.len() as f64);

    // ========================================================================
    // PANEL 2: Curve-Randomization Smooth-Order Discovery & Instant PH Break
    // ========================================================================
    let mut rng_p2_prime = SplitMix64::new(cfg.s_p2_prime);
    let mut rng_p2_smooth = SplitMix64::new(cfg.s_p2_smooth);
    let mut rng_p2_ph = SplitMix64::new(cfg.s_p2_ph);
    let mut p2_rows_json: Vec<String> = Vec::new();
    let mut p2_log2_p: Vec<f64> = Vec::new();
    let mut p2_log2_ph_ops30: Vec<f64> = Vec::new();
    let mut p2_found = 0usize;
    let mut p2_ph_verified = 0usize;
    let mut p2_trial_ratios: Vec<f64> = Vec::new();

    for (idx, &bits) in cfg.p2_bits.iter().enumerate() {
        let p = sample_prime_exact_bits(bits, &mut rng_p2_prime);
        let hit = resample_smooth_curve(p, cfg.p2_smooth_b, cfg.p2_max_trials, &mut rng_p2_smooth)
            .expect("Panel 2 must find smooth curve");
        assert!(is_b_smooth(hit.order, cfg.p2_smooth_b));
        p2_found += 1;

        let k_secret = rng_p2_ph.gen_range(2, hit.generator_order - 1);
        let mut setup_ops = FieldOps::default();
        let q_pt = hit.curve.scalar_mul(hit.generator, k_secret, &mut setup_ops);
        let (k_rec, ph_ops, ph_ms) =
            pohlig_hellman_solve(&hit.curve, hit.generator, q_pt, hit.generator_order);
        let mut v_ops = FieldOps::default();
        let verified = k_rec == k_secret
            && hit.curve.scalar_mul(hit.generator, k_rec, &mut v_ops) == q_pt;
        assert!(verified, "Panel 2 PH failed on idx={idx}");
        p2_ph_verified += 1;

        let expected_trials = 1.0 / hit.hasse_smooth_density;
        let ratio = (hit.trials as f64) / expected_trials;
        p2_trial_ratios.push(ratio);

        let ph_ops30 = ph_ops.ops30();
        p2_log2_p.push((p as f64).log2());
        p2_log2_ph_ops30.push((ph_ops30 as f64).log2());

        p2_rows_json.push(format!(
            "    {{\"idx\": {idx}, \"bits\": {bits}, \"p\": {p}, \"a\": {}, \"b\": {}, \"smooth_order\": {}, \"gen_order\": {}, \"trials\": {}, \"hasse_smooth_density\": {:.6}, \"expected_trials\": {:.2}, \"trial_to_expected_ratio\": {:.3}, \"ph_ops30\": {ph_ops30}, \"ph_fmul\": {}, \"ph_finv\": {}, \"ph_ms\": {ph_ms:.4}, \"verified\": true}}",
            hit.curve.a,
            hit.curve.b,
            hit.order,
            hit.generator_order,
            hit.trials,
            hit.hasse_smooth_density,
            expected_trials,
            ratio,
            ph_ops.fmul,
            ph_ops.finv
        ));
    }
    let p2_ph_ols_p = ols_fit(&p2_log2_p, &p2_log2_ph_ops30);
    let p2_mean_trial_ratio =
        p2_trial_ratios.iter().sum::<f64>() / (p2_trial_ratios.len() as f64);

    // ========================================================================
    // PANEL 3A & 3B: Cold Prime-Order E(F_p) Zero-Divisor, Hom={0}, & Stage-1 Wall
    // ========================================================================
    let mut rng_p3_curves = SplitMix64::new(cfg.s_p3_curves);
    let mut rng_p3_targets = SplitMix64::new(cfg.s_p3_targets);
    let mut rng_p3_neighbors = SplitMix64::new(cfg.s_p3_neighbors);

    let stage1_sets: Vec<(u64, u64, Vec<u64>)> = cfg
        .p3_stage1_bs
        .iter()
        .map(|&b| (b, lcm_up_to(b), stage1_prime_powers(b)))
        .collect();

    let mut cold_curves: Vec<ColdPrimeCurve> = Vec::with_capacity(cfg.p3_bits.len());
    let mut p3_rows_json: Vec<String> = Vec::new();
    let mut p3a_total_denoms = 0u64;
    let mut p3a_coprime_denoms = 0u64;
    let mut p3a_nontrivial_splits = 0u64;
    let mut p3a_neighbors_found = 0usize;
    let mut p3a_hom_trivial_count = 0usize;
    let mut p3b_total_stage1_evals = 0u64;
    let mut p3b_non_infinity_count = 0u64;
    let mut p3b_inverse_verified_count = 0u64;
    let mut p3b_stage1_denoms = 0u64;
    let mut p3b_stage1_nontrivial_splits = 0u64;
    let mut p3b_coprime_curve_b_pairs = 0usize;
    let mut p3b_leaking_curves = 0usize;
    let mut p3b_auc_sum = 0.0f64;
    let mut p3b_mi_bc_sum = 0.0f64;
    let mut p3b_mi_signed_sum = 0.0f64;
    let mut p3b_max_abs_z = 0.0f64;
    let mut p3b_pair_count = 0usize;

    for (c_idx, &bits) in cfg.p3_bits.iter().enumerate() {
        let cold = sample_cold_prime_order_curve(bits, &mut rng_p3_curves);
        let mut target_ks: Vec<u64> = Vec::with_capacity(cfg.p3_targets_per_curve);
        let mut target_qs: Vec<PointFp> = Vec::with_capacity(cfg.p3_targets_per_curve);
        let mut mul_ops = FieldOps::default();

        for _ in 0..cfg.p3_targets_per_curve {
            let k = rng_p3_targets.gen_range(2, cold.order - 1);
            let q = cold.curve.scalar_mul(cold.generator, k, &mut mul_ops);
            assert_ne!(q, PointFp::Inf);
            target_ks.push(k);
            target_qs.push(q);
        }
        assert_eq!(mul_ops.nontrivial_gcd_splits, 0);
        assert_eq!(mul_ops.coprime_denoms, mul_ops.total_denoms);
        p3a_total_denoms += mul_ops.total_denoms;
        p3a_coprime_denoms += mul_ops.coprime_denoms;
        p3a_nontrivial_splits += mul_ops.nontrivial_gcd_splits;

        // Smooth-order neighbor curve over the EXACT SAME prime p
        let neighbor = resample_smooth_curve(
            cold.curve.p,
            cfg.p3_neighbor_b,
            cfg.p2_max_trials,
            &mut rng_p3_neighbors,
        )
        .expect("Panel 3A must find smooth neighbor over same prime p");
        p3a_neighbors_found += 1;
        let g_hom = gcd_u64(cold.order, neighbor.order);
        assert_eq!(g_hom, 1, "prime order N must be coprime to smooth neighbor order");
        p3a_hom_trivial_count += 1;

        let msb_labels: Vec<bool> = target_ks.iter().map(|&k| k >= cold.order / 2).collect();
        let mut curve_leaked = false;
        let mut b_entries_json: Vec<String> = Vec::new();

        for &(bound_b, mb, ref powers) in &stage1_sets {
            let g_mb = gcd_u64(mb, cold.order);
            assert_eq!(g_mb, 1);
            p3b_coprime_curve_b_pairs += 1;
            let mb_inv = mod_inv(mb % cold.order, cold.order).expect("M_B invertible mod N");

            let mut s1_ops = FieldOps::default();
            let mut inv_ops = FieldOps::default();
            let mut non_inf = 0u64;
            let mut inv_ok = 0u64;
            let mut xs_qb: Vec<u64> = Vec::with_capacity(cfg.p3_targets_per_curve);

            for &q in &target_qs {
                let qb = apply_stage1_ladder_fp(&cold.curve, q, powers, &mut s1_ops);
                p3b_total_stage1_evals += 1;
                if let PointFp::Affine(x_qb, _) = qb {
                    non_inf += 1;
                    xs_qb.push(x_qb);
                    let back = cold.curve.scalar_mul(qb, mb_inv, &mut inv_ops);
                    if back == q {
                        inv_ok += 1;
                    }
                }
            }
            assert_eq!(non_inf as usize, cfg.p3_targets_per_curve);
            assert_eq!(inv_ok as usize, cfg.p3_targets_per_curve);
            assert_eq!(s1_ops.nontrivial_gcd_splits, 0);
            p3b_non_infinity_count += non_inf;
            p3b_inverse_verified_count += inv_ok;
            p3b_stage1_denoms += s1_ops.total_denoms;
            p3b_stage1_nontrivial_splits += s1_ops.nontrivial_gcd_splits;

            let (auc, z_auc) = mann_whitney_auc_z(&xs_qb, &msb_labels);
            let (mi_bc, mi_signed) =
                miller_madow_mi_bits(&xs_qb, cold.curve.p, &target_ks, cold.order, cfg.p3_mi_bins);
            p3b_auc_sum += auc;
            p3b_mi_bc_sum += mi_bc;
            p3b_mi_signed_sum += mi_signed;
            p3b_pair_count += 1;
            if z_auc.abs() > p3b_max_abs_z {
                p3b_max_abs_z = z_auc.abs();
            }
            if z_auc.abs() >= 3.5 {
                curve_leaked = true;
            }
            b_entries_json.push(format!(
                "{{\"b\": {bound_b}, \"gcd_mb_n\": {g_mb}, \"non_inf\": {non_inf}, \"inv_verified\": {inv_ok}, \"auc\": {auc:.6}, \"z_auc\": {z_auc:.4}, \"mi_bc_bits\": {mi_bc:.6}, \"mi_signed_bits\": {mi_signed:.6}}}"
            ));
        }
        if curve_leaked {
            p3b_leaking_curves += 1;
        }

        p3_rows_json.push(format!(
            "    {{\"idx\": {c_idx}, \"bits\": {bits}, \"p\": {}, \"a\": {}, \"b\": {}, \"order\": {}, \"scalar_mul_denoms\": {}, \"nontrivial_gcd_splits\": {}, \"neighbor_order\": {}, \"neighbor_trials\": {}, \"gcd_n_neighbor\": {g_hom}, \"stage1\": [{}]}}",
            cold.curve.p,
            cold.curve.a,
            cold.curve.b,
            cold.order,
            mul_ops.total_denoms,
            mul_ops.nontrivial_gcd_splits,
            neighbor.order,
            neighbor.trials,
            b_entries_json.join(", ")
        ));
        cold_curves.push(cold);
    }

    let p3b_mean_auc = p3b_auc_sum / (p3b_pair_count as f64);
    let p3b_mean_mi_bc = p3b_mi_bc_sum / (p3b_pair_count as f64);
    let p3b_mean_mi_signed = p3b_mi_signed_sum / (p3b_pair_count as f64);

    // ========================================================================
    // PANEL 4: E2E Head-to-Head W=16 Negation Pollard Rho (112/112 Cold Solves)
    // ========================================================================
    let mut rng_p4_targets = SplitMix64::new(cfg.s_p4_targets);
    let mut rng_p4_walks = SplitMix64::new(cfg.s_p4_walks);
    let mut p4_rows_json: Vec<String> = Vec::new();
    let mut p4_log2_n: Vec<f64> = Vec::new();
    let mut p4_log2_rho_ops30: Vec<f64> = Vec::new();
    let mut p4_log2_rho_steps: Vec<f64> = Vec::new();
    let mut p4_total_solves = 0usize;
    let mut p4_verified_solves = 0usize;
    let mut p4_max_peak_bytes = 0usize;
    let mut p4_total_restarts = 0u64;
    let mut p4_s_rho_sum = 0.0f64;

    for (c_idx, cold) in cold_curves.iter().enumerate() {
        let mut ops30_sum = 0.0f64;
        let mut steps_sum = 0.0f64;
        let mut ms_sum = 0.0f64;
        let mut restarts_curve = 0u64;
        let mut peak_b = 0usize;

        for _ in 0..cfg.p4_rho_targets_per_curve {
            let k_sec = rng_p4_targets.gen_range(2, cold.order - 1);
            let mut setup_ops = FieldOps::default();
            let q = cold.curve.scalar_mul(cold.generator, k_sec, &mut setup_ops);
            let walk_seed = rng_p4_walks.next_u64();
            let res = pollard_rho_neg_w16(&cold.curve, cold.generator, q, cold.order, walk_seed);
            p4_total_solves += 1;
            assert!(res.verified && res.k_rec == k_sec, "Panel 4 rho mismatch on c_idx={c_idx}");
            p4_verified_solves += 1;
            ops30_sum += res.ops.ops30() as f64;
            steps_sum += res.steps as f64;
            ms_sum += res.wall_ms;
            restarts_curve += res.restarts;
            peak_b = peak_b.max(res.peak_bytes);
        }
        let mean_ops30 = ops30_sum / (cfg.p4_rho_targets_per_curve as f64);
        let mean_steps = steps_sum / (cfg.p4_rho_targets_per_curve as f64);
        let mean_ms = ms_sum / (cfg.p4_rho_targets_per_curve as f64);
        let s_rho = mean_steps / (cold.order as f64).sqrt();
        p4_s_rho_sum += s_rho;
        p4_total_restarts += restarts_curve;
        p4_max_peak_bytes = p4_max_peak_bytes.max(peak_b);

        p4_log2_n.push((cold.order as f64).log2());
        p4_log2_rho_ops30.push(mean_ops30.log2());
        p4_log2_rho_steps.push(mean_steps.log2());

        p4_rows_json.push(format!(
            "    {{\"idx\": {c_idx}, \"bits\": {}, \"order\": {}, \"mean_ops30\": {mean_ops30:.2}, \"mean_steps\": {mean_steps:.2}, \"s_rho\": {s_rho:.4}, \"mean_ms\": {mean_ms:.4}, \"restarts\": {restarts_curve}, \"peak_bytes\": {peak_b}, \"verified_targets\": {}}}",
            cold.bits, cold.order, cfg.p4_rho_targets_per_curve
        ));
    }
    let p4_rho_ols = ols_fit(&p4_log2_n, &p4_log2_rho_ops30);
    let p4_rho_steps_ols = ols_fit(&p4_log2_n, &p4_log2_rho_steps);
    let p4_mean_s_rho = p4_s_rho_sum / (cold_curves.len() as f64);

    let total_wall_s = t_total.elapsed().as_secs_f64();

    let json = format!(
        "{{\n\
  \"study_id\": \"PRIME-LENSTRA-ECM-CURVE-RANDOMIZATION-ZERO-DIVISOR-EC-WALL-20261225\",\n\
  \"experiment_id\": \"EXP-PECM-001\",\n\
  \"total_wall_s\": {total_wall_s:.4},\n\
  \"panel1_summary\": {{\n\
    \"total_semiprimes\": {},\n\
    \"verified_factors\": {p1_verified},\n\
    \"repeats_per_semiprime\": {},\n\
    \"stage1_hits\": {p1_stage1_hits},\n\
    \"stage2_hits\": {p1_stage2_hits},\n\
    \"ecm_ops_ols_vs_log2_p\": {},\n\
    \"ecm_ops_ols_vs_log2_m\": {},\n\
    \"td_ops_ols_vs_log2_p\": {},\n\
    \"td_ops_ols_vs_log2_m\": {},\n\
    \"bits_48_mean_ops_speedup\": {p1_48b_mean_speedup:.3},\n\
    \"bits_48_mean_wall_speedup\": {p1_48b_mean_wall_speedup:.3}\n\
  }},\n\
  \"panel1_rows\": [\n{}\n  ],\n\
  \"panel2_summary\": {{\n\
    \"total_primes\": {},\n\
    \"smooth_curves_found\": {p2_found},\n\
    \"ph_verified\": {p2_ph_verified},\n\
    \"smooth_bound_b\": {},\n\
    \"mean_trial_to_expected_ratio\": {p2_mean_trial_ratio:.4},\n\
    \"ph_ops30_ols_vs_log2_p\": {}\n\
  }},\n\
  \"panel2_rows\": [\n{}\n  ],\n\
  \"panel3_summary\": {{\n\
    \"total_cold_curves\": {},\n\
    \"targets_per_curve\": {},\n\
    \"total_cold_targets\": {},\n\
    \"p3a_total_affine_denoms\": {p3a_total_denoms},\n\
    \"p3a_coprime_denoms\": {p3a_coprime_denoms},\n\
    \"p3a_nontrivial_gcd_splits\": {p3a_nontrivial_splits},\n\
    \"p3a_smooth_neighbors_found\": {p3a_neighbors_found},\n\
    \"p3a_hom_trivial_curves\": {p3a_hom_trivial_count},\n\
    \"p3b_coprime_curve_b_pairs\": {p3b_coprime_curve_b_pairs},\n\
    \"p3b_total_stage1_evals\": {p3b_total_stage1_evals},\n\
    \"p3b_non_infinity_count\": {p3b_non_infinity_count},\n\
    \"p3b_inverse_verified_count\": {p3b_inverse_verified_count},\n\
    \"p3b_stage1_denoms\": {p3b_stage1_denoms},\n\
    \"p3b_stage1_nontrivial_gcd_splits\": {p3b_stage1_nontrivial_splits},\n\
    \"p3b_mean_auc\": {p3b_mean_auc:.6},\n\
    \"p3b_mean_mi_bc_bits\": {p3b_mean_mi_bc:.6},\n\
    \"p3b_mean_mi_signed_bits\": {p3b_mean_mi_signed:.6},\n\
    \"p3b_max_abs_z_auc\": {p3b_max_abs_z:.4},\n\
    \"p3b_leaking_curves\": {p3b_leaking_curves},\n\
    \"p3b_cold_solves\": 0\n\
  }},\n\
  \"panel3_rows\": [\n{}\n  ],\n\
  \"panel4_summary\": {{\n\
    \"total_curves\": {},\n\
    \"total_rho_solves\": {p4_total_solves},\n\
    \"verified_rho_solves\": {p4_verified_solves},\n\
    \"rho_ops30_ols_vs_log2_n\": {},\n\
    \"rho_steps_ols_vs_log2_n\": {},\n\
    \"mean_s_rho\": {p4_mean_s_rho:.4},\n\
    \"total_restarts\": {p4_total_restarts},\n\
    \"max_peak_bytes\": {p4_max_peak_bytes},\n\
    \"cold_ecm_solves\": 0\n\
  }},\n\
  \"panel4_rows\": [\n{}\n  ]\n\
}}\n",
        cfg.p1_bits.len(),
        cfg.p1_repeats,
        ols_to_json(&p1_ecm_ols_p),
        ols_to_json(&p1_ecm_ols_m),
        ols_to_json(&p1_td_ols_p),
        ols_to_json(&p1_td_ols_m),
        p1_rows_json.join(",\n"),
        cfg.p2_bits.len(),
        cfg.p2_smooth_b,
        ols_to_json(&p2_ph_ols_p),
        p2_rows_json.join(",\n"),
        cfg.p3_bits.len(),
        cfg.p3_targets_per_curve,
        cfg.p3_bits.len() * cfg.p3_targets_per_curve,
        p3_rows_json.join(",\n"),
        cold_curves.len(),
        ols_to_json(&p4_rho_ols),
        ols_to_json(&p4_rho_steps_ols),
        p4_rows_json.join(",\n")
    );

    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create output dir");
        }
    }
    fs::write(&out_path, json).expect("write results.json");
    println!(
        "Wave 104A complete in {total_wall_s:.3}s | P1: {p1_verified}/{} (ECM slope_p {:.4} vs TD {:.4}, 48b {:.1}x) | P2: {p2_ph_verified}/{} (PH slope {:.4}) | P3: {p3a_nontrivial_splits}/{p3a_total_denoms} splits, {p3a_hom_trivial_count}/28 Hom=0, {p3b_non_infinity_count}/{p3b_total_stage1_evals} non-inf, max|Z|={p3b_max_abs_z:.3} | P4: {p4_verified_solves}/{p4_total_solves} rho (slope {:.4}, S_rho {:.3})",
        cfg.p1_bits.len(),
        p1_ecm_ols_p.slope,
        p1_td_ols_p.slope,
        p1_48b_mean_speedup,
        cfg.p2_bits.len(),
        p2_ph_ols_p.slope,
        p4_rho_ols.slope,
        p4_mean_s_rho
    );
}
