#![forbid(unsafe_code)]
//! Wave 70D (`PRIME-DIOPHANTINE-WIENER-RATIONAL-SCALAR-20261225`):
//! Diophantine approximation, Wiener continued fractions, and rational-scalar `[b]Q == [a]G`
//! ECDLP obstruction probe on prime-order `E(F_p)`.

mod arith;
mod cf;
mod ec;
mod solvers;

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use arith::{
    JsonVal, SplitMix64, gcd_u64, gcd_u128, iroot4_u64, iroot4_u128, isqrt_u64, mod_inv_u64,
    mod_inv_u128, mul_mod_u64, ols_fit, parse_json, sample_prime_bits,
};
use cf::{exact_dirichlet_min_box, legendre_cf_recover, probe_observable_cf, wiener_rsa_recover};
use ec::{Curve, Point, generate_prime_order_curve};
use solvers::{solve_classic_bsgs_neg, solve_pollard_rho_w16_neg, solve_rational_mitm};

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
            other => panic!("unknown argument: {other}"),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty(), "--seeds is required");
    assert!(!out_path.is_empty(), "--out is required");

    let t0 = Instant::now();
    let seeds_src = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");
    let cfg = parse_json(&seeds_src);
    let root = cfg.as_obj();
    let streams = root["streams"].as_obj();

    let mut rng_p1a_leg = SplitMix64::new(streams["panel1a_legendre_instances"].as_u64());
    let mut rng_p1a_rsa = SplitMix64::new(streams["panel1a_rsa_wiener_instances"].as_u64());
    let mut rng_p1b_curve = SplitMix64::new(streams["panel1b_curve_gen"].as_u64());
    let mut rng_p1b_sc = SplitMix64::new(streams["panel1b_planted_scalars"].as_u64());
    let mut rng_p1b_rho = SplitMix64::new(streams["panel1b_rho_walks"].as_u64());
    let mut rng_p2_curve = SplitMix64::new(streams["panel2_curve_gen"].as_u64());
    let mut rng_p2a_sc = SplitMix64::new(streams["panel2a_cold_scalars"].as_u64());
    let mut rng_p2b_tgt = SplitMix64::new(streams["panel2b_cf_targets"].as_u64());
    let mut rng_p3_curve = SplitMix64::new(streams["panel3_curve_gen"].as_u64());
    let mut rng_p3_tgt = SplitMix64::new(streams["panel3_cold_targets"].as_u64());
    let mut rng_p3_rho = SplitMix64::new(streams["panel3_rho_walks"].as_u64());

    // =========================================================================
    // PANEL 1A: Exact Wiener / Legendre Continued-Fraction Positive Controls
    // =========================================================================
    let p1a_bits: Vec<u32> = root["panel1a_bit_schedule"]
        .as_arr()
        .iter()
        .map(|v| v.as_u64() as u32)
        .collect();
    let p1a_params = root["panel1a_params"].as_obj();
    let leg_per_bits = p1a_params["legendre_instances_per_bits"].as_u64() as usize;
    let rsa_per_bits = p1a_params["rsa_wiener_instances_per_bits"].as_u64() as usize;

    let mut p1a_rows_json = Vec::new();
    let mut p1a_total = 0usize;
    let mut p1a_recovered = 0usize;
    let mut p1a_leg_recovered = 0usize;
    let mut p1a_rsa_recovered = 0usize;
    let mut p1a_max_hit_step = 0usize;
    let mut p1a_sum_hit_step = 0usize;
    let mut p1a_max_hit_step_48b = 0usize;

    for &bits in &p1a_bits {
        // 1A(i): Legendre rational approximations |u/N - a/b| < 1/(2 b^2)
        for idx in 0..leg_per_bits {
            let n = sample_prime_bits(&mut rng_p1a_leg, bits) as u128;
            let b_max = (iroot4_u128(n) / 2).max(3);
            let (a, b) = loop {
                let b_cand = rng_p1a_leg.gen_inclusive_u64(2, b_max as u64) as u128;
                let a_cand = rng_p1a_leg.gen_inclusive_u64(1, (b_cand - 1) as u64) as u128;
                if gcd_u128(a_cand, b_cand) == 1 {
                    break (a_cand, b_cand);
                }
            };
            // u = round(a * N / b), so |u/N - a/b| <= 1/(2N) < 1/(2 b^2).
            let u = (a * n + b / 2) / b;
            let hit = legendre_cf_recover(u, n, a, b);
            p1a_total += 1;
            let ok = hit.is_some();
            let step = hit.unwrap_or(999);
            if ok {
                p1a_recovered += 1;
                p1a_leg_recovered += 1;
                p1a_max_hit_step = p1a_max_hit_step.max(step);
                p1a_sum_hit_step += step;
                if bits == 48 {
                    p1a_max_hit_step_48b = p1a_max_hit_step_48b.max(step);
                }
            }
            p1a_rows_json.push(format!(
                "{{\"kind\":\"legendre\",\"bits\":{},\"idx\":{},\"n\":{},\"a\":{},\"b\":{},\"u\":{},\"hit_step\":{},\"recovered\":{}}}",
                bits, idx, n, a, b, u, step, ok
            ));
        }

        // 1A(ii): Live small-d RSA Wiener attacks (d < N^{1/4}/3)
        let half_bits = bits / 2;
        for idx in 0..rsa_per_bits {
            let (p_rsa, q_rsa, n_rsa, phi, d, e) = loop {
                let p1 = sample_prime_bits(&mut rng_p1a_rsa, half_bits) as u128;
                let p2 = sample_prime_bits(&mut rng_p1a_rsa, half_bits) as u128;
                if p1 == p2 {
                    continue;
                }
                let (p_lo, p_hi) = if p1 < p2 { (p1, p2) } else { (p2, p1) };
                if p_hi >= 2 * p_lo {
                    continue;
                }
                let n_rsa = p_lo * p_hi;
                let phi = (p_lo - 1) * (p_hi - 1);
                let d_max = (iroot4_u128(n_rsa) / 3).saturating_sub(1).max(3);
                let mut found = None;
                for _ in 0..64 {
                    let d_cand = rng_p1a_rsa.gen_inclusive_u64(3, d_max as u64) as u128;
                    if gcd_u128(d_cand, phi) == 1
                        && let Some(e_cand) = mod_inv_u128(d_cand, phi)
                        && e_cand > 1
                    {
                        found = Some((p_lo, p_hi, n_rsa, phi, d_cand, e_cand));
                        break;
                    }
                }
                if let Some(tup) = found {
                    break tup;
                }
            };
            let rec = wiener_rsa_recover(n_rsa, e);
            p1a_total += 1;
            let (ok, step) = match rec {
                Some((d_rec, pr, qr, st, _tot)) => {
                    let exact = d_rec == d
                        && pr * qr == n_rsa
                        && ((e * d_rec) % phi) == 1
                        && pr == p_rsa
                        && qr == q_rsa;
                    (exact, st)
                }
                None => (false, 999),
            };
            if ok {
                p1a_recovered += 1;
                p1a_rsa_recovered += 1;
                p1a_max_hit_step = p1a_max_hit_step.max(step);
                p1a_sum_hit_step += step;
                if bits == 48 {
                    p1a_max_hit_step_48b = p1a_max_hit_step_48b.max(step);
                }
            }
            p1a_rows_json.push(format!(
                "{{\"kind\":\"rsa_wiener\",\"bits\":{},\"idx\":{},\"n\":{},\"d\":{},\"e\":{},\"hit_step\":{},\"recovered\":{}}}",
                bits, idx, n_rsa, d, e, step, ok
            ));
        }
    }

    // =========================================================================
    // PANEL 1B: Live O(N^{1/4}) Small-Ratio Rational-Scalar E(F_p) ECDLP (16..32b)
    // =========================================================================
    let p1b_bits: Vec<u32> = root["panel1b_bit_schedule"]
        .as_arr()
        .iter()
        .map(|v| v.as_u64() as u32)
        .collect();
    let p1b_targets_per_curve = root["panel1b_params"].as_obj()["planted_targets_per_curve"]
        .as_u64() as usize;

    let mut p1b_rows_json = Vec::new();
    let mut p1b_log_n = Vec::new();
    let mut p1b_log_mitm = Vec::new();
    let mut p1b_log_rho = Vec::new();
    let mut p1b_total = 0usize;
    let mut p1b_mitm_verified = 0usize;
    let mut p1b_rho_verified = 0usize;
    let mut p1b_speedup_28_sum = 0.0f64;
    let mut p1b_speedup_28_cnt = 0usize;
    let mut p1b_speedup_30_sum = 0.0f64;
    let mut p1b_speedup_30_cnt = 0usize;
    let mut p1b_speedup_32_sum = 0.0f64;
    let mut p1b_speedup_32_cnt = 0usize;

    for (cid, &bits) in p1b_bits.iter().enumerate() {
        let curve = generate_prime_order_curve(&mut rng_p1b_curve, bits);
        let n = curve.order;
        let b_plant = iroot4_u64(n).max(2);

        for tid in 0..p1b_targets_per_curve {
            let (a_abs, a_neg, b_den, k) = loop {
                let b_cand = rng_p1b_sc.gen_inclusive_u64(1, b_plant);
                let a_cand = rng_p1b_sc.gen_inclusive_u64(1, b_plant);
                if gcd_u64(a_cand, b_cand) != 1 {
                    continue;
                }
                let neg = (rng_p1b_sc.next_u64() & 1) == 1;
                let a_mod = if neg { n - a_cand } else { a_cand };
                let b_inv = mod_inv_u64(b_cand, n).unwrap();
                let k_cand = mul_mod_u64(a_mod, b_inv, n);
                if k_cand > 0 && k_cand < n {
                    break (a_cand, neg, b_cand, k_cand);
                }
            };
            let mut gen_ops = 0u64;
            let q = curve.mul(k, curve.generator, &mut gen_ops);

            let res_mitm = solve_rational_mitm(&curve, q, b_plant);
            let res_rho = solve_pollard_rho_w16_neg(&curve, q, &mut rng_p1b_rho);

            p1b_total += 1;
            if res_mitm.verified && res_mitm.recovered == Some(k) {
                p1b_mitm_verified += 1;
            }
            if res_rho.verified && res_rho.recovered == Some(k) {
                p1b_rho_verified += 1;
            }
            let speedup = (res_rho.gops as f64) / (res_mitm.gops.max(1) as f64);
            p1b_log_n.push((n as f64).log2());
            p1b_log_mitm.push((res_mitm.gops as f64).log2());
            p1b_log_rho.push((res_rho.gops as f64).log2());

            match bits {
                28 => {
                    p1b_speedup_28_sum += speedup;
                    p1b_speedup_28_cnt += 1;
                }
                30 => {
                    p1b_speedup_30_sum += speedup;
                    p1b_speedup_30_cnt += 1;
                }
                32 => {
                    p1b_speedup_32_sum += speedup;
                    p1b_speedup_32_cnt += 1;
                }
                _ => {}
            }

            let a_signed: i64 = if a_neg { -(a_abs as i64) } else { a_abs as i64 };
            p1b_rows_json.push(format!(
                "{{\"curve_id\":{},\"bits\":{},\"target_id\":{},\"p\":{},\"order\":{},\"b_plant\":{},\"a\":{},\"b\":{},\"k\":{},\"mitm_gops\":{},\"mitm_verified\":{},\"rho_gops\":{},\"rho_verified\":{},\"rho_restarts\":{},\"speedup\":{:.4}}}",
                cid, bits, tid, curve.p, n, b_plant, a_signed, b_den, k,
                res_mitm.gops, res_mitm.verified, res_rho.gops, res_rho.verified, res_rho.restarts, speedup
            ));
        }
    }

    let p1b_mitm_ols = ols_fit(&p1b_log_n, &p1b_log_mitm);
    let p1b_rho_ols = ols_fit(&p1b_log_n, &p1b_log_rho);

    // =========================================================================
    // PANEL 2: Exact Dirichlet Minimal-Box Census M(k) & Observable CF Audit
    // =========================================================================
    let p2_bits: Vec<u32> = root["panel2_bit_schedule"]
        .as_arr()
        .iter()
        .map(|v| v.as_u64() as u32)
        .collect();
    let p2_params = root["panel2_params"].as_obj();
    let dirichlet_per_curve = p2_params["dirichlet_scalars_per_curve"].as_u64() as usize;
    let cf_targets_per_curve = p2_params["cf_targets_per_curve"].as_u64() as usize;
    let cdf_cs: Vec<f64> = p2_params["cdf_thresholds_c"]
        .as_arr()
        .iter()
        .map(JsonVal::as_f64)
        .collect();

    let p2_curves: Vec<Curve> = p2_bits
        .iter()
        .map(|&b| generate_prime_order_curve(&mut rng_p2_curve, b))
        .collect();

    let mut p2a_total = 0usize;
    let mut p2a_dirichlet_ok = 0usize;
    let mut p2a_ratios: Vec<f64> = Vec::with_capacity(p2_curves.len() * dirichlet_per_curve);
    let mut p2a_cdf_hits = vec![0usize; cdf_cs.len()];
    let mut p2a_cdf_ceil_sum = vec![0.0f64; cdf_cs.len()];
    let mut p2a_wiener_strict_24_28 = 0usize;
    let mut p2a_wiener_loose_24_28 = 0usize;
    let mut p2a_scalars_24_28 = 0usize;
    let mut p2a_wiener_strict_all = 0usize;
    let mut p2a_wiener_loose_all = 0usize;
    let mut p2a_expected_strict_24_28 = 0.0f64;
    let mut p2a_expected_loose_24_28 = 0.0f64;

    let mut p2_curve_rows_json = Vec::new();

    // Panel 2B accumulators
    let mut cf_hits = [0usize; 3]; // [x/p, y/p, (y/x)/p]
    let mut cf_exp = [0.0f64; 3];
    let mut cf_var = [0.0f64; 3];
    let mut cf_convs_total = [0usize; 3];
    let mut cf_targets_total = 0usize;

    for (cid, curve) in p2_curves.iter().enumerate() {
        let n = curve.order;
        let p = curve.p;
        let sq_n = isqrt_u64(n);
        let sq_nf = (n as f64).sqrt();
        let wiener_strict_b = iroot4_u64(n) / 3;
        let wiener_loose_b = iroot4_u64(n);

        // Panel 2A: exact Dirichlet minimal box on `dirichlet_per_curve` cold scalars
        let mut c_ratios = Vec::with_capacity(dirichlet_per_curve);
        let mut c_dir_ok = 0usize;
        let mut c_w_strict = 0usize;
        let mut c_w_loose = 0usize;
        for _ in 0..dirichlet_per_curve {
            let k = rng_p2a_sc.gen_inclusive_u64(1, n - 1);
            let (_a, _b, m_k) = exact_dirichlet_min_box(n, k);
            p2a_total += 1;
            if m_k <= sq_n {
                p2a_dirichlet_ok += 1;
                c_dir_ok += 1;
            }
            let ratio = (m_k as f64) / sq_nf;
            p2a_ratios.push(ratio);
            c_ratios.push(ratio);

            for (ci, &c_val) in cdf_cs.iter().enumerate() {
                let b_thresh = (c_val * sq_nf).floor() as u64;
                if m_k <= b_thresh {
                    p2a_cdf_hits[ci] += 1;
                }
                let ceil_prob = (((2 * b_thresh + 1) as f64).powi(2) / (n as f64)).min(1.0);
                p2a_cdf_ceil_sum[ci] += ceil_prob;
            }
            if m_k <= wiener_strict_b {
                p2a_wiener_strict_all += 1;
                c_w_strict += 1;
                if curve.bits >= 24 {
                    p2a_wiener_strict_24_28 += 1;
                }
            }
            if m_k <= wiener_loose_b {
                p2a_wiener_loose_all += 1;
                c_w_loose += 1;
                if curve.bits >= 24 {
                    p2a_wiener_loose_24_28 += 1;
                }
            }
            if curve.bits >= 24 {
                p2a_scalars_24_28 += 1;
            }
        }
        if curve.bits >= 24 {
            let factor = 12.0 / (std::f64::consts::PI * std::f64::consts::PI);
            p2a_expected_strict_24_28 += (dirichlet_per_curve as f64)
                * factor
                * ((wiener_strict_b as f64).powi(2) / (n as f64));
            p2a_expected_loose_24_28 += (dirichlet_per_curve as f64)
                * factor
                * ((wiener_loose_b as f64).powi(2) / (n as f64));
        }
        c_ratios.sort_by(|a, b| a.total_cmp(b));
        let c_med = c_ratios[c_ratios.len() / 2];

        // Panel 2B: observable continued fractions on `cf_targets_per_curve` cold targets
        let mut c_cf_hits = [0usize; 3];
        let mut c_cf_exp = [0.0f64; 3];
        for _ in 0..cf_targets_per_curve {
            let k = rng_p2b_tgt.gen_inclusive_u64(1, n - 1);
            let mut mops = 0u64;
            let q = curve.mul(k, curve.generator, &mut mops);
            let Point::Affine { x, y } = q else {
                unreachable!("0 < k < N on prime-order curve");
            };
            cf_targets_total += 1;
            let y_div_x = mod_inv_u64(x, p).map(|x_inv| mul_mod_u64(y, x_inv, p));
            let obs: [Option<u64>; 3] = [Some(x), Some(y), y_div_x];
            for ch in 0..3 {
                if let Some(num) = obs[ch] {
                    let st = probe_observable_cf(curve, curve.generator, q, num, p);
                    cf_convs_total[ch] += st.num_convergents;
                    let prob = ((st.unique_candidates as f64) / ((n - 1) as f64)).min(1.0);
                    cf_exp[ch] += prob;
                    cf_var[ch] += prob * (1.0 - prob);
                    c_cf_exp[ch] += prob;
                    if st.hit {
                        cf_hits[ch] += 1;
                        c_cf_hits[ch] += 1;
                    }
                }
            }
        }

        p2_curve_rows_json.push(format!(
            "{{\"curve_id\":{},\"bits\":{},\"p\":{},\"order\":{},\"dirichlet_ok\":{},\"median_m_over_sqrt_n\":{:.5},\"wiener_strict_hits\":{},\"wiener_loose_hits\":{},\"cf_hits_x\":{},\"cf_hits_y\":{},\"cf_hits_yx\":{},\"cf_exp_x\":{:.5},\"cf_exp_y\":{:.5},\"cf_exp_yx\":{:.5}}}",
            cid, curve.bits, p, n, c_dir_ok, c_med, c_w_strict, c_w_loose,
            c_cf_hits[0], c_cf_hits[1], c_cf_hits[2], c_cf_exp[0], c_cf_exp[1], c_cf_exp[2]
        ));
    }

    p2a_ratios.sort_by(|a, b| a.total_cmp(b));
    let p2a_median_ratio = p2a_ratios[p2a_ratios.len() / 2];
    let p2a_mean_ratio = p2a_ratios.iter().sum::<f64>() / (p2a_ratios.len() as f64);
    let p2a_max_ratio = *p2a_ratios.last().unwrap();

    let mut p2a_cdf_json = Vec::new();
    let mut p2a_all_below_ceil = true;
    for (ci, &c_val) in cdf_cs.iter().enumerate() {
        let emp = (p2a_cdf_hits[ci] as f64) / (p2a_total as f64);
        let ceil_avg = p2a_cdf_ceil_sum[ci] / (p2a_total as f64);
        let coprime_theory = if c_val < std::f64::consts::FRAC_1_SQRT_2 {
            (12.0 / (std::f64::consts::PI * std::f64::consts::PI)) * c_val * c_val
        } else {
            1.0
        };
        if emp > ceil_avg + 1e-12 {
            p2a_all_below_ceil = false;
        }
        p2a_cdf_json.push(format!(
            "{{\"c\":{:.2},\"hits\":{},\"empirical_prob\":{:.6},\"counting_ceiling\":{:.6},\"coprime_injective_theory\":{:.6},\"obeys_ceiling\":{}}}",
            c_val, p2a_cdf_hits[ci], emp, ceil_avg, coprime_theory, emp <= ceil_avg + 1e-12
        ));
    }

    let z_score = |h: usize, e: f64, v: f64| -> f64 {
        if v > 0.0 {
            ((h as f64) - e) / v.sqrt()
        } else {
            0.0
        }
    };
    let cf_z = [
        z_score(cf_hits[0], cf_exp[0], cf_var[0]),
        z_score(cf_hits[1], cf_exp[1], cf_var[1]),
        z_score(cf_hits[2], cf_exp[2], cf_var[2]),
    ];
    let cf_pooled_hits = cf_hits[0] + cf_hits[1] + cf_hits[2];
    let cf_pooled_exp = cf_exp[0] + cf_exp[1] + cf_exp[2];
    let cf_pooled_var = cf_var[0] + cf_var[1] + cf_var[2];
    let cf_pooled_z = z_score(cf_pooled_hits, cf_pooled_exp, cf_pooled_var);
    let cf_max_abs_z = cf_z
        .iter()
        .copied()
        .chain(std::iter::once(cf_pooled_z))
        .map(f64::abs)
        .fold(0.0f64, f64::max);

    // =========================================================================
    // PANEL 3: Live Cold Rational-Scalar Solver vs BSGS & O(1)-RAM W=16 Rho
    // =========================================================================
    let p3_bits: Vec<u32> = root["panel3_bit_schedule"]
        .as_arr()
        .iter()
        .map(|v| v.as_u64() as u32)
        .collect();
    let p3_targets_per_curve =
        root["panel3_params"].as_obj()["cold_targets_per_curve"].as_u64() as usize;

    let mut p3_rows_json = Vec::new();
    let mut p3_log_n = Vec::new();
    let mut p3_log_rat_gops = Vec::new();
    let mut p3_log_rat_ram = Vec::new();
    let mut p3_log_bsgs_gops = Vec::new();
    let mut p3_log_bsgs_ram = Vec::new();
    let mut p3_log_rho_gops = Vec::new();
    let mut p3_log_rho_ram = Vec::new();

    let mut p3_total = 0usize;
    let mut p3_rat_ver = 0usize;
    let mut p3_bsgs_ver = 0usize;
    let mut p3_rho_ver = 0usize;
    let mut p3_ablation_hits = 0usize;
    let mut p3_rho_restarts_total = 0usize;

    let mut p3_22b_rat_bytes_sum = 0u64;
    let mut p3_22b_rat_entries_sum = 0u64;
    let mut p3_22b_rho_bytes_sum = 0u64;
    let mut p3_22b_rho_entries_sum = 0u64;
    let mut p3_22b_rat_gops_sum = 0u64;
    let mut p3_22b_bsgs_gops_sum = 0u64;
    let mut p3_22b_rho_gops_sum = 0u64;
    let mut p3_22b_cnt = 0u64;

    for (cid, &bits) in p3_bits.iter().enumerate() {
        let curve = generate_prime_order_curve(&mut rng_p3_curve, bits);
        let n = curve.order;
        let b_cold = isqrt_u64(n) + 1; // ceil(sqrt(N)), Dirichlet guarantees 100% coverage
        let b_wiener = iroot4_u64(n).max(1);

        for tid in 0..p3_targets_per_curve {
            let k = rng_p3_tgt.gen_inclusive_u64(1, n - 1);
            let mut mops = 0u64;
            let q = curve.mul(k, curve.generator, &mut mops);

            let r_rat = solve_rational_mitm(&curve, q, b_cold);
            let r_bsgs = solve_classic_bsgs_neg(&curve, q);
            let r_rho = solve_pollard_rho_w16_neg(&curve, q, &mut rng_p3_rho);
            let r_abl = solve_rational_mitm(&curve, q, b_wiener);

            p3_total += 1;
            if r_rat.verified && r_rat.recovered == Some(k) {
                p3_rat_ver += 1;
            }
            if r_bsgs.verified && r_bsgs.recovered == Some(k) {
                p3_bsgs_ver += 1;
            }
            if r_rho.verified && r_rho.recovered == Some(k) {
                p3_rho_ver += 1;
            }
            if r_abl.verified && r_abl.recovered == Some(k) {
                p3_ablation_hits += 1;
            }
            p3_rho_restarts_total += r_rho.restarts;

            let ln = (n as f64).log2();
            p3_log_n.push(ln);
            p3_log_rat_gops.push((r_rat.gops as f64).log2());
            p3_log_rat_ram.push((r_rat.table_entries as f64).log2());
            p3_log_bsgs_gops.push((r_bsgs.gops as f64).log2());
            p3_log_bsgs_ram.push((r_bsgs.table_entries as f64).log2());
            p3_log_rho_gops.push((r_rho.gops as f64).log2());
            p3_log_rho_ram.push((r_rho.table_entries as f64).log2());

            if bits == 22 {
                p3_22b_rat_bytes_sum += r_rat.state_bytes as u64;
                p3_22b_rat_entries_sum += r_rat.table_entries as u64;
                p3_22b_rho_bytes_sum += r_rho.state_bytes as u64;
                p3_22b_rho_entries_sum += r_rho.table_entries as u64;
                p3_22b_rat_gops_sum += r_rat.gops;
                p3_22b_bsgs_gops_sum += r_bsgs.gops;
                p3_22b_rho_gops_sum += r_rho.gops;
                p3_22b_cnt += 1;
            }

            p3_rows_json.push(format!(
                "{{\"curve_id\":{},\"bits\":{},\"target_id\":{},\"p\":{},\"order\":{},\"k\":{},\"rat_gops\":{},\"rat_entries\":{},\"rat_bytes\":{},\"rat_verified\":{},\"bsgs_gops\":{},\"bsgs_entries\":{},\"bsgs_bytes\":{},\"bsgs_verified\":{},\"rho_gops\":{},\"rho_entries\":{},\"rho_bytes\":{},\"rho_restarts\":{},\"rho_verified\":{},\"wiener_ablation_hit\":{}}}",
                cid, bits, tid, curve.p, n, k,
                r_rat.gops, r_rat.table_entries, r_rat.state_bytes, r_rat.verified,
                r_bsgs.gops, r_bsgs.table_entries, r_bsgs.state_bytes, r_bsgs.verified,
                r_rho.gops, r_rho.table_entries, r_rho.state_bytes, r_rho.restarts, r_rho.verified,
                r_abl.verified
            ));
        }
    }

    let p3_rat_gops_ols = ols_fit(&p3_log_n, &p3_log_rat_gops);
    let p3_rat_ram_ols = ols_fit(&p3_log_n, &p3_log_rat_ram);
    let p3_bsgs_gops_ols = ols_fit(&p3_log_n, &p3_log_bsgs_gops);
    let p3_bsgs_ram_ols = ols_fit(&p3_log_n, &p3_log_bsgs_ram);
    let p3_rho_gops_ols = ols_fit(&p3_log_n, &p3_log_rho_gops);
    let p3_rho_ram_ols = ols_fit(&p3_log_n, &p3_log_rho_ram);

    let p3_22b_ram_bytes_ratio =
        (p3_22b_rat_bytes_sum as f64) / (p3_22b_rho_bytes_sum.max(1) as f64);
    let p3_22b_ram_entries_ratio =
        (p3_22b_rat_entries_sum as f64) / (p3_22b_rho_entries_sum.max(1) as f64);
    let p3_22b_rat_vs_bsgs_gops =
        (p3_22b_rat_gops_sum as f64) / (p3_22b_bsgs_gops_sum.max(1) as f64);
    let p3_22b_rat_vs_rho_gops =
        (p3_22b_rat_gops_sum as f64) / (p3_22b_rho_gops_sum.max(1) as f64);

    let wall_s = t0.elapsed().as_secs_f64();

    let p1b_sp28 = p1b_speedup_28_sum / (p1b_speedup_28_cnt.max(1) as f64);
    let p1b_sp30 = p1b_speedup_30_sum / (p1b_speedup_30_cnt.max(1) as f64);
    let p1b_sp32 = p1b_speedup_32_sum / (p1b_speedup_32_cnt.max(1) as f64);

    // Emit clean structured JSON report
    let json = format!(
        concat!(
            "{{\n",
            "  \"study_id\": \"{}\",\n",
            "  \"wall_s\": {:.6},\n",
            "  \"panel1a_summary\": {{\n",
            "    \"total_instances\": {},\n",
            "    \"recovered_total\": {},\n",
            "    \"legendre_recovered\": {},\n",
            "    \"rsa_wiener_recovered\": {},\n",
            "    \"max_hit_step\": {},\n",
            "    \"max_hit_step_48b\": {},\n",
            "    \"mean_hit_step\": {:.4}\n",
            "  }},\n",
            "  \"panel1b_summary\": {{\n",
            "    \"total_curves\": {},\n",
            "    \"total_targets\": {},\n",
            "    \"mitm_verified\": {},\n",
            "    \"rho_verified\": {},\n",
            "    \"mitm_gops_ols_slope\": {:.5},\n",
            "    \"mitm_gops_ols_ci95_lo\": {:.5},\n",
            "    \"mitm_gops_ols_ci95_hi\": {:.5},\n",
            "    \"mitm_gops_ols_r2\": {:.5},\n",
            "    \"rho_gops_ols_slope\": {:.5},\n",
            "    \"rho_gops_ols_ci95_lo\": {:.5},\n",
            "    \"rho_gops_ols_ci95_hi\": {:.5},\n",
            "    \"rho_gops_ols_r2\": {:.5},\n",
            "    \"mean_speedup_28b\": {:.3},\n",
            "    \"mean_speedup_30b\": {:.3},\n",
            "    \"mean_speedup_32b\": {:.3}\n",
            "  }},\n",
            "  \"panel2a_summary\": {{\n",
            "    \"total_curves\": {},\n",
            "    \"total_cold_scalars\": {},\n",
            "    \"dirichlet_bound_ok\": {},\n",
            "    \"all_cdf_obey_counting_ceiling\": {},\n",
            "    \"median_m_over_sqrt_n\": {:.6},\n",
            "    \"mean_m_over_sqrt_n\": {:.6},\n",
            "    \"max_m_over_sqrt_n\": {:.6},\n",
            "    \"scalars_24_28b\": {},\n",
            "    \"wiener_strict_hits_24_28b\": {},\n",
            "    \"wiener_strict_expected_24_28b\": {:.5},\n",
            "    \"wiener_loose_hits_24_28b\": {},\n",
            "    \"wiener_loose_expected_24_28b\": {:.5},\n",
            "    \"wiener_strict_hits_all\": {},\n",
            "    \"wiener_loose_hits_all\": {},\n",
            "    \"cdf\": [{}]\n",
            "  }},\n",
            "  \"panel2b_summary\": {{\n",
            "    \"total_curves\": {},\n",
            "    \"total_cold_targets\": {},\n",
            "    \"hits_x_over_p\": {},\n",
            "    \"expected_x_over_p\": {:.5},\n",
            "    \"z_x_over_p\": {:.4},\n",
            "    \"convergents_x_over_p\": {},\n",
            "    \"hits_y_over_p\": {},\n",
            "    \"expected_y_over_p\": {:.5},\n",
            "    \"z_y_over_p\": {:.4},\n",
            "    \"convergents_y_over_p\": {},\n",
            "    \"hits_y_div_x_over_p\": {},\n",
            "    \"expected_y_div_x_over_p\": {:.5},\n",
            "    \"z_y_div_x_over_p\": {:.4},\n",
            "    \"convergents_y_div_x_over_p\": {},\n",
            "    \"pooled_hits\": {},\n",
            "    \"pooled_expected\": {:.5},\n",
            "    \"pooled_z\": {:.4},\n",
            "    \"max_abs_z\": {:.4}\n",
            "  }},\n",
            "  \"panel3_summary\": {{\n",
            "    \"total_curves\": {},\n",
            "    \"total_cold_targets\": {},\n",
            "    \"total_verified_solves\": {},\n",
            "    \"rational_bsgs_verified\": {},\n",
            "    \"classic_bsgs_verified\": {},\n",
            "    \"pollard_rho_verified\": {},\n",
            "    \"pollard_rho_total_restarts\": {},\n",
            "    \"wiener_ablation_hits\": {},\n",
            "    \"wiener_ablation_fail_rate\": {:.5},\n",
            "    \"rational_gops_ols_slope\": {:.5},\n",
            "    \"rational_gops_ols_ci95_lo\": {:.5},\n",
            "    \"rational_gops_ols_ci95_hi\": {:.5},\n",
            "    \"rational_ram_ols_slope\": {:.5},\n",
            "    \"bsgs_gops_ols_slope\": {:.5},\n",
            "    \"bsgs_ram_ols_slope\": {:.5},\n",
            "    \"rho_gops_ols_slope\": {:.5},\n",
            "    \"rho_ram_ols_slope\": {:.5},\n",
            "    \"ram_bytes_ratio_22b_rat_over_rho\": {:.2},\n",
            "    \"ram_entries_ratio_22b_rat_over_rho\": {:.2},\n",
            "    \"gops_ratio_22b_rat_over_bsgs\": {:.4},\n",
            "    \"gops_ratio_22b_rat_over_rho\": {:.4},\n",
            "    \"mean_22b_rat_gops\": {:.2},\n",
            "    \"mean_22b_bsgs_gops\": {:.2},\n",
            "    \"mean_22b_rho_gops\": {:.2},\n",
            "    \"mean_22b_rat_bytes\": {:.1},\n",
            "    \"mean_22b_rho_bytes\": {:.1}\n",
            "  }},\n",
            "  \"panel1a_rows\": [{}],\n",
            "  \"panel1b_rows\": [{}],\n",
            "  \"panel2_curve_rows\": [{}],\n",
            "  \"panel3_rows\": [{}]\n",
            "}}\n"
        ),
        root["study_id"].as_str(),
        wall_s,
        p1a_total,
        p1a_recovered,
        p1a_leg_recovered,
        p1a_rsa_recovered,
        p1a_max_hit_step,
        p1a_max_hit_step_48b,
        (p1a_sum_hit_step as f64) / (p1a_recovered.max(1) as f64),
        p1b_bits.len(),
        p1b_total,
        p1b_mitm_verified,
        p1b_rho_verified,
        p1b_mitm_ols.slope,
        p1b_mitm_ols.ci95_lo,
        p1b_mitm_ols.ci95_hi,
        p1b_mitm_ols.r2,
        p1b_rho_ols.slope,
        p1b_rho_ols.ci95_lo,
        p1b_rho_ols.ci95_hi,
        p1b_rho_ols.r2,
        p1b_sp28,
        p1b_sp30,
        p1b_sp32,
        p2_curves.len(),
        p2a_total,
        p2a_dirichlet_ok,
        p2a_all_below_ceil,
        p2a_median_ratio,
        p2a_mean_ratio,
        p2a_max_ratio,
        p2a_scalars_24_28,
        p2a_wiener_strict_24_28,
        p2a_expected_strict_24_28,
        p2a_wiener_loose_24_28,
        p2a_expected_loose_24_28,
        p2a_wiener_strict_all,
        p2a_wiener_loose_all,
        p2a_cdf_json.join(","),
        p2_curves.len(),
        cf_targets_total,
        cf_hits[0],
        cf_exp[0],
        cf_z[0],
        cf_convs_total[0],
        cf_hits[1],
        cf_exp[1],
        cf_z[1],
        cf_convs_total[1],
        cf_hits[2],
        cf_exp[2],
        cf_z[2],
        cf_convs_total[2],
        cf_pooled_hits,
        cf_pooled_exp,
        cf_pooled_z,
        cf_max_abs_z,
        p3_bits.len(),
        p3_total,
        p3_rat_ver + p3_bsgs_ver + p3_rho_ver,
        p3_rat_ver,
        p3_bsgs_ver,
        p3_rho_ver,
        p3_rho_restarts_total,
        p3_ablation_hits,
        1.0 - (p3_ablation_hits as f64) / (p3_total.max(1) as f64),
        p3_rat_gops_ols.slope,
        p3_rat_gops_ols.ci95_lo,
        p3_rat_gops_ols.ci95_hi,
        p3_rat_ram_ols.slope,
        p3_bsgs_gops_ols.slope,
        p3_bsgs_ram_ols.slope,
        p3_rho_gops_ols.slope,
        p3_rho_ram_ols.slope,
        p3_22b_ram_bytes_ratio,
        p3_22b_ram_entries_ratio,
        p3_22b_rat_vs_bsgs_gops,
        p3_22b_rat_vs_rho_gops,
        (p3_22b_rat_gops_sum as f64) / (p3_22b_cnt.max(1) as f64),
        (p3_22b_bsgs_gops_sum as f64) / (p3_22b_cnt.max(1) as f64),
        (p3_22b_rho_gops_sum as f64) / (p3_22b_cnt.max(1) as f64),
        (p3_22b_rat_bytes_sum as f64) / (p3_22b_cnt.max(1) as f64),
        (p3_22b_rho_bytes_sum as f64) / (p3_22b_cnt.max(1) as f64),
        p1a_rows_json.join(","),
        p1b_rows_json.join(","),
        p2_curve_rows_json.join(","),
        p3_rows_json.join(","),
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(&out_path, json).expect("failed to write results.json");

    eprintln!(
        "Wave 70D complete in {:.3}s: P1A={}/{} (max_step={}), P1B={}/{} (mitm_slope={:.4}, sp32={:.1}x), P2A={}/{} (med={:.4}, strict24-28={}), P2B max|Z|={:.3} (hits={}/{:.2}), P3={}/{} (rat_slope={:.4}, ram22={:.1}x)",
        wall_s,
        p1a_recovered,
        p1a_total,
        p1a_max_hit_step,
        p1b_mitm_verified,
        p1b_total,
        p1b_mitm_ols.slope,
        p1b_sp32,
        p2a_dirichlet_ok,
        p2a_total,
        p2a_median_ratio,
        p2a_wiener_strict_24_28,
        cf_max_abs_z,
        cf_pooled_hits,
        cf_pooled_exp,
        p3_rat_ver + p3_bsgs_ver + p3_rho_ver,
        p3_total * 3,
        p3_rat_gops_ols.slope,
        p3_22b_ram_bytes_ratio
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cf::cf_convergents;

    #[test]
    fn test_cf_determinant_and_wiener() {
        let convs = cf_convergents(17993, 90581);
        for w in convs.windows(2) {
            let det = (w[1].p as i128) * (w[0].q as i128) - (w[0].p as i128) * (w[1].q as i128);
            assert_eq!(det.abs(), 1);
        }
        // Classic Wiener textbook example: N = 90581 = 239 * 379, e = 17993, d = 5.
        let rec = wiener_rsa_recover(90581, 17993).expect("classic Wiener example");
        assert_eq!(rec.0, 5);
        assert_eq!(rec.1, 239);
        assert_eq!(rec.2, 379);
    }

    #[test]
    fn test_exact_dirichlet_min_box_matches_bruteforce() {
        let primes = [101u64, 257, 1009, 4099];
        for &n in &primes {
            let sq = isqrt_u64(n);
            for k in 1..n.min(400) {
                let (a, b, m_k) = exact_dirichlet_min_box(n, k);
                assert!(b > 0 && m_k <= sq);
                assert_eq!(((k as i128) * (b as i128) - (a as i128)).rem_euclid(n as i128), 0);
                // Brute-force exact minimum over all 1 <= b_bf <= sq.
                let mut bf_min = u64::MAX;
                for b_bf in 1..=sq {
                    let r = ((k as u128 * b_bf as u128) % (n as u128)) as u64;
                    let a_abs = r.min(n - r);
                    let rad = a_abs.max(b_bf);
                    if rad < bf_min {
                        bf_min = rad;
                    }
                }
                assert_eq!(m_k, bf_min, "mismatch for N={n}, k={k}");
            }
        }
    }

    #[test]
    fn test_solvers_all_recover_on_16b_curve() {
        let mut rng = SplitMix64::new(42);
        let curve = generate_prime_order_curve(&mut rng, 16);
        let n = curve.order;
        let k = rng.gen_inclusive_u64(1, n - 1);
        let mut ops = 0;
        let q = curve.mul(k, curve.generator, &mut ops);

        let r1 = solve_rational_mitm(&curve, q, isqrt_u64(n) + 1);
        assert!(r1.verified && r1.recovered == Some(k));

        let r2 = solve_classic_bsgs_neg(&curve, q);
        assert!(r2.verified && r2.recovered == Some(k));

        let r3 = solve_pollard_rho_w16_neg(&curve, q, &mut rng);
        assert!(r3.verified && r3.recovered == Some(k));
    }

    #[test]
    fn test_cf_probe_matches_algebraic_hit() {
        let mut rng = SplitMix64::new(1337);
        let curve = generate_prime_order_curve(&mut rng, 14);
        let n = curve.order;
        // Plant k = 7 * 11^{-1} mod N, and probe num/den = 7/11 -> must hit!
        let k = mul_mod_u64(7, mod_inv_u64(11, n).unwrap(), n);
        let mut ops = 0;
        let q = curve.mul(k, curve.generator, &mut ops);
        let st = probe_observable_cf(&curve, curve.generator, q, 7, 11);
        assert!(st.hit, "exact rational convergent 7/11 must hit [11]Q == [7]G");
    }
}
