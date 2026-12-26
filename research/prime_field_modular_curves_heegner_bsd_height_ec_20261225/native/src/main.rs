#![forbid(unsafe_code)]

mod json_io;
mod math;

use json_io::{parse_json, to_json_pretty, JsonVal};
use math::{
    add_37a1_q, check_rational_lift_short_weierstrass, eea_min_vector, eea_rational_reconstruct,
    lift_y_37a1_q, miller_madow_mi_bits, mod_inv, mod_mul, mod_norm_i128, mod_pow, mul_37a1_fp,
    ols_slope_intercept_r2, pollard_rho_w16_negation, primes_up_to, rad_u128, roc_auc, BigInt,
    BigRat, LongWeierstrass, Pt, Pt37, Pt37Q, ShortCurve, SplitMix64,
};
use std::collections::BTreeMap;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn compute_f11_q_expansion(q_max: usize) -> Vec<i64> {
    let mut coeff = vec![0i64; q_max + 1];
    coeff[1] = 1;
    for n in 1..=q_max {
        for factor in [n, 11 * n] {
            if factor > q_max {
                continue;
            }
            for _ in 0..2 {
                for k in (factor..=q_max).rev() {
                    coeff[k] -= coeff[k - factor];
                }
            }
        }
    }
    coeff
}

fn precompute_37a1_multiples_q(max_k: usize) -> Vec<Pt37Q> {
    let p0 = Pt37Q::Aff(BigRat::from_i64(0, 1), BigRat::from_i64(0, 1));
    let mut out = Vec::with_capacity(max_k + 1);
    out.push(Pt37Q::Inf);
    let mut cur = Pt37Q::Inf;
    for _ in 1..=max_k {
        cur = add_37a1_q(&cur, &p0);
        out.push(cur.clone());
    }
    out
}

fn centered_residue(v: u64, p: u64) -> i64 {
    if v <= p / 2 {
        v as i64
    } else {
        (v as i64) - (p as i64)
    }
}

fn run_experiment(seeds: &JsonVal) -> Result<JsonVal, String> {
    let t_start = Instant::now();

    // =========================================================================
    // PANEL 1A: Exact Modularity Theorem on X_0(11) / Cremona 11a1
    // =========================================================================
    let p1a_cfg = seeds.get("panel1a_11a1").ok_or("missing panel1a_11a1")?;
    let q_max_primary = p1a_cfg
        .get("q_max_primary")
        .and_then(JsonVal::as_usize)
        .unwrap_or(199);
    let q_max_ext = p1a_cfg
        .get("q_max_extended")
        .and_then(JsonVal::as_usize)
        .unwrap_or(211);
    let w11_arr = p1a_cfg
        .get("weierstrass")
        .and_then(JsonVal::as_arr)
        .ok_or("missing 11a1 weierstrass")?;
    let e11 = LongWeierstrass {
        a1: w11_arr[0].as_i64().unwrap(),
        a2: w11_arr[1].as_i64().unwrap(),
        a3: w11_arr[2].as_i64().unwrap(),
        a4: w11_arr[3].as_i64().unwrap(),
        a6: w11_arr[4].as_i64().unwrap(),
    };

    let f11 = compute_f11_q_expansion(q_max_ext);
    let primes_ext = primes_up_to(q_max_ext);

    let mut good_199_total = 0u64;
    let mut good_199_exact = 0u64;
    let mut odd_211_total = 0u64;
    let mut odd_211_exact = 0u64;
    let mut hasse_weil_violations = 0u64;
    let mut p1a_rows = Vec::new();

    for &ell in &primes_ext {
        if ell == 11 {
            continue;
        }
        let count = e11.count_fp(ell);
        let a_ell = (ell as i64) + 1 - (count as i64);
        let c_ell = f11[ell as usize];
        let exact = a_ell == c_ell;
        if (a_ell * a_ell) > 4 * (ell as i64) {
            hasse_weil_violations += 1;
        }
        if ell <= q_max_primary as u64 {
            good_199_total += 1;
            if exact {
                good_199_exact += 1;
            }
        }
        if ell >= 3 && ell <= q_max_ext as u64 {
            odd_211_total += 1;
            if exact {
                odd_211_exact += 1;
            }
        }
        let mut row = BTreeMap::new();
        row.insert("ell".to_string(), JsonVal::Int(ell as i128));
        row.insert("c_ell".to_string(), JsonVal::Int(c_ell as i128));
        row.insert("a_ell".to_string(), JsonVal::Int(a_ell as i128));
        row.insert("exact".to_string(), JsonVal::Bool(exact));
        p1a_rows.push(JsonVal::Obj(row));
    }

    // Hecke multiplicativity check: c_{m*n} == c_m * c_n for coprime m, n with m*n <= 199
    let mut hecke_checks = 0u64;
    let mut hecke_exact = 0u64;
    for m in 2..=q_max_primary {
        for n in (m + 1)..=q_max_primary {
            if m * n > q_max_primary {
                break;
            }
            if math::gcd_u64(m as u64, n as u64) == 1 {
                hecke_checks += 1;
                if f11[m * n] == f11[m] * f11[n] {
                    hecke_exact += 1;
                }
            }
        }
    }

    let mut panel1a = BTreeMap::new();
    panel1a.insert("curve".to_string(), JsonVal::Str("11a1".to_string()));
    panel1a.insert("conductor".to_string(), JsonVal::Int(11));
    panel1a.insert("good_199_total".to_string(), JsonVal::Int(good_199_total as i128));
    panel1a.insert("good_199_exact".to_string(), JsonVal::Int(good_199_exact as i128));
    panel1a.insert("odd_211_total".to_string(), JsonVal::Int(odd_211_total as i128));
    panel1a.insert("odd_211_exact".to_string(), JsonVal::Int(odd_211_exact as i128));
    panel1a.insert(
        "hasse_weil_violations".to_string(),
        JsonVal::Int(hasse_weil_violations as i128),
    );
    panel1a.insert("hecke_checks".to_string(), JsonVal::Int(hecke_checks as i128));
    panel1a.insert("hecke_exact".to_string(), JsonVal::Int(hecke_exact as i128));
    panel1a.insert("sample_traces".to_string(), JsonVal::Arr(p1a_rows[..12].to_vec()));

    // =========================================================================
    // PANEL 1B: Live O(1) Tiny-k Rational Reconstruction on Rank-1 37a1
    // =========================================================================
    let p1b_cfg = seeds.get("panel1b_37a1").ok_or("missing panel1b_37a1")?;
    let tiny_ks: Vec<u64> = p1b_cfg
        .get("tiny_ks")
        .and_then(JsonVal::as_arr)
        .ok_or("missing tiny_ks")?
        .iter()
        .map(|v| v.as_u64().unwrap())
        .collect();
    let p1b_primes = p1b_cfg
        .get("primes")
        .and_then(JsonVal::as_arr)
        .ok_or("missing panel1b primes")?;

    // Precompute exact rational multiples [k]P_0 on 37a1(Q) up to k = 20 (used in 1B and 3B)
    let mults_37a1 = precompute_37a1_multiples_q(20);
    // Extract exact small (u, v) for k = 1..12 for fast O(k) Q-descent verification
    let mut small_x_37a1: Vec<(i64, i64, i128, i128)> = Vec::new();
    for pt in &mults_37a1[1..=12] {
        if let Pt37Q::Aff(xr, yr) = pt {
            let ux = xr.num.to_i128_opt().unwrap() as i64;
            let vx = xr.den.to_i128_opt().unwrap() as i64;
            let uy = yr.num.to_i128_opt().unwrap();
            let vy = yr.den.to_i128_opt().unwrap();
            small_x_37a1.push((ux, vx, uy, vy));
        }
    }

    let mut p1b_total = 0u64;
    let mut p1b_recovered = 0u64;
    let mut p1b_log2_p = Vec::new();
    let mut p1b_log2_ops = Vec::new();
    let mut p1b_per_prime = Vec::new();
    let mut p1b_22b_ops_sum = 0.0;
    let mut p1b_22b_rho_exp_sum = 0.0;
    let mut p1b_22b_cnt = 0u64;

    for p_obj in p1b_primes {
        let bits = p_obj.get("bits").and_then(JsonVal::as_u64).unwrap();
        let p = p_obj.get("p").and_then(JsonVal::as_u64).unwrap();
        let n = p_obj.get("n").and_then(JsonVal::as_u64).unwrap();
        let p0_fp = Pt37::Aff(0, 0);

        let mut ops_sum = 0u64;
        let mut ok_cnt = 0u64;
        for &k in &tiny_ks {
            p1b_total += 1;
            let q_pt = mul_37a1_fp(k, p0_fp, p);
            let Pt37::Aff(qx, qy) = q_pt else {
                continue;
            };
            let (rec_opt, eea_steps) = eea_rational_reconstruct(qx, p);
            let mut k_rec: Option<u64> = None;
            let mut q_steps: u64 = 0;

            if let Some((u, v)) = rec_opt {
                if let Some(y_cands) = lift_y_37a1_q(u, v) {
                    // Check which rational y matches qy mod p
                    let mut matched_y = false;
                    for &(yn, yd) in &y_cands {
                        if let Some(inv_yd) = mod_inv(mod_norm_i128(yd, p), p) {
                            let y_mod = mod_mul(mod_norm_i128(yn, p), inv_yd, p);
                            if y_mod == qy {
                                matched_y = true;
                                break;
                            }
                        }
                    }
                    if matched_y {
                        // Height-bounded Q-group search: check [j]P_0 over Q for j = 1, 2, ...
                        for (idx, &(ux, vx, uy, vy)) in small_x_37a1.iter().enumerate() {
                            q_steps += 1;
                            if ux == u && vx == v {
                                // Distinguish +j vs -j via y mod p
                                if let Some(inv_vy) = mod_inv(mod_norm_i128(vy, p), p) {
                                    let y_mod = mod_mul(mod_norm_i128(uy, p), inv_vy, p);
                                    if y_mod == qy {
                                        k_rec = Some((idx + 1) as u64);
                                        break;
                                    }
                                }
                            }
                        }
                    }
                }
            }
            let total_ops = eea_steps + q_steps;
            ops_sum += total_ops;
            if k_rec == Some(k) && mul_37a1_fp(k, p0_fp, p) == q_pt {
                p1b_recovered += 1;
                ok_cnt += 1;
            }
        }
        let mean_ops = (ops_sum as f64) / (tiny_ks.len() as f64);
        p1b_log2_p.push((p as f64).log2());
        p1b_log2_ops.push(mean_ops.log2());
        if bits == 22 {
            p1b_22b_ops_sum += mean_ops;
            p1b_22b_rho_exp_sum += (std::f64::consts::PI * (n as f64) / 4.0).sqrt();
            p1b_22b_cnt += 1;
        }
        let mut row = BTreeMap::new();
        row.insert("bits".to_string(), JsonVal::Int(bits as i128));
        row.insert("p".to_string(), JsonVal::Int(p as i128));
        row.insert("n".to_string(), JsonVal::Int(n as i128));
        row.insert("recovered".to_string(), JsonVal::Int(ok_cnt as i128));
        row.insert("mean_ops".to_string(), JsonVal::Num(mean_ops));
        p1b_per_prime.push(JsonVal::Obj(row));
    }

    let (p1b_ols_slope, p1b_ols_intercept, p1b_ols_r2) =
        ols_slope_intercept_r2(&p1b_log2_p, &p1b_log2_ops);
    let p1b_22b_speedup_vs_rho = if p1b_22b_ops_sum > 0.0 {
        p1b_22b_rho_exp_sum / p1b_22b_ops_sum
    } else {
        0.0
    };

    let mut panel1b = BTreeMap::new();
    panel1b.insert("curve".to_string(), JsonVal::Str("37a1".to_string()));
    panel1b.insert("primes_count".to_string(), JsonVal::Int(p1b_primes.len() as i128));
    panel1b.insert("instances_total".to_string(), JsonVal::Int(p1b_total as i128));
    panel1b.insert(
        "instances_recovered".to_string(),
        JsonVal::Int(p1b_recovered as i128),
    );
    panel1b.insert(
        "recovery_rate".to_string(),
        JsonVal::Num((p1b_recovered as f64) / (p1b_total as f64)),
    );
    panel1b.insert("ols_slope_log2_ops_vs_log2_p".to_string(), JsonVal::Num(p1b_ols_slope));
    panel1b.insert("ols_intercept".to_string(), JsonVal::Num(p1b_ols_intercept));
    panel1b.insert("ols_r2".to_string(), JsonVal::Num(p1b_ols_r2));
    panel1b.insert(
        "speedup_vs_rho_expectation_22b".to_string(),
        JsonVal::Num(p1b_22b_speedup_vs_rho),
    );
    panel1b.insert("mean_ops_22b".to_string(), JsonVal::Num(p1b_22b_ops_sum / (p1b_22b_cnt.max(1) as f64)));
    panel1b.insert("per_prime".to_string(), JsonVal::Arr(p1b_per_prime));

    // =========================================================================
    // PANEL 2: Live BSD Mestre-Nagao Rank Separation (rank = 0, 1, 2)
    // =========================================================================
    let p2_cfg = seeds.get("panel2_cremona").ok_or("missing panel2_cremona")?;
    let x_bound = p2_cfg
        .get("x_bound")
        .and_then(JsonVal::as_usize)
        .unwrap_or(500);
    let p2_curves = p2_cfg
        .get("curves")
        .and_then(JsonVal::as_arr)
        .ok_or("missing panel2 curves")?;
    let primes_500 = primes_up_to(x_bound);

    let mut p2_rows = Vec::new();
    let mut cremona_j_params: Vec<(String, i128, i128)> = Vec::new(); // (label, c4, Delta)
    let mut r0_vals = Vec::new();
    let mut r1_vals = Vec::new();
    let mut r2_vals = Vec::new();

    for c_obj in p2_curves {
        let label = c_obj.get("label").and_then(JsonVal::as_str).unwrap().to_string();
        let rank = c_obj.get("rank").and_then(JsonVal::as_u64).unwrap();
        let conductor = c_obj.get("conductor").and_then(JsonVal::as_u64).unwrap();
        let disc = c_obj.get("discriminant").and_then(JsonVal::as_i128).unwrap();
        let c4 = c_obj.get("c4").and_then(JsonVal::as_i128).unwrap();
        let w = c_obj.get("weierstrass").and_then(JsonVal::as_arr).unwrap();
        let ew = LongWeierstrass {
            a1: w[0].as_i64().unwrap(),
            a2: w[1].as_i64().unwrap(),
            a3: w[2].as_i64().unwrap(),
            a4: w[3].as_i64().unwrap(),
            a6: w[4].as_i64().unwrap(),
        };
        cremona_j_params.push((label.clone(), c4, disc));

        let mut mn_sum = 0.0f64;
        let mut good_primes_used = 0u64;
        for &ell in &primes_500 {
            if disc % (ell as i128) == 0 {
                continue;
            }
            let np = ew.count_fp(ell);
            let a_ell = (ell as i64) + 1 - (np as i64);
            mn_sum += ((-a_ell + 2) as f64) * (ell as f64).ln() / (np as f64);
            good_primes_used += 1;
        }
        match rank {
            0 => r0_vals.push(mn_sum),
            1 => r1_vals.push(mn_sum),
            2 => r2_vals.push(mn_sum),
            _ => {}
        }
        let mut row = BTreeMap::new();
        row.insert("label".to_string(), JsonVal::Str(label));
        row.insert("rank".to_string(), JsonVal::Int(rank as i128));
        row.insert("conductor".to_string(), JsonVal::Int(conductor as i128));
        row.insert("discriminant".to_string(), JsonVal::Int(disc));
        row.insert("good_primes_used".to_string(), JsonVal::Int(good_primes_used as i128));
        row.insert("mestre_nagao_sum".to_string(), JsonVal::Num(mn_sum));
        p2_rows.push(JsonVal::Obj(row));
    }

    let max_r0 = r0_vals.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let min_r1 = r1_vals.iter().copied().fold(f64::INFINITY, f64::min);
    let max_r1 = r1_vals.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let min_r2 = r2_vals.iter().copied().fold(f64::INFINITY, f64::min);
    let strict_monotonic = min_r1 > max_r0 && min_r2 > max_r1;

    let mut panel2 = BTreeMap::new();
    panel2.insert("x_bound".to_string(), JsonVal::Int(x_bound as i128));
    panel2.insert("curves_count".to_string(), JsonVal::Int(p2_curves.len() as i128));
    panel2.insert("max_rank0".to_string(), JsonVal::Num(max_r0));
    panel2.insert("min_rank1".to_string(), JsonVal::Num(min_r1));
    panel2.insert("max_rank1".to_string(), JsonVal::Num(max_r1));
    panel2.insert("min_rank2".to_string(), JsonVal::Num(min_r2));
    panel2.insert("gap_rank1_minus_rank0".to_string(), JsonVal::Num(min_r1 - max_r0));
    panel2.insert("gap_rank2_minus_rank1".to_string(), JsonVal::Num(min_r2 - max_r1));
    panel2.insert("strict_monotonic_rank_separation".to_string(), JsonVal::Bool(strict_monotonic));
    panel2.insert("curves".to_string(), JsonVal::Arr(p2_rows));

    // =========================================================================
    // PANEL 3A: Exact Generic Lift Conductor & Modular-Genus Omega(p^3) Wall
    // =========================================================================
    let cold_curves_json = seeds
        .get("panel3a_cold_curves")
        .and_then(JsonVal::as_arr)
        .ok_or("missing panel3a_cold_curves")?;

    let mut p3a_log2_p = Vec::new();
    let mut p3a_log2_disc = Vec::new();
    let mut p3a_log2_rad = Vec::new();
    let mut p3a_log2_genus = Vec::new();
    let mut p3a_disc_ratio_sum = 0.0;
    let mut p3a_rad_ratio_sum = 0.0;
    let mut p3a_disc_ratios = Vec::new();
    let mut p3a_rad_ratios = Vec::new();
    let mut p3a_j_matches = 0u64;
    let mut p3a_rows = Vec::new();
    let mut p3a_18b_genus_sum = 0.0;
    let mut p3a_18b_disc_floor_sum = 0.0;
    let mut p3a_18b_cnt = 0u64;

    // Also store parsed cold curves for Panel 3B (cold curve rational lift) & Panel 4 (Pollard rho)
    struct ColdCurveSpec {
        id: String,
        bits: u64,
        curve: ShortCurve,
        g: Pt,
        a_lift: i64,
        b_lift: i64,
        bench_ks: Vec<u64>,
        target_seed: u64,
        genus_proxy: f64,
    }
    let mut cold_specs = Vec::with_capacity(cold_curves_json.len());

    for c_obj in cold_curves_json {
        let id = c_obj.get("id").and_then(JsonVal::as_str).unwrap().to_string();
        let bits = c_obj.get("bits").and_then(JsonVal::as_u64).unwrap();
        let p = c_obj.get("p").and_then(JsonVal::as_u64).unwrap();
        let a = c_obj.get("a").and_then(JsonVal::as_u64).unwrap();
        let b = c_obj.get("b").and_then(JsonVal::as_u64).unwrap();
        let n = c_obj.get("n").and_then(JsonVal::as_u64).unwrap();
        let gx = c_obj.get("gx").and_then(JsonVal::as_u64).unwrap();
        let gy = c_obj.get("gy").and_then(JsonVal::as_u64).unwrap();
        let target_seed = c_obj.get("target_seed").and_then(JsonVal::as_u64).unwrap();
        let bench_ks: Vec<u64> = c_obj
            .get("bench_ks")
            .and_then(JsonVal::as_arr)
            .unwrap()
            .iter()
            .map(|v| v.as_u64().unwrap())
            .collect();

        let curve = ShortCurve { p, a, b, n };
        let g = Pt::Aff(gx, gy);
        assert!(curve.on_curve(g), "generator off curve for {id}");

        let a_lift = centered_residue(a, p);
        let b_lift = centered_residue(b, p);
        let a128 = a_lift as i128;
        let b128 = b_lift as i128;
        let disc_signed = 16i128 * (4i128 * a128 * a128 * a128 + 27i128 * b128 * b128);
        let abs_disc = disc_signed.unsigned_abs();
        let rad_disc = rad_u128(abs_disc);
        let genus_proxy = (rad_disc as f64) / 12.0;

        let l2p = (p as f64).log2();
        let l2d = (abs_disc as f64).log2();
        let l2r = (rad_disc as f64).log2();
        let l2g = genus_proxy.max(1.0).log2();

        p3a_log2_p.push(l2p);
        p3a_log2_disc.push(l2d);
        p3a_log2_rad.push(l2r);
        p3a_log2_genus.push(l2g);
        p3a_disc_ratio_sum += l2d / l2p;
        p3a_rad_ratio_sum += l2r / l2p;
        p3a_disc_ratios.push(l2d / l2p);
        p3a_rad_ratios.push(l2r / l2p);

        if bits == 18 {
            p3a_18b_genus_sum += genus_proxy;
            p3a_18b_disc_floor_sum += (abs_disc as f64) / 12.0;
            p3a_18b_cnt += 1;
        }

        // Check j-invariant mod p against all 7 Cremona curves
        let j_cold = curve.j_invariant();
        let mut matched_cremona = false;
        for &(_, c4, disc_c) in &cremona_j_params {
            let d_mod = mod_norm_i128(disc_c, p);
            if d_mod == 0 {
                continue;
            }
            let c4_mod = mod_norm_i128(c4, p);
            let c4_3 = mod_pow(c4_mod, 3, p);
            if let Some(inv_d) = mod_inv(d_mod, p) {
                let j_crem = mod_mul(c4_3, inv_d, p);
                if j_crem == j_cold {
                    matched_cremona = true;
                    break;
                }
            }
        }
        if matched_cremona {
            p3a_j_matches += 1;
        }

        let mut row = BTreeMap::new();
        row.insert("id".to_string(), JsonVal::Str(id.clone()));
        row.insert("bits".to_string(), JsonVal::Int(bits as i128));
        row.insert("p".to_string(), JsonVal::Int(p as i128));
        row.insert("n".to_string(), JsonVal::Int(n as i128));
        row.insert("a_lift".to_string(), JsonVal::Int(a_lift as i128));
        row.insert("b_lift".to_string(), JsonVal::Int(b_lift as i128));
        row.insert("abs_discriminant".to_string(), JsonVal::Int(abs_disc as i128));
        row.insert("rad_discriminant".to_string(), JsonVal::Int(rad_disc as i128));
        row.insert("log2_abs_disc".to_string(), JsonVal::Num(l2d));
        row.insert("log2_rad_disc".to_string(), JsonVal::Num(l2r));
        row.insert("genus_proxy".to_string(), JsonVal::Num(genus_proxy));
        row.insert("matched_cremona_j".to_string(), JsonVal::Bool(matched_cremona));
        p3a_rows.push(JsonVal::Obj(row));

        cold_specs.push(ColdCurveSpec {
            id,
            bits,
            curve,
            g,
            a_lift,
            b_lift,
            bench_ks,
            target_seed,
            genus_proxy,
        });
    }

    let (disc_slope, disc_int, disc_r2) = ols_slope_intercept_r2(&p3a_log2_p, &p3a_log2_disc);
    let (rad_slope, rad_int, rad_r2) = ols_slope_intercept_r2(&p3a_log2_p, &p3a_log2_rad);
    let (genus_slope, _, genus_r2) = ols_slope_intercept_r2(&p3a_log2_p, &p3a_log2_genus);
    let n_cold = cold_specs.len() as f64;
    p3a_disc_ratios.sort_by(|a, b| a.total_cmp(b));
    p3a_rad_ratios.sort_by(|a, b| a.total_cmp(b));
    let med_disc_ratio = 0.5
        * (p3a_disc_ratios[p3a_disc_ratios.len() / 2 - 1]
            + p3a_disc_ratios[p3a_disc_ratios.len() / 2]);
    let med_rad_ratio = 0.5
        * (p3a_rad_ratios[p3a_rad_ratios.len() / 2 - 1]
            + p3a_rad_ratios[p3a_rad_ratios.len() / 2]);

    let mut panel3a = BTreeMap::new();
    panel3a.insert("curves_count".to_string(), JsonVal::Int(cold_specs.len() as i128));
    panel3a.insert("ols_slope_log2_disc".to_string(), JsonVal::Num(disc_slope));
    panel3a.insert("ols_intercept_log2_disc".to_string(), JsonVal::Num(disc_int));
    panel3a.insert("ols_r2_log2_disc".to_string(), JsonVal::Num(disc_r2));
    panel3a.insert("mean_ratio_log2_disc_over_log2_p".to_string(), JsonVal::Num(p3a_disc_ratio_sum / n_cold));
    panel3a.insert("median_ratio_log2_disc_over_log2_p".to_string(), JsonVal::Num(med_disc_ratio));
    panel3a.insert("ols_slope_log2_rad".to_string(), JsonVal::Num(rad_slope));
    panel3a.insert("ols_intercept_log2_rad".to_string(), JsonVal::Num(rad_int));
    panel3a.insert("ols_r2_log2_rad".to_string(), JsonVal::Num(rad_r2));
    panel3a.insert("mean_ratio_log2_rad_over_log2_p".to_string(), JsonVal::Num(p3a_rad_ratio_sum / n_cold));
    panel3a.insert("median_ratio_log2_rad_over_log2_p".to_string(), JsonVal::Num(med_rad_ratio));
    panel3a.insert("ols_slope_log2_genus".to_string(), JsonVal::Num(genus_slope));
    panel3a.insert("ols_r2_log2_genus".to_string(), JsonVal::Num(genus_r2));
    panel3a.insert(
        "mean_genus_proxy_18b".to_string(),
        JsonVal::Num(p3a_18b_genus_sum / (p3a_18b_cnt.max(1) as f64)),
    );
    panel3a.insert(
        "mean_disc_floor_18b".to_string(),
        JsonVal::Num(p3a_18b_disc_floor_sum / (p3a_18b_cnt.max(1) as f64)),
    );
    panel3a.insert("cremona_j_matches".to_string(), JsonVal::Int(p3a_j_matches as i128));
    panel3a.insert("curves".to_string(), JsonVal::Arr(p3a_rows));

    // =========================================================================
    // PANEL 3B: Quadratic Canonical-Height Wall on Cold Uniform Scalars
    // =========================================================================
    let h_hat_37a1 = 0.051_111_408_239_968_84f64;
    let mut k2_vals = Vec::new();
    let mut h_naive_vals = Vec::new();
    let mut height_table = Vec::new();
    for (k, pt) in mults_37a1.iter().enumerate().skip(1) {
        if let Pt37Q::Aff(xr, _) = pt {
            let h = xr.naive_height();
            let k2 = (k * k) as f64;
            k2_vals.push(k2);
            h_naive_vals.push(h);
            let mut row = BTreeMap::new();
            row.insert("k".to_string(), JsonVal::Int(k as i128));
            row.insert("k_sq".to_string(), JsonVal::Int((k * k) as i128));
            row.insert("x_num".to_string(), JsonVal::Str(xr.num.to_dec_string()));
            row.insert("x_den".to_string(), JsonVal::Str(xr.den.to_dec_string()));
            row.insert("h_naive".to_string(), JsonVal::Num(h));
            row.insert("k_sq_h_hat".to_string(), JsonVal::Num(k2 * h_hat_37a1));
            row.insert(
                "max_bits".to_string(),
                JsonVal::Int(xr.num.bit_len().max(xr.den.bit_len()) as i128),
            );
            height_table.push(JsonVal::Obj(row));
        }
    }
    let (h_slope_14, _, h_r2_14) = ols_slope_intercept_r2(&k2_vals[..14], &h_naive_vals[..14]);
    let (h_slope_20, _, h_r2_20) = ols_slope_intercept_r2(&k2_vals, &h_naive_vals);

    // Cold uniform targets on 37a1 mod p (28 primes x 1,000 targets = 28,000)
    let p3b_cfg = seeds.get("panel3b_37a1_cold").ok_or("missing panel3b_37a1_cold")?;
    let targets_per_prime = p3b_cfg
        .get("targets_per_prime")
        .and_then(JsonVal::as_usize)
        .unwrap_or(1000);
    let p3b_primes = p3b_cfg
        .get("primes")
        .and_then(JsonVal::as_arr)
        .ok_or("missing panel3b primes")?;

    let mut total_37a1_targets = 0u64;
    let mut total_37a1_lifts = 0u64;
    let mut total_37a1_non_tiny_lifts = 0u64;
    let mut primes_broken_37a1 = 0u64;
    let mut all_scores_37a1 = Vec::with_capacity(p3b_primes.len() * targets_per_prime);
    let mut all_lsb_37a1 = Vec::with_capacity(p3b_primes.len() * targets_per_prime);
    let mut all_msb_37a1 = Vec::with_capacity(p3b_primes.len() * targets_per_prime);
    let mut p3b_per_prime = Vec::new();

    for p_obj in p3b_primes {
        let bits = p_obj.get("bits").and_then(JsonVal::as_u64).unwrap();
        let p = p_obj.get("p").and_then(JsonVal::as_u64).unwrap();
        let n = p_obj.get("n").and_then(JsonVal::as_u64).unwrap();
        let tseed = p_obj.get("target_seed").and_then(JsonVal::as_u64).unwrap();
        let mut rng = SplitMix64::new(tseed);
        let p0_fp = Pt37::Aff(0, 0);

        // Exact rational-height cutoff k_max(p): largest k with max(|num(x([k]P0))|, |den|) < sqrt(p/2)
        let bound_u64 = math::isqrt_u64(p / 2);
        let mut k_max_p = 0u64;
        for (k, pt) in mults_37a1.iter().enumerate().skip(1) {
            if let Pt37Q::Aff(xr, _) = pt {
                let m = xr.num.to_f64_abs().max(xr.den.to_f64_abs());
                if m < (bound_u64 as f64) {
                    k_max_p = k as u64;
                }
            }
        }

        let mut lifts_this_prime = 0u64;
        let mut non_tiny_this_prime = 0u64;
        for _ in 0..targets_per_prime {
            let k = rng.rand_range_inclusive(1, n - 1);
            let q_pt = mul_37a1_fp(k, p0_fp, p);
            let Pt37::Aff(qx, qy) = q_pt else {
                continue;
            };
            total_37a1_targets += 1;

            let (u_min, v_min, _) = eea_min_vector(qx, p);
            let score = ((u_min.unsigned_abs().max(v_min.unsigned_abs()).max(1)) as f64).log2();
            all_scores_37a1.push(score);
            all_lsb_37a1.push((k & 1) as u8);
            all_msb_37a1.push(u8::from(k >= n / 2));

            let (rec_opt, _) = eea_rational_reconstruct(qx, p);
            if let Some((u, v)) = rec_opt {
                if let Some(y_cands) = lift_y_37a1_q(u, v) {
                    let mut lifted = false;
                    for &(yn, yd) in &y_cands {
                        if let Some(inv_yd) = mod_inv(mod_norm_i128(yd, p), p) {
                            let y_mod = mod_mul(mod_norm_i128(yn, p), inv_yd, p);
                            if y_mod == qy {
                                lifted = true;
                                break;
                            }
                        }
                    }
                    if lifted {
                        lifts_this_prime += 1;
                        total_37a1_lifts += 1;
                        let k_dist = k.min(n - k);
                        if k_dist > k_max_p {
                            non_tiny_this_prime += 1;
                            total_37a1_non_tiny_lifts += 1;
                        }
                    }
                }
            }
        }
        let hit_rate = (lifts_this_prime as f64) / (targets_per_prime as f64);
        let expected_tiny_rate = (2.0 * (k_max_p as f64)) / ((n - 1) as f64);
        if non_tiny_this_prime > 0 || hit_rate >= 0.05 {
            primes_broken_37a1 += 1;
        }
        let mut row = BTreeMap::new();
        row.insert("bits".to_string(), JsonVal::Int(bits as i128));
        row.insert("p".to_string(), JsonVal::Int(p as i128));
        row.insert("n".to_string(), JsonVal::Int(n as i128));
        row.insert("k_max_window".to_string(), JsonVal::Int(k_max_p as i128));
        row.insert("lifts".to_string(), JsonVal::Int(lifts_this_prime as i128));
        row.insert("non_tiny_lifts".to_string(), JsonVal::Int(non_tiny_this_prime as i128));
        row.insert("empirical_hit_rate".to_string(), JsonVal::Num(hit_rate));
        row.insert("theoretical_tiny_window_rate".to_string(), JsonVal::Num(expected_tiny_rate));
        p3b_per_prime.push(JsonVal::Obj(row));
    }

    let auc_lsb_37a1 = roc_auc(&all_scores_37a1, &all_lsb_37a1);
    let auc_msb_37a1 = roc_auc(&all_scores_37a1, &all_msb_37a1);
    let mi_lsb_37a1 = miller_madow_mi_bits(&all_scores_37a1, &all_lsb_37a1, 16);
    let mi_msb_37a1 = miller_madow_mi_bits(&all_scores_37a1, &all_msb_37a1, 16);

    // Cold random curves (28 curves x 1,000 uniform targets = 28,000 targets) rational-lift check
    let mut cold_random_targets = 0u64;
    let mut cold_random_lifts = 0u64;
    let mut cold_random_dlog_solves = 0u64;
    let mut cold_random_curves_lifted = 0u64;
    for spec in &cold_specs {
        let mut rng = SplitMix64::new(spec.target_seed);
        let mut curve_lifts = 0u64;
        // Check whether generator G itself lifts rationally to E_lift(Q)
        let g_lifts = if let Pt::Aff(gx, gy) = spec.g {
            if let (Some((ug, vg)), _) = eea_rational_reconstruct(gx, spec.curve.p) {
                check_rational_lift_short_weierstrass(
                    ug,
                    vg,
                    spec.a_lift,
                    spec.b_lift,
                    gy,
                    spec.curve.p,
                )
            } else {
                false
            }
        } else {
            false
        };
        for _ in 0..targets_per_prime {
            let k = rng.rand_range_inclusive(1, spec.curve.n - 1);
            let q_pt = spec.curve.mul(k, spec.g);
            let Pt::Aff(qx, qy) = q_pt else {
                continue;
            };
            cold_random_targets += 1;
            let (rec_opt, _) = eea_rational_reconstruct(qx, spec.curve.p);
            if let Some((u, v)) = rec_opt {
                if check_rational_lift_short_weierstrass(
                    u,
                    v,
                    spec.a_lift,
                    spec.b_lift,
                    qy,
                    spec.curve.p,
                ) {
                    curve_lifts += 1;
                    cold_random_lifts += 1;
                    if g_lifts {
                        cold_random_dlog_solves += 1;
                    }
                }
            }
        }
        if curve_lifts > 0 {
            cold_random_curves_lifted += 1;
        }
    }

    let mut panel3b = BTreeMap::new();
    panel3b.insert("height_fit_k1_14_slope".to_string(), JsonVal::Num(h_slope_14));
    panel3b.insert("height_fit_k1_14_r2".to_string(), JsonVal::Num(h_r2_14));
    panel3b.insert("height_fit_k1_20_slope".to_string(), JsonVal::Num(h_slope_20));
    panel3b.insert("height_fit_k1_20_r2".to_string(), JsonVal::Num(h_r2_20));
    panel3b.insert("theoretical_h_hat_37a1".to_string(), JsonVal::Num(h_hat_37a1));
    panel3b.insert("height_table".to_string(), JsonVal::Arr(height_table));
    panel3b.insert("primes_37a1_count".to_string(), JsonVal::Int(p3b_primes.len() as i128));
    panel3b.insert("targets_37a1_total".to_string(), JsonVal::Int(total_37a1_targets as i128));
    panel3b.insert("lifts_37a1_total".to_string(), JsonVal::Int(total_37a1_lifts as i128));
    panel3b.insert(
        "lifts_37a1_empirical_rate".to_string(),
        JsonVal::Num((total_37a1_lifts as f64) / (total_37a1_targets as f64)),
    );
    panel3b.insert(
        "lifts_37a1_non_tiny".to_string(),
        JsonVal::Int(total_37a1_non_tiny_lifts as i128),
    );
    panel3b.insert("primes_37a1_broken".to_string(), JsonVal::Int(primes_broken_37a1 as i128));
    panel3b.insert("predictor_auc_lsb".to_string(), JsonVal::Num(auc_lsb_37a1));
    panel3b.insert("predictor_auc_msb".to_string(), JsonVal::Num(auc_msb_37a1));
    panel3b.insert("predictor_mi_bc_lsb_bits".to_string(), JsonVal::Num(mi_lsb_37a1));
    panel3b.insert("predictor_mi_bc_msb_bits".to_string(), JsonVal::Num(mi_msb_37a1));
    panel3b.insert("cold_random_targets_total".to_string(), JsonVal::Int(cold_random_targets as i128));
    panel3b.insert("cold_random_lifts_total".to_string(), JsonVal::Int(cold_random_lifts as i128));
    panel3b.insert(
        "cold_random_dlog_solves".to_string(),
        JsonVal::Int(cold_random_dlog_solves as i128),
    );
    panel3b.insert(
        "cold_random_curves_lifted".to_string(),
        JsonVal::Int(cold_random_curves_lifted as i128),
    );
    panel3b.insert("per_prime_37a1".to_string(), JsonVal::Arr(p3b_per_prime));

    // =========================================================================
    // PANEL 4: E2E Head-to-Head Benchmark (W=16 Negation Pollard Rho vs Lift & X_0(M))
    // =========================================================================
    let mut p4_total_targets = 0u64;
    let mut p4_rho_verified = 0u64;
    let mut p4_lift_solved = 0u64;
    let mut p4_log2_n = Vec::new();
    let mut p4_log2_ops = Vec::new();
    let mut p4_walk_bytes = 0usize;
    let mut p4_18b_rho_ops_sum = 0.0;
    let mut p4_18b_cnt = 0u64;
    let mut p4_rows = Vec::new();

    for (c_idx, spec) in cold_specs.iter().enumerate() {
        let mut ops_sum = 0u64;
        let mut solved_cnt = 0u64;
        let mut lift_cnt = 0u64;

        for (t_idx, &k) in spec.bench_ks.iter().enumerate() {
            p4_total_targets += 1;
            let q_pt = spec.curve.mul(k, spec.g);

            // Cold rational lift attempt on target Q
            if let Pt::Aff(qx, qy) = q_pt {
                let (rec_opt, _) = eea_rational_reconstruct(qx, spec.curve.p);
                if let Some((u, v)) = rec_opt {
                    if check_rational_lift_short_weierstrass(
                        u,
                        v,
                        spec.a_lift,
                        spec.b_lift,
                        qy,
                        spec.curve.p,
                    ) {
                        lift_cnt += 1;
                        p4_lift_solved += 1;
                    }
                }
            }

            // W=16 negation Pollard rho
            let rho_seed = 0x51a7_9b3c_0000_0001u64
                ^ ((c_idx as u64) << 16)
                ^ ((t_idx as u64) << 4)
                ^ spec.curve.p;
            let res = pollard_rho_w16_negation(&spec.curve, spec.g, q_pt, rho_seed);
            p4_walk_bytes = res.walk_state_bytes;
            ops_sum += res.group_ops;
            if res.verified && res.k_recovered == k {
                solved_cnt += 1;
                p4_rho_verified += 1;
            }
        }

        let mean_ops = (ops_sum as f64) / (spec.bench_ks.len() as f64);
        p4_log2_n.push((spec.curve.n as f64).log2());
        p4_log2_ops.push(mean_ops.log2());
        if spec.bits == 18 {
            p4_18b_rho_ops_sum += mean_ops;
            p4_18b_cnt += 1;
        }
        let x0_over_rho = spec.genus_proxy / mean_ops.max(1.0);

        let mut row = BTreeMap::new();
        row.insert("id".to_string(), JsonVal::Str(spec.id.clone()));
        row.insert("bits".to_string(), JsonVal::Int(spec.bits as i128));
        row.insert("n".to_string(), JsonVal::Int(spec.curve.n as i128));
        row.insert("rho_verified".to_string(), JsonVal::Int(solved_cnt as i128));
        row.insert("rho_mean_ops".to_string(), JsonVal::Num(mean_ops));
        row.insert("cold_lift_solved".to_string(), JsonVal::Int(lift_cnt as i128));
        row.insert("x0_genus_floor".to_string(), JsonVal::Num(spec.genus_proxy));
        row.insert("x0_over_rho_ratio".to_string(), JsonVal::Num(x0_over_rho));
        p4_rows.push(JsonVal::Obj(row));
    }

    let (p4_rho_slope, p4_rho_int, p4_rho_r2) = ols_slope_intercept_r2(&p4_log2_n, &p4_log2_ops);
    let mean_rho_18b = p4_18b_rho_ops_sum / (p4_18b_cnt.max(1) as f64);
    let mean_genus_18b = p3a_18b_genus_sum / (p3a_18b_cnt.max(1) as f64);
    let mean_disc_floor_18b = p3a_18b_disc_floor_sum / (p3a_18b_cnt.max(1) as f64);
    let x0_over_rho_18b = mean_genus_18b / mean_rho_18b.max(1.0);
    let disc_floor_over_rho_18b = mean_disc_floor_18b / mean_rho_18b.max(1.0);

    let mut panel4 = BTreeMap::new();
    panel4.insert("num_walks".to_string(), JsonVal::Int(16));
    panel4.insert("targets_total".to_string(), JsonVal::Int(p4_total_targets as i128));
    panel4.insert("rho_verified".to_string(), JsonVal::Int(p4_rho_verified as i128));
    panel4.insert("rho_ols_slope".to_string(), JsonVal::Num(p4_rho_slope));
    panel4.insert("rho_ols_intercept".to_string(), JsonVal::Num(p4_rho_int));
    panel4.insert("rho_ols_r2".to_string(), JsonVal::Num(p4_rho_r2));
    panel4.insert("rho_walk_state_bytes".to_string(), JsonVal::Int(p4_walk_bytes as i128));
    panel4.insert("rho_mean_ops_18b".to_string(), JsonVal::Num(mean_rho_18b));
    panel4.insert("cold_lift_solved".to_string(), JsonVal::Int(p4_lift_solved as i128));
    panel4.insert("x0_genus_floor_18b".to_string(), JsonVal::Num(mean_genus_18b));
    panel4.insert("x0_over_rho_ratio_18b".to_string(), JsonVal::Num(x0_over_rho_18b));
    panel4.insert("disc_floor_18b".to_string(), JsonVal::Num(mean_disc_floor_18b));
    panel4.insert("disc_floor_over_rho_18b".to_string(), JsonVal::Num(disc_floor_over_rho_18b));
    panel4.insert("per_curve".to_string(), JsonVal::Arr(p4_rows));

    let wall_s = t_start.elapsed().as_secs_f64();

    let mut root = BTreeMap::new();
    root.insert("schema".to_string(), JsonVal::Str("crypto.results/v1".to_string()));
    root.insert("experiment_id".to_string(), JsonVal::Str("EXP-PBSD-001".to_string()));
    root.insert(
        "campaign_slug".to_string(),
        JsonVal::Str("PRIME-MODULAR-CURVES-HEEGNER-BSD-ANALYTIC-RANK-EC-20261225".to_string()),
    );
    root.insert("verdict".to_string(), JsonVal::Str("CLOSED_OBSTRUCTED".to_string()));
    root.insert("wall_s".to_string(), JsonVal::Num(wall_s));
    root.insert("panel1a_modularity_11a1".to_string(), JsonVal::Obj(panel1a));
    root.insert("panel1b_tiny_k_lift_37a1".to_string(), JsonVal::Obj(panel1b));
    root.insert("panel2_bsd_mestre_nagao".to_string(), JsonVal::Obj(panel2));
    root.insert("panel3a_cubic_conductor_wall".to_string(), JsonVal::Obj(panel3a));
    root.insert("panel3b_quadratic_height_wall".to_string(), JsonVal::Obj(panel3b));
    root.insert("panel4_e2e_benchmark".to_string(), JsonVal::Obj(panel4));

    // Keep unused BigInt import warning away by asserting sanity on BigInt
    let _ = BigInt::from_i128(0);

    Ok(JsonVal::Obj(root))
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();

    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" if i + 1 < args.len() => {
                seeds_path = args[i + 1].clone();
                i += 2;
            }
            "--out" if i + 1 < args.len() => {
                out_path = args[i + 1].clone();
                i += 2;
            }
            _ => i += 1,
        }
    }

    if seeds_path.is_empty() || out_path.is_empty() {
        eprintln!("Usage: prime_modular_bsd_wall --seeds <SEEDS.json> --out <results.json>");
        std::process::exit(2);
    }

    let raw = fs::read_to_string(&seeds_path).unwrap_or_else(|e| {
        eprintln!("Failed to read {seeds_path}: {e}");
        std::process::exit(1);
    });
    let seeds = parse_json(&raw).unwrap_or_else(|e| {
        eprintln!("Failed to parse {seeds_path}: {e}");
        std::process::exit(1);
    });
    let results = run_experiment(&seeds).unwrap_or_else(|e| {
        eprintln!("Experiment failed: {e}");
        std::process::exit(1);
    });

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create output dir");
    }
    let json_str = to_json_pretty(&results, 0) + "\n";
    fs::write(&out_path, json_str).expect("write results.json");

    // Print concise human-readable summary
    let p1a = results.get("panel1a_modularity_11a1").unwrap();
    let p1b = results.get("panel1b_tiny_k_lift_37a1").unwrap();
    let p2 = results.get("panel2_bsd_mestre_nagao").unwrap();
    let p3a = results.get("panel3a_cubic_conductor_wall").unwrap();
    let p3b = results.get("panel3b_quadratic_height_wall").unwrap();
    let p4 = results.get("panel4_e2e_benchmark").unwrap();
    println!(
        "EXP-PBSD-001 DONE in {:.3}s | P1A: {}/{} good<=199 ({}/{} odd<=211) | P1B: {}/{} (OLS={:.4}) | P2: monotonic={} | P3A: disc_OLS={:.4} rad_OLS={:.4} j_match={} | P3B: R2_20={:.6} broken={}/28 AUC_lsb={:.4} MI_lsb={:.6}b | P4: rho={}/{} (OLS={:.4}) x0/rho_18b={:.2e}",
        results.get("wall_s").unwrap().as_f64().unwrap(),
        p1a.get("good_199_exact").unwrap().as_i128().unwrap(),
        p1a.get("good_199_total").unwrap().as_i128().unwrap(),
        p1a.get("odd_211_exact").unwrap().as_i128().unwrap(),
        p1a.get("odd_211_total").unwrap().as_i128().unwrap(),
        p1b.get("instances_recovered").unwrap().as_i128().unwrap(),
        p1b.get("instances_total").unwrap().as_i128().unwrap(),
        p1b.get("ols_slope_log2_ops_vs_log2_p").unwrap().as_f64().unwrap(),
        match p2.get("strict_monotonic_rank_separation").unwrap() {
            JsonVal::Bool(b) => *b,
            _ => false,
        },
        p3a.get("ols_slope_log2_disc").unwrap().as_f64().unwrap(),
        p3a.get("ols_slope_log2_rad").unwrap().as_f64().unwrap(),
        p3a.get("cremona_j_matches").unwrap().as_i128().unwrap(),
        p3b.get("height_fit_k1_20_r2").unwrap().as_f64().unwrap(),
        p3b.get("primes_37a1_broken").unwrap().as_i128().unwrap(),
        p3b.get("predictor_auc_lsb").unwrap().as_f64().unwrap(),
        p3b.get("predictor_mi_bc_lsb_bits").unwrap().as_f64().unwrap(),
        p4.get("rho_verified").unwrap().as_i128().unwrap(),
        p4.get("targets_total").unwrap().as_i128().unwrap(),
        p4.get("rho_ols_slope").unwrap().as_f64().unwrap(),
        p4.get("x0_over_rho_ratio_18b").unwrap().as_f64().unwrap(),
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_f11_modularity_exact() {
        let f11 = compute_f11_q_expansion(211);
        let e11 = LongWeierstrass {
            a1: 0,
            a2: -1,
            a3: 1,
            a4: -10,
            a6: -20,
        };
        assert_eq!(f11[1], 1);
        assert_eq!(f11[2], -2);
        assert_eq!(f11[3], -1);
        assert_eq!(f11[5], 1);
        assert_eq!(f11[7], -2);
        let mut good_199 = 0;
        for ell in primes_up_to(199) {
            if ell == 11 {
                continue;
            }
            let a_ell = (ell as i64) + 1 - (e11.count_fp(ell) as i64);
            assert_eq!(f11[ell as usize], a_ell, "mismatch at ell={ell}");
            good_199 += 1;
        }
        assert_eq!(good_199, 45);
    }

    #[test]
    fn test_37a1_exact_multiples_and_height() {
        let mults = precompute_37a1_multiples_q(14);
        assert_eq!(
            mults[5],
            Pt37Q::Aff(BigRat::from_i64(1, 4), BigRat::from_i64(-5, 8))
        );
        assert_eq!(
            mults[8],
            Pt37Q::Aff(BigRat::from_i64(21, 25), BigRat::from_i64(-69, 125))
        );
        let Pt37Q::Aff(ref x14, _) = mults[14] else {
            panic!("expected affine");
        };
        assert_eq!(x14.num.to_dec_string(), "18526");
        assert_eq!(x14.den.to_dec_string(), "16641");
    }

    #[test]
    fn test_eea_reconstruct_exact() {
        let p = 4099u64;
        // 21/25 mod 4099
        let x = mod_mul(21, mod_inv(25, p).unwrap(), p);
        let (rec, _) = eea_rational_reconstruct(x, p);
        assert_eq!(rec, Some((21, 25)));
    }

    #[test]
    fn test_rad_u128() {
        assert_eq!(rad_u128(161_051), 11);
        assert_eq!(rad_u128(2 * 2 * 3 * 3 * 3 * 7 * 13 * 13), 2 * 3 * 7 * 13);
    }

    #[test]
    fn test_pollard_rho_w16_solves() {
        // Small prime-order curve: y^2 = x^3 + 2x + 3 mod 1009? Check a known prime-order curve:
        // y^2 = x^3 + x + 1 mod 101 -> let's count order directly
        let p = 1009u64;
        let a = 1u64;
        let b = 1u64;
        let mut cnt = 1u64;
        for x in 0..p {
            let rhs = (x * x % p * x + a * x + b) % p;
            cnt += (1 + math::legendre(rhs, p)) as u64;
        }
        // 1009, a=1, b=1: find a curve with prime order
        let mut chosen = None;
        for bb in 1..200u64 {
            let mut c = 1u64;
            for x in 0..p {
                let rhs = (x * x % p * x + a * x + bb) % p;
                c += (1 + math::legendre(rhs, p)) as u64;
            }
            if math::is_prime_u64(c) && c != p {
                chosen = Some((bb, c));
                break;
            }
        }
        let (bb, n) = chosen.unwrap();
        let _ = cnt;
        let curve = ShortCurve { p, a, b: bb, n };
        let mut g = Pt::Inf;
        for x in 1..p {
            let rhs = (x * x % p * x + a * x + bb) % p;
            if math::legendre(rhs, p) == 1 {
                for y in 0..p {
                    if (y * y) % p == rhs {
                        g = Pt::Aff(x, y);
                        break;
                    }
                }
                break;
            }
        }
        let k = 371u64;
        let q = curve.mul(k, g);
        let res = pollard_rho_w16_negation(&curve, g, q, 42);
        assert!(res.verified);
        assert_eq!(res.k_recovered, k);
    }
}
