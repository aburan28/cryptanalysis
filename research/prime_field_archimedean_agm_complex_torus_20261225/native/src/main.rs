#![forbid(unsafe_code)]

use prime_agm_torus::*;
use std::collections::{HashMap, HashSet};
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

// ============================================================================
// Minimal Zero-Dep SEEDS.json Reader
// ============================================================================

struct SeedsConfig {
    s_p1a_curves: u64,
    s_p1a_pairs: u64,
    s_p2_curves: u64,
    s_p2_pairs: u64,
    s_p2_perm: u64,
    s_p3_curves: u64,
    s_p3_yield: u64,
    s_p3_solves: u64,
    s_p3_rho: u64,
    control1c_primes: Vec<u64>,
    panel2_bits: Vec<u32>,
    panel3_bits: Vec<u32>,
    points_per_curve: usize,
    pairs_per_curve: usize,
    fwht_len: usize,
    mi_bins: usize,
    num_permutations: usize,
    yield_targets_per_curve: usize,
    cold_targets_per_curve: usize,
    agm_pool_multiplier: usize,
}

fn extract_u64(text: &str, key: &str) -> u64 {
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
    after[..end].parse::<u64>().expect("invalid u64")
}

fn extract_u64_array(text: &str, key: &str) -> Vec<u64> {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing array key {key} in SEEDS.json"));
    let rest = &text[pos + needle.len()..];
    let lb = rest.find('[').expect("missing [");
    let rb = rest[lb..].find(']').expect("missing ]");
    let inner = &rest[lb + 1..lb + rb];
    inner
        .split(',')
        .filter_map(|tok| {
            let t = tok.trim();
            if t.is_empty() {
                None
            } else {
                Some(t.parse::<u64>().expect("invalid array element"))
            }
        })
        .collect()
}

fn load_seeds(path: &Path) -> SeedsConfig {
    let text = fs::read_to_string(path).expect("failed to read SEEDS.json");
    SeedsConfig {
        s_p1a_curves: extract_u64(&text, "panel1a_real_curves"),
        s_p1a_pairs: extract_u64(&text, "panel1a_real_pairs"),
        s_p2_curves: extract_u64(&text, "panel2_curve_gen"),
        s_p2_pairs: extract_u64(&text, "panel2_pairs"),
        s_p2_perm: extract_u64(&text, "panel2_perm_null"),
        s_p3_curves: extract_u64(&text, "panel3_curve_gen"),
        s_p3_yield: extract_u64(&text, "panel3_yield_targets"),
        s_p3_solves: extract_u64(&text, "panel3_solve_targets"),
        s_p3_rho: extract_u64(&text, "panel3_rho_walks"),
        control1c_primes: extract_u64_array(&text, "control1c_primes"),
        panel2_bits: extract_u64_array(&text, "panel2_curve_bits")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        panel3_bits: extract_u64_array(&text, "panel3_curve_bits")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        points_per_curve: extract_u64(&text, "points_per_curve") as usize,
        pairs_per_curve: extract_u64(&text, "pairs_per_curve") as usize,
        fwht_len: extract_u64(&text, "fwht_len") as usize,
        mi_bins: extract_u64(&text, "mi_bins") as usize,
        num_permutations: extract_u64(&text, "num_permutations") as usize,
        yield_targets_per_curve: extract_u64(&text, "yield_targets_per_curve") as usize,
        cold_targets_per_curve: extract_u64(&text, "cold_targets_per_curve") as usize,
        agm_pool_multiplier: extract_u64(&text, "agm_pool_multiplier") as usize,
    }
}

fn fmt_f(v: f64) -> String {
    if !v.is_finite() {
        "0.0".to_string()
    } else {
        format!("{v:.10}")
    }
}

fn fmt_e(v: f64) -> String {
    if !v.is_finite() {
        "0.0".to_string()
    } else {
        format!("{v:.6e}")
    }
}

fn fmt_ols_json(o: &OlsFit) -> String {
    format!(
        "{{\"slope\":{},\"intercept\":{},\"r2\":{},\"ci95_lo\":{},\"ci95_hi\":{}}}",
        fmt_f(o.slope),
        fmt_f(o.intercept),
        fmt_f(o.r2),
        fmt_f(o.ci95_lo),
        fmt_f(o.ci95_hi)
    )
}

// ============================================================================
// Panel 1: Positive Controls (1A, 1B, 1C)
// ============================================================================

fn run_panel1(cfg: &SeedsConfig) -> String {
    // --- Control 1A: 12 real curves (6 Delta < 0, 6 Delta > 0), 400 pairs each = 4,800 pairs ---
    let mut rng_c = SplitMix64::new(cfg.s_p1a_curves);
    let mut rng_p = SplitMix64::new(cfg.s_p1a_pairs);

    let mut real_curves: Vec<RealCurve> = Vec::with_capacity(12);
    // 6 curves with Delta < 0 (1 real root: 4 A^3 + 27 B^2 > 0)
    while real_curves.len() < 6 {
        let a = -5.0 + 15.0 * rng_c.next_f64();
        let b = -15.0 + 30.0 * rng_c.next_f64();
        let d3 = -(4.0 * a * a * a + 27.0 * b * b);
        if d3 < -25.0 {
            real_curves.push(RealCurve::new(a, b));
        }
    }
    // 6 curves with Delta > 0 (3 distinct real roots: 4 A^3 + 27 B^2 < 0)
    while real_curves.len() < 12 {
        let a = -25.0 - 15.0 * rng_c.next_f64();
        let b_max = (4.0 * (-a).powi(3) / 27.0).sqrt() * 0.75;
        let b = -b_max + 2.0 * b_max * rng_c.next_f64();
        let d3 = -(4.0 * a * a * a + 27.0 * b * b);
        if d3 > 25.0 {
            real_curves.push(RealCurve::new(a, b));
        }
    }

    let pairs_per = 400usize;
    let mut c1a_total = 0usize;
    let mut c1a_passed = 0usize;
    let mut c1a_max_err = 0.0f64;
    let mut c1a_max_period_err = 0.0f64;
    let mut c1a_rows = Vec::new();

    for (idx, c) in real_curves.iter().enumerate() {
        let per_err = (c.omega1 - c.omega1_rf).abs() / c.omega1;
        c1a_max_period_err = c1a_max_period_err.max(per_err);
        let mut curve_max = 0.0f64;
        let mut curve_pass = 0usize;

        for _ in 0..pairs_per {
            let sample_pt = |rng: &mut SplitMix64| -> (f64, f64) {
                match c.roots {
                    RootConfig::ThreeReal { e1: _, e2, e3 } if (rng.next_u64() & 1) == 0 => {
                        let x = e3 + (0.04 + 0.92 * rng.next_f64()) * (e2 - e3);
                        let y = c.eval_rhs(x).max(0.0).sqrt();
                        let sgn = if (rng.next_u64() & 1) == 0 { 1.0 } else { -1.0 };
                        (x, sgn * y)
                    }
                    _ => {
                        let x = c.e_max() + 0.15 + 12.0 * rng.next_f64();
                        let y = c.eval_rhs(x).max(0.0).sqrt();
                        let sgn = if (rng.next_u64() & 1) == 0 { 1.0 } else { -1.0 };
                        (x, sgn * y)
                    }
                }
            };
            let p = sample_pt(&mut rng_p);
            let q = sample_pt(&mut rng_p);
            let r = c.add_real(Some(p), Some(q)).expect("generic real sum non-inf");
            let up = c.torus_u(p.0, p.1 >= 0.0);
            let uq = c.torus_u(q.0, q.1 >= 0.0);
            let ur = c.torus_u(r.0, r.1 >= 0.0);
            let err = circle_dist(ur, (up + uq).rem_euclid(1.0));
            c1a_total += 1;
            curve_max = curve_max.max(err);
            c1a_max_err = c1a_max_err.max(err);
            if err < 1e-11 {
                c1a_passed += 1;
                curve_pass += 1;
            }
        }
        c1a_rows.push(format!(
            "{{\"idx\":{},\"a\":{},\"b\":{},\"three_real_roots\":{},\"omega1\":{},\"period_rel_err\":{},\"pairs\":{},\"passed\":{},\"max_err\":{}}}",
            idx,
            fmt_f(c.a),
            fmt_f(c.b),
            c.has_three_real_roots(),
            fmt_f(c.omega1),
            fmt_e(per_err),
            pairs_per,
            curve_pass,
            fmt_e(curve_max)
        ));
    }

    // --- Control 1B: E(Q) Rank-1 Curves 37a1, 43a1, 53a1 (m = 1..20) ---
    let eq_specs: [(&str, i64, i64, i64, i64); 3] = [
        ("37a1", -16, 16, 0, 4),
        ("43a1", -432, 15120, 12, 108),
        ("53a1", 5, 22, -1, 4),
    ];
    let mut c1b_total = 0usize;
    let mut c1b_phase_pass = 0usize;
    let mut c1b_recovered = 0usize;
    let mut c1b_max_err = 0.0f64;
    let mut c1b_curves_json = Vec::new();
    let mut mults_37a1: Vec<(u64, BigRat, BigRat, BigUint, f64)> = Vec::new();

    for (name, a, b, x0, y0) in eq_specs {
        let rc = RealCurve::new(a as f64, b as f64);
        let a_rat = BigRat::from_i64(a);
        let p0 = (BigRat::from_i64(x0), BigRat::from_i64(y0));
        let theta1 = rc.torus_u(x0 as f64, y0 >= 0);

        let mut cur = p0.clone();
        let mut curve_max = 0.0f64;
        let mut curve_rec = 0usize;
        let mut m_rows = Vec::new();

        for m in 1..=20u64 {
            if m > 1 {
                cur = eq_add_rat(&a_rat, Some(&cur), Some(&p0)).unwrap();
            }
            let xf = cur.0.to_f64();
            let yf = cur.1.to_f64();
            let theta_m = rc.torus_u(xf, yf >= 0.0);
            let expected = ((m as f64) * theta1).rem_euclid(1.0);
            let err = circle_dist(theta_m, expected);
            c1b_total += 1;
            curve_max = curve_max.max(err);
            c1b_max_err = c1b_max_err.max(err);
            if err < 1e-11 {
                c1b_phase_pass += 1;
            }
            // O(1) real-analytic scalar recovery via real-circle modular match against theta_1
            let mut best_m = 0u64;
            let mut best_d = 1.0f64;
            for cand in 1..=20u64 {
                let d = circle_dist(theta_m, ((cand as f64) * theta1).rem_euclid(1.0));
                if d < best_d {
                    best_d = d;
                    best_m = cand;
                }
            }
            let ok_rec = best_m == m && best_d < 1e-11;
            if ok_rec {
                c1b_recovered += 1;
                curve_rec += 1;
            }
            let d_int = cur.0.den.isqrt();
            assert_eq!(d_int.mul(&d_int), cur.0.den);
            if name == "37a1" {
                mults_37a1.push((m, cur.0.clone(), cur.1.clone(), d_int.clone(), theta_m));
            }
            m_rows.push(format!(
                "{{\"m\":{},\"d\":\"{}\",\"theta_m\":{},\"phase_err\":{},\"recovered_m\":{},\"ok\":{}}}",
                m,
                d_int.to_decimal_string(),
                fmt_f(theta_m),
                fmt_e(err),
                best_m,
                ok_rec
            ));
        }
        c1b_curves_json.push(format!(
            "{{\"name\":\"{}\",\"a\":{},\"b\":{},\"omega1\":{},\"theta1\":{},\"recovered\":{},\"max_phase_err\":{},\"multiples\":[{}]}}",
            name,
            a,
            b,
            fmt_f(rc.omega1),
            fmt_f(theta1),
            curve_rec,
            fmt_e(curve_max),
            m_rows.join(",")
        ));
    }

    // --- Control 1C: 37a1 Integral-to-Rational Decoupling Reduced Mod 16 Primes ---
    let rc37 = RealCurve::new(-16.0, 16.0);
    let mut c1c_int_evals = 0usize;
    let mut c1c_int_max_err = 0.0f64;
    let mut c1c_frac_evals = 0usize;
    let mut c1c_frac_err_sum = 0.0f64;
    let mut c1c_frac_min_err = 1.0f64;
    let mut c1c_frac_max_err = 0.0f64;
    let mut c1c_rows = Vec::new();

    for (m, x_rat, y_rat, d_int, theta_true) in &mults_37a1 {
        let is_integral = d_int.is_one();
        let mut errs = Vec::new();
        let mut jumps = Vec::new();
        let x_true_f = x_rat.to_f64();
        for &p in &cfg.control1c_primes {
            // Check good reduction for this multiple (p does not divide denominator d)
            if let (Some(xp), Some(yp)) = (x_rat.mod_prime(p), y_rat.mod_prime(p)) {
                let x_lift = center_i64(xp, p) as f64;
                let y_lift_nonneg = center_i64(yp, p) >= 0;
                let theta_mod = rc37.torus_u(x_lift, y_lift_nonneg);
                let err = circle_dist(theta_mod, *theta_true);
                let coord_jump = (x_lift - x_true_f).abs();
                errs.push(err);
                jumps.push(coord_jump);
                if is_integral {
                    c1c_int_evals += 1;
                    c1c_int_max_err = c1c_int_max_err.max(err);
                } else {
                    c1c_frac_evals += 1;
                    c1c_frac_err_sum += err;
                    c1c_frac_min_err = c1c_frac_min_err.min(err);
                    c1c_frac_max_err = c1c_frac_max_err.max(err);
                }
            }
        }
        let mean_err = errs.iter().sum::<f64>() / (errs.len().max(1) as f64);
        let max_err = errs.iter().copied().fold(0.0f64, f64::max);
        let mean_jump = jumps.iter().sum::<f64>() / (jumps.len().max(1) as f64);
        c1c_rows.push(format!(
            "{{\"m\":{},\"d\":\"{}\",\"is_integral\":{},\"primes_used\":{},\"mean_err\":{},\"max_err\":{},\"mean_coord_jump\":{}}}",
            m,
            d_int.to_decimal_string(),
            is_integral,
            errs.len(),
            fmt_e(mean_err),
            fmt_e(max_err),
            fmt_f(mean_jump)
        ));
    }
    let c1c_frac_mean_err = c1c_frac_err_sum / (c1c_frac_evals.max(1) as f64);

    format!(
        "{{\"control_1a\":{{\"num_curves\":12,\"total_pairs\":{},\"passed_pairs\":{},\"pass_rate\":{},\"max_hom_error\":{},\"max_agm_rf_period_rel_err\":{},\"curves\":[{}]}},\"control_1b\":{{\"total_targets\":{},\"phase_passed\":{},\"o1_recovered\":{},\"max_phase_error\":{},\"curves\":[{}]}},\"control_1c\":{{\"num_primes\":{},\"integral_evals\":{},\"integral_max_error\":{},\"fractional_evals\":{},\"fractional_mean_error\":{},\"fractional_min_error\":{},\"fractional_max_error\":{},\"multiples\":[{}]}}}}",
        c1a_total,
        c1a_passed,
        fmt_f(c1a_passed as f64 / c1a_total as f64),
        fmt_e(c1a_max_err),
        fmt_e(c1a_max_period_err),
        c1a_rows.join(","),
        c1b_total,
        c1b_phase_pass,
        c1b_recovered,
        fmt_e(c1b_max_err),
        c1b_curves_json.join(","),
        cfg.control1c_primes.len(),
        c1c_int_evals,
        fmt_e(c1c_int_max_err),
        c1c_frac_evals,
        fmt_f(c1c_frac_mean_err),
        fmt_e(c1c_frac_min_err),
        fmt_f(c1c_frac_max_err),
        c1c_rows.join(",")
    )
}

// ============================================================================
// Panel 2: Prime-Order E(F_p) Archimedean Torus Lift Audit (24 Curves, 3 Schemes)
// ============================================================================

#[derive(Default)]
struct SchemeAgg {
    exact_1e6_hits: usize,
    exact_1e11_hits: usize,
    total_pairs: usize,
    hom_corr_sum: f64,
    z_hom_corr_sum: f64,
    rayleigh_rank_sum: f64,
    z_rayleigh_rank_sum: f64,
    chi2_rank_sum: f64,
    z_rayleigh_raw_sum: f64,
    dlog_circ_sum: f64,
    z_dlog_circ_sum: f64,
    mi_bits_sum: f64,
    z_mi_sum: f64,
    fwht_peak_sum: f64,
    z_fwht_sum: f64,
}

fn run_panel2(cfg: &SeedsConfig) -> String {
    let mut rng_c = SplitMix64::new(cfg.s_p2_curves);
    let mut rng_p = SplitMix64::new(cfg.s_p2_pairs);
    let mut rng_perm = SplitMix64::new(cfg.s_p2_perm);

    let schemes = [
        LiftScheme::Centered,
        LiftScheme::Positive,
        LiftScheme::Normalized,
    ];
    let n_curves = cfg.panel2_bits.len();
    let n_pts = cfg.points_per_curve;
    let n_pairs = cfg.pairs_per_curve;
    let fwht_n = cfg.fwht_len;
    let mi_bins = cfg.mi_bins;
    let n_perms = cfg.num_permutations;

    let mut aggs = [
        SchemeAgg::default(),
        SchemeAgg::default(),
        SchemeAgg::default(),
    ];
    let mut curve_rows = Vec::with_capacity(n_curves);

    // Precompute k ranks for 1..=n_pts
    let k_rank: Vec<f64> = (0..n_pts)
        .map(|i| (i as f64 + 0.5) / (n_pts as f64))
        .collect();

    for (c_idx, &bits) in cfg.panel2_bits.iter().enumerate() {
        let curve = generate_prime_order_curve(bits, &mut rng_c);

        // Consecutive multiples P_k = [k]G for k = 1..=n_pts
        let mut seq_pts = Vec::with_capacity(n_pts);
        let mut cur = curve.gen;
        for _ in 0..n_pts {
            seq_pts.push(cur);
            cur = curve.add(cur, curve.gen);
        }
        let k_angles: Vec<f64> = (1..=n_pts)
            .map(|k| (k as f64) / (curve.order as f64))
            .collect();

        // Random point pairs (P_i, Q_i, P_i + Q_i)
        let mut pairs = Vec::with_capacity(n_pairs);
        for _ in 0..n_pairs {
            let k1 = 1 + rng_p.gen_range(curve.order - 1);
            let k2 = 1 + rng_p.gen_range(curve.order - 1);
            let p1 = curve.scalar_mul(k1, curve.gen);
            let p2 = curve.scalar_mul(k2, curve.gen);
            let p3 = curve.add(p1, p2);
            pairs.push((p1, p2, p3));
        }

        let mut scheme_json_parts = Vec::new();
        for (s_idx, &scheme) in schemes.iter().enumerate() {
            let rc = lift_curve(&curve, scheme);

            // --- 2A: Homomorphism Destruction on n_pairs ---
            let mut u_p = Vec::with_capacity(n_pairs);
            let mut u_q = Vec::with_capacity(n_pairs);
            let mut u_sum_pred = Vec::with_capacity(n_pairs);
            let mut u_pq = Vec::with_capacity(n_pairs);
            let mut delta_raw = Vec::with_capacity(n_pairs);
            let mut hits_1e6 = 0usize;
            let mut hits_1e11 = 0usize;

            for &(p1, p2, p3) in &pairs {
                let up = lift_point_u(&curve, &rc, scheme, p1);
                let uq = lift_point_u(&curve, &rc, scheme, p2);
                let upq = lift_point_u(&curve, &rc, scheme, p3);
                let pred = (up + uq).rem_euclid(1.0);
                let delta = (upq - up - uq).rem_euclid(1.0);
                let d0 = circle_dist(delta, 0.0);
                if d0 < 1e-6 {
                    hits_1e6 += 1;
                }
                if d0 < 1e-11 {
                    hits_1e11 += 1;
                }
                u_p.push(up);
                u_q.push(uq);
                u_sum_pred.push(pred);
                u_pq.push(upq);
                delta_raw.push(delta);
            }

            let obs_hom_corr = circular_correlation(&u_pq, &u_sum_pred);
            let obs_rayleigh_raw = rayleigh_r(&delta_raw);

            // Rank-uniformized circle defect
            let ur_p = rank_uniformize(&u_p);
            let ur_q = rank_uniformize(&u_q);
            let ur_pq = rank_uniformize(&u_pq);
            let delta_rank: Vec<f64> = (0..n_pairs)
                .map(|i| (ur_pq[i] - ur_p[i] - ur_q[i]).rem_euclid(1.0))
                .collect();
            let obs_rayleigh_rank = rayleigh_r(&delta_rank);
            let obs_chi2_rank = chi2_uniform(&delta_rank, 16);

            // 200-perm null for Panel 2A (shuffle u_pq independently of (u_p, u_q))
            let mut perm_idx: Vec<usize> = (0..n_pairs).collect();
            let mut null_hom_corr = Vec::with_capacity(n_perms);
            let mut null_ray_raw = Vec::with_capacity(n_perms);
            let mut null_ray_rank = Vec::with_capacity(n_perms);
            let mut shuf_upq = vec![0.0; n_pairs];
            let mut shuf_delta_raw = vec![0.0; n_pairs];
            let mut shuf_delta_rank = vec![0.0; n_pairs];

            for _ in 0..n_perms {
                rng_perm.shuffle(&mut perm_idx);
                for i in 0..n_pairs {
                    let j = perm_idx[i];
                    shuf_upq[i] = u_pq[j];
                    shuf_delta_raw[i] = (u_pq[j] - u_sum_pred[i]).rem_euclid(1.0);
                    shuf_delta_rank[i] = (ur_pq[j] - ur_p[i] - ur_q[i]).rem_euclid(1.0);
                }
                null_hom_corr.push(circular_correlation(&shuf_upq, &u_sum_pred));
                null_ray_raw.push(rayleigh_r(&shuf_delta_raw));
                null_ray_rank.push(rayleigh_r(&shuf_delta_rank));
            }
            let (z_hom_corr, _, _) = perm_z_score(obs_hom_corr, &null_hom_corr);
            let (z_ray_raw, _, _) = perm_z_score(obs_rayleigh_raw, &null_ray_raw);
            let (z_ray_rank, _, _) = perm_z_score(obs_rayleigh_rank, &null_ray_rank);

            // --- 2B: Discrete-Log & Spectral Correlation on seq_pts ---
            let u_seq: Vec<f64> = seq_pts
                .iter()
                .map(|&pt| lift_point_u(&curve, &rc, scheme, pt))
                .collect();
            let u_seq_rank = rank_uniformize(&u_seq);

            let obs_dlog_circ = circular_correlation(&u_seq, &k_angles);
            let obs_mi = mutual_information_quantile(&u_seq_rank, &k_rank, mi_bins);
            let obs_fwht = fwht_peak_normalized(&u_seq[..fwht_n]);

            let mut seq_idx: Vec<usize> = (0..n_pts).collect();
            let mut shuf_u = vec![0.0; n_pts];
            let mut shuf_ur = vec![0.0; n_pts];
            let mut null_dlog_circ = Vec::with_capacity(n_perms);
            let mut null_mi = Vec::with_capacity(n_perms);
            let mut null_fwht = Vec::with_capacity(n_perms);

            for _ in 0..n_perms {
                rng_perm.shuffle(&mut seq_idx);
                for i in 0..n_pts {
                    let j = seq_idx[i];
                    shuf_u[i] = u_seq[j];
                    shuf_ur[i] = u_seq_rank[j];
                }
                null_dlog_circ.push(circular_correlation(&shuf_u, &k_angles));
                null_mi.push(mutual_information_quantile(&shuf_ur, &k_rank, mi_bins));
                null_fwht.push(fwht_peak_normalized(&shuf_u[..fwht_n]));
            }
            let (z_dlog_circ, _, _) = perm_z_score(obs_dlog_circ, &null_dlog_circ);
            let (z_mi, _, _) = perm_z_score(obs_mi, &null_mi);
            let (z_fwht, _, _) = perm_z_score(obs_fwht, &null_fwht);

            let agg = &mut aggs[s_idx];
            agg.exact_1e6_hits += hits_1e6;
            agg.exact_1e11_hits += hits_1e11;
            agg.total_pairs += n_pairs;
            agg.hom_corr_sum += obs_hom_corr;
            agg.z_hom_corr_sum += z_hom_corr;
            agg.rayleigh_rank_sum += obs_rayleigh_rank;
            agg.z_rayleigh_rank_sum += z_ray_rank;
            agg.chi2_rank_sum += obs_chi2_rank;
            agg.z_rayleigh_raw_sum += z_ray_raw;
            agg.dlog_circ_sum += obs_dlog_circ;
            agg.z_dlog_circ_sum += z_dlog_circ;
            agg.mi_bits_sum += obs_mi;
            agg.z_mi_sum += z_mi;
            agg.fwht_peak_sum += obs_fwht;
            agg.z_fwht_sum += z_fwht;

            scheme_json_parts.push(format!(
                "\"{}\":{{\"hom_hits_1e6\":{},\"hom_corr\":{},\"z_hom_corr\":{},\"rayleigh_rank\":{},\"z_rayleigh_rank\":{},\"chi2_rank\":{},\"dlog_circ\":{},\"z_dlog_circ\":{},\"mi_bits\":{},\"z_mi\":{},\"fwht_peak\":{},\"z_fwht\":{}}}",
                scheme.name(),
                hits_1e6,
                fmt_f(obs_hom_corr),
                fmt_f(z_hom_corr),
                fmt_f(obs_rayleigh_rank),
                fmt_f(z_ray_rank),
                fmt_f(obs_chi2_rank),
                fmt_f(obs_dlog_circ),
                fmt_f(z_dlog_circ),
                fmt_f(obs_mi),
                fmt_f(z_mi),
                fmt_f(obs_fwht),
                fmt_f(z_fwht)
            ));
        }

        curve_rows.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"a\":{},\"b\":{},\"order\":{},\"schemes\":{{{}}}}}",
            c_idx,
            curve.bits,
            curve.p,
            curve.a,
            curve.b,
            curve.order,
            scheme_json_parts.join(",")
        ));
    }

    let sqrt_c = (n_curves as f64).sqrt();
    let nf = n_curves as f64;
    let mut scheme_summaries = Vec::new();
    let mut max_abs_z_dlog = 0.0f64;
    let mut max_abs_z_hom = 0.0f64;

    for (s_idx, &scheme) in schemes.iter().enumerate() {
        let a = &aggs[s_idx];
        let pz_hom_corr = a.z_hom_corr_sum / sqrt_c;
        let pz_ray_rank = a.z_rayleigh_rank_sum / sqrt_c;
        let pz_ray_raw = a.z_rayleigh_raw_sum / sqrt_c;
        let pz_dlog_circ = a.z_dlog_circ_sum / sqrt_c;
        let pz_mi = a.z_mi_sum / sqrt_c;
        let pz_fwht = a.z_fwht_sum / sqrt_c;
        let s_max_dlog = pz_dlog_circ.abs().max(pz_mi.abs()).max(pz_fwht.abs());
        let s_max_hom = pz_hom_corr.abs().max(pz_ray_rank.abs()).max(pz_ray_raw.abs());
        max_abs_z_dlog = max_abs_z_dlog.max(s_max_dlog);
        max_abs_z_hom = max_abs_z_hom.max(s_max_hom);

        scheme_summaries.push(format!(
            "\"{}\":{{\"total_pairs\":{},\"hom_exact_hits_1e6\":{},\"hom_exact_rate_1e6\":{},\"hom_exact_hits_1e11\":{},\"mean_hom_circ_corr\":{},\"pooled_z_hom_corr\":{},\"mean_rayleigh_rank\":{},\"expected_rayleigh_rank\":{},\"pooled_z_rayleigh_rank\":{},\"mean_chi2_16_rank\":{},\"pooled_z_rayleigh_raw\":{},\"mean_dlog_circ_corr\":{},\"pooled_z_dlog_circ\":{},\"mean_mi_bits\":{},\"pooled_z_mi\":{},\"mean_fwht_peak\":{},\"pooled_z_fwht\":{},\"max_abs_pooled_z_dlog\":{}}}",
            scheme.name(),
            a.total_pairs,
            a.exact_1e6_hits,
            fmt_f(a.exact_1e6_hits as f64 / a.total_pairs as f64),
            a.exact_1e11_hits,
            fmt_f(a.hom_corr_sum / nf),
            fmt_f(pz_hom_corr),
            fmt_f(a.rayleigh_rank_sum / nf),
            fmt_f((std::f64::consts::FRAC_PI_4 / (n_pairs as f64)).sqrt()),
            fmt_f(pz_ray_rank),
            fmt_f(a.chi2_rank_sum / nf),
            fmt_f(pz_ray_raw),
            fmt_f(a.dlog_circ_sum / nf),
            fmt_f(pz_dlog_circ),
            fmt_f(a.mi_bits_sum / nf),
            fmt_f(pz_mi),
            fmt_f(a.fwht_peak_sum / nf),
            fmt_f(pz_fwht),
            fmt_f(s_max_dlog)
        ));
    }

    format!(
        "{{\"summary\":{{\"num_curves\":{},\"points_per_curve\":{},\"total_points_per_scheme\":{},\"total_pairs_per_scheme\":{},\"num_permutations\":{},\"max_abs_pooled_z_dlog_spectral\":{},\"max_abs_pooled_z_hom\":{},\"schemes\":{{{}}}}},\"curves\":[{}]}}",
        n_curves,
        n_pts,
        n_curves * n_pts,
        n_curves * n_pairs,
        n_perms,
        fmt_f(max_abs_z_dlog),
        fmt_f(max_abs_z_hom),
        scheme_summaries.join(","),
        curve_rows.join(",")
    )
}

// ============================================================================
// Panel 3: Small-Arc Factor Base m=2 Yield & 64/64 Verified Cold Solves
// ============================================================================

fn build_pairwise_x_set(curve: &FpCurve, fb: &[FpPoint]) -> HashSet<u64> {
    let b = fb.len();
    let mut set = HashSet::with_capacity(b * b + b);
    for (i, &pi) in fb.iter().enumerate() {
        if let FpPoint::Aff(xi, _) = pi {
            set.insert(xi);
        }
        let neg_pi = curve.neg(pi);
        for &pj in &fb[i..] {
            if let FpPoint::Aff(xs, _) = curve.add(pi, pj) {
                set.insert(xs);
            }
            if let FpPoint::Aff(xd, _) = curve.add(pj, neg_pi) {
                set.insert(xd);
            }
        }
    }
    set
}

fn run_panel3(cfg: &SeedsConfig) -> String {
    let mut rng_c = SplitMix64::new(cfg.s_p3_curves);
    let mut rng_y = SplitMix64::new(cfg.s_p3_yield);
    let mut rng_t = SplitMix64::new(cfg.s_p3_solves);
    let mut rng_rho = SplitMix64::new(cfg.s_p3_rho);

    let n_curves = cfg.panel3_bits.len();
    let t_yield = cfg.yield_targets_per_curve;
    let t_cold = cfg.cold_targets_per_curve;
    let pool_mult = cfg.agm_pool_multiplier;

    let mut total_yield_trials = 0usize;
    let mut total_agm_hits = 0usize;
    let mut total_rand_hits = 0usize;
    let mut z_yield_sum = 0.0f64;

    let mut total_cold_solves = 0usize;
    let mut agm_verified = 0usize;
    let mut rho_verified = 0usize;
    let mut agm_slower_ops_curves = 0usize;
    let mut agm_slower_wall_curves = 0usize;
    let mut max_rho_bytes = 0usize;
    let mut max_agm_bytes = 0usize;

    let mut xs_logn = Vec::with_capacity(n_curves);
    let mut ys_agm_ops = Vec::with_capacity(n_curves);
    let mut ys_rho_ops = Vec::with_capacity(n_curves);
    let mut ys_agm_wall = Vec::with_capacity(n_curves);
    let mut ys_rho_wall = Vec::with_capacity(n_curves);

    let mut b18_agm_ops_sum = 0.0;
    let mut b18_rho_ops_sum = 0.0;
    let mut b18_agm_wall_sum = 0.0;
    let mut b18_rho_wall_sum = 0.0;
    let mut b18_cnt = 0usize;

    let mut curve_rows = Vec::with_capacity(n_curves);

    for (c_idx, &bits) in cfg.panel3_bits.iter().enumerate() {
        let curve = generate_prime_order_curve(bits, &mut rng_c);
        let rc = lift_curve(&curve, LiftScheme::Normalized);
        let b_size = (curve.order as f64).sqrt().ceil() as usize;

        // --- 3A: Small-Arc B_agm vs Matched Random B_rand m=2 Relation Yield ---
        let pool_n = (b_size * 8).min(((curve.order - 1) / 2) as usize);
        let mut pool: Vec<(f64, FpPoint)> = Vec::with_capacity(pool_n);
        let mut seen_x: HashMap<u64, ()> = HashMap::with_capacity(pool_n * 2);
        while pool.len() < pool_n {
            let s = 1 + rng_y.gen_range(curve.order - 1);
            let pt = curve.scalar_mul(s, curve.gen);
            if let FpPoint::Aff(x, _) = pt {
                if let std::collections::hash_map::Entry::Vacant(e) = seen_x.entry(x) {
                    e.insert(());
                    let u = lift_point_u(&curve, &rc, LiftScheme::Normalized, pt);
                    pool.push((u, pt));
                }
            }
        }

        // B_agm: smallest u(P) < tau
        let mut sorted_pool = pool.clone();
        sorted_pool.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
        let tau = sorted_pool[b_size - 1].0;
        let b_agm: Vec<FpPoint> = sorted_pool[..b_size].iter().map(|&(_, pt)| pt).collect();

        // B_rand: matched-size uniform random factor base from the same curve
        let mut shuf_pool = pool;
        rng_y.shuffle(&mut shuf_pool);
        let b_rand: Vec<FpPoint> = shuf_pool[..b_size].iter().map(|&(_, pt)| pt).collect();

        let sums_agm = build_pairwise_x_set(&curve, &b_agm);
        let sums_rand = build_pairwise_x_set(&curve, &b_rand);

        let mut hits_agm = 0usize;
        let mut hits_rand = 0usize;
        for _ in 0..t_yield {
            let r_k = 1 + rng_y.gen_range(curve.order - 1);
            if let FpPoint::Aff(xr, _) = curve.scalar_mul(r_k, curve.gen) {
                if sums_agm.contains(&xr) {
                    hits_agm += 1;
                }
                if sums_rand.contains(&xr) {
                    hits_rand += 1;
                }
            }
        }
        let p_agm = hits_agm as f64 / t_yield as f64;
        let p_rand = hits_rand as f64 / t_yield as f64;
        let p_pool = (hits_agm + hits_rand) as f64 / (2 * t_yield) as f64;
        let se = (p_pool * (1.0 - p_pool) * (2.0 / t_yield as f64)).sqrt();
        let z_yield = if se < 1e-15 { 0.0 } else { (p_agm - p_rand) / se };

        total_yield_trials += t_yield;
        total_agm_hits += hits_agm;
        total_rand_hits += hits_rand;
        z_yield_sum += z_yield;

        // --- 3B: 4 Cold Verified Solves/Curve (agm_arc_m2_ic vs pollard_rho_w16) ---
        let mut agm_ops_sum = 0.0;
        let mut rho_ops_sum = 0.0;
        let mut agm_wall_sum = 0.0;
        let mut rho_wall_sum = 0.0;
        let mut c_agm_bytes = 0usize;
        let mut c_rho_bytes = 0usize;
        let mut c_agm_ver = 0usize;
        let mut c_rho_ver = 0usize;

        for _ in 0..t_cold {
            let k_secret = 2 + rng_t.gen_range(curve.order - 3);
            let q = curve.scalar_mul(k_secret, curve.gen);
            let seed_ic = rng_t.next_u64();
            let seed_rho = rng_rho.next_u64();

            let res_ic = agm_arc_m2_ic(&curve, q, pool_mult, seed_ic);
            let res_rho = pollard_rho_w16(&curve, q, seed_rho);
            assert!(res_ic.verified && res_ic.k_rec == k_secret);
            assert!(res_rho.verified && res_rho.k_rec == k_secret);

            total_cold_solves += 1;
            if res_ic.verified {
                agm_verified += 1;
                c_agm_ver += 1;
            }
            if res_rho.verified {
                rho_verified += 1;
                c_rho_ver += 1;
            }
            agm_ops_sum += res_ic.ops30 as f64;
            rho_ops_sum += res_rho.ops30 as f64;
            agm_wall_sum += res_ic.wall_ms;
            rho_wall_sum += res_rho.wall_ms;
            c_agm_bytes = c_agm_bytes.max(res_ic.peak_bytes);
            c_rho_bytes = c_rho_bytes.max(res_rho.peak_bytes);
        }

        let agm_mean_ops = agm_ops_sum / t_cold as f64;
        let rho_mean_ops = rho_ops_sum / t_cold as f64;
        let agm_mean_wall = agm_wall_sum / t_cold as f64;
        let rho_mean_wall = rho_wall_sum / t_cold as f64;
        if agm_mean_ops > rho_mean_ops {
            agm_slower_ops_curves += 1;
        }
        if agm_mean_wall > rho_mean_wall {
            agm_slower_wall_curves += 1;
        }
        max_agm_bytes = max_agm_bytes.max(c_agm_bytes);
        max_rho_bytes = max_rho_bytes.max(c_rho_bytes);

        xs_logn.push((curve.order as f64).log2());
        ys_agm_ops.push(agm_mean_ops.log2());
        ys_rho_ops.push(rho_mean_ops.log2());
        ys_agm_wall.push(agm_mean_wall.max(1e-6).log2());
        ys_rho_wall.push(rho_mean_wall.max(1e-6).log2());

        if bits == 18 {
            b18_agm_ops_sum += agm_mean_ops;
            b18_rho_ops_sum += rho_mean_ops;
            b18_agm_wall_sum += agm_mean_wall;
            b18_rho_wall_sum += rho_mean_wall;
            b18_cnt += 1;
        }

        curve_rows.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"order\":{},\"b_size\":{},\"tau\":{},\"agm_hits\":{},\"rand_hits\":{},\"agm_yield\":{},\"rand_yield\":{},\"z_yield\":{},\"agm_ver\":{},\"rho_ver\":{},\"agm_mean_ops30\":{},\"rho_mean_ops30\":{},\"agm_mean_wall_ms\":{},\"rho_mean_wall_ms\":{},\"agm_peak_bytes\":{},\"rho_peak_bytes\":{}}}",
            c_idx,
            bits,
            curve.p,
            curve.order,
            b_size,
            fmt_f(tau),
            hits_agm,
            hits_rand,
            fmt_f(p_agm),
            fmt_f(p_rand),
            fmt_f(z_yield),
            c_agm_ver,
            c_rho_ver,
            fmt_f(agm_mean_ops),
            fmt_f(rho_mean_ops),
            fmt_f(agm_mean_wall),
            fmt_f(rho_mean_wall),
            c_agm_bytes,
            c_rho_bytes
        ));
    }

    // t_{0.975, df=14} = 2.1448
    let t_crit = 2.1448;
    let ols_agm_ops = ols_fit(&xs_logn, &ys_agm_ops, t_crit);
    let ols_rho_ops = ols_fit(&xs_logn, &ys_rho_ops, t_crit);
    let ols_agm_wall = ols_fit(&xs_logn, &ys_agm_wall, t_crit);
    let ols_rho_wall = ols_fit(&xs_logn, &ys_rho_wall, t_crit);

    let pooled_z_yield = z_yield_sum / (n_curves as f64).sqrt();
    let agm_yield_all = total_agm_hits as f64 / total_yield_trials as f64;
    let rand_yield_all = total_rand_hits as f64 / total_yield_trials as f64;
    let yield_ratio = agm_yield_all / rand_yield_all.max(1e-15);

    let b18_ops_ratio = if b18_cnt > 0 {
        b18_agm_ops_sum / b18_rho_ops_sum
    } else {
        0.0
    };
    let b18_wall_ratio = if b18_cnt > 0 {
        b18_agm_wall_sum / b18_rho_wall_sum
    } else {
        0.0
    };

    format!(
        "{{\"summary\":{{\"num_curves\":{},\"total_yield_trials\":{},\"total_agm_hits\":{},\"total_rand_hits\":{},\"agm_yield\":{},\"rand_yield\":{},\"yield_ratio\":{},\"pooled_z_yield\":{},\"total_cold_solves\":{},\"agm_ic_verified\":{},\"rho_verified\":{},\"agm_slower_ops30_curves\":{},\"agm_slower_wall_curves\":{},\"max_agm_ic_peak_bytes\":{},\"max_rho_peak_bytes\":{},\"bits_18_ops30_ratio_agm_over_rho\":{},\"bits_18_wall_ratio_agm_over_rho\":{},\"ols_ops30_agm_ic\":{},\"ols_ops30_rho_w16\":{},\"ols_wall_agm_ic\":{},\"ols_wall_rho_w16\":{}}},\"curves\":[{}]}}",
        n_curves,
        total_yield_trials,
        total_agm_hits,
        total_rand_hits,
        fmt_f(agm_yield_all),
        fmt_f(rand_yield_all),
        fmt_f(yield_ratio),
        fmt_f(pooled_z_yield),
        total_cold_solves,
        agm_verified,
        rho_verified,
        agm_slower_ops_curves,
        agm_slower_wall_curves,
        max_agm_bytes,
        max_rho_bytes,
        fmt_f(b18_ops_ratio),
        fmt_f(b18_wall_ratio),
        fmt_ols_json(&ols_agm_ops),
        fmt_ols_json(&ols_rho_ops),
        fmt_ols_json(&ols_agm_wall),
        fmt_ols_json(&ols_rho_wall),
        curve_rows.join(",")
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
    assert!(!seeds_path.is_empty(), "--seeds is required");
    assert!(!out_path.is_empty(), "--out is required");

    let t_start = Instant::now();
    let cfg = load_seeds(Path::new(&seeds_path));

    let t1 = Instant::now();
    let p1 = run_panel1(&cfg);
    let p1_s = t1.elapsed().as_secs_f64();

    let t2 = Instant::now();
    let p2 = run_panel2(&cfg);
    let p2_s = t2.elapsed().as_secs_f64();

    let t3 = Instant::now();
    let p3 = run_panel3(&cfg);
    let p3_s = t3.elapsed().as_secs_f64();

    let total_s = t_start.elapsed().as_secs_f64();

    let json = format!(
        "{{\n  \"study_id\": \"PRIME-ARCHIMEDEAN-AGM-COMPLEX-TORUS-20261225\",\n  \"timing_s\": {{\"panel1\":{},\"panel2\":{},\"panel3\":{},\"total\":{}}},\n  \"panel1_controls\": {},\n  \"panel2_lift_audit\": {},\n  \"panel3_small_arc\": {}\n}}\n",
        fmt_f(p1_s),
        fmt_f(p2_s),
        fmt_f(p3_s),
        fmt_f(total_s),
        p1,
        p2,
        p3
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create output dir");
    }
    fs::write(&out_path, json).expect("failed to write results.json");
    eprintln!(
        "Wave 63A completed in {:.3}s (P1 {:.3}s, P2 {:.3}s, P3 {:.3}s) -> {}",
        total_s, p1_s, p2_s, p3_s, out_path
    );
}
