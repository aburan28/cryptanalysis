#![forbid(unsafe_code)]

use prime_weierstrass_elliptic_log::*;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn fmt_f64(v: f64) -> String {
    if v.is_finite() {
        format!("{v:.8}")
    } else {
        "null".to_string()
    }
}

fn fmt_sci(v: f64) -> String {
    if v.is_finite() {
        format!("{v:.6e}")
    } else {
        "null".to_string()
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
            other => panic!("unknown argument: {other}"),
        }
        i += 1;
    }
    assert!(
        !seeds_path.is_empty() && !out_path.is_empty(),
        "usage: prime_weierstrass_elliptic_log --seeds SEEDS.json --out results.json"
    );

    let t_total = Instant::now();
    let seeds_text = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");
    let seeds = SeedsManifest::parse_json(&seeds_text).expect("failed to parse SEEDS.json");

    // =========================================================================
    // PANEL 1: Positive Control A — Live O(1) Real Elliptic Log (AGM + Carlson R_F)
    // =========================================================================
    let t_p1 = Instant::now();
    let mut rng_p1_curve = SplitMix64::new(seeds.stream("panel1_real_curve_gen"));
    let mut rng_p1_add = SplitMix64::new(seeds.stream("panel1_real_add_pairs"));
    let mut rng_p1_dlog = SplitMix64::new(seeds.stream("panel1_real_dlog_targets"));
    let mut rng_p1_wrap = SplitMix64::new(seeds.stream("panel1_real_wrap_targets"));

    let mut p1_rows_json = Vec::new();
    let mut p1_period_pass = 0usize;
    let mut p1_max_period_err = 0.0f64;
    let mut p1_max_agm_iters = 0usize;
    let mut p1_max_rf_iters = 0usize;
    let mut p1_hom_pass = 0usize;
    let mut p1_hom_total = 0usize;
    let mut p1_max_hom_err = 0.0f64;

    let mut p1_dlog_solved = 0usize;
    let mut p1_dlog_total = 0usize;
    let mut p1_max_dlog_frac_err = 0.0f64;
    let mut p1_dlog_bits_vec = Vec::new();
    let mut p1_dlog_log2_iters_vec = Vec::new();
    let mut p1_dlog_iters_sum = 0usize;

    let mut p1_wrap_id_pass = 0usize;
    let mut p1_wrap_lat_pass = 0usize;
    let mut p1_wrap_total = 0usize;
    let mut p1_max_wrap_err = 0.0f64;

    for (idx, &bits) in seeds.panel1_real_bit_schedule.iter().enumerate() {
        let e1 = 1.2 + 3.5 * rng_p1_curve.gen_f64_unit();
        let e2 = -0.3 * e1 + 0.8 * e1 * rng_p1_curve.gen_f64_unit();
        let curve = RealCurve::from_roots(e1, e2);

        // Exact period verification: omega1 == 2 * R_F(0, e1 - e2, e1 - e3)
        let (rf_half, rf_half_iters) = carlson_rf(0.0, curve.e1 - curve.e2, curve.e1 - curve.e3);
        let period_err = (2.0 * rf_half - curve.omega1).abs();
        if period_err < 1.0e-13 && curve.agm_iters < 12 && rf_half_iters < 12 {
            p1_period_pass += 1;
        }
        p1_max_period_err = p1_max_period_err.max(period_err);
        p1_max_agm_iters = p1_max_agm_iters.max(curve.agm_iters);
        p1_max_rf_iters = p1_max_rf_iters.max(rf_half_iters);

        // 100 random real point additions per curve -> 2,400 total
        let mut curve_hom_pass = 0usize;
        let mut curve_max_hom_err = 0.0f64;
        for _ in 0..100 {
            let x1 = curve.e1 + 0.05 + 25.0 * rng_p1_add.gen_f64_unit();
            let x2 = curve.e1 + 0.05 + 25.0 * rng_p1_add.gen_f64_unit();
            let s1 = (rng_p1_add.next_u64() & 1) == 0;
            let s2 = (rng_p1_add.next_u64() & 1) == 0;
            let p1 = curve.point_at_x(x1, s1);
            let p2 = curve.point_at_x(x2, s2);
            let p3 = curve.add_f64(p1, p2);
            let (z1, i1) = curve.elliptic_log(p1);
            let (z2, i2) = curve.elliptic_log(p2);
            let (z3, i3) = curve.elliptic_log(p3);
            p1_max_rf_iters = p1_max_rf_iters.max(i1).max(i2).max(i3);
            let err = curve.mod_period_dist(z3, z1 + z2);
            curve_max_hom_err = curve_max_hom_err.max(err);
            p1_max_hom_err = p1_max_hom_err.max(err);
            p1_hom_total += 1;
            if err < 1.0e-10 {
                curve_hom_pass += 1;
                p1_hom_pass += 1;
            }
        }

        // 4 O(1) direct-quotient no-wraparound E(R) ECDLP instances per curve -> 96 total
        let k_low = 1u64 << (bits - 1);
        let k_span = 1u64 << (bits - 1);
        let z_g_true = 0.35 * curve.omega1 / ((1u64 << bits) as f64);
        let g_f64 = curve.weierstrass_point(z_g_true);

        let mut curve_dlog_ok = 0usize;
        let mut curve_dlog_iters = 0usize;
        let mut curve_dlog_ns = 0u128;
        for _ in 0..4 {
            let k = k_low + rng_p1_dlog.gen_range(k_span);
            let q_f64 = curve.weierstrass_point((k as f64) * z_g_true);
            let ts = Instant::now();
            let (zg, ig) = curve.elliptic_log(g_f64);
            let (zq, iq) = curve.elliptic_log(q_f64);
            let ratio = zq / zg;
            let k_rec = ratio.round() as u64;
            curve_dlog_ns += ts.elapsed().as_nanos();
            let total_it = ig + iq;
            p1_max_rf_iters = p1_max_rf_iters.max(ig).max(iq);
            p1_dlog_iters_sum += total_it;
            curve_dlog_iters += total_it;
            p1_dlog_bits_vec.push(bits as f64);
            p1_dlog_log2_iters_vec.push((total_it as f64).log2());
            let frac_err = (ratio - k as f64).abs();
            p1_max_dlog_frac_err = p1_max_dlog_frac_err.max(frac_err);
            p1_dlog_total += 1;
            if k_rec == k {
                curve_dlog_ok += 1;
                p1_dlog_solved += 1;
            }
        }

        // 4 generic O(1)-coordinate wraparound instances per curve -> 96 total
        let wrap_bits = bits.min(20);
        let w_low = 1u64 << (wrap_bits - 1);
        let w_span = 1u64 << (wrap_bits - 1);
        let xg_wrap = curve.e1 + 0.5 + 3.0 * rng_p1_wrap.gen_f64_unit();
        let g_wrap_dd = curve.point_at_x_dd(Dd::from_f64(xg_wrap), true);
        let g_wrap_f64 = match g_wrap_dd {
            DdPoint::Affine(gx, gy) => RealPoint::Affine(gx.to_f64(), gy.to_f64()),
            DdPoint::Inf => unreachable!(),
        };
        let (zg_w, _) = curve.elliptic_log(g_wrap_f64);
        let zg_w_dd = curve.elliptic_log_dd(g_wrap_dd);
        let om_dd = curve.omega1_dd();
        let mut curve_wrap_ok = 0usize;
        let mut curve_wrap_lat_ok = 0usize;
        for _ in 0..4 {
            let kw = w_low + rng_p1_wrap.gen_range(w_span);
            let qw_dd = curve.scalar_mul_dd(kw, g_wrap_dd);
            let qw_f64 = match qw_dd {
                DdPoint::Affine(qx, qy) => RealPoint::Affine(qx.to_f64(), qy.to_f64()),
                DdPoint::Inf => unreachable!(),
            };
            let (zq_w, _) = curve.elliptic_log(qw_f64);
            // Reference (kw * z_true(G)) mod omega1_dd compared against pure f64 z(Q)
            let prod_dd = Dd::from_f64(kw as f64).dd_mul(zg_w_dd);
            let q_floor = prod_dd.dd_div(om_dd).to_f64().floor();
            let kzg_mod = prod_dd.dd_sub(Dd::from_f64(q_floor).dd_mul(om_dd)).to_f64();
            let w_err = curve.mod_period_dist(zq_w, kzg_mod);
            p1_max_wrap_err = p1_max_wrap_err.max(w_err);
            p1_wrap_total += 1;
            if w_err < 1.0e-10 {
                curve_wrap_ok += 1;
                p1_wrap_id_pass += 1;
            }
            if lattice_solve_wraparound(zg_w / curve.omega1, zq_w / curve.omega1, 1u64 << wrap_bits)
                == Some(kw)
            {
                curve_wrap_lat_ok += 1;
                p1_wrap_lat_pass += 1;
            }
        }

        p1_rows_json.push(format!(
            "    {{\"curve_idx\": {idx}, \"bits\": {bits}, \"e1\": {}, \"e2\": {}, \"e3\": {}, \"omega1\": {}, \"agm_iters\": {}, \"rf_half_iters\": {}, \"period_err\": {}, \"hom_pass\": {curve_hom_pass}, \"max_hom_err\": {}, \"dlog_ok\": {curve_dlog_ok}, \"mean_dlog_rf_iters\": {}, \"mean_dlog_ns\": {}, \"wrap_id_ok\": {curve_wrap_ok}, \"wrap_lat_ok\": {curve_wrap_lat_ok}}}",
            fmt_f64(curve.e1),
            fmt_f64(curve.e2),
            fmt_f64(curve.e3),
            fmt_f64(curve.omega1),
            curve.agm_iters,
            rf_half_iters,
            fmt_sci(period_err),
            fmt_sci(curve_max_hom_err),
            fmt_f64(curve_dlog_iters as f64 / 4.0),
            fmt_f64(curve_dlog_ns as f64 / 4.0),
        ));
    }

    let p1_ols_iters_slope = ols_slope(&p1_dlog_bits_vec, &p1_dlog_log2_iters_vec);
    let p1_mean_dlog_iters = p1_dlog_iters_sum as f64 / p1_dlog_total as f64;
    let p1_wall_ms = t_p1.elapsed().as_secs_f64() * 1000.0;

    // =========================================================================
    // PANEL 2: Positive Control B — O(log p) Smart Formal-Log on Anomalous #E=p
    // =========================================================================
    let t_p2 = Instant::now();
    let anomalous_curves = generate_anomalous_curves(
        &seeds.panel2_anomalous_bit_schedule,
        seeds.stream("panel2_anomalous_curve_gen"),
    );
    let mut rng_p2_t = SplitMix64::new(seeds.stream("panel2_anomalous_targets"));
    let mut rng_p2_rho = SplitMix64::new(seeds.stream("panel2_anomalous_rho_walks"));

    let mut p2_rows_json = Vec::new();
    let mut p2_smart_solved = 0usize;
    let mut p2_rho_solved = 0usize;
    let mut p2_total = 0usize;
    let mut p2_bits_vec = Vec::new();
    let mut p2_log2_smart_ops = Vec::new();
    let mut p2_log2_rho_ops = Vec::new();
    let mut p2_smart_ops_20b = Vec::new();
    let mut p2_rho_ops_20b = Vec::new();

    for (idx, curve) in anomalous_curves.iter().enumerate() {
        let bits = seeds.panel2_anomalous_bit_schedule[idx];
        assert_eq!(curve.order, curve.p);
        let mut c_smart_ok = 0usize;
        let mut c_rho_ok = 0usize;
        let mut c_smart_ops = 0u64;
        let mut c_rho_ops = 0u64;
        let mut c_smart_ns = 0u128;
        let mut c_rho_ns = 0u128;

        for _ in 0..4 {
            let k = 2 + rng_p2_t.gen_range(curve.p - 3);
            let q = curve.scalar_mul(k, curve.generator);

            let ts = Instant::now();
            let (k_smart, s_ops) = smart_anomalous_solve(curve, q);
            c_smart_ns += ts.elapsed().as_nanos();
            c_smart_ops += s_ops;

            let tr = Instant::now();
            let rho_seed = rng_p2_rho.next_u64();
            let rho_res = pollard_rho_negation_w16(curve, q, rho_seed);
            c_rho_ns += tr.elapsed().as_nanos();
            c_rho_ops += rho_res.group_ops;

            p2_total += 1;
            if k_smart == Some(k) && curve.scalar_mul(k_smart.unwrap(), curve.generator) == q {
                c_smart_ok += 1;
                p2_smart_solved += 1;
            }
            if rho_res.verified && rho_res.k_rec == k {
                c_rho_ok += 1;
                p2_rho_solved += 1;
            }
            p2_bits_vec.push(bits as f64);
            p2_log2_smart_ops.push((s_ops as f64).log2());
            p2_log2_rho_ops.push((rho_res.group_ops as f64).log2());
            if bits == 20 {
                p2_smart_ops_20b.push(s_ops as f64);
                p2_rho_ops_20b.push(rho_res.group_ops as f64);
            }
        }

        let mean_s_ops = c_smart_ops as f64 / 4.0;
        let mean_r_ops = c_rho_ops as f64 / 4.0;
        p2_rows_json.push(format!(
            "    {{\"curve_idx\": {idx}, \"bits\": {bits}, \"p\": {}, \"a\": {}, \"b\": {}, \"smart_ok\": {c_smart_ok}, \"rho_ok\": {c_rho_ok}, \"mean_smart_ops\": {}, \"mean_rho_ops\": {}, \"speedup_ops\": {}, \"mean_smart_us\": {}, \"mean_rho_us\": {}}}",
            curve.p,
            curve.a,
            curve.b,
            fmt_f64(mean_s_ops),
            fmt_f64(mean_r_ops),
            fmt_f64(mean_r_ops / mean_s_ops),
            fmt_f64(c_smart_ns as f64 / 4000.0),
            fmt_f64(c_rho_ns as f64 / 4000.0),
        ));
    }

    let p2_smart_ols = ols_slope(&p2_bits_vec, &p2_log2_smart_ops);
    let p2_rho_ols = ols_slope(&p2_bits_vec, &p2_log2_rho_ops);
    let p2_20b_speedup = (p2_rho_ops_20b.iter().sum::<f64>() / p2_rho_ops_20b.len() as f64)
        / (p2_smart_ops_20b.iter().sum::<f64>() / p2_smart_ops_20b.len() as f64);
    let p2_wall_ms = t_p2.elapsed().as_secs_f64() * 1000.0;

    // =========================================================================
    // PANEL 3A, 3B & PANEL 4: Cold Prime-Order E(F_p) (28 curves, 12..18b)
    // =========================================================================
    let t_p3 = Instant::now();
    let cold_curves = generate_cold_curves(
        &seeds.panel3_cold_bit_schedule,
        seeds.stream("panel3_cold_curve_gen"),
    );
    let mut rng_3a_t = SplitMix64::new(seeds.stream("panel3a_rlift_targets"));
    let mut rng_3a_hom = SplitMix64::new(seeds.stream("panel3a_rlift_hom_pairs"));
    let mut rng_3b_t = SplitMix64::new(seeds.stream("panel3b_padic_targets"));
    let mut rng_3b_fib = SplitMix64::new(seeds.stream("panel3b_fiber_shifts"));
    let mut rng_3b_ser = SplitMix64::new(seeds.stream("panel3b_formal_series_pairs"));
    let mut rng_p4_t = SplitMix64::new(seeds.stream("panel4_cold_rho_targets"));
    let mut rng_p4_w = SplitMix64::new(seeds.stream("panel4_cold_rho_walks"));

    let mut p3a_rows_json = Vec::new();
    let mut p3a_total_targets = 0usize;
    let mut p3a_solves_ok = 0usize;
    let mut p3a_curves_leaked = 0usize;
    let mut p3a_abs_r_mod_sum = 0.0f64;
    let mut p3a_abs_r_k_sum = 0.0f64;
    let mut p3a_auc_sum = 0.0f64;
    let mut p3a_theta_auc_sum = 0.0f64;
    let mut p3a_mi_bc_sum = 0.0f64;
    let mut p3a_mi_raw_sum = 0.0f64;
    let mut p3a_hom_fail = 0usize;
    let mut p3a_hom_total = 0usize;
    let mut p3a_pooled_z = Vec::with_capacity(28_000);
    let mut p3a_pooled_k = Vec::with_capacity(28_000);
    let mut p3a_pooled_mod = Vec::with_capacity(28_000);

    let mut p3b_rows_json = Vec::new();
    let mut p3b_total_targets = 0usize;
    let mut p3b_e1_landings = 0usize;
    let mut p3b_fiber_red_ok = 0usize;
    let mut p3b_fiber_otp_ok = 0usize;
    let mut p3b_solves_ok = 0usize;
    let mut p3b_curves_leaked = 0usize;
    let mut p3b_abs_r_sum = 0.0f64;
    let mut p3b_auc_sum = 0.0f64;
    let mut p3b_mi_bc_sum = 0.0f64;
    let mut p3b_mi_raw_sum = 0.0f64;
    let mut p3b_ser_hom_fail = 0usize;
    let mut p3b_ser_hom_total = 0usize;
    let mut p3b_pooled_ratio = Vec::with_capacity(28_000);
    let mut p3b_pooled_k = Vec::with_capacity(28_000);

    let mut p4_rows_json = Vec::new();
    let mut p4_rho_solved = 0usize;
    let mut p4_rho_total = 0usize;
    let mut p4_rho_restarts = 0u32;
    let mut p4_rho_s_sum = 0.0f64;
    let mut p4_rho_bytes = 0usize;
    let mut p4_bits_vec = Vec::new();
    let mut p4_log2_rho_ops = Vec::new();

    for (idx, curve) in cold_curves.iter().enumerate() {
        let bits = seeds.panel3_cold_bit_schedule[idx];
        assert_ne!(curve.order, curve.p);
        assert_eq!(gcd_u64(curve.order, curve.p), 1);

        let p_f = curve.p as f64;
        let a_cen = if curve.a <= curve.p / 2 {
            curve.a as f64
        } else {
            (curve.a as f64) - p_f
        };
        let b_cen = if curve.b <= curve.p / 2 {
            curve.b as f64
        } else {
            (curve.b as f64) - p_f
        };
        let (omega1_r, roots_r) = real_cubic_period_and_roots(a_cen / p_f, b_cen / p_f);
        let zg_r = match curve.generator {
            FpPoint::Affine(gx, gy) => naive_rlift_elliptic_log(gx, gy, curve.p, omega1_r, &roots_r),
            FpPoint::Inf => unreachable!(),
        };

        let mut zs_3a = Vec::with_capacity(1000);
        let mut thetas_3a = Vec::with_capacity(1000);
        let mut ks_3a = Vec::with_capacity(1000);
        let mut kzg_mod_3a = Vec::with_capacity(1000);
        let mut labels_3a = Vec::with_capacity(1000);

        for _ in 0..1000 {
            let k = 1 + rng_3a_t.gen_range(curve.order - 1);
            let q = curve.scalar_mul(k, curve.generator);
            if let FpPoint::Affine(qx, qy) = q {
                let zq = naive_rlift_elliptic_log(qx, qy, curve.p, omega1_r, &roots_r);
                let zq_norm = zq / omega1_r;
                let theta = ((qy as f64 - 0.5 * p_f).atan2(qx as f64 - 0.5 * p_f))
                    / (2.0 * std::f64::consts::PI);
                let k_norm = (k as f64) / (curve.order as f64);
                let kzg_m = ((k as f64) * zg_r).rem_euclid(omega1_r) / omega1_r;
                zs_3a.push(zq_norm);
                thetas_3a.push(theta);
                ks_3a.push(k_norm);
                kzg_mod_3a.push(kzg_m);
                labels_3a.push(k >= curve.order / 2);
                p3a_pooled_z.push(zq_norm);
                p3a_pooled_k.push(k_norm);
                p3a_pooled_mod.push(kzg_m);
                p3a_total_targets += 1;
            }
        }

        let mut c3a_hom_fail = 0usize;
        for _ in 0..1000 {
            let k1 = 1 + rng_3a_hom.gen_range(curve.order - 1);
            let mut k2 = 1 + rng_3a_hom.gen_range(curve.order - 1);
            if (k1 + k2).is_multiple_of(curve.order) {
                k2 = (k2 % (curve.order - 1)) + 1;
            }
            let p1 = curve.scalar_mul(k1, curve.generator);
            let p2 = curve.scalar_mul(k2, curve.generator);
            let p3 = curve.add(p1, p2);
            if let (
                FpPoint::Affine(x1, y1),
                FpPoint::Affine(x2, y2),
                FpPoint::Affine(x3, y3),
            ) = (p1, p2, p3)
            {
                let z1 = naive_rlift_elliptic_log(x1, y1, curve.p, omega1_r, &roots_r);
                let z2 = naive_rlift_elliptic_log(x2, y2, curve.p, omega1_r, &roots_r);
                let z3 = naive_rlift_elliptic_log(x3, y3, curve.p, omega1_r, &roots_r);
                let d = (z3 - (z1 + z2)).rem_euclid(omega1_r);
                let err = d.min(omega1_r - d);
                if err >= 1.0e-3 * omega1_r {
                    c3a_hom_fail += 1;
                    p3a_hom_fail += 1;
                }
                p3a_hom_total += 1;
            }
        }

        let r_mod_3a = pearson_r(&zs_3a, &kzg_mod_3a);
        let r_k_3a = pearson_r(&zs_3a, &ks_3a);
        let auc_3a = roc_auc(&zs_3a, &labels_3a);
        let theta_auc_3a = roc_auc(&thetas_3a, &labels_3a);
        let (mi_raw_3a, mi_bc_3a) = mutual_info_quantile_mm(&zs_3a, &ks_3a, 8);
        p3a_abs_r_mod_sum += r_mod_3a.abs();
        p3a_abs_r_k_sum += r_k_3a.abs();
        p3a_auc_sum += auc_3a;
        p3a_theta_auc_sum += theta_auc_3a;
        p3a_mi_raw_sum += mi_raw_3a;
        p3a_mi_bc_sum += mi_bc_3a;

        let mut chosen_lift = LiftedCurve::new(curve.p, curve.a as u128, curve.b as u128);
        let mut lg_val = 0u64;
        for bump in 0..16u128 {
            let cand = LiftedCurve::new(
                curve.p,
                (curve.a as u128) + bump * (curve.p as u128),
                (curve.b as u128) + (curve.p as u128),
            );
            let g_l = cand.hensel_lift(curve.generator, 0);
            let (ng, _) = cand.scalar_mul_counted(curve.order, g_l);
            if let Some(lg) = cand.formal_log_e1(ng) {
                if lg != 0 {
                    chosen_lift = cand;
                    lg_val = lg;
                    break;
                }
            }
        }
        let inv_lg = mod_inv(lg_val, curve.p).unwrap();

        let mut ratios_3b = Vec::with_capacity(1000);
        let mut ks_3b = Vec::with_capacity(1000);
        let mut labels_3b = Vec::with_capacity(1000);
        let mut c3b_e1 = 0usize;
        let mut c3b_otp = 0usize;

        for _ in 0..1000 {
            let k = 1 + rng_3b_t.gen_range(curve.order - 1);
            let q = curve.scalar_mul(k, curve.generator);
            let q_l = chosen_lift.hensel_lift(q, 0);
            let (nq, _) = chosen_lift.scalar_mul_counted(curve.order, q_l);
            if let Some(lq) = chosen_lift.formal_log_e1(nq) {
                c3b_e1 += 1;
                p3b_e1_landings += 1;
                let ratio_mod_p = mod_mul(lq, inv_lg, curve.p);
                let r_norm = (ratio_mod_p as f64) / p_f;
                let k_norm = (k as f64) / (curve.order as f64);
                ratios_3b.push(r_norm);
                ks_3b.push(k_norm);
                labels_3b.push(k >= curve.order / 2);
                p3b_pooled_ratio.push(r_norm);
                p3b_pooled_k.push(k_norm);

                let u_val = 1 + rng_3b_fib.gen_range(curve.p - 1);
                let u_pt = chosen_lift.kernel_point(u_val);
                let q_shifted = chosen_lift.add_complete(q_l, u_pt);
                if chosen_lift.reduce_mod_p(q_shifted) == q {
                    p3b_fiber_red_ok += 1;
                }
                let (nq_sh, _) = chosen_lift.scalar_mul_counted(curve.order, q_shifted);
                if let Some(lq_sh) = chosen_lift.formal_log_e1(nq_sh) {
                    let expected =
                        mod_add(lq, mod_mul(curve.order % curve.p, u_val, curve.p), curve.p);
                    if lq_sh == expected {
                        c3b_otp += 1;
                        p3b_fiber_otp_ok += 1;
                    }
                }
            }
            p3b_total_targets += 1;
        }

        let log_coeffs = formal_elliptic_log_series(curve.p, curve.a, curve.b, 15);
        let mut c3b_ser_fail = 0usize;
        for _ in 0..1000 {
            let k1 = 1 + rng_3b_ser.gen_range(curve.order - 1);
            let mut k2 = 1 + rng_3b_ser.gen_range(curve.order - 1);
            if (k1 + k2).is_multiple_of(curve.order) {
                k2 = (k2 % (curve.order - 1)) + 1;
            }
            let p1 = curve.scalar_mul(k1, curve.generator);
            let p2 = curve.scalar_mul(k2, curve.generator);
            let p3 = curve.add(p1, p2);
            if let (Some(t1), Some(t2), Some(t3)) = (
                formal_param_t(p1, curve.p),
                formal_param_t(p2, curve.p),
                formal_param_t(p3, curve.p),
            ) {
                let v1 = eval_poly_mod(&log_coeffs, t1, curve.p);
                let v2 = eval_poly_mod(&log_coeffs, t2, curve.p);
                let v3 = eval_poly_mod(&log_coeffs, t3, curve.p);
                if v3 != mod_add(v1, v2, curve.p) {
                    c3b_ser_fail += 1;
                    p3b_ser_hom_fail += 1;
                }
                p3b_ser_hom_total += 1;
            }
        }

        let r_3b = pearson_r(&ratios_3b, &ks_3b);
        let auc_3b = roc_auc(&ratios_3b, &labels_3b);
        let (mi_raw_3b, mi_bc_3b) = mutual_info_quantile_mm(&ratios_3b, &ks_3b, 8);
        p3b_abs_r_sum += r_3b.abs();
        p3b_auc_sum += auc_3b;
        p3b_mi_raw_sum += mi_raw_3b;
        p3b_mi_bc_sum += mi_bc_3b;

        let mut c4_rho_ok = 0usize;
        let mut c4_rlift_ok = 0usize;
        let mut c4_padic_ok = 0usize;
        let mut c4_rho_ops = 0u64;
        let mut c4_rho_ns = 0u128;

        for _ in 0..4 {
            let k = 2 + rng_p4_t.gen_range(curve.order - 3);
            let q = curve.scalar_mul(k, curve.generator);

            if let FpPoint::Affine(qx, qy) = q {
                let zq = naive_rlift_elliptic_log(qx, qy, curve.p, omega1_r, &roots_r);
                let k_dir = ((zq / zg_r).round() as i64).rem_euclid(curve.order as i64) as u64;
                let mut hit = k_dir == k && curve.scalar_mul(k_dir, curve.generator) == q;
                if !hit {
                    if let Some(k_lat) =
                        lattice_solve_wraparound(zg_r / omega1_r, zq / omega1_r, curve.order)
                    {
                        if k_lat == k && curve.scalar_mul(k_lat, curve.generator) == q {
                            hit = true;
                        }
                    }
                }
                if hit {
                    c4_rlift_ok += 1;
                    p3a_solves_ok += 1;
                }
            }

            let q_l = chosen_lift.hensel_lift(q, 0);
            let (nq, _) = chosen_lift.scalar_mul_counted(curve.order, q_l);
            if let Some(lq) = chosen_lift.formal_log_e1(nq) {
                let k_cand = mod_mul(lq, inv_lg, curve.p) % curve.order;
                if k_cand == k && curve.scalar_mul(k_cand, curve.generator) == q {
                    c4_padic_ok += 1;
                    p3b_solves_ok += 1;
                }
            }

            let tr = Instant::now();
            let rho_seed = rng_p4_w.next_u64();
            let res = pollard_rho_negation_w16(curve, q, rho_seed);
            c4_rho_ns += tr.elapsed().as_nanos();
            c4_rho_ops += res.group_ops;
            p4_rho_restarts += res.restarts;
            p4_rho_bytes = res.state_bytes;
            p4_rho_total += 1;
            if res.verified && res.k_rec == k {
                c4_rho_ok += 1;
                p4_rho_solved += 1;
            }
            p4_rho_s_sum += (res.group_ops as f64) / (curve.order as f64).sqrt();
            p4_bits_vec.push(bits as f64);
            p4_log2_rho_ops.push((res.group_ops as f64).log2());
        }

        if c4_rlift_ok > 0 {
            p3a_curves_leaked += 1;
        }
        if c4_padic_ok > 0 {
            p3b_curves_leaked += 1;
        }

        p3a_rows_json.push(format!(
            "    {{\"curve_idx\": {idx}, \"bits\": {bits}, \"p\": {}, \"n\": {}, \"solves_ok\": {c4_rlift_ok}, \"r_mod\": {}, \"r_k\": {}, \"auc\": {}, \"theta_auc\": {}, \"mi_raw_bits\": {}, \"mi_bc_bits\": {}, \"hom_fail\": {c3a_hom_fail}}}",
            curve.p,
            curve.order,
            fmt_f64(r_mod_3a),
            fmt_f64(r_k_3a),
            fmt_f64(auc_3a),
            fmt_f64(theta_auc_3a),
            fmt_f64(mi_raw_3a),
            fmt_f64(mi_bc_3a),
        ));

        p3b_rows_json.push(format!(
            "    {{\"curve_idx\": {idx}, \"bits\": {bits}, \"p\": {}, \"n\": {}, \"e1_landings\": {c3b_e1}, \"fiber_otp_ok\": {c3b_otp}, \"solves_ok\": {c4_padic_ok}, \"r_k\": {}, \"auc\": {}, \"mi_raw_bits\": {}, \"mi_bc_bits\": {}, \"series_hom_fail\": {c3b_ser_fail}}}",
            curve.p,
            curve.order,
            fmt_f64(r_3b),
            fmt_f64(auc_3b),
            fmt_f64(mi_raw_3b),
            fmt_f64(mi_bc_3b),
        ));

        let mean_ops = c4_rho_ops as f64 / 4.0;
        let mean_s = mean_ops / (curve.order as f64).sqrt();
        p4_rows_json.push(format!(
            "    {{\"curve_idx\": {idx}, \"bits\": {bits}, \"p\": {}, \"n\": {}, \"rho_ok\": {c4_rho_ok}, \"rlift_ok\": {c4_rlift_ok}, \"padic_ok\": {c4_padic_ok}, \"mean_rho_ops\": {}, \"mean_rho_s\": {}, \"mean_rho_us\": {}}}",
            curve.p,
            curve.order,
            fmt_f64(mean_ops),
            fmt_f64(mean_s),
            fmt_f64(c4_rho_ns as f64 / 4000.0),
        ));
    }

    let n_cold = cold_curves.len() as f64;
    let p3a_pooled_r_mod = pearson_r(&p3a_pooled_z, &p3a_pooled_mod);
    let p3a_pooled_r_k = pearson_r(&p3a_pooled_z, &p3a_pooled_k);
    let (_, p3a_pooled_mi_bc) = mutual_info_quantile_mm(&p3a_pooled_z, &p3a_pooled_k, 8);
    let p3b_pooled_r_k = pearson_r(&p3b_pooled_ratio, &p3b_pooled_k);
    let (_, p3b_pooled_mi_bc) = mutual_info_quantile_mm(&p3b_pooled_ratio, &p3b_pooled_k, 8);
    let p4_rho_ols = ols_slope(&p4_bits_vec, &p4_log2_rho_ops);
    let p4_mean_s = p4_rho_s_sum / p4_rho_total as f64;
    let p3_p4_wall_ms = t_p3.elapsed().as_secs_f64() * 1000.0;
    let total_wall_ms = t_total.elapsed().as_secs_f64() * 1000.0;

    let json = format!(
        r#"{{
  "study_id": "PRIME-COMPLEX-ANALYTIC-WEIERSTRASS-P-FUNCTION-ELLIPTIC-LOG-WALL-20261225",
  "experiment_id": "EXP-PWPF-001",
  "master_seed": {},
  "total_wall_ms": {},
  "panel1_summary": {{
    "curves": {},
    "period_pass": {p1_period_pass},
    "max_period_err": {},
    "max_agm_iters": {p1_max_agm_iters},
    "max_rf_iters": {p1_max_rf_iters},
    "hom_pass": {p1_hom_pass},
    "hom_total": {p1_hom_total},
    "max_hom_err": {},
    "dlog_solved": {p1_dlog_solved},
    "dlog_total": {p1_dlog_total},
    "max_dlog_frac_err": {},
    "mean_dlog_rf_iters": {},
    "dlog_iters_ols_slope": {},
    "wrap_id_pass": {p1_wrap_id_pass},
    "wrap_lat_pass": {p1_wrap_lat_pass},
    "wrap_total": {p1_wrap_total},
    "max_wrap_err": {},
    "wall_ms": {}
  }},
  "panel2_summary": {{
    "anomalous_curves": {},
    "smart_solved": {p2_smart_solved},
    "rho_solved": {p2_rho_solved},
    "total_targets": {p2_total},
    "smart_ops_ols_slope": {},
    "rho_ops_ols_slope": {},
    "speedup_ops_20b": {},
    "wall_ms": {}
  }},
  "panel3a_summary": {{
    "cold_curves": {},
    "total_targets": {p3a_total_targets},
    "solves_ok": {p3a_solves_ok},
    "solves_total": {p4_rho_total},
    "curves_leaked": {p3a_curves_leaked},
    "mean_abs_r_mod": {},
    "mean_abs_r_k": {},
    "pooled_r_mod": {},
    "pooled_r_k": {},
    "mean_auc": {},
    "mean_theta_auc": {},
    "mean_mi_raw_bits": {},
    "mean_mi_bc_bits": {},
    "pooled_mi_bc_bits": {},
    "hom_fail": {p3a_hom_fail},
    "hom_total": {p3a_hom_total},
    "hom_fail_rate": {}
  }},
  "panel3b_summary": {{
    "cold_curves": {},
    "total_targets": {p3b_total_targets},
    "e1_landings": {p3b_e1_landings},
    "fiber_red_ok": {p3b_fiber_red_ok},
    "fiber_otp_ok": {p3b_fiber_otp_ok},
    "solves_ok": {p3b_solves_ok},
    "solves_total": {p4_rho_total},
    "curves_leaked": {p3b_curves_leaked},
    "mean_abs_r_k": {},
    "pooled_r_k": {},
    "mean_auc": {},
    "mean_mi_raw_bits": {},
    "mean_mi_bc_bits": {},
    "pooled_mi_bc_bits": {},
    "series_hom_fail": {p3b_ser_hom_fail},
    "series_hom_total": {p3b_ser_hom_total},
    "series_hom_fail_rate": {}
  }},
  "panel4_summary": {{
    "cold_curves": {},
    "rho_solved": {p4_rho_solved},
    "rho_total": {p4_rho_total},
    "rho_restarts": {p4_rho_restarts},
    "rho_ops_ols_slope": {},
    "rho_mean_s": {},
    "rho_state_bytes": {p4_rho_bytes},
    "rlift_cold_solved": {p3a_solves_ok},
    "padic_cold_solved": {p3b_solves_ok},
    "wall_ms": {}
  }},
  "panel1_rows": [
{}
  ],
  "panel2_rows": [
{}
  ],
  "panel3a_rows": [
{}
  ],
  "panel3b_rows": [
{}
  ],
  "panel4_rows": [
{}
  ]
}}
"#,
        seeds.master_seed,
        fmt_f64(total_wall_ms),
        seeds.panel1_real_bit_schedule.len(),
        fmt_sci(p1_max_period_err),
        fmt_sci(p1_max_hom_err),
        fmt_sci(p1_max_dlog_frac_err),
        fmt_f64(p1_mean_dlog_iters),
        fmt_f64(p1_ols_iters_slope),
        fmt_sci(p1_max_wrap_err),
        fmt_f64(p1_wall_ms),
        anomalous_curves.len(),
        fmt_f64(p2_smart_ols),
        fmt_f64(p2_rho_ols),
        fmt_f64(p2_20b_speedup),
        fmt_f64(p2_wall_ms),
        cold_curves.len(),
        fmt_f64(p3a_abs_r_mod_sum / n_cold),
        fmt_f64(p3a_abs_r_k_sum / n_cold),
        fmt_f64(p3a_pooled_r_mod),
        fmt_f64(p3a_pooled_r_k),
        fmt_f64(p3a_auc_sum / n_cold),
        fmt_f64(p3a_theta_auc_sum / n_cold),
        fmt_f64(p3a_mi_raw_sum / n_cold),
        fmt_f64(p3a_mi_bc_sum / n_cold),
        fmt_f64(p3a_pooled_mi_bc),
        fmt_f64(p3a_hom_fail as f64 / p3a_hom_total as f64),
        cold_curves.len(),
        fmt_f64(p3b_abs_r_sum / n_cold),
        fmt_f64(p3b_pooled_r_k),
        fmt_f64(p3b_auc_sum / n_cold),
        fmt_f64(p3b_mi_raw_sum / n_cold),
        fmt_f64(p3b_mi_bc_sum / n_cold),
        fmt_f64(p3b_pooled_mi_bc),
        fmt_f64(p3b_ser_hom_fail as f64 / p3b_ser_hom_total as f64),
        cold_curves.len(),
        fmt_f64(p4_rho_ols),
        fmt_f64(p4_mean_s),
        fmt_f64(p3_p4_wall_ms),
        p1_rows_json.join(",\n"),
        p2_rows_json.join(",\n"),
        p3a_rows_json.join(",\n"),
        p3b_rows_json.join(",\n"),
        p4_rows_json.join(",\n"),
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(&out_path, &json).expect("failed to write results.json");

    println!(
        "Wave 99B done in {:.3} s | P1: {}/{} hom, {}/{} O(1) dlog (OLS={:.4}) | P2: {}/{} Smart (OLS={:.4}, 20b={:.1}x vs rho) | P3A: {}/{} cold (MI_bc={:.5}b) | P3B: {}/{} E1, {}/{} OTP, {}/{} cold (ser_fail={:.4}) | P4: {}/{} rho (OLS={:.4})",
        total_wall_ms / 1000.0,
        p1_hom_pass,
        p1_hom_total,
        p1_dlog_solved,
        p1_dlog_total,
        p1_ols_iters_slope,
        p2_smart_solved,
        p2_total,
        p2_smart_ols,
        p2_20b_speedup,
        p3a_solves_ok,
        p4_rho_total,
        p3a_pooled_mi_bc,
        p3b_e1_landings,
        p3b_total_targets,
        p3b_fiber_otp_ok,
        p3b_total_targets,
        p3b_solves_ok,
        p4_rho_total,
        p3b_ser_hom_fail as f64 / p3b_ser_hom_total as f64,
        p4_rho_solved,
        p4_rho_total,
        p4_rho_ols,
    );
}
