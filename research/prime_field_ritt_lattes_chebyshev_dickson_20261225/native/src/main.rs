#![forbid(unsafe_code)]

mod arith;
mod ec;
mod ic;
mod poly;

use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use arith::{
    dickson_d1, is_prime_u64, legendre, mod_add, mod_mul, mod_pow, mod_sqrt, mod_sub,
    mutual_info_miller_madow, ols_slope, roc_auc_and_z, Fp2, SplitMix64,
};
use ec::{generate_cold_prime_curve, pollard_rho_w16_neg, Curve, Point};
use ic::{
    bergamo_lift_to_t2, chebyshev_dickson_t2_ic_break, fp_star_pollard_rho_w16,
    fp_star_power_ic_break, t2_pollard_rho_w16_neg,
};
use poly::{
    build_lattes_maps_2_to_5, dickson_poly_d6, kozen_landau_decompose_2_3, power_poly_x6,
    verify_cubic_squarefree_bezout, verify_lattes_l2_bezout, Poly,
};

fn parse_u64_field(json: &str, key: &str) -> u64 {
    let pat = format!("\"{key}\"");
    let idx = json
        .find(&pat)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &json[idx + pat.len()..];
    let colon = rest.find(':').expect("colon after key");
    let num_str: String = rest[colon + 1..]
        .chars()
        .skip_while(|c| c.is_whitespace())
        .take_while(|c| c.is_ascii_digit())
        .collect();
    num_str
        .parse::<u64>()
        .unwrap_or_else(|_| panic!("invalid integer for {key}"))
}

fn generate_t2_prime(bits: u32, rng: &mut SplitMix64) -> (u64, u64) {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let n_lo = (lo + 1) / 4;
        let n_hi = (hi + 1) / 4;
        let n = rng.gen_range(n_lo.max(5), n_hi) | 1;
        let p = 4 * n - 1;
        if p >= lo && p < hi && is_prime_u64(n) && is_prime_u64(p) {
            return (p, n);
        }
    }
}

fn generate_sophie_germain_prime(bits: u32, rng: &mut SplitMix64) -> (u64, u64) {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let q_lo = lo / 2;
        let q_hi = hi / 2;
        let q = rng.gen_range(q_lo.max(5), q_hi) | 1;
        let p = 2 * q + 1;
        if p >= lo && p < hi && is_prime_u64(q) && is_prime_u64(p) {
            return (p, q);
        }
    }
}

fn find_t2_generator(p: u64, order: u64, rng: &mut SplitMix64) -> Fp2 {
    loop {
        let t = rng.gen_range(2, p - 1);
        let z = Fp2::new(1, t, p);
        if let Some(phi) = z.torus_phi(p) {
            let g = phi.pow(4, p);
            if g != Fp2::ONE && g.re != 0 && g.im != 0 && g.pow(order, p) == Fp2::ONE {
                return g;
            }
        }
    }
}

fn find_fp_star_generator(p: u64, q: u64, rng: &mut SplitMix64) -> u64 {
    loop {
        let r = rng.gen_range(2, p - 1);
        let g = mod_mul(r, r, p);
        if g > 1 && mod_pow(g, q, p) == 1 {
            return g;
        }
    }
}

struct Panel1BitRow {
    bits: u32,
    count: usize,
    mean_fb_size: f64,
    mean_ic_trials: f64,
    mean_ic_total_ops: f64,
    mean_rho_ops: f64,
    speedup_trials: f64,
    speedup_total: f64,
}

struct Panel2BitRow {
    bits: u32,
    count: usize,
    mean_fb_size: f64,
    mean_ic_trials: f64,
    mean_ic_total_ops: f64,
    mean_rho_ops: f64,
    mean_kl_ops: f64,
    speedup_trials: f64,
    speedup_total: f64,
}

struct FeatureMetric {
    name: &'static str,
    target_label: &'static str,
    auc: f64,
    auc_z: f64,
    mi_bc_bits: f64,
}

struct Panel4BitRow {
    bits: u32,
    curves: usize,
    targets: usize,
    mean_rho_ops: f64,
    mean_rho_s: f64,
    max_restarts: u64,
}

fn run_all(seeds_json: &str) -> String {
    let t0 = Instant::now();

    let mut rng_p1_prime = SplitMix64::new(parse_u64_field(seeds_json, "panel1_prime_gen"));
    let mut rng_p1_comm = SplitMix64::new(parse_u64_field(seeds_json, "panel1_commutation_rng"));
    let mut rng_p1_ic = SplitMix64::new(parse_u64_field(seeds_json, "panel1_t2_ic_rng"));
    let mut rng_p1_rho = SplitMix64::new(parse_u64_field(seeds_json, "panel1_t2_rho_rng"));

    let mut rng_p2_prime = SplitMix64::new(parse_u64_field(seeds_json, "panel2_prime_gen"));
    let mut rng_p2_ic = SplitMix64::new(parse_u64_field(seeds_json, "panel2_fp_ic_rng"));
    let mut rng_p2_rho = SplitMix64::new(parse_u64_field(seeds_json, "panel2_fp_rho_rng"));

    let mut rng_p3_curve = SplitMix64::new(parse_u64_field(seeds_json, "panel3_cold_curve_gen"));
    let mut rng_p3_comm = SplitMix64::new(parse_u64_field(seeds_json, "panel3a_commutation_rng"));
    let mut rng_p3_lift = SplitMix64::new(parse_u64_field(seeds_json, "panel3b_lift_targets_rng"));

    let mut rng_p4_targets = SplitMix64::new(parse_u64_field(seeds_json, "panel4_rho_targets_rng"));
    let mut rng_p4_walk = SplitMix64::new(parse_u64_field(seeds_json, "panel4_rho_walk_rng"));
    let mut rng_p4_probe = SplitMix64::new(parse_u64_field(seeds_json, "panel4_probe_rng"));

    // =========================================================================
    // PANEL 1: Live Chebyshev/Dickson D_k(x, 1) Sub-Rho Break Positive Control A
    // =========================================================================
    let p1_schedule: [(u32, usize); 6] = [(12, 3), (14, 3), (16, 4), (18, 4), (20, 3), (22, 3)];
    let mut p1_comm_passed = 0usize;
    let mut p1_comm_total = 0usize;
    let mut p1_cov_passed = 0usize;
    let mut p1_cov_total = 0usize;
    let mut p1_ic_verified = 0usize;
    let mut p1_rho_verified = 0usize;
    let mut p1_rows: Vec<Panel1BitRow> = Vec::new();
    let mut p1_xs_bits: Vec<f64> = Vec::new();
    let mut p1_ys_ic_trials: Vec<f64> = Vec::new();
    let mut p1_ys_ic_total: Vec<f64> = Vec::new();
    let mut p1_ys_rho: Vec<f64> = Vec::new();
    let mut p1_total_primes = 0usize;

    for &(bits, count) in &p1_schedule {
        let mut sum_fb = 0.0;
        let mut sum_ic_tr = 0.0;
        let mut sum_ic_tot = 0.0;
        let mut sum_rho = 0.0;
        for _ in 0..count {
            p1_total_primes += 1;
            let (p, order) = generate_t2_prime(bits, &mut rng_p1_prime);
            let u = find_t2_generator(p, order, &mut rng_p1_prime);
            let x_gen = mod_add(u.re, u.re, p);

            // 100 exact commutation checks + 100 exact genus-0 covering checks per prime
            for _ in 0..100 {
                let m = rng_p1_comm.gen_range(2, order - 1);
                let n = rng_p1_comm.gen_range(2, order - 1);
                let x_rand = rng_p1_comm.gen_range(2, p - 1);
                let lhs = dickson_d1(m, dickson_d1(n, x_rand, p), p);
                let mn = ((u128::from(m) * u128::from(n)) % u128::from(p + 1)) as u64;
                // Wait: for arbitrary x in F_p, order of roots divides p-1 or p+1, so use exact u128 product.
                let mn_exact = m.saturating_mul(n);
                let rhs = if mn_exact < u64::MAX {
                    dickson_d1(mn_exact, x_rand, p)
                } else {
                    dickson_d1(mn, x_rand, p)
                };
                p1_comm_total += 1;
                if lhs == rhs {
                    p1_comm_passed += 1;
                }

                // Exact genus-0 covering: D_k(u + u^{-1}, 1) == u^k + u^{-k}
                let k_cov = rng_p1_comm.gen_range(2, order - 1);
                let uk = u.pow(k_cov, p);
                let trace_uk = mod_add(uk.re, uk.re, p);
                let dk = dickson_d1(k_cov, x_gen, p);
                p1_cov_total += 1;
                if dk == trace_uk && uk.add(uk.conj(p), p) == Fp2::new(dk, 0, p) {
                    p1_cov_passed += 1;
                }
            }

            // Live Bergamo T_2(F_p) Z[i] index-calculus break vs matched T_2 Pollard rho
            let k_secret = rng_p1_ic.gen_range(2, order - 1);
            let y_target = dickson_d1(k_secret, x_gen, p);
            let v_target = bergamo_lift_to_t2(y_target, p).expect("target lifts to T_2");

            let ic_res = chebyshev_dickson_t2_ic_break(p, order, x_gen, y_target, &mut rng_p1_ic);
            assert!(ic_res.verified && dickson_d1(ic_res.k_recovered, x_gen, p) == y_target, "T_2 IC recovery failed at {bits}b");
            debug_assert!(ic_res.la_ops > 0);
            p1_ic_verified += 1;

            let mut rho_ops_sum = 0u64;
            for _ in 0..4 {
                let (k_rho, r_ops) =
                    t2_pollard_rho_w16_neg(p, order, u, v_target, x_gen, y_target, &mut rng_p1_rho);
                assert_eq!(dickson_d1(k_rho, x_gen, p), y_target);
                rho_ops_sum += r_ops;
            }
            let rho_ops = (rho_ops_sum as f64) / 4.0;
            p1_rho_verified += 1;

            sum_fb += ic_res.fb_size as f64;
            sum_ic_tr += (ic_res.rel_trials + ic_res.indiv_trials) as f64;
            sum_ic_tot += ic_res.total_ops as f64;
            sum_rho += rho_ops;

            let log2_n = (order as f64).log2();
            p1_xs_bits.push(log2_n);
            p1_ys_ic_trials.push(((ic_res.rel_trials + ic_res.indiv_trials) as f64).log2());
            p1_ys_ic_total.push((ic_res.total_ops as f64).log2());
            p1_ys_rho.push(rho_ops.log2());
        }
        let c_f = count as f64;
        let m_tr = sum_ic_tr / c_f;
        let m_tot = sum_ic_tot / c_f;
        let m_rho = sum_rho / c_f;
        p1_rows.push(Panel1BitRow {
            bits,
            count,
            mean_fb_size: sum_fb / c_f,
            mean_ic_trials: m_tr,
            mean_ic_total_ops: m_tot,
            mean_rho_ops: m_rho,
            speedup_trials: m_rho / m_tr,
            speedup_total: m_rho / m_tot,
        });
    }
    let p1_ols_ic_trials = ols_slope(&p1_xs_bits, &p1_ys_ic_trials);
    let p1_ols_ic_total = ols_slope(&p1_xs_bits, &p1_ys_ic_total);
    let p1_ols_rho = ols_slope(&p1_xs_bits, &p1_ys_rho);

    // =========================================================================
    // PANEL 2: Live Power-Map x^k & Kozen-Landau Decomposition Positive Control B
    // =========================================================================
    let p2_schedule: [(u32, usize); 5] = [(12, 4), (14, 4), (16, 4), (18, 4), (20, 4)];
    let mut p2_ic_verified = 0usize;
    let mut p2_rho_verified = 0usize;
    let mut p2_kl_d6_verified = 0usize;
    let mut p2_kl_x6_verified = 0usize;
    let mut p2_rows: Vec<Panel2BitRow> = Vec::new();
    let mut p2_xs_bits: Vec<f64> = Vec::new();
    let mut p2_ys_ic_trials: Vec<f64> = Vec::new();
    let mut p2_ys_ic_total: Vec<f64> = Vec::new();
    let mut p2_ys_rho: Vec<f64> = Vec::new();
    let mut p2_total_primes = 0usize;

    for &(bits, count) in &p2_schedule {
        let mut sum_fb = 0.0;
        let mut sum_ic_tr = 0.0;
        let mut sum_ic_tot = 0.0;
        let mut sum_rho = 0.0;
        let mut sum_kl_ops = 0.0;
        for _ in 0..count {
            p2_total_primes += 1;
            let (p, q) = generate_sophie_germain_prime(bits, &mut rng_p2_prime);
            let g = find_fp_star_generator(p, q, &mut rng_p2_prime);
            let k_secret = rng_p2_ic.gen_range(2, q - 1);
            let y_target = mod_pow(g, k_secret, p);

            let ic_res = fp_star_power_ic_break(p, q, g, y_target, &mut rng_p2_ic);
            assert!(ic_res.verified && mod_pow(g, ic_res.k_recovered, p) == y_target, "F_p^* IC recovery failed at {bits}b");
            debug_assert!(ic_res.la_ops > 0);
            p2_ic_verified += 1;

            let mut rho_ops_sum = 0u64;
            for _ in 0..4 {
                let (k_rho, r_ops) = fp_star_pollard_rho_w16(p, q, g, y_target, &mut rng_p2_rho);
                assert_eq!(mod_pow(g, k_rho, p), y_target);
                rho_ops_sum += r_ops;
            }
            let rho_ops = (rho_ops_sum as f64) / 4.0;
            p2_rho_verified += 1;

            // Exact Kozen-Landau polynomial decomposition on D_6(x, 1) and x^6
            let d6 = dickson_poly_d6(p);
            let expected_d2 = Poly::from_coeffs(vec![p - 2, 0, 1], p);
            let expected_d3 = Poly::from_coeffs(vec![0, p - 3, 0, 1], p);
            if let Some((g_rec, h_rec, ops_d6)) = kozen_landau_decompose_2_3(&d6, p) {
                if g_rec == expected_d2 && h_rec == expected_d3 && g_rec.compose(&h_rec, p) == d6 {
                    p2_kl_d6_verified += 1;
                }
                sum_kl_ops += ops_d6 as f64;
            }
            let x6 = power_poly_x6(p);
            let expected_x2 = Poly::from_coeffs(vec![0, 0, 1], p);
            let expected_x3 = Poly::from_coeffs(vec![0, 0, 0, 1], p);
            if let Some((g_rec, h_rec, ops_x6)) = kozen_landau_decompose_2_3(&x6, p) {
                if g_rec == expected_x2 && h_rec == expected_x3 && g_rec.compose(&h_rec, p) == x6 {
                    p2_kl_x6_verified += 1;
                }
                sum_kl_ops += ops_x6 as f64;
            }

            sum_fb += ic_res.fb_size as f64;
            sum_ic_tr += (ic_res.rel_trials + ic_res.indiv_trials) as f64;
            sum_ic_tot += ic_res.total_ops as f64;
            sum_rho += rho_ops;

            let log2_q = (q as f64).log2();
            p2_xs_bits.push(log2_q);
            p2_ys_ic_trials.push(((ic_res.rel_trials + ic_res.indiv_trials) as f64).log2());
            p2_ys_ic_total.push((ic_res.total_ops as f64).log2());
            p2_ys_rho.push(rho_ops.log2());
        }
        let c_f = count as f64;
        let m_tr = sum_ic_tr / c_f;
        let m_tot = sum_ic_tot / c_f;
        let m_rho = sum_rho / c_f;
        p2_rows.push(Panel2BitRow {
            bits,
            count,
            mean_fb_size: sum_fb / c_f,
            mean_ic_trials: m_tr,
            mean_ic_total_ops: m_tot,
            mean_rho_ops: m_rho,
            mean_kl_ops: sum_kl_ops / (2.0 * c_f),
            speedup_trials: m_rho / m_tr,
            speedup_total: m_rho / m_tot,
        });
    }
    let p2_ols_ic_trials = ols_slope(&p2_xs_bits, &p2_ys_ic_trials);
    let p2_ols_ic_total = ols_slope(&p2_xs_bits, &p2_ys_ic_total);
    let p2_ols_rho = ols_slope(&p2_xs_bits, &p2_ys_rho);

    // =========================================================================
    // PANEL 3: Core Cold E(F_p) Ritt-Lattes Non-Polynomiality & Chebyshev-Lift Wall
    // =========================================================================
    let p3_bits = [12u32, 13, 14, 15, 16, 17, 18];
    let mut cold_curves: Vec<Curve> = Vec::with_capacity(28);
    for &b in &p3_bits {
        for _ in 0..4 {
            cold_curves.push(generate_cold_prime_curve(b, &mut rng_p3_curve));
        }
    }

    // 3A: Exact Lattes commutation, coprimality gcd(phi_k, psi_k^2) = 1, & deg(psi_k^2) = k^2 - 1
    let mut p3a_comm_passed = 0usize;
    let mut p3a_comm_total = 0usize;
    let mut p3a_coprime_passed = 0usize;
    let mut p3a_coprime_total = 0usize;
    let mut p3a_deg_passed = 0usize;
    let mut p3a_deg_total = 0usize;
    let mut p3c_disc_nonzero = 0usize;
    let mut p3c_squarefree_passed = 0usize;
    let mut p3c_bezout_l2_passed = 0usize;

    let comm_pairs: [(usize, usize); 10] = [
        (2, 2),
        (2, 3),
        (3, 2),
        (2, 4),
        (4, 2),
        (2, 5),
        (5, 2),
        (3, 3),
        (3, 4),
        (3, 5),
    ];

    for curve in &cold_curves {
        let p = curve.p;
        let maps = build_lattes_maps_2_to_5(curve.a, curve.b, p);
        let one = Poly::constant(1, p);
        for lm in &maps {
            p3a_coprime_total += 1;
            if lm.phi.gcd(&lm.psi_sq, p) == one {
                p3a_coprime_passed += 1;
            }
            p3a_deg_total += 1;
            let k2 = lm.k * lm.k;
            if lm.phi.deg() == Some(k2) && lm.psi_sq.deg() == Some(k2 - 1) {
                p3a_deg_passed += 1;
            }
        }
        // 10 commutation checks per curve: L_m(L_n(x(P))) == x([m*n]P)
        for &(m, n) in &comm_pairs {
            let k_pt = rng_p3_comm.gen_range(2, curve.order - 1);
            let pt = curve.scalar_mul(k_pt, curve.gen);
            let Point::Aff(xp, _) = pt else {
                unreachable!()
            };
            let lm = &maps[m - 2];
            let ln = &maps[n - 2];
            let x_n = ln.eval_x(xp, p).expect("prime order has no small torsion");
            let x_mn_lattes = lm.eval_x(x_n, p).expect("prime order has no small torsion");
            let Point::Aff(x_mn_ec, _) = curve.scalar_mul((m * n) as u64, pt) else {
                unreachable!()
            };
            p3a_comm_total += 1;
            if x_mn_lattes == x_mn_ec {
                p3a_comm_passed += 1;
            }
        }
        // 3C: Discriminant, squarefree cubic (4 branch points -> genus 1), and L_2 Bezout identity
        if curve.discriminant_core() != 0 {
            p3c_disc_nonzero += 1;
        }
        if verify_cubic_squarefree_bezout(curve.a, curve.b, p) {
            p3c_squarefree_passed += 1;
        }
        if verify_lattes_l2_bezout(curve.a, curve.b, p) {
            p3c_bezout_l2_passed += 1;
        }
    }

    // 3B: Chebyshev / Dickson u^2 - x*u + 1 = 0 lift failure on 28,000 cold E(F_p) targets
    let n_targets_per_curve = 1000usize;
    let total_lift_targets = cold_curves.len() * n_targets_per_curve;
    let mut curves_satisfying_chebyshev = 0usize;
    let mut accidental_target_matches = 0usize;
    let mut expected_random_matches = 0.0f64;

    let mut feat_leg_disc: Vec<f64> = Vec::with_capacity(total_lift_targets);
    let mut feat_trace_norm: Vec<f64> = Vec::with_capacity(total_lift_targets);
    let mut feat_sqrt_comp: Vec<f64> = Vec::with_capacity(total_lift_targets);
    let mut feat_d2_diff: Vec<f64> = Vec::with_capacity(total_lift_targets);
    let mut feat_lift_ratio: Vec<f64> = Vec::with_capacity(total_lift_targets);

    let mut lbl_msb: Vec<u8> = Vec::with_capacity(total_lift_targets);
    let mut lbl_lsb: Vec<u8> = Vec::with_capacity(total_lift_targets);
    let mut lbl_mod3: Vec<usize> = Vec::with_capacity(total_lift_targets);

    let mut bin_leg_disc: Vec<usize> = Vec::with_capacity(total_lift_targets);
    let mut bin_trace_norm: Vec<usize> = Vec::with_capacity(total_lift_targets);
    let mut bin_sqrt_comp: Vec<usize> = Vec::with_capacity(total_lift_targets);
    let mut bin_d2_diff: Vec<usize> = Vec::with_capacity(total_lift_targets);
    let mut bin_lift_ratio: Vec<usize> = Vec::with_capacity(total_lift_targets);

    for curve in &cold_curves {
        let p = curve.p;
        let Point::Aff(xg, _) = curve.gen else {
            unreachable!()
        };
        let disc_g = mod_sub(mod_mul(xg, xg, p), 4 % p, p);
        let ug_im = if legendre(disc_g, p) == 1 {
            mod_sqrt(disc_g, p).unwrap_or(0)
        } else {
            mod_sqrt(p - disc_g, p).unwrap_or(0)
        };
        let mut curve_matches = 0usize;
        expected_random_matches += (n_targets_per_curve as f64) / (p as f64);

        for _ in 0..n_targets_per_curve {
            let k = rng_p3_lift.gen_range(2, curve.order - 1);
            let Point::Aff(xq, _) = curve.scalar_mul(k, curve.gen) else {
                unreachable!()
            };
            if dickson_d1(k, xg, p) == xq {
                curve_matches += 1;
                accidental_target_matches += 1;
            }
            let disc_q = mod_sub(mod_mul(xq, xq, p), 4 % p, p);
            let leg_q = legendre(disc_q, p);
            let vq_sqrt = if leg_q >= 0 {
                mod_sqrt(disc_q, p).unwrap_or(0)
            } else {
                mod_sqrt(p - disc_q, p).unwrap_or(0)
            };
            let d2_diff = mod_sub(dickson_d1(2, xq, p), xg, p);
            let ratio_mix = mod_add(mod_mul(xq, xg, p), mod_mul(vq_sqrt, ug_im, p), p);

            let f_leg = f64::from(leg_q);
            let f_trace = (xq as f64) / (p as f64);
            let f_sqrt = (vq_sqrt as f64) / (p as f64);
            let f_d2 = (d2_diff as f64) / (p as f64);
            let f_rat = (ratio_mix as f64) / (p as f64);

            feat_leg_disc.push(f_leg);
            feat_trace_norm.push(f_trace);
            feat_sqrt_comp.push(f_sqrt);
            feat_d2_diff.push(f_d2);
            feat_lift_ratio.push(f_rat);

            bin_leg_disc.push((leg_q + 1) as usize);
            bin_trace_norm.push(((f_trace * 8.0) as usize).min(7));
            bin_sqrt_comp.push(((f_sqrt * 8.0) as usize).min(7));
            bin_d2_diff.push(((f_d2 * 8.0) as usize).min(7));
            bin_lift_ratio.push(((f_rat * 8.0) as usize).min(7));

            lbl_msb.push(u8::from(k >= curve.order / 2));
            lbl_lsb.push((k & 1) as u8);
            lbl_mod3.push((k % 3) as usize);
        }
        // A curve satisfies the Chebyshev lift law only if more than 50% of targets match.
        if curve_matches > n_targets_per_curve / 2 {
            curves_satisfying_chebyshev += 1;
        }
    }

    let lbl_msb_usize: Vec<usize> = lbl_msb.iter().map(|&v| usize::from(v)).collect();
    let lbl_lsb_usize: Vec<usize> = lbl_lsb.iter().map(|&v| usize::from(v)).collect();
    let lbl_mod3_bin: Vec<u8> = lbl_mod3.iter().map(|&v| u8::from(v == 0)).collect();

    let mut p3b_metrics: Vec<FeatureMetric> = Vec::new();
    let feature_specs: [(&'static str, &[f64], &[usize], usize); 5] = [
        ("leg_disc_Q", &feat_leg_disc, &bin_leg_disc, 3),
        ("trace_v_Q", &feat_trace_norm, &bin_trace_norm, 8),
        ("sqrt_comp_Q", &feat_sqrt_comp, &bin_sqrt_comp, 8),
        ("dickson_d2_diff", &feat_d2_diff, &bin_d2_diff, 8),
        ("lift_ratio_mix", &feat_lift_ratio, &bin_lift_ratio, 8),
    ];
    for &(fname, scores, bins, n_bins) in &feature_specs {
        let (auc_m, z_m) = roc_auc_and_z(scores, &lbl_msb);
        let mi_m = mutual_info_miller_madow(bins, &lbl_msb_usize, n_bins, 2);
        p3b_metrics.push(FeatureMetric {
            name: fname,
            target_label: "MSB(k)",
            auc: auc_m,
            auc_z: z_m,
            mi_bc_bits: mi_m,
        });

        let (auc_l, z_l) = roc_auc_and_z(scores, &lbl_lsb);
        let mi_l = mutual_info_miller_madow(bins, &lbl_lsb_usize, n_bins, 2);
        p3b_metrics.push(FeatureMetric {
            name: fname,
            target_label: "LSB(k)",
            auc: auc_l,
            auc_z: z_l,
            mi_bc_bits: mi_l,
        });

        let (auc_3, z_3) = roc_auc_and_z(scores, &lbl_mod3_bin);
        let mi_3 = mutual_info_miller_madow(bins, &lbl_mod3, n_bins, 3);
        p3b_metrics.push(FeatureMetric {
            name: fname,
            target_label: "k_mod_3",
            auc: auc_3,
            auc_z: z_3,
            mi_bc_bits: mi_3,
        });
    }

    let p3b_max_abs_z = p3b_metrics
        .iter()
        .map(|m| m.auc_z.abs())
        .fold(0.0f64, f64::max);
    let p3b_max_mi = p3b_metrics
        .iter()
        .map(|m| m.mi_bc_bits)
        .fold(0.0f64, f64::max);

    // =========================================================================
    // PANEL 4: End-to-End Live Benchmarks (Cold EC Rho vs Chebyshev Lift & Ritt Poly Probes)
    // =========================================================================
    let mut p4_rho_verified = 0usize;
    let mut p4_rho_xs: Vec<f64> = Vec::new();
    let mut p4_rho_ys: Vec<f64> = Vec::new();
    let mut p4_rho_s_all: Vec<f64> = Vec::new();
    let mut p4_rows: Vec<Panel4BitRow> = Vec::new();

    let mut p4_cheb_probe_solves = 0usize;
    let mut p4_cheb_probe_attempted = 0usize;
    let mut p4_poly_probe_solves = 0usize;
    let mut p4_poly_probe_blocked = 0usize;

    for &b in &p3_bits {
        let mut bit_ops_sum = 0.0;
        let mut bit_s_sum = 0.0;
        let mut bit_targets = 0usize;
        let mut bit_max_restarts = 0u64;
        let mut bit_curves = 0usize;

        for curve in cold_curves.iter().filter(|c| c.bits == b) {
            bit_curves += 1;
            // 4 live W=16 <-1>-Pollard rho targets per cold curve (112 total)
            for _ in 0..4 {
                let k_true = rng_p4_targets.gen_range(2, curve.order - 1);
                let q_pt = curve.scalar_mul(k_true, curve.gen);
                let (k_rec, ops, restarts) = pollard_rho_w16_neg(curve, q_pt, &mut rng_p4_walk);
                assert_eq!(curve.scalar_mul(k_rec, curve.gen), q_pt);
                p4_rho_verified += 1;
                bit_targets += 1;
                let s_val = (ops as f64) / (curve.order as f64).sqrt();
                bit_ops_sum += ops as f64;
                bit_s_sum += s_val;
                bit_max_restarts = bit_max_restarts.max(restarts);
                p4_rho_xs.push((curve.order as f64).log2());
                p4_rho_ys.push((ops as f64).log2());
                p4_rho_s_all.push(s_val);
            }

            // Probe 4: cold_ec_chebyshev_lift_probe
            // Attempt Bergamo quadratic lift u_G^2 - x(G)*u_G + 1 = 0, v_Q^2 - x(Q)*v_Q + 1 = 0
            // and solve u_G^k == v_Q in F_p^* or T_2(F_p) if both land in the same group,
            // then test whether [k_cand]G == Q on E(F_p).
            p4_cheb_probe_attempted += 1;
            let k_probe = rng_p4_probe.gen_range(2, curve.order - 1);
            let q_probe = curve.scalar_mul(k_probe, curve.gen);
            let Point::Aff(xg, _) = curve.gen else {
                unreachable!()
            };
            let Point::Aff(xq, _) = q_probe else {
                unreachable!()
            };
            if let (Some(ug), Some(vq)) = (
                bergamo_lift_to_t2(xg, curve.p),
                bergamo_lift_to_t2(xq, curve.p),
            ) {
                // Bounded baby-step check in T_2(F_p) (up to 64 steps) + inverse check
                let mut cur = Fp2::ONE;
                for j in 1u64..=64 {
                    cur = cur.mul(ug, curve.p);
                    if cur == vq || cur.conj(curve.p) == vq {
                        if curve.scalar_mul(j, curve.gen) == q_probe {
                            p4_cheb_probe_solves += 1;
                        }
                        break;
                    }
                }
            }

            // Probe 5: cold_ec_ritt_poly_decomp_probe
            // Test whether ANY Lattes map L_k(x) = phi_k(x)/psi_k(x)^2 (k in 2..=5)
            // collapses to a polynomial (deg(psi_k^2) == 0 or non-trivial gcd cancellation)
            // permitting Kozen-Landau polynomial functional decomposition.
            let maps = build_lattes_maps_2_to_5(curve.a, curve.b, curve.p);
            let mut is_poly = false;
            for lm in &maps {
                let g = lm.phi.gcd(&lm.psi_sq, curve.p);
                let red_den_deg = lm.psi_sq.deg().unwrap_or(0) - g.deg().unwrap_or(0);
                if red_den_deg == 0 {
                    is_poly = true;
                }
            }
            if is_poly {
                p4_poly_probe_solves += 1;
            } else {
                p4_poly_probe_blocked += 1;
            }
        }
        p4_rows.push(Panel4BitRow {
            bits: b,
            curves: bit_curves,
            targets: bit_targets,
            mean_rho_ops: bit_ops_sum / (bit_targets as f64),
            mean_rho_s: bit_s_sum / (bit_targets as f64),
            max_restarts: bit_max_restarts,
        });
    }

    let p4_rho_ols = ols_slope(&p4_rho_xs, &p4_rho_ys);
    let p4_rho_mean_s = p4_rho_s_all.iter().sum::<f64>() / (p4_rho_s_all.len() as f64);
    let wall_s = t0.elapsed().as_secs_f64();

    // Format exact deterministic JSON output
    let mut out = String::new();
    out.push_str("{\n");
    out.push_str("  \"study_id\": \"PRIME-RITT-LATTES-CHEBYSHEV-DICKSON-COMMUTING-EC-WALL-20261225\",\n");
    out.push_str("  \"experiment_id\": \"EXP-PCHD-001\",\n");
    out.push_str(&format!("  \"wall_s\": {wall_s:.4},\n"));

    out.push_str("  \"panel1_summary\": {\n");
    out.push_str(&format!("    \"total_primes\": {p1_total_primes},\n"));
    out.push_str(&format!("    \"commutation_passed\": {p1_comm_passed},\n"));
    out.push_str(&format!("    \"commutation_total\": {p1_comm_total},\n"));
    out.push_str(&format!("    \"covering_passed\": {p1_cov_passed},\n"));
    out.push_str(&format!("    \"covering_total\": {p1_cov_total},\n"));
    out.push_str(&format!("    \"t2_ic_verified\": {p1_ic_verified},\n"));
    out.push_str(&format!("    \"t2_rho_verified\": {p1_rho_verified},\n"));
    out.push_str(&format!("    \"ols_slope_ic_trials\": {p1_ols_ic_trials:.4},\n"));
    out.push_str(&format!("    \"ols_slope_ic_total_ops\": {p1_ols_ic_total:.4},\n"));
    out.push_str(&format!("    \"ols_slope_t2_rho_ops\": {p1_ols_rho:.4},\n"));
    let last_p1 = p1_rows.last().unwrap();
    out.push_str(&format!("    \"speedup_22b_trials\": {:.3},\n", last_p1.speedup_trials));
    out.push_str(&format!("    \"speedup_22b_total_ops\": {:.3}\n", last_p1.speedup_total));
    out.push_str("  },\n");

    out.push_str("  \"panel1_by_bits\": [\n");
    for (i, r) in p1_rows.iter().enumerate() {
        let comma = if i + 1 < p1_rows.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"bits\": {}, \"count\": {}, \"mean_fb_size\": {:.2}, \"mean_ic_trials\": {:.2}, \"mean_ic_total_ops\": {:.2}, \"mean_rho_ops\": {:.2}, \"speedup_trials\": {:.3}, \"speedup_total\": {:.3}}}{}\n",
            r.bits, r.count, r.mean_fb_size, r.mean_ic_trials, r.mean_ic_total_ops, r.mean_rho_ops, r.speedup_trials, r.speedup_total, comma
        ));
    }
    out.push_str("  ],\n");

    out.push_str("  \"panel2_summary\": {\n");
    out.push_str(&format!("    \"total_primes\": {p2_total_primes},\n"));
    out.push_str(&format!("    \"fp_ic_verified\": {p2_ic_verified},\n"));
    out.push_str(&format!("    \"fp_rho_verified\": {p2_rho_verified},\n"));
    out.push_str(&format!("    \"kozen_landau_d6_verified\": {p2_kl_d6_verified},\n"));
    out.push_str(&format!("    \"kozen_landau_x6_verified\": {p2_kl_x6_verified},\n"));
    out.push_str(&format!("    \"ols_slope_ic_trials\": {p2_ols_ic_trials:.4},\n"));
    out.push_str(&format!("    \"ols_slope_ic_total_ops\": {p2_ols_ic_total:.4},\n"));
    out.push_str(&format!("    \"ols_slope_fp_rho_ops\": {p2_ols_rho:.4},\n"));
    let last_p2 = p2_rows.last().unwrap();
    out.push_str(&format!("    \"speedup_20b_trials\": {:.3},\n", last_p2.speedup_trials));
    out.push_str(&format!("    \"speedup_20b_total_ops\": {:.3}\n", last_p2.speedup_total));
    out.push_str("  },\n");

    out.push_str("  \"panel2_by_bits\": [\n");
    for (i, r) in p2_rows.iter().enumerate() {
        let comma = if i + 1 < p2_rows.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"bits\": {}, \"count\": {}, \"mean_fb_size\": {:.2}, \"mean_ic_trials\": {:.2}, \"mean_ic_total_ops\": {:.2}, \"mean_rho_ops\": {:.2}, \"mean_kl_ops\": {:.2}, \"speedup_trials\": {:.3}, \"speedup_total\": {:.3}}}{}\n",
            r.bits, r.count, r.mean_fb_size, r.mean_ic_trials, r.mean_ic_total_ops, r.mean_rho_ops, r.mean_kl_ops, r.speedup_trials, r.speedup_total, comma
        ));
    }
    out.push_str("  ],\n");

    out.push_str("  \"panel3_summary\": {\n");
    out.push_str(&format!("    \"cold_curves\": {},\n", cold_curves.len()));
    out.push_str(&format!("    \"lattes_commutation_passed\": {p3a_comm_passed},\n"));
    out.push_str(&format!("    \"lattes_commutation_total\": {p3a_comm_total},\n"));
    out.push_str(&format!("    \"lattes_coprime_passed\": {p3a_coprime_passed},\n"));
    out.push_str(&format!("    \"lattes_coprime_total\": {p3a_coprime_total},\n"));
    out.push_str(&format!("    \"lattes_degree_passed\": {p3a_deg_passed},\n"));
    out.push_str(&format!("    \"lattes_degree_total\": {p3a_deg_total},\n"));
    out.push_str("    \"denom_degrees_k2_to_5\": [3, 8, 15, 24],\n");
    out.push_str(&format!("    \"lift_total_targets\": {total_lift_targets},\n"));
    out.push_str(&format!("    \"curves_satisfying_chebyshev\": {curves_satisfying_chebyshev},\n"));
    out.push_str(&format!("    \"accidental_target_matches\": {accidental_target_matches},\n"));
    out.push_str(&format!("    \"expected_random_matches\": {expected_random_matches:.4},\n"));
    out.push_str(&format!("    \"lift_max_abs_auc_z\": {p3b_max_abs_z:.4},\n"));
    out.push_str(&format!("    \"lift_max_mi_bc_bits\": {p3b_max_mi:.6},\n"));
    out.push_str(&format!("    \"disc_nonzero_passed\": {p3c_disc_nonzero},\n"));
    out.push_str(&format!("    \"squarefree_4branch_passed\": {p3c_squarefree_passed},\n"));
    out.push_str(&format!("    \"bezout_l2_passed\": {p3c_bezout_l2_passed}\n"));
    out.push_str("  },\n");

    out.push_str("  \"panel3b_lift_metrics\": [\n");
    for (i, m) in p3b_metrics.iter().enumerate() {
        let comma = if i + 1 < p3b_metrics.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"feature\": \"{}\", \"label\": \"{}\", \"auc\": {:.6}, \"auc_z\": {:.4}, \"mi_bc_bits\": {:.6}}}{}\n",
            m.name, m.target_label, m.auc, m.auc_z, m.mi_bc_bits, comma
        ));
    }
    out.push_str("  ],\n");

    out.push_str("  \"panel4_summary\": {\n");
    out.push_str(&format!("    \"cold_rho_verified\": {p4_rho_verified},\n"));
    out.push_str("    \"cold_rho_total\": 112,\n");
    out.push_str(&format!("    \"cold_rho_ols_slope\": {p4_rho_ols:.4},\n"));
    out.push_str(&format!("    \"cold_rho_mean_s\": {p4_rho_mean_s:.4},\n"));
    out.push_str(&format!("    \"cold_chebyshev_lift_probe_solves\": {p4_cheb_probe_solves},\n"));
    out.push_str(&format!("    \"cold_chebyshev_lift_probe_attempted\": {p4_cheb_probe_attempted},\n"));
    out.push_str(&format!("    \"cold_ritt_poly_decomp_probe_solves\": {p4_poly_probe_solves},\n"));
    out.push_str(&format!("    \"cold_ritt_poly_decomp_probe_blocked\": {p4_poly_probe_blocked}\n"));
    out.push_str("  },\n");

    out.push_str("  \"panel4_by_bits\": [\n");
    for (i, r) in p4_rows.iter().enumerate() {
        let comma = if i + 1 < p4_rows.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"bits\": {}, \"curves\": {}, \"targets\": {}, \"mean_rho_ops\": {:.2}, \"mean_rho_s\": {:.4}, \"max_restarts\": {}}}{}\n",
            r.bits, r.curves, r.targets, r.mean_rho_ops, r.mean_rho_s, r.max_restarts, comma
        ));
    }
    out.push_str("  ]\n");
    out.push_str("}\n");
    out
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;
    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = Some(PathBuf::from(&args[i]));
            }
            "--out" => {
                i += 1;
                out_path = Some(PathBuf::from(&args[i]));
            }
            other => panic!("unknown argument: {other}"),
        }
        i += 1;
    }
    let seeds_path = seeds_path.expect("usage: --seeds <SEEDS.json> --out <results.json>");
    let out_path = out_path.expect("usage: --seeds <SEEDS.json> --out <results.json>");

    let seeds_json = fs::read_to_string(&seeds_path).expect("read SEEDS.json");
    let json = run_all(&seeds_json);
    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("create output directory");
    }
    fs::write(&out_path, &json).expect("write results.json");
    println!("Wrote {} ({} bytes)", out_path.display(), json.len());
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_dickson_commutation_and_covering() {
        let mut rng = SplitMix64::new(1234567);
        let (p, order) = generate_t2_prime(14, &mut rng);
        let u = find_t2_generator(p, order, &mut rng);
        let x = mod_add(u.re, u.re, p);
        for k in [0u64, 1, 2, 3, 4, 5, 6, 17, 99, 257] {
            let uk = u.pow(k, p);
            assert_eq!(dickson_d1(k, x, p), mod_add(uk.re, uk.re, p));
        }
        assert_eq!(dickson_d1(2, dickson_d1(3, x, p), p), dickson_d1(6, x, p));
        assert_eq!(dickson_d1(5, dickson_d1(7, x, p), p), dickson_d1(35, x, p));
    }

    #[test]
    fn test_t2_and_fp_star_ic_breaks() {
        let mut rng = SplitMix64::new(7654321);
        let (p1, n1) = generate_t2_prime(14, &mut rng);
        let u = find_t2_generator(p1, n1, &mut rng);
        let x = mod_add(u.re, u.re, p1);
        let y = dickson_d1(313, x, p1);
        let r1 = chebyshev_dickson_t2_ic_break(p1, n1, x, y, &mut rng);
        assert!(r1.verified);
        assert_eq!(dickson_d1(r1.k_recovered, x, p1), y);

        let (p2, q2) = generate_sophie_germain_prime(14, &mut rng);
        let g = find_fp_star_generator(p2, q2, &mut rng);
        let y2 = mod_pow(g, 521, p2);
        let r2 = fp_star_power_ic_break(p2, q2, g, y2, &mut rng);
        assert!(r2.verified);
        assert_eq!(r2.k_recovered, 521);
    }

    #[test]
    fn test_kozen_landau_decomposition() {
        let p = 65521u64;
        let d6 = dickson_poly_d6(p);
        let (g, h, ops) = kozen_landau_decompose_2_3(&d6, p).expect("D_6 decomposes");
        assert_eq!(g.compose(&h, p), d6);
        assert!(ops <= 12);
        let x6 = power_poly_x6(p);
        let (gx, hx, ops2) = kozen_landau_decompose_2_3(&x6, p).expect("x^6 decomposes");
        assert_eq!(gx.compose(&hx, p), x6);
        assert!(ops2 <= 12);
    }

    #[test]
    fn test_lattes_maps_coprimality_commutation_and_bezout() {
        let mut rng = SplitMix64::new(9876543);
        let curve = generate_cold_prime_curve(13, &mut rng);
        let p = curve.p;
        let maps = build_lattes_maps_2_to_5(curve.a, curve.b, p);
        for lm in &maps {
            assert_eq!(lm.phi.deg(), Some(lm.k * lm.k));
            assert_eq!(lm.psi_sq.deg(), Some(lm.k * lm.k - 1));
            assert_eq!(lm.phi.gcd(&lm.psi_sq, p), Poly::constant(1, p));
            let Point::Aff(xg, _) = curve.gen else {
                unreachable!()
            };
            let Point::Aff(xkg, _) = curve.scalar_mul(lm.k as u64, curve.gen) else {
                unreachable!()
            };
            assert_eq!(lm.eval_x(xg, p), Some(xkg));
        }
        assert!(verify_lattes_l2_bezout(curve.a, curve.b, p));
        assert!(verify_cubic_squarefree_bezout(curve.a, curve.b, p));

        let target = curve.scalar_mul(777, curve.gen);
        let (k_rec, _ops, _restarts) = pollard_rho_w16_neg(&curve, target, &mut rng);
        assert_eq!(k_rec, 777);
    }
}
