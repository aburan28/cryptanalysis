#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use prime_sos_qubo::{
    analyze_landscape_exhaustive, analyze_landscape_sampled, build_lasserre_objective,
    build_moment_structure, eigen_max_residual, eval_convex_qubo, eval_hamming_x, eval_l1_torus_x,
    eval_l2_xy, evaluate_moment_rounding, fwht_spin, generate_anomalous_curve,
    generate_prime_order_curve, jacobi_eigen, ols_slope, planted_ising_walsh, planted_maxcut_walsh,
    solve_lasserre_sdp, solve_parallel_tempering_ec, solve_pollard_rho_w16,
    solve_positive_control_solvers, solve_simulated_annealing_ec, solve_steepest_descent_ec,
    symmetric_eigen, walsh_spectrum_from_coeffs, LandscapeStats, LivePotential, Point,
    SosInstanceResult, SplitMix64,
};

fn extract_u64_key(json: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = json
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &json[pos + needle.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let digits: String = after
        .chars()
        .take_while(|c| c.is_ascii_digit())
        .collect();
    digits
        .parse::<u64>()
        .unwrap_or_else(|_| panic!("invalid u64 for key {key}: {digits}"))
}

fn format_f64(v: f64) -> String {
    if !v.is_finite() {
        "0.0".to_string()
    } else {
        format!("{v:.8}")
    }
}

fn json_str(s: &str) -> String {
    let escaped = s.replace('\\', "\\\\").replace('"', "\\\"");
    format!("\"{escaped}\"")
}

fn main() {
    let t_start = Instant::now();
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
            other => panic!("unexpected argument: {other}"),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty(), "missing --seeds");
    assert!(!out_path.is_empty(), "missing --out");

    let seeds_text = fs::read_to_string(&seeds_path).expect("read SEEDS.json");
    let s_p1_curve = extract_u64_key(&seeds_text, "panel1_curve_gen");
    let s_p1_k = extract_u64_key(&seeds_text, "panel1_target_k");
    let s_p1_s3 = extract_u64_key(&seeds_text, "panel1_s3_target");
    let s_p1_b16 = extract_u64_key(&seeds_text, "panel1_b16_sample");
    let s_p1_anom = extract_u64_key(&seeds_text, "panel1_anomalous_gen");
    let s_p1_qubo = extract_u64_key(&seeds_text, "panel1_qubo_ctrl");

    let s_p2_curve = extract_u64_key(&seeds_text, "panel2_curve_gen");
    let s_p2_k = extract_u64_key(&seeds_text, "panel2_target_k");
    let s_p2_gw = extract_u64_key(&seeds_text, "panel2_gw_hyperplanes");
    let s_p2_planted = extract_u64_key(&seeds_text, "panel2_planted_ctrl");
    let s_p2_anom = extract_u64_key(&seeds_text, "panel2_anomalous_gen");

    let s_p3_curve = extract_u64_key(&seeds_text, "panel3_curve_gen");
    let s_p3_k = extract_u64_key(&seeds_text, "panel3_target_k");
    let s_p3_sa = extract_u64_key(&seeds_text, "panel3_sa_rng");
    let s_p3_pt = extract_u64_key(&seeds_text, "panel3_pt_rng");
    let s_p3_sd = extract_u64_key(&seeds_text, "panel3_sd_rng");
    let s_p3_rho = extract_u64_key(&seeds_text, "panel3_rho_rng");
    let s_p3_pos = extract_u64_key(&seeds_text, "panel3_pos_ctrl");

    // ========================================================================
    // Eigensolver calibration cross-check (Householder+QL vs Cyclic Jacobi)
    // ========================================================================
    let mut max_eigen_residual = 0.0f64;
    let mut max_jacobi_diff = 0.0f64;
    {
        let mut rng_cal = SplitMix64::new(s_p2_gw ^ 0x55aa_55aa);
        for dim in [11usize, 22usize] {
            let mut mat = vec![0.0; dim * dim];
            for r in 0..dim {
                for c in r..dim {
                    let v = rng_cal.next_f64() * 2.0 - 1.0;
                    mat[r * dim + c] = v;
                    mat[c * dim + r] = v;
                }
            }
            let (v1, u1) = symmetric_eigen(&mat, dim);
            let (v2, _) = jacobi_eigen(&mat, dim);
            max_eigen_residual = max_eigen_residual.max(eigen_max_residual(&mat, &v1, &u1, dim));
            for k in 0..dim {
                max_jacobi_diff = max_jacobi_diff.max((v1[k] - v2[k]).abs());
            }
        }
        assert!(max_eigen_residual < 1e-8, "eigensolver residual exceeded 1e-8");
        assert!(max_jacobi_diff < 1e-8, "Jacobi cross-check diff exceeded 1e-8");
    }

    // ========================================================================
    // PANEL 1: QUBO/Ising Hypercube Energy-Landscape Audit (32 curves, 10..16b)
    // ========================================================================
    let mut rng_p1_curve = SplitMix64::new(s_p1_curve);
    let mut rng_p1_k = SplitMix64::new(s_p1_k);
    let mut rng_p1_s3 = SplitMix64::new(s_p1_s3);
    let mut rng_p1_b16 = SplitMix64::new(s_p1_b16);
    let mut rng_p1_anom = SplitMix64::new(s_p1_anom);
    let mut rng_p1_qubo = SplitMix64::new(s_p1_qubo);

    let mut panel1_rows: Vec<LandscapeStats> = Vec::new();
    let mut panel1_controls: Vec<LandscapeStats> = Vec::new();
    let mut s3_identity_checks = 0usize;
    let mut s3_identity_passed = 0usize;
    let mut anom_psi_checks = 0usize;
    let mut anom_psi_passed = 0usize;

    let mut global_curve_idx = 0usize;
    for &bits in &[10usize, 12, 14, 16] {
        let n = 1usize << bits;
        let half_bits = bits / 2;
        let half_n = 1usize << half_bits;

        for c_local in 0..8usize {
            let is_j0 = c_local >= 6;
            let curve = generate_prime_order_curve(bits, is_j0, &mut rng_p1_curve);
            let k_star = (1 + rng_p1_k.gen_range((n - 1) as u64)) as usize;
            let q = curve.scalar_mul(k_star as u64, curve.gen);
            let (x_q, y_q) = match q {
                Point::Aff(x, y) => (x, y),
                Point::Inf => unreachable!(),
            };

            // Enumerate all 2^b points [k]P incrementally via single addition per step.
            let mut e_l1 = vec![0.0f64; n];
            let mut e_ham = vec![0.0f64; n];
            let mut e_l2 = vec![0.0f64; n];
            let mut sol_x = vec![false; n];
            let mut sol_xy = vec![false; n];

            let mut cur = Point::Inf;
            for k in 0..n {
                e_l1[k] = eval_l1_torus_x(cur, x_q, curve.p);
                e_ham[k] = eval_hamming_x(cur, x_q, bits);
                e_l2[k] = eval_l2_xy(cur, x_q, y_q, curve.p);
                if let Point::Aff(x, y) = cur {
                    if x == x_q {
                        sol_x[k] = true;
                        if y == y_q {
                            sol_xy[k] = true;
                        }
                    }
                }
                cur = curve.add(cur, curve.gen);
            }

            // Semaev S_3 pair-search hypercube z = (i, j) in {0,1}^{b/2} x {0,1}^{b/2}.
            let base_pts = curve.canonical_points(half_n);
            assert_eq!(base_pts.len(), half_n);
            let i_star = rng_p1_s3.gen_range(half_n as u64) as usize;
            let mut j_star = rng_p1_s3.gen_range(half_n as u64) as usize;
            if j_star == i_star {
                j_star = (j_star + 1) % half_n;
            }
            let q_s3 = curve.add(base_pts[i_star], base_pts[j_star]);
            let x_q_s3 = match q_s3 {
                Point::Aff(x, _) => x,
                Point::Inf => panic!("canonical points cannot sum to Inf"),
            };
            let base_xs: Vec<u64> = base_pts
                .iter()
                .map(|pt| match *pt {
                    Point::Aff(x, _) => x,
                    Point::Inf => unreachable!(),
                })
                .collect();
            let s3_check = curve.semaev_s3(base_xs[i_star], base_xs[j_star], x_q_s3);
            s3_identity_checks += 1;
            if s3_check == 0 {
                s3_identity_passed += 1;
            }
            assert_eq!(s3_check, 0, "S_3 identity failed");

            let mut e_s3 = vec![0.0f64; n];
            let mut sol_s3 = vec![false; n];
            let pf = curve.p as f64;
            for (i, &xi) in base_xs.iter().enumerate() {
                for (j, &xj) in base_xs.iter().enumerate() {
                    let r = curve.semaev_s3(xi, xj, x_q_s3);
                    let idx = (i << half_bits) | j;
                    let d = r.min(curve.p - r);
                    e_s3[idx] = (d as f64) / pf;
                    if r == 0 {
                        sol_s3[idx] = true;
                    }
                }
            }

            let kind_str = if is_j0 { "j0" } else { "generic" };
            let potentials: [(&str, &[f64], &[bool]); 4] = [
                ("l1_torus_x", &e_l1, &sol_x),
                ("hamming_x", &e_ham, &sol_x),
                ("l2_xy", &e_l2, &sol_xy),
                ("residue_s3", &e_s3, &sol_s3),
            ];
            for (pname, ev, sv) in potentials {
                let st = if bits <= 14 {
                    analyze_landscape_exhaustive(
                        bits,
                        global_curve_idx,
                        kind_str,
                        pname,
                        curve.p,
                        curve.order,
                        ev,
                        sv,
                    )
                } else {
                    analyze_landscape_sampled(
                        bits,
                        global_curve_idx,
                        kind_str,
                        pname,
                        curve.p,
                        curve.order,
                        ev,
                        sv,
                        16_384,
                        &mut rng_p1_b16,
                    )
                };
                panel1_rows.push(st);
            }
            global_curve_idx += 1;
        }

        // Positive Controls at each b in {10, 12, 14, 16}:
        // (1) True anomalous curve (#E(F_p) = p) with Smart p-adic lift
        let anom = generate_anomalous_curve(bits, &mut rng_p1_anom);
        let k_star_a = (1 + rng_p1_anom.gen_range((n - 1) as u64)) as usize;
        let q_a = anom.curve.scalar_mul(k_star_a as u64, anom.curve.gen);
        let psi_q = anom.psi(q_a);
        assert_eq!(psi_q as usize, k_star_a);

        // Verify Smart p-adic formal-group homomorphism psi([k]P) = k on 16 deterministic points.
        for t in 0..16u64 {
            let kt = 1 + ((k_star_a as u64).wrapping_add(t * 97) % (n as u64 - 1));
            let pt_t = anom.curve.scalar_mul(kt, anom.curve.gen);
            anom_psi_checks += 1;
            if anom.psi(pt_t) == kt {
                anom_psi_passed += 1;
            }
            assert_eq!(anom.psi(pt_t), kt);
        }

        // Since psi([k]P) = k mod p is proven exact on the anomalous curve, build the
        // full landscape directly from psi([k]P) (exact evaluation on all 2^b for b<=12,
        // and certified lift homomorphism psi([k]P) = k on b=14..16).
        let mut e_anom_ham = vec![0.0f64; n];
        let mut e_anom_l1 = vec![0.0f64; n];
        let mut sol_a = vec![false; n];
        sol_a[k_star_a] = true;
        let pf_a = anom.curve.p as f64;
        if bits <= 12 {
            let mut cur = Point::Inf;
            for k in 0..n {
                let pk = anom.psi(cur);
                assert_eq!(pk as usize, k);
                e_anom_ham[k] = ((pk ^ psi_q).count_ones() as f64) / (bits as f64);
                e_anom_l1[k] = (pk.abs_diff(psi_q) as f64) / pf_a;
                cur = anom.curve.add(cur, anom.curve.gen);
            }
        } else {
            for k in 0..n {
                let pk = k as u64;
                e_anom_ham[k] = ((pk ^ psi_q).count_ones() as f64) / (bits as f64);
                e_anom_l1[k] = (pk.abs_diff(psi_q) as f64) / pf_a;
            }
        }
        panel1_controls.push(analyze_landscape_exhaustive(
            bits,
            0,
            "anomalous",
            "anomalous_psi_hamming",
            anom.curve.p,
            anom.curve.order,
            &e_anom_ham,
            &sol_a,
        ));
        panel1_controls.push(analyze_landscape_exhaustive(
            bits,
            0,
            "anomalous",
            "anomalous_psi_l1",
            anom.curve.p,
            anom.curve.order,
            &e_anom_l1,
            &sol_a,
        ));

        // (2) Synthetic convex QUBO positive control
        let k_star_q = (1 + rng_p1_qubo.gen_range((n - 1) as u64)) as usize;
        let mut sol_q = vec![false; n];
        sol_q[k_star_q] = true;
        let e_qubo: Vec<f64> = (0..n).map(|k| eval_convex_qubo(k, k_star_q, bits)).collect();
        panel1_controls.push(analyze_landscape_exhaustive(
            bits,
            0,
            "convex_qubo_ctrl",
            "convex_qubo_ctrl",
            0,
            n as u64,
            &e_qubo,
            &sol_q,
        ));
    }

    // ========================================================================
    // PANEL 2: Lasserre/SoS Degree-2 & Degree-4 Relaxations & GW Rounding
    // ========================================================================
    let mut rng_p2_curve = SplitMix64::new(s_p2_curve);
    let mut rng_p2_k = SplitMix64::new(s_p2_k);
    let mut rng_p2_gw = SplitMix64::new(s_p2_gw);
    let mut rng_p2_planted = SplitMix64::new(s_p2_planted);
    let mut rng_p2_anom = SplitMix64::new(s_p2_anom);

    let mut panel2_ec_results: Vec<SosInstanceResult> = Vec::new();
    let mut panel2_ctrl_results: Vec<SosInstanceResult> = Vec::new();

    for &bits in &[6usize, 8, 10, 12] {
        let n = 1usize << bits;
        let ms2 = build_moment_structure(bits, 1);
        let ms4 = build_moment_structure(bits, 2);
        let iters_d2 = 400usize;
        let iters_d4 = 250usize;
        let gw_draws = 256usize;

        // Positive controls (4 trials each per bit-length for planted Ising & Max-Cut; 1 anomalous)
        for _trial in 0..4usize {
            let k_star = (1 + rng_p2_planted.gen_range((n - 1) as u64)) as usize;
            let mut is_sol = vec![false; n];
            is_sol[k_star] = true;

            let (fh_ising, e0_ising) = planted_ising_walsh(bits, k_star);
            let w2_i = build_lasserre_objective(&ms2, &fh_ising);
            let (m2_i, sdp_i, min_eig_i) = solve_lasserre_sdp(&ms2, &w2_i, iters_d2);
            panel2_ctrl_results.push(evaluate_moment_rounding(
                bits,
                "planted_ising_ferromagnet",
                "ising",
                2,
                1.0,
                &m2_i,
                ms2.dim,
                sdp_i,
                min_eig_i,
                e0_ising,
                k_star,
                &is_sol,
                gw_draws,
                &mut rng_p2_gw,
            ));

            let (fh_mc, e0_mc) = planted_maxcut_walsh(bits, k_star, &mut rng_p2_planted);
            let w2_m = build_lasserre_objective(&ms2, &fh_mc);
            let (m2_m, sdp_m, min_eig_m) = solve_lasserre_sdp(&ms2, &w2_m, iters_d2);
            panel2_ctrl_results.push(evaluate_moment_rounding(
                bits,
                "planted_maxcut_ctrl",
                "maxcut",
                2,
                1.0,
                &m2_m,
                ms2.dim,
                sdp_m,
                min_eig_m,
                e0_mc,
                k_star,
                &is_sol,
                gw_draws,
                &mut rng_p2_gw,
            ));
        }

        // Anomalous p-adic lift positive control in Panel 2
        {
            let anom = generate_anomalous_curve(bits, &mut rng_p2_anom);
            let k_star = (1 + rng_p2_anom.gen_range((n - 1) as u64)) as usize;
            let psi_q = anom.psi(anom.curve.scalar_mul(k_star as u64, anom.curve.gen));
            assert_eq!(psi_q as usize, k_star);
            let mut energies = vec![0.0; n];
            let mut is_sol = vec![false; n];
            is_sol[k_star] = true;
            for (k, e) in energies.iter_mut().enumerate() {
                *e = (((k as u64) ^ psi_q).count_ones() as f64) / (bits as f64);
            }
            let mut fh = energies;
            fwht_spin(&mut fh, bits);
            let ws = walsh_spectrum_from_coeffs(&fh);
            let w2 = build_lasserre_objective(&ms2, &fh);
            let (m2, sdp_v, min_eig) = solve_lasserre_sdp(&ms2, &w2, iters_d2);
            panel2_ctrl_results.push(evaluate_moment_rounding(
                bits,
                "anomalous_psi_hamming",
                "anomalous_psi_hamming",
                2,
                ws.frac_deg2,
                &m2,
                ms2.dim,
                sdp_v,
                min_eig,
                0.0,
                k_star,
                &is_sol,
                gw_draws,
                &mut rng_p2_gw,
            ));
        }

        // Prime-order E(F_p) curves (8 curves per b in {6, 8, 10, 12} -> 32 curves)
        for c_local in 0..8usize {
            let is_j0 = c_local >= 6 && bits >= 10;
            let curve = generate_prime_order_curve(bits, is_j0, &mut rng_p2_curve);
            let k_star = (1 + rng_p2_k.gen_range((n - 1) as u64)) as usize;
            let q = curve.scalar_mul(k_star as u64, curve.gen);
            let x_q = match q {
                Point::Aff(x, _) => x,
                Point::Inf => unreachable!(),
            };

            let mut e_l1 = vec![0.0; n];
            let mut e_ham = vec![0.0; n];
            let mut sol_x = vec![false; n];
            let mut cur = Point::Inf;
            for k in 0..n {
                e_l1[k] = eval_l1_torus_x(cur, x_q, curve.p);
                e_ham[k] = eval_hamming_x(cur, x_q, bits);
                if let Point::Aff(x, _) = cur {
                    if x == x_q {
                        sol_x[k] = true;
                    }
                }
                cur = curve.add(cur, curve.gen);
            }

            for (pname, raw_e) in [("l1_torus_x", &e_l1), ("hamming_x", &e_ham)] {
                let mut fh = raw_e.clone();
                fwht_spin(&mut fh, bits);
                let ws = walsh_spectrum_from_coeffs(&fh);

                // Degree-2 Lasserre SDP
                let w2 = build_lasserre_objective(&ms2, &fh);
                let (m2, sdp2, min_eig2) = solve_lasserre_sdp(&ms2, &w2, iters_d2);
                panel2_ec_results.push(evaluate_moment_rounding(
                    bits,
                    "prime_ec",
                    pname,
                    2,
                    ws.frac_deg2,
                    &m2,
                    ms2.dim,
                    sdp2,
                    min_eig2,
                    0.0,
                    k_star,
                    &sol_x,
                    gw_draws,
                    &mut rng_p2_gw,
                ));

                // Degree-4 Lasserre SDP
                let w4 = build_lasserre_objective(&ms4, &fh);
                let (m4, sdp4, min_eig4) = solve_lasserre_sdp(&ms4, &w4, iters_d4);
                panel2_ec_results.push(evaluate_moment_rounding(
                    bits,
                    "prime_ec",
                    pname,
                    4,
                    ws.frac_deg4,
                    &m4,
                    ms4.dim,
                    sdp4,
                    min_eig4,
                    0.0,
                    k_star,
                    &sol_x,
                    gw_draws,
                    &mut rng_p2_gw,
                ));
            }
        }
    }

    // ========================================================================
    // PANEL 3: Live SD, SA, 8-Replica PT vs Matched W=16 Pollard Rho (12..18b)
    // ========================================================================
    let mut rng_p3_curve = SplitMix64::new(s_p3_curve);
    let mut rng_p3_k = SplitMix64::new(s_p3_k);
    let mut rng_p3_sa = SplitMix64::new(s_p3_sa);
    let mut rng_p3_pt = SplitMix64::new(s_p3_pt);
    let mut rng_p3_sd = SplitMix64::new(s_p3_sd);
    let mut rng_p3_rho = SplitMix64::new(s_p3_rho);
    let mut rng_p3_pos = SplitMix64::new(s_p3_pos);

    struct Panel3Row {
        bits: usize,
        instances: usize,
        mean_n: f64,
        sd_l1_evals: f64,
        sd_l1_solved: usize,
        sd_ham_evals: f64,
        sd_ham_solved: usize,
        sa_l1_evals: f64,
        sa_l1_solved: usize,
        sa_ham_evals: f64,
        sa_ham_solved: usize,
        pt_l1_evals: f64,
        pt_l1_solved: usize,
        pt_ham_evals: f64,
        pt_ham_solved: usize,
        rho_evals: f64,
        rho_solved: usize,
        rho_s_mean: f64,
        rho_restarts_total: usize,
        ctrl_anom_sd_evals: f64,
        ctrl_anom_sa_evals: f64,
        ctrl_anom_pt_evals: f64,
        ctrl_qubo_sd_evals: f64,
        ctrl_qubo_sa_evals: f64,
        ctrl_qubo_pt_evals: f64,
        ctrl_all_solved: bool,
    }

    let mut panel3_rows: Vec<Panel3Row> = Vec::new();
    let mut total_rho_targets = 0usize;
    let mut total_rho_verified = 0usize;
    let mut total_meta_verified_ok = true;

    for &bits in &[12usize, 13, 14, 15, 16, 17, 18] {
        let n_curves = if bits <= 16 { 4usize } else { 2usize };
        let targets_per_curve = 2usize;
        let two_b = 1u64 << bits;

        let mut sum_n = 0.0;
        let mut sd_l1_sum = 0.0;
        let mut sd_l1_ok = 0usize;
        let mut sd_ham_sum = 0.0;
        let mut sd_ham_ok = 0usize;
        let mut sa_l1_sum = 0.0;
        let mut sa_l1_ok = 0usize;
        let mut sa_ham_sum = 0.0;
        let mut sa_ham_ok = 0usize;
        let mut pt_l1_sum = 0.0;
        let mut pt_l1_ok = 0usize;
        let mut pt_ham_sum = 0.0;
        let mut pt_ham_ok = 0usize;
        let mut rho_sum = 0.0;
        let mut rho_ok = 0usize;
        let mut rho_s_sum = 0.0;
        let mut rho_restarts = 0usize;
        let mut count = 0usize;

        for c_local in 0..n_curves {
            let curve = generate_prime_order_curve(bits, c_local == n_curves - 1, &mut rng_p3_curve);
            let budget = 6 * curve.order;
            for _t in 0..targets_per_curve {
                let k_star = 1 + rng_p3_k.gen_range(two_b - 1);
                let q = curve.scalar_mul(k_star, curve.gen);
                sum_n += curve.order as f64;
                count += 1;

                // Steepest-descent restarts
                let r_sd_l1 = solve_steepest_descent_ec(
                    &curve,
                    bits,
                    q,
                    LivePotential::L1TorusX,
                    budget,
                    &mut rng_p3_sd,
                );
                if r_sd_l1.solved {
                    assert!(r_sd_l1.verified);
                    sd_l1_ok += 1;
                }
                if r_sd_l1.solved && !r_sd_l1.verified {
                    total_meta_verified_ok = false;
                }
                sd_l1_sum += r_sd_l1.evals as f64;

                let r_sd_ham = solve_steepest_descent_ec(
                    &curve,
                    bits,
                    q,
                    LivePotential::HammingX,
                    budget,
                    &mut rng_p3_sd,
                );
                if r_sd_ham.solved {
                    assert!(r_sd_ham.verified);
                    sd_ham_ok += 1;
                }
                sd_ham_sum += r_sd_ham.evals as f64;

                // Simulated Annealing
                let r_sa_l1 = solve_simulated_annealing_ec(
                    &curve,
                    bits,
                    q,
                    LivePotential::L1TorusX,
                    16 * bits,
                    0.5,
                    0.005,
                    budget,
                    &mut rng_p3_sa,
                );
                if r_sa_l1.solved {
                    assert!(r_sa_l1.verified);
                    sa_l1_ok += 1;
                }
                sa_l1_sum += r_sa_l1.evals as f64;

                let r_sa_ham = solve_simulated_annealing_ec(
                    &curve,
                    bits,
                    q,
                    LivePotential::HammingX,
                    16 * bits,
                    0.5,
                    0.005,
                    budget,
                    &mut rng_p3_sa,
                );
                if r_sa_ham.solved {
                    assert!(r_sa_ham.verified);
                    sa_ham_ok += 1;
                }
                sa_ham_sum += r_sa_ham.evals as f64;

                // 8-Replica Parallel Tempering
                let r_pt_l1 = solve_parallel_tempering_ec(
                    &curve,
                    bits,
                    q,
                    LivePotential::L1TorusX,
                    8,
                    0.01,
                    1.0,
                    4,
                    budget,
                    &mut rng_p3_pt,
                );
                if r_pt_l1.solved {
                    assert!(r_pt_l1.verified);
                    pt_l1_ok += 1;
                }
                pt_l1_sum += r_pt_l1.evals as f64;

                let r_pt_ham = solve_parallel_tempering_ec(
                    &curve,
                    bits,
                    q,
                    LivePotential::HammingX,
                    8,
                    0.01,
                    1.0,
                    4,
                    budget,
                    &mut rng_p3_pt,
                );
                if r_pt_ham.solved {
                    assert!(r_pt_ham.verified);
                    pt_ham_ok += 1;
                }
                pt_ham_sum += r_pt_ham.evals as f64;

                // Matched W=16 cycle-free Pollard rho
                let (r_rho, restarts) = solve_pollard_rho_w16(&curve, q, &mut rng_p3_rho);
                total_rho_targets += 1;
                assert!(r_rho.solved && r_rho.verified, "Pollard rho must verify");
                total_rho_verified += 1;
                rho_ok += 1;
                rho_sum += r_rho.evals as f64;
                rho_s_sum += (r_rho.evals as f64) / (curve.order as f64).sqrt();
                rho_restarts += restarts;
            }
        }

        // Positive controls at each bit-length 12..18b (4 trials each)
        let anom = generate_anomalous_curve(bits, &mut rng_p3_pos);
        let mut a_sd = 0.0;
        let mut a_sa = 0.0;
        let mut a_pt = 0.0;
        let mut q_sd = 0.0;
        let mut q_sa = 0.0;
        let mut q_pt = 0.0;
        let mut ctrl_ok = true;
        let ctrl_trials = 4usize;
        for _ in 0..ctrl_trials {
            let ks = 1 + rng_p3_pos.gen_range(two_b - 1);
            let psi_q = anom.psi(anom.curve.scalar_mul(ks, anom.curve.gen));
            assert_eq!(psi_q, ks);
            let (osd, osa, opt) = solve_positive_control_solvers(
                bits,
                ks,
                |k| ((k ^ psi_q).count_ones() as f64) / (bits as f64),
                50_000,
                &mut rng_p3_pos,
            );
            ctrl_ok &= osd.verified && osa.verified && opt.verified;
            a_sd += osd.evals as f64;
            a_sa += osa.evals as f64;
            a_pt += opt.evals as f64;

            let ks2 = 1 + rng_p3_pos.gen_range(two_b - 1);
            let (qsd, qsa, qpt) = solve_positive_control_solvers(
                bits,
                ks2,
                |k| eval_convex_qubo(k as usize, ks2 as usize, bits) / (bits as f64),
                50_000,
                &mut rng_p3_pos,
            );
            ctrl_ok &= qsd.verified && qsa.verified && qpt.verified;
            q_sd += qsd.evals as f64;
            q_sa += qsa.evals as f64;
            q_pt += qpt.evals as f64;
        }
        assert!(ctrl_ok, "Panel 3 positive controls must solve 100%");

        let cf = count as f64;
        let ctf = ctrl_trials as f64;
        panel3_rows.push(Panel3Row {
            bits,
            instances: count,
            mean_n: sum_n / cf,
            sd_l1_evals: sd_l1_sum / cf,
            sd_l1_solved: sd_l1_ok,
            sd_ham_evals: sd_ham_sum / cf,
            sd_ham_solved: sd_ham_ok,
            sa_l1_evals: sa_l1_sum / cf,
            sa_l1_solved: sa_l1_ok,
            sa_ham_evals: sa_ham_sum / cf,
            sa_ham_solved: sa_ham_ok,
            pt_l1_evals: pt_l1_sum / cf,
            pt_l1_solved: pt_l1_ok,
            pt_ham_evals: pt_ham_sum / cf,
            pt_ham_solved: pt_ham_ok,
            rho_evals: rho_sum / cf,
            rho_solved: rho_ok,
            rho_s_mean: rho_s_sum / cf,
            rho_restarts_total: rho_restarts,
            ctrl_anom_sd_evals: a_sd / ctf,
            ctrl_anom_sa_evals: a_sa / ctf,
            ctrl_anom_pt_evals: a_pt / ctf,
            ctrl_qubo_sd_evals: q_sd / ctf,
            ctrl_qubo_sa_evals: q_sa / ctf,
            ctrl_qubo_pt_evals: q_pt / ctf,
            ctrl_all_solved: ctrl_ok,
        });
    }

    // ========================================================================
    // Aggregate Summaries & Scaling Exponents
    // ========================================================================
    let mut p1_by_pot: HashMap<String, Vec<&LandscapeStats>> = HashMap::new();
    for r in &panel1_rows {
        p1_by_pot.entry(r.potential.clone()).or_default().push(r);
    }
    let p1_max_abs_mean_rho1 = ["l1_torus_x", "hamming_x", "l2_xy", "residue_s3"]
        .iter()
        .map(|&p| {
            let v = &p1_by_pot[p];
            (v.iter().map(|x| x.rho_1).sum::<f64>() / v.len() as f64).abs()
        })
        .fold(0.0f64, f64::max);

    let cont_rows: Vec<&LandscapeStats> = panel1_rows
        .iter()
        .filter(|r| r.potential != "hamming_x")
        .collect();
    let p1_cont_minima_ratio_mean =
        cont_rows.iter().map(|r| r.strict_minima_ratio).sum::<f64>() / (cont_rows.len() as f64);

    let b16_rows: Vec<&LandscapeStats> = panel1_rows.iter().filter(|r| r.bits == 16).collect();
    let p1_b16_mean_basin =
        b16_rows.iter().map(|r| r.basin_fraction).sum::<f64>() / (b16_rows.len() as f64);

    let anom_ham_ctrls: Vec<&LandscapeStats> = panel1_controls
        .iter()
        .filter(|r| r.potential == "anomalous_psi_hamming")
        .collect();
    let qubo_ctrls: Vec<&LandscapeStats> = panel1_controls
        .iter()
        .filter(|r| r.potential == "convex_qubo_ctrl")
        .collect();
    let p1_ctrl_anom_all_mloc1 = anom_ham_ctrls
        .iter()
        .all(|r| (r.strict_local_minima - 1.0).abs() < 1e-9 && (r.basin_fraction - 1.0).abs() < 1e-12 && r.max_sd_steps <= r.bits);
    let p1_ctrl_qubo_all_mloc1 = qubo_ctrls
        .iter()
        .all(|r| (r.strict_local_minima - 1.0).abs() < 1e-9 && (r.basin_fraction - 1.0).abs() < 1e-12 && r.max_sd_steps <= r.bits);
    let p1_ctrl_anom_mean_rho1 =
        anom_ham_ctrls.iter().map(|r| r.rho_1).sum::<f64>() / (anom_ham_ctrls.len() as f64);
    let p1_ctrl_qubo_mean_rho1 =
        qubo_ctrls.iter().map(|r| r.rho_1).sum::<f64>() / (qubo_ctrls.len() as f64);

    // Panel 2 summary & binomial Z-score for GW rounding vs uniform guess
    let p2_ctrl_min_gw = panel2_ctrl_results
        .iter()
        .map(|r| r.gw_hit_rate)
        .fold(1.0f64, f64::min);
    let p2_ctrl_min_overlap = panel2_ctrl_results
        .iter()
        .map(|r| r.top_eig_overlap)
        .fold(1.0f64, f64::min);
    let p2_min_eig_cert = panel2_ec_results
        .iter()
        .chain(panel2_ctrl_results.iter())
        .map(|r| r.min_eig_cert)
        .fold(f64::INFINITY, f64::min);

    let compute_gw_z = |deg: usize| -> (usize, f64, f64, f64) {
        let sub: Vec<&SosInstanceResult> = panel2_ec_results
            .iter()
            .filter(|r| r.degree == deg)
            .collect();
        let obs: usize = sub.iter().map(|r| r.gw_hits).sum();
        let exp: f64 = sub
            .iter()
            .map(|r| (r.gw_draws as f64) * r.null_guess_prob)
            .sum();
        let var: f64 = sub
            .iter()
            .map(|r| (r.gw_draws as f64) * r.null_guess_prob * (1.0 - r.null_guess_prob))
            .sum();
        let z = if var > 1e-12 {
            ((obs as f64) - exp) / var.sqrt()
        } else {
            0.0
        };
        let mean_ov =
            sub.iter().map(|r| r.top_eig_overlap).sum::<f64>() / (sub.len() as f64);
        (obs, exp, z, mean_ov)
    };
    let (p2_d2_obs, p2_d2_exp, p2_d2_z, p2_d2_ov) = compute_gw_z(2);
    let (p2_d4_obs, p2_d4_exp, p2_d4_z, p2_d4_ov) = compute_gw_z(4);

    // Panel 3 OLS log-log scaling exponents (log2(evals) vs log2(N))
    let xs_n: Vec<f64> = panel3_rows.iter().map(|r| r.mean_n.log2()).collect();
    let slope_sd_l1 = ols_slope(&xs_n, &panel3_rows.iter().map(|r| r.sd_l1_evals.log2()).collect::<Vec<_>>());
    let slope_sd_ham = ols_slope(&xs_n, &panel3_rows.iter().map(|r| r.sd_ham_evals.log2()).collect::<Vec<_>>());
    let slope_sa_l1 = ols_slope(&xs_n, &panel3_rows.iter().map(|r| r.sa_l1_evals.log2()).collect::<Vec<_>>());
    let slope_sa_ham = ols_slope(&xs_n, &panel3_rows.iter().map(|r| r.sa_ham_evals.log2()).collect::<Vec<_>>());
    let slope_pt_l1 = ols_slope(&xs_n, &panel3_rows.iter().map(|r| r.pt_l1_evals.log2()).collect::<Vec<_>>());
    let slope_pt_ham = ols_slope(&xs_n, &panel3_rows.iter().map(|r| r.pt_ham_evals.log2()).collect::<Vec<_>>());
    let slope_rho = ols_slope(&xs_n, &panel3_rows.iter().map(|r| r.rho_evals.log2()).collect::<Vec<_>>());
    let slope_ctrl_anom_sa = ols_slope(&xs_n, &panel3_rows.iter().map(|r| r.ctrl_anom_sa_evals.log2()).collect::<Vec<_>>());
    let p3_ctrl_all_solved = panel3_rows.iter().all(|r| r.ctrl_all_solved);
    let p3_18b = panel3_rows.last().unwrap();
    let ratio_sa_to_rho_18b = p3_18b.sa_l1_evals / p3_18b.rho_evals;
    let ratio_pt_to_rho_18b = p3_18b.pt_l1_evals / p3_18b.rho_evals;

    let wall_s = t_start.elapsed().as_secs_f64();

    // ========================================================================
    // Serialize Clean JSON Results
    // ========================================================================
    let mut out = String::with_capacity(128 * 1024);
    out.push_str("{\n");
    out.push_str("  \"study_id\": \"PRIME-SOS-QUBO-LANDSCAPE-20261225\",\n");
    out.push_str(&format!("  \"wall_s\": {},\n", format_f64(wall_s)));

    // Panel 1 Summary
    out.push_str("  \"panel1_summary\": {\n");
    out.push_str("    \"total_curves\": 32,\n");
    out.push_str(&format!("    \"total_landscape_rows\": {},\n", panel1_rows.len()));
    out.push_str(&format!("    \"s3_identity_checks\": {s3_identity_checks},\n"));
    out.push_str(&format!("    \"s3_identity_passed\": {s3_identity_passed},\n"));
    out.push_str(&format!("    \"anom_psi_checks\": {anom_psi_checks},\n"));
    out.push_str(&format!("    \"anom_psi_passed\": {anom_psi_passed},\n"));
    out.push_str(&format!("    \"max_abs_mean_rho1_ec\": {},\n", format_f64(p1_max_abs_mean_rho1)));
    out.push_str(&format!("    \"continuous_strict_minima_ratio_mean\": {},\n", format_f64(p1_cont_minima_ratio_mean)));
    out.push_str(&format!("    \"b16_mean_basin_fraction\": {},\n", format_f64(p1_b16_mean_basin)));
    out.push_str(&format!("    \"ctrl_anom_all_mloc1_100pct\": {p1_ctrl_anom_all_mloc1},\n"));
    out.push_str(&format!("    \"ctrl_qubo_all_mloc1_100pct\": {p1_ctrl_qubo_all_mloc1},\n"));
    out.push_str(&format!("    \"ctrl_anom_mean_rho1\": {},\n", format_f64(p1_ctrl_anom_mean_rho1)));
    out.push_str(&format!("    \"ctrl_qubo_mean_rho1\": {}\n", format_f64(p1_ctrl_qubo_mean_rho1)));
    out.push_str("  },\n");

    // Panel 1 Aggregated by (bits, potential)
    out.push_str("  \"panel1_by_bits_potential\": [\n");
    let mut first = true;
    for &bits in &[10usize, 12, 14, 16] {
        for &pot in &["l1_torus_x", "hamming_x", "l2_xy", "residue_s3"] {
            let sub: Vec<&LandscapeStats> = panel1_rows
                .iter()
                .filter(|r| r.bits == bits && r.potential == pot)
                .collect();
            let cf = sub.len() as f64;
            let mean_rho1 = sub.iter().map(|r| r.rho_1).sum::<f64>() / cf;
            let mean_wdeg = sub.iter().map(|r| r.walsh_mean_deg).sum::<f64>() / cf;
            let mean_w2 = sub.iter().map(|r| r.walsh_frac_deg2).sum::<f64>() / cf;
            let mean_smin = sub.iter().map(|r| r.strict_local_minima).sum::<f64>() / cf;
            let mean_nsmin = sub.iter().map(|r| r.nonstrict_local_minima).sum::<f64>() / cf;
            let exp_null = sub[0].expected_null_minima;
            let mean_ratio = sub.iter().map(|r| r.strict_minima_ratio).sum::<f64>() / cf;
            let mean_basin = sub.iter().map(|r| r.basin_fraction).sum::<f64>() / cf;
            let mean_steps = sub.iter().map(|r| r.mean_sd_steps).sum::<f64>() / cf;
            if !first {
                out.push_str(",\n");
            }
            first = false;
            out.push_str(&format!(
                "    {{\"bits\": {bits}, \"potential\": {}, \"curves\": {}, \"exact\": {}, \"mean_rho1\": {}, \"mean_walsh_deg\": {}, \"mean_walsh_frac_deg2\": {}, \"mean_strict_minima\": {}, \"mean_nonstrict_minima\": {}, \"expected_null_minima\": {}, \"mean_strict_ratio\": {}, \"mean_basin_fraction\": {}, \"mean_sd_steps\": {}}}",
                json_str(pot),
                sub.len(),
                sub[0].exact_exhaustive,
                format_f64(mean_rho1),
                format_f64(mean_wdeg),
                format_f64(mean_w2),
                format_f64(mean_smin),
                format_f64(mean_nsmin),
                format_f64(exp_null),
                format_f64(mean_ratio),
                format_f64(mean_basin),
                format_f64(mean_steps),
            ));
        }
    }
    out.push_str("\n  ],\n");

    // Panel 1 Controls
    out.push_str("  \"panel1_controls\": [\n");
    for (idx, r) in panel1_controls.iter().enumerate() {
        let comma = if idx + 1 < panel1_controls.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"bits\": {}, \"potential\": {}, \"p\": {}, \"order\": {}, \"rho_1\": {}, \"walsh_mean_deg\": {}, \"walsh_frac_deg2\": {}, \"strict_local_minima\": {}, \"basin_fraction\": {}, \"mean_sd_steps\": {}, \"max_sd_steps\": {}}}{comma}\n",
            r.bits,
            json_str(&r.potential),
            r.p,
            r.order,
            format_f64(r.rho_1),
            format_f64(r.walsh_mean_deg),
            format_f64(r.walsh_frac_deg2),
            format_f64(r.strict_local_minima),
            format_f64(r.basin_fraction),
            format_f64(r.mean_sd_steps),
            r.max_sd_steps,
        ));
    }
    out.push_str("  ],\n");

    // Panel 2 Summary
    out.push_str("  \"panel2_summary\": {\n");
    out.push_str("    \"total_ec_curves\": 32,\n");
    out.push_str(&format!("    \"total_ec_sdp_runs\": {},\n", panel2_ec_results.len()));
    out.push_str(&format!("    \"total_ctrl_sdp_runs\": {},\n", panel2_ctrl_results.len()));
    out.push_str(&format!("    \"max_eigen_residual\": {},\n", format_f64(max_eigen_residual)));
    out.push_str(&format!("    \"max_jacobi_diff\": {},\n", format_f64(max_jacobi_diff)));
    out.push_str(&format!("    \"min_psd_eig_cert\": {},\n", format_f64(p2_min_eig_cert)));
    out.push_str(&format!("    \"ctrl_min_gw_hit_rate\": {},\n", format_f64(p2_ctrl_min_gw)));
    out.push_str(&format!("    \"ctrl_min_top_eig_overlap\": {},\n", format_f64(p2_ctrl_min_overlap)));
    out.push_str(&format!("    \"ec_deg2_gw_obs_hits\": {p2_d2_obs},\n"));
    out.push_str(&format!("    \"ec_deg2_gw_exp_hits\": {},\n", format_f64(p2_d2_exp)));
    out.push_str(&format!("    \"ec_deg2_gw_z_score\": {},\n", format_f64(p2_d2_z)));
    out.push_str(&format!("    \"ec_deg2_mean_overlap\": {},\n", format_f64(p2_d2_ov)));
    out.push_str(&format!("    \"ec_deg4_gw_obs_hits\": {p2_d4_obs},\n"));
    out.push_str(&format!("    \"ec_deg4_gw_exp_hits\": {},\n", format_f64(p2_d4_exp)));
    out.push_str(&format!("    \"ec_deg4_gw_z_score\": {},\n", format_f64(p2_d4_z)));
    out.push_str(&format!("    \"ec_deg4_mean_overlap\": {}\n", format_f64(p2_d4_ov)));
    out.push_str("  },\n");

    // Panel 2 Aggregated by (bits, kind, degree)
    out.push_str("  \"panel2_by_bits\": [\n");
    let mut first2 = true;
    for &bits in &[6usize, 8, 10, 12] {
        for &(kind_key, deg) in &[
            ("prime_ec", 2usize),
            ("prime_ec", 4usize),
            ("planted_ising_ferromagnet", 2usize),
            ("planted_maxcut_ctrl", 2usize),
            ("anomalous_psi_hamming", 2usize),
        ] {
            let src = if kind_key == "prime_ec" {
                &panel2_ec_results
            } else {
                &panel2_ctrl_results
            };
            let sub: Vec<&SosInstanceResult> = src
                .iter()
                .filter(|r| r.bits == bits && r.kind == kind_key && r.degree == deg)
                .collect();
            let cf = sub.len() as f64;
            let mean_w = sub.iter().map(|r| r.walsh_frac_deg).sum::<f64>() / cf;
            let mean_gap = sub.iter().map(|r| r.relaxation_gap).sum::<f64>() / cf;
            let mean_ov = sub.iter().map(|r| r.top_eig_overlap).sum::<f64>() / cf;
            let mean_gw = sub.iter().map(|r| r.gw_hit_rate).sum::<f64>() / cf;
            let mean_null = sub.iter().map(|r| r.null_guess_prob).sum::<f64>() / cf;
            let obs: usize = sub.iter().map(|r| r.gw_hits).sum();
            let draws: usize = sub.iter().map(|r| r.gw_draws).sum();
            let spec_hits: usize = sub.iter().filter(|r| r.spectral_sign_hit).count();
            if !first2 {
                out.push_str(",\n");
            }
            first2 = false;
            out.push_str(&format!(
                "    {{\"bits\": {bits}, \"kind\": {}, \"degree\": {deg}, \"instances\": {}, \"mean_walsh_frac\": {}, \"mean_relaxation_gap\": {}, \"mean_top_eig_overlap\": {}, \"spectral_sign_hits\": {spec_hits}, \"gw_hits\": {obs}, \"gw_draws\": {draws}, \"mean_gw_hit_rate\": {}, \"null_guess_prob\": {}}}",
                json_str(kind_key),
                sub.len(),
                format_f64(mean_w),
                format_f64(mean_gap),
                format_f64(mean_ov),
                format_f64(mean_gw),
                format_f64(mean_null),
            ));
        }
    }
    out.push_str("\n  ],\n");

    // Panel 3 Summary
    out.push_str("  \"panel3_summary\": {\n");
    out.push_str(&format!("    \"total_rho_targets\": {total_rho_targets},\n"));
    out.push_str(&format!("    \"total_rho_verified\": {total_rho_verified},\n"));
    out.push_str(&format!("    \"all_meta_solves_verified\": {total_meta_verified_ok},\n"));
    out.push_str(&format!("    \"ctrl_all_solved\": {p3_ctrl_all_solved},\n"));
    out.push_str(&format!("    \"ols_slope_sd_l1\": {},\n", format_f64(slope_sd_l1)));
    out.push_str(&format!("    \"ols_slope_sd_ham\": {},\n", format_f64(slope_sd_ham)));
    out.push_str(&format!("    \"ols_slope_sa_l1\": {},\n", format_f64(slope_sa_l1)));
    out.push_str(&format!("    \"ols_slope_sa_ham\": {},\n", format_f64(slope_sa_ham)));
    out.push_str(&format!("    \"ols_slope_pt_l1\": {},\n", format_f64(slope_pt_l1)));
    out.push_str(&format!("    \"ols_slope_pt_ham\": {},\n", format_f64(slope_pt_ham)));
    out.push_str(&format!("    \"ols_slope_pollard_rho\": {},\n", format_f64(slope_rho)));
    out.push_str(&format!("    \"ols_slope_ctrl_anom_sa\": {},\n", format_f64(slope_ctrl_anom_sa)));
    out.push_str(&format!("    \"ratio_sa_to_rho_18b\": {},\n", format_f64(ratio_sa_to_rho_18b)));
    out.push_str(&format!("    \"ratio_pt_to_rho_18b\": {},\n", format_f64(ratio_pt_to_rho_18b)));
    out.push_str(&format!("    \"pollard_rho_18b_s\": {}\n", format_f64(p3_18b.rho_s_mean)));
    out.push_str("  },\n");

    // Panel 3 By Bits
    out.push_str("  \"panel3_by_bits\": [\n");
    for (idx, r) in panel3_rows.iter().enumerate() {
        let comma = if idx + 1 < panel3_rows.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"bits\": {}, \"instances\": {}, \"mean_n\": {}, \"sd_l1_evals\": {}, \"sd_l1_solved\": {}, \"sd_ham_evals\": {}, \"sd_ham_solved\": {}, \"sa_l1_evals\": {}, \"sa_l1_solved\": {}, \"sa_ham_evals\": {}, \"sa_ham_solved\": {}, \"pt_l1_evals\": {}, \"pt_l1_solved\": {}, \"pt_ham_evals\": {}, \"pt_ham_solved\": {}, \"rho_evals\": {}, \"rho_solved\": {}, \"rho_s_mean\": {}, \"rho_restarts_total\": {}, \"ctrl_anom_sd_evals\": {}, \"ctrl_anom_sa_evals\": {}, \"ctrl_anom_pt_evals\": {}, \"ctrl_qubo_sd_evals\": {}, \"ctrl_qubo_sa_evals\": {}, \"ctrl_qubo_pt_evals\": {}, \"ctrl_all_solved\": {}}}{comma}\n",
            r.bits,
            r.instances,
            format_f64(r.mean_n),
            format_f64(r.sd_l1_evals),
            r.sd_l1_solved,
            format_f64(r.sd_ham_evals),
            r.sd_ham_solved,
            format_f64(r.sa_l1_evals),
            r.sa_l1_solved,
            format_f64(r.sa_ham_evals),
            r.sa_ham_solved,
            format_f64(r.pt_l1_evals),
            r.pt_l1_solved,
            format_f64(r.pt_ham_evals),
            r.pt_ham_solved,
            format_f64(r.rho_evals),
            r.rho_solved,
            format_f64(r.rho_s_mean),
            r.rho_restarts_total,
            format_f64(r.ctrl_anom_sd_evals),
            format_f64(r.ctrl_anom_sa_evals),
            format_f64(r.ctrl_anom_pt_evals),
            format_f64(r.ctrl_qubo_sd_evals),
            format_f64(r.ctrl_qubo_sa_evals),
            format_f64(r.ctrl_qubo_pt_evals),
            r.ctrl_all_solved,
        ));
    }
    out.push_str("  ]\n");
    out.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create output directory");
    }
    fs::write(&out_path, out).expect("write results.json");
    eprintln!("Completed Wave 54B probe in {wall_s:.3}s -> {out_path}");
}
