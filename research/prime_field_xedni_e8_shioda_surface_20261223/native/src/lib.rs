#![forbid(unsafe_code)]
//! Library entrypoint and unit test suite for `XEDNI-E8-SHIODA-SURFACE-20261223`.

pub mod e8_solver;
pub mod fp_poly;
pub mod rho_and_dlp;
pub mod surface_jacobian;

#[cfg(test)]
mod tests {
    use crate::e8_solver::{
        eval_e8_root_point, exact_integer_rank_det_kernel, ff_add, ff_scalar_mul_signed,
        generate_e8_240_roots, shioda_e8_gram_matrix, solve_exceptional_frame_k8_c,
        solve_sections_through_point_c, verify_poly_section, FfPt,
    };
    use crate::fp_poly::{CurveFp, FpmCounter, Pt, SplitMix64};
    use crate::rho_and_dlp::{cyclefree_pollard_rho, xedni_e8_surface_blind_dlp};
    use crate::surface_jacobian::{
        apply_mobius_gauge_reduced, build_isotrivial_params, eliminate_v123, eval_raw_6k,
        eval_reduced_3k, expected_isotrivial_row_diff, jacobian_reduced_dual,
        jacobian_reduced_vandermonde, rref_rank_mod_p,
    };

    fn sample_curve_101() -> CurveFp {
        CurveFp::new(101, 1, 46, 109, 2, 37)
    }

    fn distinct_points(curve: &CurveFp, count: usize, seed: u64) -> Vec<(u64, u64)> {
        let mut rng = SplitMix64::new(seed);
        let mut out = Vec::with_capacity(count);
        while out.len() < count {
            let s = rng.next_mod(curve.n - 1) + 1;
            if let Pt::Aff { x, y } = curve.scalar_mul(curve.g, s) {
                if y != 0 && !out.iter().any(|&(ox, _)| ox == x) {
                    out.push((x, y));
                }
            }
        }
        out
    }

    #[test]
    fn test_jet_elimination_equivalence_and_isotrivial_rank_4() {
        let curve = sample_curve_101();
        let pts = distinct_points(&curve, 10, 0x1234_5678);
        for k in 6..=10 {
            let kpts = &pts[0..k];
            for &alpha in &[0u64, 1, 7, 43] {
                let params = build_isotrivial_params(&curve, alpha, kpts);
                let red = eval_reduced_3k(&curve, &params, kpts);
                assert!(red.iter().all(|&v| v == 0), "isotrivial reduced residual non-zero");

                let mut surf10 = [0u64; 10];
                surf10.copy_from_slice(&params[0..10]);
                let raw_secs: Vec<[u64; 5]> = (0..k)
                    .map(|i| {
                        let u1 = params[10 + 2 * i];
                        let u2 = params[10 + 2 * i + 1];
                        let [v1, v2, v3] = eliminate_v123(&curve, &surf10, kpts[i].0, kpts[i].1, u1, u2);
                        [u1, u2, v1, v2, v3]
                    })
                    .collect();
                let raw = eval_raw_6k(&curve, &surf10, kpts, &raw_secs);
                assert!(raw.iter().all(|&v| v == 0), "isotrivial raw 6k residual non-zero");

                let jac = jacobian_reduced_dual(&curve, &params, kpts);
                if alpha == 0 && k == 6 {
                    let jac_v = jacobian_reduced_vandermonde(&curve, &params, kpts);
                    assert_eq!(jac, jac_v, "dual vs Vandermonde mismatch at I(0)");
                    let diff0 = expected_isotrivial_row_diff(kpts[0].0, 1, 0, 0, 0, curve.p);
                    assert_eq!(jac[0][3], diff0[0]);
                }
                let rk = rref_rank_mod_p(&jac, None, curve.p);
                assert_eq!(rk, 4, "isotrivial Jacobian rank must be 4 for k={k}, alpha={alpha}");
            }
        }
    }

    #[test]
    fn test_mobius_gauge_and_non_isotrivial_jacobian_ranks() {
        let curve = sample_curve_101();
        let mut cnt = FpmCounter::new();
        let mut found_lift = None;
        let mut found_p8 = [(0u64, 0u64); 8];
        for seed in 1..64u64 {
            let pts = distinct_points(&curve, 8, 0xABCD_0000 + seed);
            let mut p8 = [(0u64, 0u64); 8];
            p8.copy_from_slice(&pts);
            if let Some(lift) = solve_exceptional_frame_k8_c(&curve, &p8, &mut cnt) {
                if lift.is_smooth_12i1 {
                    found_lift = Some(lift);
                    found_p8 = p8;
                    break;
                }
            }
        }
        let lift = found_lift.expect("must construct smooth 12-I_1 surface over F_101");
        let roots = generate_e8_240_roots();
        // Pick two d=1 line roots with distinct x-coordinates for s_9, s_10
        let mut all_pts = found_p8.to_vec();
        let mut all_secs = lift.sections.clone();
        for rt in roots.iter().filter(|r| r.d == 1) {
            if all_pts.len() >= 10 {
                break;
            }
            if let Pt::Aff { x, y } = eval_e8_root_point(&curve, &found_p8, lift.q9, rt) {
                if y != 0 && !all_pts.iter().any(|&(ox, _)| ox == x) {
                    let sols = solve_sections_through_point_c(&curve, &lift.a_poly, &lift.b_poly, (x, y), &mut cnt);
                    if let Some(sec) = sols.into_iter().next() {
                        assert!(verify_poly_section(&lift.a_poly, &lift.b_poly, &sec, (x, y)));
                        all_pts.push((x, y));
                        all_secs.push(sec);
                    }
                }
            }
        }
        assert_eq!(all_pts.len(), 10);

        let expected_ranks = [(6usize, 18usize), (7, 21), (8, 24), (9, 26), (10, 28)];
        for (k, exp_rk) in expected_ranks {
            let kpts = &all_pts[0..k];
            let mut params = lift.surf10.to_vec();
            for sec in &all_secs[0..k] {
                params.push(sec.x.coeff(1));
                params.push(sec.x.coeff(2));
            }
            assert!(eval_reduced_3k(&curve, &params, kpts).iter().all(|&v| v == 0));

            // Apply 2D Mobius gauge (lam=5, mu=17) and verify exact solution invariance + rank invariance
            let gauged = apply_mobius_gauge_reduced(&curve, &params, kpts, 5, 17);
            assert!(eval_reduced_3k(&curve, &gauged, kpts).iter().all(|&v| v == 0));

            let jac = jacobian_reduced_dual(&curve, &params, kpts);
            if k == 8 {
                let jac_v = jacobian_reduced_vandermonde(&curve, &params, kpts);
                assert_eq!(jac, jac_v);
            }
            let rk = rref_rank_mod_p(&jac, None, curve.p);
            assert_eq!(rk, exp_rk, "unexpected non-isotrivial rank at k={k}");
        }
    }

    #[test]
    fn test_all_240_e8_sections_and_function_field_mwl_relation() {
        let curve = sample_curve_101();
        let mut cnt = FpmCounter::new();
        let mut lift_opt = None;
        let mut p8 = [(0u64, 0u64); 8];
        for seed in 1..64u64 {
            let pts = distinct_points(&curve, 8, 0x7777_0000 + seed);
            p8.copy_from_slice(&pts);
            if let Some(l) = solve_exceptional_frame_k8_c(&curve, &p8, &mut cnt) {
                if l.is_smooth_12i1 {
                    lift_opt = Some(l);
                    break;
                }
            }
        }
        let lift = lift_opt.unwrap();

        // Count all F_101(t)-rational degree-(2,3) sections across all 108 non-identity points of E(F_101)
        let mut total_secs = 0usize;
        for pt in curve.all_non_inf_points() {
            let s = solve_sections_through_point_c(&curve, &lift.a_poly, &lift.b_poly, pt, &mut cnt);
            total_secs += s.len();
        }
        assert_eq!(total_secs, 240, "split smooth E_8 surface must carry all 240 roots over F_p(t)");

        // Test planted 9th section kernel recovery AND exact function-field E(F_p(t)) addition = O!
        let roots = generate_e8_240_roots();
        let d2_root = roots.iter().find(|r| r.d == 2).unwrap();
        let Pt::Aff { x: x9, y: y9 } = eval_e8_root_point(&curve, &p8, lift.q9, d2_root) else {
            panic!("root specialized to Inf");
        };
        let sols9 = solve_sections_through_point_c(&curve, &lift.a_poly, &lift.b_poly, (x9, y9), &mut cnt);
        assert!(!sols9.is_empty());
        let mut secs9 = lift.sections.clone();
        secs9.push(sols9[0].clone());
        let gram9 = shioda_e8_gram_matrix(&secs9);
        let (rk, det, ker_opt) = exact_integer_rank_det_kernel(&gram9);
        assert_eq!(rk, 8);
        assert_eq!(det, 0);
        let ker = ker_opt.expect("must have non-trivial integer kernel");

        // Verify sum_{i=1}^9 c_i s_i(t) == O in E(F_p(t)) AND sum_{i=1}^9 c_i P_i == O on E(F_p)!
        let mut ff_sum = FfPt::Inf;
        let mut fp_sum = Pt::Inf;
        let mut pts9 = p8.to_vec();
        pts9.push((x9, y9));
        for i in 0..9 {
            ff_sum = ff_add(&lift.a_poly, ff_sum, ff_scalar_mul_signed(&lift.a_poly, &secs9[i], ker[i]));
            fp_sum = curve.add(
                fp_sum,
                curve.scalar_mul_signed(Pt::Aff { x: pts9[i].0, y: pts9[i].1 }, ker[i]),
            );
        }
        assert_eq!(ff_sum, FfPt::Inf, "sum c_i s_i(t) != O in E(F_p(t))");
        assert_eq!(fp_sum, Pt::Inf, "sum c_i P_i != O on E(F_p)");
    }

    #[test]
    fn test_blind_ecdlp_solvers_recover_exact_secret() {
        let curve = CurveFp::new(257, 1, 7, 281, 1, 3);
        let secret = 173u64;
        let q = curve.scalar_mul(curve.g, secret);
        let rho = cyclefree_pollard_rho(&curve, q, 0xCAFE_1234);
        assert!(rho.verified && rho.x_recovered == secret);
        let xed = xedni_e8_surface_blind_dlp(&curve, q, 0xBEEF_5678);
        assert!(xed.verified && xed.x_recovered == secret);
    }
}
