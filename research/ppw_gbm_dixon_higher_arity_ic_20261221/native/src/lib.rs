//! Pole-Deficit Weighted Quasihomogeneous Elimination (`PPW-GBM`) and
//! `(3, 2, 1)`-Weighted Cayley-Dixon Bézoutian Higher-Arity (`m in {4, 5}`)
//! Pure Index Calculus Suite for Strictly Ordinary Prime-Field Curves (`j != 0, 1728`).

pub mod cayley_dixon;
pub mod fp_curve;
pub mod ppw_gbm;
pub mod pure_ic_ecdlp;
pub mod rr_pade_system;
pub mod solvers;

#[cfg(test)]
mod tests {
    use std::collections::BTreeMap;

    use crate::fp_curve::{sqrt_mod_p_det, CertifiedOrdinaryCurveFp};
    use crate::pure_ic_ecdlp::{solve_cold_higher_arity_pure_ic, PureIcBackend};
    use crate::rr_pade_system::{
        audit_m4_monic_anchors, build_rr_pade_higher_system, build_small_x_principal_base,
    };
    use crate::solvers::{cayley_dixon_m4_solve, ppw_gbm_solve, ug_f4_solve, wp_f4_solve};

    #[test]
    fn guardrails_reject_special_isogenous_supersingular_and_anomalous_curves() {
        // 1. Reject j = 0 (`y^2 = x^3 + 7` over F_1031)
        assert!(CertifiedOrdinaryCurveFp::new(1031, 0, 7).is_err());
        // 2. Reject j = 1728 (`y^2 = x^3 + 5x` over F_1031)
        assert!(CertifiedOrdinaryCurveFp::new(1031, 5, 0).is_err());
        // 3. Reject singular curve (`a = -3, b = 2` => 4(-27) + 27(4) = 0)
        assert!(CertifiedOrdinaryCurveFp::new(1031, 1028, 2).is_err());
        // 4. Reject Tate F_p-isogenous curve to j = 0 (`p = 727, a = 1, b = 6` or check known 4p - t^2 = 3 * 31^2)
        // Over p = 727, check any curve with N = 733 (t = -5 => 4*727 - 25 = 2883 = 3 * 31^2):
        let mut found_tate_rejection = false;
        for b in 1..727 {
            if let Err(msg) = CertifiedOrdinaryCurveFp::new(727, 1, b) {
                if msg.contains("Tate") || msg.contains("isogenous") {
                    found_tate_rejection = true;
                    break;
                }
            }
        }
        assert!(
            found_tate_rejection,
            "must reject Tate/modpoly isogenous curves"
        );

        // 5. Certified ordinary curves pass (`E/F_1031`, `E/F_2017`, `E/F_7681`)
        let c1 = CertifiedOrdinaryCurveFp::new(1031, 1, 17).expect("E/F_1031 ordinary");
        assert_eq!(c1.n, 1061);
        assert_eq!(c1.j_invariant, 847);

        let c2 = CertifiedOrdinaryCurveFp::new(2017, 1, 21).expect("E/F_2017 ordinary");
        assert_eq!(c2.n, 2027);
        assert_eq!(c2.j_invariant, 1400);

        let c3 = CertifiedOrdinaryCurveFp::new(7681, 1, 6).expect("E/F_7681 ordinary");
        assert_eq!(c3.n, 7723);
        assert_eq!(c3.j_invariant, 133);
    }

    #[test]
    fn pigeonhole_monic_anchors_and_cayley_dixon_bezout_degrees_hold_across_ladder() {
        let curve = CertifiedOrdinaryCurveFp::new(7681, 1, 6).expect("E/F_7681");
        let expected_bezout = [
            (6usize, 4usize),
            (8, 20),
            (10, 56),
            (12, 120),
            (14, 220),
            (16, 364),
            (20, 816),
        ];
        for (b_size, exp_dim) in expected_bezout {
            let base = build_small_x_principal_base(&curve, b_size);
            let mut sat_pt = None;
            for idx in 0..4 {
                sat_pt = curve.add(sat_pt, Some(base.points[idx]));
            }
            let r_pt = sat_pt.expect("affine planted target");
            let sys = build_rr_pade_higher_system(&curve, &base, r_pt, 4);
            let audit = audit_m4_monic_anchors(&sys, b_size);
            assert_eq!(audit.theoretical_bezout_quotient_dim, exp_dim);

            if b_size <= 16 {
                let dixon = cayley_dixon_m4_solve(&curve, &base, &sys);
                assert!(!dixon.inconsistent);
                assert!(dixon.fb_witness_tuples.contains(&vec![0, 1, 2, 3]));
                // At B in {6, 8, 10, 16}, Dixon minor degree equals C(B-2, 3) with zero extraneous factor!
                if matches!(b_size, 6 | 8 | 10 | 16) {
                    assert_eq!(dixon.max_degree_metric as usize, exp_dim);
                } else {
                    assert!((dixon.max_degree_metric as usize) <= exp_dim + 2);
                }
            }
        }
    }

    #[test]
    fn four_solver_witness_set_parity_including_multi_witness_collisions() {
        let curve = CertifiedOrdinaryCurveFp::new(1031, 1, 17).expect("E/F_1031");
        let base = build_small_x_principal_base(&curve, 12);

        // Enumerate all C(12, 4) = 495 4-summand sums to find both single-witness and multi-witness (s >= 2) targets!
        let mut by_sum: BTreeMap<(u64, u64), Vec<Vec<usize>>> = BTreeMap::new();
        for i0 in 0..12 {
            for i1 in (i0 + 1)..12 {
                for i2 in (i1 + 1)..12 {
                    for i3 in (i2 + 1)..12 {
                        let mut s = None;
                        for idx in [i0, i1, i2, i3] {
                            s = curve.add(s, Some(base.points[idx]));
                        }
                        if let Some(pt) = s {
                            if pt.1 != 0 && !base.index_by_x.contains_key(&pt.0) {
                                by_sum.entry(pt).or_default().push(vec![i0, i1, i2, i3]);
                            }
                        }
                    }
                }
            }
        }

        let single_witness_targets: Vec<((u64, u64), Vec<Vec<usize>>)> = by_sum
            .iter()
            .filter(|(_, v)| v.len() == 1)
            .take(5)
            .map(|(&k, v)| (k, v.clone()))
            .collect();
        let multi_witness_targets: Vec<((u64, u64), Vec<Vec<usize>>)> = by_sum
            .iter()
            .filter(|(_, v)| v.len() >= 2)
            .take(4)
            .map(|(&k, v)| (k, v.clone()))
            .collect();
        assert!(
            !multi_witness_targets.is_empty(),
            "C(12, 4) = 495 over n = 1061 must exhibit multi-witness s >= 2 collisions"
        );

        for (r_pt, mut expected_tuples) in single_witness_targets
            .into_iter()
            .chain(multi_witness_targets.into_iter())
        {
            expected_tuples.sort();
            let sys = build_rr_pade_higher_system(&curve, &base, r_pt, 4);
            let mut u_out = ug_f4_solve(&curve, &base, &sys).fb_witness_tuples;
            let mut w_out = wp_f4_solve(&curve, &base, &sys).fb_witness_tuples;
            let mut d_out = cayley_dixon_m4_solve(&curve, &base, &sys).fb_witness_tuples;
            let mut p_out = ppw_gbm_solve(&curve, &base, &sys).fb_witness_tuples;
            u_out.sort();
            w_out.sort();
            d_out.sort();
            p_out.sort();
            assert_eq!(p_out, expected_tuples, "PPW-GBM must recover all witnesses");
            assert_eq!(u_out, expected_tuples, "UG-F4 parity");
            assert_eq!(w_out, expected_tuples, "WP-F4 parity");
            assert_eq!(d_out, expected_tuples, "Cayley-Dixon-4 parity");
        }

        // Also check 6 true UNSAT targets!
        let mut checked_unsat = 0usize;
        for x in 100..curve.p {
            if let Some(y) = sqrt_mod_p_det(curve.eval_rhs(x), curve.p) {
                if y != 0 && !base.index_by_x.contains_key(&x) && !by_sum.contains_key(&(x, y)) {
                    let sys = build_rr_pade_higher_system(&curve, &base, (x, y), 4);
                    assert!(ug_f4_solve(&curve, &base, &sys)
                        .fb_witness_tuples
                        .is_empty());
                    assert!(wp_f4_solve(&curve, &base, &sys)
                        .fb_witness_tuples
                        .is_empty());
                    assert!(cayley_dixon_m4_solve(&curve, &base, &sys)
                        .fb_witness_tuples
                        .is_empty());
                    assert!(ppw_gbm_solve(&curve, &base, &sys)
                        .fb_witness_tuples
                        .is_empty());
                    checked_unsat += 1;
                    if checked_unsat == 6 {
                        break;
                    }
                }
            }
        }
        assert_eq!(checked_unsat, 6);
    }

    #[test]
    fn cold_end_to_end_m4_and_m5_pure_ic_ecdlp_solves_verify_xg_eq_q() {
        // 1. Paired cold m = 4 (S_5) Pure-IC solve on E/F_1031 (B = 10 < 0.48 * sqrt(1061) = 15.6)
        let c1031 = CertifiedOrdinaryCurveFp::new(1031, 1, 17).expect("E/F_1031");
        let g1031 = c1031.first_generator();
        let secret_1031 = 719u64;
        let q1031 = c1031.scalar_mul(Some(g1031), secret_1031).unwrap();

        let rec_ug = solve_cold_higher_arity_pure_ic(
            &c1031,
            g1031,
            q1031,
            10,
            4,
            PureIcBackend::UnweightedGrevlexF4,
            0x2026_1221_0410,
        )
        .expect("UG-F4 m=4 solve");
        let rec_ppw = solve_cold_higher_arity_pure_ic(
            &c1031,
            g1031,
            q1031,
            10,
            4,
            PureIcBackend::PpwGbm,
            0x2026_1221_0410,
        )
        .expect("PPW-GBM m=4 solve");
        assert!(rec_ug.verified_xg_eq_q && rec_ppw.verified_xg_eq_q);
        assert_eq!(rec_ug.recovered_x, secret_1031);
        assert_eq!(rec_ppw.recovered_x, secret_1031);
        assert_eq!(rec_ug.trials, rec_ppw.trials);
        assert!(
            rec_ppw.decomp_unit_inv_ops * 2 < rec_ug.decomp_unit_inv_ops,
            "PPW-GBM must cut cold m=4 decomposition ops by >2x at B=10"
        );

        // 2. Cold m = 5 (S_6, 5-summand!) Pure-IC solve on E/F_1031 (B = 10) via PPW-GBM!
        let secret_m5 = 883u64;
        let q_m5 = c1031.scalar_mul(Some(g1031), secret_m5).unwrap();
        let rec_m5 = solve_cold_higher_arity_pure_ic(
            &c1031,
            g1031,
            q_m5,
            10,
            5,
            PureIcBackend::PpwGbm,
            0x2026_1221_0510,
        )
        .expect("PPW-GBM cold m=5 S_6 solve");
        assert!(rec_m5.verified_xg_eq_q);
        assert_eq!(rec_m5.recovered_x, secret_m5);
    }
}
