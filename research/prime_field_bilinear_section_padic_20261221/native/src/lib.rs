#![forbid(unsafe_code)]

pub mod fp;
pub mod mpoly;
pub mod part_a;
pub mod part_b;
pub mod rng;
pub mod u256_mod;

#[cfg(test)]
mod tests {
    use super::fp::*;
    use super::part_a::*;
    use super::part_b::*;

    #[test]
    fn test_part_a_calibration_and_three_arm_equivalence_smoke() {
        let fix = select_calibration_fixture(7);
        assert!(fix.curve.p >= 103 && fix.curve.p % 7 == 1);
        let (cases, _, _) = sample_cell_targets(&fix, 3, 0);
        // Check 2 SAT + 2 UNSAT targets across all 3 msolve arms
        for &idx in &[0usize, 1, 10, 11] {
            let tc = &cases[idx];
            for arm in [ArmA::DetSemaev, ArmA::BilinearSection, ArmA::SharedNormCircuit] {
                let sys = build_arm_system(&fix.curve, 3, 7, tc.target, arm);
                if let Some(ref pts) = tc.planted_witness {
                    let w = construct_planted_witness_vector(&fix.curve, pts, tc.target, arm);
                    assert!(sys.eval_all_zero(&w));
                }
                let met = run_msolve_system(&sys, &format!("test_{idx}_{}", arm.as_str()));
                assert_eq!(met.is_sat, tc.is_sat);
                assert!(met.d_wall >= 4);
            }
        }
    }

    #[test]
    fn test_part_a_m4_semaev_s5_witness_and_msolve() {
        let fix = select_calibration_fixture(7);
        let (cases, _, _) = sample_cell_targets(&fix, 4, 0);
        for &idx in &[0usize, 10] {
            let tc = &cases[idx];
            for arm in [ArmA::DetSemaev, ArmA::BilinearSection, ArmA::SharedNormCircuit] {
                let sys = build_arm_system(&fix.curve, 4, 7, tc.target, arm);
                if let Some(ref pts) = tc.planted_witness {
                    let w = construct_planted_witness_vector(&fix.curve, pts, tc.target, arm);
                    assert!(sys.eval_all_zero(&w));
                }
                let met = run_msolve_system_with_timeout(
                    &sys,
                    &format!("test_m4_B7_{idx}_{}", arm.as_str()),
                    15,
                );
                assert!(!met.timed_out);
                assert_eq!(met.is_sat, tc.is_sat);
            }
        }
    }

    #[test]
    fn test_padic_projective_group_law_and_formal_log_additivity() {
        let curves = select_20_ordinary_curves();
        let (_, c) = &curves[0];
        let padic = PadicCurve8::from_fp_curve(c);
        let g0 = padic.lift_min_int(c.gen);
        let n = c.order as u128;

        // Associativity including formal-group elements
        let t1 = padic.scalar_mul(n, g0);
        let t2 = padic.add(t1, t1);
        let lhs = padic.add(padic.add(g0, t1), t2);
        let rhs = padic.add(g0, padic.add(t1, t2));
        assert_eq!(lhs, rhs);

        // Formal group logarithm exact additivity mod p^8
        let log1 = padic.formal_group_log(t1);
        let log2 = padic.formal_group_log(t2);
        assert_eq!(log2, (2 * log1) % padic.p8);
    }

    #[test]
    fn test_kedlaya_coleman_vs_enat_and_cartier_identities() {
        let curves = select_20_ordinary_curves();
        // Test one generic and one j=0 curve
        for &idx in &[0usize, 10usize] {
            let (id, c) = &curves[idx];
            let padic = PadicCurve8::from_fp_curve(c);
            let p4 = (c.p as u128).pow(4);
            let (hasse, f_half) = precompute_curve_f_half(c);
            assert_eq!(hasse, (c.p + 1 - c.order).rem_euclid(c.p));

            let ked = build_kedlaya_frobenius(c);
            let (tilde_g, g0) = padic.canonical_torsion_lift(c.gen);
            assert_eq!(padic.quadratic_padic_height(tilde_g) % padic.p5, 0);

            // Quadratic height scaling on g0
            let g0_3 = padic.scalar_mul(3, g0);
            assert_eq!(
                padic.quadratic_padic_height(g0_3) % padic.p5,
                (9 * padic.quadratic_padic_height(g0)) % padic.p5
            );

            // Ward EDS quasi-quadratic discrepancy at k = 3
            let (eds_g, psi_g) = padic.ward_eds_quasi_height(tilde_g);
            let tilde_3g = padic.scalar_mul(3, tilde_g);
            let (eds_3g, _) = padic.ward_eds_quasi_height(tilde_3g);
            let diff = super::u256_mod::sub_mod_u128(
                eds_3g,
                super::u256_mod::mul_mod_u128(9, eds_g, padic.p8),
                padic.p8,
            ) % padic.p5;
            assert_eq!(diff, padic.padic_log_unit(psi_g[3]) % padic.p5, "Ward EDS discrepancy mismatch on {id}");

            // Kedlaya-Coleman vs E^nat cocycle: int_O^{tilde_g} (x dx / y) == -2 c_nat(tilde_g) mod p^4
            let c_nat = padic.enat_cocycle_coord(tilde_g);
            let (int_w0, int_xdx_y) = kedlaya_coleman_integral_mod_p4(&padic, &ked, tilde_g);
            let exp_col = super::u256_mod::neg_mod_u128((2 * (c_nat % p4)) % p4, p4);
            assert_eq!(int_w0, 0, "int omega_0 on torsion lift must vanish mod p^4 on {id}");
            assert_eq!(int_xdx_y, exp_col, "Coleman int x dx/y != -2 c_nat mod p^4 on {id}");

            // Cartier defect vs c_nat: delta(G) == -N * c_nat(G) mod p
            let delta_fast = cartier_defect_fast(c, &f_half, c.gen);
            let delta_direct = cartier_defect_direct_poly(c, &f_half, c.gen);
            assert_eq!(delta_fast, delta_direct);
            let exp_delta = neg_mod(mul_mod(c.order % c.p, (c_nat % (c.p as u128)) as u64, c.p), c.p);
            assert_eq!(delta_fast, exp_delta, "Cartier delta != -N c_nat mod p on {id}");
        }
    }

    #[test]
    fn test_smart_anomalous_positive_control_degree_one() {
        let anom = select_smart_anomalous_control();
        assert_eq!(anom.order, anom.p);
        let (_, f_half) = precompute_curve_f_half(&anom);
        let g = AffinePoint::Pt(anom.gen.0, anom.gen.1);
        let mut cur = AffinePoint::Infinity;
        let mut ks = Vec::new();
        let mut deltas = Vec::new();
        for k in 1..anom.p {
            cur = anom.add(cur, g);
            if let AffinePoint::Pt(x, y) = cur {
                ks.push(k);
                deltas.push(cartier_defect_fast(&anom, &f_half, (x, y)));
            }
        }
        assert_eq!(exact_lagrange_degree_fp(&ks, &deltas, anom.p), 1);
    }

    #[test]
    fn test_rho_negation_all_calibration_fixtures() {
        for &b_deg in &[7u64, 13, 19, 25] {
            let fix = select_calibration_fixture(b_deg);
            let g_pt = AffinePoint::Pt(fix.curve.gen.0, fix.curve.gen.1);
            for &m in &[3usize, 4usize] {
                let mut rho_rng = super::rng::SplitMix64::from_key(
                    "matched_rho_reference",
                    &format!("m{m}_B{b_deg}"),
                    0,
                    0,
                );
                for t_idx in 0..16u64 {
                    let k_sec = (rho_rng.next_u64() % (fix.curve.order - 1)) + 1;
                    let AffinePoint::Pt(qx, qy) = fix.curve.scalar_mul(k_sec, g_pt) else {
                        panic!("generator scalar mul hit infinity");
                    };
                    let (k_rec, _, _) = fix.curve.solve_rho_negation((qx, qy), t_idx + 1);
                    assert_eq!(k_rec, k_sec);
                }
            }
        }
    }
}
