#![forbid(unsafe_code)]

pub mod curves;
pub mod field;
pub mod panel1_ladder;
pub mod panel2_polylog;
pub mod panel3_sea;
pub mod stats;

#[cfg(test)]
mod tests {
    use crate::curves::{
        generate_cofactor_ell_curves, generate_montgomery_prime_subgroup_curve,
        generate_prime_order_curves, Point,
    };
    use crate::field::{mod_inv, mod_mul, mod_pow, PolyFp, Rng};
    use crate::panel1_ladder::{pollard_kangaroo_w16, solve_ladder_msolve};
    use crate::panel2_polylog::{
        cathelineau_4term_residual, precompute_inverses, run_fp_star_control,
        weil_reciprocity_conic_conic, weil_reciprocity_line_conic, weil_reciprocity_line_line,
        ConicDivisor, LineDivisor,
    };
    use crate::panel3_sea::{
        extract_elkies_kernel_poly, frobenius_eigenvalues_mod_ell, DivPolyTable, VeluIsogeny,
    };

    #[test]
    fn test_field_poly_factorization_and_resultant() {
        let p = 1009u64;
        let f1 = PolyFp::from_coeffs(vec![1009 - 3, 1], p); // x - 3
        let f2 = PolyFp::from_coeffs(vec![5, 2, 1], p); // x^2 + 2x + 5
        let prod = f1.mul(&f2);
        let mut rng = Rng::new(42);
        let facs = prod.factor_square_free(&mut rng);
        let mut recomp = PolyFp::constant(1, p);
        for fac in &facs {
            recomp = recomp.mul(fac);
        }
        assert_eq!(recomp, prod.monic());
        assert_eq!(f1.resultant(&f2), f2.eval(3));
    }

    #[test]
    fn test_montgomery_x_ladder_matches_full_mul() {
        let (curve, _n, p_pt) = generate_montgomery_prime_subgroup_curve(12, 2026122501);
        let Point::Affine(x_p, _) = p_pt else {
            panic!("affine");
        };
        for b in [3usize, 4, 5, 6] {
            for delta in [0u64, 1, (1u64 << b) - 1, (1u64 << (b - 1)) + 1] {
                let k = (1u64 << b) + delta;
                let Point::Affine(xq_full, _) = curve.mul(k, p_pt) else {
                    panic!("affine");
                };
                let xq_lad = curve.x_ladder_shifted(x_p, b, delta).expect("ladder ok");
                assert_eq!(xq_full, xq_lad);
            }
        }
    }

    #[test]
    fn test_panel1_msolve_and_kangaroo_positive_control() {
        let (curve, _n, p_pt) = generate_montgomery_prime_subgroup_curve(12, 2026122501);
        let res = solve_ladder_msolve(&curve, p_pt, 4, 11, &[], 15);
        assert!(!res.censored);
        assert!(res.exact_match, "msolve must recover exact 4-bit scalar");
        assert_eq!(res.delta_recovered, Some(11));
        assert_eq!(res.ideal_degree, Some(1));

        let (curve16, _n16, p_pt16) = generate_montgomery_prime_subgroup_curve(16, 2026122503);
        let res16 = solve_ladder_msolve(&curve16, p_pt16, 4, 10, &[], 15);
        assert!(!res16.censored);
        assert!(res16.exact_match, "msolve RUR output (p > 2^15) must recover exact 4-bit scalar");
        assert_eq!(res16.delta_recovered, Some(10));

        let q_shifted = curve.mul(11, p_pt);
        let (rec, gae) = pollard_kangaroo_w16(&curve, p_pt, q_shifted, 4, 999);
        assert_eq!(rec, 11);
        assert!(gae > 0);
    }

    #[test]
    fn test_panel2_weil_reciprocity_and_cathelineau() {
        let curves = generate_prime_order_curves(12, 1, 48119000);
        let (curve, n, g) = curves[0];
        let p = curve.p;
        let l1 = LineDivisor::from_two_points(&curve, curve.mul(2, g), curve.mul(5, g)).unwrap();
        let l2 = LineDivisor::from_two_points(&curve, curve.mul(11, g), curve.mul(19, g)).unwrap();
        let c1 = ConicDivisor::from_three_points(
            &curve,
            curve.mul(31, g),
            curve.mul(41, g),
            curve.mul(59, g),
        )
        .unwrap();
        let c2 = ConicDivisor::from_three_points(
            &curve,
            curve.mul(71, g),
            curve.mul(83, g),
            curve.mul(97, g),
        )
        .unwrap();
        assert_eq!(weil_reciprocity_line_line(&l1, &l2, p), Some(1));
        assert_eq!(weil_reciprocity_line_conic(&l1, &c1, p), Some(1));
        assert_eq!(weil_reciprocity_conic_conic(&c1, &c2, p), Some(1));

        let inv = precompute_inverses(p);
        assert_eq!(mod_mul(17, inv[17], p), 1);
        assert_eq!(cathelineau_4term_residual(13, 29, p, &inv), Some(0));
        assert!(n > 100);
    }

    #[test]
    fn test_panel2_fp_star_index_calculus_control() {
        let ctrl = run_fp_star_control(&[12], 5, 48119555, 50);
        assert_eq!(ctrl.total_targets, 5);
        assert_eq!(ctrl.total_recovered, 5);
        assert_eq!(mod_pow(2, 0, ctrl.primes[0]), 1);
        assert!(mod_inv(3, ctrl.primes[0]).is_some());
    }

    #[test]
    fn test_panel3_sea_divpoly_velu_and_cofactor_detection() {
        for ell in [3usize, 5, 7] {
            let cof = generate_cofactor_ell_curves(12, ell as u64, 1, 777 + ell as u64);
            let (curve, ord, n_sub, g) = cof[0];
            let div_tab = DivPolyTable::build(&curve, ell + 1);
            let psi = div_tab.psi_odd(ell);
            // Order-ell point must be root of psi_ell
            let t_pt = curve.mul(n_sub, g);
            let Point::Affine(xt, _) = t_pt else {
                panic!("order-ell point affine");
            };
            assert_eq!(psi.eval(xt), 0);

            let eigs = frobenius_eigenvalues_mod_ell(curve.p, ord, ell as u64);
            assert!(eigs.contains(&1));
            let mut rng = Rng::new(12345);
            let f_ker = extract_elkies_kernel_poly(&div_tab, ell, 1, &mut rng).unwrap();
            assert_eq!(f_ker.eval(xt), 0);

            let iso = VeluIsogeny::from_kernel(curve, ell, f_ker);
            assert_eq!(iso.codomain.order_exact(), ord);
            assert_eq!(iso.eval_point(t_pt), Point::Inf);
            let a = curve.mul(5, g);
            let b = curve.mul(9, g);
            assert_eq!(
                iso.eval_point(curve.add(a, b)),
                iso.codomain.add(iso.eval_point(a), iso.eval_point(b))
            );
        }
    }
}
