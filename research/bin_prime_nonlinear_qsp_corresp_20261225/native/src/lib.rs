#![forbid(unsafe_code)]

//! Wave 58B (`BIN-PRIME-NONLINEAR-QSP-CORRESP-20261225`) zero-dependency Rust engine.
//! Directly resolves `LEAD-ICB-quasi-subfield-polynomials` and `IDEA-20260916-a17f43`.

pub mod fp;
pub mod gf2;
pub mod msolve;
pub mod panels;

#[cfg(test)]
mod tests {
    use crate::fp::{
        dickson_fp, eval_poly_fp, is_prime_u64, monic_vanishing_poly_fp, FpCurve, FpPoint,
    };
    use crate::gf2::{factor_cyclotomic_f2, ord2_mod, BinCurve, BinPoint, Gf2n, Rng64};
    use crate::msolve::{
        build_fp_s3_membership, build_true_subfield_s3_boolean, eval_fp_s3,
        parse_linear_boolean_solutions, run_msolve,
    };

    #[test]
    fn test_gf2n_field_axioms_and_quadratic_solver() {
        let f = Gf2n::new(11, 0x805);
        for x in 1u32..40 {
            let ix = f.inv(x);
            assert_eq!(f.mul(x, ix), 1);
            assert_eq!(f.sq(f.sqrt(x)), x);
            let rhs = f.sq(x) ^ x;
            assert_eq!(f.trace(rhs), 0);
            let z = f.solve_quad(rhs).expect("trace-0 quadratic must solve");
            assert_eq!(f.sq(z) ^ z, rhs);
        }
    }

    #[test]
    fn test_binary_curve_semaev3_and_two_isogeny() {
        let f = Gf2n::new(11, 0x805);
        let c = BinCurve::new(f.clone(), 1, 7);
        let p1 = (1..200u32).find_map(|x| c.lift_x(x)).unwrap();
        let p2 = (20..200u32).find_map(|x| c.lift_x(x)).unwrap();
        let p3 = c.add(p1, p2);
        if let (BinPoint::Affine(x1, _), BinPoint::Affine(x2, _), BinPoint::Affine(x3, _)) =
            (p1, p2, p3)
        {
            assert_eq!(c.semaev3(x1, x2, x3), 0);
            // Verify 2-isogeny invariance under T2 = (0, sqrt(b))
            let t2 = BinPoint::Affine(0, c.sqrt_b);
            assert!(c.is_on_curve(t2));
            assert_eq!(c.double(t2), BinPoint::Inf);
            if let BinPoint::Affine(x_t, _) = c.add(p1, t2) {
                assert_eq!(c.two_isogeny_x(x1), c.two_isogeny_x(x_t));
            }
        } else {
            panic!("expected affine points");
        }
    }

    #[test]
    fn test_panel2a_exact_f2_factorizations_53_to_131() {
        for &(n, expected_d) in &[(53usize, 52usize), (73, 9), (89, 11), (113, 28), (127, 7), (131, 130)] {
            assert_eq!(ord2_mod(n), expected_d);
            let (d, irreds) = factor_cyclotomic_f2(n, 2026122502);
            assert_eq!(d, expected_d);
            assert_eq!(irreds.len(), (n - 1) / expected_d);
        }
    }

    #[test]
    fn test_composite_subfield_msolve_exact_parity() {
        let f = Gf2n::new(12, 0x1009);
        let sub = f.subfield_elements(6);
        assert_eq!(sub.len(), 64);
        let basis = Gf2n::extract_basis(&sub);
        assert_eq!(basis.len(), 6);
        let c = BinCurve::new(f, 1, 5);
        // Find a planted decomposable target
        let pts: Vec<BinPoint> = sub.iter().filter_map(|&x| if x != 0 { c.lift_x(x) } else { None }).collect();
        let sum = c.add(pts[1], pts[4]);
        let xr = match sum {
            BinPoint::Affine(x, _) => x,
            BinPoint::Inf => panic!("inf"),
        };
        let (body, nv, ne, md) = build_true_subfield_s3_boolean(&c, &basis, xr);
        let run = run_msolve("unit_p1_n12", &body, nv, ne, md, 1500);
        assert!(!run.censored);
        let sols = parse_linear_boolean_solutions(&run.output_text, &basis, &c);
        assert!(!sols.is_empty());
        for &(x1, x2) in &sols {
            assert_eq!(c.semaev3(x1, x2, xr), 0);
        }
    }

    #[test]
    fn test_fp_curve_vanishing_s3_and_pollard_rho() {
        let mut rng = Rng64::new(12345);
        let curves = FpCurve::generate_prime_order_curves(12, 1, &mut rng);
        let (c, g) = curves[0];
        assert!(is_prime_u64(c.order));
        let p1 = c.scalar_mul(g, 17);
        let p2 = c.scalar_mul(g, 29);
        let p3 = c.add(p1, p2);
        if let (FpPoint::Affine(x1, _), FpPoint::Affine(x2, _), FpPoint::Affine(x3, _)) = (p1, p2, p3) {
            assert_eq!(eval_fp_s3(&c, x1, x2, x3), 0);
            let poly = monic_vanishing_poly_fp(&[x1, x2, 1, 2], c.p);
            assert_eq!(poly.len() - 1, 4);
            assert_eq!(eval_poly_fp(&poly, x1, c.p), 0);
            assert_eq!(eval_poly_fp(&poly, x2, c.p), 0);
            let (body, nv, ne, md) = build_fp_s3_membership(&c, x3, &poly);
            let run = run_msolve("unit_fp_s3", &body, nv, ne, md, 1500);
            assert!(!run.censored);
            assert!(run.gb_size > 0);
        }
        // Dickson check
        assert_eq!(dickson_fp(2, 5, 3, c.p), (25 + c.p - 6) % c.p);
        // Verified Pollard rho solve
        let secret = 777 % (c.order - 1) + 1;
        let q = c.scalar_mul(g, secret);
        let (k_rec, _steps, ok) = c.solve_pollard_rho_neg(g, q, 16, 999);
        assert!(ok && k_rec == secret);
    }
}
