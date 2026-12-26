#![forbid(unsafe_code)]

pub mod binary_enc;
pub mod gf2n;
pub mod prime_fp;
pub mod solvers;
pub mod stats;

#[cfg(test)]
mod tests {
    use crate::binary_enc::{
        BinaryEncoding, encode_binary_s3, encode_binary_s4, extract_x_values,
        generate_planted_linear_xor,
    };
    use crate::gf2n::{BinCurve, BinPoint, Gf2n, GroundTruthClass, SplitMix64, mitm_classify_s3, mitm_classify_s4};
    use crate::prime_fp::{
        FpCurve, FpPoint, encode_fp_s3, extract_fp_x, mitm_s3_fp, pollard_rho_fp,
    };
    use crate::solvers::{SolverStatus, eval_gf2_msolve_poly, run_msolve, run_sat_solver};

    #[test]
    fn test_binary_fields_irreducible_and_orders() {
        let specs = [
            (11, 0x805u32, 1u32, 1u32, 1982usize),
            (11, 0x805, 1, 3, 2110),
            (13, 0x201B, 0, 1, 8012),
            (13, 0x201B, 1, 3, 8246),
            (17, 0x20009, 1, 1, 131174),
            (17, 0x20009, 1, 3, 130982),
        ];
        for (n, poly, a, b, expected_order) in specs {
            let f = Gf2n::new(n, poly);
            assert!(f.is_irreducible(), "GF(2^{n}) poly {poly:#x} not irreducible");
            let c = BinCurve::new(n, poly, a, b);
            assert_eq!(c.count_points(), expected_order);
        }
    }

    #[test]
    fn test_binary_s3_s4_identities_and_encodings() {
        let c = BinCurve::new(11, 0x805, 1, 1);
        let l = 4;
        // Find 3 on-curve points in V_4
        let pts: Vec<BinPoint> = (1u32..(1u32 << l))
            .filter_map(|x| c.lift_x(x))
            .collect();
        assert!(pts.len() >= 3);
        let p1 = pts[0];
        let p2 = pts[1];
        let p3 = pts[2];
        let q2 = c.add(p1, p2);
        let q3 = c.add(q2, p3);
        let BinPoint::Affine(x1, _) = p1 else { panic!() };
        let BinPoint::Affine(x2, _) = p2 else { panic!() };
        let BinPoint::Affine(x3, _) = p3 else { panic!() };
        let BinPoint::Affine(xq2, _) = q2 else { panic!() };
        let BinPoint::Affine(xq3, _) = q3 else { panic!() };

        assert_eq!(c.eval_s3(x1, x2, xq2), 0);
        assert_eq!(c.eval_s4(x1, x2, x3, xq3), 0);
        assert!(c.verify_s3_on_curve(x1, x2, q2));
        assert!(c.verify_s4_on_curve(x1, x2, x3, q3));

        // Verify all 4 encodings agree on SAT for S_3 and S_4
        for enc in BinaryEncoding::all() {
            let e3 = encode_binary_s3(&c, l, xq2, enc);
            let sc = run_sat_solver("cadical", &e3.dimacs, 3000, 100_000);
            assert_eq!(sc.status, SolverStatus::Sat);
            let xs = extract_x_values(&sc.model, &e3.x_cnf_vars);
            assert_eq!(c.eval_s3(xs[0], xs[1], xq2), 0);
            if enc.has_emem() {
                assert!(c.verify_s3_on_curve(xs[0], xs[1], q2));
            }
            if enc.has_sym() {
                assert!(xs[0] <= xs[1]);
            }
            let ms = run_msolve(&e3.msolve_input, 3000);
            assert_eq!(ms.status, SolverStatus::Sat);
        }

        let e4 = encode_binary_s4(&c, 3, xq3, BinaryEncoding::SymEMem);
        let _ = e4;
        // Check twist-only elimination on S_3
        let twist = c.twist_curve();
        let tw_pts: Vec<BinPoint> = (1u32..(1u32 << l))
            .filter(|&x| !c.is_on_curve_x(x))
            .filter_map(|x| twist.lift_x(x))
            .collect();
        let tq = twist.add(tw_pts[0], tw_pts[1]);
        let BinPoint::Affine(txq, _) = tq else { panic!() };
        let gt = mitm_classify_s3(&c, l, txq, false);
        assert_eq!(gt.class, GroundTruthClass::SatTwistOnly);
        let e3_dir = encode_binary_s3(&c, l, txq, BinaryEncoding::Direct);
        let e3_emem = encode_binary_s3(&c, l, txq, BinaryEncoding::EMem);
        assert_eq!(
            run_sat_solver("cadical", &e3_dir.dimacs, 3000, 100_000).status,
            SolverStatus::Sat
        );
        assert_eq!(
            run_sat_solver("cadical", &e3_emem.dimacs, 3000, 100_000).status,
            SolverStatus::Unsat
        );
        assert_eq!(run_msolve(&e3_emem.msolve_input, 3000).status, SolverStatus::Unsat);

        // Verify chained S4 MITM matches S4 polynomial on planted triple
        let gt4 = mitm_classify_s4(&c, l, xq3, true, true);
        assert_eq!(gt4.class, GroundTruthClass::SatOnCurve);
    }

    #[test]
    fn test_planted_linear_xor_msolve() {
        let mut rng = SplitMix64::new(12345);
        let (inp, planted) = generate_planted_linear_xor(10, &mut rng);
        let out = run_msolve(&inp, 3000);
        assert_eq!(out.status, SolverStatus::Sat);
        assert!(out.d_solv <= 1);
        assert_eq!(out.gb_polys.len(), 10);
        for p in &out.gb_polys {
            assert_eq!(eval_gf2_msolve_poly(p, &planted), 0);
        }
    }

    #[test]
    fn test_prime_field_curves_bitblast_msolve_mitm_and_rho() {
        let specs = [
            (6usize, 53u64, 1u64, 8u64, 61u64, 8usize),
            (7, 101, 1, 46, 109, 11),
            (8, 211, 1, 1, 223, 16),
            (9, 467, 1, 1, 443, 22),
            (10, 1009, 1, 14, 1013, 32),
        ];
        let mut rng = SplitMix64::new(98765);
        for (bits, p, a, b, order, fb_size) in specs {
            let c = FpCurve::new(p, a, b, order);
            assert_eq!(c.count_points(), order);
            let fb = c.build_factor_base(fb_size);
            let p1 = c.lift_x(fb[0]).unwrap();
            let p2 = c.lift_x(fb[1]).unwrap();
            let q = c.add(p1, p2);
            let FpPoint::Affine(xq, _) = q else { panic!() };
            assert_eq!(c.eval_s3(fb[0], fb[1], xq), 0);
            let mitm = mitm_s3_fp(&c, &fb, q);
            assert!(mitm.is_sat && mitm.ec_verified);

            if bits <= 8 {
                let enc = encode_fp_s3(&c, bits, &fb, xq);
                let sc = run_sat_solver("cadical", &enc.dimacs, 3000, 200_000);
                assert_eq!(sc.status, SolverStatus::Sat);
                let (rx1, rx2) = extract_fp_x(&sc.model, &enc.x1_vars, &enc.x2_vars);
                assert!(c.verify_s3_on_curve(rx1, rx2, q));
                let ms = run_msolve(&enc.msolve_input, 3000);
                assert_eq!(ms.status, SolverStatus::Sat);
            }

            let rho = pollard_rho_fp(&c, p1, c.mul_scalar(p1, 17), &mut rng);
            assert!(rho.verified);
        }
    }
}
