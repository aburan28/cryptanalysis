#![forbid(unsafe_code)]

pub mod curve;
pub mod field;
pub mod panels;

#[cfg(test)]
mod tests {
    use crate::curve::{
        find_first_point, sample_cold_prime_order_curve, solve_affine_rho_w16,
        solve_montgomery_batch_rho_w16, tate_pairing_k2_c, AffinePoint, Curve,
    };
    use crate::field::{
        det3_fp, matmul_schoolbook, matmul_strassen_pow2, matrix_rank_fp, mul_mod,
        solve_quadratic_cz, FieldStats, Fp2, SplitMix64,
    };
    use crate::panels::eval_s3_batch_strassen;

    #[test]
    fn test_strassen_recursive_exact_parity_and_count() {
        let p = 65521u64;
        let mut rng = SplitMix64::new(12345);
        for &n in &[2usize, 4, 8, 16] {
            let a: Vec<u64> = (0..n * n).map(|_| rng.gen_range(p)).collect();
            let b: Vec<u64> = (0..n * n).map(|_| rng.gen_range(p)).collect();
            let mut st_s = FieldStats::default();
            let c_s = matmul_strassen_pow2(&a, &b, n, p, &mut st_s);
            let mut st_b = FieldStats::default();
            let c_b = matmul_schoolbook(&a, &b, n, p, &mut st_b);
            assert_eq!(c_s, c_b);
            let k = n.trailing_zeros();
            assert_eq!(st_s.fmul, 7u64.pow(k));
            assert_eq!(st_b.fmul, (n * n * n) as u64);
        }
    }

    #[test]
    fn test_tate_pairing_k2_bilinearity_exact() {
        // p = 4079 == 3 mod 4; p+1 = 4080 = 4 * 15 * 68? Use p = 1019: p+1 = 1020 = 4 * 15 * 17
        let p = 1019u64;
        let n_ss = 17u64;
        let c2 = 15u64;
        let mut p_pt = AffinePoint::Infinity;
        for step in 1..p {
            let cand = find_first_point(p, 1, 0, step);
            let tmp = Curve { p, a: 1, b: 0, n: n_ss, g: cand };
            let pr = tmp.scalar_mul_affine(cand, 4 * c2);
            if pr != AffinePoint::Infinity && tmp.scalar_mul_affine(pr, n_ss) == AffinePoint::Infinity {
                p_pt = pr;
                break;
            }
        }
        let curve = Curve { p, a: 1, b: 0, n: n_ss, g: p_pt };
        let mut st = FieldStats::default();
        let e_pp = tate_pairing_k2_c(&curve, n_ss, p_pt, p_pt, &mut st);
        assert_ne!(e_pp, Fp2::ONE);
        assert_eq!(e_pp.pow_c(n_ss as u128, p, &mut st), Fp2::ONE);
        for a in 1..6u64 {
            for b in 1..6u64 {
                let ap = curve.scalar_mul_affine(p_pt, a);
                let bp = curve.scalar_mul_affine(p_pt, b);
                let lhs = tate_pairing_k2_c(&curve, n_ss, ap, bp, &mut st);
                let rhs = e_pp.pow_c(mul_mod(a, b, n_ss) as u128, p, &mut st);
                assert_eq!(lhs, rhs);
            }
        }
    }

    #[test]
    fn test_s3_tensor_symmetry_ranks_and_strassen_parity() {
        let mut rng = SplitMix64::new(98765);
        let curve = sample_cold_prime_order_curve(12, &mut rng);
        let t = curve.tensor_s3();
        #[allow(clippy::needless_range_loop)]
        for i in 0..3 {
            for j in 0..3 {
                for k in 0..3 {
                    assert_eq!(t[i][j][k], t[j][i][k]);
                    assert_eq!(t[i][j][k], t[i][k][j]);
                }
            }
        }
        let m2 = curve.tensor_s3_slice(2);
        assert_eq!(det3_fp(&m2, curve.p), 2 % curve.p);
        let mut f1 = vec![vec![0u64; 9]; 3];
        for i in 0..3 {
            for j in 0..3 {
                for k in 0..3 {
                    f1[i][j * 3 + k] = t[i][j][k];
                }
            }
        }
        assert_eq!(matrix_rank_fp(f1, curve.p), 3);

        let xs: Vec<u64> = (1..=12).collect();
        let mut st_s = FieldStats::default();
        let (c2, c1, c0) = eval_s3_batch_strassen(&curve, &xs, &mut st_s);
        let mut st_d = FieldStats::default();
        for i in 0..xs.len() {
            for j in 0..xs.len() {
                let (d2, d1, d0) = curve.s3_coeffs_direct_c(xs[i], xs[j], &mut st_d);
                assert_eq!((c2[i * xs.len() + j], c1[i * xs.len() + j], c0[i * xs.len() + j]), (d2, d1, d0));
            }
        }
    }

    #[test]
    fn test_coord_parity_cz_and_rho_solvers() {
        let mut rng = SplitMix64::new(54321);
        let curve = sample_cold_prime_order_curve(12, &mut rng);
        let mut st = FieldStats::default();
        for k in [2u64, 7, 19, 123, curve.n - 3] {
            let pa = curve.scalar_mul_affine_c(curve.g, k, &mut st);
            let pj = curve.scalar_mul_jac_c(curve.g, k, &mut st);
            let xm = curve.scalar_mul_montgomery_x_c(curve.g, k, &mut st);
            assert_eq!(pa, pj);
            if let AffinePoint::Point(xa, _) = pa {
                assert_eq!(xm, Some(xa));
            }
        }
        // S_3 CZ root check on P_1 = G, P_2 = 2G
        let AffinePoint::Point(x1, _) = curve.g else { panic!() };
        let p2 = curve.add_affine(curve.g, curve.g);
        let AffinePoint::Point(x2, _) = p2 else { panic!() };
        let (c2, c1, c0) = curve.s3_coeffs_direct_c(x1, x2, &mut st);
        let roots = solve_quadratic_cz(c2, c1, c0, curve.p, &mut rng, &mut st);
        assert!(!roots.is_empty());
        for &r in &roots {
            assert_eq!(curve.eval_s3_direct(x1, x2, r), 0);
        }

        // Rho recovery check
        let k_sec = 2 + rng.gen_range(curve.n - 3);
        let q = curve.scalar_mul_affine(curve.g, k_sec);
        let r_aff = solve_affine_rho_w16(&curve, q, 16, 1111);
        assert!(r_aff.verified);
        assert_eq!(curve.scalar_mul_affine(curve.g, r_aff.k_rec), q);
        let r_mont = solve_montgomery_batch_rho_w16(&curve, q, 16, 8, 2222);
        assert!(r_mont.verified);
        assert_eq!(curve.scalar_mul_affine(curve.g, r_mont.k_rec), q);
    }
}
