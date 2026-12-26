#![forbid(unsafe_code)]
#![allow(clippy::needless_range_loop)]

pub mod bigint;
pub mod ecc;
pub mod panel1_chipfiring;
pub mod panel1_tate;
pub mod panel2_good_red;
pub mod panel3_tropical_semaev;

#[cfg(test)]
mod tests {
    use super::bigint::{BigInt, BigRat};
    use super::ecc::{generate_prime_order_curve, CurveQ, PointQ, SplitMix64};
    use super::panel1_chipfiring::{bareiss_jordan_solve, divisor_order, solve_crt_congruences, MultiGraph};
    use super::panel1_tate::TateCurve;
    use super::panel3_tropical_semaev::{s3_monomials_rat, Poly4};

    #[test]
    fn test_bigint_arithmetic_and_crt() {
        let a = BigInt::from_i128(123_456_789_012_345_678_901i128);
        let b = BigInt::from_i128(-987_654_321_098_765i128);
        let prod = a.mul(&b);
        let (q, r) = prod.div_rem(&b);
        assert_eq!(q, a);
        assert!(r.is_zero());

        let m = BigInt::from_u64(9_061_502_541_945); // kappa(W_31)
        let x = BigInt::from_u64(1_234_567_891);
        let inv = x.mod_inv(&m).unwrap();
        assert_eq!(x.mul(&inv).rem_euclid(&m), BigInt::one());
        assert_eq!(BigInt::from_i64(216).v_ell(2), 3);
        assert_eq!(BigInt::from_i64(216).v_ell(3), 3);
    }

    #[test]
    fn test_wheel_chipfiring_exact_dlp_and_dhar() {
        // W_8 has known spanning tree count L_16 - 2 = 2205
        let w8 = MultiGraph::wheel(8);
        let l0 = w8.reduced_laplacian();
        let m = w8.n - 1;
        let mut d1 = vec![0i64; w8.n];
        d1[0] = 1;
        d1[m] = -1;
        let col1: Vec<BigInt> = d1[..m].iter().map(|&v| BigInt::from_i64(v)).collect();
        let (kappa, adj1, _) = bareiss_jordan_solve(&l0, std::slice::from_ref(&col1));
        assert_eq!(kappa, BigInt::from_u64(2205));
        let ord = divisor_order(&kappa, &adj1[0]).to_u64().unwrap();
        let secret = (ord / 3).max(1);
        let d2 = w8.jac_mul_reduced(&d1, secret);
        let col2: Vec<BigInt> = d2[..m].iter().map(|&v| BigInt::from_i64(v)).collect();
        let (kap2, adj2, _) = bareiss_jordan_solve(&l0, &[col1, col2]);
        let (k_rec, _) = solve_crt_congruences(&kap2, &adj2[0], &adj2[1]).unwrap();
        assert_eq!(k_rec.to_u64().unwrap(), secret);
        let mut phi = vec![BigInt::zero(); w8.n];
        for i in 0..m {
            phi[i] = adj2[1][i].sub(&k_rec.mul(&adj2[0][i])).div_exact(&kap2);
        }
        let lphi = w8.apply_laplacian_big(&phi);
        for i in 0..w8.n {
            let rhs = BigInt::from_i64(d2[i]).sub(&k_rec.mul(&BigInt::from_i64(d1[i])));
            assert_eq!(lphi[i], rhs);
        }
    }

    #[test]
    fn test_tate_berkovich_skeleton_homomorphism() {
        let curve = TateCurve::new(5, 5, 2);
        assert_eq!(curve.vp_delta, 5);
        assert_eq!(curve.vp_j, -5);
        let u1 = curve.ctx.from_big(BigInt::from_u64(3), 1);
        let u2 = curve.ctx.from_big(BigInt::from_u64(7), 2);
        let p1 = curve.phi(&u1);
        let p2 = curve.phi(&u2);
        assert!(curve.check_on_curve(&p1, 12));
        assert!(curve.check_on_curve(&p2, 12));
        assert_eq!(curve.trop(&p1), 1);
        assert_eq!(curve.trop(&p2), 2);
        let p3 = curve.add(&p1, &p2);
        assert!(curve.check_on_curve(&p3, 10));
        assert_eq!(curve.trop(&p3), 3);
    }

    #[test]
    fn test_semaev_s3_and_s4_char0_and_fp() {
        let eq = CurveQ {
            name: "test",
            a: -7,
            b: 10,
        };
        let p1 = PointQ::Aff(BigRat::from_i64(1), BigRat::from_i64(2));
        let p2 = PointQ::Aff(BigRat::from_i64(2), BigRat::from_i64(2));
        let p3 = eq.add(&p1, &p2);
        if let (PointQ::Aff(x1, _), PointQ::Aff(x2, _), PointQ::Aff(x3, _)) = (&p1, &p2, &p3) {
            let mons = s3_monomials_rat(eq.a, eq.b, x1, x2, x3);
            let mut sum = BigRat::zero();
            for m in &mons {
                sum = sum.add(m);
            }
            assert!(sum.is_zero());
        }

        let mut rng = SplitMix64::new(42);
        let c = generate_prime_order_curve(12, &mut rng);
        assert_eq!(c.v_p_discriminant(), 0);
        assert!(c.v_p_j_invariant() >= 0);
        let s4 = Poly4::build_s4(c.a as i64, c.b as i64);
        let q1 = c.mul(c.gen, 3);
        let q2 = c.mul(c.gen, 7);
        let q3 = c.mul(c.gen, 11);
        let q4 = c.add(c.add(q1, q2), q3);
        if let (
            super::ecc::PointFp::Aff(x1, _),
            super::ecc::PointFp::Aff(x2, _),
            super::ecc::PointFp::Aff(x3, _),
            super::ecc::PointFp::Aff(x4, _),
        ) = (q1, q2, q3, q4)
        {
            let mons = s4.eval_monomials_big(&[x1, x2, x3, x4]);
            let mut sum = BigInt::zero();
            for m in &mons {
                sum = sum.add(m);
            }
            assert!(sum.rem_euclid(&BigInt::from_u64(c.p)).is_zero());
        }
    }
}
