#![forbid(unsafe_code)]

pub mod field;
pub mod panels;
pub mod poly;
pub mod sos;

#[cfg(test)]
mod tests {
    use super::field::*;
    use super::poly::*;
    use super::sos::*;

    #[test]
    fn test_s3_direct_and_symmetric_vanish_on_curve_sums() {
        let mut rng = SplitMix64::new(12345);
        let curve = CurveFp::sample_prime_order(12, &mut rng);
        for _ in 0..25 {
            let k1 = 1 + rng.next_range(curve.order - 1);
            let k2 = 1 + rng.next_range(curve.order - 1);
            if k1 == k2 || k1 + k2 == curve.order {
                continue;
            }
            let p1 = curve.scalar_mul(k1, curve.g);
            let p2 = curve.scalar_mul(k2, curve.g);
            let p3 = curve.add(p1, p2);
            if let (PointFp::Affine(x1, _), PointFp::Affine(x2, _), PointFp::Affine(x3, _)) =
                (p1, p2, p3)
            {
                assert_eq!(curve.eval_s3(x1, x2, x3), 0);
                let s3_dir = build_s3_direct(&curve, x3);
                assert_eq!(s3_dir.eval(&[x1, x2]), 0);
                let s3_sym = build_s3_symmetric(&curve, x3);
                let e1 = fp_add(x1, x2, curve.p);
                let e2 = fp_mul(x1, x2, curve.p);
                assert_eq!(s3_sym.eval(&[e1, e2]), 0);
            }
        }
    }

    #[test]
    fn test_linear_nullstellensatz_and_pc_deg1() {
        let p = 1009u64;
        // x + 2y + 3 = 0, 2x + 4y + 7 = 0 => inconsistent at deg 1!
        let mut f1 = Poly::constant(p, 3);
        f1.add_term_fast(Monomial::var(0), 1);
        f1.add_term_fast(Monomial::var(1), 2);
        let mut f2 = Poly::constant(p, 7);
        f2.add_term_fast(Monomial::var(0), 2);
        f2.add_term_fast(Monomial::var(1), 4);
        let axioms = vec![f1, f2];
        let cert = exact_nullstellensatz_degree(2, &axioms, 1, 3).expect("refutable");
        assert_eq!(cert.degree, 1);
        assert!(cert.verified);
        let proof = exact_pc_degree(2, &axioms, 1, 3).expect("pc refutable");
        assert_eq!(proof.degree, 1);
        assert!(proof.verified);
    }

    #[test]
    fn test_php_n2_n3_n4_exact_and_unreduced_parity() {
        let r2 = solve_php_exact(2, 1009);
        assert_eq!(r2.d_ns, 3);
        assert_eq!(r2.d_pc, 2);
        assert!(r2.ns_verified_full && r2.pc_verified);

        // Cross-check PHP_2^3 against the generic unreduced 6-variable PC engine!
        let (axioms2, _, _, _, _) = build_php_axioms(2, 1009);
        let full_pc2 = exact_pc_degree(6, &axioms2, 1, 3).expect("unreduced PC must refute PHP_2^3");
        assert_eq!(full_pc2.degree, r2.d_pc);
        assert!(full_pc2.verified);

        let r3 = solve_php_exact(3, 1009);
        assert_eq!(r3.d_ns, 4);
        assert!(r3.d_pc >= 3 && r3.d_pc <= r3.d_ns);
        assert!(r3.ns_verified_full && r3.pc_verified);

        let r4 = solve_php_exact(4, 1009);
        assert_eq!(r4.d_ns, 5);
        assert!(r4.d_pc >= 3 && r4.d_pc <= r4.d_ns);
        assert!(r4.ns_verified_full && r4.pc_verified);
    }

    #[test]
    fn test_fp3_weil_descent_constant_refutation_degree() {
        let mut rng = SplitMix64::new(98765);
        for &p in &[19u64, 31, 43] {
            let curve = CurveFp3::sample_prime_order(p, &mut rng);
            let mut checked = 0;
            while checked < 2 {
                let k = 1 + rng.next_range(curve.order - 1);
                let PointFp3::Affine(xq, _) = curve.scalar_mul(k, curve.g) else { continue };
                let eqs = build_fp3_weil_descent_s3(&curve, xq);
                if let Some(cert) = exact_nullstellensatz_degree(2, &eqs, 4, 5) {
                    let proof = exact_pc_degree(2, &eqs, 2, cert.degree).expect("pc");
                    assert!(cert.degree <= 4);
                    assert!(proof.degree <= 3);
                    assert!(cert.verified && proof.verified);
                    checked += 1;
                }
            }
        }
    }

    #[test]
    fn test_prime_field_s3_unsat_refutation_degree_lower_bound() {
        let mut rng = SplitMix64::new(55555);
        let curve = CurveFp::sample_prime_order(12, &mut rng);
        let fb = curve.sample_factor_base(5, &mut rng);
        let roots: Vec<u64> = fb
            .iter()
            .map(|&(_, pt)| match pt {
                PointFp::Affine(x, _) => x,
                PointFp::Inf => unreachable!(),
            })
            .collect();
        let xq = loop {
            let k = 1 + rng.next_range(curve.order - 1);
            if let PointFp::Affine(x, _) = curve.scalar_mul(k, curve.g) {
                if roots.iter().all(|&r1| roots.iter().all(|&r2| curve.eval_s3(r1, r2, x) != 0)) {
                    break x;
                }
            }
        };
        let dir_axioms = vec![
            build_s3_direct(&curve, xq),
            build_factor_base_poly(curve.p, 0, &roots),
            build_factor_base_poly(curve.p, 1, &roots),
        ];
        let cert = exact_nullstellensatz_degree(2, &dir_axioms, 12, 14).expect("ns");
        let proof = exact_pc_degree(2, &dir_axioms, 5, cert.degree).expect("pc");
        assert!(cert.degree >= 6);
        assert!(proof.degree >= 5);
        assert!(proof.degree <= cert.degree);
        assert!(cert.verified && proof.verified);
    }

    #[test]
    fn test_sos_planted_controls_and_rho() {
        let mut rng = SplitMix64::new(424242);
        let curve = CurveFp::sample_prime_order(12, &mut rng);
        let lin = solve_planted_linear_sa(12, curve.p, 17, 1234);
        assert!(lin.exact_match);
        let s2 = solve_planted_small_bit_ecdlp_sos(&curve, 100, 3, 2);
        assert!(s2.exact_match && s2.verified);
        let s3 = solve_planted_small_bit_ecdlp_sos(&curve, 200, 5, 3);
        assert!(s3.exact_match && s3.verified);

        let k = 1 + rng.next_range(curve.order - 1);
        let q = curve.scalar_mul(k, curve.g);
        let rho = solve_pollard_rho_w16(&curve, q, 777);
        assert!(rho.verified && rho.k_rec == k);
    }
}
