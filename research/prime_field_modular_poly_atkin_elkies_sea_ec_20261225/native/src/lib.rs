#![forbid(unsafe_code)]

pub mod ec;
pub mod field;
pub mod modular_velu;
pub mod poly;
pub mod stats;

#[cfg(test)]
mod tests {
    use super::ec::*;
    use super::field::*;
    use super::modular_velu::*;
    use super::poly::*;

    #[test]
    fn test_phi2_known_cm_invariants() {
        for &p in &[1009u64, 4099, 65537, 1_000_003] {
            // j = 0 is 2-isogenous to j = 54000
            assert_eq!(eval_phi2(0, 54000 % p, p), 0);
            assert_eq!(eval_phi2(54000 % p, 0, p), 0);
            // j = 1728 is 2-isogenous to 1728 and 287496
            assert_eq!(eval_phi2(1728 % p, 1728 % p, p), 0);
            assert_eq!(eval_phi2(1728 % p, 287496 % p, p), 0);
            assert_eq!(eval_phi2(287496 % p, 1728 % p, p), 0);
        }
    }

    #[test]
    fn test_phi3_known_cm_invariants() {
        for &p in &[1009u64, 4099, 65537, 1_000_003] {
            // j = 0 is 3-isogenous to 0 and -12288000 mod p
            assert_eq!(eval_phi3(0, 0, p), 0);
            let j1 = fp_from_i128(-12_288_000, p);
            assert_eq!(eval_phi3(0, j1, p), 0);
            assert_eq!(eval_phi3(j1, 0, p), 0);
        }
    }

    #[test]
    fn test_velu2_matches_phi2_and_homomorphism() {
        let mut rng = SplitMix64::new(42);
        let c = sample_ordinary_curve(12, &mut rng, None, |cur| cur.order % 2 == 0);
        let isos = find_all_velu2_isogenies(&c, &mut rng, None);
        assert!(!isos.is_empty());
        let j_e = c.j_invariant();
        for iso in &isos {
            let j_p = iso.codomain.j_invariant();
            assert_eq!(eval_phi2(j_p, j_e, c.p), 0);
            for _ in 0..10 {
                let p1 = c.random_point(&mut rng);
                let p2 = c.random_point(&mut rng);
                let q1 = iso.eval(p1);
                let q2 = iso.eval(p2);
                assert!(iso.codomain.is_on_curve(q1));
                assert!(iso.codomain.is_on_curve(q2));
                assert_eq!(iso.eval(c.add(p1, p2)), iso.codomain.add(q1, q2));
            }
        }
    }

    #[test]
    fn test_velu3_matches_phi3_dual_and_trace() {
        let mut rng = SplitMix64::new(1337);
        // Sample a prime-order 3-volcano crater curve
        let mut r_check = SplitMix64::new(9999);
        let c = sample_prime_order_curve(13, &mut rng, Some(1), |cur| {
            has_3_volcano_crater_cycle(cur, &mut r_check)
        });
        let isos = find_all_velu3_isogenies(&c, &mut rng, None);
        assert_eq!(isos.len(), 4);
        let j_e = c.j_invariant();
        let phi3_roots = find_roots_fp(&phi3_poly_at_y(j_e, c.p), &mut rng, None);
        assert_eq!(phi3_roots.len(), 4);

        for iso in &isos {
            let j_p = iso.codomain.j_invariant();
            assert_eq!(eval_phi3(j_p, j_e, c.p), 0);
            assert!(verify_elkies_trace(iso.lambda_mod3, c.p, c.trace, 3));
            assert_eq!(count_points_exact(c.p, iso.codomain.a, iso.codomain.b), c.order);

            let dual = iso.find_dual(&mut rng).expect("dual 3-isogeny must exist");
            for _ in 0..10 {
                let pt = c.random_point(&mut rng);
                let mapped = iso.eval(pt);
                assert!(iso.codomain.is_on_curve(mapped));
                let back = dual.eval(mapped);
                assert_eq!(back, c.mul_scalar(3, pt));
            }
        }
    }

    #[test]
    fn test_velu5_elkies_homomorphism_and_trace() {
        let mut rng = SplitMix64::new(2026);
        let c = sample_prime_order_curve(13, &mut rng, None, |cur| {
            kronecker_prime(cur.frob_discriminant(), 5) == 1
        });
        let isos = find_all_velu5_isogenies(&c, &mut rng, None);
        assert_eq!(isos.len(), 2, "5-Elkies curve must have 2 rational 5-isogenies");
        for iso in &isos {
            assert!(
                verify_elkies_trace(iso.lambda_mod5, c.p, c.trace, 5),
                "5-Elkies eigenvalue must recover trace mod 5"
            );
            assert_eq!(count_points_exact(c.p, iso.codomain.a, iso.codomain.b), c.order);
            for _ in 0..15 {
                let p1 = c.random_point(&mut rng);
                let p2 = c.random_point(&mut rng);
                let q1 = iso.eval(p1);
                let q2 = iso.eval(p2);
                assert!(iso.codomain.is_on_curve(q1));
                assert!(iso.codomain.is_on_curve(q2));
                assert_eq!(iso.eval(c.add(p1, p2)), iso.codomain.add(q1, q2));
            }
        }
    }

    #[test]
    fn test_pollard_rho_w16_neg_exact_solve() {
        let mut rng = SplitMix64::new(777);
        let c = sample_prime_order_curve(14, &mut rng, None, |_| true);
        let g = c.random_point(&mut rng);
        assert_ne!(g, Point::Inf);
        for t in 0..4 {
            let k = 1 + rng.gen_range(c.order - 1);
            let q = c.mul_scalar(k, g);
            let res = pollard_rho_w16_neg(&c, g, q, 8888 + t);
            assert!(res.verified);
            assert_eq!(res.recovered_k, k);
        }
    }
}
