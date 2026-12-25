#![forbid(unsafe_code)]

pub mod curve;
pub mod field;
pub mod gluing;
pub mod pairing;
pub mod solvers;

#[cfg(test)]
mod tests {
    use crate::curve::{
        EllipticCurve, Point, find_anomalous_curve, find_ss_prime,
    };
    use crate::field::{Fp, Fp2, SplitMix64, is_prime, largest_prime_factor};
    use crate::gluing::{GluedGenus2, GluedGenus2P2};
    use crate::pairing::{
        bsgs_fp2, distortion_map_ss, tate_pairing_elliptic, tate_pairing_genus2_phi,
        tate_pairing_genus2_pullback1, tate_pairing_genus2_pullback2,
    };
    use crate::solvers::{audit_coset_conservation, glued_coset_e2e_solver, pollard_rho_w16};

    fn make_ss_pair(bits: u32, idx: usize, rng: &mut SplitMix64) -> (GluedGenus2, u64, u64) {
        let p = find_ss_prime(bits, idx);
        let fp = Fp::new(p);
        let e_aux = EllipticCurve::short_weierstrass(p, fp.neg(1), 0); // y^2 = x^3 - x
        let r_aux = [0, 1, fp.neg(1)];
        loop {
            let a = 1 + rng.gen_range(p - 2);
            let b = 1 + rng.gen_range(p - 2);
            if a == b {
                continue;
            }
            let e_hard = EllipticCurve::from_roots(p, [0, a, b]);
            if !e_hard.is_smooth() {
                continue;
            }
            let ord = e_hard.order();
            if !ord.is_multiple_of(4) {
                continue;
            }
            let n_hard = ord / 4;
            if !is_prime(n_hard) || n_hard == p || (p * p - 1).is_multiple_of(n_hard) {
                continue;
            }
            if let Some(g) = GluedGenus2::glue_split_2torsion(e_hard, [0, a, b], e_aux, r_aux) {
                return (g, n_hard, p + 1);
            }
        }
    }

    fn make_anom_pair(bits: u32, idx: usize, rng: &mut SplitMix64) -> (GluedGenus2, u64, u64) {
        let (p, e_aux) = find_anomalous_curve(bits, idx);
        loop {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            let e_hard = EllipticCurve::short_weierstrass(p, a, b);
            if !e_hard.is_smooth() {
                continue;
            }
            let ord = e_hard.order();
            if !is_prime(ord) || ord == p || (p * p - 1).is_multiple_of(ord) {
                continue;
            }
            if let Some(g) = GluedGenus2::glue_irreducible_2torsion(e_hard, e_aux, rng) {
                return (g, ord, p);
            }
        }
    }

    #[test]
    fn test_ss_gluing_homomorphism_and_dual() {
        let mut rng = SplitMix64::new(12345);
        let (g, n_hard, ord_aux) = make_ss_pair(12, 0, &mut rng);
        for _ in 0..50 {
            let p1 = g.e1.random_point(&mut rng);
            let p2 = g.e1.random_point(&mut rng);
            let r1 = g.e2.random_point(&mut rng);
            let r2 = g.e2.random_point(&mut rng);
            let d1 = g.phi(p1, r1);
            let d2 = g.phi(p2, r2);
            assert!(g.is_valid_divisor(d1));
            assert!(g.is_valid_divisor(d2));
            let d_sum = g.add(d1, d2);
            let d_direct = g.phi(g.e1.add(p1, p2), g.e2.add(r1, r2));
            assert_eq!(d_sum, d_direct);
            let (h1, h2) = g.phi_hat(d1);
            assert_eq!(h1, g.e1.double(p1));
            assert_eq!(h2, g.e2.double(r1));
        }
        assert!(n_hard > 100);
        assert_eq!(ord_aux, g.fp.p + 1);
    }

    #[test]
    fn test_anom_gluing_homomorphism_and_padic_decoupling() {
        let mut rng = SplitMix64::new(67890);
        let (g, n_hard, p) = make_anom_pair(12, 0, &mut rng);
        let g1 = g.e1.generator_of_order(n_hard, n_hard, &mut rng);
        let g2 = g.e2.generator_of_order(p, p, &mut rng);

        // Verify homomorphism & dual
        for _ in 0..30 {
            let p1 = g.e1.random_point(&mut rng);
            let r1 = g.e2.random_point(&mut rng);
            let d1 = g.phi(p1, r1);
            assert!(g.is_valid_divisor(d1));
            assert_eq!(g.phi_hat(d1), (g.e1.double(p1), g.e2.double(r1)));
        }

        // Lift to Z/p^2Z and check exact pullback formal-group logs!
        let lifted = GluedGenus2P2::lift(g.clone(), 1, 2);
        let g1_p2 = lifted.e1_p2.lift_point(g1, 0).unwrap();
        let g2_p2 = lifted.e2_p2.lift_point(g2, 0).unwrap();
        let d_base = lifted.phi_p2(g1_p2, g2_p2).unwrap();
        let m = p * n_hard;
        let (base_l1, base_l2) = lifted.formal_group_log_of_multiple(d_base, m).unwrap();
        assert_ne!(base_l1, 0, "anomalous base log must be nonzero");
        assert_eq!(base_l2, 0, "hard component must vanish identically mod p");

        // Cross-check exact pullback formula against elliptic curve formal-group log on E2!
        let e2_log = lifted.e2_p2.formal_group_log_of_multiple(g2_p2, p).unwrap();
        let fp = Fp::new(p);
        let expected_l1 = fp.neg(fp.div(fp.mul(n_hard % p, e2_log), g.f1_s).unwrap());
        assert_eq!(base_l1, expected_l1);

        // Positive control: 1-query recovery of k_aux, 0 leakage of k_hard!
        for _ in 0..10 {
            let k_hard = 1 + rng.gen_range(n_hard - 1);
            let k_aux = 1 + rng.gen_range(p - 1);
            let q1 = g.e1.mul(g1, k_hard);
            let q2 = g.e2.mul(g2, k_aux);
            let q1_p2 = lifted.e1_p2.lift_point(q1, rng.gen_range(p)).unwrap();
            let q2_p2 = lifted.e2_p2.lift_point(q2, rng.gen_range(p)).unwrap();
            let d_q = lifted.phi_p2(q1_p2, q2_p2).unwrap();
            let (l1, l2) = lifted.formal_group_log_of_multiple(d_q, m).unwrap();
            let recovered_aux = fp.div(l1, base_l1).unwrap();
            assert_eq!(recovered_aux, k_aux);
            assert_eq!(l2, 0);
        }
    }

    #[test]
    fn test_genus2_tate_pairing_orthogonality_and_mov_control() {
        let mut rng = SplitMix64::new(24680);
        let (g, n_hard, ord_aux) = make_ss_pair(12, 0, &mut rng);
        let p = g.fp.p;
        let f2 = Fp2::new(p, p - 1); // p = 3 mod 4 => -1 is non-square
        let ell_aux = largest_prime_factor(ord_aux / 4);
        let g_hard = g.e1.generator_of_order(4 * n_hard, n_hard, &mut rng);
        let g_aux = g.e2.generator_of_order(ord_aux, ell_aux, &mut rng);

        let d_aux = g.phi(Point::Infinity, g_aux);
        let psi_g_aux = distortion_map_ss(f2, g_aux);
        let e_base = tate_pairing_genus2_pullback2(&g, f2, d_aux, psi_g_aux, ell_aux, &mut rng);
        assert_ne!(e_base, f2.one(), "positive control pairing must be non-degenerate");

        // Verify exact Richelot square identity: e_{Jac(C)}(Phi(O, R1), Phi(O, R2)) == e_{E_aux}(R1, R2)^2
        let e_ell = tate_pairing_elliptic(g.e2, f2, g_aux, psi_g_aux, ell_aux, &mut rng);
        assert_eq!(e_base, f2.sq(e_ell));

        // Positive control MOV solve + hard-factor annihilation!
        for _ in 0..8 {
            let k_hard = 1 + rng.gen_range(n_hard - 1);
            let k_aux = 1 + rng.gen_range(ell_aux - 1);
            let q_hard = g.e1.mul(g_hard, k_hard);
            let q_aux = g.e2.mul(g_aux, k_aux);
            let q_hard_fp2 = match q_hard {
                Point::Infinity => crate::curve::PointFp2::Infinity,
                Point::Affine(x, y) => {
                    crate::curve::PointFp2::Affine(f2.from_fp(x), f2.from_fp(y))
                }
            };
            let psi_q_aux = distortion_map_ss(f2, q_aux);

            // Hard factor annihilated identically
            let e_hard_only =
                tate_pairing_genus2_pullback1(&g, f2, d_aux, q_hard_fp2, ell_aux, &mut rng);
            assert_eq!(e_hard_only, f2.one());

            // Combined pairing depends ONLY on q_aux and solves k_aux!
            let e_comb =
                tate_pairing_genus2_phi(&g, f2, d_aux, q_hard_fp2, psi_q_aux, ell_aux, &mut rng);
            assert_eq!(e_comb, f2.pow(e_base, u128::from(k_aux)));
            let recovered = bsgs_fp2(f2, e_base, e_comb, ell_aux).unwrap();
            assert_eq!(recovered, k_aux);
        }
    }

    #[test]
    fn test_coset_conservation_and_e2e_solvers() {
        let mut rng = SplitMix64::new(13579);
        let (g, n_hard, p) = make_anom_pair(12, 0, &mut rng);
        let g_hard = g.e1.generator_of_order(n_hard, n_hard, &mut rng);
        let g_aux = g.e2.generator_of_order(p, p, &mut rng);

        // Conservation check on odd-order Hard x Anomalous (100% two-way exact!)
        let targets: Vec<Point> = (0..16)
            .map(|_| g.e1.mul(g_hard, 1 + rng.gen_range(n_hard - 1)))
            .collect();
        let audit = audit_coset_conservation(&g, p, true, &targets, 120);
        assert_eq!(audit.forward_conservation_violations, 0);
        assert_eq!(audit.free_r_aux_hits, audit.direct_e_hard_hits);
        assert_eq!(audit.two_way_exact_matches, audit.direct_e_hard_hits);

        // E2E solve parity
        let k_true = 1 + rng.gen_range(n_hard - 1);
        let q_hard = g.e1.mul(g_hard, k_true);
        let res_rho = pollard_rho_w16(g.e1, g_hard, q_hard, n_hard, 999);
        assert!(res_rho.verified);
        assert_eq!(res_rho.found_k, k_true);
        let res_coset = glued_coset_e2e_solver(&g, g_hard, q_hard, n_hard, p, true, 999);
        assert!(res_coset.verified);
        assert_eq!(res_coset.found_k, k_true);
        assert_ne!(g_aux, Point::Infinity);
    }
}
