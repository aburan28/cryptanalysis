#![forbid(unsafe_code)]

pub mod arith;
pub mod ec;
pub mod fpext;
pub mod pairing;
pub mod panels;

#[cfg(test)]
mod tests {
    use std::collections::HashSet;

    use crate::arith::{is_prime_u64, mult_order_mod_prime, sqrt_mod, SplitMix64};
    use crate::ec::{
        curve_order_bsgs, ext_curve_order, pollard_rho_w16, sample_g2_generator,
        sample_prime_order_curve, sample_subgroup_gen_fp, Curve, Endo, Point,
    };
    use crate::fpext::{ExtField, FpExt};
    use crate::pairing::{
        dlog_mu_r_bsgs, reduced_tate_direct, reduced_tate_shifted, weil_pairing_shifted,
        FpMillerPlan,
    };
    use crate::panels::{
        construct_cm3_pf_curve, construct_cm4_pf_curve, construct_velu_cm8_curve,
    };

    #[test]
    fn test_ext_field_arith_and_frob_all_k() {
        let mut rng = SplitMix64::new(42);
        let primes_k = [(10007u64, 2usize), (10009, 3), (10009, 4), (10009, 6)];
        for (p, k) in primes_k {
            assert!(is_prime_u64(p));
            let ext = ExtField::new(p, k);
            for _ in 0..8 {
                let a = ext.random_elem(&mut rng);
                if a.is_zero(k) {
                    continue;
                }
                let a_inv = ext.inv(a).expect("nonzero element must invert");
                assert!(ext.mul(a, a_inv).is_one(k));
                // Frobenius equals x^p
                assert_eq!(ext.frob(a), ext.pow_u128(a, p as u128));
                // Square root roundtrip on a^2
                let sq = ext.sq(a);
                let rt = ext.sqrt(sq, &mut rng).expect("square must have sqrt");
                assert_eq!(ext.sq(rt), sq);
            }
        }
    }

    #[test]
    fn test_supersingular_distortion_pairing_and_mov() {
        let mut rng = SplitMix64::new(101);
        // p = 4 * 1019 - 1 = 4075 (not prime), try r = 1021 -> p = 4083 (div by 3), r = 1031 -> p = 4123,
        // find small p = 4*r - 1 prime:
        let (p, r) = (1000u64..2000)
            .filter(|&r| is_prime_u64(r) && is_prime_u64(4 * r - 1))
            .map(|r| (4 * r - 1, r))
            .next()
            .unwrap();
        let curve = Curve { p, a: 1, b: 0 };
        assert_eq!(curve_order_bsgs(&curve, &mut rng), p + 1);
        assert_eq!(mult_order_mod_prime(p, r), 2);
        let ext = ExtField::with_beta(p, 2, p - 1);
        let p_fp = sample_subgroup_gen_fp(&curve, p + 1, r, &mut rng);
        let p_ext = curve.embed_point(p_fp);
        let phi_p = Endo::SupersingularDistortion.eval_ext(&curve, &ext, p_ext);
        let g = reduced_tate_direct(&curve, &ext, p_ext, phi_p, r).unwrap();
        assert!(!g.is_one(2));
        assert!(ext.pow_u128(g, r as u128).is_one(2));

        let k_true = 317u64 % r;
        let q_fp = curve.mul(p_fp, k_true);
        let phi_q = Endo::SupersingularDistortion.eval_ext(&curve, &ext, curve.embed_point(q_fp));
        let h = reduced_tate_direct(&curve, &ext, p_ext, phi_q, r).unwrap();
        assert_eq!(h, ext.pow_u128(g, k_true as u128));
        let k_rec = dlog_mu_r_bsgs(&ext, g, h, r).unwrap();
        assert_eq!(k_rec, k_true);
    }

    #[test]
    fn test_weil_and_tate_properties_ordinary_k3_k4_k6() {
        let mut rng = SplitMix64::new(777);
        let mut used = HashSet::new();
        let cases = [
            construct_cm4_pf_curve(2, 14, &mut used, &mut rng),
            construct_cm3_pf_curve(3, 14, &mut used, &mut rng),
            construct_cm4_pf_curve(4, 14, &mut used, &mut rng),
            construct_cm3_pf_curve(6, 14, &mut used, &mut rng),
        ];
        for pf in cases {
            let ext = ExtField::new(pf.curve.p, pf.k);
            let n_ext = ext_curve_order(pf.curve.p, pf.t, pf.k);
            assert!(n_ext.is_multiple_of((pf.r as u128) * (pf.r as u128)));
            let p_fp = sample_subgroup_gen_fp(&pf.curve, pf.n, pf.r, &mut rng);
            let p_ext = pf.curve.embed_point(p_fp);
            let r_ext = sample_g2_generator(&pf.curve, &ext, pf.t, pf.r, &mut rng);
            let shift_s = pf.curve.random_point_ext(&ext, &mut rng);

            let w_pr = weil_pairing_shifted(&pf.curve, &ext, p_ext, r_ext, pf.r, shift_s).unwrap();
            let w_rp = weil_pairing_shifted(&pf.curve, &ext, r_ext, p_ext, pf.r, shift_s).unwrap();
            let w_pp = weil_pairing_shifted(&pf.curve, &ext, p_ext, p_ext, pf.r, shift_s).unwrap();
            // Non-degenerate, order r, alternating (w(P,P)=1), antisymmetric (w(P,R)*w(R,P)=1)
            assert!(!w_pr.is_one(pf.k));
            assert!(ext.pow_u128(w_pr, pf.r as u128).is_one(pf.k));
            assert!(w_pp.is_one(pf.k));
            assert!(ext.mul(w_pr, w_rp).is_one(pf.k));

            // Bilinearity
            let p3 = pf.curve.embed_point(pf.curve.mul(p_fp, 3));
            let w_3pr = weil_pairing_shifted(&pf.curve, &ext, p3, r_ext, pf.r, shift_s).unwrap();
            assert_eq!(w_3pr, ext.pow_u128(w_pr, 3));

            // Self-pairing annihilation for every F_p-rational endomorphism
            for endo in &pf.endos {
                let psi_p = pf.curve.embed_point(endo.eval_fp(&pf.curve, p_fp));
                let t_self =
                    reduced_tate_shifted(&pf.curve, &ext, p_ext, psi_p, pf.r, shift_s).unwrap();
                let w_self =
                    weil_pairing_shifted(&pf.curve, &ext, p_ext, psi_p, pf.r, shift_s).unwrap();
                assert!(t_self.is_one(pf.k));
                assert!(w_self.is_one(pf.k));
            }
        }
    }

    #[test]
    fn test_velu_cm8_endomorphism_algebra() {
        let mut rng = SplitMix64::new(888);
        let mut used = HashSet::new();
        let pf = construct_velu_cm8_curve(14, &mut used, &mut rng);
        let velu = pf
            .endos
            .iter()
            .copied()
            .find(|e| matches!(e, Endo::VeluCm8(_, _)))
            .unwrap();
        let p_fp = sample_subgroup_gen_fp(&pf.curve, pf.n, pf.r, &mut rng);
        let q_fp = pf.curve.mul(p_fp, 5);
        // Group homomorphism: psi(P + Q) == psi(P) + psi(Q)
        let lhs = velu.eval_fp(&pf.curve, pf.curve.add(p_fp, q_fp));
        let rhs = pf
            .curve
            .add(velu.eval_fp(&pf.curve, p_fp), velu.eval_fp(&pf.curve, q_fp));
        assert_eq!(lhs, rhs);
        // Characteristic equation: psi^2(P) == [-2]P
        let psi2 = velu.eval_fp(&pf.curve, velu.eval_fp(&pf.curve, p_fp));
        assert_eq!(psi2, pf.curve.neg(pf.curve.mul(p_fp, 2)));
        assert_ne!(sqrt_mod(pf.curve.p - 2, pf.curve.p), None);
    }

    #[test]
    fn test_fp_miller_plan_matches_ext_miller_and_pollard_rho() {
        let mut rng = SplitMix64::new(999);
        let (curve, n, g) = sample_prime_order_curve(14, &mut rng, true);
        let plan = FpMillerPlan::build(&curve, g, 7);
        let ext = ExtField::new(curve.p, 2);
        let g_ext = curve.embed_point(g);
        let q = curve.mul(g, 19);
        let v_fp = plan.eval(q).unwrap();
        let v_ext = crate::pairing::miller_eval_ext(&curve, &ext, g_ext, 7, curve.embed_point(q))
            .unwrap();
        assert_eq!(FpExt::from_fp(v_fp, curve.p), v_ext);

        // Verify Pollard rho W=16 solves target
        let k_true = 1234 % n;
        let tgt = curve.mul(g, k_true);
        let res = pollard_rho_w16(&curve, n, g, tgt, 16, &mut rng);
        assert_eq!(res.k, k_true);
        assert_eq!(curve.mul(g, res.k), tgt);
        assert_ne!(g, Point::Inf);
    }
}
