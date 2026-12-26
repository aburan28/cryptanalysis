#![forbid(unsafe_code)]
//! Wave 85B (`PRIME-RANDOM-SELF-REDUCIBILITY-WORST-AVG-POCKET-WALL-20261225`):
//! Zero-dependency prime-field `E(F_p)` Random Self-Reducibility (`RSR`) amplification
//! and cold weak-pocket obstruction crate.

pub mod ec;
pub mod fp;
pub mod panels;
pub mod solvers;
pub mod stats;

#[cfg(test)]
mod tests {
    use crate::ec::{generate_composite_order_curve, generate_prime_order_curve, Point};
    use crate::fp::{gcd, mod_add, mod_inv, mod_mul, mod_sub, FieldCounter, SplitMix64};
    use crate::solvers::{
        pollard_rho_w16_neg, rsr_fast_planted_pocket_solve, rsr_fresh_planted_pocket_solve,
        rsr_short_interval_kangaroo, rsr_small_x_pocket_then_rho,
    };
    use crate::stats::{ks_uniform_test, mi_miller_madow_bits, roc_auc};

    #[test]
    fn test_ec_group_law_and_jacobian_parity() {
        let mut rng = SplitMix64::new(1234567);
        let curve = generate_prime_order_curve(14, &mut rng);
        assert!(curve.is_on_curve(curve.generator));
        assert_eq!(curve.mul_verify(curve.generator, curve.order), Point::Inf);
        let k = rng.gen_inclusive(2, curve.order - 2);
        let q = curve.mul_verify(curve.generator, k);
        assert!(curve.is_on_curve(q));
        let mut c = FieldCounter::default();
        for _ in 0..20 {
            let a = rng.gen_inclusive(1, curve.order - 1);
            let b = rng.gen_range(curve.order);
            let p_shamir = curve.shamir_affine(q, a, b, &mut c);
            let kp = mod_add(mod_mul(a, k, curve.order), b, curve.order);
            let p_direct = curve.mul_verify(curve.generator, kp);
            assert_eq!(p_shamir, p_direct);
            let a_inv = mod_inv(a, curve.order).unwrap();
            let k_rec = mod_mul(mod_sub(kp, b, curve.order), a_inv, curve.order);
            assert_eq!(k_rec, k);
        }
    }

    #[test]
    fn test_rsr_planted_solvers_recover_worst_case_keys() {
        let mut rng = SplitMix64::new(7654321);
        let curve = generate_prime_order_curve(14, &mut rng);
        let k = rng.gen_inclusive(curve.order / 2, curve.order - 2);
        let q = curve.mul_verify(curve.generator, k);
        let w_pocket = curve.order / 8;
        assert!(k >= w_pocket);
        let r1 = rsr_fresh_planted_pocket_solve(&curve, q, k, w_pocket, &mut rng, 512);
        assert!(r1.verified && r1.k_rec == k && !r1.censored);
        let r2 = rsr_fast_planted_pocket_solve(&curve, q, k, w_pocket, &mut rng, 512);
        assert!(r2.verified && r2.k_rec == k && !r2.censored);
    }

    #[test]
    fn test_pollard_rho_neg_and_small_x_and_kangaroo() {
        let mut rng = SplitMix64::new(99887766);
        let curve = generate_prime_order_curve(13, &mut rng);
        let k = rng.gen_inclusive(curve.order / 2, curve.order - 2);
        let q = curve.mul_verify(curve.generator, k);

        let r_rho = pollard_rho_w16_neg(&curve, q, 42);
        assert!(r_rho.verified && r_rho.k_rec == k && !r_rho.censored);
        assert!(r_rho.peak_bytes < 2048);

        let r_sx = rsr_small_x_pocket_then_rho(&curve, q, 8, 43);
        assert!(r_sx.verified && r_sx.k_rec == k && !r_sx.censored);
        assert!(r_sx.prefilter_fmul_eq > 0);

        let r_k1 = rsr_short_interval_kangaroo(&curve, q, 1, 44);
        assert!(r_k1.verified && r_k1.k_rec == k && !r_k1.censored);

        let r_k8 = rsr_short_interval_kangaroo(&curve, q, 8, 45);
        assert!(r_k8.verified && r_k8.k_rec == k && !r_k8.censored);
    }

    #[test]
    fn test_composite_subgroup_obstruction() {
        let mut rng = SplitMix64::new(55443322);
        let (curve, q_full, t_tors, r) = generate_composite_order_curve(12, 7, &mut rng);
        assert_eq!(curve.order, 7 * r);
        assert_eq!(curve.mul_verify(t_tors, 7), Point::Inf);
        for _ in 0..50 {
            let mut a = rng.gen_inclusive(1, curve.order - 1);
            while gcd(a, curve.order) != 1 {
                a = rng.gen_inclusive(1, curve.order - 1);
            }
            let aq = curve.mul_verify(q_full, a);
            assert_ne!(curve.mul_verify(aq, 7), Point::Inf);
            let at = curve.mul_verify(t_tors, a);
            assert_eq!(curve.mul_verify(at, 7), Point::Inf);
        }
    }

    #[test]
    fn test_stats_auc_mi_ks_sanity() {
        // Perfect separation -> AUC = 1.0, MI = 1.0 bit.
        let scores = [0.1, 0.2, 0.3, 0.8, 0.9, 1.0];
        let labels = [false, false, false, true, true, true];
        assert!((roc_auc(&scores, &labels) - 1.0).abs() < 1e-12);
        let xs = [0, 0, 0, 1, 1, 1];
        let ys = [0, 0, 0, 1, 1, 1];
        let (mi_raw, _) = mi_miller_madow_bits(&xs, 2, &ys, 2);
        assert!((mi_raw - 1.0).abs() < 1e-12);
        // Uniform grid -> KS p-value near 1.0.
        let grid: Vec<f64> = (0..1000).map(|i| (i as f64 + 0.5) / 1000.0).collect();
        let (d, _, p) = ks_uniform_test(&grid);
        assert!(d < 0.002 && p > 0.99);
    }
}
