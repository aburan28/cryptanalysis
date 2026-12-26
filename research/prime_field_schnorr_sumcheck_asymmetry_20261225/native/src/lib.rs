#![forbid(unsafe_code)]

pub mod ec;
pub mod lll;
pub mod panel1;
pub mod panel2;
pub mod panel3;
pub mod panel4;
pub mod prng;
pub mod stats;

#[cfg(test)]
mod tests {
    use crate::ec::{add_mod, inv_mod, is_prime_u64, mul_mod, Curve, OpCounter};
    use crate::lll::{solve_biased_schnorr_hnp, HnpSignature};
    use crate::panel1::{schnorr_extract_from_pair, schnorr_prove, schnorr_verify};
    use crate::panel2::run_panel2;
    use crate::panel4::{
        bulletproof_fold_4_rounds, solve_bulletproof_folded_rho_on_folded,
        solve_pollard_rho_w16_neg, solve_schnorr_sim_collision_rho,
    };
    use crate::prng::SplitMix64;
    use crate::stats::{mutual_info_bc, roc_auc};

    #[test]
    fn test_schnorr_prove_verify_and_rewind_extract() {
        let mut rng = SplitMix64::new(42);
        let curve = Curve::generate_prime_order("t14".to_string(), 14, &mut rng);
        assert!(is_prime_u64(curve.p));
        assert!(is_prime_u64(curve.n));
        let k = rng.gen_nonzero(curve.n);
        let q = curve.scalar_mul(k, curve.g);
        let r = rng.gen_nonzero(curve.n);
        let c1 = rng.gen_nonzero(curve.n);
        let c2 = add_mod(c1, 7, curve.n).max(1);
        let mut ops = OpCounter::default();
        let (r1, _, s1) = schnorr_prove(&curve, k, r, c1, &mut ops);
        let (r2, _, s2) = schnorr_prove(&curve, k, r, c2, &mut ops);
        assert_eq!(r1, r2);
        assert!(schnorr_verify(&curve, q, r1, c1, s1, &mut ops));
        assert!(schnorr_verify(&curve, q, r2, c2, s2, &mut ops));
        let k_rec = schnorr_extract_from_pair(curve.n, c1, s1, c2, s2).unwrap();
        assert_eq!(k_rec, k);
        assert_eq!(curve.scalar_mul(k_rec, curve.g), q);
    }

    #[test]
    fn test_biased_nonce_hnp_lll_22bit() {
        let mut rng = SplitMix64::new(1337);
        let curve = Curve::generate_prime_order("hnp22".to_string(), 22, &mut rng);
        let k = rng.gen_nonzero(curve.n);
        let q = curve.scalar_mul(k, curve.g);
        let b_bound = curve.n >> 6;
        let mut sigs = Vec::new();
        for _ in 0..10 {
            let r = rng.gen_range(b_bound);
            let c = rng.gen_nonzero(curve.n);
            let r_pt = curve.scalar_mul(r, curve.g);
            let s = add_mod(r, mul_mod(c, k, curve.n), curve.n);
            sigs.push(HnpSignature { r_point: r_pt, c, s });
        }
        let res = solve_biased_schnorr_hnp(&curve, q, &sigs, 6, 0.99, 20_000);
        assert!(!res.hit_swap_cap);
        assert_eq!(res.recovered_k, Some(k));
    }

    #[test]
    fn test_panel2_ipa_and_sumcheck_exact() {
        let mut rng = SplitMix64::new(777);
        let curves: Vec<Curve> = (0..8)
            .map(|i| Curve::generate_prime_order(format!("c{i}"), 13, &mut rng))
            .collect();
        let mut r1 = SplitMix64::new(101);
        let mut r2 = SplitMix64::new(102);
        let mut r3 = SplitMix64::new(103);
        let rep = run_panel2(&curves, &mut r1, &mut r2, &mut r3);
        assert_eq!(rep.ipa_total_accepted, rep.ipa_total_instances);
        assert_eq!(rep.ipa_rewind_recovered, rep.ipa_rewind_total);
        assert_eq!(rep.sumcheck_honest_accepted, rep.sumcheck_honest_total);
        assert_eq!(rep.sumcheck_cheating_accepted, 0);
    }

    #[test]
    fn test_cold_rho_variants_exact_recovery() {
        let mut rng = SplitMix64::new(999);
        let curve = Curve::generate_prime_order("rho14".to_string(), 14, &mut rng);
        let k = rng.gen_nonzero(curve.n);
        let q = curve.scalar_mul(k, curve.g);

        let r1 = solve_pollard_rho_w16_neg(&curve, q, 12345);
        assert_eq!(r1.recovered_k, k);
        assert_eq!(curve.scalar_mul(r1.recovered_k, curve.g), q);

        let r2 = solve_schnorr_sim_collision_rho(&curve, q, 12345);
        assert_eq!(r2.recovered_k, k);
        assert_eq!(curve.scalar_mul(r2.recovered_k, curve.g), q);

        let (qf, alpha, beta, _fops) = bulletproof_fold_4_rounds(&curve, q, &mut rng);
        let inv_beta = inv_mod(beta, curve.n).unwrap();
        let _ = inv_beta;
        let r3 = solve_bulletproof_folded_rho_on_folded(&curve, q, qf, alpha, beta, 12345);
        assert_eq!(r3.recovered_k, k);
        assert_eq!(curve.scalar_mul(r3.recovered_k, curve.g), q);
    }

    #[test]
    fn test_stats_auc_and_mi() {
        let pos = vec![0.9, 0.8, 0.7, 0.6];
        let neg = vec![0.1, 0.2, 0.3, 0.4];
        assert!((roc_auc(&pos, &neg) - 1.0).abs() < 1e-12);

        let xs: Vec<usize> = (0..1024).map(|i| i % 16).collect();
        let ys: Vec<usize> = (0..1024).map(|i| i % 16).collect();
        assert!(mutual_info_bc(&xs, &ys, 16) > 3.9);
    }
}
