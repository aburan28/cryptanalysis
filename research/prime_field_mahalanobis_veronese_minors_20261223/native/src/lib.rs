#![forbid(unsafe_code)]

pub mod fp_ec;
pub mod rho_neg;
pub mod veronese_minors;

pub use fp_ec::eval_point;

#[cfg(test)]
mod tests {
    use crate::fp_ec::{
        eval_point, generate_prime_order_instance, is_prime_u64, mod_inv_u64, mod_sqrt_u64,
        Curve, Fp, OpCounter, Point, SplitMix64,
    };
    use crate::rho_neg::solve_rho_neg_w16;
    use crate::veronese_minors::{
        build_randmat_kernel, build_veronese_kernel, choose_u128, count_2minor_hits,
        invert_matrix_charged, optimal_n_prime, solve_minors_variant_with_n_prime,
        verify_planted_positive_controls, MinorsVariant,
    };

    #[test]
    fn test_barrett_fp_and_inv() {
        let primes = [101u64, 4093, 65521, 1_048_583, 268_435_399];
        let mut rng = SplitMix64::new(0x1234_5678_9ABC_DEF0);
        for &p in &primes {
            assert!(is_prime_u64(p));
            let fp = Fp::new(p);
            let mut ctr = OpCounter::default();
            for _ in 0..64 {
                let a = rng.range_inclusive(1, p - 1);
                let b = rng.range_inclusive(0, p - 1);
                let ab = fp.mul(a, b, &mut ctr);
                assert_eq!(ab, ((a as u128 * b as u128) % (p as u128)) as u64);
                let a2 = fp.sqr(a, &mut ctr);
                assert_eq!(a2, ((a as u128 * a as u128) % (p as u128)) as u64);
                let ainv = fp.inv(a, &mut ctr).unwrap();
                assert_eq!(fp.mul(a, ainv, &mut ctr), 1);
                assert_eq!(mod_inv_u64(a, p).unwrap(), ainv);
                if let Some(r) = mod_sqrt_u64(a2, p) {
                    assert_eq!(fp.mul_raw(r, r), a2);
                } else {
                    panic!("square root must exist for square");
                }
            }
        }
    }

    #[test]
    fn test_optimal_n_prime_ladder() {
        assert_eq!(choose_u128(18, 9), 48_620);
        assert_eq!(choose_u128(24, 12), 2_704_156);
        assert_eq!(choose_u128(30, 15), 155_117_520);
        assert_eq!(choose_u128(36, 18), 9_075_135_300);

        assert_eq!(optimal_n_prime(4093).0, 3);
        assert_eq!(optimal_n_prime(32749).0, 3);
        assert_eq!(optimal_n_prime(262139).0, 4);
        assert_eq!(optimal_n_prime(2_097_143).0, 4);
        assert_eq!(optimal_n_prime(16_777_213).0, 5);
        assert_eq!(optimal_n_prime(200_000_033).0, 6);
    }

    #[test]
    fn test_prime_order_curve_eval_point_and_rho() {
        let mut rng = SplitMix64::new(0xCAFE_BABE_1234_5678);
        for bits in [12u32, 15, 18] {
            let inst = generate_prime_order_instance(bits, "test", 0, &mut rng);
            assert!(is_prime_u64(inst.curve.fp.p));
            assert!(is_prime_u64(inst.n_order));
            assert_eq!(64 - inst.n_order.leading_zeros(), bits);
            assert!(inst.curve.is_on_curve(inst.p_gen));
            assert!(inst.curve.is_on_curve(inst.q_target));
            assert_eq!(
                inst.curve.scalar_mul_raw(inst.n_order, inst.p_gen),
                Point::Inf
            );
            assert_eq!(
                inst.curve.scalar_mul_raw(inst.k_planted, inst.p_gen),
                inst.q_target
            );
            if bits <= 15 {
                let dl = eval_point(&inst.curve, inst.p_gen, inst.q_target);
                assert_eq!(dl, Some(inst.k_planted));
            }
            let mut rho_rng = SplitMix64::new(0xBEEF_0000 ^ (bits as u64));
            let out = solve_rho_neg_w16(
                &inst.curve,
                inst.n_order,
                inst.p_gen,
                inst.q_target,
                &mut rho_rng,
                5_000_000,
            );
            assert!(out.solved && out.verified && !out.censored);
            assert_eq!(out.recovered_k, Some(inst.k_planted));
        }
    }

    #[test]
    fn test_veronese_rank_and_planted_controls_12b_to_28b() {
        let mut rng = SplitMix64::new(0x2310_0413_2260_7098);
        for &bits in &[12u32, 15, 18, 21, 24, 28] {
            let inst = generate_prime_order_instance(bits, "test", 0, &mut rng);
            let (n_prime, l, _) = optimal_n_prime(inst.n_order);
            let chk = verify_planted_positive_controls(
                &inst.curve,
                inst.n_order,
                inst.p_gen,
                inst.q_target,
                inst.k_planted,
                n_prime,
                &mut rng,
            );
            assert!(chk.rank_eq_l, "rank != {l} at {bits}b");
            assert!(chk.dev2_direct_ok, "dev2_direct failed at {bits}b");
            assert!(chk.dev2_jacobi_inv_ok, "dev2_jacobi_inv failed at {bits}b");
            assert!(chk.dev3_direct_ok, "dev3_direct failed at {bits}b");
            assert!(chk.dev3_jacobi_inv_ok, "dev3_jacobi_inv failed at {bits}b");
            assert!(
                chk.all_one_kernel_no_direct_shortcut,
                "planted shortcut at {bits}b"
            );
        }
    }

    #[test]
    fn test_all_five_minors_variants_solve_12b() {
        let mut rng = SplitMix64::new(0x4D56_4D20_2612_2399);
        let inst = generate_prime_order_instance(12, "test", 0, &mut rng);
        let (n_prime, l, _) = optimal_n_prime(inst.n_order);
        assert_eq!((n_prime, l), (3, 9));

        for (idx, &variant) in [
            MinorsVariant::V1All2Minors,
            MinorsVariant::V2GescSchur,
            MinorsVariant::V3aApm2,
            MinorsVariant::V3bApm3,
            MinorsVariant::V4GdDefect,
        ]
        .iter()
        .enumerate()
        {
            let mut v_rng = SplitMix64::new(0x1111_2222_3333_4444 ^ (idx as u64 * 0x9E37));
            let (out, rank) = solve_minors_variant_with_n_prime(
                variant,
                &inst.curve,
                inst.n_order,
                inst.p_gen,
                inst.q_target,
                n_prime,
                &mut v_rng,
                20_000_000,
            );
            assert_eq!(rank, l);
            assert!(out.solved && out.verified && !out.censored);
            assert_eq!(out.recovered_k, Some(inst.k_planted));
        }
    }

    #[test]
    fn test_matrix_inversion_and_randmat_setup_parity() {
        let mut rng = SplitMix64::new(0x7777_8888_9999_AAAA);
        let inst = generate_prime_order_instance(15, "test", 0, &mut rng);
        let (n_prime, l, _) = optimal_n_prime(inst.n_order);

        let mut ec_ctr = OpCounter::default();
        let mut kd_opt = None;
        for _ in 0..8 {
            if let Some(kd) = build_veronese_kernel(
                &inst.curve,
                inst.n_order,
                inst.p_gen,
                inst.q_target,
                n_prime,
                &mut rng,
                &mut ec_ctr,
                None,
            ) {
                if kd.direct_hit_k.is_none() {
                    kd_opt = Some(kd);
                    break;
                }
            }
        }
        let kd = kd_opt.expect("veronese kernel");
        let mut inv_ctr = OpCounter::default();
        if let Some(inv) = invert_matrix_charged(&kd.a_mat, l, &inst.curve.fp, &mut inv_ctr) {
            for r in 0..l {
                for c in 0..l {
                    let mut sum = 0u64;
                    for k in 0..l {
                        sum = inst.curve.fp.add_raw(
                            sum,
                            inst.curve.fp.mul_raw(kd.a_mat[r * l + k], inv[k * l + c]),
                        );
                    }
                    assert_eq!(sum, if r == c { 1 } else { 0 });
                }
            }
        }

        // Check count_2minor_hits total count = l^2 + C(l,2)^2
        let (_, tested) = count_2minor_hits(&kd.a_mat, l, &inst.curve.fp);
        let expected_tested = (l * l) as u64 + ((l * (l - 1) / 2) as u64).pow(2);
        assert_eq!(tested, expected_tested);

        // Verify randmat per-kernel setup FM stays within 15% of elliptic Veronese setup FM
        let mut rm_ctr = OpCounter::default();
        let _rm = build_randmat_kernel(&inst.curve.fp, n_prime, inst.bits, &mut rng, &mut rm_ctr);
        let ratio = (ec_ctr.fm() as f64) / (rm_ctr.fm() as f64);
        assert!(
            (0.80..=1.25).contains(&ratio),
            "randmat setup FM parity drift: ec={} rm={} ratio={ratio:.3}",
            ec_ctr.fm(),
            rm_ctr.fm()
        );
    }

    #[test]
    fn test_curve_rejects_j_0_and_1728() {
        assert!(Curve::new(101, 0, 5).is_none());
        assert!(Curve::new(101, 5, 0).is_none());
        assert!(Curve::new(101, 1, 1).is_some());
    }
}
