//! Batched Multi-Target Selective-Linear Weighted Syzygy Straight-Line DAG (`BMT-SL-WSLP`)
//! and Unified Chart-Boundary-Stripped `m in {3, 4, 5}` (`S_4`, `S_5`, `S_6`)
//! Pure Index Calculus Suite for Strictly Ordinary Non-Special Prime-Field Curves (`j != 0, 1728`).

pub mod bmt_wslp;
pub mod bmt_wslp_exec;
pub mod cold_batch_pure_ic;
pub mod f4_and_resultant;
pub mod fp_curve;
pub mod ppw_gbm;
pub mod rr_pade_unified;

#[cfg(test)]
mod tests {
    use std::collections::BTreeMap;

    use crate::bmt_wslp::{bmt_wslp_solve_batch, compile_bmt_wslp};
    use crate::cold_batch_pure_ic::{solve_cold_pure_ic_m345, PureIcBackend};
    use crate::f4_and_resultant::{rr_pade_s4_resultant_m3_solve, ug_f4_solve};
    use crate::fp_curve::{sqrt_mod_p_det, VerifiedOrdinaryCurveFp};
    use crate::ppw_gbm::ppw_gbm_solve;
    use crate::rr_pade_unified::{
        binomial_bezout_dim, build_rr_pade_unified_system, build_small_x_principal_base,
    };

    #[test]
    fn guardrails_reject_special_and_verify_60bit_hasse_ordinary_curve() {
        // Reject j = 0, j = 1728, singular, and Tate-isogenous curves:
        assert!(VerifiedOrdinaryCurveFp::new(1031, 0, 7).is_err());
        assert!(VerifiedOrdinaryCurveFp::new(1031, 5, 0).is_err());
        assert!(VerifiedOrdinaryCurveFp::new(1031, 1028, 2).is_err());

        let mut found_tate_reject = false;
        for b in 1..727 {
            if let Err(msg) = VerifiedOrdinaryCurveFp::new(727, 1, b) {
                if msg.contains("Tate") || msg.contains("isogenous") {
                    found_tate_reject = true;
                    break;
                }
            }
        }
        assert!(found_tate_reject);

        // Verify 60-bit strictly ordinary prime-order curve via O(log n) Hasse-uniqueness gate (Theorem 12):
        let c60 = VerifiedOrdinaryCurveFp::from_hasse_verified_order(
            576_460_752_303_424_831,
            3,
            26,
            576_460_752_280_335_551,
            (2, 26_032_013_860_719_085),
        )
        .expect("60-bit ordinary curve must pass Hasse O(log n) gate");
        assert_eq!(c60.j_invariant, 74_600_803_239_266_753);
        assert_eq!(c60.trace, 23_089_281);

        // Tampered order must be rejected by `[n]G == O` check:
        assert!(VerifiedOrdinaryCurveFp::from_hasse_verified_order(
            576_460_752_303_424_831,
            3,
            26,
            576_460_752_280_335_553,
            (2, 26_032_013_860_719_085),
        )
        .is_err());
    }

    #[test]
    fn unified_m345_boundary_stripping_and_binomial_bezout_laws() {
        let curve = VerifiedOrdinaryCurveFp::new(65521, 3, 53).expect("E/F_65521");
        for b_size in [6usize, 8, 10, 12, 14, 16] {
            let base = build_small_x_principal_base(&curve, b_size);
            let b32 = b_size as u32;

            // m = 3: stripped weights `(B - 3, B - 1, B - 3)` and `C(B - 2, 2)`
            let pt3 = curve
                .add(
                    curve.add(Some(base.points[0]), Some(base.points[1])),
                    Some(base.points[2]),
                )
                .unwrap();
            let sys3 = build_rr_pade_unified_system(&curve, &base, pt3, 3);
            assert_eq!(sys3.weighted_degrees_asc, vec![b32 - 3, b32 - 1, b32 - 3]);
            assert_eq!(
                binomial_bezout_dim(b_size, 3),
                ((b_size - 2) * (b_size - 3)) / 2
            );

            // m = 4: stripped weights `(B - 3, B, B - 2, B - 4)` and `C(B - 2, 3)`
            let pt4 = curve.add(Some(pt3), Some(base.points[3])).unwrap();
            let sys4 = build_rr_pade_unified_system(&curve, &base, pt4, 4);
            assert_eq!(
                sys4.weighted_degrees_asc,
                vec![b32 - 3, b32, b32 - 2, b32 - 4]
            );

            // m = 5 (B >= 8): stripped weights `(B - 3, B + 1, B - 1, B - 3, B - 5)`
            if b_size >= 8 {
                let pt5 = curve.add(Some(pt4), Some(base.points[4])).unwrap();
                let sys5 = build_rr_pade_unified_system(&curve, &base, pt5, 5);
                assert_eq!(
                    sys5.weighted_degrees_asc,
                    vec![b32 - 3, b32 + 1, b32 - 1, b32 - 3, b32 - 5]
                );
            }
        }
    }

    #[test]
    fn m3_four_solver_and_m4_multi_witness_collision_parity() {
        // 1. 4-solver parity on m = 3 (`RR-Padé-S4-Res`, `UG-F4`, `PPW-GBM-3`, `BMT-SL-WSLP-3`):
        let c1 = VerifiedOrdinaryCurveFp::new(7681, 1, 6).expect("E/F_7681");
        let base3 = build_small_x_principal_base(&c1, 10);
        let wslp3 = compile_bmt_wslp(&c1, &base3, 10, 3);

        let mut targets3 = Vec::new();
        for s in 1..=12u64 {
            if let Some(pt) = c1.scalar_mul(Some(base3.points[0]), 50 + s * 13) {
                if pt.1 != 0 && !base3.index_by_x.contains_key(&pt.0) {
                    targets3.push(pt);
                }
            }
        }
        for i0 in 0..4 {
            let pt = c1
                .add(
                    c1.add(Some(base3.points[i0]), Some(base3.points[i0 + 1])),
                    Some(base3.points[i0 + 2]),
                )
                .unwrap();
            targets3.push(pt);
        }
        let systems3: Vec<_> = targets3
            .iter()
            .map(|&pt| build_rr_pade_unified_system(&c1, &base3, pt, 3))
            .collect();
        let bmt_rep3 = bmt_wslp_solve_batch(&c1, &base3, &wslp3, &systems3);
        for (idx, sys) in systems3.iter().enumerate() {
            let o_res = rr_pade_s4_resultant_m3_solve(&c1, &base3, sys);
            let o_ug = ug_f4_solve(&c1, &base3, sys);
            let o_ppw = ppw_gbm_solve(&c1, &base3, sys);
            assert_eq!(o_res.fb_witness_tuples, o_ppw.fb_witness_tuples);
            assert_eq!(o_ug.fb_witness_tuples, o_ppw.fb_witness_tuples);
            assert_eq!(
                bmt_rep3.witness_tuples_per_target[idx],
                o_ppw.fb_witness_tuples
            );
        }

        // 2. Exhaustive C(12, 4) = 495 multi-witness collision parity on E/F_1031 for `BMT-SL-WSLP`:
        let c1031 = VerifiedOrdinaryCurveFp::new(1031, 1, 17).expect("E/F_1031");
        let base4 = build_small_x_principal_base(&c1031, 12);
        let wslp4 = compile_bmt_wslp(&c1031, &base4, 12, 4);

        let mut by_sum: BTreeMap<(u64, u64), Vec<Vec<usize>>> = BTreeMap::new();
        for i0 in 0..12 {
            for i1 in (i0 + 1)..12 {
                for i2 in (i1 + 1)..12 {
                    for i3 in (i2 + 1)..12 {
                        let mut acc = None;
                        for k in [i0, i1, i2, i3] {
                            acc = c1031.add(acc, Some(base4.points[k]));
                        }
                        if let Some(pt) = acc {
                            if pt.1 != 0 && !base4.index_by_x.contains_key(&pt.0) {
                                by_sum.entry(pt).or_default().push(vec![i0, i1, i2, i3]);
                            }
                        }
                    }
                }
            }
        }
        let multi_targets: Vec<((u64, u64), Vec<Vec<usize>>)> = by_sum
            .into_iter()
            .filter(|(_, v)| v.len() >= 2)
            .take(8)
            .collect();
        assert!(
            !multi_targets.is_empty(),
            "must test s >= 2 multi-witness collisions"
        );

        let sys_multi: Vec<_> = multi_targets
            .iter()
            .map(|(pt, _)| build_rr_pade_unified_system(&c1031, &base4, *pt, 4))
            .collect();
        let rep_multi = bmt_wslp_solve_batch(&c1031, &base4, &wslp4, &sys_multi);
        for (idx, (_, expected_tuples)) in multi_targets.iter().enumerate() {
            assert_eq!(&rep_multi.witness_tuples_per_target[idx], expected_tuples);
        }
    }

    #[test]
    fn sixty_bit_ordinary_curve_batch_amortization_and_montgomery_savings() {
        let c60 = VerifiedOrdinaryCurveFp::from_hasse_verified_order(
            576_460_752_303_424_831,
            3,
            26,
            576_460_752_280_335_551,
            (2, 26_032_013_860_719_085),
        )
        .unwrap();

        for (arity_m, b_size) in [(3usize, 12usize), (4, 12), (5, 10)] {
            let base = build_small_x_principal_base(&c60, b_size);
            let wslp = compile_bmt_wslp(&c60, &base, b_size, arity_m);
            let mut targets = Vec::with_capacity(32);
            for k in 1..=28u64 {
                let pt = c60
                    .scalar_mul(Some((2, 26_032_013_860_719_085)), 1000 + k * 97)
                    .unwrap();
                targets.push(pt);
            }
            for s in 0..4 {
                let mut acc = None;
                for d in 0..arity_m {
                    acc = c60.add(acc, Some(base.points[s + d]));
                }
                targets.push(acc.unwrap());
            }
            let systems: Vec<_> = targets
                .iter()
                .map(|&pt| build_rr_pade_unified_system(&c60, &base, pt, arity_m))
                .collect();
            let rep = bmt_wslp_solve_batch(&c60, &base, &wslp, &systems);
            let mut ppw_fermat = 0u64;
            for (idx, sys) in systems.iter().enumerate() {
                let o = ppw_gbm_solve(&c60, &base, sys);
                ppw_fermat += o.op_counts.fermat_total(c60.p);
                assert_eq!(rep.witness_tuples_per_target[idx], o.fb_witness_tuples);
            }
            assert_eq!(
                rep.fallback_count, 0,
                "60-bit prime must have 0 rank-drop fallbacks"
            );
            assert!(
                rep.batch_op_counts.fermat_total(c60.p) < ppw_fermat,
                "BMT-SL-WSLP must beat PPW-GBM on 60-bit Fermat ops at m={arity_m}"
            );
        }
    }

    #[test]
    fn cold_end_to_end_m3_m4_m5_pure_ic_ecdlp_solves_verify_xg_eq_q() {
        let c1031 = VerifiedOrdinaryCurveFp::new(1031, 1, 17).unwrap();
        let gx = (1..1031u64)
            .find(|&x| sqrt_mod_p_det(c1031.eval_rhs(x), 1031).is_some_and(|y| y != 0))
            .unwrap();
        let g = (gx, sqrt_mod_p_det(c1031.eval_rhs(gx), 1031).unwrap());

        for (arity_m, b_size, secret_x, seed) in [
            (3usize, 10usize, 613u64, 101u64),
            (4, 10, 719, 202),
            (5, 10, 883, 303),
        ] {
            let q = c1031.scalar_mul(Some(g), secret_x).unwrap();
            let r_ppw = solve_cold_pure_ic_m345(
                &c1031,
                g,
                q,
                b_size,
                arity_m,
                PureIcBackend::PpwGbm,
                16,
                seed,
            )
            .expect("PPW-GBM cold solve");
            let r_bmt = solve_cold_pure_ic_m345(
                &c1031,
                g,
                q,
                b_size,
                arity_m,
                PureIcBackend::BmtSlWslp,
                16,
                seed,
            )
            .expect("BMT-SL-WSLP cold solve");
            assert!(r_ppw.verified_xg_eq_q && r_ppw.recovered_x == secret_x);
            assert!(r_bmt.verified_xg_eq_q && r_bmt.recovered_x == secret_x);
        }
    }
}
