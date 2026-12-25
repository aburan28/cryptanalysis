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

    use crate::bmt_wslp::{
        bmt_wslp_solve_batch, compile_bmt_wslp, try_compile_bmt_wslp_with_probes,
        ProbeCompileFailure, SlSlpOp,
    };
    use crate::cold_batch_pure_ic::{solve_cold_pure_ic_m345, PureIcBackend};
    use crate::f4_and_resultant::{mono_divides, rr_pade_s4_resultant_m3_solve, ug_f4_solve};
    use crate::fp_curve::{sqrt_mod_p_det, VerifiedOrdinaryCurveFp};
    use crate::ppw_gbm::{ppw_gbm_core, ppw_gbm_solve};
    use crate::rr_pade_unified::{
        build_rr_pade_unified_system, build_small_x_principal_base,
        stripped_complete_intersection_quotient_dim,
    };

    #[test]
    fn guardrails_reject_special_and_verify_60bit_hasse_ordinary_curve() {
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
    fn unified_m345_boundary_stripping_and_m3_m4_quotient_dimensions() {
        let curve = VerifiedOrdinaryCurveFp::new(65521, 3, 53).expect("E/F_65521");
        for b_size in [6usize, 8, 10, 12, 14, 16] {
            let base = build_small_x_principal_base(&curve, b_size);
            let b32 = b_size as u32;

            // m = 3: stripped `(2, 1)`-weights `(B - 3, B - 1, B - 3)` and exact 2-equation
            // `<R_0_tilde, R_2>` affine quotient dimension `((B - 2) * (B - 4)) / 2 = 4, 12, 24, 40, 60, 84`!
            let pt3 = curve
                .add(
                    curve.add(Some(base.points[0]), Some(base.points[1])),
                    Some(base.points[2]),
                )
                .unwrap();
            let sys3 = build_rr_pade_unified_system(&curve, &base, pt3, 3);
            assert_eq!(sys3.weighted_degrees_asc, vec![b32 - 3, b32 - 1, b32 - 3]);
            let expected_m3_qdim = ((b_size - 2) * (b_size - 4)) / 2;
            assert_eq!(
                stripped_complete_intersection_quotient_dim(b_size, 3),
                expected_m3_qdim
            );

            // Compute actual 2-equation Gröbner basis of `<R_0_tilde, R_2>` and count standard monomials!
            let two_eq = [
                sys3.remainders_asc[0].clone(),
                sys3.remainders_asc[2].clone(),
            ];
            let (inc, _, _, _, gb2) = ppw_gbm_core(&two_eq, &[2, 1], 2, curve.p);
            assert!(!inc, "2-equation complete intersection must be consistent");
            let mut std_monos = 0usize;
            for e0 in 0..=(b_size as u8) {
                for e1 in 0..=(2 * b_size as u8) {
                    let m = [e0, e1, 0, 0];
                    if !gb2.iter().any(|g| mono_divides(g.lm(), m)) {
                        std_monos += 1;
                    }
                }
            }
            assert_eq!(
                std_monos, expected_m3_qdim,
                "m=3 <R_0_tilde, R_2> staircase size must equal (B-2)(B-4)/2 at B={b_size}"
            );

            // m = 4: stripped `(3, 2, 1)`-weights `(B - 3, B, B - 2, B - 4)` and `C(B - 2, 3)`
            let pt4 = curve.add(Some(pt3), Some(base.points[3])).unwrap();
            let sys4 = build_rr_pade_unified_system(&curve, &base, pt4, 4);
            assert_eq!(
                sys4.weighted_degrees_asc,
                vec![b32 - 3, b32, b32 - 2, b32 - 4]
            );
            assert_eq!(
                stripped_complete_intersection_quotient_dim(b_size, 4),
                ((b_size - 2) * (b_size - 3) * (b_size - 4)) / 6
            );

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
    fn compiler_rejects_bad_probes_without_panic_and_covers_all_active_shifts() {
        let curve = VerifiedOrdinaryCurveFp::new(1031, 1, 17).expect("E/F_1031");
        let base = build_small_x_principal_base(&curve, 10);
        let p0 = curve.scalar_mul(Some(base.points[0]), 91).unwrap();
        let p1 = curve.scalar_mul(Some(base.points[0]), 137).unwrap();
        let sys0 = build_rr_pade_unified_system(&curve, &base, p0, 4);
        let sys1 = build_rr_pade_unified_system(&curve, &base, p1, 4);

        // 1. Duplicate probe points must be rejected cleanly without panic:
        assert_eq!(
            try_compile_bmt_wslp_with_probes(&curve, &sys0, &sys0, false).unwrap_err(),
            ProbeCompileFailure::DuplicateProbes
        );

        // 2. Injecting an accidental leading-coefficient zero on one probe must return
        //    `Err(SingleProbeLeadingZero)` rather than panicking or silently dropping a generator:
        let mut corrupted_sys1 = sys1.clone();
        let (&lead_mono, _) = corrupted_sys1.remainders_asc[0].iter().next_back().unwrap();
        corrupted_sys1.remainders_asc[0].remove(&lead_mono);
        let err = try_compile_bmt_wslp_with_probes(&curve, &sys0, &corrupted_sys1, false);
        assert!(
            matches!(
                err,
                Err(ProbeCompileFailure::SingleProbeLeadingZero)
                    | Err(ProbeCompileFailure::EmptyInputEquation)
            ),
            "single-probe leading cancellation must trigger re-probing error, got {err:?}"
        );

        // 3. `compile_bmt_wslp` succeeds and every alive op's expected_lm_col & shift_id is valid;
        //    moreover `always_fallback = true` produces 100% identical witness tuples via fallback!
        let mut wslp = compile_bmt_wslp(&curve, &base, 10, 4);
        assert!(!wslp.always_fallback);
        for op in &wslp.ops {
            match op {
                SlSlpOp::LoadInput {
                    expected_lm_col, ..
                } => assert!(*expected_lm_col < wslp.cols.len()),
                SlSlpOp::ShiftGenerator {
                    shift_id,
                    expected_lm_col,
                    ..
                } => {
                    assert!(*shift_id < wslp.shift_maps.len());
                    assert!(*expected_lm_col < wslp.cols.len());
                }
                SlSlpOp::SpolyGenerator {
                    shift_i_id,
                    shift_j_id,
                    expected_lm_col,
                    ..
                } => {
                    assert!(*shift_i_id < wslp.shift_maps.len());
                    assert!(*shift_j_id < wslp.shift_maps.len());
                    assert!(*expected_lm_col < wslp.cols.len());
                }
            }
        }
        let sat_pt = curve
            .add(
                curve.add(Some(base.points[0]), Some(base.points[1])),
                curve.add(Some(base.points[2]), Some(base.points[3])),
            )
            .unwrap();
        let batch = vec![sys0, build_rr_pade_unified_system(&curve, &base, sat_pt, 4)];
        let rep_fast = bmt_wslp_solve_batch(&curve, &base, &wslp, &batch);
        wslp.always_fallback = true;
        let rep_fb = bmt_wslp_solve_batch(&curve, &base, &wslp, &batch);
        assert_eq!(
            rep_fast.witness_tuples_per_target,
            rep_fb.witness_tuples_per_target
        );
        assert_eq!(rep_fb.fallback_count, 2);
    }

    #[test]
    fn m3_four_solver_and_m4_multi_witness_collision_parity() {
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
        // Include a tangent-repeated witness `2*P_0 + P_1` to exercise duplicate/boundary lifting:
        let tangent_pt = c1
            .add(
                c1.add(Some(base3.points[0]), Some(base3.points[0])),
                Some(base3.points[1]),
            )
            .unwrap();
        if tangent_pt.1 != 0 && !base3.index_by_x.contains_key(&tangent_pt.0) {
            targets3.push(tangent_pt);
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
        assert!(!multi_targets.is_empty());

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
            assert_eq!(rep.fallback_count, 0);
            assert!(rep.batch_op_counts.fermat_total(c60.p) < ppw_fermat);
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
            assert_eq!(r_ppw.ordered_stream_fnv64, r_bmt.ordered_stream_fnv64);
        }
    }
}
