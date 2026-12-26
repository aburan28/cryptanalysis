#![forbid(unsafe_code)]
#![allow(
    clippy::needless_range_loop,
    clippy::type_complexity,
    clippy::too_many_arguments
)]
//! Chained Weierstrass Riemann-Roch Cotangent Precompilation (`WRRCP-FME`), Reverse-Mode
//! Adjoint Monomial Liveness Cone Syzygy Execution (`AMLC-WSLP`), Dual-Orientation `+-R_t`
//! Butterfly, and One-Shot `O_m(B^1)` Scalar Bezoutian Black-Box Audit (`PR #3545`).

pub mod amlc_wslp;
pub mod amlc_wslp_exec;
pub mod bmt_wslp;
pub mod bmt_wslp_exec;
pub mod cayley_dixon;
pub mod cold_pure_ic_e2e;
pub mod f4_and_resultant;
pub mod fp_curve;
pub mod matched_rho_ref;
pub mod ppw_gbm;
pub mod rr_pade_unified;
pub mod scalar_bezoutian;
pub mod subproduct_tree;
pub mod wrrcp_cotangent;

#[cfg(test)]
mod tests {
    use crate::amlc_wslp::{compile_wrrcp_amlc, wrrcp_amlc_solve_targets, WrrcpEvalMode};
    use crate::bmt_wslp::{bmt_wslp_solve_batch, compile_bmt_wslp};
    use crate::cayley_dixon::cayley_dixon_m4_solve;
    use crate::cold_pure_ic_e2e::{solve_cold_pure_ic_m345, PureIcBackend};
    use crate::fp_curve::{sqrt_mod_p_det, uni_divrem, uni_eval, VerifiedOrdinaryCurveFp};
    use crate::matched_rho_ref::solve_matched_pollard_rho_w16;
    use crate::ppw_gbm::ppw_gbm_solve;
    use crate::rr_pade_unified::{build_rr_pade_unified_system, build_small_x_principal_base};
    use crate::scalar_bezoutian::{
        build_scalar_bezoutian_matrix, eval_dense_bezoutian_bilinear,
        eval_unexpanded_bezoutian_batch_subproduct, eval_unexpanded_bezoutian_blackbox,
        run_lowrank_bezoutian_positive_control, solve_one_shot_scalar_bezoutian,
    };
    use crate::subproduct_tree::PolyProductTree;
    use crate::wrrcp_cotangent::compile_wrrcp_cotangent;

    #[test]
    fn guardrails_reject_special_curves_and_admit_m31_and_60bit_online() {
        // Reject j = 0 (`y^2 = x^3 + 7` over F_103) and j = 1728 (`y^2 = x^3 + 5x` over F_101)
        assert!(VerifiedOrdinaryCurveFp::new(103, 0, 7).is_err());
        assert!(VerifiedOrdinaryCurveFp::new(101, 5, 0).is_err());

        // Admit M31 (`p = 2^31 - 1 = 2147483647`) and 60-bit strictly ordinary prime-order curves in O(log n)
        let m31 = VerifiedOrdinaryCurveFp::from_hasse_verified_order(
            2_147_483_647,
            3,
            45,
            2_147_512_823,
            (1, 7),
        )
        .expect("M31 Hasse-verified ordinary curve");
        assert_ne!(m31.j_invariant, 0);
        assert_ne!(m31.j_invariant, 1728);

        let c60 = VerifiedOrdinaryCurveFp::from_hasse_verified_order(
            576_460_752_303_424_831,
            3,
            26,
            576_460_752_280_335_551,
            (2, 26_032_013_860_719_085),
        )
        .expect("60-bit Hasse-verified ordinary curve");
        assert_eq!(c60.j_invariant, 74_600_803_239_266_753);
    }

    #[test]
    fn subproduct_tree_fme_and_simultaneous_remainders_match_direct() {
        let p = 65521u64;
        let poly: Vec<u64> = (0..19).map(|i| (i * 733 + 19) % p).collect();
        let xs: Vec<u64> = (0..64).map(|i| (i * 137 + 5) % p).collect();
        let tree = PolyProductTree::from_points(&xs, p).unwrap();
        let vals = tree.multipoint_eval(&poly, xs.len(), p);
        for (i, &x) in xs.iter().enumerate() {
            assert_eq!(vals[i], uni_eval(&poly, x, p));
        }

        let divs: Vec<Vec<u64>> = (0..25)
            .map(|k| vec![(k * 17 + 3) % p, (k * 29 + 7) % p, (k * 11 + 2) % p, 1u64])
            .collect();
        let dtree = PolyProductTree::from_divisors(&divs, p).unwrap();
        let rems = dtree.simultaneous_remainders(&poly, divs.len(), p);
        for (i, d) in divs.iter().enumerate() {
            assert_eq!(rems[i], uni_divrem(&poly, d, p).1);
        }
    }

    #[test]
    fn wrrcp_weierstrass_reciprocity_and_pole1_gap_hold_across_m345() {
        let curve = VerifiedOrdinaryCurveFp::new(65521, 3, 53).unwrap();
        for &(m, b_size) in &[
            (3usize, 10usize),
            (3, 16),
            (4, 10),
            (4, 14),
            (5, 8),
            (5, 10),
        ] {
            let base = build_small_x_principal_base(&curve, b_size);
            let wrrcp = compile_wrrcp_cotangent(&curve, &base, m);
            assert_eq!(wrrcp.reciprocity_violations, 0);
            assert!(wrrcp.weierstrass_gap_constants >= m);

            // Verify 100% pointwise identity against `build_rr_pade_unified_system` across UNSAT & SAT targets
            let unsat_pt = curve.scalar_mul(Some(base.points[0]), 913).unwrap();
            let mut sat_pt = None;
            for k in 0..m {
                sat_pt = curve.add(sat_pt, Some(base.points[k]));
            }
            for pt in [unsat_pt, sat_pt.unwrap()] {
                let ref_sys = build_rr_pade_unified_system(&curve, &base, pt, m);
                let fast_sys = wrrcp.eval_full_system_at_target(&curve, pt);
                assert_eq!(ref_sys.remainders_asc, fast_sys.remainders_asc);
                assert_eq!(ref_sys.norm_low_coeffs, fast_sys.norm_low_coeffs);
            }
        }
    }

    #[test]
    fn wrrcp_amlc_trimat_fme_and_dual_pm_match_reference_witnesses() {
        let curve = VerifiedOrdinaryCurveFp::new(65521, 3, 53).unwrap();
        for &(m, b_size) in &[(3usize, 12usize), (4, 12), (5, 10)] {
            let base = build_small_x_principal_base(&curve, b_size);
            let amlc = compile_wrrcp_amlc(&curve, &base, b_size, m);
            assert!(!amlc.always_fallback);
            assert!(amlc.inlined_shifts_eliminated > 0);
            assert!(amlc.amlc_live_tail_norm_entries < amlc.raw_tail_norm_entries);

            // Construct mixed batch: 12 UNSAT + 2 `+R` SAT + 2 `-R` (`---..-`) SAT
            let mut targets = Vec::new();
            let mut step = 1u64;
            while targets.len() < 12 {
                if let Some(pt) = curve.scalar_mul(Some(base.points[0]), 700 + step * 37) {
                    if pt.1 != 0 && !base.index_by_x.contains_key(&pt.0) {
                        targets.push(pt);
                    }
                }
                step += 1;
            }
            for s in 0..2 {
                let mut acc = None;
                for d in 0..m {
                    acc = curve.add(acc, Some(base.points[s + d]));
                }
                targets.push(acc.unwrap());
            }
            for s in 2..4 {
                let mut acc = None;
                for d in 0..m {
                    acc = curve.add(acc, Some(base.points[s + d]));
                }
                let pos = acc.unwrap();
                targets.push((pos.0, curve.p - pos.1)); // `-sum P_i`, solved by `-R_t` slot!
            }

            let systems: Vec<_> = targets
                .iter()
                .map(|&pt| build_rr_pade_unified_system(&curve, &base, pt, m))
                .collect();
            let wslp = compile_bmt_wslp(&curve, &base, b_size, m);
            let ref_rep = bmt_wslp_solve_batch(&curve, &base, &wslp, &systems);

            let tri_rep = wrrcp_amlc_solve_targets(
                &curve,
                &base,
                &amlc,
                &targets,
                WrrcpEvalMode::TriangularPowerBasis,
                false,
            );
            let fme_rep = wrrcp_amlc_solve_targets(
                &curve,
                &base,
                &amlc,
                &targets,
                WrrcpEvalMode::SubproductTreeFme,
                false,
            );
            assert_eq!(
                tri_rep.witness_tuples_per_target,
                ref_rep.witness_tuples_per_target
            );
            assert_eq!(
                fme_rep.witness_tuples_per_target,
                ref_rep.witness_tuples_per_target
            );

            // Check Dual `+-R_t` Butterfly captures BOTH `+sum P_i` (even slots) AND `-sum P_i` (odd slots)!
            let dual_rep = wrrcp_amlc_solve_targets(
                &curve,
                &base,
                &amlc,
                &targets,
                WrrcpEvalMode::TriangularPowerBasis,
                true,
            );
            assert_eq!(dual_rep.witness_tuples_per_target.len(), 2 * targets.len());
            assert_eq!(
                dual_rep.witness_tuples_per_target[2 * 12],
                vec![(0..m).collect::<Vec<_>>()]
            );
            assert_eq!(
                dual_rep.witness_tuples_per_target[2 * 14 + 1],
                vec![(2..2 + m).collect::<Vec<_>>()]
            );
        }
    }

    #[test]
    fn scalar_bezoutian_one_shot_and_unexpanded_blackbox_circuit_match_exactly() {
        let curve = VerifiedOrdinaryCurveFp::new(7681, 1, 6).unwrap();
        for &(m, b_size) in &[(3usize, 8usize), (3, 10), (4, 6), (4, 8), (4, 10)] {
            let base = build_small_x_principal_base(&curve, b_size);
            let mut unsat_step = 577u64;
            let unsat_pt = loop {
                if let Some(cand) = curve.scalar_mul(Some(base.points[0]), unsat_step) {
                    if cand.1 != 0 && !base.index_by_x.contains_key(&cand.0) {
                        let csys = build_rr_pade_unified_system(&curve, &base, cand, m);
                        if ppw_gbm_solve(&curve, &base, &csys).inconsistent {
                            break cand;
                        }
                    }
                }
                unsat_step += 19;
            };
            let mut sat_pt = None;
            for k in 0..m {
                sat_pt = curve.add(sat_pt, Some(base.points[k]));
            }

            for (is_sat, pt) in [(false, unsat_pt), (true, sat_pt.unwrap())] {
                let sys = build_rr_pade_unified_system(&curve, &base, pt, m);
                let ref_ppw = ppw_gbm_solve(&curve, &base, &sys);
                let sbez = solve_one_shot_scalar_bezoutian(&curve, &base, &sys);
                assert_eq!(sbez.outcome.fb_witness_tuples, ref_ppw.fb_witness_tuples);
                assert!(!sbez.used_fallback);
                if !is_sat {
                    assert_eq!(sbez.affine_corank, 0);
                } else {
                    assert_eq!(sbez.affine_corank, 1);
                }
                if m == 4 {
                    let cd4 = cayley_dixon_m4_solve(&curve, &base, &sys);
                    assert_eq!(sbez.outcome.fb_witness_tuples, cd4.fb_witness_tuples);
                }

                // Verify unexpanded `O_m(B^1)` black-box circuit & subproduct-tree batch evaluator
                // match dense `v(w)^T B_t u(w_bar)` bit-for-bit across 12 query pairs!
                let bez_mat = build_scalar_bezoutian_matrix(&sys, curve.p);
                let n_vars = m - 1;
                let mut qpairs = Vec::with_capacity(12);
                for q in 0..12u64 {
                    let w: Vec<u64> = (0..n_vars)
                        .map(|ax| ((q * 31 + (ax as u64) * 17 + 5) % (curve.p - 10)) + 2)
                        .collect();
                    let wb: Vec<u64> = (0..n_vars)
                        .map(|ax| ((q * 43 + (ax as u64) * 23 + 109) % (curve.p - 10)) + 2)
                        .collect();
                    if (0..n_vars).all(|ax| w[ax] != wb[ax]) {
                        let expected = eval_dense_bezoutian_bilinear(&bez_mat, &w, &wb, curve.p);
                        let single_bb =
                            eval_unexpanded_bezoutian_blackbox(&curve, &base, pt, m, &w, &wb);
                        assert_eq!(single_bb, expected);
                        qpairs.push((w, wb));
                    }
                }
                let batch_bb =
                    eval_unexpanded_bezoutian_batch_subproduct(&curve, &base, pt, m, &qpairs);
                for (idx, (w, wb)) in qpairs.iter().enumerate() {
                    let expected = eval_dense_bezoutian_bilinear(&bez_mat, w, wb, curve.p);
                    assert_eq!(batch_bb[idx], expected);
                }
            }
        }
    }

    #[test]
    fn lowrank_bezoutian_positive_control_recovers_100_percent_in_quasilinear_b() {
        let p = 65521u64;
        for r in [1usize, 2, 3] {
            let mut ops_b8 = 0u64;
            let mut ops_b256 = 0u64;
            for &b_size in &[8usize, 32, 128, 256] {
                for rep in 0..4u64 {
                    let rec =
                        run_lowrank_bezoutian_positive_control(p, r, b_size, 2026122500 + rep * 97);
                    assert!(rec.exact_match);
                    if b_size == 8 && rep == 0 {
                        ops_b8 = rec.solver_op_counts.unit_inv_total();
                    }
                    if b_size == 256 && rep == 0 {
                        ops_b256 = rec.solver_op_counts.unit_inv_total();
                    }
                }
            }
            // Across a 32x increase in B (`8 -> 256`), `O_r(B^1)` operations grow by `< 45x` (vs `32^2 = 1024x` for B^2!)
            assert!(
                ops_b256 < ops_b8 * 45,
                "expected quasilinear O(B) scaling, got ops_b8={ops_b8}, ops_b256={ops_b256}"
            );
        }
    }

    #[test]
    fn paired_cold_pure_ic_e2e_all_five_arms_and_matched_rho_verify_xg_eq_q() {
        let curve = VerifiedOrdinaryCurveFp::new(2017, 1, 21).unwrap();
        let x0 = (1..curve.p)
            .find(|&x| sqrt_mod_p_det(curve.eval_rhs(x), curve.p).is_some_and(|y| y != 0))
            .unwrap();
        let gen_g = (x0, sqrt_mod_p_det(curve.eval_rhs(x0), curve.p).unwrap());
        let secret_d = 1387u64;
        let target_q = curve.scalar_mul(Some(gen_g), secret_d).unwrap();

        let r_ug = solve_cold_pure_ic_m345(
            &curve,
            gen_g,
            target_q,
            12,
            4,
            PureIcBackend::UnweightedGrevlexF4,
            32,
            522,
        )
        .unwrap();
        let r_ppw = solve_cold_pure_ic_m345(
            &curve,
            gen_g,
            target_q,
            12,
            4,
            PureIcBackend::PpwGbm,
            32,
            522,
        )
        .unwrap();
        let r_bmt = solve_cold_pure_ic_m345(
            &curve,
            gen_g,
            target_q,
            12,
            4,
            PureIcBackend::BmtSlWslp,
            32,
            522,
        )
        .unwrap();
        let r_amlc = solve_cold_pure_ic_m345(
            &curve,
            gen_g,
            target_q,
            12,
            4,
            PureIcBackend::WrrcpAmlcSameWalk,
            32,
            522,
        )
        .unwrap();
        let r_dual = solve_cold_pure_ic_m345(
            &curve,
            gen_g,
            target_q,
            12,
            4,
            PureIcBackend::WrrcpAmlcDualPm,
            32,
            522,
        )
        .unwrap();
        let r_rho = solve_matched_pollard_rho_w16(&curve, gen_g, target_q, 2026122599).unwrap();

        for r in [&r_ug, &r_ppw, &r_bmt, &r_amlc, &r_dual] {
            assert!(r.verified_xg_eq_q && r.recovered_x == secret_d);
        }
        assert!(r_rho.verified_xg_eq_q && r_rho.recovered_x == secret_d);

        // Exact walk-stream parity across all 4 single-orientation arms
        assert_eq!(r_ug.ordered_stream_fnv64, r_ppw.ordered_stream_fnv64);
        assert_eq!(r_ppw.ordered_stream_fnv64, r_bmt.ordered_stream_fnv64);
        assert_eq!(r_bmt.ordered_stream_fnv64, r_amlc.ordered_stream_fnv64);

        // Chained WRRCP-AMLC strictly beats BMT-SL-WSLP, PPW-GBM, and UG-F4 in total cold Fermat ops!
        assert!(r_amlc.total_cold_fermat_ops < r_bmt.total_cold_fermat_ops);
        assert!(r_bmt.total_cold_fermat_ops < r_ppw.total_cold_fermat_ops);
        assert!(r_ppw.total_cold_fermat_ops < r_ug.total_cold_fermat_ops);
        // Dual `+-R_t` butterfly strictly reduces walk points tested!
        assert!(r_dual.walk_points_tested < r_amlc.walk_points_tested);
    }
}
