#![forbid(unsafe_code)]

pub mod curves_and_torsion;
pub mod fields;
pub mod gluing_extensions;
pub mod solvers_generic;

#[cfg(test)]
mod tests {
    use crate::curves_and_torsion::{
        audit_prime_field_torsion_and_prym, classify_gl2_f3, find_first_prime_order_trace3_fp,
        GuardError, SwCurve,
    };
    use crate::fields::{FieldCtx, Fp, Fq2, Fq3, OpMetrics};
    use crate::gluing_extensions::{
        run_stratum1_fp_cell, run_stratum2_fq2_cell, run_stratum3_fq3_cells,
        verify_classic_icm23_kuhn_cover,
    };
    use crate::solvers_generic::{
        cantor_add_full, cantor_probe_deg2, solve_kuhn_deg3_coset_ic, solve_native_s3_ic,
        solve_pollard_rho, CantorDiv, Poly7,
    };

    #[test]
    fn negative_guards_reject_j0_j1728_singular_anomalous_and_subfield_j() {
        let fp = Fp::new(1021);
        assert_eq!(
            SwCurve::new_certified(fp, 0, 2, 1021, 1021, (1, 1), false).unwrap_err(),
            GuardError::ExcludedJZero
        );
        assert_eq!(
            SwCurve::new_certified(fp, 5, 0, 1019, 1019, (1, 1), false).unwrap_err(),
            GuardError::ExcludedJ1728
        );
        assert_eq!(
            SwCurve::new_certified(fp, fp.from_i64(-3), 2, 1019, 1019, (1, 0), false).unwrap_err(),
            GuardError::SingularDiscriminant
        );
        assert_eq!(
            SwCurve::new_certified(fp, fp.from_i64(-3), 7, 1021, 1021, (1, 1), false).unwrap_err(),
            GuardError::Anomalous
        );
        let f2 = Fq2::new(31);
        assert_eq!(
            SwCurve::new_certified(f2, [31 - 3, 0], [5, 0], 907, 907, ([1, 0], [1, 0]), false)
                .unwrap_err(),
            GuardError::SubfieldDefinedJ
        );
    }

    #[test]
    fn gl2_f3_census_and_prym_odd_order_exclusion_match_lean_theorems() {
        let census = classify_gl2_f3();
        assert_eq!(census.gl2_total, 48);
        assert_eq!(census.trace_zero_total, 18);
        assert_eq!(census.trace_zero_with_det2_anticommutant, 18);
        assert_eq!(census.trace_nonzero_with_det2_anticommutant, 0);
        assert_eq!(census.quad_conj_q_mod3_eq1_roots, 12);
        assert_eq!(census.quad_conj_q_mod3_eq2_roots, 0);

        for p in [251u64, 509, 1021, 2039, 271, 523, 2029] {
            let row = audit_prime_field_torsion_and_prym(p);
            assert_eq!(row.rational_2torsion_prym_odd_order_matches, 0);
            if p % 3 == 2 {
                assert_eq!(
                    row.prime_order_trace3_curves, 0,
                    "p == 2 mod 3 with 3 | t_E forces 3 | #E(F_p)"
                );
            } else {
                assert!(row.prime_order_trace3_curves > 0);
            }
        }
        assert!(verify_classic_icm23_kuhn_cover(271));
    }

    #[test]
    fn fused_cantor_probe_matches_full_cantor_across_fp_fq2_fq3() {
        fn check_field<F: FieldCtx>(ctx: F) {
            let mut m = OpMetrics::default();
            let a = ctx.from_i64(-3);
            let b = ctx.from_u64(5);
            let f0 = ctx.neg(ctx.mul(ctx.from_u64(324), ctx.mul(a, b, &mut m), &mut m), &mut m);
            let f1 = ctx.mul(ctx.from_u64(108), ctx.sqr(a, &mut m), &mut m);
            let f2 = ctx.neg(ctx.mul(ctx.from_u64(27), b, &mut m), &mut m);
            let f3 = ctx.mul(ctx.from_u64(21), a, &mut m);
            let f5 = Poly7::from_slice(&ctx, &[f0, f1, f2, f3, ctx.zero(), ctx.one()]);

            let mut pts = Vec::new();
            for idx in 1..ctx.card() {
                let u = ctx.index_to_elem(idx);
                let rhs = f5.eval(&ctx, u, &mut m);
                if ctx.is_square_non_zero(rhs, &mut m) {
                    let v = ctx.sqrt(rhs, &mut m).unwrap();
                    pts.push(CantorDiv {
                        u: Poly7::from_slice(&ctx, &[ctx.neg(u, &mut m), ctx.one()]),
                        v: Poly7::from_slice(&ctx, &[v]),
                    });
                    if pts.len() == 8 {
                        break;
                    }
                }
            }
            let mut acc = cantor_add_full(&ctx, &pts[0], &pts[1], &f5, &mut m);
            for k in 2..pts.len() {
                let rhs_d = cantor_add_full(&ctx, &pts[k], &pts[(k + 1) % pts.len()], &f5, &mut m);
                let full = cantor_add_full(&ctx, &acc, &rhs_d, &f5, &mut m);
                let fast = cantor_probe_deg2(&ctx, &acc, &rhs_d, &f5, &mut m);
                if full.u.len == 3 {
                    let (u1_f, u0_f, w_p, is_neg) = fast.expect("must return deg-2 u_new");
                    assert_eq!(u1_f, full.u.c[1]);
                    assert_eq!(u0_f, full.u.c[0]);
                    // Verify v evaluation modulo u_new
                    if is_neg {
                        let w_poly = Poly7::from_slice(&ctx, &w_p);
                        let neg_w = crate::solvers_generic::p_neg(&ctx, &w_poly, &mut m);
                        let (_, rem) = crate::solvers_generic::p_divmod(&ctx, &neg_w, &full.u, &mut m);
                        assert_eq!(rem, full.v);
                    }
                } else {
                    assert!(fast.is_none());
                }
                acc = full;
            }
        }
        check_field(Fp::new(271));
        check_field(Fq2::new(31));
        check_field(Fq3::new(11));
    }

    #[test]
    fn planted_positive_controls_and_aa_replicates_across_all_three_strata() {
        let root_seed = 2026122103u64;
        // Planted positive control (x_planted = 43) on F_271
        let c1 = find_first_prime_order_trace3_fp(271);
        let mut m = OpMetrics::default();
        let x_planted = (42 % (c1.n - 1)) + 1;
        let q_planted = c1.ec_mul(x_planted, Some(c1.gen), &mut m).unwrap();
        assert_eq!(
            solve_kuhn_deg3_coset_ic(&c1, q_planted, None, "planted_kuhn").recovered_scalar,
            x_planted
        );
        assert_eq!(
            solve_native_s3_ic(&c1, q_planted, None, "planted_s3").recovered_scalar,
            x_planted
        );
        assert_eq!(
            solve_pollard_rho(&c1, q_planted, 99, "planted_rho").recovered_scalar,
            x_planted
        );

        // Stratum 1 A/A check at p = 271
        let s1_r0 = run_stratum1_fp_cell(271, 0, root_seed);
        let s1_r1 = run_stratum1_fp_cell(271, 1, root_seed);
        assert!(s1_r0.kuhn_deg3.ops.fpm() > s1_r0.pollard_rho.ops.fpm());
        assert!(s1_r1.kuhn_deg3.ops.fpm() > s1_r1.native_s3.ops.fpm());

        // Stratum 2 small check at q = 31
        let s2_r0 = run_stratum2_fq2_cell(31, 0, root_seed);
        assert!(!s2_r0.c1_is_square && !s2_r0.delta1_is_square);
        assert!(s2_r0.kuhn_deg3_fq2.ops.fpm() > s2_r0.native_s3_fq2.ops.fpm());

        // Stratum 3 small check at q = 11
        let (s3a, s3b) = run_stratum3_fq3_cells(11, &[0], root_seed);
        assert_eq!(s3a[0].ciani_escapes_found, 0);
        assert!(s3b[0].kuhn_deg3_fq3.ops.fpm() > s3b[0].velu_routed_ciani_222.ops.fpm());
    }
}
