#![forbid(unsafe_code)]

pub mod field_ec;
pub mod macaulay;
pub mod msolve_runner;
pub mod semaev_poly;

#[cfg(test)]
mod tests {
    use crate::field_ec::{
        exhaust_decomposable_abscissae, sample_factor_base, sample_sat_target, sample_unsat_target,
        Curve, Rng,
    };
    use crate::macaulay::{
        profile_affine_pc_refutation_degree, profile_homogeneous_first_fall,
        profile_quotient_xl_degree, theoretical_bfs_and_macaulay,
    };
    use crate::msolve_runner::{locate_msolve_binary, run_msolve_f4, MsolveVerdict};
    use crate::semaev_poly::{
        build_mb_multivariate, build_mb_univariate, build_planted_rr_quadratics,
        build_semi_regular_random_ctrl, build_symmetric_fb_equations, build_unsym_semaev_poly,
        elem_sym_values, reduce_mod_mb_box, SymDecomposer,
    };

    #[test]
    fn test_curves_and_j_invariants_all_six_primes() {
        let specs = [
            (4093u64, 3570u64),
            (6133, 1814),
            (8209, 7098),
            (12289, 7084),
            (16417, 2407),
            (28657, 20531),
        ];
        for (p, j_ord) in specs {
            let c_ord = Curve::new(p, 1, 2, "ord", j_ord);
            let c_j0 = Curve::new(p, 0, 7, "j0", 0);
            let c_j1728 = Curve::new(p, 5, 0, "j1728", 1728);
            assert!(c_ord.enumerate_canonical_abscissa_points().len() > 1500);
            assert!(c_j0.enumerate_canonical_abscissa_points().len() > 1500);
            assert!(c_j1728.enumerate_canonical_abscissa_points().len() > 1500);
        }
    }

    #[test]
    fn test_semaev_s3_s4_s5_and_symmetrization_identities() {
        let p = 4093u64;
        let curve = Curve::new(p, 1, 2, "ord", 3570);
        let pool = curve.enumerate_canonical_abscissa_points();
        let mut rng = Rng::from_seed_and_domain(0x5E4A_E720_2612_2201, 0x1234, 1);
        let fb = sample_factor_base(&pool, 6, &mut rng);
        let fb_x: Vec<u64> = fb.iter().map(|pt| pt.0).collect();
        let mb_uni = build_mb_univariate(&fb_x, p);

        for m in [2usize, 3, 4] {
            let (r_sat, q_pts) = sample_sat_target(&curve, &fb, m, &mut rng);
            let xs: Vec<u64> = q_pts.iter().map(|pt| pt.0).collect();
            let es = elem_sym_values(&xs, p);

            let s_unsym = build_unsym_semaev_poly(m, curve.a, curve.b, r_sat.0, p);
            assert_eq!(s_unsym.total_deg(), m * (1 << (m - 1)));
            assert_eq!(s_unsym.max_ind_deg(), 1 << (m - 1));
            assert_eq!(s_unsym.eval(&xs, p), 0, "S_{{m+1}} must vanish on SAT curve sum");

            let decomp = SymDecomposer::new(m, (1 << (m - 1)).max(6), p);
            let sym_m = decomp.decompose(&s_unsym);
            assert_eq!(sym_m.total_deg(), 1 << (m - 1));
            assert_eq!(sym_m.eval(&es, p), 0, "Sym_m must vanish at e(xs)");

            // Verify polynomial identity S_{m+1}(y_1..y_m) == Sym_m(e(y_1..y_m)) on random points!
            for _ in 0..8 {
                let rand_x: Vec<u64> = (0..m).map(|_| rng.nonzero_fp(p)).collect();
                let rand_e = elem_sym_values(&rand_x, p);
                assert_eq!(s_unsym.eval(&rand_x, p), sym_m.eval(&rand_e, p));
            }

            let mbs: Vec<_> = (0..m)
                .map(|vi| build_mb_multivariate(&mb_uni, m, vi))
                .collect();
            let ebs = build_symmetric_fb_equations(&mbs, &decomp, p);
            for eb in &ebs {
                assert_eq!(eb.total_deg(), 6);
                assert_eq!(eb.eval(&es, p), 0, "E_B^(k) must vanish on factor-base multiset");
            }
        }
    }

    #[test]
    fn test_macaulay_profiler_and_msolve_on_semiregular_and_planted_syzygy() {
        let p = 4093u64;
        let curve = Curve::new(p, 1, 2, "ord", 3570);
        let pool = curve.enumerate_canonical_abscissa_points();
        let mut rng = Rng::from_seed_and_domain(0x5E4A_E720_2612_2201, 0xABCD, 7);
        let m = 3usize;
        let d = 5usize;
        let fb = sample_factor_base(&pool, d, &mut rng);
        let fb_x: Vec<u64> = fb.iter().map(|pt| pt.0).collect();
        let decomp_set = exhaust_decomposable_abscissae(&curve, &fb, m);
        let (r_sat, q_sat) = sample_sat_target(&curve, &fb, m, &mut rng);
        let (r_unsat, q_unsat_ref) = sample_unsat_target(&curve, &pool, &decomp_set, m, &mut rng);

        let mb_uni = build_mb_univariate(&fb_x, p);
        let mbs: Vec<_> = (0..m)
            .map(|vi| build_mb_multivariate(&mb_uni, m, vi))
            .collect();
        let decomp = SymDecomposer::new(m, 5, p);
        let ebs = build_symmetric_fb_equations(&mbs, &decomp, p);

        let s_unsym_unsat = build_unsym_semaev_poly(m, curve.a, curve.b, r_unsat.0, p);
        let s_red_unsat = reduce_mod_mb_box(&s_unsym_unsat, m, &mb_uni, p);
        let sym_unsat = decomp.decompose(&s_unsym_unsat);

        let mut sym_sys_unsat = vec![sym_unsat];
        sym_sys_unsat.extend(ebs.clone());

        let sr_ctrl = build_semi_regular_random_ctrl(m, 4, d, &mut rng, p);

        let (_, d_sr_solv, _) = theoretical_bfs_and_macaulay(m, 4, d);
        assert_eq!(d_sr_solv, 9);

        let prof_sym = profile_homogeneous_first_fall(&sym_sys_unsat, m, 14, p);
        let prof_sr = profile_homogeneous_first_fall(&sr_ctrl, m, 14, p);
        assert_eq!(prof_sym.d_ff, 9);
        assert_eq!(prof_sr.d_ff, 9);

        // Quotient XL check on unsym_semaev
        let (d_xl, dim_q) = profile_quotient_xl_degree(&s_red_unsat, m, &mb_uni, true, p);
        assert_eq!(dim_q, 125);
        assert!(d_xl >= 13);

        // Affine PC refutation degree on m=2, d=3
        let sr_m2 = build_semi_regular_random_ctrl(2, 2, 3, &mut rng, p);
        let pc_m2 = profile_affine_pc_refutation_degree(&sr_m2, 2, 10, 500, p);
        assert!(pc_m2.is_some());

        // Planted syzygy check on SAT and UNSAT
        let s_unsym_sat = build_unsym_semaev_poly(m, curve.a, curve.b, r_sat.0, p);
        let sym_sat = decomp.decompose(&s_unsym_sat);
        let (q1_sat, q2_sat) = build_planted_rr_quadratics(&curve, &q_sat, m);
        let mut planted_sat = vec![sym_sat];
        planted_sat.extend(ebs.clone());
        planted_sat.push(q1_sat);
        planted_sat.push(q2_sat);
        let prof_planted = profile_homogeneous_first_fall(&planted_sat, m, 14, p);
        assert_eq!(prof_planted.d_ff, 3, "planted RR quadratics must trigger d_FF = 3 << 9");

        let msolve_bin = locate_msolve_binary();
        let ms_sym_unsat = run_msolve_f4(&msolve_bin, &sym_sys_unsat, m, p, 10_000);
        assert_eq!(ms_sym_unsat.verdict, MsolveVerdict::Unsat);
        assert_eq!(ms_sym_unsat.d_solv, 9);

        let ms_planted_sat = run_msolve_f4(&msolve_bin, &planted_sat, m, p, 10_000);
        assert_eq!(ms_planted_sat.verdict, MsolveVerdict::Sat);
        assert!(ms_planted_sat.d_solv < ms_sym_unsat.d_solv);

        let (q1_u, q2_u) = build_planted_rr_quadratics(&curve, &q_unsat_ref, m);
        let mut planted_unsat = sym_sys_unsat;
        planted_unsat.push(q1_u);
        planted_unsat.push(q2_u);
        let ms_planted_unsat = run_msolve_f4(&msolve_bin, &planted_unsat, m, p, 10_000);
        assert_eq!(ms_planted_unsat.verdict, MsolveVerdict::Unsat);
        assert!(ms_planted_unsat.d_solv < ms_sym_unsat.d_solv);
    }
}
