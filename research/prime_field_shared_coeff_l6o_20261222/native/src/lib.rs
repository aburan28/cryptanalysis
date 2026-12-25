#![forbid(unsafe_code)]

pub mod field_ec;
pub mod msolve_f4;
pub mod poly_circuits;
pub mod solvers;

#[cfg(test)]
mod tests {
    use crate::field_ec::{aux_f4_curve, fp_pow, primary_curves, CosetBase, OpCounts, Pt, Rng};
    use crate::msolve_f4::{
        expand_graeffe_system, expand_quotient_system, run_msolve_system, symbolic_u_coeffs,
        MsolveStatus,
    };
    use crate::poly_circuits::{
        eval_graeffe_cauchy, eval_graeffe_sym, eval_per_root_pkm, eval_quotient_mod_u,
        plant_noncoprime_twist_spoof, plant_section_params, SectionEval,
    };
    use crate::solvers::{
        solve_cyclefree_pollard_rho, solve_engineered_mitm_k3_dlp, solve_engineered_mitm_l6o_dlp,
        solve_l6o_shared_dlp, solve_msolve_f4_e2e_dlp, SharedDlpMode,
    };

    #[test]
    fn verify_all_curves_and_coset_bases() {
        let mut ops = OpCounts::default();
        for c in primary_curves() {
            assert!(c.p > 32768);
            assert_eq!((c.p - 1) % (1u64 << c.v2_p_minus_1), 0);
            assert!(c.on_curve(c.g));
            assert!(c.scalar_mul(c.r, c.g, &mut ops).inf);
            for t in [3u32, 4, 5] {
                let cb = CosetBase::build(&c, t, &mut ops);
                assert_eq!(cb.all_x.len(), 1usize << t);
                assert!(
                    cb.fb_pts.len() >= 5,
                    "curve {} t={} had only {} fb_pts",
                    c.id,
                    t,
                    cb.fb_pts.len()
                );
                assert!(!cb.twist_x.is_empty());
                for &x in &cb.all_x {
                    assert_eq!(fp_pow(x, 1u64 << t, c.p, &mut ops), cb.c0);
                }
            }
        }
    }

    #[test]
    fn verify_chart_correspondence_repeated_and_spoof_all_k() {
        let c = &primary_curves()[0];
        let mut ops = OpCounts::default();
        let mut rng = Rng::new(0xCAFE_1234);
        let base = CosetBase::build(c, 4, &mut ops);

        for k in 2..=5 {
            // 1. Squarefree planted relation: all 4 circuits accept, 0 Abel violations
            let q_sqfr: Vec<Pt> = base.fb_pts.iter().take(k).copied().collect();
            let mut sum_q = Pt::INF;
            for &qp in &q_sqfr {
                sum_q = c.add(sum_q, qp, &mut ops);
            }
            let r_pt = c.neg(sum_q);
            assert!(!r_pt.inf);
            let s = plant_section_params(c, r_pt, &q_sqfr, &mut ops).expect("plant sqfr");
            let sec = SectionEval::build(c, r_pt, k, &s, &mut ops);
            let rts = eval_per_root_pkm(&sec, 4, base.c0, c.p, &mut rng, &mut ops)
                .expect("per_root_pkm accepts sqfr");
            assert!(eval_quotient_mod_u(&sec, 4, base.c0, c.p, &mut ops));
            assert_eq!(eval_graeffe_cauchy(&sec, 4, base.c0, c.p, &mut ops), (true, true));
            assert!(eval_graeffe_sym(&sec, 4, base.c0, c.p, &mut ops));
            sec.recover_and_verify_abel(c, r_pt, &rts, &mut ops)
                .expect("0 Abel violations on sqfr");

            // 2. Repeated-root planted relation (`Q_1 = Q_2`): per_root_pkm & graeffe accept, quotient_mod_u rejects!
            let mut q_rep = Vec::with_capacity(k);
            q_rep.push(base.fb_pts[0]);
            q_rep.push(base.fb_pts[0]);
            for idx in 1..(k - 1) {
                q_rep.push(base.fb_pts[idx]);
            }
            let mut sum_rep = Pt::INF;
            for &qp in &q_rep {
                sum_rep = c.add(sum_rep, qp, &mut ops);
            }
            let r_rep = c.neg(sum_rep);
            assert!(!r_rep.inf);
            let s_rep = plant_section_params(c, r_rep, &q_rep, &mut ops).expect("plant repeated");
            let sec_rep = SectionEval::build(c, r_rep, k, &s_rep, &mut ops);
            let rts_rep = eval_per_root_pkm(&sec_rep, 4, base.c0, c.p, &mut rng, &mut ops)
                .expect("per_root_pkm accepts repeated");
            assert!(
                !eval_quotient_mod_u(&sec_rep, 4, base.c0, c.p, &mut ops),
                "quotient_mod_u must reject repeated root at k={}",
                k
            );
            assert_eq!(
                eval_graeffe_cauchy(&sec_rep, 4, base.c0, c.p, &mut ops),
                (true, true)
            );
            assert!(eval_graeffe_sym(&sec_rep, 4, base.c0, c.p, &mut ops));
            sec_rep
                .recover_and_verify_abel(c, r_rep, &rts_rep, &mut ops)
                .expect("0 Abel violations on repeated");

            // 3. Symbolic U_s(X) matches numeric SectionEval::build identically
            let sym_u = symbolic_u_coeffs(c, r_pt, k);
            for (deg, poly) in sym_u.iter().enumerate().take(k + 1) {
                assert_eq!(poly.eval(&s, c.p), sec.u_coeffs[deg]);
            }
            let g_sys = expand_graeffe_system(c, r_pt, k, 4, base.c0);
            let q_sys = expand_quotient_system(c, r_pt, k, 4, base.c0);
            for eq in &g_sys {
                assert_eq!(eq.eval(&s, c.p), 0);
            }
            for eq in &q_sys {
                assert_eq!(eq.eval(&s, c.p), 0);
            }

            // 4. Non-coprime twist spoof (`k >= 3`): raw unguarded Graeffe accepts, guarded rejects!
            if k >= 3 {
                let twist_xi = base.twist_x[0];
                let (r_sp, s_sp) =
                    plant_noncoprime_twist_spoof(c, k, twist_xi, &base.fb_pts, &mut ops)
                        .expect("plant spoof");
                let sec_sp = SectionEval::build(c, r_sp, k, &s_sp, &mut ops);
                let (raw_g, guarded_g) = eval_graeffe_cauchy(&sec_sp, 4, base.c0, c.p, &mut ops);
                assert!(raw_g, "raw unguarded Graeffe spoofed at k={}", k);
                assert!(!guarded_g, "coprimality guard must reject spoof at k={}", k);
                assert!(!eval_graeffe_sym(&sec_sp, 4, base.c0, c.p, &mut ops));
                assert!(eval_per_root_pkm(&sec_sp, 4, base.c0, c.p, &mut rng, &mut ops).is_none());
            }
        }
    }

    #[test]
    fn verify_msolve_f4_sat_and_unsat() {
        let msolve_bin = "/home/adamburan/.local/bin/msolve";
        let c = &primary_curves()[0];
        let mut ops = OpCounts::default();
        let base = CosetBase::build(c, 2, &mut ops);
        let q_pts = [base.fb_pts[0], base.fb_pts[1], base.fb_pts[2]];
        let r_pt = c.neg(c.add(c.add(q_pts[0], q_pts[1], &mut ops), q_pts[2], &mut ops));
        let s_expected = plant_section_params(c, r_pt, &q_pts, &mut ops).unwrap();

        let eqs = expand_graeffe_system(c, r_pt, 3, 2, base.c0);
        let res = run_msolve_system(msolve_bin, &eqs, 2, c.p, 4000, 999_001);
        assert_eq!(res.status, MsolveStatus::Solved);
        assert!(
            res.ideal_degree >= 1 && res.ideal_degree < 6,
            "zero k! root-permutation symmetry (ideal_degree={} < 3!=6)",
            res.ideal_degree
        );
        assert!(res.fp_solutions.contains(&s_expected));
    }

    #[test]
    fn verify_all_blind_dlp_solvers_recover_exact_scalar() {
        let c = &primary_curves()[0]; // c15_40961
        let mut ops = OpCounts::default();
        let secret_x = 17_423u64;
        let q_target = c.scalar_mul(secret_x, c.g, &mut ops);

        for mode in [
            SharedDlpMode::PerRootPkm,
            SharedDlpMode::QuotientModU,
            SharedDlpMode::GraeffeTower,
        ] {
            let rec = solve_l6o_shared_dlp(c, q_target, 0x1122_3344, mode);
            assert!(rec.verified);
            assert_eq!(rec.recovered_x, secret_x);
            assert_eq!(rec.abel_violations, 0);
        }

        let mitm_rec = solve_engineered_mitm_l6o_dlp(c, q_target, 0x5566_7788);
        assert!(mitm_rec.verified);
        assert_eq!(mitm_rec.recovered_x, secret_x);
        assert_eq!(mitm_rec.abel_violations, 0);

        let rho_rec = solve_cyclefree_pollard_rho(c, q_target, 0x99AA_BBCC);
        assert!(rho_rec.verified);
        assert_eq!(rho_rec.recovered_x, secret_x);

        // Sub-panel 3b F4 E2E on c12_3329
        let aux = aux_f4_curve();
        let secret_aux = 2_119u64;
        let q_aux = aux.scalar_mul(secret_aux, aux.g, &mut ops);
        let f4_rec = solve_msolve_f4_e2e_dlp(&aux, q_aux, 0xDDEE_FF01, "/home/adamburan/.local/bin/msolve", 4000);
        assert!(f4_rec.verified);
        assert_eq!(f4_rec.recovered_x, secret_aux);
        assert_eq!(f4_rec.abel_violations, 0);

        let mitm_k3 = solve_engineered_mitm_k3_dlp(&aux, q_aux, 0xDDEE_FF02);
        assert!(mitm_k3.verified);
        assert_eq!(mitm_k3.recovered_x, secret_aux);
    }
}
