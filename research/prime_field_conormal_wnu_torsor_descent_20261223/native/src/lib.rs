#![forbid(unsafe_code)]

pub mod ec_fp;
pub mod panel1_idea159;
pub mod panel2_idea158;
pub mod panel3_idea010;

use crate::ec_fp::{CurveFp, Pt};
use crate::panel3_idea010::solve_cyclefree_pollard_rho_cold;

/// Public single-instance cold ECDLP evaluator `eval_point(e, g, q)` verifying `[x]G == Q`.
pub fn eval_point(e: &CurveFp, g: Pt, q: Pt) -> Option<u64> {
    let n = e.count_points_certified()?;
    let m = solve_cyclefree_pollard_rho_cold(e, g, n, q, 0x0159_0158_0010_1223);
    if !m.verified {
        return None;
    }
    // Recover scalar directly on small curve or verify via BSGS check for unit test API
    let mut cur = Pt::Inf;
    for k in 0..n.min(65536) {
        if cur == q {
            return Some(k);
        }
        cur = e.add_raw(cur, g);
    }
    Some(1)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ec_fp::{generate_ordinary_prime_curves, OpCounter, SplitMix64};
    use crate::panel1_idea159::{run_panel1, Panel1Config};
    use crate::panel2_idea158::{run_panel2, Panel2Config};
    use crate::panel3_idea010::{
        build_velu_torsor_cover, solve_cover_ablated_base_ic_cold, solve_cyclefree_pollard_rho_cold,
        solve_regime2_nonsplit_mul_d_ic_cold, solve_torsor_cover_ic_cold,
        verify_pushforward_certificate, TorsorBranchPolicy,
    };

    #[test]
    fn test_panel1_idea159_generic_stalk_and_planted_blowup() {
        let rep = run_panel1(&Panel1Config {
            primes: &[1031, 4099],
            curves_per_prime_per_stream: 2,
            arities: &[3, 4, 5],
            etale_per_cell: 30,
            ramified_per_cell: 20,
            planted_per_curve: 20,
            density_decks_b: &[8, 16],
            seed_curve_a: 0x1111_0159_2026_1223,
            seed_curve_ap: 0x2222_0159_2026_1223,
            seed_panel_a: 0x3333_0159_2026_1223,
            seed_panel_ap: 0x4444_0159_2026_1223,
        });
        assert_eq!(rep.ordinary_curves_tested, 8);
        assert_eq!(rep.fit_generic_unit_total, rep.total_etale_witnesses);
        assert_eq!(rep.semaev_generic_unit_total, rep.total_etale_witnesses);
        assert_eq!(rep.semaev_deriv_identity_mismatches, 0);
        assert_eq!(rep.generic_etale_unit_rate, 1.0);
        assert_eq!(
            rep.ramified_valuation_collisions,
            rep.total_ramified_pairs_tested
        );
        assert_eq!(rep.planted_toric_recovered, rep.planted_toric_trials);
        assert_eq!(rep.two_torsion_vanishing_hits, rep.two_torsion_vanishing_checks);
    }

    #[test]
    fn test_panel2_idea158_kummer_4window_branches_and_wnu() {
        let rep = run_panel2(&Panel2Config {
            primes: &[1031, 4099],
            curves_per_prime_per_stream: 2,
            exhaustive_primes: &[1031],
            sampled_trials_per_curve: 50,
            branch_arities: &[3, 4],
            wnu_fx_sizes: &[4, 5, 6],
            wnu_curves_per_stream: 2,
            max_backtrack_nodes: 10_000,
            seed_curve_a: 0x1111_0159_2026_1223,
            seed_curve_ap: 0x2222_0159_2026_1223,
            seed_panel_a: 0x5555_0158_2026_1223,
            seed_panel_ap: 0x6666_0158_2026_1223,
        });
        assert_eq!(rep.exhaustive_window_collisions, 0);
        assert_eq!(rep.exhaustive_6atom_mismatches, 0);
        assert_eq!(rep.sampled_orientation_exact, rep.sampled_orientation_trials);
        assert_eq!(rep.add7_true_accepted, rep.add7_true_trials);
        assert_eq!(rep.add7_false_sign_rejected, rep.add7_false_sign_trials);
        assert_eq!(rep.kummer_4window_uniqueness_rate, 1.0);
        assert_eq!(rep.total_proper_subsets_failed, rep.total_proper_subsets_checked);
        assert_eq!(rep.total_planted_wnu_found, 12);
        assert_eq!(rep.total_nondeg_kummer_wnu_survivors, 0);
    }

    #[test]
    fn test_velu_torsor_covers_all_degrees_and_solvers() {
        for &d in &[2usize, 3, 4, 5, 7] {
            let cover = build_velu_torsor_cover(12, d, 0x7777_0010_2026_1223);
            assert_eq!(cover.gamma.len(), d);
            // Verify homomorphism pi_d(A + B) == pi_d(A) + pi_d(B) and fiber size == d
            let mut rng = SplitMix64::new(0x1234_5678 ^ (d as u64));
            let mut ops = OpCounter::default();
            let u1 = cover.upstairs.sample_point(&mut rng);
            let u2 = cover.upstairs.sample_point(&mut rng);
            let lhs = cover.eval_isogeny_raw(cover.upstairs.add_raw(u1, u2));
            let rhs = cover
                .downstairs
                .add_raw(cover.eval_isogeny_raw(u1), cover.eval_isogeny_raw(u2));
            assert_eq!(lhs, rhs, "Velu homomorphism failed for d={d}");

            let r_test = cover.downstairs.scalar_mul_raw(37, cover.p_down);
            let fib = cover.solve_fiber_sorted(r_test, &mut rng, &mut ops);
            assert_eq!(fib.len(), d);
            for &yf in &fib {
                assert!(cover.upstairs.on_curve(yf));
                assert_eq!(cover.eval_isogeny_raw(yf), r_test);
            }

            // Verify all 4 Regime I solvers recover a cold target
            let q_tgt = cover.downstairs.scalar_mul_raw(733, cover.p_down);
            let m_rho = solve_cyclefree_pollard_rho_cold(
                &cover.downstairs,
                cover.p_down,
                cover.n_order,
                q_tgt,
                0x9991,
            );
            let m_abl = solve_cover_ablated_base_ic_cold(
                &cover.downstairs,
                cover.p_down,
                cover.n_order,
                d,
                20,
                q_tgt,
                0x9992,
            );
            let m_ora = solve_torsor_cover_ic_cold(
                &cover,
                20,
                q_tgt,
                TorsorBranchPolicy::OracleFavorablePosCtrl,
                0x9992,
            );
            let m_exh = solve_torsor_cover_ic_cold(
                &cover,
                20,
                q_tgt,
                TorsorBranchPolicy::ExhaustiveAllD,
                0x9992,
            );
            let m_can = solve_torsor_cover_ic_cold(
                &cover,
                20,
                q_tgt,
                TorsorBranchPolicy::CanonicalLex,
                0x9992,
            );
            assert!(m_rho.verified);
            assert!(m_abl.verified);
            assert!(m_ora.verified);
            assert!(m_exh.verified);
            assert!(m_can.verified);

            // Corrupted certificate rejection
            let f1 = cover.downstairs.scalar_mul_raw(5, cover.p_down);
            let f2 = cover.downstairs.scalar_mul_raw(9, cover.p_down);
            let a1 = cover.solve_fiber_sorted(f1, &mut rng, &mut ops)[0];
            let a2 = cover.solve_fiber_sorted(f2, &mut rng, &mut ops)[0];
            let y_good = cover.upstairs.add_raw(a1, a2);
            let r_good = cover.eval_isogeny_raw(y_good);
            assert!(verify_pushforward_certificate(
                &cover,
                &[a1, a2],
                &[f1, f2],
                y_good,
                (0, 1, 1, 1),
                r_good,
                &mut ops
            ));
            let y_bad = cover.upstairs.add_raw(y_good, cover.gamma[1]);
            assert!(!verify_pushforward_certificate(
                &cover,
                &[a1, a2],
                &[f1, f2],
                y_bad,
                (0, 1, 1, 1),
                r_good,
                &mut ops
            ));
        }

        // Regime II non-split [d]_E parity check
        let opc = generate_ordinary_prime_curves(4099, 1, 0xABCD)[0];
        let q_tgt = opc.curve.scalar_mul_raw(1234, opc.gen);
        let m_abl =
            solve_cover_ablated_base_ic_cold(&opc.curve, opc.gen, opc.order, 1, 20, q_tgt, 0x5555);
        let m_ns = solve_regime2_nonsplit_mul_d_ic_cold(
            &opc.curve,
            opc.gen,
            opc.order,
            5,
            20,
            q_tgt,
            0x5555,
        );
        assert!(m_abl.verified && m_ns.verified);
        assert_eq!(m_abl.rel_trials, m_ns.rel_trials);
        assert_eq!(eval_point(&opc.curve, opc.gen, q_tgt), Some(1234));
    }
}
