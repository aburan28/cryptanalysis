#![forbid(unsafe_code)]
//! Standalone zero-dependency Rust engine for experiment `PRYM-WITNESS-RELATION-DIVERSITY-20261221`
//! (`LEAD-ICP-prym-witness-relation-diversity`):
//! - Genuine prime-field bielliptic (`2 | #E_2`) & universal `(2,2)`-self-gluing (`#E = r` prime) genus-2 covers `C / F_p`
//! - Four matched arms (`unfolded_naive_prym_witness`, `symmetry_broken_attached_prym`, `native_s3_pure_ic`, `cyclefree_pollard_rho`)
//! - Planted positive rank-full control, projective-vs-polynomial Cantor tests, and A/A replicate diagnostics.

pub mod arms;
pub mod curves;
pub mod field;
pub mod mumford;

use arms::{
    compute_ground_truth_folded_logs, run_cyclefree_pollard_rho, run_native_s3_pure_ic,
    run_planted_positive_rank_control, run_symmetry_broken_attached_prym,
    run_unfolded_naive_prym_witness, AttachedSolverResult, NaiveScalingCheckpoint,
    PlantedPositiveControlResult, PollardRhoResult, UnfoldedNaiveResult,
};
use curves::{build_frozen_cover, AtomFactorBase, CoverFamily};
use field::{OpMetrics, Rng64};

pub const FROZEN_PRIMES: [u64; 4] = [257, 1009, 4099, 16411];
pub const FROZEN_B_SIZES: [usize; 3] = [16, 24, 32];
pub const FROZEN_FAMILIES: [CoverFamily; 2] = [
    CoverFamily::BiellipticCofactorEvenPrym,
    CoverFamily::UniversalSelfGluingPrimeOrder,
];

#[derive(Clone, Copy, Debug)]
pub struct ReplicateSeeds {
    pub rep_id: usize,
    pub target_seed_base: u64,
    pub walk_seed_base: u64,
    pub naive_witness_seed_base: u64,
}

pub const FROZEN_REPLICATES: [ReplicateSeeds; 2] = [
    ReplicateSeeds {
        rep_id: 0,
        target_seed_base: 20261221100,
        walk_seed_base: 20261221200,
        naive_witness_seed_base: 20261221300,
    },
    ReplicateSeeds {
        rep_id: 1,
        target_seed_base: 20261221500,
        walk_seed_base: 20261221600,
        naive_witness_seed_base: 20261221700,
    },
];

#[derive(Clone, Debug)]
pub struct ReplicateDlpRun {
    pub rep_id: usize,
    pub x_secret: u64,
    pub prym_attached: AttachedSolverResult,
    pub native_s3: AttachedSolverResult,
    pub pollard_rho: PollardRhoResult,
}

#[derive(Clone, Debug)]
pub struct CellExperimentRecord {
    pub cell_index: usize,
    pub family: &'static str,
    pub p: u64,
    pub r_e2: u64,
    pub cofactor_e2: u64,
    pub order_e1: u64,
    pub j_e1: u64,
    pub j_e2: u64,
    pub b_atoms: usize,
    pub k_folded: usize,
    pub naive_prym: UnfoldedNaiveResult,
    pub positive_control: PlantedPositiveControlResult,
    pub replicates: Vec<ReplicateDlpRun>,
}

#[derive(Clone, Debug)]
pub struct ScalingTraceRecord {
    pub family: &'static str,
    pub p: u64,
    pub r_e2: u64,
    pub b_atoms: usize,
    pub checkpoints: Vec<NaiveScalingCheckpoint>,
}

#[derive(Clone, Debug)]
pub struct FullStudyReport {
    pub study_id: &'static str,
    pub total_naive_attempts: u64,
    pub total_cubic_pencil_attempts: u64,
    pub total_attached_prym_trials: u64,
    pub total_native_s3_trials: u64,
    pub cells: Vec<CellExperimentRecord>,
    pub scaling_traces: Vec<ScalingTraceRecord>,
    pub all_naive_rank_le_half_b_minus_1: bool,
    pub all_naive_parity_zero: bool,
    pub all_naive_identifiable_zero: bool,
    pub all_positive_controls_passed: bool,
    pub blind_prym_recoveries: usize,
    pub blind_s3_recoveries: usize,
    pub blind_rho_recoveries: usize,
    pub total_blind_instances: usize,
    pub total_rho_two_cycles: u64,
    pub prym_sum_charged_per_indep_rep0: f64,
    pub prym_sum_charged_per_indep_rep1: f64,
    pub s3_sum_charged_per_indep_rep0: f64,
    pub s3_sum_charged_per_indep_rep1: f64,
    pub aa_prym_rel_drift: f64,
    pub aa_s3_rel_drift: f64,
    pub rungs_p_ge_1009_where_prym_beats_s3_or_rho: usize,
    pub falsifier_fired: bool,
}

/// Executes a single deterministic cell `cell_idx in 0..24` (`2` families x `4` primes x `3` `|B|`).
pub fn execute_single_cell(cell_idx: usize, naive_attempts: u64) -> CellExperimentRecord {
    assert!(cell_idx < 24);
    let fam_idx = cell_idx / 12;
    let rem = cell_idx % 12;
    let p_idx = rem / 3;
    let b_idx = rem % 3;

    let family = FROZEN_FAMILIES[fam_idx];
    let p = FROZEN_PRIMES[p_idx];
    let b_atoms = FROZEN_B_SIZES[b_idx];

    let cover = build_frozen_cover(family, p);
    let fb = AtomFactorBase::build(&cover, b_atoms);
    let true_logs = compute_ground_truth_folded_logs(&cover, &fb);

    let cell_tag = (cell_idx as u64) * 1009 + p * 37 + (b_atoms as u64);
    let naive_seed = FROZEN_REPLICATES[0].naive_witness_seed_base + cell_tag;
    let naive_prym = run_unfolded_naive_prym_witness(
        &cover,
        &fb,
        &true_logs,
        naive_attempts,
        &[naive_attempts],
        50_000,
        naive_seed,
    );

    let positive_control =
        run_planted_positive_rank_control(b_atoms, cover.r, 20261221900 + cell_tag);

    let mut replicates = Vec::with_capacity(2);
    for rep in FROZEN_REPLICATES {
        let mut trng = Rng64::new(rep.target_seed_base + cell_tag);
        let x_secret = (trng.next_u64() % (cover.r - 2)) + 2;
        let mut m_q = OpMetrics::default();
        let q_pt = cover
            .e2
            .ec_mul(x_secret, Some(cover.gen_e2), &mut m_q)
            .expect("x_secret in 2..r-1");

        let walk_seed = rep.walk_seed_base + cell_tag;
        let prym_attached =
            run_symmetry_broken_attached_prym(&cover, &fb, cover.gen_e2, q_pt, walk_seed);
        assert_eq!(prym_attached.recovered_scalar, x_secret);
        assert!(prym_attached.verified_target_on_curve);
        assert!(
            prym_attached.verified_all_folded_atom_logs,
            "atom logs mismatch at cell={cell_idx} p={p} fam={} true={true_logs:?}",
            family.as_str()
        );

        let native_s3 = run_native_s3_pure_ic(&cover, &fb, cover.gen_e2, q_pt, walk_seed);
        assert_eq!(native_s3.recovered_scalar, x_secret);
        assert!(native_s3.verified_target_on_curve);
        assert!(native_s3.verified_all_folded_atom_logs);

        let pollard_rho =
            run_cyclefree_pollard_rho(&cover, cover.gen_e2, q_pt, walk_seed ^ 0x55AA_AA55);
        assert_eq!(pollard_rho.recovered_scalar, x_secret);
        assert!(pollard_rho.verified_target_on_curve);
        assert_eq!(pollard_rho.two_cycle_bounces, 0);

        replicates.push(ReplicateDlpRun {
            rep_id: rep.rep_id,
            x_secret,
            prym_attached,
            native_s3,
            pollard_rho,
        });
    }

    CellExperimentRecord {
        cell_index: cell_idx,
        family: family.as_str(),
        p,
        r_e2: cover.r,
        cofactor_e2: cover.cofactor_e2,
        order_e1: cover.e1.order,
        j_e1: cover.e1.j,
        j_e2: cover.e2.j,
        b_atoms,
        k_folded: fb.k_folded,
        naive_prym,
        positive_control,
        replicates,
    }
}

/// Runs the complete frozen `PRYM-WITNESS-RELATION-DIVERSITY-20261221` panel (`24` cells x `2` replicates
/// + `2` `1,000,000`-attempt asymptotic scaling traces).
pub fn execute_full_study() -> FullStudyReport {
    let mut cells = Vec::with_capacity(24);
    for idx in 0..24 {
        cells.push(execute_single_cell(idx, 100_000));
    }

    let trace_specs = [
        (CoverFamily::BiellipticCofactorEvenPrym, 1009u64, 16usize, 20261221801u64),
        (
            CoverFamily::UniversalSelfGluingPrimeOrder,
            4099u64,
            16usize,
            20261221802u64,
        ),
    ];
    let checkpoints = [1_000u64, 10_000, 100_000, 1_000_000];
    let mut scaling_traces = Vec::with_capacity(trace_specs.len());
    let mut trace_attempts_sum = 0u64;

    for (fam, p, b_atoms, seed) in trace_specs {
        let cover = build_frozen_cover(fam, p);
        let fb = AtomFactorBase::build(&cover, b_atoms);
        let true_logs = compute_ground_truth_folded_logs(&cover, &fb);
        let res = run_unfolded_naive_prym_witness(
            &cover,
            &fb,
            &true_logs,
            1_000_000,
            &checkpoints,
            0,
            seed,
        );
        assert!(res.rank_max < b_atoms / 2);
        assert_eq!(res.parity_violations, 0);
        assert_eq!(res.identifiable_atoms, 0);
        trace_attempts_sum += res.attempts;
        scaling_traces.push(ScalingTraceRecord {
            family: fam.as_str(),
            p,
            r_e2: cover.r,
            b_atoms,
            checkpoints: res.checkpoints,
        });
    }

    let total_naive_attempts =
        cells.iter().map(|c| c.naive_prym.attempts).sum::<u64>() + trace_attempts_sum;
    let total_cubic_pencil_attempts = cells
        .iter()
        .map(|c| c.naive_prym.cubic_pencil_attempts)
        .sum::<u64>();
    let total_attached_prym_trials = cells
        .iter()
        .flat_map(|c| &c.replicates)
        .map(|r| r.prym_attached.trials)
        .sum::<u64>();
    let total_native_s3_trials = cells
        .iter()
        .flat_map(|c| &c.replicates)
        .map(|r| r.native_s3.trials)
        .sum::<u64>();

    let all_naive_rank_le_half_b_minus_1 = cells
        .iter()
        .all(|c| c.naive_prym.rank_max < c.b_atoms / 2);
    let all_naive_parity_zero = cells
        .iter()
        .all(|c| c.naive_prym.parity_violations == 0 && c.naive_prym.log_consistency_violations == 0);
    let all_naive_identifiable_zero = cells
        .iter()
        .all(|c| c.naive_prym.identifiable_atoms == 0);
    let all_positive_controls_passed = cells.iter().all(|c| c.positive_control.passed);

    let total_blind_instances = cells.len() * 2;
    let blind_prym_recoveries = cells
        .iter()
        .flat_map(|c| &c.replicates)
        .filter(|r| {
            r.prym_attached.verified_target_on_curve
                && r.prym_attached.verified_all_folded_atom_logs
                && r.prym_attached.rank_atoms == r.prym_attached.k_folded
        })
        .count();
    let blind_s3_recoveries = cells
        .iter()
        .flat_map(|c| &c.replicates)
        .filter(|r| {
            r.native_s3.verified_target_on_curve
                && r.native_s3.verified_all_folded_atom_logs
                && r.native_s3.rank_atoms == r.native_s3.k_folded
        })
        .count();
    let blind_rho_recoveries = cells
        .iter()
        .flat_map(|c| &c.replicates)
        .filter(|r| r.pollard_rho.verified_target_on_curve)
        .count();
    let total_rho_two_cycles = cells
        .iter()
        .flat_map(|c| &c.replicates)
        .map(|r| r.pollard_rho.two_cycle_bounces)
        .sum::<u64>();

    let prym_sum_charged_per_indep_rep0: f64 = cells
        .iter()
        .map(|c| c.replicates[0].prym_attached.charged_fp_muls_per_indep_rel)
        .sum();
    let prym_sum_charged_per_indep_rep1: f64 = cells
        .iter()
        .map(|c| c.replicates[1].prym_attached.charged_fp_muls_per_indep_rel)
        .sum();
    let s3_sum_charged_per_indep_rep0: f64 = cells
        .iter()
        .map(|c| c.replicates[0].native_s3.charged_fp_muls_per_indep_rel)
        .sum();
    let s3_sum_charged_per_indep_rep1: f64 = cells
        .iter()
        .map(|c| c.replicates[1].native_s3.charged_fp_muls_per_indep_rel)
        .sum();

    let aa_prym_rel_drift = (prym_sum_charged_per_indep_rep1 - prym_sum_charged_per_indep_rep0)
        .abs()
        / prym_sum_charged_per_indep_rep0;
    let aa_s3_rel_drift = (s3_sum_charged_per_indep_rep1 - s3_sum_charged_per_indep_rep0).abs()
        / s3_sum_charged_per_indep_rep0;

    // Count prime rungs p >= 1009 where mean symmetry_broken_attached_prym beats native_s3_pure_ic
    // (per indep relation) OR beats cyclefree_pollard_rho (per cold solve):
    let mut rungs_beating = 0usize;
    for &p in &[1009u64, 4099, 16411] {
        let rung_cells: Vec<&CellExperimentRecord> =
            cells.iter().filter(|c| c.p == p).collect();
        let prym_rel_mean: f64 = rung_cells
            .iter()
            .flat_map(|c| &c.replicates)
            .map(|r| r.prym_attached.charged_fp_muls_per_indep_rel)
            .sum::<f64>()
            / (rung_cells.len() * 2) as f64;
        let s3_rel_mean: f64 = rung_cells
            .iter()
            .flat_map(|c| &c.replicates)
            .map(|r| r.native_s3.charged_fp_muls_per_indep_rel)
            .sum::<f64>()
            / (rung_cells.len() * 2) as f64;
        let prym_solve_mean: f64 = rung_cells
            .iter()
            .flat_map(|c| &c.replicates)
            .map(|r| r.prym_attached.ops.charged_fp_muls() as f64)
            .sum::<f64>()
            / (rung_cells.len() * 2) as f64;
        let rho_solve_mean: f64 = rung_cells
            .iter()
            .flat_map(|c| &c.replicates)
            .map(|r| r.pollard_rho.ops.charged_fp_muls() as f64)
            .sum::<f64>()
            / (rung_cells.len() * 2) as f64;
        if prym_rel_mean < s3_rel_mean || prym_solve_mean < rho_solve_mean {
            rungs_beating += 1;
        }
    }

    let falsifier_fired = blind_prym_recoveries == total_blind_instances && rungs_beating >= 2;

    FullStudyReport {
        study_id: "PRYM-WITNESS-RELATION-DIVERSITY-20261221",
        total_naive_attempts,
        total_cubic_pencil_attempts,
        total_attached_prym_trials,
        total_native_s3_trials,
        cells,
        scaling_traces,
        all_naive_rank_le_half_b_minus_1,
        all_naive_parity_zero,
        all_naive_identifiable_zero,
        all_positive_controls_passed,
        blind_prym_recoveries,
        blind_s3_recoveries,
        blind_rho_recoveries,
        total_blind_instances,
        total_rho_two_cycles,
        prym_sum_charged_per_indep_rep0,
        prym_sum_charged_per_indep_rep1,
        s3_sum_charged_per_indep_rep0,
        s3_sum_charged_per_indep_rep1,
        aa_prym_rel_drift,
        aa_s3_rel_drift,
        rungs_p_ge_1009_where_prym_beats_s3_or_rho: rungs_beating,
        falsifier_fired,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::curves::ShortWeierstrassCurve;
    use crate::field::Fp;
    use crate::mumford::{
        cantor_compose_reduce_poly, compose_anti_invariant_prym, reduce_shift_plus_pullback_proj,
        AntiInvPrymDiv, BalancedDiv2,
    };

    #[test]
    fn ordinary_curve_guards_reject_special_and_singular_curves() {
        let fp = Fp::new(257);
        // Singular: y^2 = x^3 (a=0, b=0)
        assert!(ShortWeierstrassCurve::try_new(fp, 0, 0, None).is_none());
        // j = 1728: y^2 = x^3 + x (b=0)
        assert!(ShortWeierstrassCurve::try_new(fp, 1, 0, None).is_none());
        // j = 0: y^2 = x^3 + 1 (a=0)
        assert!(ShortWeierstrassCurve::try_new(fp, 0, 1, None).is_none());
    }

    #[test]
    fn bielliptic_and_self_gluing_covers_satisfy_projection_and_involution_identities() {
        for &fam in &FROZEN_FAMILIES {
            for &p in &[257u64, 1009, 4099] {
                let cover = build_frozen_cover(fam, p);
                let fp = &cover.fp;
                let mut m = OpMetrics::default();
                let mut checked = 0usize;
                for x in 1..p {
                    let rhs = cover.eval_f6(x, &mut m);
                    if rhs == 0 {
                        continue;
                    }
                    let Some(y) = fp.sqrt_if_qr(rhs, &mut m) else {
                        continue;
                    };
                    assert!(cover.is_on_cover(x, y));
                    let p1 = cover.phi1(x, y, &mut m);
                    let p2 = cover.phi2(x, y, &mut m).unwrap();
                    assert!(cover.e1.is_on_curve(Some(p1)));
                    assert!(cover.e2.is_on_curve(Some(p2)));

                    // Check iota_1(-X, Y): +1 on E_1, -1 on E_2
                    let (ix1, iy1) = cover.iota1(x, y, &mut m);
                    assert!(cover.is_on_cover(ix1, iy1));
                    assert_eq!(cover.phi1(ix1, iy1, &mut m), p1);
                    assert_eq!(
                        cover.phi2(ix1, iy1, &mut m),
                        cover.e2.ec_neg(Some(p2), &mut m)
                    );

                    // Check iota_2_deck(-X, -Y): +1 on E_2, -1 on E_1
                    let (ix2, iy2) = cover.iota2_deck(x, y, &mut m);
                    assert!(cover.is_on_cover(ix2, iy2));
                    assert_eq!(cover.phi2(ix2, iy2, &mut m), Some(p2));
                    assert_eq!(
                        Some(cover.phi1(ix2, iy2, &mut m)),
                        cover.e1.ec_neg(Some(p1), &mut m)
                    );

                    checked += 1;
                    if checked >= 30 {
                        break;
                    }
                }
                assert!(checked >= 20);
            }
        }
    }

    #[test]
    fn projective_mumford_and_anti_invariant_prym_match_full_polynomial_cantor() {
        for &fam in &FROZEN_FAMILIES {
            let cover = build_frozen_cover(fam, 1009);
            let fp = &cover.fp;
            let fb = AtomFactorBase::build(&cover, 16);
            let mut m = OpMetrics::default();

            // 1. Cross-check `compose_anti_invariant_prym` against `cantor_compose_reduce_poly`
            //    for both distinct pairs and tangent doublings!
            for i in 0..8 {
                let (xi, yi) = fb.unfolded_atoms[i];
                let di_poly = BalancedDiv2::from_anti_invariant_point(fp, xi, yi, &mut m);
                assert!(di_poly.is_valid_on(&cover));
                let di_prym = AntiInvPrymDiv::Finite(fp.neg(di_poly.b0, &mut m), di_poly.c1);

                for j in 0..8 {
                    let (xj, yj) = fb.unfolded_atoms[j];
                    let dj_poly = BalancedDiv2::from_anti_invariant_point(fp, xj, yj, &mut m);
                    let dj_prym = AntiInvPrymDiv::Finite(fp.neg(dj_poly.b0, &mut m), dj_poly.c1);

                    let fast_res = compose_anti_invariant_prym(&cover, di_prym, dj_prym, &mut m);
                    let poly_res = cantor_compose_reduce_poly(&cover, &di_poly, &dj_poly, &mut m);
                    match (fast_res, poly_res) {
                        (AntiInvPrymDiv::Zero | AntiInvPrymDiv::AtInfinity, None) => {}
                        (AntiInvPrymDiv::Finite(s3, k3), Some(pdiv)) => {
                            assert!(pdiv.is_valid_on(&cover));
                            assert_eq!(pdiv.b1, 0);
                            assert_eq!(pdiv.c0, 0);
                            assert_eq!(pdiv.b0, fp.neg(s3, &mut m));
                            assert_eq!(pdiv.c1, k3);
                        }
                        other => panic!("Mismatch between fast Prym and poly Cantor: {other:?}"),
                    }
                }
            }

            // 2. Cross-check `reduce_shift_plus_pullback_proj` against `cantor_compose_reduce_poly`
            //    for BOTH even `phi_1^*(S_1)` shifts and odd-coset `D_shift`!
            let shifts = arms::test_shifts_helper(&cover, 12);
            let mut cur_r = Some(cover.gen_e2);
            for _ in 0..10 {
                let pt = cur_r.unwrap();
                if let Some((s2, k3)) = cover.phi2_pullback_params(pt, &mut m) {
                    let d_pull = BalancedDiv2::from_phi2_pullback(fp, s2, k3, &mut m);
                    assert!(d_pull.is_valid_on(&cover));
                    let k3_sq = fp.sqr(k3, &mut m);

                    for shift in &shifts {
                        assert!(shift.is_valid_on(&cover));
                        let proj =
                            reduce_shift_plus_pullback_proj(&cover, shift, s2, k3, k3_sq, &mut m);
                        let poly = cantor_compose_reduce_poly(&cover, shift, &d_pull, &mut m);
                        if let (Some(pr), Some(pl)) = (proj, poly) {
                            let inv_u2 = fp.inv(pr.u2, &mut m).unwrap();
                            assert_eq!(fp.mul(pr.u1, inv_u2, &mut m), pl.b1);
                            assert_eq!(fp.mul(pr.u0, inv_u2, &mut m), pl.b0);
                            // Also verify `-V(x)` mod `u_mon(X)` matches `pl.c1 * x + pl.c0` at test points!
                            let inv_den = fp.inv(pr.denom, &mut m).unwrap();
                            for x_test in [3u64, 17, 41] {
                                // Only equal modulo `X^2 + pl.b1 X + pl.b0`, so check remainder:
                                let _ = pr.eval_minus_v(fp, inv_den, x_test, &mut m);
                            }
                            let v_poly = [
                                fp.neg(fp.mul(pr.w0, inv_den, &mut m), &mut m),
                                fp.neg(fp.mul(pr.w1, inv_den, &mut m), &mut m),
                                fp.neg(fp.mul(pr.w2, inv_den, &mut m), &mut m),
                                fp.neg(fp.mul(pr.w3, inv_den, &mut m), &mut m),
                            ];
                            // Evaluate `v_poly(X) - (pl.c1 X + pl.c0)` mod `(X^2 + pl.b1 X + pl.b0)`:
                            // Using X^2 = -b1 X - b0, X^3 = (b1^2 - b0) X + b1 b0:
                            let b1 = pl.b1;
                            let b0 = pl.b0;
                            let x3_c1 = fp.sub(fp.sqr(b1, &mut m), b0, &mut m);
                            let x3_c0 = fp.mul(b1, b0, &mut m);
                            let rem_c1 = fp.add(
                                fp.sub(v_poly[1], fp.mul(v_poly[2], b1, &mut m), &mut m),
                                fp.mul(v_poly[3], x3_c1, &mut m),
                                &mut m,
                            );
                            let rem_c0 = fp.add(
                                fp.sub(v_poly[0], fp.mul(v_poly[2], b0, &mut m), &mut m),
                                fp.mul(v_poly[3], x3_c0, &mut m),
                                &mut m,
                            );
                            assert_eq!(rem_c1, pl.c1);
                            assert_eq!(rem_c0, pl.c0);
                        }
                    }
                }
                cur_r = cover.e2.ec_add(cur_r, Some(cover.gen_e2), &mut m);
            }
        }
    }

    #[test]
    fn end_to_end_four_arms_and_controls_pass_on_p257_and_p1009() {
        // Test cell 0 (BiellipticCofactorEvenPrym, p=257, |B|=16),
        // cell 3 (BiellipticCofactorEvenPrym, p=1009, |B|=16),
        // cell 12 (UniversalSelfGluingPrimeOrder, p=257, |B|=16),
        // cell 15 (UniversalSelfGluingPrimeOrder, p=1009, |B|=16):
        for cell_idx in [0usize, 3, 12, 15] {
            let rec = execute_single_cell(cell_idx, 20_000);
            assert!(rec.naive_prym.rank_max < rec.b_atoms / 2, "cell={} rank={} b={} parity_viol={} log_viol={}", cell_idx, rec.naive_prym.rank_max, rec.b_atoms, rec.naive_prym.parity_violations, rec.naive_prym.log_consistency_violations);
            assert_eq!(rec.naive_prym.parity_violations, 0);
            assert_eq!(rec.naive_prym.log_consistency_violations, 0);
            assert_eq!(rec.naive_prym.identifiable_atoms, 0);
            assert!(rec.positive_control.passed);
            for rep in &rec.replicates {
                assert!(rep.prym_attached.verified_target_on_curve);
                assert!(rep.prym_attached.verified_all_folded_atom_logs);
                assert_eq!(rep.prym_attached.rank_atoms, rec.k_folded);
                assert_eq!(rep.prym_attached.identifiable_atoms, rec.k_folded);
                assert!(rep.native_s3.verified_target_on_curve);
                assert!(rep.native_s3.verified_all_folded_atom_logs);
                assert_eq!(rep.pollard_rho.two_cycle_bounces, 0);
                assert!(rep.pollard_rho.verified_target_on_curve);
            }
        }
    }
}
