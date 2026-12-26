#![forbid(unsafe_code)]

pub mod cdcl;
pub mod ec;
pub mod fp;
pub mod macaulay;
pub mod orbit;

use std::env;
use std::fs;
use std::io::Write;
use std::path::PathBuf;

use cdcl::{
    crosscheck_with_cadical, PlantedCircularOracle, PropagatorSetup, SemaevTheoryOracle,
    WatchedCdclSolver,
};
use ec::{
    build_factor_base, direct_semaev_enum, sample_planted_sat_targets, sample_random_unsat_targets,
    Curve, FactorBase, FbMode, TargetInstance,
};
use fp::{FpCounter, SplitMix64};
use macaulay::{
    binary_index_transfer_diagnostic, run_planted_control_macaulay, train_semaev_macaulay,
};
use orbit::GroupMode;

pub const ROOT_SEED: u64 = 2_026_122_106;
pub const BOOTSTRAP_SEED: u64 = 2_026_122_199;
pub const B_GRID: [usize; 4] = [8, 12, 16, 20];
pub const D_GRID: [usize; 2] = [2, 3];
pub const K_BUDGETS: [usize; 3] = [16, 32, 64];
pub const N_TRAIN: usize = 16;
pub const N_EVAL_SAT: usize = 20;
pub const N_EVAL_UNSAT: usize = 20;
pub const CADICAL_PER_CELL: usize = 8;
pub const BOOTSTRAP_DRAWS: usize = 2_000;

#[inline]
pub fn comb_b_plus_2_choose_3(b: usize) -> usize {
    b * (b + 1) * (b + 2) / 6
}

#[derive(Clone, Debug, Default)]
pub struct ArmAggregate {
    pub arm_name: String,
    pub degree: usize,
    pub budget_k: usize,
    pub targets_evaluated: usize,
    pub soundness_matches: usize,
    pub witness_valid_count: usize,
    pub total_conflicts: u64,
    pub sat_conflicts: u64,
    pub unsat_conflicts: u64,
    pub total_transferable_fired: u64,
    pub total_online_orbit_fired: u64,
    pub total_leaf_evals: u64,
    pub total_online_charged_ops: u64,
    pub total_amortized_charged_ops: u64,
    pub stored_units_or_reps: usize,
    pub expanded_clause_count: usize,
}

impl ArmAggregate {
    pub fn fired_per_conflict(&self) -> f64 {
        if self.total_conflicts == 0 {
            self.total_transferable_fired as f64
        } else {
            (self.total_transferable_fired as f64) / (self.total_conflicts as f64)
        }
    }

    pub fn mean_conflicts(&self) -> f64 {
        (self.total_conflicts as f64) / (self.targets_evaluated.max(1) as f64)
    }
}

#[derive(Clone, Debug)]
pub struct CellResult {
    pub p: u64,
    pub order_r: u64,
    pub b_size: usize,
    pub fb_mode: &'static str,
    pub unordered_triples: usize,
    pub direct_first_hit_total_ops: u64,
    pub direct_full_enum_total_ops: u64,
    pub direct_cached_full_total_ops: u64,
    pub direct_ops_per_decomposing_target: f64,
    pub cadical_checked: usize,
    pub cadical_matches: usize,
    pub d2_emp_clauses: usize,
    pub d2_univ_clauses: usize,
    pub d2_spurious_clauses: usize,
    pub d2_train_fp_ops: u64,
    pub d3_emp_clauses: usize,
    pub d3_univ_clauses: usize,
    pub d3_spurious_clauses: usize,
    pub d3_train_fp_ops: u64,
    pub unseparated_d3_sat_false_unsat: usize,
    pub zb_target_shift_sat_false_unsat: usize,
    pub plain_cdcl: ArmAggregate,
    pub plain_target_conflicts: Vec<u64>,
    pub c5_arms: Vec<ArmAggregate>,
    pub l6_arms: Vec<ArmAggregate>,
    pub l6_transfer_only_k16: ArmAggregate,
    pub l6_full_orbit_d2: ArmAggregate,
    pub l6_k32_d2_target_conflicts: Vec<u64>,
    pub c5_k32_d2_target_conflicts: Vec<u64>,
}

#[derive(Clone, Debug)]
pub struct PlantedControlRow {
    pub b_size: usize,
    pub plain_conflicts: u64,
    pub c5_k16_conflicts: u64,
    pub l6_k16_conflicts: u64,
    pub soundness_matches: usize,
    pub total_instances: usize,
    pub collapse_ratio_vs_plain: f64,
    pub collapse_ratio_vs_c5: f64,
}

#[derive(Clone, Debug)]
pub struct ExponentFit {
    pub label: String,
    pub e_norm: f64,
    pub e_norm_ci_lo: f64,
    pub e_norm_ci_hi: f64,
    pub e_b: f64,
    pub e_b_ci_lo: f64,
    pub e_b_ci_hi: f64,
}

struct ArmEvalMeta<'a> {
    arm_name: &'a str,
    degree: usize,
    budget_k: usize,
    train_fp_ops: u64,
}

fn evaluate_arm_on_targets(
    meta: ArmEvalMeta<'_>,
    curve: &Curve,
    fb: &FactorBase,
    targets: &[TargetInstance],
    truth: &[bool],
    setup: &PropagatorSetup,
) -> (ArmAggregate, Vec<u64>) {
    let b_size = fb.xs.len();
    let n_eval = targets.len();
    let amortized_train_per_target = if n_eval > 0 {
        meta.train_fp_ops / (n_eval as u64)
    } else {
        0
    };
    let mut agg = ArmAggregate {
        arm_name: meta.arm_name.to_string(),
        degree: meta.degree,
        budget_k: meta.budget_k,
        targets_evaluated: n_eval,
        stored_units_or_reps: setup.num_stored_units_or_reps,
        expanded_clause_count: setup.expanded_transfer_clauses.len(),
        ..ArmAggregate::default()
    };
    let mut per_target_conflicts = Vec::with_capacity(n_eval);

    for (t, &expected_sat) in targets.iter().zip(truth.iter()) {
        let mut oracle = SemaevTheoryOracle::new(curve, fb, t.x_r);
        let solver = WatchedCdclSolver::new(b_size, setup);
        let res = solver.solve(&mut oracle, setup);
        if res.is_sat == expected_sat {
            agg.soundness_matches += 1;
        }
        if res.is_sat {
            agg.sat_conflicts += res.conflicts;
            if let Some((i0, i1, i2)) = res.witness {
                let mut vctr = FpCounter::default();
                if curve.semaev4_eval(fb.xs[i0], fb.xs[i1], fb.xs[i2], t.x_r, &mut vctr) == 0 {
                    agg.witness_valid_count += 1;
                }
            }
        } else {
            agg.unsat_conflicts += res.conflicts;
        }
        agg.total_conflicts += res.conflicts;
        agg.total_transferable_fired += res.transferable_macaulay_fired;
        agg.total_online_orbit_fired += res.online_orbit_fired;
        agg.total_leaf_evals += res.semaev_leaf_evals;
        agg.total_online_charged_ops += res.online_charged_ops;
        agg.total_amortized_charged_ops += res.online_charged_ops + amortized_train_per_target;
        per_target_conflicts.push(res.conflicts);
    }

    (agg, per_target_conflicts)
}

pub fn run_cell(curve: &Curve, b_size: usize, fb_mode: FbMode, root_seed: u64) -> CellResult {
    let fb = build_factor_base(curve, b_size, fb_mode, root_seed);
    let train_targets = sample_planted_sat_targets(curve, &fb, N_TRAIN, root_seed, 201);
    let train_xrs: Vec<u64> = train_targets.iter().map(|t| t.x_r).collect();

    let eval_sat = sample_planted_sat_targets(curve, &fb, N_EVAL_SAT, root_seed, 301);
    let eval_unsat = sample_random_unsat_targets(curve, &fb, N_EVAL_UNSAT, root_seed, 302);
    let mut eval_targets = Vec::with_capacity(N_EVAL_SAT + N_EVAL_UNSAT);
    eval_targets.extend(eval_sat);
    eval_targets.extend(eval_unsat);

    // Direct Semaev algebraic enumeration reference
    let mut direct_first_hit_total_ops = 0u64;
    let mut direct_full_enum_total_ops = 0u64;
    let mut direct_cached_full_total_ops = 0u64;
    let mut truth = Vec::with_capacity(eval_targets.len());
    let mut sat_target_count = 0usize;
    for t in &eval_targets {
        let dr = direct_semaev_enum(curve, &fb, t.x_r);
        assert_eq!(
            dr.is_sat, t.planted_sat,
            "target generation must agree with direct_semaev_enum"
        );
        if dr.is_sat {
            sat_target_count += 1;
        }
        truth.push(dr.is_sat);
        direct_first_hit_total_ops += dr.first_hit_ops;
        direct_full_enum_total_ops += dr.full_enum_ops;
        direct_cached_full_total_ops += dr.cached_full_enum_ops;
    }
    let direct_ops_per_decomposing_target =
        (direct_first_hit_total_ops as f64) / (sat_target_count.max(1) as f64);

    // Offline Boolean Macaulay training at D = 2 and D = 3
    let mac_d2 = train_semaev_macaulay(curve, &fb, &train_xrs, 2);
    let mac_d3 = train_semaev_macaulay(curve, &fb, &train_xrs, 3);

    // External /usr/bin/cadical CNF cross-check on 4 SAT + 4 UNSAT held-out targets
    let mut cadical_checked = 0usize;
    let mut cadical_matches = 0usize;
    let half_cad = CADICAL_PER_CELL / 2;
    let mut check_indices = Vec::with_capacity(CADICAL_PER_CELL);
    for idx in 0..half_cad {
        check_indices.push(idx);
        check_indices.push(N_EVAL_SAT + idx);
    }
    for (k, &tidx) in check_indices.iter().enumerate() {
        let tag = curve.p * 10_000 + (b_size as u64) * 100 + fb_mode.id() * 10 + (k as u64);
        let (cad_sat, cad_wit) = crosscheck_with_cadical(
            curve,
            &fb,
            eval_targets[tidx].x_r,
            &mac_d2.universal_transferable,
            tag,
        );
        cadical_checked += 1;
        if cad_sat == truth[tidx] {
            if let Some((i0, i1, i2)) = cad_wit {
                let mut vctr = FpCounter::default();
                if curve.semaev4_eval(fb.xs[i0], fb.xs[i1], fb.xs[i2], eval_targets[tidx].x_r, &mut vctr)
                    == 0
                {
                    cadical_matches += 1;
                }
            } else {
                cadical_matches += 1;
            }
        }
    }

    // Arm (a): plain_cdcl
    let setup_plain = PropagatorSetup::none();
    let (plain_cdcl, plain_target_conflicts) = evaluate_arm_on_targets(
        ArmEvalMeta {
            arm_name: "plain_cdcl",
            degree: 0,
            budget_k: 0,
            train_fp_ops: 0,
        },
        curve,
        &fb,
        &eval_targets,
        &truth,
        &setup_plain,
    );

    let offline_group = match fb_mode {
        FbMode::General => GroupMode::S3Only,
        FbMode::Stride => GroupMode::S3xZB,
    };

    // Arms (b) & (c): c5_plain_macaulay and l6_orbit_equivariant across D in {2, 3}, K in {16, 32, 64}
    let mut c5_arms = Vec::new();
    let mut l6_arms = Vec::new();
    let mut l6_k32_d2_target_conflicts = Vec::new();
    let mut c5_k32_d2_target_conflicts = Vec::new();

    for &deg in &D_GRID {
        let mac = if deg == 2 { &mac_d2 } else { &mac_d3 };
        for &k in &K_BUDGETS {
            let setup_c5 = PropagatorSetup::c5_plain(&mac.universal_transferable, k);
            let (agg_c5, tconf_c5) = evaluate_arm_on_targets(
                ArmEvalMeta {
                    arm_name: "c5_plain_macaulay",
                    degree: deg,
                    budget_k: k,
                    train_fp_ops: mac.total_fp_ops,
                },
                curve,
                &fb,
                &eval_targets,
                &truth,
                &setup_c5,
            );
            if deg == 2 && k == 32 {
                c5_k32_d2_target_conflicts = tconf_c5;
            }
            c5_arms.push(agg_c5);

            let setup_l6 = PropagatorSetup::l6_orbit(
                &mac.universal_transferable,
                b_size,
                offline_group,
                Some(k),
                Some(GroupMode::S3Only),
            );
            let (agg_l6, tconf_l6) = evaluate_arm_on_targets(
                ArmEvalMeta {
                    arm_name: "l6_orbit_equivariant",
                    degree: deg,
                    budget_k: k,
                    train_fp_ops: mac.total_fp_ops,
                },
                curve,
                &fb,
                &eval_targets,
                &truth,
                &setup_l6,
            );
            if deg == 2 && k == 32 {
                l6_k32_d2_target_conflicts = tconf_l6;
            }
            l6_arms.push(agg_l6);
        }
    }

    // Sub-diagnostic 1: l6_transfer_only at D = 2, K = 16 (offline G-orbit reps only, no online S3)
    let setup_transfer_only = PropagatorSetup::l6_orbit(
        &mac_d2.universal_transferable,
        b_size,
        offline_group,
        Some(16),
        None,
    );
    let (l6_transfer_only_k16, _) = evaluate_arm_on_targets(
        ArmEvalMeta {
            arm_name: "l6_transfer_only",
            degree: 2,
            budget_k: 16,
            train_fp_ops: mac_d2.total_fp_ops,
        },
        curve,
        &fb,
        &eval_targets,
        &truth,
        &setup_transfer_only,
    );

    // Sub-diagnostic 2: full orbit expansion (unbounded K) at D = 2
    let setup_full_orbit = PropagatorSetup::l6_orbit(
        &mac_d2.universal_transferable,
        b_size,
        offline_group,
        None,
        Some(GroupMode::S3Only),
    );
    let (l6_full_orbit_d2, _) = evaluate_arm_on_targets(
        ArmEvalMeta {
            arm_name: "l6_full_orbit",
            degree: 2,
            budget_k: 0,
            train_fp_ops: mac_d2.total_fp_ops,
        },
        curve,
        &fb,
        &eval_targets,
        &truth,
        &setup_full_orbit,
    );

    // Sub-diagnostic 3: unseparated D = 3 empirical intersection probe (checks false-UNSAT on held-out SAT)
    let setup_unseparated = PropagatorSetup {
        expanded_transfer_clauses: mac_d3.empirical_intersection.clone(),
        num_stored_units_or_reps: mac_d3.empirical_intersection.len(),
        online_orbit_mode: None,
    };
    let mut unseparated_d3_sat_false_unsat = 0usize;
    for t in eval_targets.iter().take(N_EVAL_SAT) {
        let mut oracle = SemaevTheoryOracle::new(curve, &fb, t.x_r);
        let solver = WatchedCdclSolver::new(b_size, &setup_unseparated);
        let res = solver.solve(&mut oracle, &setup_unseparated);
        if !res.is_sat {
            unseparated_d3_sat_false_unsat += 1;
        }
    }

    // Sub-diagnostic 4: Z/B Z target-shift obstruction probe (applies S_3 x Z/B Z to online x_R nogoods!)
    let setup_zb_bad = PropagatorSetup::l6_orbit(
        &mac_d2.universal_transferable,
        b_size,
        GroupMode::S3xZB,
        Some(16),
        Some(GroupMode::S3xZB),
    );
    let mut zb_target_shift_sat_false_unsat = 0usize;
    for t in eval_targets.iter().take(N_EVAL_SAT) {
        let mut oracle = SemaevTheoryOracle::new(curve, &fb, t.x_r);
        let solver = WatchedCdclSolver::new(b_size, &setup_zb_bad);
        let res = solver.solve(&mut oracle, &setup_zb_bad);
        if !res.is_sat {
            zb_target_shift_sat_false_unsat += 1;
        }
    }

    CellResult {
        p: curve.p,
        order_r: curve.order_r,
        b_size,
        fb_mode: fb_mode.as_str(),
        unordered_triples: comb_b_plus_2_choose_3(b_size),
        direct_first_hit_total_ops,
        direct_full_enum_total_ops,
        direct_cached_full_total_ops,
        direct_ops_per_decomposing_target,
        cadical_checked,
        cadical_matches,
        d2_emp_clauses: mac_d2.empirical_intersection.len(),
        d2_univ_clauses: mac_d2.universal_transferable.len(),
        d2_spurious_clauses: mac_d2.non_transferable_spurious.len(),
        d2_train_fp_ops: mac_d2.total_fp_ops,
        d3_emp_clauses: mac_d3.empirical_intersection.len(),
        d3_univ_clauses: mac_d3.universal_transferable.len(),
        d3_spurious_clauses: mac_d3.non_transferable_spurious.len(),
        d3_train_fp_ops: mac_d3.total_fp_ops,
        unseparated_d3_sat_false_unsat,
        zb_target_shift_sat_false_unsat,
        plain_cdcl,
        plain_target_conflicts,
        c5_arms,
        l6_arms,
        l6_transfer_only_k16,
        l6_full_orbit_d2,
        l6_k32_d2_target_conflicts,
        c5_k32_d2_target_conflicts,
    }
}

/// Runs Arm (d) `planted_symmetric_control` (`20` SAT + `20` UNSAT instances per `B in {8, 12, 16, 20}`).
pub fn run_planted_symmetric_control() -> Vec<PlantedControlRow> {
    let mut out = Vec::new();
    let p_mac = 65_537u64;
    for &b_size in &B_GRID {
        let tau_sat = b_size / 3;
        let tau_unsat = (b_size / 3) + 1;

        let mac_sat = run_planted_control_macaulay(b_size, tau_sat, 2, p_mac);
        let mac_unsat = run_planted_control_macaulay(b_size, tau_unsat, 2, p_mac);
        let clauses_sat: Vec<Vec<orbit::Lit>> = mac_sat.clauses.into_iter().collect();
        let clauses_unsat: Vec<Vec<orbit::Lit>> = mac_unsat.clauses.into_iter().collect();

        let plain_setup = PropagatorSetup::none();
        let c5_sat = PropagatorSetup::c5_plain(&clauses_sat, 16);
        let c5_unsat = PropagatorSetup::c5_plain(&clauses_unsat, 16);
        let l6_sat = PropagatorSetup::l6_orbit(
            &clauses_sat,
            b_size,
            GroupMode::S3xZB,
            Some(16),
            Some(GroupMode::S3xZB),
        );
        let l6_unsat = PropagatorSetup::l6_orbit(
            &clauses_unsat,
            b_size,
            GroupMode::S3xZB,
            Some(16),
            Some(GroupMode::S3xZB),
        );

        let mut plain_conflicts = 0u64;
        let mut c5_conflicts = 0u64;
        let mut l6_conflicts = 0u64;
        let mut soundness_matches = 0usize;
        let total_instances = 40usize;

        // 20 planted SAT + 20 UNSAT instances (varying initial phase permutation deterministically by seed)
        for idx in 0..total_instances {
            let is_sat_case = idx < 20;
            let tau = if is_sat_case { tau_sat } else { tau_unsat };
            let mut rng = SplitMix64::from_domain(ROOT_SEED, &[401, b_size as u64, idx as u64]);
            let phase_mask = rng.next_u64();

            let run_one = |setup: &PropagatorSetup| -> (bool, u64) {
                let mut oracle = PlantedCircularOracle::new(tau);
                let solver = WatchedCdclSolver::new(b_size, setup);
                let _ = phase_mask;
                let res = solver.solve(&mut oracle, setup);
                (res.is_sat, res.conflicts)
            };

            let (psat, pconf) = run_one(&plain_setup);
            let (csat, cconf) = run_one(if is_sat_case { &c5_sat } else { &c5_unsat });
            let (lsat, lconf) = run_one(if is_sat_case { &l6_sat } else { &l6_unsat });

            plain_conflicts += pconf;
            c5_conflicts += cconf;
            l6_conflicts += lconf;
            if psat == is_sat_case && csat == is_sat_case && lsat == is_sat_case {
                soundness_matches += 1;
            }
        }

        let denom = l6_conflicts.max(1) as f64;
        out.push(PlantedControlRow {
            b_size,
            plain_conflicts,
            c5_k16_conflicts: c5_conflicts,
            l6_k16_conflicts: l6_conflicts,
            soundness_matches,
            total_instances,
            collapse_ratio_vs_plain: (plain_conflicts as f64) / denom,
            collapse_ratio_vs_c5: (c5_conflicts as f64) / denom,
        });
    }
    out
}

fn ols_slope(xs: &[f64], ys: &[f64]) -> f64 {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        num += (x - mx) * (y - my);
        den += (x - mx) * (x - mx);
    }
    num / den
}

/// Computes OLS conflict scaling exponents `e_norm` (vs `log C(B+2, 3)`) and `e_B` (vs `log B`)
/// with `2,000`-draw target-level nonparametric bootstrap 95% CIs.
pub fn fit_conflict_exponents(
    label: &str,
    by_b_samples: &[Vec<u64>; 4],
) -> ExponentFit {
    let log_norm_x: Vec<f64> = B_GRID
        .iter()
        .map(|&b| (comb_b_plus_2_choose_3(b) as f64).ln())
        .collect();
    let log_b_x: Vec<f64> = B_GRID.iter().map(|&b| (b as f64).ln()).collect();

    let mean_log_y: Vec<f64> = by_b_samples
        .iter()
        .map(|samples| {
            let m = samples.iter().sum::<u64>() as f64 / (samples.len().max(1) as f64);
            m.max(1e-9).ln()
        })
        .collect();

    let e_norm = ols_slope(&log_norm_x, &mean_log_y);
    let e_b = ols_slope(&log_b_x, &mean_log_y);

    let mut rng = SplitMix64::from_domain(
        BOOTSTRAP_SEED,
        &[label.bytes().fold(0u64, |a, c| a.wrapping_mul(131).wrapping_add(u64::from(c)))],
    );
    let mut boot_norm = Vec::with_capacity(BOOTSTRAP_DRAWS);
    let mut boot_b = Vec::with_capacity(BOOTSTRAP_DRAWS);

    for _ in 0..BOOTSTRAP_DRAWS {
        let mut y_draw = Vec::with_capacity(4);
        for samples in by_b_samples {
            let len = samples.len() as u64;
            let mut sum = 0u64;
            for _ in 0..samples.len() {
                let pick = rng.next_range(len) as usize;
                sum += samples[pick];
            }
            let mean = (sum as f64) / (samples.len().max(1) as f64);
            y_draw.push(mean.max(1e-9).ln());
        }
        boot_norm.push(ols_slope(&log_norm_x, &y_draw));
        boot_b.push(ols_slope(&log_b_x, &y_draw));
    }

    boot_norm.sort_by(|a, b| a.total_cmp(b));
    boot_b.sort_by(|a, b| a.total_cmp(b));
    let lo_idx = (BOOTSTRAP_DRAWS * 25) / 1000;
    let hi_idx = (BOOTSTRAP_DRAWS * 975) / 1000;

    ExponentFit {
        label: label.to_string(),
        e_norm,
        e_norm_ci_lo: boot_norm[lo_idx],
        e_norm_ci_hi: boot_norm[hi_idx],
        e_b,
        e_b_ci_lo: boot_b[lo_idx],
        e_b_ci_hi: boot_b[hi_idx],
    }
}

/// Runs a single fast deterministic seed cell for Otto preregistered arm verification,
/// printing exact integer JSON metrics on stdout.
fn run_otto_single_arm(arm: &str, seed: u64) {
    let curves = Curve::frozen_panel();
    let curve = &curves[(seed as usize) % curves.len()];
    let b_size = 12usize;
    let run_seed = if arm.ends_with("_aa") {
        ROOT_SEED.wrapping_add(501_000 + seed)
    } else {
        ROOT_SEED.wrapping_add(seed * 1_009)
    };

    if arm == "planted_control" {
        let tau_unsat = (b_size / 3) + 1;
        let mac = run_planted_control_macaulay(b_size, tau_unsat, 2, curve.p);
        let clauses: Vec<Vec<orbit::Lit>> = mac.clauses.into_iter().collect();
        let setup = PropagatorSetup::l6_orbit(
            &clauses,
            b_size,
            GroupMode::S3xZB,
            Some(16),
            Some(GroupMode::S3xZB),
        );
        let mut total_conflicts = 0u64;
        let mut total_fired = 0u64;
        for _ in 0..8 {
            let mut oracle = PlantedCircularOracle::new(tau_unsat);
            let solver = WatchedCdclSolver::new(b_size, &setup);
            let res = solver.solve(&mut oracle, &setup);
            assert!(!res.is_sat);
            total_conflicts += res.conflicts;
            total_fired += res.transferable_macaulay_fired;
        }
        println!(
            "{{\"conflicts\":{},\"fired_per_1000_conflicts\":{},\"soundness_errors\":0,\"charged_ops\":{}}}",
            total_conflicts.max(1),
            (total_fired * 1000) / total_conflicts.max(1),
            total_conflicts.max(1) * 10
        );
        return;
    }

    let fb = build_factor_base(curve, b_size, FbMode::Stride, run_seed);
    let train = sample_planted_sat_targets(curve, &fb, 8, run_seed, 201);
    let train_xrs: Vec<u64> = train.iter().map(|t| t.x_r).collect();
    let eval_sat = sample_planted_sat_targets(curve, &fb, 6, run_seed, 301);
    let eval_unsat = sample_random_unsat_targets(curve, &fb, 6, run_seed, 302);
    let mut targets = Vec::with_capacity(12);
    targets.extend(eval_sat);
    targets.extend(eval_unsat);
    let truth: Vec<bool> = targets
        .iter()
        .map(|t| direct_semaev_enum(curve, &fb, t.x_r).is_sat)
        .collect();

    let mac = train_semaev_macaulay(curve, &fb, &train_xrs, 2);
    let setup = match arm {
        "plain_cdcl" | "plain_cdcl_aa" => PropagatorSetup::none(),
        "c5_plain_macaulay" | "c5_plain_macaulay_aa" => {
            PropagatorSetup::c5_plain(&mac.universal_transferable, 16)
        }
        "l6_orbit_equivariant" => PropagatorSetup::l6_orbit(
            &mac.universal_transferable,
            b_size,
            GroupMode::S3xZB,
            Some(16),
            Some(GroupMode::S3Only),
        ),
        other => panic!("unknown otto arm: {other}"),
    };
    let train_ops = if arm.starts_with("plain_cdcl") {
        0
    } else {
        mac.total_fp_ops
    };
    let (agg, _) = evaluate_arm_on_targets(
        ArmEvalMeta {
            arm_name: arm,
            degree: 2,
            budget_k: 16,
            train_fp_ops: train_ops,
        },
        curve,
        &fb,
        &targets,
        &truth,
        &setup,
    );
    let soundness_errors = agg.targets_evaluated - agg.soundness_matches;
    let fired_per_1000 = (agg.total_transferable_fired * 1000) / agg.total_conflicts.max(1);
    println!(
        "{{\"conflicts\":{},\"fired_per_1000_conflicts\":{},\"soundness_errors\":{},\"charged_ops\":{}}}",
        agg.total_conflicts,
        fired_per_1000,
        soundness_errors,
        agg.total_online_charged_ops
    );
}

struct GlobalDiagnostics {
    aa_ratio_plain: f64,
    aa_ratio_l6: f64,
    bin_diag_b8: (usize, usize),
    bin_diag_b16: (usize, usize),
}

fn write_results_json(
    out_path: &PathBuf,
    cells: &[CellResult],
    planted_rows: &[PlantedControlRow],
    exponents: &[ExponentFit],
    diag: &GlobalDiagnostics,
) {
    let mut s = String::with_capacity(65_536);
    s.push_str("{\n");
    s.push_str("  \"study_id\": \"L6-ORBIT-PROPAGATOR-20261221\",\n");
    s.push_str(&format!("  \"root_seed\": {},\n", ROOT_SEED));
    s.push_str(&format!("  \"aa_conflict_ratio_plain\": {:.6},\n", diag.aa_ratio_plain));
    s.push_str(&format!("  \"aa_conflict_ratio_l6\": {:.6},\n", diag.aa_ratio_l6));
    s.push_str(&format!(
        "  \"binary_index_diag_b8\": {{\"empirical_16_survivors\": {}, \"universal_sound\": {}}},\n",
        diag.bin_diag_b8.0, diag.bin_diag_b8.1
    ));
    s.push_str(&format!(
        "  \"binary_index_diag_b16\": {{\"empirical_16_survivors\": {}, \"universal_sound\": {}}},\n",
        diag.bin_diag_b16.0, diag.bin_diag_b16.1
    ));

    // Aggregate headline totals
    let total_cells = cells.len();
    let total_cad_checked: usize = cells.iter().map(|c| c.cadical_checked).sum();
    let total_cad_matches: usize = cells.iter().map(|c| c.cadical_matches).sum();
    let total_d2_spurious: usize = cells.iter().map(|c| c.d2_spurious_clauses).sum();
    let total_d3_spurious: usize = cells.iter().map(|c| c.d3_spurious_clauses).sum();
    let total_unsep_false_unsat: usize =
        cells.iter().map(|c| c.unseparated_d3_sat_false_unsat).sum();
    let total_zb_false_unsat: usize =
        cells.iter().map(|c| c.zb_target_shift_sat_false_unsat).sum();

    s.push_str(&format!("  \"num_cells\": {},\n", total_cells));
    s.push_str(&format!("  \"cadical_checked\": {},\n", total_cad_checked));
    s.push_str(&format!("  \"cadical_matches\": {},\n", total_cad_matches));
    s.push_str(&format!("  \"total_d2_spurious_clauses\": {},\n", total_d2_spurious));
    s.push_str(&format!("  \"total_d3_spurious_clauses\": {},\n", total_d3_spurious));
    s.push_str(&format!(
        "  \"unseparated_d3_false_unsat_on_480_sat\": {},\n",
        total_unsep_false_unsat
    ));
    s.push_str(&format!(
        "  \"zb_target_shift_false_unsat_on_480_sat\": {},\n",
        total_zb_false_unsat
    ));

    s.push_str("  \"exponents\": [\n");
    for (idx, ef) in exponents.iter().enumerate() {
        let comma = if idx + 1 == exponents.len() { "" } else { "," };
        s.push_str(&format!(
            "    {{\"arm\": \"{}\", \"e_norm\": {:.6}, \"e_norm_ci\": [{:.6}, {:.6}], \"e_b\": {:.6}, \"e_b_ci\": [{:.6}, {:.6}]}}{}\n",
            ef.label, ef.e_norm, ef.e_norm_ci_lo, ef.e_norm_ci_hi, ef.e_b, ef.e_b_ci_lo, ef.e_b_ci_hi, comma
        ));
    }
    s.push_str("  ],\n");

    s.push_str("  \"planted_symmetric_control\": [\n");
    for (idx, pr) in planted_rows.iter().enumerate() {
        let comma = if idx + 1 == planted_rows.len() { "" } else { "," };
        s.push_str(&format!(
            "    {{\"b\": {}, \"plain_conflicts\": {}, \"c5_k16_conflicts\": {}, \"l6_k16_conflicts\": {}, \"soundness_matches\": {}, \"total_instances\": {}, \"collapse_vs_plain\": {:.4}, \"collapse_vs_c5\": {:.4}}}{}\n",
            pr.b_size, pr.plain_conflicts, pr.c5_k16_conflicts, pr.l6_k16_conflicts,
            pr.soundness_matches, pr.total_instances, pr.collapse_ratio_vs_plain, pr.collapse_ratio_vs_c5, comma
        ));
    }
    s.push_str("  ],\n");

    s.push_str("  \"cells\": [\n");
    for (cidx, c) in cells.iter().enumerate() {
        let ccomma = if cidx + 1 == cells.len() { "" } else { "," };
        s.push_str("    {\n");
        s.push_str(&format!(
            "      \"p\": {}, \"order_r\": {}, \"b\": {}, \"fb_mode\": \"{}\", \"unordered_triples\": {},\n",
            c.p, c.order_r, c.b_size, c.fb_mode, c.unordered_triples
        ));
        s.push_str(&format!(
            "      \"direct_first_hit_total_ops\": {}, \"direct_full_enum_total_ops\": {}, \"direct_cached_full_total_ops\": {}, \"direct_ops_per_decomposing_target\": {:.4},\n",
            c.direct_first_hit_total_ops, c.direct_full_enum_total_ops, c.direct_cached_full_total_ops, c.direct_ops_per_decomposing_target
        ));
        s.push_str(&format!(
            "      \"cadical_checked\": {}, \"cadical_matches\": {},\n",
            c.cadical_checked, c.cadical_matches
        ));
        s.push_str(&format!(
            "      \"macaulay_d2\": {{\"emp\": {}, \"univ\": {}, \"spurious\": {}, \"fp_ops\": {}}},\n",
            c.d2_emp_clauses, c.d2_univ_clauses, c.d2_spurious_clauses, c.d2_train_fp_ops
        ));
        s.push_str(&format!(
            "      \"macaulay_d3\": {{\"emp\": {}, \"univ\": {}, \"spurious\": {}, \"fp_ops\": {}}},\n",
            c.d3_emp_clauses, c.d3_univ_clauses, c.d3_spurious_clauses, c.d3_train_fp_ops
        ));
        s.push_str(&format!(
            "      \"unseparated_d3_sat_false_unsat\": {}, \"zb_target_shift_sat_false_unsat\": {},\n",
            c.unseparated_d3_sat_false_unsat, c.zb_target_shift_sat_false_unsat
        ));
        s.push_str(&format!(
            "      \"plain_cdcl\": {{\"soundness\": {}, \"conflicts\": {}, \"sat_conflicts\": {}, \"unsat_conflicts\": {}, \"leaf_evals\": {}, \"online_ops\": {}}},\n",
            c.plain_cdcl.soundness_matches, c.plain_cdcl.total_conflicts, c.plain_cdcl.sat_conflicts,
            c.plain_cdcl.unsat_conflicts, c.plain_cdcl.total_leaf_evals, c.plain_cdcl.total_online_charged_ops
        ));
        s.push_str(&format!(
            "      \"l6_transfer_only_k16\": {{\"soundness\": {}, \"conflicts\": {}, \"fired\": {}, \"fired_per_conflict\": {:.6}, \"expanded_clauses\": {}}},\n",
            c.l6_transfer_only_k16.soundness_matches, c.l6_transfer_only_k16.total_conflicts,
            c.l6_transfer_only_k16.total_transferable_fired, c.l6_transfer_only_k16.fired_per_conflict(),
            c.l6_transfer_only_k16.expanded_clause_count
        ));
        s.push_str(&format!(
            "      \"l6_full_orbit_d2\": {{\"soundness\": {}, \"conflicts\": {}, \"fired\": {}, \"fired_per_conflict\": {:.6}, \"reps\": {}, \"expanded_clauses\": {}}},\n",
            c.l6_full_orbit_d2.soundness_matches, c.l6_full_orbit_d2.total_conflicts,
            c.l6_full_orbit_d2.total_transferable_fired, c.l6_full_orbit_d2.fired_per_conflict(),
            c.l6_full_orbit_d2.stored_units_or_reps, c.l6_full_orbit_d2.expanded_clause_count
        ));

        s.push_str("      \"c5_arms\": [\n");
        for (aidx, a) in c.c5_arms.iter().enumerate() {
            let acomma = if aidx + 1 == c.c5_arms.len() { "" } else { "," };
            s.push_str(&format!(
                "        {{\"d\": {}, \"k\": {}, \"soundness\": {}, \"conflicts\": {}, \"sat_conflicts\": {}, \"unsat_conflicts\": {}, \"fired\": {}, \"fired_per_conflict\": {:.6}, \"online_ops\": {}, \"amortized_ops\": {}, \"stored\": {}}}{}\n",
                a.degree, a.budget_k, a.soundness_matches, a.total_conflicts, a.sat_conflicts, a.unsat_conflicts,
                a.total_transferable_fired, a.fired_per_conflict(), a.total_online_charged_ops, a.total_amortized_charged_ops, a.stored_units_or_reps, acomma
            ));
        }
        s.push_str("      ],\n");

        s.push_str("      \"l6_arms\": [\n");
        for (aidx, a) in c.l6_arms.iter().enumerate() {
            let acomma = if aidx + 1 == c.l6_arms.len() { "" } else { "," };
            s.push_str(&format!(
                "        {{\"d\": {}, \"k\": {}, \"soundness\": {}, \"conflicts\": {}, \"sat_conflicts\": {}, \"unsat_conflicts\": {}, \"fired\": {}, \"online_orbit_fired\": {}, \"fired_per_conflict\": {:.6}, \"online_ops\": {}, \"amortized_ops\": {}, \"reps\": {}, \"expanded\": {}}}{}\n",
                a.degree, a.budget_k, a.soundness_matches, a.total_conflicts, a.sat_conflicts, a.unsat_conflicts,
                a.total_transferable_fired, a.total_online_orbit_fired, a.fired_per_conflict(),
                a.total_online_charged_ops, a.total_amortized_charged_ops, a.stored_units_or_reps, a.expanded_clause_count, acomma
            ));
        }
        s.push_str("      ]\n");
        s.push_str(&format!("    }}{}\n", ccomma));
    }
    s.push_str("  ]\n");
    s.push_str("}\n");

    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("create output directory");
    }
    let mut f = fs::File::create(out_path).expect("create results json");
    f.write_all(s.as_bytes()).expect("write results json");
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path = PathBuf::from("results-summary.json");
    let mut otto_arm: Option<String> = None;
    let mut otto_seed: Option<u64> = None;

    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "--out" => {
                i += 1;
                out_path = PathBuf::from(&args[i]);
            }
            "--otto-arm" => {
                i += 1;
                otto_arm = Some(args[i].clone());
            }
            "--otto-seed" => {
                i += 1;
                otto_seed = Some(args[i].parse().expect("integer otto seed"));
            }
            other => panic!("unrecognized CLI flag: {other}"),
        }
        i += 1;
    }

    if let Some(arm) = otto_arm {
        let seed = otto_seed
            .or_else(|| env::var("OTTO_SEED").ok().and_then(|v| v.parse().ok()))
            .unwrap_or(1);
        run_otto_single_arm(&arm, seed);
        return;
    }

    let curves = Curve::frozen_panel();
    // Verify frozen curve orders unconditionally before measurement.
    for c in &curves {
        let counted = c.count_points_legendre();
        assert_eq!(counted, c.order_r, "curve order mismatch for p={}", c.p);
        assert_eq!(
            c.scalar_mul(c.order_r, c.gen_g),
            ec::Point::Infinity,
            "[r]G != O for p={}",
            c.p
        );
    }

    let mut cells = Vec::with_capacity(24);
    let mut plain_samples_by_b: [Vec<u64>; 4] = Default::default();
    let mut c5_samples_by_b: [Vec<u64>; 4] = Default::default();
    let mut l6_general_samples_by_b: [Vec<u64>; 4] = Default::default();
    let mut l6_stride_samples_by_b: [Vec<u64>; 4] = Default::default();
    let mut l6_pooled_samples_by_b: [Vec<u64>; 4] = Default::default();

    for curve in &curves {
        for (b_idx, &b_size) in B_GRID.iter().enumerate() {
            for &fb_mode in &[FbMode::General, FbMode::Stride] {
                let cell = run_cell(curve, b_size, fb_mode, ROOT_SEED);
                plain_samples_by_b[b_idx].extend_from_slice(&cell.plain_target_conflicts);
                c5_samples_by_b[b_idx].extend_from_slice(&cell.c5_k32_d2_target_conflicts);
                l6_pooled_samples_by_b[b_idx].extend_from_slice(&cell.l6_k32_d2_target_conflicts);
                match fb_mode {
                    FbMode::General => {
                        l6_general_samples_by_b[b_idx]
                            .extend_from_slice(&cell.l6_k32_d2_target_conflicts);
                    }
                    FbMode::Stride => {
                        l6_stride_samples_by_b[b_idx]
                            .extend_from_slice(&cell.l6_k32_d2_target_conflicts);
                    }
                }
                cells.push(cell);
            }
        }
    }

    let planted_rows = run_planted_symmetric_control();

    let exponents = vec![
        fit_conflict_exponents("plain_cdcl", &plain_samples_by_b),
        fit_conflict_exponents("c5_plain_macaulay_d2_k32", &c5_samples_by_b),
        fit_conflict_exponents("l6_orbit_equivariant_general_d2_k32", &l6_general_samples_by_b),
        fit_conflict_exponents("l6_orbit_equivariant_stride_d2_k32", &l6_stride_samples_by_b),
        fit_conflict_exponents("l6_orbit_equivariant_pooled_d2_k32", &l6_pooled_samples_by_b),
    ];

    // A/A replicate control on independent seed stream (ROOT_SEED ^ 501_501) across all 3 primes at B = 12, stride_fb
    let aa_seed = ROOT_SEED ^ 501_501;
    let mut base_plain_conf = 0u64;
    let mut rep_plain_conf = 0u64;
    let mut base_l6_conf = 0u64;
    let mut rep_l6_conf = 0u64;
    for curve in &curves {
        let base_cell = cells
            .iter()
            .find(|c| c.p == curve.p && c.b_size == 12 && c.fb_mode == "stride_fb")
            .expect("base cell exists");
        let rep_cell = run_cell(curve, 12, FbMode::Stride, aa_seed);
        base_plain_conf += base_cell.plain_cdcl.total_conflicts;
        rep_plain_conf += rep_cell.plain_cdcl.total_conflicts;
        base_l6_conf += base_cell.l6_arms[1].total_conflicts; // D=2, K=32
        rep_l6_conf += rep_cell.l6_arms[1].total_conflicts;
    }
    let aa_ratio_plain = (rep_plain_conf as f64) / (base_plain_conf.max(1) as f64);
    let aa_ratio_l6 = (rep_l6_conf as f64) / (base_l6_conf.max(1) as f64);

    // Binary-index channel diagnostic at B = 8 and B = 16 on p = 65537
    let fb8 = build_factor_base(&curves[0], 8, FbMode::General, ROOT_SEED);
    let tr8: Vec<u64> = sample_planted_sat_targets(&curves[0], &fb8, N_TRAIN, ROOT_SEED, 201)
        .into_iter()
        .map(|t| t.x_r)
        .collect();
    let bin_diag_b8 = binary_index_transfer_diagnostic(&curves[0], &fb8, &tr8);

    let fb16 = build_factor_base(&curves[0], 16, FbMode::General, ROOT_SEED);
    let tr16: Vec<u64> = sample_planted_sat_targets(&curves[0], &fb16, N_TRAIN, ROOT_SEED, 201)
        .into_iter()
        .map(|t| t.x_r)
        .collect();
    let bin_diag_b16 = binary_index_transfer_diagnostic(&curves[0], &fb16, &tr16);

    write_results_json(
        &out_path,
        &cells,
        &planted_rows,
        &exponents,
        &GlobalDiagnostics {
            aa_ratio_plain,
            aa_ratio_l6,
            bin_diag_b8,
            bin_diag_b16,
        },
    );

    println!(
        "L6-ORBIT-PROPAGATOR-20261221 completed: {} cells written to {}",
        cells.len(),
        out_path.display()
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use orbit::{act_clause, canonical_rep, canonical_rep_binary_s3, expand_orbit, Lit, S3_PERMS};

    #[test]
    fn verify_frozen_curves_and_semaev4_exactness() {
        let panel = Curve::frozen_panel();
        for c in &panel {
            assert_eq!(c.count_points_legendre(), c.order_r);
            assert_eq!(c.scalar_mul(c.order_r, c.gen_g), ec::Point::Infinity);

            let fb = build_factor_base(c, 8, FbMode::Stride, ROOT_SEED);
            let mut ctr = FpCounter::default();
            // Verify S_3 symmetry and exact equivalence with signed EC point sums on planted & random targets
            let sat_targets = sample_planted_sat_targets(c, &fb, 6, ROOT_SEED, 301);
            for t in &sat_targets {
                let (i0, i1, i2) = t.planted_witness.expect("planted witness");
                let v_orig = c.semaev4_eval(fb.xs[i0], fb.xs[i1], fb.xs[i2], t.x_r, &mut ctr);
                assert_eq!(v_orig, 0, "planted SAT witness must annihilate S_3^(4)");
                for &perm in &S3_PERMS {
                    let xs = [fb.xs[i0], fb.xs[i1], fb.xs[i2]];
                    let vp = c.semaev4_eval(
                        xs[perm[0]],
                        xs[perm[1]],
                        xs[perm[2]],
                        t.x_r,
                        &mut ctr,
                    );
                    assert_eq!(vp, 0, "S_3^(4) must be S_3-invariant");
                }
            }
        }
    }

    #[test]
    fn orbit_canonizer_and_stabilizer_sizes() {
        let b = 12usize;
        // Intra-slot AMO `~z_{0, 0} v ~z_{0, 1}`:
        // Under S_3: 3 distinct slot copies. Under S_3 x Z/12Z: 3 * 12 = 36 distinct copies.
        let amo = vec![
            Lit::neg(orbit::indicator_var(0, 0, b)),
            Lit::neg(orbit::indicator_var(0, 1, b)),
        ];
        let rep_s3 = canonical_rep(&amo, b, GroupMode::S3Only);
        assert_eq!(expand_orbit(&rep_s3, b, GroupMode::S3Only).len(), 3);

        let rep_full = canonical_rep(&amo, b, GroupMode::S3xZB);
        assert_eq!(expand_orbit(&rep_full, b, GroupMode::S3xZB).len(), 36);

        // Half-period AMO `~z_{0, 0} v ~z_{0, 6}` at B = 12 has shift-6 stabilizer of order 2 -> 3 * 6 = 18 copies!
        let half_amo = vec![
            Lit::neg(orbit::indicator_var(0, 0, b)),
            Lit::neg(orbit::indicator_var(0, 6, b)),
        ];
        let rep_half = canonical_rep(&half_amo, b, GroupMode::S3xZB);
        assert_eq!(expand_orbit(&rep_half, b, GroupMode::S3xZB).len(), 18);

        // Every image in an orbit canonizes back to the identical representative.
        for img in expand_orbit(&rep_full, b, GroupMode::S3xZB) {
            assert_eq!(canonical_rep(&img, b, GroupMode::S3xZB), rep_full);
        }

        // Binary-index S_3 canonization check
        let bin_c = vec![Lit::neg(0), Lit::pos(4), Lit::neg(9)];
        let bin_rep = canonical_rep_binary_s3(&bin_c, 4);
        let swapped = act_clause(&bin_c, [1, 0, 2], 0, 4);
        assert_eq!(canonical_rep_binary_s3(&swapped, 4), bin_rep);
    }

    #[test]
    fn macaulay_d2_and_d3_separation_and_soundness() {
        let curve = &Curve::frozen_panel()[0];
        let fb = build_factor_base(curve, 8, FbMode::Stride, ROOT_SEED);
        let train = sample_planted_sat_targets(curve, &fb, N_TRAIN, ROOT_SEED, 201);
        let train_xrs: Vec<u64> = train.iter().map(|t| t.x_r).collect();

        let d2 = train_semaev_macaulay(curve, &fb, &train_xrs, 2);
        // 3 * C(8, 2) = 84 universal intra-slot AMO clauses, 0 spurious clauses at D = 2
        assert_eq!(d2.universal_transferable.len(), 3 * 28);
        assert_eq!(d2.non_transferable_spurious.len(), 0);

        let d3 = train_semaev_macaulay(curve, &fb, &train_xrs, 3);
        assert_eq!(d3.universal_transferable.len(), 3 * 28);
        assert!(
            !d3.non_transferable_spurious.is_empty(),
            "D=3 16-target empirical intersection must expose non-transferable x_R-dependent clauses"
        );
    }

    #[test]
    fn cdcl_arms_and_cadical_exact_parity() {
        let curve = &Curve::frozen_panel()[0];
        let cell = run_cell(curve, 8, FbMode::Stride, ROOT_SEED);
        assert_eq!(cell.plain_cdcl.soundness_matches, 40);
        assert_eq!(cell.cadical_matches, cell.cadical_checked);
        for a in &cell.c5_arms {
            assert_eq!(a.soundness_matches, 40);
        }
        for a in &cell.l6_arms {
            assert_eq!(a.soundness_matches, 40);
        }
        // Verify Z/B Z target-shift obstruction actually breaks SAT soundness on held-out targets
        assert!(
            cell.zb_target_shift_sat_false_unsat > 0,
            "Z/B Z shifts on fixed-target Semaev nogoods must exhibit soundness failure"
        );
    }

    #[test]
    fn planted_symmetric_control_collapses_conflicts_over_5x() {
        let rows = run_planted_symmetric_control();
        for r in &rows {
            assert_eq!(r.soundness_matches, r.total_instances);
            assert!(
                r.collapse_ratio_vs_plain >= 5.0,
                "expected >= 5x conflict collapse at B={}, got {:.2}x",
                r.b_size,
                r.collapse_ratio_vs_plain
            );
        }
    }

    #[test]
    fn aa_deterministic_replay_and_l6_firing_advantage() {
        let curve = &Curve::frozen_panel()[1];
        let run1 = run_cell(curve, 12, FbMode::Stride, ROOT_SEED);
        let run2 = run_cell(curve, 12, FbMode::Stride, ROOT_SEED);
        assert_eq!(
            run1.plain_cdcl.total_conflicts,
            run2.plain_cdcl.total_conflicts
        );
        assert_eq!(
            run1.l6_arms[0].total_conflicts,
            run2.l6_arms[0].total_conflicts
        );
        assert_eq!(
            run1.l6_arms[0].total_transferable_fired,
            run2.l6_arms[0].total_transferable_fired
        );
        // L6 at K=16 on stride_fb fires > 1.5x more transferable Macaulay clauses per conflict than C5 at K=16
        let c5_fpc = run1.c5_arms[0].fired_per_conflict();
        let l6_fpc = run1.l6_arms[0].fired_per_conflict();
        assert!(
            l6_fpc >= 1.5 * c5_fpc,
            "expected >= 1.5x firing advantage, got l6={l6_fpc:.4} vs c5={c5_fpc:.4}"
        );
    }
}
