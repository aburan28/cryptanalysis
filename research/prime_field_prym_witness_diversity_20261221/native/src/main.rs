#![forbid(unsafe_code)]
//! CLI runner for `PRYM-WITNESS-RELATION-DIVERSITY-20261221`:
//! - Default / `--json-out <PATH>`: runs the complete frozen `24`-cell x `2`-replicate panel
//!   plus the `2` `1,000,000`-attempt asymptotic scaling traces and writes full deterministic JSON.
//! - `--otto-run <HYP_KIND> <ARM> <SEED>`: deterministic single-seed JSON emitter for Otto lab runs.

use std::env;
use std::fs;

use prym_witness_diversity::arms::{
    compute_ground_truth_folded_logs, run_cyclefree_pollard_rho, run_native_s3_pure_ic,
    run_planted_positive_rank_control, run_symmetry_broken_attached_prym,
    run_unfolded_naive_prym_witness,
};
use prym_witness_diversity::curves::{build_frozen_cover, AtomFactorBase};
use prym_witness_diversity::field::{OpMetrics, Rng64};
use prym_witness_diversity::{
    execute_full_study, FullStudyReport, FROZEN_B_SIZES, FROZEN_FAMILIES, FROZEN_PRIMES,
    FROZEN_REPLICATES,
};

fn format_full_report_json(rep: &FullStudyReport) -> String {
    let mut s = String::with_capacity(65536);
    s.push_str("{\n");
    s.push_str(&format!("  \"study_id\": \"{}\",\n", rep.study_id));
    s.push_str(&format!(
        "  \"total_naive_attempts\": {},\n",
        rep.total_naive_attempts
    ));
    s.push_str(&format!(
        "  \"total_cubic_pencil_attempts\": {},\n",
        rep.total_cubic_pencil_attempts
    ));
    s.push_str(&format!(
        "  \"total_attached_prym_trials\": {},\n",
        rep.total_attached_prym_trials
    ));
    s.push_str(&format!(
        "  \"total_native_s3_trials\": {},\n",
        rep.total_native_s3_trials
    ));
    s.push_str(&format!(
        "  \"all_naive_rank_le_half_b_minus_1\": {},\n",
        rep.all_naive_rank_le_half_b_minus_1
    ));
    s.push_str(&format!(
        "  \"all_naive_parity_zero\": {},\n",
        rep.all_naive_parity_zero
    ));
    s.push_str(&format!(
        "  \"all_naive_identifiable_zero\": {},\n",
        rep.all_naive_identifiable_zero
    ));
    s.push_str(&format!(
        "  \"all_positive_controls_passed\": {},\n",
        rep.all_positive_controls_passed
    ));
    s.push_str(&format!(
        "  \"blind_prym_recoveries\": {},\n",
        rep.blind_prym_recoveries
    ));
    s.push_str(&format!(
        "  \"blind_s3_recoveries\": {},\n",
        rep.blind_s3_recoveries
    ));
    s.push_str(&format!(
        "  \"blind_rho_recoveries\": {},\n",
        rep.blind_rho_recoveries
    ));
    s.push_str(&format!(
        "  \"total_blind_instances\": {},\n",
        rep.total_blind_instances
    ));
    s.push_str(&format!(
        "  \"total_rho_two_cycles\": {},\n",
        rep.total_rho_two_cycles
    ));
    s.push_str(&format!(
        "  \"prym_sum_charged_per_indep_rep0\": {:.4},\n",
        rep.prym_sum_charged_per_indep_rep0
    ));
    s.push_str(&format!(
        "  \"prym_sum_charged_per_indep_rep1\": {:.4},\n",
        rep.prym_sum_charged_per_indep_rep1
    ));
    s.push_str(&format!(
        "  \"s3_sum_charged_per_indep_rep0\": {:.4},\n",
        rep.s3_sum_charged_per_indep_rep0
    ));
    s.push_str(&format!(
        "  \"s3_sum_charged_per_indep_rep1\": {:.4},\n",
        rep.s3_sum_charged_per_indep_rep1
    ));
    s.push_str(&format!(
        "  \"aa_prym_rel_drift\": {:.6},\n",
        rep.aa_prym_rel_drift
    ));
    s.push_str(&format!(
        "  \"aa_s3_rel_drift\": {:.6},\n",
        rep.aa_s3_rel_drift
    ));
    s.push_str(&format!(
        "  \"rungs_p_ge_1009_where_prym_beats_s3_or_rho\": {},\n",
        rep.rungs_p_ge_1009_where_prym_beats_s3_or_rho
    ));
    s.push_str(&format!("  \"falsifier_fired\": {},\n", rep.falsifier_fired));

    s.push_str("  \"scaling_traces\": [\n");
    for (ti, tr) in rep.scaling_traces.iter().enumerate() {
        s.push_str("    {\n");
        s.push_str(&format!("      \"family\": \"{}\",\n", tr.family));
        s.push_str(&format!("      \"p\": {},\n", tr.p));
        s.push_str(&format!("      \"r_e2\": {},\n", tr.r_e2));
        s.push_str(&format!("      \"b_atoms\": {},\n", tr.b_atoms));
        s.push_str("      \"checkpoints\": [\n");
        for (ci, cp) in tr.checkpoints.iter().enumerate() {
            s.push_str(&format!(
                "        {{\"attempts\": {}, \"accepted_witnesses\": {}, \"distinct_equations\": {}, \"duplication_ratio\": {:.4}, \"rank\": {}, \"rank_over_b\": {:.6}, \"nullity\": {}, \"identifiable_atoms\": {}}}",
                cp.attempts, cp.accepted_witnesses, cp.distinct_equations, cp.duplication_ratio, cp.rank, cp.rank_over_b, cp.nullity, cp.identifiable_atoms
            ));
            if ci + 1 < tr.checkpoints.len() {
                s.push(',');
            }
            s.push('\n');
        }
        s.push_str("      ]\n    }");
        if ti + 1 < rep.scaling_traces.len() {
            s.push(',');
        }
        s.push('\n');
    }
    s.push_str("  ],\n");

    s.push_str("  \"cells\": [\n");
    for (ci, c) in rep.cells.iter().enumerate() {
        s.push_str("    {\n");
        s.push_str(&format!("      \"cell_index\": {},\n", c.cell_index));
        s.push_str(&format!("      \"family\": \"{}\",\n", c.family));
        s.push_str(&format!("      \"p\": {},\n", c.p));
        s.push_str(&format!("      \"r_e2\": {},\n", c.r_e2));
        s.push_str(&format!("      \"cofactor_e2\": {},\n", c.cofactor_e2));
        s.push_str(&format!("      \"order_e1\": {},\n", c.order_e1));
        s.push_str(&format!("      \"j_e1\": {},\n", c.j_e1));
        s.push_str(&format!("      \"j_e2\": {},\n", c.j_e2));
        s.push_str(&format!("      \"b_atoms\": {},\n", c.b_atoms));
        s.push_str(&format!("      \"k_folded\": {},\n", c.k_folded));
        s.push_str(&format!(
            "      \"naive_prym\": {{\"attempts\": {}, \"accepted_witnesses\": {}, \"distinct_equations\": {}, \"duplication_ratio\": {:.4}, \"rank_max\": {}, \"rank_over_b\": {:.6}, \"nullity\": {}, \"identifiable_atoms\": {}, \"parity_violations\": {}, \"log_consistency_violations\": {}, \"charged_fp_muls\": {}, \"cubic_pencil_attempts\": {}, \"cubic_pencil_accepted\": {}, \"cubic_pencil_distinct\": {}, \"cubic_pencil_duplication_ratio\": {:.4}, \"cubic_pencil_rank\": {}}},\n",
            c.naive_prym.attempts,
            c.naive_prym.accepted_witnesses,
            c.naive_prym.distinct_equations,
            c.naive_prym.duplication_ratio,
            c.naive_prym.rank_max,
            c.naive_prym.rank_over_b,
            c.naive_prym.nullity,
            c.naive_prym.identifiable_atoms,
            c.naive_prym.parity_violations,
            c.naive_prym.log_consistency_violations,
            c.naive_prym.ops.charged_fp_muls(),
            c.naive_prym.cubic_pencil_attempts,
            c.naive_prym.cubic_pencil_accepted,
            c.naive_prym.cubic_pencil_distinct,
            c.naive_prym.cubic_pencil_duplication_ratio,
            c.naive_prym.cubic_pencil_rank
        ));
        s.push_str(&format!(
            "      \"positive_control\": {{\"planted_rows\": {}, \"rank\": {}, \"nullity\": {}, \"identifiable_atoms\": {}, \"passed\": {}}},\n",
            c.positive_control.planted_rows,
            c.positive_control.rank,
            c.positive_control.nullity,
            c.positive_control.identifiable_atoms,
            c.positive_control.passed
        ));
        s.push_str("      \"replicates\": [\n");
        for (ri, rrun) in c.replicates.iter().enumerate() {
            s.push_str("        {\n");
            s.push_str(&format!("          \"rep_id\": {},\n", rrun.rep_id));
            s.push_str(&format!("          \"x_secret\": {},\n", rrun.x_secret));
            s.push_str(&format!(
                "          \"symmetry_broken_attached_prym\": {{\"trials\": {}, \"raw_relations\": {}, \"distinct_equations\": {}, \"indep_relations\": {}, \"rank_atoms\": {}, \"rank_homog\": {}, \"identifiable_atoms\": {}, \"recovered_scalar\": {}, \"verified_target\": {}, \"verified_atom_logs\": {}, \"charged_fp_muls\": {}, \"raw_muls\": {}, \"finv\": {}, \"charged_fp_muls_per_indep_rel\": {:.4}, \"raw_muls_per_indep_rel\": {:.4}}},\n",
                rrun.prym_attached.trials,
                rrun.prym_attached.raw_relations,
                rrun.prym_attached.distinct_equations,
                rrun.prym_attached.indep_relations,
                rrun.prym_attached.rank_atoms,
                rrun.prym_attached.rank_homog,
                rrun.prym_attached.identifiable_atoms,
                rrun.prym_attached.recovered_scalar,
                rrun.prym_attached.verified_target_on_curve,
                rrun.prym_attached.verified_all_folded_atom_logs,
                rrun.prym_attached.ops.charged_fp_muls(),
                rrun.prym_attached.ops.raw_muls(),
                rrun.prym_attached.ops.finv,
                rrun.prym_attached.charged_fp_muls_per_indep_rel,
                rrun.prym_attached.raw_muls_per_indep_rel
            ));
            s.push_str(&format!(
                "          \"native_s3_pure_ic\": {{\"trials\": {}, \"raw_relations\": {}, \"distinct_equations\": {}, \"indep_relations\": {}, \"rank_atoms\": {}, \"rank_homog\": {}, \"identifiable_atoms\": {}, \"recovered_scalar\": {}, \"verified_target\": {}, \"verified_atom_logs\": {}, \"charged_fp_muls\": {}, \"raw_muls\": {}, \"finv\": {}, \"charged_fp_muls_per_indep_rel\": {:.4}, \"raw_muls_per_indep_rel\": {:.4}}},\n",
                rrun.native_s3.trials,
                rrun.native_s3.raw_relations,
                rrun.native_s3.distinct_equations,
                rrun.native_s3.indep_relations,
                rrun.native_s3.rank_atoms,
                rrun.native_s3.rank_homog,
                rrun.native_s3.identifiable_atoms,
                rrun.native_s3.recovered_scalar,
                rrun.native_s3.verified_target_on_curve,
                rrun.native_s3.verified_all_folded_atom_logs,
                rrun.native_s3.ops.charged_fp_muls(),
                rrun.native_s3.ops.raw_muls(),
                rrun.native_s3.ops.finv,
                rrun.native_s3.charged_fp_muls_per_indep_rel,
                rrun.native_s3.raw_muls_per_indep_rel
            ));
            s.push_str(&format!(
                "          \"cyclefree_pollard_rho\": {{\"steps\": {}, \"restarts\": {}, \"two_cycle_bounces\": {}, \"recovered_scalar\": {}, \"verified_target\": {}, \"charged_fp_muls\": {}, \"raw_muls\": {}, \"finv\": {}}}\n",
                rrun.pollard_rho.steps,
                rrun.pollard_rho.restarts,
                rrun.pollard_rho.two_cycle_bounces,
                rrun.pollard_rho.recovered_scalar,
                rrun.pollard_rho.verified_target_on_curve,
                rrun.pollard_rho.ops.charged_fp_muls(),
                rrun.pollard_rho.ops.raw_muls(),
                rrun.pollard_rho.ops.finv
            ));
            s.push_str("        }");
            if ri + 1 < c.replicates.len() {
                s.push(',');
            }
            s.push('\n');
        }
        s.push_str("      ]\n    }");
        if ci + 1 < rep.cells.len() {
            s.push(',');
        }
        s.push('\n');
    }
    s.push_str("  ]\n}\n");
    s
}

/// Runs one deterministic Otto hypothesis `(mode, arm, seed)` returning integer JSON metrics.
fn run_otto_mode(mode: &str, arm: &str, seed: u64) {
    // Map `seed` (e.g. 1..24 for rep 0, 101..124 for A/A rep 1) to `cell_idx = ((seed - 1) % 24)`:
    let is_aa = seed >= 100;
    let cell_idx = ((seed.saturating_sub(if is_aa { 101 } else { 1 })) as usize) % 24;
    let fam_idx = cell_idx / 12;
    let rem = cell_idx % 12;
    let p_idx = rem / 3;
    let b_idx = rem % 3;

    let family = FROZEN_FAMILIES[fam_idx];
    let p = FROZEN_PRIMES[p_idx];
    let b_atoms = FROZEN_B_SIZES[b_idx];

    let cover = build_frozen_cover(family, p);
    let fb = AtomFactorBase::build(&cover, b_atoms);
    let cell_tag = (cell_idx as u64) * 1009 + p * 37 + (b_atoms as u64);
    let rep = if is_aa {
        FROZEN_REPLICATES[1]
    } else {
        FROZEN_REPLICATES[0]
    };

    match mode {
        "identifiability" => {
            // Compares unfolded_naive_prym_witness vs symmetry_broken_attached_prym vs planted_positive_control
            match arm {
                "unfolded_naive" | "aa_unfolded_naive" => {
                    let true_logs = compute_ground_truth_folded_logs(&cover, &fb);
                    let nseed = rep.naive_witness_seed_base + cell_tag + seed * 13;
                    let res = run_unfolded_naive_prym_witness(
                        &cover,
                        &fb,
                        &true_logs,
                        100_000,
                        &[],
                        25_000,
                        nseed,
                    );
                    let rank_ppm = (res.rank_max as u128 * 1_000_000 / b_atoms as u128) as u64;
                    let id_ppm =
                        (res.identifiable_atoms as u128 * 1_000_000 / b_atoms as u128) as u64;
                    let dup_x1000 = (res.duplication_ratio * 1000.0) as u64;
                    println!(
                        "{{\"accepted_witnesses\":{},\"distinct_equations\":{},\"duplication_x1000\":{},\"identifiable_atoms_ppm\":{},\"parity_violations\":{},\"rank_ratio_ppm\":{}}}",
                        res.accepted_witnesses,
                        res.distinct_equations,
                        dup_x1000,
                        id_ppm,
                        res.parity_violations,
                        rank_ppm
                    );
                }
                "symmetry_broken_prym" => {
                    let mut trng = Rng64::new(rep.target_seed_base + cell_tag);
                    let x_secret = (trng.next_u64() % (cover.r - 2)) + 2;
                    let mut mq = OpMetrics::default();
                    let q_pt = cover.e2.ec_mul(x_secret, Some(cover.gen_e2), &mut mq).unwrap();
                    let res = run_symmetry_broken_attached_prym(
                        &cover,
                        &fb,
                        cover.gen_e2,
                        q_pt,
                        rep.walk_seed_base + cell_tag,
                    );
                    assert_eq!(res.recovered_scalar, x_secret);
                    let rank_ppm =
                        (res.rank_atoms as u128 * 1_000_000 / res.k_folded as u128) as u64;
                    let id_ppm = (res.identifiable_atoms as u128 * 1_000_000
                        / res.k_folded as u128) as u64;
                    let dup_x1000 = if res.distinct_equations > 0 {
                        res.raw_relations * 1000 / (res.distinct_equations as u64)
                    } else {
                        1000
                    };
                    println!(
                        "{{\"accepted_witnesses\":{},\"distinct_equations\":{},\"duplication_x1000\":{},\"identifiable_atoms_ppm\":{},\"parity_violations\":0,\"rank_ratio_ppm\":{}}}",
                        res.raw_relations,
                        res.distinct_equations,
                        dup_x1000,
                        id_ppm,
                        rank_ppm
                    );
                }
                "planted_positive" => {
                    let ctrl = run_planted_positive_rank_control(b_atoms, cover.r, 20261221900 + seed);
                    let rank_ppm =
                        (ctrl.rank as u128 * 1_000_000 / (b_atoms - 1) as u128) as u64;
                    let id_ppm =
                        (ctrl.identifiable_atoms as u128 * 1_000_000 / b_atoms as u128) as u64;
                    println!(
                        "{{\"accepted_witnesses\":{},\"distinct_equations\":{},\"duplication_x1000\":1000,\"identifiable_atoms_ppm\":{},\"parity_violations\":0,\"rank_ratio_ppm\":{}}}",
                        ctrl.planted_rows, ctrl.planted_rows, id_ppm, rank_ppm
                    );
                }
                other => panic!("Unknown identifiability arm: {other}"),
            }
        }
        "cost_vs_baselines" => {
            // Compares charged_fp_muls_per_indep_rel & charged_fp_muls_per_solve on p in {1009, 4099, 16411}
            // (`18` cells per replicate: seeds 1..18 rep 0, seeds 101..118 A/A rep 1):
            let p_ge_1009_cells: Vec<usize> = (0..24)
                .filter(|&idx| FROZEN_PRIMES[(idx % 12) / 3] >= 1009)
                .collect();
            let sub_idx = ((seed.saturating_sub(if is_aa { 101 } else { 1 })) as usize)
                % p_ge_1009_cells.len();
            let cidx = p_ge_1009_cells[sub_idx];
            let cfam = FROZEN_FAMILIES[cidx / 12];
            let cp = FROZEN_PRIMES[(cidx % 12) / 3];
            let cb = FROZEN_B_SIZES[cidx % 3];
            let ccover = build_frozen_cover(cfam, cp);
            let cfb = AtomFactorBase::build(&ccover, cb);
            let ctag = (cidx as u64) * 1009 + cp * 37 + (cb as u64);

            let mut trng = Rng64::new(rep.target_seed_base + ctag);
            let x_secret = (trng.next_u64() % (ccover.r - 2)) + 2;
            let mut mq = OpMetrics::default();
            let q_pt = ccover
                .e2
                .ec_mul(x_secret, Some(ccover.gen_e2), &mut mq)
                .unwrap();
            let wseed = rep.walk_seed_base + ctag;

            match arm {
                "native_s3" | "aa_native_s3" => {
                    let res = run_native_s3_pure_ic(&ccover, &cfb, ccover.gen_e2, q_pt, wseed);
                    assert_eq!(res.recovered_scalar, x_secret);
                    let per_rel = res.ops.charged_fp_muls() / (res.indep_relations as u64);
                    println!(
                        "{{\"blind_recovery_ok\":1,\"charged_fp_muls_per_indep_rel\":{},\"charged_fp_muls_per_solve\":{},\"indep_relations\":{},\"two_cycle_bounces\":0}}",
                        per_rel,
                        res.ops.charged_fp_muls(),
                        res.indep_relations
                    );
                }
                "symmetry_broken_prym" => {
                    let res = run_symmetry_broken_attached_prym(
                        &ccover,
                        &cfb,
                        ccover.gen_e2,
                        q_pt,
                        wseed,
                    );
                    assert_eq!(res.recovered_scalar, x_secret);
                    let per_rel = res.ops.charged_fp_muls() / (res.indep_relations as u64);
                    println!(
                        "{{\"blind_recovery_ok\":1,\"charged_fp_muls_per_indep_rel\":{},\"charged_fp_muls_per_solve\":{},\"indep_relations\":{},\"two_cycle_bounces\":0}}",
                        per_rel,
                        res.ops.charged_fp_muls(),
                        res.indep_relations
                    );
                }
                "cyclefree_rho" => {
                    let res = run_cyclefree_pollard_rho(
                        &ccover,
                        ccover.gen_e2,
                        q_pt,
                        wseed ^ 0x55AA_AA55,
                    );
                    assert_eq!(res.recovered_scalar, x_secret);
                    assert_eq!(res.two_cycle_bounces, 0);
                    println!(
                        "{{\"blind_recovery_ok\":1,\"charged_fp_muls_per_indep_rel\":{},\"charged_fp_muls_per_solve\":{},\"indep_relations\":1,\"two_cycle_bounces\":{}}}",
                        res.ops.charged_fp_muls(),
                        res.ops.charged_fp_muls(),
                        res.two_cycle_bounces
                    );
                }
                other => panic!("Unknown cost_vs_baselines arm: {other}"),
            }
        }
        other => panic!("Unknown --otto-run mode: {other}"),
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() == 5 && args[1] == "--otto-run" {
        let seed: u64 = args[4].parse().expect("integer seed");
        run_otto_mode(&args[2], &args[3], seed);
        return;
    }

    let mut json_out: Option<String> = None;
    let mut i = 1usize;
    while i < args.len() {
        if args[i] == "--json-out" && i + 1 < args.len() {
            json_out = Some(args[i + 1].clone());
            i += 2;
        } else {
            panic!("Unknown CLI argument: {}", args[i]);
        }
    }

    let report = execute_full_study();
    let json = format_full_report_json(&report);

    if let Some(path) = json_out {
        fs::write(&path, &json).expect("write json report");
        println!(
            "PRYM-WITNESS-RELATION-DIVERSITY-20261221 complete -> {path} (naive_attempts={}, cubic_pencil_attempts={}, attached_prym_trials={}, native_s3_trials={}, blind_recoveries={}/{}, rho_2cycles={}, falsifier_fired={})",
            report.total_naive_attempts,
            report.total_cubic_pencil_attempts,
            report.total_attached_prym_trials,
            report.total_native_s3_trials,
            report.blind_prym_recoveries,
            report.total_blind_instances,
            report.total_rho_two_cycles,
            report.falsifier_fired
        );
    } else {
        print!("{json}");
    }
}
