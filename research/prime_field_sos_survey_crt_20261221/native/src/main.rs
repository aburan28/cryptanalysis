#![forbid(unsafe_code)]
//! Standalone zero-dependency Rust harness for `SOS-SHERALI-ADAMS-AND-SURVEY-CRT-20261221`.
//! Evaluates:
//! - Part A: `IDEA-20261109-c6732a` exact rational `SA_d` bit-width ladder (`n = 5..11`)
//!   and `G33-008` exact `p = 347` degree-4/6 `SA_d`/`SoS_d` (`LDL^T` PSD) cell.
//! - Part B: `G33-005` WP, BP, and SP guided decimation on bit-blasted Semaev-SAT CNF
//!   vs planted `3`-SAT (`alpha = 3.80`) positive control.
//! - Part C: `G33-011` charged multi-curve (`J in {2, 3}`) CRT Semaev vs sequential CRT
//!   BSGS and single-curve BSGS/rho + A/A replicate control.

pub mod bigint_rat;
pub mod ec_semaev;
pub mod part_a_sos_sa;
pub mod part_b_survey_prop;
pub mod part_c_multi_crt;

use std::env;
use std::fs;
use std::time::Instant;

use part_a_sos_sa::{run_part_a, PartASummary};
use part_b_survey_prop::{run_part_b, PartBSummary};
use part_c_multi_crt::{run_otto_single_seed, run_part_c, PartCSummary};

struct FullReport<'a> {
    root_seed: u64,
    aa_offset: u64,
    part_a: &'a PartASummary,
    part_b: &'a PartBSummary,
    part_c: &'a PartCSummary,
    part_c_aa: &'a PartCSummary,
    aa_drift_pct: f64,
    elapsed_sec: f64,
}

fn format_json(rep: &FullReport<'_>) -> String {
    let FullReport {
        root_seed,
        aa_offset,
        part_a,
        part_b,
        part_c,
        part_c_aa,
        aa_drift_pct,
        elapsed_sec,
    } = *rep;
    let any_falsifier = part_a.falsifier_part_a_fired
        || part_b.falsifier_part_b_fired
        || part_c.falsifier_part_c_fired;

    let mut s = String::with_capacity(32_768);
    s.push_str("{\n");
    s.push_str("  \"schema\": \"sos-survey-crt-results/v1\",\n");
    s.push_str("  \"study_id\": \"SOS-SHERALI-ADAMS-AND-SURVEY-CRT-20261221\",\n");
    s.push_str(&format!("  \"root_seed\": {root_seed},\n"));
    s.push_str(&format!("  \"aa_replicate_seed_offset\": {aa_offset},\n"));
    s.push_str(&format!("  \"elapsed_seconds\": {elapsed_sec:.4},\n"));
    s.push_str(&format!("  \"falsifier_fired\": {any_falsifier},\n"));

    // Part A
    s.push_str("  \"part_a\": {\n");
    s.push_str(&format!(
        "    \"carry_slope_per_bit\": {:.6},\n    \"carry_r2\": {:.6},\n",
        part_a.carry_slope_per_bit, part_a.carry_r2
    ));
    s.push_str(&format!(
        "    \"s3_box_slope_per_bit\": {:.6},\n    \"s3_box_r2\": {:.6},\n",
        part_a.s3_box_slope_per_bit, part_a.s3_box_r2
    ));
    s.push_str(&format!(
        "    \"all_sat_controls_passed\": {},\n    \"zero_false_refutations\": {},\n    \"falsifier_part_a_fired\": {},\n",
        part_a.all_sat_controls_passed, part_a.zero_false_refutations, part_a.falsifier_part_a_fired
    ));

    s.push_str("    \"sa_growth_cells\": [\n");
    for (i, c) in part_a.cells.iter().enumerate() {
        let comma = if i + 1 == part_a.cells.len() { "" } else { "," };
        s.push_str(&format!(
            "      {{\"n\": {}, \"p\": {}, \"unsat_count\": {}, \"sat_control_count\": {}, \"carry_l_star_min\": {}, \"carry_l_star_max\": {}, \"carry_l_star_mean\": {:.4}, \"s3_box_l_star_min\": {}, \"s3_box_l_star_max\": {}, \"s3_box_l_star_mean\": {:.4}, \"carry_moments_at_l_star\": {}, \"s3_box_moments_at_l_star\": {}, \"direct_box_evals\": {}, \"sat_controls_all_feasible\": {}}}{comma}\n",
            c.n, c.p, c.unsat_count, c.sat_control_count,
            c.carry_l_star_min, c.carry_l_star_max, c.carry_l_star_mean,
            c.s3_box_l_star_min, c.s3_box_l_star_max, c.s3_box_l_star_mean,
            c.carry_moments_at_l_star, c.s3_box_moments_at_l_star, c.direct_box_evals,
            c.sat_controls_all_feasible
        ));
    }
    s.push_str("    ],\n");

    s.push_str("    \"tseitin_3cnf_ladder\": [\n");
    for (i, t) in part_a.tseitin_3cnf_ladder.iter().enumerate() {
        let comma = if i + 1 == part_a.tseitin_3cnf_ladder.len() {
            ""
        } else {
            ","
        };
        s.push_str(&format!(
            "      {{\"name\": \"{}\", \"n_vars\": {}, \"n_clauses\": {}, \"exact_l_star\": {}}}{comma}\n",
            t.name, t.n_vars, t.n_clauses, t.exact_l_star
        ));
    }
    s.push_str("    ],\n");

    s.push_str("    \"g33_008_p347_rows\": [\n");
    for (i, r) in part_a.g33_008_rows.iter().enumerate() {
        let comma = if i + 1 == part_a.g33_008_rows.len() {
            ""
        } else {
            ","
        };
        s.push_str(&format!(
            "      {{\"fb_size\": {}, \"encoding\": \"{}\", \"n_vars_x_only\": {}, \"n_vars_coupled_quotient\": {}, \"unsat_tested\": {}, \"sat_controls_tested\": {}, \"deg4_coupled_f3_fooled_count\": {}, \"deg4_sos_m2_psd_verified_count\": {}, \"deg6_elim_f4_fooled_count\": {}, \"deg6_sos_m3_psd_verified_count\": {}, \"z_split_min_refute_deg\": {}, \"z_split_max_refute_deg\": {}, \"z_split_mean_refute_deg\": {:.4}, \"moments_x_deg4\": {}, \"moments_x_deg6\": {}, \"moments_coupled_deg4\": {}, \"moments_coupled_deg6\": {}, \"direct_s3_triples\": {}, \"ratio_x_deg4_over_enum\": {:.4}, \"ratio_coupled_deg6_over_enum\": {:.2}}}{comma}\n",
            r.fb_size, r.encoding, r.n_vars_x_only, r.n_vars_coupled_quotient,
            r.unsat_tested, r.sat_controls_tested,
            r.deg4_coupled_f3_fooled_count, r.deg4_sos_m2_psd_verified_count,
            r.deg6_elim_f4_fooled_count, r.deg6_sos_m3_psd_verified_count,
            r.z_split_min_refute_deg, r.z_split_max_refute_deg, r.z_split_mean_refute_deg,
            r.moments_x_deg4, r.moments_x_deg6, r.moments_coupled_deg4, r.moments_coupled_deg6,
            r.direct_s3_triples, r.ratio_x_deg4_over_enum, r.ratio_coupled_deg6_over_enum
        ));
    }
    s.push_str("    ]\n  },\n");

    // Part B
    s.push_str("  \"part_b\": {\n");
    s.push_str(&format!(
        "    \"control_3sat_instances\": {},\n    \"control_3sat_bp_solved\": {},\n    \"control_3sat_sp_solved\": {},\n    \"control_3sat_bp_rate\": {:.4},\n    \"control_3sat_sp_rate\": {:.4},\n",
        part_b.control_3sat_instances, part_b.control_3sat_bp_solved, part_b.control_3sat_sp_solved,
        part_b.control_3sat_bp_rate, part_b.control_3sat_sp_rate
    ));
    s.push_str(&format!(
        "    \"overall_sat_bp_recovery_rate\": {:.6},\n    \"overall_sat_sp_recovery_rate\": {:.6},\n    \"overall_false_sat_on_unsat\": {},\n    \"falsifier_part_b_fired\": {},\n",
        part_b.overall_sat_bp_recovery_rate, part_b.overall_sat_sp_recovery_rate,
        part_b.overall_false_sat_on_unsat, part_b.falsifier_part_b_fired
    ));
    s.push_str("    \"semaev_cells\": [\n");
    for (i, r) in part_b.semaev_cells.iter().enumerate() {
        let comma = if i + 1 == part_b.semaev_cells.len() {
            ""
        } else {
            ","
        };
        s.push_str(&format!(
            "      {{\"p\": {}, \"fb_size\": {}, \"avg_cnf_vars\": {:.1}, \"avg_cnf_clauses\": {:.1}, \"sat_tested\": {}, \"unsat_tested\": {}, \"wp_conv_rate\": {:.4}, \"bp_conv_rate\": {:.4}, \"sp_conv_rate\": {:.4}, \"sp_nontrivial_survey_frac\": {:.4}, \"bp_sat_witness_recovery_rate\": {:.4}, \"sp_sat_witness_recovery_rate\": {:.4}, \"mean_mp_plus_cdcl_ops\": {:.1}, \"direct_partition_triples\": {}, \"direct_unordered_s3_triples\": {}, \"ratio_ops_over_unordered_enum\": {:.2}, \"exact_cdcl_sat_verified\": {}, \"exact_cdcl_unsat_refuted\": {}}}{comma}\n",
            r.p, r.fb_size, r.avg_cnf_vars, r.avg_cnf_clauses, r.sat_tested, r.unsat_tested,
            r.wp_conv_rate, r.bp_conv_rate, r.sp_conv_rate, r.sp_nontrivial_survey_frac,
            r.bp_sat_witness_recovery_rate, r.sp_sat_witness_recovery_rate,
            r.mean_mp_plus_cdcl_ops, r.direct_partition_triples, r.direct_unordered_s3_triples,
            r.ratio_ops_over_unordered_enum, r.exact_cdcl_sat_verified, r.exact_cdcl_unsat_refuted
        ));
    }
    s.push_str("    ]\n  },\n");

    // Part C
    s.push_str("  \"part_c\": {\n");
    s.push_str(&format!(
        "    \"short_interval_nonwrap_zero_reduction_verified\": {},\n    \"total_challenges\": {},\n    \"total_exact_recoveries\": {},\n    \"min_product_law_ratio\": {:.4},\n    \"max_product_law_ratio\": {:.4},\n    \"min_joint_over_baseline_ratio\": {:.4},\n    \"aa_replicate_max_drift_pct\": {:.4},\n    \"aa_replicate_total_exact_recoveries\": {},\n    \"falsifier_part_c_fired\": {},\n",
        part_c.short_interval_nonwrap_zero_reduction_verified,
        part_c.total_challenges,
        part_c.total_exact_recoveries,
        part_c.min_product_law_ratio,
        part_c.max_product_law_ratio,
        part_c.min_joint_over_baseline_ratio,
        aa_drift_pct,
        part_c_aa.total_exact_recoveries,
        part_c.falsifier_part_c_fired
    ));
    s.push_str("    \"cells\": [\n");
    for (i, c) in part_c.cells.iter().enumerate() {
        let comma = if i + 1 == part_c.cells.len() { "" } else { "," };
        let ord_str = c
            .orders
            .iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>()
            .join(", ");
        s.push_str(&format!(
            "      {{\"bits\": {}, \"j_curves\": {}, \"regime\": \"{}\", \"orders\": [{}], \"bound_w\": {}, \"challenges\": {}, \"exact_recoveries_all_arms\": {}, \"mean_joint_crt_ops\": {:.1}, \"mean_sequential_crt_ops\": {:.1}, \"mean_independent_ops\": {:.1}, \"empirical_joint_hit_rate\": {:.6}, \"product_single_hit_rate\": {:.6}, \"hit_rate_product_ratio\": {:.4}, \"ratio_joint_over_best_baseline\": {:.2}}}{comma}\n",
            c.bits, c.j_curves, c.regime, ord_str, c.bound_w, c.challenges, c.exact_recoveries_all_arms,
            c.mean_joint_crt_ops, c.mean_sequential_crt_ops, c.mean_independent_ops,
            c.empirical_joint_hit_rate, c.product_single_hit_rate, c.hit_rate_product_ratio,
            c.ratio_joint_over_best_baseline
        ));
    }
    s.push_str("    ]\n  }\n}\n");
    s
}

fn main() {
    let args: Vec<String> = env::args().collect();

    // Otto single-seed mode: `--otto-arm <arm> --seed <seed>` (or `OTTO_SEED` env fallback).
    if let Some(pos) = args.iter().position(|a| a == "--otto-arm") {
        let arm = args.get(pos + 1).expect("--otto-arm requires arm name");
        let seed: u64 = if let Some(sp) = args.iter().position(|a| a == "--seed") {
            args.get(sp + 1)
                .expect("--seed requires integer")
                .parse()
                .expect("valid u64 seed")
        } else {
            env::var("OTTO_SEED")
                .expect("seed via --seed or OTTO_SEED")
                .parse()
                .expect("valid OTTO_SEED")
        };
        let (charged_ops, exact_solved) = run_otto_single_seed(arm, seed);
        println!(
            "{{\"charged_ops\":{charged_ops},\"exact_solved\":{exact_solved}}}"
        );
        return;
    }

    let out_path = if let Some(pos) = args.iter().position(|a| a == "--out") {
        args.get(pos + 1)
            .cloned()
            .expect("--out requires file path")
    } else {
        "results-summary.json".to_string()
    };

    let root_seed: u64 = 2_026_122_101;
    let aa_offset: u64 = 1_000_000;
    let control_3sat_seed: u64 = 20_261_221_500;
    let heldout_crt_seed: u64 = 20_261_221_900;

    let t0 = Instant::now();
    let part_a = run_part_a(root_seed);
    let part_b = run_part_b(root_seed, control_3sat_seed);
    let part_c = run_part_c(root_seed, heldout_crt_seed);
    // A/A disjoint-seed replicate on Part C (`heldout_crt_seed + aa_offset`, same curves `root_seed`):
    let part_c_aa = run_part_c(root_seed, heldout_crt_seed + aa_offset);

    // Compute relative drift (%) of aggregate sequential CRT & joint CRT ops across all 16 cells:
    let sum_seq_0: f64 = part_c.cells.iter().map(|c| c.mean_sequential_crt_ops).sum();
    let sum_seq_1: f64 = part_c_aa
        .cells
        .iter()
        .map(|c| c.mean_sequential_crt_ops)
        .sum();
    let sum_jnt_0: f64 = part_c.cells.iter().map(|c| c.mean_joint_crt_ops).sum();
    let sum_jnt_1: f64 = part_c_aa.cells.iter().map(|c| c.mean_joint_crt_ops).sum();
    let drift_seq = ((sum_seq_1 - sum_seq_0).abs() / sum_seq_0) * 100.0;
    let drift_jnt = ((sum_jnt_1 - sum_jnt_0).abs() / sum_jnt_0) * 100.0;
    let aa_drift_pct = drift_seq.max(drift_jnt);

    let elapsed = t0.elapsed().as_secs_f64();
    let json = format_json(&FullReport {
        root_seed,
        aa_offset,
        part_a: &part_a,
        part_b: &part_b,
        part_c: &part_c,
        part_c_aa: &part_c_aa,
        aa_drift_pct,
        elapsed_sec: elapsed,
    });
    fs::write(&out_path, &json).expect("failed to write results JSON");

    println!(
        "SOS-SHERALI-ADAMS-AND-SURVEY-CRT-20261221 completed in {elapsed:.3}s -> {out_path}"
    );
    println!(
        "  Part A: carry_slope={:.4} (R2={:.4}), s3_box_slope={:.4} (R2={:.4}), sat_controls_ok={}, falsifier={}",
        part_a.carry_slope_per_bit,
        part_a.carry_r2,
        part_a.s3_box_slope_per_bit,
        part_a.s3_box_r2,
        part_a.all_sat_controls_passed,
        part_a.falsifier_part_a_fired
    );
    println!(
        "  Part B: 3SAT_ctrl BP={}/30 SP={}/30, Semaev_SAT BP_rec={:.3} SP_rec={:.3}, false_sat={}, falsifier={}",
        part_b.control_3sat_bp_solved,
        part_b.control_3sat_sp_solved,
        part_b.overall_sat_bp_recovery_rate,
        part_b.overall_sat_sp_recovery_rate,
        part_b.overall_false_sat_on_unsat,
        part_b.falsifier_part_b_fired
    );
    println!(
        "  Part C: exact={}/{}, prod_law=[{:.3}, {:.3}], min_joint_vs_base={:.2}x, AA_drift={:.2}%, falsifier={}",
        part_c.total_exact_recoveries,
        part_c.total_challenges,
        part_c.min_product_law_ratio,
        part_c.max_product_law_ratio,
        part_c.min_joint_over_baseline_ratio,
        aa_drift_pct,
        part_c.falsifier_part_c_fired
    );
}
