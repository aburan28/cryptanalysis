#![forbid(unsafe_code)]

use std::env;
use std::fmt::Write as _;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use p1553_divisor_krylov::ec_fp::peak_rss_kb;
use p1553_divisor_krylov::part1_p1553::{
    run_part1_biconditionality_audit, run_part1_bisection_benchmark, run_part1_tt_rank_sweep,
    BicondStrataSummary,
};
use p1553_divisor_krylov::part2_krylov::run_part2_krylov_study;
use p1553_divisor_krylov::part3_e2e::run_part3_e2e_benchmark;

// Frozen domain seeds matching `SEEDS.json`
const SEED_A_PART1_BICOND: u64 = 0x1111_1553_2026_1223;
const SEED_AP_PART1_BICOND: u64 = 0x2222_1553_2026_1223;
const SEED_A_PART1_TT_BISECT: u64 = 0x3333_1553_2026_1223;
const SEED_AP_PART1_TT_BISECT: u64 = 0x4444_1553_2026_1223;
const SEED_A_PART2_KRYLOV: u64 = 0x5555_0056_2026_1223;
const SEED_AP_PART2_KRYLOV: u64 = 0x6666_0056_2026_1223;
const SEED_A_PART3_E2E: u64 = 0x7777_E2EE_2026_1223;
const SEED_AP_PART3_E2E: u64 = 0x8888_E2EE_2026_1223;

fn fmt_bicond_json(s: &BicondStrataSummary) -> String {
    format!(
        concat!(
            "{{\"curves_tested\":{},\"total_tuples\":{},\"pairwise_distinct_checked\":{},",
            "\"pairwise_distinct_true_relations\":{},\"pairwise_distinct_false_positives\":{},",
            "\"pairwise_distinct_false_negatives\":{},\"distinct_vertical_pair_checked\":{},",
            "\"distinct_vertical_pair_mismatches\":{},\"intermediate_tangent_checked\":{},",
            "\"intermediate_tangent_mismatches\":{},\"stratum_d1_repeated_input_nonrel\":{},",
            "\"stratum_d1_false_det_zeros\":{},\"stratum_d2_target_collision_nonrel\":{},",
            "\"stratum_d2_false_det_zeros\":{}}}"
        ),
        s.curves_tested,
        s.total_tuples,
        s.pairwise_distinct_checked,
        s.pairwise_distinct_true_relations,
        s.pairwise_distinct_false_positives,
        s.pairwise_distinct_false_negatives,
        s.distinct_vertical_pair_checked,
        s.distinct_vertical_pair_mismatches,
        s.intermediate_tangent_checked,
        s.intermediate_tangent_mismatches,
        s.stratum_d1_repeated_input_nonrel,
        s.stratum_d1_false_det_zeros,
        s.stratum_d2_target_collision_nonrel,
        s.stratum_d2_false_det_zeros
    )
}

fn main() {
    let mut out_path = PathBuf::from(
        "research/prime_field_p1553_divisor_krylov_20261223/results/measurements.json",
    );
    let args: Vec<String> = env::args().collect();
    let mut idx = 1usize;
    while idx < args.len() {
        if args[idx] == "--out" {
            assert!(idx + 1 < args.len(), "--out requires a file path");
            out_path = PathBuf::from(&args[idx + 1]);
            idx += 2;
        } else {
            panic!("unknown argument: {}", args[idx]);
        }
    }

    let t0 = Instant::now();

    // Part 1A: 48 ordinary prime-field curves x 2,500 tuples = 120,000 tuples
    let (bicond_a, bicond_ap) =
        run_part1_biconditionality_audit(SEED_A_PART1_BICOND, SEED_AP_PART1_BICOND);

    // Part 1B: Exact TT unfolding ranks across B in {6, 8, 10, 12, 14}
    let tt_cells = run_part1_tt_rank_sweep(SEED_A_PART1_TT_BISECT, SEED_AP_PART1_TT_BISECT);

    // Part 1C: Query2P1 subdeck bisection vs planted cyclic-NTT positive control across B in {8, 16, 32, 64}
    let (bisect_cells, kappa_elliptic, kappa_ntt) =
        run_part1_bisection_benchmark(SEED_A_PART1_TT_BISECT, SEED_AP_PART1_TT_BISECT);

    // Part 2: ECDLP-IDEA-056 Shared-Module Block-Krylov Two-Transition Intersection (24 curves, L in {8..48})
    let krylov_rep = run_part2_krylov_study(SEED_A_PART2_KRYLOV, SEED_AP_PART2_KRYLOV);

    // Part 3: End-to-End Cold Prime-Field ECDLP Benchmark (16b, 18b, 20b, 22b; 32 targets/rung = 512 solves)
    let e2e_rep = run_part3_e2e_benchmark(SEED_A_PART3_E2E, SEED_AP_PART3_E2E, 16);

    let elapsed_s = t0.elapsed().as_secs_f64();
    let rss_kb = peak_rss_kb();

    let total_curves_p1 = bicond_a.curves_tested + bicond_ap.curves_tested;
    let total_tuples_p1 = bicond_a.total_tuples + bicond_ap.total_tuples;
    let total_pw_distinct = bicond_a.pairwise_distinct_checked + bicond_ap.pairwise_distinct_checked;
    let total_pw_mismatches = bicond_a.pairwise_distinct_false_positives
        + bicond_a.pairwise_distinct_false_negatives
        + bicond_ap.pairwise_distinct_false_positives
        + bicond_ap.pairwise_distinct_false_negatives;

    let mut min_d4_b2_ratio = 1.0f64;
    let mut min_d6_b2_ratio = 1.0f64;
    let mut min_half_b2_ratio = 1.0f64;
    let mut postmask_mismatches = 0usize;
    for c in &tt_cells {
        let denom = (c.deck_b * c.deck_b) as f64;
        let r4 = (c.hadamard_d4_ranks[1] as f64) / denom;
        let r6 = (c.hadamard_d6_ranks[1] as f64) / denom;
        let rhalf = (c.hadamard_half_ranks[1] as f64) / denom;
        if r4 < min_d4_b2_ratio {
            min_d4_b2_ratio = r4;
        }
        if r6 < min_d6_b2_ratio {
            min_d6_b2_ratio = r6;
        }
        if rhalf < min_half_b2_ratio {
            min_half_b2_ratio = rhalf;
        }
        if c.postmask_xsmall_ranks != c.postmask_xsmall_endpoint_r_s {
            postmask_mismatches += 1;
        }
        if c.postmask_ap_ranks != c.postmask_ap_endpoint_r_s {
            postmask_mismatches += 1;
        }
    }

    // Extract 22b pooled median ops30 & wall_us
    let mut med22_p1553 = 0u64;
    let mut med22_krylov = 0u64;
    let mut med22_mitm = 0u64;
    let mut med22_rho = 0u64;
    for (name, ops, _, _) in &e2e_rep.pooled_median_ops30_by_solver_16_to_22b {
        match name.as_str() {
            "p1553_det_bisect_ic" => med22_p1553 = ops[3],
            "krylov_two_trans_ic" => med22_krylov = ops[3],
            "m5_asym_3_2_mitm" => med22_mitm = ops[3],
            "cyclefree_pollard_rho" => med22_rho = ops[3],
            _ => {}
        }
    }

    let falsifier_subquadratic_triggered = kappa_elliptic <= 1.25
        || krylov_rep.fitted_alpha_elliptic_all_l <= 1.25
        || med22_p1553 < med22_rho
        || med22_krylov < med22_rho;

    let dual_obstruction_confirmed = !falsifier_subquadratic_triggered
        && total_pw_mismatches == 0
        && postmask_mismatches == 0
        && (min_d6_b2_ratio - 1.0).abs() < 1e-12
        && (min_half_b2_ratio - 1.0).abs() < 1e-12
        && kappa_elliptic >= 2.50
        && krylov_rep.fitted_alpha_planted_control <= 1.05
        && krylov_rep.fitted_alpha_elliptic_all_l >= 1.95
        && e2e_rep.total_verified == 512
        && med22_rho < med22_mitm
        && med22_mitm < med22_p1553
        && med22_rho < med22_krylov;

    let verdict = if dual_obstruction_confirmed {
        "DUAL-OBSTRUCTION-CONFIRMED-HADAMARD-SATURATION-AND-L2-KRYLOV"
    } else if falsifier_subquadratic_triggered {
        "FALSIFIER-SUBQUADRATIC-KRYLOV-OR-SUCCINCT-QUERY2P1"
    } else {
        "INCONCLUSIVE-GATE-CHECK"
    };

    let mut json = String::with_capacity(65_536);
    let _ = writeln!(json, "{{");
    let _ = writeln!(
        json,
        "  \"experiment_id\": \"P1553-DIVISOR-KRYLOV-20261223\","
    );
    let _ = writeln!(json, "  \"verdict\": \"{verdict}\",");
    let _ = writeln!(json, "  \"elapsed_s\": {elapsed_s:.4},");
    let _ = writeln!(json, "  \"peak_rss_kb\": {rss_kb},");
    let _ = writeln!(json, "  \"summary\": {{");
    let _ = writeln!(json, "    \"part1_curves_tested\": {total_curves_p1},");
    let _ = writeln!(json, "    \"part1_total_tuples\": {total_tuples_p1},");
    let _ = writeln!(
        json,
        "    \"part1_pairwise_distinct_checked\": {total_pw_distinct},"
    );
    let _ = writeln!(
        json,
        "    \"part1_pairwise_distinct_mismatches\": {total_pw_mismatches},"
    );
    let _ = writeln!(
        json,
        "    \"hadamard_d4_b2_saturation_ratio\": {min_d4_b2_ratio:.6},"
    );
    let _ = writeln!(
        json,
        "    \"hadamard_d6_b2_saturation_ratio\": {min_d6_b2_ratio:.6},"
    );
    let _ = writeln!(
        json,
        "    \"hadamard_half_b2_saturation_ratio\": {min_half_b2_ratio:.6},"
    );
    let _ = writeln!(
        json,
        "    \"postmask_endpoint_rank_mismatches\": {postmask_mismatches},"
    );
    let _ = writeln!(
        json,
        "    \"query2p1_elliptic_query_exponent\": {kappa_elliptic:.6},"
    );
    let _ = writeln!(
        json,
        "    \"query2p1_ntt_control_query_exponent\": {kappa_ntt:.6},"
    );
    let _ = writeln!(
        json,
        "    \"idea056_phase1_witness_mismatches\": {},",
        krylov_rep.phase1_false_positives + krylov_rep.phase1_missed_witnesses
    );
    let _ = writeln!(
        json,
        "    \"idea056_planted_krylov_exponent\": {:.6},",
        krylov_rep.fitted_alpha_planted_control
    );
    let _ = writeln!(
        json,
        "    \"idea056_elliptic_krylov_exponent\": {:.6},",
        krylov_rep.fitted_alpha_elliptic_all_l
    );
    let _ = writeln!(
        json,
        "    \"idea056_elliptic_krylov_leave_largest_out\": {:.6},",
        krylov_rep.fitted_alpha_elliptic_leave_largest_out
    );
    let _ = writeln!(
        json,
        "    \"idea056_wiedemann_ops_exponent\": {:.6},",
        krylov_rep.fitted_alpha_wiedemann_ops
    );
    let _ = writeln!(
        json,
        "    \"e2e_verified_solves\": \"{}/{}\",",
        e2e_rep.total_verified, e2e_rep.total_solves
    );
    let _ = writeln!(json, "    \"e2e_22b_median_ops30_rho\": {med22_rho},");
    let _ = writeln!(
        json,
        "    \"e2e_22b_median_ops30_m5_mitm\": {med22_mitm},"
    );
    let _ = writeln!(
        json,
        "    \"e2e_22b_median_ops30_p1553_bisect\": {med22_p1553},"
    );
    let _ = writeln!(
        json,
        "    \"e2e_22b_median_ops30_krylov\": {med22_krylov},"
    );
    let _ = writeln!(
        json,
        "    \"e2e_22b_p1553_over_rho_ops30\": {:.4},",
        (med22_p1553 as f64) / (med22_rho as f64)
    );
    let _ = writeln!(
        json,
        "    \"e2e_22b_krylov_over_rho_ops30\": {:.4},",
        (med22_krylov as f64) / (med22_rho as f64)
    );
    let _ = writeln!(
        json,
        "    \"e2e_22b_mitm_over_rho_ops30\": {:.4}",
        (med22_mitm as f64) / (med22_rho as f64)
    );
    let _ = writeln!(json, "  }},");

    // Part 1 details
    let _ = writeln!(json, "  \"part1_p1553\": {{");
    let _ = writeln!(json, "    \"bicond_stream_a\": {},", fmt_bicond_json(&bicond_a));
    let _ = writeln!(
        json,
        "    \"bicond_stream_a_prime\": {},",
        fmt_bicond_json(&bicond_ap)
    );
    let _ = writeln!(json, "    \"tt_rank_cells\": [");
    for (i, c) in tt_cells.iter().enumerate() {
        let comma = if i + 1 < tt_cells.len() { "," } else { "" };
        let _ = writeln!(
            json,
            concat!(
                "      {{\"stream\":\"{}\",\"p\":{},\"r_order\":{},\"deck_b\":{},",
                "\"campaign_6way_ranks\":{:?},\"target_5way_ranks\":{:?},",
                "\"hadamard_d2_ranks\":{:?},\"hadamard_d3_ranks\":{:?},\"hadamard_d4_ranks\":{:?},\"hadamard_d6_ranks\":{:?},",
                "\"hadamard_half_ranks\":{:?},\"hadamard_fermat_ranks\":{:?},",
                "\"postmask_xsmall_ranks\":{:?},\"postmask_xsmall_endpoint_r_s\":{:?},",
                "\"postmask_xsmall_relation_count\":{},",
                "\"postmask_ap_ranks\":{:?},\"postmask_ap_endpoint_r_s\":{:?},",
                "\"postmask_ap_relation_count\":{},",
                "\"ap_sumset_size_exact\":{},\"xsmall_sumset_size_exact\":{},",
                "\"ap_blind_hits_2000\":{},\"xsmall_blind_hits_2000\":{}}}{}"
            ),
            c.stream,
            c.p,
            c.r_order,
            c.deck_b,
            c.campaign_6way_ranks,
            c.target_5way_ranks,
            c.hadamard_d2_ranks,
            c.hadamard_d3_ranks,
            c.hadamard_d4_ranks,
            c.hadamard_d6_ranks,
            c.hadamard_half_ranks,
            c.hadamard_fermat_ranks,
            c.postmask_xsmall_ranks,
            c.postmask_xsmall_endpoint_r_s,
            c.postmask_xsmall_relation_count,
            c.postmask_ap_ranks,
            c.postmask_ap_endpoint_r_s,
            c.postmask_ap_relation_count,
            c.ap_sumset_size_exact,
            c.xsmall_sumset_size_exact,
            c.ap_blind_hits_2000,
            c.xsmall_blind_hits_2000,
            comma
        );
    }
    let _ = writeln!(json, "    ],");
    let _ = writeln!(json, "    \"bisection_cells\": [");
    for (i, b) in bisect_cells.iter().enumerate() {
        let comma = if i + 1 < bisect_cells.len() { "," } else { "" };
        let _ = writeln!(
            json,
            concat!(
                "      {{\"stream\":\"{}\",\"deck_b\":{},\"max_theoretical_queries\":{},",
                "\"elliptic_verified_32\":{},\"elliptic_mean_child_queries\":{:.4},",
                "\"elliptic_build_ops30\":{},\"elliptic_mean_root_query_ops30\":{:.2},\"elliptic_mean_miss_query_ops30\":{:.2},",
                "\"elliptic_mean_full_bisect_ops30\":{:.2},",
                "\"ntt_control_verified_32\":{},\"ntt_control_mean_child_queries\":{:.4},",
                "\"ntt_control_mean_root_query_ops30\":{:.2},",
                "\"ntt_control_mean_full_bisect_ops30\":{:.2}}}{}"
            ),
            b.stream,
            b.deck_b,
            b.max_theoretical_queries,
            b.elliptic_verified_32,
            b.elliptic_mean_child_queries,
            b.elliptic_build_ops30,
            b.elliptic_mean_root_query_ops30,
            b.elliptic_mean_miss_query_ops30,
            b.elliptic_mean_full_bisect_ops30,
            b.ntt_control_verified_32,
            b.ntt_control_mean_child_queries,
            b.ntt_control_mean_root_query_ops30,
            b.ntt_control_mean_full_bisect_ops30,
            comma
        );
    }
    let _ = writeln!(json, "    ]");
    let _ = writeln!(json, "  }},");

    // Part 2 details
    let _ = writeln!(json, "  \"part2_idea056_krylov\": {{");
    let _ = writeln!(
        json,
        "    \"phase1_curves_checked\": {},",
        krylov_rep.phase1_curves_checked
    );
    let _ = writeln!(
        json,
        "    \"phase1_targets_checked\": {},",
        krylov_rep.phase1_targets_checked
    );
    let _ = writeln!(
        json,
        "    \"phase1_exhaustive_witnesses_total\": {},",
        krylov_rep.phase1_exhaustive_witnesses_total
    );
    let _ = writeln!(
        json,
        "    \"phase1_krylov_lifted_witnesses_total\": {},",
        krylov_rep.phase1_krylov_lifted_witnesses_total
    );
    let _ = writeln!(
        json,
        "    \"phase1_false_positives\": {},",
        krylov_rep.phase1_false_positives
    );
    let _ = writeln!(
        json,
        "    \"phase1_missed_witnesses\": {},",
        krylov_rep.phase1_missed_witnesses
    );
    let _ = writeln!(json, "    \"scaling_rows\": [");
    for (i, r) in krylov_rep.scaling_rows.iter().enumerate() {
        let comma = if i + 1 < krylov_rep.scaling_rows.len() {
            ","
        } else {
            ""
        };
        let _ = writeln!(
            json,
            concat!(
                "      {{\"stream\":\"{}\",\"deck_l\":{},\"curves_tested\":{},\"ambient_module_dim\":{},",
                "\"mean_elliptic_krylov_dim\":{:.4},\"min_elliptic_krylov_dim\":{},\"max_elliptic_krylov_dim\":{},",
                "\"mean_block1_iters\":{:.2},\"mean_block2_iters\":{:.2},\"mean_block4_iters\":{:.2},",
                "\"mean_wiedemann_ops30\":{:.2},\"planted_control_krylov_dim\":{},",
                "\"negative_control_spurious_roots\":{}}}{}"
            ),
            r.stream,
            r.deck_l,
            r.curves_tested,
            r.ambient_module_dim,
            r.mean_elliptic_krylov_dim,
            r.min_elliptic_krylov_dim,
            r.max_elliptic_krylov_dim,
            r.mean_block1_iters,
            r.mean_block2_iters,
            r.mean_block4_iters,
            r.mean_wiedemann_ops30,
            r.planted_control_krylov_dim,
            r.negative_control_spurious_roots,
            comma
        );
    }
    let _ = writeln!(json, "    ]");
    let _ = writeln!(json, "  }},");

    // Part 3 details
    let _ = writeln!(json, "  \"part3_e2e_ecdlp\": {{");
    let _ = writeln!(json, "    \"total_solves\": {},", e2e_rep.total_solves);
    let _ = writeln!(json, "    \"total_verified\": {},", e2e_rep.total_verified);
    let _ = writeln!(json, "    \"pooled_by_solver\": [");
    for (i, (s_name, m_ops, m_us, sl)) in e2e_rep
        .pooled_median_ops30_by_solver_16_to_22b
        .iter()
        .enumerate()
    {
        let comma = if i + 1 < e2e_rep.pooled_median_ops30_by_solver_16_to_22b.len() {
            ","
        } else {
            ""
        };
        let _ = writeln!(
            json,
            "      {{\"solver\":\"{}\",\"median_ops30_16_to_22b\":{:?},\"median_wall_us_16_to_22b\":[{:.2},{:.2},{:.2},{:.2}],\"ols_ops30_slope\":{:.6}}}{}",
            s_name, m_ops, m_us[0], m_us[1], m_us[2], m_us[3], sl, comma
        );
    }
    let _ = writeln!(json, "    ],");
    let _ = writeln!(json, "    \"cells\": [");
    for (i, c) in e2e_rep.cells.iter().enumerate() {
        let comma = if i + 1 < e2e_rep.cells.len() { "," } else { "" };
        let _ = writeln!(
            json,
            concat!(
                "      {{\"bits\":{},\"p\":{},\"r_order\":{},\"stream\":\"{}\",\"solver\":\"{}\",",
                "\"targets\":{},\"verified\":{},\"fb_size\":{},\"median_ops30\":{},\"mean_ops30\":{:.2},",
                "\"median_tb_ops30\":{},\"median_sr_ops30\":{},\"median_la_ops30\":{},",
                "\"median_wall_us\":{:.2},\"mean_wall_us\":{:.2},",
                "\"median_trials_or_steps\":{},\"median_relations\":{},\"state_bytes_est\":{}}}{}"
            ),
            c.bits,
            c.p,
            c.r_order,
            c.stream,
            c.solver,
            c.targets,
            c.verified,
            c.fb_size,
            c.median_ops30,
            c.mean_ops30,
            c.median_tb_ops30,
            c.median_sr_ops30,
            c.median_la_ops30,
            c.median_wall_us,
            c.mean_wall_us,
            c.median_trials_or_steps,
            c.median_relations,
            c.state_bytes_est,
            comma
        );
    }
    let _ = writeln!(json, "    ]");
    let _ = writeln!(json, "  }}");
    let _ = writeln!(json, "}}");

    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(&out_path, json).expect("failed to write measurements.json");
    println!(
        "Wrote {} (verdict={verdict}, elapsed={elapsed_s:.3}s, rss={rss_kb} KiB, solves={}/{})",
        out_path.display(),
        e2e_rep.total_verified,
        e2e_rep.total_solves
    );
}
