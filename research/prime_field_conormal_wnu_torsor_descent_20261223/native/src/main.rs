#![forbid(unsafe_code)]

//! Main measurement runner for CONORMAL-WNU-TORSOR-DESCENT-20261223.
//! Executes Panel 1 (ECDLP-IDEA-159), Panel 2 (ECDLP-IDEA-158), and Panel 3 (ECDLP-IDEA-010)
//! under the frozen SEEDS.json configuration and writes structured JSON output.

use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use conormal_wnu_torsor::panel1_idea159::{run_panel1, Panel1Config, Panel1Report};
use conormal_wnu_torsor::panel2_idea158::{run_panel2, Panel2Config, Panel2Report};
use conormal_wnu_torsor::panel3_idea010::{run_panel3, Panel3Report};

fn read_peak_rss_kb() -> u64 {
    if let Ok(status) = fs::read_to_string("/proc/self/status") {
        for line in status.lines() {
            if let Some(rest) = line.strip_prefix("VmHWM:") {
                if let Some(tok) = rest.split_whitespace().next() {
                    if let Ok(kb) = tok.parse::<u64>() {
                        return kb;
                    }
                }
            }
        }
    }
    0
}

fn format_measurements_json(
    elapsed_s: f64,
    peak_rss_kb: u64,
    p1: &Panel1Report,
    p2: &Panel2Report,
    p3: &Panel3Report,
) -> String {
    let mut s = String::with_capacity(65536);
    s.push_str("{\n");
    s.push_str("  \"experiment_id\": \"CONORMAL-WNU-TORSOR-DESCENT-20261223\",\n");
    s.push_str("  \"atlas_lead\": \"LEAD-EXO-ideas-corpus-algebraic-transforms\",\n");
    s.push_str(&format!("  \"elapsed_s\": {:.6},\n", elapsed_s));
    s.push_str(&format!("  \"peak_rss_kb\": {},\n", peak_rss_kb));

    // Panel 1: ECDLP-IDEA-159
    s.push_str("  \"panel1_idea159\": {\n");
    s.push_str(&format!(
        "    \"ordinary_curves_tested\": {},\n",
        p1.ordinary_curves_tested
    ));
    s.push_str(&format!(
        "    \"aux_2torsion_curves_tested\": {},\n",
        p1.aux_2torsion_curves_tested
    ));
    s.push_str(&format!(
        "    \"total_etale_witnesses\": {},\n",
        p1.total_etale_witnesses
    ));
    s.push_str(&format!(
        "    \"fit_generic_unit_total\": {},\n",
        p1.fit_generic_unit_total
    ));
    s.push_str(&format!(
        "    \"semaev_generic_unit_total\": {},\n",
        p1.semaev_generic_unit_total
    ));
    s.push_str(&format!(
        "    \"polar_single_nonvanishing_total\": {},\n",
        p1.polar_single_nonvanishing_total
    ));
    s.push_str(&format!(
        "    \"polar_net3_unit_total\": {},\n",
        p1.polar_net3_unit_total
    ));
    s.push_str(&format!(
        "    \"semaev_deriv_identity_mismatches\": {},\n",
        p1.semaev_deriv_identity_mismatches
    ));
    s.push_str(&format!(
        "    \"generic_etale_unit_rate\": {:.6},\n",
        p1.generic_etale_unit_rate
    ));
    s.push_str(&format!(
        "    \"total_ramified_pairs_tested\": {},\n",
        p1.total_ramified_pairs_tested
    ));
    s.push_str(&format!(
        "    \"ramified_valuation_collisions\": {},\n",
        p1.ramified_valuation_collisions
    ));
    s.push_str(&format!(
        "    \"ramified_valuation_collision_rate\": {:.6},\n",
        p1.ramified_valuation_collision_rate
    ));
    s.push_str(&format!(
        "    \"two_torsion_vanishing_checks\": {},\n",
        p1.two_torsion_vanishing_checks
    ));
    s.push_str(&format!(
        "    \"two_torsion_vanishing_hits\": {},\n",
        p1.two_torsion_vanishing_hits
    ));
    s.push_str(&format!(
        "    \"planted_toric_trials\": {},\n",
        p1.planted_toric_trials
    ));
    s.push_str(&format!(
        "    \"planted_toric_recovered\": {},\n",
        p1.planted_toric_recovered
    ));
    s.push_str(&format!(
        "    \"planted_toric_recovery_rate\": {:.6},\n",
        p1.planted_toric_recovery_rate
    ));
    s.push_str("    \"arity_rows\": [\n");
    for (i, r) in p1.arity_rows.iter().enumerate() {
        let comma = if i + 1 < p1.arity_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"stream\": \"{}\", \"m\": {}, \"curves_tested\": {}, \"etale_witnesses\": {}, \"fit_unit_count\": {}, \"semaev_unit_count\": {}, \"semaev_deriv_identity_mismatches\": {}, \"polar_single_nonvanishing\": {}, \"polar_net3_unit_count\": {}, \"ramified_witnesses\": {}, \"ramified_valuation_collisions\": {}}}{}\n",
            r.stream,
            r.m,
            r.curves_tested,
            r.etale_witnesses,
            r.fit_unit_count,
            r.semaev_unit_count,
            r.semaev_deriv_identity_mismatches,
            r.polar_single_nonvanishing,
            r.polar_net3_unit_count,
            r.ramified_witnesses,
            r.ramified_valuation_collisions,
            comma
        ));
    }
    s.push_str("    ],\n");
    s.push_str("    \"density_rows\": [\n");
    for (i, r) in p1.density_rows.iter().enumerate() {
        let comma = if i + 1 < p1.density_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"deck_b\": {}, \"mean_pair_diagonal_density\": {:.6}, \"theoretical_one_over_b\": {:.6}}}{}\n",
            r.deck_b, r.mean_pair_diagonal_density, r.theoretical_one_over_b, comma
        ));
    }
    s.push_str("    ]\n");
    s.push_str("  },\n");

    // Panel 2: ECDLP-IDEA-158
    s.push_str("  \"panel2_idea158\": {\n");
    s.push_str(&format!("    \"curves_tested\": {},\n", p2.curves_tested));
    s.push_str(&format!(
        "    \"exhaustive_curves_tested\": {},\n",
        p2.exhaustive_curves_tested
    ));
    s.push_str(&format!(
        "    \"exhaustive_elements_checked\": {},\n",
        p2.exhaustive_elements_checked
    ));
    s.push_str(&format!(
        "    \"exhaustive_window_collisions\": {},\n",
        p2.exhaustive_window_collisions
    ));
    s.push_str(&format!(
        "    \"exhaustive_6atom_mismatches\": {},\n",
        p2.exhaustive_6atom_mismatches
    ));
    s.push_str(&format!(
        "    \"sampled_orientation_trials\": {},\n",
        p2.sampled_orientation_trials
    ));
    s.push_str(&format!(
        "    \"sampled_orientation_exact\": {},\n",
        p2.sampled_orientation_exact
    ));
    s.push_str(&format!(
        "    \"add7_true_trials\": {},\n",
        p2.add7_true_trials
    ));
    s.push_str(&format!(
        "    \"add7_true_accepted\": {},\n",
        p2.add7_true_accepted
    ));
    s.push_str(&format!(
        "    \"add7_false_sign_trials\": {},\n",
        p2.add7_false_sign_trials
    ));
    s.push_str(&format!(
        "    \"add7_false_sign_rejected\": {},\n",
        p2.add7_false_sign_rejected
    ));
    s.push_str(&format!(
        "    \"kummer_4window_uniqueness_rate\": {:.6},\n",
        p2.kummer_4window_uniqueness_rate
    ));
    s.push_str(&format!(
        "    \"total_proper_subsets_checked\": {},\n",
        p2.total_proper_subsets_checked
    ));
    s.push_str(&format!(
        "    \"total_proper_subsets_failed\": {},\n",
        p2.total_proper_subsets_failed
    ));
    s.push_str(&format!(
        "    \"proper_branch_deletion_failure_rate\": {:.6},\n",
        p2.proper_branch_deletion_failure_rate
    ));
    s.push_str(&format!(
        "    \"total_planted_wnu_found\": {},\n",
        p2.total_planted_wnu_found
    ));
    s.push_str(&format!(
        "    \"total_nondeg_kummer_wnu_survivors\": {},\n",
        p2.total_nondeg_kummer_wnu_survivors
    ));
    s.push_str("    \"branch_deletion_rows\": [\n");
    for (i, r) in p2.branch_deletion_rows.iter().enumerate() {
        let comma = if i + 1 < p2.branch_deletion_rows.len() {
            ","
        } else {
            ""
        };
        s.push_str(&format!(
            "      {{\"m\": {}, \"num_branches\": {}, \"proper_nonempty_subsets\": {}, \"curves_tested\": {}, \"total_curve_subsets_checked\": {}, \"lift_invariance_failures\": {}}}{}\n",
            r.m,
            r.num_branches,
            r.proper_nonempty_subsets,
            r.curves_tested,
            r.total_curve_subsets_checked,
            r.lift_invariance_failures,
            comma
        ));
    }
    s.push_str("    ],\n");
    s.push_str("    \"wnu_rows\": [\n");
    for (i, r) in p2.wnu_rows.iter().enumerate() {
        let comma = if i + 1 < p2.wnu_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"fx_size\": {}, \"cells_tested\": {}, \"planted_wnu_found\": {}, \"planted_mean_nodes\": {:.2}, \"blind_single_slice_vacuous_wnu\": {}, \"blind_single_slice_le1_edge\": {}, \"nondeg_kummer_wnu_found\": {}, \"nondeg_kummer_mean_nodes\": {:.2}, \"oriented_lift_nonproj_affine_survivors\": {}}}{}\n",
            r.fx_size,
            r.cells_tested,
            r.planted_wnu_found,
            r.planted_mean_nodes,
            r.blind_single_slice_vacuous_wnu,
            r.blind_single_slice_le1_edge,
            r.nondeg_kummer_wnu_found,
            r.nondeg_kummer_mean_nodes,
            r.oriented_lift_nonproj_affine_survivors,
            comma
        ));
    }
    s.push_str("    ]\n");
    s.push_str("  },\n");

    // Panel 3: ECDLP-IDEA-010
    s.push_str("  \"panel3_idea010\": {\n");
    s.push_str(&format!(
        "    \"total_cold_solves\": {},\n",
        p3.total_cold_solves
    ));
    s.push_str(&format!(
        "    \"verified_cold_solves\": {},\n",
        p3.verified_cold_solves
    ));
    s.push_str(&format!(
        "    \"false_certificates\": {},\n",
        p3.false_certificates
    ));
    s.push_str(&format!(
        "    \"corrupted_negctrl_tested\": {},\n",
        p3.corrupted_negctrl_tested
    ));
    s.push_str(&format!(
        "    \"corrupted_negctrl_rejected\": {},\n",
        p3.corrupted_negctrl_rejected
    ));
    s.push_str(&format!(
        "    \"orbit_sum_cancellation_tested\": {},\n",
        p3.orbit_sum_cancellation_tested
    ));
    s.push_str(&format!(
        "    \"orbit_sum_cancellation_confirmed\": {},\n",
        p3.orbit_sum_cancellation_confirmed
    ));
    s.push_str(&format!(
        "    \"mean_d2_coset_defect\": {:.6},\n",
        p3.mean_d2_coset_defect
    ));
    s.push_str(&format!(
        "    \"mean_d7_coset_defect\": {:.6},\n",
        p3.mean_d7_coset_defect
    ));
    s.push_str(&format!(
        "    \"mean_d2_canonical_yield_ratio\": {:.6},\n",
        p3.mean_d2_canonical_yield_ratio
    ));
    s.push_str(&format!(
        "    \"mean_d7_canonical_yield_ratio\": {:.6},\n",
        p3.mean_d7_canonical_yield_ratio
    ));
    s.push_str(&format!(
        "    \"regime2_exact_yield_parity\": {:.6},\n",
        p3.regime2_exact_yield_parity
    ));
    s.push_str(&format!(
        "    \"pooled_20b_median_ops30_rho\": {},\n",
        p3.pooled_20b_median_ops30_rho
    ));
    s.push_str(&format!(
        "    \"pooled_20b_median_ops30_ablated\": {},\n",
        p3.pooled_20b_median_ops30_ablated
    ));
    s.push_str(&format!(
        "    \"pooled_20b_median_ops30_exhaustive\": {},\n",
        p3.pooled_20b_median_ops30_exhaustive
    ));
    s.push_str(&format!(
        "    \"pooled_20b_median_ops30_canonical\": {},\n",
        p3.pooled_20b_median_ops30_canonical
    ));
    s.push_str(&format!(
        "    \"pooled_20b_ablated_over_rho_ops30\": {:.4},\n",
        p3.pooled_20b_ablated_over_rho_ops30
    ));
    s.push_str(&format!(
        "    \"pooled_20b_exhaustive_over_rho_ops30\": {:.4},\n",
        p3.pooled_20b_exhaustive_over_rho_ops30
    ));
    s.push_str(&format!(
        "    \"pooled_20b_canonical_over_rho_ops30\": {:.4},\n",
        p3.pooled_20b_canonical_over_rho_ops30
    ));
    s.push_str(&format!(
        "    \"d7_20b_canonical_over_rho_ops30\": {:.4},\n",
        p3.d7_20b_canonical_over_rho_ops30
    ));
    s.push_str("    \"regime1_rows\": [\n");
    for (i, r) in p3.regime1_rows.iter().enumerate() {
        let comma = if i + 1 < p3.regime1_rows.len() {
            ","
        } else {
            ""
        };
        s.push_str(&format!(
            "      {{\"bits\": {}, \"d\": {}, \"p\": {}, \"n_order\": {}, \"b_sz\": {}, \"targets_per_arm\": {}, \"coset_defect_rate\": {:.4}, \"canonical_yield_ratio_vs_ablated\": {:.4}, \"exhaustive_yield_ratio_vs_ablated\": {:.4}, \"oracle_yield_ratio_vs_ablated\": {:.4}, \"median_ops30_rho\": {}, \"median_ops30_ablated\": {}, \"median_ops30_oracle\": {}, \"median_ops30_exhaustive\": {}, \"median_ops30_canonical\": {}, \"median_wall_us_rho\": {}, \"median_wall_us_ablated\": {}, \"median_wall_us_exhaustive\": {}, \"median_wall_us_canonical\": {}, \"stream_a_ops30_rho\": {}, \"stream_ap_ops30_rho\": {}, \"stream_a_ops30_canonical\": {}, \"stream_ap_ops30_canonical\": {}, \"stream_a_ops30_exhaustive\": {}, \"stream_ap_ops30_exhaustive\": {}}}{}\n",
            r.bits,
            r.d,
            r.p,
            r.n_order,
            r.b_sz,
            r.targets_per_arm,
            r.coset_defect_rate,
            r.canonical_yield_ratio_vs_ablated,
            r.exhaustive_yield_ratio_vs_ablated,
            r.oracle_yield_ratio_vs_ablated,
            r.median_ops30_rho,
            r.median_ops30_ablated,
            r.median_ops30_oracle,
            r.median_ops30_exhaustive,
            r.median_ops30_canonical,
            r.median_wall_us_rho,
            r.median_wall_us_ablated,
            r.median_wall_us_exhaustive,
            r.median_wall_us_canonical,
            r.stream_a_ops30_rho,
            r.stream_ap_ops30_rho,
            r.stream_a_ops30_canonical,
            r.stream_ap_ops30_canonical,
            r.stream_a_ops30_exhaustive,
            r.stream_ap_ops30_exhaustive,
            comma
        ));
    }
    s.push_str("    ],\n");
    s.push_str("    \"regime2_rows\": [\n");
    for (i, r) in p3.regime2_rows.iter().enumerate() {
        let comma = if i + 1 < p3.regime2_rows.len() {
            ","
        } else {
            ""
        };
        s.push_str(&format!(
            "      {{\"bits\": {}, \"d\": {}, \"p\": {}, \"n_order\": {}, \"b_sz\": {}, \"rational_fiber_size_all_one\": {}, \"yield_parity_ratio_vs_ablated\": {:.6}, \"median_ops30_rho\": {}, \"median_ops30_ablated\": {}, \"median_ops30_nonsplit_d_ic\": {}}}{}\n",
            r.bits,
            r.d,
            r.p,
            r.n_order,
            r.b_sz,
            r.rational_fiber_size_all_one,
            r.yield_parity_ratio_vs_ablated,
            r.median_ops30_rho,
            r.median_ops30_ablated,
            r.median_ops30_nonsplit_d_ic,
            comma
        ));
    }
    s.push_str("    ]\n");
    s.push_str("  }\n");
    s.push_str("}\n");
    s
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path = PathBuf::from("results/measurements.json");
    let mut i = 1usize;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = PathBuf::from(&args[i + 1]);
            i += 2;
        } else {
            i += 1;
        }
    }

    let t0 = Instant::now();

    let primes_10_to_18b = [1031u64, 4099, 16411, 65537, 131101, 262147];
    let p1 = run_panel1(&Panel1Config {
        primes: &primes_10_to_18b,
        curves_per_prime_per_stream: 4,
        arities: &[3, 4, 5],
        etale_per_cell: 400,
        ramified_per_cell: 200,
        planted_per_curve: 100,
        density_decks_b: &[8, 16, 32],
        seed_curve_a: 0x1111_0159_2026_1223,
        seed_curve_ap: 0x2222_0159_2026_1223,
        seed_panel_a: 0x3333_0159_2026_1223,
        seed_panel_ap: 0x4444_0159_2026_1223,
    });

    let p2 = run_panel2(&Panel2Config {
        primes: &primes_10_to_18b,
        curves_per_prime_per_stream: 4,
        exhaustive_primes: &[1031, 4099],
        sampled_trials_per_curve: 500,
        branch_arities: &[3, 4, 5],
        wnu_fx_sizes: &[4, 5, 6, 7],
        wnu_curves_per_stream: 12,
        max_backtrack_nodes: 50_000,
        seed_curve_a: 0x1111_0159_2026_1223,
        seed_curve_ap: 0x2222_0159_2026_1223,
        seed_panel_a: 0x5555_0158_2026_1223,
        seed_panel_ap: 0x6666_0158_2026_1223,
    });

    let p3 = run_panel3(
        &[12, 14, 16, 18, 20],
        &[2, 3, 4, 5, 7],
        &[20, 32, 50, 80, 128],
        4,
        &[16, 20],
        0x7777_0010_2026_1223,
        0x8888_0010_2026_1223,
    );

    let elapsed_s = t0.elapsed().as_secs_f64();
    let peak_rss_kb = read_peak_rss_kb();

    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    let json = format_measurements_json(elapsed_s, peak_rss_kb, &p1, &p2, &p3);
    fs::write(&out_path, json).expect("failed to write measurements.json");
    println!(
        "CONORMAL-WNU-TORSOR-DESCENT-20261223 completed in {:.3}s (peak RSS {} KiB): IDEA-159 unit_rate={:.4}, IDEA-158 wnu_survivors={}/{}, IDEA-010 solves={}/{} (20b d=7 canonical/rho={:.2}x)",
        elapsed_s,
        peak_rss_kb,
        p1.generic_etale_unit_rate,
        p2.total_nondeg_kummer_wnu_survivors,
        p2.total_planted_wnu_found,
        p3.verified_cold_solves,
        p3.total_cold_solves,
        p3.d7_20b_canonical_over_rho_ops30
    );
}
