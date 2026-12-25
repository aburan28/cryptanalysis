#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use signed_gain_graph_constructor::panel1_known_label::{
    GAIN_MASTER_SEED_DEFAULT, PANEL1_RUNGS, run_calibration_fixture_827, run_panel1_sweep,
};
use signed_gain_graph_constructor::panel2_zaslavsky::{GAIN_FAMILY_NAMES, run_panel2_sweep};
use signed_gain_graph_constructor::panel3_2lp_percolation::run_panel3_sweep;

fn read_peak_rss_kb() -> u64 {
    if let Ok(status) = fs::read_to_string("/proc/self/status") {
        for line in status.lines() {
            if let Some(rest) = line.strip_prefix("VmHWM:") {
                let digits: String = rest.chars().filter(|c| c.is_ascii_digit()).collect();
                if let Ok(kb) = digits.parse::<u64>() {
                    return kb;
                }
            }
        }
    }
    0
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path = PathBuf::from("results/measurements.json");
    let mut idx = 1usize;
    while idx < args.len() {
        if args[idx] == "--out" && idx + 1 < args.len() {
            out_path = PathBuf::from(&args[idx + 1]);
            idx += 2;
        } else {
            panic!("unknown CLI argument: {}", args[idx]);
        }
    }

    let t0 = Instant::now();
    let master_seed = GAIN_MASTER_SEED_DEFAULT;

    let cal = run_calibration_fixture_827();
    assert!(cal.passed);

    let p1_rows = run_panel1_sweep(master_seed);
    let p2_rows = run_panel2_sweep(master_seed);
    let (p3_perc, p3_solve) = run_panel3_sweep(master_seed);

    let elapsed_s = t0.elapsed().as_secs_f64();
    let peak_rss_kb = read_peak_rss_kb();

    // Compute headline summary ratios across pooled Stream A + A'
    let p20_rows: Vec<_> = p1_rows.iter().filter(|r| r.bits == 20).collect();
    let p20_poly_e2e =
        p20_rows.iter().map(|r| r.poly_e2e_mean_ops30).sum::<f64>() / (p20_rows.len() as f64);
    let p20_hash_e2e =
        p20_rows.iter().map(|r| r.hash_e2e_mean_ops30).sum::<f64>() / (p20_rows.len() as f64);
    let p20_prony_e2e =
        p20_rows.iter().map(|r| r.prony_e2e_mean_ops30).sum::<f64>() / (p20_rows.len() as f64);
    let p20_bsgs_e2e =
        p20_rows.iter().map(|r| r.bsgs_e2e_mean_ops30).sum::<f64>() / (p20_rows.len() as f64);
    let p20_rho_e2e =
        p20_rows.iter().map(|r| r.rho_e2e_mean_ops30).sum::<f64>() / (p20_rows.len() as f64);
    let p20_poly_full =
        p20_rows.iter().map(|r| r.poly_full_mean_ops30).sum::<f64>() / (p20_rows.len() as f64);
    let p20_hash_full =
        p20_rows.iter().map(|r| r.hash_full_mean_ops30).sum::<f64>() / (p20_rows.len() as f64);
    let p20_bsgs_full =
        p20_rows.iter().map(|r| r.bsgs_full_mean_ops30).sum::<f64>() / (p20_rows.len() as f64);

    let p20_best_ctor_e2e = p20_poly_e2e.min(p20_hash_e2e).min(p20_prony_e2e);
    let p20_best_graph_full = p20_poly_full.min(p20_hash_full);

    // Panel 2 pooled imbalance rates across all 48 curves
    let mut p2_min_coord_rel_imbalance = 1.0f64;
    let mut p2_family_summary_json = Vec::new();
    for (f_idx, &fname) in GAIN_FAMILY_NAMES.iter().enumerate() {
        let tot_cyc: usize = p2_rows.iter().map(|r| r.families[f_idx].total_fundamental_cycles).sum();
        let diam_cyc: usize = p2_rows.iter().map(|r| r.families[f_idx].total_diamond_cycles).sum();
        let rel_cyc: usize = p2_rows.iter().map(|r| r.families[f_idx].total_relation_cycles).sum();
        let unbal_tot: usize = p2_rows.iter().map(|r| r.families[f_idx].unbalanced_total).sum();
        let unbal_diam: usize = p2_rows.iter().map(|r| r.families[f_idx].unbalanced_diamond).sum();
        let unbal_rel: usize = p2_rows.iter().map(|r| r.families[f_idx].unbalanced_relation).sum();
        let src_hits: f64 = p2_rows
            .iter()
            .map(|r| {
                r.families[f_idx].source_inversion_recall
                    * (r.families[f_idx].total_relation_cycles as f64)
            })
            .sum();
        let ov_rate = (unbal_tot as f64) / (tot_cyc.max(1) as f64);
        let dm_rate = (unbal_diam as f64) / (diam_cyc.max(1) as f64);
        let rl_rate = (unbal_rel as f64) / (rel_cyc.max(1) as f64);
        let recall = src_hits / (rel_cyc.max(1) as f64);
        if f_idx >= 1 && rl_rate < p2_min_coord_rel_imbalance {
            p2_min_coord_rel_imbalance = rl_rate;
        }
        p2_family_summary_json.push(format!(
            "      {{\"family\": \"{fname}\", \"total_cycles\": {tot_cyc}, \"diamond_cycles\": {diam_cyc}, \"relation_cycles\": {rel_cyc}, \"unbalanced_total\": {unbal_tot}, \"overall_imbalance_rate\": {ov_rate:.6}, \"diamond_imbalance_rate\": {dm_rate:.6}, \"relation_imbalance_rate\": {rl_rate:.6}, \"source_inversion_recall\": {recall:.6}}}"
        ));
    }

    // Panel 3 pooled z-score at supercritical delta = 0.60 and 22b whole-solve ratios
    let d060_cells: Vec<_> = p3_perc
        .iter()
        .filter(|c| (c.delta_target - 0.60).abs() < 1e-6)
        .collect();
    // Stouffer pooled z-score across the 8 independent stream-rung cells at delta = 0.60:
    let pooled_cyc_z = d060_cells.iter().map(|c| c.cycle_rank_rewire_z).sum::<f64>()
        / ((d060_cells.len() as f64).sqrt());
    let pooled_short_z = d060_cells.iter().map(|c| c.short_cycle_rewire_z).sum::<f64>()
        / ((d060_cells.len() as f64).sqrt());

    let p22_cells: Vec<_> = p3_solve.iter().filter(|c| c.bits == 22).collect();
    let p22_lp1_ops =
        p22_cells.iter().map(|c| c.lp1_mean_ops30).sum::<f64>() / (p22_cells.len() as f64);
    let p22_lp2_ops =
        p22_cells.iter().map(|c| c.lp2_mean_ops30).sum::<f64>() / (p22_cells.len() as f64);
    let p22_lp2_sup_ops =
        p22_cells.iter().map(|c| c.lp2_super_mean_ops30).sum::<f64>() / (p22_cells.len() as f64);
    let p22_rho_ops =
        p22_cells.iter().map(|c| c.rho_mean_ops30).sum::<f64>() / (p22_cells.len() as f64);
    let p22_nat_delta =
        p22_cells.iter().map(|c| c.lp2_mean_natural_delta).sum::<f64>() / (p22_cells.len() as f64);

    // Format clean deterministic JSON without external crates
    let mut json = String::with_capacity(65536);
    json.push_str("{\n");
    json.push_str("  \"experiment_id\": \"PRIME-SIGNED-GAIN-GRAPH-CONSTRUCTOR-20261223\",\n");
    json.push_str(&format!("  \"elapsed_s\": {elapsed_s:.4},\n"));
    json.push_str(&format!("  \"peak_rss_kb\": {peak_rss_kb},\n"));
    json.push_str("  \"calibration_fixture_827\": {\n");
    json.push_str(&format!("    \"passed\": {},\n", cal.passed));
    json.push_str(&format!("    \"checks_passed\": {},\n", cal.checks_passed));
    json.push_str(&format!("    \"poly_degree\": {},\n", cal.poly_degree));
    json.push_str(&format!("    \"coverage_size\": {},\n", cal.coverage_size));
    json.push_str(&format!("    \"index_build_ec_adds\": {},\n", cal.index_build_ec_adds));
    json.push_str(&format!("    \"coset7_usable_vertices\": {},\n", cal.coset7_usable_vertices));
    json.push_str(&format!("    \"prony_distinct_signatures\": {}\n", cal.prony_distinct_signatures));
    json.push_str("  },\n");

    json.push_str("  \"summary_metrics\": {\n");
    json.push_str(&format!("    \"panel1_total_runs\": {},\n", p1_rows.iter().map(|r| r.verified_runs).sum::<usize>()));
    json.push_str(&format!("    \"panel1_witness_parity_pairs\": {},\n", p1_rows.iter().map(|r| r.witness_parity_runs).sum::<usize>()));
    json.push_str(&format!("    \"panel1_poly_index_total_ec_adds\": {},\n", p1_rows.iter().map(|r| r.poly_index_ec_adds_sum).sum::<u64>()));
    json.push_str(&format!("    \"p20b_poly_e2e_mean_ops30\": {p20_poly_e2e:.2},\n"));
    json.push_str(&format!("    \"p20b_hash_e2e_mean_ops30\": {p20_hash_e2e:.2},\n"));
    json.push_str(&format!("    \"p20b_prony_e2e_mean_ops30\": {p20_prony_e2e:.2},\n"));
    json.push_str(&format!("    \"p20b_bsgs_e2e_mean_ops30\": {p20_bsgs_e2e:.2},\n"));
    json.push_str(&format!("    \"p20b_rho_e2e_mean_ops30\": {p20_rho_e2e:.2},\n"));
    json.push_str(&format!("    \"p20b_poly_full_label_mean_ops30\": {p20_poly_full:.2},\n"));
    json.push_str(&format!("    \"p20b_hash_full_label_mean_ops30\": {p20_hash_full:.2},\n"));
    json.push_str(&format!("    \"p20b_bsgs_full_label_mean_ops30\": {p20_bsgs_full:.2},\n"));
    json.push_str(&format!("    \"p20b_poly_over_hash_e2e_ops30\": {:.4},\n", p20_poly_e2e / p20_hash_e2e));
    json.push_str(&format!("    \"p20b_best_graph_over_multibsgs_label_ops30\": {:.4},\n", p20_best_graph_full / p20_bsgs_full));
    json.push_str(&format!("    \"p20b_best_constructor_over_rho_ops30\": {:.4},\n", p20_best_ctor_e2e / p20_rho_e2e));
    json.push_str("    \"panel2_curves_audited\": 48,\n");
    json.push_str(&format!("    \"panel2_min_coord_relation_imbalance_rate\": {p2_min_coord_rel_imbalance:.6},\n"));
    json.push_str(&format!("    \"panel3_delta060_pooled_cycle_rewire_z\": {pooled_cyc_z:.4},\n"));
    json.push_str(&format!("    \"panel3_delta060_pooled_short_cycle_rewire_z\": {pooled_short_z:.4},\n"));
    json.push_str(&format!("    \"p22b_lp1_2core_mean_ops30\": {p22_lp1_ops:.2},\n"));
    json.push_str(&format!("    \"p22b_lp2_gaingraph_mean_ops30\": {p22_lp2_ops:.2},\n"));
    json.push_str(&format!("    \"p22b_lp2_supercritical_mean_ops30\": {p22_lp2_sup_ops:.2},\n"));
    json.push_str(&format!("    \"p22b_rho_mean_ops30\": {p22_rho_ops:.2},\n"));
    json.push_str(&format!("    \"p22b_lp2_natural_delta\": {p22_nat_delta:.5},\n"));
    json.push_str(&format!("    \"p22b_2lp_over_1lp_ops30\": {:.4},\n", p22_lp2_ops / p22_lp1_ops));
    json.push_str(&format!("    \"p22b_2lp_over_rho_ops30\": {:.4}\n", p22_lp2_ops / p22_rho_ops));
    json.push_str("  },\n");

    json.push_str("  \"panel1_known_label_ladder\": [\n");
    for (idx, r) in p1_rows.iter().enumerate() {
        let comma = if idx + 1 < p1_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"r\": {}, \"ambient_b\": {}, \"stream\": \"{}\", \"domain_kind\": \"{}\", \"instances\": {}, \"verified_runs\": {}, \"witness_parity_runs\": {}, \"mean_usable_n\": {:.2}, \"poly_index_ec_adds_sum\": {}, \"hash_index_ec_adds_mean\": {:.2}, \"poly_e2e_mean_ops30\": {:.2}, \"poly_e2e_mean_wall_ns\": {:.2}, \"poly_full_mean_ops30\": {:.2}, \"hash_e2e_mean_ops30\": {:.2}, \"hash_e2e_mean_wall_ns\": {:.2}, \"hash_full_mean_ops30\": {:.2}, \"prony_e2e_mean_ops30\": {:.2}, \"prony_e2e_mean_wall_ns\": {:.2}, \"bsgs_e2e_mean_ops30\": {:.2}, \"bsgs_full_mean_ops30\": {:.2}, \"bsgs_full_mean_wall_ns\": {:.2}, \"rho_e2e_mean_ops30\": {:.2}, \"rho_e2e_mean_wall_ns\": {:.2}}}{comma}\n",
            r.bits,
            r.p,
            r.r,
            r.ambient_b,
            r.stream,
            r.domain_kind,
            r.instances,
            r.verified_runs,
            r.witness_parity_runs,
            r.mean_usable_n,
            r.poly_index_ec_adds_sum,
            r.hash_index_ec_adds_mean,
            r.poly_e2e_mean_ops30,
            r.poly_e2e_mean_wall_ns,
            r.poly_full_mean_ops30,
            r.hash_e2e_mean_ops30,
            r.hash_e2e_mean_wall_ns,
            r.hash_full_mean_ops30,
            r.prony_e2e_mean_ops30,
            r.prony_e2e_mean_wall_ns,
            r.bsgs_e2e_mean_ops30,
            r.bsgs_full_mean_ops30,
            r.bsgs_full_mean_wall_ns,
            r.rho_e2e_mean_ops30,
            r.rho_e2e_mean_wall_ns
        ));
    }
    json.push_str("  ],\n");

    json.push_str("  \"panel2_zaslavsky_pooled_families\": [\n");
    json.push_str(&p2_family_summary_json.join(",\n"));
    json.push_str("\n  ],\n");

    json.push_str("  \"panel2_zaslavsky_by_rung\": [\n");
    for (idx, row) in p2_rows.iter().enumerate() {
        let comma = if idx + 1 < p2_rows.len() { "," } else { "" };
        let fam_strs: Vec<String> = row
            .families
            .iter()
            .map(|f| {
                format!(
                    "{{\"family\": \"{}\", \"total_cycles\": {}, \"overall_imbalance_rate\": {:.6}, \"diamond_imbalance_rate\": {:.6}, \"relation_imbalance_rate\": {:.6}, \"source_inversion_recall\": {:.6}}}",
                    f.family,
                    f.total_fundamental_cycles,
                    f.overall_imbalance_rate,
                    f.diamond_imbalance_rate,
                    f.relation_imbalance_rate,
                    f.source_inversion_recall
                )
            })
            .collect();
        json.push_str(&format!(
            "    {{\"bits\": {}, \"stream\": \"{}\", \"curves_tested\": {}, \"families\": [{}]}}{comma}\n",
            row.bits,
            row.stream,
            row.curves_tested,
            fam_strs.join(", ")
        ));
    }
    json.push_str("  ],\n");

    json.push_str("  \"panel3_2lp_percolation_vs_nulls\": [\n");
    for (idx, c) in p3_perc.iter().enumerate() {
        let comma = if idx + 1 < p3_perc.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"fb_b\": {}, \"lp_l\": {}, \"stream\": \"{}\", \"delta_target\": {:.2}, \"edges_m\": {}, \"instances\": {}, \"ell_mean_core_frac\": {:.4}, \"rewire_mean_core_frac\": {:.4}, \"er_mean_core_frac\": {:.4}, \"ell_mean_cycle_rank\": {:.3}, \"rewire_mean_cycle_rank\": {:.3}, \"er_mean_cycle_rank\": {:.3}, \"cycle_rank_rewire_z\": {:.4}, \"ell_mean_short_cycles\": {:.3}, \"rewire_mean_short_cycles\": {:.3}, \"short_cycle_rewire_z\": {:.4}, \"ell_unbalanced_cycle_frac\": {:.4}, \"rewire_unbalanced_cycle_frac\": {:.4}}}{comma}\n",
            c.bits,
            c.p,
            c.fb_b,
            c.lp_l,
            c.stream,
            c.delta_target,
            c.edges_m,
            c.instances,
            c.ell_mean_core_frac,
            c.rewire_mean_core_frac,
            c.er_mean_core_frac,
            c.ell_mean_cycle_rank,
            c.rewire_mean_cycle_rank,
            c.er_mean_cycle_rank,
            c.cycle_rank_rewire_z,
            c.ell_mean_short_cycles,
            c.rewire_mean_short_cycles,
            c.short_cycle_rewire_z,
            c.ell_unbalanced_cycle_frac,
            c.rewire_unbalanced_cycle_frac
        ));
    }
    json.push_str("  ],\n");

    json.push_str("  \"panel3_whole_solve_ic\": [\n");
    for (idx, c) in p3_solve.iter().enumerate() {
        let comma = if idx + 1 < p3_solve.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"r\": {}, \"fb_b\": {}, \"lp_l\": {}, \"stream\": \"{}\", \"instances\": {}, \"verified_runs\": {}, \"lp1_mean_ops30\": {:.2}, \"lp1_mean_wall_ns\": {:.2}, \"lp1_mean_probes\": {:.2}, \"lp2_mean_ops30\": {:.2}, \"lp2_mean_wall_ns\": {:.2}, \"lp2_mean_probes\": {:.2}, \"lp2_mean_natural_delta\": {:.5}, \"lp2_super_mean_ops30\": {:.2}, \"lp2_super_mean_wall_ns\": {:.2}, \"lp2_super_mean_delta\": {:.5}, \"rho_mean_ops30\": {:.2}, \"rho_mean_wall_ns\": {:.2}}}{comma}\n",
            c.bits,
            c.p,
            c.r,
            c.fb_b,
            c.lp_l,
            c.stream,
            c.instances,
            c.verified_runs,
            c.lp1_mean_ops30,
            c.lp1_mean_wall_ns,
            c.lp1_mean_probes,
            c.lp2_mean_ops30,
            c.lp2_mean_wall_ns,
            c.lp2_mean_probes,
            c.lp2_mean_natural_delta,
            c.lp2_super_mean_ops30,
            c.lp2_super_mean_wall_ns,
            c.lp2_super_mean_delta,
            c.rho_mean_ops30,
            c.rho_mean_wall_ns
        ));
    }
    json.push_str("  ]\n");
    json.push_str("}\n");

    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("create results dir");
    }
    fs::write(&out_path, json).expect("write measurements.json");
    let _ = PANEL1_RUNGS[0].bits;
    println!(
        "Wrote {} in {:.3}s (peak RSS {} KiB): p20b poly/hash={:.2}x, best_ctor/rho={:.2}x, p22b 2LP/rho={:.2}x, rewire_z={:.3}",
        out_path.display(),
        elapsed_s,
        peak_rss_kb,
        p20_poly_e2e / p20_hash_e2e,
        p20_best_ctor_e2e / p20_rho_e2e,
        p22_lp2_ops / p22_rho_ops,
        pooled_cyc_z
    );
}

#[cfg(test)]
mod tests {
    use signed_gain_graph_constructor::panel1_known_label::{
        PANEL1_RUNGS, run_calibration_fixture_827, run_cubic_prony_4seed,
        run_paired_signed_graph_arms, run_reusable_multitarget_bsgs,
    };
    use signed_gain_graph_constructor::panel2_zaslavsky::{PANEL2_CURVES, run_panel2_sweep};
    use signed_gain_graph_constructor::panel3_2lp_percolation::{PANEL3_RUNGS, run_panel3_sweep};
    use signed_gain_graph_constructor::{AffinePoint, CurveFp, OpCounter, cyclefree_pollard_rho};

    #[test]
    fn test_calibration_fixture_827_full_parity() {
        let receipt = run_calibration_fixture_827();
        assert!(receipt.passed);
        assert_eq!(receipt.checks_passed, 10);
        assert_eq!(receipt.poly_degree, 42);
        assert_eq!(receipt.index_build_ec_adds, 0);
        assert_eq!(receipt.prony_distinct_signatures, 105);
    }

    #[test]
    fn test_all_frozen_curves_valid_and_prime_order() {
        let mut ops = OpCounter::default();
        for spec in &PANEL1_RUNGS {
            let c = CurveFp::new(spec.p, spec.a, spec.b, spec.r, spec.gx, spec.gy);
            assert_eq!((spec.p - 1) % (spec.ambient_b as u64), 0);
            assert_eq!(c.scalar_mul(spec.r, c.generator, &mut ops), AffinePoint::Infinity);
        }
        for spec in &PANEL2_CURVES {
            let c = CurveFp::new(spec.p, spec.a, spec.b, spec.r, spec.gx, spec.gy);
            assert_eq!(c.scalar_mul(spec.r, c.generator, &mut ops), AffinePoint::Infinity);
        }
        for spec in &PANEL3_RUNGS {
            let c = CurveFp::new(spec.p, spec.a, spec.b, spec.r, spec.gx, spec.gy);
            assert_eq!(c.scalar_mul(spec.r, c.generator, &mut ops), AffinePoint::Infinity);
        }
    }

    #[test]
    fn test_panel1_arms_exact_dlp_and_witness_parity_12b() {
        let spec = &PANEL1_RUNGS[0];
        let curve = CurveFp::new(spec.p, spec.a, spec.b, spec.r, spec.gx, spec.gy);
        let mut ops = OpCounter::default();
        let x_secret = 1789u64;
        let q = curve.scalar_mul(x_secret, curve.generator, &mut ops);

        let (poly_out, hash_out, parity) =
            run_paired_signed_graph_arms(spec, &curve, true, 0, q, 0x1234_5678_9ABC_DEF0, 128);
        assert!(parity);
        assert_eq!(poly_out.index_build_ec_adds, 0);
        assert_eq!(poly_out.x_recovered, x_secret);
        assert_eq!(hash_out.x_recovered, x_secret);

        let prony_out = run_cubic_prony_4seed(&curve, poly_out.usable_n, q, 0x9988_7766_5544_3322);
        assert_eq!(prony_out.x_recovered, x_secret);

        let bsgs_out = run_reusable_multitarget_bsgs(spec, &curve, true, 0, q);
        assert_eq!(bsgs_out.x_recovered, x_secret);

        let rho_out = cyclefree_pollard_rho(&curve, q, 0xCAFE_BABE_1234_5678);
        assert_eq!(rho_out.x_recovered, x_secret);
    }

    #[test]
    fn test_panel2_zaslavsky_positive_vs_coordinate_controls() {
        let rows = run_panel2_sweep(0x5169_6A19_2026_1223);
        assert_eq!(rows.len(), 8);
        for r in &rows {
            // Positive control: 0% imbalance, 100% recall
            assert_eq!(r.families[0].unbalanced_total, 0);
            assert!((r.families[0].source_inversion_recall - 1.0).abs() < 1e-12);
            // All 5 coordinate-only families: > 95% relation-cycle imbalance
            for fam in &r.families[1..] {
                assert!(fam.relation_imbalance_rate > 0.95);
            }
        }
    }

    #[test]
    fn test_panel3_percolation_and_whole_solve_smoke() {
        let (perc, solve) = run_panel3_sweep(0x5169_6A19_2026_1223);
        assert_eq!(perc.len(), 24);
        assert_eq!(solve.len(), 8);
        for s in &solve {
            assert_eq!(s.verified_runs, s.instances * 4);
            assert!(s.lp2_mean_natural_delta < 0.25);
        }
    }
}
