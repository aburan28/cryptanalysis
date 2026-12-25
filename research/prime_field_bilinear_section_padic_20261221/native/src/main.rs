#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::time::Instant;

use bilinear_padic_audit::fp::{cartier_defect_fast, exact_lagrange_degree_fp, precompute_curve_f_half, AffinePoint};
use bilinear_padic_audit::part_a::{
    build_arm_system, run_msolve_system_with_timeout, run_part_a_experiment, sample_cell_targets,
    select_calibration_fixture, ArmA, PartASummary,
};
use bilinear_padic_audit::part_b::{run_part_b_experiment, select_20_ordinary_curves, PartBSummary};
use bilinear_padic_audit::rng::SplitMix64;

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() >= 2 && args[1] == "--otto-part-a" {
        let arm_name = arg_value(&args, "--arm").expect("missing --arm");
        run_otto_part_a(&arm_name);
        return;
    }
    if args.len() >= 2 && args[1] == "--otto-part-b" {
        let arm_name = arg_value(&args, "--arm").expect("missing --arm");
        run_otto_part_b(&arm_name);
        return;
    }
    if args.len() >= 2 && args[1] == "--full-experiment" {
        let out_path = arg_value(&args, "--out").unwrap_or_else(|| "results-summary.json".to_string());
        let t0 = Instant::now();
        let part_a = run_part_a_experiment();
        let part_b = run_part_b_experiment();
        let total_ms = t0.elapsed().as_millis() as u64;
        let json = render_full_json(&part_a, &part_b, total_ms);
        fs::write(&out_path, &json).expect("failed writing results-summary.json");
        println!(
            "BILINEAR-PADIC-20261221 complete in {} ms -> {} (Part A completed parity {}/{}, 3-arm {}/{}, Part B pts {}, falsifier={})",
            total_ms,
            out_path,
            part_a.total_completed_oracle_matches,
            part_a.total_completed_runs,
            part_a.total_all_three_agreed_targets,
            part_a.total_all_three_completed_targets,
            part_b.total_points_evaluated,
            part_a.falsifier_part_a_fired || part_b.falsifier_part_b_fired
        );
        return;
    }
    eprintln!("Usage: bilinear-padic-audit --full-experiment --out <path> | --otto-part-a --arm <arm> | --otto-part-b --arm <arm>");
    std::process::exit(2);
}

fn arg_value(args: &[String], key: &str) -> Option<String> {
    args.windows(2).find(|w| w[0] == key).map(|w| w[1].clone())
}

/// Otto Hypothesis 1 instrument: for a given `OTTO_SEED`, evaluates the 4-point `B in {7,13,19,25}`
/// ladder on `m = 3` (1 SAT + 1 UNSAT target per B drawn from `OTTO_SEED`), writing integer metrics
/// (`log_col_slope_ppm`, `total_f4_cols`, `d_wall_sum`, `sat_unsat_correct`) to `OTTO_METRICS`.
fn run_otto_part_a(arm_name: &str) {
    let seed: u64 = env::var("OTTO_SEED")
        .expect("OTTO_SEED not set")
        .parse()
        .expect("invalid OTTO_SEED");
    let metrics_path = env::var("OTTO_METRICS").expect("OTTO_METRICS not set");

    let arm = match arm_name {
        "det_semaev" | "aa" => ArmA::DetSemaev,
        "bilinear_section" => ArmA::BilinearSection,
        "shared_norm_circuit" => ArmA::SharedNormCircuit,
        other => panic!("unknown Otto Part A arm: {other}"),
    };

    let bs = [7u64, 13, 19, 25];
    let mut ln_cols = Vec::with_capacity(4);
    let mut total_cols = 0u64;
    let mut d_wall_sum = 0u64;
    let mut correct = 0u64;

    for &b_deg in &bs {
        let fix = select_calibration_fixture(b_deg);
        let (cases, _, _) = sample_cell_targets(&fix, 3, seed);
        // 1 SAT (cases[0]) + 1 UNSAT (cases[10]) paired on seed
        let mut cell_cols = 0u64;
        for &idx in &[0usize, 10usize] {
            let tc = &cases[idx];
            let sys = build_arm_system(&fix.curve, 3, b_deg, tc.target, arm);
            let met = run_msolve_system_with_timeout(
                &sys,
                &format!("otto_s{seed}_B{b_deg}_{idx}_{arm_name}"),
                5,
            );
            if !met.timed_out && met.is_sat == tc.is_sat {
                correct += 1;
            }
            cell_cols += met.max_f4_cols;
            total_cols += met.max_f4_cols;
            d_wall_sum += met.d_wall as u64;
        }
        let mean_c = (cell_cols as f64) / 2.0;
        ln_cols.push(mean_c.max(1.0).ln());
    }
    let slope = bilinear_padic_audit::part_a::ols_slope(&[7.0, 13.0, 19.0, 25.0], &ln_cols);
    let slope_ppm = (slope * 1_000_000.0).round() as i64;
    assert!(slope_ppm > 0);
    let payload = format!(
        "{{\"log_col_slope_ppm\":{slope_ppm},\"total_f4_cols\":{total_cols},\"d_wall_sum\":{d_wall_sum},\"sat_unsat_correct\":{correct}}}\n"
    );
    fs::write(&metrics_path, &payload).expect("failed writing OTTO_METRICS");
    print!("{payload}");
}

/// Otto Hypothesis 2 instrument: for a given `OTTO_SEED`, samples a deterministic subset of curves
/// from the 20-curve ordinary panel and compares `k -> delta([k]G)` interpolation degree ppm (`deg * 10^6 / (N - 2)`)
/// against a random-permutation degree baseline (`perm_null_baseline`) and `aa` control.
fn run_otto_part_b(arm_name: &str) {
    let seed: u64 = env::var("OTTO_SEED")
        .expect("OTTO_SEED not set")
        .parse()
        .expect("invalid OTTO_SEED");
    let metrics_path = env::var("OTTO_METRICS").expect("OTTO_METRICS not set");

    let panel = select_20_ordinary_curves();
    let mut rng = SplitMix64::from_key("otto_part_b", "curve_subset", seed, 0);
    let mut idxs: Vec<usize> = (0..panel.len()).collect();
    rng.shuffle(&mut idxs);

    let mut deg_ratio_ppm_sum = 0u64;
    for &c_idx in idxs.iter().take(5) {
        let (_, curve) = &panel[c_idx];
        let p = curve.p;
        let n = curve.order;
        let (_, f_half) = precompute_curve_f_half(curve);
        let g = AffinePoint::Pt(curve.gen.0, curve.gen.1);
        let mut cur = AffinePoint::Infinity;
        let mut ks = Vec::with_capacity((n - 1) as usize);
        let mut deltas = Vec::with_capacity((n - 1) as usize);
        for k in 1..n {
            cur = curve.add(cur, g);
            if let AffinePoint::Pt(x, y) = cur {
                ks.push(k);
                deltas.push(cartier_defect_fast(curve, &f_half, (x, y)));
            }
        }
        let deg = match arm_name {
            "perm_null_baseline" | "aa" => {
                let mut prng = SplitMix64::from_key("otto_perm_null", &format!("c{c_idx}"), seed, 0);
                let mut shuffled = deltas.clone();
                prng.shuffle(&mut shuffled);
                exact_lagrange_degree_fp(&ks, &shuffled, p)
            }
            "ordinary_cartier" => exact_lagrange_degree_fp(&ks, &deltas, p),
            other => panic!("unknown Otto Part B arm: {other}"),
        };
        let ratio_ppm = ((deg as u128) * 1_000_000) / ((n as u128) - 2);
        deg_ratio_ppm_sum += ratio_ppm as u64;
    }
    let mean_deg_ppm = deg_ratio_ppm_sum / 5;
    let payload = format!("{{\"mean_deg_ratio_ppm\":{mean_deg_ppm}}}\n");
    fs::write(&metrics_path, &payload).expect("failed writing OTTO_METRICS");
    print!("{payload}");
}

fn render_full_json(a: &PartASummary, b: &PartBSummary, total_wall_ms: u64) -> String {
    let mut out = String::with_capacity(32768);
    out.push_str("{\n");
    out.push_str("  \"study_id\": \"BILINEAR-SECTION-AND-PADIC-COHOMOLOGY-20261221\",\n");
    out.push_str(&format!("  \"total_wall_ms\": {total_wall_ms},\n"));
    out.push_str(&format!(
        "  \"falsifier_fired\": {},\n",
        a.falsifier_part_a_fired || b.falsifier_part_b_fired
    ));

    // Part A
    out.push_str("  \"part_a\": {\n");
    out.push_str(&format!("    \"total_msolve_runs\": {},\n", a.total_msolve_runs));
    out.push_str(&format!("    \"total_completed_runs\": {},\n", a.total_completed_runs));
    out.push_str(&format!("    \"total_censored_runs\": {},\n", a.total_censored_runs));
    out.push_str(&format!(
        "    \"total_completed_oracle_matches\": {},\n",
        a.total_completed_oracle_matches
    ));
    out.push_str(&format!(
        "    \"total_all_three_completed_targets\": {},\n",
        a.total_all_three_completed_targets
    ));
    out.push_str(&format!(
        "    \"total_all_three_agreed_targets\": {},\n",
        a.total_all_three_agreed_targets
    ));
    out.push_str(&format!("    \"total_paired_targets\": {},\n", a.total_paired_targets));
    out.push_str(&format!(
        "    \"planted_witness_eval_checks\": {},\n",
        a.planted_witness_eval_checks
    ));
    out.push_str(&format!("    \"falsifier_part_a_fired\": {},\n", a.falsifier_part_a_fired));

    out.push_str("    \"slopes_m3\": {\n");
    for (idx, (arm, &(ds, lcs))) in a.slopes_m3.iter().enumerate() {
        let comma = if idx + 1 < a.slopes_m3.len() { "," } else { "" };
        out.push_str(&format!(
            "      \"{arm}\": {{\"d_wall_per_b\": {ds:.6}, \"ln_cols_per_b\": {lcs:.6}}}{comma}\n"
        ));
    }
    out.push_str("    },\n");

    out.push_str("    \"slopes_m4\": {\n");
    for (idx, (arm, &(ds, lcs))) in a.slopes_m4.iter().enumerate() {
        let comma = if idx + 1 < a.slopes_m4.len() { "," } else { "" };
        out.push_str(&format!(
            "      \"{arm}\": {{\"d_wall_per_b\": {ds:.6}, \"ln_cols_per_b\": {lcs:.6}}}{comma}\n"
        ));
    }
    out.push_str("    },\n");

    out.push_str("    \"cells\": [\n");
    for (ci, cell) in a.cells.iter().enumerate() {
        let c_comma = if ci + 1 < a.cells.len() { "," } else { "" };
        out.push_str("      {\n");
        out.push_str(&format!("        \"m\": {},\n", cell.m));
        out.push_str(&format!("        \"B\": {},\n", cell.b_deg));
        out.push_str(&format!("        \"p\": {},\n", cell.p));
        out.push_str(&format!("        \"curve_b\": {},\n", cell.curve_b));
        out.push_str(&format!("        \"curve_order\": {},\n", cell.curve_order));
        out.push_str(&format!(
            "        \"mu_b_abscissae_on_curve\": {},\n",
            cell.mu_b_abscissae_on_curve
        ));
        out.push_str(&format!("        \"sat_pool_size\": {},\n", cell.sat_pool_size));
        out.push_str(&format!("        \"unsat_pool_size\": {},\n", cell.unsat_pool_size));
        out.push_str(&format!("        \"rho_mean_group_ops\": {:.2},\n", cell.rho_mean_group_ops));
        out.push_str(&format!("        \"rho_mean_fp_muls\": {:.2},\n", cell.rho_mean_fp_muls));
        out.push_str(&format!(
            "        \"completed_oracle_matches\": {},\n",
            cell.completed_oracle_matches
        ));
        out.push_str(&format!("        \"completed_arm_runs\": {},\n", cell.completed_arm_runs));
        out.push_str(&format!(
            "        \"all_three_completed_targets\": {},\n",
            cell.all_three_completed_targets
        ));
        out.push_str(&format!(
            "        \"all_three_agreed_targets\": {},\n",
            cell.all_three_agreed_targets
        ));
        out.push_str(&format!("        \"total_targets\": {},\n", cell.total_targets));
        out.push_str("        \"arms\": [\n");
        for (ai, st) in cell.arms.iter().enumerate() {
            let a_comma = if ai + 1 < cell.arms.len() { "," } else { "" };
            out.push_str(&format!(
                "          {{\"arm\": \"{}\", \"nvars\": {}, \"neqs\": {}, \"max_input_deg\": {}, \"completed_runs\": {}, \"censored_runs\": {}, \"sat_accepted\": {}, \"unsat_rejected\": {}, \"oracle_agreements_on_completed\": {}, \"d_wall_min\": {}, \"d_wall_max\": {}, \"d_wall_mean\": {:.2}, \"max_cols_mean\": {:.1}, \"max_cols_sat_mean\": {:.1}, \"max_cols_unsat_mean\": {:.1}, \"max_cols_peak\": {}, \"wall_us_mean\": {:.1}, \"wall_us_median\": {}}}{a_comma}\n",
                st.arm,
                st.nvars,
                st.neqs,
                st.max_input_deg,
                st.completed_runs,
                st.censored_runs,
                st.sat_accepted,
                st.unsat_rejected,
                st.oracle_agreements_on_completed,
                st.d_wall_min,
                st.d_wall_max,
                st.d_wall_mean,
                st.max_cols_mean,
                st.max_cols_sat_mean,
                st.max_cols_unsat_mean,
                st.max_cols_peak,
                st.wall_us_mean,
                st.wall_us_median
            ));
        }
        out.push_str("        ]\n");
        out.push_str(&format!("      }}{c_comma}\n"));
    }
    out.push_str("    ]\n");
    out.push_str("  },\n");

    // Part B
    out.push_str("  \"part_b\": {\n");
    out.push_str(&format!(
        "    \"total_points_evaluated\": {},\n",
        b.total_points_evaluated
    ));
    out.push_str(&format!(
        "    \"total_canonical_height_zero\": {},\n",
        b.total_canonical_height_zero
    ));
    out.push_str(&format!("    \"total_quad_pairs_ok\": {},\n", b.total_quad_pairs_ok));
    out.push_str(&format!(
        "    \"total_quad_pairs_tested\": {},\n",
        b.total_quad_pairs_tested
    ));
    out.push_str(&format!("    \"total_ward_pairs_ok\": {},\n", b.total_ward_pairs_ok));
    out.push_str(&format!(
        "    \"total_coleman_matches\": {},\n",
        b.total_coleman_matches
    ));
    out.push_str(&format!("    \"total_coleman_tested\": {},\n", b.total_coleman_tested));
    out.push_str(&format!(
        "    \"total_cartier_cnat_matches\": {},\n",
        b.total_cartier_cnat_matches
    ));
    out.push_str(&format!(
        "    \"min_deg_ratio_over_n\": {:.6},\n",
        b.min_deg_ratio_over_n
    ));
    out.push_str(&format!(
        "    \"min_deg_margin_from_nm3\": {},\n",
        b.min_deg_margin_from_nm3
    ));
    out.push_str(&format!("    \"falsifier_part_b_fired\": {},\n", b.falsifier_part_b_fired));
    out.push_str(&format!(
        "    \"smart_anomalous_control\": {{\"p\": {}, \"a\": {}, \"b\": {}, \"order\": {}, \"deg_cartier_delta_fp\": {}, \"deg_smart_log_fp\": {}, \"dlp_recovered\": {}, \"dlp_total\": {}}},\n",
        b.smart_control.p,
        b.smart_control.a,
        b.smart_control.b,
        b.smart_control.order,
        b.smart_control.deg_cartier_delta_fp,
        b.smart_control.deg_smart_log_fp,
        b.smart_control.dlp_recovered,
        b.smart_control.dlp_total
    ));
    out.push_str("    \"curves\": [\n");
    for (ci, cr) in b.curves.iter().enumerate() {
        let comma = if ci + 1 < b.curves.len() { "," } else { "" };
        out.push_str(&format!(
            "      {{\"id\": \"{}\", \"family\": \"{}\", \"p\": {}, \"a\": {}, \"b\": {}, \"order\": {}, \"hasse_ap_ok\": {}, \"kedlaya_trace_det_ok\": {}, \"torsion_lifts_checked\": {}, \"canonical_height_zero_count\": {}, \"quad_scaling_pairs_ok\": {}, \"ward_eds_discrepancy_pairs_ok\": {}, \"coleman_enat_matches\": {}, \"coleman_enat_tested\": {}, \"cartier_enat_exact_matches\": {}, \"deg_lambda_noncanon_fp\": {}, \"deg_ward_eds_fp\": {}, \"deg_cnat_fp\": {}, \"deg_cartier_delta_fp\": {}, \"mi_cartier_bits\": {:.6}, \"mi_perm_null_p99_bits\": {:.6}}}{comma}\n",
            cr.id,
            cr.family,
            cr.p,
            cr.a,
            cr.b,
            cr.order,
            cr.hasse_ap_ok,
            cr.kedlaya_trace_det_ok,
            cr.torsion_lifts_checked,
            cr.canonical_height_zero_count,
            cr.quad_scaling_pairs_ok,
            cr.ward_eds_discrepancy_pairs_ok,
            cr.coleman_enat_matches,
            cr.coleman_enat_tested,
            cr.cartier_enat_exact_matches,
            cr.deg_lambda_noncanon_fp,
            cr.deg_ward_eds_fp,
            cr.deg_cnat_fp,
            cr.deg_cartier_delta_fp,
            cr.mi_cartier_bits,
            cr.mi_perm_null_p99_bits
        ));
    }
    out.push_str("    ]\n");
    out.push_str("  }\n");
    out.push_str("}\n");
    out
}
