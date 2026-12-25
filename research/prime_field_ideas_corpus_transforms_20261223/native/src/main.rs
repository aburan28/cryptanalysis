#![forbid(unsafe_code)]
//! Four-panel zero-dependency deterministic preflight suite for IDEAS-CORPUS-TRANSFORMS-20261223
//! (`LEAD-EXO-ideas-corpus-algebraic-transforms`: `ECDLP-IDEA-050`, `ECDLP-IDEA-006`,
//! `ECDLP-IDEA-059`, and `ECDLP-IDEA-434`).

pub mod fp_ec;
pub mod panel_a_matchgate;
pub mod panel_b_elliptic_net;
pub mod panel_c_cremona;
pub mod panel_d_isogeny_yield;

use std::env;
use std::fmt::Write as FmtWrite;
use std::fs;
use std::path::Path;
use std::time::Instant;

use fp_ec::OlsFit;
use panel_a_matchgate::run_panel_a;
use panel_b_elliptic_net::run_panel_b;
use panel_c_cremona::run_panel_c;
use panel_d_isogeny_yield::run_panel_d;

fn peak_rss_kb() -> u64 {
    if let Ok(status) = fs::read_to_string("/proc/self/status") {
        for line in status.lines() {
            if let Some(rest) = line.strip_prefix("VmHWM:") {
                let digits: String = rest.chars().filter(|c| c.is_ascii_digit()).collect();
                if let Ok(val) = digits.parse::<u64>() {
                    return val;
                }
            }
        }
    }
    0
}

fn write_ols_json(out: &mut String, indent: &str, fit: &OlsFit) {
    let _ = writeln!(out, "{{");
    let _ = writeln!(out, "{indent}  \"slope\": {:.6},", fit.slope);
    let _ = writeln!(out, "{indent}  \"intercept\": {:.6},", fit.intercept);
    let _ = writeln!(out, "{indent}  \"se_slope\": {:.6},", fit.se_slope);
    let _ = writeln!(out, "{indent}  \"ci95_low\": {:.6},", fit.ci95_low);
    let _ = writeln!(out, "{indent}  \"ci95_high\": {:.6},", fit.ci95_high);
    let _ = writeln!(out, "{indent}  \"r2\": {:.6},", fit.r2);
    let _ = writeln!(
        out,
        "{indent}  \"leave_largest_out_slope\": {:.6}",
        fit.leave_largest_out_slope
    );
    let _ = write!(out, "{indent}}}");
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path = String::from("results/measurements.json");
    let mut i = 1usize;
    for _ in 0..args.len() {
        if i >= args.len() {
            break;
        }
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = args[i + 1].clone();
            i += 2;
        } else {
            i += 1;
        }
    }

    let t0 = Instant::now();
    let (pa, pb, pc, pd) = std::thread::scope(|s| {
        let ha = s.spawn(run_panel_a);
        let hb = s.spawn(run_panel_b);
        let hc = s.spawn(run_panel_c);
        let hd = s.spawn(run_panel_d);
        (
            ha.join().unwrap(),
            hb.join().unwrap(),
            hc.join().unwrap(),
            hd.join().unwrap(),
        )
    });
    let elapsed_s = t0.elapsed().as_secs_f64();
    let rss_kb = peak_rss_kb();

    // Enforce all frozen validity invariants!
    assert_eq!(
        pa.planted_mg_pass_count, pa.total_curves,
        "Panel A planted matchgate positive control must pass 100%"
    );
    assert_eq!(
        pa.planted_mg_self_reduction_count, pa.total_curves,
        "Panel A Pfaffian self-reduction must pass 100%"
    );
    assert_eq!(
        pb.planted_lrs_shift_recoveries, pb.total_curves,
        "Panel B planted r*=4 LRS shift recovery must pass 100%"
    );
    assert_eq!(
        pb.withheld_prediction_passes, pb.total_curves,
        "Panel B withheld BM prediction must pass 100%"
    );
    assert_eq!(
        pb.projective_gauge_passes, pb.total_curves,
        "Panel B projective gauge invariance must pass 100%"
    );
    assert_eq!(
        pc.torus_witness_mismatches, 0,
        "Panel C open-torus witness conservation must have 0 mismatches"
    );
    assert_eq!(
        pc.bkk_bijection_passes, pc.total_curves,
        "Panel C BKK positive control must pass 100%"
    );
    assert!(
        pd.max_weierstrass_iso_drift < 1e-12,
        "Panel D Weierstrass isomorphism drift must be 0"
    );
    assert_eq!(
        pd.verified_ecdlp_solves, pd.expected_ecdlp_solves,
        "Panel D all 48 cold ECDLP solves must verify [k]G_0 == Q_0"
    );

    let all_four_falsified = (pa.elliptic_spinor_violation_count == pa.total_curves)
        && pb.falsification_gate_triggered
        && (pc.min_saturated_mv_ratio >= 1.0 - 1e-12)
        && (pd.yield_spread_vs_p_fit.slope <= 0.05)
        && (pd.mean_cold_velu_over_rho_18b_ratio > 1.0);

    let verdict = if all_four_falsified {
        "ALL-FOUR-CORPUS-HYPOTHESES-FALSIFIED-NULL-INVARIANTS-CONFIRMED"
    } else {
        "CANDIDATE-SUBRHO-SURVIVOR-REQUIRES-PROMOTION-AUDIT"
    };

    let mut json = String::with_capacity(65536);
    let _ = writeln!(json, "{{");
    let _ = writeln!(
        json,
        "  \"experiment_id\": \"IDEAS-CORPUS-TRANSFORMS-20261223\","
    );
    let _ = writeln!(
        json,
        "  \"atlas_lead\": \"LEAD-EXO-ideas-corpus-algebraic-transforms\","
    );
    let _ = writeln!(json, "  \"verdict\": \"{verdict}\",");
    let _ = writeln!(json, "  \"all_four_hypotheses_falsified\": {all_four_falsified},");
    let _ = writeln!(json, "  \"elapsed_s\": {elapsed_s:.4},");
    let _ = writeln!(json, "  \"peak_rss_kb\": {rss_kb},");

    // Panel A JSON
    let _ = writeln!(json, "  \"panel_a_idea_050\": {{");
    let _ = writeln!(json, "    \"hypothesis_id\": \"ECDLP-IDEA-050\",");
    let _ = writeln!(json, "    \"total_curves\": {},", pa.total_curves);
    let _ = writeln!(
        json,
        "    \"elliptic_spinor_violation_count\": {},",
        pa.elliptic_spinor_violation_count
    );
    let _ = writeln!(
        json,
        "    \"elliptic_spinor_violation_rate\": {:.6},",
        pa.elliptic_spinor_violation_rate
    );
    let _ = writeln!(
        json,
        "    \"planted_mg_pass_count\": {},",
        pa.planted_mg_pass_count
    );
    let _ = writeln!(
        json,
        "    \"planted_mg_pass_rate\": {:.6},",
        pa.planted_mg_pass_rate
    );
    let _ = writeln!(
        json,
        "    \"planted_mg_self_reduction_count\": {},",
        pa.planted_mg_self_reduction_count
    );
    let _ = writeln!(
        json,
        "    \"random_ctrl_violation_count\": {},",
        pa.random_ctrl_violation_count
    );
    let _ = write!(json, "    \"balanced_width_fit\": ");
    write_ols_json(&mut json, "    ", &pa.balanced_width_fit);
    let _ = writeln!(json, ",");
    let _ = writeln!(json, "    \"exhaustive_gl2_audits\": [");
    for (idx, aud) in pa.exhaustive_gl2_audits.iter().enumerate() {
        let comma = if idx + 1 < pa.exhaustive_gl2_audits.len() {
            ","
        } else {
            ""
        };
        let _ = writeln!(
            json,
            "      {{\"q\": {}, \"total_projective_gl2_4_bases\": {}, \"planted_mg_valid_bases\": {}, \"dicke2_elliptic_valid_bases\": {}, \"asym3_elliptic_valid_bases\": {}}}{comma}",
            aud.q,
            aud.total_projective_gl2_4_bases,
            aud.planted_mg_valid_bases,
            aud.dicke2_elliptic_valid_bases,
            aud.asym3_elliptic_valid_bases
        );
    }
    let _ = writeln!(json, "    ],");
    let _ = writeln!(json, "    \"rung_rows\": [");
    for (idx, r) in pa.rung_rows.iter().enumerate() {
        let comma = if idx + 1 < pa.rung_rows.len() { "," } else { "" };
        let _ = writeln!(
            json,
            "      {{\"bits\": {}, \"stream\": \"{}\", \"curves\": {}, \"mean_p\": {:.2}, \"mean_n\": {:.2}, \"mean_fb_size\": {:.2}, \"elliptic_spinor_orbit_violations\": {}, \"elliptic_raw_gp_or_parity_violations\": {}, \"planted_mg_spinor_pass\": {}, \"planted_mg_self_reduction_pass\": {}, \"random_ctrl_spinor_violations\": {}, \"mean_balanced_relation_rank\": {:.3}}}{comma}",
            r.bits,
            r.stream,
            r.curves,
            r.mean_p,
            r.mean_n,
            r.mean_fb_size,
            r.elliptic_spinor_orbit_violations,
            r.elliptic_raw_gp_or_parity_violations,
            r.planted_mg_spinor_pass,
            r.planted_mg_self_reduction_pass,
            r.random_ctrl_spinor_violations,
            r.mean_balanced_relation_rank
        );
    }
    let _ = writeln!(json, "    ]");
    let _ = writeln!(json, "  }},");

    // Panel B JSON
    let _ = writeln!(json, "  \"panel_b_idea_006\": {{");
    let _ = writeln!(json, "    \"hypothesis_id\": \"ECDLP-IDEA-006\",");
    let _ = writeln!(json, "    \"total_curves\": {},", pb.total_curves);
    let _ = writeln!(
        json,
        "    \"falsification_gate_triggered\": {},",
        pb.falsification_gate_triggered
    );
    let _ = writeln!(
        json,
        "    \"planted_lrs_mean_order\": {:.6},",
        pb.planted_lrs_mean_order
    );
    let _ = writeln!(
        json,
        "    \"planted_lrs_shift_recoveries\": {},",
        pb.planted_lrs_shift_recoveries
    );
    let _ = writeln!(
        json,
        "    \"withheld_prediction_passes\": {},",
        pb.withheld_prediction_passes
    );
    let _ = writeln!(
        json,
        "    \"projective_gauge_passes\": {},",
        pb.projective_gauge_passes
    );
    let _ = writeln!(
        json,
        "    \"hankel_window_full_rank_passes\": {},",
        pb.hankel_window_full_rank_passes
    );
    let _ = write!(json, "    \"net_ratio_slope_fit\": ");
    write_ols_json(&mut json, "    ", &pb.net_ratio_slope_fit);
    let _ = writeln!(json, ",");
    let _ = write!(json, "    \"ordinate_slope_fit\": ");
    write_ols_json(&mut json, "    ", &pb.ordinate_slope_fit);
    let _ = writeln!(json, ",");
    let _ = write!(json, "    \"random_ctrl_slope_fit\": ");
    write_ols_json(&mut json, "    ", &pb.random_ctrl_slope_fit);
    let _ = writeln!(json, ",");
    let _ = writeln!(json, "    \"rung_rows\": [");
    for (idx, r) in pb.rung_rows.iter().enumerate() {
        let comma = if idx + 1 < pb.rung_rows.len() { "," } else { "" };
        let _ = writeln!(
            json,
            "      {{\"bits\": {}, \"stream\": \"{}\", \"curves\": {}, \"mean_p\": {:.2}, \"mean_n\": {:.2}, \"mean_net_ratio_r_star\": {:.3}, \"mean_net_ratio_over_n\": {:.6}, \"mean_ordinate_r_star\": {:.3}, \"mean_random_period_n_r_star\": {:.3}, \"mean_planted_lrs_r_star\": {:.2}, \"planted_lrs_exact_shift_recoveries\": {}, \"withheld_prediction_passes\": {}, \"projective_gauge_zero_drift_passes\": {}, \"hankel_window_full_rank_passes\": {}}}{comma}",
            r.bits,
            r.stream,
            r.curves,
            r.mean_p,
            r.mean_n,
            r.mean_net_ratio_r_star,
            r.mean_net_ratio_over_n,
            r.mean_ordinate_r_star,
            r.mean_random_period_n_r_star,
            r.mean_planted_lrs_r_star,
            r.planted_lrs_exact_shift_recoveries,
            r.withheld_prediction_passes,
            r.projective_gauge_zero_drift_passes,
            r.hankel_window_full_rank_passes
        );
    }
    let _ = writeln!(json, "    ]");
    let _ = writeln!(json, "  }},");

    // Panel C JSON
    let _ = writeln!(json, "  \"panel_c_idea_059\": {{");
    let _ = writeln!(json, "    \"hypothesis_id\": \"ECDLP-IDEA-059\",");
    let _ = writeln!(json, "    \"total_curves\": {},", pc.total_curves);
    let _ = writeln!(
        json,
        "    \"min_saturated_mv_ratio\": {:.6},",
        pc.min_saturated_mv_ratio
    );
    let _ = writeln!(
        json,
        "    \"mean_mv2_inv_ratio\": {:.6},",
        pc.mean_mv2_inv_ratio
    );
    let _ = writeln!(
        json,
        "    \"mean_mv2_dj_ratio\": {:.6},",
        pc.mean_mv2_dj_ratio
    );
    let _ = writeln!(
        json,
        "    \"mean_mv3_inv_ratio\": {:.6},",
        pc.mean_mv3_inv_ratio
    );
    let _ = writeln!(
        json,
        "    \"mean_mv3_dj_ratio\": {:.6},",
        pc.mean_mv3_dj_ratio
    );
    let _ = writeln!(
        json,
        "    \"strict_mv_drop_curves\": {},",
        pc.strict_mv_drop_curves
    );
    let _ = writeln!(
        json,
        "    \"torus_witness_total\": {},",
        pc.torus_witness_total
    );
    let _ = writeln!(
        json,
        "    \"torus_witness_mismatches\": {},",
        pc.torus_witness_mismatches
    );
    let _ = writeln!(
        json,
        "    \"total_exceptional_branches\": {},",
        pc.total_exceptional_branches
    );
    let _ = writeln!(json, "    \"bkk_2d_mv_ratio\": {:.6},", pc.bkk_2d_mv_ratio);
    let _ = writeln!(json, "    \"bkk_3d_mv_ratio\": {:.6},", pc.bkk_3d_mv_ratio);
    let _ = writeln!(
        json,
        "    \"bkk_bijection_passes\": {},",
        pc.bkk_bijection_passes
    );
    let _ = writeln!(json, "    \"rung_rows\": [");
    for (idx, r) in pc.rung_rows.iter().enumerate() {
        let comma = if idx + 1 < pc.rung_rows.len() { "," } else { "" };
        let _ = writeln!(
            json,
            "      {{\"bits\": {}, \"stream\": \"{}\", \"curves\": {}, \"mean_p\": {:.2}, \"mean_fb_x_count\": {:.2}, \"mean_mv2_orig\": {:.2}, \"mean_mv2_monomial_inv_sat\": {:.2}, \"mean_mv2_de_jonquieres_sat\": {:.2}, \"mean_mv2_sym_orig\": {:.2}, \"mean_mv2_sym_de_jonquieres_sat\": {:.2}, \"mean_mv3_chained_orig\": {:.2}, \"mean_mv3_chained_inv_sat\": {:.2}, \"mean_mv3_chained_dj_sat\": {:.2}, \"min_saturated_mv_ratio_any_arm\": {:.6}, \"torus_witness_total\": {}, \"torus_witness_mismatches\": {}, \"total_exceptional_fiber_branches\": {}, \"bkk_2d_mv_ratio\": {:.4}, \"bkk_3d_mv_ratio\": {:.4}, \"bkk_torus_bijection_passes\": {}}}{comma}",
            r.bits,
            r.stream,
            r.curves,
            r.mean_p,
            r.mean_fb_x_count,
            r.mean_mv2_orig,
            r.mean_mv2_monomial_inv_sat,
            r.mean_mv2_de_jonquieres_sat,
            r.mean_mv2_sym_orig,
            r.mean_mv2_sym_de_jonquieres_sat,
            r.mean_mv3_chained_orig,
            r.mean_mv3_chained_inv_sat,
            r.mean_mv3_chained_dj_sat,
            r.min_saturated_mv_ratio_any_arm,
            r.torus_witness_total,
            r.torus_witness_mismatches,
            r.total_exceptional_fiber_branches,
            r.bkk_2d_mv_ratio,
            r.bkk_3d_mv_ratio,
            r.bkk_torus_bijection_passes
        );
    }
    let _ = writeln!(json, "    ]");
    let _ = writeln!(json, "  }},");

    // Panel D JSON
    let _ = writeln!(json, "  \"panel_d_idea_434\": {{");
    let _ = writeln!(json, "    \"hypothesis_id\": \"ECDLP-IDEA-434\",");
    let _ = writeln!(json, "    \"total_classes\": {},", pd.total_classes);
    let _ = writeln!(
        json,
        "    \"total_curves_evaluated\": {},",
        pd.total_curves_evaluated
    );
    let _ = writeln!(json, "    \"min_class_size\": {},", pd.min_class_size);
    let _ = writeln!(
        json,
        "    \"max_weierstrass_iso_drift\": {:.12},",
        pd.max_weierstrass_iso_drift
    );
    let _ = writeln!(
        json,
        "    \"mean_between_class_pos_ratio\": {:.6},",
        pd.mean_between_class_pos_ratio
    );
    let _ = writeln!(
        json,
        "    \"verified_ecdlp_solves\": {},",
        pd.verified_ecdlp_solves
    );
    let _ = writeln!(
        json,
        "    \"expected_ecdlp_solves\": {},",
        pd.expected_ecdlp_solves
    );
    let _ = writeln!(
        json,
        "    \"mean_cold_velu_over_single_ic_ratio\": {:.6},",
        pd.mean_cold_velu_over_single_ic_ratio
    );
    let _ = writeln!(
        json,
        "    \"mean_cold_velu_over_rho_18b_ratio\": {:.6},",
        pd.mean_cold_velu_over_rho_18b_ratio
    );
    let _ = writeln!(
        json,
        "    \"mean_single_ic_over_rho_18b_ratio\": {:.6},",
        pd.mean_single_ic_over_rho_18b_ratio
    );
    let _ = write!(json, "    \"yield_spread_vs_p_fit\": ");
    write_ols_json(&mut json, "    ", &pd.yield_spread_vs_p_fit);
    let _ = writeln!(json, ",");
    let _ = writeln!(json, "    \"class_records\": [");
    for (idx, r) in pd.class_records.iter().enumerate() {
        let comma = if idx + 1 < pd.class_records.len() {
            ","
        } else {
            ""
        };
        let ells_str: Vec<String> = r.velu_ells_used.iter().map(u64::to_string).collect();
        let _ = writeln!(
            json,
            "      {{\"bits\": {}, \"stream\": \"{}\", \"class_idx\": {}, \"p\": {}, \"group_order\": {}, \"n_sub\": {}, \"trace_t\": {}, \"fb_bound_b\": {}, \"class_size\": {}, \"distinct_volcano_depths\": {}, \"velu_ells_used\": [{}], \"yield_min\": {:.6}, \"yield_max\": {:.6}, \"yield_mean\": {:.6}, \"yield_spread_ratio_minus_1\": {:.6}, \"weierstrass_iso_transported_drift\": {:.12}, \"between_class_pos_ctrl_ratio\": {:.6}, \"cold_velu_ic_ops\": {}, \"single_curve_ic_ops\": {}, \"pollard_rho_w16_ops\": {}, \"all_three_solvers_verified\": {}}}{comma}",
            r.bits,
            r.stream,
            r.class_idx,
            r.p,
            r.group_order,
            r.n_sub,
            r.trace_t,
            r.fb_bound_b,
            r.class_size,
            r.distinct_volcano_depths,
            ells_str.join(", "),
            r.yield_min,
            r.yield_max,
            r.yield_mean,
            r.yield_spread_ratio_minus_1,
            r.weierstrass_iso_transported_drift,
            r.between_class_pos_ctrl_ratio,
            r.cold_velu_ic_ops,
            r.single_curve_ic_ops,
            r.pollard_rho_w16_ops,
            r.all_three_solvers_verified
        );
    }
    let _ = writeln!(json, "    ]");
    let _ = writeln!(json, "  }}");
    let _ = writeln!(json, "}}");

    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("Failed to create output directory");
        }
    }
    fs::write(&out_path, json).expect("Failed to write measurements.json");
    println!(
        "IDEAS-CORPUS-TRANSFORMS-20261223 completed in {elapsed_s:.3} s (peak RSS {rss_kb} KiB) -> {verdict}"
    );
}
