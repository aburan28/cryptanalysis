#![forbid(unsafe_code)]

use prime_rns_crt_garner_ec::{results_to_json, run_all_panels, SeedsConfig};
use std::env;
use std::fs;
use std::path::Path;

fn main() -> Result<(), String> {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path: Option<String> = None;
    let mut out_path: Option<String> = None;

    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = args.get(i).cloned();
            }
            "--out" => {
                i += 1;
                out_path = args.get(i).cloned();
            }
            other => return Err(format!("unknown argument: {other}")),
        }
        i += 1;
    }

    let seeds_file = seeds_path.ok_or("missing --seeds <path>")?;
    let out_file = out_path.ok_or("missing --out <path>")?;

    let seeds_str =
        fs::read_to_string(&seeds_file).map_err(|e| format!("failed reading {seeds_file}: {e}"))?;
    let cfg = SeedsConfig::from_json_str(&seeds_str)?;
    let res = run_all_panels(&cfg)?;

    if let Some(parent) = Path::new(&out_file).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).map_err(|e| format!("mkdir failed: {e}"))?;
        }
    }
    let json = results_to_json(&res);
    fs::write(&out_file, &json).map_err(|e| format!("failed writing {out_file}: {e}"))?;

    println!(
        "Wave 107A ({}) completed in {:.3}s",
        res.study_id, res.wall_s
    );
    println!(
        "  P1 Smooth PH+Garner: {}/{} verified (OLS {:.4}) vs Rho {}/{} (OLS {:.4}), mean speedup {:.2}x (20b {:.2}x)",
        res.p1_ph_verified,
        res.p1_total,
        res.p1_ph_ols.slope,
        res.p1_rho_verified,
        res.p1_total,
        res.p1_rho_ols.slope,
        res.p1_mean_speedup,
        res.p1_speedup_20b
    );
    println!(
        "  P2 Exact RNS/Garner: add {}/{}, sub {}/{}, mul {}/{}, EC {}/{}",
        res.p2_field_add_exact,
        res.p2_total_field_pairs,
        res.p2_field_sub_exact,
        res.p2_total_field_pairs,
        res.p2_field_mul_exact,
        res.p2_total_field_pairs,
        res.p2_ec_ops_exact,
        res.p2_total_ec_ops
    );
    println!(
        "  P3A Indivisibility & RNS Info: gcd=1 {}/{}, bij {}/{}, leaking {}/{}, AUC_x={:.4}, AUC_y={:.4}, MI_x={:.5}, max|Z|_pooled={:.3}, max|Z|_curve={:.3}",
        res.p3a_coprime_pairs,
        res.p3a_total_pairs,
        res.p3a_bijection_verified,
        res.p3a_total_pairs,
        res.p3a_leaking_curves,
        res.p3a_total_curves,
        res.p3a_mean_auc_x,
        res.p3a_mean_auc_y,
        res.p3a_mean_mi_bc_x,
        res.p3a_max_abs_z_pooled,
        res.p3a_max_abs_z_curve_pooled
    );
    println!(
        "  P3B Naive Lift Breakdown: >90% mismatch {}/{} curves (min {:.4}, mean {:.4}, off-curve {:.4}, valid-G {:.4}), CRT-lift solves {}/{}",
        res.p3b_curves_above_90pct_mismatch,
        res.p3b_total_curves,
        res.p3b_min_curve_mismatch_rate,
        res.p3b_mean_hom_mismatch_rate,
        res.p3b_mean_off_curve_rate,
        res.p3b_valid_g_mismatch_rate,
        res.p3b_crt_lift_solvable_curves,
        res.p3b_total_curves
    );
    println!(
        "  P4 E2E Native vs RNS Rho: nat {}/{}, rns {}/{}, step parity {}/{} ({:.6}x, Welch Z={:.4}, OLS {:.4}), wall overhead {:.2}x, RAM {}B/{}B",
        res.p4_native_verified,
        res.p4_total_targets,
        res.p4_rns_verified,
        res.p4_total_targets,
        res.p4_exact_step_parity,
        res.p4_total_targets,
        res.p4_step_ratio,
        res.p4_welch_z,
        res.p4_native_ols.slope,
        res.p4_wall_overhead_ratio,
        res.p4_native_max_bytes,
        res.p4_rns_max_bytes
    );
    Ok(())
}
