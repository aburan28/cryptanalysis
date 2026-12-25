#![forbid(unsafe_code)]

use o2_bucket_variance_ktree::{render_measurements_json, run_full_suite};
use std::env;
use std::fs;
use std::path::PathBuf;

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path = PathBuf::from("results/measurements.json");
    let mut i = 1usize;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = PathBuf::from(&args[i + 1]);
            i += 2;
        } else {
            panic!("unknown CLI argument: {}", args[i]);
        }
    }
    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("failed to create output directory");
        }
    }

    let summary = run_full_suite();
    let json = render_measurements_json(&summary);
    fs::write(&out_path, json).expect("failed to write measurements.json");

    let sl_int = summary
        .solver_slopes_canonical
        .iter()
        .find(|s| s.solver == "wagner_4tree_interval_x")
        .unwrap();
    let sl_plant = summary
        .solver_slopes_canonical
        .iter()
        .find(|s| s.solver == "wagner_4tree_planted_dlog")
        .unwrap();
    let sc_int = summary
        .arm_scaling
        .iter()
        .find(|a| a.arm == "interval_x")
        .unwrap();

    println!(
        "PRIME-O2-BUCKET-VARIANCE-KTREE-20261223 verdict={} falsifier_triggered={} stage0_ok={} a_eff_int={:.4} ktree_int_vs_rho_20b={:.2}x ktree_plant_vs_rho_20b={:.3}x solves={}/{} elapsed_s={:.3} -> {}",
        summary.verdict,
        summary.falsifier_triggered,
        summary.stage0_windows_passed,
        sc_int.a_eff.unwrap_or(0.0),
        sl_int.ratio_vs_rho_20b,
        sl_plant.ratio_vs_rho_20b,
        summary.total_ecdlp_verified,
        summary.total_ecdlp_solves,
        summary.elapsed_s,
        out_path.display()
    );
    assert!(
        !summary.falsifier_triggered,
        "unexpected falsifier trigger or calibration failure!"
    );
}
