#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::Path;

use lossy_doubling_prop::{run_full_suite, serialize_measurements_json};

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path = String::from("results/measurements.json");
    let mut i = 1usize;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = args[i + 1].clone();
            i += 2;
        } else {
            eprintln!("Unknown argument: {}", args[i]);
            std::process::exit(2);
        }
    }

    let results = run_full_suite();
    let json = serialize_measurements_json(&results);

    let path = Path::new(&out_path);
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("failed to create output directory");
        }
    }
    fs::write(path, json.as_bytes()).expect("failed to write measurements.json");

    println!(
        "LOSSY-DOUBLING-PROPAGATION-24B-20261223 verdict={} falsifier_triggered={} joint_22_24b_exceed={} max_bp_bit_z_20_24b={:.4} min_bp_over_rho_ops30_20_24b={:.4} elapsed_s={:.3} peak_rss_kb={} -> {}",
        results.verdict,
        results.falsifier_triggered,
        results.panel1.joint_22_24b_l4_6_exceed_3_5_pairs,
        results.panel2.max_bp_bit_z_20_24b,
        results.panel2.min_bp_mitm_over_rho_ops30_20_24b,
        results.elapsed_s,
        results.peak_rss_kb,
        out_path
    );
}
