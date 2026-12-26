#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::PathBuf;

use class_group_ray_bridge::{format_results_json, run_full_experiment};

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path: Option<PathBuf> = None;
    let mut i = 1usize;
    while i < args.len() {
        if args[i] == "--out" {
            assert!(i + 1 < args.len(), "--out requires a file path");
            out_path = Some(PathBuf::from(&args[i + 1]));
            i += 2;
        } else {
            panic!("unknown argument: {}", args[i]);
        }
    }

    let res = run_full_experiment();
    assert!(res.controls_all_passed, "one or more structural controls failed");
    assert!(res.dlp_all_verified, "one or more blind ECDLP solves failed verification");

    let json = format_results_json(&res);
    if let Some(p) = out_path {
        if let Some(parent) = p.parent() {
            fs::create_dir_all(parent).expect("failed to create output parent dir");
        }
        fs::write(&p, &json).expect("failed to write measurements.json");
        println!(
            "CLASS-GROUP-RAY-FIBER-BRIDGE-20261223 verdict={} falsifier_fired={} max_sigma={:.4} min_ops30_ratio_18_20={:.4} wall_s={:.3} -> {}",
            res.verdict,
            res.falsifier_fired,
            res.max_pooled_sigma,
            res.min_ops30_ratio_18_20,
            res.total_wall_s,
            p.display()
        );
    } else {
        print!("{json}");
    }
}
