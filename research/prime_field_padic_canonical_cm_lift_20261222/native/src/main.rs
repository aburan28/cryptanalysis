#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::PathBuf;

use padic_canonical_cm_lift::{format_results_json, run_full_experiment};

fn main() {
    let mut out_path: Option<PathBuf> = None;
    let args: Vec<String> = env::args().skip(1).collect();
    let mut idx = 0usize;
    while idx < args.len() {
        if args[idx] == "--out" {
            idx += 1;
            assert!(idx < args.len(), "--out requires a file path");
            out_path = Some(PathBuf::from(&args[idx]));
        } else {
            panic!("unknown argument: {}", args[idx]);
        }
        idx += 1;
    }

    let res = run_full_experiment();
    let json = format_results_json(&res);

    if let Some(path) = out_path {
        if let Some(parent) = path.parent() {
            fs::create_dir_all(parent).expect("failed to create output directory");
        }
        fs::write(&path, &json).expect("failed to write measurements JSON");
        println!(
            "PADIC-CANONICAL-CM-LIFT-20261222 -> {} | verdict={} | falsifier_fired={} | max_sigma={:.3} | cm_min_ops30_ratio_20_22={:.3} | wall={:.3}s",
            path.display(),
            res.verdict,
            res.falsifier_fired,
            res.max_pooled_sigma,
            res.cm_min_ops30_ratio_20_22,
            res.total_wall_s
        );
    } else {
        print!("{json}");
    }
}
