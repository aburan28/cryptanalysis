#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::process;

use semaev_cp_tensor::experiment::{run_full_experiment_json, run_otto_arm_json};

fn main() {
    let args: Vec<String> = env::args().skip(1).collect();
    let mut out_path: Option<String> = None;
    let mut otto_arm: Option<String> = None;
    let mut seed: u64 = 1;

    let mut i = 0usize;
    while i < args.len() {
        match args[i].as_str() {
            "--out" => {
                i += 1;
                out_path = args.get(i).cloned();
            }
            "--otto-arm" => {
                i += 1;
                otto_arm = args.get(i).cloned();
            }
            "--seed" => {
                i += 1;
                seed = args
                    .get(i)
                    .and_then(|s| s.parse::<u64>().ok())
                    .unwrap_or_else(|| {
                        eprintln!("invalid --seed value");
                        process::exit(2);
                    });
            }
            other => {
                eprintln!("unknown argument: {}", other);
                process::exit(2);
            }
        }
        i += 1;
    }

    if let Some(arm) = otto_arm {
        let json = run_otto_arm_json(&arm, seed);
        print!("{}", json);
        return;
    }

    let json = run_full_experiment_json();
    if let Some(path) = out_path {
        fs::write(&path, &json).unwrap_or_else(|e| {
            eprintln!("failed to write {}: {}", path, e);
            process::exit(1);
        });
        println!("wrote {} ({} bytes)", path, json.len());
    } else {
        print!("{}", json);
    }
}
