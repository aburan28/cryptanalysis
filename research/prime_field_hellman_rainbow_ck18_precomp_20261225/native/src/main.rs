#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::PathBuf;
use std::process;

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;

    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                if i < args.len() {
                    seeds_path = Some(PathBuf::from(&args[i]));
                }
            }
            "--out" => {
                i += 1;
                if i < args.len() {
                    out_path = Some(PathBuf::from(&args[i]));
                }
            }
            other => {
                eprintln!("Unknown argument: {other}");
                process::exit(2);
            }
        }
        i += 1;
    }

    let seeds_path = seeds_path.unwrap_or_else(|| {
        eprintln!("Usage: prime_ck18_precomp --seeds <SEEDS.json> --out <results.json>");
        process::exit(2);
    });
    let out_path = out_path.unwrap_or_else(|| {
        eprintln!("Usage: prime_ck18_precomp --seeds <SEEDS.json> --out <results.json>");
        process::exit(2);
    });

    let seeds_text = fs::read_to_string(&seeds_path).unwrap_or_else(|e| {
        eprintln!("Failed to read seeds file {}: {e}", seeds_path.display());
        process::exit(1);
    });

    let report_json = prime_ck18_precomp::run_all_panels(&seeds_text).unwrap_or_else(|e| {
        eprintln!("Experiment failed: {e}");
        process::exit(1);
    });

    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            let _ = fs::create_dir_all(parent);
        }
    }
    fs::write(&out_path, report_json).unwrap_or_else(|e| {
        eprintln!("Failed to write results {}: {e}", out_path.display());
        process::exit(1);
    });
}
