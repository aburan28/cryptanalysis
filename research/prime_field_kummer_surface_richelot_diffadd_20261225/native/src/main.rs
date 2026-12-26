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
            "--seeds" if i + 1 < args.len() => {
                seeds_path = Some(PathBuf::from(&args[i + 1]));
                i += 2;
            }
            "--out" if i + 1 < args.len() => {
                out_path = Some(PathBuf::from(&args[i + 1]));
                i += 2;
            }
            other => {
                eprintln!("Unknown argument: {other}");
                process::exit(2);
            }
        }
    }
    let seeds_path = seeds_path.unwrap_or_else(|| {
        eprintln!("Usage: prime_kummer_richelot --seeds <SEEDS.json> --out <results.json>");
        process::exit(2);
    });
    let out_path = out_path.unwrap_or_else(|| {
        eprintln!("Usage: prime_kummer_richelot --seeds <SEEDS.json> --out <results.json>");
        process::exit(2);
    });

    let seeds_text = fs::read_to_string(&seeds_path).unwrap_or_else(|e| {
        eprintln!("Failed to read {}: {e}", seeds_path.display());
        process::exit(1);
    });
    let cfg = prime_kummer_richelot::SeedsConfig::from_json(&seeds_text).unwrap_or_else(|e| {
        eprintln!("Failed to parse {}: {e}", seeds_path.display());
        process::exit(1);
    });

    let json = prime_kummer_richelot::run_all_panels(&cfg);
    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).unwrap_or_else(|e| {
                eprintln!("Failed to create {}: {e}", parent.display());
                process::exit(1);
            });
        }
    }
    fs::write(&out_path, json).unwrap_or_else(|e| {
        eprintln!("Failed to write {}: {e}", out_path.display());
        process::exit(1);
    });
}
