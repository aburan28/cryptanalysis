#![forbid(unsafe_code)]

use prime_maurer_wolf_audit::{run_full_audit, SeedConfig};
use std::env;
use std::fs;
use std::path::Path;
use std::process;

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path: Option<String> = None;
    let mut out_path: Option<String> = None;

    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                if i < args.len() {
                    seeds_path = Some(args[i].clone());
                }
            }
            "--out" => {
                i += 1;
                if i < args.len() {
                    out_path = Some(args[i].clone());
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
        eprintln!("Usage: prime_maurer_wolf_audit --seeds <SEEDS.json> --out <results.json>");
        process::exit(2);
    });
    let out_path = out_path.unwrap_or_else(|| {
        eprintln!("Usage: prime_maurer_wolf_audit --seeds <SEEDS.json> --out <results.json>");
        process::exit(2);
    });

    let seeds_text = fs::read_to_string(&seeds_path).unwrap_or_else(|e| {
        eprintln!("Failed to read {seeds_path}: {e}");
        process::exit(1);
    });
    let cfg = SeedConfig::parse_from_json(&seeds_text).unwrap_or_else(|e| {
        eprintln!("Failed to parse {seeds_path}: {e}");
        process::exit(1);
    });

    let json_out = run_full_audit(&cfg);

    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).unwrap_or_else(|e| {
                eprintln!("Failed to create output directory: {e}");
                process::exit(1);
            });
        }
    }
    fs::write(&out_path, json_out).unwrap_or_else(|e| {
        eprintln!("Failed to write {out_path}: {e}");
        process::exit(1);
    });
}
