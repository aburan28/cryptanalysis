#![forbid(unsafe_code)]
//! CLI entrypoint for Wave 85B (`prime_rsr_pocket_wall`).

use std::env;
use std::fs;
use std::path::Path;
use std::process;

use prime_rsr_pocket_wall::panels::{run_all_panels, SeedsConfig};

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path: Option<String> = None;
    let mut out_path: Option<String> = None;
    let mut i = 1usize;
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
            other => {
                eprintln!("unknown argument: {}", other);
                process::exit(2);
            }
        }
        i += 1;
    }

    let seeds_path = seeds_path.unwrap_or_else(|| {
        eprintln!("usage: prime_rsr_pocket_wall --seeds <SEEDS.json> --out <results.json>");
        process::exit(2);
    });
    let out_path = out_path.unwrap_or_else(|| {
        eprintln!("usage: prime_rsr_pocket_wall --seeds <SEEDS.json> --out <results.json>");
        process::exit(2);
    });

    let raw = fs::read_to_string(&seeds_path).unwrap_or_else(|e| {
        eprintln!("failed to read {}: {}", seeds_path, e);
        process::exit(1);
    });
    let cfg = SeedsConfig::parse_from_json(&raw).unwrap_or_else(|e| {
        eprintln!("failed to parse {}: {}", seeds_path, e);
        process::exit(1);
    });

    let json = run_all_panels(&cfg);
    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).unwrap_or_else(|e| {
                eprintln!("failed to create {}: {}", parent.display(), e);
                process::exit(1);
            });
        }
    }
    fs::write(&out_path, json).unwrap_or_else(|e| {
        eprintln!("failed to write {}: {}", out_path, e);
        process::exit(1);
    });
    println!("Wrote {}", out_path);
}
