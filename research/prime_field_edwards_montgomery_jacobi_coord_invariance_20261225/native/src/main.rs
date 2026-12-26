#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::Path;

use coord_invariance_audit::{SeedsConfig, run_full_study};

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path: Option<String> = None;
    let mut out_path: Option<String> = None;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" if i + 1 < args.len() => {
                seeds_path = Some(args[i + 1].clone());
                i += 2;
            }
            "--out" if i + 1 < args.len() => {
                out_path = Some(args[i + 1].clone());
                i += 2;
            }
            other => {
                eprintln!("Unknown argument: {other}");
                std::process::exit(2);
            }
        }
    }

    let seeds = match seeds_path {
        Some(path) => {
            let text = fs::read_to_string(&path).unwrap_or_else(|e| {
                eprintln!("Failed to read seeds file {path}: {e}");
                std::process::exit(1);
            });
            SeedsConfig::from_json(&text).unwrap_or_else(|e| {
                eprintln!("Failed to parse seeds file {path}: {e}");
                std::process::exit(1);
            })
        }
        None => SeedsConfig::default_seeds(),
    };

    let json = run_full_study(&seeds);
    match out_path {
        Some(path) => {
            if let Some(parent) = Path::new(&path).parent()
                && !parent.as_os_str().is_empty()
            {
                fs::create_dir_all(parent).unwrap_or_else(|e| {
                    eprintln!("Failed to create output dir: {e}");
                    std::process::exit(1);
                });
            }
            fs::write(&path, &json).unwrap_or_else(|e| {
                eprintln!("Failed to write {path}: {e}");
                std::process::exit(1);
            });
            println!("Wrote Wave 75C results to {path}");
        }
        None => print!("{json}"),
    }
}
