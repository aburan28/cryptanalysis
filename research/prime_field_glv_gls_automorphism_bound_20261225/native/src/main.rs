#![forbid(unsafe_code)]

use prime_glv_automorphism_bound::{run_full_experiment, SeedsConfig};
use std::env;
use std::fs;
use std::path::PathBuf;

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
            _ => {
                i += 1;
            }
        }
    }

    let cfg = match seeds_path {
        Some(p) => {
            let raw = fs::read_to_string(&p).expect("read SEEDS.json");
            SeedsConfig::from_json_str(&raw)
        }
        None => SeedsConfig::default(),
    };

    let json = run_full_experiment(&cfg);

    if let Some(out) = out_path {
        if let Some(parent) = out.parent() {
            if !parent.as_os_str().is_empty() {
                fs::create_dir_all(parent).expect("create output dir");
            }
        }
        fs::write(&out, &json).expect("write results.json");
        eprintln!("Wrote {} ({} bytes)", out.display(), json.len());
    } else {
        print!("{}", json);
    }
}
