#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::PathBuf;

use prime_vw_multitarget::{parse_seeds_json, run_all_panels};

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;

    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = Some(PathBuf::from(&args[i]));
            }
            "--out" => {
                i += 1;
                out_path = Some(PathBuf::from(&args[i]));
            }
            other => {
                panic!("unknown argument: {other}");
            }
        }
        i += 1;
    }

    let seeds_file = seeds_path.expect("missing --seeds <path>");
    let out_file = out_path.expect("missing --out <path>");

    let text = fs::read_to_string(&seeds_file).expect("failed to read SEEDS.json");
    let cfg = parse_seeds_json(&text);
    let json = run_all_panels(&cfg);

    if let Some(parent) = out_file.parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(&out_file, json).expect("failed to write results JSON");
    println!("Wrote {}", out_file.display());
}
