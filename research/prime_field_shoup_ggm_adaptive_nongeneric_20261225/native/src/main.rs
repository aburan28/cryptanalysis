#![forbid(unsafe_code)]

use prime_shoup_ggm_audit::{parse_seeds_json, run_full_study_json};
use std::env;
use std::fs;
use std::path::Path;

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();

    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = args[i].clone();
            }
            "--out" => {
                i += 1;
                out_path = args[i].clone();
            }
            other => panic!("unknown argument: {other}"),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty(), "--seeds is required");
    assert!(!out_path.is_empty(), "--out is required");

    let seeds_text = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");
    let seeds = parse_seeds_json(&seeds_text);
    let (json, summary) = run_full_study_json(&seeds);

    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("failed to create output directory");
        }
    }
    fs::write(&out_path, json).expect("failed to write results.json");
    println!("{summary}");
}
