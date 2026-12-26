#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::Path;

use prime_fgraph_fo::{run_study, SeedManifest};

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path: Option<String> = None;
    let mut out_path: Option<String> = None;

    let mut i = 1;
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
                eprintln!("unknown argument: {other}");
                std::process::exit(2);
            }
        }
        i += 1;
    }

    let seeds_path = seeds_path.expect("missing --seeds <SEEDS.json>");
    let out_path = out_path.expect("missing --out <results.json>");

    let raw = fs::read_to_string(&seeds_path)
        .unwrap_or_else(|e| panic!("failed reading {seeds_path}: {e}"));
    let manifest = SeedManifest::parse(&raw)
        .unwrap_or_else(|e| panic!("failed parsing {seeds_path}: {e}"));

    let json = run_study(&manifest);

    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)
                .unwrap_or_else(|e| panic!("failed creating parent dir: {e}"));
        }
    }
    fs::write(&out_path, &json).unwrap_or_else(|e| panic!("failed writing {out_path}: {e}"));
    println!("Wrote {} ({} bytes)", out_path, json.len());
}
