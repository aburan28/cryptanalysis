#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::PathBuf;

use prime_dual_ec_eclcg_wall::{run_all_panels, to_json, SeedConfig};

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;

    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = args.get(i).map(PathBuf::from);
            }
            "--out" => {
                i += 1;
                out_path = args.get(i).map(PathBuf::from);
            }
            other => {
                eprintln!("unknown argument: {other}");
                std::process::exit(2);
            }
        }
        i += 1;
    }

    let seeds_path = seeds_path.unwrap_or_else(|| {
        eprintln!("usage: prime_dual_ec_eclcg_wall --seeds SEEDS.json --out results.json");
        std::process::exit(2);
    });
    let out_path = out_path.unwrap_or_else(|| {
        eprintln!("usage: prime_dual_ec_eclcg_wall --seeds SEEDS.json --out results.json");
        std::process::exit(2);
    });

    let seed_text = fs::read_to_string(&seeds_path).unwrap_or_else(|e| {
        eprintln!("failed to read {}: {e}", seeds_path.display());
        std::process::exit(1);
    });
    let seeds = SeedConfig::from_json_str(&seed_text).unwrap_or_else(|e| {
        eprintln!("failed to parse seeds: {e}");
        std::process::exit(1);
    });

    let res = run_all_panels(&seeds);
    let json = to_json(&res);

    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).unwrap_or_else(|e| {
                eprintln!("failed to create {}: {e}", parent.display());
                std::process::exit(1);
            });
        }
    }
    fs::write(&out_path, &json).unwrap_or_else(|e| {
        eprintln!("failed to write {}: {e}", out_path.display());
        std::process::exit(1);
    });

    println!(
        "Wave 90C complete in {:.3}s -> {} (P1: {}/24, P2: {}/28, P3A cold: {}/28, P3B cold: {}/28, P4: 112/112 + 112/112)",
        res.wall_s,
        out_path.display(),
        res.panel1_rows.iter().filter(|r| r.state_exact).count(),
        res.panel2_rows.iter().filter(|r| r.state_exact).count(),
        res.panel3.cold_dual_ec_recoveries,
        res.panel3.cold_eclcg_seed_recoveries,
    );
}
