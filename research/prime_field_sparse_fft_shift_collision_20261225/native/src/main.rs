#![forbid(unsafe_code)]

use prime_sparse_fft_shift::{run_study, SeedsConfig};
use std::env;
use std::fs;
use std::path::Path;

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

    let seeds_path = seeds_path.unwrap_or_else(|| {
        eprintln!("usage: prime_sparse_fft_shift --seeds SEEDS.json --out results.json");
        std::process::exit(2);
    });
    let out_path = out_path.unwrap_or_else(|| {
        eprintln!("usage: prime_sparse_fft_shift --seeds SEEDS.json --out results.json");
        std::process::exit(2);
    });

    let seeds_str = fs::read_to_string(&seeds_path).unwrap_or_else(|e| {
        eprintln!("failed to read {seeds_path}: {e}");
        std::process::exit(1);
    });
    let cfg = SeedsConfig::from_json_str(&seeds_str).unwrap_or_else(|e| {
        eprintln!("failed to parse {seeds_path}: {e}");
        std::process::exit(1);
    });

    let report = run_study(&cfg);
    let json = report.to_json_pretty();

    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).unwrap_or_else(|e| {
                eprintln!("failed to create directory {}: {e}", parent.display());
                std::process::exit(1);
            });
        }
    }
    fs::write(&out_path, json).unwrap_or_else(|e| {
        eprintln!("failed to write {out_path}: {e}");
        std::process::exit(1);
    });

    let p1a_ok = report.p1a_rows.iter().filter(|r| r.exact_match).count();
    let p1b_ok = report.p1b_rows.iter().filter(|r| r.verified_ec).count();
    let hankel_full = report
        .p2_rows
        .iter()
        .flat_map(|r| r.hankel.iter())
        .filter(|h| h.ec_eff_rank == h.r)
        .count();
    let hankel_tot: usize = report.p2_rows.iter().map(|r| r.hankel.len()).sum();
    let sf_mean = report.p2_rows.iter().map(|r| r.wiener_sf_ec).sum::<f64>()
        / (report.p2_rows.len() as f64);

    println!(
        "Wave 60C ({}) complete in {:.3}s: P1A={}/{}, P1B={}/{}, P2_SF={:.4}, P2_Hankel={}/{}, top_sqrt_slope={:.4}",
        report.study_id,
        report.wall_s,
        p1a_ok,
        report.p1a_rows.len(),
        p1b_ok,
        report.p1b_rows.len(),
        sf_mean,
        hankel_full,
        hankel_tot,
        report.p2_top_sqrt_ols.slope
    );
}
