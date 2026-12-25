#![forbid(unsafe_code)]

use bin_hybrid_guess_e8::run_study;
use std::path::PathBuf;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let flag = |name: &str| -> Option<String> {
        args.iter()
            .position(|a| a == name)
            .and_then(|i| args.get(i + 1))
            .cloned()
    };

    let seeds = PathBuf::from(
        flag("--seeds")
            .unwrap_or_else(|| "research/bin_hybrid_guess_e8_20261225/SEEDS.json".to_string()),
    );
    let out = PathBuf::from(flag("--out").unwrap_or_else(|| {
        "research/bin_hybrid_guess_e8_20261225/results/measurements.json".to_string()
    }));
    let threads: usize = flag("--threads")
        .and_then(|s| s.parse().ok())
        .unwrap_or(24);

    if let Err(e) = run_study(&seeds, &out, threads) {
        eprintln!("ERROR: {e}");
        std::process::exit(1);
    }
}
