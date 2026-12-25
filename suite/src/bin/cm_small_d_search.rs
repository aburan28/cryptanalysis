//! `ca-cm-small-d` — CM small-D search for the mu_B splitter construction
//! (mythos A2/G2 lead). Runs the inverted-enumeration search from
//! [`cryptanalysis_suite::cryptanalysis::cm_small_d_search`] and writes the
//! JSON report. Default target: the ECCp-131 prime (source in the module docs).
//!
//! Example (the 2026-12-20 decisive run):
//!   cargo run --release --bin ca-cm-small-d -- --dmax 1000000 --out hits-rust.json

use std::process::ExitCode;

use clap::Parser;
use cryptanalysis_suite::cryptanalysis::cm_small_d_search::{
    cm_small_d_search, largest_prime_below_icbrt, ECCP131,
};

#[derive(Parser)]
#[command(about = "CM small-D search (4p - t^2 = D f^2, t = p+1 mod B)")]
struct Args {
    /// Maximum discriminant D (squarefree D and D = 1 are scanned up to this).
    #[arg(long, default_value_t = 1_000_000)]
    dmax: u32,
    /// Override the isogeny degree B (default: largest prime below icbrt(p)).
    #[arg(long, default_value_t = 0)]
    b: u64,
    /// Output file for the JSON report (also printed to stdout).
    #[arg(long, default_value = "hits-rust.json")]
    out: String,
}

fn main() -> ExitCode {
    let args = Args::parse();
    let b = if args.b != 0 {
        args.b
    } else {
        largest_prime_below_icbrt(&ECCP131)
    };
    let report = cm_small_d_search(&ECCP131, b, args.dmax);
    let json = report.to_json();
    println!("{json}");
    match std::fs::write(&args.out, format!("{json}\n")) {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("failed to write {}: {e}", args.out);
            ExitCode::FAILURE
        }
    }
}