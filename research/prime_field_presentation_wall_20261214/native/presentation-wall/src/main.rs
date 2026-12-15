//! `presentation-wall` - matched-|V| presentation sweep of the prime-field F4 wall.
//!
//! Subcommands:
//!   selftest                      run the internal controls and print a receipt
//!   freeze --root HEX --out PATH  write the frozen SEEDS.json
//!   run --seeds PATH --out DIR    run the sweep per the frozen protocol
//!                                 [--only CELL ...] re-run named cells only
//!   report --results PATH         print the markdown tables of REPORT.md
//!                                 [--logs DIR] [--pilot PATH] [--rerun PATH]
//!   svg --results PATH --out PATH render the report figure [--logs DIR]

mod audit;
mod bases;
mod curve;
mod field;
mod json;
mod msolve;
mod poly;
mod present;
mod report;
mod rho;
mod rows;
mod semaev;
mod setup;
mod sha256;
mod svg;
mod sweep;

use std::path::Path;

fn arg(args: &[String], key: &str) -> Option<String> {
    args.iter()
        .position(|a| a == key)
        .and_then(|i| args.get(i + 1))
        .cloned()
}

/// Every value that follows an occurrence of `key`.
fn args_all(args: &[String], key: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut it = args.iter();
    while let Some(a) = it.next() {
        if a == key {
            if let Some(v) = it.next() {
                out.push(v.clone());
            }
        }
    }
    out
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let cmd = args.get(1).map(|s| s.as_str()).unwrap_or("help");
    match cmd {
        "selftest" => sweep::selftest(),
        "freeze" => {
            let root = arg(&args, "--root").expect("--root HEX is required");
            let out = arg(&args, "--out").expect("--out PATH is required");
            sweep::freeze(&root, &out);
        }
        "run" => {
            let seeds = arg(&args, "--seeds").expect("--seeds PATH is required");
            let out = arg(&args, "--out").expect("--out DIR is required");
            let timeout: u64 = arg(&args, "--timeout").map(|s| s.parse().unwrap()).unwrap_or(300);
            let mem_kb: u64 = arg(&args, "--mem-kb").map(|s| s.parse().unwrap()).unwrap_or(3_500_000);
            let only: std::collections::HashSet<String> = args_all(&args, "--only").into_iter().collect();
            sweep::run(&seeds, &out, timeout, mem_kb, if only.is_empty() { None } else { Some(&only) });
        }
        "report" => {
            let res = arg(&args, "--results").expect("--results PATH is required");
            let summary = std::fs::read_to_string(&res).expect("reading results-summary.json");
            let logs = arg(&args, "--logs");
            let pilot = arg(&args, "--pilot");
            let rerun = arg(&args, "--rerun");
            let opts = report::Options {
                logs: logs.as_deref().map(Path::new),
                pilot: pilot.as_deref(),
                rerun: rerun.as_deref(),
            };
            println!("{}", report::render(&summary, &opts));
        }
        "svg" => {
            let res = arg(&args, "--results").expect("--results PATH is required");
            let out = arg(&args, "--out").expect("--out PATH is required");
            svg::render_from_results(&res, &out, arg(&args, "--logs").as_deref().map(Path::new));
        }
        _ => {
            eprintln!(
                "usage:\n  presentation-wall selftest\n  presentation-wall freeze --root HEX --out PATH\n  presentation-wall run --seeds PATH --out DIR [--timeout S] [--mem-kb K] [--only CELL ...]\n  presentation-wall report --results PATH [--logs DIR] [--pilot PATH] [--rerun PATH]\n  presentation-wall svg --results PATH --out PATH [--logs DIR]"
            );
            std::process::exit(2);
        }
    }
}
