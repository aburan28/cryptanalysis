//! `presentation-wall` - matched-|V| presentation sweep of the prime-field F4 wall.
//!
//! Subcommands:
//!   selftest                      run the internal controls and print a receipt
//!   freeze --root HEX --out PATH  write the frozen SEEDS.json
//!   run --seeds PATH --out DIR    run the sweep per the frozen protocol
//!   svg --results PATH --out PATH render the report figure

mod bases;
mod curve;
mod field;
mod json;
mod msolve;
mod poly;
mod present;
mod rho;
mod semaev;
mod setup;
mod sha256;
mod svg;
mod sweep;

fn arg(args: &[String], key: &str) -> Option<String> {
    args.iter()
        .position(|a| a == key)
        .and_then(|i| args.get(i + 1))
        .cloned()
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
            sweep::run(&seeds, &out, timeout, mem_kb);
        }
        "svg" => {
            let res = arg(&args, "--results").expect("--results PATH is required");
            let out = arg(&args, "--out").expect("--out PATH is required");
            svg::render_from_results(&res, &out);
        }
        _ => {
            eprintln!(
                "usage:\n  presentation-wall selftest\n  presentation-wall freeze --root HEX --out PATH\n  presentation-wall run --seeds PATH --out DIR [--timeout S] [--mem-kb K]\n  presentation-wall svg --results PATH --out PATH"
            );
            std::process::exit(2);
        }
    }
}
