//! Runner for the modular + CRT + rational-reconstruction solver of the
//! Lemma 6.1 table-weight denominators (the growth-regime instrument; the
//! exact solver's runner is `zhang_table_denominators`). The frozen
//! protocol is `ecdlp-ideas/zhang-l-half-sphere-sums-20261216/stage-b/`.
//!
//! The minimal length is found with ZS-1a's doubling search before the
//! exact rows are built, so the convolution stays near the found minimum
//! instead of a fixed 4096-column cap.
//!
//! ```text
//! cargo run --release --example zhang_table_crt -- --h2 8:12 --h3 4:6 --out results.jsonl
//! ```

use std::io::Write;
use std::time::Instant;

use clap::Parser;
use cryptanalysis_suite::cryptanalysis::zhang_table_crt::{
    measure_denominators_modular, MAX_SUBSYSTEM,
};
use cryptanalysis_suite::cryptanalysis::zhang_table_denominators::measure_denominators;
use cryptanalysis_suite::cryptanalysis::zhang_weight_tables::{
    coset_orbits, min_table_length,
};

#[derive(Parser, Debug)]
struct Args {
    /// `A_min:A_max` for h = 1 (even A only), or empty to skip.
    #[arg(long, default_value = "")]
    h1: String,
    /// `A_min:A_max` for h = 2.
    #[arg(long, default_value = "")]
    h2: String,
    /// `A_min:A_max` for h = 3.
    #[arg(long, default_value = "")]
    h3: String,
    /// Search cap as a multiple of the orbit-row count (ZS-1a convention).
    #[arg(long, default_value_t = 64)]
    cap_rows_multiple: usize,
    #[arg(long)]
    out: String,
}

fn range(s: &str) -> Vec<u64> {
    if s.is_empty() {
        return vec![];
    }
    let (lo, hi) = s.split_once(':').expect("lo:hi");
    let (lo, hi): (u64, u64) = (lo.parse().unwrap(), hi.parse().unwrap());
    (lo..=hi).filter(|a| a % 2 == 0).collect()
}

fn h_paper(a: u64, h: usize) -> usize {
    let b = (a * a + 1) as usize;
    (h * (4 * b) * (4 * b)) / 12
}

/// ZS-1a's doubling search for the minimal length, so the exact rows are
/// only ever built near the found minimum.
fn find_h_min(a: u64, h: usize, cap_mult: usize) -> Option<usize> {
    let (reps, _) = coset_orbits(a);
    let n = reps.len();
    let rows = (0..h).fold(1usize, |acc, i| acc * (n + i) / (i + 1));
    let paper = h_paper(a, h);
    let mut hmax = rows.max(8);
    loop {
        let cell = min_table_length(a, h, hmax.min(paper));
        if let Some(hm) = cell.h_min {
            return Some(hm);
        }
        if hmax >= paper || hmax >= rows * cap_mult {
            return None;
        }
        hmax *= 2;
    }
}

fn main() {
    let args = Args::parse();
    let out = std::fs::OpenOptions::new()
        .create(true)
        .append(true)
        .open(&args.out)
        .expect("open output");
    let mut writer = std::io::BufWriter::new(out);

    let families: Vec<(usize, Vec<u64>)> = vec![
        (1, range(&args.h1)),
        (2, range(&args.h2)),
        (3, range(&args.h3)),
    ];
    for (h, cells) in families {
        for &a in &cells {
            let t0 = Instant::now();
            let record = match find_h_min(a, h, args.cap_rows_multiple) {
                None => serde_json::json!({
                    "a": a, "h": h, "b": a * a + 1,
                    "verified": false, "skipped": "no minimal length found",
                    "wall_s": t0.elapsed().as_secs_f64(),
                }),
                Some(h_min) if h_min + 1 > MAX_SUBSYSTEM => serde_json::json!({
                    "a": a, "h": h, "b": a * a + 1, "h_min": h_min,
                    "out_of_scope": true, "wall_s": t0.elapsed().as_secs_f64(),
                }),
                Some(h_min) => {
                    // build the exact rows only up to the found minimum
                    match measure_denominators_modular(a, h, h_min + 1) {
                        Some(c) => serde_json::json!({
                            "a": c.a, "h": c.h, "b": c.b, "h_min": c.h_min,
                            "den_bits": c.den_bits,
                            "common_den_bits": c.common_den_bits,
                            "verified": c.verified,
                            "solver": "modular-crt",
                            "wall_s": t0.elapsed().as_secs_f64(),
                        }),
                        // the modular solver needs a square subsystem; the
                        // underdetermined h=1 cells fall back to the exact
                        // solver's particular-solution path
                        None => match measure_denominators(a, h, h_min + 1) {
                            Some(c) => serde_json::json!({
                                "a": c.a, "h": c.h, "b": c.b, "h_min": c.h_min,
                                "den_bits": c.den_bits,
                                "common_den_bits": c.common_den_bits,
                                "verified": c.verified,
                                "solver": "exact-fallback",
                                "wall_s": t0.elapsed().as_secs_f64(),
                            }),
                            None => serde_json::json!({
                                "a": a, "h": h, "b": a * a + 1, "h_min": h_min,
                                "verified": false, "skipped": "both solvers failed",
                                "wall_s": t0.elapsed().as_secs_f64(),
                            }),
                        },
                    }
                }
            };
            writeln!(writer, "{}", record).expect("write record");
            eprintln!(
                "a={a} h={h} b={} h_min={} den={} verified={} wall={:.2}s",
                record.get("b").and_then(|v| v.as_u64()).unwrap_or(0),
                record.get("h_min").and_then(|v| v.as_u64()).unwrap_or(0),
                record.get("common_den_bits").and_then(|v| v.as_u64()).unwrap_or(0),
                record.get("verified").and_then(|v| v.as_bool()).unwrap_or(false),
                record.get("wall_s").and_then(|v| v.as_f64()).unwrap_or(0.0),
            );
        }
    }
    writer.flush().expect("flush");
}