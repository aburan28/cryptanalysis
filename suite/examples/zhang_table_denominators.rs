//! Stage B baseline runner: measure the Lemma 6.1 table-weight denominators
//! across the cell family (the frozen protocol is
//! `ecdlp-ideas/zhang-l-half-sphere-sums-20261216/stage-b/PROTOCOL.md`).
//!
//! ```text
//! cargo run --release --example zhang_table_denominators -- --h1 2:8 --h2 2:6 --h3 2:4 --out results.jsonl
//! ```

use std::io::Write;
use std::time::Instant;

use clap::Parser;
use cryptanalysis_suite::cryptanalysis::zhang_table_denominators::{
    measure_denominators, DenominatorCell,
};
use cryptanalysis_suite::cryptanalysis::zhang_weight_tables::{coset_orbits, min_table_length, Cell};

#[derive(Parser, Debug)]
struct Args {
    /// `A_min:A_max` for h = 1 (even A only), or empty to skip.
    #[arg(long, default_value = "2:8")]
    h1: String,
    /// `A_min:A_max` for h = 2.
    #[arg(long, default_value = "2:6")]
    h2: String,
    /// `A_min:A_max` for h = 3.
    #[arg(long, default_value = "2:4")]
    h3: String,
    /// Search cap as a multiple of the number of orbit rows (the search
    /// doubles from `rows` up to this multiple, then the paper bound), as in
    /// ZS-1a.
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

/// ZS-1a's minimal length for the cell, with the same doubling search.
fn zs1a_cell(a: u64, h: usize, cap_mult: usize) -> Cell {
    let (reps, _) = coset_orbits(a);
    let n = reps.len();
    let rows = (0..h).fold(1usize, |acc, i| acc * (n + i) / (i + 1)); // multisets
    let mut hmax = rows.max(8);
    loop {
        let cell = min_table_length(a, h, hmax.min(cell_h_paper(a, h)));
        if cell.h_min.is_some() || hmax >= cell_h_paper(a, h) || hmax >= rows * cap_mult {
            return cell;
        }
        hmax *= 2;
    }
}

fn cell_h_paper(a: u64, h: usize) -> usize {
    let b = (a * a + 1) as usize;
    (h * (4 * b) * (4 * b)) / 12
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
            let h_paper = cell_h_paper(a, h);
            let t0 = Instant::now();
            let zs1a = zs1a_cell(a, h, args.cap_rows_multiple);
            // exact measurement at the found minimal length (the paper bound
            // only as a fallback cap when the modular search found nothing)
            let cell: Option<DenominatorCell> = zs1a.h_min.and_then(|hm| {
                measure_denominators(a, h, hm.max(h_paper.min(4096)))
            });
            let wall = t0.elapsed().as_secs_f64();
            let record = match cell {
                Some(c) => serde_json::json!({
                    "a": c.a, "h": c.h, "b": c.b,
                    "h_min": c.h_min, "h_paper": h_paper,
                    "h_min_zs1a": zs1a.h_min,
                    "den_bits": c.den_bits,
                    "common_den_bits": c.common_den_bits,
                    "verified": c.verified,
                    "underdetermined": zs1a.rows < c.h_min + 1,
                    "wall_s": wall,
                }),
                None => serde_json::json!({
                    "a": a, "h": h, "b": a * a + 1,
                    "h_paper": h_paper, "h_min_zs1a": zs1a.h_min,
                    "verified": false, "skipped": "no exact solution within cap",
                    "wall_s": wall,
                }),
            };
            writeln!(writer, "{}", record).expect("write record");
            eprintln!(
                "a={a} h={h} b={} h_min={} den={} verified={} wall={wall:.2}s",
                a * a + 1,
                record.get("h_min").and_then(|v| v.as_u64()).unwrap_or(0),
                record.get("common_den_bits").and_then(|v| v.as_u64()).unwrap_or(0),
                record.get("verified").and_then(|v| v.as_bool()).unwrap_or(false),
            );
        }
    }
    writer.flush().expect("flush");
}