//! ZS-1a runner: minimal common-weight table length `H_min(B, h)` on a
//! ladder, as JSON lines. Exact computation; no randomness.
//!
//!   cargo run --release --example zhang_weight_tables -- --h1 2:32 --h2 2:16 --h3 2:6 --out results.jsonl

use std::fs::OpenOptions;
use std::io::Write;
use std::time::Instant;

use clap::Parser;
use cryptanalysis_suite::cryptanalysis::zhang_weight_tables::{min_table_length, Cell};

#[derive(Parser, Debug)]
struct Args {
    /// `A_min:A_max` for h = 1 (even A only), or empty to skip.
    #[arg(long, default_value = "2:32")]
    h1: String,
    #[arg(long, default_value = "2:16")]
    h2: String,
    #[arg(long, default_value = "2:6")]
    h3: String,
    /// Search cap as a multiple of the number of orbit rows (the search
    /// doubles from `rows` up to this multiple, then the paper bound).
    #[arg(long, default_value_t = 64)]
    cap_rows_multiple: usize,
    #[arg(long)]
    out: String,
    #[arg(long, default_value = "")]
    commit: String,
}

fn range(s: &str) -> Vec<u64> {
    if s.is_empty() {
        return vec![];
    }
    let (lo, hi) = s.split_once(':').expect("lo:hi");
    let (lo, hi): (u64, u64) = (lo.parse().unwrap(), hi.parse().unwrap());
    (lo..=hi).filter(|a| a % 2 == 0).collect()
}

fn run_cell(a: u64, h: usize, cap_mult: usize) -> (Cell, f64) {
    let t0 = Instant::now();
    let b = a * a + 1;
    let h_paper = (h * (4 * b as usize) * (4 * b as usize)) / 12;
    // rows ~ orbits; start the search at that scale and grow
    let (reps, _) = cryptanalysis_suite::cryptanalysis::zhang_weight_tables::coset_orbits(a);
    let n = reps.len();
    let rows = (0..h).fold(1usize, |acc, i| acc * (n + i) / (i + 1)); // multisets
    let mut hmax = rows.max(8);
    loop {
        let cell = min_table_length(a, h, hmax.min(h_paper));
        if cell.h_min.is_some() || hmax >= h_paper || hmax >= rows * cap_mult {
            return (cell, t0.elapsed().as_secs_f64());
        }
        hmax *= 2;
    }
}

fn main() {
    let args = Args::parse();
    let mut out = OpenOptions::new().create(true).append(true).open(&args.out).expect("open");
    for (h, spec) in [(1usize, &args.h1), (2, &args.h2), (3, &args.h3)] {
        for a in range(spec) {
            let (c, wall) = run_cell(a, h, args.cap_rows_multiple);
            let rec = serde_json::json!({
                "study": "zhang-zs1a", "commit": args.commit, "a": c.a, "b": c.b, "h": c.h, "rows": c.rows,
                "h_min": c.h_min, "rank_at_min": c.rank_at_min, "h_paper": c.h_paper, "hmax_searched": c.hmax,
                "ratio_paper_over_min": c.h_min.map(|m| c.h_paper as f64 / (m.max(1) as f64)),
                "wall_s": wall,
            });
            writeln!(out, "{}", rec).unwrap();
            out.flush().unwrap();
            eprintln!(
                "A={} B={} h={} rows={} H_min={:?} rank={:?} H_paper={} searched<= {} wall={:.1}s",
                c.a, c.b, c.h, c.rows, c.h_min, c.rank_at_min, c.h_paper, c.hmax, wall
            );
        }
    }
}
