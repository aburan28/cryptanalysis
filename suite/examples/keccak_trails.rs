//! Driver for the Keccak-f\[1600\] kernel trail-core searches
//! (`cryptanalysis::sym_techniques::hash::keccak_trails`).
//!
//! One invocation runs one search (2 or 3 rounds, up to `--max-orbitals`
//! orbitals in `a_1`, at most `--max-states` states `a_1`) and writes one
//! JSON line per seed. The search itself is deterministic (fixed
//! enumeration order, ties broken by that order), so it runs once and is
//! independent of the seed; each seed drives the SplitMix64 stream of the
//! sampled check of the best trail on the real permutation. For three
//! rounds the record also carries the best core over the same `a_1` when
//! `a_2` may leave the kernel (`any_a2_*`, not sampled).
//!
//! ```text
//! cargo run --release --example keccak_trails -- \
//!     --rounds 2 --max-orbitals 1 --samples 1048576 --seeds 1
//! cargo run --release --example keccak_trails -- \
//!     --rounds 3 --max-orbitals 2 --max-states 200000 --seeds 1 --out runs.jsonl
//! ```

use clap::Parser;
use cryptanalysis_suite::cryptanalysis::sym_techniques::hash::keccak_trails::{
    kernel_three_round_cores, kernel_two_round_search, sample_trail_probability, State,
};
use serde::Serialize;
use std::io::Write;
use std::time::Instant;

#[derive(Parser, Debug)]
struct Args {
    /// Rounds of the trail core search (2 or 3).
    #[arg(long, default_value_t = 2)]
    rounds: usize,
    /// Orbitals in the kernel state `a_1` (1 or 2).
    #[arg(long, default_value_t = 1)]
    max_orbitals: usize,
    /// Budget: at most this many states `a_1` are examined.
    #[arg(long, default_value_t = u64::MAX)]
    max_states: u64,
    /// Random pairs for the sampled check of the best trail (0: skip).
    #[arg(long, default_value_t = 0)]
    samples: u64,
    /// Seeds, one record each (seed of the sampled check).
    #[arg(long, value_delimiter = ',', default_value = "1")]
    seeds: Vec<u64>,
    /// Free-text label copied into every record.
    #[arg(long, default_value = "")]
    label: String,
    /// JSON-lines output file (appended).
    #[arg(long)]
    out: Option<String>,
}

#[derive(Serialize)]
struct Record {
    label: String,
    rounds: usize,
    max_orbitals: usize,
    max_states: u64,
    seed: u64,
    examined: u64,
    skipped: u64,
    complete: bool,
    best_weight: Option<u32>,
    best_count: u64,
    best_by_orbitals: Vec<Option<u32>>,
    a2_candidates: Option<u64>,
    a2_in_kernel: Option<u64>,
    best_any_a2_weight: Option<u32>,
    best_any_a2_count: Option<u64>,
    any_a2_trail_valid: Option<bool>,
    any_a2_trail_states: Option<Vec<Vec<String>>>,
    any_a2_round_weights: Option<Vec<u32>>,
    search_seconds: f64,
    best_trail_valid: Option<bool>,
    best_trail_states: Option<Vec<Vec<String>>>,
    round_weights: Option<Vec<u32>>,
    trail_weight: Option<u32>,
    core_weight: Option<u32>,
    sample_hits: Option<u64>,
    samples: Option<u64>,
    predicted_probability: Option<f64>,
    expected_hits: Option<f64>,
    sample_seconds: Option<f64>,
}

fn hex_state(s: &State) -> Vec<String> {
    s.iter().map(|l| format!("{l:016x}")).collect()
}

fn main() {
    let args = Args::parse();
    assert!(args.rounds == 2 || args.rounds == 3, "--rounds 2|3");
    assert!(
        args.max_orbitals == 1 || args.max_orbitals == 2,
        "--max-orbitals 1|2"
    );
    let mut out: Box<dyn Write> = match &args.out {
        Some(path) => Box::new(
            std::fs::OpenOptions::new()
                .create(true)
                .append(true)
                .open(path)
                .expect("open --out"),
        ),
        None => Box::new(std::io::stdout()),
    };
    let t0 = Instant::now();
    let rep = if args.rounds == 2 {
        kernel_two_round_search(args.max_orbitals, args.max_states)
    } else {
        kernel_three_round_cores(args.max_orbitals, args.max_states)
    };
    let search_seconds = t0.elapsed().as_secs_f64();
    let best = rep.best_cores.first();
    let three = args.rounds == 3;
    // Three rounds: best core when a_2 may leave the kernel (not sampled).
    let any = rep.best_any_a2_cores.first();
    for &seed in &args.seeds {
        let (hits, n, secs) = match best {
            Some(t) if args.samples > 0 => {
                let t1 = Instant::now();
                let (h, n) = sample_trail_probability(t, args.samples, seed);
                (Some(h), Some(n), Some(t1.elapsed().as_secs_f64()))
            }
            _ => (None, None, None),
        };
        let p = best.map(|t| 2f64.powi(-(t.weight() as i32)));
        let rec = Record {
            label: args.label.clone(),
            rounds: args.rounds,
            max_orbitals: args.max_orbitals,
            max_states: args.max_states,
            seed,
            examined: rep.examined,
            skipped: rep.skipped,
            complete: rep.complete,
            best_weight: rep.best_weight,
            best_count: rep.best_count,
            best_by_orbitals: rep.best_by_orbitals.clone(),
            a2_candidates: three.then_some(rep.a2_candidates),
            a2_in_kernel: three.then_some(rep.a2_in_kernel),
            best_any_a2_weight: if three { rep.best_any_a2_weight } else { None },
            best_any_a2_count: three.then_some(rep.best_any_a2_count),
            any_a2_trail_valid: any.map(|t| t.is_valid()),
            any_a2_trail_states: any.map(|t| t.states.iter().map(hex_state).collect()),
            any_a2_round_weights: any.map(|t| t.round_weights()),
            search_seconds,
            best_trail_valid: best.map(|t| t.is_valid()),
            best_trail_states: best.map(|t| t.states.iter().map(hex_state).collect()),
            round_weights: best.map(|t| t.round_weights()),
            trail_weight: best.map(|t| t.weight()),
            core_weight: best.map(|t| t.core_weight()),
            sample_hits: hits,
            samples: n,
            predicted_probability: p,
            expected_hits: match (p, n) {
                (Some(p), Some(n)) => Some(p * n as f64),
                _ => None,
            },
            sample_seconds: secs,
        };
        writeln!(out, "{}", serde_json::to_string(&rec).unwrap()).unwrap();
        eprintln!(
            "rounds={} orbitals<={} examined={} skipped={} best={:?} count={} hits={:?}/{:?} {:.1}s",
            rec.rounds,
            rec.max_orbitals,
            rec.examined,
            rec.skipped,
            rec.best_weight,
            rec.best_count,
            rec.sample_hits,
            rec.samples,
            search_seconds
        );
    }
}
