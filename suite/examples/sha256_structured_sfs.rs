//! Driver for the SHA-256 structured-SAT semi-free-start experiment
//! (workspace `docs/notes/sha256-collision-20261128/`).
//!
//! One invocation runs one cell: a step count, an arm (the unguided
//! baseline `sfs_by_sat`, or the structured search with a word set and
//! optional register windows) and a list of seeds, each with the same
//! conflict budget. Every run is written as one JSON line, including the
//! pair (hex) when found, the IR verification verdict at `n` and at
//! `n + 1` (the latter must be false), and the XOR characteristic.
//!
//! ```text
//! cargo run --release --example sha256_structured_sfs -- \
//!     --steps 20 --words 5,6,7,8,13 --a-steps 5 --e-steps 5,6,7,8 \
//!     --first-diff 5:0:+ --budget 2000000 --seeds 1,2,3 --out runs.jsonl
//! cargo run --release --example sha256_structured_sfs -- \
//!     --steps 19 --baseline --budget 1500000 --seeds 1,2,3 --out runs.jsonl
//! ```

use clap::Parser;
use cryptanalysis_suite::cryptanalysis::sat::SolveResult;
use cryptanalysis_suite::cryptanalysis::sym_techniques::hash::local_collision::Sha2Params;
use cryptanalysis_suite::cryptanalysis::sym_techniques::hash::semi_free_start::{
    sfs_by_sat, verify, SatOptions, SfsCollision,
};
use cryptanalysis_suite::cryptanalysis::sym_techniques::hash::structured_sfs::{
    structured_gd, structured_sfs, Branching, GdOptions, StructuredSpec,
};
use serde::Serialize;
use std::io::Write;

#[derive(Parser, Debug)]
struct Args {
    /// Steps of SHA-256 to attack.
    #[arg(long)]
    steps: usize,
    /// Unguided baseline (`sfs_by_sat`, every read word may differ).
    #[arg(long, default_value_t = false)]
    baseline: bool,
    /// Structured arm: comma-separated indices of the words `W_t` that may differ.
    #[arg(long, value_delimiter = ',')]
    words: Vec<usize>,
    /// Steps after which `A` may differ (empty: unconstrained).
    #[arg(long, value_delimiter = ',')]
    a_steps: Vec<usize>,
    /// Steps after which `E` may differ (empty: unconstrained).
    #[arg(long, value_delimiter = ',')]
    e_steps: Vec<usize>,
    /// Pin `W'_word = W_word +- 2^bit`, written `word:bit:+` or `word:bit:-`.
    #[arg(long)]
    first_diff: Option<String>,
    /// Conflict budget per run.
    #[arg(long, default_value_t = 1_000_000)]
    budget: u64,
    /// Structured arm branching order: `activity`, `inputs` or `diffs`.
    #[arg(long, default_value = "diffs")]
    branch: String,
    /// Structured arm: state-centric encoding of steps 0..15 (free A registers,
    /// derived message words).
    #[arg(long, default_value_t = false)]
    state_centric: bool,
    /// Structured arm: guess-and-determine over the difference variables with
    /// bounded SAT lookahead instead of one CDCL run.
    #[arg(long, default_value_t = false)]
    gd: bool,
    /// Guess-and-determine: conflict budget of each lookahead solve.
    #[arg(long, default_value_t = 50_000)]
    lookahead: u64,
    /// Guess-and-determine: maximum number of bounded solves.
    #[arg(long, default_value_t = 4000)]
    max_solves: usize,
    /// Seeds, one run each.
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
    arm: String,
    gd_solves: Option<usize>,
    gd_forced_differences: Option<usize>,
    gd_backtracks: Option<usize>,
    gd_lookahead: Option<u64>,
    steps: usize,
    words: Vec<usize>,
    a_steps: Option<Vec<usize>>,
    e_steps: Option<Vec<usize>>,
    first_diff: Option<String>,
    branching: String,
    state_centric: bool,
    seed: u64,
    budget: u64,
    status: String,
    vars: u32,
    clauses: usize,
    conflicts: u64,
    decisions: Option<u64>,
    seconds: f64,
    verified_at_n: Option<bool>,
    verified_at_n_plus_1: Option<bool>,
    chaining: Option<String>,
    m1: Option<String>,
    m2: Option<String>,
    dw: Option<Vec<String>>,
    da: Option<Vec<String>>,
    de: Option<Vec<String>>,
}

fn parse_first_diff(s: &str) -> (usize, usize, bool) {
    let parts: Vec<&str> = s.split(':').collect();
    assert_eq!(parts.len(), 3, "first-diff is word:bit:+|-");
    (
        parts[0].parse().unwrap(),
        parts[1].parse().unwrap(),
        match parts[2] {
            "+" => true,
            "-" => false,
            x => panic!("sign {x}"),
        },
    )
}

fn status_name(s: SolveResult) -> String {
    format!("{s:?}")
}

fn verdicts(p: &Sha2Params, c: &Option<SfsCollision>) -> (Option<bool>, Option<bool>) {
    match c {
        None => (None, None),
        Some(c) => {
            let at_n = verify(p, c);
            let longer = SfsCollision {
                steps: c.steps + 1,
                ..c.clone()
            };
            let at_n1 = if c.steps < 64 { verify(p, &longer) } else { false };
            (Some(at_n), Some(at_n1))
        }
    }
}

fn main() {
    let args = Args::parse();
    let p = Sha2Params::sha256();
    let first_diff = args.first_diff.as_deref().map(parse_first_diff);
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
    for &seed in &args.seeds {
        let rec = if args.baseline {
            let r = sfs_by_sat(
                &p,
                args.steps,
                &SatOptions {
                    equal_words: vec![],
                    conflict_budget: args.budget,
                    seed,
                    first_diff,
                },
            );
            let (v, v1) = verdicts(&p, &r.collision);
            let c = r.collision.as_ref();
            Record {
                label: args.label.clone(),
                arm: "baseline-unguided-ir-sat".into(),
                gd_solves: None,
                gd_forced_differences: None,
                gd_backtracks: None,
                gd_lookahead: None,
                steps: args.steps,
                words: (0..args.steps.min(16)).collect(),
                a_steps: None,
                e_steps: None,
                first_diff: args.first_diff.clone(),
                branching: "activity".into(),
                state_centric: false,
                seed,
                budget: args.budget,
                status: status_name(r.status),
                vars: r.vars,
                clauses: r.clauses,
                conflicts: r.conflicts,
                decisions: None,
                seconds: r.seconds,
                verified_at_n: v,
                verified_at_n_plus_1: v1,
                chaining: c.map(|c| hex::encode(&c.chaining)),
                m1: c.map(|c| hex::encode(&c.m1)),
                m2: c.map(|c| hex::encode(&c.m2)),
                dw: None,
                da: None,
                de: None,
            }
        } else {
            assert!(!args.words.is_empty(), "--words required without --baseline");
            let spec = StructuredSpec {
                steps: args.steps,
                diff_words: args.words.clone(),
                a_diff_steps: (!args.a_steps.is_empty()).then(|| args.a_steps.clone()),
                e_diff_steps: (!args.e_steps.is_empty()).then(|| args.e_steps.clone()),
                first_diff,
                chaining: None,
                conflict_budget: args.budget,
                seed,
                state_centric: args.state_centric,
                branching: match args.branch.as_str() {
                    "activity" => Branching::Activity,
                    "inputs" => Branching::InputsFirst,
                    "diffs" => Branching::DifferencesFirst,
                    x => panic!("--branch {x}: activity | inputs | diffs"),
                },
            };
            let (r, gd_trace) = if args.gd {
                let (r, t) = structured_gd(
                    &p,
                    &spec,
                    &GdOptions {
                        lookahead_budget: args.lookahead,
                        final_budget: args.budget,
                        max_solves: args.max_solves,
                    },
                );
                (r, Some(t))
            } else {
                (structured_sfs(&p, &spec), None)
            };
            let (v, v1) = verdicts(&p, &r.collision);
            let c = r.collision.as_ref();
            let hexw = |v: &Vec<u32>| v.iter().map(|x| format!("{x:08x}")).collect::<Vec<_>>();
            Record {
                label: args.label.clone(),
                arm: if args.gd {
                    "structured-gd-sat-lookahead".into()
                } else {
                    "structured-direct-cnf".into()
                },
                gd_solves: gd_trace.as_ref().map(|t| t.solves),
                gd_forced_differences: gd_trace.as_ref().map(|t| t.forced_differences),
                gd_backtracks: gd_trace.as_ref().map(|t| t.backtracks),
                gd_lookahead: args.gd.then_some(args.lookahead),
                steps: args.steps,
                words: args.words.clone(),
                a_steps: spec.a_diff_steps.clone(),
                e_steps: spec.e_diff_steps.clone(),
                first_diff: args.first_diff.clone(),
                branching: format!("{:?}", spec.branching),
                state_centric: spec.state_centric,
                seed,
                budget: args.budget,
                status: status_name(r.status),
                vars: r.vars,
                clauses: r.clauses,
                conflicts: r.conflicts,
                decisions: Some(r.decisions),
                seconds: r.seconds,
                verified_at_n: v,
                verified_at_n_plus_1: v1,
                chaining: c.map(|c| hex::encode(&c.chaining)),
                m1: c.map(|c| hex::encode(&c.m1)),
                m2: c.map(|c| hex::encode(&c.m2)),
                dw: r.characteristic.as_ref().map(|ch| hexw(&ch.dw)),
                da: r.characteristic.as_ref().map(|ch| hexw(&ch.da)),
                de: r.characteristic.as_ref().map(|ch| hexw(&ch.de)),
            }
        };
        let line = serde_json::to_string(&rec).unwrap();
        writeln!(out, "{line}").unwrap();
        eprintln!(
            "{} n={} seed={} {} conflicts={} {:.1}s verified={:?}",
            rec.arm, rec.steps, rec.seed, rec.status, rec.conflicts, rec.seconds, rec.verified_at_n
        );
    }
}
