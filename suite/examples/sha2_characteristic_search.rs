//! Driver for the SHA-2 differential-characteristic search
//! (`sym_techniques::hash::characteristic_search`).
//!
//! For each seed, builds the semi-free-start start characteristic (`W_t`
//! may differ for `t` in `--words`, every other `W_t` equal; state free
//! except equal after the last step; chaining value equal and free, or
//! fixed to the standard IV), runs the three-phase guess-and-determine
//! search under the given budget and writes one JSON line: outcome, phase
//! reached, counters, bit census, the final characteristic as text lines,
//! and on `Pair` the chaining value and blocks with the IR verdicts at `n`
//! and `n + 1` (`semi_free_start::verify`) and the direct evaluation.
//!
//! Staged mode (`--staged`): first the message stage
//! (`message_search`: signed differences of the `W` words under the
//! schedule constraints only), then for each of up to `--msg-solutions`
//! message solutions the state stage from `staged_start` (`W` fixed to the
//! signed differences, `A`/`E` `?` inside `--a-window`/`--e-window` and `-`
//! outside), splitting the decision and wall budgets evenly; it stops at
//! the first pair. `--message-only` runs only the message stage and writes
//! one line per solution. `--start FILE` reads the start characteristic
//! (`Characteristic::parse` format) instead of building one.
//!
//! ```text
//! cargo run --release --example sha2_characteristic_search -- \
//!     --steps 9 --words 0,1,2,3,8 --seeds 1,2,3 --out runs.jsonl
//! cargo run --release --example sha2_characteristic_search -- \
//!     --steps 20 --words 5,6,7,8,13 --seeds 1 --wall-seconds 600
//! cargo run --release --example sha2_characteristic_search -- \
//!     --steps 21 --words 7,8,12,15,17 --message-only --msg-solutions 3
//! cargo run --release --example sha2_characteristic_search -- \
//!     --steps 21 --words 7,8,12,15,17 --staged --order step \
//!     --a-window 7..9 --e-window 7..13 --max-decisions 2000000 --wall-seconds 1e9
//! ```

use clap::Parser;
use cryptanalysis_suite::cryptanalysis::sym_techniques::hash::characteristic_search::{
    message_search, satisfies, search, sfs_start, staged_start_propagated, Chaining, Characteristic,
    DecisionOrder, MessageOptions, MessageResult, Outcome, SearchOptions, StepWindow,
};
use cryptanalysis_suite::cryptanalysis::sym_techniques::hash::local_collision::Sha2Params;
use serde::Serialize;
use std::io::Write;

#[derive(Parser, Debug)]
struct Args {
    /// `sha256` or `sha512`.
    #[arg(long, default_value = "sha256")]
    hash: String,
    /// Steps to attack (required unless `--start` gives them).
    #[arg(long)]
    steps: Option<usize>,
    /// Indices `t` of the message words `W_t` that may differ.
    #[arg(long, value_delimiter = ',')]
    words: Vec<usize>,
    /// `free` (equal, value free: semi-free-start) or `fixed` (the standard IV).
    #[arg(long, default_value = "free")]
    chaining: String,
    /// Seeds, one run each.
    #[arg(long, value_delimiter = ',', default_value = "1")]
    seeds: Vec<u64>,
    /// Decision budget per run.
    #[arg(long, default_value_t = 50_000_000)]
    max_decisions: u64,
    /// Restart budget per run.
    #[arg(long, default_value_t = 10_000_000)]
    max_restarts: u64,
    /// Wall-clock budget per run (seconds).
    #[arg(long, default_value_t = 60.0)]
    wall_seconds: f64,
    /// Contradictions before the first restart.
    #[arg(long, default_value_t = 200)]
    restart_first: u64,
    /// Backtrack from phase 2/3 into phase 1 instead of restarting.
    #[arg(long, default_value_t = false)]
    no_phase_cross_restart: bool,
    /// Strictly sequential phases (all of phase 1, then signs, then values)
    /// instead of deciding each new `x` bit's sign at once.
    #[arg(long, default_value_t = false)]
    sequential: bool,
    /// Sequential phases only: do not probe signs at the end of phase 1.
    #[arg(long, default_value_t = false)]
    no_probe: bool,
    /// Print phase transitions to stderr.
    #[arg(long, default_value_t = false)]
    trace: bool,
    /// Free-text label copied into every record.
    #[arg(long, default_value = "")]
    label: String,
    /// JSON-lines output file (appended); stdout if absent.
    #[arg(long)]
    out: Option<String>,
    /// Staged search: message stage, then state stage.
    #[arg(long, default_value_t = false)]
    staged: bool,
    /// Seed of the message stage (default: the run seed).
    #[arg(long)]
    msg_seed: Option<u64>,
    /// Message solutions to try in turn (`--staged`) or to emit
    /// (`--message-only`).
    #[arg(long, default_value_t = 1)]
    msg_solutions: usize,
    /// Decision budget of the message stage.
    #[arg(long, default_value_t = 10_000_000)]
    msg_max_decisions: u64,
    /// Steps `lo..hi` (inclusive) where `A_t` may differ (`--staged`).
    #[arg(long)]
    a_window: Option<String>,
    /// Steps `lo..hi` (inclusive) where `E_t` may differ (`--staged`).
    #[arg(long)]
    e_window: Option<String>,
    /// Phase-1 decision order: `default` or `step`.
    #[arg(long, default_value = "default")]
    order: String,
    /// Run only the message stage; one JSON line per solution.
    #[arg(long, default_value_t = false)]
    message_only: bool,
    /// Read the start characteristic from this file.
    #[arg(long)]
    start: Option<String>,
    /// Message stage without the XOR-difference linear rule.
    #[arg(long, default_value_t = false)]
    msg_no_xor_linear: bool,
    /// Message stage: every word of `--words` must differ (one difference
    /// group per word instead of one over the set).
    #[arg(long, default_value_t = false)]
    msg_every_word: bool,
}

fn parse_window(s: &str) -> StepWindow {
    let (lo, hi) = s.split_once("..").unwrap_or_else(|| panic!("window `{s}`: lo..hi"));
    let lo: isize = lo.trim().parse().expect("window lo");
    let hi: isize = hi.trim().trim_start_matches('=').parse().expect("window hi");
    lo..=hi
}

#[derive(Serialize)]
struct WordDiff {
    t: usize,
    diff: String,
    weight: usize,
}

#[derive(Serialize)]
struct MessageRecord {
    label: String,
    hash: String,
    stage: &'static str,
    steps: usize,
    words: Vec<usize>,
    seed: u64,
    outcome: String,
    exhausted: bool,
    solution_index: Option<usize>,
    diffs: Vec<WordDiff>,
    total_weight: Option<usize>,
    decisions: u64,
    contradictions: u64,
    last_contradiction: Option<String>,
    seconds: f64,
}

#[derive(Serialize)]
struct Record {
    label: String,
    hash: String,
    steps: usize,
    words: Vec<usize>,
    chaining_mode: String,
    seed: u64,
    outcome: String,
    exhausted: bool,
    phase_reached: u8,
    phase_decisions: [u64; 4],
    decisions: u64,
    contradictions: u64,
    restarts: u64,
    phase_cross_restarts: u64,
    probe_rounds: u64,
    probe_refutations: u64,
    eager_signs: bool,
    probe_leaf: bool,
    propagations: u64,
    max_depth: usize,
    seconds: f64,
    bits_open: usize,
    bits_x: usize,
    bits_dash: usize,
    bits_fixed: usize,
    two_bit_edges: usize,
    last_contradiction: Option<String>,
    characteristic: Vec<String>,
    chaining: Option<String>,
    m1: Option<String>,
    m2: Option<String>,
    satisfies_start: Option<bool>,
    satisfies_final: Option<bool>,
    verified_ir_at_n: Option<bool>,
    verified_ir_at_n_plus_1: Option<bool>,
    verified_direct: Option<bool>,
    staged: bool,
    msg_seed: Option<u64>,
    msg_weight: Option<usize>,
    msg_diffs: Option<Vec<String>>,
    a_window: Option<String>,
    e_window: Option<String>,
    order: String,
    msg_solution_index: Option<usize>,
}

/// Staged-run information copied into the record.
#[derive(Clone, Default)]
struct StagedInfo {
    msg_seed: Option<u64>,
    msg_weight: Option<usize>,
    msg_diffs: Option<Vec<String>>,
    msg_solution_index: Option<usize>,
}

fn message_records(args: &Args, p_name: &str, n: usize, seed: u64, r: &MessageResult) -> Vec<MessageRecord> {
    let base = |idx: Option<usize>, diffs: Vec<WordDiff>, tw: Option<usize>| MessageRecord {
        label: args.label.clone(),
        hash: p_name.into(),
        stage: "message",
        steps: n,
        words: args.words.clone(),
        seed,
        outcome: format!("{:?}", r.outcome),
        exhausted: r.exhausted,
        solution_index: idx,
        diffs,
        total_weight: tw,
        decisions: r.stats.decisions,
        contradictions: r.stats.contradictions,
        last_contradiction: r.contradiction.as_ref().map(|c| c.to_string()),
        seconds: r.stats.seconds,
    };
    if r.solutions.is_empty() {
        return vec![base(None, Vec::new(), None)];
    }
    r.solutions
        .iter()
        .enumerate()
        .map(|(i, s)| {
            let diffs = args
                .words
                .iter()
                .filter(|&&t| t < n)
                .map(|&t| WordDiff { t, diff: s.diff_string(t), weight: s.weights[t] })
                .collect();
            base(Some(i), diffs, Some(s.total_weight))
        })
        .collect()
}

fn main() {
    let args = Args::parse();
    let p = match args.hash.as_str() {
        "sha256" => Sha2Params::sha256(),
        "sha512" | "sha384" => Sha2Params::sha512(),
        x => panic!("--hash {x}: sha256 | sha512"),
    };
    let iv: [u64; 8] = if p.w == 32 {
        [0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19]
    } else {
        [
            0x6a09e667f3bcc908,
            0xbb67ae8584caa73b,
            0x3c6ef372fe94f82b,
            0xa54ff53a5f1d36f1,
            0x510e527fade682d1,
            0x9b05688c2b3e6c1f,
            0x1f83d9abfb41bd6b,
            0x5be0cd19137e2179,
        ]
    };
    let chaining = match args.chaining.as_str() {
        "free" => Chaining::Free,
        "fixed" => Chaining::Fixed(iv),
        x => panic!("--chaining {x}: free | fixed"),
    };
    let hexw = |ws: &[u64]| ws.iter().map(|&v| format!("{:0width$x}", v, width = p.w / 4)).collect::<String>();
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
    let order = match args.order.as_str() {
        "default" => DecisionOrder::Default,
        "step" => DecisionOrder::StepOrder,
        x => panic!("--order {x}: default | step"),
    };
    let a_win = args.a_window.as_deref().map(parse_window);
    let e_win = args.e_window.as_deref().map(parse_window);
    let file_start = args.start.as_ref().map(|path| {
        let txt = std::fs::read_to_string(path).expect("read --start");
        Characteristic::parse(&p, &txt).unwrap_or_else(|e| panic!("--start {path}: {e}"))
    });
    assert!(
        file_start.is_none() || !(args.staged || args.message_only),
        "--start cannot be combined with --staged or --message-only"
    );
    let steps = match (&file_start, args.steps) {
        (Some(ch), _) => ch.steps(),
        (None, Some(n)) => n,
        (None, None) => panic!("--steps is required without --start"),
    };
    let mut emit = |line: String| {
        writeln!(out, "{line}").unwrap();
        out.flush().unwrap();
    };
    for &seed in &args.seeds {
        let msg_seed = args.msg_seed.unwrap_or(seed);
        let msg_opts = MessageOptions {
            seed: msg_seed,
            max_decisions: args.msg_max_decisions,
            wall_seconds: args.wall_seconds,
            solutions: args.msg_solutions.max(1),
            xor_linear: !args.msg_no_xor_linear,
            every_word: args.msg_every_word,
            ..MessageOptions::default()
        };
        if args.message_only {
            let r = message_search(&p, steps, &args.words, &msg_opts);
            for rec in message_records(&args, p.name, steps, msg_seed, &r) {
                emit(serde_json::to_string(&rec).unwrap());
            }
            continue;
        }
        // (start, staged info) per attempt; `Err` = start refuted before the search.
        let mut attempts: Vec<(Result<Characteristic, String>, StagedInfo)> = Vec::new();
        let mut msg_failure: Option<MessageResult> = None;
        if args.staged {
            let r = message_search(&p, steps, &args.words, &msg_opts);
            if r.solutions.is_empty() {
                msg_failure = Some(r);
            } else {
                for (i, s) in r.solutions.iter().enumerate() {
                    let info = StagedInfo {
                        msg_seed: Some(msg_seed),
                        msg_weight: Some(s.total_weight),
                        msg_diffs: Some(args.words.iter().filter(|&&t| t < steps).map(|&t| s.diff_string(t)).collect()),
                        msg_solution_index: Some(i),
                    };
                    let st = staged_start_propagated(&p, steps, &args.words, &s.w, a_win.as_ref(), e_win.as_ref(), &chaining)
                        .map_err(|c| c.to_string());
                    attempts.push((st, info));
                }
            }
        } else {
            let st = file_start.clone().unwrap_or_else(|| sfs_start(&p, steps, &args.words, &chaining));
            attempts.push((Ok(st), StagedInfo::default()));
        }
        if let Some(r) = msg_failure {
            for rec in message_records(&args, p.name, steps, msg_seed, &r) {
                emit(serde_json::to_string(&rec).unwrap());
            }
            continue;
        }
        let k = attempts.len().max(1) as u64;
        for (start, info) in attempts {
            let opts = SearchOptions {
                seed,
                max_decisions: args.max_decisions / k,
                max_restarts: args.max_restarts,
                wall_seconds: args.wall_seconds / k as f64,
                restart_first: args.restart_first,
                restart_on_phase_cross: !args.no_phase_cross_restart,
                trace: args.trace,
                eager_signs: !args.sequential,
                probe_leaf: !args.no_probe,
                order,
                ..SearchOptions::default()
            };
            let start = match start {
                Ok(s) => s,
                Err(c) => {
                    // Template infeasible for this message solution.
                    let rec = serde_json::json!({
                        "label": args.label, "hash": p.name, "steps": steps, "words": args.words,
                        "chaining_mode": args.chaining, "seed": seed, "outcome": "TemplateContradiction",
                        "last_contradiction": c, "staged": true, "msg_seed": info.msg_seed,
                        "msg_weight": info.msg_weight, "msg_diffs": info.msg_diffs,
                        "a_window": args.a_window, "e_window": args.e_window, "order": args.order,
                        "msg_solution_index": info.msg_solution_index,
                    });
                    emit(rec.to_string());
                    continue;
                }
            };
            let res = search(&start, &opts);
            let (o, x, d, f) = res.final_char.bit_census();
            let mut rec = Record {
                label: args.label.clone(),
                hash: p.name.into(),
                steps,
                words: args.words.clone(),
                chaining_mode: args.chaining.clone(),
                seed,
                outcome: format!("{:?}", res.outcome),
                exhausted: res.exhausted,
                phase_reached: res.stats.phase_reached,
                phase_decisions: res.stats.phase_decisions,
                decisions: res.stats.decisions,
                contradictions: res.stats.contradictions,
                restarts: res.stats.restarts,
                phase_cross_restarts: res.stats.phase_cross_restarts,
                probe_rounds: res.stats.probe_rounds,
                probe_refutations: res.stats.probe_refutations,
                eager_signs: !args.sequential,
                probe_leaf: !args.no_probe,
                propagations: res.stats.propagations,
                max_depth: res.stats.max_depth,
                seconds: res.stats.seconds,
                bits_open: o,
                bits_x: x,
                bits_dash: d,
                bits_fixed: f,
                two_bit_edges: res.final_char.two_bit_edges(),
                last_contradiction: res.contradiction.as_ref().map(|c| c.to_string()),
                characteristic: res.final_char.render_lines(),
                chaining: None,
                m1: None,
                m2: None,
                satisfies_start: None,
                satisfies_final: None,
                verified_ir_at_n: None,
                verified_ir_at_n_plus_1: None,
                verified_direct: None,
                staged: args.staged,
                msg_seed: info.msg_seed,
                msg_weight: info.msg_weight,
                msg_diffs: info.msg_diffs,
                a_window: args.a_window.clone(),
                e_window: args.e_window.clone(),
                order: args.order.clone(),
                msg_solution_index: info.msg_solution_index,
            };
            let found = res.outcome == Outcome::Pair;
            if let (Outcome::Pair, Some(fp)) = (res.outcome, &res.pair) {
                rec.chaining = Some(hexw(&fp.chaining1));
                rec.m1 = Some(hexw(&fp.m1));
                rec.m2 = Some(hexw(&fp.m2));
                rec.satisfies_start = Some(fp.satisfies_start);
                rec.satisfies_final = Some(fp.satisfies_final);
                rec.verified_ir_at_n = fp.verified_ir_at_n;
                rec.verified_ir_at_n_plus_1 = fp.verified_ir_at_n_plus_1;
                rec.verified_direct = Some(
                    fp.chaining1 == fp.chaining2
                        && fp.direct_collision
                        && satisfies(&start, &fp.chaining1, &fp.m1, &fp.m2),
                );
            }
            emit(serde_json::to_string(&rec).unwrap());
            if found {
                break;
            }
        }
    }
}
