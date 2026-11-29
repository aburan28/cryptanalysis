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
//! ```text
//! cargo run --release --example sha2_characteristic_search -- \
//!     --steps 9 --words 0,1,2,3,8 --seeds 1,2,3 --out runs.jsonl
//! cargo run --release --example sha2_characteristic_search -- \
//!     --steps 20 --words 5,6,7,8,13 --seeds 1 --wall-seconds 600
//! ```

use clap::Parser;
use cryptanalysis_suite::cryptanalysis::sym_techniques::hash::characteristic_search::{
    satisfies, search, sfs_start, Chaining, Outcome, SearchOptions,
};
use cryptanalysis_suite::cryptanalysis::sym_techniques::hash::local_collision::Sha2Params;
use serde::Serialize;
use std::io::Write;

#[derive(Parser, Debug)]
struct Args {
    /// `sha256` or `sha512`.
    #[arg(long, default_value = "sha256")]
    hash: String,
    /// Steps to attack.
    #[arg(long)]
    steps: usize,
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
    let start = sfs_start(&p, args.steps, &args.words, &chaining);
    for &seed in &args.seeds {
        let opts = SearchOptions {
            seed,
            max_decisions: args.max_decisions,
            max_restarts: args.max_restarts,
            wall_seconds: args.wall_seconds,
            restart_first: args.restart_first,
            restart_on_phase_cross: !args.no_phase_cross_restart,
            trace: args.trace,
            eager_signs: !args.sequential,
            probe_leaf: !args.no_probe,
            ..SearchOptions::default()
        };
        let res = search(&start, &opts);
        let (o, x, d, f) = res.final_char.bit_census();
        let mut rec = Record {
            label: args.label.clone(),
            hash: p.name.into(),
            steps: args.steps,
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
        };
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
        writeln!(out, "{}", serde_json::to_string(&rec).unwrap()).unwrap();
        out.flush().unwrap();
    }
}
