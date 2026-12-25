//! Driver for the SHA-2 local-collision semi-free-start route with its
//! differential trail (workspace `docs/notes/sha3-sha512-trails-20261129/`).
//!
//! For each step count `n` and seed, runs `sfs_by_local_collision` (route 1:
//! one 9-step local collision placed by the message-schedule table, with the
//! Nikolić–Biryukov value conditions), checks the pair through the crate's IR
//! evaluator *and* through an independent direct `u64` evaluation written in
//! this file, and records the trail: `dW_t` (XOR and modular), `dA_t`, `dE_t`
//! for every step, plus the placement table and the step frontier.
//!
//! ```text
//! cargo run --release --example sha2_local_collision_trail -- \
//!     --hash sha512 --steps 9,10,...,22 --seeds 1,2,3 --out runs.jsonl
//! ```

use clap::Parser;
use cryptanalysis_suite::cryptanalysis::sym_techniques::hash::local_collision::Sha2Params;
use cryptanalysis_suite::cryptanalysis::sym_techniques::hash::semi_free_start::{
    placement_table, sfs_by_local_collision, verify, SfsCollision,
};
use serde::Serialize;
use std::io::Write;
use std::time::Instant;

#[derive(Parser, Debug)]
struct Args {
    /// `sha256` or `sha512` (SHA-384 and SHA-512/t share SHA-512's compression function).
    #[arg(long, default_value = "sha512")]
    hash: String,
    /// Step counts to attempt.
    #[arg(long, value_delimiter = ',')]
    steps: Vec<usize>,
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
    hash: String,
    word_bits: usize,
    steps: usize,
    seed: u64,
    status: String,
    seconds: f64,
    placement_table: Vec<(usize, usize)>,
    verified_ir_at_n: Option<bool>,
    verified_ir_at_n_plus_1: Option<bool>,
    verified_direct_at_n: Option<bool>,
    verified_direct_at_n_plus_1: Option<bool>,
    chaining: Option<String>,
    m1: Option<String>,
    m2: Option<String>,
    /// Steps `t` with `dW_t != 0`.
    diff_words: Option<Vec<usize>>,
    /// Hamming weight of the XOR difference per word, over the whole trail.
    dw_xor_weight_total: Option<u32>,
    dw_xor: Option<Vec<String>>,
    dw_mod: Option<Vec<String>>,
    da_xor: Option<Vec<String>>,
    de_xor: Option<Vec<String>>,
    /// Steps after which `A` / `E` differ.
    a_diff_steps: Option<Vec<usize>>,
    e_diff_steps: Option<Vec<usize>>,
}

fn words_be(bytes: &[u8], w: usize) -> Vec<u64> {
    let b = w / 8;
    bytes
        .chunks(b)
        .map(|c| c.iter().fold(0u64, |acc, &x| (acc << 8) | x as u64))
        .collect()
}

/// Independent direct evaluation of `n` steps (not the crate's IR): the
/// state after every step, from the chaining value and the 16-word block.
fn direct_states(p: &Sha2Params, h: &[u64; 8], block: &[u64; 16], n: usize) -> (Vec<u64>, Vec<[u64; 8]>) {
    let w = p.expand(block, n.max(16));
    let mut s = *h;
    let mut states = Vec::with_capacity(n);
    for t in 0..n {
        s = p.step(&s, w[t], p.k[t]);
        states.push(s);
    }
    (w, states)
}

fn direct_collides(p: &Sha2Params, c: &SfsCollision, n: usize) -> bool {
    let h: [u64; 8] = words_be(&c.chaining, p.w).try_into().unwrap();
    let b1: [u64; 16] = words_be(&c.m1, p.w).try_into().unwrap();
    let b2: [u64; 16] = words_be(&c.m2, p.w).try_into().unwrap();
    let (_, s1) = direct_states(p, &h, &b1, n);
    let (_, s2) = direct_states(p, &h, &b2, n);
    let read = n.min(16);
    b1[..read] != b2[..read] && s1[n - 1] == s2[n - 1]
}

fn main() {
    let args = Args::parse();
    let p = match args.hash.as_str() {
        "sha256" => Sha2Params::sha256(),
        "sha512" | "sha384" => Sha2Params::sha512(),
        x => panic!("--hash {x}: sha256 | sha512"),
    };
    let hexw = |v: u64| format!("{:0width$x}", v & p.mask(), width = p.w / 4);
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
    let table = placement_table(&p);
    for &n in &args.steps {
        for &seed in &args.seeds {
            let t0 = Instant::now();
            let found = sfs_by_local_collision(&p, n, seed);
            let seconds = t0.elapsed().as_secs_f64();
            let mut rec = Record {
                label: args.label.clone(),
                arm: "route1-local-collision-placement".into(),
                hash: p.name.into(),
                word_bits: p.w,
                steps: n,
                seed,
                status: if found.is_some() { "Found".into() } else { "NoPlacement".into() },
                seconds,
                placement_table: table.clone(),
                verified_ir_at_n: None,
                verified_ir_at_n_plus_1: None,
                verified_direct_at_n: None,
                verified_direct_at_n_plus_1: None,
                chaining: None,
                m1: None,
                m2: None,
                diff_words: None,
                dw_xor_weight_total: None,
                dw_xor: None,
                dw_mod: None,
                da_xor: None,
                de_xor: None,
                a_diff_steps: None,
                e_diff_steps: None,
            };
            if let Some(c) = found {
                let longer = SfsCollision {
                    steps: n + 1,
                    ..c.clone()
                };
                rec.verified_ir_at_n = Some(verify(&p, &c));
                rec.verified_ir_at_n_plus_1 = Some(verify(&p, &longer));
                rec.verified_direct_at_n = Some(direct_collides(&p, &c, n));
                rec.verified_direct_at_n_plus_1 = Some(direct_collides(&p, &c, n + 1));
                let h: [u64; 8] = words_be(&c.chaining, p.w).try_into().unwrap();
                let b1: [u64; 16] = words_be(&c.m1, p.w).try_into().unwrap();
                let b2: [u64; 16] = words_be(&c.m2, p.w).try_into().unwrap();
                let (w1, s1) = direct_states(&p, &h, &b1, n + 1);
                let (w2, s2) = direct_states(&p, &h, &b2, n + 1);
                let dw_xor: Vec<u64> = (0..n + 1).map(|t| w1[t] ^ w2[t]).collect();
                let dw_mod: Vec<u64> = (0..n + 1).map(|t| w2[t].wrapping_sub(w1[t]) & p.mask()).collect();
                let da: Vec<u64> = (0..n + 1).map(|t| s1[t][0] ^ s2[t][0]).collect();
                let de: Vec<u64> = (0..n + 1).map(|t| s1[t][4] ^ s2[t][4]).collect();
                rec.diff_words = Some((0..n + 1).filter(|&t| dw_xor[t] != 0).collect());
                rec.dw_xor_weight_total = Some(dw_xor.iter().map(|x| x.count_ones()).sum());
                rec.a_diff_steps = Some((0..n + 1).filter(|&t| da[t] != 0).collect());
                rec.e_diff_steps = Some((0..n + 1).filter(|&t| de[t] != 0).collect());
                rec.dw_xor = Some(dw_xor.iter().map(|&x| hexw(x)).collect());
                rec.dw_mod = Some(dw_mod.iter().map(|&x| hexw(x)).collect());
                rec.da_xor = Some(da.iter().map(|&x| hexw(x)).collect());
                rec.de_xor = Some(de.iter().map(|&x| hexw(x)).collect());
                rec.chaining = Some(hex::encode(&c.chaining));
                rec.m1 = Some(hex::encode(&c.m1));
                rec.m2 = Some(hex::encode(&c.m2));
            }
            let line = serde_json::to_string(&rec).unwrap();
            writeln!(out, "{line}").unwrap();
            eprintln!(
                "{} n={} seed={} {} {:.3}s ir={:?}/{:?} direct={:?}/{:?} words={:?}",
                p.name,
                n,
                seed,
                rec.status,
                rec.seconds,
                rec.verified_ir_at_n,
                rec.verified_ir_at_n_plus_1,
                rec.verified_direct_at_n,
                rec.verified_direct_at_n_plus_1,
                rec.diff_words
            );
        }
    }
}
