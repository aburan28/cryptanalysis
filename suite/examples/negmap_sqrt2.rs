//! **How much of the √2 does the negation map actually keep?**
//!
//! On a generic prime-order curve `Aut(E) = {±1}`, so the only structural
//! saving a Pollard-rho walk has is the negation map: folding each point to
//! the canonical representative of its class `{P, −P}` halves the search
//! space, the classic `√2 ≈ 1.414×` speedup (Wiener–Zuccherato, SAC 1998).
//! Published cost figures for prime-field ECDLP challenges assume that
//! `√2` in full. This example measures what an implementation keeps of it,
//! in the suite's own unit `S = group operations / √N`, by running pure
//! rho with the fold off (`Fold::Identity`) and on (`Fold::Negation`) on
//! the *same* planted instances across a ladder of sizes.
//!
//! Both arms use [`cryptanalysis_suite::cryptanalysis::residual_walk::negation_rho_ops`]
//! — the suite's curve arithmetic, full-table collision detection, `r = 32`
//! adding walk — so the ratio is cited from the suite's controls, not a
//! second Python implementation (AGENTS.md, "Rust first").
//!
//! The ideal negation arm sits at `S = √(π/4)/√2 ≈ 0.627`; the baseline at
//! `√(π/4) ≈ 0.886`; a full `√2` would give a ratio of exactly `1/√2 =
//! 0.707`. What the table prints is how close the realised ratio comes, and
//! the gap is the shortfall the cost model should carry.
//!
//! ```text
//! cargo run --release --example negmap_sqrt2 -- 16 18 20 22
//! ```
//!
//! Note: this is a dev measurement that prints a table; it is not a
//! `bench.record/v1` run and does not write to the artifact store.

use std::f64::consts::PI;
use std::io::Write;

use cryptanalysis_suite::cryptanalysis::residual_walk::{generate_instance, negation_rho_ops};

const R: usize = 32;
const SEEDS: u64 = 64;
const MAX_OPS: u64 = 1 << 26;

fn main() {
    let sizes: Vec<u32> = std::env::args()
        .skip(1)
        .filter_map(|s| s.parse().ok())
        .filter(|&b| (14..=28).contains(&b))
        .collect();
    let sizes = if sizes.is_empty() {
        vec![16, 18, 20, 22]
    } else {
        sizes
    };

    // Optional raw-data sink for a bench.record/v1 run: one JSON line per
    // (bits, seed, arm). Set NEGMAP_RAW to the output path.
    let mut raw = std::env::var("NEGMAP_RAW")
        .ok()
        .map(|p| std::io::BufWriter::new(std::fs::File::create(p).expect("open NEGMAP_RAW")));

    let ideal_base = (PI / 4.0).sqrt(); // ≈ 0.8862
    let inv_sqrt2 = 1.0 / 2f64.sqrt(); // ≈ 0.7071

    println!(
        "negation-map √2 measurement — {SEEDS} instances/size, r={R}, full-table rho, ops = group additions"
    );
    println!(
        "ideal baseline S = √(π/4) = {ideal_base:.4} ; ideal negation S = {:.4} ; a full √2 gives ratio 1/√2 = {inv_sqrt2:.4}",
        ideal_base * inv_sqrt2
    );
    println!();
    println!(
        "{:>5} {:>12} {:>12} {:>9} {:>9} {:>10} {:>10}",
        "bits", "S_base", "S_neg", "ratio", "speedup", "%of√2", "neg restarts"
    );

    for bits in sizes {
        let mut base_ops = 0u64;
        let mut neg_ops = 0u64;
        let mut neg_restarts = 0u64;
        let mut base_s_sum = 0.0;
        let mut neg_s_sum = 0.0;
        let mut solved = 0u64;
        for seed in 0..SEEDS {
            let inst = generate_instance(bits, 1_000 + seed);
            let sqrt_n = (inst.curve.n as f64).sqrt();
            let (Some(base), Some(neg)) = (
                negation_rho_ops(&inst, R, seed, false, MAX_OPS),
                negation_rho_ops(&inst, R, seed, true, MAX_OPS),
            ) else {
                continue; // a walk that overran MAX_OPS is an infra stop, skip it
            };
            if base.recovered != inst.d || neg.recovered != inst.d {
                eprintln!("WRONG LOG at bits={bits} seed={seed} — aborting");
                std::process::exit(1);
            }
            if let Some(w) = raw.as_mut() {
                writeln!(
                    w,
                    "{{\"bits\":{bits},\"seed\":{seed},\"n\":{},\"base_ops\":{},\"neg_ops\":{},\"neg_restarts\":{},\"recovered\":{}}}",
                    inst.curve.n, base.group_ops, neg.group_ops, neg.restarts, inst.d
                )
                .expect("write raw");
            }
            base_ops += base.group_ops;
            neg_ops += neg.group_ops;
            neg_restarts += neg.restarts as u64;
            base_s_sum += base.group_ops as f64 / sqrt_n;
            neg_s_sum += neg.group_ops as f64 / sqrt_n;
            solved += 1;
        }
        if solved == 0 {
            println!("{bits:>5}   (no instance converged under MAX_OPS)");
            continue;
        }
        let s_base = base_s_sum / solved as f64;
        let s_neg = neg_s_sum / solved as f64;
        let ratio = neg_ops as f64 / base_ops as f64;
        let speedup = base_ops as f64 / neg_ops as f64;
        let pct_sqrt2 = 100.0 * speedup / 2f64.sqrt();
        println!(
            "{bits:>5} {s_base:>12.4} {s_neg:>12.4} {ratio:>9.4} {speedup:>9.4} {pct_sqrt2:>9.1} {neg_restarts:>10}"
        );
    }
}
