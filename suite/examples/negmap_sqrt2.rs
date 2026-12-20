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
//! This is a **single-walk** full-table rho, so the first repeated point
//! appears after `√(πn/2) ≈ 1.2533·√N` steps: that is the baseline `S`
//! target (not `√(π/4) = 0.886`, which is the parallel / distinguished-point
//! setting). Folding to `{P,−P}` halves the space, so the ideal negation
//! target is `√(πN/4) ≈ 0.8862·√N` and the ideal speedup is `√2`. Per-instance
//! `S` is near-exponentially distributed, so a single run's per-size speedups
//! carry wide bootstrap intervals — the report states them; do not read a
//! per-size ranking from one run.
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
const MAX_OPS: u64 = 1 << 26;

// Instances per size; override with NEGMAP_SEEDS. The per-instance rho cost S
// is near-exponentially distributed, so a tight pooled estimate needs many
// instances — the default is deliberately large.
fn seeds() -> u64 {
    std::env::var("NEGMAP_SEEDS")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(1024)
}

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

    // Single-walk full-table rho (not parallel/DP): the expected number of
    // steps to the first repeated point is √(πn/2) ≈ 1.2533·√N, so that —
    // NOT √(π/4) — is the baseline S target. Folding to {P,−P} halves the
    // space, so the ideal negation target is √(π·(N/2)/2) = √(πN/4) ≈
    // 0.8862·√N, and the ideal speedup is their ratio, √2.
    let ideal_base = (PI / 2.0).sqrt(); // ≈ 1.2533, single-walk full-table
    let ideal_neg = (PI / 4.0).sqrt(); // ≈ 0.8862

    let n_inst = seeds();
    println!(
        "negation-map √2 measurement — {n_inst} instances/size, r={R}, single-walk full-table rho, ops = group additions"
    );
    println!(
        "ideal S_base = √(π/2) = {ideal_base:.4} ; ideal S_neg = √(π/4) = {ideal_neg:.4} ; ideal speedup = √2 = {:.4}",
        2f64.sqrt()
    );
    println!("per-instance S is near-exponential; per-size speedups do not resolve — see the report for bootstrap CIs");
    println!();
    println!(
        "{:>5} {:>8} {:>10} {:>10} {:>22} {:>12}",
        "bits", "n", "S_base", "S_neg", "geomean(base/neg)", "neg restarts"
    );

    for bits in sizes {
        let mut base_s_sum = 0.0;
        let mut neg_s_sum = 0.0;
        let mut log_ratio_sum = 0.0;
        let mut neg_restarts = 0u64;
        let mut solved = 0u64;
        for seed in 0..n_inst {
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
            base_s_sum += base.group_ops as f64 / sqrt_n;
            neg_s_sum += neg.group_ops as f64 / sqrt_n;
            // Paired per-instance speedup, averaged in log space (geometric
            // mean) — the defensible paired statistic.
            log_ratio_sum += (base.group_ops as f64 / neg.group_ops as f64).ln();
            neg_restarts += neg.restarts as u64;
            solved += 1;
        }
        if solved == 0 {
            println!("{bits:>5}   (no instance converged under MAX_OPS)");
            continue;
        }
        let s_base = base_s_sum / solved as f64;
        let s_neg = neg_s_sum / solved as f64;
        let geomean = (log_ratio_sum / solved as f64).exp();
        println!(
            "{bits:>5} {solved:>8} {s_base:>10.4} {s_neg:>10.4} {geomean:>22.4} {neg_restarts:>12}"
        );
    }
}
