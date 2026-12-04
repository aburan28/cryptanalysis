//! The family of line relations `y − L(x)` on `y^m = F(x)` over `F_p`
//! (`ic hec` item 31): collect distinct line relations at bound `B` with the
//! run's parameters (`ℓ` of the smallest residual, prescribed places of
//! degree `≤ B`) in chunks, and report after each chunk the trials, smooth
//! lines and duplicates, until `count` relations or the run's stall rule.
//! Set against the plan's `line_capacity` (`p^(ℓ+1)` lines times the
//! probability that a whole zero divisor splits). Single runs, not
//! benchmark records. [pcc:unverified]
//!
//! Usage: `cargo run --release --example hec_line_family -- p m B count c0 c1 ... cn`
//! (the coefficients of `F`, constant first; `F` monic and squarefree).
use cryptanalysis_suite::highgenus::ic::build_factor_base;
use cryptanalysis_suite::highgenus::kummer::SuperellipticCurve;
use cryptanalysis_suite::highgenus::lines::{
    best_line_degree, collect_line_relations, vertical_relations, LineParams,
};
use cryptanalysis_suite::highgenus::{fp::Fp, poly::Poly};
use rand::{rngs::StdRng, SeedableRng};
use std::collections::HashSet;
use std::time::Instant;

fn main() {
    let a: Vec<u64> = std::env::args()
        .skip(1)
        .map(|s| s.parse().expect("integers"))
        .collect();
    assert!(a.len() >= 6, "usage: p m B count c0 c1 ... cn");
    let (p, m, b, count) = (a[0], a[1] as u32, a[2] as usize, a[3] as usize);
    let k = Fp::new(p).expect("prime p");
    let f = Poly::from_coeffs(a[4..].to_vec(), &k);
    let n = a.len() - 5;
    let c = SuperellipticCurve::from_squarefree(k, m, f).expect("a curve");
    let mut rng = StdRng::seed_from_u64(1);
    let fb = build_factor_base(&c, b, &mut rng).expect("a factor base");
    let mut by_degree = vec![0usize; b + 1];
    for place in &fb.places {
        by_degree[place.degree] += 1;
    }
    let vertical = vertical_relations(&c, &fb).len();
    let (ell, r) = best_line_degree(m, n);
    println!(
        "y^{m} = F(x), deg F = {n}, over F_{p}: genus {}, B = {b}, {} places {by_degree:?}, \
         {vertical} vertical relations, l = {ell}, residual degree {r}",
        c.genus,
        fb.len()
    );
    let params = LineParams {
        degree: Some(ell),
        prescribed_max_degree: b,
        max_trials: 100_000_000,
    };
    let mut seen = HashSet::new();
    let (mut total, mut trials, mut smooth, mut duplicates) = (0usize, 0u64, 0u64, 0u64);
    let t = Instant::now();
    while total < count {
        let (rels, s) = collect_line_relations(&c, &fb, 50, &params, &mut seen, None, &mut rng)
            .expect("line relations");
        total += rels.len();
        trials += s.trials;
        smooth += s.smooth;
        duplicates += s.duplicates;
        println!(
            "{total:5} relations: {trials:9} trials, {smooth:7} smooth, {duplicates:7} \
             duplicates, {:.1} s{}",
            t.elapsed().as_secs_f64(),
            if s.stalled { ", stalled" } else { "" }
        );
        if s.stalled || s.exhausted {
            break;
        }
    }
}
