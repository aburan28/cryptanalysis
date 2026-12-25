//! Hamming-weight SAT decomposition oracle, toy-scale feasibility probe.
//!
//! The S4 encoder takes free bit variables (l = n). Restricting each
//! summand's x-coordinate to Hamming weight exactly `w` in the
//! polynomial basis is a cardinality constraint on each block of `n`
//! bits, added here as a sequential-counter CNF on top of the encoded
//! system. This is the oracle the ECC2K-130 headroom audit identified
//! as missing (research/ecc2k130_ic_headroom_20261221/REPORT.md):
//! a per-probe cost independent of the factor-base size B.
//!
//! Measures, per (n, w): planted-target recovery (control), SAT/UNSAT
//! split and solve time on random subgroup targets, and the paired
//! pair-table scan cost for the same base. JSON lines.
//!
//! cargo run --release --example koblitz_hw_sat_probe -- [n] [w] [targets]

use cryptanalysis_suite::binary_ecc::curve::point_neg;
use cryptanalysis_suite::binary_ecc::{BinaryPoint, F2mElement};
use cryptanalysis_suite::cryptanalysis::koblitz_index_calculus::{
    points_with_x, KoblitzCurve,
};
use cryptanalysis_suite::cryptanalysis::sat::{Lit, SolveResult};
use cryptanalysis_suite::cryptanalysis::semaev_sat::{
    encode_semaev_s4_with, S4Options, XorEncoding,
};
use num_bigint::BigUint;
use num_traits::{One, ToPrimitive};
use rand::{Rng, SeedableRng};
use serde_json::json;
use std::collections::HashMap;
use std::time::Instant;

/// Sequential-counter encoding of `sum(x) <= w` (Sinz). `x` are
/// 1-indexed SAT variables; returns the allocated counter variables.
/// Sequential-counter (Sinz) encoding of `sum(x) <= w`.
/// `s[i][j]` (i in 0..n-1, j in 0..w) means at least j+1 of x[..=i]
/// are true. The polarity of `x` literals is flipped when `negated`.
fn add_at_most_polarity(
    solver: &mut cryptanalysis_suite::cryptanalysis::sat::Solver,
    x: &[u32],
    w: usize,
    negated: bool,
) {
    let n = x.len();
    if w >= n {
        return;
    }
    let mut s: Vec<Vec<u32>> = Vec::new();
    for _ in 0..n - 1 {
        s.push(solver.add_vars(w as u32).collect());
    }
    // Literal for the event "x_i is true" (or "x_i is false" if negated).
    let ev = |v: u32| -> Lit { if negated { -(v as i32) } else { v as i32 } };
    let nev = |v: u32| -> Lit { if negated { v as i32 } else { -(v as i32) } };
    let sl = |v: u32| v as i32;
    // First variable.
    solver.add_clause(vec![nev(x[0]), sl(s[0][0])]);
    for i in 1..n - 1 {
        solver.add_clause(vec![nev(x[i]), sl(s[i][0])]);
        for j in 0..w {
            solver.add_clause(vec![-sl(s[i - 1][j]), sl(s[i][j])]);
        }
        for j in 1..w {
            solver.add_clause(vec![nev(x[i]), -sl(s[i - 1][j - 1]), sl(s[i][j])]);
        }
    }
    // At most w: if w of the first i+1 events fired, the next must not.
    for i in 0..n - 1 {
        solver.add_clause(vec![-sl(s[i][w - 1]), nev(x[i + 1])]);
    }
    let _ = ev;
}

/// Exactly `w`: at most `w` true, and at most `n - w` false.
fn add_exactly_w(solver: &mut cryptanalysis_suite::cryptanalysis::sat::Solver, x: &[u32], w: usize) {
    add_at_most_polarity(solver, x, w, false);
    add_at_most_polarity(solver, x, x.len() - w, true);
}

fn hw_base(kc: &KoblitzCurve, w: usize) -> Vec<BinaryPoint> {
    let n = kc.n as usize;
    let mut out = Vec::new();
    // All weight-w subsets of {0..n} as x-coordinates.
    let mut idx: Vec<u32> = (0..w as u32).collect();
    loop {
        let mut xbits = 0u64;
        for &i in &idx {
            xbits |= 1u64 << i;
        }
        let x = F2mElement::from_biguint(&BigUint::from(xbits), kc.n);
        for p in points_with_x(&kc.curve, &x) {
            if kc.mul(&p, &kc.subgroup_order) == BinaryPoint::Infinity {
                out.push(p);
            }
        }
        let mut i = w;
        loop {
            if i == 0 {
                break;
            }
            i -= 1;
            if idx[i] < n as u32 - w as u32 + i as u32 {
                idx[i] += 1;
                for j in (i + 1)..w {
                    idx[j] = idx[j - 1] + 1;
                }
                break;
            }
            if i == 0 {
                return out;
            }
        }
    }
}

fn key(p: &BinaryPoint) -> (u64, u64) {
    match p {
        BinaryPoint::Affine { x, y } => (x.to_biguint().to_u64().unwrap(), y.to_biguint().to_u64().unwrap()),
        BinaryPoint::Infinity => (u64::MAX, u64::MAX),
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let n: u32 = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(15);
    let w: usize = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(4);
    let targets: usize = args.get(3).and_then(|s| s.parse().ok()).unwrap_or(16);
    let mut kc = None;
    for a in [0u8, 1] {
        if let Some(c) = KoblitzCurve::new(a, n) {
            kc = Some(c);
            break;
        }
    }
    let kc = kc.expect("no Koblitz curve with prime subgroup at this n");
    let irr = kc.curve.irreducible.clone();
    let b = F2mElement::one(n);
    let r = kc.subgroup_order.to_u64().unwrap();

    let t0 = Instant::now();
    let base = hw_base(&kc, w);
    let build_ms = t0.elapsed().as_secs_f64() * 1000.0;

    // Pair table for the scan control.
    let t0 = Instant::now();
    let mut pair_map: HashMap<(u64, u64), (usize, usize)> = HashMap::new();
    for i in 0..base.len() {
        for j in i..base.len() {
            let s = kc.add(&base[i], &base[j]);
            pair_map.entry(key(&s)).or_insert((i, j));
        }
    }
    let pair_build_ms = t0.elapsed().as_secs_f64() * 1000.0;

    let scan = |target: &BinaryPoint| -> f64 {
        let t = Instant::now();
        for p in &base {
            let residual = kc.add(target, &point_neg(p));
            if let Some(_) = pair_map.get(&key(&residual)) {
                return t.elapsed().as_secs_f64() * 1000.0;
            }
        }
        t.elapsed().as_secs_f64() * 1000.0
    };

    let mut rng = rand::rngs::StdRng::seed_from_u64(0x48575F);
    let solve_one = |x_r: &F2mElement| -> (SolveResult, f64, Option<[F2mElement; 3]>) {
        let t = Instant::now();
        let mut enc = encode_semaev_s4_with(
            n,
            n,
            &irr,
            &b,
            x_r,
            S4Options { encoding: XorEncoding::Native, break_symmetry: true },
        );
        for blk in 0..3usize {
            let vars: Vec<u32> = ((blk * n as usize)..((blk + 1) * n as usize)).map(|v| (v + 1) as u32).collect();
            add_exactly_w(&mut enc.solver, &vars, w);
        }
        enc.solver.conflict_budget = 4_000_000;
        let res = enc.solver.solve();
        let ms = t.elapsed().as_secs_f64() * 1000.0;
        let xs = if res == SolveResult::Sat { Some(enc.decode()) } else { None };
        (res, ms, xs)
    };

    // Verify a decoded triple: every x has weight w, lifts to a
    // subgroup point, and some sign choice sums to the target.
    let verify = |xs: &[F2mElement; 3], target: &BinaryPoint| -> bool {
        let mut lifts: Vec<Vec<BinaryPoint>> = Vec::new();
        for x in xs {
            let pts: Vec<BinaryPoint> = points_with_x(&kc.curve, x)
                .into_iter()
                .filter(|p| kc.mul(p, &kc.subgroup_order) == BinaryPoint::Infinity)
                .collect();
            if pts.is_empty() {
                return false;
            }
            lifts.push(pts);
        }
        for p1 in &lifts[0] {
            for p2 in &lifts[1] {
                for p3 in &lifts[2] {
                    if kc.add(&kc.add(p1, p2), p3) == *target {
                        return true;
                    }
                }
            }
        }
        false
    };
    // Planted control: sum of three base points must be found.
    let mut planted_ok = 0usize;
    if base.len() >= 3 {
        for _ in 0..4 {
            let i1 = rng.gen_range(0..base.len());
            let i2 = rng.gen_range(0..base.len());
            let i3 = rng.gen_range(0..base.len());
            let target = kc.add(&kc.add(&base[i1], &base[i2]), &base[i3]);
            let BinaryPoint::Affine { x: x_r, .. } = target.clone() else { continue };
            let (res, _, xs) = solve_one(&x_r);
            if res == SolveResult::Sat && xs.map(|xs| verify(&xs, &target)).unwrap_or(false) {
                planted_ok += 1;
            }
        }
    }

    let mut sat = 0usize;
    let mut unsat = 0usize;
    let mut unknown = 0usize;
    let mut solve_ms: Vec<f64> = Vec::new();
    let mut scan_ms: Vec<f64> = Vec::new();
    let mut bad_decode = 0usize;
    for _ in 0..targets {
        let k = rng.gen_range(1..r);
        let target = kc.mul(&kc.generator(), &BigUint::from(k));
        let BinaryPoint::Affine { x: x_r, .. } = &target else { continue };
        let (res, ms, xs) = solve_one(&x_r);
        solve_ms.push(ms);
        match res {
            SolveResult::Sat => {
                sat += 1;
                if !xs.map(|xs| verify(&xs, &target)).unwrap_or(false) {
                    bad_decode += 1;
                }
            }
            SolveResult::Unsat => unsat += 1,
            SolveResult::Unknown => unknown += 1,
        }
        scan_ms.push(scan(&target));
    }
    solve_ms.sort_by(|a, b| a.partial_cmp(b).unwrap());
    scan_ms.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let med = |v: &[f64]| if v.is_empty() { 0.0 } else { v[v.len() / 2] };
    println!(
        "{}",
        json!({
            "n": n, "a": kc.a, "w": w, "base_points": base.len(),
            "base_build_ms": build_ms, "pair_build_ms": pair_build_ms,
            "planted_ok": planted_ok, "planted_of": 4,
            "targets": targets, "sat": sat, "unsat": unsat, "unknown": unknown,
            "bad_decode": bad_decode,
            "sat_median_ms": med(&solve_ms), "scan_median_ms": med(&scan_ms),
            "sat_max_ms": solve_ms.last().copied().unwrap_or(0.0),
        })
    );
}
