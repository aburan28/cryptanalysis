//! Hamming-weight Groebner decomposition oracle, toy-scale probe.
//!
//! Free-bit Semaev chain (basis = identity) plus per-summand parity
//! equations e_k(s) = C(w, k) (mod 2) for k = 1..=w+1, which
//! over-approximate "x has Hamming weight exactly w" (the lift filter
//! rejects wrong-weight roots). Compares against the SAT probe
//! (`koblitz_hw_sat_probe`) and the pair-table scan at the same
//! (n, w). JSON lines.
//!
//! cargo run --release --example koblitz_hw_groebner_probe -- [n] [w] [targets] [node_budget]

use cryptanalysis_suite::binary_ecc::F2mElement;
use cryptanalysis_suite::cryptanalysis::koblitz_groebner::{
    build_decomposition_system, solve_boolean_system_filtered, FieldStructure, SolveOptions,
    SolverEngine,
};
use cryptanalysis_suite::cryptanalysis::koblitz_index_calculus::{
    points_with_x, KoblitzCurve,
};
use cryptanalysis_suite::cryptanalysis::pq_groebner_f2::{F2BoolMono, F2BoolPoly};
use num_bigint::BigUint;
use num_traits::{One, ToPrimitive};
use rand::{Rng, SeedableRng};
use serde_json::json;
use std::time::Instant;

fn binom_mod2(n: u32, k: u32) -> bool {
    // Lucas: C(n,k) odd iff every 1-bit of k is a 1-bit of n.
    k & !n == 0
}

fn parity_equation(block: usize, n: u32, k: u32, w: usize, n_vars: usize) -> F2BoolPoly {
    // e_k over the block variables, plus constant C(w,k) mod 2.
    let mut monos: Vec<F2BoolMono> = Vec::new();
    let mut idx: Vec<u32> = (0..k).collect();
    loop {
        let mask = idx.iter().fold(0u64, |acc, &j| acc | (1u64 << (block + j as usize)));
        monos.push(F2BoolMono::from_mask(mask));
        let mut i = k as usize;
        loop {
            if i == 0 {
                break;
            }
            i -= 1;
            if idx[i] < n - k + i as u32 {
                idx[i] += 1;
                for j in (i + 1)..k as usize {
                    idx[j] = idx[j - 1] + 1;
                }
                break;
            }
            if i == 0 {
                return F2BoolPoly::from_monos(monos, n_vars);
            }
        }
    }
    F2BoolPoly::from_monos(monos, n_vars)
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let n: u32 = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(15);
    let w: usize = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(2);
    let targets: usize = args.get(3).and_then(|s| s.parse().ok()).unwrap_or(8);
    let node_budget: usize = args.get(4).and_then(|s| s.parse().ok()).unwrap_or(200_000);
    let mut kc = None;
    for a in [0u8, 1] {
        if let Some(c) = KoblitzCurve::new(a, n) {
            kc = Some(c);
            break;
        }
    }
    let kc = kc.expect("no Koblitz curve with prime subgroup at this n");
    let st = FieldStructure::new(n, &kc.curve.irreducible);
    let b = F2mElement::one(n);
    let r = kc.subgroup_order.to_u64().unwrap();
    // Identity basis: free bits.
    let basis: Vec<F2mElement> = (0..n).map(|i| F2mElement::from_bit_positions(&[i], n)).collect();

    let mut rng = rand::rngs::StdRng::seed_from_u64(0x47524542);
    let mut found = 0usize;
    let mut refuted = 0usize;
    let mut inconclusive = 0usize;
    let mut times: Vec<f64> = Vec::new();
    for _ in 0..targets {
        let k = rng.gen_range(1..r);
        let target = kc.mul(&kc.generator(), &BigUint::from(k));
        let cryptanalysis_suite::binary_ecc::BinaryPoint::Affine { x: x_r, .. } = &target else {
            continue;
        };
        let Some(mut sys) = build_decomposition_system(&basis, x_r, &b, 3, &st) else {
            inconclusive += 1;
            continue;
        };
        // Cardinality parity equations per summand block.
        for blk in 0..3usize {
            for k in 1..=(w + 1) as u32 {
                let mut eq = parity_equation(blk * n as usize, n, k, w, sys.n_vars);
                if binom_mod2(w as u32, k) {
                    // Equation must be 0: e_k + 1 = 0, i.e. add constant term.
                    eq.terms.push(F2BoolMono::one());
                    eq = F2BoolPoly::from_monos(eq.terms, sys.n_vars);
                }
                sys.equations.push(eq);
            }
        }
        let opts = SolveOptions {
            engine: SolverEngine::default(),
            max_solutions: 1,
            node_budget,
            split_rule: cryptanalysis_suite::cryptanalysis::koblitz_groebner::split_rule_default(),
        };
        let t = Instant::now();
        let mut hit = false;
        let (roots, stats) = solve_boolean_system_filtered(&sys.equations, sys.n_vars, &opts, |root| {
            let xs: Vec<F2mElement> = (0..3)
                .map(|i| sys.summand_x(&basis, root, i, n))
                .collect();
            if !xs.iter().all(|x| x.to_biguint().to_u64().unwrap().count_ones() as usize == w) {
                return false;
            }
            // Lift to subgroup points and check some sign choice sums to target.
            let lifts: Vec<Vec<_>> = xs
                .iter()
                .map(|x| {
                    points_with_x(&kc.curve, x)
                        .into_iter()
                        .filter(|p| kc.mul(p, &kc.subgroup_order) == cryptanalysis_suite::binary_ecc::BinaryPoint::Infinity)
                        .collect()
                })
                .collect();
            if lifts.iter().any(Vec::is_empty) {
                return false;
            }
            for p1 in &lifts[0] {
                for p2 in &lifts[1] {
                    for p3 in &lifts[2] {
                        if kc.add(&kc.add(p1, p2), p3) == target {
                            hit = true;
                            return true;
                        }
                    }
                }
            }
            false
        });
        times.push(t.elapsed().as_secs_f64() * 1000.0);
        if hit {
            found += 1;
        } else if roots.is_empty() && stats.infeasible_branches > 0 {
            refuted += 1;
        } else {
            inconclusive += 1;
        }
    }
    times.sort_by(|a, b| a.partial_cmp(b).unwrap());
    println!(
        "{}",
        json!({
            "n": n, "a": kc.a, "w": w, "m": 3, "targets": targets,
            "found": found, "refuted": refuted, "inconclusive": inconclusive,
            "median_ms": times.get(times.len() / 2).copied().unwrap_or(0.0),
            "max_ms": times.last().copied().unwrap_or(0.0),
        })
    );
}
