#![forbid(unsafe_code)]

use bin_quadratised_chain_closure::anf::{
    Arm, BuiltSystem, build_planted, build_target, decomposable, plant, random_basis,
    verify_outer_tuple_lifts,
};
use bin_quadratised_chain_closure::closure::{ClosureScanResult, scan_closure};
use bin_quadratised_chain_closure::curve::{CensusRow, Curve, Pt, run_exhaustive_census};
use bin_quadratised_chain_closure::gf2n::{Rng, field};
use bin_quadratised_chain_closure::msolve::{MsolveRun, solve_with_msolve};
use std::env;
use std::fs;
use std::path::PathBuf;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::thread;
use std::time::Instant;

// Frozen seeds matching SEEDS.json exactly.
const SEED_P1_CURVE: u64 = 2026122531;
const SEED_P1_LINENORM: u64 = 2026122532;
const SEED_P2_SIZE: u64 = 2026122541;
const SEED_P3_DRAW: u64 = 2026122551;
const SEED_P4_SCALING: u64 = 2026122561;

const MAX_DEG_SCAN: u32 = 5;
const MAX_MUTANT_ROUNDS: usize = 100_000;
const P3_WORKERS: usize = 32;
const P4_WORKERS: usize = 8;

#[derive(Clone, Copy)]
struct CellSpec {
    n: u32,
    m: usize,
    l: usize,
    a: u64,
    b: u64,
    unsat_draws: usize,
    sat_draws: usize,
}

const PANEL3_CELLS: [CellSpec; 6] = [
    CellSpec { n: 13, m: 3, l: 3, a: 0, b: 1, unsat_draws: 6, sat_draws: 2 },
    CellSpec { n: 13, m: 3, l: 3, a: 1, b: 1, unsat_draws: 6, sat_draws: 2 },
    CellSpec { n: 15, m: 3, l: 3, a: 0, b: 1, unsat_draws: 6, sat_draws: 2 },
    CellSpec { n: 17, m: 3, l: 3, a: 0, b: 1, unsat_draws: 6, sat_draws: 2 },
    CellSpec { n: 19, m: 3, l: 3, a: 0, b: 1, unsat_draws: 6, sat_draws: 2 },
    CellSpec { n: 11, m: 4, l: 2, a: 0, b: 1, unsat_draws: 6, sat_draws: 2 },
];

const PANEL4_SCALING_CELLS: [CellSpec; 5] = [
    CellSpec { n: 11, m: 3, l: 4, a: 0, b: 1, unsat_draws: 4, sat_draws: 2 },
    CellSpec { n: 13, m: 3, l: 4, a: 0, b: 1, unsat_draws: 4, sat_draws: 2 },
    CellSpec { n: 13, m: 3, l: 4, a: 1, b: 1, unsat_draws: 3, sat_draws: 1 },
    CellSpec { n: 15, m: 3, l: 4, a: 0, b: 1, unsat_draws: 2, sat_draws: 1 },
    CellSpec { n: 13, m: 4, l: 2, a: 0, b: 1, unsat_draws: 2, sat_draws: 1 },
];

struct DrawBundle {
    cell_label: String,
    spec: CellSpec,
    satisfiable: bool,
    systems: [BuiltSystem; 4],
}

fn generate_cell_draws(spec: CellSpec, base_seed: u64) -> Vec<DrawBundle> {
    let f = field(spec.n);
    let c = Curve { f, a: spec.a, b: spec.b };
    let label = format!("n{}-m{}-l{}-a{}", spec.n, spec.m, spec.l, spec.a);
    let mut rng = Rng(
        base_seed
            ^ ((spec.n as u64) << 32)
            ^ ((spec.m as u64) << 20)
            ^ ((spec.l as u64) << 12)
            ^ spec.a,
    );
    let mut out = Vec::with_capacity(spec.unsat_draws + spec.sat_draws);

    // Exhaustively verified UNSAT draws
    for _ in 0..spec.unsat_draws {
        let mut found = None;
        for _ in 0..2048 {
            let basis = random_basis(&f, spec.l, &mut rng);
            let r = c.random_point(&mut rng);
            if decomposable(&c, &basis, spec.m, r) {
                continue;
            }
            if let Pt::A(xr, _) = r {
                found = Some((basis, xr));
                break;
            }
        }
        let (basis, xr) = found.expect("found exhaustively UNSAT target");
        let systems = [
            build_target(&c, Arm::Arm1ChainedS3Cubic, &basis, spec.m, xr),
            build_target(&c, Arm::Arm2GenericQuadW, &basis, spec.m, xr),
            build_target(&c, Arm::Arm3GeometricMuE2, &basis, spec.m, xr),
            build_target(&c, Arm::Arm4ChainedS3PlusTrace, &basis, spec.m, xr),
        ];
        out.push(DrawBundle {
            cell_label: label.clone(),
            spec,
            satisfiable: false,
            systems,
        });
    }

    // Planted SAT positive-control draws
    for _ in 0..spec.sat_draws {
        let p = plant(&c, spec.l, spec.m, &mut rng);
        let systems = [
            build_planted(&c, Arm::Arm1ChainedS3Cubic, &p),
            build_planted(&c, Arm::Arm2GenericQuadW, &p),
            build_planted(&c, Arm::Arm3GeometricMuE2, &p),
            build_planted(&c, Arm::Arm4ChainedS3PlusTrace, &p),
        ];
        for s in &systems {
            assert!(s.planted_holds(), "planted assignment failed on {label} {}", s.arm.name());
        }
        out.push(DrawBundle {
            cell_label: label.clone(),
            spec,
            satisfiable: true,
            systems,
        });
    }

    out
}

/// Dynamic work-stealing parallel map with a fixed worker pool (zero external crates,
/// deterministic index-ordered output).
fn run_parallel<T, R, F>(items: &[T], workers: usize, f: F) -> Vec<R>
where
    T: Sync,
    R: Send,
    F: Fn(usize, &T) -> R + Sync,
{
    let n = items.len();
    if n == 0 {
        return Vec::new();
    }
    let w = workers.max(1).min(n);
    let next_idx = AtomicUsize::new(0);
    let mut results: Vec<Option<R>> = (0..n).map(|_| None).collect();
    thread::scope(|scope| {
        let mut handles = Vec::with_capacity(w);
        for _ in 0..w {
            let f_ref = &f;
            let next_ref = &next_idx;
            handles.push(scope.spawn(move || {
                let mut local = Vec::new();
                for _ in 0..n {
                    let idx = next_ref.fetch_add(1, Ordering::Relaxed);
                    if idx >= n {
                        break;
                    }
                    local.push((idx, f_ref(idx, &items[idx])));
                }
                local
            }));
        }
        for h in handles {
            for (idx, val) in h.join().expect("worker thread panicked") {
                results[idx] = Some(val);
            }
        }
    });
    results.into_iter().map(|o| o.expect("all tasks completed")).collect()
}

fn json_escape(s: &str) -> String {
    s.replace('\\', "\\\\").replace('"', "\\\"")
}

struct SizeRow {
    n: u32,
    m: usize,
    l: usize,
    a: u64,
    nvars_cubic: usize,
    neqs_arm1: usize,
    neqs_arm4: usize,
    nvars_quad: usize,
    neqs_quad: usize,
    mono_arm1: usize,
    mono_arm2: usize,
    mono_arm3: usize,
    terms_arm1: usize,
    terms_arm2: usize,
    terms_arm3: usize,
    terms_arm4: usize,
    terms_ratio_mu_over_w: f64,
    all_planted_hold: bool,
    min_flip_ratio: f64,
}

fn main() {
    let args: Vec<String> = env::args().skip(1).collect();
    let mut out_path = PathBuf::from("results/measurements.json");
    let mut trace = false;
    let mut i = 0;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = PathBuf::from(&args[i + 1]);
            i += 2;
        } else if args[i] == "--trace" {
            trace = true;
            i += 1;
        } else {
            i += 1;
        }
    }

    let t_start = Instant::now();

    // =========================================================================
    // Panel 1: Exhaustive Twist-Exclusion & Line-Norm Census (n in {7, 9, 11})
    // =========================================================================
    let mut p1_rows: Vec<CensusRow> = Vec::new();
    for &n in &[7u32, 9, 11] {
        let f = field(n);
        assert!(f.is_irreducible());
        let mut crng = Rng(SEED_P1_CURVE ^ ((n as u64) << 16));
        let rb = crng.nonzero_not_one(&f);
        for &(a, b) in &[(0u64, 1u64), (1, 1), (0, rb), (1, rb)] {
            let c = Curve { f, a, b };
            let mut lrng = Rng(SEED_P1_LINENORM ^ ((n as u64) << 24) ^ (a << 12) ^ b);
            p1_rows.push(run_exhaustive_census(&c, 97, 1000, &mut lrng));
        }
    }
    let p1_total_triples: u64 = p1_rows.iter().map(|r| r.triples).sum();
    let p1_mixed_triples: u64 = p1_rows.iter().map(|r| r.mixed_triples).sum();
    let p1_trace_mismatches: u64 = p1_rows.iter().map(|r| r.trace_mismatches).sum();
    let p1_lift_checked: u64 = p1_rows.iter().map(|r| r.lift_checked).sum();
    let p1_lift_ok: u64 = p1_rows.iter().map(|r| r.lift_ok).sum();
    let p1_line_norm_checked: u64 = p1_rows.iter().map(|r| r.line_norm_checked).sum();
    let p1_line_norm_ok: u64 = p1_rows.iter().map(|r| r.line_norm_ok).sum();
    if trace {
        eprintln!("[trace] P1 done at {:.2}s", t_start.elapsed().as_secs_f64());
    }

    // =========================================================================
    // Panel 2: Exact Algebraic Size & Support Census (32 cells, 128 systems)
    // =========================================================================
    let mut p2_rows: Vec<SizeRow> = Vec::new();
    for &n in &[13u32, 15, 17, 19] {
        let f = field(n);
        assert!(f.is_irreducible());
        for &m in &[3usize, 4] {
            for &l in &[4usize, 5] {
                for &a in &[0u64, 1] {
                    let c = Curve { f, a, b: 1 };
                    let mut rng = Rng(
                        SEED_P2_SIZE
                            ^ ((n as u64) << 32)
                            ^ ((m as u64) << 20)
                            ^ ((l as u64) << 12)
                            ^ a,
                    );
                    let p = plant(&c, l, m, &mut rng);
                    let b1 = build_planted(&c, Arm::Arm1ChainedS3Cubic, &p);
                    let b2 = build_planted(&c, Arm::Arm2GenericQuadW, &p);
                    let b3 = build_planted(&c, Arm::Arm3GeometricMuE2, &p);
                    let b4 = build_planted(&c, Arm::Arm4ChainedS3PlusTrace, &p);
                    let (s1, s2, s3, s4) = (b1.stats(), b2.stats(), b3.stats(), b4.stats());
                    let all_hold = b1.planted_holds()
                        && b2.planted_holds()
                        && b3.planted_holds()
                        && b4.planted_holds();
                    let min_flip_ratio = [&b1, &b2, &b3, &b4]
                        .iter()
                        .map(|b| {
                            let (det, tot) = b.single_bit_flip_detection(32);
                            (det as f64) / (tot as f64)
                        })
                        .fold(1.0f64, f64::min);
                    p2_rows.push(SizeRow {
                        n,
                        m,
                        l,
                        a,
                        nvars_cubic: s1.nvars,
                        neqs_arm1: s1.neqs,
                        neqs_arm4: s4.neqs,
                        nvars_quad: s2.nvars,
                        neqs_quad: s2.neqs,
                        mono_arm1: s1.distinct_monomials,
                        mono_arm2: s2.distinct_monomials,
                        mono_arm3: s3.distinct_monomials,
                        terms_arm1: s1.terms,
                        terms_arm2: s2.terms,
                        terms_arm3: s3.terms,
                        terms_arm4: s4.terms,
                        terms_ratio_mu_over_w: (s3.terms as f64) / (s2.terms as f64),
                        all_planted_hold: all_hold,
                        min_flip_ratio,
                    });
                }
            }
        }
    }
    let p2_identical_support_cells = p2_rows
        .iter()
        .filter(|r| r.mono_arm2 == r.mono_arm3)
        .count();
    let p2_all_planted_ok = p2_rows.iter().all(|r| r.all_planted_hold);
    let p2_min_terms_ratio = p2_rows
        .iter()
        .map(|r| r.terms_ratio_mu_over_w)
        .fold(f64::INFINITY, f64::min);
    let p2_max_terms_ratio = p2_rows
        .iter()
        .map(|r| r.terms_ratio_mu_over_w)
        .fold(0.0f64, f64::max);
    if trace {
        eprintln!("[trace] P2 done at {:.2}s", t_start.elapsed().as_secs_f64());
    }

    // =========================================================================
    // Panel 3: Zero-Dep Rust Boolean MutantXL-F4 Closure (6 cells, 48 draws, 192 solves)
    // =========================================================================
    let mut p3_draws: Vec<DrawBundle> = Vec::new();
    for spec in PANEL3_CELLS {
        p3_draws.extend(generate_cell_draws(spec, SEED_P3_DRAW));
    }
    // Schedule heavy cells (m=4 and larger n) first (LPT) for minimal makespan; results are index-mapped.
    let mut p3_tasks: Vec<(usize, usize)> = (0..p3_draws.len())
        .flat_map(|di| (0..4usize).map(move |ai| (di, ai)))
        .collect();
    p3_tasks.sort_by_key(|&(di, ai)| {
        let d = &p3_draws[di];
        (
            std::cmp::Reverse(d.satisfiable as u8),
            std::cmp::Reverse(d.spec.m),
            std::cmp::Reverse(d.spec.n),
            ai,
        )
    });
    let p3_task_results: Vec<ClosureScanResult> =
        run_parallel(&p3_tasks, P3_WORKERS, |_, &(di, ai)| {
            let r = scan_closure(&p3_draws[di].systems[ai], MAX_DEG_SCAN, MAX_MUTANT_ROUNDS);
            if trace {
                eprintln!(
                    "[trace] P3 {} sat={} {} d_close={:?} wall={:.1}ms",
                    p3_draws[di].cell_label,
                    p3_draws[di].satisfiable,
                    p3_draws[di].systems[ai].arm.name(),
                    r.d_close,
                    r.total_wall_ms
                );
            }
            r
        });
    let mut p3_flat: Vec<Option<ClosureScanResult>> = vec![None; p3_draws.len() * 4];
    for (&(di, ai), res) in p3_tasks.iter().zip(p3_task_results) {
        p3_flat[di * 4 + ai] = Some(res);
    }
    if trace {
        eprintln!("[trace] P3 done at {:.2}s", t_start.elapsed().as_secs_f64());
    }
    let mut p3_results: Vec<[ClosureScanResult; 4]> = Vec::with_capacity(p3_draws.len());
    for di in 0..p3_draws.len() {
        let base = di * 4;
        p3_results.push([
            p3_flat[base].take().expect("p3 res"),
            p3_flat[base + 1].take().expect("p3 res"),
            p3_flat[base + 2].take().expect("p3 res"),
            p3_flat[base + 3].take().expect("p3 res"),
        ]);
    }

    // =========================================================================
    // Panel 4: Independent msolve 0.11.0 Native Boolean F4 (280 runs across 11 cells)
    // =========================================================================
    let mut p4_draws: Vec<DrawBundle> = Vec::new();
    for spec in PANEL4_SCALING_CELLS {
        p4_draws.extend(generate_cell_draws(spec, SEED_P4_SCALING));
    }

    // Run msolve on ALL Panel 3 draws (192 runs) + ALL Panel 4 scaling draws (88 runs) = 280 runs.
    // Schedule heavy Tier B scaling cells first (LPT) so total wall-clock makespan is minimized.
    let total_msolve_draws = p3_draws.len() + p4_draws.len();
    let mut msolve_tasks: Vec<(bool, usize, usize)> = (0..p3_draws.len())
        .flat_map(|di| (0..4usize).map(move |ai| (true, di, ai)))
        .chain((0..p4_draws.len()).flat_map(|di| (0..4usize).map(move |ai| (false, di, ai))))
        .collect();
    msolve_tasks.sort_by_key(|&(is_p3, di, ai)| {
        let d = if is_p3 { &p3_draws[di] } else { &p4_draws[di] };
        (
            is_p3 as u8, // Tier B (false=0) first
            std::cmp::Reverse(d.spec.m),
            std::cmp::Reverse(d.spec.l),
            std::cmp::Reverse(d.spec.n),
            std::cmp::Reverse(ai),
        )
    });
    let msolve_task_results: Vec<MsolveRun> =
        run_parallel(&msolve_tasks, P4_WORKERS, |_, &(is_p3, di, ai)| {
            let sys = if is_p3 {
                &p3_draws[di].systems[ai]
            } else {
                &p4_draws[di].systems[ai]
            };
            solve_with_msolve(sys)
        });
    let mut msolve_flat: Vec<Option<MsolveRun>> = vec![None; total_msolve_draws * 4];
    for (&(is_p3, di, ai), res) in msolve_tasks.iter().zip(msolve_task_results) {
        let slot = if is_p3 {
            di * 4 + ai
        } else {
            (p3_draws.len() + di) * 4 + ai
        };
        msolve_flat[slot] = Some(res);
    }
    if trace {
        eprintln!("[trace] P4 done at {:.2}s", t_start.elapsed().as_secs_f64());
    }

    let mut p3_msolve: Vec<[MsolveRun; 4]> = Vec::with_capacity(p3_draws.len());
    for di in 0..p3_draws.len() {
        let base = di * 4;
        p3_msolve.push([
            msolve_flat[base].take().expect("p3 msolve"),
            msolve_flat[base + 1].take().expect("p3 msolve"),
            msolve_flat[base + 2].take().expect("p3 msolve"),
            msolve_flat[base + 3].take().expect("p3 msolve"),
        ]);
    }
    let mut p4_msolve: Vec<[MsolveRun; 4]> = Vec::with_capacity(p4_draws.len());
    let p4_offset = p3_draws.len() * 4;
    for di in 0..p4_draws.len() {
        let base = p4_offset + di * 4;
        p4_msolve.push([
            msolve_flat[base].take().expect("p4 msolve"),
            msolve_flat[base + 1].take().expect("p4 msolve"),
            msolve_flat[base + 2].take().expect("p4 msolve"),
            msolve_flat[base + 3].take().expect("p4 msolve"),
        ]);
    }

    // =========================================================================
    // Cross-Checks, Aggregates & Frozen Falsifier Evaluation
    // =========================================================================
    let mut p3_censored = 0usize;
    let mut p3_false_refutations = 0usize;
    let mut p3_planted_ok_count = 0usize;
    let mut p3_planted_total = 0usize;
    let mut p3_rust_msolve_matches = 0usize;
    let mut p3_arm3_strict_dclose_wins = 0usize;
    let mut p3_arm3_dclose_ties = 0usize;
    let mut p3_arm3_strict_dclose_losses = 0usize;
    let mut p3_arm4_strict_dclose_wins = 0usize;
    let mut p3_arm4_dclose_ties = 0usize;
    let mut p3_arm4_strict_dclose_losses = 0usize;
    let mut p3_unsat_total = 0usize;

    for (di, draw) in p3_draws.iter().enumerate() {
        let rr = &p3_results[di];
        let mr = &p3_msolve[di];
        for ai in 0..4 {
            if rr[ai].censored {
                p3_censored += 1;
            }
            if draw.satisfiable {
                p3_planted_total += 1;
                if rr[ai].false_refutation {
                    p3_false_refutations += 1;
                }
                if rr[ai].planted_ok && !rr[ai].false_refutation {
                    p3_planted_ok_count += 1;
                }
                if !rr[ai].false_refutation && !mr[ai].unsat {
                    p3_rust_msolve_matches += 1;
                }
            } else if rr[ai].d_close.is_some() && mr[ai].unsat {
                p3_rust_msolve_matches += 1;
            }
        }
        if !draw.satisfiable {
            p3_unsat_total += 1;
            if let (Some(d2), Some(d3)) = (rr[1].d_close, rr[2].d_close) {
                match d3.cmp(&d2) {
                    std::cmp::Ordering::Less => p3_arm3_strict_dclose_wins += 1,
                    std::cmp::Ordering::Equal => p3_arm3_dclose_ties += 1,
                    std::cmp::Ordering::Greater => p3_arm3_strict_dclose_losses += 1,
                }
            }
            if let (Some(d1), Some(d4)) = (rr[0].d_close, rr[3].d_close) {
                match d4.cmp(&d1) {
                    std::cmp::Ordering::Less => p3_arm4_strict_dclose_wins += 1,
                    std::cmp::Ordering::Equal => p3_arm4_dclose_ties += 1,
                    std::cmp::Ordering::Greater => p3_arm4_strict_dclose_losses += 1,
                }
            }
        }
    }

    // Verify 100% 4-arm outer witness set equality and curve lift on ALL 19 planted SAT draws.
    let mut p4_sat_draws_total = 0usize;
    let mut p4_sat_draws_agreed = 0usize;
    let mut p4_msolve_false_refutations = 0usize;
    let mut p4_unsat_total = 0usize;
    let mut p4_arm3_strict_f4deg_wins = 0usize;
    let mut p4_arm4_strict_f4deg_wins = 0usize;

    let all_msolve_pairs: Vec<(&DrawBundle, &[MsolveRun; 4])> = p3_draws
        .iter()
        .zip(p3_msolve.iter())
        .chain(p4_draws.iter().zip(p4_msolve.iter()))
        .collect();

    for &(draw, mr) in &all_msolve_pairs {
        if draw.satisfiable {
            p4_sat_draws_total += 1;
            let f = field(draw.spec.n);
            let c = Curve { f, a: draw.spec.a, b: draw.spec.b };
            let mut ok = true;
            for (ai, run) in mr.iter().enumerate() {
                if run.unsat {
                    p4_msolve_false_refutations += 1;
                    ok = false;
                }
                if !run.planted_residuals_zero || !run.gb_exhausted || !run.planted_recovered {
                    ok = false;
                }
                if ai > 0 && run.outer_solutions != mr[0].outer_solutions {
                    ok = false;
                }
                for tup in &run.outer_solutions {
                    if !verify_outer_tuple_lifts(&c, tup, draw.systems[ai].xr) {
                        ok = false;
                    }
                }
            }
            if ok {
                p4_sat_draws_agreed += 1;
            }
        } else {
            p4_unsat_total += 1;
            assert!(mr.iter().all(|r| r.unsat), "msolve failed to refute UNSAT draw");
            if mr[2].max_f4_degree < mr[1].max_f4_degree {
                p4_arm3_strict_f4deg_wins += 1;
            }
            if mr[3].max_f4_degree < mr[0].max_f4_degree {
                p4_arm4_strict_f4deg_wins += 1;
            }
        }
    }

    // Per-cell summaries for Panel 3 (Rust MutantXL) and Panel 4 (msolve Boolean F4), plus falsifier check.
    let mut falsifier_arm3_triggered = false;
    let mut falsifier_arm4_triggered = false;

    struct P3CellSummary {
        cell: String,
        n: u32,
        m: usize,
        l: usize,
        a: u64,
        unsat_n: usize,
        sat_n: usize,
        arm_mean_dclose: [f64; 4],
        arm_mode_dclose: [u32; 4],
        arm_mean_rows: [f64; 4],
        arm_mean_active_cols: [f64; 4],
        arm_mean_ops_xor: [f64; 4],
        arm3_wins_dclose: usize,
        arm4_wins_dclose: usize,
        ops_ratio_arm3_over_arm2: f64,
        ops_ratio_arm4_over_arm1: f64,
        ops_ratio_arm2_over_arm1: f64,
    }

    let mut p3_summaries: Vec<P3CellSummary> = Vec::new();
    for spec in PANEL3_CELLS {
        let label = format!("n{}-m{}-l{}-a{}", spec.n, spec.m, spec.l, spec.a);
        let idxs: Vec<usize> = p3_draws
            .iter()
            .enumerate()
            .filter(|(_, d)| d.cell_label == label && !d.satisfiable)
            .map(|(i, _)| i)
            .collect();
        let u = idxs.len();
        let mut mean_d = [0.0; 4];
        let mut mode_d = [0u32; 4];
        let mut mean_rows = [0.0; 4];
        let mut mean_acols = [0.0; 4];
        let mut mean_ops = [0.0; 4];
        for ai in 0..4 {
            let mut ds = Vec::with_capacity(u);
            for &di in &idxs {
                let r = &p3_results[di][ai];
                let d = r.d_close.expect("uncensored UNSAT d_close");
                ds.push(d);
                mean_d[ai] += d as f64;
                mean_rows[ai] += r.peak_rows as f64;
                mean_acols[ai] += r.peak_active_cols as f64;
                mean_ops[ai] += r.total_ops_xor as f64;
            }
            mean_d[ai] /= u as f64;
            mean_rows[ai] /= u as f64;
            mean_acols[ai] /= u as f64;
            mean_ops[ai] /= u as f64;
            ds.sort_unstable();
            mode_d[ai] = ds[ds.len() / 2];
        }
        let a3_w = idxs
            .iter()
            .filter(|&&di| p3_results[di][2].d_close < p3_results[di][1].d_close)
            .count();
        let a4_w = idxs
            .iter()
            .filter(|&&di| p3_results[di][3].d_close < p3_results[di][0].d_close)
            .count();
        let r32 = mean_ops[2] / mean_ops[1].max(1.0);
        let r41 = mean_ops[3] / mean_ops[0].max(1.0);
        let r21 = mean_ops[1] / mean_ops[0].max(1.0);
        if a3_w * 4 >= u * 3 && r32 < 1.0 {
            falsifier_arm3_triggered = true;
        }
        if a4_w * 4 >= u * 3 && r41 <= 0.80 {
            falsifier_arm4_triggered = true;
        }
        p3_summaries.push(P3CellSummary {
            cell: label,
            n: spec.n,
            m: spec.m,
            l: spec.l,
            a: spec.a,
            unsat_n: u,
            sat_n: spec.sat_draws,
            arm_mean_dclose: mean_d,
            arm_mode_dclose: mode_d,
            arm_mean_rows: mean_rows,
            arm_mean_active_cols: mean_acols,
            arm_mean_ops_xor: mean_ops,
            arm3_wins_dclose: a3_w,
            arm4_wins_dclose: a4_w,
            ops_ratio_arm3_over_arm2: r32,
            ops_ratio_arm4_over_arm1: r41,
            ops_ratio_arm2_over_arm1: r21,
        });
    }

    struct P4CellSummary {
        cell: String,
        tier: &'static str,
        n: u32,
        m: usize,
        l: usize,
        a: u64,
        unsat_n: usize,
        sat_n: usize,
        arm_mean_f4deg: [f64; 4],
        arm_mean_peak_rows: [f64; 4],
        arm_mean_peak_cols: [f64; 4],
        arm_mean_peak_cells: [f64; 4],
        arm_mean_total_cells: [f64; 4],
        arm_mean_density_pct: [f64; 4],
        arm3_wins_f4deg: usize,
        arm4_wins_f4deg: usize,
        cells_ratio_arm3_over_arm2: f64,
        cells_ratio_arm4_over_arm1: f64,
        cells_ratio_arm2_over_arm1: f64,
        sat_outer_counts: Vec<usize>,
    }

    let mut p4_summaries: Vec<P4CellSummary> = Vec::new();
    let all_cell_specs: Vec<(CellSpec, &'static str)> = PANEL3_CELLS
        .iter()
        .map(|&s| (s, "tier_a_crosscheck"))
        .chain(PANEL4_SCALING_CELLS.iter().map(|&s| (s, "tier_b_scaling")))
        .collect();

    for (spec, tier) in all_cell_specs {
        let label = format!("n{}-m{}-l{}-a{}", spec.n, spec.m, spec.l, spec.a);
        let unsat_runs: Vec<&[MsolveRun; 4]> = all_msolve_pairs
            .iter()
            .filter(|(d, _)| d.cell_label == label && !d.satisfiable)
            .map(|(_, mr)| *mr)
            .collect();
        let sat_runs: Vec<&[MsolveRun; 4]> = all_msolve_pairs
            .iter()
            .filter(|(d, _)| d.cell_label == label && d.satisfiable)
            .map(|(_, mr)| *mr)
            .collect();
        let u = unsat_runs.len();
        let mut mean_deg = [0.0; 4];
        let mut mean_pr = [0.0; 4];
        let mut mean_pc = [0.0; 4];
        let mut mean_pcells = [0.0; 4];
        let mut mean_tcells = [0.0; 4];
        let mut mean_dens = [0.0; 4];
        for ai in 0..4 {
            for mr in &unsat_runs {
                mean_deg[ai] += mr[ai].max_f4_degree as f64;
                mean_pr[ai] += mr[ai].peak_rows as f64;
                mean_pc[ai] += mr[ai].peak_cols as f64;
                mean_pcells[ai] += mr[ai].peak_f4_cells as f64;
                mean_tcells[ai] += mr[ai].total_f4_cells as f64;
                mean_dens[ai] += mr[ai].peak_density_pct;
            }
            mean_deg[ai] /= u as f64;
            mean_pr[ai] /= u as f64;
            mean_pc[ai] /= u as f64;
            mean_pcells[ai] /= u as f64;
            mean_tcells[ai] /= u as f64;
            mean_dens[ai] /= u as f64;
        }
        let a3_w = unsat_runs
            .iter()
            .filter(|mr| mr[2].max_f4_degree < mr[1].max_f4_degree)
            .count();
        let a4_w = unsat_runs
            .iter()
            .filter(|mr| mr[3].max_f4_degree < mr[0].max_f4_degree)
            .count();
        let c32 = mean_pcells[2] / mean_pcells[1].max(1.0);
        let c41 = mean_pcells[3] / mean_pcells[0].max(1.0);
        let c21 = mean_pcells[1] / mean_pcells[0].max(1.0);
        if a3_w * 4 >= u * 3 && c32 < 1.0 {
            falsifier_arm3_triggered = true;
        }
        if a4_w * 4 >= u * 3 && c41 <= 0.80 {
            falsifier_arm4_triggered = true;
        }
        let sat_outer_counts: Vec<usize> = sat_runs
            .iter()
            .map(|mr| mr[0].outer_solutions.len())
            .collect();
        p4_summaries.push(P4CellSummary {
            cell: label,
            tier,
            n: spec.n,
            m: spec.m,
            l: spec.l,
            a: spec.a,
            unsat_n: u,
            sat_n: sat_runs.len(),
            arm_mean_f4deg: mean_deg,
            arm_mean_peak_rows: mean_pr,
            arm_mean_peak_cols: mean_pc,
            arm_mean_peak_cells: mean_pcells,
            arm_mean_total_cells: mean_tcells,
            arm_mean_density_pct: mean_dens,
            arm3_wins_f4deg: a3_w,
            arm4_wins_f4deg: a4_w,
            cells_ratio_arm3_over_arm2: c32,
            cells_ratio_arm4_over_arm1: c41,
            cells_ratio_arm2_over_arm1: c21,
            sat_outer_counts,
        });
    }

    let falsifier_triggered = falsifier_arm3_triggered || falsifier_arm4_triggered;
    let witness_agreement_rate = (p4_sat_draws_agreed as f64) / (p4_sat_draws_total as f64);
    let p3_min_ops_arm3_over_arm2 = p3_summaries
        .iter()
        .map(|s| s.ops_ratio_arm3_over_arm2)
        .fold(f64::INFINITY, f64::min);
    let p3_max_ops_arm3_over_arm2 = p3_summaries
        .iter()
        .map(|s| s.ops_ratio_arm3_over_arm2)
        .fold(0.0f64, f64::max);
    let p4_min_cells_arm3_over_arm2 = p4_summaries
        .iter()
        .map(|s| s.cells_ratio_arm3_over_arm2)
        .fold(f64::INFINITY, f64::min);
    let p4_max_cells_arm3_over_arm2 = p4_summaries
        .iter()
        .map(|s| s.cells_ratio_arm3_over_arm2)
        .fold(0.0f64, f64::max);
    let p4_min_cells_arm2_over_arm1 = p4_summaries
        .iter()
        .map(|s| s.cells_ratio_arm2_over_arm1)
        .fold(f64::INFINITY, f64::min);
    let p4_max_cells_arm2_over_arm1 = p4_summaries
        .iter()
        .map(|s| s.cells_ratio_arm2_over_arm1)
        .fold(0.0f64, f64::max);

    let elapsed_s = t_start.elapsed().as_secs_f64();

    // =========================================================================
    // Serialize Structured measurements.json (zero external dependencies)
    // =========================================================================
    let mut j = String::with_capacity(65_536);
    j.push_str("{\n");
    j.push_str("  \"experiment\": \"BIN-QUADRATISED-CHAIN-CLOSURE-20261225\",\n");
    j.push_str("  \"atlas_lead\": \"LEAD-ICE-quadratised-chain-representation\",\n");
    j.push_str(&format!("  \"elapsed_s\": {elapsed_s:.3},\n"));
    j.push_str(&format!("  \"falsifier_triggered\": {falsifier_triggered},\n"));
    j.push_str(&format!("  \"falsifier_arm3_triggered\": {falsifier_arm3_triggered},\n"));
    j.push_str(&format!("  \"falsifier_arm4_triggered\": {falsifier_arm4_triggered},\n"));
    j.push_str(&format!("  \"panel1_curves\": {},\n", p1_rows.len()));
    j.push_str(&format!("  \"panel1_total_triples\": {p1_total_triples},\n"));
    j.push_str(&format!("  \"panel1_mixed_triples\": {p1_mixed_triples},\n"));
    j.push_str(&format!("  \"panel1_trace_mismatches\": {p1_trace_mismatches},\n"));
    j.push_str(&format!("  \"panel1_lift_checked\": {p1_lift_checked},\n"));
    j.push_str(&format!("  \"panel1_lift_ok\": {p1_lift_ok},\n"));
    j.push_str(&format!("  \"panel1_line_norm_checked\": {p1_line_norm_checked},\n"));
    j.push_str(&format!("  \"panel1_line_norm_ok\": {p1_line_norm_ok},\n"));
    j.push_str(&format!("  \"panel2_cells\": {},\n", p2_rows.len()));
    j.push_str(&format!("  \"panel2_systems\": {},\n", p2_rows.len() * 4));
    j.push_str(&format!("  \"panel2_identical_support_cells\": {p2_identical_support_cells},\n"));
    j.push_str(&format!("  \"panel2_all_planted_ok\": {p2_all_planted_ok},\n"));
    j.push_str(&format!("  \"panel2_min_mu_over_w_terms_ratio\": {p2_min_terms_ratio:.6},\n"));
    j.push_str(&format!("  \"panel2_max_mu_over_w_terms_ratio\": {p2_max_terms_ratio:.6},\n"));
    j.push_str(&format!("  \"panel3_cells\": {},\n", PANEL3_CELLS.len()));
    j.push_str(&format!("  \"panel3_draws\": {},\n", p3_draws.len()));
    j.push_str(&format!("  \"panel3_runs\": {},\n", p3_draws.len() * 4));
    j.push_str(&format!("  \"panel3_unsat_draws\": {p3_unsat_total},\n"));
    j.push_str(&format!("  \"panel3_censored\": {p3_censored},\n"));
    j.push_str(&format!("  \"panel3_false_refutations\": {p3_false_refutations},\n"));
    j.push_str(&format!("  \"panel3_planted_ok\": {p3_planted_ok_count},\n"));
    j.push_str(&format!("  \"panel3_planted_total\": {p3_planted_total},\n"));
    j.push_str(&format!("  \"panel3_rust_msolve_matches\": {p3_rust_msolve_matches},\n"));
    j.push_str(&format!("  \"panel3_arm3_strict_dclose_wins\": {p3_arm3_strict_dclose_wins},\n"));
    j.push_str(&format!("  \"panel3_arm3_dclose_ties\": {p3_arm3_dclose_ties},\n"));
    j.push_str(&format!("  \"panel3_arm3_strict_dclose_losses\": {p3_arm3_strict_dclose_losses},\n"));
    j.push_str(&format!("  \"panel3_arm4_strict_dclose_wins\": {p3_arm4_strict_dclose_wins},\n"));
    j.push_str(&format!("  \"panel3_arm4_dclose_ties\": {p3_arm4_dclose_ties},\n"));
    j.push_str(&format!("  \"panel3_arm4_strict_dclose_losses\": {p3_arm4_strict_dclose_losses},\n"));
    j.push_str(&format!("  \"panel3_min_ops_arm3_over_arm2\": {p3_min_ops_arm3_over_arm2:.4},\n"));
    j.push_str(&format!("  \"panel3_max_ops_arm3_over_arm2\": {p3_max_ops_arm3_over_arm2:.4},\n"));
    j.push_str(&format!("  \"panel4_cells\": {},\n", p4_summaries.len()));
    j.push_str(&format!("  \"panel4_draws\": {total_msolve_draws},\n"));
    j.push_str(&format!("  \"panel4_runs\": {},\n", total_msolve_draws * 4));
    j.push_str(&format!("  \"panel4_unsat_draws\": {p4_unsat_total},\n"));
    j.push_str(&format!("  \"panel4_sat_draws_total\": {p4_sat_draws_total},\n"));
    j.push_str(&format!("  \"panel4_sat_draws_agreed\": {p4_sat_draws_agreed},\n"));
    j.push_str(&format!("  \"panel4_witness_agreement_rate\": {witness_agreement_rate:.6},\n"));
    j.push_str(&format!("  \"panel4_msolve_false_refutations\": {p4_msolve_false_refutations},\n"));
    j.push_str(&format!("  \"panel4_arm3_strict_f4deg_wins\": {p4_arm3_strict_f4deg_wins},\n"));
    j.push_str(&format!("  \"panel4_arm4_strict_f4deg_wins\": {p4_arm4_strict_f4deg_wins},\n"));
    j.push_str(&format!("  \"panel4_min_cells_arm3_over_arm2\": {p4_min_cells_arm3_over_arm2:.4},\n"));
    j.push_str(&format!("  \"panel4_max_cells_arm3_over_arm2\": {p4_max_cells_arm3_over_arm2:.4},\n"));
    j.push_str(&format!("  \"panel4_min_cells_arm2_over_arm1\": {p4_min_cells_arm2_over_arm1:.4},\n"));
    j.push_str(&format!("  \"panel4_max_cells_arm2_over_arm1\": {p4_max_cells_arm2_over_arm1:.4},\n"));

    // Panel 1 rows
    j.push_str("  \"panel1_rows\": [\n");
    for (idx, r) in p1_rows.iter().enumerate() {
        let comma = if idx + 1 < p1_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"n\": {}, \"a\": {}, \"b\": {}, \"triples\": {}, \"all_on_e_trace_zero\": {}, \"all_on_twist_trace_one\": {}, \"mixed_triples\": {}, \"trace_mismatches\": {}, \"lift_checked\": {}, \"lift_ok\": {}, \"line_norm_checked\": {}, \"line_norm_ok\": {}}}{comma}\n",
            r.n, r.a, r.b, r.triples, r.all_on_e_trace_zero, r.all_on_twist_trace_one,
            r.mixed_triples, r.trace_mismatches, r.lift_checked, r.lift_ok,
            r.line_norm_checked, r.line_norm_ok
        ));
    }
    j.push_str("  ],\n");

    // Panel 2 rows
    j.push_str("  \"panel2_rows\": [\n");
    for (idx, r) in p2_rows.iter().enumerate() {
        let comma = if idx + 1 < p2_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"n\": {}, \"m\": {}, \"l\": {}, \"a\": {}, \"nvars_cubic\": {}, \"neqs_arm1\": {}, \"neqs_arm4\": {}, \"nvars_quad\": {}, \"neqs_quad\": {}, \"mono_arm1\": {}, \"mono_arm2\": {}, \"mono_arm3\": {}, \"terms_arm1\": {}, \"terms_arm2\": {}, \"terms_arm3\": {}, \"terms_arm4\": {}, \"terms_ratio_mu_over_w\": {:.6}, \"all_planted_hold\": {}, \"min_flip_ratio\": {:.4}}}{comma}\n",
            r.n, r.m, r.l, r.a, r.nvars_cubic, r.neqs_arm1, r.neqs_arm4, r.nvars_quad, r.neqs_quad,
            r.mono_arm1, r.mono_arm2, r.mono_arm3, r.terms_arm1, r.terms_arm2, r.terms_arm3,
            r.terms_arm4, r.terms_ratio_mu_over_w, r.all_planted_hold, r.min_flip_ratio
        ));
    }
    j.push_str("  ],\n");

    // Panel 3 cell summaries
    j.push_str("  \"panel3_cell_summaries\": [\n");
    for (idx, s) in p3_summaries.iter().enumerate() {
        let comma = if idx + 1 < p3_summaries.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"cell\": \"{}\", \"n\": {}, \"m\": {}, \"l\": {}, \"a\": {}, \"unsat_n\": {}, \"sat_n\": {}, \"mode_dclose\": [{}, {}, {}, {}], \"mean_dclose\": [{:.3}, {:.3}, {:.3}, {:.3}], \"mean_rows\": [{:.1}, {:.1}, {:.1}, {:.1}], \"mean_active_cols\": [{:.1}, {:.1}, {:.1}, {:.1}], \"mean_ops_xor\": [{:.1}, {:.1}, {:.1}, {:.1}], \"arm3_wins_dclose\": {}, \"arm4_wins_dclose\": {}, \"ops_ratio_arm3_over_arm2\": {:.4}, \"ops_ratio_arm4_over_arm1\": {:.4}, \"ops_ratio_arm2_over_arm1\": {:.4}}}{comma}\n",
            json_escape(&s.cell), s.n, s.m, s.l, s.a, s.unsat_n, s.sat_n,
            s.arm_mode_dclose[0], s.arm_mode_dclose[1], s.arm_mode_dclose[2], s.arm_mode_dclose[3],
            s.arm_mean_dclose[0], s.arm_mean_dclose[1], s.arm_mean_dclose[2], s.arm_mean_dclose[3],
            s.arm_mean_rows[0], s.arm_mean_rows[1], s.arm_mean_rows[2], s.arm_mean_rows[3],
            s.arm_mean_active_cols[0], s.arm_mean_active_cols[1], s.arm_mean_active_cols[2], s.arm_mean_active_cols[3],
            s.arm_mean_ops_xor[0], s.arm_mean_ops_xor[1], s.arm_mean_ops_xor[2], s.arm_mean_ops_xor[3],
            s.arm3_wins_dclose, s.arm4_wins_dclose,
            s.ops_ratio_arm3_over_arm2, s.ops_ratio_arm4_over_arm1, s.ops_ratio_arm2_over_arm1
        ));
    }
    j.push_str("  ],\n");

    // Panel 4 cell summaries
    j.push_str("  \"panel4_cell_summaries\": [\n");
    for (idx, s) in p4_summaries.iter().enumerate() {
        let comma = if idx + 1 < p4_summaries.len() { "," } else { "" };
        let sat_cnts: Vec<String> = s.sat_outer_counts.iter().map(|c| c.to_string()).collect();
        j.push_str(&format!(
            "    {{\"cell\": \"{}\", \"tier\": \"{}\", \"n\": {}, \"m\": {}, \"l\": {}, \"a\": {}, \"unsat_n\": {}, \"sat_n\": {}, \"mean_f4deg\": [{:.3}, {:.3}, {:.3}, {:.3}], \"mean_peak_rows\": [{:.1}, {:.1}, {:.1}, {:.1}], \"mean_peak_cols\": [{:.1}, {:.1}, {:.1}, {:.1}], \"mean_peak_cells\": [{:.1}, {:.1}, {:.1}, {:.1}], \"mean_total_cells\": [{:.1}, {:.1}, {:.1}, {:.1}], \"mean_density_pct\": [{:.3}, {:.3}, {:.3}, {:.3}], \"arm3_wins_f4deg\": {}, \"arm4_wins_f4deg\": {}, \"cells_ratio_arm3_over_arm2\": {:.4}, \"cells_ratio_arm4_over_arm1\": {:.4}, \"cells_ratio_arm2_over_arm1\": {:.4}, \"sat_outer_counts\": [{}]}}{comma}\n",
            json_escape(&s.cell), s.tier, s.n, s.m, s.l, s.a, s.unsat_n, s.sat_n,
            s.arm_mean_f4deg[0], s.arm_mean_f4deg[1], s.arm_mean_f4deg[2], s.arm_mean_f4deg[3],
            s.arm_mean_peak_rows[0], s.arm_mean_peak_rows[1], s.arm_mean_peak_rows[2], s.arm_mean_peak_rows[3],
            s.arm_mean_peak_cols[0], s.arm_mean_peak_cols[1], s.arm_mean_peak_cols[2], s.arm_mean_peak_cols[3],
            s.arm_mean_peak_cells[0], s.arm_mean_peak_cells[1], s.arm_mean_peak_cells[2], s.arm_mean_peak_cells[3],
            s.arm_mean_total_cells[0], s.arm_mean_total_cells[1], s.arm_mean_total_cells[2], s.arm_mean_total_cells[3],
            s.arm_mean_density_pct[0], s.arm_mean_density_pct[1], s.arm_mean_density_pct[2], s.arm_mean_density_pct[3],
            s.arm3_wins_f4deg, s.arm4_wins_f4deg,
            s.cells_ratio_arm3_over_arm2, s.cells_ratio_arm4_over_arm1, s.cells_ratio_arm2_over_arm1,
            sat_cnts.join(", ")
        ));
    }
    j.push_str("  ]\n");
    j.push_str("}\n");

    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create output dir");
        }
    }
    fs::write(&out_path, j).expect("write measurements.json");

    // Emit clean summary to stdout for benchrec / operator visibility
    println!(
        "BIN-QUADRATISED-CHAIN-CLOSURE-20261225 complete in {elapsed_s:.3}s | P1 triples={p1_total_triples} mixed={p1_mixed_triples} mismatch={p1_trace_mismatches} | P2 cells={}/{} ratio=[{p2_min_terms_ratio:.3}x,{p2_max_terms_ratio:.3}x] | P3 Rust/msolve={}/{} arm3_dclose_wins={p3_arm3_strict_dclose_wins}/{p3_unsat_total} arm4_dclose_wins={p3_arm4_strict_dclose_wins}/{p3_unsat_total} | P4 witness={p4_sat_draws_agreed}/{p4_sat_draws_total} arm3_f4_wins={p4_arm3_strict_f4deg_wins}/{p4_unsat_total} arm4_f4_wins={p4_arm4_strict_f4deg_wins}/{p4_unsat_total} | falsifier={falsifier_triggered}",
        p2_identical_support_cells,
        p2_rows.len(),
        p3_rust_msolve_matches,
        p3_draws.len() * 4,
    );
}
