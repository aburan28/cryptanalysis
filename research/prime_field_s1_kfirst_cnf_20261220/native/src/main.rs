#![forbid(unsafe_code)]

use s1_kfirst_cnf::{
    median_u64, ols_slope, solve_instance, Arm, Instance, SolveOutcome, Solver, BIT_LENGTHS,
    PRIMES, SEEDS_PER_CELL, TIMEOUT_SECS,
};
use std::env;
use std::fmt::Write as FmtWrite;
use std::fs;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;
use std::thread;

fn run_otto_one(args: &[String]) {
    let mut prime = 257u64;
    let mut bits = 8usize;
    let mut arm = Arm::Free;
    let mut solver = Solver::Cadical;
    let mut seed_arg: Option<u64> = None;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--prime" => {
                i += 1;
                prime = args[i].parse().expect("valid --prime");
            }
            "--bits" => {
                i += 1;
                bits = args[i].parse().expect("valid --bits");
            }
            "--arm" => {
                i += 1;
                arm = Arm::parse(&args[i]).expect("valid --arm");
            }
            "--solver" => {
                i += 1;
                solver = Solver::parse(&args[i]).expect("valid --solver");
            }
            other => {
                seed_arg = Some(other.parse().expect("valid seed"));
            }
        }
        i += 1;
    }

    let seed = seed_arg.expect("seed positional argument required");
    let inst = Instance::generate(prime, bits, seed);
    let out = solve_instance(&inst, arm, solver, TIMEOUT_SECS, "otto");
    let solved = if out.status == "SATISFIABLE" { 1 } else { 0 };
    let verified = if out.verified { 1 } else { 0 };
    println!(
        "{{\"conflicts\":{},\"decisions\":{},\"propagations\":{},\"solved\":{},\"verified\":{},\"wall_ms\":{}}}",
        out.conflicts, out.decisions, out.propagations, solved, verified, out.wall_ms
    );
}

fn format_json_results(outcomes: &[SolveOutcome]) -> String {
    let mut out = String::new();
    let _ = writeln!(out, "{{");
    let _ = writeln!(out, "  \"study_id\": \"PRIME-S1-KFIRST-CNF-20261220\",");
    let _ = writeln!(out, "  \"timeout_secs\": {TIMEOUT_SECS},");
    let _ = writeln!(out, "  \"runs\": [");
    for (idx, r) in outcomes.iter().enumerate() {
        let comma = if idx + 1 < outcomes.len() { "," } else { "" };
        let rec = match r.recovered_k {
            Some(v) => v.to_string(),
            None => "null".to_string(),
        };
        let _ = writeln!(
            out,
            "    {{\"prime\":{},\"bits\":{},\"seed_idx\":{},\"arm\":\"{}\",\"solver\":\"{}\",\"num_vars\":{},\"num_clauses\":{},\"status\":\"{}\",\"conflicts\":{},\"decisions\":{},\"propagations\":{},\"wall_ms\":{},\"planted_k\":{},\"recovered_k\":{},\"verified\":{}}}{}",
            r.prime,
            r.bits,
            r.seed_idx,
            r.arm.as_str(),
            r.solver.as_str(),
            r.num_vars,
            r.num_clauses,
            r.status,
            r.conflicts,
            r.decisions,
            r.propagations,
            r.wall_ms,
            r.planted_k,
            rec,
            r.verified,
            comma
        );
    }
    let _ = writeln!(out, "  ],");
    let _ = writeln!(out, "  \"fits\": [");
    let mut fit_rows = Vec::new();
    for &p in &PRIMES {
        for &solver in &Solver::ALL {
            for &arm in &Arm::ALL {
                let mut xs = Vec::new();
                let mut ys = Vec::new();
                let mut med_b10 = 0.0;
                let mut med_b12 = 0.0;
                let mut solved_total = 0usize;
                let mut verified_total = 0usize;
                let mut cell_total = 0usize;
                for &b in &BIT_LENGTHS {
                    let cell: Vec<&SolveOutcome> = outcomes
                        .iter()
                        .filter(|o| o.prime == p && o.bits == b && o.arm == arm && o.solver == solver)
                        .collect();
                    cell_total += cell.len();
                    let solved_vals: Vec<u64> = cell
                        .iter()
                        .filter(|o| o.status == "SATISFIABLE")
                        .map(|o| o.conflicts)
                        .collect();
                    solved_total += solved_vals.len();
                    verified_total += cell.iter().filter(|o| o.verified).count();
                    let med = if !solved_vals.is_empty() {
                        median_u64(&solved_vals)
                    } else {
                        let all_vals: Vec<u64> = cell.iter().map(|o| o.conflicts).collect();
                        median_u64(&all_vals)
                    };
                    if b == 10 {
                        med_b10 = med;
                    }
                    if b == 12 {
                        med_b12 = med;
                    }
                    let eff_bits = if arm == Arm::StagedJHalf {
                        (b - b / 2) as f64
                    } else {
                        b as f64
                    };
                    xs.push(eff_bits);
                    ys.push((med + 1.0).log2());
                }
                let (slope, intercept) = ols_slope(&xs, &ys);
                fit_rows.push(format!(
                    "    {{\"prime\":{},\"solver\":\"{}\",\"arm\":\"{}\",\"slope_s\":{:.6},\"intercept\":{:.6},\"med_conflicts_b10\":{:.2},\"med_conflicts_b12\":{:.2},\"solved\":{},\"verified\":{},\"total\":{}}}",
                    p,
                    solver.as_str(),
                    arm.as_str(),
                    slope,
                    intercept,
                    med_b10,
                    med_b12,
                    solved_total,
                    verified_total,
                    cell_total
                ));
            }
        }
    }
    for (idx, row) in fit_rows.iter().enumerate() {
        let comma = if idx + 1 < fit_rows.len() { "," } else { "" };
        let _ = writeln!(out, "{row}{comma}");
    }
    let _ = writeln!(out, "  ]");
    let _ = writeln!(out, "}}");
    out
}

fn run_grid(out_path: &str) {
    let mut jobs: Vec<(usize, Instance, Arm, Solver)> = Vec::new();
    for &p in &PRIMES {
        for &b in &BIT_LENGTHS {
            for seed_idx in 0..SEEDS_PER_CELL {
                let inst = Instance::generate(p, b, seed_idx);
                for &arm in &Arm::ALL {
                    for &solver in &Solver::ALL {
                        let idx = jobs.len();
                        jobs.push((idx, inst.clone(), arm, solver));
                    }
                }
            }
        }
    }

    let total = jobs.len();
    let next_idx = AtomicUsize::new(0);
    let results: Mutex<Vec<Option<SolveOutcome>>> = Mutex::new(vec![None; total]);
    let workers = thread::available_parallelism()
        .map(|n| n.get().min(16))
        .unwrap_or(4);

    thread::scope(|s| {
        for _ in 0..workers {
            s.spawn(|| loop {
                let pos = next_idx.fetch_add(1, Ordering::Relaxed);
                if pos >= total {
                    break;
                }
                let (idx, ref inst, arm, solver) = jobs[pos];
                let tag = format!("g{idx}");
                let res = solve_instance(inst, arm, solver, TIMEOUT_SECS, &tag);
                eprintln!(
                    "[{:3}/{total}] p={} b={:2} seed={} arm={:12} solver={:7} status={:11} conflicts={:7} wall_ms={:5} verified={}",
                    idx + 1,
                    res.prime,
                    res.bits,
                    res.seed_idx,
                    res.arm.as_str(),
                    res.solver.as_str(),
                    res.status,
                    res.conflicts,
                    res.wall_ms,
                    res.verified
                );
                let mut guard = results.lock().expect("lock results");
                guard[idx] = Some(res);
            });
        }
    });

    let outcomes: Vec<SolveOutcome> = results
        .into_inner()
        .expect("unwrap results")
        .into_iter()
        .map(|o| o.expect("all jobs completed"))
        .collect();
    let json = format_json_results(&outcomes);
    fs::write(out_path, &json).expect("write results json");
    let solved = outcomes.iter().filter(|o| o.status == "SATISFIABLE").count();
    let verified = outcomes.iter().filter(|o| o.verified).count();
    println!("Wrote {total} runs to {out_path}: solved={solved}/{total}, verified={verified}/{solved}");
}

fn main() {
    let args: Vec<String> = env::args().skip(1).collect();
    if args.is_empty() {
        eprintln!("Usage: s1_kfirst_cnf --run-grid --out <path> | --otto-one --prime P --bits B --arm ARM --solver SOLVER <seed>");
        std::process::exit(2);
    }
    match args[0].as_str() {
        "--run-grid" => {
            let mut out_path = "results-summary.json".to_string();
            let mut i = 1;
            while i < args.len() {
                if args[i] == "--out" {
                    i += 1;
                    out_path = args[i].clone();
                }
                i += 1;
            }
            run_grid(&out_path);
        }
        "--otto-one" => run_otto_one(&args[1..]),
        other => {
            eprintln!("Unknown mode: {other}");
            std::process::exit(2);
        }
    }
}
