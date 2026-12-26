#![forbid(unsafe_code)]

mod bigint;
mod covers;
mod fp;
mod panels;

use std::env;
use std::fs;
use std::path::PathBuf;

use panels::{results_to_json, run_all_panels, SeedsConfig};

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = PathBuf::from(
        "research/prime_field_selmer_descent_kummer_20261225/SEEDS.json",
    );
    let mut out_path = PathBuf::from(
        "research/prime_field_selmer_descent_kummer_20261225/results/measurements.json",
    );

    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" if i + 1 < args.len() => {
                seeds_path = PathBuf::from(&args[i + 1]);
                i += 2;
            }
            "--out" if i + 1 < args.len() => {
                out_path = PathBuf::from(&args[i + 1]);
                i += 2;
            }
            other => panic!("unknown argument: {other}"),
        }
    }

    let seeds_text = fs::read_to_string(&seeds_path)
        .unwrap_or_else(|e| panic!("failed to read {}: {e}", seeds_path.display()));
    let seeds = SeedsConfig::parse_from_str(&seeds_text);

    let res = run_all_panels(&seeds);
    let json = results_to_json(&res);

    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("create results dir");
    }
    fs::write(&out_path, &json).expect("write measurements.json");

    let eq_pass = res.panel1_eq_rows.iter().filter(|r| r.passed).count();
    let cd_ok: usize = res.panel1_fp_rows.iter().map(|r| r.cd_parity_ok).sum();
    let c3_ok: usize = res.panel1_fp_rows.iter().map(|r| r.c3_parity_ok).sum();
    let p2_max_mi = res
        .panel2_rows
        .iter()
        .map(|r| r.prime_subgroup_mi_bits)
        .fold(0.0f64, f64::max);
    let p3_rho_ok: usize = res.panel3_rows.iter().map(|r| r.rho_solved).sum();
    let p3_cd_ok: usize = res.panel3_rows.iter().map(|r| r.cd_solved).sum();
    let p3_c3_ok: usize = res.panel3_rows.iter().map(|r| r.c3_solved).sum();

    println!(
        "PRIME-SELMER-DESCENT-KUMMER-LIFT-20261225 completed in {:.3}s | E(Q) pos-ctrl={}/10 | C_d/C_3 parity={}/64000 | P2 prime-subgroup max MI={:.6} bits | P3 E2E rho={}/240 cd={}/80 c3={}/80 | OLS alpha: rho={:.4}, C_d={:.4}, C_3={:.4} | falsifier={}",
        res.elapsed_s,
        eq_pass,
        cd_ok + c3_ok,
        p2_max_mi,
        p3_rho_ok,
        p3_cd_ok,
        p3_c3_ok,
        res.panel3_ols_rho.slope,
        res.panel3_ols_cd.slope,
        res.panel3_ols_c3.slope,
        res.falsifier_triggered
    );
}
