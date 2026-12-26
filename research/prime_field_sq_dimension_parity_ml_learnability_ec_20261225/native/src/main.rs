#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::Path;
use std::process;

use prime_sq_ml_wall::{render_results_json, run_full_study, SeedConfig};

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path: Option<String> = None;
    let mut out_path: Option<String> = None;

    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = args.get(i).cloned();
            }
            "--out" => {
                i += 1;
                out_path = args.get(i).cloned();
            }
            other => {
                eprintln!("Unknown argument: {other}");
                process::exit(2);
            }
        }
        i += 1;
    }

    let seeds_file = seeds_path.unwrap_or_else(|| {
        eprintln!("Usage: prime_sq_ml_wall --seeds SEEDS.json --out results.json");
        process::exit(2);
    });
    let out_file = out_path.unwrap_or_else(|| {
        eprintln!("Usage: prime_sq_ml_wall --seeds SEEDS.json --out results.json");
        process::exit(2);
    });

    let seeds_str = fs::read_to_string(&seeds_file).unwrap_or_else(|e| {
        eprintln!("Failed to read {seeds_file}: {e}");
        process::exit(1);
    });
    let cfg = SeedConfig::from_json_str(&seeds_str).unwrap_or_else(|e| {
        eprintln!("Failed to parse {seeds_file}: {e}");
        process::exit(1);
    });

    let res = run_full_study(&cfg);
    let json = render_results_json(&res);

    if let Some(parent) = Path::new(&out_file).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).unwrap_or_else(|e| {
                eprintln!("Failed to create output dir: {e}");
                process::exit(1);
            });
        }
    }
    fs::write(&out_file, json).unwrap_or_else(|e| {
        eprintln!("Failed to write {out_file}: {e}");
        process::exit(1);
    });

    println!(
        "Wave 107B complete in {:.3}s | P1: {}/{} primes ({}/{} tasks, min_acc={:.4}, min_auc={:.4}) | P2: FWHT {}/{}, GF2 {}/{}, ML learned {}/{}/{} | P3A: Parseval {}/{} (max_err={:.2e}), max|Z|={:.3}, OLS_LSB={:.3}, OLS_MSB={:.3} | P3B: learned {}/{}, halving oracle {}/{} vs MLP {}/{} RBF {}/{}, max|Z|={:.3} | P4: rho {}/{} ({} B RAM, steps_OLS={:.3}, ops30_OLS={:.3}) vs SQ_OLS={:.3} (ML beats rho {}/{})",
        res.total_wall_s,
        res.panel1.passed_primes,
        res.panel1.total_primes,
        res.panel1.passed_learner_tasks,
        res.panel1.total_learner_tasks,
        res.panel1.min_acc_overall,
        res.panel1.min_auc_overall,
        res.panel2.fwht_ortho_exact_count,
        res.panel2.total_parities,
        res.panel2.gf2_recovered_count,
        res.panel2.total_parities,
        res.panel2.mlp_learned_count,
        res.panel2.rbf_learned_count,
        res.panel2.knn_learned_count,
        res.panel3a.parseval_exact_count,
        res.panel3a.total_curves,
        res.panel3a.max_parseval_err,
        res.panel3a.max_abs_pooled_z,
        res.panel3a.ols_msq_lsb.slope,
        res.panel3a.ols_msq_msb.slope,
        res.panel3b.learned_curves_any,
        res.panel3b.total_curves,
        res.panel3b.oracle_halving_solved,
        res.panel3b.total_curves,
        res.panel3b.mlp_halving_solved,
        res.panel3b.total_curves,
        res.panel3b.rbf_halving_solved,
        res.panel3b.total_curves,
        res.panel3b.max_abs_z_all,
        res.panel4.verified_rho_solves,
        res.panel4.total_rho_solves,
        res.panel4.max_rho_peak_bytes,
        res.panel4.ols_rho_steps.slope,
        res.panel4.ols_rho_ops30.slope,
        res.panel4.ols_sq_sample_bound.slope,
        res.panel4.ml_beats_rho_count,
        res.panel4.total_curves,
    );
}
