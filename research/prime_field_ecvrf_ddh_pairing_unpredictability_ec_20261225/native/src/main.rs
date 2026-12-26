#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::Path;

use prime_ecvrf_ddh_wall::panels::{run_all_panels, serialize_report_json};
use prime_ecvrf_ddh_wall::stats::parse_seeds_json;

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = None::<String>;
    let mut out_path = None::<String>;

    let mut i = 1usize;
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
                eprintln!("unknown argument: {other}");
                std::process::exit(2);
            }
        }
        i += 1;
    }

    let seeds_file = seeds_path.expect("usage: prime_ecvrf_ddh_wall --seeds SEEDS.json --out results.json");
    let out_file = out_path.expect("usage: prime_ecvrf_ddh_wall --seeds SEEDS.json --out results.json");

    let seeds_text = fs::read_to_string(&seeds_file).expect("failed to read SEEDS.json");
    let cfg = parse_seeds_json(&seeds_text);
    let report = run_all_panels(&cfg);
    let json = serialize_report_json(&report);

    if let Some(parent) = Path::new(&out_file).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("failed to create output directory");
        }
    }
    fs::write(&out_file, &json).expect("failed to write results.json");

    let p1a_ok: usize = report.p1a_rows.iter().map(|r| r.complete_ok).sum();
    let p1a_tot: usize = report.p1a_rows.iter().map(|r| r.proofs).sum();
    let p1b_real: usize = report.p1b_rows.iter().map(|r| r.real_pass).sum();
    let p1b_rand: usize = report.p1b_rows.iter().map(|r| r.random_reject).sum();
    let p2_ok: usize = report.p2_rows.iter().map(|r| r.recovered_ok).sum();
    let p2_tot: usize = report.p2_rows.iter().map(|r| r.pairs).sum();
    let p3a_dist: usize = report.p3a_rows.iter().filter(|r| r.distinguishable).count();
    let p3b_sim: usize = report.p3b_rows.iter().map(|r| r.sim_verified).sum();
    let p3b_dist: usize = report.p3b_rows.iter().filter(|r| r.distinguishable).count();
    let p4_ok: usize = report.p4_rows.iter().map(|r| r.rho_verified).sum();
    let p4_tot: usize = report.p4_rows.iter().map(|r| r.targets).sum();

    println!(
        "Wave 107C done in {:.3}s | P1A {}/{} | P1B k=2 {}/160 real & {}/160 rand (AUC={:.4}, MI_bc={:.4}) | P2 {}/{} | P3A {}/28 dist | P3B sim {}/14000, {}/28 dist | P4 rho {}/{} (slope={:.4})",
        report.wall_s,
        p1a_ok,
        p1a_tot,
        p1b_real,
        p1b_rand,
        report.p1b_pooled_auc,
        report.p1b_pooled_mi_bc,
        p2_ok,
        p2_tot,
        p3a_dist,
        p3b_sim,
        p3b_dist,
        p4_ok,
        p4_tot,
        report.p4_rho_gops_ols.slope
    );
}
