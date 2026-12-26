#![forbid(unsafe_code)]

use prime_ffs_bgjt_frobenius_wall::{
    parse_seeds_json, run_all_panels, serialize_results_json, SeedsConfig,
};
use std::env;
use std::fs;
use std::path::Path;

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path: Option<String> = None;
    let mut out_path: Option<String> = None;

    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                if i < args.len() {
                    seeds_path = Some(args[i].clone());
                }
            }
            "--out" => {
                i += 1;
                if i < args.len() {
                    out_path = Some(args[i].clone());
                }
            }
            _ => {}
        }
        i += 1;
    }

    let cfg = if let Some(sp) = seeds_path {
        let content = fs::read_to_string(&sp).unwrap_or_else(|e| {
            panic!("failed to read seeds file {sp}: {e}");
        });
        parse_seeds_json(&content)
    } else {
        SeedsConfig::default()
    };

    let results = run_all_panels(&cfg);
    let json = serialize_results_json(&results);

    if let Some(op) = out_path {
        if let Some(parent) = Path::new(&op).parent() {
            fs::create_dir_all(parent).expect("create output directory");
        }
        fs::write(&op, &json).expect("write results JSON");
    }

    println!(
        "Wave 95B complete in {:.3}s: P1 FFS {}/{} (slope {:.4} vs rho {:.4}), P2 BGJT {}/{} ({}/{} splits), P3A {}/{} annih, P3B {} valid EC rels, P4 rho {}/{} (slope {:.4}) vs probes {}/28, {}/28",
        results.wall_s,
        results.panel1.ffs_verified,
        results.panel1.ffs_total,
        results.panel1.ffs_trials_ols.slope,
        results.panel1.rho_ops_ols.slope,
        results.panel2.fields_fully_verified,
        results.panel2.total_fields,
        results.panel2.total_splitting_verified,
        results.panel2.total_splitting_tested,
        results.panel3.p3a_frob_annihilated,
        results.panel3.targets_total,
        results.panel3.p3b_total_valid_ec_relations,
        results.panel4.rho_verified,
        results.panel4.rho_total,
        results.panel4.rho_ols.slope,
        results.panel4.digit_poly_probe_solved,
        results.panel4.frob_split_probe_solved
    );
}
