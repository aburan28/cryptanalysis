#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::PathBuf;

use prime_eds_stange_ward_wall::{results_to_json, run_full_study};

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path: Option<PathBuf> = None;
    let mut seeds_path: Option<PathBuf> = None;

    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--out" => {
                i += 1;
                if i < args.len() {
                    out_path = Some(PathBuf::from(&args[i]));
                }
            }
            "--seeds" => {
                i += 1;
                if i < args.len() {
                    seeds_path = Some(PathBuf::from(&args[i]));
                }
            }
            _ => {}
        }
        i += 1;
    }

    if let Some(sp) = &seeds_path {
        let content = fs::read_to_string(sp).expect("failed to read SEEDS.json");
        assert!(
            content.contains("PRIME-ELLIPTIC-DIVISIBILITY-NETS-STANGE-WARD-EC-WALL-20261225"),
            "SEEDS.json study_id mismatch"
        );
    }

    let results = run_full_study();
    let json = results_to_json(&results);

    if let Some(op) = out_path {
        if let Some(parent) = op.parent() {
            fs::create_dir_all(parent).expect("failed to create output directory");
        }
        fs::write(&op, &json).expect("failed to write results JSON");
    }

    println!(
        "Wave 92B COMPLETE in {:.3}s | P1: Ward {}/{}, Coord {}/{}, Shipsey {}/{} (OLS={:.4} vs seq {:.4}), W_N=0 {}/{} | P2A: k=2 Stange=Miller {}/{}, Bilin {}/{}, Solved {}/{} (IC OLS={:.4} vs rho {:.4}, 20b={:.2}x) | P2B: 37a1 Z-Ward {}/{}, 2^(k^2-1) {}/{}, R^2={:.6}, O(1) rec {}/{} | P3A: rank=N {}/{}, QP {}/{}, BM min/N={:.4} (OLS={:.4}, R^2={:.6}) | P3BC: gauge {}/{}, F_p net id {}/{}, trivial {}/{}, max|Z_AUC|={:.3}, max MI_bc={:.6} bits | P4: rho {}/{} (OLS={:.4}, S={:.3}), EDS-probe {}/{}, Stange-Fp-probe {}/{}",
        results.wall_seconds,
        results.panel1.ward_checks_passed,
        results.panel1.ward_checks_total,
        results.panel1.coord_checks_passed,
        results.panel1.coord_checks_total,
        results.panel1.shipsey_parity_passed,
        results.panel1.total_curves,
        results.panel1.shipsey_ols_slope,
        results.panel1.seq_linear_ols_slope,
        results.panel1.rank_w_n_zero_passed,
        results.panel1.total_curves,
        results.panel2a.miller_matches,
        results.panel2a.total_curves,
        results.panel2a.bilinearity_matches,
        results.panel2a.total_curves,
        results.panel2a.verified_solves,
        results.panel2a.total_curves,
        results.panel2a.stange_t2_ic_ols_slope,
        results.panel2a.k2_rho_ols_slope,
        results.panel2a.speedup_20b_ratio,
        results.panel2b.ward_z_passed,
        results.panel2b.ward_z_checks,
        results.panel2b.gauge_2pow_passed,
        results.panel2b.gauge_2pow_checks,
        results.panel2b.fit_r2_full,
        results.panel2b.o1_index_recoveries,
        results.panel2b.o1_index_total,
        results.panel3.panel3a_exact_rank_n,
        results.panel3.panel3a_curves,
        results.panel3.panel3a_quasi_period_exact,
        results.panel3.panel3a_curves,
        results.panel3.panel3a_bm_min_ratio_n,
        results.panel3.panel3a_bm_ols_slope,
        results.panel3.panel3a_bm_r2,
        results.panel3.gauge_ward_passed,
        results.panel3.gauge_ward_checks,
        results.panel3.fp_net_formula_matches,
        results.panel3.panel3bc_targets,
        results.panel3.fp_reduced_pairing_trivial_count,
        results.panel3.panel3bc_targets,
        results.panel3.max_abs_z_auc,
        results.panel3.max_mi_bc_bits,
        results.panel4.cold_rho_verified,
        results.panel4.cold_rho_total,
        results.panel4.cold_rho_ols_slope,
        results.panel4.cold_rho_mean_s_ratio,
        results.panel4.cold_eds_ratio_probe_solves,
        results.panel4.cold_eds_ratio_probe_total,
        results.panel4.cold_stange_fp_net_probe_solves,
        results.panel4.cold_stange_fp_net_probe_total,
    );
}
