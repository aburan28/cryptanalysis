#![forbid(unsafe_code)]

mod ec;
mod panels;
mod prng;
mod stats;

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use panels::{run_panel1a, run_panel1b, run_panel2, run_panel3a, run_panel3b_and_4};
use prng::SeedsManifest;

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" if i + 1 < args.len() => {
                seeds_path = args[i + 1].clone();
                i += 2;
            }
            "--out" if i + 1 < args.len() => {
                out_path = args[i + 1].clone();
                i += 2;
            }
            other => {
                eprintln!("Unknown argument: {other}");
                std::process::exit(2);
            }
        }
    }
    if seeds_path.is_empty() || out_path.is_empty() {
        eprintln!("Usage: prime_convex_wall --seeds <SEEDS.json> --out <results.json>");
        std::process::exit(2);
    }

    let t0 = Instant::now();
    let seeds_src = fs::read_to_string(&seeds_path)
        .unwrap_or_else(|e| panic!("failed reading {seeds_path}: {e}"));
    let manifest = SeedsManifest::parse(&seeds_src)
        .unwrap_or_else(|e| panic!("failed parsing {seeds_path}: {e}"));

    let (p1a_rows, p1a_sum) = run_panel1a(&manifest);
    let (p1b_rows, p1b_sum) = run_panel1b(&manifest);
    let (p2_rows, p2_sum) = run_panel2(&manifest);
    let (p3a_rows, p3a_sum) = run_panel3a(&manifest);
    let (p3b_rows, p3b_sum) = run_panel3b_and_4(&manifest);
    let wall_s = t0.elapsed().as_secs_f64();

    let mut json = String::with_capacity(65_536);
    json.push_str("{\n");
    json.push_str("  \"study_id\": \"PRIME-CONVEX-LP-SDP-GRADIENT-DESCENT-RELAXATION-EC-WALL-20261225\",\n");
    json.push_str("  \"experiment_id\": \"EXP-PCON-001\",\n");
    json.push_str(&format!("  \"wall_s\": {:.6},\n", wall_s));

    // Panel 1A summary & rows
    json.push_str(&format!(
        "  \"panel1a_summary\": {{\n    \"total\": {},\n    \"solved\": {},\n    \"ols_slope\": {:.6},\n    \"ols_r2\": {:.6},\n    \"max_local_min_count\": {},\n    \"min_lag1_autocorr\": {:.6},\n    \"mean_evals\": {:.4}\n  }},\n",
        p1a_sum.total,
        p1a_sum.solved,
        p1a_sum.ols_slope,
        p1a_sum.ols_r2,
        p1a_sum.max_local_min_count,
        p1a_sum.min_lag1_autocorr,
        p1a_sum.mean_evals
    ));
    json.push_str("  \"panel1a_rows\": [\n");
    for (idx, r) in p1a_rows.iter().enumerate() {
        let comma = if idx + 1 < p1a_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"bits\": {}, \"n_scale\": {}, \"slope_a\": {}, \"k_true\": {}, \"k_rec\": {}, \"exact_match\": {}, \"evals\": {}, \"local_min_count\": {}, \"lag1_autocorr\": {:.6}}}{}\n",
            r.bits, r.n_scale, r.slope_a, r.k_true, r.k_rec, r.exact_match, r.evals, r.local_min_count, r.lag1_autocorr, comma
        ));
    }
    json.push_str("  ],\n");

    // Panel 1B summary & rows
    json.push_str(&format!(
        "  \"panel1b_summary\": {{\n    \"total\": {},\n    \"solved\": {},\n    \"max_cont_err\": {:.6},\n    \"mean_iters\": {:.4}\n  }},\n",
        p1b_sum.total, p1b_sum.solved, p1b_sum.max_cont_err, p1b_sum.mean_iters
    ));
    json.push_str("  \"panel1b_rows\": [\n");
    for (idx, r) in p1b_rows.iter().enumerate() {
        let comma = if idx + 1 < p1b_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"instance_id\": {}, \"dim_n\": {}, \"measurements_m\": {}, \"sparsity_wt\": {}, \"exact_match\": {}, \"max_cont_err\": {:.6}, \"residual_l2\": {:.6}, \"iters_used\": {}}}{}\n",
            r.instance_id, r.dim_n, r.measurements_m, r.sparsity_wt, r.exact_match, r.max_cont_err, r.residual_l2, r.iters_used, comma
        ));
    }
    json.push_str("  ],\n");

    // Panel 2 summary & rows
    json.push_str(&format!(
        "  \"panel2_summary\": {{\n    \"total\": {},\n    \"solved\": {},\n    \"total_spurious_traps\": {},\n    \"max_flips_over_b\": {:.6},\n    \"ols_slope_probes\": {:.6},\n    \"ols_slope_flips\": {:.6}\n  }},\n",
        p2_sum.total,
        p2_sum.solved,
        p2_sum.total_spurious_traps,
        p2_sum.max_flips_over_b,
        p2_sum.ols_slope_probes,
        p2_sum.ols_slope_flips
    ));
    json.push_str("  \"panel2_rows\": [\n");
    for (idx, r) in p2_rows.iter().enumerate() {
        let comma = if idx + 1 < p2_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"bits\": {}, \"target\": {}, \"recovered\": {}, \"exact_match\": {}, \"bit_flips\": {}, \"bit_probes\": {}, \"spurious_traps\": {}, \"monotone_descent\": {}}}{}\n",
            r.bits, r.target, r.recovered, r.exact_match, r.bit_flips, r.bit_probes, r.spurious_traps, r.monotone_descent, comma
        ));
    }
    json.push_str("  ],\n");

    // Panel 3A summary & rows
    json.push_str(&format!(
        "  \"panel3a_summary\": {{\n    \"total_curves\": {},\n    \"mean_frac_1d\": {:.6},\n    \"ols_1d_slope\": {:.6},\n    \"ols_1d_r2\": {:.6},\n    \"mean_ham_scaled_beff\": {:.6},\n    \"mean_ham_scaled_b\": {:.6},\n    \"mean_ham_ratio_to_wn\": {:.6},\n    \"mean_abs_rho_1\": {:.6},\n    \"mean_abs_rho_ham1\": {:.6},\n    \"mean_abs_z_1d\": {:.4},\n    \"mean_abs_z_ham\": {:.4},\n    \"mean_abs_z_rho1\": {:.4},\n    \"mean_abs_z_rhoham1\": {:.4},\n    \"convex_max_local_min_1d\": {},\n    \"convex_min_rho_1\": {:.6}\n  }},\n",
        p3a_sum.total_curves,
        p3a_sum.mean_frac_1d,
        p3a_sum.ols_1d_slope,
        p3a_sum.ols_1d_r2,
        p3a_sum.mean_ham_scaled_beff,
        p3a_sum.mean_ham_scaled_b,
        p3a_sum.mean_ham_ratio_to_wn,
        p3a_sum.mean_abs_rho_1,
        p3a_sum.mean_abs_rho_ham1,
        p3a_sum.mean_abs_z_1d,
        p3a_sum.mean_abs_z_ham,
        p3a_sum.mean_abs_z_rho1,
        p3a_sum.mean_abs_z_rhoham1,
        p3a_sum.convex_max_local_min_1d,
        p3a_sum.convex_min_rho_1
    ));
    json.push_str("  \"panel3a_rows\": [\n");
    for (idx, r) in p3a_rows.iter().enumerate() {
        let comma = if idx + 1 < p3a_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"p\": {}, \"n\": {}, \"bits\": {}, \"b_eff\": {:.4}, \"a\": {}, \"b\": {}, \"k_true\": {}, \"local_min_1d\": {}, \"frac_1d\": {:.6}, \"null_frac_1d_mean\": {:.6}, \"z_1d_vs_null\": {:.4}, \"local_min_ham\": {}, \"ham_expected_wn\": {:.4}, \"ham_scaled_beff\": {:.6}, \"ham_scaled_b\": {:.6}, \"ham_ratio_to_wn\": {:.6}, \"null_ham_ratio_mean\": {:.6}, \"z_ham_vs_null\": {:.4}, \"rho_1\": {:.6}, \"null_rho_1_std\": {:.6}, \"z_rho_1\": {:.4}, \"rho_ham1\": {:.6}, \"null_rho_ham1_std\": {:.6}, \"z_rho_ham1\": {:.4}, \"convex_local_min_1d\": {}, \"convex_rho_1\": {:.6}}}{}\n",
            r.p, r.n, r.bits, r.b_eff, r.a, r.b, r.k_true, r.local_min_1d, r.frac_1d, r.null_frac_1d_mean, r.z_1d_vs_null, r.local_min_ham, r.ham_expected_wn, r.ham_scaled_beff, r.ham_scaled_b, r.ham_ratio_to_wn, r.null_ham_ratio_mean, r.z_ham_vs_null, r.rho_1, r.null_rho_1_std, r.z_rho_1, r.rho_ham1, r.null_rho_ham1_std, r.z_rho_ham1, r.convex_local_min_1d, r.convex_rho_1, comma
        ));
    }
    json.push_str("  ],\n");

    // Panel 3B + 4 summary & rows
    json.push_str(&format!(
        "  \"panel3b_4_summary\": {{\n    \"total_curves\": {},\n    \"total_targets\": {},\n    \"total_probes\": {},\n    \"rho_targets_solved\": {},\n    \"rho_curves_solved\": {},\n    \"rho_ols_slope\": {:.6},\n    \"rho_ols_r2\": {:.6},\n    \"hc1d_curves_solved\": {},\n    \"hc1d_targets_solved\": {},\n    \"ham_curves_solved\": {},\n    \"ham_targets_solved\": {},\n    \"sa_curves_solved\": {},\n    \"sa_targets_solved\": {},\n    \"bisect_curves_solved\": {},\n    \"ista_curves_solved\": {},\n    \"bin_cd_curves_solved\": {},\n    \"mean_grad_1d_auc\": {:.6},\n    \"mean_grad_1d_mi_bc\": {:.6},\n    \"mean_grad_ham_auc\": {:.6},\n    \"mean_grad_ham_mi_bc\": {:.6},\n    \"max_abs_z_leakage\": {:.4}\n  }},\n",
        p3b_sum.total_curves,
        p3b_sum.total_targets,
        p3b_sum.total_probes,
        p3b_sum.rho_targets_solved,
        p3b_sum.rho_curves_solved,
        p3b_sum.rho_ols_slope,
        p3b_sum.rho_ols_r2,
        p3b_sum.hc1d_curves_solved,
        p3b_sum.hc1d_targets_solved,
        p3b_sum.ham_curves_solved,
        p3b_sum.ham_targets_solved,
        p3b_sum.sa_curves_solved,
        p3b_sum.sa_targets_solved,
        p3b_sum.bisect_curves_solved,
        p3b_sum.ista_curves_solved,
        p3b_sum.bin_cd_curves_solved,
        p3b_sum.mean_grad_1d_auc,
        p3b_sum.mean_grad_1d_mi_bc,
        p3b_sum.mean_grad_ham_auc,
        p3b_sum.mean_grad_ham_mi_bc,
        p3b_sum.max_abs_z_leakage
    ));
    json.push_str("  \"panel3b_4_rows\": [\n");
    for (idx, r) in p3b_rows.iter().enumerate() {
        let comma = if idx + 1 < p3b_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"curve_idx\": {}, \"bits\": {}, \"p\": {}, \"n\": {}, \"a\": {}, \"b\": {}, \"rho_targets_solved\": {}, \"rho_mean_ops\": {:.2}, \"hc1d_targets_solved\": {}, \"hc1d_curve_solved\": {}, \"hc1d_mean_traps_hit\": {:.2}, \"ham_targets_solved\": {}, \"ham_curve_solved\": {}, \"ham_mean_traps_hit\": {:.2}, \"sa_targets_solved\": {}, \"sa_curve_solved\": {}, \"bisect_targets_solved\": {}, \"bisect_curve_solved\": {}, \"ista_targets_solved\": {}, \"ista_curve_solved\": {}, \"bin_cd_targets_solved\": {}, \"bin_cd_curve_solved\": {}, \"grad_1d_auc\": {:.6}, \"grad_1d_z\": {:.4}, \"grad_1d_mi_bc\": {:.6}, \"grad_ham_auc\": {:.6}, \"grad_ham_z\": {:.4}, \"grad_ham_mi_bc\": {:.6}, \"dist_pearson_r\": {:.6}, \"dist_pearson_z\": {:.4}}}{}\n",
            r.curve_idx, r.bits, r.p, r.n, r.a, r.b, r.rho_targets_solved, r.rho_mean_ops, r.hc1d_targets_solved, r.hc1d_curve_solved, r.hc1d_mean_traps_hit, r.ham_targets_solved, r.ham_curve_solved, r.ham_mean_traps_hit, r.sa_targets_solved, r.sa_curve_solved, r.bisect_targets_solved, r.bisect_curve_solved, r.ista_targets_solved, r.ista_curve_solved, r.bin_cd_targets_solved, r.bin_cd_curve_solved, r.grad_1d_auc, r.grad_1d_z, r.grad_1d_mi_bc, r.grad_ham_auc, r.grad_ham_z, r.grad_ham_mi_bc, r.dist_pearson_r, r.dist_pearson_z, comma
        ));
    }
    json.push_str("  ]\n}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("failed creating output dir");
        }
    }
    fs::write(&out_path, json).unwrap_or_else(|e| panic!("failed writing {out_path}: {e}"));

    println!(
        "Wave 105D complete in {:.3}s | P1A {}/{} (OLS {:.4}) | P1B {}/{} | P2 {}/{} (traps={}) | P3A 1D={:.4} (OLS {:.4}, R2={:.4}) Ham*beff={:.4} |rho1|={:.4} | P3B/4 rho={}/{} (OLS {:.4}) cold_solves=(hc1d:{}, ham:{}, sa:{}, bisect:{}, ista:{}, bincd:{}) AUC_1d={:.4} AUC_ham={:.4} max|Z|={:.2}",
        wall_s,
        p1a_sum.solved, p1a_sum.total, p1a_sum.ols_slope,
        p1b_sum.solved, p1b_sum.total,
        p2_sum.solved, p2_sum.total, p2_sum.total_spurious_traps,
        p3a_sum.mean_frac_1d, p3a_sum.ols_1d_slope, p3a_sum.ols_1d_r2,
        p3a_sum.mean_ham_scaled_beff, p3a_sum.mean_abs_rho_1,
        p3b_sum.rho_targets_solved, p3b_sum.total_targets, p3b_sum.rho_ols_slope,
        p3b_sum.hc1d_curves_solved, p3b_sum.ham_curves_solved, p3b_sum.sa_curves_solved,
        p3b_sum.bisect_curves_solved, p3b_sum.ista_curves_solved, p3b_sum.bin_cd_curves_solved,
        p3b_sum.mean_grad_1d_auc, p3b_sum.mean_grad_ham_auc, p3b_sum.max_abs_z_leakage
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ec::{find_prime_order_curve_for_prime, pollard_rho_negation_w16, Point};
    use crate::prng::SplitMix64;

    #[test]
    fn test_ec_group_law_and_rho() {
        let mut rng = SplitMix64::new(42);
        let c = find_prime_order_curve_for_prime(1009, &mut rng);
        assert!(c.is_on_curve(c.g));
        assert_eq!(c.mul(c.n, c.g), Point::Inf);
        let k = 317 % c.n;
        let q = c.mul(k, c.g);
        let res = pollard_rho_negation_w16(&c, q, 16, &mut rng);
        assert!(res.verified);
        assert_eq!(c.mul(res.recovered_k, c.g), q);
    }

    #[test]
    fn test_manifest_and_positive_controls() {
        let src = include_str!("../../SEEDS.json");
        let manifest = SeedsManifest::parse(src).expect("SEEDS.json parse failed");
        let (_, s1a) = run_panel1a(&manifest);
        assert_eq!(s1a.solved, 24);
        assert_eq!(s1a.max_local_min_count, 1);
        assert!(s1a.min_lag1_autocorr > 0.99);
        assert!(s1a.ols_slope < 0.20);

        let (_, s1b) = run_panel1b(&manifest);
        assert_eq!(s1b.solved, 24);

        let (_, s2) = run_panel2(&manifest);
        assert_eq!(s2.solved, 24);
        assert_eq!(s2.total_spurious_traps, 0);
        assert!(s2.max_flips_over_b <= 1.0);
    }

    #[test]
    fn test_panel3a_local_minima_proliferation() {
        let src = include_str!("../../SEEDS.json");
        let manifest = SeedsManifest::parse(src).expect("SEEDS.json parse failed");
        let (_, s3a) = run_panel3a(&manifest);
        assert_eq!(s3a.total_curves, 16);
        assert!(s3a.mean_frac_1d > 0.28 && s3a.mean_frac_1d < 0.38);
        assert!(s3a.ols_1d_r2 > 0.98);
        assert_eq!(s3a.convex_max_local_min_1d, 1);
        assert!(s3a.convex_min_rho_1 > 0.99);
    }
}
