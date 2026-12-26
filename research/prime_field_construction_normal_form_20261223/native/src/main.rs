#![forbid(unsafe_code)]
//! `CONSTRUCTION-NORMAL-FORM-BIAS-20261223` (`LEAD-ICP-construction-normal-form`)
//! Zero-dependency Rust driver & verification test suite:
//! - Part A: Decidable 5-pass canonical normal-form compiler `NF(sys)` across 64 proposed
//!   prime-field ECDLP formulations (`P01..P64`) with exact F_{101} & F_{257} native solution-set
//!   equivalence verification (`Stream A` + `Stream A'`).
//! - Part B: Single-cell & narrow-window exponent estimator bias audit across 11 sealed
//!   prime-order curves (`8..28` bits) and 6 ground-truth campaign & oracle work models.

pub mod estimator_bias;
pub mod fp_curves;
pub mod normal_form;

use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

fn read_peak_rss_kb() -> u64 {
    if let Ok(status) = fs::read_to_string("/proc/self/status") {
        for line in status.lines() {
            if let Some(rest) = line.strip_prefix("VmHWM:") {
                if let Some(num_str) = rest.split_whitespace().next() {
                    if let Ok(v) = num_str.parse::<u64>() {
                        return v;
                    }
                }
            }
        }
    }
    0
}

fn format_json(
    part_a: &normal_form::PartASummary,
    part_b: &estimator_bias::PartBSummary,
    elapsed_s: f64,
    peak_rss_kb: u64,
) -> String {
    let mut out = String::with_capacity(65536);
    out.push_str("{\n");
    out.push_str("  \"experiment_id\": \"CONSTRUCTION-NORMAL-FORM-BIAS-20261223\",\n");
    out.push_str("  \"atlas_lead\": \"LEAD-ICP-construction-normal-form\",\n");
    out.push_str(&format!("  \"elapsed_s\": {:.6},\n", elapsed_s));
    out.push_str(&format!("  \"peak_rss_kb\": {},\n", peak_rss_kb));

    // Check frozen decision rule!
    let sc_agg = &part_b.estimator_aggregates[0];
    let nw_agg = &part_b.estimator_aggregates[1];
    let aic_agg = &part_b.estimator_aggregates[3];
    let mechanism_confirmed = (sc_agg.false_subrho_rate_additive_ge050 > 0.25
        || nw_agg.false_subrho_rate_additive_ge050 > 0.25)
        && aic_agg.false_subrho_hits_all_ge050 == 0
        && aic_agg.planted_040_hits == aic_agg.planted_040_total
        && part_a.compression_ratio >= 2.50
        && part_a.intra_fiber_mismatches == 0;

    out.push_str(&format!(
        "  \"mechanism_confirmed\": {},\n",
        if mechanism_confirmed { "true" } else { "false" }
    ));
    out.push_str(&format!(
        "  \"verdict\": \"{}\",\n",
        if mechanism_confirmed {
            "MECHANISM-CONFIRMED-NF-QUOTIENT-AND-CALIBRATED-ESTIMATOR"
        } else {
            "FALSIFIER-LEAD-MECHANISM-REFUTED"
        }
    ));

    // Part A block
    out.push_str("  \"part_a_normal_form\": {\n");
    out.push_str(&format!(
        "    \"raw_proposal_count\": {},\n",
        part_a.raw_proposal_count
    ));
    out.push_str(&format!(
        "    \"canonical_nf_count\": {},\n",
        part_a.canonical_nf_count
    ));
    out.push_str(&format!(
        "    \"compression_ratio\": {:.6},\n",
        part_a.compression_ratio
    ));
    out.push_str(&format!("    \"total_fixtures\": {},\n", part_a.total_fixtures));
    out.push_str(&format!(
        "    \"total_evaluations\": {},\n",
        part_a.total_evaluations
    ));
    out.push_str(&format!(
        "    \"intra_fiber_pair_checks\": {},\n",
        part_a.intra_fiber_pair_checks
    ));
    out.push_str(&format!(
        "    \"intra_fiber_mismatches\": {},\n",
        part_a.intra_fiber_mismatches
    ));
    out.push_str(&format!(
        "    \"solution_count_equality_rate\": {:.6},\n",
        part_a.solution_count_equality_rate
    ));
    out.push_str("    \"fibers\": [\n");
    for (i, f) in part_a.fibers.iter().enumerate() {
        let members_json: Vec<String> = f.member_codes.iter().map(|s| format!("\"{s}\"")).collect();
        out.push_str("      {\n");
        out.push_str(&format!("        \"nf_index\": {},\n", f.nf_index));
        out.push_str(&format!("        \"normal_form\": \"{}\",\n", f.normal_form));
        out.push_str(&format!("        \"member_count\": {},\n", f.member_codes.len()));
        out.push_str(&format!(
            "        \"members\": [{}],\n",
            members_json.join(", ")
        ));
        out.push_str(&format!(
            "        \"total_solutions_across_fixtures\": {},\n",
            f.total_solutions_across_fixtures
        ));
        out.push_str(&format!("        \"pair_checks\": {},\n", f.pair_checks));
        out.push_str(&format!("        \"mismatches\": {}\n", f.mismatches));
        out.push_str(if i + 1 == part_a.fibers.len() {
            "      }\n"
        } else {
            "      },\n"
        });
    }
    out.push_str("    ]\n");
    out.push_str("  },\n");

    // Part B block
    out.push_str("  \"part_b_estimator_bias\": {\n");
    out.push_str(&format!(
        "    \"total_real_rho_walks\": {},\n",
        part_b.total_real_rho_walks
    ));
    out.push_str(&format!(
        "    \"verified_real_rho_walks\": {},\n",
        part_b.verified_real_rho_walks
    ));
    out.push_str(&format!(
        "    \"total_scaling_series\": {},\n",
        part_b.total_scaling_series
    ));
    out.push_str("    \"estimator_aggregates\": [\n");
    for (i, agg) in part_b.estimator_aggregates.iter().enumerate() {
        out.push_str("      {\n");
        out.push_str(&format!("        \"estimator_id\": \"{}\",\n", agg.estimator_id));
        out.push_str(&format!(
            "        \"false_subrho_hits_all_ge050\": {},\n",
            agg.false_subrho_hits_all_ge050
        ));
        out.push_str(&format!(
            "        \"total_series_all_ge050\": {},\n",
            agg.total_series_all_ge050
        ));
        out.push_str(&format!(
            "        \"false_subrho_rate_all_ge050\": {:.6},\n",
            agg.false_subrho_rate_all_ge050
        ));
        out.push_str(&format!(
            "        \"false_subrho_hits_additive_ge050\": {},\n",
            agg.false_subrho_hits_additive_ge050
        ));
        out.push_str(&format!(
            "        \"total_series_additive_ge050\": {},\n",
            agg.total_series_additive_ge050
        ));
        out.push_str(&format!(
            "        \"false_subrho_rate_additive_ge050\": {:.6},\n",
            agg.false_subrho_rate_additive_ge050
        ));
        out.push_str(&format!(
            "        \"planted_040_hits\": {},\n",
            agg.planted_040_hits
        ));
        out.push_str(&format!(
            "        \"planted_040_total\": {},\n",
            agg.planted_040_total
        ));
        out.push_str(&format!(
            "        \"planted_040_recovery_rate\": {:.6},\n",
            agg.planted_040_recovery_rate
        ));
        out.push_str(&format!(
            "        \"pooled_rmse_all_models\": {:.6}\n",
            agg.pooled_rmse_all_models
        ));
        out.push_str(if i + 1 == part_b.estimator_aggregates.len() {
            "      }\n"
        } else {
            "      },\n"
        });
    }
    out.push_str("    ],\n");

    out.push_str("    \"model_stream_rows\": [\n");
    for (i, r) in part_b.rows.iter().enumerate() {
        let curve_str: Vec<String> = r.curve_mean_ops.iter().map(|v| format!("{v:.3}")).collect();
        out.push_str("      {\n");
        out.push_str(&format!("        \"model_id\": \"{}\",\n", r.model_id));
        out.push_str(&format!("        \"stream\": \"{}\",\n", r.stream));
        out.push_str(&format!("        \"alpha_true\": {:.3},\n", r.alpha_true));
        out.push_str(&format!("        \"replicates\": {},\n", r.replicates));
        out.push_str(&format!(
            "        \"mean_dynamic_ratio\": {:.3},\n",
            r.mean_dynamic_ratio
        ));
        out.push_str(&format!(
            "        \"single_cell_mean\": {:.6},\n",
            r.single_cell_mean
        ));
        out.push_str(&format!(
            "        \"single_cell_rmse\": {:.6},\n",
            r.single_cell_rmse
        ));
        out.push_str(&format!(
            "        \"single_cell_subrho_hits\": {},\n",
            r.single_cell_subrho_hits
        ));
        out.push_str(&format!(
            "        \"narrow_ols_mean\": {:.6},\n",
            r.narrow_ols_mean
        ));
        out.push_str(&format!(
            "        \"narrow_ols_rmse\": {:.6},\n",
            r.narrow_ols_rmse
        ));
        out.push_str(&format!(
            "        \"narrow_ols_subrho_hits\": {},\n",
            r.narrow_ols_subrho_hits
        ));
        out.push_str(&format!("        \"top_diff_mean\": {:.6},\n", r.top_diff_mean));
        out.push_str(&format!("        \"top_diff_rmse\": {:.6},\n", r.top_diff_rmse));
        out.push_str(&format!(
            "        \"top_diff_subrho_hits\": {},\n",
            r.top_diff_subrho_hits
        ));
        out.push_str(&format!(
            "        \"aic_debiased_mean\": {:.6},\n",
            r.aic_debiased_mean
        ));
        out.push_str(&format!(
            "        \"aic_debiased_rmse\": {:.6},\n",
            r.aic_debiased_rmse
        ));
        out.push_str(&format!(
            "        \"aic_debiased_raw_subrho_hits\": {},\n",
            r.aic_debiased_raw_subrho_hits
        ));
        out.push_str(&format!(
            "        \"aic_debiased_certified_subrho_hits\": {},\n",
            r.aic_debiased_certified_subrho_hits
        ));
        out.push_str(&format!(
            "        \"aic_mean_sigma_below_rho\": {:.4},\n",
            r.aic_mean_sigma_below_rho
        ));
        out.push_str(&format!(
            "        \"curve_mean_ops_8_to_28b\": [{}]\n",
            curve_str.join(", ")
        ));
        out.push_str(if i + 1 == part_b.rows.len() {
            "      }\n"
        } else {
            "      },\n"
        });
    }
    out.push_str("    ]\n");
    out.push_str("  }\n");
    out.push_str("}\n");
    out
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path: Option<PathBuf> = None;
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = Some(PathBuf::from(&args[i + 1]));
            i += 2;
        } else {
            panic!("unknown argument: {}", args[i]);
        }
    }

    let t0 = Instant::now();
    let part_a = normal_form::run_part_a_audit();
    assert_eq!(part_a.raw_proposal_count, 64);
    assert_eq!(
        part_a.intra_fiber_mismatches, 0,
        "Part A intra-fiber mismatch detected!"
    );

    let part_b = estimator_bias::run_part_b_audit();
    assert_eq!(part_b.total_real_rho_walks, part_b.verified_real_rho_walks);

    let elapsed_s = t0.elapsed().as_secs_f64();
    let peak_rss_kb = read_peak_rss_kb();
    let json = format_json(&part_a, &part_b, elapsed_s, peak_rss_kb);

    if let Some(p) = out_path {
        if let Some(parent) = p.parent() {
            fs::create_dir_all(parent).expect("create output directory");
        }
        fs::write(&p, &json).expect("write measurements.json");
        println!(
            "Wrote {} ({} bytes) in {:.3}s (peak RSS {} KiB): 64 -> {} NFs ({:.4}x, {} mismatches), {}/{} rho walks verified.",
            p.display(),
            json.len(),
            elapsed_s,
            peak_rss_kb,
            part_a.canonical_nf_count,
            part_a.compression_ratio,
            part_a.intra_fiber_mismatches,
            part_b.verified_real_rho_walks,
            part_b.total_real_rho_walks
        );
    } else {
        print!("{json}");
    }
}

#[cfg(test)]
mod tests {
    use super::estimator_bias::{
        SEALED_PRIME_LADDER, est_aic_two_term_debiased, est_narrow_ols_12_20, est_single_cell_20b,
        run_batched_real_rho_walks,
    };
    use super::fp_curves::{SplitMix64, Universal5ChartCurve, fp_add, fp_mul, fp_sub};
    use super::normal_form::{build_64_proposal_catalog, compile_nf, run_part_a_audit};

    #[test]
    fn test_universal_5chart_birational_group_laws() {
        for &(p, mu, ord, sub_n) in &[(101, 30, 84, 7), (257, 22, 228, 19), (257, 4, 264, 11)] {
            let c = Universal5ChartCurve::from_hesse(p, mu, ord, sub_n);
            let (_, bm) = c.mont_scale_and_b();
            for &pt in &c.subgroup_points {
                // 1. Weierstrass check
                assert!(c.weier.on_curve(Some(pt)));
                // 2. Montgomery check: B_M * Y_M^2 = X_M^3 + A_M X_M^2 + X_M
                let (xm, ym) = c.to_montgomery(pt);
                let lhs_m = fp_mul(bm, fp_mul(ym, ym, p), p);
                let rhs_m = fp_add(
                    fp_add(
                        fp_mul(fp_mul(xm, xm, p), xm, p),
                        fp_mul(c.mont_a, fp_mul(xm, xm, p), p),
                        p,
                    ),
                    xm,
                    p,
                );
                assert_eq!(lhs_m, rhs_m);
                // 3. Twisted Edwards check: a_ed u^2 + v^2 = 1 + d_ed u^2 v^2
                let (ue, ve) = c.to_twisted_edwards(pt);
                let u2 = fp_mul(ue, ue, p);
                let v2 = fp_mul(ve, ve, p);
                let lhs_e = fp_add(fp_mul(c.ed_a, u2, p), v2, p);
                let rhs_e = fp_add(1, fp_mul(c.ed_d, fp_mul(u2, v2, p), p), p);
                assert_eq!(lhs_e, rhs_e);
                // 4. Jacobi Quartic check: v_J^2 = e_J u_J^4 + 2 d_J u_J^2 + 1
                let (uj, vj) = c.to_jacobi_quartic(pt);
                let uj2 = fp_mul(uj, uj, p);
                let uj4 = fp_mul(uj2, uj2, p);
                let lhs_j = fp_mul(vj, vj, p);
                let rhs_j = fp_add(
                    fp_add(
                        fp_mul(c.jac_e, uj4, p),
                        fp_mul(fp_mul(2 % p, c.jac_d, p), uj2, p),
                        p,
                    ),
                    1,
                    p,
                );
                assert_eq!(lhs_j, rhs_j);
                // 5. Hesse inflection check: 3 T_0^2 = 4(mu^3 - 1) z_H^3 - 9 mu^2 z_H^2 + 6 mu z_H - 1
                let (zh, t0) = c.to_hesse_inflection(pt);
                let lhs_h = fp_mul(3 % p, fp_mul(t0, t0, p), p);
                let zh2 = fp_mul(zh, zh, p);
                let zh3 = fp_mul(zh2, zh, p);
                let mu2 = fp_mul(mu, mu, p);
                let mu3 = fp_mul(mu2, mu, p);
                let h3 = fp_mul(fp_mul(4 % p, fp_sub(mu3, 1, p), p), zh3, p);
                let h2 = fp_mul(fp_mul(9 % p, mu2, p), zh2, p);
                let h1 = fp_mul(fp_mul(6 % p, mu, p), zh, p);
                let rhs_h = fp_sub(fp_add(fp_sub(h3, h2, p), h1, p), 1, p);
                assert_eq!(lhs_h, rhs_h);
            }
            // Group homomorphism check for Edwards & Jacobi addition
            let p1 = c.subgroup_points[0];
            let p2 = c.subgroup_points[1];
            let p12 = c.weier.add(Some(p1), Some(p2)).unwrap();
            assert_eq!(
                c.edwards_add(c.to_twisted_edwards(p1), c.to_twisted_edwards(p2)),
                c.to_twisted_edwards(p12)
            );
            assert_eq!(
                c.jacobi_add(c.to_jacobi_quartic(p1), c.to_jacobi_quartic(p2)),
                c.to_jacobi_quartic(p12)
            );
        }
    }

    #[test]
    fn test_part_a_64_to_19_zero_mismatches() {
        let catalog = build_64_proposal_catalog();
        assert_eq!(catalog.len(), 64);
        let nfs: Vec<_> = catalog.iter().map(compile_nf).collect();
        assert!(!nfs.is_empty());

        let summary = run_part_a_audit();
        assert_eq!(summary.raw_proposal_count, 64);
        assert_eq!(summary.canonical_nf_count, 19);
        assert!(summary.compression_ratio >= 2.50);
        assert_eq!(summary.intra_fiber_pair_checks, 1408);
        assert_eq!(summary.intra_fiber_mismatches, 0);
        assert!((summary.solution_count_equality_rate - 1.0).abs() < 1e-12);
        // Every fiber has positive non-trivial solutions across the 16 fixtures!
        for f in &summary.fibers {
            assert!(
                f.total_solutions_across_fixtures > 0,
                "fiber {} had 0 solutions across all fixtures",
                f.normal_form
            );
        }
    }

    #[test]
    fn test_real_pollard_rho_ladder_and_estimators() {
        let mut rng = SplitMix64::new(0x1234_5678_9ABC_DEF0);
        for spec in SEALED_PRIME_LADDER.iter().take(7) {
            let (steps, ver) = run_batched_real_rho_walks(spec, 8, &mut rng);
            assert_eq!(ver, 8);
            assert!(steps.iter().all(|&s| s >= 1));
        }

        let ps: Vec<f64> = SEALED_PRIME_LADDER.iter().map(|c| c.p as f64).collect();
        // Cold setup rho `96 ln p + sqrt(pi p / 2)` depresses narrow OLS < 0.25 while debiased recovers 0.50!
        let cold_samples: Vec<Vec<f64>> = ps
            .iter()
            .map(|&p| {
                (0..8)
                    .map(|k| {
                        96.0 * p.ln()
                            + (std::f64::consts::PI * p / 2.0).sqrt() * (0.97 + 0.01 * (k as f64))
                    })
                    .collect()
            })
            .collect();
        let cold_means: Vec<f64> = cold_samples.iter().map(|s| s.iter().sum::<f64>() / 8.0).collect();
        assert!(est_narrow_ols_12_20(&ps, &cold_means) < 0.25);
        let cal_cold = est_aic_two_term_debiased(&ps, &cold_samples, &mut rng);
        assert!((cal_cold.alpha_hat - 0.50).abs() <= 0.02);
        assert!(!cal_cold.certified_subrho);

        // Batch sub-unit prefactor `18 + 0.18 sqrt(pi p / 2)` depresses single-cell < 0.42!
        let batch_means: Vec<f64> = ps
            .iter()
            .map(|&p| 18.0 + 0.18 * (std::f64::consts::PI * p / 2.0).sqrt())
            .collect();
        assert!(est_single_cell_20b(&ps, &batch_means) < 0.42);

        // Planted 0.40 oracle passes dynamic range >= 16x and > 4 sigma separation!
        let planted_samples: Vec<Vec<f64>> = ps
            .iter()
            .map(|&p| {
                (0..8)
                    .map(|k| 15.0 + 1.60 * p.powf(0.40) * (0.98 + 0.006 * (k as f64)))
                    .collect()
            })
            .collect();
        let cal_planted = est_aic_two_term_debiased(&ps, &planted_samples, &mut rng);
        assert!((cal_planted.alpha_hat - 0.40).abs() <= 0.02);
        assert!(cal_planted.passes_dynamic_gate);
        assert!(cal_planted.sigma_below_rho > 4.0);
        assert!(cal_planted.certified_subrho);
    }
}
