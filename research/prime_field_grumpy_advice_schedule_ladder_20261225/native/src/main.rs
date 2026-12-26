#![forbid(unsafe_code)]

mod advice;
mod ec;
mod grumpy;

use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

fn fmt_f64(v: f64) -> String {
    if v.is_finite() {
        format!("{v:.6}")
    } else {
        "null".to_string()
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path = PathBuf::from("results/measurements.json");
    let mut i = 1usize;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = PathBuf::from(&args[i + 1]);
            i += 2;
        } else {
            i += 1;
        }
    }

    let t0 = Instant::now();

    // Panel 1: EXP-GRUMPY-eb8675 Certified Exhaustive Grumpy-Giants Ladder (2^10..2^20, Plain & Negation)
    let p1_t0 = Instant::now();
    let p1 = grumpy::run_panel1(2026122531);
    let p1_elapsed_s = p1_t0.elapsed().as_secs_f64();

    // Panel 2: Independent E(F_p) Replication of EV-ECDLP-f6b3f5 (T_sel in {0.65T, 0.75T}, 20b..24b)
    let p2_t0 = Instant::now();
    let p2 = advice::run_panel2(
        2026122541,
        2026122542,
        2026122543,
        2026122544,
        2026122545,
        2026122546,
    );
    let p2_elapsed_s = p2_t0.elapsed().as_secs_f64();

    let elapsed_s = t0.elapsed().as_secs_f64();

    // Pre-registered falsifier evaluation (FALSIFIER-SUBSQRT-OR-TMD-BREACH)
    let panel1_falsifier = p1.min_ols_exponent < 0.48
        || p1.m1_max_discrepancy != 0
        || !p1.null_b.instruments_disagree
        || !p1.pos_bsgs_all_pass
        || !p1.pos_classical_all_pass;
    let panel2_falsifier = p2.min_tmd_product_active < 0.10
        || p2.min_tmd_product_peak < 0.10
        || p2.min_null_vs_standard_ops30 < 2.0
        || p2.total_verified != p2.total_solves;
    let falsifier_triggered = panel1_falsifier || panel2_falsifier;

    // Serialize structured JSON (zero external crates)
    let mut j = String::with_capacity(64 * 1024);
    j.push_str("{\n");
    j.push_str("  \"experiment\": \"GRUMPY-ADVICE-SCHEDULE-LADDER-20261225\",\n");
    j.push_str("  \"atlas_leads\": [\"LEAD-RHO-grumpy-store-all-schedules\", \"LEAD-RHO-advice-table-variants\"],\n");
    j.push_str("  \"experiment_refs\": [\"EXP-GRUMPY-eb8675\", \"EV-ECDLP-f6b3f5\"],\n");
    j.push_str(&format!("  \"elapsed_s\": {},\n", fmt_f64(elapsed_s)));
    j.push_str(&format!("  \"panel1_elapsed_s\": {},\n", fmt_f64(p1_elapsed_s)));
    j.push_str(&format!("  \"panel2_elapsed_s\": {},\n", fmt_f64(p2_elapsed_s)));
    j.push_str(&format!("  \"falsifier_triggered\": {},\n", falsifier_triggered));
    j.push_str(&format!("  \"panel1_falsifier\": {},\n", panel1_falsifier));
    j.push_str(&format!("  \"panel2_falsifier\": {},\n", panel2_falsifier));

    // Top-level summary metrics (referenced by experiment.yaml and verify.py)
    j.push_str(&format!("  \"panel1_m1_max_discrepancy\": {},\n", p1.m1_max_discrepancy));
    j.push_str(&format!("  \"panel1_best_plain_c_20b\": {},\n", fmt_f64(p1.best_plain_c_20b)));
    j.push_str(&format!("  \"panel1_best_neg_c_20b\": {},\n", fmt_f64(p1.best_neg_c_20b)));
    j.push_str(&format!("  \"panel1_min_ols_exponent\": {},\n", fmt_f64(p1.min_ols_exponent)));
    j.push_str(&format!("  \"panel1_max_ols_exponent\": {},\n", fmt_f64(p1.max_ols_exponent)));
    j.push_str(&format!("  \"panel1_pos_bsgs_all_pass\": {},\n", p1.pos_bsgs_all_pass));
    j.push_str(&format!("  \"panel1_pos_bsgs_max_err_scaled\": {},\n", fmt_f64(p1.pos_bsgs_max_err_scaled)));
    j.push_str(&format!("  \"panel1_pos_classical_all_pass\": {},\n", p1.pos_classical_all_pass));
    j.push_str(&format!("  \"panel1_pos_classical_max_err_scaled\": {},\n", fmt_f64(p1.pos_classical_max_err_scaled)));
    j.push_str(&format!("  \"panel1_bl_pin_all_pass\": {},\n", p1.bl_pin_all_pass));
    j.push_str(&format!("  \"panel1_bl_pin_min_cov15\": {},\n", fmt_f64(p1.bl_pin_min_cov15)));
    j.push_str(&format!("  \"panel1_total_mc_targets\": {},\n", p1.total_mc_targets));
    j.push_str(&format!("  \"panel1_total_mc_verified\": {},\n", p1.total_mc_verified));
    j.push_str(&format!("  \"panel1_pooled_mc_z\": {},\n", fmt_f64(p1.pooled_mc_z)));

    j.push_str(&format!("  \"panel2_total_solves\": {},\n", p2.total_solves));
    j.push_str(&format!("  \"panel2_total_verified\": {},\n", p2.total_verified));
    j.push_str(&format!("  \"panel2_exact_recovery_rate\": {},\n", fmt_f64(p2.exact_recovery_rate)));
    j.push_str(&format!("  \"panel2_max_working_pool_ratio\": {},\n", fmt_f64(p2.max_working_pool_ratio)));
    j.push_str(&format!("  \"panel2_min_tmd_product\": {},\n", fmt_f64(p2.min_tmd_product_active)));
    j.push_str(&format!("  \"panel2_min_tmd_product_peak\": {},\n", fmt_f64(p2.min_tmd_product_peak)));
    j.push_str(&format!("  \"panel2_min_null_vs_standard_ops30\": {},\n", fmt_f64(p2.min_null_vs_standard_ops30)));
    j.push_str(&format!("  \"panel2_precomp_saving_065\": {},\n", fmt_f64(p2.precomp_saving_065)));
    j.push_str(&format!("  \"panel2_precomp_saving_075\": {},\n", fmt_f64(p2.precomp_saving_075)));
    j.push_str(&format!(
        "  \"panel2_r3_ratio_065_vs_100_ops30\": [{}, {}, {}],\n",
        fmt_f64(p2.r3_ratio_065_vs_100_ops30[0]),
        fmt_f64(p2.r3_ratio_065_vs_100_ops30[1]),
        fmt_f64(p2.r3_ratio_065_vs_100_ops30[2])
    ));
    j.push_str(&format!(
        "  \"panel2_r3_ratio_075_vs_100_ops30\": [{}, {}, {}],\n",
        fmt_f64(p2.r3_ratio_075_vs_100_ops30[0]),
        fmt_f64(p2.r3_ratio_075_vs_100_ops30[1]),
        fmt_f64(p2.r3_ratio_075_vs_100_ops30[2])
    ));

    // Panel 1 NULL-B composite control
    j.push_str("  \"panel1_null_b\": {\n");
    j.push_str(&format!("    \"composite_l\": {},\n", p1.null_b.composite_l));
    j.push_str(&format!("    \"naive_covered_steps_sum\": {},\n", p1.null_b.naive_covered_steps_sum));
    j.push_str(&format!("    \"unique_sim_solved\": {},\n", p1.null_b.unique_sim_solved));
    j.push_str(&format!("    \"unique_sim_total\": {},\n", p1.null_b.unique_sim_total));
    j.push_str(&format!("    \"ambiguous_targets\": {},\n", p1.null_b.ambiguous_targets));
    j.push_str(&format!("    \"total_ambiguous_collisions\": {},\n", p1.null_b.total_ambiguous_collisions));
    j.push_str(&format!("    \"instruments_disagree\": {}\n", p1.null_b.instruments_disagree));
    j.push_str("  },\n");

    // Panel 1 M1 exhaustive checks
    j.push_str("  \"panel1_m1_exhaustive\": [\n");
    for (idx, r) in p1.m1_exhaustive.iter().enumerate() {
        let comma = if idx + 1 < p1.m1_exhaustive.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"l\": {}, \"schedule\": \"{}\", \"arm\": \"{}\", \"covered_sum_num\": {}, \"sim_sum_num\": {}, \"abs_discrepancy\": {}, \"all_verified\": {}}}{}\n",
            r.l, r.schedule, r.arm, r.covered_sum_num, r.sim_sum_num, r.abs_discrepancy, r.all_verified, comma
        ));
    }
    j.push_str("  ],\n");

    // Panel 1 tracks scaling summary
    j.push_str("  \"panel1_tracks\": [\n");
    for (idx, r) in p1.tracks.iter().enumerate() {
        let comma = if idx + 1 < p1.tracks.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"schedule\": \"{}\", \"arm\": \"{}\", \"ols_exponent\": {}, \"c_at_2p10\": {}, \"c_at_2p20\": {}, \"mem_over_sqrt_at_2p20\": {}, \"max_abs_mc_z\": {}}}{}\n",
            r.schedule, r.arm, fmt_f64(r.ols_exponent), fmt_f64(r.c_at_2p10), fmt_f64(r.c_at_2p20), fmt_f64(r.mem_over_sqrt_at_2p20), fmt_f64(r.max_abs_mc_z), comma
        ));
    }
    j.push_str("  ],\n");

    // Panel 1 full 48-cell table
    j.push_str("  \"panel1_rows\": [\n");
    for (idx, r) in p1.rows.iter().enumerate() {
        let comma = if idx + 1 < p1.rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"rung\": \"{}\", \"l\": {}, \"schedule\": \"{}\", \"arm\": \"{}\", \"exact_sum_num\": {}, \"exact_mean_steps\": {}, \"exact_c\": {}, \"cov_at_1p5\": {}, \"horizon_steps\": {}, \"peak_memory\": {}, \"peak_mem_over_sqrt_l\": {}, \"full_coverage\": {}, \"mc_targets\": {}, \"mc_verified\": {}, \"mc_mean_steps\": {}, \"mc_c\": {}, \"mc_se_steps\": {}, \"mc_z_score\": {}}}{}\n",
            r.rung, r.l, r.schedule, r.arm, r.exact_sum_num, fmt_f64(r.exact_mean_steps), fmt_f64(r.exact_c),
            fmt_f64(r.cov_at_1p5), r.horizon_steps, r.peak_memory, fmt_f64(r.peak_mem_over_sqrt_l), r.full_coverage,
            r.mc_targets, r.mc_verified, fmt_f64(r.mc_mean_steps), fmt_f64(r.mc_c), fmt_f64(r.mc_se_steps), fmt_f64(r.mc_z_score), comma
        ));
    }
    j.push_str("  ],\n");

    // Panel 2 curves metadata
    j.push_str("  \"panel2_curves\": [\n");
    for (idx, &(bits, p, a, b, order)) in p2.curves.iter().enumerate() {
        let comma = if idx + 1 < p2.curves.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"order\": {}}}{}\n",
            bits, p, a, b, order, comma
        ));
    }
    j.push_str("  ],\n");

    // Panel 2 15-row table
    j.push_str("  \"panel2_rows\": [\n");
    for (idx, r) in p2.rows.iter().enumerate() {
        let comma = if idx + 1 < p2.rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"bits\": {}, \"arm\": \"{}\", \"s_base\": {}, \"s_active\": {}, \"s_peak\": {}, \"w_dp\": {}, \"targets\": {}, \"verified\": {}, \"mean_precomp_ops30\": {}, \"mean_precomp_steps\": {}, \"mean_online_ops30_all\": {}, \"mean_online_steps_all\": {}, \"mean_online_ops30_r3\": {}, \"mean_online_steps_r3\": {}, \"table_hit_rate_all\": {}, \"table_hit_rate_r3\": {}, \"eps4_all\": {}, \"eps4_r3\": {}, \"mean_cold_total_ops30\": {}, \"mean_amort256_total_ops30\": {}, \"tmd_prod_s_active_all\": {}, \"tmd_prod_s_active_r3\": {}, \"tmd_prod_s_peak_r3\": {}, \"wall_ms_total\": {}}}{}\n",
            r.bits, r.arm, r.s_base, r.s_active, r.s_peak, r.w_dp, r.targets, r.verified,
            fmt_f64(r.mean_precomp_ops30), fmt_f64(r.mean_precomp_steps),
            fmt_f64(r.mean_online_ops30_all), fmt_f64(r.mean_online_steps_all),
            fmt_f64(r.mean_online_ops30_r3), fmt_f64(r.mean_online_steps_r3),
            fmt_f64(r.table_hit_rate_all), fmt_f64(r.table_hit_rate_r3),
            fmt_f64(r.eps4_all), fmt_f64(r.eps4_r3),
            fmt_f64(r.mean_cold_total_ops30), fmt_f64(r.mean_amort256_total_ops30),
            fmt_f64(r.tmd_prod_s_active_all), fmt_f64(r.tmd_prod_s_active_r3),
            fmt_f64(r.tmd_prod_s_peak_r3), fmt_f64(r.wall_ms_total), comma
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

    eprintln!(
        "GRUMPY-ADVICE-SCHEDULE-LADDER-20261225 done in {:.3}s (P1={:.3}s, P2={:.3}s) | M1_disc={} | best_plain_20b={:.4} | best_neg_20b={:.4} | OLS=[{:.4},{:.4}] | P2={}/{} exact | min_TMD={:.4} | falsifier={}",
        elapsed_s,
        p1_elapsed_s,
        p2_elapsed_s,
        p1.m1_max_discrepancy,
        p1.best_plain_c_20b,
        p1.best_neg_c_20b,
        p1.min_ols_exponent,
        p1.max_ols_exponent,
        p2.total_verified,
        p2.total_solves,
        p2.min_tmd_product_active,
        falsifier_triggered
    );
}

#[cfg(test)]
mod tests {
    use std::collections::HashSet;

    use crate::advice;
    use crate::ec::{generate_prime_order_curves, is_prime_u64, mod_inv, OpCounter, Point, Rng};
    use crate::grumpy::{
        covered_set_exact, per_target_simulate, pos_classical_cov15, ColliderTable, MatchArm,
        Schedule,
    };

    #[test]
    fn test_ec_batch_add_matches_scalar_add() {
        let mut rng = Rng::new(42);
        let mut used = HashSet::new();
        let curves = generate_prime_order_curves(16, 1, &mut rng, &mut used);
        let c = curves[0];
        assert!(is_prime_u64(c.order));
        assert_eq!(c.scalar_mul(c.order, c.gen), Point::Inf);

        let mut pairs = [(Point::Inf, Point::Inf); 16];
        let mut expected = [Point::Inf; 16];
        for i in 0..16 {
            let p1 = c.scalar_mul(1 + rng.gen_range(c.order - 1), c.gen);
            let p2 = c.scalar_mul(1 + rng.gen_range(c.order - 1), c.gen);
            pairs[i] = (p1, p2);
            expected[i] = c.add(p1, p2);
        }
        let mut got = [Point::Inf; 16];
        let mut cnt = OpCounter::default();
        c.batch_add_counted(&pairs, &mut got, &mut cnt);
        assert_eq!(got, expected);
        assert_eq!(cnt.fp_inv, 1);
    }

    #[test]
    fn test_mod_inv_and_exact_m1_on_l1031() {
        assert_eq!(mod_inv(3, 1031).map(|v| (3 * v) % 1031), Some(1));
        assert_eq!(mod_inv(2, 2062), None);
        let mut tbl = ColliderTable::new(4096);
        for &arm in &MatchArm::ALL {
            for &sched in &Schedule::ALL {
                let cov = covered_set_exact(1031, sched, arm);
                assert!(cov.full_coverage);
                let mut sum_sim = 0u128;
                for x in 0..1031 {
                    let res = per_target_simulate(1031, sched, arm, x, &mut tbl);
                    assert!(res.solved_unique, "failed unique solve for x={x}");
                    sum_sim += res.steps as u128;
                }
                assert_eq!(
                    cov.exact_sum_num, sum_sim,
                    "M1 mismatch for {:?} {:?}",
                    sched, arm
                );
            }
        }
    }

    #[test]
    fn test_pos_anchors_l4099() {
        let cov_cl = pos_classical_cov15(4099);
        assert!((cov_cl - 0.5625).abs() * (4099.0f64).sqrt() < 1.0);
        let g1 = covered_set_exact(4099, Schedule::Grumpy1g, MatchArm::Plain);
        assert!((g1.exact_c - (4.0 / 3.0)).abs() * (4099.0f64).sqrt() < 2.0);
        let g2 = covered_set_exact(4099, Schedule::Grumpy2g, MatchArm::Plain);
        assert!(g2.cov_at_1p5_frac >= (23.0 / 32.0) - 1.0 / (4099.0f64).sqrt());
    }

    #[test]
    fn test_rho_w16_exact_recovery_18b() {
        let mut rng = Rng::new(777);
        let mut used = HashSet::new();
        let curves = generate_prime_order_curves(18, 1, &mut rng, &mut used);
        let c = curves[0];
        for i in 0..8u64 {
            let x = 1 + rng.gen_range(c.order - 1);
            let q = c.scalar_mul(x, c.gen);
            let (rx, ok, _, _, _) = advice::solve_cyclefree_pollard_rho_w16(&c, q, 999 + i);
            assert!(ok && rx == x);
        }
    }
}
