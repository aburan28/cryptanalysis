#![forbid(unsafe_code)]

mod ec;
mod linalg;
mod panels;
mod prng;
mod stats;

use ec::{generate_composite_curves, generate_prime_curves};
use panels::{run_panel1, run_panel2, run_panel3, run_panel4, Panel1Report, Panel2Report, Panel3Report, Panel4Report};
use prng::{parse_seeds_json, SeedManifest};
use std::env;
use std::fmt::Write as FmtWrite;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn format_json(
    seeds: &SeedManifest,
    p1: &Panel1Report,
    p2: &Panel2Report,
    p3: &Panel3Report,
    p4: &Panel4Report,
    wall_s: f64,
) -> String {
    let mut s = String::with_capacity(65536);
    let _ = writeln!(s, "{{");
    let _ = writeln!(
        s,
        "  \"study_id\": \"PRIME-ONE-MORE-DLOG-OMDL-RANK-RIGIDITY-WALL-20261225\","
    );
    let _ = writeln!(s, "  \"experiment_id\": \"EXP-POMD-001\",");
    let _ = writeln!(s, "  \"master_seed\": {},", seeds.master_seed);
    let _ = writeln!(s, "  \"wall_s\": {:.6},", wall_s);

    // Panel 1 summary + rows
    let _ = writeln!(s, "  \"panel1_summary\": {{");
    let _ = writeln!(s, "    \"composite_total\": {},", p1.composite_total);
    let _ = writeln!(s, "    \"composite_verified\": {},", p1.composite_verified);
    let _ = writeln!(
        s,
        "    \"composite_residues_recovered\": {},",
        p1.composite_residues_recovered
    );
    let _ = writeln!(
        s,
        "    \"composite_residues_total\": {},",
        p1.composite_residues_total
    );
    let _ = writeln!(s, "    \"dep_total\": {},", p1.dep_total);
    let _ = writeln!(s, "    \"dep_verified\": {},", p1.dep_verified);
    let _ = writeln!(s, "    \"dep_keys_verified\": {},", p1.dep_keys_verified);
    let _ = writeln!(s, "    \"dep_keys_total\": {}", p1.dep_keys_total);
    let _ = writeln!(s, "  }},");

    let _ = writeln!(s, "  \"panel1_composite_rows\": [");
    for (i, r) in p1.composite_rows.iter().enumerate() {
        let comma = if i + 1 == p1.composite_rows.len() { "" } else { "," };
        let _ = writeln!(
            s,
            "    {{\"curve_idx\": {}, \"p\": {}, \"bits\": {}, \"order\": {}, \"factors\": [{}, {}, {}, {}], \"oracle_queries\": {}, \"targets_recovered\": {}, \"verified\": {}, \"wall_us\": {:.3}}}{comma}",
            r.curve_idx, r.p, r.bits, r.order, r.factors[0], r.factors[1], r.factors[2], r.factors[3], r.oracle_queries, r.targets_recovered, r.verified, r.wall_us
        );
    }
    let _ = writeln!(s, "  ],");

    let _ = writeln!(s, "  \"panel1_dep_rows\": [");
    for (i, r) in p1.dep_rows.iter().enumerate() {
        let comma = if i + 1 == p1.dep_rows.len() { "" } else { "," };
        let _ = writeln!(
            s,
            "    {{\"curve_idx\": {}, \"bits\": {}, \"order\": {}, \"q\": {}, \"verified_keys\": {}, \"total_keys\": {}, \"verified\": {}}}{comma}",
            r.curve_idx, r.bits, r.order, r.q, r.verified_keys, r.total_keys, r.verified
        );
    }
    let _ = writeln!(s, "  ],");

    // Panel 2 summary + by_q
    let _ = writeln!(s, "  \"panel2_summary\": {{");
    let _ = writeln!(s, "    \"total_instances\": {},", p2.total_instances);
    let _ = writeln!(s, "    \"rank_exact_count\": {},", p2.rank_exact_count);
    let _ = writeln!(
        s,
        "    \"nullspace_exact_count\": {},",
        p2.nullspace_exact_count
    );
    let _ = writeln!(
        s,
        "    \"all_keys_verified_count\": {},",
        p2.all_keys_verified_count
    );
    let _ = writeln!(s, "    \"t_norm_mean\": {:.6},", p2.t_norm_mean);
    let _ = writeln!(s, "    \"t_norm_std\": {:.6},", p2.t_norm_std);
    let _ = writeln!(s, "    \"elim_fops_q_slope\": {:.6}", p2.elim_fops_q_slope);
    let _ = writeln!(s, "  }},");

    let _ = writeln!(s, "  \"panel2_by_q\": [");
    for (i, r) in p2.by_q.iter().enumerate() {
        let comma = if i + 1 == p2.by_q.len() { "" } else { "," };
        let _ = writeln!(
            s,
            "    {{\"q\": {}, \"instances\": {}, \"rank_exact\": {}, \"nullspace_exact\": {}, \"all_keys_verified\": {}, \"mean_elim_fops\": {:.3}, \"mean_rho_ops\": {:.3}}}{comma}",
            r.q, r.instances, r.rank_exact, r.nullspace_exact, r.all_keys_verified, r.mean_elim_fops, r.mean_rho_ops
        );
    }
    let _ = writeln!(s, "  ],");

    // Panel 3 summary + predictors + arm runs
    let _ = writeln!(s, "  \"panel3_summary\": {{");
    let _ = writeln!(s, "    \"trials_3a\": {},", p3.trials_3a);
    let _ = writeln!(
        s,
        "    \"max_abs_auc_dev_3a\": {:.6},",
        p3.max_abs_auc_dev_3a
    );
    let _ = writeln!(s, "    \"max_mi_bc_3a\": {:.8},", p3.max_mi_bc_3a);
    let _ = writeln!(
        s,
        "    \"min_control_auc_3a\": {:.6},",
        p3.min_control_auc_3a
    );
    let _ = writeln!(
        s,
        "    \"min_control_mi_3a\": {:.6},",
        p3.min_control_mi_3a
    );
    let _ = writeln!(s, "    \"q0_verified\": {},", p3.q0_verified);
    let _ = writeln!(s, "    \"q64_verified\": {},", p3.q64_verified);
    let _ = writeln!(s, "    \"q0_mean_norm_ops\": {:.6},", p3.q0_mean_norm_ops);
    let _ = writeln!(
        s,
        "    \"q64_mean_norm_ops\": {:.6},",
        p3.q64_mean_norm_ops
    );
    let _ = writeln!(
        s,
        "    \"q0_median_norm_ops\": {:.6},",
        p3.q0_median_norm_ops
    );
    let _ = writeln!(
        s,
        "    \"q64_median_norm_ops\": {:.6},",
        p3.q64_median_norm_ops
    );
    let _ = writeln!(
        s,
        "    \"ratio_q64_over_q0\": {:.6},",
        p3.ratio_q64_over_q0
    );
    let _ = writeln!(
        s,
        "    \"welch_z_q64_vs_q0\": {:.6},",
        p3.welch_z_q64_vs_q0
    );
    let _ = writeln!(s, "    \"q0_ols_slope\": {:.6},", p3.q0_ols.slope);
    let _ = writeln!(s, "    \"q0_ols_se\": {:.6},", p3.q0_ols.se_slope);
    let _ = writeln!(s, "    \"q0_ols_r2\": {:.6},", p3.q0_ols.r2);
    let _ = writeln!(
        s,
        "    \"q0_total_restarts\": {},",
        p3.rho_q0_runs.iter().map(|r| r.restarts).sum::<u64>()
    );
    let _ = writeln!(s, "    \"q64_ols_slope\": {:.6},", p3.q64_ols.slope);
    let _ = writeln!(s, "    \"q64_ols_se\": {:.6},", p3.q64_ols.se_slope);
    let _ = writeln!(s, "    \"q64_ols_r2\": {:.6},", p3.q64_ols.r2);
    let _ = writeln!(
        s,
        "    \"q64_total_restarts\": {}",
        p3.rho_q64_runs.iter().map(|r| r.restarts).sum::<u64>()
    );
    let _ = writeln!(s, "  }},");

    let _ = writeln!(s, "  \"panel3a_predictors\": [");
    for (i, pr) in p3.predictors_3a.iter().enumerate() {
        let comma = if i + 1 == p3.predictors_3a.len() { "" } else { "," };
        let _ = writeln!(
            s,
            "    {{\"name\": \"{}\", \"auc_msb\": {:.6}, \"mi_bc_msb_bits\": {:.8}, \"auc_lsb\": {:.6}, \"mi_bc_lsb_bits\": {:.8}, \"control_auc_msb\": {:.6}, \"control_mi_bc_msb_bits\": {:.6}}}{comma}",
            pr.name, pr.auc_msb, pr.mi_bc_msb_bits, pr.auc_lsb, pr.mi_bc_lsb_bits, pr.control_auc_msb, pr.control_mi_bc_msb_bits
        );
    }
    let _ = writeln!(s, "  ],");

    // Panel 4 summary + per-bit summary
    let _ = writeln!(s, "  \"panel4_summary\": {{");
    let _ = writeln!(
        s,
        "    \"omdl_q16_verified_instances\": {},",
        p4.omdl_q16_verified_instances
    );
    let _ = writeln!(
        s,
        "    \"omdl_q16_total_instances\": {},",
        p4.omdl_q16_runs.len()
    );
    let _ = writeln!(
        s,
        "    \"omdl_q16_verified_keys\": {},",
        p4.omdl_q16_verified_keys
    );
    let _ = writeln!(
        s,
        "    \"omdl_q16_total_keys\": {},",
        p4.omdl_q16_total_keys
    );
    let _ = writeln!(
        s,
        "    \"omdl_q16_mean_norm_ops\": {:.6},",
        p4.omdl_q16_mean_norm_ops
    );
    let _ = writeln!(
        s,
        "    \"omdl_q16_median_norm_ops\": {:.6},",
        p4.omdl_q16_median_norm_ops
    );
    let _ = writeln!(
        s,
        "    \"omdl_q16_mean_elim_fops\": {:.3},",
        p4.omdl_q16_mean_elim_fops
    );
    let _ = writeln!(
        s,
        "    \"omdl_q16_ratio_vs_q0\": {:.6},",
        p4.omdl_q16_ratio_vs_q0
    );
    let _ = writeln!(
        s,
        "    \"omdl_q16_welch_z_vs_q0\": {:.6},",
        p4.omdl_q16_welch_z_vs_q0
    );
    let _ = writeln!(
        s,
        "    \"omdl_q16_ols_slope\": {:.6},",
        p4.omdl_q16_ols.slope
    );
    let _ = writeln!(
        s,
        "    \"omdl_q16_ols_se\": {:.6},",
        p4.omdl_q16_ols.se_slope
    );
    let _ = writeln!(
        s,
        "    \"omdl_q16_ols_r2\": {:.6},",
        p4.omdl_q16_ols.r2
    );
    let _ = writeln!(
        s,
        "    \"omdl_q16_total_restarts\": {},",
        p4.omdl_q16_runs.iter().map(|r| r.restarts).sum::<u64>()
    );
    let _ = writeln!(
        s,
        "    \"interp_curves_tested\": {},",
        p4.interp_curves_tested
    );
    let _ = writeln!(
        s,
        "    \"interp_curves_recovered\": {},",
        p4.interp_curves_recovered
    );
    let _ = writeln!(
        s,
        "    \"interp_trials_tested\": {},",
        p4.interp_trials_tested
    );
    let _ = writeln!(
        s,
        "    \"interp_trials_recovered\": {}",
        p4.interp_trials_recovered
    );
    let _ = writeln!(s, "  }},");

    // Per-bit scaling rows for Panel 4 visualization
    let _ = writeln!(s, "  \"panel4_by_bits\": [");
    let bits_list = [12u32, 14, 16, 18];
    for (i, &b) in bits_list.iter().enumerate() {
        let avg_ops = |runs: &[panels::RhoArmRun]| -> f64 {
            let sub: Vec<f64> = runs
                .iter()
                .filter(|r| r.bits == b)
                .map(|r| r.group_ops as f64)
                .collect();
            sub.iter().sum::<f64>() / (sub.len() as f64)
        };
        let avg_norm = |runs: &[panels::RhoArmRun]| -> f64 {
            let sub: Vec<f64> = runs
                .iter()
                .filter(|r| r.bits == b)
                .map(|r| r.norm_ops)
                .collect();
            sub.iter().sum::<f64>() / (sub.len() as f64)
        };
        let comma = if i + 1 == bits_list.len() { "" } else { "," };
        let _ = writeln!(
            s,
            "    {{\"bits\": {}, \"q0_mean_ops\": {:.3}, \"q16_omdl_mean_ops\": {:.3}, \"q64_seeded_mean_ops\": {:.3}, \"q0_mean_norm\": {:.6}, \"q16_omdl_mean_norm\": {:.6}, \"q64_seeded_mean_norm\": {:.6}}}{comma}",
            b,
            avg_ops(&p3.rho_q0_runs),
            avg_ops(&p4.omdl_q16_runs),
            avg_ops(&p3.rho_q64_runs),
            avg_norm(&p3.rho_q0_runs),
            avg_norm(&p4.omdl_q16_runs),
            avg_norm(&p3.rho_q64_runs)
        );
    }
    let _ = writeln!(s, "  ]");
    let _ = writeln!(s, "}}");
    s
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = args[i].clone();
            }
            "--out" => {
                i += 1;
                out_path = args[i].clone();
            }
            other => panic!("unknown argument {other}"),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty(), "missing --seeds <path>");
    assert!(!out_path.is_empty(), "missing --out <path>");

    let t0 = Instant::now();
    let seeds_text = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");
    let seeds = parse_seeds_json(&seeds_text);

    let comp_curves = generate_composite_curves(
        seeds.stream("panel1_composite_curves"),
        &seeds.composite_curve_bit_schedule,
    );
    let prime_curves = generate_prime_curves(
        seeds.stream("panel1_prime_curves"),
        &seeds.prime_curve_bit_schedule,
    );

    let p1 = run_panel1(&comp_curves, &prime_curves, &seeds);
    let p2 = run_panel2(&prime_curves, &seeds);
    let p3 = run_panel3(&prime_curves, &seeds);
    let p4 = run_panel4(&prime_curves, &p3, &seeds);
    let wall_s = t0.elapsed().as_secs_f64();

    let json = format_json(&seeds, &p1, &p2, &p3, &p4, wall_s);
    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed creating output directory");
    }
    fs::write(&out_path, &json).expect("failed writing results.json");

    println!(
        "Wave 88B complete in {:.3}s | P1 CRT {}/{} ({}/{} res), Dep {}/{} | P2 {}/{} rank+null+rec (slope={:.3}) | P3A max|AUC-0.5|={:.4} max_MI={:.6} ctrl_AUC={:.4} | P3B q64/q0={:.4}x Z={:+.3} | P4 OMDL16/q0={:.4}x Z={:+.3} interp={}/{}",
        wall_s,
        p1.composite_verified,
        p1.composite_total,
        p1.composite_residues_recovered,
        p1.composite_residues_total,
        p1.dep_verified,
        p1.dep_total,
        p2.all_keys_verified_count,
        p2.total_instances,
        p2.elim_fops_q_slope,
        p3.max_abs_auc_dev_3a,
        p3.max_mi_bc_3a,
        p3.min_control_auc_3a,
        p3.ratio_q64_over_q0,
        p3.welch_z_q64_vs_q0,
        p4.omdl_q16_ratio_vs_q0,
        p4.omdl_q16_welch_z_vs_q0,
        p4.interp_curves_recovered,
        p4.interp_curves_tested
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ec::{
        build_cold_rho_table, build_known_keys_rho_table, mod_add, mod_inv, mod_mul,
        pollard_rho_neg_w16_with_table,
    };
    use crate::linalg::{mat_vec_mul_mod, solve_underdetermined_mod_n};
    use crate::prng::SplitMix64;
    use crate::stats::{mi_bc_bits, roc_auc};

    #[test]
    fn test_composite_crt_1query_4targets() {
        let curves = generate_composite_curves(12345, &[14, 16]);
        assert_eq!(curves.len(), 2);
        let mut rng = SplitMix64::new(999);
        for c in &curves {
            assert_eq!(c.prime_factors.len(), 4);
            let m = c.order;
            let g = c.generator;
            let mut ks = [0u64; 4];
            let mut packed = ec::Point::Inf;
            for (j, k_slot) in ks.iter_mut().enumerate() {
                *k_slot = rng.gen_nonzero(m);
                let qj = c.scalar_mul(*k_slot, g);
                packed = c.add(packed, c.scalar_mul(m / c.prime_factors[j], qj));
            }
            let y = c.exact_dlog_bsgs(g, packed, m).unwrap();
            for (j, &kj) in ks.iter().enumerate() {
                let r = c.prime_factors[j];
                let co = m / r;
                let inv = mod_inv(co % r, r).unwrap();
                let k_rec = mod_mul(y % r, inv, r);
                assert_eq!(k_rec, kj % r);
            }
        }
    }

    #[test]
    fn test_rref_underdetermined_kernel_bijection() {
        let n = 1009u64;
        let a = vec![
            vec![3, 5, 7, 11],
            vec![2, 13, 17, 19],
            vec![23, 29, 31, 37],
        ];
        let k_true = vec![101, 202, 303, 404];
        let rhs = mat_vec_mul_mod(&a, &k_true, n);
        let sol = solve_underdetermined_mod_n(&a, &rhs, n);
        assert_eq!(sol.rank, 3);
        let av = mat_vec_mul_mod(&a, &sol.null_vec, n);
        assert!(av.iter().all(|&x| x == 0));
        // For every t in 0..20, k0 + t*v satisfies A*k = rhs.
        for t in 0..20u64 {
            let kt: Vec<u64> = (0..4)
                .map(|i| mod_add(sol.k0[i], mod_mul(t, sol.null_vec[i], n), n))
                .collect();
            assert_eq!(mat_vec_mul_mod(&a, &kt, n), rhs);
        }
    }

    #[test]
    fn test_known_keys_generator_collapse_and_rho() {
        let curves = generate_prime_curves(7777, &[12]);
        let c = &curves[0];
        let mut rng = SplitMix64::new(8888);
        let mut known = Vec::new();
        for _ in 0..16 {
            let k = rng.gen_nonzero(c.order);
            known.push((c.scalar_mul(k, c.generator), k));
        }
        let k_target = rng.gen_nonzero(c.order);
        let q_target = c.scalar_mul(k_target, c.generator);

        let (t0, p0, a0, b0) = build_cold_rho_table(c, q_target, &mut rng);
        let r0 = pollard_rho_neg_w16_with_table(c, q_target, &t0, p0, a0, b0, &mut rng);
        assert!(r0.verified && r0.k_rec == k_target);

        let (t1, p1, a1, b1) = build_known_keys_rho_table(c, q_target, &known, &mut rng);
        let r1 = pollard_rho_neg_w16_with_table(c, q_target, &t1, p1, a1, b1, &mut rng);
        assert!(r1.verified && r1.k_rec == k_target);
        assert!(c.on_curve(q_target));
    }

    #[test]
    fn test_auc_and_mi_calibration() {
        let mut scores = Vec::new();
        let mut labels = Vec::new();
        for i in 0..2000 {
            scores.push(i as f64 / 2000.0);
            labels.push(u8::from(i >= 1000));
        }
        assert!((roc_auc(&scores, &labels) - 1.0).abs() < 1e-9);
        assert!(mi_bc_bits(&scores, &labels, 8) > 0.95);
    }
}
