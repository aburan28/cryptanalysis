#![forbid(unsafe_code)]

mod ec;
mod panels;
mod prng;
mod schnorr;

use std::env;
use std::fmt::Write as _;
use std::fs;
use std::path::Path;

use crate::panels::{run_all_panels, FullResults};
use crate::prng::parse_seeds_json;

fn format_json(study_id: &str, exp_id: &str, master_seed: u64, r: &FullResults) -> String {
    let mut s = String::with_capacity(64 * 1024);
    let _ = writeln!(s, "{{");
    let _ = writeln!(s, "  \"study_id\": \"{study_id}\",");
    let _ = writeln!(s, "  \"experiment_id\": \"{exp_id}\",");
    let _ = writeln!(s, "  \"master_seed\": {master_seed},");
    let _ = writeln!(s, "  \"total_wall_s\": {:.6},", r.total_wall_s);

    // Panel 1 summary
    let p1 = &r.panel1_summary;
    let _ = writeln!(s, "  \"panel1_summary\": {{");
    let _ = writeln!(s, "    \"total_curves\": {},", p1.total_curves);
    let _ = writeln!(s, "    \"total_reuse_trials\": {},", p1.total_reuse_trials);
    let _ = writeln!(s, "    \"total_reuse_ok\": {},", p1.total_reuse_ok);
    let _ = writeln!(s, "    \"reuse_ops_ols\": {:.6},", p1.reuse_ops_ols);
    let _ = writeln!(s, "    \"total_affine_trials\": {},", p1.total_affine_trials);
    let _ = writeln!(s, "    \"total_affine_ok\": {},", p1.total_affine_ok);
    let _ = writeln!(s, "    \"affine_ops_ols\": {:.6},", p1.affine_ops_ols);
    let _ = writeln!(s, "    \"total_ros_forgeries_ok\": {},", p1.total_ros_forgeries_ok);
    let _ = writeln!(s, "    \"total_ros_fresh_ok\": {},", p1.total_ros_fresh_ok);
    let _ = writeln!(s, "    \"ros_ops_ols\": {:.6},", p1.ros_ops_ols);
    let _ = writeln!(
        s,
        "    \"ros_ops_ols_ci95\": [{:.6}, {:.6}]",
        p1.ros_ops_ols_ci95.0, p1.ros_ops_ols_ci95.1
    );
    let _ = writeln!(s, "  }},");

    // Panel 1 curves
    let _ = writeln!(s, "  \"panel1_curves\": [");
    for (i, c) in r.panel1_curves.iter().enumerate() {
        let comma = if i + 1 == r.panel1_curves.len() { "" } else { "," };
        let _ = writeln!(
            s,
            "    {{\"idx\": {}, \"bits\": {}, \"p\": {}, \"n\": {}, \"reuse_ok\": {}, \"reuse_trials\": {}, \"reuse_mean_ops\": {:.4}, \"affine_ok\": {}, \"affine_trials\": {}, \"affine_mean_ops\": {:.4}, \"ros_ell\": {}, \"ros_verified\": {}, \"ros_c_star_fresh\": {}, \"ros_ops\": {}}}{}",
            c.idx,
            c.bits,
            c.p,
            c.n,
            c.reuse_ok,
            c.reuse_trials,
            c.reuse_mean_ops,
            c.affine_ok,
            c.affine_trials,
            c.affine_mean_ops,
            c.ros_ell,
            c.ros_verified,
            c.ros_c_star_fresh,
            c.ros_ops,
            comma
        );
    }
    let _ = writeln!(s, "  ],");

    // Panel 2 summary
    let p2 = &r.panel2_summary;
    let _ = writeln!(s, "  \"panel2_summary\": {{");
    let _ = writeln!(s, "    \"total_curves\": {},", p2.total_curves);
    let _ = writeln!(s, "    \"leaked_msb_bits\": {},", p2.leaked_msb_bits);
    let _ = writeln!(s, "    \"hnp_signatures_d\": {},", p2.hnp_signatures_d);
    let _ = writeln!(s, "    \"total_hnp_recovered\": {},", p2.total_hnp_recovered);
    let _ = writeln!(s, "    \"hnp_steps_ols\": {:.6},", p2.hnp_steps_ols);
    let _ = writeln!(
        s,
        "    \"hnp_steps_ols_ci95\": [{:.6}, {:.6}],",
        p2.hnp_steps_ols_ci95.0, p2.hnp_steps_ols_ci95.1
    );
    let _ = writeln!(s, "    \"total_rho_targets\": {},", p2.total_rho_targets);
    let _ = writeln!(s, "    \"total_rho_verified\": {},", p2.total_rho_verified);
    let _ = writeln!(s, "    \"rho_ops_ols\": {:.6},", p2.rho_ops_ols);
    let _ = writeln!(
        s,
        "    \"rho_ops_ols_ci95\": [{:.6}, {:.6}],",
        p2.rho_ops_ols_ci95.0, p2.rho_ops_ols_ci95.1
    );
    let _ = writeln!(s, "    \"mean_speedup_ops_22b\": {:.4},", p2.mean_speedup_ops_22b);
    let _ = writeln!(s, "    \"mean_speedup_wall_22b\": {:.4}", p2.mean_speedup_wall_22b);
    let _ = writeln!(s, "  }},");

    // Panel 2 curves
    let _ = writeln!(s, "  \"panel2_curves\": [");
    for (i, c) in r.panel2_curves.iter().enumerate() {
        let comma = if i + 1 == r.panel2_curves.len() { "" } else { "," };
        let _ = writeln!(
            s,
            "    {{\"idx\": {}, \"bits\": {}, \"p\": {}, \"n\": {}, \"hnp_recovered\": {}, \"hnp_lll_steps\": {}, \"hnp_lll_swaps\": {}, \"hnp_wall_us\": {:.3}, \"rho_verified\": {}, \"rho_targets\": {}, \"rho_mean_ops\": {:.3}, \"rho_mean_wall_us\": {:.3}, \"speedup_ops\": {:.3}, \"speedup_wall\": {:.3}}}{}",
            c.idx,
            c.bits,
            c.p,
            c.n,
            c.hnp_recovered,
            c.hnp_lll_steps,
            c.hnp_lll_swaps,
            c.hnp_wall_us,
            c.rho_verified,
            c.rho_targets,
            c.rho_mean_ops,
            c.rho_mean_wall_us,
            c.speedup_ops,
            c.speedup_wall,
            comma
        );
    }
    let _ = writeln!(s, "  ],");

    // Panel 3A summary
    let p3a = &r.panel3a_summary;
    let _ = writeln!(s, "  \"panel3a_summary\": {{");
    let _ = writeln!(s, "    \"total_curves\": {},", p3a.total_curves);
    let _ = writeln!(s, "    \"total_real_transcripts\": {},", p3a.total_real_transcripts);
    let _ = writeln!(s, "    \"total_real_verified\": {},", p3a.total_real_verified);
    let _ = writeln!(s, "    \"total_sim_transcripts\": {},", p3a.total_sim_transcripts);
    let _ = writeln!(s, "    \"total_sim_verified\": {},", p3a.total_sim_verified);
    let _ = writeln!(s, "    \"mean_dist_auc\": {:.6},", p3a.mean_dist_auc);
    let _ = writeln!(s, "    \"max_dist_abs_z\": {:.6},", p3a.max_dist_abs_z);
    let _ = writeln!(s, "    \"curves_distinguished\": {},", p3a.curves_distinguished);
    let _ = writeln!(s, "    \"mean_leak_auc\": {:.6},", p3a.mean_leak_auc);
    let _ = writeln!(s, "    \"mean_leak_mi_bc\": {:.6},", p3a.mean_leak_mi_bc);
    let _ = writeln!(s, "    \"max_leak_abs_z\": {:.6},", p3a.max_leak_abs_z);
    let _ = writeln!(s, "    \"curves_leaked\": {}", p3a.curves_leaked);
    let _ = writeln!(s, "  }},");

    // Panel 3A curves
    let _ = writeln!(s, "  \"panel3a_curves\": [");
    for (i, c) in r.panel3a_curves.iter().enumerate() {
        let comma = if i + 1 == r.panel3a_curves.len() { "" } else { "," };
        let _ = writeln!(
            s,
            "    {{\"idx\": {}, \"bits\": {}, \"p\": {}, \"n\": {}, \"real_verified\": {}, \"sim_verified\": {}, \"dist_aucs\": [{:.5}, {:.5}, {:.5}, {:.5}], \"dist_abs_zs\": [{:.4}, {:.4}, {:.4}, {:.4}], \"dist_max_abs_z\": {:.4}, \"distinguished\": {}, \"leak_aucs\": [{:.5}, {:.5}, {:.5}, {:.5}], \"leak_abs_zs\": [{:.4}, {:.4}, {:.4}, {:.4}], \"leak_mi_bc\": [{:.5}, {:.5}, {:.5}, {:.5}], \"leak_max_abs_z\": {:.4}, \"leaked\": {}}}{}",
            c.idx,
            c.bits,
            c.p,
            c.n,
            c.real_verified,
            c.sim_verified,
            c.dist_aucs[0],
            c.dist_aucs[1],
            c.dist_aucs[2],
            c.dist_aucs[3],
            c.dist_abs_zs[0],
            c.dist_abs_zs[1],
            c.dist_abs_zs[2],
            c.dist_abs_zs[3],
            c.dist_max_abs_z,
            c.distinguished,
            c.leak_aucs[0],
            c.leak_aucs[1],
            c.leak_aucs[2],
            c.leak_aucs[3],
            c.leak_abs_zs[0],
            c.leak_abs_zs[1],
            c.leak_abs_zs[2],
            c.leak_abs_zs[3],
            c.leak_mi_bc[0],
            c.leak_mi_bc[1],
            c.leak_mi_bc[2],
            c.leak_mi_bc[3],
            c.leak_max_abs_z,
            c.leaked,
            comma
        );
    }
    let _ = writeln!(s, "  ],");

    // Panel 3B summary
    let p3b = &r.panel3b_summary;
    let _ = writeln!(s, "  \"panel3b_summary\": {{");
    let _ = writeln!(s, "    \"total_curves\": {},", p3b.total_curves);
    let _ = writeln!(s, "    \"unbiased_hnp_recoveries\": {},", p3b.unbiased_hnp_recoveries);
    let _ = writeln!(
        s,
        "    \"passive_algebra_curves_broken\": {},",
        p3b.passive_algebra_curves_broken
    );
    let _ = writeln!(s, "    \"total_passive_ps_pairs\": {},", p3b.total_passive_ps_pairs);
    let _ = writeln!(s, "    \"total_passive_ps_hits\": {},", p3b.total_passive_ps_hits);
    let _ = writeln!(
        s,
        "    \"total_passive_affine_hits\": {},",
        p3b.total_passive_affine_hits
    );
    let _ = writeln!(
        s,
        "    \"hvzk_ros_sum_valid_count\": {},",
        p3b.hvzk_ros_sum_valid_count
    );
    let _ = writeln!(
        s,
        "    \"hvzk_ros_target_forgeries\": {},",
        p3b.hvzk_ros_target_forgeries
    );
    let _ = writeln!(s, "    \"hvzk_ros_k_recoveries\": {}", p3b.hvzk_ros_k_recoveries);
    let _ = writeln!(s, "  }},");

    // Panel 3B curves
    let _ = writeln!(s, "  \"panel3b_curves\": [");
    for (i, c) in r.panel3b_curves.iter().enumerate() {
        let comma = if i + 1 == r.panel3b_curves.len() { "" } else { "," };
        let _ = writeln!(
            s,
            "    {{\"idx\": {}, \"bits\": {}, \"p\": {}, \"n\": {}, \"unbiased_hnp_recovered\": {}, \"unbiased_hnp_steps\": {}, \"passive_ps_pairs_tested\": {}, \"passive_ps_hits\": {}, \"passive_affine_tested\": {}, \"passive_affine_hits\": {}, \"hvzk_ros_ell\": {}, \"hvzk_ros_sum_valid\": {}, \"hvzk_ros_target_hash_forged\": {}, \"hvzk_ros_k_recovered\": {}}}{}",
            c.idx,
            c.bits,
            c.p,
            c.n,
            c.unbiased_hnp_recovered,
            c.unbiased_hnp_steps,
            c.passive_ps_pairs_tested,
            c.passive_ps_hits,
            c.passive_affine_tested,
            c.passive_affine_hits,
            c.hvzk_ros_ell,
            c.hvzk_ros_sum_valid,
            c.hvzk_ros_target_hash_forged,
            c.hvzk_ros_k_recovered,
            comma
        );
    }
    let _ = writeln!(s, "  ],");

    // Panel 4 summary
    let p4 = &r.panel4_summary;
    let _ = writeln!(s, "  \"panel4_summary\": {{");
    let _ = writeln!(s, "    \"total_curves\": {},", p4.total_curves);
    let _ = writeln!(s, "    \"total_rho_targets\": {},", p4.total_rho_targets);
    let _ = writeln!(s, "    \"total_rho_verified\": {},", p4.total_rho_verified);
    let _ = writeln!(s, "    \"rho_ops_ols\": {:.6},", p4.rho_ops_ols);
    let _ = writeln!(
        s,
        "    \"rho_ops_ols_ci95\": [{:.6}, {:.6}],",
        p4.rho_ops_ols_ci95.0, p4.rho_ops_ols_ci95.1
    );
    let _ = writeln!(s, "    \"rho_walk_ram_bytes\": {},", p4.rho_walk_ram_bytes);
    let _ = writeln!(s, "    \"ps_control_ok\": {},", p4.ps_control_ok);
    let _ = writeln!(s, "    \"ps_cold_ok\": {},", p4.ps_cold_ok);
    let _ = writeln!(s, "    \"ros_control_ok\": {},", p4.ros_control_ok);
    let _ = writeln!(s, "    \"ros_cold_k_ok\": {},", p4.ros_cold_k_ok);
    let _ = writeln!(s, "    \"hnp_control_ok\": {},", p4.hnp_control_ok);
    let _ = writeln!(s, "    \"hnp_cold_ok\": {}", p4.hnp_cold_ok);
    let _ = writeln!(s, "  }},");

    // Panel 4 curves
    let _ = writeln!(s, "  \"panel4_curves\": [");
    for (i, c) in r.panel4_curves.iter().enumerate() {
        let comma = if i + 1 == r.panel4_curves.len() { "" } else { "," };
        let _ = writeln!(
            s,
            "    {{\"idx\": {}, \"bits\": {}, \"p\": {}, \"n\": {}, \"rho_verified\": {}, \"rho_targets\": {}, \"rho_mean_ops\": {:.3}, \"rho_mean_wall_us\": {:.3}, \"rho_restarts\": {}, \"rho_walk_ram_bytes\": {}}}{}",
            c.idx,
            c.bits,
            c.p,
            c.n,
            c.rho_verified,
            c.rho_targets,
            c.rho_mean_ops,
            c.rho_mean_wall_us,
            c.rho_restarts,
            c.rho_walk_ram_bytes,
            comma
        );
    }
    let _ = writeln!(s, "  ]");
    let _ = writeln!(s, "}}");
    s
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path: Option<String> = None;
    let mut out_path: Option<String> = None;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = Some(args[i].clone());
            }
            "--out" => {
                i += 1;
                out_path = Some(args[i].clone());
            }
            other => panic!("unknown arg: {other}"),
        }
        i += 1;
    }
    let seeds_path = seeds_path.expect("missing --seeds <path>");
    let out_path = out_path.expect("missing --out <path>");

    let raw = fs::read_to_string(&seeds_path).expect("failed to read seeds json");
    let cfg = parse_seeds_json(&raw);
    let res = run_all_panels(&cfg);
    let json = format_json(&cfg.study_id, &cfg.experiment_id, cfg.master_seed, &res);

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create output dir");
    }
    fs::write(&out_path, &json).expect("write results json");

    println!(
        "EXP-PSCH-001 complete in {:.3}s | P1: reuse {}/{}, affine {}/{}, ROS {}/{} (OLS {:.4}) | P2: HNP {}/{} (OLS {:.4}, 22b ops {:.1}x / wall {:.1}x) | P3A: {}/{} real & {}/{} sim, dist {}/{} (max|Z| {:.2}), leak {}/{} (MI {:.4}) | P3B: unbHNP {}/{}, passAlg {}/{}, hvzkROS-k {}/{} | P4: rho {}/{} (OLS {:.4})",
        res.total_wall_s,
        res.panel1_summary.total_reuse_ok,
        res.panel1_summary.total_reuse_trials,
        res.panel1_summary.total_affine_ok,
        res.panel1_summary.total_affine_trials,
        res.panel1_summary.total_ros_fresh_ok,
        res.panel1_summary.total_curves,
        res.panel1_summary.ros_ops_ols,
        res.panel2_summary.total_hnp_recovered,
        res.panel2_summary.total_curves,
        res.panel2_summary.hnp_steps_ols,
        res.panel2_summary.mean_speedup_ops_22b,
        res.panel2_summary.mean_speedup_wall_22b,
        res.panel3a_summary.total_real_verified,
        res.panel3a_summary.total_real_transcripts,
        res.panel3a_summary.total_sim_verified,
        res.panel3a_summary.total_sim_transcripts,
        res.panel3a_summary.curves_distinguished,
        res.panel3a_summary.total_curves,
        res.panel3a_summary.max_dist_abs_z,
        res.panel3a_summary.curves_leaked,
        res.panel3a_summary.total_curves,
        res.panel3a_summary.mean_leak_mi_bc,
        res.panel3b_summary.unbiased_hnp_recoveries,
        res.panel3b_summary.total_curves,
        res.panel3b_summary.passive_algebra_curves_broken,
        res.panel3b_summary.total_curves,
        res.panel3b_summary.hvzk_ros_k_recoveries,
        res.panel3b_summary.total_curves,
        res.panel4_summary.total_rho_verified,
        res.panel4_summary.total_rho_targets,
        res.panel4_summary.rho_ops_ols,
    );
}

#[cfg(test)]
mod tests {
    use crate::ec::{add_mod, generate_prime_order_curve, mul_mod, pollard_rho_negation, Point};
    use crate::prng::SplitMix64;
    use crate::schnorr::{
        extract_affine_nonce, extract_nonce_reuse, ros_concurrent_forge, schnorr_hvzk_simulate,
        schnorr_sign_with_nonce, schnorr_verify, solve_hnp_kannan_lll,
    };

    #[test]
    fn test_schnorr_sign_verify_hvzk_and_forking() {
        let mut rng = SplitMix64::new(42);
        let curve = generate_prime_order_curve(16, &mut rng);
        assert!(curve.is_on_curve(curve.g));
        assert_eq!(curve.mul(curve.n, curve.g), Point::Infinity);

        let k = rng.range_in(1, curve.n);
        let q = curve.mul(k, curve.g);
        let r = rng.range_in(1, curve.n);
        let c1 = rng.range_in(1, curve.n);
        let c2 = add_mod(c1, 7, curve.n);
        let t1 = schnorr_sign_with_nonce(&curve, k, r, c1);
        let t2 = schnorr_sign_with_nonce(&curve, k, r, c2);
        assert!(schnorr_verify(&curve, q, &t1));
        assert!(schnorr_verify(&curve, q, &t2));

        let (k_rec, ops) = extract_nonce_reuse(curve.n, &t1, &t2);
        assert_eq!(k_rec, Some(k));
        assert_eq!(ops, 4);

        // Affine nonce extraction
        let a = 17;
        let b = 29;
        let r2 = add_mod(mul_mod(a, r, curve.n), b, curve.n);
        let ta2 = schnorr_sign_with_nonce(&curve, k, r2, add_mod(mul_mod(a, c1, curve.n), 5, curve.n));
        let (ka_rec, _) = extract_affine_nonce(curve.n, &t1, &ta2, a, b);
        assert_eq!(ka_rec, Some(k));

        // Distinct nonces must NEVER extract k
        let r_diff = add_mod(r, 3, curve.n);
        let t_diff = schnorr_sign_with_nonce(&curve, k, r_diff, c2);
        let (k_bad, _) = extract_nonce_reuse(curve.n, &t1, &t_diff);
        assert_ne!(k_bad, Some(k));

        // k-free HVZK simulator produces valid transcripts
        for _ in 0..25 {
            let sim = schnorr_hvzk_simulate(&curve, q, &mut rng);
            assert!(schnorr_verify(&curve, q, &sim));
        }
    }

    #[test]
    fn test_ros_forgery_and_biased_hnp_and_rho() {
        let mut rng = SplitMix64::new(1337);
        let curve = generate_prime_order_curve(18, &mut rng);
        let k = rng.range_in(1, curve.n);
        let q = curve.mul(k, curve.g);

        // Live ROS concurrent forgery
        let ros = ros_concurrent_forge(&curve, k, q, 99999, &mut rng);
        assert!(ros.verified);
        assert!(ros.c_star_fresh);

        // Biased-nonce HNP recovery (t = 4, d = 12)
        let bound = curve.n >> 4;
        let mut sigs = Vec::with_capacity(12);
        for _ in 0..12 {
            let r = rng.range_in(1, bound);
            let c = rng.range_in(1, curve.n);
            sigs.push(schnorr_sign_with_nonce(&curve, k, r, c));
        }
        let hnp = solve_hnp_kannan_lll(&curve, q, &sigs, 4);
        assert!(hnp.verified);
        assert_eq!(hnp.k_rec, k);

        // Unbiased-nonce HNP fails on cold uniform nonces
        let mut unb_sigs = Vec::with_capacity(12);
        for _ in 0..12 {
            let r = rng.range_in(1, curve.n);
            let c = rng.range_in(1, curve.n);
            unb_sigs.push(schnorr_sign_with_nonce(&curve, k, r, c));
        }
        let unb = solve_hnp_kannan_lll(&curve, q, &unb_sigs, 4);
        assert!(!unb.verified);

        // W=16 negation Pollard rho verifies exact recovery
        let rr = pollard_rho_negation(&curve, q, 16, &mut rng);
        assert!(rr.verified);
        assert_eq!(rr.k_rec, k);
    }
}
