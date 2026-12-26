#![forbid(unsafe_code)]

mod ec;
mod panel1_f2_isd;
mod panel2_w4_ec;
mod panel34_cold_ec;
mod prng;
mod stats;

use crate::panel1_f2_isd::{run_panel1, Panel1Report};
use crate::panel2_w4_ec::{run_panel2, Panel2Report};
use crate::panel34_cold_ec::{run_panel3_and_panel4, Panel3Report, Panel4Report};
use crate::prng::SeedsConfig;
use crate::stats::OlsFit;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn ols_json(f: &OlsFit) -> String {
    format!(
        "{{\"slope\": {:.6}, \"intercept\": {:.6}, \"ci95_low\": {:.6}, \"ci95_high\": {:.6}, \"r2\": {:.6}, \"ops30\": {:.2}, \"n\": {}}}",
        f.slope, f.intercept, f.ci95_low, f.ci95_high, f.r2, f.ops30, f.n
    )
}

fn format_results_json(
    cfg: &SeedsConfig,
    wall_s: f64,
    p1: &Panel1Report,
    p2: &Panel2Report,
    p3: &Panel3Report,
    p4: &Panel4Report,
) -> String {
    let mut s = String::with_capacity(32768);
    s.push_str("{\n");
    s.push_str(&format!("  \"study_id\": \"{}\",\n", cfg.study_id));
    s.push_str(&format!("  \"master_seed\": {},\n", cfg.master_seed));
    s.push_str(&format!("  \"wall_s\": {:.6},\n", wall_s));

    // Panel 1
    s.push_str("  \"panel1_summary\": {\n");
    s.push_str(&format!("    \"total_codes\": {},\n", p1.total_codes));
    s.push_str(&format!("    \"total_instances\": {},\n", p1.total_instances));
    s.push_str(&format!("    \"total_prange_verified\": {},\n", p1.total_prange_verified));
    s.push_str(&format!("    \"total_stern_verified\": {}\n", p1.total_stern_verified));
    s.push_str("  },\n");
    s.push_str("  \"panel1_cells\": [\n");
    for (i, c) in p1.cells.iter().enumerate() {
        let comma = if i + 1 == p1.cells.len() { "" } else { "," };
        s.push_str(&format!(
            "    {{\"n\": {}, \"k\": {}, \"w\": {}, \"instances\": {}, \"prange_verified\": {}, \"stern_verified\": {}, \"exhaustive_space\": {}, \"prange_mean_iters\": {:.4}, \"prange_mean_ops\": {:.4}, \"prange_mean_wall_us\": {:.4}, \"stern_mean_iters\": {:.4}, \"stern_mean_ops\": {:.4}, \"stern_mean_wall_us\": {:.4}, \"speedup_prange_vs_exhaustive\": {:.4}, \"speedup_stern_vs_exhaustive\": {:.4}, \"speedup_stern_vs_prange_ops\": {:.4}, \"speedup_stern_vs_prange_iters\": {:.4}}}{}\n",
            c.n, c.k, c.w, c.instances, c.prange_verified, c.stern_verified, c.exhaustive_space,
            c.prange_mean_iters, c.prange_mean_ops, c.prange_mean_wall_us,
            c.stern_mean_iters, c.stern_mean_ops, c.stern_mean_wall_us,
            c.speedup_prange_vs_exhaustive, c.speedup_stern_vs_exhaustive,
            c.speedup_stern_vs_prange_ops, c.speedup_stern_vs_prange_iters, comma
        ));
    }
    s.push_str("  ],\n");

    // Panel 2
    s.push_str("  \"panel2_summary\": {\n");
    s.push_str(&format!("    \"total_curves\": {},\n", p2.total_curves));
    s.push_str(&format!("    \"total_targets\": {},\n", p2.total_targets));
    s.push_str(&format!("    \"total_stern_verified\": {},\n", p2.total_stern_verified));
    s.push_str(&format!("    \"total_rho_verified\": {},\n", p2.total_rho_verified));
    s.push_str(&format!("    \"stern_ols\": {},\n", ols_json(&p2.stern_ols)));
    s.push_str(&format!("    \"rho_ols\": {},\n", ols_json(&p2.rho_ols)));
    s.push_str(&format!("    \"speedup_at_26b_ops\": {:.4},\n", p2.speedup_at_26b_ops));
    s.push_str(&format!("    \"speedup_ops30\": {:.4}\n", p2.speedup_ops30));
    s.push_str("  },\n");
    s.push_str("  \"panel2_by_bit\": [\n");
    for (i, r) in p2.by_bit.iter().enumerate() {
        let comma = if i + 1 == p2.by_bit.len() { "" } else { "," };
        s.push_str(&format!(
            "    {{\"bits\": {}, \"curves\": {}, \"targets\": {}, \"mean_log2_n\": {:.6}, \"stern_verified\": {}, \"rho_verified\": {}, \"stern_mean_ops\": {:.4}, \"stern_mean_partitions\": {:.4}, \"stern_mean_ram\": {:.4}, \"stern_mean_wall_us\": {:.4}, \"rho_mean_ops\": {:.4}, \"rho_mean_wall_us\": {:.4}, \"rho_total_restarts\": {}, \"speedup_rho_over_stern_ops\": {:.4}, \"speedup_rho_over_stern_wall\": {:.4}}}{}\n",
            r.bits, r.curves, r.targets, r.mean_log2_n, r.stern_verified, r.rho_verified,
            r.stern_mean_ops, r.stern_mean_partitions, r.stern_mean_ram, r.stern_mean_wall_us,
            r.rho_mean_ops, r.rho_mean_wall_us, r.rho_total_restarts,
            r.speedup_rho_over_stern_ops, r.speedup_rho_over_stern_wall, comma
        ));
    }
    s.push_str("  ],\n");

    // Panel 3
    s.push_str("  \"panel3_summary\": {\n");
    s.push_str(&format!("    \"total_curves\": {},\n", p3.total_curves));
    s.push_str(&format!("    \"total_nonlin_pairs\": {},\n", p3.total_nonlin_pairs));
    s.push_str(&format!("    \"nonlin_x_fail_rate\": {:.8},\n", p3.nonlin_x_fail_rate));
    s.push_str(&format!("    \"nonlin_y_fail_rate\": {:.8},\n", p3.nonlin_y_fail_rate));
    s.push_str(&format!("    \"total_infoset_probes\": {},\n", p3.total_infoset_probes));
    s.push_str(&format!("    \"coord_prange_curves_solved\": {},\n", p3.coord_prange_curves_solved));
    s.push_str(&format!("    \"coord_prange_2x2_exact_hits\": {},\n", p3.coord_prange_2x2_exact_hits));
    s.push_str(&format!("    \"coord_prange_2x2_parity_hits\": {},\n", p3.coord_prange_2x2_parity_hits));
    s.push_str(&format!("    \"coord_prange_4x4_exact_hits\": {},\n", p3.coord_prange_4x4_exact_hits));
    s.push_str(&format!("    \"coord_prange_4x4_parity_hits\": {},\n", p3.coord_prange_4x4_parity_hits));
    s.push_str(&format!("    \"total_cold_keys\": {},\n", p3.total_cold_keys));
    s.push_str(&format!("    \"overall_mean_wt_ratio\": {:.6},\n", p3.overall_mean_wt_ratio));
    s.push_str(&format!("    \"overall_std_wt_ratio\": {:.6},\n", p3.overall_std_wt_ratio));
    s.push_str(&format!("    \"max_abs_z_low_wt_le4\": {:.6},\n", p3.max_abs_z_low_wt_le4));
    s.push_str(&format!("    \"auc_x_vs_high_wt\": {:.6},\n", p3.auc_x_vs_high_wt));
    s.push_str(&format!("    \"mi_raw_bits\": {:.6},\n", p3.mi_raw_bits));
    s.push_str(&format!("    \"mi_bc_bits\": {:.6},\n", p3.mi_bc_bits));
    s.push_str(&format!("    \"oracle_table_ols\": {},\n", ols_json(&p3.oracle_table_ols)));
    s.push_str(&format!("    \"oracle_full_ops_est_ols\": {},\n", ols_json(&p3.oracle_full_ops_est_ols)));
    s.push_str(&format!(
        "    \"secp256k1\": {{\"c_128_64_dec\": \"{}\", \"log2_c_128_64\": {:.6}, \"c_256_128_dec\": \"{}\", \"log2_c_256_128\": {:.6}, \"expected_partitions_w128\": {:.6}, \"log2_total_stern_ops_w128\": {:.6}, \"log2_pollard_rho_ops\": {:.6}}}\n",
        p3.secp256k1.c_128_64_dec,
        p3.secp256k1.log2_c_128_64,
        p3.secp256k1.c_256_128_dec,
        p3.secp256k1.log2_c_256_128,
        p3.secp256k1.expected_partitions_w128,
        p3.secp256k1.log2_total_stern_ops_w128,
        p3.secp256k1.log2_pollard_rho_ops
    ));
    s.push_str("  },\n");
    s.push_str("  \"panel3_by_bit\": [\n");
    for (i, r) in p3.by_bit.iter().enumerate() {
        let comma = if i + 1 == p3.by_bit.len() { "" } else { "," };
        s.push_str(&format!(
            "    {{\"bits\": {}, \"curves\": {}, \"mean_log2_n\": {:.6}, \"cold_keys\": {}, \"mean_wt_ratio\": {:.6}, \"std_wt_ratio\": {:.6}, \"low_wt_le4_observed\": {}, \"low_wt_le4_expected\": {:.4}, \"low_wt_le4_z\": {:.4}, \"mean_oracle_table_size\": {:.4}, \"mean_oracle_full_ops_est\": {:.4}, \"nonlin_x_fail_rate\": {:.8}, \"coord_prange_solves_2x2\": {}, \"coord_prange_solves_4x4\": {}}}{}\n",
            r.bits, r.curves, r.mean_log2_n, r.cold_keys, r.mean_wt_ratio, r.std_wt_ratio,
            r.low_wt_le4_observed, r.low_wt_le4_expected, r.low_wt_le4_z,
            r.mean_oracle_table_size, r.mean_oracle_full_ops_est, r.nonlin_x_fail_rate,
            r.coord_prange_solves_2x2, r.coord_prange_solves_4x4, comma
        ));
    }
    s.push_str("  ],\n");

    // Panel 4
    s.push_str("  \"panel4_summary\": {\n");
    s.push_str(&format!("    \"total_curves\": {},\n", p4.total_curves));
    s.push_str(&format!("    \"rho_total_targets\": {},\n", p4.rho_total_targets));
    s.push_str(&format!("    \"rho_total_verified\": {},\n", p4.rho_total_verified));
    s.push_str(&format!("    \"rho_total_restarts\": {},\n", p4.rho_total_restarts));
    s.push_str(&format!("    \"rho_ols\": {},\n", ols_json(&p4.rho_ols)));
    s.push_str(&format!("    \"stern_oracle_total_targets\": {},\n", p4.stern_oracle_total_targets));
    s.push_str(&format!("    \"stern_oracle_total_verified\": {},\n", p4.stern_oracle_total_verified));
    s.push_str(&format!("    \"stern_oracle_ops_ols\": {},\n", ols_json(&p4.stern_oracle_ops_ols)));
    s.push_str(&format!("    \"stern_oracle_ram_ols\": {},\n", ols_json(&p4.stern_oracle_ram_ols)));
    s.push_str(&format!("    \"coord_prange_total_targets\": {},\n", p4.coord_prange_total_targets));
    s.push_str(&format!("    \"coord_prange_total_solved\": {}\n", p4.coord_prange_total_solved));
    s.push_str("  },\n");
    s.push_str("  \"panel4_by_bit\": [\n");
    for (i, r) in p4.by_bit.iter().enumerate() {
        let comma = if i + 1 == p4.by_bit.len() { "" } else { "," };
        s.push_str(&format!(
            "    {{\"bits\": {}, \"curves\": {}, \"mean_log2_n\": {:.6}, \"rho_targets\": {}, \"rho_verified\": {}, \"rho_mean_ops\": {:.4}, \"rho_mean_ram\": {:.4}, \"rho_mean_wall_us\": {:.4}, \"rho_total_restarts\": {}, \"stern_oracle_targets\": {}, \"stern_oracle_verified\": {}, \"stern_oracle_mean_ops\": {:.4}, \"stern_oracle_mean_ram\": {:.4}, \"stern_oracle_mean_parts\": {:.4}, \"stern_oracle_mean_wall_us\": {:.4}, \"coord_prange_solves\": {}}}{}\n",
            r.bits, r.curves, r.mean_log2_n, r.rho_targets, r.rho_verified, r.rho_mean_ops,
            r.rho_mean_ram, r.rho_mean_wall_us, r.rho_total_restarts,
            r.stern_oracle_targets, r.stern_oracle_verified, r.stern_oracle_mean_ops,
            r.stern_oracle_mean_ram, r.stern_oracle_mean_parts, r.stern_oracle_mean_wall_us,
            r.coord_prange_solves, comma
        ));
    }
    s.push_str("  ]\n");
    s.push_str("}\n");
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
                seeds_path = args[i + 1].clone();
                i += 2;
            }
            "--out" => {
                out_path = args[i + 1].clone();
                i += 2;
            }
            other => panic!("unknown argument {other}"),
        }
    }
    assert!(!seeds_path.is_empty(), "missing --seeds");
    assert!(!out_path.is_empty(), "missing --out");

    let t_start = Instant::now();
    let seeds_txt = fs::read_to_string(&seeds_path).expect("failed reading SEEDS.json");
    let cfg = SeedsConfig::parse(&seeds_txt);

    let p1 = run_panel1(
        &cfg.panel1_n,
        cfg.panel1_codes_per_n,
        &cfg.panel1_w,
        cfg.panel1_stern_p,
        cfg.panel1_max_prange_iters,
        cfg.panel1_max_stern_iters,
        &mut cfg.stream("panel1_f2_codes"),
        &mut cfg.stream("panel1_prange_trials"),
        &mut cfg.stream("panel1_stern_trials"),
    );

    let p2 = run_panel2(
        &cfg.panel2_curve_bits,
        cfg.panel2_targets_per_curve,
        cfg.panel2_target_weight,
        cfg.panel2_max_stern_partitions,
        cfg.panel2_rho_walk_width,
        cfg.panel2_rho_max_restarts,
        &mut cfg.stream("panel2_curves"),
        &mut cfg.stream("panel2_w4_targets"),
        &mut cfg.stream("panel2_stern_partitions"),
        &mut cfg.stream("panel2_rho_walks"),
    );

    let (p3, p4) = run_panel3_and_panel4(
        &cfg.panel3_curve_bits,
        cfg.panel3_generic_per_bit,
        cfg.panel3_j0_per_bit,
        cfg.panel3_nonlin_pairs_per_curve,
        cfg.panel3_coord_prange_infosets_per_curve,
        cfg.panel3_cold_keys_per_curve,
        cfg.panel3_mi_bins,
        cfg.panel4_rho_targets_per_curve,
        cfg.panel4_weight_oracle_targets_per_curve,
        cfg.panel4_rho_walk_width,
        cfg.panel4_rho_max_restarts,
        cfg.panel4_max_weight_oracle_partitions,
        &mut cfg.stream("panel3_cold_curves"),
        &mut cfg.stream("panel3_nonlin_pairs"),
        &mut cfg.stream("panel3_prange_probes"),
        &mut cfg.stream("panel3_cold_keys"),
        &mut cfg.stream("panel4_rho_targets"),
        &mut cfg.stream("panel4_rho_walks"),
        &mut cfg.stream("panel4_weight_oracle_targets"),
        &mut cfg.stream("panel4_weight_oracle_partitions"),
    );

    let wall_s = t_start.elapsed().as_secs_f64();
    let json = format_results_json(&cfg, wall_s, &p1, &p2, &p3, &p4);

    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("failed creating output dir");
        }
    }
    fs::write(&out_path, json).expect("failed writing results.json");

    println!(
        "Wave 94A complete in {:.3}s | P1 F2 ISD: {}/{} Prange, {}/{} Stern | P2 w=4 EC: {}/{} Stern (slope {:.4}, 26b {:.1}x) | P3 cold: {}/{} Gauss, wt/m={:.4}, AUC={:.4}, MI_bc={:.5} | P4 E2E: {}/{} rho, {}/{} weight-oracle Stern (ops slope {:.4}, ram slope {:.4})",
        wall_s,
        p1.total_prange_verified,
        p1.total_instances,
        p1.total_stern_verified,
        p1.total_instances,
        p2.total_stern_verified,
        p2.total_targets,
        p2.stern_ols.slope,
        p2.speedup_at_26b_ops,
        p3.coord_prange_curves_solved,
        p3.total_curves,
        p3.overall_mean_wt_ratio,
        p3.auc_x_vs_high_wt,
        p3.mi_bc_bits,
        p4.rho_total_verified,
        p4.rho_total_targets,
        p4.stern_oracle_total_verified,
        p4.stern_oracle_total_targets,
        p4.stern_oracle_ops_ols.slope,
        p4.stern_oracle_ram_ols.slope,
    );
}

#[cfg(test)]
mod tests {
    use crate::ec::{generate_prime_order_curve, pollard_rho_w16};
    use crate::panel1_f2_isd::{prange_isd_solve, sample_weight_w_mask, stern_isd_solve, BinaryCode};
    use crate::panel2_w4_ec::{sample_low_weight_scalar, stern_w4_ec_split_mitm};
    use crate::panel34_cold_ec::cold_ec_weight_oracle_stern_solve;
    use crate::prng::SplitMix64;
    use crate::stats::{choose_bigdec, choose_u128, mi_bc_bits, roc_auc};

    #[test]
    fn test_f2_prange_and_stern_exact_recovery() {
        let mut rng = SplitMix64::new(42);
        let code = BinaryCode::generate_random_full_rank(30, 15, &mut rng);
        assert!(code.is_full_rank());
        let e = sample_weight_w_mask(30, 6, &mut rng);
        let s = code.syndrome(e);
        let pr = prange_isd_solve(&code, s, 6, 10000, &mut rng);
        assert!(pr.verified);
        assert_eq!(code.syndrome(pr.recovered), s);
        assert_eq!(pr.recovered.count_ones(), 6);

        let st = stern_isd_solve(&code, s, 6, 2, 2000, &mut rng);
        assert!(st.verified);
        assert_eq!(code.syndrome(st.recovered), s);
        assert_eq!(st.recovered.count_ones(), 6);
    }

    #[test]
    fn test_w4_ec_stern_and_pollard_rho() {
        let mut rng = SplitMix64::new(1337);
        let curve = generate_prime_order_curve(16, "generic", false, &mut rng);
        let k = sample_low_weight_scalar(curve.order, curve.bits, 4, &mut rng);
        let q = curve.scalar_mul(k, curve.gen);
        let st = stern_w4_ec_split_mitm(&curve, q, 128, &mut rng);
        assert!(st.verified);
        assert_eq!(st.recovered, k);
        let rh = pollard_rho_w16(&curve, q, 16, 8, &mut rng);
        assert!(rh.verified);
        assert_eq!(rh.recovered, k);
    }

    #[test]
    fn test_cold_weight_oracle_stern() {
        let mut rng = SplitMix64::new(777);
        let curve = generate_prime_order_curve(14, "j0", true, &mut rng);
        let k = 1 + rng.gen_range(curve.order - 1);
        let w = k.count_ones() as usize;
        let q = curve.scalar_mul(k, curve.gen);
        let res = cold_ec_weight_oracle_stern_solve(&curve, q, w, 128, &mut rng);
        assert!(res.verified);
        assert_eq!(res.recovered, k);
    }

    #[test]
    fn test_secp256k1_exact_binomials_and_stats() {
        let c128 = choose_bigdec(128, 64);
        assert_eq!(
            c128.to_decimal(),
            "23951146041928082866135587776380551750"
        );
        assert!(c128.log2() > 124.17 && c128.log2() < 124.18);
        assert_eq!(choose_u128(42, 6), 5_245_786);

        let scores = vec![0.1, 0.2, 0.8, 0.9];
        let labels = vec![false, false, true, true];
        assert!((roc_auc(&scores, &labels) - 1.0).abs() < 1e-12);
        let (mi_raw, _) = mi_bc_bits(&scores, &labels, 2);
        assert!((mi_raw - 1.0).abs() < 1e-12);
    }
}
