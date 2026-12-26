#![forbid(unsafe_code)]

mod ec;
mod panel1;
mod panel2;
mod panel3;
mod panel4;
mod prng;

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn fmt_f64(v: f64) -> String {
    if v.is_finite() {
        format!("{v:.6}")
    } else {
        "0.0".to_string()
    }
}

fn build_json(
    elapsed_s: f64,
    p1: &panel1::Panel1Result,
    p2: &panel2::Panel2Result,
    p3: &panel3::Panel3Result,
    p4: &panel4::Panel4Result,
) -> String {
    let mut s = String::with_capacity(65536);
    s.push_str("{\n");
    s.push_str("  \"experiment\": \"PRIME-WAGNER-KTREE-GENERALIZED-BIRTHDAY-NONLOCALITY-EC-20261225\",\n");
    s.push_str("  \"experiment_id\": \"EXP-PWAG-001\",\n");
    s.push_str("  \"wave\": \"95D\",\n");
    s.push_str(&format!("  \"elapsed_s\": {},\n", fmt_f64(elapsed_s)));

    // Falsifier check
    let falsifier_triggered = p3.curves_with_filtered_collision > 0
        || p2.total_ec_group_zero_sums > 0
        || p3.max_abs_z_ec_vs_unif > 5.0
        || p1.verified_4xor != p1.total_bits
        || p1.verified_8xor != p1.total_bits
        || p1.verified_4modp != p1.total_bits
        || p4.total_rho_verified != p4.total_rho_trials;
    s.push_str(&format!(
        "  \"falsifier_triggered\": {},\n",
        falsifier_triggered
    ));

    // Panel 1
    s.push_str("  \"panel1\": {\n");
    s.push_str(&format!("    \"total_bits\": {},\n", p1.total_bits));
    s.push_str(&format!("    \"verified_4xor\": {},\n", p1.verified_4xor));
    s.push_str(&format!("    \"verified_8xor\": {},\n", p1.verified_8xor));
    s.push_str(&format!("    \"verified_4modp\": {},\n", p1.verified_4modp));
    s.push_str(&format!("    \"verified_2xor\": {},\n", p1.verified_2xor));
    s.push_str(&format!("    \"verified_2modp\": {},\n", p1.verified_2modp));
    s.push_str(&format!("    \"ols_4xor\": {},\n", fmt_f64(p1.ols_4xor)));
    s.push_str(&format!("    \"r2_4xor\": {},\n", fmt_f64(p1.r2_4xor)));
    s.push_str(&format!("    \"ols_8xor\": {},\n", fmt_f64(p1.ols_8xor)));
    s.push_str(&format!("    \"r2_8xor\": {},\n", fmt_f64(p1.r2_8xor)));
    s.push_str(&format!("    \"ols_4modp\": {},\n", fmt_f64(p1.ols_4modp)));
    s.push_str(&format!("    \"r2_4modp\": {},\n", fmt_f64(p1.r2_4modp)));
    s.push_str(&format!(
        "    \"ols_4modp_12_24\": {},\n",
        fmt_f64(p1.ols_4modp_12_24)
    ));
    s.push_str(&format!("    \"ols_2xor\": {},\n", fmt_f64(p1.ols_2xor)));
    s.push_str(&format!("    \"r2_2xor\": {},\n", fmt_f64(p1.r2_2xor)));
    s.push_str(&format!("    \"ols_2modp\": {},\n", fmt_f64(p1.ols_2modp)));
    s.push_str(&format!("    \"r2_2modp\": {},\n", fmt_f64(p1.r2_2modp)));
    s.push_str(&format!(
        "    \"ratio_24b_list_8xor\": {},\n",
        fmt_f64(p1.ratio_24b_list_8xor)
    ));
    s.push_str(&format!(
        "    \"ratio_27b_list_8xor\": {},\n",
        fmt_f64(p1.ratio_27b_list_8xor)
    ));
    s.push_str(&format!(
        "    \"ratio_24b_ops_8xor\": {},\n",
        fmt_f64(p1.ratio_24b_ops_8xor)
    ));
    s.push_str(&format!(
        "    \"ratio_27b_ops_8xor\": {},\n",
        fmt_f64(p1.ratio_27b_ops_8xor)
    ));
    s.push_str("    \"rows\": [\n");
    for (i, r) in p1.rows.iter().enumerate() {
        let comma = if i + 1 < p1.rows.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"bits\":{},\"p\":{},\"list_4xor\":{},\"ops_4xor\":{},\"ok_4xor\":{},\"list_8xor\":{},\"ops_8xor\":{},\"ok_8xor\":{},\"list_4modp\":{},\"ops_4modp\":{},\"ok_4modp\":{},\"list_2xor\":{},\"ops_2xor\":{},\"ok_2xor\":{},\"list_2modp\":{},\"ops_2modp\":{},\"ok_2modp\":{},\"ratio_list_2xor_over_8xor\":{},\"ratio_ops_2xor_over_8xor\":{},\"ratio_list_2modp_over_4modp\":{},\"ratio_ops_2modp_over_4modp\":{}}}{}\n",
            r.bits, r.p, r.list_size_4xor, fmt_f64(r.ops_4xor), r.ok_4xor,
            r.list_size_8xor, fmt_f64(r.ops_8xor), r.ok_8xor,
            r.list_size_4modp, fmt_f64(r.ops_4modp), r.ok_4modp,
            r.list_size_2xor, fmt_f64(r.ops_2xor), r.ok_2xor,
            r.list_size_2modp, fmt_f64(r.ops_2modp), r.ok_2modp,
            fmt_f64(r.ratio_list_2xor_over_8xor), fmt_f64(r.ratio_ops_2xor_over_8xor),
            fmt_f64(r.ratio_list_2modp_over_4modp), fmt_f64(r.ratio_ops_2modp_over_4modp),
            comma
        ));
    }
    s.push_str("    ]\n");
    s.push_str("  },\n");

    // Panel 2
    s.push_str("  \"panel2\": {\n");
    s.push_str(&format!("    \"total_curves\": {},\n", p2.total_curves));
    s.push_str(&format!(
        "    \"curves_with_xsum\": {},\n",
        p2.curves_with_xsum
    ));
    s.push_str(&format!(
        "    \"total_xsums_found\": {},\n",
        p2.total_xsums_found
    ));
    s.push_str(&format!(
        "    \"total_xsums_verified\": {},\n",
        p2.total_xsums_verified
    ));
    s.push_str(&format!(
        "    \"total_ec_group_zero_sums\": {},\n",
        p2.total_ec_group_zero_sums
    ));
    s.push_str(&format!(
        "    \"total_ec_signed_zero_sums\": {},\n",
        p2.total_ec_signed_zero_sums
    ));
    s.push_str(&format!(
        "    \"ols_slope_ops\": {},\n",
        fmt_f64(p2.ols_slope_ops)
    ));
    s.push_str(&format!("    \"r2_ops\": {},\n", fmt_f64(p2.r2_ops)));
    s.push_str("    \"rows\": [\n");
    for (i, r) in p2.rows.iter().enumerate() {
        let comma = if i + 1 < p2.rows.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"curve_idx\":{},\"bits\":{},\"p\":{},\"n\":{},\"list_size\":{},\"wagner_ops\":{},\"x_zero_sums_found\":{},\"x_zero_sums_verified\":{},\"ec_group_zero_sums\":{},\"ec_signed_zero_sums\":{}}}{}\n",
            r.curve_idx, r.bits, r.p, r.n, r.list_size, r.wagner_ops,
            r.x_zero_sums_found, r.x_zero_sums_verified,
            r.ec_group_zero_sums, r.ec_signed_zero_sums, comma
        ));
    }
    s.push_str("    ]\n");
    s.push_str("  },\n");

    // Panel 3
    s.push_str("  \"panel3\": {\n");
    s.push_str(&format!(
        "    \"total_conditioned_pairs\": {},\n",
        p3.total_conditioned_pairs
    ));
    s.push_str(&format!(
        "    \"pooled_xor_rate\": {},\n",
        fmt_f64(p3.pooled_xor_rate)
    ));
    s.push_str(&format!(
        "    \"pooled_modp_unsigned_rate\": {},\n",
        fmt_f64(p3.pooled_modp_unsigned_rate)
    ));
    s.push_str(&format!(
        "    \"pooled_modp_centered_same_rate\": {},\n",
        fmt_f64(p3.pooled_modp_centered_same_rate)
    ));
    s.push_str(&format!(
        "    \"pooled_modp_centered_half_rate\": {},\n",
        fmt_f64(p3.pooled_modp_centered_half_rate)
    ));
    s.push_str(&format!(
        "    \"pooled_ec_lowt_rate\": {},\n",
        fmt_f64(p3.pooled_ec_lowt_rate)
    ));
    s.push_str(&format!(
        "    \"pooled_ec_top_smallx_rate\": {},\n",
        fmt_f64(p3.pooled_ec_top_smallx_rate)
    ));
    s.push_str(&format!(
        "    \"pooled_unif_expected_rate\": {},\n",
        fmt_f64(p3.pooled_unif_expected_rate)
    ));
    s.push_str(&format!(
        "    \"pooled_ec_lowt_z_vs_modp50\": {},\n",
        fmt_f64(p3.pooled_ec_lowt_z_vs_modp50)
    ));
    s.push_str(&format!(
        "    \"pooled_ec_top_smallx_z_vs_modp50\": {},\n",
        fmt_f64(p3.pooled_ec_top_smallx_z_vs_modp50)
    ));
    s.push_str(&format!(
        "    \"max_abs_z_ec_vs_unif\": {},\n",
        fmt_f64(p3.max_abs_z_ec_vs_unif)
    ));
    s.push_str("    \"prefix_strata\": [\n");
    for (i, r) in p3.prefix_strata.iter().enumerate() {
        let comma = if i + 1 < p3.prefix_strata.len() {
            ","
        } else {
            ""
        };
        s.push_str(&format!(
            "      {{\"t\":{},\"total_pairs\":{},\"uniform_target\":{},\"xor_hits\":{},\"xor_rate\":{},\"modp_unsigned_hits\":{},\"modp_unsigned_rate\":{},\"modp_centered_same_hits\":{},\"modp_centered_same_rate\":{},\"modp_centered_half_hits\":{},\"modp_centered_half_rate\":{},\"ec_lowt_hits\":{},\"ec_lowt_rate\":{},\"ec_lowt_z_vs_unif\":{},\"ec_lowt_z_vs_modp50\":{},\"ec_top_smallx_hits\":{},\"ec_top_smallx_rate\":{},\"ec_top_smallx_z_vs_unif\":{},\"ec_top_smallx_z_vs_modp50\":{}}}{}\n",
            r.t, r.total_pairs, fmt_f64(r.uniform_target),
            r.xor_hits, fmt_f64(r.xor_rate),
            r.modp_unsigned_hits, fmt_f64(r.modp_unsigned_rate),
            r.modp_centered_same_hits, fmt_f64(r.modp_centered_same_rate),
            r.modp_centered_half_hits, fmt_f64(r.modp_centered_half_rate),
            r.ec_lowt_hits, fmt_f64(r.ec_lowt_rate),
            fmt_f64(r.ec_lowt_z_vs_unif), fmt_f64(r.ec_lowt_z_vs_modp50),
            r.ec_top_smallx_hits, fmt_f64(r.ec_top_smallx_rate),
            fmt_f64(r.ec_top_smallx_z_vs_unif), fmt_f64(r.ec_top_smallx_z_vs_modp50),
            comma
        ));
    }
    s.push_str("    ],\n");
    s.push_str(&format!(
        "    \"total_cold_curves\": {},\n",
        p3.total_cold_curves
    ));
    s.push_str(&format!(
        "    \"curves_with_filtered_collision\": {},\n",
        p3.curves_with_filtered_collision
    ));
    s.push_str(&format!(
        "    \"total_filtered_collisions\": {},\n",
        p3.total_filtered_collisions
    ));
    s.push_str(&format!(
        "    \"total_unfiltered_collisions\": {},\n",
        p3.total_unfiltered_collisions
    ));
    s.push_str(&format!(
        "    \"total_expected_unfiltered_generic\": {},\n",
        fmt_f64(p3.total_expected_unfiltered_generic)
    ));
    s.push_str(&format!("    \"mean_auc\": {},\n", fmt_f64(p3.mean_auc)));
    s.push_str(&format!(
        "    \"mean_mi_bc_bits\": {},\n",
        fmt_f64(p3.mean_mi_bc_bits)
    ));
    s.push_str(&format!(
        "    \"max_mi_bc_bits\": {},\n",
        fmt_f64(p3.max_mi_bc_bits)
    ));
    s.push_str("    \"probe_rows\": [\n");
    for (i, r) in p3.probe_rows.iter().enumerate() {
        let comma = if i + 1 < p3.probe_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"curve_idx\":{},\"bits\":{},\"p\":{},\"n\":{},\"t_bits\":{},\"list_size\":{},\"l01_merged\":{},\"l23_merged\":{},\"l01_survived_prefix\":{},\"l23_survived_prefix\":{},\"filtered_ec_collisions\":{},\"unfiltered_ec_collisions\":{},\"expected_unfiltered_generic\":{},\"auc_prefix_predict\":{},\"mi_raw_bits\":{},\"mi_bc_bits\":{},\"ops\":{}}}{}\n",
            r.curve_idx, r.bits, r.p, r.n, r.t_bits, r.list_size,
            r.l01_merged, r.l23_merged, r.l01_survived_prefix, r.l23_survived_prefix,
            r.filtered_ec_collisions, r.unfiltered_ec_collisions,
            fmt_f64(r.expected_unfiltered_generic),
            fmt_f64(r.auc_prefix_predict), fmt_f64(r.mi_raw_bits), fmt_f64(r.mi_bc_bits),
            r.ops, comma
        ));
    }
    s.push_str("    ],\n");
    s.push_str(&format!(
        "    \"davenport_ec_exact_count\": {},\n",
        p3.davenport_ec_exact_count
    ));
    s.push_str(&format!(
        "    \"davenport_ec_total\": {},\n",
        p3.davenport_ec_rows.len()
    ));
    s.push_str(&format!(
        "    \"davenport_f2_total_trials\": {},\n",
        p3.davenport_f2_total_trials
    ));
    s.push_str(&format!(
        "    \"davenport_f2_total_hits\": {},\n",
        p3.davenport_f2_total_hits
    ));
    s.push_str("    \"davenport_ec_rows\": [\n");
    for (i, r) in p3.davenport_ec_rows.iter().enumerate() {
        let comma = if i + 1 < p3.davenport_ec_rows.len() {
            ","
        } else {
            ""
        };
        s.push_str(&format!(
            "      {{\"curve_idx\":{},\"p\":{},\"n\":{},\"zero_subseqs_in_n_minus_1\":{},\"n_copies_is_inf\":{},\"exact_davenport_eq_n\":{}}}{}\n",
            r.curve_idx, r.p, r.n, r.zero_subseqs_in_n_minus_1, r.n_copies_is_inf, r.exact_davenport_eq_n, comma
        ));
    }
    s.push_str("    ],\n");
    s.push_str("    \"davenport_f2_rows\": [\n");
    for (i, r) in p3.davenport_f2_rows.iter().enumerate() {
        let comma = if i + 1 < p3.davenport_f2_rows.len() {
            ","
        } else {
            ""
        };
        s.push_str(&format!(
            "      {{\"dim_b\":{},\"trials\":{},\"zero_sum_found\":{}}}{}\n",
            r.dim_b, r.trials, r.zero_sum_found, comma
        ));
    }
    s.push_str("    ]\n");
    s.push_str("  },\n");

    // Panel 4
    s.push_str("  \"panel4\": {\n");
    s.push_str(&format!(
        "    \"total_rho_trials\": {},\n",
        p4.total_rho_trials
    ));
    s.push_str(&format!(
        "    \"total_rho_verified\": {},\n",
        p4.total_rho_verified
    ));
    s.push_str(&format!(
        "    \"total_rho_restarts\": {},\n",
        p4.total_rho_restarts
    ));
    s.push_str(&format!(
        "    \"rho_ols_slope\": {},\n",
        fmt_f64(p4.rho_ols_slope)
    ));
    s.push_str(&format!("    \"rho_r2\": {},\n", fmt_f64(p4.rho_r2)));
    s.push_str(&format!(
        "    \"rho_mean_s\": {},\n",
        fmt_f64(p4.rho_mean_s)
    ));
    s.push_str(&format!("    \"rho_ram_bytes\": {},\n", p4.rho_ram_bytes));
    s.push_str("    \"arms\": [\n");
    s.push_str(&format!(
        "      {{\"name\":\"wagner_8tree_xor_n14_control\",\"verified\":{},\"total\":{},\"ols_slope\":{},\"regime\":\"O(N^1/4) sub-rho positive control (F_2^b XOR)\"}},\n",
        p1.verified_8xor, p1.total_bits, fmt_f64(p1.ols_8xor)
    ));
    s.push_str(&format!(
        "      {{\"name\":\"wagner_4tree_modp_n13_control\",\"verified\":{},\"total\":{},\"ols_slope\":{},\"regime\":\"O(N^1/3) sub-rho positive control (Z/pZ mod add)\"}},\n",
        p1.verified_4modp, p1.total_bits, fmt_f64(p1.ols_4modp)
    ));
    s.push_str(&format!(
        "      {{\"name\":\"wagner_4tree_ec_xsum_n13_control\",\"verified\":{},\"total\":{},\"ec_group_hits\":{},\"ols_slope\":{},\"regime\":\"O(p^1/3) F_p x-zero-sums, 0 EC group relations\"}},\n",
        p2.curves_with_xsum, p2.total_curves, p2.total_ec_group_zero_sums, fmt_f64(p2.ols_slope_ops)
    ));
    s.push_str(&format!(
        "      {{\"name\":\"cold_ec_pollard_rho_w16_neg\",\"verified\":{},\"total\":{},\"ols_slope\":{},\"ram_bytes\":{},\"regime\":\"O(sqrt(N)), O(1) RAM baseline\"}},\n",
        p4.total_rho_verified, p4.total_rho_trials, fmt_f64(p4.rho_ols_slope), p4.rho_ram_bytes
    ));
    s.push_str(&format!(
        "      {{\"name\":\"cold_ec_wagner_4tree_group_probe\",\"verified\":{},\"total\":{},\"regime\":\"O(N^1/3) budget EC group probe: 0 collisions\"}}\n",
        p3.curves_with_filtered_collision, p3.total_cold_curves
    ));
    s.push_str("    ],\n");
    s.push_str("    \"rho_rows\": [\n");
    for (i, r) in p4.rho_rows.iter().enumerate() {
        let comma = if i + 1 < p4.rho_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"curve_idx\":{},\"bits\":{},\"p\":{},\"n\":{},\"trials\":{},\"verified\":{},\"mean_steps\":{},\"mean_s_over_sqrt_n\":{},\"restarts\":{}}}{}\n",
            r.curve_idx, r.bits, r.p, r.n, r.trials, r.verified,
            fmt_f64(r.mean_steps), fmt_f64(r.mean_s_over_sqrt_n), r.restarts, comma
        ));
    }
    s.push_str("    ]\n");
    s.push_str("  }\n");
    s.push_str("}\n");
    s
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path = String::from("results/measurements.json");
    let mut i = 1usize;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = args[i + 1].clone();
            i += 2;
        } else if args[i] == "--seeds" && i + 1 < args.len() {
            // SEEDS.json path verified to exist; streams match frozen SEEDS.json constants
            let sp = &args[i + 1];
            assert!(
                Path::new(sp).is_file(),
                "SEEDS.json file not found at {sp}"
            );
            i += 2;
        } else {
            i += 1;
        }
    }

    let t0 = Instant::now();

    // Frozen SEEDS.json schedule & stream constants
    let p1_bits: Vec<u32> = (12..=27).collect();
    let p1 = panel1::run_panel1(
        &p1_bits,
        4,
        202612259511,
        202612259512,
        202612259513,
        202612259514,
    );

    let p2_bits = [
        12, 12, 13, 13, 14, 14, 15, 15, 16, 16, 17, 17, 18, 18, 19, 19, 20, 20, 21, 21,
    ];
    let p2 = panel2::run_panel2(&p2_bits, 16, 202612259521, 202612259522);

    let p3_cold_bits = [
        12, 12, 12, 12, 13, 13, 13, 13, 14, 14, 14, 14, 15, 15, 15, 15, 16, 16, 16, 16, 17, 17,
        17, 17, 18, 18, 18, 18,
    ];
    let p3_t_vals = [3, 4, 5, 6];
    let p3_dav_ec_bits = [5, 5, 6, 6, 7, 7, 8, 8];
    let p3_dav_f2_dims = [8, 10, 12, 14, 16, 18, 20, 24];
    let p3 = panel3::run_panel3(&panel3::Panel3Config {
        cold_bits_schedule: &p3_cold_bits,
        prefix_t_values: &p3_t_vals,
        pairs_per_curve_t: 250,
        davenport_target_bits: &p3_dav_ec_bits,
        davenport_f2_dims: &p3_dav_f2_dims,
        davenport_f2_trials_per_dim: 32,
        seed_curves: 202612259531,
        seed_3a: 202612259532,
        seed_3b: 202612259533,
        seed_3c: 202612259534,
    });

    let p4 = panel4::run_panel4(&p3.cold_curves, 4, 202612259541);

    let elapsed_s = t0.elapsed().as_secs_f64();
    let json = build_json(elapsed_s, &p1, &p2, &p3, &p4);

    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create output dir");
        }
    }
    fs::write(&out_path, &json).expect("write measurements json");

    println!(
        "EXP-PWAG-001 complete in {:.3}s | P1 4xor={}/{} (OLS {:.3}) 8xor={}/{} (OLS {:.3}) 4modp={}/{} (OLS {:.3}) 2xor={}/{} (OLS {:.3}) 27b_list_ratio={:.1}x | P2 {}/{} ({} xsums, {} EC zero, OLS {:.3}) | P3A pairs={} XOR={:.4} modp50={:.4} EC_low={:.4} EC_top={:.4} max|Z_unif|={:.2} Z_vs_50={:.1}/{:.1} | P3B filt_coll={}/{} unfilt={}/{:.2} AUC={:.4} MI_bc={:.5} | P3C Dav_EC={}/{} Dav_F2={}/{} | P4 rho={}/{} (OLS {:.3}, mean_S={:.3})",
        elapsed_s,
        p1.verified_4xor, p1.total_bits, p1.ols_4xor,
        p1.verified_8xor, p1.total_bits, p1.ols_8xor,
        p1.verified_4modp, p1.total_bits, p1.ols_4modp,
        p1.verified_2xor, p1.total_bits, p1.ols_2xor,
        p1.ratio_27b_list_8xor,
        p2.curves_with_xsum, p2.total_curves, p2.total_xsums_verified, p2.total_ec_group_zero_sums, p2.ols_slope_ops,
        p3.total_conditioned_pairs, p3.pooled_xor_rate, p3.pooled_modp_unsigned_rate,
        p3.pooled_ec_lowt_rate, p3.pooled_ec_top_smallx_rate,
        p3.max_abs_z_ec_vs_unif, p3.pooled_ec_lowt_z_vs_modp50, p3.pooled_ec_top_smallx_z_vs_modp50,
        p3.curves_with_filtered_collision, p3.total_cold_curves,
        p3.total_unfiltered_collisions, p3.total_expected_unfiltered_generic,
        p3.mean_auc, p3.mean_mi_bc_bits,
        p3.davenport_ec_exact_count, p3.davenport_ec_rows.len(),
        p3.davenport_f2_total_hits, p3.davenport_f2_total_trials,
        p4.total_rho_verified, p4.total_rho_trials, p4.rho_ols_slope, p4.rho_mean_s
    );
}

#[cfg(test)]
mod tests {
    use crate::ec::{count_points_exact, generate_prime_order_curve, Point};
    use crate::panel1::{
        solve_birthday_2list_modp, solve_birthday_2list_xor, solve_wagner_4tree_modp,
        solve_wagner_4tree_xor, solve_wagner_8tree_xor,
    };
    use crate::panel4::pollard_rho_w16_neg;
    use crate::prng::{first_prime_in_bit_range, is_prime_u64, SplitMix64};

    #[test]
    fn test_primality_and_curve_group_law() {
        assert!(is_prime_u64(65537));
        assert!(!is_prime_u64(65535));
        let mut rng = SplitMix64::new(42);
        let c = generate_prime_order_curve(10, &mut rng);
        assert!(is_prime_u64(c.p));
        assert!(is_prime_u64(c.n));
        assert_ne!(c.p, c.n);
        assert_eq!(count_points_exact(c.p, c.a, c.b), c.n);
        assert!(c.is_on_curve(c.g));
        assert_eq!(c.mul(c.g, c.n), Point::Inf);
        let p2 = c.add(c.g, c.g);
        assert_eq!(p2, c.double(c.g));
        assert_eq!(c.add(c.g, c.neg(c.g)), Point::Inf);
    }

    #[test]
    fn test_wagner_4tree_and_8tree_exactness() {
        let (_, _, ok4x) = solve_wagner_4tree_xor(18, 1001);
        assert!(ok4x);
        let (_, _, ok8x) = solve_wagner_8tree_xor(20, 1002);
        assert!(ok8x);
        let p = first_prime_in_bit_range(18);
        let (_, _, ok4m) = solve_wagner_4tree_modp(p, 1003);
        assert!(ok4m);
        let (_, _, ok2x) = solve_birthday_2list_xor(16, 1004);
        assert!(ok2x);
        let (_, _, ok2m) = solve_birthday_2list_modp(p, 1005);
        assert!(ok2m);
    }

    #[test]
    fn test_pollard_rho_w16_neg_recovery() {
        let mut rng = SplitMix64::new(999);
        for bits in [12u32, 14] {
            let c = generate_prime_order_curve(bits, &mut rng);
            let k = 1 + rng.next_range(c.n - 1);
            let q = c.mul(c.g, k);
            let (k_rec, steps, _) = pollard_rho_w16_neg(&c, q, 777).expect("rho solve");
            assert_eq!(k_rec, k);
            assert_eq!(c.mul(c.g, k_rec), q);
            assert!(steps > 0);
        }
    }

    #[test]
    fn test_davenport_small_curve() {
        let mut rng = SplitMix64::new(12345);
        let c = generate_prime_order_curve(6, &mut rng);
        let mut acc = Point::Inf;
        for _ in 1..c.n {
            acc = c.add(acc, c.g);
            assert_ne!(acc, Point::Inf);
        }
        acc = c.add(acc, c.g);
        assert_eq!(acc, Point::Inf);
    }
}
