#![forbid(unsafe_code)]

use prime_fiber_product::{
    build_exact_dlog_table, fit_power_law_ops30, generate_corpus, run_panel1_for_pair,
    run_panel2_for_pair, run_panel3_for_pair, AuxFamily, Panel1PairResult, Panel2PairResult,
    Panel3PairResult, SeedsConfig, SplitMix64,
};
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn fmt_f64(v: f64) -> String {
    if v.is_finite() {
        format!("{v:.8}")
    } else {
        "0.0".to_string()
    }
}

fn json_escape(s: &str) -> String {
    s.replace('\\', "\\\\").replace('"', "\\\"")
}

fn write_results_json(
    out_path: &Path,
    cfg: &SeedsConfig,
    wall_s: f64,
    p1_list: &[Panel1PairResult],
    p2_list: &[Panel2PairResult],
    p3_list: &[Panel3PairResult],
) {
    // Aggregate summaries
    let total_pairs = p1_list.len();
    let anomalous_pairs = p1_list.iter().filter(|r| r.family == "anomalous").count();
    let supersingular_pairs = p1_list.iter().filter(|r| r.family == "supersingular").count();
    let kani_rosen_exact_count = p1_list.iter().filter(|r| r.kani_rosen_exact).count();
    let exhaustive_enum_count = p1_list.iter().filter(|r| r.exhaustive_enum_verified).count();
    let gcd_one_count = p1_list.iter().filter(|r| r.gcd_f1_f2_is_one).count();
    let mean_shared_density =
        p1_list.iter().map(|r| r.shared_x_density).sum::<f64>() / (total_pairs as f64);
    let min_shared_density = p1_list
        .iter()
        .map(|r| r.shared_x_density)
        .fold(f64::INFINITY, f64::min);
    let max_shared_density = p1_list
        .iter()
        .map(|r| r.shared_x_density)
        .fold(f64::NEG_INFINITY, f64::max);

    let total_shared_points_audited: usize = p2_list.iter().map(|r| r.sample_size).sum();
    let total_oracle_verified: usize = p2_list.iter().map(|r| r.oracle_verified).sum();
    let mut all_abs_z = Vec::new();
    for r in p2_list {
        for ms in &r.mi_stats {
            all_abs_z.push(ms.z_score.abs());
        }
    }
    let mean_abs_z = all_abs_z.iter().sum::<f64>() / (all_abs_z.len().max(1) as f64);
    let max_abs_z = all_abs_z.iter().copied().fold(0.0f64, f64::max);
    let max_abs_pearson = p2_list
        .iter()
        .map(|r| r.pearson_r.abs())
        .fold(0.0f64, f64::max);
    let max_circular_corr = p2_list
        .iter()
        .map(|r| r.circular_corr)
        .fold(0.0f64, f64::max);

    let total_aux_rels: usize = p2_list.iter().map(|r| r.aux_rels_harvested).sum();
    let total_aux_hits: usize = p2_list.iter().map(|r| r.aux_rels_transferred_e).sum();
    let total_aux_expected_4n: f64 = p2_list.iter().map(|r| r.aux_rel_expected_hits_4n).sum();
    let total_aux_expected_vieta_8n: f64 = p2_list
        .iter()
        .map(|r| r.aux_rel_expected_hits_vieta_8n)
        .sum();
    let total_vieta_ctrl_tested: usize = p2_list.iter().map(|r| r.vieta_qr_ctrl_tested).sum();
    let total_vieta_ctrl_hits: usize = p2_list.iter().map(|r| r.vieta_qr_ctrl_hits).sum();
    let aux_obs_over_exp_4n = (total_aux_hits as f64) / total_aux_expected_4n.max(1e-9);
    let aux_obs_over_exp_vieta_8n =
        (total_aux_hits as f64) / total_aux_expected_vieta_8n.max(1e-9);
    let aux_obs_over_vieta_ctrl =
        (total_aux_hits as f64) / (total_vieta_ctrl_hits.max(1) as f64);

    let total_jach_divs: usize = p2_list.iter().map(|r| r.jac_h_divisors_harvested).sum();
    let total_jach_hits: usize = p2_list.iter().map(|r| r.jac_h_transferred_e).sum();
    let total_jach_expected: f64 = p2_list.iter().map(|r| r.jac_h_expected_hits).sum();
    let jach_obs_over_exp = (total_jach_hits as f64) / total_jach_expected.max(1e-9);

    let pos_same_x_min_rate = p2_list
        .iter()
        .map(|r| r.pos_iso_same_x.transfer_rate)
        .fold(f64::INFINITY, f64::min);
    let pos_same_x_min_z = p2_list
        .iter()
        .map(|r| r.pos_iso_same_x.mi_m8_z)
        .fold(f64::INFINITY, f64::min);
    let pos_weier_min_rate = p2_list
        .iter()
        .map(|r| r.pos_iso_weierstrass_u.transfer_rate)
        .fold(f64::INFINITY, f64::min);
    let pos_weier_min_z = p2_list
        .iter()
        .map(|r| r.pos_iso_weierstrass_u.mi_m8_z)
        .fold(f64::INFINITY, f64::min);

    let mean_m1_ratio =
        p3_list.iter().map(|r| r.m1_hit_ratio_c_over_e).sum::<f64>() / (total_pairs as f64);
    let mean_m2_ratio =
        p3_list.iter().map(|r| r.m2_hit_ratio_c_over_e).sum::<f64>() / (total_pairs as f64);
    let mean_m3_ratio =
        p3_list.iter().map(|r| r.m3_hit_ratio_c_over_e).sum::<f64>() / (total_pairs as f64);
    let mean_e2e_tpr_ratio = p3_list
        .iter()
        .map(|r| r.e2e_trials_per_rel_ratio_c_over_e)
        .sum::<f64>()
        / (total_pairs as f64);
    let e2e_c_slower_ops_count = p3_list
        .iter()
        .filter(|r| r.e2e_c_total_ops > r.e2e_e_total_ops)
        .count();
    let e2e_c_more_trials_count = p3_list
        .iter()
        .filter(|r| r.e2e_c_trials > r.e2e_e_trials)
        .count();

    let total_rho_targets: usize = p3_list.iter().map(|r| r.rho_targets).sum();
    let total_rho_verified: usize = p3_list.iter().map(|r| r.rho_verified).sum();
    let total_rho_restarts: usize = p3_list.iter().map(|r| r.rho_restarts).sum();
    let mean_rho_s = p3_list.iter().map(|r| r.rho_s).sum::<f64>() / (total_pairs as f64);
    let mean_rho_s_16_18 = {
        let hi: Vec<f64> = p3_list
            .iter()
            .filter(|r| r.bits >= 16)
            .map(|r| r.rho_s)
            .collect();
        hi.iter().sum::<f64>() / (hi.len().max(1) as f64)
    };

    let ns_f64: Vec<f64> = p3_list.iter().map(|r| r.n_target as f64).collect();
    let rho_ops_f64: Vec<f64> = p3_list.iter().map(|r| r.rho_mean_ops).collect();
    let e2e_e_ops_f64: Vec<f64> = p3_list.iter().map(|r| r.e2e_e_total_ops as f64).collect();
    let e2e_c_ops_f64: Vec<f64> = p3_list.iter().map(|r| r.e2e_c_total_ops as f64).collect();
    let (rho_slope, rho_ops30) = fit_power_law_ops30(&ns_f64, &rho_ops_f64);
    let (e2e_e_slope, e2e_e_ops30) = fit_power_law_ops30(&ns_f64, &e2e_e_ops_f64);
    let (e2e_c_slope, e2e_c_ops30) = fit_power_law_ops30(&ns_f64, &e2e_c_ops_f64);

    let mut out = String::with_capacity(1 << 18);
    out.push_str("{\n");
    out.push_str(&format!(
        "  \"study_id\": \"{}\",\n",
        json_escape(&cfg.study_id)
    ));
    out.push_str(&format!("  \"master_seed\": {},\n", cfg.master_seed));
    out.push_str(&format!("  \"wall_s\": {},\n", fmt_f64(wall_s)));

    // Panel 1 Summary
    out.push_str("  \"panel1_summary\": {\n");
    out.push_str(&format!("    \"total_pairs\": {total_pairs},\n"));
    out.push_str(&format!("    \"anomalous_pairs\": {anomalous_pairs},\n"));
    out.push_str(&format!("    \"supersingular_pairs\": {supersingular_pairs},\n"));
    out.push_str(&format!("    \"gcd_one_count\": {gcd_one_count},\n"));
    out.push_str(&format!("    \"kani_rosen_exact_count\": {kani_rosen_exact_count},\n"));
    out.push_str(&format!("    \"exhaustive_enum_12_15b_count\": {exhaustive_enum_count},\n"));
    out.push_str(&format!(
        "    \"mean_shared_x_density\": {},\n",
        fmt_f64(mean_shared_density)
    ));
    out.push_str(&format!(
        "    \"min_shared_x_density\": {},\n",
        fmt_f64(min_shared_density)
    ));
    out.push_str(&format!(
        "    \"max_shared_x_density\": {},\n",
        fmt_f64(max_shared_density)
    ));
    out.push_str(&format!("    \"oracle_queries_total\": {total_shared_points_audited},\n"));
    out.push_str(&format!("    \"oracle_verified_total\": {total_oracle_verified}\n"));
    out.push_str("  },\n");

    // Panel 2 Summary
    out.push_str("  \"panel2_summary\": {\n");
    out.push_str(&format!(
        "    \"total_shared_x_points_audited\": {total_shared_points_audited},\n"
    ));
    out.push_str(&format!("    \"total_oracle_verified\": {total_oracle_verified},\n"));
    out.push_str(&format!("    \"mean_abs_mi_z\": {},\n", fmt_f64(mean_abs_z)));
    out.push_str(&format!("    \"max_abs_mi_z\": {},\n", fmt_f64(max_abs_z)));
    out.push_str(&format!(
        "    \"max_abs_pearson_r\": {},\n",
        fmt_f64(max_abs_pearson)
    ));
    out.push_str(&format!(
        "    \"max_circular_corr\": {},\n",
        fmt_f64(max_circular_corr)
    ));
    out.push_str(&format!("    \"total_aux_relations_harvested\": {total_aux_rels},\n"));
    out.push_str(&format!("    \"total_aux_relations_transferred\": {total_aux_hits},\n"));
    out.push_str(&format!(
        "    \"total_aux_relations_expected_4n\": {},\n",
        fmt_f64(total_aux_expected_4n)
    ));
    out.push_str(&format!(
        "    \"total_aux_relations_expected_vieta_8n\": {},\n",
        fmt_f64(total_aux_expected_vieta_8n)
    ));
    out.push_str(&format!(
        "    \"aux_transfer_obs_over_exp_4n\": {},\n",
        fmt_f64(aux_obs_over_exp_4n)
    ));
    out.push_str(&format!(
        "    \"aux_transfer_obs_over_exp_vieta_8n\": {},\n",
        fmt_f64(aux_obs_over_exp_vieta_8n)
    ));
    out.push_str(&format!("    \"total_vieta_qr_ctrl_tested\": {total_vieta_ctrl_tested},\n"));
    out.push_str(&format!("    \"total_vieta_qr_ctrl_hits\": {total_vieta_ctrl_hits},\n"));
    out.push_str(&format!(
        "    \"aux_transfer_obs_over_vieta_ctrl\": {},\n",
        fmt_f64(aux_obs_over_vieta_ctrl)
    ));
    out.push_str(&format!("    \"total_jac_h_divisors_harvested\": {total_jach_divs},\n"));
    out.push_str(&format!("    \"total_jac_h_divisors_transferred\": {total_jach_hits},\n"));
    out.push_str(&format!(
        "    \"total_jac_h_divisors_expected\": {},\n",
        fmt_f64(total_jach_expected)
    ));
    out.push_str(&format!(
        "    \"jac_h_transfer_obs_over_exp\": {},\n",
        fmt_f64(jach_obs_over_exp)
    ));
    out.push_str(&format!(
        "    \"pos_iso_same_x_min_transfer_rate\": {},\n",
        fmt_f64(pos_same_x_min_rate)
    ));
    out.push_str(&format!(
        "    \"pos_iso_same_x_min_mi_m8_z\": {},\n",
        fmt_f64(pos_same_x_min_z)
    ));
    out.push_str(&format!(
        "    \"pos_iso_weierstrass_u_min_transfer_rate\": {},\n",
        fmt_f64(pos_weier_min_rate)
    ));
    out.push_str(&format!(
        "    \"pos_iso_weierstrass_u_min_mi_m8_z\": {}\n",
        fmt_f64(pos_weier_min_z)
    ));
    out.push_str("  },\n");

    // Panel 3 Summary
    out.push_str("  \"panel3_summary\": {\n");
    out.push_str(&format!(
        "    \"mean_m1_hit_ratio_c_over_e\": {},\n",
        fmt_f64(mean_m1_ratio)
    ));
    out.push_str(&format!(
        "    \"mean_m2_hit_ratio_c_over_e\": {},\n",
        fmt_f64(mean_m2_ratio)
    ));
    out.push_str(&format!(
        "    \"mean_m3_hit_ratio_c_over_e\": {},\n",
        fmt_f64(mean_m3_ratio)
    ));
    out.push_str(&format!(
        "    \"mean_e2e_trials_per_rel_ratio_c_over_e\": {},\n",
        fmt_f64(mean_e2e_tpr_ratio)
    ));
    out.push_str(&format!(
        "    \"e2e_c_slower_ops_pairs\": {e2e_c_slower_ops_count},\n"
    ));
    out.push_str(&format!(
        "    \"e2e_c_more_trials_pairs\": {e2e_c_more_trials_count},\n"
    ));
    out.push_str(&format!("    \"total_rho_targets\": {total_rho_targets},\n"));
    out.push_str(&format!("    \"total_rho_verified\": {total_rho_verified},\n"));
    out.push_str(&format!("    \"total_rho_restarts\": {total_rho_restarts},\n"));
    out.push_str(&format!("    \"mean_rho_s_all\": {},\n", fmt_f64(mean_rho_s)));
    out.push_str(&format!(
        "    \"mean_rho_s_16_18b\": {},\n",
        fmt_f64(mean_rho_s_16_18)
    ));
    out.push_str(&format!("    \"rho_log_slope\": {},\n", fmt_f64(rho_slope)));
    out.push_str(&format!("    \"rho_ops30\": {},\n", fmt_f64(rho_ops30)));
    out.push_str(&format!("    \"e2e_e_log_slope\": {},\n", fmt_f64(e2e_e_slope)));
    out.push_str(&format!("    \"e2e_e_ops30\": {},\n", fmt_f64(e2e_e_ops30)));
    out.push_str(&format!("    \"e2e_c_log_slope\": {},\n", fmt_f64(e2e_c_slope)));
    out.push_str(&format!("    \"e2e_c_ops30\": {}\n", fmt_f64(e2e_c_ops30)));
    out.push_str("  },\n");

    // Per-pair Panel 1 records
    out.push_str("  \"panel1_pairs\": [\n");
    for (idx, r) in p1_list.iter().enumerate() {
        let comma = if idx + 1 < p1_list.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"pair_id\": {}, \"family\": \"{}\", \"bits\": {}, \"p\": {}, \"a1\": {}, \"b1\": {}, \"n_target\": {}, \"a2\": {}, \"b2\": {}, \"n_aux\": {}, \"aux_cyclic_order\": {}, \"e_proj\": {}, \"e_aux_proj\": {}, \"h_proj\": {}, \"c_proj\": {}, \"kani_rosen_exact\": {}, \"exhaustive_enum_verified\": {}, \"shared_x_count\": {}, \"shared_x_density\": {}, \"oracle_queries\": {}, \"oracle_verified\": {}}}{}\n",
            r.pair_id,
            r.family,
            r.bits,
            r.p,
            r.a1,
            r.b1,
            r.n_target,
            r.a2,
            r.b2,
            r.n_aux,
            r.aux_cyclic_order,
            r.e_proj,
            r.e_aux_proj,
            r.h_proj,
            r.c_proj,
            r.kani_rosen_exact,
            r.exhaustive_enum_verified,
            r.shared_x_count,
            fmt_f64(r.shared_x_density),
            r.oracle_queries,
            r.oracle_verified,
            comma
        ));
    }
    out.push_str("  ],\n");

    // Per-pair Panel 2 records
    out.push_str("  \"panel2_pairs\": [\n");
    for (idx, r) in p2_list.iter().enumerate() {
        let comma = if idx + 1 < p2_list.len() { "," } else { "" };
        let mi_json: Vec<String> = r
            .mi_stats
            .iter()
            .map(|m| {
                format!(
                    "{{\"m\": {}, \"mi_bits\": {}, \"null_mean\": {}, \"z\": {}}}",
                    m.modulus,
                    fmt_f64(m.mi_bits),
                    fmt_f64(m.null_mean),
                    fmt_f64(m.z_score)
                )
            })
            .collect();
        out.push_str(&format!(
            "    {{\"pair_id\": {}, \"family\": \"{}\", \"bits\": {}, \"n_target\": {}, \"sample_size\": {}, \"oracle_verified\": {}, \"mi\": [{}], \"pearson_r\": {}, \"circular_corr\": {}, \"aux_rels\": {}, \"aux_hits\": {}, \"aux_exp_4n\": {}, \"aux_exp_vieta_8n\": {}, \"vieta_ctrl_hits\": {}, \"jac_h_divs\": {}, \"jac_h_hits\": {}, \"jac_h_exp\": {}, \"pos_same_x_rate\": {}, \"pos_same_x_z8\": {}, \"pos_weier_rate\": {}, \"pos_weier_z8\": {}}}{}\n",
            r.pair_id,
            r.family,
            r.bits,
            r.n_target,
            r.sample_size,
            r.oracle_verified,
            mi_json.join(", "),
            fmt_f64(r.pearson_r),
            fmt_f64(r.circular_corr),
            r.aux_rels_harvested,
            r.aux_rels_transferred_e,
            fmt_f64(r.aux_rel_expected_hits_4n),
            fmt_f64(r.aux_rel_expected_hits_vieta_8n),
            r.vieta_qr_ctrl_hits,
            r.jac_h_divisors_harvested,
            r.jac_h_transferred_e,
            fmt_f64(r.jac_h_expected_hits),
            fmt_f64(r.pos_iso_same_x.transfer_rate),
            fmt_f64(r.pos_iso_same_x.mi_m8_z),
            fmt_f64(r.pos_iso_weierstrass_u.transfer_rate),
            fmt_f64(r.pos_iso_weierstrass_u.mi_m8_z),
            comma
        ));
    }
    out.push_str("  ],\n");

    // Per-pair Panel 3 records
    out.push_str("  \"panel3_pairs\": [\n");
    for (idx, r) in p3_list.iter().enumerate() {
        let comma = if idx + 1 < p3_list.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"pair_id\": {}, \"family\": \"{}\", \"bits\": {}, \"n_target\": {}, \"fb_e_l1\": {}, \"fb_c_l1\": {}, \"m1_ratio\": {}, \"m2_ratio\": {}, \"m3_ratio\": {}, \"e2e_fb_e\": {}, \"e2e_fb_c\": {}, \"e2e_e_rels\": {}, \"e2e_c_rels\": {}, \"e2e_e_trials\": {}, \"e2e_c_trials\": {}, \"e2e_e_ops\": {}, \"e2e_c_ops\": {}, \"e2e_e_ms\": {}, \"e2e_c_ms\": {}, \"tpr_ratio\": {}, \"rho_targets\": {}, \"rho_verified\": {}, \"rho_mean_ops\": {}, \"rho_s\": {}, \"rho_ms\": {}, \"rho_restarts\": {}}}{}\n",
            r.pair_id,
            r.family,
            r.bits,
            r.n_target,
            r.fb_e_size_l1,
            r.fb_c_size_l1,
            fmt_f64(r.m1_hit_ratio_c_over_e),
            fmt_f64(r.m2_hit_ratio_c_over_e),
            fmt_f64(r.m3_hit_ratio_c_over_e),
            r.e2e_fb_e_size,
            r.e2e_fb_c_size,
            r.e2e_e_rels,
            r.e2e_c_rels,
            r.e2e_e_trials,
            r.e2e_c_trials,
            r.e2e_e_total_ops,
            r.e2e_c_total_ops,
            fmt_f64(r.e2e_e_wall_ms),
            fmt_f64(r.e2e_c_wall_ms),
            fmt_f64(r.e2e_trials_per_rel_ratio_c_over_e),
            r.rho_targets,
            r.rho_verified,
            fmt_f64(r.rho_mean_ops),
            fmt_f64(r.rho_s),
            fmt_f64(r.rho_wall_ms),
            r.rho_restarts,
            comma
        ));
    }
    out.push_str("  ]\n");
    out.push_str("}\n");

    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("create output directory");
    }
    fs::write(out_path, out).expect("write results.json");
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path: Option<String> = None;
    let mut out_path = String::from("out/results.json");
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" if i + 1 < args.len() => {
                seeds_path = Some(args[i + 1].clone());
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

    let cfg = match seeds_path {
        Some(path) => {
            let txt = fs::read_to_string(&path).expect("read SEEDS.json");
            SeedsConfig::from_json_str(&txt)
        }
        None => SeedsConfig::default(),
    };

    let t_start = Instant::now();
    let corpus = generate_corpus(&cfg);
    assert_eq!(corpus.len(), 32);
    assert_eq!(
        corpus.iter().filter(|c| c.family == AuxFamily::Anomalous).count(),
        16
    );
    assert_eq!(
        corpus.iter().filter(|c| c.family == AuxFamily::Supersingular).count(),
        16
    );

    let mut rng_sample = SplitMix64::new(cfg.panel2_shared_x_sample);
    let mut rng_mi = SplitMix64::new(cfg.panel2_mi_perm_null);
    let mut rng_rel = SplitMix64::new(cfg.panel2_aux_rel_harvest);
    let mut rng_jach = SplitMix64::new(cfg.panel2_jac_h_harvest);
    let mut rng_pos = SplitMix64::new(cfg.panel2_pos_control);
    let mut rng_sieve = SplitMix64::new(cfg.panel3_sieve_trials);
    let mut rng_rho_tgt = SplitMix64::new(cfg.panel3_rho_targets);
    let mut rng_rho_walk = SplitMix64::new(cfg.panel3_rho_walks);

    let mut p1_results = Vec::with_capacity(corpus.len());
    let mut p2_results = Vec::with_capacity(corpus.len());
    let mut p3_results = Vec::with_capacity(corpus.len());

    for pair in &corpus {
        let (mut p1, shared) = run_panel1_for_pair(pair);
        let dlog_e_table = build_exact_dlog_table(pair.e_target, pair.gen_target, pair.n_target);
        let p2 = run_panel2_for_pair(
            pair,
            &shared,
            &dlog_e_table,
            &cfg,
            &mut rng_sample,
            &mut rng_mi,
            &mut rng_rel,
            &mut rng_jach,
            &mut rng_pos,
        );
        p1.oracle_queries = p2.sample_size;
        p1.oracle_verified = p2.oracle_verified;
        let p3 = run_panel3_for_pair(
            pair,
            &shared,
            &dlog_e_table,
            &cfg,
            &mut rng_sieve,
            &mut rng_rho_tgt,
            &mut rng_rho_walk,
        );
        p1_results.push(p1);
        p2_results.push(p2);
        p3_results.push(p3);
    }

    let wall_s = t_start.elapsed().as_secs_f64();
    write_results_json(
        Path::new(&out_path),
        &cfg,
        wall_s,
        &p1_results,
        &p2_results,
        &p3_results,
    );
    println!(
        "Wave 51B completed 32 pairs in {wall_s:.3}s -> {out_path}"
    );
}
