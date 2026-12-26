#![forbid(unsafe_code)]

use prime_wiener_cf_thue_dirichlet::{
    generate_cold_curves, run_panel1, run_panel2, run_panel3, run_panel4, OlsFit, SeedsConfig,
};
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn fmt_ols(o: &OlsFit) -> String {
    format!(
        "{{\"slope\":{:.6},\"intercept\":{:.6},\"ci95_lo\":{:.6},\"ci95_hi\":{:.6},\"r2\":{:.6},\"n\":{}}}",
        o.slope, o.intercept, o.ci95_lo, o.ci95_hi, o.r2, o.n
    )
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
            other => panic!("unknown argument: {other}"),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty(), "--seeds is required");
    assert!(!out_path.is_empty(), "--out is required");

    let t_total = Instant::now();
    let seeds_text = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");
    let cfg = SeedsConfig::from_json_str(&seeds_text);

    let p1 = run_panel1(&cfg);
    let p2 = run_panel2(&cfg);
    let cold_curves = generate_cold_curves(&cfg);
    let p3 = run_panel3(&cfg, &cold_curves);
    let p4 = run_panel4(&cfg, &cold_curves);
    let total_wall_ms = t_total.elapsed().as_secs_f64() * 1000.0;

    let mut p1_rows_json = Vec::with_capacity(p1.rows.len());
    for r in &p1.rows {
        p1_rows_json.push(format!(
            "{{\"index\":{},\"bits\":{},\"m\":{},\"d_small\":{},\"wiener_bound\":{},\"wiener_recovered\":{},\"wiener_cf_steps\":{},\"cliff_d\":{},\"cliff_recovered\":{},\"cliff_cf_steps\":{},\"td_steps\":{},\"td_live_verified\":{},\"speedup_td_over_cf\":{:.2}}}",
            r.index,
            r.bits,
            r.m,
            r.d_small,
            r.wiener_bound,
            r.wiener_recovered,
            r.wiener_cf_steps,
            r.cliff_d,
            r.cliff_recovered,
            r.cliff_cf_steps,
            r.td_steps,
            r.td_live_verified,
            r.speedup_td_over_cf
        ));
    }

    let mut p2_tiers_json = Vec::with_capacity(p2.tiers.len());
    for t in &p2.tiers {
        p2_tiers_json.push(format!(
            "{{\"bits\":{},\"targets\":{},\"bsgs_verified\":{},\"rho_verified\":{},\"mean_bound_b\":{:.3},\"mean_bsgs_ops\":{:.3},\"mean_rho_ops\":{:.3},\"mean_speedup_ops\":{:.3}}}",
            t.bits,
            t.targets,
            t.bsgs_verified,
            t.rho_verified,
            t.mean_bound_b,
            t.mean_bsgs_ops,
            t.mean_rho_ops,
            t.mean_speedup_ops
        ));
    }

    let mut p3_tiers_json = Vec::with_capacity(p3.tiers.len());
    for t in &p3.tiers {
        p3_tiers_json.push(format!(
            "{{\"bits\":{},\"curves\":{},\"keys\":{},\"mean_n\":{:.2},\"mean_sqrt_n\":{:.3},\"mean_norm_radius\":{:.6},\"median_b50\":{:.3},\"median_b50_over_sqrt_n\":{:.6},\"p90_b90_over_sqrt_n\":{:.6},\"n14_box_hits\":{},\"n14_box_rate\":{:.6},\"theoretical_farey_n14_rate\":{:.6}}}",
            t.bits,
            t.curves,
            t.keys,
            t.mean_n,
            t.mean_sqrt_n,
            t.mean_norm_radius,
            t.median_b50,
            t.median_b50_over_sqrt_n,
            t.p90_b90_over_sqrt_n,
            t.n14_box_hits,
            t.n14_box_rate,
            t.theoretical_farey_n14_rate
        ));
    }

    let mut p4_tiers_json = Vec::with_capacity(p4.tiers.len());
    for t in &p4.tiers {
        p4_tiers_json.push(format!(
            "{{\"bits\":{},\"solves\":{},\"rho_verified\":{},\"mean_rho_ops\":{:.3},\"cf_probe_solved\":{},\"rational_bsgs_n14_solved\":{},\"mean_rational_bsgs_n14_ops\":{:.3}}}",
            t.bits,
            t.solves,
            t.rho_verified,
            t.mean_rho_ops,
            t.cf_probe_solved,
            t.rational_bsgs_n14_solved,
            t.mean_rational_bsgs_n14_ops
        ));
    }

    let json = format!(
        "{{\n\
  \"study_id\": \"PRIME-WIENER-CONTINUED-FRACTION-THUE-DIRICHLET-RATIO-EC-20261225\",\n\
  \"expspec_id\": \"EXP-PCON-001\",\n\
  \"master_seed\": {},\n\
  \"total_wall_ms\": {:.3},\n\
  \"panel1_summary\": {{\n\
    \"total_moduli\": {},\n\
    \"wiener_recovered_count\": {},\n\
    \"cliff_recovered_count\": {},\n\
    \"live_td_verified_count\": {},\n\
    \"mean_cf_steps\": {:.4},\n\
    \"max_60b_speedup\": {:.2},\n\
    \"mean_60b_speedup\": {:.2},\n\
    \"wiener_cf_steps_ols\": {},\n\
    \"td_steps_ols\": {},\n\
    \"wall_ms\": {:.3},\n\
    \"rows\": [{}]\n\
  }},\n\
  \"panel2_summary\": {{\n\
    \"total_curves\": {},\n\
    \"total_targets\": {},\n\
    \"bsgs_verified\": {},\n\
    \"rho_verified\": {},\n\
    \"bsgs_ops_ols\": {},\n\
    \"rho_ops_ols\": {},\n\
    \"speedup_22b_mean\": {:.4},\n\
    \"speedup_22b_max\": {:.4},\n\
    \"wall_ms\": {:.3},\n\
    \"tiers\": [{}]\n\
  }},\n\
  \"panel3_summary\": {{\n\
    \"total_curves\": {},\n\
    \"total_cold_keys\": {},\n\
    \"cf_primary_curve_recoveries\": {},\n\
    \"cf_total_convergents_tested\": {},\n\
    \"cf_observed_random_hits\": {},\n\
    \"cf_expected_random_hits\": {:.4},\n\
    \"cf_mean_length\": {:.4},\n\
    \"cf_mean_khinchin_geom\": {:.4},\n\
    \"auc_len_half\": {:.6},\n\
    \"auc_len_parity\": {:.6},\n\
    \"auc_maxa_half\": {:.6},\n\
    \"auc_maxa_parity\": {:.6},\n\
    \"auc_khinchin_half\": {:.6},\n\
    \"auc_khinchin_parity\": {:.6},\n\
    \"mi_bc_len_half_bits\": {:.6},\n\
    \"mi_bc_maxa_half_bits\": {:.6},\n\
    \"mi_bc_khinchin_half_bits\": {:.6},\n\
    \"mi_bc_len_parity_bits\": {:.6},\n\
    \"thue_congruence_verified\": {},\n\
    \"thue_product_bound_verified\": {},\n\
    \"thue_sqrt_bound_verified\": {},\n\
    \"mean_norm_radius\": {:.6},\n\
    \"median_norm_radius\": {:.6},\n\
    \"p90_norm_radius\": {:.6},\n\
    \"total_n14_box_hits\": {},\n\
    \"tier_18b_n14_box_hits\": {},\n\
    \"tier_18b_n14_box_rate\": {:.6},\n\
    \"b50_ols\": {},\n\
    \"b90_ols\": {},\n\
    \"wall_ms\": {:.3},\n\
    \"tiers\": [{}]\n\
  }},\n\
  \"panel4_summary\": {{\n\
    \"total_cold_curves\": {},\n\
    \"total_rho_solves\": {},\n\
    \"rho_verified\": {},\n\
    \"rho_ops_ols\": {},\n\
    \"rho_total_restarts\": {},\n\
    \"cold_cf_probe_solved\": {},\n\
    \"cold_cf_probe_total_convs\": {},\n\
    \"cold_rational_bsgs_n14_solved\": {},\n\
    \"cold_rational_bsgs_n14_total_ops\": {},\n\
    \"wall_ms\": {:.3},\n\
    \"tiers\": [{}]\n\
  }}\n\
}}\n",
        cfg.master_seed,
        total_wall_ms,
        p1.total_moduli,
        p1.wiener_recovered_count,
        p1.cliff_recovered_count,
        p1.live_td_verified_count,
        p1.mean_cf_steps,
        p1.max_60b_speedup,
        p1.mean_60b_speedup,
        fmt_ols(&p1.wiener_cf_steps_ols),
        fmt_ols(&p1.td_steps_ols),
        p1.wall_ms,
        p1_rows_json.join(","),
        p2.total_curves,
        p2.total_targets,
        p2.bsgs_verified,
        p2.rho_verified,
        fmt_ols(&p2.bsgs_ops_ols),
        fmt_ols(&p2.rho_ops_ols),
        p2.speedup_22b_mean,
        p2.speedup_22b_max,
        p2.wall_ms,
        p2_tiers_json.join(","),
        p3.total_curves,
        p3.total_cold_keys,
        p3.cf_primary_curve_recoveries,
        p3.cf_total_convergents_tested,
        p3.cf_observed_random_hits,
        p3.cf_expected_random_hits,
        p3.cf_mean_length,
        p3.cf_mean_khinchin_geom,
        p3.auc_len_half,
        p3.auc_len_parity,
        p3.auc_maxa_half,
        p3.auc_maxa_parity,
        p3.auc_khinchin_half,
        p3.auc_khinchin_parity,
        p3.mi_bc_len_half_bits,
        p3.mi_bc_maxa_half_bits,
        p3.mi_bc_khinchin_half_bits,
        p3.mi_bc_len_parity_bits,
        p3.thue_congruence_verified,
        p3.thue_product_bound_verified,
        p3.thue_sqrt_bound_verified,
        p3.mean_norm_radius,
        p3.median_norm_radius,
        p3.p90_norm_radius,
        p3.total_n14_box_hits,
        p3.tier_18b_n14_box_hits,
        p3.tier_18b_n14_box_rate,
        fmt_ols(&p3.b50_ols),
        fmt_ols(&p3.b90_ols),
        p3.wall_ms,
        p3_tiers_json.join(","),
        p4.total_cold_curves,
        p4.total_rho_solves,
        p4.rho_verified,
        fmt_ols(&p4.rho_ops_ols),
        p4.rho_total_restarts,
        p4.cold_cf_probe_solved,
        p4.cold_cf_probe_total_convs,
        p4.cold_rational_bsgs_n14_solved,
        p4.cold_rational_bsgs_n14_total_ops,
        p4.wall_ms,
        p4_tiers_json.join(",")
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(&out_path, json).expect("failed to write results JSON");

    println!(
        "Wave 93B OK ({:.1} ms): P1 Wiener {}/{} (cliff {}/{}, slope {:.4}, 60b {:.0}x) | P2 RatBSGS {}/{} (slope {:.4} vs rho {:.4}, 22b {:.1}x) | P3 CF rec {}/28, AUC {:.4}, MI_bc {:.6}b, Thue {}/{}, B50/sqrt(N) {:.4} (slope {:.4}) | P4 Rho {}/{} (slope {:.4}), cold CF {}/28, cold RatBSGS {}/28",
        total_wall_ms,
        p1.wiener_recovered_count,
        p1.total_moduli,
        p1.cliff_recovered_count,
        p1.total_moduli,
        p1.wiener_cf_steps_ols.slope,
        p1.mean_60b_speedup,
        p2.bsgs_verified,
        p2.total_targets,
        p2.bsgs_ops_ols.slope,
        p2.rho_ops_ols.slope,
        p2.speedup_22b_mean,
        p3.cf_primary_curve_recoveries,
        p3.auc_len_half,
        p3.mi_bc_len_half_bits,
        p3.thue_sqrt_bound_verified,
        p3.total_cold_keys,
        p3.median_norm_radius,
        p3.b50_ols.slope,
        p4.rho_verified,
        p4.total_rho_solves,
        p4.rho_ops_ols.slope,
        p4.cold_cf_probe_solved,
        p4.cold_rational_bsgs_n14_solved
    );
}
