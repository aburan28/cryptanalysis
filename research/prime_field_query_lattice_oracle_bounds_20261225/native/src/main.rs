#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use query_lattice_oracle_bounds::{run_panel1a, run_panel1b, run_panel2};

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

    let t_start = Instant::now();

    // Panel 1A (frozen SEEDS.json parameters)
    let p1a = run_panel1a(
        &[12, 14, 16, 18],
        &[12, 14, 16, 18, 20],
        12,
        16,
        2026122501,
        2026122502,
    );

    // Panel 1B (frozen SEEDS.json parameters)
    let p1b = run_panel1b(
        &[14, 16, 18, 20],
        &[1, 2, 4, 8, 16, 32],
        16,
        256,
        2026122510,
    );

    // Panel 2 (frozen SEEDS.json parameters)
    let betas = [
        ("1/5", 0.20),
        ("1/4", 0.25),
        ("1/3", 1.0 / 3.0),
        ("2/5", 0.40),
    ];
    let p2 = run_panel2(
        &[14, 16, 18, 20, 22],
        &[2, 3, 4],
        &betas,
        32,
        0.20,
        0.22,
        0.99,
        20_000,
        4,
        8,
        16_384,
        16,
        2026122520,
        2026122530,
        2026122540,
    );

    let elapsed_s = t_start.elapsed().as_secs_f64();

    // Pre-registered falsifier FALSIFIER-EXOTIC-QUERY-LATTICE-WIN
    let p1a_fail = p1a.total_non_sign_collisions != 0
        || p1a.total_y_unique_ok != p1a.total_exhaustive_curves
        || p1a.total_xsum_unique_ok != p1a.total_exhaustive_curves
        || p1a.total_rho_verified != p1a.total_rho_solves
        || p1a.rho_group_ops_slope < 0.42;

    let p1b_fail = p1b.total_planted_hits != p1b.total_planted
        || p1b.total_collision_verified != p1b.total_collision_solves
        || p1b.min_dl_work_ratio_vs_d1 < 0.90
        || p1b.max_direct_hit_rate_minus_bound > 0.01;

    let p2_fail = p2.total_coppersmith_recovered != p2.total_coppersmith_instances
        || p2.total_rho_verified != p2.total_rho_instances
        || p2.total_short_vec_excess != 0
        || p2.m2_sa13c_slope <= 0.50
        || p2.m3_charged_slope <= 0.50
        || p2.m4_charged_slope <= 0.50
        || p2.min_lattice_slope_minus_rho <= 0.0;

    let falsifier_triggered = p1a_fail || p1b_fail || p2_fail;

    // Emit clean structured JSON
    let mut json = String::with_capacity(64 * 1024);
    json.push_str("{\n");
    json.push_str("  \"experiment\": \"QUERY-LATTICE-ORACLE-BOUNDS-20261225\",\n");
    json.push_str("  \"atlas_leads\": [\"LEAD-EXO-coordinate-revealing-oracles\", \"LEAD-EXO-low-degree-query-lower-bound\", \"LEAD-EXO-lattice-query-lower-bound\"],\n");
    json.push_str("  \"sa_ref\": \"SA-13c\",\n");
    json.push_str(&format!("  \"elapsed_s\": {},\n", fmt_f64(elapsed_s)));
    json.push_str(&format!("  \"falsifier_triggered\": {falsifier_triggered},\n"));

    // Headline scalar metrics for experiment.yaml & otto verify.py
    json.push_str(&format!("  \"panel1a_exhaustive_curves\": {},\n", p1a.total_exhaustive_curves));
    json.push_str(&format!("  \"panel1a_x_only_non_sign_collisions\": {},\n", p1a.total_non_sign_collisions));
    json.push_str(&format!("  \"panel1a_y_unique_ok\": {},\n", p1a.total_y_unique_ok));
    json.push_str(&format!("  \"panel1a_xsum_unique_ok\": {},\n", p1a.total_xsum_unique_ok));
    json.push_str(&format!("  \"panel1a_rho_solves\": {},\n", p1a.total_rho_solves));
    json.push_str(&format!("  \"panel1a_rho_verified\": {},\n", p1a.total_rho_verified));
    json.push_str(&format!("  \"panel1a_rho_group_ops_slope\": {},\n", fmt_f64(p1a.rho_group_ops_slope)));
    json.push_str(&format!("  \"panel1a_rho_group_ops_r2\": {},\n", fmt_f64(p1a.rho_group_ops_r2)));
    json.push_str(&format!("  \"panel1a_rho_ops30_slope\": {},\n", fmt_f64(p1a.rho_ops30_slope)));
    json.push_str(&format!("  \"panel1a_rho_ops30_r2\": {},\n", fmt_f64(p1a.rho_ops30_r2)));

    json.push_str(&format!("  \"panel1b_total_planted\": {},\n", p1b.total_planted));
    json.push_str(&format!("  \"panel1b_total_planted_hits\": {},\n", p1b.total_planted_hits));
    json.push_str(&format!("  \"panel1b_total_direct_queries\": {},\n", p1b.total_direct_queries));
    json.push_str(&format!("  \"panel1b_total_direct_hits\": {},\n", p1b.total_direct_hits));
    json.push_str(&format!("  \"panel1b_max_direct_excess\": {},\n", fmt_f64(p1b.max_direct_hit_rate_minus_bound)));
    json.push_str(&format!("  \"panel1b_total_collision_solves\": {},\n", p1b.total_collision_solves));
    json.push_str(&format!("  \"panel1b_total_collision_verified\": {},\n", p1b.total_collision_verified));
    json.push_str(&format!("  \"panel1b_min_dl_work_ratio_vs_d1\": {},\n", fmt_f64(p1b.min_dl_work_ratio_vs_d1)));
    json.push_str(&format!("  \"panel1b_max_dl_work_ratio_vs_d1\": {},\n", fmt_f64(p1b.max_dl_work_ratio_vs_d1)));
    json.push_str(&format!("  \"panel1b_dl_work_d_exponent_at_20b\": {},\n", fmt_f64(p1b.dl_work_d_exponent_at_20b)));
    json.push_str(&format!("  \"panel1b_query_count_d_exponent_at_20b\": {},\n", fmt_f64(p1b.query_count_d_exponent_at_20b)));

    json.push_str(&format!("  \"panel2_coppersmith_instances\": {},\n", p2.total_coppersmith_instances));
    json.push_str(&format!("  \"panel2_coppersmith_recovered\": {},\n", p2.total_coppersmith_recovered));
    json.push_str(&format!("  \"panel2_coppersmith_recovery_rate\": {},\n", fmt_f64(p2.coppersmith_recovery_rate)));
    json.push_str(&format!("  \"panel2_blind_reductions\": {},\n", p2.total_blind_reductions));
    json.push_str(&format!("  \"panel2_short_vec_excess\": {},\n", p2.total_short_vec_excess));
    json.push_str(&format!("  \"panel2_rho_instances\": {},\n", p2.total_rho_instances));
    json.push_str(&format!("  \"panel2_rho_verified\": {},\n", p2.total_rho_verified));
    json.push_str(&format!("  \"panel2_m2_sa13c_slope\": {},\n", fmt_f64(p2.m2_sa13c_slope)));
    json.push_str(&format!("  \"panel2_m2_sa13c_r2\": {},\n", fmt_f64(p2.m2_sa13c_r2)));
    json.push_str(&format!("  \"panel2_m3_charged_slope\": {},\n", fmt_f64(p2.m3_charged_slope)));
    json.push_str(&format!("  \"panel2_m3_charged_r2\": {},\n", fmt_f64(p2.m3_charged_r2)));
    json.push_str(&format!("  \"panel2_m4_charged_slope\": {},\n", fmt_f64(p2.m4_charged_slope)));
    json.push_str(&format!("  \"panel2_m4_charged_r2\": {},\n", fmt_f64(p2.m4_charged_r2)));
    json.push_str(&format!("  \"panel2_rho_slope\": {},\n", fmt_f64(p2.rho_slope)));
    json.push_str(&format!("  \"panel2_rho_r2\": {},\n", fmt_f64(p2.rho_r2)));
    json.push_str(&format!("  \"panel2_min_lattice_slope_minus_rho\": {},\n", fmt_f64(p2.min_lattice_slope_minus_rho)));

    let total_verified_events = p1a.total_exhaustive_curves
        + p1a.total_rho_verified
        + p1b.total_planted_hits
        + p1b.total_collision_verified
        + p2.total_coppersmith_recovered
        + p2.total_blind_reductions
        + p2.total_rho_verified;
    json.push_str(&format!("  \"total_verified_audit_events\": {total_verified_events},\n"));

    // Panel 1A rows
    json.push_str("  \"panel1a_rows\": [\n");
    for (idx, r) in p1a.rows.iter().enumerate() {
        let comma = if idx + 1 < p1a.rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"bits\": {}, \"n_curves\": {}, \"exhaustive_checked\": {}, \"mean_p\": {}, \"mean_n\": {}, \"exact_2x_preimage_ok\": {}, \"non_sign_collisions\": {}, \"exact_y_unique_ok\": {}, \"exact_xsum_unique_ok\": {}, \"rho_verified\": {}, \"mean_rho_group_ops\": {}, \"mean_rho_ops30\": {}, \"mean_rho_wall_ms\": {}, \"mean_sqrt_n\": {}}}{comma}\n",
            r.bits,
            r.n_curves,
            r.exhaustive_checked,
            fmt_f64(r.mean_p),
            fmt_f64(r.mean_n),
            r.exact_2x_preimage_ok,
            r.non_sign_collisions,
            r.exact_y_unique_ok,
            r.exact_xsum_unique_ok,
            r.rho_verified,
            fmt_f64(r.mean_rho_group_ops),
            fmt_f64(r.mean_rho_ops30),
            fmt_f64(r.mean_rho_wall_ms),
            fmt_f64(r.mean_sqrt_n),
        ));
    }
    json.push_str("  ],\n");

    // Panel 1B rows
    json.push_str("  \"panel1b_rows\": [\n");
    for (idx, r) in p1b.rows.iter().enumerate() {
        let comma = if idx + 1 < p1b.rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"bits\": {}, \"degree_d\": {}, \"instances\": {}, \"mean_n\": {}, \"planted_hits\": {}, \"direct_total_queries\": {}, \"direct_hits\": {}, \"direct_empirical_hit_rate\": {}, \"direct_bezout_bound_d_over_p\": {}, \"collision_verified\": {}, \"mean_collision_queries\": {}, \"mean_dl_charged_work\": {}, \"dl_work_ratio_vs_d1\": {}, \"dl_work_over_sqrt_nd\": {}}}{comma}\n",
            r.bits,
            r.degree_d,
            r.instances,
            fmt_f64(r.mean_n),
            r.planted_hits,
            r.direct_total_queries,
            r.direct_hits,
            fmt_f64(r.direct_empirical_hit_rate),
            fmt_f64(r.direct_bezout_bound_d_over_p),
            r.collision_verified,
            fmt_f64(r.mean_collision_queries),
            fmt_f64(r.mean_dl_charged_work),
            fmt_f64(r.dl_work_ratio_vs_d1),
            fmt_f64(r.dl_work_over_sqrt_nd),
        ));
    }
    json.push_str("  ],\n");

    // Panel 2 Coppersmith rows
    json.push_str("  \"panel2_coppersmith_rows\": [\n");
    for (idx, r) in p2.coppersmith_rows.iter().enumerate() {
        let comma = if idx + 1 < p2.coppersmith_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"bits\": {}, \"instances\": {}, \"recovered\": {}, \"recovery_rate\": {}, \"mean_hg_ratio\": {}, \"mean_gamma1\": {}, \"mean_lll_swaps\": {}}}{comma}\n",
            r.bits,
            r.instances,
            r.recovered,
            fmt_f64(r.recovery_rate),
            fmt_f64(r.mean_hg_ratio),
            fmt_f64(r.mean_gamma1),
            fmt_f64(r.mean_lll_swaps),
        ));
    }
    json.push_str("  ],\n");

    // Panel 2 Blind lattice rows
    json.push_str("  \"panel2_blind_rows\": [\n");
    for (idx, r) in p2.blind_rows.iter().enumerate() {
        let comma = if idx + 1 < p2.blind_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"bits\": {}, \"m_arity\": {}, \"beta_label\": \"{}\", \"beta_val\": {}, \"instances\": {}, \"mean_p\": {}, \"mean_b\": {}, \"mean_gamma1\": {}, \"min_gamma1\": {}, \"short_vec_excess_count\": {}, \"empirical_fb_hit_count\": {}, \"empirical_fb_hit_rate\": {}, \"theo_ordered_fb_prob\": {:.6e}, \"theo_unordered_fb_prob\": {:.6e}, \"mean_lll_swaps\": {}, \"sa13c_charged_work\": {}}}{comma}\n",
            r.bits,
            r.m_arity,
            r.beta_label,
            fmt_f64(r.beta_val),
            r.instances,
            fmt_f64(r.mean_p),
            fmt_f64(r.mean_b),
            fmt_f64(r.mean_gamma1),
            fmt_f64(r.min_gamma1),
            r.short_vec_excess_count,
            r.empirical_fb_hit_count,
            fmt_f64(r.empirical_fb_hit_rate),
            r.theo_ordered_fb_prob,
            r.theo_unordered_fb_prob,
            fmt_f64(r.mean_lll_swaps),
            fmt_f64(r.sa13c_charged_work),
        ));
    }
    json.push_str("  ],\n");

    // Panel 2 Rho rows
    json.push_str("  \"panel2_rho_rows\": [\n");
    for (idx, r) in p2.rho_rows.iter().enumerate() {
        let comma = if idx + 1 < p2.rho_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"bits\": {}, \"instances\": {}, \"verified\": {}, \"mean_p\": {}, \"mean_n\": {}, \"mean_group_ops\": {}, \"mean_ops30\": {}, \"mean_wall_ms\": {}}}{comma}\n",
            r.bits,
            r.instances,
            r.verified,
            fmt_f64(r.mean_p),
            fmt_f64(r.mean_n),
            fmt_f64(r.mean_group_ops),
            fmt_f64(r.mean_ops30),
            fmt_f64(r.mean_wall_ms),
        ));
    }
    json.push_str("  ]\n");
    json.push_str("}\n");

    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create output directory");
        }
    }
    fs::write(&out_path, json).expect("write measurements.json");

    println!(
        "QUERY-LATTICE-ORACLE-BOUNDS-20261225 completed in {:.3}s | falsifier_triggered={} | P1A: {}/{} ex (0x-coll={}), {}/{} rho (slope={:.4}) | P1B: {}/{} planted, {}/{} col (min_ratio={:.3}x, D-exp={:.3}) | P2: {}/{} Coppersmith, {} blind (excess={}), m2={:.4}, m3={:.4}, m4={:.4} vs rho={:.4}",
        elapsed_s,
        falsifier_triggered,
        p1a.total_exhaustive_curves,
        p1a.total_exhaustive_curves,
        p1a.total_non_sign_collisions,
        p1a.total_rho_verified,
        p1a.total_rho_solves,
        p1a.rho_group_ops_slope,
        p1b.total_planted_hits,
        p1b.total_planted,
        p1b.total_collision_verified,
        p1b.total_collision_solves,
        p1b.min_dl_work_ratio_vs_d1,
        p1b.dl_work_d_exponent_at_20b,
        p2.total_coppersmith_recovered,
        p2.total_coppersmith_instances,
        p2.total_blind_reductions,
        p2.total_short_vec_excess,
        p2.m2_sa13c_slope,
        p2.m3_charged_slope,
        p2.m4_charged_slope,
        p2.rho_slope,
    );
}
