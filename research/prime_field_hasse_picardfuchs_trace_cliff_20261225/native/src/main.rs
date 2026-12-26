#![forbid(unsafe_code)]

use prime_hasse_pf_cliff::{
    run_panel1a, run_panel1b, run_panel1c, run_panel2, run_panel3, SeedsConfig,
};
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn fmt_f(v: f64) -> String {
    if v.is_finite() {
        format!("{:.6}", v)
    } else {
        "0.0".to_string()
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1;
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
            other => panic!("unknown arg: {}", other),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty(), "--seeds required");
    assert!(!out_path.is_empty(), "--out required");

    let t_all = Instant::now();
    let seeds_text = fs::read_to_string(&seeds_path).expect("read SEEDS.json");
    let cfg = SeedsConfig::from_json_str(&seeds_text);

    let t1a = Instant::now();
    let p1a = run_panel1a(&cfg);
    let p1a_s = t1a.elapsed().as_secs_f64();

    let t1b = Instant::now();
    let p1b = run_panel1b(&cfg);
    let p1b_s = t1b.elapsed().as_secs_f64();

    let t1c = Instant::now();
    let p1c = run_panel1c(&cfg);
    let p1c_s = t1c.elapsed().as_secs_f64();

    let t2 = Instant::now();
    let p2 = run_panel2(&cfg);
    let p2_s = t2.elapsed().as_secs_f64();

    let t3 = Instant::now();
    let p3 = run_panel3(&cfg);
    let p3_s = t3.elapsed().as_secs_f64();

    let total_s = t_all.elapsed().as_secs_f64();

    // Serialize exact deterministic JSON
    let mut out = String::with_capacity(262_144);
    out.push_str("{\n");
    out.push_str(&format!("  \"study_id\": \"{}\",\n", cfg.study_id));
    out.push_str(&format!("  \"master_seed\": {},\n", cfg.master_seed));
    out.push_str(&format!(
        "  \"wall_s\": {{\"total\": {}, \"panel1a\": {}, \"panel1b\": {}, \"panel1c\": {}, \"panel2\": {}, \"panel3\": {}}},\n",
        fmt_f(total_s), fmt_f(p1a_s), fmt_f(p1b_s), fmt_f(p1c_s), fmt_f(p2_s), fmt_f(p3_s)
    ));

    // Panel 1A
    out.push_str("  \"panel1a_summary\": {\n");
    out.push_str(&format!("    \"total_primes\": {},\n", p1a.total_primes));
    out.push_str(&format!("    \"pf_ode_exact_primes\": {},\n", p1a.pf_ode_exact_primes));
    out.push_str(&format!("    \"total_curves_checked\": {},\n", p1a.total_curves_checked));
    out.push_str(&format!("    \"total_congruence_matches\": {},\n", p1a.total_congruence_matches));
    out.push_str(&format!("    \"total_ss_roots\": {},\n", p1a.total_ss_roots));
    out.push_str(&format!("    \"total_ss_exact_matches\": {}\n", p1a.total_ss_exact_matches));
    out.push_str("  },\n");
    out.push_str("  \"panel1a_rows\": [\n");
    for (idx, r) in p1a.rows.iter().enumerate() {
        let comma = if idx + 1 < p1a.rows.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"p\": {}, \"deg_m\": {}, \"pf_ode_exact_zero\": {}, \"pf_max_residual\": {}, \"curves_checked\": {}, \"congruence_matches\": {}, \"ss_roots_found\": {}, \"ss_exact_matches\": {}}}{}\n",
            r.p, r.deg_m, r.pf_ode_exact_zero, r.pf_max_residual, r.curves_checked, r.congruence_matches, r.ss_roots_found, r.ss_exact_matches, comma
        ));
    }
    out.push_str("  ],\n");

    // Panel 1B
    out.push_str("  \"panel1b_summary\": {\n");
    out.push_str(&format!("    \"total_primes\": {},\n", p1b.total_primes));
    out.push_str(&format!("    \"total_curves\": {},\n", p1b.total_curves));
    out.push_str(&format!("    \"total_exact_mod_p2\": {}\n", p1b.total_exact_mod_p2));
    out.push_str("  },\n");
    out.push_str("  \"panel1b_rows\": [\n");
    for (idx, r) in p1b.rows.iter().enumerate() {
        let comma = if idx + 1 < p1b.rows.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"p\": {}, \"curves_checked\": {}, \"exact_mod_p2_matches\": {}}}{}\n",
            r.p, r.curves_checked, r.exact_mod_p2_matches, comma
        ));
    }
    out.push_str("  ],\n");

    // Panel 1C
    out.push_str("  \"panel1c_summary\": {\n");
    out.push_str(&format!("    \"t0_total\": {}, \"t0_verified\": {},\n", p1c.t0_total, p1c.t0_verified));
    out.push_str(&format!("    \"t1_total\": {}, \"t1_verified\": {},\n", p1c.t1_total, p1c.t1_verified));
    out.push_str(&format!("    \"t2_total\": {}, \"t2_verified\": {},\n", p1c.t2_total, p1c.t2_verified));
    out.push_str(&format!(
        "    \"total_solves\": {}, \"total_verified\": {}\n",
        p1c.t0_total + p1c.t1_total + p1c.t2_total,
        p1c.t0_verified + p1c.t1_verified + p1c.t2_verified
    ));
    out.push_str("  },\n");
    out.push_str("  \"panel1c_rows\": [\n");
    for (idx, r) in p1c.rows.iter().enumerate() {
        let comma = if idx + 1 < p1c.rows.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"class\": \"{}\", \"trace\": {}, \"bits\": {}, \"p\": {}, \"r\": {}, \"cofactor\": {}, \"embedding_k\": {}, \"verified\": {}, \"wall_ms\": {}, \"detail_ops\": {}}}{}\n",
            r.class_name, r.trace, r.bits, r.p, r.r, r.cofactor, r.embedding_k, r.verified, fmt_f(r.wall_ms), r.detail_ops, comma
        ));
    }
    out.push_str("  ],\n");

    // Panel 2
    out.push_str("  \"panel2_summary\": {\n");
    out.push_str(&format!("    \"total_curves\": {},\n", p2.total_curves));
    out.push_str(&format!("    \"bound_holds_total\": {},\n", p2.bound_holds_total));
    out.push_str(&format!("    \"curves_above_16b_total\": {},\n", p2.curves_above_16b_total));
    out.push_str(&format!("    \"k_le_20_above_16b_total\": {},\n", p2.k_le_20_above_16b_total));
    out.push_str(&format!("    \"median_k_ratio\": {},\n", fmt_f(p2.median_k_ratio)));
    out.push_str(&format!(
        "    \"ols_log2k_vs_log2r\": {{\"slope\": {}, \"intercept\": {}, \"ci95_lo\": {}, \"ci95_hi\": {}, \"r2\": {}, \"n\": {}}},\n",
        fmt_f(p2.ols_log2k_vs_log2r.slope),
        fmt_f(p2.ols_log2k_vs_log2r.intercept),
        fmt_f(p2.ols_log2k_vs_log2r.ci95_lo),
        fmt_f(p2.ols_log2k_vs_log2r.ci95_hi),
        fmt_f(p2.ols_log2k_vs_log2r.r2),
        p2.ols_log2k_vs_log2r.n
    ));
    out.push_str("    \"per_trace\": [\n");
    for (idx, s) in p2.per_trace.iter().enumerate() {
        let comma = if idx + 1 < p2.per_trace.len() { "," } else { "" };
        out.push_str(&format!(
            "      {{\"trace\": {}, \"c_abs\": {}, \"cofactor\": {}, \"count\": {}, \"bound_holds_count\": {}, \"median_k_ratio\": {}, \"min_k\": {}, \"max_k\": {}, \"k_le_20_above_16b\": {}}}{}\n",
            s.trace, s.c_abs, s.cofactor, s.count, s.bound_holds_count, fmt_f(s.median_k_ratio), s.min_k, s.max_k, s.k_le_20_above_16b, comma
        ));
    }
    out.push_str("    ]\n");
    out.push_str("  },\n");
    out.push_str("  \"panel2_rows\": [\n");
    for (idx, r) in p2.rows.iter().enumerate() {
        let comma = if idx + 1 < p2.rows.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"trace\": {}, \"c_abs\": {}, \"bits\": {}, \"p\": {}, \"r\": {}, \"cofactor\": {}, \"k_emb\": {}, \"k_lower_bound\": {}, \"bound_holds\": {}, \"k_over_r_minus_1\": {}}}{}\n",
            r.trace, r.c_abs, r.bits, r.p, r.r, r.cofactor, r.k_emb, r.k_lower_bound, r.bound_holds, fmt_f(r.k_over_r_minus_1), comma
        ));
    }
    out.push_str("  ],\n");

    // Panel 3
    out.push_str("  \"panel3_summary\": {\n");
    out.push_str(&format!("    \"near_weak_curves\": {},\n", p3.near_weak_curves));
    out.push_str(&format!("    \"generic_curves\": {},\n", p3.generic_curves));
    out.push_str(&format!("    \"total_rho_solves\": {},\n", p3.total_rho_solves));
    out.push_str(&format!("    \"total_rho_verified\": {},\n", p3.total_rho_verified));
    out.push_str(&format!("    \"max_abs_z\": {},\n", fmt_f(p3.max_abs_z)));
    out.push_str(&format!("    \"rho_ratio_nw_over_gen\": {},\n", fmt_f(p3.rho_ratio_nw_over_gen)));
    out.push_str(&format!("    \"m2_ratio_nw_over_gen\": {},\n", fmt_f(p3.m2_ratio_nw_over_gen)));
    out.push_str(&format!(
        "    \"near_j_median_abs_t_over_sqrt_p\": {},\n",
        fmt_f(p3.near_j_median_abs_t_over_sqrt_p)
    ));
    out.push_str("    \"welch_stats\": [\n");
    for (idx, w) in p3.welch_stats.iter().enumerate() {
        let comma = if idx + 1 < p3.welch_stats.len() { "," } else { "" };
        out.push_str(&format!(
            "      {{\"metric\": \"{}\", \"near_weak_mean\": {}, \"near_weak_sd\": {}, \"generic_mean\": {}, \"generic_sd\": {}, \"ratio_nw_over_gen\": {}, \"welch_z\": {}}}{}\n",
            w.metric, fmt_f(w.near_weak_mean), fmt_f(w.near_weak_sd), fmt_f(w.generic_mean), fmt_f(w.generic_sd), fmt_f(w.ratio_nw_over_gen), fmt_f(w.welch_z), comma
        ));
    }
    out.push_str("    ]\n");
    out.push_str("  },\n");
    out.push_str("  \"panel3_rows\": [\n");
    for (idx, r) in p3.rows.iter().enumerate() {
        let comma = if idx + 1 < p3.rows.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"group\": \"{}\", \"subfamily\": \"{}\", \"bits\": {}, \"p\": {}, \"r\": {}, \"cofactor\": {}, \"trace\": {}, \"j_inv\": {}, \"j_dist_1728\": {}, \"abs_t_over_sqrt_p\": {}, \"m2_hits\": {}, \"m2_trials\": {}, \"m2_yield\": {}, \"pearson_kx\": {}, \"mi_bits\": {}, \"mi_z\": {}, \"fwht_max_norm\": {}, \"fwht_z\": {}, \"rho_verified\": {}, \"rho_targets\": {}, \"rho_mean_steps\": {}, \"rho_mean_norm\": {}}}{}\n",
            r.group, r.subfamily, r.bits, r.p, r.r, r.cofactor, r.trace, r.j_inv, r.j_dist_1728,
            fmt_f(r.abs_t_over_sqrt_p), r.m2_hits, r.m2_trials, fmt_f(r.m2_yield),
            fmt_f(r.pearson_kx), fmt_f(r.mi_bits), fmt_f(r.mi_z), fmt_f(r.fwht_max_norm),
            fmt_f(r.fwht_z), r.rho_verified, r.rho_targets, fmt_f(r.rho_mean_steps),
            fmt_f(r.rho_mean_norm), comma
        ));
    }
    out.push_str("  ]\n");
    out.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create out parent dir");
    }
    fs::write(&out_path, out).expect("write results.json");

    eprintln!(
        "Wave 65A done in {:.3}s | P1A: {}/{} PF ODE, {}/{} Hasse ({} ss) | P1B: {}/{} Dwork mod p^2 | P1C: {}/{} weak trio | P2: {}/{} cliff bounds, med k/(r-1)={:.4}, OLS={:.4}, k<=20(>16b)={} | P3: {}/{} rho, max|Z|={:.3}, rho_ratio={:.4}",
        total_s,
        p1a.pf_ode_exact_primes, p1a.total_primes,
        p1a.total_congruence_matches, p1a.total_curves_checked, p1a.total_ss_roots,
        p1b.total_exact_mod_p2, p1b.total_curves,
        p1c.t0_verified + p1c.t1_verified + p1c.t2_verified,
        p1c.t0_total + p1c.t1_total + p1c.t2_total,
        p2.bound_holds_total, p2.total_curves, p2.median_k_ratio, p2.ols_log2k_vs_log2r.slope, p2.k_le_20_above_16b_total,
        p3.total_rho_verified, p3.total_rho_solves, p3.max_abs_z, p3.rho_ratio_nw_over_gen
    );
}
