#![forbid(unsafe_code)]

use learned_fb_selection_audit::{run_full_study, FullStudyReport, OlsFit, SeedsConfig};
use std::env;
use std::fs;
use std::path::Path;

fn fmt_f(v: f64) -> String {
    if v.is_finite() {
        format!("{v:.6}")
    } else {
        "null".to_string()
    }
}

fn fmt_ols(o: &OlsFit) -> String {
    format!(
        "{{\"slope\":{},\"intercept\":{},\"r2\":{},\"ci95_lo\":{},\"ci95_hi\":{}}}",
        fmt_f(o.slope),
        fmt_f(o.intercept),
        fmt_f(o.r2),
        fmt_f(o.ci95_lo),
        fmt_f(o.ci95_hi)
    )
}

fn serialize_report(rep: &FullStudyReport) -> String {
    let mut s = String::with_capacity(64 * 1024);
    s.push_str("{\n");
    s.push_str("  \"study_id\": \"BIN-PRIME-LEARNED-FB-SELECTION-AUDIT-20261225\",\n");
    s.push_str("  \"experiment_id\": \"EXP-BPLF-001\",\n");
    s.push_str("  \"lead_resolved\": \"LEAD-ICB-learned-cost-model-factor-base-selection\",\n");
    s.push_str("  \"transfers_to_prime_field_fp\": false,\n");
    s.push_str(&format!("  \"wall_s\": {},\n", fmt_f(rep.wall_s)));

    // Panel 1
    let p1 = &rep.panel1;
    s.push_str("  \"panel1_summary\": {\n");
    s.push_str(&format!("    \"total_seeds\": {},\n", p1.total_seeds));
    s.push_str(&format!("    \"total_top1_hits\": {},\n", p1.total_top1_hits));
    s.push_str(&format!(
        "    \"top1_accuracy\": {},\n",
        fmt_f((p1.total_top1_hits as f64) / (p1.total_seeds as f64))
    ));
    s.push_str(&format!("    \"total_gate_open\": {},\n", p1.total_gate_open));
    s.push_str(&format!(
        "    \"min_subfield_speedup\": {},\n",
        fmt_f(p1.min_subfield_speedup)
    ));
    s.push_str(&format!(
        "    \"mean_subfield_speedup\": {},\n",
        fmt_f(p1.mean_subfield_speedup)
    ));
    s.push_str(&format!(
        "    \"mean_aa_perm_top1_rate\": {}\n",
        fmt_f(p1.mean_aa_perm_top1_rate)
    ));
    s.push_str("  },\n");

    s.push_str("  \"panel1_degrees\": [\n");
    for (i, d) in p1.per_degree.iter().enumerate() {
        let comma = if i + 1 < p1.per_degree.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"n\":{},\"k\":{},\"seeds_tested\":{},\"top1_hits\":{},\"gate_open_count\":{},\"subfield_dim_vv\":{},\"random_mean_dim_vv\":{},\"subfield_dim_cap_v2\":{},\"random_mean_dim_cap_v2\":{},\"subfield_mean_cost\":{},\"pool_mean_cost\":{},\"subfield_speedup_vs_mean\":{},\"train_cv_r2\":{},\"oos_r2\":{},\"oos_spearman\":{},\"aa_perm_top1_rate\":{}}}{comma}\n",
            d.n,
            d.k,
            d.seeds_tested,
            d.top1_hits,
            d.gate_open_count,
            d.subfield_dim_vv,
            fmt_f(d.random_mean_dim_vv),
            d.subfield_dim_cap_v2,
            fmt_f(d.random_mean_dim_cap_v2),
            fmt_f(d.subfield_mean_cost),
            fmt_f(d.pool_mean_cost),
            fmt_f(d.subfield_speedup_vs_mean),
            fmt_f(d.train_cv_r2),
            fmt_f(d.oos_r2),
            fmt_f(d.oos_spearman),
            fmt_f(d.aa_perm_top1_rate)
        ));
    }
    s.push_str("  ],\n");

    // Panel 2
    let p2 = &rep.panel2;
    s.push_str("  \"panel2_summary\": {\n");
    s.push_str(&format!("    \"total_subspaces\": {},\n", p2.total_subspaces));
    s.push_str(&format!(
        "    \"total_rigidity_cap_violations\": {},\n",
        p2.total_rigidity_cap_violations
    ));
    s.push_str(&format!(
        "    \"total_rigidity_vv_violations\": {},\n",
        p2.total_rigidity_vv_violations
    ));
    s.push_str(&format!(
        "    \"mean_norm_m2_oos_r2\": {},\n",
        fmt_f(p2.mean_norm_m2_oos_r2)
    ));
    s.push_str(&format!(
        "    \"mean_norm_m2_top1_over_mean\": {},\n",
        fmt_f(p2.mean_norm_m2_top1_over_mean)
    ));
    s.push_str(&format!(
        "    \"mean_norm_m2_aa_top1_over_mean\": {},\n",
        fmt_f(p2.mean_norm_m2_aa_top1_over_mean)
    ));
    s.push_str(&format!(
        "    \"mean_raw_struct_only_oos_r2\": {},\n",
        fmt_f(p2.mean_raw_struct_only_oos_r2)
    ));
    s.push_str(&format!(
        "    \"mean_raw_full_oos_r2\": {},\n",
        fmt_f(p2.mean_raw_full_oos_r2)
    ));
    s.push_str(&format!(
        "    \"mean_raw_full_over_hand_max_fb\": {},\n",
        fmt_f(p2.mean_raw_full_over_hand_max_fb)
    ));
    s.push_str(&format!(
        "    \"max_aa_split_dev\": {},\n",
        fmt_f(p2.max_aa_split_dev)
    ));
    s.push_str(&format!(
        "    \"total_e2e_solves\": {},\n",
        p2.total_e2e_solves
    ));
    s.push_str(&format!(
        "    \"total_e2e_verified\": {},\n",
        p2.total_e2e_verified
    ));
    s.push_str(&format!(
        "    \"pt_beats_alg_count\": {},\n",
        p2.pt_beats_alg_count
    ));
    s.push_str(&format!(
        "    \"rho_beats_pt_and_ridge_count\": {}\n",
        p2.rho_beats_pt_and_ridge_count
    ));
    s.push_str("  },\n");

    s.push_str("  \"panel2_cells\": [\n");
    for (i, c) in p2.cells.iter().enumerate() {
        let comma = if i + 1 < p2.cells.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"n\":{},\"k\":{},\"total_subspaces\":{},\"rigidity_cap_violations\":{},\"rigidity_vv_violations\":{},\"mean_dim_vv\":{},\"mean_dim_cap_v2\":{},\"mean_fb_size\":{},\"norm_m2_train_cv_r2\":{},\"norm_m2_gate_open\":{},\"norm_m2_oos_r2\":{},\"norm_m2_oos_spearman\":{},\"norm_m2_top1_over_mean\":{},\"norm_m2_aa_perm_top1_over_mean\":{},\"norm_m3_oos_r2\":{},\"norm_m3_oos_spearman\":{},\"norm_m3_top1_over_mean\":{},\"raw_m2_struct_only_oos_r2\":{},\"raw_m2_struct_only_top1_over_mean\":{},\"raw_m2_full_oos_r2\":{},\"raw_m2_full_top1_over_mean\":{},\"raw_m2_hand_max_fb_over_mean\":{},\"raw_m2_hand_min_vv_over_mean\":{},\"raw_m2_full_over_hand_max_fb\":{},\"raw_m2_charged_pool_over_mean\":{},\"alg_s3_over_pt_per_rel\":{},\"aa_split_half_ratio\":{}}}{comma}\n",
            c.n,
            c.k,
            c.total_subspaces,
            c.rigidity_cap_violations,
            c.rigidity_vv_violations,
            fmt_f(c.mean_dim_vv),
            fmt_f(c.mean_dim_cap_v2),
            fmt_f(c.mean_fb_size),
            fmt_f(c.norm_m2_train_cv_r2),
            c.norm_m2_gate_open,
            fmt_f(c.norm_m2_oos_r2),
            fmt_f(c.norm_m2_oos_spearman),
            fmt_f(c.norm_m2_top1_over_mean),
            fmt_f(c.norm_m2_aa_perm_top1_over_mean),
            fmt_f(c.norm_m3_oos_r2),
            fmt_f(c.norm_m3_oos_spearman),
            fmt_f(c.norm_m3_top1_over_mean),
            fmt_f(c.raw_m2_struct_only_oos_r2),
            fmt_f(c.raw_m2_struct_only_top1_over_mean),
            fmt_f(c.raw_m2_full_oos_r2),
            fmt_f(c.raw_m2_full_top1_over_mean),
            fmt_f(c.raw_m2_hand_max_fb_over_mean),
            fmt_f(c.raw_m2_hand_min_vv_over_mean),
            fmt_f(c.raw_m2_full_over_hand_max_fb),
            fmt_f(c.raw_m2_charged_pool_over_mean),
            fmt_f(c.alg_s3_over_pt_per_rel),
            fmt_f(c.aa_split_half_ratio)
        ));
    }
    s.push_str("  ],\n");

    s.push_str("  \"panel2_koblitz_e2e\": [\n");
    for (i, r) in p2.koblitz_e2e.iter().enumerate() {
        let comma = if i + 1 < p2.koblitz_e2e.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"n\":{},\"a\":{},\"subgroup_order\":{},\"k_subspace\":{},\"targets\":{},\"verified_all\":{},\"alg_s3_ridge_mean_ops\":{},\"pt_ridge_mean_ops\":{},\"pt_ridge_charged_mean_ops\":{},\"pt_random_mean_ops\":{},\"tau_rho_mean_ops\":{},\"alg_over_pt_ratio\":{},\"pt_ridge_over_tau_rho\":{},\"pt_ridge_charged_over_pt_rand\":{}}}{comma}\n",
            r.n,
            r.a,
            r.subgroup_order,
            r.k_subspace,
            r.targets,
            r.verified_all,
            fmt_f(r.alg_s3_ridge_mean_ops),
            fmt_f(r.pt_ridge_mean_ops),
            fmt_f(r.pt_ridge_charged_mean_ops),
            fmt_f(r.pt_random_mean_ops),
            fmt_f(r.tau_rho_mean_ops),
            fmt_f(r.alg_over_pt_ratio),
            fmt_f(r.pt_ridge_over_tau_rho),
            fmt_f(r.pt_ridge_charged_over_pt_rand)
        ));
    }
    s.push_str("  ],\n");

    // Panel 3
    let p3 = &rep.panel3;
    s.push_str("  \"panel3_summary\": {\n");
    s.push_str(&format!("    \"total_curves\": {},\n", p3.total_curves));
    s.push_str(&format!("    \"holdout_curves\": {},\n", p3.holdout_curves));
    s.push_str(&format!(
        "    \"total_bases_evaluated\": {},\n",
        p3.total_bases_evaluated
    ));
    s.push_str(&format!(
        "    \"train_cv_r2_struct\": {},\n",
        fmt_f(p3.train_cv_r2_struct)
    ));
    s.push_str(&format!(
        "    \"train_cv_r2_full\": {},\n",
        fmt_f(p3.train_cv_r2_full)
    ));
    s.push_str(&format!(
        "    \"gate_open_struct\": {},\n",
        p3.gate_open_struct
    ));
    s.push_str(&format!("    \"gate_open_full\": {},\n", p3.gate_open_full));
    s.push_str(&format!(
        "    \"holdout_oos_r2_struct\": {},\n",
        fmt_f(p3.holdout_oos_r2_struct)
    ));
    s.push_str(&format!(
        "    \"holdout_oos_r2_full\": {},\n",
        fmt_f(p3.holdout_oos_r2_full)
    ));
    s.push_str(&format!(
        "    \"holdout_spearman_struct\": {},\n",
        fmt_f(p3.holdout_spearman_struct)
    ));
    s.push_str(&format!(
        "    \"holdout_spearman_full\": {},\n",
        fmt_f(p3.holdout_spearman_full)
    ));
    s.push_str(&format!(
        "    \"holdout_top1_over_mean\": {},\n",
        fmt_f(p3.holdout_top1_over_mean)
    ));
    s.push_str(&format!(
        "    \"holdout_top1_std\": {},\n",
        fmt_f(p3.holdout_top1_std)
    ));
    s.push_str(&format!(
        "    \"holdout_aa_perm_top1_over_mean\": {},\n",
        fmt_f(p3.holdout_aa_perm_top1_over_mean)
    ));
    s.push_str(&format!(
        "    \"aa_split_half_ratio\": {},\n",
        fmt_f(p3.aa_split_half_ratio)
    ));
    s.push_str(&format!(
        "    \"total_e2e_solves\": {},\n",
        p3.total_e2e_solves
    ));
    s.push_str(&format!(
        "    \"total_e2e_verified\": {},\n",
        p3.total_e2e_verified
    ));
    s.push_str(&format!(
        "    \"holdout_e2e_ridge_over_random\": {},\n",
        fmt_f(p3.holdout_e2e_ridge_over_random)
    ));
    s.push_str(&format!(
        "    \"holdout_e2e_charged_over_random\": {},\n",
        fmt_f(p3.holdout_e2e_charged_over_random)
    ));
    s.push_str(&format!(
        "    \"rho_beats_ic_all_curves\": {},\n",
        p3.rho_beats_ic_all_curves
    ));
    s.push_str(&format!(
        "    \"max_rho_peak_bytes\": {},\n",
        p3.max_rho_peak_bytes
    ));
    s.push_str(&format!(
        "    \"ols_ic_ridge_adds\": {},\n",
        fmt_ols(&p3.ols_ic_ridge_adds)
    ));
    s.push_str(&format!(
        "    \"ols_random_fb_adds\": {},\n",
        fmt_ols(&p3.ols_random_fb_adds)
    ));
    s.push_str(&format!(
        "    \"ols_rho_w16_adds\": {}\n",
        fmt_ols(&p3.ols_rho_w16_adds)
    ));
    s.push_str("  },\n");

    s.push_str("  \"panel3_families\": [\n");
    for (i, (name, rel_c, span, doub)) in p3.family_mean_m2_costs.iter().enumerate() {
        let comma = if i + 1 < p3.family_mean_m2_costs.len() {
            ","
        } else {
            ""
        };
        s.push_str(&format!(
            "    {{\"family\":\"{name}\",\"mean_rel_m2_cost\":{},\"mean_interval_span\":{},\"mean_additive_doubling\":{}}}{comma}\n",
            fmt_f(*rel_c),
            fmt_f(*span),
            fmt_f(*doub)
        ));
    }
    s.push_str("  ],\n");

    s.push_str("  \"panel3_curves\": [\n");
    for (i, r) in p3.rows.iter().enumerate() {
        let comma = if i + 1 < p3.rows.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"curve_idx\":{},\"bits\":{},\"p\":{},\"order\":{},\"is_holdout\":{},\"fb_size\":{},\"pool_mean_m2_cost\":{},\"ridge_top1_m2_cost\":{},\"ridge_top1_over_mean\":{},\"hand_top1_over_mean\":{},\"oracle_min_over_mean\":{},\"ic_ridge_e2e_adds\":{},\"ic_ridge_charged_adds\":{},\"random_fb_e2e_adds\":{},\"hand_rule_e2e_adds\":{},\"rho_w16_adds\":{},\"rho_peak_bytes\":{},\"solves_verified\":{}}}{comma}\n",
            r.curve_idx,
            r.bits,
            r.p,
            r.order,
            r.is_holdout,
            r.fb_size,
            fmt_f(r.pool_mean_m2_cost),
            fmt_f(r.ridge_top1_m2_cost),
            fmt_f(r.ridge_top1_over_mean),
            fmt_f(r.hand_top1_over_mean),
            fmt_f(r.oracle_min_over_mean),
            r.ic_ridge_e2e_adds,
            r.ic_ridge_charged_adds,
            r.random_fb_e2e_adds,
            r.hand_rule_e2e_adds,
            r.rho_w16_adds,
            r.rho_peak_bytes,
            r.solves_verified
        ));
    }
    s.push_str("  ]\n");
    s.push_str("}\n");
    s
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = None;
    let mut out_path = None;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = args.get(i).cloned();
            }
            "--out" => {
                i += 1;
                out_path = args.get(i).cloned();
            }
            other => {
                eprintln!("Unknown argument: {other}");
                std::process::exit(2);
            }
        }
        i += 1;
    }
    let seeds_path = seeds_path.expect("missing --seeds PATH");
    let out_path = out_path.expect("missing --out PATH");
    let src = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");
    let cfg = SeedsConfig::from_json(&src).expect("failed to parse SEEDS.json");
    let rep = run_full_study(&cfg);
    let json = serialize_report(&rep);
    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(&out_path, &json).expect("failed to write results JSON");
    println!(
        "Wave 61A complete in {:.3}s | P1: {}/{} subfield top-1 (min {:.1}x) | P2: {} subspaces ({} rig viol), norm R2={:.4}, {}/{} E2E | P3: {}/{} E2E, OOS R2={:.4}, top1/mean={:.4}, rho wins {}/{}",
        rep.wall_s,
        rep.panel1.total_top1_hits,
        rep.panel1.total_seeds,
        rep.panel1.min_subfield_speedup,
        rep.panel2.total_subspaces,
        rep.panel2.total_rigidity_cap_violations + rep.panel2.total_rigidity_vv_violations,
        rep.panel2.mean_norm_m2_oos_r2,
        rep.panel2.total_e2e_verified,
        rep.panel2.total_e2e_solves,
        rep.panel3.total_e2e_verified,
        rep.panel3.total_e2e_solves,
        rep.panel3.holdout_oos_r2_full,
        rep.panel3.holdout_top1_over_mean,
        rep.panel3.rho_beats_ic_all_curves,
        rep.panel3.total_curves
    );
}
