#![forbid(unsafe_code)]

mod ec;
mod maurer;
mod panels;
mod rho;
mod stats;

use panels::{run_all_panels, FullResults, SeedsConfig};
use std::env;
use std::fmt::Write as _;
use std::fs;
use std::path::Path;

fn extract_json_str(text: &str, key: &str) -> String {
    let pat = format!("\"{key}\"");
    let pos = text.find(&pat).expect("missing string key");
    let after = &text[pos + pat.len()..];
    let colon = after.find(':').expect("missing colon");
    let rest = after[colon + 1..].trim_start();
    assert!(rest.starts_with('"'));
    let end = rest[1..].find('"').expect("unterminated string");
    rest[1..1 + end].to_string()
}

fn extract_json_u64(text: &str, key: &str) -> u64 {
    let pat = format!("\"{key}\"");
    let pos = text.find(&pat).expect("missing u64 key");
    let after = &text[pos + pat.len()..];
    let colon = after.find(':').expect("missing colon");
    let rest = after[colon + 1..].trim_start();
    let len = rest
        .bytes()
        .take_while(|b| b.is_ascii_digit())
        .count();
    rest[..len].parse::<u64>().expect("valid u64")
}

fn extract_json_f64(text: &str, key: &str) -> f64 {
    let pat = format!("\"{key}\"");
    let pos = text.find(&pat).expect("missing f64 key");
    let after = &text[pos + pat.len()..];
    let colon = after.find(':').expect("missing colon");
    let rest = after[colon + 1..].trim_start();
    let len = rest
        .bytes()
        .take_while(|b| b.is_ascii_digit() || *b == b'.' || *b == b'-')
        .count();
    rest[..len].parse::<f64>().expect("valid f64")
}

fn extract_json_u32_vec_in_section(text: &str, section: &str, key: &str) -> Vec<u32> {
    let sec_pat = format!("\"{section}\"");
    let sec_pos = text.find(&sec_pat).expect("missing section");
    let sub = &text[sec_pos..];
    let pat = format!("\"{key}\"");
    let pos = sub.find(&pat).expect("missing array key");
    let after = &sub[pos + pat.len()..];
    let lb = after.find('[').expect("missing [");
    let rb = after.find(']').expect("missing ]");
    after[lb + 1..rb]
        .split(',')
        .filter_map(|s| {
            let t = s.trim();
            if t.is_empty() {
                None
            } else {
                Some(t.parse::<u32>().expect("valid u32"))
            }
        })
        .collect()
}

fn parse_seeds(path: &Path) -> SeedsConfig {
    let text = fs::read_to_string(path).expect("read SEEDS.json");
    SeedsConfig {
        study_id: extract_json_str(&text, "study_id"),
        experiment_id: extract_json_str(&text, "experiment_id"),
        smooth_bound_qmax: extract_json_u64(&text, "smooth_bound_qmax"),
        s_p1_curves: extract_json_u64(&text, "panel1_curves"),
        s_p1_aux: extract_json_u64(&text, "panel1_aux_search"),
        s_p1_targets: extract_json_u64(&text, "panel1_targets"),
        s_p1_rho: extract_json_u64(&text, "panel1_matched_rho"),
        s_p2a_pairs: extract_json_u64(&text, "panel2a_sqdh_pairs"),
        s_p2b_curves: extract_json_u64(&text, "panel2b_smooth_nm1_curves"),
        s_p2b_targets: extract_json_u64(&text, "panel2b_targets"),
        s_p3_curves: extract_json_u64(&text, "panel3_cold_curves"),
        s_p3_aux: extract_json_u64(&text, "panel3_cold_aux_search"),
        s_p3a_targets: extract_json_u64(&text, "panel3a_cold_targets"),
        s_p3b_targets: extract_json_u64(&text, "panel3b_coord_targets"),
        s_p4_targets: extract_json_u64(&text, "panel4_rho_targets"),
        s_p4_walks: extract_json_u64(&text, "panel4_rho_walks"),
        p1_bits: extract_json_u32_vec_in_section(&text, "panel1_params", "bit_schedule"),
        p2a_pairs_per_curve: extract_json_u64(&text, "pairs_per_curve") as usize,
        p2b_bits: extract_json_u32_vec_in_section(&text, "panel2b_params", "bit_schedule"),
        p3_bits: extract_json_u32_vec_in_section(&text, "panel3_cold_params", "bit_schedule"),
        p3_targets_per_curve: extract_json_u64(&text, "targets_per_curve") as usize,
        p3_mi_bins: extract_json_u64(&text, "mi_bins") as usize,
        p3_z_threshold: extract_json_f64(&text, "z_threshold"),
        p4_targets_per_curve: {
            let sec = text
                .find("\"panel4_rho_params\"")
                .expect("panel4_rho_params");
            extract_json_u64(&text[sec..], "targets_per_curve") as usize
        },
    }
}

fn serialize_results_json(r: &FullResults) -> String {
    let mut s = String::with_capacity(65536);
    s.push_str("{\n");
    let _ = writeln!(s, "  \"study_id\": \"{}\",", r.study_id);
    let _ = writeln!(s, "  \"experiment_id\": \"{}\",", r.experiment_id);
    let _ = writeln!(s, "  \"total_wall_ms\": {:.3},", r.total_wall_ms);

    // Panel 1 Summary
    let p1 = &r.panel1_summary;
    s.push_str("  \"panel1_summary\": {\n");
    let _ = writeln!(s, "    \"total_curves\": {},", p1.total_curves);
    let _ = writeln!(s, "    \"verified_count\": {},", p1.verified_count);
    let _ = writeln!(s, "    \"nonsmooth_nm1_count\": {},", p1.nonsmooth_nm1_count);
    let _ = writeln!(s, "    \"n_mod4_1_count\": {},", p1.n_mod4_1_count);
    let _ = writeln!(s, "    \"n_mod4_3_count\": {},", p1.n_mod4_3_count);
    let _ = writeln!(s, "    \"max_aux_qmax\": {},", p1.max_aux_qmax);
    let _ = writeln!(s, "    \"mean_cdh_queries\": {:.3},", p1.mean_cdh_queries);
    let _ = writeln!(s, "    \"cdh_query_ols\": {:.6},", p1.cdh_query_ols);
    let _ = writeln!(s, "    \"cdh_query_ols_ci95_lo\": {:.6},", p1.cdh_query_ols_ci95_lo);
    let _ = writeln!(s, "    \"cdh_query_ols_ci95_hi\": {:.6},", p1.cdh_query_ols_ci95_hi);
    let _ = writeln!(s, "    \"cdh_query_r2\": {:.6},", p1.cdh_query_r2);
    let _ = writeln!(s, "    \"matched_rho_verified\": {},", p1.matched_rho_verified);
    let _ = writeln!(s, "    \"matched_rho_ols\": {:.6},", p1.matched_rho_ols);
    let _ = writeln!(s, "    \"matched_rho_ols_ci95_lo\": {:.6},", p1.matched_rho_ols_ci95_lo);
    let _ = writeln!(s, "    \"matched_rho_ols_ci95_hi\": {:.6},", p1.matched_rho_ols_ci95_hi);
    let _ = writeln!(s, "    \"mean_speedup_20b\": {:.4},", p1.mean_speedup_20b);
    let _ = writeln!(s, "    \"wall_ms\": {:.3}", p1.wall_ms);
    s.push_str("  },\n");

    s.push_str("  \"panel1_rows\": [\n");
    for (i, row) in r.panel1_rows.iter().enumerate() {
        let comma = if i + 1 < r.panel1_rows.len() { "," } else { "" };
        let _ = writeln!(
            s,
            "    {{\"idx\": {}, \"bits\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"order_n\": {}, \"n_mod_4\": {}, \"nm1_qmax\": {}, \"aux_a\": {}, \"aux_b\": {}, \"aux_order_m\": {}, \"aux_qmax\": {}, \"aux_candidates\": {}, \"aux_search_ms\": {:.4}, \"shift_c\": {}, \"cdh_queries\": {}, \"solved\": {}, \"matched_rho_ops\": {}, \"matched_rho_solved\": {}, \"speedup_rho_over_cdh\": {:.4}}}{}",
            row.idx, row.bits, row.p, row.a, row.b, row.order_n, row.n_mod_4, row.nm1_qmax,
            row.aux_a, row.aux_b, row.aux_order_m, row.aux_qmax, row.aux_candidates,
            row.aux_search_ms, row.shift_c, row.cdh_queries, row.solved,
            row.matched_rho_ops, row.matched_rho_solved, row.speedup_rho_over_cdh, comma
        );
    }
    s.push_str("  ],\n");

    // Panel 2A Summary
    let p2a = &r.panel2a_summary;
    s.push_str("  \"panel2a_summary\": {\n");
    let _ = writeln!(s, "    \"total_curves\": {},", p2a.total_curves);
    let _ = writeln!(s, "    \"pairs_per_curve\": {},", p2a.pairs_per_curve);
    let _ = writeln!(s, "    \"total_pairs\": {},", p2a.total_pairs);
    let _ = writeln!(s, "    \"cdh_from_sqdh_exact\": {},", p2a.cdh_from_sqdh_exact);
    let _ = writeln!(s, "    \"sqdh_from_cdh_exact\": {},", p2a.sqdh_from_cdh_exact);
    let _ = writeln!(s, "    \"total_sqdh_calls\": {},", p2a.total_sqdh_calls);
    let _ = writeln!(s, "    \"sqdh_calls_per_cdh\": {:.3},", p2a.sqdh_calls_per_cdh);
    let _ = writeln!(s, "    \"wall_ms\": {:.3}", p2a.wall_ms);
    s.push_str("  },\n");

    // Panel 2B Summary & Rows
    let p2b = &r.panel2b_summary;
    s.push_str("  \"panel2b_summary\": {\n");
    let _ = writeln!(s, "    \"total_curves\": {},", p2b.total_curves);
    let _ = writeln!(s, "    \"verified_count\": {},", p2b.verified_count);
    let _ = writeln!(s, "    \"max_nm1_qmax\": {},", p2b.max_nm1_qmax);
    let _ = writeln!(s, "    \"mean_cdh_queries\": {:.3},", p2b.mean_cdh_queries);
    let _ = writeln!(s, "    \"cdh_query_ols\": {:.6},", p2b.cdh_query_ols);
    let _ = writeln!(s, "    \"cdh_query_ols_ci95_lo\": {:.6},", p2b.cdh_query_ols_ci95_lo);
    let _ = writeln!(s, "    \"cdh_query_ols_ci95_hi\": {:.6},", p2b.cdh_query_ols_ci95_hi);
    let _ = writeln!(s, "    \"cdh_query_r2\": {:.6},", p2b.cdh_query_r2);
    let _ = writeln!(s, "    \"wall_ms\": {:.3}", p2b.wall_ms);
    s.push_str("  },\n");

    s.push_str("  \"panel2b_rows\": [\n");
    for (i, row) in r.panel2b_rows.iter().enumerate() {
        let comma = if i + 1 < r.panel2b_rows.len() { "," } else { "" };
        let _ = writeln!(
            s,
            "    {{\"idx\": {}, \"bits\": {}, \"p\": {}, \"order_n\": {}, \"nm1_qmax\": {}, \"prim_root\": {}, \"cdh_queries\": {}, \"solved\": {}}}{}",
            row.idx, row.bits, row.p, row.order_n, row.nm1_qmax, row.prim_root, row.cdh_queries, row.solved, comma
        );
    }
    s.push_str("  ],\n");

    // Panel 3A Summary & Rows
    let p3a = &r.panel3a_summary;
    s.push_str("  \"panel3a_summary\": {\n");
    let _ = writeln!(s, "    \"total_curves\": {},", p3a.total_curves);
    let _ = writeln!(s, "    \"total_targets\": {},", p3a.total_targets);
    let _ = writeln!(s, "    \"aux_found_count\": {},", p3a.aux_found_count);
    let _ = writeln!(s, "    \"max_aux_qmax\": {},", p3a.max_aux_qmax);
    let _ = writeln!(s, "    \"mean_aux_search_ms\": {:.4},", p3a.mean_aux_search_ms);
    let _ = writeln!(s, "    \"max_aux_search_ms\": {:.4},", p3a.max_aux_search_ms);
    let _ = writeln!(s, "    \"total_aux_search_ms\": {:.4},", p3a.total_aux_search_ms);
    let _ = writeln!(s, "    \"mean_aux_candidates\": {:.2},", p3a.mean_aux_candidates);
    let _ = writeln!(s, "    \"total_exact_hits_x2\": {},", p3a.total_exact_hits_x2);
    let _ = writeln!(s, "    \"total_exact_hits_rhs\": {},", p3a.total_exact_hits_rhs);
    let _ = writeln!(s, "    \"total_exact_hits_xy\": {},", p3a.total_exact_hits_xy);
    let _ = writeln!(s, "    \"exact_hit_leaking_curves\": {},", p3a.exact_hit_leaking_curves);
    let _ = writeln!(s, "    \"mean_auc_x2_vs_lsb_sq\": {:.6},", p3a.mean_auc_x2_vs_lsb_sq);
    let _ = writeln!(s, "    \"mean_mi_x2_vs_lsb_sq\": {:.6},", p3a.mean_mi_x2_vs_lsb_sq);
    let _ = writeln!(s, "    \"max_abs_z_x2_vs_lsb_sq\": {:.4},", p3a.max_abs_z_x2_vs_lsb_sq);
    let _ = writeln!(s, "    \"pooled_z_x2_vs_lsb_sq\": {:.4},", p3a.pooled_z_x2_vs_lsb_sq);
    let _ = writeln!(s, "    \"mean_auc_x_vs_qr_lift\": {:.6},", p3a.mean_auc_x_vs_qr_lift);
    let _ = writeln!(s, "    \"mean_mi_x_vs_qr_lift\": {:.6},", p3a.mean_mi_x_vs_qr_lift);
    let _ = writeln!(s, "    \"max_abs_z_x_vs_qr_lift\": {:.4},", p3a.max_abs_z_x_vs_qr_lift);
    let _ = writeln!(s, "    \"pooled_z_x_vs_qr_lift\": {:.4},", p3a.pooled_z_x_vs_qr_lift);
    let _ = writeln!(s, "    \"max_abs_z_leg_vs_qr_lift\": {:.4},", p3a.max_abs_z_leg_vs_qr_lift);
    let _ = writeln!(s, "    \"pooled_z_leg_vs_qr_lift\": {:.4},", p3a.pooled_z_leg_vs_qr_lift);
    let _ = writeln!(s, "    \"max_abs_z_lsb_x2_vs_lsb_sq\": {:.4},", p3a.max_abs_z_lsb_x2_vs_lsb_sq);
    let _ = writeln!(s, "    \"pooled_z_lsb_x2_vs_lsb_sq\": {:.4},", p3a.pooled_z_lsb_x2_vs_lsb_sq);
    let _ = writeln!(s, "    \"leaking_curves_lsb_sq\": {},", p3a.leaking_curves_lsb_sq);
    let _ = writeln!(s, "    \"leaking_curves_qr_lift\": {},", p3a.leaking_curves_qr_lift);
    let _ = writeln!(s, "    \"cold_mw_solved_count\": {},", p3a.cold_mw_solved_count);
    let _ = writeln!(s, "    \"wall_ms\": {:.3}", p3a.wall_ms);
    s.push_str("  },\n");

    s.push_str("  \"panel3a_rows\": [\n");
    for (i, row) in r.panel3a_rows.iter().enumerate() {
        let comma = if i + 1 < r.panel3a_rows.len() { "," } else { "" };
        let _ = writeln!(
            s,
            "    {{\"idx\": {}, \"bits\": {}, \"p\": {}, \"order_n\": {}, \"aux_found\": {}, \"aux_order_m\": {}, \"aux_qmax\": {}, \"aux_candidates\": {}, \"aux_search_ms\": {:.4}, \"exact_hits_x2\": {}, \"exact_hits_rhs\": {}, \"exact_hits_xy\": {}, \"auc_x2_vs_lsb_sq\": {:.6}, \"z_x2_vs_lsb_sq\": {:.4}, \"mi_x2_vs_lsb_sq\": {:.6}, \"auc_x_vs_qr_lift\": {:.6}, \"z_x_vs_qr_lift\": {:.4}, \"mi_x_vs_qr_lift\": {:.6}, \"leg_match_rate_qr_lift\": {:.4}, \"z_leg_vs_qr_lift\": {:.4}, \"lsb_x2_match_rate\": {:.4}, \"z_lsb_x2_vs_lsb_sq\": {:.4}, \"cold_mw_solved\": {}}}{}",
            row.idx, row.bits, row.p, row.order_n, row.aux_found, row.aux_order_m, row.aux_qmax,
            row.aux_candidates, row.aux_search_ms, row.exact_hits_x2, row.exact_hits_rhs,
            row.exact_hits_xy, row.auc_x2_vs_lsb_sq, row.z_x2_vs_lsb_sq, row.mi_x2_vs_lsb_sq,
            row.auc_x_vs_qr_lift, row.z_x_vs_qr_lift, row.mi_x_vs_qr_lift,
            row.leg_match_rate_qr_lift, row.z_leg_vs_qr_lift, row.lsb_x2_match_rate,
            row.z_lsb_x2_vs_lsb_sq, row.cold_mw_solved, comma
        );
    }
    s.push_str("  ],\n");

    // Panel 3B Summary & Rows
    let p3b = &r.panel3b_summary;
    s.push_str("  \"panel3b_summary\": {\n");
    let _ = writeln!(s, "    \"total_curves\": {},", p3b.total_curves);
    let _ = writeln!(s, "    \"total_targets\": {},", p3b.total_targets);
    let _ = writeln!(s, "    \"explicit_dlogs_computed\": {},", p3b.explicit_dlogs_computed);
    let _ = writeln!(s, "    \"mean_auc_uvis_vs_msb_k\": {:.6},", p3b.mean_auc_uvis_vs_msb_k);
    let _ = writeln!(s, "    \"mean_mi_uvis_vs_msb_k\": {:.6},", p3b.mean_mi_uvis_vs_msb_k);
    let _ = writeln!(s, "    \"max_abs_z_uvis_vs_msb_k\": {:.4},", p3b.max_abs_z_uvis_vs_msb_k);
    let _ = writeln!(s, "    \"pooled_z_uvis_vs_msb_k\": {:.4},", p3b.pooled_z_uvis_vs_msb_k);
    let _ = writeln!(s, "    \"mean_auc_uvis_vs_lsb_k\": {:.6},", p3b.mean_auc_uvis_vs_lsb_k);
    let _ = writeln!(s, "    \"max_abs_z_uvis_vs_lsb_k\": {:.4},", p3b.max_abs_z_uvis_vs_lsb_k);
    let _ = writeln!(s, "    \"mean_pearson_r_uvis_k\": {:.6},", p3b.mean_pearson_r_uvis_k);
    let _ = writeln!(s, "    \"max_abs_z_pearson_uvis_k\": {:.4},", p3b.max_abs_z_pearson_uvis_k);
    let _ = writeln!(s, "    \"pooled_z_pearson_uvis_k\": {:.4},", p3b.pooled_z_pearson_uvis_k);
    let _ = writeln!(s, "    \"leaking_curves_count\": {},", p3b.leaking_curves_count);
    let _ = writeln!(s, "    \"cold_coord_aux_solves\": {},", p3b.cold_coord_aux_solves);
    let _ = writeln!(s, "    \"wall_ms\": {:.3}", p3b.wall_ms);
    s.push_str("  },\n");

    s.push_str("  \"panel3b_rows\": [\n");
    for (i, row) in r.panel3b_rows.iter().enumerate() {
        let comma = if i + 1 < r.panel3b_rows.len() { "," } else { "" };
        let _ = writeln!(
            s,
            "    {{\"idx\": {}, \"bits\": {}, \"order_n\": {}, \"aux_order_m\": {}, \"dlogs_computed\": {}, \"auc_uvis_vs_msb_k\": {:.6}, \"z_uvis_vs_msb_k\": {:.4}, \"mi_uvis_vs_msb_k\": {:.6}, \"auc_uvis_vs_lsb_k\": {:.6}, \"z_uvis_vs_lsb_k\": {:.4}, \"pearson_r_uvis_k\": {:.6}, \"z_pearson_uvis_k\": {:.4}, \"direct_solves\": {}}}{}",
            row.idx, row.bits, row.order_n, row.aux_order_m, row.dlogs_computed,
            row.auc_uvis_vs_msb_k, row.z_uvis_vs_msb_k, row.mi_uvis_vs_msb_k,
            row.auc_uvis_vs_lsb_k, row.z_uvis_vs_lsb_k, row.pearson_r_uvis_k,
            row.z_pearson_uvis_k, row.direct_solves, comma
        );
    }
    s.push_str("  ],\n");

    // Panel 4 Summary & Rows
    let p4 = &r.panel4_summary;
    s.push_str("  \"panel4_summary\": {\n");
    let _ = writeln!(s, "    \"total_curves\": {},", p4.total_curves);
    let _ = writeln!(s, "    \"total_targets\": {},", p4.total_targets);
    let _ = writeln!(s, "    \"total_verified\": {},", p4.total_verified);
    let _ = writeln!(s, "    \"total_restarts\": {},", p4.total_restarts);
    let _ = writeln!(s, "    \"ram_bytes\": {},", p4.ram_bytes);
    let _ = writeln!(s, "    \"mean_s_rho\": {:.4},", p4.mean_s_rho);
    let _ = writeln!(s, "    \"rho_ops_ols\": {:.6},", p4.rho_ops_ols);
    let _ = writeln!(s, "    \"rho_ops_ols_ci95_lo\": {:.6},", p4.rho_ops_ols_ci95_lo);
    let _ = writeln!(s, "    \"rho_ops_ols_ci95_hi\": {:.6},", p4.rho_ops_ols_ci95_hi);
    let _ = writeln!(s, "    \"rho_ops_r2\": {:.6},", p4.rho_ops_r2);
    let _ = writeln!(s, "    \"cold_mw_solves\": {},", p4.cold_mw_solves);
    let _ = writeln!(s, "    \"cold_coord_aux_solves\": {},", p4.cold_coord_aux_solves);
    let _ = writeln!(s, "    \"oracle_mw_solves\": {},", p4.oracle_mw_solves);
    let _ = writeln!(s, "    \"oracle_mw_ols\": {:.6},", p4.oracle_mw_ols);
    let _ = writeln!(s, "    \"wall_ms\": {:.3}", p4.wall_ms);
    s.push_str("  },\n");

    s.push_str("  \"panel4_rows\": [\n");
    for (i, row) in r.panel4_rows.iter().enumerate() {
        let comma = if i + 1 < r.panel4_rows.len() { "," } else { "" };
        let _ = writeln!(
            s,
            "    {{\"idx\": {}, \"bits\": {}, \"order_n\": {}, \"targets\": {}, \"verified\": {}, \"mean_ops\": {:.2}, \"mean_s_rho\": {:.4}, \"total_restarts\": {}, \"ram_bytes\": {}, \"cold_mw_solved\": {}, \"cold_coord_aux_solved\": {}}}{}",
            row.idx, row.bits, row.order_n, row.targets, row.verified, row.mean_ops,
            row.mean_s_rho, row.total_restarts, row.ram_bytes, row.cold_mw_solved,
            row.cold_coord_aux_solved, comma
        );
    }
    s.push_str("  ]\n");
    s.push_str("}\n");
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
            other => panic!("unknown argument: {other}"),
        }
        i += 1;
    }
    let seeds_path = seeds_path.expect("--seeds <path> required");
    let out_path = out_path.expect("--out <path> required");

    let cfg = parse_seeds(Path::new(&seeds_path));
    let res = run_all_panels(&cfg);
    let json = serialize_results_json(&res);

    let out = Path::new(&out_path);
    if let Some(parent) = out.parent() {
        fs::create_dir_all(parent).expect("create out parent dir");
    }
    fs::write(out, &json).expect("write results.json");

    println!(
        "Wave 108A ({}) done in {:.1} ms | P1: {}/{} (OLS {:.4}, rho {:.4}) | P2A: {}/{} | P2B: {}/{} (OLS {:.4}) | P3A: aux {}/{} ({:.2}ms mean), leak {}/{}, cold_mw {}/{} | P3B: {}/{} dlogs, leak {}/{}, solves {} | P4: rho {}/{} ({} B, OLS {:.4})",
        res.experiment_id,
        res.total_wall_ms,
        res.panel1_summary.verified_count,
        res.panel1_summary.total_curves,
        res.panel1_summary.cdh_query_ols,
        res.panel1_summary.matched_rho_ols,
        res.panel2a_summary.cdh_from_sqdh_exact,
        res.panel2a_summary.total_pairs,
        res.panel2b_summary.verified_count,
        res.panel2b_summary.total_curves,
        res.panel2b_summary.cdh_query_ols,
        res.panel3a_summary.aux_found_count,
        res.panel3a_summary.total_curves,
        res.panel3a_summary.mean_aux_search_ms,
        res.panel3a_summary.leaking_curves_lsb_sq,
        res.panel3a_summary.leaking_curves_qr_lift,
        res.panel3a_summary.cold_mw_solved_count,
        res.panel3a_summary.total_curves,
        res.panel3b_summary.explicit_dlogs_computed,
        res.panel3b_summary.total_targets,
        res.panel3b_summary.leaking_curves_count,
        res.panel3b_summary.total_curves,
        res.panel3b_summary.cold_coord_aux_solves,
        res.panel4_summary.total_verified,
        res.panel4_summary.total_targets,
        res.panel4_summary.ram_bytes,
        res.panel4_summary.rho_ops_ols,
    );
}

#[cfg(test)]
mod tests {
    use super::ec::*;
    use super::maurer::*;
    use super::rho::*;

    #[test]
    fn test_mod_sqrt_and_crt() {
        for p in [97u64, 101, 103, 127, 4099, 65537] {
            for a in 1..25u64 {
                let sq = mod_mul(a, a, p);
                let r = mod_sqrt(sq, p).expect("square has sqrt");
                assert_eq!(mod_mul(r, r, p), sq);
            }
        }
        let (x, m) = crt_all(&[(2, 3), (3, 5), (2, 7)]);
        assert_eq!(m, 105);
        assert_eq!(x, 23);
    }

    #[test]
    fn test_maurer_wolf_aux_curve_both_n_mod_4() {
        let mut rng = SplitMix64::new(424242);
        let mut seen_mod1 = false;
        let mut seen_mod3 = false;
        while !(seen_mod1 && seen_mod3) {
            let pc = generate_prime_order_curve(12, &mut rng, true, false, 37);
            if pc.order % 4 == 1 && seen_mod1 {
                continue;
            }
            if pc.order % 4 == 3 && seen_mod3 {
                continue;
            }
            let aux = find_smooth_aux_curve(pc.order, 37, &mut rng);
            assert!(aux.max_prime_factor <= 37);
            assert_eq!(aux.curve.mul(aux.order, aux.generator), Point::Infinity);

            let k = rng.gen_range(2, pc.order - 1);
            let q = pc.curve.mul(k, pc.generator);
            let mut oracle = IdealCdhOracle::new(pc.curve, pc.generator, pc.order);
            let res = maurer_wolf_solve_aux_curve(
                pc.curve,
                pc.generator,
                pc.order,
                q,
                &aux,
                &mut oracle,
                256,
            );
            assert!(res.solved, "Maurer-Wolf must solve N mod 4 = {}", pc.order % 4);
            assert_eq!(res.k_recovered, Some(k));
            if pc.order % 4 == 1 {
                seen_mod1 = true;
            } else {
                seen_mod3 = true;
            }
        }
    }

    #[test]
    fn test_cdh_sqdh_polarization_and_direct_mult() {
        let mut rng = SplitMix64::new(13371337);
        let pc = generate_prime_order_curve(13, &mut rng, false, true, 37);
        let mut sq_o = IdealSqdhOracle::new(pc.curve, pc.generator, pc.order);
        for _ in 0..20 {
            let a = rng.gen_range(1, pc.order);
            let b = rng.gen_range(1, pc.order);
            let pa = pc.curve.mul(a, pc.generator);
            let pb = pc.curve.mul(b, pc.generator);
            let got = cdh_from_sqdh(pc.curve, pc.order, pa, pb, &mut sq_o);
            let exp = pc.curve.mul(mod_mul(a, b, pc.order), pc.generator);
            assert_eq!(got, exp);
        }
        let prim = find_primitive_root(pc.order);
        let k = rng.gen_range(2, pc.order - 1);
        let q = pc.curve.mul(k, pc.generator);
        let mut cdh_o = IdealCdhOracle::new(pc.curve, pc.generator, pc.order);
        let res = maurer_direct_mult_solve(pc.curve, pc.generator, pc.order, q, prim, &mut cdh_o);
        assert!(res.solved);
        assert_eq!(res.k_recovered, Some(k));
    }

    #[test]
    fn test_cold_proxy_fails_and_rho_succeeds() {
        let mut rng = SplitMix64::new(987654);
        let pc = generate_prime_order_curve(14, &mut rng, false, false, 37);
        let aux = find_smooth_aux_curve(pc.order, 37, &mut rng);
        let k = rng.gen_range(2, pc.order - 1);
        let q = pc.curve.mul(k, pc.generator);

        let mut proxy = ColdCoordCdhProxy::new(pc.curve);
        let mw = maurer_wolf_solve_aux_curve(
            pc.curve,
            pc.generator,
            pc.order,
            q,
            &aux,
            &mut proxy,
            16,
        );
        assert!(!mw.solved);

        let r = pollard_rho_w16_neg(pc.curve, pc.generator, pc.order, q, &mut rng);
        assert!(r.solved);
        assert_eq!(r.k_recovered, Some(k));
        assert!(r.ram_bytes < 1024);
    }
}
