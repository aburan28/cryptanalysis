#![forbid(unsafe_code)]

use prime_higher_diff_ai::{
    Panel1Result, Panel2AResult, Panel2BResult, Panel3Result, run_panel1, run_panel2a, run_panel2b,
    run_panel3,
};
use std::collections::HashMap;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn parse_u64_field(json: &str, key: &str) -> u64 {
    let pat = format!("\"{key}\"");
    let pos = json.find(&pat).unwrap_or_else(|| panic!("missing key {key}"));
    let after = &json[pos + pat.len()..];
    let colon = after.find(':').expect("missing colon");
    let rest = after[colon + 1..].trim_start();
    let end = rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len());
    rest[..end].parse::<u64>().expect("invalid u64")
}

fn parse_f64_field(json: &str, key: &str) -> f64 {
    let pat = format!("\"{key}\"");
    let pos = json.find(&pat).unwrap_or_else(|| panic!("missing key {key}"));
    let after = &json[pos + pat.len()..];
    let colon = after.find(':').expect("missing colon");
    let rest = after[colon + 1..].trim_start();
    let end = rest
        .find(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-'))
        .unwrap_or(rest.len());
    rest[..end].parse::<f64>().expect("invalid f64")
}

fn parse_u32_array_in_block(json: &str, block: &str, key: &str) -> Vec<u32> {
    let bpos = json.find(&format!("\"{block}\"")).expect("missing block");
    let sub = &json[bpos..];
    let kpos = sub.find(&format!("\"{key}\"")).expect("missing key");
    let sub2 = &sub[kpos..];
    let lb = sub2.find('[').expect("missing [");
    let rb = sub2.find(']').expect("missing ]");
    sub2[lb + 1..rb]
        .split(',')
        .filter(|s| !s.trim().is_empty())
        .map(|s| s.trim().parse::<u32>().expect("invalid u32"))
        .collect()
}

fn parse_usize_array(json: &str, key: &str) -> Vec<usize> {
    let kpos = json.find(&format!("\"{key}\"")).expect("missing key");
    let sub = &json[kpos..];
    let lb = sub.find('[').expect("missing [");
    let rb = sub.find(']').expect("missing ]");
    sub[lb + 1..rb]
        .split(',')
        .filter(|s| !s.trim().is_empty())
        .map(|s| s.trim().parse::<usize>().expect("invalid usize"))
        .collect()
}

fn fmt_pairs_usize(pairs: &[(usize, usize)]) -> String {
    let inner: Vec<String> = pairs.iter().map(|(a, b)| format!("[{a},{b}]")).collect();
    format!("[{}]", inner.join(","))
}

fn fmt_pairs_f64(pairs: &[(usize, f64)]) -> String {
    let inner: Vec<String> = pairs.iter().map(|(a, b)| format!("[{a},{b:.4}]")).collect();
    format!("[{}]", inner.join(","))
}

fn write_results_json(
    out_path: &Path,
    p1: &Panel1Result,
    p2a: &Panel2AResult,
    p2b: &Panel2BResult,
    p3: &Panel3Result,
    wall_s: f64,
) {
    let mut s = String::with_capacity(131_072);
    s.push_str("{\n");
    s.push_str("  \"study_id\": \"PRIME-HIGHER-DIFF-ALG-IMMUNITY-20261225\",\n");
    s.push_str(&format!("  \"wall_s\": {wall_s:.4},\n"));

    // Panel 1 summary
    let p1_max_fp_vanish = p1
        .fp_agg
        .iter()
        .map(|r| (r.ec_zeros as f64) / (r.evals as f64))
        .fold(0.0f64, f64::max);
    let p1_max_fp_chi2_df = p1
        .fp_agg
        .iter()
        .map(|r| r.ec_chi2_pooled / 15.0)
        .fold(0.0f64, f64::max);
    let p1_min_fp_chi2_df = p1
        .fp_agg
        .iter()
        .map(|r| r.ec_chi2_pooled / 15.0)
        .fold(f64::INFINITY, f64::min);
    let p1_max_xor_bias = p1
        .xor_agg
        .iter()
        .map(|r| r.ec_bias)
        .fold(0.0f64, f64::max);
    let p1_max_xor_z = p1
        .xor_agg
        .iter()
        .map(|r| r.ec_z)
        .fold(0.0f64, f64::max);
    let p1_null_max_xor_z = p1
        .xor_agg
        .iter()
        .map(|r| r.null_z)
        .fold(0.0f64, f64::max);
    let poly_all_vanish_d1 = p1
        .poly_controls
        .iter()
        .all(|c| c.fp_vanish_at_deg_plus_1 == c.evals && c.fp_vanish_at_deg == 0);
    let anf_all_vanish_d1 = p1
        .poly_controls
        .iter()
        .all(|c| c.anf_vanish_at_deg_plus_1 == c.anf_evals);

    s.push_str("  \"panel1_summary\": {\n");
    s.push_str(&format!("    \"total_curves\": {},\n", p1.curves.len()));
    s.push_str(&format!("    \"total_fp_evals\": {},\n", p1.total_fp_evals));
    s.push_str(&format!("    \"total_xor_evals\": {},\n", p1.total_xor_evals));
    s.push_str(&format!("    \"fp_crosscheck_mismatches\": {},\n", p1.fp_crosscheck_mismatches));
    s.push_str(&format!("    \"max_fp_vanish_rate\": {p1_max_fp_vanish:.6},\n"));
    s.push_str(&format!("    \"min_fp_chi2_over_df\": {p1_min_fp_chi2_df:.6},\n"));
    s.push_str(&format!("    \"max_fp_chi2_over_df\": {p1_max_fp_chi2_df:.6},\n"));
    s.push_str(&format!("    \"max_xor_pooled_bias\": {p1_max_xor_bias:.6},\n"));
    s.push_str(&format!("    \"max_xor_pooled_z\": {p1_max_xor_z:.4},\n"));
    s.push_str(&format!("    \"null_max_xor_pooled_z\": {p1_null_max_xor_z:.4},\n"));
    s.push_str(&format!("    \"poly_control_all_exact\": {poly_all_vanish_d1},\n"));
    s.push_str(&format!("    \"anf_control_all_exact\": {anf_all_vanish_d1}\n"));
    s.push_str("  },\n");

    s.push_str("  \"panel1_fp_orders\": [\n");
    for (i, r) in p1.fp_agg.iter().enumerate() {
        let comma = if i + 1 < p1.fp_agg.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"order_d\":{},\"evals\":{},\"ec_zeros\":{},\"null_zeros\":{},\"ec_chi2_pooled\":{:.4},\"null_chi2_pooled\":{:.4},\"ec_lsb_bias\":{:.6},\"null_lsb_bias\":{:.6},\"max_curve_chi2_ec\":{:.4},\"max_curve_chi2_null\":{:.4}}}{comma}\n",
            r.order_d, r.evals, r.ec_zeros, r.null_zeros, r.ec_chi2_pooled, r.null_chi2_pooled,
            r.ec_lsb_bias, r.null_lsb_bias, r.max_curve_chi2_ec, r.max_curve_chi2_null
        ));
    }
    s.push_str("  ],\n");

    s.push_str("  \"panel1_xor_orders\": [\n");
    for (i, r) in p1.xor_agg.iter().enumerate() {
        let comma = if i + 1 < p1.xor_agg.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"order_d\":{},\"bit\":\"{}\",\"evals\":{},\"ec_zero_rate\":{:.6},\"ec_bias\":{:.6},\"ec_z\":{:.4},\"null_zero_rate\":{:.6},\"null_bias\":{:.6},\"null_z\":{:.4},\"max_curve_z_ec\":{:.4},\"max_curve_z_null\":{:.4}}}{comma}\n",
            r.order_d, r.bit_name, r.evals, r.ec_zero_rate, r.ec_bias, r.ec_z,
            r.null_zero_rate, r.null_bias, r.null_z, r.max_curve_z_ec, r.max_curve_z_null
        ));
    }
    s.push_str("  ],\n");

    s.push_str("  \"panel1_poly_controls\": [\n");
    for (i, r) in p1.poly_controls.iter().enumerate() {
        let comma = if i + 1 < p1.poly_controls.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"poly_deg\":{},\"evals\":{},\"fp_vanish_at_deg\":{},\"fp_vanish_at_deg_plus_1\":{},\"anf_evals\":{},\"anf_vanish_at_deg_plus_1\":{}}}{comma}\n",
            r.poly_deg, r.evals, r.fp_vanish_at_deg, r.fp_vanish_at_deg_plus_1, r.anf_evals, r.anf_vanish_at_deg_plus_1
        ));
    }
    s.push_str("  ],\n");

    // Panel 2A summary & rows
    s.push_str("  \"panel2a_summary\": {\n");
    s.push_str(&format!("    \"total_curves\": {},\n", p2a.rows.len()));
    s.push_str(&format!("    \"planted_all_ai_eq_2\": {},\n", p2a.planted_all_ai_eq_2));
    s.push_str(&format!("    \"ec_matches_null_count\": {}\n", p2a.ec_matches_null_count));
    s.push_str("  },\n");

    s.push_str("  \"panel2a_rows\": [\n");
    for (i, r) in p2a.rows.iter().enumerate() {
        let comma = if i + 1 < p2a.rows.len() { "," } else { "" };
        let null_str: Vec<String> = r.null_ais.iter().map(|v| v.to_string()).collect();
        s.push_str(&format!(
            "    {{\"family\":\"{}\",\"bits\":{},\"p\":{},\"order\":{},\"domain_size\":{},\"max_deg\":{},\"ai_lsb\":{},\"ai_msb\":{},\"ai_planted_deg2\":{},\"planted_ann_deg1\":{},\"planted_ann_deg2\":{},\"null_ais\":[{}],\"null_ai_mean\":{:.4},\"lsb_ann_below_ai\":{},\"msb_ann_below_ai\":{}}}{comma}\n",
            r.family, r.bits, r.p, r.order, r.domain_size, r.max_deg, r.ai_lsb, r.ai_msb,
            r.ai_planted_deg2, r.planted_ann_deg1, r.planted_ann_deg2, null_str.join(","),
            r.null_ai_mean, r.lsb_ann_below_ai, r.msb_ann_below_ai
        ));
    }
    s.push_str("  ],\n");

    // Panel 2B summary
    s.push_str("  \"panel2b_summary\": {\n");
    s.push_str(&format!("    \"natural_cells_total\": {},\n", p2b.natural_cells.len()));
    s.push_str(&format!("    \"natural_non_zero_sum_count\": {},\n", p2b.natural_non_zero_sum_count));
    s.push_str(&format!("    \"natural_non_zero_sum_all_exact\": {},\n", p2b.natural_non_zero_sum_all_exact));
    s.push_str(&format!("    \"zero_sum_cells_total\": {},\n", p2b.zero_sum_cells.len()));
    s.push_str(&format!("    \"zero_sum_all_exact\": {}\n", p2b.zero_sum_all_exact));
    s.push_str("  },\n");

    // Panel 2B compact summary by (fb_family, fb_size)
    let mut p2b_grp: HashMap<(String, usize), (usize, usize, usize, usize)> = HashMap::new();
    for c in p2b.natural_cells.iter().chain(p2b.zero_sum_cells.iter()) {
        let e = p2b_grp
            .entry((c.fb_family.clone(), c.fb_size))
            .or_insert((0, 0, 0, 0));
        e.0 += 1;
        e.1 += usize::from(c.sum_is_infinity);
        e.2 += c.nullity_at_b;
        e.3 += c.exact_ai_rr;
    }
    let mut p2b_keys: Vec<(String, usize)> = p2b_grp.keys().cloned().collect();
    p2b_keys.sort();
    s.push_str("  \"panel2b_by_family_size\": [\n");
    for (i, k) in p2b_keys.iter().enumerate() {
        let (cnt, sum_inf, null_b_sum, ai_sum) = p2b_grp[k];
        let comma = if i + 1 < p2b_keys.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"fb_family\":\"{}\",\"fb_size\":{},\"cells\":{},\"sum_is_infinity_count\":{},\"total_nullity_at_b\":{},\"mean_exact_ai_rr\":{:.4}}}{comma}\n",
            k.0, k.1, cnt, sum_inf, null_b_sum, (ai_sum as f64) / (cnt as f64)
        ));
    }
    s.push_str("  ],\n");

    // Panel 3 summary
    let fp_sub: Vec<_> = p3.fp_rows.iter().filter(|r| r.sub_periodic).collect();
    let f2_sub: Vec<_> = p3.f2_rows.iter().filter(|r| r.sub_periodic).collect();
    let fp_mean_ratio = fp_sub.iter().map(|r| r.ec_lc_ratio).sum::<f64>() / (fp_sub.len() as f64);
    let fp_null_ratio = fp_sub.iter().map(|r| r.null_lc_ratio).sum::<f64>() / (fp_sub.len() as f64);
    let fp_min_ratio = fp_sub.iter().map(|r| r.ec_lc_ratio).fold(f64::INFINITY, f64::min);
    let fp_max_ratio = fp_sub.iter().map(|r| r.ec_lc_ratio).fold(0.0f64, f64::max);
    let f2_mean_ratio = f2_sub.iter().map(|r| r.ec_lc_ratio).sum::<f64>() / (f2_sub.len() as f64);
    let f2_null_ratio = f2_sub.iter().map(|r| r.null_lc_ratio).sum::<f64>() / (f2_sub.len() as f64);
    let f2_min_ratio = f2_sub.iter().map(|r| r.ec_lc_ratio).fold(f64::INFINITY, f64::min);
    let f2_max_ratio = f2_sub.iter().map(|r| r.ec_lc_ratio).fold(0.0f64, f64::max);

    // Min Stamp-Martin ratio at k=8 across sub-periodic F_2 rows
    let min_sm_k8_ratio = f2_sub
        .iter()
        .map(|r| {
            let v = r.sm_ec.iter().find(|&&(k, _)| k == 8).map(|&(_, v)| v).unwrap_or(0);
            (v as f64) / (r.length_t as f64)
        })
        .fold(f64::INFINITY, f64::min);
    let mean_sm_k8_ratio = f2_sub
        .iter()
        .map(|r| {
            let v = r.sm_ec.iter().find(|&&(k, _)| k == 8).map(|&(_, v)| v).unwrap_or(0);
            (v as f64) / (r.length_t as f64)
        })
        .sum::<f64>()
        / (f2_sub.len() as f64);
    let mean_sm_null_k8_ratio = f2_sub
        .iter()
        .map(|r| {
            let v = r.sm_null_mean.iter().find(|&&(k, _)| k == 8).map(|&(_, v)| v).unwrap_or(0.0);
            v / (r.length_t as f64)
        })
        .sum::<f64>()
        / (f2_sub.len() as f64);

    let lfsr_fp_all_16 = p3.fp_rows.iter().all(|r| r.lfsr_ctrl_lc == 16);
    let lfsr_f2_all_16 = p3.f2_rows.iter().all(|r| r.lfsr_ctrl_lc == 16);
    let anomalous_all_lc2 = p3
        .anomalous_rows
        .iter()
        .all(|r| r.psi_lc_fp == 2 && r.psi_homomorphism_verified && r.psi_delta2_zero_count == r.length_t - 2);
    let noisy_periodic_all_collapsed = p3
        .noisy_periodic_ctrls
        .iter()
        .all(|c| c.sm_k0 >= c.length_t - 16 && c.sm_k4 <= 16);

    s.push_str("  \"panel3_summary\": {\n");
    s.push_str(&format!("    \"fp_subperiodic_rows\": {},\n", fp_sub.len()));
    s.push_str(&format!("    \"f2_subperiodic_rows\": {},\n", f2_sub.len()));
    s.push_str(&format!("    \"fp_mean_lc_ratio\": {fp_mean_ratio:.6},\n"));
    s.push_str(&format!("    \"fp_null_lc_ratio\": {fp_null_ratio:.6},\n"));
    s.push_str(&format!("    \"fp_min_lc_ratio\": {fp_min_ratio:.6},\n"));
    s.push_str(&format!("    \"fp_max_lc_ratio\": {fp_max_ratio:.6},\n"));
    s.push_str(&format!("    \"f2_mean_lc_ratio\": {f2_mean_ratio:.6},\n"));
    s.push_str(&format!("    \"f2_null_lc_ratio\": {f2_null_ratio:.6},\n"));
    s.push_str(&format!("    \"f2_min_lc_ratio\": {f2_min_ratio:.6},\n"));
    s.push_str(&format!("    \"f2_max_lc_ratio\": {f2_max_ratio:.6},\n"));
    s.push_str(&format!("    \"min_stamp_martin_k8_ratio\": {min_sm_k8_ratio:.6},\n"));
    s.push_str(&format!("    \"mean_stamp_martin_k8_ratio\": {mean_sm_k8_ratio:.6},\n"));
    s.push_str(&format!("    \"mean_stamp_martin_null_k8_ratio\": {mean_sm_null_k8_ratio:.6},\n"));
    s.push_str(&format!("    \"lfsr_fp_all_16\": {lfsr_fp_all_16},\n"));
    s.push_str(&format!("    \"lfsr_f2_all_16\": {lfsr_f2_all_16},\n"));
    s.push_str(&format!("    \"anomalous_curves_total\": {},\n", p3.anomalous_rows.len()));
    s.push_str(&format!("    \"anomalous_all_lc2\": {anomalous_all_lc2},\n"));
    s.push_str(&format!("    \"noisy_periodic_all_collapsed\": {noisy_periodic_all_collapsed},\n"));
    s.push_str(&format!("    \"all_recurrences_verified\": {},\n", p3.all_recurrences_verified));
    s.push_str(&format!("    \"total_rho_solves\": {},\n", p3.total_rho_solves));
    s.push_str(&format!("    \"total_rho_verified\": {},\n", p3.total_rho_verified));
    s.push_str(&format!("    \"total_rho_restarts\": {}\n", p3.total_rho_restarts));
    s.push_str("  },\n");

    s.push_str("  \"panel3_fp_rows\": [\n");
    for (i, r) in p3.fp_rows.iter().enumerate() {
        let comma = if i + 1 < p3.fp_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"family\":\"{}\",\"bits\":{},\"p\":{},\"order\":{},\"length_t\":{},\"sub_periodic\":{},\"ec_lc\":{},\"ec_lc_ratio\":{:.6},\"null_lc_mean\":{:.4},\"null_lc_ratio\":{:.6},\"lfsr_ctrl_lc\":{},\"k_err_min_lc\":{}}}{comma}\n",
            r.family, r.bits, r.p, r.order, r.length_t, r.sub_periodic, r.ec_lc, r.ec_lc_ratio,
            r.null_lc_mean, r.null_lc_ratio, r.lfsr_ctrl_lc, fmt_pairs_usize(&r.k_err_min_lc)
        ));
    }
    s.push_str("  ],\n");

    s.push_str("  \"panel3_f2_rows\": [\n");
    for (i, r) in p3.f2_rows.iter().enumerate() {
        let comma = if i + 1 < p3.f2_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"family\":\"{}\",\"bits\":{},\"p\":{},\"order\":{},\"length_t\":{},\"sub_periodic\":{},\"ec_lc\":{},\"ec_lc_ratio\":{:.6},\"null_lc_mean\":{:.4},\"null_lc_ratio\":{:.6},\"lfsr_ctrl_lc\":{},\"k_err_min_lc\":{},\"sm_ec\":{},\"sm_null_mean\":{}}}{comma}\n",
            r.family, r.bits, r.p, r.order, r.length_t, r.sub_periodic, r.ec_lc, r.ec_lc_ratio,
            r.null_lc_mean, r.null_lc_ratio, r.lfsr_ctrl_lc, fmt_pairs_usize(&r.k_err_min_lc),
            fmt_pairs_usize(&r.sm_ec), fmt_pairs_f64(&r.sm_null_mean)
        ));
    }
    s.push_str("  ],\n");

    s.push_str("  \"panel3_anomalous_rows\": [\n");
    for (i, r) in p3.anomalous_rows.iter().enumerate() {
        let comma = if i + 1 < p3.anomalous_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"bits\":{},\"p\":{},\"lift_cb\":{},\"psi_gen\":{},\"length_t\":{},\"psi_homomorphism_verified\":{},\"psi_delta2_zero_count\":{},\"psi_lc_fp\":{},\"raw_x_lc_fp\":{}}}{comma}\n",
            r.bits, r.p, r.lift_cb, r.psi_gen, r.length_t, r.psi_homomorphism_verified,
            r.psi_delta2_zero_count, r.psi_lc_fp, r.raw_x_lc_fp
        ));
    }
    s.push_str("  ],\n");

    s.push_str("  \"panel3_noisy_periodic_ctrls\": [\n");
    for (i, r) in p3.noisy_periodic_ctrls.iter().enumerate() {
        let comma = if i + 1 < p3.noisy_periodic_ctrls.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"length_t\":{},\"period\":{},\"flipped_bits\":{},\"sm_k0\":{},\"sm_k4\":{}}}{comma}\n",
            r.length_t, r.period, r.flipped_bits, r.sm_k0, r.sm_k4
        ));
    }
    s.push_str("  ],\n");

    s.push_str("  \"rho_by_bits\": [\n");
    for (i, r) in p3.rho_by_bits.iter().enumerate() {
        let comma = if i + 1 < p3.rho_by_bits.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"bits\":{},\"solves\":{},\"verified\":{},\"restarts\":{},\"mean_ops\":{:.2},\"mean_s_rho\":{:.4},\"bm_window_s_ratio\":{:.2}}}{comma}\n",
            r.bits, r.solves, r.verified, r.restarts, r.mean_ops, r.mean_s_rho, r.bm_window_s_ratio
        ));
    }
    s.push_str("  ]\n");
    s.push_str("}\n");

    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("create out dir");
    }
    fs::write(out_path, s).expect("write results.json");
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
    assert!(!seeds_path.is_empty(), "--seeds is required");
    assert!(!out_path.is_empty(), "--out is required");

    let t0 = Instant::now();
    let seeds_json = fs::read_to_string(&seeds_path).expect("read SEEDS.json");

    let p1 = run_panel1(
        parse_u64_field(&seeds_json, "panel1_curve_gen_generic"),
        parse_u64_field(&seeds_json, "panel1_curve_gen_j0"),
        parse_u64_field(&seeds_json, "panel1_fp_diff_samples"),
        parse_u64_field(&seeds_json, "panel1_xor_diff_samples"),
        parse_u64_field(&seeds_json, "panel1_random_null"),
        parse_u64_field(&seeds_json, "panel1_poly_pos_control"),
        &parse_u32_array_in_block(&seeds_json, "panel1_bit_schedule", "generic"),
        &parse_u32_array_in_block(&seeds_json, "panel1_bit_schedule", "j0"),
        &parse_usize_array(&seeds_json, "fp_orders"),
        parse_u64_field(&seeds_json, "fp_samples_per_curve_order") as usize,
        parse_u64_field(&seeds_json, "fp_hist_bins") as usize,
        &parse_usize_array(&seeds_json, "xor_orders"),
        parse_u64_field(&seeds_json, "xor_samples_per_curve_order") as usize,
        &parse_usize_array(&seeds_json, "poly_control_degrees"),
        parse_u64_field(&seeds_json, "poly_control_samples_per_curve_deg") as usize,
    );

    let p2a = run_panel2a(
        parse_u64_field(&seeds_json, "panel2a_curve_gen_generic"),
        parse_u64_field(&seeds_json, "panel2a_curve_gen_j0"),
        parse_u64_field(&seeds_json, "panel2a_random_bool_null"),
        &parse_u32_array_in_block(&seeds_json, "panel2a_bit_schedule", "generic"),
        &parse_u32_array_in_block(&seeds_json, "panel2a_bit_schedule", "j0"),
        parse_f64_field(&seeds_json, "min_prime_fraction_of_2_pow_b"),
        parse_u64_field(&seeds_json, "random_null_replicates") as usize,
    );

    let p2b = run_panel2b(
        &p1.curves,
        parse_u64_field(&seeds_json, "panel2b_random_fb"),
        &parse_usize_array(&seeds_json, "factor_base_sizes"),
        &["interval_x", "qr_coset_x", "random_x"],
    );

    let p3 = run_panel3(
        parse_u64_field(&seeds_json, "panel3_curve_gen_generic"),
        parse_u64_field(&seeds_json, "panel3_curve_gen_j0"),
        parse_u64_field(&seeds_json, "panel3_anomalous_curve_gen"),
        parse_u64_field(&seeds_json, "panel3_random_null"),
        parse_u64_field(&seeds_json, "panel3_k_error_perturb"),
        parse_u64_field(&seeds_json, "panel3_lfsr_control"),
        parse_u64_field(&seeds_json, "panel3_rho_targets"),
        parse_u64_field(&seeds_json, "panel3_rho_walks"),
        &parse_u32_array_in_block(&seeds_json, "panel3_bit_schedule", "generic"),
        &parse_u32_array_in_block(&seeds_json, "panel3_bit_schedule", "j0"),
        &parse_u32_array_in_block(&seeds_json, "panel3_bit_schedule", "anomalous"),
        &parse_usize_array(&seeds_json, "fp_lengths"),
        &parse_usize_array(&seeds_json, "f2_lengths"),
        &parse_usize_array(&seeds_json, "k_error_values"),
        &parse_usize_array(&seeds_json, "stamp_martin_k_values"),
        parse_u64_field(&seeds_json, "perturb_trials_per_k") as usize,
        parse_u64_field(&seeds_json, "random_null_replicates") as usize,
        &p1.curves,
        parse_u64_field(&seeds_json, "rho_targets_per_curve") as usize,
    );

    let wall_s = t0.elapsed().as_secs_f64();
    write_results_json(Path::new(&out_path), &p1, &p2a, &p2b, &p3, wall_s);
    println!(
        "Wave 52D probe finished in {wall_s:.3}s -> {out_path} (P1: {} Fp / {} F2 evals; P2A: {} curves, planted_ai2={}; P2B: {} nat + {} zero-sum; P3: {}/{} rho verified)",
        p1.total_fp_evals,
        p1.total_xor_evals,
        p2a.rows.len(),
        p2a.planted_all_ai_eq_2,
        p2b.natural_cells.len(),
        p2b.zero_sum_cells.len(),
        p3.total_rho_verified,
        p3.total_rho_solves,
    );
}
