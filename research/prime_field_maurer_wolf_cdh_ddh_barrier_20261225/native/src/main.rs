#![forbid(unsafe_code)]

use prime_mw_cdh_ddh::cold_ddh::run_panel3;
use prime_mw_cdh_ddh::weak_ddh::run_panel2;
use prime_mw_cdh_ddh::{run_panel1, SplitMix64};
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn parse_u64_field(json: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + needle.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end].parse::<u64>().expect("parse u64")
}

fn parse_f64_field(json: &str, key: &str) -> f64 {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + needle.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-' || c == 'e' || c == 'E'))
        .unwrap_or(after.len());
    after[..end].parse::<f64>().expect("parse f64")
}

fn parse_u32_array(json: &str, key: &str) -> Vec<u32> {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + needle.len()..];
    let lb = rest.find('[').expect("missing [");
    let rb = rest[lb..].find(']').expect("missing ]");
    let inner = &rest[lb + 1..lb + rb];
    inner
        .split(',')
        .filter_map(|tok| {
            let t = tok.trim();
            if t.is_empty() {
                None
            } else {
                Some(t.parse::<u32>().expect("parse u32 array elem"))
            }
        })
        .collect()
}

fn json_esc(s: &str) -> String {
    s.replace('\\', "\\\\").replace('"', "\\\"")
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1;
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
            other => panic!("unknown argument: {other}"),
        }
    }
    assert!(!seeds_path.is_empty() && !out_path.is_empty(), "usage: prime_mw_cdh_ddh --seeds SEEDS.json --out results.json");

    let t_total = Instant::now();
    let seeds_text = fs::read_to_string(&seeds_path).expect("read SEEDS.json");

    let s_p1_c = parse_u64_field(&seeds_text, "panel1_curve_gen");
    let s_p1_t = parse_u64_field(&seeds_text, "panel1_targets");
    let s_p1_cen = parse_u64_field(&seeds_text, "panel1_aux_census");
    let s_p1_rho = parse_u64_field(&seeds_text, "panel1_rho_walks");
    let s_p2_ssc = parse_u64_field(&seeds_text, "panel2_ss_curves");
    let s_p2_sst = parse_u64_field(&seeds_text, "panel2_ss_triples");
    let s_p2_evc = parse_u64_field(&seeds_text, "panel2_even_curves");
    let s_p2_evt = parse_u64_field(&seeds_text, "panel2_even_triples");
    let s_p3_c = parse_u64_field(&seeds_text, "panel3_curve_gen");
    let s_p3_t = parse_u64_field(&seeds_text, "panel3_triples");

    let p1_bits = parse_u32_array(&seeds_text, "panel1_curve_bits");
    let p1_targets = parse_u64_field(&seeds_text, "targets_per_curve");
    let p1_coeff = parse_f64_field(&seeds_text, "aux_smooth_coeff_half_b2");
    let p1_min_b = parse_u64_field(&seeds_text, "aux_smooth_min_bound");
    let p1_cen_n = parse_u64_field(&seeds_text, "aux_census_curves_per_n");
    let p1_rho_w = parse_u64_field(&seeds_text, "rho_walk_width") as usize;

    let p2_ss_bits = parse_u32_array(&seeds_text, "panel2_ss_bits");
    let p2_ev_bits = parse_u32_array(&seeds_text, "panel2_even_bits");
    let p2_block = &seeds_text[seeds_text.find("\"panel2_params\"").unwrap()..];
    let p2_real = parse_u64_field(p2_block, "real_triples_per_curve");
    let p2_rand = parse_u64_field(p2_block, "rand_triples_per_curve");

    let p3_bits = parse_u32_array(&seeds_text, "panel3_curve_bits");
    let p3_block = &seeds_text[seeds_text.find("\"panel3_params\"").unwrap()..];
    let p3_real = parse_u64_field(p3_block, "real_triples_per_curve");
    let p3_rand = parse_u64_field(p3_block, "rand_triples_per_curve");
    let p3_lambda = parse_f64_field(p3_block, "ridge_lambda");

    let t1 = Instant::now();
    let p1 = run_panel1(
        &p1_bits,
        p1_targets,
        p1_coeff,
        p1_min_b,
        p1_cen_n,
        p1_rho_w,
        &mut SplitMix64::new(s_p1_c),
        &mut SplitMix64::new(s_p1_t),
        &mut SplitMix64::new(s_p1_cen),
        &mut SplitMix64::new(s_p1_rho),
    );
    let p1_wall_s = t1.elapsed().as_secs_f64();

    let t2 = Instant::now();
    let p2 = run_panel2(
        &p2_ss_bits,
        &p2_ev_bits,
        p2_real,
        p2_rand,
        &mut SplitMix64::new(s_p2_ssc),
        &mut SplitMix64::new(s_p2_sst),
        &mut SplitMix64::new(s_p2_evc),
        &mut SplitMix64::new(s_p2_evt),
    );
    let p2_wall_s = t2.elapsed().as_secs_f64();

    let t3 = Instant::now();
    let p3 = run_panel3(
        &p3_bits,
        p3_real,
        p3_rand,
        p3_lambda,
        &mut SplitMix64::new(s_p3_c),
        &mut SplitMix64::new(s_p3_t),
    );
    let p3_wall_s = t3.elapsed().as_secs_f64();
    let total_wall_s = t_total.elapsed().as_secs_f64();

    // Format crisp deterministic JSON
    let mut js = String::with_capacity(65_536);
    js.push_str("{\n");
    js.push_str("  \"study_id\": \"PRIME-MAURER-WOLF-CDH-DDH-BARRIER-20261225\",\n");
    js.push_str(&format!("  \"wall_s\": {total_wall_s:.4},\n"));
    js.push_str(&format!(
        "  \"panel_wall_s\": {{\"panel1\": {p1_wall_s:.4}, \"panel2\": {p2_wall_s:.4}, \"panel3\": {p3_wall_s:.4}}},\n"
    ));

    // Panel 1 summary
    js.push_str("  \"panel1_summary\": {\n");
    js.push_str(&format!("    \"total_curves\": {},\n", p1.total_curves));
    js.push_str(&format!("    \"total_solves\": {},\n", p1.total_solves));
    js.push_str(&format!("    \"mw_verified\": {},\n", p1.mw_verified));
    js.push_str(&format!("    \"rho_verified\": {},\n", p1.rho_verified));
    js.push_str(&format!("    \"all_aux_smooth\": {},\n", p1.all_aux_smooth));
    js.push_str(&format!(
        "    \"census_total_curves\": {},\n",
        p1.census_total_curves
    ));
    js.push_str(&format!(
        "    \"census_smooth_curves\": {},\n",
        p1.census_smooth_curves
    ));
    js.push_str(&format!(
        "    \"census_smooth_fraction\": {:.6},\n",
        p1.census_smooth_fraction
    ));
    js.push_str(&format!(
        "    \"mw_cdh_ols\": {{\"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}, \"ci_low\": {:.6}, \"ci_high\": {:.6}, \"n\": {}}},\n",
        p1.mw_cdh_ols.slope, p1.mw_cdh_ols.intercept, p1.mw_cdh_ols.r2, p1.mw_cdh_ols.ci_low, p1.mw_cdh_ols.ci_high, p1.mw_cdh_ols.n
    ));
    js.push_str(&format!(
        "    \"mw_log_poly_fit_r2\": {:.6},\n",
        p1.mw_log_poly_fit_r2
    ));
    js.push_str(&format!(
        "    \"rho_steps_ols\": {{\"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}, \"ci_low\": {:.6}, \"ci_high\": {:.6}, \"n\": {}}},\n",
        p1.rho_steps_ols.slope, p1.rho_steps_ols.intercept, p1.rho_steps_ols.r2, p1.rho_steps_ols.ci_low, p1.rho_steps_ols.ci_high, p1.rho_steps_ols.n
    ));
    js.push_str(&format!(
        "    \"bits_24_mean_cdh\": {:.2},\n",
        p1.bits_24_mean_cdh
    ));
    js.push_str(&format!(
        "    \"bits_24_mean_rho\": {:.2},\n",
        p1.bits_24_mean_rho
    ));
    js.push_str(&format!(
        "    \"bits_24_rho_over_cdh\": {:.4}\n",
        p1.bits_24_rho_over_cdh
    ));
    js.push_str("  },\n");

    // Panel 1 rows
    js.push_str("  \"panel1_rows\": [\n");
    for (idx, r) in p1.rows.iter().enumerate() {
        let comma = if idx + 1 < p1.rows.len() { "," } else { "" };
        js.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"order_n\": {}, \"aux_b\": {}, \"aux_order\": {}, \"aux_lpf\": {}, \"aux_bound_b\": {}, \"aux_search_trials\": {}, \"census_smooth\": {}, \"census_sampled\": {}, \"census_frac\": {:.6}, \"census_median_lpf\": {}, \"mean_cdh_queries\": {:.2}, \"mean_mw_ec_ops\": {:.2}, \"mean_mw_wall_ms\": {:.4}, \"mean_rho_steps\": {:.2}, \"mean_rho_wall_ms\": {:.4}, \"mw_verified\": {}, \"rho_verified\": {}, \"targets\": {}}}{comma}\n",
            r.bits, r.p, r.order_n, r.aux.b_aux, r.aux.order, r.aux.lpf, r.census.bound_b,
            r.aux.search_trials, r.census.smooth_curves, r.census.sampled_curves, r.census.smooth_fraction,
            r.census.median_lpf, r.mean_cdh_queries, r.mean_mw_ec_ops, r.mean_mw_wall_ms,
            r.mean_rho_steps, r.mean_rho_wall_ms, r.mw_verified, r.rho_verified, r.targets
        ));
    }
    js.push_str("  ],\n");

    // Panel 2 summary
    js.push_str("  \"panel2_summary\": {\n");
    js.push_str(&format!("    \"ss_curves\": {},\n", p2.ss_rows.len()));
    js.push_str(&format!("    \"ss_total_real\": {},\n", p2.ss_total_real));
    js.push_str(&format!("    \"ss_total_rand\": {},\n", p2.ss_total_rand));
    js.push_str(&format!("    \"ss_tp\": {},\n", p2.ss_tp));
    js.push_str(&format!("    \"ss_fp\": {},\n", p2.ss_fp));
    js.push_str(&format!("    \"ss_advantage\": {:.6},\n", p2.ss_advantage));
    js.push_str(&format!("    \"ss_auc\": {:.6},\n", p2.ss_auc));
    js.push_str(&format!("    \"even_curves\": {},\n", p2.even_rows.len()));
    js.push_str(&format!("    \"even_total_real\": {},\n", p2.even_total_real));
    js.push_str(&format!("    \"even_total_rand\": {},\n", p2.even_total_rand));
    js.push_str(&format!("    \"even_tp\": {},\n", p2.even_tp));
    js.push_str(&format!("    \"even_fp\": {},\n", p2.even_fp));
    js.push_str(&format!("    \"even_advantage\": {:.6},\n", p2.even_advantage));
    js.push_str(&format!("    \"even_auc\": {:.6},\n", p2.even_auc));
    js.push_str(&format!("    \"even_z\": {:.4},\n", p2.even_z));
    js.push_str(&format!("    \"even_hom_verified\": {},\n", p2.even_hom_verified));
    js.push_str(&format!("    \"even_hom_total\": {}\n", p2.even_hom_total));
    js.push_str("  },\n");

    // Panel 2 rows
    js.push_str("  \"panel2_ss_rows\": [\n");
    for (idx, r) in p2.ss_rows.iter().enumerate() {
        let comma = if idx + 1 < p2.ss_rows.len() { "," } else { "" };
        js.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"order_n\": {}, \"bilinearity_ok\": {}, \"non_degenerate\": {}, \"real_tp\": {}, \"real_n\": {}, \"rand_fp\": {}, \"rand_n\": {}, \"advantage\": {:.6}, \"auc\": {:.6}}}{comma}\n",
            r.bits, r.p, r.order_n, r.bilinearity_ok, r.non_degenerate, r.real_tp, r.real_n, r.rand_fp, r.rand_n, r.advantage, r.auc
        ));
    }
    js.push_str("  ],\n");

    js.push_str("  \"panel2_even_rows\": [\n");
    for (idx, r) in p2.even_rows.iter().enumerate() {
        let comma = if idx + 1 < p2.even_rows.len() { "," } else { "" };
        js.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"order_2n\": {}, \"e0\": {}, \"hom_checks_ok\": {}, \"hom_checks_total\": {}, \"real_tp\": {}, \"real_n\": {}, \"rand_fp\": {}, \"rand_n\": {}, \"advantage\": {:.6}, \"auc\": {:.6}}}{comma}\n",
            r.bits, r.p, r.order_2n, r.e0, r.hom_checks_ok, r.hom_checks_total, r.real_tp, r.real_n, r.rand_fp, r.rand_n, r.advantage, r.auc
        ));
    }
    js.push_str("  ],\n");

    // Panel 3 summary
    js.push_str("  \"panel3_summary\": {\n");
    js.push_str(&format!("    \"total_curves\": {},\n", p3.curves.len()));
    js.push_str(&format!(
        "    \"total_real_triples\": {},\n",
        p3.total_real_triples
    ));
    js.push_str(&format!(
        "    \"total_rand_triples\": {},\n",
        p3.total_rand_triples
    ));
    js.push_str(&format!(
        "    \"total_triples\": {},\n",
        p3.total_real_triples + p3.total_rand_triples
    ));
    js.push_str(&format!("    \"s3_qr_real_mean\": {:.6},\n", p3.s3_qr_real_mean));
    js.push_str(&format!("    \"s3_qr_rand_mean\": {:.6},\n", p3.s3_qr_rand_mean));
    js.push_str(&format!("    \"s3_qr_auc\": {:.6},\n", p3.s3_qr_auc));
    js.push_str(&format!("    \"s3_qr_z\": {:.4},\n", p3.s3_qr_z));
    js.push_str(&format!("    \"mean_mi_ddh_bits\": {:.6},\n", p3.mean_mi_ddh_bits));
    js.push_str(&format!("    \"mean_mi_rand_bits\": {:.6},\n", p3.mean_mi_rand_bits));
    js.push_str(&format!(
        "    \"pooled_approx_cdh_r2\": {:.6},\n",
        p3.pooled_approx_cdh_r2
    ));
    js.push_str(&format!(
        "    \"pooled_approx_cdh_msb_acc\": {:.6},\n",
        p3.pooled_approx_cdh_msb_acc
    ));
    js.push_str(&format!("    \"min_auc\": {:.6},\n", p3.min_auc));
    js.push_str(&format!("    \"max_auc\": {:.6},\n", p3.max_auc));
    js.push_str(&format!(
        "    \"max_abs_pooled_z\": {:.4},\n",
        p3.max_abs_pooled_z
    ));
    js.push_str(&format!(
        "    \"exceed_chance_count\": {}\n",
        p3.exceed_chance_count
    ));
    js.push_str("  },\n");

    js.push_str("  \"panel3_distinguishers\": [\n");
    for (idx, d) in p3.distinguishers.iter().enumerate() {
        let comma = if idx + 1 < p3.distinguishers.len() { "," } else { "" };
        js.push_str(&format!(
            "    {{\"id\": \"{}\", \"label\": \"{}\", \"n_real\": {}, \"n_rand\": {}, \"real_mean\": {:.6}, \"rand_mean\": {:.6}, \"auc\": {:.6}, \"pooled_z\": {:.4}, \"within_null_gate\": {}}}{comma}\n",
            json_esc(&d.id), json_esc(&d.label), d.n_real, d.n_rand, d.real_mean, d.rand_mean, d.auc, d.pooled_z, d.within_null_gate
        ));
    }
    js.push_str("  ],\n");

    js.push_str("  \"panel3_curves\": [\n");
    for (idx, r) in p3.curves.iter().enumerate() {
        let comma = if idx + 1 < p3.curves.len() { "," } else { "" };
        js.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"order_n\": {}, \"mi_ddh_bits\": {:.6}, \"mi_rand_bits\": {:.6}, \"approx_cdh_r2\": {:.6}, \"max_distinguisher_abs_auc_dev\": {:.6}}}{comma}\n",
            r.bits, r.p, r.order_n, r.mi_ddh_bits, r.mi_rand_bits, r.approx_cdh_r2, r.max_distinguisher_abs_auc_dev
        ));
    }
    js.push_str("  ]\n");
    js.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create out dir");
        }
    }
    fs::write(&out_path, js).expect("write results.json");

    println!(
        "Wave 65B DONE in {total_wall_s:.3}s | P1: {}/{} MW ({:.4} slope) vs {}/{} rho ({:.4} slope) | P2: SS AUC={:.4} Even AUC={:.4} | P3: exceed={}/8, AUC=[{:.4},{:.4}], max|Z|={:.3}",
        p1.mw_verified, p1.total_solves, p1.mw_cdh_ols.slope,
        p1.rho_verified, p1.total_solves, p1.rho_steps_ols.slope,
        p2.ss_auc, p2.even_auc,
        p3.exceed_chance_count, p3.min_auc, p3.max_auc, p3.max_abs_pooled_z
    );
}
