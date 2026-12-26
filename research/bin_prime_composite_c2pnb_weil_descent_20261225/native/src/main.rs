#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use bin_c2pnb_weil_descent::{
    audit_deployed_standards, ols_fit, run_panel1_n3_curve, run_panel1_n4_curve,
    run_panel2_c2pnb_audit, run_panel3_f2q_curve, run_panel3_fp_curve, OlsFit, SplitMix64,
};

fn fmt_ols(o: &OlsFit) -> String {
    format!(
        "{{\"n\":{},\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"se_slope\":{:.6},\"ci95_lo\":{:.6},\"ci95_hi\":{:.6}}}",
        o.n, o.slope, o.intercept, o.r2, o.se_slope, o.ci95_lo, o.ci95_hi
    )
}

fn parse_u64_field(json: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + needle.len()..];
    let colon = rest.find(':').unwrap();
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end].parse::<u64>().unwrap()
}

fn parse_u32_array(json: &str, key: &str) -> Vec<u32> {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing array {key}"));
    let rest = &json[pos + needle.len()..];
    let lb = rest.find('[').unwrap();
    let rb = rest.find(']').unwrap();
    rest[lb + 1..rb]
        .split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u32>().unwrap())
        .collect()
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = PathBuf::from("SEEDS.json");
    let mut out_path = PathBuf::from("out/results.json");
    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = PathBuf::from(&args[i]);
            }
            "--out" => {
                i += 1;
                out_path = PathBuf::from(&args[i]);
            }
            other => panic!("unknown flag: {other}"),
        }
        i += 1;
    }

    let t0 = Instant::now();
    let seeds_text = fs::read_to_string(&seeds_path).expect("read SEEDS.json");

    let n3_ks = parse_u32_array(&seeds_text, "panel1_n3_k_values");
    let n4_ks = parse_u32_array(&seeds_text, "panel1_n4_k_values");
    let fp_bits = parse_u32_array(&seeds_text, "panel3_fp_bits");
    let f2q_degs = parse_u32_array(&seeds_text, "panel3_f2q_degrees");
    let extra_margin = parse_u64_field(&seeds_text, "extra_relations_margin") as usize;
    let s3_samples = parse_u64_field(&seeds_text, "s3_n2_layer_samples") as usize;
    let rho_targets = parse_u64_field(&seeds_text, "rho_targets_per_curve") as usize;
    let fp_m2_count = parse_u64_field(&seeds_text, "panel3_fp_m2_count") as usize;

    let mut rng_n3_c = SplitMix64::new(parse_u64_field(&seeds_text, "panel1_n3_curve_gen"));
    let mut rng_n3_t = SplitMix64::new(parse_u64_field(&seeds_text, "panel1_n3_targets"));
    let mut rng_n3_r = SplitMix64::new(parse_u64_field(&seeds_text, "panel1_n3_relations"));
    let mut rng_n3_rho = SplitMix64::new(parse_u64_field(&seeds_text, "panel1_n3_rho"));

    let mut rng_n4_c = SplitMix64::new(parse_u64_field(&seeds_text, "panel1_n4_curve_gen"));
    let mut rng_n4_t = SplitMix64::new(parse_u64_field(&seeds_text, "panel1_n4_targets"));
    let mut rng_n4_r = SplitMix64::new(parse_u64_field(&seeds_text, "panel1_n4_relations"));
    let mut rng_n4_rho = SplitMix64::new(parse_u64_field(&seeds_text, "panel1_n4_rho"));

    let mut rng_fp_c = SplitMix64::new(parse_u64_field(&seeds_text, "panel3_fp_curve_gen"));
    let mut rng_fp_rho = SplitMix64::new(parse_u64_field(&seeds_text, "panel3_fp_rho"));
    let mut rng_fp_m2 = SplitMix64::new(parse_u64_field(&seeds_text, "panel3_fp_m2_ic"));
    let mut rng_f2q_c = SplitMix64::new(parse_u64_field(&seeds_text, "panel3_f2q_curve_gen"));
    let mut rng_f2q_rho = SplitMix64::new(parse_u64_field(&seeds_text, "panel3_f2q_rho"));

    // ---- Panel 1: n = 3 & n = 4 Composite Binary Weil Descent ----
    let t_p1 = Instant::now();
    let mut n3_rows = Vec::new();
    for (idx, &k) in n3_ks.iter().enumerate() {
        n3_rows.push(run_panel1_n3_curve(
            idx,
            k,
            extra_margin,
            rho_targets,
            &mut rng_n3_c,
            &mut rng_n3_t,
            &mut rng_n3_r,
            &mut rng_n3_rho,
        ));
    }

    let mut n4_rows = Vec::new();
    for (idx, &k) in n4_ks.iter().enumerate() {
        n4_rows.push(run_panel1_n4_curve(
            idx,
            k,
            extra_margin,
            s3_samples,
            rho_targets,
            &mut rng_n4_c,
            &mut rng_n4_t,
            &mut rng_n4_r,
            &mut rng_n4_rho,
        ));
    }
    let p1_ms = t_p1.elapsed().as_secs_f64() * 1000.0;

    // Panel 1 OLS fits
    let n3_x: Vec<f64> = n3_rows.iter().map(|r| (r.subgroup_r as f64).log2()).collect();
    let n3_ic_ops_y: Vec<f64> = n3_rows.iter().map(|r| (r.ic_total_ops as f64).log2()).collect();
    let n3_trials_y: Vec<f64> = n3_rows.iter().map(|r| (r.s4_trials as f64).log2()).collect();
    let n3_rho_ops_y: Vec<f64> = n3_rows.iter().map(|r| r.rho_mean_ops.log2()).collect();
    let n3_rho_steps_y: Vec<f64> = n3_rows.iter().map(|r| r.rho_mean_steps.log2()).collect();
    let ols_n3_ic_ops = ols_fit(&n3_x, &n3_ic_ops_y);
    let ols_n3_trials = ols_fit(&n3_x, &n3_trials_y);
    let ols_n3_rho_ops = ols_fit(&n3_x, &n3_rho_ops_y);
    let ols_n3_rho_steps = ols_fit(&n3_x, &n3_rho_steps_y);

    let n4_x: Vec<f64> = n4_rows.iter().map(|r| (r.subgroup_r as f64).log2()).collect();
    let n4_fb_y: Vec<f64> = n4_rows.iter().map(|r| (r.fb_size as f64).log2()).collect();
    let n4_targets_y: Vec<f64> = n4_rows.iter().map(|r| (r.target_trials as f64).log2()).collect();
    let n4_rho_steps_y: Vec<f64> = n4_rows.iter().map(|r| r.rho_mean_steps.log2()).collect();
    let ols_n4_fb = ols_fit(&n4_x, &n4_fb_y);
    let ols_n4_targets = ols_fit(&n4_x, &n4_targets_y);
    let ols_n4_rho_steps = ols_fit(&n4_x, &n4_rho_steps_y);

    // Calibrated n=3 per-trial cost in EC-step units from k=6 rung
    let n3_k6_trial_ratio: f64 = {
        let mut sum = 0.0f64;
        let mut cnt = 0.0f64;
        for r in &n3_rows {
            if r.k == 6 {
                let ops_per_trial = (r.ic_rel_ops as f64) / (r.s4_trials as f64);
                let ops_per_rho_step = r.rho_mean_ops / r.rho_mean_steps;
                sum += ops_per_trial / ops_per_rho_step;
                cnt += 1.0;
            }
        }
        sum / cnt.max(1.0)
    };

    // ---- Panel 2: Complete ANSI X9.62 c2pnb176..368 Audit ----
    let (p2_summaries, p2_rows) = run_panel2_c2pnb_audit(n3_k6_trial_ratio);

    // ---- Panel 3: Prime-Field E(F_p) & Prime-Degree E(F_{2^q}) Immunity ----
    let t_p3 = Instant::now();
    let mut fp_rows = Vec::new();
    for (idx, &b) in fp_bits.iter().enumerate() {
        let run_m2 = idx < fp_m2_count;
        fp_rows.push(run_panel3_fp_curve(
            idx,
            b,
            run_m2,
            rho_targets,
            &mut rng_fp_c,
            &mut rng_fp_rho,
            &mut rng_fp_m2,
        ));
    }
    let mut f2q_rows = Vec::new();
    for (idx, &q) in f2q_degs.iter().enumerate() {
        f2q_rows.push(run_panel3_f2q_curve(
            idx,
            q,
            rho_targets,
            &mut rng_f2q_c,
            &mut rng_f2q_rho,
        ));
    }
    let std_rows = audit_deployed_standards();
    let p3_ms = t_p3.elapsed().as_secs_f64() * 1000.0;

    let fp_x: Vec<f64> = fp_rows.iter().map(|r| (r.order_r as f64).log2()).collect();
    let fp_rho_steps_y: Vec<f64> = fp_rows.iter().map(|r| r.rho_mean_steps.log2()).collect();
    let fp_rho_ops_y: Vec<f64> = fp_rows.iter().map(|r| r.rho_mean_ops.log2()).collect();
    let ols_fp_rho_steps = ols_fit(&fp_x, &fp_rho_steps_y);
    let ols_fp_rho_ops = ols_fit(&fp_x, &fp_rho_ops_y);

    let m2_x: Vec<f64> = fp_rows
        .iter()
        .filter(|r| r.m2_ran)
        .map(|r| (r.order_r as f64).log2())
        .collect();
    let m2_lb_y: Vec<f64> = fp_rows
        .iter()
        .filter(|r| r.m2_ran)
        .map(|r| (r.m2_ideal_oracle_lb as f64).log2())
        .collect();
    let m2_act_y: Vec<f64> = fp_rows
        .iter()
        .filter(|r| r.m2_ran)
        .map(|r| (r.m2_actual_ops as f64).log2())
        .collect();
    let ols_fp_m2_oracle_lb = ols_fit(&m2_x, &m2_lb_y);
    let ols_fp_m2_actual = ols_fit(&m2_x, &m2_act_y);

    let f2q_x: Vec<f64> = f2q_rows.iter().map(|r| (r.subgroup_r as f64).log2()).collect();
    let f2q_rho_steps_y: Vec<f64> = f2q_rows.iter().map(|r| r.rho_mean_steps.log2()).collect();
    let ols_f2q_rho_steps = ols_fit(&f2q_x, &f2q_rho_steps_y);

    let total_ms = t0.elapsed().as_secs_f64() * 1000.0;

    // Aggregate counters
    let p1_n3_verified = n3_rows.iter().filter(|r| r.ic_verified).count();
    let p1_n4_verified = n4_rows.iter().filter(|r| r.ic_verified).count();
    let p1_n3_rels_col: usize = n3_rows.iter().map(|r| r.relations_collected).sum();
    let p1_n3_rels_ver: usize = n3_rows.iter().map(|r| r.relations_verified).sum();
    let p1_n4_rels_col: usize = n4_rows.iter().map(|r| r.relations_collected).sum();
    let p1_n4_rels_ver: usize = n4_rows.iter().map(|r| r.relations_verified).sum();
    let p1_n4_s3_ver: usize = n4_rows.iter().map(|r| r.s3_n2_relations_verified).sum();
    let p1_rho_ver: usize = n3_rows.iter().map(|r| r.rho_verified_count).sum::<usize>()
        + n4_rows.iter().map(|r| r.rho_verified_count).sum::<usize>();
    let p1_rho_tot: usize = n3_rows.iter().map(|r| r.rho_total_count).sum::<usize>()
        + n4_rows.iter().map(|r| r.rho_total_count).sum::<usize>();
    let p1_n3_max_res_deg = n3_rows.iter().map(|r| r.max_res_deg).max().unwrap_or(0);
    let p1_n4_max_cramer_deg = n4_rows.iter().map(|r| r.max_cramer_deg).max().unwrap_or(0);

    let p3_rho_ver: usize = fp_rows.iter().map(|r| r.rho_verified_count).sum::<usize>()
        + f2q_rows.iter().map(|r| r.rho_verified_count).sum::<usize>();
    let p3_rho_tot: usize = fp_rows.iter().map(|r| r.rho_total_count).sum::<usize>()
        + f2q_rows.iter().map(|r| r.rho_total_count).sum::<usize>();
    let p3_m2_ver = fp_rows.iter().filter(|r| r.m2_ran && r.m2_verified).count();
    let p3_m2_slower_than_rho = fp_rows
        .iter()
        .filter(|r| r.m2_ran && (r.m2_ideal_oracle_lb as f64) > r.rho_mean_steps)
        .count();
    let p3_total_subfields: usize = fp_rows.iter().map(|r| r.proper_subfields).sum::<usize>()
        + f2q_rows.iter().map(|r| r.proper_subfields).sum::<usize>()
        + std_rows.iter().map(|r| r.proper_subfields).sum::<usize>();

    // Serialize JSON cleanly (zero-dep!)
    let mut js = String::new();
    js.push_str("{\n");
    js.push_str("  \"study_id\": \"BIN-PRIME-COMPOSITE-C2PNB-WEIL-DESCENT-VS-FP-20261225\",\n");
    js.push_str("  \"expspec_id\": \"EXP-BPCW-001\",\n");
    js.push_str(&format!(
        "  \"timing_ms\": {{\"panel1_ms\": {:.3}, \"panel3_ms\": {:.3}, \"total_ms\": {:.3}}},\n",
        p1_ms, p3_ms, total_ms
    ));

    // panel1_summary
    js.push_str("  \"panel1_summary\": {\n");
    js.push_str(&format!("    \"n3_curves\": {},\n", n3_rows.len()));
    js.push_str(&format!("    \"n3_ic_verified\": {},\n", p1_n3_verified));
    js.push_str(&format!("    \"n3_relations_collected\": {},\n", p1_n3_rels_col));
    js.push_str(&format!("    \"n3_relations_verified\": {},\n", p1_n3_rels_ver));
    js.push_str(&format!("    \"n3_max_res_deg\": {},\n", p1_n3_max_res_deg));
    js.push_str(&format!("    \"n3_k6_trial_to_rho_step_ratio\": {:.4},\n", n3_k6_trial_ratio));
    js.push_str(&format!("    \"n4_curves\": {},\n", n4_rows.len()));
    js.push_str(&format!("    \"n4_ic_verified\": {},\n", p1_n4_verified));
    js.push_str(&format!("    \"n4_s3_n2_relations_verified\": {},\n", p1_n4_s3_ver));
    js.push_str(&format!("    \"n4_relations_collected\": {},\n", p1_n4_rels_col));
    js.push_str(&format!("    \"n4_relations_verified\": {},\n", p1_n4_rels_ver));
    js.push_str(&format!("    \"n4_max_cramer_deg\": {},\n", p1_n4_max_cramer_deg));
    js.push_str(&format!("    \"panel1_rho_verified\": {},\n", p1_rho_ver));
    js.push_str(&format!("    \"panel1_rho_total\": {},\n", p1_rho_tot));
    js.push_str(&format!("    \"ols_n3_ic_ops\": {},\n", fmt_ols(&ols_n3_ic_ops)));
    js.push_str(&format!("    \"ols_n3_s4_trials\": {},\n", fmt_ols(&ols_n3_trials)));
    js.push_str(&format!("    \"ols_n3_rho_ops\": {},\n", fmt_ols(&ols_n3_rho_ops)));
    js.push_str(&format!("    \"ols_n3_rho_steps\": {},\n", fmt_ols(&ols_n3_rho_steps)));
    js.push_str(&format!("    \"ols_n4_fb_size\": {},\n", fmt_ols(&ols_n4_fb)));
    js.push_str(&format!("    \"ols_n4_target_trials\": {},\n", fmt_ols(&ols_n4_targets)));
    js.push_str(&format!("    \"ols_n4_rho_steps\": {}\n", fmt_ols(&ols_n4_rho_steps)));
    js.push_str("  },\n");

    // panel1_n3_rows
    js.push_str("  \"panel1_n3_rows\": [\n");
    for (idx, r) in n3_rows.iter().enumerate() {
        let comma = if idx + 1 < n3_rows.len() { "," } else { "" };
        js.push_str(&format!(
            "    {{\"index\":{},\"k\":{},\"bits\":{},\"group_order\":{},\"cofactor\":{},\"subgroup_r\":{},\"fb_size\":{},\"relations_collected\":{},\"relations_verified\":{},\"s4_trials\":{},\"max_res_deg\":{},\"ic_rel_ops\":{},\"ic_la_ops\":{},\"ic_total_ops\":{},\"ic_verified\":{},\"rho_mean_steps\":{:.3},\"rho_mean_ops\":{:.3},\"rho_verified_count\":{},\"rho_total_count\":{}}}{comma}\n",
            r.index, r.k, r.bits, r.group_order, r.cofactor, r.subgroup_r, r.fb_size,
            r.relations_collected, r.relations_verified, r.s4_trials, r.max_res_deg,
            r.ic_rel_ops, r.ic_la_ops, r.ic_total_ops, r.ic_verified,
            r.rho_mean_steps, r.rho_mean_ops, r.rho_verified_count, r.rho_total_count
        ));
    }
    js.push_str("  ],\n");

    // panel1_n4_rows
    js.push_str("  \"panel1_n4_rows\": [\n");
    for (idx, r) in n4_rows.iter().enumerate() {
        let comma = if idx + 1 < n4_rows.len() { "," } else { "" };
        js.push_str(&format!(
            "    {{\"index\":{},\"k\":{},\"bits\":{},\"group_order\":{},\"cofactor\":{},\"subgroup_r\":{},\"fb_size\":{},\"s3_n2_relations_verified\":{},\"s3_n2_trials\":{},\"relations_collected\":{},\"relations_verified\":{},\"target_trials\":{},\"s4_cramer_calls\":{},\"max_cramer_deg\":{},\"ic_rel_ops\":{},\"ic_la_ops\":{},\"ic_verified\":{},\"rho_mean_steps\":{:.3},\"rho_mean_ops\":{:.3},\"rho_verified_count\":{},\"rho_total_count\":{}}}{comma}\n",
            r.index, r.k, r.bits, r.group_order, r.cofactor, r.subgroup_r, r.fb_size,
            r.s3_n2_relations_verified, r.s3_n2_trials, r.relations_collected, r.relations_verified,
            r.target_trials, r.s4_cramer_calls, r.max_cramer_deg, r.ic_rel_ops, r.ic_la_ops,
            r.ic_verified, r.rho_mean_steps, r.rho_mean_ops, r.rho_verified_count, r.rho_total_count
        ));
    }
    js.push_str("  ],\n");

    // panel2_c2pnb_summaries
    js.push_str("  \"panel2_c2pnb_summaries\": [\n");
    for (idx, s) in p2_summaries.iter().enumerate() {
        let comma = if idx + 1 < p2_summaries.len() { "," } else { "" };
        js.push_str(&format!(
            "    {{\"curve_name\":\"{}\",\"field_bits\":{},\"ell\":{},\"trace_f2_16\":{},\"cofactor_h\":{},\"log2_r\":{:.4},\"rho_generic_bits\":{:.2},\"rho_subgroup_bits\":{:.4},\"rho_frob_bits\":{:.4},\"n4_k\":{},\"n4_gaudry_asymp_bits\":{:.2},\"n4_gaudry_calibrated_bits\":{:.4},\"n4_asymp_gain_bits\":{:.2},\"n4_calibrated_gain_bits\":{:.4},\"n8_gaudry_asymp_bits\":{:.2},\"n8_groebner_c_trial_log2\":{:.4},\"n4_ghs_g4_bits\":{:.2},\"n4_ghs_g5_bits\":{:.2},\"n4_ghs_g6_bits\":{:.2},\"n4_ghs_g8_bits\":{:.2},\"proper_factorizations\":{}}}{comma}\n",
            s.curve_name, s.field_bits, s.ell, s.trace_f2_16, s.cofactor_h, s.log2_r,
            s.rho_generic_bits, s.rho_subgroup_bits, s.rho_frob_bits, s.n4_k,
            s.n4_gaudry_asymp_bits, s.n4_gaudry_calibrated_bits, s.n4_asymp_gain_bits,
            s.n4_calibrated_gain_bits, s.n8_gaudry_asymp_bits, s.n8_groebner_c_trial_log2,
            s.n4_ghs_g4_bits, s.n4_ghs_g5_bits, s.n4_ghs_g6_bits, s.n4_ghs_g8_bits,
            s.proper_factorizations
        ));
    }
    js.push_str("  ],\n");

    // panel2_factorization_rows
    js.push_str("  \"panel2_factorization_rows\": [\n");
    for (idx, r) in p2_rows.iter().enumerate() {
        let comma = if idx + 1 < p2_rows.len() { "," } else { "" };
        js.push_str(&format!(
            "    {{\"curve_name\":\"{}\",\"field_bits\":{},\"k\":{},\"n\":{},\"rho_generic_bits\":{:.2},\"rho_subgroup_bits\":{:.4},\"rho_frob_bits\":{:.4},\"gaudry_asymp_bits\":{:.4},\"gaudry_asymp_gain_vs_b2\":{:.4},\"c_trial_log2\":{:.4},\"groebner_d_red_log2\":{:.4},\"gaudry_calibrated_2lp_bits\":{:.4},\"gaudry_calibrated_gain_vs_b2\":{:.4},\"hits_groebner_ceiling\":{},\"ghs_g4_bits\":{:.4},\"ghs_g5_bits\":{:.4},\"ghs_g6_bits\":{:.4},\"ghs_g8_bits\":{:.4}}}{comma}\n",
            r.curve_name, r.field_bits, r.k, r.n, r.rho_generic_bits, r.rho_subgroup_bits,
            r.rho_frob_bits, r.gaudry_asymp_bits, r.gaudry_asymp_gain_vs_b2, r.c_trial_log2,
            r.groebner_d_red_log2, r.gaudry_calibrated_2lp_bits, r.gaudry_calibrated_gain_vs_b2,
            r.hits_groebner_ceiling, r.ghs_g4_bits, r.ghs_g5_bits, r.ghs_g6_bits, r.ghs_g8_bits
        ));
    }
    js.push_str("  ],\n");

    // panel3_summary
    js.push_str("  \"panel3_summary\": {\n");
    js.push_str(&format!("    \"fp_curves\": {},\n", fp_rows.len()));
    js.push_str(&format!("    \"f2q_curves\": {},\n", f2q_rows.len()));
    js.push_str(&format!("    \"panel3_rho_verified\": {},\n", p3_rho_ver));
    js.push_str(&format!("    \"panel3_rho_total\": {},\n", p3_rho_tot));
    js.push_str(&format!("    \"total_proper_subfields_found\": {},\n", p3_total_subfields));
    js.push_str("    \"transfers_to_prime_field_fp\": false,\n");
    js.push_str(&format!("    \"fp_m2_curves_tested\": {},\n", fp_m2_count));
    js.push_str(&format!("    \"fp_m2_verified\": {},\n", p3_m2_ver));
    js.push_str(&format!("    \"fp_m2_slower_than_rho\": {},\n", p3_m2_slower_than_rho));
    js.push_str(&format!("    \"ols_fp_rho_steps\": {},\n", fmt_ols(&ols_fp_rho_steps)));
    js.push_str(&format!("    \"ols_fp_rho_ops\": {},\n", fmt_ols(&ols_fp_rho_ops)));
    js.push_str(&format!("    \"ols_fp_m2_oracle_lb\": {},\n", fmt_ols(&ols_fp_m2_oracle_lb)));
    js.push_str(&format!("    \"ols_fp_m2_actual_ops\": {},\n", fmt_ols(&ols_fp_m2_actual)));
    js.push_str(&format!("    \"ols_f2q_rho_steps\": {}\n", fmt_ols(&ols_f2q_rho_steps)));
    js.push_str("  },\n");

    // panel3_fp_rows
    js.push_str("  \"panel3_fp_rows\": [\n");
    for (idx, r) in fp_rows.iter().enumerate() {
        let comma = if idx + 1 < fp_rows.len() { "," } else { "" };
        js.push_str(&format!(
            "    {{\"index\":{},\"bits\":{},\"p\":{},\"order_r\":{},\"proper_subfields\":{},\"rho_mean_steps\":{:.3},\"rho_mean_ops\":{:.3},\"rho_verified_count\":{},\"rho_total_count\":{},\"m2_ran\":{},\"m2_fb_size\":{},\"m2_relations_verified\":{},\"m2_s3_zeros_verified\":{},\"m2_oracle_trials\":{},\"m2_la_ops\":{},\"m2_ideal_oracle_lb\":{},\"m2_actual_ops\":{},\"m2_verified\":{}}}{comma}\n",
            r.index, r.bits, r.p, r.order_r, r.proper_subfields, r.rho_mean_steps, r.rho_mean_ops,
            r.rho_verified_count, r.rho_total_count, r.m2_ran, r.m2_fb_size,
            r.m2_relations_verified, r.m2_s3_zeros_verified, r.m2_oracle_trials, r.m2_la_ops,
            r.m2_ideal_oracle_lb, r.m2_actual_ops, r.m2_verified
        ));
    }
    js.push_str("  ],\n");

    // panel3_f2q_rows
    js.push_str("  \"panel3_f2q_rows\": [\n");
    for (idx, r) in f2q_rows.iter().enumerate() {
        let comma = if idx + 1 < f2q_rows.len() { "," } else { "" };
        js.push_str(&format!(
            "    {{\"index\":{},\"q_deg\":{},\"group_order\":{},\"cofactor\":{},\"subgroup_r\":{},\"proper_subfields\":{},\"rho_mean_steps\":{:.3},\"rho_mean_ops\":{:.3},\"rho_verified_count\":{},\"rho_total_count\":{}}}{comma}\n",
            r.index, r.q_deg, r.group_order, r.cofactor, r.subgroup_r, r.proper_subfields,
            r.rho_mean_steps, r.rho_mean_ops, r.rho_verified_count, r.rho_total_count
        ));
    }
    js.push_str("  ],\n");

    // panel3_standards
    js.push_str("  \"panel3_standards\": [\n");
    for (idx, r) in std_rows.iter().enumerate() {
        let comma = if idx + 1 < std_rows.len() { "," } else { "" };
        js.push_str(&format!(
            "    {{\"name\":\"{}\",\"family\":\"{}\",\"extension_degree\":{},\"proper_subfields\":{},\"transfers_c2pnb_weil_descent\":{}}}{comma}\n",
            r.name, r.family, r.extension_degree, r.proper_subfields, r.transfers_c2pnb_weil_descent
        ));
    }
    js.push_str("  ]\n");
    js.push_str("}\n");

    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("create out dir");
    }
    fs::write(&out_path, js).expect("write results.json");

    eprintln!(
        "Wave 73C complete in {:.3} s: P1 n3={}/{} (slope={:.4} vs rho={:.4}), n4={}/{} (fb_slope={:.4}, targets_slope={:.4}), P3 rho={}/{}, Fp m2={}/{} (oracle_lb_slope={:.4} vs rho={:.4})",
        total_ms / 1000.0,
        p1_n3_verified,
        n3_rows.len(),
        ols_n3_ic_ops.slope,
        ols_n3_rho_ops.slope,
        p1_n4_verified,
        n4_rows.len(),
        ols_n4_fb.slope,
        ols_n4_targets.slope,
        p3_rho_ver,
        p3_rho_tot,
        p3_m2_ver,
        fp_m2_count,
        ols_fp_m2_oracle_lb.slope,
        ols_fp_rho_steps.slope
    );
}
