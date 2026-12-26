#![forbid(unsafe_code)]

use prime_random_self_reducibility_schnorr_hvzk::{
    run_panel1, run_panel2, run_panel3, OlsResult,
};
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

// Minimal zero-dep JSON extraction helpers for SEEDS.json.
fn extract_u64(text: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let after_colon = &text[pos + needle.len()..];
    let colon = after_colon.find(':').expect("missing colon");
    let rest = after_colon[colon + 1..].trim_start();
    let end = rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len());
    rest[..end]
        .parse::<u64>()
        .unwrap_or_else(|_| panic!("invalid u64 for {key}"))
}

fn extract_f64(text: &str, key: &str) -> f64 {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let after_colon = &text[pos + needle.len()..];
    let colon = after_colon.find(':').expect("missing colon");
    let rest = after_colon[colon + 1..].trim_start();
    let end = rest
        .find(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-' || c == 'e' || c == 'E'))
        .unwrap_or(rest.len());
    rest[..end]
        .parse::<f64>()
        .unwrap_or_else(|_| panic!("invalid f64 for {key}"))
}

fn extract_section<'a>(text: &'a str, key: &str) -> &'a str {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing section {key} in SEEDS.json"));
    let rest = &text[pos + needle.len()..];
    let open = rest.find('{').expect("missing {");
    let bytes = rest.as_bytes();
    let mut depth = 0i32;
    for (idx, &b) in bytes.iter().enumerate().skip(open) {
        if b == b'{' {
            depth += 1;
        } else if b == b'}' {
            depth -= 1;
            if depth == 0 {
                return &rest[open..=idx];
            }
        }
    }
    panic!("unclosed section {key}");
}

fn extract_u32_array(text: &str, key: &str) -> Vec<u32> {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing array {key}"));
    let rest = &text[pos + needle.len()..];
    let open = rest.find('[').expect("missing [");
    let close = rest[open..].find(']').expect("missing ]") + open;
    rest[open + 1..close]
        .split(',')
        .filter_map(|s| {
            let t = s.trim();
            if t.is_empty() {
                None
            } else {
                Some(t.parse::<u32>().expect("u32 element"))
            }
        })
        .collect()
}

fn extract_f64_array(text: &str, key: &str) -> Vec<f64> {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing array {key}"));
    let rest = &text[pos + needle.len()..];
    let open = rest.find('[').expect("missing [");
    let close = rest[open..].find(']').expect("missing ]") + open;
    rest[open + 1..close]
        .split(',')
        .filter_map(|s| {
            let t = s.trim();
            if t.is_empty() {
                None
            } else {
                Some(t.parse::<f64>().expect("f64 element"))
            }
        })
        .collect()
}

fn fmt_ols(o: &OlsResult) -> String {
    format!(
        "{{\"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}, \"ci95_low\": {:.6}, \"ci95_high\": {:.6}, \"n\": {}}}",
        o.slope, o.intercept, o.r2, o.ci95_low, o.ci95_high, o.n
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

    let t0 = Instant::now();
    let seeds_text = fs::read_to_string(&seeds_path).expect("read SEEDS.json");
    let streams = extract_section(&seeds_text, "streams");
    let p1_cfg = extract_section(&seeds_text, "panel1_params");
    let p2_cfg = extract_section(&seeds_text, "panel2_params");
    let p3_cfg = extract_section(&seeds_text, "panel3_params");

    let p1_bits = extract_u32_array(p1_cfg, "curve_bits");
    let p1_deltas = extract_f64_array(p1_cfg, "deltas");
    let p1_subrho_targets = extract_u64(p1_cfg, "subrho_targets_per_curve") as usize;

    let p2_bits = extract_u32_array(p2_cfg, "curve_bits");
    let p2_tpc = extract_u64(p2_cfg, "targets_per_class_per_curve") as usize;
    let p2_w = extract_u64(p2_cfg, "rho_walk_width") as usize;
    let p2_bmult = extract_f64(p2_cfg, "semaev_b_sqrt_mult");
    let p2_smooth = extract_u64(p2_cfg, "smooth_bound");

    let p3_bits = extract_u32_array(p3_cfg, "curve_bits");
    let p3_ext = extract_u64(p3_cfg, "panel3a_targets_per_curve") as usize;
    let p3_rho = extract_u64(p3_cfg, "panel3a_rho_targets_per_curve") as usize;
    let p3_tr = extract_u64(p3_cfg, "panel3b_transcripts_per_curve") as usize;
    let p3_w = extract_u64(p3_cfg, "rho_walk_width") as usize;

    let t_p1 = Instant::now();
    let p1 = run_panel1(
        &p1_bits,
        &p1_deltas,
        p1_subrho_targets,
        extract_u64(streams, "panel1_curve_gen"),
        extract_u64(streams, "panel1_targets"),
        extract_u64(streams, "panel1_blinding"),
        extract_u64(streams, "panel1_subrho_targets"),
        extract_u64(streams, "panel1_subrho_blinding"),
    );
    let p1_s = t_p1.elapsed().as_secs_f64();

    let t_p2 = Instant::now();
    let p2 = run_panel2(
        &p2_bits,
        p2_tpc,
        p2_w,
        p2_bmult,
        p2_smooth,
        extract_u64(streams, "panel2_curve_gen"),
        extract_u64(streams, "panel2_targets"),
        extract_u64(streams, "panel2_rho_walks"),
    );
    let p2_s = t_p2.elapsed().as_secs_f64();

    let t_p3 = Instant::now();
    let p3 = run_panel3(
        &p3_bits,
        p3_ext,
        p3_rho,
        p3_tr,
        p3_w,
        extract_u64(streams, "panel3_curve_gen"),
        extract_u64(streams, "panel3a_targets"),
        extract_u64(streams, "panel3a_forking"),
        extract_u64(streams, "panel3a_rho_walks"),
        extract_u64(streams, "panel3b_real_transcripts"),
        extract_u64(streams, "panel3b_sim_transcripts"),
    );
    let p3_s = t_p3.elapsed().as_secs_f64();
    let total_s = t0.elapsed().as_secs_f64();

    let mut json = String::with_capacity(64_000);
    json.push_str("{\n");
    json.push_str("  \"study_id\": \"PRIME-RANDOM-SELF-REDUCIBILITY-SCHNORR-HVZK-20261225\",\n");
    json.push_str(&format!(
        "  \"timing_s\": {{\"panel1\": {:.4}, \"panel2\": {:.4}, \"panel3\": {:.4}, \"total\": {:.4}}},\n",
        p1_s, p2_s, p3_s, total_s
    ));

    // Panel 1 summary
    json.push_str("  \"panel1_summary\": {\n");
    json.push_str(&format!(
        "    \"total_fixed_targets\": {},\n    \"total_fixed_verified\": {},\n    \"max_abs_z_pooled\": {:.6},\n    \"max_abs_z_by_type\": {:.6},\n    \"ols_trials_vs_delta\": {},\n    \"ols_scalar_trials_vs_delta\": {},\n    \"ols_coord_trials_vs_delta\": {},\n    \"total_subrho_targets\": {},\n    \"total_subrho_verified\": {},\n    \"ols_subrho_trials_vs_n\": {}\n",
        p1.total_fixed_targets,
        p1.total_fixed_verified,
        p1.max_abs_z_pooled,
        p1.max_abs_z_by_type,
        fmt_ols(&p1.ols_trials_vs_delta),
        fmt_ols(&p1.ols_scalar_trials_vs_delta),
        fmt_ols(&p1.ols_coord_trials_vs_delta),
        p1.total_subrho_targets,
        p1.total_subrho_verified,
        fmt_ols(&p1.ols_subrho_trials_vs_n),
    ));
    json.push_str("  },\n");

    json.push_str("  \"panel1_fixed_delta_rows\": [\n");
    for (idx, r) in p1.fixed_delta_rows.iter().enumerate() {
        let comma = if idx + 1 < p1.fixed_delta_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"delta\": {:.5}, \"oracle_type\": \"{}\", \"targets\": {}, \"verified\": {}, \"mean_trials\": {:.6}, \"expected_trials\": {:.6}, \"ratio\": {:.6}, \"z_score\": {:.6}}}{}\n",
            r.delta, r.oracle_type, r.targets, r.verified, r.mean_trials, r.expected_trials, r.ratio, r.z_score, comma
        ));
    }
    json.push_str("  ],\n");

    json.push_str("  \"panel1_pooled_delta_rows\": [\n");
    for (idx, r) in p1.pooled_delta_rows.iter().enumerate() {
        let comma = if idx + 1 < p1.pooled_delta_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"delta\": {:.5}, \"targets\": {}, \"verified\": {}, \"mean_trials\": {:.6}, \"expected_trials\": {:.6}, \"ratio\": {:.6}, \"z_score\": {:.6}}}{}\n",
            r.delta, r.targets, r.verified, r.mean_trials, r.expected_trials, r.ratio, r.z_score, comma
        ));
    }
    json.push_str("  ],\n");

    json.push_str("  \"panel1_subrho_rows\": [\n");
    for (idx, r) in p1.subrho_rows.iter().enumerate() {
        let comma = if idx + 1 < p1.subrho_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"n\": {}, \"delta_n\": {:.8}, \"targets\": {}, \"verified\": {}, \"mean_trials\": {:.6}, \"expected_trials_n025\": {:.6}, \"ratio\": {:.6}, \"theoretical_rho_steps\": {:.4}, \"speedup_vs_rho\": {:.4}}}{}\n",
            r.bits, r.p, r.n, r.delta_n, r.targets, r.verified, r.mean_trials, r.expected_trials_n025, r.ratio, r.theoretical_rho_steps, r.speedup_vs_rho, comma
        ));
    }
    json.push_str("  ],\n");

    // Panel 2 summary
    json.push_str("  \"panel2_summary\": {\n");
    json.push_str(&format!(
        "    \"total_curves\": {},\n    \"total_solves\": {},\n    \"total_verified\": {},\n    \"total_s3_verified_checks\": {},\n    \"grand_mean_rho_norm_theo\": {:.6},\n    \"min_class_rho_ratio\": {:.6},\n    \"max_class_rho_ratio\": {:.6},\n    \"max_abs_rho_z_vs_grand\": {:.6},\n    \"max_abs_rho_z_vs_uniform\": {:.6},\n    \"min_class_s3_ratio\": {:.6},\n    \"max_class_s3_ratio\": {:.6},\n    \"max_abs_s3_z\": {:.6},\n    \"ols_rho_steps_vs_n\": {}\n",
        p2.total_curves,
        p2.total_solves,
        p2.total_verified,
        p2.total_s3_verified_checks,
        p2.grand_mean_rho_norm_theo,
        p2.min_class_rho_ratio,
        p2.max_class_rho_ratio,
        p2.max_abs_rho_z_vs_grand,
        p2.max_abs_rho_z_vs_uniform,
        p2.min_class_s3_ratio,
        p2.max_class_s3_ratio,
        p2.max_abs_s3_z,
        fmt_ols(&p2.ols_rho_steps_vs_n),
    ));
    json.push_str("  },\n");

    json.push_str("  \"panel2_class_summaries\": [\n");
    for (idx, c) in p2.class_summaries.iter().enumerate() {
        let comma = if idx + 1 < p2.class_summaries.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"class_name\": \"{}\", \"solves\": {}, \"verified\": {}, \"mean_rho_norm_theo\": {:.6}, \"mean_rho_ratio_to_grand\": {:.6}, \"rho_z_vs_uniform\": {:.6}, \"rho_z_vs_grand\": {:.6}, \"total_s3_hits\": {}, \"expected_s3_hits\": {:.4}, \"s3_hit_ratio\": {:.6}, \"s3_z_score\": {:.6}, \"total_restarts\": {}}}{}\n",
            c.class_name, c.solves, c.verified, c.mean_rho_norm_theo, c.mean_rho_ratio_to_grand, c.rho_z_vs_uniform, c.rho_z_vs_grand, c.total_s3_hits, c.expected_s3_hits, c.s3_hit_ratio, c.s3_z_score, c.total_restarts, comma
        ));
    }
    json.push_str("  ],\n");

    json.push_str("  \"panel2_curve_rows\": [\n");
    for (idx, r) in p2.curve_rows.iter().enumerate() {
        let comma = if idx + 1 < p2.curve_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"n\": {}, \"fb_bound\": {}, \"fb_size\": {}, \"mean_rho_steps\": {:.4}, \"expected_rho_steps\": {:.4}, \"total_s3_hits\": {}, \"expected_s3_hits\": {:.4}}}{}\n",
            r.bits, r.p, r.n, r.fb_bound, r.fb_size, r.mean_rho_steps, r.expected_rho_steps, r.total_s3_hits, r.expected_s3_hits, comma
        ));
    }
    json.push_str("  ],\n");

    // Panel 3 summary
    json.push_str("  \"panel3_summary\": {\n");
    json.push_str(&format!(
        "    \"total_curves\": {},\n    \"total_extract_targets\": {},\n    \"total_extract_verified\": {},\n    \"total_rho_targets\": {},\n    \"total_rho_verified\": {},\n    \"ols_rho_steps_vs_n\": {},\n    \"max_bits\": {},\n    \"speedup_at_max_bits\": {:.4},\n    \"total_real_transcripts\": {},\n    \"total_real_verified\": {},\n    \"total_sim_transcripts\": {},\n    \"total_sim_verified\": {},\n    \"max_abs_hvzk_z\": {:.6},\n    \"max_abs_auc_dev\": {:.6}\n",
        p3.total_curves,
        p3.total_extract_targets,
        p3.total_extract_verified,
        p3.total_rho_targets,
        p3.total_rho_verified,
        fmt_ols(&p3.ols_rho_steps_vs_n),
        p3.max_bits,
        p3.speedup_at_max_bits,
        p3.total_real_transcripts,
        p3.total_real_verified,
        p3.total_sim_transcripts,
        p3.total_sim_verified,
        p3.max_abs_hvzk_z,
        p3.max_abs_auc_dev,
    ));
    json.push_str("  },\n");

    json.push_str("  \"panel3a_curve_rows\": [\n");
    for (idx, r) in p3.curve_rows.iter().enumerate() {
        let comma = if idx + 1 < p3.curve_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"n\": {}, \"extract_targets\": {}, \"extract_verified\": {}, \"extract_scalar_ops\": {:.1}, \"rho_targets\": {}, \"rho_verified\": {}, \"rho_mean_steps\": {:.4}, \"speedup_vs_rho\": {:.4}}}{}\n",
            r.bits, r.p, r.n, r.extract_targets, r.extract_verified, r.extract_scalar_ops, r.rho_targets, r.rho_verified, r.rho_mean_steps, r.speedup_vs_rho, comma
        ));
    }
    json.push_str("  ],\n");

    json.push_str("  \"panel3b_distinguishers\": [\n");
    for (idx, d) in p3.distinguishers.iter().enumerate() {
        let comma = if idx + 1 < p3.distinguishers.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"stat_name\": \"{}\", \"real_mean\": {:.6}, \"sim_mean\": {:.6}, \"diff\": {:.6}, \"z_score\": {:.6}, \"auc\": {:.6}}}{}\n",
            d.stat_name, d.real_mean, d.sim_mean, d.diff, d.z_score, d.auc, comma
        ));
    }
    json.push_str("  ]\n");
    json.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create output directory");
        }
    }
    fs::write(&out_path, json).expect("write results.json");

    eprintln!(
        "Wave 71C complete in {:.3}s (P1 {:.3}s, P2 {:.3}s, P3 {:.3}s): \
         P1 {}/{} fixed (slope {:.4}, max|Z|={:.3}) & {}/{} sub-rho (slope {:.4}); \
         P2 {}/{} rho (ratio [{:.3},{:.3}], max|Z|={:.3}) & S3 ratio [{:.3},{:.3}] (max|Z|={:.3}); \
         P3A {}/{} extract vs {}/{} rho ({:.1}x at {}b); \
         P3B {}/{} real & {}/{} sim (max|Z|={:.3}, max|AUC-0.5|={:.4})",
        total_s,
        p1_s,
        p2_s,
        p3_s,
        p1.total_fixed_verified,
        p1.total_fixed_targets,
        p1.ols_trials_vs_delta.slope,
        p1.max_abs_z_pooled,
        p1.total_subrho_verified,
        p1.total_subrho_targets,
        p1.ols_subrho_trials_vs_n.slope,
        p2.total_verified,
        p2.total_solves,
        p2.min_class_rho_ratio,
        p2.max_class_rho_ratio,
        p2.max_abs_rho_z_vs_grand,
        p2.min_class_s3_ratio,
        p2.max_class_s3_ratio,
        p2.max_abs_s3_z,
        p3.total_extract_verified,
        p3.total_extract_targets,
        p3.total_rho_verified,
        p3.total_rho_targets,
        p3.speedup_at_max_bits,
        p3.max_bits,
        p3.total_real_verified,
        p3.total_real_transcripts,
        p3.total_sim_verified,
        p3.total_sim_transcripts,
        p3.max_abs_hvzk_z,
        p3.max_abs_auc_dev,
    );
}
