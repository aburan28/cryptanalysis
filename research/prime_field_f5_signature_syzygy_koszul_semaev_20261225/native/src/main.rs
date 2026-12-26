#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use prime_f5_koszul_semaev::panels::{
    run_panel1, run_panel2, run_panel3, run_panel4, OlsFit,
};

struct SeedsConfig {
    s_p1_reg: u64,
    s_p1_deg: u64,
    s_p2_fp2: u64,
    s_p2_fp3: u64,
    s_p2_ecdlp: u64,
    s_p2_rho: u64,
    s_p3_curves: u64,
    s_p3_fb: u64,
    s_p3_slices: u64,
    s_p4_curves: u64,
    s_p4_targets: u64,
    s_p4_rho: u64,
    fp2_primes: Vec<u64>,
    fp3_struct_primes: Vec<u64>,
    fp3_live_primes: Vec<u64>,
    p3_curve_bits: Vec<u32>,
    p3_fb_sizes: Vec<usize>,
    p3_slice_degs: Vec<usize>,
    p3_s4_degs: Vec<usize>,
    p4_curve_bits: Vec<u32>,
}

fn extract_u64(text: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &text[pos + needle.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end].parse::<u64>().expect("invalid u64")
}

fn extract_u64_vec(text: &str, key: &str) -> Vec<u64> {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &text[pos + needle.len()..];
    let lb = rest.find('[').expect("missing [");
    let rb = rest[lb..].find(']').expect("missing ]");
    let slice = &rest[lb + 1..lb + rb];
    slice
        .split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u64>().expect("invalid array element"))
        .collect()
}

fn load_seeds(path: &PathBuf) -> SeedsConfig {
    let txt = fs::read_to_string(path).expect("failed to read SEEDS.json");
    SeedsConfig {
        s_p1_reg: extract_u64(&txt, "panel1_regular_systems"),
        s_p1_deg: extract_u64(&txt, "panel1_degenerate_systems"),
        s_p2_fp2: extract_u64(&txt, "panel2_fp2_weil_s3"),
        s_p2_fp3: extract_u64(&txt, "panel2_fp3_weil_s3"),
        s_p2_ecdlp: extract_u64(&txt, "panel2_fp3_ecdlp_curves"),
        s_p2_rho: extract_u64(&txt, "panel2_fp3_rho_walks"),
        s_p3_curves: extract_u64(&txt, "panel3_cold_curves"),
        s_p3_fb: extract_u64(&txt, "panel3_factor_bases"),
        s_p3_slices: extract_u64(&txt, "panel3_algebraic_slices"),
        s_p4_curves: extract_u64(&txt, "panel4_e2e_curves"),
        s_p4_targets: extract_u64(&txt, "panel4_e2e_targets"),
        s_p4_rho: extract_u64(&txt, "panel4_rho_walks"),
        fp2_primes: extract_u64_vec(&txt, "fp2_primes"),
        fp3_struct_primes: extract_u64_vec(&txt, "fp3_structural_primes"),
        fp3_live_primes: extract_u64_vec(&txt, "fp3_live_ecdlp_primes"),
        p3_curve_bits: extract_u64_vec(&txt, "cold_curve_bits")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        p3_fb_sizes: extract_u64_vec(&txt, "fb_sizes")
            .into_iter()
            .map(|v| v as usize)
            .collect(),
        p3_slice_degs: extract_u64_vec(&txt, "trivariate_slice_degrees")
            .into_iter()
            .map(|v| v as usize)
            .collect(),
        p3_s4_degs: extract_u64_vec(&txt, "s4_slice_degrees")
            .into_iter()
            .map(|v| v as usize)
            .collect(),
        p4_curve_bits: extract_u64_vec(&txt, "e2e_curve_bits")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
    }
}

fn fmt_ols(f: &OlsFit) -> String {
    format!(
        "{{\"n\":{},\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"ci95_lo\":{:.6},\"ci95_hi\":{:.6}}}",
        f.n, f.slope, f.intercept, f.r2, f.ci95_lo, f.ci95_hi
    )
}

fn fmt_usize_vec(v: &[usize]) -> String {
    let parts: Vec<String> = v.iter().map(|x| x.to_string()).collect();
    format!("[{}]", parts.join(","))
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = PathBuf::from("SEEDS.json");
    let mut out_path = PathBuf::from("out/results.json");
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--seeds" && i + 1 < args.len() {
            seeds_path = PathBuf::from(&args[i + 1]);
            i += 2;
        } else if args[i] == "--out" && i + 1 < args.len() {
            out_path = PathBuf::from(&args[i + 1]);
            i += 2;
        } else {
            i += 1;
        }
    }

    let cfg = load_seeds(&seeds_path);
    let t_all = Instant::now();

    let t1 = Instant::now();
    let p1 = run_panel1(cfg.s_p1_reg, cfg.s_p1_deg);
    let t1_ms = t1.elapsed().as_secs_f64() * 1000.0;

    let t2 = Instant::now();
    let p2 = run_panel2(
        &cfg.fp2_primes,
        &cfg.fp3_struct_primes,
        &cfg.fp3_live_primes,
        cfg.s_p2_fp2,
        cfg.s_p2_fp3,
        cfg.s_p2_ecdlp,
        cfg.s_p2_rho,
    );
    let t2_ms = t2.elapsed().as_secs_f64() * 1000.0;

    let t3 = Instant::now();
    let p3 = run_panel3(
        &cfg.p3_curve_bits,
        &cfg.p3_fb_sizes,
        &cfg.p3_slice_degs,
        &cfg.p3_s4_degs,
        cfg.s_p3_curves,
        cfg.s_p3_fb,
        cfg.s_p3_slices,
    );
    let t3_ms = t3.elapsed().as_secs_f64() * 1000.0;

    let t4 = Instant::now();
    let p4 = run_panel4(
        &cfg.p4_curve_bits,
        cfg.s_p4_curves,
        cfg.s_p4_targets,
        cfg.s_p4_rho,
    );
    let t4_ms = t4.elapsed().as_secs_f64() * 1000.0;
    let total_ms = t_all.elapsed().as_secs_f64() * 1000.0;

    let mut json = String::with_capacity(65536);
    json.push_str("{\n");
    json.push_str("  \"study_id\": \"PRIME-F5-SIGNATURE-SYZYGY-KOSZUL-SEMAEV-20261225\",\n");
    json.push_str(&format!(
        "  \"timing_ms\": {{\"panel1\": {:.2}, \"panel2\": {:.2}, \"panel3\": {:.2}, \"panel4\": {:.2}, \"total\": {:.2}}},\n",
        t1_ms, t2_ms, t3_ms, t4_ms, total_ms
    ));

    json.push_str(&format!(
        "  \"panel1_summary\": {{\"total_systems\":{},\"regular_systems\":{},\"degenerate_systems\":{},\"gb_exact_matches\":{},\"root_exact_matches\":{},\"regular_f5_zero_reds\":{},\"regular_buch_zero_reds\":{},\"regular_f5_pruned_total\":{},\"regular_zero_red_elimination_pct\":{:.4},\"total_buch_fmuls\":{},\"total_f5_fmuls\":{}}},\n",
        p1.total_systems, p1.regular_systems, p1.degenerate_systems, p1.gb_exact_matches,
        p1.root_exact_matches, p1.regular_f5_zero_reds, p1.regular_buch_zero_reds,
        p1.regular_f5_pruned_total, p1.regular_zero_red_elimination_pct,
        p1.total_buch_fmuls, p1.total_f5_fmuls
    ));
    json.push_str("  \"panel1_rows\": [\n");
    for (idx, r) in p1.rows.iter().enumerate() {
        let comma = if idx + 1 < p1.rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"label\":\"{}\",\"family\":\"{}\",\"is_regular\":{},\"nvars\":{},\"degrees\":{},\"p\":{},\"gb_match\":{},\"roots_match\":{},\"roots_found\":{},\"buch_pairs\":{},\"buch_zero_red\":{},\"buch_fmuls\":{},\"f5_pairs\":{},\"f5_zero_red\":{},\"f5_syz_pruned\":{},\"f5_rew_pruned\":{},\"f5_sing_pruned\":{},\"f5_fmuls\":{},\"d_reg_obs\":{},\"d_semi_reg\":{}}}{}\n",
            r.label, r.family, r.is_regular, r.nvars, fmt_usize_vec(&r.degrees), r.p,
            r.gb_match, r.roots_match, r.roots_found, r.buch_pairs, r.buch_zero_red,
            r.buch_fmuls, r.f5_pairs, r.f5_zero_red, r.f5_syz_pruned, r.f5_rew_pruned,
            r.f5_sing_pruned, r.f5_fmuls, r.d_reg_obs, r.d_semi_reg, comma
        ));
    }
    json.push_str("  ],\n");

    json.push_str(&format!(
        "  \"panel2_summary\": {{\"s3_structural_count\":{},\"s3_max_d_reg\":{},\"s3_all_gb_match\":{},\"fp3_live_curves\":{},\"fp3_all_verified\":{},\"fp3_weil_rel_ols\":{},\"fp3_weil_total_ols\":{},\"fp3_rho_fmuls_ols\":{}}},\n",
        p2.s3_rows.len(), p2.s3_max_d_reg, p2.s3_all_gb_match, p2.fp3_live_rows.len(),
        p2.fp3_all_verified, fmt_ols(&p2.fp3_weil_rel_ols),
        fmt_ols(&p2.fp3_weil_total_ols), fmt_ols(&p2.fp3_rho_fmuls_ols)
    ));
    json.push_str("  \"panel2_s3_rows\": [\n");
    for (idx, r) in p2.s3_rows.iter().enumerate() {
        let comma = if idx + 1 < p2.s3_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"label\":\"{}\",\"ext_deg\":{},\"p\":{},\"nvars\":{},\"neqs\":{},\"d_reg_obs\":{},\"d_semi_reg\":{},\"max_step_deg\":{},\"mac_rank_at_dreg\":{},\"mac_cols_at_dreg\":{},\"buch_zero_red\":{},\"f5_zero_red\":{},\"f5_pruned\":{},\"gb_match\":{}}}{}\n",
            r.label, r.ext_deg, r.p, r.nvars, r.neqs, r.d_reg_obs, r.d_semi_reg,
            r.max_step_deg, r.mac_rank_at_dreg, r.mac_cols_at_dreg,
            r.buch_zero_red, r.f5_zero_red, r.f5_pruned, r.gb_match, comma
        ));
    }
    json.push_str("  ],\n");
    json.push_str("  \"panel2_fp3_live_rows\": [\n");
    for (idx, r) in p2.fp3_live_rows.iter().enumerate() {
        let comma = if idx + 1 < p2.fp3_live_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"p\":{},\"order\":{},\"log2_order\":{:.4},\"fb_size\":{},\"relations_collected\":{},\"trials\":{},\"weil_verified\":{},\"weil_rel_fmuls\":{},\"weil_la_fmuls\":{},\"weil_total_fmuls\":{},\"weil_f5_zero_reds\":{},\"weil_f5_pruned\":{},\"weil_wall_ns\":{},\"rho_verified_count\":{},\"rho_mean_fmuls\":{:.2},\"rho_mean_ops30\":{:.2},\"rho_mean_wall_ns\":{:.1}}}{}\n",
            r.p, r.order, r.log2_order, r.fb_size, r.relations_collected, r.trials,
            r.weil_verified, r.weil_rel_fmuls, r.weil_la_fmuls, r.weil_total_fmuls,
            r.weil_f5_zero_reds, r.weil_f5_pruned, r.weil_wall_ns,
            r.rho_verified_count, r.rho_mean_fmuls, r.rho_mean_ops30, r.rho_mean_wall_ns, comma
        ));
    }
    json.push_str("  ],\n");

    json.push_str(&format!(
        "  \"panel3_summary\": {{\"curves\":{},\"total_trials\":{},\"exact_semi_reg_matches\":{},\"exact_hf_matches\":{},\"d_reg_drops\":{},\"f5_gb_matches\":{},\"total_buch_zero_red\":{},\"total_f5_zero_red\":{},\"total_f5_pruned\":{}}},\n",
        p3.curves.len(), p3.total_trials, p3.exact_semi_reg_matches, p3.exact_hf_matches,
        p3.d_reg_drops, p3.f5_gb_matches, p3.total_buch_zero_red, p3.total_f5_zero_red,
        p3.total_f5_pruned
    ));
    json.push_str("  \"panel3_rows\": [\n");
    for (idx, r) in p3.rows.iter().enumerate() {
        let comma = if idx + 1 < p3.rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"family\":\"{}\",\"bits\":{},\"p\":{},\"order\":{},\"param_size\":{},\"ordering\":\"{}\",\"nvars\":{},\"degrees\":{},\"d_reg_obs\":{},\"d_semi_reg\":{},\"hf_exact_match\":{},\"mac_rank_at_dreg\":{},\"mac_cols_at_dreg\":{},\"mac_nullity_at_dreg\":{},\"f5_gb_match\":{},\"buch_zero_red\":{},\"f5_zero_red\":{},\"f5_pruned\":{},\"buch_fmuls\":{},\"f5_fmuls\":{}}}{}\n",
            r.family, r.bits, r.p, r.order, r.param_size, r.ordering, r.nvars,
            fmt_usize_vec(&r.degrees), r.d_reg_obs, r.d_semi_reg, r.hf_exact_match,
            r.mac_rank_at_dreg, r.mac_cols_at_dreg, r.mac_nullity_at_dreg,
            r.f5_gb_match, r.buch_zero_red, r.f5_zero_red, r.f5_pruned,
            r.buch_fmuls, r.f5_fmuls, comma
        ));
    }
    json.push_str("  ],\n");

    json.push_str(&format!(
        "  \"panel4_summary\": {{\"total_curves\":{},\"total_rho_verified\":{},\"total_buch_verified\":{},\"total_f5_verified\":{},\"total_sym_verified\":{},\"total_buch_zero_reds\":{},\"total_f5_zero_reds\":{},\"total_sym_zero_reds\":{},\"total_f5_pruned\":{},\"total_sym_pruned\":{},\"f5_slower_than_rho_count\":{},\"sym_slower_than_rho_count\":{},\"rho_ols_fmuls\":{},\"buch_ols_fmuls\":{},\"f5_ols_fmuls\":{},\"sym_ols_fmuls\":{}}},\n",
        p4.rows.len(), p4.total_rho_verified, p4.total_buch_verified, p4.total_f5_verified,
        p4.total_sym_verified, p4.total_buch_zero_reds, p4.total_f5_zero_reds,
        p4.total_sym_zero_reds, p4.total_f5_pruned, p4.total_sym_pruned,
        p4.f5_slower_than_rho_count, p4.sym_slower_than_rho_count,
        fmt_ols(&p4.rho_ols_fmuls), fmt_ols(&p4.buch_ols_fmuls),
        fmt_ols(&p4.f5_ols_fmuls), fmt_ols(&p4.sym_ols_fmuls)
    ));
    json.push_str("  \"panel4_rows\": [\n");
    for (idx, r) in p4.rows.iter().enumerate() {
        let comma = if idx + 1 < p4.rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"bits\":{},\"p\":{},\"order\":{},\"log2_order\":{:.4},\"fb_size\":{},\"rho_verified_count\":{},\"rho_mean_fmuls\":{:.2},\"rho_mean_ops30\":{:.2},\"rho_mean_wall_ns\":{:.1},\"buchberger_ic\":{{\"verified\":{},\"shifts\":{},\"fmuls\":{},\"ops30\":{},\"zero_reds\":{},\"pruned\":{},\"wall_ns\":{}}},\"f5_ic\":{{\"verified\":{},\"shifts\":{},\"fmuls\":{},\"ops30\":{},\"zero_reds\":{},\"pruned\":{},\"wall_ns\":{}}},\"sym_e1e2_ic\":{{\"verified\":{},\"shifts\":{},\"fmuls\":{},\"ops30\":{},\"zero_reds\":{},\"pruned\":{},\"wall_ns\":{}}}}}{}\n",
            r.bits, r.p, r.order, r.log2_order, r.fb_size, r.rho_verified_count,
            r.rho_mean_fmuls, r.rho_mean_ops30, r.rho_mean_wall_ns,
            r.buchberger_ic.verified, r.buchberger_ic.shifts, r.buchberger_ic.fmuls,
            r.buchberger_ic.ops30, r.buchberger_ic.zero_reds, r.buchberger_ic.pruned, r.buchberger_ic.wall_ns,
            r.f5_ic.verified, r.f5_ic.shifts, r.f5_ic.fmuls, r.f5_ic.ops30,
            r.f5_ic.zero_reds, r.f5_ic.pruned, r.f5_ic.wall_ns,
            r.sym_e1e2_ic.verified, r.sym_e1e2_ic.shifts, r.sym_e1e2_ic.fmuls,
            r.sym_e1e2_ic.ops30, r.sym_e1e2_ic.zero_reds, r.sym_e1e2_ic.pruned, r.sym_e1e2_ic.wall_ns,
            comma
        ));
    }
    json.push_str("  ]\n");
    json.push_str("}\n");

    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(&out_path, &json).expect("failed to write output JSON");
    println!(
        "Wave 75A complete in {:.2} ms (P1={:.1}ms, P2={:.1}ms, P3={:.1}ms, P4={:.1}ms) -> {}",
        total_ms,
        t1_ms,
        t2_ms,
        t3_ms,
        t4_ms,
        out_path.display()
    );
}
