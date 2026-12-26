#![forbid(unsafe_code)]

//! CLI harness for Wave 81B (`PRIME-FGLM-RUR-MULTIPLICATION-MATRIX-QUOTIENT-DIM-20261225`).
//! Reads `SEEDS.json`, executes Panels 1-4 deterministically, and writes structured JSON.

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use prime_fglm_rur::panels::{run_panel1, run_panel2, run_panel3, run_panel4, OlsFit};

fn parse_u64_field(json: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let after = &json[pos + needle.len()..];
    let colon = after.find(':').expect("colon");
    let rest = after[colon + 1..].trim_start();
    let end = rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len());
    rest[..end].parse::<u64>().unwrap_or_else(|_| panic!("bad u64 for {key}"))
}

fn parse_f64_field(json: &str, key: &str) -> f64 {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let after = &json[pos + needle.len()..];
    let colon = after.find(':').expect("colon");
    let rest = after[colon + 1..].trim_start();
    let end = rest
        .find(|c: char| !c.is_ascii_digit() && c != '.' && c != '-')
        .unwrap_or(rest.len());
    rest[..end].parse::<f64>().unwrap_or_else(|_| panic!("bad f64 for {key}"))
}

fn parse_u64_array(json: &str, key: &str) -> Vec<u64> {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let after = &json[pos + needle.len()..];
    let lb = after.find('[').expect("[");
    let rb = after[lb + 1..].find(']').expect("]");
    let inner = &after[lb + 1..lb + 1 + rb];
    inner
        .split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u64>().unwrap_or_else(|_| panic!("bad int in {key}: {s}")))
        .collect()
}

fn fmt_ols(o: &OlsFit) -> String {
    format!(
        "{{\"n\":{},\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"ci95_low\":{:.6},\"ci95_high\":{:.6}}}",
        o.n, o.slope, o.intercept, o.r2, o.ci95_low, o.ci95_high
    )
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
            other => panic!("unknown arg: {other}"),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty() && !out_path.is_empty(), "usage: prime_fglm_rur --seeds SEEDS.json --out results.json");

    let seeds_txt = fs::read_to_string(&seeds_path).expect("read SEEDS.json");
    let t_total = Instant::now();

    // Parse streams & params
    let s_p1 = parse_u64_field(&seeds_txt, "panel1_regular_ideals");
    let s_p2_fp2 = parse_u64_field(&seeds_txt, "panel2_fp2_s3");
    let s_p2_fp3 = parse_u64_field(&seeds_txt, "panel2_fp3_s3");
    let s_p2_ec = parse_u64_field(&seeds_txt, "panel2_fp3_ecdlp_curves");
    let s_p2_rho = parse_u64_field(&seeds_txt, "panel2_fp3_rho_walks");
    let s_p3_c = parse_u64_field(&seeds_txt, "panel3_cold_curves");
    let s_p3_fb = parse_u64_field(&seeds_txt, "panel3_factor_bases");
    let s_p3_t = parse_u64_field(&seeds_txt, "panel3_targets");
    let s_p4_t = parse_u64_field(&seeds_txt, "panel4_e2e_targets");
    let s_p4_s = parse_u64_field(&seeds_txt, "panel4_e2e_shifts");
    let s_p4_r = parse_u64_field(&seeds_txt, "panel4_rho_walks");

    let p1_prime = parse_u64_field(&seeds_txt, "prime");
    let p1_dims: Vec<usize> = parse_u64_array(&seeds_txt, "dims")
        .into_iter()
        .map(|x| x as usize)
        .collect();
    let p1_inst = parse_u64_field(&seeds_txt, "instances_per_dim") as usize;

    let fp2_primes = parse_u64_array(&seeds_txt, "fp2_primes");
    let fp3_struct_primes = parse_u64_array(&seeds_txt, "fp3_structural_primes");
    let fp3_live_primes = parse_u64_array(&seeds_txt, "fp3_live_ecdlp_primes");
    let fp3_rho_targets = parse_u64_field(&seeds_txt, "fp3_rho_targets_per_curve") as usize;

    let cold_curve_bits: Vec<u32> = parse_u64_array(&seeds_txt, "cold_curve_bits")
        .into_iter()
        .map(|x| x as u32)
        .collect();
    let fb_sizes: Vec<usize> = parse_u64_array(&seeds_txt, "fb_sizes")
        .into_iter()
        .map(|x| x as usize)
        .collect();

    let fb_cuberoot_scale = parse_f64_field(&seeds_txt, "fb_cuberoot_scale");
    let fb_min_size = parse_u64_field(&seeds_txt, "fb_min_size") as usize;
    let p4_rho_targets = parse_u64_field(&seeds_txt, "rho_targets_per_curve") as usize;

    let p1 = run_panel1(p1_prime, &p1_dims, p1_inst, s_p1);
    let p2 = run_panel2(
        &fp2_primes,
        &fp3_struct_primes,
        &fp3_live_primes,
        fp3_rho_targets,
        s_p2_fp2,
        s_p2_fp3,
        s_p2_ec,
        s_p2_rho,
    );
    let p3 = run_panel3(&cold_curve_bits, &fb_sizes, s_p3_c, s_p3_fb, s_p3_t);
    let p4 = run_panel4(
        &p3.curves,
        &p3.curve_bits,
        fb_cuberoot_scale,
        fb_min_size,
        p4_rho_targets,
        s_p4_t,
        s_p4_s,
        s_p4_r,
    );

    let total_wall_s = t_total.elapsed().as_secs_f64();

    // Serialize JSON deterministically
    let mut j = String::with_capacity(65536);
    j.push_str("{\n");
    j.push_str("  \"study_id\": \"PRIME-FGLM-RUR-MULTIPLICATION-MATRIX-QUOTIENT-DIM-20261225\",\n");
    j.push_str(&format!("  \"total_wall_s\": {total_wall_s:.4},\n"));

    // Panel 1 summary & rows
    j.push_str(&format!(
        "  \"panel1_summary\": {{\"total_systems\":{},\"exact_dim_matches\":{},\"commutativity_matches\":{},\"stickelberger_matches\":{},\"lex_gb_parity_matches\":{},\"root_parity_matches\":{},\"rur_vs_fglm_core_speedup_d16\":{:.4},\"rur_vs_lex_total_speedup_d16\":{:.4},\"fglm_core_slope_vs_d\":{},\"rur_core_slope_vs_d\":{}}},\n",
        p1.total_systems,
        p1.exact_dim_matches,
        p1.commutativity_matches,
        p1.stickelberger_matches,
        p1.lex_gb_parity_matches,
        p1.root_parity_matches,
        p1.rur_vs_fglm_core_speedup_d16,
        p1.rur_vs_lex_total_speedup_d16,
        fmt_ols(&p1.fglm_core_slope_vs_d),
        fmt_ols(&p1.rur_core_slope_vs_d),
    ));
    j.push_str("  \"panel1_rows\": [\n");
    for (idx, r) in p1.rows.iter().enumerate() {
        let degs: Vec<String> = r.degrees.iter().map(|d| d.to_string()).collect();
        let comma = if idx + 1 < p1.rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"label\":\"{}\",\"nvars\":{},\"degrees\":[{}],\"expected_dim\":{},\"observed_dim\":{},\"commutativity_ok\":{},\"stickelberger_ok\":{},\"lex_gb_parity\":{},\"root_parity\":{},\"roots_found\":{},\"grev_gb_fmuls\":{},\"mulmat_build_fmuls\":{},\"fglm_core_fmuls\":{},\"fglm_total_fmuls\":{},\"rur_core_fmuls\":{},\"rur_total_fmuls\":{},\"lex_gb_fmuls\":{},\"lex_total_fmuls\":{},\"fglm_wall_ns\":{},\"rur_wall_ns\":{},\"lex_wall_ns\":{}}}{comma}\n",
            r.label, r.nvars, degs.join(","), r.expected_dim, r.observed_dim,
            r.commutativity_ok, r.stickelberger_ok, r.lex_gb_parity, r.root_parity,
            r.roots_found, r.grev_gb_fmuls, r.mulmat_build_fmuls,
            r.fglm_core_fmuls, r.fglm_total_fmuls, r.rur_core_fmuls, r.rur_total_fmuls,
            r.lex_gb_fmuls, r.lex_total_fmuls, r.fglm_wall_ns, r.rur_wall_ns, r.lex_wall_ns
        ));
    }
    j.push_str("  ],\n");

    // Panel 2 summary & rows
    j.push_str(&format!(
        "  \"panel2_summary\": {{\"struct_count\":{},\"struct_all_ok\":{},\"fp2_const_dim\":{},\"fp3_s3_const_dim\":{},\"fp3_live_curves\":{},\"fp3_live_max_dim\":{},\"fp3_live_all_verified\":{},\"fp3_live_comm_rate\":{:.6},\"fp3_live_parity_rate\":{:.6},\"fglm_weil_ols\":{},\"rur_weil_ols\":{},\"rho_fp3_ols\":{}}},\n",
        p2.struct_rows.len(),
        p2.struct_all_ok,
        p2.fp2_const_dim,
        p2.fp3_s3_const_dim,
        p2.live_rows.len(),
        p2.fp3_live_max_dim,
        p2.fp3_live_all_verified,
        p2.fp3_live_comm_rate,
        p2.fp3_live_parity_rate,
        fmt_ols(&p2.fglm_weil_ols),
        fmt_ols(&p2.rur_weil_ols),
        fmt_ols(&p2.rho_fp3_ols),
    ));
    j.push_str("  \"panel2_struct_rows\": [\n");
    for (idx, r) in p2.struct_rows.iter().enumerate() {
        let comma = if idx + 1 < p2.struct_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"label\":\"{}\",\"ext_deg\":{},\"p\":{},\"nvars\":{},\"quotient_dim\":{},\"commutativity_ok\":{},\"fglm_rur_root_parity\":{},\"fglm_core_fmuls\":{},\"rur_core_fmuls\":{}}}{comma}\n",
            r.label, r.ext_deg, r.p, r.nvars, r.quotient_dim, r.commutativity_ok,
            r.fglm_rur_root_parity, r.fglm_core_fmuls, r.rur_core_fmuls
        ));
    }
    j.push_str("  ],\n");
    j.push_str("  \"panel2_fp3_live_rows\": [\n");
    for (idx, r) in p2.live_rows.iter().enumerate() {
        let comma = if idx + 1 < p2.live_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"p\":{},\"order_n\":{},\"log2_n\":{:.4},\"fb_size\":{},\"rels_collected\":{},\"trials\":{},\"min_quotient_dim\":{},\"max_quotient_dim\":{},\"comm_checks_passed\":{},\"fglm_rur_parity_checks\":{},\"fglm_rur_total_targets\":{},\"fglm_rel_fmuls\":{},\"rur_rel_fmuls\":{},\"fglm_alg_only_fmuls\":{},\"rur_alg_only_fmuls\":{},\"la_fmuls\":{},\"weil_verified\":{},\"weil_wall_ns\":{},\"rho_verified_count\":{},\"rho_mean_fmuls\":{:.2},\"rho_mean_wall_ns\":{:.2}}}{comma}\n",
            r.p, r.order_n, r.log2_n, r.fb_size, r.rels_collected, r.trials,
            r.min_quotient_dim, r.max_quotient_dim, r.comm_checks_passed,
            r.fglm_rur_parity_checks, r.fglm_rur_total_targets,
            r.fglm_rel_fmuls, r.rur_rel_fmuls, r.fglm_alg_only_fmuls, r.rur_alg_only_fmuls,
            r.la_fmuls, r.weil_verified, r.weil_wall_ns, r.rho_verified_count,
            r.rho_mean_fmuls, r.rho_mean_wall_ns
        ));
    }
    j.push_str("  ],\n");

    // Panel 3 summary, agg_by_b, & rows
    j.push_str(&format!(
        "  \"panel3_summary\": {{\"total_curves\":{},\"total_trials\":{},\"exact_dim_2b_matches\":{},\"grevlex_xcheck_total\":{},\"grevlex_xcheck_ok\":{},\"comm_matches\":{},\"sparse_dense_matches\":{},\"stickelberger_matches\":{},\"root_parity_matches\":{},\"fglm_core_slope_vs_b\":{},\"rur_core_slope_vs_b\":{},\"rur_total_slope_vs_b\":{}}},\n",
        p3.curves.len(),
        p3.total_trials,
        p3.exact_dim_2b_matches,
        p3.grevlex_xcheck_total,
        p3.grevlex_xcheck_ok,
        p3.comm_matches,
        p3.sparse_dense_matches,
        p3.stickelberger_matches,
        p3.root_parity_matches,
        fmt_ols(&p3.fglm_core_slope_vs_b),
        fmt_ols(&p3.rur_core_slope_vs_b),
        fmt_ols(&p3.rur_total_slope_vs_b),
    ));
    j.push_str("  \"panel3_agg_by_b\": [\n");
    for (idx, a) in p3.agg_by_b.iter().enumerate() {
        let comma = if idx + 1 < p3.agg_by_b.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"b_size\":{},\"dim\":{},\"n_curves\":{},\"mean_fglm_core_fmuls\":{:.2},\"mean_fglm_total_fmuls\":{:.2},\"mean_rur_core_fmuls\":{:.2},\"mean_rur_total_fmuls\":{:.2},\"mean_direct_fmuls\":{:.2},\"fglm_to_rur_core_ratio\":{:.4}}}{comma}\n",
            a.b_size, a.dim, a.n_curves, a.mean_fglm_core_fmuls, a.mean_fglm_total_fmuls,
            a.mean_rur_core_fmuls, a.mean_rur_total_fmuls, a.mean_direct_fmuls,
            a.fglm_to_rur_core_ratio
        ));
    }
    j.push_str("  ],\n");
    j.push_str("  \"panel3_rows\": [\n");
    for (idx, r) in p3.rows.iter().enumerate() {
        let comma = if idx + 1 < p3.rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"curve_idx\":{},\"bits\":{},\"p\":{},\"order_n\":{},\"b_size\":{},\"expected_dim\":{},\"observed_dim\":{},\"grevlex_dim_checked\":{},\"grevlex_dim_ok\":{},\"staircase_exact\":{},\"commutativity_ok\":{},\"sparse_dense_parity\":{},\"stickelberger_ok\":{},\"root_parity_ok\":{},\"fp_roots_count\":{},\"fglm_core_fmuls\":{},\"fglm_total_fmuls\":{},\"rur_core_fmuls\":{},\"rur_total_fmuls\":{},\"direct_fmuls\":{},\"fglm_wall_ns\":{},\"rur_wall_ns\":{}}}{comma}\n",
            r.curve_idx, r.bits, r.p, r.order_n, r.b_size, r.expected_dim, r.observed_dim,
            r.grevlex_dim_checked, r.grevlex_dim_ok, r.staircase_exact, r.commutativity_ok,
            r.sparse_dense_parity, r.stickelberger_ok, r.root_parity_ok, r.fp_roots_count,
            r.fglm_core_fmuls, r.fglm_total_fmuls, r.rur_core_fmuls, r.rur_total_fmuls,
            r.direct_fmuls, r.fglm_wall_ns, r.rur_wall_ns
        ));
    }
    j.push_str("  ],\n");

    // Panel 4 summary & rows
    j.push_str(&format!(
        "  \"panel4_summary\": {{\"total_curves\":{},\"total_rho_verified\":{},\"total_direct_verified\":{},\"total_rur_verified\":{},\"total_fglm_verified\":{},\"fglm_slower_than_rho_count\":{},\"rur_slower_than_rho_count\":{},\"rho_ols_fmuls\":{},\"direct_ols_fmuls\":{},\"rur_ols_fmuls\":{},\"fglm_ols_fmuls\":{},\"ratio_18b_fglm_vs_rho\":{:.2},\"ratio_18b_rur_vs_rho\":{:.2},\"ratio_18b_direct_vs_rho\":{:.2}}},\n",
        p4.total_curves,
        p4.total_rho_verified,
        p4.total_direct_verified,
        p4.total_rur_verified,
        p4.total_fglm_verified,
        p4.fglm_slower_than_rho_count,
        p4.rur_slower_than_rho_count,
        fmt_ols(&p4.rho_ols_fmuls),
        fmt_ols(&p4.direct_ols_fmuls),
        fmt_ols(&p4.rur_ols_fmuls),
        fmt_ols(&p4.fglm_ols_fmuls),
        p4.ratio_18b_fglm_vs_rho,
        p4.ratio_18b_rur_vs_rho,
        p4.ratio_18b_direct_vs_rho,
    ));
    j.push_str("  \"panel4_rows\": [\n");
    for (idx, r) in p4.rows.iter().enumerate() {
        let comma = if idx + 1 < p4.rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"curve_idx\":{},\"bits\":{},\"p\":{},\"order_n\":{},\"log2_n\":{:.4},\"fb_size\":{},\"quotient_dim\":{},\"targets_tried\":{},\"rho_verified_count\":{},\"rho_mean_fmuls\":{:.2},\"rho_mean_wall_ns\":{:.2},\"direct_verified\":{},\"direct_fmuls\":{},\"direct_wall_ns\":{},\"rur_verified\":{},\"rur_fmuls\":{},\"rur_wall_ns\":{},\"fglm_verified\":{},\"fglm_fmuls\":{},\"fglm_wall_ns\":{}}}{comma}\n",
            r.curve_idx, r.bits, r.p, r.order_n, r.log2_n, r.fb_size, r.quotient_dim,
            r.targets_tried, r.rho_verified_count, r.rho_mean_fmuls, r.rho_mean_wall_ns,
            r.direct_verified, r.direct_fmuls, r.direct_wall_ns,
            r.rur_verified, r.rur_fmuls, r.rur_wall_ns,
            r.fglm_verified, r.fglm_fmuls, r.fglm_wall_ns
        ));
    }
    j.push_str("  ]\n");
    j.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create output dir");
    }
    fs::write(&out_path, &j).expect("write results.json");

    eprintln!(
        "Wave 81B completed in {:.3}s | P1: {}/{} exact (D16 RUR/FGLM {:.2}x) | P2: F_{{p^3}} {} curves (max_D={}, FGLM slope {:.3}, RUR slope {:.3}, rho {:.3}) | P3: {}/{} exact D=2|B| (FGLM slope {:.3}, RUR slope {:.3}) | P4: {}/{} curves verified (FGLM {:.3}, RUR {:.3}, Direct {:.3}, Rho {:.3}; 18b FGLM/Rho {:.1}x, RUR/Rho {:.1}x)",
        total_wall_s,
        p1.root_parity_matches, p1.total_systems, p1.rur_vs_fglm_core_speedup_d16,
        p2.live_rows.len(), p2.fp3_live_max_dim, p2.fglm_weil_ols.slope, p2.rur_weil_ols.slope, p2.rho_fp3_ols.slope,
        p3.exact_dim_2b_matches, p3.total_trials, p3.fglm_core_slope_vs_b.slope, p3.rur_core_slope_vs_b.slope,
        p4.total_fglm_verified, p4.total_curves, p4.fglm_ols_fmuls.slope, p4.rur_ols_fmuls.slope, p4.direct_ols_fmuls.slope, p4.rho_ols_fmuls.slope,
        p4.ratio_18b_fglm_vs_rho, p4.ratio_18b_rur_vs_rho
    );
}
