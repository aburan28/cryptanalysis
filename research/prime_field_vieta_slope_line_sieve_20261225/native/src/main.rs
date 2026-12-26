#![forbid(unsafe_code)]

use prime_vieta_slope_sieve::{
    run_panel1a, run_panel1b, run_panel2, run_panel3, OlsFit, Panel1aResults, Panel1bResults,
    Panel2Results, Panel3Results, SeedConfig,
};
use std::env;
use std::fmt::Write as _;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn fmt_ols(o: &OlsFit) -> String {
    format!(
        "{{\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"ci95_lo\":{:.6},\"ci95_hi\":{:.6},\"n\":{}}}",
        o.slope, o.intercept, o.r2, o.ci95_lo, o.ci95_hi, o.n
    )
}

fn fmt_opt_f64(v: f64) -> String {
    if v.is_finite() {
        format!("{v:.6}")
    } else {
        "null".to_string()
    }
}

fn serialize_results(
    cfg: &SeedConfig,
    p1a: &Panel1aResults,
    p1b: &Panel1bResults,
    p2: &Panel2Results,
    p3: &Panel3Results,
    wall_s: f64,
) -> String {
    let mut s = String::with_capacity(131_072);
    let _ = writeln!(s, "{{");
    let _ = writeln!(s, "  \"study_id\": \"{}\",", cfg.study_id);
    let _ = writeln!(s, "  \"master_seed\": {},", cfg.master_seed);
    let _ = writeln!(s, "  \"total_wall_s\": {:.6},", wall_s);

    // Panel 1A Summary
    let _ = writeln!(s, "  \"panel1a_summary\": {{");
    let _ = writeln!(s, "    \"total_curves\": {},", p1a.total_curves);
    let _ = writeln!(s, "    \"total_m2_targets\": {},", p1a.total_m2_targets);
    let _ = writeln!(
        s,
        "    \"total_m2_truth_rels\": {},",
        p1a.total_m2_truth_rels
    );
    let _ = writeln!(
        s,
        "    \"total_m2_vieta_rels\": {},",
        p1a.total_m2_vieta_rels
    );
    let _ = writeln!(s, "    \"total_m2_false_neg\": {},", p1a.total_m2_false_neg);
    let _ = writeln!(s, "    \"total_m2_false_pos\": {},", p1a.total_m2_false_pos);
    let _ = writeln!(
        s,
        "    \"min_m2_compression\": {:.6},",
        p1a.min_m2_compression
    );
    let _ = writeln!(
        s,
        "    \"max_m2_compression\": {:.6},",
        p1a.max_m2_compression
    );
    let _ = writeln!(s, "    \"m3_curves_tested\": {},", p1a.m3_curves_tested);
    let _ = writeln!(
        s,
        "    \"total_m3_truth_triples\": {},",
        p1a.total_m3_truth_triples
    );
    let _ = writeln!(
        s,
        "    \"total_m3_vieta_triples\": {},",
        p1a.total_m3_vieta_triples
    );
    let _ = writeln!(s, "    \"total_m3_false_neg\": {},", p1a.total_m3_false_neg);
    let _ = writeln!(s, "    \"total_m3_false_pos\": {},", p1a.total_m3_false_pos);
    let _ = writeln!(
        s,
        "    \"min_m3_compression_9l3\": {:.6},",
        p1a.min_m3_compression_9l3
    );
    let _ = writeln!(
        s,
        "    \"max_m3_compression_9l3\": {:.6}",
        p1a.max_m3_compression_9l3
    );
    let _ = writeln!(s, "  }},");

    // Panel 1A Rows
    let _ = writeln!(s, "  \"panel1a_rows\": [");
    for (i, r) in p1a.rows.iter().enumerate() {
        let comma = if i + 1 < p1a.rows.len() { "," } else { "" };
        let _ = writeln!(
            s,
            "    {{\"idx\":{},\"bits\":{},\"p\":{},\"n\":{},\"l2\":{},\"fb2_size\":{},\"m2_targets\":{},\"m2_truth_rels\":{},\"m2_vieta_rels\":{},\"m2_false_neg\":{},\"m2_false_pos\":{},\"m2_mean_slopes_tested\":{:.3},\"m2_compression_ratio\":{:.6},\"m3_tested\":{},\"l3\":{},\"fb3_size\":{},\"m3_truth_triples\":{},\"m3_vieta_triples\":{},\"m3_false_neg\":{},\"m3_false_pos\":{},\"m3_full_box_lines\":{},\"m3_compression_p2_over_9l3\":{:.6},\"m3_compression_exact\":{:.6}}}{comma}",
            r.idx,
            r.bits,
            r.p,
            r.n,
            r.l2,
            r.fb2_size,
            r.m2_targets,
            r.m2_truth_rels,
            r.m2_vieta_rels,
            r.m2_false_neg,
            r.m2_false_pos,
            r.m2_mean_slopes_tested,
            r.m2_compression_ratio,
            r.m3_tested,
            r.l3,
            r.fb3_size,
            r.m3_truth_triples,
            r.m3_vieta_triples,
            r.m3_false_neg,
            r.m3_false_pos,
            r.m3_full_box_lines,
            r.m3_compression_p2_over_9l3,
            r.m3_compression_exact
        );
    }
    let _ = writeln!(s, "  ],");

    // Panel 1B Summary
    let _ = writeln!(s, "  \"panel1b_summary\": {{");
    let _ = writeln!(s, "    \"total_primes\": {},", p1b.total_primes);
    let _ = writeln!(s, "    \"sieve_verified\": {},", p1b.sieve_verified);
    let _ = writeln!(s, "    \"rho_verified\": {},", p1b.rho_verified);
    let _ = writeln!(
        s,
        "    \"sieve_total_ops_ols\": {},",
        fmt_ols(&p1b.sieve_total_ops_ols)
    );
    let _ = writeln!(
        s,
        "    \"sieve_modmul_ols\": {},",
        fmt_ols(&p1b.sieve_modmul_ols)
    );
    let _ = writeln!(s, "    \"rho_ops_ols\": {},", fmt_ols(&p1b.rho_ops_ols));
    let _ = writeln!(
        s,
        "    \"bits_30_32_mean_ops_speedup\": {:.6},",
        p1b.bits_30_32_mean_ops_speedup
    );
    let _ = writeln!(
        s,
        "    \"bits_30_32_mean_modmul_speedup\": {:.6}",
        p1b.bits_30_32_mean_modmul_speedup
    );
    let _ = writeln!(s, "  }},");

    // Panel 1B Rows
    let _ = writeln!(s, "  \"panel1b_rows\": [");
    for (i, r) in p1b.rows.iter().enumerate() {
        let comma = if i + 1 < p1b.rows.len() { "," } else { "" };
        let _ = writeln!(
            s,
            "    {{\"idx\":{},\"bits\":{},\"p\":{},\"q\":{},\"g\":{},\"h\":{},\"m_floor_sqrt\":{},\"fb_bound\":{},\"fb_primes\":{},\"relations_found\":{},\"lines_sieved\":{},\"line_sieve_mod_muls\":{},\"line_sieve_total_ops\":{},\"line_sieve_wall_ms\":{:.4},\"line_sieve_verified\":{},\"rho_ops\":{},\"rho_wall_ms\":{:.4},\"rho_verified\":{},\"ops_speedup_rho_over_sieve\":{:.6},\"modmul_speedup_rho_over_sieve\":{:.6}}}{comma}",
            r.idx,
            r.bits,
            r.p,
            r.q,
            r.g,
            r.h,
            r.m_floor_sqrt,
            r.fb_bound,
            r.fb_primes,
            r.relations_found,
            r.lines_sieved,
            r.line_sieve_mod_muls,
            r.line_sieve_total_ops,
            r.line_sieve_wall_ms,
            r.line_sieve_verified,
            r.rho_ops,
            r.rho_wall_ms,
            r.rho_verified,
            r.ops_speedup_rho_over_sieve,
            r.modmul_speedup_rho_over_sieve
        );
    }
    let _ = writeln!(s, "  ],");

    // Panel 2 Summary
    let _ = writeln!(s, "  \"panel2_summary\": {{");
    let _ = writeln!(s, "    \"total_curves\": {},", p2.total_curves);
    let _ = writeln!(s, "    \"m2_total_slopes\": {},", p2.m2_total_slopes);
    let _ = writeln!(s, "    \"m2_hist_bins\": {:?},", p2.m2_hist_bins);
    let _ = writeln!(s, "    \"m2_chi2\": {:.6},", p2.m2_chi2);
    let _ = writeln!(s, "    \"m2_chi2_p\": {:.6},", p2.m2_chi2_p);
    let _ = writeln!(s, "    \"m2_ks_d\": {:.6},", p2.m2_ks_d);
    let _ = writeln!(s, "    \"m2_ks_p\": {:.6},", p2.m2_ks_p);
    let _ = writeln!(s, "    \"m2_e2_in_box_obs\": {},", p2.m2_e2_in_box_obs);
    let _ = writeln!(s, "    \"m2_e2_in_box_exp\": {:.4},", p2.m2_e2_in_box_exp);
    let _ = writeln!(s, "    \"m2_e2_box_ratio\": {:.6},", p2.m2_e2_box_ratio);
    let _ = writeln!(s, "    \"m2_e2_box_z\": {:.6},", p2.m2_e2_box_z);
    let _ = writeln!(s, "    \"m2_rels_obs\": {},", p2.m2_rels_obs);
    let _ = writeln!(s, "    \"m2_rels_exp_exact\": {:.4},", p2.m2_rels_exp_exact);
    let _ = writeln!(s, "    \"m2_rels_exp_fb2\": {:.4},", p2.m2_rels_exp_fb2);
    let _ = writeln!(s, "    \"m2_rels_ratio\": {:.6},", p2.m2_rels_ratio);
    let _ = writeln!(s, "    \"m2_rels_z\": {:.6},", p2.m2_rels_z);
    let _ = writeln!(
        s,
        "    \"m3_total_indep_pairs\": {},",
        p2.m3_total_indep_pairs
    );
    let _ = writeln!(
        s,
        "    \"m3_total_signed_lines\": {},",
        p2.m3_total_signed_lines
    );
    let _ = writeln!(s, "    \"m3_hist_bins\": {:?},", p2.m3_hist_bins);
    let _ = writeln!(s, "    \"m3_chi2\": {:.6},", p2.m3_chi2);
    let _ = writeln!(s, "    \"m3_chi2_p\": {:.6},", p2.m3_chi2_p);
    let _ = writeln!(s, "    \"m3_ks_d\": {:.6},", p2.m3_ks_d);
    let _ = writeln!(s, "    \"m3_ks_p\": {:.6},", p2.m3_ks_p);
    let _ = writeln!(s, "    \"m3_e3_in_box_obs\": {},", p2.m3_e3_in_box_obs);
    let _ = writeln!(s, "    \"m3_e3_in_box_exp\": {:.4},", p2.m3_e3_in_box_exp);
    let _ = writeln!(s, "    \"m3_e3_box_ratio\": {:.6},", p2.m3_e3_box_ratio);
    let _ = writeln!(s, "    \"m3_e3_box_z\": {:.6},", p2.m3_e3_box_z);
    let _ = writeln!(
        s,
        "    \"m3_generic_a_curves\": {},",
        p2.m3_generic_a_curves
    );
    let _ = writeln!(s, "    \"m3_generic_a_pairs\": {},", p2.m3_generic_a_pairs);
    let _ = writeln!(s, "    \"m3_generic_a_chi2\": {:.6},", p2.m3_generic_a_chi2);
    let _ = writeln!(
        s,
        "    \"m3_generic_a_chi2_p\": {:.6},",
        p2.m3_generic_a_chi2_p
    );
    let _ = writeln!(s, "    \"m3_generic_a_ks_d\": {:.6},", p2.m3_generic_a_ks_d);
    let _ = writeln!(s, "    \"m3_generic_a_ks_p\": {:.6},", p2.m3_generic_a_ks_p);
    let _ = writeln!(
        s,
        "    \"m3_generic_a_box_ratio\": {:.6},",
        p2.m3_generic_a_box_ratio
    );
    let _ = writeln!(
        s,
        "    \"m3_generic_a_box_z\": {:.6},",
        p2.m3_generic_a_box_z
    );
    let _ = writeln!(
        s,
        "    \"m3_abscissa_hits_obs\": {},",
        p2.m3_abscissa_hits_obs
    );
    let _ = writeln!(
        s,
        "    \"m3_abscissa_hits_exp\": {:.4},",
        p2.m3_abscissa_hits_exp
    );
    let _ = writeln!(s, "    \"m3_hits_z\": {:.6},", p2.m3_hits_z);
    let _ = writeln!(
        s,
        "    \"m3_mean_candidates_per_rel\": {:.4},",
        p2.m3_mean_candidates_per_rel
    );
    let _ = writeln!(
        s,
        "    \"small_mb_total_lines\": {},",
        p2.small_mb_total_lines
    );
    let _ = writeln!(s, "    \"small_mb_max_m2\": {},", p2.small_mb_max_m2);
    let _ = writeln!(
        s,
        "    \"small_mb_e2_mean_norm\": {:.6},",
        p2.small_mb_e2_mean_norm
    );
    let _ = writeln!(
        s,
        "    \"small_mb_e3_mean_norm\": {:.6},",
        p2.small_mb_e3_mean_norm
    );
    let _ = writeln!(s, "    \"small_mb_half_hits\": {},", p2.small_mb_half_hits);
    let _ = writeln!(
        s,
        "    \"rand_null_half_hits\": {},",
        p2.rand_null_half_hits
    );
    let _ = writeln!(
        s,
        "    \"small_mb_enrichment_ratio\": {:.6},",
        p2.small_mb_enrichment_ratio
    );
    let _ = writeln!(
        s,
        "    \"small_mb_enrichment_z\": {:.6},",
        p2.small_mb_enrichment_z
    );
    let _ = writeln!(s, "    \"small_mb_fb_hits\": {},", p2.small_mb_fb_hits);
    let _ = writeln!(s, "    \"rand_null_fb_hits\": {}", p2.rand_null_fb_hits);
    let _ = writeln!(s, "  }},");

    // Panel 2 Rows
    let _ = writeln!(s, "  \"panel2_rows\": [");
    for (i, r) in p2.rows.iter().enumerate() {
        let comma = if i + 1 < p2.rows.len() { "," } else { "" };
        let _ = writeln!(
            s,
            "    {{\"idx\":{},\"bits\":{},\"p\":{},\"n\":{},\"l2\":{},\"fb2_size\":{},\"m2_slopes\":{},\"m2_e2_in_box\":{},\"m2_e2_box_expected\":{:.3},\"m2_rels\":{},\"m2_rels_expected\":{:.3},\"m2_sqrt_ops_per_rel\":{},\"m2_theory_p_over_l\":{:.3},\"l3\":{},\"m3_indep_pairs\":{},\"m3_signed_lines\":{},\"m3_e3_in_box\":{},\"m3_e3_box_expected\":{:.3},\"m3_abscissa_hits\":{},\"m3_abscissa_expected\":{:.4},\"small_mb_lines\":{},\"small_mb_half_hits\":{},\"rand_null_half_hits\":{},\"small_mb_fb_hits\":{},\"rand_null_fb_hits\":{}}}{comma}",
            r.idx,
            r.bits,
            r.p,
            r.n,
            r.l2,
            r.fb2_size,
            r.m2_slopes,
            r.m2_e2_in_box,
            r.m2_e2_box_expected,
            r.m2_rels,
            r.m2_rels_expected,
            fmt_opt_f64(r.m2_sqrt_ops_per_rel),
            r.m2_theory_p_over_l,
            r.l3,
            r.m3_indep_pairs,
            r.m3_signed_lines,
            r.m3_e3_in_box,
            r.m3_e3_box_expected,
            r.m3_abscissa_hits,
            r.m3_abscissa_expected,
            r.small_mb_lines,
            r.small_mb_half_hits,
            r.rand_null_half_hits,
            r.small_mb_fb_hits,
            r.rand_null_fb_hits
        );
    }
    let _ = writeln!(s, "  ],");

    // Panel 3 Summary
    let _ = writeln!(s, "  \"panel3_summary\": {{");
    let _ = writeln!(s, "    \"total_curves\": {},", p3.total_curves);
    let _ = writeln!(s, "    \"total_solves\": {},", p3.total_solves);
    let _ = writeln!(s, "    \"total_verified\": {},", p3.total_verified);
    let _ = writeln!(
        s,
        "    \"vieta_slower_than_mitm\": {},",
        p3.vieta_slower_than_mitm
    );
    let _ = writeln!(
        s,
        "    \"vieta_slower_than_rho\": {},",
        p3.vieta_slower_than_rho
    );
    let _ = writeln!(
        s,
        "    \"bits_18_vieta_over_mitm_ops30\": {:.6},",
        p3.bits_18_vieta_over_mitm_ops30
    );
    let _ = writeln!(
        s,
        "    \"bits_18_vieta_over_rho_ops30\": {:.6},",
        p3.bits_18_vieta_over_rho_ops30
    );
    let _ = writeln!(s, "    \"max_rho_peak_bytes\": {},", p3.max_rho_peak_bytes);
    let _ = writeln!(
        s,
        "    \"ols_ops30\": {{\"vieta_slope_sieve_m2_ic\":{},\"mitm_hash_m2_ic\":{},\"pollard_rho_w16\":{}}},",
        fmt_ols(&p3.vieta_ops30_ols),
        fmt_ols(&p3.mitm_ops30_ols),
        fmt_ols(&p3.rho_ops30_ols)
    );
    let _ = writeln!(
        s,
        "    \"ols_fmul\": {{\"vieta_slope_sieve_m2_ic\":{},\"mitm_hash_m2_ic\":{},\"pollard_rho_w16\":{}}},",
        fmt_ols(&p3.vieta_fmul_ols),
        fmt_ols(&p3.mitm_fmul_ols),
        fmt_ols(&p3.rho_fmul_ols)
    );
    let _ = writeln!(
        s,
        "    \"ols_wall_ms\": {{\"vieta_slope_sieve_m2_ic\":{},\"mitm_hash_m2_ic\":{},\"pollard_rho_w16\":{}}}",
        fmt_ols(&p3.vieta_wall_ols),
        fmt_ols(&p3.mitm_wall_ols),
        fmt_ols(&p3.rho_wall_ols)
    );
    let _ = writeln!(s, "  }},");

    // Panel 3 Rows
    let _ = writeln!(s, "  \"panel3_rows\": [");
    for (i, r) in p3.rows.iter().enumerate() {
        let comma = if i + 1 < p3.rows.len() { "," } else { "" };
        let _ = writeln!(
            s,
            "    {{\"idx\":{},\"bits\":{},\"p\":{},\"n\":{},\"l_bound\":{},\"fb_x_count\":{},\"vieta_m2\":{{\"ops30\":{},\"fmul\":{},\"finv\":{},\"wall_ms\":{:.4},\"peak_bytes\":{},\"relations_used\":{},\"targets_scanned\":{},\"verified\":{}}},\"mitm_m2\":{{\"ops30\":{},\"fmul\":{},\"finv\":{},\"wall_ms\":{:.4},\"peak_bytes\":{},\"relations_used\":{},\"targets_scanned\":{},\"verified\":{}}},\"pollard_rho_w16\":{{\"mean_ops30\":{:.2},\"mean_fmul\":{:.2},\"mean_wall_ms\":{:.4},\"peak_bytes\":{},\"verified\":{},\"targets\":{}}},\"vieta_over_mitm_ops30\":{:.4},\"vieta_over_rho_ops30\":{:.4}}}{comma}",
            r.idx,
            r.bits,
            r.p,
            r.n,
            r.l_bound,
            r.fb_x_count,
            r.vieta_m2.ops30,
            r.vieta_m2.fmul,
            r.vieta_m2.finv,
            r.vieta_m2.wall_ms,
            r.vieta_m2.peak_bytes,
            r.vieta_m2.relations_used,
            r.vieta_m2.targets_scanned,
            r.vieta_m2.verified,
            r.mitm_m2.ops30,
            r.mitm_m2.fmul,
            r.mitm_m2.finv,
            r.mitm_m2.wall_ms,
            r.mitm_m2.peak_bytes,
            r.mitm_m2.relations_used,
            r.mitm_m2.targets_scanned,
            r.mitm_m2.verified,
            r.rho_w16_mean_ops30,
            r.rho_w16_mean_fmul,
            r.rho_w16_mean_wall_ms,
            r.rho_w16_peak_bytes,
            r.rho_w16_verified,
            r.rho_w16_targets,
            r.vieta_over_mitm_ops30,
            r.vieta_over_rho_ops30
        );
    }
    let _ = writeln!(s, "  ]");
    let _ = writeln!(s, "}}");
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
            _ => {}
        }
        i += 1;
    }
    let seeds_path = seeds_path.expect("usage: prime_vieta_slope_sieve --seeds SEEDS.json --out results.json");
    let out_path = out_path.expect("usage: prime_vieta_slope_sieve --seeds SEEDS.json --out results.json");

    let t0 = Instant::now();
    let seeds_str = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");
    let cfg = SeedConfig::from_json_str(&seeds_str).expect("failed to parse SEEDS.json");

    let p1a = run_panel1a(&cfg);
    let p1b = run_panel1b(&cfg);
    let p2 = run_panel2(&cfg);
    let p3 = run_panel3(&cfg);
    let wall_s = t0.elapsed().as_secs_f64();

    let json = serialize_results(&cfg, &p1a, &p1b, &p2, &p3, wall_s);
    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(&out_path, json).expect("failed to write results.json");

    println!(
        "Wave 64A done in {:.3}s | P1A m2={}/{} (fn={},fp={}) m3={}/{} (fn={},fp={}) | P1B {}/{} sieve_slope={:.4} vs rho_slope={:.4} | P2 m2_slopes={} (p_chi2={:.3},p_ks={:.3},Z_box={:.2},Z_rel={:.2}) m3_pairs={} (p_chi2={:.3},p_ks={:.3},Z_box={:.2}) sm_Z={:.2} | P3 {}/{} verified vieta_slope={:.4} mitm_slope={:.4} rho_slope={:.4}",
        wall_s,
        p1a.total_m2_vieta_rels,
        p1a.total_m2_truth_rels,
        p1a.total_m2_false_neg,
        p1a.total_m2_false_pos,
        p1a.total_m3_vieta_triples,
        p1a.total_m3_truth_triples,
        p1a.total_m3_false_neg,
        p1a.total_m3_false_pos,
        p1b.sieve_verified,
        p1b.total_primes,
        p1b.sieve_total_ops_ols.slope,
        p1b.rho_ops_ols.slope,
        p2.m2_total_slopes,
        p2.m2_chi2_p,
        p2.m2_ks_p,
        p2.m2_e2_box_z,
        p2.m2_rels_z,
        p2.m3_total_indep_pairs,
        p2.m3_chi2_p,
        p2.m3_ks_p,
        p2.m3_e3_box_z,
        p2.small_mb_enrichment_z,
        p3.total_verified,
        p3.total_solves,
        p3.vieta_ops30_ols.slope,
        p3.mitm_ops30_ols.slope,
        p3.rho_ops30_ols.slope,
    );
}
