#![forbid(unsafe_code)]

mod math;
mod panel1;
mod panel2;

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use math::OlsFit;
use panel1::{run_panel1, Panel1Config, Panel1Summary};
use panel2::{
    run_panel2a_mpqs, run_panel2b_elliptic, E2eMethodSummary, MpqsConfig, MpqsSummary,
    Panel2EllipticConfig, Panel2EllipticSummary,
};

fn extract_u64(json: &str, key: &str) -> u64 {
    let needle = format!("\"{}\":", key);
    let pos = json
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {}", key))
        + needle.len();
    let rest = json[pos..].trim_start();
    let end = rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len());
    rest[..end]
        .parse::<u64>()
        .unwrap_or_else(|e| panic!("parse u64 for {}: {}", key, e))
}

fn extract_f64(json: &str, key: &str) -> f64 {
    let needle = format!("\"{}\":", key);
    let pos = json
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {}", key))
        + needle.len();
    let rest = json[pos..].trim_start();
    let end = rest
        .find(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-'))
        .unwrap_or(rest.len());
    rest[..end]
        .parse::<f64>()
        .unwrap_or_else(|e| panic!("parse f64 for {}: {}", key, e))
}

fn extract_section<'a>(json: &'a str, key: &str) -> &'a str {
    let needle = format!("\"{}\":", key);
    let start = json
        .find(&needle)
        .unwrap_or_else(|| panic!("missing section {}", key))
        + needle.len();
    let bytes = json.as_bytes();
    let mut i = start;
    while i < bytes.len() && bytes[i] != b'{' {
        i += 1;
    }
    let obj_start = i;
    let mut depth = 0i32;
    while i < bytes.len() {
        match bytes[i] {
            b'{' => depth += 1,
            b'}' => {
                depth -= 1;
                if depth == 0 {
                    return &json[obj_start..=i];
                }
            }
            _ => {}
        }
        i += 1;
    }
    panic!("unclosed section {}", key)
}

fn extract_u64_array(json: &str, key: &str) -> Vec<u64> {
    let needle = format!("\"{}\":", key);
    let pos = json
        .find(&needle)
        .unwrap_or_else(|| panic!("missing array {}", key))
        + needle.len();
    let rest = &json[pos..];
    let lb = rest.find('[').expect("array [");
    let rb = rest[lb..].find(']').expect("array ]") + lb;
    rest[lb + 1..rb]
        .split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u64>().expect("array int"))
        .collect()
}

fn fmt_ols(fit: &OlsFit) -> String {
    format!(
        "{{\"alpha\": {:.6}, \"beta\": {:.6}, \"beta_se\": {:.6}, \"beta_ci95_lo\": {:.6}, \"beta_ci95_hi\": {:.6}, \"r2\": {:.6}, \"ops30\": {:.2}, \"s30\": {:.6}}}",
        fit.alpha, fit.beta, fit.beta_se, fit.beta_ci95_lo, fit.beta_ci95_hi, fit.r2, fit.ops30, fit.s30
    )
}

fn fmt_e2e(m: &E2eMethodSummary) -> String {
    format!(
        "{{\"name\": \"{}\", \"total_solves\": {}, \"verified_solves\": {}, \"total_restarts\": {}, \"mean_s_all\": {:.6}, \"mean_s_18b\": {:.6}, \"total_wall_ms\": {:.3}, \"ols_ops\": {}}}",
        m.name,
        m.total_solves,
        m.verified_solves,
        m.total_restarts,
        m.mean_s_all,
        m.mean_s_18b,
        m.total_wall_ms,
        fmt_ols(&m.ols_ops)
    )
}

fn build_json(
    p1: &Panel1Summary,
    p2a: &MpqsSummary,
    p2b: &Panel2EllipticSummary,
    wall_s: f64,
) -> String {
    let mut out = String::with_capacity(262_144);
    out.push_str("{\n");
    out.push_str("  \"study_id\": \"PRIME-ELLIPTIC-SURFACE-MPQS-20261225\",\n");
    out.push_str(&format!("  \"wall_s\": {:.4},\n", wall_s));

    // Panel 1 summary
    out.push_str("  \"panel1_summary\": {\n");
    out.push_str(&format!("    \"total_curves\": {},\n", p1.total_curves));
    out.push_str(&format!(
        "    \"total_primary_sections_checked\": {},\n",
        p1.total_primary_sections_checked
    ));
    out.push_str(&format!(
        "    \"total_primary_sections_on_curve\": {},\n",
        p1.total_primary_sections_on_curve
    ));
    out.push_str(&format!(
        "    \"total_full_sections_checked\": {},\n",
        p1.total_full_sections_checked
    ));
    out.push_str(&format!(
        "    \"total_full_sections_on_curve\": {},\n",
        p1.total_full_sections_on_curve
    ));
    out.push_str(&format!(
        "    \"sum8_inf_verified\": {},\n",
        p1.sum8_inf_verified
    ));
    out.push_str(&format!(
        "    \"ctrl8_symbolic_found\": {},\n",
        p1.ctrl8_symbolic_found
    ));
    out.push_str(&format!("    \"ctrl8_max_norm\": {:.6},\n", p1.ctrl8_max_norm));
    out.push_str(&format!(
        "    \"svp4_over_n14_mean\": {:.6},\n",
        p1.svp4_over_n14_mean
    ));
    out.push_str(&format!(
        "    \"svp4_null_over_n14_mean\": {:.6},\n",
        p1.svp4_null_over_n14_mean
    ));
    out.push_str(&format!("    \"svp4_geom_ratio\": {:.6},\n", p1.svp4_geom_ratio));
    out.push_str(&format!(
        "    \"svp4_moving_geom_ratio\": {:.6},\n",
        p1.svp4_moving_geom_ratio
    ));
    out.push_str(&format!("    \"svp4_pooled_z\": {:.6},\n", p1.svp4_pooled_z));
    out.push_str(&format!(
        "    \"svp4_ols_fit\": {},\n",
        fmt_ols(&p1.svp4_ols_fit)
    ));
    out.push_str(&format!(
        "    \"fb_target_section_total\": {},\n",
        p1.fb_target_section_total
    ));
    out.push_str(&format!(
        "    \"fb_target_interval_total\": {},\n",
        p1.fb_target_interval_total
    ));
    out.push_str(&format!(
        "    \"fb_target_rand_mean_total\": {:.4},\n",
        p1.fb_target_rand_mean_total
    ));
    out.push_str(&format!(
        "    \"fb_target_section_pooled_z\": {:.6},\n",
        p1.fb_target_section_pooled_z
    ));
    out.push_str(&format!(
        "    \"fb_target_interval_pooled_z\": {:.6},\n",
        p1.fb_target_interval_pooled_z
    ));
    out.push_str(&format!(
        "    \"fb_homog_section_total\": {},\n",
        p1.fb_homog_section_total
    ));
    out.push_str(&format!(
        "    \"fb_homog_interval_total\": {},\n",
        p1.fb_homog_interval_total
    ));
    out.push_str(&format!(
        "    \"fb_homog_rand_mean_total\": {:.4},\n",
        p1.fb_homog_rand_mean_total
    ));
    out.push_str(&format!(
        "    \"fb_homog_section_pooled_z\": {:.6},\n",
        p1.fb_homog_section_pooled_z
    ));
    out.push_str(&format!(
        "    \"mean_j_coverage_full\": {:.6},\n",
        p1.mean_j_coverage_full
    ));
    out.push_str(&format!(
        "    \"mean_iso_coverage_full\": {:.6},\n",
        p1.mean_iso_coverage_full
    ));
    out.push_str(&format!(
        "    \"mean_iso_coverage_low_h_16_18b\": {:.6},\n",
        p1.mean_iso_coverage_low_h_16_18b
    ));
    out.push_str(&format!(
        "    \"common_short_vector_across_curves\": {}\n",
        p1.common_short_vector_across_curves
    ));
    out.push_str("  },\n");

    // Panel 1 per-curve records
    out.push_str("  \"panel1_curves\": [\n");
    for (i, r) in p1.curves.iter().enumerate() {
        let comma = if i + 1 < p1.curves.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"t0\": {}, \"order\": {}, \"a\": {}, \"b\": {}, \"j_inv\": {}, \"sections_on_4\": {}, \"sections_on_8\": {}, \"sum8_inf\": {}, \"lll_norm_4\": {:.6}, \"svp_norm_4\": {:.6}, \"svp_norm_4_over_n14\": {:.6}, \"svp_norm_moving_4\": {:.6}, \"svp_norm_moving_over_n14\": {:.6}, \"null_svp_mean\": {:.6}, \"null_svp_std\": {:.6}, \"svp_z_score\": {:.6}, \"lll_norm_8_ctrl\": {:.6}, \"ctrl8_found\": {}, \"fb_homog_section\": {}, \"fb_homog_interval\": {}, \"fb_homog_rand_mean\": {:.4}, \"fb_target_section\": {}, \"fb_target_interval\": {}, \"fb_target_rand_mean\": {:.4}, \"fb_target_section_z\": {:.6}, \"j_cov_full\": {:.6}, \"iso_cov_full\": {:.6}, \"iso_cov_low_h\": {:.6}}}{}\n",
            r.bits,
            r.p,
            r.t0,
            r.order,
            r.a,
            r.b,
            r.j_inv,
            r.sections_on_curve_4,
            r.sections_on_curve_8,
            r.sum8_is_inf,
            r.lll_norm_4,
            r.svp_norm_4,
            r.svp_norm_4_over_n14,
            r.svp_norm_moving_4,
            r.svp_norm_moving_over_n14,
            r.null_svp_mean,
            r.null_svp_std,
            r.svp_z_score,
            r.lll_norm_8_ctrl,
            r.ctrl8_found_symbolic,
            r.fb_homog_section,
            r.fb_homog_interval,
            r.fb_homog_rand_mean,
            r.fb_target_section,
            r.fb_target_interval,
            r.fb_target_rand_mean,
            r.fb_target_section_z,
            r.j_coverage_full,
            r.iso_coverage_full,
            r.iso_coverage_low_h,
            comma
        ));
    }
    out.push_str("  ],\n");

    // Panel 2A MPQS positive control
    out.push_str("  \"panel2a_mpqs_summary\": {\n");
    out.push_str(&format!("    \"total_semiprimes\": {},\n", p2a.total_semiprimes));
    out.push_str(&format!(
        "    \"total_periodicity_checks\": {},\n",
        p2a.total_periodicity_checks
    ));
    out.push_str(&format!(
        "    \"total_periodicity_mismatches\": {},\n",
        p2a.total_periodicity_mismatches
    ));
    out.push_str(&format!(
        "    \"all_norm_bounds_verified\": {},\n",
        p2a.all_norm_bounds_verified
    ));
    out.push_str(&format!("    \"factored_24_36b\": {},\n", p2a.factored_24_36b));
    out.push_str(&format!("    \"total_24_36b\": {},\n", p2a.total_24_36b));
    out.push_str(&format!("    \"factored_all\": {},\n", p2a.factored_all));
    out.push_str(&format!(
        "    \"mean_enrichment_32_40b\": {:.4},\n",
        p2a.mean_enrichment_32_40b
    ));
    out.push_str(&format!(
        "    \"min_enrichment_32_40b\": {:.4},\n",
        p2a.min_enrichment_32_40b
    ));
    out.push_str(&format!(
        "    \"max_enrichment_all\": {:.4},\n",
        p2a.max_enrichment_all
    ));
    out.push_str(&format!(
        "    \"min_div_dft_amp\": {:.4},\n",
        p2a.min_div_dft_amp
    ));
    out.push_str(&format!("    \"min_div_chi2_z\": {:.4}\n", p2a.min_div_chi2_z));
    out.push_str("  },\n");

    out.push_str("  \"panel2a_mpqs_records\": [\n");
    for (i, r) in p2a.records.iter().enumerate() {
        let comma = if i + 1 < p2a.records.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"bits\": {}, \"n\": {}, \"p1\": {}, \"p2\": {}, \"periodicity_checks\": {}, \"periodicity_mismatches\": {}, \"max_q_over_n\": {:.6}, \"mean_log2_q_over_log2_n\": {:.6}, \"norm_bound_verified\": {}, \"q_smooth\": {}, \"q_total\": {}, \"rand_smooth\": {}, \"rand_total\": {}, \"enrichment\": {:.4}, \"max_div_dft_amp\": {:.4}, \"max_div_chi2_z\": {:.4}, \"max_smooth_chi2_z\": {:.4}, \"factored\": {}, \"factor_found\": {}, \"fb_size\": {}, \"relations\": {}}}{}\n",
            r.bits,
            r.n,
            r.p1,
            r.p2,
            r.periodicity_checks,
            r.periodicity_mismatches,
            r.max_q_over_n,
            r.mean_log2_q_over_log2_n,
            r.norm_bound_verified,
            r.q_smooth_count,
            r.q_total_count,
            r.rand_smooth_count,
            r.rand_total_count,
            r.smoothness_enrichment,
            r.max_div_dft_amp,
            r.max_div_chi2_z,
            r.max_smooth_chi2_z,
            r.factored,
            r.factor_found,
            r.fb_size,
            r.relations_collected,
            comma
        ));
    }
    out.push_str("  ],\n");

    // Panel 2B & 2C elliptic sieve + E2E solves
    out.push_str("  \"panel2b_elliptic_summary\": {\n");
    out.push_str(&format!("    \"total_curves\": {},\n", p2b.total_curves));
    out.push_str(&format!(
        "    \"null_pooled_rate_2pt\": {:.6},\n",
        p2b.null_pooled_rate_2pt
    ));
    out.push_str(&format!(
        "    \"null_pooled_rate_3pt\": {:.6},\n",
        p2b.null_pooled_rate_3pt
    ));
    out.push_str(&format!(
        "    \"overall_max_dft\": {:.6},\n",
        p2b.overall_max_dft
    ));
    out.push_str(&format!(
        "    \"overall_max_chi2_z\": {:.6},\n",
        p2b.overall_max_chi2_z
    ));
    out.push_str(&format!(
        "    \"overall_max_pooled_ell_z\": {:.6},\n",
        p2b.overall_max_pooled_ell_z
    ));
    out.push_str(&format!(
        "    \"total_cut_4pt_bezout_checks\": {},\n",
        p2b.total_cut_4pt_bezout_checks
    ));
    out.push_str(&format!(
        "    \"total_cut_4pt_bezout_ok\": {},\n",
        p2b.total_cut_4pt_bezout_ok
    ));
    out.push_str(&format!(
        "    \"total_cut_4pt_in_fb2\": {},\n",
        p2b.total_cut_4pt_in_fb2
    ));
    out.push_str("    \"families\": [\n");
    for (i, f) in p2b.families.iter().enumerate() {
        let comma = if i + 1 < p2b.families.len() { "," } else { "" };
        out.push_str(&format!(
            "      {{\"name\": \"{}\", \"total_on_curve\": {}, \"total_hit_2pt\": {}, \"total_hit_3pt\": {}, \"pooled_rate_2pt\": {:.6}, \"pooled_rate_3pt\": {:.6}, \"ratio_2pt_vs_null\": {:.6}, \"ratio_3pt_vs_null\": {:.6}, \"z_2pt_vs_null\": {:.6}, \"z_3pt_vs_null\": {:.6}, \"max_dft_2pt\": {:.6}, \"max_chi2_z_2pt\": {:.6}, \"max_dft_3pt\": {:.6}, \"max_chi2_z_3pt\": {:.6}, \"mean_chi2_z_2pt\": {:.6}, \"max_pooled_ell_z\": {:.6}}}{}\n",
            f.name,
            f.total_on_curve,
            f.total_hit_2pt,
            f.total_hit_3pt,
            f.pooled_rate_2pt,
            f.pooled_rate_3pt,
            f.ratio_2pt_vs_null,
            f.ratio_3pt_vs_null,
            f.z_2pt_vs_null,
            f.z_3pt_vs_null,
            f.max_dft_2pt,
            f.max_chi2_z_2pt,
            f.max_dft_3pt,
            f.max_chi2_z_3pt,
            f.mean_chi2_z_2pt,
            f.max_pooled_ell_z,
            comma
        ));
    }
    out.push_str("    ],\n");
    out.push_str(&format!("    \"e2e_rho\": {},\n", fmt_e2e(&p2b.e2e_rho)));
    out.push_str(&format!("    \"e2e_sieve2\": {},\n", fmt_e2e(&p2b.e2e_sieve2)));
    out.push_str(&format!("    \"e2e_sieve3\": {}\n", fmt_e2e(&p2b.e2e_sieve3)));
    out.push_str("  },\n");

    out.push_str("  \"panel2b_curves\": [\n");
    for (i, r) in p2b.curves.iter().enumerate() {
        let comma = if i + 1 < p2b.curves.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"order\": {}, \"b2\": {}, \"b3\": {}, \"null_r2\": {:.6}, \"null_r3\": {:.6}, \"deg1_r2\": {:.6}, \"deg2_r2\": {:.6}, \"deg3_r2\": {:.6}, \"cut2_r2\": {:.6}, \"deg1_r3\": {:.6}, \"deg2_r3\": {:.6}, \"deg3_r3\": {:.6}, \"cut2_r3\": {:.6}, \"deg2_max_dft2\": {:.6}, \"deg2_max_z2\": {:.6}, \"cut2_bezout_checks\": {}, \"cut2_bezout_ok\": {}, \"rho_mean_ops\": {:.2}, \"rho_mean_s\": {:.6}, \"rho_wall_ms\": {:.3}, \"sieve2_mean_ops\": {:.2}, \"sieve2_mean_s\": {:.6}, \"sieve2_wall_ms\": {:.3}, \"sieve3_mean_ops\": {:.2}, \"sieve3_mean_s\": {:.6}, \"sieve3_wall_ms\": {:.3}}}{}\n",
            r.bits,
            r.p,
            r.order,
            r.b2_size,
            r.b3_size,
            r.null_rate_2pt,
            r.null_rate_3pt,
            r.deg1.rate_2pt,
            r.deg2.rate_2pt,
            r.deg3.rate_2pt,
            r.cut2.rate_2pt,
            r.deg1.rate_3pt,
            r.deg2.rate_3pt,
            r.deg3.rate_3pt,
            r.cut2.rate_3pt,
            r.deg2.max_dft_2pt,
            r.deg2.max_chi2_z_2pt,
            r.cut2_full_4pt_bezout_checks,
            r.cut2_full_4pt_bezout_ok,
            r.rho_mean_ops,
            r.rho_mean_s,
            r.rho_wall_ms,
            r.sieve2_mean_ops,
            r.sieve2_mean_s,
            r.sieve2_wall_ms,
            r.sieve3_mean_ops,
            r.sieve3_mean_s,
            r.sieve3_wall_ms,
            comma
        ));
    }
    out.push_str("  ]\n");
    out.push_str("}\n");
    out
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
            other => panic!("unexpected arg: {}", other),
        }
    }
    assert!(!seeds_path.is_empty(), "--seeds required");
    assert!(!out_path.is_empty(), "--out required");

    let t0 = Instant::now();
    let raw = fs::read_to_string(&seeds_path).expect("read SEEDS.json");

    let streams = extract_section(&raw, "streams");
    let p1_sec = extract_section(&raw, "panel1_mestre_surface");
    let p2a_sec = extract_section(&raw, "panel2_mpqs_control");
    let p2b_sec = extract_section(&raw, "panel2_elliptic_sieve");

    let fixed_vec = extract_u64_array(p1_sec, "fixed_roots");
    let mut fixed_roots = [0u64; 7];
    fixed_roots.copy_from_slice(&fixed_vec[..7]);

    let p1_cfg = Panel1Config {
        fixed_roots,
        bit_schedule: extract_u64_array(p1_sec, "bit_schedule")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        kernel_null_replicates: extract_u64(p1_sec, "kernel_null_replicates") as usize,
        factor_base_size: extract_u64(p1_sec, "factor_base_size") as usize,
        fb_random_replicates: extract_u64(p1_sec, "fb_random_replicates") as usize,
        fb_targets_per_curve: extract_u64(p1_sec, "fb_targets_per_curve") as usize,
        low_height_t_bound: extract_u64(p1_sec, "low_height_t_bound"),
        seed_prime_gen: extract_u64(streams, "panel1_prime_gen"),
        seed_kernel_null: extract_u64(streams, "panel1_kernel_null"),
        seed_fb_weights: extract_u64(streams, "panel1_fb_weights"),
        seed_fb_targets: extract_u64(streams, "panel1_fb_targets"),
        seed_fb_random_null: extract_u64(streams, "panel1_fb_random_null"),
    };

    let p2a_cfg = MpqsConfig {
        bit_lengths: extract_u64_array(p2a_sec, "bit_lengths")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        semiprimes_per_bit: extract_u64(p2a_sec, "semiprimes_per_bit") as usize,
        smooth_prime_bounds: extract_u64_array(p2a_sec, "smooth_prime_bounds"),
        smooth_half_widths: extract_u64_array(p2a_sec, "smooth_half_widths")
            .into_iter()
            .map(|v| v as i64)
            .collect(),
        smooth_multipliers: extract_u64(p2a_sec, "smooth_multipliers"),
        smooth_random_samples: extract_u64(p2a_sec, "smooth_random_samples") as usize,
        factor_prime_bounds: extract_u64_array(p2a_sec, "factor_prime_bounds"),
        factor_half_widths: extract_u64_array(p2a_sec, "factor_half_widths")
            .into_iter()
            .map(|v| v as i64)
            .collect(),
        periodicity_primes: extract_u64_array(p2a_sec, "periodicity_primes")
            .into_iter()
            .map(|v| v as usize)
            .collect(),
        periodicity_window: extract_u64(p2a_sec, "periodicity_window") as usize,
        seed_semiprimes: extract_u64(streams, "panel2_mpqs_semiprimes"),
        seed_rand_int: extract_u64(streams, "panel2_mpqs_rand_int"),
    };

    let p2b_cfg = Panel2EllipticConfig {
        bit_schedule: extract_u64_array(p2b_sec, "bit_schedule")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        sieve_length: extract_u64(p2b_sec, "sieve_length") as usize,
        b2_sqrt_scale: extract_f64(p2b_sec, "b2_sqrt_scale"),
        b3_cbrt_scale: extract_f64(p2b_sec, "b3_cbrt_scale"),
        random_null_replicates: extract_u64(p2b_sec, "random_null_replicates") as usize,
        periodicity_primes: extract_u64_array(p2b_sec, "periodicity_primes")
            .into_iter()
            .map(|v| v as usize)
            .collect(),
        e2e_targets_per_curve: extract_u64(p2b_sec, "e2e_targets_per_curve") as usize,
        rho_walk_width: extract_u64(p2b_sec, "rho_walk_width") as usize,
        seed_curve_gen: extract_u64(streams, "panel2_curve_gen"),
        seed_poly_coeffs: extract_u64(streams, "panel2_poly_coeffs"),
        seed_random_targets: extract_u64(streams, "panel2_random_targets"),
        seed_e2e_targets: extract_u64(streams, "panel2_e2e_targets"),
        seed_rho_walks: extract_u64(streams, "panel2_rho_walks"),
    };

    let p1 = run_panel1(&p1_cfg);
    let p2a = run_panel2a_mpqs(&p2a_cfg);
    let p2b = run_panel2b_elliptic(&p2b_cfg);
    let wall_s = t0.elapsed().as_secs_f64();

    let json = build_json(&p1, &p2a, &p2b, wall_s);
    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create output parent dir");
    }
    fs::write(&out_path, json).expect("write results.json");

    println!(
        "Wave 53A complete in {:.3}s | P1: {}/{} primary on-curve, {}/{} ctrl8 <=sqrt(8), svp4/null={:.4} (Z={:+.3}, beta={:.4}), fb_tgt_Z={:+.3} | P2A MPQS: {}/{} mismatches, {}/{} factored, enrich32_40={:.1}x | P2B E(F_p): max_DFT={:.3}, max_pooled_Z={:.3}, rho={}/{} (beta={:.4}, ops30={:.0}) vs sieve2 (beta={:.4}, ops30={:.0}) vs sieve3 (beta={:.4}, ops30={:.0})",
        wall_s,
        p1.total_primary_sections_on_curve,
        p1.total_primary_sections_checked,
        p1.ctrl8_symbolic_found,
        p1.total_curves,
        p1.svp4_geom_ratio,
        p1.svp4_pooled_z,
        p1.svp4_ols_fit.beta,
        p1.fb_target_section_pooled_z,
        p2a.total_periodicity_mismatches,
        p2a.total_periodicity_checks,
        p2a.factored_all,
        p2a.total_semiprimes,
        p2a.mean_enrichment_32_40b,
        p2b.overall_max_dft,
        p2b.overall_max_pooled_ell_z,
        p2b.e2e_rho.verified_solves,
        p2b.e2e_rho.total_solves,
        p2b.e2e_rho.ols_ops.beta,
        p2b.e2e_rho.ols_ops.ops30,
        p2b.e2e_sieve2.ols_ops.beta,
        p2b.e2e_sieve2.ols_ops.ops30,
        p2b.e2e_sieve3.ols_ops.beta,
        p2b.e2e_sieve3.ols_ops.ops30,
    );
}

#[cfg(test)]
mod tests {
    use super::math::*;
    use super::panel1::*;
    use super::panel2::*;

    #[test]
    fn test_mestre_identity_and_8pt_sum() {
        let fixed = [0, 1, 2, 3, 4, 6, 9];
        let p = 4099u64;
        let sp = specialize_mestre(&fixed, 16, p).expect("valid specialization");
        for pt in &sp.sections {
            assert!(sp.curve.is_on_curve(*pt));
        }
        let mut s = Point::Inf;
        for &pt in &sp.sections {
            s = sp.curve.add(s, pt);
        }
        assert_eq!(s, Point::Inf);
    }

    #[test]
    fn test_lll_and_exact_svp_recovers_planted_relation() {
        let order = 65521u64;
        // Planted relation: 2*1 + (-1)*d2 + 1*d3 + (-1)*d4 == 0 mod order
        let d2 = 12345u64;
        let d3 = 23456u64;
        let d4 = mod_add(mod_sub(2, d2, order), d3, order);
        let basis = lll_reduce(kernel_lattice_basis(&[1, d2, d3, d4], order));
        let (svp, vec) = exact_svp(&basis);
        assert!(svp <= (7.0f64).sqrt() + 1e-6);
        let check: i128 = vec[0]
            + vec[1] * (d2 as i128)
            + vec[2] * (d3 as i128)
            + vec[3] * (d4 as i128);
        assert_eq!(check.rem_euclid(order as i128), 0);
    }

    #[test]
    fn test_poly_roots_and_bezout_4pt() {
        let p = 4099u64;
        let mut rng = SplitMix64::new(12345);
        // (x - 10)(x - 20)(x - 30)(x - 40) mod p
        let mut f = vec![1u64];
        for r in [10u64, 20, 30, 40] {
            let mut nxt = vec![0u64; f.len() + 1];
            for (i, &c) in f.iter().enumerate() {
                nxt[i] = mod_sub(nxt[i], mod_mul(c, r, p), p);
                nxt[i + 1] = mod_add(nxt[i + 1], c, p);
            }
            f = nxt;
        }
        let roots = poly_roots_mod_p(&f, p, &mut rng);
        assert_eq!(roots, vec![10, 20, 30, 40]);
    }

    #[test]
    fn test_pollard_rho_and_bsgs_parity() {
        let p = 4099u64;
        let fixed = [0, 1, 2, 3, 4, 6, 9];
        let sp = specialize_mestre(&fixed, 16, p).unwrap();
        let order = sp.curve.order_exact();
        assert!(is_prime_u64(order));
        let gen = sp.sections[0];
        let target = sp.curve.mul(1337, gen);
        assert_eq!(sp.curve.dlog_bsgs(gen, target, order), Some(1337));
        let mut rng = SplitMix64::new(777);
        let (x_rec, ops, _) = pollard_rho_w(&sp.curve, gen, target, order, 16, &mut rng);
        assert_eq!(x_rec, 1337);
        assert!(ops > 0);
    }

    #[test]
    fn test_mpqs_positive_control_mini() {
        let cfg = MpqsConfig {
            bit_lengths: vec![24, 28],
            semiprimes_per_bit: 2,
            smooth_prime_bounds: vec![13, 19],
            smooth_half_widths: vec![12, 16],
            smooth_multipliers: 10,
            smooth_random_samples: 10000,
            factor_prime_bounds: vec![150, 260],
            factor_half_widths: vec![2048, 4096],
            periodicity_primes: vec![3, 5, 7],
            periodicity_window: 512,
            seed_semiprimes: 9991,
            seed_rand_int: 9992,
        };
        let res = run_panel2a_mpqs(&cfg);
        assert_eq!(res.total_periodicity_mismatches, 0);
        assert!(res.all_norm_bounds_verified);
        assert_eq!(res.factored_all, 4);
        assert!(res.min_div_chi2_z > 15.0);
    }

    #[test]
    fn test_silverman_exceptional_fibers_t23_t35() {
        // Exact Q-collinearity at t0=23 (P2+P3+P4=O) and t0=35 (P1+P2+P4=O)
        let fixed = [0, 1, 2, 3, 4, 6, 9];
        let sp23 = specialize_mestre(&fixed, 23, 4099).unwrap();
        let s23 = sp23.curve.add(
            sp23.curve.add(sp23.sections[1], sp23.sections[2]),
            sp23.sections[3],
        );
        assert_eq!(s23, Point::Inf);
        let sp35 = specialize_mestre(&fixed, 35, 4099).unwrap();
        let s35 = sp35.curve.add(
            sp35.curve.add(sp35.sections[0], sp35.sections[1]),
            sp35.sections[3],
        );
        assert_eq!(s35, Point::Inf);
    }

    #[test]
    fn test_periodicity_detector_calibration() {
        // Pure period-5 signal must yield huge DFT and chi2_z
        let seq: Vec<u8> = (0..1000).map(|t| if t % 5 == 2 { 1 } else { 0 }).collect();
        let m = periodicity_metrics(&seq, 5);
        assert!(m.dft_max_amp > 15.0);
        assert!(m.chi2_z > 100.0);
    }
}
