#![forbid(unsafe_code)]

mod ec;
mod lll;
mod panel1;
mod panel2;
mod panel3;
mod panel4;
mod prng;

use std::env;
use std::fmt::Write as _;
use std::fs;
use std::path::Path;
use std::time::Instant;

use prng::{parse_json_f64_vec, parse_json_u32_vec, parse_json_u64};

fn parse_json_f64(text: &str, key: &str) -> f64 {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing JSON key {key}"));
    let after = &text[pos + needle.len()..];
    let colon = after.find(':').expect("missing colon");
    let rest = after[colon + 1..].trim_start();
    let end = rest
        .find(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-' || c == '+' || c == 'e' || c == 'E'))
        .unwrap_or(rest.len());
    rest[..end]
        .parse::<f64>()
        .unwrap_or_else(|e| panic!("failed parsing f64 for {key}: {e}"))
}

fn fmt_enc(m: &panel3::EncodingMetrics) -> String {
    format!(
        "{{\"mean_r_unif\": {:.6}, \"mean_err_over_gh\": {:.6}, \"frac_above_gh\": {:.6}, \"auc\": {:.6}, \"mi_bc_bits\": {:.6}}}",
        m.mean_r_unif, m.mean_err_over_gh, m.frac_above_gh, m.auc, m.mi_bc_bits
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
            other => panic!("unknown arg: {other}"),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty(), "pass --seeds <SEEDS.json>");
    assert!(!out_path.is_empty(), "pass --out <results.json>");

    let t_start = Instant::now();
    let seeds_txt = fs::read_to_string(&seeds_path).expect("read SEEDS.json");

    // Extract seeds and parameters cleanly from SEEDS.json.
    let s_p1_primes = parse_json_u64(&seeds_txt, "panel1_lwe_primes");
    let s_p1_inst = parse_json_u64(&seeds_txt, "panel1_lwe_instances");
    let s_p1_phase = parse_json_u64(&seeds_txt, "panel1_lwe_phase_sweep");

    let s_p2_curves = parse_json_u64(&seeds_txt, "panel2_ecdsa_curves");
    let s_p2_biased = parse_json_u64(&seeds_txt, "panel2_ecdsa_biased");
    let s_p2_unb = parse_json_u64(&seeds_txt, "panel2_ecdsa_unbiased");
    let s_p2_rho = parse_json_u64(&seeds_txt, "panel2_rho_reference");

    let s_p3_j0 = parse_json_u64(&seeds_txt, "panel3_cold_curves_j0");
    let s_p3_j1728 = parse_json_u64(&seeds_txt, "panel3_cold_curves_j1728");
    let s_p3_gen = parse_json_u64(&seeds_txt, "panel3_cold_curves_generic");
    let s_p3a = parse_json_u64(&seeds_txt, "panel3a_residual_targets");
    let s_p3b = parse_json_u64(&seeds_txt, "panel3b_cold_lattice_targets");

    let s_p4_rho = parse_json_u64(&seeds_txt, "panel4_cold_rho_targets");
    let s_p4_unb = parse_json_u64(&seeds_txt, "panel4_cold_unbiased_hnp");

    let p1_section = &seeds_txt[seeds_txt.find("\"panel1_params\"").expect("panel1_params")..];
    let p2_section = &seeds_txt[seeds_txt.find("\"panel2_params\"").expect("panel2_params")..];
    let p3_section = &seeds_txt[seeds_txt.find("\"panel3_params\"").expect("panel3_params")..];
    let p4_section = &seeds_txt[seeds_txt.find("\"panel4_params\"").expect("panel4_params")..];

    let p1_bits = parse_json_u32_vec(p1_section, "bit_schedule");
    let p1_n = parse_json_u64(p1_section, "n") as usize;
    let p1_m = parse_json_u64(p1_section, "m") as usize;
    let p1_exp = parse_json_f64(p1_section, "low_noise_exp");
    let p1_ratios = parse_json_f64_vec(p1_section, "phase_b_ratios");

    let p2_bits = parse_json_u32_vec(p2_section, "bit_schedule");
    let p2_m = parse_json_u64(p2_section, "m_sigs") as usize;
    let p2_exp = parse_json_f64(p2_section, "bias_exp");
    let p2_div = parse_json_u64(p2_section, "min_zero_msb_divisor");
    let p2_rho_n = parse_json_u64(p2_section, "rho_targets_per_curve") as usize;

    let p3_bits_j0 = parse_json_u32_vec(p3_section, "bit_schedule_j0");
    let p3_bits_j1728 = parse_json_u32_vec(p3_section, "bit_schedule_j1728");
    let p3_bits_gen = parse_json_u32_vec(p3_section, "bit_schedule_generic");
    let p3_m = parse_json_u64(p3_section, "m_coords") as usize;
    let p3a_targets = parse_json_u64(p3_section, "targets_per_curve_3a") as usize;
    let p3b_trials = parse_json_u64(p3_section, "trials_per_curve_3b") as usize;
    let p3_mi_bins = parse_json_u64(p3_section, "mi_bins") as usize;

    let p4_rho_n = parse_json_u64(p4_section, "cold_rho_targets_per_curve") as usize;
    let p4_unb_n = parse_json_u64(p4_section, "cold_unbiased_hnp_trials_per_curve") as usize;

    let p1 = panel1::run_panel1(
        s_p1_primes,
        s_p1_inst,
        s_p1_phase,
        &p1_bits,
        p1_n,
        p1_m,
        p1_exp,
        &p1_ratios,
    );

    let p2 = panel2::run_panel2(
        s_p2_curves,
        s_p2_biased,
        s_p2_unb,
        s_p2_rho,
        &p2_bits,
        p2_m,
        p2_exp,
        p2_div,
        p2_rho_n,
    );

    let p3 = panel3::run_panel3(
        s_p3_j0,
        s_p3_j1728,
        s_p3_gen,
        s_p3a,
        s_p3b,
        &p3_bits_j0,
        &p3_bits_j1728,
        &p3_bits_gen,
        p3_m,
        p3a_targets,
        p3b_trials,
        p3_mi_bins,
    );

    let p4 = panel4::run_panel4(
        s_p4_rho,
        s_p4_unb,
        &p3.curves,
        p4_rho_n,
        p4_unb_n,
        p2_m,
        &p1,
        &p2,
        &p3,
    );

    let total_wall_s = t_start.elapsed().as_secs_f64();

    // Serialize clean JSON output with zero external deps.
    let mut out = String::with_capacity(64 * 1024);
    writeln!(out, "{{").unwrap();
    writeln!(
        out,
        "  \"study_id\": \"PRIME-LWE-BKZ-KANNAN-EMBEDDING-HNP-VS-COLD-EC-20261225\","
    )
    .unwrap();
    writeln!(out, "  \"experiment_id\": \"EXP-PLWE-001\",").unwrap();
    writeln!(out, "  \"total_wall_s\": {:.6},", total_wall_s).unwrap();

    // Panel 1 Summary & Rows
    writeln!(out, "  \"panel1_summary\": {{").unwrap();
    writeln!(out, "    \"total_primes\": {},", p1.total_primes).unwrap();
    writeln!(out, "    \"low_noise_verified\": {},", p1.low_noise_verified).unwrap();
    writeln!(
        out,
        "    \"low_noise_kannan_verified\": {},",
        p1.low_noise_kannan_verified
    )
    .unwrap();
    writeln!(
        out,
        "    \"low_noise_babai_verified\": {},",
        p1.low_noise_babai_verified
    )
    .unwrap();
    writeln!(out, "    \"ols_ops_slope\": {:.6},", p1.ols_ops_slope).unwrap();
    writeln!(out, "    \"ols_ops_se\": {:.6},", p1.ols_ops_se).unwrap();
    writeln!(out, "    \"mean_err_over_gh\": {:.6},", p1.mean_err_over_gh).unwrap();
    writeln!(out, "    \"mean_gh_over_err\": {:.6},", p1.mean_gh_over_err).unwrap();
    writeln!(out, "    \"mean_usvp_gap\": {:.6},", p1.mean_usvp_gap).unwrap();
    writeln!(out, "    \"phase_total_trials\": {},", p1.phase_total_trials).unwrap();
    writeln!(out, "    \"phase_low_rate\": {:.6},", p1.phase_low_rate).unwrap();
    writeln!(out, "    \"phase_high_rate\": {:.6},", p1.phase_high_rate).unwrap();
    writeln!(out, "    \"mem_bytes\": {}", p1.mem_bytes).unwrap();
    writeln!(out, "  }},").unwrap();

    writeln!(out, "  \"panel1_low_noise_rows\": [").unwrap();
    for (idx, r) in p1.low_noise_rows.iter().enumerate() {
        let comma = if idx + 1 < p1.low_noise_rows.len() { "," } else { "" };
        writeln!(
            out,
            "    {{\"prime_idx\": {}, \"bits\": {}, \"q\": {}, \"bound_b\": {}, \"err_norm\": {:.4}, \"gh_qary\": {:.4}, \"err_over_gh\": {:.6}, \"gh_over_err\": {:.4}, \"usvp_gap\": {:.4}, \"recovered_exact\": {}, \"recovered_by_kannan\": {}, \"recovered_by_babai\": {}, \"kannan_swaps\": {}, \"total_lll_ops\": {}, \"wall_us\": {:.3}}}{}",
            r.prime_idx, r.bits, r.q, r.bound_b, r.err_norm, r.gh_qary, r.err_over_gh, r.gh_over_err,
            r.usvp_gap, r.recovered_exact, r.recovered_by_kannan, r.recovered_by_babai,
            r.kannan_swaps, r.total_lll_ops, r.wall_us, comma
        )
        .unwrap();
    }
    writeln!(out, "  ],").unwrap();

    writeln!(out, "  \"panel1_phase_cells\": [").unwrap();
    for (idx, c) in p1.phase_cells.iter().enumerate() {
        let comma = if idx + 1 < p1.phase_cells.len() { "," } else { "" };
        writeln!(
            out,
            "    {{\"b_ratio\": {:.3}, \"trials\": {}, \"recovered_exact\": {}, \"recovered_kannan\": {}, \"recovered_babai\": {}, \"recovery_rate\": {:.6}, \"mean_err_over_gh\": {:.6}, \"mean_usvp_gap\": {:.4}}}{}",
            c.b_ratio, c.trials, c.recovered_exact, c.recovered_kannan, c.recovered_babai,
            c.recovery_rate, c.mean_err_over_gh, c.mean_usvp_gap, comma
        )
        .unwrap();
    }
    writeln!(out, "  ],").unwrap();

    // Panel 2 Summary & Rows
    writeln!(out, "  \"panel2_summary\": {{").unwrap();
    writeln!(out, "    \"total_curves\": {},", p2.total_curves).unwrap();
    writeln!(out, "    \"total_biased_sigs\": {},", p2.total_biased_sigs).unwrap();
    writeln!(
        out,
        "    \"total_biased_sigs_verified\": {},",
        p2.total_biased_sigs_verified
    )
    .unwrap();
    writeln!(out, "    \"biased_recovered\": {},", p2.biased_recovered).unwrap();
    writeln!(
        out,
        "    \"biased_kannan_recovered\": {},",
        p2.biased_kannan_recovered
    )
    .unwrap();
    writeln!(
        out,
        "    \"biased_babai_recovered\": {},",
        p2.biased_babai_recovered
    )
    .unwrap();
    writeln!(out, "    \"unbiased_recovered\": {},", p2.unbiased_recovered).unwrap();
    writeln!(out, "    \"rho_total_trials\": {},", p2.rho_total_trials).unwrap();
    writeln!(out, "    \"rho_total_verified\": {},", p2.rho_total_verified).unwrap();
    writeln!(
        out,
        "    \"biased_ops_ols_slope\": {:.6},",
        p2.biased_ops_ols_slope
    )
    .unwrap();
    writeln!(out, "    \"biased_ops_ols_se\": {:.6},", p2.biased_ops_ols_se).unwrap();
    writeln!(out, "    \"rho_ops_ols_slope\": {:.6},", p2.rho_ops_ols_slope).unwrap();
    writeln!(out, "    \"rho_ops_ols_se\": {:.6},", p2.rho_ops_ols_se).unwrap();
    writeln!(out, "    \"speedup_22b_ops\": {:.4},", p2.speedup_22b_ops).unwrap();
    writeln!(out, "    \"speedup_22b_ec_ops\": {:.4},", p2.speedup_22b_ec_ops).unwrap();
    writeln!(
        out,
        "    \"mean_biased_gh_over_target\": {:.4},",
        p2.mean_biased_gh_over_target
    )
    .unwrap();
    writeln!(
        out,
        "    \"mean_biased_usvp_gap\": {:.4},",
        p2.mean_biased_usvp_gap
    )
    .unwrap();
    writeln!(
        out,
        "    \"mean_unbiased_gh_over_target\": {:.4},",
        p2.mean_unbiased_gh_over_target
    )
    .unwrap();
    writeln!(
        out,
        "    \"mean_unbiased_v1_over_gh\": {:.4},",
        p2.mean_unbiased_v1_over_gh
    )
    .unwrap();
    writeln!(
        out,
        "    \"mean_unbiased_usvp_gap\": {:.4},",
        p2.mean_unbiased_usvp_gap
    )
    .unwrap();
    writeln!(out, "    \"mem_bytes\": {}", p2.mem_bytes).unwrap();
    writeln!(out, "  }},").unwrap();

    writeln!(out, "  \"panel2_rows\": [").unwrap();
    for (idx, r) in p2.rows.iter().enumerate() {
        let comma = if idx + 1 < p2.rows.len() { "," } else { "" };
        writeln!(
            out,
            "    {{\"curve_idx\": {}, \"bits\": {}, \"p\": {}, \"order\": {}, \"nonce_bound\": {}, \"zero_msb_bits\": {:.3}, \"biased_sigs_verified\": {}, \"biased_recovered\": {}, \"biased_kannan\": {}, \"biased_babai\": {}, \"biased_kannan_swaps\": {}, \"biased_ec_ops\": {}, \"biased_total_ops\": {}, \"biased_wall_us\": {:.3}, \"biased_gh_over_target\": {:.4}, \"biased_usvp_gap\": {:.4}, \"unbiased_sigs_verified\": {}, \"unbiased_recovered\": {}, \"unbiased_v1_over_gh\": {:.4}, \"unbiased_usvp_gap\": {:.4}, \"rho_verified\": {}, \"rho_mean_ec_ops\": {:.2}, \"rho_mean_wall_us\": {:.3}}}{}",
            r.curve_idx, r.bits, r.p, r.order, r.nonce_bound, r.zero_msb_bits,
            r.biased_sigs_verified, r.biased_recovered, r.biased_kannan, r.biased_babai,
            r.biased_kannan_swaps, r.biased_ec_ops, r.biased_total_ops, r.biased_wall_us,
            r.biased_gh_over_target, r.biased_usvp_gap, r.unbiased_sigs_verified,
            r.unbiased_recovered, r.unbiased_v1_over_gh, r.unbiased_usvp_gap,
            r.rho_verified, r.rho_mean_ec_ops, r.rho_mean_wall_us, comma
        )
        .unwrap();
    }
    writeln!(out, "  ],").unwrap();

    // Panel 3 Summary & Rows
    writeln!(out, "  \"panel3_summary\": {{").unwrap();
    writeln!(out, "    \"total_curves\": {},", p3.total_curves).unwrap();
    writeln!(out, "    \"total_targets_3a\": {},", p3.total_targets_3a).unwrap();
    writeln!(out, "    \"enc1_overall\": {},", fmt_enc(&p3.enc1_overall)).unwrap();
    writeln!(out, "    \"enc2_overall\": {},", fmt_enc(&p3.enc2_overall)).unwrap();
    writeln!(out, "    \"enc3_overall\": {},", fmt_enc(&p3.enc3_overall)).unwrap();
    writeln!(out, "    \"enc1_above_gh_count\": {},", p3.enc1_above_gh_count).unwrap();
    writeln!(out, "    \"enc2_above_gh_count\": {},", p3.enc2_above_gh_count).unwrap();
    writeln!(out, "    \"enc3_above_gh_count\": {},", p3.enc3_above_gh_count).unwrap();
    writeln!(out, "    \"total_trials_3b\": {},", p3.total_trials_3b).unwrap();
    writeln!(out, "    \"total_solved_3b\": {},", p3.total_solved_3b).unwrap();
    writeln!(out, "    \"curves_solved_3b\": {},", p3.curves_solved_3b).unwrap();
    writeln!(out, "    \"mean_v1_over_gh_3b\": {:.6},", p3.mean_v1_over_gh_3b).unwrap();
    writeln!(out, "    \"mean_usvp_gap_3b\": {:.6},", p3.mean_usvp_gap_3b).unwrap();
    writeln!(
        out,
        "    \"mean_gh_over_err_cold\": {:.6},",
        p3.mean_gh_over_err_cold
    )
    .unwrap();
    writeln!(out, "    \"mem_bytes\": {}", p3.mem_bytes).unwrap();
    writeln!(out, "  }},").unwrap();

    writeln!(out, "  \"panel3_rows\": [").unwrap();
    for (idx, r) in p3.rows.iter().enumerate() {
        let comma = if idx + 1 < p3.rows.len() { "," } else { "" };
        writeln!(
            out,
            "    {{\"curve_idx\": {}, \"bits\": {}, \"family\": \"{}\", \"p\": {}, \"order\": {}, \"targets_3a\": {}, \"enc1\": {}, \"enc2\": {}, \"enc3\": {}, \"trials_3b\": {}, \"solved_3b\": {}, \"mean_v1_over_gh_3b\": {:.4}, \"mean_usvp_gap_3b\": {:.4}, \"mean_lll_swaps_3b\": {:.2}, \"mean_wall_us_3b\": {:.3}}}{}",
            r.curve_idx, r.bits, r.family, r.p, r.order, r.targets_3a,
            fmt_enc(&r.enc1_linear_x), fmt_enc(&r.enc2_mult_lwe), fmt_enc(&r.enc3_add_defect),
            r.trials_3b, r.solved_3b, r.mean_v1_over_gh_3b, r.mean_usvp_gap_3b,
            r.mean_lll_swaps_3b, r.mean_wall_us_3b, comma
        )
        .unwrap();
    }
    writeln!(out, "  ],").unwrap();

    // Panel 3C Gap Collapse Calibration
    writeln!(out, "  \"panel3c_gap_calibration\": [").unwrap();
    writeln!(
        out,
        "    {{\"regime\": \"lwe_low_noise\", \"gh_over_err\": {:.4}, \"usvp_gap\": {:.4}, \"recovery_rate\": {:.4}}},",
        p1.mean_gh_over_err, p1.mean_usvp_gap, (p1.low_noise_verified as f64) / (p1.total_primes as f64)
    )
    .unwrap();
    writeln!(
        out,
        "    {{\"regime\": \"ecdsa_biased_hnp\", \"gh_over_err\": {:.4}, \"usvp_gap\": {:.4}, \"recovery_rate\": {:.4}}},",
        p2.mean_biased_gh_over_target, p2.mean_biased_usvp_gap, (p2.biased_recovered as f64) / (p2.total_curves as f64)
    )
    .unwrap();
    writeln!(
        out,
        "    {{\"regime\": \"ecdsa_unbiased_hnp\", \"gh_over_err\": {:.4}, \"usvp_gap\": {:.4}, \"recovery_rate\": {:.4}}},",
        p2.mean_unbiased_gh_over_target, p2.mean_unbiased_usvp_gap, (p2.unbiased_recovered as f64) / (p2.total_curves as f64)
    )
    .unwrap();
    writeln!(
        out,
        "    {{\"regime\": \"cold_ec_coord_lattice\", \"gh_over_err\": {:.4}, \"usvp_gap\": {:.4}, \"recovery_rate\": {:.4}}}",
        p3.mean_gh_over_err_cold, p3.mean_usvp_gap_3b, (p3.total_solved_3b as f64) / (p3.total_trials_3b as f64)
    )
    .unwrap();
    writeln!(out, "  ],").unwrap();

    // Panel 4 Summary & Arms
    writeln!(out, "  \"panel4_summary\": {{").unwrap();
    writeln!(
        out,
        "    \"cold_rho_total_trials\": {},",
        p4.cold_rho_total_trials
    )
    .unwrap();
    writeln!(
        out,
        "    \"cold_rho_total_verified\": {},",
        p4.cold_rho_total_verified
    )
    .unwrap();
    writeln!(
        out,
        "    \"cold_rho_ols_slope\": {:.6},",
        p4.cold_rho_ols_slope
    )
    .unwrap();
    writeln!(out, "    \"cold_rho_ols_se\": {:.6},", p4.cold_rho_ols_se).unwrap();
    writeln!(out, "    \"cold_rho_mean_s\": {:.6},", p4.cold_rho_mean_s).unwrap();
    writeln!(
        out,
        "    \"cold_rho_total_restarts\": {},",
        p4.cold_rho_total_restarts
    )
    .unwrap();
    writeln!(
        out,
        "    \"cold_unbiased_hnp_trials\": {},",
        p4.cold_unbiased_hnp_trials
    )
    .unwrap();
    writeln!(
        out,
        "    \"cold_unbiased_hnp_solved\": {},",
        p4.cold_unbiased_hnp_solved
    )
    .unwrap();
    writeln!(
        out,
        "    \"cold_unbiased_hnp_curves_solved\": {}",
        p4.cold_unbiased_hnp_curves_solved
    )
    .unwrap();
    writeln!(out, "  }},").unwrap();

    writeln!(out, "  \"panel4_cold_rho_by_bits\": [").unwrap();
    for (idx, b) in p4.cold_rho_by_bits.iter().enumerate() {
        let comma = if idx + 1 < p4.cold_rho_by_bits.len() { "," } else { "" };
        writeln!(
            out,
            "    {{\"bits\": {}, \"curves\": {}, \"trials\": {}, \"verified\": {}, \"mean_ec_ops\": {:.2}, \"mean_s_rho\": {:.4}, \"mean_wall_us\": {:.3}, \"total_restarts\": {}}}{}",
            b.bits, b.curves, b.trials, b.verified, b.mean_ec_ops, b.mean_s_rho, b.mean_wall_us, b.total_restarts, comma
        )
        .unwrap();
    }
    writeln!(out, "  ],").unwrap();

    writeln!(out, "  \"panel4_arms\": [").unwrap();
    for (idx, a) in p4.arms.iter().enumerate() {
        let comma = if idx + 1 < p4.arms.len() { "," } else { "" };
        writeln!(
            out,
            "    {{\"name\": \"{}\", \"regime\": \"{}\", \"trials\": {}, \"verified\": {}, \"curves_solved\": {}, \"curves_total\": {}, \"ols_slope\": {:.6}, \"ols_se\": {:.6}, \"mean_ops\": {:.2}, \"mean_wall_us\": {:.3}, \"mem_bytes\": {}}}{}",
            a.name, a.regime, a.trials, a.verified, a.curves_solved, a.curves_total,
            a.ols_slope, a.ols_se, a.mean_ops, a.mean_wall_us, a.mem_bytes, comma
        )
        .unwrap();
    }
    writeln!(out, "  ]").unwrap();
    writeln!(out, "}}").unwrap();

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create output dir");
    }
    fs::write(&out_path, out).expect("write results.json");
    eprintln!(
        "Wave 93C done in {:.3}s | P1 LWE {}/{} (OLS {:.4}) | P2 Biased HNP {}/{} (22b {:.1}x rho, unb {}/{}) | P3 Cold 3A enc1 R_unif={:.4} (>GH {}/{}) 3B {}/{} | P4 Cold Rho {}/{} (OLS {:.4})",
        total_wall_s,
        p1.low_noise_verified, p1.total_primes, p1.ols_ops_slope,
        p2.biased_recovered, p2.total_curves, p2.speedup_22b_ops, p2.unbiased_recovered, p2.total_curves,
        p3.enc1_overall.mean_r_unif, p3.enc1_above_gh_count, p3.total_targets_3a,
        p3.total_solved_3b, p3.total_trials_3b,
        p4.cold_rho_total_verified, p4.cold_rho_total_trials, p4.cold_rho_ols_slope,
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_bsgs_matches_legendre_order() {
        let mut rng = prng::SplitMix64::new(42);
        for fam in ["generic", "j0", "j1728"] {
            let c = ec::generate_curve(&mut rng, 12, fam);
            let exact = ec::exact_curve_order_legendre(c.p, c.a, c.b);
            assert_eq!(c.full_order, exact, "BSGS order mismatch for family {fam}");
            assert_eq!(c.scalar_mul(c.order, c.g), ec::Point::Inf);
            assert!(c.is_on_curve(c.g));
        }
    }

    #[test]
    fn test_lwe_kannan_and_babai_exact_recovery() {
        let out = panel1::run_panel1(1001, 1002, 1003, &[14, 16, 18], 4, 8, 0.20, &[0.10, 2.20]);
        assert_eq!(out.low_noise_verified, 3);
        assert_eq!(out.low_noise_kannan_verified, 3);
        assert!(out.phase_low_rate >= 0.99);
        assert!(out.phase_high_rate <= 0.34);
    }

    #[test]
    fn test_ecdsa_sign_verify_and_biased_hnp_recovery() {
        let out = panel2::run_panel2(2001, 2002, 2003, 2004, &[14, 16, 18], 6, 0.60, 16, 1);
        assert_eq!(out.total_biased_sigs_verified, out.total_biased_sigs);
        assert_eq!(out.biased_recovered, 3);
        assert_eq!(out.unbiased_recovered, 0);
        assert_eq!(out.rho_total_verified, 3);
    }

    #[test]
    fn test_lll_lovasz_and_babai_nearest_plane() {
        let mut basis = vec![
            vec![1i128, 0, 101],
            vec![0, 1, 203],
            vec![0, 0, 997],
        ];
        let stats = lll::lll_reduce(&mut basis);
        assert!(stats.b_norm[0] > 0.0);
        for k in 1..basis.len() {
            assert!(stats.b_norm[k] >= 0.5 * stats.b_norm[k - 1]);
        }
        // Perturb a lattice point by (1, -1, 0) and verify Babai recovers the exact perturbation.
        let target = vec![basis[0][0] + 1, basis[0][1] - 1, basis[0][2]];
        let (_v, resid) = lll::babai_nearest_plane(&basis, &stats, &target);
        assert_eq!(resid, vec![1, -1, 0]);
    }

    #[test]
    fn test_pollard_rho_and_statistics() {
        let mut rng = prng::SplitMix64::new(777);
        let c = ec::generate_curve(&mut rng, 14, "generic");
        let k = 1234u64 % (c.order - 2) + 1;
        let q = c.scalar_mul(k, c.g);
        let res = ec::pollard_rho_w16(&c, q, 9999);
        assert!(res.verified);
        assert_eq!(res.recovered, Some(k));

        let (slope, intercept, _) = prng::ols_slope(&[1.0, 2.0, 3.0, 4.0], &[3.0, 5.0, 7.0, 9.0]);
        assert!((slope - 2.0).abs() < 1e-12);
        assert!((intercept - 1.0).abs() < 1e-12);

        let auc = prng::compute_auc(&[(0.1, false), (0.2, false), (0.8, true), (0.9, true)]);
        assert!((auc - 1.0).abs() < 1e-12);
    }
}
