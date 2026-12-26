#![forbid(unsafe_code)]

use prime_nfs_ec_wall::*;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

// Minimal zero-dependency JSON parser for SEEDS.json fields
fn extract_u64(text: &str, key: &str) -> u64 {
    let pat = format!("\"{key}\"");
    let pos = text
        .find(&pat)
        .unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &text[pos + pat.len()..];
    let colon = rest.find(':').unwrap();
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end].parse::<u64>().unwrap()
}

fn extract_u64_array(text: &str, key: &str, after_key: Option<&str>) -> Vec<u64> {
    let base = if let Some(ak) = after_key {
        let p = text
            .find(&format!("\"{ak}\""))
            .unwrap_or_else(|| panic!("missing section {ak}"));
        &text[p..]
    } else {
        text
    };
    let pat = format!("\"{key}\"");
    let pos = base
        .find(&pat)
        .unwrap_or_else(|| panic!("missing array key {key}"));
    let rest = &base[pos + pat.len()..];
    let lb = rest.find('[').unwrap();
    let rb = rest[lb..].find(']').unwrap();
    let inner = &rest[lb + 1..lb + rb];
    inner
        .split(',')
        .filter_map(|s| {
            let t = s.trim();
            if t.is_empty() {
                None
            } else {
                Some(t.parse::<u64>().unwrap())
            }
        })
        .collect()
}

fn fmt_ols(o: &OlsFit) -> String {
    format!(
        "{{\"slope\": {:.6}, \"intercept\": {:.6}, \"ci95_low\": {:.6}, \"ci95_high\": {:.6}, \"r2\": {:.6}}}",
        o.slope, o.intercept, o.ci95_low, o.ci95_high, o.r2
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
    assert!(!seeds_path.is_empty(), "--seeds required");
    assert!(!out_path.is_empty(), "--out required");

    let t_total = Instant::now();
    let seeds_txt = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");

    // Parse streams & panel parameters from SEEDS.json
    let s_p1_primes = extract_u64(&seeds_txt, "panel1_fp_primes");
    let s_p1_targets = extract_u64(&seeds_txt, "panel1_fp_targets");
    let s_p1_schir = extract_u64(&seeds_txt, "panel1_schirokauer");
    let s_p1_rho = extract_u64(&seeds_txt, "panel1_fp_rho");
    let s_p2_primes = extract_u64(&seeds_txt, "panel2_norm_primes");
    let s_p2_samples = extract_u64(&seeds_txt, "panel2_norm_samples");
    let s_p2_strides = extract_u64(&seeds_txt, "panel2_stride_checks");
    let s_p3_curves = extract_u64(&seeds_txt, "panel3_cold_curves");
    let s_p3_hom = extract_u64(&seeds_txt, "panel3_hom_targets");
    let s_p3_stride = extract_u64(&seeds_txt, "panel3_stride_targets");
    let s_p3_frob = extract_u64(&seeds_txt, "panel3_frob_targets");
    let s_p4_targets = extract_u64(&seeds_txt, "panel4_ec_rho_targets");
    let s_p4_walks = extract_u64(&seeds_txt, "panel4_ec_rho_walks");

    let p1_bits: Vec<u32> = extract_u64_array(&seeds_txt, "panel1_prime_bits", None)
        .into_iter()
        .map(|v| v as u32)
        .collect();
    let p1_schir_pairs = extract_u64(&seeds_txt, "schirokauer_pairs_per_prime") as usize;
    let p1_max_cof = extract_u64(&seeds_txt, "max_subgroup_cofactor");

    let p2_bits: Vec<u32> = extract_u64_array(&seeds_txt, "panel2_prime_bits", None)
        .into_iter()
        .map(|v| v as u32)
        .collect();
    let p2_norm_samples = extract_u64(&seeds_txt, "norm_samples_per_prime_deg") as usize;
    let p2_stride_primes = extract_u64_array(&seeds_txt, "stride_primes", Some("panel2_params"));
    let p2_stride_checks = extract_u64(&seeds_txt, "stride_checks_per_prime_deg_q") as usize;

    let p3_bits: Vec<u32> = extract_u64_array(&seeds_txt, "panel3_curve_bits", None)
        .into_iter()
        .map(|v| v as u32)
        .collect();
    let p3_hom_pairs = extract_u64(&seeds_txt, "hom_pairs_per_curve") as usize;
    let p3_smooth_pairs = extract_u64(&seeds_txt, "smooth_pairs_per_curve") as usize;
    let p3_stride_primes = extract_u64_array(&seeds_txt, "stride_primes", Some("panel3_params"));
    let p3_stride_starts = extract_u64(&seeds_txt, "stride_starts_per_curve_q") as usize;
    let p3_stride_steps = extract_u64(&seeds_txt, "stride_steps_per_start") as usize;
    let p3_frob_triples = extract_u64(&seeds_txt, "frob_triples_per_curve") as usize;

    let p4_rho_targets = extract_u64(&seeds_txt, "ec_rho_targets_per_curve") as usize;
    let p4_probe_budget = extract_u64(&seeds_txt, "probe_relation_budget") as usize;

    // ---- Run Panel 1 ----
    let t1 = Instant::now();
    let p1_rows = run_panel1(
        &p1_bits,
        p1_schir_pairs,
        p1_max_cof,
        s_p1_primes,
        s_p1_targets,
        s_p1_schir,
        s_p1_rho,
    );
    let p1_wall_ms = t1.elapsed().as_secs_f64() * 1000.0;

    let p1_xs: Vec<f64> = p1_rows.iter().map(|r| (r.q as f64).log2()).collect();
    let p1_nfs_ys: Vec<f64> = p1_rows.iter().map(|r| (r.nfs_total_ops as f64).log2()).collect();
    let p1_rho_ys: Vec<f64> = p1_rows.iter().map(|r| (r.rho_ops as f64).log2()).collect();
    let p1_nfs_ols = ols_log2(&p1_xs, &p1_nfs_ys);
    let p1_rho_ols = ols_log2(&p1_xs, &p1_rho_ys);

    let p1_nfs_verified = p1_rows.iter().filter(|r| r.nfs_verified).count();
    let p1_rho_verified = p1_rows.iter().filter(|r| r.rho_verified).count();
    let p1_schir_total: usize = p1_rows.iter().map(|r| r.schirokauer_pairs).sum();
    let p1_schir_add_ok: usize = p1_rows.iter().map(|r| r.schirokauer_additive_ok).sum();
    let p1_schir_nt_ok: usize = p1_rows.iter().map(|r| r.schirokauer_norm_trace_ok).sum();

    // ---- Run Panel 2 ----
    let t2 = Instant::now();
    let p2_rows = run_panel2(
        &p2_bits,
        p2_norm_samples,
        &p2_stride_primes,
        p2_stride_checks,
        s_p2_primes,
        s_p2_samples,
        s_p2_strides,
    );
    let p2_wall_ms = t2.elapsed().as_secs_f64() * 1000.0;

    let n2 = p2_rows.len() as f64;
    let p2_d2_rat_mean = p2_rows.iter().map(|r| r.d2_rat_ratio).sum::<f64>() / n2;
    let p2_d2_alg_mean = p2_rows.iter().map(|r| r.d2_alg_ratio).sum::<f64>() / n2;
    let p2_d3_rat_mean = p2_rows.iter().map(|r| r.d3_rat_ratio).sum::<f64>() / n2;
    let p2_d3_alg_mean = p2_rows.iter().map(|r| r.d3_alg_ratio).sum::<f64>() / n2;
    let p2_d2_alg_max = p2_rows
        .iter()
        .map(|r| r.d2_alg_ratio)
        .fold(0.0f64, f64::max);
    let p2_d3_alg_max = p2_rows
        .iter()
        .map(|r| r.d3_alg_ratio)
        .fold(0.0f64, f64::max);
    let p2_stride_total: usize = p2_rows.iter().map(|r| r.stride_checks).sum();
    let p2_stride_ok: usize = p2_rows.iter().map(|r| r.stride_exact_ok).sum();
    let p2_root_total: usize = p2_rows.iter().map(|r| r.ideal_root_checks).sum();
    let p2_root_ok: usize = p2_rows.iter().map(|r| r.ideal_root_ok).sum();

    // ---- Run Panel 3 ----
    let t3 = Instant::now();
    let curves = generate_cold_curves(&p3_bits, s_p3_curves);
    let p3_rows = run_panel3(
        &curves,
        p3_hom_pairs,
        p3_smooth_pairs,
        &p3_stride_primes,
        p3_stride_starts,
        p3_stride_steps,
        p3_frob_triples,
        s_p3_hom,
        s_p3_stride,
        s_p3_frob,
    );
    let p3_wall_ms = t3.elapsed().as_secs_f64() * 1000.0;

    let p3_hom_total: usize = p3_rows.iter().map(|r| r.hom_pairs).sum();
    let p3_mult_fails: usize = p3_rows.iter().map(|r| r.mult_hom_fails).sum();
    let p3_add_fails: usize = p3_rows.iter().map(|r| r.add_hom_fails).sum();
    let p3_smooth_total: usize = p3_rows.iter().map(|r| r.nfs_smooth_pairs).sum();
    let p3_x_lifted: usize = p3_rows.iter().map(|r| r.nfs_x_lifted_to_ec).sum();
    let p3_all_fac_lifted: usize = p3_rows.iter().map(|r| r.nfs_all_factors_lifted).sum();
    let p3_valid_ec_fac: usize = p3_rows.iter().map(|r| r.nfs_valid_ec_factorizations).sum();

    let p3_stride_total: usize = p3_rows.iter().map(|r| r.stride_checks).sum();
    let p3_stride_hits: usize = p3_rows.iter().map(|r| r.stride_hits).sum();
    let p3_stride_exp: f64 = p3_rows.iter().map(|r| r.stride_expected_null).sum();
    let p3_stride_var: f64 = p3_rows.iter().map(|r| r.stride_var_null).sum();
    let p3_stride_sd = p3_stride_var.sqrt();
    let p3_stride_z_null = ((p3_stride_hits as f64) - p3_stride_exp) / p3_stride_sd;
    let p3_stride_z_vs_nfs = ((p3_stride_total as f64) - (p3_stride_hits as f64)) / p3_stride_sd;

    let p3_frob_total: usize = p3_rows.iter().map(|r| r.frob_triples).sum();
    let p3_frob_pi_ok: usize = p3_rows.iter().map(|r| r.frob_pi_fixed_ok).sum();
    let p3_frob_col_ok: usize = p3_rows.iter().map(|r| r.frob_collapse_ok).sum();
    let p3_frob_mean_ratio =
        p3_rows.iter().map(|r| r.frob_mean_norm_ratio).sum::<f64>() / (p3_rows.len() as f64);
    let p3_frob_min_ratio = p3_rows
        .iter()
        .map(|r| r.frob_min_norm_ratio)
        .fold(f64::INFINITY, f64::min);

    // ---- Run Panel 4 ----
    let t4 = Instant::now();
    let p4_rows = run_panel4(
        &curves,
        p4_rho_targets,
        p4_probe_budget,
        s_p4_targets,
        s_p4_walks,
    );
    let p4_wall_ms = t4.elapsed().as_secs_f64() * 1000.0;

    let p4_rho_xs: Vec<f64> = p4_rows.iter().map(|r| (r.order as f64).log2()).collect();
    let p4_rho_ys: Vec<f64> = p4_rows.iter().map(|r| r.rho_mean_ops.log2()).collect();
    let p4_rho_ols = ols_log2(&p4_rho_xs, &p4_rho_ys);

    let p4_rho_total: usize = p4_rows.iter().map(|r| r.rho_targets).sum();
    let p4_rho_verified: usize = p4_rows.iter().map(|r| r.rho_verified).sum();
    let p4_rho_max_ram: usize = p4_rows.iter().map(|r| r.rho_peak_bytes).max().unwrap_or(0);
    let p4_nfs_probe_solves = p4_rows.iter().filter(|r| r.nfs_probe_solved).count();
    let p4_frob_probe_solves = p4_rows.iter().filter(|r| r.frob_probe_solved).count();
    let p4_nfs_probe_valid_rels: usize = p4_rows.iter().map(|r| r.nfs_probe_valid_ec_rels).sum();
    let p4_frob_probe_indep: usize = p4_rows
        .iter()
        .map(|r| r.frob_probe_independent_2d_rels)
        .sum();

    let total_wall_s = t_total.elapsed().as_secs_f64();

    // ---- Emit JSON ----
    let mut j = String::with_capacity(65536);
    j.push_str("{\n");
    j.push_str(
        "  \"study_id\": \"PRIME-NUMBER-FIELD-SIEVE-ALGEBRAIC-NORM-SMOOTHNESS-VS-EC-20261225\",\n",
    );
    j.push_str("  \"spec_id\": \"EXP-PNFS-001\",\n");
    j.push_str(&format!("  \"total_wall_s\": {total_wall_s:.6},\n"));

    // Panel 1 Summary
    j.push_str("  \"panel1_summary\": {\n");
    j.push_str(&format!("    \"total_primes\": {},\n", p1_rows.len()));
    j.push_str(&format!("    \"nfs_verified\": {p1_nfs_verified},\n"));
    j.push_str(&format!("    \"rho_verified\": {p1_rho_verified},\n"));
    j.push_str(&format!("    \"schirokauer_pairs_total\": {p1_schir_total},\n"));
    j.push_str(&format!(
        "    \"schirokauer_additive_ok\": {p1_schir_add_ok},\n"
    ));
    j.push_str(&format!(
        "    \"schirokauer_norm_trace_ok\": {p1_schir_nt_ok},\n"
    ));
    j.push_str(&format!(
        "    \"nfs_ops_ols\": {},\n",
        fmt_ols(&p1_nfs_ols)
    ));
    j.push_str(&format!(
        "    \"rho_ops_ols\": {},\n",
        fmt_ols(&p1_rho_ols)
    ));
    j.push_str(&format!("    \"wall_ms\": {p1_wall_ms:.3}\n"));
    j.push_str("  },\n");

    // Panel 2 Summary
    j.push_str("  \"panel2_summary\": {\n");
    j.push_str(&format!("    \"total_primes\": {},\n", p2_rows.len()));
    j.push_str(&format!("    \"d2_rat_ratio_mean\": {p2_d2_rat_mean:.6},\n"));
    j.push_str(&format!("    \"d2_alg_ratio_mean\": {p2_d2_alg_mean:.6},\n"));
    j.push_str(&format!("    \"d2_alg_ratio_max\": {p2_d2_alg_max:.6},\n"));
    j.push_str(&format!("    \"d3_rat_ratio_mean\": {p2_d3_rat_mean:.6},\n"));
    j.push_str(&format!("    \"d3_alg_ratio_mean\": {p2_d3_alg_mean:.6},\n"));
    j.push_str(&format!("    \"d3_alg_ratio_max\": {p2_d3_alg_max:.6},\n"));
    j.push_str(&format!("    \"stride_checks_total\": {p2_stride_total},\n"));
    j.push_str(&format!("    \"stride_exact_ok\": {p2_stride_ok},\n"));
    j.push_str(&format!("    \"ideal_root_checks_total\": {p2_root_total},\n"));
    j.push_str(&format!("    \"ideal_root_ok\": {p2_root_ok},\n"));
    j.push_str(&format!("    \"wall_ms\": {p2_wall_ms:.3}\n"));
    j.push_str("  },\n");

    // Panel 3 Summary
    let mult_fail_rate = (p3_mult_fails as f64) / (p3_hom_total as f64);
    let add_fail_rate = (p3_add_fails as f64) / (p3_hom_total as f64);
    let obs_stride_rate = (p3_stride_hits as f64) / (p3_stride_total as f64);
    let exp_stride_rate = p3_stride_exp / (p3_stride_total as f64);
    j.push_str("  \"panel3_summary\": {\n");
    j.push_str(&format!("    \"total_curves\": {},\n", p3_rows.len()));
    j.push_str(&format!("    \"hom_pairs_total\": {p3_hom_total},\n"));
    j.push_str(&format!("    \"mult_hom_fails\": {p3_mult_fails},\n"));
    j.push_str(&format!("    \"mult_hom_fail_rate\": {mult_fail_rate:.6},\n"));
    j.push_str(&format!("    \"add_hom_fails\": {p3_add_fails},\n"));
    j.push_str(&format!("    \"add_hom_fail_rate\": {add_fail_rate:.6},\n"));
    j.push_str(&format!("    \"nfs_smooth_pairs_total\": {p3_smooth_total},\n"));
    j.push_str(&format!("    \"nfs_x_lifted_to_ec\": {p3_x_lifted},\n"));
    j.push_str(&format!(
        "    \"nfs_all_factors_lifted\": {p3_all_fac_lifted},\n"
    ));
    j.push_str(&format!(
        "    \"nfs_valid_ec_factorizations\": {p3_valid_ec_fac},\n"
    ));
    j.push_str(&format!("    \"stride_checks_total\": {p3_stride_total},\n"));
    j.push_str(&format!("    \"stride_hits\": {p3_stride_hits},\n"));
    j.push_str(&format!("    \"stride_obs_rate\": {obs_stride_rate:.6},\n"));
    j.push_str(&format!("    \"stride_null_rate\": {exp_stride_rate:.6},\n"));
    j.push_str(&format!("    \"stride_z_null\": {p3_stride_z_null:.4},\n"));
    j.push_str(&format!("    \"stride_z_vs_nfs\": {p3_stride_z_vs_nfs:.4},\n"));
    j.push_str(&format!("    \"frob_triples_total\": {p3_frob_total},\n"));
    j.push_str(&format!("    \"frob_pi_fixed_ok\": {p3_frob_pi_ok},\n"));
    j.push_str(&format!("    \"frob_collapse_ok\": {p3_frob_col_ok},\n"));
    j.push_str(&format!(
        "    \"frob_mean_norm_ratio\": {p3_frob_mean_ratio:.6},\n"
    ));
    j.push_str(&format!(
        "    \"frob_min_norm_ratio\": {p3_frob_min_ratio:.6},\n"
    ));
    j.push_str(&format!("    \"wall_ms\": {p3_wall_ms:.3}\n"));
    j.push_str("  },\n");

    // Panel 4 Summary
    j.push_str("  \"panel4_summary\": {\n");
    j.push_str(&format!("    \"fp_star_nfs_verified\": {p1_nfs_verified},\n"));
    j.push_str(&format!("    \"fp_star_nfs_total\": {},\n", p1_rows.len()));
    j.push_str(&format!(
        "    \"fp_star_nfs_ols\": {},\n",
        fmt_ols(&p1_nfs_ols)
    ));
    j.push_str(&format!("    \"ec_rho_total\": {p4_rho_total},\n"));
    j.push_str(&format!("    \"ec_rho_verified\": {p4_rho_verified},\n"));
    j.push_str(&format!(
        "    \"ec_rho_ops_ols\": {},\n",
        fmt_ols(&p4_rho_ols)
    ));
    j.push_str(&format!("    \"ec_rho_max_peak_bytes\": {p4_rho_max_ram},\n"));
    j.push_str(&format!(
        "    \"cold_ec_nfs_base_m_solves\": {p4_nfs_probe_solves},\n"
    ));
    j.push_str(&format!(
        "    \"cold_ec_nfs_base_m_valid_rels\": {p4_nfs_probe_valid_rels},\n"
    ));
    j.push_str(&format!(
        "    \"cold_ec_frobenius_norm_solves\": {p4_frob_probe_solves},\n"
    ));
    j.push_str(&format!(
        "    \"cold_ec_frobenius_norm_indep_2d\": {p4_frob_probe_indep},\n"
    ));
    j.push_str(&format!("    \"wall_ms\": {p4_wall_ms:.3}\n"));
    j.push_str("  },\n");

    // Panel 1 Rows
    j.push_str("  \"panel1_rows\": [\n");
    for (idx, r) in p1_rows.iter().enumerate() {
        let comma = if idx + 1 < p1_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"q\": {}, \"cofactor\": {}, \"m\": {}, \"c1\": {}, \"c0\": {}, \"disc\": {}, \"b_bound\": {}, \"fb_rat\": {}, \"fb_alg\": {}, \"rels\": {}, \"schir_ok\": {}, \"schir_nt_ok\": {}, \"nfs_sieve_ops\": {}, \"nfs_la_ops\": {}, \"nfs_desc_ops\": {}, \"nfs_ops\": {}, \"nfs_ms\": {:.3}, \"nfs_ok\": {}, \"rho_ops\": {}, \"rho_ms\": {:.3}, \"rho_ok\": {}}}{}\n",
            r.bits, r.p, r.q, r.cofactor, r.m, r.c1, r.c0, r.disc, r.b_bound,
            r.fb_rat_size, r.fb_alg_size, r.relations_used,
            r.schirokauer_additive_ok, r.schirokauer_norm_trace_ok,
            r.nfs_sieve_ops, r.nfs_la_ops, r.nfs_descent_ops, r.nfs_total_ops,
            r.nfs_wall_ms, r.nfs_verified, r.rho_ops, r.rho_wall_ms, r.rho_verified, comma
        ));
    }
    j.push_str("  ],\n");

    // Panel 2 Rows
    j.push_str("  \"panel2_rows\": [\n");
    for (idx, r) in p2_rows.iter().enumerate() {
        let comma = if idx + 1 < p2_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"m2\": {}, \"m3\": {}, \"d2_rat\": {:.5}, \"d2_alg\": {:.5}, \"d3_rat\": {:.5}, \"d3_alg\": {:.5}, \"stride_checks\": {}, \"stride_ok\": {}, \"root_checks\": {}, \"root_ok\": {}}}{}\n",
            r.bits, r.p, r.m2, r.m3, r.d2_rat_ratio, r.d2_alg_ratio, r.d3_rat_ratio, r.d3_alg_ratio,
            r.stride_checks, r.stride_exact_ok, r.ideal_root_checks, r.ideal_root_ok, comma
        ));
    }
    j.push_str("  ],\n");

    // Panel 3 Rows
    j.push_str("  \"panel3_rows\": [\n");
    for (idx, r) in p3_rows.iter().enumerate() {
        let comma = if idx + 1 < p3_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"order\": {}, \"trace\": {}, \"mult_fails\": {}, \"add_fails\": {}, \"smooth_pairs\": {}, \"x_lifted\": {}, \"all_fac_lifted\": {}, \"valid_ec_fac\": {}, \"stride_checks\": {}, \"stride_hits\": {}, \"stride_exp\": {:.3}, \"frob_pi_ok\": {}, \"frob_col_ok\": {}, \"frob_mean_ratio\": {:.5}, \"frob_min_ratio\": {:.5}}}{}\n",
            r.bits, r.p, r.a, r.b, r.order, r.trace, r.mult_hom_fails, r.add_hom_fails,
            r.nfs_smooth_pairs, r.nfs_x_lifted_to_ec, r.nfs_all_factors_lifted,
            r.nfs_valid_ec_factorizations, r.stride_checks, r.stride_hits, r.stride_expected_null,
            r.frob_pi_fixed_ok, r.frob_collapse_ok, r.frob_mean_norm_ratio, r.frob_min_norm_ratio, comma
        ));
    }
    j.push_str("  ],\n");

    // Panel 4 Rows
    j.push_str("  \"panel4_rows\": [\n");
    for (idx, r) in p4_rows.iter().enumerate() {
        let comma = if idx + 1 < p4_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"order\": {}, \"rho_ok\": {}, \"rho_mean_ops\": {:.2}, \"rho_mean_ms\": {:.3}, \"rho_ram\": {}, \"nfs_rels\": {}, \"nfs_valid_ec\": {}, \"nfs_solved\": {}, \"frob_smooth\": {}, \"frob_indep_2d\": {}, \"frob_solved\": {}}}{}\n",
            r.bits, r.p, r.order, r.rho_verified, r.rho_mean_ops, r.rho_mean_wall_ms,
            r.rho_peak_bytes, r.nfs_probe_rels_harvested, r.nfs_probe_valid_ec_rels,
            r.nfs_probe_solved, r.frob_probe_smooth_norms, r.frob_probe_independent_2d_rels,
            r.frob_probe_solved, comma
        ));
    }
    j.push_str("  ]\n");
    j.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(&out_path, &j).expect("failed to write results.json");

    println!(
        "Wave 92D complete in {:.3}s | P1 NFS {}/{} (slope {:.4} vs rho {:.4}) | P2 strides {}/{} (d2 {:.3}, d3 {:.3}) | P3 ec_fac {}/{}, stride_Z_nfs {:.1}, frob {}/{} | P4 rho {}/{} (slope {:.4}), probes 0+0",
        total_wall_s,
        p1_nfs_verified,
        p1_rows.len(),
        p1_nfs_ols.slope,
        p1_rho_ols.slope,
        p2_stride_ok,
        p2_stride_total,
        p2_d2_alg_mean,
        p2_d3_alg_mean,
        p3_valid_ec_fac,
        p3_smooth_total,
        p3_stride_z_vs_nfs,
        p3_frob_col_ok,
        p3_frob_total,
        p4_rho_verified,
        p4_rho_total,
        p4_rho_ols.slope
    );
}
