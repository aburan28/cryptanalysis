#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use prime_ppdv::panels::{
    run_panel1a_supersingular, run_panel1b_ordinary_pf, run_panel2a_verheul,
    run_panel2b_bk_census, run_panel3_miller_audit, OlsFit,
};

fn extract_u64(json: &str, key: &str) -> u64 {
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

fn extract_u64_array(json: &str, key: &str) -> Vec<u64> {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + needle.len()..];
    let lbr = rest.find('[').unwrap();
    let rbr = rest[lbr..].find(']').unwrap();
    let inner = &rest[lbr + 1..lbr + rbr];
    inner
        .split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u64>().unwrap())
        .collect()
}

fn extract_pf_specs(json: &str) -> Vec<(usize, u32)> {
    let needle = "\"panel1b_ordinary_pf_specs\"";
    let pos = json.find(needle).expect("missing panel1b_ordinary_pf_specs");
    let rest = &json[pos + needle.len()..];
    let lbr = rest.find('[').unwrap();
    let rbr = rest[lbr..].find(']').unwrap();
    let mut slice = &rest[lbr + 1..lbr + rbr];
    let mut out = Vec::new();
    while let Some(o) = slice.find('{') {
        let c = slice[o..].find('}').unwrap();
        let obj = &slice[o..o + c + 1];
        let k = extract_u64(obj, "k") as usize;
        let bits = extract_u64(obj, "bits") as u32;
        out.push((k, bits));
        slice = &slice[o + c + 1..];
    }
    out
}

fn fmt_ols(o: &OlsFit) -> String {
    format!(
        "{{\"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}, \"ci95_lo\": {:.6}, \"ci95_hi\": {:.6}, \"n\": {}}}",
        o.slope, o.intercept, o.r2, o.ci95_lo, o.ci95_hi, o.n
    )
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                seeds_path = Some(PathBuf::from(&args[i + 1]));
                i += 2;
            }
            "--out" => {
                out_path = Some(PathBuf::from(&args[i + 1]));
                i += 2;
            }
            other => panic!("unknown argument: {other}"),
        }
    }
    let seeds_path = seeds_path.expect("--seeds <path> required");
    let out_path = out_path.expect("--out <path> required");
    let seeds_text = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");

    let seed_p1a_gen = extract_u64(&seeds_text, "panel1a_ss_gen");
    let seed_p1a_tgt = extract_u64(&seeds_text, "panel1a_ss_targets");
    let seed_p1b_gen = extract_u64(&seeds_text, "panel1b_pf_gen");
    let seed_p1b_tgt = extract_u64(&seeds_text, "panel1b_pf_targets");
    let seed_p2a_gen = extract_u64(&seeds_text, "panel2a_verheul_gen");
    let seed_p2a_pts = extract_u64(&seeds_text, "panel2a_verheul_points");
    let seed_p2b = extract_u64(&seeds_text, "panel2b_bk_census");
    let seed_p3_c = extract_u64(&seeds_text, "panel3_curve_gen");
    let seed_p3_pts = extract_u64(&seeds_text, "panel3_points");
    let seed_p3_perm = extract_u64(&seeds_text, "panel3_perm_null");
    let seed_p3_rel = extract_u64(&seeds_text, "panel3_rel_rate");
    let seed_p3_ic = extract_u64(&seeds_text, "panel3_ic_rho");

    let p1a_bits: Vec<u32> = extract_u64_array(&seeds_text, "panel1a_supersingular_bits")
        .into_iter()
        .map(|v| v as u32)
        .collect();
    let p1a_targets = extract_u64(&seeds_text, "panel1a_targets_per_curve") as usize;
    let p1b_specs = extract_pf_specs(&seeds_text);
    let p1b_targets = extract_u64(&seeds_text, "panel1b_targets_per_curve") as usize;

    let p2b_min = extract_u64(&seeds_text, "bits_min") as u32;
    let p2b_max = extract_u64(&seeds_text, "bits_max") as u32;
    let p2b_total = extract_u64(&seeds_text, "total_curves") as usize;

    let p3_bits: Vec<u32> = extract_u64_array(&seeds_text, "panel3_curve_bits")
        .into_iter()
        .map(|v| v as u32)
        .collect();
    let p3_lengths = extract_u64_array(&seeds_text, "fixed_miller_lengths");
    let p3_pts = extract_u64(&seeds_text, "points_per_curve") as usize;
    let p3_pairs = extract_u64(&seeds_text, "bilinearity_pairs_per_curve") as usize;
    let p3_perms = extract_u64(&seeds_text, "null_permutations") as usize;
    let p3_bins = extract_u64(&seeds_text, "mi_bins") as usize;
    let p3_div = extract_u64(&seeds_text, "miller_smooth_divisor");
    let p3_rel_tgts = extract_u64(&seeds_text, "rel_rate_targets_per_curve") as usize;
    let p3_ic_tgts = extract_u64(&seeds_text, "ic_targets_per_curve") as usize;
    let p3_rho_w = extract_u64(&seeds_text, "rho_walk_width") as usize;

    let t_all = Instant::now();
    let p1a = run_panel1a_supersingular(&p1a_bits, p1a_targets, seed_p1a_gen, seed_p1a_tgt);
    let p1b = run_panel1b_ordinary_pf(&p1b_specs, p1b_targets, seed_p1b_gen, seed_p1b_tgt);
    let p2a = run_panel2a_verheul(seed_p2a_gen, seed_p2a_pts);
    let p2b = run_panel2b_bk_census(p2b_min, p2b_max, p2b_total, seed_p2b);
    let p3 = run_panel3_miller_audit(
        &p3_bits,
        &p3_lengths,
        p3_pts,
        p3_pairs,
        p3_perms,
        p3_bins,
        p3_div,
        p3_rel_tgts,
        p3_ic_tgts,
        p3_rho_w,
        seed_p3_c,
        seed_p3_pts,
        seed_p3_perm,
        seed_p3_rel,
        seed_p3_ic,
    );
    let total_wall_s = t_all.elapsed().as_secs_f64();

    // Serialize exact JSON output
    let mut js = String::with_capacity(65536);
    js.push_str("{\n");
    js.push_str("  \"study_id\": \"PRIME-PAIRING-DISTORTION-VERHEUL-BK-20261225\",\n");
    js.push_str(&format!("  \"wall_s\": {total_wall_s:.4},\n"));

    // Panel 1A
    js.push_str("  \"panel1a_summary\": {\n");
    js.push_str(&format!("    \"total_curves\": {},\n", p1a.total_curves));
    js.push_str(&format!(
        "    \"nondegenerate_curves\": {},\n",
        p1a.nondegenerate_curves
    ));
    js.push_str(&format!("    \"total_targets\": {},\n", p1a.total_targets));
    js.push_str(&format!("    \"bilinear_ok\": {},\n", p1a.bilinear_ok));
    js.push_str(&format!("    \"mov_solved\": {}\n", p1a.mov_solved));
    js.push_str("  },\n");
    js.push_str("  \"panel1a_rows\": [\n");
    for (idx, r) in p1a.rows.iter().enumerate() {
        let comma = if idx + 1 < p1a.rows.len() { "," } else { "" };
        js.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"r\": {}, \"k\": {}, \"nondegenerate\": {}, \"exact_order_r\": {}, \"targets\": {}, \"bilinear_ok\": {}, \"mov_solved\": {}, \"wall_ms\": {:.3}}}{comma}\n",
            r.bits, r.p, r.r, r.k_embed, r.nondegenerate, r.exact_order_r, r.targets_tested, r.bilinear_ok, r.mov_solved, r.wall_ms
        ));
    }
    js.push_str("  ],\n");

    // Panel 1B
    js.push_str("  \"panel1b_summary\": {\n");
    js.push_str(&format!("    \"total_curves\": {},\n", p1b.total_curves));
    js.push_str(&format!(
        "    \"nondegenerate_curves\": {},\n",
        p1b.nondegenerate_curves
    ));
    js.push_str(&format!("    \"total_targets\": {},\n", p1b.total_targets));
    js.push_str(&format!("    \"bilinear_ok\": {},\n", p1b.bilinear_ok));
    js.push_str(&format!("    \"mov_solved\": {},\n", p1b.mov_solved));
    js.push_str(&format!(
        "    \"total_self_pairings\": {},\n",
        p1b.total_self_pairings
    ));
    js.push_str(&format!(
        "    \"trivial_self_pairings\": {}\n",
        p1b.trivial_self_pairings
    ));
    js.push_str("  },\n");
    js.push_str("  \"panel1b_rows\": [\n");
    for (idx, r) in p1b.rows.iter().enumerate() {
        let comma = if idx + 1 < p1b.rows.len() { "," } else { "" };
        js.push_str(&format!(
            "    {{\"k\": {}, \"bits\": {}, \"family\": \"{}\", \"p\": {}, \"n\": {}, \"r\": {}, \"t\": {}, \"nondegenerate\": {}, \"exact_order_r\": {}, \"targets\": {}, \"bilinear_ok\": {}, \"mov_solved\": {}, \"endos_tested\": {}, \"self_pairing_trivial\": {}, \"wall_ms\": {:.3}}}{comma}\n",
            r.k, r.bits, r.family, r.p, r.n, r.r, r.t, r.nondegenerate, r.exact_order_r, r.targets_tested, r.bilinear_ok, r.mov_solved, r.endos_tested, r.self_pairing_trivial, r.wall_ms
        ));
    }
    js.push_str("  ],\n");

    // Panel 2A
    js.push_str("  \"panel2a_summary\": {\n");
    js.push_str(&format!("    \"total_curves\": {},\n", p2a.total_curves));
    js.push_str(&format!(
        "    \"total_endo_checks\": {},\n",
        p2a.total_endo_checks
    ));
    js.push_str(&format!(
        "    \"frob_commutes_ok\": {},\n",
        p2a.frob_commutes_ok
    ));
    js.push_str(&format!(
        "    \"preserves_fp_subgroup_ok\": {},\n",
        p2a.preserves_fp_subgroup_ok
    ));
    js.push_str(&format!(
        "    \"scalar_eigenvalue_ok\": {},\n",
        p2a.scalar_eigenvalue_ok
    ));
    js.push_str(&format!("    \"tate_self_one\": {},\n", p2a.tate_self_one));
    js.push_str(&format!("    \"weil_self_one\": {},\n", p2a.weil_self_one));
    js.push_str(&format!(
        "    \"g2_controls_nondegenerate\": {},\n",
        p2a.g2_controls_nondegenerate
    ));
    js.push_str(&format!(
        "    \"velu_curves_verified\": {}\n",
        p2a.velu_curves_verified
    ));
    js.push_str("  },\n");
    js.push_str("  \"panel2a_rows\": [\n");
    for (idx, r) in p2a.rows.iter().enumerate() {
        let comma = if idx + 1 < p2a.rows.len() { "," } else { "" };
        js.push_str(&format!(
            "    {{\"family\": \"{}\", \"bits\": {}, \"p\": {}, \"n\": {}, \"r\": {}, \"k\": {}, \"endos_tested\": {}, \"frob_commutes_ok\": {}, \"preserves_fp_subgroup_ok\": {}, \"scalar_eigenvalue_ok\": {}, \"tate_self_one\": {}, \"weil_self_one\": {}, \"g2_tate_nondegenerate\": {}, \"g2_weil_nondegenerate\": {}, \"velu_sq_neg2_verified\": {}}}{comma}\n",
            r.family, r.bits, r.p, r.n, r.r, r.k, r.endos_tested, r.frob_commutes_ok, r.preserves_fp_subgroup_ok, r.scalar_eigenvalue_ok, r.tate_self_one, r.weil_self_one, r.g2_tate_nondegenerate, r.g2_weil_nondegenerate, r.velu_sq_neg2_verified
        ));
    }
    js.push_str("  ],\n");

    // Panel 2B
    js.push_str("  \"panel2b_summary\": {\n");
    js.push_str(&format!("    \"total_curves\": {},\n", p2b.total_curves));
    js.push_str(&format!(
        "    \"mean_k_over_nm1\": {:.6},\n",
        p2b.mean_k_over_nm1
    ));
    js.push_str(&format!(
        "    \"median_k_over_nm1\": {:.6},\n",
        p2b.median_k_over_nm1
    ));
    js.push_str(&format!(
        "    \"q1_k_over_nm1\": {:.6},\n",
        p2b.q1_k_over_nm1
    ));
    js.push_str(&format!(
        "    \"q3_k_over_nm1\": {:.6},\n",
        p2b.q3_k_over_nm1
    ));
    js.push_str(&format!("    \"min_k\": {},\n", p2b.min_k));
    js.push_str(&format!("    \"max_k\": {},\n", p2b.max_k));
    js.push_str(&format!(
        "    \"frac_primitive_root\": {:.6},\n",
        p2b.frac_primitive_root
    ));
    js.push_str(&format!(
        "    \"artin_constant\": {:.7},\n",
        p2b.artin_constant
    ));
    js.push_str(&format!(
        "    \"count_k_le_log2_sq\": {},\n",
        p2b.count_k_le_log2_sq
    ));
    js.push_str(&format!(
        "    \"frac_k_le_log2_sq\": {:.6},\n",
        p2b.frac_k_le_log2_sq
    ));
    js.push_str(&format!(
        "    \"count_k_le_100\": {},\n",
        p2b.count_k_le_100
    ));
    js.push_str(&format!(
        "    \"count_k_le_log2_sq_20_24b\": {},\n",
        p2b.count_k_le_log2_sq_20_24b
    ));
    js.push_str(&format!(
        "    \"ols_log2k_vs_log2n\": {},\n",
        fmt_ols(&p2b.ols_log2k_vs_log2n)
    ));
    js.push_str(&format!("    \"wall_ms\": {:.3}\n", p2b.wall_ms));
    js.push_str("  },\n");
    js.push_str("  \"panel2b_buckets\": [\n");
    for (idx, b) in p2b.buckets.iter().enumerate() {
        let comma = if idx + 1 < p2b.buckets.len() { "," } else { "" };
        js.push_str(&format!(
            "    {{\"bits\": {}, \"count\": {}, \"median_k\": {:.2}, \"median_k_over_nm1\": {:.6}, \"frac_primitive_root\": {:.6}, \"frac_k_le_log2_sq\": {:.6}, \"median_log2_pk_bits\": {:.2}, \"median_log2_nfs_l13\": {:.3}, \"median_log2_rho\": {:.3}}}{comma}\n",
            b.bits, b.count, b.median_k, b.median_k_over_nm1, b.frac_primitive_root, b.frac_k_le_log2_sq, b.median_log2_pk_bits, b.median_log2_nfs_l13, b.median_log2_rho
        ));
    }
    js.push_str("  ],\n");

    // Panel 3
    js.push_str("  \"panel3_summary\": {\n");
    js.push_str(&format!("    \"total_curves\": {},\n", p3.total_curves));
    js.push_str(&format!(
        "    \"total_points_evaluated\": {},\n",
        p3.total_points_evaluated
    ));
    js.push_str(&format!(
        "    \"null_permutations\": {},\n",
        p3.null_permutations
    ));
    js.push_str(&format!(
        "    \"overall_bilin_mismatch_rate\": {:.7},\n",
        p3.overall_bilin_mismatch_rate
    ));
    js.push_str(&format!(
        "    \"max_abs_pooled_z\": {:.4},\n",
        p3.max_abs_pooled_z
    ));
    js.push_str(&format!(
        "    \"rel_rate_total_targets\": {},\n",
        p3.rel_rate_total_targets
    ));
    js.push_str(&format!(
        "    \"rel_rate_mil_hits\": {},\n",
        p3.rel_rate_mil_hits
    ));
    js.push_str(&format!(
        "    \"rel_rate_rand_hits\": {},\n",
        p3.rel_rate_rand_hits
    ));
    js.push_str(&format!(
        "    \"rel_rate_mil_frac\": {:.6},\n",
        p3.rel_rate_mil_frac
    ));
    js.push_str(&format!(
        "    \"rel_rate_rand_frac\": {:.6},\n",
        p3.rel_rate_rand_frac
    ));
    js.push_str(&format!("    \"rel_rate_z\": {:.4},\n", p3.rel_rate_z));
    js.push_str(&format!(
        "    \"ic_total_targets\": {},\n",
        p3.ic_total_targets
    ));
    js.push_str(&format!("    \"rho_verified\": {},\n", p3.rho_verified));
    js.push_str(&format!(
        "    \"mil_ic_verified\": {},\n",
        p3.mil_ic_verified
    ));
    js.push_str(&format!(
        "    \"mil_ic_slower_than_rho_count\": {},\n",
        p3.mil_ic_slower_than_rho_count
    ));
    js.push_str(&format!(
        "    \"rho_ops30_ols\": {},\n",
        fmt_ols(&p3.rho_ops30_ols)
    ));
    js.push_str(&format!(
        "    \"mil_ic_ops30_ols\": {},\n",
        fmt_ols(&p3.mil_ic_ops30_ols)
    ));
    js.push_str(&format!(
        "    \"mean_mil_ic_over_rho_ops30\": {:.4},\n",
        p3.mean_mil_ic_over_rho_ops30
    ));
    js.push_str(&format!("    \"wall_ms\": {:.3}\n", p3.wall_ms));
    js.push_str("  },\n");
    js.push_str("  \"panel3_modes\": [\n");
    for (idx, m) in p3.modes.iter().enumerate() {
        let comma = if idx + 1 < p3.modes.len() { "," } else { "" };
        js.push_str(&format!(
            "    {{\"label\": \"{}\", \"total_pairs\": {}, \"bilin_mismatches\": {}, \"bilin_mismatch_rate\": {:.7}, \"mean_expected_mismatch\": {:.7}, \"mean_sym_dev_over_p\": {:.6}, \"pooled_pearson_obs\": {:.6}, \"pooled_pearson_z\": {:.4}, \"pooled_mi_obs\": {:.6}, \"pooled_mi_null_mean\": {:.6}, \"pooled_mi_z\": {:.4}, \"pooled_walsh_obs\": {:.6}, \"pooled_walsh_z\": {:.4}}}{comma}\n",
            m.label, m.total_pairs, m.bilin_mismatches, m.bilin_mismatch_rate, m.mean_expected_mismatch, m.mean_sym_dev_over_p, m.pooled_pearson_obs, m.pooled_pearson_z, m.pooled_mi_obs, m.pooled_mi_null_mean, m.pooled_mi_z, m.pooled_walsh_obs, m.pooled_walsh_z
        ));
    }
    js.push_str("  ],\n");
    js.push_str("  \"panel3_solve_rows\": [\n");
    for (idx, s) in p3.solve_rows.iter().enumerate() {
        let comma = if idx + 1 < p3.solve_rows.len() { "," } else { "" };
        js.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"n\": {}, \"rho_ops30\": {}, \"rho_steps\": {}, \"rho_ms\": {:.3}, \"mil_ic_ops30\": {}, \"mil_ic_miller_evals\": {}, \"mil_ic_ms\": {:.3}, \"both_verified\": {}}}{comma}\n",
            s.bits, s.p, s.n, s.rho_ops30, s.rho_steps, s.rho_ms, s.mil_ic_ops30, s.mil_ic_miller_evals, s.mil_ic_ms, s.both_verified
        ));
    }
    js.push_str("  ]\n");
    js.push_str("}\n");

    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("failed to create output dir");
    }
    fs::write(&out_path, js).expect("failed to write output JSON");

    println!(
        "Wave 60D complete in {:.3}s | P1A MOV {}/{} | P1B MOV {}/{} (self-deg {}/{}) | P2A Verheul {}/{} Tate & {}/{} Weil | P2B BK slope {:.4} (prim {:.4}) | P3 bilin_mis {:.5} max|Z|={:.3} relZ={:.3} IC/rho {}/{} ({:.2}x)",
        total_wall_s,
        p1a.mov_solved,
        p1a.total_targets,
        p1b.mov_solved,
        p1b.total_targets,
        p1b.trivial_self_pairings,
        p1b.total_self_pairings,
        p2a.tate_self_one,
        p2a.total_endo_checks,
        p2a.weil_self_one,
        p2a.total_endo_checks,
        p2b.ols_log2k_vs_log2n.slope,
        p2b.frac_primitive_root,
        p3.overall_bilin_mismatch_rate,
        p3.max_abs_pooled_z,
        p3.rel_rate_z,
        p3.mil_ic_verified,
        p3.ic_total_targets,
        p3.mean_mil_ic_over_rho_ops30,
    );
}
