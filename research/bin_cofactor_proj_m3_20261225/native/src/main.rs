#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::time::Instant;

use bin_cofactor_proj_m3::ecc::BinaryCurve;
use bin_cofactor_proj_m3::panel2::{run_panel2, Panel2Results};
use bin_cofactor_proj_m3::{build_fixed_ladder_curves, evaluate_curve_rungs, RungComparison};

/// Minimal exact field extractor for our frozen SEEDS.json (zero external dependencies).
fn extract_u64(json: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &json[pos + needle.len()..];
    let colon = rest.find(':').expect("colon after key");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end]
        .parse::<u64>()
        .unwrap_or_else(|_| panic!("invalid u64 for {key}"))
}

fn fmt_f64(v: f64) -> String {
    if v.is_nan() || v.is_infinite() {
        "null".to_string()
    } else {
        format!("{v:.8}")
    }
}

fn fmt_vec_u32(vs: &[u32]) -> String {
    let inner: Vec<String> = vs.iter().map(|x| x.to_string()).collect();
    format!("[{}]", inner.join(", "))
}

fn fmt_vec_u64(vs: &[u64]) -> String {
    let inner: Vec<String> = vs.iter().map(|x| x.to_string()).collect();
    format!("[{}]", inner.join(", "))
}

fn fmt_vec_usize(vs: &[usize]) -> String {
    let inner: Vec<String> = vs.iter().map(|x| x.to_string()).collect();
    format!("[{}]", inner.join(", "))
}

fn serialize_results_json(
    study_id: &str,
    wall_s: f64,
    panel1_rows: &[RungComparison],
    synth_meta: &[(String, u32, u64, u64, u64, u64)], // (id, deg, a, b, r, h)
    panel2: &Panel2Results,
) -> String {
    let mut s = String::with_capacity(64 * 1024);
    s.push_str("{\n");
    s.push_str(&format!("  \"study_id\": \"{study_id}\",\n"));
    s.push_str(&format!("  \"wall_s\": {},\n", fmt_f64(wall_s)));
    s.push_str("  \"transfers_to_prime_field_fp\": false,\n");

    // Panel 1 summary statistics.
    let total_ic_solves: usize = panel1_rows
        .iter()
        .map(|r| r.arm_a.total_repeats + r.arm_b.total_repeats + r.arm_c.total_repeats)
        .sum();
    let total_ic_verified: usize = panel1_rows
        .iter()
        .map(|r| r.arm_a.verified_count + r.arm_b.verified_count + r.arm_c.verified_count)
        .sum();
    // Deduplicate rho counts per unique curve.
    let mut seen_curves = Vec::new();
    let mut total_rho_walks = 0usize;
    let mut total_rho_verified = 0usize;
    for r in panel1_rows {
        if !seen_curves.contains(&r.curve_id) {
            seen_curves.push(r.curve_id.clone());
            total_rho_walks += r.rho_total_walks;
            total_rho_verified += r.rho_verified;
        }
    }
    let fp24_all_identical = panel1_rows
        .iter()
        .filter(|r| r.curve_id == "fp24")
        .all(|r| r.bit_identical_a_b_c);
    let min_gap_b_over_rho = panel1_rows
        .iter()
        .map(|r| r.gap_b_over_rho)
        .fold(f64::INFINITY, f64::min);
    let m2_rows_count = panel1_rows.iter().filter(|r| r.m == 2).count();
    let m3_rows_count = panel1_rows.iter().filter(|r| r.m == 3).count();

    let mut m2_yield_in_band = true;
    let mut m3_yield_in_band = true;
    let mut b_beats_c_high_h = true;
    for r in panel1_rows {
        if r.h > 1 {
            let heff = r.arm_a.census.h_eff as f64;
            let lo = 0.70 * heff;
            let hi = 1.30 * heff;
            let ok = r.yield_b_over_a_per_probe >= lo && r.yield_b_over_a_per_probe <= hi;
            if r.m == 2 && !ok {
                m2_yield_in_band = false;
            }
            if r.m == 3 && !ok {
                m3_yield_in_band = false;
            }
            if r.h >= 4 && r.arm_b.s_mean_w0 >= r.arm_c.s_mean_w0 {
                b_beats_c_high_h = false;
            }
        }
    }

    s.push_str("  \"panel1_summary\": {\n");
    s.push_str(&format!("    \"total_curves\": {},\n", seen_curves.len()));
    s.push_str(&format!("    \"total_rungs\": {},\n", panel1_rows.len()));
    s.push_str(&format!("    \"m2_rungs\": {m2_rows_count},\n"));
    s.push_str(&format!("    \"m3_rungs\": {m3_rows_count},\n"));
    s.push_str(&format!("    \"total_ic_solves\": {total_ic_solves},\n"));
    s.push_str(&format!("    \"total_ic_verified\": {total_ic_verified},\n"));
    s.push_str(&format!("    \"total_rho_walks\": {total_rho_walks},\n"));
    s.push_str(&format!("    \"total_rho_verified\": {total_rho_verified},\n"));
    s.push_str(&format!("    \"fp24_bit_identical_all_arities\": {fp24_all_identical},\n"));
    s.push_str(&format!("    \"min_gap_b_over_rho\": {},\n", fmt_f64(min_gap_b_over_rho)));
    s.push_str(&format!("    \"m2_yield_all_in_07_13_heff\": {m2_yield_in_band},\n"));
    s.push_str(&format!("    \"m3_yield_all_in_07_13_heff\": {m3_yield_in_band},\n"));
    s.push_str(&format!("    \"arm_b_beats_arm_c_all_h_ge_4\": {b_beats_c_high_h}\n"));
    s.push_str("  },\n");

    // Panel 2 summary statistics.
    let prime_deg_count = panel2.degree_audits.iter().filter(|d| d.is_prime).count();
    let prime_deg_zero_subspaces = panel2
        .degree_audits
        .iter()
        .filter(|d| d.is_prime)
        .all(|d| d.nontrivial_subspaces_found == 0 && d.all_non_f2_full_degree && d.iota_involution_verified);
    let comp_counts: Vec<usize> = panel2
        .degree_audits
        .iter()
        .filter(|d| !d.is_prime)
        .map(|d| d.nontrivial_subspaces_found)
        .collect();
    let std_all_coprime = panel2
        .std_curve_audits
        .iter()
        .all(|c| c.gcd_h_r == 1 && c.coset_entropy_on_e_bits <= 2.0 + 1e-12 && c.coset_entropy_on_subgroup_bits == 0.0);
    let hold_o_total_extra_rels: u64 = panel2
        .hold_o_audits
        .iter()
        .map(|h| h.two_torsion_additional_subgroup_relations)
        .sum();
    let hold_o_all_t2_collapsed = panel2
        .hold_o_audits
        .iter()
        .all(|h| h.two_torsion_h_proj_collisions == h.two_torsion_h_proj_tested && h.coset_entropy_on_subgroup_bits == 0.0);

    s.push_str("  \"panel2_summary\": {\n");
    s.push_str(&format!("    \"prime_degrees_audited\": {prime_deg_count},\n"));
    s.push_str(&format!("    \"all_prime_degrees_zero_nontrivial_subspaces\": {prime_deg_zero_subspaces},\n"));
    s.push_str(&format!("    \"composite_control_subspace_counts\": {},\n", fmt_vec_usize(&comp_counts)));
    s.push_str(&format!("    \"std_binary_curves_audited\": {},\n", panel2.std_curve_audits.len()));
    s.push_str(&format!("    \"std_all_coprime_and_le_2bit_cap\": {std_all_coprime},\n"));
    s.push_str(&format!("    \"hold_o_curves_audited\": {},\n", panel2.hold_o_audits.len()));
    s.push_str(&format!("    \"hold_o_total_extra_subgroup_relations\": {hold_o_total_extra_rels},\n"));
    s.push_str(&format!("    \"hold_o_all_t2_collapsed_under_hP\": {hold_o_all_t2_collapsed}\n"));
    s.push_str("  },\n");

    // Synthetic curve metadata.
    s.push_str("  \"synthetic_curves\": [\n");
    for (idx, (id, deg, a, b, r, h)) in synth_meta.iter().enumerate() {
        let comma = if idx + 1 < synth_meta.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"id\": \"{id}\", \"degree\": {deg}, \"a\": {a}, \"b_hex\": \"0x{b:x}\", \"r\": {r}, \"h\": {h}}}{comma}\n"
        ));
    }
    s.push_str("  ],\n");

    // Panel 1 rows.
    s.push_str("  \"panel1_rungs\": [\n");
    for (idx, row) in panel1_rows.iter().enumerate() {
        let comma = if idx + 1 < panel1_rows.len() { "," } else { "" };
        s.push_str("    {\n");
        s.push_str(&format!("      \"curve_id\": \"{}\",\n", row.curve_id));
        s.push_str(&format!("      \"is_binary\": {},\n", row.is_binary));
        s.push_str(&format!("      \"degree_or_bits\": {},\n", row.degree_or_bits));
        s.push_str(&format!("      \"r\": {},\n", row.r));
        s.push_str(&format!("      \"h\": {},\n", row.h));
        s.push_str(&format!("      \"h_eff_raw\": {},\n", row.arm_a.census.h_eff));
        s.push_str(&format!("      \"m\": {},\n", row.m));
        s.push_str(&format!("      \"rung\": \"{}\",\n", row.rung_label));
        s.push_str(&format!("      \"target_f\": {},\n", row.target_f));
        s.push_str(&format!("      \"rho_s_mean\": {},\n", fmt_f64(row.rho_s_mean)));
        s.push_str(&format!("      \"rho_verified\": {},\n", row.rho_verified));
        s.push_str(&format!("      \"rho_total_walks\": {},\n", row.rho_total_walks));
        s.push_str(&format!("      \"raw_m2_class_zero_frac\": {},\n", fmt_f64(row.arm_a.census.m2_class_zero_fraction)));
        s.push_str(&format!("      \"raw_m3_class_zero_frac\": {},\n", fmt_f64(row.arm_a.census.m3_class_zero_fraction)));
        s.push_str(&format!("      \"proj_m2_class_zero_frac\": {},\n", fmt_f64(row.arm_b.census.m2_class_zero_fraction)));
        s.push_str(&format!("      \"proj_m3_class_zero_frac\": {},\n", fmt_f64(row.arm_b.census.m3_class_zero_fraction)));
        s.push_str(&format!("      \"s_a_mean\": {},\n", fmt_f64(row.arm_a.s_mean_w0)));
        s.push_str(&format!("      \"s_b_mean\": {},\n", fmt_f64(row.arm_b.s_mean_w0)));
        s.push_str(&format!("      \"s_c_mean_w0\": {},\n", fmt_f64(row.arm_c.s_mean_w0)));
        s.push_str(&format!("      \"s_c_mean_w01\": {},\n", fmt_f64(row.arm_c.s_mean_w01)));
        s.push_str(&format!("      \"s_c_mean_w1\": {},\n", fmt_f64(row.arm_c.s_mean_w1)));
        s.push_str(&format!("      \"base_gae_a\": {},\n", fmt_f64(row.arm_a.base_gae_mean)));
        s.push_str(&format!("      \"base_gae_b\": {},\n", fmt_f64(row.arm_b.base_gae_mean)));
        s.push_str(&format!("      \"base_gae_c\": {},\n", fmt_f64(row.arm_c.base_gae_mean)));
        s.push_str(&format!("      \"table_gae_b\": {},\n", fmt_f64(row.arm_b.table_gae_mean)));
        s.push_str(&format!("      \"rel_gae_a\": {},\n", fmt_f64(row.arm_a.rel_gae_mean)));
        s.push_str(&format!("      \"rel_gae_b\": {},\n", fmt_f64(row.arm_b.rel_gae_mean)));
        s.push_str(&format!("      \"rel_gae_c\": {},\n", fmt_f64(row.arm_c.rel_gae_mean)));
        s.push_str(&format!("      \"native_trace_tests_c\": {},\n", fmt_f64(row.arm_c.native_trace_tests_mean)));
        s.push_str(&format!(
            "      \"ratio_s_a_over_b\": [{}, {}, {}],\n",
            fmt_f64(row.ratio_s_a_over_b_w0.0),
            fmt_f64(row.ratio_s_a_over_b_w0.1),
            fmt_f64(row.ratio_s_a_over_b_w0.2)
        ));
        s.push_str(&format!(
            "      \"ratio_s_a_over_c_w0\": [{}, {}, {}],\n",
            fmt_f64(row.ratio_s_a_over_c_w0.0),
            fmt_f64(row.ratio_s_a_over_c_w0.1),
            fmt_f64(row.ratio_s_a_over_c_w0.2)
        ));
        s.push_str(&format!(
            "      \"ratio_s_a_over_c_w01\": [{}, {}, {}],\n",
            fmt_f64(row.ratio_s_a_over_c_w01.0),
            fmt_f64(row.ratio_s_a_over_c_w01.1),
            fmt_f64(row.ratio_s_a_over_c_w01.2)
        ));
        s.push_str(&format!(
            "      \"ratio_s_a_over_c_w1\": [{}, {}, {}],\n",
            fmt_f64(row.ratio_s_a_over_c_w1.0),
            fmt_f64(row.ratio_s_a_over_c_w1.1),
            fmt_f64(row.ratio_s_a_over_c_w1.2)
        ));
        s.push_str(&format!("      \"yield_b_over_a_per_probe\": {},\n", fmt_f64(row.yield_b_over_a_per_probe)));
        s.push_str(&format!("      \"yield_b_over_a_per_trial\": {},\n", fmt_f64(row.yield_b_over_a_per_trial)));
        s.push_str(&format!("      \"yield_c_over_b_per_probe\": {},\n", fmt_f64(row.yield_c_over_b_per_probe)));
        s.push_str(&format!("      \"gap_b_over_rho\": {},\n", fmt_f64(row.gap_b_over_rho)));
        s.push_str(&format!("      \"gap_a_over_rho\": {},\n", fmt_f64(row.gap_a_over_rho)));
        s.push_str(&format!("      \"bit_identical_a_b_c\": {},\n", row.bit_identical_a_b_c));
        s.push_str(&format!(
            "      \"verified\": [{}, {}, {}]\n",
            row.arm_a.verified_count, row.arm_b.verified_count, row.arm_c.verified_count
        ));
        s.push_str(&format!("    }}{comma}\n"));
    }
    s.push_str("  ],\n");

    // Panel 2A: 2-torsion invariant subspace audits.
    s.push_str("  \"panel2_degree_audits\": [\n");
    for (idx, d) in panel2.degree_audits.iter().enumerate() {
        let comma = if idx + 1 < panel2.degree_audits.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"degree\": {}, \"is_prime\": {}, \"proper_divisors\": {}, \"mode\": \"{}\", \"elements_tested\": {}, \"nontrivial_subspaces_found\": {}, \"verified_subspace_dims\": {}, \"all_non_f2_full_degree\": {}, \"iota_involution_verified\": {}}}{comma}\n",
            d.degree,
            d.is_prime,
            fmt_vec_u32(&d.proper_divisors),
            d.mode,
            d.elements_tested,
            d.nontrivial_subspaces_found,
            fmt_vec_u32(&d.verified_subspace_dims),
            d.all_non_f2_full_degree,
            d.iota_involution_verified
        ));
    }
    s.push_str("  ],\n");

    // Panel 2B: Standardized binary curve Sylow audits.
    s.push_str("  \"panel2_std_binary_curves\": [\n");
    for (idx, c) in panel2.std_curve_audits.iter().enumerate() {
        let comma = if idx + 1 < panel2.std_curve_audits.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"name\": \"{}\", \"degree\": {}, \"h\": {}, \"r_bit_len\": {}, \"gcd_h_r\": {}, \"coset_entropy_on_e_bits\": {}, \"coset_entropy_on_subgroup_bits\": {}, \"wagner_ktree_usable_bits_in_subgroup\": {}}}{comma}\n",
            c.name,
            c.degree,
            c.h,
            c.r_bit_len,
            c.gcd_h_r,
            fmt_f64(c.coset_entropy_on_e_bits),
            fmt_f64(c.coset_entropy_on_subgroup_bits),
            fmt_f64(c.wagner_ktree_usable_bits_in_subgroup)
        ));
    }
    s.push_str("  ],\n");

    // Panel 2C: HOLD-O quotient chain audits.
    s.push_str("  \"panel2_hold_o_audits\": [\n");
    for (idx, h) in panel2.hold_o_audits.iter().enumerate() {
        let comma = if idx + 1 < panel2.hold_o_audits.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"id\": \"{}\", \"degree\": {}, \"a\": {}, \"b_hex\": \"{}\", \"r\": {}, \"h\": {}, \"gcd_h_r\": {}, \"points_scanned\": {}, \"coset_counts_on_e\": {}, \"coset_entropy_on_e_bits\": {}, \"coset_entropy_on_subgroup_bits\": {}, \"t2_h_proj_collisions\": {}, \"t2_h_proj_tested\": {}, \"base_subspace_size\": {}, \"iota_hits_inside_subspace\": {}, \"extra_subgroup_relations\": {}, \"quotient_chain_rank_gain\": {}}}{comma}\n",
            h.id,
            h.degree,
            h.a,
            h.b_hex,
            h.r,
            h.h,
            h.gcd_h_r,
            h.points_scanned_for_cosets,
            fmt_vec_u64(&h.coset_counts_on_e),
            fmt_f64(h.coset_entropy_on_e_bits),
            fmt_f64(h.coset_entropy_on_subgroup_bits),
            h.two_torsion_h_proj_collisions,
            h.two_torsion_h_proj_tested,
            h.base_subspace_size,
            h.iota_hits_inside_subspace,
            h.two_torsion_additional_subgroup_relations,
            h.hold_o_quotient_chain_rank_gain
        ));
    }
    s.push_str("  ]\n");
    s.push_str("}\n");
    s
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
            other => panic!("unknown argument {other}"),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty(), "--seeds is required");
    assert!(!out_path.is_empty(), "--out is required");

    let t0 = Instant::now();
    let seeds_txt = fs::read_to_string(&seeds_path).expect("read SEEDS.json");

    let seed_targets = extract_u64(&seeds_txt, "panel1_targets");
    let seed_ic = extract_u64(&seeds_txt, "panel1_ic_walk");
    let seed_rho = extract_u64(&seeds_txt, "panel1_rho_walk");
    let seed_boot = extract_u64(&seeds_txt, "panel1_bootstrap");
    let seed_synth = extract_u64(&seeds_txt, "panel1_synth_curves");
    let seed_p2_w = extract_u64(&seeds_txt, "panel2_random_w");
    let seed_p2_ho = extract_u64(&seeds_txt, "panel2_hold_o_curves");

    let repeats = extract_u64(&seeds_txt, "repeats") as usize;
    let rho_walks = extract_u64(&seeds_txt, "rho_walks_per_target") as usize;
    let bootstrap_resamples = extract_u64(&seeds_txt, "bootstrap_resamples") as usize;
    let exhaustive_max_degree = extract_u64(&seeds_txt, "exhaustive_max_degree") as u32;
    let sampled_probes = extract_u64(&seeds_txt, "sampled_probes_high_degree");

    let (fixed_bins, fp24) = build_fixed_ladder_curves();

    // Synthesize odd-degree h = 4, 8 full-coset binary curves deterministically.
    let s17 = BinaryCurve::generate_synthetic(
        "synth_f2m17_h4",
        17,
        &[0, 3],
        4,
        seed_synth ^ 0x1704,
        true,
    );
    let s19 = BinaryCurve::generate_synthetic(
        "synth_f2m19_h8",
        19,
        &[0, 1, 2, 5],
        8,
        seed_synth ^ 0x1908,
        true,
    );
    let s23 = BinaryCurve::generate_synthetic(
        "synth_f2m23_h4",
        23,
        &[0, 5],
        4,
        seed_synth ^ 0x2304,
        true,
    );
    let synth_meta = vec![
        (s17.id.clone(), 17u32, s17.a, s17.b, s17.r, s17.h),
        (s19.id.clone(), 19u32, s19.a, s19.b, s19.r, s19.h),
        (s23.id.clone(), 23u32, s23.a, s23.b, s23.r, s23.h),
    ];

    let mut panel1_rows = Vec::new();
    // 1. f2m15 (h=2)
    panel1_rows.extend(evaluate_curve_rungs(
        "f2m15",
        15,
        &fixed_bins[0],
        &[("std", 15), ("bal", 7)],
        &[("bal", 11), ("std", 15)],
        repeats,
        rho_walks,
        bootstrap_resamples,
        0,
        seed_targets,
        seed_ic,
        seed_rho,
        seed_boot,
    ));
    // 2. f2m18 (h=8, low-x in 2E => h_eff=4)
    panel1_rows.extend(evaluate_curve_rungs(
        "f2m18",
        18,
        &fixed_bins[1],
        &[("std", 32), ("bal", 15)],
        &[("bal", 15)],
        repeats,
        rho_walks,
        bootstrap_resamples,
        1,
        seed_targets,
        seed_ic,
        seed_rho,
        seed_boot,
    ));
    // 3. f2m21 (h=2)
    panel1_rows.extend(evaluate_curve_rungs(
        "f2m21",
        21,
        &fixed_bins[2],
        &[("std", 61), ("bal", 31)],
        &[("bal", 31), ("std", 61)],
        repeats,
        rho_walks,
        bootstrap_resamples,
        2,
        seed_targets,
        seed_ic,
        seed_rho,
        seed_boot,
    ));
    // 4. f2m24 (h=8, low-x in 2E => h_eff=4)
    panel1_rows.extend(evaluate_curve_rungs(
        "f2m24",
        24,
        &fixed_bins[3],
        &[("std", 137), ("bal", 67)],
        &[("bal", 67)],
        repeats,
        rho_walks,
        bootstrap_resamples,
        3,
        seed_targets,
        seed_ic,
        seed_rho,
        seed_boot,
    ));
    // 5. f2m27 (h=6)
    panel1_rows.extend(evaluate_curve_rungs(
        "f2m27",
        27,
        &fixed_bins[4],
        &[("std", 263), ("bal", 127)],
        &[("bal", 127)],
        repeats,
        rho_walks,
        bootstrap_resamples,
        4,
        seed_targets,
        seed_ic,
        seed_rho,
        seed_boot,
    ));
    // 6. synth_f2m17_h4 (h=4, full cosets)
    panel1_rows.extend(evaluate_curve_rungs(
        "synth_f2m17_h4",
        17,
        &s17,
        &[("bal", 23)],
        &[("bal", 17)],
        repeats,
        rho_walks,
        bootstrap_resamples,
        5,
        seed_targets,
        seed_ic,
        seed_rho,
        seed_boot,
    ));
    // 7. synth_f2m19_h8 (h=8, full cosets)
    panel1_rows.extend(evaluate_curve_rungs(
        "synth_f2m19_h8",
        19,
        &s19,
        &[("bal", 31)],
        &[("bal", 23)],
        repeats,
        rho_walks,
        bootstrap_resamples,
        6,
        seed_targets,
        seed_ic,
        seed_rho,
        seed_boot,
    ));
    // 8. synth_f2m23_h4 (h=4, full cosets)
    panel1_rows.extend(evaluate_curve_rungs(
        "synth_f2m23_h4",
        23,
        &s23,
        &[("bal", 53)],
        &[("bal", 43)],
        repeats,
        rho_walks,
        bootstrap_resamples,
        7,
        seed_targets,
        seed_ic,
        seed_rho,
        seed_boot,
    ));
    // 9. fp24 (h=1 negative control)
    panel1_rows.extend(evaluate_curve_rungs(
        "fp24",
        24,
        &fp24,
        &[("bal", 111)],
        &[("bal", 64)],
        repeats,
        rho_walks,
        bootstrap_resamples,
        8,
        seed_targets,
        seed_ic,
        seed_rho,
        seed_boot,
    ));

    // Panel 2.
    let prime_degrees = [13, 17, 19, 23, 29, 31, 113, 131, 163, 233, 283, 409, 571];
    let composite_controls = [12, 16, 20];
    let hold_o_degrees = [15, 17, 19, 21, 23];
    let hold_o_cofactors = [2, 4];
    let panel2 = run_panel2(
        &prime_degrees,
        &composite_controls,
        exhaustive_max_degree,
        sampled_probes,
        &hold_o_degrees,
        &hold_o_cofactors,
        seed_p2_w,
        seed_p2_ho,
    );

    let wall_s = t0.elapsed().as_secs_f64();
    let json = serialize_results_json(
        "BIN-COFACTOR-PROJECTION-M3-AUDIT-20261225",
        wall_s,
        &panel1_rows,
        &synth_meta,
        &panel2,
    );
    if let Some(parent) = std::path::Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create output dir");
    }
    fs::write(&out_path, json).expect("write results.json");
    eprintln!(
        "BIN-COFACTOR-PROJECTION-M3-AUDIT-20261225 complete in {:.3} s ({} rungs, {} degree audits, {} std curves, {} HOLD-O curves)",
        wall_s,
        panel1_rows.len(),
        panel2.degree_audits.len(),
        panel2.std_curve_audits.len(),
        panel2.hold_o_audits.len()
    );
}
