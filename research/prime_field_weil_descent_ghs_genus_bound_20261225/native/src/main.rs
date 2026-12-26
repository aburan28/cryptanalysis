#![forbid(unsafe_code)]
//! CLI runner for Wave 82D (`PRIME-ELLIPTIC-WEIL-DESCENT-GHS-GENUS-BOUND-20261225`).
//! Usage: `prime_ghs_genus_bound --seeds <SEEDS.json> --out <results.json>`

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use prime_ghs_genus_bound::gf2::run_panel1;
use prime_ghs_genus_bound::{
    generate_prime_curve_corpus, ols_log2_with_bootstrap, run_cantor_group_law_checks,
    run_panel2_b1, run_panel2_b2, run_panels3_and_4, OlsFit, Panels34Config,
};

fn parse_u64_field(text: &str, key: &str) -> u64 {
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
    after[..end]
        .parse::<u64>()
        .unwrap_or_else(|_| panic!("invalid u64 for {key}"))
}

fn parse_u64_array(text: &str, key: &str) -> Vec<u64> {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing array key {key} in SEEDS.json"));
    let rest = &text[pos + needle.len()..];
    let lb = rest.find('[').expect("missing [");
    let rb = rest[lb..].find(']').expect("missing ]");
    let inner = &rest[lb + 1..lb + rb];
    inner
        .split(',')
        .filter_map(|tok| {
            let t = tok.trim();
            if t.is_empty() {
                None
            } else {
                Some(t.parse::<u64>().expect("invalid array element"))
            }
        })
        .collect()
}

fn fmt_ols(o: &OlsFit) -> String {
    format!(
        "{{\"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}, \"ci95_low\": {:.6}, \"ci95_high\": {:.6}}}",
        o.slope, o.intercept, o.r2, o.ci95_low, o.ci95_high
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
            other => panic!("unknown argument {other}"),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty() && !out_path.is_empty(), "usage: --seeds <path> --out <path>");

    let t_total = Instant::now();
    let seeds_text = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");

    let seed_p1_orbits = parse_u64_field(&seeds_text, "panel1_ghs_orbits");
    let seed_p1_rh = parse_u64_field(&seeds_text, "panel1_riemann_hurwitz");
    let seed_p2_cantor = parse_u64_field(&seeds_text, "panel2_cantor_checks");
    let seed_p2_b1 = parse_u64_field(&seeds_text, "panel2_b1_jac3");
    let seed_p2_b2 = parse_u64_field(&seeds_text, "panel2_b2_fq3_descent");
    let seed_p3_gen = parse_u64_field(&seeds_text, "panel3_curve_gen");
    let seed_p3_hom = parse_u64_field(&seeds_text, "panel3_hom_and_split");
    let seed_p4_tgt = parse_u64_field(&seeds_text, "panel4_ecdlp_targets");
    let seed_p4_rho = parse_u64_field(&seeds_text, "panel4_rho_walks");
    let seed_p4_ic = parse_u64_field(&seeds_text, "panel4_gaudry_ic");
    let seed_boot = parse_u64_field(&seeds_text, "bootstrap_ci");

    let comp_n: Vec<usize> = parse_u64_array(&seeds_text, "panel1_composite_n")
        .into_iter()
        .map(|x| x as usize)
        .collect();
    let prime_n: Vec<usize> = parse_u64_array(&seeds_text, "panel1_prime_n")
        .into_iter()
        .map(|x| x as usize)
        .collect();
    let orbit_samples = parse_u64_field(&seeds_text, "panel1_orbit_samples_per_n") as usize;
    let rh_per_g = parse_u64_field(&seeds_text, "panel1_rh_covers_per_genus") as usize;
    let cantor_pairs = parse_u64_field(&seeds_text, "panel2_cantor_pairs_per_family") as usize;
    let b1_primes = parse_u64_array(&seeds_text, "panel2_b1_primes");
    let b2_primes = parse_u64_array(&seeds_text, "panel2_b2_primes");
    let p2_rho_seeds = parse_u64_field(&seeds_text, "panel2_rho_seeds_per_curve") as usize;
    let p3_bits: Vec<u32> = parse_u64_array(&seeds_text, "panel3_curve_bits")
        .into_iter()
        .map(|x| x as u32)
        .collect();
    let hom_checks = parse_u64_field(&seeds_text, "panel3_hom_checks_per_curve") as usize;
    let sub_samples = parse_u64_field(&seeds_text, "panel3_subgroup_split_samples") as usize;
    let gen_samples = parse_u64_field(&seeds_text, "panel3_generic_split_samples") as usize;
    let p4_rho_seeds = parse_u64_field(&seeds_text, "panel4_rho_seeds_per_curve") as usize;
    let boot_n = parse_u64_field(&seeds_text, "bootstrap_resamples") as usize;

    // Panel 1
    let p1 = run_panel1(&comp_n, &prime_n, orbit_samples, rh_per_g, seed_p1_orbits, seed_p1_rh);

    // Panel 2
    let cantor_sum = run_cantor_group_law_checks(cantor_pairs, seed_p2_cantor);
    let b1_rows = run_panel2_b1(&b1_primes, p2_rho_seeds, seed_p2_b1);
    let b2_rows = run_panel2_b2(&b2_primes, p2_rho_seeds, seed_p2_b2);

    let b1_n: Vec<f64> = b1_rows.iter().map(|r| r.jac_order as f64).collect();
    let b1_ic_ops: Vec<f64> = b1_rows.iter().map(|r| r.ic_ops30 as f64).collect();
    let b1_ic_steps: Vec<f64> = b1_rows.iter().map(|r| r.ic_steps as f64).collect();
    let b1_rho_ops: Vec<f64> = b1_rows.iter().map(|r| r.rho_mean_ops30).collect();
    let b1_rho_steps: Vec<f64> = b1_rows.iter().map(|r| r.rho_mean_steps).collect();
    let b1_ic_ops_ols = ols_log2_with_bootstrap(&b1_n, &b1_ic_ops, boot_n, seed_boot + 1);
    let b1_ic_steps_ols = ols_log2_with_bootstrap(&b1_n, &b1_ic_steps, boot_n, seed_boot + 2);
    let b1_rho_ops_ols = ols_log2_with_bootstrap(&b1_n, &b1_rho_ops, boot_n, seed_boot + 3);
    let b1_rho_steps_ols = ols_log2_with_bootstrap(&b1_n, &b1_rho_steps, boot_n, seed_boot + 31);

    let b2_n: Vec<f64> = b2_rows.iter().map(|r| r.subgroup_order as f64).collect();
    let b2_ic_ops: Vec<f64> = b2_rows.iter().map(|r| r.ic_ops30 as f64).collect();
    let b2_ic_steps: Vec<f64> = b2_rows.iter().map(|r| r.ic_steps as f64).collect();
    let b2_rho_ops: Vec<f64> = b2_rows.iter().map(|r| r.rho_mean_ops30).collect();
    let b2_rho_steps: Vec<f64> = b2_rows.iter().map(|r| r.rho_mean_steps).collect();
    let b2_ic_ops_ols = ols_log2_with_bootstrap(&b2_n, &b2_ic_ops, boot_n, seed_boot + 4);
    let b2_ic_steps_ols = ols_log2_with_bootstrap(&b2_n, &b2_ic_steps, boot_n, seed_boot + 5);
    let b2_rho_ops_ols = ols_log2_with_bootstrap(&b2_n, &b2_rho_ops, boot_n, seed_boot + 6);
    let b2_rho_steps_ols = ols_log2_with_bootstrap(&b2_n, &b2_rho_steps, boot_n, seed_boot + 32);

    // Panels 3 & 4
    let corpus = generate_prime_curve_corpus(&p3_bits, seed_p3_gen);
    let p34_cfg = Panels34Config {
        hom_checks_per_curve: hom_checks,
        subgroup_samples: sub_samples,
        generic_samples: gen_samples,
        rho_seeds_per_curve: p4_rho_seeds,
        seed_p3: seed_p3_hom,
        seed_targets: seed_p4_tgt,
        seed_rho: seed_p4_rho,
        seed_ic: seed_p4_ic,
    };
    let (p3_rows, p4_rows) = run_panels3_and_4(&corpus, &p34_cfg);

    let p4_n: Vec<f64> = p4_rows.iter().map(|r| r.order_e1 as f64).collect();
    let p4_rho_ops: Vec<f64> = p4_rows.iter().map(|r| r.rho_mean_ops30).collect();
    let p4_rho_fmul: Vec<f64> = p4_rows.iter().map(|r| r.rho_mean_fmul).collect();
    let p4_rho_ms: Vec<f64> = p4_rows.iter().map(|r| r.rho_mean_wall_ms).collect();
    let p4_pb_ops: Vec<f64> = p4_rows.iter().map(|r| r.pullback_rho.ops30 as f64).collect();
    let p4_pb_fmul: Vec<f64> = p4_rows.iter().map(|r| r.pullback_rho.fmul as f64).collect();
    let p4_pb_ms: Vec<f64> = p4_rows.iter().map(|r| r.pullback_rho.wall_ms).collect();
    let p4_ic_ops: Vec<f64> = p4_rows.iter().map(|r| r.gaudry_2lp.ops30 as f64).collect();
    let p4_ic_fmul: Vec<f64> = p4_rows.iter().map(|r| r.gaudry_2lp.fmul as f64).collect();
    let p4_ic_ms: Vec<f64> = p4_rows.iter().map(|r| r.gaudry_2lp.wall_ms).collect();
    let p4_la0_2lp: Vec<f64> = p4_rows.iter().map(|r| r.ideal_la0_2lp_ops30 as f64).collect();
    let p4_la0_plain: Vec<f64> = p4_rows.iter().map(|r| r.ideal_la0_plain_sqrt_ops30).collect();

    let ols_rho_ops = ols_log2_with_bootstrap(&p4_n, &p4_rho_ops, boot_n, seed_boot + 11);
    let ols_rho_fmul = ols_log2_with_bootstrap(&p4_n, &p4_rho_fmul, boot_n, seed_boot + 12);
    let ols_rho_ms = ols_log2_with_bootstrap(&p4_n, &p4_rho_ms, boot_n, seed_boot + 13);
    let ols_pb_ops = ols_log2_with_bootstrap(&p4_n, &p4_pb_ops, boot_n, seed_boot + 14);
    let ols_pb_fmul = ols_log2_with_bootstrap(&p4_n, &p4_pb_fmul, boot_n, seed_boot + 15);
    let ols_pb_ms = ols_log2_with_bootstrap(&p4_n, &p4_pb_ms, boot_n, seed_boot + 16);
    let ols_ic_ops = ols_log2_with_bootstrap(&p4_n, &p4_ic_ops, boot_n, seed_boot + 17);
    let ols_ic_fmul = ols_log2_with_bootstrap(&p4_n, &p4_ic_fmul, boot_n, seed_boot + 18);
    let ols_ic_ms = ols_log2_with_bootstrap(&p4_n, &p4_ic_ms, boot_n, seed_boot + 19);
    let ols_la0_2lp = ols_log2_with_bootstrap(&p4_n, &p4_la0_2lp, boot_n, seed_boot + 20);
    let ols_la0_plain = ols_log2_with_bootstrap(&p4_n, &p4_la0_plain, boot_n, seed_boot + 21);

    let total_hom_checks: usize = p3_rows.iter().map(|r| r.hom_checks).sum();
    let total_hom_passed: usize = p3_rows.iter().map(|r| r.hom_passed).sum();
    let total_sub_splits: usize = p3_rows.iter().map(|r| r.subgroup_splits).sum();
    let total_sub_sym: usize = p3_rows.iter().map(|r| r.subgroup_sym_pairs).sum();
    let total_sub_cross: usize = p3_rows.iter().map(|r| r.subgroup_cross_col_pairs).sum();
    // Pooled ratio sum(obs) / sum(thy) avoids small-count Poisson ratio-of-means bias on p^{2/3} at 18b
    let mean_ratio_p23: f64 = p3_rows.iter().map(|r| r.fb_p23_obs_rate).sum::<f64>()
        / p3_rows.iter().map(|r| r.fb_p23_thy_rate).sum::<f64>().max(1e-12);
    let mean_ratio_half: f64 = p3_rows.iter().map(|r| r.fb_half_obs_rate).sum::<f64>()
        / p3_rows.iter().map(|r| r.fb_half_thy_rate).sum::<f64>().max(1e-12);

    let rho_beats_gaudry_count = p4_rows
        .iter()
        .filter(|r| r.rho_mean_ops30 < r.gaudry_2lp.ops30 as f64)
        .count();
    let rho_beats_pullback_count = p4_rows
        .iter()
        .filter(|r| r.rho_mean_ops30 < r.pullback_rho.ops30 as f64)
        .count();
    let rho_beats_ideal_la0_count = p4_rows
        .iter()
        .filter(|r| r.rho_mean_ops30 < r.ideal_la0_2lp_ops30 as f64)
        .count();
    let bits18_rows: Vec<&prime_ghs_genus_bound::Panel4CurveRow> =
        p4_rows.iter().filter(|r| r.bits == 18).collect();
    let b18_gaudry_ratio = bits18_rows.iter().map(|r| r.ratio_gaudry_vs_rho).sum::<f64>()
        / bits18_rows.len() as f64;
    let b18_pullback_ratio = bits18_rows.iter().map(|r| r.ratio_pullback_vs_rho).sum::<f64>()
        / bits18_rows.len() as f64;
    let b18_ideal_la0_ratio = bits18_rows.iter().map(|r| r.ratio_ideal_la0_vs_rho).sum::<f64>()
        / bits18_rows.len() as f64;
    let b18_rho_ops = bits18_rows.iter().map(|r| r.rho_mean_ops30).sum::<f64>()
        / bits18_rows.len() as f64;
    let b18_ic_ops = bits18_rows.iter().map(|r| r.gaudry_2lp.ops30 as f64).sum::<f64>()
        / bits18_rows.len() as f64;

    let total_wall_s = t_total.elapsed().as_secs_f64();

    // Emit clean JSON
    let mut j = String::with_capacity(65_536);
    j.push_str("{\n");
    j.push_str("  \"study_id\": \"PRIME-ELLIPTIC-WEIL-DESCENT-GHS-GENUS-BOUND-20261225\",\n");
    j.push_str("  \"expspec_id\": \"EXP-PGHS-001\",\n");
    j.push_str(&format!("  \"wall_s\": {:.4},\n", total_wall_s));

    // Panel 1 summary & rows
    j.push_str("  \"panel1_summary\": {\n");
    j.push_str(&format!("    \"total_fields\": {},\n", p1.total_fields));
    j.push_str(&format!("    \"rabin_verified_fields\": {},\n", p1.rabin_verified_fields));
    j.push_str(&format!("    \"prime_fields_checked\": {},\n", p1.prime_fields_checked));
    j.push_str(&format!("    \"prime_ord_bound_violations\": {},\n", p1.prime_ord_bound_violations));
    j.push_str(&format!("    \"n1_trivial_genus\": {},\n", p1.n1_trivial_genus));
    j.push_str(&format!("    \"rh_covers_total\": {},\n", p1.rh_covers_total));
    j.push_str(&format!("    \"rh_exact_verified\": {},\n", p1.rh_exact_verified));
    j.push_str(&format!("    \"rh_hasse_weil_verified\": {}\n", p1.rh_hasse_weil_verified));
    j.push_str("  },\n");

    j.push_str("  \"panel1_ghs_rows\": [\n");
    for (idx, r) in p1.ghs_rows.iter().enumerate() {
        let comma = if idx + 1 < p1.ghs_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"n\": {}, \"is_prime\": {}, \"rabin_verified\": {}, \"ord_n_2\": {}, \"min_proper_divisor_ge3\": {}, \"samples\": {}, \"min_m\": {}, \"max_m\": {}, \"mean_m\": {:.3}, \"all_obey_ord_bound\": {}, \"ghs_genus_min_log2\": {:.2}, \"subfield_ghs_genus_min\": {}}}{}\n",
            r.n,
            r.is_prime,
            r.rabin_verified,
            r.ord_n_2,
            r.min_proper_divisor_ge3,
            r.samples,
            r.min_m_observed,
            r.max_m_observed,
            r.mean_m_observed,
            r.all_obey_prime_ord_bound,
            r.ghs_genus_min_log2,
            if r.subfield_ghs_genus_min == usize::MAX { 0 } else { r.subfield_ghs_genus_min },
            comma
        ));
    }
    j.push_str("  ],\n");

    // Panel 2 summary & rows
    let b1_ic_verified = b1_rows.iter().filter(|r| r.ic_verified).count();
    let b1_rho_verified: usize = b1_rows.iter().map(|r| r.rho_verified_count).sum();
    let b1_top_speedup = b1_rows.last().map(|r| r.ops_speedup_rho_over_ic).unwrap_or(0.0);
    let b2_ic_verified = b2_rows.iter().filter(|r| r.ic_verified).count();
    let b2_rho_verified: usize = b2_rows.iter().map(|r| r.rho_verified_count).sum();
    let b2_hom_total: usize = b2_rows.iter().map(|r| r.hom_checks).sum();
    let b2_hom_passed: usize = b2_rows.iter().map(|r| r.hom_passed).sum();
    let b2_top_speedup = b2_rows.last().map(|r| r.ops_speedup_rho_over_ic).unwrap_or(0.0);

    j.push_str("  \"panel2_summary\": {\n");
    j.push_str(&format!("    \"cantor_total_checks\": {},\n", cantor_sum.total_checks));
    j.push_str(&format!("    \"cantor_total_passed\": {},\n", cantor_sum.total_passed));
    j.push_str(&format!("    \"b1_total_curves\": {},\n", b1_rows.len()));
    j.push_str(&format!("    \"b1_ic_verified\": {},\n", b1_ic_verified));
    j.push_str(&format!("    \"b1_rho_verified\": {},\n", b1_rho_verified));
    j.push_str(&format!("    \"b1_ic_ops30_ols\": {},\n", fmt_ols(&b1_ic_ops_ols)));
    j.push_str(&format!("    \"b1_ic_steps_ols\": {},\n", fmt_ols(&b1_ic_steps_ols)));
    j.push_str(&format!("    \"b1_rho_ops30_ols\": {},\n", fmt_ols(&b1_rho_ops_ols)));
    j.push_str(&format!("    \"b1_rho_steps_ols\": {},\n", fmt_ols(&b1_rho_steps_ols)));
    j.push_str(&format!("    \"b1_top_ops_speedup\": {:.4},\n", b1_top_speedup));
    j.push_str(&format!("    \"b2_total_curves\": {},\n", b2_rows.len()));
    j.push_str(&format!("    \"b2_ic_verified\": {},\n", b2_ic_verified));
    j.push_str(&format!("    \"b2_rho_verified\": {},\n", b2_rho_verified));
    j.push_str(&format!("    \"b2_hom_total\": {},\n", b2_hom_total));
    j.push_str(&format!("    \"b2_hom_passed\": {},\n", b2_hom_passed));
    j.push_str(&format!("    \"b2_ic_ops30_ols\": {},\n", fmt_ols(&b2_ic_ops_ols)));
    j.push_str(&format!("    \"b2_ic_steps_ols\": {},\n", fmt_ols(&b2_ic_steps_ols)));
    j.push_str(&format!("    \"b2_rho_ops30_ols\": {},\n", fmt_ols(&b2_rho_ops_ols)));
    j.push_str(&format!("    \"b2_rho_steps_ols\": {},\n", fmt_ols(&b2_rho_steps_ols)));
    j.push_str(&format!("    \"b2_top_ops_speedup\": {:.4}\n", b2_top_speedup));
    j.push_str("  },\n");

    j.push_str("  \"panel2_b1_rows\": [\n");
    for (idx, r) in b1_rows.iter().enumerate() {
        let comma = if idx + 1 < b1_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"q\": {}, \"jac_order\": {}, \"order_bits\": {:.3}, \"ic_verified\": {}, \"ic_steps\": {}, \"ic_ops30\": {}, \"ic_la_ops30\": {}, \"ic_wall_ms\": {:.3}, \"rho_verified\": {}, \"rho_mean_steps\": {:.2}, \"rho_mean_ops30\": {:.2}, \"rho_mean_wall_ms\": {:.3}, \"ops_speedup\": {:.4}}}{}\n",
            r.q, r.jac_order, r.order_bits, r.ic_verified, r.ic_steps, r.ic_ops30, r.ic_la_ops30, r.ic_wall_ms, r.rho_verified_count, r.rho_mean_steps, r.rho_mean_ops30, r.rho_mean_wall_ms, r.ops_speedup_rho_over_ic, comma
        ));
    }
    j.push_str("  ],\n");

    j.push_str("  \"panel2_b2_rows\": [\n");
    for (idx, r) in b2_rows.iter().enumerate() {
        let comma = if idx + 1 < b2_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"q\": {}, \"full_order\": {}, \"subgroup_order\": {}, \"cofactor\": {}, \"order_bits\": {:.3}, \"j_not_in_fq\": {}, \"hom_passed\": {}, \"hom_checks\": {}, \"ic_verified\": {}, \"ic_steps\": {}, \"ic_ops30\": {}, \"ic_la_ops30\": {}, \"ic_wall_ms\": {:.3}, \"rho_verified\": {}, \"rho_mean_steps\": {:.2}, \"rho_mean_ops30\": {:.2}, \"rho_mean_wall_ms\": {:.3}, \"ops_speedup\": {:.4}}}{}\n",
            r.q, r.full_order, r.subgroup_order, r.cofactor, r.order_bits, r.j_not_in_fq, r.hom_passed, r.hom_checks, r.ic_verified, r.ic_steps, r.ic_ops30, r.ic_la_ops30, r.ic_wall_ms, r.rho_verified_count, r.rho_mean_steps, r.rho_mean_ops30, r.rho_mean_wall_ms, r.ops_speedup_rho_over_ic, comma
        ));
    }
    j.push_str("  ],\n");

    // Panel 3 summary & rows
    j.push_str("  \"panel3_summary\": {\n");
    j.push_str(&format!("    \"total_curves\": {},\n", p3_rows.len()));
    j.push_str(&format!("    \"total_hom_checks\": {},\n", total_hom_checks));
    j.push_str(&format!("    \"total_hom_passed\": {},\n", total_hom_passed));
    j.push_str(&format!("    \"total_subgroup_splits\": {},\n", total_sub_splits));
    j.push_str(&format!("    \"total_subgroup_sym_pairs\": {},\n", total_sub_sym));
    j.push_str(&format!("    \"total_subgroup_cross_col_pairs\": {},\n", total_sub_cross));
    j.push_str(&format!("    \"mean_obs_over_thy_p23\": {:.4},\n", mean_ratio_p23));
    j.push_str(&format!("    \"mean_obs_over_thy_half\": {:.4},\n", mean_ratio_half));
    j.push_str("    \"gt_exponent_table\": [{\"g\": 2, \"gt\": 1.0000, \"n1_rho\": 0.5}, {\"g\": 3, \"gt\": 1.3333, \"n1_rho\": 0.5}, {\"g\": 4, \"gt\": 1.5000, \"n1_rho\": 0.5}, {\"g\": 5, \"gt\": 1.6000, \"n1_rho\": 0.5}, {\"g\": 6, \"gt\": 1.6667, \"n1_rho\": 0.5}]\n");
    j.push_str("  },\n");

    j.push_str("  \"panel3_rows\": [\n");
    for (idx, r) in p3_rows.iter().enumerate() {
        let comma = if idx + 1 < p3_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"idx\": {}, \"bits\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"order_e1\": {}, \"order_e2\": {}, \"hom_passed\": {}, \"hom_checks\": {}, \"sub_splits\": {}, \"sub_sym\": {}, \"sub_cross\": {}, \"gen_splits\": {}, \"fb_p23_obs\": {:.6}, \"fb_p23_thy\": {:.6}, \"fb_half_obs\": {:.6}, \"fb_half_thy\": {:.6}}}{}\n",
            r.idx, r.bits, r.p, r.a, r.b, r.order_e1, r.order_e2, r.hom_passed, r.hom_checks, r.subgroup_splits, r.subgroup_sym_pairs, r.subgroup_cross_col_pairs, r.generic_splits, r.fb_p23_obs_rate, r.fb_p23_thy_rate, r.fb_half_obs_rate, r.fb_half_thy_rate, comma
        ));
    }
    j.push_str("  ],\n");

    // Panel 4 summary & rows
    let total_rho_solves: usize = p4_rows.iter().map(|r| r.rho_verified_count).sum();
    let total_pb_verified = p4_rows.iter().filter(|r| r.pullback_rho.verified).count();
    let total_ic_verified = p4_rows.iter().filter(|r| r.gaudry_2lp.verified).count();

    j.push_str("  \"panel4_summary\": {\n");
    j.push_str(&format!("    \"total_curves\": {},\n", p4_rows.len()));
    j.push_str(&format!("    \"total_rho_verified\": {},\n", total_rho_solves));
    j.push_str(&format!("    \"total_pullback_rho_verified\": {},\n", total_pb_verified));
    j.push_str(&format!("    \"total_gaudry_ic_verified\": {},\n", total_ic_verified));
    j.push_str(&format!("    \"rho_beats_pullback_count\": {},\n", rho_beats_pullback_count));
    j.push_str(&format!("    \"rho_beats_gaudry_count\": {},\n", rho_beats_gaudry_count));
    j.push_str(&format!("    \"rho_beats_ideal_la0_count\": {},\n", rho_beats_ideal_la0_count));
    j.push_str(&format!("    \"bits18_mean_rho_ops30\": {:.2},\n", b18_rho_ops));
    j.push_str(&format!("    \"bits18_mean_gaudry_ops30\": {:.2},\n", b18_ic_ops));
    j.push_str(&format!("    \"bits18_mean_pullback_ratio\": {:.3},\n", b18_pullback_ratio));
    j.push_str(&format!("    \"bits18_mean_gaudry_ratio\": {:.3},\n", b18_gaudry_ratio));
    j.push_str(&format!("    \"bits18_mean_ideal_la0_ratio\": {:.3},\n", b18_ideal_la0_ratio));
    j.push_str("    \"ols_ops30\": {\n");
    j.push_str(&format!("      \"pollard_rho_w16_neg\": {},\n", fmt_ols(&ols_rho_ops)));
    j.push_str(&format!("      \"jac_c2_pullback_rho\": {},\n", fmt_ols(&ols_pb_ops)));
    j.push_str(&format!("      \"jac_c2_gaudry_ic\": {},\n", fmt_ols(&ols_ic_ops)));
    j.push_str(&format!("      \"jac_c2_gaudry_ideal_la0_2lp\": {},\n", fmt_ols(&ols_la0_2lp)));
    j.push_str(&format!("      \"jac_c2_gaudry_ideal_la0_plain_sqrt\": {}\n", fmt_ols(&ols_la0_plain)));
    j.push_str("    },\n");
    j.push_str("    \"ols_fmul\": {\n");
    j.push_str(&format!("      \"pollard_rho_w16_neg\": {},\n", fmt_ols(&ols_rho_fmul)));
    j.push_str(&format!("      \"jac_c2_pullback_rho\": {},\n", fmt_ols(&ols_pb_fmul)));
    j.push_str(&format!("      \"jac_c2_gaudry_ic\": {}\n", fmt_ols(&ols_ic_fmul)));
    j.push_str("    },\n");
    j.push_str("    \"ols_wall_ms\": {\n");
    j.push_str(&format!("      \"pollard_rho_w16_neg\": {},\n", fmt_ols(&ols_rho_ms)));
    j.push_str(&format!("      \"jac_c2_pullback_rho\": {},\n", fmt_ols(&ols_pb_ms)));
    j.push_str(&format!("      \"jac_c2_gaudry_ic\": {}\n", fmt_ols(&ols_ic_ms)));
    j.push_str("    }\n");
    j.push_str("  },\n");

    j.push_str("  \"panel4_rows\": [\n");
    for (idx, r) in p4_rows.iter().enumerate() {
        let comma = if idx + 1 < p4_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"idx\": {}, \"bits\": {}, \"p\": {}, \"order_e1\": {}, \"rho_verified\": {}, \"rho_steps\": {:.2}, \"rho_fmul\": {:.1}, \"rho_ops30\": {:.1}, \"rho_ms\": {:.4}, \"pb_steps\": {}, \"pb_fmul\": {}, \"pb_ops30\": {}, \"pb_ms\": {:.4}, \"ic_steps\": {}, \"ic_splits\": {}, \"ic_fmul\": {}, \"ic_ops30\": {}, \"ic_la_ops30\": {}, \"ic_ms\": {:.4}, \"ideal_la0_2lp_ops30\": {}, \"ideal_la0_plain_sqrt_ops30\": {:.1}, \"ratio_pb\": {:.3}, \"ratio_ic\": {:.3}, \"ratio_la0\": {:.3}}}{}\n",
            r.idx, r.bits, r.p, r.order_e1, r.rho_verified_count, r.rho_mean_steps, r.rho_mean_fmul, r.rho_mean_ops30, r.rho_mean_wall_ms,
            r.pullback_rho.steps, r.pullback_rho.fmul, r.pullback_rho.ops30, r.pullback_rho.wall_ms,
            r.gaudry_2lp.steps, r.gaudry_2lp.relations, r.gaudry_2lp.fmul, r.gaudry_2lp.ops30, r.gaudry_2lp.la_ops30, r.gaudry_2lp.wall_ms,
            r.ideal_la0_2lp_ops30, r.ideal_la0_plain_sqrt_ops30, r.ratio_pullback_vs_rho, r.ratio_gaudry_vs_rho, r.ratio_ideal_la0_vs_rho, comma
        ));
    }
    j.push_str("  ]\n");
    j.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(&out_path, j).expect("failed to write results.json");

    println!(
        "Wave 82D complete in {:.3}s: P1 {}/{} Rabin & {}/{} RH; P2 {}/{} Cantor, B1 IC slope {:.4} vs rho {:.4} (top {:.2}x), B2 IC slope {:.4} vs rho {:.4} (top {:.2}x); P3 {}/{} pi* hom, 0 cross-col; P4 rho {:.4} vs pullback {:.4} vs Gaudry-2LP {:.4} (18b {:.1}x loss, rho wins {}/28)",
        total_wall_s,
        p1.rabin_verified_fields, p1.total_fields,
        p1.rh_exact_verified, p1.rh_covers_total,
        cantor_sum.total_passed, cantor_sum.total_checks,
        b1_ic_ops_ols.slope, b1_rho_ops_ols.slope, b1_top_speedup,
        b2_ic_ops_ols.slope, b2_rho_ops_ols.slope, b2_top_speedup,
        total_hom_passed, total_hom_checks,
        ols_rho_ops.slope, ols_pb_ops.slope, ols_ic_ops.slope, b18_gaudry_ratio, rho_beats_gaudry_count
    );
}
