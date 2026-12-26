#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use prime_galois_descent_kummer::{
    generate_prime_curves, run_control_1a, run_control_1b, run_panel2, run_panel3, OlsFit,
    SeedsConfig,
};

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
            other => panic!("unexpected argument: {}", other),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty(), "missing --seeds <path>");
    assert!(!out_path.is_empty(), "missing --out <path>");

    let t_start = Instant::now();
    let seeds_src = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");
    let cfg = SeedsConfig::from_json(&seeds_src);

    let c1a_rows = run_control_1a(&cfg);
    let c1b_rows = run_control_1b(&cfg);
    let prime_curves = generate_prime_curves(&cfg);
    let p2_rows = run_panel2(&cfg, &prime_curves);
    let (p3_rows, p3_sum) = run_panel3(&cfg, &prime_curves);
    let wall_s = t_start.elapsed().as_secs_f64();

    // Panel 1 aggregates
    let c1a_hom_tot: usize = c1a_rows.iter().map(|r| r.hom_pairs).sum();
    let c1a_hom_ok: usize = c1a_rows.iter().map(|r| r.hom_exact).sum();
    let c1a_rec_tot: usize = c1a_rows.iter().map(|r| r.rec_trials).sum();
    let c1a_rec_ok: usize = c1a_rows.iter().map(|r| r.rec_exact).sum();
    let c1a_q_tot: usize = c1a_rows.iter().map(|r| r.quartic_checked).sum();
    let c1a_q_r0: usize = c1a_rows.iter().map(|r| r.quartic_roots0).sum();
    let c1a_q_r4: usize = c1a_rows.iter().map(|r| r.quartic_roots4).sum();
    let c1a_q_match: usize = c1a_rows.iter().map(|r| r.quartic_delta2_matches).sum();

    let c1b_hom_tot: usize = c1b_rows.iter().map(|r| r.hom_pairs).sum();
    let c1b_hom_ok: usize = c1b_rows.iter().map(|r| r.hom_exact).sum();
    let c1b_rec_tot: usize = c1b_rows.iter().map(|r| r.rec_trials).sum();
    let c1b_rec_ok: usize = c1b_rows.iter().map(|r| r.rec_exact).sum();
    let c1b_a3_nt: usize = c1b_rows.iter().filter(|r| r.a3_engine_nontrivial).count();

    // Panel 2 aggregates
    let p2_irred: usize = p2_rows.iter().filter(|r| r.f_irreducible).count();
    let p2a_pts: usize = p2_rows.iter().map(|r| r.p2a_points).sum();
    let p2a_norm: usize = p2_rows.iter().map(|r| r.p2a_norm_exact).sum();
    let p2a_chi_one: usize = p2_rows.iter().map(|r| r.p2a_chi_l2_one).sum();
    let p2a_max_ent: f64 = p2_rows
        .iter()
        .map(|r| r.p2a_entropy_bits)
        .fold(0.0f64, f64::max);
    let p2a_max_mi: f64 = p2_rows
        .iter()
        .map(|r| r.p2a_mi_bits)
        .fold(0.0f64, f64::max);
    let p2b_nontrivial_curves: usize = p2_rows
        .iter()
        .filter(|r| r.a3_nontrivial_factors > 0)
        .count();
    let p2b_pts: usize = p2_rows.iter().map(|r| r.p2b_points).sum();
    let p2b_one: usize = p2_rows.iter().map(|r| r.p2b_all_factors_one).sum();

    // Emit clean deterministic JSON
    let mut j = String::with_capacity(64 * 1024);
    j.push_str("{\n");
    j.push_str("  \"study_id\": \"PRIME-GALOIS-DESCENT-KUMMER-ANNIHILATION-20261225\",\n");
    j.push_str("  \"experiment_id\": \"EXP-PGDK-001\",\n");
    j.push_str(&format!("  \"wall_s\": {:.6},\n", wall_s));

    j.push_str("  \"panel1_summary\": {\n");
    j.push_str(&format!("    \"c1a_curves\": {},\n", c1a_rows.len()));
    j.push_str(&format!("    \"c1a_hom_pairs\": {},\n", c1a_hom_tot));
    j.push_str(&format!("    \"c1a_hom_exact\": {},\n", c1a_hom_ok));
    j.push_str(&format!("    \"c1a_rec_trials\": {},\n", c1a_rec_tot));
    j.push_str(&format!("    \"c1a_rec_exact\": {},\n", c1a_rec_ok));
    j.push_str(&format!("    \"c1a_quartic_checked\": {},\n", c1a_q_tot));
    j.push_str(&format!("    \"c1a_quartic_roots0\": {},\n", c1a_q_r0));
    j.push_str(&format!("    \"c1a_quartic_roots4\": {},\n", c1a_q_r4));
    j.push_str(&format!("    \"c1a_quartic_delta2_matches\": {},\n", c1a_q_match));
    j.push_str(&format!("    \"c1b_curves\": {},\n", c1b_rows.len()));
    j.push_str(&format!("    \"c1b_hom_pairs\": {},\n", c1b_hom_tot));
    j.push_str(&format!("    \"c1b_hom_exact\": {},\n", c1b_hom_ok));
    j.push_str(&format!("    \"c1b_rec_trials\": {},\n", c1b_rec_tot));
    j.push_str(&format!("    \"c1b_rec_exact\": {},\n", c1b_rec_ok));
    j.push_str(&format!("    \"c1b_a3_engine_nontrivial_curves\": {}\n", c1b_a3_nt));
    j.push_str("  },\n");

    j.push_str("  \"panel2_summary\": {\n");
    j.push_str(&format!("    \"total_curves\": {},\n", p2_rows.len()));
    j.push_str(&format!("    \"irreducible_cubic_curves\": {},\n", p2_irred));
    j.push_str(&format!("    \"p2a_total_points\": {},\n", p2a_pts));
    j.push_str(&format!("    \"p2a_norm_exact\": {},\n", p2a_norm));
    j.push_str(&format!("    \"p2a_chi_l2_one\": {},\n", p2a_chi_one));
    j.push_str(&format!("    \"p2a_max_entropy_bits\": {:.6},\n", p2a_max_ent));
    j.push_str(&format!("    \"p2a_max_mi_bits\": {:.6},\n", p2a_max_mi));
    j.push_str(&format!("    \"p2b_nontrivial_a3_curves\": {},\n", p2b_nontrivial_curves));
    j.push_str(&format!("    \"p2b_total_points\": {},\n", p2b_pts));
    j.push_str(&format!("    \"p2b_all_factors_one\": {}\n", p2b_one));
    j.push_str("  },\n");

    j.push_str("  \"panel3_summary\": {\n");
    j.push_str(&format!("    \"total_curves\": {},\n", p3_sum.total_curves));
    j.push_str(&format!("    \"total_points\": {},\n", p3_sum.total_points));
    j.push_str(&format!("    \"total_hom_pairs\": {},\n", p3_sum.total_hom_pairs));
    j.push_str(&format!("    \"total_hom_failures\": {},\n", p3_sum.total_hom_failures));
    j.push_str(&format!("    \"mean_hom_fail_rate\": {:.6},\n", p3_sum.mean_hom_fail_rate));
    j.push_str(&format!("    \"r3_curves_audited\": {},\n", p3_sum.r3_curves_audited));
    j.push_str(&format!("    \"r3_mean_hom_fail_rate\": {:.6},\n", p3_sum.r3_mean_hom_fail_rate));
    j.push_str(&format!("    \"mean_entropy_ratio\": {:.6},\n", p3_sum.mean_entropy_ratio));
    j.push_str(&format!("    \"pooled_pearson_z\": {:.6},\n", p3_sum.pooled_pearson_z));
    j.push_str(&format!("    \"pooled_mi_z\": {:.6},\n", p3_sum.pooled_mi_z));
    j.push_str(&format!("    \"pooled_fwht_z\": {:.6},\n", p3_sum.pooled_fwht_z));
    j.push_str(&format!("    \"max_abs_corr_z\": {:.6},\n", p3_sum.max_abs_corr_z));
    j.push_str(&format!("    \"total_quartic_checked\": {},\n", p3_sum.total_quartic_checked));
    j.push_str(&format!("    \"total_quartic_unique\": {},\n", p3_sum.total_quartic_unique));
    j.push_str(&format!("    \"nonsq_quartics_exact\": {},\n", p3_sum.nonsq_quartics_exact));
    j.push_str(&format!("    \"total_rel_probes\": {},\n", p3_sum.total_rel_probes));
    j.push_str(&format!("    \"total_rel_hits_tor\": {},\n", p3_sum.total_rel_hits_tor));
    j.push_str(&format!("    \"total_rel_hits_smooth\": {},\n", p3_sum.total_rel_hits_smooth));
    j.push_str(&format!("    \"total_rel_hits_rand\": {},\n", p3_sum.total_rel_hits_rand));
    j.push_str(&format!("    \"rel_tor_over_rand\": {:.6},\n", p3_sum.rel_tor_over_rand));
    j.push_str(&format!("    \"rel_smooth_over_rand\": {:.6},\n", p3_sum.rel_smooth_over_rand));
    j.push_str(&format!("    \"rel_tor_z\": {:.6},\n", p3_sum.rel_tor_z));
    j.push_str(&format!("    \"rel_smooth_z\": {:.6},\n", p3_sum.rel_smooth_z));
    j.push_str(&format!("    \"total_e2e_targets\": {},\n", p3_sum.total_e2e_targets));
    j.push_str(&format!("    \"total_rho_verified\": {},\n", p3_sum.total_rho_verified));
    j.push_str(&format!("    \"total_ic_tor_verified\": {},\n", p3_sum.total_ic_tor_verified));
    j.push_str(&format!("    \"total_ic_rand_verified\": {},\n", p3_sum.total_ic_rand_verified));
    j.push_str(&format!("    \"rho_beats_ic_tor_curves\": {},\n", p3_sum.rho_beats_ic_tor_curves));
    j.push_str(&format!("    \"max_rho_peak_bytes\": {},\n", p3_sum.max_rho_peak_bytes));
    j.push_str(&format!("    \"rho_ols\": {},\n", fmt_ols(&p3_sum.rho_ols)));
    j.push_str(&format!("    \"ic_tor_ols\": {},\n", fmt_ols(&p3_sum.ic_tor_ols)));
    j.push_str(&format!("    \"ic_rand_ols\": {},\n", fmt_ols(&p3_sum.ic_rand_ols)));
    j.push_str(&format!("    \"ratio_20b_ic_tor_over_rho\": {:.6},\n", p3_sum.ratio_20b_ic_tor_over_rho));
    j.push_str(&format!("    \"ratio_20b_ic_rand_over_rho\": {:.6}\n", p3_sum.ratio_20b_ic_rand_over_rho));
    j.push_str("  },\n");

    // Per-curve arrays
    j.push_str("  \"control1a_rows\": [\n");
    for (idx, r) in c1a_rows.iter().enumerate() {
        let comma = if idx + 1 < c1a_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"order\": {}, \"hom_pairs\": {}, \"hom_exact\": {}, \"rec_trials\": {}, \"rec_exact\": {}, \"quartic_checked\": {}, \"quartic_roots0\": {}, \"quartic_roots4\": {}, \"quartic_delta2_matches\": {}}}{}\n",
            r.bits, r.p, r.a, r.b, r.order, r.hom_pairs, r.hom_exact, r.rec_trials, r.rec_exact,
            r.quartic_checked, r.quartic_roots0, r.quartic_roots4, r.quartic_delta2_matches, comma
        ));
    }
    j.push_str("  ],\n");

    j.push_str("  \"control1b_rows\": [\n");
    for (idx, r) in c1b_rows.iter().enumerate() {
        let comma = if idx + 1 < c1b_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"order\": {}, \"hom_pairs\": {}, \"hom_exact\": {}, \"rec_trials\": {}, \"rec_exact\": {}, \"a3_engine_nontrivial\": {}}}{}\n",
            r.bits, r.p, r.a, r.b, r.order, r.hom_pairs, r.hom_exact, r.rec_trials, r.rec_exact,
            r.a3_engine_nontrivial, comma
        ));
    }
    j.push_str("  ],\n");

    j.push_str("  \"panel2_rows\": [\n");
    for (idx, r) in p2_rows.iter().enumerate() {
        let comma = if idx + 1 < p2_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"order\": {}, \"torus_prime\": {}, \"f_irreducible\": {}, \"p2a_points\": {}, \"p2a_norm_exact\": {}, \"p2a_chi_l2_one\": {}, \"p2a_entropy_bits\": {:.6}, \"p2a_mi_bits\": {:.6}, \"psi3_deg_pattern\": \"{}\", \"a3_nontrivial_factors\": {}, \"p2b_points\": {}, \"p2b_all_factors_one\": {}}}{}\n",
            r.bits, r.p, r.a, r.b, r.order, r.torus_prime, r.f_irreducible, r.p2a_points, r.p2a_norm_exact,
            r.p2a_chi_l2_one, r.p2a_entropy_bits, r.p2a_mi_bits, r.psi3_deg_pattern, r.a3_nontrivial_factors,
            r.p2b_points, r.p2b_all_factors_one, comma
        ));
    }
    j.push_str("  ],\n");

    j.push_str("  \"panel3_rows\": [\n");
    for (idx, r) in p3_rows.iter().enumerate() {
        let comma = if idx + 1 < p3_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"order\": {}, \"torus_prime\": {}, \"entropy_bits\": {:.6}, \"max_entropy_bits\": {:.6}, \"hom_pairs\": {}, \"hom_failures\": {}, \"hom_fail_rate\": {:.6}, \"expected_fail_rate\": {:.6}, \"r3_audited\": {}, \"r3_hom_fail_rate\": {:.6}, \"pearson_r\": {:.6}, \"mi_mod2_bits\": {:.6}, \"mi_mod2_null_mean\": {:.6}, \"fwht_peak\": {:.6}, \"fwht_null_mean\": {:.6}, \"fwht_null_std\": {:.6}, \"fwht_z\": {:.6}, \"quartic_halving_checked\": {}, \"quartic_unique_root_exact\": {}, \"nonsq_quartic_c4_qnr\": {}, \"nonsq_quartic_exact_count\": {}, \"rel_base_size\": {}, \"rel_probes\": {}, \"rel_hits_tor\": {}, \"rel_hits_smooth\": {}, \"rel_hits_rand\": {}, \"rho_ops30_mean\": {:.3}, \"rho_peak_bytes\": {}, \"ic_tor_ops30_mean\": {:.3}, \"ic_rand_ops30_mean\": {:.3}, \"e2e_verified_count\": {}, \"e2e_total_count\": {}}}{}\n",
            r.bits, r.p, r.order, r.torus_prime, r.entropy_bits, r.max_entropy_bits, r.hom_pairs,
            r.hom_failures, r.hom_fail_rate, r.expected_fail_rate, r.r3_audited, r.r3_hom_fail_rate,
            r.pearson_r, r.mi_mod2_bits, r.mi_mod2_null_mean, r.fwht_peak, r.fwht_null_mean,
            r.fwht_null_std, r.fwht_z, r.quartic_halving_checked, r.quartic_unique_root_exact,
            r.nonsq_quartic_c4_qnr, r.nonsq_quartic_exact_count, r.rel_base_size, r.rel_probes,
            r.rel_hits_tor, r.rel_hits_smooth, r.rel_hits_rand, r.rho_ops30_mean, r.rho_peak_bytes,
            r.ic_tor_ops30_mean, r.ic_rand_ops30_mean, r.e2e_verified_count, r.e2e_total_count, comma
        ));
    }
    j.push_str("  ]\n");
    j.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(&out_path, j).expect("failed to write JSON output");

    println!(
        "Wave 60B done in {:.3}s | C1A {}/{} hom, {}/{} rec | C1B {}/{} hom, {}/{} rec | P2A {}/{} chi=1 | P2B {}/{} d3=1 | P3 fail={:.4}, max|Z|={:.3}, rel_tor={:.4} (Z={:+.3}), rho_slope={:.4} vs ic_tor_slope={:.4} ({}/{} wins)",
        wall_s,
        c1a_hom_ok, c1a_hom_tot, c1a_rec_ok, c1a_rec_tot,
        c1b_hom_ok, c1b_hom_tot, c1b_rec_ok, c1b_rec_tot,
        p2a_chi_one, p2a_pts,
        p2b_one, p2b_pts,
        p3_sum.mean_hom_fail_rate, p3_sum.max_abs_corr_z,
        p3_sum.rel_tor_over_rand, p3_sum.rel_tor_z,
        p3_sum.rho_ols.slope, p3_sum.ic_tor_ols.slope,
        p3_sum.rho_beats_ic_tor_curves, p3_sum.total_curves
    );
}
