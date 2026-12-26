#![forbid(unsafe_code)]

//! CLI entry point for Wave 58B (`BIN-PRIME-NONLINEAR-QSP-CORRESP-20261225`).
//! Usage: `bin_prime_nonlinear_qsp_corresp --seeds <SEEDS.json> --out <results.json>`

use std::fmt::Write as _;
use std::path::Path;
use std::time::Instant;

use bin_prime_nonlinear_qsp_corresp::panels::{
    run_panel1, run_panel2a, run_panel2b, run_panel3, SeedsConfig,
};

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let mut seeds_path = None;
    let mut out_path = None;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = Some(args[i].clone());
            }
            "--out" => {
                i += 1;
                out_path = Some(args[i].clone());
            }
            other => panic!("unknown argument: {other}"),
        }
        i += 1;
    }
    let seeds_path = seeds_path.expect("missing --seeds");
    let out_path = out_path.expect("missing --out");
    let t_start = Instant::now();

    let seeds_txt = std::fs::read_to_string(&seeds_path).expect("read SEEDS.json");
    let cfg = SeedsConfig::from_json_str(&seeds_txt);

    let p1 = run_panel1(&cfg);
    let p2a = run_panel2a(&cfg);
    let p2b = run_panel2b(&cfg);
    let p3 = run_panel3(&cfg);
    let wall_s = t_start.elapsed().as_secs_f64();

    // Compute headline summaries
    let p1_all_parity = p1.iter().all(|r| r.parity_matches == r.targets_tested && r.beta == 0.0);
    let p1_min_collapse = p1.iter().map(|r| r.cell_collapse_ratio).fold(f64::INFINITY, f64::min);

    let p2a_artin_count = p2a.iter().filter(|r| r.artin_primitive).count();
    let p2a_all_verified = p2a.iter().all(|r| r.exact_product_verified);
    let p2a_window_below_075: usize = p2a.iter().map(|r| r.hkpyy_window_divisors_below_075).sum();
    let p2a_min_beta_win = p2a.iter().map(|r| r.min_beta_hkpyy_window).fold(f64::INFINITY, f64::min);
    let p2a_min_hkpyy_exp = p2a.iter().map(|r| r.hkpyy_cost_exp_beta075).fold(f64::INFINITY, f64::min);
    let p2a_min_best_f2_exp = p2a.iter().map(|r| r.hkpyy_cost_exp_best_f2_div).fold(f64::INFINITY, f64::min);
    let n131_row = p2a.iter().find(|r| r.n == 131).expect("n=131 row");

    let p2b_all_bounds = p2b.family_rows.iter().all(|r| r.bound_holds)
        && p2b.root_audit_rows.iter().all(|r| r.all_obey_root_ceiling);
    let p2b_mean_abs_z_m2 = p2b.family_rows.iter().map(|r| r.m2_z.abs()).sum::<f64>()
        / (p2b.family_rows.len() as f64);
    let p2b_mean_abs_z_m3 = p2b.family_rows.iter().map(|r| r.m3_z.abs()).sum::<f64>()
        / (p2b.family_rows.len() as f64);
    // Per-family pooled mean |Z|
    let fam_names = [
        "trace_power",
        "sparse_nonlinear_qsp",
        "dickson_chebyshev",
        "rational_correspondence",
        "elliptic_correspondence",
    ];
    let mut p2b_max_fam_mean_z = 0.0f64;
    let mut p2b_fam_summary = Vec::new();
    for fname in fam_names {
        let sub: Vec<_> = p2b.family_rows.iter().filter(|r| r.family == fname).collect();
        let mz2 = sub.iter().map(|r| r.m2_z.abs()).sum::<f64>() / (sub.len() as f64);
        let mz3 = sub.iter().map(|r| r.m3_z.abs()).sum::<f64>() / (sub.len() as f64);
        p2b_max_fam_mean_z = p2b_max_fam_mean_z.max(mz2).max(mz3);
        p2b_fam_summary.push((fname, mz2, mz3));
    }
    // Check msolve blowup on Panel 2B (n=11 and n=13): non-linearized & correspondence strictly worse than linearized
    let mut p2b_msolve_all_blowup = true;
    for &n in &cfg.p2b_msolve_primes {
        let lin = p2b.msolve_rows.iter().find(|r| r.n == n && r.encoding == "linearized_subspace").unwrap();
        for other in p2b.msolve_rows.iter().filter(|r| r.n == n && r.encoding != "linearized_subspace") {
            let worse = other.censored
                || other.peak_cells > lin.peak_cells
                || other.d_f4 > lin.d_f4
                || other.wall_ms > lin.wall_ms * 1.2;
            if !worse {
                p2b_msolve_all_blowup = false;
            }
        }
    }

    let p3_total_curves = p3.curve_rows.len();
    let p3_all_vanish_eq = p3.curve_rows.iter().all(|r| r.all_vanishing_deg_eq_size);
    let p3_total_rho: usize = p3.curve_rows.iter().map(|r| r.rho_solves).sum();
    let p3_verified_rho: usize = p3.curve_rows.iter().map(|r| r.rho_verified).sum();
    let p3_mean_rho_s = p3.curve_rows.iter().map(|r| r.rho_s_over_sqrt_n).sum::<f64>()
        / (p3_total_curves as f64);
    let p3_fam_names = [
        "power_residue",
        "dickson_chebyshev",
        "rational_image",
        "isogeny_pullback",
        "x_interval",
    ];
    let mut p3_fam_summary = Vec::new();
    let mut p3_max_fam_mean_z = 0.0f64;
    for fname in p3_fam_names {
        let mut s2 = 0.0f64;
        let mut s3 = 0.0f64;
        for row in &p3.curve_rows {
            s2 += row.family_z_m2.iter().find(|x| x.0 == fname).unwrap().1.abs();
            s3 += row.family_z_m3.iter().find(|x| x.0 == fname).unwrap().1.abs();
        }
        let mz2 = s2 / (p3_total_curves as f64);
        let mz3 = s3 / (p3_total_curves as f64);
        p3_max_fam_mean_z = p3_max_fam_mean_z.max(mz2).max(mz3);
        p3_fam_summary.push((fname, mz2, mz3));
    }
    let b4_cells = p3.msolve_rows.iter().find(|r| r.label == "fp_s3_vanishing_B4").unwrap().peak_cells.max(1);
    let b12_row = p3.msolve_rows.iter().find(|r| r.label == "fp_s3_vanishing_B12").unwrap();
    let p3_msolve_blowup_ratio = if b12_row.censored {
        1000.0
    } else {
        (b12_row.peak_cells as f64) / (b4_cells as f64)
    };

    // Serialize JSON cleanly (zero dependencies)
    let mut out = String::with_capacity(64 * 1024);
    out.push_str("{\n");
    let _ = writeln!(out, "  \"study_id\": \"BIN-PRIME-NONLINEAR-QSP-CORRESP-20261225\",");
    let _ = writeln!(out, "  \"transfers_to_prime_field_fp\": false,");
    let _ = writeln!(out, "  \"wall_s\": {:.4},", wall_s);

    // Panel 1 summary & rows
    out.push_str("  \"panel1_summary\": {\n");
    let _ = writeln!(out, "    \"degrees_audited\": {},", p1.len());
    let _ = writeln!(out, "    \"all_beta_zero_and_exact_parity\": {},", p1_all_parity);
    let _ = writeln!(out, "    \"min_cell_collapse_ratio\": {:.2}", p1_min_collapse);
    out.push_str("  },\n");
    out.push_str("  \"panel1_rows\": [\n");
    for (idx, r) in p1.iter().enumerate() {
        let comma = if idx + 1 < p1.len() { "," } else { "" };
        let _ = writeln!(
            out,
            "    {{\"n\": {}, \"k\": {}, \"roots_count\": {}, \"expected_roots\": {}, \"deg2_lambda\": {}, \"beta\": {:.4}, \"add_closed\": {}, \"mul_closed\": {}, \"targets_tested\": {}, \"parity_matches\": {}, \"true_subfield_d_f4\": {}, \"true_subfield_peak_cells\": {}, \"true_subfield_wall_ms\": {:.3}, \"random_subspace_d_f4\": {}, \"random_subspace_peak_cells\": {}, \"random_subspace_wall_ms\": {:.3}, \"random_subspace_censored\": {}, \"cell_collapse_ratio\": {:.2}}}{comma}",
            r.n, r.k, r.roots_count, r.expected_roots, r.deg2_lambda, r.beta,
            r.add_closed, r.mul_closed, r.targets_tested, r.parity_matches,
            r.true_subfield_d_f4, r.true_subfield_peak_cells, r.true_subfield_wall_ms,
            r.random_subspace_d_f4, r.random_subspace_peak_cells, r.random_subspace_wall_ms,
            r.random_subspace_censored, r.cell_collapse_ratio
        );
    }
    out.push_str("  ],\n");

    // Panel 2A summary & rows
    out.push_str("  \"panel2a_summary\": {\n");
    let _ = writeln!(out, "    \"primes_audited\": {},", p2a.len());
    let _ = writeln!(out, "    \"artin_primitive_count\": {},", p2a_artin_count);
    let _ = writeln!(out, "    \"all_factorizations_verified\": {},", p2a_all_verified);
    let _ = writeln!(out, "    \"hkpyy_window_divisors_below_075\": {},", p2a_window_below_075);
    let _ = writeln!(out, "    \"min_beta_hkpyy_window\": {:.4},", p2a_min_beta_win);
    let _ = writeln!(out, "    \"min_hkpyy_cost_exp_beta075\": {:.4},", p2a_min_hkpyy_exp);
    let _ = writeln!(out, "    \"min_hkpyy_cost_exp_best_f2_div\": {:.4},", p2a_min_best_f2_exp);
    let _ = writeln!(out, "    \"n131_hkpyy_bits\": {:.2},", n131_row.hkpyy_cost_bits_beta075);
    let _ = writeln!(out, "    \"n131_rho_bits\": {:.2}", n131_row.rho_cost_bits);
    out.push_str("  },\n");
    out.push_str("  \"panel2a_rows\": [\n");
    for (idx, r) in p2a.iter().enumerate() {
        let comma = if idx + 1 < p2a.len() { "," } else { "" };
        let _ = writeln!(
            out,
            "    {{\"n\": {}, \"ord2_mod_n\": {}, \"irred_factor_count\": {}, \"artin_primitive\": {}, \"exact_product_verified\": {}, \"nontrivial_f2_divisors_total\": {}, \"hkpyy_window_divisors_below_075\": {}, \"min_beta_hkpyy_window\": {:.4}, \"min_beta_any_divisor\": {:.4}, \"min_beta_any_n0\": {}, \"min_beta_any_d\": {}, \"hkpyy_cost_exp_beta075\": {:.4}, \"hkpyy_cost_bits_beta075\": {:.2}, \"hkpyy_cost_exp_best_f2_div\": {:.4}, \"rho_cost_bits\": {:.2}}}{comma}",
            r.n, r.ord2_mod_n, r.irred_factor_count, r.artin_primitive, r.exact_product_verified,
            r.nontrivial_f2_divisors_total, r.hkpyy_window_divisors_below_075,
            r.min_beta_hkpyy_window, r.min_beta_any_divisor, r.min_beta_any_n0, r.min_beta_any_d,
            r.hkpyy_cost_exp_beta075, r.hkpyy_cost_bits_beta075, r.hkpyy_cost_exp_best_f2_div,
            r.rho_cost_bits
        );
    }
    out.push_str("  ],\n");

    // Panel 2B summary & rows
    out.push_str("  \"panel2b_summary\": {\n");
    let _ = writeln!(out, "    \"curves_audited\": {},", cfg.p2b_full_primes.len() * 2);
    let _ = writeln!(out, "    \"family_rows_count\": {},", p2b.family_rows.len());
    let _ = writeln!(out, "    \"all_root_and_corresp_bounds_hold\": {},", p2b_all_bounds);
    let _ = writeln!(out, "    \"pooled_mean_abs_z_m2\": {:.4},", p2b_mean_abs_z_m2);
    let _ = writeln!(out, "    \"pooled_mean_abs_z_m3\": {:.4},", p2b_mean_abs_z_m3);
    let _ = writeln!(out, "    \"max_family_mean_abs_z\": {:.4},", p2b_max_fam_mean_z);
    let _ = writeln!(out, "    \"msolve_all_nonlinear_corresp_blowup\": {},", p2b_msolve_all_blowup);
    out.push_str("    \"per_family_mean_abs_z\": {\n");
    for (idx, (fname, mz2, mz3)) in p2b_fam_summary.iter().enumerate() {
        let comma = if idx + 1 < p2b_fam_summary.len() { "," } else { "" };
        let _ = writeln!(out, "      \"{fname}\": {{\"m2\": {mz2:.4}, \"m3\": {mz3:.4}}}{comma}");
    }
    out.push_str("    }\n");
    out.push_str("  },\n");
    out.push_str("  \"panel2b_family_rows\": [\n");
    for (idx, r) in p2b.family_rows.iter().enumerate() {
        let comma = if idx + 1 < p2b.family_rows.len() { "," } else { "" };
        let _ = writeln!(
            out,
            "    {{\"n\": {}, \"curve_kind\": \"{}\", \"family\": \"{}\", \"set_size_v\": {}, \"valid_points_f\": {}, \"deg_alg\": {}, \"bound_holds\": {}, \"m2_hits_fam\": {}, \"m2_hits_rand\": {}, \"m2_z\": {:.4}, \"m3_hits_fam\": {}, \"m3_hits_rand\": {}, \"m3_z\": {:.4}}}{comma}",
            r.n, r.curve_kind, r.family, r.set_size_v, r.valid_points_f, r.deg_alg, r.bound_holds,
            r.m2_hits_fam, r.m2_hits_rand, r.m2_z, r.m3_hits_fam, r.m3_hits_rand, r.m3_z
        );
    }
    out.push_str("  ],\n");
    out.push_str("  \"panel2b_root_audit_rows\": [\n");
    for (idx, r) in p2b.root_audit_rows.iter().enumerate() {
        let comma = if idx + 1 < p2b.root_audit_rows.len() { "," } else { "" };
        let _ = writeln!(
            out,
            "    {{\"n\": {}, \"sparse_candidates_tested\": {}, \"max_roots_observed\": {}, \"poly_degree\": {}, \"mean_roots_observed\": {:.4}, \"all_obey_root_ceiling\": {}, \"dickson_degree\": {}, \"dickson_roots\": {}}}{comma}",
            r.n, r.sparse_candidates_tested, r.max_roots_observed, r.poly_degree,
            r.mean_roots_observed, r.all_obey_root_ceiling, r.dickson_degree, r.dickson_roots
        );
    }
    out.push_str("  ],\n");
    out.push_str("  \"panel2b_msolve_rows\": [\n");
    for (idx, r) in p2b.msolve_rows.iter().enumerate() {
        let comma = if idx + 1 < p2b.msolve_rows.len() { "," } else { "" };
        let _ = writeln!(
            out,
            "    {{\"n\": {}, \"encoding\": \"{}\", \"num_vars\": {}, \"num_eqs\": {}, \"input_max_deg\": {}, \"d_f4\": {}, \"peak_rows\": {}, \"peak_cols\": {}, \"peak_cells\": {}, \"wall_ms\": {:.3}, \"censored\": {}}}{comma}",
            r.n, r.encoding, r.num_vars, r.num_eqs, r.input_max_deg, r.d_f4,
            r.peak_rows, r.peak_cols, r.peak_cells, r.wall_ms, r.censored
        );
    }
    out.push_str("  ],\n");

    // Panel 3 summary & rows
    out.push_str("  \"panel3_summary\": {\n");
    let _ = writeln!(out, "    \"prime_order_curves_audited\": {},", p3_total_curves);
    let _ = writeln!(out, "    \"all_vanishing_deg_eq_size\": {},", p3_all_vanish_eq);
    let _ = writeln!(out, "    \"total_rho_solves\": {},", p3_total_rho);
    let _ = writeln!(out, "    \"verified_rho_solves\": {},", p3_verified_rho);
    let _ = writeln!(out, "    \"mean_rho_s_over_sqrt_n\": {:.4},", p3_mean_rho_s);
    let _ = writeln!(out, "    \"max_family_mean_abs_z\": {:.4},", p3_max_fam_mean_z);
    let _ = writeln!(out, "    \"msolve_b12_over_b4_cell_ratio\": {:.2},", p3_msolve_blowup_ratio);
    out.push_str("    \"per_family_mean_abs_z\": {\n");
    for (idx, (fname, mz2, mz3)) in p3_fam_summary.iter().enumerate() {
        let comma = if idx + 1 < p3_fam_summary.len() { "," } else { "" };
        let _ = writeln!(out, "      \"{fname}\": {{\"m2\": {mz2:.4}, \"m3\": {mz3:.4}}}{comma}");
    }
    out.push_str("    }\n");
    out.push_str("  },\n");
    out.push_str("  \"panel3_curve_rows\": [\n");
    for (idx, r) in p3.curve_rows.iter().enumerate() {
        let comma = if idx + 1 < p3.curve_rows.len() { "," } else { "" };
        let _ = writeln!(
            out,
            "    {{\"bits\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"order\": {}, \"base_size\": {}, \"all_vanishing_deg_eq_size\": {}, \"max_abs_z_m2\": {:.4}, \"max_abs_z_m3\": {:.4}, \"rho_solves\": {}, \"rho_verified\": {}, \"rho_mean_steps\": {:.2}, \"rho_s_over_sqrt_n\": {:.4}}}{comma}",
            r.bits, r.p, r.a, r.b, r.order, r.base_size, r.all_vanishing_deg_eq_size,
            r.max_abs_z_m2, r.max_abs_z_m3, r.rho_solves, r.rho_verified, r.rho_mean_steps,
            r.rho_s_over_sqrt_n
        );
    }
    out.push_str("  ],\n");
    out.push_str("  \"panel3_msolve_rows\": [\n");
    for (idx, r) in p3.msolve_rows.iter().enumerate() {
        let comma = if idx + 1 < p3.msolve_rows.len() { "," } else { "" };
        let _ = writeln!(
            out,
            "    {{\"label\": \"{}\", \"base_size\": {}, \"num_vars\": {}, \"num_eqs\": {}, \"input_max_deg\": {}, \"d_f4\": {}, \"peak_rows\": {}, \"peak_cols\": {}, \"peak_cells\": {}, \"wall_ms\": {:.3}, \"censored\": {}}}{comma}",
            r.label, r.base_size, r.num_vars, r.num_eqs, r.input_max_deg, r.d_f4,
            r.peak_rows, r.peak_cols, r.peak_cells, r.wall_ms, r.censored
        );
    }
    out.push_str("  ]\n");
    out.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        std::fs::create_dir_all(parent).expect("create output directory");
    }
    std::fs::write(&out_path, out).expect("write results.json");
    eprintln!(
        "Wave 58B complete in {:.3}s | P1 parity={} (min collapse {:.1}x) | P2A 17 primes (min beta_win {:.4}, min HKPYY exp {:.4}, n131 2^{:.1}) | P2B bounds={} (max fam |Z| {:.3}) | P3 {} curves (rho {}/{}, B12/B4 {:.1}x)",
        wall_s, p1_all_parity, p1_min_collapse, p2a_min_beta_win, p2a_min_hkpyy_exp,
        n131_row.hkpyy_cost_bits_beta075, p2b_all_bounds, p2b_max_fam_mean_z,
        p3_total_curves, p3_verified_rho, p3_total_rho, p3_msolve_blowup_ratio
    );
}
