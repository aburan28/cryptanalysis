#![forbid(unsafe_code)]

use prime_bgg_tropical_bsg::bgg::run_panel1;
use prime_bgg_tropical_bsg::bsg::run_panel3;
use prime_bgg_tropical_bsg::tropical::run_panel2;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn fmt_f64(v: f64) -> String {
    if !v.is_finite() {
        "0.0".to_string()
    } else {
        format!("{v:.6}")
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path = String::from("results/measurements.json");
    let mut _seeds_path = String::from("SEEDS.json");

    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--out" if i + 1 < args.len() => {
                out_path = args[i + 1].clone();
                i += 2;
            }
            "--seeds" if i + 1 < args.len() => {
                _seeds_path = args[i + 1].clone();
                i += 2;
            }
            _ => {
                i += 1;
            }
        }
    }

    let t0 = Instant::now();

    let t_p1 = Instant::now();
    let p1 = run_panel1(480_301);
    let p1_s = t_p1.elapsed().as_secs_f64();

    let t_p2 = Instant::now();
    let p2 = run_panel2(480_302);
    let p2_s = t_p2.elapsed().as_secs_f64();

    let t_p3 = Instant::now();
    let p3 = run_panel3(480_303, 48_030_316);
    let p3_s = t_p3.elapsed().as_secs_f64();

    let total_s = t0.elapsed().as_secs_f64();

    let falsifier_triggered = p1.curve_reg_drop_count > 0
        || p2.s3_raw_mv_bezout_ratio < 0.10
        || p2.s4_raw_mv_bezout_ratio < 0.10
        || p2.s3_sym_min_mv_bezout_ratio < 0.10
        || p3.max_coord_abs_z >= 3.0
        || p3.min_coord_k_over_half_b_r13 < 0.50;

    let mut json = String::with_capacity(32 * 1024);
    json.push_str("{\n");
    json.push_str("  \"study_id\": \"PRIME-BGG-TROPICAL-BSG-20261225\",\n");
    json.push_str(&format!("  \"elapsed_s\": {},\n", fmt_f64(total_s)));
    json.push_str(&format!("  \"panel1_elapsed_s\": {},\n", fmt_f64(p1_s)));
    json.push_str(&format!("  \"panel2_elapsed_s\": {},\n", fmt_f64(p2_s)));
    json.push_str(&format!("  \"panel3_elapsed_s\": {},\n", fmt_f64(p3_s)));
    json.push_str(&format!("  \"falsifier_triggered\": {falsifier_triggered},\n"));

    // Panel 1
    json.push_str("  \"panel1\": {\n");
    json.push_str(&format!("    \"curve_count\": {},\n", p1.curve_count));
    json.push_str(&format!("    \"j0_count\": {},\n", p1.j0_count));
    json.push_str(&format!("    \"j1728_count\": {},\n", p1.j1728_count));
    json.push_str(&format!("    \"generic_count\": {},\n", p1.generic_count));
    json.push_str(&format!("    \"total_d2_checks\": {},\n", p1.total_d2_checks));
    json.push_str(&format!("    \"total_d2_zeros\": {},\n", p1.total_d2_zeros));
    json.push_str(&format!("    \"d2_zero_rate\": {},\n", fmt_f64(p1.d2_zero_rate)));
    json.push_str(&format!("    \"curve_reg_drop_count\": {},\n", p1.curve_reg_drop_count));
    json.push_str(&format!(
        "    \"betti_exact_match_count\": {},\n",
        p1.betti_exact_match_count
    ));
    json.push_str(&format!(
        "    \"planted_split_drop_count\": {},\n",
        p1.planted_split_drop_count
    ));
    json.push_str(&format!(
        "    \"planted_split_s3_reg_drop_delta\": {},\n",
        p1.planted_split_s3_reg_drop_delta
    ));
    json.push_str(&format!(
        "    \"planted_split_s4_reg_drop_delta\": {},\n",
        p1.planted_split_s4_reg_drop_delta
    ));
    json.push_str("    \"curves\": [\n");
    for (idx, r) in p1.records.iter().enumerate() {
        let comma = if idx + 1 < p1.records.len() { "," } else { "" };
        json.push_str(&format!(
            "      {{\"p\": {}, \"bits\": {}, \"j_class\": \"{}\", \"a\": {}, \"b\": {}, \"order\": {}, \"reg_s3_hyp\": {}, \"reg_s3_fb_ci\": {}, \"reg_s4_sym_hyp\": {}, \"reg_s4_sym_ci\": {}, \"reg_s4_raw_fb_ci\": {}, \"reg_null_s3_fb_ci\": {}, \"reg_null_s4_sym_ci\": {}, \"reg_null_s4_raw_fb_ci\": {}, \"reg_split_s3_fb\": {}, \"reg_split_s4_sym\": {}, \"betti_match_s3_fb\": {}, \"betti_match_s4_sym\": {}, \"betti_match_s4_raw\": {}, \"d2_checks\": {}, \"d2_zeros\": {}}}{comma}\n",
            r.p, r.bits, r.j_class, r.a, r.b, r.order, r.reg_s3_hyp, r.reg_s3_fb_ci,
            r.reg_s4_sym_hyp, r.reg_s4_sym_ci, r.reg_s4_raw_fb_ci, r.reg_null_s3_fb_ci,
            r.reg_null_s4_sym_ci, r.reg_null_s4_raw_fb_ci, r.reg_split_s3_fb,
            r.reg_split_s4_sym, r.betti_match_s3_fb, r.betti_match_s4_sym,
            r.betti_match_s4_raw, r.d2_checks, r.d2_zeros
        ));
    }
    json.push_str("    ]\n");
    json.push_str("  },\n");

    // Panel 2
    json.push_str("  \"panel2\": {\n");
    json.push_str(&format!("    \"toric_ctrl_bezout\": {},\n", p2.toric_ctrl_bezout));
    json.push_str(&format!("    \"toric_ctrl_mv_cayley\": {},\n", p2.toric_ctrl_mv_cayley));
    json.push_str(&format!("    \"toric_ctrl_mv_minkowski\": {},\n", p2.toric_ctrl_mv_minkowski));
    json.push_str(&format!("    \"toric_ctrl_mixed_cells\": {},\n", p2.toric_ctrl_mixed_cells));
    json.push_str(&format!("    \"toric_ctrl_msolve_roots\": {},\n", p2.toric_ctrl_msolve_roots));
    json.push_str(&format!(
        "    \"toric_ctrl_collapse_factor\": {},\n",
        fmt_f64(p2.toric_ctrl_collapse_factor)
    ));
    json.push_str(&format!("    \"total_cells\": {},\n", p2.total_cells));
    json.push_str(&format!(
        "    \"cayley_minkowski_exact_matches\": {},\n",
        p2.cayley_minkowski_exact_matches
    ));
    json.push_str(&format!(
        "    \"msolve_parity_ok_count\": {},\n",
        p2.msolve_parity_ok_count
    ));
    json.push_str(&format!(
        "    \"s3_raw_mv_bezout_ratio\": {},\n",
        fmt_f64(p2.s3_raw_mv_bezout_ratio)
    ));
    json.push_str(&format!(
        "    \"s4_raw_mv_bezout_ratio\": {},\n",
        fmt_f64(p2.s4_raw_mv_bezout_ratio)
    ));
    json.push_str(&format!(
        "    \"s3_sym_min_mv_bezout_ratio\": {},\n",
        fmt_f64(p2.s3_sym_min_mv_bezout_ratio)
    ));
    json.push_str("    \"polytopes\": [\n");
    for (idx, g) in p2.polytopes.iter().enumerate() {
        let comma = if idx + 1 < p2.polytopes.len() { "," } else { "" };
        json.push_str(&format!(
            "      {{\"name\": \"{}\", \"j_class\": \"{}\", \"dim\": {}, \"support_size\": {}, \"vertex_count\": {}, \"total_degree\": {}, \"normalized_vol\": {}, \"dense_simplex_vol\": {}, \"vol_ratio\": {}}}{comma}\n",
            g.name, g.j_class, g.dim, g.support_size, g.vertex_count, g.total_degree,
            g.normalized_vol, g.dense_simplex_vol, fmt_f64(g.vol_ratio)
        ));
    }
    json.push_str("    ],\n");
    json.push_str("    \"cells\": [\n");
    for (idx, c) in p2.cells.iter().enumerate() {
        let comma = if idx + 1 < p2.cells.len() { "," } else { "" };
        json.push_str(&format!(
            "      {{\"p\": {}, \"fb_size\": {}, \"j_class\": \"{}\", \"s3_raw_bezout\": {}, \"s3_raw_mv_cayley\": {}, \"s3_raw_mv_minkowski\": {}, \"s3_raw_mixed_cells\": {}, \"s3_raw_msolve_roots\": {}, \"s3_raw_d_solv_x123\": {}, \"s3_raw_peak_cells_x123\": {}, \"s3_raw_d_solv_x312\": {}, \"s3_raw_peak_cells_x312\": {}, \"s3_sym_bezout\": {}, \"s3_sym_mv_cayley\": {}, \"s3_sym_mv_minkowski\": {}, \"s3_sym_mixed_cells\": {}, \"s3_sym_msolve_roots\": {}, \"s3_sym_d_solv_e123\": {}, \"s3_sym_peak_cells_e123\": {}, \"s3_sym_d_solv_e321\": {}, \"s3_sym_peak_cells_e321\": {}, \"s4_raw_bezout\": {}, \"s4_raw_mv_cayley\": {}, \"s4_raw_mv_minkowski\": {}, \"s4_raw_mixed_cells\": {}, \"overdet_s4_parity_ok\": {}, \"overdet_sym_parity_ok\": {}}}{comma}\n",
            c.p, c.fb_size, c.j_class, c.s3_raw_bezout, c.s3_raw_mv_cayley, c.s3_raw_mv_minkowski,
            c.s3_raw_mixed_cells, c.s3_raw_msolve_roots, c.s3_raw_d_solv_x123,
            c.s3_raw_peak_cells_x123, c.s3_raw_d_solv_x312, c.s3_raw_peak_cells_x312,
            c.s3_sym_bezout, c.s3_sym_mv_cayley, c.s3_sym_mv_minkowski, c.s3_sym_mixed_cells,
            c.s3_sym_msolve_roots, c.s3_sym_d_solv_e123, c.s3_sym_peak_cells_e123,
            c.s3_sym_d_solv_e321, c.s3_sym_peak_cells_e321, c.s4_raw_bezout, c.s4_raw_mv_cayley,
            c.s4_raw_mv_minkowski, c.s4_raw_mixed_cells, c.overdet_s4_parity_ok,
            c.overdet_sym_parity_ok
        ));
    }
    json.push_str("    ]\n");
    json.push_str("  },\n");

    // Panel 3
    json.push_str("  \"panel3\": {\n");
    json.push_str(&format!("    \"curve_count\": {},\n", p3.curve_count));
    json.push_str(&format!(
        "    \"velu_certified_count\": {},\n",
        p3.velu_certified_count
    ));
    json.push_str(&format!(
        "    \"rho_verified_count\": {},\n",
        p3.rho_verified_count
    ));
    json.push_str(&format!("    \"rho_mean_s\": {},\n", fmt_f64(p3.rho_mean_s)));
    json.push_str(&format!("    \"rho_min_s\": {},\n", fmt_f64(p3.rho_min_s)));
    json.push_str(&format!("    \"rho_max_s\": {},\n", fmt_f64(p3.rho_max_s)));
    json.push_str(&format!(
        "    \"max_coord_abs_z\": {},\n",
        fmt_f64(p3.max_coord_abs_z)
    ));
    json.push_str(&format!(
        "    \"min_coord_k_over_half_b_r13\": {},\n",
        fmt_f64(p3.min_coord_k_over_half_b_r13)
    ));
    json.push_str(&format!(
        "    \"planted_ap_max_k\": {},\n",
        fmt_f64(p3.planted_ap_max_k)
    ));
    json.push_str(&format!(
        "    \"planted_ap_min_separation\": {},\n",
        fmt_f64(p3.planted_ap_min_separation)
    ));
    json.push_str(&format!(
        "    \"planted_ap_mean_separation_r13\": {},\n",
        fmt_f64(p3.planted_ap_mean_separation_r13)
    ));
    json.push_str(&format!(
        "    \"planted_ap_mean_separation_r12\": {},\n",
        fmt_f64(p3.planted_ap_mean_separation_r12)
    ));
    json.push_str(&format!(
        "    \"planted_ap_exact_formula_matches\": {},\n",
        p3.planted_ap_exact_formula_matches
    ));
    json.push_str(&format!(
        "    \"planted_ap_total_cells\": {},\n",
        p3.planted_ap_total_cells
    ));
    json.push_str("    \"aggregates\": [\n");
    for (idx, a) in p3.aggregates.iter().enumerate() {
        let comma = if idx + 1 < p3.aggregates.len() { "," } else { "" };
        json.push_str(&format!(
            "      {{\"family\": \"{}\", \"regime\": \"{}\", \"cells\": {}, \"mean_k_over_half_b\": {}, \"mean_doubling_k\": {}, \"max_doubling_k\": {}, \"mean_excess_ratio\": {}, \"min_excess_ratio\": {}, \"max_excess_ratio\": {}, \"aggregate_z_vs_null\": {}}}{comma}\n",
            a.family, a.regime, a.cells, fmt_f64(a.mean_k_over_half_b),
            fmt_f64(a.mean_doubling_k), fmt_f64(a.max_doubling_k),
            fmt_f64(a.mean_excess_ratio), fmt_f64(a.min_excess_ratio),
            fmt_f64(a.max_excess_ratio), fmt_f64(a.aggregate_z_vs_null)
        ));
    }
    json.push_str("    ]\n");
    json.push_str("  }\n");
    json.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create output dir");
        }
    }
    fs::write(&out_path, json).expect("write measurements.json");

    println!(
        "PRIME-BGG-TROPICAL-BSG-20261225 DONE in {:.3}s (P1={:.3}s, P2={:.3}s, P3={:.3}s) | falsifier={}",
        total_s, p1_s, p2_s, p3_s, falsifier_triggered
    );
    println!(
        "  P1: curves={} d2_zero={}/{} reg_drops={} betti_match={}/{} split_drops={}/{}",
        p1.curve_count,
        p1.total_d2_zeros,
        p1.total_d2_checks,
        p1.curve_reg_drop_count,
        p1.betti_exact_match_count,
        p1.curve_count,
        p1.planted_split_drop_count,
        p1.curve_count
    );
    println!(
        "  P2: cells={} cayley_mink={}/{} parity={}/{} S3_ratio={:.3} S4_ratio={:.3} toric_collapse={:.1}x",
        p2.total_cells,
        p2.cayley_minkowski_exact_matches,
        p2.total_cells,
        p2.msolve_parity_ok_count,
        p2.total_cells,
        p2.s3_raw_mv_bezout_ratio,
        p2.s4_raw_mv_bezout_ratio,
        p2.toric_ctrl_collapse_factor
    );
    println!(
        "  P3: curves={} velu={}/{} rho={}/{} mean_S={:.4} max_coord_|Z|={:.3} ap_max_K={:.4} ap_min_sep={:.1}x",
        p3.curve_count,
        p3.velu_certified_count,
        p3.curve_count,
        p3.rho_verified_count,
        p3.curve_count,
        p3.rho_mean_s,
        p3.max_coord_abs_z,
        p3.planted_ap_max_k,
        p3.planted_ap_min_separation
    );
}
