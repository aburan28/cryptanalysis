#![forbid(unsafe_code)]

use prime_char_tensor::{
    generate_panel1_curves, generate_panel2_curves, run_panel1, run_panel2, Panel1Summary,
    Panel2Summary, SeedManifest,
};
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn fmt_f64(v: f64) -> String {
    if v.is_finite() {
        format!("{v:.8}")
    } else {
        "0.0".to_string()
    }
}

fn serialize_results_json(
    wall_s: f64,
    p1: &Panel1Summary,
    p2: &Panel2Summary,
) -> String {
    let mut s = String::with_capacity(262_144);
    s.push_str("{\n");
    s.push_str("  \"study_id\": \"PRIME-CHARACTER-TENSOR-RANK-20261225\",\n");
    s.push_str(&format!("  \"wall_s\": {},\n", fmt_f64(wall_s)));

    // Panel 1 summary
    s.push_str("  \"panel1_summary\": {\n");
    s.push_str(&format!("    \"total_curves\": {},\n", p1.total_curves));
    s.push_str(&format!(
        "    \"total_kloosterman_sums\": {},\n",
        p1.total_kloosterman_sums
    ));
    s.push_str(&format!(
        "    \"max_kloosterman_norm\": {},\n",
        fmt_f64(p1.max_kloosterman_norm)
    ));
    s.push_str(&format!(
        "    \"kloosterman_slope_loglog\": {},\n",
        fmt_f64(p1.kloosterman_slope_loglog)
    ));
    s.push_str(&format!(
        "    \"c_geom_mean_ratio\": {},\n",
        fmt_f64(p1.c_geom_mean_ratio)
    ));
    s.push_str(&format!(
        "    \"d_geom_mean_ratio\": {},\n",
        fmt_f64(p1.d_geom_mean_ratio)
    ));
    s.push_str(&format!(
        "    \"c_max_over_sqrt_ln_n\": {},\n",
        fmt_f64(p1.c_max_over_sqrt_ln_n)
    ));
    s.push_str(&format!(
        "    \"d_max_over_sqrt_ln_n\": {},\n",
        fmt_f64(p1.d_max_over_sqrt_ln_n)
    ));
    s.push_str(&format!(
        "    \"max_fft_crosscheck_err\": {:.12e},\n",
        p1.max_fft_crosscheck_err
    ));
    s.push_str(&format!(
        "    \"max_parseval_rel_err\": {:.12e},\n",
        p1.max_parseval_rel_err
    ));
    s.push_str(&format!(
        "    \"min_mul_coherence_ratio\": {},\n",
        fmt_f64(p1.min_mul_coherence_ratio)
    ));
    s.push_str(&format!(
        "    \"max_mul_coherence_err\": {:.12e},\n",
        p1.max_mul_coherence_err
    ));
    s.push_str(&format!(
        "    \"min_mul_z_score\": {}\n",
        fmt_f64(p1.min_mul_z_score)
    ));
    s.push_str("  },\n");

    // Panel 1 rows
    s.push_str("  \"panel1_rows\": [\n");
    for (idx, r) in p1.rows.iter().enumerate() {
        let comma = if idx + 1 == p1.rows.len() { "" } else { "," };
        s.push_str(&format!(
            "    {{\"curve_id\":\"{}\",\"family\":\"{}\",\"bits\":{},\"p\":{},\"a\":{},\"b\":{},\"full_order\":{},\"cofactor\":{},\"subgroup_order\":{},\"kloosterman_max_norm\":{},\"kloosterman_mean_norm\":{},\"kloosterman_x_max_norm\":{},\"kloosterman_y_max_norm\":{},\"kloosterman_mixed_max_norm\":{},\"c_max_norm\":{},\"c_null_mean_norm\":{},\"c_ratio_to_null\":{},\"c_parseval_rel_err\":{:.6e},\"c_fft_crosscheck_max_err\":{:.6e},\"d_max_norm\":{},\"d_null_mean_norm\":{},\"d_ratio_to_null\":{},\"d_parseval_rel_err\":{:.6e},\"mul_primitive_root\":{},\"mul_peak_freq\":{},\"mul_expected_freq\":{},\"mul_full_abs\":{},\"mul_full_coherence_ratio\":{},\"mul_punctured_abs\":{},\"mul_punctured_norm\":{},\"mul_null_mean_norm\":{},\"mul_z_score\":{}}}{}\n",
            r.curve_id,
            r.family,
            r.bits,
            r.p,
            r.a,
            r.b,
            r.full_order,
            r.cofactor,
            r.subgroup_order,
            fmt_f64(r.kloosterman_max_norm),
            fmt_f64(r.kloosterman_mean_norm),
            fmt_f64(r.kloosterman_x_max_norm),
            fmt_f64(r.kloosterman_y_max_norm),
            fmt_f64(r.kloosterman_mixed_max_norm),
            fmt_f64(r.c_max_norm),
            fmt_f64(r.c_null_mean_norm),
            fmt_f64(r.c_ratio_to_null),
            r.c_parseval_rel_err,
            r.c_fft_crosscheck_max_err,
            fmt_f64(r.d_max_norm),
            fmt_f64(r.d_null_mean_norm),
            fmt_f64(r.d_ratio_to_null),
            r.d_parseval_rel_err,
            r.mul_primitive_root,
            r.mul_peak_freq,
            r.mul_expected_freq,
            fmt_f64(r.mul_full_abs),
            fmt_f64(r.mul_full_coherence_ratio),
            fmt_f64(r.mul_punctured_abs),
            fmt_f64(r.mul_punctured_norm),
            fmt_f64(r.mul_null_mean_norm),
            fmt_f64(r.mul_z_score),
            comma
        ));
    }
    s.push_str("  ],\n");

    // Panel 2 summary
    s.push_str("  \"panel2_summary\": {\n");
    s.push_str(&format!("    \"total_tensor_cells\": {},\n", p2.cells.len()));
    s.push_str(&format!(
        "    \"planted_ap_cells\": {},\n",
        p2.planted_ap_cells
    ));
    s.push_str(&format!(
        "    \"planted_ap_max_comm_rank\": {},\n",
        p2.planted_ap_max_comm_rank
    ));
    s.push_str(&format!(
        "    \"planted_ap_all_flatten_eq_b_minus_1\": {},\n",
        p2.planted_ap_all_flatten_eq_b_minus_1
    ));
    s.push_str(&format!(
        "    \"elliptic_homog_all_slice_injective\": {},\n",
        p2.elliptic_homog_all_slice_injective
    ));
    s.push_str(&format!(
        "    \"dense_natural_mean_strassen_over_flat\": {},\n",
        fmt_f64(p2.dense_natural_mean_strassen_over_flat)
    ));
    s.push_str(&format!(
        "    \"dense_natural_mean_strassen_over_null\": {},\n",
        fmt_f64(p2.dense_natural_mean_strassen_over_null)
    ));
    s.push_str(&format!(
        "    \"dense_natural_mean_nnz_over_expected\": {},\n",
        fmt_f64(p2.dense_natural_mean_nnz_over_expected)
    ));
    s.push_str(&format!(
        "    \"dense_ap_vs_random_top1_ratio\": {},\n",
        fmt_f64(p2.dense_ap_vs_random_top1_ratio)
    ));
    s.push_str(&format!(
        "    \"total_rho_solves\": {},\n",
        p2.total_rho_solves
    ));
    s.push_str(&format!(
        "    \"total_rho_verified\": {},\n",
        p2.total_rho_verified
    ));
    s.push_str(&format!(
        "    \"overall_mean_s_rho\": {}\n",
        fmt_f64(p2.overall_mean_s_rho)
    ));
    s.push_str("  },\n");

    // Panel 2 Rho summary by bits
    s.push_str("  \"rho_by_bits\": [\n");
    for (idx, r) in p2.rho_by_bits.iter().enumerate() {
        let comma = if idx + 1 == p2.rho_by_bits.len() { "" } else { "," };
        s.push_str(&format!(
            "    {{\"bits\":{},\"solves\":{},\"verified\":{},\"mean_ops\":{},\"mean_s_rho\":{},\"mean_restarts\":{},\"b_target_n_third\":{},\"mitm_s_tensor_n_sixth\":{},\"homog_b_sqrt_n\":{}}}{}\n",
            r.bits,
            r.solves,
            r.verified,
            fmt_f64(r.mean_ops),
            fmt_f64(r.mean_s_rho),
            fmt_f64(r.mean_restarts),
            fmt_f64(r.b_target_n_third),
            fmt_f64(r.mitm_s_tensor_n_sixth),
            fmt_f64(r.homog_b_sqrt_n),
            comma
        ));
    }
    s.push_str("  ],\n");

    // Panel 2 cells
    s.push_str("  \"panel2_cells\": [\n");
    for (idx, c) in p2.cells.iter().enumerate() {
        let comma = if idx + 1 == p2.cells.len() { "" } else { "," };
        let m = &c.metrics;
        s.push_str(&format!(
            "    {{\"curve_id\":\"{}\",\"curve_family\":\"{}\",\"bits\":{},\"p\":{},\"n\":{},\"b_dim\":{},\"fb_family\":\"{}\",\"tensor_kind\":\"{}\",\"expected_nnz\":{},\"nnz\":{},\"rank_fp_m1\":{},\"rank_fp_m2\":{},\"rank_fp_m3\":{},\"rank_f2_m1\":{},\"rank_f2_m2\":{},\"rank_f2_m3\":{},\"max_single_slice_rank_fp\":{},\"slice_injectivity_exact\":{},\"max_comb_slice_rank_fp\":{},\"strassen_best_r\":{},\"strassen_best_comm_rank\":{},\"strassen_lower_bound\":{},\"gram_num_rank\":{},\"gram_top1_energy\":{},\"gram_eff_rank\":{},\"null_mean_rank_fp_m1\":{},\"null_mean_strassen_lb\":{},\"null_mean_comm_rank\":{},\"null_mean_gram_top1\":{},\"null_mean_gram_eff_rank\":{}}}{}\n",
            c.curve_id,
            c.curve_family,
            c.bits,
            c.p,
            c.n,
            c.b_dim,
            c.fb_family,
            c.tensor_kind,
            fmt_f64(c.expected_nnz),
            m.nnz,
            m.rank_fp_m1,
            m.rank_fp_m2,
            m.rank_fp_m3,
            m.rank_f2_m1,
            m.rank_f2_m2,
            m.rank_f2_m3,
            m.max_single_slice_rank_fp,
            m.slice_injectivity_exact,
            m.max_comb_slice_rank_fp,
            m.strassen_best_r,
            m.strassen_best_comm_rank,
            m.strassen_lower_bound,
            m.gram_num_rank,
            fmt_f64(m.gram_top1_energy),
            fmt_f64(m.gram_eff_rank),
            fmt_f64(c.null_mean_rank_fp_m1),
            fmt_f64(c.null_mean_strassen_lb),
            fmt_f64(c.null_mean_comm_rank),
            fmt_f64(c.null_mean_gram_top1),
            fmt_f64(c.null_mean_gram_eff_rank),
            comma
        ));
    }
    s.push_str("  ]\n");
    s.push_str("}\n");
    s
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = "SEEDS.json".to_string();
    let mut out_path = "out/results.json".to_string();
    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" if i + 1 < args.len() => {
                seeds_path = args[i + 1].clone();
                i += 2;
            }
            "--out" if i + 1 < args.len() => {
                out_path = args[i + 1].clone();
                i += 2;
            }
            other => {
                eprintln!("Unknown argument: {other}");
                std::process::exit(2);
            }
        }
    }

    let raw_seeds = fs::read_to_string(&seeds_path).unwrap_or_else(|e| {
        eprintln!("Failed to read seeds {seeds_path}: {e}");
        std::process::exit(1);
    });
    let seeds = SeedManifest::parse_json(&raw_seeds).unwrap_or_else(|e| {
        eprintln!("Failed to parse seeds: {e}");
        std::process::exit(1);
    });

    let t0 = Instant::now();
    let p1_curves = generate_panel1_curves(&seeds);
    let p1 = run_panel1(&seeds, &p1_curves);
    let p2_curves = generate_panel2_curves(&seeds);
    let p2 = run_panel2(&seeds, &p2_curves, &p1_curves);
    let wall_s = t0.elapsed().as_secs_f64();

    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create output dir");
        }
    }
    let json = serialize_results_json(wall_s, &p1, &p2);
    fs::write(&out_path, json).expect("write results.json");

    println!(
        "DONE wall_s={:.3} | P1 curves={} kl_max={:.4} kl_slope={:.4} c_ratio={:.4} d_ratio={:.4} mul_min_coh={:.6} mul_min_z={:.1} fft_err={:.2e} | P2 cells={} ap_max_comm={} inj={} strassen/flat={:.3} strassen/null={:.3} rho={}/{} S_rho={:.3}",
        wall_s,
        p1.total_curves,
        p1.max_kloosterman_norm,
        p1.kloosterman_slope_loglog,
        p1.c_geom_mean_ratio,
        p1.d_geom_mean_ratio,
        p1.min_mul_coherence_ratio,
        p1.min_mul_z_score,
        p1.max_fft_crosscheck_err,
        p2.cells.len(),
        p2.planted_ap_max_comm_rank,
        p2.elliptic_homog_all_slice_injective,
        p2.dense_natural_mean_strassen_over_flat,
        p2.dense_natural_mean_strassen_over_null,
        p2.total_rho_verified,
        p2.total_rho_solves,
        p2.overall_mean_s_rho
    );
}
