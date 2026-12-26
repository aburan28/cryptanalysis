#![forbid(unsafe_code)]

use prime_groebner_macaulay_ec::{
    run_panel1, run_panel2, run_panel3a, run_panel3b_and_4, OlsFit, Panel3b4Config,
};
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn extract_u64(json: &str, key: &str) -> u64 {
    let needle = format!("\"{}\":", key);
    let pos = json
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key}"));
    let rest = json[pos + needle.len()..].trim_start();
    let end = rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len());
    rest[..end]
        .parse::<u64>()
        .unwrap_or_else(|e| panic!("failed parsing {key}: {e}"))
}

fn extract_u32_array(json: &str, key: &str) -> Vec<u32> {
    let needle = format!("\"{}\":", key);
    let pos = json
        .find(&needle)
        .unwrap_or_else(|| panic!("missing array key {key}"));
    let rest = &json[pos + needle.len()..];
    let lbr = rest.find('[').expect("array [");
    let rbr = rest[lbr..].find(']').expect("array ]") + lbr;
    rest[lbr + 1..rbr]
        .split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u32>().expect("u32 element"))
        .collect()
}

fn fmt_ols(o: &OlsFit) -> String {
    format!(
        "{{\"n\":{},\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"ci95_lo\":{:.6},\"ci95_hi\":{:.6}}}",
        o.n, o.slope, o.intercept, o.r2, o.ci95_lo, o.ci95_hi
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

    let seeds_json = fs::read_to_string(&seeds_path).expect("read SEEDS.json");

    let t_total = Instant::now();

    let p1_prime_seed = extract_u64(&seeds_json, "panel1_prime_gen");
    let p1_sys_seed = extract_u64(&seeds_json, "panel1_system_gen");
    let p1_bits = extract_u32_array(&seeds_json, "panel1_prime_bits");
    let p1 = run_panel1(p1_prime_seed, p1_sys_seed, &p1_bits);

    let p2_seed = extract_u64(&seeds_json, "panel2_boolean_gen");
    let p2_n_vals: Vec<usize> = extract_u32_array(&seeds_json, "n_values")
        .into_iter()
        .map(|v| v as usize)
        .collect();
    let p2_per_n = extract_u64(&seeds_json, "systems_per_n") as usize;
    let p2 = run_panel2(p2_seed, &p2_n_vals, p2_per_n);

    let p3a_c_seed = extract_u64(&seeds_json, "panel3a_small_curve_gen");
    let p3a_f_seed = extract_u64(&seeds_json, "panel3a_fb_target_gen");
    let p3a_p_min = extract_u64(&seeds_json, "p_min");
    let p3a_p_max = extract_u64(&seeds_json, "p_max");
    let p3a_b_sched: Vec<u16> = extract_u32_array(&seeds_json, "b_schedule")
        .into_iter()
        .map(|v| v as u16)
        .collect();
    let p3a = run_panel3a(p3a_c_seed, p3a_f_seed, p3a_p_min, p3a_p_max, &p3a_b_sched);

    let p3b_c_seed = extract_u64(&seeds_json, "panel3b_cold_curve_gen");
    let p3b_t_seed = extract_u64(&seeds_json, "panel3b_cold_target_gen");
    let p3b_f_seed = extract_u64(&seeds_json, "panel3b_fb_gen");
    let p4_rt_seed = extract_u64(&seeds_json, "panel4_rho_targets");
    let p4_rw_seed = extract_u64(&seeds_json, "panel4_rho_walks");
    let p3b_bits = extract_u32_array(&seeds_json, "panel3b_curve_bits");
    let p3b_targets = extract_u64(&seeds_json, "targets_per_curve") as usize;
    let p3b_m_vals = extract_u32_array(&seeds_json, "m_values");
    let p4_rho_targets = extract_u64(&seeds_json, "rho_targets_per_curve") as usize;
    let p3b4 = run_panel3b_and_4(&Panel3b4Config {
        curve_seed: p3b_c_seed,
        target_seed: p3b_t_seed,
        fb_seed: p3b_f_seed,
        rho_target_seed: p4_rt_seed,
        rho_walk_seed: p4_rw_seed,
        curve_bits: &p3b_bits,
        targets_per_curve: p3b_targets,
        m_values: &p3b_m_vals,
        rho_targets_per_curve: p4_rho_targets,
    });

    let total_wall_ms = t_total.elapsed().as_secs_f64() * 1000.0;

    // Emit clean JSON
    let mut out = String::new();
    out.push_str("{\n");
    out.push_str("  \"study_id\": \"PRIME-GROEBNER-F4-F5-MACAULAY-DEGREE-OF-REGULARITY-SEMAEV-EC-20261225\",\n");
    out.push_str("  \"experiment_id\": \"EXP-PGRB-001\",\n");
    out.push_str(&format!("  \"total_wall_ms\": {:.3},\n", total_wall_ms));

    // Panel 1
    out.push_str("  \"panel1_summary\": {\n");
    out.push_str(&format!("    \"total_systems\": {},\n", p1.total_systems));
    out.push_str(&format!("    \"verified_systems\": {},\n", p1.verified_systems));
    out.push_str(&format!("    \"total_primes\": {},\n", p1.total_primes));
    out.push_str(&format!("    \"two_var_count\": {},\n", p1.two_var_count));
    out.push_str(&format!("    \"three_var_count\": {},\n", p1.three_var_count));
    out.push_str(&format!("    \"max_dreg\": {},\n", p1.max_dreg));
    out.push_str(&format!(
        "    \"ols_sparse_fmuls_vs_p\": {},\n",
        fmt_ols(&p1.ols_sparse_fmuls_vs_p)
    ));
    out.push_str(&format!(
        "    \"ols_ops30_vs_p\": {}\n",
        fmt_ols(&p1.ols_ops30_vs_p)
    ));
    out.push_str("  },\n");

    out.push_str("  \"panel1_records\": [\n");
    for (idx, r) in p1.records.iter().enumerate() {
        let comma = if idx + 1 < p1.records.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"prime_bits\":{},\"p\":{},\"kind\":\"{}\",\"nvars\":{},\"num_eqs\":{},\"d_reg\":{},\"ncols\":{},\"nrows\":{},\"rank\":{},\"sparse_fmuls\":{},\"dense_fmuls\":{},\"ops30\":{},\"verified\":{},\"wall_ns\":{}}}{}\n",
            r.prime_bits, r.p, r.kind, r.nvars, r.num_eqs, r.d_reg, r.ncols, r.nrows, r.rank,
            r.sparse_fmuls, r.dense_fmuls, r.ops30, r.verified, r.wall_ns, comma
        ));
    }
    out.push_str("  ],\n");

    // Panel 2
    out.push_str("  \"panel2_summary\": {\n");
    out.push_str(&format!("    \"total_systems\": {},\n", p2.total_systems));
    out.push_str(&format!("    \"verified_explicit\": {},\n", p2.verified_explicit));
    out.push_str(&format!(
        "    \"verified_multilinear\": {},\n",
        p2.verified_multilinear
    ));
    out.push_str(&format!(
        "    \"parity_exact_count\": {},\n",
        p2.parity_exact_count
    ));
    out.push_str(&format!("    \"max_d_sol\": {},\n", p2.max_d_sol));
    out.push_str(&format!(
        "    \"all_ml_cols_le_2_pow_n\": {}\n",
        p2.all_ml_cols_le_2_pow_n
    ));
    out.push_str("  },\n");

    out.push_str("  \"panel2_records\": [\n");
    for (idx, r) in p2.records.iter().enumerate() {
        let comma = if idx + 1 < p2.records.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"nvars\":{},\"num_quad_eqs\":{},\"d_sol_explicit\":{},\"d_sol_multilinear\":{},\"cols_explicit\":{},\"cols_multilinear\":{},\"cap_2_pow_n\":{},\"sparse_fmuls_explicit\":{},\"sparse_fmuls_multilinear\":{},\"verified_explicit\":{},\"verified_multilinear\":{},\"parity_exact\":{},\"wall_ns\":{}}}{}\n",
            r.nvars, r.num_quad_eqs, r.d_sol_explicit, r.d_sol_multilinear, r.cols_explicit,
            r.cols_multilinear, r.cap_2_pow_n, r.sparse_fmuls_explicit, r.sparse_fmuls_multilinear,
            r.verified_explicit, r.verified_multilinear, r.parity_exact, r.wall_ns, comma
        ));
    }
    out.push_str("  ],\n");

    // Panel 3A
    out.push_str("  \"panel3a_summary\": {\n");
    out.push_str(&format!("    \"total_curves\": {},\n", p3a.total_curves));
    out.push_str(&format!(
        "    \"zero_drops_below_b_count\": {},\n",
        p3a.zero_drops_below_b_count
    ));
    out.push_str(&format!(
        "    \"first_drop_eq_2b_minus_1_count\": {},\n",
        p3a.first_drop_eq_2b_minus_1_count
    ));
    out.push_str(&format!(
        "    \"d_sol_eq_2b_plus_1_count\": {},\n",
        p3a.d_sol_eq_2b_plus_1_count
    ));
    out.push_str(&format!(
        "    \"exact_root_recovered_count\": {},\n",
        p3a.exact_root_recovered_count
    ));
    out.push_str(&format!(
        "    \"ols_cols_vs_b\": {},\n",
        fmt_ols(&p3a.ols_cols_vs_b)
    ));
    out.push_str(&format!(
        "    \"ols_sparse_fmuls_vs_b\": {},\n",
        fmt_ols(&p3a.ols_sparse_fmuls_vs_b)
    ));
    out.push_str(&format!(
        "    \"ols_dense_fmuls_vs_b\": {},\n",
        fmt_ols(&p3a.ols_dense_fmuls_vs_b)
    ));
    out.push_str(&format!(
        "    \"ols_full_dense_vs_b\": {},\n",
        fmt_ols(&p3a.ols_full_dense_vs_b)
    ));
    out.push_str(&format!(
        "    \"ols_sparse_fmuls_vs_dsol\": {},\n",
        fmt_ols(&p3a.ols_sparse_fmuls_vs_dsol)
    ));
    out.push_str(&format!(
        "    \"ols_full_dense_vs_dsol\": {}\n",
        fmt_ols(&p3a.ols_full_dense_vs_dsol)
    ));
    out.push_str("  },\n");

    out.push_str("  \"panel3a_records\": [\n");
    for (idx, r) in p3a.records.iter().enumerate() {
        let comma = if idx + 1 < p3a.records.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"p\":{},\"order\":{},\"a\":{},\"b_ec\":{},\"fb_size\":{},\"zero_fb_rows_below_b\":{},\"zero_drops_below_b\":{},\"first_drop_deg\":{},\"nullity_at_2b_planted\":{},\"nullity_at_2b_empty\":{},\"d_sol\":{},\"cols_at_d_sol\":{},\"rows_at_d_sol\":{},\"rank_at_d_sol\":{},\"nullity_at_d_sol\":{},\"sparse_fmuls_at_d_sol\":{},\"dense_fmuls_at_d_sol\":{},\"full_dense_ops_at_d_sol\":{},\"ops30_at_d_sol\":{},\"exact_root_pair_recovered\":{},\"wall_ns\":{}}}{}\n",
            r.p, r.order, r.a, r.b_ec, r.fb_size, r.zero_fb_rows_below_b, r.zero_drops_below_b,
            r.first_drop_deg, r.nullity_at_2b_planted, r.nullity_at_2b_empty, r.d_sol,
            r.cols_at_d_sol, r.rows_at_d_sol, r.rank_at_d_sol, r.nullity_at_d_sol,
            r.sparse_fmuls_at_d_sol, r.dense_fmuls_at_d_sol, r.full_dense_ops_at_d_sol,
            r.ops30_at_d_sol, r.exact_root_pair_recovered, r.wall_ns, comma
        ));
    }
    out.push_str("  ],\n");

    // Panel 3B + 4
    out.push_str("  \"panel3b4_summary\": {\n");
    out.push_str(&format!("    \"total_curves\": {},\n", p3b4.total_curves));
    out.push_str(&format!(
        "    \"total_s3_targets\": {},\n",
        p3b4.total_s3_targets
    ));
    out.push_str(&format!(
        "    \"total_s3_irreducible\": {},\n",
        p3b4.total_s3_irreducible
    ));
    out.push_str(&format!(
        "    \"phi_b_minimal_verified_curves\": {},\n",
        p3b4.phi_b_minimal_verified_curves
    ));
    out.push_str(&format!(
        "    \"total_rho_solves\": {},\n",
        p3b4.total_rho_solves
    ));
    out.push_str(&format!(
        "    \"total_rho_verified\": {},\n",
        p3b4.total_rho_verified
    ));
    out.push_str(&format!(
        "    \"max_rho_peak_ram_bytes\": {},\n",
        p3b4.max_rho_peak_ram_bytes
    ));
    out.push_str(&format!(
        "    \"cold_curves_f4_beats_rho\": {},\n",
        p3b4.cold_curves_f4_beats_rho
    ));
    out.push_str(&format!(
        "    \"ols_rho_ops30\": {},\n",
        fmt_ols(&p3b4.ols_rho_ops30)
    ));
    out.push_str(&format!(
        "    \"ols_rho_steps\": {},\n",
        fmt_ols(&p3b4.ols_rho_steps)
    ));
    out.push_str(&format!(
        "    \"ols_m3_cols\": {},\n",
        fmt_ols(&p3b4.ols_m3_cols)
    ));
    out.push_str(&format!(
        "    \"ols_m3_sparse_la\": {},\n",
        fmt_ols(&p3b4.ols_m3_sparse_la)
    ));
    out.push_str(&format!(
        "    \"ols_m3_dense_la\": {},\n",
        fmt_ols(&p3b4.ols_m3_dense_la)
    ));
    out.push_str(&format!(
        "    \"ols_m4_cols\": {},\n",
        fmt_ols(&p3b4.ols_m4_cols)
    ));
    out.push_str(&format!(
        "    \"ols_m4_sparse_la\": {},\n",
        fmt_ols(&p3b4.ols_m4_sparse_la)
    ));
    out.push_str(&format!(
        "    \"ols_m5_cols\": {},\n",
        fmt_ols(&p3b4.ols_m5_cols)
    ));
    out.push_str(&format!(
        "    \"ols_m5_sparse_la\": {},\n",
        fmt_ols(&p3b4.ols_m5_sparse_la)
    ));
    out.push_str(&format!(
        "    \"bits18_mean_m3_sparse_over_rho\": {:.2},\n",
        p3b4.bits18_mean_m3_sparse_over_rho
    ));
    out.push_str(&format!(
        "    \"bits18_mean_m4_sparse_over_rho\": {:.2}\n",
        p3b4.bits18_mean_m4_sparse_over_rho
    ));
    out.push_str("  },\n");

    out.push_str("  \"panel3b4_records\": [\n");
    for (idx, r) in p3b4.records.iter().enumerate() {
        let comma = if idx + 1 < p3b4.records.len() { "," } else { "" };
        let mb_json: Vec<String> = r
            .m_bounds
            .iter()
            .map(|mb| {
                format!(
                    "{{\"m\":{},\"b_size\":{},\"d_reg\":{},\"cols\":{},\"sparse_la_log2\":{:.4},\"dense_la_log2\":{:.4}}}",
                    mb.m, mb.b_size, mb.d_reg, mb.cols, mb.sparse_la_log2, mb.dense_la_log2
                )
            })
            .collect();
        out.push_str(&format!(
            "    {{\"bits\":{},\"p\":{},\"order\":{},\"a\":{},\"b_ec\":{},\"s3_targets_tested\":{},\"s3_absolutely_irreducible\":{},\"phi_b_m3_size\":{},\"phi_b_exact_deg_verified\":{},\"m_bounds\":[{}],\"rho_targets_solved\":{},\"rho_targets_verified\":{},\"rho_mean_ops30\":{:.2},\"rho_mean_steps\":{:.2},\"rho_mean_wall_ns\":{:.2},\"rho_peak_ram_bytes\":{},\"m3_sparse_over_rho_ratio\":{:.2},\"m4_sparse_over_rho_ratio\":{:.2}}}{}\n",
            r.bits, r.p, r.order, r.a, r.b_ec, r.s3_targets_tested, r.s3_absolutely_irreducible,
            r.phi_b_m3_size, r.phi_b_exact_deg_verified, mb_json.join(","),
            r.rho_targets_solved, r.rho_targets_verified, r.rho_mean_ops30, r.rho_mean_steps,
            r.rho_mean_wall_ns, r.rho_peak_ram_bytes, r.m3_sparse_over_rho_ratio,
            r.m4_sparse_over_rho_ratio, comma
        ));
    }
    out.push_str("  ]\n");
    out.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create out dir");
    }
    fs::write(&out_path, out).expect("write results json");
    println!(
        "Wave 102D complete in {:.1} ms | P1={}/{} (slope {:.4}) | P2={}/{} (maxD={}) | P3A={}/{} (D_sol=2B+1, sf_slope={:.3}) | P3B S3={}/{} PhiB={}/{} | P4 rho={}/{} (slope {:.4}, RAM={}B, 18b m3/rho={:.1}x)",
        total_wall_ms,
        p1.verified_systems, p1.total_systems, p1.ols_sparse_fmuls_vs_p.slope,
        p2.verified_explicit, p2.total_systems, p2.max_d_sol,
        p3a.exact_root_recovered_count, p3a.total_curves, p3a.ols_sparse_fmuls_vs_b.slope,
        p3b4.total_s3_irreducible, p3b4.total_s3_targets,
        p3b4.phi_b_minimal_verified_curves, p3b4.total_curves,
        p3b4.total_rho_verified, p3b4.total_rho_solves, p3b4.ols_rho_ops30.slope,
        p3b4.max_rho_peak_ram_bytes, p3b4.bits18_mean_m3_sparse_over_rho
    );
}
