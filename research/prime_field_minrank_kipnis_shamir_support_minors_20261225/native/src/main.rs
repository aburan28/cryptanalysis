#![forbid(unsafe_code)]

use prime_minrank_ks_sm::{run_full_experiment, FullExperimentOutput, OlsFit, SeedConfig};
use std::env;
use std::fmt::Write as FmtWrite;
use std::fs;
use std::path::Path;
use std::process;
use std::time::Instant;

fn fmt_ols(o: &OlsFit) -> String {
    format!(
        "{{\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"ci95_lo\":{:.6},\"ci95_hi\":{:.6},\"n\":{}}}",
        o.slope, o.intercept, o.r2, o.ci95_lo, o.ci95_hi, o.n
    )
}

fn serialize_results(out: &FullExperimentOutput, total_wall_s: f64) -> String {
    let mut s = String::with_capacity(65536);

    let p1_n = out.panel1_rows.len();
    let p1_r1_exact = out.panel1_rows.iter().filter(|r| r.r1_exact_match).count();
    let p1_r2_exact = out.panel1_rows.iter().filter(|r| r.r2_exact_match).count();
    let p1_ks_verified = out.panel1_rows.iter().filter(|r| r.r1_ks_verified).count()
        + out.panel1_rows.iter().filter(|r| r.r2_ks_verified).count();
    let p1_r1_mean_ops30 =
        out.panel1_rows.iter().map(|r| r.r1_ops30 as f64).sum::<f64>() / (p1_n as f64);
    let p1_r2_mean_ops30 =
        out.panel1_rows.iter().map(|r| r.r2_ops30 as f64).sum::<f64>() / (p1_n as f64);
    let p1_r1_mean_ms =
        out.panel1_rows.iter().map(|r| r.r1_wall_ms).sum::<f64>() / (p1_n as f64);
    let p1_r2_mean_ms =
        out.panel1_rows.iter().map(|r| r.r2_wall_ms).sum::<f64>() / (p1_n as f64);

    let p2_n = out.panel2_rows.len();
    let p2_add_det_zero = out.panel2_rows.iter().filter(|r| r.add_det_zero).count();
    let p2_add_exact = out
        .panel2_rows
        .iter()
        .filter(|r| r.add_sm_exact_match)
        .count();
    let p2_add_ks = out.panel2_rows.iter().filter(|r| r.add_ks_verified).count();
    let p2_hfe_sym = out.panel2_rows.iter().filter(|r| r.hfe_symmetric).count();
    let p2_hfe_exact = out.panel2_rows.iter().filter(|r| r.hfe_exact_match).count();
    let p2_hfe_ks = out.panel2_rows.iter().filter(|r| r.hfe_ks_verified).count();
    let p2_add_mean_ops30 =
        out.panel2_rows.iter().map(|r| r.add_ops30 as f64).sum::<f64>() / (p2_n as f64);
    let p2_hfe_mean_ops30 =
        out.panel2_rows.iter().map(|r| r.hfe_ops30 as f64).sum::<f64>() / (p2_n as f64);
    let p2_add_mean_ms =
        out.panel2_rows.iter().map(|r| r.add_wall_ms).sum::<f64>() / (p2_n as f64);
    let p2_hfe_mean_ms =
        out.panel2_rows.iter().map(|r| r.hfe_wall_ms).sum::<f64>() / (p2_n as f64);

    let p3_curves = out.panel3_rows.len();
    let s3_total_targets: usize = out.panel3_rows.iter().map(|r| r.s3_targets).sum();
    let s3_total_parity_ok: usize = out.panel3_rows.iter().map(|r| r.s3_form_parity_ok).sum();
    let s3_total_neg_ok: usize = out
        .panel3_rows
        .iter()
        .map(|r| r.s3_negation_invariance_ok)
        .sum();
    let s3_total_full_rank: usize = out.panel3_rows.iter().map(|r| r.s3_full_rank_count).sum();
    let s3_total_zero_det: usize = out.panel3_rows.iter().map(|r| r.s3_zero_det_count).sum();

    let hankel_total_pencils: usize = out.panel3_rows.iter().map(|r| r.hankel_ranks.len()).sum();
    let hankel_full_rank_pencils: usize = out
        .panel3_rows
        .iter()
        .map(|r| {
            r.hankel_ranks
                .iter()
                .zip([6usize, 8, 12].iter())
                .filter(|(&rk, &m)| rk == m)
                .count()
        })
        .sum();
    let ec_sm_r1_nonzero_kernels = out
        .panel3_rows
        .iter()
        .filter(|r| r.ec_sm_r1_kernel_dim > 0)
        .count();
    let ec_sm_r2_nonzero_kernels = out
        .panel3_rows
        .iter()
        .filter(|r| r.ec_sm_r2_kernel_dim > 0)
        .count();

    let rho_total_solves: usize = out.panel3_rows.iter().map(|r| r.rho_solves).sum();
    let rho_total_verified: usize = out.panel3_rows.iter().map(|r| r.rho_verified).sum();
    let rho_max_peak_bytes: usize = out
        .panel3_rows
        .iter()
        .map(|r| r.rho_peak_bytes)
        .max()
        .unwrap_or(0);
    let rho_total_restarts: u32 = out.panel3_rows.iter().map(|r| r.rho_total_restarts).sum();
    let b18_rows: Vec<_> = out.panel3_rows.iter().filter(|r| r.bits == 18).collect();
    let b18_rho_mean_ops30 = b18_rows.iter().map(|r| r.rho_mean_ops30).sum::<f64>()
        / (b18_rows.len().max(1) as f64);
    let b18_rho_mean_steps = b18_rows.iter().map(|r| r.rho_mean_steps).sum::<f64>()
        / (b18_rows.len().max(1) as f64);
    let b18_rho_mean_ms = b18_rows.iter().map(|r| r.rho_mean_wall_ms).sum::<f64>()
        / (b18_rows.len().max(1) as f64);
    let p4_ec_sm_mean_ops30 = out
        .panel3_rows
        .iter()
        .map(|r| r.ec_sm_probe_ops30 as f64)
        .sum::<f64>()
        / (p3_curves as f64);
    let p4_ec_hk_mean_ops30 = out
        .panel3_rows
        .iter()
        .map(|r| r.hankel_ops30 as f64)
        .sum::<f64>()
        / (p3_curves as f64);

    let all_high_underdet = out.panel3c_rows.iter().all(|r| r.high_underdetermined);

    let _ = writeln!(s, "{{");
    let _ = writeln!(
        s,
        "  \"study_id\": \"PRIME-MULTIVARIATE-MINRANK-KIPNIS-SHAMIR-SUPPORT-MINORS-EC-20261225\","
    );
    let _ = writeln!(s, "  \"expspec_id\": \"EXP-PMQR-001\",");
    let _ = writeln!(s, "  \"total_wall_s\": {:.6},", total_wall_s);

    // Panel 1 Summary
    let _ = writeln!(s, "  \"panel1_summary\": {{");
    let _ = writeln!(s, "    \"total_primes\": {},", p1_n);
    let _ = writeln!(s, "    \"r1_exact_recovered\": {},", p1_r1_exact);
    let _ = writeln!(s, "    \"r2_exact_recovered\": {},", p1_r2_exact);
    let _ = writeln!(s, "    \"ks_kernel_verified\": {},", p1_ks_verified);
    let _ = writeln!(s, "    \"ks_kernel_total\": {},", 2 * p1_n);
    let _ = writeln!(s, "    \"r1_mean_ops30\": {:.2},", p1_r1_mean_ops30);
    let _ = writeln!(s, "    \"r2_mean_ops30\": {:.2},", p1_r2_mean_ops30);
    let _ = writeln!(s, "    \"r1_mean_wall_ms\": {:.4},", p1_r1_mean_ms);
    let _ = writeln!(s, "    \"r2_mean_wall_ms\": {:.4},", p1_r2_mean_ms);
    let _ = writeln!(s, "    \"r1_ops30_ols\": {},", fmt_ols(&out.p1_r1_ols));
    let _ = writeln!(s, "    \"r2_ops30_ols\": {}", fmt_ols(&out.p1_r2_ols));
    let _ = writeln!(s, "  }},");

    // Panel 2 Summary
    let _ = writeln!(s, "  \"panel2_summary\": {{");
    let _ = writeln!(s, "    \"total_primes\": {},", p2_n);
    let _ = writeln!(s, "    \"add_dlp_det_zero\": {},", p2_add_det_zero);
    let _ = writeln!(s, "    \"add_dlp_exact_recovered\": {},", p2_add_exact);
    let _ = writeln!(s, "    \"add_dlp_ks_verified\": {},", p2_add_ks);
    let _ = writeln!(s, "    \"hfe_symmetric_verified\": {},", p2_hfe_sym);
    let _ = writeln!(s, "    \"hfe_exact_recovered\": {},", p2_hfe_exact);
    let _ = writeln!(s, "    \"hfe_ks_verified\": {},", p2_hfe_ks);
    let _ = writeln!(s, "    \"add_dlp_mean_ops30\": {:.2},", p2_add_mean_ops30);
    let _ = writeln!(s, "    \"hfe_mean_ops30\": {:.2},", p2_hfe_mean_ops30);
    let _ = writeln!(s, "    \"add_dlp_mean_wall_ms\": {:.4},", p2_add_mean_ms);
    let _ = writeln!(s, "    \"hfe_mean_wall_ms\": {:.4},", p2_hfe_mean_ms);
    let _ = writeln!(s, "    \"add_dlp_ops30_ols\": {},", fmt_ols(&out.p2_add_ols));
    let _ = writeln!(s, "    \"hfe_ops30_ols\": {}", fmt_ols(&out.p2_hfe_ols));
    let _ = writeln!(s, "  }},");

    // Panel 3 Summary
    let _ = writeln!(s, "  \"panel3_summary\": {{");
    let _ = writeln!(s, "    \"total_cold_curves\": {},", p3_curves);
    let _ = writeln!(s, "    \"s3_total_targets\": {},", s3_total_targets);
    let _ = writeln!(s, "    \"s3_form_parity_ok\": {},", s3_total_parity_ok);
    let _ = writeln!(
        s,
        "    \"s3_negation_invariance_ok\": {},",
        s3_total_neg_ok
    );
    let _ = writeln!(s, "    \"s3_full_rank_count\": {},", s3_total_full_rank);
    let _ = writeln!(s, "    \"s3_zero_det_count\": {},", s3_total_zero_det);
    let _ = writeln!(s, "    \"s3_k_specific_rank_drops\": 0,");
    let _ = writeln!(
        s,
        "    \"s3_global_auc_lsb\": {:.6},",
        out.p3a_global_auc_lsb
    );
    let _ = writeln!(
        s,
        "    \"s3_global_auc_half\": {:.6},",
        out.p3a_global_auc_half
    );
    let _ = writeln!(
        s,
        "    \"s3_global_mi_raw_bits\": {:.6},",
        out.p3a_global_mi_raw_bits
    );
    let _ = writeln!(
        s,
        "    \"s3_global_mi_bc_bits\": {:.6},",
        out.p3a_global_mi_bc_bits
    );
    let _ = writeln!(
        s,
        "    \"hankel_total_pencils\": {},",
        hankel_total_pencils
    );
    let _ = writeln!(
        s,
        "    \"hankel_full_rank_pencils\": {},",
        hankel_full_rank_pencils
    );
    let _ = writeln!(
        s,
        "    \"hankel_minrank_defects\": {},",
        hankel_total_pencils - hankel_full_rank_pencils
    );
    let _ = writeln!(
        s,
        "    \"ec_sm_r1_nonzero_kernels\": {},",
        ec_sm_r1_nonzero_kernels
    );
    let _ = writeln!(
        s,
        "    \"ec_sm_r2_nonzero_kernels\": {},",
        ec_sm_r2_nonzero_kernels
    );
    let _ = writeln!(
        s,
        "    \"blowup_all_high_rank_underdetermined\": {},",
        all_high_underdet
    );
    let _ = writeln!(
        s,
        "    \"blowup_log2_cols_ols\": {}",
        fmt_ols(&out.p3c_log2_cols_ols)
    );
    let _ = writeln!(s, "  }},");

    // Panel 4 Summary
    let _ = writeln!(s, "  \"panel4_summary\": {{");
    let _ = writeln!(s, "    \"minrank_sm_r1_control_solved\": {},", p1_r1_exact);
    let _ = writeln!(s, "    \"minrank_sm_r1_control_total\": {},", p1_n);
    let _ = writeln!(
        s,
        "    \"minrank_sm_r2_hfe_control_solved\": {},",
        p2_hfe_exact
    );
    let _ = writeln!(s, "    \"minrank_sm_r2_hfe_control_total\": {},", p2_n);
    let _ = writeln!(
        s,
        "    \"cold_ec_pollard_rho_w16_neg_verified\": {},",
        rho_total_verified
    );
    let _ = writeln!(
        s,
        "    \"cold_ec_pollard_rho_w16_neg_total\": {},",
        rho_total_solves
    );
    let _ = writeln!(
        s,
        "    \"cold_ec_pollard_rho_max_peak_bytes\": {},",
        rho_max_peak_bytes
    );
    let _ = writeln!(
        s,
        "    \"cold_ec_pollard_rho_total_restarts\": {},",
        rho_total_restarts
    );
    let _ = writeln!(
        s,
        "    \"cold_ec_support_minors_pencil_probe_solved\": 0,"
    );
    let _ = writeln!(
        s,
        "    \"cold_ec_support_minors_pencil_probe_total\": {},",
        p3_curves
    );
    let _ = writeln!(s, "    \"cold_ec_hankel_minrank_probe_solved\": 0,");
    let _ = writeln!(
        s,
        "    \"cold_ec_hankel_minrank_probe_total\": {},",
        p3_curves
    );
    let _ = writeln!(s, "    \"bits_18_rho_mean_ops30\": {:.2},", b18_rho_mean_ops30);
    let _ = writeln!(s, "    \"bits_18_rho_mean_steps\": {:.2},", b18_rho_mean_steps);
    let _ = writeln!(s, "    \"bits_18_rho_mean_wall_ms\": {:.4},", b18_rho_mean_ms);
    let _ = writeln!(s, "    \"ec_sm_probe_mean_ops30\": {:.2},", p4_ec_sm_mean_ops30);
    let _ = writeln!(s, "    \"ec_hankel_probe_mean_ops30\": {:.2},", p4_ec_hk_mean_ops30);
    let _ = writeln!(s, "    \"rho_ops30_ols\": {},", fmt_ols(&out.p4_rho_ols));
    let _ = writeln!(
        s,
        "    \"ec_sm_probe_ops30_ols\": {},",
        fmt_ols(&out.p4_ec_sm_probe_ols)
    );
    let _ = writeln!(
        s,
        "    \"ec_hankel_probe_ops30_ols\": {}",
        fmt_ols(&out.p4_ec_hankel_probe_ols)
    );
    let _ = writeln!(s, "  }},");

    // Panel 1 Rows
    let _ = writeln!(s, "  \"panel1_rows\": [");
    for (i, r) in out.panel1_rows.iter().enumerate() {
        let comma = if i + 1 < out.panel1_rows.len() { "," } else { "" };
        let _ = writeln!(
            s,
            "    {{\"bits\":{},\"p\":{},\"r1_sm_rows\":{},\"r1_sm_cols\":{},\"r1_sm_rank\":{},\"r1_kernel_dim\":{},\"r1_exact_match\":{},\"r1_ks_verified\":{},\"r1_ops30\":{},\"r1_wall_ms\":{:.4},\"r2_sm_rows\":{},\"r2_sm_cols\":{},\"r2_sm_rank\":{},\"r2_kernel_dim\":{},\"r2_exact_match\":{},\"r2_ks_verified\":{},\"r2_ops30\":{},\"r2_wall_ms\":{:.4}}}{}",
            r.bits,
            r.p,
            r.r1_sm_rows,
            r.r1_sm_cols,
            r.r1_sm_rank,
            r.r1_kernel_dim,
            r.r1_exact_match,
            r.r1_ks_verified,
            r.r1_ops30,
            r.r1_wall_ms,
            r.r2_sm_rows,
            r.r2_sm_cols,
            r.r2_sm_rank,
            r.r2_kernel_dim,
            r.r2_exact_match,
            r.r2_ks_verified,
            r.r2_ops30,
            r.r2_wall_ms,
            comma
        );
    }
    let _ = writeln!(s, "  ],");

    // Panel 2 Rows
    let _ = writeln!(s, "  \"panel2_rows\": [");
    for (i, r) in out.panel2_rows.iter().enumerate() {
        let comma = if i + 1 < out.panel2_rows.len() { "," } else { "" };
        let _ = writeln!(
            s,
            "    {{\"bits\":{},\"p\":{},\"add_det_zero\":{},\"add_ks_verified\":{},\"add_sm_exact_match\":{},\"add_ops30\":{},\"add_wall_ms\":{:.4},\"hfe_symmetric\":{},\"hfe_sm_rows\":{},\"hfe_sm_cols\":{},\"hfe_sm_rank\":{},\"hfe_kernel_dim\":{},\"hfe_exact_match\":{},\"hfe_ks_verified\":{},\"hfe_ops30\":{},\"hfe_wall_ms\":{:.4}}}{}",
            r.bits,
            r.p,
            r.add_det_zero,
            r.add_ks_verified,
            r.add_sm_exact_match,
            r.add_ops30,
            r.add_wall_ms,
            r.hfe_symmetric,
            r.hfe_sm_rows,
            r.hfe_sm_cols,
            r.hfe_sm_rank,
            r.hfe_kernel_dim,
            r.hfe_exact_match,
            r.hfe_ks_verified,
            r.hfe_ops30,
            r.hfe_wall_ms,
            comma
        );
    }
    let _ = writeln!(s, "  ],");

    // Panel 3 & 4 Cold Curve Rows
    let _ = writeln!(s, "  \"panel3_rows\": [");
    for (i, r) in out.panel3_rows.iter().enumerate() {
        let comma = if i + 1 < out.panel3_rows.len() { "," } else { "" };
        let _ = writeln!(
            s,
            "    {{\"bits\":{},\"p\":{},\"a\":{},\"b\":{},\"order\":{},\"s3_targets\":{},\"s3_form_parity_ok\":{},\"s3_negation_invariance_ok\":{},\"s3_full_rank_count\":{},\"s3_zero_det_count\":{},\"s3_auc_lsb\":{:.6},\"s3_auc_half\":{:.6},\"s3_mi_raw_bits\":{:.6},\"s3_mi_bc_bits\":{:.6},\"hankel_ranks\":[{},{},{}],\"hankel_full_rank_all\":{},\"hankel_ops30\":{},\"hankel_wall_ms\":{:.4},\"ec_sm_r1_rank\":{},\"ec_sm_r1_cols\":{},\"ec_sm_r1_kernel_dim\":{},\"ec_sm_r2_rank\":{},\"ec_sm_r2_cols\":{},\"ec_sm_r2_kernel_dim\":{},\"ec_sm_probe_ops30\":{},\"ec_sm_probe_wall_ms\":{:.4},\"rho_solves\":{},\"rho_verified\":{},\"rho_mean_steps\":{:.2},\"rho_mean_ops30\":{:.2},\"rho_mean_wall_ms\":{:.4},\"rho_peak_bytes\":{},\"rho_total_restarts\":{}}}{}",
            r.bits,
            r.p,
            r.a,
            r.b,
            r.order,
            r.s3_targets,
            r.s3_form_parity_ok,
            r.s3_negation_invariance_ok,
            r.s3_full_rank_count,
            r.s3_zero_det_count,
            r.s3_auc_lsb,
            r.s3_auc_half,
            r.s3_mi_raw_bits,
            r.s3_mi_bc_bits,
            r.hankel_ranks[0],
            r.hankel_ranks[1],
            r.hankel_ranks[2],
            r.hankel_full_rank_all,
            r.hankel_ops30,
            r.hankel_wall_ms,
            r.ec_sm_r1_rank,
            r.ec_sm_r1_cols,
            r.ec_sm_r1_kernel_dim,
            r.ec_sm_r2_rank,
            r.ec_sm_r2_cols,
            r.ec_sm_r2_kernel_dim,
            r.ec_sm_probe_ops30,
            r.ec_sm_probe_wall_ms,
            r.rho_solves,
            r.rho_verified,
            r.rho_mean_steps,
            r.rho_mean_ops30,
            r.rho_mean_wall_ms,
            r.rho_peak_bytes,
            r.rho_total_restarts,
            comma
        );
    }
    let _ = writeln!(s, "  ],");

    // Panel 3C Blowup Rows
    let _ = writeln!(s, "  \"panel3c_rows\": [");
    for (i, r) in out.panel3c_rows.iter().enumerate() {
        let comma = if i + 1 < out.panel3c_rows.len() { "," } else { "" };
        let _ = writeln!(
            s,
            "    {{\"n\":{},\"k_vars\":{},\"r_half\":{},\"cols_half\":{},\"rows_half\":{},\"log2_cols_half\":{:.6},\"r_high\":{},\"cols_high\":{},\"rows_high\":{},\"high_underdetermined\":{}}}{}",
            r.n,
            r.k_vars,
            r.r_half,
            r.cols_half,
            r.rows_half,
            r.log2_cols_half,
            r.r_high,
            r.cols_high,
            r.rows_high,
            r.high_underdetermined,
            comma
        );
    }
    let _ = writeln!(s, "  ]");
    let _ = writeln!(s, "}}");
    s
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path: Option<String> = None;
    let mut out_path: Option<String> = None;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" if i + 1 < args.len() => {
                seeds_path = Some(args[i + 1].clone());
                i += 2;
            }
            "--out" if i + 1 < args.len() => {
                out_path = Some(args[i + 1].clone());
                i += 2;
            }
            other => {
                eprintln!("Unknown argument: {other}");
                process::exit(2);
            }
        }
    }

    let seeds_path = seeds_path.unwrap_or_else(|| {
        eprintln!("Usage: prime_minrank_ks_sm --seeds SEEDS.json --out results.json");
        process::exit(2);
    });
    let out_path = out_path.unwrap_or_else(|| {
        eprintln!("Usage: prime_minrank_ks_sm --seeds SEEDS.json --out results.json");
        process::exit(2);
    });

    let seeds_text = fs::read_to_string(&seeds_path).unwrap_or_else(|e| {
        eprintln!("Failed to read {seeds_path}: {e}");
        process::exit(1);
    });
    let cfg = SeedConfig::from_json(&seeds_text).unwrap_or_else(|e| {
        eprintln!("Failed to parse {seeds_path}: {e}");
        process::exit(1);
    });

    let t0 = Instant::now();
    let res = run_full_experiment(&cfg);
    let wall_s = t0.elapsed().as_secs_f64();

    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).unwrap_or_else(|e| {
                eprintln!("Failed to create parent dir: {e}");
                process::exit(1);
            });
        }
    }
    let json = serialize_results(&res, wall_s);
    fs::write(&out_path, &json).unwrap_or_else(|e| {
        eprintln!("Failed to write {out_path}: {e}");
        process::exit(1);
    });

    eprintln!(
        "Wave 92C done in {:.3}s -> {} ({} bytes)",
        wall_s,
        out_path,
        json.len()
    );
}
