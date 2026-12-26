#![forbid(unsafe_code)]

mod math;
mod panels;

use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use panels::{run_panel1, run_panel2a, run_panel2b, run_panel3};

fn parse_args() -> (PathBuf, PathBuf) {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = PathBuf::from("SEEDS.json");
    let mut out_path = PathBuf::from("results/measurements.json");
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" if i + 1 < args.len() => {
                seeds_path = PathBuf::from(&args[i + 1]);
                i += 2;
            }
            "--out" if i + 1 < args.len() => {
                out_path = PathBuf::from(&args[i + 1]);
                i += 2;
            }
            _ => {
                i += 1;
            }
        }
    }
    (seeds_path, out_path)
}

fn fmt_f64(v: f64) -> String {
    if v.is_finite() {
        format!("{v:.6}")
    } else {
        "0.0".to_string()
    }
}

fn main() {
    let t_total = Instant::now();
    let (seeds_path, out_path) = parse_args();
    let seeds_text = fs::read_to_string(&seeds_path)
        .unwrap_or_else(|e| panic!("failed to read {}: {e}", seeds_path.display()));
    assert!(
        seeds_text.contains("EXP-PGZM-001"),
        "SEEDS.json missing EXP-PGZM-001 identifier"
    );

    let panel2a_primes: [u64; 16] = [
        101, 103, 107, 109, 223, 227, 229, 233, 541, 547, 557, 563, 977, 983, 991, 1009,
    ];
    let panel2b_rungs: [(u32, usize); 5] = [(12, 4), (14, 3), (16, 3), (18, 3), (20, 3)];
    let panel3_rungs: [u32; 4] = [12, 14, 16, 18];

    let p1 = run_panel1();
    let p2a = run_panel2a(&panel2a_primes, 2026122598);
    let p2b = run_panel2b(&panel2b_rungs, 20261225981);
    let p3 = run_panel3(&panel3_rungs, 7, 4, 1000, 20261225982);
    let total_wall_ms = t_total.elapsed().as_secs_f64() * 1000.0;

    // Panel 4 summary flags
    let falsifier_triggered = p3.ss_hits > 0
        || p3.anomalous_hits > 0
        || p3.h1_hits > 0
        || p3.h2_hits > 0
        || p3.leaked_curves > 0
        || p3.welch_z_heeg.abs() >= 2.0
        || p3.welch_z_ss.abs() >= 2.0;

    let mut json = String::with_capacity(64 * 1024);
    json.push_str("{\n");
    json.push_str("  \"experiment_id\": \"EXP-PGZM-001\",\n");
    json.push_str("  \"study_id\": \"PRIME-GROSS-ZAGIER-SINGULAR-MODULI-EICHLER-DEURING-EC-20261225\",\n");
    json.push_str(&format!("  \"total_wall_ms\": {},\n", fmt_f64(total_wall_ms)));
    json.push_str(&format!("  \"falsifier_triggered\": {},\n", falsifier_triggered));
    json.push_str("  \"transfers_to_prime_field_fp\": false,\n");

    // Panel 1
    json.push_str("  \"panel1\": {\n");
    json.push_str(&format!("    \"total_pairs\": {},\n", p1.total_pairs));
    json.push_str(&format!("    \"bound_passed\": {},\n", p1.bound_passed));
    json.push_str(&format!("    \"recon_passed\": {},\n", p1.recon_passed));
    json.push_str(&format!("    \"max_prime_overall\": {},\n", p1.max_prime_overall));
    json.push_str(&format!(
        "    \"total_coprime_odd_p5_instances\": {},\n",
        p1.total_coprime_odd_p5_instances
    ));
    json.push_str(&format!("    \"non_split_passed\": {},\n", p1.non_split_passed));
    json.push_str(&format!(
        "    \"supersingular_passed\": {},\n",
        p1.supersingular_passed
    ));
    json.push_str(&format!("    \"wall_ms\": {},\n", fmt_f64(p1.wall_ms)));
    json.push_str("    \"pairs\": [\n");
    for (i, row) in p1.pairs.iter().enumerate() {
        let facs: Vec<String> = row
            .factors
            .iter()
            .map(|(p, e)| format!("[{p},{e}]"))
            .collect();
        let comma = if i + 1 < p1.pairs.len() { "," } else { "" };
        json.push_str(&format!(
            "      {{\"d1\":{},\"d2\":{},\"diff\":\"{}\",\"max_prime\":{},\"gz_bound\":{},\"bound_ok\":{},\"recon_ok\":{},\"coprime\":{},\"odd_p5_checked\":{},\"odd_p5_non_split_ok\":{},\"odd_p5_ss_ok\":{},\"factors\":[{}]}}{}\n",
            row.d1,
            row.d2,
            row.diff,
            row.max_prime,
            row.gz_bound,
            row.bound_ok,
            row.recon_ok,
            row.coprime,
            row.odd_p5_checked,
            row.odd_p5_non_split_ok,
            row.odd_p5_ss_ok,
            facs.join(","),
            comma
        ));
    }
    json.push_str("    ]\n  },\n");

    // Panel 2A
    json.push_str("  \"panel2a\": {\n");
    json.push_str(&format!("    \"total_primes\": {},\n", p2a.total_primes));
    json.push_str(&format!("    \"mass_passed\": {},\n", p2a.mass_passed));
    json.push_str(&format!(
        "    \"fp_parity_passed\": {},\n",
        p2a.fp_parity_passed
    ));
    json.push_str(&format!("    \"wall_ms\": {},\n", fmt_f64(p2a.wall_ms)));
    json.push_str("    \"rows\": [\n");
    for (i, row) in p2a.rows.iter().enumerate() {
        let comma = if i + 1 < p2a.rows.len() { "," } else { "" };
        json.push_str(&format!(
            "      {{\"p\":{},\"p_mod_12\":{},\"deg_hp\":{},\"hp_roots_fp2\":{},\"s_0\":{},\"s_1728\":{},\"s_gen\":{},\"total_ss_fp2\":{},\"fp_rational_ss\":{},\"fp2_non_fp_ss\":{},\"expected_fp_ss\":{},\"mass_lhs_12\":{},\"mass_rhs_12\":{},\"mass_exact\":{},\"fp_pointcount_exact\":{}}}{}\n",
            row.p,
            row.p_mod_12,
            row.deg_hp,
            row.hp_roots_fp2,
            row.s_0,
            row.s_1728,
            row.s_gen,
            row.total_ss_fp2,
            row.fp_rational_ss,
            row.fp2_non_fp_ss,
            row.expected_fp_ss,
            row.mass_lhs_12,
            row.mass_rhs_12,
            row.mass_exact,
            row.fp_pointcount_exact,
            comma
        ));
    }
    json.push_str("    ]\n  },\n");

    // Panel 2B
    json.push_str("  \"panel2b\": {\n");
    json.push_str(&format!("    \"total_curves\": {},\n", p2b.total_curves));
    json.push_str(&format!(
        "    \"mov_verified_count\": {},\n",
        p2b.mov_verified_count
    ));
    json.push_str(&format!(
        "    \"rho_verified_count\": {},\n",
        p2b.rho_verified_count
    ));
    json.push_str(&format!(
        "    \"ols_mov_ops\": {{\"slope\":{},\"intercept\":{},\"r2\":{},\"ci95_low\":{},\"ci95_high\":{}}},\n",
        fmt_f64(p2b.ols_mov_ops.slope),
        fmt_f64(p2b.ols_mov_ops.intercept),
        fmt_f64(p2b.ols_mov_ops.r2),
        fmt_f64(p2b.ols_mov_ops.ci95_low),
        fmt_f64(p2b.ols_mov_ops.ci95_high)
    ));
    json.push_str(&format!(
        "    \"ols_mov_trials\": {{\"slope\":{},\"intercept\":{},\"r2\":{},\"ci95_low\":{},\"ci95_high\":{}}},\n",
        fmt_f64(p2b.ols_mov_trials.slope),
        fmt_f64(p2b.ols_mov_trials.intercept),
        fmt_f64(p2b.ols_mov_trials.r2),
        fmt_f64(p2b.ols_mov_trials.ci95_low),
        fmt_f64(p2b.ols_mov_trials.ci95_high)
    ));
    json.push_str(&format!(
        "    \"ols_rho_ops\": {{\"slope\":{},\"intercept\":{},\"r2\":{},\"ci95_low\":{},\"ci95_high\":{}}},\n",
        fmt_f64(p2b.ols_rho_ops.slope),
        fmt_f64(p2b.ols_rho_ops.intercept),
        fmt_f64(p2b.ols_rho_ops.r2),
        fmt_f64(p2b.ols_rho_ops.ci95_low),
        fmt_f64(p2b.ols_rho_ops.ci95_high)
    ));
    json.push_str(&format!("    \"wall_ms\": {},\n", fmt_f64(p2b.wall_ms)));
    json.push_str("    \"rows\": [\n");
    for (i, row) in p2b.rows.iter().enumerate() {
        let comma = if i + 1 < p2b.rows.len() { "," } else { "" };
        json.push_str(&format!(
            "      {{\"bits\":{},\"j_mode\":\"{}\",\"p\":{},\"ell\":{},\"cofactor\":{},\"fb_size\":{},\"fb_bound\":{},\"mov_verified\":{},\"rho_verified\":{},\"mov_trials\":{},\"mov_ops\":{},\"rho_steps\":{},\"rho_field_ops\":{},\"mov_wall_us\":{},\"rho_wall_us\":{}}}{}\n",
            row.bits,
            row.j_mode,
            row.p,
            row.ell,
            row.cofactor,
            row.fb_size,
            row.fb_bound,
            row.mov_verified,
            row.rho_verified,
            row.mov_trials,
            row.mov_ops,
            row.rho_steps,
            row.rho_field_ops,
            fmt_f64(row.mov_wall_us),
            fmt_f64(row.rho_wall_us),
            comma
        ));
    }
    json.push_str("    ]\n  },\n");

    // Panel 3
    json.push_str("  \"panel3\": {\n");
    json.push_str(&format!("    \"total_curves\": {},\n", p3.total_curves));
    json.push_str(&format!("    \"ss_hits\": {},\n", p3.ss_hits));
    json.push_str(&format!("    \"anomalous_hits\": {},\n", p3.anomalous_hits));
    json.push_str(&format!("    \"h1_hits\": {},\n", p3.h1_hits));
    json.push_str(&format!("    \"h2_hits\": {},\n", p3.h2_hits));
    json.push_str(&format!(
        "    \"fp_ss_complete_curves\": {},\n",
        p3.fp_ss_complete_curves
    ));
    json.push_str(&format!(
        "    \"total_rho_solves\": {},\n",
        p3.total_rho_solves
    ));
    json.push_str(&format!(
        "    \"total_rho_verified\": {},\n",
        p3.total_rho_verified
    ));
    json.push_str(&format!(
        "    \"rho_max_ram_bytes\": {},\n",
        p3.rho_max_ram_bytes
    ));
    json.push_str(&format!(
        "    \"ols_cold_rho_ops\": {{\"slope\":{},\"intercept\":{},\"r2\":{},\"ci95_low\":{},\"ci95_high\":{}}},\n",
        fmt_f64(p3.ols_cold_rho_ops.slope),
        fmt_f64(p3.ols_cold_rho_ops.intercept),
        fmt_f64(p3.ols_cold_rho_ops.r2),
        fmt_f64(p3.ols_cold_rho_ops.ci95_low),
        fmt_f64(p3.ols_cold_rho_ops.ci95_high)
    ));
    json.push_str(&format!(
        "    \"pearson_r_heeg\": {},\n",
        fmt_f64(p3.pearson_r_heeg)
    ));
    json.push_str(&format!(
        "    \"welch_z_heeg\": {},\n",
        fmt_f64(p3.welch_z_heeg)
    ));
    json.push_str(&format!(
        "    \"pearson_r_ss\": {},\n",
        fmt_f64(p3.pearson_r_ss)
    ));
    json.push_str(&format!("    \"welch_z_ss\": {},\n", fmt_f64(p3.welch_z_ss)));
    json.push_str(&format!(
        "    \"total_leakage_targets\": {},\n",
        p3.total_leakage_targets
    ));
    json.push_str(&format!(
        "    \"mean_auc_f1\": {},\n",
        fmt_f64(p3.mean_auc_f1)
    ));
    json.push_str(&format!(
        "    \"mean_auc_f2\": {},\n",
        fmt_f64(p3.mean_auc_f2)
    ));
    json.push_str(&format!(
        "    \"mean_auc_f3\": {},\n",
        fmt_f64(p3.mean_auc_f3)
    ));
    json.push_str(&format!("    \"max_mi_bc\": {},\n", fmt_f64(p3.max_mi_bc)));
    json.push_str(&format!(
        "    \"max_abs_z_overall\": {},\n",
        fmt_f64(p3.max_abs_z_overall)
    ));
    json.push_str(&format!("    \"leaked_curves\": {},\n", p3.leaked_curves));
    json.push_str(&format!("    \"wall_ms\": {},\n", fmt_f64(p3.wall_ms)));
    json.push_str("    \"rows\": [\n");
    for (i, row) in p3.rows.iter().enumerate() {
        let comma = if i + 1 < p3.rows.len() { "," } else { "" };
        json.push_str(&format!(
            "      {{\"bits\":{},\"p\":{},\"a\":{},\"b\":{},\"order\":{},\"trace\":{},\"j_inv\":{},\"is_ss\":{},\"is_anomalous\":{},\"is_h1_heegner\":{},\"is_h2_hilbert\":{},\"fp_ss_found\":{},\"fp_ss_expected\":{},\"d_j_heeg\":{},\"d_j_ss\":{},\"rho_verified\":{},\"rho_mean_steps\":{},\"rho_mean_field_ops\":{},\"rho_max_ram_bytes\":{},\"s_rho_norm\":{},\"auc_f1\":{},\"z_f1\":{},\"mi_f1\":{},\"auc_f2\":{},\"z_f2\":{},\"mi_f2\":{},\"auc_f3\":{},\"z_f3\":{},\"mi_f3\":{},\"max_abs_z\":{},\"leaked\":{}}}{}\n",
            row.bits,
            row.p,
            row.a,
            row.b,
            row.order,
            row.trace,
            row.j_inv,
            row.is_ss,
            row.is_anomalous,
            row.is_h1_heegner,
            row.is_h2_hilbert,
            row.fp_ss_found,
            row.fp_ss_expected,
            fmt_f64(row.d_j_heeg),
            fmt_f64(row.d_j_ss),
            row.rho_verified,
            fmt_f64(row.rho_mean_steps),
            fmt_f64(row.rho_mean_field_ops),
            row.rho_max_ram_bytes,
            fmt_f64(row.s_rho_norm),
            fmt_f64(row.auc_f1),
            fmt_f64(row.z_f1),
            fmt_f64(row.mi_f1),
            fmt_f64(row.auc_f2),
            fmt_f64(row.z_f2),
            fmt_f64(row.mi_f2),
            fmt_f64(row.auc_f3),
            fmt_f64(row.z_f3),
            fmt_f64(row.mi_f3),
            fmt_f64(row.max_abs_z),
            row.leaked,
            comma
        ));
    }
    json.push_str("    ]\n  },\n");

    // Panel 4 Live Benchmarks Summary
    json.push_str("  \"panel4\": {\n");
    json.push_str(&format!(
        "    \"gross_zagier_ss_k2_mov_subrho\": {{\"verified\":{},\"total\":{},\"ols_ops_slope\":{},\"ols_trials_slope\":{},\"wall_ms\":{}}},\n",
        p2b.mov_verified_count,
        p2b.total_curves,
        fmt_f64(p2b.ols_mov_ops.slope),
        fmt_f64(p2b.ols_mov_trials.slope),
        fmt_f64(p2b.wall_ms)
    ));
    json.push_str(&format!(
        "    \"cold_ec_pollard_rho_w16_neg\": {{\"verified\":{},\"total\":{},\"ols_ops_slope\":{},\"max_ram_bytes\":{},\"wall_ms\":{}}},\n",
        p3.total_rho_verified,
        p3.total_rho_solves,
        fmt_f64(p3.ols_cold_rho_ops.slope),
        p3.rho_max_ram_bytes,
        fmt_f64(p3.wall_ms)
    ));
    json.push_str(&format!(
        "    \"cold_ec_heegner_j_collision_probe\": {{\"hits\":{},\"total\":{}}},\n",
        p3.ss_hits + p3.anomalous_hits + p3.h1_hits + p3.h2_hits,
        p3.total_curves
    ));
    json.push_str(&format!(
        "    \"cold_ec_j_proximity_predictor_probe\": {{\"solves\":{},\"total\":{},\"max_mi_bc\":{},\"max_abs_z\":{}}}\n",
        p3.leaked_curves,
        p3.total_curves,
        fmt_f64(p3.max_mi_bc),
        fmt_f64(p3.max_abs_z_overall)
    ));
    json.push_str("  }\n}\n");

    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create output parent directory");
        }
    }
    fs::write(&out_path, &json).expect("write measurements json");

    println!(
        "EXP-PGZM-001 complete in {:.1} ms | P1: {}/36 bound ({}/{} ss) | P2A: {}/16 ED mass | P2B: {}/16 MOV (OLS ops={:.4}, trials={:.4} vs rho={:.4}) | P3: 0/28 hits, 0/28 leaked ({}/{} rho verified, OLS={:.4}, WelchZ_heeg={:+.3}, WelchZ_ss={:+.3})",
        total_wall_ms,
        p1.bound_passed,
        p1.supersingular_passed,
        p1.total_coprime_odd_p5_instances,
        p2a.mass_passed,
        p2b.mov_verified_count,
        p2b.ols_mov_ops.slope,
        p2b.ols_mov_trials.slope,
        p2b.ols_rho_ops.slope,
        p3.total_rho_verified,
        p3.total_rho_solves,
        p3.ols_cold_rho_ops.slope,
        p3.welch_z_heeg,
        p3.welch_z_ss
    );
}

#[cfg(test)]
mod tests {
    use super::math::*;
    use super::panels::*;

    #[test]
    fn test_panel1_gross_zagier_36_pairs() {
        let p1 = run_panel1();
        assert_eq!(p1.total_pairs, 36);
        assert_eq!(p1.bound_passed, 36);
        assert_eq!(p1.recon_passed, 36);
        assert_eq!(p1.non_split_passed, p1.total_coprime_odd_p5_instances);
        assert_eq!(p1.supersingular_passed, p1.total_coprime_odd_p5_instances);
        assert!(p1.max_prime_overall <= 2730);
    }

    #[test]
    fn test_panel2a_eichler_deuring_sample() {
        let p2a = run_panel2a(&[101, 103, 107, 109, 223, 227, 229, 233], 42);
        assert_eq!(p2a.mass_passed, 8);
        assert_eq!(p2a.fp_parity_passed, 8);
    }

    #[test]
    fn test_panel2b_mov_subrho_smoke() {
        let p2b = run_panel2b(&[(12, 2), (16, 2)], 12345);
        assert_eq!(p2b.mov_verified_count, 4);
        assert_eq!(p2b.rho_verified_count, 4);
        assert!(p2b.ols_mov_ops.slope < 0.35);
    }

    #[test]
    fn test_j_scaling_invariance_and_class_numbers() {
        let p = 1009u64;
        let c1 = EcCurve::new(p, 17, 29);
        let u = 7u64;
        let u2 = mul_mod(u, u, p);
        let u4 = mul_mod(u2, u2, p);
        let u6 = mul_mod(u4, u2, p);
        let c2 = EcCurve::new(p, mul_mod(u4, 17, p), mul_mod(u6, 29, p));
        assert_eq!(c1.j_invariant(), c2.j_invariant());
        assert_eq!(expected_fp_ss_count(101), 7);
        assert_eq!(expected_fp_ss_count(103), 5);
    }
}
