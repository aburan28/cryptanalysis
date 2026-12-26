#![forbid(unsafe_code)]

//! Wave 104C (`PRIME-DINUR-SHAMIR-CUBE-HIGHER-ORDER-DIFF-EC-WALL-20261225`, `EXP-PCUB-001`):
//! Zero-dependency Rust harness evaluating Dinur-Shamir Cube Attacks and
//! Knudsen-Wagner Higher-Order Differentials on F_p/F_2 positive controls vs
//! cold prime-order elliptic curves E(F_p) and matched W=16 Pollard rho.

mod ec;
mod panel1;
mod panel2;
mod panel3;
mod panel4;
mod prng;

use crate::prng::SeedsConfig;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn build_json(
    p1: &panel1::Panel1Result,
    p2: &panel2::Panel2Result,
    p3a: &panel3::Panel3AResult,
    p3b: &panel3::Panel3BResult,
    p4: &panel4::Panel4Result,
    elapsed_s: f64,
    falsifier_triggered: bool,
) -> String {
    let mut s = String::with_capacity(65536);
    s.push_str("{\n");
    s.push_str("  \"experiment\": \"PRIME-DINUR-SHAMIR-CUBE-HIGHER-ORDER-DIFF-EC-WALL-20261225\",\n");
    s.push_str("  \"experiment_id\": \"EXP-PCUB-001\",\n");
    s.push_str("  \"wave\": \"104C\",\n");
    s.push_str(&format!("  \"elapsed_s\": {:.6},\n", elapsed_s));
    s.push_str(&format!("  \"falsifier_triggered\": {},\n", falsifier_triggered));

    // Panel 1
    s.push_str("  \"panel1\": {\n");
    s.push_str(&format!("    \"fp_total\": {},\n", p1.fp_total));
    s.push_str(&format!("    \"fp_zero_sum_verified\": {},\n", p1.fp_zero_sum_verified));
    s.push_str(&format!("    \"fp_zero_sum_checks_total\": {},\n", p1.fp_zero_sum_checks_total));
    s.push_str(&format!("    \"fp_zero_sum_exceptions\": {},\n", p1.fp_zero_sum_exceptions));
    s.push_str(&format!("    \"fp_key_recovered\": {},\n", p1.fp_key_recovered));
    s.push_str(&format!("    \"fp_ols_within_deg_mean\": {:.6},\n", p1.fp_ols_within_deg_mean));
    s.push_str(&format!("    \"fp_ols_pooled\": {:.6},\n", p1.fp_ols_pooled));
    s.push_str("    \"fp_ols_by_deg\": [");
    for (i, &(d, sl)) in p1.fp_ols_by_deg.iter().enumerate() {
        if i > 0 {
            s.push_str(", ");
        }
        s.push_str(&format!("{{\"deg\": {}, \"ols\": {:.6}}}", d, sl));
    }
    s.push_str("],\n");
    s.push_str(&format!("    \"f2_total\": {},\n", p1.f2_total));
    s.push_str(&format!("    \"f2_key_recovered\": {},\n", p1.f2_key_recovered));
    s.push_str(&format!("    \"f2_zero_sum_verified\": {},\n", p1.f2_zero_sum_verified));
    s.push_str("    \"fp_rows\": [\n");
    for (i, r) in p1.fp_rows.iter().enumerate() {
        let comma = if i + 1 < p1.fp_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"prime_idx\": {}, \"bits\": {}, \"p\": {}, \"deg\": {}, \"zero_sum_passed\": {}, \"zero_sum_checks\": {}, \"c1_matches\": {}, \"key_recovered\": {}, \"online_evals\": {}, \"total_evals\": {}}}{}\n",
            r.prime_idx, r.bits, r.p, r.deg, r.zero_sum_passed, r.zero_sum_checks,
            r.superpoly_c1_matches_theory, r.key_recovered, r.online_evals, r.total_evals, comma
        ));
    }
    s.push_str("    ],\n");
    s.push_str("    \"f2_rows\": [\n");
    for (i, r) in p1.f2_rows.iter().enumerate() {
        let comma = if i + 1 < p1.f2_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"instance_idx\": {}, \"key_bits\": {}, \"deg\": {}, \"linearity_ok\": {}, \"zero_sum_passed\": {}, \"key_recovered\": {}, \"online_evals\": {}, \"total_evals\": {}}}{}\n",
            r.instance_idx, r.key_bits, r.deg, r.linearity_checks_passed, r.zero_sum_passed,
            r.key_recovered, r.online_evals, r.total_evals, comma
        ));
    }
    s.push_str("    ]\n");
    s.push_str("  },\n");

    // Panel 2
    s.push_str("  \"panel2\": {\n");
    s.push_str(&format!("    \"total_primes\": {},\n", p2.total_primes));
    s.push_str(&format!("    \"quad_recovered_count\": {},\n", p2.quad_recovered_count));
    s.push_str(&format!("    \"cubic_recovered_count\": {},\n", p2.cubic_recovered_count));
    s.push_str(&format!("    \"birthday_total_trials\": {},\n", p2.birthday_total_trials));
    s.push_str(&format!("    \"birthday_verified_count\": {},\n", p2.birthday_verified_count));
    s.push_str(&format!("    \"ols_quad\": {:.6},\n", p2.ols_quad));
    s.push_str(&format!("    \"ols_cubic\": {:.6},\n", p2.ols_cubic));
    s.push_str(&format!("    \"ols_birthday\": {:.6},\n", p2.ols_birthday));
    s.push_str(&format!("    \"speedup_20b_quad\": {:.3},\n", p2.speedup_20b_quad));
    s.push_str(&format!("    \"speedup_20b_cubic\": {:.3},\n", p2.speedup_20b_cubic));
    s.push_str("    \"rows\": [\n");
    for (i, r) in p2.rows.iter().enumerate() {
        let comma = if i + 1 < p2.rows.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"prime_idx\": {}, \"bits\": {}, \"p\": {}, \"quad_recovered\": {}, \"quad_evals\": {}, \"cubic_recovered\": {}, \"cubic_evals\": {}, \"birthday_verified\": {}, \"birthday_mean_steps\": {:.3}, \"quad_speedup\": {:.3}, \"cubic_speedup\": {:.3}}}{}\n",
            r.prime_idx, r.bits, r.p, r.quad_recovered, r.quad_evals, r.cubic_recovered,
            r.cubic_evals, r.birthday_verified, r.birthday_mean_steps, r.quad_speedup, r.cubic_speedup, comma
        ));
    }
    s.push_str("    ]\n");
    s.push_str("  },\n");

    // Panel 3A
    s.push_str("  \"panel3a\": {\n");
    s.push_str(&format!("    \"total_curves\": {},\n", p3a.total_curves));
    s.push_str(&format!("    \"curves_zero_free_r_le_16\": {},\n", p3a.curves_zero_free_r_le_16));
    s.push_str(&format!("    \"curves_deg_ge_nm3\": {},\n", p3a.curves_deg_ge_nm3));
    s.push_str(&format!("    \"curves_palindromic_top_zero\": {},\n", p3a.curves_palindromic_top_zero));
    s.push_str(&format!("    \"mean_ratio_x_to_nm2\": {:.6},\n", p3a.mean_ratio_x_to_nm2));
    s.push_str(&format!("    \"mean_ratio_full_to_nm1\": {:.6},\n", p3a.mean_ratio_full_to_nm1));
    s.push_str(&format!("    \"mean_ratio_rand_to_nm2\": {:.6},\n", p3a.mean_ratio_rand_to_nm2));
    s.push_str(&format!("    \"mean_zero_rate_r_le_16\": {:.6},\n", p3a.mean_zero_rate_r_le_16));
    s.push_str(&format!("    \"mean_expected_inv_p\": {:.6},\n", p3a.mean_expected_inv_p));
    s.push_str(&format!("    \"ols_deg_x_vs_n\": {:.6},\n", p3a.ols_deg_x_vs_n));
    s.push_str(&format!("    \"r2_deg_x_vs_n\": {:.6},\n", p3a.r2_deg_x_vs_n));
    s.push_str(&format!("    \"ols_deg_full_vs_n\": {:.6},\n", p3a.ols_deg_full_vs_n));
    s.push_str(&format!("    \"r2_deg_full_vs_n\": {:.6},\n", p3a.r2_deg_full_vs_n));
    s.push_str("    \"rows\": [\n");
    for (i, r) in p3a.rows.iter().enumerate() {
        let comma = if i + 1 < p3a.rows.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"curve_idx\": {}, \"p\": {}, \"n\": {}, \"a\": {}, \"b\": {}, \"any_vanished_r_le_16\": {}, \"zero_count_r_le_16\": {}, \"total_entries_r_le_16\": {}, \"zero_rate_r_le_16\": {:.6}, \"expected_inv_p\": {:.6}, \"palindromic_top_zero\": {}, \"deg_delta_x_affine\": {}, \"deg_delta_y_affine\": {}, \"deg_delta_x_full_cyclic\": {}, \"deg_delta_rand_perm\": {}, \"ratio_x_to_nm2\": {:.6}, \"ratio_full_to_nm1\": {:.6}}}{}\n",
            r.curve_idx, r.p, r.n, r.a, r.b, r.any_vanished_r_le_16, r.zero_count_r_le_16,
            r.total_entries_r_le_16, r.zero_rate_r_le_16, r.expected_inv_p, r.palindromic_top_zero,
            r.deg_delta_x_affine, r.deg_delta_y_affine, r.deg_delta_x_full_cyclic,
            r.deg_delta_rand_perm, r.ratio_x_to_nm2, r.ratio_full_to_nm1, comma
        ));
    }
    s.push_str("    ]\n");
    s.push_str("  },\n");

    // Panel 3B
    s.push_str("  \"panel3b\": {\n");
    s.push_str(&format!("    \"total_curves\": {},\n", p3b.total_curves));
    s.push_str(&format!("    \"total_targets\": {},\n", p3b.total_targets));
    s.push_str(&format!("    \"curves_vanished\": {},\n", p3b.curves_vanished));
    s.push_str(&format!("    \"curves_solved\": {},\n", p3b.curves_solved));
    s.push_str(&format!("    \"overall_mean_auc_lsb\": {:.6},\n", p3b.overall_mean_auc_lsb));
    s.push_str(&format!("    \"overall_mean_auc_msb\": {:.6},\n", p3b.overall_mean_auc_msb));
    s.push_str(&format!("    \"overall_mean_mi_bc_bits\": {:.6},\n", p3b.overall_mean_mi_bc_bits));
    s.push_str(&format!("    \"overall_max_abs_z\": {:.4},\n", p3b.overall_max_abs_z));
    s.push_str("    \"dim_stats\": [\n");
    for (i, d) in p3b.dim_stats.iter().enumerate() {
        let comma = if i + 1 < p3b.dim_stats.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"dim\": {}, \"total_targets\": {}, \"fp_zero_count\": {}, \"fp_zero_rate\": {:.6}, \"expected_inv_p_mean\": {:.6}, \"f2_zero_count\": {}, \"f2_zero_rate\": {:.6}, \"f2_z_vs_half\": {:.4}, \"superpoly_solves\": {}, \"mean_auc_lsb\": {:.6}, \"mean_auc_msb\": {:.6}, \"mean_mi_bc_bits\": {:.6}, \"max_abs_z\": {:.4}}}{}\n",
            d.dim, d.total_targets, d.fp_zero_count, d.fp_zero_rate, d.expected_inv_p_mean,
            d.f2_zero_count, d.f2_zero_rate, d.f2_z_vs_half, d.superpoly_solves,
            d.mean_auc_lsb, d.mean_auc_msb, d.mean_mi_bc_bits, d.max_abs_z, comma
        ));
    }
    s.push_str("    ],\n");
    s.push_str("    \"curve_rows\": [\n");
    for (i, r) in p3b.curve_rows.iter().enumerate() {
        let comma = if i + 1 < p3b.curve_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"curve_idx\": {}, \"bits\": {}, \"p\": {}, \"n\": {}, \"a\": {}, \"b\": {}, \"any_vanished\": {}, \"cold_solves\": {}, \"mean_fp_zero_rate\": {:.6}, \"mean_f2_zero_rate\": {:.6}, \"mean_auc_lsb\": {:.6}, \"mean_auc_msb\": {:.6}, \"mean_mi_bc_bits\": {:.6}, \"max_abs_z\": {:.4}}}{}\n",
            r.curve_idx, r.bits, r.p, r.n, r.a, r.b, r.any_vanished, r.cold_solves,
            r.mean_fp_zero_rate, r.mean_f2_zero_rate, r.mean_auc_lsb, r.mean_auc_msb,
            r.mean_mi_bc_bits, r.max_abs_z, comma
        ));
    }
    s.push_str("    ]\n");
    s.push_str("  },\n");

    // Panel 4
    s.push_str("  \"panel4\": {\n");
    s.push_str(&format!("    \"total_rho_trials\": {},\n", p4.total_rho_trials));
    s.push_str(&format!("    \"total_rho_verified\": {},\n", p4.total_rho_verified));
    s.push_str(&format!("    \"rho_ols_slope\": {:.6},\n", p4.rho_ols_slope));
    s.push_str(&format!("    \"rho_ols_r2\": {:.6},\n", p4.rho_ols_r2));
    s.push_str(&format!("    \"rho_mean_s\": {:.6},\n", p4.rho_mean_s));
    s.push_str(&format!("    \"rho_ram_bytes\": {},\n", p4.rho_ram_bytes));
    s.push_str("    \"rho_rows\": [\n");
    for (i, r) in p4.rho_rows.iter().enumerate() {
        let comma = if i + 1 < p4.rho_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"curve_idx\": {}, \"bits\": {}, \"p\": {}, \"n\": {}, \"trials\": {}, \"verified\": {}, \"mean_steps\": {:.3}, \"mean_s_over_sqrt_n\": {:.6}, \"restarts\": {}}}{}\n",
            r.curve_idx, r.bits, r.p, r.n, r.trials, r.verified, r.mean_steps, r.mean_s_over_sqrt_n, r.restarts, comma
        ));
    }
    s.push_str("    ]\n");
    s.push_str("  }\n");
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
            other => panic!("unknown arg: {}", other),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty(), "missing --seeds");
    assert!(!out_path.is_empty(), "missing --out");

    let seeds_text = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");
    let cfg = SeedsConfig::from_json(&seeds_text);

    let t0 = Instant::now();
    let p1 = panel1::run_panel1(cfg.panel1_fp_polys, cfg.panel1_f2_cubes);
    let p2 = panel2::run_panel2(cfg.panel2_quad_cubic, cfg.panel2_birthday_walk);
    let p3a = panel3::run_panel3a(cfg.panel3a_small_curves, cfg.panel3a_rand_perms);
    let p3b = panel3::run_panel3b(cfg.panel3b_cold_curves, cfg.panel3b_cold_targets);
    let p4 = panel4::run_panel4(&p3b.curves, cfg.panel4_pollard_rho);
    let elapsed_s = t0.elapsed().as_secs_f64();

    let falsifier_triggered = p1.fp_zero_sum_verified != 48
        || p1.fp_key_recovered != 48
        || p1.f2_key_recovered != 24
        || p2.quad_recovered_count != 24
        || p2.cubic_recovered_count != 24
        || p3a.curves_zero_free_r_le_16 != 16
        || p3a.curves_deg_ge_nm3 != 16
        || p3b.curves_vanished != 0
        || p3b.curves_solved != 0
        || p3b.overall_max_abs_z >= 5.0
        || p3b.overall_mean_mi_bc_bits >= 0.05
        || p4.total_rho_verified != 112;

    let json = build_json(&p1, &p2, &p3a, &p3b, &p4, elapsed_s, falsifier_triggered);
    let out = Path::new(&out_path);
    if let Some(parent) = out.parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(out, json).expect("failed to write results.json");

    println!(
        "Wave 104C EXP-PCUB-001 complete in {:.3}s | falsifier={}",
        elapsed_s, falsifier_triggered
    );
    println!(
        "  P1: F_p zero-sum {}/{} ({} checks, {} exc), key-rec {}/{} (within-deg OLS={:.4}, pooled={:.4}) | F_2 {}/{} rec, {}/{} zero-sum",
        p1.fp_zero_sum_verified, p1.fp_total, p1.fp_zero_sum_checks_total, p1.fp_zero_sum_exceptions,
        p1.fp_key_recovered, p1.fp_total, p1.fp_ols_within_deg_mean, p1.fp_ols_pooled,
        p1.f2_key_recovered, p1.f2_total, p1.f2_zero_sum_verified, p1.f2_total
    );
    println!(
        "  P2: Quad {}/{} (2 evals, OLS={:.4}, {:.1}x@20b) | Cubic {}/{} (3 evals, OLS={:.4}, {:.1}x@20b) | Birthday {}/{} (OLS={:.4})",
        p2.quad_recovered_count, p2.total_primes, p2.ols_quad, p2.speedup_20b_quad,
        p2.cubic_recovered_count, p2.total_primes, p2.ols_cubic, p2.speedup_20b_cubic,
        p2.birthday_verified_count, p2.birthday_total_trials, p2.ols_birthday
    );
    println!(
        "  P3A: {}/{} zero-free r<=16 (zero_rate={:.5} vs 1/p={:.5}), {}/{} deg_Delta>=N-3 (ratio={:.5}, full={:.5}, rand={:.5}, OLS={:.4}, R2={:.6})",
        p3a.curves_zero_free_r_le_16, p3a.total_curves, p3a.mean_zero_rate_r_le_16, p3a.mean_expected_inv_p,
        p3a.curves_deg_ge_nm3, p3a.total_curves, p3a.mean_ratio_x_to_nm2, p3a.mean_ratio_full_to_nm1,
        p3a.mean_ratio_rand_to_nm2, p3a.ols_deg_x_vs_n, p3a.r2_deg_x_vs_n
    );
    println!(
        "  P3B: {}/{} vanished, {}/{} solves across {} targets | AUC_LSB={:.4}, AUC_MSB={:.4}, MI_bc={:.5}b, max|Z|={:.3}",
        p3b.curves_vanished, p3b.total_curves, p3b.curves_solved, p3b.total_curves, p3b.total_targets,
        p3b.overall_mean_auc_lsb, p3b.overall_mean_auc_msb, p3b.overall_mean_mi_bc_bits, p3b.overall_max_abs_z
    );
    println!(
        "  P4: W=16 Neg Rho {}/{} verified (OLS={:.4}, R2={:.4}, mean S={:.3}, RAM={}B)",
        p4.total_rho_verified, p4.total_rho_trials, p4.rho_ols_slope, p4.rho_ols_r2, p4.rho_mean_s, p4.rho_ram_bytes
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ec::{gen_small_prime_order_curve, Point};
    use crate::panel1::{eval_poly_mod, fp_cube_sum, solve_f2_linear};
    use crate::panel3::newton_forward_table_stats;
    use crate::panel4::pollard_rho_w16_neg;
    use crate::prng::{inv_mod, mul_mod, sub_mod, SplitMix64};

    #[test]
    fn test_fp_higher_order_diff_vanishes_and_recovers() {
        let p = 65537u64;
        let coeffs = [17u64, 42, 105, 777, 13]; // degree 4
        let shifts5 = [3u64, 7, 11, 19, 23];
        let (zs, cnt) = fp_cube_sum(|x| eval_poly_mod(&coeffs, x, p), 12345, &shifts5, p);
        assert_eq!(zs, 0);
        assert_eq!(cnt, 32);

        let shifts3 = [5u64, 9, 13];
        let (c0, _) = fp_cube_sum(|x| eval_poly_mod(&coeffs, x, p), 0, &shifts3, p);
        let (s1, _) = fp_cube_sum(|x| eval_poly_mod(&coeffs, x, p), 1, &shifts3, p);
        let c1 = sub_mod(s1, c0, p);
        let secret_k = 54321u64;
        let (sk, _) = fp_cube_sum(|x| eval_poly_mod(&coeffs, x, p), secret_k, &shifts3, p);
        let k_rec = mul_mod(sub_mod(sk, c0, p), inv_mod(c1, p).unwrap(), p);
        assert_eq!(k_rec, secret_k);
    }

    #[test]
    fn test_f2_gaussian_solver() {
        let mat = [0b1011u32, 0b0110, 0b1100, 0b0011];
        let secret = 0b1010u32;
        let mut rhs = 0u32;
        for (i, &row) in mat.iter().enumerate() {
            if (row & secret).count_ones() & 1 == 1 {
                rhs |= 1u32 << i;
            }
        }
        assert_eq!(solve_f2_linear(&mat, rhs, 4), Some(secret));
    }

    #[test]
    fn test_ec_palindromic_newton_symmetry_and_rho() {
        let mut rng = SplitMix64::new(42);
        let curve = gen_small_prime_order_curve(&mut rng, 199);
        assert!(curve.n < 199);
        assert_eq!(curve.mul(curve.n, curve.g), Point::Infinity);

        let mut xs = Vec::with_capacity((curve.n - 1) as usize);
        let mut cur = curve.g;
        for _ in 1..curve.n {
            xs.push(ec::Curve::x_or_zero(cur));
            cur = curve.add(cur, curve.g);
        }
        // Negation symmetry: x([k]G) == x([N-k]G)
        for i in 0..xs.len() {
            assert_eq!(xs[i], xs[xs.len() - 1 - i]);
        }
        let (deg, pal_top_zero, _, _, any_van) = newton_forward_table_stats(&xs, curve.p, 10);
        assert!(pal_top_zero);
        assert!(!any_van);
        assert!(deg >= (curve.n as usize) - 3);

        // Verify W=16 negation Pollard rho recovers a secret scalar
        let k_true = 73u64 % (curve.n - 1) + 1;
        let q = curve.mul(k_true, curve.g);
        let (rec, _, _) = pollard_rho_w16_neg(&curve, q, &mut rng);
        assert_eq!(rec, Some(k_true));
    }
}
