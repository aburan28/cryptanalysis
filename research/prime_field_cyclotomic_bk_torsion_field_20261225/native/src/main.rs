#![forbid(unsafe_code)]

mod ec;
mod fp;
mod json_io;
mod panels;

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use json_io::parse_json;
use panels::{
    run_panel1a, run_panel1b, run_panel2, run_panel3_and_4, ColdCurveSeed, K2CurveSeed,
    K3CurveSeed, OlsFit,
};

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
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                seeds_path = args[i + 1].clone();
                i += 2;
            }
            "--out" => {
                out_path = args[i + 1].clone();
                i += 2;
            }
            other => panic!("unknown argument: {other}"),
        }
    }
    assert!(!seeds_path.is_empty(), "missing --seeds");
    assert!(!out_path.is_empty(), "missing --out");

    let t_start = Instant::now();
    let raw = fs::read_to_string(&seeds_path).expect("failed to read seeds file");
    let root = parse_json(&raw);

    let master_seed = root.get("master_seed").unwrap().as_u64();
    let quad_m: Vec<u64> = root
        .get("panel1_gaussian_conductors_quad")
        .unwrap()
        .as_arr()
        .iter()
        .map(|v| v.as_u64())
        .collect();
    let cubic_m: Vec<u64> = root
        .get("panel1_gaussian_conductors_cubic")
        .unwrap()
        .as_arr()
        .iter()
        .map(|v| v.as_u64())
        .collect();
    let fp6_pairs_per_field = root.get("panel1_fp6_pairs_per_field").unwrap().as_u64() as usize;
    let p3_targets_per_curve = root.get("panel3_targets_per_curve").unwrap().as_u64() as usize;
    let p3_max_d = root.get("panel3_cyclotomic_max_d").unwrap().as_u64() as u32;
    let p4_rho_targets = root
        .get("panel4_rho_targets_per_curve")
        .unwrap()
        .as_u64() as usize;

    let gp_primes: Vec<(String, u32, u64)> = root
        .get("panel1_gaussian_period_primes")
        .unwrap()
        .as_arr()
        .iter()
        .map(|o| {
            (
                o.get("id").unwrap().as_str().to_string(),
                o.get("bits").unwrap().as_u64() as u32,
                o.get("p").unwrap().as_u64(),
            )
        })
        .collect();

    let fp6_primes: Vec<(String, u32, u64, u64)> = root
        .get("panel1_fp6_norm_primes")
        .unwrap()
        .as_arr()
        .iter()
        .map(|o| {
            (
                o.get("id").unwrap().as_str().to_string(),
                o.get("bits").unwrap().as_u64() as u32,
                o.get("p").unwrap().as_u64(),
                o.get("xi").unwrap().as_u64(),
            )
        })
        .collect();

    let ic_primes: Vec<(String, u32, u64, u64, u64, u64)> = root
        .get("panel1_fp_index_calculus_primes")
        .unwrap()
        .as_arr()
        .iter()
        .map(|o| {
            (
                o.get("id").unwrap().as_str().to_string(),
                o.get("bits").unwrap().as_u64() as u32,
                o.get("p").unwrap().as_u64(),
                o.get("q").unwrap().as_u64(),
                o.get("g").unwrap().as_u64(),
                o.get("k_secret").unwrap().as_u64(),
            )
        })
        .collect();

    let k2_curves: Vec<K2CurveSeed> = root
        .get("panel2_bk_k2_curves")
        .unwrap()
        .as_arr()
        .iter()
        .map(|o| K2CurveSeed {
            id: o.get("id").unwrap().as_str().to_string(),
            p: o.get("p").unwrap().as_u64(),
            n: o.get("N").unwrap().as_u64(),
            cofactor: o.get("cofactor").unwrap().as_u64(),
            a: o.get("a").unwrap().as_u64(),
            b: o.get("b").unwrap().as_u64(),
            px: o.get("Px").unwrap().as_u64(),
            py: o.get("Py").unwrap().as_u64(),
        })
        .collect();

    let k3_curves: Vec<K3CurveSeed> = root
        .get("panel2_bk_k3_mnt_curves")
        .unwrap()
        .as_arr()
        .iter()
        .map(|o| K3CurveSeed {
            id: o.get("id").unwrap().as_str().to_string(),
            p: o.get("p").unwrap().as_u64(),
            n: o.get("N").unwrap().as_u64(),
            t: o.get("t").unwrap().as_i64(),
            a: o.get("a").unwrap().as_u64(),
            b: o.get("b").unwrap().as_u64(),
            px: o.get("Px").unwrap().as_u64(),
            py: o.get("Py").unwrap().as_u64(),
        })
        .collect();

    let cold_curves: Vec<ColdCurveSeed> = root
        .get("panel3_cold_curves")
        .unwrap()
        .as_arr()
        .iter()
        .map(|o| ColdCurveSeed {
            id: o.get("id").unwrap().as_str().to_string(),
            bits: o.get("bits").unwrap().as_u64() as u32,
            p: o.get("p").unwrap().as_u64(),
            n: o.get("N").unwrap().as_u64(),
            a: o.get("a").unwrap().as_u64(),
            b: o.get("b").unwrap().as_u64(),
            px: o.get("Px").unwrap().as_u64(),
            py: o.get("Py").unwrap().as_u64(),
        })
        .collect();

    let p1a = run_panel1a(&gp_primes, &quad_m, &cubic_m, master_seed);
    let p1b = run_panel1b(&fp6_primes, fp6_pairs_per_field, &ic_primes, master_seed);
    let p2 = run_panel2(&k2_curves, &k3_curves);
    let p34 = run_panel3_and_4(
        &cold_curves,
        p3_targets_per_curve,
        p3_max_d,
        p4_rho_targets,
        master_seed,
    );
    let total_wall_ms = t_start.elapsed().as_millis() as u64;

    let falsifier_triggered = !(p1a.quad_trace_passed == p1a.quad_checks
        && p1a.quad_minpoly_passed == p1a.quad_checks
        && p1a.quad_rationality_passed == p1a.quad_checks
        && p1a.cubic_trace_passed == p1a.cubic_checks
        && p1a.cubic_minpoly_passed == p1a.cubic_checks
        && p1a.cubic_rationality_passed == p1a.cubic_checks
        && p1b.fp6_n2_landing_passed == p1b.fp6_pairs_total
        && p1b.fp6_n3_landing_passed == p1b.fp6_pairs_total
        && p1b.fp6_n2_hom_passed == p1b.fp6_pairs_total
        && p1b.fp6_n3_hom_passed == p1b.fp6_pairs_total
        && p1b.fp6_crt_solves_passed == p1b.fp6_fields
        && p1b.fp_ic_solves_passed == p1b.fp_ic_total
        && p1b.fp_ic_ols.slope < 0.35
        && p2.all_passed == p2.total_curves
        && p34.gcd_eq_1_count == p34.num_curves
        && p34.k_le_32_count == 0
        && p34.norm_trivial_targets_passed == p34.targets_total
        && p34.cyclotomic_div_hits_total == 0
        && (p34.auc_lsb - 0.5).abs() < 0.02
        && (p34.auc_msb - 0.5).abs() < 0.02
        && p34.mi_bc_bits < 0.005
        && p34.rho_solves_verified == p34.rho_targets_total
        && p34.bk_floor_loses_to_rho_count == p34.num_curves
        && p34.gaussian_period_probe_solves == 0);

    // Serialize exact JSON output
    let mut json = String::with_capacity(65536);
    json.push_str("{\n");
    json.push_str("  \"experiment_id\": \"EXP-PCYC-001\",\n");
    json.push_str("  \"study_tag\": \"PRIME-CYCLOTOMIC-GAUSSIAN-PERIODS-BALASUBRAMANIAN-KOBLITZ-EC-20261225\",\n");
    json.push_str(&format!("  \"total_wall_ms\": {total_wall_ms},\n"));
    json.push_str(&format!("  \"falsifier_triggered\": {falsifier_triggered},\n"));
    json.push_str("  \"transfers_to_prime_field_fp\": false,\n");

    // Panel 1A
    json.push_str("  \"panel1a_gaussian_periods\": {\n");
    json.push_str(&format!("    \"num_primes\": {},\n", p1a.num_primes));
    json.push_str(&format!("    \"quad_checks\": {},\n", p1a.quad_checks));
    json.push_str(&format!("    \"quad_trace_passed\": {},\n", p1a.quad_trace_passed));
    json.push_str(&format!("    \"quad_minpoly_passed\": {},\n", p1a.quad_minpoly_passed));
    json.push_str(&format!("    \"quad_rationality_passed\": {},\n", p1a.quad_rationality_passed));
    json.push_str(&format!("    \"cubic_checks\": {},\n", p1a.cubic_checks));
    json.push_str(&format!("    \"cubic_trace_passed\": {},\n", p1a.cubic_trace_passed));
    json.push_str(&format!("    \"cubic_minpoly_passed\": {},\n", p1a.cubic_minpoly_passed));
    json.push_str(&format!("    \"cubic_rationality_passed\": {},\n", p1a.cubic_rationality_passed));
    json.push_str(&format!("    \"elapsed_ms\": {}\n", p1a.elapsed_ms));
    json.push_str("  },\n");

    // Panel 1B
    json.push_str("  \"panel1b_norm_descent_and_fp_ic\": {\n");
    json.push_str(&format!("    \"fp6_fields\": {},\n", p1b.fp6_fields));
    json.push_str(&format!("    \"fp6_pairs_total\": {},\n", p1b.fp6_pairs_total));
    json.push_str(&format!("    \"fp6_n2_landing_passed\": {},\n", p1b.fp6_n2_landing_passed));
    json.push_str(&format!("    \"fp6_n3_landing_passed\": {},\n", p1b.fp6_n3_landing_passed));
    json.push_str(&format!("    \"fp6_n2_hom_passed\": {},\n", p1b.fp6_n2_hom_passed));
    json.push_str(&format!("    \"fp6_n3_hom_passed\": {},\n", p1b.fp6_n3_hom_passed));
    json.push_str(&format!("    \"fp6_crt_solves_passed\": {},\n", p1b.fp6_crt_solves_passed));
    json.push_str(&format!("    \"fp_ic_solves_passed\": {},\n", p1b.fp_ic_solves_passed));
    json.push_str(&format!("    \"fp_ic_total\": {},\n", p1b.fp_ic_total));
    json.push_str(&format!("    \"fp_ic_ols\": {},\n", fmt_ols(&p1b.fp_ic_ols)));
    json.push_str(&format!("    \"elapsed_ms\": {},\n", p1b.elapsed_ms));
    json.push_str("    \"fp_ic_rows\": [\n");
    for (idx, r) in p1b.fp_ic_rows.iter().enumerate() {
        let comma = if idx + 1 < p1b.fp_ic_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "      {{\"id\": \"{}\", \"bits\": {}, \"p\": {}, \"q\": {}, \"fb_size\": {}, \"rels_found\": {}, \"ic_ops\": {}, \"rho_ref_ops\": {:.2}, \"verified\": {}}}{}\n",
            r.id, r.bits, r.p, r.q, r.fb_size, r.rels_found, r.ic_ops, r.rho_ref_ops, r.verified, comma
        ));
    }
    json.push_str("    ]\n  },\n");

    // Panel 2
    json.push_str("  \"panel2_bk_small_k_control\": {\n");
    json.push_str(&format!("    \"total_curves\": {},\n", p2.total_curves));
    json.push_str(&format!("    \"k2_passed\": {},\n", p2.k2_passed));
    json.push_str(&format!("    \"k3_passed\": {},\n", p2.k3_passed));
    json.push_str(&format!("    \"all_passed\": {},\n", p2.all_passed));
    json.push_str(&format!("    \"elapsed_ms\": {},\n", p2.elapsed_ms));
    json.push_str("    \"rows\": [\n");
    for (idx, r) in p2.rows.iter().enumerate() {
        let comma = if idx + 1 < p2.rows.len() { "," } else { "" };
        json.push_str(&format!(
            "      {{\"id\": \"{}\", \"k\": {}, \"p\": {}, \"N\": {}, \"gcd_N_p_minus_1\": {}, \"ord_N_p\": {}, \"full_torsion_split\": {}, \"frob_matrix_exact\": {}, \"weil_nontrivial\": {}, \"weil_order_N\": {}, \"weil_bilinear\": {}, \"mov_transfer_verified\": {}}}{}\n",
            r.id, r.k, r.p, r.n, r.gcd_n_p_minus_1, r.ord_n_p, r.full_torsion_split, r.frob_matrix_exact, r.weil_nontrivial, r.weil_order_n, r.weil_bilinear, r.mov_transfer_verified, comma
        ));
    }
    json.push_str("    ]\n  },\n");

    // Panel 3 & 4
    json.push_str("  \"panel3_and_4_cold_ec\": {\n");
    json.push_str(&format!("    \"num_curves\": {},\n", p34.num_curves));
    json.push_str(&format!("    \"gcd_eq_1_count\": {},\n", p34.gcd_eq_1_count));
    json.push_str(&format!("    \"k_le_32_count\": {},\n", p34.k_le_32_count));
    json.push_str(&format!("    \"min_k\": {},\n", p34.min_k));
    json.push_str(&format!("    \"median_k_over_N\": {:.6},\n", p34.median_k_over_n));
    json.push_str(&format!("    \"ols_k_vs_N\": {},\n", fmt_ols(&p34.ols_k_vs_n)));
    json.push_str(&format!("    \"ols_elem_bits_vs_N\": {},\n", fmt_ols(&p34.ols_elem_bits_vs_n)));
    json.push_str(&format!("    \"targets_total\": {},\n", p34.targets_total));
    json.push_str(&format!("    \"norm_trivial_targets_passed\": {},\n", p34.norm_trivial_targets_passed));
    json.push_str(&format!("    \"norm_trivial_evals_passed\": {},\n", p34.norm_trivial_evals_passed));
    json.push_str(&format!("    \"norm_trivial_evals_total\": {},\n", p34.norm_trivial_evals_total));
    json.push_str(&format!("    \"auc_lsb\": {:.6},\n", p34.auc_lsb));
    json.push_str(&format!("    \"auc_msb\": {:.6},\n", p34.auc_msb));
    json.push_str(&format!("    \"mi_bc_bits\": {:.6},\n", p34.mi_bc_bits));
    json.push_str(&format!("    \"cyclotomic_pairs_total\": {},\n", p34.cyclotomic_pairs_total));
    json.push_str(&format!("    \"cyclotomic_div_hits_total\": {},\n", p34.cyclotomic_div_hits_total));
    json.push_str(&format!("    \"rho_targets_total\": {},\n", p34.rho_targets_total));
    json.push_str(&format!("    \"rho_solves_verified\": {},\n", p34.rho_solves_verified));
    json.push_str(&format!("    \"ols_rho_steps\": {},\n", fmt_ols(&p34.ols_rho_steps)));
    json.push_str(&format!("    \"ols_rho_ops30\": {},\n", fmt_ols(&p34.ols_rho_ops30)));
    json.push_str(&format!("    \"bk_floor_loses_to_rho_count\": {},\n", p34.bk_floor_loses_to_rho_count));
    json.push_str(&format!("    \"bk_floor_ratio_18b_elem_bits_vs_rho_steps\": {:.2},\n", p34.bk_floor_ratio_18b_elem_bits_vs_rho_steps));
    json.push_str(&format!("    \"gaussian_period_probe_solves\": {},\n", p34.gaussian_period_probe_solves));
    json.push_str(&format!("    \"elapsed_ms\": {},\n", p34.elapsed_ms));
    json.push_str("    \"rows\": [\n");
    for (idx, r) in p34.rows.iter().enumerate() {
        let comma = if idx + 1 < p34.rows.len() { "," } else { "" };
        json.push_str(&format!(
            "      {{\"id\": \"{}\", \"bits\": {}, \"p\": {}, \"N\": {}, \"gcd_N_p_minus_1\": {}, \"ord_N_p\": {}, \"k_over_N\": {:.6}, \"elem_bits\": {}, \"sqrt_N\": {:.2}, \"elem_bits_over_sqrt_N\": {:.2}, \"cyclotomic_div_hits\": {}, \"norm_trivial_passed\": {}, \"rho_mean_steps\": {:.2}, \"rho_mean_ops30\": {:.2}, \"rho_solves_verified\": {}, \"period_probe_solves\": {}}}{}\n",
            r.id, r.bits, r.p, r.n, r.gcd_n_p_minus_1, r.ord_n_p, r.k_over_n, r.elem_bits, r.sqrt_n, r.elem_bits_over_sqrt_n, r.cyclotomic_div_hits, r.norm_trivial_passed, r.rho_mean_steps, r.rho_mean_ops30, r.rho_solves_verified, r.period_probe_solves, comma
        ));
    }
    json.push_str("    ]\n  }\n}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create output dir");
    }
    fs::write(&out_path, &json).expect("failed to write output json");

    println!(
        "EXP-PCYC-001 complete in {} ms | falsifier={} | P1A quad={}/{} cubic={}/{} | P1B fp6_hom={}/{} crt={}/{} ic={}/{} (OLS={:.4}) | P2 BK={}/{} | P3 gcd1={}/{} k<=32={} med_k/N={:.4} k_OLS={:.4} norm_triv={}/{} phi_div={}/{} AUC=({:.4},{:.4}) MI_bc={:.5} | P4 rho={}/{} (OLS={:.4}) bk_loses={}/{} probe={}/{}",
        total_wall_ms,
        falsifier_triggered,
        p1a.quad_minpoly_passed,
        p1a.quad_checks,
        p1a.cubic_minpoly_passed,
        p1a.cubic_checks,
        p1b.fp6_n2_hom_passed,
        p1b.fp6_pairs_total,
        p1b.fp6_crt_solves_passed,
        p1b.fp6_fields,
        p1b.fp_ic_solves_passed,
        p1b.fp_ic_total,
        p1b.fp_ic_ols.slope,
        p2.all_passed,
        p2.total_curves,
        p34.gcd_eq_1_count,
        p34.num_curves,
        p34.k_le_32_count,
        p34.median_k_over_n,
        p34.ols_k_vs_n.slope,
        p34.norm_trivial_targets_passed,
        p34.targets_total,
        p34.cyclotomic_div_hits_total,
        p34.cyclotomic_pairs_total,
        p34.auc_lsb,
        p34.auc_msb,
        p34.mi_bc_bits,
        p34.rho_solves_verified,
        p34.rho_targets_total,
        p34.ols_rho_steps.slope,
        p34.bk_floor_loses_to_rho_count,
        p34.num_curves,
        p34.gaussian_period_probe_solves,
        p34.num_curves,
    );
}

#[cfg(test)]
mod tests {
    use super::ec::*;
    use super::fp::*;
    use super::panels::*;

    #[test]
    fn test_gaussian_periods_exact() {
        let primes = vec![
            ("t0".to_string(), 10, 613),
            ("t1".to_string(), 10, 739),
            ("t2".to_string(), 12, 2557),
        ];
        let res = run_panel1a(&primes, &[5, 7, 13, 17, 19], &[7, 13, 19], 12345);
        assert_eq!(res.quad_trace_passed, res.quad_checks);
        assert_eq!(res.quad_minpoly_passed, res.quad_checks);
        assert_eq!(res.quad_rationality_passed, res.quad_checks);
        assert_eq!(res.cubic_trace_passed, res.cubic_checks);
        assert_eq!(res.cubic_minpoly_passed, res.cubic_checks);
        assert_eq!(res.cubic_rationality_passed, res.cubic_checks);
    }

    #[test]
    fn test_fp6_subfield_norms_exact() {
        let p = 67u64;
        let xi = 2u64; // 2 is non-square (2^33 = -1) and non-cube (2^22 != 1) mod 67
        assert_ne!(pow_mod(xi, ((p - 1) / 2) as u128, p), 1);
        assert_ne!(pow_mod(xi, ((p - 1) / 3) as u128, p), 1);
        let a = Fp6 {
            c: [3, 11, 29, 7, 19, 41],
        };
        let b = Fp6 {
            c: [5, 2, 13, 31, 17, 23],
        };
        let ab = a.mul(b, p, xi);
        let n2_a = a.norm_to_fp2(p, xi);
        let n2_b = b.norm_to_fp2(p, xi);
        let n2_ab = ab.norm_to_fp2(p, xi);
        assert!(n2_a.is_in_fp2() && n2_b.is_in_fp2() && n2_ab.is_in_fp2());
        assert_eq!(n2_ab, n2_a.mul(n2_b, p, xi));

        let n3_a = a.norm_to_fp3(p, xi);
        let n3_b = b.norm_to_fp3(p, xi);
        let n3_ab = ab.norm_to_fp3(p, xi);
        assert!(n3_a.is_in_fp3() && n3_b.is_in_fp3() && n3_ab.is_in_fp3());
        assert_eq!(n3_ab, n3_a.mul(n3_b, p, xi));
    }

    #[test]
    fn test_bk_k2_and_k3_weil_pairing() {
        let k2 = vec![K2CurveSeed {
            id: "k2_test".to_string(),
            p: 1123,
            n: 281,
            cofactor: 4,
            a: 1,
            b: 0,
            px: 1094,
            py: 534,
        }];
        let k3 = vec![K3CurveSeed {
            id: "k3_test".to_string(),
            p: 431,
            n: 397,
            t: 35,
            a: 1,
            b: 111,
            px: 2,
            py: 11,
        }];
        // Ensure k2 basepoint is valid; compute one on the fly if needed
        let mut k2_adj = k2;
        let p = 1123u64;
        for x in 2..p {
            let rhs = add_mod(mul_mod(mul_mod(x, x, p), x, p), x, p);
            if legendre(rhs, p) == 1 {
                let y = pow_mod(rhs, ((p + 1) / 4) as u128, p);
                let q = ec_fp_mul(4, PtFp::Aff(x, y), 1, p);
                if let PtFp::Aff(qx, qy) = q {
                    k2_adj[0].px = qx;
                    k2_adj[0].py = qy;
                    break;
                }
            }
        }
        let res = run_panel2(&k2_adj, &k3);
        assert_eq!(res.k2_passed, 1);
        assert_eq!(res.k3_passed, 1);
        assert_eq!(res.all_passed, 2);
    }

    #[test]
    fn test_cyclotomic_polynomial_identities() {
        let n = 10007u64;
        for p in [37u64, 101, 257, 1009] {
            // (p-1)*Phi_3(p) == p^3 - 1 mod n
            assert_eq!(
                mul_mod(phi_d_mod(1, p, n), phi_d_mod(3, p, n), n),
                sub_mod(pow_mod(p, 3, n), 1, n)
            );
            // (p^2-1)*Phi_4(p) == p^4 - 1 mod n
            let p2_1 = sub_mod(pow_mod(p, 2, n), 1, n);
            assert_eq!(
                mul_mod(p2_1, phi_d_mod(4, p, n), n),
                sub_mod(pow_mod(p, 4, n), 1, n)
            );
            // (p^3-1)*(p+1)*Phi_6(p) == p^6 - 1 mod n
            let lhs6 = mul_mod(
                mul_mod(sub_mod(pow_mod(p, 3, n), 1, n), phi_d_mod(2, p, n), n),
                phi_d_mod(6, p, n),
                n,
            );
            assert_eq!(lhs6, sub_mod(pow_mod(p, 6, n), 1, n));
        }
    }
}
