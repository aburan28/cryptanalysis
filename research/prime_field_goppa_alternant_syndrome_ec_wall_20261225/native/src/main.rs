#![forbid(unsafe_code)]

mod ag_code;
mod ec;
mod field;
mod panels;
mod prng;
mod rs_goppa;

use std::env;
use std::fmt::Write as _;
use std::fs;
use std::path::Path;
use std::time::Instant;

use crate::panels::{run_panel1, run_panel2, run_panel3, run_panel4};
use crate::prng::SeedsConfig;

fn format_json(
    p1: &panels::Panel1Summary,
    p2: &panels::Panel2Summary,
    p3: &panels::Panel3Summary,
    p4: &panels::Panel4Summary,
    total_wall_s: f64,
) -> String {
    let mut s = String::with_capacity(65536);
    s.push_str("{\n");
    let _ = writeln!(
        s,
        "  \"study_id\": \"PRIME-POST-QUANTUM-GOPPA-ALTERNANT-SYNDROME-EC-WALL-20261225\","
    );
    let _ = writeln!(s, "  \"experiment_id\": \"EXP-PGOP-001\",");
    let _ = writeln!(s, "  \"total_wall_s\": {:.6},", total_wall_s);

    // Panel 1 summary + rows
    s.push_str("  \"panel1_summary\": {\n");
    let _ = writeln!(s, "    \"primes\": {},", p1.primes);
    let _ = writeln!(s, "    \"total_instances\": {},", p1.total_instances);
    let _ = writeln!(s, "    \"recovered_count\": {},", p1.recovered_count);
    let _ = writeln!(s, "    \"key_eq_ok_count\": {},", p1.key_eq_ok_count);
    let _ = writeln!(s, "    \"ols_ops_vs_log2p\": {:.6},", p1.ols_ops_vs_log2p);
    let _ = writeln!(s, "    \"ols_eea_vs_log2t\": {:.6},", p1.ols_eea_vs_log2t);
    let _ = writeln!(s, "    \"min_speedup_t8\": {:.2},", p1.min_speedup_t8);
    let _ = writeln!(s, "    \"mean_ops_t8\": {:.2},", p1.mean_ops_t8);
    let _ = writeln!(s, "    \"wall_ms\": {:.3}", p1.wall_ms);
    s.push_str("  },\n");

    s.push_str("  \"panel1_rows\": [\n");
    for (i, r) in p1.rows.iter().enumerate() {
        let comma = if i + 1 < p1.rows.len() { "," } else { "" };
        let _ = writeln!(
            s,
            "    {{\"prime_idx\":{},\"bits\":{},\"p\":{},\"t\":{},\"recovered\":{},\"key_eq_ok\":{},\"total_ops\":{},\"eea_ops\":{},\"log2_bruteforce\":{:.4},\"speedup_vs_bf\":{:.2}}}{}",
            r.prime_idx, r.bits, r.p, r.t, r.recovered, r.key_eq_ok, r.total_ops, r.eea_ops, r.log2_bruteforce, r.speedup_vs_bf, comma
        );
    }
    s.push_str("  ],\n");

    // Panel 2 summary + rows
    s.push_str("  \"panel2_summary\": {\n");
    let _ = writeln!(s, "    \"curves\": {},", p2.curves);
    let _ = writeln!(s, "    \"full_rank_count\": {},", p2.full_rank_count);
    let _ = writeln!(s, "    \"total_instances\": {},", p2.total_instances);
    let _ = writeln!(s, "    \"recovered_count\": {},", p2.recovered_count);
    let _ = writeln!(s, "    \"ols_ops_vs_log2p\": {:.6},", p2.ols_ops_vs_log2p);
    let _ = writeln!(s, "    \"mean_ops_t4\": {:.2},", p2.mean_ops_t4);
    let _ = writeln!(s, "    \"dlog_leaks\": {},", p2.dlog_leaks);
    let _ = writeln!(s, "    \"wall_ms\": {:.3}", p2.wall_ms);
    s.push_str("  },\n");

    s.push_str("  \"panel2_rows\": [\n");
    for (i, r) in p2.rows.iter().enumerate() {
        let comma = if i + 1 < p2.rows.len() { "," } else { "" };
        let _ = writeln!(
            s,
            "    {{\"curve_idx\":{},\"bits\":{},\"p\":{},\"order\":{},\"rank_h\":{},\"t\":{},\"recovered\":{},\"ops\":{}}}{}",
            r.curve_idx, r.bits, r.p, r.order, r.rank_h, r.t, r.recovered, r.ops, comma
        );
    }
    s.push_str("  ],\n");

    // Panel 3 summary + rows
    s.push_str("  \"panel3_summary\": {\n");
    let _ = writeln!(s, "    \"curves\": {},", p3.curves);
    let _ = writeln!(s, "    \"total_targets\": {},", p3.total_targets);
    let _ = writeln!(s, "    \"total_nonlin_pairs\": {},", p3.total_nonlin_pairs);
    let _ = writeln!(s, "    \"total_nonlin_ineq\": {},", p3.total_nonlin_ineq);
    let _ = writeln!(s, "    \"total_nonlin_xy_ineq\": {},", p3.total_nonlin_xy_ineq);
    let _ = writeln!(s, "    \"nonlin_rate\": {:.8},", p3.nonlin_rate);
    let _ = writeln!(s, "    \"nonlin_xy_rate\": {:.8},", p3.nonlin_xy_rate);
    let _ = writeln!(s, "    \"curves_gcd_one\": {},", p3.curves_gcd_one);
    let _ = writeln!(s, "    \"curves_affine_kernel_zero\": {},", p3.curves_affine_kernel_zero);
    let _ = writeln!(s, "    \"curves_linear_syndrome_ok\": {},", p3.curves_linear_syndrome_ok);
    let _ = writeln!(s, "    \"curves_zero_redundancy\": {},", p3.curves_zero_redundancy);
    let _ = writeln!(s, "    \"overall_mean_wt_over_b\": {:.6},", p3.overall_mean_wt_over_b);
    let _ = writeln!(s, "    \"overall_mean_wt_lower_bits\": {:.6},", p3.overall_mean_wt_lower_bits);
    let _ = writeln!(s, "    \"total_sugiyama_runs\": {},", p3.total_sugiyama_runs);
    let _ = writeln!(s, "    \"curves_deg_saturated\": {},", p3.curves_deg_saturated);
    let _ = writeln!(s, "    \"mean_sat_rate_t8\": {:.6},", p3.mean_sat_rate_t8);
    let _ = writeln!(s, "    \"mean_null_sat_rate_t8\": {:.6},", p3.mean_null_sat_rate_t8);
    let _ = writeln!(s, "    \"total_low_weight_collapses\": {},", p3.total_low_weight_collapses);
    let _ = writeln!(s, "    \"total_chien_full_splits_t8\": {},", p3.total_chien_full_splits_t8);
    let _ = writeln!(s, "    \"mean_auc_msb_t8\": {:.6},", p3.mean_auc_msb_t8);
    let _ = writeln!(s, "    \"mean_auc_lsb_t8\": {:.6},", p3.mean_auc_lsb_t8);
    let _ = writeln!(s, "    \"mean_auc_rcnt_msb_t8\": {:.6},", p3.mean_auc_rcnt_msb_t8);
    let _ = writeln!(s, "    \"mean_mi_bc_t8\": {:.6},", p3.mean_mi_bc_t8);
    let _ = writeln!(s, "    \"mean_null_mi_bc_t8\": {:.6},", p3.mean_null_mi_bc_t8);
    let _ = writeln!(s, "    \"max_abs_z\": {:.6},", p3.max_abs_z);
    let _ = writeln!(s, "    \"curves_solved_cold\": {},", p3.curves_solved_cold);
    let _ = writeln!(s, "    \"total_cold_solves\": {},", p3.total_cold_solves);
    let _ = writeln!(s, "    \"wall_ms\": {:.3}", p3.wall_ms);
    s.push_str("  },\n");

    s.push_str("  \"panel3_rows\": [\n");
    for (i, r) in p3.rows.iter().enumerate() {
        let comma = if i + 1 < p3.rows.len() { "," } else { "" };
        let _ = writeln!(
            s,
            "    {{\"curve_idx\":{},\"bits\":{},\"p\":{},\"order\":{},\"gcd_n_p\":{},\"nonlin_pairs_tested\":{},\"nonlin_pairs_failed_add\":{},\"nonlin_xy_pairs_failed_add\":{},\"affine_hom_rank\":{},\"linear_syndrome_fit_ok\":{},\"code_n\":{},\"code_k\":{},\"redundancy\":{},\"singleton_d_ub\":{},\"t_unique\":{},\"mean_wt_over_b\":{:.6},\"mean_wt_lower_bits\":{:.6},\"sat_rate_t4\":{:.6},\"sat_rate_t8\":{:.6},\"sat_rate_t12\":{:.6},\"null_sat_rate_t8\":{:.6},\"low_weight_collapses\":{},\"chien_full_splits_t8\":{},\"auc_sigma1_msb_t8\":{:.6},\"z_sigma1_msb_t8\":{:.4},\"auc_sigma1_lsb_t8\":{:.6},\"z_sigma1_lsb_t8\":{:.4},\"auc_rcnt_msb_t8\":{:.6},\"z_rcnt_msb_t8\":{:.4},\"mi_bc_sigma1_k_t8\":{:.6},\"null_mi_bc_t8\":{:.6},\"cold_solves\":{}}}{}",
            r.curve_idx, r.bits, r.p, r.order, r.gcd_n_p, r.nonlin_pairs_tested, r.nonlin_pairs_failed_add,
            r.nonlin_xy_pairs_failed_add, r.affine_hom_rank, r.linear_syndrome_fit_ok, r.code_n, r.code_k, r.redundancy,
            r.singleton_d_ub, r.t_unique, r.mean_wt_over_b, r.mean_wt_lower_bits, r.sat_rate_t4, r.sat_rate_t8,
            r.sat_rate_t12, r.null_sat_rate_t8, r.low_weight_collapses, r.chien_full_splits_t8, r.auc_sigma1_msb_t8,
            r.z_sigma1_msb_t8, r.auc_sigma1_lsb_t8, r.z_sigma1_lsb_t8, r.auc_rcnt_msb_t8, r.z_rcnt_msb_t8,
            r.mi_bc_sigma1_k_t8, r.null_mi_bc_t8, r.cold_solves, comma
        );
    }
    s.push_str("  ],\n");

    // Panel 4 summary + rows
    s.push_str("  \"panel4_summary\": {\n");
    let _ = writeln!(s, "    \"curves\": {},", p4.curves);
    let _ = writeln!(s, "    \"total_targets\": {},", p4.total_targets);
    let _ = writeln!(s, "    \"verified_solves\": {},", p4.verified_solves);
    let _ = writeln!(s, "    \"ols_rho_steps_vs_log2n\": {:.6},", p4.ols_rho_steps_vs_log2n);
    let _ = writeln!(s, "    \"mean_ratio_steps_over_sqrtn\": {:.6},", p4.mean_ratio_steps_over_sqrtn);
    let _ = writeln!(s, "    \"rho_state_bytes\": {},", p4.rho_state_bytes);
    let _ = writeln!(s, "    \"wall_ms\": {:.3}", p4.wall_ms);
    s.push_str("  },\n");

    s.push_str("  \"panel4_rows\": [\n");
    for (i, r) in p4.rows.iter().enumerate() {
        let comma = if i + 1 < p4.rows.len() { "," } else { "" };
        let _ = writeln!(
            s,
            "    {{\"curve_idx\":{},\"bits\":{},\"order\":{},\"targets_solved\":{},\"targets_total\":{},\"mean_steps\":{:.2},\"ratio_steps_over_sqrtn\":{:.6},\"state_bytes\":{}}}{}",
            r.curve_idx, r.bits, r.order, r.targets_solved, r.targets_total, r.mean_steps, r.ratio_steps_over_sqrtn, r.state_bytes, comma
        );
    }
    s.push_str("  ]\n");
    s.push_str("}\n");
    s
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = None;
    let mut out_path = None;
    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = args.get(i).cloned();
            }
            "--out" => {
                i += 1;
                out_path = args.get(i).cloned();
            }
            other => {
                eprintln!("Unknown argument: {other}");
                std::process::exit(2);
            }
        }
        i += 1;
    }
    let seeds_path = seeds_path.expect("usage: prime_goppa_syndrome --seeds <SEEDS.json> --out <results.json>");
    let out_path = out_path.expect("usage: prime_goppa_syndrome --seeds <SEEDS.json> --out <results.json>");

    let raw_seeds = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");
    let cfg = SeedsConfig::parse(&raw_seeds).expect("failed to parse SEEDS.json");

    let t_total = Instant::now();
    let p1 = run_panel1(&cfg);
    let p2 = run_panel2(&cfg);
    let (cold_curves, p3) = run_panel3(&cfg);
    let p4 = run_panel4(&cfg, &cold_curves);
    let total_wall_s = t_total.elapsed().as_secs_f64();

    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("failed to create output directory");
        }
    }
    let json = format_json(&p1, &p2, &p3, &p4, total_wall_s);
    fs::write(&out_path, json).expect("failed to write results.json");

    println!(
        "Wave 100B done in {:.3}s | P1 RS/Alt: {}/{} (OLS_p={:.4}, OLS_t={:.4}, min_sp8={:.1}x) | P2 AG: {}/{} (rank={}/{}, OLS_p={:.4}) | P3A x_nonlin={:.6}, xy_nonlin={:.6}, lin_fit={}/{}, wt/b={:.4} (low={:.4}) | P3B sat8={:.4} vs null={:.4}, collapses={}, splits8={}, AUC_msb={:.4}, MI_bc={:.5} (null={:.5}), max|Z|={:.3}, cold_solves={} | P4 Rho: {}/{} (OLS={:.4}, {}B)",
        total_wall_s,
        p1.recovered_count,
        p1.total_instances,
        p1.ols_ops_vs_log2p,
        p1.ols_eea_vs_log2t,
        p1.min_speedup_t8,
        p2.recovered_count,
        p2.total_instances,
        p2.full_rank_count,
        p2.curves,
        p2.ols_ops_vs_log2p,
        p3.nonlin_rate,
        p3.nonlin_xy_rate,
        p3.curves_linear_syndrome_ok,
        p3.curves,
        p3.overall_mean_wt_over_b,
        p3.overall_mean_wt_lower_bits,
        p3.mean_sat_rate_t8,
        p3.mean_null_sat_rate_t8,
        p3.total_low_weight_collapses,
        p3.total_chien_full_splits_t8,
        p3.mean_auc_msb_t8,
        p3.mean_mi_bc_t8,
        p3.mean_null_mi_bc_t8,
        p3.max_abs_z,
        p3.total_cold_solves,
        p4.verified_solves,
        p4.total_targets,
        p4.ols_rho_steps_vs_log2n,
        p4.rho_state_bytes
    );
}

#[cfg(test)]
mod tests {
    use crate::ag_code::{ag_syndrome, build_ag_parity_check, decode_elliptic_ag_syndrome, verify_ag_full_rank};
    use crate::ec::{generate_prime_order_curve, pollard_rho_w16};
    use crate::field::{inv_mod, is_prime_u64, OpCounter, Poly};
    use crate::panels::{mi_bc_bits, ols_slope, roc_auc_and_z};
    use crate::prng::SplitMix64;
    use crate::rs_goppa::{
        chien_search, compute_grs_syndrome, forney_magnitudes, sugiyama_eea, verify_key_equation,
    };

    #[test]
    fn test_rs_alternant_sugiyama_chien_forney_exact() {
        let p = 65537u64;
        assert!(is_prime_u64(p));
        let mut rng = SplitMix64::new(42);
        let n = 40;
        let alpha: Vec<u64> = (1..=(n as u64)).collect();
        let alpha_inv: Vec<u64> = alpha.iter().map(|&a| inv_mod(a, p).unwrap()).collect();
        let v: Vec<u64> = (0..n).map(|_| rng.range_u64(1, p)).collect();

        for &t in &[1usize, 3, 6, 8] {
            let mut e_true = vec![0u64; n];
            for j in 0..t {
                e_true[j * 4 + 1] = rng.range_u64(1, p);
            }
            let mut ops = OpCounter::default();
            let synd = compute_grs_syndrome(&alpha, &v, &e_true, 2 * t, p, &mut ops);
            let sug = sugiyama_eea(&synd, t, p, &mut ops);
            assert!(sug.normalized);
            assert_eq!(sug.deg_sigma, t);
            assert!(verify_key_equation(&sug.sigma, &sug.omega, &synd, 2 * t, p));
            let locs = chien_search(&sug.sigma, &alpha_inv, p, &mut ops);
            assert_eq!(locs.len(), t);
            let mags = forney_magnitudes(&sug.sigma, &sug.omega, &alpha, &alpha_inv, &v, &locs, p, &mut ops).unwrap();
            let mut e_rec = vec![0u64; n];
            for (pos, val) in mags {
                e_rec[pos] = val;
            }
            assert_eq!(e_rec, e_true);
        }
    }

    #[test]
    fn test_elliptic_ag_skorobogatov_vladut_exact() {
        let mut rng = SplitMix64::new(999);
        let curve = generate_prime_order_curve(&mut rng, 14);
        let n = 28;
        let m = 12;
        let mut points = Vec::with_capacity(n);
        let mut cur = curve.gen;
        for _ in 0..n {
            points.push(cur);
            cur = curve.add(cur, curve.gen);
        }
        let mut ops = OpCounter::default();
        let h = build_ag_parity_check(&curve, &points, m, &mut ops);
        assert_eq!(verify_ag_full_rank(&h, curve.p, &mut ops), m);

        for &t in &[1usize, 2, 3, 4, 5] {
            let mut e_true = vec![0u64; n];
            for j in 0..t {
                e_true[j * 5 + 2] = rng.range_u64(1, curve.p);
            }
            let synd = ag_syndrome(&h, &e_true, curve.p, &mut ops);
            let e_rec = decode_elliptic_ag_syndrome(&curve, &points, &h, &synd, m, t, &mut ops).unwrap();
            assert_eq!(e_rec, e_true);
        }
    }

    #[test]
    fn test_pollard_rho_w16_exact_recovery() {
        let mut rng = SplitMix64::new(777);
        let curve = generate_prime_order_curve(&mut rng, 14);
        assert!(curve.is_on_curve(curve.gen));
        for _ in 0..4 {
            let k = rng.range_u64(1, curve.order);
            let q = curve.mul(k, curve.gen);
            let res = pollard_rho_w16(&curve, q, 16, &mut rng);
            assert!(res.verified);
            assert_eq!(res.k_rec, k);
        }
    }

    #[test]
    fn test_poly_div_rem_and_stats() {
        let p = 1009u64;
        let mut ops = OpCounter::default();
        let a = Poly::from_coeffs(vec![5, 3, 7, 2, 9], p);
        let b = Poly::from_coeffs(vec![2, 1, 4], p);
        let (q, r) = a.div_rem(&b, p, &mut ops);
        assert_eq!(q.mul(&b, p, &mut ops).add(&r, p, &mut ops), a);
        assert!(r.deg().unwrap_or(0) < b.deg().unwrap());

        let (slope, intercept) = ols_slope(&[1.0, 2.0, 3.0, 4.0], &[3.0, 5.0, 7.0, 9.0]);
        assert!((slope - 2.0).abs() < 1e-12);
        assert!((intercept - 1.0).abs() < 1e-12);

        let (auc, _z) = roc_auc_and_z(&[1, 2, 3, 4], &[false, false, true, true]);
        assert!((auc - 1.0).abs() < 1e-12);

        let mi = mi_bc_bits(&[0, 1, 2, 3, 4, 5, 6, 7], 8, &[0, 1, 2, 3, 4, 5, 6, 7], 8, 4);
        assert!(mi > 1.0);
    }
}
