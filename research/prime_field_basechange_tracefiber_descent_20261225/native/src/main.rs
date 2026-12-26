#![forbid(unsafe_code)]

mod curve;
mod field;
mod panel1;
mod panel2;
mod poly;
mod prng;

use panel1::{run_panel1, Panel1Output};
use panel2::{run_panel2, E2eMethodMetrics, Panel2Output};
use prng::SeedsConfig;
use std::env;
use std::fmt::Write as FmtWrite;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn fmt_method_json(m: &E2eMethodMetrics) -> String {
    format!(
        "{{\"verified\":{},\"k_true\":{},\"k_rec\":{},\"group_ops\":{},\"fp_muls\":{},\"fp_invs\":{},\"fp_ops\":{},\"trials\":{},\"relations\":{},\"restarts\":{},\"z_verified_count\":{}}}",
        m.verified,
        m.k_true,
        m.k_rec,
        m.group_ops,
        m.fp_muls,
        m.fp_invs,
        m.fp_ops,
        m.trials,
        m.relations,
        m.restarts,
        m.z_verified_count
    )
}

fn serialize_results_json(p1: &Panel1Output, p2: &Panel2Output, wall_s: f64) -> String {
    let mut s = String::with_capacity(131_072);
    let _ = writeln!(s, "{{");
    let _ = writeln!(
        s,
        "  \"study_id\": \"PRIME-BASECHANGE-TRACEFIBER-DESCENT-20261225\","
    );
    let _ = writeln!(s, "  \"wall_s\": {:.4},", wall_s);

    // Panel 1 Summary
    let _ = writeln!(s, "  \"panel1_summary\": {{");
    let _ = writeln!(s, "    \"total_curves\": {},", p1.total_curves);
    let _ = writeln!(s, "    \"total_id_points\": {},", p1.total_id_points);
    let _ = writeln!(s, "    \"total_id_failures\": {},", p1.total_id_failures);
    let _ = writeln!(
        s,
        "    \"twist_order_matches\": {},",
        p1.twist_order_matches
    );
    let _ = writeln!(
        s,
        "    \"total_conservation_tuples\": {},",
        p1.total_conservation_tuples
    );
    let _ = writeln!(
        s,
        "    \"total_conservation_checks\": {},",
        p1.total_conservation_checks
    );
    let _ = writeln!(
        s,
        "    \"total_conservation_true_true\": {},",
        p1.total_conservation_true_true
    );
    let _ = writeln!(
        s,
        "    \"total_conservation_false_false\": {},",
        p1.total_conservation_false_false
    );
    let _ = writeln!(
        s,
        "    \"total_conservation_counterexamples\": {},",
        p1.total_conservation_counterexamples
    );
    let _ = writeln!(
        s,
        "    \"total_yield_proj_tr2\": {},",
        p1.total_yield_proj_tr2
    );
    let _ = writeln!(
        s,
        "    \"total_yield_proj_tr3\": {},",
        p1.total_yield_proj_tr3
    );
    let _ = writeln!(
        s,
        "    \"total_yield_fp_interval\": {},",
        p1.total_yield_fp_interval
    );
    let _ = writeln!(
        s,
        "    \"total_yield_fp_random\": {},",
        p1.total_yield_fp_random
    );
    let _ = writeln!(s, "    \"z_tr2_vs_interval\": {:.6},", p1.z_tr2_vs_interval);
    let _ = writeln!(s, "    \"z_tr2_vs_random\": {:.6},", p1.z_tr2_vs_random);
    let _ = writeln!(s, "    \"z_tr3_vs_interval\": {:.6},", p1.z_tr3_vs_interval);
    let _ = writeln!(s, "    \"z_tr3_vs_random\": {:.6}", p1.z_tr3_vs_random);
    let _ = writeln!(s, "  }},");

    // Panel 1 Rows
    let _ = writeln!(s, "  \"panel1_rows\": [");
    for (i, r) in p1.rows.iter().enumerate() {
        let comma = if i + 1 < p1.rows.len() { "," } else { "" };
        let _ = writeln!(
            s,
            "    {{\"idx\":{},\"family\":\"{}\",\"bits\":{},\"p\":{},\"a\":{},\"b\":{},\"order_n\":{},\"trace_t\":{},\"fp2_d\":{},\"fp3_c0\":{},\"t2_order_formula\":{},\"t2_order_twist_count\":{},\"t3_order_formula\":{},\"f2_id_points\":{},\"f2_id_pass\":{},\"f3_id_points\":{},\"f3_id_pass\":{},\"f2_m2_tuples\":{},\"f2_m2_checks\":{},\"f2_m2_true_true\":{},\"f2_m2_false_false\":{},\"f2_m2_counterexamples\":{},\"f2_m3_tuples\":{},\"f2_m3_checks\":{},\"f2_m3_true_true\":{},\"f2_m3_false_false\":{},\"f2_m3_counterexamples\":{},\"f3_m2_tuples\":{},\"f3_m2_checks\":{},\"f3_m2_true_true\":{},\"f3_m2_false_false\":{},\"f3_m2_counterexamples\":{},\"f3_m3_tuples\":{},\"f3_m3_checks\":{},\"f3_m3_true_true\":{},\"f3_m3_false_false\":{},\"f3_m3_counterexamples\":{},\"f2_line_raw_len\":{},\"f2_line_distinct_tr_x\":{},\"f3_line_raw_len\":{},\"f3_line_distinct_tr_x\":{},\"yield_fb_size\":{},\"yield_targets\":{},\"yield_proj_tr2\":{},\"yield_proj_tr3\":{},\"yield_fp_interval\":{},\"yield_fp_random\":{}}}{}",
            r.idx, r.family, r.bits, r.p, r.a, r.b, r.order_n, r.trace_t,
            r.fp2_d, r.fp3_c0, r.t2_order_formula, r.t2_order_twist_count, r.t3_order_formula,
            r.f2_id_points, r.f2_id_pass, r.f3_id_points, r.f3_id_pass,
            r.f2_m2_tuples, r.f2_m2_checks, r.f2_m2_true_true, r.f2_m2_false_false, r.f2_m2_counterexamples,
            r.f2_m3_tuples, r.f2_m3_checks, r.f2_m3_true_true, r.f2_m3_false_false, r.f2_m3_counterexamples,
            r.f3_m2_tuples, r.f3_m2_checks, r.f3_m2_true_true, r.f3_m2_false_false, r.f3_m2_counterexamples,
            r.f3_m3_tuples, r.f3_m3_checks, r.f3_m3_true_true, r.f3_m3_false_false, r.f3_m3_counterexamples,
            r.f2_line_raw_len, r.f2_line_distinct_tr_x, r.f3_line_raw_len, r.f3_line_distinct_tr_x,
            r.yield_fb_size, r.yield_targets, r.yield_proj_tr2, r.yield_proj_tr3,
            r.yield_fp_interval, r.yield_fp_random, comma
        );
    }
    let _ = writeln!(s, "  ],");

    // Panel 2 Summary
    let _ = writeln!(s, "  \"panel2_summary\": {{");
    let _ = writeln!(s, "    \"pos_control_total\": {},", p2.pos_control_total);
    let _ = writeln!(
        s,
        "    \"pos_control_parity_ok\": {},",
        p2.pos_control_parity_ok
    );
    let _ = writeln!(
        s,
        "    \"pos_control_min_d_f4\": {},",
        p2.pos_control_min_d_f4
    );
    let _ = writeln!(
        s,
        "    \"pos_control_max_d_f4\": {},",
        p2.pos_control_max_d_f4
    );
    let _ = writeln!(
        s,
        "    \"pos_control_min_cells\": {},",
        p2.pos_control_min_cells
    );
    let _ = writeln!(
        s,
        "    \"pos_control_max_cells\": {},",
        p2.pos_control_max_cells
    );
    let _ = writeln!(
        s,
        "    \"basechange_cells_total\": {},",
        p2.basechange_cells_total
    );
    let _ = writeln!(
        s,
        "    \"basechange_direct_parity_ok\": {},",
        p2.basechange_direct_parity_ok
    );
    let _ = writeln!(
        s,
        "    \"basechange_f2_parity_ok\": {},",
        p2.basechange_f2_parity_ok
    );
    let _ = writeln!(
        s,
        "    \"basechange_f3_oracle_parity_ok\": {},",
        p2.basechange_f3_oracle_parity_ok
    );
    let _ = writeln!(
        s,
        "    \"basechange_min_f2_cell_inflation\": {:.4},",
        p2.basechange_min_f2_cell_inflation
    );
    let _ = writeln!(
        s,
        "    \"basechange_max_f2_cell_inflation\": {:.4},",
        p2.basechange_max_f2_cell_inflation
    );
    let _ = writeln!(s, "    \"e2e_total_solves\": {},", p2.e2e_total_solves);
    let _ = writeln!(
        s,
        "    \"e2e_verified_solves\": {},",
        p2.e2e_verified_solves
    );
    let _ = writeln!(
        s,
        "    \"e2e_mean_f2_fp_ops_ratio\": {:.4},",
        p2.e2e_mean_f2_fp_ops_ratio
    );
    let _ = writeln!(
        s,
        "    \"e2e_mean_f3_fp_ops_ratio\": {:.4},",
        p2.e2e_mean_f3_fp_ops_ratio
    );
    let _ = writeln!(
        s,
        "    \"e2e_mean_f2_yield_ratio\": {:.4},",
        p2.e2e_mean_f2_yield_ratio
    );
    let _ = writeln!(
        s,
        "    \"e2e_mean_f3_yield_ratio\": {:.4},",
        p2.e2e_mean_f3_yield_ratio
    );
    let _ = writeln!(
        s,
        "    \"e2e_18b_rho_s_fp\": {:.4},",
        p2.e2e_18b_rho_s_fp
    );
    let _ = writeln!(
        s,
        "    \"e2e_18b_direct_s_fp\": {:.4},",
        p2.e2e_18b_direct_s_fp
    );
    let _ = writeln!(s, "    \"e2e_18b_f2_s_fp\": {:.4},", p2.e2e_18b_f2_s_fp);
    let _ = writeln!(s, "    \"e2e_18b_f3_s_fp\": {:.4}", p2.e2e_18b_f3_s_fp);
    let _ = writeln!(s, "  }},");

    // Panel 2A Positive Control Rows
    let _ = writeln!(s, "  \"pos_control_rows\": [");
    for (i, r) in p2.pos_control_rows.iter().enumerate() {
        let comma = if i + 1 < p2.pos_control_rows.len() { "," } else { "" };
        let _ = writeln!(
            s,
            "    {{\"p\":{},\"target_idx\":{},\"curve_order_fp3\":{},\"v_size\":{},\"j_inv\":[{},{},{}],\"d_f4\":{},\"peak_rows\":{},\"peak_cols\":{},\"peak_cells\":{},\"ideal_deg\":{},\"elapsed_s\":{:.4},\"msolve_decomps\":{},\"exhaustive_decomps\":{},\"parity_exact\":{}}}{}",
            r.p, r.target_idx, r.curve_order_fp3, r.v_size,
            r.j_inv[0], r.j_inv[1], r.j_inv[2],
            r.d_f4, r.peak_rows, r.peak_cols, r.peak_cells, r.ideal_deg, r.elapsed_s,
            r.msolve_decomps, r.exhaustive_decomps, r.parity_exact, comma
        );
    }
    let _ = writeln!(s, "  ],");

    // Panel 2B Base-Change msolve Rows
    let _ = writeln!(s, "  \"basechange_msolve_rows\": [");
    for (i, r) in p2.basechange_msolve_rows.iter().enumerate() {
        let comma = if i + 1 < p2.basechange_msolve_rows.len() {
            ","
        } else {
            ""
        };
        let _ = writeln!(
            s,
            "    {{\"p\":{},\"order_n\":{},\"fb_size\":{},\"exhaustive_pairs\":{},\"direct_d_f4\":{},\"direct_rows\":{},\"direct_cols\":{},\"direct_cells\":{},\"direct_elapsed_s\":{:.4},\"direct_sol_pairs\":{},\"direct_parity\":{},\"ext_f2_d_f4\":{},\"ext_f2_rows\":{},\"ext_f2_cols\":{},\"ext_f2_cells\":{},\"ext_f2_elapsed_s\":{:.4},\"ext_f2_sol_pairs\":{},\"ext_f2_parity\":{},\"f2_cell_inflation\":{:.4},\"ext_f3_oracle_d_f4\":{},\"ext_f3_oracle_rows\":{},\"ext_f3_oracle_cols\":{},\"ext_f3_oracle_cells\":{},\"ext_f3_oracle_elapsed_s\":{:.4},\"ext_f3_oracle_sol_pairs\":{},\"ext_f3_oracle_exhaustive_pairs\":{},\"ext_f3_oracle_parity\":{}}}{}",
            r.p, r.order_n, r.fb_size, r.exhaustive_pairs,
            r.direct_d_f4, r.direct_rows, r.direct_cols, r.direct_cells, r.direct_elapsed_s, r.direct_sol_pairs, r.direct_parity,
            r.ext_f2_d_f4, r.ext_f2_rows, r.ext_f2_cols, r.ext_f2_cells, r.ext_f2_elapsed_s, r.ext_f2_sol_pairs, r.ext_f2_parity,
            r.f2_cell_inflation,
            r.ext_f3_oracle_d_f4, r.ext_f3_oracle_rows, r.ext_f3_oracle_cols, r.ext_f3_oracle_cells, r.ext_f3_oracle_elapsed_s, r.ext_f3_oracle_sol_pairs, r.ext_f3_oracle_exhaustive_pairs, r.ext_f3_oracle_parity,
            comma
        );
    }
    let _ = writeln!(s, "  ],");

    // Panel 2C E2E Rows
    let _ = writeln!(s, "  \"e2e_rows\": [");
    for (i, r) in p2.e2e_rows.iter().enumerate() {
        let comma = if i + 1 < p2.e2e_rows.len() { "," } else { "" };
        let _ = writeln!(
            s,
            "    {{\"curve_idx\":{},\"family\":\"{}\",\"bits\":{},\"p\":{},\"order_n\":{},\"fb_size\":{},\"rho\":{},\"direct_ic\":{},\"f2_ic\":{},\"f3_ic\":{}}}{}",
            r.curve_idx, r.family, r.bits, r.p, r.order_n, r.fb_size,
            fmt_method_json(&r.rho),
            fmt_method_json(&r.direct_ic),
            fmt_method_json(&r.f2_ic),
            fmt_method_json(&r.f3_ic),
            comma
        );
    }
    let _ = writeln!(s, "  ]");
    let _ = writeln!(s, "}}");
    s
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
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
    if seeds_path.is_empty() || out_path.is_empty() {
        eprintln!("Usage: prime_basechange_tracefiber --seeds <SEEDS.json> --out <results.json>");
        std::process::exit(2);
    }

    let t0 = Instant::now();
    let seeds_text = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");
    let cfg = SeedsConfig::from_json_str(&seeds_text).expect("failed to parse SEEDS.json");

    let p1 = run_panel1(&cfg);
    let p2 = run_panel2(&cfg, &p1.curves).expect("panel2 execution failed");
    let wall_s = t0.elapsed().as_secs_f64();

    let json = serialize_results_json(&p1, &p2, wall_s);
    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("failed to create output directory");
        }
    }
    fs::write(&out_path, &json).expect("failed to write results JSON");

    println!(
        "Wave 56C complete in {:.3}s | P1: {} curves, {}/{} id pass, {} conservation tuples ({} checks, {} TT, {} FF, {} counterexamples), Z_tr2=({:+.3},{:+.3}) Z_tr3=({:+.3},{:+.3})",
        wall_s,
        p1.total_curves,
        p1.total_id_points - p1.total_id_failures,
        p1.total_id_points,
        p1.total_conservation_tuples,
        p1.total_conservation_checks,
        p1.total_conservation_true_true,
        p1.total_conservation_false_false,
        p1.total_conservation_counterexamples,
        p1.z_tr2_vs_interval,
        p1.z_tr2_vs_random,
        p1.z_tr3_vs_interval,
        p1.z_tr3_vs_random
    );
    println!(
        "P2: pos_control {}/{} parity (d_F4={}..{}, cells={}..{}) | basechange {}/{} direct, {}/{} f2 (infl {:.1}x..{:.1}x), {}/{} f3_oracle | E2E {}/{} verified (f2_fp_ops={:.2}x, f3_fp_ops={:.2}x)",
        p2.pos_control_parity_ok,
        p2.pos_control_total,
        p2.pos_control_min_d_f4,
        p2.pos_control_max_d_f4,
        p2.pos_control_min_cells,
        p2.pos_control_max_cells,
        p2.basechange_direct_parity_ok,
        p2.basechange_cells_total,
        p2.basechange_f2_parity_ok,
        p2.basechange_cells_total,
        p2.basechange_min_f2_cell_inflation,
        p2.basechange_max_f2_cell_inflation,
        p2.basechange_f3_oracle_parity_ok,
        p2.basechange_cells_total,
        p2.e2e_verified_solves,
        p2.e2e_total_solves,
        p2.e2e_mean_f2_fp_ops_ratio,
        p2.e2e_mean_f3_fp_ops_ratio
    );
}

#[cfg(test)]
mod tests {
    use super::curve::{generate_prime_order_curve_for_prime, CurveFp, CurveFp3Ext, PtFp, PtFp2, PtFp3};
    use super::field::{fp_add, fp_mul, Fp2Ctx, Fp3Ctx, OpCounter};
    use super::panel2::{
        solve_direct_fp_m2_ic, solve_pollard_rho_w16, solve_trace_fiber_f2_ic,
        solve_trace_fiber_f3_ic,
    };
    use super::poly::{s3_fp, s4_sym_fp3_weil, MPoly};
    use super::prng::SplitMix64;

    #[test]
    fn test_fp2_and_fp3_arithmetic_and_frobenius() {
        let mut rng = SplitMix64::new(42);
        let mut c = OpCounter::default();
        for &p in &[11u64, 13, 17, 19, 103, 307] {
            let f2 = Fp2Ctx::new(p);
            for _ in 0..40 {
                let a = [rng.next_range(p), 1 + rng.next_range(p - 1)];
                let inv_a = f2.inv(a, &mut c);
                assert_eq!(f2.mul(a, inv_a, &mut c), f2.one());
                assert_eq!(f2.frobenius(a), f2.pow_u128(a, p as u128));
                assert_eq!(f2.frobenius(f2.frobenius(a)), a);
                let sq = f2.sqr(a, &mut c);
                let r = f2.sqrt(sq).expect("square must have sqrt");
                assert_eq!(f2.sqr(r, &mut c), sq);
            }

            let f3 = Fp3Ctx::new(p);
            for _ in 0..40 {
                let a = [
                    rng.next_range(p),
                    1 + rng.next_range(p - 1),
                    rng.next_range(p),
                ];
                let inv_a = f3.inv(a, &mut c);
                assert_eq!(f3.mul(a, inv_a, &mut c), f3.one());
                let pi_a = f3.frobenius(a, &mut c);
                assert_eq!(pi_a, f3.pow_u128(a, p as u128));
                let pi2_a = f3.frobenius(pi_a, &mut c);
                assert_eq!(f3.frobenius(pi2_a, &mut c), a);
                let sq = f3.sqr(a, &mut c);
                let r = f3.sqrt(sq).expect("square must have sqrt in Fp3");
                assert_eq!(f3.sqr(r, &mut c), sq);
            }
        }
    }

    #[test]
    fn test_exact_t2_and_t3_orders_by_bruteforce() {
        // Small prime p=13 (== 1 mod 3): brute-force count #E(F_{p^2}) and #E(F_{p^3})
        let mut rng = SplitMix64::new(1337);
        let curve = generate_prime_order_curve_for_prime(13, &mut rng);
        let n = curve.order_n as u128;
        let t2 = curve.t2_order();
        let t3 = curve.t3_order();
        assert_eq!(t2, curve.count_twist_exact() as u128);

        // Brute-force #E(F_{13^2})
        let mut d = OpCounter::default();
        let mut cnt2 = 1u128;
        for x0 in 0..13u64 {
            for x1 in 0..13u64 {
                let x = [x0, x1];
                let rhs = curve.fp2.add(
                    curve.fp2.add(
                        curve.fp2.mul(curve.fp2.sqr(x, &mut d), x, &mut d),
                        curve.fp2.mul(curve.fp2.embed_fp(curve.a), x, &mut d),
                        &mut d,
                    ),
                    curve.fp2.embed_fp(curve.b),
                    &mut d,
                );
                if curve.fp2.is_zero(rhs) {
                    cnt2 += 1;
                } else if curve.fp2.sqrt(rhs).is_some() {
                    cnt2 += 2;
                }
            }
        }
        assert_eq!(cnt2, n * t2);

        // Brute-force #E(F_{13^3})
        let ext_view = CurveFp3Ext {
            fp3: curve.fp3,
            a: curve.fp3.embed_fp(curve.a),
            b: curve.fp3.embed_fp(curve.b),
            j_inv: [0, 0, 0],
        };
        let cnt3 = ext_view.count_points_exact() as u128;
        assert_eq!(cnt3, n * t3);
    }

    #[test]
    fn test_s4_sym_vanishes_on_genuine_fp3_triples() {
        let mut rng = SplitMix64::new(999);
        for &p in &[11u64, 13, 17] {
            let curve = CurveFp3Ext::generate_non_subfield(p, &mut rng);
            let v = curve.fp_abscissa_base();
            assert!(v.len() >= 3);
            let (x1, p1) = v[0];
            let (x2, p2) = v[1];
            let (x3, p3) = v[2];
            let q = curve.add(curve.add(p1, p2), p3);
            if let PtFp3::Aff(xq, _) = q {
                let e1 = fp_add(fp_add(x1, x2, p), x3, p);
                let e2 = fp_add(
                    fp_add(fp_mul(x1, x2, p), fp_mul(x2, x3, p), p),
                    fp_mul(x3, x1, p),
                    p,
                );
                let e3 = fp_mul(fp_mul(x1, x2, p), x3, p);
                let eqs = s4_sym_fp3_weil(xq, curve.a, curve.b, &curve.fp3);
                for eq in &eqs {
                    assert_eq!(eq.eval(&[e1, e2, e3]), 0);
                }
            }
        }
    }

    #[test]
    fn test_s3_and_trace_conservation_unit() {
        let mut rng = SplitMix64::new(2026);
        let curve = generate_prime_order_curve_for_prime(103, &mut rng);
        let mut c = OpCounter::default();
        let p1 = curve.mul_fp(7, curve.gen, &mut c);
        let p2 = curve.mul_fp(19, curve.gen, &mut c);
        let p3 = curve.add_fp(p1, p2, &mut c);
        if let (PtFp::Aff(x1, _), PtFp::Aff(x2, _), PtFp::Aff(x3, _)) = (p1, p2, p3) {
            let poly = s3_fp(
                &MPoly::var(0, curve.p, 2),
                &MPoly::var(1, curve.p, 2),
                &MPoly::constant(x3, curve.p, 2),
                curve.a,
                curve.b,
            );
            assert_eq!(poly.eval(&[x1, x2]), 0);
        }

        // Trace-zero kernel check
        let r2 = curve.random_point_fp2(&mut rng);
        let z2 = curve.add_fp2(r2, curve.neg_fp2(curve.frobenius_fp2(r2)), &mut c);
        assert_eq!(curve.trace2(z2, &mut c), PtFp2::Inf);
        assert_eq!(curve.mul_fp2(curve.t2_order(), z2, &mut c), PtFp2::Inf);

        let r3 = curve.random_point_fp3(&mut rng);
        let z3 = curve.add_fp3(r3, curve.neg_fp3(curve.frobenius_fp3(r3, &mut c)), &mut c);
        assert_eq!(curve.trace3(z3, &mut c), PtFp3::Inf);
        assert_eq!(curve.mul_fp3(curve.t3_order(), z3, &mut c), PtFp3::Inf);
    }

    #[test]
    fn test_e2e_all_four_solvers_verify() {
        let mut rng = SplitMix64::new(777);
        let mut used = std::collections::HashSet::new();
        let curve: CurveFp =
            super::curve::generate_prime_order_curve(12, false, &mut rng, &mut used);
        let mut c = OpCounter::default();
        let k_true = 1234 % (curve.order_n - 2) + 1;
        let q = curve.mul_fp(k_true, curve.gen, &mut c);
        let fb_sz = (1.2 * (curve.order_n as f64).cbrt()).ceil() as usize;

        let m_rho = solve_pollard_rho_w16(&curve, q, k_true, 16, &mut rng);
        let m_dir = solve_direct_fp_m2_ic(&curve, q, k_true, fb_sz, 6, &mut rng);
        let m_f2 = solve_trace_fiber_f2_ic(&curve, q, k_true, fb_sz, 6, &mut rng);
        let m_f3 = solve_trace_fiber_f3_ic(&curve, q, k_true, fb_sz, 6, &mut rng);

        assert!(m_rho.verified && m_rho.k_rec == k_true);
        assert!(m_dir.verified && m_dir.k_rec == k_true);
        assert!(m_f2.verified && m_f2.k_rec == k_true && m_f2.z_verified_count > 0);
        assert!(m_f3.verified && m_f3.k_rec == k_true && m_f3.z_verified_count > 0);
        assert!(m_f2.fp_ops > m_dir.fp_ops);
        assert!(m_f3.fp_ops > m_f2.fp_ops);
    }
}
