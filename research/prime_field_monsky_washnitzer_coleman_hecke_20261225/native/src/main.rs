#![forbid(unsafe_code)]

mod arith;
mod panel1;
mod panel2;
mod panel3;

use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

fn fmt_f64(v: f64) -> String {
    if !v.is_finite() {
        return "0.0".to_string();
    }
    format!("{v:.6}")
}

fn build_json(
    p1: &panel1::Panel1Result,
    p2: &panel2::Panel2Result,
    p3: &panel3::Panel3Result,
    elapsed_s: f64,
) -> String {
    let falsifier_triggered =
        p1.falsifier_triggered || p2.falsifier_triggered || p3.falsifier_triggered;

    let mut s = String::with_capacity(65536);
    s.push_str("{\n");
    s.push_str("  \"experiment\": \"MONSKY-WASHNITZER-COLEMAN-HECKE-20261225\",\n");
    s.push_str("  \"atlas_leads\": [\"LEAD-ICP-char0-lifting-xedni-smoothness\", \"LEAD-EXO-ideas-corpus-algebraic-transforms\"],\n");
    s.push_str("  \"predecessors\": [\"cryptanalysis#3392\", \"cryptanalysis#3453\"],\n");
    s.push_str(&format!("  \"elapsed_s\": {},\n", fmt_f64(elapsed_s)));
    s.push_str(&format!("  \"falsifier_triggered\": {falsifier_triggered},\n"));
    s.push_str(&format!("  \"panel1_falsifier\": {},\n", p1.falsifier_triggered));
    s.push_str(&format!("  \"panel2_falsifier\": {},\n", p2.falsifier_triggered));
    s.push_str(&format!("  \"panel3_falsifier\": {},\n", p3.falsifier_triggered));

    // Headline Panel 1 metrics
    s.push_str(&format!("  \"panel1_total_curves\": {},\n", p1.total_curves));
    s.push_str(&format!("  \"panel1_ordinary_curves\": {},\n", p1.ordinary_curves));
    s.push_str(&format!("  \"panel1_anomalous_curves\": {},\n", p1.anomalous_curves));
    s.push_str(&format!("  \"panel1_exact_tr_p2_matches\": {},\n", p1.exact_tr_p2_matches));
    s.push_str(&format!("  \"panel1_exact_tr_p3_matches\": {},\n", p1.exact_tr_p3_matches));
    s.push_str(&format!("  \"panel1_exact_det_p2_matches\": {},\n", p1.exact_det_p2_matches));
    s.push_str(&format!("  \"panel1_exact_det_p3_matches\": {},\n", p1.exact_det_p3_matches));
    s.push_str(&format!("  \"panel1_exact_ch_p3_matches\": {},\n", p1.exact_ch_p3_matches));
    s.push_str(&format!("  \"panel1_exact_alpha_matches\": {},\n", p1.exact_alpha_matches));
    s.push_str(&format!(
        "  \"panel1_exact_eigenvector_matches\": {},\n",
        p1.exact_eigenvector_matches
    ));
    s.push_str(&format!(
        "  \"panel1_ordinary_vp_zero_count\": {},\n",
        p1.ordinary_vp_zero_count
    ));
    s.push_str(&format!(
        "  \"panel1_anomalous_vp_one_count\": {},\n",
        p1.anomalous_vp_one_count
    ));
    s.push_str(&format!(
        "  \"panel1_exact_match_rate\": {},\n",
        fmt_f64(p1.exact_match_rate)
    ));

    // Headline Panel 2 metrics
    s.push_str(&format!("  \"panel2_ordinary_curves\": {},\n", p2.ordinary_curves));
    s.push_str(&format!(
        "  \"panel2_ordinary_canonical_evals\": {},\n",
        p2.ordinary_canonical_evals
    ));
    s.push_str(&format!(
        "  \"panel2_ordinary_canonical_nonzero_count\": {},\n",
        p2.ordinary_canonical_nonzero_count
    ));
    s.push_str(&format!(
        "  \"panel2_ordinary_canonical_nonzero_curves\": {},\n",
        p2.ordinary_canonical_nonzero_curves
    ));
    s.push_str(&format!(
        "  \"panel2_noncanonical_evals_total\": {},\n",
        p2.noncanonical_evals_total
    ));
    s.push_str(&format!(
        "  \"panel2_noncanonical_noise_identity_matches\": {},\n",
        p2.noncanonical_noise_identity_matches
    ));
    s.push_str(&format!("  \"panel2_rand_mi_bits\": {},\n", fmt_f64(p2.rand_mi_bits)));
    s.push_str(&format!("  \"panel2_rand_abs_z\": {},\n", fmt_f64(p2.rand_abs_z)));
    s.push_str(&format!("  \"panel2_det_mi_bits\": {},\n", fmt_f64(p2.det_mi_bits)));
    s.push_str(&format!("  \"panel2_det_abs_z\": {},\n", fmt_f64(p2.det_abs_z)));
    s.push_str(&format!(
        "  \"panel2_eq_control_instances\": {},\n",
        p2.eq_control_instances
    ));
    s.push_str(&format!(
        "  \"panel2_eq_control_nonzero_gen\": {},\n",
        p2.eq_control_nonzero_gen
    ));
    s.push_str(&format!(
        "  \"panel2_eq_control_multiples\": {},\n",
        p2.eq_control_multiples
    ));
    s.push_str(&format!(
        "  \"panel2_eq_control_additivity_matches\": {},\n",
        p2.eq_control_additivity_matches
    ));
    s.push_str(&format!(
        "  \"panel2_eq_control_recoveries\": {},\n",
        p2.eq_control_recoveries
    ));
    s.push_str(&format!(
        "  \"panel2_eq_control_recovery_rate\": {},\n",
        fmt_f64(p2.eq_control_recovery_rate)
    ));
    s.push_str(&format!(
        "  \"panel2_anomalous_curves\": {},\n",
        p2.anomalous_curves
    ));
    s.push_str(&format!(
        "  \"panel2_anomalous_targets\": {},\n",
        p2.anomalous_targets
    ));
    s.push_str(&format!(
        "  \"panel2_anomalous_recoveries\": {},\n",
        p2.anomalous_recoveries
    ));
    s.push_str(&format!(
        "  \"panel2_anomalous_lift_invariance_checks\": {},\n",
        p2.anomalous_lift_invariance_checks
    ));
    s.push_str(&format!(
        "  \"panel2_anomalous_lift_invariance_matches\": {},\n",
        p2.anomalous_lift_invariance_matches
    ));
    s.push_str(&format!(
        "  \"panel2_anomalous_recovery_rate\": {},\n",
        fmt_f64(p2.anomalous_recovery_rate)
    ));

    // Headline Panel 3 metrics
    s.push_str(&format!("  \"panel3_curves_total\": {},\n", p3.curves_total));
    s.push_str(&format!("  \"panel3_isogenies_total\": {},\n", p3.isogenies_total));
    s.push_str(&format!("  \"panel3_phi2_zero_matches\": {},\n", p3.phi2_zero_matches));
    s.push_str(&format!("  \"panel3_phi2_total\": {},\n", p3.phi2_total));
    s.push_str(&format!("  \"panel3_phi3_zero_matches\": {},\n", p3.phi3_zero_matches));
    s.push_str(&format!("  \"panel3_phi3_total\": {},\n", p3.phi3_total));
    s.push_str(&format!(
        "  \"panel3_dual_matches_total\": {},\n",
        p3.dual_matches_total
    ));
    s.push_str(&format!(
        "  \"panel3_hecke_checks_total\": {},\n",
        p3.hecke_checks_total
    ));
    s.push_str(&format!(
        "  \"panel3_hecke_matches_total\": {},\n",
        p3.hecke_matches_total
    ));
    s.push_str(&format!(
        "  \"panel3_hecke_linearity_match_rate\": {},\n",
        fmt_f64(p3.hecke_linearity_match_rate)
    ));
    s.push_str(&format!(
        "  \"panel3_bench_total_solves\": {},\n",
        p3.bench_total_solves
    ));
    s.push_str(&format!(
        "  \"panel3_bench_verified_solves\": {},\n",
        p3.bench_verified_solves
    ));
    s.push_str(&format!(
        "  \"panel3_bench_aa_max_drift\": {},\n",
        p3.bench_aa_max_drift
    ));
    s.push_str(&format!(
        "  \"panel3_min_transfer_vs_rho_ops30\": {},\n",
        fmt_f64(p3.min_transfer_vs_rho_ops30)
    ));
    s.push_str(&format!(
        "  \"panel3_min_hecke_walk_vs_rho_ops30\": {},\n",
        fmt_f64(p3.min_hecke_walk_vs_rho_ops30)
    ));
    s.push_str(&format!(
        "  \"panel3_max_hecke_walk_vs_rho_ops30\": {},\n",
        fmt_f64(p3.max_hecke_walk_vs_rho_ops30)
    ));

    // Panel 1 detailed rows
    s.push_str("  \"panel1_rows\": [\n");
    for (i, r) in p1.rows.iter().enumerate() {
        let comma = if i + 1 < p1.rows.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"p\": {}, \"a\": {}, \"b\": {}, \"regime\": \"{}\", \"order\": {}, \"trace_t\": {}, \"mf_mod_p3\": [[{}, {}], [{}, {}]], \"tr_p2_ok\": {}, \"tr_p3_ok\": {}, \"det_p2_ok\": {}, \"det_p3_ok\": {}, \"ch_ok\": {}, \"alpha_unit_mod_p3\": {}, \"alpha_ok\": {}, \"eigenvector_ok\": {}, \"vp_one_minus_alpha\": {}}}{comma}\n",
            r.p,
            r.a,
            r.b,
            r.regime,
            r.order,
            r.trace_t,
            r.mf_mod_p3[0][0],
            r.mf_mod_p3[0][1],
            r.mf_mod_p3[1][0],
            r.mf_mod_p3[1][1],
            r.tr_mod_p2_ok,
            r.tr_mod_p3_ok,
            r.det_mod_p2_ok,
            r.det_mod_p3_ok,
            r.cayley_hamilton_ok,
            r.alpha_unit_mod_p3,
            r.alpha_root_ok,
            r.eigenvector_ok,
            r.vp_one_minus_alpha,
        ));
    }
    s.push_str("  ],\n");

    // Panel 2 rung rows
    s.push_str("  \"panel2_rung_rows\": [\n");
    for (i, r) in p2.rung_rows.iter().enumerate() {
        let comma = if i + 1 < p2.rung_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"bits\": {}, \"curves\": {}, \"canonical_evals\": {}, \"canonical_nonzero\": {}, \"rand_lift_exact_matches\": {}, \"det_lift_exact_matches\": {}, \"rand_mi_bits\": {}, \"rand_abs_z\": {}, \"det_mi_bits\": {}, \"det_abs_z\": {}}}{comma}\n",
            r.bits,
            r.curves,
            r.canonical_evals,
            r.canonical_nonzero,
            r.rand_lift_exact_matches,
            r.det_lift_exact_matches,
            fmt_f64(r.rand_mi_bits),
            fmt_f64(r.rand_abs_z),
            fmt_f64(r.det_mi_bits),
            fmt_f64(r.det_abs_z),
        ));
    }
    s.push_str("  ],\n");

    // Panel 2 E(Q) control rows
    s.push_str("  \"panel2_eq_rows\": [\n");
    for (i, r) in p2.eq_rows.iter().enumerate() {
        let comma = if i + 1 < p2.eq_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"curve_id\": \"{}\", \"a\": {}, \"b\": {}, \"gx\": {}, \"gy\": {}, \"primes_tested\": {}, \"nonzero_gen_integrals\": {}, \"multiples_tested\": {}, \"additivity_exact_matches\": {}, \"scalar_recoveries\": {}}}{comma}\n",
            r.curve_id,
            r.a,
            r.b,
            r.gx,
            r.gy,
            r.primes_tested,
            r.nonzero_gen_integrals,
            r.multiples_tested,
            r.additivity_exact_matches,
            r.scalar_recoveries,
        ));
    }
    s.push_str("  ],\n");

    // Panel 3 ell summaries
    s.push_str("  \"panel3_ell_summaries\": [\n");
    for (i, r) in p3.ell_summaries.iter().enumerate() {
        let comma = if i + 1 < p3.ell_summaries.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"ell\": {}, \"curves\": {}, \"isogenies_checked\": {}, \"phi_ell_zero_matches\": {}, \"phi_ell_checked\": {}, \"dual_composition_matches\": {}, \"hecke_trace_checks\": {}, \"hecke_trace_matches\": {}, \"expected_hecke_scalar\": {}, \"intercurve_hom_checks\": {}, \"intercurve_hom_matches\": {}}}{comma}\n",
            r.ell,
            r.curves,
            r.isogenies_checked,
            r.phi_ell_zero_matches,
            r.phi_ell_checked,
            r.dual_composition_matches,
            r.hecke_trace_checks,
            r.hecke_trace_matches,
            r.expected_hecke_scalar,
            r.intercurve_hom_checks,
            r.intercurve_hom_matches,
        ));
    }
    s.push_str("  ],\n");

    // Panel 3 benchmark rows
    s.push_str("  \"panel3_bench_rows\": [\n");
    for (i, r) in p3.bench_rows.iter().enumerate() {
        let comma = if i + 1 < p3.bench_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"bits\": {}, \"targets\": {}, \"verified_direct\": {}, \"verified_aa\": {}, \"verified_transfer_l3\": {}, \"verified_walk_l3\": {}, \"verified_walk_l5\": {}, \"aa_max_drift\": {}, \"median_ops30_direct\": {}, \"median_ops30_transfer_l3\": {}, \"median_ops30_walk_l3\": {}, \"median_ops30_walk_l5\": {}, \"ratio_transfer_l3\": {}, \"ratio_walk_l3\": {}, \"ratio_walk_l5\": {}}}{comma}\n",
            r.bits,
            r.targets,
            r.verified_direct,
            r.verified_aa,
            r.verified_transfer_l3,
            r.verified_walk_l3,
            r.verified_walk_l5,
            r.aa_max_drift,
            r.median_ops30_direct,
            r.median_ops30_transfer_l3,
            r.median_ops30_walk_l3,
            r.median_ops30_walk_l5,
            fmt_f64(r.ratio_transfer_l3),
            fmt_f64(r.ratio_walk_l3),
            fmt_f64(r.ratio_walk_l5),
        ));
    }
    s.push_str("  ]\n");
    s.push_str("}\n");
    s
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path = PathBuf::from("results/measurements.json");
    let mut i = 1usize;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = PathBuf::from(&args[i + 1]);
            i += 2;
        } else {
            i += 1;
        }
    }

    let t0 = Instant::now();
    let p1 = panel1::run_panel1();
    let p2 = panel2::run_panel2();
    let p3 = panel3::run_panel3();
    let elapsed_s = t0.elapsed().as_secs_f64();

    let json = build_json(&p1, &p2, &p3, elapsed_s);
    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create results dir");
        }
    }
    fs::write(&out_path, &json).expect("write measurements json");

    println!(
        "MONSKY-WASHNITZER-COLEMAN-HECKE-20261225 completed in {:.3}s | falsifier={}",
        elapsed_s,
        p1.falsifier_triggered || p2.falsifier_triggered || p3.falsifier_triggered
    );
    println!(
        "  Panel 1: {}/{} exact (tr_p3={}/{}, det_p3={}/{}, alpha={}/{}, ord_vp0={}/{}, anom_vp1={}/{})",
        p1.exact_tr_p3_matches,
        p1.total_curves,
        p1.exact_tr_p3_matches,
        p1.total_curves,
        p1.exact_det_p3_matches,
        p1.total_curves,
        p1.exact_alpha_matches,
        p1.total_curves,
        p1.ordinary_vp_zero_count,
        p1.ordinary_curves,
        p1.anomalous_vp_one_count,
        p1.anomalous_curves,
    );
    println!(
        "  Panel 2: ord_canon_nz={}/{} | noncanon_id={}/{} | rand_MI={:.6} (|Z|={:.3}) | det_MI={:.6} (|Z|={:.3}) | EQ={}/{} | Anom={}/{}",
        p2.ordinary_canonical_nonzero_count,
        p2.ordinary_canonical_evals,
        p2.noncanonical_noise_identity_matches,
        p2.noncanonical_evals_total,
        p2.rand_mi_bits,
        p2.rand_abs_z,
        p2.det_mi_bits,
        p2.det_abs_z,
        p2.eq_control_recoveries,
        p2.eq_control_multiples,
        p2.anomalous_recoveries,
        p2.anomalous_targets,
    );
    println!(
        "  Panel 3: Phi2={}/{} Phi3={}/{} Dual={}/{} Hecke={}/{} | E2E={}/{} drift={} | transfer>={:.2}x walk=[{:.2}x, {:.2}x]",
        p3.phi2_zero_matches,
        p3.phi2_total,
        p3.phi3_zero_matches,
        p3.phi3_total,
        p3.dual_matches_total,
        p3.isogenies_total,
        p3.hecke_matches_total,
        p3.hecke_checks_total,
        p3.bench_verified_solves,
        p3.bench_total_solves,
        p3.bench_aa_max_drift,
        p3.min_transfer_vs_rho_ops30,
        p3.min_hecke_walk_vs_rho_ops30,
        p3.max_hecke_walk_vs_rho_ops30,
    );
}

#[cfg(test)]
mod tests {
    use crate::arith::{
        add_mod_u128, certify_ordinary_prime_order, direct_point_count_fp, inv_mod_u128,
        mul_mod_u128, pow_u128_exact, solve_cyclefree_pollard_rho_w16, sub_mod_u128, FpPoint,
        OpCounter, ZModPrCurve, ZModPrPoint,
    };
    use crate::panel1::{hensel_unit_root_mod_p3, kedlaya_frobenius_matrix_mod_p3};
    use crate::panel3::{eval_phi2_fpk, eval_phi3_fpk, psi3_poly_fp, psi5_poly_fp, FpkCtx};

    #[test]
    fn test_kedlaya_ordinary_and_anomalous_exact_mod_p3() {
        // Ordinary: p=17, E: y^2 = x^3 + x + 2 (#E = 24, t_E = -6)
        let p = 17u64;
        let mf = kedlaya_frobenius_matrix_mod_p3(p, 1, 2);
        let p3 = pow_u128_exact(p, 3);
        let tr = add_mod_u128(mf[0][0], mf[1][1], p3);
        let det = sub_mod_u128(
            mul_mod_u128(mf[0][0], mf[1][1], p3),
            mul_mod_u128(mf[0][1], mf[1][0], p3),
            p3,
        );
        let t_mod = (-6i128).rem_euclid(p3 as i128) as u128;
        assert_eq!(tr, t_mod);
        assert_eq!(det, p as u128);
        let alpha = hensel_unit_root_mod_p3(p, -6);
        let poly = add_mod_u128(
            sub_mod_u128(mul_mod_u128(alpha, alpha, p3), mul_mod_u128(t_mod, alpha, p3), p3),
            p as u128,
            p3,
        );
        assert_eq!(poly, 0);

        // Anomalous: find one at p=29 and verify tr == 1 mod p^3, det == p mod p^3, alpha == 1 - p - p^2 mod p^3
        let pa = 29u64;
        let mut found = false;
        'search: for a in 1..pa {
            for b in 1..pa {
                if direct_point_count_fp(pa, a, b) == pa {
                    let mfa = kedlaya_frobenius_matrix_mod_p3(pa, a, b);
                    let pa3 = pow_u128_exact(pa, 3);
                    let tra = add_mod_u128(mfa[0][0], mfa[1][1], pa3);
                    let deta = sub_mod_u128(
                        mul_mod_u128(mfa[0][0], mfa[1][1], pa3),
                        mul_mod_u128(mfa[0][1], mfa[1][0], pa3),
                        pa3,
                    );
                    assert_eq!(tra, 1);
                    assert_eq!(deta, pa as u128);
                    let aa = hensel_unit_root_mod_p3(pa, 1);
                    let expected_aa = (1i128 - (pa as i128) - (pa as i128) * (pa as i128))
                        .rem_euclid(pa3 as i128) as u128;
                    assert_eq!(aa, expected_aa);
                    found = true;
                    break 'search;
                }
            }
        }
        assert!(found);
    }

    #[test]
    fn test_coleman_eq_rational_matches_exact_q_coordinates() {
        // E: y^2 = x^3 - x + 1, G = (1, 1):
        // Over Q: [2]G = (-1, 1), [3]G = (0, -1), [4]G = (3, -5), [5]G = (5, 11).
        let p = 1009u64;
        let p4 = pow_u128_exact(p, 4);
        let a_m = (-1i128).rem_euclid(p4 as i128) as u128;
        let zc = ZModPrCurve::new(p, 4, a_m, 1);
        let g = ZModPrPoint { x: 1, y: 1, z: 1 };
        let g5 = zc.smul(5, g);
        let inv_z = inv_mod_u128(g5.z, p4).expect("Z unit");
        let x5 = mul_mod_u128(g5.x, inv_z, p4);
        let y5 = mul_mod_u128(g5.y, inv_z, p4);
        assert_eq!(x5, 5);
        assert_eq!(y5, 11);
    }

    #[test]
    fn test_coleman_ordinary_torsion_annihilation_and_noise_identity() {
        let (curve, gen) = certify_ordinary_prime_order(1021, 1, 2)
            .or_else(|| {
                for b in 1..1021 {
                    if let Some(res) = certify_ordinary_prime_order(1021, 1, b) {
                        return Some(res);
                    }
                }
                None
            })
            .expect("ordinary prime-order curve at p=1021");
        let FpPoint::Affine { x, y } = gen else {
            panic!("affine");
        };
        let zc = ZModPrCurve::new(curve.p, 4, curve.a as u128, curve.b as u128);
        let s_hat = zc.canonical_torsion_lift(curve.order, x, y);
        assert_eq!(zc.coleman_integral_ordinary(curve.order, s_hat, 3), 0);

        let s_tilde = zc.hensel_lift_with_x((x as u128) + 7 * (curve.p as u128), y);
        let i_tilde = zc.coleman_integral_ordinary(curve.order, s_tilde, 3);
        let d_pt = zc.add(s_tilde, zc.neg(s_hat));
        let i_diff = zc.formal_log(zc.formal_uniformizer(d_pt, 3), 3);
        assert_ne!(i_tilde, 0);
        assert_eq!(i_tilde, i_diff);
    }

    #[test]
    fn test_phi2_phi3_cm_roots_and_symmetry() {
        let ctx = FpkCtx::fp(10007);
        assert!(ctx.is_zero(&eval_phi2_fpk(&ctx, &ctx.embed_fp(1728), &ctx.embed_fp(1728))));
        assert!(ctx.is_zero(&eval_phi2_fpk(&ctx, &ctx.embed_fp(0), &ctx.embed_i128(54_000))));
        assert!(ctx.is_zero(&eval_phi3_fpk(&ctx, &ctx.embed_fp(0), &ctx.embed_fp(0))));
        assert!(ctx.is_zero(&eval_phi3_fpk(&ctx, &ctx.embed_fp(0), &ctx.embed_i128(-12_288_000))));
        let x = ctx.embed_fp(1234);
        let y = ctx.embed_fp(5678);
        assert_eq!(eval_phi2_fpk(&ctx, &x, &y), eval_phi2_fpk(&ctx, &y, &x));
        assert_eq!(eval_phi3_fpk(&ctx, &x, &y), eval_phi3_fpk(&ctx, &y, &x));
    }

    #[test]
    fn test_psi3_psi5_vanish_on_exact_torsion() {
        // Find a curve over F_31 with rational 5-torsion and check psi5(x(Q)) == 0
        let p = 31u64;
        let mut checked_5 = false;
        let mut ops = OpCounter::default();
        for a in 1..p {
            for b in 1..p {
                let ord = direct_point_count_fp(p, a, b);
                if ord.is_multiple_of(5) {
                    let c = crate::arith::FpCurve {
                        p,
                        a,
                        b,
                        order: ord,
                    };
                    if let Some(pt) = crate::arith::find_first_point_fp(p, a, b) {
                        let q5 = c.smul(ord / 5, pt, &mut ops);
                        if let FpPoint::Affine { x, .. } = q5 {
                            let poly = psi5_poly_fp(a, b, p);
                            let mut acc = 0u64;
                            for &coef in poly.iter().rev() {
                                acc = crate::arith::add_mod_u64(
                                    crate::arith::mul_mod_u64(acc, x, p),
                                    coef,
                                    p,
                                );
                            }
                            assert_eq!(acc, 0);
                            checked_5 = true;
                            break;
                        }
                    }
                }
            }
            if checked_5 {
                break;
            }
        }
        assert!(checked_5);
        // Check psi3 has degree 4
        assert_eq!(psi3_poly_fp(1, 2, 37).len(), 5);
    }

    #[test]
    fn test_cyclefree_pollard_rho_exact_solve() {
        let mut found = None;
        for b in 1..4099 {
            if let Some(res) = certify_ordinary_prime_order(4099, 1, b) {
                found = Some(res);
                break;
            }
        }
        let (curve, gen) = found.expect("prime-order curve at p=4099");
        let mut dummy = OpCounter::default();
        let secret = 1234 % curve.order;
        let target = curve.smul(secret, gen, &mut dummy);
        assert!(curve.is_on_curve(target));
        let (sol, ops, _steps) = solve_cyclefree_pollard_rho_w16(&curve, gen, target, 42);
        assert_eq!(sol, secret);
        assert!(ops.ops30() > 0);
    }

    #[test]
    fn test_panel3_velu_all_ell_and_hecke_walks() {
        crate::panel3::smoke_test_single_mod15_curve();
    }

    #[test]
    fn test_coleman_eq_scalar_recovery_mod_p() {
        // E: y^2 = x^3 - x + 1, G = (1, 1) at first good ordinary odd-order prime >= 1009
        let mut recovered = false;
        let mut p = 1009u64;
        for _ in 0..500 {
            if crate::arith::is_prime_u64(p) {
                let a_fp = p - 1;
                if let Some(n_order) = crate::arith::count_order_bsgs_odd(p, a_fp, 1) {
                    if crate::arith::gcd_u64(n_order, p) == 1 {
                        let p4 = pow_u128_exact(p, 4);
                        let p3 = pow_u128_exact(p, 3);
                        let pu = p as u128;
                        let zc = ZModPrCurve::new(p, 4, p4 - 1, 1);
                        let g = ZModPrPoint { x: 1, y: 1, z: 1 };
                        let i_g = zc.coleman_integral_ordinary(n_order, g, 3);
                        if !i_g.is_multiple_of(pu * pu) {
                            let q7 = zc.smul(7, g);
                            let i_q7 = zc.coleman_integral_ordinary(n_order, q7, 3);
                            assert_eq!(i_q7, mul_mod_u128(7, i_g, p3));
                            let c_g = ((i_g / pu) % pu) as u64;
                            let c_7 = ((i_q7 / pu) % pu) as u64;
                            let inv_cg = crate::arith::inv_mod_u64(c_g, p).expect("unit");
                            assert_eq!(crate::arith::mul_mod_u64(c_7, inv_cg, p), 7);
                            recovered = true;
                            break;
                        }
                    }
                }
            }
            p += 2;
        }
        assert!(recovered);
    }
}
