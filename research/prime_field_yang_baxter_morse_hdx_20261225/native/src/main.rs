#![forbid(unsafe_code)]

use prime_yang_baxter_morse_hdx::panel1::{run_panel1, Panel1CurveResult, Panel1Report};
use prime_yang_baxter_morse_hdx::panel2::{run_panel2, Panel2CurveResult, Panel2Report};
use prime_yang_baxter_morse_hdx::panel3::{run_panel3, Panel3CurveResult, Panel3Report};
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn fmt_p1_curve(r: &Panel1CurveResult) -> String {
    format!(
        "{{\"label\":\"{}\",\"is_positive_control\":{},\"bits\":{},\"p\":{},\"k\":{},\"n_prime\":{},\"ord_n_p\":{},\"ybe_triples_tested\":{},\"ybe_triples_exact\":{},\"commutator_pairs_tested\":{},\"commutator_pairs_exact\":{},\"tq_nullity_one\":{},\"tq_nonzero_residuals\":{},\"pos_ctrl_trials\":{},\"pos_ctrl_recovered\":{},\"krylov_method\":\"{}\",\"bm_parity_checked\":{},\"bm_parity_exact\":{},\"krylov_q\":{},\"krylov_lambda0\":{},\"krylov_sn\":{},\"krylov_tr_l2\":{},\"krylov_tr_l3\":{},\"krylov_tr_l4\":{},\"krylov_tr_l5\":{},\"min_krylov_ratio\":{:.6},\"rho_trials\":{},\"rho_solved\":{},\"rho_mean_ops\":{:.3},\"rho_median_ops\":{:.3},\"rho_theo_ops\":{:.3},\"krylov_over_rho_ratio\":{:.4}}}",
        r.label,
        r.is_positive_control,
        r.bits,
        r.p,
        r.k,
        r.n_prime,
        r.ord_n_p,
        r.ybe_triples_tested,
        r.ybe_triples_exact,
        r.commutator_pairs_tested,
        r.commutator_pairs_exact,
        r.tq_nullity_one,
        r.tq_nonzero_residuals,
        r.pos_ctrl_trials,
        r.pos_ctrl_recovered,
        r.krylov_method,
        r.bm_parity_checked,
        r.bm_parity_exact,
        r.krylov_q,
        r.krylov_lambda0,
        r.krylov_sn,
        r.krylov_tr_l2,
        r.krylov_tr_l3,
        r.krylov_tr_l4,
        r.krylov_tr_l5,
        r.min_krylov_ratio,
        r.rho_summary.trials,
        r.rho_summary.solved,
        r.rho_summary.mean_group_ops,
        r.rho_summary.median_group_ops,
        r.rho_summary.theoretical_sqrt_pi_n_over_2,
        r.krylov_over_rho_ratio
    )
}

fn fmt_p2_curve(r: &Panel2CurveResult) -> String {
    format!(
        "{{\"label\":\"{}\",\"bits\":{},\"p\":{},\"n_prime\":{},\"fb_size\":{},\"target_relations\":{},\"f0\":{},\"f1\":{},\"f2\":{},\"c0\":{},\"c1\":{},\"c2\":{},\"pairs_01\":{},\"pairs_12\":{},\"euler_ok\":{},\"acyclic_ok\":{},\"ec_collapse_ratio\":{:.6},\"null_mean_collapse\":{:.6},\"null_std_collapse\":{:.6},\"collapse_z_score\":{:.4},\"null_mean_c1\":{:.3},\"chordal_f1\":{},\"chordal_c0\":{},\"chordal_c1\":{},\"chordal_c2\":{},\"chordal_collapse_ratio\":{:.6},\"homology_checked\":{},\"betti\":[{},{},{}],\"morse_inequalities_ok\":{},\"full_rel_rank_gfn\":{},\"two_core_kept_rels\":{},\"two_core_active_verts\":{},\"two_core_rank_gfn\":{},\"morse_crit2_rank_gfn\":{},\"e2e_ecdlp_checked\":{},\"e2e_ecdlp_recovered\":{},\"collection_group_ops\":{},\"rho_mean_ops\":{:.3},\"rho_median_ops\":{:.3},\"collection_over_rho_ratio\":{:.4}}}",
        r.label,
        r.bits,
        r.p,
        r.n_prime,
        r.fb_size,
        r.target_relations,
        r.ec_morse.f0,
        r.ec_morse.f1,
        r.ec_morse.f2,
        r.ec_morse.c0,
        r.ec_morse.c1,
        r.ec_morse.c2,
        r.ec_morse.pairs_01,
        r.ec_morse.pairs_12,
        r.ec_morse.euler_invariant_ok,
        r.ec_morse.gradient_acyclic_ok,
        r.ec_morse.collapse_ratio,
        r.null_mean_collapse,
        r.null_std_collapse,
        r.collapse_z_score,
        r.null_mean_c1,
        r.chordal_ctrl_morse.f1,
        r.chordal_ctrl_morse.c0,
        r.chordal_ctrl_morse.c1,
        r.chordal_ctrl_morse.c2,
        r.chordal_ctrl_morse.collapse_ratio,
        r.homology_checked,
        r.betti.0,
        r.betti.1,
        r.betti.2,
        r.morse_inequalities_ok,
        r.full_rel_rank_gfn,
        r.two_core_kept_rels,
        r.two_core_active_verts,
        r.two_core_rank_gfn,
        r.morse_crit2_rank_gfn,
        r.e2e_ecdlp_checked,
        r.e2e_ecdlp_recovered,
        r.collection_group_ops,
        r.rho_summary.mean_group_ops,
        r.rho_summary.median_group_ops,
        r.collection_over_rho_ratio
    )
}

fn fmt_p3_curve(r: &Panel3CurveResult) -> String {
    format!(
        "{{\"label\":\"{}\",\"bits\":{},\"p\":{},\"n_prime\":{},\"ec_active_link_verts\":{},\"ec_nontrivial_link_verts\":{},\"ec_trivial_small_links\":{},\"ec_max_link_deg\":{},\"ec_verts_deg_le2\":{},\"ec_garland_hdx_passes\":{},\"ec_min_link_lambda2\":{:.6},\"ec_mean_link_lambda2\":{:.6},\"null_mean_max_link_deg\":{:.3},\"ec_skel_lambda2\":{:.6},\"ec_skel_cheeger_h0\":{:.6},\"null_mean_skel_lambda2\":{:.6},\"null_std_skel_lambda2\":{:.6},\"skel_lambda2_z\":{:.4},\"null_mean_skel_cheeger_h0\":{:.6},\"null_std_skel_cheeger_h0\":{:.6},\"skel_cheeger_z\":{:.4},\"planted_2cluster_lambda2\":{:.6},\"planted_2cluster_cheeger_h0\":{:.6},\"planted_2cluster_flagged\":{},\"miller_relations_checked\":{},\"miller_collinear_exact\":{},\"dlog_cocycle_exact\":{},\"coboundary_rank_checked\":{},\"unweighted_d1_rank_fp\":{},\"miller_weighted_d1_rank_fp\":{},\"null_mean_weighted_d1_rank_fp\":{:.3},\"miller_rank_gap\":{}}}",
        r.label,
        r.bits,
        r.p,
        r.n_prime,
        r.ec_link_audit.active_vertices,
        r.ec_link_audit.nontrivial_link_vertices,
        r.ec_link_audit.trivial_small_links,
        r.ec_link_audit.max_link_degree,
        r.ec_link_audit.vertices_with_deg_le2,
        r.ec_link_audit.garland_hdx_passes,
        r.ec_link_audit.min_link_lambda2,
        r.ec_link_audit.mean_link_lambda2,
        r.null_mean_max_link_deg,
        r.ec_skel_lambda2,
        r.ec_skel_cheeger_h0,
        r.null_mean_skel_lambda2,
        r.null_std_skel_lambda2,
        r.skel_lambda2_z,
        r.null_mean_skel_cheeger_h0,
        r.null_std_skel_cheeger_h0,
        r.skel_cheeger_z,
        r.planted_2cluster_lambda2,
        r.planted_2cluster_cheeger_h0,
        r.planted_2cluster_flagged,
        r.miller_relations_checked,
        r.miller_collinear_exact,
        r.dlog_cocycle_exact,
        r.coboundary_rank_checked,
        r.unweighted_d1_rank_fp,
        r.miller_weighted_d1_rank_fp,
        r.null_mean_weighted_d1_rank_fp,
        r.miller_rank_gap
    )
}

fn build_json(p1: &Panel1Report, p2: &Panel2Report, p3: &Panel3Report, elapsed_s: f64) -> String {
    let p1_pos = p1
        .positive_controls
        .iter()
        .map(fmt_p1_curve)
        .collect::<Vec<_>>()
        .join(",\n      ");
    let p1_main = p1
        .main_ladder
        .iter()
        .map(fmt_p1_curve)
        .collect::<Vec<_>>()
        .join(",\n      ");
    let p2_curves = p2
        .curves
        .iter()
        .map(fmt_p2_curve)
        .collect::<Vec<_>>()
        .join(",\n      ");
    let p3_curves = p3
        .curves
        .iter()
        .map(fmt_p3_curve)
        .collect::<Vec<_>>()
        .join(",\n      ");
    let falsifier = p1.falsifier_triggered || p2.falsifier_triggered || p3.falsifier_triggered;

    format!(
        "{{\n  \"experiment\": \"PRIME-YANG-BAXTER-MORSE-HDX-20261225\",\n  \"wave\": \"48B\",\n  \"elapsed_s\": {:.4},\n  \"falsifier_triggered\": {},\n  \"panel1\": {{\n    \"idea\": \"IDEA-102\",\n    \"total_ybe_triples\": {},\n    \"total_ybe_exact\": {},\n    \"ybe_exact_rate\": {:.6},\n    \"total_commutator_pairs\": {},\n    \"total_commutator_exact\": {},\n    \"all_tq_exact_nullity_one\": {},\n    \"pos_ctrl_total\": {},\n    \"pos_ctrl_recovered\": {},\n    \"min_krylov_ratio\": {:.6},\n    \"all_bm_parity_exact\": {},\n    \"falsifier_triggered\": {},\n    \"positive_controls\": [\n      {}\n    ],\n    \"main_ladder\": [\n      {}\n    ]\n  }},\n  \"panel2\": {{\n    \"idea\": \"IDEA-073\",\n    \"all_euler_ok\": {},\n    \"all_acyclic_ok\": {},\n    \"all_morse_inequalities_ok\": {},\n    \"all_chordal_ctrl_above_95pct\": {},\n    \"all_e2e_ecdlp_recovered\": {},\n    \"max_abs_z_collapse\": {:.4},\n    \"falsifier_triggered\": {},\n    \"curves\": [\n      {}\n    ]\n  }},\n  \"panel3\": {{\n    \"idea\": \"IDEA-164\",\n    \"total_ec_active_vertices\": {},\n    \"total_ec_deg_le2_vertices\": {},\n    \"max_ec_link_degree\": {},\n    \"garland_hdx_pass_count\": {},\n    \"planted_2cluster_flagged\": {},\n    \"total_miller_relations\": {},\n    \"total_miller_collinear_exact\": {},\n    \"total_dlog_cocycle_exact\": {},\n    \"max_abs_z_skel_lambda2\": {:.4},\n    \"max_abs_z_skel_cheeger\": {:.4},\n    \"max_abs_miller_rank_gap\": {},\n    \"falsifier_triggered\": {},\n    \"curves\": [\n      {}\n    ]\n  }}\n}}\n",
        elapsed_s,
        falsifier,
        p1.total_ybe_triples,
        p1.total_ybe_exact,
        p1.ybe_exact_rate,
        p1.total_commutator_pairs,
        p1.total_commutator_exact,
        p1.all_tq_exact_nullity_one,
        p1.pos_ctrl_total,
        p1.pos_ctrl_recovered,
        p1.min_krylov_ratio,
        p1.all_bm_parity_exact,
        p1.falsifier_triggered,
        p1_pos,
        p1_main,
        p2.all_euler_ok,
        p2.all_acyclic_ok,
        p2.all_morse_inequalities_ok,
        p2.all_chordal_ctrl_above_95pct,
        p2.all_e2e_ecdlp_recovered,
        p2.max_abs_z_collapse,
        p2.falsifier_triggered,
        p2_curves,
        p3.total_ec_active_vertices,
        p3.total_ec_deg_le2_vertices,
        p3.max_ec_link_degree,
        p3.garland_hdx_pass_count,
        p3.planted_2cluster_flagged,
        p3.total_miller_relations,
        p3.total_miller_collinear_exact,
        p3.total_dlog_cocycle_exact,
        p3.max_abs_z_skel_lambda2,
        p3.max_abs_z_skel_cheeger,
        p3.max_abs_miller_rank_gap,
        p3.falsifier_triggered,
        p3_curves
    )
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path = String::from("results/measurements.json");
    let mut i = 1usize;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = args[i + 1].clone();
            i += 2;
        } else {
            i += 1;
        }
    }

    let t0 = Instant::now();
    let p1 = run_panel1(20261225102);
    let (p2, complexes) = run_panel2(20261225073, 16);
    let p3 = run_panel3(&complexes, 20261225164, 16, 160);
    let elapsed_s = t0.elapsed().as_secs_f64();

    let json = build_json(&p1, &p2, &p3, elapsed_s);
    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create output directory");
        }
    }
    fs::write(&out_path, &json).expect("write measurements json");

    println!(
        "Wave 48B complete in {:.3}s | P1 YBE={}/{} [T,T]=0 {}/{} pos_ctrl={}/{} min_krylov_ratio={:.4} | P2 euler={} acyclic={} chordal>95%={} e2e={} max|Z|={:.3} | P3 max_link_deg={} hdx_pass={} 2cluster={}/4 miller={}/{} cocycle={}/{} | falsifier={}",
        elapsed_s,
        p1.total_ybe_exact,
        p1.total_ybe_triples,
        p1.total_commutator_exact,
        p1.total_commutator_pairs,
        p1.pos_ctrl_recovered,
        p1.pos_ctrl_total,
        p1.min_krylov_ratio,
        p2.all_euler_ok,
        p2.all_acyclic_ok,
        p2.all_chordal_ctrl_above_95pct,
        p2.all_e2e_ecdlp_recovered,
        p2.max_abs_z_collapse,
        p3.max_ec_link_degree,
        p3.garland_hdx_pass_count,
        p3.planted_2cluster_flagged,
        p3.total_miller_collinear_exact,
        p3.total_miller_relations,
        p3.total_dlog_cocycle_exact,
        p3.total_miller_relations,
        p1.falsifier_triggered || p2.falsifier_triggered || p3.falsifier_triggered
    );
}

#[cfg(test)]
mod tests {
    use prime_yang_baxter_morse_hdx::fp::{
        add_mod, berlekamp_massey, dense_rank_mod, mul_mod, mult_order_mod_prime, sparse_rank_mod,
        SplitMix64, WeierstrassCurve,
    };
    use prime_yang_baxter_morse_hdx::panel1::{
        solve_baxter_tq_exact, JacobiCurve, POS_CONTROLS,
    };
    use prime_yang_baxter_morse_hdx::panel2::{
        build_semaev_complex, compute_simplicial_betti_mod, generate_planted_chordal_cone,
        run_forman_morse, two_core_prune, EC_CURVES,
    };
    use prime_yang_baxter_morse_hdx::panel3::{generate_planted_2cluster_complex, run_panel3};
    use prime_yang_baxter_morse_hdx::rho::solve_rho_w16;

    #[test]
    fn test_panel1_ybe_and_tq_exact_pos_ctrl() {
        let spec = &POS_CONTROLS[2]; // p=251, N=29
        let curve = JacobiCurve::new(spec.p, spec.k, spec.n_prime, spec.cofactor);
        assert_eq!(mult_order_mod_prime(spec.p, spec.n_prime), 28);
        let g = curve.find_subgroup_generator();
        let orbit: Vec<_> = (0..spec.n_prime).map(|m| curve.mul(m, g)).collect();
        for i in 1..6 {
            for j in 1..6 {
                assert!(curve.check_ybe(orbit[i], orbit[j], g));
            }
        }
        let lam0: Vec<u64> = orbit.iter().map(|&u| curve.bell_eigenvalues_l2(u, g).0).collect();
        let (q_vec, ok, res) = solve_baxter_tq_exact(&orbit, &lam0, spec.p);
        assert!(ok && res == 0);
        let mut doubled = q_vec.clone();
        doubled.extend_from_slice(&q_vec);
        assert_eq!(berlekamp_massey(&doubled, spec.p), 29);
    }

    #[test]
    fn test_panel1_bell_eigenvectors_match_full_t2_matrix() {
        let spec = &POS_CONTROLS[0]; // p=107, N=13
        let curve = JacobiCurve::new(spec.p, spec.k, spec.n_prime, spec.cofactor);
        let g = curve.find_subgroup_generator();
        for m in 0..spec.n_prime {
            let u = curve.mul(m, g);
            let t2 = curve.transfer_matrix(u, g, 2);
            let (l0, l1) = curve.bell_eigenvalues_l2(u, g);
            // Bell-0 = [1, 0, 0, 1], Bell-1 = [1, 0, 0, -1]
            let r0_plus = add_mod(t2[0][0], t2[0][3], spec.p);
            let r3_plus = add_mod(t2[3][0], t2[3][3], spec.p);
            assert_eq!(r0_plus, l0);
            assert_eq!(r3_plus, l0);
            assert_eq!(add_mod(t2[1][0], t2[1][3], spec.p), 0);
            let r0_minus = (t2[0][0] + spec.p - t2[0][3]) % spec.p;
            assert_eq!(r0_minus, l1);
            // Also verify trace_transfer matches sum of diagonal of T_L for L=2,3
            let tr2 = (0..4).fold(0u64, |acc, i| add_mod(acc, t2[i][i], spec.p));
            assert_eq!(tr2, curve.trace_transfer(u, g, 2));
            let t3 = curve.transfer_matrix(u, g, 3);
            let tr3 = (0..8).fold(0u64, |acc, i| add_mod(acc, t3[i][i], spec.p));
            assert_eq!(tr3, curve.trace_transfer(u, g, 3));
        }
    }

    #[test]
    fn test_panel2_forman_morse_invariants_and_chordal_ctrl() {
        let spec = &EC_CURVES[0]; // 12b
        let data = build_semaev_complex(spec, 20261225073);
        let f0 = data.points.len();
        let tris: Vec<[usize; 3]> = data.relations.iter().map(|r| r.verts).collect();
        let ec_m = run_forman_morse(f0, &tris);
        assert!(ec_m.euler_invariant_ok);
        assert!(ec_m.gradient_acyclic_ok);
        let (b0, b1, b2, _, _) = compute_simplicial_betti_mod(f0, &tris, spec.n_prime);
        assert!(ec_m.c0 >= b0 && ec_m.c1 >= b1 && ec_m.c2 >= b2);

        let cone = generate_planted_chordal_cone(f0, tris.len());
        let cm = run_forman_morse(f0, &cone);
        assert!(cm.euler_invariant_ok && cm.gradient_acyclic_ok);
        assert_eq!((cm.c0, cm.c1, cm.c2), (1, 0, 0));
        assert!(cm.collapse_ratio > 0.99);

        let (kept, active_v) = two_core_prune(f0, &data.relations);
        assert!(kept.len() <= data.relations.len());
        assert!(active_v <= f0);
    }

    #[test]
    fn test_panel3_link_deg2_miller_and_planted_2cluster() {
        let spec = &EC_CURVES[0];
        let data = build_semaev_complex(spec, 20261225073);
        let rep = run_panel3(&[data], 20261225164, 4, 100);
        assert_eq!(rep.max_ec_link_degree, 2);
        assert_eq!(rep.garland_hdx_pass_count, 0);
        assert_eq!(rep.total_miller_collinear_exact, rep.total_miller_relations);
        assert_eq!(rep.total_dlog_cocycle_exact, rep.total_miller_relations);
        assert_eq!(rep.planted_2cluster_flagged, 1);

        let mut rng = SplitMix64::new(42);
        let tris = generate_planted_2cluster_complex(80, 140, 95, 100, &mut rng);
        assert_eq!(tris.len(), 140);
    }

    #[test]
    fn test_sparse_vs_dense_rank_parity() {
        let p = 1009u64;
        let mut rng = SplitMix64::new(999);
        let mut dense = vec![vec![0u64; 18]; 24];
        let mut sparse = Vec::new();
        for row in &mut dense {
            let mut srow = Vec::new();
            for _ in 0..4 {
                let c = rng.gen_usize(18);
                let v = 1 + rng.gen_range(p - 1);
                row[c] = add_mod(row[c], v, p);
            }
            for (c, &v) in row.iter().enumerate() {
                if v != 0 {
                    srow.push((c, v));
                }
            }
            sparse.push(srow);
        }
        assert_eq!(dense_rank_mod(dense, p), sparse_rank_mod(&sparse, p));
    }

    #[test]
    fn test_pollard_rho_exact_recovery_both_groups() {
        let jspec = &POS_CONTROLS[1];
        let jcurve = JacobiCurve::new(jspec.p, jspec.k, jspec.n_prime, jspec.cofactor);
        let jg = jcurve.find_subgroup_generator();
        let jq = jcurve.mul(11, jg);
        let (jk, _) = solve_rho_w16(&jcurve, jg, jq, 12345).expect("jacobi rho failed");
        assert_eq!(jk, 11);

        let wspec = &EC_CURVES[0];
        let wcurve = WeierstrassCurve { p: wspec.p, a: wspec.a, b: wspec.b, n: wspec.n_prime };
        let wg = wcurve.find_generator();
        let wq = wcurve.mul(1777, wg);
        let (wk, _) = solve_rho_w16(&wcurve, wg, wq, 54321).expect("weierstrass rho failed");
        assert_eq!(wk, 1777);
        assert_eq!(mul_mod(wk, 1, wspec.n_prime), 1777);
    }
}
