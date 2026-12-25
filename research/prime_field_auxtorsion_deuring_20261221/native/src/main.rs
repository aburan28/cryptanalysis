#![forbid(unsafe_code)]

//! Experiment `AUXTORSION-AND-DEURING-20261221` standalone zero-dependency harness:
//! - Part A: `LEAD-ICP-auxiliary-curve-torsion-base` (`IDEA-20261109-61a2cf`)
//! - Part B: `LEAD-ICP-deuring-isogeny-factor-base` (`G32-002`)

pub mod ec;
pub mod fp;
pub mod msolve;
pub mod part_a;
pub mod part_b;
pub mod poly;

use std::env;
use std::fs;
use std::time::Instant;

use part_a::{run_part_a, PartASummary};
use part_b::{run_part_b, PartBSummary};

const ROOT_SEED: u64 = 2_026_122_101;

fn render_summary_json(pa: &PartASummary, pb: &PartBSummary, wall_s: f64) -> String {
    let slope_reduction_s3_pct =
        (1.0 - pa.s3_slope_tors_split / pa.s3_slope_flat_rand) * 100.0;
    let slope_reduction_s4_pct =
        (1.0 - pa.s4_slope_tors_split / pa.s4_slope_flat_rand) * 100.0;
    let aux_yield_excess_pct = (pa.pno_yield_ratio_tors_over_rand - 1.0) * 100.0;

    let falsifier_aux_yield = aux_yield_excess_pct >= 20.0;
    let falsifier_msolve_slope =
        slope_reduction_s3_pct > 15.0 || slope_reduction_s4_pct > 15.0;
    let falsifier_deuring = pb.max_coverage_excess_pct >= 20.0
        || pb
            .cells
            .iter()
            .any(|c| c.group_ops_ratio_deuring_over_rho < 1.0);
    let falsifier_fired = falsifier_aux_yield || falsifier_msolve_slope || falsifier_deuring;

    let mut out = String::with_capacity(65_536);
    out.push_str("{\n");
    out.push_str("  \"schema\": \"auxtorsion-deuring-results/v1\",\n");
    out.push_str("  \"study_id\": \"AUXTORSION-AND-DEURING-20261221\",\n");
    out.push_str(&format!("  \"root_seed\": {ROOT_SEED},\n"));
    out.push_str(&format!("  \"wall_seconds\": {wall_s:.4},\n"));
    out.push_str(&format!("  \"falsifier_fired\": {falsifier_fired},\n"));
    out.push_str(&format!(
        "  \"verdict\": \"{}\",\n",
        if falsifier_fired {
            "open_lead_falsifier_triggered"
        } else {
            "refuted_both_leads_closed"
        }
    ));

    // Part A block
    out.push_str("  \"part_a_auxtorsion\": {\n");
    out.push_str(&format!(
        "    \"total_bijection_checks\": {},\n",
        pa.total_bijection_checks
    ));
    out.push_str(&format!(
        "    \"total_bijection_mismatches\": {},\n",
        pa.total_bijection_mismatches
    ));
    out.push_str(&format!(
        "    \"total_wei_mont_mismatches\": {},\n",
        pa.total_wei_mont_mismatches
    ));
    out.push_str(&format!(
        "    \"total_planted_checks\": {},\n",
        pa.total_planted_checks
    ));
    out.push_str(&format!(
        "    \"total_planted_recovered\": {},\n",
        pa.total_planted_recovered
    ));
    out.push_str(&format!(
        "    \"total_wrong_aux_hits\": {},\n",
        pa.total_wrong_aux_hits
    ));
    out.push_str(&format!(
        "    \"pno_tors_hits_total\": {},\n",
        pa.pno_tors_hits_total
    ));
    out.push_str(&format!(
        "    \"pno_rand0_hits_total\": {},\n",
        pa.pno_rand0_hits_total
    ));
    out.push_str(&format!(
        "    \"pno_rand1_hits_total\": {},\n",
        pa.pno_rand1_hits_total
    ));
    out.push_str(&format!(
        "    \"pno_yield_ratio_tors_over_rand\": {:.6},\n",
        pa.pno_yield_ratio_tors_over_rand
    ));
    out.push_str(&format!(
        "    \"pno_yield_excess_pct\": {:.4},\n",
        aux_yield_excess_pct
    ));
    out.push_str(&format!(
        "    \"pmu_ladder_over_mub_fmul_ratio_m3\": {:.4},\n",
        pa.pmu_ladder_over_mub_fmul_ratio_m3
    ));
    out.push_str(&format!(
        "    \"pmu_ladder_over_mub_fmul_ratio_m4\": {:.4},\n",
        pa.pmu_ladder_over_mub_fmul_ratio_m4
    ));
    out.push_str(&format!(
        "    \"s3_slope_tors_split\": {:.6},\n",
        pa.s3_slope_tors_split
    ));
    out.push_str(&format!(
        "    \"s3_slope_flat_rand\": {:.6},\n",
        pa.s3_slope_flat_rand
    ));
    out.push_str(&format!(
        "    \"s4_slope_tors_split\": {:.6},\n",
        pa.s4_slope_tors_split
    ));
    out.push_str(&format!(
        "    \"s4_slope_flat_rand\": {:.6},\n",
        pa.s4_slope_flat_rand
    ));
    out.push_str(&format!(
        "    \"s3_slope_tors_qrs\": {:.6},\n",
        pa.s3_slope_tors_qrs
    ));
    out.push_str(&format!(
        "    \"s3_slope_rand_qrs\": {:.6},\n",
        pa.s3_slope_rand_qrs
    ));

    out.push_str("    \"blind_dlp\": {\n");
    out.push_str(&format!("      \"p\": {},\n", pa.blind_dlp.p));
    out.push_str(&format!("      \"order_r\": {},\n", pa.blind_dlp.order_r));
    out.push_str(&format!("      \"b_tors\": {},\n", pa.blind_dlp.b_tors));
    out.push_str(&format!(
        "      \"factor_base_pts\": {},\n",
        pa.blind_dlp.factor_base_pts
    ));
    out.push_str(&format!(
        "      \"targets_solved\": {},\n",
        pa.blind_dlp.targets_solved
    ));
    out.push_str(&format!(
        "      \"targets_total\": {},\n",
        pa.blind_dlp.targets_total
    ));
    out.push_str(&format!(
        "      \"ic_total_fmul\": {},\n",
        pa.blind_dlp.ic_total_fmul
    ));
    out.push_str(&format!(
        "      \"ic_total_group_ops\": {},\n",
        pa.blind_dlp.ic_total_group_ops
    ));
    out.push_str(&format!(
        "      \"rho_total_fmul\": {},\n",
        pa.blind_dlp.rho_total_fmul
    ));
    out.push_str(&format!(
        "      \"rho_total_group_ops\": {},\n",
        pa.blind_dlp.rho_total_group_ops
    ));
    out.push_str(&format!(
        "      \"fmul_ratio_ic_over_rho\": {:.4}\n",
        pa.blind_dlp.fmul_ratio_ic_over_rho
    ));
    out.push_str("    },\n");

    out.push_str("    \"msolve_rows\": [\n");
    for (i, r) in pa.msolve_rows.iter().enumerate() {
        out.push_str(&format!(
            "      {{\"p\": {}, \"poly\": \"{}\", \"B\": {}, \"vx_size\": {}, \"presentation\": \"{}\", \"target\": \"{}\", \"D_wall\": {}, \"max_rows\": {}, \"max_cols\": {}, \"zero_reductions\": {}, \"elapsed_s\": {:.4}, \"planted_verified\": {}}}",
            r.p,
            r.poly_kind,
            r.b_tors,
            r.vx_size,
            r.presentation,
            r.target_kind,
            r.solving_degree,
            r.max_rows,
            r.max_cols,
            r.zero_reductions,
            r.elapsed_s,
            r.planted_verified
        ));
        if i + 1 < pa.msolve_rows.len() {
            out.push(',');
        }
        out.push('\n');
    }
    out.push_str("    ],\n");

    out.push_str("    \"batch_cells\": [\n");
    for (i, c) in pa.cells.iter().enumerate() {
        let mu_str = match c.avg_fmul_mu_b {
            Some(v) => format!("{v:.2}"),
            None => "null".to_string(),
        };
        out.push_str(&format!(
            "      {{\"tier\": \"{}\", \"p_kind\": \"{}\", \"p\": {}, \"r\": {}, \"B\": {}, \"vx_size\": {}, \"m\": {}, \"aux_A_M\": {}, \"aux_order\": {}, \"bijection_mismatches\": {}, \"wei_mont_mismatches\": {}, \"planted_recovered\": {}, \"wrong_aux_hits\": {}, \"tors_hits\": {}, \"rand0_hits\": {}, \"rand1_hits\": {}, \"avg_fmul_ladder\": {:.2}, \"avg_fmul_graeffe\": {:.2}, \"avg_fmul_mu_b\": {}}}",
            c.tier,
            c.p_kind,
            c.p,
            c.target_order_r,
            c.b_tors,
            c.vx_size,
            c.arity_m,
            c.aux_a_m,
            c.aux_order,
            c.bijection_mismatches,
            c.wei_mont_mismatches,
            c.planted_recovered,
            c.wrong_aux_hits,
            c.tors_zero_hits,
            c.rand_rep0_zero_hits,
            c.rand_rep1_zero_hits,
            c.avg_fmul_aux_ladder,
            c.avg_fmul_graeffe,
            mu_str
        ));
        if i + 1 < pa.cells.len() {
            out.push(',');
        }
        out.push('\n');
    }
    out.push_str("    ]\n");
    out.push_str("  },\n");

    // Part B block
    out.push_str("  \"part_b_deuring\": {\n");
    out.push_str(&format!(
        "    \"prime_order_l2_l3_splits_observed\": {},\n",
        pb.prime_order_l2_l3_splits_observed
    ));
    out.push_str(&format!(
        "    \"total_ideal_walks\": {},\n",
        pb.total_ideal_walks
    ));
    out.push_str(&format!(
        "    \"total_principal_walk_cycles\": {},\n",
        pb.total_principal_walk_cycles
    ));
    out.push_str(&format!(
        "    \"total_curve_action_checks\": {},\n",
        pb.total_curve_action_checks
    ));
    out.push_str(&format!(
        "    \"total_curve_action_mismatches\": {},\n",
        pb.total_curve_action_mismatches
    ));
    out.push_str(&format!(
        "    \"total_norm_congruence_mismatches\": {},\n",
        pb.total_norm_congruence_mismatches
    ));
    out.push_str(&format!(
        "    \"mean_coverage_ratio_deuring_over_rand\": {:.6},\n",
        pb.mean_coverage_ratio_deuring_over_rand
    ));
    out.push_str(&format!(
        "    \"max_coverage_excess_pct\": {:.4},\n",
        pb.max_coverage_excess_pct
    ));
    out.push_str(&format!(
        "    \"mean_blind_dlp_ops_ratio_over_rho\": {:.4},\n",
        pb.mean_blind_dlp_ops_ratio_over_rho
    ));
    out.push_str("    \"cells\": [\n");
    for (i, c) in pb.cells.iter().enumerate() {
        let sp = c
            .split_primes
            .iter()
            .map(|q| q.to_string())
            .collect::<Vec<_>>()
            .join(", ");
        out.push_str(&format!(
            "      {{\"bits\": {}, \"cofactor\": {}, \"p\": {}, \"trace_t\": {}, \"order_r\": {}, \"disc_delta\": {}, \"split_primes\": [{}], \"ideal_walks\": {}, \"principal_walk_cycles\": {}, \"smooth_principal_endos\": {}, \"distinct_deuring_scalars\": {}, \"curve_action_checks\": {}, \"curve_action_mismatches\": {}, \"norm_mismatches\": {}, \"pair_cov_deuring\": {}, \"pair_cov_rand0\": {}, \"pair_cov_rand1\": {}, \"triple_cov_deuring\": {}, \"triple_cov_rand0\": {}, \"triple_cov_rand1\": {}, \"coverage_ratio\": {:.6}, \"blind_dlp_solved\": {}, \"blind_deuring_group_ops\": {}, \"blind_rho_group_ops\": {}, \"dlp_ops_ratio_over_rho\": {:.4}}}",
            c.bits,
            c.cofactor,
            c.p,
            c.trace_t,
            c.order_r,
            c.disc_delta,
            sp,
            c.ideal_walks_enumerated,
            c.principal_walk_cycles,
            c.smooth_principal_endos,
            c.distinct_deuring_scalars,
            c.curve_action_checks,
            c.curve_action_mismatches,
            c.norm_congruence_mismatches,
            c.pair_sum_cov_deuring,
            c.pair_sum_cov_rand0,
            c.pair_sum_cov_rand1,
            c.triple_walk_cov_deuring,
            c.triple_walk_cov_rand0,
            c.triple_walk_cov_rand1,
            c.coverage_ratio_deuring_over_rand,
            c.blind_dlp_solved,
            c.blind_deuring_group_ops,
            c.blind_rho_group_ops,
            c.group_ops_ratio_deuring_over_rho
        ));
        if i + 1 < pb.cells.len() {
            out.push(',');
        }
        out.push('\n');
    }
    out.push_str("    ]\n");
    out.push_str("  }\n");
    out.push_str("}\n");
    out
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path: Option<String> = None;
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = Some(args[i + 1].clone());
            i += 2;
        } else {
            panic!("unknown CLI argument: {}", args[i]);
        }
    }

    let t0 = Instant::now();
    let pa = run_part_a(ROOT_SEED);
    let pb = run_part_b(ROOT_SEED);
    let wall_s = t0.elapsed().as_secs_f64();

    assert_eq!(pa.total_bijection_mismatches, 0);
    assert_eq!(pa.total_wei_mont_mismatches, 0);
    assert_eq!(pa.total_planted_recovered, pa.total_planted_checks);
    assert_eq!(pa.total_wrong_aux_hits, 0);
    assert_eq!(pb.prime_order_l2_l3_splits_observed, 0);
    assert_eq!(pb.total_curve_action_mismatches, 0);
    assert_eq!(pb.total_norm_congruence_mismatches, 0);

    let json = render_summary_json(&pa, &pb, wall_s);
    if let Some(path) = out_path {
        fs::write(&path, &json).expect("write results-summary.json");
        println!("wrote {path} in {wall_s:.3}s");
    } else {
        print!("{json}");
    }
}

#[cfg(test)]
mod tests {
    use crate::ec::{pollard_rho_negation, qring_weierstrass_b_ladder, WeierstrassCurve};
    use crate::fp::{fp_neg, fp_sub, OpCounts, SplitMix64};
    use crate::part_a::{
        filter_roots_aux_torsion_ladder, select_aux_and_bad_curves, select_target_curve,
        semaev_s4_univariate, semaev_s5_univariate,
    };
    use crate::part_b::{
        compose_with_prime_ideal, principal_generator_lagrange, realize_deuring_curve,
        split_prime_roots, QuadraticIdeal, DEURING_CELLS,
    };
    use crate::poly::{
        fp_roots_of_monic, poly_add, poly_eval, poly_gcd, poly_monic, poly_mul,
    };

    #[test]
    fn test_bsgs_matches_bruteforce_small_prime() {
        let p = 1009u64;
        for b in 1..15u64 {
            if let Some(c) = WeierstrassCurve::new(p, 3, b) {
                let bsgs_n = c.count_points();
                let mut ops = OpCounts::default();
                let mut brute_n = 1u64;
                for x in 0..p {
                    let rhs = c.rhs(x, &mut ops);
                    let leg = crate::fp::fp_legendre(rhs, p, &mut ops);
                    if leg == 0 {
                        brute_n += 1;
                    } else if leg == 1 {
                        brute_n += 2;
                    }
                }
                assert_eq!(bsgs_n, brute_n, "BSGS mismatch at b={b}");
            }
        }
    }

    #[test]
    fn test_semaev_s4_and_s5_vanish_on_exact_curve_sums() {
        let (curve, r, g) = select_target_curve(72_937);
        let mut ops = OpCounts::default();
        let mut gops = 0u64;
        let p1 = curve.scalar_mul(19, Some(g), &mut gops, &mut ops).unwrap();
        let p2 = curve.scalar_mul(47, Some(g), &mut gops, &mut ops).unwrap();
        let p3 = curve.scalar_mul(103, Some(g), &mut gops, &mut ops).unwrap();
        let p4 = curve.scalar_mul(251, Some(g), &mut gops, &mut ops).unwrap();

        let r3 = curve
            .add(
                curve.add(Some(p1), Some(p2), &mut gops, &mut ops),
                Some(p3),
                &mut gops,
                &mut ops,
            )
            .unwrap();
        let h4 = semaev_s4_univariate(p1.0, p2.0, r3.0, curve.a, curve.b, curve.p, &mut ops);
        assert_eq!(poly_eval(&h4, p3.0, curve.p, &mut ops), 0);

        let r4 = curve.add(Some(r3), Some(p4), &mut gops, &mut ops).unwrap();
        let h5 = semaev_s5_univariate([p1.0, p2.0, p3.0], r4.0, curve.a, curve.b, curve.p, &mut ops);
        assert_eq!(poly_eval(&h5, p4.0, curve.p, &mut ops), 0);
        let _ = r;
    }

    #[test]
    fn test_aux_ladder_bijection_and_montgomery_weierstrass_parity() {
        let p = 72_937u64; // 17, 33, 65 all fail to divide p - 1!
        assert_ne!((p - 1) % 17, 0);
        assert_ne!((p - 1) % 33, 0);
        assert_ne!((p - 1) % 65, 0);

        let (tcurve, _, _) = select_target_curve(p);
        let aux = select_aux_and_bad_curves(p, 17);
        let (aux_wei, shift) = aux.mont.to_weierstrass();
        let mut rng = SplitMix64::new(123_456);
        let mut ops = OpCounts::default();

        for i in 0..32u64 {
            // Mix planted torsion roots and random non-torsion roots into h(X) = S_4!
            let x1 = aux.vx_torsion[(i as usize) % aux.vx_torsion.len()];
            let x2 = (i * 131 + 17) % (p - 1) + 1;
            let xr = (i * 257 + 41) % (p - 1) + 1;
            let h = semaev_s4_univariate(x1, x2, xr, tcurve.a, tcurve.b, p, &mut ops);
            let mut got = filter_roots_aux_torsion_ladder(&aux.mont, 17, &h, &mut rng, &mut ops);
            got.sort_unstable();

            let mut brute: Vec<u64> = aux
                .vx_torsion
                .iter()
                .copied()
                .filter(|&vx| poly_eval(&h, vx, p, &mut ops) == 0)
                .collect();
            brute.sort_unstable();
            assert_eq!(got, brute);

            // Weierstrass [B]-ladder cross-check
            let neg_sh = fp_neg(shift, p, &mut ops);
            let mut h_sh = vec![0u64];
            for &c in h.iter().rev() {
                h_sh = poly_mul(&h_sh, &[neg_sh, 1], p, &mut ops);
                h_sh = poly_add(&h_sh, &[c], p, &mut ops);
            }
            let h_sh_mon = poly_monic(&h_sh, p, &mut ops);
            let (_, psi_sq) = qring_weierstrass_b_ladder(&aux_wei, 17, &h_sh_mon, &mut ops);
            let gw = poly_gcd(&psi_sq, &h_sh_mon, p, &mut ops);
            let mut w_roots: Vec<u64> = fp_roots_of_monic(&gw, p, &mut rng, &mut ops)
                .into_iter()
                .map(|xw| fp_sub(xw, shift, p, &mut ops))
                .collect();
            w_roots.sort_unstable();
            assert_eq!(w_roots, brute);

            // Bad curve must yield 0 hits
            let bad_hits =
                filter_roots_aux_torsion_ladder(&aux.bad_mont, 17, &h, &mut rng, &mut ops);
            assert!(bad_hits.is_empty());
        }
    }

    #[test]
    fn test_deuring_lagrange_principal_and_frobenius_collapse() {
        let spec = &DEURING_CELLS[4]; // 14-bit h=3 cell with ALL {3,5,7,11} split
        let (curve, g_pt) = realize_deuring_curve(spec);
        let p = spec.p;
        let t = spec.trace_t;
        let r = spec.order_r;

        // Verify all 4 primes {3, 5, 7, 11} split!
        for &ell in &[3u64, 5, 7, 11] {
            assert!(split_prime_roots(ell, t, p).is_some());
        }

        // Compose split ideals up to length 5 and check every extracted principal generator
        let (mu3, _) = split_prime_roots(3, t, p).unwrap();
        let (mu5, _) = split_prime_roots(5, t, p).unwrap();
        let mut cur = QuadraticIdeal {
            norm_m: 3,
            root_u: mu3 as i128,
        };
        let mut ops = OpCounts::default();
        let mut gops = 0u64;
        for step in 0..8 {
            let (ell, mu) = if step % 2 == 0 {
                (5i128, mu5 as i128)
            } else {
                (3i128, mu3 as i128)
            };
            cur = compose_with_prime_ideal(cur, ell, mu, t as i128, p as i128).unwrap();
            if let Some((a, b)) = principal_generator_lagrange(cur, t as i128, p as i128) {
                let norm = (a as i128) * (a as i128)
                    + (a as i128) * (b as i128) * (t as i128)
                    + (b as i128) * (b as i128) * (p as i128);
                assert_eq!(norm, cur.norm_m);
                let lam = ((a as i128 + b as i128).rem_euclid(r as i128)) as u64;
                let a_mod = (a as i128).rem_euclid(r as i128) as u64;
                let b_mod = (b as i128).rem_euclid(r as i128) as u64;
                let lhs = curve.add(
                    curve.scalar_mul(a_mod, Some(g_pt), &mut gops, &mut ops),
                    curve.scalar_mul(b_mod, Some(g_pt), &mut gops, &mut ops),
                    &mut gops,
                    &mut ops,
                );
                let rhs = curve.scalar_mul(lam, Some(g_pt), &mut gops, &mut ops);
                assert_eq!(lhs, rhs);
            }
        }

        // Verify blind Pollard rho recovers planted discrete log
        let q = curve.scalar_mul(1234, Some(g_pt), &mut gops, &mut ops).unwrap();
        let (d, _, _) = pollard_rho_negation(&curve, g_pt, r, q, 42);
        assert_eq!(d, 1234);
    }
}
