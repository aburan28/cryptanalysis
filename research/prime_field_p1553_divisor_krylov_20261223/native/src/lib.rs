#![forbid(unsafe_code)]

pub mod ec_fp;
pub mod part1_p1553;
pub mod part2_krylov;
pub mod part3_e2e;

#[cfg(test)]
mod tests {
    use crate::ec_fp::{
        berlekamp_massey_fp, cofactor_vec5_fp, det6_fp, deterministic_ordinary_curves, mod_add,
        mod_mul, mod_neg, poly_gcd_counted, poly_mul_counted, rr_l3o_vec, sealed_e2e_curves,
        OpCounters, Point, SplitMix64,
    };
    use crate::part1_p1553::{
        bisect_query2p1_elliptic, ceil_log2, endpoint_intersection_counts, eval_p1553_det_r,
        tt_ranks_5way_fp, tt_ranks_6way_campaign_det, DyadicPairIndex, PlantedCyclicNttOracle,
    };
    use crate::part2_krylov::{
        bosma_lenstra_lift_from_gcd, build_transition2_norm_poly, verify_semaev3_symmetry_sample,
        ImplicitTransitionModule, PlantedSharedModuleControl,
    };
    use crate::part3_e2e::{
        solve_cyclefree_pollard_rho, solve_krylov_two_trans_ic, solve_m5_asym_3_2_mitm,
        solve_p1553_det_bisect_ic,
    };

    #[test]
    fn test_cofactor_matches_det6_exact() {
        let p = 257u64;
        let curve = deterministic_ordinary_curves(p, 1, "T", 0x1234)[0].clone();
        let pts = curve.canonical_subgroup_points(12);
        let rows5 = [
            rr_l3o_vec(pts[0].0, pts[0].1, p),
            rr_l3o_vec(pts[1].0, pts[1].1, p),
            rr_l3o_vec(pts[2].0, pts[2].1, p),
            rr_l3o_vec(pts[3].0, pts[3].1, p),
            rr_l3o_vec(pts[4].0, pts[4].1, p),
        ];
        let w = cofactor_vec5_fp(&rows5, p);
        for &(x, y) in &pts[5..12] {
            let v6 = rr_l3o_vec(x, y, p);
            let mat = [rows5[0], rows5[1], rows5[2], rows5[3], rows5[4], v6];
            let d_full = det6_fp(&mat, p);
            let mut dot = 0u64;
            for c in 0..6 {
                dot = mod_add(dot, mod_mul(w[c], v6[c], p), p);
            }
            assert_eq!(d_full, dot);
        }
    }

    #[test]
    fn test_p1553_biconditionality_and_tt_ranks_b6() {
        let p = 257u64;
        let curve = deterministic_ordinary_curves(p, 1, "T", 0x55AA)[0].clone();
        let pts = curve.canonical_subgroup_points(42);
        let b = 6usize;
        let decks6_vecs: [Vec<[u64; 6]>; 6] = std::array::from_fn(|c| {
            pts[c * b..(c + 1) * b]
                .iter()
                .map(|&(x, y)| rr_l3o_vec(x, y, p))
                .collect()
        });
        assert_eq!(tt_ranks_6way_campaign_det(&decks6_vecs, p), [6, 15, 20, 15, 6]);

        // Plant a relation R in F_1 + ... + F_5 with -R outside F_1 \cup ... \cup F_5 (checked stratum!)
        let forbidden: std::collections::HashSet<(u64, u64)> =
            pts[0..5 * b].iter().copied().collect();
        let mut r_pt = Point::Infinity;
        for shift in 0..b {
            let mut acc = Point::Infinity;
            for c in 0..5 {
                let pt = pts[c * b + ((shift + c) % b)];
                acc = curve.add_raw(acc, Point::Affine { x: pt.0, y: pt.1 });
            }
            if let Point::Affine { x: rx, y: ry } = acc {
                if !forbidden.contains(&(rx, mod_neg(ry, p))) {
                    r_pt = acc;
                    break;
                }
            }
        }
        let Point::Affine { x: rx, y: ry } = r_pt else {
            panic!("expected affine R outside -F");
        };
        let neg_r = (rx, mod_neg(ry, p));
        let b5 = b * b * b * b * b;
        let mut dr = vec![0u64; b5];
        let mut mr = vec![0u64; b5];
        for i0 in 0..b {
            for i1 in 0..b {
                for i2 in 0..b {
                    for i3 in 0..b {
                        for i4 in 0..b {
                            let idx = (((i0 * b + i1) * b + i2) * b + i3) * b + i4;
                            let tup = [
                                pts[i0],
                                pts[b + i1],
                                pts[2 * b + i2],
                                pts[3 * b + i3],
                                pts[4 * b + i4],
                            ];
                            let d = eval_p1553_det_r(&tup, neg_r, p);
                            dr[idx] = d;
                            mr[idx] = if d == 0 { 1 } else { 0 };
                        }
                    }
                }
            }
        }
        assert_eq!(tt_ranks_5way_fp(&dr, b, p), [5, 10, 10, 5]);
        let decks5_pts: [Vec<(u64, u64)>; 5] =
            std::array::from_fn(|c| pts[c * b..(c + 1) * b].to_vec());
        let (rs, _) = endpoint_intersection_counts(&curve, &decks5_pts, r_pt);
        assert_eq!(tt_ranks_5way_fp(&mr, b, p), rs);
    }

    #[test]
    fn test_query2p1_and_ntt_bisection_exactness() {
        let curve = deterministic_ordinary_curves(65_521, 1, "B", 0x7777)[0].clone();
        let b = 8usize;
        let pts = curve.canonical_subgroup_points(5 * b);
        let decks5: [Vec<(u64, u64)>; 5] =
            std::array::from_fn(|c| pts[c * b..(c + 1) * b].to_vec());
        let idx12 = DyadicPairIndex::build(&curve, decks5[0].clone(), decks5[1].clone());
        let idx34 = DyadicPairIndex::build(&curve, decks5[2].clone(), decks5[3].clone());

        let mut sum_pt = Point::Infinity;
        for (c, deck) in decks5.iter().enumerate() {
            let pt = deck[(c * 3 + 1) % b];
            sum_pt = curve.add_raw(sum_pt, Point::Affine { x: pt.0, y: pt.1 });
        }
        let Point::Affine { x: rx, y: ry } = sum_pt else {
            panic!("expected affine sum");
        };
        let mut c_ops = OpCounters::default();
        let (w_idx, q_used) = bisect_query2p1_elliptic(
            &curve,
            (rx, ry),
            &idx12,
            &idx34,
            &decks5[4],
            b,
            &mut c_ops,
        )
        .unwrap();
        assert!(q_used <= 5 * ceil_log2(b));
        let mut check = Point::Infinity;
        for c in 0..5 {
            let pt = decks5[c][w_idx[c]];
            check = curve.add_raw(check, Point::Affine { x: pt.0, y: pt.1 });
        }
        assert_eq!(check, sum_pt);

        let ntt_decks = [
            vec![1, 5, 9, 14, 21, 33, 47, 60],
            vec![2, 8, 12, 19, 25, 38, 49, 63],
            vec![3, 7, 15, 22, 28, 41, 52, 70],
            vec![4, 11, 16, 23, 31, 44, 55, 72],
            vec![6, 10, 18, 27, 35, 46, 58, 79],
        ];
        let oracle = PlantedCyclicNttOracle::build(ntt_decks.clone());
        let tgt = ntt_decks[0][2] + ntt_decks[1][5] + ntt_decks[2][1] + ntt_decks[3][7] + ntt_decks[4][4];
        let (nw, nq) = oracle.bisect_witness(tgt, b, &mut c_ops).unwrap();
        assert!(nq <= 15);
        let rec = (0..5).map(|c| ntt_decks[c][nw[c]]).sum::<usize>() % 512;
        assert_eq!(rec, tgt % 512);
    }

    #[test]
    fn test_berlekamp_massey_and_krylov_lift() {
        let p = 65_521u64;
        assert!(verify_semaev3_symmetry_sample(1, 35, 3, 11, 29, p));
        let mut c = OpCounters::default();
        // Sequence s_t = 2^t + 5^t mod 65521 -> minimal polynomial (z - 2)(z - 5) = z^2 - 7z + 10
        let mut seq = Vec::new();
        let mut a = 1u64;
        let mut b = 1u64;
        for _ in 0..8 {
            seq.push(mod_add(a, b, p));
            a = mod_mul(a, 2, p);
            b = mod_mul(b, 5, p);
        }
        let mu = berlekamp_massey_fp(&seq, p, &mut c);
        let expected = poly_mul_counted(&[p - 2, 1], &[p - 5, 1], p, &mut c);
        assert_eq!(mu, expected);

        let mut rng = SplitMix64::new(0x9988);
        let planted = PlantedSharedModuleControl::generate(p, 10, &mut rng);
        let (dk, lc) = planted.measure_krylov_dim_and_lift(&mut rng, &mut c);
        assert_eq!(dk, 10);
        assert_eq!(lc, 1);

        let curve = deterministic_ordinary_curves(p, 1, "K", 0x4242)[0].clone();
        let fb = curve.canonical_subgroup_points(8);
        let m1 = ImplicitTransitionModule::build_from_fb(&curve, &fb, &mut c);
        let mu1 = m1.extract_minpoly_wiedemann(0x1111, &mut c);
        let w_aff = curve.add_raw(
            curve.add_raw(
                Point::Affine { x: fb[0].0, y: fb[0].1 },
                Point::Affine { x: fb[3].0, y: fb[3].1 },
            ),
            Point::Affine { x: fb[5].0, y: fb[5].1 },
        );
        if let Point::Affine { x: wx, y: wy } = w_aff {
            let n2 = build_transition2_norm_poly(&curve, &fb, (wx, wy), &mut c);
            let g = poly_gcd_counted(&mu1, &n2, p, &mut c);
            let lifts = bosma_lenstra_lift_from_gcd(&curve, &fb, &m1, &g, (wx, wy), &mut c);
            assert!(lifts.contains(&(0, 1, 3, 1, 5, 1)));
        }
    }

    #[test]
    fn test_all_four_e2e_solvers_16b_verified() {
        let (_, curve16) = &sealed_e2e_curves()[0];
        let k_star = 12_345u64;
        let q = curve16.scalar_mul_raw(k_star, curve16.g);

        let r1 = solve_p1553_det_bisect_ic(curve16, q, 0x101);
        assert_eq!(r1.recovered_k, Some(k_star));

        let r2 = solve_krylov_two_trans_ic(curve16, q, 0x202);
        assert_eq!(r2.recovered_k, Some(k_star));

        let r3 = solve_m5_asym_3_2_mitm(curve16, q, 0x303);
        assert_eq!(r3.recovered_k, Some(k_star));

        let r4 = solve_cyclefree_pollard_rho(curve16, q, 0x404);
        assert_eq!(r4.recovered_k, Some(k_star));
    }
}
