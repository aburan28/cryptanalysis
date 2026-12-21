#![forbid(unsafe_code)]

pub mod decoders;
pub mod ec;
pub mod experiment;
pub mod fp;
pub mod semaev;

#[cfg(test)]
mod tests {
    use crate::decoders::{
        EsymQuotientPrecomp, PairTableMitm, SubproductPrecomp, decode_direct_semaev,
        solve_ground_truth,
    };
    use crate::ec::{
        Point, SplitMix64, select_factor_base, select_prime_order_curves, select_targets,
    };
    use crate::experiment::ROOT_SEED;
    use crate::fp::{CounterField, fp_add, fp_mul};
    use crate::semaev::{
        EsymBasis35, UniversalEsymS4, build_m3_uncharged, build_t4_sylvester_leibniz,
        build_t4_uncharged, eval_s3_uncharged, eval_s4_bezout_counted, eval_t4_uncharged,
        is_t4_fully_symmetric, m3_det, m3_rank, primitive_psi4, t4_mode1_rank,
    };

    #[test]
    fn karatsuba_and_fast_multipoint_match_horner() {
        for &p in &[1009u64, 4099, 16381] {
            let mut rng = SplitMix64::new(12345 ^ p);
            for len_a in [1usize, 3, 7, 12, 19, 32, 49] {
                for len_b in [1usize, 4, 8, 15, 25, 48] {
                    let a: Vec<u64> = (0..len_a).map(|_| rng.next_range(p)).collect();
                    let b: Vec<u64> = (0..len_b).map(|_| rng.next_range(p)).collect();
                    let mut cf1 = CounterField::new(p);
                    let mut cf2 = CounterField::new(p);
                    let sb = cf1.poly_mul_schoolbook(&a, &b);
                    let ka = cf2.poly_mul(&a, &b);
                    assert_eq!(sb, ka, "Karatsuba mismatch at p={} ({}, {})", p, len_a, len_b);
                }
            }
            // Fast multipoint evaluation vs Horner across non-power-of-two batch sizes:
            for deg in [4usize, 8, 12, 23, 32, 48] {
                let mut poly: Vec<u64> = (0..deg).map(|_| rng.next_range(p)).collect();
                poly.push(1); // monic of degree `deg`
                for npts in [1usize, 2, 5, 7, 8, 11, 16, 23, 31, 47, 48] {
                    let pts: Vec<u64> = (0..npts).map(|_| rng.next_range(p)).collect();
                    let mut cf_mp = CounterField::new(p);
                    let got = cf_mp.fast_multipoint_eval(&poly, &pts);
                    assert_eq!(
                        cf_mp.ops.field_inversions, 0,
                        "transposed multipoint eval must use zero inversions"
                    );
                    let mut cf_h = CounterField::new(p);
                    let want: Vec<u64> = pts.iter().map(|&z| cf_h.poly_eval(&poly, z)).collect();
                    assert_eq!(got, want, "multipoint mismatch deg={} npts={}", deg, npts);
                }
            }
        }
    }

    #[test]
    fn s3_m3_and_s4_sylvester_identities_hold_on_curve_triples() {
        for &p in &[1009u64, 4099] {
            let curves = select_prime_order_curves(p, ROOT_SEED, 1);
            let curve = &curves[0];
            let (pts, _) = curve.classify_all_abscissae();
            let basis = EsymBasis35::build(p);
            let univ = UniversalEsymS4::build(curve.a, curve.b, p, &basis);

            // Check M_3 determinant identity across all F_p and rank == 3 on all rational points:
            for x in 0..p {
                let m3 = build_m3_uncharged(curve.a, curve.b, x, p);
                assert_eq!(m3_det(&m3, p), primitive_psi4(curve.a, curve.b, x, p));
            }
            for &(xr, _) in &pts {
                let m3 = build_m3_uncharged(curve.a, curve.b, xr, p);
                assert_eq!(m3_rank(&m3, p), 3);
            }

            // Check Leibniz vs Bezout 4x4 Sylvester determinant, S_3 symmetry, T_4 rank == 5,
            // and 100% vanishing on P_1 + P_2 + P_3 = R:
            let mut rng = SplitMix64::new(9999 ^ p);
            for trial in 0..60 {
                let i1 = rng.next_range(pts.len() as u64) as usize;
                let i2 = rng.next_range(pts.len() as u64) as usize;
                let i3 = rng.next_range(pts.len() as u64) as usize;
                if i1 == i2 || i1 == i3 || i2 == i3 {
                    continue;
                }
                let p1 = Point::Affine(pts[i1].0, pts[i1].1);
                let p2 = Point::Affine(pts[i2].0, pts[i2].1);
                let p3 = Point::Affine(pts[i3].0, pts[i3].1);
                let Point::Affine(x12, _y12) = curve.add_uncharged(p1, p2) else {
                    continue;
                };
                assert_eq!(eval_s3_uncharged(curve.a, curve.b, pts[i1].0, pts[i2].0, x12, p), 0);

                let Point::Affine(xr, _yr) = curve.add_uncharged(curve.add_uncharged(p1, p2), p3)
                else {
                    continue;
                };
                let t4 = build_t4_uncharged(curve.a, curve.b, xr, p);
                if trial < 4 {
                    assert_eq!(t4, build_t4_sylvester_leibniz(curve.a, curve.b, xr, p));
                }
                assert!(is_t4_fully_symmetric(&t4));
                assert_eq!(t4_mode1_rank(&t4, p), 5);
                assert_eq!(eval_t4_uncharged(&t4, pts[i1].0, pts[i2].0, pts[i3].0, p), 0);

                let mut cf = CounterField::new(p);
                assert_eq!(
                    eval_s4_bezout_counted(
                        &mut cf,
                        curve.a,
                        curve.b,
                        pts[i1].0,
                        pts[i2].0,
                        pts[i3].0,
                        xr
                    ),
                    0
                );

                // Check UniversalEsymS4 specialization agrees with T_4(x_1, x_2, x_3):
                let esym_c = univ.eval_at_xr_counted(&mut cf, xr);
                let s = fp_add(pts[i1].0, pts[i2].0, p);
                let p12 = fp_mul(pts[i1].0, pts[i2].0, p);
                let g = univ.specialize_pair_counted(&mut cf, &esym_c, s, p12);
                assert_eq!(cf.poly_eval(&g, pts[i3].0), 0);
            }
        }
    }

    #[test]
    fn all_four_decoders_match_exhaustive_ground_truth_across_arities() {
        let p = 1009u64;
        let curves = select_prime_order_curves(p, ROOT_SEED, 1);
        let curve = &curves[0];
        let basis = EsymBasis35::build(p);
        let base = select_factor_base(curve, 12, ROOT_SEED ^ 777);
        let targets = select_targets(curve, 6, ROOT_SEED ^ 888);

        let sub_pre = SubproductPrecomp::build(curve, &base);
        let esym_pre = EsymQuotientPrecomp::build(curve, &base, &basis);
        let mitm_pre = PairTableMitm::build(curve, &base);

        for t in targets {
            let gt2 = solve_ground_truth(curve, &base, t, 2);
            assert_eq!(decode_direct_semaev(curve, &base, t, 2).relations, gt2);
            assert_eq!(sub_pre.decode(curve, &base, t, 2).relations, gt2);

            let gt3 = solve_ground_truth(curve, &base, t, 3);
            assert_eq!(decode_direct_semaev(curve, &base, t, 3).relations, gt3);
            assert_eq!(sub_pre.decode(curve, &base, t, 3).relations, gt3);
            assert_eq!(esym_pre.decode(curve, &base, t, 3).relations, gt3);
            assert_eq!(mitm_pre.decode(curve, &base, t, 3).relations, gt3);

            let gt4 = solve_ground_truth(curve, &base, t, 4);
            assert_eq!(decode_direct_semaev(curve, &base, t, 4).relations, gt4);
            assert_eq!(sub_pre.decode(curve, &base, t, 4).relations, gt4);
            assert_eq!(esym_pre.decode(curve, &base, t, 4).relations, gt4);
            assert_eq!(mitm_pre.decode(curve, &base, t, 4).relations, gt4);
        }
    }

    #[test]
    fn m4_handles_target_in_factor_base_at_p1009_b32() {
        let p = 1009u64;
        let curves = select_prime_order_curves(p, ROOT_SEED, 1);
        let basis = EsymBasis35::build(p);
        let cell = crate::experiment::run_part_b_cell(&curves[0], 0, 32, &basis);
        assert_eq!(cell.bijection_mismatches, 0);
    }
}
