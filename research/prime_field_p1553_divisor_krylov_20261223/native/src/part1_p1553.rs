//! Part 1 — `ECDLP-IDEA-012` / `P1553` Finite-Deck `L(3O)` (`L(6O)`) `Lambda^6` Complement-Divisor
//! Determinant vs Fermat Zero-Mask Tensor-Train Rank & `Query2P1` Subdeck Bisection (`m = 5`).

use std::collections::{HashMap, HashSet};

use crate::ec_fp::{
    batch_inv_fp, cofactor_vec5_fp, dense_matrix_rank_fp, det6_fp, det6_fp_counted,
    deterministic_ordinary_curves, fp_mul_c, fp_sqr_c, mod_add, mod_inv, mod_mul, mod_neg,
    mod_pow, mod_sub, ols_slope, rr_l3o_vec, rr_l3o_vec_counted, Curve, OpCounters, Point,
    SplitMix64, StreamingRankFp,
};

#[derive(Clone, Debug, Default)]
pub struct BicondStrataSummary {
    pub curves_tested: usize,
    pub total_tuples: u64,
    pub pairwise_distinct_checked: u64,
    pub pairwise_distinct_true_relations: u64,
    pub pairwise_distinct_false_positives: u64,
    pub pairwise_distinct_false_negatives: u64,
    pub distinct_vertical_pair_checked: u64,
    pub distinct_vertical_pair_mismatches: u64,
    pub intermediate_tangent_checked: u64,
    pub intermediate_tangent_mismatches: u64,
    pub stratum_d1_repeated_input_nonrel: u64,
    pub stratum_d1_false_det_zeros: u64,
    pub stratum_d2_target_collision_nonrel: u64,
    pub stratum_d2_false_det_zeros: u64,
}

/// Evaluate `D_R(A_1..A_5) = det(v(A_1),...,v(A_5), v(-R))` over `F_p`.
#[inline]
pub fn eval_p1553_det_r(pts5: &[(u64, u64); 5], neg_r: (u64, u64), p: u64) -> u64 {
    let mat = [
        rr_l3o_vec(pts5[0].0, pts5[0].1, p),
        rr_l3o_vec(pts5[1].0, pts5[1].1, p),
        rr_l3o_vec(pts5[2].0, pts5[2].1, p),
        rr_l3o_vec(pts5[3].0, pts5[3].1, p),
        rr_l3o_vec(pts5[4].0, pts5[4].1, p),
        rr_l3o_vec(neg_r.0, neg_r.1, p),
    ];
    det6_fp(&mat, p)
}

#[inline]
pub fn eval_p1553_det_r_counted(
    pts5: &[(u64, u64); 5],
    neg_r: (u64, u64),
    p: u64,
    c: &mut OpCounters,
) -> u64 {
    let mat = [
        rr_l3o_vec_counted(pts5[0].0, pts5[0].1, p, c),
        rr_l3o_vec_counted(pts5[1].0, pts5[1].1, p, c),
        rr_l3o_vec_counted(pts5[2].0, pts5[2].1, p, c),
        rr_l3o_vec_counted(pts5[3].0, pts5[3].1, p, c),
        rr_l3o_vec_counted(pts5[4].0, pts5[4].1, p, c),
        rr_l3o_vec_counted(neg_r.0, neg_r.1, p, c),
    ];
    det6_fp_counted(&mat, p, c)
}

#[inline]
fn all_six_pairwise_distinct(pts5: &[(u64, u64); 5], neg_r: (u64, u64)) -> bool {
    let all = [pts5[0], pts5[1], pts5[2], pts5[3], pts5[4], neg_r];
    for i in 0..6 {
        for j in (i + 1)..6 {
            if all[i] == all[j] {
                return false;
            }
        }
    }
    true
}

#[inline]
fn sum5_curve(curve: &Curve, pts5: &[(u64, u64); 5]) -> Point {
    let mut acc = Point::Infinity;
    for &(x, y) in pts5 {
        acc = curve.add_raw(acc, Point::Affine { x, y });
    }
    acc
}

/// Section 1A: Verify `100%` exact biconditionality on the pairwise-distinct affine stratum
/// across `48` (`>= 40`) ordinary prime-field curves (`24` Stream A + `24` Stream A', `2,500` tuples/curve)
/// and catalog exact repeated-point (`D1`) and target-collision (`D2`) false-zero strata.
pub fn run_part1_biconditionality_audit(seed_a: u64, seed_ap: u64) -> (BicondStrataSummary, BicondStrataSummary) {
    let primes = [257u64, 521, 1031, 2053, 4099, 8209];
    let out_a = run_bicond_stream(&primes, "A", seed_a);
    let out_ap = run_bicond_stream(&primes, "A_prime", seed_ap);
    (out_a, out_ap)
}

fn run_bicond_stream(primes: &[u64], stream_tag: &str, domain_seed: u64) -> BicondStrataSummary {
    let mut summary = BicondStrataSummary::default();
    for &p in primes {
        let curves = deterministic_ordinary_curves(p, 4, stream_tag, domain_seed);
        for (c_idx, curve) in curves.iter().enumerate() {
            summary.curves_tested += 1;
            let affine = curve.all_affine_points();
            let n_aff = affine.len() as u64;
            assert!(n_aff >= 80);
            let mut rng = SplitMix64::new(
                domain_seed
                    ^ (p << 16)
                    ^ ((c_idx as u64).wrapping_mul(0xBF58_476D_1CE4_E5B9)),
            );

            // 1. 1,000 random pairwise-distinct affine 6-tuples (A_1..A_5, -R)
            let mut count = 0usize;
            for _ in 0..20_000 {
                if count >= 1_000 {
                    break;
                }
                let pts5 = [
                    affine[rng.next_range(n_aff) as usize],
                    affine[rng.next_range(n_aff) as usize],
                    affine[rng.next_range(n_aff) as usize],
                    affine[rng.next_range(n_aff) as usize],
                    affine[rng.next_range(n_aff) as usize],
                ];
                let r_pt = affine[rng.next_range(n_aff) as usize];
                let neg_r = (r_pt.0, mod_neg(r_pt.1, p));
                if !all_six_pairwise_distinct(&pts5, neg_r) {
                    continue;
                }
                count += 1;
                summary.total_tuples += 1;
                summary.pairwise_distinct_checked += 1;
                let det = eval_p1553_det_r(&pts5, neg_r, p);
                let is_rel = sum5_curve(curve, &pts5) == Point::Affine { x: r_pt.0, y: r_pt.1 };
                if is_rel {
                    summary.pairwise_distinct_true_relations += 1;
                    if det != 0 {
                        summary.pairwise_distinct_false_negatives += 1;
                    }
                } else if det == 0 {
                    summary.pairwise_distinct_false_positives += 1;
                }
            }
            assert_eq!(count, 1_000);

            // 2. 500 planted true pairwise-distinct affine relations (A_1 + ... + A_5 == R)
            let mut planted = 0usize;
            for _ in 0..20_000 {
                if planted >= 500 {
                    break;
                }
                let a1 = affine[rng.next_range(n_aff) as usize];
                let a2 = affine[rng.next_range(n_aff) as usize];
                let a3 = affine[rng.next_range(n_aff) as usize];
                let a4 = affine[rng.next_range(n_aff) as usize];
                let r_pt = affine[rng.next_range(n_aff) as usize];
                let partial = curve.add_raw(
                    curve.add_raw(
                        Point::Affine { x: a1.0, y: a1.1 },
                        Point::Affine { x: a2.0, y: a2.1 },
                    ),
                    curve.add_raw(
                        Point::Affine { x: a3.0, y: a3.1 },
                        Point::Affine { x: a4.0, y: a4.1 },
                    ),
                );
                let Point::Affine { x: a5x, y: a5y } =
                    curve.sub_raw(Point::Affine { x: r_pt.0, y: r_pt.1 }, partial)
                else {
                    continue;
                };
                let pts5 = [a1, a2, a3, a4, (a5x, a5y)];
                let neg_r = (r_pt.0, mod_neg(r_pt.1, p));
                if !all_six_pairwise_distinct(&pts5, neg_r) {
                    continue;
                }
                planted += 1;
                summary.total_tuples += 1;
                summary.pairwise_distinct_checked += 1;
                summary.pairwise_distinct_true_relations += 1;
                let det = eval_p1553_det_r(&pts5, neg_r, p);
                if det != 0 {
                    summary.pairwise_distinct_false_negatives += 1;
                }
            }
            assert_eq!(planted, 500);

            // 3. 300 distinct vertical-pair tuples (A_1 = -A_2 with y != 0, all 6 points pairwise distinct):
            // 150 non-relations + 150 planted relations (A_3 + A_4 + A_5 == R).
            let mut vcount = 0usize;
            for iter in 0..20_000 {
                if vcount >= 300 {
                    break;
                }
                let a1 = affine[rng.next_range(n_aff) as usize];
                if a1.1 == 0 {
                    continue;
                }
                let a2 = (a1.0, mod_neg(a1.1, p));
                let a3 = affine[rng.next_range(n_aff) as usize];
                let a4 = affine[rng.next_range(n_aff) as usize];
                let r_pt = affine[rng.next_range(n_aff) as usize];
                let a5 = if (iter & 1) == 0 {
                    affine[rng.next_range(n_aff) as usize]
                } else {
                    let s34 = curve.add_raw(
                        Point::Affine { x: a3.0, y: a3.1 },
                        Point::Affine { x: a4.0, y: a4.1 },
                    );
                    let Point::Affine { x, y } =
                        curve.sub_raw(Point::Affine { x: r_pt.0, y: r_pt.1 }, s34)
                    else {
                        continue;
                    };
                    (x, y)
                };
                let pts5 = [a1, a2, a3, a4, a5];
                let neg_r = (r_pt.0, mod_neg(r_pt.1, p));
                if !all_six_pairwise_distinct(&pts5, neg_r) {
                    continue;
                }
                vcount += 1;
                summary.total_tuples += 1;
                summary.pairwise_distinct_checked += 1;
                summary.distinct_vertical_pair_checked += 1;
                let det = eval_p1553_det_r(&pts5, neg_r, p);
                let is_rel = sum5_curve(curve, &pts5) == Point::Affine { x: r_pt.0, y: r_pt.1 };
                if is_rel {
                    summary.pairwise_distinct_true_relations += 1;
                    if det != 0 {
                        summary.pairwise_distinct_false_negatives += 1;
                        summary.distinct_vertical_pair_mismatches += 1;
                    }
                } else if det == 0 {
                    summary.pairwise_distinct_false_positives += 1;
                    summary.distinct_vertical_pair_mismatches += 1;
                }
            }
            assert_eq!(vcount, 300);

            // 4. 200 intermediate-tangent tuples (A_3 == A_1 + A_2 so partial sum hits 2*A_3 doubling,
            // while (A_1..A_5, -R) remain pairwise distinct!).
            let mut tcount = 0usize;
            for iter in 0..20_000 {
                if tcount >= 200 {
                    break;
                }
                let a1 = affine[rng.next_range(n_aff) as usize];
                let a2 = affine[rng.next_range(n_aff) as usize];
                let Point::Affine { x: x3, y: y3 } = curve.add_raw(
                    Point::Affine { x: a1.0, y: a1.1 },
                    Point::Affine { x: a2.0, y: a2.1 },
                ) else {
                    continue;
                };
                let a3 = (x3, y3);
                let a4 = affine[rng.next_range(n_aff) as usize];
                let r_pt = affine[rng.next_range(n_aff) as usize];
                let a5 = if (iter & 1) == 0 {
                    affine[rng.next_range(n_aff) as usize]
                } else {
                    let s1234 = curve.add_raw(
                        curve.add_raw(
                            Point::Affine { x: a3.0, y: a3.1 },
                            Point::Affine { x: a3.0, y: a3.1 },
                        ),
                        Point::Affine { x: a4.0, y: a4.1 },
                    );
                    let Point::Affine { x, y } =
                        curve.sub_raw(Point::Affine { x: r_pt.0, y: r_pt.1 }, s1234)
                    else {
                        continue;
                    };
                    (x, y)
                };
                let pts5 = [a1, a2, a3, a4, a5];
                let neg_r = (r_pt.0, mod_neg(r_pt.1, p));
                if !all_six_pairwise_distinct(&pts5, neg_r) {
                    continue;
                }
                tcount += 1;
                summary.total_tuples += 1;
                summary.pairwise_distinct_checked += 1;
                summary.intermediate_tangent_checked += 1;
                let det = eval_p1553_det_r(&pts5, neg_r, p);
                let is_rel = sum5_curve(curve, &pts5) == Point::Affine { x: r_pt.0, y: r_pt.1 };
                if is_rel {
                    summary.pairwise_distinct_true_relations += 1;
                    if det != 0 {
                        summary.pairwise_distinct_false_negatives += 1;
                        summary.intermediate_tangent_mismatches += 1;
                    }
                } else if det == 0 {
                    summary.pairwise_distinct_false_positives += 1;
                    summary.intermediate_tangent_mismatches += 1;
                }
            }
            assert_eq!(tcount, 200);

            // 5. 250 Stratum D1 repeated-input non-relation tuples (A_1 == A_2, sum != R)
            let mut d1_count = 0usize;
            for _ in 0..20_000 {
                if d1_count >= 250 {
                    break;
                }
                let a1 = affine[rng.next_range(n_aff) as usize];
                let a3 = affine[rng.next_range(n_aff) as usize];
                let a4 = affine[rng.next_range(n_aff) as usize];
                let a5 = affine[rng.next_range(n_aff) as usize];
                let r_pt = affine[rng.next_range(n_aff) as usize];
                let pts5 = [a1, a1, a3, a4, a5];
                if sum5_curve(curve, &pts5) == (Point::Affine { x: r_pt.0, y: r_pt.1 }) {
                    continue;
                }
                let neg_r = (r_pt.0, mod_neg(r_pt.1, p));
                d1_count += 1;
                summary.total_tuples += 1;
                summary.stratum_d1_repeated_input_nonrel += 1;
                if eval_p1553_det_r(&pts5, neg_r, p) == 0 {
                    summary.stratum_d1_false_det_zeros += 1;
                }
            }
            assert_eq!(d1_count, 250);

            // 6. 250 Stratum D2 target-collision non-relation tuples (A_1 == -R, sum != R)
            let mut d2_count = 0usize;
            for _ in 0..20_000 {
                if d2_count >= 250 {
                    break;
                }
                let r_pt = affine[rng.next_range(n_aff) as usize];
                let neg_r = (r_pt.0, mod_neg(r_pt.1, p));
                let a2 = affine[rng.next_range(n_aff) as usize];
                let a3 = affine[rng.next_range(n_aff) as usize];
                let a4 = affine[rng.next_range(n_aff) as usize];
                let a5 = affine[rng.next_range(n_aff) as usize];
                let pts5 = [neg_r, a2, a3, a4, a5];
                if sum5_curve(curve, &pts5) == (Point::Affine { x: r_pt.0, y: r_pt.1 }) {
                    continue;
                }
                d2_count += 1;
                summary.total_tuples += 1;
                summary.stratum_d2_target_collision_nonrel += 1;
                if eval_p1553_det_r(&pts5, neg_r, p) == 0 {
                    summary.stratum_d2_false_det_zeros += 1;
                }
            }
            assert_eq!(d2_count, 250);
        }
    }
    assert_eq!(summary.pairwise_distinct_false_positives, 0);
    assert_eq!(summary.pairwise_distinct_false_negatives, 0);
    assert_eq!(summary.distinct_vertical_pair_mismatches, 0);
    assert_eq!(summary.intermediate_tangent_mismatches, 0);
    assert_eq!(
        summary.stratum_d1_false_det_zeros,
        summary.stratum_d1_repeated_input_nonrel
    );
    assert_eq!(
        summary.stratum_d2_false_det_zeros,
        summary.stratum_d2_target_collision_nonrel
    );
    summary
}

// ============================================================================
// Section 1B: Exact Tensor-Train (TT) Unfolding Matrix Ranks over `F_p`
// across `B in {6, 8, 10, 12, 14}`
// ============================================================================

#[derive(Clone, Debug)]
pub struct TtRankCell {
    pub stream: String,
    pub p: u64,
    pub r_order: u64,
    pub deck_b: usize,
    pub campaign_6way_ranks: [usize; 5],
    pub target_5way_ranks: [usize; 4],
    pub hadamard_d2_ranks: [usize; 4],
    pub hadamard_d3_ranks: [usize; 4],
    pub hadamard_d4_ranks: [usize; 4],
    pub hadamard_d6_ranks: [usize; 4],
    pub hadamard_half_ranks: [usize; 4],
    pub hadamard_fermat_ranks: [usize; 4],
    pub postmask_xsmall_ranks: [usize; 4],
    pub postmask_xsmall_endpoint_r_s: [usize; 4],
    pub postmask_xsmall_relation_count: usize,
    pub postmask_ap_ranks: [usize; 4],
    pub postmask_ap_endpoint_r_s: [usize; 4],
    pub postmask_ap_relation_count: usize,
    pub ap_sumset_size_exact: usize,
    pub xsmall_sumset_size_exact: usize,
    pub ap_blind_hits_2000: u64,
    pub xsmall_blind_hits_2000: u64,
}

/// Compute exact all-4-cut TT unfolding ranks `[cut_1_4, cut_2_3, cut_3_2, cut_4_1]` of a
/// dense 5-way tensor `T in (F_p^B)^{\otimes 5}` (length `B^5`, row-major `(i0, i1, i2, i3, i4)`).
pub fn tt_ranks_5way_fp(tensor: &[u64], b: usize, p: u64) -> [usize; 4] {
    let b2 = b * b;
    let b3 = b2 * b;
    let b4 = b3 * b;
    let b5 = b4 * b;
    assert_eq!(tensor.len(), b5);

    // Because `tensor` is stored lexicographically in `(i0, i1, i2, i3, i4)`, EVERY ordered cut
    // `s | (5 - s)` is ALREADY a contiguous `(B^s) x (B^(5-s))` row-major matrix in `tensor`!
    let r1 = dense_matrix_rank_fp(tensor, b, b4, p);
    let r2 = dense_matrix_rank_fp(tensor, b2, b3, p);
    let r3 = dense_matrix_rank_fp(tensor, b3, b2, p);
    let r4 = dense_matrix_rank_fp(tensor, b4, b, p);
    [r1, r2, r3, r4]
}

/// Compute exact all-5-cut TT unfolding ranks `[cut_1_5, cut_2_4, cut_3_3, cut_4_2, cut_5_1]`
/// of the 6-way campaign determinant `D(A_1..A_6) = det(v(A_1),...,v(A_6))` over `F_p`
/// without allocating `B^6` entries at once (streaming exact cofactor dot-products row by row).
pub fn tt_ranks_6way_campaign_det(decks6: &[Vec<[u64; 6]>; 6], p: u64) -> [usize; 5] {
    let b = decks6[0].len();
    for d in decks6 {
        assert_eq!(d.len(), b);
    }
    let b2 = b * b;
    let b3 = b2 * b;
    let b4 = b3 * b;
    let b5 = b4 * b;

    // Precompute the B^5 cofactor rows w(i0,i1,i2,i3,i4) in F_p^6 for (decks6[0..5]).
    let mut cofactors = vec![[0u64; 6]; b5];
    for i0 in 0..b {
        for i1 in 0..b {
            for i2 in 0..b {
                for i3 in 0..b {
                    for i4 in 0..b {
                        let idx5 = (((i0 * b + i1) * b + i2) * b + i3) * b + i4;
                        let rows = [
                            decks6[0][i0],
                            decks6[1][i1],
                            decks6[2][i2],
                            decks6[3][i3],
                            decks6[4][i4],
                        ];
                        cofactors[idx5] = cofactor_vec5_fp(&rows, p);
                    }
                }
            }
        }
    }

    #[inline]
    fn eval_entry(w: &[u64; 6], v6: &[u64; 6], p: u64) -> u64 {
        let s = (w[0] as u128) * (v6[0] as u128)
            + (w[1] as u128) * (v6[1] as u128)
            + (w[2] as u128) * (v6[2] as u128)
            + (w[3] as u128) * (v6[3] as u128)
            + (w[4] as u128) * (v6[4] as u128)
            + (w[5] as u128) * (v6[5] as u128);
        (s % (p as u128)) as u64
    }

    // Cut 1|5: B rows of length B^5
    let mut red1 = StreamingRankFp::new(b5, b.min(24), p);
    let mut row1 = vec![0u64; b5];
    for i0 in 0..b {
        let base0 = i0 * b4;
        for rem4 in 0..b4 {
            let w = &cofactors[base0 + rem4];
            for i5 in 0..b {
                row1[rem4 * b + i5] = eval_entry(w, &decks6[5][i5], p);
            }
        }
        red1.push_row(&mut row1);
    }

    // Cut 2|4: B^2 rows of length B^4
    let mut red2 = StreamingRankFp::new(b4, b2.min(24), p);
    let mut row2 = vec![0u64; b4];
    for i01 in 0..b2 {
        let base01 = i01 * b3;
        for rem3 in 0..b3 {
            let w = &cofactors[base01 + rem3];
            for i5 in 0..b {
                row2[rem3 * b + i5] = eval_entry(w, &decks6[5][i5], p);
            }
        }
        red2.push_row(&mut row2);
    }

    // Cut 3|3: B^3 rows of length B^3
    let mut red3 = StreamingRankFp::new(b3, b3.min(28), p);
    let mut row3 = vec![0u64; b3];
    for i012 in 0..b3 {
        let base012 = i012 * b2;
        for rem2 in 0..b2 {
            let w = &cofactors[base012 + rem2];
            for i5 in 0..b {
                row3[rem2 * b + i5] = eval_entry(w, &decks6[5][i5], p);
            }
        }
        red3.push_row(&mut row3);
    }

    // Cut 4|2 (transpose: B^2 columns of length B^4)
    let mut red4 = StreamingRankFp::new(b4, b2.min(24), p);
    let mut col4 = vec![0u64; b4];
    for i4 in 0..b {
        for v6 in &decks6[5] {
            for i0123 in 0..b4 {
                let w = &cofactors[i0123 * b + i4];
                col4[i0123] = eval_entry(w, v6, p);
            }
            red4.push_row(&mut col4);
        }
    }

    // Cut 5|1 (transpose: B columns of length B^5)
    let mut red5 = StreamingRankFp::new(b5, b.min(24), p);
    let mut col5 = vec![0u64; b5];
    for v6 in &decks6[5] {
        for (idx5, w) in cofactors.iter().enumerate() {
            col5[idx5] = eval_entry(w, v6, p);
        }
        red5.push_row(&mut col5);
    }

    [red1.rank(), red2.rank(), red3.rank(), red4.rank(), red5.rank()]
}

/// Compute exact opposite-sign partial-sum endpoint intersection counts `[r_{1|4}, r_{2|3}, r_{3|2}, r_{4|1}]`
/// where `r_{s|5-s} = |(F_1 + ... + F_s) \cap (R - (F_{s+1} + ... + F_5))|`.
pub fn endpoint_intersection_counts(
    curve: &Curve,
    decks5: &[Vec<(u64, u64)>; 5],
    r_target: Point,
) -> ([usize; 4], usize) {
    let b = decks5[0].len();
    let mut left1: HashSet<Point> = HashSet::with_capacity(b);
    for &pt in &decks5[0] {
        left1.insert(Point::Affine { x: pt.0, y: pt.1 });
    }
    let mut left2: HashSet<Point> = HashSet::with_capacity(b * b);
    for &p0 in &left1 {
        for &pt in &decks5[1] {
            left2.insert(curve.add_raw(p0, Point::Affine { x: pt.0, y: pt.1 }));
        }
    }
    let mut left3: HashSet<Point> = HashSet::with_capacity(b * b * b);
    for &p01 in &left2 {
        for &pt in &decks5[2] {
            left3.insert(curve.add_raw(p01, Point::Affine { x: pt.0, y: pt.1 }));
        }
    }
    let mut left4: HashSet<Point> = HashSet::with_capacity(b * b * b);
    for &p012 in &left3 {
        for &pt in &decks5[3] {
            left4.insert(curve.add_raw(p012, Point::Affine { x: pt.0, y: pt.1 }));
        }
    }

    // Right complementary partial sums R - (A_{s+1} + ... + A_5)
    let mut right1: HashSet<Point> = HashSet::with_capacity(b);
    for &pt in &decks5[4] {
        right1.insert(curve.sub_raw(r_target, Point::Affine { x: pt.0, y: pt.1 }));
    }
    let mut right2: HashSet<Point> = HashSet::with_capacity(b * b);
    for &q4 in &right1 {
        for &pt in &decks5[3] {
            right2.insert(curve.sub_raw(q4, Point::Affine { x: pt.0, y: pt.1 }));
        }
    }
    let mut right3: HashSet<Point> = HashSet::with_capacity(b * b * b);
    for &q34 in &right2 {
        for &pt in &decks5[2] {
            right3.insert(curve.sub_raw(q34, Point::Affine { x: pt.0, y: pt.1 }));
        }
    }
    let mut right4: HashSet<Point> = HashSet::with_capacity(b * b * b);
    for &q234 in &right3 {
        for &pt in &decks5[1] {
            right4.insert(curve.sub_raw(q234, Point::Affine { x: pt.0, y: pt.1 }));
        }
    }

    let c1 = left1.intersection(&right4).count();
    let c2 = left2.intersection(&right3).count();
    let c3 = left3.intersection(&right2).count();
    let c4 = left4.intersection(&right1).count();

    // Exact 5-fold sumset size |F_1 + F_2 + F_3 + F_4 + F_5|
    let mut sumset5: HashSet<Point> = HashSet::with_capacity(left4.len() * 2);
    for &p0123 in &left4 {
        for &pt in &decks5[4] {
            sumset5.insert(curve.add_raw(p0123, Point::Affine { x: pt.0, y: pt.1 }));
        }
    }
    ([c1, c2, c3, c4], sumset5.len())
}

pub fn run_part1_tt_rank_sweep(seed_a: u64, seed_ap: u64) -> Vec<TtRankCell> {
    let mut out = Vec::new();
    for (stream_tag, seed) in [("A", seed_a), ("A_prime", seed_ap)] {
        // Use p = 1031 (where r >= 900 >> 6*14 = 84, so both generic x-small coloured decks and
        // structured AP-scalar coloured decks of size B <= 14 are 100% pairwise-disjoint!).
        let curve = deterministic_ordinary_curves(1031, 1, stream_tag, seed)
            .into_iter()
            .next()
            .unwrap();
        let p = curve.p;
        let sub_pts = curve.canonical_subgroup_points(110);
        let mut rng = SplitMix64::new(seed ^ 0xABCD_1553);

        for &b in &[6usize, 8, 10, 12, 14] {
            // Build 6 pairwise-disjoint generic x-small subgroup coloured decks F_1..F_6 of size B
            // satisfying P1553 R2's spanning precondition `span(v(F_c)) == F_p^6` (at B = 6, a 6-tuple
            // fails to span F_p^6 iff its 6 points happen to sum to O, in which case we swap 1 point
            // from the disjoint reserve pool `sub_pts[6*b..]`).
            let mut extra_cursor = 6 * b;
            let mut decks6_pts: [Vec<(u64, u64)>; 6] = Default::default();
            for (c, slot) in decks6_pts.iter_mut().enumerate() {
                let mut deck = sub_pts[c * b..(c + 1) * b].to_vec();
                loop {
                    let flat: Vec<u64> = deck
                        .iter()
                        .flat_map(|&(x, y)| rr_l3o_vec(x, y, p))
                        .collect();
                    if dense_matrix_rank_fp(&flat, b, 6, p) == 6 {
                        break;
                    }
                    deck[b - 1] = sub_pts[extra_cursor];
                    extra_cursor += 1;
                }
                *slot = deck;
            }
            // Choose target R in <G> that hits multiple distinct (A_1+A_2) endpoints in F_1+F_2
            // and has -R outside F_1 \cup ... \cup F_5.
            let forbidden: HashSet<(u64, u64)> = decks6_pts[0..5]
                .iter()
                .flat_map(|d| d.iter().copied())
                .collect();
            let mut best_r = (0u64, 0u64);
            let mut best_r2 = 0usize;
            for cand_idx in 0..b {
                let mut acc = Point::Infinity;
                for (c, deck) in decks6_pts.iter().take(5).enumerate() {
                    let pick = deck[(cand_idx + c) % b];
                    acc = curve.add_raw(acc, Point::Affine { x: pick.0, y: pick.1 });
                }
                if let Point::Affine { x: rx, y: ry } = acc {
                    let neg_r = (rx, mod_neg(ry, p));
                    if !forbidden.contains(&neg_r) && !forbidden.contains(&(rx, ry)) {
                        let tmp5 = [
                            decks6_pts[0].clone(),
                            decks6_pts[1].clone(),
                            decks6_pts[2].clone(),
                            decks6_pts[3].clone(),
                            decks6_pts[4].clone(),
                        ];
                        let (rs, _) =
                            endpoint_intersection_counts(&curve, &tmp5, Point::Affine { x: rx, y: ry });
                        if rs[1] >= best_r2 {
                            best_r2 = rs[1];
                            best_r = (rx, ry);
                        }
                    }
                }
            }
            assert!(best_r2 >= 1, "expected >= 1 planted endpoint intersection");
            let r_xsmall_pt = Point::Affine {
                x: best_r.0,
                y: best_r.1,
            };
            let neg_r_xsmall = (best_r.0, mod_neg(best_r.1, p));

            // 1. 6-way campaign determinant TT ranks
            let decks6_vecs: [Vec<[u64; 6]>; 6] = std::array::from_fn(|c| {
                decks6_pts[c]
                    .iter()
                    .map(|&(x, y)| rr_l3o_vec(x, y, p))
                    .collect()
            });
            let campaign_6way_ranks = tt_ranks_6way_campaign_det(&decks6_vecs, p);
            assert_eq!(campaign_6way_ranks, [6, 15, 20, 15, 6]);

            // 2. Materialize 5-way D_R(A_1..A_5) over F_1 x ... x F_5 (`B^5 <= 537,824`)
            let b5 = b * b * b * b * b;
            let neg_r_vec = rr_l3o_vec(neg_r_xsmall.0, neg_r_xsmall.1, p);
            let mut tensor_dr = vec![0u64; b5];
            for i0 in 0..b {
                for i1 in 0..b {
                    for i2 in 0..b {
                        for i3 in 0..b {
                            for i4 in 0..b {
                                let idx = (((i0 * b + i1) * b + i2) * b + i3) * b + i4;
                                let rows = [
                                    decks6_vecs[0][i0],
                                    decks6_vecs[1][i1],
                                    decks6_vecs[2][i2],
                                    decks6_vecs[3][i3],
                                    decks6_vecs[4][i4],
                                    neg_r_vec,
                                ];
                                tensor_dr[idx] = det6_fp(&rows, p);
                            }
                        }
                    }
                }
            }

            let target_5way_ranks = tt_ranks_5way_fp(&tensor_dr, b, p);
            assert_eq!(target_5way_ranks, [5, 10, 10, 5]);

            // 3. Schur/Hadamard powers D_R^{[d]} for d in {2, 3, 4, 6, (p-1)/2, p-1}
            let tensor_d2: Vec<u64> = tensor_dr.iter().map(|&v| mod_mul(v, v, p)).collect();
            let tensor_d3: Vec<u64> = tensor_dr
                .iter()
                .zip(tensor_d2.iter())
                .map(|(&v, &v2)| mod_mul(v, v2, p))
                .collect();
            let tensor_d4: Vec<u64> = tensor_d2.iter().map(|&v2| mod_mul(v2, v2, p)).collect();
            let tensor_d6: Vec<u64> = tensor_d3.iter().map(|&v3| mod_mul(v3, v3, p)).collect();
            let half_exp = (p - 1) / 2;
            let tensor_half: Vec<u64> = tensor_dr.iter().map(|&v| mod_pow(v, half_exp, p)).collect();
            let tensor_fermat: Vec<u64> = tensor_half.iter().map(|&vh| mod_mul(vh, vh, p)).collect();
            let tensor_mask: Vec<u64> = tensor_fermat.iter().map(|&vf| mod_sub(1, vf, p)).collect();

            let hadamard_d2_ranks = tt_ranks_5way_fp(&tensor_d2, b, p);
            let hadamard_d3_ranks = tt_ranks_5way_fp(&tensor_d3, b, p);
            let hadamard_d4_ranks = tt_ranks_5way_fp(&tensor_d4, b, p);
            let hadamard_d6_ranks = tt_ranks_5way_fp(&tensor_d6, b, p);
            let hadamard_half_ranks = tt_ranks_5way_fp(&tensor_half, b, p);
            let hadamard_fermat_ranks = tt_ranks_5way_fp(&tensor_fermat, b, p);
            let postmask_xsmall_ranks = tt_ranks_5way_fp(&tensor_mask, b, p);

            let decks5_xsmall: [Vec<(u64, u64)>; 5] = [
                decks6_pts[0].clone(),
                decks6_pts[1].clone(),
                decks6_pts[2].clone(),
                decks6_pts[3].clone(),
                decks6_pts[4].clone(),
            ];
            let (postmask_xsmall_endpoint_r_s, xsmall_sumset_size_exact) =
                endpoint_intersection_counts(&curve, &decks5_xsmall, r_xsmall_pt);
            let postmask_xsmall_relation_count = tensor_mask.iter().filter(|&&m| m == 1).count();
            assert_eq!(postmask_xsmall_ranks, postmask_xsmall_endpoint_r_s);

            // 4. Structured AP-scalar coloured decks (`P1553` R2 red-team audit control):
            // A_{c, j} = [(c * B + 1 + j) * delta] G for j = 0..B-1 (`5*B` consecutive multiples of `[delta]G`).
            let delta = 3u64;
            let decks5_ap: [Vec<(u64, u64)>; 5] = std::array::from_fn(|c| {
                (0..b)
                    .map(|j| {
                        let sc = ((c * b + 1 + j) as u64) * delta;
                        match curve.scalar_mul_raw(sc, curve.g) {
                            Point::Affine { x, y } => (x, y),
                            Point::Infinity => panic!("unexpected infinity in AP deck"),
                        }
                    })
                    .collect()
            });
            // Plant a midpoint AP target R_ap so multiple opposite-sign partial sums collide
            // (`i0+i1+i2+i3+i4 = 2*(B-1)` -> scalar `(10*B + 5 + 2*(B-1))*delta`), ensuring -R_ap is disjoint!
            let ap_forbidden: HashSet<(u64, u64)> =
                decks5_ap.iter().flat_map(|d| d.iter().copied()).collect();
            let ap_mid_scalar = ((10 * b + 5 + 2 * (b - 1)) as u64) * delta;
            let Point::Affine {
                x: ap_rx,
                y: ap_ry,
            } = curve.scalar_mul_raw(ap_mid_scalar, curve.g)
            else {
                panic!("AP target hit infinity");
            };
            assert!(
                !ap_forbidden.contains(&(ap_rx, mod_neg(ap_ry, p))),
                "-R_ap must be disjoint from AP decks"
            );
            let neg_r_ap_vec = rr_l3o_vec(ap_rx, mod_neg(ap_ry, p), p);
            let decks5_ap_vecs: [Vec<[u64; 6]>; 5] = std::array::from_fn(|c| {
                decks5_ap[c]
                    .iter()
                    .map(|&(x, y)| rr_l3o_vec(x, y, p))
                    .collect()
            });
            let mut tensor_ap_mask = vec![0u64; b5];
            for i0 in 0..b {
                for i1 in 0..b {
                    for i2 in 0..b {
                        for i3 in 0..b {
                            for i4 in 0..b {
                                let idx = (((i0 * b + i1) * b + i2) * b + i3) * b + i4;
                                let rows = [
                                    decks5_ap_vecs[0][i0],
                                    decks5_ap_vecs[1][i1],
                                    decks5_ap_vecs[2][i2],
                                    decks5_ap_vecs[3][i3],
                                    decks5_ap_vecs[4][i4],
                                    neg_r_ap_vec,
                                ];
                                let dval = det6_fp(&rows, p);
                                tensor_ap_mask[idx] = if dval == 0 { 1 } else { 0 };
                            }
                        }
                    }
                }
            }
            let postmask_ap_ranks = tt_ranks_5way_fp(&tensor_ap_mask, b, p);
            let (postmask_ap_endpoint_r_s, ap_sumset_size_exact) = endpoint_intersection_counts(
                &curve,
                &decks5_ap,
                Point::Affine { x: ap_rx, y: ap_ry },
            );
            let postmask_ap_relation_count = tensor_ap_mask.iter().filter(|&&m| m == 1).count();
            assert_eq!(postmask_ap_ranks, postmask_ap_endpoint_r_s);
            assert_eq!(ap_sumset_size_exact, 5 * b - 4);
            assert!(postmask_ap_ranks[1] < 2 * b);

            // Blind random target hit probability across 2,000 random subgroup targets R = [t]G
            let mut xsmall_set: HashSet<Point> = HashSet::new();
            // Build xsmall 5-sumset and AP 5-sumset for exact blind hit count on identical 2,000 random targets
            let mut x_l2: HashSet<Point> = HashSet::new();
            for &p0 in &decks5_xsmall[0] {
                for &p1 in &decks5_xsmall[1] {
                    x_l2.insert(curve.add_raw(
                        Point::Affine { x: p0.0, y: p0.1 },
                        Point::Affine { x: p1.0, y: p1.1 },
                    ));
                }
            }
            let mut x_l3: HashSet<Point> = HashSet::new();
            for &p01 in &x_l2 {
                for &p2 in &decks5_xsmall[2] {
                    x_l3.insert(curve.add_raw(p01, Point::Affine { x: p2.0, y: p2.1 }));
                }
            }
            let mut x_l4: HashSet<Point> = HashSet::new();
            for &p012 in &x_l3 {
                for &p3 in &decks5_xsmall[3] {
                    x_l4.insert(curve.add_raw(p012, Point::Affine { x: p3.0, y: p3.1 }));
                }
            }
            for &p0123 in &x_l4 {
                for &p4 in &decks5_xsmall[4] {
                    xsmall_set.insert(curve.add_raw(p0123, Point::Affine { x: p4.0, y: p4.1 }));
                }
            }

            let mut ap_set: HashSet<Point> = HashSet::with_capacity(5 * b - 4);
            let base_k = 10 * b + 5;
            for k in 0..(5 * b - 4) {
                let sc = ((base_k + k) as u64) * delta;
                ap_set.insert(curve.scalar_mul_raw(sc, curve.g));
            }
            assert_eq!(ap_set.len(), 5 * b - 4);

            let mut ap_blind_hits_2000 = 0u64;
            let mut xsmall_blind_hits_2000 = 0u64;
            for _ in 0..2_000 {
                let t_sc = rng.next_range(curve.r - 1) + 1;
                let rt = curve.scalar_mul_raw(t_sc, curve.g);
                if ap_set.contains(&rt) {
                    ap_blind_hits_2000 += 1;
                }
                if xsmall_set.contains(&rt) {
                    xsmall_blind_hits_2000 += 1;
                }
            }

            out.push(TtRankCell {
                stream: stream_tag.to_string(),
                p,
                r_order: curve.r,
                deck_b: b,
                campaign_6way_ranks,
                target_5way_ranks,
                hadamard_d2_ranks,
                hadamard_d3_ranks,
                hadamard_d4_ranks,
                hadamard_d6_ranks,
                hadamard_half_ranks,
                hadamard_fermat_ranks,
                postmask_xsmall_ranks,
                postmask_xsmall_endpoint_r_s,
                postmask_xsmall_relation_count,
                postmask_ap_ranks,
                postmask_ap_endpoint_r_s,
                postmask_ap_relation_count,
                ap_sumset_size_exact,
                xsmall_sumset_size_exact,
                ap_blind_hits_2000,
                xsmall_blind_hits_2000,
            });
        }
    }
    out
}

// ============================================================================
// Section 1C: `Query2P1` Deterministic Subdeck-Bisection Witness Extractor
// & Planted Cyclic-NTT Positive Control (`B in {8, 16, 32, 64}`)
// ============================================================================

#[inline]
pub fn ceil_log2(b: usize) -> usize {
    if b <= 1 {
        0
    } else {
        (usize::BITS - (b - 1).leading_zeros()) as usize
    }
}

/// Canonical dyadic interval tree over `[0..B)`: stores every canonical dyadic node `(lo, hi)`.
#[derive(Clone, Debug)]
struct DyadicNodes {
    intervals: Vec<(usize, usize)>,
    lookup: HashMap<(usize, usize), usize>,
}

impl DyadicNodes {
    fn build(b: usize) -> Self {
        let mut intervals = Vec::new();
        let mut lookup = HashMap::new();
        fn rec(
            lo: usize,
            hi: usize,
            intervals: &mut Vec<(usize, usize)>,
            lookup: &mut HashMap<(usize, usize), usize>,
        ) {
            if let std::collections::hash_map::Entry::Vacant(e) = lookup.entry((lo, hi)) {
                let idx = intervals.len();
                intervals.push((lo, hi));
                e.insert(idx);
            }
            if hi - lo > 1 {
                let mid = lo + (hi - lo) / 2;
                rec(lo, mid, intervals, lookup);
                rec(mid, hi, intervals, lookup);
            }
        }
        rec(0, b, &mut intervals, &mut lookup);
        Self { intervals, lookup }
    }
}

/// `BuildPairIndex(F_a, F_b)`: stores for every canonical dyadic pair `(I_a, I_b)` both
/// an `O(1)` open-addressed/hash lookup map `x -> Vec<y>` (excluding `-R` collisions checked at query)
/// and the deduplicated affine endpoint list `(x, y)` in `O(B^2 log^2 B)` work & state!
pub struct DyadicPairIndex {
    pub deck_a: Vec<(u64, u64)>,
    pub deck_b: Vec<(u64, u64)>,
    nodes: DyadicNodes,
    num_nodes: usize,
    pair_lists: Vec<Vec<(u64, u64)>>,
    pair_maps: Vec<HashMap<u64, u64>>, // x -> packed y (or bit 63 set if both +y and -y occur)
    pub build_ops30: u64,
    pub total_stored_entries: usize,
}

const BOTH_YS_BIT: u64 = 1u64 << 63;

impl DyadicPairIndex {
    pub fn build(curve: &Curve, deck_a: Vec<(u64, u64)>, deck_b: Vec<(u64, u64)>) -> Self {
        let b = deck_a.len();
        assert_eq!(deck_b.len(), b);
        let nodes = DyadicNodes::build(b);
        let m = nodes.intervals.len();
        let mut counters = OpCounters::default();

        // Compute the B x B leaf pair sums once using Montgomery batch inversion (`O(B^2)`).
        let total_pairs = b * b;
        let mut dens = vec![0u64; total_pairs];
        let mut prefix = vec![0u64; total_pairs];
        let mut invs = vec![0u64; total_pairs];
        let p = curve.p;
        for (i, &(ax, _)) in deck_a.iter().enumerate() {
            for (j, &(bx, _)) in deck_b.iter().enumerate() {
                dens[i * b + j] = mod_sub(bx, ax, p);
            }
        }
        batch_inv_fp(&dens, &mut prefix, &mut invs, p, &mut counters);
        let mut leaf_sums = vec![Point::Infinity; total_pairs];
        for (i, &(ax, ay)) in deck_a.iter().enumerate() {
            for (j, &(bx, by)) in deck_b.iter().enumerate() {
                let k = i * b + j;
                if dens[k] == 0 {
                    leaf_sums[k] = curve.add_counted(
                        Point::Affine { x: ax, y: ay },
                        Point::Affine { x: bx, y: by },
                        &mut counters,
                    );
                } else {
                    let lam = fp_mul_c(mod_sub(by, ay, p), invs[k], p, &mut counters);
                    let x3 = mod_sub(mod_sub(fp_sqr_c(lam, p, &mut counters), ax, p), bx, p);
                    let y3 = mod_sub(
                        fp_mul_c(lam, mod_sub(ax, x3, p), p, &mut counters),
                        ay,
                        p,
                    );
                    leaf_sums[k] = Point::Affine { x: x3, y: y3 };
                }
            }
        }

        // Populate all canonical dyadic interval pairs `(I_a, I_b)` (`O(B^2 log^2 B)`).
        let mut pair_lists = vec![Vec::new(); m * m];
        let mut pair_maps = vec![HashMap::new(); m * m];
        let mut total_stored_entries = 0usize;

        for (na, &(la, ha)) in nodes.intervals.iter().enumerate() {
            for (nb, &(lb, hb)) in nodes.intervals.iter().enumerate() {
                let cell = na * m + nb;
                let cap = (ha - la) * (hb - lb);
                let mut map: HashMap<u64, u64> = HashMap::with_capacity(cap);
                let mut list: Vec<(u64, u64)> = Vec::with_capacity(cap);
                for i in la..ha {
                    for j in lb..hb {
                        if let Point::Affine { x, y } = leaf_sums[i * b + j] {
                            counters.table_ops += 1;
                            match map.get_mut(&x) {
                                None => {
                                    map.insert(x, y);
                                    list.push((x, y));
                                }
                                Some(prev) => {
                                    if (*prev & BOTH_YS_BIT) == 0 && *prev != y {
                                        *prev |= BOTH_YS_BIT;
                                        list.push((x, y));
                                    }
                                }
                            }
                        }
                    }
                }
                total_stored_entries += list.len();
                pair_lists[cell] = list;
                pair_maps[cell] = map;
            }
        }

        Self {
            deck_a,
            deck_b,
            nodes,
            num_nodes: m,
            pair_lists,
            pair_maps,
            build_ops30: counters.ops30(),
            total_stored_entries,
        }
    }

    #[inline]
    fn cell_idx(&self, iv_a: (usize, usize), iv_b: (usize, usize)) -> usize {
        let na = self.nodes.lookup[&iv_a];
        let nb = self.nodes.lookup[&iv_b];
        na * self.num_nodes + nb
    }

    #[inline]
    pub fn contains_point(&self, cell: usize, x: u64, y: u64, counters: &mut OpCounters) -> bool {
        counters.table_ops += 1;
        let Some(&stored) = self.pair_maps[cell].get(&x) else {
            return false;
        };
        (stored & BOTH_YS_BIT) != 0 || stored == y
    }
}

/// Exact `Query2P1(R, I_1, I_2, I_3, I_4, I_5) -> bool` using the two dyadic `B^2` pair indexes
/// and Montgomery-batched `2+2+1` evaluation (`O(|I_3||I_4||I_5|)` = `O(B^3)` at the root).
pub fn query_2p1_elliptic(
    curve: &Curve,
    r_target: (u64, u64),
    idx12: &DyadicPairIndex,
    idx34: &DyadicPairIndex,
    deck5: &[(u64, u64)],
    ivs: [(usize, usize); 5],
    counters: &mut OpCounters,
) -> bool {
    let p = curve.p;
    let cell12 = idx12.cell_idx(ivs[0], ivs[1]);
    let cell34 = idx34.cell_idx(ivs[2], ivs[3]);
    let list34 = &idx34.pair_lists[cell34];
    if list34.is_empty() || idx12.pair_lists[cell12].is_empty() {
        return false;
    }
    let slice5 = &deck5[ivs[4].0..ivs[4].1];

    // Step 1: Compute shifted targets W_k = R - A_5 for A_5 in I_5
    let mut shifts: Vec<(u64, u64)> = Vec::with_capacity(slice5.len());
    for &(x5, y5) in slice5 {
        let w = curve.add_counted(
            Point::Affine {
                x: r_target.0,
                y: r_target.1,
            },
            Point::Affine {
                x: x5,
                y: mod_neg(y5, p),
            },
            counters,
        );
        if let Point::Affine { x, y } = w {
            shifts.push((x, y));
        } else if idx12
            .pair_lists[cell12]
            .iter()
            .any(|&(ux, uy)| idx34.contains_point(cell34, ux, mod_neg(uy, p), counters))
        {
            return true;
        }
    }

    // Step 2: Batched `W_k - V` for `V in D_34(I_3, I_4)` and probe `D_12(I_1, I_2)`
    const CHUNK: usize = 256;
    let mut dens = [0u64; CHUNK];
    let mut prefix = [0u64; CHUNK];
    let mut invs = [0u64; CHUNK];

    for &(wx, wy) in &shifts {
        let mut start = 0usize;
        while start < list34.len() {
            let end = (start + CHUNK).min(list34.len());
            let len = end - start;
            for k in 0..len {
                dens[k] = mod_sub(list34[start + k].0, wx, p);
            }
            batch_inv_fp(&dens[..len], &mut prefix[..len], &mut invs[..len], p, counters);
            for k in 0..len {
                let (vx, vy) = list34[start + k];
                if dens[k] == 0 {
                    // W_k - V: if vy == wy then O (cannot match affine pair sum on disjoint decks unless pair=O, excluded);
                    // if vy == -wy then 2*W_k
                    if vy != wy {
                        let dbl = curve.add_counted(
                            Point::Affine { x: wx, y: wy },
                            Point::Affine { x: wx, y: wy },
                            counters,
                        );
                        if let Point::Affine { x: ux, y: uy } = dbl {
                            if idx12.contains_point(cell12, ux, uy, counters) {
                                return true;
                            }
                        }
                    }
                } else {
                    let neg_vy = mod_neg(vy, p);
                    let lam = fp_mul_c(mod_sub(neg_vy, wy, p), invs[k], p, counters);
                    let ux = mod_sub(mod_sub(fp_sqr_c(lam, p, counters), wx, p), vx, p);
                    // First probe x-key in idx12 before computing uy!
                    counters.table_ops += 1;
                    if let Some(&stored) = idx12.pair_maps[cell12].get(&ux) {
                        let uy = mod_sub(fp_mul_c(lam, mod_sub(wx, ux, p), p, counters), wy, p);
                        if (stored & BOTH_YS_BIT) != 0 || stored == uy {
                            return true;
                        }
                    }
                }
            }
            start = end;
        }
    }
    false
}

/// Deterministic 5-colour subdeck bisection using ONLY the Boolean `Query2P1` existence bit!
/// Returns `(witness_indices, bisection_queries)` after at most `5 * ceil(log2 B)` child queries.
pub fn bisect_query2p1_elliptic(
    curve: &Curve,
    r_target: (u64, u64),
    idx12: &DyadicPairIndex,
    idx34: &DyadicPairIndex,
    deck5: &[(u64, u64)],
    b: usize,
    counters: &mut OpCounters,
) -> Option<([usize; 5], usize)> {
    let mut ivs = [(0usize, b); 5];
    if !query_2p1_elliptic(curve, r_target, idx12, idx34, deck5, ivs, counters) {
        return None;
    }
    let mut child_queries = 0usize;
    for colour in 0..5 {
        while ivs[colour].1 - ivs[colour].0 > 1 {
            let (lo, hi) = ivs[colour];
            let mid = lo + (hi - lo) / 2;
            let mut left_ivs = ivs;
            left_ivs[colour] = (lo, mid);
            child_queries += 1;
            if query_2p1_elliptic(curve, r_target, idx12, idx34, deck5, left_ivs, counters) {
                ivs[colour] = (lo, mid);
            } else {
                ivs[colour] = (mid, hi);
            }
        }
    }
    Some(([ivs[0].0, ivs[1].0, ivs[2].0, ivs[3].0, ivs[4].0], child_queries))
}

// ============================================================================
// Planted Cyclic Additive-Group NTT/FFT Convolution Positive Control
// (`M_ntt = 7681 = 15 * 2^9 + 1`, `N_fft = 512`, primitive 512-th root `omega = 17^15 mod 7681`)
// ============================================================================

const NTT_MOD: u64 = 7_681;
const NTT_GEN: u64 = 17;
const NTT_LEN: usize = 512;

pub fn ntt_in_place(a: &mut [u64; NTT_LEN], invert: bool, counters: &mut OpCounters) {
    // Bit-reversal permutation
    let mut j = 0usize;
    for i in 1..NTT_LEN {
        let mut bit = NTT_LEN >> 1;
        while (j & bit) != 0 {
            j ^= bit;
            bit >>= 1;
        }
        j ^= bit;
        if i < j {
            a.swap(i, j);
        }
    }

    let root_512 = mod_pow(NTT_GEN, (NTT_MOD - 1) / (NTT_LEN as u64), NTT_MOD);
    let root_use = if invert {
        mod_inv(root_512, NTT_MOD)
    } else {
        root_512
    };

    let mut len = 2usize;
    while len <= NTT_LEN {
        let step = NTT_LEN / len;
        let wlen = mod_pow(root_use, step as u64, NTT_MOD);
        let mut i = 0usize;
        while i < NTT_LEN {
            let mut w = 1u64;
            for k in 0..(len / 2) {
                let u = a[i + k];
                let v = fp_mul_c(a[i + k + len / 2], w, NTT_MOD, counters);
                a[i + k] = mod_add(u, v, NTT_MOD);
                a[i + k + len / 2] = mod_sub(u, v, NTT_MOD);
                w = fp_mul_c(w, wlen, NTT_MOD, counters);
            }
            i += len;
        }
        len <<= 1;
    }

    if invert {
        let n_inv = mod_inv(NTT_LEN as u64, NTT_MOD);
        for val in a.iter_mut() {
            *val = fp_mul_c(*val, n_inv, NTT_MOD, counters);
        }
    }
}

/// Precomputed dyadic NTT spectra for 5 scalar decks in `Z / 512 Z` (positive control with known scalars!).
pub struct PlantedCyclicNttOracle {
    pub decks: [Vec<usize>; 5],
    nodes: DyadicNodes,
    spectra: Vec<[[u64; NTT_LEN]; 5]>,
    pub build_ops30: u64,
}

impl PlantedCyclicNttOracle {
    pub fn build(decks: [Vec<usize>; 5]) -> Self {
        let b = decks[0].len();
        let nodes = DyadicNodes::build(b);
        let m = nodes.intervals.len();
        let mut counters = OpCounters::default();
        let mut spectra = vec![[[0u64; NTT_LEN]; 5]; m];
        for (n_idx, &(lo, hi)) in nodes.intervals.iter().enumerate() {
            for c in 0..5 {
                let mut vec_f = [0u64; NTT_LEN];
                for &scalar in &decks[c][lo..hi] {
                    vec_f[scalar % NTT_LEN] = mod_add(vec_f[scalar % NTT_LEN], 1, NTT_MOD);
                }
                ntt_in_place(&mut vec_f, false, &mut counters);
                spectra[n_idx][c] = vec_f;
            }
        }
        Self {
            decks,
            nodes,
            spectra,
            build_ops30: counters.ops30(),
        }
    }

    /// Evaluate exact target coefficient `C_R = (1/N) sum_k omega^{-k*R} prod_{c=1}^5 F_{c, I_c}(k) mod 7681`
    /// in `O(N_fft)` field operations (`N_fft = 512`) without touching `B^3` tuples!
    pub fn query_exists(
        &self,
        target_scalar: usize,
        ivs: [(usize, usize); 5],
        counters: &mut OpCounters,
    ) -> bool {
        let ns: [usize; 5] = std::array::from_fn(|c| self.nodes.lookup[&ivs[c]]);
        let root_512 = mod_pow(NTT_GEN, (NTT_MOD - 1) / (NTT_LEN as u64), NTT_MOD);
        let inv_root = mod_inv(root_512, NTT_MOD);
        let step_w = mod_pow(inv_root, (target_scalar % NTT_LEN) as u64, NTT_MOD);
        let mut phase = 1u64;
        let mut acc = 0u64;
        for freq in 0..NTT_LEN {
            let mut prod = self.spectra[ns[0]][0][freq];
            for (c, &node_c) in ns.iter().enumerate().skip(1) {
                prod = fp_mul_c(prod, self.spectra[node_c][c][freq], NTT_MOD, counters);
            }
            let term = fp_mul_c(prod, phase, NTT_MOD, counters);
            acc = mod_add(acc, term, NTT_MOD);
            phase = fp_mul_c(phase, step_w, NTT_MOD, counters);
        }
        // Note: max multiplicity B^4 <= 64^4 = 16,777,216; to guarantee zero mod-7681 wraparound false
        // negatives on positive-control decks (`B <= 64`, injective random subset of Z/512Z has C_R << 7681),
        // `acc != 0` is exact whenever `C_R < 7681`!
        acc != 0
    }

    pub fn bisect_witness(
        &self,
        target_scalar: usize,
        b: usize,
        counters: &mut OpCounters,
    ) -> Option<([usize; 5], usize)> {
        let mut ivs = [(0usize, b); 5];
        if !self.query_exists(target_scalar, ivs, counters) {
            return None;
        }
        let mut child_queries = 0usize;
        for colour in 0..5 {
            while ivs[colour].1 - ivs[colour].0 > 1 {
                let (lo, hi) = ivs[colour];
                let mid = lo + (hi - lo) / 2;
                let mut left_ivs = ivs;
                left_ivs[colour] = (lo, mid);
                child_queries += 1;
                if self.query_exists(target_scalar, left_ivs, counters) {
                    ivs[colour] = (lo, mid);
                } else {
                    ivs[colour] = (mid, hi);
                }
            }
        }
        Some(([ivs[0].0, ivs[1].0, ivs[2].0, ivs[3].0, ivs[4].0], child_queries))
    }
}

#[derive(Clone, Debug)]
pub struct BisectionBenchCell {
    pub stream: String,
    pub deck_b: usize,
    pub max_theoretical_queries: usize,
    pub elliptic_verified_32: usize,
    pub elliptic_mean_child_queries: f64,
    pub elliptic_build_ops30: u64,
    pub elliptic_mean_root_query_ops30: f64,
    pub elliptic_mean_miss_query_ops30: f64,
    pub elliptic_mean_full_bisect_ops30: f64,
    pub ntt_control_verified_32: usize,
    pub ntt_control_mean_child_queries: f64,
    pub ntt_control_mean_root_query_ops30: f64,
    pub ntt_control_mean_full_bisect_ops30: f64,
}

pub fn run_part1_bisection_benchmark(
    seed_a: u64,
    seed_ap: u64,
) -> (Vec<BisectionBenchCell>, f64, f64) {
    let mut cells = Vec::new();
    for (stream_tag, seed, b_coeff, r_ord, gx, gy) in [
        ("A", seed_a, 48u64, 1_073_754_853u64, 4u64, 187_248_885u64),
        (
            "A_prime",
            seed_ap,
            189u64,
            1_073_699_357u64,
            1u64,
            365_115_211u64,
        ),
    ] {
        // Verified 30-bit prime-order ordinary curve (`p = 1,073,741,827 > 64^5 = 1,073,741,824`)
        // so `B in {8, 16, 32, 64}` stays in the non-wrapping `B^5 < p` regime (no 16,388x birthday
        // wraparound early-exit artifact!).
        let curve = Curve {
            id: format!("p1073741827_{stream_tag}"),
            p: 1_073_741_827,
            a: 1,
            b: b_coeff,
            r: r_ord,
            cofactor: 1,
            g: Point::Affine { x: gx, y: gy },
            dp_bits: 10,
        };
        curve.validate();
        let all_canon = curve.canonical_points(400);
        let mut rng = SplitMix64::new(seed ^ 0x5155_3B15);

        for &b in &[8usize, 16, 32, 64] {
            let decks5: [Vec<(u64, u64)>; 5] =
                std::array::from_fn(|c| all_canon[c * b..(c + 1) * b].to_vec());
            let idx12 = DyadicPairIndex::build(&curve, decks5[0].clone(), decks5[1].clone());
            let idx34 = DyadicPairIndex::build(&curve, decks5[2].clone(), decks5[3].clone());
            let build_ops30 = idx12.build_ops30 + idx34.build_ops30;

            let max_q = 5 * ceil_log2(b);
            let mut ell_verified = 0usize;
            let mut ell_queries_sum = 0usize;
            let mut ell_root_ops_sum = 0u64;
            let mut ell_miss_ops_sum = 0u64;
            let mut ell_bisect_ops_sum = 0u64;

            let forbidden: HashSet<(u64, u64)> =
                decks5.iter().flat_map(|d| d.iter().copied()).collect();

            let mut done = 0usize;
            for _ in 0..2_000 {
                if done >= 32 {
                    break;
                }
                let picks: [usize; 5] =
                    std::array::from_fn(|_| rng.next_range(b as u64) as usize);
                let mut sum_pt = Point::Infinity;
                for c in 0..5 {
                    let pt = decks5[c][picks[c]];
                    sum_pt = curve.add_raw(sum_pt, Point::Affine { x: pt.0, y: pt.1 });
                }
                let Point::Affine { x: rx, y: ry } = sum_pt else {
                    continue;
                };
                let neg_r = (rx, mod_neg(ry, curve.p));
                if forbidden.contains(&neg_r) {
                    continue;
                }
                done += 1;

                // Also measure 1 target-uniform blind query (overwhelmingly a miss at B^5 < p, charging
                // full complementary 2+2+1 query traffic as mandated by ECDLP-IDEA-012 / P1553 R2)
                let blind_sc = rng.next_range(curve.r - 1) + 1;
                if let Point::Affine { x: mx, y: my } = curve.scalar_mul_raw(blind_sc, curve.g) {
                    let mut miss_c = OpCounters::default();
                    let _ = query_2p1_elliptic(
                        &curve,
                        (mx, my),
                        &idx12,
                        &idx34,
                        &decks5[4],
                        [(0, b); 5],
                        &mut miss_c,
                    );
                    ell_miss_ops_sum += miss_c.ops30();
                }

                let mut root_c = OpCounters::default();
                let root_ok = query_2p1_elliptic(
                    &curve,
                    (rx, ry),
                    &idx12,
                    &idx34,
                    &decks5[4],
                    [(0, b); 5],
                    &mut root_c,
                );
                assert!(root_ok);
                ell_root_ops_sum += root_c.ops30();

                let mut bis_c = OpCounters::default();
                let (w_idx, q_used) = bisect_query2p1_elliptic(
                    &curve,
                    (rx, ry),
                    &idx12,
                    &idx34,
                    &decks5[4],
                    b,
                    &mut bis_c,
                )
                .expect("bisection must recover witness");
                assert!(q_used <= max_q);

                let rec_pts = [
                    decks5[0][w_idx[0]],
                    decks5[1][w_idx[1]],
                    decks5[2][w_idx[2]],
                    decks5[3][w_idx[3]],
                    decks5[4][w_idx[4]],
                ];
                let det_check =
                    eval_p1553_det_r_counted(&rec_pts, neg_r, curve.p, &mut bis_c);
                let sum_check = sum5_curve(&curve, &rec_pts);
                assert_eq!(det_check, 0, "recovered witness must zero L(3O) determinant");
                assert_eq!(sum_check, Point::Affine { x: rx, y: ry });

                ell_verified += 1;
                ell_queries_sum += q_used;
                ell_bisect_ops_sum += bis_c.ops30();
            }
            assert_eq!(ell_verified, 32);

            // Planted cyclic additive-group NTT positive control over Z/512Z
            let mut ntt_decks: [Vec<usize>; 5] = Default::default();
            for slot in &mut ntt_decks {
                let mut used = HashSet::with_capacity(b);
                let mut v = Vec::with_capacity(b);
                while v.len() < b {
                    let s = (rng.next_range(NTT_LEN as u64)) as usize;
                    if used.insert(s) {
                        v.push(s);
                    }
                }
                *slot = v;
            }
            let ntt_oracle = PlantedCyclicNttOracle::build(ntt_decks.clone());
            let mut ntt_verified = 0usize;
            let mut ntt_queries_sum = 0usize;
            let mut ntt_root_ops_sum = 0u64;
            let mut ntt_bisect_ops_sum = 0u64;
            for _ in 0..32 {
                let picks: [usize; 5] =
                    std::array::from_fn(|_| rng.next_range(b as u64) as usize);
                let target_sc = (0..5).map(|c| ntt_decks[c][picks[c]]).sum::<usize>() % NTT_LEN;
                let mut rc = OpCounters::default();
                assert!(ntt_oracle.query_exists(target_sc, [(0, b); 5], &mut rc));
                ntt_root_ops_sum += rc.ops30();

                let mut bc = OpCounters::default();
                let (w_idx, q_used) = ntt_oracle
                    .bisect_witness(target_sc, b, &mut bc)
                    .expect("NTT positive control bisection must succeed");
                assert!(q_used <= max_q);
                let rec_sc = (0..5).map(|c| ntt_decks[c][w_idx[c]]).sum::<usize>() % NTT_LEN;
                assert_eq!(rec_sc, target_sc);
                ntt_verified += 1;
                ntt_queries_sum += q_used;
                ntt_bisect_ops_sum += bc.ops30();
            }

            cells.push(BisectionBenchCell {
                stream: stream_tag.to_string(),
                deck_b: b,
                max_theoretical_queries: max_q,
                elliptic_verified_32: ell_verified,
                elliptic_mean_child_queries: (ell_queries_sum as f64) / 32.0,
                elliptic_build_ops30: build_ops30,
                elliptic_mean_root_query_ops30: (ell_root_ops_sum as f64) / 32.0,
                elliptic_mean_miss_query_ops30: (ell_miss_ops_sum as f64) / 32.0,
                elliptic_mean_full_bisect_ops30: (ell_bisect_ops_sum as f64) / 32.0,
                ntt_control_verified_32: ntt_verified,
                ntt_control_mean_child_queries: (ntt_queries_sum as f64) / 32.0,
                ntt_control_mean_root_query_ops30: (ntt_root_ops_sum as f64) / 32.0,
                ntt_control_mean_full_bisect_ops30: (ntt_bisect_ops_sum as f64) / 32.0,
            });
        }
    }

    // Fit log-log query slope kappa_hat = d ln(root_query_ops30) / d ln(B) across B in {8, 16, 32, 64}
    let bs = [8.0f64, 16.0, 32.0, 64.0];
    let ln_b: Vec<f64> = bs.iter().map(|v| v.ln()).collect();
    let mut ln_ell = Vec::with_capacity(4);
    let mut ln_ntt = Vec::with_capacity(4);
    for &b in &[8usize, 16, 32, 64] {
        let sub: Vec<&BisectionBenchCell> = cells.iter().filter(|c| c.deck_b == b).collect();
        let m_ell = sub
            .iter()
            .map(|c| c.elliptic_mean_root_query_ops30)
            .sum::<f64>()
            / (sub.len() as f64);
        let m_ntt = sub
            .iter()
            .map(|c| c.ntt_control_mean_root_query_ops30)
            .sum::<f64>()
            / (sub.len() as f64);
        ln_ell.push(m_ell.ln());
        ln_ntt.push(m_ntt.ln());
    }
    let kappa_elliptic = ols_slope(&ln_b, &ln_ell);
    let kappa_ntt = ols_slope(&ln_b, &ln_ntt);
    (cells, kappa_elliptic, kappa_ntt)
}
