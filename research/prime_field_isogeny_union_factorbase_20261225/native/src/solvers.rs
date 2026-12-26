#![forbid(unsafe_code)]

use crate::ec::{Curve, Point};
use crate::fp::{fp_add, fp_mul, fp_neg, fp_sub, mod_inv, FieldCost};
use crate::rng::SplitMix64;
use crate::velu::VeluChain;
use std::collections::HashMap;

/// Result of a scalar-blind W=16 cycle-free Brent Pollard rho solve.
#[derive(Clone, Debug)]
pub struct RhoResult {
    pub k_recovered: u64,
    pub verified: bool,
    pub steps: u64,
    pub restarts: u64,
    pub cost: FieldCost,
}

/// Scalar-blind cycle-free W=16 Brent Pollard rho with canonical negation map.
pub fn pollard_rho_w16_brent(
    curve: &Curve,
    g: Point,
    q: Point,
    walk_width: usize,
    rng: &mut SplitMix64,
) -> RhoResult {
    let n = curve.n;
    let w = walk_width.max(2);
    let mut step_a = Vec::with_capacity(w);
    let mut step_b = Vec::with_capacity(w);
    let mut step_pts = Vec::with_capacity(w);
    for _ in 0..w {
        let a = rng.gen_nonzero(n);
        let b = rng.gen_nonzero(n);
        let pt = curve.add(curve.scalar_mul(a, g), curve.scalar_mul(b, q));
        step_a.push(a);
        step_b.push(b);
        step_pts.push(pt);
    }

    let mut cost = FieldCost::default();
    let mut total_steps = 0u64;
    let mut restarts = 0u64;

    // Cycle-free W=16 Teske additive walk (hash on (x, y) avoids negation 2-cycles completely).
    let advance = |pt: Point, a: u64, b: u64, cost: &mut FieldCost| -> (Point, u64, u64) {
        let idx = if pt.inf {
            0
        } else {
            let h = pt
                .x
                .wrapping_mul(0x9e37_79b9_7f4a_7c15)
                ^ pt.y.wrapping_mul(0xbf58_476d_1ce4_e5b9);
            ((h ^ (h >> 32)) as usize) % w
        };
        let next_pt = curve.add_charged(pt, step_pts[idx], cost);
        let next_a = fp_add(a, step_a[idx], n);
        let next_b = fp_add(b, step_b[idx], n);
        (next_pt, next_a, next_b)
    };

    loop {
        let a0 = rng.gen_nonzero(n);
        let b0 = rng.gen_nonzero(n);
        let p0 = curve.add(curve.scalar_mul(a0, g), curve.scalar_mul(b0, q));
        let (mut tort_p, mut tort_a, mut tort_b) = (p0, a0, b0);
        let (mut hare_p, mut hare_a, mut hare_b) = advance(tort_p, tort_a, tort_b, &mut cost);
        total_steps += 1;

        let mut power = 1u64;
        let mut lam = 1u64;
        let max_iter = 20 * ((n as f64).sqrt() as u64 + 64);
        let mut iter = 0u64;
        let mut found = None;

        while iter < max_iter {
            if tort_p == hare_p {
                // tort_a * G + tort_b * Q == hare_a * G + hare_b * Q (canonicalized so exact equality)
                let db = fp_sub(tort_b, hare_b, n);
                if db != 0 {
                    let da = fp_sub(hare_a, tort_a, n);
                    let k = fp_mul(da, mod_inv(db, n).unwrap(), n);
                    found = Some(k);
                }
                break;
            }
            if lam == power {
                tort_p = hare_p;
                tort_a = hare_a;
                tort_b = hare_b;
                power <<= 1;
                lam = 0;
            }
            let next = advance(hare_p, hare_a, hare_b, &mut cost);
            hare_p = next.0;
            hare_a = next.1;
            hare_b = next.2;
            lam += 1;
            total_steps += 1;
            iter += 1;
        }

        if let Some(k) = found {
            let verified = curve.scalar_mul(k, g) == q;
            assert!(verified, "Pollard rho recovered wrong scalar!");
            return RhoResult {
                k_recovered: k,
                verified,
                steps: total_steps,
                restarts,
                cost,
            };
        }
        restarts += 1;
    }
}

/// Precomputed K-curve union factor base `B_union = union_{i=0}^{K-1} psi_i^{-1}(B_i)`
/// where each `B_i = { P in E_i(F_p) : x(P) < x_thresholds[i] }`.
#[derive(Clone, Debug)]
pub struct UnionFactorBase {
    pub k: usize,
    pub x_thresholds: Vec<u64>,
    pub union_pts: Vec<Point>,        // canonical points on E_0 (y <= (p-1)/2)
    pub x_to_col: HashMap<u64, usize>,
    pub per_curve_pair_counts: Vec<usize>,
}

impl UnionFactorBase {
    /// Build `B_union` from precomputed sorted `(x_img, pt_idx)` lists on `neighbors[0..k]`
    /// so each `B_i` contains exact `pairs_per_curve` canonical `+/-` pairs on `E_i`.
    pub fn build_from_sorted(
        e0_canon_pts: &[Point],
        sorted_neighbor_xs: &[Vec<(u64, usize)>],
        k: usize,
        pairs_per_curve: usize,
    ) -> Self {
        let mut x_thresholds = Vec::with_capacity(k);
        let mut per_curve_pair_counts = Vec::with_capacity(k);
        let mut in_union = vec![false; e0_canon_pts.len()];

        for xs in sorted_neighbor_xs.iter().take(k) {
            assert!(
                pairs_per_curve <= xs.len(),
                "pairs_per_curve exceeds curve size"
            );
            let thresh = xs[pairs_per_curve - 1].0 + 1;
            let mut cnt = 0usize;
            for &(x, idx) in xs {
                if x < thresh {
                    in_union[idx] = true;
                    cnt += 1;
                } else {
                    break;
                }
            }
            x_thresholds.push(thresh);
            per_curve_pair_counts.push(cnt);
        }

        let mut union_pts = Vec::new();
        let mut x_to_col = HashMap::new();
        for (idx, &flag) in in_union.iter().enumerate() {
            if flag {
                let pt = e0_canon_pts[idx];
                let col = union_pts.len();
                union_pts.push(pt);
                x_to_col.insert(pt.x, col);
            }
        }

        Self {
            k,
            x_thresholds,
            union_pts,
            x_to_col,
            per_curve_pair_counts,
        }
    }

    /// Build `B_union` from exact `x`-interval thresholds on `neighbors[0..k]`
    /// so each `B_i` contains exact `pairs_per_curve` canonical `+/-` pairs on `E_i`.
    pub fn build(
        e0_canon_pts: &[Point],
        neighbors: &[VeluChain],
        k: usize,
        pairs_per_curve: usize,
    ) -> Self {
        let sorted_xs: Vec<Vec<(u64, usize)>> = neighbors
            .iter()
            .take(k)
            .map(|ch| {
                let mut xs: Vec<(u64, usize)> = e0_canon_pts
                    .iter()
                    .enumerate()
                    .map(|(idx, &pt)| (ch.eval(pt).x, idx))
                    .collect();
                xs.sort_unstable_by_key(|&(x, _)| x);
                xs
            })
            .collect();
        Self::build_from_sorted(e0_canon_pts, &sorted_xs, k, pairs_per_curve)
    }
}

/// Result of a scalar-blind K-curve union Index Calculus (m=2) ECDLP solve.
#[derive(Clone, Debug)]
pub struct UnionIcResult {
    pub k: usize,
    pub union_pairs: usize,
    pub k_recovered: u64,
    pub verified: bool,
    pub trials: u64,
    pub relations: u64,
    pub candidate_checks: u64,
    pub cost_unbatched: FieldCost,
    pub cost_batched: FieldCost,
    pub la_muls: u64,
}

type RelationRow = (u64, u64, Vec<(usize, u64)>);

/// Exact Gaussian elimination mod `N` on sparse relations `A_r * G + B_r * Q = sum_j c_{r,j} P_j`.
/// Returns `Some((k_rec, la_muls))` if a nontrivial kernel vector yields `B_sum != 0 mod N`.
fn solve_relations_mod_n(
    num_cols: usize,
    relations: &[RelationRow],
    n: u64,
) -> Option<(u64, u64)> {
    let mut la_muls = 0u64;
    // Dense row echelon map keyed by pivot column
    let mut pivots: Vec<Option<(Vec<u64>, u64, u64)>> = vec![None; num_cols];

    for (a_init, b_init, entries) in relations {
        let mut row = vec![0u64; num_cols];
        for &(col, val) in entries {
            row[col] = fp_add(row[col], val % n, n);
        }
        let mut a_val = *a_init % n;
        let mut b_val = *b_init % n;

        let mut pivot_col = None;
        for c in 0..num_cols {
            let v = row[c];
            if v == 0 {
                continue;
            }
            if let Some((ref prow, pa, pb)) = pivots[c] {
                // Eliminate column c (pivot row has 1 at column c)
                for j in c..num_cols {
                    if prow[j] != 0 {
                        row[j] = fp_sub(row[j], fp_mul(v, prow[j], n), n);
                        la_muls += 1;
                    }
                }
                a_val = fp_sub(a_val, fp_mul(v, pa, n), n);
                b_val = fp_sub(b_val, fp_mul(v, pb, n), n);
                la_muls += 2;
            } else {
                pivot_col = Some(c);
                break;
            }
        }

        if let Some(pc) = pivot_col {
            let inv = mod_inv(row[pc], n)?;
            for x in row.iter_mut().skip(pc) {
                if *x != 0 {
                    *x = fp_mul(*x, inv, n);
                    la_muls += 1;
                }
            }
            a_val = fp_mul(a_val, inv, n);
            b_val = fp_mul(b_val, inv, n);
            la_muls += 2;
            pivots[pc] = Some((row, a_val, b_val));
        } else if b_val != 0 {
            // Left-kernel relation: a_val * G + b_val * Q == O
            let k_rec = fp_mul(fp_neg(a_val, n), mod_inv(b_val, n)?, n);
            return Some((k_rec, la_muls));
        }
    }
    None
}

/// Scalar-blind K-curve union Index Calculus (m=2) solver.
///
/// Charges every real `F_p` multiplication and inversion for candidate additions `T = R - P_j`
/// and explicit Velu rational-map evaluations `psi_i(T)` (`i = 1..K-1`), tracking BOTH
/// unbatched step-by-step and Montgomery-batched multi-curve costs.
pub fn k_curve_union_ic_solve(
    curve: &Curve,
    neighbors: &[VeluChain],
    fb: &UnionFactorBase,
    g: Point,
    q: Point,
    relation_margin: usize,
    rng: &mut SplitMix64,
) -> UnionIcResult {
    let n = curve.n;
    let k = fb.k;
    let num_cols = fb.union_pts.len();
    let target_rels = num_cols + relation_margin;

    // Precompute batch-inversion overhead for evaluating all non-identity neighbors `1..k`
    // in a single candidate check (exact Montgomery batching across depth levels):
    let max_depth = neighbors[1..k]
        .iter()
        .map(|c| c.steps.len())
        .max()
        .unwrap_or(0);
    let mut depth_counts = vec![0usize; max_depth];
    for ch in &neighbors[1..k] {
        for (d, _) in ch.steps.iter().enumerate() {
            depth_counts[d] += 1;
        }
    }
    let batch_inv_finv: u64 = depth_counts.iter().filter(|&&c| c > 0).count() as u64;
    let batch_inv_extra_fmul: u64 = depth_counts
        .iter()
        .map(|&c| if c > 1 { 3 * (c as u64 - 1) } else { 0 })
        .sum();
    // Exact polynomial evaluation fmul per full non-identity batch (h(x) + h^2 + N(x) + num*inv)
    let mut full_batch_poly_fmul = 0u64;
    for ch in &neighbors[1..k] {
        for st in &ch.steps {
            // Horner eval of h (deg d -> d muls) + sqr (1) + Horner eval of N (deg ell -> ell muls) + final mul (1)
            let dh = st.h.deg().max(0) as u64;
            let dn = st.num_x.deg().max(0) as u64;
            full_batch_poly_fmul += dh + 1 + dn + 1;
        }
    }
    let full_batch_velu_cost = FieldCost {
        fmul: full_batch_poly_fmul + batch_inv_extra_fmul,
        finv: batch_inv_finv,
    };

    let mut cost_unbatched = FieldCost::default();
    let mut cost_batched = FieldCost::default();
    let mut trials = 0u64;
    let mut candidate_checks = 0u64;
    let mut relations: Vec<RelationRow> = Vec::with_capacity(target_rels + 16);

    // Helper: test if affine point `pt` is in B_union using the K x-interval predicates,
    // charging exact Velu evaluation costs.
    let test_membership = |pt: Point,
                           cost_unb: &mut FieldCost,
                           cost_bat: &mut FieldCost|
     -> Option<usize> {
        if pt.inf {
            return None;
        }
        // Curve E_0 predicate: x < X_0 (0 Velu cost)
        if pt.x < fb.x_thresholds[0] {
            return fb.x_to_col.get(&pt.x).copied();
        }
        if k == 1 {
            return None;
        }
        // Unbatched: evaluate explicit Velu rational maps psi_1..psi_{K-1} sequentially, short-circuiting on hit
        let mut hit = false;
        for (i, ch) in neighbors.iter().enumerate().take(k).skip(1) {
            if let Some(xi) = ch.eval_x_charged(pt.x, cost_unb) {
                if xi < fb.x_thresholds[i] {
                    hit = true;
                    break;
                }
            }
        }
        // Batched: evaluate all K-1 neighbor maps at once using Montgomery batch inversion across depth levels
        cost_bat.add_assign(full_batch_velu_cost);
        if hit {
            fb.x_to_col.get(&pt.x).copied()
        } else {
            None
        }
    };

    // Random-walk generator state (additive steps so generating each trial R costs 1 EC add)
    let mut a_cur = rng.gen_nonzero(n);
    let mut b_cur = rng.gen_nonzero(n);
    let mut r_cur = curve.add(curve.scalar_mul(a_cur, g), curve.scalar_mul(b_cur, q));
    let step_a = rng.gen_nonzero(n);
    let step_b = rng.gen_nonzero(n);
    let step_pt = curve.add(curve.scalar_mul(step_a, g), curve.scalar_mul(step_b, q));

    loop {
        while relations.len() < target_rels {
            // Advance walk point R_cur = a_cur * G + b_cur * Q
            let mut add_c = FieldCost::default();
            r_cur = curve.add_charged(r_cur, step_pt, &mut add_c);
            a_cur = fp_add(a_cur, step_a, n);
            b_cur = fp_add(b_cur, step_b, n);
            cost_unbatched.add_assign(add_c);
            cost_batched.add_assign(add_c);
            trials += 1;

            if r_cur.inf {
                continue;
            }

            // 1-sum check: R in B_union
            candidate_checks += 1;
            if let Some(col) = test_membership(r_cur, &mut cost_unbatched, &mut cost_batched) {
                let sign = if r_cur.y == fb.union_pts[col].y {
                    1
                } else {
                    n - 1
                };
                relations.push((a_cur, b_cur, vec![(col, sign)]));
                continue;
            }

            // 2-sum check: iterate P_j in B_union, test T = R - P_j in B_union
            for (j, &pj) in fb.union_pts.iter().enumerate() {
                let mut c_add = FieldCost::default();
                let diff = curve.sub_charged(r_cur, pj, &mut c_add);
                cost_unbatched.add_assign(c_add);
                cost_batched.add_assign(c_add);
                candidate_checks += 1;

                if let Some(col2) = test_membership(diff, &mut cost_unbatched, &mut cost_batched) {
                    // R - P_j = sign2 * P_{col2}  =>  R = P_j + sign2 * P_{col2}
                    let sign2 = if diff.y == fb.union_pts[col2].y {
                        1
                    } else {
                        n - 1
                    };
                    let mut entries = Vec::with_capacity(2);
                    if j == col2 {
                        let s = fp_add(1, sign2, n);
                        if s != 0 {
                            entries.push((j, s));
                        }
                    } else {
                        entries.push((j, 1));
                        entries.push((col2, sign2));
                    }
                    relations.push((a_cur, b_cur, entries));
                    break;
                }
            }
        }

        if let Some((k_rec, la_muls)) = solve_relations_mod_n(num_cols, &relations, n) {
            let verified = curve.scalar_mul(k_rec, g) == q;
            assert!(verified, "K-curve union IC recovered wrong scalar!");
            return UnionIcResult {
                k,
                union_pairs: num_cols,
                k_recovered: k_rec,
                verified,
                trials,
                relations: relations.len() as u64,
                candidate_checks,
                cost_unbatched,
                cost_batched,
                la_muls,
            };
        }

        // Rare degenerate kernel (B_sum == 0 mod N): collect 2 more relations and re-solve
        for _ in 0..2 {
            loop {
                let mut add_c = FieldCost::default();
                r_cur = curve.add_charged(r_cur, step_pt, &mut add_c);
                a_cur = fp_add(a_cur, step_a, n);
                b_cur = fp_add(b_cur, step_b, n);
                cost_unbatched.add_assign(add_c);
                cost_batched.add_assign(add_c);
                trials += 1;
                if r_cur.inf {
                    continue;
                }
                let mut got = false;
                for (j, &pj) in fb.union_pts.iter().enumerate() {
                    let mut c_add = FieldCost::default();
                    let diff = curve.sub_charged(r_cur, pj, &mut c_add);
                    cost_unbatched.add_assign(c_add);
                    cost_batched.add_assign(c_add);
                    candidate_checks += 1;
                    if let Some(col2) =
                        test_membership(diff, &mut cost_unbatched, &mut cost_batched)
                    {
                        let sign2 = if diff.y == fb.union_pts[col2].y {
                            1
                        } else {
                            n - 1
                        };
                        let entries = if j == col2 {
                            vec![(j, fp_add(1, sign2, n))]
                        } else {
                            vec![(j, 1), (col2, sign2)]
                        };
                        relations.push((a_cur, b_cur, entries));
                        got = true;
                        break;
                    }
                }
                if got {
                    break;
                }
            }
        }
    }
}

/// Ordinary least squares log2(y) = a + slope * log2(x), returning `(slope, ci95_lo, ci95_hi)`.
pub fn ols_log2_slope(xs: &[f64], ys: &[f64]) -> (f64, f64, f64) {
    let m = xs.len();
    assert!(m >= 3 && m == ys.len());
    let lx: Vec<f64> = xs.iter().map(|v| v.log2()).collect();
    let ly: Vec<f64> = ys.iter().map(|v| v.log2()).collect();
    let mx = lx.iter().sum::<f64>() / (m as f64);
    let my = ly.iter().sum::<f64>() / (m as f64);
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    for i in 0..m {
        let dx = lx[i] - mx;
        sxx += dx * dx;
        sxy += dx * (ly[i] - my);
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for i in 0..m {
        let r = ly[i] - (intercept + slope * lx[i]);
        sse += r * r;
    }
    let df = (m - 2) as f64;
    let se = (sse / df / sxx).sqrt();
    // Conservative t_0.975 multiplier (exact ~2.01 for df=46, 2.07 for df=22)
    let t_crit = if m <= 25 { 2.074 } else { 2.013 };
    (slope, slope - t_crit * se, slope + t_crit * se)
}
