//! Single-Hub Multi-Slope Weight-<=2 Secant Star (`CubicSecantStarIC`) for
//! Prime-Field Cube-Root Index Calculus on Strictly Ordinary Curves `E(F_p)`.
//!
//! From a single hub point `P_0 = (x_0, y_0)` (`z_0`), drawing secant lines
//! `Y - y_0 = lambda (X - x_0)` for `lambda = 0, 1, 2, ...` cuts `E` in pairs
//! `(A_j, B_j)` satisfying `P_0 + A_j + B_j = O` identically, yielding:
//! - `M = 1 + 2K` unsigned points (`2 + 4K` signed) in `U = 1 + K = (M+1)/2`
//!   unknowns (**exact asymptotic 2.0x compression** without automorphisms),
//! - **strictly weight-<=2 basis expressions** (`A_j = z_j`, `B_j = -z_0 - z_j`),
//! - **0.5 square roots per point** (no wasted tree rejections).
//!
//! Combined with exact zero-fill-in Sparse Wiedemann (`O(U^2) = O(p^(2/3))`),
//! weight-1 unit-hit tracking, and adaptive oversampling `max(8, ceil(U/10))`.

use super::cubic_fiber_cuberoot_ic::{
    build_pair_table, decompose_point_ordered, AffinePt, BasisExpr, FactorBase, FactorBaseMode,
    OfflinePhaseReport, OpLedger, OrdCurve, PointDecomp, PreparedCubeIc, SplitMix64,
};
use super::cubic_fiber_wiedemann::{solve_sparse_wiedemann, SparseSystem, WiedemannDiagnostics};
use std::collections::HashMap;
use std::time::Instant;

/// Compute arbitrary-slope secant companions `(P_a, P_b)` through `P_0 = (x0, y0)`
/// on `E: y^2 = x^3 + a x + b` along `Y - y0 = lambda * (X - x0)` such that
/// `P_0 + P_a + P_b = O` identically in `E(F_p)`.
///
/// The reduced quadratic after factoring out `(x - x0)` is:
/// `x^2 + (x0 - lambda^2) x + (x0^2 + lambda^2 x0 - 2 lambda y0 + a) = 0 (mod p)`.
pub fn secant_companions_slope(
    curve: &OrdCurve,
    x0: u64,
    y0: u64,
    lambda: u64,
    ops: &mut OpLedger,
) -> Option<(AffinePt, AffinePt)> {
    let f = curve.field();
    let lam = lambda % curve.p;
    let lam2 = f.sqr(lam, ops);
    let b1 = f.sub(x0, lam2, ops); // x0 - lam^2
    let x0_2 = f.sqr(x0, ops);
    let lam2_x0 = f.mul(lam2, x0, ops);
    let two_lam_y0 = {
        let ly = f.mul(lam, y0, ops);
        f.add(ly, ly, ops)
    };
    let c0 = f.add(f.sub(f.add(x0_2, lam2_x0, ops), two_lam_y0, ops), curve.a, ops);

    let b1_2 = f.sqr(b1, ops);
    let two_c0 = f.add(c0, c0, ops);
    let four_c0 = f.add(two_c0, two_c0, ops);
    let delta = f.sub(b1_2, four_c0, ops);
    if delta == 0 {
        return None;
    }
    let s = f.sqrt(delta, ops)?;
    let neg_b1 = f.neg(b1, ops);
    let xa = f.mul(f.add(neg_b1, s, ops), f.inv2, ops);
    let xb = f.mul(f.sub(neg_b1, s, ops), f.inv2, ops);
    if xa == x0 || xb == x0 || xa == xb {
        return None;
    }
    let ya = f.add(y0, f.mul(lam, f.sub(xa, x0, ops), ops), ops);
    let yb = f.add(y0, f.mul(lam, f.sub(xb, x0, ops), ops), ops);
    if ya == 0 || yb == 0 {
        return None;
    }
    Some((AffinePt::Pt(xa, ya), AffinePt::Pt(xb, yb)))
}

/// Build a Single-Hub Multi-Slope Weight-<=2 Secant Star factor base of exact
/// point count `target_m` (`U = (target_m + 1) / 2` for odd `target_m`).
pub fn build_secant_star_factor_base(
    curve: &OrdCurve,
    target_m: usize,
    seed: u64,
    ops: &mut OpLedger,
) -> FactorBase {
    let f = curve.field();
    let mut points = Vec::with_capacity(target_m);
    let mut exprs = Vec::with_capacity(target_m);
    let mut x_to_idx: HashMap<u64, usize> = HashMap::with_capacity(target_m * 2);
    let mut rng = SplitMix64::new(seed);

    let try_lift = |x: u64, ops: &mut OpLedger| -> Option<u64> {
        let x2 = f.sqr(x, ops);
        let x3 = f.mul(x2, x, ops);
        let ax = f.mul(curve.a, x, ops);
        let rhs = f.add(f.add(x3, ax, ops), curve.b, ops);
        if rhs == 0 {
            return None;
        }
        f.sqrt(rhs, ops)
    };

    // 1. Pick hub point P_0 = (x0, y0) with unknown z_0 = 0.
    let (x0, y0) = loop {
        let x = rng.next_range(curve.p);
        if let Some(y) = try_lift(x, ops) {
            if y != 0 {
                break (x, y);
            }
        }
        ops.rejected_candidates += 1;
    };
    points.push(AffinePt::Pt(x0, y0));
    exprs.push(BasisExpr::single(0));
    x_to_idx.insert(x0, 0);
    let mut num_unknowns = 1usize;
    let mut pairs_added = 0usize;

    // 2. Sweep slopes lambda = 0, 1, 2, ... radiating from P_0.
    let mut lambda = 0u64;
    while points.len() + 2 <= target_m && lambda < curve.p {
        if let Some((pa, pb)) = secant_companions_slope(curve, x0, y0, lambda, ops) {
            let (AffinePt::Pt(xa, _), AffinePt::Pt(xb, _)) = (pa, pb) else {
                unreachable!()
            };
            if !x_to_idx.contains_key(&xa) && !x_to_idx.contains_key(&xb) {
                let u_new = num_unknowns;
                num_unknowns += 1;

                let ia = points.len();
                points.push(pa);
                exprs.push(BasisExpr::single(u_new));
                x_to_idx.insert(xa, ia);

                let ib = points.len();
                points.push(pb);
                exprs.push(BasisExpr::neg_sum2(0, u_new));
                x_to_idx.insert(xb, ib);

                pairs_added += 1;
            } else {
                ops.rejected_candidates += 1;
            }
        } else {
            ops.rejected_candidates += 1;
        }
        lambda += 1;
    }

    // Top up 1 point if target_m was even.
    while points.len() < target_m {
        let x = rng.next_range(curve.p);
        if x_to_idx.contains_key(&x) {
            ops.rejected_candidates += 1;
            continue;
        }
        if let Some(y) = try_lift(x, ops) {
            if y != 0 {
                let idx = points.len();
                points.push(AffinePt::Pt(x, y));
                exprs.push(BasisExpr::single(num_unknowns));
                x_to_idx.insert(x, idx);
                num_unknowns += 1;
            }
        } else {
            ops.rejected_candidates += 1;
        }
    }

    FactorBase {
        mode: FactorBaseMode::CubicSecantTree, // tagged alongside tree; exact U/M records 2.0x star
        points,
        exprs,
        num_unknowns,
        full_fibers: pairs_added,
        full_trees: 1, // 1 hub star
        x_to_idx,
    }
}

fn expand_decomp_to_row(fb: &FactorBase, decomp: &PointDecomp, r: u64) -> Vec<(usize, u64)> {
    let mut terms: Vec<(usize, i128)> = Vec::with_capacity(9);
    for &(pt_idx, pt_sign) in &decomp.terms {
        let expr = &fb.exprs[pt_idx];
        for k in 0..expr.len {
            let col = expr.cols[k];
            let coeff = (pt_sign as i128) * (expr.coeffs[k] as i128);
            if let Some(entry) = terms.iter_mut().find(|(c, _)| *c == col) {
                entry.1 += coeff;
            } else {
                terms.push((col, coeff));
            }
        }
    }
    let rm = r as i128;
    let mut out = Vec::with_capacity(terms.len());
    for (col, val) in terms {
        let v = val.rem_euclid(rm) as u64;
        if v != 0 {
            out.push((col, v));
        }
    }
    out.sort_unstable_by_key(|&(c, _)| c);
    out
}

/// Adaptive oversampling formula `max(8, ceil(U / 10))` to achieve Round-1
/// Wiedemann convergence across all bit sizes.
#[inline]
pub fn adaptive_oversample(u_cols: usize) -> usize {
    u_cols.div_ceil(10).max(8)
}

/// Run the full offline phase of `CubicSecantStarIC` using zero-fill-in Sparse
/// Wiedemann (`O(U^2) = O(p^(2/3))`), weight-1 unit-hit tracking, and adaptive
/// oversampling.
pub fn prepare_secant_star_wiedemann(
    curve: &OrdCurve,
    target_m: usize,
    fb_seed: u64,
    probe_seed: u64,
    wiedemann_seed: u64,
) -> Result<(PreparedCubeIc, WiedemannDiagnostics), String> {
    curve.verify_ordinary_non_special()?;
    let t0 = Instant::now();

    let mut fb_ops = OpLedger::default();
    let fb = build_secant_star_factor_base(curve, target_m, fb_seed, &mut fb_ops);

    let mut table_ops = OpLedger::default();
    let table = build_pair_table(curve, &fb, &mut table_ops);

    let mut rel_ops = OpLedger::default();
    let mut la_ops = OpLedger::default();
    let u_cols = fb.num_unknowns;
    let oversample_rows = adaptive_oversample(u_cols);

    let mut col_rep = vec![usize::MAX; u_cols];
    for (i, expr) in fb.exprs.iter().enumerate() {
        if expr.len == 1 && expr.coeffs[0] == 1 && col_rep[expr.cols[0]] == usize::MAX {
            col_rep[expr.cols[0]] = i;
        }
    }
    if let Some(missing) = col_rep.iter().position(|&idx| idx == usize::MAX) {
        return Err(format!("missing unit representative for col {missing}"));
    }

    let mut sys = SparseSystem {
        num_cols: u_cols,
        rows: Vec::with_capacity(u_cols + oversample_rows + 16),
        rhs: Vec::with_capacity(u_cols + oversample_rows + 16),
        r: curve.order,
    };
    let mut unit_hits = vec![0usize; u_cols];
    let mut unit_uncovered = u_cols;

    let mut rng = SplitMix64::new(probe_seed);
    let mut probes_tried = 0u64;
    let max_probes = ((u_cols as u64).max(16)) * 256;
    let mut scan_order: Vec<usize> = Vec::with_capacity(fb.points.len());

    let collect_more = |target_rows: usize,
                        sys: &mut SparseSystem,
                        unit_hits: &mut [usize],
                        unit_uncovered: &mut usize,
                        probes_tried: &mut u64,
                        rng: &mut SplitMix64,
                        scan_order: &mut Vec<usize>,
                        rel_ops: &mut OpLedger| {
        while (sys.rows.len() < target_rows || *unit_uncovered > 0) && *probes_tried < max_probes {
            *probes_tried += 1;
            let u_val = 1 + rng.next_range(curve.order - 1);
            let r_pt = curve.scalar_mul(u_val, curve.g, rel_ops);

            scan_order.clear();
            let rot = (*probes_tried as usize) % fb.points.len().max(1);
            if *unit_uncovered > 0 {
                for offset in 0..fb.points.len() {
                    let idx = (rot + offset) % fb.points.len();
                    let expr = &fb.exprs[idx];
                    if expr.len == 1 && unit_hits[expr.cols[0]] == 0 {
                        scan_order.push(idx);
                    }
                }
                for offset in 0..fb.points.len() {
                    let idx = (rot + offset) % fb.points.len();
                    let expr = &fb.exprs[idx];
                    if !(expr.len == 1 && unit_hits[expr.cols[0]] == 0) {
                        scan_order.push(idx);
                    }
                }
            } else {
                let min_hit = unit_hits.iter().copied().min().unwrap_or(0);
                for offset in 0..fb.points.len() {
                    let idx = (rot + offset) % fb.points.len();
                    let expr = &fb.exprs[idx];
                    if expr.len == 1 && unit_hits[expr.cols[0]] <= min_hit {
                        scan_order.push(idx);
                    }
                }
                for offset in 0..fb.points.len() {
                    let idx = (rot + offset) % fb.points.len();
                    let expr = &fb.exprs[idx];
                    if !(expr.len == 1 && unit_hits[expr.cols[0]] <= min_hit) {
                        scan_order.push(idx);
                    }
                }
            }

            if let Some(decomp) =
                decompose_point_ordered(curve, &fb, &table, r_pt, scan_order, rel_ops)
            {
                let row = expand_decomp_to_row(&fb, &decomp, curve.order);
                if row.is_empty() {
                    rel_ops.rejected_rows += 1;
                    continue;
                }
                for &(pt_idx, _) in &decomp.terms {
                    let expr = &fb.exprs[pt_idx];
                    if expr.len == 1 {
                        let col = expr.cols[0];
                        if unit_hits[col] == 0 {
                            *unit_uncovered -= 1;
                        }
                        unit_hits[col] += 1;
                    }
                }
                sys.rows.push(row);
                sys.rhs.push(u_val);
            }
        }
    };

    collect_more(
        u_cols + oversample_rows,
        &mut sys,
        &mut unit_hits,
        &mut unit_uncovered,
        &mut probes_tried,
        &mut rng,
        &mut scan_order,
        &mut rel_ops,
    );

    let mut z_sol = None;
    let mut diag = WiedemannDiagnostics::default();
    for round in 0..8usize {
        diag.rounds = round + 1;
        if let Some((sol, attempts)) = solve_sparse_wiedemann(
            &sys,
            wiedemann_seed.wrapping_add((round as u64) * 997),
            3,
            &mut la_ops,
        ) {
            diag.total_attempts += attempts;
            let mut failed_cols = Vec::new();
            for (col, &pt_idx) in col_rep.iter().enumerate() {
                let pt = fb.points[pt_idx];
                let check = curve.scalar_mul(sol[col], curve.g, &mut la_ops);
                if check != pt {
                    failed_cols.push(col);
                }
            }
            if failed_cols.is_empty() {
                z_sol = Some(sol);
                break;
            }
            for col in failed_cols {
                if unit_hits[col] > 0 {
                    unit_hits[col] = 0;
                    unit_uncovered += 1;
                }
            }
        } else {
            diag.total_attempts += 3;
        }
        collect_more(
            sys.rows.len() + 4,
            &mut sys,
            &mut unit_hits,
            &mut unit_uncovered,
            &mut probes_tried,
            &mut rng,
            &mut scan_order,
            &mut rel_ops,
        );
    }

    let z_sol = z_sol.ok_or_else(|| {
        format!(
            "SecantStar Wiedemann failed to certify full-rank solution {}/{} after {} probes",
            sys.rows.len(),
            u_cols,
            probes_tried
        )
    })?;

    diag.final_rows = sys.rows.len();
    diag.final_nnz = sys.nnz();

    let fb_logs: Vec<u64> = fb
        .exprs
        .iter()
        .map(|expr| expr.eval_log(&z_sol, curve.order))
        .collect();

    let offline_report = OfflinePhaseReport {
        mode: FactorBaseMode::CubicSecantTree,
        m_points: fb.points.len(),
        u_unknowns: u_cols,
        full_fibers: fb.full_fibers,
        full_trees: 1,
        peak_table_entries: table.total_entries,
        probes_tried,
        relations_accepted: sys.rows.len() as u64,
        fb_build: fb_ops,
        pair_table: table_ops,
        rel_collect: rel_ops,
        linear_algebra: la_ops,
        wall_us: t0.elapsed().as_micros() as u64,
    };

    Ok((
        PreparedCubeIc {
            curve: curve.clone(),
            fb,
            table,
            fb_logs,
            offline_report,
        },
        diag,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::cubic_fiber_cuberoot_ic::{
        cube_root_target_m, eval_point, generate_ordinary_prime_curve,
    };

    #[test]
    fn test_arbitrary_slope_secant_exact_group_identity() {
        let curve = generate_ordinary_prime_curve(13, 2026122513);
        let mut ops = OpLedger::default();
        let AffinePt::Pt(x0, y0) = curve.g else {
            unreachable!()
        };
        let mut hits = 0usize;
        for lam in 0..40u64 {
            if let Some((pa, pb)) = secant_companions_slope(&curve, x0, y0, lam, &mut ops) {
                assert!(curve.is_on_curve(pa));
                assert!(curve.is_on_curve(pb));
                let s = curve.add(curve.add(curve.g, pa, &mut ops), pb, &mut ops);
                assert_eq!(s, AffinePt::Inf, "P0 + Pa + Pb must equal O for lam={lam}");
                hits += 1;
            }
        }
        assert!(hits >= 5, "expected multiple valid secant slopes, got {hits}");
    }

    #[test]
    fn test_secant_star_2x_compression_and_weight_le_2() {
        let curve = generate_ordinary_prime_curve(14, 2026122514);
        let mut ops = OpLedger::default();
        let fb = build_secant_star_factor_base(&curve, 41, 7777, &mut ops);
        assert_eq!(fb.points.len(), 41);
        assert_eq!(fb.num_unknowns, 21, "41 points must compress to 21 unknowns (~2.0x)");
        let hub = fb.points[0];
        for (i, expr) in fb.exprs.iter().enumerate() {
            assert!(expr.len <= 2, "point {i} exceeded basis weight 2");
        }
        for k in 0..20 {
            let pa = fb.points[1 + 2 * k];
            let pb = fb.points[2 + 2 * k];
            let s = curve.add(curve.add(hub, pa, &mut ops), pb, &mut ops);
            assert_eq!(s, AffinePt::Inf);
        }
    }

    #[test]
    fn test_secant_star_exhaustive_11bit_control() {
        let curve = generate_ordinary_prime_curve(11, 2026122011);
        let m = cube_root_target_m(curve.p, 1.5, 2) | 1; // odd M = 1 + 2K
        let (prep, diag) =
            prepare_secant_star_wiedemann(&curve, m, 111, 222, 333).expect("prepare star");
        assert_eq!(diag.rounds, 1);

        let mut ops = OpLedger::default();
        let mut cur = curve.g;
        for d in 1..curve.order {
            let AffinePt::Pt(qx, qy) = cur else {
                unreachable!()
            };
            let (rec, _, _) = eval_point(&prep, qx, qy, 50000 + d)
                .unwrap_or_else(|| panic!("eval_point failed at d={d}"));
            assert_eq!(rec, d);
            cur = curve.add(cur, curve.g, &mut ops);
        }
    }
}
