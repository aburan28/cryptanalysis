//! Zero-Fill-In Sparse Wiedemann (`O(U^2) = O(p^(2/3))`) Linear Algebra Backend
//! for `CubicFiberIC` and `CubicSecantTreeIC`.
//!
//! Replaces the incremental dense echelon solver in
//! [`super::cubic_fiber_cuberoot_ic`] with an exact matrix-free Wiedemann /
//! Berlekamp–Massey solver over `F_r` applied to the normal operator
//! `B(v) = A^T (D (A v))`, where `A` is a sparse `R x U` relation matrix
//! (`R = U + oversample`, zero dense elimination, zero fill-in) and `D` is a
//! deterministic nonzero diagonal preconditioner.
//!
//! Every `F_r` multiplication in sparse matvecs, inner products, Berlekamp–Massey,
//! Fermat inversions, and solution reconstruction is counted once in
//! [`OpLedger::la_muls`] (`la_invs` is recorded separately for diagnostics and
//! never added to `la_muls`, avoiding double-counting).

use super::cubic_fiber_cuberoot_ic::{
    build_factor_base, build_pair_table, decompose_point_ordered, FactorBase, FactorBaseMode,
    OfflinePhaseReport, OpLedger, OrdCurve, PointDecomp, PreparedCubeIc, SplitMix64,
};
use std::time::Instant;

// ============================================================================
// Counted F_r Modular Helpers (Overflow-Safe)
// ============================================================================

#[inline]
fn add_r(a: u64, b: u64, r: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    let rm = r as u128;
    if s >= rm {
        (s - rm) as u64
    } else {
        s as u64
    }
}

#[inline]
fn sub_r(a: u64, b: u64, r: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        r - (b - a)
    }
}

#[inline]
fn mul_r(a: u64, b: u64, r: u64, ops: &mut OpLedger) -> u64 {
    ops.la_muls += 1;
    ((a as u128 * b as u128) % (r as u128)) as u64
}

fn pow_r(mut base: u64, mut exp: u64, r: u64, ops: &mut OpLedger) -> u64 {
    let mut acc = 1u64;
    base %= r;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mul_r(acc, base, r, ops);
        }
        exp >>= 1;
        if exp > 0 {
            base = mul_r(base, base, r, ops);
        }
    }
    acc
}

/// Fermat inverse mod prime `r >= 2`. Charges the actual `pow_r` multiplications
/// to `ops.la_muls` and records the call count in `ops.la_invs` (never summed
/// with `la_muls`).
fn inv_r(a: u64, r: u64, ops: &mut OpLedger) -> Option<u64> {
    if r < 2 {
        return None;
    }
    let a = a % r;
    if a == 0 {
        return None;
    }
    ops.la_invs += 1;
    if r == 2 {
        return Some(1);
    }
    Some(pow_r(a, r - 2, r, ops))
}

// ============================================================================
// Sparse CSR Matrix & Matrix-Free Normal Operator B(v) = A^T D A v
// ============================================================================

#[derive(Clone, Debug)]
pub struct SparseSystem {
    pub num_cols: usize,
    pub rows: Vec<Vec<(usize, u64)>>,
    pub rhs: Vec<u64>,
    pub r: u64,
}

impl SparseSystem {
    pub fn nnz(&self) -> usize {
        self.rows.iter().map(Vec::len).sum()
    }

    /// Compute `y = A * v (mod r)`.
    fn matvec(&self, v: &[u64], ops: &mut OpLedger) -> Vec<u64> {
        let mut out = vec![0u64; self.rows.len()];
        for (i, row) in self.rows.iter().enumerate() {
            let mut acc = 0u64;
            for &(col, val) in row {
                let prod = mul_r(val, v[col], self.r, ops);
                acc = add_r(acc, prod, self.r);
            }
            out[i] = acc;
        }
        out
    }

    /// Compute `out = A^T * (diag * u) (mod r)`.
    fn matvec_t_diag(&self, u: &[u64], diag: &[u64], ops: &mut OpLedger) -> Vec<u64> {
        let mut out = vec![0u64; self.num_cols];
        for (i, row) in self.rows.iter().enumerate() {
            if u[i] == 0 {
                continue;
            }
            let du = mul_r(diag[i], u[i], self.r, ops);
            for &(col, val) in row {
                let prod = mul_r(val, du, self.r, ops);
                out[col] = add_r(out[col], prod, self.r);
            }
        }
        out
    }

    /// Matrix-free application `B(v) = A^T * (diag * (A * v)) (mod r)`.
    fn apply_normal(&self, v: &[u64], diag: &[u64], ops: &mut OpLedger) -> Vec<u64> {
        let av = self.matvec(v, ops);
        self.matvec_t_diag(&av, diag, ops)
    }

    /// Verify `A * z == rhs (mod r)` exactly.
    pub fn verify_solution(&self, z: &[u64], ops: &mut OpLedger) -> bool {
        if z.len() != self.num_cols {
            return false;
        }
        let az = self.matvec(z, ops);
        az == self.rhs
    }
}

/// Exact Berlekamp–Massey over prime field `F_r` (`r >= 2`).
///
/// Given sequence `s[0..n]`, returns `Some(C)` where `C = [1, c_1, ..., c_L]`
/// has minimal degree `L` such that `sum_{j=0..=L} C[j] * s[k - j] == 0 (mod r)`
/// for all `L <= k < n`. Returns `None` if `r < 2` or an invalid zero inverse occurs.
pub fn berlekamp_massey_fp(s: &[u64], r: u64, ops: &mut OpLedger) -> Option<Vec<u64>> {
    if r < 2 {
        return None;
    }
    let mut c: Vec<u64> = vec![1];
    let mut b: Vec<u64> = vec![1];
    let mut l: usize = 0;
    let mut m: usize = 1;
    let mut bv: u64 = 1;

    for n in 0..s.len() {
        let mut d = s[n] % r;
        for i in 1..=l {
            if c[i] != 0 && s[n - i] != 0 {
                let prod = mul_r(c[i], s[n - i], r, ops);
                d = add_r(d, prod, r);
            }
        }
        if d == 0 {
            m += 1;
        } else {
            let inv_bv = inv_r(bv, r, ops)?;
            let coef = mul_r(d, inv_bv, r, ops);
            let old_c = c.clone();
            if c.len() < b.len() + m {
                c.resize(b.len() + m, 0);
            }
            for (i, &bi) in b.iter().enumerate() {
                if bi != 0 {
                    let prod = mul_r(coef, bi, r, ops);
                    c[i + m] = sub_r(c[i + m], prod, r);
                }
            }
            if 2 * l <= n {
                l = n + 1 - l;
                b = old_c;
                bv = d;
                m = 1;
            } else {
                m += 1;
            }
        }
    }
    c.truncate(l + 1);
    Some(c)
}

/// Solve sparse consistent full-column-rank system `A * z = rhs (mod r)` via
/// exact zero-fill-in Sparse Wiedemann (`B = A^T D A`) over `F_r`.
///
/// Returns `Some((z, attempts_used))` on success, or `None` if `r < 2`,
/// underdetermined, or no valid solution is found within `max_retries`.
pub fn solve_sparse_wiedemann(
    sys: &SparseSystem,
    seed: u64,
    max_retries: usize,
    ops: &mut OpLedger,
) -> Option<(Vec<u64>, usize)> {
    let u = sys.num_cols;
    let r = sys.r;
    if r < 2 {
        return None;
    }
    if u == 0 {
        return Some((Vec::new(), 0));
    }
    if sys.rows.len() < u {
        return None;
    }

    let mut rng = SplitMix64::new(seed);
    for attempt in 1..=max_retries {
        let diag: Vec<u64> = (0..sys.rows.len())
            .map(|_| 1 + rng.next_range(r - 1))
            .collect();
        let w: Vec<u64> = (0..u).map(|_| rng.next_range(r)).collect();

        let y = sys.matvec_t_diag(&sys.rhs, &diag, ops);

        let seq_len = 2 * u;
        let mut seq = Vec::with_capacity(seq_len);
        let mut cur = y.clone();
        for k in 0..seq_len {
            let mut dot = 0u64;
            for j in 0..u {
                let prod = mul_r(w[j], cur[j], r, ops);
                dot = add_r(dot, prod, r);
            }
            seq.push(dot);
            if k + 1 < seq_len {
                cur = sys.apply_normal(&cur, &diag, ops);
            }
        }

        let Some(c) = berlekamp_massey_fp(&seq, r, ops) else {
            continue;
        };
        let deg = c.len() - 1;
        if deg == 0 {
            let zero = vec![0u64; u];
            if sys.verify_solution(&zero, ops) {
                return Some((zero, attempt));
            }
            continue;
        }
        let c_last = c[deg];
        let Some(inv_c_last) = inv_r(c_last, r, ops) else {
            continue;
        };
        let neg_inv = if inv_c_last == 0 { 0 } else { r - inv_c_last };

        let mut z = vec![0u64; u];
        let mut v = y;
        for k in 0..deg {
            let coeff = c[deg - 1 - k];
            if coeff != 0 {
                for j in 0..u {
                    let prod = mul_r(coeff, v[j], r, ops);
                    z[j] = add_r(z[j], prod, r);
                }
            }
            if k + 1 < deg {
                v = sys.apply_normal(&v, &diag, ops);
            }
        }
        for val in &mut z {
            *val = mul_r(*val, neg_inv, r, ops);
        }

        if sys.verify_solution(&z, ops) {
            return Some((z, attempt));
        }
    }
    None
}

// ============================================================================
// Zero-Dense-Elimination Cube-Root IC Pipeline Using Sparse Wiedemann
// ============================================================================

/// Expand a `PointDecomp` (<= 3 points, each with <= 3 basis terms, so <= 9 terms)
/// into a sorted sparse row over `F_r` using a small stack accumulator (no HashMap).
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

/// Diagnostic telemetry from a Sparse Wiedemann offline solve.
#[derive(Clone, Copy, Debug, Default)]
pub struct WiedemannDiagnostics {
    pub rounds: usize,
    pub total_attempts: usize,
    pub final_rows: usize,
    pub final_nnz: usize,
}

/// Run the full offline phase of `CubicFiberIC` / `CubicSecantTreeIC` /
/// `StandardCube3IC` using **zero-fill-in Sparse Wiedemann (`O(U^2)`)**.
///
/// Fixes the coupled-fiber coverage blind spot by tracking **unit-representative
/// column hits** (`unit_hits[col]`, incremented only when a weight-1 unit point
/// `expr.len == 1` is hit) and prioritizing unit points for any uncovered or
/// kernel-failing column.
pub fn prepare_cube_ic_wiedemann(
    curve: &OrdCurve,
    mode: FactorBaseMode,
    target_m: usize,
    oversample_rows: usize,
    fb_seed: u64,
    probe_seed: u64,
    wiedemann_seed: u64,
) -> Result<(PreparedCubeIc, WiedemannDiagnostics), String> {
    curve.verify_ordinary_non_special()?;
    let t0 = Instant::now();

    let mut fb_ops = OpLedger::default();
    let fb = build_factor_base(curve, mode, target_m, fb_seed, &mut fb_ops);

    let mut table_ops = OpLedger::default();
    let table = build_pair_table(curve, &fb, &mut table_ops);

    let mut rel_ops = OpLedger::default();
    let mut la_ops = OpLedger::default();
    let u_cols = fb.num_unknowns;

    let mut col_rep = vec![usize::MAX; u_cols];
    for (i, expr) in fb.exprs.iter().enumerate() {
        if expr.len == 1 && expr.coeffs[0] == 1 && col_rep[expr.cols[0]] == usize::MAX {
            col_rep[expr.cols[0]] = i;
        }
    }
    if let Some(missing) = col_rep.iter().position(|&idx| idx == usize::MAX) {
        return Err(format!(
            "factor base missing unit representative for unknown column {missing}"
        ));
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
                // Tier 1: weight-1 unit representatives of uncovered columns ONLY!
                // This breaks coupled-fiber 1D kernels (e.g., P2 = -z0 - z1 alone).
                for offset in 0..fb.points.len() {
                    let idx = (rot + offset) % fb.points.len();
                    let expr = &fb.exprs[idx];
                    if expr.len == 1 && unit_hits[expr.cols[0]] == 0 {
                        scan_order.push(idx);
                    }
                }
                // Tier 2: all remaining points.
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
                // Record unit-representative hits (only weight-1 points mark a column unit-covered).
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
            // Kernel support detected: reset unit_hits on failing columns so
            // collect_more immediately targets their weight-1 unit representatives.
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
            "Sparse Wiedemann failed to certify full-rank solution {}/{} after {} probes",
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
        mode,
        m_points: fb.points.len(),
        u_unknowns: u_cols,
        full_fibers: fb.full_fibers,
        full_trees: fb.full_trees,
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

// ============================================================================
// Unit Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::cubic_fiber_cuberoot_ic::{
        cube_root_target_m, eval_point, generate_ordinary_prime_curve, AffinePt,
    };
    use std::collections::HashMap;

    #[test]
    fn test_berlekamp_massey_fibonacci_mod_prime() {
        let r = 10007u64;
        let mut s = vec![1u64, 1];
        for i in 2..12 {
            s.push((s[i - 1] + s[i - 2]) % r);
        }
        let mut ops = OpLedger::default();
        let c = berlekamp_massey_fp(&s, r, &mut ops).expect("BM");
        assert_eq!(c, vec![1, r - 1, r - 1]);
    }

    #[test]
    fn test_sparse_wiedemann_random_overdetermined_system() {
        let r = 65521u64;
        let u = 25usize;
        let n_rows = 33usize;
        let mut rng = SplitMix64::new(2026122199);
        let truth: Vec<u64> = (0..u).map(|_| rng.next_range(r)).collect();

        let mut rows = Vec::with_capacity(n_rows);
        let mut rhs = Vec::with_capacity(n_rows);
        for i in 0..n_rows {
            let mut map: HashMap<usize, u64> = HashMap::new();
            if i < u {
                map.insert(i, 1 + rng.next_range(r - 1));
            }
            for _ in 0..3 {
                let col = (rng.next_u64() as usize) % u;
                let val = 1 + rng.next_range(r - 1);
                let e = map.entry(col).or_insert(0);
                *e = (*e + val) % r;
            }
            let mut row: Vec<(usize, u64)> = map.into_iter().filter(|&(_, v)| v != 0).collect();
            row.sort_unstable_by_key(|&(c, _)| c);
            let mut b = 0u64;
            for &(c, v) in &row {
                b = ((b as u128 + (v as u128) * (truth[c] as u128)) % r as u128) as u64;
            }
            rows.push(row);
            rhs.push(b);
        }

        let sys = SparseSystem {
            num_cols: u,
            rows,
            rhs,
            r,
        };
        let mut ops = OpLedger::default();
        let (sol, attempts) =
            solve_sparse_wiedemann(&sys, 123456, 4, &mut ops).expect("Wiedemann solve");
        assert_eq!(sol, truth);
        assert!(attempts >= 1);
        assert!(ops.la_muls > 0);
    }

    #[test]
    fn test_sparse_wiedemann_singular_and_zero_rhs() {
        let r = 10007u64;
        // 1. Inconsistent singular system (rows identical, different rhs) must return None.
        let bad_sys = SparseSystem {
            num_cols: 2,
            rows: vec![vec![(0, 1), (1, 1)], vec![(0, 1), (1, 1)]],
            rhs: vec![5, 7],
            r,
        };
        let mut ops = OpLedger::default();
        assert!(solve_sparse_wiedemann(&bad_sys, 42, 3, &mut ops).is_none());

        // 2. Zero-RHS system (deg == 0 path) must return zero vector.
        let zero_sys = SparseSystem {
            num_cols: 3,
            rows: vec![vec![(0, 1)], vec![(1, 2)], vec![(2, 3)]],
            rhs: vec![0, 0, 0],
            r,
        };
        let (sol, _) = solve_sparse_wiedemann(&zero_sys, 42, 3, &mut ops).expect("zero rhs");
        assert_eq!(sol, vec![0, 0, 0]);

        // 3. Invalid modulus r < 2 must return None without panicking.
        let invalid = SparseSystem {
            num_cols: 1,
            rows: vec![vec![(0, 1)]],
            rhs: vec![1],
            r: 1,
        };
        assert!(solve_sparse_wiedemann(&invalid, 42, 2, &mut ops).is_none());
    }

    #[test]
    fn test_prepare_cube_ic_wiedemann_all_three_modes() {
        let curve = generate_ordinary_prime_curve(14, 2026122114);
        let m = cube_root_target_m(curve.p, 2.0, 3);
        let m7 = cube_root_target_m(curve.p, 2.0, 7);

        let (p_fiber, df) =
            prepare_cube_ic_wiedemann(&curve, FactorBaseMode::CubicFiber, m, 8, 11, 21, 31)
                .expect("Wiedemann CubicFiberIC");
        let (p_tree, dt) =
            prepare_cube_ic_wiedemann(&curve, FactorBaseMode::CubicSecantTree, m7, 8, 12, 22, 32)
                .expect("Wiedemann CubicSecantTreeIC");
        let (p_std, ds) =
            prepare_cube_ic_wiedemann(&curve, FactorBaseMode::Standard, m, 8, 13, 23, 33)
                .expect("Wiedemann StandardCube3IC");
        assert!(df.rounds >= 1 && dt.rounds >= 1 && ds.rounds >= 1);

        let mut ops = OpLedger::default();
        let mut rng = SplitMix64::new(999111);
        for t in 0..6u64 {
            let d = 1 + rng.next_range(curve.order - 1);
            let AffinePt::Pt(qx, qy) = curve.scalar_mul(d, curve.g, &mut ops) else {
                unreachable!()
            };
            assert_eq!(eval_point(&p_fiber, qx, qy, 500 + t).unwrap().0, d);
            assert_eq!(eval_point(&p_tree, qx, qy, 600 + t).unwrap().0, d);
            assert_eq!(eval_point(&p_std, qx, qy, 700 + t).unwrap().0, d);
        }
    }
}
