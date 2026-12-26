//! Solver 3: Non-Macaulay `(3, 2, 1)`-Weighted Cayley-Dixon Bézoutian Eliminant
//! (`Cayley-Dixon-4`) on the minimal-weight anchor triple `(R_3, R_0_tilde, R_2)`
//! with multi-point generic minor selection, single-pass row/column pivot tracking,
//! holdout-node interpolant verification, actual determinant-degree reporting, and
//! lossless 4-equation `ppw_gbm_core` fallback on degenerate/vanishing minors.

use std::collections::{BTreeMap, BTreeSet, HashMap};

use crate::f4_and_resultant::{
    extract_fp_solutions_from_gb, lift_witness_vector_to_fb_tuple, EliminationOutcome,
};
use crate::fp_curve::{
    addmod, cz_rational_roots, invmod, lagrange_interpolate, mulmod, negmod, submod, uni_eval,
    with_op_counting, VerifiedOrdinaryCurveFp,
};
use crate::ppw_gbm::ppw_gbm_core;
use crate::rr_pade_unified::{MultiMap, PrincipalPadeBase, RrPadeUnifiedSystem};

fn specialize_u2_biv(poly: &MultiMap, tau: u64, p: u64) -> BTreeMap<(u8, u8), u64> {
    let max_k = poly.keys().map(|e| e[2] as usize).max().unwrap_or(0);
    let mut pows = Vec::with_capacity(max_k + 1);
    pows.push(1u64);
    for _ in 0..max_k {
        pows.push(mulmod(*pows.last().unwrap(), tau, p));
    }
    let mut out: BTreeMap<(u8, u8), u64> = BTreeMap::new();
    for (&e, &c) in poly {
        let term = mulmod(c, pows[e[2] as usize], p);
        let key = (e[0], e[1]);
        let nv = addmod(out.get(&key).copied().unwrap_or(0), term, p);
        if nv == 0 {
            out.remove(&key);
        } else {
            out.insert(key, nv);
        }
    }
    out
}

#[allow(clippy::type_complexity)]
fn build_cayley_dixon_bivariate(
    g1: &BTreeMap<(u8, u8), u64>,
    g2: &BTreeMap<(u8, u8), u64>,
    g3: &BTreeMap<(u8, u8), u64>,
    p: u64,
) -> (Vec<(u8, u8)>, Vec<(u8, u8)>, Vec<Vec<u64>>) {
    let gs = [g1, g2, g3];
    let mut r1p: Vec<BTreeMap<(u8, u8, u8), u64>> = Vec::with_capacity(3);
    let mut r2p: Vec<BTreeMap<(u8, u8, u8), u64>> = Vec::with_capacity(3);

    for g in gs {
        let mut d1: BTreeMap<(u8, u8, u8), u64> = BTreeMap::new();
        let mut d2: BTreeMap<(u8, u8, u8), u64> = BTreeMap::new();
        for (&(a, b), &c) in g {
            for pu in 0..a {
                let k = (pu, b, a - 1 - pu);
                let nv = addmod(d1.get(&k).copied().unwrap_or(0), c, p);
                if nv == 0 {
                    d1.remove(&k);
                } else {
                    d1.insert(k, nv);
                }
            }
            for qv in 0..b {
                let k = (a, qv, b - 1 - qv);
                let nv = addmod(d2.get(&k).copied().unwrap_or(0), c, p);
                if nv == 0 {
                    d2.remove(&k);
                } else {
                    d2.insert(k, nv);
                }
            }
        }
        r1p.push(d1);
        r2p.push(d2);
    }

    let pairs = [(1usize, 2usize, true), (0, 2, false), (0, 1, true)];
    let mut cofs: Vec<BTreeMap<(u8, u8, u8), u64>> = Vec::with_capacity(3);
    for (i1, i2, pos) in pairs {
        let mut cf: BTreeMap<(u8, u8, u8), u64> = BTreeMap::new();
        for (&(a2, qv, rbv), &c2) in &r2p[i1] {
            for (&(a3, b3), &c3) in gs[i2] {
                let k = (qv, a2 + a3, rbv + b3);
                let prod = mulmod(c2, c3, p);
                let cur = cf.get(&k).copied().unwrap_or(0);
                let nv = if pos {
                    addmod(cur, prod, p)
                } else {
                    submod(cur, prod, p)
                };
                if nv == 0 {
                    cf.remove(&k);
                } else {
                    cf.insert(k, nv);
                }
            }
        }
        for (&(a2, qv, rbv), &c2) in &r2p[i2] {
            for (&(a3, b3), &c3) in gs[i1] {
                let k = (qv, a2 + a3, rbv + b3);
                let prod = mulmod(c2, c3, p);
                let cur = cf.get(&k).copied().unwrap_or(0);
                let nv = if pos {
                    submod(cur, prod, p)
                } else {
                    addmod(cur, prod, p)
                };
                if nv == 0 {
                    cf.remove(&k);
                } else {
                    cf.insert(k, nv);
                }
            }
        }
        cofs.push(cf);
    }

    let mut dixon: BTreeMap<((u8, u8), (u8, u8)), u64> = BTreeMap::new();
    let mut row_set: BTreeSet<(u8, u8)> = BTreeSet::new();
    let mut col_set: BTreeSet<(u8, u8)> = BTreeSet::new();

    for col in 0..3 {
        for (&(pu, bv, qbu), &c1) in &r1p[col] {
            for (&(qv, bu2, bv2), &cc) in &cofs[col] {
                let rk = (pu, bv + qv);
                let ck = (qbu + bu2, bv2);
                let prod = mulmod(c1, cc, p);
                let nv = addmod(dixon.get(&(rk, ck)).copied().unwrap_or(0), prod, p);
                if nv == 0 {
                    dixon.remove(&(rk, ck));
                } else {
                    dixon.insert((rk, ck), nv);
                }
            }
        }
    }
    for (&(rk, ck), &v) in &dixon {
        if v != 0 {
            row_set.insert(rk);
            col_set.insert(ck);
        }
    }
    let rows: Vec<(u8, u8)> = row_set.into_iter().collect();
    let cols: Vec<(u8, u8)> = col_set.into_iter().collect();
    let r_idx: HashMap<(u8, u8), usize> = rows
        .iter()
        .copied()
        .enumerate()
        .map(|(i, k)| (k, i))
        .collect();
    let c_idx: HashMap<(u8, u8), usize> = cols
        .iter()
        .copied()
        .enumerate()
        .map(|(i, k)| (k, i))
        .collect();
    let mut mat = vec![vec![0u64; cols.len()]; rows.len()];
    for ((rk, ck), v) in dixon {
        if v != 0 {
            mat[r_idx[&rk]][c_idx[&ck]] = v;
        }
    }
    (rows, cols, mat)
}

/// Single-pass Gaussian elimination tracking original row indices alongside pivot columns.
fn select_maximal_square_minor_single_pass(mat: &[Vec<u64>], p: u64) -> (Vec<usize>, Vec<usize>) {
    let r_len = mat.len();
    let c_len = mat.first().map(|r| r.len()).unwrap_or(0);
    let mut work: Vec<Vec<u64>> = mat.to_vec();
    let mut row_perm: Vec<usize> = (0..r_len).collect();
    let mut piv_cols = Vec::new();
    let mut r = 0usize;
    for c in 0..c_len {
        if let Some(piv) = (r..r_len).find(|&i| work[i][c] != 0) {
            work.swap(r, piv);
            row_perm.swap(r, piv);
            piv_cols.push(c);
            let iv = invmod(work[r][c], p);
            for j in c..c_len {
                work[r][j] = mulmod(work[r][j], iv, p);
            }
            let prow = work[r].clone();
            for (i, row) in work.iter_mut().enumerate() {
                if i != r && row[c] != 0 {
                    let f = row[c];
                    for (j, slot) in row.iter_mut().enumerate().skip(c) {
                        *slot = submod(*slot, mulmod(f, prow[j], p), p);
                    }
                }
            }
            r += 1;
        }
    }
    let mut sel_rows = row_perm[..piv_cols.len()].to_vec();
    sel_rows.sort_unstable();
    (sel_rows, piv_cols)
}

fn det_mod_p(mut mat: Vec<Vec<u64>>, p: u64) -> u64 {
    let n = mat.len();
    if n == 0 {
        return 1;
    }
    let mut det = 1u64;
    for c in 0..n {
        let Some(piv) = (c..n).find(|&i| mat[i][c] != 0) else {
            return 0;
        };
        if piv != c {
            mat.swap(c, piv);
            det = negmod(det, p);
        }
        let pv = mat[c][c];
        det = mulmod(det, pv, p);
        let iv = invmod(pv, p);
        for r in (c + 1)..n {
            if mat[r][c] != 0 {
                let factor = mulmod(mat[r][c], iv, p);
                for j in (c + 1)..n {
                    if mat[c][j] != 0 {
                        mat[r][j] = submod(mat[r][j], mulmod(factor, mat[c][j], p), p);
                    }
                }
            }
        }
    }
    det
}

fn eval_selected_minor_at_tau(
    r0t: &MultiMap,
    r2: &MultiMap,
    r3: &MultiMap,
    sel_row_labels: &[(u8, u8)],
    sel_col_labels: &[(u8, u8)],
    tau: u64,
    p: u64,
) -> u64 {
    let rk = sel_row_labels.len();
    let (rows_k, cols_k, mat_k) = build_cayley_dixon_bivariate(
        &specialize_u2_biv(r0t, tau, p),
        &specialize_u2_biv(r2, tau, p),
        &specialize_u2_biv(r3, tau, p),
        p,
    );
    let r_map: HashMap<(u8, u8), usize> = rows_k
        .into_iter()
        .enumerate()
        .map(|(i, lbl)| (lbl, i))
        .collect();
    let c_map: HashMap<(u8, u8), usize> = cols_k
        .into_iter()
        .enumerate()
        .map(|(j, lbl)| (lbl, j))
        .collect();
    let mut sub_mat = vec![vec![0u64; rk]; rk];
    for (ri, r_lbl) in sel_row_labels.iter().enumerate() {
        if let Some(&orig_r) = r_map.get(r_lbl) {
            for (ci, c_lbl) in sel_col_labels.iter().enumerate() {
                if let Some(&orig_c) = c_map.get(c_lbl) {
                    sub_mat[ri][ci] = mat_k[orig_r][orig_c];
                }
            }
        }
    }
    det_mod_p(sub_mat, p)
}

fn fallback_via_ppw_gbm_4eq(
    curve: &VerifiedOrdinaryCurveFp,
    base: &PrincipalPadeBase,
    sys: &RrPadeUnifiedSystem,
) -> (bool, u32, usize, usize, Vec<Vec<usize>>) {
    let (inc, w_max, pivs, spolys, gb) = ppw_gbm_core(
        &sys.remainders_asc,
        &sys.pole_deficit_weights,
        sys.n_vars,
        curve.p,
    );
    let mut tuples = Vec::new();
    if !inc {
        for sol in extract_fp_solutions_from_gb(&gb, &sys.pole_deficit_weights, sys.n_vars, curve.p)
        {
            if let Some(t) = lift_witness_vector_to_fb_tuple(curve, base, sys, &sol) {
                if !tuples.contains(&t) {
                    tuples.push(t);
                }
            }
        }
    }
    tuples.sort();
    (inc, w_max, pivs, spolys, tuples)
}

/// Non-Macaulay `(3, 2, 1)`-weighted Cayley-Dixon Bézoutian eliminant on `(R_3, R_0_tilde, R_2)`.
pub fn cayley_dixon_m4_solve(
    curve: &VerifiedOrdinaryCurveFp,
    base: &PrincipalPadeBase,
    sys: &RrPadeUnifiedSystem,
) -> EliminationOutcome {
    assert_eq!(sys.arity_m, 4);
    let p = curve.p;
    let ((inconsistent, actual_deg, minor_rk, nodes, tuples), counts) = with_op_counting(|| {
        let r0t = &sys.remainders_asc[0];
        let r2 = &sys.remainders_asc[2];
        let r3 = &sys.remainders_asc[3];
        let w_sum = (sys.weighted_degrees_asc[0]
            + sys.weighted_degrees_asc[2]
            + sys.weighted_degrees_asc[3])
            .saturating_sub(5);

        // Probe 5 distinct specialization points and retain the minor achieving maximal generic rank.
        let mut probe_taus = Vec::with_capacity(5);
        for raw_tau in [1u64, 2, 3, 5, 17, 23, 29] {
            let t = raw_tau % p;
            if !probe_taus.contains(&t) {
                probe_taus.push(t);
            }
            if probe_taus.len() == 5 {
                break;
            }
        }

        let mut best_rk = 0usize;
        let mut sel_row_labels: Vec<(u8, u8)> = Vec::new();
        let mut sel_col_labels: Vec<(u8, u8)> = Vec::new();
        for &tau_p in &probe_taus {
            let (rows_p, cols_p, mat_p) = build_cayley_dixon_bivariate(
                &specialize_u2_biv(r0t, tau_p, p),
                &specialize_u2_biv(r2, tau_p, p),
                &specialize_u2_biv(r3, tau_p, p),
                p,
            );
            let (sr, sc) = select_maximal_square_minor_single_pass(&mat_p, p);
            if sr.len() > best_rk {
                best_rk = sr.len();
                sel_row_labels = sr.iter().map(|&i| rows_p[i]).collect();
                sel_col_labels = sc.iter().map(|&j| cols_p[j]).collect();
            }
        }

        if best_rk == 0 {
            return fallback_via_ppw_gbm_4eq(curve, base, sys);
        }

        let sum_r_wt: u32 = sel_row_labels
            .iter()
            .map(|&(i, j)| 3 * (i as u32) + 2 * (j as u32))
            .sum();
        let sum_c_wt: u32 = sel_col_labels
            .iter()
            .map(|&(i, j)| 3 * (i as u32) + 2 * (j as u32))
            .sum();
        let det_deg_bound = ((best_rk as u32) * w_sum).saturating_sub(sum_r_wt + sum_c_wt);
        let num_nodes = (det_deg_bound as usize) + 1;
        if num_nodes + 1 >= (p as usize) {
            return fallback_via_ppw_gbm_4eq(curve, base, sys);
        }

        let mut xs = Vec::with_capacity(num_nodes);
        let mut ys = Vec::with_capacity(num_nodes);
        for k in 0..num_nodes {
            let tau = (k as u64 + 1) % p;
            let det_v =
                eval_selected_minor_at_tau(r0t, r2, r3, &sel_row_labels, &sel_col_labels, tau, p);
            xs.push(tau);
            ys.push(det_v);
        }

        let elim_u2 = lagrange_interpolate(&xs, &ys, p);
        let holdout_tau = (num_nodes as u64 + 1) % p;
        let holdout_det = eval_selected_minor_at_tau(
            r0t,
            r2,
            r3,
            &sel_row_labels,
            &sel_col_labels,
            holdout_tau,
            p,
        );

        // Guard against identically vanishing minor determinant or degree-bound mismatch:
        if elim_u2.is_empty() || uni_eval(&elim_u2, holdout_tau, p) != holdout_det {
            return fallback_via_ppw_gbm_4eq(curve, base, sys);
        }

        let actual_deg = elim_u2.len().saturating_sub(1) as u32;
        let cand_u2_roots = cz_rational_roots(&elim_u2, p);

        let mut tuples = Vec::new();
        for u2_star in cand_u2_roots {
            let mut biv_maps = Vec::with_capacity(4);
            for eq in &sys.remainders_asc {
                let bmap = specialize_u2_biv(eq, u2_star, p);
                let mut mm = MultiMap::new();
                for ((i, j), c) in bmap {
                    mm.insert([i, j, 0, 0], c);
                }
                biv_maps.push(mm);
            }
            let (inc, _, _, _, gb2) = ppw_gbm_core(&biv_maps, &[3, 2], 2, p);
            if !inc {
                for sol2 in extract_fp_solutions_from_gb(&gb2, &[3, 2], 2, p) {
                    let w_full = [sol2[0], sol2[1], u2_star];
                    if let Some(t) = lift_witness_vector_to_fb_tuple(curve, base, sys, &w_full) {
                        if !tuples.contains(&t) {
                            tuples.push(t);
                        }
                    }
                }
            }
        }
        tuples.sort();
        (
            tuples.is_empty(),
            actual_deg,
            best_rk,
            num_nodes + 1,
            tuples,
        )
    });

    EliminationOutcome {
        solver_name: "Cayley-Dixon-4",
        inconsistent,
        max_degree_metric: actual_deg,
        max_cols_or_pivots: minor_rk,
        steps_or_nodes: nodes,
        fb_witness_tuples: tuples,
        op_counts: counts,
    }
}
