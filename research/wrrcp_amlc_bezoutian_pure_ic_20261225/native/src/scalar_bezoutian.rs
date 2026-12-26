//! One-Shot `m`-Equation Flag-Telescoped Scalar Cayley-Dixon Bezoutian Operator (`m in {3, 4}`),
//! Unexpanded `O_m(B^1)` Straight-Line Black-Box Circuit (`eval_unexpanded_bezoutian_blackbox` &
//! `eval_unexpanded_bezoutian_batch_subproduct`), and Calibrated `B^(1+o(1))` Low-Rank Bezoutian
//! Positive Control (`run_lowrank_bezoutian_positive_control`).

use std::collections::{BTreeMap, BTreeSet};

use crate::f4_and_resultant::{lift_witness_vector_to_fb_tuple, EliminationOutcome};
use crate::fp_curve::{
    addmod, invmod, mulmod, negmod, submod, uni_divrem, uni_mul, uni_sub, uni_taylor_shift,
    uni_trim, with_op_counting, FieldOpCounts, UniPoly, VerifiedOrdinaryCurveFp,
};
use crate::ppw_gbm::ppw_gbm_solve;
use crate::rr_pade_unified::{Mono, MultiMap, PrincipalPadeBase, RrPadeUnifiedSystem};
use crate::subproduct_tree::PolyProductTree;

/// Bi-monomial `(w_exp, w_bar_exp)` for telescoped difference polynomials.
type BiMono = (Mono, Mono);
type BiPoly = BTreeMap<BiMono, u64>;

fn bipoly_add(a: &BiPoly, b: &BiPoly, p: u64) -> BiPoly {
    let mut out = a.clone();
    for (&k, &bv) in b {
        let nv = match out.get(&k) {
            Some(&av) => addmod(av, bv, p),
            None => bv % p,
        };
        if nv == 0 {
            out.remove(&k);
        } else {
            out.insert(k, nv);
        }
    }
    out
}

fn bipoly_sub(a: &BiPoly, b: &BiPoly, p: u64) -> BiPoly {
    let mut out = a.clone();
    for (&k, &bv) in b {
        let nv = match out.get(&k) {
            Some(&av) => submod(av, bv, p),
            None => negmod(bv, p),
        };
        if nv == 0 {
            out.remove(&k);
        } else {
            out.insert(k, nv);
        }
    }
    out
}

fn bipoly_mul(a: &BiPoly, b: &BiPoly, p: u64) -> BiPoly {
    if a.is_empty() || b.is_empty() {
        return BiPoly::new();
    }
    let mut out = BiPoly::new();
    for (&(wa, ba), &ca) in a {
        for (&(wb, bb), &cb) in b {
            let k = (
                [wa[0] + wb[0], wa[1] + wb[1], wa[2] + wb[2], wa[3] + wb[3]],
                [ba[0] + bb[0], ba[1] + bb[1], ba[2] + bb[2], ba[3] + bb[3]],
            );
            let prod = mulmod(ca, cb, p);
            let nv = match out.get(&k) {
                Some(&cur) => addmod(cur, prod, p),
                None => prod,
            };
            if nv == 0 {
                out.remove(&k);
            } else {
                out.insert(k, nv);
            }
        }
    }
    out
}

/// Exact row-telescoped difference quotient:
/// `(f(wbar_0..r-1, w_r, w_{r+1..n-1}) - f(wbar_0..r-1, wbar_r, w_{r+1..n-1})) / (w_r - wbar_r)`.
fn telescoped_row_diff_quotient(f: &MultiMap, r_axis: usize, n_vars: usize) -> BiPoly {
    let mut out = BiPoly::new();
    for (&exp, &coeff) in f {
        let er = exp[r_axis];
        if er == 0 || coeff == 0 {
            continue;
        }
        // Prefix `< r_axis` goes to `w_bar`; suffix `> r_axis` goes to `w`;
        // `(w_r^er - wbar_r^er) / (w_r - wbar_r) = sum_{k=0}^{er - 1} w_r^k * wbar_r^(er - 1 - k)`.
        let mut base_w = [0u8; 4];
        let mut base_b = [0u8; 4];
        base_b[..r_axis].copy_from_slice(&exp[..r_axis]);
        base_w[(r_axis + 1)..n_vars].copy_from_slice(&exp[(r_axis + 1)..n_vars]);
        for k in 0..er {
            let mut wk = base_w;
            let mut bk = base_b;
            wk[r_axis] = k;
            bk[r_axis] = er - 1 - k;
            out.insert((wk, bk), coeff);
        }
    }
    out
}

fn bottom_row_wbar(f: &MultiMap, n_vars: usize) -> BiPoly {
    let mut out = BiPoly::new();
    for (&exp, &coeff) in f {
        if coeff != 0 {
            let mut bk = [0u8; 4];
            bk[..n_vars].copy_from_slice(&exp[..n_vars]);
            out.insert(([0u8; 4], bk), coeff);
        }
    }
    out
}

fn det3_bipoly(m: &[[BiPoly; 3]; 3], p: u64) -> BiPoly {
    let m11_22 = bipoly_sub(
        &bipoly_mul(&m[1][1], &m[2][2], p),
        &bipoly_mul(&m[1][2], &m[2][1], p),
        p,
    );
    let m10_22 = bipoly_sub(
        &bipoly_mul(&m[1][0], &m[2][2], p),
        &bipoly_mul(&m[1][2], &m[2][0], p),
        p,
    );
    let m10_21 = bipoly_sub(
        &bipoly_mul(&m[1][0], &m[2][1], p),
        &bipoly_mul(&m[1][1], &m[2][0], p),
        p,
    );
    let t0 = bipoly_mul(&m[0][0], &m11_22, p);
    let t1 = bipoly_mul(&m[0][1], &m10_22, p);
    let t2 = bipoly_mul(&m[0][2], &m10_21, p);
    bipoly_add(&bipoly_sub(&t0, &t1, p), &t2, p)
}

fn det4_bipoly(m: &[[BiPoly; 4]; 4], p: u64) -> BiPoly {
    let mut acc = BiPoly::new();
    for col0 in 0..4 {
        if m[0][col0].is_empty() {
            continue;
        }
        let sub: [[BiPoly; 3]; 3] = std::array::from_fn(|r| {
            let mut c_idx = 0usize;
            let mut row_arr = [BiPoly::new(), BiPoly::new(), BiPoly::new()];
            for c in 0..4 {
                if c != col0 {
                    row_arr[c_idx] = m[r + 1][c].clone();
                    c_idx += 1;
                }
            }
            row_arr
        });
        let minor = det3_bipoly(&sub, p);
        let term = bipoly_mul(&m[0][col0], &minor, p);
        if col0 % 2 == 0 {
            acc = bipoly_add(&acc, &term, p);
        } else {
            acc = bipoly_sub(&acc, &term, p);
        }
    }
    acc
}

#[derive(Clone, Debug)]
pub struct ScalarBezoutianMatrix {
    pub row_monos: Vec<Mono>,
    pub col_monos: Vec<Mono>,
    pub matrix: Vec<Vec<u64>>,
}

pub fn build_scalar_bezoutian_matrix(sys: &RrPadeUnifiedSystem, p: u64) -> ScalarBezoutianMatrix {
    let m = sys.arity_m;
    let n_vars = sys.n_vars;
    let delta = match m {
        3 => {
            let mat: [[BiPoly; 3]; 3] = [
                std::array::from_fn(|c| {
                    telescoped_row_diff_quotient(&sys.remainders_asc[c], 0, n_vars)
                }),
                std::array::from_fn(|c| {
                    telescoped_row_diff_quotient(&sys.remainders_asc[c], 1, n_vars)
                }),
                std::array::from_fn(|c| bottom_row_wbar(&sys.remainders_asc[c], n_vars)),
            ];
            det3_bipoly(&mat, p)
        }
        4 => {
            let mat: [[BiPoly; 4]; 4] = [
                std::array::from_fn(|c| {
                    telescoped_row_diff_quotient(&sys.remainders_asc[c], 0, n_vars)
                }),
                std::array::from_fn(|c| {
                    telescoped_row_diff_quotient(&sys.remainders_asc[c], 1, n_vars)
                }),
                std::array::from_fn(|c| {
                    telescoped_row_diff_quotient(&sys.remainders_asc[c], 2, n_vars)
                }),
                std::array::from_fn(|c| bottom_row_wbar(&sys.remainders_asc[c], n_vars)),
            ];
            det4_bipoly(&mat, p)
        }
        _ => panic!("build_scalar_bezoutian_matrix supports m in {{3, 4}}"),
    };

    let mut r_set = BTreeSet::new();
    let mut c_set = BTreeSet::new();
    c_set.insert([0u8; 4]);
    for v in 0..n_vars {
        let mut mv = [0u8; 4];
        mv[v] = 1;
        c_set.insert(mv);
    }
    for &(rm, cm) in delta.keys() {
        r_set.insert(rm);
        c_set.insert(cm);
    }
    let row_monos: Vec<Mono> = r_set.into_iter().collect();
    // Order non-constant monomials first and constant `[0, 0, 0, 0]` LAST so RREF separates
    // projective basepoints at infinity (`u_0 = 0`) from affine witnesses (`u_0 = 1`) in one pass!
    let mut col_monos: Vec<Mono> = c_set.into_iter().filter(|&m| m != [0u8; 4]).collect();
    col_monos.push([0u8; 4]);
    let r_map: BTreeMap<Mono, usize> = row_monos
        .iter()
        .copied()
        .enumerate()
        .map(|(i, x)| (x, i))
        .collect();
    let c_map: BTreeMap<Mono, usize> = col_monos
        .iter()
        .copied()
        .enumerate()
        .map(|(i, x)| (x, i))
        .collect();

    let mut matrix = vec![vec![0u64; col_monos.len()]; row_monos.len()];
    for ((rm, cm), val) in delta {
        matrix[r_map[&rm]][c_map[&cm]] = val;
    }

    ScalarBezoutianMatrix {
        row_monos,
        col_monos,
        matrix,
    }
}

/// Evaluate `v(w)^T B_t u(w_bar)` directly from the materialized scalar Bezoutian matrix.
pub fn eval_dense_bezoutian_bilinear(
    bez: &ScalarBezoutianMatrix,
    w: &[u64],
    w_bar: &[u64],
    p: u64,
) -> u64 {
    let eval_mono = |m: Mono, pt: &[u64]| -> u64 {
        let mut acc = 1u64;
        for (i, &val) in pt.iter().enumerate() {
            for _ in 0..m[i] {
                acc = mulmod(acc, val, p);
            }
        }
        acc
    };
    let rv: Vec<u64> = bez.row_monos.iter().map(|&m| eval_mono(m, w)).collect();
    let cv: Vec<u64> = bez.col_monos.iter().map(|&m| eval_mono(m, w_bar)).collect();
    let mut total = 0u64;
    for (r_idx, row) in bez.matrix.iter().enumerate() {
        let r_scale = rv[r_idx];
        if r_scale == 0 {
            continue;
        }
        let mut dot = 0u64;
        for (c_idx, &entry) in row.iter().enumerate() {
            if entry != 0 && cv[c_idx] != 0 {
                dot = addmod(dot, mulmod(entry, cv[c_idx], p), p);
            }
        }
        if dot != 0 {
            total = addmod(total, mulmod(r_scale, dot, p), p);
        }
    }
    total
}

#[derive(Clone, Debug)]
pub struct ScalarBezoutianReport {
    pub outcome: EliminationOutcome,
    pub matrix_rows: usize,
    pub matrix_cols: usize,
    pub matrix_rank: usize,
    pub right_corank: usize,
    pub affine_corank: usize,
    pub infinity_corank: usize,
    pub used_fallback: bool,
}

/// Solve `RR-Pade-m` (`m in {3, 4}`) in ONE shot via the `m`-equation scalar Cayley-Dixon
/// Bezoutian matrix over `F_p` (zero univariate determinant interpolation!).
pub fn solve_one_shot_scalar_bezoutian(
    curve: &VerifiedOrdinaryCurveFp,
    base: &PrincipalPadeBase,
    sys: &RrPadeUnifiedSystem,
) -> ScalarBezoutianReport {
    let p = curve.p;
    let n_vars = sys.n_vars;

    let ((n_rows, n_cols, rank, corank, aff_corank, inf_corank, maybe_tuples), mut counts) =
        with_op_counting(|| {
            let bez = build_scalar_bezoutian_matrix(sys, p);
            let nr = bez.row_monos.len();
            let nc = bez.col_monos.len();
            let one_idx = nc - 1;
            debug_assert_eq!(bez.col_monos[one_idx], [0u8; 4]);
            let mut mat = bez.matrix;

            let mut piv_row_of_col = vec![None; nc];
            let mut is_piv_col = vec![false; nc];
            let mut r = 0usize;
            for c in 0..nc {
                if let Some(piv) = (r..nr).find(|&i| mat[i][c] != 0) {
                    mat.swap(r, piv);
                    let iv = invmod(mat[r][c], p);
                    mat[r][c] = 1;
                    for j in (c + 1)..nc {
                        if mat[r][j] != 0 {
                            mat[r][j] = mulmod(mat[r][j], iv, p);
                        }
                    }
                    let prow = mat[r].clone();
                    for (i, row) in mat.iter_mut().enumerate() {
                        if i != r && row[c] != 0 {
                            let f = row[c];
                            row[c] = 0;
                            for j in (c + 1)..nc {
                                if prow[j] != 0 {
                                    row[j] = submod(row[j], mulmod(f, prow[j], p), p);
                                }
                            }
                        }
                    }
                    piv_row_of_col[c] = Some(r);
                    is_piv_col[c] = true;
                    r += 1;
                }
            }
            let rank = r;
            let corank = nc.saturating_sub(rank);
            let inf_free_cols: Vec<usize> = (0..one_idx).filter(|&c| !is_piv_col[c]).collect();
            let inf_corank = inf_free_cols.len();

            // If `one_idx` (`[0, 0, 0, 0]`) has a pivot, every kernel vector satisfies `u_0 = 0`,
            // so ZERO affine solutions exist in `\overline{F_p}^(m-1)`!
            if is_piv_col[one_idx] {
                return (nr, nc, rank, corank, 0, inf_corank, Some(Vec::new()));
            }

            // Otherwise `u[one_idx] = 1` is consistent! Check whether degree-1 coordinates `e_0..e_{n_vars-1}`
            // are uniquely determined modulo projective basepoints at infinity (`u_0 = 0`).
            let mut w_star = vec![0u64; n_vars];
            let mut deg1_unique = true;
            for v in 0..n_vars {
                let mut mv = [0u8; 4];
                mv[v] = 1;
                let idx_v = bez.col_monos.iter().position(|&m| m == mv).unwrap();
                let Some(pr_v) = piv_row_of_col[idx_v] else {
                    deg1_unique = false;
                    break;
                };
                if inf_free_cols.iter().any(|&fc| mat[pr_v][fc] != 0) {
                    deg1_unique = false;
                    break;
                }
                w_star[v] = negmod(mat[pr_v][one_idx], p);
            }
            if deg1_unique {
                let mut tuples = Vec::new();
                if let Some(t) = lift_witness_vector_to_fb_tuple(curve, base, sys, &w_star) {
                    tuples.push(t);
                }
                return (nr, nc, rank, corank, 1, inf_corank, Some(tuples));
            }
            (nr, nc, rank, corank, 2, inf_corank, None)
        });

    if let Some(tuples) = maybe_tuples {
        ScalarBezoutianReport {
            outcome: EliminationOutcome {
                solver_name: "Scalar-Bezoutian",
                inconsistent: tuples.is_empty(),
                max_degree_metric: n_cols as u32,
                max_cols_or_pivots: n_cols,
                steps_or_nodes: rank,
                fb_witness_tuples: tuples,
                op_counts: counts,
            },
            matrix_rows: n_rows,
            matrix_cols: n_cols,
            matrix_rank: rank,
            right_corank: corank,
            affine_corank: aff_corank,
            infinity_corank: inf_corank,
            used_fallback: false,
        }
    } else {
        let fb = ppw_gbm_solve(curve, base, sys);
        counts = counts.plus(fb.op_counts);
        ScalarBezoutianReport {
            outcome: EliminationOutcome {
                solver_name: "Scalar-Bezoutian",
                inconsistent: fb.inconsistent,
                max_degree_metric: n_cols as u32,
                max_cols_or_pivots: n_cols,
                steps_or_nodes: rank,
                fb_witness_tuples: fb.fb_witness_tuples,
                op_counts: counts,
            },
            matrix_rows: n_rows,
            matrix_cols: n_cols,
            matrix_rank: rank,
            right_corank: corank,
            affine_corank: aff_corank,
            infinity_corank: inf_corank,
            used_fallback: true,
        }
    }
}

// ── Unexpanded `O_m(B^1)` Straight-Line Black-Box Circuit & Subproduct-Tree Batch Evaluator ──

fn build_scalar_witness_polys_x(
    curve: &VerifiedOrdinaryCurveFp,
    target_r: (u64, u64),
    arity_m: usize,
    pt_w: &[u64],
) -> (UniPoly, UniPoly, UniPoly) {
    let p = curve.p;
    let (xr, yr) = target_r;
    let neg_yr = negmod(yr, p);
    let v0 = pt_w[1];
    assert!(v0 != 0, "black-box query requires non-boundary v_0 != 0");

    let (u_z, v_z): (UniPoly, UniPoly) = match arity_m {
        3 => (
            uni_trim(vec![mulmod(neg_yr, v0, p), pt_w[0], 1]),
            uni_trim(vec![v0]),
        ),
        4 => (
            uni_trim(vec![mulmod(neg_yr, v0, p), pt_w[0], pt_w[2]]),
            uni_trim(vec![v0, 1]),
        ),
        _ => panic!("black-box Bezoutian circuit supports m in {{3, 4}}"),
    };

    let alpha2 = mulmod(3 % p, xr, p);
    let alpha1 = addmod(mulmod(alpha2, xr, p), curve.a, p);
    let yr2 = mulmod(yr, yr, p);
    let f_shift_z = vec![yr2, alpha1, alpha2, 1u64];

    let u_sq = uni_mul(&u_z, &u_z, p);
    let v_sq = uni_mul(&v_z, &v_z, p);
    let fv_sq = uni_mul(&f_shift_z, &v_sq, p);
    let diff = uni_sub(&u_sq, &fv_sq, p);
    let top_c = diff[arity_m + 1];
    let scale = if top_c == 1 { 1 } else { p - 1 };
    let norm_z: UniPoly = diff[1..=arity_m + 1]
        .iter()
        .map(|&c| {
            if scale == 1 || c == 0 {
                c
            } else {
                mulmod(c, scale, p)
            }
        })
        .collect();

    let neg_xr = negmod(xr, p);
    (
        uni_taylor_shift(&u_z, neg_xr, p),
        uni_taylor_shift(&v_z, neg_xr, p),
        uni_taylor_shift(&norm_z, neg_xr, p),
    )
}

fn scalar_det_nxn(mut mat: Vec<Vec<u64>>, p: u64) -> u64 {
    let n = mat.len();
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
                let fac = mulmod(mat[r][c], iv, p);
                for j in (c + 1)..n {
                    if mat[c][j] != 0 {
                        mat[r][j] = submod(mat[r][j], mulmod(fac, mat[c][j], p), p);
                    }
                }
            }
        }
    }
    det
}

/// Evaluate `Delta_t(w; w_bar) = v(w)^T B_t u(w_bar)` in `O(m^2 * B)` operations with ZERO
/// multivariate polynomial expansion!
pub fn eval_unexpanded_bezoutian_blackbox(
    curve: &VerifiedOrdinaryCurveFp,
    base: &PrincipalPadeBase,
    target_r: (u64, u64),
    arity_m: usize,
    w: &[u64],
    w_bar: &[u64],
) -> u64 {
    let p = curve.p;
    let n_vars = arity_m - 1;
    let mut denom = 1u64;
    for ax in 0..n_vars {
        assert_ne!(w[ax], w_bar[ax], "query requires w[ax] != w_bar[ax]");
        denom = mulmod(denom, submod(w[ax], w_bar[ax], p), p);
    }

    let mut mat = vec![vec![0u64; arity_m]; arity_m];
    for r in 0..arity_m {
        let mut hpt = vec![0u64; n_vars];
        hpt[..r].copy_from_slice(&w_bar[..r]);
        hpt[r..].copy_from_slice(&w[r..]);
        let (u_x, v_x, norm_x) = build_scalar_witness_polys_x(curve, target_r, arity_m, &hpt);
        let a_rem = uni_divrem(&base.a0, &norm_x, p).1;
        let b_rem = uni_divrem(&base.b0, &norm_x, p).1;
        let pw_x = uni_sub(&uni_mul(&a_rem, &v_x, p), &uni_mul(&b_rem, &u_x, p), p);
        let rem_x = uni_divrem(&pw_x, &norm_x, p).1;
        let rem_z = uni_taylor_shift(&rem_x, target_r.0, p);
        let inv_v0 = invmod(hpt[1], p);
        for c in 0..arity_m {
            let val = rem_z.get(c).copied().unwrap_or(0);
            mat[r][c] = if c == 0 { mulmod(val, inv_v0, p) } else { val };
        }
    }
    mulmod(scalar_det_nxn(mat, p), invmod(denom, p), p)
}

/// Evaluate `Delta_t(w^(q); w_bar^(q))` across `K` query pairs simultaneously in `O~(B + m^2 K)`
/// operations by reducing `(A_0(X), B_0(X))` down ONE shared binary product tree of all `m * K`
/// degree-`m` witness divisors!
pub fn eval_unexpanded_bezoutian_batch_subproduct(
    curve: &VerifiedOrdinaryCurveFp,
    base: &PrincipalPadeBase,
    target_r: (u64, u64),
    arity_m: usize,
    queries: &[(Vec<u64>, Vec<u64>)],
) -> Vec<u64> {
    if queries.is_empty() {
        return Vec::new();
    }
    let p = curve.p;
    let n_vars = arity_m - 1;
    let k_num = queries.len();
    let total_nodes = k_num * arity_m;

    let mut hpts = Vec::with_capacity(total_nodes);
    let mut u_xs = Vec::with_capacity(total_nodes);
    let mut v_xs = Vec::with_capacity(total_nodes);
    let mut norm_xs = Vec::with_capacity(total_nodes);
    let mut denoms = Vec::with_capacity(k_num);

    for (w, w_bar) in queries {
        let mut den = 1u64;
        for ax in 0..n_vars {
            den = mulmod(den, submod(w[ax], w_bar[ax], p), p);
        }
        denoms.push(den);
        for r in 0..arity_m {
            let mut hpt = vec![0u64; n_vars];
            hpt[..r].copy_from_slice(&w_bar[..r]);
            hpt[r..].copy_from_slice(&w[r..]);
            let (ux, vx, nx) = build_scalar_witness_polys_x(curve, target_r, arity_m, &hpt);
            hpts.push(hpt);
            u_xs.push(ux);
            v_xs.push(vx);
            norm_xs.push(nx);
        }
    }

    let tree = PolyProductTree::from_divisors(&norm_xs, p).unwrap();
    let a_rems = tree.simultaneous_remainders(&base.a0, total_nodes, p);
    let b_rems = tree.simultaneous_remainders(&base.b0, total_nodes, p);

    let mut out = Vec::with_capacity(k_num);
    for q in 0..k_num {
        let mut mat = vec![vec![0u64; arity_m]; arity_m];
        for r in 0..arity_m {
            let idx = q * arity_m + r;
            let pw_x = uni_sub(
                &uni_mul(&a_rems[idx], &v_xs[idx], p),
                &uni_mul(&b_rems[idx], &u_xs[idx], p),
                p,
            );
            let rem_x = uni_divrem(&pw_x, &norm_xs[idx], p).1;
            let rem_z = uni_taylor_shift(&rem_x, target_r.0, p);
            let inv_v0 = invmod(hpts[idx][1], p);
            for c in 0..arity_m {
                let val = rem_z.get(c).copied().unwrap_or(0);
                mat[r][c] = if c == 0 { mulmod(val, inv_v0, p) } else { val };
            }
        }
        out.push(mulmod(scalar_det_nxn(mat, p), invmod(denoms[q], p), p));
    }
    out
}

// ── Calibrated `B^(1+o(1))` Low-Rank Bezoutian Quotient-Pencil Positive Control ──

#[derive(Clone, Debug)]
pub struct LowRankControlReceipt {
    pub rank_r: usize,
    pub b_size: usize,
    pub planted_w_star: (u64, u64),
    pub recovered_w_star: (u64, u64),
    pub exact_match: bool,
    pub solver_op_counts: FieldOpCounts,
}

/// Witness-blind positive control: embeds a rank-`r` (`r in {1, 2, 3}`) Bezoutian bilinear form
/// `Delta_ctrl(w; w_bar) = sum_{k=1}^r L_k(w) * R_k(w_bar)` with unique common root `w_star = (u1*, v0*)`
/// inside a degree-`B/2` carrier polynomial `C(X) in F_p[X]` (whose high-degree multiple of a degree-`2r`
/// modulus `M_0(X)` masks the low-degree signal until reduced via `PolyProductTree::from_divisors`!),
/// and recovers `(u1*, v0*)` blind in `(r + 2) x 3` black-box evaluations (`O_r(B^1)` ops!).
pub fn run_lowrank_bezoutian_positive_control(
    p: u64,
    rank_r: usize,
    b_size: usize,
    seed: u64,
) -> LowRankControlReceipt {
    assert!((1..=3).contains(&rank_r) && b_size >= 8);
    let mut st = seed ^ ((rank_r as u64) << 32) ^ ((b_size as u64) << 16) ^ 0x9E37_79B9_7F4A_7C15;
    let mut next_fp = || -> u64 {
        st ^= st << 13;
        st ^= st >> 7;
        st ^= st << 17;
        (st % (p - 5)) + 2
    };

    // Outer evaluator constructs hidden witness `w_star = (u1_s, v0_s)` and degree-`B/2` carrier `C(X)`
    // (uncounted input fixture generation; solver receives ONLY `(C(X), probe_nodes, r)`!)
    let u1_s = next_fp();
    let v0_s = next_fp();

    //Distinct anchor abscissae `alpha_0..alpha_{r-1}` for the `r` modes
    let mut alphas = Vec::with_capacity(rank_r);
    while alphas.len() < rank_r {
        let cand = next_fp();
        if !alphas.contains(&cand) {
            alphas.push(cand);
        }
    }

    // Right linear forms `R_k(1, u1, v0) = c_{k,0} + c_{k,1} u1 + c_{k,2} v0` all vanishing at `(u1_s, v0_s)`:
    // For `r == 1`: need 2 linearly independent right constraints? Wait: a `3`-column vector `(1, u1, v0)`
    // needs corank 1 (`rank == 2` on 3 columns) to fix `(u1*, v0*)`, OR for `r == 1` on 2 columns `(1, u1)` + `(1, v0)`!
    // Even cleaner: use `d_col = rank_r + 1` columns `(1, u1, v0, u1^2)` sliced to the first `rank_r + 1` basis
    // coordinates so `rank_r` independent equations in `rank_r + 1` homogeneous coordinates `(1, z_1, ..., z_r)`
    // have exact corank `1` (`rank == rank_r` in `(r+1) x (r+1)` evaluation matrix!) and uniquely pin `(u1_s, v0_s)`!
    // Coordinate vector `phi(u1, v0)` of length `rank_r + 1`:
    // - `r = 1`: `(1, u1)` and a second 1D fiber `(1, v0)` (2 fibers of rank 1)
    // - unified for ANY `r in {1, 2, 3}`: `phi(u1, v0)` has `d = rank_r + 2` entries `(1, u1, v0, u1*v0, u1^2)[..r+2]`
    //   with `m_modes = rank_r + 1` independent right forms `R_0..R_{r}` vanishing at `phi(u1_s, v0_s)`!
    let m_modes = rank_r + 1;
    let mut mode_nodes = alphas;
    while mode_nodes.len() < m_modes {
        let cand = next_fp();
        if !mode_nodes.contains(&cand) {
            mode_nodes.push(cand);
        }
    }

    let phi_vec = |u1: u64, v0: u64| -> Vec<u64> {
        let mut v = vec![1u64, u1, v0];
        if m_modes + 1 >= 4 {
            v.push(mulmod(u1, v0, p));
        }
        if m_modes + 1 >= 5 {
            v.push(mulmod(u1, u1, p));
        }
        v.truncate(m_modes + 1);
        v
    };
    let phi_star = phi_vec(u1_s, v0_s);

    // Build `m_modes` independent forms `R_k` such that `R_k . phi_star == 0`:
    // Form `k` (`k = 0..m_modes`): constrains coordinate `k + 1` against `1`: `z_{k+1} - phi_star[k+1] * z_0`,
    // mixed by an invertible random `m_modes x m_modes` scrambling matrix `S` so the solver sees only scrambled modes!
    let mut base_forms = vec![vec![0u64; m_modes + 1]; m_modes];
    for k in 0..m_modes {
        base_forms[k][0] = negmod(phi_star[k + 1], p);
        base_forms[k][k + 1] = 1;
    }
    let mut mix_r = vec![vec![0u64; m_modes + 1]; m_modes];
    for i in 0..m_modes {
        for k in 0..m_modes {
            let s_ik = if i == k {
                addmod(next_fp(), 1, p)
            } else {
                (next_fp() % 7) + 1
            };
            for c in 0..=m_modes {
                mix_r[i][c] = addmod(mix_r[i][c], mulmod(s_ik, base_forms[k][c], p), p);
            }
        }
    }

    // Encode values `Y_i = mix_r[i]` as evaluations `C_c(mode_nodes[i]) = mix_r[i][c]` of degree-`B/2`
    // carrier polynomials `carrier_polys[c](X)` (`deg == B/2`, masked by `Q_c(X) * prod_i (X - mode_nodes[i])`!).
    let mut master_mod = vec![1u64];
    for &al in &mode_nodes {
        master_mod = uni_mul(&master_mod, &[negmod(al, p), 1], p);
    }
    let target_deg = b_size / 2;
    let q_deg = target_deg.saturating_sub(m_modes);
    let mut carrier_polys: Vec<UniPoly> = Vec::with_capacity(m_modes + 1);
    for c in 0..=m_modes {
        // Interpolate `mix_r[0..m_modes][c]` at `mode_nodes`
        let ys: Vec<u64> = (0..m_modes).map(|i| mix_r[i][c]).collect();
        let interp = crate::fp_curve::lagrange_interpolate(&mode_nodes, &ys, p);
        let mut q_mask = Vec::with_capacity(q_deg + 1);
        for _ in 0..q_deg {
            q_mask.push(next_fp());
        }
        q_mask.push(next_fp()); // nonzero leading coeff so `deg(carrier) == B/2`!
        let masked = uni_add_uncounted(&interp, &uni_mul(&master_mod, &q_mask, p), p);
        carrier_polys.push(masked);
    }

    // ── Witness-Blind Solver Execution (100% Op-Counted!) ──
    let (rec_pair, counts) = with_op_counting(|| {
        // 1. Simultaneously reduce the degree-`B/2` carrier polynomials modulo all `(X - mode_nodes[i])`
        //    via ONE shared binary subproduct tree (`O_r(B)` field ops!)
        let divs: Vec<UniPoly> = mode_nodes
            .iter()
            .map(|&al| vec![negmod(al, p), 1u64])
            .collect();
        let tree = PolyProductTree::from_divisors(&divs, p).unwrap();
        let eval_cols: Vec<Vec<u64>> = carrier_polys
            .iter()
            .map(|cp| tree.multipoint_eval(cp, m_modes, p))
            .collect();

        // 2. Evaluate black-box bilinear matrix `E[q_left, q_right] = Delta_ctrl(w_left, w_right)`
        //    at `d = m_modes + 1` deterministic probe points `(w_left, w_right)`
        let d_dim = m_modes + 1;
        let mut right_phis = Vec::with_capacity(d_dim);
        let mut left_weights = Vec::with_capacity(d_dim);
        for idx in 0..d_dim {
            let k = (idx + 2) as u64;
            let u_p = (k * k * 13 + 3) % p;
            let v_p = (k * k * k * 29 + 5) % p;
            right_phis.push(phi_vec(u_p, v_p));
            let wl: Vec<u64> = (0..m_modes)
                .map(|m_i| {
                    crate::fp_curve::powmod(((idx + 2) * (m_i + 3)) as u64 % p, (m_i + 1) as u64, p)
                })
                .collect();
            left_weights.push(wl);
        }

        // Pre-evaluate `mode_r_val[m_i][jr] = sum_c eval_cols[c][m_i] * right_phis[jr][c]`
        let mut mode_r_val = vec![vec![0u64; d_dim]; m_modes];
        for m_i in 0..m_modes {
            for jr in 0..d_dim {
                let mut s = 0u64;
                for c in 0..d_dim {
                    s = addmod(s, mulmod(eval_cols[c][m_i], right_phis[jr][c], p), p);
                }
                mode_r_val[m_i][jr] = s;
            }
        }

        let mut e_mat = vec![vec![0u64; d_dim]; d_dim];
        for il in 0..d_dim {
            for jr in 0..d_dim {
                let mut s = 0u64;
                for m_i in 0..m_modes {
                    s = addmod(s, mulmod(left_weights[il][m_i], mode_r_val[m_i][jr], p), p);
                }
                e_mat[il][jr] = s;
            }
        }

        // 3. Extract 1D right kernel `E * alpha = 0` and reconstruct `phi(w*) = sum_jr alpha[jr] * right_phis[jr]`
        let mut pivs = Vec::new();
        let mut is_piv = vec![false; d_dim];
        let mut r = 0usize;
        for c in 0..d_dim {
            if let Some(piv) = (r..d_dim).find(|&i| e_mat[i][c] != 0) {
                e_mat.swap(r, piv);
                let iv = invmod(e_mat[r][c], p);
                e_mat[r][c] = 1;
                for j in (c + 1)..d_dim {
                    if e_mat[r][j] != 0 {
                        e_mat[r][j] = mulmod(e_mat[r][j], iv, p);
                    }
                }
                let prow = e_mat[r].clone();
                for (i, row) in e_mat.iter_mut().enumerate() {
                    if i != r && row[c] != 0 {
                        let f = row[c];
                        row[c] = 0;
                        for j in (c + 1)..d_dim {
                            if prow[j] != 0 {
                                row[j] = submod(row[j], mulmod(f, prow[j], p), p);
                            }
                        }
                    }
                }
                pivs.push((r, c));
                is_piv[c] = true;
                r += 1;
            }
        }
        let free_c = (0..d_dim).find(|&c| !is_piv[c]).unwrap();
        let mut alpha = vec![0u64; d_dim];
        alpha[free_c] = 1;
        for &(pr, pc) in &pivs {
            if e_mat[pr][free_c] != 0 {
                alpha[pc] = negmod(e_mat[pr][free_c], p);
            }
        }

        let mut phi_rec = [0u64; 3];
        for jr in 0..d_dim {
            if alpha[jr] != 0 {
                for coord in 0..3 {
                    phi_rec[coord] = addmod(
                        phi_rec[coord],
                        mulmod(alpha[jr], right_phis[jr][coord], p),
                        p,
                    );
                }
            }
        }
        let inv0 = invmod(phi_rec[0], p);
        (mulmod(phi_rec[1], inv0, p), mulmod(phi_rec[2], inv0, p))
    });

    LowRankControlReceipt {
        rank_r,
        b_size,
        planted_w_star: (u1_s, v0_s),
        recovered_w_star: rec_pair,
        exact_match: rec_pair == (u1_s, v0_s),
        solver_op_counts: counts,
    }
}

fn uni_add_uncounted(a: &[u64], b: &[u64], p: u64) -> UniPoly {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = a.get(i).copied().unwrap_or(0);
        let bv = b.get(i).copied().unwrap_or(0);
        *slot = ((av as u128 + bv as u128) % (p as u128)) as u64;
    }
    uni_trim(out)
}
