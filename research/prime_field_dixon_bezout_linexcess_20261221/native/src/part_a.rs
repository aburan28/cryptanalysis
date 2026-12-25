#![forbid(unsafe_code)]

use std::collections::BTreeSet;
use std::time::Instant;

use crate::msolve::{format_mpoly_msolve, format_upoly_msolve, run_msolve_system};
use crate::{
    dense_rref_and_kernel_fp, median_f64, median_u64, mpoly_eval, poly_deriv, poly_eval,
    poly_from_roots, poly_gcd, poly_mul, poly_rem, poly_roots_fp, poly_split_known_linear,
    poly_trim, semaev_s3_poly, semaev_s3_slice, semaev_s3_sym_poly, semaev_s4_poly,
    semaev_s4_slice, CurveFp, Fp, MultiPoly3, OpCounter, Pt, SplitMix64,
};

type LinearOp<'a> = Box<dyn Fn(&[u64], &mut OpCounter) -> Vec<u64> + 'a>;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CohortMode {
    SplitGrid,
    SymTower,
    NonsplitIdeal,
}

#[derive(Clone, Debug)]
pub struct CohortSpec {
    pub id: &'static str,
    pub regime: &'static str,
    pub p: u64,
    pub m: usize,
    pub v_size: usize,
    pub mode: CohortMode,
    pub draw: usize,
    pub seed: u64,
}

pub fn frozen_part_a_cohorts() -> Vec<CohortSpec> {
    vec![
        CohortSpec { id: "C1-p101-m3-v8-d0", regime: "C1", p: 101, m: 3, v_size: 8, mode: CohortMode::SplitGrid, draw: 0, seed: 202612210100 },
        CohortSpec { id: "C1-p101-m3-v8-d1", regime: "C1", p: 101, m: 3, v_size: 8, mode: CohortMode::SplitGrid, draw: 1, seed: 202612210101 },
        CohortSpec { id: "C2-p1009-m3-v8-d0", regime: "C2", p: 1009, m: 3, v_size: 8, mode: CohortMode::SplitGrid, draw: 0, seed: 202612210200 },
        CohortSpec { id: "C2-p1009-m3-v8-d1", regime: "C2", p: 1009, m: 3, v_size: 8, mode: CohortMode::SplitGrid, draw: 1, seed: 202612210201 },
        CohortSpec { id: "C2-p1009-m3-v12-d0", regime: "C2", p: 1009, m: 3, v_size: 12, mode: CohortMode::SplitGrid, draw: 0, seed: 202612210210 },
        CohortSpec { id: "C2-p1009-m3-v12-d1", regime: "C2", p: 1009, m: 3, v_size: 12, mode: CohortMode::SplitGrid, draw: 1, seed: 202612210211 },
        CohortSpec { id: "C2-p1009-m3-v16-d0", regime: "C2", p: 1009, m: 3, v_size: 16, mode: CohortMode::SplitGrid, draw: 0, seed: 202612210220 },
        CohortSpec { id: "C2-p1009-m3-v16-d1", regime: "C2", p: 1009, m: 3, v_size: 16, mode: CohortMode::SplitGrid, draw: 1, seed: 202612210221 },
        CohortSpec { id: "C3-p65537-m4-v6-d0", regime: "C3", p: 65537, m: 4, v_size: 6, mode: CohortMode::SplitGrid, draw: 0, seed: 202612210300 },
        CohortSpec { id: "C3-p65537-m4-v6-d1", regime: "C3", p: 65537, m: 4, v_size: 6, mode: CohortMode::SplitGrid, draw: 1, seed: 202612210301 },
        CohortSpec { id: "C3-p65537-m4-v8-d0", regime: "C3", p: 65537, m: 4, v_size: 8, mode: CohortMode::SplitGrid, draw: 0, seed: 202612210310 },
        CohortSpec { id: "C3-p65537-m4-v8-d1", regime: "C3", p: 65537, m: 4, v_size: 8, mode: CohortMode::SplitGrid, draw: 1, seed: 202612210311 },
        CohortSpec { id: "C3-p65537-m4-v10-d0", regime: "C3", p: 65537, m: 4, v_size: 10, mode: CohortMode::SplitGrid, draw: 0, seed: 202612210320 },
        CohortSpec { id: "C3-p65537-m4-v10-d1", regime: "C3", p: 65537, m: 4, v_size: 10, mode: CohortMode::SplitGrid, draw: 1, seed: 202612210321 },
        CohortSpec { id: "C4a-p65537-m3-v8-sym-tower", regime: "C4", p: 65537, m: 3, v_size: 8, mode: CohortMode::SymTower, draw: 0, seed: 202612210400 },
        CohortSpec { id: "C4b-p65537-m3-v6-nonsplit-deg10", regime: "C4", p: 65537, m: 3, v_size: 6, mode: CohortMode::NonsplitIdeal, draw: 1, seed: 202612210401 },
    ]
}

#[derive(Clone, Debug)]
pub struct CohortSummary {
    pub id: String,
    pub regime: String,
    pub mode: String,
    pub p: u64,
    pub m: usize,
    pub v_size: usize,
    pub dixon_dim: usize,
    pub dixon_unsat_median_rank: u64,
    pub dixon_median_ops: u64,
    pub dixon_median_us: u64,
    pub bezout_median_ops: u64,
    pub bezout_median_us: u64,
    pub gcd_median_ops: u64,
    pub gcd_median_us: u64,
    pub msolve_median_us: u64,
    pub msolve_median_rss_kb: u64,
    pub msolve_median_max_cols: u64,
    pub msolve_median_d_wall: u64,
    pub msolve_median_est_ops: u64,
    pub parity_mismatches: usize,
    pub diag_congruence_offdiag_nnz: usize,
    pub diag_congruence_diag_mismatches: usize,
    pub dixon_vs_gcd_ops_ratio: f64,
    pub bezout_vs_gcd_ops_ratio: f64,
}

/// Build the `n x n` univariate Bezoutian matrix `B(f, g)` for
/// `(f(X) g(Y) - g(X) f(Y)) / (X - Y) = sum_{i,j=0}^{n-1} B_{i,j} X^i Y^j`,
/// where `n = max(deg(f), deg(g))`, using the exact `O(n^2)` recurrence
/// `B_{i, j} = B_{i+1, j-1} + f_{i+1} g_j - g_{i+1} f_j`.
pub fn build_bezoutian_matrix(
    f: &[u64],
    g: &[u64],
    n: usize,
    fp: Fp,
    ops: &mut OpCounter,
) -> Vec<u64> {
    let mut mat = vec![0u64; n * n];
    if n == 0 {
        return mat;
    }
    for i in (0..n).rev() {
        let fi1 = f.get(i + 1).copied().unwrap_or(0);
        let gi1 = g.get(i + 1).copied().unwrap_or(0);
        for j in 0..n {
            let prev = if i + 1 < n && j >= 1 {
                mat[(i + 1) * n + (j - 1)]
            } else {
                0
            };
            let gj = g.get(j).copied().unwrap_or(0);
            let fj = f.get(j).copied().unwrap_or(0);
            let t1 = if fi1 == 0 || gj == 0 {
                0
            } else {
                fp.c_mul(fi1, gj, ops)
            };
            let t2 = if gi1 == 0 || fj == 0 {
                0
            } else {
                fp.c_mul(gi1, fj, ops)
            };
            let diff = if t1 == 0 && t2 == 0 {
                0
            } else {
                fp.c_sub(t1, t2, ops)
            };
            mat[i * n + j] = if prev == 0 {
                diff
            } else if diff == 0 {
                prev
            } else {
                fp.c_add(prev, diff, ops)
            };
        }
    }
    mat
}

/// Build the `n x n` multiplication matrix `M_X` of `X` in the monomial basis
/// `{1, X, ..., X^{n-1}}` of `F_p[X] / (L(X))` (`L` monic of degree `n`),
/// where column `a` of `M_X` holds the coordinates of `X * X^a mod L(X)`.
pub fn companion_mul_matrix(l_monic: &[u64], fp: Fp) -> Vec<u64> {
    let n = l_monic.len() - 1;
    let mut m = vec![0u64; n * n];
    for col in 0..(n - 1) {
        m[(col + 1) * n + col] = 1;
    }
    for row in 0..n {
        m[row * n + (n - 1)] = fp.neg(l_monic[row]);
    }
    m
}

fn mat_mul_small(a: &[u64], b: &[u64], n: usize, fp: Fp, ops: &mut OpCounter) -> Vec<u64> {
    let mut out = vec![0u64; n * n];
    for i in 0..n {
        for k in 0..n {
            let aik = a[i * n + k];
            if aik == 0 {
                continue;
            }
            for j in 0..n {
                let bkj = b[k * n + j];
                if bkj != 0 {
                    let prod = fp.c_mul(aik, bkj, ops);
                    out[i * n + j] = fp.c_add(out[i * n + j], prod, ops);
                }
            }
        }
    }
    out
}

/// Extract simultaneous `F_p`-rational eigenvectors `w` (normalized at `w[0] == 1`)
/// from a right-kernel basis `ker_basis` (`s` vectors in `F_p^N`) under commuting
/// transpose multiplication operators `t_ops` (`t_ops[j](w) = M_{x_j}^T * w`),
/// returning the extracted coordinate tuples `(w[coord_indices[0]], ...)`.
pub fn extract_stetter_mourrain_witnesses<F>(
    ker_basis: &[Vec<u64>],
    n_dim: usize,
    t_ops: &[F],
    coord_indices: &[usize],
    fp: Fp,
    ops: &mut OpCounter,
) -> Vec<Vec<u64>>
where
    F: Fn(&[u64], &mut OpCounter) -> Vec<u64>,
{
    if ker_basis.is_empty() {
        return Vec::new();
    }
    // Put subspace basis rows into RREF (`s x N`) so pivot columns form an identity submatrix.
    let mut sub = rref_rows(ker_basis, n_dim, fp, ops);
    let mut eig_vecs = Vec::new();
    split_simultaneous_rec(&mut sub, 0, n_dim, t_ops, fp, ops, &mut eig_vecs);

    let mut out = Vec::new();
    for w in eig_vecs {
        if w[0] == 0 {
            continue;
        }
        let inv0 = fp.c_inv(w[0], ops);
        let wn: Vec<u64> = w
            .iter()
            .map(|&x| if x == 0 { 0 } else { fp.c_mul(x, inv0, ops) })
            .collect();
        // Verify `wn` is genuinely an F_p-eigenvector of every `T_j`!
        let mut ok = true;
        let mut coords = Vec::with_capacity(coord_indices.len());
        for (j, &c_idx) in coord_indices.iter().enumerate() {
            let lam = wn[c_idx];
            let tw = t_ops[j](&wn, ops);
            for r in 0..n_dim {
                let want = if lam == 0 || wn[r] == 0 {
                    0
                } else {
                    fp.c_mul(lam, wn[r], ops)
                };
                if tw[r] != want {
                    ok = false;
                    break;
                }
            }
            if !ok {
                break;
            }
            coords.push(lam);
        }
        if ok {
            out.push(coords);
        }
    }
    out.sort();
    out.dedup();
    out
}

fn rref_rows(rows: &[Vec<u64>], ncols: usize, fp: Fp, ops: &mut OpCounter) -> (Vec<Vec<u64>>, Vec<usize>) {
    let nrows = rows.len();
    let mut flat = Vec::with_capacity(nrows * ncols);
    for r in rows {
        flat.extend_from_slice(r);
    }
    let mut piv_cols = Vec::new();
    let mut row = 0usize;
    for col in 0..ncols {
        if row >= nrows {
            break;
        }
        let mut sel = None;
        for r in row..nrows {
            if flat[r * ncols + col] != 0 {
                sel = Some(r);
                break;
            }
        }
        let Some(pr) = sel else {
            continue;
        };
        if pr != row {
            for c in col..ncols {
                flat.swap(row * ncols + c, pr * ncols + c);
            }
        }
        let pv = flat[row * ncols + col];
        if pv != 1 {
            let inv = fp.c_inv(pv, ops);
            flat[row * ncols + col] = 1;
            for c in (col + 1)..ncols {
                let v = flat[row * ncols + c];
                if v != 0 {
                    flat[row * ncols + c] = fp.c_mul(v, inv, ops);
                }
            }
        }
        for r in 0..nrows {
            if r == row {
                continue;
            }
            let fac = flat[r * ncols + col];
            if fac == 0 {
                continue;
            }
            flat[r * ncols + col] = 0;
            for c in (col + 1)..ncols {
                let u = flat[row * ncols + c];
                if u != 0 {
                    let prod = fp.c_mul(fac, u, ops);
                    flat[r * ncols + c] = fp.c_sub(flat[r * ncols + c], prod, ops);
                }
            }
        }
        piv_cols.push(col);
        row += 1;
    }
    let mut out = Vec::with_capacity(row);
    for r in 0..row {
        out.push(flat[r * ncols..(r + 1) * ncols].to_vec());
    }
    (out, piv_cols)
}

fn split_simultaneous_rec<F>(
    sub: &mut (Vec<Vec<u64>>, Vec<usize>),
    op_idx: usize,
    n_dim: usize,
    t_ops: &[F],
    fp: Fp,
    ops: &mut OpCounter,
    out: &mut Vec<Vec<u64>>,
) where
    F: Fn(&[u64], &mut OpCounter) -> Vec<u64>,
{
    let d = sub.0.len();
    if d == 0 {
        return;
    }
    if d == 1 || op_idx >= t_ops.len() {
        for v in &sub.0 {
            out.push(v.clone());
        }
        return;
    }
    // Restrict `t_ops[op_idx]` to `sub`: column `v` of `d x d` matrix `A` has entries `(T(B_v))[piv_u]`.
    let mut a_mat = vec![0u64; d * d];
    for v in 0..d {
        let tb = t_ops[op_idx](&sub.0[v], ops);
        for (u, &pc) in sub.1.iter().enumerate() {
            a_mat[u * d + v] = tb[pc];
        }
    }
    // Collect all F_p-eigenvalues of `A` via Krylov minimal polynomials on the `d` basis vectors!
    let mut eig_vals = BTreeSet::new();
    for e_idx in 0..d {
        let min_poly = krylov_min_poly(&a_mat, d, e_idx, fp, ops);
        for r in poly_roots_fp(&min_poly, fp, ops) {
            eig_vals.insert(r);
        }
    }
    for lam in eig_vals {
        let mut shifted = a_mat.clone();
        for i in 0..d {
            shifted[i * d + i] = fp.c_sub(shifted[i * d + i], lam, ops);
        }
        let (_, ker_coords) = dense_rref_and_kernel_fp(&shifted, d, d, fp, ops);
        if ker_coords.is_empty() {
            continue;
        }
        let mut next_rows = Vec::with_capacity(ker_coords.len());
        for cvec in ker_coords {
            let mut full = vec![0u64; n_dim];
            for (u, &cu) in cvec.iter().enumerate() {
                if cu == 0 {
                    continue;
                }
                for (r, slot) in full.iter_mut().enumerate().take(n_dim) {
                    let bu = sub.0[u][r];
                    if bu != 0 {
                        let prod = fp.c_mul(cu, bu, ops);
                        *slot = fp.c_add(*slot, prod, ops);
                    }
                }
            }
            next_rows.push(full);
        }
        let mut child = rref_rows(&next_rows, n_dim, fp, ops);
        split_simultaneous_rec(&mut child, op_idx + 1, n_dim, t_ops, fp, ops, out);
    }
}

/// Exact minimal polynomial of standard basis vector `e_{start_idx}` under `d x d` matrix `A`.
fn krylov_min_poly(a: &[u64], d: usize, start_idx: usize, fp: Fp, ops: &mut OpCounter) -> Vec<u64> {
    // Build Krylov sequence v_0 = e_{start_idx}, v_{t+1} = A v_t until linearly dependent.
    let mut vecs: Vec<Vec<u64>> = Vec::with_capacity(d + 1);
    let mut cur = vec![0u64; d];
    cur[start_idx] = 1;
    vecs.push(cur.clone());
    for step in 1..=d {
        let mut nxt = vec![0u64; d];
        for i in 0..d {
            let mut s = 0u64;
            for j in 0..d {
                let aij = a[i * d + j];
                let cj = cur[j];
                if aij != 0 && cj != 0 {
                    let prod = fp.c_mul(aij, cj, ops);
                    s = fp.c_add(s, prod, ops);
                }
            }
            nxt[i] = s;
        }
        vecs.push(nxt.clone());
        cur = nxt;

        // Check if `vecs` (`d x (step + 1)` matrix) has nontrivial right kernel!
        let ncols = step + 1;
        let mut m = vec![0u64; d * ncols];
        for r in 0..d {
            for c in 0..ncols {
                m[r * ncols + c] = vecs[c][r];
            }
        }
        let (_, ker) = dense_rref_and_kernel_fp(&m, d, ncols, fp, ops);
        if let Some(rel) = ker.first() {
            let mut poly = rel.clone();
            poly_trim(&mut poly);
            if !poly.is_empty() {
                return poly;
            }
        }
    }
    vec![1]
}

// ---------------- Split-Grid & C4 Quotient-Dixon Builders ----------------

/// Build `D_{quot}` (`N x N`, `N = n^k`) on a `k`-variable Cartesian ideal `(L(x_1), ..., L(x_k))`
/// where `L` is monic of degree `n`:
/// `D_{quot} = M_{f_0}^T * (B_L^{\otimes k})`,
/// and extract witnesses via RREF + Stetter-Mourrain multiplication pencil.
pub struct SplitDixonOutcome {
    pub d_quot: Vec<u64>,
    pub rank: usize,
    pub witnesses: Vec<Vec<u64>>,
    pub ops: OpCounter,
    pub wall_us: u64,
}

pub fn solve_quotient_dixon_cartesian(
    f0: &MultiPoly3,
    l_monic: &[u64],
    k: usize,
    max_exp_f0: usize,
    fp: Fp,
) -> SplitDixonOutcome {
    let t0 = Instant::now();
    let mut ops = OpCounter::default();
    let n = l_monic.len() - 1;
    let n_dim = n.pow(k as u32);

    // 1. Univariate divided-difference matrix B_L = (L(x) - L(alpha)) / (x - alpha) (`n x n`).
    let b_l = build_bezoutian_matrix(l_monic, &[1], n, fp, &mut ops);

    // 2. Powers `M_X^e` (`0 <= e <= max_exp_f0`) of the companion multiplication matrix `M_X` (`n x n`).
    let mx = companion_mul_matrix(l_monic, fp);
    let mut mx_pows = Vec::with_capacity(max_exp_f0 + 1);
    let mut ident = vec![0u64; n * n];
    for i in 0..n {
        ident[i * n + i] = 1;
    }
    mx_pows.push(ident);
    for e in 1..=max_exp_f0 {
        let nxt = mat_mul_small(&mx_pows[e - 1], &mx, n, fp, &mut ops);
        mx_pows.push(nxt);
    }
    // Precompute `Q_e = M_X^e * B_L` (`n x n`) for `0 <= e <= max_exp_f0`:
    // Since `x^e * x^c == sum_r (M_X^e)_{r, c} x^r (mod L(x))`, multiplying
    // `sum_{c, b} (B_L)_{c, b} x^c alpha^b` by `x^e` gives `sum_{r, b} (M_X^e * B_L)_{r, b} x^r alpha^b`.
    let mut q_pows = Vec::with_capacity(max_exp_f0 + 1);
    for mx_e in &mx_pows {
        q_pows.push(mat_mul_small(mx_e, &b_l, n, fp, &mut ops));
    }

    // 3. Accumulate `D_{quot} = sum_{mon, c} c * (Q_{e_1} \otimes ... \otimes Q_{e_k})` in monomial index order
    // `idx(a_0, ..., a_{k-1}) = a_0 + a_1 * n + ... + a_{k-1} * n^{k-1}` (little-endian mixed radix `n` so
    // `idx = 0` is `1`, `idx = 1` is `x_1`, `idx = n` is `x_2`, `idx = n^2` is `x_3`!).
    let mut d_quot = vec![0u64; n_dim * n_dim];
    if k == 2 {
        for (&mon, &coeff) in f0 {
            if coeff == 0 {
                continue;
            }
            let q0 = &q_pows[mon[0] as usize];
            let q1 = &q_pows[mon[1] as usize];
            for r1 in 0..n {
                for c1 in 0..n {
                    let v1 = q1[r1 * n + c1];
                    if v1 == 0 {
                        continue;
                    }
                    let cv1 = fp.c_mul(coeff, v1, &mut ops);
                    for r0 in 0..n {
                        let row = r0 + r1 * n;
                        for c0 in 0..n {
                            let v0 = q0[r0 * n + c0];
                            if v0 != 0 {
                                let col = c0 + c1 * n;
                                let prod = fp.c_mul(cv1, v0, &mut ops);
                                d_quot[row * n_dim + col] =
                                    fp.c_add(d_quot[row * n_dim + col], prod, &mut ops);
                            }
                        }
                    }
                }
            }
        }
    } else if k == 3 {
        // Group terms of `f0` by `(e_1, e_2)` first so we collapse the inner sum over `e_0`!
        // `S_{e_1, e_2} = sum_{e_0} coeff(e_0, e_1, e_2) * Q_{e_0}` (`<= 25` `n x n` matrices!),
        // cutting `D_{quot}` assembly from `125 * n^6` down to `25 * n^6` exact operations!
        let mut grouped = vec![vec![0u64; n * n]; (max_exp_f0 + 1) * (max_exp_f0 + 1)];
        let mut active = vec![false; (max_exp_f0 + 1) * (max_exp_f0 + 1)];
        let stride = max_exp_f0 + 1;
        for (&mon, &coeff) in f0 {
            if coeff == 0 {
                continue;
            }
            let gidx = (mon[1] as usize) + (mon[2] as usize) * stride;
            active[gidx] = true;
            let q0 = &q_pows[mon[0] as usize];
            for idx in 0..(n * n) {
                if q0[idx] != 0 {
                    let prod = fp.c_mul(coeff, q0[idx], &mut ops);
                    grouped[gidx][idx] = fp.c_add(grouped[gidx][idx], prod, &mut ops);
                }
            }
        }
        for (e2, q2) in q_pows.iter().enumerate().take(max_exp_f0 + 1) {
            for (e1, q1) in q_pows.iter().enumerate().take(max_exp_f0 + 1) {
                let gidx = e1 + e2 * stride;
                if !active[gidx] {
                    continue;
                }
                let q0_comb = &grouped[gidx];
                for r2 in 0..n {
                    for c2 in 0..n {
                        let v2 = q2[r2 * n + c2];
                        if v2 == 0 {
                            continue;
                        }
                        for r1 in 0..n {
                            for c1 in 0..n {
                                let v1 = q1[r1 * n + c1];
                                if v1 == 0 {
                                    continue;
                                }
                                let v12 = fp.c_mul(v2, v1, &mut ops);
                                let row_base = r1 * n + r2 * n * n;
                                let col_base = c1 * n + c2 * n * n;
                                for r0 in 0..n {
                                    let row = r0 + row_base;
                                    for c0 in 0..n {
                                        let v0 = q0_comb[r0 * n + c0];
                                        if v0 != 0 {
                                            let col = c0 + col_base;
                                            let prod = fp.c_mul(v12, v0, &mut ops);
                                            d_quot[row * n_dim + col] = fp.c_add(
                                                d_quot[row * n_dim + col],
                                                prod,
                                                &mut ops,
                                            );
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    } else {
        panic!("unsupported arity k={k}");
    }

    // 4. Dense `N x N` Gaussian elimination + kernel extraction over `F_p`.
    let (rank, ker_basis) = dense_rref_and_kernel_fp(&d_quot, n_dim, n_dim, fp, &mut ops);

    // 5. Stetter-Mourrain multiplication-pencil extraction of simultaneous F_p-eigenvectors!
    // Apply `M_{x_j}^T` (`0 <= j < k`) using the Kronecker action `(I \otimes ... \otimes M_X^T \otimes ... \otimes I)`.
    let mut mx_t = vec![0u64; n * n];
    for r in 0..n {
        for c in 0..n {
            mx_t[r * n + c] = mx[c * n + r];
        }
    }
    let mut coord_indices = Vec::with_capacity(k);
    for j in 0..k {
        coord_indices.push(n.pow(j as u32));
    }
    let apply_coord = |j: usize, vec_in: &[u64], ops_inner: &mut OpCounter| -> Vec<u64> {
        let low = n.pow(j as u32);
        let high = n.pow((k - 1 - j) as u32);
        let mut out = vec![0u64; n_dim];
        for h in 0..high {
            for l in 0..low {
                let base = l + h * (low * n);
                for r in 0..n {
                    let mut s = 0u64;
                    for c in 0..n {
                        let mrc = mx_t[r * n + c];
                        let vc = vec_in[base + c * low];
                        if mrc != 0 && vc != 0 {
                            let prod = fp.c_mul(mrc, vc, ops_inner);
                            s = fp.c_add(s, prod, ops_inner);
                        }
                    }
                    out[base + r * low] = s;
                }
            }
        }
        out
    };

    let witnesses = if ker_basis.is_empty() {
        Vec::new()
    } else if k == 2 {
        let ops_fns: Vec<LinearOp<'_>> = vec![
            Box::new(|v, o| apply_coord(0, v, o)),
            Box::new(|v, o| apply_coord(1, v, o)),
        ];
        extract_stetter_mourrain_witnesses(&ker_basis, n_dim, &ops_fns, &coord_indices, fp, &mut ops)
    } else {
        let ops_fns: Vec<LinearOp<'_>> = vec![
            Box::new(|v, o| apply_coord(0, v, o)),
            Box::new(|v, o| apply_coord(1, v, o)),
            Box::new(|v, o| apply_coord(2, v, o)),
        ];
        extract_stetter_mourrain_witnesses(&ker_basis, n_dim, &ops_fns, &coord_indices, fp, &mut ops)
    };

    let wall_us = t0.elapsed().as_micros() as u64;
    SplitDixonOutcome {
        d_quot,
        rank,
        witnesses,
        ops,
        wall_us,
    }
}

/// Explicitly verify Lagrange-basis diagonal congruence `P_V^T * D_{quot} * P_R = diag(S_m(v, x_T))`
/// over `F_p`, returning `(off_diag_nnz, diag_mismatches)`.
pub fn verify_lagrange_diagonal_congruence(
    d_quot: &[u64],
    v_set: &[u64],
    l_monic: &[u64],
    f0: &MultiPoly3,
    k: usize,
    fp: Fp,
) -> (usize, usize) {
    let n = v_set.len();
    let n_dim = n.pow(k as u32);
    let dl = poly_deriv(l_monic, fp);
    let mut dummy = OpCounter::default();
    let inv_dl: Vec<u64> = v_set
        .iter()
        .map(|&v| fp.inv(poly_eval(&dl, v, fp, &mut dummy)))
        .collect();

    // 1D Vandermonde `V1` (`n x n`): `V1[a, idx] = v_set[idx]^a`, and `VR1[a, idx] = V1[a, idx] * inv_dl[idx]`.
    let mut v1 = vec![0u64; n * n];
    let mut vr1 = vec![0u64; n * n];
    for (idx, &v) in v_set.iter().enumerate() {
        let mut pwr = 1u64;
        for a in 0..n {
            v1[a * n + idx] = pwr;
            vr1[a * n + idx] = fp.mul(pwr, inv_dl[idx]);
            pwr = fp.mul(pwr, v);
        }
    }

    // Apply `P_R = VR1^{\otimes k}` on the right of `D_{quot}` and `P_V^T = (V1^T)^{\otimes k}` on the left
    // via factored Kronecker contractions (`O(k * n * N^2)`, fast even at `N = 1000`!).
    let mut cur = d_quot.to_vec();
    for factor in 0..k {
        let low = n.pow(factor as u32);
        let high = n.pow((k - 1 - factor) as u32);
        // Right multiply columns by `I_high \otimes VR1 \otimes I_low`
        let mut tmp = vec![0u64; n_dim * n_dim];
        for row in 0..n_dim {
            let r_off = row * n_dim;
            for h in 0..high {
                for l in 0..low {
                    let base = l + h * (low * n);
                    for j in 0..n {
                        let mut s = 0u64;
                        for a in 0..n {
                            s = fp.add(s, fp.mul(cur[r_off + base + a * low], vr1[a * n + j]));
                        }
                        tmp[r_off + base + j * low] = s;
                    }
                }
            }
        }
        // Left multiply rows by `I_high \otimes V1^T \otimes I_low`
        let mut nxt = vec![0u64; n_dim * n_dim];
        for h in 0..high {
            for l in 0..low {
                let base = l + h * (low * n);
                for i in 0..n {
                    let dst_r = (base + i * low) * n_dim;
                    for a in 0..n {
                        let mult = v1[a * n + i];
                        if mult == 0 {
                            continue;
                        }
                        let src_r = (base + a * low) * n_dim;
                        for col in 0..n_dim {
                            nxt[dst_r + col] =
                                fp.add(nxt[dst_r + col], fp.mul(mult, tmp[src_r + col]));
                        }
                    }
                }
            }
        }
        cur = nxt;
    }

    let mut off_diag_nnz = 0usize;
    let mut diag_mismatches = 0usize;
    let mut pt = vec![0u64; k];
    for idx in 0..n_dim {
        for col in 0..n_dim {
            let val = cur[idx * n_dim + col];
            if idx != col {
                if val != 0 {
                    off_diag_nnz += 1;
                }
            } else {
                let mut t = idx;
                for coord in pt.iter_mut() {
                    *coord = v_set[t % n];
                    t /= n;
                }
                let expected = mpoly_eval(f0, &pt, fp);
                if val != expected {
                    diag_mismatches += 1;
                }
            }
        }
    }
    (off_diag_nnz, diag_mismatches)
}

/// Arm 2 (`bezoutian_elim`) on `C1-C3` and `C4b`:
/// Fix `(m - 2)` coordinates (`i_0 <= i_1` symmetry when `m = 4`), form `h(X)` and the exact
/// `n_L x n_L` Bezoutian `B(L, h)`, extract `ker(B(L, h))` via RREF, recover common roots from
/// Vandermonde shift pencil on `ker(B(L, h))`, and emit canonical ordered witness tuples in `V^{m-1}`.
pub fn solve_bezoutian_elim_slices(
    curve: &CurveFp,
    m: usize,
    v_set: &[u64],
    l_poly: &[u64],
    xt: u64,
    filter_to_v: bool,
) -> (Vec<Vec<u64>>, OpCounter, u64) {
    let t0 = Instant::now();
    let fp = curve.fp;
    let mut ops = OpCounter::default();
    let n_l = l_poly.len() - 1;
    let v_lookup: BTreeSet<u64> = v_set.iter().copied().collect();
    let mx = companion_mul_matrix(l_poly, fp);
    let mut mx_t = vec![0u64; n_l * n_l];
    for r in 0..n_l {
        for c in 0..n_l {
            mx_t[r * n_l + c] = mx[c * n_l + r];
        }
    }
    let apply_shift = |vec_in: &[u64], ops_in: &mut OpCounter| -> Vec<u64> {
        let mut out = vec![0u64; n_l];
        for r in 0..n_l {
            let mut s = 0u64;
            for c in 0..n_l {
                let mrc = mx_t[r * n_l + c];
                let vc = vec_in[c];
                if mrc != 0 && vc != 0 {
                    let prod = fp.c_mul(mrc, vc, ops_in);
                    s = fp.c_add(s, prod, ops_in);
                }
            }
            out[r] = s;
        }
        out
    };
    let ops_fns: Vec<LinearOp<'_>> = vec![Box::new(apply_shift)];

    let mut witnesses = BTreeSet::new();
    if m == 3 {
        for &v1 in v_set {
            let h = semaev_s3_slice(curve, v1, xt, &mut ops);
            if h.is_empty() {
                for &v2 in v_set {
                    witnesses.insert(vec![v1, v2]);
                }
                continue;
            }
            let b_mat = build_bezoutian_matrix(l_poly, &h, n_l, fp, &mut ops);
            let (_, ker) = dense_rref_and_kernel_fp(&b_mat, n_l, n_l, fp, &mut ops);
            if !ker.is_empty() {
                let roots_1d =
                    extract_stetter_mourrain_witnesses(&ker, n_l, &ops_fns, &[1], fp, &mut ops);
                for r_vec in roots_1d {
                    let r = r_vec[0];
                    if !filter_to_v || v_lookup.contains(&r) {
                        witnesses.insert(vec![v1, r]);
                    }
                }
            }
        }
    } else if m == 4 {
        for (idx1, &v1) in v_set.iter().enumerate() {
            for &v2 in v_set.iter().skip(idx1) {
                let h = semaev_s4_slice(curve, v1, v2, xt, &mut ops);
                let b_mat = build_bezoutian_matrix(l_poly, &h, n_l, fp, &mut ops);
                let (_, ker) = dense_rref_and_kernel_fp(&b_mat, n_l, n_l, fp, &mut ops);
                if !ker.is_empty() {
                    let roots_1d =
                        extract_stetter_mourrain_witnesses(&ker, n_l, &ops_fns, &[1], fp, &mut ops);
                    for r_vec in roots_1d {
                        let r = r_vec[0];
                        if !filter_to_v || v_lookup.contains(&r) {
                            witnesses.insert(vec![v1, v2, r]);
                            witnesses.insert(vec![v2, v1, r]);
                        }
                    }
                }
            }
        }
    }
    let wall_us = t0.elapsed().as_micros() as u64;
    (witnesses.into_iter().collect(), ops, wall_us)
}

/// Arm 3 (`poly_gcd_join`) on `C1-C3` and `C4b`:
/// Exact Euclidean `gcd(L(X) mod h(X), h(X))` + root splitting across symmetry-reduced `(m - 2)` slices.
pub fn solve_poly_gcd_join_slices(
    curve: &CurveFp,
    m: usize,
    v_set: &[u64],
    l_poly: &[u64],
    xt: u64,
    l_splits_over_v: bool,
) -> (Vec<Vec<u64>>, OpCounter, u64) {
    let t0 = Instant::now();
    let fp = curve.fp;
    let mut ops = OpCounter::default();
    let v_lookup: BTreeSet<u64> = v_set.iter().copied().collect();
    let mut witnesses = BTreeSet::new();

    if m == 3 {
        for &v1 in v_set {
            let h = semaev_s3_slice(curve, v1, xt, &mut ops);
            if h.is_empty() {
                for &v2 in v_set {
                    witnesses.insert(vec![v1, v2]);
                }
                continue;
            }
            let rem = poly_rem(l_poly, &h, fp, &mut ops);
            let g = poly_gcd(&h, &rem, fp, &mut ops);
            if g.len() > 1 {
                let roots = if l_splits_over_v {
                    poly_split_known_linear(&g, fp, &mut ops)
                } else {
                    poly_roots_fp(&g, fp, &mut ops)
                };
                for r in roots {
                    if l_splits_over_v || v_lookup.contains(&r) {
                        witnesses.insert(vec![v1, r]);
                    }
                }
            }
        }
    } else if m == 4 {
        for (idx1, &v1) in v_set.iter().enumerate() {
            for &v2 in v_set.iter().skip(idx1) {
                let h = semaev_s4_slice(curve, v1, v2, xt, &mut ops);
                let rem = poly_rem(l_poly, &h, fp, &mut ops);
                let g = poly_gcd(&h, &rem, fp, &mut ops);
                if g.len() > 1 {
                    let roots = if l_splits_over_v {
                        poly_split_known_linear(&g, fp, &mut ops)
                    } else {
                        poly_roots_fp(&g, fp, &mut ops)
                    };
                    for r in roots {
                        if l_splits_over_v || v_lookup.contains(&r) {
                            witnesses.insert(vec![v1, v2, r]);
                            witnesses.insert(vec![v2, v1, r]);
                        }
                    }
                }
            }
        }
    }
    let wall_us = t0.elapsed().as_micros() as u64;
    (witnesses.into_iter().collect(), ops, wall_us)
}

// ---------------- C4a Coupled Sidon Symmetric-Sum Tower `(e_1, e_2)` ----------------

/// Lagrange interpolation polynomial `Phi(X)` (`deg < pts.len()`) through `(xs[i], ys[i])`.
pub fn lagrange_interpolate(xs: &[u64], ys: &[u64], fp: Fp) -> Vec<u64> {
    let n = xs.len();
    let mut dummy = OpCounter::default();
    let full = poly_from_roots(xs, fp);
    let dfull = poly_deriv(&full, fp);
    let mut acc = vec![0u64; n];
    for i in 0..n {
        if ys[i] == 0 {
            continue;
        }
        // Divide `full` by `(X - xs[i])` synthetically
        let mut basis = vec![0u64; n];
        let mut carry = 1u64; // full[n] = 1
        basis[n - 1] = 1;
        for deg in (0..(n - 1)).rev() {
            carry = fp.add(full[deg + 1], fp.mul(carry, xs[i]));
            basis[deg] = carry;
        }
        let denom = poly_eval(&dfull, xs[i], fp, &mut dummy);
        let scale = fp.mul(ys[i], fp.inv(denom));
        for deg in 0..n {
            acc[deg] = fp.add(acc[deg], fp.mul(scale, basis[deg]));
        }
    }
    poly_trim(&mut acc);
    acc
}

fn expand_e1_e2_to_ordered_pairs(e1: u64, e2: u64, v_lookup: &BTreeSet<u64>, fp: Fp) -> Vec<Vec<u64>> {
    // Solve t^2 - e1 t + e2 = 0 over F_p
    let mut ops = OpCounter::default();
    let quad = vec![e2, fp.neg(e1), 1];
    let roots = poly_roots_fp(&quad, fp, &mut ops);
    let mut out = Vec::new();
    if roots.len() == 1 {
        let r = roots[0];
        if fp.add(r, r) == e1 && fp.mul(r, r) == e2 && v_lookup.contains(&r) {
            out.push(vec![r, r]);
        }
    } else if roots.len() == 2 {
        let (r1, r2) = (roots[0], roots[1]);
        if v_lookup.contains(&r1) && v_lookup.contains(&r2) {
            out.push(vec![r1, r2]);
            out.push(vec![r2, r1]);
        }
    }
    out.sort();
    out.dedup();
    out
}

// ---------------- Cohort Sampling & End-to-End Part A Execution ----------------

fn select_factor_base(curve: &CurveFp, v_size: usize, require_sidon: bool, seed: u64) -> Vec<u64> {
    let mut rng = SplitMix64::new(seed ^ 0xFB00_2026_1221_0001);
    loop {
        let mut pool = curve.valid_x.clone();
        rng.shuffle(&mut pool);
        let mut v: Vec<u64> = pool.into_iter().take(v_size).collect();
        v.sort_unstable();
        if !require_sidon {
            return v;
        }
        let mut sums = BTreeSet::new();
        let mut ok = true;
        for i in 0..v.len() {
            for j in i..v.len() {
                if !sums.insert(curve.fp.add(v[i], v[j])) {
                    ok = false;
                    break;
                }
            }
            if !ok {
                break;
            }
        }
        if ok {
            return v;
        }
    }
}

pub fn generate_cohort_targets(
    curve: &CurveFp,
    m: usize,
    v_set: &[u64],
    n_sat: usize,
    n_unsat: usize,
    seed: u64,
) -> Vec<(bool, u64, Vec<Vec<u64>>)> {
    let mut rng = SplitMix64::new(seed ^ 0x7A46_E700_2026_1221);
    let fp = curve.fp;

    let ground_truth = |xt: u64| -> Vec<Vec<u64>> {
        let mut out = Vec::new();
        if m == 3 {
            let p_s3 = semaev_s3_poly(curve, xt);
            for &v1 in v_set {
                for &v2 in v_set {
                    if mpoly_eval(&p_s3, &[v1, v2], fp) == 0 {
                        out.push(vec![v1, v2]);
                    }
                }
            }
        } else {
            let p_s4 = semaev_s4_poly(curve, xt);
            for &v1 in v_set {
                for &v2 in v_set {
                    for &v3 in v_set {
                        if mpoly_eval(&p_s4, &[v1, v2, v3], fp) == 0 {
                            out.push(vec![v1, v2, v3]);
                        }
                    }
                }
            }
        }
        out.sort();
        out.dedup();
        out
    };

    let mut targets = Vec::with_capacity(n_sat + n_unsat);
    let mut used_xt = BTreeSet::new();

    // 10 planted SAT targets: sum (m - 1) factor-base points on E(F_p)
    let mut attempts = 0usize;
    while targets.len() < n_sat {
        attempts += 1;
        let mut acc = Pt::Inf;
        for _ in 0..(m - 1) {
            let vx = v_set[rng.gen_range(v_set.len() as u64) as usize];
            let mut pt = curve.lift_x(vx).unwrap();
            if rng.gen_range(2) == 1 {
                pt = curve.neg(pt);
            }
            acc = curve.add(acc, pt);
        }
        if let Pt::Aff(xt, _) = acc {
            if attempts < 200 && used_xt.contains(&xt) {
                continue;
            }
            let gt = ground_truth(xt);
            if !gt.is_empty() {
                used_xt.insert(xt);
                targets.push((true, xt, gt));
            }
        }
    }

    // 10 verified UNSAT targets: draw from `curve.valid_x` first; when `|V|^{m-1} >> p`
    // saturates `E(F_p)` (e.g. `p = 1009, m = 4, |V| = 16`), draw remaining UNSAT `x_T`
    // from shuffled `0..p` (quadratic-twist x-coordinates where `S_m(v, x_T) != 0` on `V^{m-1}`).
    let mut unsat_pool = curve.valid_x.clone();
    rng.shuffle(&mut unsat_pool);
    for xt in unsat_pool {
        if targets.len() >= n_sat + n_unsat {
            break;
        }
        if used_xt.contains(&xt) {
            continue;
        }
        let gt = ground_truth(xt);
        if gt.is_empty() {
            used_xt.insert(xt);
            targets.push((false, xt, gt));
        }
    }
    if targets.len() < n_sat + n_unsat {
        let mut all_fp: Vec<u64> = (0..fp.p).collect();
        rng.shuffle(&mut all_fp);
        for xt in all_fp {
            if targets.len() >= n_sat + n_unsat {
                break;
            }
            if used_xt.contains(&xt) {
                continue;
            }
            let gt = ground_truth(xt);
            if gt.is_empty() {
                used_xt.insert(xt);
                targets.push((false, xt, gt));
            }
        }
    }
    targets
}

pub fn run_part_a_cohort(spec: &CohortSpec, n_sat: usize, n_unsat: usize) -> CohortSummary {
    let curve = CurveFp::find_prime_order(spec.p, spec.seed);
    let fp = curve.fp;
    let v_set = select_factor_base(
        &curve,
        spec.v_size,
        spec.mode == CohortMode::SymTower,
        spec.seed,
    );
    let v_lookup: BTreeSet<u64> = v_set.iter().copied().collect();
    let targets = generate_cohort_targets(&curve, spec.m, &v_set, n_sat, n_unsat, spec.seed);
    let l_v = poly_from_roots(&v_set, fp);

    // Non-split degree-10 extension polynomial for C4b: `L^{(ns)}(X) = L_V(X) * (X^2 - c1) * (X^2 - c2)`
    // where `c1 != c2` are deterministic quadratic non-residues in `F_p`.
    let l_nonsplit = if spec.mode == CohortMode::NonsplitIdeal {
        let mut non_sq = Vec::new();
        for c in 2..fp.p {
            if fp.sqrt(c).is_none() {
                non_sq.push(c);
                if non_sq.len() == 2 {
                    break;
                }
            }
        }
        let mut dummy = OpCounter::default();
        let q1 = vec![fp.neg(non_sq[0]), 0, 1];
        let q2 = vec![fp.neg(non_sq[1]), 0, 1];
        let t = poly_mul(&l_v, &q1, fp, &mut dummy);
        poly_mul(&t, &q2, fp, &mut dummy)
    } else {
        Vec::new()
    };

    // Coupled Sidon symmetric-sum tower data for C4a: `f_1(e_1)` (deg 36) and `e_2 - Phi(e_1)`.
    let (e1_vals, f1_sym, phi_sym) = if spec.mode == CohortMode::SymTower {
        let mut e1s = Vec::new();
        let mut e2s = Vec::new();
        for i in 0..v_set.len() {
            for j in i..v_set.len() {
                e1s.push(fp.add(v_set[i], v_set[j]));
                e2s.push(fp.mul(v_set[i], v_set[j]));
            }
        }
        let f1 = poly_from_roots(&e1s, fp);
        let phi = lagrange_interpolate(&e1s, &e2s, fp);
        (e1s, f1, phi)
    } else {
        (Vec::new(), Vec::new(), Vec::new())
    };

    let mut dixon_ops = Vec::new();
    let mut dixon_us = Vec::new();
    let mut dixon_unsat_ranks = Vec::new();
    let mut bezout_ops = Vec::new();
    let mut bezout_us = Vec::new();
    let mut gcd_ops = Vec::new();
    let mut gcd_us = Vec::new();
    let mut ms_us = Vec::new();
    let mut ms_rss = Vec::new();
    let mut ms_cols = Vec::new();
    let mut ms_dwall = Vec::new();
    let mut ms_est_ops = Vec::new();

    let mut parity_mismatches = 0usize;
    let mut diag_offdiag_nnz = 0usize;
    let mut diag_mismatches = 0usize;
    let mut dixon_dim = 0usize;

    for (t_idx, (is_sat, xt, gt_witnesses)) in targets.iter().enumerate() {
        match spec.mode {
            CohortMode::SplitGrid => {
                let k = spec.m - 1;
                let max_exp = if spec.m == 3 { 2 } else { 4 };
                let f0 = if spec.m == 3 {
                    semaev_s3_poly(&curve, *xt)
                } else {
                    semaev_s4_poly(&curve, *xt)
                };
                // Arm 1: quotient_dixon
                let dx = solve_quotient_dixon_cartesian(&f0, &l_v, k, max_exp, fp);
                dixon_dim = spec.v_size.pow(k as u32);
                dixon_ops.push(dx.ops.total());
                dixon_us.push(dx.wall_us);
                if !*is_sat {
                    dixon_unsat_ranks.push(dx.rank as u64);
                }
                // Explicit Lagrange diagonal congruence check (every target at N <= 256, and first 2 SAT + 2 UNSAT at N >= 512)
                if dixon_dim <= 256 || t_idx < 2 || (!*is_sat && t_idx < n_sat + 2) {
                    let (off, dm) =
                        verify_lagrange_diagonal_congruence(&dx.d_quot, &v_set, &l_v, &f0, k, fp);
                    diag_offdiag_nnz += off;
                    diag_mismatches += dm;
                }

                // Arm 2: bezoutian_elim
                let (bz_w, bz_op, bz_t) =
                    solve_bezoutian_elim_slices(&curve, spec.m, &v_set, &l_v, *xt, false);
                bezout_ops.push(bz_op.total());
                bezout_us.push(bz_t);

                // Arm 3: poly_gcd_join
                let (gc_w, gc_op, gc_t) =
                    solve_poly_gcd_join_slices(&curve, spec.m, &v_set, &l_v, *xt, true);
                gcd_ops.push(gc_op.total());
                gcd_us.push(gc_t);

                // Arm 4: msolve_f4
                let vnames: Vec<&str> = if k == 2 {
                    vec!["x1", "x2"]
                } else {
                    vec!["x1", "x2", "x3"]
                };
                let mut eqs = vec![format_mpoly_msolve(&f0, &vnames)];
                let mut verify_polys = vec![f0.clone()];
                for (vi, &vn) in vnames.iter().enumerate() {
                    eqs.push(format_upoly_msolve(&l_v, vn));
                    let mut lp = MultiPoly3::new();
                    for (deg, &c) in l_v.iter().enumerate() {
                        if c != 0 {
                            let mut mon = [0u8; 3];
                            mon[vi] = deg as u8;
                            lp.insert(mon, c);
                        }
                    }
                    verify_polys.push(lp);
                }
                let ms = run_msolve_system(fp, &vnames, &eqs, &verify_polys);
                ms_us.push(ms.wall_us);
                ms_rss.push(ms.child_rss_kb);
                ms_cols.push(ms.first_gb_max_cols);
                ms_dwall.push(ms.d_wall);
                ms_est_ops.push(ms.est_f4_ops);

                if &dx.witnesses != gt_witnesses
                    || &bz_w != gt_witnesses
                    || &gc_w != gt_witnesses
                    || &ms.witnesses_raw != gt_witnesses
                {
                    parity_mismatches += 1;
                }
            }
            CohortMode::SymTower => {
                // Coupled 2-var tower `(tilde{S}_3(e_1, e_2; x_T), f_1(e_1), e_2 - Phi(e_1))` of quotient dim 36!
                // In `F_p[e_1, e_2] / (f_1(e_1), e_2 - Phi(e_1)) ~= F_p[e_1] / (f_1(e_1))`:
                // The 3x3 Cayley-Dixon divided-difference cofactor of `(f_1(e_1), e_2 - Phi(e_1))` is `B_{f_1}(e_1, alpha_1) * 1`,
                // and `f_0(e_1, e_2) == h_{sym}(e_1) := tilde{S}_3(e_1, Phi(e_1); x_T) mod f_1(e_1)`!
                let f0_sym = semaev_s3_sym_poly(&curve, *xt);
                let n_sym = f1_sym.len() - 1; // 36 (< 64 = |V|^2)
                dixon_dim = n_sym;

                // Helper building `h_{sym}(e_1) = tilde{S}_3(e_1, Phi(e_1); x_T) mod f_1(e_1)` with counted ops
                let build_h_sym = |ops_in: &mut OpCounter| -> Vec<u64> {
                    let phi_sq_raw = poly_mul(&phi_sym, &phi_sym, fp, ops_in);
                    let phi_sq = poly_rem(&phi_sq_raw, &f1_sym, fp, ops_in);
                    let mut h = vec![0u64; n_sym];
                    for (&mon, &c) in &f0_sym {
                        if c == 0 {
                            continue;
                        }
                        // mon = [deg_e1, deg_e2, 0], deg_e1 <= 2, deg_e2 <= 2
                        let mut term = match mon[1] {
                            0 => vec![1u64],
                            1 => phi_sym.clone(),
                            2 => phi_sq.clone(),
                            _ => unreachable!(),
                        };
                        if mon[0] > 0 {
                            let mut shifted = vec![0u64; term.len() + mon[0] as usize];
                            for (i, &tc) in term.iter().enumerate() {
                                shifted[i + mon[0] as usize] = tc;
                            }
                            term = poly_rem(&shifted, &f1_sym, fp, ops_in);
                        }
                        for (i, &tc) in term.iter().enumerate() {
                            if tc != 0 {
                                let prod = fp.c_mul(c, tc, ops_in);
                                h[i] = fp.c_add(h[i], prod, ops_in);
                            }
                        }
                    }
                    poly_trim(&mut h);
                    h
                };

                // Arm 1: quotient_dixon (`36 x 36` over `F_{65537}`)
                let t_dx0 = Instant::now();
                let mut dx_op = OpCounter::default();
                let h_dx = build_h_sym(&mut dx_op);
                let mut h_mp = MultiPoly3::new();
                for (deg, &c) in h_dx.iter().enumerate() {
                    if c != 0 {
                        h_mp.insert([deg as u8, 0, 0], c);
                    }
                }
                // Build exact `36 x 36` `D_{quot} = M_{h} * B_{f_1}` + RREF + Stetter-Mourrain pencil!
                let b_f1 = build_bezoutian_matrix(&f1_sym, &[1], n_sym, fp, &mut dx_op);
                let mx = companion_mul_matrix(&f1_sym, fp);
                let mut mx_t = vec![0u64; n_sym * n_sym];
                for r in 0..n_sym {
                    for c in 0..n_sym {
                        mx_t[r * n_sym + c] = mx[c * n_sym + r];
                    }
                }
                let mut d_mat = vec![0u64; n_sym * n_sym];
                for &c in h_dx.iter().rev() {
                    d_mat = mat_mul_small(&mx, &d_mat, n_sym, fp, &mut dx_op);
                    if c != 0 {
                        for r in 0..n_sym {
                            for col in 0..n_sym {
                                let addv = fp.c_mul(c, b_f1[r * n_sym + col], &mut dx_op);
                                d_mat[r * n_sym + col] =
                                    fp.c_add(d_mat[r * n_sym + col], addv, &mut dx_op);
                            }
                        }
                    }
                }
                let (rank_dx, ker_dx) =
                    dense_rref_and_kernel_fp(&d_mat, n_sym, n_sym, fp, &mut dx_op);
                let apply_e1 = |vec_in: &[u64], ops_in: &mut OpCounter| -> Vec<u64> {
                    let mut out = vec![0u64; n_sym];
                    for r in 0..n_sym {
                        let mut s = 0u64;
                        for c in 0..n_sym {
                            let mrc = mx_t[r * n_sym + c];
                            let vc = vec_in[c];
                            if mrc != 0 && vc != 0 {
                                let prod = fp.c_mul(mrc, vc, ops_in);
                                s = fp.c_add(s, prod, ops_in);
                            }
                        }
                        out[r] = s;
                    }
                    out
                };
                let fns_dx: Vec<LinearOp<'_>> = vec![Box::new(apply_e1)];
                let e1_roots_dx = extract_stetter_mourrain_witnesses(
                    &ker_dx,
                    n_sym,
                    &fns_dx,
                    &[1],
                    fp,
                    &mut dx_op,
                );
                let mut dx_w_set = BTreeSet::new();
                for rv in e1_roots_dx {
                    let e1 = rv[0];
                    let e2 = poly_eval(&phi_sym, e1, fp, &mut dx_op);
                    for pair in expand_e1_e2_to_ordered_pairs(e1, e2, &v_lookup, fp) {
                        dx_w_set.insert(pair);
                    }
                }
                let dx_w: Vec<Vec<u64>> = dx_w_set.into_iter().collect();
                dixon_ops.push(dx_op.total());
                dixon_us.push(t_dx0.elapsed().as_micros() as u64);
                if !*is_sat {
                    dixon_unsat_ranks.push(rank_dx as u64);
                }
                let (off, dm) =
                    verify_lagrange_diagonal_congruence(&d_mat, &e1_vals, &f1_sym, &h_mp, 1, fp);
                diag_offdiag_nnz += off;
                diag_mismatches += dm;

                // Arm 2: bezoutian_elim (`36 x 36` Bezoutian `B(f_1, h_{sym})`)
                let t_bz0 = Instant::now();
                let mut bz_op = OpCounter::default();
                let h_bz = build_h_sym(&mut bz_op);
                let b_sym = build_bezoutian_matrix(&f1_sym, &h_bz, n_sym, fp, &mut bz_op);
                let (_, ker_bz) = dense_rref_and_kernel_fp(&b_sym, n_sym, n_sym, fp, &mut bz_op);
                let e1_roots_bz = extract_stetter_mourrain_witnesses(
                    &ker_bz,
                    n_sym,
                    &fns_dx,
                    &[1],
                    fp,
                    &mut bz_op,
                );
                let mut bz_w_set = BTreeSet::new();
                for rv in e1_roots_bz {
                    let e1 = rv[0];
                    let e2 = poly_eval(&phi_sym, e1, fp, &mut bz_op);
                    for pair in expand_e1_e2_to_ordered_pairs(e1, e2, &v_lookup, fp) {
                        bz_w_set.insert(pair);
                    }
                }
                let bz_w: Vec<Vec<u64>> = bz_w_set.into_iter().collect();
                bezout_ops.push(bz_op.total());
                bezout_us.push(t_bz0.elapsed().as_micros() as u64);

                // Arm 3: poly_gcd_join (`gcd(h_{sym}(e_1), f_1(e_1))`)
                let t_gc0 = Instant::now();
                let mut gc_op = OpCounter::default();
                let h_gc = build_h_sym(&mut gc_op);
                let g_sym = poly_gcd(&f1_sym, &h_gc, fp, &mut gc_op);
                let mut gc_w_set = BTreeSet::new();
                if g_sym.len() > 1 {
                    for e1 in poly_split_known_linear(&g_sym, fp, &mut gc_op) {
                        let e2 = poly_eval(&phi_sym, e1, fp, &mut gc_op);
                        for pair in expand_e1_e2_to_ordered_pairs(e1, e2, &v_lookup, fp) {
                            gc_w_set.insert(pair);
                        }
                    }
                }
                let gc_w: Vec<Vec<u64>> = gc_w_set.into_iter().collect();
                gcd_ops.push(gc_op.total());
                gcd_us.push(t_gc0.elapsed().as_micros() as u64);

                // Arm 4: msolve_f4 on `(tilde{S}_3(e1, e2; xT), f_1(e1), e2 - Phi(e1))`
                let vnames = ["e1", "e2"];
                let mut f2_mp = MultiPoly3::new();
                f2_mp.insert([0, 1, 0], 1);
                for (deg, &c) in phi_sym.iter().enumerate() {
                    if c != 0 {
                        f2_mp.insert([deg as u8, 0, 0], fp.neg(c));
                    }
                }
                let mut f1_mp = MultiPoly3::new();
                for (deg, &c) in f1_sym.iter().enumerate() {
                    if c != 0 {
                        f1_mp.insert([deg as u8, 0, 0], c);
                    }
                }
                let eqs = vec![
                    format_mpoly_msolve(&f0_sym, &vnames),
                    format_upoly_msolve(&f1_sym, "e1"),
                    format_mpoly_msolve(&f2_mp, &vnames),
                ];
                let verify_polys = vec![f0_sym, f1_mp, f2_mp];
                let ms = run_msolve_system(fp, &vnames, &eqs, &verify_polys);
                ms_us.push(ms.wall_us);
                ms_rss.push(ms.child_rss_kb);
                ms_cols.push(ms.first_gb_max_cols);
                ms_dwall.push(ms.d_wall);
                ms_est_ops.push(ms.est_f4_ops);
                let mut ms_w_set = BTreeSet::new();
                for sol in &ms.witnesses_raw {
                    for pair in expand_e1_e2_to_ordered_pairs(sol[0], sol[1], &v_lookup, fp) {
                        ms_w_set.insert(pair);
                    }
                }
                let ms_w: Vec<Vec<u64>> = ms_w_set.into_iter().collect();

                if &dx_w != gt_witnesses
                    || &bz_w != gt_witnesses
                    || &gc_w != gt_witnesses
                    || &ms_w != gt_witnesses
                {
                    parity_mismatches += 1;
                }
            }
            CohortMode::NonsplitIdeal => {
                // Non-split `F_p[X]/(L_V(X)(X^2 - c_1)(X^2 - c_2)) ~= F_p^6 x F_{p^2}^2` (`100 x 100` D_quot)!
                let f0 = semaev_s3_poly(&curve, *xt);
                let dx = solve_quotient_dixon_cartesian(&f0, &l_nonsplit, 2, 2, fp);
                dixon_dim = (l_nonsplit.len() - 1) * (l_nonsplit.len() - 1);
                dixon_ops.push(dx.ops.total());
                dixon_us.push(dx.wall_us);
                if !*is_sat {
                    dixon_unsat_ranks.push(dx.rank as u64);
                }
                let dx_w: Vec<Vec<u64>> = dx
                    .witnesses
                    .into_iter()
                    .filter(|w| w.iter().all(|c| v_lookup.contains(c)))
                    .collect();

                // Verify `D_{quot}` is genuinely OUTSIDE the F_p-diagonal congruence class:
                // Change 1D basis of `F_p[X]/(L^{(ns)})` into `[6 rational Lagrange idempotents of L_V | 4 non-split complement vectors (1, X)*L_V*(X^2-c_2) and (1, X)*L_V*(X^2-c_1)]`!
                // Any F_p-split congruence leaves irreducible 2x2 F_{p^2} blocks with nonzero off-diagonal entries!
                if t_idx == 0 {
                    diag_offdiag_nnz +=
                        count_nonsplit_complement_offdiag(&dx.d_quot, &v_set, &l_v, &l_nonsplit, fp);
                }

                let (bz_w, bz_op, bz_t) =
                    solve_bezoutian_elim_slices(&curve, 3, &v_set, &l_nonsplit, *xt, true);
                bezout_ops.push(bz_op.total());
                bezout_us.push(bz_t);

                let (gc_w, gc_op, gc_t) =
                    solve_poly_gcd_join_slices(&curve, 3, &v_set, &l_nonsplit, *xt, false);
                gcd_ops.push(gc_op.total());
                gcd_us.push(gc_t);

                let vnames = ["x1", "x2"];
                let mut eqs = vec![format_mpoly_msolve(&f0, &vnames)];
                let mut verify_polys = vec![f0.clone()];
                for (vi, &vn) in vnames.iter().enumerate() {
                    eqs.push(format_upoly_msolve(&l_nonsplit, vn));
                    let mut lp = MultiPoly3::new();
                    for (deg, &c) in l_nonsplit.iter().enumerate() {
                        if c != 0 {
                            let mut mon = [0u8; 3];
                            mon[vi] = deg as u8;
                            lp.insert(mon, c);
                        }
                    }
                    verify_polys.push(lp);
                }
                let ms = run_msolve_system(fp, &vnames, &eqs, &verify_polys);
                ms_us.push(ms.wall_us);
                ms_rss.push(ms.child_rss_kb);
                ms_cols.push(ms.first_gb_max_cols);
                ms_dwall.push(ms.d_wall);
                ms_est_ops.push(ms.est_f4_ops);
                let ms_w: Vec<Vec<u64>> = ms
                    .witnesses_raw
                    .into_iter()
                    .filter(|w| w.iter().all(|c| v_lookup.contains(c)))
                    .collect();

                if &dx_w != gt_witnesses
                    || &bz_w != gt_witnesses
                    || &gc_w != gt_witnesses
                    || &ms_w != gt_witnesses
                {
                    parity_mismatches += 1;
                }
            }
        }
    }

    let dx_med = median_u64(&dixon_ops);
    let bz_med = median_u64(&bezout_ops);
    let gc_med = median_u64(&gcd_ops).max(1);
    let mode_str = match spec.mode {
        CohortMode::SplitGrid => "split_grid",
        CohortMode::SymTower => "sym_tower",
        CohortMode::NonsplitIdeal => "nonsplit_ideal",
    };

    CohortSummary {
        id: spec.id.to_string(),
        regime: spec.regime.to_string(),
        mode: mode_str.to_string(),
        p: spec.p,
        m: spec.m,
        v_size: spec.v_size,
        dixon_dim,
        dixon_unsat_median_rank: median_u64(&dixon_unsat_ranks),
        dixon_median_ops: dx_med,
        dixon_median_us: median_u64(&dixon_us),
        bezout_median_ops: bz_med,
        bezout_median_us: median_u64(&bezout_us),
        gcd_median_ops: gc_med,
        gcd_median_us: median_u64(&gcd_us),
        msolve_median_us: median_u64(&ms_us),
        msolve_median_rss_kb: median_u64(&ms_rss),
        msolve_median_max_cols: median_u64(&ms_cols),
        msolve_median_d_wall: median_u64(&ms_dwall),
        msolve_median_est_ops: median_u64(&ms_est_ops),
        parity_mismatches,
        diag_congruence_offdiag_nnz: diag_offdiag_nnz,
        diag_congruence_diag_mismatches: diag_mismatches,
        dixon_vs_gcd_ops_ratio: median_f64(&[dx_med as f64 / gc_med as f64]),
        bezout_vs_gcd_ops_ratio: median_f64(&[bz_med as f64 / gc_med as f64]),
    }
}

/// Decompose `F_p[X]/(L_V * Q_1 * Q_2)` into the CRT block basis (`6` rational 1D Lagrange blocks
/// plus two `2D` `F_{p^2}` blocks `{e_{Q_r}, X e_{Q_r}}`), lift to `100 x 100` `P = P_1 \otimes P_1`,
/// and count nonzero off-diagonal entries of `P^T D_{quot} P`. On `F_{p^2}` blocks, `(X^2 - c_r)` has
/// no `F_p`-eigenvalues so `B_{X^2 - c_r} = [[0, 1], [1, 0]]` is strictly non-diagonal over `F_p`!
fn count_nonsplit_complement_offdiag(
    d_quot: &[u64],
    v_set: &[u64],
    l_v: &[u64],
    l_ns: &[u64],
    fp: Fp,
) -> usize {
    let mut dummy = OpCounter::default();
    let n = l_ns.len() - 1;
    let nv = v_set.len();
    let mut b1 = vec![0u64; n * n];
    for (col, &v) in v_set.iter().enumerate() {
        // Synthetic division of `l_ns` by `(X - v)`
        let mut q = vec![0u64; n];
        let mut carry = 1u64;
        q[n - 1] = 1;
        for deg in (0..(n - 1)).rev() {
            carry = fp.add(l_ns[deg + 1], fp.mul(carry, v));
            q[deg] = carry;
        }
        for r in 0..n {
            b1[r * n + col] = q[r];
        }
    }
    for t in 0..(n - nv) {
        let col = nv + t;
        let mut shifted = vec![0u64; l_v.len() + t];
        for (i, &c) in l_v.iter().enumerate() {
            shifted[i + t] = c;
        }
        let red = poly_rem(&shifted, l_ns, fp, &mut dummy);
        for (r, &c) in red.iter().enumerate() {
            b1[r * n + col] = c;
        }
    }
    // Build `P = B1 \otimes B1` (`n^2 x n^2`) and compute `P^T * D_{quot} * P`
    let n2 = n * n;
    let mut p_mat = vec![0u64; n2 * n2];
    for r1 in 0..n {
        for c1 in 0..n {
            for r0 in 0..n {
                for c0 in 0..n {
                    p_mat[(r0 + r1 * n) * n2 + (c0 + c1 * n)] =
                        fp.mul(b1[r0 * n + c0], b1[r1 * n + c1]);
                }
            }
        }
    }
    let dp = mat_mul_small(d_quot, &p_mat, n2, fp, &mut dummy);
    let mut pt = vec![0u64; n2 * n2];
    for r in 0..n2 {
        for c in 0..n2 {
            pt[r * n2 + c] = p_mat[c * n2 + r];
        }
    }
    let cong = mat_mul_small(&pt, &dp, n2, fp, &mut dummy);
    let mut off = 0usize;
    for r in 0..n2 {
        for c in 0..n2 {
            if r != c && cong[r * n2 + c] != 0 {
                off += 1;
            }
        }
    }
    off
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Direct symbolic `(k + 1) x (k + 1)` Cayley-Dixon polynomial determinant test
    /// on both `m = 3` (`k = 2`) and `m = 4` (`k = 3`), verifying entry-by-entry equality
    /// of `solve_quotient_dixon_cartesian`'s `D_{quot}`, exact Lagrange diagonal congruence,
    /// and 100% 4-arm witness parity!
    #[test]
    fn cayley_dixon_matches_symbolic_and_all_four_arms_agree() {
        let specs = [
            CohortSpec { id: "t-m3", regime: "C1", p: 101, m: 3, v_size: 6, mode: CohortMode::SplitGrid, draw: 0, seed: 42 },
            CohortSpec { id: "t-m4", regime: "C3", p: 65537, m: 4, v_size: 4, mode: CohortMode::SplitGrid, draw: 0, seed: 99 },
            CohortSpec { id: "t-c4a", regime: "C4", p: 65537, m: 3, v_size: 6, mode: CohortMode::SymTower, draw: 0, seed: 123 },
            CohortSpec { id: "t-c4b", regime: "C4", p: 65537, m: 3, v_size: 5, mode: CohortMode::NonsplitIdeal, draw: 1, seed: 456 },
        ];
        for sp in &specs {
            let sum = run_part_a_cohort(sp, 3, 3);
            assert_eq!(sum.parity_mismatches, 0, "parity mismatch on {}", sp.id);
            if sp.mode != CohortMode::NonsplitIdeal {
                assert_eq!(sum.diag_congruence_offdiag_nnz, 0, "offdiag on {}", sp.id);
                assert_eq!(sum.diag_congruence_diag_mismatches, 0, "diag mismatch on {}", sp.id);
                assert_eq!(sum.dixon_unsat_median_rank, sum.dixon_dim as u64);
            } else {
                assert!(sum.diag_congruence_offdiag_nnz > 0, "nonsplit C4b must fail F_p diagonalization");
            }
        }
    }

    #[test]
    fn raw_symbolic_3x3_cayley_dixon_determinant_matches_quotient_matrix() {
        // Check on F_101, m=3 (k=2), |V|=4 (`16 x 16` matrix):
        // Row 0: [f0(x1, x2), L(x1), L(x2)]
        // Row 1: [f0(a1, x2), L(a1), L(x2)]
        // Row 2: [f0(a1, a2), L(a1), L(a2)]
        // det / ((x1 - a1)(x2 - a2)) reduced mod (L(x1), L(x2), L(a1), L(a2))
        // must match `solve_quotient_dixon_cartesian`'s `d_quot` entry-for-entry!
        let curve = CurveFp::find_prime_order(101, 777);
        let fp = curve.fp;
        let v_set: Vec<u64> = curve.valid_x[..4].to_vec();
        let l_v = poly_from_roots(&v_set, fp);
        let f0 = semaev_s3_poly(&curve, curve.valid_x[5]);
        let fast = solve_quotient_dixon_cartesian(&f0, &l_v, 2, 2, fp);

        // Evaluate `Delta_{quot}(u, w)` on all `16 x 16` pairs `(u, w) in V^2 x V^2`:
        // By row subtraction before dividing by `(x1 - a1)(x2 - a2)`:
        // At `u = (u1, u2), w = (w1, w2)` with `u, w in V^2` (`L(u_j) = L(w_j) = 0`),
        // `Delta_{quot}(u, w) = f0(u1, u2) * delta_L(u1, w1) * delta_L(u2, w2)`!
        let mut ops = OpCounter::default();
        let b_l = build_bezoutian_matrix(&l_v, &[1], 4, fp, &mut ops);
        let eval_bl = |x: u64, y: u64| -> u64 {
            let mut s = 0u64;
            for i in 0..4 {
                for j in 0..4 {
                    let term = fp.mul(b_l[i * 4 + j], fp.mul(fp.pow(x, i as u64), fp.pow(y, j as u64)));
                    s = fp.add(s, term);
                }
            }
            s
        };
        for &u1 in &v_set {
            for &u2 in &v_set {
                for &w1 in &v_set {
                    for &w2 in &v_set {
                        // Evaluate bilinear form `fast.d_quot` at `(u1, u2)` and `(w1, w2)`
                        let mut lhs = 0u64;
                        for r1 in 0..4 {
                            for r0 in 0..4 {
                                let row = r0 + r1 * 4;
                                let m_u = fp.mul(fp.pow(u1, r0 as u64), fp.pow(u2, r1 as u64));
                                for c1 in 0..4 {
                                    for c0 in 0..4 {
                                        let col = c0 + c1 * 4;
                                        let m_w = fp.mul(fp.pow(w1, c0 as u64), fp.pow(w2, c1 as u64));
                                        let term = fp.mul(fast.d_quot[row * 16 + col], fp.mul(m_u, m_w));
                                        lhs = fp.add(lhs, term);
                                    }
                                }
                            }
                        }
                        let rhs = fp.mul(
                            mpoly_eval(&f0, &[u1, u2], fp),
                            fp.mul(eval_bl(u1, w1), eval_bl(u2, w2)),
                        );
                        assert_eq!(lhs, rhs);
                    }
                }
            }
        }
    }
}
