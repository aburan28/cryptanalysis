//! Sparse 2-core pruning, exact Z/lZ Gaussian elimination (Panel 1 E2E DLP recovery),
//! and live counted sparse Wiedemann calibration (Panel 2 full-matrix LA).

use crate::cover::{TargetRelation, VerifiedRelation};
use crate::field::{inv_mod, Counters, OpCount};
use crate::rng::SplitMix64;

/// Harness conversion: 1 mod-l multiplication (64-bit, l ~ p^6/4) priced at 16 F_p mults
/// (matches jv_sieve_line_vs_rho_20261103) and 6 F_p additions (6-limb width).
pub const MOD_L_MUL_FP_EQUIV: u64 = 16;
pub const MOD_L_ADD_FP_EQUIV: u64 = 6;

#[inline]
fn add_mod_l(a: u64, b: u64, l: u64) -> u64 {
    let s = a as u128 + b as u128;
    (if s >= l as u128 { s - l as u128 } else { s }) as u64
}

#[inline]
fn sub_mod_l(a: u64, b: u64, l: u64) -> u64 {
    if a >= b { a - b } else { a + (l - b) }
}

#[inline]
fn mul_mod_l(a: u64, b: u64, l: u64) -> u64 {
    ((a as u128 * b as u128) % l as u128) as u64
}

fn coeff_mod_l(c: i32, l: u64) -> u64 {
    if c >= 0 {
        (c as u64) % l
    } else {
        let a = ((-c) as u64) % l;
        if a == 0 { 0 } else { l - a }
    }
}

/// Prune degree-0/1 singleton columns (exact 2-core of the sparse relation matrix).
/// Returns indices of surviving columns and surviving rows.
pub fn prune_two_core(n_cols: usize, rows: &[VerifiedRelation]) -> (Vec<usize>, Vec<usize>) {
    let mut row_alive = vec![true; rows.len()];
    let mut col_alive = vec![true; n_cols];
    let mut col_deg = vec![0usize; n_cols];
    let mut col_rows: Vec<Vec<usize>> = vec![Vec::new(); n_cols];
    for (r_idx, r) in rows.iter().enumerate() {
        for &(c, val) in &r.terms {
            if val != 0 && c < n_cols {
                col_deg[c] += 1;
                col_rows[c].push(r_idx);
            }
        }
    }
    let mut queue: Vec<usize> = (0..n_cols).filter(|&c| col_deg[c] <= 1).collect();
    while let Some(c) = queue.pop() {
        if !col_alive[c] {
            continue;
        }
        col_alive[c] = false;
        for &r_idx in &col_rows[c] {
            if row_alive[r_idx] {
                row_alive[r_idx] = false;
                for &(c2, val) in &rows[r_idx].terms {
                    if val != 0 && c2 < n_cols && col_alive[c2] {
                        col_deg[c2] = col_deg[c2].saturating_sub(1);
                        if col_deg[c2] <= 1 {
                            queue.push(c2);
                        }
                    }
                }
            }
        }
    }
    let keep_cols: Vec<usize> = (0..n_cols).filter(|&c| col_alive[c]).collect();
    let keep_rows: Vec<usize> = (0..rows.len()).filter(|&r| row_alive[r]).collect();
    (keep_cols, keep_rows)
}

#[allow(dead_code)]
#[derive(Clone, Debug)]
pub struct E2eDlpSolve {
    pub k_rec: u64,
    pub matrix_rows: usize,
    pub matrix_cols: usize,
    pub core_rows: usize,
    pub core_cols: usize,
    pub la_ops: OpCount,
}

/// Exact Z/lZ Gaussian elimination for Panel 1 E2E DLP recovery:
/// Each relation has the form a*Phi(P) + b*Phi(Q) == sum c_i [Q_i].
/// Setting log(Phi(P)) = 1 yields sum c_i x_i - b * x_Q = a (mod l), uniquely recovering x_Q = k!
pub fn solve_e2e_dlp_mod_l(
    n_fb: usize,
    rels: &[TargetRelation],
    l: u64,
    cnt: &Counters,
) -> Option<E2eDlpSolve> {
    let start = cnt.snapshot();
    let vrels: Vec<VerifiedRelation> = rels
        .iter()
        .map(|r| VerifiedRelation {
            terms: r.terms.clone(),
        })
        .collect();
    let (core_cols, core_rows) = prune_two_core(n_fb, &vrels);

    let n_vars = n_fb + 1; // x_0..x_{n_fb-1}, x_Q
    let n_rows = rels.len();
    let mut mat = vec![vec![0u64; n_vars + 1]; n_rows]; // last col is RHS

    for (r_i, rel) in rels.iter().enumerate() {
        for &(c, val) in &rel.terms {
            mat[r_i][c] = add_mod_l(mat[r_i][c], coeff_mod_l(val, l), l);
        }
        mat[r_i][n_fb] = sub_mod_l(mat[r_i][n_fb], rel.b % l, l);
        mat[r_i][n_vars] = rel.a % l;
    }

    // Exact Gaussian elimination over Z/lZ with full counting
    let mut pivot_row = 0usize;
    let mut pivot_cols = Vec::with_capacity(n_vars);
    for col in 0..n_vars {
        let mut found = None;
        for (r, mrow) in mat.iter().enumerate().skip(pivot_row) {
            cnt.native(1);
            if mrow[col] != 0 {
                found = Some(r);
                break;
            }
        }
        let Some(pr) = found else {
            continue;
        };
        mat.swap(pivot_row, pr);
        let inv_p = inv_mod(mat[pivot_row][col], l);
        cnt.mul(MOD_L_MUL_FP_EQUIV * 4);
        cnt.add(MOD_L_ADD_FP_EQUIV * 4);
        for val in mat[pivot_row].iter_mut().take(n_vars + 1).skip(col) {
            if *val != 0 {
                cnt.mul(MOD_L_MUL_FP_EQUIV);
                *val = mul_mod_l(*val, inv_p, l);
            }
        }
        for r in 0..n_rows {
            if r == pivot_row {
                continue;
            }
            let factor = mat[r][col];
            if factor == 0 {
                continue;
            }
            mat[r][col] = 0;
            let (prow_slice, rrow_slice) = if r < pivot_row {
                let (a, b) = mat.split_at_mut(pivot_row);
                (&b[0], &mut a[r])
            } else {
                let (a, b) = mat.split_at_mut(r);
                (&a[pivot_row], &mut b[0])
            };
            for (rv, &pv) in rrow_slice
                .iter_mut()
                .zip(prow_slice.iter())
                .take(n_vars + 1)
                .skip(col + 1)
            {
                if pv != 0 {
                    cnt.mul(MOD_L_MUL_FP_EQUIV);
                    cnt.add(MOD_L_ADD_FP_EQUIV);
                    *rv = sub_mod_l(*rv, mul_mod_l(factor, pv, l), l);
                }
            }
        }
        pivot_cols.push((pivot_row, col));
        pivot_row += 1;
        if pivot_row == n_rows {
            break;
        }
    }

    // Extract x_Q (column n_fb) directly if it has a clean pivot row with no free-variable dependence!
    for &(r, c) in &pivot_cols {
        if c == n_fb {
            let clean = (0..n_vars).all(|j| j == c || mat[r][j] == 0);
            if clean {
                let k_rec = mat[r][n_vars];
                return Some(E2eDlpSolve {
                    k_rec,
                    matrix_rows: n_rows,
                    matrix_cols: n_vars,
                    core_rows: core_rows.len(),
                    core_cols: core_cols.len(),
                    la_ops: cnt.snapshot().sub(start),
                });
            }
        }
    }
    None
}

#[allow(dead_code)]
#[derive(Clone, Debug)]
pub struct SparseLaCalib {
    pub n_cols: usize,
    pub n_rows: usize,
    pub core_cols: usize,
    pub core_rows: usize,
    pub avg_row_weight: f64,
    pub sample_matvecs: usize,
    pub ops_per_matvec: OpCount,
    pub full_wiedemann_ops: OpCount,
}

/// Live sparse 2-core + Wiedemann linear-algebra calibration on an N_rel x |F| sparse matrix
/// matching the measured sieve relation weight `m` and prime subgroup order `l`.
pub fn calibrate_sparse_wiedemann(
    n_fb: usize,
    n_rows: usize,
    row_weight: usize,
    l: u64,
    sample_matvecs: usize,
    rng: &mut SplitMix64,
) -> SparseLaCalib {
    // Build a realistic sparse matrix with row weight `row_weight`
    let mut rels = Vec::with_capacity(n_rows);
    for _ in 0..n_rows {
        let mut terms = Vec::with_capacity(row_weight);
        for _ in 0..row_weight {
            let col = rng.gen_range_usize(n_fb);
            let sign = if (rng.next_u64() & 1) == 0 { 1i32 } else { -1i32 };
            terms.push((col, sign));
        }
        rels.push(VerifiedRelation { terms });
    }
    let (core_cols_v, core_rows_v) = prune_two_core(n_fb, &rels);
    let c_cols = core_cols_v.len().max(1);
    let c_rows = core_rows_v.len().max(1);

    // Compact core sparse matrix
    let mut col_map = vec![usize::MAX; n_fb];
    for (new_c, &old_c) in core_cols_v.iter().enumerate() {
        col_map[old_c] = new_c;
    }
    let mut sp_rows: Vec<Vec<(usize, u64)>> = Vec::with_capacity(c_rows);
    let mut total_nnz = 0usize;
    for &r_idx in &core_rows_v {
        let mut r = Vec::new();
        for &(old_c, val) in &rels[r_idx].terms {
            let nc = col_map[old_c];
            if nc != usize::MAX {
                r.push((nc, coeff_mod_l(val, l)));
            }
        }
        total_nnz += r.len();
        sp_rows.push(r);
    }

    // Run `sample_matvecs` live M^T (M v) products over Z/lZ counting EVERY mod-l mul, add, lookup!
    let cnt = Counters::new();
    let mut v: Vec<u64> = (0..c_cols).map(|_| rng.gen_range_u64(l)).collect();
    let mut y = vec![0u64; c_rows];
    let mut z = vec![0u64; c_cols];
    for _ in 0..sample_matvecs {
        for (ri, row) in sp_rows.iter().enumerate() {
            let mut acc = 0u64;
            for &(ci, cval) in row {
                cnt.native(1); // sparse index lookup
                cnt.mul(MOD_L_MUL_FP_EQUIV);
                cnt.add(MOD_L_ADD_FP_EQUIV);
                acc = add_mod_l(acc, mul_mod_l(cval, v[ci], l), l);
            }
            y[ri] = acc;
        }
        z.fill(0);
        for (ri, row) in sp_rows.iter().enumerate() {
            let yi = y[ri];
            for &(ci, cval) in row {
                cnt.native(1);
                cnt.mul(MOD_L_MUL_FP_EQUIV);
                cnt.add(MOD_L_ADD_FP_EQUIV);
                z[ci] = add_mod_l(z[ci], mul_mod_l(cval, yi, l), l);
            }
        }
        std::mem::swap(&mut v, &mut z);
    }
    let meas = cnt.snapshot();
    let ops_per_matvec = OpCount {
        fp_muls: meas.fp_muls / sample_matvecs as u64,
        fp_adds: meas.fp_adds / sample_matvecs as u64,
        native_ops: meas.native_ops / sample_matvecs as u64,
    };
    // Full Wiedemann: 2 * c_cols Krylov matvecs + Berlekamp-Massey (~2 * c_cols^2 mod-l ops)
    // + 1 * c_cols polynomial evaluation matvecs = 3 * c_cols matvecs total!
    let total_matvecs = (3 * c_cols) as u64;
    let bm_ops = (2 * c_cols * c_cols) as u64;
    let full_wiedemann_ops = OpCount {
        fp_muls: total_matvecs * ops_per_matvec.fp_muls + bm_ops * MOD_L_MUL_FP_EQUIV,
        fp_adds: total_matvecs * ops_per_matvec.fp_adds + bm_ops * MOD_L_ADD_FP_EQUIV,
        native_ops: total_matvecs * ops_per_matvec.native_ops + bm_ops,
    };

    SparseLaCalib {
        n_cols: n_fb,
        n_rows,
        core_cols: c_cols,
        core_rows: c_rows,
        avg_row_weight: total_nnz as f64 / c_rows as f64,
        sample_matvecs,
        ops_per_matvec,
        full_wiedemann_ops,
    }
}
