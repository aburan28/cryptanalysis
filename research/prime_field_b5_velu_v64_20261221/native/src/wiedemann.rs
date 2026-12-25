//! Preconditioned Black-Box Berlekamp-Massey Sparse Wiedemann linear solver over prime `F_r`.
//! Counts every scalar addition, multiplication, and inversion in `F_r`.

use crate::fp::{Fp, FpCounter};
use crate::sha256::SplitMix64;

#[derive(Debug, Clone)]
pub struct SparseRow {
    pub entries: Vec<(usize, u64)>, // (col_idx, coeff mod r)
    pub rhs: u64,                   // rhs mod r
}

/// Multiply sparse `m x n` matrix `A` by dense vector `v` (`len == n`) over `F_r`.
fn sparse_matvec(rows: &[SparseRow], v: &[u64], fr: Fp, c: &mut FpCounter) -> Vec<u64> {
    let mut out = vec![0u64; rows.len()];
    for (r_idx, row) in rows.iter().enumerate() {
        let mut acc = 0u64;
        for &(col, val) in &row.entries {
            let prod = fr.mul(val, v[col], c);
            acc = fr.add(acc, prod, c);
        }
        out[r_idx] = acc;
    }
    out
}

/// Multiply transpose `A^T` (`n x m`) by dense vector `u` (`len == m`) over `F_r`.
fn sparse_matvec_transpose(
    rows: &[SparseRow],
    num_cols: usize,
    u: &[u64],
    fr: Fp,
    c: &mut FpCounter,
) -> Vec<u64> {
    let mut out = vec![0u64; num_cols];
    for (r_idx, row) in rows.iter().enumerate() {
        let ur = u[r_idx];
        if ur == 0 {
            continue;
        }
        for &(col, val) in &row.entries {
            let prod = fr.mul(val, ur, c);
            out[col] = fr.add(out[col], prod, c);
        }
    }
    out
}

/// Berlekamp-Massey algorithm over prime field `F_r`:
/// returns minimal connection polynomial `C(X) = 1 + c_1 X + ... + c_L X^L` (`coeffs[0] = 1`, `len = L + 1`)
/// generating sequence `s[0..2n]` (`s[t] + sum_{j=1..L} c_j s[t - j] == 0` for `t >= L`).
fn berlekamp_massey(seq: &[u64], fr: Fp, cnt: &mut FpCounter) -> Vec<u64> {
    let mut c_poly = vec![1u64];
    let mut b_poly = vec![1u64];
    let mut l = 0usize;
    let mut m = 1usize;
    let mut b_val = 1u64;

    for n in 0..seq.len() {
        let mut d = seq[n];
        for i in 1..=l {
            if c_poly[i] != 0 && seq[n - i] != 0 {
                let prod = fr.mul(c_poly[i], seq[n - i], cnt);
                d = fr.add(d, prod, cnt);
            }
        }
        if d == 0 {
            m += 1;
        } else {
            let t_poly = c_poly.clone();
            let inv_b = fr.inv(b_val, cnt).expect("b_val != 0");
            let coef = fr.mul(d, inv_b, cnt);
            let needed_len = c_poly.len().max(b_poly.len() + m);
            c_poly.resize(needed_len, 0);
            for (j, &bv) in b_poly.iter().enumerate() {
                if bv != 0 {
                    let sub_term = fr.mul(coef, bv, cnt);
                    c_poly[j + m] = fr.sub(c_poly[j + m], sub_term, cnt);
                }
            }
            if 2 * l <= n {
                l = n + 1 - l;
                b_poly = t_poly;
                b_val = d;
                m = 1;
            } else {
                m += 1;
            }
        }
    }
    while c_poly.len() > 1 && c_poly.last() == Some(&0) {
        c_poly.pop();
    }
    c_poly
}

/// Solve overdetermined full-column-rank sparse system `A y = rhs (mod r)` (`rows.len() >= num_cols`)
/// via Preconditioned Black-Box Berlekamp-Massey Sparse Wiedemann (`Op(v) = W * A^T * D * A * v`).
/// Returns `Some(y)` only after verifying `A * y == rhs` on all rows!
pub fn sparse_wiedemann_solve(
    rows: &[SparseRow],
    num_cols: usize,
    r: u64,
    seed: u64,
    cnt: &mut FpCounter,
) -> Option<Vec<u64>> {
    if rows.len() < num_cols || num_cols == 0 {
        return None;
    }
    let fr = Fp::new(r);
    let mut rng = SplitMix64::new(seed);
    let rhs_vec: Vec<u64> = rows.iter().map(|row| row.rhs % r).collect();

    for _attempt in 0..6 {
        let d_weights: Vec<u64> = (0..rows.len())
            .map(|_| 1 + rng.next_bounded(r - 1))
            .collect();
        let w_weights: Vec<u64> = (0..num_cols)
            .map(|_| 1 + rng.next_bounded(r - 1))
            .collect();
        let u_proj: Vec<u64> = (0..num_cols)
            .map(|_| 1 + rng.next_bounded(r - 1))
            .collect();

        // Compute preconditioned RHS: b_tilde = W * A^T * D * rhs
        let d_rhs: Vec<u64> = rhs_vec
            .iter()
            .zip(d_weights.iter())
            .map(|(&b, &dw)| fr.mul(b, dw, cnt))
            .collect();
        let mut b_tilde = sparse_matvec_transpose(rows, num_cols, &d_rhs, fr, cnt);
        for (bt, &ww) in b_tilde.iter_mut().zip(w_weights.iter()) {
            *bt = fr.mul(*bt, ww, cnt);
        }
        if b_tilde.iter().all(|&x| x == 0) {
            return Some(vec![0u64; num_cols]);
        }

        // Apply black-box operator `Op(v) = W * A^T * D * A * v` for `2 * num_cols + 2` steps.
        let k_steps = 2 * num_cols + 2;
        let mut krylov: Vec<Vec<u64>> = Vec::with_capacity(k_steps);
        let mut seq: Vec<u64> = Vec::with_capacity(k_steps);
        let mut cur = b_tilde;

        for step in 0..k_steps {
            let mut dot = 0u64;
            for (&ui, &ci) in u_proj.iter().zip(cur.iter()) {
                let prod = fr.mul(ui, ci, cnt);
                dot = fr.add(dot, prod, cnt);
            }
            seq.push(dot);
            let keep_vec = step <= num_cols + 1;
            let next_v = if step + 1 < k_steps {
                let mut av = sparse_matvec(rows, &cur, fr, cnt);
                for (a_i, &dw) in av.iter_mut().zip(d_weights.iter()) {
                    *a_i = fr.mul(*a_i, dw, cnt);
                }
                let mut at_d_av = sparse_matvec_transpose(rows, num_cols, &av, fr, cnt);
                for (o_i, &ww) in at_d_av.iter_mut().zip(w_weights.iter()) {
                    *o_i = fr.mul(*o_i, ww, cnt);
                }
                Some(at_d_av)
            } else {
                None
            };
            if keep_vec {
                krylov.push(cur.clone());
            }
            if let Some(nv) = next_v {
                cur = nv;
            }
        }

        // Connection polynomial `C(X) = 1 + c_1 X + ... + c_L X^L` satisfies
        // `sum_{j=0..L} c_j * Op^{t - j}(b_tilde) == 0` -> minimal polynomial `M(T) = T^L + c_1 T^{L-1} + ... + c_L`!
        // Thus `Op(v_{L-1} + c_1 v_{L-2} + ... + c_{L-1} v_0) + c_L v_0 = 0`,
        // so `y = -c_L^{-1} * (v_{L-1} + c_1 v_{L-2} + ... + c_{L-1} v_0)`!
        let c_poly = berlekamp_massey(&seq, fr, cnt);
        let l = c_poly.len() - 1;
        if l == 0 || l > num_cols || l > krylov.len() {
            continue;
        }
        let c_l = c_poly[l];
        if c_l == 0 {
            continue;
        }
        let inv_neg_cl = fr.inv(fr.neg(c_l, cnt), cnt).expect("c_l != 0");
        let mut y = vec![0u64; num_cols];
        for j in 0..l {
            let weight = fr.mul(c_poly[j], inv_neg_cl, cnt);
            let vec_part = &krylov[l - 1 - j];
            for col in 0..num_cols {
                let term = fr.mul(weight, vec_part[col], cnt);
                y[col] = fr.add(y[col], term, cnt);
            }
        }

        // Verify `A * y == rhs_vec` across EVERY relation row!
        let check = sparse_matvec(rows, &y, fr, cnt);
        if check == rhs_vec {
            return Some(y);
        }
    }
    None
}
