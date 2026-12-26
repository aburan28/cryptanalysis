use crate::ec::{mod_add, mod_inv, mod_mul, mod_sub};

#[derive(Clone, Debug)]
pub struct RrefSolution {
    pub rank: usize,
    pub free_col: Option<usize>,
    pub k0: Vec<u64>,
    pub null_vec: Vec<u64>,
    pub field_ops: u64,
}

/// Exact F_N Gauss-Jordan RREF on a q x (q + 1) linear system A * k = rhs (mod n).
pub fn solve_underdetermined_mod_n(a_in: &[Vec<u64>], rhs_in: &[u64], n: u64) -> RrefSolution {
    let q = a_in.len();
    let cols = q + 1;
    let mut mat: Vec<Vec<u64>> = a_in
        .iter()
        .enumerate()
        .map(|(r, row)| {
            assert_eq!(row.len(), cols);
            let mut aug = Vec::with_capacity(cols + 1);
            for &v in row {
                aug.push(v % n);
            }
            aug.push(rhs_in[r] % n);
            aug
        })
        .collect();

    let mut fops = 0u64;
    let mut pivot_cols = Vec::new();
    let mut row = 0usize;

    for col in 0..cols {
        if row == q {
            break;
        }
        let mut piv = None;
        for (r, mat_r) in mat.iter().enumerate().skip(row) {
            if mat_r[col] != 0 {
                piv = Some(r);
                break;
            }
        }
        let Some(p_row) = piv else {
            continue;
        };
        mat.swap(row, p_row);
        let inv = mod_inv(mat[row][col], n).expect("prime modulus F_N nonzero must be invertible");
        fops += 1;
        for val in mat[row].iter_mut().skip(col) {
            *val = mod_mul(*val, inv, n);
            fops += 1;
        }
        let piv_tail: Vec<u64> = mat[row][col..].to_vec();
        for (r, mat_r) in mat.iter_mut().enumerate() {
            if r == row {
                continue;
            }
            let factor = mat_r[col];
            if factor == 0 {
                continue;
            }
            for (cell, &p_val) in mat_r[col..].iter_mut().zip(piv_tail.iter()) {
                let prod = mod_mul(factor, p_val, n);
                *cell = mod_sub(*cell, prod, n);
                fops += 2;
            }
        }
        pivot_cols.push(col);
        row += 1;
    }

    let rank = pivot_cols.len();
    if rank != q {
        return RrefSolution {
            rank,
            free_col: None,
            k0: vec![0; cols],
            null_vec: vec![0; cols],
            field_ops: fops,
        };
    }

    let mut is_pivot = vec![false; cols];
    for &pc in &pivot_cols {
        is_pivot[pc] = true;
    }
    let free_col = (0..cols)
        .find(|&c| !is_pivot[c])
        .expect("rank q in q+1 columns has unique free column");

    let mut k0 = vec![0u64; cols];
    let mut null_vec = vec![0u64; cols];
    null_vec[free_col] = 1;
    for (r, &pc) in pivot_cols.iter().enumerate() {
        k0[pc] = mat[r][cols];
        null_vec[pc] = mod_sub(0, mat[r][free_col], n);
    }

    RrefSolution {
        rank,
        free_col: Some(free_col),
        k0,
        null_vec,
        field_ops: fops,
    }
}

pub fn mat_vec_mul_mod(a: &[Vec<u64>], v: &[u64], n: u64) -> Vec<u64> {
    a.iter()
        .map(|row| {
            let mut acc = 0u64;
            for (&ai, &vi) in row.iter().zip(v.iter()) {
                acc = mod_add(acc, mod_mul(ai, vi, n), n);
            }
            acc
        })
        .collect()
}

pub fn rank_mod_n(rows: &[Vec<u64>], n: u64) -> usize {
    if rows.is_empty() {
        return 0;
    }
    let m = rows.len();
    let cols = rows[0].len();
    let mut mat: Vec<Vec<u64>> = rows
        .iter()
        .map(|r| r.iter().map(|&v| v % n).collect())
        .collect();
    let mut r_idx = 0usize;
    for col in 0..cols {
        if r_idx == m {
            break;
        }
        let mut piv = None;
        for (r, mat_r) in mat.iter().enumerate().skip(r_idx) {
            if mat_r[col] != 0 {
                piv = Some(r);
                break;
            }
        }
        let Some(p_row) = piv else {
            continue;
        };
        mat.swap(r_idx, p_row);
        let inv = mod_inv(mat[r_idx][col], n).expect("prime modulus invertibility");
        for val in mat[r_idx].iter_mut().skip(col) {
            *val = mod_mul(*val, inv, n);
        }
        let piv_tail: Vec<u64> = mat[r_idx][col..].to_vec();
        for mat_r in mat.iter_mut().skip(r_idx + 1) {
            let factor = mat_r[col];
            if factor == 0 {
                continue;
            }
            for (cell, &p_val) in mat_r[col..].iter_mut().zip(piv_tail.iter()) {
                *cell = mod_sub(*cell, mod_mul(factor, p_val, n), n);
            }
        }
        r_idx += 1;
    }
    r_idx
}

/// Exact F_p Lagrange interpolation at x_eval given points (xs[i], ys[i]) mod p.
pub fn lagrange_eval_mod_p(xs: &[u64], ys: &[u64], x_eval: u64, p: u64) -> Option<u64> {
    let m = xs.len();
    let mut acc = 0u64;
    for i in 0..m {
        let mut num = 1u64;
        let mut den = 1u64;
        for j in 0..m {
            if i == j {
                continue;
            }
            num = mod_mul(num, mod_sub(x_eval % p, xs[j] % p, p), p);
            let diff = mod_sub(xs[i] % p, xs[j] % p, p);
            if diff == 0 {
                return None;
            }
            den = mod_mul(den, diff, p);
        }
        let inv_den = mod_inv(den, p)?;
        let li = mod_mul(num, inv_den, p);
        acc = mod_add(acc, mod_mul(ys[i] % p, li, p), p);
    }
    Some(acc)
}
