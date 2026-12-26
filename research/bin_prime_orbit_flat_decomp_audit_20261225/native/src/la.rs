//! Exact modular linear algebra over `F_r` (`r` prime) for orbit-quotiented
//! Index Calculus discrete-log recovery and rank verification.

use crate::fp_ec::mod_inv;

#[inline]
pub fn mod_add(a: u64, b: u64, r: u64) -> u64 {
    let s = a + b;
    if s >= r { s - r } else { s }
}

#[inline]
pub fn mod_sub(a: u64, b: u64, r: u64) -> u64 {
    if a >= b { a - b } else { a + r - b }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, r: u64) -> u64 {
    ((a as u128 * b as u128) % r as u128) as u64
}

/// Compute exact rank of a dense matrix over `F_r` (`r` prime).
pub fn matrix_rank_mod(rows: &[Vec<u64>], ncols: usize, r: u64) -> usize {
    let mut a: Vec<Vec<u64>> = rows.to_vec();
    let nrows = a.len();
    let mut rank = 0usize;
    for col in 0..ncols {
        let mut pivot = None;
        for (i, row) in a.iter().enumerate().take(nrows).skip(rank) {
            if row[col] != 0 {
                pivot = Some(i);
                break;
            }
        }
        let Some(p) = pivot else { continue };
        a.swap(rank, p);
        let inv_p = mod_inv(a[rank][col], r);
        for v in a[rank].iter_mut().take(ncols).skip(col) {
            *v = mod_mul(*v, inv_p, r);
        }
        let piv_row = a[rank].clone();
        for (i, row) in a.iter_mut().enumerate().take(nrows) {
            if i != rank && row[col] != 0 {
                let factor = row[col];
                for j in col..ncols {
                    let sub = mod_mul(factor, piv_row[j], r);
                    row[j] = mod_sub(row[j], sub, r);
                }
            }
        }
        rank += 1;
        if rank == nrows {
            break;
        }
    }
    rank
}

/// Solve an overdetermined linear system `A * x = b (mod r)` where the columns are
/// `[log(R_0), ..., log(R_{m-1}), -k]` (with `ncols = m + 1`, last column = coefficient
/// of `Q`, rhs = coefficient of `G` with opposite sign so `sum c_i log(R_i) - b_Q * k = a_G`).
/// Returns `Some(x)` if full column rank `ncols` is achieved, and counts row ops.
pub fn solve_linear_system_mod(
    rows: &[Vec<u64>],
    rhs: &[u64],
    ncols: usize,
    r: u64,
) -> (Option<Vec<u64>>, u64) {
    let nrows = rows.len();
    assert_eq!(nrows, rhs.len());
    let mut aug: Vec<Vec<u64>> = Vec::with_capacity(nrows);
    for i in 0..nrows {
        let mut row = Vec::with_capacity(ncols + 1);
        row.extend_from_slice(&rows[i]);
        row.push(rhs[i] % r);
        aug.push(row);
    }

    let mut ops = 0u64;
    for (rank, col) in (0..ncols).enumerate() {
        let mut pivot = None;
        for (i, row) in aug.iter().enumerate().take(nrows).skip(rank) {
            if row[col] != 0 {
                pivot = Some(i);
                break;
            }
        }
        let Some(p) = pivot else {
            return (None, ops);
        };
        aug.swap(rank, p);
        let inv_p = mod_inv(aug[rank][col], r);
        for v in aug[rank].iter_mut().take(ncols + 1).skip(col) {
            *v = mod_mul(*v, inv_p, r);
            ops += 1;
        }
        let piv_row = aug[rank].clone();
        for (i, row) in aug.iter_mut().enumerate().take(nrows) {
            if i != rank && row[col] != 0 {
                let factor = row[col];
                for j in col..=ncols {
                    let sub = mod_mul(factor, piv_row[j], r);
                    row[j] = mod_sub(row[j], sub, r);
                    ops += 1;
                }
            }
        }
    }

    let mut sol = vec![0u64; ncols];
    for i in 0..ncols {
        sol[i] = aug[i][ncols];
    }
    (Some(sol), ops)
}
