//! Exact-`BigInt` LLL lattice reduction with overflow-free scaled `f64` Gram-Schmidt
//! and iterative exact size-reduction (Nguyen-Stehle style).

use crate::bigint::{f64_int_to_bigint, BigInt};

#[derive(Clone, Debug)]
pub struct LllStats {
    pub swaps: usize,
    pub ops: u64,
    pub hit_swap_cap: bool,
    pub shortest_log2_norm: f64,
}

fn max_bit_len(basis: &[Vec<BigInt>]) -> i32 {
    let mut mx = 0u32;
    for row in basis {
        for v in row {
            let bl = v.bit_len();
            if bl > mx {
                mx = bl;
            }
        }
    }
    mx as i32
}

/// Compute scaled `f64` Gram-Schmidt orthogonalization for rows `0..=upto`.
fn recompute_gs_row(
    k: usize,
    basis_f: &[Vec<f64>],
    bstar: &mut [Vec<f64>],
    mu: &mut [Vec<f64>],
    norm2: &mut [f64],
) {
    let cols = basis_f[0].len();
    let mut v = basis_f[k].clone();
    for j in 0..k {
        if norm2[j] > 1e-300 {
            let mut dot = 0.0f64;
            for c in 0..cols {
                dot += v[c] * bstar[j][c];
            }
            let mij = dot / norm2[j];
            mu[k][j] = mij;
            for c in 0..cols {
                v[c] -= mij * bstar[j][c];
            }
        } else {
            mu[k][j] = 0.0;
        }
    }
    let mut n2 = 0.0f64;
    for &x in &v {
        n2 += x * x;
    }
    bstar[k] = v;
    norm2[k] = n2;
}

fn rebuild_all_gs(
    basis: &[Vec<BigInt>],
    shift: i32,
    basis_f: &mut [Vec<f64>],
    bstar: &mut [Vec<f64>],
    mu: &mut [Vec<f64>],
    norm2: &mut [f64],
) {
    let n = basis.len();
    let cols = basis[0].len();
    for i in 0..n {
        for c in 0..cols {
            basis_f[i][c] = basis[i][c].to_f64_shifted(shift);
        }
        recompute_gs_row(i, basis_f, bstar, mu, norm2);
    }
}

fn update_row_f(basis: &[Vec<BigInt>], row_idx: usize, shift: i32, basis_f: &mut [Vec<f64>]) {
    let cols = basis[0].len();
    for c in 0..cols {
        basis_f[row_idx][c] = basis[row_idx][c].to_f64_shifted(shift);
    }
}

pub fn row_log2_norm(row: &[BigInt]) -> f64 {
    let mut mx = 0u32;
    for v in row {
        let bl = v.bit_len();
        if bl > mx {
            mx = bl;
        }
    }
    if mx == 0 {
        return f64::NEG_INFINITY;
    }
    let shift = (mx as i32) - 53;
    let mut sum_sq = 0.0f64;
    for v in row {
        let x = v.to_f64_shifted(shift);
        sum_sq += x * x;
    }
    (shift as f64) + 0.5 * sum_sq.log2()
}

/// Exact-`BigInt` LLL reduction with Lovasz parameter `delta = 0.99`.
/// Guarantees every basis update is exact in `BigInt` (unimodular integer row ops)
/// and respects a strict `max_swaps` bound.
pub fn lll_reduce(basis: &mut [Vec<BigInt>], max_swaps: usize) -> LllStats {
    let n = basis.len();
    if n <= 1 {
        let shortest = if n == 1 {
            row_log2_norm(&basis[0])
        } else {
            f64::NEG_INFINITY
        };
        return LllStats {
            swaps: 0,
            ops: 0,
            hit_swap_cap: false,
            shortest_log2_norm: shortest,
        };
    }
    let cols = basis[0].len();
    let mut basis_f = vec![vec![0.0f64; cols]; n];
    let mut bstar = vec![vec![0.0f64; cols]; n];
    let mut mu = vec![vec![0.0f64; n]; n];
    let mut norm2 = vec![0.0f64; n];

    let mut total_swaps = 0usize;
    let mut total_ops = 0u64;
    let mut hit_cap = false;

    // Two outer passes handle extreme bit-length shrinkage smoothly (refreshing shift).
    for _pass in 0..3 {
        let shift = (max_bit_len(basis) - 50).max(0);
        rebuild_all_gs(basis, shift, &mut basis_f, &mut bstar, &mut mu, &mut norm2);
        let mut k = 1usize;
        let mut pass_swaps = 0usize;

        while k < n {
            // Iterative size reduction handles projections > 2^53 accurately.
            for _iter in 0..16 {
                let mut any_changed = false;
                for j in (0..k).rev() {
                    let mij = mu[k][j];
                    if mij.is_finite() && mij.abs() > 0.500001 {
                        let q_f = mij.round();
                        if q_f != 0.0 {
                            let (left, right) = basis.split_at_mut(k);
                            let row_j = &left[j];
                            let row_k = &mut right[0];
                            if q_f.abs() < (1i64 << 52) as f64 {
                                let q = q_f as i64;
                                for (ck, cj) in row_k.iter_mut().zip(row_j.iter()) {
                                    ck.sub_mul_i64_assign(cj, q);
                                }
                            } else {
                                let q_big = f64_int_to_bigint(q_f);
                                for (ck, cj) in row_k.iter_mut().zip(row_j.iter()) {
                                    ck.sub_mul_bigint_assign(cj, &q_big);
                                }
                            }
                            total_ops += cols as u64;
                            any_changed = true;
                            let mu_j = mu[j][..j].to_vec();
                            for (mk, &mj) in mu[k][..j].iter_mut().zip(&mu_j) {
                                *mk -= q_f * mj;
                            }
                            mu[k][j] -= q_f;
                        }
                    }
                }
                if any_changed {
                    update_row_f(basis, k, shift, &mut basis_f);
                    recompute_gs_row(k, &basis_f, &mut bstar, &mut mu, &mut norm2);
                } else {
                    break;
                }
            }

            let lovasz_lhs = norm2[k];
            let lovasz_rhs = (0.99 - mu[k][k - 1] * mu[k][k - 1]) * norm2[k - 1];
            if lovasz_lhs >= lovasz_rhs || !lovasz_lhs.is_finite() || !lovasz_rhs.is_finite() {
                k += 1;
            } else {
                basis.swap(k, k - 1);
                basis_f.swap(k, k - 1);
                recompute_gs_row(k - 1, &basis_f, &mut bstar, &mut mu, &mut norm2);
                recompute_gs_row(k, &basis_f, &mut bstar, &mut mu, &mut norm2);
                total_swaps += 1;
                pass_swaps += 1;
                total_ops += cols as u64;
                if k > 1 {
                    k -= 1;
                }
                if total_swaps >= max_swaps {
                    hit_cap = true;
                    break;
                }
                // Periodically refresh shift if max bit length dropped dramatically
                if total_swaps.is_multiple_of(512) {
                    let new_shift = (max_bit_len(basis) - 50).max(0);
                    if (new_shift - shift).abs() > 32 {
                        break;
                    }
                }
            }
        }
        if hit_cap || pass_swaps == 0 {
            break;
        }
    }

    // Sort rows by Euclidean norm ascending so shortest vectors are always first.
    basis.sort_by(|a, b| {
        row_log2_norm(a)
            .partial_cmp(&row_log2_norm(b))
            .unwrap_or(std::cmp::Ordering::Equal)
    });

    let shortest_log2_norm = row_log2_norm(&basis[0]);
    LllStats {
        swaps: total_swaps,
        ops: total_ops,
        hit_swap_cap: hit_cap,
        shortest_log2_norm,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lll_reduces_classic_2d_and_3d_basis() {
        let mut b = vec![
            vec![BigInt::from_i64(1), BigInt::from_i64(1), BigInt::from_i64(1)],
            vec![BigInt::from_i64(-1), BigInt::from_i64(0), BigInt::from_i64(2)],
            vec![BigInt::from_i64(3), BigInt::from_i64(5), BigInt::from_i64(6)],
        ];
        let stats = lll_reduce(&mut b, 10_000);
        assert!(!stats.hit_swap_cap);
        // Shortest vector in this classic lattice has norm^2 = 1: (0, 1, 0) or (1, 0, 0)
        assert!(stats.shortest_log2_norm <= 0.6);
    }
}
