#![forbid(unsafe_code)]

use crate::ec::{Curve, Point};

/// Exact integer-unimodular LLL (delta = 0.99) on an (m x m) lattice basis over i128,
/// using f64 Gram-Schmidt coefficients and exact integer row operations.
pub fn lll_reduce(basis: &mut [Vec<i128>]) {
    let m = basis.len();
    if m <= 1 {
        return;
    }
    let delta = 0.99f64;
    let mut b_star = vec![vec![0.0f64; m]; m];
    let mut mu = vec![vec![0.0f64; m]; m];
    let mut b_norm = vec![0.0f64; m];

    let recompute_gs = |basis: &[Vec<i128>],
                        b_star: &mut [Vec<f64>],
                        mu: &mut [Vec<f64>],
                        b_norm: &mut [f64]| {
        for i in 0..m {
            for c in 0..m {
                b_star[i][c] = basis[i][c] as f64;
            }
            for j in 0..i {
                let mut dot = 0.0f64;
                for c in 0..m {
                    dot += (basis[i][c] as f64) * b_star[j][c];
                }
                mu[i][j] = if b_norm[j] > 1e-18 {
                    dot / b_norm[j]
                } else {
                    0.0
                };
                let mij = mu[i][j];
                let (head, tail) = b_star.split_at_mut(i);
                for (bi, &bj) in tail[0].iter_mut().zip(head[j].iter()) {
                    *bi -= mij * bj;
                }
            }
            let n2: f64 = b_star[i].iter().map(|&v| v * v).sum();
            b_norm[i] = n2;
        }
    };

    recompute_gs(basis, &mut b_star, &mut mu, &mut b_norm);
    let mut k = 1usize;
    let mut iters = 0usize;
    let max_iters = 50_000usize;
    while k < m && iters < max_iters {
        iters += 1;
        for j in (0..k).rev() {
            if mu[k][j].abs() > 0.5 {
                let q = mu[k][j].round() as i128;
                if q != 0 {
                    let (head, tail) = basis.split_at_mut(k);
                    for (bk, &bj) in tail[0].iter_mut().zip(head[j].iter()) {
                        *bk -= q * bj;
                    }
                    recompute_gs(basis, &mut b_star, &mut mu, &mut b_norm);
                }
            }
        }
        if b_norm[k] >= (delta - mu[k][k - 1] * mu[k][k - 1]) * b_norm[k - 1] {
            k += 1;
        } else {
            basis.swap(k, k - 1);
            recompute_gs(basis, &mut b_star, &mut mu, &mut b_norm);
            k = k.saturating_sub(1).max(1);
        }
    }
}

/// Solve Hidden Number Problem via Kannan embedding + exact integer LLL:
/// Given (t_i, u_i) mod N with |t_i * k - u_i mod N| <= N / scale,
/// recovers k and verifies [k]G == Q on `curve`.
pub fn solve_hnp_kannan(
    curve: &Curve,
    q_pt: Point,
    rows: &[(u64, u64)],
    scale: u64,
) -> Option<u64> {
    let l = rows.len();
    let dim = l + 2;
    let n = curve.order as i128;
    let s = scale as i128;
    // Lattice rows (dim x dim):
    // Rows 0..l: (s * N) on diagonal i
    // Row l:     (s * t_0, ..., s * t_{l-1}, 1, 0)
    // Row l+1:   (s * u_0, ..., s * u_{l-1}, 0, N)
    // Target short vector: v = k * row_l - row_{l+1} - sum q_i row_i
    //   = (s * e_0, ..., s * e_{l-1}, k, -N), where |s * e_i| <= N, |k| < N, |-N| = N.
    let mut basis = vec![vec![0i128; dim]; dim];
    for (i, row) in basis.iter_mut().enumerate().take(l) {
        row[i] = s * n;
    }
    for (i, &(t, u)) in rows.iter().enumerate() {
        basis[l][i] = s * (t as i128);
        basis[l + 1][i] = s * (u as i128);
    }
    basis[l][l] = 1;
    basis[l + 1][l + 1] = n;

    lll_reduce(&mut basis);

    for row in &basis {
        let embed = row[l + 1];
        if embed.abs() == n {
            let raw_k = if embed == -n { row[l] } else { -row[l] };
            let cand = raw_k.rem_euclid(n) as u64;
            if cand > 0 && curve.scalar_mul(cand, curve.g) == q_pt {
                return Some(cand);
            }
            let alt = (curve.order - cand) % curve.order;
            if alt > 0 && curve.scalar_mul(alt, curve.g) == q_pt {
                return Some(alt);
            }
        }
    }
    // Also check simple 2-row linear combinations of shortest vectors
    let check_limit = dim.min(6);
    for i in 0..check_limit {
        for j in (i + 1)..check_limit {
            for sign in [-1i128, 1i128] {
                let embed = basis[i][l + 1] + sign * basis[j][l + 1];
                if embed.abs() == n {
                    let raw = basis[i][l] + sign * basis[j][l];
                    let raw_k = if embed == -n { raw } else { -raw };
                    let cand = raw_k.rem_euclid(n) as u64;
                    if cand > 0 && curve.scalar_mul(cand, curve.g) == q_pt {
                        return Some(cand);
                    }
                }
            }
        }
    }
    None
}
