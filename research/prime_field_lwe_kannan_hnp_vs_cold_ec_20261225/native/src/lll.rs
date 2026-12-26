#![forbid(unsafe_code)]

use std::f64::consts::{E, PI};

use crate::ec::{Curve, Point};
use crate::prng::{mod_inv, mod_mul, mod_sub};

#[derive(Clone, Debug)]
pub struct LllStats {
    pub swaps: u64,
    pub b_star: Vec<Vec<f64>>,
    pub b_norm: Vec<f64>,
}

/// Gaussian heuristic for a d-dimensional lattice given log(|det(L)|):
/// GH(L) = sqrt(d / (2 * pi * e)) * |det(L)|^{1/d}.
pub fn gaussian_heuristic_from_log_det(dim: usize, log_det: f64) -> f64 {
    let df = dim as f64;
    (df / (2.0 * PI * E)).sqrt() * (log_det / df).exp()
}

/// Euclidean norm of an i128 vector.
pub fn vec_norm_i128(v: &[i128]) -> f64 {
    v.iter().map(|&x| (x as f64) * (x as f64)).sum::<f64>().sqrt()
}

/// Exact integer-unimodular LLL (delta = 0.99) on an (m x m) lattice basis over i128.
/// Uses f64 Gram-Schmidt coefficients and exact integer row operations.
pub fn lll_reduce(basis: &mut [Vec<i128>]) -> LllStats {
    let m = basis.len();
    if m == 0 {
        return LllStats {
            swaps: 0,
            b_star: vec![],
            b_norm: vec![],
        };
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
    let mut iters = 0u64;
    let mut swaps = 0u64;
    let max_iters = 50_000u64;

    while k < m && iters < max_iters {
        iters += 1;
        // Size-reduce row k against j = k-1 .. 0 (two passes if needed for large mu)
        for _pass in 0..2 {
            let mut changed = false;
            for j in (0..k).rev() {
                if mu[k][j].abs() > 0.5 {
                    let q_f = mu[k][j].round();
                    if q_f.abs() < 1e25 {
                        let q = q_f as i128;
                        if q != 0 {
                            let (head, tail) = basis.split_at_mut(k);
                            for (bk, &bj) in tail[0].iter_mut().zip(head[j].iter()) {
                                *bk = bk.saturating_sub(q.saturating_mul(bj));
                            }
                            changed = true;
                            recompute_gs(basis, &mut b_star, &mut mu, &mut b_norm);
                        }
                    }
                }
            }
            if !changed {
                break;
            }
        }
        if b_norm[k] >= (delta - mu[k][k - 1] * mu[k][k - 1]) * b_norm[k - 1] {
            k += 1;
        } else {
            basis.swap(k, k - 1);
            swaps += 1;
            recompute_gs(basis, &mut b_star, &mut mu, &mut b_norm);
            k = k.saturating_sub(1).max(1);
        }
    }

    LllStats {
        swaps,
        b_star,
        b_norm,
    }
}

/// Babai nearest-plane CVP algorithm given an LLL-reduced basis and its Gram-Schmidt
/// orthogonalization (`b_star`, `b_norm`), returning `(closest_lattice_vec, residual = target - closest)`.
pub fn babai_nearest_plane(
    basis: &[Vec<i128>],
    stats: &LllStats,
    target: &[i128],
) -> (Vec<i128>, Vec<i128>) {
    let m = basis.len();
    let mut w: Vec<i128> = target.to_vec();
    let mut v = vec![0i128; m];
    for j in (0..m).rev() {
        let bn = stats.b_norm[j];
        if bn <= 1e-18 {
            continue;
        }
        let mut dot = 0.0f64;
        for (&wc, &bsc) in w.iter().zip(stats.b_star[j].iter()) {
            dot += (wc as f64) * bsc;
        }
        let coeff = (dot / bn).round() as i128;
        if coeff != 0 {
            for c in 0..m {
                w[c] = w[c].saturating_sub(coeff.saturating_mul(basis[j][c]));
                v[c] = v[c].saturating_add(coeff.saturating_mul(basis[j][c]));
            }
        }
    }
    (v, w)
}

/// Invert an n x n matrix modulo prime q via Gaussian elimination.
pub fn invert_matrix_mod_q(mat: &[Vec<u64>], q: u64) -> Option<Vec<Vec<u64>>> {
    let n = mat.len();
    let mut aug = vec![vec![0u64; 2 * n]; n];
    for i in 0..n {
        for j in 0..n {
            aug[i][j] = mat[i][j] % q;
        }
        aug[i][n + i] = 1;
    }
    for col in 0..n {
        let pivot = (col..n).find(|&r| aug[r][col] != 0)?;
        if pivot != col {
            aug.swap(col, pivot);
        }
        let inv_p = mod_inv(aug[col][col], q)?;
        for entry in aug[col].iter_mut().take(2 * n).skip(col) {
            *entry = mod_mul(*entry, inv_p, q);
        }
        for r in 0..n {
            if r != col && aug[r][col] != 0 {
                let factor = aug[r][col];
                let pivot_row: Vec<u64> = aug[col][col..(2 * n)].to_vec();
                for (entry, &pv) in aug[r][col..(2 * n)].iter_mut().zip(pivot_row.iter()) {
                    let sub = mod_mul(factor, pv, q);
                    *entry = mod_sub(*entry, sub, q);
                }
            }
        }
    }
    let mut inv = vec![vec![0u64; n]; n];
    for i in 0..n {
        for j in 0..n {
            inv[i][j] = aug[i][n + j];
        }
    }
    Some(inv)
}

/// Outcome of solving an LWE instance `b = A s + e mod q` via Kannan-LLL + Babai CVP.
#[derive(Clone, Debug)]
pub struct LweSolveOutcome {
    pub recovered_s: Option<Vec<u64>>,
    pub recovered_by_kannan: bool,
    pub recovered_by_babai: bool,
    pub kannan_swaps: u64,
    pub gh_qary: f64,
    pub usvp_gap: f64,
}

/// Build the exact `m x m` integer basis of the `q`-ary lattice `L_q(A)` where `A` has
/// invertible top `n x n` block `A_1`, solve via BOTH `(m+1) x (m+1)` Kannan-LLL SVP
/// and `m x m` Babai nearest-plane CVP, and recover `s = A_1^{-1} (b_1 - e_1) mod q`.
pub fn solve_lwe_kannan_and_babai(
    a_mat: &[Vec<u64>],
    a1_inv: &[Vec<u64>],
    b_vec: &[u64],
    q: u64,
    m_embed: i128,
    true_s: &[u64],
) -> LweSolveOutcome {
    let m = a_mat.len();
    let n = a_mat[0].len();
    let qi = q as i128;

    // C = A_2 * A_1^{-1} mod q, shape (m - n) x n.
    let mut c_mat = vec![vec![0u64; n]; m - n];
    for i in 0..(m - n) {
        for j in 0..n {
            let mut acc = 0u128;
            for k in 0..n {
                acc += (a_mat[n + i][k] as u128) * (a1_inv[k][j] as u128);
            }
            c_mat[i][j] = (acc % (q as u128)) as u64;
        }
    }

    // Exact m x m basis of L_q(A):
    // Rows 0..n: [e_j | col_j(C)^T]
    // Rows n..m: [0   | q * e_i]
    let mut qary_basis = vec![vec![0i128; m]; m];
    for j in 0..n {
        qary_basis[j][j] = 1;
        for i in 0..(m - n) {
            qary_basis[j][n + i] = c_mat[i][j] as i128;
        }
    }
    for i in 0..(m - n) {
        qary_basis[n + i][n + i] = qi;
    }

    // Exact Gaussian heuristic of L_q(A): det = q^{m-n}.
    let gh_qary = gaussian_heuristic_from_log_det(m, ((m - n) as f64) * (q as f64).ln());

    // Helper: recover s from candidate error vector e_cand[0..m] and verify exact s == true_s.
    let recover_from_err = |e_cand: &[i128]| -> Option<Vec<u64>> {
        let mut diff1 = vec![0u64; n];
        for i in 0..n {
            let v = ((b_vec[i] as i128) - e_cand[i]).rem_euclid(qi) as u64;
            diff1[i] = v;
        }
        let mut s_cand = vec![0u64; n];
        for i in 0..n {
            let mut acc = 0u128;
            for k in 0..n {
                acc += (a1_inv[i][k] as u128) * (diff1[k] as u128);
            }
            s_cand[i] = (acc % (q as u128)) as u64;
        }
        if s_cand == true_s {
            Some(s_cand)
        } else {
            None
        }
    };

    // 1. Kannan embedding (m+1) x (m+1):
    let dim_k = m + 1;
    let mut k_basis = vec![vec![0i128; dim_k]; dim_k];
    for i in 0..m {
        for c in 0..m {
            k_basis[i][c] = qary_basis[i][c];
        }
    }
    for c in 0..m {
        k_basis[m][c] = b_vec[c] as i128;
    }
    k_basis[m][m] = m_embed;

    let k_stats = lll_reduce(&mut k_basis);
    let v1_norm = vec_norm_i128(&k_basis[0]);
    let b2_star_norm = if dim_k > 1 {
        k_stats.b_norm[1].sqrt()
    } else {
        v1_norm
    };
    let usvp_gap = if v1_norm > 1e-12 {
        b2_star_norm / v1_norm
    } else {
        0.0
    };

    let mut recovered_s: Option<Vec<u64>> = None;
    let mut recovered_by_kannan = false;
    for row in &k_basis {
        let emb = row[m];
        if emb == m_embed || emb == -m_embed {
            let sign = if emb == m_embed { 1i128 } else { -1i128 };
            let e_cand: Vec<i128> = row[..m].iter().map(|&x| sign * x).collect();
            if let Some(s_ok) = recover_from_err(&e_cand) {
                recovered_s = Some(s_ok);
                recovered_by_kannan = true;
                break;
            }
        }
    }

    // 2. Babai nearest-plane CVP on LLL-reduced q-ary basis:
    let q_stats = lll_reduce(&mut qary_basis);
    let target: Vec<i128> = b_vec.iter().map(|&x| x as i128).collect();
    let (_closest, e_babai) = babai_nearest_plane(&qary_basis, &q_stats, &target);
    let mut recovered_by_babai = false;
    if let Some(s_ok) = recover_from_err(&e_babai) {
        recovered_by_babai = true;
        if recovered_s.is_none() {
            recovered_s = Some(s_ok);
        }
    }

    LweSolveOutcome {
        recovered_s,
        recovered_by_kannan,
        recovered_by_babai,
        kannan_swaps: k_stats.swaps,
        gh_qary,
        usvp_gap,
    }
}

/// Outcome of solving an HNP / cold coordinate lattice via Kannan-LLL + Babai CVP.
#[derive(Clone, Debug)]
pub struct HnpSolveOutcome {
    pub recovered_d: Option<u64>,
    pub verified: bool,
    pub recovered_by_kannan: bool,
    pub recovered_by_babai: bool,
    pub kannan_swaps: u64,
    pub kannan_ec_ops: u64,
    pub gh_lattice: f64,
    pub v1_norm: f64,
    pub usvp_gap: f64,
}

/// Solve the Boneh-Venkatesan / Nguyen-Shparlinski Hidden Number Problem on `curve`:
/// Given `(t_i, u_i)` mod N with `t_i * d - u_i = c_i (mod N)` and `|c_i| <= bound / 2`,
/// runs BOTH exact `(m+2) x (m+2)` Kannan-LLL SVP and `(m+1) x (m+1)` Babai nearest-plane CVP.
/// Every candidate `d` is verified on-curve via `[d]G == q_pt`.
pub fn solve_hnp_kannan_and_babai(
    curve: &Curve,
    q_pt: Point,
    rows: &[(u64, u64)],
    scale: u64,
) -> HnpSolveOutcome {
    let m = rows.len();
    let dim = m + 2;
    let n = curve.order as i128;
    let s = (scale.max(1)) as i128;

    // Exact (m+2) x (m+2) Kannan-HNP lattice:
    // Rows 0..m: (s * N) on diagonal i
    // Row m:     (s * t_0, ..., s * t_{m-1}, 1, 0)
    // Row m+1:   (s * u_0, ..., s * u_{m-1}, 0, N)
    // det(L) = (s * N)^m * 1 * N = s^m * N^{m+1}.
    let mut basis = vec![vec![0i128; dim]; dim];
    for (i, row) in basis.iter_mut().enumerate().take(m) {
        row[i] = s * n;
    }
    for (i, &(t, u)) in rows.iter().enumerate() {
        let tc = if (t as i128) * 2 > n {
            (t as i128) - n
        } else {
            t as i128
        };
        let uc = if (u as i128) * 2 > n {
            (u as i128) - n
        } else {
            u as i128
        };
        basis[m][i] = s * tc;
        basis[m + 1][i] = s * uc;
    }
    basis[m][m] = 1;
    basis[m + 1][m + 1] = n;

    let log_det = (m as f64) * (s as f64).ln() + ((m + 1) as f64) * (n as f64).ln();
    let gh_lattice = gaussian_heuristic_from_log_det(dim, log_det);

    let k_stats = lll_reduce(&mut basis);
    let v1_norm = vec_norm_i128(&basis[0]);
    let b2_star_norm = if dim > 1 {
        k_stats.b_norm[1].sqrt()
    } else {
        v1_norm
    };
    let usvp_gap = if v1_norm > 1e-12 {
        b2_star_norm / v1_norm
    } else {
        0.0
    };

    let mut verify_ec_ops = 0u64;
    let check_cand = |raw: i128, ops_acc: &mut u64| -> Option<u64> {
        let cand = raw.rem_euclid(n) as u64;
        if cand > 0 && cand < curve.order {
            let (pt, ops) = curve.scalar_mul_counted(cand, curve.g);
            *ops_acc += ops;
            if pt == q_pt {
                return Some(cand);
            }
            let alt = curve.order - cand;
            if alt != cand && alt > 0 {
                let (pt2, ops2) = curve.scalar_mul_counted(alt, curve.g);
                *ops_acc += ops2;
                if pt2 == q_pt {
                    return Some(alt);
                }
            }
        }
        None
    };

    let mut recovered_d: Option<u64> = None;
    let mut recovered_by_kannan = false;

    for row in &basis {
        let emb = row[m + 1];
        if emb.abs() == n {
            let raw_d = if emb == -n { row[m] } else { -row[m] };
            if let Some(d_ok) = check_cand(raw_d, &mut verify_ec_ops) {
                recovered_d = Some(d_ok);
                recovered_by_kannan = true;
                break;
            }
        }
    }

    // Check 2-row combinations among the shortest vectors if not yet found.
    if recovered_d.is_none() {
        let lim = dim.min(6);
        'outer: for i in 0..lim {
            for j in (i + 1)..lim {
                for sign in [-1i128, 1i128] {
                    let emb = basis[i][m + 1] + sign * basis[j][m + 1];
                    if emb.abs() == n {
                        let raw = basis[i][m] + sign * basis[j][m];
                        let raw_d = if emb == -n { raw } else { -raw };
                        if let Some(d_ok) = check_cand(raw_d, &mut verify_ec_ops) {
                            recovered_d = Some(d_ok);
                            recovered_by_kannan = true;
                            break 'outer;
                        }
                    }
                }
            }
        }
    }

    let kannan_ec_ops = verify_ec_ops;

    // 2. Also run Babai nearest-plane CVP on the (m+1) x (m+1) homogeneous HNP sublattice:
    // Target = (s * u_0, ..., s * u_{m-1}, N/2). Closest lattice vector v has v[m] = d!
    let dim_h = m + 1;
    let mut h_basis = vec![vec![0i128; dim_h]; dim_h];
    for (i, row) in h_basis.iter_mut().enumerate().take(m) {
        row[i] = s * n;
    }
    for (i, &(t, _)) in rows.iter().enumerate() {
        h_basis[m][i] = s * (t as i128);
    }
    h_basis[m][m] = 1;
    let h_stats = lll_reduce(&mut h_basis);
    let mut target = vec![0i128; dim_h];
    for (i, &(_, u)) in rows.iter().enumerate() {
        target[i] = s * (u as i128);
    }
    target[m] = n / 2;
    let (closest, _resid) = babai_nearest_plane(&h_basis, &h_stats, &target);
    let mut recovered_by_babai = false;
    if let Some(d_ok) = check_cand(closest[m], &mut verify_ec_ops) {
        recovered_by_babai = true;
        if recovered_d.is_none() {
            recovered_d = Some(d_ok);
        }
    }

    HnpSolveOutcome {
        recovered_d,
        verified: recovered_d.is_some(),
        recovered_by_kannan,
        recovered_by_babai,
        kannan_swaps: k_stats.swaps,
        kannan_ec_ops,
        gh_lattice,
        v1_norm,
        usvp_gap,
    }
}
