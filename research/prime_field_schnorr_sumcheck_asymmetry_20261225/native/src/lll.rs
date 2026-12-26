//! Stabilized integer-unimodular LLL (incremental GSO) + Babai Nearest-Plane CVP
//! for biased-nonce Schnorr HNP. Strictly bounded by `max_swaps` so LLL never hangs.

use crate::ec::{Curve, OpCounter, Point};

#[derive(Clone, Debug)]
pub struct HnpSignature {
    pub r_point: Point,
    pub c: u64,
    pub s: u64,
}

#[derive(Clone, Debug)]
pub struct HnpSolveResult {
    pub recovered_k: Option<u64>,
    pub lll_swaps: u64,
    pub lll_ops: u64,
    pub ec_ops: OpCounter,
    pub total_fmul_eq: u64,
    pub hit_swap_cap: bool,
    pub used_babai_fallback: bool,
}

/// Full Gram–Schmidt orthogonalization in `f64` for a `d x d` integer row-basis.
fn compute_gso(basis: &[Vec<i128>], ops: &mut u64) -> (Vec<Vec<f64>>, Vec<Vec<f64>>, Vec<f64>) {
    let d = basis.len();
    let mut b_star = vec![vec![0.0f64; d]; d];
    let mut mu = vec![vec![0.0f64; d]; d];
    let mut norm_sq = vec![0.0f64; d];

    for i in 0..d {
        for c in 0..d {
            b_star[i][c] = basis[i][c] as f64;
        }
        for j in 0..i {
            if norm_sq[j] > 1e-18 {
                let mut dot = 0.0f64;
                for c in 0..d {
                    dot += (basis[i][c] as f64) * b_star[j][c];
                }
                *ops += d as u64;
                let m = dot / norm_sq[j];
                mu[i][j] = m;
                let bj_row = b_star[j].clone();
                for (bi, &bj) in b_star[i].iter_mut().zip(bj_row.iter()) {
                    *bi -= m * bj;
                }
                *ops += d as u64;
            }
        }
        let nsq: f64 = b_star[i].iter().map(|&v| v * v).sum();
        *ops += d as u64;
        norm_sq[i] = nsq;
    }
    (b_star, mu, norm_sq)
}

/// Stabilized integer-unimodular LLL reduction with O(d) incremental GSO updates on swaps,
/// periodic full GSO refresh every 64 swaps for numerical stability, and strict `max_swaps` cap.
pub fn lll_reduce(basis: &mut [Vec<i128>], delta: f64, max_swaps: u64) -> (u64, u64, bool) {
    let d = basis.len();
    if d <= 1 {
        return (0, 0, false);
    }
    let mut swaps = 0u64;
    let mut ops = 0u64;
    let (_b_star, mut mu, mut norm_sq) = compute_gso(basis, &mut ops);

    let mut k = 1usize;
    while k < d {
        // Size-reduce row k against j = k-1 down to 0.
        // Subtracting an integer multiple of b_j leaves b*_k and norm_sq[k] invariant!
        for j in (0..k).rev() {
            let mu_kj = mu[k][j];
            if mu_kj.abs() > 0.5 && mu_kj.is_finite() {
                let q_f = mu_kj.round();
                if q_f.abs() > 1e18 {
                    break;
                }
                let q = q_f as i128;
                if q != 0 {
                    let row_j = basis[j].clone();
                    for (bk, &bj) in basis[k].iter_mut().zip(row_j.iter()) {
                        let sub = q.saturating_mul(bj);
                        *bk = bk.saturating_sub(sub);
                    }
                    ops += d as u64;
                    let mu_j = mu[j].clone();
                    for (mk, &mj) in mu[k].iter_mut().zip(mu_j.iter()).take(j) {
                        *mk -= (q as f64) * mj;
                    }
                    mu[k][j] -= q as f64;
                    ops += j as u64;
                }
            }
        }

        // Lovasz condition
        let mu_kk1 = mu[k][k - 1];
        let lhs = norm_sq[k];
        let rhs = (delta - mu_kk1 * mu_kk1) * norm_sq[k - 1];
        if lhs < rhs - 1e-9 && norm_sq[k - 1] > 1e-18 {
            if swaps >= max_swaps {
                return (swaps, ops, true);
            }
            basis.swap(k, k - 1);
            swaps += 1;

            // Standard O(d) incremental GSO update for swapping rows k-1 and k
            let b_k1 = norm_sq[k - 1];
            let b_k = norm_sq[k];
            let new_b_k1 = b_k + mu_kk1 * mu_kk1 * b_k1;
            if new_b_k1 <= 1e-18 || swaps.is_multiple_of(64) {
                let gso = compute_gso(basis, &mut ops);
                mu = gso.1;
                norm_sq = gso.2;
            } else {
                let new_mu_kk1 = mu_kk1 * b_k1 / new_b_k1;
                let new_b_k = b_k * (b_k1 / new_b_k1);
                norm_sq[k - 1] = new_b_k1;
                norm_sq[k] = new_b_k;
                mu[k][k - 1] = new_mu_kk1;

                let (head, tail) = mu.split_at_mut(k);
                head[k - 1][..(k - 1)].swap_with_slice(&mut tail[0][..(k - 1)]);
                for row_mu in mu.iter_mut().skip(k + 1) {
                    let t = row_mu[k];
                    let old_k1 = row_mu[k - 1];
                    row_mu[k] = old_k1 - mu_kk1 * t;
                    row_mu[k - 1] = t + new_mu_kk1 * row_mu[k];
                }
                ops += (2 * d) as u64;
            }
            k = k.saturating_sub(1).max(1);
        } else {
            k += 1;
        }
    }
    (swaps, ops, false)
}

/// Babai Nearest-Plane CVP on an LLL-reduced basis `basis` and target `target`.
pub fn babai_nearest_plane(basis: &[Vec<i128>], target: &[i128], ops: &mut u64) -> Vec<i128> {
    let d = basis.len();
    let (b_star, _mu, norm_sq) = compute_gso(basis, ops);
    let mut b_vec: Vec<f64> = target.iter().map(|&x| x as f64).collect();
    let mut closest = vec![0i128; d];

    for j in (0..d).rev() {
        if norm_sq[j] <= 1e-18 {
            continue;
        }
        let mut dot = 0.0f64;
        for c in 0..d {
            dot += b_vec[c] * b_star[j][c];
        }
        *ops += d as u64;
        let q_f = (dot / norm_sq[j]).round();
        if !q_f.is_finite() || q_f.abs() > 1e18 {
            continue;
        }
        let q = q_f as i128;
        for c in 0..d {
            closest[c] = closest[c].saturating_add(q.saturating_mul(basis[j][c]));
            b_vec[c] -= (q as f64) * (basis[j][c] as f64);
        }
        *ops += d as u64;
    }
    closest
}

/// Solve biased-nonce Schnorr HNP (`0 <= r_i < N >> l`) using Kannan-embedding LLL
/// with Babai nearest-plane CVP fallback.
/// Charges every LLL arithmetic op (4 fp/int ops = 1 fmul_eq) plus exact final `[k]G == Q` verification.
pub fn solve_biased_schnorr_hnp(
    curve: &Curve,
    q_pub: Point,
    sigs: &[HnpSignature],
    leak_bits_l: u32,
    delta: f64,
    max_swaps: u64,
) -> HnpSolveResult {
    let m = sigs.len();
    let n = curve.n;
    let n_i = n as i128;
    let b_bound = (n >> leak_bits_l).max(2);
    let half_b = (b_bound / 2) as i128;
    let scale = 1i128 << leak_bits_l;
    let half_n = (n / 2) as i128;
    let embed_w = half_n.max(1);

    let mut ec_ops = OpCounter::default();

    // Build (m + 2) x (m + 2) Kannan-embedding HNP lattice
    let d = m + 2;
    let mut basis = vec![vec![0i128; d]; d];
    for (i, row) in basis.iter_mut().enumerate().take(m) {
        row[i] = scale * n_i;
    }
    for i in 0..m {
        basis[m][i] = scale * (sigs[i].c as i128);
    }
    basis[m][m] = 1;
    for i in 0..m {
        let u_i = ((sigs[i].s as i128) - half_b).rem_euclid(n_i);
        basis[m + 1][i] = -scale * u_i;
    }
    basis[m + 1][m] = -half_n;
    basis[m + 1][m + 1] = embed_w;

    let (swaps, mut lll_ops, hit_cap) = lll_reduce(&mut basis, delta, max_swaps);

    // Candidate extraction from Kannan-reduced basis rows
    let mut recovered_k = None;
    for row in &basis {
        let sign = if row[m + 1] == embed_w {
            1i128
        } else if row[m + 1] == -embed_w {
            -1i128
        } else {
            continue;
        };
        let k_cand = (sign * row[m] + half_n).rem_euclid(n_i) as u64;
        if curve.scalar_mul_counted(k_cand, curve.g, &mut ec_ops) == q_pub {
            recovered_k = Some(k_cand);
            break;
        }
    }

    // Babai nearest-plane CVP fallback on the (m + 1)-dim HNP sub-lattice
    let mut used_babai = false;
    if recovered_k.is_none() {
        used_babai = true;
        let d_sub = m + 1;
        let mut sub_basis = vec![vec![0i128; d_sub]; d_sub];
        for (i, row) in sub_basis.iter_mut().enumerate().take(m) {
            row[i] = scale * n_i;
        }
        for i in 0..m {
            sub_basis[m][i] = scale * (sigs[i].c as i128);
        }
        sub_basis[m][m] = 1;
        let (_s2, ops2, _cap2) = lll_reduce(&mut sub_basis, delta, max_swaps);
        lll_ops += ops2;
        let mut target = vec![0i128; d_sub];
        for i in 0..m {
            let u_i = ((sigs[i].s as i128) - half_b).rem_euclid(n_i);
            target[i] = scale * u_i;
        }
        target[m] = half_n;
        let closest = babai_nearest_plane(&sub_basis, &target, &mut lll_ops);
        let k_cand = closest[m].rem_euclid(n_i) as u64;
        if curve.scalar_mul_counted(k_cand, curve.g, &mut ec_ops) == q_pub {
            recovered_k = Some(k_cand);
        }
    }

    // Charge 1 fmul_eq per 4 LLL scalar ops (conservative F_p modular-mul equivalent) + exact EC verification
    let total_fmul_eq = ec_ops.fmul_eq() + lll_ops.div_ceil(4);
    HnpSolveResult {
        recovered_k,
        lll_swaps: swaps,
        lll_ops,
        ec_ops,
        total_fmul_eq,
        hit_swap_cap: hit_cap,
        used_babai_fallback: used_babai,
    }
}

/// Key-free HNP shortest-vector norm ratio diagnostic for a batch of `m` transcripts.
/// Returns `min_{row[m+1] != 0} ||row|| / (sqrt(m+2) * N / 2)`:
/// `< 1.0` for leaky-nonce batches, `>> 1.0` for honest uniform / simulated batches.
pub fn hnp_lattice_short_vector_ratio(
    n: u64,
    sigs: &[HnpSignature],
    leak_bits_l: u32,
    max_swaps: u64,
) -> f64 {
    let m = sigs.len();
    let n_i = n as i128;
    let b_bound = (n >> leak_bits_l).max(2);
    let half_b = (b_bound / 2) as i128;
    let scale = 1i128 << leak_bits_l;
    let half_n = (n / 2) as i128;
    let embed_w = half_n.max(1);

    let d = m + 2;
    let mut basis = vec![vec![0i128; d]; d];
    for (i, row) in basis.iter_mut().enumerate().take(m) {
        row[i] = scale * n_i;
    }
    for i in 0..m {
        basis[m][i] = scale * (sigs[i].c as i128);
    }
    basis[m][m] = 1;
    for i in 0..m {
        let u_i = ((sigs[i].s as i128) - half_b).rem_euclid(n_i);
        basis[m + 1][i] = -scale * u_i;
    }
    basis[m + 1][m] = -half_n;
    basis[m + 1][m + 1] = embed_w;

    let _ = lll_reduce(&mut basis, 0.99, max_swaps);

    let mut best = f64::INFINITY;
    for row in &basis {
        if row[m + 1] != 0 {
            let norm: f64 = row
                .iter()
                .map(|&v| (v as f64) * (v as f64))
                .sum::<f64>()
                .sqrt();
            if norm < best {
                best = norm;
            }
        }
    }
    let ref_norm = (d as f64).sqrt() * (n as f64) * 0.5;
    best / ref_norm
}
