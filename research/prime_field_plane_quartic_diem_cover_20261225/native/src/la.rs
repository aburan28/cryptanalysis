#![forbid(unsafe_code)]

use crate::field::{add_mod, inv_mod, mul_mod, neg_mod, sub_mod, SplitMix64};

/// A sparse linear equation row modulo prime `r`: sum_i (coeff_i * x_{col_i}) = 0 mod r.
pub type SparseRow = Vec<(usize, u64)>;

/// Merge duplicate columns in a sparse row modulo `modulus` and drop zero entries.
pub fn canonicalize_row(entries: &[(usize, u64)], modulus: u64) -> SparseRow {
    let mut v: Vec<(usize, u64)> = entries.to_vec();
    v.sort_unstable_by_key(|&(c, _)| c);
    let mut out: SparseRow = Vec::with_capacity(v.len());
    for (col, val) in v {
        let val = val % modulus;
        if val == 0 {
            continue;
        }
        if let Some(last) = out.last_mut() {
            if last.0 == col {
                last.1 = add_mod(last.1, val, modulus);
                if last.1 == 0 {
                    out.pop();
                }
                continue;
            }
        }
        out.push((col, val));
    }
    out
}

#[derive(Clone, Copy, Debug)]
#[allow(dead_code)]
pub struct WiedemannStats {
    pub ncols: usize,
    pub nrows: usize,
    pub matvecs: u64,
    pub field_ops: u64,
    pub attempts: u64,
}

/// Matrix-free symmetric sparse operator: y = A^T (W (A x)) mod r.
fn apply_sym(
    rows: &[SparseRow],
    w_diag: &[u64],
    x: &[u64],
    y: &mut [u64],
    r: u64,
    ops: &mut u64,
) {
    y.fill(0);
    for (row_idx, row) in rows.iter().enumerate() {
        let mut dot = 0u64;
        for &(col, coeff) in row {
            dot = add_mod(dot, mul_mod(coeff, x[col], r), r);
            *ops += 1;
        }
        if dot == 0 {
            continue;
        }
        let scaled = mul_mod(dot, w_diag[row_idx], r);
        *ops += 1;
        for &(col, coeff) in row {
            y[col] = add_mod(y[col], mul_mod(coeff, scaled, r), r);
            *ops += 1;
        }
    }
}

/// Exact Berlekamp-Massey over F_r for sequence `s` of length 2*n.
/// Returns connection polynomial C(z) = 1 + c_1 z + ... + c_L z^L of degree L <= n
/// such that sum_{j=0}^L C[j] * s[k - j] = 0 for all k >= L.
fn berlekamp_massey(s: &[u64], r: u64, ops: &mut u64) -> Vec<u64> {
    let mut c = vec![1u64];
    let mut b = vec![1u64];
    let mut l = 0usize;
    let mut m = 1usize;
    let mut b_disc = 1u64;

    for n in 0..s.len() {
        let mut d = s[n];
        for i in 1..=l {
            d = add_mod(d, mul_mod(c[i], s[n - i], r), r);
            *ops += 1;
        }
        if d == 0 {
            m += 1;
        } else {
            let coef = mul_mod(d, inv_mod(b_disc, r).expect("b_disc != 0"), r);
            *ops += 31;
            let t = c.clone();
            if c.len() < b.len() + m {
                c.resize(b.len() + m, 0);
            }
            for i in 0..b.len() {
                let term = mul_mod(coef, b[i], r);
                c[i + m] = sub_mod(c[i + m], term, r);
                *ops += 1;
            }
            if 2 * l <= n {
                l = n + 1 - l;
                b = t;
                b_disc = d;
                m = 1;
            } else {
                m += 1;
            }
        }
    }
    c.truncate(l + 1);
    c
}

/// Verify A * v == 0 mod r and v != 0.
pub fn verify_right_kernel(rows: &[SparseRow], v: &[u64], r: u64) -> bool {
    if !v.iter().any(|&x| x != 0) {
        return false;
    }
    for row in rows {
        let mut dot = 0u64;
        for &(col, coeff) in row {
            dot = add_mod(dot, mul_mod(coeff, v[col], r), r);
        }
        if dot != 0 {
            return false;
        }
    }
    true
}

/// Exact sparse Wiedemann solver finding a nonzero vector `v` in ker(A) mod prime `r`
/// in O(nnz * ncols) = O(ncols^2) field operations.
pub fn wiedemann_right_kernel(
    rows: &[SparseRow],
    ncols: usize,
    r: u64,
    seed: u64,
) -> Option<(Vec<u64>, WiedemannStats)> {
    if ncols == 0 || rows.is_empty() {
        return None;
    }
    let mut rng = SplitMix64::new(seed);
    let mut total_matvecs = 0u64;
    let mut total_ops = 0u64;

    for attempt in 1..=12u64 {
        let w_diag: Vec<u64> = (0..rows.len()).map(|_| 1 + rng.gen_range(r - 1)).collect();
        let u: Vec<u64> = (0..ncols).map(|_| rng.gen_range(r)).collect();
        let b: Vec<u64> = (0..ncols).map(|_| 1 + rng.gen_range(r - 1)).collect();

        // Sequence s_k = u^T S^k b for k = 0..2*ncols
        let seq_len = 2 * ncols + 2;
        let mut seq = Vec::with_capacity(seq_len);
        let mut cur = b.clone();
        let mut nxt = vec![0u64; ncols];

        for k in 0..seq_len {
            let mut dot = 0u64;
            for j in 0..ncols {
                dot = add_mod(dot, mul_mod(u[j], cur[j], r), r);
            }
            total_ops += ncols as u64;
            seq.push(dot);
            if k + 1 < seq_len {
                apply_sym(rows, &w_diag, &cur, &mut nxt, r, &mut total_ops);
                total_matvecs += 1;
                std::mem::swap(&mut cur, &mut nxt);
            }
        }

        // Berlekamp-Massey gives C(z) = sum_{j=0}^L c_j z^j with c_0 = 1.
        // The minimal polynomial of S applied to b is f(X) = X^L * C(1/X) = sum_{j=0}^L c_j X^{L - j},
        // so the constant term of f(X) is c_L!
        // Since S is singular, f(0) = c_L == 0 (or more generally, trailing zeros of C give powers of X).
        let c = berlekamp_massey(&seq, r, &mut total_ops);
        let l = c.len() - 1;
        if l == 0 {
            continue;
        }
        // Strip highest power of X dividing f(X): find largest k_end <= l with c[k_end] != 0
        let mut k_end = l;
        while k_end > 0 && c[k_end] == 0 {
            k_end -= 1;
        }
        if k_end == l {
            // f(0) != 0, so S was nonsingular on Krylov subspace of b; retry
            continue;
        }
        // Now g(X) = sum_{j=0}^{k_end} c[j] * X^{k_end - j} satisfies X^{l - k_end} * g(X) = f(X),
        // so applying S repeatedly to v0 = g(S) b yields a nonzero kernel vector!
        let mut v0 = vec![0u64; ncols];
        let mut cur_b = b.clone();
        for power in 0..=k_end {
            let coeff = c[k_end - power];
            if coeff != 0 {
                for j in 0..ncols {
                    v0[j] = add_mod(v0[j], mul_mod(coeff, cur_b[j], r), r);
                }
                total_ops += ncols as u64;
            }
            if power < k_end {
                apply_sym(rows, &w_diag, &cur_b, &mut nxt, r, &mut total_ops);
                total_matvecs += 1;
                std::mem::swap(&mut cur_b, &mut nxt);
            }
        }

        // Repeatedly multiply by S up to (l - k_end) times until S*v == 0
        let mut cand = v0;
        for _ in 0..=(l - k_end) {
            if !cand.iter().any(|&x| x != 0) {
                break;
            }
            if verify_right_kernel(rows, &cand, r) {
                return Some((
                    cand,
                    WiedemannStats {
                        ncols,
                        nrows: rows.len(),
                        matvecs: total_matvecs,
                        field_ops: total_ops,
                        attempts: attempt,
                    },
                ));
            }
            apply_sym(rows, &w_diag, &cand, &mut nxt, r, &mut total_ops);
            total_matvecs += 1;
            std::mem::swap(&mut cand, &mut nxt);
        }
    }
    None
}

/// Exact matrix rank over F_r via Gaussian elimination on dense rows (used for Panel 3B
/// rank-delta certification and unit-test cross-checking).
pub fn exact_rank_mod(rows: &[SparseRow], ncols: usize, r: u64) -> usize {
    if ncols == 0 || rows.is_empty() {
        return 0;
    }
    let mut pivots: Vec<Option<Vec<u64>>> = vec![None; ncols];
    let mut rank = 0usize;
    let mut buf = vec![0u64; ncols];

    for row in rows {
        buf.fill(0);
        for &(col, coeff) in row {
            if col < ncols {
                buf[col] = add_mod(buf[col], coeff % r, r);
            }
        }
        for col in 0..ncols {
            let val = buf[col];
            if val == 0 {
                continue;
            }
            if let Some(ref prow) = pivots[col] {
                for j in col..ncols {
                    if prow[j] != 0 {
                        buf[j] = sub_mod(buf[j], mul_mod(val, prow[j], r), r);
                    }
                }
            } else {
                let inv_v = inv_mod(val, r).expect("val != 0");
                let mut norm_row = vec![0u64; ncols];
                for j in col..ncols {
                    if buf[j] != 0 {
                        norm_row[j] = mul_mod(buf[j], inv_v, r);
                    }
                }
                pivots[col] = Some(norm_row);
                rank += 1;
                break;
            }
        }
    }
    rank
}

/// Iteratively prune a sparse system to its 2-core (every active column appears in >= 2 active rows,
/// and every active row has >= 2 nonzero entries).
/// Returns (active_old_cols, remapped_rows).
pub fn prune_to_two_core(rows: &[SparseRow], ncols: usize) -> (Vec<usize>, Vec<SparseRow>) {
    let mut col_alive = vec![true; ncols];
    let mut row_alive = vec![true; rows.len()];
    let mut col_deg = vec![0usize; ncols];

    for (ri, row) in rows.iter().enumerate() {
        if row.len() < 2 {
            row_alive[ri] = false;
            continue;
        }
        for &(c, _) in row {
            col_deg[c] += 1;
        }
    }

    loop {
        let mut changed = false;
        for c in 0..ncols {
            if col_alive[c] && col_deg[c] < 2 {
                col_alive[c] = false;
                changed = true;
            }
        }
        if !changed {
            break;
        }
        for (ri, row) in rows.iter().enumerate() {
            if !row_alive[ri] {
                continue;
            }
            let touches_dead = row.iter().any(|&(c, _)| !col_alive[c]);
            if touches_dead {
                row_alive[ri] = false;
                for &(c, _) in row {
                    col_deg[c] = col_deg[c].saturating_sub(1);
                }
            }
        }
    }

    let mut old_to_new = vec![usize::MAX; ncols];
    let mut active_cols = Vec::new();
    for c in 0..ncols {
        if col_alive[c] {
            old_to_new[c] = active_cols.len();
            active_cols.push(c);
        }
    }
    let mut remapped = Vec::new();
    for (ri, row) in rows.iter().enumerate() {
        if row_alive[ri] {
            let new_row: SparseRow = row.iter().map(|&(c, v)| (old_to_new[c], v)).collect();
            remapped.push(new_row);
        }
    }
    (active_cols, remapped)
}

/// Normalize a kernel vector so its first nonzero entry is 1 mod r (helper for tests).
#[allow(dead_code)]
pub fn normalize_kernel(v: &[u64], r: u64) -> Vec<u64> {
    if let Some(&first) = v.iter().find(|&&x| x != 0) {
        let inv = inv_mod(first, r).expect("nonzero");
        v.iter().map(|&x| mul_mod(x, inv, r)).collect()
    } else {
        v.to_vec()
    }
}

/// Helper to build exact dense-row negation check if needed.
#[allow(dead_code)]
pub fn neg_vec_mod(v: &[u64], r: u64) -> Vec<u64> {
    v.iter().map(|&x| neg_mod(x, r)).collect()
}
