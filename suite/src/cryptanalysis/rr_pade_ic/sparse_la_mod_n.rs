//! Pure-IC Stage 3 Sparse Linear Algebra over `Z/nZ` (`n` prime):
//! Coordinate-preconditioned Sparse Krylov Wiedemann (`D_1 * A^T * D_2 * A`) with
//! Berlekamp-Massey minimal polynomial synthesis, direct residual verification
//! `A * w == b (mod n)`, and exact sparse Gaussian rank-check / fallback.

use std::collections::BTreeMap;

use super::poly_arith::{CountedFp, FieldOpLedger};

/// One sparse inhomogeneous linear equation `sum_{(col, coeff)} coeff * x[col] == rhs (mod n)`.
#[derive(Clone, Debug)]
pub struct SparseModRow {
    pub terms: Vec<(usize, u64)>,
    pub rhs: u64,
}

impl SparseModRow {
    pub fn normalized(raw_terms: &[(usize, i64)], rhs_i64: i64, n: u64) -> Self {
        let mut map: BTreeMap<usize, u64> = BTreeMap::new();
        for &(col, val) in raw_terms {
            let v_mod = val.rem_euclid(n as i64) as u64;
            if v_mod != 0 {
                let entry = map.entry(col).or_insert(0);
                *entry = (*entry + v_mod) % n;
            }
        }
        let terms: Vec<(usize, u64)> = map.into_iter().filter(|&(_, v)| v != 0).collect();
        let rhs = rhs_i64.rem_euclid(n as i64) as u64;
        Self { terms, rhs }
    }
}

/// Complete linear-algebra solve receipt over `Z/nZ`.
#[derive(Clone, Debug)]
pub struct SparseLaOutcome {
    pub solution: Vec<u64>,
    pub used_wiedemann: bool,
    pub wiedemann_degree: usize,
    pub ledger: FieldOpLedger,
}

fn splitmix64_next(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

/// Berlekamp-Massey minimal linear recurrence over prime field `F_n`.
/// Returns connection polynomial `C = [1, c_1, ..., c_L]` such that
/// `s[k] + c_1*s[k-1] + ... + c_L*s[k-L] == 0 (mod n)` for all `L <= k < s.len()`.
pub fn berlekamp_massey_mod_n(seq: &[u64], f: &mut CountedFp) -> Vec<u64> {
    let mut c = vec![1u64];
    let mut b = vec![1u64];
    let mut l = 0usize;
    let mut m = 1usize;
    let mut b_scalar = 1u64;

    for idx in 0..seq.len() {
        let mut d = seq[idx] % f.p;
        for i in 1..=l {
            if c[i] != 0 && seq[idx - i] != 0 {
                let prod = f.mul(c[i], seq[idx - i]);
                d = f.add(d, prod);
            }
        }
        if d == 0 {
            m += 1;
        } else if 2 * l <= idx {
            let t = c.clone();
            let inv_b = f.inv(b_scalar);
            let coef = f.mul(d, inv_b);
            let need_len = c.len().max(b.len() + m);
            c.resize(need_len, 0);
            for (j, &bj) in b.iter().enumerate() {
                if bj != 0 {
                    let sub_val = f.mul(coef, bj);
                    c[j + m] = f.sub(c[j + m], sub_val);
                }
            }
            l = idx + 1 - l;
            b = t;
            b_scalar = d;
            m = 1;
        } else {
            let inv_b = f.inv(b_scalar);
            let coef = f.mul(d, inv_b);
            let need_len = c.len().max(b.len() + m);
            c.resize(need_len, 0);
            for (j, &bj) in b.iter().enumerate() {
                if bj != 0 {
                    let sub_val = f.mul(coef, bj);
                    c[j + m] = f.sub(c[j + m], sub_val);
                }
            }
            m += 1;
        }
    }
    c.truncate(l + 1);
    c
}

fn verify_sparse_solution(rows: &[SparseModRow], sol: &[u64], f: &mut CountedFp) -> bool {
    for row in rows {
        let mut acc = 0u64;
        for &(col, coeff) in &row.terms {
            if sol[col] != 0 && coeff != 0 {
                let prod = if coeff == 1 {
                    sol[col]
                } else {
                    f.mul(coeff, sol[col])
                };
                acc = if acc == 0 { prod } else { f.add(acc, prod) };
            }
        }
        if acc != row.rhs % f.p {
            return false;
        }
    }
    true
}

/// Apply `y = D_1 * A^T * (D_2 * (A * v)) (mod n)` in `O(nnz(A))` field operations.
fn apply_preconditioned_normal_op(
    rows: &[SparseModRow],
    num_cols: usize,
    d1: &[u64],
    d2: &[u64],
    v: &[u64],
    f: &mut CountedFp,
) -> Vec<u64> {
    let mut out = vec![0u64; num_cols];
    for (r_idx, row) in rows.iter().enumerate() {
        let mut dot = 0u64;
        for &(col, coeff) in &row.terms {
            let vc = v[col];
            if vc != 0 && coeff != 0 {
                let prod = if coeff == 1 { vc } else { f.mul(coeff, vc) };
                dot = if dot == 0 { prod } else { f.add(dot, prod) };
            }
        }
        if dot == 0 {
            continue;
        }
        let scaled_row = f.mul(d2[r_idx], dot);
        for &(col, coeff) in &row.terms {
            if coeff != 0 {
                let contrib = if coeff == 1 {
                    scaled_row
                } else {
                    f.mul(coeff, scaled_row)
                };
                out[col] = if out[col] == 0 {
                    contrib
                } else {
                    f.add(out[col], contrib)
                };
            }
        }
    }
    for c in 0..num_cols {
        if out[c] != 0 {
            out[c] = f.mul(d1[c], out[c]);
        }
    }
    out
}

/// Solve sparse linear system `A * x == rhs (mod n)` (`n` prime):
/// 1. First checks rank / pivoting or attempts Sparse Krylov Wiedemann on `D_1 A^T D_2 A x = D_1 A^T D_2 b`.
/// 2. Falls back to exact sparse Gaussian elimination if `rank(A) < num_cols` (returning `None`)
///    or if isotropic cones occur on small moduli.
pub fn solve_sparse_system_mod_n(
    rows: &[SparseModRow],
    num_cols: usize,
    n: u64,
) -> Option<SparseLaOutcome> {
    if rows.len() < num_cols {
        return None;
    }
    let mut f = CountedFp::new(n);

    // First run sparse pivot check to confirm full column rank `num_cols` before Krylov solve
    // (or use Sparse Wiedemann directly and only fall back to Gaussian check if Wiedemann fails!).
    // Trying Sparse Wiedemann first gives genuine O(M * nnz(A)) Krylov solving on full-rank systems!
    let mut rng_state = 0x5252_5041_4445_4943u64 ^ (rows.len() as u64) ^ ((num_cols as u64) << 32);
    for _attempt in 0..3 {
        let d1: Vec<u64> = (0..num_cols)
            .map(|_| 1 + (splitmix64_next(&mut rng_state) % (n - 1)))
            .collect();
        let d2: Vec<u64> = (0..rows.len())
            .map(|_| 1 + (splitmix64_next(&mut rng_state) % (n - 1)))
            .collect();
        let u_proj: Vec<u64> = (0..num_cols)
            .map(|_| 1 + (splitmix64_next(&mut rng_state) % (n - 1)))
            .collect();

        // b_tilde = D_1 * A^T * D_2 * rhs
        let mut b_tilde = vec![0u64; num_cols];
        for (r_idx, row) in rows.iter().enumerate() {
            if row.rhs == 0 {
                continue;
            }
            let scaled = f.mul(d2[r_idx], row.rhs);
            for &(col, coeff) in &row.terms {
                let contrib = if coeff == 1 {
                    scaled
                } else {
                    f.mul(coeff, scaled)
                };
                b_tilde[col] = if b_tilde[col] == 0 {
                    contrib
                } else {
                    f.add(b_tilde[col], contrib)
                };
            }
        }
        for c in 0..num_cols {
            if b_tilde[c] != 0 {
                b_tilde[c] = f.mul(d1[c], b_tilde[c]);
            }
        }
        if b_tilde.iter().all(|&v| v == 0) {
            continue;
        }

        // Generate 2*num_cols Krylov vectors y_k = B^k b_tilde
        let k_len = 2 * num_cols;
        let mut krylov_vecs: Vec<Vec<u64>> = Vec::with_capacity(k_len);
        let mut seq = Vec::with_capacity(k_len);
        let mut cur = b_tilde;
        for step in 0..k_len {
            let mut s_val = 0u64;
            for c in 0..num_cols {
                if cur[c] != 0 {
                    let prod = f.mul(u_proj[c], cur[c]);
                    s_val = if s_val == 0 { prod } else { f.add(s_val, prod) };
                }
            }
            seq.push(s_val);
            if step + 1 < k_len {
                let nv = apply_preconditioned_normal_op(rows, num_cols, &d1, &d2, &cur, &mut f);
                krylov_vecs.push(cur);
                cur = nv;
            } else {
                krylov_vecs.push(cur);
                break;
            }
        }

        let conn = berlekamp_massey_mod_n(&seq, &mut f);
        let deg_l = conn.len().saturating_sub(1);
        // Require full Krylov degree `deg_l == num_cols` with nonzero constant term `conn[deg_l] != 0`,
        // certifying `rank(D_1 A^T D_2 A) == num_cols` and therefore unique full-rank solution `ker(A) = {0}`!
        if deg_l != num_cols || conn[deg_l] == 0 {
            continue;
        }

        // B * (y_{L-1} + c_1*y_{L-2} + ... + c_{L-1}*y_0) = -c_L * b_tilde
        let mut comb = krylov_vecs[deg_l - 1].clone();
        for i in 1..deg_l {
            let ci = conn[i];
            if ci == 0 {
                continue;
            }
            let y_vec = &krylov_vecs[deg_l - 1 - i];
            for c in 0..num_cols {
                if y_vec[c] != 0 {
                    let prod = f.mul(ci, y_vec[c]);
                    comb[c] = if comb[c] == 0 {
                        prod
                    } else {
                        f.add(comb[c], prod)
                    };
                }
            }
        }
        let inv_cl = f.inv(conn[deg_l]);
        let neg_inv_cl = f.neg(inv_cl);
        for val in &mut comb {
            if *val != 0 {
                *val = f.mul(*val, neg_inv_cl);
            }
        }
        if verify_sparse_solution(rows, &comb, &mut f) {
            return Some(SparseLaOutcome {
                solution: comb,
                used_wiedemann: true,
                wiedemann_degree: deg_l,
                ledger: f.ledger,
            });
        }
    }

    // Exact sparse Gaussian elimination fallback / rank detector over F_n
    let mut pivots: BTreeMap<usize, (BTreeMap<usize, u64>, u64)> = BTreeMap::new();
    for row in rows {
        let mut cur: BTreeMap<usize, u64> = row.terms.iter().copied().collect();
        let mut cur_rhs = row.rhs % n;
        while let Some(&lead_c) = cur.keys().next() {
            let lead_v = cur[&lead_c];
            if let Some((p_row, p_rhs)) = pivots.get(&lead_c) {
                for (&pc, &pv) in p_row {
                    let prod = f.mul(lead_v, pv);
                    let old = cur.get(&pc).copied().unwrap_or(0);
                    let nv = f.sub(old, prod);
                    if nv == 0 {
                        cur.remove(&pc);
                    } else {
                        cur.insert(pc, nv);
                    }
                }
                if *p_rhs != 0 {
                    let prod = f.mul(lead_v, *p_rhs);
                    cur_rhs = f.sub(cur_rhs, prod);
                }
            } else {
                let inv_v = if lead_v == 1 { 1 } else { f.inv(lead_v) };
                let norm_row: BTreeMap<usize, u64> = cur
                    .into_iter()
                    .map(|(c, v)| (c, if inv_v == 1 { v } else { f.mul(v, inv_v) }))
                    .collect();
                let norm_rhs = if cur_rhs == 0 || inv_v == 1 {
                    cur_rhs
                } else {
                    f.mul(cur_rhs, inv_v)
                };
                pivots.insert(lead_c, (norm_row, norm_rhs));
                break;
            }
        }
        if pivots.len() == num_cols {
            break;
        }
    }

    if pivots.len() < num_cols {
        return None;
    }

    let mut sol = vec![0u64; num_cols];
    for c in (0..num_cols).rev() {
        let (p_row, p_rhs) = &pivots[&c];
        let mut val = *p_rhs;
        for (&other_c, &coeff) in p_row {
            if other_c > c && sol[other_c] != 0 && coeff != 0 {
                let prod = f.mul(coeff, sol[other_c]);
                val = f.sub(val, prod);
            }
        }
        sol[c] = val;
    }
    if !verify_sparse_solution(rows, &sol, &mut f) {
        return None;
    }
    Some(SparseLaOutcome {
        solution: sol,
        used_wiedemann: false,
        wiedemann_degree: 0,
        ledger: f.ledger,
    })
}
