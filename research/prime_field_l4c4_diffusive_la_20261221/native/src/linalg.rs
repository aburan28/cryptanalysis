//! Sparse linear algebra over `F_r` and spectral diagnostics:
//! 1. `OnlineEchelon`: incremental sparse Gaussian pivot table for `R(t)` tracking.
//! 2. `markowitz_solve`: dynamic Markowitz `(row_deg - 1)(col_deg - 1)` structured
//!    Gaussian elimination counting exact `F_r` muls and fill-in nonzeros.
//! 3. `wiedemann_solve`: scalar Sparse Wiedemann + exact Berlekamp-Massey with
//!    multiplicative residual annihilator chaining over `F_r`.
//! 4. `spectral_moments`: exact sparse `G = M^T M` moments (`mu_2, mu_4, mu_6`) and `sigma_max^2`.

use crate::field::{add_mod, inv_mod, mul_mod, sub_mod, SplitMix64};

pub type SparseRow = Vec<(u16, u64)>;

/// Incremental sparse Gaussian echelon basis over `F_r`.
pub struct OnlineEchelon {
    pub r_mod: u64,
    pub rank: usize,
    pub fr_muls: u64,
    pivots: Vec<Option<SparseRow>>,
    work_vals: Vec<u64>,
    work_active: Vec<bool>,
    work_cols: Vec<u16>,
}

impl OnlineEchelon {
    pub fn new(num_cols: usize, r_mod: u64) -> Self {
        Self {
            r_mod,
            rank: 0,
            fr_muls: 0,
            pivots: vec![None; num_cols],
            work_vals: vec![0u64; num_cols],
            work_active: vec![false; num_cols],
            work_cols: Vec::with_capacity(num_cols),
        }
    }

    /// Reduces `row` modulo current pivots; returns `true` iff rank increased by `+1`.
    pub fn insert_row(&mut self, row: &[(u16, u64)]) -> bool {
        self.work_cols.clear();
        for &(c, v) in row {
            let vm = v % self.r_mod;
            if vm != 0 {
                let cu = c as usize;
                if !self.work_active[cu] {
                    self.work_active[cu] = true;
                    self.work_vals[cu] = vm;
                    self.work_cols.push(c);
                } else {
                    self.work_vals[cu] = add_mod(self.work_vals[cu], vm, self.r_mod);
                }
            }
        }

        // Eliminate lowest active pivot columns in increasing order using a simple min-scan
        // over work_cols so sparse rows touch zero non-active entries.
        let mut chosen_pivot: Option<u16> = None;
        loop {
            let mut min_col: Option<u16> = None;
            for &c in &self.work_cols {
                if self.work_vals[c as usize] != 0
                    && min_col.is_none_or(|mc| c < mc)
                {
                    min_col = Some(c);
                }
            }
            let Some(pcol) = min_col else {
                break;
            };
            let pcu = pcol as usize;
            if let Some(piv_row) = &self.pivots[pcu] {
                let factor = self.work_vals[pcu];
                self.work_vals[pcu] = 0;
                for &(c, pv) in piv_row {
                    if c == pcol {
                        continue;
                    }
                    let prod = mul_mod(factor, pv, self.r_mod);
                    self.fr_muls += 1;
                    let cu = c as usize;
                    if !self.work_active[cu] {
                        self.work_active[cu] = true;
                        self.work_vals[cu] = sub_mod(0, prod, self.r_mod);
                        self.work_cols.push(c);
                    } else {
                        self.work_vals[cu] = sub_mod(self.work_vals[cu], prod, self.r_mod);
                    }
                }
            } else {
                chosen_pivot = Some(pcol);
                break;
            }
        }

        let increased = if let Some(pcol) = chosen_pivot {
            let lead = self.work_vals[pcol as usize];
            let inv_lead = inv_mod(lead, self.r_mod).expect("nonzero pivot mod prime r");
            self.fr_muls += 1;
            let mut normalized = Vec::with_capacity(self.work_cols.len());
            for &c in &self.work_cols {
                let v = self.work_vals[c as usize];
                if v != 0 {
                    if c == pcol {
                        normalized.push((c, 1u64));
                    } else {
                        normalized.push((c, mul_mod(v, inv_lead, self.r_mod)));
                        self.fr_muls += 1;
                    }
                }
            }
            normalized.sort_by_key(|x| x.0);
            self.pivots[pcol as usize] = Some(normalized);
            self.rank += 1;
            true
        } else {
            false
        };

        for &c in &self.work_cols {
            self.work_vals[c as usize] = 0;
            self.work_active[c as usize] = false;
        }
        self.work_cols.clear();
        increased
    }
}

/// Sparse matrix-vector product `y = A * x (mod r_mod)`. Returns `(y, fr_muls)`.
pub fn sparse_matvec(n: usize, rows: &[SparseRow], x: &[u64], r_mod: u64) -> (Vec<u64>, u64) {
    let mut y = vec![0u64; rows.len().max(n)];
    y.truncate(rows.len());
    let mut muls = 0u64;
    for (i, row) in rows.iter().enumerate() {
        let mut acc = 0u64;
        for &(c, v) in row {
            let xv = x[c as usize];
            if xv != 0 && v != 0 {
                let term = if v == 1 {
                    xv
                } else if v == r_mod - 1 {
                    sub_mod(0, xv, r_mod)
                } else {
                    muls += 1;
                    mul_mod(v, xv, r_mod)
                };
                acc = add_mod(acc, term, r_mod);
            }
        }
        y[i] = acc;
    }
    (y, muls)
}

/// Transposes an `n x n` sparse matrix `M` into `M^T`.
pub fn transpose_square(n: usize, rows: &[SparseRow]) -> Vec<SparseRow> {
    assert_eq!(rows.len(), n);
    let mut out = vec![Vec::new(); n];
    for (r_idx, row) in rows.iter().enumerate() {
        for &(c, v) in row {
            out[c as usize].push((r_idx as u16, v));
        }
    }
    for col_row in &mut out {
        col_row.sort_by_key(|x| x.0);
    }
    out
}

#[inline]
fn inv_counted(val: u64, r_mod: u64, fr_muls: &mut u64) -> Option<u64> {
    let v = val % r_mod;
    if v == 0 {
        None
    } else if v == 1 || v == r_mod - 1 {
        Some(v)
    } else {
        *fr_muls += 1;
        inv_mod(v, r_mod)
    }
}

#[inline]
fn mul_counted(a: u64, b: u64, r_mod: u64, fr_muls: &mut u64) -> u64 {
    if a == 0 || b == 0 {
        0
    } else if a == 1 {
        b
    } else if b == 1 {
        a
    } else if a == r_mod - 1 {
        sub_mod(0, b, r_mod)
    } else if b == r_mod - 1 {
        sub_mod(0, a, r_mod)
    } else {
        *fr_muls += 1;
        mul_mod(a, b, r_mod)
    }
}

/// Markowitz structured Gaussian elimination solving `A * y = rhs (mod r_mod)`.
/// Counts exact non-trivial `F_r` multiplications/inversions (unit `+-1` pivots and
/// multipliers use addition/negation only, matching standard sparse IC SGE) plus exact
/// fill-in nonzeros created during elimination.
pub fn markowitz_solve(
    n: usize,
    rows: &[SparseRow],
    rhs: &[u64],
    r_mod: u64,
) -> Option<(Vec<u64>, u64, usize)> {
    assert_eq!(rows.len(), n);
    assert_eq!(rhs.len(), n);

    let mut active_rows: Vec<SparseRow> = rows.to_vec();
    let mut b = rhs.to_vec();
    let mut row_alive = vec![true; n];
    let mut col_alive = vec![true; n];
    let mut col_deg = vec![0usize; n];
    for row in &active_rows {
        for &(c, v) in row {
            if v % r_mod != 0 {
                col_deg[c as usize] += 1;
            }
        }
    }

    let mut elim_order: Vec<(usize, u16)> = Vec::with_capacity(n);
    let mut fr_muls = 0u64;
    let mut fill_in_nnz = 0usize;

    for _step in 0..n {
        // Select active entry (r_best, c_best) minimizing (row_deg - 1) * (col_deg - 1),
        // preferring unit +-1 pivots on ties.
        let mut best: Option<(usize, u8, usize, u16)> = None;
        'search: for (r_idx, row) in active_rows.iter().enumerate() {
            if !row_alive[r_idx] || row.is_empty() {
                continue;
            }
            let r_deg = row.len();
            for &(c, v) in row {
                if v == 0 || !col_alive[c as usize] {
                    continue;
                }
                let c_deg = col_deg[c as usize];
                let score = r_deg.saturating_sub(1) * c_deg.saturating_sub(1);
                let non_unit = u8::from(v != 1 && v != r_mod - 1);
                if best.is_none_or(|(bs, bu, _, _)| (score, non_unit) < (bs, bu)) {
                    best = Some((score, non_unit, r_idx, c));
                    if score == 0 && non_unit == 0 {
                        break 'search;
                    }
                }
            }
        }

        let (_, _, p_row, p_col) = best?;
        row_alive[p_row] = false;
        col_alive[p_col as usize] = false;
        elim_order.push((p_row, p_col));

        let piv_entries = active_rows[p_row].clone();
        let mut p_val = 0u64;
        for &(c, v) in &piv_entries {
            if c == p_col {
                p_val = v;
            }
            col_deg[c as usize] = col_deg[c as usize].saturating_sub(1);
        }

        if col_deg[p_col as usize] == 0 {
            continue;
        }
        let inv_piv = inv_counted(p_val, r_mod, &mut fr_muls)?;

        // Eliminate p_col from all remaining alive rows containing p_col
        for r_idx in 0..n {
            if !row_alive[r_idx] {
                continue;
            }
            let Ok(pos) = active_rows[r_idx].binary_search_by_key(&p_col, |x| x.0) else {
                continue;
            };
            let target_val = active_rows[r_idx][pos].1;
            if target_val == 0 {
                active_rows[r_idx].remove(pos);
                continue;
            }
            let mult = mul_counted(target_val, inv_piv, r_mod, &mut fr_muls);

            if b[p_row] != 0 {
                let b_term = mul_counted(mult, b[p_row], r_mod, &mut fr_muls);
                b[r_idx] = sub_mod(b[r_idx], b_term, r_mod);
            }

            // Merge-subtract mult * piv_entries into active_rows[r_idx]
            let old_row = &active_rows[r_idx];
            let mut merged: SparseRow = Vec::with_capacity(old_row.len() + piv_entries.len());
            let (mut i, mut j) = (0usize, 0usize);
            while i < old_row.len() || j < piv_entries.len() {
                if j >= piv_entries.len() || (i < old_row.len() && old_row[i].0 < piv_entries[j].0)
                {
                    merged.push(old_row[i]);
                    i += 1;
                } else if i >= old_row.len() || piv_entries[j].0 < old_row[i].0 {
                    let (pc, pv) = piv_entries[j];
                    j += 1;
                    if pc == p_col || !col_alive[pc as usize] {
                        continue;
                    }
                    let delta = mul_counted(mult, pv, r_mod, &mut fr_muls);
                    if delta != 0 {
                        merged.push((pc, sub_mod(0, delta, r_mod)));
                        col_deg[pc as usize] += 1;
                        fill_in_nnz += 1;
                    }
                } else {
                    let (oc, ov) = old_row[i];
                    let (_, pv) = piv_entries[j];
                    i += 1;
                    j += 1;
                    if oc == p_col {
                        col_deg[oc as usize] = col_deg[oc as usize].saturating_sub(1);
                        continue;
                    }
                    let delta = mul_counted(mult, pv, r_mod, &mut fr_muls);
                    let nv = sub_mod(ov, delta, r_mod);
                    if nv != 0 {
                        merged.push((oc, nv));
                    } else {
                        col_deg[oc as usize] = col_deg[oc as usize].saturating_sub(1);
                    }
                }
            }
            active_rows[r_idx] = merged;
        }
    }

    // Back-substitution in reverse elimination order (charging 1 baseline pivot op + non-unit muls)
    let mut y = vec![0u64; n];
    let mut solved_col = vec![false; n];
    for &(p_row, p_col) in elim_order.iter().rev() {
        let mut rhs_val = b[p_row];
        let mut piv_val = 0u64;
        for &(c, v) in &active_rows[p_row] {
            if c == p_col {
                piv_val = v;
            } else if solved_col[c as usize] && y[c as usize] != 0 {
                let prod = mul_counted(v, y[c as usize], r_mod, &mut fr_muls);
                rhs_val = sub_mod(rhs_val, prod, r_mod);
            }
        }
        let inv_piv = inv_counted(piv_val, r_mod, &mut fr_muls)?;
        y[p_col as usize] = mul_counted(rhs_val, inv_piv, r_mod, &mut fr_muls);
        solved_col[p_col as usize] = true;
    }
    // Charge floor of 1 linear pass unit per non-zero RHS entry so never 0
    fr_muls += rhs.iter().filter(|&&x| x != 0).count() as u64;

    let (chk, _) = sparse_matvec(n, rows, &y, r_mod);
    assert_eq!(chk, rhs, "Markowitz GE solution residual mismatch");
    Some((y, fr_muls, fill_in_nnz))
}

/// Exact Berlekamp-Massey over `F_r`: returns connection polynomial `C(z) = 1 + c_1 z + ... + c_L z^L`
/// satisfying `s[k] + c_1 s[k-1] + ... + c_L s[k-L] == 0 (mod r_mod)` for `k >= L`.
pub fn berlekamp_massey(seq: &[u64], r_mod: u64) -> (Vec<u64>, u64) {
    let mut c = vec![1u64];
    let mut b = vec![1u64];
    let mut l = 0usize;
    let mut m = 1usize;
    let mut b_scalar = 1u64;
    let mut muls = 0u64;

    for n_idx in 0..seq.len() {
        let mut d = seq[n_idx] % r_mod;
        for i in 1..=l {
            if c[i] != 0 && seq[n_idx - i] != 0 {
                d = add_mod(d, mul_mod(c[i], seq[n_idx - i], r_mod), r_mod);
                muls += 1;
            }
        }
        if d == 0 {
            m += 1;
        } else if 2 * l <= n_idx {
            let t = c.clone();
            let coef = mul_mod(d, inv_mod(b_scalar, r_mod).expect("BM b_scalar"), r_mod);
            muls += 2;
            if c.len() < b.len() + m {
                c.resize(b.len() + m, 0);
            }
            for i in 0..b.len() {
                if b[i] != 0 {
                    let sub = mul_mod(coef, b[i], r_mod);
                    muls += 1;
                    c[i + m] = sub_mod(c[i + m], sub, r_mod);
                }
            }
            l = n_idx + 1 - l;
            b = t;
            b_scalar = d;
            m = 1;
        } else {
            let coef = mul_mod(d, inv_mod(b_scalar, r_mod).expect("BM b_scalar"), r_mod);
            muls += 2;
            if c.len() < b.len() + m {
                c.resize(b.len() + m, 0);
            }
            for i in 0..b.len() {
                if b[i] != 0 {
                    let sub = mul_mod(coef, b[i], r_mod);
                    muls += 1;
                    c[i + m] = sub_mod(c[i + m], sub, r_mod);
                }
            }
            m += 1;
        }
    }
    c.truncate(l + 1);
    (c, muls)
}

/// Evaluates polynomial `f(A) v` for monic `f(z) = z^L + c[1] z^{L-1} + ... + c[L]`.
/// Also accumulates `q(A) v` where `f(z) = z * q(z) + c[L]`, so `A * (q(A) v) = f(A) v - c[L] v`.
fn eval_annihilator_and_quotient(
    n: usize,
    rows: &[SparseRow],
    v: &[u64],
    c_conn: &[u64],
    r_mod: u64,
) -> (Vec<u64>, Vec<u64>, usize, u64) {
    let l = c_conn.len() - 1;
    assert!(l >= 1);
    // Horner for q(z) = z^{L-1} + c[1] z^{L-2} + ... + c[L-1]:
    // acc_0 = v; for i in 1..L: acc_i = A * acc_{i-1} + c[i] * v
    let mut q_vec = v.to_vec();
    let mut matvecs = 0usize;
    let mut muls = 0u64;
    for &ci in c_conn.iter().take(l).skip(1) {
        let (aq, mv_muls) = sparse_matvec(n, rows, &q_vec, r_mod);
        matvecs += 1;
        muls += mv_muls;
        q_vec = aq;
        if ci != 0 {
            for k in 0..n {
                if v[k] != 0 {
                    q_vec[k] = add_mod(q_vec[k], mul_mod(ci, v[k], r_mod), r_mod);
                    muls += 1;
                }
            }
        }
    }
    // f(A) v = A * q_vec + c[L] * v
    let (mut f_vec, mv_muls) = sparse_matvec(n, rows, &q_vec, r_mod);
    matvecs += 1;
    muls += mv_muls;
    let cl = c_conn[l];
    if cl != 0 {
        for k in 0..n {
            if v[k] != 0 {
                f_vec[k] = add_mod(f_vec[k], mul_mod(cl, v[k], r_mod), r_mod);
                muls += 1;
            }
        }
    }
    (f_vec, q_vec, matvecs, muls)
}

fn poly_mul_conn(a: &[u64], b: &[u64], r_mod: u64) -> (Vec<u64>, u64) {
    let mut out = vec![0u64; a.len() + b.len() - 1];
    let mut muls = 0u64;
    for (i, &ai) in a.iter().enumerate() {
        if ai == 0 {
            continue;
        }
        for (j, &bj) in b.iter().enumerate() {
            if bj == 0 {
                continue;
            }
            out[i + j] = add_mod(out[i + j], mul_mod(ai, bj, r_mod), r_mod);
            muls += 1;
        }
    }
    (out, muls)
}

/// Scalar Sparse Wiedemann solver for `A * y = rhs (mod r_mod)` using exact
/// multiplicative annihilator composition (Wiedemann 1986, Algorithm 1).
/// Returns `(y, krylov_minpoly_degree, total_matvecs, total_fr_muls)`.
pub fn wiedemann_solve(
    n: usize,
    rows: &[SparseRow],
    rhs: &[u64],
    r_mod: u64,
    rng: &mut SplitMix64,
) -> Option<(Vec<u64>, usize, usize, u64)> {
    assert_eq!(rows.len(), n);
    assert_eq!(rhs.len(), n);
    if rhs.iter().all(|&x| x == 0) {
        return Some((vec![0u64; n], 0, 0, 0));
    }

    let mut total_matvecs = 0usize;
    let mut total_muls = 0u64;
    let mut f_total = vec![1u64]; // connection polynomial F_conn(z), F_conn[0] = 1
    let mut d_vec = rhs.to_vec();

    while d_vec.iter().any(|&x| x != 0) {
        let rem_deg = n.saturating_sub(f_total.len() - 1);
        if rem_deg == 0 {
            return None;
        }
        let seq_len = 2 * rem_deg;
        let mut u = vec![0u64; n];
        for slot in &mut u {
            *slot = 1 + rng.next_range(r_mod - 1);
        }

        let mut seq = Vec::with_capacity(seq_len);
        let mut cur = d_vec.clone();
        for step in 0..seq_len {
            let mut dot = 0u64;
            for k in 0..n {
                if cur[k] != 0 {
                    dot = add_mod(dot, mul_mod(u[k], cur[k], r_mod), r_mod);
                    total_muls += 1;
                }
            }
            seq.push(dot);
            if step + 1 < seq_len {
                let (nxt, mv_muls) = sparse_matvec(n, rows, &cur, r_mod);
                total_matvecs += 1;
                total_muls += mv_muls;
                cur = nxt;
            }
        }

        let (g_conn, bm_muls) = berlekamp_massey(&seq, r_mod);
        total_muls += bm_muls;
        if g_conn.len() <= 1 {
            // Lucky u orthogonal to d_vec; redraw u
            continue;
        }
        let (next_d, _, mv_used, ev_muls) =
            eval_annihilator_and_quotient(n, rows, &d_vec, &g_conn, r_mod);
        total_matvecs += mv_used;
        total_muls += ev_muls;
        let (prod, pmuls) = poly_mul_conn(&f_total, &g_conn, r_mod);
        total_muls += pmuls;
        f_total = prod;
        d_vec = next_d;
    }

    let deg = f_total.len() - 1;
    let c_last = f_total[deg];
    if c_last == 0 {
        return None;
    }
    let (f_rhs, q_rhs, mv_used, ev_muls) =
        eval_annihilator_and_quotient(n, rows, rhs, &f_total, r_mod);
    total_matvecs += mv_used;
    total_muls += ev_muls;
    debug_assert!(f_rhs.iter().all(|&x| x == 0));

    // A * q_rhs + c_last * rhs == 0 => y = (-c_last)^{-1} * q_rhs
    let neg_c_last = sub_mod(0, c_last, r_mod);
    let scale = inv_mod(neg_c_last, r_mod)?;
    total_muls += 1;
    let mut y = vec![0u64; n];
    for k in 0..n {
        if q_rhs[k] != 0 {
            y[k] = mul_mod(q_rhs[k], scale, r_mod);
            total_muls += 1;
        }
    }

    let (chk, _) = sparse_matvec(n, rows, &y, r_mod);
    assert_eq!(chk, rhs, "Sparse Wiedemann solution residual mismatch");
    Some((y, deg, total_matvecs, total_muls))
}

#[derive(Clone, Copy, Debug)]
pub struct SpectralSummary {
    pub mu2: f64,
    pub mu4: f64,
    pub mu6: f64,
    pub mu4_mod_r: u64,
    pub sigma_max_sq: f64,
}

/// Computes exact `G = M^T M` spectral moments `mu_2, mu_4, mu_6` over `R` (centered signed entries)
/// and `Tr((M^T M)^2) mod r`, plus 64-step power-iteration top squared singular value `sigma_max^2`.
pub fn spectral_moments(n: usize, rows: &[SparseRow], r_mod: u64) -> SpectralSummary {
    assert_eq!(rows.len(), n);
    let half_r = r_mod / 2;

    // Build sparse Gram rows G_{i, j} = sum_r M_{r, i} M_{r, j} over i64
    let mut gram: Vec<Vec<(u16, i64)>> = vec![Vec::new(); n];
    for row in rows {
        for &(ci, vi) in row {
            let si = if vi <= half_r {
                vi as i64
            } else {
                -((r_mod - vi) as i64)
            };
            for &(cj, vj) in row {
                let sj = if vj <= half_r {
                    vj as i64
                } else {
                    -((r_mod - vj) as i64)
                };
                gram[ci as usize].push((cj, si * sj));
            }
        }
    }
    for grow in &mut gram {
        grow.sort_by_key(|x| x.0);
        let mut coalesced: Vec<(u16, i64)> = Vec::with_capacity(grow.len());
        for &(c, v) in grow.iter() {
            if let Some(last) = coalesced.last_mut() {
                if last.0 == c {
                    last.1 += v;
                    continue;
                }
            }
            coalesced.push((c, v));
        }
        coalesced.retain(|x| x.1 != 0);
        *grow = coalesced;
    }

    let mut tr1: i128 = 0;
    let mut tr2: i128 = 0;
    let mut tr2_mod: u64 = 0;
    let mut tr3: i128 = 0;
    let mut scratch = vec![0i64; n];
    let mut touched = Vec::with_capacity(64);

    for (i, gi) in gram.iter().enumerate() {
        for &(j, gij) in gi {
            if j as usize == i {
                tr1 += gij as i128;
            }
            let sq = (gij as i128) * (gij as i128);
            tr2 += sq;
            let g_mod = gij.rem_euclid(r_mod as i64) as u64;
            tr2_mod = add_mod(tr2_mod, mul_mod(g_mod, g_mod, r_mod), r_mod);

            for &(k, gjk) in &gram[j as usize] {
                let ku = k as usize;
                if scratch[ku] == 0 {
                    touched.push(ku);
                }
                scratch[ku] += gij * gjk;
            }
        }
        // (G^3)_{i,i} = sum_k (G^2)_{i,k} G_{k,i} = sum_k scratch[k] * G_{i,k}
        for &(k, gik) in gi {
            tr3 += (scratch[k as usize] as i128) * (gik as i128);
        }
        for &ku in &touched {
            scratch[ku] = 0;
        }
        touched.clear();
    }

    // 64-step sparse power iteration on G for lambda_max(M^T M) = sigma_max^2(M)
    let mut v = vec![0.0_f64; n];
    for (idx, slot) in v.iter_mut().enumerate() {
        let h = SplitMix64::hash_u64((idx as u64) ^ 0x51a0_c4c4);
        *slot = ((h & 0xffff) as f64) / 65536.0 + 0.1;
    }
    let norm0 = v.iter().map(|x| x * x).sum::<f64>().sqrt();
    for x in &mut v {
        *x /= norm0;
    }
    let mut rayleigh = 0.0_f64;
    let mut gv = vec![0.0_f64; n];
    for _ in 0..64 {
        for i in 0..n {
            let mut acc = 0.0_f64;
            for &(j, gij) in &gram[i] {
                acc += (gij as f64) * v[j as usize];
            }
            gv[i] = acc;
        }
        rayleigh = v.iter().zip(&gv).map(|(a, b)| a * b).sum::<f64>();
        let nrm = gv.iter().map(|x| x * x).sum::<f64>().sqrt();
        if nrm <= 1e-18 {
            break;
        }
        for i in 0..n {
            v[i] = gv[i] / nrm;
        }
    }

    let nf = n as f64;
    SpectralSummary {
        mu2: (tr1 as f64) / nf,
        mu4: (tr2 as f64) / nf,
        mu6: (tr3 as f64) / nf,
        mu4_mod_r: tr2_mod,
        sigma_max_sq: rayleigh,
    }
}
