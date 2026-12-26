//! Exact mod-r linear algebra:
//! 1) Dense Gaussian elimination (used by naive_koblitz_setup),
//! 2) Graph 2-core leaf-peeling + exact sparse Wiedemann + Berlekamp-Massey mod r
//!    (used by engineered_koblitz_setup and prime-field engineered IC).

use crate::fp_curve::mod_inv;

#[derive(Clone, Debug)]
pub struct SparseRow {
    pub terms: Vec<(usize, u64)>, // (col_idx, coeff mod r), deduplicated, nonzero
    pub rhs: u64,
}

#[derive(Clone, Debug)]
pub struct SolveResult {
    pub solution: Vec<u64>,
    pub core_vars: usize,
    pub peeled_vars: usize,
    pub wiedemann_degree: usize,
    pub mod_r_ops: u64,
}

#[inline]
pub fn m_add(a: u64, b: u64, r: u64) -> u64 {
    let s = a + b;
    if s >= r { s - r } else { s }
}

#[inline]
pub fn m_sub(a: u64, b: u64, r: u64) -> u64 {
    if a >= b { a - b } else { a + r - b }
}

#[inline]
pub fn m_mul(a: u64, b: u64, r: u64) -> u64 {
    (a * b) % r
}

/// Dense Gaussian elimination mod r with exact op counting.
pub fn solve_dense_mod_r(rows: &[SparseRow], n_vars: usize, r: u64) -> Option<SolveResult> {
    let m = rows.len();
    if m < n_vars {
        return None;
    }
    let width = n_vars + 1;
    let mut mat = vec![0u64; m * width];
    for (i, row) in rows.iter().enumerate() {
        let base = i * width;
        for &(col, coeff) in &row.terms {
            mat[base + col] = m_add(mat[base + col], coeff % r, r);
        }
        mat[base + n_vars] = row.rhs % r;
    }

    let mut ops = 0u64;
    let mut pivot_row = 0usize;
    for col in 0..n_vars {
        let mut found = None;
        for row in pivot_row..m {
            if mat[row * width + col] != 0 {
                found = Some(row);
                break;
            }
        }
        let prow = found?;
        if prow != pivot_row {
            for c in col..width {
                mat.swap(pivot_row * width + c, prow * width + c);
            }
        }
        let inv = mod_inv(mat[pivot_row * width + col], r);
        ops += 1;
        let pbase = pivot_row * width;
        for c in col..width {
            mat[pbase + c] = m_mul(mat[pbase + c], inv, r);
        }
        ops += (width - col) as u64;

        for row in (pivot_row + 1)..m {
            let rbase = row * width;
            let factor = mat[rbase + col];
            if factor == 0 {
                continue;
            }
            mat[rbase + col] = 0;
            for c in (col + 1)..width {
                let sub = m_mul(factor, mat[pbase + c], r);
                mat[rbase + c] = m_sub(mat[rbase + c], sub, r);
            }
            ops += (width - col - 1) as u64;
        }
        pivot_row += 1;
    }

    // Back-substitution
    let mut sol = vec![0u64; n_vars];
    for col in (0..n_vars).rev() {
        let base = col * width;
        let mut acc = mat[base + n_vars];
        for c in (col + 1)..n_vars {
            let v = mat[base + c];
            if v != 0 {
                acc = m_sub(acc, m_mul(v, sol[c], r), r);
                ops += 1;
            }
        }
        sol[col] = acc;
    }

    if !verify_solution(rows, &sol, r) {
        return None;
    }
    Some(SolveResult {
        solution: sol,
        core_vars: n_vars,
        peeled_vars: 0,
        wiedemann_degree: 0,
        mod_r_ops: ops,
    })
}

/// Exact 2-core leaf-peeling + sparse Wiedemann + Berlekamp-Massey mod r.
/// Zero dense matrix allocation: every core step uses O(nnz) sparse matvecs M = A^T D A.
pub fn solve_2core_wiedemann_mod_r(
    rows: &[SparseRow],
    n_vars: usize,
    r: u64,
    seed: u64,
) -> Option<SolveResult> {
    let m = rows.len();
    if m < n_vars {
        return None;
    }

    let mut ops = 0u64;
    let mut row_active = vec![true; m];
    let mut col_active = vec![true; n_vars];
    let mut col_deg = vec![0usize; n_vars];
    let mut col_rows: Vec<Vec<usize>> = vec![Vec::new(); n_vars];

    for (ri, row) in rows.iter().enumerate() {
        for &(c, coeff) in &row.terms {
            if coeff % r != 0 {
                col_deg[c] += 1;
                col_rows[c].push(ri);
            }
        }
    }

    // Check every variable appears at least once
    if col_deg.contains(&0) {
        return None;
    }

    // Stage 1: exact 2-core leaf peeling (peel all degree-1 columns)
    let mut queue: Vec<usize> = (0..n_vars).filter(|&c| col_deg[c] == 1).collect();
    let mut peel_stack: Vec<(usize, usize, u64)> = Vec::new();

    while let Some(c) = queue.pop() {
        if !col_active[c] || col_deg[c] != 1 {
            continue;
        }
        // Find the unique active row containing c
        let mut found_row = None;
        for &ri in &col_rows[c] {
            if row_active[ri] {
                found_row = Some(ri);
                break;
            }
        }
        let ri = match found_row {
            Some(v) => v,
            None => continue,
        };
        let coeff = rows[ri]
            .terms
            .iter()
            .find(|&&(col, _)| col == c)
            .map(|&(_, v)| v % r)
            .unwrap_or(0);
        if coeff == 0 {
            continue;
        }
        col_active[c] = false;
        row_active[ri] = false;
        peel_stack.push((ri, c, coeff));
        ops += 1;

        for &(other_c, _) in &rows[ri].terms {
            if col_active[other_c] {
                col_deg[other_c] -= 1;
                if col_deg[other_c] == 1 {
                    queue.push(other_c);
                }
            }
        }
    }

    // Collect remaining 2-core columns and rows
    let mut core_cols = Vec::new();
    let mut global_to_core = vec![usize::MAX; n_vars];
    for c in 0..n_vars {
        if col_active[c] {
            if col_deg[c] == 0 {
                return None; // disconnected leaf became isolated
            }
            global_to_core[c] = core_cols.len();
            core_cols.push(c);
        }
    }

    let k_core = core_cols.len();
    let mut core_rows: Vec<(Vec<(usize, u64)>, u64)> = Vec::new();
    for (ri, row) in rows.iter().enumerate() {
        if !row_active[ri] {
            continue;
        }
        let mut terms = Vec::with_capacity(row.terms.len());
        for &(c, coeff) in &row.terms {
            let cc = global_to_core[c];
            if cc != usize::MAX && coeff % r != 0 {
                terms.push((cc, coeff % r));
            }
        }
        if !terms.is_empty() {
            core_rows.push((terms, row.rhs % r));
        }
    }

    let mut sol = vec![0u64; n_vars];
    let mut wied_deg = 0usize;

    // Stage 2: Exact sparse Wiedemann + Berlekamp-Massey mod r on 2-core
    if k_core > 0 {
        if core_rows.len() < k_core {
            return None;
        }
        let (x_core, deg_used, w_ops) =
            sparse_wiedemann_normal_eq(&core_rows, k_core, r, seed)?;
        ops += w_ops;
        wied_deg = deg_used;
        for (cc, &global_c) in core_cols.iter().enumerate() {
            sol[global_c] = x_core[cc];
        }
    }

    // Stage 3: Reverse leaf-peeling back-substitution
    for &(ri, c, coeff) in peel_stack.iter().rev() {
        let mut acc = rows[ri].rhs % r;
        for &(other_c, other_coeff) in &rows[ri].terms {
            if other_c != c {
                acc = m_sub(acc, m_mul(other_coeff % r, sol[other_c], r), r);
                ops += 1;
            }
        }
        sol[c] = m_mul(acc, mod_inv(coeff, r), r);
        ops += 2;
    }

    if !verify_solution(rows, &sol, r) {
        return None;
    }

    Some(SolveResult {
        solution: sol,
        core_vars: k_core,
        peeled_vars: peel_stack.len(),
        wiedemann_degree: wied_deg,
        mod_r_ops: ops,
    })
}

fn sparse_wiedemann_normal_eq(
    core_rows: &[(Vec<(usize, u64)>, u64)],
    k: usize,
    r: u64,
    seed: u64,
) -> Option<(Vec<u64>, usize, u64)> {
    let m = core_rows.len();
    let mut total_ops = 0u64;

    for attempt in 0..8u64 {
        let mut rng = SplitMix64::new(seed ^ (attempt.wrapping_mul(0x9E37_79B9_7F4A_7C15)));
        let diag: Vec<u64> = (0..m).map(|_| 1 + (rng.next() % (r - 1))).collect();
        let u_vec: Vec<u64> = (0..k).map(|_| 1 + (rng.next() % (r - 1))).collect();

        // Compute b_prime = A^T D b
        let mut b_prime = vec![0u64; k];
        for (ri, (terms, rhs)) in core_rows.iter().enumerate() {
            let dr = m_mul(diag[ri], *rhs, r);
            total_ops += 1;
            for &(c, coeff) in terms {
                b_prime[c] = m_add(b_prime[c], m_mul(coeff, dr, r), r);
                total_ops += 1;
            }
        }

        // Handle trivial zero RHS directly
        if b_prime.iter().all(|&v| v == 0) {
            let zeros = vec![0u64; k];
            if verify_core(core_rows, &zeros, r) {
                return Some((zeros, 0, total_ops));
            }
            continue;
        }

        // Compute Krylov scalar sequence s_t = <u, M^t b_prime>, t = 0..2k-1
        let seq_len = 2 * k + 2;
        let mut seq = Vec::with_capacity(seq_len);
        let mut cur = b_prime.clone();
        let mut tmp_row = vec![0u64; m];
        let mut next = vec![0u64; k];

        for _ in 0..seq_len {
            let mut dot = 0u64;
            for i in 0..k {
                dot = m_add(dot, m_mul(u_vec[i], cur[i], r), r);
            }
            total_ops += k as u64;
            seq.push(dot);

            spmv_ata(core_rows, &diag, &cur, &mut tmp_row, &mut next, r, &mut total_ops);
            core::mem::swap(&mut cur, &mut next);
        }

        // Exact Berlekamp-Massey mod r
        let (c_poly, bm_ops) = berlekamp_massey_mod_r(&seq, r);
        total_ops += bm_ops;
        let deg = c_poly.len() - 1;
        if deg == 0 || c_poly[deg] == 0 {
            continue;
        }

        // Minimal polynomial is f(z) = z^deg + c_1 z^{deg-1} + ... + c_deg
        // Solution: x = -c_deg^{-1} * sum_{j=0}^{deg-1} c_j * M^{deg-1-j} b_prime
        // Evaluate via Horner's rule: acc = c_0 * b', then acc = M * acc + c_j * b'
        let mut acc = b_prime.clone(); // c_0 == 1
        for &cj in &c_poly[1..deg] {
            spmv_ata(core_rows, &diag, &acc, &mut tmp_row, &mut next, r, &mut total_ops);
            if cj != 0 {
                for i in 0..k {
                    next[i] = m_add(next[i], m_mul(cj, b_prime[i], r), r);
                }
                total_ops += k as u64;
            }
            core::mem::swap(&mut acc, &mut next);
        }

        let neg_inv = m_sub(0, mod_inv(c_poly[deg], r), r);
        total_ops += 1;
        for val in &mut acc {
            *val = m_mul(*val, neg_inv, r);
        }
        total_ops += k as u64;

        if verify_core(core_rows, &acc, r) {
            return Some((acc, deg, total_ops));
        }
    }
    None
}

fn spmv_ata(
    core_rows: &[(Vec<(usize, u64)>, u64)],
    diag: &[u64],
    v: &[u64],
    tmp: &mut [u64],
    out: &mut [u64],
    r: u64,
    ops: &mut u64,
) {
    for (ri, (terms, _)) in core_rows.iter().enumerate() {
        let mut s = 0u64;
        for &(c, coeff) in terms {
            s = m_add(s, m_mul(coeff, v[c], r), r);
        }
        *ops += terms.len() as u64;
        tmp[ri] = m_mul(diag[ri], s, r);
        *ops += 1;
    }
    out.fill(0);
    for (ri, (terms, _)) in core_rows.iter().enumerate() {
        let t = tmp[ri];
        if t == 0 {
            continue;
        }
        for &(c, coeff) in terms {
            out[c] = m_add(out[c], m_mul(coeff, t, r), r);
        }
        *ops += terms.len() as u64;
    }
}

/// Exact Berlekamp-Massey over F_r. Returns C(z) = [1, c_1, ..., c_L] and mod_r op count.
pub fn berlekamp_massey_mod_r(seq: &[u64], r: u64) -> (Vec<u64>, u64) {
    let mut c = vec![1u64];
    let mut b = vec![1u64];
    let mut l = 0usize;
    let mut m_shift = 1usize;
    let mut b_disc = 1u64;
    let mut ops = 0u64;

    for n in 0..seq.len() {
        let mut d = seq[n] % r;
        for i in 1..=l {
            if i < c.len() {
                d = m_add(d, m_mul(c[i], seq[n - i], r), r);
                ops += 1;
            }
        }
        if d == 0 {
            m_shift += 1;
        } else {
            let t = c.clone();
            let coef = m_mul(d, mod_inv(b_disc, r), r);
            ops += 2;
            let needed = b.len() + m_shift;
            if c.len() < needed {
                c.resize(needed, 0);
            }
            for (i, &bi) in b.iter().enumerate() {
                let idx = i + m_shift;
                c[idx] = m_sub(c[idx], m_mul(coef, bi, r), r);
                ops += 1;
            }
            if 2 * l <= n {
                l = n + 1 - l;
                b = t;
                b_disc = d;
                m_shift = 1;
            } else {
                m_shift += 1;
            }
        }
    }
    c.truncate(l + 1);
    (c, ops)
}

fn verify_core(core_rows: &[(Vec<(usize, u64)>, u64)], x: &[u64], r: u64) -> bool {
    for (terms, rhs) in core_rows {
        let mut acc = 0u64;
        for &(c, coeff) in terms {
            acc = m_add(acc, m_mul(coeff, x[c], r), r);
        }
        if acc != *rhs % r {
            return false;
        }
    }
    true
}

pub fn verify_solution(rows: &[SparseRow], x: &[u64], r: u64) -> bool {
    for row in rows {
        let mut acc = 0u64;
        for &(c, coeff) in &row.terms {
            acc = m_add(acc, m_mul(coeff % r, x[c], r), r);
        }
        if acc != row.rhs % r {
            return false;
        }
    }
    true
}

#[derive(Clone, Copy, Debug)]
pub struct SplitMix64(u64);

impl SplitMix64 {
    pub const fn new(seed: u64) -> Self {
        Self(seed)
    }

    pub fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
}
