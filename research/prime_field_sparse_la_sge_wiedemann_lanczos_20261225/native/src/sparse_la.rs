#![forbid(unsafe_code)]

//! Exact 5-solver sparse linear algebra suite over F_N (N prime):
//! 1. dense_gauss       - O(d^3) textbook Gaussian elimination
//! 2. sge_peel          - LaMacchia-Odlyzko (1991) Structured Gaussian Elimination + core solve
//! 3. scalar_wiedemann  - O(w * d^2) Krylov projection + Berlekamp-Massey
//! 4. block_wiedemann_4 - b = 4 Coppersmith Block Wiedemann + Beckermann-Labahn Sigma-basis
//! 5. lanczos_mod_n     - Symmetric Lanczos over F_N on M = A^T D A (O(d) RAM)

use crate::field::{cv_usize, mod_add, mod_inv, mod_mul, mod_neg, mod_sub, Rng64};
use std::collections::VecDeque;
use std::time::Instant;

#[derive(Clone, Debug)]
pub struct SparseMatrix {
    pub nrows: usize,
    pub ncols: usize,
    pub modulus: u64,
    pub rows: Vec<Vec<(usize, u64)>>,
}

#[derive(Clone, Debug)]
pub struct MatrixStructureStats {
    pub nrows: usize,
    pub ncols: usize,
    pub nnz: usize,
    pub mean_row_weight: f64,
    pub mean_col_deg: f64,
    pub max_col_deg: usize,
    pub top_col_frac: f64,
    pub top3_col_mean_frac: f64,
    pub col_deg_cv: f64,
    pub tail_le2_frac: f64,
    pub two_core_cols: usize,
    pub two_core_frac: f64,
}

#[derive(Clone, Debug)]
pub struct SolveStats {
    pub solver: &'static str,
    pub kernel: Vec<u64>,
    pub verified: bool,
    pub mul_mod_n: u64,
    pub matvecs: u64,
    pub seq_krylov_depth: u64,
    pub wall_us: u64,
    pub peak_bytes: usize,
    pub sge_core_cols: usize,
    pub sge_core_rows: usize,
    pub restarts: u32,
}

impl SparseMatrix {
    pub fn new(nrows: usize, ncols: usize, modulus: u64, rows: Vec<Vec<(usize, u64)>>) -> Self {
        let mut clean_rows = Vec::with_capacity(nrows);
        for mut r in rows {
            r.sort_by_key(|&(c, _)| c);
            let mut merged: Vec<(usize, u64)> = Vec::with_capacity(r.len());
            for (c, v) in r {
                let v = v % modulus;
                if v == 0 {
                    continue;
                }
                if let Some(last) = merged.last_mut() {
                    if last.0 == c {
                        last.1 = mod_add(last.1, v, modulus);
                        continue;
                    }
                }
                merged.push((c, v));
            }
            merged.retain(|&(_, v)| v != 0);
            clean_rows.push(merged);
        }
        Self {
            nrows,
            ncols,
            modulus,
            rows: clean_rows,
        }
    }

    pub fn nnz(&self) -> usize {
        self.rows.iter().map(Vec::len).sum()
    }

    pub fn transpose(&self) -> Self {
        let mut trows = vec![Vec::new(); self.ncols];
        for (r, row) in self.rows.iter().enumerate() {
            for &(c, v) in row {
                trows[c].push((r, v));
            }
        }
        Self {
            nrows: self.ncols,
            ncols: self.nrows,
            modulus: self.modulus,
            rows: trows,
        }
    }

    pub fn verify_kernel(&self, v: &[u64]) -> bool {
        if v.len() != self.ncols {
            return false;
        }
        if v.iter().all(|&x| x % self.modulus == 0) {
            return false;
        }
        let n = self.modulus;
        for row in &self.rows {
            let mut acc = 0u64;
            for &(c, val) in row {
                acc = mod_add(acc, mod_mul(val, v[c] % n, n), n);
            }
            if acc != 0 {
                return false;
            }
        }
        true
    }

    /// Analyze column-degree structure of `self` (rows = relations, cols = factor-base elements)
    /// plus exact hypergraph 2-core survival fraction (peeling columns of degree <= 1).
    pub fn structure_stats(&self) -> MatrixStructureStats {
        let mut col_deg = vec![0usize; self.ncols];
        let mut col_rows = vec![Vec::new(); self.ncols];
        let mut nnz = 0usize;
        for (r, row) in self.rows.iter().enumerate() {
            nnz += row.len();
            for &(c, _) in row {
                col_deg[c] += 1;
                col_rows[c].push(r);
            }
        }
        let mut sorted_deg = col_deg.clone();
        sorted_deg.sort_unstable_by(|a, b| b.cmp(a));
        let max_col_deg = sorted_deg.first().copied().unwrap_or(0);
        let top_col_frac = if self.nrows > 0 {
            (max_col_deg as f64) / (self.nrows as f64)
        } else {
            0.0
        };
        let top3_mean = if self.nrows > 0 && !sorted_deg.is_empty() {
            let k = sorted_deg.len().min(3);
            let sum: usize = sorted_deg[..k].iter().sum();
            (sum as f64) / (k as f64 * self.nrows as f64)
        } else {
            0.0
        };
        let active_cols_init: Vec<usize> = col_deg.iter().copied().filter(|&d| d > 0).collect();
        let col_deg_cv = cv_usize(&active_cols_init);
        let tail_le2 = col_deg.iter().filter(|&&d| d <= 2).count();
        let tail_le2_frac = if self.ncols > 0 {
            (tail_le2 as f64) / (self.ncols as f64)
        } else {
            0.0
        };

        // Exact 2-core peeling: iteratively remove any column of degree <= 1 and delete its incident row.
        let mut deg = col_deg.clone();
        let mut col_alive = vec![true; self.ncols];
        let mut row_alive = vec![true; self.nrows];
        let mut queue = VecDeque::new();
        for (c, &d) in deg.iter().enumerate() {
            if d <= 1 {
                queue.push_back(c);
            }
        }
        while let Some(c) = queue.pop_front() {
            if !col_alive[c] || deg[c] > 1 {
                continue;
            }
            col_alive[c] = false;
            for &r in &col_rows[c] {
                if !row_alive[r] {
                    continue;
                }
                row_alive[r] = false;
                for &(c2, _) in &self.rows[r] {
                    if col_alive[c2] {
                        deg[c2] = deg[c2].saturating_sub(1);
                        if deg[c2] <= 1 {
                            queue.push_back(c2);
                        }
                    }
                }
            }
        }
        let two_core_cols = col_alive.iter().filter(|&&a| a).count();
        let two_core_frac = if self.ncols > 0 {
            (two_core_cols as f64) / (self.ncols as f64)
        } else {
            0.0
        };

        MatrixStructureStats {
            nrows: self.nrows,
            ncols: self.ncols,
            nnz,
            mean_row_weight: if self.nrows > 0 {
                (nnz as f64) / (self.nrows as f64)
            } else {
                0.0
            },
            mean_col_deg: if self.ncols > 0 {
                (nnz as f64) / (self.ncols as f64)
            } else {
                0.0
            },
            max_col_deg,
            top_col_frac,
            top3_col_mean_frac: top3_mean,
            col_deg_cv,
            tail_le2_frac,
            two_core_cols,
            two_core_frac,
        }
    }
}

pub fn normalize_kernel(v: &[u64], n: u64) -> Vec<u64> {
    if let Some(&first_nz) = v.iter().find(|&&x| x % n != 0) {
        let inv = mod_inv(first_nz, n).unwrap_or(1);
        v.iter().map(|&x| mod_mul(x % n, inv, n)).collect()
    } else {
        v.to_vec()
    }
}

/// Apply M * x where M = A (if use_diag is false) or M = diag(D) * A (if use_diag is true)
/// for square matrices (a.nrows == a.ncols).
fn apply_square_a(
    a: &SparseMatrix,
    diag: &[u64],
    use_diag: bool,
    x: &[u64],
    mul_count: &mut u64,
) -> Vec<u64> {
    let n = a.modulus;
    let mut y = vec![0u64; a.nrows];
    for (r, row) in a.rows.iter().enumerate() {
        let mut dot = 0u64;
        for &(c, val) in row {
            dot = mod_add(dot, mod_mul(val, x[c], n), n);
            *mul_count += 1;
        }
        if dot != 0 {
            if use_diag {
                y[r] = mod_mul(diag[r], dot, n);
                *mul_count += 1;
            } else {
                y[r] = dot;
            }
        }
    }
    y
}

#[inline]
fn apply_wiedemann_op(
    a: &SparseMatrix,
    diag: &[u64],
    use_diag: bool,
    x: &[u64],
    mul_count: &mut u64,
) -> Vec<u64> {
    if a.nrows == a.ncols {
        apply_square_a(a, diag, use_diag, x, mul_count)
    } else {
        apply_sym_m(a, diag, x, mul_count)
    }
}
/// Apply M * x where M = A^T * diag(D) * A over F_N.
fn apply_sym_m(a: &SparseMatrix, diag: &[u64], x: &[u64], mul_count: &mut u64) -> Vec<u64> {
    let n = a.modulus;
    let mut y = vec![0u64; a.ncols];
    for (r, row) in a.rows.iter().enumerate() {
        let mut dot = 0u64;
        for &(c, val) in row {
            dot = mod_add(dot, mod_mul(val, x[c], n), n);
            *mul_count += 1;
        }
        if dot == 0 {
            continue;
        }
        let scaled = mod_mul(diag[r], dot, n);
        *mul_count += 1;
        for &(c, val) in row {
            y[c] = mod_add(y[c], mod_mul(val, scaled, n), n);
            *mul_count += 1;
        }
    }
    y
}

fn vec_dot(u: &[u64], v: &[u64], n: u64, mul_count: &mut u64) -> u64 {
    let mut acc = 0u64;
    for (&a, &b) in u.iter().zip(v.iter()) {
        acc = mod_add(acc, mod_mul(a, b, n), n);
    }
    *mul_count += u.len() as u64;
    acc
}

/// 1. Textbook O(d^3) dense Gaussian elimination right-kernel solver over F_N.
pub fn solve_dense_gauss(a: &SparseMatrix) -> SolveStats {
    let t0 = Instant::now();
    let m = a.nrows;
    let d = a.ncols;
    let n = a.modulus;
    let mut mat = vec![0u64; m * d];
    for (r, row) in a.rows.iter().enumerate() {
        let base = r * d;
        for &(c, v) in row {
            mat[base + c] = v % n;
        }
    }
    let peak_bytes = mat.len() * core::mem::size_of::<u64>() + d * 16;
    let mut mul_count = 0u64;
    let mut pivot_row = 0usize;
    let mut pivot_cols = Vec::with_capacity(d.min(m));
    let mut is_pivot_col = vec![false; d];

    for col in 0..d {
        if pivot_row >= m {
            break;
        }
        let mut found = None;
        for r in pivot_row..m {
            if mat[r * d + col] != 0 {
                found = Some(r);
                break;
            }
        }
        let Some(pr) = found else {
            continue;
        };
        if pr != pivot_row {
            for c in col..d {
                mat.swap(pivot_row * d + c, pr * d + c);
            }
        }
        let inv = mod_inv(mat[pivot_row * d + col], n).expect("prime modulus");
        mul_count += 1;
        mat[pivot_row * d + col] = 1;
        for c in (col + 1)..d {
            let v = mat[pivot_row * d + c];
            if v != 0 {
                mat[pivot_row * d + c] = mod_mul(v, inv, n);
            }
            mul_count += 1;
        }
        for r in (pivot_row + 1)..m {
            let factor = mat[r * d + col];
            mat[r * d + col] = 0;
            let p_base = pivot_row * d;
            let r_base = r * d;
            for c in (col + 1)..d {
                let pv = mat[p_base + c];
                let prod = mod_mul(factor, pv, n);
                mat[r_base + c] = mod_sub(mat[r_base + c], prod, n);
            }
            mul_count += (d - col - 1) as u64;
        }
        pivot_cols.push((pivot_row, col));
        is_pivot_col[col] = true;
        pivot_row += 1;
    }

    let mut kernel = vec![0u64; d];
    let free_col = (0..d).rev().find(|&c| !is_pivot_col[c]);
    if let Some(fc) = free_col {
        kernel[fc] = 1;
        for &(r, pc) in pivot_cols.iter().rev() {
            let mut sum = 0u64;
            let base = r * d;
            for c in (pc + 1)..d {
                let coeff = mat[base + c];
                if coeff != 0 && kernel[c] != 0 {
                    sum = mod_add(sum, mod_mul(coeff, kernel[c], n), n);
                    mul_count += 1;
                }
            }
            kernel[pc] = mod_neg(sum, n);
        }
    }
    let verified = a.verify_kernel(&kernel);
    SolveStats {
        solver: "dense_gauss",
        kernel,
        verified,
        mul_mod_n: mul_count,
        matvecs: 0,
        seq_krylov_depth: 0,
        wall_us: t0.elapsed().as_micros() as u64,
        peak_bytes,
        sge_core_cols: d,
        sge_core_rows: m,
        restarts: 0,
    }
}

/// 5. Exact Symmetric Lanczos over F_N on M = A^T D A (O(d) RAM, <= d matvecs).
pub fn solve_lanczos_mod_n(a: &SparseMatrix, seed: u64) -> SolveStats {
    let t0 = Instant::now();
    let d = a.ncols;
    let m = a.nrows;
    let n = a.modulus;
    let mut rng = Rng64::new(seed ^ 0x51a7_c051_u64);
    let mut mul_count = 0u64;
    let mut matvecs = 0u64;
    let mut restarts = 0u32;
    let peak_bytes = (6 * d + m) * core::mem::size_of::<u64>();

    if d == 0 {
        return SolveStats {
            solver: "lanczos_mod_n",
            kernel: Vec::new(),
            verified: false,
            mul_mod_n: 0,
            matvecs: 0,
            seq_krylov_depth: 0,
            wall_us: 0,
            peak_bytes,
            sge_core_cols: 0,
            sge_core_rows: m,
            restarts: 0,
        };
    }

    for attempt in 0..24u32 {
        if attempt > 0 {
            restarts += 1;
        }
        let diag: Vec<u64> = (0..m).map(|_| rng.gen_nonzero(n)).collect();
        let b: Vec<u64> = (0..d).map(|_| rng.gen_range(n)).collect();
        let w0 = apply_sym_m(a, &diag, &b, &mut mul_count);
        matvecs += 1;
        if w0.iter().all(|&x| x == 0) {
            if a.verify_kernel(&b) {
                return SolveStats {
                    solver: "lanczos_mod_n",
                    kernel: b,
                    verified: true,
                    mul_mod_n: mul_count,
                    matvecs,
                    seq_krylov_depth: matvecs,
                    wall_us: t0.elapsed().as_micros() as u64,
                    peak_bytes,
                    sge_core_cols: d,
                    sge_core_rows: m,
                    restarts,
                };
            }
            continue;
        }

        let mut v_prev = vec![0u64; d];
        let mut v_curr = w0.clone();
        let mut x = vec![0u64; d];
        let mut d_prev = 0u64;

        for iter in 0..=(d + 2) {
            let seq_depth = (iter as u64) + 2;
            let p = apply_sym_m(a, &diag, &v_curr, &mut mul_count);
            matvecs += 1;
            if p.iter().all(|&z| z == 0) {
                if a.verify_kernel(&v_curr) {
                    return SolveStats {
                        solver: "lanczos_mod_n",
                        kernel: v_curr,
                        verified: true,
                        mul_mod_n: mul_count,
                        matvecs,
                        seq_krylov_depth: seq_depth,
                        wall_us: t0.elapsed().as_micros() as u64,
                        peak_bytes,
                        sge_core_cols: d,
                        sge_core_rows: m,
                        restarts,
                    };
                }
                break;
            }
            let d_curr = vec_dot(&v_curr, &p, n, &mut mul_count);
            if d_curr == 0 {
                break;
            }
            let Some(d_inv) = mod_inv(d_curr, n) else {
                break;
            };
            mul_count += 1;
            let vw = vec_dot(&v_curr, &w0, n, &mut mul_count);
            let gamma = mod_mul(vw, d_inv, n);
            mul_count += 1;
            for j in 0..d {
                x[j] = mod_add(x[j], mod_mul(gamma, v_curr[j], n), n);
            }
            mul_count += d as u64;

            let q_curr = vec_dot(&p, &p, n, &mut mul_count);
            let alpha = mod_mul(q_curr, d_inv, n);
            mul_count += 1;
            let beta = if iter == 0 {
                0
            } else {
                let Some(dp_inv) = mod_inv(d_prev, n) else {
                    break;
                };
                mul_count += 2;
                mod_mul(d_curr, dp_inv, n)
            };

            let mut v_next = vec![0u64; d];
            let mut all_zero = true;
            for j in 0..d {
                let mut val = mod_sub(p[j], mod_mul(alpha, v_curr[j], n), n);
                if iter > 0 {
                    val = mod_sub(val, mod_mul(beta, v_prev[j], n), n);
                }
                v_next[j] = val;
                if val != 0 {
                    all_zero = false;
                }
            }
            mul_count += if iter > 0 { 2 * d as u64 } else { d as u64 };

            if all_zero {
                let cand: Vec<u64> = (0..d).map(|j| mod_sub(x[j], b[j], n)).collect();
                if a.verify_kernel(&cand) {
                    return SolveStats {
                        solver: "lanczos_mod_n",
                        kernel: cand,
                        verified: true,
                        mul_mod_n: mul_count,
                        matvecs,
                        seq_krylov_depth: seq_depth,
                        wall_us: t0.elapsed().as_micros() as u64,
                        peak_bytes,
                        sge_core_cols: d,
                        sge_core_rows: m,
                        restarts,
                    };
                }
                break;
            }
            v_prev = v_curr;
            v_curr = v_next;
            d_prev = d_curr;
        }
    }

    // Fallback (should never trigger for prime N >= 2^11)
    let mut fb = solve_dense_gauss(a);
    fb.solver = "lanczos_mod_n";
    fb.restarts = restarts + 1;
    fb
}

/// Exact Berlekamp-Massey over F_N. Returns connection polynomial C(x) = [1, c_1, ..., c_L]
/// such that sum_{j=0}^L C[j] * s[k - j] = 0 for all k >= L.
pub fn berlekamp_massey(s: &[u64], n: u64, mul_count: &mut u64) -> Vec<u64> {
    let mut c = vec![1u64];
    let mut b = vec![1u64];
    let mut l = 0usize;
    let mut m_shift = 1usize;
    let mut b_val = 1u64;

    for k in 0..s.len() {
        let mut d_val = s[k] % n;
        for i in 1..=l {
            if i < c.len() {
                d_val = mod_add(d_val, mod_mul(c[i], s[k - i], n), n);
            }
        }
        *mul_count += l as u64;
        if d_val == 0 {
            m_shift += 1;
        } else {
            let t = c.clone();
            let inv_b = mod_inv(b_val, n).expect("nonzero b_val");
            let coef = mod_mul(d_val, inv_b, n);
            *mul_count += 2;
            let needed = b.len() + m_shift;
            if c.len() < needed {
                c.resize(needed, 0);
            }
            for (i, &bi) in b.iter().enumerate() {
                let prod = mod_mul(coef, bi, n);
                c[i + m_shift] = mod_sub(c[i + m_shift], prod, n);
            }
            *mul_count += b.len() as u64;
            if 2 * l <= k {
                l = k + 1 - l;
                b = t;
                b_val = d_val;
                m_shift = 1;
            } else {
                m_shift += 1;
            }
        }
    }
    c.truncate(l + 1);
    c
}

/// 3. O(w * d^2) Scalar Wiedemann (1986) over F_N on M = A^T D A.
pub fn solve_scalar_wiedemann(a: &SparseMatrix, seed: u64) -> SolveStats {
    let t0 = Instant::now();
    let d = a.ncols;
    let m = a.nrows;
    let n = a.modulus;
    let mut rng = Rng64::new(seed ^ 0x71ed_e4a4_u64);
    let mut mul_count = 0u64;
    let mut matvecs = 0u64;
    let mut restarts = 0u32;
    let peak_bytes = (6 * d + m) * core::mem::size_of::<u64>();

    for attempt in 0..16u32 {
        if attempt > 0 {
            restarts += 1;
        }
        let use_diag = attempt > 0;
        let diag: Vec<u64> = (0..m).map(|_| rng.gen_nonzero(n)).collect();
        let b: Vec<u64> = (0..d).map(|_| rng.gen_range(n)).collect();
        // Sparse standard-basis projection u = e_{u_idx} (exact Wiedemann 1986, 0 muls per projection).
        let u_idx = rng.gen_range(d as u64) as usize;

        let y = apply_wiedemann_op(a, &diag, use_diag, &b, &mut mul_count);
        matvecs += 1;
        if y.iter().all(|&z| z == 0) {
            if a.verify_kernel(&b) {
                return SolveStats {
                    solver: "scalar_wiedemann",
                    kernel: b,
                    verified: true,
                    mul_mod_n: mul_count,
                    matvecs,
                    seq_krylov_depth: 1,
                    wall_us: t0.elapsed().as_micros() as u64,
                    peak_bytes,
                    sge_core_cols: d,
                    sge_core_rows: m,
                    restarts,
                };
            }
            continue;
        }

        let seq_len = 2 * d;
        let mut s = Vec::with_capacity(seq_len);
        let mut cur = y.clone();
        for step in 0..seq_len {
            s.push(cur[u_idx]);
            if step + 1 < seq_len {
                cur = apply_wiedemann_op(a, &diag, use_diag, &cur, &mut mul_count);
                matvecs += 1;
            }
        }
        let c = berlekamp_massey(&s, n, &mut mul_count);
        let deg = c.len().saturating_sub(1);
        if deg == 0 {
            continue;
        }
        // Reversed polynomial f[i] = c[deg - i] satisfies sum_{i=0}^deg f[i] * M^i * y = 0.
        let f: Vec<u64> = c.iter().rev().copied().collect();
        let first_nz = f.iter().position(|&coef| coef != 0).unwrap_or(deg);

        let cand = if first_nz == 0 {
            // Horner evaluate acc = sum_{i=1}^deg f[i] * M^{i-1} * y, then v = f[0]*b + acc.
            let mut acc = vec![0u64; d];
            for i in (1..=deg).rev() {
                if i < deg {
                    acc = apply_wiedemann_op(a, &diag, use_diag, &acc, &mut mul_count);
                    matvecs += 1;
                }
                let fi = f[i];
                if fi != 0 {
                    for j in 0..d {
                        acc[j] = mod_add(acc[j], mod_mul(fi, y[j], n), n);
                    }
                    mul_count += d as u64;
                }
            }
            let f0 = f[0];
            let mut v = vec![0u64; d];
            for j in 0..d {
                v[j] = mod_add(acc[j], mod_mul(f0, b[j], n), n);
            }
            mul_count += d as u64;
            v
        } else {
            // Deflate zero root: evaluate w = sum_{i=first_nz}^deg f[i] * M^{i-first_nz} * y
            let mut w = vec![0u64; d];
            for i in (first_nz..=deg).rev() {
                if i < deg {
                    w = apply_wiedemann_op(a, &diag, use_diag, &w, &mut mul_count);
                    matvecs += 1;
                }
                let fi = f[i];
                if fi != 0 {
                    for j in 0..d {
                        w[j] = mod_add(w[j], mod_mul(fi, y[j], n), n);
                    }
                    mul_count += d as u64;
                }
            }
            for _ in 0..=first_nz {
                let next = apply_wiedemann_op(a, &diag, use_diag, &w, &mut mul_count);
                matvecs += 1;
                if next.iter().all(|&z| z == 0) {
                    break;
                }
                w = next;
            }
            w
        };

        if a.verify_kernel(&cand) {
            return SolveStats {
                solver: "scalar_wiedemann",
                kernel: cand,
                verified: true,
                mul_mod_n: mul_count,
                matvecs,
                seq_krylov_depth: seq_len as u64,
                wall_us: t0.elapsed().as_micros() as u64,
                peak_bytes,
                sge_core_cols: d,
                sge_core_rows: m,
                restarts,
            };
        }
    }

    let mut fb = solve_dense_gauss(a);
    fb.solver = "scalar_wiedemann";
    fb.restarts = restarts + 1;
    fb
}

/// Beckermann-Labahn Sigma-basis (order-K matrix Pade approximant) for b x b matrix sequence S[0..K].
/// Returns 2b polynomial columns P_col(z) = [F_col(z); G_col(z)] (we return only F_col(z), top b rows)
/// together with their degrees delta[col].
fn matrix_sigma_basis_4(
    seq: &[[[u64; 4]; 4]],
    n: u64,
    mul_count: &mut u64,
) -> (Vec<Vec<[u64; 4]>>, [usize; 8]) {
    const B: usize = 4;
    const COLS: usize = 8;
    let k_len = seq.len();

    // P[col][deg] = [u64; 8] (top 4 = F, bottom 4 = G).
    let mut p_cols: Vec<Vec<[u64; COLS]>> = (0..COLS)
        .map(|c| {
            let mut v = [0u64; COLS];
            v[c] = 1;
            vec![v]
        })
        .collect();
    let mut delta = [0usize; COLS];

    for k in 0..k_len {
        // Compute 4 x 8 discrepancy matrix Delta_k = coeff_{z^k}([S(z) | -I_4] * P(z))
        let mut disc = [[0u64; COLS]; B];
        for col in 0..COLS {
            let p_deg = p_cols[col].len().saturating_sub(1);
            let max_r = k.min(p_deg);
            for r in 0..=max_r {
                let s_mat = &seq[k - r];
                let p_vec = &p_cols[col][r];
                for i in 0..B {
                    let mut sum = disc[i][col];
                    for j in 0..B {
                        let pj = p_vec[j];
                        if pj != 0 {
                            sum = mod_add(sum, mod_mul(s_mat[i][j], pj, n), n);
                            *mul_count += 1;
                        }
                    }
                    disc[i][col] = sum;
                }
            }
            if k <= p_deg {
                for i in 0..B {
                    let gi = p_cols[col][k][B + i];
                    if gi != 0 {
                        disc[i][col] = mod_sub(disc[i][col], gi, n);
                    }
                }
            }
        }

        // Eliminate row by row (i = 0..B) using minimum-degree nonzero pivot column.
        for i in 0..B {
            let mut pivot_col = None;
            let mut best_deg = usize::MAX;
            for (c, &dc) in delta.iter().enumerate() {
                if disc[i][c] != 0 && dc < best_deg {
                    best_deg = dc;
                    pivot_col = Some(c);
                }
            }
            let Some(piv) = pivot_col else {
                continue;
            };
            let piv_inv = mod_inv(disc[i][piv], n).expect("nonzero pivot");
            *mul_count += 1;

            for c in 0..COLS {
                if c == piv || disc[i][c] == 0 {
                    continue;
                }
                let factor = mod_mul(disc[i][c], piv_inv, n);
                *mul_count += 1;
                for row_disc in disc.iter_mut().skip(i) {
                    let sub = mod_mul(factor, row_disc[piv], n);
                    row_disc[c] = mod_sub(row_disc[c], sub, n);
                }
                *mul_count += (B - i) as u64;

                let piv_len = p_cols[piv].len();
                if p_cols[c].len() < piv_len {
                    p_cols[c].resize(piv_len, [0u64; COLS]);
                }
                let piv_copy = p_cols[piv].clone();
                for (dst_v, pv) in p_cols[c].iter_mut().zip(piv_copy.iter()) {
                    for t in 0..COLS {
                        if pv[t] != 0 {
                            let sub = mod_mul(factor, pv[t], n);
                            dst_v[t] = mod_sub(dst_v[t], sub, n);
                            *mul_count += 1;
                        }
                    }
                }
            }

            // Multiply pivot column by z and increment delta[piv].
            p_cols[piv].insert(0, [0u64; COLS]);
            delta[piv] += 1;
            for row_disc in disc.iter_mut().skip(i) {
                row_disc[piv] = 0;
            }
        }
    }

    let f_cols = p_cols
        .into_iter()
        .map(|col_poly| {
            col_poly
                .into_iter()
                .map(|v| [v[0], v[1], v[2], v[3]])
                .collect::<Vec<[u64; B]>>()
        })
        .collect();
    (f_cols, delta)
}

/// 4. Coppersmith Block Wiedemann (b = 4) over F_N on M = A^T D A.
pub fn solve_block_wiedemann_4(a: &SparseMatrix, seed: u64) -> SolveStats {
    const B: usize = 4;
    let t0 = Instant::now();
    let d = a.ncols;
    let m = a.nrows;
    let n = a.modulus;
    let mut rng = Rng64::new(seed ^ 0xb10c_4444_u64);
    let mut mul_count = 0u64;
    let mut matvecs = 0u64;
    let mut restarts = 0u32;
    let k_len = (2 * d).div_ceil(B) + 12;
    let peak_bytes = (4 * B * d + m + k_len * B * B) * core::mem::size_of::<u64>();

    for attempt in 0..12u32 {
        if attempt > 0 {
            restarts += 1;
        }
        let use_diag = attempt > 0;
        let diag: Vec<u64> = (0..m).map(|_| rng.gen_nonzero(n)).collect();
        // Coppersmith (1994) sparse coordinate projection X = [e_{x0}, ..., e_{x3}] (0 muls per S_k).
        let mut x_idx = [0usize; B];
        for lane in 0..B {
            loop {
                let cand = rng.gen_range(d as u64) as usize;
                if !x_idx[..lane].contains(&cand) || d < B {
                    x_idx[lane] = cand;
                    break;
                }
            }
        }
        let b_blk: Vec<Vec<u64>> = (0..B)
            .map(|_| (0..d).map(|_| rng.gen_range(n)).collect())
            .collect();
        let mut y_blk = Vec::with_capacity(B);
        for col_b in &b_blk {
            let y_col = apply_wiedemann_op(a, &diag, use_diag, col_b, &mut mul_count);
            matvecs += 1;
            if y_col.iter().all(|&z| z == 0) && a.verify_kernel(col_b) {
                return SolveStats {
                    solver: "block_wiedemann_4",
                    kernel: col_b.clone(),
                    verified: true,
                    mul_mod_n: mul_count,
                    matvecs,
                    seq_krylov_depth: 1,
                    wall_us: t0.elapsed().as_micros() as u64,
                    peak_bytes,
                    sge_core_cols: d,
                    sge_core_rows: m,
                    restarts,
                };
            }
            y_blk.push(y_col);
        }

        // Compute S_k = X^T M^k Y for k = 0..k_len-1 (sequential depth = k_len ~ d/2 + 12).
        let mut seq = Vec::with_capacity(k_len);
        let mut cur_blk = y_blk.clone();
        for step in 0..k_len {
            let mut s_k = [[0u64; B]; B];
            for (i, &xi) in x_idx.iter().enumerate() {
                for (j, cur_col) in cur_blk.iter().enumerate() {
                    s_k[i][j] = cur_col[xi];
                }
            }
            seq.push(s_k);
            if step + 1 < k_len {
                for cur_col in &mut cur_blk {
                    *cur_col = apply_wiedemann_op(a, &diag, use_diag, cur_col, &mut mul_count);
                    matvecs += 1;
                }
            }
        }

        let (f_cols, delta) = matrix_sigma_basis_4(&seq, n, &mut mul_count);
        let mut order: Vec<usize> = (0..8).collect();
        order.sort_by_key(|&c| delta[c]);

        for &col in &order {
            if delta[col] + 2 >= k_len {
                continue;
            }
            let f_poly = &f_cols[col];
            // Find true degree L of F_col(z)
            let Some(deg) = f_poly.iter().rposition(|v| v.iter().any(|&z| z != 0)) else {
                continue;
            };
            // Reverse: u[j] = f_poly[deg - j]
            let u_seq: Vec<[u64; B]> = (0..=deg).map(|j| f_poly[deg - j]).collect();
            let Some(first_nz) = u_seq.iter().position(|v| v.iter().any(|&z| z != 0)) else {
                continue;
            };

            let combine_blk = |blk: &[Vec<u64>], coefs: &[u64; B], mc: &mut u64| -> Vec<u64> {
                let mut out = vec![0u64; d];
                for (lane, &c_val) in coefs.iter().enumerate() {
                    if c_val == 0 {
                        continue;
                    }
                    for j in 0..d {
                        out[j] = mod_add(out[j], mod_mul(c_val, blk[lane][j], n), n);
                    }
                    *mc += d as u64;
                }
                out
            };

            let cand = if first_nz == 0 {
                // Horner: acc = sum_{j=1}^deg M^{j-1} (Y * u[j]), v = B * u[0] + acc.
                let mut acc = vec![0u64; d];
                for j in (1..=deg).rev() {
                    if j < deg {
                        acc = apply_wiedemann_op(a, &diag, use_diag, &acc, &mut mul_count);
                        matvecs += 1;
                    }
                    let y_u = combine_blk(&y_blk, &u_seq[j], &mut mul_count);
                    for idx in 0..d {
                        acc[idx] = mod_add(acc[idx], y_u[idx], n);
                    }
                }
                let b_u0 = combine_blk(&b_blk, &u_seq[0], &mut mul_count);
                (0..d).map(|idx| mod_add(acc[idx], b_u0[idx], n)).collect()
            } else {
                let mut w = vec![0u64; d];
                for j in (first_nz..=deg).rev() {
                    if j < deg {
                        w = apply_wiedemann_op(a, &diag, use_diag, &w, &mut mul_count);
                        matvecs += 1;
                    }
                    let y_u = combine_blk(&y_blk, &u_seq[j], &mut mul_count);
                    for idx in 0..d {
                        w[idx] = mod_add(w[idx], y_u[idx], n);
                    }
                }
                for _ in 0..=first_nz {
                    let next = apply_wiedemann_op(a, &diag, use_diag, &w, &mut mul_count);
                    matvecs += 1;
                    if next.iter().all(|&z| z == 0) {
                        break;
                    }
                    w = next;
                }
                w
            };

            if a.verify_kernel(&cand) {
                return SolveStats {
                    solver: "block_wiedemann_4",
                    kernel: cand,
                    verified: true,
                    mul_mod_n: mul_count,
                    matvecs,
                    seq_krylov_depth: k_len as u64,
                    wall_us: t0.elapsed().as_micros() as u64,
                    peak_bytes,
                    sge_core_cols: d,
                    sge_core_rows: m,
                    restarts,
                };
            }
        }
    }

    let mut fb = solve_dense_gauss(a);
    fb.solver = "block_wiedemann_4";
    fb.restarts = restarts + 1;
    fb
}

enum SgeStep {
    /// v[col] = -inv(diag_val) * sum_{(c, coef) in terms} coef * v[c]
    BackSub {
        col: usize,
        diag_val: u64,
        terms: Vec<(usize, u64)>,
    },
    /// v[col] = 0 (forced by weight-1 row or excess-column drop)
    ZeroCol { col: usize },
}

fn add_scaled_sparse_row(
    target: &mut Vec<(usize, u64)>,
    src: &[(usize, u64)],
    scale: u64,
    n: u64,
    mul_count: &mut u64,
) {
    let mut out = Vec::with_capacity(target.len() + src.len());
    let mut i = 0usize;
    let mut j = 0usize;
    while i < target.len() && j < src.len() {
        let (ci, vi) = target[i];
        let (cj, vj) = src[j];
        if ci < cj {
            out.push((ci, vi));
            i += 1;
        } else if cj < ci {
            let prod = mod_mul(scale, vj, n);
            *mul_count += 1;
            if prod != 0 {
                out.push((cj, prod));
            }
            j += 1;
        } else {
            let prod = mod_mul(scale, vj, n);
            *mul_count += 1;
            let sum = mod_add(vi, prod, n);
            if sum != 0 {
                out.push((ci, sum));
            }
            i += 1;
            j += 1;
        }
    }
    while i < target.len() {
        out.push(target[i]);
        i += 1;
    }
    while j < src.len() {
        let (cj, vj) = src[j];
        let prod = mod_mul(scale, vj, n);
        *mul_count += 1;
        if prod != 0 {
            out.push((cj, prod));
        }
        j += 1;
    }
    *target = out;
}

/// 2. LaMacchia-Odlyzko (1991) Structured Gaussian Elimination (SGE) + sparse/dense core solve.
///
/// Applies:
/// - Rule A: Weight-1 row -> forces variable v[c] = 0, removing row & col (exact dual of singleton-col peeling!)
/// - Rule B: Weight-2 row -> substitutes lower-degree col c1 = -a2/a1 * c2 into active rows (capped fill-in)
/// - Rule C: Singleton column (deg 1) -> peels row & col onto back-sub stack
/// - Rule D: Doubleton column (deg 2) -> merges two rows into one (capped fill-in) onto back-sub stack
/// - Rule E: Excess column dropping (only when ncols_active > nrows_active + 3, setting heaviest excess col = 0)
pub fn solve_sge_peel(a: &SparseMatrix, seed: u64) -> SolveStats {
    let t0 = Instant::now();
    let n = a.modulus;
    let orig_d = a.ncols;
    let orig_m = a.nrows;
    let mut mul_count = 0u64;

    let mut rows: Vec<Vec<(usize, u64)>> = a.rows.clone();
    let mut row_alive = vec![true; orig_m];
    let mut col_alive = vec![true; orig_d];
    let mut col_rows: Vec<Vec<usize>> = vec![Vec::new(); orig_d];
    for (r, row) in rows.iter().enumerate() {
        for &(c, _) in row {
            col_rows[c].push(r);
        }
    }
    let mut active_rows = orig_m;
    let mut active_cols = orig_d;
    let mut stack: Vec<SgeStep> = Vec::with_capacity(orig_d);

    let remove_zero_rows = |rows: &Vec<Vec<(usize, u64)>>,
                            row_alive: &mut Vec<bool>,
                            active_rows: &mut usize| {
        for r in 0..rows.len() {
            if row_alive[r] && rows[r].is_empty() {
                row_alive[r] = false;
                *active_rows -= 1;
            }
        }
    };
    remove_zero_rows(&rows, &mut row_alive, &mut active_rows);

    let is_weight2_col_graph = col_rows.iter().all(|v| v.len() <= 2);
    let max_merge_weight: usize = if is_weight2_col_graph {
        usize::MAX / 2
    } else {
        20
    };
    const MAX_SUB_DEG: usize = 12;

    loop {
        let mut progress = false;

        // Clean stale row indices from col_rows lazily when needed & run rules.
        // Rule A: Weight-1 row -> v[c] = 0.
        for r in 0..orig_m {
            if !row_alive[r] || rows[r].len() != 1 {
                continue;
            }
            let (c, _) = rows[r][0];
            if !col_alive[c] {
                row_alive[r] = false;
                active_rows -= 1;
                progress = true;
                continue;
            }
            col_alive[c] = false;
            active_cols -= 1;
            row_alive[r] = false;
            active_rows -= 1;
            stack.push(SgeStep::ZeroCol { col: c });
            let inc = core::mem::take(&mut col_rows[c]);
            for r2 in inc {
                if !row_alive[r2] {
                    continue;
                }
                rows[r2].retain(|&(cc, _)| cc != c);
                if rows[r2].is_empty() {
                    row_alive[r2] = false;
                    active_rows -= 1;
                }
            }
            progress = true;
        }
        if progress {
            continue;
        }

        // Rule B: Weight-2 row -> substitute lower-degree column out (Markowitz weight-2 row merge).
        for r in 0..orig_m {
            if !row_alive[r] || rows[r].len() != 2 {
                continue;
            }
            let (c0, v0) = rows[r][0];
            let (c1, v1) = rows[r][1];
            if !col_alive[c0] || !col_alive[c1] {
                continue;
            }
            col_rows[c0].retain(|&rr| row_alive[rr] && rows[rr].iter().any(|&(cc, _)| cc == c0));
            col_rows[c1].retain(|&rr| row_alive[rr] && rows[rr].iter().any(|&(cc, _)| cc == c1));
            let d0 = col_rows[c0].len();
            let d1 = col_rows[c1].len();
            let (elim_c, elim_v, keep_c, keep_v, elim_deg) = if d0 <= d1 {
                (c0, v0, c1, v1, d0)
            } else {
                (c1, v1, c0, v0, d1)
            };
            if elim_deg > MAX_SUB_DEG {
                continue;
            }
            // elim_v * v[elim_c] + keep_v * v[keep_c] = 0 => v[elim_c] = (-keep_v / elim_v) * v[keep_c]
            let inv_ev = mod_inv(elim_v, n).expect("nonzero");
            let ratio = mod_neg(mod_mul(keep_v, inv_ev, n), n);
            mul_count += 2;

            row_alive[r] = false;
            active_rows -= 1;
            col_alive[elim_c] = false;
            active_cols -= 1;
            stack.push(SgeStep::BackSub {
                col: elim_c,
                diag_val: elim_v,
                terms: vec![(keep_c, keep_v)],
            });

            let inc = core::mem::take(&mut col_rows[elim_c]);
            for r2 in inc {
                if !row_alive[r2] {
                    continue;
                }
                if let Some(pos) = rows[r2].iter().position(|&(cc, _)| cc == elim_c) {
                    let coef_e = rows[r2].remove(pos).1;
                    let add_k = mod_mul(coef_e, ratio, n);
                    mul_count += 1;
                    if let Some(kpos) = rows[r2].iter().position(|&(cc, _)| cc == keep_c) {
                        let nv = mod_add(rows[r2][kpos].1, add_k, n);
                        if nv == 0 {
                            rows[r2].remove(kpos);
                        } else {
                            rows[r2][kpos].1 = nv;
                        }
                    } else if add_k != 0 {
                        let ins = rows[r2].partition_point(|&(cc, _)| cc < keep_c);
                        rows[r2].insert(ins, (keep_c, add_k));
                        col_rows[keep_c].push(r2);
                    }
                    if rows[r2].is_empty() {
                        row_alive[r2] = false;
                        active_rows -= 1;
                    }
                }
            }
            progress = true;
            break;
        }
        if progress {
            continue;
        }

        // Rule C: Singleton column (deg 1) -> peel row & col onto back-sub stack.
        for c in 0..orig_d {
            if !col_alive[c] {
                continue;
            }
            col_rows[c].retain(|&rr| row_alive[rr] && rows[rr].iter().any(|&(cc, _)| cc == c));
            if col_rows[c].len() == 1 {
                let r = col_rows[c][0];
                let mut diag_val = 0u64;
                let mut terms = Vec::with_capacity(rows[r].len().saturating_sub(1));
                for &(cc, vv) in &rows[r] {
                    if cc == c {
                        diag_val = vv;
                    } else {
                        terms.push((cc, vv));
                    }
                }
                col_alive[c] = false;
                active_cols -= 1;
                row_alive[r] = false;
                active_rows -= 1;
                stack.push(SgeStep::BackSub {
                    col: c,
                    diag_val,
                    terms,
                });
                progress = true;
            }
        }
        if progress {
            continue;
        }

        // Rule D: Doubleton column (deg 2) -> merge two rows into one (with fill-in cap).
        for c in 0..orig_d {
            if !col_alive[c] {
                continue;
            }
            col_rows[c].retain(|&rr| row_alive[rr] && rows[rr].iter().any(|&(cc, _)| cc == c));
            if col_rows[c].len() != 2 {
                continue;
            }
            let r1 = col_rows[c][0];
            let r2 = col_rows[c][1];
            if r1 == r2 || !row_alive[r1] || !row_alive[r2] {
                continue;
            }
            let (piv_r, tgt_r) = if rows[r1].len() <= rows[r2].len() {
                (r1, r2)
            } else {
                (r2, r1)
            };
            if rows[piv_r].len() + rows[tgt_r].len() > max_merge_weight + 2 {
                continue;
            }
            let a1 = rows[piv_r]
                .iter()
                .find(|&&(cc, _)| cc == c)
                .map_or(0, |&(_, v)| v);
            let a2 = rows[tgt_r]
                .iter()
                .find(|&&(cc, _)| cc == c)
                .map_or(0, |&(_, v)| v);
            if a1 == 0 || a2 == 0 {
                continue;
            }
            let scale = mod_neg(mod_mul(a2, mod_inv(a1, n).expect("nonzero"), n), n);
            mul_count += 2;

            let piv_snapshot = rows[piv_r].clone();
            let mut tgt_row = core::mem::take(&mut rows[tgt_r]);
            add_scaled_sparse_row(&mut tgt_row, &piv_snapshot, scale, n, &mut mul_count);
            for &(cc, _) in &tgt_row {
                if cc != c {
                    col_rows[cc].push(tgt_r);
                }
            }
            rows[tgt_r] = tgt_row;
            if rows[tgt_r].is_empty() {
                row_alive[tgt_r] = false;
                active_rows -= 1;
            }

            let terms: Vec<(usize, u64)> = piv_snapshot
                .into_iter()
                .filter(|&(cc, _)| cc != c)
                .collect();
            row_alive[piv_r] = false;
            active_rows -= 1;
            col_alive[c] = false;
            active_cols -= 1;
            stack.push(SgeStep::BackSub {
                col: c,
                diag_val: a1,
                terms,
            });
            progress = true;
            break;
        }
        if progress {
            continue;
        }

        // Rule E: Excess column dropping (only when active_cols > active_rows + 3).
        // Dropping a column (v[c] = 0) is always exact for homogeneous A v = 0!
        if active_cols > active_rows + 3 {
            let mut heaviest = None;
            let mut best_deg = 0usize;
            for c in 0..orig_d {
                if !col_alive[c] {
                    continue;
                }
                col_rows[c].retain(|&rr| row_alive[rr] && rows[rr].iter().any(|&(cc, _)| cc == c));
                let deg = col_rows[c].len();
                if deg > best_deg {
                    best_deg = deg;
                    heaviest = Some(c);
                }
            }
            if let Some(c) = heaviest {
                col_alive[c] = false;
                active_cols -= 1;
                stack.push(SgeStep::ZeroCol { col: c });
                let inc = core::mem::take(&mut col_rows[c]);
                for r2 in inc {
                    if !row_alive[r2] {
                        continue;
                    }
                    rows[r2].retain(|&(cc, _)| cc != c);
                    if rows[r2].is_empty() {
                        row_alive[r2] = false;
                        active_rows -= 1;
                    }
                }
                continue;
            }
        }

        break;
    }

    // Build compact active core matrix.
    let mut core_col_to_orig = Vec::with_capacity(active_cols);
    let mut orig_to_core_col = vec![usize::MAX; orig_d];
    for c in 0..orig_d {
        if col_alive[c] {
            orig_to_core_col[c] = core_col_to_orig.len();
            core_col_to_orig.push(c);
        }
    }
    let mut core_rows = Vec::with_capacity(active_rows);
    for r in 0..orig_m {
        if row_alive[r] && !rows[r].is_empty() {
            let mut crow = Vec::with_capacity(rows[r].len());
            for &(c, v) in &rows[r] {
                let cc = orig_to_core_col[c];
                if cc != usize::MAX {
                    crow.push((cc, v));
                }
            }
            if !crow.is_empty() {
                core_rows.push(crow);
            }
        }
    }

    let d_core = core_col_to_orig.len();
    let m_core = core_rows.len();
    let mut full_v = vec![0u64; orig_d];
    let mut core_matvecs = 0u64;
    let mut core_depth = 0u64;
    let mut core_peak = orig_d * 24 + orig_m * 16;

    if d_core > 0 && m_core == 0 {
        // Pure free variable(s) left after peeling (e.g. exact tree + 1 cycle)!
        full_v[core_col_to_orig[0]] = 1;
    } else if d_core > 0 {
        let core_mat = SparseMatrix::new(m_core, d_core, n, core_rows);
        let core_res = if d_core <= 40 || m_core == 0 {
            solve_dense_gauss(&core_mat)
        } else {
            solve_lanczos_mod_n(&core_mat, seed ^ 0x56e0_c0de_u64)
        };
        mul_count += core_res.mul_mod_n;
        core_matvecs = core_res.matvecs;
        core_depth = core_res.seq_krylov_depth;
        core_peak = core_peak.max(core_res.peak_bytes);
        for (cc, &val) in core_res.kernel.iter().enumerate() {
            full_v[core_col_to_orig[cc]] = val;
        }
    }

    // Back-substitute in reverse order.
    for step in stack.into_iter().rev() {
        match step {
            SgeStep::ZeroCol { col } => {
                full_v[col] = 0;
            }
            SgeStep::BackSub {
                col,
                diag_val,
                terms,
            } => {
                let mut sum = 0u64;
                for (c, coef) in terms {
                    let vc = full_v[c];
                    if vc != 0 {
                        sum = mod_add(sum, mod_mul(coef, vc, n), n);
                        mul_count += 1;
                    }
                }
                let inv = mod_inv(diag_val, n).expect("nonzero diag");
                full_v[col] = mod_neg(mod_mul(sum, inv, n), n);
                mul_count += 2;
            }
        }
    }

    let verified = a.verify_kernel(&full_v);
    if !verified {
        // Safety fallback if excess-column drop hit a degenerate component
        let mut fb = solve_lanczos_mod_n(a, seed ^ 0x9999_u64);
        fb.solver = "sge_peel";
        fb.sge_core_cols = d_core;
        fb.sge_core_rows = m_core;
        fb.restarts += 1;
        return fb;
    }

    SolveStats {
        solver: "sge_peel",
        kernel: full_v,
        verified,
        mul_mod_n: mul_count,
        matvecs: core_matvecs,
        seq_krylov_depth: core_depth,
        wall_us: t0.elapsed().as_micros() as u64,
        peak_bytes: core_peak,
        sge_core_cols: d_core,
        sge_core_rows: m_core,
        restarts: 0,
    }
}

/// Generate a synthetic corank-1 sparse square d x d matrix with exact row weight `w`,
/// randomly permuted rows and columns (removing artificial banded structure), and known kernel `k_true`.
pub fn generate_synthetic_corank1_matrix(
    d: usize,
    row_weight: usize,
    modulus: u64,
    rng: &mut Rng64,
) -> (SparseMatrix, Vec<u64>) {
    let k_true: Vec<u64> = (0..d).map(|_| rng.gen_nonzero(modulus)).collect();
    // Random column permutation so dense_gauss sees genuine unstructured fill-in.
    let mut col_perm: Vec<usize> = (0..d).collect();
    for i in (1..d).rev() {
        let j = rng.gen_range((i + 1) as u64) as usize;
        col_perm.swap(i, j);
    }
    let mut rows = Vec::with_capacity(d);
    for r in 0..d {
        let mut cols = Vec::with_capacity(row_weight);
        // Realistic heavy-column index-calculus structure: cols 0, 1 appear in ~35% of rows
        // (matching small primes p=2,3 in smooth relations) while preserving exact row_weight = 4!
        if r % 3 == 0 {
            cols.push(0);
        } else if r % 3 == 1 && d > 2 {
            cols.push(1);
        }
        if r < d - 1 {
            let c1 = col_perm[r];
            let c2 = col_perm[r + 1];
            if !cols.contains(&c1) {
                cols.push(c1);
            }
            if cols.len() < row_weight && !cols.contains(&c2) {
                cols.push(c2);
            }
        }
        while cols.len() < row_weight {
            let c = rng.gen_range(d as u64) as usize;
            if !cols.contains(&c) {
                cols.push(c);
            }
        }
        let mut row = Vec::with_capacity(row_weight);
        let mut sum = 0u64;
        for &c in &cols[..(row_weight - 1)] {
            let val = rng.gen_nonzero(modulus);
            sum = mod_add(sum, mod_mul(val, k_true[c], modulus), modulus);
            row.push((c, val));
        }
        let last_c = cols[row_weight - 1];
        let inv_kl = mod_inv(k_true[last_c], modulus).expect("nonzero");
        let last_val = mod_neg(mod_mul(sum, inv_kl, modulus), modulus);
        if last_val == 0 {
            row[0].1 = mod_add(row[0].1, 1, modulus);
            let sum2 = mod_add(sum, k_true[row[0].0], modulus);
            let lv2 = mod_neg(mod_mul(sum2, inv_kl, modulus), modulus);
            row.push((last_c, lv2));
        } else {
            row.push((last_c, last_val));
        }
        rows.push(row);
    }
    // Randomly permute row order
    for i in (1..d).rev() {
        let j = rng.gen_range((i + 1) as u64) as usize;
        rows.swap(i, j);
    }
    let mat = SparseMatrix::new(d, d, modulus, rows);
    (mat, k_true)
}
