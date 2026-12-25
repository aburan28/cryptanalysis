#![forbid(unsafe_code)]

use std::collections::HashMap;

use crate::field_ec::{fp_inv, fp_mul, fp_sub};
use crate::semaev_poly::{pack_exps, unpack_exps, MPoly};

/// Exact binomial coefficient `C(n, k)`.
pub fn binom(n: usize, k: usize) -> usize {
    if k > n {
        return 0;
    }
    let k = k.min(n - k);
    let mut num = 1usize;
    for i in 0..k {
        num = num * (n - i) / (i + 1);
    }
    num
}

/// Exact Bardet-Faugere-Salvy Koszul / semi-regular series
/// `H_{SR}(t) = (prod_{i=0}^{k-1} (1 - t^{degs[i]})) / (1 - t)^m` up to `max_d`.
pub fn koszul_hilbert_series(m: usize, degs: &[usize], max_d: usize) -> Vec<i64> {
    let mut poly = vec![0i64; max_d + 1];
    poly[0] = 1;
    for &dg in degs {
        if dg == 0 {
            return vec![0i64; max_d + 1];
        }
        for idx in (dg..=max_d).rev() {
            poly[idx] -= poly[idx - dg];
        }
    }
    for _ in 0..m {
        for idx in 1..=max_d {
            poly[idx] += poly[idx - 1];
        }
    }
    poly
}

/// Theoretical BFS semi-regular degrees `(d_sr_reg, d_sr_solv, d_mac)` for `(deg0, d, ..., d)`.
pub fn theoretical_bfs_and_macaulay(m: usize, deg0: usize, d: usize) -> (usize, usize, usize) {
    let mut degs = Vec::with_capacity(m + 1);
    degs.push(deg0);
    for _ in 0..m {
        degs.push(d);
    }
    let d_mac = deg0 + m * (d - 1) - (m - 1);
    let max_d = deg0 + m * d + 4;
    let h = koszul_hilbert_series(m, &degs, max_d);
    let d_sr_reg = h
        .iter()
        .enumerate()
        .find(|&(_, &v)| v <= 0)
        .map(|(i, _)| i)
        .unwrap_or(max_d);
    let first_neg = h
        .iter()
        .enumerate()
        .find(|&(_, &v)| v < 0)
        .map(|(i, _)| i)
        .unwrap_or(max_d);
    let d_sr_solv = first_neg.max(deg0);
    (d_sr_reg, d_sr_solv, d_mac)
}

/// Sparse row-echelon reducer over `F_p` for Macaulay matrices up to `~20,000` columns.
pub struct SparseEchelon {
    pub num_cols: usize,
    pub p: u64,
    pivots: Vec<Option<Vec<(u32, u32)>>>,
    pub rank: usize,
    pub rows_inserted: usize,
}

impl SparseEchelon {
    pub fn new(num_cols: usize, p: u64) -> Self {
        Self {
            num_cols,
            p,
            pivots: vec![None; num_cols],
            rank: 0,
            rows_inserted: 0,
        }
    }

    /// Insert a sparse row `(col_idx, val_mod_p)` sorted strictly ascending by `col_idx`.
    /// Returns `Some(pivot_col)` if independent, or `None` if it reduced to zero.
    pub fn insert_sorted_row(&mut self, mut row: Vec<(u32, u32)>) -> Option<usize> {
        self.rows_inserted += 1;
        let p = self.p;
        while let Some(&(lead_col, lead_val)) = row.first() {
            let lc = lead_col as usize;
            if let Some(piv_row) = &self.pivots[lc] {
                let factor = lead_val as u64;
                let mut merged = Vec::with_capacity(row.len() + piv_row.len());
                let (mut i, mut j) = (1usize, 1usize);
                while i < row.len() && j < piv_row.len() {
                    let (ca, va) = row[i];
                    let (cb, vb) = piv_row[j];
                    if ca < cb {
                        merged.push((ca, va));
                        i += 1;
                    } else if cb < ca {
                        let sub = fp_mul(factor, vb as u64, p);
                        let nv = fp_sub(0, sub, p) as u32;
                        if nv != 0 {
                            merged.push((cb, nv));
                        }
                        j += 1;
                    } else {
                        let sub = fp_mul(factor, vb as u64, p);
                        let nv = fp_sub(va as u64, sub, p) as u32;
                        if nv != 0 {
                            merged.push((ca, nv));
                        }
                        i += 1;
                        j += 1;
                    }
                }
                if i < row.len() {
                    merged.extend_from_slice(&row[i..]);
                }
                while j < piv_row.len() {
                    let (cb, vb) = piv_row[j];
                    let sub = fp_mul(factor, vb as u64, p);
                    let nv = fp_sub(0, sub, p) as u32;
                    if nv != 0 {
                        merged.push((cb, nv));
                    }
                    j += 1;
                }
                row = merged;
            } else {
                let inv = fp_inv(lead_val as u64, p);
                for entry in &mut row {
                    entry.1 = fp_mul(entry.1 as u64, inv, p) as u32;
                }
                self.pivots[lc] = Some(row);
                self.rank += 1;
                return Some(lc);
            }
        }
        None
    }

    pub fn has_pivot(&self, col: usize) -> bool {
        self.pivots[col].is_some()
    }
}

#[derive(Clone, Debug)]
pub struct HomMacaulayProfile {
    pub d_ff: usize,
    pub ff_hom_rows: usize,
    pub ff_hom_cols: usize,
    pub ff_hom_rank: usize,
    pub ff_hom_nullity: usize,
    pub ff_nontrivial_syz: usize,
}

fn enumerate_exact_deg_monomials(m: usize, deg: usize) -> Vec<[u8; 5]> {
    let mut out = Vec::with_capacity(binom(m - 1 + deg, m - 1));
    fn rec(m: usize, idx: usize, rem: usize, cur: &mut [u8; 5], out: &mut Vec<[u8; 5]>) {
        if idx + 1 == m {
            cur[idx] = rem as u8;
            out.push(*cur);
            cur[idx] = 0;
            return;
        }
        for v in (0..=rem).rev() {
            cur[idx] = v as u8;
            rec(m, idx + 1, rem - v, cur, out);
        }
        cur[idx] = 0;
    }
    let mut buf = [0u8; 5];
    rec(m, 0, deg, &mut buf, &mut out);
    out
}

/// Exact homogeneous top-degree Macaulay matrix rank/nullity & Koszul syzygy profiler.
/// Computes `M_D^{hom}(F)` for `D = min_deg ..= max_d` and identifies the exact first degree `d_FF`
/// where `rank(M_D^{hom})` falls below the Koszul trivial-syzygy span (`nontrivial_syz > 0`),
/// including surjectivity degree falls (`-[t^D] H_{Koszul}(t) > 0`).
pub fn profile_homogeneous_first_fall(
    polys: &[MPoly],
    m: usize,
    max_d: usize,
    p: u64,
) -> HomMacaulayProfile {
    let degs: Vec<usize> = polys.iter().map(|f| f.total_deg()).collect();
    let tops: Vec<MPoly> = polys.iter().map(|f| f.top_homogeneous()).collect();
    let min_deg = degs.iter().copied().min().unwrap_or(1).max(1);
    let h_kosz = koszul_hilbert_series(m, &degs, max_d);

    for (deg_d, &hk_val) in h_kosz.iter().enumerate().take(max_d + 1).skip(min_deg) {
        let basis_d = enumerate_exact_deg_monomials(m, deg_d);
        let hom_cols = basis_d.len();
        let mut col_map: HashMap<u64, u32> = HashMap::with_capacity(hom_cols * 2);
        for (cidx, ex) in basis_d.iter().enumerate() {
            col_map.insert(pack_exps(ex), cidx as u32);
        }

        let mut ech = SparseEchelon::new(hom_cols, p);
        for (top_i, &dg) in tops.iter().zip(degs.iter()) {
            if deg_d < dg || top_i.is_zero() {
                continue;
            }
            let mults = enumerate_exact_deg_monomials(m, deg_d - dg);
            for mu in &mults {
                let mu_key = pack_exps(mu);
                let mut row: Vec<(u32, u32)> = Vec::with_capacity(top_i.terms.len());
                for &(tk, tv) in &top_i.terms {
                    let cidx = *col_map.get(&(mu_key + tk)).expect("hom monomial in basis");
                    row.push((cidx, tv as u32));
                }
                row.sort_unstable_by_key(|x| x.0);
                let _ = ech.insert_sorted_row(row);
            }
        }

        let hom_rows = ech.rows_inserted;
        let hom_rank = ech.rank;
        let hom_nullity = hom_rows - hom_rank;
        // Exact non-trivial syzygy count at the first fall degree:
        // expected Koszul image rank without non-trivial syzygies is `hom_cols - h_kosz[deg_d]`.
        let expected_no_fall = (hom_cols as i64) - hk_val;
        let nontriv_i64 = expected_no_fall - (hom_rank as i64);
        if nontriv_i64 > 0 {
            return HomMacaulayProfile {
                d_ff: deg_d,
                ff_hom_rows: hom_rows,
                ff_hom_cols: hom_cols,
                ff_hom_rank: hom_rank,
                ff_hom_nullity: hom_nullity,
                ff_nontrivial_syz: nontriv_i64 as usize,
            };
        }
    }

    let fallback_cols = binom(m - 1 + max_d, m - 1);
    HomMacaulayProfile {
        d_ff: max_d,
        ff_hom_rows: 0,
        ff_hom_cols: fallback_cols,
        ff_hom_rank: 0,
        ff_hom_nullity: 0,
        ff_nontrivial_syz: 0,
    }
}

/// Delayed-modulo dense echelon reducer over `F_p` (`p < 2^15`, `num_cols <= 4096` -> `num_cols * p^2 < 2^43 << 2^64`).
struct DenseEchelon {
    num_cols: usize,
    p: u64,
    pivots: Vec<Option<Vec<u64>>>, // normalized pivot row `piv[lead..]`, with `piv[0] == 1`
    rank: usize,
}

impl DenseEchelon {
    fn new(num_cols: usize, p: u64) -> Self {
        Self {
            num_cols,
            p,
            pivots: vec![None; num_cols],
            rank: 0,
        }
    }

    fn insert_dense_row(&mut self, row: &mut [u64]) -> Option<usize> {
        let n = self.num_cols;
        let p = self.p;
        for col in 0..n {
            let v = row[col] % p;
            row[col] = v;
            if v == 0 {
                continue;
            }
            if let Some(piv_tail) = &self.pivots[col] {
                let neg_fac = p - v;
                let dst = &mut row[(col + 1)..n];
                let src = &piv_tail[1..];
                for (d_cell, &s_cell) in dst.iter_mut().zip(src.iter()) {
                    *d_cell += neg_fac * s_cell;
                }
                row[col] = 0;
            } else {
                let inv = fp_inv(v, p);
                let mut tail = Vec::with_capacity(n - col);
                tail.push(1u64);
                for &val in &row[(col + 1)..n] {
                    tail.push(fp_mul(val % p, inv, p));
                }
                self.pivots[col] = Some(tail);
                self.rank += 1;
                return Some(col);
            }
        }
        None
    }

    fn has_pivot(&self, col: usize) -> bool {
        self.pivots[col].is_some()
    }
}

/// Multiply a dense quotient-ring vector `vec_in` in `Q_B` (`dim = d^m`, indexed lexicographically
/// in `(e_0, ..., e_{m-1}) in {0..d-1}^m`) by `x_{var_i} mod M_B(x_{var_i})`.
fn mul_qb_by_var(
    vec_in: &[u64],
    m: usize,
    d: usize,
    var_i: usize,
    mb_coeffs: &[u64],
    p: u64,
) -> Vec<u64> {
    let dim_q = vec_in.len();
    let mut out = vec![0u64; dim_q];
    let stride = d.pow((m - 1 - var_i) as u32);
    let outer_block = stride * d;
    let num_outer = dim_q / outer_block;

    for ob in 0..num_outer {
        let base_ob = ob * outer_block;
        for rem in 0..stride {
            let base = base_ob + rem;
            for coord in 0..(d - 1) {
                out[base + (coord + 1) * stride] = vec_in[base + coord * stride];
            }
            let top = vec_in[base + (d - 1) * stride];
            if top != 0 {
                for (j, &mc) in mb_coeffs[..d].iter().enumerate() {
                    if mc != 0 {
                        let sub = fp_mul(top, mc, p);
                        let slot = base + j * stride;
                        out[slot] = fp_sub(out[slot], sub, p);
                    }
                }
            }
        }
    }
    out
}

/// Exact quotient-ring Macaulay / XL degree profiler in `Q_B = F_p[x_1, ..., x_m] / <M_B(x_1), ..., M_B(x_m)>`
/// (`dim Q_B = d^m <= 4096`, Lemma 4 check for `unsym_semaev`).
/// Uses incremental `O(d^m)` shift-multiply in `Q_B` and delayed-modulo `u64` dense echelon elimination.
pub fn profile_quotient_xl_degree(
    s_red: &MPoly,
    m: usize,
    mb_coeffs: &[u64],
    is_unsat: bool,
    p: u64,
) -> (usize, usize) {
    let d = mb_coeffs.len() - 1;
    let dim_q = d.pow(m as u32);

    // Base vector (`mult_deg = 0`): index `0` is `(0, ..., 0)` in `Q_B`; when inserting into `DenseEchelon`,
    // reverse index (`col = dim_q - 1 - idx`) so constant `1` is the LAST column `dim_q - 1`!
    let mut base_vec = vec![0u64; dim_q];
    for &(tk, tv) in &s_red.terms {
        let te = unpack_exps(tk);
        let mut idx = 0usize;
        for &ei in &te[..m] {
            idx = idx * d + (ei as usize);
        }
        base_vec[idx] = tv % p;
    }

    let deg_s = s_red.total_deg();
    let max_mult_deg = m * (d - 1);
    let mut ech = DenseEchelon::new(dim_q, p);
    let const_col = dim_q - 1;

    let mut prev_layer: HashMap<[u8; 5], Vec<u64>> = HashMap::new();
    let zero_mu = [0u8; 5];
    let mut row_buf = vec![0u64; dim_q];
    for (idx, &v) in base_vec.iter().enumerate() {
        row_buf[dim_q - 1 - idx] = v;
    }
    let _ = ech.insert_dense_row(&mut row_buf);
    if is_unsat && ech.has_pivot(const_col) {
        return (deg_s, dim_q);
    }
    prev_layer.insert(zero_mu, base_vec);

    for mult_deg in 1..=max_mult_deg {
        let prev_rank = ech.rank;
        let mults = enumerate_exact_deg_monomials(m, mult_deg);
        let mut next_layer: HashMap<[u8; 5], Vec<u64>> = HashMap::with_capacity(mults.len());

        for mu in mults {
            if mu[..m].iter().any(|&ei| (ei as usize) >= d) {
                continue;
            }
            let first_nz = (0..m).find(|&vi| mu[vi] > 0).unwrap();
            let mut parent_mu = mu;
            parent_mu[first_nz] -= 1;
            let parent_vec = prev_layer.get(&parent_mu).expect("parent in Q_B layer");
            let cur_vec = mul_qb_by_var(parent_vec, m, d, first_nz, mb_coeffs, p);
            for (idx, &v) in cur_vec.iter().enumerate() {
                row_buf[dim_q - 1 - idx] = v;
            }
            let _ = ech.insert_dense_row(&mut row_buf);
            if is_unsat && ech.has_pivot(const_col) {
                return (deg_s + mult_deg, dim_q);
            }
            next_layer.insert(mu, cur_vec);
        }

        if !is_unsat && ech.rank == prev_rank && ech.rank > 0 {
            return (deg_s + mult_deg - 1, dim_q);
        }
        prev_layer = next_layer;
    }
    (deg_s + max_mult_deg, dim_q)
}

/// Exact affine Macaulay matrix `M_{<= D}(F)` refutation degree (`1 in RowSpan(M_{<= D})` on UNSAT)
/// when `C(m + D, m) <= max_cols_cap` (returns `None` when the affine matrix exceeds `max_cols_cap`).
pub fn profile_affine_pc_refutation_degree(
    polys: &[MPoly],
    m: usize,
    max_d_cap: usize,
    max_cols_cap: usize,
    p: u64,
) -> Option<(usize, usize)> {
    let min_deg = polys.iter().map(|f| f.total_deg()).min().unwrap_or(1).max(1);
    for deg_d in min_deg..=max_d_cap {
        let total_cols = binom(m + deg_d, m);
        if total_cols > max_cols_cap {
            return None;
        }
        // Build descending degree-then-lex monomial index so constant `1` is at `total_cols - 1`
        let mut all_mons = Vec::with_capacity(total_cols);
        for td in (0..=deg_d).rev() {
            for ex in enumerate_exact_deg_monomials(m, td) {
                all_mons.push(pack_exps(&ex));
            }
        }
        let mut col_map: HashMap<u64, u32> = HashMap::with_capacity(total_cols * 2);
        for (idx, &k) in all_mons.iter().enumerate() {
            col_map.insert(k, idx as u32);
        }
        let const_col = total_cols - 1;
        let mut ech = SparseEchelon::new(total_cols, p);
        for f in polys {
            let df = f.total_deg();
            if df > deg_d || f.is_zero() {
                continue;
            }
            for md in 0..=(deg_d - df) {
                for mu in enumerate_exact_deg_monomials(m, md) {
                    let mu_k = pack_exps(&mu);
                    let mut row: Vec<(u32, u32)> = f
                        .terms
                        .iter()
                        .map(|&(tk, tv)| (*col_map.get(&(mu_k + tk)).unwrap(), tv as u32))
                        .collect();
                    row.sort_unstable_by_key(|x| x.0);
                    let _ = ech.insert_sorted_row(row);
                }
            }
            if ech.has_pivot(const_col) {
                return Some((deg_d, total_cols));
            }
        }
    }
    None
}
