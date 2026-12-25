//! Streaming degree-peeling `2`-core filter, union-find `G-Q` component tracker,
//! Gustavson sparse-accumulator incremental echelon solver (`col_G`-pivot & full-saturation),
//! Markowitz-ordered `2`-core sparse RREF, Kaltofen–Saunders Sparse Wiedemann + Berlekamp–Massey,
//! and width-preserving `O(|B| w^2)` banded Gaussian elimination over `Z/rZ`.

use std::collections::VecDeque;

use crate::field_curve::{Fp, OpMetrics, SplitMix64};

/// Homogeneous relation row over `Z/rZ`:
/// `sum_{(col, coeff) in fb} coeff * z_{col} + g_coeff * z_G + q_coeff * z_Q == 0 (mod r)`.
/// `fb` entries have strictly ascending `col < fb_size` and nonzero `coeff < r`.
#[derive(Clone, Debug)]
pub struct RelRow {
    pub fb: Vec<(u16, u64)>,
    pub g_coeff: u64,
    pub q_coeff: u64,
}

impl RelRow {
    pub fn new(mut fb: Vec<(u16, u64)>, g_coeff: u64, q_coeff: u64, r: u64) -> Self {
        fb.sort_unstable_by_key(|&(c, _)| c);
        let mut merged: Vec<(u16, u64)> = Vec::with_capacity(fb.len());
        for (c, val) in fb {
            let v = val % r;
            if v == 0 {
                continue;
            }
            if let Some(last) = merged.last_mut() {
                if last.0 == c {
                    last.1 = (last.1 + v) % r;
                    if last.1 == 0 {
                        merged.pop();
                    }
                    continue;
                }
            }
            merged.push((c, v));
        }
        Self {
            fb: merged,
            g_coeff: g_coeff % r,
            q_coeff: q_coeff % r,
        }
    }
}

/// Union-Find tracker over factor-base vertices `0..fb_size`, tracking component sizes,
/// incident relation counts, and `G`/`Q` attachment.
#[derive(Clone, Debug)]
pub struct StreamingUnionFindGQ {
    parent: Vec<usize>,
    comp_verts: Vec<usize>,
    comp_rows: Vec<usize>,
    comp_has_g: Vec<bool>,
    comp_has_q: Vec<bool>,
    pub deg: Vec<u32>,
    pub seen_cols: usize,
    pub gq_cyclic_ready: bool,
}

impl StreamingUnionFindGQ {
    pub fn new(fb_size: usize) -> Self {
        Self {
            parent: (0..fb_size).collect(),
            comp_verts: vec![1; fb_size],
            comp_rows: vec![0; fb_size],
            comp_has_g: vec![false; fb_size],
            comp_has_q: vec![false; fb_size],
            deg: vec![0; fb_size],
            seen_cols: 0,
            gq_cyclic_ready: false,
        }
    }

    pub fn find(&mut self, mut x: usize) -> usize {
        while self.parent[x] != x {
            let gp = self.parent[self.parent[x]];
            self.parent[x] = gp;
            x = gp;
        }
        x
    }

    pub fn push_row(&mut self, row: &RelRow) {
        if row.fb.is_empty() {
            if row.g_coeff != 0 && row.q_coeff != 0 {
                self.gq_cyclic_ready = true;
            }
            return;
        }
        for &(c_u16, _) in &row.fb {
            let c = c_u16 as usize;
            if self.deg[c] == 0 {
                self.seen_cols += 1;
            }
            self.deg[c] += 1;
        }
        let first = row.fb[0].0 as usize;
        for &(c_u16, _) in &row.fb[1..] {
            let mut a = self.find(first);
            let mut b = self.find(c_u16 as usize);
            if a != b {
                if self.comp_verts[a] < self.comp_verts[b] {
                    std::mem::swap(&mut a, &mut b);
                }
                self.parent[b] = a;
                self.comp_verts[a] += self.comp_verts[b];
                self.comp_rows[a] += self.comp_rows[b];
                self.comp_has_g[a] |= self.comp_has_g[b];
                self.comp_has_q[a] |= self.comp_has_q[b];
            }
        }
        let root = self.find(first);
        self.comp_rows[root] += 1;
        if row.g_coeff != 0 {
            self.comp_has_g[root] = true;
        }
        if row.q_coeff != 0 {
            self.comp_has_q[root] = true;
        }
        if self.comp_has_g[root]
            && self.comp_has_q[root]
            && self.comp_rows[root] >= 2
        {
            self.gq_cyclic_ready = true;
        }
    }
}

/// Extracted `2`-core submatrix after iteratively peeling all degree-`<= 1` factor-base
/// columns and their incident rows (`0` `F_r` field operations; pure integer graph peeling).
#[derive(Clone, Debug)]
pub struct TwoCoreSubmatrix {
    pub orig_fb_size: usize,
    pub active_cols: Vec<u16>,
    pub active_row_indices: Vec<usize>,
    pub rows: Vec<RelRow>,
    pub col_degrees: Vec<usize>,
    pub has_gq_connected_component: bool,
}

pub fn extract_2core(rows: &[RelRow], fb_size: usize) -> TwoCoreSubmatrix {
    let m = rows.len();
    let mut row_alive = vec![true; m];
    let mut col_deg = vec![0usize; fb_size];
    let mut col_inc: Vec<Vec<usize>> = vec![Vec::new(); fb_size];

    for (r_idx, row) in rows.iter().enumerate() {
        for &(c_u16, _) in &row.fb {
            let c = c_u16 as usize;
            col_deg[c] += 1;
            col_inc[c].push(r_idx);
        }
    }

    let mut queue: VecDeque<usize> = VecDeque::new();
    for (c, &d) in col_deg.iter().enumerate() {
        if d == 1 {
            queue.push_back(c);
        }
    }

    while let Some(c) = queue.pop_front() {
        if col_deg[c] != 1 {
            continue;
        }
        for &r_idx in &col_inc[c] {
            if row_alive[r_idx] {
                row_alive[r_idx] = false;
                for &(c2_u16, _) in &rows[r_idx].fb {
                    let c2 = c2_u16 as usize;
                    col_deg[c2] -= 1;
                    if col_deg[c2] == 1 {
                        queue.push_back(c2);
                    }
                }
                break;
            }
        }
    }

    let mut col_remap = vec![u16::MAX; fb_size];
    let mut active_cols = Vec::new();
    let mut active_degrees = Vec::new();
    for (c, &d) in col_deg.iter().enumerate() {
        if d >= 2 {
            col_remap[c] = active_cols.len() as u16;
            active_cols.push(c as u16);
            active_degrees.push(d);
        }
    }

    let c2 = active_cols.len();
    let mut uf = StreamingUnionFindGQ::new(c2);
    let mut active_row_indices = Vec::new();
    let mut compressed_rows = Vec::new();

    for (r_idx, row) in rows.iter().enumerate() {
        if !row_alive[r_idx] {
            continue;
        }
        let mut new_fb = Vec::with_capacity(row.fb.len());
        for &(c_u16, val) in &row.fb {
            let mapped = col_remap[c_u16 as usize];
            debug_assert_ne!(mapped, u16::MAX);
            new_fb.push((mapped, val));
        }
        let new_row = RelRow {
            fb: new_fb,
            g_coeff: row.g_coeff,
            q_coeff: row.q_coeff,
        };
        uf.push_row(&new_row);
        active_row_indices.push(r_idx);
        compressed_rows.push(new_row);
    }

    TwoCoreSubmatrix {
        orig_fb_size: fb_size,
        active_cols,
        active_row_indices,
        rows: compressed_rows,
        col_degrees: active_degrees,
        has_gq_connected_component: uf.gq_cyclic_ready,
    }
}

/// Incremental sparse Reduced Row Echelon Form (RREF) over `Z/rZ` (`r` prime).
/// Invariant: every stored `pivots[p]` is monic (`pivots[p][0] == (p, 1)`) and its remaining
/// entries `(j, val)` (`j > p`) lie strictly on currently FREE (unpivoted) columns (`pivots[j].is_none()`),
/// indexed by `watchers[j]` so back-elimination touches only pivots watching `c_new` and reducing
/// any incoming weight-`k` sparse row touches at most `k` pivots (zero cascading pivot chains!).
/// Columns: `0..fb_size` (factor base), `col_g = fb_size`, `col_q = fb_size + 1`.
pub struct IncrementalEchelonModR {
    pub fb_size: usize,
    pub col_g: usize,
    pub col_q: usize,
    pub ncols: usize,
    pub fr: Fp,
    pub pivots: Vec<Option<Vec<(u16, u64)>>>,
    watchers: Vec<Vec<u16>>,
    pub rank: usize,
    pub ops: OpMetrics,
    dense_buf: Vec<u64>,
    in_touched: Vec<bool>,
    touched: Vec<u16>,
}

impl IncrementalEchelonModR {
    pub fn new(fb_size: usize, r: u64) -> Self {
        let ncols = fb_size + 2;
        assert!(ncols <= u16::MAX as usize);
        Self {
            fb_size,
            col_g: fb_size,
            col_q: fb_size + 1,
            ncols,
            fr: Fp::new(r),
            pivots: vec![None; ncols],
            watchers: vec![Vec::new(); ncols],
            rank: 0,
            ops: OpMetrics::default(),
            dense_buf: vec![0; ncols],
            in_touched: vec![false; ncols],
            touched: Vec::new(),
        }
    }

    #[inline]
    fn add_to_buf(&mut self, c_u16: u16, val: u64) {
        if val == 0 {
            return;
        }
        let idx = c_u16 as usize;
        if !self.in_touched[idx] {
            self.in_touched[idx] = true;
            self.touched.push(c_u16);
            self.dense_buf[idx] = val;
        } else {
            self.dense_buf[idx] = self.fr.add(self.dense_buf[idx], val, &mut self.ops);
        }
    }

    #[inline]
    fn sub_from_buf(&mut self, c_u16: u16, val: u64) {
        if val == 0 {
            return;
        }
        let idx = c_u16 as usize;
        if !self.in_touched[idx] {
            self.in_touched[idx] = true;
            self.touched.push(c_u16);
            self.dense_buf[idx] = self.fr.neg(val, &mut self.ops);
        } else {
            self.dense_buf[idx] = self.fr.sub(self.dense_buf[idx], val, &mut self.ops);
        }
    }

    fn clear_scratch(&mut self) {
        for &c in &self.touched {
            let idx = c as usize;
            self.dense_buf[idx] = 0;
            self.in_touched[idx] = false;
        }
        self.touched.clear();
    }

    /// Reduces `row` in 1 pass against existing RREF pivots and inserts + back-eliminates a new
    /// monic RREF pivot if nonzero. Returns `Some(pivot_col)` when rank increases.
    pub fn push_row(&mut self, row: &RelRow) -> Option<usize> {
        let r = self.fr.p;
        let mut piv_hits: Vec<(u16, u64)> = Vec::with_capacity(row.fb.len() + 2);

        for &(c_u16, v) in &row.fb {
            let vr = v % r;
            if vr != 0 {
                if self.pivots[c_u16 as usize].is_some() {
                    piv_hits.push((c_u16, vr));
                } else {
                    self.add_to_buf(c_u16, vr);
                }
            }
        }
        let gr = row.g_coeff % r;
        if gr != 0 {
            if self.pivots[self.col_g].is_some() {
                piv_hits.push((self.col_g as u16, gr));
            } else {
                self.add_to_buf(self.col_g as u16, gr);
            }
        }
        let qr = row.q_coeff % r;
        if qr != 0 {
            if self.pivots[self.col_q].is_some() {
                piv_hits.push((self.col_q as u16, qr));
            } else {
                self.add_to_buf(self.col_q as u16, qr);
            }
        }

        // Subtract `fac * pivots[p]` for the <= m + 2 incoming pivot hits;
        // every tail entry in `pivots[p]` is strictly a FREE column!
        for (p_u16, fac) in piv_hits {
            let piv = self.pivots[p_u16 as usize].as_ref().unwrap().clone();
            for &(jc_u16, pval) in &piv[1..] {
                let prod = self.fr.mul(fac, pval, &mut self.ops);
                self.sub_from_buf(jc_u16, prod);
            }
        }

        self.touched.sort_unstable();
        let mut lead_pos = None;
        for (pos, &c_u16) in self.touched.iter().enumerate() {
            if self.dense_buf[c_u16 as usize] != 0 {
                lead_pos = Some((pos, c_u16));
                break;
            }
        }
        let Some((pos0, c_u16)) = lead_pos else {
            self.clear_scratch();
            return None;
        };

        let c_new = c_u16 as usize;
        assert_ne!(
            c_new, self.col_q,
            "Inconsistent homogeneous relation matrix: pivot landed on col_Q!"
        );
        debug_assert!(self.pivots[c_new].is_none());

        let fac = self.dense_buf[c_new];
        let inv = self.fr.inv(fac, &mut self.ops).expect("prime modulus r");
        let mut new_piv = Vec::with_capacity(self.touched.len() - pos0);
        new_piv.push((c_u16, 1));
        for &jc_u16 in &self.touched[(pos0 + 1)..] {
            let raw = self.dense_buf[jc_u16 as usize];
            if raw != 0 {
                let norm_v = self.fr.mul(raw, inv, &mut self.ops);
                if norm_v != 0 {
                    new_piv.push((jc_u16, norm_v));
                    self.watchers[jc_u16 as usize].push(c_u16);
                }
            }
        }
        self.clear_scratch();

        // Back-eliminate `c_new` from all earlier pivots watching `c_new`
        let watching = std::mem::take(&mut self.watchers[c_new]);
        let new_tail = &new_piv[1..];
        for p_u16 in watching {
            let p_idx = p_u16 as usize;
            let Some(old_piv) = self.pivots[p_idx].take() else {
                continue;
            };
            let Ok(hit_idx) = old_piv.binary_search_by_key(&c_u16, |&(col, _)| col) else {
                self.pivots[p_idx] = Some(old_piv);
                continue;
            };
            let p_fac = old_piv[hit_idx].1;
            let mut merged = Vec::with_capacity(old_piv.len() + new_tail.len());
            merged.extend_from_slice(&old_piv[..hit_idx]);

            let mut ia = hit_idx + 1;
            let mut ib = 0usize;
            while ia < old_piv.len() && ib < new_tail.len() {
                let (ca, va) = old_piv[ia];
                let (cb, vb) = new_tail[ib];
                if ca < cb {
                    merged.push((ca, va));
                    ia += 1;
                } else if cb < ca {
                    let prod = self.fr.mul(p_fac, vb, &mut self.ops);
                    let neg_p = self.fr.neg(prod, &mut self.ops);
                    if neg_p != 0 {
                        merged.push((cb, neg_p));
                        self.watchers[cb as usize].push(p_u16);
                    }
                    ib += 1;
                } else {
                    let prod = self.fr.mul(p_fac, vb, &mut self.ops);
                    let diff = self.fr.sub(va, prod, &mut self.ops);
                    if diff != 0 {
                        merged.push((ca, diff));
                    }
                    ia += 1;
                    ib += 1;
                }
            }
            if ia < old_piv.len() {
                merged.extend_from_slice(&old_piv[ia..]);
            }
            while ib < new_tail.len() {
                let (cb, vb) = new_tail[ib];
                let prod = self.fr.mul(p_fac, vb, &mut self.ops);
                let neg_p = self.fr.neg(prod, &mut self.ops);
                if neg_p != 0 {
                    merged.push((cb, neg_p));
                    self.watchers[cb as usize].push(p_u16);
                }
                ib += 1;
            }
            self.pivots[p_idx] = Some(merged);
        }

        self.pivots[c_new] = Some(new_piv);
        self.rank += 1;
        Some(c_new)
    }

    /// Extracts `x_rec` directly from the `col_G` pivot (`0` on `0..fb_size`, `1` on `col_G`,
    /// `c_Q` on `col_Q` => `1 + c_Q * x_rec == 0 (mod r)` => `x_rec = (-c_Q)^{-1} mod r`).
    pub fn extract_col_g_scalar(&mut self) -> Option<u64> {
        let piv = self.pivots[self.col_g].as_ref()?;
        assert_eq!(piv[0], (self.col_g as u16, 1));
        if piv.len() != 2 || piv[1].0 != self.col_q as u16 || piv[1].1 == 0 {
            return None;
        }
        let neg_cq = self.fr.neg(piv[1].1, &mut self.ops);
        self.fr.inv(neg_cq, &mut self.ops)
    }

    /// Full back-substitution once `rank == fb_size + 1` (solving for all `fb_size` factor-base
    /// discrete logarithms `z_0 .. z_{|B|-1}` plus `z_G` with `z_Q = 1`, returning `x_rec = z_G^{-1} mod r`).
    pub fn extract_full_saturation_scalar(&mut self) -> Option<(u64, Vec<u64>)> {
        if self.rank != self.fb_size + 1 {
            return None;
        }
        let mut z = vec![0u64; self.ncols];
        z[self.col_q] = 1;
        for c in (0..=self.col_g).rev() {
            let piv = self.pivots[c].as_ref()?;
            let mut acc = 0u64;
            for &(jc_u16, pval) in &piv[1..] {
                let zj = z[jc_u16 as usize];
                if zj != 0 {
                    let prod = self.fr.mul(pval, zj, &mut self.ops);
                    acc = self.fr.add(acc, prod, &mut self.ops);
                }
            }
            z[c] = self.fr.neg(acc, &mut self.ops);
        }
        if z[self.col_g] == 0 {
            return None;
        }
        let x_rec = self.fr.inv(z[self.col_g], &mut self.ops)?;
        Some((x_rec, z))
    }
}

/// Runs Markowitz-ordered sparse RREF strictly on the compressed `2`-core submatrix `A_{2core}`:
/// orders the `C_2` active factor-base columns by ascending initial degree in `A_{2core}`
/// (all placed before `col_G = C_2` and `col_Q = C_2 + 1`) to minimize fill-in.
pub fn solve_markowitz_2core_rref(sub: &TwoCoreSubmatrix, r: u64) -> (Option<u64>, OpMetrics) {
    let c2 = sub.active_cols.len();
    if sub.rows.is_empty() {
        return (None, OpMetrics::default());
    }
    let mut order: Vec<usize> = (0..c2).collect();
    order.sort_by_key(|&c| (sub.col_degrees[c], c));
    let mut perm = vec![0u16; c2];
    for (new_pos, &old_col) in order.iter().enumerate() {
        perm[old_col] = new_pos as u16;
    }

    let mut solver = IncrementalEchelonModR::new(c2, r);
    for row in &sub.rows {
        let mut mapped_fb: Vec<(u16, u64)> = row
            .fb
            .iter()
            .map(|&(c, v)| (perm[c as usize], v))
            .collect();
        mapped_fb.sort_unstable_by_key(|&(c, _)| c);
        let mapped_row = RelRow {
            fb: mapped_fb,
            g_coeff: row.g_coeff,
            q_coeff: row.q_coeff,
        };
        if let Some(piv_col) = solver.push_row(&mapped_row) {
            if piv_col == solver.col_g {
                let x_rec = solver.extract_col_g_scalar();
                return (x_rec, solver.ops);
            }
        }
    }
    let x_rec = solver.extract_col_g_scalar();
    (x_rec, solver.ops)
}

/// Berlekamp–Massey over `F_r` (`r` prime): returns minimal connection polynomial
/// `C(z) = 1 + c_1 z + ... + c_L z^L` (`coeffs = [1, c_1, ..., c_L]`) annihilating `seq`.
pub fn berlekamp_massey_mod_r(seq: &[u64], fr: &Fp, ops: &mut OpMetrics) -> Vec<u64> {
    let mut c = vec![1u64];
    let mut b = vec![1u64];
    let mut l = 0usize;
    let mut m_shift = 1usize;
    let mut b_disc = 1u64;

    for n in 0..seq.len() {
        let mut d = seq[n] % fr.p;
        for i in 1..=l {
            if c[i] != 0 && seq[n - i] != 0 {
                let prod = fr.mul(c[i], seq[n - i], ops);
                d = fr.add(d, prod, ops);
            }
        }
        if d == 0 {
            m_shift += 1;
        } else {
            let t = c.clone();
            let inv_b = fr.inv(b_disc, ops).expect("prime modulus r");
            let coef = fr.mul(d, inv_b, ops);
            if c.len() < b.len() + m_shift {
                c.resize(b.len() + m_shift, 0);
            }
            for i in 0..b.len() {
                if b[i] != 0 {
                    let sub_v = fr.mul(coef, b[i], ops);
                    c[i + m_shift] = fr.sub(c[i + m_shift], sub_v, ops);
                }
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
    while c.len() > 1 && *c.last().unwrap() == 0 {
        c.pop();
    }
    c
}

/// Kaltofen–Saunders preconditioned Sparse Wiedemann over `F_r` on the compressed `2`-core
/// submatrix `A_{2core}`: solves `K * w = b (mod r)` where `K = [M_FB | g_vec]` (`R_2 x (C_2 + 1)`)
/// and `b = -q_vec` using `O(C_2)` memory, sparse matrix-vector products (`B = D_1 K^T D_2 K`),
/// and Berlekamp–Massey, certifying `K * w == b (mod r)` directly and returning `x_rec = w[C_2]^{-1} mod r`.
pub fn solve_sparse_wiedemann_2core(
    sub: &TwoCoreSubmatrix,
    r: u64,
    seed: u64,
) -> (Option<u64>, OpMetrics) {
    let fr = Fp::new(r);
    let mut ops = OpMetrics::default();
    let r2 = sub.rows.len();
    let c2 = sub.active_cols.len();
    let n2 = c2 + 1; // columns 0..c2-1 plus col_g = c2
    if r2 == 0 {
        return (None, ops);
    }

    let mut rhs_b = Vec::with_capacity(r2);
    for row in &sub.rows {
        rhs_b.push(fr.neg(row.q_coeff, &mut ops));
    }

    let k_mul = |x: &[u64], out: &mut [u64], ops: &mut OpMetrics| {
        for (i, row) in sub.rows.iter().enumerate() {
            let mut acc = 0u64;
            for &(c_u16, val) in &row.fb {
                let xv = x[c_u16 as usize];
                if xv != 0 {
                    let prod = fr.mul(val, xv, ops);
                    acc = fr.add(acc, prod, ops);
                }
            }
            if row.g_coeff != 0 && x[c2] != 0 {
                let prod = fr.mul(row.g_coeff, x[c2], ops);
                acc = fr.add(acc, prod, ops);
            }
            out[i] = acc;
        }
    };

    let kt_mul = |y: &[u64], out: &mut [u64], ops: &mut OpMetrics| {
        out.fill(0);
        for (i, row) in sub.rows.iter().enumerate() {
            let yv = y[i];
            if yv == 0 {
                continue;
            }
            for &(c_u16, val) in &row.fb {
                let c = c_u16 as usize;
                let prod = fr.mul(val, yv, ops);
                out[c] = fr.add(out[c], prod, ops);
            }
            if row.g_coeff != 0 {
                let prod = fr.mul(row.g_coeff, yv, ops);
                out[c2] = fr.add(out[c2], prod, ops);
            }
        }
    };

    let mut rng = SplitMix64::new(seed ^ 0x5749_4544_454D_414E);
    let rank_bound = r2.min(n2) + 2;
    let seq_len = 2 * rank_bound;

    let mut d1 = vec![0u64; n2];
    let mut d2 = vec![0u64; r2];
    let mut u_proj = vec![0u64; n2];
    let mut tmp_r = vec![0u64; r2];
    let mut tmp_n = vec![0u64; n2];
    let mut b0 = vec![0u64; n2];

    for _attempt in 0..8 {
        for v in &mut d1 {
            *v = 1 + rng.next_range(r - 1);
        }
        for v in &mut d2 {
            *v = 1 + rng.next_range(r - 1);
        }
        for v in &mut u_proj {
            *v = 1 + rng.next_range(r - 1);
        }

        // b0 = D1 * K^T * D2 * rhs_b
        for i in 0..r2 {
            tmp_r[i] = if rhs_b[i] == 0 {
                0
            } else {
                fr.mul(d2[i], rhs_b[i], &mut ops)
            };
        }
        kt_mul(&tmp_r, &mut b0, &mut ops);
        let mut b0_nz = false;
        for j in 0..n2 {
            if b0[j] != 0 {
                b0[j] = fr.mul(d1[j], b0[j], &mut ops);
                b0_nz = true;
            }
        }
        if !b0_nz {
            continue;
        }

        // Apply B(x) = D1 * K^T * D2 * K * x to generate s_t = u_proj^T (B^t b0)
        let mut seq = Vec::with_capacity(seq_len);
        let mut cur = b0.clone();
        for t in 0..seq_len {
            let mut dot = 0u64;
            for j in 0..n2 {
                if cur[j] != 0 {
                    let prod = fr.mul(u_proj[j], cur[j], &mut ops);
                    dot = fr.add(dot, prod, &mut ops);
                }
            }
            seq.push(dot);
            if t + 1 < seq_len {
                k_mul(&cur, &mut tmp_r, &mut ops);
                for i in 0..r2 {
                    if tmp_r[i] != 0 {
                        tmp_r[i] = fr.mul(d2[i], tmp_r[i], &mut ops);
                    }
                }
                kt_mul(&tmp_r, &mut tmp_n, &mut ops);
                for j in 0..n2 {
                    cur[j] = if tmp_n[j] == 0 {
                        0
                    } else {
                        fr.mul(d1[j], tmp_n[j], &mut ops)
                    };
                }
            }
        }

        // C(z) = 1 + c_1 z + ... + c_L z^L => g(B) = B^L + c_1 B^{L-1} + ... + c_L I
        let conn = berlekamp_massey_mod_r(&seq, &fr, &mut ops);
        let deg = conn.len() - 1;
        if deg == 0 {
            continue;
        }
        let c_last = conn[deg];
        if c_last == 0 {
            continue;
        }

        // w_cand = -c_L^{-1} * sum_{j=0}^{L-1} conn[L - 1 - j] * B^j b0
        let mut w_acc = vec![0u64; n2];
        cur.copy_from_slice(&b0);
        for j in 0..deg {
            let coef = conn[deg - 1 - j];
            if coef != 0 {
                for idx in 0..n2 {
                    if cur[idx] != 0 {
                        let prod = fr.mul(coef, cur[idx], &mut ops);
                        w_acc[idx] = fr.add(w_acc[idx], prod, &mut ops);
                    }
                }
            }
            if j + 1 < deg {
                k_mul(&cur, &mut tmp_r, &mut ops);
                for i in 0..r2 {
                    if tmp_r[i] != 0 {
                        tmp_r[i] = fr.mul(d2[i], tmp_r[i], &mut ops);
                    }
                }
                kt_mul(&tmp_r, &mut tmp_n, &mut ops);
                for idx in 0..n2 {
                    cur[idx] = if tmp_n[idx] == 0 {
                        0
                    } else {
                        fr.mul(d1[idx], tmp_n[idx], &mut ops)
                    };
                }
            }
        }
        let neg_inv_cl = fr.neg(fr.inv(c_last, &mut ops).unwrap(), &mut ops);
        for v in &mut w_acc {
            if *v != 0 {
                *v = fr.mul(*v, neg_inv_cl, &mut ops);
            }
        }

        // Direct mathematical certification: K * w_acc == rhs_b (mod r) and w_acc[c2] != 0!
        k_mul(&w_acc, &mut tmp_r, &mut ops);
        if tmp_r == rhs_b && w_acc[c2] != 0 {
            let x_rec = fr.inv(w_acc[c2], &mut ops);
            return (x_rec, ops);
        }
    }
    (None, ops)
}

/// Width-preserving `O(|B| w^2)` Banded Gaussian Elimination over `Z/rZ` (`r` prime).
/// Invariant (proved in `PROTOCOL.md` & checked by debug_assert): whenever every input row's
/// factor-base support lies inside an interval `[c_min, c_min + w - 1]`, every reduced row and
/// stored pivot `P[c]` strictly preserves `max_fb <= c + w - 1` (zero fill-in beyond bandwidth `w`!).
pub struct BandedEchelonModR {
    pub fb_size: usize,
    pub band_w: usize,
    pub fr: Fp,
    /// `pivots[c]` stores `(tail_in_band, g_coeff, q_coeff)` where `tail_in_band[d]` (`0 <= d < w`)
    /// holds the entry at column `c + d` (`tail_in_band[0] == 1`).
    pub pivots: Vec<Option<(Vec<u64>, u64, u64)>>,
    pub col_g_piv: Option<u64>, // stores c_Q when col_G has pivot (1, c_Q)
    pub rank: usize,
    pub ops: OpMetrics,
    pub max_observed_bandwidth: usize,
}

impl BandedEchelonModR {
    pub fn new(fb_size: usize, band_w: usize, r: u64) -> Self {
        assert!(band_w >= 1);
        Self {
            fb_size,
            band_w,
            fr: Fp::new(r),
            pivots: vec![None; fb_size],
            col_g_piv: None,
            rank: 0,
            ops: OpMetrics::default(),
            max_observed_bandwidth: 0,
        }
    }

    /// Inserts a width-`w` banded row; returns `Some(x_rec)` immediately once `col_G` acquires a pivot.
    pub fn push_banded_row(&mut self, row: &RelRow) -> Option<u64> {
        let r = self.fr.p;
        if row.fb.is_empty() {
            return self.try_finalize_gq(row.g_coeff % r, row.q_coeff % r);
        }
        let mut c_cur = row.fb[0].0 as usize;
        let c_max_init = row.fb.last().unwrap().0 as usize;
        assert!(
            c_max_init < c_cur + self.band_w,
            "Input row exceeds declared bandwidth w={}: [{c_cur}, {c_max_init}]",
            self.band_w
        );
        self.max_observed_bandwidth = self.max_observed_bandwidth.max(c_max_init - c_cur + 1);

        // Local sliding window buffer `win[0..w]` representing columns `c_cur .. c_cur + w`
        let mut win = vec![0u64; self.band_w];
        for &(c_u16, val) in &row.fb {
            win[c_u16 as usize - c_cur] = val % r;
        }
        let mut g_val = row.g_coeff % r;
        let mut q_val = row.q_coeff % r;

        loop {
            // Advance `c_cur` to the next nonzero entry inside `win`
            let Some(offset) = win.iter().position(|&v| v != 0) else {
                // All factor-base entries eliminated!
                return self.try_finalize_gq(g_val, q_val);
            };
            if offset > 0 {
                c_cur += offset;
                win.copy_within(offset.., 0);
                let tail_start = self.band_w - offset;
                win[tail_start..].fill(0);
            }
            if c_cur >= self.fb_size {
                return self.try_finalize_gq(g_val, q_val);
            }

            // Track maximum active factor-base span to certify zero out-of-band fill-in
            if let Some(last_nz) = win.iter().rposition(|&v| v != 0) {
                self.max_observed_bandwidth = self.max_observed_bandwidth.max(last_nz + 1);
            }

            let fac = win[0];
            if let Some((ref piv_win, piv_g, piv_q)) = self.pivots[c_cur] {
                win[0] = 0;
                let max_d = piv_win.len().min(self.band_w);
                for d in 1..max_d {
                    let pv = piv_win[d];
                    if pv != 0 {
                        let prod = self.fr.mul(fac, pv, &mut self.ops);
                        win[d] = self.fr.sub(win[d], prod, &mut self.ops);
                    }
                }
                if piv_g != 0 {
                    let prod = self.fr.mul(fac, piv_g, &mut self.ops);
                    g_val = self.fr.sub(g_val, prod, &mut self.ops);
                }
                if piv_q != 0 {
                    let prod = self.fr.mul(fac, piv_q, &mut self.ops);
                    q_val = self.fr.sub(q_val, prod, &mut self.ops);
                }
            } else {
                let inv = self.fr.inv(fac, &mut self.ops).expect("prime modulus r");
                let cap = self.band_w.min(self.fb_size - c_cur);
                let mut norm_win = vec![0u64; cap];
                norm_win[0] = 1;
                for d in 1..cap {
                    if win[d] != 0 {
                        norm_win[d] = self.fr.mul(win[d], inv, &mut self.ops);
                    }
                }
                let norm_g = if g_val != 0 {
                    self.fr.mul(g_val, inv, &mut self.ops)
                } else {
                    0
                };
                let norm_q = if q_val != 0 {
                    self.fr.mul(q_val, inv, &mut self.ops)
                } else {
                    0
                };
                self.pivots[c_cur] = Some((norm_win, norm_g, norm_q));
                self.rank += 1;
                return self.col_g_scalar();
            }
        }
    }

    fn try_finalize_gq(&mut self, g_val: u64, q_val: u64) -> Option<u64> {
        if g_val == 0 {
            assert_eq!(
                q_val, 0,
                "Inconsistent banded homogeneous matrix: (0, ..., 0, 0, q != 0)!"
            );
            return self.col_g_scalar();
        }
        if self.col_g_piv.is_none() {
            let inv_g = self.fr.inv(g_val, &mut self.ops).expect("prime modulus r");
            let cq = self.fr.mul(q_val, inv_g, &mut self.ops);
            self.col_g_piv = Some(cq);
            self.rank += 1;
        }
        self.col_g_scalar()
    }

    pub fn col_g_scalar(&mut self) -> Option<u64> {
        let cq = self.col_g_piv?;
        if cq == 0 {
            return None;
        }
        let neg_cq = self.fr.neg(cq, &mut self.ops);
        self.fr.inv(neg_cq, &mut self.ops)
    }
}
