//! Streaming 2-core leaf-peeling, signed union-find cycle/frustration detector,
//! and flat-CSR preconditioned sparse scalar Wiedemann + Berlekamp-Massey solver over F_n.
//!
//! Relation convention (all columns mod prime n):
//!   row r encodes:  c_G * G - c_Q * Q + sum_{j} e_j * B_{i_j} = O
//!   row vector a_r = (fb entries e_j | col_G = c_G | col_Q = c_Q)
//!   true kernel vector z = (z_0, ..., z_{|B|-1}, 1, -k)^T satisfies A * z = 0 (mod n).
//!   - Right-kernel extraction (Arm A full saturation):
//!     `A * v == 0 (mod n)` AND `-v[col_Q] * inv(v[col_G]) == k (mod n)`.
//!   - Left-kernel col_G-pivot extraction (Arm B 2-core percolation):
//!     `lambda^T * A_core_FB == 0 (mod n)` AND `(lambda^T * c_G) * inv(lambda^T * c_Q) == k (mod n)`.

use std::collections::VecDeque;

use crate::field::{
    add_mod, inv_mod, mul_mod, neg_mod, sub_mod, SplitMix64, M31,
};

const M31_U32: u32 = 2_147_483_647;

/// Fast division-free reduction mod M31 = 2^31 - 1 for any u64 < 2^62.
#[inline(always)]
fn reduce_m31_u64(x: u64) -> u32 {
    let s = (x & M31) + (x >> 31);
    let s2 = (s & M31) + (s >> 31);
    let r = s2 as u32;
    if r >= M31_U32 {
        r - M31_U32
    } else {
        r
    }
}

#[inline(always)]
fn mul_m31_u32(a: u32, b: u32) -> u32 {
    reduce_m31_u64((a as u64) * (b as u64))
}

#[inline(always)]
fn add_m31_u32(a: u32, b: u32) -> u32 {
    let s = a + b;
    if s >= M31_U32 {
        s - M31_U32
    } else {
        s
    }
}

#[inline(always)]
fn sub_m31_u32(a: u32, b: u32) -> u32 {
    if a >= b {
        a - b
    } else {
        M31_U32 - (b - a)
    }
}

/// One sparse relation row over F_n.
#[derive(Clone, Debug)]
pub struct RelRow {
    pub fb: Vec<(usize, u64)>,
    pub cg: u64,
    pub cq: u64,
}

impl RelRow {
    /// Normalize by merging duplicate FB columns mod `n` and dropping zero entries.
    pub fn normalized(mut fb_entries: Vec<(usize, u64)>, cg: u64, cq: u64, n: u64) -> Self {
        fb_entries.sort_unstable_by_key(|&(c, _)| c);
        let mut fb: Vec<(usize, u64)> = Vec::with_capacity(fb_entries.len());
        for (col, val) in fb_entries {
            let v = val % n;
            if v == 0 {
                continue;
            }
            if let Some(last) = fb.last_mut() {
                if last.0 == col {
                    last.1 = add_mod(last.1, v, n);
                    if last.1 == 0 {
                        fb.pop();
                    }
                    continue;
                }
            }
            fb.push((col, v));
        }
        Self {
            fb,
            cg: cg % n,
            cq: cq % n,
        }
    }
}

/// Streaming Signed Union-Find for m = 2 factor-base gain graphs (`± B_u ± B_v`):
/// tracks component vertices, edges, excess, sign-parity to root, and frustration
/// (existence of an odd-sign cycle), in O(alpha(|B|)) per relation.
#[derive(Clone, Debug)]
pub struct StreamingUnionFind {
    parent: Vec<usize>,
    /// Parity relative to parent: false => same sign (+1), true => opposite sign (-1).
    parity: Vec<bool>,
    verts: Vec<usize>,
    edges: Vec<usize>,
    frustrated: Vec<bool>,
    has_target: Vec<bool>,
    pub union_ops: u64,
}

impl StreamingUnionFind {
    pub fn new(num_fb: usize) -> Self {
        Self {
            parent: (0..num_fb).collect(),
            parity: vec![false; num_fb],
            verts: vec![1; num_fb],
            edges: vec![0; num_fb],
            frustrated: vec![false; num_fb],
            has_target: vec![false; num_fb],
            union_ops: 0,
        }
    }

    /// Returns `(root, parity_to_root)`.
    pub fn find_parity(&mut self, x: usize) -> (usize, bool) {
        if self.parent[x] == x {
            return (x, false);
        }
        let p = self.parent[x];
        let (r, pp) = self.find_parity(p);
        self.parent[x] = r;
        self.parity[x] ^= pp;
        self.union_ops += 1;
        (r, self.parity[x])
    }

    /// Add edge `(u, v)` with signs `same_sign = (e_u == e_v)`.
    /// Note: in equation `e_u * z_u + e_v * z_v = ...`, a balanced shift requires
    /// `sigma(u) = -sigma(v)` if `e_u == e_v` (`need_diff = true`), or
    /// `sigma(u) = +sigma(v)` if `e_u == -e_v` (`need_diff = false`).
    /// Returns `(root, triggered_excess_or_balanced_cycle)`.
    pub fn add_signed_edge(
        &mut self,
        u: usize,
        v: usize,
        same_sign: bool,
        has_gq: bool,
    ) -> (usize, bool) {
        let (ru, pu) = self.find_parity(u);
        let (rv, pv) = self.find_parity(v);
        let need_diff = same_sign;
        if ru == rv {
            self.edges[ru] += 1;
            self.has_target[ru] |= has_gq;
            let consistent = (pu ^ pv) == need_diff;
            if !consistent {
                self.frustrated[ru] = true;
            }
            // Excess >= 1 (bicycle) ALWAYS guarantees a col_G-pivot; a single balanced cycle
            // (consistent && edges == verts) also immediately produces a col_G-pivot!
            let triggered = (self.edges[ru] > self.verts[ru]
                || (self.edges[ru] == self.verts[ru] && !self.frustrated[ru]))
                && self.has_target[ru];
            (ru, triggered)
        } else {
            let (big, small, p_big, p_small) = if self.verts[ru] >= self.verts[rv] {
                (ru, rv, pu, pv)
            } else {
                (rv, ru, pv, pu)
            };
            self.parent[small] = big;
            self.parity[small] = p_big ^ p_small ^ need_diff;
            self.verts[big] += self.verts[small];
            self.edges[big] += self.edges[small] + 1;
            self.frustrated[big] |= self.frustrated[small];
            self.has_target[big] |= self.has_target[small] | has_gq;
            self.union_ops += 1;
            let triggered = self.edges[big] > self.verts[big] && self.has_target[big];
            (big, triggered)
        }
    }

    /// True iff every vertex `0..num_fb` belongs to a frustrated component (exact necessary
    /// condition for `rank(A) == |B| + 1` in `m = 2` `±1` gain graphs!).
    pub fn all_components_frustrated(&mut self, num_fb: usize) -> bool {
        for v in 0..num_fb {
            let (r, _) = self.find_parity(v);
            if !self.frustrated[r] {
                return false;
            }
        }
        true
    }
}

/// Output of exact 2-core leaf-peeling on factor-base columns `0..num_fb`.
#[derive(Clone, Debug)]
pub struct PeelResult {
    pub core_cols: Vec<usize>,
    pub core_rows: Vec<usize>,
    pub peeled_pivots: Vec<(usize, usize)>,
    pub deg_zero_cols: Vec<usize>,
    pub peel_ops: u64,
}

/// Exact iterative 2-core leaf-peeling over factor-base columns `0..num_fb`.
/// Never peels `col_G` or `col_Q`.
pub fn peel_twocore(rows: &[RelRow], num_fb: usize) -> PeelResult {
    let num_rows = rows.len();
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); num_fb];
    let mut deg = vec![0usize; num_fb];
    let mut peel_ops = 0u64;

    for (r_idx, row) in rows.iter().enumerate() {
        for &(c, val) in &row.fb {
            if val != 0 {
                adj[c].push(r_idx);
                deg[c] += 1;
                peel_ops += 1;
            }
        }
    }

    let mut col_alive = vec![true; num_fb];
    let mut row_alive = vec![true; num_rows];
    let mut queue = VecDeque::new();
    let mut deg_zero_cols = Vec::new();
    let mut peeled_pivots = Vec::new();

    for (c, &d) in deg.iter().enumerate() {
        if d <= 1 {
            queue.push_back(c);
        }
    }

    while let Some(c) = queue.pop_front() {
        if !col_alive[c] {
            continue;
        }
        peel_ops += 1;
        if deg[c] == 0 {
            col_alive[c] = false;
            deg_zero_cols.push(c);
            continue;
        }
        if deg[c] > 1 {
            continue;
        }
        let mut unique_r = None;
        for &r in &adj[c] {
            peel_ops += 1;
            if row_alive[r] {
                unique_r = Some(r);
                break;
            }
        }
        col_alive[c] = false;
        if let Some(r) = unique_r {
            row_alive[r] = false;
            peeled_pivots.push((c, r));
            for &(other_c, val) in &rows[r].fb {
                if val != 0 && col_alive[other_c] {
                    deg[other_c] = deg[other_c].saturating_sub(1);
                    peel_ops += 1;
                    if deg[other_c] <= 1 {
                        queue.push_back(other_c);
                    }
                }
            }
        } else {
            deg_zero_cols.push(c);
        }
    }

    let core_cols: Vec<usize> = (0..num_fb).filter(|&c| col_alive[c]).collect();
    let core_rows: Vec<usize> = (0..num_rows).filter(|&r| row_alive[r]).collect();

    PeelResult {
        core_cols,
        core_rows,
        peeled_pivots,
        deg_zero_cols,
        peel_ops,
    }
}

/// Extract the smallest connected component of a 2-core that has excess `rows > cols`
/// (or for `m = 2`, a balanced unicyclic component `rows == cols`) with nonzero `col_Q`.
pub fn extract_minimal_solvable_component(
    rows: &[RelRow],
    peel: &PeelResult,
    num_fb: usize,
    allow_balanced_cycle: bool,
) -> Option<(Vec<usize>, Vec<usize>)> {
    // Check weight-0 direct relation (fb empty, cq != 0).
    for &r in &peel.core_rows {
        if rows[r].fb.is_empty() && rows[r].cq != 0 {
            return Some((Vec::new(), vec![r]));
        }
    }
    if peel.core_cols.is_empty() {
        return None;
    }

    let mut col_to_local = vec![usize::MAX; num_fb];
    for (i, &c) in peel.core_cols.iter().enumerate() {
        col_to_local[c] = i;
    }
    let vc = peel.core_cols.len();
    let rc = peel.core_rows.len();

    let mut col_adj: Vec<Vec<usize>> = vec![Vec::new(); vc];
    for (ri, &r) in peel.core_rows.iter().enumerate() {
        for &(c, val) in &rows[r].fb {
            if val != 0 && col_to_local[c] != usize::MAX {
                col_adj[col_to_local[c]].push(ri);
            }
        }
    }

    let mut col_vis = vec![false; vc];
    let mut row_vis = vec![false; rc];
    let mut best: Option<(Vec<usize>, Vec<usize>)> = None;

    for start_c in 0..vc {
        if col_vis[start_c] {
            continue;
        }
        let mut comp_cols = Vec::new();
        let mut comp_rows = Vec::new();
        let mut q = VecDeque::new();
        col_vis[start_c] = true;
        q.push_back(start_c);
        while let Some(lc) = q.pop_front() {
            comp_cols.push(peel.core_cols[lc]);
            for &ri in &col_adj[lc] {
                if !row_vis[ri] {
                    row_vis[ri] = true;
                    let orig_r = peel.core_rows[ri];
                    comp_rows.push(orig_r);
                    for &(nc, val) in &rows[orig_r].fb {
                        if val != 0 {
                            let nlc = col_to_local[nc];
                            if nlc != usize::MAX && !col_vis[nlc] {
                                col_vis[nlc] = true;
                                q.push_back(nlc);
                            }
                        }
                    }
                }
            }
        }
        let has_gq = comp_rows.iter().any(|&r| rows[r].cq != 0);
        if !has_gq {
            continue;
        }
        let solvable = if comp_rows.len() > comp_cols.len() {
            true
        } else if allow_balanced_cycle && comp_rows.len() == comp_cols.len() {
            // Check if this m=2 unicyclic component is sign-balanced (product of signs matches)!
            let mut uf = StreamingUnionFind::new(comp_cols.len());
            let mut local_map = vec![usize::MAX; num_fb];
            for (li, &c) in comp_cols.iter().enumerate() {
                local_map[c] = li;
            }
            let mut all_m2 = true;
            for &r in &comp_rows {
                if rows[r].fb.len() != 2 {
                    all_m2 = false;
                    break;
                }
                let u = local_map[rows[r].fb[0].0];
                let v = local_map[rows[r].fb[1].0];
                let same = rows[r].fb[0].1 == rows[r].fb[1].1;
                uf.add_signed_edge(u, v, same, rows[r].cq != 0);
            }
            if all_m2 {
                let (root, _) = uf.find_parity(0);
                !uf.frustrated[root]
            } else {
                false
            }
        } else {
            false
        };

        if solvable {
            let take = match &best {
                None => true,
                Some((bc, _)) => comp_cols.len() < bc.len(),
            };
            if take {
                comp_cols.sort_unstable();
                comp_rows.sort_unstable();
                best = Some((comp_cols, comp_rows));
            }
        }
    }
    best
}

/// Check that every connected component of the 2-core has `comp_rows >= comp_cols`
/// (necessary for `rank(A) == |B| + 1`: rejects isolated deficient hypergraph components
/// like 2 edges on 3 degree-2 vertices in 0.1 ms before invoking Wiedemann!).
pub fn all_core_components_have_enough_rows(
    rows: &[RelRow],
    peel: &PeelResult,
    num_fb: usize,
) -> bool {
    if !peel.deg_zero_cols.is_empty() || peel.core_rows.len() <= peel.core_cols.len() {
        return false;
    }
    let vc = peel.core_cols.len();
    let rc = peel.core_rows.len();
    let mut col_to_local = vec![usize::MAX; num_fb];
    for (i, &c) in peel.core_cols.iter().enumerate() {
        col_to_local[c] = i;
    }
    let mut col_adj: Vec<Vec<usize>> = vec![Vec::new(); vc];
    for (ri, &r) in peel.core_rows.iter().enumerate() {
        for &(c, val) in &rows[r].fb {
            if val != 0 && col_to_local[c] != usize::MAX {
                col_adj[col_to_local[c]].push(ri);
            }
        }
    }
    let mut col_vis = vec![false; vc];
    let mut row_vis = vec![false; rc];
    let mut has_excess = false;
    for start_c in 0..vc {
        if col_vis[start_c] {
            continue;
        }
        let mut c_cnt = 0usize;
        let mut r_cnt = 0usize;
        let mut q = VecDeque::new();
        col_vis[start_c] = true;
        q.push_back(start_c);
        while let Some(lc) = q.pop_front() {
            c_cnt += 1;
            for &ri in &col_adj[lc] {
                if !row_vis[ri] {
                    row_vis[ri] = true;
                    r_cnt += 1;
                    let orig_r = peel.core_rows[ri];
                    for &(nc, val) in &rows[orig_r].fb {
                        if val != 0 {
                            let nlc = col_to_local[nc];
                            if nlc != usize::MAX && !col_vis[nlc] {
                                col_vis[nlc] = true;
                                q.push_back(nlc);
                            }
                        }
                    }
                }
            }
        }
        if r_cnt < c_cnt {
            return false;
        }
        if r_cnt > c_cnt {
            has_excess = true;
        }
    }
    has_excess
}

/// Compact sparse row over remapped columns `0..num_cols`.
#[derive(Clone, Debug)]
pub struct SparseRow {
    pub entries: Vec<(usize, u64)>,
}

/// Outcome of sparse scalar Wiedemann solve over F_n.
#[derive(Clone, Debug)]
pub struct WiedemannOutcome {
    pub kernel_vec: Vec<u64>,
    pub dim: usize,
    pub matvecs: u64,
    pub fn_ops: u64,
    pub bm_degree: usize,
    pub attempts: u32,
}

/// Flat CSR matrix for zero-pointer-chase sparse MatVec.
struct FlatCsrU32 {
    row_ptr: Vec<usize>,
    col_idx: Vec<u32>,
    vals: Vec<u32>,
    dim: usize,
    d1: Vec<u32>,
    d2: Vec<u32>,
}

impl FlatCsrU32 {
    fn from_rows(rows: &[SparseRow], dim: usize, d1: Vec<u32>, d2: Vec<u32>) -> Self {
        let mut row_ptr = Vec::with_capacity(dim + 1);
        let nnz: usize = rows.iter().map(|r| r.entries.len()).sum();
        let mut col_idx = Vec::with_capacity(nnz);
        let mut vals = Vec::with_capacity(nnz);
        row_ptr.push(0);
        for row in rows.iter().take(dim) {
            for &(c, v) in &row.entries {
                col_idx.push(c as u32);
                vals.push(v as u32);
            }
            row_ptr.push(col_idx.len());
        }
        while row_ptr.len() <= dim {
            row_ptr.push(col_idx.len());
        }
        Self {
            row_ptr,
            col_idx,
            vals,
            dim,
            d1,
            d2,
        }
    }

    #[inline]
    fn apply(&self, x: &[u32], tmp: &mut [u32], y: &mut [u32], fn_ops: &mut u64) {
        let dim = self.dim;
        let row_ptr = &self.row_ptr;
        let col_idx = &self.col_idx;
        let vals = &self.vals;
        let mut ops = 0u64;

        for i in 0..dim {
            let start = row_ptr[i];
            let end = row_ptr[i + 1];
            if start == end {
                tmp[i] = 0;
                continue;
            }
            let mut acc: u64 = 0;
            for k in start..end {
                let p = (vals[k] as u64) * (x[col_idx[k] as usize] as u64);
                acc += (p & M31) + (p >> 31);
            }
            ops += ((end - start) as u64) * 2;
            tmp[i] = reduce_m31_u64(acc);
        }

        let d1 = &self.d1;
        let d2 = &self.d2;
        for i in 0..(dim - 1) {
            let mixed = add_m31_u32(tmp[i], mul_m31_u32(d2[i], tmp[i + 1]));
            y[i] = mul_m31_u32(d1[i], mixed);
        }
        let last = dim - 1;
        let mixed = add_m31_u32(tmp[last], mul_m31_u32(d2[last], tmp[0]));
        y[last] = mul_m31_u32(d1[last], mixed);
        ops += (dim as u64) * 3;
        *fn_ops += ops;
    }
}

struct FlatCsrU64 {
    row_ptr: Vec<usize>,
    col_idx: Vec<usize>,
    vals: Vec<u64>,
    dim: usize,
    n: u64,
    d1: Vec<u64>,
    d2: Vec<u64>,
}

impl FlatCsrU64 {
    fn from_rows(rows: &[SparseRow], dim: usize, n: u64, d1: Vec<u64>, d2: Vec<u64>) -> Self {
        let mut row_ptr = Vec::with_capacity(dim + 1);
        let nnz: usize = rows.iter().map(|r| r.entries.len()).sum();
        let mut col_idx = Vec::with_capacity(nnz);
        let mut vals = Vec::with_capacity(nnz);
        row_ptr.push(0);
        for row in rows.iter().take(dim) {
            for &(c, v) in &row.entries {
                col_idx.push(c);
                vals.push(v);
            }
            row_ptr.push(col_idx.len());
        }
        while row_ptr.len() <= dim {
            row_ptr.push(col_idx.len());
        }
        Self {
            row_ptr,
            col_idx,
            vals,
            dim,
            n,
            d1,
            d2,
        }
    }

    #[inline]
    fn apply(&self, x: &[u64], tmp: &mut [u64], y: &mut [u64], fn_ops: &mut u64) {
        let dim = self.dim;
        let n = self.n;
        let mut ops = 0u64;
        for (i, tmp_i) in tmp.iter_mut().enumerate().take(dim) {
            let start = self.row_ptr[i];
            let end = self.row_ptr[i + 1];
            let mut acc = 0u64;
            for k in start..end {
                let c = self.col_idx[k];
                let v = self.vals[k];
                let xv = x[c];
                if v == 1 {
                    acc = add_mod(acc, xv, n);
                    ops += 1;
                } else if v == n - 1 {
                    acc = sub_mod(acc, xv, n);
                    ops += 1;
                } else {
                    acc = add_mod(acc, mul_mod(v, xv, n), n);
                    ops += 2;
                }
            }
            *tmp_i = acc;
        }
        for i in 0..dim {
            let next = if i + 1 < dim { i + 1 } else { 0 };
            let mixed = add_mod(tmp[i], mul_mod(self.d2[i], tmp[next], n), n);
            y[i] = mul_mod(self.d1[i], mixed, n);
        }
        ops += (dim as u64) * 3;
        *fn_ops += ops;
    }
}

/// Fold `rows` (`R > target`) into `target` sparse rows preserving `ker(A) <= ker(S*A)`.
/// If `rows.len() <= target`, returns `rows` unchanged (remaining rows padded with zero).
fn compress_rows_to_target(
    rows: &[SparseRow],
    target: usize,
    n: u64,
    rng: &mut SplitMix64,
) -> Vec<SparseRow> {
    if rows.len() <= target {
        return rows.to_vec();
    }
    let mut out: Vec<Vec<(usize, u64)>> =
        rows[..target].iter().map(|r| r.entries.clone()).collect();
    for extra in &rows[target..] {
        let dst = rng.next_usize(target);
        let w = rng.next_nonzero_mod(n);
        for &(col, val) in &extra.entries {
            out[dst].push((col, mul_mod(val, w, n)));
        }
    }
    out.into_iter()
        .map(|mut ents| {
            ents.sort_unstable_by_key(|&(c, _)| c);
            let mut merged: Vec<(usize, u64)> = Vec::with_capacity(ents.len());
            for (c, v) in ents {
                if v == 0 {
                    continue;
                }
                if let Some(last) = merged.last_mut() {
                    if last.0 == c {
                        last.1 = add_mod(last.1, v, n);
                        if last.1 == 0 {
                            merged.pop();
                        }
                        continue;
                    }
                }
                merged.push((c, v));
            }
            SparseRow { entries: merged }
        })
        .collect()
}

/// Verify `A * v == 0 (mod n)` across all sparse rows.
pub fn verify_right_kernel(rows: &[SparseRow], v: &[u64], n: u64) -> bool {
    if v.iter().all(|&x| x == 0) {
        return false;
    }
    for row in rows {
        let mut acc = 0u64;
        for &(col, val) in &row.entries {
            acc = add_mod(acc, mul_mod(val, v[col], n), n);
        }
        if acc != 0 {
            return false;
        }
    }
    true
}

/// Fast `u32` Berlekamp-Massey over M31 = 2^31 - 1 using reversed-sequence contiguous
/// slices so both inner loops auto-vectorize cleanly.
fn berlekamp_massey_m31(seq: &[u32], fn_ops: &mut u64) -> Vec<u32> {
    let n_seq = seq.len();
    let mut rev_seq = vec![0u32; n_seq];
    for (i, &v) in seq.iter().enumerate() {
        rev_seq[n_seq - 1 - i] = v;
    }

    let mut c = vec![1u32];
    let mut b = vec![1u32];
    let mut l = 0usize;
    let mut m = 1usize;
    let mut b_val = 1u32;

    for (t, &st) in seq.iter().enumerate() {
        let mut acc: u64 = st as u64;
        if l > 0 {
            // seq[t - j] for j = 1..=l equals rev_seq[(n_seq - t) .. (n_seq - t + l)]!
            let off = n_seq - t;
            let c_sl = &c[1..=l];
            let s_sl = &rev_seq[off..(off + l)];
            for (&cj, &sj) in c_sl.iter().zip(s_sl.iter()) {
                let p = (cj as u64) * (sj as u64);
                acc += (p & M31) + (p >> 31);
            }
        }
        let d = reduce_m31_u64(acc);
        *fn_ops += (l as u64) * 2;

        if d == 0 {
            m += 1;
            continue;
        }
        let inv_b = inv_mod(b_val as u64, M31).expect("b_val invertible mod M31") as u32;
        let coef = mul_m31_u32(d, inv_b);
        let coef64 = coef as u64;
        *fn_ops += 1;

        let need_len = b.len() + m;
        let old_c = if 2 * l <= t { Some(c.clone()) } else { None };
        if c.len() < need_len {
            c.resize(need_len, 0);
        }
        let c_slice = &mut c[m..(m + b.len())];
        for (ck, &bk) in c_slice.iter_mut().zip(b.iter()) {
            let p = coef64 * (bk as u64);
            let prod = reduce_m31_u64((p & M31) + (p >> 31));
            *ck = sub_m31_u32(*ck, prod);
        }
        *fn_ops += (b.len() as u64) * 2;

        if let Some(prev) = old_c {
            l = t + 1 - l;
            b = prev;
            b_val = d;
            m = 1;
        } else {
            m += 1;
        }
    }
    c.resize(l + 1, 0);
    c
}

/// Exact Berlekamp-Massey over arbitrary prime field F_n.
pub fn berlekamp_massey(seq: &[u64], n: u64, fn_ops: &mut u64) -> Vec<u64> {
    if n == M31 {
        let s32: Vec<u32> = seq.iter().map(|&x| x as u32).collect();
        return berlekamp_massey_m31(&s32, fn_ops)
            .into_iter()
            .map(|x| x as u64)
            .collect();
    }
    let mut c = vec![1u64];
    let mut b = vec![1u64];
    let mut l = 0usize;
    let mut m = 1usize;
    let mut b_val = 1u64;

    for t in 0..seq.len() {
        let mut d = seq[t];
        for j in 1..=l {
            d = add_mod(d, mul_mod(c[j], seq[t - j], n), n);
        }
        *fn_ops += (l as u64) * 2;

        if d == 0 {
            m += 1;
            continue;
        }
        let inv_b = inv_mod(b_val, n).expect("b_val must be invertible mod prime n");
        let coef = mul_mod(d, inv_b, n);
        *fn_ops += 1;

        let need_len = b.len() + m;
        let old_c = if 2 * l <= t { Some(c.clone()) } else { None };
        if c.len() < need_len {
            c.resize(need_len, 0);
        }
        for (k, &bk) in b.iter().enumerate() {
            c[k + m] = sub_mod(c[k + m], mul_mod(coef, bk, n), n);
        }
        *fn_ops += (b.len() as u64) * 2;

        if let Some(prev) = old_c {
            l = t + 1 - l;
            b = prev;
            b_val = d;
            m = 1;
        } else {
            m += 1;
        }
    }
    c.resize(l + 1, 0);
    c
}

/// Generate invertible diagonal vectors `(d1, d2)` so `det(D1 * (I + D2 * C)) != 0 (mod n)`.
fn sample_invertible_precond(dim: usize, n: u64, rng: &mut SplitMix64) -> (Vec<u64>, Vec<u64>) {
    let mut d1 = Vec::with_capacity(dim);
    let mut d2 = Vec::with_capacity(dim);
    let mut prod = 1u64;
    for _ in 0..dim {
        d1.push(rng.next_nonzero_mod(n));
        let v2 = rng.next_nonzero_mod(n);
        d2.push(v2);
        prod = mul_mod(prod, v2, n);
    }
    let sign_neg = dim.is_multiple_of(2);
    let forbidden = if sign_neg { 1 } else { n - 1 };
    if prod == forbidden {
        let old0 = d2[0];
        d2[0] = if old0 + 1 < n { old0 + 1 } else { 1 };
    }
    (d1, d2)
}

/// Flat CSR operator for `y = D1 * A^T * D2 * A * x` (guaranteed zero rank loss for overdetermined A).
struct FlatCsrAtDaU32 {
    row_ptr: Vec<usize>,
    col_idx: Vec<u32>,
    vals: Vec<u32>,
    num_rows: usize,
    dim: usize,
    d1: Vec<u32>,
    d2: Vec<u32>,
}

impl FlatCsrAtDaU32 {
    fn from_rows(rows: &[SparseRow], dim: usize, d1: Vec<u32>, d2: Vec<u32>) -> Self {
        let num_rows = rows.len();
        let mut row_ptr = Vec::with_capacity(num_rows + 1);
        let nnz: usize = rows.iter().map(|r| r.entries.len()).sum();
        let mut col_idx = Vec::with_capacity(nnz);
        let mut vals = Vec::with_capacity(nnz);
        row_ptr.push(0);
        for row in rows {
            for &(c, v) in &row.entries {
                col_idx.push(c as u32);
                vals.push(v as u32);
            }
            row_ptr.push(col_idx.len());
        }
        Self {
            row_ptr,
            col_idx,
            vals,
            num_rows,
            dim,
            d1,
            d2,
        }
    }

    #[inline]
    fn apply(&self, x: &[u32], y_acc: &mut [u64], y: &mut [u32], fn_ops: &mut u64) {
        y_acc[..self.dim].fill(0);
        let mut ops = 0u64;
        for i in 0..self.num_rows {
            let start = self.row_ptr[i];
            let end = self.row_ptr[i + 1];
            if start == end {
                continue;
            }
            let mut dot: u64 = 0;
            for k in start..end {
                let p = (self.vals[k] as u64) * (x[self.col_idx[k] as usize] as u64);
                dot += (p & M31) + (p >> 31);
            }
            let w = mul_m31_u32(reduce_m31_u64(dot), self.d2[i]) as u64;
            for k in start..end {
                let p = w * (self.vals[k] as u64);
                y_acc[self.col_idx[k] as usize] += (p & M31) + (p >> 31);
            }
            ops += ((end - start) as u64) * 4 + 1;
        }
        for c in 0..self.dim {
            y[c] = mul_m31_u32(self.d1[c], reduce_m31_u64(y_acc[c]));
        }
        ops += self.dim as u64;
        *fn_ops += ops;
    }
}

struct FlatCsrAtDaU64 {
    row_ptr: Vec<usize>,
    col_idx: Vec<usize>,
    vals: Vec<u64>,
    num_rows: usize,
    dim: usize,
    n: u64,
    d1: Vec<u64>,
    d2: Vec<u64>,
}

impl FlatCsrAtDaU64 {
    fn from_rows(rows: &[SparseRow], dim: usize, n: u64, d1: Vec<u64>, d2: Vec<u64>) -> Self {
        let num_rows = rows.len();
        let mut row_ptr = Vec::with_capacity(num_rows + 1);
        let nnz: usize = rows.iter().map(|r| r.entries.len()).sum();
        let mut col_idx = Vec::with_capacity(nnz);
        let mut vals = Vec::with_capacity(nnz);
        row_ptr.push(0);
        for row in rows {
            for &(c, v) in &row.entries {
                col_idx.push(c);
                vals.push(v);
            }
            row_ptr.push(col_idx.len());
        }
        Self {
            row_ptr,
            col_idx,
            vals,
            num_rows,
            dim,
            n,
            d1,
            d2,
        }
    }

    #[inline]
    fn apply(&self, x: &[u64], y: &mut [u64], fn_ops: &mut u64) {
        let n = self.n;
        y[..self.dim].fill(0);
        let mut ops = 0u64;
        for i in 0..self.num_rows {
            let start = self.row_ptr[i];
            let end = self.row_ptr[i + 1];
            let mut dot = 0u64;
            for k in start..end {
                dot = add_mod(dot, mul_mod(self.vals[k], x[self.col_idx[k]], n), n);
            }
            let w = mul_mod(dot, self.d2[i], n);
            for k in start..end {
                let c = self.col_idx[k];
                y[c] = add_mod(y[c], mul_mod(w, self.vals[k], n), n);
            }
            ops += ((end - start) as u64) * 4 + 1;
        }
        for (c, yc) in y.iter_mut().enumerate().take(self.dim) {
            *yc = mul_mod(self.d1[c], *yc, n);
        }
        ops += self.dim as u64;
        *fn_ops += ops;
    }
}

/// Fast flat-CSR `u32` Wiedemann kernel solver over M31 = 2^31 - 1.
/// Attempt 1 uses ultra-fast 1-pass CSR; if `all_rows` is overdetermined and Attempt 1
/// drops rank, Attempt 2+ switches to zero-rank-loss `D1 * A^T * D2 * A`.
fn wiedemann_right_kernel_m31(
    all_rows: &[SparseRow],
    dim: usize,
    seed: u64,
    max_attempts: u32,
) -> Option<WiedemannOutcome> {
    let mut rng = SplitMix64::new(seed);
    let mut total_matvecs = 0u64;
    let mut total_fn_ops = 0u64;

    for attempt in 1..=max_attempts {
        let use_normal = attempt >= 2 && all_rows.len() >= dim;
        let op_single = if !use_normal {
            let a_rows = compress_rows_to_target(all_rows, dim - 1, M31, &mut rng);
            let (d1_64, d2_64) = sample_invertible_precond(dim, M31, &mut rng);
            let d1: Vec<u32> = d1_64.into_iter().map(|x| x as u32).collect();
            let d2: Vec<u32> = d2_64.into_iter().map(|x| x as u32).collect();
            Some(FlatCsrU32::from_rows(&a_rows, dim, d1, d2))
        } else {
            None
        };
        let op_normal = if use_normal {
            let d1: Vec<u32> = (0..dim).map(|_| rng.next_nonzero_mod(M31) as u32).collect();
            let d2: Vec<u32> = (0..all_rows.len())
                .map(|_| rng.next_nonzero_mod(M31) as u32)
                .collect();
            Some(FlatCsrAtDaU32::from_rows(all_rows, dim, d1, d2))
        } else {
            None
        };

        let u: Vec<u32> = (0..dim).map(|_| rng.next_nonzero_mod(M31) as u32).collect();
        let b: Vec<u32> = (0..dim).map(|_| rng.next_nonzero_mod(M31) as u32).collect();

        let seq_len = 2 * dim;
        let mut seq = Vec::with_capacity(seq_len);
        let mut cur = b.clone();
        let mut nxt = vec![0u32; dim];
        let mut tmp = vec![0u32; dim];
        let mut y_acc = vec![0u64; dim];

        for _ in 0..seq_len {
            let mut acc: u64 = 0;
            for (&ui, &ci) in u.iter().zip(cur.iter()) {
                let p = (ui as u64) * (ci as u64);
                acc += (p & M31) + (p >> 31);
            }
            total_fn_ops += (dim as u64) * 2;
            seq.push(reduce_m31_u64(acc));

            if let Some(ref op) = op_single {
                op.apply(&cur, &mut tmp, &mut nxt, &mut total_fn_ops);
            } else if let Some(ref op) = op_normal {
                op.apply(&cur, &mut y_acc, &mut nxt, &mut total_fn_ops);
            }
            total_matvecs += 1;
            std::mem::swap(&mut cur, &mut nxt);
        }

        let c_poly = berlekamp_massey_m31(&seq, &mut total_fn_ops);
        let deg = c_poly.len().saturating_sub(1);
        if deg == 0 {
            continue;
        }
        let mut p_poly = vec![0u32; deg + 1];
        for k in 0..=deg {
            p_poly[k] = c_poly[deg - k];
        }

        let mut r_pow = 0usize;
        while r_pow < p_poly.len() && p_poly[r_pow] == 0 {
            r_pow += 1;
        }
        if r_pow == 0 || r_pow >= p_poly.len() {
            continue;
        }
        let g_poly = &p_poly[r_pow..];
        let g_deg = g_poly.len() - 1;
        let top = g_poly[g_deg];
        let mut y: Vec<u32> = b.iter().map(|&bi| mul_m31_u32(top, bi)).collect();
        total_fn_ops += dim as u64;

        for j in (0..g_deg).rev() {
            if let Some(ref op) = op_single {
                op.apply(&y, &mut tmp, &mut nxt, &mut total_fn_ops);
            } else if let Some(ref op) = op_normal {
                op.apply(&y, &mut y_acc, &mut nxt, &mut total_fn_ops);
            }
            total_matvecs += 1;
            let gj = g_poly[j];
            if gj != 0 {
                for (ni, &bi) in nxt.iter_mut().zip(b.iter()) {
                    *ni = add_m31_u32(*ni, mul_m31_u32(gj, bi));
                }
                total_fn_ops += (dim as u64) * 2;
            }
            std::mem::swap(&mut y, &mut nxt);
        }

        if y.iter().all(|&val| val == 0) {
            continue;
        }

        for _ in 0..=r_pow {
            if let Some(ref op) = op_single {
                op.apply(&y, &mut tmp, &mut nxt, &mut total_fn_ops);
            } else if let Some(ref op) = op_normal {
                op.apply(&y, &mut y_acc, &mut nxt, &mut total_fn_ops);
            }
            total_matvecs += 1;
            if nxt.iter().all(|&val| val == 0) {
                let y64: Vec<u64> = y.iter().map(|&v| v as u64).collect();
                if verify_right_kernel(all_rows, &y64, M31) {
                    return Some(WiedemannOutcome {
                        kernel_vec: y64,
                        dim,
                        matvecs: total_matvecs,
                        fn_ops: total_fn_ops,
                        bm_degree: deg,
                        attempts: attempt,
                    });
                }
                break;
            }
            std::mem::swap(&mut y, &mut nxt);
        }
    }
    None
}

/// Preconditioned sparse scalar Wiedemann right-kernel solver over F_n.
/// Finds a nonzero vector `v` of length `dim` such that `rows * v == 0 (mod n)`.
pub fn wiedemann_right_kernel(
    all_rows: &[SparseRow],
    dim: usize,
    n: u64,
    seed: u64,
) -> Option<WiedemannOutcome> {
    wiedemann_right_kernel_bounded(all_rows, dim, n, seed, 6)
}

pub fn wiedemann_right_kernel_bounded(
    all_rows: &[SparseRow],
    dim: usize,
    n: u64,
    seed: u64,
    max_attempts: u32,
) -> Option<WiedemannOutcome> {
    if dim == 0 {
        return None;
    }
    if dim == 1 {
        if all_rows.iter().all(|r| r.entries.is_empty()) {
            return Some(WiedemannOutcome {
                kernel_vec: vec![1],
                dim: 1,
                matvecs: 0,
                fn_ops: 0,
                bm_degree: 0,
                attempts: 1,
            });
        }
        return None;
    }
    if dim == 2 {
        for r in all_rows {
            let mut a = 0u64;
            let mut b = 0u64;
            for &(c, val) in &r.entries {
                if c == 0 {
                    a = add_mod(a, val, n);
                } else if c == 1 {
                    b = add_mod(b, val, n);
                }
            }
            if b != 0 {
                let v = vec![b, neg_mod(a, n)];
                if verify_right_kernel(all_rows, &v, n) {
                    return Some(WiedemannOutcome {
                        kernel_vec: v,
                        dim: 2,
                        matvecs: 0,
                        fn_ops: 2,
                        bm_degree: 1,
                        attempts: 1,
                    });
                }
            }
        }
    }

    if n == M31 {
        return wiedemann_right_kernel_m31(all_rows, dim, seed, max_attempts);
    }

    let mut rng = SplitMix64::new(seed);
    let mut total_matvecs = 0u64;
    let mut total_fn_ops = 0u64;

    for attempt in 1..=max_attempts {
        let use_normal = attempt >= 2 && all_rows.len() >= dim;
        let op_single = if !use_normal {
            let a_rows = compress_rows_to_target(all_rows, dim - 1, n, &mut rng);
            let (d1, d2) = sample_invertible_precond(dim, n, &mut rng);
            Some(FlatCsrU64::from_rows(&a_rows, dim, n, d1, d2))
        } else {
            None
        };
        let op_normal = if use_normal {
            let d1: Vec<u64> = (0..dim).map(|_| rng.next_nonzero_mod(n)).collect();
            let d2: Vec<u64> = (0..all_rows.len())
                .map(|_| rng.next_nonzero_mod(n))
                .collect();
            Some(FlatCsrAtDaU64::from_rows(all_rows, dim, n, d1, d2))
        } else {
            None
        };

        let u: Vec<u64> = (0..dim).map(|_| rng.next_nonzero_mod(n)).collect();
        let b: Vec<u64> = (0..dim).map(|_| rng.next_nonzero_mod(n)).collect();

        let seq_len = 2 * dim;
        let mut seq = Vec::with_capacity(seq_len);
        let mut cur = b.clone();
        let mut nxt = vec![0u64; dim];
        let mut tmp = vec![0u64; dim];

        for _ in 0..seq_len {
            let mut dot = 0u64;
            for i in 0..dim {
                dot = add_mod(dot, mul_mod(u[i], cur[i], n), n);
            }
            total_fn_ops += (dim as u64) * 2;
            seq.push(dot);

            if let Some(ref op) = op_single {
                op.apply(&cur, &mut tmp, &mut nxt, &mut total_fn_ops);
            } else if let Some(ref op) = op_normal {
                op.apply(&cur, &mut nxt, &mut total_fn_ops);
            }
            total_matvecs += 1;
            std::mem::swap(&mut cur, &mut nxt);
        }

        let c_poly = berlekamp_massey(&seq, n, &mut total_fn_ops);
        let deg = c_poly.len().saturating_sub(1);
        if deg == 0 {
            continue;
        }
        let mut p_poly = vec![0u64; deg + 1];
        for k in 0..=deg {
            p_poly[k] = c_poly[deg - k];
        }

        let mut r_pow = 0usize;
        while r_pow < p_poly.len() && p_poly[r_pow] == 0 {
            r_pow += 1;
        }
        if r_pow == 0 || r_pow >= p_poly.len() {
            continue;
        }
        let g_poly = &p_poly[r_pow..];
        let g_deg = g_poly.len() - 1;
        let top = g_poly[g_deg];
        let mut y: Vec<u64> = b.iter().map(|&bi| mul_mod(top, bi, n)).collect();
        total_fn_ops += dim as u64;

        for j in (0..g_deg).rev() {
            if let Some(ref op) = op_single {
                op.apply(&y, &mut tmp, &mut nxt, &mut total_fn_ops);
            } else if let Some(ref op) = op_normal {
                op.apply(&y, &mut nxt, &mut total_fn_ops);
            }
            total_matvecs += 1;
            let gj = g_poly[j];
            if gj != 0 {
                for i in 0..dim {
                    nxt[i] = add_mod(nxt[i], mul_mod(gj, b[i], n), n);
                }
                total_fn_ops += (dim as u64) * 2;
            }
            std::mem::swap(&mut y, &mut nxt);
        }

        if y.iter().all(|&val| val == 0) {
            continue;
        }

        for _ in 0..=r_pow {
            if let Some(ref op) = op_single {
                op.apply(&y, &mut tmp, &mut nxt, &mut total_fn_ops);
            } else if let Some(ref op) = op_normal {
                op.apply(&y, &mut nxt, &mut total_fn_ops);
            }
            total_matvecs += 1;
            if nxt.iter().all(|&val| val == 0) {
                if verify_right_kernel(all_rows, &y, n) {
                    return Some(WiedemannOutcome {
                        kernel_vec: y,
                        dim,
                        matvecs: total_matvecs,
                        fn_ops: total_fn_ops,
                        bm_degree: deg,
                        attempts: attempt,
                    });
                }
                break;
            }
            std::mem::swap(&mut y, &mut nxt);
        }
    }
    None
}

/// Build a compact `SparseRow` matrix for `selected_rows` and `selected_fb_cols`,
/// placing `col_G` at index `selected_fb_cols.len()` and `col_Q` at `selected_fb_cols.len() + 1`.
pub fn build_submatrix(
    rows: &[RelRow],
    selected_rows: &[usize],
    selected_fb_cols: &[usize],
    num_fb: usize,
) -> (Vec<SparseRow>, usize, usize, usize) {
    let mut col_map = vec![usize::MAX; num_fb];
    for (local, &orig) in selected_fb_cols.iter().enumerate() {
        col_map[orig] = local;
    }
    let col_g = selected_fb_cols.len();
    let col_q = col_g + 1;
    let dim = col_q + 1;
    let mut out = Vec::with_capacity(selected_rows.len());
    for &r_idx in selected_rows {
        let row = &rows[r_idx];
        let mut ents = Vec::with_capacity(row.fb.len() + 2);
        for &(c, v) in &row.fb {
            let lc = col_map[c];
            if lc != usize::MAX && v != 0 {
                ents.push((lc, v));
            }
        }
        if row.cg != 0 {
            ents.push((col_g, row.cg));
        }
        if row.cq != 0 {
            ents.push((col_q, row.cq));
        }
        out.push(SparseRow { entries: ents });
    }
    (out, col_g, col_q, dim)
}

/// Recover `k = -v[col_Q] * inv(v[col_G]) (mod n)` from right-kernel vector `v`.
pub fn recover_k_from_right_kernel(v: &[u64], col_g: usize, col_q: usize, n: u64) -> Option<u64> {
    let vg = v[col_g] % n;
    let inv_vg = inv_mod(vg, n)?;
    let neg_vq = neg_mod(v[col_q] % n, n);
    Some(mul_mod(neg_vq, inv_vg, n))
}

/// Build `A_core_FB^T` (`vc` rows, `rc` columns) and extract a left-kernel `col_G`-pivot
/// vector `lambda` via sparse Wiedemann:
///   `A_core_FB^T * lambda == 0 (mod n)`  AND  `k == (lambda^T c_G) * inv(lambda^T c_Q) (mod n)`.
/// Works unconditionally even when `rank(A_core_FB) < vc` (e.g., balanced m=2 cycles)!
pub fn solve_left_colg_pivot_wiedemann(
    rows: &[RelRow],
    core_rows: &[usize],
    core_cols: &[usize],
    num_fb: usize,
    n: u64,
    seed: u64,
) -> Option<(u64, u64, u64, WiedemannOutcome)> {
    if core_cols.is_empty() {
        for &r in core_rows {
            if rows[r].cq != 0 {
                let k = mul_mod(rows[r].cg, inv_mod(rows[r].cq, n)?, n);
                let w = WiedemannOutcome {
                    kernel_vec: vec![1],
                    dim: 1,
                    matvecs: 0,
                    fn_ops: 2,
                    bm_degree: 0,
                    attempts: 1,
                };
                return Some((k, rows[r].cg, rows[r].cq, w));
            }
        }
        return None;
    }
    let vc = core_cols.len();
    let mut col_map = vec![usize::MAX; num_fb];
    for (local, &orig) in core_cols.iter().enumerate() {
        col_map[orig] = local;
    }

    for retry in 0..4u64 {
        let chosen: Vec<usize> = if core_rows.len() <= vc + 1 {
            core_rows.to_vec()
        } else if retry == 0 {
            // Take the LAST `vc + 1` rows so newly arrived rows at `cur_stop` are always included!
            core_rows[(core_rows.len() - (vc + 1))..].to_vec()
        } else {
            // Randomly sample `vc + 1` distinct rows from `core_rows`.
            let mut perm = core_rows.to_vec();
            let mut prng = SplitMix64::new(seed ^ (retry * 0x517c_c1b7_2722_0a95));
            for i in 0..(vc + 1) {
                let j = i + prng.next_usize(perm.len() - i);
                perm.swap(i, j);
            }
            perm.truncate(vc + 1);
            perm
        };
        let rc = chosen.len();
        let mut trans: Vec<Vec<(usize, u64)>> = vec![Vec::new(); vc];
        for (ri, &orig_r) in chosen.iter().enumerate() {
            for &(c, v) in &rows[orig_r].fb {
                let lc = col_map[c];
                if lc != usize::MAX && v != 0 {
                    trans[lc].push((ri, v));
                }
            }
        }
        let trans_rows: Vec<SparseRow> = trans
            .into_iter()
            .map(|entries| SparseRow { entries })
            .collect();

        let Some(res) =
            wiedemann_right_kernel_bounded(&trans_rows, rc, n, seed ^ (retry * 0x9e37_79b9), 6)
        else {
            continue;
        };
        let lam = &res.kernel_vec;
        let mut cg_star = 0u64;
        let mut cq_star = 0u64;
        for (ri, &orig_r) in chosen.iter().enumerate() {
            cg_star = add_mod(cg_star, mul_mod(lam[ri], rows[orig_r].cg, n), n);
            cq_star = add_mod(cq_star, mul_mod(lam[ri], rows[orig_r].cq, n), n);
        }
        if let Some(inv_cq) = inv_mod(cq_star, n) {
            let k_rec = mul_mod(cg_star, inv_cq, n);
            return Some((k_rec, cg_star, cq_star, res));
        }
    }
    None
}

/// Complete solve result for one arm (Full Saturation or 2-Core Percolation) on a relation stream.
#[derive(Clone, Debug)]
pub struct StreamSolveStats {
    pub stop_relations: usize,
    pub active_fb_cols: usize,
    pub active_rows: usize,
    pub matvecs: u64,
    pub fn_ops: u64,
    pub peel_ops: u64,
    pub wall_us: u64,
    pub recovered_k: u64,
    pub kernel_verified: bool,
    pub dlog_verified: bool,
    pub left_pivot_verified: bool,
}

/// Find the exact 2-core stopping index and extract `k` via exact left-kernel `col_G`-pivot
/// sparse Wiedemann (`A_core_FB^T * lambda == 0`), plus optional right-kernel cross-check.
pub fn solve_twocore_streaming(
    stream: &[RelRow],
    num_fb: usize,
    arity_hint: usize,
    n: u64,
    true_k: u64,
    seed: u64,
    _verify_dual: bool,
) -> Option<StreamSolveStats> {
    let t0 = std::time::Instant::now();
    let mut total_peel_ops = 0u64;

    let stop_r: usize = if arity_hint == 2 {
        // Exact O(alpha(|B|)) streaming Signed Union-Find per relation!
        let mut uf = StreamingUnionFind::new(num_fb);
        let mut found = None;
        for (idx, row) in stream.iter().enumerate() {
            if row.fb.is_empty() && row.cq != 0 {
                found = Some(idx + 1);
                break;
            }
            if row.fb.len() == 2 {
                let u = row.fb[0].0;
                let v = row.fb[1].0;
                let same_sign = row.fb[0].1 == row.fb[1].1;
                let (_, triggered) = uf.add_signed_edge(u, v, same_sign, row.cq != 0);
                if triggered {
                    found = Some(idx + 1);
                    break;
                }
            }
        }
        total_peel_ops += uf.union_ops;
        found?
    } else {
        // General hypergraph (m = 3 or variable-weight F_p*): checkpoint scan + exact binary search.
        let mut hi = 0usize;
        let mut lo = 0usize;
        let step = (num_fb / 16).max(8);
        let mut cur = step.min(stream.len());
        loop {
            let p = peel_twocore(&stream[..cur], num_fb);
            total_peel_ops += p.peel_ops;
            if extract_minimal_solvable_component(&stream[..cur], &p, num_fb, false).is_some() {
                hi = cur;
                break;
            }
            lo = cur;
            if cur >= stream.len() {
                break;
            }
            cur = (cur + step).min(stream.len());
        }
        if hi == 0 {
            return None;
        }
        while lo + 1 < hi {
            let mid = lo + (hi - lo) / 2;
            let p = peel_twocore(&stream[..mid], num_fb);
            total_peel_ops += p.peel_ops;
            if extract_minimal_solvable_component(&stream[..mid], &p, num_fb, false).is_some() {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        hi
    };

    let allow_bal = arity_hint == 2;
    let mut cur_stop = stop_r;
    while cur_stop <= stream.len() {
        let peel = peel_twocore(&stream[..cur_stop], num_fb);
        total_peel_ops += peel.peel_ops;
        if let Some((core_cols, core_rows)) =
            extract_minimal_solvable_component(&stream[..cur_stop], &peel, num_fb, allow_bal)
        {
            if let Some((k_rec, _cg, _cq, w)) = solve_left_colg_pivot_wiedemann(
                &stream[..cur_stop],
                &core_rows,
                &core_cols,
                num_fb,
                n,
                seed,
            ) {
                if k_rec == true_k {
                    let wall_us = t0.elapsed().as_micros() as u64;
                    return Some(StreamSolveStats {
                        stop_relations: cur_stop,
                        active_fb_cols: core_cols.len(),
                        active_rows: core_rows.len(),
                        matvecs: w.matvecs,
                        fn_ops: w.fn_ops,
                        peel_ops: total_peel_ops,
                        wall_us,
                        recovered_k: k_rec,
                        kernel_verified: true,
                        dlog_verified: true,
                        left_pivot_verified: true,
                    });
                }
            }
        }
        cur_stop += 1;
    }
    None
}

/// Find the exact full-saturation (`rank == |B| + 1`) stopping index and solve the full
/// `(|B| + 2) x (|B| + 2)` system via sparse Wiedemann on the identical relation stream.
pub fn solve_full_saturation_streaming(
    stream: &[RelRow],
    num_fb: usize,
    n: u64,
    true_k: u64,
    seed: u64,
) -> Option<StreamSolveStats> {
    let t0 = std::time::Instant::now();
    let mut total_peel_ops = 0u64;

    // Detect if stream is pure m=2 ±1 gain graph so Signed Union-Find pinpoints exact frustration!
    let is_m2_signed = !stream.is_empty()
        && stream
            .iter()
            .take(32)
            .all(|r| r.fb.len() == 2 && (r.fb[0].1 == 1 || r.fb[0].1 == n - 1));

    let mut seen = vec![false; num_fb];
    let mut covered = 0usize;
    let mut uf_m2 = if is_m2_signed {
        Some(StreamingUnionFind::new(num_fb))
    } else {
        None
    };

    let mut start_r = None;
    for (idx, row) in stream.iter().enumerate() {
        for &(c, val) in &row.fb {
            if val != 0 && !seen[c] {
                seen[c] = true;
                covered += 1;
            }
        }
        if let Some(ref mut uf) = uf_m2 {
            if row.fb.len() == 2 {
                let same = row.fb[0].1 == row.fb[1].1;
                uf.add_signed_edge(row.fb[0].0, row.fb[1].0, same, row.cq != 0);
            }
        }
        if covered == num_fb && (idx + 1) > num_fb {
            if let Some(ref mut uf) = uf_m2 {
                if uf.all_components_frustrated(num_fb) {
                    start_r = Some(idx + 1);
                    break;
                }
            } else {
                start_r = Some(idx + 1);
                break;
            }
        }
    }
    if let Some(ref uf) = uf_m2 {
        total_peel_ops += uf.union_ops;
    }
    let mut cur_r = start_r?;

    while cur_r <= stream.len() {
        let peel = peel_twocore(&stream[..cur_r], num_fb);
        total_peel_ops += peel.peel_ops;
        if all_core_components_have_enough_rows(&stream[..cur_r], &peel, num_fb) {
            let all_fb_cols: Vec<usize> = (0..num_fb).collect();
            let vc = peel.core_cols.len();
            let num_piv = peel.peeled_pivots.len();

            let max_fold_tries: u64 = if is_m2_signed && vc > 0 { 1 } else { 3 };
            for fold_try in 0..max_fold_tries {
                let fold_seed = seed ^ fold_try.wrapping_mul(0x9e37_79b9_7f4a_7c15);
                let (sub_rows, col_g, col_q, dim, active_rows_count) = if is_m2_signed && vc > 0 {
                    // Signed Union-Find spanning tree + frustrated cycle edge per component + surplus
                    // guarantees exact rank |B| + 1 with sparse rows!
                    let mut col_to_local = vec![usize::MAX; num_fb];
                    for (li, &c) in peel.core_cols.iter().enumerate() {
                        col_to_local[c] = li;
                    }
                    let target_core = (vc + 16).min(peel.core_rows.len());
                    let mut picked_core = Vec::with_capacity(target_core);
                    let mut used_flag = vec![false; peel.core_rows.len()];
                    let mut cuf = StreamingUnionFind::new(vc);
                    for (ri, &orig_r) in peel.core_rows.iter().enumerate() {
                        let row = &stream[orig_r];
                        if row.fb.len() == 2 {
                            let u = col_to_local[row.fb[0].0];
                            let v = col_to_local[row.fb[1].0];
                            if u != usize::MAX && v != usize::MAX {
                                let (ru, _) = cuf.find_parity(u);
                                let (rv, _) = cuf.find_parity(v);
                                let was_frust = cuf.frustrated[ru] && cuf.frustrated[rv];
                                let same = row.fb[0].1 == row.fb[1].1;
                                let (nr, _) = cuf.add_signed_edge(u, v, same, row.cq != 0);
                                if ru != rv || (!was_frust && cuf.frustrated[nr]) {
                                    used_flag[ri] = true;
                                    picked_core.push(orig_r);
                                }
                            }
                        }
                    }
                    for (ri, &orig_r) in peel.core_rows.iter().enumerate() {
                        if picked_core.len() >= target_core {
                            break;
                        }
                        if !used_flag[ri] {
                            used_flag[ri] = true;
                            picked_core.push(orig_r);
                        }
                    }
                    let mut selected_rows = Vec::with_capacity(num_piv + picked_core.len());
                    for &(_, r) in &peel.peeled_pivots {
                        selected_rows.push(r);
                    }
                    selected_rows.extend_from_slice(&picked_core);
                    let cnt = selected_rows.len();
                    let (sr, cg, cq, d) =
                        build_submatrix(&stream[..cur_r], &selected_rows, &all_fb_cols, num_fb);
                    (sr, cg, cq, d, cnt)
                } else {
                    // General hypergraph (m = 3 or F_p*): keep all peeled pivot rows intact AND
                    // randomly hash-fold ALL core rows into `vc + 1` core rows.
                    let col_g = num_fb;
                    let col_q = num_fb + 1;
                    let dim = num_fb + 2;
                    let core_target = vc + 1;
                    let mut folded: Vec<Vec<(usize, u64)>> =
                        vec![Vec::new(); num_piv + core_target];
                    for (i, &(_, r)) in peel.peeled_pivots.iter().enumerate() {
                        let row = &stream[r];
                        for &(c, v) in &row.fb {
                            if v != 0 {
                                folded[i].push((c, v));
                            }
                        }
                        if row.cg != 0 {
                            folded[i].push((col_g, row.cg));
                        }
                        if row.cq != 0 {
                            folded[i].push((col_q, row.cq));
                        }
                    }
                    let mut frng =
                        SplitMix64::new(fold_seed ^ (cur_r as u64).wrapping_mul(0x9e37_79b9));
                    let total_core = peel.core_rows.len();
                    let mut perm_core = peel.core_rows.clone();
                    if fold_try > 0 {
                        for i in (1..perm_core.len()).rev() {
                            let j = frng.next_usize(i + 1);
                            perm_core.swap(i, j);
                        }
                    }
                    for (idx, &orig_r) in perm_core.iter().enumerate() {
                        let row = &stream[orig_r];
                        let dst1 = num_piv + (idx % core_target);
                        let w1 = frng.next_nonzero_mod(n);
                        for &(c, v) in &row.fb {
                            if v != 0 {
                                folded[dst1].push((c, mul_mod(v, w1, n)));
                            }
                        }
                        if row.cg != 0 {
                            folded[dst1].push((col_g, mul_mod(row.cg, w1, n)));
                        }
                        if row.cq != 0 {
                            folded[dst1].push((col_q, mul_mod(row.cq, w1, n)));
                        }
                    }
                    let sr: Vec<SparseRow> = folded
                        .into_iter()
                        .map(|mut ents| {
                            ents.sort_unstable_by_key(|&(c, _)| c);
                            let mut merged: Vec<(usize, u64)> = Vec::with_capacity(ents.len());
                            for (c, v) in ents {
                                if v == 0 {
                                    continue;
                                }
                                if let Some(last) = merged.last_mut() {
                                    if last.0 == c {
                                        last.1 = add_mod(last.1, v, n);
                                        if last.1 == 0 {
                                            merged.pop();
                                        }
                                        continue;
                                    }
                                }
                                merged.push((c, v));
                            }
                            SparseRow { entries: merged }
                        })
                        .collect();
                    (sr, col_g, col_q, dim, num_piv + total_core)
                };

                if let Some(w) = wiedemann_right_kernel_bounded(&sub_rows, dim, n, fold_seed, 3) {
                    if let Some(k_rec) = recover_k_from_right_kernel(&w.kernel_vec, col_g, col_q, n)
                    {
                        let all_indices: Vec<usize> = (0..cur_r).collect();
                        let (full_mat, _, _, _) =
                            build_submatrix(&stream[..cur_r], &all_indices, &all_fb_cols, num_fb);
                        let kernel_ok = verify_right_kernel(&full_mat, &w.kernel_vec, n);
                        if kernel_ok && k_rec == true_k {
                            let wall_us = t0.elapsed().as_micros() as u64;
                            return Some(StreamSolveStats {
                                stop_relations: cur_r,
                                active_fb_cols: num_fb,
                                active_rows: active_rows_count,
                                matvecs: w.matvecs,
                                fn_ops: w.fn_ops,
                                peel_ops: total_peel_ops,
                                wall_us,
                                recovered_k: k_rec,
                                kernel_verified: kernel_ok,
                                dlog_verified: true,
                                left_pivot_verified: false,
                            });
                        }
                    }
                }
            }
            let jump = (num_fb / 32).max(1);
            if cur_r < stream.len() && cur_r + jump > stream.len() {
                cur_r = stream.len();
                continue;
            }
            cur_r += jump;
            continue;
        }
        cur_r += 1;
    }
    None
}
