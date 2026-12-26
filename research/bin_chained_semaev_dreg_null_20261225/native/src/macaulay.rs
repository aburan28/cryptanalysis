#![forbid(unsafe_code)]

use crate::bool_poly::{binom_usize, BoolSystem};
use std::time::Instant;

/// Precomputed combinatorial ranker for Boolean monomials of degree <= max_d in nb variables.
/// Maps any u32 monomial mask with popcount <= max_d bijectively to 0..M(nb, max_d) in O(d) time
/// with zero hash-table memory!
pub struct MonoRanker {
    pub total_basis: usize,
    binom: [[u32; 8]; 32],
    deg_offset: [u32; 8],
}

impl MonoRanker {
    pub fn new(nb: usize, max_d: usize) -> Self {
        assert!(nb <= 31 && max_d <= 7);
        let mut binom = [[0u32; 8]; 32];
        for (n, row) in binom.iter_mut().enumerate().take(nb + 1) {
            for (k, cell) in row.iter_mut().enumerate().take(max_d + 1) {
                *cell = binom_usize(n, k) as u32;
            }
        }
        let mut deg_offset = [0u32; 8];
        let mut acc = 0u32;
        for d in 0..=max_d {
            deg_offset[d] = acc;
            acc += binom[nb][d];
        }
        Self {
            total_basis: acc as usize,
            binom,
            deg_offset,
        }
    }

    /// Combinadic rank of a degree-d subset `mask` inside `deg_offset[d]..deg_offset[d+1]`.
    #[inline]
    pub fn rank(&self, mut mask: u32) -> u32 {
        let d = mask.count_ones() as usize;
        let mut idx = self.deg_offset[d];
        let mut k = 1usize;
        while mask != 0 {
            let bit = mask.trailing_zeros() as usize;
            idx += self.binom[bit][k];
            mask &= mask - 1;
            k += 1;
        }
        idx
    }
}

/// Statistics and exact/bounded rank result for one Macaulay matrix.
#[derive(Clone, Debug)]
pub struct MacaulayReport {
    pub nrows: usize,
    pub ncols_active: usize,
    pub ncols_basis: usize,
    pub nnz: usize,
    pub density: f64,
    pub pivots_w1: usize,
    pub pivots_w2: usize,
    pub core_rows: usize,
    pub core_cols: usize,
    pub exact_full: bool,
    pub rank: usize,
    pub rank_lower_bound: usize,
    pub rank_upper_bound: usize,
    pub slice_rows_tested: usize,
    pub slice_rank: usize,
    pub build_ms: f64,
    pub peel_ms: f64,
    pub core_ms: f64,
    pub peak_rss_kib: usize,
}

/// Read kernel-tracked peak resident set size (VmHWM) in KiB from /proc/self/status.
pub fn read_vm_hwm_kib() -> usize {
    let Ok(text) = std::fs::read_to_string("/proc/self/status") else {
        return 0;
    };
    for line in text.lines() {
        if let Some(rest) = line.strip_prefix("VmHWM:") {
            if let Some(tok) = rest.split_whitespace().next() {
                if let Ok(kb) = tok.parse::<usize>() {
                    return kb;
                }
            }
        }
    }
    0
}

/// Generate all multiplier bitmasks of degree `deg` over `0..nb` via Gosper's hack.
fn for_each_multiplier<F: FnMut(u32)>(nb: usize, max_mult_deg: usize, mut f: F) {
    f(0u32);
    let limit = 1u64 << nb;
    for d in 1..=max_mult_deg {
        if d > nb {
            break;
        }
        let mut c: u64 = (1u64 << d) - 1;
        while c < limit {
            f(c as u32);
            let t = c | (c - 1);
            c = (t + 1) | (((!t & (t + 1)) - 1) >> (c.trailing_zeros() + 1));
        }
    }
}

/// Multiply polynomial `terms` by `mu` in the Boolean ring, writing sorted deduplicated
/// (mod-2 cancelled) monomials into `out`. Returns false if empty or degree exceeds `max_d`.
#[inline]
fn multiply_poly_into(terms: &[u32], mu: u32, max_d: usize, scratch: &mut Vec<u32>, out: &mut Vec<u32>) -> bool {
    scratch.clear();
    for &m in terms {
        scratch.push(m | mu);
    }
    scratch.sort_unstable();
    out.clear();
    let mut i = 0;
    let len = scratch.len();
    while i < len {
        if i + 1 < len && scratch[i] == scratch[i + 1] {
            i += 2;
        } else {
            let m = scratch[i];
            if (m.count_ones() as usize) > max_d {
                return false;
            }
            out.push(m);
            i += 1;
        }
    }
    !out.is_empty()
}

/// Streaming zero-copy CSR builder + exact weight-1/2 peeling + parallel bitset M4RI core rank.
pub fn build_and_rank_macaulay(
    sys: &BoolSystem,
    d_max: usize,
    core_dense_cap_rows: usize,
    streaming_slice_rows: usize,
    peel_row_cap: usize,
    threads: usize,
) -> MacaulayReport {
    let t_build = Instant::now();
    let ranker = MonoRanker::new(sys.nb, d_max);
    let ncols_basis = ranker.total_basis;

    // Pass 1 (streaming): build packed CSR directly with combinatorial column IDs (u32)
    // and track active columns in a tiny bitset (only ~96 KB at n=15, D=6!).
    let mut active_bits = vec![0u64; ncols_basis.div_ceil(64)];
    let mut row_ptr: Vec<usize> = Vec::new();
    let mut col_idx: Vec<u32> = Vec::new();
    row_ptr.push(0);

    let mut scratch = Vec::with_capacity(512);
    let mut prod = Vec::with_capacity(512);

    for eq in &sys.eqs {
        let fdeg = eq.degree();
        if fdeg > d_max || eq.is_zero() {
            continue;
        }
        let max_mult = d_max - fdeg;
        for_each_multiplier(sys.nb, max_mult, |mu| {
            if multiply_poly_into(&eq.terms, mu, d_max, &mut scratch, &mut prod) {
                for &m in &prod {
                    let cid = ranker.rank(m);
                    col_idx.push(cid);
                    let w = (cid as usize) >> 6;
                    let b = (cid as usize) & 63;
                    active_bits[w] |= 1u64 << b;
                }
                row_ptr.push(col_idx.len());
            }
        });
    }

    let nrows = row_ptr.len() - 1;
    let nnz = col_idx.len();

    // Compact active column IDs to 0..ncols_active
    let mut remap = vec![u32::MAX; ncols_basis];
    let mut ncols_active = 0u32;
    for (w, &word) in active_bits.iter().enumerate() {
        let mut cur = word;
        while cur != 0 {
            let b = cur.trailing_zeros() as usize;
            let raw_id = (w << 6) | b;
            remap[raw_id] = ncols_active;
            ncols_active += 1;
            cur &= cur - 1;
        }
    }
    let ncols_active = ncols_active as usize;
    for cid in &mut col_idx {
        *cid = remap[*cid as usize];
    }
    drop(remap);
    drop(active_bits);

    let build_ms = t_build.elapsed().as_secs_f64() * 1000.0;
    let density = if nrows > 0 && ncols_active > 0 {
        nnz as f64 / (nrows as f64 * ncols_active as f64)
    } else {
        0.0
    };

    // Pass 2: Exact weight-1 and weight-2 column peeling in packed CSR / Vec<Vec<u32>>.
    let t_peel = Instant::now();
    let (pivots_w1, pivots_w2, core_rows_vec, core_cols) =
        peel_csr_exact(nrows, ncols_active, &row_ptr, &col_idx, peel_row_cap);
    drop(row_ptr);
    drop(col_idx);
    let peel_ms = t_peel.elapsed().as_secs_f64() * 1000.0;

    let core_rows = core_rows_vec.len();

    // Pass 3: Core elimination — exact full parallel M4RI if within cap, else streaming slice rank.
    let t_core = Instant::now();
    let (exact_full, core_rank, slice_rows_tested, slice_rank) = if core_rows == 0 || core_cols == 0
    {
        (true, 0, 0, 0)
    } else if core_rows <= core_dense_cap_rows && core_cols <= 85_000 {
        let _ = threads;
        let r = exact_rank_m4ri(&core_rows_vec, core_cols);
        (true, r, core_rows, r)
    } else {
        // Bounded deterministic streaming core slice (first K core rows in canonical order)
        let k_slice = streaming_slice_rows.min(core_rows);
        let r = exact_rank_sparse_slice(&core_rows_vec[..k_slice]);
        (false, r, k_slice, r)
    };
    let core_ms = t_core.elapsed().as_secs_f64() * 1000.0;

    let rank_lower_bound = pivots_w1 + pivots_w2 + slice_rank;
    let rank_upper_bound = if exact_full {
        rank_lower_bound
    } else {
        pivots_w1 + pivots_w2 + core_rows.min(core_cols)
    };
    let rank = if exact_full {
        pivots_w1 + pivots_w2 + core_rank
    } else {
        rank_lower_bound
    };

    MacaulayReport {
        nrows,
        ncols_active,
        ncols_basis,
        nnz,
        density,
        pivots_w1,
        pivots_w2,
        core_rows,
        core_cols,
        exact_full,
        rank,
        rank_lower_bound,
        rank_upper_bound,
        slice_rows_tested,
        slice_rank,
        build_ms,
        peel_ms,
        core_ms,
        peak_rss_kib: read_vm_hwm_kib(),
    }
}

/// Exact weight-1 and weight-2 column peeling matching h012_peel_rank.py,
/// using flat CSR column adjacency (low memory!) + sorted Vec<u32> rows.
fn peel_csr_exact(
    nrows: usize,
    ncols: usize,
    row_ptr: &[usize],
    col_idx: &[u32],
    row_cap: usize,
) -> (usize, usize, Vec<Vec<u32>>, usize) {
    // Compute initial column weights
    let mut weight = vec![0u32; ncols];
    for &c in col_idx {
        weight[c as usize] += 1;
    }

    // Build flat CSR for column -> rows adjacency (2*nnz total u32s, super compact!)
    let mut col_ptr = vec![0usize; ncols + 1];
    for c in 0..ncols {
        col_ptr[c + 1] = col_ptr[c] + weight[c] as usize;
    }
    let mut col_rows_flat = vec![0u32; col_idx.len()];
    let mut cursor = col_ptr[..ncols].to_vec();
    for r in 0..nrows {
        for &c in &col_idx[row_ptr[r]..row_ptr[r + 1]] {
            let pos = cursor[c as usize];
            col_rows_flat[pos] = r as u32;
            cursor[c as usize] = pos + 1;
        }
    }
    drop(cursor);

    let mut dead = vec![false; nrows];
    let mut stack1: Vec<u32> = Vec::new();
    for (c, &w) in weight.iter().enumerate() {
        if w == 1 {
            stack1.push(c as u32);
        }
    }

    // Phase 1: Pure weight-1 peeling directly on immutable CSR (ZERO extra row allocation!)
    let mut pivots_w1 = 0usize;
    while let Some(c_u32) = stack1.pop() {
        let c = c_u32 as usize;
        if weight[c] != 1 {
            continue;
        }
        // Find the single live row containing column c
        let mut live_r = None;
        for &r_u32 in &col_rows_flat[col_ptr[c]..col_ptr[c + 1]] {
            if !dead[r_u32 as usize] {
                live_r = Some(r_u32 as usize);
                break;
            }
        }
        let Some(r) = live_r else {
            weight[c] = 0;
            continue;
        };
        dead[r] = true;
        pivots_w1 += 1;
        weight[c] = 0;
        for &c2 in &col_idx[row_ptr[r]..row_ptr[r + 1]] {
            let c2u = c2 as usize;
            if weight[c2u] > 0 {
                weight[c2u] -= 1;
                if weight[c2u] == 1 {
                    stack1.push(c2);
                }
            }
        }
    }
    drop(col_rows_flat);
    drop(col_ptr);

    // Compact surviving rows & columns before phase-2 weight-2 peeling!
    // This dramatically shrinks memory at n=15, D=6 if phase-1 peeled a large fraction.
    let mut col_remap = vec![u32::MAX; ncols];
    let mut new_ncols = 0u32;
    for (c, &w) in weight.iter().enumerate() {
        if w > 0 {
            col_remap[c] = new_ncols;
            new_ncols += 1;
        }
    }
    let new_ncols = new_ncols as usize;

    let mut rows_live: Vec<Vec<u32>> = Vec::new();
    for r in 0..nrows {
        if dead[r] {
            continue;
        }
        let slice = &col_idx[row_ptr[r]..row_ptr[r + 1]];
        let mut nr = Vec::with_capacity(slice.len());
        for &c in slice {
            let nc = col_remap[c as usize];
            if nc != u32::MAX {
                nr.push(nc);
            }
        }
        if !nr.is_empty() {
            nr.sort_unstable();
            rows_live.push(nr);
        }
    }
    drop(col_remap);
    drop(dead);
    drop(weight);

    // Skip phase-2 if too few weight-2 columns or if surviving nnz is huge (> 12M),
    // to keep memory strictly bounded while still peeling weight-2 whenever beneficial.
    let rem_nnz: usize = rows_live.iter().map(Vec::len).sum();
    let mut pivots_w2 = 0usize;

    if row_cap > 0 && rem_nnz <= 12_000_000 && !rows_live.is_empty() {
        let m_rows = rows_live.len();
        let mut w2 = vec![0u32; new_ncols];
        let mut col_adj: Vec<Vec<u32>> = vec![Vec::new(); new_ncols];
        for (ri, r) in rows_live.iter().enumerate() {
            for &c in r {
                w2[c as usize] += 1;
                col_adj[c as usize].push(ri as u32);
            }
        }
        let mut dead2 = vec![false; m_rows];
        let mut blk2 = vec![false; new_ncols];
        let mut st1: Vec<u32> = Vec::new();
        let mut st2: Vec<u32> = Vec::new();
        for (c, &w) in w2.iter().enumerate() {
            if w == 1 {
                st1.push(c as u32);
            } else if w == 2 {
                st2.push(c as u32);
            }
        }
        let mut xor_buf: Vec<u32> = Vec::with_capacity(row_cap + 64);

        loop {
            // Drain weight-1 first
            while let Some(c_u32) = st1.pop() {
                let c = c_u32 as usize;
                if w2[c] != 1 || blk2[c] {
                    continue;
                }
                let live_r = col_adj[c].iter().copied().find(|&r| !dead2[r as usize]);
                let Some(r_u32) = live_r else {
                    w2[c] = 0;
                    continue;
                };
                let r = r_u32 as usize;
                dead2[r] = true;
                pivots_w1 += 1;
                w2[c] = 0;
                for &c2 in &rows_live[r] {
                    let c2u = c2 as usize;
                    if w2[c2u] > 0 {
                        w2[c2u] -= 1;
                        if w2[c2u] == 1 {
                            st1.push(c2);
                        } else if w2[c2u] == 2 {
                            st2.push(c2);
                        }
                    }
                }
                rows_live[r].clear();
                rows_live[r].shrink_to_fit();
            }

            let Some(c_u32) = st2.pop() else {
                break;
            };
            let c = c_u32 as usize;
            if w2[c] != 2 || blk2[c] {
                continue;
            }
            let mut r_pair = [0usize; 2];
            let mut cnt = 0usize;
            for &r_u32 in &col_adj[c] {
                if !dead2[r_u32 as usize] {
                    if cnt < 2 {
                        r_pair[cnt] = r_u32 as usize;
                    }
                    cnt += 1;
                }
            }
            if cnt != 2 {
                w2[c] = cnt as u32;
                if cnt == 1 {
                    st1.push(c_u32);
                }
                continue;
            }
            let (p, t) = if rows_live[r_pair[0]].len() <= rows_live[r_pair[1]].len() {
                (r_pair[0], r_pair[1])
            } else {
                (r_pair[1], r_pair[0])
            };
            // Symmetric difference of sorted slices rows_live[p] and rows_live[t]
            let (inter_cnt, new_len) = symdiff_sorted(&rows_live[p], &rows_live[t], &mut xor_buf);
            let _ = inter_cnt;
            if new_len > row_cap {
                blk2[c] = true;
                continue;
            }
            // Apply elimination: t := t XOR p, kill p, update weights & col_adj
            dead2[p] = true;
            pivots_w2 += 1;
            // Columns in p \ t are added to t (weight unchanged, just push t to col_adj!)
            // Columns in p & t disappear from both p and t (weight -= 2!)
            // Columns in t \ p stay in t (weight unchanged)
            let (mut i, mut j) = (0usize, 0usize);
            let sp = &rows_live[p];
            let st_ = &rows_live[t];
            while i < sp.len() && j < st_.len() {
                match sp[i].cmp(&st_[j]) {
                    std::cmp::Ordering::Less => {
                        // In p only -> moves into t
                        col_adj[sp[i] as usize].push(t as u32);
                        i += 1;
                    }
                    std::cmp::Ordering::Greater => {
                        j += 1;
                    }
                    std::cmp::Ordering::Equal => {
                        let c2 = sp[i];
                        let c2u = c2 as usize;
                        if w2[c2u] >= 2 {
                            w2[c2u] -= 2;
                        } else {
                            w2[c2u] = 0;
                        }
                        if w2[c2u] == 1 {
                            st1.push(c2);
                        } else if w2[c2u] == 2 {
                            st2.push(c2);
                        }
                        i += 1;
                        j += 1;
                    }
                }
            }
            while i < sp.len() {
                col_adj[sp[i] as usize].push(t as u32);
                i += 1;
            }

            rows_live[t].clear();
            rows_live[t].extend_from_slice(&xor_buf);
            rows_live[p].clear();
            rows_live[p].shrink_to_fit();
            if rows_live[t].is_empty() {
                dead2[t] = true;
            }
        }

        // Final compact of core rows & core columns
        let mut core_remap = vec![u32::MAX; new_ncols];
        let mut final_cols = 0u32;
        for (c, &w) in w2.iter().enumerate() {
            if w > 0 {
                core_remap[c] = final_cols;
                final_cols += 1;
            }
        }
        let mut final_rows = Vec::new();
        for (ri, r) in rows_live.into_iter().enumerate() {
            if dead2[ri] || r.is_empty() {
                continue;
            }
            let mut nr = Vec::with_capacity(r.len());
            for c in r {
                let nc = core_remap[c as usize];
                if nc != u32::MAX {
                    nr.push(nc);
                }
            }
            if !nr.is_empty() {
                final_rows.push(nr);
            }
        }
        return (pivots_w1, pivots_w2, final_rows, final_cols as usize);
    }

    (pivots_w1, pivots_w2, rows_live, new_ncols)
}

fn symdiff_sorted(a: &[u32], b: &[u32], out: &mut Vec<u32>) -> (usize, usize) {
    out.clear();
    let (mut i, mut j) = (0usize, 0usize);
    let mut inter = 0usize;
    while i < a.len() && j < b.len() {
        match a[i].cmp(&b[j]) {
            std::cmp::Ordering::Less => {
                out.push(a[i]);
                i += 1;
            }
            std::cmp::Ordering::Greater => {
                out.push(b[j]);
                j += 1;
            }
            std::cmp::Ordering::Equal => {
                inter += 1;
                i += 1;
                j += 1;
            }
        }
    }
    out.extend_from_slice(&a[i..]);
    out.extend_from_slice(&b[j..]);
    (inter, out.len())
}

#[inline(always)]
fn xor_slice(dst: &mut [u64], src: &[u64]) {
    let (d_chunks, d_rem) = dst.as_chunks_mut::<4>();
    let (s_chunks, s_rem) = src.as_chunks::<4>();
    for (dc, sc) in d_chunks.iter_mut().zip(s_chunks.iter()) {
        dc[0] ^= sc[0];
        dc[1] ^= sc[1];
        dc[2] ^= sc[2];
        dc[3] ^= sc[3];
    }
    for (d, &s) in d_rem.iter_mut().zip(s_rem.iter()) {
        *d ^= s;
    }
}

/// Exact GF(2) rank of a bit-packed core matrix using row-first L2-tiled
/// multi-table Method of Four Russians (M4RI: 12 tables x 8 pivots = 96 pivots per DRAM pass).
/// Zero thread-spawn overhead; parallelism is applied across independent matrices.
pub fn exact_rank_m4ri(rows_sparse: &[Vec<u32>], ncols: usize) -> usize {
    let mut nrows = rows_sparse.len();
    if nrows == 0 || ncols == 0 {
        return 0;
    }
    let nwords = ncols.div_ceil(64);

    // Order rows by ascending sparsity so sparse pivots are chosen first, maximizing code==0 skips!
    let mut order: Vec<usize> = (0..nrows).collect();
    order.sort_unstable_by_key(|&i| rows_sparse[i].len());

    // Pack rows into a flat contiguous Vec<u64> (nrows * nwords)
    let mut mat = vec![0u64; nrows * nwords];
    for (dst_r, &src_r) in order.iter().enumerate() {
        let base = dst_r * nwords;
        for &c in &rows_sparse[src_r] {
            let cu = c as usize;
            mat[base + (cu >> 6)] |= 1u64 << (cu & 63);
        }
    }

    const K_BLOCK: usize = 8;
    const TABLE_ROWS: usize = 1usize << K_BLOCK;
    const MAX_TABLES: usize = 8; // 64 pivots per DRAM sweep, keeping peak RSS low!
    const ROW_TILE: usize = 64; // 64 rows ~ 370 KiB, fits inside Zen 5 1 MiB L2 cache!

    let mut tables: Vec<Vec<u64>> = (0..MAX_TABLES)
        .map(|_| vec![0u64; TABLE_ROWS * nwords])
        .collect();
    let mut t_pwords = [[0usize; K_BLOCK]; MAX_TABLES];
    let mut t_pshifts = [[0u32; K_BLOCK]; MAX_TABLES];
    let mut t_found = [0usize; MAX_TABLES];
    let mut t_lo = [0usize; MAX_TABLES];
    let mut t_hi = [nwords; MAX_TABLES];
    let mut rank = 0usize;

    while rank < nrows {
        let mut num_tables = 0usize;
        let mut batch_pivots = 0usize;

        // Build up to MAX_TABLES consecutive 8-pivot M4RI tables from top live rows
        while num_tables < MAX_TABLES && rank + batch_pivots < nrows {
            let block_base = rank + batch_pivots;
            let mut piv_cols = [0usize; K_BLOCK];
            let mut found = 0usize;

            while found < K_BLOCK && block_base + found < nrows {
                let cur = block_base + found;
                let c_off = cur * nwords;

                // 1. Reduce row `cur` against all already-built tables in this batch!
                for ti in 0..num_tables {
                    let tf = t_found[ti];
                    let mut code = 0usize;
                    for b in 0..tf {
                        code |= (((mat[c_off + t_pwords[ti][b]] >> t_pshifts[ti][b]) & 1) as usize)
                            << b;
                    }
                    if code != 0 {
                        let lo = t_lo[ti];
                        let hi = t_hi[ti];
                        let toff = code * nwords;
                        xor_slice(
                            &mut mat[c_off + lo..c_off + hi],
                            &tables[ti][toff + lo..toff + hi],
                        );
                    }
                }

                // 2. Reduce row `cur` against earlier pivots 0..found inside this block
                for (prev, &pc) in piv_cols.iter().enumerate().take(found) {
                    if ((mat[c_off + (pc >> 6)] >> (pc & 63)) & 1) != 0 {
                        let p_off = (block_base + prev) * nwords;
                        for j in 0..nwords {
                            let val = mat[p_off + j];
                            mat[c_off + j] ^= val;
                        }
                    }
                }

                // 3. Find first nonzero bit in row `cur`
                let mut lead = None;
                for j in 0..nwords {
                    let w = mat[c_off + j];
                    if w != 0 {
                        lead = Some((j << 6) + w.trailing_zeros() as usize);
                        break;
                    }
                }
                if let Some(col) = lead {
                    let w = col >> 6;
                    let bit = 1u64 << (col & 63);
                    // Clear `col` in earlier rows 0..found of this block (RREF on piv_cols)
                    for prev in 0..found {
                        let p_off = (block_base + prev) * nwords;
                        if (mat[p_off + w] & bit) != 0 {
                            for j in 0..nwords {
                                let val = mat[c_off + j];
                                mat[p_off + j] ^= val;
                            }
                        }
                    }
                    piv_cols[found] = col;
                    found += 1;
                } else {
                    // Row reduced to zero: swap with last live row
                    nrows -= 1;
                    if cur < nrows {
                        let last_off = nrows * nwords;
                        for j in 0..nwords {
                            mat.swap(c_off + j, last_off + j);
                        }
                    }
                }
            }

            if found == 0 {
                break;
            }

            // Compute exact active word span [lo, hi) of the `found` pivot rows
            let mut lo = nwords;
            let mut hi = 0usize;
            for b in 0..found {
                let p_off = (block_base + b) * nwords;
                for j in 0..nwords {
                    if mat[p_off + j] != 0 {
                        if j < lo {
                            lo = j;
                        }
                        if j + 1 > hi {
                            hi = j + 1;
                        }
                    }
                }
            }
            if lo >= hi {
                lo = 0;
                hi = 1;
            }
            t_lo[num_tables] = lo;
            t_hi[num_tables] = hi;

            // Build 2^found lookup table ONLY over active word span [lo, hi)
            let tbl = &mut tables[num_tables];
            for slot in tbl.iter_mut().take(hi).skip(lo) {
                *slot = 0;
            }
            for b in 0..found {
                let step = 1usize << b;
                let p_off = (block_base + b) * nwords;
                for idx in 0..step {
                    let src = idx * nwords;
                    let dst = (idx + step) * nwords;
                    for j in lo..hi {
                        tbl[dst + j] = tbl[src + j] ^ mat[p_off + j];
                    }
                }
                t_pwords[num_tables][b] = piv_cols[b] >> 6;
                t_pshifts[num_tables][b] = (piv_cols[b] & 63) as u32;
            }
            t_found[num_tables] = found;
            num_tables += 1;
            batch_pivots += found;
        }

        if batch_pivots == 0 {
            break;
        }

        // L2-tiled DRAM pass: hold ROW_TILE rows hot in L2 while streaming through `num_tables`!
        let start_row = rank + batch_pivots;
        let mut tile_start = start_row;
        while tile_start < nrows {
            let tile_end = (tile_start + ROW_TILE).min(nrows);
            for ti in 0..num_tables {
                let tf = t_found[ti];
                let lo = t_lo[ti];
                let hi = t_hi[ti];
                let pw = &t_pwords[ti];
                let ps = &t_pshifts[ti];
                let tbl = &tables[ti];
                for r in tile_start..tile_end {
                    let off = r * nwords;
                    let row = &mut mat[off..off + nwords];
                    let mut code = 0usize;
                    for b in 0..tf {
                        code |= (((row[pw[b]] >> ps[b]) & 1) as usize) << b;
                    }
                    if code != 0 {
                        let toff = code * nwords;
                        xor_slice(&mut row[lo..hi], &tbl[toff + lo..toff + hi]);
                    }
                }
            }
            tile_start = tile_end;
        }

        rank += batch_pivots;
    }

    rank
}

/// Exact GF(2) rank of a bounded sparse slice via column compaction + bit-packed M4RI.
/// Never allocates dense full-matrix columns; compacts only columns appearing in `rows`.
pub fn exact_rank_sparse_slice(rows: &[Vec<u32>]) -> usize {
    use std::collections::HashMap;
    if rows.is_empty() {
        return 0;
    }
    let mut remap: HashMap<u32, u32> = HashMap::with_capacity(rows.len() * 8);
    let mut next_col = 0u32;
    let mut compact: Vec<Vec<u32>> = Vec::with_capacity(rows.len());
    for row in rows {
        let mut nr = Vec::with_capacity(row.len());
        for &c in row {
            let id = *remap.entry(c).or_insert_with(|| {
                let v = next_col;
                next_col += 1;
                v
            });
            nr.push(id);
        }
        compact.push(nr);
    }
    exact_rank_m4ri(&compact, next_col as usize)
}
