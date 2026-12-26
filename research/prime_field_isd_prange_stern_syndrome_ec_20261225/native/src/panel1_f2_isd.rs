use crate::prng::SplitMix64;
use crate::stats::choose_u128;
use std::time::Instant;

/// Binary parity-check matrix H of size r x n (n <= 42, r <= 21), stored by rows as u64 masks.
#[derive(Clone, Debug)]
pub struct BinaryCode {
    pub n: usize,
    pub r: usize,
    pub rows: Vec<u64>,
}

impl BinaryCode {
    pub fn syndrome(&self, e: u64) -> u64 {
        let mut s = 0u64;
        for (i, &row) in self.rows.iter().enumerate() {
            if ((row & e).count_ones() & 1) == 1 {
                s |= 1u64 << i;
            }
        }
        s
    }

    pub fn is_full_rank(&self) -> bool {
        let mut mat = self.rows.clone();
        let mut pivot_row = 0usize;
        for col in 0..self.n {
            let bit = 1u64 << col;
            if let Some(found) = (pivot_row..self.r).find(|&i| (mat[i] & bit) != 0) {
                mat.swap(pivot_row, found);
                let piv = mat[pivot_row];
                for row in mat.iter_mut().skip(pivot_row + 1) {
                    if (*row & bit) != 0 {
                        *row ^= piv;
                    }
                }
                pivot_row += 1;
                if pivot_row == self.r {
                    return true;
                }
            }
        }
        pivot_row == self.r
    }

    pub fn generate_random_full_rank(n: usize, k: usize, rng: &mut SplitMix64) -> Self {
        assert!(n <= 60 && k < n);
        let r = n - k;
        let mask = (1u64 << n) - 1;
        loop {
            let mut rows = Vec::with_capacity(r);
            for _ in 0..r {
                rows.push(rng.next_u64() & mask);
            }
            let code = Self { n, r, rows };
            if code.is_full_rank() {
                return code;
            }
        }
    }
}

pub fn sample_weight_w_mask(n: usize, w: usize, rng: &mut SplitMix64) -> u64 {
    let mut idxs: Vec<usize> = (0..n).collect();
    rng.shuffle(&mut idxs);
    let mut mask = 0u64;
    for &pos in idxs.iter().take(w) {
        mask |= 1u64 << pos;
    }
    mask
}

#[derive(Clone, Debug)]
pub struct IsdSolveResult {
    #[allow(dead_code)]
    pub recovered: u64,
    pub verified: bool,
    pub iterations: u64,
    pub ops: u64,
    pub wall_us: f64,
}

/// Prange (1962) Information-Set Decoding over F_2.
/// Inverts random r x r submatrix H_{I^c} via F_2 RREF Gaussian elimination and checks wt(H_{I^c}^{-1} s) == w.
pub fn prange_isd_solve(
    code: &BinaryCode,
    syndrome: u64,
    w: usize,
    max_iters: usize,
    rng: &mut SplitMix64,
) -> IsdSolveResult {
    let t0 = Instant::now();
    let n = code.n;
    let r = code.r;
    let mut perm: Vec<usize> = (0..n).collect();
    let mut mat = vec![0u64; r];
    let mut rhs = vec![0u8; r];
    let mut total_ops = 0u64;

    for iter in 1..=(max_iters as u64) {
        rng.shuffle(&mut perm);
        for i in 0..r {
            mat[i] = code.rows[i];
            rhs[i] = ((syndrome >> i) & 1) as u8;
        }

        // Gaussian elimination selecting r independent pivot columns in permuted order
        let mut pivot_cols = Vec::with_capacity(r);
        let mut row_idx = 0usize;
        for &col in &perm {
            if row_idx == r {
                break;
            }
            let bit = 1u64 << col;
            if let Some(found) = (row_idx..r).find(|&i| (mat[i] & bit) != 0) {
                mat.swap(row_idx, found);
                rhs.swap(row_idx, found);
                let piv_row = mat[row_idx];
                let piv_rhs = rhs[row_idx];
                for i in 0..r {
                    if i != row_idx && (mat[i] & bit) != 0 {
                        mat[i] ^= piv_row;
                        rhs[i] ^= piv_rhs;
                        total_ops += 1;
                    }
                }
                pivot_cols.push(col);
                row_idx += 1;
            }
        }
        if pivot_cols.len() < r {
            continue;
        }
        // Check weight of transformed syndrome s_tilde = H_{I^c}^{-1} s
        total_ops += 1;
        let wt: usize = rhs.iter().map(|&b| b as usize).sum();
        if wt == w {
            let mut e_rec = 0u64;
            for (i, &col) in pivot_cols.iter().enumerate() {
                if rhs[i] == 1 {
                    e_rec |= 1u64 << col;
                }
            }
            let verified = code.syndrome(e_rec) == syndrome && e_rec.count_ones() as usize == w;
            if verified {
                return IsdSolveResult {
                    recovered: e_rec,
                    verified: true,
                    iterations: iter,
                    ops: total_ops,
                    wall_us: t0.elapsed().as_secs_f64() * 1e6,
                };
            }
        }
    }

    IsdSolveResult {
        recovered: 0,
        verified: false,
        iterations: max_iters as u64,
        ops: total_ops,
        wall_us: t0.elapsed().as_secs_f64() * 1e6,
    }
}

/// Stern (1989) / Dumer (1991) (k + l) Information-Set Decoding over F_2.
/// Selects (r - l) pivot columns J, partitions the remaining (k + l) columns into L and R,
/// collides weight-p=2 left/right subsets on the l-bit zero window H_2, and checks wt(e_J) == w - 2p.
pub fn stern_isd_solve(
    code: &BinaryCode,
    syndrome: u64,
    w: usize,
    p: usize,
    max_iters: usize,
    rng: &mut SplitMix64,
) -> IsdSolveResult {
    assert_eq!(p, 2, "Stern p=2 supported for w in {{4, 6}}");
    assert!(w >= 2 * p);
    let t0 = Instant::now();
    let n = code.n;
    let r = code.r;
    // l-bit zero window: floor(r/2) for w=4, floor(r/2)-1 for w=6
    let l = if w == 4 { r / 2 } else { (r / 2).saturating_sub(1).max(4) };
    let r_piv = r - l;
    let target_rem_w = w - 2 * p;
    let num_buckets = 1usize << l;

    let mut perm: Vec<usize> = (0..n).collect();
    let mut mat = vec![0u64; r];
    let mut rhs = vec![0u8; r];
    let mut buckets: Vec<Vec<(u16, u32)>> = vec![Vec::new(); num_buckets];
    let mut used_buckets: Vec<usize> = Vec::with_capacity(256);
    let mut total_ops = 0u64;

    for iter in 1..=(max_iters as u64) {
        rng.shuffle(&mut perm);
        for i in 0..r {
            mat[i] = code.rows[i];
            rhs[i] = ((syndrome >> i) & 1) as u8;
        }

        // Partial RREF on r_piv independent pivot columns J across all r rows
        let mut pivot_cols = Vec::with_capacity(r_piv);
        let mut free_cols = Vec::with_capacity(n - r_piv);
        let mut row_idx = 0usize;
        for &col in &perm {
            if row_idx < r_piv {
                let bit = 1u64 << col;
                if let Some(found) = (row_idx..r).find(|&i| (mat[i] & bit) != 0) {
                    mat.swap(row_idx, found);
                    rhs.swap(row_idx, found);
                    let piv_row = mat[row_idx];
                    let piv_rhs = rhs[row_idx];
                    for i in 0..r {
                        if i != row_idx && (mat[i] & bit) != 0 {
                            mat[i] ^= piv_row;
                            rhs[i] ^= piv_rhs;
                            total_ops += 1;
                        }
                    }
                    pivot_cols.push(col);
                    row_idx += 1;
                    continue;
                }
            }
            free_cols.push(col);
        }
        if pivot_cols.len() < r_piv {
            continue;
        }

        // Extract top (r - l) bits (H_1) and bottom l bits (H_2) per free column
        let mut s1 = 0u32;
        for (i, &b) in rhs.iter().take(r_piv).enumerate() {
            if b == 1 {
                s1 |= 1u32 << i;
            }
        }
        let mut s2 = 0usize;
        for (i, &b) in rhs.iter().skip(r_piv).take(l).enumerate() {
            if b == 1 {
                s2 |= 1usize << i;
            }
        }

        let m_free = free_cols.len();
        let half = m_free / 2;
        let left_cols = &free_cols[..half];
        let right_cols = &free_cols[half..];

        let mut col_h1_l = Vec::with_capacity(left_cols.len());
        let mut col_h2_l = Vec::with_capacity(left_cols.len());
        for &col in left_cols {
            let bit = 1u64 << col;
            let mut h1 = 0u32;
            for (i, &row) in mat.iter().take(r_piv).enumerate() {
                if (row & bit) != 0 {
                    h1 |= 1u32 << i;
                }
            }
            let mut h2 = 0usize;
            for (i, &row) in mat.iter().skip(r_piv).take(l).enumerate() {
                if (row & bit) != 0 {
                    h2 |= 1usize << i;
                }
            }
            col_h1_l.push(h1);
            col_h2_l.push(h2);
        }

        let mut col_h1_r = Vec::with_capacity(right_cols.len());
        let mut col_h2_r = Vec::with_capacity(right_cols.len());
        for &col in right_cols {
            let bit = 1u64 << col;
            let mut h1 = 0u32;
            for (i, &row) in mat.iter().take(r_piv).enumerate() {
                if (row & bit) != 0 {
                    h1 |= 1u32 << i;
                }
            }
            let mut h2 = 0usize;
            for (i, &row) in mat.iter().skip(r_piv).take(l).enumerate() {
                if (row & bit) != 0 {
                    h2 |= 1usize << i;
                }
            }
            col_h1_r.push(h1);
            col_h2_r.push(h2);
        }

        // Clear previously touched buckets
        for &b in &used_buckets {
            buckets[b].clear();
        }
        used_buckets.clear();

        // Populate left weight-2 table indexed by l-bit zero window
        for i in 0..left_cols.len() {
            for j in (i + 1)..left_cols.len() {
                let win = col_h2_l[i] ^ col_h2_l[j];
                let h1 = col_h1_l[i] ^ col_h1_l[j];
                if buckets[win].is_empty() {
                    used_buckets.push(win);
                }
                let pair_tag = ((i as u16) << 8) | (j as u16);
                buckets[win].push((pair_tag, h1));
                total_ops += 1;
            }
        }

        // Probe right weight-2 subsets against s2 ^ H_{2, R} e_R
        for u in 0..right_cols.len() {
            for v in (u + 1)..right_cols.len() {
                let win = s2 ^ col_h2_r[u] ^ col_h2_r[v];
                let h1_r = s1 ^ col_h1_r[u] ^ col_h1_r[v];
                total_ops += 1;
                for &(pair_tag, h1_l) in &buckets[win] {
                    total_ops += 1;
                    let e_j = h1_l ^ h1_r;
                    if e_j.count_ones() as usize == target_rem_w {
                        let li = (pair_tag >> 8) as usize;
                        let lj = (pair_tag & 0xff) as usize;
                        let mut e_rec = (1u64 << left_cols[li])
                            | (1u64 << left_cols[lj])
                            | (1u64 << right_cols[u])
                            | (1u64 << right_cols[v]);
                        for (idx, &pcol) in pivot_cols.iter().enumerate() {
                            if ((e_j >> idx) & 1) == 1 {
                                e_rec |= 1u64 << pcol;
                            }
                        }
                        let verified =
                            code.syndrome(e_rec) == syndrome && e_rec.count_ones() as usize == w;
                        if verified {
                            return IsdSolveResult {
                                recovered: e_rec,
                                verified: true,
                                iterations: iter,
                                ops: total_ops,
                                wall_us: t0.elapsed().as_secs_f64() * 1e6,
                            };
                        }
                    }
                }
            }
        }
    }

    IsdSolveResult {
        recovered: 0,
        verified: false,
        iterations: max_iters as u64,
        ops: total_ops,
        wall_us: t0.elapsed().as_secs_f64() * 1e6,
    }
}

#[derive(Clone, Debug)]
pub struct Panel1Cell {
    pub n: usize,
    pub k: usize,
    pub w: usize,
    pub instances: usize,
    pub prange_verified: usize,
    pub stern_verified: usize,
    pub exhaustive_space: u128,
    pub prange_mean_iters: f64,
    pub prange_mean_ops: f64,
    pub prange_mean_wall_us: f64,
    pub stern_mean_iters: f64,
    pub stern_mean_ops: f64,
    pub stern_mean_wall_us: f64,
    pub speedup_prange_vs_exhaustive: f64,
    pub speedup_stern_vs_exhaustive: f64,
    pub speedup_stern_vs_prange_ops: f64,
    pub speedup_stern_vs_prange_iters: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1Report {
    pub total_codes: usize,
    pub total_instances: usize,
    pub total_prange_verified: usize,
    pub total_stern_verified: usize,
    pub cells: Vec<Panel1Cell>,
}

#[allow(clippy::too_many_arguments)]
pub fn run_panel1(
    ns: &[usize],
    codes_per_n: usize,
    ws: &[usize],
    stern_p: usize,
    max_prange_iters: usize,
    max_stern_iters: usize,
    rng_codes: &mut SplitMix64,
    rng_prange: &mut SplitMix64,
    rng_stern: &mut SplitMix64,
) -> Panel1Report {
    let mut cells = Vec::new();
    let mut total_codes = 0usize;
    let mut total_instances = 0usize;
    let mut total_prange_verified = 0usize;
    let mut total_stern_verified = 0usize;

    for &n in ns {
        let k = n / 2;
        let mut codes = Vec::with_capacity(codes_per_n);
        for _ in 0..codes_per_n {
            codes.push(BinaryCode::generate_random_full_rank(n, k, rng_codes));
        }
        total_codes += codes.len();

        for &w in ws {
            let mut prange_v = 0usize;
            let mut stern_v = 0usize;
            let mut p_iters = 0.0;
            let mut p_ops = 0.0;
            let mut p_us = 0.0;
            let mut s_iters = 0.0;
            let mut s_ops = 0.0;
            let mut s_us = 0.0;

            for code in &codes {
                let e_star = sample_weight_w_mask(n, w, rng_codes);
                let syn = code.syndrome(e_star);
                let pr = prange_isd_solve(code, syn, w, max_prange_iters, rng_prange);
                let st = stern_isd_solve(code, syn, w, stern_p, max_stern_iters, rng_stern);
                if pr.verified {
                    prange_v += 1;
                }
                if st.verified {
                    stern_v += 1;
                }
                p_iters += pr.iterations as f64;
                p_ops += pr.ops as f64;
                p_us += pr.wall_us;
                s_iters += st.iterations as f64;
                s_ops += st.ops as f64;
                s_us += st.wall_us;
            }
            let cnt = codes.len();
            total_instances += cnt;
            total_prange_verified += prange_v;
            total_stern_verified += stern_v;

            let ex = choose_u128(n as u32, w as u32);
            let pm_iters = p_iters / cnt as f64;
            let pm_ops = p_ops / cnt as f64;
            let pm_us = p_us / cnt as f64;
            let sm_iters = s_iters / cnt as f64;
            let sm_ops = s_ops / cnt as f64;
            let sm_us = s_us / cnt as f64;

            cells.push(Panel1Cell {
                n,
                k,
                w,
                instances: cnt,
                prange_verified: prange_v,
                stern_verified: stern_v,
                exhaustive_space: ex,
                prange_mean_iters: pm_iters,
                prange_mean_ops: pm_ops,
                prange_mean_wall_us: pm_us,
                stern_mean_iters: sm_iters,
                stern_mean_ops: sm_ops,
                stern_mean_wall_us: sm_us,
                speedup_prange_vs_exhaustive: (ex as f64) / pm_ops.max(1.0),
                speedup_stern_vs_exhaustive: (ex as f64) / sm_ops.max(1.0),
                speedup_stern_vs_prange_ops: pm_ops / sm_ops.max(1.0),
                speedup_stern_vs_prange_iters: pm_iters / sm_iters.max(1.0),
            });
        }
    }

    Panel1Report {
        total_codes,
        total_instances,
        total_prange_verified,
        total_stern_verified,
        cells,
    }
}
