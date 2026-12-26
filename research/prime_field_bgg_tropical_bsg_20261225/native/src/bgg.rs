//! Panel 1 — Rectangular BGG / Tate-Resolution Exterior-Algebra Kernel (IDEA-152)
//! Exact F_p graded quotient M_k = (S/I)_k, exact exterior differential matrices
//! d_{k,j}: M_k (x) Lambda^j -> M_{k+1} (x) Lambda^{j-1}, exact d^2 = 0 verification,
//! graded Betti numbers beta_{j, k+j}, and Castelnuovo-Mumford regularity reg(S/I).

use crate::fp::{is_prime_u64, mod_add, mod_inv, mod_mul, mod_neg, mod_sub, Curve, SplitMix64};
use crate::semaev::{fb_vanishing_poly, semaev_s3_raw, semaev_s4_raw, semaev_s4_sym, MPoly};
use std::collections::HashMap;

/// Enumerate all monomials of total degree `deg` in `nvars` variables in deterministic lex order.
pub fn monomials_of_degree(nvars: usize, deg: usize) -> Vec<Vec<u8>> {
    let mut out = Vec::new();
    let mut cur = vec![0u8; nvars];
    fn rec(var: usize, rem: usize, cur: &mut Vec<u8>, out: &mut Vec<Vec<u8>>) {
        let n = cur.len();
        if var + 1 == n {
            cur[var] = rem as u8;
            out.push(cur.clone());
            return;
        }
        for e in (0..=rem).rev() {
            cur[var] = e as u8;
            rec(var + 1, rem - e, cur, out);
        }
    }
    rec(0, deg, &mut cur, &mut out);
    out
}

/// Enumerate exterior basis elements e_{i_1} ^ ... ^ e_{i_j} with 0 <= i_1 < ... < i_j < nvars.
pub fn exterior_basis(nvars: usize, j: usize) -> Vec<Vec<usize>> {
    let mut out = Vec::new();
    let mut cur = Vec::with_capacity(j);
    fn rec(start: usize, nvars: usize, rem: usize, cur: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) {
        if rem == 0 {
            out.push(cur.clone());
            return;
        }
        for i in start..=(nvars - rem) {
            cur.push(i);
            rec(i + 1, nvars, rem - 1, cur, out);
            cur.pop();
        }
    }
    if j <= nvars {
        rec(0, nvars, j, &mut cur, &mut out);
    }
    out
}

/// Exact F_p dense matrix (row-major).
#[derive(Clone, Debug)]
pub struct FpMatrix {
    pub rows: usize,
    pub cols: usize,
    pub p: u64,
    pub data: Vec<u64>,
}

impl FpMatrix {
    pub fn zeros(rows: usize, cols: usize, p: u64) -> Self {
        Self {
            rows,
            cols,
            p,
            data: vec![0u64; rows * cols],
        }
    }

    #[inline]
    pub fn get(&self, r: usize, c: usize) -> u64 {
        self.data[r * self.cols + c]
    }

    #[inline]
    pub fn add_at(&mut self, r: usize, c: usize, val: u64) {
        let idx = r * self.cols + c;
        self.data[idx] = mod_add(self.data[idx], val, self.p);
    }

    /// Sparse-aware exact F_p matrix rank via Gaussian elimination with row-sparsity pivot choice.
    pub fn rank(&self) -> usize {
        if self.rows == 0 || self.cols == 0 {
            return 0;
        }
        let p = self.p;
        // Build sparse rows from the shorter dimension to minimize elimination work
        let transpose = self.rows > self.cols;
        let (nrows, ncols) = if transpose {
            (self.cols, self.rows)
        } else {
            (self.rows, self.cols)
        };
        let mut srows: Vec<Vec<(usize, u64)>> = Vec::with_capacity(nrows);
        if !transpose {
            for r in 0..self.rows {
                let mut v = Vec::new();
                let base = r * self.cols;
                for c in 0..self.cols {
                    let val = self.data[base + c];
                    if val != 0 {
                        v.push((c, val));
                    }
                }
                if !v.is_empty() {
                    srows.push(v);
                }
            }
        } else {
            for c in 0..self.cols {
                let mut v = Vec::new();
                for r in 0..self.rows {
                    let val = self.data[r * self.cols + c];
                    if val != 0 {
                        v.push((r, val));
                    }
                }
                if !v.is_empty() {
                    srows.push(v);
                }
            }
        }
        // Sort sparse rows by increasing nnz so sparse rows become pivots first!
        srows.sort_unstable_by_key(Vec::len);

        let mut pivots: Vec<Option<Vec<(usize, u64)>>> = vec![None; ncols];
        let mut work = vec![0u64; ncols];
        let mut rank = 0usize;

        for row in srows {
            let mut min_c = ncols;
            let mut max_c = 0usize;
            for (c, val) in row {
                work[c] = mod_add(work[c], val, p);
                if c < min_c {
                    min_c = c;
                }
                if c > max_c {
                    max_c = c;
                }
            }
            if min_c == ncols {
                continue;
            }
            let mut c = min_c;
            while c <= max_c {
                let v = work[c];
                if v == 0 {
                    c += 1;
                    continue;
                }
                if let Some(ref prow) = pivots[c] {
                    work[c] = 0;
                    for &(pc, pval) in prow.iter().skip(1) {
                        work[pc] = mod_sub(work[pc], mod_mul(v, pval, p), p);
                        if pc > max_c {
                            max_c = pc;
                        }
                    }
                    c += 1;
                } else {
                    let inv = mod_inv(v, p).unwrap();
                    let mut new_row = Vec::new();
                    for (tc, wval) in work.iter_mut().enumerate().take(max_c + 1).skip(c) {
                        if *wval != 0 {
                            new_row.push((tc, mod_mul(*wval, inv, p)));
                            *wval = 0;
                        }
                    }
                    pivots[c] = Some(new_row);
                    rank += 1;
                    break;
                }
            }
            // Clear any remaining nonzeros if row reduced to 0 (already cleared when pivot created)
            for wval in work.iter_mut().take(max_c + 1).skip(min_c) {
                *wval = 0;
            }
        }
        rank
    }

    /// Verify `self * rhs == 0 (mod p)` identically across every entry.
    pub fn mul_is_zero(&self, rhs: &Self) -> bool {
        assert_eq!(self.cols, rhs.rows);
        assert_eq!(self.p, rhs.p);
        let p = self.p;
        // Pre-index nonzero entries of each row of `self` for fast exact check
        let mut row_nz: Vec<Vec<(usize, u64)>> = Vec::with_capacity(self.rows);
        for r in 0..self.rows {
            let mut v = Vec::new();
            for k in 0..self.cols {
                let val = self.get(r, k);
                if val != 0 {
                    v.push((k, val));
                }
            }
            row_nz.push(v);
        }
        for nz in &row_nz {
            if nz.is_empty() {
                continue;
            }
            for c in 0..rhs.cols {
                let mut acc = 0u64;
                for &(k, aval) in nz {
                    let bval = rhs.get(k, c);
                    if bval != 0 {
                        acc = mod_add(acc, mod_mul(aval, bval, p), p);
                    }
                }
                if acc != 0 {
                    return false;
                }
            }
        }
        true
    }
}

/// Graded quotient piece M_k = (S / I)_k with exact normal-form projection table.
#[derive(Clone, Debug)]
pub struct QuotientSlice {
    pub deg: usize,
    pub nvars: usize,
    pub p: u64,
    pub all_mons: Vec<Vec<u8>>,
    pub mon_to_idx: HashMap<Vec<u8>, usize>,
    /// Indices into `all_mons` forming the exact F_p basis of M_k = S_k / I_k.
    pub basis_cols: Vec<usize>,
    /// For each monomial index `col` in S_k, its sparse normal form in M_k: `Vec<(basis_pos, coeff)>`.
    pub proj: Vec<Vec<(usize, u64)>>,
}

impl QuotientSlice {
    pub fn dim(&self) -> usize {
        self.basis_cols.len()
    }

    pub fn build(nvars: usize, deg: usize, p: u64, gens: &[MPoly]) -> Self {
        let all_mons = monomials_of_degree(nvars, deg);
        let ncols = all_mons.len();
        let mut mon_to_idx = HashMap::with_capacity(ncols * 2);
        for (i, m) in all_mons.iter().enumerate() {
            mon_to_idx.insert(m.clone(), i);
        }

        // Build Macaulay rows for I_deg = sum_t S_{deg - deg(F_t)} * F_t
        let mut rows: Vec<Vec<(usize, u64)>> = Vec::new();
        for g in gens {
            let gd = g.total_degree();
            if gd > deg {
                continue;
            }
            let mults = monomials_of_degree(nvars, deg - gd);
            for mu in &mults {
                let mut row = Vec::with_capacity(g.terms.len());
                for (ge, &gc) in &g.terms {
                    let mut prod = vec![0u8; nvars];
                    for v in 0..nvars {
                        prod[v] = mu[v] + ge[v];
                    }
                    let col = mon_to_idx[&prod];
                    row.push((col, gc));
                }
                row.sort_unstable_by_key(|&(c, _)| c);
                rows.push(row);
            }
        }

        // Compute exact RREF over F_p using pivot-indexed dense-work elimination (O(rows * ncols), guaranteed termination)
        let mut pivot_row_for_col: Vec<Option<Vec<(usize, u64)>>> = vec![None; ncols];
        let mut work = vec![0u64; ncols];

        for row in rows {
            for (c, val) in row {
                work[c] = mod_add(work[c], val, p);
            }
            for c in 0..ncols {
                let v = work[c];
                if v == 0 {
                    continue;
                }
                if let Some(ref prow) = pivot_row_for_col[c] {
                    for &(pc, pval) in prow {
                        work[pc] = mod_sub(work[pc], mod_mul(v, pval, p), p);
                    }
                } else {
                    let inv = mod_inv(v, p).unwrap();
                    let mut new_row = Vec::new();
                    for (tc, &wval) in work.iter().enumerate().skip(c) {
                        if wval != 0 {
                            new_row.push((tc, mod_mul(wval, inv, p)));
                        }
                    }
                    pivot_row_for_col[c] = Some(new_row);
                    break;
                }
            }
            work.fill(0);
        }

        // Back-substitute pivots from right to left to get exact RREF
        let pivot_cols: Vec<usize> = (0..ncols)
            .filter(|&c| pivot_row_for_col[c].is_some())
            .collect();
        for &pc in pivot_cols.iter().rev() {
            let prow = pivot_row_for_col[pc].take().unwrap();
            let mut acc_map: HashMap<usize, u64> = HashMap::new();
            acc_map.insert(pc, 1);
            for &(c, val) in &prow {
                if c == pc {
                    continue;
                }
                if let Some(ref lower) = pivot_row_for_col[c] {
                    for &(lc, lval) in lower {
                        if lc == c {
                            continue;
                        }
                        let e = acc_map.entry(lc).or_insert(0);
                        *e = mod_sub(*e, mod_mul(val, lval, p), p);
                    }
                } else {
                    let e = acc_map.entry(c).or_insert(0);
                    *e = mod_add(*e, val, p);
                }
            }
            let mut reduced: Vec<(usize, u64)> = acc_map
                .into_iter()
                .filter(|&(_, v)| v != 0)
                .collect();
            reduced.sort_unstable_by_key(|&(c, _)| c);
            pivot_row_for_col[pc] = Some(reduced);
        }

        // Non-pivot columns form the exact basis of M_deg = S_deg / I_deg
        let mut basis_cols = Vec::new();
        let mut col_to_basis = vec![None; ncols];
        for (c, prow) in pivot_row_for_col.iter().enumerate() {
            if prow.is_none() {
                col_to_basis[c] = Some(basis_cols.len());
                basis_cols.push(c);
            }
        }

        // Exact projection table proj[col] -> sparse vector in M_deg
        let mut proj = vec![Vec::new(); ncols];
        for c in 0..ncols {
            if let Some(bpos) = col_to_basis[c] {
                proj[c].push((bpos, 1));
            } else if let Some(ref prow) = pivot_row_for_col[c] {
                for &(nc, nval) in prow {
                    if nc != c {
                        let bpos = col_to_basis[nc].expect("RREF tail must be non-pivot");
                        proj[c].push((bpos, mod_neg(nval, p)));
                    }
                }
            }
        }

        Self {
            deg,
            nvars,
            p,
            all_mons,
            mon_to_idx,
            basis_cols,
            proj,
        }
    }
}

/// Construct the exact BGG differential matrix d_{k, j}: M_k (x) Lambda^j -> M_{k+1} (x) Lambda^{j-1}.
pub fn build_bgg_diff(mk: &QuotientSlice, mk1: &QuotientSlice, j: usize) -> FpMatrix {
    let nvars = mk.nvars;
    let p = mk.p;
    assert!(j >= 1 && j <= nvars);
    let ext_src = exterior_basis(nvars, j);
    let ext_dst = exterior_basis(nvars, j - 1);
    let mut dst_ext_idx: HashMap<Vec<usize>, usize> = HashMap::with_capacity(ext_dst.len() * 2);
    for (idx, e) in ext_dst.iter().enumerate() {
        dst_ext_idx.insert(e.clone(), idx);
    }

    let dim_k = mk.dim();
    let dim_k1 = mk1.dim();
    let cols = dim_k * ext_src.len();
    let rows = dim_k1 * ext_dst.len();
    let mut mat = FpMatrix::zeros(rows, cols, p);

    for (b_idx, &mon_col) in mk.basis_cols.iter().enumerate() {
        let base_mon = &mk.all_mons[mon_col];
        for (e_idx, ext_el) in ext_src.iter().enumerate() {
            let col = b_idx * ext_src.len() + e_idx;
            for (r, &var_idx) in ext_el.iter().enumerate() {
                let mut prod_mon = base_mon.clone();
                prod_mon[var_idx] += 1;
                let prod_col = mk1.mon_to_idx[&prod_mon];
                let mut sub_ext = Vec::with_capacity(j - 1);
                for (t, &v) in ext_el.iter().enumerate() {
                    if t != r {
                        sub_ext.push(v);
                    }
                }
                let dst_e = dst_ext_idx[&sub_ext];
                let neg = (r % 2) == 1;
                for &(dst_b, coeff) in &mk1.proj[prod_col] {
                    let signed_c = if neg { mod_neg(coeff, p) } else { coeff };
                    let row = dst_b * ext_dst.len() + dst_e;
                    mat.add_at(row, col, signed_c);
                }
            }
        }
    }
    mat
}

#[derive(Clone, Debug)]
pub struct BggAnalysis {
    pub nvars: usize,
    pub max_strand: usize,
    pub hilbert_dims: Vec<usize>,
    /// Betti numbers indexed by `(strand k, homological degree j) -> beta_{j, k+j}`.
    pub betti: Vec<(usize, usize, usize)>,
    pub regularity: usize,
    pub d2_checks: usize,
    pub d2_zeros: usize,
}

/// Analyze exact BGG complex of M = S / I over F_p for strands k = 0..=max_strand.
pub fn analyze_bgg_ideal(nvars: usize, p: u64, gens: &[MPoly], max_strand: usize) -> BggAnalysis {
    // Need slices up to degree max_strand + 1 for d_{max_strand, j}
    let mut slices = Vec::with_capacity(max_strand + 2);
    for deg in 0..=(max_strand + 1) {
        slices.push(QuotientSlice::build(nvars, deg, p, gens));
    }
    let hilbert_dims: Vec<usize> = slices.iter().map(QuotientSlice::dim).collect();

    // Build differentials d_{k, j} for k in 0..=max_strand, j in 1..=nvars
    // Compute exact ranks and verify d_{k+1, j-1} o d_{k, j} == 0 for every valid pair!
    let mut diffs: Vec<Vec<Option<FpMatrix>>> = vec![vec![None; nvars + 1]; max_strand + 1];
    let mut ranks: Vec<Vec<usize>> = vec![vec![0; nvars + 2]; max_strand + 2];

    for k in 0..=max_strand {
        for j in 1..=nvars {
            let d_kj = build_bgg_diff(&slices[k], &slices[k + 1], j);
            ranks[k][j] = d_kj.rank();
            diffs[k][j] = Some(d_kj);
        }
    }

    let mut d2_checks = 0usize;
    let mut d2_zeros = 0usize;
    for k in 0..max_strand {
        for j in 2..=nvars {
            let d_cur = diffs[k][j].as_ref().unwrap();
            let d_next = diffs[k + 1][j - 1].as_ref().unwrap();
            d2_checks += 1;
            if d_next.mul_is_zero(d_cur) {
                d2_zeros += 1;
            }
        }
    }

    // Compute exact BGG cohomology H_{k, j} = dim ker(d_{k, j}) - dim im(d_{k-1, j+1})
    let mut betti = Vec::new();
    let mut regularity = 0usize;
    for k in 0..=max_strand {
        for j in 0..=nvars {
            let ext_dim = exterior_basis(nvars, j).len();
            let total_dim = slices[k].dim() * ext_dim;
            let rk_out = if j == 0 { 0 } else { ranks[k][j] };
            let ker_dim = total_dim - rk_out;
            let im_dim = if k == 0 || j == nvars {
                0
            } else {
                ranks[k - 1][j + 1]
            };
            assert!(
                ker_dim >= im_dim,
                "complex exactness violated at k={k}, j={j}: ker={ker_dim} < im={im_dim}"
            );
            let h_kj = ker_dim - im_dim;
            if h_kj > 0 {
                betti.push((k, j, h_kj));
                if k > regularity {
                    regularity = k;
                }
            }
        }
    }

    BggAnalysis {
        nvars,
        max_strand,
        hilbert_dims,
        betti,
        regularity,
        d2_checks,
        d2_zeros,
    }
}

fn random_homog_poly(nvars: usize, deg: usize, p: u64, rng: &mut SplitMix64) -> MPoly {
    let mons = monomials_of_degree(nvars, deg);
    let mut poly = MPoly::zero(nvars, p);
    for m in mons {
        let c = 1 + rng.gen_range(p - 1);
        poly.add_term(m, c);
    }
    poly
}

#[derive(Clone, Debug)]
pub struct Panel1CurveRecord {
    pub p: u64,
    pub bits: u32,
    pub j_class: String,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub reg_s3_hyp: usize,
    pub reg_s3_fb_ci: usize,
    pub reg_s4_sym_hyp: usize,
    pub reg_s4_sym_ci: usize,
    pub reg_s4_raw_fb_ci: usize,
    pub reg_null_s3_fb_ci: usize,
    pub reg_null_s4_sym_ci: usize,
    pub reg_null_s4_raw_fb_ci: usize,
    pub reg_split_s3_fb: usize,
    pub reg_split_s4_sym: usize,
    pub betti_match_s3_fb: bool,
    pub betti_match_s4_sym: bool,
    pub betti_match_s4_raw: bool,
    pub d2_checks: usize,
    pub d2_zeros: usize,
}

#[derive(Clone, Debug)]
pub struct Panel1Summary {
    pub curve_count: usize,
    pub j0_count: usize,
    pub j1728_count: usize,
    pub generic_count: usize,
    pub total_d2_checks: usize,
    pub total_d2_zeros: usize,
    pub d2_zero_rate: f64,
    pub curve_reg_drop_count: usize,
    pub betti_exact_match_count: usize,
    pub planted_split_drop_count: usize,
    pub planted_split_s3_reg_drop_delta: usize,
    pub planted_split_s4_reg_drop_delta: usize,
    pub records: Vec<Panel1CurveRecord>,
}

fn pick_prime_at_bits(bits: u32, offset: u64) -> u64 {
    let mut cand = (1u64 << bits) + 1 + 2 * offset;
    if cand.is_multiple_of(2) {
        cand += 1;
    }
    while !is_prime_u64(cand) {
        cand += 2;
    }
    cand
}

fn find_panel1_curves(seed: u64) -> Vec<(u32, String, Curve, u64)> {
    let mut rng = SplitMix64::new(seed);
    let bit_bands = [10u32, 12, 14, 16, 18];
    let mut out = Vec::new();

    // 8 j=0 prime-order curves across 10..18b (only 6 isomorphism classes b = g^k mod p)
    for idx in 0..8usize {
        let bits = bit_bands[idx % bit_bands.len()];
        let mut off = (idx as u64) * 17;
        'search_j0: loop {
            let p = pick_prime_at_bits(bits, off);
            off += 1;
            if p % 3 != 1 {
                continue;
            }
            let g = crate::fp::primitive_root(p);
            let mut b = 1u64;
            for _ in 0..6 {
                if let Some(c) = Curve::new(p, 0, b) {
                    let n = c.order_exact();
                    if is_prime_u64(n) {
                        out.push((bits, "j0".to_string(), c, n));
                        break 'search_j0;
                    }
                }
                b = mod_mul(b, g, p);
            }
        }
    }

    // 8 j=1728 minimal-cofactor prime-subgroup curves across 10..18b (4 isomorphism classes a = g^k)
    for idx in 0..8usize {
        let bits = bit_bands[idx % bit_bands.len()];
        let mut off = 200 + (idx as u64) * 19;
        'search_j1728: loop {
            let p = pick_prime_at_bits(bits, off);
            off += 1;
            if p % 4 != 1 {
                continue;
            }
            let g = crate::fp::primitive_root(p);
            let mut a = 1u64;
            for _ in 0..4 {
                if let Some(c) = Curve::new(p, a, 0) {
                    let n = c.order_exact();
                    if (n.is_multiple_of(2) && is_prime_u64(n / 2))
                        || (n.is_multiple_of(4) && is_prime_u64(n / 4))
                    {
                        out.push((bits, "j1728".to_string(), c, n));
                        break 'search_j1728;
                    }
                }
                a = mod_mul(a, g, p);
            }
        }
    }

    // 16 generic-j prime-order curves across 10..18b
    for idx in 0..16usize {
        let bits = bit_bands[idx % bit_bands.len()];
        let mut off = 400 + (idx as u64) * 23;
        'search_gen: loop {
            let p = pick_prime_at_bits(bits, off);
            off += 1;
            for _ in 0..64 {
                let a = 1 + rng.gen_range(p - 1);
                let b = 1 + rng.gen_range(p - 1);
                if let Some(c) = Curve::new(p, a, b) {
                    let n = c.order_exact();
                    if is_prime_u64(n) {
                        out.push((bits, "generic".to_string(), c, n));
                        break 'search_gen;
                    }
                }
            }
        }
    }

    out
}

pub fn run_panel1(seed: u64) -> Panel1Summary {
    let curves = find_panel1_curves(seed);
    let mut rng = SplitMix64::new(seed ^ 0xb660_0001);
    let mut records = Vec::with_capacity(curves.len());

    let mut total_d2_checks = 0usize;
    let mut total_d2_zeros = 0usize;
    let mut curve_reg_drop_count = 0usize;
    let mut betti_exact_match_count = 0usize;
    let mut planted_split_drop_count = 0usize;
    let mut j0_count = 0usize;
    let mut j1728_count = 0usize;
    let mut generic_count = 0usize;

    for (bits, j_class, curve, order) in curves {
        match j_class.as_str() {
            "j0" => j0_count += 1,
            "j1728" => j1728_count += 1,
            _ => generic_count += 1,
        }
        let p = curve.p;
        // Pick two distinct non-2-torsion factor-base x-coordinates on E(F_p)
        let mut fb_roots = Vec::new();
        for x in 1..p {
            if curve.lift_x_canonical(x).is_some() {
                fb_roots.push(x);
                if fb_roots.len() == 2 {
                    break;
                }
            }
        }
        let x_target = (fb_roots[1] + 7) % p;

        // 1. Homogenized S_3 hypersurface (deg 4 in 4 vars) & S_3 + f_B complete intersection (4, 2, 2)
        let s3_h = semaev_s3_raw(curve).homogenize(4);
        let fb1_h = fb_vanishing_poly(3, 0, &fb_roots, p).homogenize(2);
        let fb2_h = fb_vanishing_poly(3, 1, &fb_roots, p).homogenize(2);

        let a_s3_hyp = analyze_bgg_ideal(4, p, std::slice::from_ref(&s3_h), 4);
        let a_s3_fb = analyze_bgg_ideal(4, p, &[s3_h, fb1_h.clone(), fb2_h.clone()], 6);

        // 2. Homogenized symmetric S_4 (deg 4 in 5 vars) & S_4_sym + quadratic constraint (4, 2)
        // Note: max_strand=4 verifies exact reg=3 for (4) and exact reg=4 (H_{4,2}=1) for (4,2)
        // plus exact reg drop 4 -> 3 on planted_reducible_ctrl (L*C_3, L*L_1).
        let s4_sym_h = semaev_s4_sym(curve).homogenize(4);
        let q5 = random_homog_poly(5, 2, p, &mut rng);
        let a_s4_sym_hyp = analyze_bgg_ideal(5, p, std::slice::from_ref(&s4_sym_h), 4);
        let a_s4_sym_ci = analyze_bgg_ideal(5, p, &[s4_sym_h, q5], 4);

        // 3. Homogenized raw S_4(x_1, x_2, x_3, x_R) + f_B(x_1) + f_B(x_2) (degs 12, 2, 2 in 4 vars)
        let s4_spec = semaev_s4_raw(curve).specialize_last(x_target);
        let s4_raw_deg = s4_spec.total_degree();
        let s4_raw_h = s4_spec.homogenize(s4_raw_deg);
        let a_s4_raw_fb = analyze_bgg_ideal(4, p, &[s4_raw_h, fb1_h.clone(), fb2_h.clone()], s4_raw_deg + 2);

        // 4. Matched generic regular-sequence nulls of identical degrees
        let null_4 = random_homog_poly(4, 4, p, &mut rng);
        let null_2a = random_homog_poly(4, 2, p, &mut rng);
        let null_2b = random_homog_poly(4, 2, p, &mut rng);
        let a_null_s3_fb = analyze_bgg_ideal(4, p, &[null_4, null_2a, null_2b], 6);

        let null5_4 = random_homog_poly(5, 4, p, &mut rng);
        let null5_2 = random_homog_poly(5, 2, p, &mut rng);
        let a_null_s4_sym = analyze_bgg_ideal(5, p, &[null5_4, null5_2], 4);

        // Matched generic null of degrees (s4_raw_deg, 2, 2) using dense random degree-12 + 2 quadratics
        let null_12 = {
            // Fast sparse-generic degree-12 hypersurface: sum of 12th powers + random cross terms
            let mut f = MPoly::zero(4, p);
            for v in 0..4 {
                let mut e = vec![0u8; 4];
                e[v] = s4_raw_deg as u8;
                f.add_term(e, 1 + rng.gen_range(p - 1));
            }
            for _ in 0..32 {
                let mut e = vec![0u8; 4];
                let mut rem = s4_raw_deg;
                for slot in e.iter_mut().take(3) {
                    let take = rng.gen_range((rem + 1) as u64) as usize;
                    *slot = take as u8;
                    rem -= take;
                }
                e[3] = rem as u8;
                f.add_term(e, 1 + rng.gen_range(p - 1));
            }
            f
        };
        let a_null_s4_raw = analyze_bgg_ideal(4, p, &[null_12, fb1_h.clone(), fb2_h.clone()], s4_raw_deg + 2);

        // 5. Positive control: planted reducible/split ideals sharing a common linear factor L!
        let l4 = random_homog_poly(4, 1, p, &mut rng);
        let c3_4 = random_homog_poly(4, 3, p, &mut rng);
        let l1_4 = random_homog_poly(4, 1, p, &mut rng);
        let r2_4 = random_homog_poly(4, 2, p, &mut rng);
        let split_f1 = l4.mul(&c3_4);
        let split_f2 = l4.mul(&l1_4);
        let a_split_s3 = analyze_bgg_ideal(4, p, &[split_f1, split_f2, r2_4], 6);

        let l5 = random_homog_poly(5, 1, p, &mut rng);
        let c3_5 = random_homog_poly(5, 3, p, &mut rng);
        let l1_5 = random_homog_poly(5, 1, p, &mut rng);
        let a_split_s4 = analyze_bgg_ideal(5, p, &[l5.mul(&c3_5), l5.mul(&l1_5)], 4);

        let checks_c = a_s3_hyp.d2_checks
            + a_s3_fb.d2_checks
            + a_s4_sym_hyp.d2_checks
            + a_s4_sym_ci.d2_checks
            + a_s4_raw_fb.d2_checks
            + a_null_s3_fb.d2_checks
            + a_null_s4_sym.d2_checks
            + a_null_s4_raw.d2_checks
            + a_split_s3.d2_checks
            + a_split_s4.d2_checks;
        let zeros_c = a_s3_hyp.d2_zeros
            + a_s3_fb.d2_zeros
            + a_s4_sym_hyp.d2_zeros
            + a_s4_sym_ci.d2_zeros
            + a_s4_raw_fb.d2_zeros
            + a_null_s3_fb.d2_zeros
            + a_null_s4_sym.d2_zeros
            + a_null_s4_raw.d2_zeros
            + a_split_s3.d2_zeros
            + a_split_s4.d2_zeros;
        total_d2_checks += checks_c;
        total_d2_zeros += zeros_c;

        let any_drop = a_s3_fb.regularity < a_null_s3_fb.regularity
            || a_s4_sym_ci.regularity < a_null_s4_sym.regularity
            || a_s4_raw_fb.regularity < a_null_s4_raw.regularity
            || a_s3_hyp.regularity < 3
            || a_s4_sym_hyp.regularity < 3;
        if any_drop {
            curve_reg_drop_count += 1;
        }

        let bm_s3 = a_s3_fb.betti == a_null_s3_fb.betti;
        let bm_s4s = a_s4_sym_ci.betti == a_null_s4_sym.betti;
        let bm_s4r = a_s4_raw_fb.betti == a_null_s4_raw.betti;
        if bm_s3 && bm_s4s && bm_s4r {
            betti_exact_match_count += 1;
        }

        if a_split_s3.regularity < a_null_s3_fb.regularity
            && a_split_s4.regularity < a_null_s4_sym.regularity
        {
            planted_split_drop_count += 1;
        }

        records.push(Panel1CurveRecord {
            p,
            bits,
            j_class,
            a: curve.a,
            b: curve.b,
            order,
            reg_s3_hyp: a_s3_hyp.regularity,
            reg_s3_fb_ci: a_s3_fb.regularity,
            reg_s4_sym_hyp: a_s4_sym_hyp.regularity,
            reg_s4_sym_ci: a_s4_sym_ci.regularity,
            reg_s4_raw_fb_ci: a_s4_raw_fb.regularity,
            reg_null_s3_fb_ci: a_null_s3_fb.regularity,
            reg_null_s4_sym_ci: a_null_s4_sym.regularity,
            reg_null_s4_raw_fb_ci: a_null_s4_raw.regularity,
            reg_split_s3_fb: a_split_s3.regularity,
            reg_split_s4_sym: a_split_s4.regularity,
            betti_match_s3_fb: bm_s3,
            betti_match_s4_sym: bm_s4s,
            betti_match_s4_raw: bm_s4r,
            d2_checks: checks_c,
            d2_zeros: zeros_c,
        });
    }

    let s3_delta = records[0]
        .reg_null_s3_fb_ci
        .saturating_sub(records[0].reg_split_s3_fb);
    let s4_delta = records[0]
        .reg_null_s4_sym_ci
        .saturating_sub(records[0].reg_split_s4_sym);

    Panel1Summary {
        curve_count: records.len(),
        j0_count,
        j1728_count,
        generic_count,
        total_d2_checks,
        total_d2_zeros,
        d2_zero_rate: (total_d2_zeros as f64) / (total_d2_checks as f64),
        curve_reg_drop_count,
        betti_exact_match_count,
        planted_split_drop_count,
        planted_split_s3_reg_drop_delta: s3_delta,
        planted_split_s4_reg_drop_delta: s4_delta,
        records,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_bgg_exactness_and_reducible_drop() {
        let p = 1009;
        let curve = Curve::new(p, 7, 11).unwrap();
        let s3_h = semaev_s3_raw(curve).homogenize(4);
        let fb1 = fb_vanishing_poly(3, 0, &[1, 2], p).homogenize(2);
        let fb2 = fb_vanishing_poly(3, 1, &[1, 2], p).homogenize(2);
        let res = analyze_bgg_ideal(4, p, &[s3_h, fb1, fb2], 6);
        assert_eq!(res.d2_checks, res.d2_zeros);
        assert!(res.d2_checks > 0);
        assert_eq!(res.regularity, 5);
        // Exact Koszul Betti table for degrees (4, 2, 2):
        // (k=0,j=0):1, (k=1,j=1):2, (k=2,j=2):1, (k=3,j=1):1, (k=4,j=2):2, (k=5,j=3):1
        assert_eq!(
            res.betti,
            vec![(0, 0, 1), (1, 1, 2), (2, 2, 1), (3, 1, 1), (4, 2, 2), (5, 3, 1)]
        );

        // Positive control: shared linear factor L drops regularity 5 -> 4
        let mut rng = SplitMix64::new(42);
        let l = random_homog_poly(4, 1, p, &mut rng);
        let c3 = random_homog_poly(4, 3, p, &mut rng);
        let l1 = random_homog_poly(4, 1, p, &mut rng);
        let r2 = random_homog_poly(4, 2, p, &mut rng);
        let split = analyze_bgg_ideal(4, p, &[l.mul(&c3), l.mul(&l1), r2], 6);
        assert_eq!(split.d2_checks, split.d2_zeros);
        assert_eq!(split.regularity, 4);
    }
}
