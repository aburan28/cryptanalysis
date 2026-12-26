//! Gebauer-Moller Iterative F4 Grevlex Elimination Engine and Zero-Dimensional
//! FGLM (`grevlex -> lex`) + Cantor-Zassenhaus Operational Triangular Root Extractor.
//!
//! Performs exact Macaulay matrix reductions over `F_p` with zero coordinate-cube
//! assignment search, charging every non-trivial field multiplication and inversion.

use std::cmp::Ordering;

use crate::ec::{
    OpCounter, SplitMix64, cz_extract_fp_roots, fp_add, fp_inv, fp_mul, fp_sub, poly_eval,
    poly_gcd, poly_trim,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Mon<const N: usize>(pub [u8; N]);

impl<const N: usize> Mon<N> {
    pub const fn zero() -> Self {
        Self([0u8; N])
    }

    #[inline]
    pub fn deg(&self) -> u16 {
        let mut s = 0u16;
        for &e in &self.0 {
            s += e as u16;
        }
        s
    }

    #[inline]
    pub fn mul(&self, other: &Self) -> Self {
        let mut out = [0u8; N];
        for (idx, dst) in out.iter_mut().enumerate() {
            *dst = self.0[idx] + other.0[idx];
        }
        Self(out)
    }

    #[inline]
    pub fn lcm(&self, other: &Self) -> Self {
        let mut out = [0u8; N];
        for (idx, dst) in out.iter_mut().enumerate() {
            *dst = self.0[idx].max(other.0[idx]);
        }
        Self(out)
    }

    #[inline]
    pub fn divides(&self, other: &Self) -> bool {
        for i in 0..N {
            if self.0[i] > other.0[i] {
                return false;
            }
        }
        true
    }

    #[inline]
    pub fn div(&self, divisor: &Self) -> Self {
        let mut out = [0u8; N];
        for (idx, dst) in out.iter_mut().enumerate() {
            *dst = self.0[idx] - divisor.0[idx];
        }
        Self(out)
    }

    #[inline]
    pub fn coprime(&self, other: &Self) -> bool {
        for i in 0..N {
            if self.0[i] != 0 && other.0[i] != 0 {
                return false;
            }
        }
        true
    }

    /// Graded reverse lexicographic order (`x_0 > x_1 > ... > x_{N-1}`).
    #[inline]
    pub fn cmp_grevlex(&self, other: &Self) -> Ordering {
        let d1 = self.deg();
        let d2 = other.deg();
        if d1 != d2 {
            return d1.cmp(&d2);
        }
        for i in (0..N).rev() {
            if self.0[i] != other.0[i] {
                return other.0[i].cmp(&self.0[i]);
            }
        }
        Ordering::Equal
    }

    /// Pure lexicographic order (`x_0 > x_1 > ... > x_{N-1}`).
    #[inline]
    pub fn cmp_lex(&self, other: &Self) -> Ordering {
        for i in 0..N {
            if self.0[i] != other.0[i] {
                return self.0[i].cmp(&other.0[i]);
            }
        }
        Ordering::Equal
    }
}

/// Monic polynomial stored in descending `grevlex` order (`terms[0].0` is `LM`).
#[derive(Clone, Debug)]
pub struct GPoly<const N: usize> {
    pub terms: Vec<(Mon<N>, u64)>,
}

impl<const N: usize> GPoly<N> {
    pub fn from_terms_grevlex(mut raw: Vec<(Mon<N>, u64)>, p: u64, ops: &mut OpCounter) -> Self {
        for (_, c) in &mut raw {
            *c %= p;
        }
        raw.retain(|&(_, c)| c != 0);
        raw.sort_unstable_by(|a, b| b.0.cmp_grevlex(&a.0));
        let mut merged: Vec<(Mon<N>, u64)> = Vec::with_capacity(raw.len());
        for (m, c) in raw {
            if let Some(last) = merged.last_mut() {
                if last.0 == m {
                    last.1 = fp_add(last.1, c, p);
                    if last.1 == 0 {
                        merged.pop();
                    }
                    continue;
                }
            }
            merged.push((m, c));
        }
        if !merged.is_empty() && merged[0].1 != 1 {
            let inv = fp_inv(merged[0].1, p, ops);
            merged[0].1 = 1;
            for (_, c) in merged.iter_mut().skip(1) {
                *c = fp_mul(*c, inv, p, ops);
            }
        }
        Self { terms: merged }
    }

    #[inline]
    pub fn is_zero(&self) -> bool {
        self.terms.is_empty()
    }

    #[inline]
    pub fn lm(&self) -> Mon<N> {
        self.terms[0].0
    }

    pub fn mul_mon(&self, m: Mon<N>) -> Vec<(Mon<N>, u64)> {
        self.terms.iter().map(|&(mi, ci)| (mi.mul(&m), ci)).collect()
    }

    pub fn eval_at(&self, pt: &[u64; N], p: u64, ops: &mut OpCounter) -> u64 {
        let mut total = 0u64;
        for &(m, c) in &self.terms {
            let mut prod = c;
            for (v_idx, &exp) in m.0.iter().enumerate() {
                for _ in 0..exp {
                    prod = fp_mul(prod, pt[v_idx], p, ops);
                }
            }
            total = fp_add(total, prod, p);
        }
        total
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct F4Stats {
    pub max_handled_deg: u16,
    pub max_matrix_cols: usize,
    pub max_matrix_rows: usize,
    pub reduced_pairs: usize,
    pub f4_steps: usize,
}

/// Merge raw `(Mon, coeff)` terms in descending `grevlex` order without monic rescaling.
pub fn merge_grevlex_unscaled<const N: usize>(mut raw: Vec<(Mon<N>, u64)>, p: u64) -> Vec<(Mon<N>, u64)> {
    raw.retain(|&(_, c)| c % p != 0);
    raw.sort_unstable_by(|a, b| b.0.cmp_grevlex(&a.0));
    let mut out: Vec<(Mon<N>, u64)> = Vec::with_capacity(raw.len());
    for (m, c) in raw {
        let cm = c % p;
        if let Some(last) = out.last_mut() {
            if last.0 == m {
                last.1 = fp_add(last.1, cm, p);
                if last.1 == 0 {
                    out.pop();
                }
                continue;
            }
        }
        out.push((m, cm));
    }
    out
}

pub fn normal_form_unscaled<const N: usize>(
    raw: Vec<(Mon<N>, u64)>,
    basis: &[GPoly<N>],
    p: u64,
    ops: &mut OpCounter,
) -> Vec<(Mon<N>, u64)> {
    let mut work = merge_grevlex_unscaled(raw, p);
    let mut remainder: Vec<(Mon<N>, u64)> = Vec::new();
    while !work.is_empty() {
        let (lead_m, lead_c) = work[0];
        if let Some(g) = basis.iter().find(|g| g.lm().divides(&lead_m)) {
            let shift = lead_m.div(&g.lm());
            // Subtract lead_c * shift * g from work
            let mut next_work = Vec::with_capacity(work.len() + g.terms.len());
            next_work.extend_from_slice(&work[1..]);
            for &(gm, gc) in g.terms.iter().skip(1) {
                let prod = fp_mul(lead_c, gc, p, ops);
                next_work.push((gm.mul(&shift), p - prod));
            }
            work = merge_grevlex_unscaled(next_work, p);
        } else {
            remainder.push((lead_m, lead_c));
            work.remove(0);
        }
    }
    remainder
}

fn interreduce_grevlex_basis<const N: usize>(
    mut gens: Vec<GPoly<N>>,
    p: u64,
    ops: &mut OpCounter,
) -> Vec<GPoly<N>> {
    gens.retain(|g| !g.is_zero());
    // Sort ascending by LM so minimal LMs come first
    gens.sort_by(|a, b| a.lm().cmp_grevlex(&b.lm()));
    let mut minimal: Vec<GPoly<N>> = Vec::with_capacity(gens.len());
    for g in gens {
        if g.lm() == Mon::zero() {
            return vec![GPoly {
                terms: vec![(Mon::zero(), 1)],
            }];
        }
        if minimal.iter().any(|m| m.lm().divides(&g.lm())) {
            continue;
        }
        minimal.push(g);
    }
    // Tail-reduce each element against all others
    let mut reduced: Vec<GPoly<N>> = Vec::with_capacity(minimal.len());
    for i in 0..minimal.len() {
        let mut others: Vec<GPoly<N>> = Vec::with_capacity(minimal.len() - 1);
        for (j, gj) in minimal.iter().enumerate() {
            if j != i {
                others.push(gj.clone());
            }
        }
        for prev in &reduced {
            others.push(prev.clone());
        }
        let nf = normal_form_unscaled(minimal[i].terms.clone(), &others, p, ops);
        let gp = GPoly::from_terms_grevlex(nf, p, ops);
        if !gp.is_zero() {
            if gp.lm() == Mon::zero() {
                return vec![gp];
            }
            reduced.push(gp);
        }
    }
    reduced.sort_by(|a, b| b.lm().cmp_grevlex(&a.lm()));
    reduced
}

/// Native Gebauer-Moller Iterative F4 in `grevlex` order (`x_0 > x_1 > ... > x_{N-1}`).
pub fn run_f4_grevlex<const N: usize>(
    initial: Vec<GPoly<N>>,
    p: u64,
    ops: &mut OpCounter,
) -> (Vec<GPoly<N>>, F4Stats) {
    let mut stats = F4Stats {
        max_handled_deg: initial
            .iter()
            .filter(|g| !g.is_zero())
            .map(|g| g.lm().deg())
            .max()
            .unwrap_or(0),
        ..F4Stats::default()
    };

    // Pre-reduce initial generators sequentially to avoid duplicate LMs
    let mut seed_basis: Vec<GPoly<N>> = Vec::with_capacity(initial.len());
    for g in initial {
        if g.is_zero() {
            continue;
        }
        let nf = normal_form_unscaled(g.terms, &seed_basis, p, ops);
        let gp = GPoly::from_terms_grevlex(nf, p, ops);
        if !gp.is_zero() {
            if gp.lm() == Mon::zero() {
                return (vec![gp], stats);
            }
            seed_basis.push(gp);
        }
    }

    let mut basis: Vec<GPoly<N>> = Vec::with_capacity(seed_basis.len() + 24);
    let mut pairs: Vec<(u16, usize, usize)> = Vec::new();

    let insert_with_gm = |g: GPoly<N>,
                          basis: &mut Vec<GPoly<N>>,
                          pairs: &mut Vec<(u16, usize, usize)>| {
        let new_idx = basis.len();
        let lm_new = g.lm();
        pairs.retain(|&(_, i, j)| {
            let lcm_ij = basis[i].lm().lcm(&basis[j].lm());
            !(lm_new.divides(&lcm_ij)
                && basis[i].lm().lcm(&lm_new) != lcm_ij
                && basis[j].lm().lcm(&lm_new) != lcm_ij)
        });
        let mut cands: Vec<(Mon<N>, usize, bool)> = (0..new_idx)
            .map(|i| {
                let lmi = basis[i].lm();
                (lmi.lcm(&lm_new), i, lmi.coprime(&lm_new))
            })
            .collect();
        cands.sort_unstable_by(|a, b| a.0.cmp_grevlex(&b.0).then_with(|| b.2.cmp(&a.2)));
        let mut kept_lcms: Vec<Mon<N>> = Vec::with_capacity(cands.len());
        for (lcm_in, i, is_coprime) in cands {
            if kept_lcms.iter().any(|k| k.divides(&lcm_in)) {
                continue;
            }
            kept_lcms.push(lcm_in);
            if !is_coprime {
                pairs.push((lcm_in.deg(), i, new_idx));
            }
        }
        basis.push(g);
    };

    for g in seed_basis {
        insert_with_gm(g, &mut basis, &mut pairs);
    }

    while !pairs.is_empty() {
        let min_deg = pairs.iter().map(|t| t.0).min().unwrap();
        let mut batch: Vec<(usize, usize)> = Vec::new();
        let mut remaining: Vec<(u16, usize, usize)> = Vec::with_capacity(pairs.len());
        for (d_ij, i, j) in pairs {
            if d_ij == min_deg {
                batch.push((i, j));
            } else {
                remaining.push((d_ij, i, j));
            }
        }
        pairs = remaining;

        stats.f4_steps += 1;
        stats.max_handled_deg = stats.max_handled_deg.max(min_deg);
        stats.reduced_pairs += batch.len();

        // Symbolic preprocessing with sorted deduplicated vectors
        let mut rows_poly: Vec<Vec<(Mon<N>, u64)>> = Vec::with_capacity(batch.len() * 3 + 8);
        let mut done_lms: Vec<Mon<N>> = Vec::new();
        let mut todo: Vec<Mon<N>> = Vec::new();
        let mut all_mons: Vec<Mon<N>> = Vec::new();

        for (i, j) in batch {
            let lcm = basis[i].lm().lcm(&basis[j].lm());
            if !done_lms.contains(&lcm) {
                done_lms.push(lcm);
            }
            let r1 = basis[i].mul_mon(lcm.div(&basis[i].lm()));
            let r2 = basis[j].mul_mon(lcm.div(&basis[j].lm()));
            for &(m, _) in &r1 {
                all_mons.push(m);
                todo.push(m);
            }
            for &(m, _) in &r2 {
                all_mons.push(m);
                todo.push(m);
            }
            rows_poly.push(r1);
            rows_poly.push(r2);
        }

        let mut head = 0usize;
        while head < todo.len() {
            let m = todo[head];
            head += 1;
            if done_lms.contains(&m) {
                continue;
            }
            if let Some(g) = basis.iter().find(|g| g.lm().divides(&m)) {
                done_lms.push(m);
                let r = g.mul_mon(m.div(&g.lm()));
                for &(rm, _) in &r {
                    all_mons.push(rm);
                    if !done_lms.contains(&rm) {
                        todo.push(rm);
                    }
                }
                rows_poly.push(r);
            }
        }

        // Sort columns in descending grevlex order and deduplicate
        all_mons.sort_unstable_by(|a, b| b.cmp_grevlex(a));
        all_mons.dedup();
        let ncols = all_mons.len();
        let nrows = rows_poly.len();
        stats.max_matrix_cols = stats.max_matrix_cols.max(ncols);
        stats.max_matrix_rows = stats.max_matrix_rows.max(nrows);

        let mut mat = vec![0u64; nrows * ncols];
        for (r_idx, r_terms) in rows_poly.iter().enumerate() {
            let row_slice = &mut mat[r_idx * ncols..(r_idx + 1) * ncols];
            for &(m, c) in r_terms {
                let col = all_mons
                    .binary_search_by(|probe| m.cmp_grevlex(probe))
                    .unwrap();
                row_slice[col] = fp_add(row_slice[col], c, p);
            }
        }

        // Dense Macaulay step RREF over F_p
        let rank = rref_flat(&mut mat, nrows, ncols, p, ops);

        let old_len = basis.len();
        let mut hit_unit = false;
        for r in 0..rank {
            let row_slice = &mat[r * ncols..(r + 1) * ncols];
            let Some(first_nz) = row_slice.iter().position(|&v| v != 0) else {
                continue;
            };
            let lm = all_mons[first_nz];
            if basis[..old_len].iter().any(|g| g.lm().divides(&lm)) {
                continue;
            }
            let terms: Vec<(Mon<N>, u64)> = (first_nz..ncols)
                .filter(|&c| row_slice[c] != 0)
                .map(|c| (all_mons[c], row_slice[c]))
                .collect();
            let gp = GPoly { terms };
            if gp.lm() == Mon::zero() {
                basis.clear();
                basis.push(gp);
                pairs.clear();
                hit_unit = true;
                break;
            }
            insert_with_gm(gp, &mut basis, &mut pairs);
        }
        if hit_unit {
            break;
        }
    }

    let reduced = interreduce_grevlex_basis(basis, p, ops);
    (reduced, stats)
}

fn rref_flat(
    mat: &mut [u64],
    nrows: usize,
    ncols: usize,
    p: u64,
    ops: &mut OpCounter,
) -> usize {
    let mut piv_row = 0usize;
    for col in 0..ncols {
        if piv_row >= nrows {
            break;
        }
        let mut found = None;
        for r in piv_row..nrows {
            if mat[r * ncols + col] != 0 {
                found = Some(r);
                break;
            }
        }
        let Some(pr) = found else {
            continue;
        };
        if pr != piv_row {
            for c in col..ncols {
                mat.swap(piv_row * ncols + c, pr * ncols + c);
            }
        }
        let piv_val = mat[piv_row * ncols + col];
        if piv_val != 1 {
            let inv = fp_inv(piv_val, p, ops);
            mat[piv_row * ncols + col] = 1;
            for c in (col + 1)..ncols {
                let v = mat[piv_row * ncols + c];
                if v != 0 {
                    mat[piv_row * ncols + c] = fp_mul(v, inv, p, ops);
                }
            }
        }
        for r in 0..nrows {
            if r != piv_row {
                let factor = mat[r * ncols + col];
                if factor != 0 {
                    mat[r * ncols + col] = 0;
                    for c in (col + 1)..ncols {
                        let pv = mat[piv_row * ncols + c];
                        if pv != 0 {
                            let sub = fp_mul(factor, pv, p, ops);
                            let idx = r * ncols + c;
                            mat[idx] = fp_sub(mat[idx], sub, p);
                        }
                    }
                }
            }
        }
        piv_row += 1;
    }
    piv_row
}

/* ==========================================================================
   Exact Zero-Dimensional FGLM (`grevlex -> lex`) & Triangular Root Extractor
   ========================================================================== */

/// Monic polynomial in descending `lex` order (`x_0 > x_1 > ... > x_{N-1}`).
#[derive(Clone, Debug)]
pub struct LexPoly<const N: usize> {
    pub terms: Vec<(Mon<N>, u64)>,
}

/// Convert a zero-dimensional reduced `grevlex` Grobner basis to its exact reduced
/// `lex` Grobner basis via Faugere-Gianni-Lazard-Mora (FGLM) linear algebra, then
/// extract all `F_p`-rational roots by Cantor-Zassenhaus univariate splitting and
/// triangular back-substitution (zero coordinate-cube search!).
pub fn extract_roots_fglm_cz<const N: usize>(
    grevlex_gb: &[GPoly<N>],
    p: u64,
    cz_rng: &mut SplitMix64,
    ops: &mut OpCounter,
) -> Vec<[u64; N]> {
    if grevlex_gb.is_empty() {
        return Vec::new();
    }
    if grevlex_gb.len() == 1 && grevlex_gb[0].lm() == Mon::zero() {
        return Vec::new();
    }

    // 1. Verify zero-dimensionality and determine per-variable exponent bounds
    let mut bounds = [0u8; N];
    for (v, bd_slot) in bounds.iter_mut().enumerate() {
        let mut pure_deg = None;
        for g in grevlex_gb {
            let lm = g.lm();
            let is_pure = (0..N).all(|k| k == v || lm.0[k] == 0);
            if is_pure && lm.0[v] > 0 {
                pure_deg = Some(pure_deg.map_or(lm.0[v], |cur: u8| cur.min(lm.0[v])));
            }
        }
        let Some(bd) = pure_deg else {
            return Vec::new();
        };
        *bd_slot = bd;
    }

    // 2. Enumerate standard monomials B = {b_0, ..., b_{k-1}} under LM(grevlex_gb)
    let mut std_mons: Vec<Mon<N>> = Vec::new();
    let mut cur = [0u8; N];
    enum_standard_monomials(0, &mut cur, &bounds, grevlex_gb, &mut std_mons);
    std_mons.sort_unstable_by(|a, b| a.cmp_grevlex(b));
    let k_dim = std_mons.len();
    if k_dim == 0 {
        return Vec::new();
    }

    // Helper: compute coordinate vector in F_p^{k_dim} of any monomial m modulo grevlex_gb
    let nf_vec = |m: Mon<N>, ops_inner: &mut OpCounter| -> Vec<u64> {
        let nf = normal_form_unscaled(vec![(m, 1)], grevlex_gb, p, ops_inner);
        let mut vec_out = vec![0u64; k_dim];
        for (rm, rc) in nf {
            if let Ok(idx) = std_mons.binary_search_by(|probe| probe.cmp_grevlex(&rm)) {
                vec_out[idx] = rc;
            }
        }
        vec_out
    };

    // 3. Exact FGLM staircase traversal in increasing LEX order!
    // Candidate queue sorted in ascending lex order, starting at 1 = Mon::zero().
    let mut queue: Vec<Mon<N>> = vec![Mon::zero()];
    let mut lex_staircase: Vec<Mon<N>> = Vec::with_capacity(k_dim);
    let mut lex_gb: Vec<LexPoly<N>> = Vec::new();

    // Incremental echelon basis over F_p^{k_dim}:
    // Each entry stores `(pivot_col_in_k_dim, normalized_nf_vec, normalized_comb_over_lex_staircase)`.
    let mut echelon: Vec<(usize, Vec<u64>, Vec<u64>)> = Vec::with_capacity(k_dim);

    while !queue.is_empty() {
        queue.sort_unstable_by(|a, b| a.cmp_lex(b));
        queue.dedup();
        let m = queue.remove(0);
        if lex_gb.iter().any(|g| g.terms[0].0.divides(&m)) {
            continue;
        }

        let mut v = nf_vec(m, ops);
        // `comb[j]` tracks the coefficient of `-lex_staircase[j]`, so at any point:
        // `v == nf(m) - sum_j comb[j] * nf(lex_staircase[j])`!
        let mut comb = vec![0u64; k_dim];

        let mut new_piv_col = None;
        for (piv_col, piv_v, piv_comb) in &echelon {
            let factor = v[*piv_col];
            if factor != 0 {
                v[*piv_col] = 0;
                for c in (*piv_col + 1)..k_dim {
                    if piv_v[c] != 0 {
                        let sub = fp_mul(factor, piv_v[c], p, ops);
                        v[c] = fp_sub(v[c], sub, p);
                    }
                }
                for j in 0..lex_staircase.len() {
                    if piv_comb[j] != 0 {
                        let add = fp_mul(factor, piv_comb[j], p, ops);
                        comb[j] = fp_add(comb[j], add, p);
                    }
                }
            }
        }
        for (col_idx, &val) in v.iter().enumerate() {
            if val != 0 {
                new_piv_col = Some(col_idx);
                break;
            }
        }

        if let Some(pcol) = new_piv_col {
            // Linearly independent! `m` enters `lex_staircase` at index `s_idx`.
            let s_idx = lex_staircase.len();
            // Right now: `v = nf(m) - sum_{j < s_idx} comb[j] * nf(s_j)`.
            // Rewrite as `v = sum_{j <= s_idx} alpha[j] * nf(s_j)` where `alpha[s_idx] = 1`
            // and `alpha[j] = -comb[j]` (`comb_stored` stores `-alpha`, wait: let's store
            // exact `alpha` such that `piv_v == sum_j alpha[j] * nf(s_j)` — SO MUCH CLEANER!).
            let mut alpha = vec![0u64; k_dim];
            for j in 0..s_idx {
                if comb[j] != 0 {
                    alpha[j] = p - comb[j];
                }
            }
            alpha[s_idx] = 1;

            let lead = v[pcol];
            if lead != 1 {
                let inv = fp_inv(lead, p, ops);
                v[pcol] = 1;
                for val in v.iter_mut().skip(pcol + 1) {
                    if *val != 0 {
                        *val = fp_mul(*val, inv, p, ops);
                    }
                }
                for a in alpha.iter_mut().take(s_idx + 1) {
                    if *a != 0 {
                        *a = fp_mul(*a, inv, p, ops);
                    }
                }
            }
            // Note: in `echelon`, we need `piv_comb` such that subtracting `factor * piv_v`
            // subtracts `factor * sum_j alpha[j] * nf(s_j)` => adds `factor * alpha[j]` to `comb[j]`!
            // Check: above we did `comb[j] += factor * piv_comb[j]`, and then `alpha[j] = -comb[j]`!
            // Let's verify: if `piv_v = sum_j alpha_piv[j] * nf(s_j)`, then
            // `nf(m) - sum_r factor_r * piv_v_r = nf(m) - sum_j (sum_r factor_r * alpha_piv_r[j]) * nf(s_j)`.
            // YES!! `piv_comb == alpha` makes `v == nf(m) - sum_j comb[j] * nf(s_j)` 100% EXACT!!
            lex_staircase.push(m);
            echelon.push((pcol, v, alpha));

            // Push variable multiples x_i * m into queue
            for var_i in 0..N {
                let mut nxt = m;
                nxt.0[var_i] += 1;
                if !lex_gb.iter().any(|g| g.terms[0].0.divides(&nxt)) {
                    queue.push(nxt);
                }
            }
        } else {
            // Exact dependency! `nf(m) - sum_{j < len} comb[j] * nf(lex_staircase[j]) == 0`!
            // So `m - sum_j comb[j] * lex_staircase[j] in I`!
            let mut terms: Vec<(Mon<N>, u64)> = Vec::with_capacity(lex_staircase.len() + 1);
            terms.push((m, 1));
            for (j, &sj) in lex_staircase.iter().enumerate() {
                if comb[j] != 0 {
                    terms.push((sj, p - comb[j]));
                }
            }
            terms.sort_unstable_by(|a, b| b.0.cmp_lex(&a.0));
            lex_gb.push(LexPoly { terms });
        }
    }

    // 4. Operational Triangular Back-Solve from `lex_gb` (`x_{N-1}` up to `x_0`)
    let mut partial_roots: Vec<[u64; N]> = vec![[0u64; N]];
    for var_idx in (0..N).rev() {
        let mut next_partials: Vec<[u64; N]> = Vec::new();
        for part in &partial_roots {
            // Specialize every lex generator in F_p[x_{var_idx}, ..., x_{N-1}] at `part[var_idx+1..N]`
            let mut gcd_acc: Option<Vec<u64>> = None;
            for g in &lex_gb {
                let uses_higher = g.terms.iter().any(|&(m, _)| (0..var_idx).any(|hi| m.0[hi] > 0));
                if uses_higher {
                    continue;
                }
                let max_deg_v = g
                    .terms
                    .iter()
                    .map(|&(m, _)| m.0[var_idx] as usize)
                    .max()
                    .unwrap_or(0);
                if max_deg_v == 0 {
                    continue;
                }
                let mut univ = vec![0u64; max_deg_v + 1];
                for &(m, c) in &g.terms {
                    let mut coeff = c;
                    for (lo, &pval) in part.iter().enumerate().skip(var_idx + 1) {
                        for _ in 0..m.0[lo] {
                            coeff = fp_mul(coeff, pval, p, ops);
                        }
                    }
                    let deg_v = m.0[var_idx] as usize;
                    univ[deg_v] = fp_add(univ[deg_v], coeff, p);
                }
                poly_trim(&mut univ);
                if univ.len() == 1 && univ[0] == 0 {
                    continue;
                }
                if univ.len() == 1 && univ[0] != 0 {
                    // Inconsistent branch
                    gcd_acc = Some(vec![1]);
                    break;
                }
                gcd_acc = Some(match gcd_acc {
                    None => univ,
                    Some(prev) => poly_gcd(prev, univ, p, ops),
                });
            }
            if let Some(u_poly) = gcd_acc {
                if u_poly.len() > 1 {
                    let roots_v = cz_extract_fp_roots(&u_poly, p, cz_rng, ops);
                    for rv in roots_v {
                        if poly_eval(&u_poly, rv, p, ops) == 0 {
                            let mut cand = *part;
                            cand[var_idx] = rv;
                            next_partials.push(cand);
                        }
                    }
                }
            }
        }
        partial_roots = next_partials;
        if partial_roots.is_empty() {
            break;
        }
    }

    // Final exact verification against `grevlex_gb`
    partial_roots.retain(|pt| grevlex_gb.iter().all(|g| g.eval_at(pt, p, ops) == 0));
    partial_roots
}

fn enum_standard_monomials<const N: usize>(
    var_idx: usize,
    cur: &mut [u8; N],
    bounds: &[u8; N],
    gb: &[GPoly<N>],
    out: &mut Vec<Mon<N>>,
) {
    if var_idx == N {
        let m = Mon(*cur);
        if !gb.iter().any(|g| g.lm().divides(&m)) {
            out.push(m);
        }
        return;
    }
    for e in 0..bounds[var_idx] {
        cur[var_idx] = e;
        enum_standard_monomials(var_idx + 1, cur, bounds, gb, out);
    }
    cur[var_idx] = 0;
}
