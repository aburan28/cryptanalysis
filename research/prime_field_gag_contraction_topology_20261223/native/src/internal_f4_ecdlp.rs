#![forbid(unsafe_code)]

use crate::poly_semaev::{
    GagTopology, MAX_VARS, Monom, SparsePoly, TermSpec, membership_poly_sparse, s3_poly_fp,
    s4_poly_fp,
};
use crate::{
    AffinePoint, OpCounter, PrimeCurve, SplitMix64, fp_add, fp_inv, fp_inv_c, fp_mul, fp_mul_c,
    fp_sub,
};
use std::cmp::Ordering;
use std::collections::HashMap;
use std::time::Instant;

/// DRL (Degree Reverse Lexicographical) comparison on `nvars` active variables (`x_0 > x_1 > ... > x_{nvars-1}`).
#[inline]
pub fn cmp_drl(a: &Monom, b: &Monom, nvars: usize) -> Ordering {
    let da: u16 = a[..nvars].iter().map(|&e| e as u16).sum();
    let db: u16 = b[..nvars].iter().map(|&e| e as u16).sum();
    match da.cmp(&db) {
        Ordering::Equal => {
            for i in (0..nvars).rev() {
                if a[i] != b[i] {
                    // Grevlex: smaller exponent in the last differing variable is LARGER!
                    return b[i].cmp(&a[i]);
                }
            }
            Ordering::Equal
        }
        ord => ord,
    }
}

#[inline]
fn monom_divides(d: &Monom, m: &Monom, nvars: usize) -> bool {
    for i in 0..nvars {
        if d[i] > m[i] {
            return false;
        }
    }
    true
}

#[inline]
fn monom_lcm(a: &Monom, b: &Monom, nvars: usize) -> Monom {
    let mut out = [0u8; MAX_VARS];
    for i in 0..nvars {
        out[i] = a[i].max(b[i]);
    }
    out
}

#[inline]
fn monom_coprime(a: &Monom, b: &Monom, nvars: usize) -> bool {
    for i in 0..nvars {
        if a[i] > 0 && b[i] > 0 {
            return false;
        }
    }
    true
}

#[inline]
fn monom_div(m: &Monom, d: &Monom, nvars: usize) -> Monom {
    let mut out = [0u8; MAX_VARS];
    for i in 0..nvars {
        out[i] = m[i] - d[i];
    }
    out
}

#[inline]
fn monom_mul(a: &Monom, b: &Monom, nvars: usize) -> Monom {
    let mut out = [0u8; MAX_VARS];
    for i in 0..nvars {
        out[i] = a[i] + b[i];
    }
    out
}

/// Polynomial sorted in descending DRL order (`terms[0]` is `LM(f)`), monic when in basis `G`.
#[derive(Clone, Debug)]
pub struct DrlPoly {
    pub terms: Vec<(Monom, u64)>,
}

impl DrlPoly {
    pub fn from_sparse(sp: &SparsePoly, nvars: usize, p: u64, c: &mut OpCounter) -> Self {
        let mut terms: Vec<(Monom, u64)> =
            sp.terms.iter().copied().filter(|&(_, v)| v % p != 0).collect();
        terms.sort_unstable_by(|(a, _), (b, _)| cmp_drl(b, a, nvars));
        let mut poly = Self { terms };
        poly.make_monic(p, c);
        poly
    }

    pub fn make_monic(&mut self, p: u64, c: &mut OpCounter) {
        if self.terms.is_empty() {
            return;
        }
        let lc = self.terms[0].1;
        if lc != 1 {
            let inv = fp_inv_c(lc, p, c);
            for (_, coeff) in &mut self.terms {
                *coeff = fp_mul_c(*coeff, inv, p, c);
            }
        }
    }

    #[inline]
    pub fn lm(&self) -> Monom {
        self.terms[0].0
    }

    #[inline]
    pub fn is_const_one(&self, nvars: usize) -> bool {
        !self.terms.is_empty() && self.terms[0].0[..nvars].iter().all(|&e| e == 0)
    }

    pub fn shift_by(&self, mult: &Monom, nvars: usize) -> Vec<(Monom, u64)> {
        self.terms
            .iter()
            .map(|&(m, coeff)| (monom_mul(&m, mult, nvars), coeff))
            .collect()
    }
}

#[derive(Clone, Debug)]
struct CritPair {
    deg: u16,
    i: usize,
    j: usize,
    lcm: Monom,
}

#[derive(Clone, Debug)]
pub struct InternalF4Stats {
    pub unit_ideal: bool,
    pub basis: Vec<DrlPoly>,
    pub peak_f4_cells: u64,
    pub total_f4_cells: u64,
    pub max_f4_degree: u16,
    pub f4_rounds: u32,
}

/// Exact in-process zero-dep Rust DRL F4 Gröbner basis engine with Gebauer-Möller pair pruning,
/// charging every prime-field operation in `OpCounter`.
pub fn compute_drl_f4_basis(
    input_polys: &[SparsePoly],
    nvars: usize,
    p: u64,
    c: &mut OpCounter,
) -> InternalF4Stats {
    let mut basis: Vec<DrlPoly> = Vec::new();
    let mut active: Vec<bool> = Vec::new();
    let mut pairs: Vec<CritPair> = Vec::new();
    let mut peak_f4_cells = 0u64;
    let mut total_f4_cells = 0u64;
    let mut max_f4_degree = 0u16;
    let mut f4_rounds = 0u32;

    let add_to_basis = |g_new: DrlPoly,
                        basis: &mut Vec<DrlPoly>,
                        active: &mut Vec<bool>,
                        pairs: &mut Vec<CritPair>|
     -> bool {
        if g_new.terms.is_empty() {
            return false;
        }
        if g_new.is_const_one(nvars) {
            basis.clear();
            active.clear();
            basis.push(g_new);
            active.push(true);
            pairs.clear();
            return true;
        }
        let new_idx = basis.len();
        let lm_new = g_new.lm();

        // Gebauer-Möller B-criterion: prune old pairs (i, j) whose lcm is divisible by lm_new
        pairs.retain(|pr| {
            if !active[pr.i] || !active[pr.j] {
                return false;
            }
            if !monom_divides(&lm_new, &pr.lcm, nvars) {
                return true;
            }
            let l_in = monom_lcm(&basis[pr.i].lm(), &lm_new, nvars);
            let l_jn = monom_lcm(&basis[pr.j].lm(), &lm_new, nvars);
            l_in == pr.lcm || l_jn == pr.lcm
        });

        // Form candidate pairs (i, new_idx) for active 0 <= i < new_idx
        let cands: Vec<(usize, Monom, bool)> = (0..new_idx)
            .filter(|&i| active[i])
            .map(|i| {
                let lcm = monom_lcm(&basis[i].lm(), &lm_new, nvars);
                let coprime = monom_coprime(&basis[i].lm(), &lm_new, nvars);
                (i, lcm, coprime)
            })
            .collect();

        // Retire any older generator whose LM is divisible by lm_new (after forming its pair with new_idx!)
        for i in 0..new_idx {
            if active[i] && monom_divides(&lm_new, &basis[i].lm(), nvars) {
                active[i] = false;
            }
        }

        // Gebauer-Möller M/F criteria among new candidates
        let mut keep = vec![true; cands.len()];
        for a_idx in 0..cands.len() {
            if !keep[a_idx] {
                continue;
            }
            for b_idx in 0..cands.len() {
                if a_idx == b_idx {
                    continue;
                }
                let (_, l_a, _) = cands[a_idx];
                let (_, l_b, cop_b) = cands[b_idx];
                if monom_divides(&l_b, &l_a, nvars) {
                    if l_a == l_b {
                        if (cop_b && !cands[a_idx].2) || (!cands[a_idx].2 && b_idx < a_idx) {
                            keep[a_idx] = false;
                            break;
                        }
                    } else {
                        keep[a_idx] = false;
                        break;
                    }
                }
            }
        }

        for (idx, (i, lcm, coprime)) in cands.into_iter().enumerate() {
            if keep[idx] && !coprime {
                let deg: u16 = lcm[..nvars].iter().map(|&e| e as u16).sum();
                pairs.push(CritPair { deg, i, j: new_idx, lcm });
            }
        }
        basis.push(g_new);
        active.push(true);
        false
    };

    for sp in input_polys {
        let dp = DrlPoly::from_sparse(sp, nvars, p, c);
        if dp.terms.is_empty() {
            continue;
        }
        let d: u16 = dp.lm()[..nvars].iter().map(|&e| e as u16).sum();
        max_f4_degree = max_f4_degree.max(d);
        if add_to_basis(dp, &mut basis, &mut active, &mut pairs) {
            return InternalF4Stats {
                unit_ideal: true,
                basis,
                peak_f4_cells,
                total_f4_cells,
                max_f4_degree,
                f4_rounds,
            };
        }
    }

    while !pairs.is_empty() {
        let min_deg = pairs.iter().map(|pr| pr.deg).min().unwrap();
        max_f4_degree = max_f4_degree.max(min_deg);
        let mut selected = Vec::new();
        let mut remaining = Vec::new();
        for pr in pairs.drain(..) {
            if pr.deg == min_deg {
                selected.push(pr);
            } else {
                remaining.push(pr);
            }
        }
        pairs = remaining;

        // Symbolic preprocessing: build rows and discover reducer multiples.
        let mut rows: Vec<Vec<(Monom, u64)>> = Vec::new();
        let mut pivot_set: HashMap<Monom, bool> = HashMap::new(); // true => reducer pivot exists
        let mut queue: Vec<Monom> = Vec::new();
        let mut added_pair_half: HashMap<(usize, Monom), ()> = HashMap::new();

        for pr in &selected {
            let m_i = monom_div(&pr.lcm, &basis[pr.i].lm(), nvars);
            if added_pair_half.insert((pr.i, m_i), ()).is_none() {
                let r_i = basis[pr.i].shift_by(&m_i, nvars);
                for &(m, _) in &r_i {
                    if let std::collections::hash_map::Entry::Vacant(e) = pivot_set.entry(m) {
                        e.insert(false);
                        queue.push(m);
                    }
                }
                rows.push(r_i);
            }
            let m_j = monom_div(&pr.lcm, &basis[pr.j].lm(), nvars);
            if added_pair_half.insert((pr.j, m_j), ()).is_none() {
                let r_j = basis[pr.j].shift_by(&m_j, nvars);
                for &(m, _) in &r_j {
                    if let std::collections::hash_map::Entry::Vacant(e) = pivot_set.entry(m) {
                        e.insert(false);
                        queue.push(m);
                    }
                }
                rows.push(r_j);
            }
            // Note: pr.lcm itself is already reduced by both halves, so mark pr.lcm as having a reducer pivot
            // so we don't redundantly re-add another reducer for pr.lcm!
            pivot_set.insert(pr.lcm, true);
        }

        let mut q_head = 0usize;
        while q_head < queue.len() {
            let m = queue[q_head];
            q_head += 1;
            if *pivot_set.get(&m).unwrap_or(&false) {
                continue;
            }
            // Search active basis (preferring newest / smallest-degree reducer) for a divisor of `m`
            if let Some((gi, _)) = basis
                .iter()
                .enumerate()
                .rev()
                .find(|&(gi, g)| active[gi] && monom_divides(&g.lm(), &m, nvars))
            {
                let g = &basis[gi];
                pivot_set.insert(m, true);
                let mult = monom_div(&m, &g.lm(), nvars);
                let red_row = g.shift_by(&mult, nvars);
                for &(tm, _) in &red_row {
                    if let std::collections::hash_map::Entry::Vacant(e) = pivot_set.entry(tm) {
                        e.insert(false);
                        queue.push(tm);
                    }
                }
                rows.push(red_row);
            }
        }

        if rows.is_empty() {
            continue;
        }

        // Order columns descending in DRL
        let mut cols: Vec<Monom> = pivot_set.keys().copied().collect();
        cols.sort_unstable_by(|a, b| cmp_drl(b, a, nvars));
        let ncols = cols.len();
        let nrows = rows.len();
        f4_rounds += 1;
        let cells = (nrows as u64) * (ncols as u64);
        peak_f4_cells = peak_f4_cells.max(cells);
        total_f4_cells += cells;

        let col_idx_of = |m: &Monom| -> usize {
            cols.binary_search_by(|probe| cmp_drl(m, probe, nvars))
                .expect("monomial must exist in cols")
        };
        let is_known_lm_col: Vec<bool> = cols
            .iter()
            .map(|m| {
                basis
                    .iter()
                    .enumerate()
                    .any(|(gi, g)| active[gi] && monom_divides(&g.lm(), m, nvars))
            })
            .collect();

        // Sparse-row / pivot-table Gaussian elimination mod p (charging OpCounter)
        let mut pivots: Vec<Option<Vec<(usize, u64)>>> = vec![None; ncols];
        let mut dense = vec![0u64; ncols];
        for row in rows {
            let mut min_c = ncols;
            for (m, val) in row {
                let ci = col_idx_of(&m);
                dense[ci] = fp_add(dense[ci], val % p, p);
                min_c = min_c.min(ci);
            }
            let mut lead = None;
            for ci in min_c..ncols {
                let v = dense[ci];
                if v == 0 {
                    continue;
                }
                if let Some(piv) = &pivots[ci] {
                    // dense -= v * piv (piv has leading coeff 1 at ci)
                    for &(pj, pval) in piv {
                        let sub = fp_mul_c(v, pval, p, c);
                        dense[pj] = fp_sub(dense[pj], sub, p);
                        c.add += 1;
                    }
                } else {
                    lead = Some(ci);
                    break;
                }
            }
            if let Some(lcol) = lead {
                let inv = fp_inv_c(dense[lcol], p, c);
                let mut norm_sparse = Vec::new();
                for (cj, &dv) in dense.iter().enumerate().skip(lcol) {
                    if dv != 0 {
                        let nv = if cj == lcol { 1 } else { fp_mul_c(dv, inv, p, c) };
                        norm_sparse.push((cj, nv));
                    }
                }
                for d_slot in dense.iter_mut().skip(lcol) {
                    *d_slot = 0;
                }
                pivots[lcol] = Some(norm_sparse);
            }
        }

        // Back-reduce minimal-LM new non-reducer pivots against all later pivots for clean tail reduction
        let mut new_basis_polys: Vec<DrlPoly> = Vec::new();
        let mut new_lms: Vec<Monom> = Vec::new();
        for lcol in (0..ncols).rev() {
            if is_known_lm_col[lcol] {
                continue;
            }
            let Some(piv_orig) = pivots[lcol].clone() else {
                continue;
            };
            if new_lms.iter().any(|lm| monom_divides(lm, &cols[lcol], nvars)) {
                continue;
            }
            new_lms.push(cols[lcol]);
            for (cj, cv) in piv_orig {
                dense[cj] = cv;
            }
            for cj in (lcol + 1)..ncols {
                let v = dense[cj];
                if v != 0
                    && let Some(sub_piv) = &pivots[cj]
                {
                    for &(pk, pval) in sub_piv {
                        let sub = fp_mul_c(v, pval, p, c);
                        dense[pk] = fp_sub(dense[pk], sub, p);
                        c.add += 1;
                    }
                }
            }
            let mut terms = Vec::new();
            for (cj, &dv) in dense.iter().enumerate().skip(lcol) {
                if dv != 0 {
                    terms.push((cols[cj], dv));
                }
            }
            for d_slot in dense.iter_mut().skip(lcol) {
                *d_slot = 0;
            }
            new_basis_polys.push(DrlPoly { terms });
        }

        // Insert minimal-LM new basis elements from lowest LM to highest LM (Faugère F4 N^+ rule)
        for gp in new_basis_polys {
            if add_to_basis(gp, &mut basis, &mut active, &mut pairs) {
                return InternalF4Stats {
                    unit_ideal: true,
                    basis,
                    peak_f4_cells,
                    total_f4_cells,
                    max_f4_degree,
                    f4_rounds,
                };
            }
        }
        // Drop inactive pairs that were retired during this round
        pairs.retain(|pr| active[pr.i] && active[pr.j]);
    }

    let active_basis: Vec<DrlPoly> = basis
        .into_iter()
        .enumerate()
        .filter_map(|(i, g)| active[i].then_some(g))
        .collect();

    InternalF4Stats {
        unit_ideal: false,
        basis: active_basis,
        peak_f4_cells,
        total_f4_cells,
        max_f4_degree,
        f4_rounds,
    }
}

/// Extracts all `(x_1, x_2, x_3) in fb_xs^3` satisfying a non-unit DRL Gröbner basis `G`
/// by hierarchical polynomial evaluation (`nvars == 3`) or univariate `w_1`-GCD elimination (`nvars == 4`),
/// charging all `F_p` operations in `OpCounter`.
fn extract_fb_triples_from_basis(
    basis: &[DrlPoly],
    fb_xs: &[u64],
    nvars: usize,
    p: u64,
    c: &mut OpCounter,
) -> Vec<[u64; 3]> {
    // Partition basis elements by whether they depend on w_1 (var 3) or only on subsets of (x1, x2, x3).
    let mut pure_x3: Vec<&DrlPoly> = Vec::new();
    let mut pure_x23: Vec<&DrlPoly> = Vec::new();
    let mut pure_x123: Vec<&DrlPoly> = Vec::new();
    let mut with_w1: Vec<&DrlPoly> = Vec::new();

    for g in basis {
        let has_w = nvars > 3 && g.terms.iter().any(|&(m, _)| m[3] > 0);
        let has_x1 = g.terms.iter().any(|&(m, _)| m[0] > 0);
        let has_x2 = g.terms.iter().any(|&(m, _)| m[1] > 0);
        if has_w {
            with_w1.push(g);
        } else if !has_x1 && !has_x2 {
            pure_x3.push(g);
        } else if !has_x1 {
            pure_x23.push(g);
        } else {
            pure_x123.push(g);
        }
    }

    let eval_drl_counted = |g: &DrlPoly, vals: &[u64; 3], cnt: &mut OpCounter| -> u64 {
        let mut acc = 0u64;
        for &(m, coeff) in &g.terms {
            let mut prod = coeff;
            for (i, &v) in vals.iter().enumerate() {
                for _ in 0..m[i] {
                    prod = fp_mul_c(prod, v, p, cnt);
                }
            }
            acc = fp_add(acc, prod, p);
            cnt.add += 1;
        }
        acc
    };

    let spec_w1_poly_counted = |g: &DrlPoly, vals: &[u64; 3], cnt: &mut OpCounter| -> Vec<u64> {
        let max_deg = g.terms.iter().map(|&(m, _)| m[3] as usize).max().unwrap_or(0);
        let mut coeffs = vec![0u64; max_deg + 1];
        for &(m, coeff) in &g.terms {
            let mut prod = coeff;
            for (i, &v) in vals.iter().enumerate() {
                for _ in 0..m[i] {
                    prod = fp_mul_c(prod, v, p, cnt);
                }
            }
            let ew = m[3] as usize;
            coeffs[ew] = fp_add(coeffs[ew], prod, p);
            cnt.add += 1;
        }
        while coeffs.last().copied() == Some(0) {
            coeffs.pop();
        }
        coeffs
    };

    let uni_gcd_deg_ge1_counted = |mut a: Vec<u64>, mut b: Vec<u64>, cnt: &mut OpCounter| -> Vec<u64> {
        while !b.is_empty() {
            if a.len() >= b.len() {
                let inv_lc = fp_inv_c(*b.last().unwrap(), p, cnt);
                while a.len() >= b.len() && !a.is_empty() {
                    let shift = a.len() - b.len();
                    let factor = fp_mul_c(*a.last().unwrap(), inv_lc, p, cnt);
                    for (i, &bc) in b.iter().enumerate() {
                        let sub = fp_mul_c(factor, bc, p, cnt);
                        a[shift + i] = fp_sub(a[shift + i], sub, p);
                        cnt.add += 1;
                    }
                    while a.last().copied() == Some(0) {
                        a.pop();
                    }
                }
            }
            std::mem::swap(&mut a, &mut b);
        }
        a
    };

    let mut out = Vec::new();
    for &b3 in fb_xs {
        if pure_x3.iter().any(|g| eval_drl_counted(g, &[0, 0, b3], c) != 0) {
            continue;
        }
        for &b2 in fb_xs {
            if pure_x23.iter().any(|g| eval_drl_counted(g, &[0, b2, b3], c) != 0) {
                continue;
            }
            for &b1 in fb_xs {
                let triple = [b1, b2, b3];
                if pure_x123.iter().any(|g| eval_drl_counted(g, &triple, c) != 0) {
                    continue;
                }
                if nvars == 3 || with_w1.is_empty() {
                    out.push(triple);
                    continue;
                }
                // Check common w_1 root across all `with_w1` basis polynomials via counted univariate GCD
                let mut g_acc: Option<Vec<u64>> = None;
                let mut impossible = false;
                for g in &with_w1 {
                    let up = spec_w1_poly_counted(g, &triple, c);
                    if up.is_empty() {
                        continue;
                    }
                    if up.len() == 1 {
                        // non-zero constant -> no w_1 root!
                        impossible = true;
                        break;
                    }
                    g_acc = Some(match g_acc.take() {
                        None => up,
                        Some(cur_g) => {
                            let d = uni_gcd_deg_ge1_counted(cur_g, up, c);
                            if d.len() <= 1 {
                                impossible = true;
                                break;
                            }
                            d
                        }
                    });
                }
                if !impossible {
                    // Check if any w_1 root lies in F_p (for linear/quadratic GCD)
                    let ok_fp = match g_acc {
                        None => true,
                        Some(ref poly) if poly.len() == 2 => true,
                        Some(ref poly) if poly.len() == 3 => {
                            // a2*w^2 + a1*w + a0 = 0
                            let disc = fp_sub(
                                fp_mul_c(poly[1], poly[1], p, c),
                                fp_mul_c(4 % p, fp_mul_c(poly[2], poly[0], p, c), p, c),
                                p,
                            );
                            crate::fp_sqrt(disc, p).is_some()
                        }
                        Some(ref poly) => !crate::uni_roots_in_fp(poly, p).is_empty(),
                    };
                    if ok_fp {
                        out.push(triple);
                    }
                }
            }
        }
    }
    out
}

#[derive(Clone, Debug)]
pub struct BlindDlpResult {
    pub recovered_scalar: u64,
    pub verified: bool,
    pub ops30: u64,
    pub wall_ns: u64,
    pub probes_or_steps: u64,
    pub peak_f4_cells: u64,
}

/// Cold blind prime-field `E(F_p)` ECDLP solver using in-process DRL F4 Gröbner point decomposition
/// under `topology in {Chain, BalancedTree, Monolithic}` (`m = 3, |B| = 8`).
/// Zero access to the hidden target scalar; accepts `(curve, Q)` coordinates only.
pub fn solve_blind_ecdlp_gag_f4(
    curve: &PrimeCurve,
    q_target: (u64, u64),
    topology: GagTopology,
    fb_size: usize,
    walk_seed: u64,
) -> BlindDlpResult {
    let t0 = Instant::now();
    let mut c = OpCounter::default();
    let p = curve.p;
    let r = curve.r;
    let g_pt = Some(curve.g);
    let q_pt = Some(q_target);

    // 1. Build cold generator-derived factor base B = { [gamma_j]G : 1 <= j <= fb_size } with distinct abscissas
    // (deterministic cold PRNG keyed solely by curve modulus `p`, zero access to target `Q`).
    let mut fb_rng = SplitMix64::new(0xFB08_2026_1223_0001 ^ p);
    let mut fb_pts: Vec<((u64, u64), u64)> = Vec::with_capacity(fb_size);
    while fb_pts.len() < fb_size {
        let gamma_j = 1 + fb_rng.next_range(r - 1);
        let pt = curve
            .scalar_mul_counted(gamma_j, g_pt, &mut c)
            .expect("non-zero scalar on prime-order curve");
        if fb_pts.iter().all(|&((fx, _), _)| fx != pt.0) {
            fb_pts.push((pt, gamma_j));
        }
    }
    let fb_xs: Vec<u64> = fb_pts.iter().map(|&((x, _), _)| x).collect();
    let mb0 = membership_poly_sparse(&fb_xs, 0, p);
    let mb1 = membership_poly_sparse(&fb_xs, 1, p);
    let mb2 = membership_poly_sparse(&fb_xs, 2, p);
    // Charge membership polynomial build field multiplications (`3 * fb_size^2 / 2`)
    c.mul += (3 * fb_size * fb_size) as u64;

    // 2. Random blind linear-combination probes `R_t = [a_t]G + [b_t]Q` solved by exact DRL F4.
    let mut rng = SplitMix64::new(walk_seed);
    let mut a_t = 1 + rng.next_range(r - 1);
    let mut b_t = 1 + rng.next_range(r - 1);
    let step_a = 1 + rng.next_range(r - 1);
    let step_b = 1 + rng.next_range(r - 1);
    let step_pt = curve.add_counted(
        curve.scalar_mul_counted(step_a, g_pt, &mut c),
        curve.scalar_mul_counted(step_b, q_pt, &mut c),
        &mut c,
    );
    let mut r_pt = curve.add_counted(
        curve.scalar_mul_counted(a_t, g_pt, &mut c),
        curve.scalar_mul_counted(b_t, q_pt, &mut c),
        &mut c,
    );

    let mut probes = 0u64;
    let mut peak_f4_cells = 0u64;

    loop {
        probes += 1;
        if b_t != 0 {
            if let Some((xr, _)) = r_pt {
                // Build exact GAG presentation equations ( charging polynomial construction ops )
                let (polys, nvars) = match topology.base_kind() {
                    GagTopology::Chain => {
                        c.mul += 24;
                        (
                            vec![
                                mb0.clone(),
                                mb1.clone(),
                                mb2.clone(),
                                s3_poly_fp(
                                    p,
                                    curve.a,
                                    curve.b,
                                    TermSpec::Var(0),
                                    TermSpec::Var(1),
                                    TermSpec::Var(3),
                                ),
                                s3_poly_fp(
                                    p,
                                    curve.a,
                                    curve.b,
                                    TermSpec::Var(3),
                                    TermSpec::Var(2),
                                    TermSpec::Const(xr),
                                ),
                            ],
                            4usize,
                        )
                    }
                    GagTopology::BalancedTree => {
                        c.mul += 24;
                        (
                            vec![
                                mb0.clone(),
                                mb1.clone(),
                                mb2.clone(),
                                s3_poly_fp(
                                    p,
                                    curve.a,
                                    curve.b,
                                    TermSpec::Var(1),
                                    TermSpec::Var(2),
                                    TermSpec::Var(3),
                                ),
                                s3_poly_fp(
                                    p,
                                    curve.a,
                                    curve.b,
                                    TermSpec::Var(0),
                                    TermSpec::Var(3),
                                    TermSpec::Const(xr),
                                ),
                            ],
                            4usize,
                        )
                    }
                    GagTopology::Monolithic => {
                        c.mul += 180;
                        (
                            vec![
                                mb0.clone(),
                                mb1.clone(),
                                mb2.clone(),
                                s4_poly_fp(
                                    p,
                                    curve.a,
                                    curve.b,
                                    TermSpec::Var(0),
                                    TermSpec::Var(1),
                                    TermSpec::Var(2),
                                    TermSpec::Const(xr),
                                ),
                            ],
                            3usize,
                        )
                    }
                    _ => unreachable!(),
                };

                let st = compute_drl_f4_basis(&polys, nvars, p, &mut c);
                peak_f4_cells = peak_f4_cells.max(st.peak_f4_cells);
                if !st.unit_ideal {
                    let triples = extract_fb_triples_from_basis(&st.basis, &fb_xs, nvars, p, &mut c);
                    for tr in triples {
                        let pts3: Vec<((u64, u64), u64)> = tr
                            .iter()
                            .map(|&x| *fb_pts.iter().find(|&&((fx, _), _)| fx == x).unwrap())
                            .collect();
                        for mask in 0..8usize {
                            let mut sum_pt: AffinePoint = None;
                            let mut sum_log = 0u64;
                            for (idx, &(pt_i, log_i)) in pts3.iter().enumerate() {
                                let neg_bit = (mask >> idx) & 1 == 1;
                                let s_pt = if neg_bit { curve.neg(Some(pt_i)) } else { Some(pt_i) };
                                sum_pt = curve.add_counted(sum_pt, s_pt, &mut c);
                                sum_log = if neg_bit {
                                    fp_sub(sum_log, log_i, r)
                                } else {
                                    fp_add(sum_log, log_i, r)
                                };
                            }
                            if sum_pt == r_pt {
                                // a_t + b_t * x* = sum_log (mod r)
                                let b_inv = fp_inv_c(b_t, r, &mut c);
                                let x_rec = fp_mul_c(fp_sub(sum_log, a_t, r), b_inv, r, &mut c);
                                let wall_ns = t0.elapsed().as_nanos() as u64;
                                let ok = curve.scalar_mul(x_rec, g_pt) == q_pt;
                                return BlindDlpResult {
                                    recovered_scalar: x_rec,
                                    verified: ok,
                                    ops30: c.ops30(),
                                    wall_ns,
                                    probes_or_steps: probes,
                                    peak_f4_cells,
                                };
                            }
                        }
                    }
                }
            } else {
                // R_t == O => a_t + b_t * x* == 0 (mod r)
                let b_inv = fp_inv_c(b_t, r, &mut c);
                let x_rec = fp_mul_c(fp_sub(0, a_t, r), b_inv, r, &mut c);
                let wall_ns = t0.elapsed().as_nanos() as u64;
                let ok = curve.scalar_mul(x_rec, g_pt) == q_pt;
                return BlindDlpResult {
                    recovered_scalar: x_rec,
                    verified: ok,
                    ops30: c.ops30(),
                    wall_ns,
                    probes_or_steps: probes,
                    peak_f4_cells,
                };
            }
        }

        // Advance walk step `R_{t+1} = R_t + step_pt`
        r_pt = curve.add_counted(r_pt, step_pt, &mut c);
        a_t = fp_add(a_t, step_a, r);
        b_t = fp_add(b_t, step_b, r);
        if b_t == 0 {
            r_pt = curve.add_counted(r_pt, q_pt, &mut c);
            b_t = 1;
        }
    }
}

/// Cold negation-folded Meet-in-the-Middle / Baby-Step Giant-Step blind ECDLP baseline (`engineered_mitm`).
pub fn solve_blind_ecdlp_engineered_mitm(
    curve: &PrimeCurve,
    q_target: (u64, u64),
) -> BlindDlpResult {
    let t0 = Instant::now();
    let mut c = OpCounter::default();
    let r = curve.r;
    let g_pt = Some(curve.g);
    let q_pt = Some(q_target);

    // Baby steps 1..=m_half store `x([j]G) -> (y([j]G), j)` using +/- negation symmetry (`step = 2 * m_half`).
    let m_half = ((r as f64 / 2.0).sqrt().ceil() as u64).max(2);
    let mut table: HashMap<u64, (u64, u64)> = HashMap::with_capacity(m_half as usize * 2);
    let mut cur: AffinePoint = None;
    let mut steps = 0u64;
    for j in 1..=m_half {
        cur = curve.add_counted(cur, g_pt, &mut c);
        steps += 1;
        if let Some((xj, yj)) = cur {
            table.entry(xj).or_insert((yj, j));
        }
    }
    // Giant stride `S = [2 * m_half]G`
    let stride = curve.add_counted(cur, cur, &mut c);
    let neg_stride = curve.neg(stride);
    let giant_max = r / (2 * m_half) + 2;

    let mut gamma = q_pt;
    for i in 0..=giant_max {
        let base_i = (i * 2 * m_half) % r;
        match gamma {
            None => {
                let x_rec = base_i % r;
                let wall_ns = t0.elapsed().as_nanos() as u64;
                let ok = curve.scalar_mul(x_rec, g_pt) == q_pt;
                return BlindDlpResult {
                    recovered_scalar: x_rec,
                    verified: ok,
                    ops30: c.ops30(),
                    wall_ns,
                    probes_or_steps: steps,
                    peak_f4_cells: 0,
                };
            }
            Some((xg, yg)) => {
                if let Some(&(yb, j)) = table.get(&xg) {
                    let x_rec = if yg == yb {
                        fp_add(base_i, j % r, r)
                    } else {
                        fp_sub(base_i, j % r, r)
                    };
                    let wall_ns = t0.elapsed().as_nanos() as u64;
                    let ok = curve.scalar_mul(x_rec, g_pt) == q_pt;
                    if ok {
                        return BlindDlpResult {
                            recovered_scalar: x_rec,
                            verified: true,
                            ops30: c.ops30(),
                            wall_ns,
                            probes_or_steps: steps,
                            peak_f4_cells: 0,
                        };
                    }
                }
            }
        }
        gamma = curve.add_counted(gamma, neg_stride, &mut c);
        steps += 1;
    }
    panic!("engineered_mitm failed to recover blind scalar on r={r}");
}

/// Cold 16-partition cycle-free r-adding Pollard's rho blind ECDLP baseline (`cyclefree_pollard_rho`).
pub fn solve_blind_ecdlp_cyclefree_rho(
    curve: &PrimeCurve,
    q_target: (u64, u64),
    rho_seed: u64,
) -> BlindDlpResult {
    let t0 = Instant::now();
    let mut c = OpCounter::default();
    let r = curve.r;
    let g_pt = Some(curve.g);
    let q_pt = Some(q_target);
    let mut rng = SplitMix64::new(rho_seed);
    let mut total_steps = 0u64;

    loop {
        // Build 16-partition r-adding table `S_u = [alpha_u]G + [beta_u]Q`
        let mut table_pts = [None; 16];
        let mut table_a = [0u64; 16];
        let mut table_b = [0u64; 16];
        for u in 0..16 {
            let au = 1 + rng.next_range(r - 1);
            let bu = 1 + rng.next_range(r - 1);
            let pa = curve.scalar_mul_counted(au, g_pt, &mut c);
            let pb = curve.scalar_mul_counted(bu, q_pt, &mut c);
            table_pts[u] = curve.add_counted(pa, pb, &mut c);
            table_a[u] = au;
            table_b[u] = bu;
        }

        let step_fn = |pt: AffinePoint, a: u64, b: u64, cnt: &mut OpCounter| -> (AffinePoint, u64, u64) {
            match pt {
                None => {
                    // Deterministic escape from O
                    (
                        curve.add_counted(g_pt, q_pt, cnt),
                        fp_add(a, 1, r),
                        fp_add(b, 1, r),
                    )
                }
                Some((x, _)) => {
                    let idx = (x & 15) as usize;
                    // Stateless cycle-free guard: if x mod 32 == 0, double instead of adding S_idx
                    if x & 31 == 0 {
                        (
                            curve.add_counted(pt, pt, cnt),
                            fp_add(a, a, r),
                            fp_add(b, b, r),
                        )
                    } else {
                        (
                            curve.add_counted(pt, table_pts[idx], cnt),
                            fp_add(a, table_a[idx], r),
                            fp_add(b, table_b[idx], r),
                        )
                    }
                }
            }
        };

        let a0 = 1 + rng.next_range(r - 1);
        let b0 = 1 + rng.next_range(r - 1);
        let start = curve.add_counted(
            curve.scalar_mul_counted(a0, g_pt, &mut c),
            curve.scalar_mul_counted(b0, q_pt, &mut c),
            &mut c,
        );

        // Brent's cycle finder
        let mut tortoise = start;
        let mut ta = a0;
        let mut tb = b0;
        let (mut hare, mut ha, mut hb) = step_fn(start, a0, b0, &mut c);
        total_steps += 1;
        let mut power = 1u64;
        let mut lam = 1u64;
        let max_iter = 16 * r;
        let mut iter = 0u64;

        while tortoise != hare && iter < max_iter {
            if power == lam {
                tortoise = hare;
                ta = ha;
                tb = hb;
                power <<= 1;
                lam = 0;
            }
            let nxt = step_fn(hare, ha, hb, &mut c);
            hare = nxt.0;
            ha = nxt.1;
            hb = nxt.2;
            lam += 1;
            iter += 1;
            total_steps += 1;
        }

        if tortoise == hare {
            let db = fp_sub(tb, hb, r);
            if db != 0 {
                let da = fp_sub(ha, ta, r);
                let x_rec = fp_mul(da, fp_inv(db, r), r);
                c.inv += 1;
                c.mul += 1;
                let wall_ns = t0.elapsed().as_nanos() as u64;
                let ok = curve.scalar_mul(x_rec, g_pt) == q_pt;
                assert!(ok, "cyclefree_pollard_rho collision scalar mismatch");
                return BlindDlpResult {
                    recovered_scalar: x_rec,
                    verified: true,
                    ops30: c.ops30(),
                    wall_ns,
                    probes_or_steps: total_steps,
                    peak_f4_cells: 0,
                };
            }
        }
    }
}
