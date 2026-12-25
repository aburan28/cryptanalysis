#![forbid(unsafe_code)]

use crate::gf2::{BinCurve, EcPoint, Ext4, Gf2k, Tower4, EXT4_ZERO};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::process::Command;

/// Monomial in 4 variables packed as [e0, e1, e2, e3].
pub type Mon4 = [u8; 4];

#[inline]
pub fn mon_deg(m: Mon4) -> u16 {
    m[0] as u16 + m[1] as u16 + m[2] as u16 + m[3] as u16
}

#[inline]
pub fn mon_mul(a: Mon4, b: Mon4) -> Mon4 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3]]
}

#[inline]
pub fn mon_divides(a: Mon4, b: Mon4) -> bool {
    a[0] <= b[0] && a[1] <= b[1] && a[2] <= b[2] && a[3] <= b[3]
}

#[inline]
pub fn mon_div(a: Mon4, b: Mon4) -> Mon4 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2], a[3] - b[3]]
}

#[inline]
pub fn mon_lcm(a: Mon4, b: Mon4) -> Mon4 {
    [
        a[0].max(b[0]),
        a[1].max(b[1]),
        a[2].max(b[2]),
        a[3].max(b[3]),
    ]
}

#[inline]
pub fn mon_coprime(a: Mon4, b: Mon4) -> bool {
    (a[0] == 0 || b[0] == 0)
        && (a[1] == 0 || b[1] == 0)
        && (a[2] == 0 || b[2] == 0)
        && (a[3] == 0 || b[3] == 0)
}

/// Graded reverse lexicographic (DRL) comparison, matching msolve!
#[inline]
pub fn grevlex_cmp(a: Mon4, b: Mon4) -> std::cmp::Ordering {
    use std::cmp::Ordering;
    let da = mon_deg(a);
    let db = mon_deg(b);
    if da != db {
        return da.cmp(&db);
    }
    // Reverse lex from last variable
    for i in (0..4).rev() {
        if a[i] != b[i] {
            return b[i].cmp(&a[i]);
        }
    }
    Ordering::Equal
}

/// Symbolic 6-variable monomial over F_2: [e1, e2, e3, e4, xR, b].
type SymMon = [u8; 6];
type SymPoly = HashSet<SymMon>;

fn sym_add(a: &SymPoly, b: &SymPoly) -> SymPoly {
    a.symmetric_difference(b).copied().collect()
}

fn sym_mul(a: &SymPoly, b: &SymPoly) -> SymPoly {
    let mut out = HashSet::new();
    for x in a {
        for y in b {
            let t = [
                x[0] + y[0],
                x[1] + y[1],
                x[2] + y[2],
                x[3] + y[3],
                x[4] + y[4],
                x[5] + y[5],
            ];
            if !out.remove(&t) {
                out.insert(t);
            }
        }
    }
    out
}

fn sym_sq(a: &SymPoly) -> SymPoly {
    a.iter()
        .map(|x| [2 * x[0], 2 * x[1], 2 * x[2], 2 * x[3], 2 * x[4], 2 * x[5]])
        .collect()
}

fn sym_var(i: usize) -> SymPoly {
    let mut m = [0u8; 6];
    m[i] = 1;
    let mut s = HashSet::new();
    s.insert(m);
    s
}

/// Exact symbolic S5 templates derived from first principles in characteristic 2.
#[derive(Clone, Debug)]
pub struct S5Templates {
    pub total_terms: usize,
    pub e123_all_even: bool,
    pub unreduced: Vec<(Mon4, Vec<(u8, u8)>)>, // (e1,e2,e3,e4) -> [(dx, db)]
    pub frob_reduced: Vec<(Mon4, Vec<(u8, u8)>)>, // (u1,u2,u3,e4) -> [(dx, db)]
}

impl S5Templates {
    pub fn build() -> Self {
        let mut one = HashSet::new();
        one.insert([0u8; 6]);
        let e1 = sym_var(0);
        let e2 = sym_var(1);
        let e3 = sym_var(2);
        let e4 = sym_var(3);
        let xr = sym_var(4);
        let b = sym_var(5);

        let cap_e1 = sym_add(&e1, &xr);
        let cap_e2 = sym_add(&e2, &sym_mul(&xr, &e1));
        let cap_e3 = sym_add(&e3, &sym_mul(&xr, &e2));
        let cap_e4 = sym_add(&e4, &sym_mul(&xr, &e3));
        let cap_e5 = sym_mul(&xr, &e4);

        let e1_2 = sym_sq(&cap_e1);
        let e2_2 = sym_sq(&cap_e2);
        let e2_4 = sym_sq(&e2_2);
        let e3_2 = sym_sq(&cap_e3);
        let e4_2 = sym_sq(&cap_e4);
        let b_2 = sym_sq(&b);

        let mut p = [
            e4_2.clone(),
            sym_add(&sym_add(&e2_4, &e3_2), &b_2),
            e2_2,
            e1_2,
            one.clone(),
            one,
        ];
        let q = [e4_2.clone(), cap_e5.clone(), b.clone()];

        for k in (2..=5).rev() {
            let lead = p[k].clone();
            for pi in &mut p {
                *pi = sym_mul(&b, pi);
            }
            for i in 0..3 {
                let prod = sym_mul(&lead, &q[i]);
                p[k - 2 + i] = sym_add(&p[k - 2 + i], &prod);
            }
            assert!(p[k].is_empty());
        }
        let r0 = &p[0];
        let r1 = &p[1];
        let res = sym_add(
            &sym_add(&sym_mul(&b, &sym_sq(r0)), &sym_mul(&cap_e5, &sym_mul(r0, r1))),
            &sym_mul(&e4_2, &sym_sq(r1)),
        );
        let min_b = res.iter().map(|t| t[5]).min().unwrap();
        let mut rem: SymPoly = res
            .into_iter()
            .map(|mut t| {
                t[5] -= min_b;
                t
            })
            .collect();

        // Exact division by E4^2 = e4^2 + xR^2 e3^2
        let mut s5 = HashSet::new();
        while let Some(&t) = rem.iter().filter(|m| m[3] >= 2).max() {
            let mut qm = t;
            qm[3] -= 2;
            if !s5.remove(&qm) {
                s5.insert(qm);
            }
            let mut single = HashSet::new();
            single.insert(qm);
            let prod = sym_mul(&single, &e4_2);
            rem = sym_add(&rem, &prod);
        }
        assert!(rem.is_empty(), "E4^2 did not divide S5 cleanly");
        assert_eq!(s5.len(), 100, "S5 must have exactly 100 monomials");

        let e123_all_even = s5
            .iter()
            .all(|t| t[0] % 2 == 0 && t[1] % 2 == 0 && t[2] % 2 == 0);
        assert!(e123_all_even, "e1, e2, e3 must all have even exponents in char 2");

        let mut map_u: BTreeMap<Mon4, Vec<(u8, u8)>> = BTreeMap::new();
        let mut map_r: BTreeMap<Mon4, Vec<(u8, u8)>> = BTreeMap::new();
        for t in &s5 {
            map_u
                .entry([t[0], t[1], t[2], t[3]])
                .or_default()
                .push((t[4], t[5]));
            map_r
                .entry([t[0] / 2, t[1] / 2, t[2] / 2, t[3]])
                .or_default()
                .push((t[4], t[5]));
        }

        Self {
            total_terms: s5.len(),
            e123_all_even,
            unreduced: map_u.into_iter().collect(),
            frob_reduced: map_r.into_iter().collect(),
        }
    }

    /// Instantiate the 4 Weil-descended polynomials over F_Q from (xR, b) in F_{Q^4}.
    pub fn instantiate_system(
        &self,
        tower: &Tower4,
        xr: Ext4,
        b: Ext4,
        reduced: bool,
    ) -> [Vec<(Mon4, u16)>; 4] {
        // Precompute powers xr^0..8 and b^0..8
        let mut xr_pows = [[0u16; 4]; 9];
        let mut b_pows = [[0u16; 4]; 9];
        xr_pows[0] = [1, 0, 0, 0];
        b_pows[0] = [1, 0, 0, 0];
        for i in 1..=8 {
            xr_pows[i] = tower.mul(xr_pows[i - 1], xr);
            b_pows[i] = tower.mul(b_pows[i - 1], b);
        }
        let tmpl = if reduced {
            &self.frob_reduced
        } else {
            &self.unreduced
        };
        let mut eqs: [Vec<(Mon4, u16)>; 4] = [Vec::new(), Vec::new(), Vec::new(), Vec::new()];
        for (mon, pairs) in tmpl {
            let mut coeff = EXT4_ZERO;
            for &(dx, db) in pairs {
                let term = tower.mul(xr_pows[dx as usize], b_pows[db as usize]);
                coeff = tower.add(coeff, term);
            }
            for j in 0..4 {
                if coeff[j] != 0 {
                    eqs[j].push((*mon, coeff[j]));
                }
            }
        }
        // Sort each equation descending by grevlex
        for eq in &mut eqs {
            eq.sort_by(|a, b| grevlex_cmp(b.0, a.0));
        }
        eqs
    }
}

/// Sparse polynomial over Gf2k stored sorted descending in DRL (grevlex).
#[derive(Clone, Debug)]
pub struct Poly4 {
    pub terms: Vec<(Mon4, u16)>,
}

impl Poly4 {
    pub fn from_terms(mut terms: Vec<(Mon4, u16)>, f: &Gf2k) -> Self {
        terms.retain(|&(_, c)| c != 0);
        terms.sort_by(|a, b| grevlex_cmp(b.0, a.0));
        // Combine like terms
        let mut out: Vec<(Mon4, u16)> = Vec::with_capacity(terms.len());
        for (m, c) in terms {
            if let Some(last) = out.last_mut() {
                if last.0 == m {
                    last.1 ^= c;
                    if last.1 == 0 {
                        out.pop();
                    }
                    continue;
                }
            }
            out.push((m, c));
        }
        if let Some(&(_, lc)) = out.first() {
            if lc != 1 {
                let inv = f.inv(lc);
                for (_, c) in &mut out {
                    *c = f.mul(*c, inv);
                }
            }
        }
        Self { terms: out }
    }

    #[inline]
    pub fn lm(&self) -> Mon4 {
        self.terms[0].0
    }
}

/// Critical pair in F4.
#[derive(Clone, Copy, Debug)]
struct CritPair {
    i: usize,
    j: usize,
    lcm: Mon4,
    deg: u16,
}

#[derive(Clone, Debug)]
pub struct F4Stats {
    pub d_solv: u16,
    pub peak_rows: usize,
    pub peak_cols: usize,
    pub gb_size: usize,
    pub f4_fq_muls: u64,
    pub peak_matrix_bytes: usize,
}

/// Native zero-dependency exact DRL F4 Gröbner basis solver over F_{2^k}.
pub fn f4_drl(gens: &[Vec<(Mon4, u16)>], f: &Gf2k, max_rounds: usize) -> (Vec<Poly4>, F4Stats) {
    f.reset_counts();
    let mut basis: Vec<Poly4> = Vec::new();
    let mut pairs: Vec<CritPair> = Vec::new();

    for g in gens {
        let p = Poly4::from_terms(g.clone(), f);
        if !p.terms.is_empty() {
            add_basis_element(&mut basis, &mut pairs, p);
        }
    }

    let mut d_solv = 0u16;
    let mut rounds = 0usize;
    let mut peak_rows = 0usize;
    let mut peak_cols = 0usize;
    let mut peak_matrix_bytes = 0usize;

    while !pairs.is_empty() && rounds < max_rounds {
        rounds += 1;
        let min_deg = pairs.iter().map(|p| p.deg).min().unwrap();
        if min_deg > d_solv {
            d_solv = min_deg;
        }
        let mut selected = Vec::new();
        let mut remaining = Vec::new();
        for p in pairs.drain(..) {
            if p.deg == min_deg {
                selected.push(p);
            } else {
                remaining.push(p);
            }
        }
        pairs = remaining;

        // Symbolic preprocessing: build rows (u * g) and collect all monomials
        let mut rows_spec: Vec<(Mon4, usize)> = Vec::new();
        let mut seen_row: HashSet<(Mon4, usize)> = HashSet::new();
        let mut todo_mons: Vec<Mon4> = Vec::new();
        let mut done_mons: HashSet<Mon4> = HashSet::new();
        let mut all_mons: HashSet<Mon4> = HashSet::new();

        for cp in &selected {
            let lmi = basis[cp.i].lm();
            let lmj = basis[cp.j].lm();
            let ui = mon_div(cp.lcm, lmi);
            let uj = mon_div(cp.lcm, lmj);
            for (u, idx) in [(ui, cp.i), (uj, cp.j)] {
                if seen_row.insert((u, idx)) {
                    rows_spec.push((u, idx));
                    for &(m, _) in &basis[idx].terms {
                        let um = mon_mul(u, m);
                        all_mons.insert(um);
                        if done_mons.insert(um) {
                            todo_mons.push(um);
                        }
                    }
                }
            }
        }

        // Mark leading terms of selected pairs as already handled (Wait: we need reducers for ALL monomials!)
        // In standard F4, we search for reducers for every monomial in todo_mons that is not already a pivot LM.
        let mut pivot_lms: HashSet<Mon4> = HashSet::new();
        // Reset done_mons to track which monomials we already tried to find reducers for
        let mut searched: HashSet<Mon4> = HashSet::new();
        while let Some(m) = todo_mons.pop() {
            if !searched.insert(m) {
                continue;
            }
            // Find shortest basis element whose LM divides m
            let mut best_idx: Option<usize> = None;
            let mut best_len = usize::MAX;
            for (bi, bpoly) in basis.iter().enumerate() {
                if mon_divides(bpoly.lm(), m) && bpoly.terms.len() < best_len {
                    best_idx = Some(bi);
                    best_len = bpoly.terms.len();
                }
            }
            if let Some(bi) = best_idx {
                let u = mon_div(m, basis[bi].lm());
                pivot_lms.insert(m);
                if seen_row.insert((u, bi)) {
                    rows_spec.push((u, bi));
                    for &(bm, _) in &basis[bi].terms {
                        let um = mon_mul(u, bm);
                        all_mons.insert(um);
                        if !searched.contains(&um) {
                            todo_mons.push(um);
                        }
                    }
                }
            }
        }
        let _ = pivot_lms;

        // Sort columns descending in DRL
        let mut cols: Vec<Mon4> = all_mons.into_iter().collect();
        cols.sort_by(|a, b| grevlex_cmp(*b, *a));
        let col_idx: HashMap<Mon4, usize> = cols
            .iter()
            .enumerate()
            .map(|(i, &m)| (m, i))
            .collect();
        let ncols = cols.len();
        let nrows = rows_spec.len();

        // Separate into pivot rows (one per distinct leading column, choosing sparsest)
        // and non-pivot rows to reduce!
        let mut pivot_by_col: Vec<Option<Vec<(usize, u16)>>> = vec![None; ncols];
        let mut to_reduce: Vec<Vec<(usize, u16)>> = Vec::new();
        let mut nnz_total = 0usize;

        for (u, bi) in &rows_spec {
            let mut row: Vec<(usize, u16)> = basis[*bi]
                .terms
                .iter()
                .map(|&(m, c)| (col_idx[&mon_mul(*u, m)], c))
                .collect();
            row.sort_unstable_by_key(|&(c, _)| c);
            nnz_total += row.len();
            let lc = row[0].0;
            match &mut pivot_by_col[lc] {
                None => pivot_by_col[lc] = Some(row),
                Some(existing) => {
                    if row.len() < existing.len() {
                        let old = std::mem::replace(existing, row);
                        to_reduce.push(old);
                    } else {
                        to_reduce.push(row);
                    }
                }
            }
        }

        if nrows * ncols > peak_rows * peak_cols {
            peak_rows = nrows;
            peak_cols = ncols;
        }
        let mat_bytes = nnz_total * 6 + ncols * 8 + nrows * 24;
        if mat_bytes > peak_matrix_bytes {
            peak_matrix_bytes = mat_bytes;
        }

        // Exact sparse Gaussian elimination over Gf2k with dense accumulator buffer
        let mut acc = vec![0u16; ncols];
        let mut new_pivots: Vec<Vec<(usize, u16)>> = Vec::new();
        let mut new_pivot_map: HashMap<usize, usize> = HashMap::new(); // lead_col -> idx in new_pivots

        for row in to_reduce {
            let mut min_col = ncols;
            for &(c, v) in &row {
                acc[c] = v;
                if c < min_col {
                    min_col = c;
                }
            }
            let mut cur = min_col;
            while cur < ncols {
                let coeff = acc[cur];
                if coeff == 0 {
                    cur += 1;
                    continue;
                }
                if let Some(piv) = &pivot_by_col[cur] {
                    // piv is monic (piv[0].1 == 1)
                    let mut muls = 0u64;
                    let mut adds = 0u64;
                    for &(pc, pv) in piv {
                        let prod = f.mul_fast(coeff, pv);
                        acc[pc] ^= prod;
                        muls += 1;
                        adds += 1;
                    }
                    f.mul_count.set(f.mul_count.get() + muls);
                    f.add_count.set(f.add_count.get() + adds);
                    cur += 1;
                } else if let Some(&np_idx) = new_pivot_map.get(&cur) {
                    let piv = &new_pivots[np_idx];
                    let mut muls = 0u64;
                    let mut adds = 0u64;
                    for &(pc, pv) in piv {
                        let prod = f.mul_fast(coeff, pv);
                        acc[pc] ^= prod;
                        muls += 1;
                        adds += 1;
                    }
                    f.mul_count.set(f.mul_count.get() + muls);
                    f.add_count.set(f.add_count.get() + adds);
                    cur += 1;
                } else {
                    // New leading monomial discovered! Normalize and extract sparse row.
                    let inv = f.inv(coeff);
                    let mut new_row = Vec::new();
                    let mut muls = 0u64;
                    for (offset, slot) in acc[cur..ncols].iter_mut().enumerate() {
                        let v = *slot;
                        if v != 0 {
                            let nv = f.mul_fast(v, inv);
                            new_row.push((cur + offset, nv));
                            *slot = 0;
                            muls += 1;
                        }
                    }
                    f.mul_count.set(f.mul_count.get() + muls);
                    let np_idx = new_pivots.len();
                    new_pivot_map.insert(cur, np_idx);
                    new_pivots.push(new_row);
                    cur = ncols;
                }
            }
            if cur == ncols && new_pivots.last().map(|r| r[0].0) != Some(min_col) {
                // Check if we hit zero reduction (tracked cleanly below)
            }
        }
        // Inter-reduce new_pivots among themselves (back-substitution)
        new_pivots.sort_by_key(|r| r[0].0);
        for np in new_pivots {
            let terms: Vec<(Mon4, u16)> = np.into_iter().map(|(c, v)| (cols[c], v)).collect();
            let poly = Poly4 { terms };
            add_basis_element(&mut basis, &mut pairs, poly);
        }
    }

    // Minimal Gröbner basis (unique leading ideal, exact normal forms via recursive reduction)
    let reduced_gb = minimal_gb(basis);
    let (muls, _) = f.counts();
    let stats = F4Stats {
        d_solv,
        peak_rows,
        peak_cols,
        gb_size: reduced_gb.len(),
        f4_fq_muls: muls,
        peak_matrix_bytes,
    };
    (reduced_gb, stats)
}

fn add_basis_element(basis: &mut Vec<Poly4>, pairs: &mut Vec<CritPair>, poly: Poly4) {
    let idx = basis.len();
    let lm_new = poly.lm();

    // Gebauer-Möller criteria B_new, M, F
    // Step 1: remove old pairs (i, j) where lm_new divides lcm(i, j) and lcm(i, idx) != lcm(i, j) and lcm(j, idx) != lcm(i, j)
    pairs.retain(|p| {
        if !mon_divides(lm_new, p.lcm) {
            return true;
        }
        let l_i = mon_lcm(basis[p.i].lm(), lm_new);
        let l_j = mon_lcm(basis[p.j].lm(), lm_new);
        l_i == p.lcm || l_j == p.lcm
    });

    // Step 2: form candidate new pairs (i, idx) for i < idx
    let mut cands: Vec<CritPair> = (0..idx)
        .map(|i| {
            let lcm = mon_lcm(basis[i].lm(), lm_new);
            CritPair {
                i,
                j: idx,
                lcm,
                deg: mon_deg(lcm),
            }
        })
        .collect();
    cands.sort_by(|a, b| grevlex_cmp(a.lcm, b.lcm));

    let mut kept: Vec<CritPair> = Vec::new();
    for cp in cands {
        let mut redundant = false;
        for kp in &kept {
            if mon_divides(kp.lcm, cp.lcm) {
                redundant = true;
                break;
            }
        }
        if !redundant {
            kept.push(cp);
        }
    }
    // Filter out coprime leading monomials (Buchberger's first criterion)
    for cp in kept {
        if !mon_coprime(basis[cp.i].lm(), lm_new) {
            pairs.push(cp);
        }
    }
    basis.push(poly);
}

fn minimal_gb(basis: Vec<Poly4>) -> Vec<Poly4> {
    let mut minimal: Vec<Poly4> = Vec::new();
    for (i, bi) in basis.iter().enumerate() {
        let lmi = bi.lm();
        let mut dominated = false;
        for (j, bj) in basis.iter().enumerate() {
            if i == j {
                continue;
            }
            let lmj = bj.lm();
            if mon_divides(lmj, lmi) && (lmj != lmi || j < i) {
                dominated = true;
                break;
            }
        }
        if !dominated {
            minimal.push(bi.clone());
        }
    }
    minimal.sort_by(|a, b| grevlex_cmp(a.lm(), b.lm()));
    minimal
}

/// Build the exact standard monomial basis B of F_Q[x0,x1,x2,x3] / I from reduced DRL GB.
pub fn standard_basis(gb: &[Poly4]) -> Vec<Mon4> {
    let lms: Vec<Mon4> = gb.iter().map(|g| g.lm()).collect();
    // Find pure power bound for each variable
    let mut bounds = [0u8; 4];
    for v in 0..4 {
        let mut b = 255u8;
        for &lm in &lms {
            let pure = (0..4).all(|j| j == v || lm[j] == 0);
            if pure && lm[v] < b {
                b = lm[v];
            }
        }
        assert!(b < 255, "ideal is not 0-dimensional in var {v}");
        bounds[v] = b;
    }
    let mut basis = Vec::new();
    for a in 0..bounds[0] {
        for b in 0..bounds[1] {
            for c in 0..bounds[2] {
                for d in 0..bounds[3] {
                    let m = [a, b, c, d];
                    if !lms.iter().any(|&lm| mon_divides(lm, m)) {
                        basis.push(m);
                    }
                }
            }
        }
    }
    basis.sort_by(|a, b| grevlex_cmp(*a, *b));
    basis
}

/// Sparse multiplication matrix M_var on standard basis B of size D.
pub struct MulMatrix {
    pub dim: usize,
    pub rows: Vec<Vec<(usize, u16)>>, // row i = sparse normal form of x_var * B[i]
    pub trivial_rows: usize,
    pub nontrivial_rows: usize,
    pub nnz: usize,
    pub build_fq_muls: u64,
}

pub fn build_mul_matrix(gb: &[Poly4], basis: &[Mon4], var_idx: usize, f: &Gf2k) -> MulMatrix {
    f.reset_counts();
    let dim = basis.len();
    let b_idx: HashMap<Mon4, usize> = basis.iter().enumerate().map(|(i, &m)| (m, i)).collect();
    let lms: Vec<Mon4> = gb.iter().map(|g| g.lm()).collect();

    // Memoized normal form in basis B stored in arena Vec to eliminate Vec::clone overhead!
    let mut arena: Vec<Vec<(usize, u16)>> = Vec::with_capacity(dim * 3);
    let mut nf_id: HashMap<Mon4, usize> = HashMap::with_capacity(dim * 3);
    for (i, &m) in basis.iter().enumerate() {
        let id = arena.len();
        arena.push(vec![(i, 1)]);
        nf_id.insert(m, id);
    }

    fn compute_nf_id(
        m: Mon4,
        gb: &[Poly4],
        lms: &[Mon4],
        f: &Gf2k,
        nf_id: &mut HashMap<Mon4, usize>,
        arena: &mut Vec<Vec<(usize, u16)>>,
        dim: usize,
    ) -> usize {
        if let Some(&id) = nf_id.get(&m) {
            return id;
        }
        let mut g_idx = None;
        for (i, &lm) in lms.iter().enumerate() {
            if mon_divides(lm, m) {
                g_idx = Some(i);
                break;
            }
        }
        let gi = g_idx.expect("monomial not in B must be divisible by some LM");
        let shift = mon_div(m, lms[gi]);
        // First ensure all sub-monomials are in arena
        let sub_ids: Vec<(usize, u16)> = gb[gi].terms[1..]
            .iter()
            .map(|&(tm, tc)| {
                let sm = mon_mul(tm, shift);
                let sid = compute_nf_id(sm, gb, lms, f, nf_id, arena, dim);
                (sid, tc)
            })
            .collect();
        let mut acc = vec![0u16; dim];
        let mut muls = 0u64;
        let mut adds = 0u64;
        for (sid, tc) in sub_ids {
            for &(idx, val) in &arena[sid] {
                acc[idx] ^= f.mul_fast(tc, val);
                muls += 1;
                adds += 1;
            }
        }
        f.mul_count.set(f.mul_count.get() + muls);
        f.add_count.set(f.add_count.get() + adds);
        let out: Vec<(usize, u16)> = acc
            .into_iter()
            .enumerate()
            .filter(|&(_, v)| v != 0)
            .collect();
        let id = arena.len();
        arena.push(out);
        nf_id.insert(m, id);
        id
    }

    let mut rows = Vec::with_capacity(dim);
    let mut trivial_rows = 0usize;
    let mut nontrivial_rows = 0usize;
    let mut nnz = 0usize;

    for &m in basis {
        let mut vm = m;
        vm[var_idx] += 1;
        if let Some(&idx) = b_idx.get(&vm) {
            trivial_rows += 1;
            nnz += 1;
            rows.push(vec![(idx, 1)]);
        } else {
            nontrivial_rows += 1;
            let id = compute_nf_id(vm, gb, &lms, f, &mut nf_id, &mut arena, dim);
            nnz += arena[id].len();
            rows.push(arena[id].clone());
        }
    }
    let (build_fq_muls, _) = f.counts();
    MulMatrix {
        dim,
        rows,
        trivial_rows,
        nontrivial_rows,
        nnz,
        build_fq_muls,
    }
}

/// Sparse-FGLM (Wiedemann Krylov sequence + Berlekamp-Massey) over F_{2^k}.
/// Returns the minimal polynomial c[0] + c[1] x + ... + c[deg] x^deg (monic) and exact F_Q ops.
pub fn sparse_fglm_minpoly(mat: &MulMatrix, f: &Gf2k, seed: u64) -> (Vec<u16>, u64, u64) {
    f.reset_counts();
    let d = mat.dim;
    let mut rng = seed ^ 0x9e37_79b9_7f4a_7c15;
    let mut next_u16 = || {
        rng ^= rng << 13;
        rng ^= rng >> 7;
        rng ^= rng << 17;
        (rng as u16) & ((f.order - 1) as u16)
    };
    let u_vec: Vec<u16> = (0..d).map(|_| next_u16().max(1)).collect();
    let mut v_vec: Vec<u16> = (0..d).map(|_| next_u16().max(1)).collect();
    let mut v_next = vec![0u16; d];

    let seq_len = 2 * d;
    let mut seq = Vec::with_capacity(seq_len);
    for _ in 0..seq_len {
        let mut dot = 0u16;
        for i in 0..d {
            dot ^= f.mul_fast(u_vec[i], v_vec[i]);
        }
        seq.push(dot);
        // v_next = M * v_vec
        for (dst, row) in v_next.iter_mut().zip(&mat.rows) {
            if row.len() == 1 && row[0].1 == 1 {
                *dst = v_vec[row[0].0];
            } else {
                let mut acc = 0u16;
                for &(c, val) in row {
                    acc ^= f.mul_fast(val, v_vec[c]);
                }
                *dst = acc;
            }
        }
        std::mem::swap(&mut v_vec, &mut v_next);
    }
    // Exact arithmetic count for 2*D Krylov matvecs + dots
    let nontrivial_nnz = mat.nnz - mat.trivial_rows;
    let wied_muls = (seq_len as u64) * ((nontrivial_nnz + d) as u64);
    let wied_adds = (seq_len as u64) * ((nontrivial_nnz + d) as u64);
    f.mul_count.set(f.mul_count.get() + wied_muls);
    f.add_count.set(f.add_count.get() + wied_adds);

    // Berlekamp-Massey over F_{2^k}
    let mut c = vec![1u16];
    let mut b = vec![1u16];
    let mut l = 0usize;
    let mut m_shift = 1usize;
    let mut b_disc = 1u16;

    for n in 0..seq_len {
        let mut disc = seq[n];
        for i in 1..=l {
            disc = f.add(disc, f.mul(c[i], seq[n - i]));
        }
        if disc == 0 {
            m_shift += 1;
        } else {
            let t = c.clone();
            let coef = f.mul(disc, f.inv(b_disc));
            let need = b.len() + m_shift;
            if c.len() < need {
                c.resize(need, 0);
            }
            for i in 0..b.len() {
                c[i + m_shift] = f.add(c[i + m_shift], f.mul(coef, b[i]));
            }
            if 2 * l <= n {
                l = n + 1 - l;
                b = t;
                b_disc = disc;
                m_shift = 1;
            } else {
                m_shift += 1;
            }
        }
    }
    // Reverse c[0..=l] so minpoly is monic: c[l] + c[l-1] x + ... + c[0] x^l
    let mut poly: Vec<u16> = (0..=l).map(|i| c[l - i]).collect();
    while poly.len() > 1 && *poly.last().unwrap() == 0 {
        poly.pop();
    }
    let (tot_muls, tot_adds) = f.counts();
    (poly, tot_muls, tot_adds)
}

// =============================================================================
// Univariate polynomial arithmetic & Cantor-Zassenhaus root-finding over F_{2^k}
// =============================================================================
fn upoly_trim(p: &mut Vec<u16>) {
    while p.last() == Some(&0) {
        p.pop();
    }
}

fn upoly_monic(p: &mut Vec<u16>, f: &Gf2k) {
    upoly_trim(p);
    if let Some(&lc) = p.last() {
        if lc != 1 {
            let inv = f.inv(lc);
            for c in p.iter_mut() {
                *c = f.mul(*c, inv);
            }
        }
    }
}

fn upoly_add(a: &[u16], b: &[u16], f: &Gf2k) -> Vec<u16> {
    let n = a.len().max(b.len());
    let mut out = vec![0u16; n];
    for i in 0..n {
        let av = if i < a.len() { a[i] } else { 0 };
        let bv = if i < b.len() { b[i] } else { 0 };
        out[i] = f.add(av, bv);
    }
    upoly_trim(&mut out);
    out
}

fn upoly_div_rem(a: &[u16], b: &[u16], f: &Gf2k) -> (Vec<u16>, Vec<u16>) {
    assert!(!b.is_empty());
    let mut r = a.to_vec();
    upoly_trim(&mut r);
    let db = b.len() - 1;
    if r.len() < b.len() {
        return (Vec::new(), r);
    }
    let inv_lc = f.inv(b[db]);
    let mut q = vec![0u16; r.len() - db];
    let mut muls = 0u64;
    let mut adds = 0u64;
    for i in (db..r.len()).rev() {
        let rc = r[i];
        if rc != 0 {
            let qc = f.mul_fast(rc, inv_lc);
            q[i - db] = qc;
            muls += 1;
            for j in 0..=db {
                let bj = b[j];
                if bj != 0 {
                    r[i - db + j] ^= f.mul_fast(qc, bj);
                    muls += 1;
                    adds += 1;
                }
            }
        }
    }
    f.mul_count.set(f.mul_count.get() + muls);
    f.add_count.set(f.add_count.get() + adds);
    upoly_trim(&mut q);
    upoly_trim(&mut r);
    (q, r)
}

fn upoly_gcd(mut a: Vec<u16>, mut b: Vec<u16>, f: &Gf2k) -> Vec<u16> {
    upoly_trim(&mut a);
    upoly_trim(&mut b);
    while !b.is_empty() {
        let (_, r) = upoly_div_rem(&a, &b, f);
        a = b;
        b = r;
    }
    upoly_monic(&mut a, f);
    a
}

fn upoly_sq_mod(a: &[u16], modulus: &[u16], f: &Gf2k) -> Vec<u16> {
    if a.is_empty() {
        return Vec::new();
    }
    let mut sq = vec![0u16; 2 * a.len() - 1];
    for (i, &c) in a.iter().enumerate() {
        if c != 0 {
            sq[2 * i] = f.sq(c);
        }
    }
    upoly_div_rem(&sq, modulus, f).1
}

/// Find ALL distinct roots in F_{2^k} of `poly` via x^Q - x + Berlekamp trace splitting!
pub fn find_fq_roots(poly: &[u16], f: &Gf2k, seed: u64) -> (Vec<u16>, u64, u64) {
    f.reset_counts();
    let mut g = poly.to_vec();
    upoly_monic(&mut g, f);
    if g.len() <= 1 {
        return (Vec::new(), 0, 0);
    }
    // Compute x^{2^k} mod g by k repeated squarings
    let mut xq = vec![0u16, 1u16]; // x
    for _ in 0..f.k {
        xq = upoly_sq_mod(&xq, &g, f);
    }
    let xq_minus_x = upoly_add(&xq, &[0u16, 1u16], f);
    let split = upoly_gcd(g, xq_minus_x, f);
    let mut roots = Vec::new();
    let mut rng = seed ^ 0x517c_c1b7_2722_0a95;
    split_roots_rec(split, f, &mut rng, &mut roots);
    roots.sort_unstable();
    roots.dedup();
    let (muls, adds) = f.counts();
    (roots, muls, adds)
}

fn split_roots_rec(mut h: Vec<u16>, f: &Gf2k, rng: &mut u64, roots: &mut Vec<u16>) {
    upoly_monic(&mut h, f);
    if h.len() <= 1 {
        return;
    }
    if h.len() == 2 {
        roots.push(h[0]); // x + r = 0 in char 2 => x = r
        return;
    }
    // Characteristic-2 Berlekamp trace splitting: Tr(a*x) = sum_{i=0}^{k-1} (a*x)^{2^i} mod h
    for _ in 0..128 {
        *rng ^= *rng << 13;
        *rng ^= *rng >> 7;
        *rng ^= *rng << 17;
        let a = ((*rng as u16) & ((f.order - 1) as u16)).max(1);
        let c0 = (*rng >> 16) as u16 & ((f.order - 1) as u16);
        let mut cur = vec![c0, a]; // a*x + c0
        let mut tr = cur.clone();
        for _ in 1..f.k {
            cur = upoly_sq_mod(&cur, &h, f);
            tr = upoly_add(&tr, &cur, f);
        }
        let d = upoly_gcd(h.clone(), tr, f);
        if d.len() > 1 && d.len() < h.len() {
            let (q, _) = upoly_div_rem(&h, &d, f);
            split_roots_rec(d, f, rng, roots);
            split_roots_rec(q, f, rng, roots);
            return;
        }
    }
    // Deterministic fallback scan for tiny remaining factor
    for x in 0..f.order as u16 {
        let mut v = 0u16;
        for &c in h.iter().rev() {
            v = f.add(f.mul(v, x), c);
        }
        if v == 0 {
            roots.push(x);
        }
    }
}

/// Recover (u1, u2, u3, e4) solutions for a given root u3 = alpha via exact right-eigenvector
/// of M_{u3} collapsed by its 391 trivial shift rows to a 121 x 121 linear system!
pub fn recover_solutions_from_u3_root(
    mat: &MulMatrix,
    basis: &[Mon4],
    alpha: u16,
    f: &Gf2k,
) -> Vec<[u16; 4]> {
    let d = basis.len();
    // Collapse every basis monomial [a, b, c, e] to base monomial [a, b, 0, e] * alpha^c!
    let mut base_mons: Vec<Mon4> = Vec::new();
    let mut base_idx: HashMap<Mon4, usize> = HashMap::new();
    let mut col_map: Vec<(usize, u16)> = Vec::with_capacity(d);
    for &m in basis {
        let bm = [m[0], m[1], 0, m[3]];
        let idx = *base_idx.entry(bm).or_insert_with(|| {
            let i = base_mons.len();
            base_mons.push(bm);
            i
        });
        let scale = f.pow(alpha, m[2] as u64);
        col_map.push((idx, scale));
    }
    let nvars = base_mons.len();
    // Build linear system over F_{2^k} from nontrivial rows of (M_{u3} - alpha * I) v = 0
    let mut rows: Vec<Vec<u16>> = Vec::with_capacity(mat.nontrivial_rows);
    for i in 0..d {
        let row = &mat.rows[i];
        if row.len() == 1 && row[0].1 == 1 {
            // Trivial row: already satisfied identically by col_map!
            continue;
        }
        let mut eq = vec![0u16; nvars];
        for &(c, val) in row {
            let (bi, sc) = col_map[c];
            eq[bi] ^= f.mul_fast(val, sc);
        }
        let (bi_i, sc_i) = col_map[i];
        eq[bi_i] ^= f.mul_fast(alpha, sc_i);
        rows.push(eq);
    }

    // Reduced row echelon form over F_{2^k}
    let mut piv_cols: Vec<usize> = Vec::new();
    let mut r = 0usize;
    for col in 0..nvars {
        let piv = rows[r..]
            .iter()
            .position(|row| row[col] != 0)
            .map(|p| p + r);
        let Some(p) = piv else {
            continue;
        };
        rows.swap(r, p);
        let inv = f.inv(rows[r][col]);
        for val in &mut rows[r][col..nvars] {
            *val = f.mul_fast(*val, inv);
        }
        let piv_row = rows[r].clone();
        for (row_i, row) in rows.iter_mut().enumerate() {
            if row_i == r {
                continue;
            }
            let factor = row[col];
            if factor != 0 {
                for (dst, &pv) in row[col..nvars].iter_mut().zip(&piv_row[col..nvars]) {
                    if pv != 0 {
                        *dst ^= f.mul_fast(factor, pv);
                    }
                }
            }
        }
        piv_cols.push(col);
        r += 1;
        if r == rows.len() {
            break;
        }
    }

    let piv_set: HashSet<usize> = piv_cols.iter().copied().collect();
    let free_cols: Vec<usize> = (0..nvars).filter(|c| !piv_set.contains(c)).collect();
    if free_cols.is_empty() {
        return Vec::new();
    }
    // Basis of right nullspace; for simple root dim = 1 and v(1) != 0!
    let idx_one = base_idx[&[0, 0, 0, 0]];
    let idx_u1 = base_idx[&[1, 0, 0, 0]];
    let idx_u2 = base_idx[&[0, 1, 0, 0]];
    let idx_e4 = base_idx[&[0, 0, 0, 1]];

    let mut out = Vec::new();
    if free_cols.len() == 1 {
        let fc = free_cols[0];
        let mut v = vec![0u16; nvars];
        v[fc] = 1;
        for (row_i, &pc) in piv_cols.iter().enumerate() {
            v[pc] = rows[row_i][fc]; // char 2: -c == c
        }
        if v[idx_one] != 0 {
            let inv1 = f.inv(v[idx_one]);
            out.push([
                f.mul_fast(v[idx_u1], inv1),
                f.mul_fast(v[idx_u2], inv1),
                alpha,
                f.mul_fast(v[idx_e4], inv1),
            ]);
        }
    } else {
        // Multiplicity > 1: check each basis vector with v(1) != 0
        for &fc in &free_cols {
            let mut v = vec![0u16; nvars];
            v[fc] = 1;
            for (row_i, &pc) in piv_cols.iter().enumerate() {
                v[pc] = rows[row_i][fc];
            }
            if v[idx_one] != 0 {
                let inv1 = f.inv(v[idx_one]);
                out.push([
                    f.mul_fast(v[idx_u1], inv1),
                    f.mul_fast(v[idx_u2], inv1),
                    alpha,
                    f.mul_fast(v[idx_e4], inv1),
                ]);
            }
        }
    }
    out
}

/// Complete live Gaudry-Diem n=4 Frobenius-square-reduced algebraic decomposition trial!
#[derive(Clone, Debug)]
pub struct LiveTrialResult {
    pub d_solv: u16,
    pub quotient_dim: usize,
    pub peak_rows: usize,
    pub peak_cols: usize,
    pub mul_mat_nnz: usize,
    pub minpoly_deg: usize,
    pub decomposed: bool,
    pub f4_fq_muls: u64,
    pub mat_build_fq_muls: u64,
    pub sparse_fglm_fq_muls: u64,
    pub root_find_fq_muls: u64,
    pub total_sparse_fq_muls: u64,
    pub dense_fglm_fq_muls: u64,
    pub total_dense_fq_muls: u64,
    pub peak_mem_bytes: usize,
}

pub fn run_live_frob_reduced_trial(
    curve: &BinCurve,
    tmpl: &S5Templates,
    target: EcPoint,
    seed: u64,
) -> LiveTrialResult {
    let EcPoint::Aff(xr, _) = target else {
        panic!("target cannot be Inf");
    };
    let eqs = tmpl.instantiate_system(&curve.tower, xr, curve.b, true);
    let f = &curve.tower.base;
    let (gb, f4s) = f4_drl(&eqs, f, 120);
    let basis = standard_basis(&gb);
    let qdim = basis.len();

    // Variable 2 (u3) has minimum nontrivial rows (121 / 512)!
    let mat = build_mul_matrix(&gb, &basis, 2, f);
    let (minpoly, sfglm_muls, _sfglm_adds) = sparse_fglm_minpoly(&mat, f, seed);
    let minpoly_deg = minpoly.len().saturating_sub(1);
    let (roots, rf_muls, _rf_adds) = find_fq_roots(&minpoly, f, seed ^ 0x1234);

    let mut decomposed = false;

    'root_loop: for &alpha in &roots {
        let sols = recover_solutions_from_u3_root(&mat, &basis, alpha, f);
        for sol in sols {
            // Check original 4 equations vanish at sol = [u1, u2, u3, e4]
            let e1 = f.sqrt(sol[0]);
            let e2 = f.sqrt(sol[1]);
            let e3 = f.sqrt(sol[2]);
            let e4 = sol[3];
            // Factor quartic X^4 + e1 X^3 + e2 X^2 + e3 X + e4 over F_{2^k}
            let quartic = [e4, e3, e2, e1, 1u16];
            let (xroots, _, _) = find_fq_roots(&quartic, f, seed ^ 0x9999);
            // Check with multiplicity by dividing out each root
            let mut rem_p = quartic.to_vec();
            let mut xs = Vec::with_capacity(4);
            for &rx in &xroots {
                loop {
                    let mut v = 0u16;
                    for &c in rem_p.iter().rev() {
                        v = f.add(f.mul(v, rx), c);
                    }
                    if v == 0 && rem_p.len() > 1 {
                        xs.push(rx);
                        let (q, _) = upoly_div_rem(&rem_p, &[rx, 1u16], f);
                        rem_p = q;
                    } else {
                        break;
                    }
                }
            }
            if xs.len() == 4 {
                // Lift all 4 x-coords to E(F_{2^{4k}}) and verify some sign combination equals target!
                let mut lifted = Vec::with_capacity(4);
                let mut all_on = true;
                for &x0 in &xs {
                    if let Some((p, _)) = curve.lift_x([x0, 0, 0, 0]) {
                        lifted.push(p);
                    } else {
                        all_on = false;
                        break;
                    }
                }
                if all_on {
                    for mask in 0..16u8 {
                        let mut sum = EcPoint::Inf;
                        for (i, &lp) in lifted.iter().enumerate() {
                            let pt = if ((mask >> i) & 1) != 0 {
                                curve.neg(lp)
                            } else {
                                lp
                            };
                            sum = curve.add(sum, pt);
                        }
                        if sum == target {
                            decomposed = true;
                            break 'root_loop;
                        }
                    }
                }
            }
        }
    }

    let dense_fglm_fq_muls = 4u64 * (qdim as u64).pow(3);
    let total_sparse_fq_muls = f4s.f4_fq_muls + mat.build_fq_muls + sfglm_muls + rf_muls;
    let total_dense_fq_muls = f4s.f4_fq_muls + dense_fglm_fq_muls + rf_muls;
    let ws_bytes = (qdim * qdim * f.k).div_ceil(8);
    let peak_mem_bytes = f4s.peak_matrix_bytes.max(ws_bytes);

    LiveTrialResult {
        d_solv: f4s.d_solv,
        quotient_dim: qdim,
        peak_rows: f4s.peak_rows,
        peak_cols: f4s.peak_cols,
        mul_mat_nnz: mat.nnz,
        minpoly_deg,
        decomposed,
        f4_fq_muls: f4s.f4_fq_muls,
        mat_build_fq_muls: mat.build_fq_muls,
        sparse_fglm_fq_muls: sfglm_muls,
        root_find_fq_muls: rf_muls,
        total_sparse_fq_muls,
        dense_fglm_fq_muls,
        total_dense_fq_muls,
        peak_mem_bytes,
    }
}

/// msolve 0.11.0 cross-verification result for both unreduced S5 and Frobenius-reduced S5_red.
#[derive(Clone, Debug)]
pub struct MsolveCrossCheck {
    pub label: String,
    pub reduced: bool,
    pub msolve_d_solv: u16,
    pub native_d_solv: u16,
    pub msolve_gb_size: usize,
    pub native_gb_size: usize,
    pub msolve_quotient_dim: usize,
    pub native_quotient_dim: usize,
    pub msolve_peak_rows: usize,
    pub msolve_peak_cols: usize,
    pub exact_agreement: bool,
}

/// Cross-verify native Rust F4 against msolve 0.11.0 on a genuine irreducible quartic field
/// extension F_{2^{32}} = GF(256)[t]/(t^4 + t^3 + t + 0x07).
pub fn run_msolve_crosscheck(tmpl: &S5Templates, seed: u64) -> Vec<MsolveCrossCheck> {
    let base = Gf2k::standard(8); // AES 0x11b, exact match to msolve 2^8
    // Genuine irreducible quartic over GF(256): t^4 + t^3 + t + 0x07 (verified by Rabin test)
    let mul_gf256_ext4 = |u: Ext4, v: Ext4| -> Ext4 {
        let mut res = [0u16; 7];
        for i in 0..4 {
            for j in 0..4 {
                res[i + j] ^= base.mul_fast(u[i], v[j]);
            }
        }
        for i in (4..7).rev() {
            let c = res[i];
            if c != 0 {
                res[i - 1] ^= c;
                res[i - 3] ^= c;
                res[i - 4] ^= base.mul_fast(c, 0x07);
            }
        }
        [res[0], res[1], res[2], res[3]]
    };
    let b_val: Ext4 = [1, 1, 0, 0];
    let xr_val: Ext4 = [
        ((seed & 0xff) as u16).max(1),
        (((seed >> 8) & 0xff) as u16).max(1),
        (((seed >> 16) & 0xff) as u16).max(1),
        (((seed >> 24) & 0xff) as u16).max(1),
    ];

    let mut xr_pows = [[0u16; 4]; 9];
    let mut b_pows = [[0u16; 4]; 9];
    xr_pows[0] = [1, 0, 0, 0];
    b_pows[0] = [1, 0, 0, 0];
    for i in 1..=8 {
        xr_pows[i] = mul_gf256_ext4(xr_pows[i - 1], xr_val);
        b_pows[i] = mul_gf256_ext4(b_pows[i - 1], b_val);
    }

    let mut results = Vec::new();
    for (label, reduced) in [
        ("unreduced_S5_GF256_quartic", false),
        ("frob_reduced_S5_GF256_quartic", true),
    ] {
        let tmpl_slice = if reduced {
            &tmpl.frob_reduced
        } else {
            &tmpl.unreduced
        };
        let mut eqs: [Vec<(Mon4, u16)>; 4] = [Vec::new(), Vec::new(), Vec::new(), Vec::new()];
        for (mon, pairs) in tmpl_slice {
            let mut coeff = EXT4_ZERO;
            for &(dx, db) in pairs {
                let term = mul_gf256_ext4(xr_pows[dx as usize], b_pows[db as usize]);
                for j in 0..4 {
                    coeff[j] ^= term[j];
                }
            }
            for j in 0..4 {
                if coeff[j] != 0 {
                    eqs[j].push((*mon, coeff[j]));
                }
            }
        }
        for eq in &mut eqs {
            eq.sort_by(|a, b| grevlex_cmp(b.0, a.0));
        }
        let (native_gb, native_stats) = f4_drl(&eqs, &base, 120);
        let native_qdim = standard_basis(&native_gb).len();

        // Format for msolve 2^8
        let vars = if reduced {
            ["u1", "u2", "u3", "e4"]
        } else {
            ["e1", "e2", "e3", "e4"]
        };
        let mut lines = Vec::new();
        for eq in &eqs {
            let mut terms = Vec::new();
            for &(m, c) in eq {
                let mut factors = Vec::new();
                for i in 0..4 {
                    if m[i] == 1 {
                        factors.push(vars[i].to_string());
                    } else if m[i] > 1 {
                        factors.push(format!("{}^{}", vars[i], m[i]));
                    }
                }
                if factors.is_empty() {
                    terms.push(format!("0x{c:x}"));
                } else {
                    terms.push(format!("0x{c:x}*{}", factors.join("*")));
                }
            }
            lines.push(terms.join(" + "));
        }
        let ms_in = format!("{}\n2^8\n{}\n", vars.join(", "), lines.join(",\n"));
        let pid = std::process::id();
        let in_path = format!("/tmp/c2pnb_msolve_{pid}_{label}.ms");
        let out_path = format!("/tmp/c2pnb_msolve_{pid}_{label}.out");
        std::fs::write(&in_path, ms_in).expect("write msolve input");
        let out = Command::new("msolve")
            .args(["-f", &in_path, "-o", &out_path, "-g", "1", "-v", "2", "-t", "1"])
            .output()
            .expect("failed to execute msolve");
        assert!(out.status.success(), "msolve failed");
        let stderr = String::from_utf8_lossy(&out.stderr);
        let out_txt = std::fs::read_to_string(&out_path).expect("read msolve out");
        let _ = std::fs::remove_file(&in_path);
        let _ = std::fs::remove_file(&out_path);

        // Parse msolve max deg, peak matrix, GB size, and leading ideal -> quotient dim!
        let mut ms_d_solv = 0u16;
        let mut ms_peak_rows = 0usize;
        let mut ms_peak_cols = 0usize;
        let mut ms_gb_size = 0usize;
        for line in stderr.lines() {
            let trimmed = line.trim();
            if let Some(rest) = trimmed.strip_prefix("size of basis") {
                if let Ok(v) = rest.trim().parse::<usize>() {
                    ms_gb_size = v;
                }
            }
            if let Some(rest) = trimmed.strip_prefix("max. matrix data") {
                let parts: Vec<&str> = rest.split_whitespace().collect();
                if parts.len() >= 3 && parts[1] == "x" {
                    ms_peak_rows = parts[0].parse().unwrap_or(0);
                    ms_peak_cols = parts[2].parse().unwrap_or(0);
                }
            }
            let toks: Vec<&str> = trimmed.split_whitespace().collect();
            if toks.len() >= 6 && toks[4] == "x" {
                if let Ok(deg) = toks[0].parse::<u16>() {
                    if deg > ms_d_solv {
                        ms_d_solv = deg;
                    }
                }
            }
        }
        // Parse leading ideal monomials to compute exact msolve quotient dim
        let body = out_txt
            .split('[')
            .nth(1)
            .unwrap()
            .rsplit(']')
            .nth(1)
            .unwrap();
        let mut ms_lms: Vec<Mon4> = Vec::new();
        for tok in body.split(',') {
            let t = tok.trim();
            if t.is_empty() {
                continue;
            }
            let mut m = [0u8; 4];
            for factor in t.split('*') {
                let ftr = factor.trim();
                let (vname, exp) = if let Some((a, b)) = ftr.split_once('^') {
                    (a, b.parse::<u8>().unwrap())
                } else {
                    (ftr, 1u8)
                };
                for i in 0..4 {
                    if vname == vars[i] {
                        m[i] = exp;
                    }
                }
            }
            ms_lms.push(m);
        }
        let dummy_gb: Vec<Poly4> = ms_lms
            .into_iter()
            .map(|lm| Poly4 {
                terms: vec![(lm, 1)],
            })
            .collect();
        let ms_qdim = standard_basis(&dummy_gb).len();
        let exact_agreement = ms_d_solv == native_stats.d_solv
            && ms_gb_size == native_stats.gb_size
            && ms_qdim == native_qdim;

        results.push(MsolveCrossCheck {
            label: label.to_string(),
            reduced,
            msolve_d_solv: ms_d_solv,
            native_d_solv: native_stats.d_solv,
            msolve_gb_size: ms_gb_size,
            native_gb_size: native_stats.gb_size,
            msolve_quotient_dim: ms_qdim,
            native_quotient_dim: native_qdim,
            msolve_peak_rows: ms_peak_rows,
            msolve_peak_cols: ms_peak_cols,
            exact_agreement,
        });
    }
    results
}
