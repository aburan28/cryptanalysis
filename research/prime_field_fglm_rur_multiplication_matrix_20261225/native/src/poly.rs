#![forbid(unsafe_code)]

//! Exact multivariate polynomial ring `F_p[x_0, ..., x_{m-1}]` (`m <= 3`), reduced
//! Gröbner basis (Gebauer-Möller Buchberger), exact staircase monomial basis `B_I`,
//! exact `D x D` multiplication matrices `M_{x_i}`, exact `FGLM` (`grevlex -> lex`,
//! `O(m D^3)`), and exact Sparse Wiedemann `RUR` (Rouillier 1999, `O(D^2)` for sparse
//! multiplication operators).

use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet, BinaryHeap, HashMap, VecDeque};

use crate::field::{
    add_mod, berlekamp_massey, inv_mod, mul_mod, neg_mod, sub_mod, OpCounter, SplitMix64, UniPoly,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum MonomialOrder {
    Grevlex,
    /// Lexicographic with `x_0 > x_1 > x_2`.
    Lex,
    /// Lexicographic with `x_1 > x_0 > x_2` (eliminating `x_1` in `m = 2` -> univariate in `x_0`).
    LexX1GtX0,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Mon {
    pub e: [u16; 3],
}

impl Mon {
    pub const ONE: Self = Self { e: [0, 0, 0] };

    #[inline]
    pub fn var(v: usize) -> Self {
        let mut e = [0u16; 3];
        e[v] = 1;
        Self { e }
    }

    #[inline]
    pub fn deg(&self) -> u16 {
        self.e[0] + self.e[1] + self.e[2]
    }

    #[inline]
    pub fn mul(&self, o: &Self) -> Self {
        Self {
            e: [self.e[0] + o.e[0], self.e[1] + o.e[1], self.e[2] + o.e[2]],
        }
    }

    #[inline]
    pub fn divides(&self, o: &Self) -> bool {
        self.e[0] <= o.e[0] && self.e[1] <= o.e[1] && self.e[2] <= o.e[2]
    }

    #[inline]
    pub fn div_exact(&self, o: &Self) -> Self {
        Self {
            e: [self.e[0] - o.e[0], self.e[1] - o.e[1], self.e[2] - o.e[2]],
        }
    }

    #[inline]
    pub fn lcm(&self, o: &Self) -> Self {
        Self {
            e: [
                self.e[0].max(o.e[0]),
                self.e[1].max(o.e[1]),
                self.e[2].max(o.e[2]),
            ],
        }
    }

    #[inline]
    pub fn is_coprime(&self, o: &Self) -> bool {
        self.e[0].min(o.e[0]) == 0 && self.e[1].min(o.e[1]) == 0 && self.e[2].min(o.e[2]) == 0
    }

    #[inline]
    pub fn cmp_order(&self, o: &Self, order: MonomialOrder) -> Ordering {
        match order {
            MonomialOrder::Grevlex => {
                let d1 = self.deg();
                let d2 = o.deg();
                if d1 != d2 {
                    return d1.cmp(&d2);
                }
                for i in (0..3).rev() {
                    if self.e[i] != o.e[i] {
                        return o.e[i].cmp(&self.e[i]);
                    }
                }
                Ordering::Equal
            }
            MonomialOrder::Lex => self.e.cmp(&o.e),
            MonomialOrder::LexX1GtX0 => [self.e[1], self.e[0], self.e[2]]
                .cmp(&[o.e[1], o.e[0], o.e[2]]),
        }
    }

    pub fn eval(&self, pt: &[u64], p: u64) -> u64 {
        let mut acc = 1u64;
        for (v, &exp) in self.e.iter().enumerate() {
            if exp == 0 {
                continue;
            }
            let x = pt[v] % p;
            for _ in 0..exp {
                acc = mul_mod(acc, x, p);
            }
        }
        acc
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Poly {
    /// Sorted in strictly descending `order`, all coefficients in `1..p`.
    pub terms: Vec<(Mon, u64)>,
}

impl Poly {
    pub fn zero() -> Self {
        Self { terms: Vec::new() }
    }

    pub fn is_zero(&self) -> bool {
        self.terms.is_empty()
    }

    pub fn from_terms(mut raw: Vec<(Mon, u64)>, p: u64, order: MonomialOrder) -> Self {
        raw.sort_by(|a, b| b.0.cmp_order(&a.0, order));
        let mut out: Vec<(Mon, u64)> = Vec::with_capacity(raw.len());
        for (m, c) in raw {
            let c = c % p;
            if c == 0 {
                continue;
            }
            if let Some(last) = out.last_mut() {
                if last.0 == m {
                    last.1 = add_mod(last.1, c, p);
                    if last.1 == 0 {
                        out.pop();
                    }
                    continue;
                }
            }
            out.push((m, c));
        }
        Self { terms: out }
    }

    pub fn reorder(&self, p: u64, order: MonomialOrder) -> Self {
        Self::from_terms(self.terms.clone(), p, order)
    }

    #[inline]
    pub fn lm(&self) -> Mon {
        self.terms[0].0
    }

    #[inline]
    pub fn lc(&self) -> u64 {
        self.terms[0].1
    }

    pub fn make_monic(&self, p: u64, ops: &mut OpCounter) -> Self {
        if self.is_zero() || self.lc() == 1 {
            return self.clone();
        }
        let inv = inv_mod(self.lc(), p).expect("nonzero lc");
        ops.add_inv(1);
        let terms = self
            .terms
            .iter()
            .map(|&(m, c)| {
                ops.add_mul(1);
                (m, mul_mod(c, inv, p))
            })
            .collect();
        Self { terms }
    }

    pub fn sub_term_mul(
        &self,
        other: &Self,
        m_fac: Mon,
        c_fac: u64,
        p: u64,
        order: MonomialOrder,
        ops: &mut OpCounter,
    ) -> Self {
        let mut out = Vec::with_capacity(self.terms.len() + other.terms.len());
        let mut i = 0usize;
        let mut j = 0usize;
        while i < self.terms.len() && j < other.terms.len() {
            let (m1, c1) = self.terms[i];
            let (m2_raw, c2_raw) = other.terms[j];
            let m2 = m2_raw.mul(&m_fac);
            match m1.cmp_order(&m2, order) {
                Ordering::Greater => {
                    out.push((m1, c1));
                    i += 1;
                }
                Ordering::Less => {
                    let sub_c = mul_mod(c2_raw, c_fac, p);
                    ops.add_mul(1);
                    if sub_c != 0 {
                        out.push((m2, neg_mod(sub_c, p)));
                    }
                    j += 1;
                }
                Ordering::Equal => {
                    let sub_c = mul_mod(c2_raw, c_fac, p);
                    ops.add_mul(1);
                    let diff = sub_mod(c1, sub_c, p);
                    if diff != 0 {
                        out.push((m1, diff));
                    }
                    i += 1;
                    j += 1;
                }
            }
        }
        while i < self.terms.len() {
            out.push(self.terms[i]);
            i += 1;
        }
        while j < other.terms.len() {
            let (m2_raw, c2_raw) = other.terms[j];
            let sub_c = mul_mod(c2_raw, c_fac, p);
            ops.add_mul(1);
            if sub_c != 0 {
                out.push((m2_raw.mul(&m_fac), neg_mod(sub_c, p)));
            }
            j += 1;
        }
        Self { terms: out }
    }

    pub fn eval(&self, pt: &[u64], p: u64) -> u64 {
        let mut acc = 0u64;
        for &(m, c) in &self.terms {
            acc = add_mod(acc, mul_mod(c, m.eval(pt, p), p), p);
        }
        acc
    }
}

/// Exact full normal form of `f` modulo monic basis `gb` under `order`.
pub fn normal_form(
    f: &Poly,
    gb: &[Poly],
    p: u64,
    order: MonomialOrder,
    ops: &mut OpCounter,
) -> Poly {
    let mut cur = f.clone();
    let mut rem: Vec<(Mon, u64)> = Vec::new();
    while !cur.is_zero() {
        let lm = cur.lm();
        let lc = cur.lc();
        let mut reduced = false;
        for g in gb {
            if !g.is_zero() && g.lm().divides(&lm) {
                let qm = lm.div_exact(&g.lm());
                let qc = if g.lc() == 1 {
                    lc
                } else {
                    ops.add_inv(1);
                    ops.add_mul(1);
                    mul_mod(lc, inv_mod(g.lc(), p).expect("nonzero lc"), p)
                };
                cur = cur.sub_term_mul(g, qm, qc, p, order, ops);
                reduced = true;
                break;
            }
        }
        if !reduced {
            rem.push((lm, lc));
            cur.terms.remove(0);
        }
    }
    Poly { terms: rem }
}

/// Exact reduced Gröbner basis via Buchberger with Gebauer-Möller criteria.
pub fn buchberger_gb(
    gens: &[Poly],
    p: u64,
    order: MonomialOrder,
    ops: &mut OpCounter,
) -> Vec<Poly> {
    let mut basis: Vec<Poly> = Vec::new();
    let mut pairs: Vec<(usize, usize, Mon)> = Vec::new();

    let insert_poly = |g_raw: Poly,
                       basis: &mut Vec<Poly>,
                       pairs: &mut Vec<(usize, usize, Mon)>,
                       ops: &mut OpCounter| {
        if g_raw.is_zero() {
            return;
        }
        let g = g_raw.make_monic(p, ops);
        let new_idx = basis.len();
        let lm_new = g.lm();

        // Gebauer-Möller B_new criterion: discard old pair (i, j) if lm_new | lcm(i, j)
        // and lcm(i, new) != lcm(i, j) and lcm(j, new) != lcm(i, j)
        pairs.retain(|&(i, j, lcm_ij)| {
            if lm_new.divides(&lcm_ij) {
                let l_in = basis[i].lm().lcm(&lm_new);
                let l_jn = basis[j].lm().lcm(&lm_new);
                l_in == lcm_ij || l_jn == lcm_ij
            } else {
                true
            }
        });

        // Build candidate pairs (i, new_idx), apply M and F criteria
        let mut new_pairs: Vec<(usize, Mon)> = (0..new_idx)
            .map(|i| (i, basis[i].lm().lcm(&lm_new)))
            .collect();
        new_pairs.sort_by(|a, b| a.1.cmp_order(&b.1, order));

        let mut kept: Vec<(usize, Mon)> = Vec::new();
        for (i, l_in) in new_pairs {
            if kept.iter().any(|&(_, l_kn)| l_kn.divides(&l_in)) {
                continue;
            }
            kept.push((i, l_in));
        }

        // Apply coprime criterion
        for (i, l_in) in kept {
            if !basis[i].lm().is_coprime(&lm_new) {
                pairs.push((i, new_idx, l_in));
            }
        }
        basis.push(g);
    };

    for f in gens {
        let fr = f.reorder(p, order);
        let nf = normal_form(&fr, &basis, p, order, ops);
        if !nf.is_zero() {
            insert_poly(nf, &mut basis, &mut pairs, ops);
        }
    }

    while !pairs.is_empty() {
        // Sugar/degree selection: pick smallest lcm under `order`
        let mut best_pos = 0usize;
        for idx in 1..pairs.len() {
            let cmp = match order {
                MonomialOrder::Grevlex => pairs[idx].2.cmp_order(&pairs[best_pos].2, order),
                MonomialOrder::Lex | MonomialOrder::LexX1GtX0 => {
                    let d1 = pairs[idx].2.deg();
                    let d2 = pairs[best_pos].2.deg();
                    if d1 != d2 {
                        d1.cmp(&d2)
                    } else {
                        pairs[idx].2.cmp_order(&pairs[best_pos].2, order)
                    }
                }
            };
            if cmp == Ordering::Less {
                best_pos = idx;
            }
        }
        let (i, j, lcm) = pairs.swap_remove(best_pos);
        let fi = &basis[i];
        let fj = &basis[j];
        let qi = lcm.div_exact(&fi.lm());
        let qj = lcm.div_exact(&fj.lm());
        // S-poly = qi * fi - qj * fj (both monic)
        let fi_shifted = Poly {
            terms: fi.terms.iter().map(|&(m, c)| (m.mul(&qi), c)).collect(),
        };
        let spoly = fi_shifted.sub_term_mul(fj, qj, 1, p, order, ops);
        let nf = normal_form(&spoly, &basis, p, order, ops);
        if !nf.is_zero() {
            if nf.lm() == Mon::ONE {
                return vec![Poly {
                    terms: vec![(Mon::ONE, 1)],
                }];
            }
            insert_poly(nf, &mut basis, &mut pairs, ops);
        }
    }

    reduce_gb(basis, p, order, ops)
}

/// Canonicalize a Gröbner basis into its unique reduced monic form.
pub fn reduce_gb(
    basis: Vec<Poly>,
    p: u64,
    order: MonomialOrder,
    ops: &mut OpCounter,
) -> Vec<Poly> {
    // 1. Minimal basis: remove any g whose LM is divisible by another g'
    let mut minimal: Vec<Poly> = Vec::new();
    for (i, g) in basis.iter().enumerate() {
        if g.is_zero() {
            continue;
        }
        let dominated = basis.iter().enumerate().any(|(j, h)| {
            if i == j || h.is_zero() {
                return false;
            }
            if h.lm() == g.lm() {
                j < i
            } else {
                h.lm().divides(&g.lm())
            }
        });
        if !dominated {
            minimal.push(g.make_monic(p, ops));
        }
    }
    // 2. Tail-reduce each element against all others
    let mut reduced = minimal.clone();
    for i in 0..reduced.len() {
        let others: Vec<Poly> = reduced
            .iter()
            .enumerate()
            .filter(|&(j, _)| j != i)
            .map(|(_, h)| h.clone())
            .collect();
        let nf = normal_form(&reduced[i], &others, p, order, ops);
        reduced[i] = nf.make_monic(p, ops);
    }
    reduced.sort_by(|a, b| a.lm().cmp_order(&b.lm(), order));
    reduced
}

// ============================================================================
// Quotient Algebra A = F_p[x_0..x_{m-1}] / I, Staircase Basis & M_{x_i}
// ============================================================================

/// Extract the exact staircase monomial basis `B_I` of a zero-dimensional reduced GB.
/// Returns `None` if the ideal is positive-dimensional (or exceeds `max_dim`).
pub fn staircase_basis(gb: &[Poly], nvars: usize, max_dim: usize) -> Option<Vec<Mon>> {
    if gb.iter().any(|g| !g.is_zero() && g.lm() == Mon::ONE) {
        return Some(Vec::new());
    }
    // Verify zero-dimensionality: every variable has a pure power in LM(gb)
    for v in 0..nvars {
        let has_pure = gb.iter().any(|g| {
            !g.is_zero() && {
                let lm = g.lm();
                lm.e[v] > 0 && (0..3).all(|k| k == v || lm.e[k] == 0)
            }
        });
        if !has_pure {
            return None;
        }
    }
    let lms: Vec<Mon> = gb.iter().filter(|g| !g.is_zero()).map(|g| g.lm()).collect();
    let mut seen: BTreeSet<[u16; 3]> = BTreeSet::new();
    let mut queue: VecDeque<Mon> = VecDeque::new();
    let mut basis: Vec<Mon> = Vec::new();
    seen.insert(Mon::ONE.e);
    queue.push_back(Mon::ONE);

    while let Some(m) = queue.pop_front() {
        basis.push(m);
        if basis.len() > max_dim {
            return None;
        }
        for v in 0..nvars {
            let next = m.mul(&Mon::var(v));
            if seen.contains(&next.e) {
                continue;
            }
            if !lms.iter().any(|lm| lm.divides(&next)) {
                seen.insert(next.e);
                queue.push_back(next);
            }
        }
    }
    basis.sort_by(|a, b| a.cmp_order(b, MonomialOrder::Grevlex));
    Some(basis)
}

/// Exact `D x D` multiplication matrix `M_{x_i}` stored both in dense column-major layout
/// (`cols[j][row]` = coeff of `b_{row}` in `NF(x_i * b_j)`) and sparse CSC layout.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct MulMatrix {
    pub dim: usize,
    pub cols: Vec<Vec<u64>>,
    pub sparse_cols: Vec<Vec<(usize, u64)>>,
}

impl MulMatrix {
    pub fn from_dense_cols(cols: Vec<Vec<u64>>) -> Self {
        let dim = cols.len();
        let mut sparse_cols = Vec::with_capacity(dim);
        for col in &cols {
            let mut sp = Vec::new();
            for (r, &v) in col.iter().enumerate() {
                if v != 0 {
                    sp.push((r, v));
                }
            }
            sparse_cols.push(sp);
        }
        Self {
            dim,
            cols,
            sparse_cols,
        }
    }

    pub fn nnz(&self) -> usize {
        self.sparse_cols.iter().map(|c| c.len()).sum()
    }

    /// Dense matrix-vector product `M * v` (used for standard dense `O(D^2)` FGLM step).
    pub fn matvec_dense(&self, v: &[u64], p: u64, ops: &mut OpCounter) -> Vec<u64> {
        let mut out = vec![0u64; self.dim];
        for (j, &vj) in v.iter().enumerate() {
            if vj == 0 {
                continue;
            }
            let col = &self.cols[j];
            for r in 0..self.dim {
                let a = col[r];
                if a != 0 {
                    out[r] = add_mod(out[r], mul_mod(a, vj, p), p);
                    ops.add_mul(1);
                }
            }
        }
        out
    }

    /// Sparse matrix-vector product `M * v` (`O(nnz)`).
    pub fn matvec_sparse(&self, v: &[u64], p: u64, ops: &mut OpCounter) -> Vec<u64> {
        let mut out = vec![0u64; self.dim];
        for (j, &vj) in v.iter().enumerate() {
            if vj == 0 {
                continue;
            }
            for &(r, a) in &self.sparse_cols[j] {
                if a == 1 {
                    out[r] = add_mod(out[r], vj, p);
                } else {
                    out[r] = add_mod(out[r], mul_mod(a, vj, p), p);
                    ops.add_mul(1);
                }
            }
        }
        out
    }

    /// Sparse transpose matrix-vector product `M^T * u` (`O(nnz)`).
    pub fn matvec_transpose_sparse(&self, u: &[u64], p: u64, ops: &mut OpCounter) -> Vec<u64> {
        let mut out = vec![0u64; self.dim];
        for (j, col) in self.sparse_cols.iter().enumerate() {
            let mut acc = 0u64;
            for &(r, a) in col {
                let ur = u[r];
                if ur != 0 {
                    if a == 1 {
                        acc = add_mod(acc, ur, p);
                    } else {
                        acc = add_mod(acc, mul_mod(a, ur, p), p);
                        ops.add_mul(1);
                    }
                }
            }
            out[j] = acc;
        }
        out
    }

    /// Dense matrix-matrix product `self * other` (exact, accumulating in `u128`).
    pub fn matmul(&self, other: &Self, p: u64) -> Self {
        let d = self.dim;
        let p128 = p as u128;
        let mut cols = vec![vec![0u64; d]; d];
        for (k, col_k) in cols.iter_mut().enumerate().take(d) {
            let mut acc = vec![0u128; d];
            for &(j, bjk) in &other.sparse_cols[k] {
                let b128 = bjk as u128;
                for &(r, arj) in &self.sparse_cols[j] {
                    acc[r] += (arj as u128) * b128;
                }
            }
            for (r, &v) in acc.iter().enumerate() {
                col_k[r] = (v % p128) as u64;
            }
        }
        Self::from_dense_cols(cols)
    }
}

/// Build exact `D x D` multiplication matrices `M_{x_0}, ..., M_{x_{nvars-1}}` from reduced GB.
pub fn build_mul_matrices(
    gb: &[Poly],
    basis: &[Mon],
    nvars: usize,
    p: u64,
    order: MonomialOrder,
    ops: &mut OpCounter,
) -> Vec<MulMatrix> {
    let d = basis.len();
    let idx_map: HashMap<[u16; 3], usize> = basis
        .iter()
        .enumerate()
        .map(|(i, m)| (m.e, i))
        .collect();
    let mut mats = Vec::with_capacity(nvars);
    for v in 0..nvars {
        let xv = Mon::var(v);
        let mut cols = vec![vec![0u64; d]; d];
        for (j, bm) in basis.iter().enumerate() {
            let prod = bm.mul(&xv);
            if let Some(&idx) = idx_map.get(&prod.e) {
                cols[j][idx] = 1;
            } else {
                let f = Poly {
                    terms: vec![(prod, 1)],
                };
                let nf = normal_form(&f, gb, p, order, ops);
                for (m, c) in nf.terms {
                    let row = *idx_map
                        .get(&m.e)
                        .expect("normal form term must lie in staircase basis");
                    cols[j][row] = c;
                }
            }
        }
        mats.push(MulMatrix::from_dense_cols(cols));
    }
    mats
}

/// Verify `100.0%` pairwise exact commutativity `M_{x_i} * M_{x_j} == M_{x_j} * M_{x_i}`.
pub fn verify_commutativity(mats: &[MulMatrix], p: u64) -> bool {
    for i in 0..mats.len() {
        for j in (i + 1)..mats.len() {
            let ab = mats[i].matmul(&mats[j], p);
            let ba = mats[j].matmul(&mats[i], p);
            if ab.cols != ba.cols {
                return false;
            }
        }
    }
    true
}

/// Verify Stickelberger's left-eigenvector theorem `v_r^T * M_{x_i} == r_i * v_r^T`
/// for `v_r = (b_0(r), ..., b_{D-1}(r))`.
pub fn verify_stickelberger_root(
    mats: &[MulMatrix],
    basis: &[Mon],
    root: &[u64],
    p: u64,
) -> bool {
    let d = basis.len();
    let vr: Vec<u64> = basis.iter().map(|m| m.eval(root, p)).collect();
    let mut dummy = OpCounter::default();
    for (v, mat) in mats.iter().enumerate() {
        let lhs = mat.matvec_transpose_sparse(&vr, p, &mut dummy);
        let rv = root[v] % p;
        for j in 0..d {
            let rhs = mul_mod(rv, vr[j], p);
            if lhs[j] != rhs {
                return false;
            }
        }
    }
    true
}

// ============================================================================
// Exact FGLM (1993, grevlex -> lex, O(m D^3))
// ============================================================================

#[derive(Clone, Debug)]
struct LexHeapItem {
    mon: Mon,
    order: MonomialOrder,
}

impl PartialEq for LexHeapItem {
    fn eq(&self, other: &Self) -> bool {
        self.mon == other.mon
    }
}
impl Eq for LexHeapItem {}

impl PartialOrd for LexHeapItem {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for LexHeapItem {
    fn cmp(&self, other: &Self) -> Ordering {
        // Reverse order for min-heap
        other.mon.cmp_order(&self.mon, self.order)
    }
}

#[derive(Clone, Debug)]
pub struct FglmResult {
    pub g_lex: Vec<Poly>,
    pub lex_staircase: Vec<Mon>,
    pub candidates_tested: usize,
    pub core_ops: OpCounter,
    pub roots: Vec<Vec<u64>>,
    pub total_ops: OpCounter,
}

/// Exact Faugère-Gianni-Lazard-Mora (1993) basis conversion from multiplication matrices `M_{x_i}`
/// to target lexicographic order `target_order` (`Lex` or `LexX1GtX0`), plus exact `F_p`-root extraction.
pub fn fglm_convert_and_solve(
    mats: &[MulMatrix],
    nvars: usize,
    p: u64,
    target_order: MonomialOrder,
    use_dense_matvec: bool,
) -> FglmResult {
    let d = mats[0].dim;
    let mut core_ops = OpCounter::default();

    // Staircase basis vectors stored by monomial for fast incremental M_{x_i} * v(mu / x_i)
    let mut vec_by_mon: HashMap<[u16; 3], Vec<u64>> = HashMap::with_capacity(d * 2);
    let mut lex_staircase: Vec<Mon> = Vec::with_capacity(d);
    let mut g_lex: Vec<Poly> = Vec::new();
    let mut g_lex_lms: Vec<Mon> = Vec::new();

    type PivotEntry = (Vec<u64>, Vec<(usize, u64)>);
    // Incremental row-echelon table:
    // For each pivot column `piv_col`, stores `(reduced_vec, combo_in_lex_staircase)`.
    let mut piv_table: Vec<Option<PivotEntry>> = vec![None; d];

    let mut heap: BinaryHeap<LexHeapItem> = BinaryHeap::new();
    let mut queued: BTreeSet<[u16; 3]> = BTreeSet::new();
    heap.push(LexHeapItem {
        mon: Mon::ONE,
        order: target_order,
    });
    queued.insert(Mon::ONE.e);

    let mut candidates_tested = 0usize;

    while let Some(item) = heap.pop() {
        let mu = item.mon;
        if g_lex_lms.iter().any(|lm| lm.divides(&mu)) {
            continue;
        }
        candidates_tested += 1;

        // Compute normal-form vector v(mu) in A = F_p^D
        let v_mu = if mu == Mon::ONE {
            let mut e0 = vec![0u64; d];
            e0[0] = 1;
            e0
        } else {
            let mut prod_vec = None;
            for (v, mat_v) in mats.iter().enumerate().take(nvars) {
                if mu.e[v] > 0 {
                    let mut prev = mu;
                    prev.e[v] -= 1;
                    if let Some(prev_vec) = vec_by_mon.get(&prev.e) {
                        prod_vec = Some(if use_dense_matvec {
                            mat_v.matvec_dense(prev_vec, p, &mut core_ops)
                        } else {
                            mat_v.matvec_sparse(prev_vec, p, &mut core_ops)
                        });
                        break;
                    }
                }
            }
            prod_vec.expect("FGLM predecessor must already be in staircase")
        };

        // Reduce v_mu against current pivot table, tracking linear combination of `lex_staircase`
        let mut work = v_mu.clone();
        let mut combo: Vec<u64> = vec![0u64; lex_staircase.len()];
        let mut first_nz = None;
        for (col, piv_slot) in piv_table.iter().enumerate() {
            let val = work[col];
            if val == 0 {
                continue;
            }
            if let Some((piv_vec, piv_combo)) = piv_slot {
                for r in col..d {
                    let pv = piv_vec[r];
                    if pv != 0 {
                        work[r] = sub_mod(work[r], mul_mod(val, pv, p), p);
                        core_ops.add_mul(1);
                    }
                }
                for &(b_idx, bc) in piv_combo {
                    combo[b_idx] = add_mod(combo[b_idx], mul_mod(val, bc, p), p);
                    core_ops.add_mul(1);
                }
            } else if first_nz.is_none() {
                first_nz = Some(col);
            }
        }

        if let Some(piv_col) = first_nz {
            // Linearly independent -> insert into lex staircase and normalize pivot
            let pv = work[piv_col];
            let inv_pv = inv_mod(pv, p).expect("nonzero pivot");
            core_ops.add_inv(1);
            for item_w in work.iter_mut().skip(piv_col) {
                if *item_w != 0 {
                    *item_w = mul_mod(*item_w, inv_pv, p);
                    core_ops.add_mul(1);
                }
            }
            let b_new = lex_staircase.len();
            let mut piv_combo: Vec<(usize, u64)> = Vec::new();
            for (idx, &cc) in combo.iter().enumerate() {
                if cc != 0 {
                    // Since v_mu - sum combo[idx] * b_idx = work, we have
                    // work_norm = inv_pv * b_new - sum (inv_pv * combo[idx]) * b_idx
                    piv_combo.push((idx, neg_mod(mul_mod(cc, inv_pv, p), p)));
                    core_ops.add_mul(1);
                }
            }
            piv_combo.push((b_new, inv_pv));
            piv_table[piv_col] = Some((work, piv_combo));
            vec_by_mon.insert(mu.e, v_mu);
            lex_staircase.push(mu);

            for v in 0..nvars {
                let nxt = mu.mul(&Mon::var(v));
                if !queued.contains(&nxt.e) && !g_lex_lms.iter().any(|lm| lm.divides(&nxt)) {
                    queued.insert(nxt.e);
                    heap.push(LexHeapItem {
                        mon: nxt,
                        order: target_order,
                    });
                }
            }
        } else {
            // Linearly dependent: v(mu) = sum combo[idx] * v(b_idx) => mu - sum combo[idx] b_idx in I
            let mut terms = Vec::with_capacity(lex_staircase.len() + 1);
            terms.push((mu, 1));
            for (idx, &cc) in combo.iter().enumerate() {
                if cc != 0 {
                    terms.push((lex_staircase[idx], neg_mod(cc, p)));
                }
            }
            let g = Poly::from_terms(terms, p, target_order);
            g_lex_lms.push(mu);
            g_lex.push(g);
        }
    }

    let mut total_ops = core_ops;
    let roots = extract_roots_from_lex_gb(&g_lex, nvars, p, target_order, &mut total_ops);
    FglmResult {
        g_lex,
        lex_staircase,
        candidates_tested,
        core_ops,
        roots,
        total_ops,
    }
}

/// Extract all `F_p`-rational roots from a triangular zero-dimensional `lex` Gröbner basis
/// using Cantor-Zassenhaus univariate root-finding and exact back-substitution.
pub fn extract_roots_from_lex_gb(
    g_lex: &[Poly],
    nvars: usize,
    p: u64,
    order: MonomialOrder,
    ops: &mut OpCounter,
) -> Vec<Vec<u64>> {
    if g_lex.is_empty() || g_lex.iter().any(|g| !g.is_zero() && g.lm() == Mon::ONE) {
        return Vec::new();
    }
    // Variable elimination order from lowest variable to highest variable
    let var_seq: Vec<usize> = match (nvars, order) {
        (2, MonomialOrder::Lex) => vec![1, 0],
        (2, MonomialOrder::LexX1GtX0) => vec![0, 1],
        (3, MonomialOrder::Lex) => vec![2, 1, 0],
        _ => (0..nvars).rev().collect(),
    };

    let mut partials: Vec<Vec<u64>> = vec![vec![0u64; nvars]];
    let mut assigned = [false; 3];

    for &cur_var in &var_seq {
        let mut next_partials = Vec::new();
        for pt in &partials {
            // Find the lowest-degree nonzero univariate polynomial in `cur_var` after substituting
            // already-assigned variables into each g in g_lex whose unassigned variables are subset of {cur_var}.
            let mut best_uni: Option<UniPoly> = None;
            for g in g_lex {
                let uses_unassigned_other = g.terms.iter().any(|(m, _)| {
                    (0..nvars).any(|v| v != cur_var && !assigned[v] && m.e[v] > 0)
                });
                if uses_unassigned_other {
                    continue;
                }
                let max_deg = g.terms.iter().map(|(m, _)| m.e[cur_var] as usize).max().unwrap_or(0);
                let mut coeffs = vec![0u64; max_deg + 1];
                for &(m, c) in &g.terms {
                    let mut val = c;
                    for (v, &exp) in m.e.iter().enumerate().take(nvars) {
                        if v == cur_var || exp == 0 {
                            continue;
                        }
                        for _ in 0..exp {
                            val = mul_mod(val, pt[v], p);
                            ops.add_mul(1);
                        }
                    }
                    let d_idx = m.e[cur_var] as usize;
                    coeffs[d_idx] = add_mod(coeffs[d_idx], val, p);
                }
                let uni = UniPoly::from_coeffs(coeffs, p);
                if uni.is_zero() {
                    continue;
                }
                if uni.deg() == Some(0) {
                    best_uni = Some(uni);
                    break;
                }
                best_uni = match best_uni {
                    None => Some(uni),
                    Some(prev) => Some(UniPoly::gcd(&prev, &uni, p, ops)),
                };
            }
            if let Some(uni) = best_uni {
                let rs = uni.distinct_fp_roots(p, ops);
                for r in rs {
                    let mut npt = pt.clone();
                    npt[cur_var] = r;
                    next_partials.push(npt);
                }
            }
        }
        assigned[cur_var] = true;
        partials = next_partials;
        if partials.is_empty() {
            break;
        }
    }

    partials.retain(|pt| g_lex.iter().all(|g| g.eval(pt, p) == 0));
    partials.sort();
    partials.dedup();
    partials
}

// ============================================================================
// Exact Sparse Wiedemann RUR (Rouillier 1999 / Bostan-Salvy-Schost 2003)
// ============================================================================

/// Abstract sparse multiplication-operator interface for Sparse Wiedemann RUR.
pub trait SparseMulOps {
    fn dim(&self) -> usize;
    fn nvars(&self) -> usize;
    fn apply_var(&self, var: usize, v: &[u64], ops: &mut OpCounter) -> Vec<u64>;
    fn apply_var_transpose(&self, var: usize, u: &[u64], ops: &mut OpCounter) -> Vec<u64>;
    /// Apply linear form `t = sum_i weights[i] * x_i` to vector `v`.
    fn apply_linear_form(&self, weights: &[u64], v: &[u64], p: u64, ops: &mut OpCounter) -> Vec<u64> {
        let d = self.dim();
        let mut out = vec![0u64; d];
        for (var, &w) in weights.iter().enumerate() {
            if w == 0 {
                continue;
            }
            let mv = self.apply_var(var, v, ops);
            if w == 1 {
                for r in 0..d {
                    out[r] = add_mod(out[r], mv[r], p);
                }
            } else {
                for r in 0..d {
                    if mv[r] != 0 {
                        out[r] = add_mod(out[r], mul_mod(w, mv[r], p), p);
                        ops.add_mul(1);
                    }
                }
            }
        }
        out
    }
}

pub struct DenseSliceMulOps<'a> {
    pub mats: &'a [MulMatrix],
    pub p: u64,
}

impl<'a> SparseMulOps for DenseSliceMulOps<'a> {
    fn dim(&self) -> usize {
        self.mats[0].dim
    }
    fn nvars(&self) -> usize {
        self.mats.len()
    }
    fn apply_var(&self, var: usize, v: &[u64], ops: &mut OpCounter) -> Vec<u64> {
        self.mats[var].matvec_sparse(v, self.p, ops)
    }
    fn apply_var_transpose(&self, var: usize, u: &[u64], ops: &mut OpCounter) -> Vec<u64> {
        self.mats[var].matvec_transpose_sparse(u, self.p, ops)
    }
}

#[derive(Clone, Debug)]
pub struct RurResult {
    pub weights: Vec<u64>,
    pub chi: UniPoly,
    pub denom_poly: UniPoly,
    pub g_polys: Vec<UniPoly>,
    pub core_ops: OpCounter,
    pub roots: Vec<Vec<u64>>,
    pub total_ops: OpCounter,
    pub separating_found: bool,
}

/// Exact Sparse Wiedemann RUR (Rouillier 1999 / Bostan-Salvy-Schost 2003, `O(D^2)` for sparse `M_t`):
/// 1. Computes Krylov basis `w_k = M_t^k e_0` (`k = 0..2D-1`) ONCE per candidate linear form `t`,
///    projecting with `u` (and multi-projection `lcm` when `p` is small) + Berlekamp-Massey to obtain
///    square-free `chi(T)` of degree `D`.
/// 2. Computes exact Rouillier/BSS rational parameterization `x_i(alpha_j) = h_{u, x_i}(t_j) / h_u(t_j)`
///    in `O(D^2)` field multiplications (where `h_u(t_j) = w_j * chi'(t_j) != 0`).
/// 3. Extracts all `F_p`-rational roots via Cantor-Zassenhaus on `chi(T)` and evaluates `h_{u, x_i}(t_j) / h_u(t_j)`.
pub fn sparse_wiedemann_rur<O: SparseMulOps>(
    mul_ops: &O,
    p: u64,
    seed: u64,
) -> RurResult {
    let d = mul_ops.dim();
    let nvars = mul_ops.nvars();
    let mut core_ops = OpCounter::default();
    let mut rng = SplitMix64::new(seed);

    if d == 0 {
        return RurResult {
            weights: vec![0; nvars],
            chi: UniPoly::constant(1, p),
            denom_poly: UniPoly::zero(),
            g_polys: vec![UniPoly::zero(); nvars],
            core_ops,
            roots: Vec::new(),
            total_ops: core_ops,
            separating_found: true,
        };
    }

    // Helper: compute numerator h(T) of chi(T) * sum_{k=0}^{D-1} r_k T^{-k-1} in O(D^2)
    let build_numer = |r_seq: &[u64], chi: &UniPoly, ops: &mut OpCounter| -> UniPoly {
        let mut coeffs = vec![0u64; d];
        for (r, slot) in coeffs.iter_mut().enumerate() {
            let mut acc = 0u64;
            for j in (r + 1)..=d {
                let cj = chi.coeff(j);
                let sk = r_seq[j - 1 - r];
                if cj != 0 && sk != 0 {
                    acc = add_mod(acc, mul_mod(cj, sk, p), p);
                    ops.add_mul(1);
                }
            }
            *slot = acc;
        }
        UniPoly::from_coeffs(coeffs, p)
    };

    // Candidate separating linear forms: start with single coordinate x_{nvars-1}, then linear combos
    let mut candidate_weights: Vec<Vec<u64>> = Vec::new();
    for c in 0u64..8 {
        let mut w = vec![0u64; nvars];
        if nvars == 2 {
            w[1] = 1;
            w[0] = c % p;
        } else if nvars == 3 {
            w[2] = 1;
            w[1] = c % p;
            w[0] = mul_mod(c % p, c % p, p);
        } else {
            w[0] = 1;
        }
        candidate_weights.push(w);
    }
    for _ in 0..8 {
        let mut w = vec![0u64; nvars];
        for slot in &mut w {
            *slot = 1 + rng.gen_range(p - 1);
        }
        candidate_weights.push(w);
    }

    struct ChosenKrylov {
        weights: Vec<u64>,
        u: Vec<u64>,
        w_vecs: Vec<Vec<u64>>,
        seq: Vec<u64>,
        chi: UniPoly,
        h_u: UniPoly,
    }
    let mut chosen: Option<ChosenKrylov> = None;

    for weights in candidate_weights {
        // Compute Krylov sequence w_k = M_t^k e_0 ONCE for this linear form `weights`!
        let mut all_w: Vec<Vec<u64>> = Vec::with_capacity(2 * d);
        let mut cur = vec![0u64; d];
        cur[0] = 1;
        for k in 0..(2 * d) {
            all_w.push(cur.clone());
            if k + 1 < 2 * d {
                cur = mul_ops.apply_linear_form(&weights, &cur, p, &mut core_ops);
            }
        }

        // Try up to 4 random projections u on the SAME Krylov vectors (ZERO extra matvecs!)
        let mut lcm_chi = UniPoly::constant(1, p);
        let mut found_for_t = false;
        for _proj in 0..4 {
            let u: Vec<u64> = (0..d).map(|_| 1 + rng.gen_range(p - 1)).collect();
            let mut seq = Vec::with_capacity(2 * d);
            for wk in &all_w {
                let mut dot = 0u64;
                for r in 0..d {
                    if wk[r] != 0 {
                        dot = add_mod(dot, mul_mod(u[r], wk[r], p), p);
                        core_ops.add_mul(1);
                    }
                }
                seq.push(dot);
            }
            let chi_u = berlekamp_massey(&seq, p, &mut core_ops);
            if chi_u.deg() == Some(d) {
                let chi_p = chi_u.deriv(p);
                let g = UniPoly::gcd(&chi_u, &chi_p, p, &mut core_ops);
                if g.deg() == Some(0) {
                    let h_u = build_numer(&seq[..d], &chi_u, &mut core_ops);
                    chosen = Some(ChosenKrylov {
                        weights: weights.clone(),
                        u,
                        w_vecs: all_w[..d].to_vec(),
                        seq,
                        chi: chi_u,
                        h_u,
                    });
                    found_for_t = true;
                    break;
                }
            } else {
                // Accumulate lcm of partial minimal polynomials (handles small-p projection drops)
                let g = UniPoly::gcd(&lcm_chi, &chi_u, p, &mut core_ops);
                let (q, _) = chi_u.div_rem(&g, p, &mut core_ops);
                lcm_chi = lcm_chi.mul(&q, p, &mut core_ops);
                if lcm_chi.deg() == Some(d) {
                    let chi_p = lcm_chi.deriv(p);
                    if UniPoly::gcd(&lcm_chi, &chi_p, p, &mut core_ops).deg() == Some(0) {
                        // Find a projection u whose h_u is coprime to lcm_chi (or nonzero at all F_p-roots)
                        let h_u = build_numer(&seq[..d], &lcm_chi, &mut core_ops);
                        // Check if h_u vanishes at any F_p-root of lcm_chi; if not, exact!
                        let g_hu = UniPoly::gcd(&h_u, &lcm_chi, p, &mut core_ops);
                        if g_hu.deg() == Some(0) {
                            chosen = Some(ChosenKrylov {
                                weights: weights.clone(),
                                u,
                                w_vecs: all_w[..d].to_vec(),
                                seq,
                                chi: lcm_chi.clone(),
                                h_u,
                            });
                            found_for_t = true;
                            break;
                        }
                    }
                }
            }
        }
        if found_for_t {
            break;
        }
        // If lcm_chi reached degree D and is square-free (small p), keep trying fresh u without recomputing Krylov!
        if lcm_chi.deg() == Some(d)
            && UniPoly::gcd(&lcm_chi, &lcm_chi.deriv(p), p, &mut core_ops).deg() == Some(0)
        {
            // Notice: for extracting F_p-rational roots, we only need h_u(t_j) != 0 at F_p-roots t_j of lcm_chi!
            // Build `u` as a fresh random vector; check gcd(h_u, gcd(lcm_chi, T^p - T)) == 1!
            let x_poly = UniPoly::from_coeffs(vec![0, 1], p);
            let xp_m_x = x_poly
                .pow_mod_poly(p, &lcm_chi, p, &mut core_ops)
                .sub(&x_poly, p);
            let fp_part = UniPoly::gcd(&lcm_chi, &xp_m_x, p, &mut core_ops);
            for _ in 0..8 {
                let u: Vec<u64> = (0..d).map(|_| 1 + rng.gen_range(p - 1)).collect();
                let mut seq = Vec::with_capacity(d + 1);
                for wk in all_w.iter().take(d + 1) {
                    let mut dot = 0u64;
                    for r in 0..d {
                        if wk[r] != 0 {
                            dot = add_mod(dot, mul_mod(u[r], wk[r], p), p);
                            core_ops.add_mul(1);
                        }
                    }
                    seq.push(dot);
                }
                let h_u = build_numer(&seq[..d], &lcm_chi, &mut core_ops);
                if fp_part.deg().unwrap_or(0) == 0
                    || UniPoly::gcd(&h_u, &fp_part, p, &mut core_ops).deg() == Some(0)
                {
                    chosen = Some(ChosenKrylov {
                        weights: weights.clone(),
                        u,
                        w_vecs: all_w[..d].to_vec(),
                        seq,
                        chi: lcm_chi,
                        h_u,
                    });
                    found_for_t = true;
                    break;
                }
            }
            if found_for_t {
                break;
            }
        }
    }

    let Some(ChosenKrylov {
        weights,
        u,
        w_vecs,
        seq,
        chi,
        h_u,
    }) = chosen
    else {
        return RurResult {
            weights: vec![0; nvars],
            chi: UniPoly::zero(),
            denom_poly: UniPoly::zero(),
            g_polys: vec![UniPoly::zero(); nvars],
            core_ops,
            roots: Vec::new(),
            total_ops: core_ops,
            separating_found: false,
        };
    };

    let mut g_polys = Vec::with_capacity(nvars);
    // Optimization when nvars == 2 and weights[1] == 1: x_1 = t - weights[0] * x_0
    if nvars == 2 && weights[1] == 1 {
        let u0 = mul_ops.apply_var_transpose(0, &u, &mut core_ops);
        let mut r0_seq = Vec::with_capacity(d);
        let mut r1_seq = Vec::with_capacity(d);
        let w0 = weights[0];
        for (k, wk) in w_vecs.iter().enumerate() {
            let mut dot0 = 0u64;
            for r in 0..d {
                if wk[r] != 0 && u0[r] != 0 {
                    dot0 = add_mod(dot0, mul_mod(u0[r], wk[r], p), p);
                    core_ops.add_mul(1);
                }
            }
            r0_seq.push(dot0);
            let r1_val = if w0 == 0 {
                seq[k + 1]
            } else {
                core_ops.add_mul(1);
                sub_mod(seq[k + 1], mul_mod(w0, dot0, p), p)
            };
            r1_seq.push(r1_val);
        }
        g_polys.push(build_numer(&r0_seq, &chi, &mut core_ops));
        g_polys.push(build_numer(&r1_seq, &chi, &mut core_ops));
    } else {
        for var in 0..nvars {
            let uv = mul_ops.apply_var_transpose(var, &u, &mut core_ops);
            let mut rv_seq = Vec::with_capacity(d);
            for wk in &w_vecs {
                let mut dot = 0u64;
                for r in 0..d {
                    if wk[r] != 0 && uv[r] != 0 {
                        dot = add_mod(dot, mul_mod(uv[r], wk[r], p), p);
                        core_ops.add_mul(1);
                    }
                }
                rv_seq.push(dot);
            }
            g_polys.push(build_numer(&rv_seq, &chi, &mut core_ops));
        }
    }

    let mut total_ops = core_ops;
    let t_roots = chi.distinct_fp_roots(p, &mut total_ops);
    let mut roots = Vec::with_capacity(t_roots.len());
    for tr in t_roots {
        let denom = h_u.eval(tr, p, &mut total_ops);
        let inv_denom = inv_mod(denom, p).expect("h_u(t_j) nonzero at F_p-root");
        total_ops.add_inv(1);
        let mut pt = Vec::with_capacity(nvars);
        for gp in &g_polys {
            let num = gp.eval(tr, p, &mut total_ops);
            pt.push(mul_mod(num, inv_denom, p));
            total_ops.add_mul(1);
        }
        roots.push(pt);
    }
    roots.sort();
    roots.dedup();

    RurResult {
        weights,
        chi,
        denom_poly: h_u,
        g_polys,
        core_ops,
        roots,
        total_ops,
        separating_found: true,
    }
}

/// Generate a random generic dense polynomial of exact total degree `deg` in `nvars` variables,
/// shifted by a constant so `f(planted_root) == 0`.
pub fn gen_regular_poly_with_root(
    nvars: usize,
    lead_var: usize,
    deg: u16,
    planted_root: &[u64],
    p: u64,
    order: MonomialOrder,
    rng: &mut SplitMix64,
) -> Poly {
    let mut terms: BTreeMap<[u16; 3], u64> = BTreeMap::new();
    for d in 1..=deg {
        match nvars {
            2 => {
                for a in 0..=d {
                    let b = d - a;
                    let c = 1 + rng.gen_range(p - 1);
                    terms.insert([a, b, 0], c);
                }
            }
            3 => {
                for a in 0..=d {
                    for b in 0..=(d - a) {
                        let c_exp = d - a - b;
                        let c = 1 + rng.gen_range(p - 1);
                        terms.insert([a, b, c_exp], c);
                    }
                }
            }
            _ => unreachable!(),
        }
    }
    // Ensure nonzero pure power x_{lead_var}^{deg}
    let mut lead = [0u16; 3];
    lead[lead_var] = deg;
    terms.entry(lead).or_insert(1);

    let raw_terms: Vec<(Mon, u64)> = terms.into_iter().map(|(e, c)| (Mon { e }, c)).collect();
    let poly_no_const = Poly::from_terms(raw_terms, p, order);
    let val = poly_no_const.eval(planted_root, p);
    let mut all_terms = poly_no_const.terms;
    if val != 0 {
        all_terms.push((Mon::ONE, neg_mod(val, p)));
    }
    Poly::from_terms(all_terms, p, order)
}
