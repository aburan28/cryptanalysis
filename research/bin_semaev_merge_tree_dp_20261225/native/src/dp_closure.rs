//! Panel 1B + Panel 2:
//! (2a) Exact Symbolic Algebraic Elimination DP (Sylvester resultant bottom-up along any MergeTree),
//! (2b) Finite-State Value-Table Transfer-Matrix DP with exact backtracking, and
//! (1B) IDEA-20261016-7a138a GF(2) Cut-Describability Gate (phi_D, d_zero, null bands).

use crate::gf2n::{BinaryCurve, Gf2n, Point};
use crate::trees::{ChainInstance, MergeTree};
use crate::SplitMix64;
use std::collections::BTreeMap;

// =============================================================================
// Univariate polynomial arithmetic & exact Sylvester resultant over GF(2^n)
// =============================================================================

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PolyGf2n {
    pub field: Gf2n,
    pub coeffs: Vec<u16>, // coeffs[i] is coefficient of x^i; trimmed so last != 0
}

impl PolyGf2n {
    pub fn new(field: Gf2n, mut coeffs: Vec<u16>) -> Self {
        while coeffs.last() == Some(&0) {
            coeffs.pop();
        }
        Self { field, coeffs }
    }

    pub fn degree(&self) -> usize {
        self.coeffs.len().saturating_sub(1)
    }

    pub fn is_zero(&self) -> bool {
        self.coeffs.is_empty()
    }

    pub fn eval(&self, x: u16) -> u16 {
        let mut acc = 0u16;
        for &c in self.coeffs.iter().rev() {
            acc = self.field.add(self.field.mul(acc, x), c);
        }
        acc
    }

    pub fn make_monic(&self) -> Self {
        if self.coeffs.is_empty() {
            return self.clone();
        }
        let lc_inv = self.field.inv(*self.coeffs.last().unwrap());
        let coeffs = self
            .coeffs
            .iter()
            .map(|&c| self.field.mul(c, lc_inv))
            .collect();
        Self::new(self.field, coeffs)
    }

    pub fn add(&self, other: &Self) -> Self {
        let len = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u16; len];
        for (i, &c) in self.coeffs.iter().enumerate() {
            out[i] ^= c;
        }
        for (i, &c) in other.coeffs.iter().enumerate() {
            out[i] ^= c;
        }
        Self::new(self.field, out)
    }

    pub fn mul(&self, other: &Self) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::new(self.field, Vec::new());
        }
        let mut out = vec![0u16; self.coeffs.len() + other.coeffs.len() - 1];
        for (i, &a) in self.coeffs.iter().enumerate() {
            if a == 0 {
                continue;
            }
            for (j, &b) in other.coeffs.iter().enumerate() {
                if b != 0 {
                    out[i + j] ^= self.field.mul(a, b);
                }
            }
        }
        Self::new(self.field, out)
    }

    /// Exact Lagrange interpolation of the unique polynomial of degree < pts.len()
    /// passing through (xs[i], ys[i]) over GF(2^n).
    pub fn interpolate(field: Gf2n, xs: &[u16], ys: &[u16]) -> Self {
        let k = xs.len();
        assert_eq!(k, ys.len());
        // Precompute full product M(x) = prod_{i} (x + xs[i])
        let mut full = Self::new(field, vec![1]);
        for &xi in xs {
            full = full.mul(&Self::new(field, vec![xi, 1]));
        }
        let mut total = vec![0u16; k];
        for i in 0..k {
            if ys[i] == 0 {
                continue;
            }
            // Synthetic division of full by (x + xs[i])
            let mut q = vec![0u16; k];
            let mut carry = 0u16;
            for deg in (0..k).rev() {
                let c = full.coeffs[deg + 1] ^ carry;
                q[deg] = c;
                carry = field.mul(c, xs[i]);
            }
            let mut denom = 1u16;
            for j in 0..k {
                if j != i {
                    denom = field.mul(denom, field.add(xs[i], xs[j]));
                }
            }
            let scale = field.mul(ys[i], field.inv(denom));
            for deg in 0..k {
                total[deg] ^= field.mul(q[deg], scale);
            }
        }
        Self::new(field, total)
    }
}

/// Exact determinant of an n x n matrix over GF(2^n) via Gaussian elimination.
fn det_gf2n(field: Gf2n, mut mat: Vec<Vec<u16>>) -> u16 {
    let n = mat.len();
    let mut det = 1u16;
    for col in 0..n {
        let Some(piv) = (col..n).find(|&r| mat[r][col] != 0) else {
            return 0;
        };
        if piv != col {
            mat.swap(col, piv);
        }
        let pv = mat[col][col];
        det = field.mul(det, pv);
        let pv_inv = field.inv(pv);
        for r in (col + 1)..n {
            if mat[r][col] != 0 {
                let factor = field.mul(mat[r][col], pv_inv);
                let piv_row = mat[col][col..n].to_vec();
                for (cell, &pv_c) in mat[r][col..n].iter_mut().zip(piv_row.iter()) {
                    *cell ^= field.mul(factor, pv_c);
                }
            }
        }
    }
    det
}

/// Exact Sylvester resultant Res(A, B) over GF(2^n) with explicit nominal degrees (da, db).
/// Using exact Sylvester matrix handles leading-coefficient vanishing cleanly.
pub fn sylvester_resultant(
    field: Gf2n,
    a: &[u16],
    da: usize,
    b: &[u16],
    db: usize,
) -> u16 {
    let dim = da + db;
    if dim == 0 {
        return 1;
    }
    let mut mat = vec![vec![0u16; dim]; dim];
    // db rows of A (highest degree first: a[da], a[da-1], ..., a[0])
    for r in 0..db {
        for j in 0..=da {
            let coeff = *a.get(da - j).unwrap_or(&0);
            mat[r][r + j] = coeff;
        }
    }
    // da rows of B
    for r in 0..da {
        for j in 0..=db {
            let coeff = *b.get(db - j).unwrap_or(&0);
            mat[db + r][r + j] = coeff;
        }
    }
    det_gf2n(field, mat)
}

/// Given two child subtree link polynomials P_L(z_L) (deg d_L) and P_R(z_R) (deg d_R),
/// eliminate z_L and z_R across S_3(z_L, z_R, z_p) = 0 to produce P_{L,R}(z_p) of deg 2*d_L*d_R.
fn merge_link_polys(
    curve: &BinaryCurve,
    p_l: &PolyGf2n,
    d_l: usize,
    p_r: &PolyGf2n,
    d_r: usize,
) -> PolyGf2n {
    let f = curve.field;
    let out_deg = 2 * d_l * d_r;
    let n_pts = out_deg + 1;
    assert!(n_pts <= f.size(), "field too small for interpolation degree {out_deg}");

    // For a single value z_p = beta:
    // H_beta(z_R) = Res_{z_L}(P_L(z_L), S_3(z_L, z_R, beta)) has degree 2*d_L in z_R.
    // Then P_{L,R}(beta) = Res_{z_R}(H_beta(z_R), P_R(z_R)).
    let h_deg = 2 * d_l;
    let h_pts = h_deg + 1;
    let xs_zp: Vec<u16> = (0..n_pts).map(|i| i as u16).collect();
    let xs_zr: Vec<u16> = (0..h_pts).map(|i| i as u16).collect();

    let mut ys_zp = Vec::with_capacity(n_pts);
    for &beta in &xs_zp {
        let mut ys_zr = Vec::with_capacity(h_pts);
        for &gamma in &xs_zr {
            // S_3(z_L, gamma, beta) as quadratic in z_L:
            // (gamma + beta)^2 z_L^2 + (gamma * beta) z_L + (gamma^2 * beta^2 + b)
            let c2 = f.sqr(f.add(gamma, beta));
            let c1 = f.mul(gamma, beta);
            let c0 = f.add(f.sqr(c1), curve.b);
            let s3_zl = [c0, c1, c2];
            let val = sylvester_resultant(f, &p_l.coeffs, d_l, &s3_zl, 2);
            ys_zr.push(val);
        }
        let h_poly = PolyGf2n::interpolate(f, &xs_zr, &ys_zr);
        let res = sylvester_resultant(f, &h_poly.coeffs, h_deg, &p_r.coeffs, d_r);
        ys_zp.push(res);
    }
    PolyGf2n::interpolate(f, &xs_zp, &ys_zp)
}

/// Evaluate the symbolic DP elimination bottom-up along `tree` with fixed leaves `xs[0..m]`
/// and root fixed to `target_x`, returning the scalar resultant value and recording
/// the exact intermediate degree at every internal node.
fn eval_tree_symbolic_at_x1(
    curve: &BinaryCurve,
    tree: &MergeTree,
    xs: &[u16],
    target_x: u16,
    node_degs: &mut Vec<usize>,
) -> u16 {
    fn rec(
        curve: &BinaryCurve,
        node: &MergeTree,
        xs: &[u16],
        node_degs: &mut Vec<usize>,
    ) -> (PolyGf2n, usize) {
        let f = curve.field;
        match node {
            MergeTree::Leaf(i) => (PolyGf2n::new(f, vec![xs[*i], 1]), 1),
            MergeTree::Node(l, r) => {
                let (pl, dl) = rec(curve, l, xs, node_degs);
                let (pr, dr) = rec(curve, r, xs, node_degs);
                let merged = merge_link_polys(curve, &pl, dl, &pr, dr);
                let expected = 2 * dl * dr;
                node_degs.push(merged.degree());
                (merged, expected)
            }
        }
    }
    let (root_poly, _) = rec(curve, tree, xs, node_degs);
    root_poly.eval(target_x)
}

#[derive(Clone, Debug)]
pub struct SymbolicDpTreeResult {
    pub topology: String,
    pub m: usize,
    pub expected_deg: usize,
    pub observed_deg: usize,
    pub internal_node_degrees: Vec<usize>,
    pub planted_root_zero: bool,
    pub monic_coeffs: Vec<u16>,
}

/// Run exact Symbolic Algebraic Elimination DP along `tree`, computing the exact
/// univariate elimination polynomial P_T(x_1) = S_{m+1}(x_1, x_2^*, ..., x_m^*, x_R) in F_{2^n}[x_1].
pub fn run_symbolic_dp_tree(
    curve: &BinaryCurve,
    topology: &str,
    tree: &MergeTree,
    planted_xs: &[u16],
    target_x: u16,
) -> SymbolicDpTreeResult {
    let f = curve.field;
    let m = tree.leaves();
    let expected_deg = 1usize << (m - 1);
    let n_pts = expected_deg + 1;
    assert!(n_pts <= f.size());

    let mut xs_eval = Vec::with_capacity(n_pts);
    let mut ys_eval = Vec::with_capacity(n_pts);
    let mut sample_node_degs = Vec::new();

    for i in 0..n_pts {
        let x1_val = i as u16;
        let mut leaves = planted_xs.to_vec();
        leaves[0] = x1_val;
        let mut nd = Vec::new();
        let val = eval_tree_symbolic_at_x1(curve, tree, &leaves, target_x, &mut nd);
        if i == 0 || nd.iter().max() > sample_node_degs.iter().max() {
            sample_node_degs = nd;
        }
        xs_eval.push(x1_val);
        ys_eval.push(val);
    }

    let poly = PolyGf2n::interpolate(f, &xs_eval, &ys_eval);
    let monic = poly.make_monic();
    let planted_root_zero = poly.eval(planted_xs[0]) == 0;

    SymbolicDpTreeResult {
        topology: topology.to_string(),
        m,
        expected_deg,
        observed_deg: monic.degree(),
        internal_node_degrees: sample_node_degs,
        planted_root_zero,
        monic_coeffs: monic.coeffs,
    }
}

// =============================================================================
// Panel 2B: Finite-State Value-Table Transfer-Matrix DP & Backtracking
// =============================================================================

#[derive(Clone, Debug)]
pub struct ValueDpNodeState {
    pub depth: usize,
    pub subtree_leaves: usize,
    pub reachable_states: Vec<u16>,
    pub backpointers: BTreeMap<u16, (u16, u16)>,
}

#[derive(Clone, Debug)]
pub struct ValueDpTreeResult {
    pub topology: String,
    pub n: usize,
    pub m: usize,
    pub l: usize,
    pub full_state_vector_width: usize, // 2^n
    pub internal_link_sizes: Vec<usize>,
    pub max_internal_link_size: usize,
    pub root_reachable_size: usize,
    pub target_reached: bool,
    pub recovered_witness_valid: bool,
    pub internal_link_sets: Vec<(usize, Vec<u16>)>, // (subtree_leaves, P_u)
}

pub fn run_value_table_dp(
    inst: &ChainInstance,
    topology: &str,
    tree: &MergeTree,
) -> ValueDpTreeResult {
    enum DpNode {
        Leaf {
            idx: usize,
            states: Vec<u16>,
        },
        Internal {
            left: Box<DpNode>,
            right: Box<DpNode>,
            subtree_leaves: usize,
            states: Vec<u16>,
            back: BTreeMap<u16, (u16, u16)>,
        },
    }

    fn build_dp(inst: &ChainInstance, node: &MergeTree) -> DpNode {
        match node {
            MergeTree::Leaf(i) => DpNode::Leaf {
                idx: *i,
                states: inst.subspaces[*i].elements(),
            },
            MergeTree::Node(l, r) => {
                let dl = build_dp(inst, l);
                let dr = build_dp(inst, r);
                let l_states = match &dl {
                    DpNode::Leaf { states, .. } | DpNode::Internal { states, .. } => states,
                };
                let r_states = match &dr {
                    DpNode::Leaf { states, .. } | DpNode::Internal { states, .. } => states,
                };
                let mut back: BTreeMap<u16, (u16, u16)> = BTreeMap::new();
                for &a in l_states {
                    for &b in r_states {
                        for z in inst.curve.solve_s3_third(a, b) {
                            back.entry(z).or_insert((a, b));
                        }
                    }
                }
                let states: Vec<u16> = back.keys().copied().collect();
                DpNode::Internal {
                    left: Box::new(dl),
                    right: Box::new(dr),
                    subtree_leaves: node.leaves(),
                    states,
                    back,
                }
            }
        }
    }

    fn collect_links(node: &DpNode, is_root: bool, out: &mut Vec<(usize, Vec<u16>)>) {
        if let DpNode::Internal {
            left,
            right,
            subtree_leaves,
            states,
            ..
        } = node
        {
            collect_links(left, false, out);
            collect_links(right, false, out);
            if !is_root {
                out.push((*subtree_leaves, states.clone()));
            }
        }
    }

    fn backtrack(node: &DpNode, target_z: u16, leaf_xs: &mut [u16], curve: &BinaryCurve) -> bool {
        match node {
            DpNode::Leaf { idx, states } => {
                if states.contains(&target_z) {
                    leaf_xs[*idx] = target_z;
                    true
                } else {
                    false
                }
            }
            DpNode::Internal {
                left, right, back, ..
            } => {
                let Some(&(a, b)) = back.get(&target_z) else {
                    return false;
                };
                if curve.eval_s3(a, b, target_z) != 0 {
                    return false;
                }
                backtrack(left, a, leaf_xs, curve) && backtrack(right, b, leaf_xs, curve)
            }
        }
    }

    let dp_root = build_dp(inst, tree);
    let mut internal_link_sets = Vec::new();
    collect_links(&dp_root, true, &mut internal_link_sets);
    let internal_link_sizes: Vec<usize> =
        internal_link_sets.iter().map(|(_, s)| s.len()).collect();
    let max_internal_link_size = internal_link_sizes.iter().copied().max().unwrap_or(0);
    let root_states = match &dp_root {
        DpNode::Internal { states, .. } => states,
        DpNode::Leaf { states, .. } => states,
    };
    let target_reached = root_states.contains(&inst.target_x);
    let mut recovered_witness_valid = false;
    if target_reached {
        let mut leaf_xs = vec![0u16; inst.m];
        if backtrack(&dp_root, inst.target_x, &mut leaf_xs, &inst.curve) {
            // Confirm every recovered leaf lies in its affine subspace.
            recovered_witness_valid = leaf_xs
                .iter()
                .enumerate()
                .all(|(i, &x)| inst.subspaces[i].elements().contains(&x));
        }
    }

    ValueDpTreeResult {
        topology: topology.to_string(),
        n: inst.curve.field.n,
        m: inst.m,
        l: inst.l,
        full_state_vector_width: inst.curve.field.size(),
        internal_link_sizes,
        max_internal_link_size,
        root_reachable_size: root_states.len(),
        target_reached,
        recovered_witness_valid,
        internal_link_sets,
    }
}

// =============================================================================
// Panel 1B: Exact GF(2) Cut-Closure Gate (IDEA-20261016-7a138a)
// =============================================================================

/// Precomputed degree-<=D monomial evaluation table over F_2^n (n <= 11, D <= 5).
pub struct BooleanEvalTable {
    pub n: usize,
    pub max_d: usize,
    /// For each D in 1..=max_d: (num_monos, nwords, eval_vecs[q][word])
    pub tables: Vec<(usize, usize, Vec<Vec<u64>>)>,
}

impl BooleanEvalTable {
    pub fn build(n: usize, max_d: usize) -> Self {
        let q_sz = 1usize << n;
        let mut tables = Vec::with_capacity(max_d + 1);
        tables.push((0, 0, Vec::new())); // D = 0 placeholder

        for d in 1..=max_d {
            let mut monos: Vec<u16> = Vec::new();
            fn gen_monos(start: usize, n: usize, rem: usize, cur: u16, out: &mut Vec<u16>) {
                out.push(cur);
                if rem == 0 {
                    return;
                }
                for b in start..n {
                    gen_monos(b + 1, n, rem - 1, cur | (1u16 << b), out);
                }
            }
            gen_monos(0, n, d, 0u16, &mut monos);
            let m_cnt = monos.len();
            let nwords = m_cnt.div_ceil(64);
            let mut eval_vecs = vec![vec![0u64; nwords]; q_sz];
            for (q, row) in eval_vecs.iter_mut().enumerate() {
                let q16 = q as u16;
                for (mi, &mask) in monos.iter().enumerate() {
                    if (q16 & mask) == mask {
                        row[mi >> 6] ^= 1u64 << (mi & 63);
                    }
                }
            }
            tables.push((m_cnt, nwords, eval_vecs));
        }

        Self { n, max_d, tables }
    }

    /// Compute exact closure leak phi_D(P) = |{q notin P : ev_D(q) in span ev_D(P)}| / (2^n - |P|).
    pub fn closure_leak(&self, set: &[u16], d: usize) -> f64 {
        let q_sz = 1usize << self.n;
        if set.len() >= q_sz {
            return 0.0;
        }
        let (m_cnt, nwords, ref eval_vecs) = self.tables[d];
        let mut in_set = vec![false; q_sz];
        for &p in set {
            in_set[p as usize] = true;
        }

        // Incremental GF(2) XOR basis for span(ev_D(P)).
        let mut basis: Vec<Option<Vec<u64>>> = vec![None; m_cnt];
        let mut buf = vec![0u64; nwords];
        for &p in set {
            buf.copy_from_slice(&eval_vecs[p as usize]);
            for (w_idx, &word) in buf.clone().iter().enumerate() {
                let _ = (w_idx, word);
            }
            for col in 0..m_cnt {
                if ((buf[col >> 6] >> (col & 63)) & 1) != 0 {
                    if let Some(ref piv) = basis[col] {
                        for (a, b) in buf.iter_mut().zip(piv.iter()) {
                            *a ^= *b;
                        }
                    } else {
                        basis[col] = Some(buf.clone());
                        break;
                    }
                }
            }
        }

        // Count outside points q whose ev_D(q) reduces to 0.
        let mut leaks = 0usize;
        for (q, &present) in in_set.iter().enumerate() {
            if present {
                continue;
            }
            buf.copy_from_slice(&eval_vecs[q]);
            let mut zero = true;
            for col in 0..m_cnt {
                if ((buf[col >> 6] >> (col & 63)) & 1) != 0 {
                    if let Some(ref piv) = basis[col] {
                        for (a, b) in buf.iter_mut().zip(piv.iter()) {
                            *a ^= *b;
                        }
                    } else {
                        zero = false;
                        break;
                    }
                }
            }
            if zero {
                leaks += 1;
            }
        }
        leaks as f64 / (q_sz - set.len()) as f64
    }

    /// Least D in 1..=max_d with phi_D(P) == 0, or max_d + 1 if still leaking at max_d.
    pub fn d_zero_and_curve(&self, set: &[u16]) -> (usize, Vec<f64>) {
        let mut curve = Vec::with_capacity(self.max_d);
        let mut d_zero = self.max_d + 1;
        for d in 1..=self.max_d {
            let phi = self.closure_leak(set, d);
            curve.push(phi);
            if phi == 0.0 && d_zero > self.max_d {
                d_zero = d;
            }
        }
        (d_zero, curve)
    }

    /// Counting-formula baseline d_count(|P|) = min{D : sum_{j<=D} C(n, j) > |P|}.
    pub fn d_count(n: usize, set_size: usize) -> usize {
        let mut cum = 1usize; // C(n, 0)
        let mut binom = 1usize;
        for d in 1..=n {
            binom = binom * (n - d + 1) / d;
            cum += binom;
            if cum > set_size {
                return d;
            }
        }
        n
    }
}

/// Sample a uniformly random subset of F_2^n of exact size `k`.
pub fn sample_random_subset(n: usize, k: usize, rng: &mut SplitMix64) -> Vec<u16> {
    let q_sz = 1usize << n;
    let mut pool: Vec<u16> = (0..q_sz).map(|x| x as u16).collect();
    let take = k.min(q_sz);
    for i in 0..take {
        let j = i + rng.next_usize(q_sz - i);
        pool.swap(i, j);
    }
    pool.truncate(take);
    pool.sort_unstable();
    pool
}

/// Helper to construct planted leaf x-values for Symbolic DP at m in 2..=6.
pub fn sample_symbolic_planted(
    curve: &BinaryCurve,
    m: usize,
    rng: &mut SplitMix64,
) -> (Vec<u16>, u16) {
    let pts: Vec<Point> = curve
        .all_affine_points()
        .into_iter()
        .filter(|p| !matches!(p, Point::Inf | Point::Affine(0, _)))
        .collect();
    loop {
        let mut chosen = Vec::with_capacity(m);
        for _ in 0..m {
            chosen.push(pts[rng.next_usize(pts.len())]);
        }
        let mut ok = true;
        let mut sum_all = Point::Inf;
        let total = 1usize << m;
        for mask in 1..total {
            let mut acc = Point::Inf;
            for (i, &p) in chosen.iter().enumerate() {
                if ((mask >> i) & 1) != 0 {
                    acc = curve.add(acc, p);
                }
            }
            if matches!(acc, Point::Inf) {
                ok = false;
                break;
            }
            if mask == total - 1 {
                sum_all = acc;
            }
        }
        if !ok {
            continue;
        }
        let target_x = match sum_all {
            Point::Affine(x, _) => x,
            Point::Inf => continue,
        };
        let xs: Vec<u16> = chosen
            .iter()
            .map(|p| match *p {
                Point::Affine(x, _) => x,
                Point::Inf => unreachable!(),
            })
            .collect();
        // Ensure distinct x-coordinates for generic non-degenerate resultant degree 2^{m-1}.
        let mut uniq = xs.clone();
        uniq.push(target_x);
        uniq.sort_unstable();
        uniq.dedup();
        if uniq.len() == m + 1 {
            return (xs, target_x);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::trees::AffineSubspace;

    #[test]
    fn test_symbolic_dp_degree_conservation_m2_to_m5() {
        let f = Gf2n::new(7, 0x83);
        let curve = BinaryCurve::new(f, 1, 1);
        let mut rng = SplitMix64::new(424242);

        for m in 2..=5 {
            let (xs, target_x) = sample_symbolic_planted(&curve, m, &mut rng);
            let trees = MergeTree::catalog_for_m(m);
            let mut first_poly: Option<Vec<u16>> = None;
            for (name, tree) in trees {
                let res = run_symbolic_dp_tree(&curve, name, &tree, &xs, target_x);
                assert_eq!(res.observed_deg, 1usize << (m - 1), "deg mismatch {name}");
                assert!(res.planted_root_zero, "planted root must vanish {name}");
                if let Some(ref fp) = first_poly {
                    assert_eq!(fp, &res.monic_coeffs, "monic polynomial mismatch {name}");
                } else {
                    first_poly = Some(res.monic_coeffs);
                }
            }
        }
    }

    #[test]
    fn test_closure_positive_control_and_value_dp() {
        let f = Gf2n::new(7, 0x83);
        let curve = BinaryCurve::new(f, 1, 1);
        let mut rng = SplitMix64::new(7777);
        let tbl = BooleanEvalTable::build(7, 4);

        // Positive control: affine subspace MUST have d_zero == 1 and phi_1 == 0.0.
        for l in [2usize, 3, 4] {
            let sub = AffineSubspace::sample(7, l, None, &mut rng);
            let elems = sub.elements();
            let (dz, curve_phi) = tbl.d_zero_and_curve(&elems);
            assert_eq!(dz, 1, "affine subspace must have d_zero=1 at l={l}");
            assert_eq!(curve_phi[0], 0.0, "affine subspace must have phi_1=0.0");
        }

        // Value-table DP recovers planted solution on all m=4 trees.
        let inst = ChainInstance::sample_planted(curve, 4, 2, &mut rng);
        for (name, tree) in MergeTree::catalog_for_m(4) {
            let dp = run_value_table_dp(&inst, name, &tree);
            assert!(dp.target_reached, "value DP missed target {name}");
            assert!(dp.recovered_witness_valid, "value DP invalid witness {name}");
        }
    }
}
