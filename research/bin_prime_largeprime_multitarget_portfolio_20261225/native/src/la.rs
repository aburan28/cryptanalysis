//! Large-prime graph G_LP (signed Union-Find cycle extraction + 2-core peeling + percolation stats)
//! and Sparse Wiedemann (Berlekamp-Massey over F_r) linear algebra solver.

use std::collections::{HashMap, HashSet, VecDeque};

use crate::arith::{add_mod, inv_mod, mul_mod, neg_mod, sub_mod};
use crate::rng::SplitMix64;

/// Sparse linear expression: const_term + sum_{(idx, c)} c * x_idx (mod r).
#[derive(Clone, Debug, Default)]
pub struct BaseExpr {
    pub terms: Vec<(usize, u64)>,
    pub const_term: u64,
}

impl BaseExpr {
    pub fn zero() -> Self {
        Self {
            terms: Vec::new(),
            const_term: 0,
        }
    }

    pub fn from_const(c: u64, r: u64) -> Self {
        Self {
            terms: Vec::new(),
            const_term: c % r,
        }
    }

    pub fn from_terms(mut terms: Vec<(usize, u64)>, const_term: u64, r: u64) -> Self {
        terms.sort_unstable_by_key(|&(i, _)| i);
        let mut merged: Vec<(usize, u64)> = Vec::with_capacity(terms.len());
        for (idx, val) in terms {
            let v = val % r;
            if v == 0 {
                continue;
            }
            if let Some(last) = merged.last_mut() {
                if last.0 == idx {
                    last.1 = add_mod(last.1, v, r);
                    if last.1 == 0 {
                        merged.pop();
                    }
                    continue;
                }
            }
            merged.push((idx, v));
        }
        Self {
            terms: merged,
            const_term: const_term % r,
        }
    }

    pub fn scale(&self, s: u64, r: u64, ops: &mut u64) -> Self {
        let s = s % r;
        if s == 0 {
            return Self::zero();
        }
        if s == 1 {
            return self.clone();
        }
        *ops += (self.terms.len() as u64) + 1;
        Self {
            terms: self
                .terms
                .iter()
                .map(|&(i, c)| (i, mul_mod(c, s, r)))
                .filter(|&(_, c)| c != 0)
                .collect(),
            const_term: mul_mod(self.const_term, s, r),
        }
    }

    /// Compute self + s * other (mod r).
    pub fn add_scaled(&self, other: &BaseExpr, s: u64, r: u64, ops: &mut u64) -> Self {
        let s = s % r;
        if s == 0 {
            return self.clone();
        }
        *ops += (self.terms.len() + other.terms.len() + 1) as u64;
        let mut res = Vec::with_capacity(self.terms.len() + other.terms.len());
        let mut i = 0;
        let mut j = 0;
        while i < self.terms.len() && j < other.terms.len() {
            let (ia, ca) = self.terms[i];
            let (ib, cb) = other.terms[j];
            if ia < ib {
                res.push((ia, ca));
                i += 1;
            } else if ib < ia {
                let v = mul_mod(cb, s, r);
                if v != 0 {
                    res.push((ib, v));
                }
                j += 1;
            } else {
                let v = add_mod(ca, mul_mod(cb, s, r), r);
                if v != 0 {
                    res.push((ia, v));
                }
                i += 1;
                j += 1;
            }
        }
        while i < self.terms.len() {
            res.push(self.terms[i]);
            i += 1;
        }
        while j < other.terms.len() {
            let (ib, cb) = other.terms[j];
            let v = mul_mod(cb, s, r);
            if v != 0 {
                res.push((ib, v));
            }
            j += 1;
        }
        let const_term = add_mod(self.const_term, mul_mod(other.const_term, s, r), r);
        Self {
            terms: res,
            const_term,
        }
    }

    /// Convert constraint `self == 0 (mod r)` into `sum c_i x_i = rhs (mod r)`.
    pub fn into_full_rel(&self, r: u64) -> Option<FullRel> {
        if self.terms.is_empty() {
            return None;
        }
        Some(FullRel {
            terms: self.terms.clone(),
            rhs: neg_mod(self.const_term, r),
        })
    }
}

/// Full B-smooth relation: sum_{(i, c)} c * x_i == rhs (mod r).
#[derive(Clone, Debug)]
pub struct FullRel {
    pub terms: Vec<(usize, u64)>,
    pub rhs: u64,
}

#[derive(Clone, Debug)]
enum LpNode {
    /// log(v) == expr (mod r)
    Rooted(BaseExpr),
    /// log(v) == mult * log(root) + offset (mod r), mult != 0
    Unrooted {
        root: u64,
        mult: u64,
        offset: BaseExpr,
    },
}

#[derive(Clone, Debug, Default)]
pub struct GraphPeelStats {
    pub lp_pool_size: usize,
    pub raw_partials: usize,
    pub raw_1lp: usize,
    pub raw_2lp: usize,
    pub raw_vertices_touched: usize,
    pub core_vertices: usize,
    pub core_edges: usize,
    pub peeled_vertices: usize,
    pub giant_comp_size: usize,
    pub percolation_ratio_end: f64,
    pub percolation_ratio_onset: f64,
    pub cycles_extracted: usize,
    pub graph_merge_ops: u64,
}

/// Exact large-prime graph G_LP with online signed Union-Find cycle extraction + 2-core peeling.
pub struct LargePrimeGraph {
    r: u64,
    lp_pool_size: usize,
    nodes: HashMap<u64, LpNode>,
    comps: HashMap<u64, Vec<u64>>,
    pub full_rels: Vec<FullRel>,
    pub raw_1lp_edges: Vec<u64>,
    pub raw_2lp_edges: Vec<(u64, u64)>,
    pub merge_ops: u64,
    pub cycles_extracted: usize,
    pub percolation_onset_partials: Option<usize>,
    max_comp_size: usize,
}

impl LargePrimeGraph {
    pub fn new(r: u64, lp_pool_size: usize) -> Self {
        Self {
            r,
            lp_pool_size,
            nodes: HashMap::new(),
            comps: HashMap::new(),
            full_rels: Vec::new(),
            raw_1lp_edges: Vec::new(),
            raw_2lp_edges: Vec::new(),
            merge_ops: 0,
            cycles_extracted: 0,
            percolation_onset_partials: None,
            max_comp_size: 0,
        }
    }

    pub fn num_full(&self) -> usize {
        self.full_rels.len()
    }

    pub fn num_partials(&self) -> usize {
        self.raw_1lp_edges.len() + self.raw_2lp_edges.len()
    }

    fn rooted_count(&self) -> usize {
        self.nodes
            .values()
            .filter(|n| matches!(n, LpNode::Rooted(_)))
            .count()
    }

    fn update_percolation(&mut self, comp_sz: usize) {
        let rc = self.rooted_count();
        let best = comp_sz.max(rc);
        if best > self.max_comp_size {
            self.max_comp_size = best;
        }
        // Record percolation onset once giant component reaches >= 25% of |L_1| (or >= 4 for small pools)
        if self.percolation_onset_partials.is_none() && self.lp_pool_size > 0 {
            let thresh = (self.lp_pool_size / 4).max(4);
            if self.max_comp_size >= thresh {
                self.percolation_onset_partials = Some(self.num_partials());
            }
        }
    }

    pub fn get_rooted_expr(&self, v: u64) -> Option<&BaseExpr> {
        match self.nodes.get(&v) {
            Some(LpNode::Rooted(e)) => Some(e),
            _ => None,
        }
    }

    /// Add 0LP full relation directly.
    pub fn add_0lp(&mut self, rel: FullRel) {
        if !rel.terms.is_empty() {
            self.full_rels.push(rel);
        }
    }

    fn emit_from_zero(&mut self, expr: &BaseExpr) {
        if let Some(rel) = expr.into_full_rel(self.r) {
            self.full_rels.push(rel);
            self.cycles_extracted += 1;
        }
    }

    fn root_component(&mut self, root: u64, root_expr: BaseExpr) {
        let members = self.comps.remove(&root).unwrap_or_default();
        for w in members {
            let node = self.nodes.remove(&w).unwrap();
            match node {
                LpNode::Unrooted { mult, offset, .. } => {
                    let expr = offset.add_scaled(&root_expr, mult, self.r, &mut self.merge_ops);
                    self.nodes.insert(w, LpNode::Rooted(expr));
                }
                LpNode::Rooted(e) => {
                    self.nodes.insert(w, LpNode::Rooted(e));
                }
            }
        }
        self.update_percolation(0);
    }

    /// Add 1LP partial relation: c1 * log(v) == rhs_expr (mod r), where c1 != 0 mod r.
    pub fn add_1lp(&mut self, v: u64, c1: u64, rhs_expr: BaseExpr) {
        self.raw_1lp_edges.push(v);
        self.insert_1lp_internal(v, c1, rhs_expr);
    }

    fn insert_1lp_internal(&mut self, v: u64, c1: u64, rhs_expr: BaseExpr) {
        let c1 = c1 % self.r;
        if c1 == 0 {
            self.emit_from_zero(&rhs_expr);
            return;
        }
        let inv_c1 = inv_mod(c1, self.r).unwrap();
        let target_v = rhs_expr.scale(inv_c1, self.r, &mut self.merge_ops);
        match self.nodes.get(&v).cloned() {
            None => {
                self.nodes.insert(v, LpNode::Rooted(target_v));
                self.update_percolation(0);
            }
            Some(LpNode::Rooted(old_expr)) => {
                let diff = old_expr.add_scaled(&target_v, self.r - 1, self.r, &mut self.merge_ops);
                self.emit_from_zero(&diff);
            }
            Some(LpNode::Unrooted { root, mult, offset }) => {
                // mult * log(root) + offset == target_v => log(root) = mult^{-1} * (target_v - offset)
                let diff = target_v.add_scaled(&offset, self.r - 1, self.r, &mut self.merge_ops);
                let inv_m = inv_mod(mult, self.r).unwrap();
                let root_expr = diff.scale(inv_m, self.r, &mut self.merge_ops);
                self.root_component(root, root_expr);
            }
        }
    }

    /// Add 2LP partial relation: c1 * log(u) + c2 * log(v) == rhs_expr (mod r).
    pub fn add_2lp(&mut self, u: u64, c1: u64, v: u64, c2: u64, rhs_expr: BaseExpr) {
        self.raw_2lp_edges.push((u, v));
        let c1 = c1 % self.r;
        let c2 = c2 % self.r;
        if c1 == 0 {
            self.insert_1lp_internal(v, c2, rhs_expr);
            return;
        }
        if c2 == 0 {
            self.insert_1lp_internal(u, c1, rhs_expr);
            return;
        }
        if u == v {
            let sum_c = add_mod(c1, c2, self.r);
            self.insert_1lp_internal(u, sum_c, rhs_expr);
            return;
        }

        let nu = self.nodes.get(&u).cloned();
        let nv = self.nodes.get(&v).cloned();
        match (nu, nv) {
            (Some(LpNode::Rooted(eu)), Some(LpNode::Rooted(ev))) => {
                // c1 * eu + c2 * ev - rhs_expr == 0
                let t1 = rhs_expr.scale(self.r - 1, self.r, &mut self.merge_ops);
                let t2 = t1.add_scaled(&eu, c1, self.r, &mut self.merge_ops);
                let t3 = t2.add_scaled(&ev, c2, self.r, &mut self.merge_ops);
                self.emit_from_zero(&t3);
            }
            (Some(LpNode::Rooted(eu)), _) => {
                let rem = rhs_expr.add_scaled(&eu, neg_mod(c1, self.r), self.r, &mut self.merge_ops);
                self.insert_1lp_internal(v, c2, rem);
            }
            (_, Some(LpNode::Rooted(ev))) => {
                let rem = rhs_expr.add_scaled(&ev, neg_mod(c2, self.r), self.r, &mut self.merge_ops);
                self.insert_1lp_internal(u, c1, rem);
            }
            (None, None) => {
                // Root = u; log(v) = (-c1/c2) log(u) + (1/c2) rhs_expr
                let inv_c2 = inv_mod(c2, self.r).unwrap();
                let mv = mul_mod(neg_mod(c1, self.r), inv_c2, self.r);
                let off_v = rhs_expr.scale(inv_c2, self.r, &mut self.merge_ops);
                self.nodes.insert(
                    u,
                    LpNode::Unrooted {
                        root: u,
                        mult: 1,
                        offset: BaseExpr::zero(),
                    },
                );
                self.nodes.insert(
                    v,
                    LpNode::Unrooted {
                        root: u,
                        mult: mv,
                        offset: off_v,
                    },
                );
                self.comps.insert(u, vec![u, v]);
                self.update_percolation(2);
            }
            (Some(LpNode::Unrooted { root: ru, mult: mu, offset: off_u }), None) => {
                let inv_c2 = inv_mod(c2, self.r).unwrap();
                let mv = mul_mod(neg_mod(mul_mod(c1, mu, self.r), self.r), inv_c2, self.r);
                let rem = rhs_expr.add_scaled(&off_u, neg_mod(c1, self.r), self.r, &mut self.merge_ops);
                let off_v = rem.scale(inv_c2, self.r, &mut self.merge_ops);
                self.nodes.insert(
                    v,
                    LpNode::Unrooted {
                        root: ru,
                        mult: mv,
                        offset: off_v,
                    },
                );
                let sz = {
                    let members = self.comps.get_mut(&ru).unwrap();
                    members.push(v);
                    members.len()
                };
                self.update_percolation(sz);
            }
            (None, Some(LpNode::Unrooted { root: rv, mult: mv, offset: off_v })) => {
                let inv_c1 = inv_mod(c1, self.r).unwrap();
                let mu = mul_mod(neg_mod(mul_mod(c2, mv, self.r), self.r), inv_c1, self.r);
                let rem = rhs_expr.add_scaled(&off_v, neg_mod(c2, self.r), self.r, &mut self.merge_ops);
                let off_u = rem.scale(inv_c1, self.r, &mut self.merge_ops);
                self.nodes.insert(
                    u,
                    LpNode::Unrooted {
                        root: rv,
                        mult: mu,
                        offset: off_u,
                    },
                );
                let sz = {
                    let members = self.comps.get_mut(&rv).unwrap();
                    members.push(u);
                    members.len()
                };
                self.update_percolation(sz);
            }
            (
                Some(LpNode::Unrooted { root: ru, mult: mu, offset: off_u }),
                Some(LpNode::Unrooted { root: rv, mult: mv, offset: off_v }),
            ) => {
                if ru == rv {
                    // (c1*mu + c2*mv) * log(ru) = rhs_expr - c1*off_u - c2*off_v
                    let d = add_mod(mul_mod(c1, mu, self.r), mul_mod(c2, mv, self.r), self.r);
                    let r1 = rhs_expr.add_scaled(&off_u, neg_mod(c1, self.r), self.r, &mut self.merge_ops);
                    let rem = r1.add_scaled(&off_v, neg_mod(c2, self.r), self.r, &mut self.merge_ops);
                    if d == 0 {
                        self.emit_from_zero(&rem);
                    } else {
                        let inv_d = inv_mod(d, self.r).unwrap();
                        let root_expr = rem.scale(inv_d, self.r, &mut self.merge_ops);
                        self.root_component(ru, root_expr);
                    }
                } else {
                    // Small-to-large merge of unrooted components
                    let sz_u = self.comps[&ru].len();
                    let sz_v = self.comps[&rv].len();
                    let (big_r, big_m, big_off, big_c, small_r, small_m, small_off, small_c) =
                        if sz_u >= sz_v {
                            (ru, mu, off_u, c1, rv, mv, off_v, c2)
                        } else {
                            (rv, mv, off_v, c2, ru, mu, off_u, c1)
                        };
                    // small_c * small_m * log(small_r) = rhs_expr - big_c*big_off - small_c*small_off - big_c*big_m*log(big_r)
                    let denom = mul_mod(small_c, small_m, self.r);
                    let inv_den = inv_mod(denom, self.r).unwrap();
                    let alpha = mul_mod(neg_mod(mul_mod(big_c, big_m, self.r), self.r), inv_den, self.r);
                    let r1 = rhs_expr.add_scaled(&big_off, neg_mod(big_c, self.r), self.r, &mut self.merge_ops);
                    let r2 = r1.add_scaled(&small_off, neg_mod(small_c, self.r), self.r, &mut self.merge_ops);
                    let beta = r2.scale(inv_den, self.r, &mut self.merge_ops);

                    let small_members = self.comps.remove(&small_r).unwrap();
                    let big_members = self.comps.get_mut(&big_r).unwrap();
                    for w in small_members {
                        let old = self.nodes.remove(&w).unwrap();
                        if let LpNode::Unrooted { mult: mw, offset: off_w, .. } = old {
                            let new_m = mul_mod(mw, alpha, self.r);
                            let new_off = off_w.add_scaled(&beta, mw, self.r, &mut self.merge_ops);
                            self.nodes.insert(
                                w,
                                LpNode::Unrooted {
                                    root: big_r,
                                    mult: new_m,
                                    offset: new_off,
                                },
                            );
                            big_members.push(w);
                        }
                    }
                    let new_sz = big_members.len();
                    self.update_percolation(new_sz);
                }
            }
        }
    }

    /// Perform exact 2-core peeling on the collected G_LP partial graph and report percolation stats.
    pub fn compute_peel_stats(&self) -> GraphPeelStats {
        let root_id: u64 = u64::MAX;
        let mut adj: HashMap<u64, Vec<(u64, usize)>> = HashMap::new();
        let mut edges: Vec<(u64, u64)> = Vec::with_capacity(self.num_partials());
        for &v in &self.raw_1lp_edges {
            let eid = edges.len();
            edges.push((root_id, v));
            adj.entry(root_id).or_default().push((v, eid));
            adj.entry(v).or_default().push((root_id, eid));
        }
        for &(u, v) in &self.raw_2lp_edges {
            let eid = edges.len();
            edges.push((u, v));
            adj.entry(u).or_default().push((v, eid));
            adj.entry(v).or_default().push((u, eid));
        }

        let raw_vertices_touched = adj.keys().filter(|&&k| k != root_id).count();
        // Largest connected component among LP vertices (excluding ROOT)
        let mut visited: HashSet<u64> = HashSet::new();
        let mut giant = 0usize;
        for &v in adj.keys() {
            if v == root_id || visited.contains(&v) {
                continue;
            }
            let mut q = VecDeque::new();
            q.push_back(v);
            visited.insert(v);
            let mut sz = 0usize;
            while let Some(cur) = q.pop_front() {
                sz += 1;
                if let Some(nbs) = adj.get(&cur) {
                    for &(nb, _) in nbs {
                        if nb != root_id && visited.insert(nb) {
                            q.push_back(nb);
                        }
                    }
                }
            }
            if sz > giant {
                giant = sz;
            }
        }

        // Exact 2-core peeling (iteratively remove degree-1 LP vertices, never removing ROOT)
        let mut deg: HashMap<u64, usize> = adj.iter().map(|(&k, v)| (k, v.len())).collect();
        let mut removed_v: HashSet<u64> = HashSet::new();
        let mut removed_e = vec![false; edges.len()];
        let mut queue: VecDeque<u64> = VecDeque::new();
        for (&v, &d) in &deg {
            if v != root_id && d <= 1 {
                queue.push_back(v);
            }
        }
        while let Some(v) = queue.pop_front() {
            if removed_v.contains(&v) {
                continue;
            }
            if *deg.get(&v).unwrap_or(&0) > 1 {
                continue;
            }
            removed_v.insert(v);
            if let Some(nbs) = adj.get(&v) {
                for &(nb, eid) in nbs {
                    if !removed_e[eid] {
                        removed_e[eid] = true;
                        if let Some(dn) = deg.get_mut(&nb) {
                            *dn = dn.saturating_sub(1);
                            if nb != root_id && *dn <= 1 && !removed_v.contains(&nb) {
                                queue.push_back(nb);
                            }
                        }
                    }
                }
            }
        }

        let core_edges = removed_e.iter().filter(|&&r| !r).count();
        let core_vertices = adj
            .keys()
            .filter(|&&k| k != root_id && !removed_v.contains(&k) && *deg.get(&k).unwrap_or(&0) > 0)
            .count();
        let peeled_vertices = raw_vertices_touched.saturating_sub(core_vertices);
        let lp_f = self.lp_pool_size.max(1) as f64;
        let perc_end = (self.num_partials() as f64) / lp_f;
        let perc_onset = self
            .percolation_onset_partials
            .map(|p| (p as f64) / lp_f)
            .unwrap_or(perc_end);

        GraphPeelStats {
            lp_pool_size: self.lp_pool_size,
            raw_partials: self.num_partials(),
            raw_1lp: self.raw_1lp_edges.len(),
            raw_2lp: self.raw_2lp_edges.len(),
            raw_vertices_touched,
            core_vertices,
            core_edges,
            peeled_vertices,
            giant_comp_size: giant,
            percolation_ratio_end: perc_end,
            percolation_ratio_onset: perc_onset,
            cycles_extracted: self.cycles_extracted,
            graph_merge_ops: self.merge_ops,
        }
    }
}

// ============================================================================
// Sparse Wiedemann (Berlekamp-Massey over F_r) + Exact Fallback Solver
// ============================================================================

#[derive(Clone, Debug)]
pub struct LaSolveResult {
    pub solution: Vec<u64>,
    pub la_field_ops: u64,
    pub used_wiedemann: bool,
}

/// Berlekamp-Massey over prime field F_r.
/// Returns connection polynomial C(z) = [1, c_1, ..., c_L] such that
/// s_k + c_1 s_{k-1} + ... + c_L s_{k-L} == 0 (mod r) for all k >= L.
pub fn berlekamp_massey_mod(seq: &[u64], r: u64, ops: &mut u64) -> Vec<u64> {
    let mut c: Vec<u64> = vec![1];
    let mut b: Vec<u64> = vec![1];
    let mut l = 0usize;
    let mut m = 1usize;
    let mut bb = 1u64;

    for n in 0..seq.len() {
        let mut d = seq[n] % r;
        for i in 1..=l {
            d = add_mod(d, mul_mod(c[i], seq[n - i], r), r);
            *ops += 1;
        }
        if d == 0 {
            m += 1;
        } else {
            let t = c.clone();
            let coef = mul_mod(d, inv_mod(bb, r).unwrap(), r);
            *ops += 1;
            let needed = b.len() + m;
            if c.len() < needed {
                c.resize(needed, 0);
            }
            for i in 0..b.len() {
                let term = mul_mod(coef, b[i], r);
                c[i + m] = sub_mod(c[i + m], term, r);
                *ops += 1;
            }
            if 2 * l <= n {
                l = n + 1 - l;
                b = t;
                bb = d;
                m = 1;
            } else {
                m += 1;
            }
        }
    }
    c.truncate(l + 1);
    c
}

fn sparse_matvec(rows: &[Vec<(usize, u64)>], v: &[u64], r: u64, ops: &mut u64) -> Vec<u64> {
    let mut out = vec![0u64; rows.len()];
    for (i, row) in rows.iter().enumerate() {
        let mut acc = 0u64;
        for &(j, c) in row {
            acc = add_mod(acc, mul_mod(c, v[j], r), r);
            *ops += 1;
        }
        out[i] = acc;
    }
    out
}

/// Solve A x == rhs (mod r) using Sparse Wiedemann (on normal system A^T D A x = A^T D rhs)
/// with exact Gaussian elimination fallback if normal projection is singular.
pub fn solve_sparse_system(
    rels: &[FullRel],
    nvars: usize,
    r: u64,
    rng: &mut SplitMix64,
) -> Option<LaSolveResult> {
    if nvars == 0 {
        return Some(LaSolveResult {
            solution: Vec::new(),
            la_field_ops: 0,
            used_wiedemann: true,
        });
    }
    if rels.len() < nvars {
        return None;
    }
    let rows: Vec<Vec<(usize, u64)>> = rels.iter().map(|rl| rl.terms.clone()).collect();
    let rhs: Vec<u64> = rels.iter().map(|rl| rl.rhs % r).collect();
    let m = rows.len();

    let mut ops = 0u64;

    // Attempt Direct Square Sparse Wiedemann on an nvars x nvars sparse square operator S.
    // Pick nvars sparse rows (or add remaining rows randomly into S when overdetermined) so S x = y directly,
    // avoiding the 2x cost of forming normal equations A^T D A.
    for attempt in 0..3 {
        let mut s_rows: Vec<Vec<(usize, u64)>> = vec![Vec::new(); nvars];
        let mut y = vec![0u64; nvars];
        if attempt == 0 {
            // Direct sparse row selection (first nvars rows)
            s_rows[..nvars].clone_from_slice(&rows[..nvars]);
            y[..nvars].copy_from_slice(&rhs[..nvars]);
        } else {
            // Random sparse combination of overdetermined rows into square nvars x nvars system
            let mut acc_maps: Vec<HashMap<usize, u64>> = vec![HashMap::new(); nvars];
            for (row_idx, row) in rows.iter().enumerate() {
                let target = if row_idx < nvars {
                    row_idx
                } else {
                    rng.gen_range(nvars as u64) as usize
                };
                let w = if row_idx < nvars {
                    1
                } else {
                    rng.gen_range_inclusive(1, r - 1)
                };
                for &(j, c) in row {
                    let e = acc_maps[target].entry(j).or_insert(0);
                    *e = add_mod(*e, mul_mod(c, w, r), r);
                    ops += 1;
                }
                y[target] = add_mod(y[target], mul_mod(rhs[row_idx], w, r), r);
                ops += 1;
            }
            for i in 0..nvars {
                let mut v: Vec<(usize, u64)> =
                    acc_maps[i].drain().filter(|&(_, c)| c != 0).collect();
                v.sort_unstable_by_key(|&(j, _)| j);
                s_rows[i] = v;
            }
        }
        // Left-multiply by random diagonal D in F_r^* so S = D * S_raw has simple eigenvalues whp
        let diag: Vec<u64> = (0..nvars)
            .map(|_| rng.gen_range_inclusive(1, r - 1))
            .collect();
        for i in 0..nvars {
            let d = diag[i];
            for term in &mut s_rows[i] {
                term.1 = mul_mod(term.1, d, r);
            }
            y[i] = mul_mod(y[i], d, r);
        }
        ops += nvars as u64;

        let u: Vec<u64> = (0..nvars).map(|_| rng.gen_range_inclusive(1, r - 1)).collect();

        let mut seq = Vec::with_capacity(2 * nvars + 2);
        let mut cur = y.clone();
        for _ in 0..(2 * nvars + 2) {
            let mut dot = 0u64;
            for j in 0..nvars {
                dot = add_mod(dot, mul_mod(u[j], cur[j], r), r);
            }
            ops += nvars as u64;
            seq.push(dot);
            cur = sparse_matvec(&s_rows, &cur, r, &mut ops);
        }

        // BM returns C(z) = 1 + c_1 z + ... + c_L z^L with sum_{j=0}^L c_j s_{k-j} = 0.
        // Reversing gives minpoly P(S) = c_L + c_{L-1} S + ... + c_0 S^L with P(S) y = 0.
        let c = berlekamp_massey_mod(&seq, r, &mut ops);
        let deg = c.len() - 1;
        if deg == 0 {
            continue;
        }
        let c_const = c[deg]; // coefficient of S^0 in P(S)
        if c_const == 0 {
            continue;
        }
        let inv_const = inv_mod(c_const, r).unwrap();
        // S * ( -inv_const * sum_{k=1}^deg c[deg - k] * S^{k-1} y ) = y
        let mut x = vec![0u64; nvars];
        let mut power_y = y;
        for k in 1..=deg {
            let coeff = mul_mod(neg_mod(c[deg - k], r), inv_const, r);
            if coeff != 0 {
                for j in 0..nvars {
                    x[j] = add_mod(x[j], mul_mod(coeff, power_y[j], r), r);
                }
                ops += nvars as u64;
            }
            if k < deg {
                power_y = sparse_matvec(&s_rows, &power_y, r, &mut ops);
            }
        }
        // Verify A x == rhs (mod r)
        let check = sparse_matvec(&rows, &x, r, &mut ops);
        if check == rhs {
            return Some(LaSolveResult {
                solution: x,
                la_field_ops: ops,
                used_wiedemann: true,
            });
        }
    }

    // Exact Gaussian elimination fallback for rectangular overdetermined system
    let mut mat = vec![vec![0u64; nvars + 1]; m];
    for (i, rl) in rels.iter().enumerate() {
        for &(j, c) in &rl.terms {
            mat[i][j] = add_mod(mat[i][j], c, r);
        }
        mat[i][nvars] = rl.rhs % r;
    }
    let mut piv_row = 0usize;
    let mut piv_cols = vec![None; nvars];
    for col in 0..nvars {
        let found = mat
            .iter()
            .enumerate()
            .take(m)
            .skip(piv_row)
            .find(|(_, row)| row[col] != 0)
            .map(|(idx, _)| idx);
        let fr = found?;
        mat.swap(piv_row, fr);
        let inv_p = inv_mod(mat[piv_row][col], r).unwrap();
        for cell in mat[piv_row].iter_mut().take(nvars + 1).skip(col) {
            *cell = mul_mod(*cell, inv_p, r);
            ops += 1;
        }
        let pivot_vals = mat[piv_row].clone();
        for (row_idx, row_slice) in mat.iter_mut().enumerate().take(m) {
            if row_idx != piv_row && row_slice[col] != 0 {
                let f = row_slice[col];
                for (c, &pv) in pivot_vals.iter().enumerate().take(nvars + 1).skip(col) {
                    let sub = mul_mod(f, pv, r);
                    row_slice[c] = sub_mod(row_slice[c], sub, r);
                    ops += 1;
                }
            }
        }
        piv_cols[col] = Some(piv_row);
        piv_row += 1;
    }
    // Check consistency on remaining rows
    for row_slice in mat.iter().take(m).skip(piv_row) {
        if row_slice[nvars] != 0 {
            return None;
        }
    }
    let mut x = vec![0u64; nvars];
    for col in 0..nvars {
        x[col] = mat[piv_cols[col].unwrap()][nvars];
    }
    Some(LaSolveResult {
        solution: x,
        la_field_ops: ops,
        used_wiedemann: false,
    })
}
