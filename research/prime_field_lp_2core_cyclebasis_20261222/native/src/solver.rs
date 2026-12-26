//! Exact signed `1LP` collision table, `2LP` streaming union-find cycle-basis forest,
//! and streaming `2`-core + homogeneous `col_G`-pivot `F_r` solver.

use std::collections::HashMap;

use crate::ec::{mod_add, mod_inv, mod_mul, mod_neg, Curve, OpCounters, Point};

/// Sparse relation over the factor base `F` plus `(G, Q)`:
///   sum_{(idx, c) in coeffs} c * F[idx] + a * G + b * Q = O  in E(F_p).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Relation {
    pub coeffs: Vec<(usize, u64)>,
    pub a: u64,
    pub b: u64,
}

impl Relation {
    pub fn zero() -> Self {
        Self {
            coeffs: Vec::new(),
            a: 0,
            b: 0,
        }
    }

    pub fn from_unsorted(mut coeffs: Vec<(usize, u64)>, a: u64, b: u64, r: u64) -> Self {
        coeffs.sort_unstable_by_key(|(idx, _)| *idx);
        let mut merged: Vec<(usize, u64)> = Vec::with_capacity(coeffs.len());
        for (idx, c) in coeffs {
            let c = c % r;
            if c == 0 {
                continue;
            }
            if let Some(last) = merged.last_mut() {
                if last.0 == idx {
                    last.1 = mod_add(last.1, c, r);
                    if last.1 == 0 {
                        merged.pop();
                    }
                    continue;
                }
            }
            merged.push((idx, c));
        }
        Self {
            coeffs: merged,
            a: a % r,
            b: b % r,
        }
    }

    /// Compute `s1 * r1 + s2 * r2 (mod r)` charging exact `F_r` operations.
    pub fn combine(
        r1: &Relation,
        s1: u64,
        r2: &Relation,
        s2: u64,
        r: u64,
        fr_ops: &mut u64,
    ) -> Relation {
        let mut out = Vec::with_capacity(r1.coeffs.len() + r2.coeffs.len());
        let mut i = 0usize;
        let mut j = 0usize;
        while i < r1.coeffs.len() && j < r2.coeffs.len() {
            let (i1, c1) = r1.coeffs[i];
            let (i2, c2) = r2.coeffs[j];
            if i1 < i2 {
                let v = mod_mul(c1, s1, r);
                *fr_ops += 1;
                if v != 0 {
                    out.push((i1, v));
                }
                i += 1;
            } else if i2 < i1 {
                let v = mod_mul(c2, s2, r);
                *fr_ops += 1;
                if v != 0 {
                    out.push((i2, v));
                }
                j += 1;
            } else {
                let v1 = mod_mul(c1, s1, r);
                let v2 = mod_mul(c2, s2, r);
                let v = mod_add(v1, v2, r);
                *fr_ops += 3;
                if v != 0 {
                    out.push((i1, v));
                }
                i += 1;
                j += 1;
            }
        }
        while i < r1.coeffs.len() {
            let (i1, c1) = r1.coeffs[i];
            let v = mod_mul(c1, s1, r);
            *fr_ops += 1;
            if v != 0 {
                out.push((i1, v));
            }
            i += 1;
        }
        while j < r2.coeffs.len() {
            let (i2, c2) = r2.coeffs[j];
            let v = mod_mul(c2, s2, r);
            *fr_ops += 1;
            if v != 0 {
                out.push((i2, v));
            }
            j += 1;
        }
        let a = mod_add(mod_mul(r1.a, s1, r), mod_mul(r2.a, s2, r), r);
        let b = mod_add(mod_mul(r1.b, s1, r), mod_mul(r2.b, s2, r), r);
        *fr_ops += 6;
        Relation { coeffs: out, a, b }
    }

    pub fn scale(&self, s: u64, r: u64, fr_ops: &mut u64) -> Relation {
        let s = s % r;
        if s == 0 {
            return Relation::zero();
        }
        if s == 1 {
            return self.clone();
        }
        let coeffs = self
            .coeffs
            .iter()
            .filter_map(|&(idx, c)| {
                let v = mod_mul(c, s, r);
                *fr_ops += 1;
                if v == 0 { None } else { Some((idx, v)) }
            })
            .collect();
        let a = mod_mul(self.a, s, r);
        let b = mod_mul(self.b, s, r);
        *fr_ops += 2;
        Relation { coeffs, a, b }
    }

    #[cfg(test)]
    pub fn verify_on_curve(&self, curve: &Curve, f_pts: &[Point], q: Point) -> bool {
        let mut acc = Point::Infinity;
        for &(idx, c) in &self.coeffs {
            acc = curve.add(acc, curve.mul(c, f_pts[idx]));
        }
        acc = curve.add(acc, curve.mul(self.a, curve.g));
        acc = curve.add(acc, curve.mul(self.b, q));
        acc == Point::Infinity
    }
}

/// Exact `1LP` collision lookup table.
/// Stores for each seen large prime `u in 0..L_1.len()` a relation `rel` such that
///   `P_u + rel = O`  (already normalized by multiplying by `s_u in {+1, -1}`).
pub struct Lp1Table {
    entries: HashMap<usize, Relation>,
    pub collisions: u64,
    pub stored: u64,
}

impl Lp1Table {
    pub fn new() -> Self {
        Self {
            entries: HashMap::new(),
            collisions: 0,
            stored: 0,
        }
    }

    /// Observe `su * P_u + rel = O`. Returns `Some(full_rel)` on collision.
    pub fn insert(
        &mut self,
        u: usize,
        su: u64,
        rel: Relation,
        r: u64,
        counters: &mut OpCounters,
    ) -> Option<Relation> {
        counters.table_ops += 1;
        // Normalize so coefficient of P_u is +1: P_u + su * rel = O (since su^2 = 1).
        let norm = rel.scale(su, r, &mut counters.fr_ops);
        if let Some(prev) = self.entries.get(&u) {
            self.collisions += 1;
            // (P_u + norm) - (P_u + prev) = norm - prev = O
            let full = Relation::combine(&norm, 1, prev, r - 1, r, &mut counters.fr_ops);
            Some(full)
        } else {
            self.stored += 1;
            self.entries.insert(u, norm);
            None
        }
    }
}

/// Streaming signed union-find cycle-basis forest for `1LP` and `2LP` relations.
///
/// Vertex `0` is `ROOT` (represents the identity point `O`).
/// Vertices `1..=L_len` represent canonical large-prime points `P_{u}` for `u = v - 1`.
///
/// Invariant for every node `v`:
///   `P_v - sign[v] * P_{parent[v]} + rel[v] = O`  in `E(F_p)`,
/// where `sign[v] in {1, r - 1}`.
pub struct Lp2CycleBasis {
    parent: Vec<usize>,
    sign: Vec<u64>,
    rel: Vec<Relation>,
    pub tree_edges: u64,
    pub cycle_edges: u64,
    pub odd_cycles_rooted: u64,
}

impl Lp2CycleBasis {
    pub fn new(lp_len: usize) -> Self {
        let n = lp_len + 1;
        Self {
            parent: (0..n).collect(),
            sign: vec![1; n],
            rel: vec![Relation::zero(); n],
            tree_edges: 0,
            cycle_edges: 0,
            odd_cycles_rooted: 0,
        }
    }

    /// Returns `(root, s, rel_v)` such that `P_v - s * P_root + rel_v = O`.
    fn find(&mut self, v: usize, r: u64, counters: &mut OpCounters) -> (usize, u64, Relation) {
        counters.table_ops += 1;
        let p = self.parent[v];
        if p == v {
            return (v, 1, Relation::zero());
        }
        let (root, s2, r2) = self.find(p, r, counters);
        let s1 = self.sign[v];
        let s_new = mod_mul(s1, s2, r);
        counters.fr_ops += 1;
        let r_new = Relation::combine(&self.rel[v], 1, &r2, s1, r, &mut counters.fr_ops);
        self.parent[v] = root;
        self.sign[v] = s_new;
        self.rel[v] = r_new.clone();
        counters.table_ops += 1;
        (root, s_new, r_new)
    }

    /// Insert an exact partial relation `su * P_u + sv * P_v + edge_rel = O`.
    /// For a `1LP` relation `su * P_u + edge_rel = O`, pass `v = 0` (`ROOT`) and `sv = 1`.
    /// For a `2LP` relation over large-prime indices `lu, lv in 0..lp_len`, pass `u = lu + 1, v = lv + 1`.
    pub fn add_edge(
        &mut self,
        lhs: (usize, u64),
        rhs: (usize, u64),
        edge_rel: Relation,
        r: u64,
        counters: &mut OpCounters,
    ) -> Option<Relation> {
        let (u, su) = lhs;
        let (v, sv) = rhs;
        let (ru, s_u, rel_u) = self.find(u, r, counters);
        let (rv, s_v, rel_v) = self.find(v, r, counters);

        let alpha = mod_mul(su, s_u, r);
        let beta = mod_mul(sv, s_v, r);
        counters.fr_ops += 2;

        // combined = edge_rel - su * rel_u - sv * rel_v
        let neg_su = mod_neg(su, r);
        let neg_sv = mod_neg(sv, r);
        let tmp = Relation::combine(&edge_rel, 1, &rel_u, neg_su, r, &mut counters.fr_ops);
        let combined = Relation::combine(&tmp, 1, &rel_v, neg_sv, r, &mut counters.fr_ops);

        if ru != rv {
            self.tree_edges += 1;
            let (child, child_a, parent, parent_b) = if ru == 0 {
                (rv, beta, ru, alpha)
            } else {
                (ru, alpha, rv, beta)
            };
            // child_a * P_child + parent_b * P_parent + combined = O
            // Multiply by child_a (in {+1, -1}, so child_a^2 = 1):
            // P_child - (-child_a * parent_b) * P_parent + child_a * combined = O
            let neg_ab = mod_neg(mod_mul(child_a, parent_b, r), r);
            counters.fr_ops += 1;
            let scaled = combined.scale(child_a, r, &mut counters.fr_ops);
            self.parent[child] = parent;
            self.sign[child] = neg_ab;
            self.rel[child] = scaled;
            counters.table_ops += 1;
            None
        } else {
            // (alpha + beta) * P_ru + combined = O
            if ru == 0 {
                self.cycle_edges += 1;
                return Some(combined);
            }
            let sum = mod_add(alpha, beta, r);
            counters.fr_ops += 1;
            if sum == 0 {
                self.cycle_edges += 1;
                Some(combined)
            } else {
                // Odd cycle: sum in {+2, -2} mod r. Since r is an odd prime, sum is invertible!
                // P_ru + (sum^-1 * combined) = O  =>  attach ru to ROOT (vertex 0).
                if let Some(inv_sum) = mod_inv(sum, r) {
                    counters.fr_ops += 1;
                    self.odd_cycles_rooted += 1;
                    self.tree_edges += 1;
                    let scaled = combined.scale(inv_sum, r, &mut counters.fr_ops);
                    self.parent[ru] = 0;
                    self.sign[ru] = 1;
                    self.rel[ru] = scaled;
                    counters.table_ops += 1;
                }
                None
            }
        }
    }
}

/// Streaming `2`-core peeling + homogeneous `col_G`-pivot `F_r` Gaussian elimination solver.
pub struct TwoCoreSolver {
    b_size: usize,
    relations: Vec<Relation>,
    col_to_rels: Vec<Vec<usize>>,
    pub full_received: u64,
    pub max_core_size: usize,
}

impl TwoCoreSolver {
    pub fn new(b_size: usize) -> Self {
        Self {
            b_size,
            relations: Vec::new(),
            col_to_rels: vec![Vec::new(); b_size],
            full_received: 0,
            max_core_size: 0,
        }
    }

    /// Add one exact full relation `sum c_i F[i] + a G + b Q = O`.
    /// Returns `Some(x_secret)` immediately upon a verified `col_G`-pivot hit.
    pub fn push_full(
        &mut self,
        rel: Relation,
        curve: &Curve,
        q: Point,
        counters: &mut OpCounters,
    ) -> Option<u64> {
        self.full_received += 1;

        // Fast path: pure (G, Q) relation with zero factor-base support.
        if rel.coeffs.is_empty() {
            return Self::try_extract_secret(&rel, curve, q, counters);
        }

        let rel_id = self.relations.len();
        for &(col, _) in &rel.coeffs {
            self.col_to_rels[col].push(rel_id);
        }
        self.relations.push(rel);

        // Compute exact 2-core by iterative peeling of degree-1 factor-base columns.
        let n_rels = self.relations.len();
        let mut active = vec![true; n_rels];
        let mut deg = vec![0usize; self.b_size];
        let mut queue = Vec::new();
        for (col, d_slot) in deg.iter_mut().enumerate().take(self.b_size) {
            let d = self.col_to_rels[col].len();
            *d_slot = d;
            if d == 1 {
                queue.push(col);
            }
        }
        while let Some(col) = queue.pop() {
            if deg[col] != 1 {
                continue;
            }
            let mut target_rel = None;
            for &rid in &self.col_to_rels[col] {
                if active[rid] {
                    target_rel = Some(rid);
                    break;
                }
            }
            if let Some(rid) = target_rel {
                active[rid] = false;
                counters.fr_ops += 1;
                for &(c, _) in &self.relations[rid].coeffs {
                    deg[c] = deg[c].saturating_sub(1);
                    if deg[c] == 1 {
                        queue.push(c);
                    }
                }
            }
        }

        let mut core_ids = Vec::new();
        for (rid, &is_act) in active.iter().enumerate() {
            if is_act {
                core_ids.push(rid);
            }
        }
        if core_ids.len() > self.max_core_size {
            self.max_core_size = core_ids.len();
        }
        if core_ids.is_empty() {
            return None;
        }

        // Homogeneous F_r Gaussian elimination on the surviving 2-core with col_G-pivot stopping.
        let r = curve.r;
        let mut pivots: HashMap<usize, Relation> = HashMap::new();
        for rid in core_ids {
            let mut cur = self.relations[rid].clone();
            while let Some(&(lead_col, lead_val)) = cur.coeffs.first() {
                if let Some(piv) = pivots.get(&lead_col) {
                    // piv has leading coeff 1 at lead_col. Eliminate lead_col from cur.
                    let neg_lead = mod_neg(lead_val, r);
                    cur = Relation::combine(&cur, 1, piv, neg_lead, r, &mut counters.fr_ops);
                } else {
                    if let Some(inv) = mod_inv(lead_val, r) {
                        counters.fr_ops += 1;
                        let norm = cur.scale(inv, r, &mut counters.fr_ops);
                        pivots.insert(lead_col, norm);
                    }
                    break;
                }
            }
            if cur.coeffs.is_empty() {
                if let Some(x) = Self::try_extract_secret(&cur, curve, q, counters) {
                    return Some(x);
                }
            }
        }
        None
    }

    fn try_extract_secret(
        rel: &Relation,
        curve: &Curve,
        q: Point,
        counters: &mut OpCounters,
    ) -> Option<u64> {
        if rel.b == 0 {
            return None;
        }
        let inv_b = mod_inv(rel.b, curve.r)?;
        let x = mod_mul(mod_neg(rel.a, curve.r), inv_b, curve.r);
        counters.fr_ops += 2;
        if curve.mul(x, curve.g) == q {
            Some(x)
        } else {
            None
        }
    }
}
