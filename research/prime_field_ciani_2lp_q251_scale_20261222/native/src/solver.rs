//! Exact streaming sparse linear solver over `Z/rZ`, plus 1-LP `2`-core pruning/promotion
//! and 2-LP signed gain-graph cycle closing over large-prime vertices `L`.

use crate::fp::mod_inv_unc;
use std::collections::HashMap;

#[inline]
pub fn add_r(a: u64, b: u64, r: u64) -> u64 {
    ((a as u128 + b as u128) % r as u128) as u64
}

#[inline]
pub fn sub_r(a: u64, b: u64, r: u64) -> u64 {
    if a >= b { a - b } else { a + r - b }
}

#[inline]
pub fn neg_r(a: u64, r: u64) -> u64 {
    if a == 0 { 0 } else { r - a }
}

#[inline]
pub fn mul_r(a: u64, b: u64, r: u64) -> u64 {
    ((a as u128 * b as u128) % r as u128) as u64
}

#[inline]
pub fn sign_to_r(s: i8, r: u64) -> u64 {
    if s >= 0 {
        (s as u64) % r
    } else {
        neg_r(((-s) as u64) % r, r)
    }
}

type PivotEntry = (Vec<(usize, u64)>, u64, u64);
pub type EliminatedRel = (Vec<(usize, u64)>, u64, u64);

/// Exact streaming sparse linear solver over `Z/rZ` for general `k`-sparse relations:
/// `sum_i coeff_i * P_{v_i} = a*G + b*Q (mod r)`.
/// The instant a row reduces to `0 = ca*G + cb*Q` with `cb != 0 (mod r)`, returns `Some(x_secret)`.
pub struct SparseLinSolver {
    pub r: u64,
    pivots: HashMap<usize, PivotEntry>,
    pub relations: usize,
}

impl SparseLinSolver {
    pub fn new(r: u64) -> Self {
        Self {
            r,
            pivots: HashMap::new(),
            relations: 0,
        }
    }

    pub fn pivot_count(&self) -> usize {
        self.pivots.len()
    }

    pub fn add_relation(&mut self, terms: &[(usize, i8)], a: u64, b: u64) -> Option<u64> {
        let r = self.r;
        let mod_terms: Vec<(usize, u64)> = terms.iter().map(|&(v, s)| (v, sign_to_r(s, r))).collect();
        self.add_relation_mod(&mod_terms, a, b)
    }

    pub fn add_relation_mod(&mut self, terms: &[(usize, u64)], a: u64, b: u64) -> Option<u64> {
        self.relations += 1;
        let r = self.r;
        let mut row: HashMap<usize, u64> = HashMap::new();
        for &(v, val) in terms {
            let entry = row.entry(v).or_insert(0);
            *entry = add_r(*entry, val % r, r);
            if *entry == 0 {
                row.remove(&v);
            }
        }
        let mut ca = a % r;
        let mut cb = b % r;

        while let Some(&col) = row.keys().min() {
            let lead = row[&col];
            if let Some((p_terms, pa, pb)) = self.pivots.get(&col) {
                for &(pv, pcoef) in p_terms {
                    let sub_v = mul_r(lead, pcoef, r);
                    let entry = row.entry(pv).or_insert(0);
                    *entry = sub_r(*entry, sub_v, r);
                    if *entry == 0 {
                        row.remove(&pv);
                    }
                }
                ca = sub_r(ca, mul_r(lead, *pa, r), r);
                cb = sub_r(cb, mul_r(lead, *pb, r), r);
            } else {
                let inv = mod_inv_unc(lead, r)?;
                let mut norm_terms: Vec<(usize, u64)> = row
                    .into_iter()
                    .map(|(k, v)| (k, mul_r(v, inv, r)))
                    .collect();
                norm_terms.sort_unstable_by_key(|&(k, _)| k);
                let na = mul_r(ca, inv, r);
                let nb = mul_r(cb, inv, r);
                self.pivots.insert(col, (norm_terms, na, nb));
                return None;
            }
        }

        if cb != 0 {
            let inv_b = mod_inv_unc(cb, r)?;
            return Some(mul_r(neg_r(ca, r), inv_b, r));
        }
        None
    }

    /// Back-substitute an upper-triangular full-rank system (with `b = 0` during offline
    /// precomputation) to recover exact discrete logs `log_G(P_i)` for all `i in 0..fb_size`.
    pub fn back_substitute_logs(&self, fb_size: usize) -> Option<Vec<u64>> {
        if self.pivots.len() < fb_size {
            return None;
        }
        let r = self.r;
        let mut logs = vec![0u64; fb_size];
        for col in (0..fb_size).rev() {
            let (p_terms, pa, _pb) = self.pivots.get(&col)?;
            let mut val = *pa;
            for &(v, coef) in p_terms {
                if v != col {
                    val = sub_r(val, mul_r(coef, logs[v], r), r);
                }
            }
            logs[col] = val;
        }
        Some(logs)
    }
}

/// Canonical large-prime key: x-coordinate `(a0, a1, a2)` in `F_{q^3} \ F_q`.
pub type LpKey = (u64, u64, u64);

/// Stored relation for a 1-LP vertex:
/// `s_l * L + sum fb_terms * P_i = a*G + b*Q (mod r)`.
#[derive(Clone, Debug)]
struct LpRow {
    fb_terms: Vec<(usize, u64)>,
    a: u64,
    b: u64,
}

/// 1-LP partial-relation table with strict `|L| <= max_lp` Pure-IC budget
/// and streaming `2`-core promotion (degree-1 leaves never enter the solver;
/// the instant a second hit arrives on `L`, `L` is eliminated to produce a FULL `B`-relation).
pub struct OneLpTable {
    pub r: u64,
    pub max_lp: usize,
    rows: HashMap<LpKey, LpRow>,
    pub lp_collisions: usize,
    pub leaves_pruned: usize,
}

impl OneLpTable {
    pub fn new(r: u64, max_lp: usize) -> Self {
        Self {
            r,
            max_lp,
            rows: HashMap::new(),
            lp_collisions: 0,
            leaves_pruned: 0,
        }
    }

    pub fn len(&self) -> usize {
        self.rows.len()
    }

    /// Insert or collide a 1-LP relation `s_l * L + sum(fb_terms) = a*G + b*Q`.
    /// Normalizes `L` to coefficient `+1`.
    /// If `L` already exists in the table, eliminates `L` and returns `Some((full_terms, full_a, full_b))`.
    pub fn insert_or_collide(
        &mut self,
        lp: LpKey,
        s_l: i8,
        fb_terms: &[(usize, i8)],
        a: u64,
        b: u64,
    ) -> Option<EliminatedRel> {
        let r = self.r;
        let (norm_fb, na, nb) = if s_l >= 0 {
            (
                fb_terms.iter().map(|&(i, s)| (i, sign_to_r(s, r))).collect::<Vec<_>>(),
                a % r,
                b % r,
            )
        } else {
            (
                fb_terms.iter().map(|&(i, s)| (i, sign_to_r(-s, r))).collect::<Vec<_>>(),
                neg_r(a % r, r),
                neg_r(b % r, r),
            )
        };

        if let Some(prev) = self.rows.get(&lp) {
            self.lp_collisions += 1;
            let mut diff: HashMap<usize, u64> = HashMap::new();
            for &(i, v) in &norm_fb {
                let e = diff.entry(i).or_insert(0);
                *e = add_r(*e, v, r);
            }
            for &(i, v) in &prev.fb_terms {
                let e = diff.entry(i).or_insert(0);
                *e = sub_r(*e, v, r);
            }
            let terms: Vec<(usize, u64)> = diff.into_iter().filter(|&(_, v)| v != 0).collect();
            let da = sub_r(na, prev.a, r);
            let db = sub_r(nb, prev.b, r);
            return Some((terms, da, db));
        }

        if self.rows.len() < self.max_lp {
            self.rows.insert(
                lp,
                LpRow {
                    fb_terms: norm_fb,
                    a: na,
                    b: nb,
                },
            );
        }
        None
    }

    /// Resolve a stored `L` directly into `log_G(L)` given solved `fb_logs` (for offline precomp reuse).
    pub fn resolve_log(&self, lp: &LpKey, fb_logs: &[u64]) -> Option<u64> {
        let row = self.rows.get(lp)?;
        let r = self.r;
        let mut l_log = row.a;
        for &(i, coef) in &row.fb_terms {
            l_log = sub_r(l_log, mul_r(coef, fb_logs[i], r), r);
        }
        Some(l_log)
    }

    /// Count remaining degree-1 leaves (for reporting 2-core pruning stats).
    pub fn finish_prune(&mut self) {
        self.leaves_pruned = self.rows.len();
    }
}

/// 2-LP signed gain-graph union-find with potentials over `B union {G, Q}` (mod `r`).
pub struct SignedGainGraph2Lp {
    pub r: u64,
    pub max_lp: usize,
    key_to_id: HashMap<LpKey, usize>,
    parent: Vec<usize>,
    mult: Vec<i8>,
    fb: Vec<Vec<(usize, u64)>>,
    alpha: Vec<u64>,
    beta: Vec<u64>,
    degree: Vec<usize>,
    pub gain_edges: usize,
    pub balanced_cycles: usize,
    pub leaves_pruned: usize,
}

impl SignedGainGraph2Lp {
    pub fn new(r: u64, max_lp: usize) -> Self {
        Self {
            r,
            max_lp,
            key_to_id: HashMap::new(),
            parent: Vec::new(),
            mult: Vec::new(),
            fb: Vec::new(),
            alpha: Vec::new(),
            beta: Vec::new(),
            degree: Vec::new(),
            gain_edges: 0,
            balanced_cycles: 0,
            leaves_pruned: 0,
        }
    }

    fn get_or_insert(&mut self, key: LpKey) -> Option<usize> {
        if let Some(&id) = self.key_to_id.get(&key) {
            return Some(id);
        }
        if self.key_to_id.len() >= self.max_lp {
            return None;
        }
        let id = self.parent.len();
        self.key_to_id.insert(key, id);
        self.parent.push(id);
        self.mult.push(1);
        self.fb.push(Vec::new());
        self.alpha.push(0);
        self.beta.push(0);
        self.degree.push(0);
        Some(id)
    }

    fn merge_fb(
        r: u64,
        lhs: &[(usize, u64)],
        lhs_sign: i8,
        rhs: &[(usize, u64)],
        rhs_sign: i8,
    ) -> Vec<(usize, u64)> {
        let mut map: HashMap<usize, u64> = HashMap::new();
        for &(k, v) in lhs {
            let e = map.entry(k).or_insert(0);
            *e = if lhs_sign >= 0 {
                add_r(*e, v, r)
            } else {
                sub_r(*e, v, r)
            };
        }
        for &(k, v) in rhs {
            let e = map.entry(k).or_insert(0);
            *e = if rhs_sign >= 0 {
                add_r(*e, v, r)
            } else {
                sub_r(*e, v, r)
            };
        }
        map.into_iter().filter(|&(_, v)| v != 0).collect()
    }

    fn find(&mut self, u: usize) -> (usize, i8, Vec<(usize, u64)>, u64, u64) {
        if self.parent[u] == u {
            return (u, 1, Vec::new(), 0, 0);
        }
        let p = self.parent[u];
        let (root, pm, pfb, pa, pb) = self.find(p);
        let um = self.mult[u];
        let new_m = um * pm;
        let new_a = if um == 1 {
            add_r(pa, self.alpha[u], self.r)
        } else {
            add_r(neg_r(pa, self.r), self.alpha[u], self.r)
        };
        let new_b = if um == 1 {
            add_r(pb, self.beta[u], self.r)
        } else {
            add_r(neg_r(pb, self.r), self.beta[u], self.r)
        };
        let new_fb = Self::merge_fb(self.r, &self.fb[u], 1, &pfb, um);
        self.parent[u] = root;
        self.mult[u] = new_m;
        self.fb[u] = new_fb.clone();
        self.alpha[u] = new_a;
        self.beta[u] = new_b;
        (root, new_m, new_fb, new_a, new_b)
    }

    pub fn add_edge(
        &mut self,
        ep1: (LpKey, i8),
        ep2: (LpKey, i8),
        fb_edge: &[(usize, i8)],
        a: u64,
        b: u64,
    ) -> Option<EliminatedRel> {
        let (k1, s1) = ep1;
        let (k2, s2) = ep2;
        let u = self.get_or_insert(k1)?;
        let v = self.get_or_insert(k2)?;
        self.gain_edges += 1;
        self.degree[u] += 1;
        self.degree[v] += 1;
        let r = self.r;

        let (ru, mu, fbu, au, bu) = self.find(u);
        let (rv, mv, fbv, av, bv) = self.find(v);

        let c1 = s1 * mu;
        let c2 = s2 * mv;
        let mut ca = a % r;
        let mut cb = b % r;
        if s1 == 1 {
            ca = sub_r(ca, au, r);
            cb = sub_r(cb, bu, r);
        } else {
            ca = add_r(ca, au, r);
            cb = add_r(cb, bu, r);
        }
        if s2 == 1 {
            ca = sub_r(ca, av, r);
            cb = sub_r(cb, bv, r);
        } else {
            ca = add_r(ca, av, r);
            cb = add_r(cb, bv, r);
        }

        let fb_edge_mod: Vec<(usize, u64)> =
            fb_edge.iter().map(|&(i, s)| (i, sign_to_r(s, r))).collect();
        let fb_uv = Self::merge_fb(r, &fbu, s1, &fbv, s2);
        let fb_total = Self::merge_fb(r, &fb_uv, 1, &fb_edge_mod, 1);

        if ru == rv {
            if c1 + c2 == 0 {
                self.balanced_cycles += 1;
                return Some((fb_total, ca, cb));
            }
            return None;
        }

        let rel_m = -c1 * c2;
        let rel_a = if c1 == 1 { ca } else { neg_r(ca, r) };
        let rel_b = if c1 == 1 { cb } else { neg_r(cb, r) };
        let rel_fb = Self::merge_fb(r, &fb_total, -c1, &[], 1);
        self.parent[ru] = rv;
        self.mult[ru] = rel_m;
        self.fb[ru] = rel_fb;
        self.alpha[ru] = rel_a;
        self.beta[ru] = rel_b;
        None
    }

    pub fn finish_prune(&mut self) {
        self.leaves_pruned = self.degree.iter().filter(|&&d| d <= 1).count();
    }
}
