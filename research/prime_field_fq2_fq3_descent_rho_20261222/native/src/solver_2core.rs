//! Exact `2`-core `col_G`-pivot extractors over `Z/rZ`:
//! 1. `SignedGraphSolver` (union-find with potentials mod `r`) for 2-sparse relations
//!    `a*G + b*Q = s1*P1 + s2*P2` (Arm 1: `F_{q^2}`).
//! 2. `SparseLinSolver` (2-core peel + streaming Gaussian elimination with `col_G`-pivot)
//!    for 2- or 3-sparse relations `a*G + b*Q = sum_i s_i*P_i` (Arm 2: `F_{q^3}`).

use crate::fp::mod_inv_unc;
use std::collections::HashMap;

#[inline]
fn add_r(a: u64, b: u64, r: u64) -> u64 {
    let s = a as u128 + b as u128;
    (s % r as u128) as u64
}

#[inline]
fn sub_r(a: u64, b: u64, r: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + r - b
    }
}

#[inline]
fn neg_r(a: u64, r: u64) -> u64 {
    if a == 0 { 0 } else { r - a }
}

#[inline]
fn mul_r(a: u64, b: u64, r: u64) -> u64 {
    ((a as u128 * b as u128) % r as u128) as u64
}

#[inline]
fn sign_to_r(s: i8, r: u64) -> u64 {
    if s >= 0 {
        (s as u64) % r
    } else {
        neg_r(((-s) as u64) % r, r)
    }
}

/// Exact signed-graph `2`-core / cycle-closing extractor for 2-sparse relations:
/// `a*G + b*Q = s1*P_u + s2*P_v` (with `s1, s2 in {-1, +1}`).
/// Maintains each vertex `u` as a linear combination of its component root `root`:
/// `P_u = mult[u]*P_root + (alpha[u]*G + beta[u]*Q)` where `mult[u] in {+1, -1} (mod r)`.
/// The instant a relation closes a cycle with non-zero `Q`-coefficient mod `r`,
/// returns `Some(x_recovered)` such that `[x_recovered]G == Q`.
type PivotEntry = (Vec<(usize, u64)>, u64, u64);

pub struct SignedGraphSolver {
    pub r: u64,
    parent: Vec<usize>,
    /// `P_u = mult[u] * P_{parent[u]} + alpha[u]*G + beta[u]*Q`
    mult: Vec<i8>,
    alpha: Vec<u64>,
    beta: Vec<u64>,
    pub relations: usize,
}

impl SignedGraphSolver {
    pub fn new(n_verts: usize, r: u64) -> Self {
        Self {
            r,
            parent: (0..n_verts).collect(),
            mult: vec![1; n_verts],
            alpha: vec![0; n_verts],
            beta: vec![0; n_verts],
            relations: 0,
        }
    }

    /// Returns `(root, m, a, b)` such that `P_u = m*P_root + a*G + b*Q`.
    fn find(&mut self, u: usize) -> (usize, i8, u64, u64) {
        if self.parent[u] == u {
            return (u, 1, 0, 0);
        }
        let p = self.parent[u];
        let (root, pm, pa, pb) = self.find(p);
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
        self.parent[u] = root;
        self.mult[u] = new_m;
        self.alpha[u] = new_a;
        self.beta[u] = new_b;
        (root, new_m, new_a, new_b)
    }

    /// Add relation `a*G + b*Q = s1*P_u + s2*P_v`.
    /// Returns `Some(x_secret)` immediately if this relation closes a non-trivial cycle!
    pub fn add_relation(&mut self, a: u64, b: u64, u: usize, s1: i8, v: usize, s2: i8) -> Option<u64> {
        self.relations += 1;
        let r = self.r;
        let (ru, mu, au, bu) = self.find(u);
        let (rv, mv, av, bv) = self.find(v);
        // s1*(mu*P_ru + au*G + bu*Q) + s2*(mv*P_rv + av*G + bv*Q) = a*G + b*Q
        // => (s1*mu)*P_ru + (s2*mv)*P_rv = ca*G + cb*Q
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

        if ru == rv {
            let coef_p = c1 + c2;
            if coef_p == 0 {
                // 0 = ca*G + cb*Q
                if cb != 0 {
                    let inv_b = mod_inv_unc(cb, r)?;
                    return Some(mul_r(neg_r(ca, r), inv_b, r));
                }
            }
            // Note: if coef_p == +-2, it gives P_ru = +-1/2*(ca*G + cb*Q), which we can record
            // via a virtual "KNOWN" root node if desired, or simply ignore/use as a self-loop.
            return None;
        }

        // Union: express P_ru in terms of P_rv:
        // c1*P_ru + c2*P_rv = ca*G + cb*Q
        // P_ru = (-c1*c2)*P_rv + (c1*ca)*G + (c1*cb)*Q
        let rel_m = -c1 * c2;
        let rel_a = if c1 == 1 { ca } else { neg_r(ca, r) };
        let rel_b = if c1 == 1 { cb } else { neg_r(cb, r) };
        self.parent[ru] = rv;
        self.mult[ru] = rel_m;
        self.alpha[ru] = rel_a;
        self.beta[ru] = rel_b;
        None
    }
}

/// Exact streaming sparse linear solver over `Z/rZ` for general `k`-sparse relations:
/// `sum_i coeff_i * P_{v_i} = a*G + b*Q (mod r)`.
/// Maintains upper-triangular echelon form indexed by pivot vertex.
/// The instant a row reduces to `0 = a*G + b*Q` with `b != 0 (mod r)`, returns `Some(x_secret)`.
pub struct SparseLinSolver {
    pub r: u64,
    /// `pivots[col] = (sparse coeffs with col -> 1, a, b)`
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

    pub fn add_relation(&mut self, terms: &[(usize, i8)], a: u64, b: u64) -> Option<u64> {
        self.relations += 1;
        let r = self.r;
        let mut row: HashMap<usize, u64> = HashMap::new();
        for &(v, s) in terms {
            let val = sign_to_r(s, r);
            let entry = row.entry(v).or_insert(0);
            *entry = add_r(*entry, val, r);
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

        // All factor-base columns eliminated: 0 = ca*G + cb*Q
        if cb != 0 {
            let inv_b = mod_inv_unc(cb, r)?;
            return Some(mul_r(neg_r(ca, r), inv_b, r));
        }
        None
    }
}
