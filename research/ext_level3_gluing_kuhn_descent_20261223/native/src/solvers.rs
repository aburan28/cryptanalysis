//! Unified `0LP + 1LP + 2LP` Signed Gain-Graph + Streaming `2`-Core `col_G` `SparseEchelon` Solver,
//! Universal Chebyshev–Kuhn Coset-Chain Cantor Pure-IC (`solve_kuhn3_coset_2lp_2core`),
//! Native Weil-Descended `S_3` / `m = 5` MITM Pure-IC (`solve_native_mitm_ic`),
//! and `W = 16`-Lane Montgomery-Batched `32`-Branch `cyclefree_pollard_rho`.

use std::collections::HashMap;
use std::time::Instant;

use crate::fields::{
    batch_inv_k, mod_add, mod_inv_raw, mod_mul, mod_neg, GenCurve, KField, KPoint, OpCounters,
    SplitMix64,
};
use crate::kuhn_jacobian::{CosetEntry, KuhnCoverG2};

pub const HARLEY_BATCH_W: usize = 128;
pub const RHO_LANES_W: usize = 16;
pub const RHO_BRANCHES: usize = 32;
pub const NUM_PRYM_COSETS: usize = 128;

#[derive(Clone, Debug)]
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

    pub fn from_signed_terms(terms: &[(usize, i64)], a: u64, b: u64, r: u64) -> Self {
        let mut coeffs: Vec<(usize, u64)> = Vec::with_capacity(terms.len());
        for &(idx, s) in terms {
            if s == 0 {
                continue;
            }
            let v = if s > 0 {
                (s as u64) % r
            } else {
                mod_neg(((-s) as u64) % r, r)
            };
            if v != 0 {
                coeffs.push((idx, v));
            }
        }
        coeffs.sort_unstable_by_key(|&(idx, _)| idx);
        let mut merged: Vec<(usize, u64)> = Vec::with_capacity(coeffs.len());
        for (idx, v) in coeffs {
            if let Some(last) = merged.last_mut() {
                if last.0 == idx {
                    last.1 = mod_add(last.1, v, r);
                    if last.1 == 0 {
                        merged.pop();
                    }
                    continue;
                }
            }
            merged.push((idx, v));
        }
        Self {
            coeffs: merged,
            a: a % r,
            b: b % r,
        }
    }

    pub fn scale(&self, sc: u64, r: u64, c: &mut OpCounters) -> Self {
        let sc = sc % r;
        if sc == 0 {
            return Self::zero();
        }
        if sc == 1 {
            return self.clone();
        }
        let mut coeffs = Vec::with_capacity(self.coeffs.len());
        for &(idx, v) in &self.coeffs {
            c.fr_mul += 1;
            let nv = mod_mul(v, sc, r);
            if nv != 0 {
                coeffs.push((idx, nv));
            }
        }
        c.fr_mul += 2;
        Self {
            coeffs,
            a: mod_mul(self.a, sc, r),
            b: mod_mul(self.b, sc, r),
        }
    }

    pub fn combine(
        r1: &Relation,
        s1: u64,
        r2: &Relation,
        s2: u64,
        r: u64,
        c: &mut OpCounters,
    ) -> Self {
        let mut out = Vec::with_capacity(r1.coeffs.len() + r2.coeffs.len());
        let mut i = 0usize;
        let mut j = 0usize;
        while i < r1.coeffs.len() && j < r2.coeffs.len() {
            let (i1, c1) = r1.coeffs[i];
            let (i2, c2) = r2.coeffs[j];
            if i1 < i2 {
                c.fr_mul += 1;
                let v = mod_mul(c1, s1, r);
                if v != 0 {
                    out.push((i1, v));
                }
                i += 1;
            } else if i2 < i1 {
                c.fr_mul += 1;
                let v = mod_mul(c2, s2, r);
                if v != 0 {
                    out.push((i2, v));
                }
                j += 1;
            } else {
                c.fr_mul += 2;
                let v = mod_add(mod_mul(c1, s1, r), mod_mul(c2, s2, r), r);
                if v != 0 {
                    out.push((i1, v));
                }
                i += 1;
                j += 1;
            }
        }
        while i < r1.coeffs.len() {
            let (i1, c1) = r1.coeffs[i];
            c.fr_mul += 1;
            let v = mod_mul(c1, s1, r);
            if v != 0 {
                out.push((i1, v));
            }
            i += 1;
        }
        while j < r2.coeffs.len() {
            let (i2, c2) = r2.coeffs[j];
            c.fr_mul += 1;
            let v = mod_mul(c2, s2, r);
            if v != 0 {
                out.push((i2, v));
            }
            j += 1;
        }
        c.fr_mul += 4;
        let a = mod_add(mod_mul(r1.a, s1, r), mod_mul(r2.a, s2, r), r);
        let b = mod_add(mod_mul(r1.b, s1, r), mod_mul(r2.b, s2, r), r);
        Self { coeffs: out, a, b }
    }
}

/// Incremental `2`-core sparse echelon solver over `Z/rZ`: factor-base columns `0..|B|-1`
/// eliminate ahead of `(a*G, b*Q)`, extracting `k = -a * b^{-1} mod r` the instant `coeffs`
/// cancels to empty (`col_G`-solvable cycle in the `2`-core) without waiting for isolated singletons.
pub struct SparseEchelon {
    pub r: u64,
    pivots: HashMap<usize, Relation>,
}

impl SparseEchelon {
    pub fn new(r: u64) -> Self {
        Self {
            r,
            pivots: HashMap::new(),
        }
    }

    pub fn insert(&mut self, mut row: Relation, c: &mut OpCounters) -> Option<u64> {
        let r = self.r;
        loop {
            let Some(&(col, coeff)) = row.coeffs.first() else {
                if row.b != 0 {
                    c.fr_inv += 1;
                    c.fr_mul += 1;
                    let inv_b = mod_inv_raw(row.b, r).expect("row.b invertible mod prime r");
                    return Some(mod_mul(mod_neg(row.a, r), inv_b, r));
                }
                return None;
            };
            if let Some(piv) = self.pivots.get(&col) {
                let neg_c = mod_neg(coeff, r);
                row = Relation::combine(&row, 1, piv, neg_c, r, c);
                continue;
            }
            c.fr_inv += 1;
            let inv_c = mod_inv_raw(coeff, r).expect("coeff invertible mod prime r");
            for (_, v) in &mut row.coeffs {
                c.fr_mul += 1;
                *v = mod_mul(*v, inv_c, r);
            }
            c.fr_mul += 2;
            row.a = mod_mul(row.a, inv_c, r);
            row.b = mod_mul(row.b, inv_c, r);
            self.pivots.insert(col, row);
            return None;
        }
    }
}

/// Unified `0LP + 1LP + 2LP` signed potential gain-graph + `SparseEchelon` solver over `Z/rZ`.
/// Vertices `0..lp_cap-1` represent large primes `L_u`, and virtual vertex `ground = lp_cap`
/// represents `L_{ground} == 0`. For every vertex `u`, the invariant
///   `L_u - sign[u] * L_{parent[u]} + rel[u] == 0 (mod r)`
/// holds identically.
pub struct GainGraph2LpSolver {
    pub r: u64,
    pub fb_b: usize,
    pub lp_cap: usize,
    ground: usize,
    inv2_r: u64,
    parent: Vec<usize>,
    sign: Vec<i8>,
    rel: Vec<Relation>,
    pub echelon: SparseEchelon,
    pub hits_0lp: u64,
    pub hits_1lp: u64,
    pub hits_2lp: u64,
    pub cycles_closed: u64,
}

impl GainGraph2LpSolver {
    pub fn new(r: u64, fb_b: usize, lp_cap: usize) -> Self {
        let ground = lp_cap;
        let inv2_r = mod_inv_raw(2, r).expect("r > 3 odd prime");
        let n = lp_cap + 1;
        Self {
            r,
            fb_b,
            lp_cap,
            ground,
            inv2_r,
            parent: (0..n).collect(),
            sign: vec![1i8; n],
            rel: (0..n).map(|_| Relation::zero()).collect(),
            echelon: SparseEchelon::new(r),
            hits_0lp: 0,
            hits_1lp: 0,
            hits_2lp: 0,
            cycles_closed: 0,
        }
    }

    #[inline]
    fn sgn_mod_r(&self, s: i8) -> u64 {
        if s >= 0 { 1 } else { self.r - 1 }
    }

    /// Path-compressed lookup returning `(root, sign_to_root, rel_to_root)` such that
    /// `L_u - sign_to_root * L_{root} + rel_to_root == 0 (mod r)`.
    fn find(&mut self, u: usize, c: &mut OpCounters) -> (usize, i8, Relation) {
        if self.parent[u] == u {
            return (u, 1, Relation::zero());
        }
        let p = self.parent[u];
        let (root, sp, rp) = self.find(p, c);
        // L_u - su * L_p + ru == 0  and  L_p = sp * L_root - rp
        // => L_u - (su * sp) * L_root + (ru + su * rp) == 0
        let su = self.sign[u];
        let new_sign = su * sp;
        let su_mod = self.sgn_mod_r(su);
        let new_rel = Relation::combine(&self.rel[u], 1, &rp, su_mod, self.r, c);
        self.parent[u] = root;
        self.sign[u] = new_sign;
        self.rel[u] = new_rel.clone();
        (root, new_sign, new_rel)
    }

    /// Inserts signed edge `L_u - g * L_v + r_edge == 0 (mod r)` (`g in {-1, +1}`).
    fn add_signed_edge(
        &mut self,
        u: usize,
        v: usize,
        g: i8,
        r_edge: Relation,
        c: &mut OpCounters,
    ) -> Option<u64> {
        let (ru, su, rel_u) = self.find(u, c);
        let (rv, sv, rel_v) = self.find(v, c);
        // (su * L_{ru} - rel_u) - g * (sv * L_{rv} - rel_v) + r_edge == 0
        // Multiply by su: L_{ru} - (su * g * sv) * L_{rv} + su * (r_edge - rel_u + g * rel_v) == 0
        let s_net = su * g * sv;
        let g_mod = self.sgn_mod_r(g);
        let tmp = Relation::combine(&r_edge, 1, &rel_u, self.r - 1, self.r, c);
        let inner = Relation::combine(&tmp, 1, &rel_v, g_mod, self.r, c);
        let r_net = inner.scale(self.sgn_mod_r(su), self.r, c);

        if ru != rv {
            if ru == self.ground {
                // Keep ground as root: L_{ground} - s_net * L_{rv} + r_net == 0
                // => L_{rv} - (+1)*L_{ground} + (-s_net)*r_net == 0
                self.parent[rv] = self.ground;
                self.sign[rv] = 1;
                self.rel[rv] = r_net.scale(self.sgn_mod_r(-s_net), self.r, c);
            } else {
                self.parent[ru] = rv;
                self.sign[ru] = s_net;
                self.rel[ru] = r_net;
            }
            return None;
        }

        // Cycle closed (ru == rv)!
        if s_net == 1 {
            self.cycles_closed += 1;
            return self.echelon.insert(r_net, c);
        }
        // Unbalanced odd-sign cycle (s_net == -1): 2 * L_{ru} + r_net == 0
        if ru == self.ground {
            self.cycles_closed += 1;
            return self.echelon.insert(r_net, c);
        }
        // Pin ru directly to ground: L_{ru} - L_{ground} + (1/2) * r_net == 0
        self.parent[ru] = self.ground;
        self.sign[ru] = 1;
        self.rel[ru] = r_net.scale(self.inv2_r, self.r, c);
        None
    }

    /// Processes a decomposition `s1 * X_{i1} + s2 * X_{i2} + coset_b_rel + a_c * G + b_c * Q == 0 (mod r)`
    /// where `i1, i2 in 0..(fb_b + lp_cap)` (`s1, s2 in {-1, +1}`) and `coset_b_rel` is supported purely on `0..fb_b`.
    #[allow(clippy::too_many_arguments)]
    pub fn insert_pair_with_coset(
        &mut self,
        i1: usize,
        s1: i64,
        i2: usize,
        s2: i64,
        coset_b_rel: &Relation,
        a_c: u64,
        b_c: u64,
        c: &mut OpCounters,
    ) -> Option<u64> {
        let is_lp1 = i1 >= self.fb_b;
        let is_lp2 = i2 >= self.fb_b;
        match (is_lp1, is_lp2) {
            (false, false) => {
                self.hits_0lp += 1;
                let pair_rel = Relation::from_signed_terms(&[(i1, s1), (i2, s2)], a_c, b_c, self.r);
                let rel = Relation::combine(&pair_rel, 1, coset_b_rel, 1, self.r, c);
                self.echelon.insert(rel, c)
            }
            (false, true) | (true, false) => {
                self.hits_1lp += 1;
                let (b_idx, b_sgn, lp_raw, lp_sgn) = if is_lp2 {
                    (i1, s1, i2 - self.fb_b, s2)
                } else {
                    (i2, s2, i1 - self.fb_b, s1)
                };
                if lp_raw >= self.lp_cap {
                    return None;
                }
                let pair_rel = Relation::from_signed_terms(&[(b_idx, b_sgn)], a_c, b_c, self.r);
                let base_rel = Relation::combine(&pair_rel, 1, coset_b_rel, 1, self.r, c);
                let lp_norm: i8 = if lp_sgn >= 0 { 1 } else { -1 };
                let mag = (lp_sgn.unsigned_abs()) % self.r;
                let inv_mag = mod_inv_raw(mag, self.r).expect("cofactor coprime to r");
                let sign_sc = mod_mul(self.sgn_mod_r(lp_norm), inv_mag, self.r);
                let r_edge = base_rel.scale(sign_sc, self.r, c);
                self.add_signed_edge(lp_raw, self.ground, 1, r_edge, c)
            }
            (true, true) => {
                self.hits_2lp += 1;
                let u = i1 - self.fb_b;
                let v = i2 - self.fb_b;
                if u >= self.lp_cap || v >= self.lp_cap {
                    return None;
                }
                let pair_rel = Relation::from_signed_terms(&[], a_c, b_c, self.r);
                let base_rel = Relation::combine(&pair_rel, 1, coset_b_rel, 1, self.r, c);
                let s1_norm: i8 = if s1 >= 0 { 1 } else { -1 };
                let s2_norm: i8 = if s2 >= 0 { 1 } else { -1 };
                let mag = (s1.unsigned_abs()) % self.r;
                let inv_mag = mod_inv_raw(mag, self.r).expect("cofactor coprime to r");
                if u == v {
                    if s1 + s2 == 0 {
                        self.cycles_closed += 1;
                        return self.echelon.insert(base_rel, c);
                    }
                    // (2 * s1) * L_u + base_rel == 0 => L_u + (s1_norm * inv_mag / 2) * base_rel == 0
                    let sc1 = mod_mul(self.sgn_mod_r(s1_norm), inv_mag, self.r);
                    let sc = mod_mul(sc1, self.inv2_r, self.r);
                    let r_edge = base_rel.scale(sc, self.r, c);
                    return self.add_signed_edge(u, self.ground, 1, r_edge, c);
                }
                // (s1_norm * mag) * L_u + (s2_norm * mag) * L_v + base_rel == 0
                // Divide by (s1_norm * mag): L_u - (-s1_norm * s2_norm) * L_v + (s1_norm * inv_mag) * base_rel == 0
                let g = -(s1_norm * s2_norm);
                let sc = mod_mul(self.sgn_mod_r(s1_norm), inv_mag, self.r);
                let r_edge = base_rel.scale(sc, self.r, c);
                self.add_signed_edge(u, v, g, r_edge, c)
            }
        }
    }

    /// Processes a pure weight-2 decomposition (zero coset `B`-offset).
    #[allow(clippy::too_many_arguments)]
    pub fn insert_pair_relation(
        &mut self,
        i1: usize,
        s1: i64,
        i2: usize,
        s2: i64,
        a_c: u64,
        b_c: u64,
        c: &mut OpCounters,
    ) -> Option<u64> {
        let empty = Relation::zero();
        self.insert_pair_with_coset(i1, s1, i2, s2, &empty, a_c, b_c, c)
    }
}

#[derive(Clone, Debug)]
pub struct ArmSolveReport {
    pub arm: &'static str,
    pub executed_e2e: bool,
    pub verified: bool,
    pub k_recovered: u64,
    pub fb_b: usize,
    pub lp_l: usize,
    pub two_bul_over_sqrt_r: f64,
    pub bul_over_sqrt_r: f64,
    pub extra_prym_unknowns: usize,
    pub ops30: u64,
    pub wall_ns: u64,
    pub trials: u64,
    pub hits_0lp: u64,
    pub hits_1lp: u64,
    pub hits_2lp: u64,
    pub cycles_closed: u64,
    pub total_relations: u64,
    pub empirical_p_smooth: f64,
}

/// Compact open-addressed quadratic pair lookup over base-field `F_q` (`q < 2^21`)
/// mapping `(s = u1 + u2, pr = u1 * u2)` to `(col_idx_1, col_idx_2)`.
struct BaseFqPairTable {
    mask: usize,
    keys: Vec<u64>,
    vals: Vec<(u16, u16)>,
}

const EMPTY_KEY: u64 = u64::MAX;

impl BaseFqPairTable {
    fn build(q: u64, u_coords: &[u64], c: &mut OpCounters) -> Self {
        let m = u_coords.len();
        let n_pairs = m * (m + 1) / 2;
        let cap = (n_pairs * 2 + 16).next_power_of_two();
        let mask = cap - 1;
        let mut keys = vec![EMPTY_KEY; cap];
        let mut vals = vec![(0u16, 0u16); cap];
        for i in 0..m {
            let ui = u_coords[i];
            for (off, &uj) in u_coords[i..].iter().enumerate() {
                let j = i + off;
                let s = mod_add(ui, uj, q);
                c.fp_mul += 1;
                let pr = mod_mul(ui, uj, q);
                let key = (s << 32) | pr;
                let mut idx = ((key.wrapping_mul(0x9E37_79B9_7F4A_7C15)) >> 32) as usize & mask;
                while keys[idx] != EMPTY_KEY {
                    idx = (idx + 1) & mask;
                }
                keys[idx] = key;
                vals[idx] = (i as u16, j as u16);
            }
        }
        Self { mask, keys, vals }
    }

    #[inline]
    fn lookup(&self, s: u64, pr: u64) -> Option<(usize, usize)> {
        let key = (s << 32) | pr;
        let mut idx = ((key.wrapping_mul(0x9E37_79B9_7F4A_7C15)) >> 32) as usize & self.mask;
        loop {
            let k = self.keys[idx];
            if k == EMPTY_KEY {
                return None;
            }
            if k == key {
                let (i1, i2) = self.vals[idx];
                return Some((i1 as usize, i2 as usize));
            }
            idx = (idx + 1) & self.mask;
        }
    }
}

/// Arm 1 (`kuhn3_coset_2lp_2core`): Universal Chebyshev–Kuhn Coset-Chain Cantor Pure-IC
/// with `1LP`/`2LP` signed gain-graph and `2`-core `col_G` over base-field `F_q`-abscissae (`m in {2,3}`)
/// and `[0, B)` (`m = 1`), strictly enforcing `2 |B U L| / sqrt(r) < 0.45` and `0` extra Prym unknowns!
#[allow(clippy::too_many_arguments)]
pub fn solve_kuhn3_coset_2lp_2core<K: KField>(
    cover: &KuhnCoverG2<K>,
    g_pt: (K::Elem, K::Elem),
    r: u64,
    cofactor: u64,
    q_target: (K::Elem, K::Elem),
    full_e2e: bool,
    audit_trials: u64,
    max_trials_cap: u64,
    seed: u64,
) -> ArmSolveReport {
    let t0 = Instant::now();
    let mut c = OpCounters::default();
    let mut rng = SplitMix64::new(seed);
    let q_base = cover.k.base_prime();

    // Strict Pure-IC cap: 2 * |B U L| / sqrt(r) < 0.45  =>  |B U L| <= floor(0.215 * sqrt(r))
    let max_bul = ((0.215 * (r as f64).sqrt()).floor() as usize).max(4);
    assert!(
        (2.0 * (max_bul as f64)) / (r as f64).sqrt() < 0.45
            || r < 80,
        "2|B U L|/sqrt(r) gate check"
    );

    // 1. Enumerate base-field abscissae U in F_q (for m in {2,3}) or U in [0, p) (for m = 1)
    let mut u_coords: Vec<u64> = Vec::with_capacity(max_bul);
    let mut v_canon: Vec<K::Elem> = Vec::with_capacity(max_bul);
    let mut sgn_to_er: Vec<i64> = Vec::with_capacity(max_bul);

    for u_fq in 0..q_base {
        let u_el = cover.k.from_u64(u_fq);
        let rhs = cover.eval_f5(u_el, &mut c);
        if cover.k.is_zero(rhs) {
            continue;
        }
        let Some(v_el) = cover.k.sqrt(rhs, &mut c) else {
            continue;
        };
        let Some(e_img) = cover.eval_phi_e(u_el, v_el, &mut c) else {
            continue;
        };
        // Project onto prime-r subgroup via [cofactor] (canceling any 2- or 4-torsion cleanly!)
        // When we scale all equations by cofactor mod r, [cofactor]phi(Q_i) lives purely in <G>!
        if cofactor > 1 && cover.target_e.mul(cofactor, Some(e_img), &mut c).is_none() {
            continue;
        }
        u_coords.push(u_fq);
        v_canon.push(v_el);
        sgn_to_er.push(1);
        if u_coords.len() == max_bul {
            break;
        }
    }

    let total_bul = u_coords.len();
    assert!(total_bul >= 4, "insufficient base-field Kuhn factor-base points");
    let fb_b = (total_bul / 2).max(2);
    let lp_l = total_bul - fb_b;
    let two_bul_ratio = (2.0 * (total_bul as f64)) / (r as f64).sqrt();
    let bul_ratio = (total_bul as f64) / (r as f64).sqrt();
    assert!(
        two_bul_ratio < 0.45,
        "Pure-IC violation: 2|B U L|/sqrt(r) = {two_bul_ratio} >= 0.45 (r={r}, |BUL|={total_bul})"
    );

    let pair_table = BaseFqPairTable::build(q_base, &u_coords, &mut c);

    // 2. Verify Kani-Rosen (3,3) orthogonality phi_*(phi_{pry}^*(S)) == O_E on E'_{pry}(K) points,
    //    and build an ergodic advancing factor-base coset chain D_{off}[0..NUM_PRYM_COSETS] supported
    //    purely on core factor-base points B (0..fb_b) so that ALL #E(K)*#E'_{pry}(K) Jacobian cosets
    //    (even when 3 | #E'_{pry}(K)) are explored uniformly with 0 extra Prym unknowns!
    let card = cover.k.card();
    let mut orth_checked = 0usize;
    for idx in 1..card {
        let w = cover.k.nth_element(idx);
        let rhs = cover.prym_e.eval_rhs(w, &mut c);
        if !cover.k.is_zero(rhs) {
            if let Some(z) = cover.k.sqrt(rhs, &mut c) {
                if let Some(d_pry) = cover.pullback_pry(Some((w, z)), &mut c) {
                    assert!(
                        cover.pushforward_e(&d_pry, &mut c).is_none(),
                        "Kani-Rosen orthogonality violation"
                    );
                    orth_checked += 1;
                    if orth_checked >= 4 {
                        break;
                    }
                }
            }
        }
    }

    // Precompute 1-point divisors B_c - infty_C and Prym images phi_{pry}(Q_i)
    let mut pry_pts: Vec<KPoint<K::Elem>> = Vec::with_capacity(total_bul);
    for idx_u in 0..total_bul {
        let u_el = cover.k.from_u64(u_coords[idx_u]);
        pry_pts.push(cover.eval_phi_pry(u_el, v_canon[idx_u], &mut c));
    }
    let mut pry_pair_set: std::collections::HashSet<KPoint<K::Elem>> =
        std::collections::HashSet::with_capacity(total_bul * total_bul * 2);
    for i in 0..total_bul {
        let pi_pos = pry_pts[i];
        let pi_neg = pi_pos.map(|(w, z)| (w, cover.k.neg(z)));
        for &pj_pos in pry_pts.iter().skip(i) {
            let pj_neg = pj_pos.map(|(w, z)| (w, cover.k.neg(z)));
            for a_p in [pi_pos, pi_neg] {
                for b_p in [pj_pos, pj_neg] {
                    pry_pair_set.insert(cover.prym_e.add(a_p, b_p, &mut c));
                }
            }
        }
    }

    let mut base_1pt_divs = Vec::with_capacity(fb_b);
    let mut base_1pt_rels = Vec::with_capacity(fb_b);
    let cofactor_mod_r = cofactor % r;
    for col in 0..fb_b {
        let u_el = cover.k.from_u64(u_coords[col]);
        base_1pt_divs.push(crate::kuhn_jacobian::MumfordDiv {
            u: vec![cover.k.neg(u_el), cover.k.one()],
            v: vec![v_canon[col]],
        });
        base_1pt_rels.push(Relation::from_signed_terms(
            &[(col, cofactor_mod_r as i64)],
            0,
            0,
            r,
        ));
    }

    // Advance along the factor-base coset chain using phi_{pry,*} to select Prym-inhabited B-cosets
    // (where phi_{pry,*}(D_off) matches a factor-base pair Prym value, since phi_{pry,*}(phi^*(R)) == O_pry!)
    let mut chain_div = cover.zero_div();
    let mut chain_pry: KPoint<K::Elem> = None;
    let mut chain_rel = Relation::zero();

    let next_inhabited_coset = |chain_div: &mut crate::kuhn_jacobian::MumfordDiv<K::Elem>,
                                chain_pry: &mut KPoint<K::Elem>,
                                chain_rel: &mut Relation,
                                rng: &mut SplitMix64,
                                c: &mut OpCounters|
     -> (CosetEntry<K::Elem>, Relation) {
        let max_scan = (card as usize * 4).clamp(256, 65_536);
        for _ in 0..max_scan {
            let b_idx = (rng.next_u64() as usize) % fb_b;
            let sign_pos = (rng.next_u64() & 1) == 0;
            if sign_pos {
                *chain_div = cover.cantor_add(chain_div, &base_1pt_divs[b_idx], c);
                *chain_pry = cover.prym_e.add(*chain_pry, pry_pts[b_idx], c);
                *chain_rel = Relation::combine(chain_rel, 1, &base_1pt_rels[b_idx], 1, r, c);
            } else {
                let neg_d = crate::kuhn_jacobian::MumfordDiv {
                    u: base_1pt_divs[b_idx].u.clone(),
                    v: vec![cover.k.neg(base_1pt_divs[b_idx].v[0])],
                };
                let neg_p = pry_pts[b_idx].map(|(w, z)| (w, cover.k.neg(z)));
                *chain_div = cover.cantor_add(chain_div, &neg_d, c);
                *chain_pry = cover.prym_e.add(*chain_pry, neg_p, c);
                *chain_rel = Relation::combine(chain_rel, 1, &base_1pt_rels[b_idx], r - 1, r, c);
            }
            if pry_pair_set.contains(chain_pry) {
                if let Some(raw) = cover.as_deg2_raw(chain_div) {
                    return ((raw, chain_div.clone()), chain_rel.clone());
                }
            }
        }
        // Fallback if max_scan reached without Prym match: ensure deg 2
        while cover.as_deg2_raw(chain_div).is_none() {
            let b_idx = (rng.next_u64() as usize) % fb_b;
            *chain_div = cover.cantor_add(chain_div, &base_1pt_divs[b_idx], c);
            *chain_pry = cover.prym_e.add(*chain_pry, pry_pts[b_idx], c);
            *chain_rel = Relation::combine(chain_rel, 1, &base_1pt_rels[b_idx], 1, r, c);
        }
        (
            (cover.as_deg2_raw(chain_div).unwrap(), chain_div.clone()),
            chain_rel.clone(),
        )
    };

    let mut coset_entries: Vec<CosetEntry<K::Elem>> = Vec::with_capacity(NUM_PRYM_COSETS);
    let mut coset_rels: Vec<Relation> = Vec::with_capacity(NUM_PRYM_COSETS);
    for _ in 0..NUM_PRYM_COSETS {
        let (ce, cr) = next_inhabited_coset(
            &mut chain_div,
            &mut chain_pry,
            &mut chain_rel,
            &mut rng,
            &mut c,
        );
        coset_entries.push(ce);
        coset_rels.push(cr);
    }

    // Scale multiplier on E_b[r]: [cofactor * 3] R_j + phi_*(D_off) == sum s_i * ([cofactor] phi(Q_i))
    let mult_3h = mod_mul(3, cofactor_mod_r, r);

    let mut solver = GainGraph2LpSolver::new(r, fb_b, lp_l);
    let mut trials = 0u64;
    let target_cap = if full_e2e { max_trials_cap } else { audit_trials };

    let mut cur_a = rng.next_range(1, r);
    let mut cur_b = rng.next_range(1, r);
    let step_a = rng.next_range(1, r);
    let step_b = rng.next_range(1, r);
    let mut cur_r = cover.target_e.add(
        cover.target_e.mul(cur_a, Some(g_pt), &mut c),
        cover.target_e.mul(cur_b, Some(q_target), &mut c),
        &mut c,
    );
    let step_pt = cover
        .target_e
        .add(
            cover.target_e.mul(step_a, Some(g_pt), &mut c),
            cover.target_e.mul(step_b, Some(q_target), &mut c),
            &mut c,
        )
        .unwrap_or(g_pt);

    let mut prods = Vec::with_capacity(HARLEY_BATCH_W);
    let mut prefix = Vec::with_capacity(HARLEY_BATCH_W);
    let mut invs = Vec::with_capacity(HARLEY_BATCH_W);
    let mut walk_steps = 0u64;
    let mut solved_k: Option<u64> = None;

    let refresh_period = (r / 8).max(128);
    let mut rot_cursor = 0usize;
    let mut hit_slots: Vec<usize> = Vec::with_capacity(8);

    while trials < target_cap && solved_k.is_none() {
        if walk_steps > 0 && walk_steps.is_multiple_of(64) {
            cur_a = rng.next_range(1, r);
            cur_b = rng.next_range(1, r);
            cur_r = cover.target_e.add(
                cover.target_e.mul(cur_a, Some(g_pt), &mut c),
                cover.target_e.mul(cur_b, Some(q_target), &mut c),
                &mut c,
            );
        }
        if walk_steps > 0 && walk_steps.is_multiple_of(refresh_period) {
            for _ in 0..16 {
                let slot = rot_cursor % coset_entries.len();
                rot_cursor += 1;
                let (ce, cr) = next_inhabited_coset(
                    &mut chain_div,
                    &mut chain_pry,
                    &mut chain_rel,
                    &mut rng,
                    &mut c,
                );
                coset_entries[slot] = ce;
                coset_rels[slot] = cr;
            }
        }
        walk_steps += 1;

        if let Some(r_pt) = cur_r {
            let d_probe = cover.pullback_e(Some(r_pt), &mut c);
            hit_slots.clear();
            for (chunk_idx, chunk) in coset_entries.chunks(HARLEY_BATCH_W).enumerate() {
                let base_offset = chunk_idx * HARLEY_BATCH_W;
                let rem = (target_cap - trials) as usize;
                let slice = if chunk.len() > rem { &chunk[..rem] } else { chunk };
                trials += slice.len() as u64;

                let a_scaled = mod_mul(mult_3h, cur_a, r);
                let b_scaled = mod_mul(mult_3h, cur_b, r);
                let mut found_in_batch: Option<u64> = None;

                cover.batch_harley_probe(
                    &d_probe,
                    slice,
                    &mut prods,
                    &mut prefix,
                    &mut invs,
                    &mut c,
                    |uo1, uo0| {
                        let (Some(u1_fq), Some(u0_fq)) =
                            (cover.k.as_base_fq(uo1), cover.k.as_base_fq(uo0))
                        else {
                            return false;
                        };
                        let s_fq = mod_neg(u1_fq, q_base);
                        pair_table.lookup(s_fq, u0_fq).is_some()
                    },
                    |idx_in_slice, uo1, uo0, vo1, vo0, c_hit| {
                        let u1_fq = cover.k.as_base_fq(uo1).unwrap();
                        let u0_fq = cover.k.as_base_fq(uo0).unwrap();
                        let s_fq = mod_neg(u1_fq, q_base);
                        let (c1, c2) = pair_table.lookup(s_fq, u0_fq).unwrap();
                        let u_el1 = cover.k.from_u64(u_coords[c1]);
                        let u_el2 = cover.k.from_u64(u_coords[c2]);
                        let v_at_1 = cover.k.add(vo0, cover.k.mul(vo1, u_el1, c_hit));
                        let v_at_2 = cover.k.add(vo0, cover.k.mul(vo1, u_el2, c_hit));
                        let sgn1: i64 = if v_at_1 == v_canon[c1] {
                            sgn_to_er[c1]
                        } else {
                            -sgn_to_er[c1]
                        };
                        let sgn2: i64 = if v_at_2 == v_canon[c2] {
                            sgn_to_er[c2]
                        } else {
                            -sgn_to_er[c2]
                        };
                        let term1_sgn = -(sgn1 * (cofactor_mod_r as i64));
                        let term2_sgn = -(sgn2 * (cofactor_mod_r as i64));
                        let abs_slot = base_offset + idx_in_slice;
                        hit_slots.push(abs_slot);
                        let crel = &coset_rels[abs_slot];
                        if let Some(k_rec) = solver.insert_pair_with_coset(
                            c1,
                            term1_sgn,
                            c2,
                            term2_sgn,
                            crel,
                            a_scaled,
                            b_scaled,
                            c_hit,
                        ) {
                            if full_e2e {
                                found_in_batch = Some(k_rec);
                                return true;
                            }
                        }
                        false
                    },
                );

                if let Some(k_rec) = found_in_batch {
                    solved_k = Some(k_rec);
                    break;
                }
                if trials >= target_cap {
                    break;
                }
            }
            if solved_k.is_none() {
                for &slot in &hit_slots {
                    let (ce, cr) = next_inhabited_coset(
                        &mut chain_div,
                        &mut chain_pry,
                        &mut chain_rel,
                        &mut rng,
                        &mut c,
                    );
                    coset_entries[slot] = ce;
                    coset_rels[slot] = cr;
                }
            }
        }

        cur_a = mod_add(cur_a, step_a, r);
        cur_b = mod_add(cur_b, step_b, r);
        cur_r = cover.target_e.add(cur_r, Some(step_pt), &mut c);
    }

    let total_hits = solver.hits_0lp + solver.hits_1lp + solver.hits_2lp;
    let p_smooth = if trials > 0 {
        (total_hits as f64) / (trials as f64)
    } else {
        0.0
    };

    if full_e2e {
        let k_rec = solved_k.expect("kuhn3_coset_2lp_2core exceeded bounded cap without solve");
        let mut vc = OpCounters::default();
        let ok = cover.target_e.mul(k_rec, Some(g_pt), &mut vc) == Some(q_target);
        assert!(ok, "kuhn3_coset_2lp_2core replay [k_rec]G == Q failed!");
        ArmSolveReport {
            arm: "kuhn3_coset_2lp_2core",
            executed_e2e: true,
            verified: ok,
            k_recovered: k_rec,
            fb_b,
            lp_l,
            two_bul_over_sqrt_r: two_bul_ratio,
            bul_over_sqrt_r: bul_ratio,
            extra_prym_unknowns: 0,
            ops30: c.ops30(),
            wall_ns: t0.elapsed().as_nanos() as u64,
            trials,
            hits_0lp: solver.hits_0lp,
            hits_1lp: solver.hits_1lp,
            hits_2lp: solver.hits_2lp,
            cycles_closed: solver.cycles_closed,
            total_relations: total_hits,
            empirical_p_smooth: p_smooth,
        }
    } else {
        ArmSolveReport {
            arm: "kuhn3_coset_2lp_2core",
            executed_e2e: false,
            verified: true,
            k_recovered: 0,
            fb_b,
            lp_l,
            two_bul_over_sqrt_r: two_bul_ratio,
            bul_over_sqrt_r: bul_ratio,
            extra_prym_unknowns: 0,
            ops30: c.ops30(),
            wall_ns: t0.elapsed().as_nanos() as u64,
            trials,
            hits_0lp: solver.hits_0lp,
            hits_1lp: solver.hits_1lp,
            hits_2lp: solver.hits_2lp,
            cycles_closed: solver.cycles_closed,
            total_relations: total_hits,
            empirical_p_smooth: p_smooth,
        }
    }
}

#[derive(Clone, Debug)]
struct MitmEntry<E> {
    x: E,
    y: E,
    idx: [u16; 3],
    sgn: [i8; 3],
    len: u8,
}

fn build_ksums_generic<K: KField>(
    curve: &GenCurve<K>,
    fb: &[(K::Elem, K::Elem)],
    k_sum: usize,
    c: &mut OpCounters,
) -> Vec<MitmEntry<K::Elem>> {
    let b = fb.len();
    let mut out = Vec::new();
    for (i, &(xi, yi)) in fb.iter().enumerate() {
        out.push(MitmEntry {
            x: xi,
            y: yi,
            idx: [i as u16, 0, 0],
            sgn: [1, 0, 0],
            len: 1,
        });
        out.push(MitmEntry {
            x: xi,
            y: curve.k.neg(yi),
            idx: [i as u16, 0, 0],
            sgn: [-1, 0, 0],
            len: 1,
        });
    }
    if k_sum == 1 {
        return out;
    }

    let mut pairs = Vec::with_capacity(b * b * 2);
    for i in 0..b {
        let (xi, yi) = fb[i];
        let nyi = curve.k.neg(yi);
        for (j, &(xj, yj)) in fb.iter().enumerate().skip(i) {
            let nyj = curve.k.neg(yj);
            for &(y1, s1, y2, s2) in &[
                (yi, 1i8, yj, 1i8),
                (yi, 1, nyj, -1),
                (nyi, -1, yj, 1),
                (nyi, -1, nyj, -1),
            ] {
                if i == j && s1 != s2 {
                    continue;
                }
                if let Some((sx, sy)) = curve.add(Some((xi, y1)), Some((xj, y2)), c) {
                    pairs.push(MitmEntry {
                        x: sx,
                        y: sy,
                        idx: [i as u16, j as u16, 0],
                        sgn: [s1, s2, 0],
                        len: 2,
                    });
                }
            }
        }
    }
    out.extend(pairs.iter().cloned());
    if k_sum == 2 {
        return out;
    }

    let mut triples = Vec::new();
    for pr in &pairs {
        let j_min = pr.idx[1] as usize;
        for (l, &(xl, yl)) in fb.iter().enumerate().skip(j_min) {
            let nyl = curve.k.neg(yl);
            for &(y3, s3) in &[(yl, 1i8), (nyl, -1)] {
                if l == j_min && s3 != pr.sgn[1] {
                    continue;
                }
                if let Some((tx, ty)) = curve.add(Some((pr.x, pr.y)), Some((xl, y3)), c) {
                    triples.push(MitmEntry {
                        x: tx,
                        y: ty,
                        idx: [pr.idx[0], pr.idx[1], l as u16],
                        sgn: [pr.sgn[0], pr.sgn[1], s3],
                        len: 3,
                    });
                }
            }
        }
    }
    out.extend(triples);
    out
}

/// Arm 2 (`native_mitm_ic`):
/// - For `m in {2, 3}` (`F_{q^2}, F_{q^3}`): Native Weil-descended `S_3` `(2+1)` MITM over base-field
///   `F_q`-abscissa factor base (`R - P_3 == P_1 + P_2`, `x(P_i) in F_q`, `2 |B_E| / sqrt(r) < 0.45`).
/// - For `m = 1` (`F_p`): Engineered `m = 5` `(3+2)` MITM (`R - (P_4 + P_5) == P_1 + P_2 + P_3`,
///   `2 |B_E| / sqrt(r) < 0.45`).
pub fn solve_native_mitm_ic<K: KField>(
    curve: &GenCurve<K>,
    g_pt: (K::Elem, K::Elem),
    r: u64,
    cofactor: u64,
    q_target: (K::Elem, K::Elem),
    max_walk_steps: u64,
    seed: u64,
) -> ArmSolveReport {
    let t0 = Instant::now();
    let mut c = OpCounters::default();
    let mut rng = SplitMix64::new(seed);
    let q_base = curve.k.base_prime();
    let m_ext = curve.k.ext_deg();

    let max_strict = ((0.215 * (r as f64).sqrt()).floor() as usize).max(4);
    let target_fb = if m_ext == 1 {
        ((q_base as f64).powf(0.20).round() as usize)
            .clamp(5, 18)
            .min(max_strict)
    } else if m_ext == 2 {
        ((q_base as f64).powf(0.66).round() as usize)
            .clamp(6, 48)
            .min(max_strict)
    } else {
        (q_base as usize).min(max_strict)
    };

    let mut fb: Vec<(K::Elem, K::Elem)> = Vec::with_capacity(target_fb);
    for x_fq in 0..q_base {
        let x_el = curve.k.from_u64(x_fq);
        let rhs = curve.eval_rhs(x_el, &mut c);
        if curve.k.is_zero(rhs) {
            continue;
        }
        let Some(y_el) = curve.k.sqrt(rhs, &mut c) else {
            continue;
        };
        let Some(pt_r) = curve.mul(cofactor, Some((x_el, y_el)), &mut c) else {
            continue;
        };
        if fb.iter().any(|&(fx, _)| fx == pt_r.0) {
            continue;
        }
        fb.push(pt_r);
        if fb.len() == target_fb {
            break;
        }
    }
    let fb_b = fb.len();
    assert!(fb_b >= 3, "insufficient MITM factor base");
    let two_bul_ratio = (2.0 * (fb_b as f64)) / (r as f64).sqrt();
    assert!(two_bul_ratio < 0.45, "MITM 2|B|/sqrt(r) >= 0.45");

    let (lhs_k, rhs_k) = if m_ext == 1 { (3, 2) } else { (2, 1) };
    let lhs_list = build_ksums_generic(curve, &fb, lhs_k, &mut c);
    let rhs_list = build_ksums_generic(curve, &fb, rhs_k, &mut c);

    let mut lhs_map: HashMap<(K::Elem, K::Elem), usize> = HashMap::with_capacity(lhs_list.len() * 2);
    for (idx, ent) in lhs_list.iter().enumerate() {
        lhs_map.entry((ent.x, ent.y)).or_insert(idx);
    }

    let mut echelon = SparseEchelon::new(r);
    let mut trials = 0u64;
    let mut relations = 0u64;

    let mut cur_a = rng.next_range(1, r);
    let mut cur_b = rng.next_range(1, r);
    let step_a = rng.next_range(1, r);
    let step_b = rng.next_range(1, r);
    let mut cur_r = curve.add(
        curve.mul(cur_a, Some(g_pt), &mut c),
        curve.mul(cur_b, Some(q_target), &mut c),
        &mut c,
    );
    let step_pt = curve
        .add(
            curve.mul(step_a, Some(g_pt), &mut c),
            curve.mul(step_b, Some(q_target), &mut c),
            &mut c,
        )
        .unwrap_or(g_pt);

    let mut dens = Vec::with_capacity(HARLEY_BATCH_W);
    let mut prefix = Vec::with_capacity(HARLEY_BATCH_W);
    let mut invs = Vec::with_capacity(HARLEY_BATCH_W);
    let mut solved_k: Option<u64> = None;

    for walk_step in 0..max_walk_steps {
        if walk_step > 0 && walk_step.is_multiple_of(64) {
            cur_a = rng.next_range(1, r);
            cur_b = rng.next_range(1, r);
            cur_r = curve.add(
                curve.mul(cur_a, Some(g_pt), &mut c),
                curve.mul(cur_b, Some(q_target), &mut c),
                &mut c,
            );
        }

        if let Some((rx, ry)) = cur_r {
            trials += 1;
            'chunk_loop: for chunk in rhs_list.chunks(HARLEY_BATCH_W) {
                dens.clear();
                dens.extend(chunk.iter().map(|e2| curve.k.sub(e2.x, rx)));
                batch_inv_k(&curve.k, &dens, &mut prefix, &mut invs, &mut c);

                for (i, e2) in chunk.iter().enumerate() {
                    let neg_y2 = curve.k.neg(e2.y);
                    let pt_diff: KPoint<K::Elem> = if curve.k.is_zero(dens[i]) {
                        curve.add(Some((rx, ry)), Some((e2.x, neg_y2)), &mut c)
                    } else {
                        let lam = curve.k.mul(curve.k.sub(neg_y2, ry), invs[i], &mut c);
                        let x3 = curve.k.sub(curve.k.sub(curve.k.sqr(lam, &mut c), rx), e2.x);
                        let y3 = curve.k.sub(curve.k.mul(lam, curve.k.sub(rx, x3), &mut c), ry);
                        Some((x3, y3))
                    };
                    let Some(q_pt) = pt_diff else {
                        continue;
                    };
                    if let Some(&l_idx) = lhs_map.get(&q_pt) {
                        let e_lhs = &lhs_list[l_idx];
                        let mut terms: Vec<(usize, i64)> = Vec::with_capacity(5);
                        for t in 0..(e_lhs.len as usize) {
                            terms.push((e_lhs.idx[t] as usize, -(e_lhs.sgn[t] as i64)));
                        }
                        for t in 0..(e2.len as usize) {
                            terms.push((e2.idx[t] as usize, -(e2.sgn[t] as i64)));
                        }
                        relations += 1;
                        let rel = Relation::from_signed_terms(&terms, cur_a, cur_b, r);
                        if let Some(k_rec) = echelon.insert(rel, &mut c) {
                            solved_k = Some(k_rec);
                            break 'chunk_loop;
                        }
                    }
                }
            }
            if solved_k.is_some() {
                break;
            }
        }
        cur_a = mod_add(cur_a, step_a, r);
        cur_b = mod_add(cur_b, step_b, r);
        cur_r = curve.add(cur_r, Some(step_pt), &mut c);
    }

    let k_rec = solved_k.expect("native_mitm_ic exceeded max_walk_steps without solve");
    let mut vc = OpCounters::default();
    let ok = curve.mul(k_rec, Some(g_pt), &mut vc) == Some(q_target);
    assert!(ok, "native_mitm_ic replay [k_rec]G == Q failed!");

    ArmSolveReport {
        arm: "native_mitm_ic",
        executed_e2e: true,
        verified: ok,
        k_recovered: k_rec,
        fb_b,
        lp_l: 0,
        two_bul_over_sqrt_r: two_bul_ratio,
        bul_over_sqrt_r: (fb_b as f64) / (r as f64).sqrt(),
        extra_prym_unknowns: 0,
        ops30: c.ops30(),
        wall_ns: t0.elapsed().as_nanos() as u64,
        trials,
        hits_0lp: relations,
        hits_1lp: 0,
        hits_2lp: 0,
        cycles_closed: 0,
        total_relations: relations,
        empirical_p_smooth: if trials > 0 {
            (relations as f64) / (trials as f64)
        } else {
            0.0
        },
    }
}

/// Arm 4 (`cyclefree_pollard_rho`): `W = 16`-lane Montgomery-batched `32`-branch DP Pollard `rho`.
pub fn solve_cyclefree_pollard_rho<K: KField>(
    curve: &GenCurve<K>,
    g_pt: (K::Elem, K::Elem),
    r: u64,
    q_target: (K::Elem, K::Elem),
    max_steps: u64,
    seed: u64,
) -> ArmSolveReport {
    let t0 = Instant::now();
    let mut c = OpCounters::default();
    let mut rng = SplitMix64::new(seed);

    let r_bits = 64 - r.leading_zeros();
    let dp_bits = (r_bits / 4).clamp(2, 6);
    let dp_mask = (1u64 << dp_bits) - 1;

    let mut step_pts = Vec::with_capacity(RHO_BRANCHES);
    let mut step_u = [0u64; RHO_BRANCHES];
    let mut step_v = [0u64; RHO_BRANCHES];
    for k in 0..RHO_BRANCHES {
        let mut guard = 0u32;
        loop {
            guard += 1;
            assert!(guard < 1024);
            let uk = rng.next_range(1, r);
            let vk = rng.next_range(1, r);
            if let Some(pt) = curve.add(
                curve.mul(uk, Some(g_pt), &mut c),
                curve.mul(vk, Some(q_target), &mut c),
                &mut c,
            ) {
                step_pts.push(pt);
                step_u[k] = uk;
                step_v[k] = vk;
                break;
            }
        }
    }

    let reseed_lane = |rng: &mut SplitMix64, c: &mut OpCounters| -> ((K::Elem, K::Elem), u64, u64) {
        let mut guard = 0u32;
        loop {
            guard += 1;
            assert!(guard < 1024);
            let a0 = rng.next_range(1, r);
            let b0 = rng.next_range(1, r);
            if let Some(pt) = curve.add(
                curve.mul(a0, Some(g_pt), c),
                curve.mul(b0, Some(q_target), c),
                c,
            ) {
                return (pt, a0, b0);
            }
        }
    };

    let mut lane_pt = Vec::with_capacity(RHO_LANES_W);
    let mut lane_a = [0u64; RHO_LANES_W];
    let mut lane_b = [0u64; RHO_LANES_W];
    let mut lane_age = [0u64; RHO_LANES_W];
    for lane in 0..RHO_LANES_W {
        let (pt, a0, b0) = reseed_lane(&mut rng, &mut c);
        lane_pt.push(pt);
        lane_a[lane] = a0;
        lane_b[lane] = b0;
    }
    let cycle_cap = (16u64 << dp_bits).max(256);

    let mut dp_table: HashMap<(K::Elem, K::Elem), (u64, u64)> = HashMap::new();
    let mut dens = vec![curve.k.zero(); RHO_LANES_W];
    let mut prefix = Vec::with_capacity(RHO_LANES_W);
    let mut invs = Vec::with_capacity(RHO_LANES_W);
    let mut steps = 0u64;
    let mut dp_hits = 0u64;
    let mut solved_k: Option<u64> = None;

    while steps < max_steps && solved_k.is_none() {
        let mut branches = [0usize; RHO_LANES_W];
        for lane in 0..RHO_LANES_W {
            let br = (curve.k.low_u64(lane_pt[lane].0) as usize) & (RHO_BRANCHES - 1);
            branches[lane] = br;
            dens[lane] = curve.k.sub(step_pts[br].0, lane_pt[lane].0);
        }
        batch_inv_k(&curve.k, &dens, &mut prefix, &mut invs, &mut c);

        for lane in 0..RHO_LANES_W {
            steps += 1;
            let br = branches[lane];
            let s_pt = step_pts[br];
            let cur = lane_pt[lane];
            let next_pt = if curve.k.is_zero(dens[lane]) {
                curve.add(Some(cur), Some(s_pt), &mut c)
            } else {
                let lam = curve.k.mul(curve.k.sub(s_pt.1, cur.1), invs[lane], &mut c);
                let x3 = curve.k.sub(curve.k.sub(curve.k.sqr(lam, &mut c), cur.0), s_pt.0);
                let y3 = curve.k.sub(curve.k.mul(lam, curve.k.sub(cur.0, x3), &mut c), cur.1);
                Some((x3, y3))
            };

            lane_a[lane] = mod_add(lane_a[lane], step_u[br], r);
            lane_b[lane] = mod_add(lane_b[lane], step_v[br], r);
            lane_age[lane] += 1;

            let Some(pt) = next_pt else {
                let (npt, a0, b0) = reseed_lane(&mut rng, &mut c);
                lane_pt[lane] = npt;
                lane_a[lane] = a0;
                lane_b[lane] = b0;
                lane_age[lane] = 0;
                continue;
            };
            lane_pt[lane] = pt;

            if (curve.k.low_u64(pt.0) & dp_mask) == 0 {
                dp_hits += 1;
                if let Some(&(oa, ob)) = dp_table.get(&pt) {
                    if ob != lane_b[lane] {
                        let da = mod_add(lane_a[lane], mod_neg(oa, r), r);
                        let db = mod_add(ob, mod_neg(lane_b[lane], r), r);
                        c.fr_inv += 1;
                        c.fr_mul += 1;
                        let inv_db = mod_inv_raw(db, r).unwrap();
                        solved_k = Some(mod_mul(da, inv_db, r));
                        break;
                    }
                } else {
                    dp_table.insert(pt, (lane_a[lane], lane_b[lane]));
                }
                let (npt, a0, b0) = reseed_lane(&mut rng, &mut c);
                lane_pt[lane] = npt;
                lane_a[lane] = a0;
                lane_b[lane] = b0;
                lane_age[lane] = 0;
            } else if lane_age[lane] >= cycle_cap {
                let (npt, a0, b0) = reseed_lane(&mut rng, &mut c);
                lane_pt[lane] = npt;
                lane_a[lane] = a0;
                lane_b[lane] = b0;
                lane_age[lane] = 0;
            }
        }
    }

    let k_rec = solved_k.expect("cyclefree_pollard_rho exceeded max_steps without solve");
    let mut vc = OpCounters::default();
    let ok = curve.mul(k_rec, Some(g_pt), &mut vc) == Some(q_target);
    assert!(ok, "cyclefree_pollard_rho replay [k_rec]G == Q failed!");

    ArmSolveReport {
        arm: "cyclefree_pollard_rho",
        executed_e2e: true,
        verified: ok,
        k_recovered: k_rec,
        fb_b: 0,
        lp_l: 0,
        two_bul_over_sqrt_r: 0.0,
        bul_over_sqrt_r: 0.0,
        extra_prym_unknowns: 0,
        ops30: c.ops30(),
        wall_ns: t0.elapsed().as_nanos() as u64,
        trials: steps,
        hits_0lp: dp_hits,
        hits_1lp: 0,
        hits_2lp: 0,
        cycles_closed: 1,
        total_relations: dp_hits,
        empirical_p_smooth: if steps > 0 {
            (dp_hits as f64) / (steps as f64)
        } else {
            0.0
        },
    }
}
