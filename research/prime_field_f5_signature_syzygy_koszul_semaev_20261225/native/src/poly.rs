//! Exact multivariate polynomial ring F_p[x_0, ..., x_{m-1}] (m <= 4),
//! Buchberger vs Faugere F5 signature-based Groebner basis solver (POT signatures,
//! F5 syzygy criterion, Rewritten criterion, singular top-reduction handling),
//! exact Macaulay matrix degree-by-degree rank & Hilbert function HF(d),
//! Froberg-Bardet semi-regular series oracle, and 0-dimensional root extraction.

use std::cmp::Ordering;
use std::collections::{BTreeMap, HashMap};

use crate::field::{add_mod, inv_mod, mul_mod, neg_mod, sub_mod, OpCounter, UniPoly};

pub const MAX_VARS: usize = 4;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Mon {
    pub e: [u16; MAX_VARS],
}

impl Mon {
    pub const ONE: Self = Self { e: [0; MAX_VARS] };

    #[inline]
    pub fn var(idx: usize) -> Self {
        let mut e = [0u16; MAX_VARS];
        e[idx] = 1;
        Self { e }
    }

    #[inline]
    pub fn deg(&self) -> u16 {
        self.e[0] + self.e[1] + self.e[2] + self.e[3]
    }

    #[inline]
    pub fn weighted_deg(&self, w: [u16; MAX_VARS]) -> u32 {
        (self.e[0] as u32) * (w[0] as u32)
            + (self.e[1] as u32) * (w[1] as u32)
            + (self.e[2] as u32) * (w[2] as u32)
            + (self.e[3] as u32) * (w[3] as u32)
    }

    #[inline]
    pub fn mul(&self, o: &Self) -> Self {
        Self {
            e: [
                self.e[0] + o.e[0],
                self.e[1] + o.e[1],
                self.e[2] + o.e[2],
                self.e[3] + o.e[3],
            ],
        }
    }

    #[inline]
    pub fn divides(&self, o: &Self) -> bool {
        self.e[0] <= o.e[0]
            && self.e[1] <= o.e[1]
            && self.e[2] <= o.e[2]
            && self.e[3] <= o.e[3]
    }

    #[inline]
    pub fn div_exact(&self, divisor: &Self) -> Self {
        Self {
            e: [
                self.e[0] - divisor.e[0],
                self.e[1] - divisor.e[1],
                self.e[2] - divisor.e[2],
                self.e[3] - divisor.e[3],
            ],
        }
    }

    #[inline]
    pub fn lcm(&self, o: &Self) -> Self {
        Self {
            e: [
                self.e[0].max(o.e[0]),
                self.e[1].max(o.e[1]),
                self.e[2].max(o.e[2]),
                self.e[3].max(o.e[3]),
            ],
        }
    }

    #[inline]
    pub fn is_coprime(&self, o: &Self) -> bool {
        (self.e[0] == 0 || o.e[0] == 0)
            && (self.e[1] == 0 || o.e[1] == 0)
            && (self.e[2] == 0 || o.e[2] == 0)
            && (self.e[3] == 0 || o.e[3] == 0)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MonomialOrder {
    Grevlex,
    Lex,
    Weighted([u16; MAX_VARS]),
}

impl MonomialOrder {
    pub fn name(&self) -> &'static str {
        match self {
            Self::Grevlex => "grevlex",
            Self::Lex => "lex",
            Self::Weighted(_) => "weighted_222",
        }
    }

    #[inline]
    pub fn cmp_mon(&self, a: &Mon, b: &Mon) -> Ordering {
        match *self {
            Self::Grevlex => {
                let da = a.deg();
                let db = b.deg();
                if da != db {
                    return da.cmp(&db);
                }
                for i in (0..MAX_VARS).rev() {
                    if a.e[i] != b.e[i] {
                        // Smaller last exponent is LARGER in grevlex
                        return b.e[i].cmp(&a.e[i]);
                    }
                }
                Ordering::Equal
            }
            Self::Lex => {
                for i in 0..MAX_VARS {
                    if a.e[i] != b.e[i] {
                        return a.e[i].cmp(&b.e[i]);
                    }
                }
                Ordering::Equal
            }
            Self::Weighted(w) => {
                let wa = a.weighted_deg(w);
                let wb = b.weighted_deg(w);
                if wa != wb {
                    return wa.cmp(&wb);
                }
                // Tie-break by grevlex
                Self::Grevlex.cmp_mon(a, b)
            }
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Poly {
    /// Sorted strictly descending by `order`, coefficients in 1..p.
    pub terms: Vec<(Mon, u64)>,
}

impl Poly {
    pub fn zero() -> Self {
        Self { terms: Vec::new() }
    }

    pub fn constant(c: u64, p: u64) -> Self {
        let c = c % p;
        if c == 0 {
            Self::zero()
        } else {
            Self {
                terms: vec![(Mon::ONE, c)],
            }
        }
    }

    pub fn from_terms(mut raw: Vec<(Mon, u64)>, p: u64, order: MonomialOrder) -> Self {
        raw.sort_by(|a, b| order.cmp_mon(&b.0, &a.0));
        let mut terms: Vec<(Mon, u64)> = Vec::with_capacity(raw.len());
        for (m, c) in raw {
            let c = c % p;
            if c == 0 {
                continue;
            }
            if let Some(last) = terms.last_mut() {
                if last.0 == m {
                    last.1 = add_mod(last.1, c, p);
                    if last.1 == 0 {
                        terms.pop();
                    }
                    continue;
                }
            }
            terms.push((m, c));
        }
        Self { terms }
    }

    pub fn reorder(&self, p: u64, order: MonomialOrder) -> Self {
        Self::from_terms(self.terms.clone(), p, order)
    }

    #[inline]
    pub fn is_zero(&self) -> bool {
        self.terms.is_empty()
    }

    #[inline]
    pub fn lm(&self) -> Mon {
        self.terms[0].0
    }

    #[inline]
    pub fn lc(&self) -> u64 {
        self.terms[0].1
    }

    pub fn total_deg(&self) -> u16 {
        self.terms.iter().map(|(m, _)| m.deg()).max().unwrap_or(0)
    }

    pub fn make_monic(&self, p: u64, ops: &mut OpCounter) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        let lc = self.lc();
        if lc == 1 {
            return self.clone();
        }
        let inv = inv_mod(lc, p).expect("nonzero lc");
        ops.add_inv(1);
        let terms = self
            .terms
            .iter()
            .map(|&(m, c)| (m, mul_mod(c, inv, p)))
            .collect();
        ops.add_mul(self.terms.len() as u64);
        Self { terms }
    }

    pub fn add(&self, o: &Self, p: u64, order: MonomialOrder) -> Self {
        let mut out = Vec::with_capacity(self.terms.len() + o.terms.len());
        let (mut i, mut j) = (0usize, 0usize);
        while i < self.terms.len() && j < o.terms.len() {
            match order.cmp_mon(&self.terms[i].0, &o.terms[j].0) {
                Ordering::Greater => {
                    out.push(self.terms[i]);
                    i += 1;
                }
                Ordering::Less => {
                    out.push(o.terms[j]);
                    j += 1;
                }
                Ordering::Equal => {
                    let s = add_mod(self.terms[i].1, o.terms[j].1, p);
                    if s != 0 {
                        out.push((self.terms[i].0, s));
                    }
                    i += 1;
                    j += 1;
                }
            }
        }
        out.extend_from_slice(&self.terms[i..]);
        out.extend_from_slice(&o.terms[j..]);
        Self { terms: out }
    }

    pub fn sub(&self, o: &Self, p: u64, order: MonomialOrder) -> Self {
        let mut out = Vec::with_capacity(self.terms.len() + o.terms.len());
        let (mut i, mut j) = (0usize, 0usize);
        while i < self.terms.len() && j < o.terms.len() {
            match order.cmp_mon(&self.terms[i].0, &o.terms[j].0) {
                Ordering::Greater => {
                    out.push(self.terms[i]);
                    i += 1;
                }
                Ordering::Less => {
                    out.push((o.terms[j].0, neg_mod(o.terms[j].1, p)));
                    j += 1;
                }
                Ordering::Equal => {
                    let s = sub_mod(self.terms[i].1, o.terms[j].1, p);
                    if s != 0 {
                        out.push((self.terms[i].0, s));
                    }
                    i += 1;
                    j += 1;
                }
            }
        }
        out.extend_from_slice(&self.terms[i..]);
        for &(m, c) in &o.terms[j..] {
            out.push((m, neg_mod(c, p)));
        }
        Self { terms: out }
    }

    /// Compute `self - c * m * other` in a single merge pass.
    pub fn sub_mul_term(
        &self,
        c: u64,
        m: Mon,
        other: &Self,
        p: u64,
        order: MonomialOrder,
        ops: &mut OpCounter,
    ) -> Self {
        if c == 0 || other.is_zero() {
            return self.clone();
        }
        let mut out = Vec::with_capacity(self.terms.len() + other.terms.len());
        let (mut i, mut j) = (0usize, 0usize);
        while i < self.terms.len() && j < other.terms.len() {
            let om = other.terms[j].0.mul(&m);
            match order.cmp_mon(&self.terms[i].0, &om) {
                Ordering::Greater => {
                    out.push(self.terms[i]);
                    i += 1;
                }
                Ordering::Less => {
                    let prod = mul_mod(c, other.terms[j].1, p);
                    ops.add_mul(1);
                    if prod != 0 {
                        out.push((om, neg_mod(prod, p)));
                    }
                    j += 1;
                }
                Ordering::Equal => {
                    let prod = mul_mod(c, other.terms[j].1, p);
                    ops.add_mul(1);
                    let diff = sub_mod(self.terms[i].1, prod, p);
                    if diff != 0 {
                        out.push((om, diff));
                    }
                    i += 1;
                    j += 1;
                }
            }
        }
        out.extend_from_slice(&self.terms[i..]);
        for &(bm, bc) in &other.terms[j..] {
            let prod = mul_mod(c, bc, p);
            ops.add_mul(1);
            if prod != 0 {
                out.push((bm.mul(&m), neg_mod(prod, p)));
            }
        }
        Self { terms: out }
    }

    pub fn mul_term(&self, c: u64, m: Mon, p: u64, ops: &mut OpCounter) -> Self {
        let c = c % p;
        if c == 0 || self.is_zero() {
            return Self::zero();
        }
        let terms = self
            .terms
            .iter()
            .map(|&(bm, bc)| (bm.mul(&m), mul_mod(c, bc, p)))
            .collect();
        ops.add_mul(self.terms.len() as u64);
        Self { terms }
    }

    pub fn mul(&self, o: &Self, p: u64, order: MonomialOrder, ops: &mut OpCounter) -> Self {
        if self.is_zero() || o.is_zero() {
            return Self::zero();
        }
        let mut raw = Vec::with_capacity(self.terms.len() * o.terms.len());
        for &(am, ac) in &self.terms {
            for &(bm, bc) in &o.terms {
                raw.push((am.mul(&bm), mul_mod(ac, bc, p)));
                ops.add_mul(1);
            }
        }
        Self::from_terms(raw, p, order)
    }

    pub fn eval(&self, vals: &[u64], p: u64) -> u64 {
        let mut acc = 0u64;
        for &(m, c) in &self.terms {
            let mut prod = c;
            for (v, &exp) in m.e.iter().enumerate() {
                if exp > 0 {
                    let x = vals[v] % p;
                    let mut pw = 1u64;
                    for _ in 0..exp {
                        pw = mul_mod(pw, x, p);
                    }
                    prod = mul_mod(prod, pw, p);
                }
            }
            acc = add_mod(acc, prod, p);
        }
        acc
    }

    pub fn top_homogeneous(&self) -> Vec<(Mon, u64)> {
        let d = self.total_deg();
        self.terms
            .iter()
            .copied()
            .filter(|(m, _)| m.deg() == d)
            .collect()
    }
}

/// Full normal form reduction of `f` modulo `basis` (assuming basis polynomials are monic).
pub fn normal_form(
    f: &Poly,
    basis: &[Poly],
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
        for g in basis {
            if !g.is_zero() && g.lm().divides(&lm) {
                let qm = lm.div_exact(&g.lm());
                let factor = if g.lc() == 1 {
                    lc
                } else {
                    let inv = inv_mod(g.lc(), p).expect("nonzero lc");
                    ops.add_inv(1);
                    let fval = mul_mod(lc, inv, p);
                    ops.add_mul(1);
                    fval
                };
                cur = cur.sub_mul_term(factor, qm, g, p, order, ops);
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

/// Convert any Groebner basis into the unique canonical reduced Groebner basis
/// (monic, interreduced, sorted ascending by LM).
pub fn canonical_reduced_gb(
    gens: &[Poly],
    p: u64,
    order: MonomialOrder,
    ops: &mut OpCounter,
) -> Vec<Poly> {
    // 1. Keep minimal LM generators
    let mut non_zero: Vec<Poly> = gens
        .iter()
        .filter(|g| !g.is_zero())
        .map(|g| g.make_monic(p, ops))
        .collect();
    if non_zero.iter().any(|g| g.lm() == Mon::ONE) {
        return vec![Poly::constant(1, p)];
    }
    let mut minimal: Vec<Poly> = Vec::new();
    for (i, g) in non_zero.iter().enumerate() {
        let lm_i = g.lm();
        let mut redundant = false;
        for (j, h) in non_zero.iter().enumerate() {
            if i == j {
                continue;
            }
            let lm_j = h.lm();
            if lm_j.divides(&lm_i) && (lm_j != lm_i || j < i) {
                redundant = true;
                break;
            }
        }
        if !redundant {
            minimal.push(g.clone());
        }
    }
    non_zero.clear();
    // 2. Interreduce tails
    let n = minimal.len();
    for i in 0..n {
        let mut others = Vec::with_capacity(n - 1);
        for (j, h) in minimal.iter().enumerate() {
            if i != j {
                others.push(h.clone());
            }
        }
        let red = normal_form(&minimal[i], &others, p, order, ops).make_monic(p, ops);
        minimal[i] = red;
    }
    minimal.sort_by(|a, b| order.cmp_mon(&a.lm(), &b.lm()));
    minimal
}

#[derive(Clone, Debug)]
pub struct GbResult {
    pub basis: Vec<Poly>,
    pub pairs_processed: u64,
    pub zero_reductions: u64,
    pub nonzero_reductions: u64,
    pub syzygy_pruned: u64,
    pub rewritten_pruned: u64,
    pub singular_pruned: u64,
    pub max_step_deg: u16,
    pub ops: OpCounter,
}

/// Classic Buchberger algorithm (normal selection by lowest LCM degree; no F5/GM pruning)
/// so we directly measure the raw Koszul zero-reduction load that F5 eliminates.
pub fn buchberger_gb(gens: &[Poly], p: u64, order: MonomialOrder) -> GbResult {
    let mut ops = OpCounter::default();
    let mut basis: Vec<Poly> = Vec::new();
    let mut max_step_deg = 0u16;
    for g in gens {
        if !g.is_zero() {
            let mg = g.make_monic(p, &mut ops);
            max_step_deg = max_step_deg.max(mg.total_deg());
            basis.push(mg);
        }
    }
    let mut pairs: Vec<(usize, usize, Mon)> = Vec::new();
    for i in 0..basis.len() {
        for j in (i + 1)..basis.len() {
            pairs.push((i, j, basis[i].lm().lcm(&basis[j].lm())));
        }
    }
    let mut pairs_processed = 0u64;
    let mut zero_reductions = 0u64;
    let mut nonzero_reductions = 0u64;

    while !pairs.is_empty() {
        // Select pair with smallest LCM degree (tie-break by LCM order)
        let mut best_idx = 0usize;
        for k in 1..pairs.len() {
            let dk = pairs[k].2.deg();
            let db = pairs[best_idx].2.deg();
            if dk < db
                || (dk == db && order.cmp_mon(&pairs[k].2, &pairs[best_idx].2) == Ordering::Less)
            {
                best_idx = k;
            }
        }
        let (i, j, lcm) = pairs.swap_remove(best_idx);
        pairs_processed += 1;
        max_step_deg = max_step_deg.max(lcm.deg());

        let ui = lcm.div_exact(&basis[i].lm());
        let uj = lcm.div_exact(&basis[j].lm());
        let s_poly = basis[i]
            .mul_term(1, ui, p, &mut ops)
            .sub_mul_term(1, uj, &basis[j], p, order, &mut ops);
        let rem = normal_form(&s_poly, &basis, p, order, &mut ops);
        if rem.is_zero() {
            zero_reductions += 1;
        } else {
            nonzero_reductions += 1;
            let mrem = rem.make_monic(p, &mut ops);
            max_step_deg = max_step_deg.max(mrem.total_deg());
            let new_idx = basis.len();
            let is_one = mrem.lm() == Mon::ONE;
            basis.push(mrem);
            if is_one {
                break;
            }
            for old_i in 0..new_idx {
                pairs.push((old_i, new_idx, basis[old_i].lm().lcm(&basis[new_idx].lm())));
            }
        }
    }
    let reduced = canonical_reduced_gb(&basis, p, order, &mut ops);
    GbResult {
        basis: reduced,
        pairs_processed,
        zero_reductions,
        nonzero_reductions,
        syzygy_pruned: 0,
        rewritten_pruned: 0,
        singular_pruned: 0,
        max_step_deg,
        ops,
    }
}

#[derive(Clone, Debug)]
struct LabeledPoly {
    sig_mon: Mon,
    poly: Poly,
    rule_id: usize,
}

#[derive(Clone, Debug)]
struct F5Pair {
    sig_mon: Mon,
    /// If rhs is None, pair is (basis_i[lhs_idx], G_prev[prev_idx]).
    lhs_idx: usize,
    lhs_mult: Mon,
    rhs_is_prev: bool,
    rhs_idx: usize,
    rhs_mult: Mon,
    lcm_deg: u16,
}

/// Exact incremental Faugere F5 signature-based Groebner basis algorithm (POT ordering).
/// Tracks signatures (i, tau), applies the F5 Koszul syzygy criterion tau in <LM(G_{<i})>,
/// the Rewritten criterion, and signature-safe s-reduction with singular top-reduction handling.
/// Guaranteed to compute the exact same reduced Groebner basis as Buchberger on both
/// regular sequences (with 0 zero reductions) and arbitrary non-regular / degenerate ideals.
pub fn f5_gb(gens: &[Poly], p: u64, order: MonomialOrder) -> GbResult {
    let mut ops = OpCounter::default();
    let mut g_prev: Vec<Poly> = Vec::new();
    let mut pairs_processed = 0u64;
    let mut zero_reductions = 0u64;
    let mut nonzero_reductions = 0u64;
    let mut syzygy_pruned = 0u64;
    let mut rewritten_pruned = 0u64;
    let mut singular_pruned = 0u64;
    let mut max_step_deg = 0u16;

    for gen in gens {
        if gen.is_zero() {
            continue;
        }
        max_step_deg = max_step_deg.max(gen.total_deg());
        if g_prev.is_empty() {
            let m0 = gen.make_monic(p, &mut ops);
            g_prev.push(m0);
            if g_prev[0].lm() == Mon::ONE {
                break;
            }
            continue;
        }
        if g_prev.len() == 1 && g_prev[0].lm() == Mon::ONE {
            break;
        }

        // Known syzygy signatures at stage i: initially LM(G_{<i}) (exact Koszul principal syzygies!)
        let mut syz_lms: Vec<Mon> = g_prev.iter().map(|h| h.lm()).collect();

        // Reduce initial generator f_i by G_{<i} (strictly lower POT index => always signature-safe)
        let init_red = normal_form(gen, &g_prev, p, order, &mut ops);
        if init_red.is_zero() {
            // Non-trivial linear dependency f_i in <f_0, ..., f_{i-1}>
            zero_reductions += 1;
            continue;
        }
        let init_monic = init_red.make_monic(p, &mut ops);
        max_step_deg = max_step_deg.max(init_monic.total_deg());
        if init_monic.lm() == Mon::ONE {
            g_prev = vec![Poly::constant(1, p)];
            break;
        }

        let mut basis_i: Vec<LabeledPoly> = vec![LabeledPoly {
            sig_mon: Mon::ONE,
            poly: init_monic,
            rule_id: 0,
        }];
        let mut pairs: Vec<F5Pair> = Vec::new();

        let is_syz = |sig: Mon, syz: &[Mon]| -> bool { syz.iter().any(|m| m.divides(&sig)) };

        let is_rewritable = |sig: Mon, rule_id: usize, bi: &[LabeledPoly]| -> bool {
            bi.iter()
                .any(|lp| lp.rule_id > rule_id && lp.sig_mon.divides(&sig))
        };

        // Generate initial critical pairs between basis_i[0] and G_{<i}
        for (h_idx, h) in g_prev.iter().enumerate() {
            let lcm = basis_i[0].poly.lm().lcm(&h.lm());
            let u = lcm.div_exact(&basis_i[0].poly.lm());
            let v = lcm.div_exact(&h.lm());
            let sig = u.mul(&basis_i[0].sig_mon);
            if is_syz(sig, &syz_lms) {
                syzygy_pruned += 1;
                continue;
            }
            pairs.push(F5Pair {
                sig_mon: sig,
                lhs_idx: 0,
                lhs_mult: u,
                rhs_is_prev: true,
                rhs_idx: h_idx,
                rhs_mult: v,
                lcm_deg: lcm.deg(),
            });
        }

        let mut hit_unit = false;
        while !pairs.is_empty() {
            // Pop critical pair with strictly smallest POT signature (i, sig_mon)
            let mut best = 0usize;
            for k in 1..pairs.len() {
                let cmp = order.cmp_mon(&pairs[k].sig_mon, &pairs[best].sig_mon);
                if cmp == Ordering::Less
                    || (cmp == Ordering::Equal && pairs[k].lcm_deg < pairs[best].lcm_deg)
                {
                    best = k;
                }
            }
            let pair = pairs.swap_remove(best);

            // Re-check F5 syzygy & Rewritten criteria before reduction
            if is_syz(pair.sig_mon, &syz_lms) {
                syzygy_pruned += 1;
                continue;
            }
            let lhs_rule = basis_i[pair.lhs_idx].rule_id;
            if is_rewritable(pair.sig_mon, lhs_rule, &basis_i) {
                rewritten_pruned += 1;
                continue;
            }
            if !pair.rhs_is_prev {
                let rhs_lp = &basis_i[pair.rhs_idx];
                let rhs_sig = pair.rhs_mult.mul(&rhs_lp.sig_mon);
                if is_rewritable(rhs_sig, rhs_lp.rule_id, &basis_i) {
                    rewritten_pruned += 1;
                    continue;
                }
            }

            // Deduplicate any remaining pairs with the EXACT same signature `pair.sig_mon`
            let mut k = 0usize;
            while k < pairs.len() {
                if pairs[k].sig_mon == pair.sig_mon {
                    pairs.swap_remove(k);
                    rewritten_pruned += 1;
                } else {
                    k += 1;
                }
            }

            pairs_processed += 1;
            max_step_deg = max_step_deg.max(pair.lcm_deg);

            // Build S-polynomial
            let rhs_poly = if pair.rhs_is_prev {
                &g_prev[pair.rhs_idx]
            } else {
                &basis_i[pair.rhs_idx].poly
            };
            let mut cur = basis_i[pair.lhs_idx]
                .poly
                .mul_term(1, pair.lhs_mult, p, &mut ops)
                .sub_mul_term(1, pair.rhs_mult, rhs_poly, p, order, &mut ops);

            // Signature-safe top reduction (s-reduction)
            let mut is_singular = false;
            while !cur.is_zero() {
                let lm = cur.lm();
                let lc = cur.lc();
                // 1. Reduce by G_{<i} (always strictly smaller POT index)
                let mut did_reduce = false;
                for h in &g_prev {
                    if h.lm().divides(&lm) {
                        let qm = lm.div_exact(&h.lm());
                        cur = cur.sub_mul_term(lc, qm, h, p, order, &mut ops);
                        did_reduce = true;
                        break;
                    }
                }
                if did_reduce {
                    continue;
                }
                // 2. Reduce by strictly smaller-signature element of basis_i; check singular match
                let mut found_strict = None;
                let mut found_singular = false;
                for lp in &basis_i {
                    if lp.poly.lm().divides(&lm) {
                        let qm = lm.div_exact(&lp.poly.lm());
                        let r_sig = qm.mul(&lp.sig_mon);
                        match order.cmp_mon(&r_sig, &pair.sig_mon) {
                            Ordering::Less => {
                                found_strict = Some((qm, lp));
                                break;
                            }
                            Ordering::Equal => {
                                found_singular = true;
                            }
                            Ordering::Greater => {}
                        }
                    }
                }
                if let Some((qm, lp)) = found_strict {
                    cur = cur.sub_mul_term(lc, qm, &lp.poly, p, order, &mut ops);
                    continue;
                }
                if found_singular {
                    is_singular = true;
                    break;
                }
                break;
            }

            if is_singular {
                singular_pruned += 1;
                continue;
            }
            if cur.is_zero() {
                // True non-Koszul syzygy discovered: add to syz_lms!
                zero_reductions += 1;
                syz_lms.push(pair.sig_mon);
                continue;
            }

            // Signature-safe tail reduction (keeps polynomials compact without changing signature)
            let mut tail_rem: Vec<(Mon, u64)> = vec![cur.terms[0]];
            let mut tail_cur = Poly {
                terms: cur.terms[1..].to_vec(),
            };
            while !tail_cur.is_zero() {
                let lm = tail_cur.lm();
                let lc = tail_cur.lc();
                let mut did = false;
                for h in &g_prev {
                    if h.lm().divides(&lm) {
                        let qm = lm.div_exact(&h.lm());
                        tail_cur = tail_cur.sub_mul_term(lc, qm, h, p, order, &mut ops);
                        did = true;
                        break;
                    }
                }
                if did {
                    continue;
                }
                for lp in &basis_i {
                    if lp.poly.lm().divides(&lm) {
                        let qm = lm.div_exact(&lp.poly.lm());
                        if order.cmp_mon(&qm.mul(&lp.sig_mon), &pair.sig_mon) == Ordering::Less {
                            tail_cur = tail_cur.sub_mul_term(lc, qm, &lp.poly, p, order, &mut ops);
                            did = true;
                            break;
                        }
                    }
                }
                if !did {
                    tail_rem.push((lm, lc));
                    tail_cur.terms.remove(0);
                }
            }
            let new_poly = Poly { terms: tail_rem }.make_monic(p, &mut ops);
            max_step_deg = max_step_deg.max(new_poly.total_deg());
            nonzero_reductions += 1;

            let new_id = basis_i.len();
            let new_lm = new_poly.lm();
            basis_i.push(LabeledPoly {
                sig_mon: pair.sig_mon,
                poly: new_poly,
                rule_id: new_id,
            });
            if new_lm == Mon::ONE {
                hit_unit = true;
                break;
            }

            // Generate new critical pairs with G_{<i}
            for (h_idx, h) in g_prev.iter().enumerate() {
                let lcm = new_lm.lcm(&h.lm());
                let u = lcm.div_exact(&new_lm);
                let v = lcm.div_exact(&h.lm());
                let sig = u.mul(&pair.sig_mon);
                if is_syz(sig, &syz_lms) {
                    syzygy_pruned += 1;
                    continue;
                }
                if is_rewritable(sig, new_id, &basis_i) {
                    rewritten_pruned += 1;
                    continue;
                }
                pairs.push(F5Pair {
                    sig_mon: sig,
                    lhs_idx: new_id,
                    lhs_mult: u,
                    rhs_is_prev: true,
                    rhs_idx: h_idx,
                    rhs_mult: v,
                    lcm_deg: lcm.deg(),
                });
            }

            // Generate new critical pairs with earlier elements of basis_i
            for old_idx in 0..new_id {
                let old_lp = &basis_i[old_idx];
                let lcm = new_lm.lcm(&old_lp.poly.lm());
                let u = lcm.div_exact(&new_lm);
                let v = lcm.div_exact(&old_lp.poly.lm());
                let s_new = u.mul(&pair.sig_mon);
                let s_old = v.mul(&old_lp.sig_mon);
                match order.cmp_mon(&s_new, &s_old) {
                    Ordering::Equal => {
                        singular_pruned += 1;
                    }
                    Ordering::Greater => {
                        if is_syz(s_new, &syz_lms) {
                            syzygy_pruned += 1;
                        } else if is_rewritable(s_new, new_id, &basis_i)
                            || is_rewritable(s_old, old_lp.rule_id, &basis_i)
                        {
                            rewritten_pruned += 1;
                        } else {
                            pairs.push(F5Pair {
                                sig_mon: s_new,
                                lhs_idx: new_id,
                                lhs_mult: u,
                                rhs_is_prev: false,
                                rhs_idx: old_idx,
                                rhs_mult: v,
                                lcm_deg: lcm.deg(),
                            });
                        }
                    }
                    Ordering::Less => {
                        if is_syz(s_old, &syz_lms) {
                            syzygy_pruned += 1;
                        } else if is_rewritable(s_old, old_lp.rule_id, &basis_i)
                            || is_rewritable(s_new, new_id, &basis_i)
                        {
                            rewritten_pruned += 1;
                        } else {
                            pairs.push(F5Pair {
                                sig_mon: s_old,
                                lhs_idx: old_idx,
                                lhs_mult: v,
                                rhs_is_prev: false,
                                rhs_idx: new_id,
                                rhs_mult: u,
                                lcm_deg: lcm.deg(),
                            });
                        }
                    }
                }
            }
        }

        if hit_unit {
            g_prev = vec![Poly::constant(1, p)];
            break;
        }
        let mut combined = g_prev;
        for lp in basis_i {
            combined.push(lp.poly);
        }
        g_prev = canonical_reduced_gb(&combined, p, order, &mut ops);
    }

    GbResult {
        basis: g_prev,
        pairs_processed,
        zero_reductions,
        nonzero_reductions,
        syzygy_pruned,
        rewritten_pruned,
        singular_pruned,
        max_step_deg,
        ops,
    }
}

// ---------- Macaulay Matrix Rank, Hilbert Function HF(d), and Froberg-Bardet ----------

#[derive(Clone, Debug)]
pub struct DegreeRankRow {
    pub deg: usize,
    pub rows: usize,
    pub cols: usize,
    pub rank: usize,
    pub nullity: usize,
    pub hf: usize,
}

#[derive(Clone, Debug)]
pub struct MacaulayReport {
    pub degrees: Vec<DegreeRankRow>,
    pub d_reg: Option<usize>,
}

pub fn monomials_of_exact_deg(nvars: usize, deg: usize) -> Vec<Mon> {
    let mut out = Vec::new();
    fn rec(idx: usize, nvars: usize, rem: usize, cur: &mut [u16; MAX_VARS], out: &mut Vec<Mon>) {
        if idx + 1 == nvars {
            cur[idx] = rem as u16;
            out.push(Mon { e: *cur });
            cur[idx] = 0;
            return;
        }
        for k in (0..=rem).rev() {
            cur[idx] = k as u16;
            rec(idx + 1, nvars, rem - k, cur, out);
        }
        cur[idx] = 0;
    }
    let mut cur = [0u16; MAX_VARS];
    rec(0, nvars, deg, &mut cur, &mut out);
    out
}

/// Exact Gaussian elimination rank over F_p of a dense matrix (rows x cols).
pub fn matrix_rank_mod_p(mut mat: Vec<Vec<u64>>, ncols: usize, p: u64, ops: &mut OpCounter) -> usize {
    let nrows = mat.len();
    let mut piv = 0usize;
    for col in 0..ncols {
        let mut found = None;
        for (r, row) in mat.iter().enumerate().skip(piv) {
            if row[col] != 0 {
                found = Some(r);
                break;
            }
        }
        let Some(r) = found else { continue };
        mat.swap(piv, r);
        let inv = inv_mod(mat[piv][col], p).expect("nonzero pivot");
        ops.add_inv(1);
        for item in &mut mat[piv][col..ncols] {
            if *item != 0 {
                *item = mul_mod(*item, inv, p);
                ops.add_mul(1);
            }
        }
        let piv_row = mat[piv].clone();
        for row in mat.iter_mut().take(nrows).skip(piv + 1) {
            let f = row[col];
            if f != 0 {
                for k in col..ncols {
                    let pv = piv_row[k];
                    if pv != 0 {
                        row[k] = sub_mod(row[k], mul_mod(f, pv, p), p);
                        ops.add_mul(1);
                    }
                }
            }
        }
        piv += 1;
        if piv == nrows {
            break;
        }
    }
    piv
}

/// Compute exact homogeneous degree-by-degree Macaulay matrix rank, nullity,
/// Hilbert function HF(d) = dim(R_d) - rank(M_d(I^top)), and exact Castelnuovo-Mumford
/// degree of regularity d_reg = min { d >= 1 : HF(d) == 0 }.
pub fn macaulay_homogeneous_hf(
    polys: &[Poly],
    nvars: usize,
    p: u64,
    max_deg: usize,
    ops: &mut OpCounter,
) -> MacaulayReport {
    let tops: Vec<(usize, Vec<(Mon, u64)>)> = polys
        .iter()
        .filter(|g| !g.is_zero())
        .map(|g| (g.total_deg() as usize, g.top_homogeneous()))
        .collect();

    let mut degrees = Vec::with_capacity(max_deg + 1);
    let mut d_reg = None;
    for d in 0..=max_deg {
        let cols_mons = monomials_of_exact_deg(nvars, d);
        let ncols = cols_mons.len();
        let mut idx_map: HashMap<Mon, usize> = HashMap::with_capacity(ncols * 2);
        for (i, &m) in cols_mons.iter().enumerate() {
            idx_map.insert(m, i);
        }
        let mut rows: Vec<Vec<u64>> = Vec::new();
        for (df, top) in &tops {
            if *df > d {
                continue;
            }
            let mults = monomials_of_exact_deg(nvars, d - *df);
            for u in mults {
                let mut row = vec![0u64; ncols];
                for &(m, c) in top {
                    let prod = m.mul(&u);
                    if let Some(&col) = idx_map.get(&prod) {
                        row[col] = add_mod(row[col], c, p);
                    }
                }
                rows.push(row);
            }
        }
        let nrows = rows.len();
        let rank = if nrows == 0 {
            0
        } else {
            matrix_rank_mod_p(rows, ncols, p, ops)
        };
        let hf = ncols - rank;
        let nullity = nrows - rank;
        if d >= 1 && hf == 0 && d_reg.is_none() {
            d_reg = Some(d);
        }
        degrees.push(DegreeRankRow {
            deg: d,
            rows: nrows,
            cols: ncols,
            rank,
            nullity,
            hf,
        });
    }
    MacaulayReport { degrees, d_reg }
}

/// Exact Froberg-Bardet semi-regular Hilbert series `[(prod (1 - t^{d_i})) / (1 - t)^m]_+`
/// and semi-regular degree of regularity `d_semi_reg`.
pub fn froberg_bardet_semi_regular(
    degrees: &[usize],
    nvars: usize,
    max_deg: usize,
) -> (Vec<i64>, Option<usize>) {
    // Start with 1 / (1 - t)^nvars = sum_{d >= 0} C(nvars - 1 + d, nvars - 1) t^d
    let mut coeffs = vec![0i64; max_deg + 1];
    coeffs[0] = 1;
    for _ in 0..nvars {
        for k in 1..=max_deg {
            coeffs[k] += coeffs[k - 1];
        }
    }
    // Multiply sequentially by (1 - t^{d_i})
    for &di in degrees {
        for k in (di..=max_deg).rev() {
            coeffs[k] -= coeffs[k - di];
        }
    }
    let mut d_semi_reg = None;
    let mut truncated = vec![0i64; max_deg + 1];
    for d in 0..=max_deg {
        if d >= 1 && coeffs[d] <= 0 && d_semi_reg.is_none() {
            d_semi_reg = Some(d);
        }
        if d_semi_reg.is_none() {
            truncated[d] = coeffs[d];
        } else {
            truncated[d] = 0;
        }
    }
    (truncated, d_semi_reg)
}

// ---------- Exact 0-Dimensional Root Extraction from Reduced GB ----------

/// Enumerate standard monomials not divisible by any LM in `gb`.
/// Returns `None` if ideal is positive-dimensional (or exceeds `max_dim`).
pub fn standard_monomials(gb: &[Poly], nvars: usize, max_dim: usize) -> Option<Vec<Mon>> {
    if gb.iter().any(|g| !g.is_zero() && g.lm() == Mon::ONE) {
        return Some(Vec::new());
    }
    let lms: Vec<Mon> = gb.iter().map(|g| g.lm()).collect();
    // Check pure powers exist for each variable (0-dim criterion)
    for v in 0..nvars {
        let has_pure = lms.iter().any(|m| {
            m.e[v] > 0 && (0..MAX_VARS).all(|j| j == v || m.e[j] == 0)
        });
        if !has_pure {
            return None;
        }
    }
    let mut basis = vec![Mon::ONE];
    let mut seen: BTreeMap<[u16; MAX_VARS], usize> = BTreeMap::new();
    seen.insert(Mon::ONE.e, 0);
    let mut idx = 0usize;
    while idx < basis.len() {
        let cur = basis[idx];
        idx += 1;
        for v in 0..nvars {
            let nxt = cur.mul(&Mon::var(v));
            if seen.contains_key(&nxt.e) {
                continue;
            }
            if lms.iter().any(|lm| lm.divides(&nxt)) {
                continue;
            }
            if basis.len() >= max_dim {
                return None;
            }
            seen.insert(nxt.e, basis.len());
            basis.push(nxt);
        }
    }
    Some(basis)
}

/// Extract all F_p-rational roots of a 0-dimensional ideal given its reduced Groebner basis.
/// Uses quotient-ring minimal polynomial of a linear form + Cantor-Zassenhaus + recursive
/// specialization, verifying every returned root directly against all input equations.
pub fn extract_fp_roots_from_gb(
    gb: &[Poly],
    orig_polys: &[Poly],
    nvars: usize,
    p: u64,
    order: MonomialOrder,
    ops: &mut OpCounter,
) -> Vec<Vec<u64>> {
    if gb.is_empty() || gb.iter().any(|g| !g.is_zero() && g.lm() == Mon::ONE) {
        return Vec::new();
    }
    let Some(std_mons) = standard_monomials(gb, nvars, 256) else {
        return Vec::new();
    };
    let dim = std_mons.len();
    if dim == 0 {
        return Vec::new();
    }
    // Fast path: dim == 1 => every variable x_v reduces to a constant!
    if dim == 1 {
        let mut pt = vec![0u64; nvars];
        for (v, slot) in pt.iter_mut().enumerate() {
            let x_poly = Poly {
                terms: vec![(Mon::var(v), 1)],
            };
            let nf = normal_form(&x_poly, gb, p, order, ops);
            *slot = if nf.is_zero() { 0 } else { nf.lc() };
        }
        if orig_polys.iter().all(|f| f.eval(&pt, p) == 0) {
            return vec![pt];
        }
        return Vec::new();
    }

    // Build minimal polynomial of variable x_{var_pick} in the quotient ring R/I
    // Pick the first variable whose normal form is non-constant
    let mut pick_var = None;
    for v in (0..nvars).rev() {
        let xv = Poly {
            terms: vec![(Mon::var(v), 1)],
        };
        let nf = normal_form(&xv, gb, p, order, ops);
        if !nf.is_zero() && nf.lm() != Mon::ONE {
            pick_var = Some(v);
            break;
        }
    }
    let Some(v_idx) = pick_var else {
        return Vec::new();
    };

    let min_poly = quotient_min_poly(
        &Poly {
            terms: vec![(Mon::var(v_idx), 1)],
        },
        gb,
        &std_mons,
        p,
        order,
        ops,
    );
    let cand_vals = min_poly.distinct_fp_roots(p, ops);
    let mut roots: Vec<Vec<u64>> = Vec::new();
    for val in cand_vals {
        // Add (x_{v_idx} - val) to gb and recurse
        let lin = Poly::from_terms(
            vec![(Mon::var(v_idx), 1), (Mon::ONE, neg_mod(val, p))],
            p,
            order,
        );
        let mut aug = gb.to_vec();
        aug.push(lin);
        let sub_gb = f5_gb(&aug, p, order);
        ops.merge(&sub_gb.ops);
        let sub_roots =
            extract_fp_roots_from_gb(&sub_gb.basis, orig_polys, nvars, p, order, ops);
        for r in sub_roots {
            if !roots.contains(&r) {
                roots.push(r);
            }
        }
    }
    roots.sort();
    roots
}

/// Compute minimal polynomial of `elem` in R / <gb> using incremental Krylov echelon basis.
fn quotient_min_poly(
    elem: &Poly,
    gb: &[Poly],
    std_mons: &[Mon],
    p: u64,
    order: MonomialOrder,
    ops: &mut OpCounter,
) -> UniPoly {
    let dim = std_mons.len();
    let mut mon_idx: HashMap<Mon, usize> = HashMap::with_capacity(dim * 2);
    for (i, &m) in std_mons.iter().enumerate() {
        mon_idx.insert(m, i);
    }

    // Each basis row: (pivot_col, vec_in_quotient, coeff_in_T_basis)
    let mut echelon: Vec<(usize, Vec<u64>, Vec<u64>)> = Vec::new();
    let mut cur = Poly::constant(1, p);

    for deg in 0..=dim {
        let mut vec_q = vec![0u64; dim];
        for &(m, c) in &cur.terms {
            if let Some(&idx) = mon_idx.get(&m) {
                vec_q[idx] = c;
            }
        }
        let mut t_comb = vec![0u64; deg + 1];
        t_comb[deg] = 1;

        for (pcol, pvec, pt) in &echelon {
            let f = vec_q[*pcol];
            if f != 0 {
                for k in 0..dim {
                    if pvec[k] != 0 {
                        vec_q[k] = sub_mod(vec_q[k], mul_mod(f, pvec[k], p), p);
                        ops.add_mul(1);
                    }
                }
                for (k, &ptc) in pt.iter().enumerate() {
                    if ptc != 0 {
                        t_comb[k] = sub_mod(t_comb[k], mul_mod(f, ptc, p), p);
                        ops.add_mul(1);
                    }
                }
            }
        }

        if let Some(pcol) = vec_q.iter().position(|&v| v != 0) {
            let inv = inv_mod(vec_q[pcol], p).expect("nonzero pivot");
            ops.add_inv(1);
            for v in &mut vec_q {
                if *v != 0 {
                    *v = mul_mod(*v, inv, p);
                    ops.add_mul(1);
                }
            }
            for v in &mut t_comb {
                if *v != 0 {
                    *v = mul_mod(*v, inv, p);
                    ops.add_mul(1);
                }
            }
            echelon.push((pcol, vec_q, t_comb));
        } else {
            return UniPoly::from_coeffs(t_comb, p).make_monic(p, ops);
        }

        cur = normal_form(&cur.mul(elem, p, order, ops), gb, p, order, ops);
    }
    UniPoly::from_coeffs(vec![1], p)
}
