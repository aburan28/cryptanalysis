#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet};

use crate::ecc::{mod_inv_u64, CurveGroup, GroupOps, Point};
use crate::gf2::SplitMix64;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Arm {
    Raw,
    Projected,
    Subgroup,
}

impl Arm {
    pub fn name(&self) -> &'static str {
        match self {
            Arm::Raw => "A_raw",
            Arm::Projected => "B_projected",
            Arm::Subgroup => "C_subgroup",
        }
    }
}

#[derive(Clone, Debug)]
pub struct ClassCensus {
    pub h_total: u64,
    pub h_eff: usize,
    pub signed_points: usize,
    pub subgroup_signed_points: usize,
    pub m2_class_zero_fraction: f64,
    pub m3_class_zero_fraction: f64,
    pub class_sizes: Vec<usize>,
}

#[derive(Clone, Debug)]
pub struct FactorBase {
    pub arm: Arm,
    pub points: Vec<Point>,
    pub base_ops: GroupOps,
    pub native_trace_tests: u64,
    pub scanned_abscissae: u64,
    pub identity_drops: u64,
    pub abscissa_collisions: u64,
    pub census: ClassCensus,
}

pub fn build_raw_base<C: CurveGroup>(curve: &C, target_f: usize) -> FactorBase {
    let mut points = Vec::with_capacity(target_f);
    let mut scanned = 0u64;
    let max_x = curve.max_abscissa();
    for x in 1..=max_x {
        scanned += 1;
        let pts = curve.points_with_x(x);
        if let Some(&p) = pts.first() {
            points.push(p);
            if points.len() == target_f {
                break;
            }
        }
    }
    assert_eq!(
        points.len(),
        target_f,
        "could not find {target_f} raw base points"
    );
    let census = compute_class_census(curve, &points);
    FactorBase {
        arm: Arm::Raw,
        points,
        base_ops: GroupOps::default(),
        native_trace_tests: 0,
        scanned_abscissae: scanned,
        identity_drops: 0,
        abscissa_collisions: 0,
        census,
    }
}

pub fn build_projected_base<C: CurveGroup>(curve: &C, raw: &FactorBase) -> FactorBase {
    let h = curve.cofactor();
    if h <= 1 {
        let mut out = raw.clone();
        out.arm = Arm::Projected;
        return out;
    }
    let mut ops = GroupOps::default();
    let mut points = Vec::with_capacity(raw.points.len());
    let mut seen_x: HashSet<u64> = HashSet::with_capacity(raw.points.len() * 2);
    let mut id_drops = 0u64;
    let mut collisions = 0u64;
    for &p in &raw.points {
        let q = curve.mul(&mut ops, p, h);
        if q.inf {
            id_drops += 1;
            continue;
        }
        let (cq, _) = curve.canonical_neg(q);
        if !seen_x.insert(cq.x) {
            collisions += 1;
            continue;
        }
        points.push(cq);
    }
    let census = compute_class_census(curve, &points);
    FactorBase {
        arm: Arm::Projected,
        points,
        base_ops: ops,
        native_trace_tests: 0,
        scanned_abscissae: raw.scanned_abscissae,
        identity_drops: id_drops,
        abscissa_collisions: collisions,
        census,
    }
}

pub fn build_subgroup_base<C: CurveGroup>(curve: &C, raw: &FactorBase) -> FactorBase {
    let h = curve.cofactor();
    if h <= 1 {
        let mut out = raw.clone();
        out.arm = Arm::Subgroup;
        return out;
    }
    let target_f = raw.points.len();
    let r = curve.subgroup_order();
    let use_trace = h == 2 && curve.is_binary();
    let mut ops = GroupOps::default();
    let mut trace_tests = 0u64;
    let mut scanned = 0u64;
    let mut points = Vec::with_capacity(target_f);
    let max_x = curve.max_abscissa();
    for x in 1..=max_x {
        scanned += 1;
        let pts = curve.points_with_x(x);
        let Some(&p) = pts.first() else {
            continue;
        };
        let in_sub = if use_trace {
            trace_tests += 1;
            curve.binary_trace_parity_in_2e(x).unwrap_or(false)
        } else {
            curve.mul(&mut ops, p, r).inf
        };
        if in_sub {
            points.push(p);
            if points.len() == target_f {
                break;
            }
        }
    }
    assert_eq!(
        points.len(),
        target_f,
        "could not find {target_f} subgroup points"
    );
    let census = compute_class_census(curve, &points);
    FactorBase {
        arm: Arm::Subgroup,
        points,
        base_ops: ops,
        native_trace_tests: trace_tests,
        scanned_abscissae: scanned,
        identity_drops: 0,
        abscissa_collisions: 0,
        census,
    }
}

pub fn compute_class_census<C: CurveGroup>(curve: &C, points: &[Point]) -> ClassCensus {
    let h = curve.cofactor();
    let r = curve.subgroup_order();
    if h <= 1 {
        let sp = points.len() * 2;
        return ClassCensus {
            h_total: 1,
            h_eff: 1,
            signed_points: sp,
            subgroup_signed_points: sp,
            m2_class_zero_fraction: 1.0,
            m3_class_zero_fraction: 1.0,
            class_sizes: vec![sp],
        };
    }
    let mut dummy = GroupOps::default();
    let mut class_pts: Vec<Point> = Vec::new();
    let mut counts: Vec<usize> = Vec::new();
    let mut total_signed = 0usize;
    let mut subgroup_signed = 0usize;
    for &p in points {
        let np = curve.neg(p);
        let signed = if np == p { vec![p] } else { vec![p, np] };
        for sp in signed {
            total_signed += 1;
            let c = curve.mul(&mut dummy, sp, r);
            if c.inf {
                subgroup_signed += 1;
            }
            if let Some(pos) = class_pts.iter().position(|&q| q == c) {
                counts[pos] += 1;
            } else {
                class_pts.push(c);
                counts.push(1);
            }
        }
    }
    let k = class_pts.len();
    let mut m2_zero: u128 = 0;
    let mut m3_zero: u128 = 0;
    for i in 0..k {
        for j in 0..k {
            let sij = curve.add(&mut dummy, class_pts[i], class_pts[j]);
            if sij.inf {
                m2_zero += (counts[i] as u128) * (counts[j] as u128);
            }
            for l in 0..k {
                let sijl = curve.add(&mut dummy, sij, class_pts[l]);
                if sijl.inf {
                    m3_zero += (counts[i] as u128) * (counts[j] as u128) * (counts[l] as u128);
                }
            }
        }
    }
    let n = total_signed as f64;
    let m2_frac = if total_signed > 0 {
        (m2_zero as f64) / (n * n)
    } else {
        0.0
    };
    let m3_frac = if total_signed > 0 {
        (m3_zero as f64) / (n * n * n)
    } else {
        0.0
    };
    ClassCensus {
        h_total: h,
        h_eff: k,
        signed_points: total_signed,
        subgroup_signed_points: subgroup_signed,
        m2_class_zero_fraction: m2_frac,
        m3_class_zero_fraction: m3_frac,
        class_sizes: counts,
    }
}

#[derive(Clone, Copy, Debug)]
struct PairEntry {
    y: u64,
    i: u32,
    j: u32,
    sign_j: i8, // +1 for P_i + P_j, -1 for P_i - P_j
}

struct NegFoldedPairTable {
    map: HashMap<u64, PairEntry>,
    table_ops: GroupOps,
}

impl NegFoldedPairTable {
    fn build<C: CurveGroup>(curve: &C, points: &[Point]) -> Self {
        let f = points.len();
        let mut ops = GroupOps::default();
        let mut map = HashMap::with_capacity(f * f + 16);
        for i in 0..f {
            let pi = points[i];
            let s2 = curve.double(&mut ops, pi);
            if !s2.inf {
                map.entry(s2.x).or_insert(PairEntry {
                    y: s2.y,
                    i: i as u32,
                    j: i as u32,
                    sign_j: 1,
                });
            }
            for (j, &pj) in points.iter().enumerate().skip(i + 1) {
                let sp = curve.add(&mut ops, pi, pj);
                if !sp.inf {
                    map.entry(sp.x).or_insert(PairEntry {
                        y: sp.y,
                        i: i as u32,
                        j: j as u32,
                        sign_j: 1,
                    });
                }
                let sm = curve.add(&mut ops, pi, curve.neg(pj));
                if !sm.inf {
                    map.entry(sm.x).or_insert(PairEntry {
                        y: sm.y,
                        i: i as u32,
                        j: j as u32,
                        sign_j: -1,
                    });
                }
            }
        }
        Self {
            map,
            table_ops: ops,
        }
    }

    /// Look up point `u` in negation-folded table. Returns `(i, c_i, j, c_j)` with
    /// `u = c_i * P_i + c_j * P_j` where `c_i, c_j in {-1, +1}`.
    #[inline]
    fn lookup(&self, u: Point) -> Option<(usize, i8, usize, i8)> {
        if u.inf {
            return None;
        }
        let ent = self.map.get(&u.x)?;
        let overall = if u.y == ent.y { 1i8 } else { -1i8 };
        Some((ent.i as usize, overall, ent.j as usize, overall * ent.sign_j))
    }
}

/// Sparse row mod prime `r`: sum_{(col, val)} val * d_col == coeff_g + coeff_q * k (mod r).
#[derive(Clone, Debug)]
struct SparseRow {
    terms: Vec<(usize, u64)>, // sorted by col, nonzero mod r
    coeff_g: u64,
    coeff_q: u64,
}

struct IncrementalEchelon {
    r: u64,
    pivots: Vec<Option<SparseRow>>,
    pub rank: usize,
    pub rows_inserted: u64,
    pub lin_alg_ops: u64,
}

impl IncrementalEchelon {
    fn new(num_cols: usize, r: u64) -> Self {
        Self {
            r,
            pivots: vec![None; num_cols],
            rank: 0,
            rows_inserted: 0,
            lin_alg_ops: 0,
        }
    }

    #[inline]
    fn sub_m(&self, a: u64, b: u64) -> u64 {
        if a >= b {
            a - b
        } else {
            self.r - (b - a)
        }
    }

    #[inline]
    fn mul_m(&self, a: u64, b: u64) -> u64 {
        ((a as u128 * b as u128) % self.r as u128) as u64
    }

    /// Insert a relation row; returns `Some(k)` as soon as a dependency with `coeff_q != 0` closes.
    fn insert(&mut self, mut row: SparseRow) -> Option<u64> {
        self.rows_inserted += 1;
        // Reduce against existing pivots by leading column.
        while let Some(&(pcol, pval)) = row.terms.first() {
            if let Some(ref piv) = self.pivots[pcol] {
                // Pivot row is normalized to leading coeff 1.
                let factor = pval;
                let mut merged = Vec::with_capacity(row.terms.len() + piv.terms.len());
                let (mut a, mut b) = (0usize, 0usize);
                while a < row.terms.len() && b < piv.terms.len() {
                    let (ca, va) = row.terms[a];
                    let (cb, vb) = piv.terms[b];
                    self.lin_alg_ops += 1;
                    if ca < cb {
                        merged.push((ca, va));
                        a += 1;
                    } else if cb < ca {
                        let nv = self.sub_m(0, self.mul_m(factor, vb));
                        if nv != 0 {
                            merged.push((cb, nv));
                        }
                        b += 1;
                    } else {
                        let nv = self.sub_m(va, self.mul_m(factor, vb));
                        if nv != 0 {
                            merged.push((ca, nv));
                        }
                        a += 1;
                        b += 1;
                    }
                }
                while a < row.terms.len() {
                    merged.push(row.terms[a]);
                    a += 1;
                }
                while b < piv.terms.len() {
                    let (cb, vb) = piv.terms[b];
                    let nv = self.sub_m(0, self.mul_m(factor, vb));
                    if nv != 0 {
                        merged.push((cb, nv));
                    }
                    b += 1;
                }
                row.terms = merged;
                row.coeff_g = self.sub_m(row.coeff_g, self.mul_m(factor, piv.coeff_g));
                row.coeff_q = self.sub_m(row.coeff_q, self.mul_m(factor, piv.coeff_q));
            } else {
                // Normalize and install as pivot.
                let inv = mod_inv_u64(pval, self.r);
                for term in &mut row.terms {
                    term.1 = self.mul_m(term.1, inv);
                }
                row.coeff_g = self.mul_m(row.coeff_g, inv);
                row.coeff_q = self.mul_m(row.coeff_q, inv);
                self.pivots[pcol] = Some(row);
                self.rank += 1;
                return None;
            }
        }
        // All base terms eliminated: 0 == coeff_g + coeff_q * k (mod r).
        if row.coeff_q != 0 {
            let neg_g = self.sub_m(0, row.coeff_g);
            let k = self.mul_m(neg_g, mod_inv_u64(row.coeff_q, self.r));
            return Some(k);
        }
        None
    }
}

fn combine_terms_mod_r(entries: &[(usize, i8)], r: u64) -> Vec<(usize, u64)> {
    let mut acc: Vec<(usize, u64)> = Vec::new();
    for &(col, s) in entries {
        let val = if s >= 0 {
            (s as u64) % r
        } else {
            r - ((-s) as u64 % r)
        };
        if let Some(pos) = acc.iter().position(|&(c, _)| c == col) {
            let nv = (acc[pos].1 as u128 + val as u128) % r as u128;
            acc[pos].1 = nv as u64;
        } else {
            acc.push((col, val));
        }
    }
    acc.retain(|&(_, v)| v != 0);
    acc.sort_by_key(|&(c, _)| c);
    acc
}

#[derive(Clone, Debug)]
pub struct IcSolveResult {
    pub arm: Arm,
    pub m: usize,
    pub base_gae: u64,
    pub table_gae: u64,
    pub rel_gae: u64,
    pub total_gae: u64,
    pub native_trace_tests: u64,
    pub trials: u64,
    pub probes: u64,
    pub relations_found: u64,
    pub rank: usize,
    pub lin_alg_ops: u64,
    pub verified: bool,
    pub s_w0: f64,
    pub s_w01: f64,
    pub s_w1: f64,
}

/// Run a full cold end-to-end verified `m = 2` or `m = 3` negation-folded MITM walk solve.
pub fn run_ic_solve<C: CurveGroup>(
    curve: &C,
    fb: &FactorBase,
    m: usize,
    target_q: Point,
    secret_k: u64,
    walk_seed: u64,
) -> IcSolveResult {
    assert!(m == 2 || m == 3);
    let r = curve.subgroup_order();
    let g = curve.generator();
    let table = NegFoldedPairTable::build(curve, &fb.points);
    let mut rel_ops = GroupOps::default();

    let mut rng = SplitMix64::new(walk_seed);
    let mut a = rng.gen_range(r - 1) + 1;
    let mut b = rng.gen_range(r - 1) + 1;
    let da = rng.gen_range(r - 1) + 1;
    let db = rng.gen_range(r - 1) + 1;

    let t0_g = curve.mul(&mut rel_ops, g, a);
    let t0_q = curve.mul(&mut rel_ops, target_q, b);
    let mut cur_t = curve.add(&mut rel_ops, t0_g, t0_q);
    let s_g = curve.mul(&mut rel_ops, g, da);
    let s_q = curve.mul(&mut rel_ops, target_q, db);
    let step_s = curve.add(&mut rel_ops, s_g, s_q);
    assert!(!step_s.inf);

    let mut echelon = IncrementalEchelon::new(fb.points.len(), r);
    let mut trials = 0u64;
    let mut probes = 0u64;
    let mut relations_found = 0u64;
    let mut recovered_k: Option<u64> = None;

    // Negated base points cached for m = 3 shift T - P_k (negation is free in char 2 / F_p).
    let neg_pts: Vec<Point> = fb.points.iter().map(|&p| curve.neg(p)).collect();
    let max_steps = (r * 4).max(100_000);

    for _step in 0..max_steps {
        trials += 1;
        if m == 2 {
            probes += 1;
            if let Some((i, ci, j, cj)) = table.lookup(cur_t) {
                let terms = combine_terms_mod_r(&[(i, ci), (j, cj)], r);
                if !terms.is_empty() {
                    relations_found += 1;
                    if let Some(k) = echelon.insert(SparseRow {
                        terms,
                        coeff_g: a,
                        coeff_q: b,
                    }) {
                        recovered_k = Some(k);
                        break;
                    }
                }
            }
        } else {
            // m = 3: probe U_k = T - P_k against negation-folded pair table.
            for (k_idx, &neg_pk) in neg_pts.iter().enumerate() {
                let u = curve.add(&mut rel_ops, cur_t, neg_pk);
                probes += 1;
                if let Some((i, ci, j, cj)) = table.lookup(u) {
                    // Reject trivial cancellation P_k - P_k + P_j = P_j.
                    if (k_idx == i && ci == -1) || (k_idx == j && cj == -1) {
                        continue;
                    }
                    let terms = combine_terms_mod_r(&[(k_idx, 1), (i, ci), (j, cj)], r);
                    if !terms.is_empty() {
                        relations_found += 1;
                        if let Some(k) = echelon.insert(SparseRow {
                            terms,
                            coeff_g: a,
                            coeff_q: b,
                        }) {
                            recovered_k = Some(k);
                            break;
                        }
                        break; // At most 1 relation per target T to avoid target correlation.
                    }
                }
            }
            if recovered_k.is_some() {
                break;
            }
        }
        cur_t = curve.add(&mut rel_ops, cur_t, step_s);
        a = (a + da) % r;
        b = (b + db) % r;
    }

    let mut verify_ops = GroupOps::default();
    let verified = match recovered_k {
        Some(k) => k == secret_k && curve.mul(&mut verify_ops, g, k) == target_q,
        None => false,
    };

    let base_gae = fb.base_ops.total_gae();
    let table_gae = table.table_ops.total_gae();
    let rel_gae = rel_ops.total_gae();
    let total_gae = base_gae + table_gae + rel_gae;
    let sqrt_r = (r as f64).sqrt();
    let nt = fb.native_trace_tests as f64;
    IcSolveResult {
        arm: fb.arm,
        m,
        base_gae,
        table_gae,
        rel_gae,
        total_gae,
        native_trace_tests: fb.native_trace_tests,
        trials,
        probes,
        relations_found,
        rank: echelon.rank,
        lin_alg_ops: echelon.lin_alg_ops,
        verified,
        s_w0: (total_gae as f64) / sqrt_r,
        s_w01: (total_gae as f64 + 0.1 * nt) / sqrt_r,
        s_w1: (total_gae as f64 + 1.0 * nt) / sqrt_r,
    }
}

/// Matched negation-quotiented `W = 16` Pollard rho walk with exact verification.
pub fn run_negation_rho_solve<C: CurveGroup>(
    curve: &C,
    target_q: Point,
    secret_k: u64,
    walk_seed: u64,
) -> (u64, f64, bool) {
    let r = curve.subgroup_order();
    let g = curve.generator();
    let mut ops = GroupOps::default();
    let mut rng = SplitMix64::new(walk_seed);

    let mut branches = Vec::with_capacity(16);
    for _ in 0..16 {
        let ca = rng.gen_range(r - 1) + 1;
        let cb = rng.gen_range(r - 1) + 1;
        let pg = curve.mul(&mut ops, g, ca);
        let pq = curve.mul(&mut ops, target_q, cb);
        let pt = curve.add(&mut ops, pg, pq);
        branches.push((pt, ca, cb));
    }

    let mut visited: HashMap<u64, (u64, u64, u64)> = HashMap::with_capacity(4096);
    let mut a = rng.gen_range(r - 1) + 1;
    let mut b = rng.gen_range(r - 1) + 1;
    let init_g = curve.mul(&mut ops, g, a);
    let init_q = curve.mul(&mut ops, target_q, b);
    let mut cur = curve.add(&mut ops, init_g, init_q);
    let (c0, neg0) = curve.canonical_neg(cur);
    if neg0 {
        a = (r - a) % r;
        b = (r - b) % r;
    }
    cur = c0;

    let mut prev_x = u64::MAX;
    let mut recovered: Option<u64> = None;
    let limit = ((r as f64).sqrt() * 24.0) as u64 + 2048;

    for _step in 0..limit {
        if !cur.inf {
            if let Some(&(vy, va, vb)) = visited.get(&cur.x) {
                // Either cur == visited (vy == cur.y) or cur == -visited.
                let (da, db) = if cur.y == vy {
                    ((a + r - va) % r, (vb + r - b) % r)
                } else {
                    ((a + va) % r, (r - (b + vb) % r) % r)
                };
                if db != 0 {
                    let k = ((da as u128 * mod_inv_u64(db, r) as u128) % r as u128) as u64;
                    let mut vops = GroupOps::default();
                    if curve.mul(&mut vops, g, k) == target_q {
                        recovered = Some(k);
                        break;
                    }
                }
                // Fruitless collision or 2-cycle: escape by fresh random restart.
                a = rng.gen_range(r - 1) + 1;
                b = rng.gen_range(r - 1) + 1;
                let rg = curve.mul(&mut ops, g, a);
                let rq = curve.mul(&mut ops, target_q, b);
                cur = curve.add(&mut ops, rg, rq);
                let (cn, ng) = curve.canonical_neg(cur);
                if ng {
                    a = (r - a) % r;
                    b = (r - b) % r;
                }
                cur = cn;
                prev_x = u64::MAX;
                continue;
            }
            visited.insert(cur.x, (cur.y, a, b));
        }

        let br = if cur.inf { 0 } else { (cur.x & 15) as usize };
        let (r_pt, ra, rb) = branches[br];
        let next = curve.add(&mut ops, cur, r_pt);
        let mut na = (a + ra) % r;
        let mut nb = (b + rb) % r;
        let (cn, ng) = curve.canonical_neg(next);
        if ng {
            na = (r - na) % r;
            nb = (r - nb) % r;
        }
        // Detect immediate 2-cycle on negation quotient and escape via doubling.
        if !cn.inf && cn.x == prev_x {
            let esc = curve.double(&mut ops, cur);
            let mut ea = (2 * a) % r;
            let mut eb = (2 * b) % r;
            let (ce, nge) = curve.canonical_neg(esc);
            if nge {
                ea = (r - ea) % r;
                eb = (r - eb) % r;
            }
            prev_x = cur.x;
            cur = ce;
            a = ea;
            b = eb;
        } else {
            prev_x = cur.x;
            cur = cn;
            a = na;
            b = nb;
        }
    }

    let verified = recovered == Some(secret_k);
    let gae = ops.total_gae();
    let s = (gae as f64) / (r as f64).sqrt();
    (gae, s, verified)
}

/// Paired geometric mean and 95% percentile bootstrap CI over per-repeat ratios `num[i] / den[i]`.
pub fn paired_ratio_bootstrap(
    num: &[f64],
    den: &[f64],
    resamples: usize,
    seed: u64,
) -> (f64, f64, f64) {
    assert_eq!(num.len(), den.len());
    let n = num.len();
    assert!(n > 0);
    let logs: Vec<f64> = num
        .iter()
        .zip(den.iter())
        .map(|(&a, &b)| (a / b).ln())
        .collect();
    let mean_log: f64 = logs.iter().sum::<f64>() / (n as f64);
    let geom = mean_log.exp();

    let mut rng = SplitMix64::new(seed);
    let mut boots = Vec::with_capacity(resamples);
    for _ in 0..resamples {
        let mut acc = 0.0;
        for _ in 0..n {
            let idx = (rng.next_u64() as usize) % n;
            acc += logs[idx];
        }
        boots.push((acc / (n as f64)).exp());
    }
    boots.sort_by(|a, b| a.total_cmp(b));
    let lo_idx = ((resamples as f64) * 0.025).floor() as usize;
    let hi_idx = (((resamples as f64) * 0.975).ceil() as usize).min(resamples - 1);
    (geom, boots[lo_idx], boots[hi_idx])
}
