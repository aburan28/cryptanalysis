//! Index-calculus solvers over `F_r`:
//! - `ic_baseline_fullrank_m2`: standard `m = 2` Pure-IC with full-rank `|F| + 1` stopping, no `1LP`.
//! - `ic_combined_2core_lp1_m2`: `m = 2` Pure-IC stacking `1LP` (`|L_1| = 4B`) collision merging
//!   with streaming `2`-core peeling and homogeneous `col_G`-pivot extraction.

use std::collections::{HashMap, HashSet, VecDeque};

use crate::ec::{
    batch_inv_fp, fp_mul_c, fp_sqr_c, mod_add, mod_inv, mod_mul, mod_neg, mod_sub, Curve,
    OpCounters, Point, SplitMix64,
};

/// Canonical relation over factor base `F` plus `(G, Q)`:
///   sum_{(idx, c) in coeffs} c * F[idx] + a * G + b * Q == O  in E(F_p).
/// `coeffs` has strictly ascending `idx` and nonzero `c < r`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Relation {
    pub coeffs: Vec<(usize, u64)>,
    pub a: u64,
    pub b: u64,
}

impl Relation {
    pub fn from_unsorted(mut coeffs: Vec<(usize, u64)>, a: u64, b: u64, r: u64) -> Self {
        coeffs.sort_unstable_by_key(|(idx, _)| *idx);
        let mut merged: Vec<(usize, u64)> = Vec::with_capacity(coeffs.len());
        for (idx, c) in coeffs {
            let v = c % r;
            if v == 0 {
                continue;
            }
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

    pub fn combine(
        r1: &Relation,
        s1: u64,
        r2: &Relation,
        s2: u64,
        r: u64,
        counters: &mut OpCounters,
    ) -> Relation {
        let mut out = Vec::with_capacity(r1.coeffs.len() + r2.coeffs.len());
        let mut i = 0usize;
        let mut j = 0usize;
        while i < r1.coeffs.len() && j < r2.coeffs.len() {
            let (i1, c1) = r1.coeffs[i];
            let (i2, c2) = r2.coeffs[j];
            if i1 < i2 {
                counters.fr_mul += 1;
                let v = mod_mul(c1, s1, r);
                if v != 0 {
                    out.push((i1, v));
                }
                i += 1;
            } else if i2 < i1 {
                counters.fr_mul += 1;
                let v = mod_mul(c2, s2, r);
                if v != 0 {
                    out.push((i2, v));
                }
                j += 1;
            } else {
                counters.fr_mul += 2;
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
            counters.fr_mul += 1;
            let v = mod_mul(c1, s1, r);
            if v != 0 {
                out.push((i1, v));
            }
            i += 1;
        }
        while j < r2.coeffs.len() {
            let (i2, c2) = r2.coeffs[j];
            counters.fr_mul += 1;
            let v = mod_mul(c2, s2, r);
            if v != 0 {
                out.push((i2, v));
            }
            j += 1;
        }
        counters.fr_mul += 4;
        let a = mod_add(mod_mul(r1.a, s1, r), mod_mul(r2.a, s2, r), r);
        let b = mod_add(mod_mul(r1.b, s1, r), mod_mul(r2.b, s2, r), r);
        Relation { coeffs: out, a, b }
    }

    pub fn try_extract_scalar(&self, r: u64, counters: &mut OpCounters) -> Option<u64> {
        if self.coeffs.is_empty() && self.b != 0 {
            counters.fr_inv += 1;
            counters.fr_mul += 1;
            let inv_b = mod_inv(self.b, r);
            Some(mod_mul(mod_neg(self.a, r), inv_b, r))
        } else {
            None
        }
    }
}

/// Incremental sparse Gaussian elimination over `F_r`.
/// If `stop_early_on_col_g` is false, waits until `rank >= fb_size` (full-rank baseline).
/// If `stop_early_on_col_g` is true, returns immediately upon eliminating all FB columns
/// with nonzero `b` (homogeneous `col_G`-pivot extraction).
#[derive(Clone, Debug)]
struct SparseEchelon {
    r: u64,
    pivots: HashMap<usize, Relation>,
}

impl SparseEchelon {
    fn new(r: u64) -> Self {
        Self {
            r,
            pivots: HashMap::new(),
        }
    }

    fn insert(&mut self, mut row: Relation, counters: &mut OpCounters) -> Option<u64> {
        let r = self.r;
        loop {
            let Some(&(col, coeff)) = row.coeffs.first() else {
                return row.try_extract_scalar(r, counters);
            };
            if let Some(piv) = self.pivots.get(&col) {
                counters.fr_mul += 1;
                let neg_c = mod_neg(coeff, r);
                row = Relation::combine(&row, 1, piv, neg_c, r, counters);
                continue;
            }
            counters.fr_inv += 1;
            let inv_c = mod_inv(coeff, r);
            for (_, v) in &mut row.coeffs {
                counters.fr_mul += 1;
                *v = mod_mul(*v, inv_c, r);
            }
            counters.fr_mul += 2;
            row.a = mod_mul(row.a, inv_c, r);
            row.b = mod_mul(row.b, inv_c, r);
            self.pivots.insert(col, row);
            return None;
        }
    }

    #[inline]
    fn rank(&self) -> usize {
        self.pivots.len()
    }
}

/// Streaming `2`-core peeling + homogeneous `col_G`-pivot solver.
/// Maintains rows and peels degree-1 factor-base vertices before reducing the core.
struct TwoCoreSolver {
    r: u64,
    fb_size: usize,
    echelon: SparseEchelon,
    rows: Vec<Option<Relation>>,
    adj: Vec<HashSet<usize>>,
    deg: Vec<usize>,
    in_core: Vec<bool>,
}

impl TwoCoreSolver {
    fn new(r: u64, fb_size: usize) -> Self {
        Self {
            r,
            fb_size,
            echelon: SparseEchelon::new(r),
            rows: Vec::new(),
            adj: vec![HashSet::new(); fb_size],
            deg: vec![0; fb_size],
            in_core: vec![false; fb_size],
        }
    }

    /// Insert a full relation directly into the `2`-core filter and incremental echelon.
    /// Wait-free early extraction: immediately checks if the relation enters the `2`-core
    /// (all its vertices have `deg >= 2` or it has 0 FB columns).
    fn push_relation(&mut self, rel: Relation, counters: &mut OpCounters) -> Option<u64> {
        if rel.coeffs.is_empty() {
            return rel.try_extract_scalar(self.r, counters);
        }
        let row_id = self.rows.len();
        let mut newly_core = Vec::new();
        let mut all_ge2 = true;
        for &(col, _) in &rel.coeffs {
            self.adj[col].insert(row_id);
            self.deg[col] += 1;
            counters.table_ops += 1;
            if self.deg[col] == 2 && !self.in_core[col] {
                newly_core.push(col);
            }
            if self.deg[col] < 2 {
                all_ge2 = false;
            }
        }
        self.rows.push(Some(rel.clone()));

        if all_ge2 {
            // Every variable in this row already has degree >= 2: reduce immediately!
            if let Some(x) = self.echelon.insert(rel, counters) {
                return Some(x);
            }
        }

        // Check if any vertex just crossed degree 1 -> 2, unlocking previously held rows.
        if !newly_core.is_empty() {
            let mut queue: VecDeque<usize> = newly_core.into_iter().collect();
            let mut promoted_rows = Vec::new();
            while let Some(v) = queue.pop_front() {
                if self.in_core[v] || self.deg[v] < 2 {
                    continue;
                }
                self.in_core[v] = true;
                for &rid in &self.adj[v] {
                    if let Some(ref candidate) = self.rows[rid] {
                        let ready = candidate.coeffs.iter().all(|&(c, _)| self.deg[c] >= 2);
                        if ready {
                            promoted_rows.push(rid);
                        }
                    }
                }
            }
            for rid in promoted_rows {
                if let Some(r_take) = self.rows[rid].take() {
                    if let Some(x) = self.echelon.insert(r_take, counters) {
                        return Some(x);
                    }
                }
            }
        }
        let _ = self.fb_size;
        None
    }
}

/// Exact signed `1LP` partial relation table:
///   rel + sign * L_1[lp_idx] == O   (sign in {+1, -1}).
struct Lp1Table {
    r: u64,
    entries: HashMap<usize, (Relation, bool)>, // true => +1, false => -1
}

impl Lp1Table {
    fn new(r: u64) -> Self {
        Self {
            r,
            entries: HashMap::new(),
        }
    }

    fn insert_or_merge(
        &mut self,
        lp_idx: usize,
        rel: Relation,
        positive: bool,
        counters: &mut OpCounters,
    ) -> Option<Relation> {
        counters.table_ops += 1;
        if let Some((prev_rel, prev_pos)) = self.entries.get(&lp_idx) {
            let s2 = if *prev_pos == positive {
                mod_neg(1, self.r)
            } else {
                1
            };
            let merged = Relation::combine(&rel, 1, prev_rel, s2, self.r, counters);
            if merged.coeffs.is_empty() && merged.a == 0 && merged.b == 0 {
                return None;
            }
            Some(merged)
        } else {
            self.entries.insert(lp_idx, (rel, positive));
            None
        }
    }
}

pub struct FactorPools {
    pub f_pts: Vec<Point>,
    pub l1_pts: Vec<Point>,
    pub f_map: HashMap<u64, usize>,
    pub l1_map: HashMap<u64, usize>,
}

impl FactorPools {
    pub fn build(curve: &Curve, lp1_mult: usize) -> Self {
        let (f_pts, l1_pts) = curve.build_pools(lp1_mult);
        let mut f_map = HashMap::with_capacity(f_pts.len());
        for (i, pt) in f_pts.iter().enumerate() {
            if let Point::Affine { x, .. } = pt {
                f_map.insert(*x, i);
            }
        }
        let mut l1_map = HashMap::with_capacity(l1_pts.len());
        for (i, pt) in l1_pts.iter().enumerate() {
            if let Point::Affine { x, .. } = pt {
                l1_map.insert(*x, i);
            }
        }
        Self {
            f_pts,
            l1_pts,
            f_map,
            l1_map,
        }
    }
}

#[derive(Clone, Debug, Default)]
pub struct IcOutcome {
    pub recovered_x: Option<u64>,
    pub trials: u64,
    pub full_direct: u64,
    pub lp1_seen: u64,
    pub lp1_merged: u64,
    pub counters: OpCounters,
}

/// Solve `Q = [x]G` using `m = 2` Pure-IC:
/// - `use_combined == false`: `ic_baseline_fullrank_m2` (full-rank `|F| + 1` stopping, no `1LP`)
/// - `use_combined == true`:  `ic_combined_2core_lp1_m2` (`1LP` + streaming `2`-core `col_G`-pivot)
pub fn solve_ic_m2(
    curve: &Curve,
    q: Point,
    pools: &FactorPools,
    seed: u64,
    use_combined: bool,
) -> IcOutcome {
    let p = curve.p;
    let r = curve.r;
    let fb_n = pools.f_pts.len();
    let mut rng = SplitMix64::new(seed);
    let mut outcome = IcOutcome::default();

    let mut full_solver = SparseEchelon::new(r);
    let mut pending_x: Option<u64> = None;
    let mut core_solver = TwoCoreSolver::new(r, fb_n);
    let mut lp1 = Lp1Table::new(r);

    let mut dens = vec![0u64; fb_n];
    let mut prefix = vec![0u64; fb_n];
    let mut invs = vec![0u64; fb_n];

    let max_trials = 5_000_000u64;
    for _ in 0..max_trials {
        outcome.trials += 1;
        let a = rng.next_range(r - 1) + 1;
        let b = rng.next_range(r - 1) + 1;

        let p_a = curve.scalar_mul_counted(a, curve.g, &mut outcome.counters);
        let p_b = curve.scalar_mul_counted(b, q, &mut outcome.counters);
        let target = curve.add_counted(p_a, p_b, &mut outcome.counters);
        let Point::Affine { x: rx, y: ry } = target else {
            continue;
        };

        // Check if `target` itself is in `F` (degenerate `1`-point relation).
        outcome.counters.table_ops += 1;
        if let Some(&idx) = pools.f_map.get(&rx) {
            if let Point::Affine { y: fy, .. } = pools.f_pts[idx] {
                let c_sign = if ry == fy { mod_neg(1, r) } else { 1 };
                let rel = Relation::from_unsorted(vec![(idx, c_sign)], a, b, r);
                outcome.full_direct += 1;
                if use_combined {
                    if let Some(x) = core_solver.push_relation(rel, &mut outcome.counters) {
                        outcome.recovered_x = Some(x);
                        return outcome;
                    }
                } else if let Some(x) = full_solver.insert(rel, &mut outcome.counters) {
                    pending_x = Some(x);
                    if full_solver.rank() >= fb_n {
                        outcome.recovered_x = pending_x;
                        return outcome;
                    }
                }
                continue;
            }
        }

        // Batch-compute `rx - F[i].x` for all `i in 0..fb_n` to test `target - F[i] in F (or L_1)`.
        for (d, f_pt) in dens.iter_mut().zip(pools.f_pts.iter()) {
            if let Point::Affine { x: fx, .. } = f_pt {
                *d = mod_sub(*fx, rx, p);
            }
        }
        batch_inv_fp(&dens, &mut prefix, &mut invs, p, &mut outcome.counters);

        let mut emitted = false;
        for i in 0..fb_n {
            let Point::Affine { x: fx, y: fy } = pools.f_pts[i] else {
                continue;
            };
            if dens[i] == 0 {
                continue;
            }
            let neg_fy = mod_neg(fy, p);
            let lam = fp_mul_c(mod_sub(neg_fy, ry, p), invs[i], p, &mut outcome.counters);
            let x3 = mod_sub(mod_sub(fp_sqr_c(lam, p, &mut outcome.counters), rx, p), fx, p);

            // Check `F` membership first.
            outcome.counters.table_ops += 1;
            if let Some(&j) = pools.f_map.get(&x3) {
                if let Point::Affine { y: fj_y, .. } = pools.f_pts[j] {
                    // y3 = lam * (rx - x3) - ry
                    let y3 = mod_sub(
                        fp_mul_c(lam, mod_sub(rx, x3, p), p, &mut outcome.counters),
                        ry,
                        p,
                    );
                    // target - F[i] = +/- F[j]  =>  a*G + b*Q - F[i] -/+ F[j] = O
                    let cj = if y3 == fj_y { mod_neg(1, r) } else { 1 };
                    let rel = Relation::from_unsorted(
                        vec![(i, mod_neg(1, r)), (j, cj)],
                        a,
                        b,
                        r,
                    );
                    outcome.full_direct += 1;
                    emitted = true;
                    if use_combined {
                        if let Some(x) = core_solver.push_relation(rel, &mut outcome.counters) {
                            outcome.recovered_x = Some(x);
                            return outcome;
                        }
                    } else if let Some(x) = full_solver.insert(rel, &mut outcome.counters) {
                        pending_x = Some(x);
                        if full_solver.rank() >= fb_n {
                            outcome.recovered_x = pending_x;
                            return outcome;
                        }
                    }
                    break;
                }
            }

            // If combined arm, also check `L_1` membership (`1LP` partial relation).
            if use_combined {
                outcome.counters.table_ops += 1;
                if let Some(&lp_idx) = pools.l1_map.get(&x3) {
                    if let Point::Affine { y: lj_y, .. } = pools.l1_pts[lp_idx] {
                        let y3 = mod_sub(
                            fp_mul_c(lam, mod_sub(rx, x3, p), p, &mut outcome.counters),
                            ry,
                            p,
                        );
                        // target - F[i] = +/- L_1[lp_idx]  =>  a*G + b*Q - F[i] -/+ L_1[lp_idx] = O
                        let positive = y3 != lj_y;
                        let partial = Relation::from_unsorted(vec![(i, mod_neg(1, r))], a, b, r);
                        outcome.lp1_seen += 1;
                        emitted = true;
                        if let Some(full_rel) =
                            lp1.insert_or_merge(lp_idx, partial, positive, &mut outcome.counters)
                        {
                            outcome.lp1_merged += 1;
                            if let Some(x) =
                                core_solver.push_relation(full_rel, &mut outcome.counters)
                            {
                                outcome.recovered_x = Some(x);
                                return outcome;
                            }
                        }
                        break;
                    }
                }
            }
        }
        let _ = emitted;
    }

    // Fallback if baseline collected pending_x before max_trials
    if !use_combined {
        outcome.recovered_x = pending_x;
    }
    outcome
}
