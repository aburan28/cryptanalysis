//! Part 3 — End-to-End Cold Prime-Field ECDLP Benchmark (`16b, 18b, 20b, 22b`,
//! `32` cold targets/rung = `16` Stream A + `16` Stream A', `512` cold solves, `100%` verified `[k]G == Q`):
//!   (1) `p1553_det_bisect_ic` (`m = 5` `L(3O)` determinant + `Query2P1` `5 * ceil(log2 B)` bisection Pure-IC)
//!   (2) `krylov_two_trans_ic` (`ECDLP-IDEA-056` Shared-Module Block-Krylov Two-Transition Pure-IC)
//!   (3) `m5_asym_3_2_mitm` (engineered `m = 5 (3+2)` MITM + streaming `2`-core `col_G`-pivot Pure-IC baseline)
//!   (4) `cyclefree_pollard_rho` (`W = 16`, `R_steps = 32` Montgomery-batched DP Pollard rho)

use std::collections::{HashMap, HashSet, VecDeque};
use std::mem::size_of;
use std::time::Instant;

use crate::ec_fp::{
    batch_inv_fp, fp_mul_c, fp_sqr_c, median_u64, mod_add, mod_inv, mod_mul, mod_neg, mod_sub,
    ols_slope, poly_gcd_counted, sealed_e2e_curves, Curve, OpCounters, Point, SplitMix64,
};
use crate::part1_p1553::{bisect_query2p1_elliptic, eval_p1553_det_r_counted, DyadicPairIndex};
use crate::part2_krylov::{
    bosma_lenstra_lift_from_gcd, build_transition2_norm_poly, ImplicitTransitionModule,
};

// ============================================================================
// Shared Streaming `2`-Core Peeling + Homogeneous `col_G`-Pivot `F_r` Solver
// ============================================================================

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct LinearRelation {
    pub coeffs: Vec<(usize, u64)>,
    pub a: u64, // coefficient of G
    pub b: u64, // coefficient of Q (`sum c_i log(F_i) == a + b * x_secret (mod r)`)
}

impl LinearRelation {
    /// From equation `sum_t sign_t * F[idx_t] == [a]G + [b]Q`:
    /// `sum_t sign_t * log(F[idx_t]) - a - b * x == 0 (mod r)`.
    pub fn from_signed_terms(terms: &[(usize, i64)], a: u64, b: u64, r: u64) -> Self {
        let mut coeffs: Vec<(usize, u64)> = Vec::with_capacity(terms.len());
        for &(idx, s) in terms {
            if s == 0 {
                continue;
            }
            let c = if s > 0 {
                (s as u64) % r
            } else {
                mod_neg(((-s) as u64) % r, r)
            };
            if c != 0 {
                coeffs.push((idx, c));
            }
        }
        coeffs.sort_unstable_by_key(|(idx, _)| *idx);
        let mut merged: Vec<(usize, u64)> = Vec::with_capacity(coeffs.len());
        for (idx, c) in coeffs {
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
            a: mod_neg(a % r, r),
            b: mod_neg(b % r, r),
        }
    }

    pub fn combine(
        r1: &LinearRelation,
        s1: u64,
        r2: &LinearRelation,
        s2: u64,
        r: u64,
        counters: &mut OpCounters,
    ) -> LinearRelation {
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
        LinearRelation { coeffs: out, a, b }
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

struct SparseEchelon {
    r: u64,
    pivots: HashMap<usize, LinearRelation>,
    col_g_piv: Option<LinearRelation>,
}

impl SparseEchelon {
    fn new(r: u64) -> Self {
        Self {
            r,
            pivots: HashMap::new(),
            col_g_piv: None,
        }
    }

    fn insert(&mut self, mut row: LinearRelation, counters: &mut OpCounters) -> Option<u64> {
        let r = self.r;
        loop {
            let Some(&(col, coeff)) = row.coeffs.first() else {
                // All FB columns eliminated: `row.a + row.b * x == 0 (mod r)`!
                if row.b != 0 {
                    return row.try_extract_scalar(r, counters);
                }
                if row.a != 0 && self.col_g_piv.is_none() {
                    self.col_g_piv = Some(row);
                }
                return None;
            };
            if let Some(piv) = self.pivots.get(&col) {
                counters.fr_mul += 1;
                let neg_c = mod_neg(coeff, r);
                row = LinearRelation::combine(&row, 1, piv, neg_c, r, counters);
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
}

/// Streaming `2`-core peeling + homogeneous `col_G`-pivot `F_r` solver.
pub struct TwoCoreColGSolver {
    r: u64,
    echelon: SparseEchelon,
    rows: Vec<Option<LinearRelation>>,
    adj: Vec<HashSet<usize>>,
    deg: Vec<usize>,
    in_core: Vec<bool>,
}

impl TwoCoreColGSolver {
    pub fn new(r: u64, fb_size: usize) -> Self {
        Self {
            r,
            echelon: SparseEchelon::new(r),
            rows: Vec::new(),
            adj: vec![HashSet::new(); fb_size],
            deg: vec![0; fb_size],
            in_core: vec![false; fb_size],
        }
    }

    pub fn push_relation(&mut self, rel: LinearRelation, counters: &mut OpCounters) -> Option<u64> {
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
        self.rows.push(Some(rel));

        if all_ge2 {
            if let Some(r_take) = self.rows[row_id].take() {
                if let Some(x) = self.echelon.insert(r_take, counters) {
                    return Some(x);
                }
            }
        }

        if !newly_core.is_empty() {
            let mut queue: VecDeque<usize> = newly_core.into_iter().collect();
            let mut promoted = Vec::new();
            while let Some(v) = queue.pop_front() {
                if self.in_core[v] || self.deg[v] < 2 {
                    continue;
                }
                self.in_core[v] = true;
                for &rid in &self.adj[v] {
                    if let Some(ref cand) = self.rows[rid] {
                        if cand.coeffs.iter().all(|&(c, _)| self.deg[c] >= 2) {
                            promoted.push(rid);
                        }
                    }
                }
            }
            for rid in promoted {
                if let Some(r_take) = self.rows[rid].take() {
                    if let Some(x) = self.echelon.insert(r_take, counters) {
                        return Some(x);
                    }
                }
            }
        }
        None
    }
}

#[derive(Clone, Debug, Default)]
pub struct ColdSolveOutcome {
    pub recovered_k: Option<u64>,
    pub total_wall_ns: u64,
    pub tb_wall_ns: u64,
    pub sr_wall_ns: u64,
    pub la_wall_ns: u64,
    pub tb_counters: OpCounters,
    pub sr_counters: OpCounters,
    pub la_counters: OpCounters,
    pub trials_or_steps: u64,
    pub relations_found: u64,
    pub fb_size: usize,
    pub state_bytes_est: usize,
}

impl ColdSolveOutcome {
    #[inline]
    pub fn total_ops30(&self) -> u64 {
        self.tb_counters.ops30() + self.sr_counters.ops30() + self.la_counters.ops30()
    }
}

// ============================================================================
// Arm 1: `p1553_det_bisect_ic` (`m = 5` `L(3O)` determinant + `Query2P1` bisection Pure-IC)
// ============================================================================

pub fn solve_p1553_det_bisect_ic(curve: &Curve, q: Point, seed: u64) -> ColdSolveOutcome {
    let t_all = Instant::now();
    let p = curve.p;
    let r = curve.r;
    // Per-colour unsigned deck size `B_c = max(3, round(0.30 * p^{1/5}))` -> signed leaf deck `2 * B_c`,
    // total factor-base unknowns `|F| = 5 * B_c` (`15, 20, 25, 30` at `16b, 18b, 20b, 22b`).
    let bc = (((p as f64).powf(0.20) * 0.30).round() as usize).max(3);
    let fb_total = 5 * bc;
    let signed_b = 2 * bc;

    let mut out = ColdSolveOutcome {
        fb_size: fb_total,
        ..Default::default()
    };

    let t_tb = Instant::now();
    let fb_pts = curve.canonical_points(fb_total);
    let mut signed_decks: [Vec<(u64, u64)>; 5] = Default::default();
    let mut signed_meta: [Vec<(usize, i64)>; 5] = Default::default();
    for c in 0..5 {
        let mut d_pts = Vec::with_capacity(signed_b);
        let mut d_meta = Vec::with_capacity(signed_b);
        for j in 0..bc {
            let fb_idx = c * bc + j;
            let (x, y) = fb_pts[fb_idx];
            d_pts.push((x, y));
            d_meta.push((fb_idx, 1));
            d_pts.push((x, mod_neg(y, p)));
            d_meta.push((fb_idx, -1));
        }
        signed_decks[c] = d_pts;
        signed_meta[c] = d_meta;
    }

    let idx12 = DyadicPairIndex::build(curve, signed_decks[0].clone(), signed_decks[1].clone());
    let idx34 = DyadicPairIndex::build(curve, signed_decks[2].clone(), signed_decks[3].clone());
    out.tb_counters.table_ops += idx12.build_ops30 + idx34.build_ops30;
    out.state_bytes_est =
        (idx12.total_stored_entries + idx34.total_stored_entries) * size_of::<(u64, u64)>();
    out.tb_wall_ns = t_tb.elapsed().as_nanos() as u64;

    let fb_x_set: HashSet<u64> = fb_pts.iter().map(|&(x, _)| x).collect();
    let mut solver = TwoCoreColGSolver::new(r, fb_total);
    let mut rng = SplitMix64::new(seed);
    let mut terms_buf = Vec::with_capacity(5);

    let max_trials = 50_000u64;
    for _ in 0..max_trials {
        let t_sr = Instant::now();
        let a = rng.next_range(r - 1) + 1;
        let b_sc = rng.next_range(r - 1) + 1;
        let r_pt = curve.add_counted(
            curve.scalar_mul_counted(a, curve.g, &mut out.sr_counters),
            curve.scalar_mul_counted(b_sc, q, &mut out.sr_counters),
            &mut out.sr_counters,
        );
        out.trials_or_steps += 1;
        let Point::Affine { x: rx, y: ry } = r_pt else {
            out.sr_wall_ns += t_sr.elapsed().as_nanos() as u64;
            continue;
        };
        // Enforce checked pairwise-disjoint stratum (`-R not in \bigcup F_c`)
        if fb_x_set.contains(&rx) {
            out.sr_wall_ns += t_sr.elapsed().as_nanos() as u64;
            continue;
        }

        if let Some((w_idx, _q_cnt)) = bisect_query2p1_elliptic(
            curve,
            (rx, ry),
            &idx12,
            &idx34,
            &signed_decks[4],
            signed_b,
            &mut out.sr_counters,
        ) {
            let rec_pts = [
                signed_decks[0][w_idx[0]],
                signed_decks[1][w_idx[1]],
                signed_decks[2][w_idx[2]],
                signed_decks[3][w_idx[3]],
                signed_decks[4][w_idx[4]],
            ];
            let neg_r = (rx, mod_neg(ry, p));
            // Verify L(3O) 6x6 complement-divisor determinant identity AND curve sum
            let det_v = eval_p1553_det_r_counted(&rec_pts, neg_r, p, &mut out.sr_counters);
            if det_v == 0 {
                let mut check_sum = Point::Infinity;
                for &(px, py) in &rec_pts {
                    check_sum =
                        curve.add_counted(check_sum, Point::Affine { x: px, y: py }, &mut out.sr_counters);
                }
                if check_sum == (Point::Affine { x: rx, y: ry }) {
                    terms_buf.clear();
                    for c in 0..5 {
                        terms_buf.push(signed_meta[c][w_idx[c]]);
                    }
                    let rel = LinearRelation::from_signed_terms(&terms_buf, a, b_sc, r);
                    out.relations_found += 1;
                    out.sr_wall_ns += t_sr.elapsed().as_nanos() as u64;

                    let t_la = Instant::now();
                    let maybe_k = solver.push_relation(rel, &mut out.la_counters);
                    out.la_wall_ns += t_la.elapsed().as_nanos() as u64;
                    if let Some(k) = maybe_k {
                        out.recovered_k = Some(k);
                        out.total_wall_ns = t_all.elapsed().as_nanos() as u64;
                        return out;
                    }
                    continue;
                }
            }
        }
        out.sr_wall_ns += t_sr.elapsed().as_nanos() as u64;
    }
    out.total_wall_ns = t_all.elapsed().as_nanos() as u64;
    out
}

// ============================================================================
// Arm 2: `krylov_two_trans_ic` (`ECDLP-IDEA-056` Block-Krylov Two-Transition Pure-IC)
// ============================================================================

pub fn solve_krylov_two_trans_ic(curve: &Curve, q: Point, seed: u64) -> ColdSolveOutcome {
    let t_all = Instant::now();
    let p = curve.p;
    let r = curve.r;
    // Focal `ECDLP-IDEA-056` base size `L = max(6, round(p^{0.20}))` (`9, 12, 16, 21` at `16..22b`).
    let l_sz = ((p as f64).powf(0.20).round() as usize).max(6);

    let mut out = ColdSolveOutcome {
        fb_size: l_sz,
        ..Default::default()
    };

    let t_tb = Instant::now();
    let fb = curve.canonical_points(l_sz);
    let m1_mod = ImplicitTransitionModule::build_from_fb(curve, &fb, &mut out.tb_counters);
    let mu1 = m1_mod.extract_minpoly_wiedemann(seed ^ 0x0056_BEEF, &mut out.tb_counters);
    out.state_bytes_est = m1_mod.blocks.len() * size_of::<u64>() * 3 + mu1.len() * size_of::<u64>();
    out.tb_wall_ns = t_tb.elapsed().as_nanos() as u64;

    let mut solver = TwoCoreColGSolver::new(r, l_sz);
    let mut rng = SplitMix64::new(seed);
    let mut terms_buf = Vec::with_capacity(4);

    let max_trials = 80_000u64;
    for _ in 0..max_trials {
        let t_sr0 = Instant::now();
        let a = rng.next_range(r - 1) + 1;
        let b_sc = rng.next_range(r - 1) + 1;
        let r_pt = curve.add_counted(
            curve.scalar_mul_counted(a, curve.g, &mut out.sr_counters),
            curve.scalar_mul_counted(b_sc, q, &mut out.sr_counters),
            &mut out.sr_counters,
        );
        out.trials_or_steps += 1;
        let Point::Affine { x: rx, y: ry } = r_pt else {
            out.sr_wall_ns += t_sr0.elapsed().as_nanos() as u64;
            continue;
        };

        // Pick one fourth-point shift P_4 in F (`W = R - P_4`), form Transition-2 norm N_2(z; w),
        // intersect via `gcd(\mu_{M_1}(z), N_2(z; w))`, and lift via Bosma-Lenstra y-sign recovery!
        let i4 = (rng.next_range(l_sz as u64)) as usize;
        let s4 = if (rng.next_u64() & 1) == 0 { 1i64 } else { -1i64 };
        let p4_neg = Point::Affine {
            x: fb[i4].0,
            y: if s4 > 0 { mod_neg(fb[i4].1, p) } else { fb[i4].1 },
        };
        let w_aff = curve.add_counted(Point::Affine { x: rx, y: ry }, p4_neg, &mut out.sr_counters);
        let Point::Affine { x: wx, y: wy } = w_aff else {
            out.sr_wall_ns += t_sr0.elapsed().as_nanos() as u64;
            continue;
        };

        let n2 = build_transition2_norm_poly(curve, &fb, (wx, wy), &mut out.sr_counters);
        let gcd_p = poly_gcd_counted(&mu1, &n2, p, &mut out.sr_counters);
        if gcd_p.len() <= 1 {
            out.sr_wall_ns += t_sr0.elapsed().as_nanos() as u64;
            continue;
        }

        let witnesses =
            bosma_lenstra_lift_from_gcd(curve, &fb, &m1_mod, &gcd_p, (wx, wy), &mut out.sr_counters);
        out.sr_wall_ns += t_sr0.elapsed().as_nanos() as u64;

        for (i1, s1, i2, s2, i3, s3) in witnesses {
            terms_buf.clear();
            terms_buf.push((i1, s1));
            terms_buf.push((i2, s2));
            terms_buf.push((i3, s3));
            terms_buf.push((i4, s4));
            let rel = LinearRelation::from_signed_terms(&terms_buf, a, b_sc, r);
            out.relations_found += 1;

            let t_la = Instant::now();
            let maybe_k = solver.push_relation(rel, &mut out.la_counters);
            out.la_wall_ns += t_la.elapsed().as_nanos() as u64;
            if let Some(k) = maybe_k {
                out.recovered_k = Some(k);
                out.total_wall_ns = t_all.elapsed().as_nanos() as u64;
                return out;
            }
        }
    }
    out.total_wall_ns = t_all.elapsed().as_nanos() as u64;
    out
}

// ============================================================================
// Arm 3: `m5_asym_3_2_mitm` (Engineered `m = 5 (3+2)` MITM + `2`-Core `col_G` Pure-IC Baseline)
// ============================================================================

const BUILD_BATCH: usize = 128;
const FUSED_CHUNK: usize = 256;
const EMPTY_SLOT: u64 = u64::MAX;

#[derive(Clone, Copy, Debug)]
struct SumEntry {
    x: u32,
    y: u32,
    idx: [u16; 3],
    sgn: [i8; 3],
    len: u8,
}

#[derive(Clone, Copy, Debug)]
struct PendingAdd {
    x1: u64,
    y1: u64,
    x2: u64,
    y2: u64,
    idx: [u16; 3],
    sgn: [i8; 3],
    len: u8,
}

fn flush_pending_adds(
    curve: &Curve,
    batch: &mut Vec<PendingAdd>,
    dens: &mut Vec<u64>,
    prefix: &mut Vec<u64>,
    invs: &mut Vec<u64>,
    out: &mut Vec<SumEntry>,
    counters: &mut OpCounters,
) {
    let n = batch.len();
    if n == 0 {
        return;
    }
    let p = curve.p;
    dens.resize(n, 0);
    prefix.resize(n, 0);
    invs.resize(n, 0);
    for (i, item) in batch.iter().enumerate() {
        dens[i] = mod_sub(item.x2, item.x1, p);
    }
    batch_inv_fp(dens, prefix, invs, p, counters);
    for (i, item) in batch.iter().enumerate() {
        if dens[i] == 0 {
            let np = curve.add_counted(
                Point::Affine {
                    x: item.x1,
                    y: item.y1,
                },
                Point::Affine {
                    x: item.x2,
                    y: item.y2,
                },
                counters,
            );
            if let Point::Affine { x, y } = np {
                out.push(SumEntry {
                    x: x as u32,
                    y: y as u32,
                    idx: item.idx,
                    sgn: item.sgn,
                    len: item.len,
                });
            }
        } else {
            let lam = fp_mul_c(mod_sub(item.y2, item.y1, p), invs[i], p, counters);
            let x3 = mod_sub(mod_sub(fp_sqr_c(lam, p, counters), item.x1, p), item.x2, p);
            let y3 = mod_sub(
                fp_mul_c(lam, mod_sub(item.x1, x3, p), p, counters),
                item.y1,
                p,
            );
            out.push(SumEntry {
                x: x3 as u32,
                y: y3 as u32,
                idx: item.idx,
                sgn: item.sgn,
                len: item.len,
            });
        }
    }
    batch.clear();
}

fn build_ksum_list_batched(
    curve: &Curve,
    fb: &[(u64, u64)],
    k: usize,
    counters: &mut OpCounters,
) -> Vec<SumEntry> {
    let b = fb.len();
    let p = curve.p;
    let mut pairs = Vec::with_capacity(b * b);
    let mut batch: Vec<PendingAdd> = Vec::with_capacity(BUILD_BATCH);
    let mut dens = Vec::with_capacity(BUILD_BATCH);
    let mut prefix = Vec::with_capacity(BUILD_BATCH);
    let mut invs = Vec::with_capacity(BUILD_BATCH);

    for (i, &(x_i, y_i)) in fb.iter().enumerate() {
        for (j, &(x_j, y_j)) in fb.iter().enumerate().skip(i) {
            batch.push(PendingAdd {
                x1: x_i,
                y1: y_i,
                x2: x_j,
                y2: y_j,
                idx: [i as u16, j as u16, 0],
                sgn: [1, 1, 0],
                len: 2,
            });
            if batch.len() >= BUILD_BATCH {
                flush_pending_adds(
                    curve,
                    &mut batch,
                    &mut dens,
                    &mut prefix,
                    &mut invs,
                    &mut pairs,
                    counters,
                );
            }
            if j > i {
                batch.push(PendingAdd {
                    x1: x_i,
                    y1: y_i,
                    x2: x_j,
                    y2: mod_neg(y_j, p),
                    idx: [i as u16, j as u16, 0],
                    sgn: [1, -1, 0],
                    len: 2,
                });
                if batch.len() >= BUILD_BATCH {
                    flush_pending_adds(
                        curve,
                        &mut batch,
                        &mut dens,
                        &mut prefix,
                        &mut invs,
                        &mut pairs,
                        counters,
                    );
                }
            }
        }
    }
    flush_pending_adds(
        curve,
        &mut batch,
        &mut dens,
        &mut prefix,
        &mut invs,
        &mut pairs,
        counters,
    );
    if k == 2 {
        return pairs;
    }

    let mut triples = Vec::with_capacity(pairs.len() * (b / 2).max(4));
    for pe in &pairs {
        let j = pe.idx[1] as usize;
        let x1 = pe.x as u64;
        let y1 = pe.y as u64;
        for (kk, &(x_k, y_k)) in fb.iter().enumerate().skip(j) {
            batch.push(PendingAdd {
                x1,
                y1,
                x2: x_k,
                y2: y_k,
                idx: [pe.idx[0], pe.idx[1], kk as u16],
                sgn: [pe.sgn[0], pe.sgn[1], 1],
                len: 3,
            });
            if batch.len() >= BUILD_BATCH {
                flush_pending_adds(
                    curve,
                    &mut batch,
                    &mut dens,
                    &mut prefix,
                    &mut invs,
                    &mut triples,
                    counters,
                );
            }
            if kk > j {
                batch.push(PendingAdd {
                    x1,
                    y1,
                    x2: x_k,
                    y2: mod_neg(y_k, p),
                    idx: [pe.idx[0], pe.idx[1], kk as u16],
                    sgn: [pe.sgn[0], pe.sgn[1], -1],
                    len: 3,
                });
                if batch.len() >= BUILD_BATCH {
                    flush_pending_adds(
                        curve,
                        &mut batch,
                        &mut dens,
                        &mut prefix,
                        &mut invs,
                        &mut triples,
                        counters,
                    );
                }
            }
        }
    }
    flush_pending_adds(
        curve,
        &mut batch,
        &mut dens,
        &mut prefix,
        &mut invs,
        &mut triples,
        counters,
    );
    triples
}

#[inline]
fn fib_mix(x: u64) -> u64 {
    x.wrapping_mul(0x9E37_79B9_7F4A_7C15)
}

struct PackedOaHash {
    slots: Vec<u64>,
    mask: usize,
    entries: Vec<SumEntry>,
}

impl PackedOaHash {
    fn build(raw: Vec<SumEntry>, counters: &mut OpCounters) -> Self {
        let cap = (raw.len().saturating_mul(2)).next_power_of_two().max(16);
        let mask = cap - 1;
        let mut slots = vec![EMPTY_SLOT; cap];
        for (i, e) in raw.iter().enumerate() {
            counters.table_ops += 1;
            let key = e.x as u64;
            let mut slot = ((fib_mix(key) >> 32) as usize) & mask;
            loop {
                let s = slots[slot];
                if s == EMPTY_SLOT {
                    slots[slot] = (key << 32) | (i as u64);
                    break;
                }
                if (s >> 32) == key {
                    break;
                }
                slot = (slot + 1) & mask;
            }
        }
        Self {
            slots,
            mask,
            entries: raw,
        }
    }

    #[inline]
    fn get(&self, dx: u64, counters: &mut OpCounters) -> Option<&SumEntry> {
        counters.table_ops += 1;
        let mut slot = ((fib_mix(dx) >> 32) as usize) & self.mask;
        loop {
            let s = self.slots[slot];
            if s == EMPTY_SLOT {
                return None;
            }
            if (s >> 32) == dx {
                let idx = (s & 0xFFFF_FFFF) as usize;
                return Some(&self.entries[idx]);
            }
            slot = (slot + 1) & self.mask;
        }
    }

    #[inline]
    fn bytes_est(&self) -> usize {
        self.slots.capacity() * size_of::<u64>() + self.entries.capacity() * size_of::<SumEntry>()
    }
}

#[inline]
fn push_entry_terms(entry: &SumEntry, sign: i64, out: &mut Vec<(usize, i64)>) {
    for t in 0..(entry.len as usize) {
        out.push((entry.idx[t] as usize, sign * (entry.sgn[t] as i64)));
    }
}

pub fn solve_m5_asym_3_2_mitm(curve: &Curve, q: Point, seed: u64) -> ColdSolveOutcome {
    let t_all = Instant::now();
    let p = curve.p;
    let r = curve.r;
    let fb_b = ((p as f64).powf(0.20).round() as usize).max(6);
    let mut out = ColdSolveOutcome {
        fb_size: fb_b,
        ..Default::default()
    };

    let t_tb = Instant::now();
    let fb = curve.canonical_points(fb_b);
    let left_raw = build_ksum_list_batched(curve, &fb, 3, &mut out.tb_counters);
    let right_list = build_ksum_list_batched(curve, &fb, 2, &mut out.tb_counters);
    let left_table = PackedOaHash::build(left_raw, &mut out.tb_counters);
    out.state_bytes_est = left_table.bytes_est() + right_list.capacity() * size_of::<SumEntry>();
    out.tb_wall_ns = t_tb.elapsed().as_nanos() as u64;

    let mut solver = TwoCoreColGSolver::new(r, fb_b);
    let mut rng = SplitMix64::new(seed);
    let mut dens = vec![0u64; FUSED_CHUNK];
    let mut prefix = vec![0u64; FUSED_CHUNK];
    let mut invs = vec![0u64; FUSED_CHUNK];
    let mut terms_buf: Vec<(usize, i64)> = Vec::with_capacity(6);

    let max_trials = 80_000u64;
    for _ in 0..max_trials {
        let t_sr0 = Instant::now();
        let a = rng.next_range(r - 1) + 1;
        let b_sc = rng.next_range(r - 1) + 1;
        let r_pt = curve.add_counted(
            curve.scalar_mul_counted(a, curve.g, &mut out.sr_counters),
            curve.scalar_mul_counted(b_sc, q, &mut out.sr_counters),
            &mut out.sr_counters,
        );
        out.trials_or_steps += 1;
        let Point::Affine { x: rx, y: ry } = r_pt else {
            out.sr_wall_ns += t_sr0.elapsed().as_nanos() as u64;
            continue;
        };

        let mut start = 0usize;
        let mut sr_seg = t_sr0;
        while start < right_list.len() {
            let end = (start + FUSED_CHUNK).min(right_list.len());
            let len = end - start;
            for idx in 0..len {
                dens[idx] = mod_sub(right_list[start + idx].x as u64, rx, p);
            }
            batch_inv_fp(
                &dens[..len],
                &mut prefix[..len],
                &mut invs[..len],
                p,
                &mut out.sr_counters,
            );

            for idx in 0..len {
                let u = &right_list[start + idx];
                let ux = u.x as u64;
                let uy = u.y as u64;
                if dens[idx] == 0 {
                    // If u == R (`uy == ry`), then +u == R; if u == -R (`uy != ry`), then -u == R!
                    terms_buf.clear();
                    if uy == ry {
                        push_entry_terms(u, 1, &mut terms_buf);
                    } else {
                        push_entry_terms(u, -1, &mut terms_buf);
                    }
                    let rel = LinearRelation::from_signed_terms(&terms_buf, a, b_sc, r);
                    out.relations_found += 1;
                    out.sr_wall_ns += sr_seg.elapsed().as_nanos() as u64;

                    let t_la = Instant::now();
                    let solved = solver.push_relation(rel, &mut out.la_counters);
                    out.la_wall_ns += t_la.elapsed().as_nanos() as u64;
                    if let Some(k) = solved {
                        out.recovered_k = Some(k);
                        out.total_wall_ns = t_all.elapsed().as_nanos() as u64;
                        return out;
                    }
                    sr_seg = Instant::now();
                    continue;
                }

                // Compute D = R - U (`lam = (-uy - ry)/(ux - rx)`)
                let neg_uy = mod_neg(uy, p);
                let lam = fp_mul_c(mod_sub(neg_uy, ry, p), invs[idx], p, &mut out.sr_counters);
                let dx = mod_sub(mod_sub(fp_sqr_c(lam, p, &mut out.sr_counters), rx, p), ux, p);

                if let Some(l_entry) = left_table.get(dx, &mut out.sr_counters) {
                    let dy = mod_sub(
                        fp_mul_c(lam, mod_sub(rx, dx, p), p, &mut out.sr_counters),
                        ry,
                        p,
                    );
                    // `D = (dx, dy) == R - U`; if `l_entry == D` (`l_entry.y == dy`), `L + U == R`;
                    // if `l_entry == -D` (`l_entry.y == -dy`), `-L + U == R`!
                    let l_sign = if dy == (l_entry.y as u64) { 1 } else { -1 };
                    terms_buf.clear();
                    push_entry_terms(u, 1, &mut terms_buf);
                    push_entry_terms(l_entry, l_sign, &mut terms_buf);
                    let rel = LinearRelation::from_signed_terms(&terms_buf, a, b_sc, r);
                    out.relations_found += 1;
                    out.sr_wall_ns += sr_seg.elapsed().as_nanos() as u64;

                    let t_la = Instant::now();
                    let solved = solver.push_relation(rel, &mut out.la_counters);
                    out.la_wall_ns += t_la.elapsed().as_nanos() as u64;
                    if let Some(k) = solved {
                        out.recovered_k = Some(k);
                        out.total_wall_ns = t_all.elapsed().as_nanos() as u64;
                        return out;
                    }
                    sr_seg = Instant::now();
                }
            }
            start = end;
        }
        out.sr_wall_ns += sr_seg.elapsed().as_nanos() as u64;
    }
    out.total_wall_ns = t_all.elapsed().as_nanos() as u64;
    out
}

// ============================================================================
// Arm 4: `cyclefree_pollard_rho` (`W = 16`, `R_steps = 32` Montgomery-Batched DP Pollard Rho)
// ============================================================================

const RHO_W: usize = 16;
const RHO_STEPS: usize = 32;

#[derive(Clone, Copy, Debug)]
struct StepEntry {
    x: u64,
    y: u64,
    u: u64,
    v: u64,
}

#[inline]
fn branch_hash(x: u64) -> usize {
    let mut z = x.wrapping_mul(0x9E37_79B9_7F4A_7C15);
    z ^= z >> 30;
    (z as usize) & (RHO_STEPS - 1)
}

enum DpInsert {
    Inserted,
    FruitlessCycle,
    Recovered(u64),
}

/// Montgomery-batched multi-lane Shamir/Straus linear combinations `[u_i]G + [v_i]Q`
/// (`i = 0..lanes`), charging every single `F_p` mul, sqr, and batch inversion in `counters`!
fn batch_shamir_combinations(
    curve: &Curve,
    q: Point,
    us: &[u64],
    vs: &[u64],
    counters: &mut OpCounters,
) -> Vec<Point> {
    let n = us.len();
    assert_eq!(vs.len(), n);
    let g_plus_q = curve.add_counted(curve.g, q, counters);
    let max_val = us
        .iter()
        .chain(vs.iter())
        .copied()
        .max()
        .unwrap_or(1)
        .max(1);
    let nbits = 64 - max_val.leading_zeros();
    let p = curve.p;
    let a_coeff = curve.a;

    let mut acc = vec![Point::Infinity; n];
    let mut dens = vec![0u64; n];
    let mut prefix = vec![0u64; n];
    let mut invs = vec![0u64; n];

    for bit in (0..nbits).rev() {
        // 1. Batched doubling `acc[i] <- 2 * acc[i]` across all affine lanes with `y != 0`
        let mut any_dbl = false;
        for i in 0..n {
            dens[i] = match acc[i] {
                Point::Affine { y, .. } if y != 0 => {
                    any_dbl = true;
                    mod_add(y, y, p)
                }
                _ => 0,
            };
        }
        if any_dbl {
            batch_inv_fp(&dens, &mut prefix, &mut invs, p, counters);
            for i in 0..n {
                if let Point::Affine { x, y } = acc[i] {
                    if y == 0 {
                        acc[i] = Point::Infinity;
                    } else {
                        let x2 = fp_sqr_c(x, p, counters);
                        let num = mod_add(mod_add(mod_add(x2, x2, p), x2, p), a_coeff, p);
                        let lam = fp_mul_c(num, invs[i], p, counters);
                        let nx = mod_sub(mod_sub(fp_sqr_c(lam, p, counters), x, p), x, p);
                        let ny = mod_sub(fp_mul_c(lam, mod_sub(x, nx, p), p, counters), y, p);
                        acc[i] = Point::Affine { x: nx, y: ny };
                    }
                }
            }
        }

        // 2. Batched addition `acc[i] <- acc[i] + addend[i]` where `addend in {O, G, Q, G+Q}`
        let mut addends = vec![Point::Infinity; n];
        let mut any_chord = false;
        for i in 0..n {
            let ub = (us[i] >> bit) & 1;
            let vb = (vs[i] >> bit) & 1;
            let add_pt = match (ub, vb) {
                (0, 0) => Point::Infinity,
                (1, 0) => curve.g,
                (0, 1) => q,
                (1, 1) => g_plus_q,
                _ => unreachable!(),
            };
            addends[i] = add_pt;
            dens[i] = match (acc[i], add_pt) {
                (Point::Affine { x: x1, .. }, Point::Affine { x: x2, .. }) if x1 != x2 => {
                    any_chord = true;
                    mod_sub(x2, x1, p)
                }
                _ => 0,
            };
        }
        if any_chord {
            batch_inv_fp(&dens, &mut prefix, &mut invs, p, counters);
        }
        for i in 0..n {
            if addends[i] == Point::Infinity {
                continue;
            }
            if acc[i] == Point::Infinity {
                acc[i] = addends[i];
                continue;
            }
            if dens[i] != 0 {
                let (Point::Affine { x: x1, y: y1 }, Point::Affine { x: x2, y: y2 }) =
                    (acc[i], addends[i])
                else {
                    unreachable!()
                };
                let lam = fp_mul_c(mod_sub(y2, y1, p), invs[i], p, counters);
                let nx = mod_sub(mod_sub(fp_sqr_c(lam, p, counters), x1, p), x2, p);
                let ny = mod_sub(fp_mul_c(lam, mod_sub(x1, nx, p), p, counters), y1, p);
                acc[i] = Point::Affine { x: nx, y: ny };
            } else {
                acc[i] = curve.add_counted(acc[i], addends[i], counters);
            }
        }
    }
    acc
}

fn spawn_walker(
    curve: &Curve,
    q: Point,
    rng: &mut SplitMix64,
    counters: &mut OpCounters,
) -> (u64, u64, u64, u64) {
    for _ in 0..1_000 {
        let a = rng.next_range(curve.r - 1) + 1;
        let b = rng.next_range(curve.r - 1) + 1;
        let pts = batch_shamir_combinations(curve, q, &[a], &[b], counters);
        if let Point::Affine { x, y } = pts[0] {
            return (x, y, a, b);
        }
    }
    unreachable!("failed to spawn affine Pollard-rho walker")
}

pub fn solve_cyclefree_pollard_rho(curve: &Curve, q: Point, seed: u64) -> ColdSolveOutcome {
    let t_all = Instant::now();
    let mut out = ColdSolveOutcome::default();
    let mut rng = SplitMix64::new(seed);
    let p = curve.p;
    let r = curve.r;

    let t_tb = Instant::now();
    let mut steps = Vec::with_capacity(RHO_STEPS);
    while steps.len() < RHO_STEPS {
        let need = RHO_STEPS - steps.len();
        let us: Vec<u64> = (0..need).map(|_| rng.next_range(r - 1) + 1).collect();
        let vs: Vec<u64> = (0..need).map(|_| rng.next_range(r - 1) + 1).collect();
        let pts = batch_shamir_combinations(curve, q, &us, &vs, &mut out.tb_counters);
        for (idx, pt) in pts.into_iter().enumerate() {
            if let Point::Affine { x, y } = pt {
                steps.push(StepEntry {
                    x,
                    y,
                    u: us[idx],
                    v: vs[idx],
                });
            }
        }
    }
    out.tb_wall_ns = t_tb.elapsed().as_nanos() as u64;

    let t_sr = Instant::now();
    let dp_mask = (1u64 << curve.dp_bits) - 1;
    let max_trail = 20u64 * (1u64 << curve.dp_bits);

    let mut xs = [0u64; RHO_W];
    let mut ys = [0u64; RHO_W];
    let mut prev_xs = [u64::MAX; RHO_W];
    let mut a_s = [0u64; RHO_W];
    let mut b_s = [0u64; RHO_W];
    let mut trails = [0u64; RHO_W];

    {
        let init_a: Vec<u64> = (0..RHO_W).map(|_| rng.next_range(r - 1) + 1).collect();
        let init_b: Vec<u64> = (0..RHO_W).map(|_| rng.next_range(r - 1) + 1).collect();
        let init_pts =
            batch_shamir_combinations(curve, q, &init_a, &init_b, &mut out.sr_counters);
        for j in 0..RHO_W {
            if let Point::Affine { x, y } = init_pts[j] {
                xs[j] = x;
                ys[j] = y;
                a_s[j] = init_a[j];
                b_s[j] = init_b[j];
            } else {
                let (x, y, a, b) = spawn_walker(curve, q, &mut rng, &mut out.sr_counters);
                xs[j] = x;
                ys[j] = y;
                a_s[j] = a;
                b_s[j] = b;
            }
        }
    }

    let mut chosen = [0usize; RHO_W];
    let mut dens = [0u64; RHO_W];
    let mut prefix = [0u64; RHO_W];
    let mut invs = [0u64; RHO_W];
    let mut dp_table: HashMap<u64, (u64, u64, u64)> = HashMap::new();

    let max_rounds = 250_000u64;
    for _ in 0..max_rounds {
        for j in 0..RHO_W {
            let idx = branch_hash(xs[j]);
            chosen[j] = idx;
            dens[j] = mod_sub(steps[idx].x, xs[j], p);
        }
        batch_inv_fp(&dens, &mut prefix, &mut invs, p, &mut out.sr_counters);

        for j in 0..RHO_W {
            out.trials_or_steps += 1;
            let st = steps[chosen[j]];
            if dens[j] == 0 {
                let np = curve.add_counted(
                    Point::Affine { x: xs[j], y: ys[j] },
                    Point::Affine { x: st.x, y: st.y },
                    &mut out.sr_counters,
                );
                if let Point::Affine { x: nx, y: ny } = np {
                    prev_xs[j] = xs[j];
                    xs[j] = nx;
                    ys[j] = ny;
                    a_s[j] = mod_add(a_s[j], st.u, r);
                    b_s[j] = mod_add(b_s[j], st.v, r);
                } else {
                    let (nx, ny, na, nb) = spawn_walker(curve, q, &mut rng, &mut out.sr_counters);
                    xs[j] = nx;
                    ys[j] = ny;
                    prev_xs[j] = u64::MAX;
                    a_s[j] = na;
                    b_s[j] = nb;
                    trails[j] = 0;
                    continue;
                }
            } else {
                let lam = fp_mul_c(mod_sub(st.y, ys[j], p), invs[j], p, &mut out.sr_counters);
                let mut nx =
                    mod_sub(mod_sub(fp_sqr_c(lam, p, &mut out.sr_counters), xs[j], p), st.x, p);
                let mut ny = mod_sub(
                    fp_mul_c(lam, mod_sub(xs[j], nx, p), p, &mut out.sr_counters),
                    ys[j],
                    p,
                );
                let mut na = mod_add(a_s[j], st.u, r);
                let mut nb = mod_add(b_s[j], st.v, r);

                if nx == prev_xs[j] {
                    let neg_ry = mod_neg(st.y, p);
                    let lam_m =
                        fp_mul_c(mod_sub(neg_ry, ys[j], p), invs[j], p, &mut out.sr_counters);
                    nx = mod_sub(
                        mod_sub(fp_sqr_c(lam_m, p, &mut out.sr_counters), xs[j], p),
                        st.x,
                        p,
                    );
                    ny = mod_sub(
                        fp_mul_c(lam_m, mod_sub(xs[j], nx, p), p, &mut out.sr_counters),
                        ys[j],
                        p,
                    );
                    na = mod_sub(a_s[j], st.u, r);
                    nb = mod_sub(b_s[j], st.v, r);
                }

                prev_xs[j] = xs[j];
                xs[j] = nx;
                ys[j] = ny;
                a_s[j] = na;
                b_s[j] = nb;
            }

            trails[j] += 1;
            if (xs[j] & dp_mask) == 0 {
                out.sr_counters.table_ops += 1;
                let ins = if let Some(&(y0, a0, b0)) = dp_table.get(&xs[j]) {
                    let (a_eff, b_eff) = if ys[j] == y0 {
                        (a_s[j], b_s[j])
                    } else {
                        (mod_neg(a_s[j], r), mod_neg(b_s[j], r))
                    };
                    let db = mod_sub(b0, b_eff, r);
                    if db == 0 {
                        DpInsert::FruitlessCycle
                    } else {
                        let da = mod_sub(a_eff, a0, r);
                        out.sr_counters.fr_inv += 1;
                        out.sr_counters.fr_mul += 1;
                        DpInsert::Recovered(mod_mul(da, mod_inv(db, r), r))
                    }
                } else {
                    dp_table.insert(xs[j], (ys[j], a_s[j], b_s[j]));
                    DpInsert::Inserted
                };
                match ins {
                    DpInsert::Recovered(k) => {
                        out.recovered_k = Some(k);
                        out.relations_found = dp_table.len() as u64;
                        out.state_bytes_est = dp_table.len() * 32 + RHO_STEPS * size_of::<StepEntry>();
                        out.sr_wall_ns = t_sr.elapsed().as_nanos() as u64;
                        out.total_wall_ns = t_all.elapsed().as_nanos() as u64;
                        return out;
                    }
                    DpInsert::FruitlessCycle => {
                        let (nx, ny, na, nb) =
                            spawn_walker(curve, q, &mut rng, &mut out.sr_counters);
                        xs[j] = nx;
                        ys[j] = ny;
                        prev_xs[j] = u64::MAX;
                        a_s[j] = na;
                        b_s[j] = nb;
                        trails[j] = 0;
                    }
                    DpInsert::Inserted => {
                        trails[j] = 0;
                    }
                }
            } else if trails[j] >= max_trail {
                let (nx, ny, na, nb) = spawn_walker(curve, q, &mut rng, &mut out.sr_counters);
                xs[j] = nx;
                ys[j] = ny;
                prev_xs[j] = u64::MAX;
                a_s[j] = na;
                b_s[j] = nb;
                trails[j] = 0;
            }
        }
    }
    out.sr_wall_ns = t_sr.elapsed().as_nanos() as u64;
    out.total_wall_ns = t_all.elapsed().as_nanos() as u64;
    out
}

#[derive(Clone, Debug)]
pub struct E2eArmCell {
    pub bits: u32,
    pub p: u64,
    pub r_order: u64,
    pub stream: String,
    pub solver: String,
    pub targets: usize,
    pub verified: usize,
    pub fb_size: usize,
    pub median_ops30: u64,
    pub mean_ops30: f64,
    pub median_tb_ops30: u64,
    pub median_sr_ops30: u64,
    pub median_la_ops30: u64,
    pub median_wall_us: f64,
    pub mean_wall_us: f64,
    pub median_trials_or_steps: u64,
    pub median_relations: u64,
    pub state_bytes_est: usize,
}

#[derive(Clone, Debug)]
pub struct Part3E2eReport {
    pub total_solves: usize,
    pub total_verified: usize,
    pub cells: Vec<E2eArmCell>,
    pub pooled_median_ops30_by_solver_16_to_22b: Vec<(String, [u64; 4], [f64; 4], f64)>,
}

pub fn run_part3_e2e_benchmark(
    seed_a: u64,
    seed_ap: u64,
    targets_per_stream: usize,
) -> Part3E2eReport {
    let curves = sealed_e2e_curves();
    let solver_names = [
        "p1553_det_bisect_ic",
        "krylov_two_trans_ic",
        "m5_asym_3_2_mitm",
        "cyclefree_pollard_rho",
    ];
    let mut cells = Vec::new();
    let mut total_solves = 0usize;
    let mut total_verified = 0usize;

    // Also keep pooled per-(bits, solver) ops30 & wall_ns across Stream A + A' (`2 * targets_per_stream` = 32 targets)
    let mut pooled_ops: HashMap<(u32, String), Vec<u64>> = HashMap::new();
    let mut pooled_wall: HashMap<(u32, String), Vec<u64>> = HashMap::new();

    for (bits, curve) in &curves {
        for (stream_tag, domain_seed) in [("A", seed_a), ("A_prime", seed_ap)] {
            // Generate `targets_per_stream` deterministic blind target scalars `k^* in [2, r - 2]`
            let mut trng =
                SplitMix64::new(domain_seed ^ ((*bits as u64) << 24) ^ curve.p.wrapping_mul(17));
            let mut targets: Vec<(u64, Point)> = Vec::with_capacity(targets_per_stream);
            for _ in 0..targets_per_stream {
                let k_star = trng.next_range(curve.r - 3) + 2;
                let q = curve.scalar_mul_raw(k_star, curve.g);
                assert_ne!(q, Point::Infinity);
                targets.push((k_star, q));
            }

            for (s_idx, &s_name) in solver_names.iter().enumerate() {
                let mut ops_list = Vec::with_capacity(targets_per_stream);
                let mut tb_list = Vec::with_capacity(targets_per_stream);
                let mut sr_list = Vec::with_capacity(targets_per_stream);
                let mut la_list = Vec::with_capacity(targets_per_stream);
                let mut wall_list = Vec::with_capacity(targets_per_stream);
                let mut tr_list = Vec::with_capacity(targets_per_stream);
                let mut rel_list = Vec::with_capacity(targets_per_stream);
                let mut verified = 0usize;
                let mut fb_size = 0usize;
                let mut state_bytes = 0usize;

                for (t_idx, &(k_star, q)) in targets.iter().enumerate() {
                    let run_seed = domain_seed
                        ^ ((*bits as u64) << 32)
                        ^ ((s_idx as u64 + 1) << 16)
                        ^ (t_idx as u64 + 1);
                    let res = match s_idx {
                        0 => solve_p1553_det_bisect_ic(curve, q, run_seed),
                        1 => solve_krylov_two_trans_ic(curve, q, run_seed),
                        2 => solve_m5_asym_3_2_mitm(curve, q, run_seed),
                        3 => solve_cyclefree_pollard_rho(curve, q, run_seed),
                        _ => unreachable!(),
                    };
                    total_solves += 1;
                    if let Some(k_rec) = res.recovered_k {
                        let q_check = curve.scalar_mul_raw(k_rec, curve.g);
                        assert_eq!(
                            q_check, q,
                            "{s_name} at {bits}b ({stream_tag}, target {t_idx}) returned wrong DLP: {k_rec} vs {k_star}"
                        );
                        assert_eq!(k_rec, k_star);
                        verified += 1;
                        total_verified += 1;
                    } else {
                        panic!(
                            "{s_name} failed to recover DLP within cap at {bits}b ({stream_tag}, target {t_idx})"
                        );
                    }
                    fb_size = res.fb_size;
                    state_bytes = res.state_bytes_est;
                    let tot_ops = res.total_ops30();
                    ops_list.push(tot_ops);
                    tb_list.push(res.tb_counters.ops30());
                    sr_list.push(res.sr_counters.ops30());
                    la_list.push(res.la_counters.ops30());
                    wall_list.push(res.total_wall_ns);
                    tr_list.push(res.trials_or_steps);
                    rel_list.push(res.relations_found);

                    pooled_ops
                        .entry((*bits, s_name.to_string()))
                        .or_default()
                        .push(tot_ops);
                    pooled_wall
                        .entry((*bits, s_name.to_string()))
                        .or_default()
                        .push(res.total_wall_ns);
                }

                let n_f = targets_per_stream as f64;
                cells.push(E2eArmCell {
                    bits: *bits,
                    p: curve.p,
                    r_order: curve.r,
                    stream: stream_tag.to_string(),
                    solver: s_name.to_string(),
                    targets: targets_per_stream,
                    verified,
                    fb_size,
                    median_ops30: median_u64(&ops_list),
                    mean_ops30: (ops_list.iter().sum::<u64>() as f64) / n_f,
                    median_tb_ops30: median_u64(&tb_list),
                    median_sr_ops30: median_u64(&sr_list),
                    median_la_ops30: median_u64(&la_list),
                    median_wall_us: (median_u64(&wall_list) as f64) / 1_000.0,
                    mean_wall_us: (wall_list.iter().sum::<u64>() as f64) / (1_000.0 * n_f),
                    median_trials_or_steps: median_u64(&tr_list),
                    median_relations: median_u64(&rel_list),
                    state_bytes_est: state_bytes,
                });
            }
        }
    }

    let ln_p: Vec<f64> = curves.iter().map(|(_, c)| (c.p as f64).ln()).collect();
    let mut pooled_summary = Vec::with_capacity(solver_names.len());
    for &s_name in &solver_names {
        let mut med_ops = [0u64; 4];
        let mut med_us = [0.0f64; 4];
        let mut ln_ops = Vec::with_capacity(4);
        for (i, (bits, _)) in curves.iter().enumerate() {
            let vo = &pooled_ops[&(*bits, s_name.to_string())];
            let vw = &pooled_wall[&(*bits, s_name.to_string())];
            med_ops[i] = median_u64(vo);
            med_us[i] = (median_u64(vw) as f64) / 1_000.0;
            ln_ops.push((med_ops[i] as f64).ln());
        }
        let slope = ols_slope(&ln_p, &ln_ops);
        pooled_summary.push((s_name.to_string(), med_ops, med_us, slope));
    }

    Part3E2eReport {
        total_solves,
        total_verified,
        cells,
        pooled_median_ops30_by_solver_16_to_22b: pooled_summary,
    }
}
