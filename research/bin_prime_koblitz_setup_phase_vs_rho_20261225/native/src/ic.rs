//! Index-Calculus pipelines for binary Koblitz E_a(F_{2^n}) and prime-field E(F_p):
//! 1) naive_koblitz_ic: unquotiented factor base |B| = 2n * K_orb + dense Gaussian elimination,
//! 2) engineered_koblitz_ic: 2n-orbit-reduced factor base K_orb + 1LP orbit-merged cycle harvesting
//!    + 2-core leaf-peeling + exact sparse Wiedemann mod r + individual-log descent,
//! 3) engineered_fp_ic: negation-only (2-orbit, zero Frobenius) factor base + 1LP + 2-core + Wiedemann.

use std::collections::{HashMap, HashSet};
use std::time::Instant;

use crate::fp_curve::{mod_inv, FpCurve, FpPoint};
use crate::koblitz::{KPoint, KoblitzCurve};
use crate::linalg::{
    m_add, m_mul, m_sub, solve_2core_wiedemann_mod_r, solve_dense_mod_r, SparseRow, SplitMix64,
};
use crate::rho::signed_lam;

#[derive(Clone, Debug)]
pub struct IcRunStats {
    pub n_vars: usize,
    pub expanded_fb_size: usize,
    pub compression_ratio: f64,
    pub relations_harvested: usize,
    pub direct_hits: usize,
    pub lp_merges: usize,
    pub lp_table_entries: usize,
    pub fb_build_ops: u64,
    pub harvest_ops: u64,
    pub la_mod_r_ops: u64,
    pub core_vars: usize,
    pub peeled_vars: usize,
    pub wiedemann_degree: usize,
    pub setup_wall_ms: f64,
    pub descent_ops_per_target: Vec<u64>,
    pub descent_wall_ms: f64,
    pub all_fb_logs_verified: bool,
    pub targets_verified: usize,
    pub targets_total: usize,
    pub setup_ram_bytes: usize,
}

impl IcRunStats {
    pub fn setup_gae(&self, mod_r_per_gae: f64) -> f64 {
        (self.fb_build_ops + self.harvest_ops) as f64 + (self.la_mod_r_ops as f64) / mod_r_per_gae
    }

    pub fn mean_descent_ops(&self) -> f64 {
        if self.descent_ops_per_target.is_empty() {
            0.0
        } else {
            self.descent_ops_per_target.iter().sum::<u64>() as f64
                / self.descent_ops_per_target.len() as f64
        }
    }
}

/// Build K_orb distinct canonical orbit representatives on Koblitz E_a(F_{2^n}) without knowing logs.
pub fn build_koblitz_orbit_fb(curve: &KoblitzCurve, k_orb: usize) -> (Vec<KPoint>, u64) {
    let mut ops = 0u64;
    let mut reps = Vec::with_capacity(k_orb);
    let mut seen: HashSet<KPoint> = HashSet::with_capacity(k_orb * 2);
    for x in 1..=curve.field.mask {
        if reps.len() >= k_orb {
            break;
        }
        if let Some(p) = curve.lift_x_to_subgroup(x, &mut ops) {
            let (canon, _, _) = curve.canon_orbit(p);
            if canon != KPoint::Inf && seen.insert(canon) {
                reps.push(canon);
            }
        }
    }
    (reps, ops)
}

/// Expand K_orb orbit representatives into the full 2n*K_orb unquotiented point set B.
pub fn expand_koblitz_fb(curve: &KoblitzCurve, reps: &[KPoint]) -> Vec<KPoint> {
    let mut all = Vec::with_capacity(reps.len() * (2 * curve.field.deg as usize));
    let mut seen: HashSet<KPoint> = HashSet::with_capacity(reps.len() * (2 * curve.field.deg as usize));
    for &rep in reps {
        let mut cur = rep;
        for _ in 0..curve.field.deg {
            if seen.insert(cur) {
                all.push(cur);
            }
            let neg = curve.neg(cur);
            if seen.insert(neg) {
                all.push(neg);
            }
            cur = curve.frob(cur);
        }
    }
    all
}

/// Engineered Koblitz IC: 2n-orbit factor base + 1LP orbit-merged cycle harvesting
/// + 2-core leaf-peeling + exact sparse Wiedemann mod r + individual-log descent.
pub fn run_engineered_koblitz_ic(
    curve: &KoblitzCurve,
    k_orb: usize,
    targets: &[KPoint],
    seed: u64,
) -> IcRunStats {
    let t0 = Instant::now();
    let r = curve.r;
    let lam_pows = curve.lambda_powers();

    let (fb_reps, fb_build_ops) = build_koblitz_orbit_fb(curve, k_orb);
    let expanded_fb_size = expand_koblitz_fb(curve, &fb_reps).len();
    let mut fb_map: HashMap<KPoint, usize> = HashMap::with_capacity(k_orb * 2);
    for (i, &p) in fb_reps.iter().enumerate() {
        fb_map.insert(p, i);
    }

    let mut rng = SplitMix64::new(seed);
    let mut harvest_ops = 0u64;

    // Precompute 16 incremental walk steps in O(16) group ops (no O(16 log r) overhead)
    let mut walk_deltas = [0u64; 16];
    let mut walk_pts = [KPoint::Inf; 16];
    let j0 = (rng.next() as u32) % curve.field.deg;
    let mut g0 = curve.g;
    for _ in 0..j0 {
        g0 = curve.frob(g0);
    }
    walk_deltas[0] = lam_pows[j0 as usize];
    walk_pts[0] = g0;
    walk_deltas[1] = m_add(walk_deltas[0], 1, r);
    walk_pts[1] = curve.add(g0, curve.g, &mut harvest_ops);
    for w in 2..16 {
        let i1 = rng.next() as usize % w;
        let i2 = rng.next() as usize % w;
        let fr = (rng.next() as u32) % curve.field.deg;
        let mut p2 = walk_pts[i2];
        for _ in 0..fr {
            p2 = curve.frob(p2);
        }
        walk_deltas[w] = m_add(walk_deltas[i1], m_mul(walk_deltas[i2], lam_pows[fr as usize], r), r);
        walk_pts[w] = curve.add(walk_pts[i1], p2, &mut harvest_ops);
    }

    let mut cur_u = walk_deltas[15];
    let mut cur_r = walk_pts[15];

    // 1LP table: canonical large-prime orbit -> (fb_idx, u, sign, j)
    let mut lp_table: HashMap<KPoint, (usize, u64, i8, u32)> = HashMap::new();
    let mut rows: Vec<SparseRow> = Vec::new();
    let mut col_hits = vec![0usize; k_orb];
    let mut direct_hits = 0usize;
    let mut lp_merges = 0usize;

    let mut target_rels = (k_orb * 115 / 100) + 3;
    let mut step_idx = 0usize;

    let solve_res = loop {
        while rows.len() < target_rels || col_hits.contains(&0) {
            let w = (rng.next() & 15) as usize;
            cur_u = m_add(cur_u, walk_deltas[w], r);
            cur_r = curve.add(cur_r, walk_pts[w], &mut harvest_ops);

            // Cycle through factor-base elements (prioritizing low-degree columns to avoid tail waste)
            let a_idx = if step_idx.is_multiple_of(4) {
                col_hits
                    .iter()
                    .enumerate()
                    .min_by_key(|&(_, &c)| c)
                    .map(|(i, _)| i)
                    .unwrap_or(0)
            } else {
                step_idx % k_orb
            };
            step_idx += 1;

            let diff = curve.sub(cur_r, fb_reps[a_idx], &mut harvest_ops);
            if diff == KPoint::Inf {
                // Direct exact identity: cur_r == B_a -> x_a = cur_u
                rows.push(SparseRow {
                    terms: vec![(a_idx, 1)],
                    rhs: cur_u,
                });
                col_hits[a_idx] += 1;
                direct_hits += 1;
                continue;
            }
            let (canon, s1, j1) = curve.canon_orbit(diff);
            if let Some(&b_idx) = fb_map.get(&canon) {
                // s1 * tau^{j1}(cur_r - B_a) = B_b
                // => (s1 * lam^{j1}) x_a + x_b = (s1 * lam^{j1}) cur_u
                let c_a = signed_lam(s1, lam_pows[j1 as usize], r);
                let rhs = m_mul(c_a, cur_u, r);
                let row = normalize_pair_row(a_idx, c_a, b_idx, 1, rhs, r);
                if let Some(sr) = row {
                    for &(col, _) in &sr.terms {
                        col_hits[col] += 1;
                    }
                    rows.push(sr);
                    direct_hits += 1;
                }
            } else if let Some(&(b_idx, u2, s2, j2)) = lp_table.get(&canon) {
                // 1LP orbit merge:
                // s1 * tau^{j1}(cur_r - B_a) = canon = s2 * tau^{j2}(R_2 - B_b)
                // => c_a * x_a + c_b * x_b = c_a * cur_u + c_b * u2
                // where c_a = s1 * lam^{j1}, c_b = -s2 * lam^{j2}
                let c_a = signed_lam(s1, lam_pows[j1 as usize], r);
                let c_b = m_sub(0, signed_lam(s2, lam_pows[j2 as usize], r), r);
                let rhs = m_add(m_mul(c_a, cur_u, r), m_mul(c_b, u2, r), r);
                let row = normalize_pair_row(a_idx, c_a, b_idx, c_b, rhs, r);
                if let Some(sr) = row {
                    for &(col, _) in &sr.terms {
                        col_hits[col] += 1;
                    }
                    rows.push(sr);
                    lp_merges += 1;
                }
            } else {
                lp_table.insert(canon, (a_idx, cur_u, s1, j1));
            }
        }

        if let Some(sol) = solve_2core_wiedemann_mod_r(&rows, k_orb, r, seed ^ (rows.len() as u64)) {
            // Public rank-sufficiency check: verify [x_i]G == B_i (detects rank-deficient kernels)
            let mut chk_ops = 0u64;
            let ok = fb_reps
                .iter()
                .enumerate()
                .all(|(i, &rep)| curve.mul(sol.solution[i], curve.g, &mut chk_ops) == rep);
            if ok {
                break sol;
            }
        }
        target_rels += (k_orb / 4).max(3);
    };

    let setup_wall_ms = t0.elapsed().as_secs_f64() * 1000.0;

    // Verify all factor-base logs: [x_i]G == B_i
    let mut v_ops = 0u64;
    let all_fb_logs_verified = fb_reps
        .iter()
        .enumerate()
        .all(|(i, &rep)| curve.mul(solve_res.solution[i], curve.g, &mut v_ops) == rep);

    // Individual-log descent reusing fb_map + lp_table (whose logs are now known!)
    let td0 = Instant::now();
    let mut descent_ops_per_target = Vec::with_capacity(targets.len());
    let mut targets_verified = 0usize;

    for (ti, &q) in targets.iter().enumerate() {
        let mut d_ops = 0u64;
        let mut d_rng = SplitMix64::new(seed ^ ((ti as u64 + 1).wrapping_mul(0xD1B5_4A32_D192_ED03)));
        let w0 = (d_rng.next() & 15) as usize;
        let mut v = walk_deltas[w0];
        let mut cur_q = curve.add(q, walk_pts[w0], &mut d_ops);
        let k_rec = loop {
            if cur_q == KPoint::Inf {
                break m_sub(0, v, r);
            }
            let (canon, sq, jq) = curve.canon_orbit(cur_q);
            let known_log = if let Some(&fb_i) = fb_map.get(&canon) {
                Some(solve_res.solution[fb_i])
            } else if let Some(&(fb_i, u_lp, s_lp, j_lp)) = lp_table.get(&canon) {
                // canon = s_lp * tau^{j_lp}([u_lp]G - B_{fb_i})
                let sc = signed_lam(s_lp, lam_pows[j_lp as usize], r);
                Some(m_mul(sc, m_sub(u_lp, solve_res.solution[fb_i], r), r))
            } else {
                None
            };
            if let Some(log_canon) = known_log {
                // sq * lam^{jq} * (k + v) = log_canon => k = log_canon * inv(sq*lam^{jq}) - v
                let sc_q = signed_lam(sq, lam_pows[jq as usize], r);
                let k_plus_v = m_mul(log_canon, mod_inv(sc_q, r), r);
                break m_sub(k_plus_v, v, r);
            }
            let w = (d_rng.next() & 15) as usize;
            v = m_add(v, walk_deltas[w], r);
            cur_q = curve.add(cur_q, walk_pts[w], &mut d_ops);
        };
        let mut chk = 0u64;
        if curve.mul(k_rec, curve.g, &mut chk) == q {
            targets_verified += 1;
        }
        descent_ops_per_target.push(d_ops);
    }
    let descent_wall_ms = td0.elapsed().as_secs_f64() * 1000.0;

    let setup_ram_bytes = fb_reps.len() * 16 + lp_table.len() * 48 + rows.len() * 48;

    IcRunStats {
        n_vars: k_orb,
        expanded_fb_size,
        compression_ratio: expanded_fb_size as f64 / k_orb as f64,
        relations_harvested: rows.len(),
        direct_hits,
        lp_merges,
        lp_table_entries: lp_table.len(),
        fb_build_ops,
        harvest_ops,
        la_mod_r_ops: solve_res.mod_r_ops,
        core_vars: solve_res.core_vars,
        peeled_vars: solve_res.peeled_vars,
        wiedemann_degree: solve_res.wiedemann_degree,
        setup_wall_ms,
        descent_ops_per_target,
        descent_wall_ms,
        all_fb_logs_verified,
        targets_verified,
        targets_total: targets.len(),
        setup_ram_bytes,
    }
}

/// Naive unquotiented Koblitz IC: treats all |B| = 2n * K_orb points as independent unknowns
/// (no Frobenius orbit compression) and solves via dense Gaussian elimination mod r.
pub fn run_naive_koblitz_ic(
    curve: &KoblitzCurve,
    k_orb: usize,
    targets: &[KPoint],
    seed: u64,
) -> IcRunStats {
    let t0 = Instant::now();
    let r = curve.r;

    let (fb_reps, fb_build_ops) = build_koblitz_orbit_fb(curve, k_orb);
    let fb_points = expand_koblitz_fb(curve, &fb_reps);
    let n_vars = fb_points.len();
    let mut fb_map: HashMap<KPoint, usize> = HashMap::with_capacity(n_vars * 2);
    for (i, &p) in fb_points.iter().enumerate() {
        fb_map.insert(p, i);
    }

    let mut rng = SplitMix64::new(seed);
    let mut harvest_ops = 0u64;

    let mut walk_deltas = [0u64; 16];
    let mut walk_pts = [KPoint::Inf; 16];
    for w in 0..16 {
        let d = 1 + (rng.next() % (r - 1));
        walk_deltas[w] = d;
        walk_pts[w] = curve.mul(d, curve.g, &mut harvest_ops);
    }

    let mut cur_u = 1 + (rng.next() % (r - 1));
    let mut cur_r = curve.mul(cur_u, curve.g, &mut harvest_ops);

    // Unquotiented 1LP table keyed by raw point (no Frobenius or negation quotienting)
    // Stores (fb_idx, u, sign_a) representing P_lp = [u]G - sign_a * B_{fb_idx}
    let mut lp_table: HashMap<KPoint, (usize, u64, i8)> = HashMap::new();
    let mut rows: Vec<SparseRow> = Vec::new();
    let mut col_hits = vec![0usize; n_vars];
    let mut direct_hits = 0usize;
    let mut lp_merges = 0usize;

    let mut target_rels = (n_vars * 12 / 10) + 8;
    let mut step_idx = 0usize;

    let solve_res = loop {
        while rows.len() < target_rels || col_hits.contains(&0) {
            let w = (rng.next() & 15) as usize;
            cur_u = m_add(cur_u, walk_deltas[w], r);
            cur_r = curve.add(cur_r, walk_pts[w], &mut harvest_ops);

            let a_idx = if step_idx.is_multiple_of(3) {
                col_hits
                    .iter()
                    .enumerate()
                    .min_by_key(|&(_, &c)| c)
                    .map(|(i, _)| i)
                    .unwrap_or(0)
            } else {
                step_idx % n_vars
            };
            let s1: i8 = if (step_idx & 1) == 0 { 1 } else { -1 };
            step_idx += 1;

            // diff = cur_r - s1 * B_a
            let diff = if s1 > 0 {
                curve.sub(cur_r, fb_points[a_idx], &mut harvest_ops)
            } else {
                curve.add(cur_r, fb_points[a_idx], &mut harvest_ops)
            };
            if diff == KPoint::Inf {
                let c_a = if s1 > 0 { 1 } else { r - 1 };
                rows.push(SparseRow {
                    terms: vec![(a_idx, c_a)],
                    rhs: cur_u,
                });
                col_hits[a_idx] += 1;
                direct_hits += 1;
                continue;
            }
            if let Some(&b_idx) = fb_map.get(&diff) {
                // cur_r - s1 * B_a = B_b => s1 * x_a + x_b = cur_u
                let c_a = if s1 > 0 { 1 } else { r - 1 };
                if let Some(sr) = normalize_pair_row(a_idx, c_a, b_idx, 1, cur_u, r) {
                    for &(col, _) in &sr.terms {
                        col_hits[col] += 1;
                    }
                    rows.push(sr);
                    direct_hits += 1;
                }
            } else if let Some(&(b_idx, u2, s2)) = lp_table.get(&diff) {
                // cur_r - s1 * B_a = R_2 - s2 * B_b => s1 * x_a - s2 * x_b = cur_u - u2
                let c_a = if s1 > 0 { 1 } else { r - 1 };
                let c_b = if s2 > 0 { r - 1 } else { 1 };
                let rhs = m_sub(cur_u, u2, r);
                if let Some(sr) = normalize_pair_row(a_idx, c_a, b_idx, c_b, rhs, r) {
                    for &(col, _) in &sr.terms {
                        col_hits[col] += 1;
                    }
                    rows.push(sr);
                    lp_merges += 1;
                }
            } else {
                lp_table.insert(diff, (a_idx, cur_u, s1));
            }
        }

        if let Some(sol) = solve_dense_mod_r(&rows, n_vars, r) {
            break sol;
        }
        target_rels += (n_vars / 10).max(8);
    };

    let setup_wall_ms = t0.elapsed().as_secs_f64() * 1000.0;

    let mut v_ops = 0u64;
    let all_fb_logs_verified = fb_points
        .iter()
        .enumerate()
        .all(|(i, &pt)| curve.mul(solve_res.solution[i], curve.g, &mut v_ops) == pt);

    // Individual-log descent on unquotiented table
    let td0 = Instant::now();
    let mut descent_ops_per_target = Vec::with_capacity(targets.len());
    let mut targets_verified = 0usize;

    for (ti, &q) in targets.iter().enumerate() {
        let mut d_ops = 0u64;
        let mut d_rng = SplitMix64::new(seed ^ ((ti as u64 + 1).wrapping_mul(0xD1B5_4A32_D192_ED03)));
        let w0 = (d_rng.next() & 15) as usize;
        let mut v = walk_deltas[w0];
        let mut cur_q = curve.add(q, walk_pts[w0], &mut d_ops);
        let k_rec = loop {
            if cur_q == KPoint::Inf {
                break m_sub(0, v, r);
            }
            let known_log = if let Some(&fb_i) = fb_map.get(&cur_q) {
                Some(solve_res.solution[fb_i])
            } else if let Some(&(fb_i, u_lp, s_lp)) = lp_table.get(&cur_q) {
                let term = solve_res.solution[fb_i];
                Some(if s_lp > 0 {
                    m_sub(u_lp, term, r)
                } else {
                    m_add(u_lp, term, r)
                })
            } else {
                None
            };
            if let Some(log_pt) = known_log {
                break m_sub(log_pt, v, r);
            }
            let w = (d_rng.next() & 15) as usize;
            v = m_add(v, walk_deltas[w], r);
            cur_q = curve.add(cur_q, walk_pts[w], &mut d_ops);
        };
        let mut chk = 0u64;
        if curve.mul(k_rec, curve.g, &mut chk) == q {
            targets_verified += 1;
        }
        descent_ops_per_target.push(d_ops);
    }
    let descent_wall_ms = td0.elapsed().as_secs_f64() * 1000.0;

    let setup_ram_bytes =
        fb_points.len() * 16 + lp_table.len() * 40 + (rows.len() * (n_vars + 1) * 8);

    IcRunStats {
        n_vars,
        expanded_fb_size: n_vars,
        compression_ratio: 1.0,
        relations_harvested: rows.len(),
        direct_hits,
        lp_merges,
        lp_table_entries: lp_table.len(),
        fb_build_ops,
        harvest_ops,
        la_mod_r_ops: solve_res.mod_r_ops,
        core_vars: solve_res.core_vars,
        peeled_vars: 0,
        wiedemann_degree: 0,
        setup_wall_ms,
        descent_ops_per_target,
        descent_wall_ms,
        all_fb_logs_verified,
        targets_verified,
        targets_total: targets.len(),
        setup_ram_bytes,
    }
}

/// Engineered prime-field E(F_p) IC (n = 1): negation-only 2-orbit factor base (zero Frobenius)
/// + 1LP negation-merged cycle harvesting + 2-core leaf-peeling + exact sparse Wiedemann mod r.
pub fn run_engineered_fp_ic(
    curve: &FpCurve,
    k_orb: usize,
    targets: &[FpPoint],
    seed: u64,
) -> IcRunStats {
    let t0 = Instant::now();
    let r = curve.r;

    let mut fb_reps = Vec::with_capacity(k_orb);
    let mut seen: HashSet<FpPoint> = HashSet::with_capacity(k_orb * 2);
    let mut fb_build_ops = 0u64;
    for x in 1..curve.p {
        if fb_reps.len() >= k_orb {
            break;
        }
        if let Some(pt) = curve.lift_x(x) {
            fb_build_ops += 1;
            let (canon, _) = curve.canon_neg(pt);
            if canon != FpPoint::Inf && seen.insert(canon) {
                fb_reps.push(canon);
            }
        }
    }
    // Expanded factor base under <-1, Frob = id> has size exact 2 * k_orb
    let expanded_fb_size = 2 * fb_reps.len();
    let mut fb_map: HashMap<FpPoint, usize> = HashMap::with_capacity(k_orb * 2);
    for (i, &p) in fb_reps.iter().enumerate() {
        fb_map.insert(p, i);
    }

    let mut rng = SplitMix64::new(seed);
    let mut harvest_ops = 0u64;

    let mut walk_deltas = [0u64; 16];
    let mut walk_pts = [FpPoint::Inf; 16];
    walk_deltas[0] = 1;
    walk_pts[0] = curve.g;
    walk_deltas[1] = 2;
    walk_pts[1] = curve.add(curve.g, curve.g, &mut harvest_ops);
    for w in 2..16 {
        let i1 = rng.next() as usize % w;
        let i2 = rng.next() as usize % w;
        walk_deltas[w] = m_add(walk_deltas[i1], walk_deltas[i2], r);
        walk_pts[w] = curve.add(walk_pts[i1], walk_pts[i2], &mut harvest_ops);
    }

    let mut cur_u = walk_deltas[15];
    let mut cur_r = walk_pts[15];

    let mut lp_table: HashMap<FpPoint, (usize, u64, i8)> = HashMap::new();
    let mut rows: Vec<SparseRow> = Vec::new();
    let mut col_hits = vec![0usize; k_orb];
    let mut direct_hits = 0usize;
    let mut lp_merges = 0usize;

    let mut target_rels = (k_orb * 115 / 100) + 3;
    let mut step_idx = 0usize;

    let solve_res = loop {
        while rows.len() < target_rels || col_hits.contains(&0) {
            let w = (rng.next() & 15) as usize;
            cur_u = m_add(cur_u, walk_deltas[w], r);
            cur_r = curve.add(cur_r, walk_pts[w], &mut harvest_ops);

            let a_idx = if step_idx.is_multiple_of(4) {
                col_hits
                    .iter()
                    .enumerate()
                    .min_by_key(|&(_, &c)| c)
                    .map(|(i, _)| i)
                    .unwrap_or(0)
            } else {
                step_idx % k_orb
            };
            step_idx += 1;

            let diff = curve.sub(cur_r, fb_reps[a_idx], &mut harvest_ops);
            if diff == FpPoint::Inf {
                rows.push(SparseRow {
                    terms: vec![(a_idx, 1)],
                    rhs: cur_u,
                });
                col_hits[a_idx] += 1;
                direct_hits += 1;
                continue;
            }
            let (canon, s1) = curve.canon_neg(diff);
            if let Some(&b_idx) = fb_map.get(&canon) {
                let c_a = if s1 > 0 { 1 } else { r - 1 };
                let rhs = m_mul(c_a, cur_u, r);
                if let Some(sr) = normalize_pair_row(a_idx, c_a, b_idx, 1, rhs, r) {
                    for &(col, _) in &sr.terms {
                        col_hits[col] += 1;
                    }
                    rows.push(sr);
                    direct_hits += 1;
                }
            } else if let Some(&(b_idx, u2, s2)) = lp_table.get(&canon) {
                let c_a = if s1 > 0 { 1 } else { r - 1 };
                let c_b = if s2 > 0 { r - 1 } else { 1 };
                let rhs = m_add(m_mul(c_a, cur_u, r), m_mul(c_b, u2, r), r);
                if let Some(sr) = normalize_pair_row(a_idx, c_a, b_idx, c_b, rhs, r) {
                    for &(col, _) in &sr.terms {
                        col_hits[col] += 1;
                    }
                    rows.push(sr);
                    lp_merges += 1;
                }
            } else {
                lp_table.insert(canon, (a_idx, cur_u, s1));
            }
        }

        if let Some(sol) = solve_2core_wiedemann_mod_r(&rows, k_orb, r, seed ^ (rows.len() as u64)) {
            // Public rank-sufficiency check: verify [x_i]G == B_i (detects rank-deficient kernels)
            let mut chk_ops = 0u64;
            let ok = fb_reps
                .iter()
                .enumerate()
                .all(|(i, &rep)| curve.mul(sol.solution[i], curve.g, &mut chk_ops) == rep);
            if ok {
                break sol;
            }
        }
        target_rels += (k_orb / 4).max(3);
    };

    let setup_wall_ms = t0.elapsed().as_secs_f64() * 1000.0;

    let mut v_ops = 0u64;
    let all_fb_logs_verified = fb_reps
        .iter()
        .enumerate()
        .all(|(i, &rep)| curve.mul(solve_res.solution[i], curve.g, &mut v_ops) == rep);

    let td0 = Instant::now();
    let mut descent_ops_per_target = Vec::with_capacity(targets.len());
    let mut targets_verified = 0usize;

    for (ti, &q) in targets.iter().enumerate() {
        let mut d_ops = 0u64;
        let mut d_rng = SplitMix64::new(seed ^ ((ti as u64 + 1).wrapping_mul(0xD1B5_4A32_D192_ED03)));
        let w0 = (d_rng.next() & 15) as usize;
        let mut v = walk_deltas[w0];
        let mut cur_q = curve.add(q, walk_pts[w0], &mut d_ops);
        let k_rec = loop {
            if cur_q == FpPoint::Inf {
                break m_sub(0, v, r);
            }
            let (canon, sq) = curve.canon_neg(cur_q);
            let known_log = if let Some(&fb_i) = fb_map.get(&canon) {
                Some(solve_res.solution[fb_i])
            } else if let Some(&(fb_i, u_lp, s_lp)) = lp_table.get(&canon) {
                let raw = m_sub(u_lp, solve_res.solution[fb_i], r);
                Some(if s_lp > 0 { raw } else { m_sub(0, raw, r) })
            } else {
                None
            };
            if let Some(log_canon) = known_log {
                let k_plus_v = if sq > 0 {
                    log_canon
                } else {
                    m_sub(0, log_canon, r)
                };
                break m_sub(k_plus_v, v, r);
            }
            let w = (d_rng.next() & 15) as usize;
            v = m_add(v, walk_deltas[w], r);
            cur_q = curve.add(cur_q, walk_pts[w], &mut d_ops);
        };
        let mut chk = 0u64;
        if curve.mul(k_rec, curve.g, &mut chk) == q {
            targets_verified += 1;
        }
        descent_ops_per_target.push(d_ops);
    }
    let descent_wall_ms = td0.elapsed().as_secs_f64() * 1000.0;

    let setup_ram_bytes = fb_reps.len() * 24 + lp_table.len() * 48 + rows.len() * 48;

    IcRunStats {
        n_vars: k_orb,
        expanded_fb_size,
        compression_ratio: expanded_fb_size as f64 / k_orb as f64,
        relations_harvested: rows.len(),
        direct_hits,
        lp_merges,
        lp_table_entries: lp_table.len(),
        fb_build_ops,
        harvest_ops,
        la_mod_r_ops: solve_res.mod_r_ops,
        core_vars: solve_res.core_vars,
        peeled_vars: solve_res.peeled_vars,
        wiedemann_degree: solve_res.wiedemann_degree,
        setup_wall_ms,
        descent_ops_per_target,
        descent_wall_ms,
        all_fb_logs_verified,
        targets_verified,
        targets_total: targets.len(),
        setup_ram_bytes,
    }
}

fn normalize_pair_row(
    a: usize,
    ca: u64,
    b: usize,
    cb: u64,
    rhs: u64,
    r: u64,
) -> Option<SparseRow> {
    let ca = ca % r;
    let cb = cb % r;
    if a == b {
        let sum = m_add(ca, cb, r);
        if sum == 0 {
            None
        } else {
            Some(SparseRow {
                terms: vec![(a, sum)],
                rhs: rhs % r,
            })
        }
    } else {
        let mut terms = Vec::with_capacity(2);
        if ca != 0 {
            terms.push((a, ca));
        }
        if cb != 0 {
            terms.push((b, cb));
        }
        if terms.is_empty() {
            None
        } else {
            terms.sort_by_key(|&(c, _)| c);
            Some(SparseRow {
                terms,
                rhs: rhs % r,
            })
        }
    }
}
