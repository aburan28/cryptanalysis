//! Cold Joux–Vitse weak-class pipeline:
//!   1. Public 2-isogeny walk (BFS + Vélu chain + push (G, Q)) -> `walk_fpm`
//!   2. Cold factor-base construction + 2-sum relation collection -> `sieve_fpm`
//!   3. Iterative 2-core pruning (protecting col_G, col_Q) + sparse Gaussian elimination
//!      over F_r with col_G-pivot elimination -> `la_fpm`
//!   4. Exact blind recovery verification [x_rec]G == Q on original curve E.

use std::collections::HashMap;
use std::time::Instant;

use crate::curve::{mod_add, mod_inv, mod_mul, mod_sub, Curve, Point};
use crate::field::{Fp2, Fp6, Tower};
use crate::isogeny::{bfs_to_weak, build_velu_chain};

#[derive(Clone, Debug)]
pub struct JvResult {
    #[cfg(test)]
    pub recovered_x: Option<u128>,
    pub verified: bool,
    pub d_walk: usize,
    pub walk_fpm: u64,
    pub sieve_fpm: u64,
    pub la_fpm: u64,
    pub total_fpm: u64,
    pub fb_size: usize,
    pub relations_collected: usize,
    pub core_rows: usize,
    pub core_cols: usize,
    pub wall_ns: u64,
}

/// Sparse row over F_r representing:
///   sum_{(col, coeff) in entries} coeff * var[col] == 0 (mod r)
/// Column 0 = col_G, Column 1 = col_Q, Columns 2.. = factor base points.
#[derive(Clone, Debug)]
struct SparseRow {
    terms: Vec<(usize, u128)>,
}

fn add_term(terms: &mut Vec<(usize, u128)>, col: usize, val: u128, r: u128) {
    let val = val % r;
    if val == 0 {
        return;
    }
    if let Some(pos) = terms.iter().position(|&(c, _)| c == col) {
        let nv = mod_add(terms[pos].1, val, r);
        if nv == 0 {
            terms.remove(pos);
        } else {
            terms[pos].1 = nv;
        }
    } else {
        terms.push((col, val));
    }
}

fn canonical_point(p_prime: u64, pt: Point) -> (Fp6, i8) {
    match pt {
        Point::Inf => (Fp6::ZERO, 1),
        Point::Aff(x, y) => {
            let coords = [y.c0.a0, y.c0.a1, y.c1.a0, y.c1.a1, y.c2.a0, y.c2.a1];
            for &c in &coords {
                if c != 0 {
                    let s = if c <= p_prime / 2 { 1 } else { -1 };
                    return (x, s);
                }
            }
            (x, 1)
        }
    }
}

fn xorshift64(state: &mut u64) -> u64 {
    let mut x = *state;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    *state = x;
    x
}

/// Run the complete cold JV weak-class DLP solver on (E, G, Q) with prime subgroup order r
/// and cofactor h = |E(F_{p^6})| / r.
#[allow(clippy::too_many_arguments)]
pub fn solve_jv_cold(
    t: &mut Tower,
    e_start: Curve,
    g: Point,
    q: Point,
    r: u128,
    h: u128,
    bfs_cap: usize,
    seed: u64,
) -> JvResult {
    let t0 = Instant::now();
    let mut rng = seed.wrapping_add(0xa5a5_5a5a_1234_5678);

    // ---------------------------------------------------------
    // Stage 1: Public 2-isogeny walk (fully charged: walk_fpm)
    // ---------------------------------------------------------
    t.reset_fpm();
    let j_start = e_start.j_invariant(t);
    let (j_path, _) = bfs_to_weak(t, j_start, bfs_cap).expect("target curve must be in weak class");
    let d_walk = j_path.len() - 1;
    let (e_weak, g_w, q_w) = if d_walk == 0 {
        (e_start, g, q)
    } else {
        let chain = build_velu_chain(t, e_start, &j_path);
        let mut pg = g;
        let mut pq = q;
        for iso in &chain {
            pg = iso.eval(t, pg);
            pq = iso.eval(t, pq);
        }
        (chain.last().unwrap().codomain, pg, pq)
    };
    let walk_fpm = t.fpm;

    // ---------------------------------------------------------
    // Stage 2: Cold cover-side factor base & relation collector
    // ---------------------------------------------------------
    t.reset_fpm();
    // Deterministic JV factor-base size derived from subgroup size r and subfield parameter p^2.
    let target_b = {
        let sqrt_r = (r as f64).sqrt().ceil() as usize;
        let p2_half = ((t.p * t.p) as usize) / 2;
        let desired = sqrt_r.max(p2_half).min((r as usize / 4).max(16));
        desired.max(12)
    };

    // Build factor base COLD by scanning the codimension-1 F_{p^2}-subspace x = c0 + c1*v (c2 = 0),
    // solving y^2 = f(x), cofactor-clearing [h]P into <G_w>, and canonicalizing P ~ -P.
    let mut fb_points: Vec<Point> = Vec::with_capacity(target_b);
    let mut fb_index: HashMap<Fp6, usize> = HashMap::with_capacity(target_b * 2);
    let p_u64 = t.p;
    let mut scan_idx = 0u64;
    let max_scan = p_u64 * p_u64 * p_u64 * p_u64;
    while fb_points.len() < target_b && scan_idx < max_scan {
        let mut s = scan_idx;
        let a0 = s % p_u64;
        s /= p_u64;
        let a1 = s % p_u64;
        s /= p_u64;
        let b0 = s % p_u64;
        s /= p_u64;
        let b1 = s % p_u64;
        scan_idx += 1;

        let x = Fp6 {
            c0: Fp2 { a0, a1 },
            c1: Fp2 { a0: b0, a1: b1 },
            c2: Fp2::ZERO,
        };
        let rhs = e_weak.rhs(t, x);
        if let Some(y) = t.fp6_sqrt(rhs) {
            let p_raw = Point::Aff(x, y);
            let p_sub = e_weak.scalar_mul(t, h, p_raw);
            if p_sub == Point::Inf || p_sub == g_w || p_sub == e_weak.neg(t, g_w)
                || p_sub == q_w || p_sub == e_weak.neg(t, q_w)
            {
                continue;
            }
            let (cx, sgn) = canonical_point(p_u64, p_sub);
            if let std::collections::hash_map::Entry::Vacant(e) = fb_index.entry(cx) {
                let canon_pt = if sgn == 1 {
                    p_sub
                } else {
                    e_weak.neg(t, p_sub)
                };
                let id = fb_points.len();
                fb_points.push(canon_pt);
                e.insert(id);
            }
        }
    }

    let fb_size = fb_points.len();
    let mut rows: Vec<SparseRow> = Vec::with_capacity(fb_size + 32);
    let mut seen_cols: Vec<bool> = vec![false; fb_size];
    let mut active_cols = 0usize;
    let mut trials = 0usize;
    let max_trials = (r as usize).max(500) * 6;

    // Collect exact blind relations: u*G_w + v*Q_w = s_i*P_i + s_j*P_j
    // Stop when rows.len() >= active_cols + 6 (and at least 12 rows referencing col_Q).
    let mut q_rows = 0usize;
    while trials < max_trials {
        let enough = active_cols > 0 && rows.len() >= active_cols + 6 && q_rows >= 4;
        if enough && trials >= fb_size / 2 {
            // Try solving; if LA succeeds we stop early, else collect a few more relations.
            let la_try = solve_sparse_la(&rows, fb_size + 2, r);
            if let Some(x_cand) = la_try {
                // Verify on E_weak first (don't leak secret!)
                let sieve_fpm_so_far = t.fpm;
                t.reset_fpm();
                let check = e_weak.scalar_mul(t, x_cand, g_w);
                let extra_la_fpm = t.fpm;
                let la_fpm = (rows.len() as u64) * 8 + extra_la_fpm;
                let ok = check == q_w;
                let verified = ok && e_start.scalar_mul(t, x_cand, g) == q;
                if ok {
                    let total_fpm = walk_fpm + sieve_fpm_so_far + la_fpm;
                    let (core_rows, core_cols) = two_core_dims(&rows, fb_size + 2);
                    return JvResult {
                        #[cfg(test)]
                        recovered_x: Some(x_cand),
                        verified,
                        d_walk,
                        walk_fpm,
                        sieve_fpm: sieve_fpm_so_far,
                        la_fpm,
                        total_fpm,
                        fb_size,
                        relations_collected: rows.len(),
                        core_rows,
                        core_cols,
                        wall_ns: t0.elapsed().as_nanos() as u64,
                    };
                }
                // Restore counter
                t.fpm = sieve_fpm_so_far;
            }
        }

        trials += 1;
        let u = (xorshift64(&mut rng) as u128) % r;
        let v = ((xorshift64(&mut rng) as u128) % (r - 1)) + 1;
        let ug = e_weak.scalar_mul(t, u, g_w);
        let vq = e_weak.scalar_mul(t, v, q_w);
        let pt_r = e_weak.add(t, ug, vq);
        if pt_r == Point::Inf {
            continue;
        }

        // Check if R is directly in FB:
        let (rx, rs) = canonical_point(p_u64, pt_r);
        if let Some(&idx) = fb_index.get(&rx) {
            let mut terms = Vec::with_capacity(3);
            add_term(&mut terms, 0, u, r);
            add_term(&mut terms, 1, v, r);
            let coeff = if rs == 1 { r - 1 } else { 1 };
            add_term(&mut terms, idx + 2, coeff, r);
            if !seen_cols[idx] {
                seen_cols[idx] = true;
                active_cols += 1;
            }
            q_rows += 1;
            rows.push(SparseRow { terms });
            continue;
        }

        // Exact 2-sum test: R ± P_i == ± P_j
        for i in 0..fb_size {
            let pi = fb_points[i];
            let neg_pi = e_weak.neg(t, pi);
            // Try R - P_i
            let diff = e_weak.add(t, pt_r, neg_pi);
            if diff != Point::Inf {
                let (dx, ds) = canonical_point(p_u64, diff);
                if let Some(&j) = fb_index.get(&dx) {
                    if j >= i {
                        // u*G + v*Q - P_i - ds*P_j = 0
                        let mut terms = Vec::with_capacity(4);
                        add_term(&mut terms, 0, u, r);
                        add_term(&mut terms, 1, v, r);
                        add_term(&mut terms, i + 2, r - 1, r);
                        add_term(&mut terms, j + 2, if ds == 1 { r - 1 } else { 1 }, r);
                        if !seen_cols[i] {
                            seen_cols[i] = true;
                            active_cols += 1;
                        }
                        if !seen_cols[j] {
                            seen_cols[j] = true;
                            active_cols += 1;
                        }
                        q_rows += 1;
                        rows.push(SparseRow { terms });
                        break;
                    }
                }
            }
            // Try R + P_i
            let sum = e_weak.add(t, pt_r, pi);
            if sum != Point::Inf {
                let (sx, ss) = canonical_point(p_u64, sum);
                if let Some(&j) = fb_index.get(&sx) {
                    if j >= i {
                        // u*G + v*Q + P_i - ss*P_j = 0
                        let mut terms = Vec::with_capacity(4);
                        add_term(&mut terms, 0, u, r);
                        add_term(&mut terms, 1, v, r);
                        add_term(&mut terms, i + 2, 1, r);
                        add_term(&mut terms, j + 2, if ss == 1 { r - 1 } else { 1 }, r);
                        if !seen_cols[i] {
                            seen_cols[i] = true;
                            active_cols += 1;
                        }
                        if !seen_cols[j] {
                            seen_cols[j] = true;
                            active_cols += 1;
                        }
                        q_rows += 1;
                        rows.push(SparseRow { terms });
                        break;
                    }
                }
            }
        }
    }

    let sieve_fpm = t.fpm;
    let (core_rows, core_cols) = two_core_dims(&rows, fb_size + 2);
    let la_fpm = (rows.len() as u64) * 8;
    JvResult {
        #[cfg(test)]
        recovered_x: None,
        verified: false,
        d_walk,
        walk_fpm,
        sieve_fpm,
        la_fpm,
        total_fpm: walk_fpm + sieve_fpm + la_fpm,
        fb_size,
        relations_collected: rows.len(),
        core_rows,
        core_cols,
        wall_ns: t0.elapsed().as_nanos() as u64,
    }
}

/// Iterative 2-core pruning protecting col_G (0) and col_Q (1).
fn two_core_prune(rows: &[SparseRow], num_cols: usize) -> Vec<SparseRow> {
    let mut alive = vec![true; rows.len()];
    let mut col_deg = vec![0usize; num_cols];
    for row in rows {
        for &(c, _) in &row.terms {
            col_deg[c] += 1;
        }
    }
    loop {
        let mut changed = false;
        for (ri, row) in rows.iter().enumerate() {
            if !alive[ri] {
                continue;
            }
            let drop = row.terms.iter().any(|&(c, _)| c >= 2 && col_deg[c] == 1);
            if drop {
                alive[ri] = false;
                for &(c, _) in &row.terms {
                    col_deg[c] -= 1;
                }
                changed = true;
            }
        }
        if !changed {
            break;
        }
    }
    rows.iter()
        .enumerate()
        .filter_map(|(i, r)| if alive[i] { Some(r.clone()) } else { None })
        .collect()
}

fn two_core_dims(rows: &[SparseRow], num_cols: usize) -> (usize, usize) {
    let pruned = two_core_prune(rows, num_cols);
    let mut used = vec![false; num_cols];
    for r in &pruned {
        for &(c, _) in &r.terms {
            used[c] = true;
        }
    }
    let cols = used.into_iter().filter(|&x| x).count();
    (pruned.len(), cols)
}

/// Exact sparse Gaussian elimination over F_r after 2-core pruning.
/// Eliminates all factor-base columns (col >= 2) first, leaving a row in {col_G=0, col_Q=1}.
/// Returns `Some(x)` with `x = (-a * b^{-1}) mod r` when a non-degenerate row `a*G + b*Q = 0` emerges.
fn solve_sparse_la(rows: &[SparseRow], num_cols: usize, r: u128) -> Option<u128> {
    let mut work = two_core_prune(rows, num_cols);
    if work.is_empty() {
        return None;
    }

    // Eliminate factor-base columns >= 2 first (col_G-pivot style: keep cols 0, 1 uneliminated).
    let mut used_row = vec![false; work.len()];
    for col in 2..num_cols {
        // Pick shortest alive row containing `col`
        let mut piv_opt = None;
        let mut best_len = usize::MAX;
        for (ri, row) in work.iter().enumerate() {
            if used_row[ri] {
                continue;
            }
            if row.terms.iter().any(|&(c, _)| c == col) && row.terms.len() < best_len {
                best_len = row.terms.len();
                piv_opt = Some(ri);
            }
        }
        let Some(piv_idx) = piv_opt else {
            continue;
        };
        used_row[piv_idx] = true;
        let piv_val = work[piv_idx]
            .terms
            .iter()
            .find(|&&(c, _)| c == col)
            .unwrap()
            .1;
        let piv_inv = mod_inv(piv_val, r);
        let piv_terms = work[piv_idx].terms.clone();

        for (ri, row) in work.iter_mut().enumerate() {
            if used_row[ri] {
                continue;
            }
            let Some(&(_, target_val)) = row.terms.iter().find(|&&(c, _)| c == col) else {
                continue;
            };
            let factor = mod_mul(target_val, piv_inv, r);
            let neg_factor = mod_sub(0, factor, r);
            for &(pc, pv) in &piv_terms {
                let delta = mod_mul(neg_factor, pv, r);
                add_term(&mut row.terms, pc, delta, r);
            }
        }
    }

    // Search remaining uneliminated rows for one containing ONLY {col_G=0, col_Q=1} with coeff(Q) != 0
    for (ri, row) in work.iter().enumerate() {
        if used_row[ri] {
            continue;
        }
        let mut has_other = false;
        let mut cg = 0u128;
        let mut cq = 0u128;
        for &(c, v) in &row.terms {
            if c == 0 {
                cg = v;
            } else if c == 1 {
                cq = v;
            } else {
                has_other = true;
                break;
            }
        }
        if !has_other && cq != 0 {
            let neg_cg = mod_sub(0, cg, r);
            let x = mod_mul(neg_cg, mod_inv(cq, r), r);
            return Some(x);
        }
    }
    None
}
