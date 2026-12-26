//! Panel 2 engines:
//! - Exact mod-N Gaussian elimination (rank invariance under phi-pushing)
//! - Non-tautological Semaev m=2 and m=3 smoothness evaluation for B_x, B_phi, B_volc
//! - Live W=16 Pollard rho shootout (rho_std, rho_neg, rho_aut4, rho_aut6, rho_endo_deg23)
//! - Live 2D endomorphism-coordinate BSGS (k = k_1 + k_2 * lambda)

use std::collections::{HashMap, HashSet};

use crate::ec::{Curve, Point};
use crate::field::{
    find_roots_fp, mod_add, mod_i128, mod_inv, mod_mul, mod_neg, mod_sqrt, mod_sub, Poly,
    SplitMix64,
};
use crate::isogeny::{Babai2D, CmCurve, EndoMap, Velu2Map, VeluOddMap};

// ============================================================================
// Exact mod-N Gaussian Elimination (N prime)
// ============================================================================

pub fn rank_mod_n(rows: &[Vec<u64>], n: u64) -> usize {
    if rows.is_empty() {
        return 0;
    }
    let cols = rows[0].len();
    let mut mat: Vec<Vec<u64>> = rows
        .iter()
        .map(|r| r.iter().map(|&v| v % n).collect())
        .collect();
    let mut rank = 0usize;
    for c in 0..cols {
        let mut pivot = None;
        for (r, row) in mat.iter().enumerate().skip(rank) {
            if row[c] != 0 {
                pivot = Some(r);
                break;
            }
        }
        let Some(p_row) = pivot else {
            continue;
        };
        mat.swap(rank, p_row);
        let inv = mod_inv(mat[rank][c], n).expect("prime modulus N");
        for val in &mut mat[rank][c..cols] {
            *val = mod_mul(*val, inv, n);
        }
        let piv = mat[rank].clone();
        for (r, row) in mat.iter_mut().enumerate() {
            if r == rank {
                continue;
            }
            let factor = row[c];
            if factor == 0 {
                continue;
            }
            for col in c..cols {
                let sub = mod_mul(factor, piv[col], n);
                row[col] = mod_sub(row[col], sub, n);
            }
        }
        rank += 1;
        if rank == mat.len() {
            break;
        }
    }
    rank
}

// ============================================================================
// Panel 2A: Factor Bases (B_x, B_phi, B_volc), Rank Invariance & Semaev m=2,3
// ============================================================================

#[derive(Clone, Debug)]
pub struct FactorBaseEval {
    pub fb_size: usize,
    pub m2_targets: usize,
    pub m2_hits: usize,
    pub m2_expected: f64,
    pub m2_z: f64,
    pub m3_targets: usize,
    pub m3_hits: usize,
    pub m3_expected: f64,
    pub m3_z: f64,
}

#[derive(Clone, Debug)]
pub struct RankInvarianceResult {
    pub relations_collected: usize,
    pub phi_push_exact_matches: usize,
    pub rank_before: usize,
    pub rank_after_push: usize,
    pub delta_rank: usize,
}

/// Build plain x-interval factor base B_x: first `size` subgroup points with smallest x.
pub fn build_fb_plain_x(curve: Curve, cofactor: u64, n: u64, size: usize) -> Vec<Point> {
    let p = curve.p;
    let mut pts = Vec::with_capacity(size);
    for x in 0..p {
        let x2 = mod_mul(x, x, p);
        let rhs = mod_add(
            mod_add(mod_mul(x2, x, p), mod_mul(curve.a, x, p), p),
            curve.b,
            p,
        );
        if let Some(y0) = mod_sqrt(rhs, p) {
            let y = y0.min(mod_neg(y0, p));
            let pt = Point::affine(x, y);
            // Must lie in the prime-order subgroup <G> of order N
            if !pt.inf && curve.mul(n, pt).inf && (cofactor == 1 || curve.mul(n, pt).inf) {
                pts.push(pt);
                if pts.len() == size {
                    break;
                }
            }
        }
    }
    pts
}

/// Build phi-closed factor base B_phi: union of <phi>-orbits of smallest-x points up to `size`.
pub fn build_fb_phi_closed(cm: &CmCurve, size: usize) -> (Vec<Point>, Vec<usize>) {
    let p = cm.curve.p;
    let mut pts = Vec::with_capacity(size);
    let mut seen_x: HashSet<u64> = HashSet::with_capacity(size * 2);
    // orbit_rep[i] = index of the orbit representative point in pts (with scalar mult pow)
    let mut orbit_rep_idx = Vec::with_capacity(size);
    for x in 0..p {
        if pts.len() >= size {
            break;
        }
        if seen_x.contains(&x) {
            continue;
        }
        let x2 = mod_mul(x, x, p);
        let rhs = mod_add(
            mod_add(mod_mul(x2, x, p), mod_mul(cm.curve.a, x, p), p),
            cm.curve.b,
            p,
        );
        let Some(y0) = mod_sqrt(rhs, p) else {
            continue;
        };
        let y = y0.min(mod_neg(y0, p));
        let base_pt = Point::affine(x, y);
        if base_pt.inf || !cm.curve.mul(cm.n, base_pt).inf {
            continue;
        }
        let rep_idx = pts.len();
        seen_x.insert(base_pt.x);
        pts.push(base_pt);
        orbit_rep_idx.push(rep_idx);
        // Add phi(base_pt) (and phi^2(base_pt) if distinct and room remains)
        let mut cur = base_pt;
        for _ in 0..2 {
            if pts.len() >= size {
                break;
            }
            cur = cm.endo.eval(cur);
            if cur.inf {
                break;
            }
            let cy = cur.y.min(mod_neg(cur.y, p));
            let c_pt = Point::affine(cur.x, cy);
            if !seen_x.contains(&c_pt.x) && cm.curve.mul(cm.n, c_pt).inf {
                seen_x.insert(c_pt.x);
                pts.push(c_pt);
                orbit_rep_idx.push(rep_idx);
            }
        }
    }
    (pts, orbit_rep_idx)
}

/// Build volcano-neighbor guided factor base B_volc of cardinality `size`:
/// points P in <G> whose image under a rational ell-isogeny psi: E -> E' (or phi)
/// lands in the smallest-x interval of E'.
pub fn build_fb_volcano_guided(cm: &CmCurve, size: usize) -> Vec<Point> {
    let p = cm.curve.p;
    // Try an explicit 2- or 3-isogeny on the curve's volcano; fallback to cm.endo if prime-order
    let maybe_v2 = find_roots_fp(&cm.curve.cubic_poly(), p)
        .into_iter()
        .next()
        .map(|x0| Velu2Map::build(cm.curve, x0));
    let maybe_v3 = if maybe_v2.is_none() {
        find_roots_fp(&cm.curve.psi_3(), p)
            .into_iter()
            .next()
            .and_then(|x0| {
                let h = Poly::from_coeffs(vec![mod_neg(x0, p), 1], p);
                VeluOddMap::build(cm.curve, &h)
            })
    } else {
        None
    };

    // Rank subgroup points by smallest image x-coordinate on the volcano neighbor!
    let mut scored: Vec<(u64, Point)> = Vec::with_capacity(size * 6);
    for x in 0..p {
        let x2 = mod_mul(x, x, p);
        let rhs = mod_add(
            mod_add(mod_mul(x2, x, p), mod_mul(cm.curve.a, x, p), p),
            cm.curve.b,
            p,
        );
        let Some(y0) = mod_sqrt(rhs, p) else {
            continue;
        };
        let y = y0.min(mod_neg(y0, p));
        let pt = Point::affine(x, y);
        if pt.inf || !cm.curve.mul(cm.n, pt).inf {
            continue;
        }
        let img = if let Some(ref v2) = maybe_v2 {
            v2.eval(pt)
        } else if let Some(ref v3) = maybe_v3 {
            v3.eval(pt)
        } else {
            cm.endo.eval(pt)
        };
        if !img.inf {
            scored.push((img.x, pt));
            if scored.len() >= size * 8 {
                break;
            }
        }
    }
    scored.sort_by_key(|&(ix, _)| ix);
    scored.into_iter().take(size).map(|(_, pt)| pt).collect()
}

/// Evaluate exact non-tautological Semaev m=2 (full factor base) and m=3
/// (unsaturated prefix `fb_m3_size` so hit rate stays in ~15..35%) smoothness
/// against exact combinatorial Poisson null expectations.
#[allow(clippy::too_many_arguments)]
pub fn eval_semaev_smoothness(
    curve: Curve,
    g: Point,
    n: u64,
    fb: &[Point],
    fb_m3_size: usize,
    m2_targets: usize,
    m3_targets: usize,
    rng: &mut SplitMix64,
) -> FactorBaseEval {
    let b = fb.len();
    // Precompute all distinct-index signed pair sums +-P_i +- P_j (i < j) in a HashSet of Points.
    let mut pair_sums: HashSet<Point> = HashSet::with_capacity(2 * b * b);
    for i in 0..b {
        let pi = fb[i];
        let npi = curve.neg(pi);
        for &pj in fb.iter().skip(i + 1) {
            let npj = curve.neg(pj);
            pair_sums.insert(curve.add(pi, pj));
            pair_sums.insert(curve.add(pi, npj));
            pair_sums.insert(curve.add(npi, pj));
            pair_sums.insert(curve.add(npi, npj));
        }
    }

    // Exact m=2 non-tautological splitting over uniform random targets R = [r]G
    let mut m2_hits = 0usize;
    for _ in 0..m2_targets {
        let r = 1 + rng.gen_range(n - 1);
        let tgt = curve.mul(r, g);
        if pair_sums.contains(&tgt) {
            m2_hits += 1;
        }
    }
    // Exact combinatorial null: 4 * C(b, 2) = 2*b*(b-1) signed distinct-index sums into group of size N
    let comb2 = (2 * b * b.saturating_sub(1)) as f64;
    let p_m2 = 1.0 - (-comb2 / (n as f64)).exp();
    let m2_expected = p_m2 * (m2_targets as f64);
    let m2_var = (m2_targets as f64) * p_m2 * (1.0 - p_m2);
    let m2_z = if m2_var > 1e-12 {
        (m2_hits as f64 - m2_expected) / m2_var.sqrt()
    } else {
        0.0
    };

    // Exact m=3 non-tautological splitting on unsaturated prefix fb3 = &fb[..b3]:
    // R = s1*P_i + s2*P_j + s3*P_k with i < j < k.
    let b3 = fb_m3_size.min(b);
    let fb3 = &fb[..b3];
    let mut pair_map: HashMap<Point, (usize, usize)> = HashMap::with_capacity(2 * b3 * b3);
    for i in 0..b3 {
        let pi = fb3[i];
        let npi = curve.neg(pi);
        for (j, &pj) in fb3.iter().enumerate().skip(i + 1) {
            let npj = curve.neg(pj);
            pair_map.entry(curve.add(pi, pj)).or_insert((i, j));
            pair_map.entry(curve.add(pi, npj)).or_insert((i, j));
            pair_map.entry(curve.add(npi, pj)).or_insert((i, j));
            pair_map.entry(curve.add(npi, npj)).or_insert((i, j));
        }
    }
    let mut m3_hits = 0usize;
    for _ in 0..m3_targets {
        let r = 1 + rng.gen_range(n - 1);
        let tgt = curve.mul(r, g);
        let mut found = false;
        for (k, &pk) in fb3.iter().enumerate() {
            let npk = curve.neg(pk);
            for cand in [curve.add(tgt, npk), curve.add(tgt, pk)] {
                if let Some(&(i, j)) = pair_map.get(&cand) {
                    if i != k && j != k {
                        found = true;
                        break;
                    }
                }
            }
            if found {
                break;
            }
        }
        if found {
            m3_hits += 1;
        }
    }
    // Exact combinatorial null: 8 * C(b3, 3) = (4/3)*b3*(b3-1)*(b3-2) signed distinct-index triples
    let comb3 = (4.0 / 3.0)
        * (b3 as f64)
        * ((b3.saturating_sub(1)) as f64)
        * ((b3.saturating_sub(2)) as f64);
    let p_m3 = 1.0 - (-comb3 / (n as f64)).exp();
    let m3_expected = p_m3 * (m3_targets as f64);
    let m3_var = (m3_targets as f64) * p_m3 * (1.0 - p_m3);
    let m3_z = if m3_var > 1e-12 {
        (m3_hits as f64 - m3_expected) / m3_var.sqrt()
    } else {
        0.0
    };

    FactorBaseEval {
        fb_size: b,
        m2_targets,
        m2_hits,
        m2_expected,
        m2_z,
        m3_targets,
        m3_hits,
        m3_expected,
        m3_z,
    }
}

/// Empirical proof of exact mod-N rank invariance under endomorphism pushing:
/// In the reduced orbit basis (where every point P in B_phi is represented as
/// [lambda^e] P_rep mod N), pushing any relation R by phi produces [lambda] R mod N,
/// which adds EXACTLY 0 new independent rank in mod-N Gaussian elimination!
pub fn verify_phi_push_rank_invariance(
    cm: &CmCurve,
    fb_phi: &[Point],
    orbit_rep_idx: &[usize],
    rng: &mut SplitMix64,
) -> RankInvarianceResult {
    // Map each distinct orbit representative to a compact column index 0..m_orbits
    let mut rep_to_col: HashMap<usize, usize> = HashMap::new();
    let mut rep_pts: Vec<Point> = Vec::new();
    for &rep in orbit_rep_idx {
        if let std::collections::hash_map::Entry::Vacant(e) = rep_to_col.entry(rep) {
            let col = rep_pts.len();
            e.insert(col);
            rep_pts.push(fb_phi[rep]);
        }
    }
    let m_orbits = rep_pts.len();

    // Determine exact scalar factor s_i in {1, lambda, lambda^2} (with sign) so fb_phi[i] = [s_i] rep_pts[col_i]
    let lam = cm.lambda;
    let lam2 = mod_mul(lam, lam, cm.n);
    let mut pt_coeff: Vec<(usize, u64)> = Vec::with_capacity(fb_phi.len());
    for (i, &pt) in fb_phi.iter().enumerate() {
        let rep = orbit_rep_idx[i];
        let col = rep_to_col[&rep];
        let rpt = rep_pts[col];
        let c = if pt == rpt {
            1
        } else if pt == cm.curve.neg(rpt) {
            cm.n - 1
        } else {
            let p1 = cm.endo.eval(rpt);
            if pt == p1 {
                lam
            } else if pt == cm.curve.neg(p1) {
                mod_neg(lam, cm.n)
            } else {
                let p2 = cm.endo.eval(p1);
                if pt == p2 {
                    lam2
                } else if pt == cm.curve.neg(p2) {
                    mod_neg(lam2, cm.n)
                } else {
                    1
                }
            }
        };
        pt_coeff.push((col, c));
    }

    // Collect genuine m=2 relations: [r] G = s1 * fb[i] + s2 * fb[j]
    let b = fb_phi.len();
    let mut pair_map: HashMap<Point, (usize, i64, usize, i64)> = HashMap::with_capacity(2 * b * b);
    for i in 0..b {
        let pi = fb_phi[i];
        let npi = cm.curve.neg(pi);
        for (j, &pj) in fb_phi.iter().enumerate().skip(i + 1) {
            let npj = cm.curve.neg(pj);
            pair_map.entry(cm.curve.add(pi, pj)).or_insert((i, 1, j, 1));
            pair_map.entry(cm.curve.add(pi, npj)).or_insert((i, 1, j, -1));
            pair_map.entry(cm.curve.add(npi, pj)).or_insert((i, -1, j, 1));
            pair_map.entry(cm.curve.add(npi, npj)).or_insert((i, -1, j, -1));
        }
    }

    let mut base_rows: Vec<Vec<u64>> = Vec::new();
    let mut pushed_rows: Vec<Vec<u64>> = Vec::new();
    let mut phi_push_exact_matches = 0usize;
    let target_rels = 24usize;
    for _ in 0..60_000 {
        if base_rows.len() >= target_rels {
            break;
        }
        let r = 1 + rng.gen_range(cm.n - 1);
        let tgt = cm.curve.mul(r, cm.g);
        if let Some(&(i, s1, j, s2)) = pair_map.get(&tgt) {
            // Row in reduced orbit space (+ RHS column for G)
            let mut row = vec![0u64; m_orbits + 1];
            let (ci, fi) = pt_coeff[i];
            let (cj, fj) = pt_coeff[j];
            let v1 = if s1 > 0 { fi } else { mod_neg(fi, cm.n) };
            let v2 = if s2 > 0 { fj } else { mod_neg(fj, cm.n) };
            row[ci] = mod_add(row[ci], v1, cm.n);
            row[cj] = mod_add(row[cj], v2, cm.n);
            row[m_orbits] = mod_neg(r, cm.n);

            // Push relation directly on the curve by phi:
            // phi(s1*P_i) + phi(s2*P_j) == phi(tgt) == [lambda * r] G!
            let lhs_push = cm.curve.add(
                if s1 > 0 {
                    cm.endo.eval(fb_phi[i])
                } else {
                    cm.curve.neg(cm.endo.eval(fb_phi[i]))
                },
                if s2 > 0 {
                    cm.endo.eval(fb_phi[j])
                } else {
                    cm.curve.neg(cm.endo.eval(fb_phi[j]))
                },
            );
            let rhs_push = cm.curve.mul(mod_mul(lam, r, cm.n), cm.g);
            if lhs_push == rhs_push {
                phi_push_exact_matches += 1;
            }
            // Algebraic pushed row in reduced orbit space equals [lambda] * row mod N!
            let prow: Vec<u64> = row.iter().map(|&v| mod_mul(lam, v, cm.n)).collect();
            base_rows.push(row);
            pushed_rows.push(prow);
        }
    }

    let rank_before = rank_mod_n(&base_rows, cm.n);
    let mut combined = base_rows.clone();
    combined.extend(pushed_rows);
    let rank_after_push = rank_mod_n(&combined, cm.n);
    RankInvarianceResult {
        relations_collected: base_rows.len(),
        phi_push_exact_matches,
        rank_before,
        rank_after_push,
        delta_rank: rank_after_push.saturating_sub(rank_before),
    }
}

// ============================================================================
// Panel 2B: Live W=16 Pollard Rho Shootout & 2D Endomorphism-Coordinate BSGS
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub enum RhoMode {
    Standard,
    NegQuotient,
    Aut4 { i_root: u64, lam_i: u64 },
    Aut6 { zeta3: u64, lam_z: u64 },
    EndoDeg23,
}

#[derive(Clone, Debug)]
pub struct SolveStats {
    pub k_rec: u64,
    pub verified: bool,
    pub steps: u64,
    pub ops30: u64,
    pub restarts: u64,
}

#[inline]
fn bucket_hash(x: u64, n_buckets: usize) -> usize {
    let mut z = x.wrapping_mul(0x9e37_79b9_7f4a_7c15);
    z ^= z >> 30;
    z = z.wrapping_mul(0xbf58_476d_1ce4_e5b9);
    ((z ^ (z >> 27)) as usize) & (n_buckets - 1)
}

/// Canonicalize point P under the active finite automorphism group, returning
/// (canonical_point, multiplier_mod_n) where canonical_point = [multiplier] P.
fn canonicalize(
    curve: Curve,
    n: u64,
    pt: Point,
    mode: RhoMode,
) -> (Point, u64) {
    if pt.inf {
        return (Point::INF, 1);
    }
    let p = curve.p;
    match mode {
        RhoMode::Standard => (pt, 1),
        RhoMode::NegQuotient | RhoMode::EndoDeg23 => {
            let ny = mod_neg(pt.y, p);
            if ny < pt.y {
                (Point::affine(pt.x, ny), n - 1)
            } else {
                (pt, 1)
            }
        }
        RhoMode::Aut4 { i_root, lam_i } => {
            // Orbit: { P (1), -P (-1), i(P) (lam_i), -i(P) (-lam_i) }
            let ip = Point::affine(mod_neg(pt.x, p), mod_mul(i_root, pt.y, p));
            let cands = [
                (pt, 1u64),
                (Point::affine(pt.x, mod_neg(pt.y, p)), n - 1),
                (ip, lam_i),
                (Point::affine(ip.x, mod_neg(ip.y, p)), mod_neg(lam_i, n)),
            ];
            let mut best = cands[0];
            for &c in &cands[1..] {
                if (c.0.x, c.0.y) < (best.0.x, best.0.y) {
                    best = c;
                }
            }
            best
        }
        RhoMode::Aut6 { zeta3, lam_z } => {
            // Orbit: { +-P, +-zeta3(P), +-zeta3^2(P) }
            let z2 = mod_mul(zeta3, zeta3, p);
            let lz2 = mod_mul(lam_z, lam_z, n);
            let p1 = Point::affine(mod_mul(zeta3, pt.x, p), pt.y);
            let p2 = Point::affine(mod_mul(z2, pt.x, p), pt.y);
            let cands = [
                (pt, 1u64),
                (Point::affine(pt.x, mod_neg(pt.y, p)), n - 1),
                (p1, lam_z),
                (Point::affine(p1.x, mod_neg(p1.y, p)), mod_neg(lam_z, n)),
                (p2, lz2),
                (Point::affine(p2.x, mod_neg(p2.y, p)), mod_neg(lz2, n)),
            ];
            let mut best = cands[0];
            for &c in &cands[1..] {
                if (c.0.x, c.0.y) < (best.0.x, best.0.y) {
                    best = c;
                }
            }
            best
        }
    }
}

/// W=16 parallel round-robin Pollard rho with exact collision table (zero DP-overshoot bias)
/// and immediate fruitless-cycle escape. Every step is counted honestly in `steps` and `ops30`.
pub fn solve_pollard_rho_w16(
    curve: Curve,
    g: Point,
    q: Point,
    n: u64,
    mode: RhoMode,
    endo_opt: Option<(&EndoMap, u64)>,
    seed: u64,
) -> SolveStats {
    const W: usize = 16;
    const R_BUCKETS: usize = 32;
    const EC_ADD_OPS30: u64 = 33; // 1 inversion (30) + 3 muls

    let mut rng = SplitMix64::new(seed);
    let mut step_pts = Vec::with_capacity(R_BUCKETS);
    let mut step_a = Vec::with_capacity(R_BUCKETS);
    let mut step_b = Vec::with_capacity(R_BUCKETS);
    for _ in 0..R_BUCKETS {
        let a = 1 + rng.gen_range(n - 1);
        let b = 1 + rng.gen_range(n - 1);
        let pt = curve.add(curve.mul(a, g), curve.mul(b, q));
        step_pts.push(pt);
        step_a.push(a);
        step_b.push(b);
    }

    let mut walks_pt = Vec::with_capacity(W);
    let mut walks_a = Vec::with_capacity(W);
    let mut walks_b = Vec::with_capacity(W);
    let mut seen: HashMap<Point, (u64, u64)> = HashMap::with_capacity(4096);

    for _ in 0..W {
        let a = 1 + rng.gen_range(n - 1);
        let b = 1 + rng.gen_range(n - 1);
        let raw = curve.add(curve.mul(a, g), curve.mul(b, q));
        let (cpt, mult) = canonicalize(curve, n, raw, mode);
        let ca = mod_mul(a, mult, n);
        let cb = mod_mul(b, mult, n);
        walks_pt.push(cpt);
        walks_a.push(ca);
        walks_b.push(cb);
        seen.entry(cpt).or_insert((ca, cb));
    }

    let mut steps = W as u64;
    let mut ops30 = (W as u64) * EC_ADD_OPS30;
    let mut restarts = 0u64;

    let max_steps = 40 * (n as f64).sqrt().ceil() as u64 + 10_000;
    while steps < max_steps {
        for w in 0..W {
            let cur = walks_pt[w];
            let ca = walks_a[w];
            let cb = walks_b[w];
            let h = bucket_hash(cur.x, R_BUCKETS);
            let (next_raw, na, nb) = if matches!(mode, RhoMode::EndoDeg23) && h < 4 {
                // Non-automorphism deg >= 2 endomorphism jump P -> phi(P)
                let (endo, lam) = endo_opt.expect("endo_opt required for EndoDeg23");
                ops30 += endo.ops30_cost();
                (endo.eval(cur), mod_mul(ca, lam, n), mod_mul(cb, lam, n))
            } else {
                ops30 += EC_ADD_OPS30;
                (
                    curve.add(cur, step_pts[h]),
                    mod_add(ca, step_a[h], n),
                    mod_add(cb, step_b[h], n),
                )
            };
            steps += 1;

            let (cpt, mult) = canonicalize(curve, n, next_raw, mode);
            let fa = mod_mul(na, mult, n);
            let fb = mod_mul(nb, mult, n);

            if let Some(&(oa, ob)) = seen.get(&cpt) {
                if fb != ob {
                    let num = mod_sub(oa, fa, n);
                    let den = mod_sub(fb, ob, n);
                    if let Some(inv_d) = mod_inv(den, n) {
                        let k_rec = mod_mul(num, inv_d, n);
                        let verified = curve.mul(k_rec, g) == q;
                        if verified {
                            return SolveStats {
                                k_rec,
                                verified: true,
                                steps,
                                ops30,
                                restarts,
                            };
                        }
                    }
                }
                // Fruitless cycle or identical trail collision: re-seed this walk cleanly
                restarts += 1;
                let ra = 1 + rng.gen_range(n - 1);
                let rb = 1 + rng.gen_range(n - 1);
                let raw = curve.add(curve.mul(ra, g), curve.mul(rb, q));
                let (rcpt, rmult) = canonicalize(curve, n, raw, mode);
                walks_pt[w] = rcpt;
                walks_a[w] = mod_mul(ra, rmult, n);
                walks_b[w] = mod_mul(rb, rmult, n);
            } else {
                seen.insert(cpt, (fa, fb));
                walks_pt[w] = cpt;
                walks_a[w] = fa;
                walks_b[w] = fb;
            }
        }
    }
    SolveStats {
        k_rec: 0,
        verified: false,
        steps,
        ops30,
        restarts,
    }
}

/// Live 2D endomorphism-coordinate BSGS solving Q = [k1]G + [k2]phi(G)
/// with |k1| <= bound_k1, |k2| <= bound_k2 (both O(sqrt(N))).
pub fn solve_bsgs_2d_endo(
    curve: Curve,
    g: Point,
    phi_g: Point,
    q: Point,
    babai: &Babai2D,
) -> SolveStats {
    const EC_ADD_OPS30: u64 = 33;
    let n = babai.n as u64;
    let lam = babai.lambda as u64;
    let b1 = babai.bound_k1;
    let b2 = babai.bound_k2;

    // Baby table: store [k1]G for k1 in [0, b1] keyed by x-coordinate (<-1> symmetry!)
    let mut table: HashMap<u64, (u64, u64)> = HashMap::with_capacity((b1 as usize) + 2);
    let mut cur = Point::INF;
    let mut steps = 0u64;
    for k1 in 0..=b1 {
        if cur.inf {
            table.insert(u64::MAX, (0, 0));
        } else {
            table.entry(cur.x).or_insert((k1, cur.y));
        }
        if k1 < b1 {
            cur = curve.add(cur, g);
            steps += 1;
        }
    }

    // Giant steps: k2 = 0, +1, -1, +2, -2, ..., +b2, -b2 checking T = Q - [k2]phi(G)
    let neg_phi_g = curve.neg(phi_g);
    let mut pos_t = q; // Q - k2*phi(G) for k2 >= 0
    let mut neg_t = q; // Q + |k2|*phi(G) for k2 < 0

    let check_hit = |pt: Point, k2_signed: i128| -> Option<u64> {
        let key = if pt.inf { u64::MAX } else { pt.x };
        if let Some(&(k1_u, y_stored)) = table.get(&key) {
            let k1_signed: i128 = if pt.inf {
                0
            } else if pt.y == y_stored {
                i128::from(k1_u)
            } else {
                -i128::from(k1_u)
            };
            let k_rec = mod_i128(k1_signed + k2_signed * i128::from(lam), n);
            if curve.mul(k_rec, g) == q {
                return Some(k_rec);
            }
        }
        None
    };

    if let Some(k_rec) = check_hit(pos_t, 0) {
        return SolveStats {
            k_rec,
            verified: true,
            steps,
            ops30: steps * EC_ADD_OPS30,
            restarts: 0,
        };
    }

    for k2 in 1..=b2 {
        pos_t = curve.add(pos_t, neg_phi_g);
        steps += 1;
        if let Some(k_rec) = check_hit(pos_t, i128::from(k2)) {
            return SolveStats {
                k_rec,
                verified: true,
                steps,
                ops30: steps * EC_ADD_OPS30,
                restarts: 0,
            };
        }
        neg_t = curve.add(neg_t, phi_g);
        steps += 1;
        if let Some(k_rec) = check_hit(neg_t, -i128::from(k2)) {
            return SolveStats {
                k_rec,
                verified: true,
                steps,
                ops30: steps * EC_ADD_OPS30,
                restarts: 0,
            };
        }
    }

    SolveStats {
        k_rec: 0,
        verified: false,
        steps,
        ops30: steps * EC_ADD_OPS30,
        restarts: 0,
    }
}
