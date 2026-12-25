//! Fast-routed `F_{q^3}` Ciani `(2,2,2)` solvers (cold single-target AND amortized multi-target):
//! 1. `ciani_full_only`: `O(log q)` 2-division Vélu routing + `M^{-1}` cubic-GCD `S_3` 0-LP only.
//! 2. `ciani_1lp_2core`: + 1-LP table with strict `|B U L| <= 0.42*sqrt(r)` & `2`-core pruning.
//! 3. `ciani_2lp_gain_2core`: + 2-LP signed gain-graph cycle closing & `2`-core pruning.

use crate::ec::{fq3_canonical_sign, CurveFq3, Pt3};
use crate::fp::{
    fp_add, fp_inv, fp_mul, fp_neg, fp_sqr, fp_sqrt, fp_sub, largest_prime_factor, FpmCounter,
    PolyFp, Rng,
};
use crate::fq3::{Fq3, Fq3Field, PolyFq3};
use crate::solver::{add_r, sub_r, LpKey, OneLpTable, SignedGainGraph2Lp, SparseLinSolver};
use std::collections::{HashMap, HashSet};
use std::time::Instant;

#[derive(Clone, Debug)]
pub struct CurveMeta {
    pub q: u64,
    pub q3: u64,
    pub group_order: u64,
    pub r: u64,
    pub r_bits: f64,
    pub trace: i64,
    pub is_ordinary: bool,
    pub j_not_0_1728: bool,
}

#[derive(Clone, Debug)]
pub struct MethodResult {
    pub method: String,
    pub x_recovered: u64,
    pub route_fpm: u64,
    pub rootfind_fpm: u64,
    pub solve_fpm: u64,
    pub total_fpm: u64,
    pub wall_ns: u64,
    pub fb_size: usize,
    pub lp_used: usize,
    pub pure_ic_ratio: f64,
    pub trials: u64,
    pub relations: usize,
    pub lp_collisions: usize,
    pub gain_edges: usize,
    pub balanced_cycles: usize,
    pub leaves_pruned: usize,
    pub verified: bool,
}

#[derive(Clone, Debug)]
pub struct AmortizedResult {
    pub method: String,
    pub precomp_fpm: u64,
    pub precomp_ns: u64,
    pub precomp_trials: u64,
    pub precomp_gain_edges: usize,
    pub precomp_balanced_cycles: usize,
    pub precomp_lp_collisions: usize,
    pub precomp_lp_used: usize,
    pub precomp_pure_ic_ratio: f64,
    pub fb_size: usize,
    pub online_targets: usize,
    pub mean_online_fpm: f64,
    pub mean_online_ns: f64,
    pub all_online_verified: bool,
}

/// Factor base `B = { P = (x, y) in E(F_{q^3}) : x in F_q }` (canonical mod negation).
fn build_factor_base_fq3(curve: &CurveFq3, c: &mut FpmCounter) -> (Vec<Pt3>, HashMap<u64, usize>) {
    let q = curve.field.q;
    let mut pts = Vec::new();
    let mut map = HashMap::new();
    for x0 in 0..q {
        let x = Fq3::from_fp(x0);
        let rhs = curve.eval_rhs(x, c);
        if let Some(y) = curve.field.sqrt(rhs, c) {
            let s = fq3_canonical_sign(y, q);
            let cy = if s == 1 { y } else { curve.field.neg(y) };
            let idx = pts.len();
            pts.push(Pt3::Aff { x, y: cy });
            map.insert(x0, idx);
        }
    }
    (pts, map)
}

#[inline]
fn pure_ic_cap(r: u64, fb_size: usize, cap_ratio: f64) -> usize {
    let budget = (cap_ratio * (r as f64).sqrt()).floor() as isize;
    (budget - fb_size as isize).max(0) as usize
}

/// Invert a `3 x 3` matrix over `F_q`. Returns `None` if singular.
fn inv_3x3_fp(m: [[u64; 3]; 3], q: u64, c: &mut FpmCounter) -> Option<[[u64; 3]; 3]> {
    let c00 = fp_sub(fp_mul(m[1][1], m[2][2], q, c), fp_mul(m[1][2], m[2][1], q, c), q);
    let c01 = fp_sub(fp_mul(m[1][2], m[2][0], q, c), fp_mul(m[1][0], m[2][2], q, c), q);
    let c02 = fp_sub(fp_mul(m[1][0], m[2][1], q, c), fp_mul(m[1][1], m[2][0], q, c), q);
    let det = fp_add(
        fp_add(fp_mul(m[0][0], c00, q, c), fp_mul(m[0][1], c01, q, c), q),
        fp_mul(m[0][2], c02, q, c),
        q,
    );
    if det == 0 {
        return None;
    }
    let inv_det = fp_inv(det, q, c);
    let c10 = fp_sub(fp_mul(m[0][2], m[2][1], q, c), fp_mul(m[0][1], m[2][2], q, c), q);
    let c11 = fp_sub(fp_mul(m[0][0], m[2][2], q, c), fp_mul(m[0][2], m[2][0], q, c), q);
    let c12 = fp_sub(fp_mul(m[0][1], m[2][0], q, c), fp_mul(m[0][0], m[2][1], q, c), q);
    let c20 = fp_sub(fp_mul(m[0][1], m[1][2], q, c), fp_mul(m[0][2], m[1][1], q, c), q);
    let c21 = fp_sub(fp_mul(m[0][2], m[1][0], q, c), fp_mul(m[0][0], m[1][2], q, c), q);
    let c22 = fp_sub(fp_mul(m[0][0], m[1][1], q, c), fp_mul(m[0][1], m[1][0], q, c), q);

    Some([
        [
            fp_mul(c00, inv_det, q, c),
            fp_mul(c10, inv_det, q, c),
            fp_mul(c20, inv_det, q, c),
        ],
        [
            fp_mul(c01, inv_det, q, c),
            fp_mul(c11, inv_det, q, c),
            fp_mul(c21, inv_det, q, c),
        ],
        [
            fp_mul(c02, inv_det, q, c),
            fp_mul(c12, inv_det, q, c),
            fp_mul(c22, inv_det, q, c),
        ],
    ])
}

/// Fast `O(1)` exact `S_3(e1, e2; x3) = 0` solver over `F_{q^3}` via `3x3` basis separation.
fn solve_s3_basis_elim_fq3(
    curve: &CurveFq3,
    x3: Fq3,
    c: &mut FpmCounter,
    rng: &mut Rng,
) -> Option<(u64, u64)> {
    let q = curve.field.q;
    let two = Fq3::from_fp(2 % q);
    let four = Fq3::from_fp(4 % q);
    let a = curve.a;
    let b = curve.b;

    let x3_sq = curve.field.sqr(x3, c);
    let neg_two_x3 = curve.field.neg(curve.field.mul(two, x3, c));
    let m = [
        [x3_sq.a0, neg_two_x3.a0, 1],
        [x3_sq.a1, neg_two_x3.a1, 0],
        [x3_sq.a2, neg_two_x3.a2, 0],
    ];
    let inv_m = inv_3x3_fp(m, q, c)?;

    let c_e1 = curve.field.sub(
        curve.field.neg(curve.field.mul(two, curve.field.mul(a, x3, c), c)),
        curve.field.mul(four, b, c),
    );
    let c_e2 = curve.field.sub(
        curve.field.neg(curve.field.mul(four, x3_sq, c)),
        curve.field.mul(two, a, c),
    );
    let c_1 = curve.field.sub(
        curve.field.sqr(a, c),
        curve.field.mul(four, curve.field.mul(b, x3, c), c),
    );

    let apply_inv_neg = |v: Fq3, c: &mut FpmCounter| -> [u64; 3] {
        let mut out = [0u64; 3];
        for (i, row) in inv_m.iter().enumerate() {
            let s = fp_add(
                fp_add(fp_mul(row[0], v.a0, q, c), fp_mul(row[1], v.a1, q, c), q),
                fp_mul(row[2], v.a2, q, c),
                q,
            );
            out[i] = fp_neg(s, q);
        }
        out
    };

    let l_e1 = apply_inv_neg(c_e1, c);
    let l_e2 = apply_inv_neg(c_e2, c);
    let l_1 = apply_inv_neg(c_1, c);

    let (a0, b0, c0) = (l_e1[0], l_e2[0], l_1[0]);
    let (a1, b1, c1) = (l_e1[1], l_e2[1], l_1[1]);
    let (a2, b2, c2) = (l_e1[2], l_e2[2], l_1[2]);

    let p_d = PolyFp::trim(vec![fp_neg(a1, q), 1]);
    let p_n = PolyFp::trim(vec![c1, b1]);
    let p_q2 = PolyFp::trim(vec![fp_neg(c2, q), fp_neg(b2, q), 1]);
    let f2 = p_q2.mul(&p_d, q, c).sub(
        &PolyFp::trim(p_n.coeffs.iter().map(|&v| fp_mul(a2, v, q, c)).collect()),
        q,
    );

    let pn_sq = p_n.mul(&p_n, q, c);
    let a0_pnd = PolyFp::trim(
        p_n.mul(&p_d, q, c)
            .coeffs
            .iter()
            .map(|&v| fp_mul(a0, v, q, c))
            .collect(),
    );
    let pd_sq = p_d.mul(&p_d, q, c);
    let f0 = pn_sq
        .sub(&a0_pnd, q)
        .sub(&PolyFp::trim(vec![c0, b0]).mul(&pd_sq, q, c), q);

    let g = PolyFp::gcd(f0, f2, q, c);
    if g.deg() <= 0 {
        return None;
    }
    let e2_roots = g.roots_in_fq(q, c, rng);
    let inv2 = fp_inv(2 % q, q, c);
    for e2 in e2_roots {
        let den = fp_sub(e2, a1, q);
        if den == 0 {
            continue;
        }
        let num = fp_add(fp_mul(b1, e2, q, c), c1, q);
        let e1 = fp_mul(num, fp_inv(den, q, c), q, c);
        let disc = fp_sub(fp_sqr(e1, q, c), fp_mul(4 % q, e2, q, c), q);
        if let Some(s) = fp_sqrt(disc, q, c) {
            let x1 = fp_mul(fp_add(e1, s, q), inv2, q, c);
            let x2 = fp_mul(fp_sub(e1, s, q), inv2, q, c);
            return Some((x1, x2));
        }
    }
    None
}

/// Fast `O(log q)` 2-division polynomial root finding + Vélu 2-isogeny `E -> E_Ciani` (target-free).
fn route_curve_to_ciani(
    curve: &CurveFq3,
    g: Pt3,
    rng: &mut Rng,
) -> (CurveFq3, Fq3, Fq3, Pt3, u64, u64) {
    let mut rc = FpmCounter::new();
    let div2_poly = PolyFq3::trim(vec![curve.b, curve.a, Fq3::zero(), Fq3::one()]);
    let roots = div2_poly.roots_in_fq3(&curve.field, &mut rc, rng);
    let rootfind_fpm = rc.muls;
    let x0 = roots[0];
    let (e_ciani, t) = curve.velu_2_isogeny(x0, &mut rc);
    let g_p = curve.velu_2_eval(x0, t, g, &mut rc);
    (e_ciani, x0, t, g_p, rootfind_fpm, rc.muls)
}

#[derive(Clone, Copy)]
pub enum CianiMode {
    FullOnly,
    OneLp2Core,
    TwoLpGain2Core,
}

impl CianiMode {
    pub fn name(self) -> &'static str {
        match self {
            CianiMode::FullOnly => "ciani_full_only",
            CianiMode::OneLp2Core => "ciani_1lp_2core",
            CianiMode::TwoLpGain2Core => "ciani_2lp_gain_2core",
        }
    }
}

/// Unified cold single-target fast-routed `F_{q^3}` Ciani solver.
pub fn solve_ciani_mode(
    curve: &CurveFq3,
    g: Pt3,
    q_pt: Pt3,
    r: u64,
    seed: u64,
    mode: CianiMode,
    cap_ratio: f64,
) -> MethodResult {
    let t0 = Instant::now();
    let mut rng = Rng::new(seed);
    let (e_ciani, x0, t, g_p, rootfind_fpm, route_g_fpm) = route_curve_to_ciani(curve, g, &mut rng);
    let mut q_rc = FpmCounter::new();
    let q_p = curve.velu_2_eval(x0, t, q_pt, &mut q_rc);
    let route_fpm = route_g_fpm + q_rc.muls;

    let mut sc = FpmCounter::new();
    let (fb_pts, fb_map) = build_factor_base_fq3(&e_ciani, &mut sc);
    let fb_size = fb_pts.len();
    let max_lp = match mode {
        CianiMode::FullOnly => 0,
        CianiMode::OneLp2Core | CianiMode::TwoLpGain2Core => pure_ic_cap(r, fb_size, cap_ratio),
    };

    let mut solver = SparseLinSolver::new(r);
    let mut one_lp = OneLpTable::new(r, max_lp);
    let mut gain2 = SignedGainGraph2Lp::new(r, max_lp);
    let mut seen_lp: HashSet<LpKey> = HashSet::new();
    let q = e_ciani.field.q;
    let mut trials = 0u64;

    let finalize = |x_rec: u64,
                    trials: u64,
                    solver: &SparseLinSolver,
                    one_lp: &mut OneLpTable,
                    gain2: &mut SignedGainGraph2Lp,
                    seen_lp: &HashSet<LpKey>,
                    sc_muls: u64| {
        one_lp.finish_prune();
        gain2.finish_prune();
        let lp_used = match mode {
            CianiMode::FullOnly => 0,
            CianiMode::OneLp2Core => one_lp.len(),
            CianiMode::TwoLpGain2Core => seen_lp.len(),
        };
        let ratio = (fb_size + lp_used) as f64 / (r as f64).sqrt();
        let mut vc = FpmCounter::new();
        let ok = curve.scalar_mul(g, x_rec, &mut vc) == q_pt;
        MethodResult {
            method: mode.name().to_string(),
            x_recovered: x_rec,
            route_fpm,
            rootfind_fpm,
            solve_fpm: sc_muls,
            total_fpm: route_fpm + sc_muls,
            wall_ns: t0.elapsed().as_nanos() as u64,
            fb_size,
            lp_used,
            pure_ic_ratio: ratio,
            trials,
            relations: solver.relations,
            lp_collisions: one_lp.lp_collisions,
            gain_edges: gain2.gain_edges,
            balanced_cycles: gain2.balanced_cycles,
            leaves_pruned: match mode {
                CianiMode::FullOnly => 0,
                CianiMode::OneLp2Core => one_lp.leaves_pruned,
                CianiMode::TwoLpGain2Core => one_lp.leaves_pruned + gain2.leaves_pruned,
            },
            verified: ok,
        }
    };

    loop {
        trials += 1;
        let a_coef = rng.next_mod(r - 1) + 1;
        let b_coef = rng.next_mod(r - 1) + 1;
        let r_pt = e_ciani.add(
            e_ciani.scalar_mul(g_p, a_coef, &mut sc),
            e_ciani.scalar_mul(q_p, b_coef, &mut sc),
            &mut sc,
        );

        // 0. Check 2-sparse direct split R = s1*P1 + s2*P2
        if let Pt3::Aff { x: xr, .. } = r_pt {
            if let Some((x1, x2)) = solve_s3_basis_elim_fq3(&e_ciani, xr, &mut sc, &mut rng) {
                if let (Some(&i1), Some(&i2)) = (fb_map.get(&x1), fb_map.get(&x2)) {
                    let p1 = fb_pts[i1];
                    let p2 = fb_pts[i2];
                    for &s1 in &[1i8, -1i8] {
                        let sp1 = if s1 == 1 { p1 } else { e_ciani.neg(p1) };
                        for &s2 in &[1i8, -1i8] {
                            let sp2 = if s2 == 1 { p2 } else { e_ciani.neg(p2) };
                            if e_ciani.add(sp1, sp2, &mut sc) == r_pt {
                                if let Some(x_rec) =
                                    solver.add_relation(&[(i1, s1), (i2, s2)], a_coef, b_coef)
                                {
                                    return finalize(
                                        x_rec, trials, &solver, &mut one_lp, &mut gain2, &seen_lp,
                                        sc.muls,
                                    );
                                }
                            }
                        }
                    }
                }
            }
        }

        let mut lp_hits_this_trial: Vec<(LpKey, i8, usize, i8)> = Vec::new();

        // 1. Scan P0 in B: R - P0 = rem
        for (i0, &p0) in fb_pts.iter().enumerate() {
            let rem = e_ciani.add(r_pt, e_ciani.neg(p0), &mut sc);
            if let Pt3::Aff { x: xr, y: yr } = rem {
                if xr.is_in_fp() {
                    if let Some(&il) = fb_map.get(&xr.a0) {
                        let pl = fb_pts[il];
                        let sl = if rem == pl { 1 } else { -1 };
                        if let Some(x_rec) =
                            solver.add_relation(&[(i0, 1), (il, sl)], a_coef, b_coef)
                        {
                            return finalize(
                                x_rec, trials, &solver, &mut one_lp, &mut gain2, &seen_lp, sc.muls,
                            );
                        }
                        continue;
                    }
                }

                let mut hit_full = false;
                if let Some((x1, x2)) = solve_s3_basis_elim_fq3(&e_ciani, xr, &mut sc, &mut rng) {
                    if let (Some(&i1), Some(&i2)) = (fb_map.get(&x1), fb_map.get(&x2)) {
                        let p1 = fb_pts[i1];
                        let p2 = fb_pts[i2];
                        for &s1 in &[1i8, -1i8] {
                            let sp1 = if s1 == 1 { p1 } else { e_ciani.neg(p1) };
                            for &s2 in &[1i8, -1i8] {
                                let sp2 = if s2 == 1 { p2 } else { e_ciani.neg(p2) };
                                if e_ciani.add(sp1, sp2, &mut sc) == rem {
                                    hit_full = true;
                                    if let Some(x_rec) = solver.add_relation(
                                        &[(i0, 1), (i1, s1), (i2, s2)],
                                        a_coef,
                                        b_coef,
                                    ) {
                                        return finalize(
                                            x_rec, trials, &solver, &mut one_lp, &mut gain2,
                                            &seen_lp, sc.muls,
                                        );
                                    }
                                    break;
                                }
                            }
                            if hit_full {
                                break;
                            }
                        }
                    }
                }
                if hit_full {
                    break;
                }

                if !matches!(mode, CianiMode::FullOnly) && !xr.is_in_fp() {
                    let key: LpKey = (xr.a0, xr.a1, xr.a2);
                    let sl = fq3_canonical_sign(yr, q);
                    let can_use = seen_lp.contains(&key) || seen_lp.len() < max_lp;
                    if can_use {
                        seen_lp.insert(key);
                        if let Some((full_terms, da, db)) =
                            one_lp.insert_or_collide(key, sl, &[(i0, 1)], a_coef, b_coef)
                        {
                            if let Some(x_rec) = solver.add_relation_mod(&full_terms, da, db) {
                                return finalize(
                                    x_rec, trials, &solver, &mut one_lp, &mut gain2, &seen_lp,
                                    sc.muls,
                                );
                            }
                        }
                        if matches!(mode, CianiMode::TwoLpGain2Core) {
                            lp_hits_this_trial.push((key, sl, i0, 1));
                        }
                    }
                }
            }
        }

        // 2. Pair 1-LP hits on the SAME R to form signed 2-LP edges
        if matches!(mode, CianiMode::TwoLpGain2Core) && lp_hits_this_trial.len() >= 2 {
            let a2 = ((a_coef as u128 * 2) % r as u128) as u64;
            let b2 = ((b_coef as u128 * 2) % r as u128) as u64;
            let first = lp_hits_this_trial[0];
            for &second in &lp_hits_this_trial[1..] {
                if first.0 == second.0 {
                    continue;
                }
                if let Some((fb_terms, ca, cb)) = gain2.add_edge(
                    (first.0, first.1),
                    (second.0, second.1),
                    &[(first.2, first.3), (second.2, second.3)],
                    a2,
                    b2,
                ) {
                    if let Some(x_rec) = solver.add_relation_mod(&fb_terms, ca, cb) {
                        return finalize(
                            x_rec, trials, &solver, &mut one_lp, &mut gain2, &seen_lp, sc.muls,
                        );
                    }
                }
            }
        }
    }
}

/// Measure exact amortized multi-target cost (`precomp / K + mean_online`) by:
/// 1. Offline (target-free): route `E -> E_Ciani`, build `B`, and collect relations `R = a*G`
///    until `B` reaches full rank `|B|` and back-substitute `{log_G(P_i)}`.
/// 2. Online (`targets.len()` independent blind targets `Q_j`): descend `R = a*G + Q_j` into
///    `{log_G(P_i)}` (and resolved `1-LP` logs if enabled) and verify `[x_j]G == Q_j`.
pub fn measure_ciani_amortized(
    curve: &CurveFq3,
    g: Pt3,
    targets: &[Pt3],
    r: u64,
    seed: u64,
    mode: CianiMode,
    cap_ratio: f64,
) -> AmortizedResult {
    let t_pre = Instant::now();
    let mut rng = Rng::new(seed);
    let (e_ciani, x0, t, g_p, _rf_fpm, route_fpm) = route_curve_to_ciani(curve, g, &mut rng);

    let mut sc = FpmCounter::new();
    let (fb_pts, fb_map) = build_factor_base_fq3(&e_ciani, &mut sc);
    let fb_size = fb_pts.len();
    let max_lp = match mode {
        CianiMode::FullOnly => 0,
        CianiMode::OneLp2Core | CianiMode::TwoLpGain2Core => pure_ic_cap(r, fb_size, cap_ratio),
    };

    let mut solver = SparseLinSolver::new(r);
    let mut one_lp = OneLpTable::new(r, max_lp);
    let mut gain2 = SignedGainGraph2Lp::new(r, max_lp);
    let mut seen_lp: HashSet<LpKey> = HashSet::new();
    let q = e_ciani.field.q;
    let mut precomp_trials = 0u64;

    while solver.pivot_count() < fb_size {
        precomp_trials += 1;
        let a_coef = rng.next_mod(r - 1) + 1;
        let r_pt = e_ciani.scalar_mul(g_p, a_coef, &mut sc);

        if let Pt3::Aff { x: xr, .. } = r_pt {
            if let Some((x1, x2)) = solve_s3_basis_elim_fq3(&e_ciani, xr, &mut sc, &mut rng) {
                if let (Some(&i1), Some(&i2)) = (fb_map.get(&x1), fb_map.get(&x2)) {
                    let p1 = fb_pts[i1];
                    let p2 = fb_pts[i2];
                    for &s1 in &[1i8, -1i8] {
                        let sp1 = if s1 == 1 { p1 } else { e_ciani.neg(p1) };
                        for &s2 in &[1i8, -1i8] {
                            let sp2 = if s2 == 1 { p2 } else { e_ciani.neg(p2) };
                            if e_ciani.add(sp1, sp2, &mut sc) == r_pt {
                                solver.add_relation(&[(i1, s1), (i2, s2)], a_coef, 0);
                            }
                        }
                    }
                }
            }
        }
        if solver.pivot_count() == fb_size {
            break;
        }

        let mut lp_hits_this_trial: Vec<(LpKey, i8, usize, i8)> = Vec::new();
        for (i0, &p0) in fb_pts.iter().enumerate() {
            let rem = e_ciani.add(r_pt, e_ciani.neg(p0), &mut sc);
            if let Pt3::Aff { x: xr, y: yr } = rem {
                if xr.is_in_fp() {
                    if let Some(&il) = fb_map.get(&xr.a0) {
                        let pl = fb_pts[il];
                        let sl = if rem == pl { 1 } else { -1 };
                        solver.add_relation(&[(i0, 1), (il, sl)], a_coef, 0);
                        if solver.pivot_count() == fb_size {
                            break;
                        }
                        continue;
                    }
                }
                let mut hit_full = false;
                if let Some((x1, x2)) = solve_s3_basis_elim_fq3(&e_ciani, xr, &mut sc, &mut rng) {
                    if let (Some(&i1), Some(&i2)) = (fb_map.get(&x1), fb_map.get(&x2)) {
                        let p1 = fb_pts[i1];
                        let p2 = fb_pts[i2];
                        for &s1 in &[1i8, -1i8] {
                            let sp1 = if s1 == 1 { p1 } else { e_ciani.neg(p1) };
                            for &s2 in &[1i8, -1i8] {
                                let sp2 = if s2 == 1 { p2 } else { e_ciani.neg(p2) };
                                if e_ciani.add(sp1, sp2, &mut sc) == rem {
                                    hit_full = true;
                                    solver.add_relation(&[(i0, 1), (i1, s1), (i2, s2)], a_coef, 0);
                                    break;
                                }
                            }
                            if hit_full {
                                break;
                            }
                        }
                    }
                }
                if solver.pivot_count() == fb_size {
                    break;
                }
                if hit_full {
                    continue;
                }

                if !matches!(mode, CianiMode::FullOnly) && !xr.is_in_fp() {
                    let key: LpKey = (xr.a0, xr.a1, xr.a2);
                    let sl = fq3_canonical_sign(yr, q);
                    let can_use = seen_lp.contains(&key) || seen_lp.len() < max_lp;
                    if can_use {
                        seen_lp.insert(key);
                        if let Some((full_terms, da, db)) =
                            one_lp.insert_or_collide(key, sl, &[(i0, 1)], a_coef, 0)
                        {
                            solver.add_relation_mod(&full_terms, da, db);
                            if solver.pivot_count() == fb_size {
                                break;
                            }
                        }
                        if matches!(mode, CianiMode::TwoLpGain2Core) {
                            lp_hits_this_trial.push((key, sl, i0, 1));
                        }
                    }
                }
            }
        }
        if solver.pivot_count() < fb_size
            && matches!(mode, CianiMode::TwoLpGain2Core)
            && lp_hits_this_trial.len() >= 2
        {
            let a2 = ((a_coef as u128 * 2) % r as u128) as u64;
            let first = lp_hits_this_trial[0];
            for &second in &lp_hits_this_trial[1..] {
                if first.0 == second.0 {
                    continue;
                }
                if let Some((fb_terms, ca, cb)) = gain2.add_edge(
                    (first.0, first.1),
                    (second.0, second.1),
                    &[(first.2, first.3), (second.2, second.3)],
                    a2,
                    0,
                ) {
                    solver.add_relation_mod(&fb_terms, ca, cb);
                    if solver.pivot_count() == fb_size {
                        break;
                    }
                }
            }
        }
    }

    let fb_logs = solver
        .back_substitute_logs(fb_size)
        .expect("full-rank back-substitution failed");
    let precomp_fpm = route_fpm + sc.muls;
    let precomp_ns = t_pre.elapsed().as_nanos() as u64;
    let precomp_lp_used = match mode {
        CianiMode::FullOnly => 0,
        CianiMode::OneLp2Core => one_lp.len(),
        CianiMode::TwoLpGain2Core => seen_lp.len(),
    };
    let precomp_pure_ic_ratio = (fb_size + precomp_lp_used) as f64 / (r as f64).sqrt();

    // Online query phase: descend each independent target Q_j into {log_G(P_i)} (and 1-LP table).
    let mut sum_online_fpm = 0u64;
    let mut sum_online_ns = 0u64;
    let mut all_ok = true;
    let mut vc = FpmCounter::new();

    for (j, &q_pt) in targets.iter().enumerate() {
        let t_on = Instant::now();
        let mut oc = FpmCounter::new();
        let mut orng = Rng::new(seed ^ 0xA407_1000 ^ (j as u64).wrapping_mul(193));
        let q_p = curve.velu_2_eval(x0, t, q_pt, &mut oc);
        let x_rec = 'search: loop {
            let a_coef = orng.next_mod(r - 1) + 1;
            let r_pt = e_ciani.add(e_ciani.scalar_mul(g_p, a_coef, &mut oc), q_p, &mut oc);

            if let Pt3::Aff { x: xr, .. } = r_pt {
                if let Some((x1, x2)) = solve_s3_basis_elim_fq3(&e_ciani, xr, &mut oc, &mut orng) {
                    if let (Some(&i1), Some(&i2)) = (fb_map.get(&x1), fb_map.get(&x2)) {
                        let p1 = fb_pts[i1];
                        let p2 = fb_pts[i2];
                        for &s1 in &[1i8, -1i8] {
                            let sp1 = if s1 == 1 { p1 } else { e_ciani.neg(p1) };
                            for &s2 in &[1i8, -1i8] {
                                let sp2 = if s2 == 1 { p2 } else { e_ciani.neg(p2) };
                                if e_ciani.add(sp1, sp2, &mut oc) == r_pt {
                                    let l1 = if s1 == 1 { fb_logs[i1] } else { sub_r(0, fb_logs[i1], r) };
                                    let l2 = if s2 == 1 { fb_logs[i2] } else { sub_r(0, fb_logs[i2], r) };
                                    break 'search sub_r(add_r(l1, l2, r), a_coef, r);
                                }
                            }
                        }
                    }
                }
            }

            for (i0, &p0) in fb_pts.iter().enumerate() {
                let rem = e_ciani.add(r_pt, e_ciani.neg(p0), &mut oc);
                if let Pt3::Aff { x: xr, y: yr } = rem {
                    if xr.is_in_fp() {
                        if let Some(&il) = fb_map.get(&xr.a0) {
                            let pl = fb_pts[il];
                            let sl = if rem == pl { 1 } else { -1 };
                            let ll = if sl == 1 { fb_logs[il] } else { sub_r(0, fb_logs[il], r) };
                            break 'search sub_r(add_r(fb_logs[i0], ll, r), a_coef, r);
                        }
                    }
                    if let Some((x1, x2)) = solve_s3_basis_elim_fq3(&e_ciani, xr, &mut oc, &mut orng) {
                        if let (Some(&i1), Some(&i2)) = (fb_map.get(&x1), fb_map.get(&x2)) {
                            let p1 = fb_pts[i1];
                            let p2 = fb_pts[i2];
                            for &s1 in &[1i8, -1i8] {
                                let sp1 = if s1 == 1 { p1 } else { e_ciani.neg(p1) };
                                for &s2 in &[1i8, -1i8] {
                                    let sp2 = if s2 == 1 { p2 } else { e_ciani.neg(p2) };
                                    if e_ciani.add(sp1, sp2, &mut oc) == rem {
                                        let l1 = if s1 == 1 { fb_logs[i1] } else { sub_r(0, fb_logs[i1], r) };
                                        let l2 = if s2 == 1 { fb_logs[i2] } else { sub_r(0, fb_logs[i2], r) };
                                        let sum = add_r(fb_logs[i0], add_r(l1, l2, r), r);
                                        break 'search sub_r(sum, a_coef, r);
                                    }
                                }
                            }
                        }
                    }
                    if !matches!(mode, CianiMode::FullOnly) && !xr.is_in_fp() {
                        let key: LpKey = (xr.a0, xr.a1, xr.a2);
                        if let Some(lp_log) = one_lp.resolve_log(&key, &fb_logs) {
                            let sl = fq3_canonical_sign(yr, q);
                            let ll = if sl == 1 { lp_log } else { sub_r(0, lp_log, r) };
                            break 'search sub_r(add_r(fb_logs[i0], ll, r), a_coef, r);
                        }
                    }
                }
            }
        };
        let ok = curve.scalar_mul(g, x_rec, &mut vc) == q_pt;
        all_ok &= ok;
        sum_online_fpm += oc.muls;
        sum_online_ns += t_on.elapsed().as_nanos() as u64;
    }

    let n = targets.len().max(1) as f64;
    AmortizedResult {
        method: mode.name().to_string(),
        precomp_fpm,
        precomp_ns,
        precomp_trials,
        precomp_gain_edges: gain2.gain_edges,
        precomp_balanced_cycles: gain2.balanced_cycles,
        precomp_lp_collisions: one_lp.lp_collisions,
        precomp_lp_used,
        precomp_pure_ic_ratio,
        fb_size,
        online_targets: targets.len(),
        mean_online_fpm: sum_online_fpm as f64 / n,
        mean_online_ns: sum_online_ns as f64 / n,
        all_online_verified: all_ok,
    }
}

/// Deterministically select a strictly ordinary (`t_E % q != 0`), `j != 0, 1728` curve
/// `E / F_{q^3}` possessing an `F_{q^3}`-rational 2-torsion point `T = (x0, 0)` and
/// large prime subgroup `12 * r >= q^3`.
pub fn select_ordinary_curve_fq3(q: u64, seed: u64) -> (CurveFq3, CurveMeta, Pt3) {
    let field = Fq3Field::find_irreducible(q);
    let q3 = field.q3() as u64;
    let mut rng = Rng::new(seed ^ q.wrapping_mul(0x9e37_79b9_7f4a_7c15));
    let mut c = FpmCounter::new();

    loop {
        let x0 = Fq3::new(rng.next_mod(q), rng.next_mod(q - 1) + 1, rng.next_mod(q));
        let a = Fq3::new(rng.next_mod(q), rng.next_mod(q), rng.next_mod(q - 1) + 1);
        let x0_3 = field.mul(field.sqr(x0, &mut c), x0, &mut c);
        let b = field.neg(field.add(x0_3, field.mul(a, x0, &mut c)));
        let curve = CurveFq3 { field, a, b };
        if !curve.is_nonsingular() || !curve.j_not_0_or_1728() {
            continue;
        }

        let mut samples = Vec::new();
        for _ in 0..80 {
            if samples.len() >= 4 {
                break;
            }
            let x = Fq3::new(rng.next_mod(q), rng.next_mod(q), rng.next_mod(q));
            let rhs = curve.eval_rhs(x, &mut c);
            if let Some(y) = field.sqrt(rhs, &mut c) {
                samples.push(Pt3::Aff { x, y });
            }
        }
        if samples.len() < 3 {
            continue;
        }
        let Some(order) = curve.hasse_bsgs_group_order(&samples) else {
            continue;
        };
        let trace = (q3 + 1) as i64 - order as i64;
        if trace.unsigned_abs().is_multiple_of(q) {
            continue;
        }
        let r = largest_prime_factor(order);
        if r * 12 < q3 || r < 50 {
            continue;
        }
        let cof = order / r;
        for &pt in &samples {
            let g = curve.scalar_mul(pt, cof, &mut c);
            if g != Pt3::Inf && curve.scalar_mul(g, r, &mut c) == Pt3::Inf {
                let meta = CurveMeta {
                    q,
                    q3,
                    group_order: order,
                    r,
                    r_bits: (r as f64).log2(),
                    trace,
                    is_ordinary: true,
                    j_not_0_1728: true,
                };
                return (curve, meta, g);
            }
        }
    }
}
