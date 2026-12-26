//! Arm 2: `F_{q^3}` fast `Phi_2`/2-torsion-routed Ciani `(2,2,2)` descent vs native `S_3`
//! vs matched `cyclefree_pollard_rho`.
//!
//! Routing replaces PR `#3230`'s `O(q^3)` exhaustive point scan with exact `O(log q)`
//! 2-division polynomial root finding (`x^3 + a*x + b = 0` over `F_{q^3}`) + Vélu 2-isogeny
//! `E -> E_Ciani`, and reports `route_fpm` separately from `solve_fpm` (and sums them in `total_fpm`).
//!
//! Relation search uses exact `M^{-1}` cubic-GCD `S_3` Weil-restriction elimination on `{1, z, z^2}`
//! to split `R' = R - P1` as `P2 + P3` with `x2, x3 in F_q`, feeding a streaming `2`-core
//! `col_G`-pivot sparse linear solver over `Z/rZ`.

use crate::ec::{fq3_canonical_sign, CurveFq3, Pt3};
use crate::fp::{
    fp_add, fp_inv, fp_mul, fp_neg, fp_sqr, fp_sqrt, fp_sub, largest_prime_factor, FpmCounter,
    PolyFp, Rng,
};
use crate::fq3::{Fq3, Fq3Field, PolyFq3};
use crate::rho::cyclefree_pollard_rho_fq3;
use crate::solver_2core::SparseLinSolver;
use std::collections::HashMap;

#[derive(Clone, Debug)]
pub struct Arm2MethodResult {
    pub x_recovered: u64,
    pub route_fpm: u64,
    pub rootfind_fpm: u64,
    pub solve_fpm: u64,
    pub total_fpm: u64,
    pub fb_size: usize,
    pub trials: u64,
    pub relations: usize,
    pub verified: bool,
}

#[derive(Clone, Debug)]
pub struct Arm2Cell {
    pub q: u64,
    pub r: u64,
    pub r_bits: f64,
    pub replicate: usize,
    #[cfg_attr(not(test), allow(dead_code))]
    pub x_secret: u64,
    pub ciani_fast: Arm2MethodResult,
    pub native_s3: Arm2MethodResult,
    pub rho_fpm: u64,
    pub rho_steps: u64,
    pub rho_escapes: u64,
    pub rho_verified: bool,
}

/// Factor base `F = { P = (x, y) in E(F_{q^3}) : x in F_q }` (canonical mod negation).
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

/// Fast `O(1)` exact `S_3(e1, e2; x3) = 0` solver over `F_{q^3}` via `3x3` basis separation:
/// Inverts `M = [x3^2 | -2*x3 | 1]` to isolate `e1^2`, `e1*e2`, `e2^2` as linear functions
/// of `(e1, e2)`, then eliminates `e1` to take the GCD of two univariate cubics in `e2`!
/// Rejects misses in `O(1)` `F_q` multiplications with zero root-finding overhead.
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
    // Matrix M with columns: [x3^2, -2*x3, 1]
    let m = [
        [x3_sq.a0, neg_two_x3.a0, 1],
        [x3_sq.a1, neg_two_x3.a1, 0],
        [x3_sq.a2, neg_two_x3.a2, 0],
    ];
    let inv_m = inv_3x3_fp(m, q, c)?;

    // Linear & constant vectors in S_3:
    // e1^2*x3^2 + e1*e2*(-2*x3) + e2^2*1 + c_e1*e1 + c_e2*e2 + c_1 = 0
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
        for i in 0..3 {
            let s = fp_add(
                fp_add(fp_mul(inv_m[i][0], v.a0, q, c), fp_mul(inv_m[i][1], v.a1, q, c), q),
                fp_mul(inv_m[i][2], v.a2, q, c),
                q,
            );
            out[i] = fp_neg(s, q);
        }
        out
    };

    let l_e1 = apply_inv_neg(c_e1, c);
    let l_e2 = apply_inv_neg(c_e2, c);
    let l_1 = apply_inv_neg(c_1, c);

    // Equations:
    // (0) e1^2 = a0*e1 + b0*e2 + c0
    // (1) e1*e2 = a1*e1 + b1*e2 + c1  => e1*(e2 - a1) = b1*e2 + c1
    // (2) e2^2 = a2*e1 + b2*e2 + c2
    let (a0, b0, c0) = (l_e1[0], l_e2[0], l_1[0]);
    let (a1, b1, c1) = (l_e1[1], l_e2[1], l_1[1]);
    let (a2, b2, c2) = (l_e1[2], l_e2[2], l_1[2]);

    // Substitute e1 = (b1*e2 + c1) / (e2 - a1) into (2):
    // f2(e2) = (e2^2 - b2*e2 - c2)*(e2 - a1) - a2*(b1*e2 + c1)
    let p_d = PolyFp::trim(vec![fp_neg(a1, q), 1]);
    let p_n = PolyFp::trim(vec![c1, b1]);
    let p_q2 = PolyFp::trim(vec![fp_neg(c2, q), fp_neg(b2, q), 1]);
    let f2 = p_q2.mul(&p_d, q, c).sub(
        &PolyFp::trim(p_n.coeffs.iter().map(|&v| fp_mul(a2, v, q, c)).collect()),
        q,
    );

    // Substitute e1 = p_n / p_d into (0):
    // f0(e2) = p_n^2 - a0*p_n*p_d - (b0*e2 + c0)*p_d^2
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

/// Fast-routed `F_{q^3}` Ciani `(2,2,2)` descent:
/// 1. Exact `O(log q)` 2-division polynomial root finding for `x^3 + a*x + b = 0`.
/// 2. Vélu 2-isogeny `E -> E_Ciani` mapping `(G, Q) -> (G', Q')`.
/// 3. `F_q`-factor-base 3-sparse descent on `E_Ciani` via `M^{-1}` cubic-GCD elimination
///    and streaming `2`-core `col_G`-pivot sparse linear algebra over `Z/rZ`.
pub fn solve_ciani_fast_route_fq3(
    curve: &CurveFq3,
    g: Pt3,
    q_pt: Pt3,
    r: u64,
    seed: u64,
) -> Arm2MethodResult {
    let mut rc = FpmCounter::new();
    let mut rng = Rng::new(seed);

    // Step 1: O(log q) 2-division polynomial root finding (x^3 + a*x + b = 0)
    let div2_poly = PolyFq3::trim(vec![curve.b, curve.a, Fq3::zero(), Fq3::one()]);
    let roots = div2_poly.roots_in_fq3(&curve.field, &mut rc, &mut rng);
    let rootfind_fpm = rc.muls;
    let x0 = roots[0];

    // Step 2: Vélu 2-isogeny E -> E_Ciani mapping (G, Q) -> (G', Q')
    let (e_ciani, t) = curve.velu_2_isogeny(x0, &mut rc);
    let g_p = curve.velu_2_eval(x0, t, g, &mut rc);
    let q_p = curve.velu_2_eval(x0, t, q_pt, &mut rc);
    let route_fpm = rc.muls;

    // Step 3: Solve ECDLP on E_Ciani using F_q factor base + M^{-1} cubic-GCD S_3 elimination
    let mut sc = FpmCounter::new();
    let (fb_pts, fb_map) = build_factor_base_fq3(&e_ciani, &mut sc);
    let mut solver = SparseLinSolver::new(r);
    let mut trials = 0u64;

    loop {
        trials += 1;
        let a_coef = rng.next_mod(r - 1) + 1;
        let b_coef = rng.next_mod(r - 1) + 1;
        let r_pt = e_ciani.add(
            e_ciani.scalar_mul(g_p, a_coef, &mut sc),
            e_ciani.scalar_mul(q_p, b_coef, &mut sc),
            &mut sc,
        );
        // Check 2-sparse direct split first (free bonus)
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
                                    let mut vc = FpmCounter::new();
                                    let ok = curve.scalar_mul(g, x_rec, &mut vc) == q_pt;
                                    return Arm2MethodResult {
                                        x_recovered: x_rec,
                                        route_fpm,
                                        rootfind_fpm,
                                        solve_fpm: sc.muls,
                                        total_fpm: route_fpm + sc.muls,
                                        fb_size: fb_pts.len(),
                                        trials,
                                        relations: solver.relations,
                                        verified: ok,
                                    };
                                }
                            }
                        }
                    }
                }
            }
        }
        // Check 3-sparse split: R - s0*P0 = s1*P1 + s2*P2
        for (i0, &p0) in fb_pts.iter().enumerate() {
            let rem = e_ciani.add(r_pt, e_ciani.neg(p0), &mut sc);
            if let Pt3::Aff { x: xr, .. } = rem {
                if let Some((x1, x2)) = solve_s3_basis_elim_fq3(&e_ciani, xr, &mut sc, &mut rng) {
                    if let (Some(&i1), Some(&i2)) = (fb_map.get(&x1), fb_map.get(&x2)) {
                        let p1 = fb_pts[i1];
                        let p2 = fb_pts[i2];
                        let mut matched = false;
                        for &s1 in &[1i8, -1i8] {
                            let sp1 = if s1 == 1 { p1 } else { e_ciani.neg(p1) };
                            for &s2 in &[1i8, -1i8] {
                                let sp2 = if s2 == 1 { p2 } else { e_ciani.neg(p2) };
                                if e_ciani.add(sp1, sp2, &mut sc) == rem {
                                    matched = true;
                                    if let Some(x_rec) = solver.add_relation(
                                        &[(i0, 1), (i1, s1), (i2, s2)],
                                        a_coef,
                                        b_coef,
                                    ) {
                                        let mut vc = FpmCounter::new();
                                        let ok = curve.scalar_mul(g, x_rec, &mut vc) == q_pt;
                                        return Arm2MethodResult {
                                            x_recovered: x_rec,
                                            route_fpm,
                                            rootfind_fpm,
                                            solve_fpm: sc.muls,
                                            total_fpm: route_fpm + sc.muls,
                                            fb_size: fb_pts.len(),
                                            trials,
                                            relations: solver.relations,
                                            verified: ok,
                                        };
                                    }
                                    break;
                                }
                            }
                            if matched {
                                break;
                            }
                        }
                        if matched {
                            break;
                        }
                    }
                }
            }
        }
    }
}

/// Native `F_{q^3}` `S_3` baseline: direct `R - P0 - P1 in +-F` scan on `E` (no Vélu routing,
/// no `M^{-1}` cubic-GCD elimination).
pub fn solve_native_s3_fq3(
    curve: &CurveFq3,
    g: Pt3,
    q_pt: Pt3,
    r: u64,
    seed: u64,
) -> Arm2MethodResult {
    let mut sc = FpmCounter::new();
    let mut rng = Rng::new(seed);
    let (fb_pts, fb_map) = build_factor_base_fq3(curve, &mut sc);
    let mut solver = SparseLinSolver::new(r);
    let mut trials = 0u64;

    loop {
        trials += 1;
        let a_coef = rng.next_mod(r - 1) + 1;
        let b_coef = rng.next_mod(r - 1) + 1;
        let r_pt = curve.add(
            curve.scalar_mul(g, a_coef, &mut sc),
            curve.scalar_mul(q_pt, b_coef, &mut sc),
            &mut sc,
        );
        let mut found = false;
        for (i0, &p0) in fb_pts.iter().enumerate() {
            let rem0 = curve.add(r_pt, curve.neg(p0), &mut sc);
            for (i1, &p1) in fb_pts.iter().enumerate().skip(i0) {
                for &s1 in &[1i8, -1i8] {
                    let sp1 = if s1 == 1 { curve.neg(p1) } else { p1 };
                    let rem1 = curve.add(rem0, sp1, &mut sc);
                    if let Pt3::Aff { x: xr, y: yr } = rem1 {
                        if xr.is_in_fp() {
                            if let Some(&i2) = fb_map.get(&xr.a0) {
                                let p2 = fb_pts[i2];
                                let s2 = if (Pt3::Aff { x: xr, y: yr }) == p2 { 1 } else { -1 };
                                found = true;
                                if let Some(x_rec) = solver.add_relation(
                                    &[(i0, 1), (i1, s1), (i2, s2)],
                                    a_coef,
                                    b_coef,
                                ) {
                                    let mut vc = FpmCounter::new();
                                    let ok = curve.scalar_mul(g, x_rec, &mut vc) == q_pt;
                                    return Arm2MethodResult {
                                        x_recovered: x_rec,
                                        route_fpm: 0,
                                        rootfind_fpm: 0,
                                        solve_fpm: sc.muls,
                                        total_fpm: sc.muls,
                                        fb_size: fb_pts.len(),
                                        trials,
                                        relations: solver.relations,
                                        verified: ok,
                                    };
                                }
                                break;
                            }
                        }
                    }
                }
                if found {
                    break;
                }
            }
            if found {
                break;
            }
        }
    }
}

/// Deterministic non-subfield curve `E: y^2 = x^3 + a*x + b` over `F_{q^3}` possessing an
/// `F_{q^3}`-rational 2-torsion point `T = (x0, 0)` (constructed cleanly by choosing `x0`, `a`,
/// and setting `b = -(x0^3 + a*x0)` — then the solver finds `x0` blindly via `O(log q)` root finding!).
pub fn select_curve_fq3(q: u64, seed: u64) -> (CurveFq3, u64, u64, Pt3) {
    let field = Fq3Field::find_irreducible(q);
    let mut rng = Rng::new(seed ^ q.wrapping_mul(0x9e37));
    loop {
        let x0 = Fq3::new(rng.next_mod(q), rng.next_mod(q - 1) + 1, rng.next_mod(q));
        let a = Fq3::new(rng.next_mod(q), rng.next_mod(q), rng.next_mod(q - 1) + 1);
        let mut c = FpmCounter::new();
        let x0_3 = field.mul(field.sqr(x0, &mut c), x0, &mut c);
        let b = field.neg(field.add(x0_3, field.mul(a, x0, &mut c)));
        let curve = CurveFq3 { field, a, b };
        if !curve.is_nonsingular() {
            continue;
        }
        let order = curve.exact_group_order();
        let r = largest_prime_factor(order);
        // Require a large prime subgroup (>= q^3 / 12) and odd prime r > 50
        if r * 12 < q * q * q || r < 50 {
            continue;
        }
        let cof = order / r;
        for _ in 0..200 {
            let x = Fq3::new(rng.next_mod(q), rng.next_mod(q), rng.next_mod(q));
            let rhs = curve.eval_rhs(x, &mut c);
            if let Some(y) = field.sqrt(rhs, &mut c) {
                let g = curve.scalar_mul(Pt3::Aff { x, y }, cof, &mut c);
                if g != Pt3::Inf && curve.scalar_mul(g, r, &mut c) == Pt3::Inf {
                    return (curve, order, r, g);
                }
            }
        }
    }
}

pub fn run_arm2_cell(
    q: u64,
    replicate: usize,
    curve_seed: u64,
    secret_seed: u64,
    rho_seed: u64,
) -> Arm2Cell {
    let (curve, _group_order, r, g) = select_curve_fq3(q, curve_seed);
    let mut s_rng =
        Rng::new(secret_seed ^ q.wrapping_mul(131) ^ (replicate as u64).wrapping_mul(17));
    let x_secret = s_rng.next_mod(r - 2) + 2;
    let mut vc = FpmCounter::new();
    let q_pt = curve.scalar_mul(g, x_secret, &mut vc);

    let seed_solver = 0xA2_0000u64 ^ q.wrapping_mul(97) ^ (replicate as u64).wrapping_mul(31);
    let ciani = solve_ciani_fast_route_fq3(&curve, g, q_pt, r, seed_solver);
    let native = solve_native_s3_fq3(&curve, g, q_pt, r, seed_solver);
    let rho = cyclefree_pollard_rho_fq3(&curve, g, q_pt, r, rho_seed ^ q ^ (replicate as u64));
    let rho_ok =
        rho.x_recovered == x_secret && curve.scalar_mul(g, rho.x_recovered, &mut vc) == q_pt;

    Arm2Cell {
        q,
        r,
        r_bits: (r as f64).log2(),
        replicate,
        x_secret,
        ciani_fast: ciani,
        native_s3: native,
        rho_fpm: rho.total_fpm,
        rho_steps: rho.steps,
        rho_escapes: rho.escape_doublings,
        rho_verified: rho_ok,
    }
}
