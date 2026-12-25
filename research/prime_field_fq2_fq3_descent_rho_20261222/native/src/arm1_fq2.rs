//! Arm 1: `F_{q^2}` `(2,2)` Weil-restricted `S_3` descent vs native `F_{q^2}` `S_3`
//! vs matched `cyclefree_pollard_rho`.
//!
//! For `E: y^2 = x^3 + A*x + B` over `F_{q^2} = F_q[t]/(t^2 - delta)`,
//! the Weil restriction of `S_3(e1, e2; x3) = 0` (where `e1 = x1 + x2`, `e2 = x1*x2` in `F_q`)
//! eliminates `e1^2` by taking a single linear combination of the `1`- and `t`-components,
//! producing a univariate degree-4 polynomial in `e2` over `F_q` solved in `O(log q)` `FPM`.

use crate::ec::{fq2_canonical_sign, CurveFq2, Pt2};
use crate::fp::{
    fp_add, fp_inv, fp_mul, fp_neg, fp_sqr, fp_sqrt, fp_sub, largest_prime_factor,
    smallest_non_square, FpmCounter, PolyFp, Rng,
};
use crate::fq2::{Fq2, Fq2Field};
use crate::rho::cyclefree_pollard_rho_fq2;
use crate::solver_2core::SignedGraphSolver;
use std::collections::HashMap;

#[derive(Clone, Debug)]
pub struct Arm1MethodResult {
    pub x_recovered: u64,
    pub total_fpm: u64,
    pub fb_size: usize,
    pub trials: u64,
    pub relations: usize,
    pub verified: bool,
}

#[derive(Clone, Debug)]
pub struct Arm1Cell {
    pub q: u64,
    pub r: u64,
    pub r_bits: f64,
    pub replicate: usize,
    #[cfg_attr(not(test), allow(dead_code))]
    pub x_secret: u64,
    pub weil_descent: Arm1MethodResult,
    pub native_s3: Arm1MethodResult,
    pub rho_fpm: u64,
    pub rho_steps: u64,
    pub rho_escapes: u64,
    pub rho_verified: bool,
}

/// Factor base `F = { P = (x, y) in E(F_{q^2}) : x in F_q }` (canonical mod negation).
/// Returns `(points, x_to_index)`.
fn build_factor_base_fq2(curve: &CurveFq2, c: &mut FpmCounter) -> (Vec<Pt2>, HashMap<u64, usize>) {
    let q = curve.field.q;
    let mut pts = Vec::new();
    let mut map = HashMap::new();
    for x0 in 0..q {
        let x = Fq2::from_fp(x0);
        let rhs = curve.eval_rhs(x, c);
        if let Some(y) = curve.field.sqrt(rhs, c) {
            let s = fq2_canonical_sign(y, q);
            let cy = if s == 1 { y } else { curve.field.neg(y) };
            let idx = pts.len();
            pts.push(Pt2::Aff { x, y: cy });
            map.insert(x0, idx);
        }
    }
    (pts, map)
}

/// Exact Weil-restricted `S_3(e1, e2; x3) = 0` solver over `F_q`:
/// Returns all pairs `(x1, x2) in F_q^2` (with `x1 <= x2`) satisfying `S_3(x1, x2, x3) = 0`.
fn solve_s3_weil_fq2(
    curve: &CurveFq2,
    x3: Fq2,
    c: &mut FpmCounter,
    rng: &mut Rng,
) -> Vec<(u64, u64)> {
    let q = curve.field.q;
    let a = curve.a;
    let b = curve.b;
    let x3_sq = curve.field.sqr(x3, c);

    // S_3(e1, e2; x3) = e1^2 * x3^2 + e1*e2*(-2*x3) + e2^2 * 1
    //                 + e1 * (-2*A*x3 - 4*B)
    //                 + e2 * (-4*x3^2 - 2*A)
    //                 + (-4*B*x3 + A^2)
    let two = Fq2::from_fp(2 % q);
    let four = Fq2::from_fp(4 % q);
    let neg_two_x3 = curve.field.neg(curve.field.mul(two, x3, c));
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

    // Extract 1- and t-components as polynomials in e1 (coeffs of e1^2, e1, 1):
    // Eq0(e1, e2) = p0 * e1^2 + (q0_1*e2 + q0_0) * e1 + (r0_2*e2^2 + r0_1*e2 + r0_0) = 0
    // Eq1(e1, e2) = p1 * e1^2 + (q1_1*e2 + q1_0) * e1 + (r1_2*e2^2 + r1_1*e2 + r1_0) = 0
    let p0 = x3_sq.c0;
    let p1 = x3_sq.c1;
    let q0_1 = neg_two_x3.c0;
    let q1_1 = neg_two_x3.c1;
    let q0_0 = c_e1.c0;
    let q1_0 = c_e1.c1;
    let r0_2 = 1u64;
    let r1_2 = 0u64;
    let r0_1 = c_e2.c0;
    let r1_1 = c_e2.c1;
    let r0_0 = c_1.c0;
    let r1_0 = c_1.c1;

    // Eliminate e1^2: L(e2) * e1 + M(e2) = 0
    // where L = p1*Q0 - p0*Q1 (deg <= 1 in e2), M = p1*R0 - p0*R1 (deg <= 2 in e2).
    let l1 = fp_sub(fp_mul(p1, q0_1, q, c), fp_mul(p0, q1_1, q, c), q);
    let l0 = fp_sub(fp_mul(p1, q0_0, q, c), fp_mul(p0, q1_0, q, c), q);
    let m2 = fp_sub(fp_mul(p1, r0_2, q, c), fp_mul(p0, r1_2, q, c), q);
    let m1 = fp_sub(fp_mul(p1, r0_1, q, c), fp_mul(p0, r1_1, q, c), q);
    let m0 = fp_sub(fp_mul(p1, r0_0, q, c), fp_mul(p0, r1_0, q, c), q);

    let l_poly = PolyFp::trim(vec![l0, l1]);
    let m_poly = PolyFp::trim(vec![m0, m1, m2]);

    // Substitute e1 = -M(e2)/L(e2) into Eq0 (if p0 != 0) or Eq1 (if p0 == 0):
    // p * M^2 - Q * L * M + R * L^2 = 0  (degree <= 4 in e2!)
    let (pp, qq_poly, rr_poly) = if p0 != 0 {
        (p0, PolyFp::trim(vec![q0_0, q0_1]), PolyFp::trim(vec![r0_0, r0_1, r0_2]))
    } else if p1 != 0 {
        (p1, PolyFp::trim(vec![q1_0, q1_1]), PolyFp::trim(vec![r1_0, r1_1, r1_2]))
    } else {
        return vec![];
    };

    let m_sq = m_poly.mul(&m_poly, q, c);
    let pm_sq = PolyFp::trim(m_sq.coeffs.iter().map(|&v| fp_mul(pp, v, q, c)).collect());
    let qlm = qq_poly.mul(&l_poly, q, c).mul(&m_poly, q, c);
    let l_sq = l_poly.mul(&l_poly, q, c);
    let rl_sq = rr_poly.mul(&l_sq, q, c);
    let res = pm_sq.sub(&qlm, q).add(&rl_sq, q);

    let e2_roots = res.roots_in_fq(q, c, rng);
    let mut pairs = Vec::new();
    let inv2 = fp_inv(2 % q, q, c);

    for e2 in e2_roots {
        let lv = l_poly.eval(e2, q, c);
        if lv == 0 {
            continue;
        }
        let mv = m_poly.eval(e2, q, c);
        let e1 = fp_mul(fp_neg(mv, q), fp_inv(lv, q, c), q, c);
        // Solve x^2 - e1*x + e2 = 0 over F_q
        let e1_sq = fp_sqr(e1, q, c);
        let four_e2 = fp_mul(4 % q, e2, q, c);
        let disc = fp_sub(e1_sq, four_e2, q);
        if let Some(s) = fp_sqrt(disc, q, c) {
            let x1 = fp_mul(fp_add(e1, s, q), inv2, q, c);
            let x2 = fp_mul(fp_sub(e1, s, q), inv2, q, c);
            let pair = if x1 <= x2 { (x1, x2) } else { (x2, x1) };
            if !pairs.contains(&pair) {
                pairs.push(pair);
            }
        }
    }
    pairs
}

/// Native `S_3` scan: iterate `x1 in F_q` (deterministic order) and solve quadratic `S_3(x1, x2, x3) = 0` for `x2 in F_q`.
fn solve_s3_native_fq2(
    curve: &CurveFq2,
    x3: Fq2,
    fb_xs: &[u64],
    fb_map: &HashMap<u64, usize>,
    c: &mut FpmCounter,
) -> Option<(u64, u64)> {
    let q = curve.field.q;
    let a = curve.a;
    let b = curve.b;
    let two = Fq2::from_fp(2 % q);
    let four = Fq2::from_fp(4 % q);
    let x3_sq = curve.field.sqr(x3, c);

    for &x1_fp in fb_xs {
        let x1 = Fq2::from_fp(x1_fp);
        // S_3(x1, x2, x3) = c2*x2^2 + c1*x2 + c0 = 0
        // where c2 = (x1 - x3)^2,
        //       c1 = -2*(x1*x3*(x1 + x3) + A*(x1 + x3) + 2*B),
        //       c0 = (x1*x3 - A)^2 - 4*B*(x1 + x3).
        let diff = curve.field.sub(x1, x3);
        let c2 = curve.field.sqr(diff, c);
        if c2.is_zero() {
            continue;
        }
        let sum = curve.field.add(x1, x3);
        let prod = curve.field.mul(x1, x3, c);
        let c1 = curve.field.neg(curve.field.mul(
            two,
            curve.field.add(
                curve.field.add(curve.field.mul(prod, sum, c), curve.field.mul(a, sum, c)),
                curve.field.mul(two, b, c),
            ),
            c,
        ));
        let c0 = curve.field.sub(
            curve.field.sqr(curve.field.sub(prod, a), c),
            curve.field.mul(four, curve.field.mul(b, sum, c), c),
        );
        // For x2 to be in F_q, both t-component and 1-component vanish:
        // c2.c1 * x2^2 + c1.c1 * x2 + c0.c1 = 0 AND c2.c0 * x2^2 + c1.c0 * x2 + c0.c0 = 0
        // Eliminate x2^2!
        let _ = x3_sq;
        let denom = fp_sub(fp_mul(c2.c1, c1.c0, q, c), fp_mul(c2.c0, c1.c1, q, c), q);
        if denom == 0 {
            continue;
        }
        let num = fp_sub(fp_mul(c2.c0, c0.c1, q, c), fp_mul(c2.c1, c0.c0, q, c), q);
        let x2 = fp_mul(num, fp_inv(denom, q, c), q, c);
        if fb_map.contains_key(&x2) {
            // Verify c2*x2^2 + c1*x2 + c0 == 0
            let x2q = Fq2::from_fp(x2);
            let val = curve.field.add(
                curve
                    .field
                    .add(curve.field.mul(c2, curve.field.sqr(x2q, c), c), curve.field.mul(c1, x2q, c)),
                c0,
            );
            if val.is_zero() {
                return Some((x1_fp, x2));
            }
        }
    }
    None
}

#[allow(clippy::too_many_arguments)]
fn try_extract_relation_fq2(
    curve: &CurveFq2,
    r_pt: Pt2,
    a_coef: u64,
    b_coef: u64,
    x1: u64,
    x2: u64,
    fb_pts: &[Pt2],
    fb_map: &HashMap<u64, usize>,
    solver: &mut SignedGraphSolver,
    c: &mut FpmCounter,
) -> Option<u64> {
    let (&idx1, &idx2) = (fb_map.get(&x1)?, fb_map.get(&x2)?);
    let p1 = fb_pts[idx1];
    let p2 = fb_pts[idx2];
    // Test signs s1, s2 in {+1, -1} so that s1*P1 + s2*P2 == R
    for &s1 in &[1i8, -1i8] {
        let sp1 = if s1 == 1 { p1 } else { curve.neg(p1) };
        for &s2 in &[1i8, -1i8] {
            let sp2 = if s2 == 1 { p2 } else { curve.neg(p2) };
            let sum = curve.add(sp1, sp2, c);
            if sum == r_pt {
                return solver.add_relation(a_coef, b_coef, idx1, s1, idx2, s2);
            }
        }
    }
    None
}

pub fn solve_weil_descent_fq2(
    curve: &CurveFq2,
    g: Pt2,
    q_pt: Pt2,
    r: u64,
    seed: u64,
) -> Arm1MethodResult {
    let mut c = FpmCounter::new();
    let mut rng = Rng::new(seed);
    let (fb_pts, fb_map) = build_factor_base_fq2(curve, &mut c);
    let mut solver = SignedGraphSolver::new(fb_pts.len(), r);
    let mut trials = 0u64;

    loop {
        trials += 1;
        let a_coef = rng.next_mod(r - 1) + 1;
        let b_coef = rng.next_mod(r - 1) + 1;
        let r_pt = curve.add(
            curve.scalar_mul(g, a_coef, &mut c),
            curve.scalar_mul(q_pt, b_coef, &mut c),
            &mut c,
        );
        if let Pt2::Aff { x: x3, .. } = r_pt {
            let pairs = solve_s3_weil_fq2(curve, x3, &mut c, &mut rng);
            for (x1, x2) in pairs {
                if let Some(x_rec) = try_extract_relation_fq2(
                    curve,
                    r_pt,
                    a_coef,
                    b_coef,
                    x1,
                    x2,
                    &fb_pts,
                    &fb_map,
                    &mut solver,
                    &mut c,
                ) {
                    let mut vc = FpmCounter::new();
                    let ok = curve.scalar_mul(g, x_rec, &mut vc) == q_pt;
                    return Arm1MethodResult {
                        x_recovered: x_rec,
                        total_fpm: c.muls,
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

pub fn solve_native_s3_fq2(
    curve: &CurveFq2,
    g: Pt2,
    q_pt: Pt2,
    r: u64,
    seed: u64,
) -> Arm1MethodResult {
    let mut c = FpmCounter::new();
    let mut rng = Rng::new(seed);
    let (fb_pts, fb_map) = build_factor_base_fq2(curve, &mut c);
    let fb_xs: Vec<u64> = fb_pts
        .iter()
        .filter_map(|p| match *p {
            Pt2::Aff { x, .. } => Some(x.c0),
            Pt2::Inf => None,
        })
        .collect();
    let mut solver = SignedGraphSolver::new(fb_pts.len(), r);
    let mut trials = 0u64;

    loop {
        trials += 1;
        let a_coef = rng.next_mod(r - 1) + 1;
        let b_coef = rng.next_mod(r - 1) + 1;
        let r_pt = curve.add(
            curve.scalar_mul(g, a_coef, &mut c),
            curve.scalar_mul(q_pt, b_coef, &mut c),
            &mut c,
        );
        if let Pt2::Aff { x: x3, .. } = r_pt {
            if let Some((x1, x2)) = solve_s3_native_fq2(curve, x3, &fb_xs, &fb_map, &mut c) {
                if let Some(x_rec) = try_extract_relation_fq2(
                    curve,
                    r_pt,
                    a_coef,
                    b_coef,
                    x1,
                    x2,
                    &fb_pts,
                    &fb_map,
                    &mut solver,
                    &mut c,
                ) {
                    let mut vc = FpmCounter::new();
                    let ok = curve.scalar_mul(g, x_rec, &mut vc) == q_pt;
                    return Arm1MethodResult {
                        x_recovered: x_rec,
                        total_fpm: c.muls,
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

/// Deterministic non-subfield curve `E/F_{q^2}` with a large prime-order subgroup `r`.
pub fn select_curve_fq2(q: u64, seed: u64) -> (CurveFq2, u64, u64, Pt2) {
    let delta = smallest_non_square(q);
    let field = Fq2Field::new(q, delta);
    let mut rng = Rng::new(seed ^ q.wrapping_mul(0x9e37));
    loop {
        let a = Fq2::new(rng.next_mod(q), (rng.next_mod(q - 1)) + 1); // nonzero t-component!
        let b = Fq2::new(rng.next_mod(q), rng.next_mod(q));
        let curve = CurveFq2 { field, a, b };
        if !curve.is_nonsingular() {
            continue;
        }
        let order = curve.exact_group_order();
        let r = largest_prime_factor(order);
        // Require a large prime subgroup (>= q^2 / 4) for clean scaling
        if r * 4 < q * q || r < 100 {
            continue;
        }
        let cof = order / r;
        let mut c = FpmCounter::new();
        for _ in 0..200 {
            let x = Fq2::new(rng.next_mod(q), rng.next_mod(q));
            let rhs = curve.eval_rhs(x, &mut c);
            if let Some(y) = field.sqrt(rhs, &mut c) {
                let g = curve.scalar_mul(Pt2::Aff { x, y }, cof, &mut c);
                if g != Pt2::Inf && curve.scalar_mul(g, r, &mut c) == Pt2::Inf {
                    return (curve, order, r, g);
                }
            }
        }
    }
}

pub fn run_arm1_cell(q: u64, replicate: usize, curve_seed: u64, secret_seed: u64, rho_seed: u64) -> Arm1Cell {
    let (curve, _group_order, r, g) = select_curve_fq2(q, curve_seed);
    let mut s_rng = Rng::new(secret_seed ^ q.wrapping_mul(131) ^ (replicate as u64).wrapping_mul(17));
    let x_secret = s_rng.next_mod(r - 2) + 2;
    let mut vc = FpmCounter::new();
    let q_pt = curve.scalar_mul(g, x_secret, &mut vc);

    let seed_solver = 0xA1_0000u64 ^ q.wrapping_mul(97) ^ (replicate as u64).wrapping_mul(31);
    let weil = solve_weil_descent_fq2(&curve, g, q_pt, r, seed_solver);
    let native = solve_native_s3_fq2(&curve, g, q_pt, r, seed_solver);
    let rho = cyclefree_pollard_rho_fq2(&curve, g, q_pt, r, rho_seed ^ q ^ (replicate as u64));
    let rho_ok = rho.x_recovered == x_secret && curve.scalar_mul(g, rho.x_recovered, &mut vc) == q_pt;

    Arm1Cell {
        q,
        r,
        r_bits: (r as f64).log2(),
        replicate,
        x_secret,
        weil_descent: weil,
        native_s3: native,
        rho_fpm: rho.total_fpm,
        rho_steps: rho.steps,
        rho_escapes: rho.escape_doublings,
        rho_verified: rho_ok,
    }
}
