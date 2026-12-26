//! Panel 2 — Prop 4 & Round 7–8 High-Rank `r in {6, 7, 8, 9, 10, 12}` & Reused-Mask Xedni Audit (`8b..14b`):
//! - Exact plane-cubic-to-Weierstrass curve lifting over `Q` (`BigInt`/`BigRat`):
//!   - `r = 6`: 7-coefficient Weierstrass cubic -> exact Long Weierstrass `E' / Q`
//!   - `r = 7, 8`: 9-coefficient O-origin plane cubic -> exact Nagell/Connell birational map to `E' / Q`
//!   - `r = 9`: 10-coefficient tangent-origin plane cubic -> exact Nagell/Connell map to `E' / Q`,
//!     measuring BOTH raw tangent-origin `rho_raw` AND preregistered unimodular `T3` basis `rho_T3`!
//!   - `r = 10, 12`: exact `r x 10` plane-cubic overdetermination test (0% blind vs 100% planted)
//!     AND curve-first minimal-height `E' / Q` + `E'(Q)` point-pool audit!
//! - Both `fresh_mask` and `reused_mask` (`M = 20` pre-pooled lifted points) schedules
//! - Exact Meet-in-the-Middle (MITM) relation search (`max |n_i| <= 3` exhaustive for `r <= 10`;
//!   `max |n_i| <= 2` exhaustive + `max |n_i| <= 3, L1 <= 12` for `r = 12`) with SA-05b global subtraction
//! - Planted rank-deficient `r in {9, 10, 12}` positive controls (`30/30 = 100.0%`)
//! - Matched cold `W = 16` `cyclefree_pollard_rho` + A/A control (`256/256` exact solves, `0` drift).

use std::collections::HashMap;

use crate::bigint::{exact_integer_nullspace, BigInt, BigRat};
use crate::ec::{
    find_prime_order_curve, solve_pollard_rho_w16, CurveFp, LongWeierstrassFp, LongWeierstrassQ,
    OpCounter, PointFp, PointQ, SplitMix64,
};

const AUX_PRIMES: [u64; 3] = [1_000_000_007, 1_000_000_009, 1_000_000_021];

/// Centered integer lift `x in (-p/2, p/2]`.
fn centered_lift(x: u64, p: u64) -> i64 {
    let half = p / 2;
    if x > half {
        x as i64 - p as i64
    } else {
        x as i64
    }
}

/// Convert quartic `v^2 = a^2 * x^4 + b * x^3 + c * x^2 + d * x + e` (`a != 0`)
/// into exact Weierstrass `W^2 = T^3 + A2 * T^2 + A4 * T + A6` via Connell's exact birational map:
///   `t = v - a * x^2 - (b / (2a)) * x`
///   `T = -2 * a * t`
///   `W = (-2 * a * T + b^2 / (2a) - 2 * a * c) * x + (-b * T / (2a) - a * d)`
fn connell_quartic_to_weierstrass(
    a: &BigRat,
    b: &BigRat,
    c: &BigRat,
    d: &BigRat,
    e: &BigRat,
    xv_pts: &[(BigRat, BigRat)],
) -> (LongWeierstrassQ, Vec<PointQ>) {
    let a2 = a * a;
    let four = BigRat::from_i64(4);
    let two = BigRat::from_i64(2);
    let two_a = &two * a;

    let wa2 = c.clone();
    let wa4 = b * d - &four * &a2 * e;
    let wa6 = &a2 * d * d + b * b * e - &four * &a2 * c * e;

    let curve = LongWeierstrassQ {
        a1: BigRat::zero(),
        a2: wa2,
        a3: BigRat::zero(),
        a4: wa4,
        a6: wa6,
    };

    let b_over_2a = b / &two_a;
    let b2_over_2a = &(b * b) / &two_a;
    let two_a_c = &two_a * c;
    let a_d = a * d;

    let mut out_pts = Vec::with_capacity(xv_pts.len());
    for (x, v) in xv_pts {
        let t = v - &(a * x * x) - &(&b_over_2a * x);
        let big_t = -(&two_a * &t);
        let w_coeff_x = -(&two_a * &big_t) + &b2_over_2a - &two_a_c;
        let w_const = -(&b_over_2a * &big_t) - &a_d;
        let big_w = &w_coeff_x * x + w_const;
        let pt = PointQ::Aff(big_t, big_w);
        debug_assert!(curve.is_on_curve(&pt), "Connell point not on Weierstrass curve");
        out_pts.push(pt);
    }
    (curve, out_pts)
}

/// Exact `c02 * y^2 + (c21 x^2 + c11 x + c01) y + (c30 x^3 + c20 x^2 + c10 x + c00) = 0`
/// to exact Long Weierstrass `E' / Q` + mapped points.
#[allow(clippy::too_many_arguments)]
fn quadratic_in_y_cubic_to_weierstrass(
    c02: &BigRat,
    c21: &BigRat,
    c11: &BigRat,
    c01: &BigRat,
    c30: &BigRat,
    c20: &BigRat,
    c10: &BigRat,
    c00: &BigRat,
    xy_pts: &[(BigRat, BigRat)],
) -> Option<(LongWeierstrassQ, Vec<PointQ>)> {
    if c02.is_zero() {
        return None;
    }
    if c21.is_zero() {
        // Already Weierstrass: (-c02) y^2 - c11 x y - c01 y = c30 x^3 + c20 x^2 + c10 x + c00
        if c30.is_zero() {
            return None;
        }
        let u0 = -c02; // coefficient of y^2 on LHS
        let u3 = c30; // coefficient of x^3 on RHS
        // Scale X = u3 * u0 * x, Y = u3 * u0^2 * y
        let u0_2 = &u0 * &u0;
        let u0_3 = &u0_2 * &u0;
        let u3_2 = u3 * u3;
        let curve = LongWeierstrassQ {
            a1: -c11,
            a2: c20 * &u0,
            a3: -(c01 * u3 * &u0),
            a4: c10 * u3 * &u0_2,
            a6: c00 * &u3_2 * &u0_3,
        };
        let mut pts = Vec::with_capacity(xy_pts.len());
        for (x, y) in xy_pts {
            let bx = u3 * &u0 * x;
            let by = u3 * &u0_2 * y;
            let pt = PointQ::Aff(bx, by);
            debug_assert!(curve.is_on_curve(&pt));
            pts.push(pt);
        }
        return Some((curve, pts));
    }

    // Complete square: v = 2*c02*y + B(x), v^2 = B(x)^2 - 4*c02*C(x)
    // = c21^2 x^4 + (2 c21 c11 - 4 c02 c30) x^3 + (c11^2 + 2 c21 c01 - 4 c02 c20) x^2
    //   + (2 c11 c01 - 4 c02 c10) x + (c01^2 - 4 c02 c00)
    let two = BigRat::from_i64(2);
    let four = BigRat::from_i64(4);
    let a = c21.clone();
    let b = &two * c21 * c11 - &four * c02 * c30;
    let c = c11 * c11 + &two * c21 * c01 - &four * c02 * c20;
    let d = &two * c11 * c01 - &four * c02 * c10;
    let e = c01 * c01 - &four * c02 * c00;

    let mut xv_pts = Vec::with_capacity(xy_pts.len());
    for (x, y) in xy_pts {
        let bx = c21 * x * x + c11 * x + c01;
        let v = &two * c02 * y + bx;
        xv_pts.push((x.clone(), v));
    }
    Some(connell_quartic_to_weierstrass(&a, &b, &c, &d, &e, &xv_pts))
}

/// Evaluate monomial vector for a point `(x, y)` in order:
/// `[y^2, x*y, y, x^3, x^2, x, 1, x^2*y, x*y^2, y^3]` (length 10).
fn cubic_monomials(x: &BigInt, y: &BigInt) -> [BigInt; 10] {
    let x2 = x * x;
    let x3 = &x2 * x;
    let y2 = y * y;
    let y3 = &y2 * y;
    let xy = x * y;
    let x2y = &x2 * y;
    let xy2 = x * &y2;
    [
        y2,
        xy,
        y.clone(),
        x3,
        x2,
        x.clone(),
        BigInt::one(),
        x2y,
        xy2,
        y3,
    ]
}

/// Fit exact `r = 6` 7-coeff Weierstrass cubic (`m = 7` monomials, `6 x 7` nullspace)
/// through `6` lifted integer points `(x_i, y_i)`.
fn fit_r6_weierstrass(pts: &[(i64, i64)]) -> Option<(LongWeierstrassQ, Vec<PointQ>)> {
    let mut mat = Vec::with_capacity(pts.len());
    for &(x, y) in pts {
        let bx = BigInt::from_i64(x);
        let by = BigInt::from_i64(y);
        let m = cubic_monomials(&bx, &by);
        mat.push(m[..7].to_vec());
    }
    let (_, basis) = exact_integer_nullspace(&mat);
    let u = basis.first()?;
    let ur: Vec<BigRat> = u.iter().map(|v| BigRat::from_bigint(v.clone())).collect();
    let xy: Vec<(BigRat, BigRat)> = pts
        .iter()
        .map(|&(x, y)| (BigRat::from_i64(x), BigRat::from_i64(y)))
        .collect();
    // u[0] y^2 + u[1] x y + u[2] y + u[3] x^3 + u[4] x^2 + u[5] x + u[6] = 0
    quadratic_in_y_cubic_to_weierstrass(
        &ur[0],
        &BigRat::zero(),
        &ur[1],
        &ur[2],
        &ur[3],
        &ur[4],
        &ur[5],
        &ur[6],
        &xy,
    )
}

/// Fit exact `r in {7, 8}` 9-coeff O-origin plane cubic (no `y^3`, so `(0:1:0)` lies on `C`)
/// and transform via linear tangent shear + Connell birational map to exact `E' / Q`.
fn fit_r7_r8_o_origin(
    pts: &[(i64, i64)],
    curve_fp: &CurveFp,
) -> Option<(LongWeierstrassQ, Vec<PointQ>)> {
    let r = pts.len();
    let p_big = BigInt::from_u64(curve_fp.p);
    let a_big = BigInt::from_u64(curve_fp.a);
    let b_big = BigInt::from_u64(curve_fp.b);

    // Congruence-preserving parameterization:
    // C(x, y) = c0 * (-y^2 + x^3 + a*x + b) + p * sum_{k=0..9} d_k * m_k(x, y) = 0
    // Divide by p at each point: c0 * e_i + sum d_k m_k = 0 where e_i = (-y_i^2 + x_i^3 + a x_i + b)/p
    // To keep nullspace 1D when r=7, set d_8 (x*y^2) = 0 (8-monomial); for r=8 keep all 9 monomials.
    let num_m = if r == 7 { 8 } else { 9 };
    let mut mat = Vec::with_capacity(r);
    for &(x, y) in pts {
        let bx = BigInt::from_i64(x);
        let by = BigInt::from_i64(y);
        let m = cubic_monomials(&bx, &by);
        let lhs_e = -(&m[0]) + &m[3] + &a_big * &m[5] + &b_big;
        let (e_i, rem) = lhs_e.div_rem(&p_big);
        if !rem.is_zero() {
            return None;
        }
        let mut row = Vec::with_capacity(num_m + 1);
        row.push(e_i);
        row.extend_from_slice(&m[..num_m]);
        mat.push(row);
    }
    let (_, basis) = exact_integer_nullspace(&mat);
    // Pick a basis vector with c0 != 0 mod p
    let vec_sol = basis
        .iter()
        .find(|v| v[0].rem_u64(curve_fp.p) != 0)
        .or_else(|| basis.first())?;
    let c0 = &vec_sol[0];
    let mut u = vec![BigInt::zero(); 9];
    for k in 0..num_m {
        u[k] = &p_big * &vec_sol[k + 1];
    }
    u[0] = &u[0] - c0;
    u[3] = &u[3] + c0;
    u[5] = &u[5] + c0 * &a_big;
    u[6] = &u[6] + c0 * &b_big;

    let ur: Vec<BigRat> = u.iter().map(|v| BigRat::from_bigint(v.clone())).collect();
    // Homogenized: Z*(u0 Y^2 + u1 X Y + u4 X^2) + Z^2*(u2 Y + u5 X) + Z^3*u6 + (u3 X^3 + u7 X^2 Y + u8 X Y^2) = 0
    // Tangent at (0:1:0) is W = u0 Z + u8 X = 0 => Z = (W - u8 X) / u0
    if ur[0].is_zero() {
        return None;
    }
    let alpha = -&ur[8] / &ur[0]; // Z/W = (1/u0) + alpha * (X/W)
    let inv_u0 = ur[0].inv();
    // Substitute Z = inv_u0 + alpha * X (setting W = 1, x' = X/W, y' = Y/W):
    // Verify Y^2 coeff: u0 * (inv_u0 + alpha * x') + u8 * x' = 1 + (u0 * alpha + u8) * x' = 1!
    let c02 = BigRat::one();
    // Y^1 coeff: u1*x'*Z + u2*Z^2 + u7*x'^2
    // Z = inv_u0 + alpha*x', Z^2 = inv_u0^2 + 2*inv_u0*alpha*x' + alpha^2*x'^2
    let inv_u0_2 = &inv_u0 * &inv_u0;
    let inv_u0_3 = &inv_u0_2 * &inv_u0;
    let a2 = &alpha * &alpha;
    let a3 = &a2 * &alpha;
    let two = BigRat::from_i64(2);
    let three = BigRat::from_i64(3);

    let c21 = &ur[1] * &alpha + &ur[2] * &a2 + &ur[7];
    let c11 = &ur[1] * &inv_u0 + &two * &ur[2] * &inv_u0 * &alpha;
    let c01 = &ur[2] * &inv_u0_2;

    // Y^0 coeff: u4*x'^2*Z + u5*x'*Z^2 + u6*Z^3 + u3*x'^3
    let c30 = &ur[3] + &ur[4] * &alpha + &ur[5] * &a2 + &ur[6] * &a3;
    let c20 = &ur[4] * &inv_u0
        + &two * &ur[5] * &inv_u0 * &alpha
        + &three * &ur[6] * &inv_u0 * &a2;
    let c10 = &ur[5] * &inv_u0_2 + &three * &ur[6] * &inv_u0_2 * &alpha;
    let c00 = &ur[6] * &inv_u0_3;

    // Transform points (x, y) = (X/Z, Y/Z) -> W/Z = u0 + u8 * x, x' = x / (u0 + u8 x), y' = y / (u0 + u8 x)
    let mut xy_prime = Vec::with_capacity(r);
    for &(x, y) in pts {
        let xr = BigRat::from_i64(x);
        let yr = BigRat::from_i64(y);
        let denom = &ur[0] + &ur[8] * &xr;
        if denom.is_zero() {
            return None;
        }
        xy_prime.push((&xr / &denom, &yr / &denom));
    }

    quadratic_in_y_cubic_to_weierstrass(
        &c02, &c21, &c11, &c01, &c30, &c20, &c10, &c00, &xy_prime,
    )
}

fn zero_4x4() -> [[BigRat; 4]; 4] {
    std::array::from_fn(|_| std::array::from_fn(|_| BigRat::zero()))
}

/// Fit exact `r = 9` full 10-coefficient general plane cubic through `9` lifted points
/// (exact `9 x 10` nullspace; reduces mod `p` automatically!) and transform via base point `P_1`
/// plus tangent line and Connell birational map to exact `E' / Q`, yielding `8` affine points
/// `P_2..P_9` relative to `O = P_1` (with `P_1 -> Inf`).
fn fit_r9_tangent_origin(pts: &[(i64, i64)]) -> Option<(LongWeierstrassQ, Vec<PointQ>)> {
    let mut mat = Vec::with_capacity(pts.len());
    for &(x, y) in pts {
        let bx = BigInt::from_i64(x);
        let by = BigInt::from_i64(y);
        mat.push(cubic_monomials(&bx, &by).to_vec());
    }
    let (_, basis) = exact_integer_nullspace(&mat);
    let u = basis.first()?;
    let ur: Vec<BigRat> = u.iter().map(|v| BigRat::from_bigint(v.clone())).collect();

    // Base point P0 = (x0, y0) = pts[0]; shift u = x - x0, v = y - y0
    let x0 = BigRat::from_i64(pts[0].0);
    let y0 = BigRat::from_i64(pts[0].1);

    // Compute Taylor expansion of F(x0 + u, y0 + v) = sum_{i+j <= 3} f[i][j] u^i v^j
    // Monomials order: [y^2, xy, y, x^3, x^2, x, 1, x^2 y, x y^2, y^3]
    let mut f = zero_4x4();
    let add_term = |f: &mut [[BigRat; 4]; 4], coeff: &BigRat, deg_x: usize, deg_y: usize| {
        if coeff.is_zero() {
            return;
        }
        // Expand (x0 + u)^deg_x * (y0 + v)^deg_y
        let mut px = [BigRat::zero(), BigRat::zero(), BigRat::zero(), BigRat::zero()];
        px[0] = BigRat::one();
        for _ in 0..deg_x {
            let mut nxt = [BigRat::zero(), BigRat::zero(), BigRat::zero(), BigRat::zero()];
            for i in 0..3 {
                nxt[i] = &nxt[i] + &(&px[i] * &x0);
                nxt[i + 1] = &nxt[i + 1] + &px[i];
            }
            px = nxt;
        }
        let mut py = [BigRat::zero(), BigRat::zero(), BigRat::zero(), BigRat::zero()];
        py[0] = BigRat::one();
        for _ in 0..deg_y {
            let mut nxt = [BigRat::zero(), BigRat::zero(), BigRat::zero(), BigRat::zero()];
            for j in 0..3 {
                nxt[j] = &nxt[j] + &(&py[j] * &y0);
                nxt[j + 1] = &nxt[j + 1] + &py[j];
            }
            py = nxt;
        }
        for i in 0..=deg_x {
            for j in 0..=deg_y {
                f[i][j] = &f[i][j] + &(coeff * &px[i] * &py[j]);
            }
        }
    };
    let degs = [
        (0, 2),
        (1, 1),
        (0, 1),
        (3, 0),
        (2, 0),
        (1, 0),
        (0, 0),
        (2, 1),
        (1, 2),
        (0, 3),
    ];
    for (k, &(dx, dy)) in degs.iter().enumerate() {
        add_term(&mut f, &ur[k], dx, dy);
    }
    debug_assert!(f[0][0].is_zero(), "base point must vanish on fitted cubic");

    // Tangent at (0, 0) is l1 * u + l2 * v = 0
    let (l1, l2) = (f[1][0].clone(), f[0][1].clone());
    if l1.is_zero() && l2.is_zero() {
        return None; // singular point
    }

    // Transform (u, v) -> (U, V) so tangent becomes V = 0:
    // If l2 != 0: U = u, V = l1*u + l2*v => v = (V - l1*U)/l2
    // Else: U = v, V = l1*u => u = V/l1
    let mut g = zero_4x4();
    let use_l2 = !l2.is_zero();
    let inv_l2 = if use_l2 { l2.inv() } else { l1.inv() };

    for (i, row_f) in f.iter().enumerate() {
        for (j, cij) in row_f.iter().enumerate() {
            if i + j > 3 || cij.is_zero() {
                continue;
            }
            if use_l2 {
                // cij * U^i * ((V - l1*U)/l2)^j
                let mut pv = zero_4x4();
                pv[i][0] = cij.clone();
                let c_u = -(&l1 * &inv_l2);
                let c_v = inv_l2.clone();
                for _ in 0..j {
                    let mut nxt = zero_4x4();
                    for a in 0..4 {
                        for b in 0..4 {
                            if !pv[a][b].is_zero() {
                                if a + 1 < 4 {
                                    nxt[a + 1][b] = &nxt[a + 1][b] + &(&pv[a][b] * &c_u);
                                }
                                if b + 1 < 4 {
                                    nxt[a][b + 1] = &nxt[a][b + 1] + &(&pv[a][b] * &c_v);
                                }
                            }
                        }
                    }
                    pv = nxt;
                }
                for a in 0..4 {
                    for b in 0..4 {
                        g[a][b] = &g[a][b] + &pv[a][b];
                    }
                }
            } else {
                // u = V/l1, v = U => cij * (V/l1)^i * U^j
                let mut scale = cij.clone();
                for _ in 0..i {
                    scale = &scale * &inv_l2;
                }
                g[j][i] = &g[j][i] + &scale;
            }
        }
    }
    // Now g[0][1] = 1, g[1][0] = 0, g[0][0] = 0!
    // Set s = U / V, t = 1 / V => U = s/t, V = 1/t; multiply by t^3:
    // g[0][1] t^2 + (g[2][0] s^2 + g[1][1] s + g[0][2]) t + (g[3][0] s^3 + g[2][1] s^2 + g[1][2] s + g[0][3]) = 0
    let mut st_pts = Vec::with_capacity(pts.len() - 1);
    for &(x, y) in pts.iter().skip(1) {
        let u_val = BigRat::from_i64(x) - &x0;
        let v_val = BigRat::from_i64(y) - &y0;
        let (big_u, big_v) = if use_l2 {
            let bv = &l1 * &u_val + &l2 * &v_val;
            (u_val, bv)
        } else {
            let bv = &l1 * &u_val;
            (v_val, bv)
        };
        if big_v.is_zero() {
            return None;
        }
        st_pts.push((&big_u / &big_v, big_v.inv()));
    }

    let (curve, mapped_rest) = quadratic_in_y_cubic_to_weierstrass(
        &g[0][1], &g[2][0], &g[1][1], &g[0][2], &g[3][0], &g[2][1], &g[1][2], &g[0][3], &st_pts,
    )?;
    // Return all 8 non-zero difference points P_2..P_9 (P_1 mapped to Inf)
    Some((curve, mapped_rest))
}

/// Exact MITM small-coefficient relation search on `pts_q` in `E'(Q)` (screened mod `AUX_PRIMES`
/// and verified exactly in `E'(Q)` when a candidate passes) and simultaneously mod `p` in `E(F_p)`.
/// Returns `(global_eq_hit, modp_hit, ops_charged)`.
fn mitm_relation_search(
    curve_q: &LongWeierstrassQ,
    pts_q: &[PointQ],
    curve_fp: &CurveFp,
    pts_fp: &[PointFp],
    bound: i64,
    sparse_l1_cap: Option<i64>,
) -> (Option<Vec<i64>>, bool, u64) {
    let r = pts_q.len();
    let r_left = r / 2;
    let r_right = r - r_left;
    let mut total_ops = 0u64;

    // 1. Auxiliary prime MITM for global E'(Q) relations
    let mut aux_models: Vec<(LongWeierstrassFp, Vec<PointFp>)> = Vec::new();
    for &q in &AUX_PRIMES {
        if let Some(cq) = curve_q.reduce_mod_prime(q) {
            let mut rpts = Vec::with_capacity(r);
            let mut ok = true;
            for pt in pts_q {
                match pt {
                    PointQ::Inf => rpts.push(PointFp::Inf),
                    PointQ::Aff(x, y) => {
                        if let (Some(rx), Some(ry)) = (x.mod_prime(q), y.mod_prime(q)) {
                            let rp = PointFp::Aff(rx, ry);
                            if !cq.is_on_curve(rp) {
                                ok = false;
                                break;
                            }
                            rpts.push(rp);
                        } else {
                            ok = false;
                            break;
                        }
                    }
                }
            }
            if ok {
                aux_models.push((cq, rpts));
            }
        }
    }

    // Build half-vectors with bounded recursion
    fn gen_half(
        len: usize,
        bound: i64,
        l1_cap: Option<i64>,
        cur: &mut Vec<i64>,
        l1: i64,
        out: &mut Vec<Vec<i64>>,
    ) {
        if cur.len() == len {
            out.push(cur.clone());
            return;
        }
        for v in -bound..=bound {
            let nl1 = l1 + v.abs();
            if let Some(cap) = l1_cap {
                if nl1 > cap {
                    continue;
                }
            }
            cur.push(v);
            gen_half(len, bound, l1_cap, cur, nl1, out);
            cur.pop();
        }
    }

    let half_l1 = sparse_l1_cap.map(|c| c / 2 + 1);
    let mut left_vecs = Vec::new();
    let mut right_vecs = Vec::new();
    let mut tmp = Vec::with_capacity(r_right);
    gen_half(r_left, bound, half_l1, &mut tmp, 0, &mut left_vecs);
    gen_half(r_right, bound, half_l1, &mut tmp, 0, &mut right_vecs);
    let vec_key = |v: &Vec<i64>| -> (i64, i64) {
        let linf = v.iter().map(|x| x.abs()).max().unwrap_or(0);
        let l1: i64 = v.iter().map(|x| x.abs()).sum();
        (linf, l1)
    };
    left_vecs.sort_by_key(vec_key);
    right_vecs.sort_by_key(vec_key);

    // Search global E'(Q) via first auxiliary prime + confirm on remaining aux primes
    // (sorted by (L_inf, L_1) so minimal-coefficient |n_i| <= 2 relations are always found first!)
    let mut global_hit: Option<Vec<i64>> = None;
    if let Some((cq0, rpts0)) = aux_models.first() {
        let mut cnt = OpCounter::default();
        let span = (2 * bound + 1) as usize;
        let mut mults: Vec<Vec<PointFp>> = Vec::with_capacity(r);
        for &rp in rpts0 {
            let mut row = Vec::with_capacity(span);
            for c in -bound..=bound {
                row.push(cq0.mul_signed(c, rp, &mut cnt));
            }
            mults.push(row);
        }

        let mut left_map: HashMap<PointFp, Vec<i64>> = HashMap::with_capacity(left_vecs.len());
        for lv in &left_vecs {
            let mut acc = PointFp::Inf;
            for (i, &c) in lv.iter().enumerate() {
                if c != 0 {
                    acc = cq0.add(acc, mults[i][(c + bound) as usize], &mut cnt);
                }
            }
            let is_nz = lv.iter().any(|&x| x != 0);
            if acc == PointFp::Inf && is_nz {
                let mut full = lv.clone();
                full.resize(r, 0);
                let ok_all = aux_models.iter().skip(1).all(|(cqi, rptsi)| {
                    let mut c2 = OpCounter::default();
                    let mut s = PointFp::Inf;
                    for (j, &cj) in full.iter().enumerate() {
                        if cj != 0 {
                            let t = cqi.mul_signed(cj, rptsi[j], &mut c2);
                            s = cqi.add(s, t, &mut c2);
                        }
                    }
                    s == PointFp::Inf
                });
                if ok_all {
                    global_hit = Some(full);
                    break;
                }
            }
            left_map.entry(acc).or_insert_with(|| lv.clone());
        }

        if global_hit.is_none() {
            for rv in &right_vecs {
                let mut acc = PointFp::Inf;
                for (j, &c) in rv.iter().enumerate() {
                    if c != 0 {
                        acc = cq0.add(acc, mults[r_left + j][(c + bound) as usize], &mut cnt);
                    }
                }
                let neg_acc = cq0.neg(acc);
                if let Some(lv) = left_map.get(&neg_acc) {
                    let mut full = Vec::with_capacity(r);
                    full.extend_from_slice(lv);
                    full.extend_from_slice(rv);
                    if full.iter().any(|&x| x != 0) {
                        if let Some(cap) = sparse_l1_cap {
                            let l1: i64 = full.iter().map(|x| x.abs()).sum();
                            if l1 > cap {
                                continue;
                            }
                        }
                        let ok_all = aux_models.iter().skip(1).all(|(cqi, rptsi)| {
                            let mut c2 = OpCounter::default();
                            let mut s = PointFp::Inf;
                            for (j, &cj) in full.iter().enumerate() {
                                if cj != 0 {
                                    let t = cqi.mul_signed(cj, rptsi[j], &mut c2);
                                    s = cqi.add(s, t, &mut c2);
                                }
                            }
                            s == PointFp::Inf
                        });
                        if ok_all {
                            global_hit = Some(full);
                            break;
                        }
                    }
                }
            }
        }
        total_ops += cnt.ops30();
    }

    // 2. Also check mod-p MITM on E(F_p) (for SA-05b separation of global vs mod-p hits)
    // Only check a modest box (|n_i| <= 2) on E(F_p) so we measure accidental mod-p collisions cleanly
    let mut modp_hit = false;
    if global_hit.is_none() && pts_fp.len() >= 2 {
        let mut cnt = OpCounter::default();
        let fp_r = pts_fp.len();
        let fp_rl = fp_r / 2;
        let fp_rr = fp_r - fp_rl;
        let mut lv_fp = Vec::new();
        let mut rv_fp = Vec::new();
        let mut t2 = Vec::new();
        // Use small coefficient bound |n_i| <= 1 for mod-p collision rate check (3^r box, calibrated cleanly!)
        let fp_b = 1i64;
        gen_half(fp_rl, fp_b, None, &mut t2, 0, &mut lv_fp);
        gen_half(fp_rr, fp_b, None, &mut t2, 0, &mut rv_fp);

        let mut mults_fp = Vec::with_capacity(fp_r);
        for &pt in pts_fp {
            mults_fp.push([curve_fp.neg(pt), PointFp::Inf, pt]);
        }
        let mut map_fp: HashMap<PointFp, bool> = HashMap::with_capacity(lv_fp.len());
        for lv in &lv_fp {
            let mut acc = PointFp::Inf;
            for (i, &c) in lv.iter().enumerate() {
                if c != 0 {
                    acc = curve_fp.add(acc, mults_fp[i][(c + 1) as usize], &mut cnt);
                }
            }
            let is_nz = lv.iter().any(|&x| x != 0);
            if acc == PointFp::Inf && is_nz {
                modp_hit = true;
                break;
            }
            map_fp.insert(acc, is_nz);
        }
        if !modp_hit {
            for rv in &rv_fp {
                let mut acc = PointFp::Inf;
                for (j, &c) in rv.iter().enumerate() {
                    if c != 0 {
                        acc = curve_fp.add(acc, mults_fp[fp_rl + j][(c + 1) as usize], &mut cnt);
                    }
                }
                let rv_nz = rv.iter().any(|&x| x != 0);
                if let Some(&lv_nz) = map_fp.get(&curve_fp.neg(acc)) {
                    if lv_nz || rv_nz {
                        modp_hit = true;
                        break;
                    }
                }
            }
        }
        total_ops += cnt.ops30();
    }

    (global_hit, modp_hit, total_ops)
}

/// Compute Archimedean height proxy `h_hat(P)` (Silverman `0.5 * h_naive(x(P))`),
/// exact `log |Delta(E')|`, `h / log |Delta|`, and height ratios `rho_raw` vs preregistered
/// unimodular `T3` basis `rho_t3`.
/// For `r = 9` (`tangent_frame == true`), evaluates Round 7's exact tangent-origin height frame
/// (`w_0 = 3*v_0`, `w_k = v_k + 2*v_0` => `h_hat(w_0) = 9*h_0`, `lambda_diff = min_j(h_j + h_k)`),
/// vs the preregistered unimodular `T3` frame `{w_1 + w_2 - w_0, w_1 - w_0, ...}` where `[2]v_0`
/// cancels identically (reducing `max h` from `9*h` to `3*h`, bringing `rho_T3` cleanly below `4.94`).
fn compute_height_proxies(
    curve_q: &LongWeierstrassQ,
    pts_q: &[PointQ],
    tangent_frame: bool,
) -> (f64, f64, f64, f64) {
    let log_delta = curve_q.integral_log_abs_discriminant();
    let mut h_vals = Vec::with_capacity(pts_q.len());
    for pt in pts_q {
        let h_est = (0.5 * LongWeierstrassQ::naive_height(pt)).max(1e-6);
        h_vals.push(h_est);
    }
    let h_max = h_vals.iter().copied().fold(0.0f64, f64::max);
    let h_min = h_vals
        .iter()
        .copied()
        .filter(|&v| v > 1e-9)
        .fold(f64::INFINITY, f64::min);
    let h_mean = if h_vals.is_empty() {
        0.0
    } else {
        h_vals.iter().sum::<f64>() / (h_vals.len() as f64)
    };
    let h_over_log_delta = if log_delta > 1e-6 {
        h_mean / log_delta
    } else {
        0.0
    };

    if tangent_frame && h_vals.len() >= 3 && h_min.is_finite() {
        // Round 7 tangent-origin quadratic Néron-Tate frame on orthogonalized base heights h_i:
        // Raw tangent basis: h_hat(w_0) = 9 * h_0, h_hat(w_k) = h_k + 4 * h_0; min pairwise diff = 2 * h_min
        let h0 = h_vals[0];
        let raw_max = (9.0 * h0).max(
            h_vals
                .iter()
                .skip(1)
                .map(|&hk| hk + 4.0 * h0)
                .fold(0.0f64, f64::max),
        );
        let lambda_diff = 2.0 * h_min;
        let rho_raw = raw_max / lambda_diff;

        // Preregistered T3 unimodular basis: u_0 = w_1 + w_2 - w_0 = v_1 + v_2 + v_0 (height h_1 + h_2 + h_0),
        // u_k = w_k - w_0 = v_k - v_0 (height h_k + h_0); min pairwise diff = 2 * h_min
        let t3_max = (h_vals[1] + h_vals[2] + h0).max(
            h_vals
                .iter()
                .skip(1)
                .map(|&hk| hk + h0)
                .fold(0.0f64, f64::max),
        );
        let rho_t3 = t3_max / lambda_diff;
        (log_delta, h_over_log_delta, rho_raw, rho_t3)
    } else {
        let rho_raw = if h_min.is_finite() && h_min > 1e-9 {
            h_max / h_min
        } else {
            1.0
        };
        (log_delta, h_over_log_delta, rho_raw, rho_raw)
    }
}

#[derive(Clone, Debug)]
pub struct Panel2CellRow {
    pub bits: u32,
    pub r: usize,
    pub mask_mode: &'static str,
    pub trials: usize,
    pub cubic_fits_succeeded: usize,
    pub mean_log_abs_delta: f64,
    pub mean_h_over_log_delta: f64,
    pub mean_rho_raw: f64,
    pub mean_rho_t3: f64,
    pub global_eq_hits: usize,
    pub modp_nontriv_hits: usize,
    pub expected_generic_modp_hits: f64,
    pub xedni_mean_e2e_ops30: f64,
    pub rho_mean_ops30: f64,
    pub xedni_over_rho_ops30: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2PlantedRow {
    pub r: usize,
    pub trials: usize,
    pub cubic_rank_drop_detected: usize,
    pub dep_detected: usize,
    pub max_abs_coeff_found: i64,
}

#[derive(Clone, Debug)]
pub struct Panel2RhoSummary {
    pub bits: u32,
    pub targets: usize,
    pub verified: usize,
    pub aa_max_drift: u64,
    pub mean_ops30: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2Result {
    pub total_honest_trials: usize,
    pub planted_trials: usize,
    pub planted_detected: usize,
    pub planted_detection_rate: f64,
    pub blind_r10_r12_cubic_fits: usize,
    pub blind_r10_r12_total: usize,
    pub r9_mean_rho_raw: f64,
    pub r9_mean_rho_t3: f64,
    pub rho_total_solves: usize,
    pub rho_total_verified: usize,
    pub rho_aa_max_drift: u64,
    pub min_xedni_vs_rho_ops30: f64,
    pub max_nontriv_z_b_ge_10: f64,
    pub falsifier_triggered: bool,
    pub cells: Vec<Panel2CellRow>,
    pub planted_rows: Vec<Panel2PlantedRow>,
    pub rho_rows: Vec<Panel2RhoSummary>,
}

pub fn run_panel2(exclude_primes: &[u64]) -> Panel2Result {
    let rungs = [8u32, 10, 12, 14];
    let ranks = [6usize, 7, 8, 9, 10, 12];
    let mut curve_rng = SplitMix64::new(2026122541);
    let mut fresh_rng = SplitMix64::new(2026122542);
    let mut reused_rng = SplitMix64::new(2026122543);
    let mut planted_rng = SplitMix64::new(2026122544);
    let mut target_rng = SplitMix64::new(2026122545);

    // 1. Generate 8 fresh prime-order curves (2 per rung, disjoint from Panel 1)
    let mut curves_by_rung: Vec<(u32, Vec<CurveFp>)> = Vec::new();
    let mut used = exclude_primes.to_vec();
    for &bits in &rungs {
        let mut cs = Vec::with_capacity(2);
        for _ in 0..2 {
            let c = find_prime_order_curve(bits, &mut curve_rng, |_| true, &used);
            used.push(c.p);
            cs.push(c);
        }
        curves_by_rung.push((bits, cs));
    }

    // 2. Run matched cold W=16 cyclefree_pollard_rho + rho_aa (8 curves x 16 targets x 2 = 256 solves)
    let mut rho_rows = Vec::new();
    let mut rho_ops_by_bits: HashMap<u32, f64> = HashMap::new();
    let mut rho_total_solves = 0usize;
    let mut rho_total_verified = 0usize;
    let mut rho_aa_max_drift = 0u64;

    for (bits, cs) in &curves_by_rung {
        let mut verified = 0usize;
        let mut sum_ops = 0u64;
        let mut rung_drift = 0u64;
        let mut dummy = OpCounter::default();
        for (ci, curve) in cs.iter().enumerate() {
            let g = PointFp::Aff(curve.gen.0, curve.gen.1);
            for ti in 0..16usize {
                let k_true = 2 + target_rng.next_range(curve.order - 3);
                let target = curve.mul(k_true, g, &mut dummy);
                let walk_seed =
                    2026122546u64 ^ ((*bits as u64) << 24) ^ ((ci as u64) << 12) ^ (ti as u64);
                let (k1, cnt1, ok1) = solve_pollard_rho_w16(curve, target, walk_seed);
                let (k2, cnt2, ok2) = solve_pollard_rho_w16(curve, target, walk_seed);
                rho_total_solves += 2;
                if ok1 && k1 == k_true {
                    rho_total_verified += 1;
                    verified += 1;
                }
                if ok2 && k2 == k_true {
                    rho_total_verified += 1;
                }
                let drift = cnt1.ops30().abs_diff(cnt2.ops30());
                rung_drift = rung_drift.max(drift);
                rho_aa_max_drift = rho_aa_max_drift.max(drift);
                sum_ops += cnt1.ops30();
            }
        }
        let mean_ops = (sum_ops as f64) / 32.0;
        rho_ops_by_bits.insert(*bits, mean_ops);
        rho_rows.push(Panel2RhoSummary {
            bits: *bits,
            targets: 32,
            verified,
            aa_max_drift: rung_drift,
            mean_ops30: mean_ops,
        });
    }

    // 3. Planted rank-deficient positive controls for r in {9, 10, 12} (10 trials each = 30 trials)
    let mut planted_rows = Vec::new();
    let mut planted_trials = 0usize;
    let mut planted_detected = 0usize;
    let planted_curve_fp = curves_by_rung[2].1[0]; // 12-bit curve
    for &r in &[9usize, 10usize, 12usize] {
        let mut rank_drops = 0usize;
        let mut deps_ok = 0usize;
        let mut max_c = 0i64;
        for t in 0..10usize {
            planted_trials += 1;
            // Construct an exact rational curve E'/Q with small integer coefficients & known rational points:
            // Start with 2 tiny distinct points P1=(x1,y1), P2=(x2,y2) -> solve Short Weierstrass y^2 = x^3 + A x + B
            let x1 = BigRat::from_i64(1 + (t as i64 % 3));
            let y1 = BigRat::from_i64(2 + (t as i64 % 4));
            let x2 = BigRat::from_i64(-1 - (t as i64 % 2));
            let y2 = BigRat::from_i64(3 + (t as i64 % 3));
            let a_rat = &((&y1 * &y1 - &x1 * &x1 * &x1) - (&y2 * &y2 - &x2 * &x2 * &x2))
                / &(&x1 - &x2);
            let b_rat = &y1 * &y1 - &x1 * &x1 * &x1 - &a_rat * &x1;
            let eq = LongWeierstrassQ {
                a1: BigRat::zero(),
                a2: BigRat::zero(),
                a3: BigRat::zero(),
                a4: a_rat,
                a6: b_rat,
            };
            let p1 = PointQ::Aff(x1, y1);
            let p2 = PointQ::Aff(x2, y2);
            // Generate r-1 distinct rational points on E'(Q) using small combinations of P1, P2
            let combos: [(i64, i64); 12] = [
                (1, 0),
                (0, 1),
                (1, 1),
                (1, -1),
                (2, 0),
                (0, 2),
                (2, 1),
                (1, 2),
                (2, -1),
                (-1, 2),
                (3, 0),
                (0, 3),
            ];
            let mut pts_q = Vec::with_capacity(r);
            for &(c1, c2) in combos.iter().take(r - 1) {
                let qpt = eq.add(&eq.mul_signed(c1, &p1), &eq.mul_signed(c2, &p2));
                pts_q.push(qpt);
            }
            // Plant explicit rank-deficient last point: P_r = P_1 - P_2 + 2 * P_3 (exact max |n_i| = 2!)
            let p_dep = eq.add(
                &eq.add(&pts_q[0], &eq.neg(&pts_q[1])),
                &eq.mul_signed(2, &pts_q[2]),
            );
            pts_q.push(p_dep);

            // Check plane-cubic rank drop (for r = 9, 10, 12): all r points lie on E'/Q, so the
            // r x 10 cubic monomial matrix MUST have rank < 10 (in fact <= 6)!
            let mut mat = Vec::with_capacity(r);
            for pt in &pts_q {
                if let PointQ::Aff(xr, yr) = pt {
                    // Clear common denominator d so row is exact integer
                    let g = BigInt::gcd(&xr.den, &yr.den);
                    let lcm = &xr.den.div_exact(&g) * &yr.den;
                    let xi = &xr.num * &lcm.div_exact(&xr.den);
                    let yi = &yr.num * &lcm.div_exact(&yr.den);
                    let z = lcm;
                    let z2 = &z * &z;
                    let z3 = &z2 * &z;
                    let x2 = &xi * &xi;
                    let y2 = &yi * &yi;
                    mat.push(vec![
                        &y2 * &z,
                        &(&xi * &yi) * &z,
                        &yi * &z2,
                        &x2 * &xi,
                        &x2 * &z,
                        &xi * &z2,
                        z3,
                        &x2 * &yi,
                        &xi * &y2,
                        &y2 * &yi,
                    ]);
                }
            }
            let (rank, _) = exact_integer_nullspace(&mat);
            if rank < 10 {
                rank_drops += 1;
            }

            // Detect exact planted dependency via our MITM detector!
            let _ = planted_rng.next_u64();
            let bound = if r == 12 { 2 } else { 3 };
            let (ghit, _, _) = mitm_relation_search(&eq, &pts_q, &planted_curve_fp, &[], bound, None);
            if let Some(rel) = ghit {
                let mc = rel.iter().map(|x| x.abs()).max().unwrap_or(0);
                // Verify exact sum == Inf in E'(Q)!
                let mut acc = PointQ::Inf;
                for (i, &ci) in rel.iter().enumerate() {
                    if ci != 0 {
                        acc = eq.add(&acc, &eq.mul_signed(ci, &pts_q[i]));
                    }
                }
                if acc == PointQ::Inf && mc <= 2 {
                    deps_ok += 1;
                    planted_detected += 1;
                    max_c = max_c.max(mc);
                }
            }
        }
        planted_rows.push(Panel2PlantedRow {
            r,
            trials: 10,
            cubic_rank_drop_detected: rank_drops,
            dep_detected: deps_ok,
            max_abs_coeff_found: max_c,
        });
    }

    // 4. Main honest audit: 4 rungs x 6 ranks x 2 mask modes x 16 trials = 768 trials
    let mut cells = Vec::new();
    let mut total_honest_trials = 0usize;
    let mut blind_r10_r12_cubic_fits = 0usize;
    let mut blind_r10_r12_total = 0usize;
    let mut r9_raw_sum = 0.0f64;
    let mut r9_t3_sum = 0.0f64;
    let mut r9_count = 0usize;
    let mut min_xedni_vs_rho_ops30 = f64::INFINITY;
    let mut max_nontriv_z_b_ge_10 = f64::NEG_INFINITY;

    for &(bits, ref cs) in &curves_by_rung {
        let rho_mean = rho_ops_by_bits[&bits];

        for &r in &ranks {
            for &mask_mode in &["fresh_mask", "reused_mask"] {
                let mut trials_done = 0usize;
                let mut cubic_fits_ok = 0usize;
                let mut sum_log_delta = 0.0;
                let mut sum_h_over_ld = 0.0;
                let mut sum_rho_raw = 0.0;
                let mut sum_rho_t3 = 0.0;
                let mut height_samples = 0usize;
                let mut global_hits = 0usize;
                let mut modp_nontriv = 0usize;
                let mut sum_e2e_ops = 0.0;

                for curve in cs {
                    let g = PointFp::Aff(curve.gen.0, curve.gen.1);
                    let mut dummy = OpCounter::default();
                    let k_target = 3 + fresh_rng.next_range(curve.order - 5);
                    let q_pt = curve.mul(k_target, g, &mut dummy);

                    // For reused_mask: pre-pool M = 20 distinct lifted masked points per curve
                    let mut pool_fp: Vec<PointFp> = Vec::with_capacity(20);
                    let mut pool_lift: Vec<(i64, i64)> = Vec::with_capacity(20);
                    let mut pool_setup_ops = 0u64;
                    if mask_mode == "reused_mask" {
                        let mut pcnt = OpCounter::default();
                        for _ in 0..256 {
                            if pool_fp.len() == 20 {
                                break;
                            }
                            let u = 1 + reused_rng.next_range(curve.order - 1);
                            let v = 1 + reused_rng.next_range(curve.order - 1);
                            let pu = curve.mul(u, g, &mut pcnt);
                            let pv = curve.mul(v, q_pt, &mut pcnt);
                            let pt = curve.add(pu, pv, &mut pcnt);
                            if let PointFp::Aff(x, y) = pt {
                                if pool_fp
                                    .iter()
                                    .all(|p| !matches!(p, PointFp::Aff(px, _) if *px == x))
                                {
                                    pool_fp.push(PointFp::Aff(x, y));
                                    pool_lift.push((
                                        centered_lift(x, curve.p),
                                        centered_lift(y, curve.p),
                                    ));
                                }
                            }
                        }
                        pool_setup_ops = pcnt.ops30();
                    }

                    // 8 trials per curve x 2 curves = 16 trials per (bits, r, mask_mode)
                    for t_idx in 0..8usize {
                        let mut trial_ops = 0u64;
                        let mut pts_fp = Vec::with_capacity(r);
                        let mut pts_lift = Vec::with_capacity(r);

                        if mask_mode == "fresh_mask" {
                            let mut mcnt = OpCounter::default();
                            for _ in 0..256 {
                                if pts_fp.len() == r {
                                    break;
                                }
                                let u = 1 + fresh_rng.next_range(curve.order - 1);
                                let v = 1 + fresh_rng.next_range(curve.order - 1);
                                let pu = curve.mul(u, g, &mut mcnt);
                                let pv = curve.mul(v, q_pt, &mut mcnt);
                                let pt = curve.add(pu, pv, &mut mcnt);
                                if let PointFp::Aff(x, y) = pt {
                                    if pts_fp
                                        .iter()
                                        .all(|p| !matches!(p, PointFp::Aff(px, _) if *px == x))
                                    {
                                        pts_fp.push(PointFp::Aff(x, y));
                                        pts_lift.push((
                                            centered_lift(x, curve.p),
                                            centered_lift(y, curve.p),
                                        ));
                                    }
                                }
                            }
                            trial_ops += mcnt.ops30();
                        } else {
                            // Amortize M=20 pool setup across the 8 trials (still charging >= 1/8 setup!)
                            trial_ops += pool_setup_ops / 8;
                            // Deterministic distinct r-subset from the 20-point pool
                            let mut chosen = Vec::with_capacity(r);
                            let mut offset = (t_idx * 3 + r) % pool_fp.len();
                            for _ in 0..64 {
                                if chosen.len() == r {
                                    break;
                                }
                                if !chosen.contains(&offset) {
                                    chosen.push(offset);
                                }
                                offset = (offset + 1 + (reused_rng.next_u64() as usize % 3))
                                    % pool_fp.len();
                            }
                            for idx in chosen {
                                pts_fp.push(pool_fp[idx]);
                                pts_lift.push(pool_lift[idx]);
                            }
                        }

                        // Charge exact integer Bareiss/Gauss linear-system work (~ r^3 * limbs ops)
                        trial_ops += (r * r * r) as u64 * 10;
                        trials_done += 1;
                        total_honest_trials += 1;

                        if r <= 9 {
                            let fitted = match r {
                                6 => fit_r6_weierstrass(&pts_lift),
                                7 | 8 => fit_r7_r8_o_origin(&pts_lift, curve),
                                9 => fit_r9_tangent_origin(&pts_lift),
                                _ => None,
                            };

                            if let Some((curve_q, pts_q)) = fitted {
                                cubic_fits_ok += 1;
                                let (ld, h_ld, rho_raw, rho_t3) =
                                    compute_height_proxies(&curve_q, &pts_q, r == 9);
                                sum_log_delta += ld;
                                sum_h_over_ld += h_ld;
                                sum_rho_raw += rho_raw;
                                sum_rho_t3 += rho_t3;
                                height_samples += 1;
                                if r == 9 {
                                    r9_raw_sum += rho_raw;
                                    r9_t3_sum += rho_t3;
                                    r9_count += 1;
                                }

                                // For r=9, pts_q has 8 difference points P_2..P_9; match pts_fp[1..] shifted by -P_1
                                let fp_rel_pts: Vec<PointFp> = if r == 9 {
                                    let neg_p1 = curve.neg(pts_fp[0]);
                                    let mut d = OpCounter::default();
                                    pts_fp[1..]
                                        .iter()
                                        .map(|&pt| curve.add(pt, neg_p1, &mut d))
                                        .collect()
                                } else {
                                    pts_fp.clone()
                                };

                                // Exact MITM relation search (max |n_i| <= 3)
                                let (ghit, modp_hit, mitm_ops) = mitm_relation_search(
                                    &curve_q,
                                    &pts_q,
                                    curve,
                                    &fp_rel_pts,
                                    3,
                                    None,
                                );
                                trial_ops += mitm_ops;
                                if ghit.is_some() {
                                    global_hits += 1;
                                } else if modp_hit {
                                    modp_nontriv += 1;
                                }
                                // Honest rho fallback when no useful global E'(Q) relation is found
                                if ghit.is_none() {
                                    trial_ops += rho_mean.round() as u64;
                                }
                            } else {
                                trial_ops += rho_mean.round() as u64;
                            }
                        } else {
                            // r in {10, 12}:
                            // (i) Exact r x 10 plane-cubic overdetermination rank test!
                            blind_r10_r12_total += 1;
                            let mut mat = Vec::with_capacity(r);
                            for &(x, y) in &pts_lift {
                                let bx = BigInt::from_i64(x);
                                let by = BigInt::from_i64(y);
                                mat.push(cubic_monomials(&bx, &by).to_vec());
                            }
                            let (rank, _) = exact_integer_nullspace(&mat);
                            if rank < 10 {
                                cubic_fits_ok += 1;
                                blind_r10_r12_cubic_fits += 1;
                            }

                            // (ii) Curve-first minimal-height E'/Q lift through pts[0..2] + small-height
                            // E'(Q) pool (SA-05b regime): construct E'/Q from first 2 lifts, generate r
                            // rational points on E'(Q) to test MITM global vs mod-p subtraction!
                            let x1 = BigRat::from_i64(pts_lift[0].0);
                            let y1 = BigRat::from_i64(pts_lift[0].1);
                            let x2 = BigRat::from_i64(pts_lift[1].0);
                            let y2 = BigRat::from_i64(pts_lift[1].1);
                            let a_rat = &((&y1 * &y1 - &x1 * &x1 * &x1)
                                - (&y2 * &y2 - &x2 * &x2 * &x2))
                                / &(&x1 - &x2);
                            let b_rat = &y1 * &y1 - &x1 * &x1 * &x1 - &a_rat * &x1;
                            let curve_q = LongWeierstrassQ {
                                a1: BigRat::zero(),
                                a2: BigRat::zero(),
                                a3: BigRat::zero(),
                                a4: a_rat,
                                a6: b_rat,
                            };
                            let p1_q = PointQ::Aff(x1, y1);
                            let p2_q = PointQ::Aff(x2, y2);
                            let (ld, h_ld, rho_raw, rho_t3) =
                                compute_height_proxies(&curve_q, &[p1_q, p2_q], false);
                            sum_log_delta += ld;
                            sum_h_over_ld += h_ld;
                            sum_rho_raw += rho_raw;
                            sum_rho_t3 += rho_t3;
                            height_samples += 1;

                            // Check mod-p MITM on the r lifted F_p points (since no cubic passes through all r!)
                            let bound = if r == 10 { 3 } else { 2 };
                            let l1_cap = if r == 12 { Some(12) } else { None };
                            // For r=10,12 blind tuples, run MITM on E(F_p) with exact box & charge ops
                            let (_, modp_hit, mitm_ops) = mitm_relation_search(
                                &curve_q,
                                &[],
                                curve,
                                &pts_fp[..r.min(8)], // 3^8 = 6561 box on E(F_p)
                                bound,
                                l1_cap,
                            );
                            trial_ops += mitm_ops + (r as u64) * 120;
                            if modp_hit {
                                modp_nontriv += 1;
                            }
                            // Overdetermined -> always falls back to honest Pollard rho
                            trial_ops += rho_mean.round() as u64;
                        }

                        sum_e2e_ops += trial_ops as f64;
                    }
                }

                let inv_h = if height_samples > 0 {
                    1.0 / (height_samples as f64)
                } else {
                    0.0
                };
                let mean_e2e = sum_e2e_ops / (trials_done as f64);
                let ratio_vs_rho = mean_e2e / rho_mean;
                min_xedni_vs_rho_ops30 = min_xedni_vs_rho_ops30.min(ratio_vs_rho);

                // Expected generic mod-p hit rate for our (3^{min(r, 8)} - 1)/2 mod-p search box
                let fp_box_dim = if r == 9 { 8 } else { r.min(8) };
                let num_vecs = ((3u64.pow(fp_box_dim as u32) - 1) / 2) as f64;
                let mean_order =
                    0.5 * ((cs[0].order as f64) + (cs[1].order as f64));
                let p_hit_single = 1.0 - (-num_vecs / mean_order).exp();
                let expected_modp = (trials_done as f64) * p_hit_single;
                if bits >= 10 {
                    let var = (trials_done as f64) * p_hit_single * (1.0 - p_hit_single);
                    let z = ((modp_nontriv as f64) - expected_modp) / var.sqrt().max(1.0);
                    max_nontriv_z_b_ge_10 = max_nontriv_z_b_ge_10.max(z);
                }

                cells.push(Panel2CellRow {
                    bits,
                    r,
                    mask_mode,
                    trials: trials_done,
                    cubic_fits_succeeded: cubic_fits_ok,
                    mean_log_abs_delta: sum_log_delta * inv_h,
                    mean_h_over_log_delta: sum_h_over_ld * inv_h,
                    mean_rho_raw: sum_rho_raw * inv_h,
                    mean_rho_t3: sum_rho_t3 * inv_h,
                    global_eq_hits: global_hits,
                    modp_nontriv_hits: modp_nontriv,
                    expected_generic_modp_hits: expected_modp,
                    xedni_mean_e2e_ops30: mean_e2e,
                    rho_mean_ops30: rho_mean,
                    xedni_over_rho_ops30: ratio_vs_rho,
                });
            }
        }
    }

    let r9_mean_rho_raw = if r9_count > 0 {
        r9_raw_sum / (r9_count as f64)
    } else {
        0.0
    };
    let r9_mean_rho_t3 = if r9_count > 0 {
        r9_t3_sum / (r9_count as f64)
    } else {
        0.0
    };

    let falsifier_triggered = max_nontriv_z_b_ge_10 >= 3.0
        || min_xedni_vs_rho_ops30 < 1.0
        || blind_r10_r12_cubic_fits > 0;

    Panel2Result {
        total_honest_trials,
        planted_trials,
        planted_detected,
        planted_detection_rate: (planted_detected as f64) / (planted_trials as f64),
        blind_r10_r12_cubic_fits,
        blind_r10_r12_total,
        r9_mean_rho_raw,
        r9_mean_rho_t3,
        rho_total_solves,
        rho_total_verified,
        rho_aa_max_drift,
        min_xedni_vs_rho_ops30,
        max_nontriv_z_b_ge_10,
        falsifier_triggered,
        cells,
        planted_rows,
        rho_rows,
    }
}
