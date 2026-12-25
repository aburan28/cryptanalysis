//! Exact Del Pezzo / Cubic-Pencil Nagell-Weierstrass `k = 8` rational elliptic surface solver,
//! `O(deg^2 log p)` univariate-GCD section solver for `(u_1, u_2) in F_p^2`,
//! complete 240-root `E_8` table, Shioda `E_8` height-pairing Gram matrix & Bareiss integer
//! kernel extractor, and function-field `E(F_p(t))` group law verification.

use crate::fp_poly::{
    fp_add, fp_inv_c, fp_mul, fp_mul_c, fp_neg, fp_pow_c, fp_sqrt, fp_sub,
    mod_inv_any, CurveFp, FpmCounter, PolyFp, Pt, RatFp,
};
use std::collections::HashSet;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct E8Root {
    pub d: i64,
    pub m: [i64; 8],
    /// Primitive integer kernel `[c_1..c_8, c_9]` (`c_9 > 0`) such that `sum_{j=1}^8 c_j P_j + c_9 P_alpha = O`.
    pub kernel9: [i64; 9],
}

/// Enumerate all `240` minimal roots `(d; m_1..m_8)` of `E_8` in the Del Pezzo blow-up basis:
/// `3 d - sum_{j=1}^8 m_j = 1` and `d^2 - sum_{j=1}^8 m_j^2 = -1`.
pub fn generate_e8_240_roots() -> Vec<E8Root> {
    let mut roots = Vec::with_capacity(240);
    // d = 0: 8 exceptional sections E_1..E_8 (one m_j = -1, others 0 -> P_alpha = +P_j)
    for j in 0..8 {
        let mut m = [0i64; 8];
        m[j] = -1;
        let mut k9 = [0i64; 9];
        k9[j] = -1;
        k9[8] = 1;
        roots.push(E8Root { d: 0, m, kernel9: k9 });
    }
    // d = 1..=6: m_j in 0..=3, sum m_j = 3d - 1, sum m_j^2 = d^2 + 1
    fn dfs(
        idx: usize,
        d: i64,
        rem_sum: i64,
        rem_sq: i64,
        cur: &mut [i64; 8],
        out: &mut Vec<E8Root>,
    ) {
        if idx == 8 {
            if rem_sum == 0 && rem_sq == 0 {
                let mut raw = [0i64; 9];
                for j in 0..8 {
                    raw[j] = 3 * cur[j] - d;
                }
                raw[8] = 3;
                let g = raw.iter().fold(0i64, |acc, &x| gcd_i64(acc, x.abs()));
                for x in &mut raw {
                    *x /= g;
                }
                out.push(E8Root { d, m: *cur, kernel9: raw });
            }
            return;
        }
        let slots_left = (8 - idx) as i64;
        for v in 0..=3 {
            if v > rem_sum || v * v > rem_sq {
                break;
            }
            if rem_sum - v > 3 * (slots_left - 1) {
                continue;
            }
            if rem_sq - v * v > 9 * (slots_left - 1) {
                continue;
            }
            cur[idx] = v;
            dfs(idx + 1, d, rem_sum - v, rem_sq - v * v, cur, out);
        }
    }
    for d in 1..=6 {
        let mut cur = [0i64; 8];
        dfs(0, d, 3 * d - 1, d * d + 1, &mut cur, &mut roots);
    }
    assert_eq!(roots.len(), 240);
    roots
}

#[inline]
pub fn gcd_i64(mut a: i64, mut b: i64) -> i64 {
    a = a.abs();
    b = b.abs();
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

#[inline]
fn gcd_i128(mut a: i128, mut b: i128) -> i128 {
    a = a.abs();
    b = b.abs();
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

/// Evaluate exact `t = 0` target curve point `P_alpha = -sum_{j=1}^8 m_j P_j - (3 d) Q_9` on `E(F_p)`.
pub fn eval_e8_root_point(curve: &CurveFp, p8: &[(u64, u64); 8], q9: (u64, u64), root: &E8Root) -> Pt {
    let mut acc = Pt::Inf;
    for (&(px, py), &mj) in p8.iter().zip(root.m.iter()) {
        let pt = Pt::Aff { x: px, y: py };
        let term = curve.scalar_mul_signed(pt, -mj);
        acc = curve.add(acc, term);
    }
    let q9_pt = Pt::Aff { x: q9.0, y: q9.1 };
    acc = curve.add(acc, curve.scalar_mul_signed(q9_pt, -3 * root.d));
    acc
}

#[derive(Clone, Debug)]
pub struct PolySection {
    pub x: PolyFp, // deg <= 2
    pub y: PolyFp, // deg <= 3
}

#[derive(Clone, Debug)]
pub struct SurfaceLiftK8 {
    pub a_poly: PolyFp, // deg <= 4, a_poly(0) == A
    pub b_poly: PolyFp, // deg <= 6, b_poly(0) == B
    pub surf10: [u64; 10],
    pub sections: Vec<PolySection>,
    pub q9: (u64, u64),
    pub is_smooth_12i1: bool,
}

#[inline]
fn binom_u64(n: usize, k: usize) -> u64 {
    if k > n {
        return 0;
    }
    let mut num = 1u64;
    let mut den = 1u64;
    for i in 0..k {
        num *= (n - i) as u64;
        den *= (i + 1) as u64;
    }
    num / den
}

/// Check that `(a_poly, b_poly)` is genuinely non-isotrivial (`j(t)` non-constant).
pub fn is_non_isotrivial(a_poly: &PolyFp, b_poly: &PolyFp) -> bool {
    let p = a_poly.p;
    // j(t) = const iff B^2 a(t)^3 == A^3 b(t)^2 (when disc != 0)
    let a0 = a_poly.coeff(0);
    let b0 = b_poly.coeff(0);
    let a0_3 = fp_mul(a0, fp_mul(a0, a0, p), p);
    let b0_2 = fp_mul(b0, b0, p);
    let lhs = a_poly.pow(3).scale(b0_2);
    let rhs = b_poly.pow(2).scale(a0_3);
    lhs != rhs
}

/// Verify `Y(t)^2 == X(t)^3 + a(t) X(t) + b(t)`, `deg X <= 2`, `deg Y <= 3`, and `(X(0), Y(0)) == P`.
pub fn verify_poly_section(a_poly: &PolyFp, b_poly: &PolyFp, sec: &PolySection, pt: (u64, u64)) -> bool {
    if sec.x.deg() > 2 || sec.y.deg() > 3 {
        return false;
    }
    if sec.x.coeff(0) != pt.0 || sec.y.coeff(0) != pt.1 {
        return false;
    }
    let lhs = sec.y.mul(&sec.y);
    let rhs = sec.x.pow(3).add(&a_poly.mul(&sec.x)).add(b_poly);
    lhs == rhs
}

/// Construct the unique exceptional-frame non-isotrivial rational elliptic surface lifting
/// `P_1, ..., P_8 in E(F_p)` (charging exact `F_p` multiplications into `cnt`).
pub fn solve_exceptional_frame_k8_c(
    curve: &CurveFp,
    p8: &[(u64, u64); 8],
    cnt: &mut FpmCounter,
) -> Option<SurfaceLiftK8> {
    let p = curve.p;
    // Require 8 distinct non-2-torsion affine points
    let mut pt_set = HashSet::with_capacity(9);
    for &(x, y) in p8 {
        if y == 0 || !pt_set.insert((x, y)) {
            return None;
        }
    }
    // Compute Q_9 = -[9]^{-1} (P_1 + ... + P_8)
    let mut sum_p = Pt::Inf;
    for &(x, y) in p8 {
        sum_p = curve.add_c(sum_p, Pt::Aff { x, y }, cnt);
    }
    let inv9 = mod_inv_any(9, curve.n)?;
    let q9_pt = curve.neg(curve.scalar_mul_c(sum_p, inv9, cnt));
    let Pt::Aff { x: x9, y: y9 } = q9_pt else {
        return None;
    };
    if y9 == 0 {
        return None;
    }

    let mut q_pts = Vec::with_capacity(9);
    let mut q_ptset = HashSet::with_capacity(9);
    for &(x, y) in p8 {
        let qi = curve.add_c(Pt::Aff { x, y }, q9_pt, cnt);
        let Pt::Aff { x: qx, y: qy } = qi else {
            return None;
        };
        if qx == x9 || !q_ptset.insert((qx, qy)) {
            return None;
        }
        q_pts.push((qx, qy));
    }
    if !q_ptset.insert((x9, y9)) {
        return None;
    }
    q_pts.push((x9, y9));

    // 9 monomials of plane cubics modulo C_0 (omitting X^3):
    let exps: [(u64, u64); 9] = [
        (0, 3),
        (1, 2),
        (2, 1),
        (0, 2),
        (2, 0),
        (1, 1),
        (0, 1),
        (1, 0),
        (0, 0),
    ];
    let mut mat = [[0u64; 9]; 9];
    for (r_idx, &(qx, qy)) in q_pts.iter().enumerate() {
        for (c_idx, &(ex, ey)) in exps.iter().enumerate() {
            let px = fp_pow_c(qx, ex, p, cnt);
            let py = fp_pow_c(qy, ey, p, cnt);
            mat[r_idx][c_idx] = fp_mul_c(px, py, p, cnt);
        }
    }

    // RREF of 9x9 Cayley-Bacharach matrix (must have rank 8)
    let mut r = 0usize;
    let mut pivs = Vec::with_capacity(8);
    for col in 0..9 {
        let Some(piv) = (r..9).find(|&i| mat[i][col] != 0) else {
            continue;
        };
        mat.swap(r, piv);
        let iv = fp_inv_c(mat[r][col], p, cnt);
        for val in mat[r].iter_mut().skip(col) {
            *val = fp_mul_c(*val, iv, p, cnt);
        }
        let piv_row = mat[r];
        for (i, row) in mat.iter_mut().enumerate() {
            if i != r && row[col] != 0 {
                let f = row[col];
                for (val, &pv) in row.iter_mut().zip(piv_row.iter()).skip(col) {
                    let prod = fp_mul_c(f, pv, p, cnt);
                    *val = fp_sub(*val, prod, p);
                }
            }
        }
        pivs.push(col);
        r += 1;
    }
    if r != 8 {
        return None;
    }
    let free_col = (0..9).find(|c| !pivs.contains(c))?;
    let mut c_inf = [0u64; 9];
    c_inf[free_col] = 1;
    for (idx, &pc) in pivs.iter().enumerate() {
        c_inf[pc] = fp_neg(mat[idx][free_col], p);
    }

    // Shift pencil C_0 + t * C_inf to Q_9 = (x9, y9): X = x9 + u, Y = y9 + v
    let mut c_uv: Vec<Vec<PolyFp>> = (0..4)
        .map(|_| (0..4).map(|_| PolyFp::zero(p)).collect())
        .collect();
    let mut add_monom = |coeff_t: PolyFp, ex: usize, ey: usize, cnt: &mut FpmCounter| {
        for (du, row_du) in c_uv.iter_mut().enumerate().take(ex + 1) {
            let cu = fp_mul_c(
                binom_u64(ex, du) % p,
                fp_pow_c(x9, (ex - du) as u64, p, cnt),
                p,
                cnt,
            );
            for (dv, cell) in row_du.iter_mut().enumerate().take(ey + 1) {
                let cv = fp_mul_c(
                    binom_u64(ey, dv) % p,
                    fp_pow_c(y9, (ey - dv) as u64, p, cnt),
                    p,
                    cnt,
                );
                let w = fp_mul_c(cu, cv, p, cnt);
                let term = coeff_t.scale_c(w, cnt);
                *cell = cell.add(&term);
            }
        }
    };
    add_monom(PolyFp::constant(1, p), 0, 2, cnt);
    add_monom(PolyFp::constant(fp_neg(1, p), p), 3, 0, cnt);
    add_monom(PolyFp::constant(fp_neg(curve.a, p), p), 1, 0, cnt);
    add_monom(PolyFp::constant(fp_neg(curve.b, p), p), 0, 0, cnt);
    for (&cv, &(ex, ey)) in c_inf.iter().zip(exps.iter()) {
        if cv != 0 {
            add_monom(PolyFp::from_vec(vec![0, cv], p), ex as usize, ey as usize, cnt);
        }
    }
    if !c_uv[0][0].is_zero() {
        return None;
    }

    let alpha_t = c_uv[1][0].clone();
    let beta_t = c_uv[0][1].clone();
    if beta_t.coeff(0) == 0 {
        return None;
    }

    // Substitute beta(t)*v = vhat - alpha(t)*u, clearing beta(t)^3:
    let mut g_uv: Vec<Vec<PolyFp>> = (0..4)
        .map(|_| (0..4).map(|_| PolyFp::zero(p)).collect())
        .collect();
    let neg_alpha = alpha_t.scale(fp_neg(1, p));
    for du in 0..4 {
        for dv in 0..4 {
            if du + dv == 0 || du + dv > 3 || c_uv[du][dv].is_zero() {
                continue;
            }
            let base = c_uv[du][dv].mul_c(&beta_t.pow_c((3 - dv) as u32, cnt), cnt);
            for j in 0..=dv {
                let term = base
                    .mul_c(&neg_alpha.pow_c((dv - j) as u32, cnt), cnt)
                    .scale_c(binom_u64(dv, j) % p, cnt);
                g_uv[du + dv - j][j] = g_uv[du + dv - j][j].add(&term);
            }
        }
    }

    let f2 = [g_uv[2][0].clone(), g_uv[1][1].clone(), g_uv[0][2].clone()];
    let f3 = [
        g_uv[3][0].clone(),
        g_uv[2][1].clone(),
        g_uv[1][2].clone(),
        g_uv[0][3].clone(),
    ];
    let mut q: Vec<PolyFp> = (0..5).map(|_| PolyFp::zero(p)).collect();
    for i in 0..3 {
        for j in 0..3 {
            let pr = f2[i].mul_c(&f2[j], cnt);
            q[i + j] = q[i + j].add(&pr);
        }
    }
    let m4b3 = beta_t.pow_c(3, cnt).scale(fp_neg(4 % p, p));
    for k in 0..4 {
        let pr = m4b3.mul_c(&f3[k], cnt);
        q[k + 1] = q[k + 1].add(&pr);
    }

    let a0 = f2[0].clone();
    if a0.is_zero() {
        return None;
    }
    let a0_sq = a0.mul_c(&a0, cnt);
    let c2 = q[2].clone();
    let c4 = q[1].mul_c(&q[3], cnt).sub(&a0_sq.mul_c(&q[4], cnt).scale_c(4 % p, cnt));
    let c6 = a0_sq
        .mul_c(&q[3].mul_c(&q[3], cnt), cnt)
        .sub(&a0_sq.mul_c(&q[2].mul_c(&q[4], cnt), cnt).scale_c(4 % p, cnt))
        .add(&q[1].mul_c(&q[1], cnt).mul_c(&q[4], cnt));

    let inv3 = fp_inv_c(3 % p, p, cnt);
    let inv27 = fp_inv_c(27 % p, p, cnt);
    let c2_sq = c2.mul_c(&c2, cnt);
    let a_raw = c4.sub(&c2_sq.scale_c(inv3, cnt));
    let b_raw = c6
        .sub(&c2.mul_c(&c4, cnt).scale_c(inv3, cnt))
        .add(&c2_sq.mul_c(&c2, cnt).scale_c(fp_mul_c(2 % p, inv27, p, cnt), cnt));

    let beta4 = beta_t.pow_c(4, cnt);
    let beta6 = beta_t.pow_c(6, cnt);
    let beta8 = beta4.mul_c(&beta4, cnt);
    let beta12 = beta6.mul_c(&beta6, cnt);

    let a_poly_unnorm = a_raw.div_exact_c(&beta8, cnt)?;
    let b_poly_unnorm = b_raw.div_exact_c(&beta12, cnt)?;
    if a_poly_unnorm.deg() > 4 || b_poly_unnorm.deg() > 6 {
        return None;
    }
    if a_poly_unnorm.coeff(0) == 0 || b_poly_unnorm.coeff(0) == 0 {
        return None;
    }

    // Normalize Weierstrass scaling u_0 at t = 0 so a_norm(0) = A, b_norm(0) = B
    let num_u0 = fp_mul_c(b_poly_unnorm.coeff(0), curve.a, p, cnt);
    let den_u0 = fp_mul_c(a_poly_unnorm.coeff(0), curve.b, p, cnt);
    let u0_sq = fp_mul_c(num_u0, fp_inv_c(den_u0, p, cnt), p, cnt);
    let u0 = fp_sqrt(u0_sq, p)?;
    if u0 == 0 {
        return None;
    }
    let mut inv_u0 = fp_inv_c(u0, p, cnt);
    let a_norm = a_poly_unnorm.scale_c(fp_pow_c(inv_u0, 4, p, cnt), cnt);
    let b_norm = b_poly_unnorm.scale_c(fp_pow_c(inv_u0, 6, p, cnt), cnt);
    if a_norm.coeff(0) != curve.a || b_norm.coeff(0) != curve.b {
        return None;
    }
    if !is_non_isotrivial(&a_norm, &b_norm) {
        return None;
    }

    // Map each base point Q_1..Q_8 to its exact degree-(2,3) Weierstrass polynomial section!
    let c2_p = a0_sq.mul_c(&q[2], cnt).scale_c(4 % p, cnt).sub(&q[1].mul_c(&q[1], cnt));
    let c1_p = a0_sq.mul_c(&q[3], cnt).scale_c(4 % p, cnt);
    let beta3_2 = beta_t.pow_c(3, cnt).scale(2 % p);
    let neg2_a0 = a0.scale(fp_neg(2 % p, p));
    let two_a0_sq = a0_sq.scale(2 % p);
    let four_a0_sq = a0_sq.scale(4 % p);
    let two_q1 = q[1].scale(2 % p);
    let four_a0 = a0.scale(4 % p);

    let mut sections = Vec::with_capacity(8);
    for (idx, &(qx, qy)) in q_pts[0..8].iter().enumerate() {
        let ui = fp_sub(qx, x9, p);
        let vi = fp_sub(qy, y9, p);
        let u_poly = PolyFp::constant(ui, p);
        let vhat = alpha_t.scale_c(ui, cnt).add(&beta_t.scale_c(vi, cnt));
        let s_r = RatFp::new_c(vhat.clone(), u_poly.clone(), cnt);
        let u_r = RatFp::from_poly(u_poly);
        let vhat_r = RatFp::from_poly(vhat);

        let s_sq = s_r.mul_c(&s_r, cnt);
        let f2_r = RatFp::from_poly(f2[0].clone())
            .add_c(&RatFp::from_poly(f2[1].clone()).mul_c(&s_r, cnt), cnt)
            .add_c(&RatFp::from_poly(f2[2].clone()).mul_c(&s_sq, cnt), cnt);
        let w_r = RatFp::from_poly(beta3_2.clone())
            .mul_c(&vhat_r, cnt)
            .div_c(&u_r.mul_c(&u_r, cnt), cnt)
            .add_c(&f2_r, cnt);

        let num_m = RatFp::from_poly(neg2_a0.clone())
            .mul_c(&w_r, cnt)
            .add_c(&RatFp::from_poly(two_a0_sq.clone()), cnt)
            .add_c(&RatFp::from_poly(q[1].clone()).mul_c(&s_r, cnt), cnt);
        let m_r = num_m.div_c(&s_sq, cnt);
        let x_sh_r = m_r.add_c(&RatFp::from_poly(c2.scale_c(inv3, cnt)), cnt);
        if x_sh_r.den != PolyFp::constant(1, p) {
            return None;
        }
        let x_un = x_sh_r.num.div_exact_c(&beta4, cnt)?;
        let x_poly = x_un.scale_c(fp_pow_c(inv_u0, 2, p, cnt), cnt);

        let t1 = RatFp::from_poly(four_a0_sq.clone())
            .mul_c(&m_r, cnt)
            .add_c(&RatFp::from_poly(c2_p.clone()), cnt)
            .mul_c(&RatFp::from_poly(PolyFp::constant(2 % p, p)), cnt);
        let t2 = s_r.mul_c(
            &RatFp::from_poly(two_q1.clone())
                .mul_c(&m_r, cnt)
                .add_c(&RatFp::from_poly(c1_p.clone()), cnt),
            cnt,
        );
        let y_cub_r = t1
            .add_c(&t2, cnt)
            .div_c(&RatFp::from_poly(four_a0.clone()).mul_c(&s_r, cnt), cnt);
        if y_cub_r.den != PolyFp::constant(1, p) {
            return None;
        }
        let y_un = y_cub_r.num.div_exact_c(&beta6, cnt)?;
        let mut y_poly = y_un.scale_c(fp_pow_c(inv_u0, 3, p, cnt), cnt);

        if idx == 0 && x_poly.coeff(0) == p8[0].0 && y_poly.coeff(0) == fp_neg(p8[0].1, p) {
            inv_u0 = fp_neg(inv_u0, p);
            y_poly = y_poly.scale(fp_neg(1, p));
        }
        let sec = PolySection { x: x_poly, y: y_poly };
        if !verify_poly_section(&a_norm, &b_norm, &sec, p8[idx]) {
            return None;
        }
        sections.push(sec);
    }

    let disc = a_norm.pow(3).scale(4 % p).add(&b_norm.pow(2).scale(27 % p));
    let is_smooth_12i1 = disc.deg() == 12 && disc.gcd(&disc.deriv()) == PolyFp::constant(1, p);

    let mut surf10 = [0u64; 10];
    for (i, slot) in surf10.iter_mut().enumerate().take(4) {
        *slot = a_norm.coeff(i + 1);
    }
    for (i, slot) in surf10.iter_mut().skip(4).enumerate().take(6) {
        *slot = b_norm.coeff(i + 1);
    }

    Some(SurfaceLiftK8 {
        a_poly: a_norm,
        b_poly: b_norm,
        surf10,
        sections,
        q9: (x9, y9),
        is_smooth_12i1,
    })
}

/// Exact `O(deg^2 log p)` univariate-GCD solver finding ALL degree-`(2, 3)` polynomial sections
/// `(X(t), Y(t))` on `(a_poly, b_poly)` specializing at `t = 0` to `pt = (x, y)`.
pub fn solve_sections_through_point_c(
    curve: &CurveFp,
    a_poly: &PolyFp,
    b_poly: &PolyFp,
    pt: (u64, u64),
    cnt: &mut FpmCounter,
) -> Vec<PolySection> {
    let p = curve.p;
    let (x, y) = pt;
    if y == 0 {
        return Vec::new();
    }
    let (a1, a2, a3, a4) = (a_poly.coeff(1), a_poly.coeff(2), a_poly.coeff(3), a_poly.coeff(4));
    let (b1, b2, b3, b4, b5, b6) = (
        b_poly.coeff(1),
        b_poly.coeff(2),
        b_poly.coeff(3),
        b_poly.coeff(4),
        b_poly.coeff(5),
        b_poly.coeff(6),
    );
    let inv2y = fp_inv_c(fp_add(y, y, p), p, cnt);
    let cx = fp_add(fp_mul_c(3 % p, fp_mul_c(x, x, p, cnt), p, cnt), curve.a, p);
    let m2 = fp_mul_c(cx, inv2y, p, cnt);
    let alpha_r4 = fp_sub(fp_mul_c(m2, m2, p, cnt), fp_mul_c(3 % p, x, p, cnt), p);

    // Polynomials in U_1 = u_1:
    let u1_p = PolyFp::from_vec(vec![0, 1], p);
    let u1_2 = PolyFp::from_vec(vec![0, 0, 1], p);
    let u1_3 = PolyFp::from_vec(vec![0, 0, 0, 1], p);

    // v1(u1) = ((cx)*u1 + (a1*x + b1)) * inv2y
    let v1_c0 = fp_add(fp_mul_c(a1, x, p, cnt), b1, p);
    let v1_p = PolyFp::from_vec(vec![v1_c0, cx], p).scale_c(inv2y, cnt);

    // c2_0(u1) = (3*x*u1^2 + a1*u1 + (a2*x + b2) - v1(u1)^2) * inv2y
    let g2_no_u2 = PolyFp::from_vec(
        vec![fp_add(fp_mul_c(a2, x, p, cnt), b2, p), a1, fp_mul_c(3 % p, x, p, cnt)],
        p,
    );
    let c2_0 = g2_no_u2.sub(&v1_p.mul_c(&v1_p, cnt)).scale_c(inv2y, cnt);

    // m3(u1) = (6*x*u1 + a1 - 2*m2*v1(u1)) * inv2y
    let m3_lin = PolyFp::from_vec(vec![a1, fp_mul_c(6 % p, x, p, cnt)], p)
        .sub(&v1_p.scale_c(fp_mul_c(2 % p, m2, p, cnt), cnt))
        .scale_c(inv2y, cnt);

    // c3_0(u1) = (u1^3 + a2*u1 + (a3*x + b3) - 2*v1(u1)*c2_0(u1)) * inv2y
    let g3_no_u2 = PolyFp::from_vec(
        vec![fp_add(fp_mul_c(a3, x, p, cnt), b3, p), a2, 0, 1],
        p,
    );
    let c3_0 = g3_no_u2
        .sub(&v1_p.mul_c(&c2_0, cnt).scale_c(2 % p, cnt))
        .scale_c(inv2y, cnt);

    // B4(u1) = 2*m2*c2_0 + 2*v1*m3 - 3*u1^2 - a2
    let b4_p = c2_0
        .scale_c(fp_mul_c(2 % p, m2, p, cnt), cnt)
        .add(&v1_p.mul_c(&m3_lin, cnt).scale_c(2 % p, cnt))
        .sub(&u1_2.scale(3 % p))
        .sub(&PolyFp::constant(a2, p));

    // C4_0(u1) = c2_0^2 + 2*v1*c3_0 - a3*u1 - (a4*x + b4)
    let c4_0_p = c2_0
        .mul_c(&c2_0, cnt)
        .add(&v1_p.mul_c(&c3_0, cnt).scale_c(2 % p, cnt))
        .sub(&u1_p.scale(a3))
        .sub(&PolyFp::constant(fp_add(fp_mul_c(a4, x, p, cnt), b4, p), p));

    // A5(u1) = 2*m2*m3 - 3*u1
    let a5_p = m3_lin
        .scale_c(fp_mul_c(2 % p, m2, p, cnt), cnt)
        .sub(&u1_p.scale(3 % p));

    // B5(u1) = 2*(m2*c3_0 + c2_0*m3) - a3
    let b5_p = c3_0
        .scale_c(m2, cnt)
        .add(&c2_0.mul_c(&m3_lin, cnt))
        .scale_c(2 % p, cnt)
        .sub(&PolyFp::constant(a3, p));

    // C5_0(u1) = 2*c2_0*c3_0 - a4*u1 - b5
    let c5_0_p = c2_0
        .mul_c(&c3_0, cnt)
        .scale_c(2 % p, cnt)
        .sub(&u1_p.scale(a4))
        .sub(&PolyFp::constant(b5, p));

    // L1(u1)*u2 + L0(u1) = 0
    let l1_p = b5_p.scale_c(alpha_r4, cnt).sub(&a5_p.mul_c(&b4_p, cnt));
    let l0_p = c5_0_p.scale_c(alpha_r4, cnt).sub(&a5_p.mul_c(&c4_0_p, cnt));

    let mut cand_u1 = Vec::new();
    if !l1_p.is_zero() {
        let l0_2 = l0_p.mul_c(&l0_p, cnt);
        let l0_3 = l0_2.mul_c(&l0_p, cnt);
        let l1_2 = l1_p.mul_c(&l1_p, cnt);
        let l1_3 = l1_2.mul_c(&l1_p, cnt);
        let l0_l1 = l0_p.mul_c(&l1_p, cnt);

        let p_r4 = l0_2
            .scale_c(alpha_r4, cnt)
            .sub(&b4_p.mul_c(&l0_l1, cnt))
            .add(&c4_0_p.mul_c(&l1_2, cnt));
        let v3_num = c3_0.mul_c(&l1_p, cnt).sub(&m3_lin.mul_c(&l0_p, cnt));
        let p_r6 = l1_p
            .mul_c(&v3_num.mul_c(&v3_num, cnt), cnt)
            .add(&l0_3)
            .add(&l0_p.mul_c(&l1_2, cnt).scale_c(a4, cnt))
            .sub(&l1_3.scale_c(b6, cnt));

        let g = p_r4.gcd_c(&p_r6, cnt);
        cand_u1.extend(g.roots_fp_c(cnt));
        cand_u1.extend(l1_p.roots_fp_c(cnt));
    } else if l0_p.is_zero() {
        for u1 in 0..p {
            cand_u1.push(u1);
        }
    } else {
        cand_u1.extend(l0_p.roots_fp_c(cnt));
    }
    let _ = u1_3;
    cand_u1.sort_unstable();
    cand_u1.dedup();

    let mut out = Vec::new();
    for u1 in cand_u1 {
        let l1_val = l1_p.eval_c(u1, cnt);
        let l0_val = l0_p.eval_c(u1, cnt);
        let mut cand_u2 = Vec::new();
        if l1_val != 0 {
            let inv_l1 = fp_inv_c(l1_val, p, cnt);
            cand_u2.push(fp_mul_c(fp_neg(l0_val, p), inv_l1, p, cnt));
        } else if l0_val == 0 {
            // Solve quadratic alpha_r4 * u2^2 + B4(u1) * u2 + C4_0(u1) = 0
            let b4_v = b4_p.eval_c(u1, cnt);
            let c4_v = c4_0_p.eval_c(u1, cnt);
            if alpha_r4 != 0 {
                let disc_q = fp_sub(
                    fp_mul_c(b4_v, b4_v, p, cnt),
                    fp_mul_c(fp_mul_c(4 % p, alpha_r4, p, cnt), c4_v, p, cnt),
                    p,
                );
                if let Some(sq) = fp_sqrt(disc_q, p) {
                    let inv2a = fp_inv_c(fp_add(alpha_r4, alpha_r4, p), p, cnt);
                    cand_u2.push(fp_mul_c(fp_add(fp_neg(b4_v, p), sq, p), inv2a, p, cnt));
                    let r2 = fp_mul_c(fp_sub(fp_neg(b4_v, p), sq, p), inv2a, p, cnt);
                    if !cand_u2.contains(&r2) {
                        cand_u2.push(r2);
                    }
                }
            } else if b4_v != 0 {
                cand_u2.push(fp_mul_c(fp_neg(c4_v, p), fp_inv_c(b4_v, p, cnt), p, cnt));
            }
        }

        for u2 in cand_u2 {
            let v1_v = v1_p.eval_c(u1, cnt);
            let v2_v = fp_add(fp_mul_c(m2, u2, p, cnt), c2_0.eval_c(u1, cnt), p);
            let v3_v = fp_add(
                fp_mul_c(m3_lin.eval_c(u1, cnt), u2, p, cnt),
                c3_0.eval_c(u1, cnt),
                p,
            );
            let sec = PolySection {
                x: PolyFp::from_vec(vec![x, u1, u2], p),
                y: PolyFp::from_vec(vec![y, v1_v, v2_v, v3_v], p),
            };
            // Counted polynomial verification Y^2 == X^3 + a X + b
            let lhs = sec.y.mul_c(&sec.y, cnt);
            let x2_p = sec.x.mul_c(&sec.x, cnt);
            let x3_p = x2_p.mul_c(&sec.x, cnt);
            let rhs = x3_p.add(&a_poly.mul_c(&sec.x, cnt)).add(b_poly);
            if lhs == rhs {
                out.push(sec);
            }
        }
    }
    out
}

/// Exact intersection multiplicity `(s_A . s_B)` of two distinct degree-`(2, 3)` polynomial sections
/// on a smooth `12-I_1` rational elliptic surface (finite `t` + `t = infinity`).
pub fn section_intersection_number(s_a: &PolySection, s_b: &PolySection) -> i64 {
    let p = s_a.x.p;
    let dx = s_a.x.sub(&s_b.x);
    let dy = s_a.y.sub(&s_b.y);
    let g_fin = dx.gcd(&dy);
    let fin_mult = if g_fin.is_zero() { 0 } else { g_fin.deg() as i64 };

    // At t = infinity: s = 1/t, X_inf(s) = s^2 X(1/s), Y_inf(s) = s^3 Y(1/s) at s = 0
    let xa_inf = [s_a.x.coeff(2), s_a.x.coeff(1), s_a.x.coeff(0)];
    let xb_inf = [s_b.x.coeff(2), s_b.x.coeff(1), s_b.x.coeff(0)];
    let ya_inf = [s_a.y.coeff(3), s_a.y.coeff(2), s_a.y.coeff(1), s_a.y.coeff(0)];
    let yb_inf = [s_b.y.coeff(3), s_b.y.coeff(2), s_b.y.coeff(1), s_b.y.coeff(0)];

    let mut ord_dx = 99i64;
    for k in 0..3 {
        if fp_sub(xa_inf[k], xb_inf[k], p) != 0 {
            ord_dx = k as i64;
            break;
        }
    }
    let mut ord_dy = 99i64;
    for k in 0..4 {
        if fp_sub(ya_inf[k], yb_inf[k], p) != 0 {
            ord_dy = k as i64;
            break;
        }
    }
    let inf_mult = ord_dx.min(ord_dy);
    fin_mult + if inf_mult == 99 { 0 } else { inf_mult }
}

/// Compute Shioda `E_8` height-pairing Gram matrix `<s_i, s_j>_{E_8}` for `m` sections on a smooth `12-I_1` surface.
pub fn shioda_e8_gram_matrix(sections: &[PolySection]) -> Vec<Vec<i64>> {
    let m = sections.len();
    let mut g = vec![vec![0i64; m]; m];
    for i in 0..m {
        g[i][i] = 2;
        for j in (i + 1)..m {
            let val = if sections[i].x == sections[j].x {
                if sections[i].y == sections[j].y { 2 } else { -2 }
            } else {
                1 - section_intersection_number(&sections[i], &sections[j])
            };
            g[i][j] = val;
            g[j][i] = val;
        }
    }
    g
}

#[derive(Clone, Copy, Debug)]
struct Frac {
    num: i128,
    den: i128,
}

impl Frac {
    fn new(mut num: i128, mut den: i128) -> Self {
        assert!(den != 0);
        if den < 0 {
            num = -num;
            den = -den;
        }
        if num == 0 {
            return Self { num: 0, den: 1 };
        }
        let g = gcd_i128(num, den);
        Self { num: num / g, den: den / g }
    }
    fn from_i(v: i64) -> Self {
        Self { num: v as i128, den: 1 }
    }
    fn sub(self, r: Self) -> Self {
        Self::new(self.num * r.den - r.num * self.den, self.den * r.den)
    }
    fn mul(self, r: Self) -> Self {
        Self::new(self.num * r.num, self.den * r.den)
    }
    fn div(self, r: Self) -> Self {
        Self::new(self.num * r.den, self.den * r.num)
    }
}

fn pic_dot(u: &[Frac; 10], v: &[Frac; 10]) -> Frac {
    let mut acc = u[0].mul(v[0]);
    for idx in 1..10 {
        acc = acc.sub(u[idx].mul(v[idx]));
    }
    acc
}

/// Exact cleared-denominator Shioda canonical height-pairing Gram matrix `<s_a, s_b>_{MW}`
/// valid on ALL cubic-pencil rational elliptic surfaces (both smooth `12-I_1` and reducible-fiber
/// ADE surfaces where collinear base-point triples `Q_i + Q_j + Q_k = O` span vertical `(-2)`-curves!).
pub fn shioda_general_gram_cleared(
    curve: &CurveFp,
    p8: &[(u64, u64); 8],
    q9: (u64, u64),
    opt_root9: Option<&E8Root>,
) -> Vec<Vec<i64>> {
    let q9_pt = Pt::Aff { x: q9.0, y: q9.1 };
    let mut q_pts = [Pt::Inf; 9];
    for (i, &(px, py)) in p8.iter().enumerate() {
        q_pts[i] = curve.add(Pt::Aff { x: px, y: py }, q9_pt);
    }
    q_pts[8] = q9_pt;

    let mut gs: Vec<([Frac; 10], Frac)> = Vec::new();
    let mut push_gs = |raw: [i64; 10]| {
        let mut v = [Frac::from_i(0); 10];
        for (slot, &rv) in v.iter_mut().zip(raw.iter()) {
            *slot = Frac::from_i(rv);
        }
        for (b, bb) in &gs {
            let c = pic_dot(&v, b).div(*bb);
            for (vi, bi) in v.iter_mut().zip(b.iter()) {
                *vi = vi.sub(c.mul(*bi));
            }
        }
        let vv = pic_dot(&v, &v);
        if vv.num != 0 {
            gs.push((v, vv));
        }
    };

    // O = E_9 and F = 3H - sum_{m=1}^9 E_m
    push_gs([0, 0, 0, 0, 0, 0, 0, 0, 0, 1]);
    push_gs([3, -1, -1, -1, -1, -1, -1, -1, -1, -1]);

    // All vertical (-2)-curves from collinear triples Q_i + Q_j + Q_k == O_E
    for i in 0..9 {
        for j in (i + 1)..9 {
            let pij = curve.add(q_pts[i], q_pts[j]);
            for (k, &qk) in q_pts.iter().enumerate().skip(j + 1) {
                if curve.add(pij, qk) == Pt::Inf {
                    let mut v = [0i64; 10];
                    v[0] = 1;
                    v[i + 1] = -1;
                    v[j + 1] = -1;
                    v[k + 1] = -1;
                    push_gs(v);
                }
            }
        }
    }

    let mut divs: Vec<[i64; 10]> = Vec::with_capacity(9);
    for j in 0..8 {
        let mut d = [0i64; 10];
        d[j + 1] = 1;
        divs.push(d);
    }
    if let Some(rt) = opt_root9 {
        let mut d9 = [0i64; 10];
        d9[0] = rt.d;
        for (slot, &mj) in d9[1..9].iter_mut().zip(rt.m.iter()) {
            *slot = -mj;
        }
        divs.push(d9);
    }

    let proj = |raw: &[i64; 10]| -> [Frac; 10] {
        let mut v = [Frac::from_i(0); 10];
        for (slot, &rv) in v.iter_mut().zip(raw.iter()) {
            *slot = Frac::from_i(rv);
        }
        for (b, bb) in &gs {
            let c = pic_dot(&v, b).div(*bb);
            for (vi, bi) in v.iter_mut().zip(b.iter()) {
                *vi = vi.sub(c.mul(*bi));
            }
        }
        v
    };

    let p_divs: Vec<[Frac; 10]> = divs.iter().map(proj).collect();
    let m = p_divs.len();
    let mut g_frac = vec![vec![Frac::from_i(0); m]; m];
    let mut lcm_den = 1i128;
    for a in 0..m {
        for b in 0..m {
            let neg_dot = Frac::from_i(0).sub(pic_dot(&p_divs[a], &p_divs[b]));
            g_frac[a][b] = neg_dot;
            lcm_den = (lcm_den / gcd_i128(lcm_den, neg_dot.den)) * neg_dot.den;
        }
    }

    let mut out = vec![vec![0i64; m]; m];
    for a in 0..m {
        for b in 0..m {
            out[a][b] = (g_frac[a][b].num * (lcm_den / g_frac[a][b].den)) as i64;
        }
    }
    out
}

/// Exact fraction-free Bareiss rank, determinant, and primitive integer kernel vector for an `m x m` integer matrix.
pub fn exact_integer_rank_det_kernel(mat_in: &[Vec<i64>]) -> (usize, i128, Option<Vec<i64>>) {
    let n = mat_in.len();
    if n == 0 {
        return (0, 1, None);
    }
    // Exact determinant via Bareiss on square n x n
    let mut b: Vec<Vec<i128>> = mat_in
        .iter()
        .map(|r| r.iter().map(|&x| x as i128).collect())
        .collect();
    let mut sign = 1i128;
    let mut prev_piv = 1i128;
    let mut full_det = 1i128;
    let mut det_zero = false;
    for k in 0..n {
        let Some(piv) = (k..n).find(|&i| b[i][k] != 0) else {
            det_zero = true;
            full_det = 0;
            break;
        };
        if piv != k {
            b.swap(k, piv);
            sign = -sign;
        }
        let pk = b[k][k];
        for i in (k + 1)..n {
            for j in (k + 1)..n {
                b[i][j] = (pk * b[i][j] - b[i][k] * b[k][j]) / prev_piv;
            }
            b[i][k] = 0;
        }
        prev_piv = pk;
        if k + 1 == n {
            full_det = sign * pk;
        }
    }
    let _ = det_zero;

    // Exact rational/fraction-free RREF for rank and 1D/first integer kernel vector
    let mut m: Vec<Vec<i128>> = mat_in
        .iter()
        .map(|r| r.iter().map(|&x| x as i128).collect())
        .collect();
    let mut r = 0usize;
    let mut piv_cols = Vec::new();
    for col in 0..n {
        if r >= n {
            break;
        }
        let Some(piv) = (r..n).find(|&i| m[i][col] != 0) else {
            continue;
        };
        m.swap(r, piv);
        if m[r][col] < 0 {
            for v in &mut m[r] {
                *v = -*v;
            }
        }
        let pv = m[r][col];
        let piv_row = m[r].clone();
        for (i, row) in m.iter_mut().enumerate() {
            if i != r && row[col] != 0 {
                let f = row[col];
                for (c, val) in row.iter_mut().enumerate() {
                    *val = *val * pv - f * piv_row[c];
                }
                let g = row.iter().fold(0i128, |acc, &x| gcd_i128(acc, x));
                if g > 1 {
                    for val in row.iter_mut() {
                        *val /= g;
                    }
                }
            }
        }
        piv_cols.push(col);
        r += 1;
    }

    if r == n {
        return (r, full_det, None);
    }

    let free_col = (0..n).find(|c| !piv_cols.contains(c)).unwrap();
    // Each pivot row idx has m[idx][piv_cols[idx]] * x_{piv} + m[idx][free_col] * x_{free} = 0
    let mut lcm_piv = 1i128;
    for idx in 0..r {
        let pv = m[idx][piv_cols[idx]].abs();
        lcm_piv = (lcm_piv / gcd_i128(lcm_piv, pv)) * pv;
    }
    let mut ker = vec![0i128; n];
    ker[free_col] = lcm_piv;
    for idx in 0..r {
        let pc = piv_cols[idx];
        let pv = m[idx][pc];
        ker[pc] = -(m[idx][free_col] * lcm_piv) / pv;
    }
    let g = ker.iter().fold(0i128, |acc, &x| gcd_i128(acc, x));
    if g > 1 {
        for x in &mut ker {
            *x /= g;
        }
    }
    // Normalize last non-zero coordinate positive
    if let Some(&last_nz) = ker.iter().rev().find(|&&x| x != 0) {
        if last_nz < 0 {
            for x in &mut ker {
                *x = -*x;
            }
        }
    }
    let ker_i64: Vec<i64> = ker.into_iter().map(|x| x as i64).collect();
    (r, 0, Some(ker_i64))
}

/// Rational point on the function-field elliptic curve `Y^2 = X^3 + a(t) X + b(t)` over `F_p(t)`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum FfPt {
    Inf,
    Aff { x: RatFp, y: RatFp },
}

pub fn ff_neg(pt: FfPt) -> FfPt {
    match pt {
        FfPt::Inf => FfPt::Inf,
        FfPt::Aff { x, y } => {
            let p = y.num.p;
            FfPt::Aff {
                x,
                y: RatFp { num: y.num.scale(fp_neg(1, p)), den: y.den },
            }
        }
    }
}

pub fn ff_add(a_poly: &PolyFp, p1: FfPt, p2: FfPt) -> FfPt {
    let p = a_poly.p;
    match (p1, p2) {
        (FfPt::Inf, q) => q,
        (q, FfPt::Inf) => q,
        (FfPt::Aff { x: x1, y: y1 }, FfPt::Aff { x: x2, y: y2 }) => {
            let lam = if x1 == x2 {
                if y1.add(&y2).num.is_zero() {
                    return FfPt::Inf;
                }
                let three = RatFp::from_poly(PolyFp::constant(3 % p, p));
                let two = RatFp::from_poly(PolyFp::constant(2 % p, p));
                let num = three.mul(&x1.mul(&x1)).add(&RatFp::from_poly(a_poly.clone()));
                let den = two.mul(&y1);
                num.div(&den)
            } else {
                y2.sub(&y1).div(&x2.sub(&x1))
            };
            let x3 = lam.mul(&lam).sub(&x1).sub(&x2);
            let y3 = lam.mul(&x1.sub(&x3)).sub(&y1);
            FfPt::Aff { x: x3, y: y3 }
        }
    }
}

pub fn ff_scalar_mul_signed(a_poly: &PolyFp, sec: &PolySection, k: i64) -> FfPt {
    if k == 0 {
        return FfPt::Inf;
    }
    let mut base = FfPt::Aff {
        x: RatFp::from_poly(sec.x.clone()),
        y: RatFp::from_poly(sec.y.clone()),
    };
    if k < 0 {
        base = ff_neg(base);
    }
    let mut exp = k.unsigned_abs();
    let mut acc = FfPt::Inf;
    while exp > 0 {
        if (exp & 1) != 0 {
            acc = ff_add(a_poly, acc, base.clone());
        }
        exp >>= 1;
        if exp > 0 {
            base = ff_add(a_poly, base.clone(), base);
        }
    }
    acc
}
