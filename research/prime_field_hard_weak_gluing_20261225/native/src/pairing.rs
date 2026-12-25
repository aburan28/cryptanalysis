use crate::curve::{EllipticCurve, Point, PointFp2};
use crate::field::{Fp2, Fp2Elem, SplitMix64};
use crate::gluing::{Divisor, GluedGenus2, MillerStepFn};
use std::collections::HashMap;

/// Evaluate a polynomial with F_p coefficients at x in F_{p^2}.
fn eval_poly_fp_at_fp2(f2: Fp2, coeffs: &[u64], x: Fp2Elem) -> Fp2Elem {
    let mut acc = f2.zero();
    for &c in coeffs.iter().rev() {
        acc = f2.add(f2.mul(acc, x), f2.from_fp(c));
    }
    acc
}

/// Evaluate a Miller step function at an affine point (x, y) in C(F_{p^2}).
fn eval_step_at_point(f2: Fp2, step: &MillerStepFn, pt: (Fp2Elem, Fp2Elem)) -> Option<Fp2Elem> {
    let (x, y) = pt;
    match step {
        MillerStepFn::Vertical(d) => {
            let val = eval_poly_fp_at_fp2(f2, d, x);
            if val == f2.zero() { None } else { Some(val) }
        }
        MillerStepFn::Reduction { d, b, a_next } => {
            let d_val = eval_poly_fp_at_fp2(f2, d, x);
            let b_val = eval_poly_fp_at_fp2(f2, b, x);
            let num = f2.mul(d_val, f2.sub(y, b_val));
            let den = eval_poly_fp_at_fp2(f2, a_next, x);
            if num == f2.zero() || den == f2.zero() {
                None
            } else {
                f2.div(num, den)
            }
        }
    }
}

type Fp2Point = (Fp2Elem, Fp2Elem);

/// Evaluate a Miller step function at an affine degree-0 divisor (A1) + (A2) - (S1) - (S2).
fn eval_step_at_div4(
    f2: Fp2,
    step: &MillerStepFn,
    pos: (Fp2Point, Fp2Point),
    neg: (Fp2Point, Fp2Point),
) -> Option<Fp2Elem> {
    let v_a1 = eval_step_at_point(f2, step, pos.0)?;
    let v_a2 = eval_step_at_point(f2, step, pos.1)?;
    let v_s1 = eval_step_at_point(f2, step, neg.0)?;
    let v_s2 = eval_step_at_point(f2, step, neg.1)?;
    f2.div(f2.mul(v_a1, v_a2), f2.mul(v_s1, v_s2))
}

/// Compute Miller function value f_{m, D_A}((A1) + (A2) - (S1) - (S2)) in F_{p^2}^*
/// for D_A in Jac(C)(F_p)[m]. Returns None if support collides with an intermediate divisor.
fn miller_eval_genus2(
    g: &GluedGenus2,
    f2: Fp2,
    d_a: Divisor,
    m: u64,
    pos: (Fp2Point, Fp2Point),
    neg: (Fp2Point, Fp2Point),
) -> Option<Fp2Elem> {
    if d_a == Divisor::Identity || m == 0 {
        return Some(f2.one());
    }
    let highest_bit = 63 - m.leading_zeros();
    let mut t = d_a;
    let mut f_val = f2.one();
    for bit in (0..highest_bit).rev() {
        let (t2, step_dbl) = g.add_with_miller(t, t);
        f_val = f2.sq(f_val);
        if let Some(step) = step_dbl {
            let v = eval_step_at_div4(f2, &step, pos, neg)?;
            f_val = f2.mul(f_val, v);
        }
        t = t2;
        if (m >> bit) & 1 == 1 {
            let (t_add, step_add) = g.add_with_miller(t, d_a);
            if let Some(step) = step_add {
                let v = eval_step_at_div4(f2, &step, pos, neg)?;
                f_val = f2.mul(f_val, v);
            }
            t = t_add;
        }
    }
    debug_assert_eq!(t, Divisor::Identity, "D_A must be m-torsion");
    Some(f_val)
}

/// Sample a random base pair (S, -S) in C(F_{p^2}) with x(S) not in F_p so (S)+(-S) ~ D_infty.
fn random_canonical_pair(
    g: &GluedGenus2,
    f2: Fp2,
    rng: &mut SplitMix64,
) -> ((Fp2Elem, Fp2Elem), (Fp2Elem, Fp2Elem)) {
    loop {
        let x = Fp2Elem {
            c0: rng.gen_range(g.fp.p),
            c1: 1 + rng.gen_range(g.fp.p - 1),
        };
        let rhs = g.eval_f6_fp2(f2, x);
        if let Some(y) = f2.sqrt(rhs)
            && y != f2.zero()
        {
            return ((x, y), (x, f2.neg(y)));
        }
    }
}

/// Preimage pair pi1^{-1}(P) on C(F_{p^2}) when u_P = (x1 - s)/mu is a square in F_{p^2}.
fn pullback1_points_fp2(
    g: &GluedGenus2,
    f2: Fp2,
    pt: PointFp2,
) -> Option<((Fp2Elem, Fp2Elem), (Fp2Elem, Fp2Elem))> {
    let PointFp2::Affine(x1, y1) = pt else {
        return None;
    };
    let u_p = f2.div(f2.sub(x1, f2.from_fp(g.s)), f2.from_fp(g.mu))?;
    let x = f2.sqrt(u_p)?;
    if x == f2.zero() {
        return None;
    }
    Some(((x, y1), (f2.neg(x), y1)))
}

/// Preimage pair pi2^{-1}(R) on C(F_{p^2}) when u_R = 1/(f1_s*(x2 - t)) is a square in F_{p^2}.
fn pullback2_points_fp2(
    g: &GluedGenus2,
    f2: Fp2,
    pt: PointFp2,
) -> Option<((Fp2Elem, Fp2Elem), (Fp2Elem, Fp2Elem))> {
    let PointFp2::Affine(x2, y2) = pt else {
        return None;
    };
    let denom = f2.mul(f2.from_fp(g.f1_s), f2.sub(x2, f2.from_fp(g.t)));
    let u_r = f2.inv(denom)?;
    let x = f2.sqrt(u_r)?;
    if x == f2.zero() {
        return None;
    }
    let v_r = f2.mul(f2.mul(f2.from_fp(g.fp.sq(g.f1_s)), y2), u_r);
    let y = f2.mul(v_r, x);
    Some(((x, y), (f2.neg(x), f2.neg(y))))
}

/// Compute the reduced genus-2 Tate pairing e_m(D_A, pi1^*(P2 - O1)) in mu_m(F_{p^2})
/// using a random shift P_rand in E1(F_{p^2}) so both pullbacks split over F_{p^2} with disjoint support.
pub fn tate_pairing_genus2_pullback1(
    g: &GluedGenus2,
    f2: Fp2,
    d_a: Divisor,
    p2: PointFp2,
    m: u64,
    rng: &mut SplitMix64,
) -> Fp2Elem {
    if d_a == Divisor::Identity || p2 == PointFp2::Infinity {
        return f2.one();
    }
    let p_u = u128::from(g.fp.p);
    let final_exp = (p_u * p_u - 1) / u128::from(m);
    for _ in 0..128 {
        let r_shift = g.e1.random_point_fp2(f2, rng);
        let p_plus = g.e1.add_fp2(f2, p2, r_shift);
        let (Some((a1, a2)), Some((b1, b2))) = (
            pullback1_points_fp2(g, f2, p_plus),
            pullback1_points_fp2(g, f2, r_shift),
        ) else {
            continue;
        };
        let (s1, s2) = random_canonical_pair(g, f2, rng);
        let (Some(v1), Some(v2)) = (
            miller_eval_genus2(g, f2, d_a, m, (a1, a2), (s1, s2)),
            miller_eval_genus2(g, f2, d_a, m, (b1, b2), (s1, s2)),
        ) else {
            continue;
        };
        if let Some(ratio) = f2.div(v1, v2) {
            return f2.pow(ratio, final_exp);
        }
    }
    panic!("tate_pairing_genus2_pullback1 failed to find disjoint shift");
}

/// Compute the reduced genus-2 Tate pairing e_m(D_A, pi2^*(R2 - O2)) in mu_m(F_{p^2}).
pub fn tate_pairing_genus2_pullback2(
    g: &GluedGenus2,
    f2: Fp2,
    d_a: Divisor,
    r2: PointFp2,
    m: u64,
    rng: &mut SplitMix64,
) -> Fp2Elem {
    if d_a == Divisor::Identity || r2 == PointFp2::Infinity {
        return f2.one();
    }
    let p_u = u128::from(g.fp.p);
    let final_exp = (p_u * p_u - 1) / u128::from(m);
    for _ in 0..128 {
        let r_shift = g.e2.random_point_fp2(f2, rng);
        let r_plus = g.e2.add_fp2(f2, r2, r_shift);
        let (Some((a1, a2)), Some((b1, b2))) = (
            pullback2_points_fp2(g, f2, r_plus),
            pullback2_points_fp2(g, f2, r_shift),
        ) else {
            continue;
        };
        let (s1, s2) = random_canonical_pair(g, f2, rng);
        let (Some(v1), Some(v2)) = (
            miller_eval_genus2(g, f2, d_a, m, (a1, a2), (s1, s2)),
            miller_eval_genus2(g, f2, d_a, m, (b1, b2), (s1, s2)),
        ) else {
            continue;
        };
        if let Some(ratio) = f2.div(v1, v2) {
            return f2.pow(ratio, final_exp);
        }
    }
    panic!("tate_pairing_genus2_pullback2 failed to find disjoint shift");
}

/// Compute the reduced genus-2 Tate pairing e_m(D_A, Phi(P2, R2)) in mu_m(F_{p^2}).
pub fn tate_pairing_genus2_phi(
    g: &GluedGenus2,
    f2: Fp2,
    d_a: Divisor,
    p2: PointFp2,
    r2: PointFp2,
    m: u64,
    rng: &mut SplitMix64,
) -> Fp2Elem {
    let e1 = tate_pairing_genus2_pullback1(g, f2, d_a, p2, m, rng);
    let e2 = tate_pairing_genus2_pullback2(g, f2, d_a, r2, m, rng);
    f2.mul(e1, e2)
}

/// Direct genus-1 elliptic Miller Tate pairing e_m(P, Q) in mu_m(F_{p^2}) on E / F_p
/// for verifying the exact Richelot square identity e(Phi(O, R1), Phi(O, R2)) = e_{E2}(R1, R2)^2!
pub fn tate_pairing_elliptic(
    e: EllipticCurve,
    f2: Fp2,
    p_pt: Point,
    q_pt: PointFp2,
    m: u64,
    rng: &mut SplitMix64,
) -> Fp2Elem {
    if p_pt == Point::Infinity || q_pt == PointFp2::Infinity {
        return f2.one();
    }
    let p_u = u128::from(e.fp.p);
    let final_exp = (p_u * p_u - 1) / u128::from(m);
    for _ in 0..64 {
        let s = e.random_point_fp2(f2, rng);
        let q_plus_s = e.add_fp2(f2, q_pt, s);
        let (PointFp2::Affine(qx, qy), PointFp2::Affine(sx, sy)) = (q_plus_s, s) else {
            continue;
        };
        if let Some(val) = miller_eval_elliptic(e, f2, p_pt, m, (qx, qy), (sx, sy)) {
            return f2.pow(val, final_exp);
        }
    }
    panic!("tate_pairing_elliptic failed to find disjoint shift");
}

fn miller_eval_elliptic(
    e: EllipticCurve,
    f2: Fp2,
    p_pt: Point,
    m: u64,
    q_eval: (Fp2Elem, Fp2Elem),
    s_eval: (Fp2Elem, Fp2Elem),
) -> Option<Fp2Elem> {
    let fp = e.fp;
    let highest_bit = 63 - m.leading_zeros();
    let mut t = p_pt;
    let mut f_val = f2.one();

    let eval_line = |p1: Point, p2: Point, pt: (Fp2Elem, Fp2Elem)| -> Option<Fp2Elem> {
        let (x, y) = pt;
        match (p1, p2) {
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 && fp.add(y1, y2) == 0 {
                    let v = f2.sub(x, f2.from_fp(x1));
                    return if v == f2.zero() { None } else { Some(v) };
                }
                let lam = if x1 == x2 {
                    let num = e.eval_rhs_deriv(x1);
                    let den = fp.add(y1, y1);
                    fp.div(num, den)?
                } else {
                    fp.div(fp.sub(y2, y1), fp.sub(x2, x1))?
                };
                // y - y1 - lam*(x - x1)
                let num = f2.sub(
                    f2.sub(y, f2.from_fp(y1)),
                    f2.mul(f2.from_fp(lam), f2.sub(x, f2.from_fp(x1))),
                );
                let x3 = fp.sub(fp.sub(fp.sub(fp.sq(lam), e.c2), x1), x2);
                let den = f2.sub(x, f2.from_fp(x3));
                if num == f2.zero() || den == f2.zero() {
                    None
                } else {
                    f2.div(num, den)
                }
            }
            _ => Some(f2.one()),
        }
    };

    for bit in (0..highest_bit).rev() {
        let vq = eval_line(t, t, q_eval)?;
        let vs = eval_line(t, t, s_eval)?;
        f_val = f2.mul(f2.sq(f_val), f2.div(vq, vs)?);
        t = e.double(t);
        if (m >> bit) & 1 == 1 {
            let vq = eval_line(t, p_pt, q_eval)?;
            let vs = eval_line(t, p_pt, s_eval)?;
            f_val = f2.mul(f_val, f2.div(vq, vs)?);
            t = e.add(t, p_pt);
        }
    }
    debug_assert_eq!(t, Point::Infinity);
    Some(f_val)
}

/// Distortion map psi(x, y) = (-x, i*y) on supersingular y^2 = x^3 - x over F_{p^2} = F_p(i), i^2 = -1.
pub fn distortion_map_ss(f2: Fp2, pt: Point) -> PointFp2 {
    match pt {
        Point::Infinity => PointFp2::Infinity,
        Point::Affine(x, y) => PointFp2::Affine(
            Fp2Elem {
                c0: f2.fp.neg(x),
                c1: 0,
            },
            Fp2Elem { c0: 0, c1: y },
        ),
    }
}

/// Exact BSGS discrete log in mu_m(F_{p^2}) for solving k_aux in MOV positive control.
pub fn bsgs_fp2(f2: Fp2, base: Fp2Elem, target: Fp2Elem, order: u64) -> Option<u64> {
    let m = (order as f64).sqrt().ceil() as u64 + 1;
    let mut table: HashMap<Fp2Elem, u64> = HashMap::with_capacity(m as usize);
    let mut cur = f2.one();
    for j in 0..m {
        table.entry(cur).or_insert(j);
        cur = f2.mul(cur, base);
    }
    let inv_base = f2.inv(base)?;
    let factor = f2.pow(inv_base, u128::from(m));
    let mut gamma = target;
    for i in 0..=m {
        if let Some(&j) = table.get(&gamma) {
            let k = (i * m + j) % order;
            if f2.pow(base, u128::from(k)) == target {
                return Some(k);
            }
        }
        gamma = f2.mul(gamma, factor);
    }
    None
}
