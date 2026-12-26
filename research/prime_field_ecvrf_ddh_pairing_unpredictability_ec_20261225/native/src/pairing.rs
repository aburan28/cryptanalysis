//! Exact modified Tate pairing on supersingular k = 2 curves y^2 = x^3 + x (p == 3 mod 4).
//!
//! Distortion map: phi(x, y) = (-x, i*y) over F_{p^2} = F_p[i]/(i^2 + 1).
//! Reduced modified Tate pairing: e_hat(P, Q) = f_{N, P}(phi(Q))^{(p^2 - 1) / N} in mu_N subset F_{p^2}^*.

use crate::arith::{add_mod, inv_mod, mul_mod, neg_mod, sub_mod, Fp2};
use crate::ec::{Curve, Point};

/// Evaluate line l_{T, P}(phi(R)) in F_{p^2} where phi(x_R, y_R) = (-x_R, i*y_R).
/// For y^2 = x^3 + x and T, P, R in E(F_p)[N] \ {O}, this value is provably nonzero in F_{p^2}.
fn eval_tangent_at_phi(
    curve: &Curve,
    t: (u64, u64),
    xr: u64,
    yr: u64,
    fmuls: &mut u64,
) -> (Point, Fp2) {
    let p = curve.p;
    let (xt, yt) = t;
    let xt2 = mul_mod(xt, xt, p);
    let num = add_mod(add_mod(add_mod(xt2, xt2, p), xt2, p), curve.a, p);
    let den = add_mod(yt, yt, p);
    let inv = inv_mod(den, p).expect("nonzero y_T for odd-order torsion point");
    let lam = mul_mod(num, inv, p);

    // Line: (y_Q - yt) - lam * (x_Q - xt) with x_Q = -xr, y_Q = i*yr
    // Real part: -yt - lam * (-xr - xt) = lam * (xr + xt) - yt
    // Imag part: yr
    let sum_x = add_mod(xr, xt, p);
    let re = sub_mod(mul_mod(lam, sum_x, p), yt, p);
    let line_val = Fp2 { c0: re, c1: yr };

    // Double T
    let lam2 = mul_mod(lam, lam, p);
    let x3 = sub_mod(sub_mod(lam2, xt, p), xt, p);
    let dx = sub_mod(xt, x3, p);
    let y3 = sub_mod(mul_mod(lam, dx, p), yt, p);
    *fmuls += 5;

    (Point::Affine(x3, y3), line_val)
}

fn eval_chord_at_phi(
    curve: &Curve,
    t: (u64, u64),
    pt: (u64, u64),
    xr: u64,
    yr: u64,
    fmuls: &mut u64,
) -> (Point, Fp2) {
    let p = curve.p;
    let (xt, yt) = t;
    let (xp, yp) = pt;

    if xt == xp {
        if add_mod(yt, yp, p) == 0 {
            // Vertical line at T + P = O: x_Q - xt = -xr - xt in F_p^* (eliminated by final exp)
            let re = neg_mod(add_mod(xr, xt, p), p);
            return (Point::Inf, Fp2 { c0: re, c1: 0 });
        }
        return eval_tangent_at_phi(curve, t, xr, yr, fmuls);
    }

    let num = sub_mod(yp, yt, p);
    let den = sub_mod(xp, xt, p);
    let inv = inv_mod(den, p).expect("distinct x coordinates");
    let lam = mul_mod(num, inv, p);

    let sum_x = add_mod(xr, xt, p);
    let re = sub_mod(mul_mod(lam, sum_x, p), yt, p);
    let line_val = Fp2 { c0: re, c1: yr };

    let lam2 = mul_mod(lam, lam, p);
    let x3 = sub_mod(sub_mod(lam2, xt, p), xp, p);
    let dx = sub_mod(xt, x3, p);
    let y3 = sub_mod(mul_mod(lam, dx, p), yt, p);
    *fmuls += 4;

    (Point::Affine(x3, y3), line_val)
}

/// Exact modified Tate pairing e_hat(P, R) = e_N(P, phi(R))^{(p^2 - 1) / N} in mu_N subset F_{p^2}^*.
/// Returns (pairing_value, fp_muls).
pub fn modified_tate_pairing_k2(curve: &Curve, p_pt: Point, r_pt: Point) -> (Fp2, u64) {
    debug_assert_eq!(curve.p % 4, 3);
    debug_assert_eq!(curve.a, 1);
    debug_assert_eq!(curve.b, 0);

    let mut fmuls = 0u64;
    let (Point::Affine(xp, yp), Point::Affine(xr, yr)) = (p_pt, r_pt) else {
        return (Fp2::ONE, 0);
    };

    let n = curve.n;
    let top_bit = 63 - n.leading_zeros();
    let mut t = Point::Affine(xp, yp);
    let mut f = Fp2::ONE;

    for bit in (0..top_bit).rev() {
        f = f.square(curve.p, &mut fmuls);
        if let Point::Affine(xt, yt) = t {
            let (t_next, l_val) = eval_tangent_at_phi(curve, (xt, yt), xr, yr, &mut fmuls);
            f = f.mul(l_val, curve.p, &mut fmuls);
            t = t_next;
        }
        if ((n >> bit) & 1) == 1 {
            if let Point::Affine(xt, yt) = t {
                let (t_next, l_val) =
                    eval_chord_at_phi(curve, (xt, yt), (xp, yp), xr, yr, &mut fmuls);
                // Skip multiplying by pure F_p^* vertical line on final bit if Inf, or keep exact
                if t_next != Point::Inf {
                    f = f.mul(l_val, curve.p, &mut fmuls);
                }
                t = t_next;
            }
        }
    }
    debug_assert_eq!(t, Point::Inf);

    // Final exponentiation: f^{(p^2 - 1)/N} = (f^{p - 1})^{(p + 1)/N} = (conj(f) * f^{-1})^{cofactor}
    let f_inv = f.inv(curve.p, &mut fmuls).expect("Miller value nonzero");
    let f_p_minus_1 = f.conj(curve.p).mul(f_inv, curve.p, &mut fmuls);
    let res = f_p_minus_1.pow(curve.cofactor, curve.p, &mut fmuls);
    (res, fmuls)
}

/// DDH distinguisher on k = 2 curve: checks e_hat(G, Y) == e_hat(pk, H).
pub fn pairing_ddh_verify(curve: &Curve, pk: Point, h: Point, y: Point) -> (bool, u64) {
    let (lhs, m1) = modified_tate_pairing_k2(curve, curve.g, y);
    let (rhs, m2) = modified_tate_pairing_k2(curve, pk, h);
    (lhs == rhs, m1 + m2)
}
