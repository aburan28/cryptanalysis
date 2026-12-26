//! Exact Miller's algorithm, Weil pairing, and reduced Tate pairing over E(F_{p^2}).

use crate::curve::{EcFp2, PtFp2};
use crate::field::{mul_mod, Fp2, SplitMix64};

/// Evaluate line through p1, p2 (or tangent if p1 == p2) at eval_pt, and vertical line through p1+p2.
/// Returns (line_val / vert_val) in F_{p^2}^*, or None if support collides.
fn line_over_vert(curve: &EcFp2, p1: PtFp2, p2: PtFp2, eval_pt: PtFp2) -> Option<(Fp2, PtFp2)> {
    let (ex, ey) = match eval_pt {
        PtFp2::Inf => return None,
        PtFp2::Aff(x, y) => (x, y),
    };
    let p = curve.p;
    let qnr = curve.qnr;
    match (p1, p2) {
        (PtFp2::Inf, q) | (q, PtFp2::Inf) => Some((Fp2::ONE, q)),
        (PtFp2::Aff(x1, y1), PtFp2::Aff(x2, y2)) => {
            if x1 == x2 && y1.add(y2, p).is_zero() {
                // Vertical line x - x1; sum is Inf (no vertical denominator)
                let val = ex.sub(x1, p);
                if val.is_zero() {
                    return None;
                }
                return Some((val, PtFp2::Inf));
            }
            let lam = if x1 == x2 {
                let x1_sq = x1.sq(p, qnr);
                let three_x1_sq = Fp2 {
                    c0: mul_mod(3, x1_sq.c0, p),
                    c1: mul_mod(3, x1_sq.c1, p),
                };
                let num = three_x1_sq.add(Fp2::from_fp(curve.a), p);
                let den = y1.add(y1, p);
                num.mul(den.inv(p, qnr)?, p, qnr)
            } else {
                let num = y2.sub(y1, p);
                let den = x2.sub(x1, p);
                num.mul(den.inv(p, qnr)?, p, qnr)
            };
            let x3 = lam.sq(p, qnr).sub(x1, p).sub(x2, p);
            let y3 = lam.mul(x1.sub(x3, p), p, qnr).sub(y1, p);
            // Line l(ex, ey) = (ey - y1) - lam * (ex - x1)
            let line = ey.sub(y1, p).sub(lam.mul(ex.sub(x1, p), p, qnr), p);
            // Vertical v(ex) = ex - x3
            let vert = ex.sub(x3, p);
            if line.is_zero() || vert.is_zero() {
                return None;
            }
            let ratio = line.mul(vert.inv(p, qnr)?, p, qnr);
            Some((ratio, PtFp2::Aff(x3, y3)))
        }
    }
}

/// Evaluate Miller function f_{n, P}(eval_pt) for P in E[n] (div(f_{n,P}) = n(P) - n(O)).
pub fn miller_eval(curve: &EcFp2, n: u64, pt: PtFp2, eval_pt: PtFp2) -> Option<Fp2> {
    if n == 0 || matches!(pt, PtFp2::Inf) {
        return None;
    }
    let p = curve.p;
    let qnr = curve.qnr;
    let mut f = Fp2::ONE;
    let mut t = pt;
    let bits = 64 - n.leading_zeros();
    for bit_idx in (0..(bits - 1)).rev() {
        let (ratio, next_t) = line_over_vert(curve, t, t, eval_pt)?;
        f = f.sq(p, qnr).mul(ratio, p, qnr);
        t = next_t;
        if (n >> bit_idx) & 1 == 1 {
            let (ratio2, next_t2) = line_over_vert(curve, t, pt, eval_pt)?;
            f = f.mul(ratio2, p, qnr);
            t = next_t2;
        }
    }
    Some(f)
}

/// Exact Weil pairing w_n(P, Q) = (f_{n,P}(Q + S) / f_{n,P}(S)) / (f_{n,Q}(P - S) / f_{n,Q}(-S))
/// using a random F_{p^2} shift S (so D_Q = (Q+S)-(S) and D_P = (P-S)-(-S) satisfy Weil reciprocity).
pub fn weil_pairing(
    curve: &EcFp2,
    n: u64,
    pt_p: PtFp2,
    pt_q: PtFp2,
    rng: &mut SplitMix64,
) -> Option<Fp2> {
    if matches!(pt_p, PtFp2::Inf) || matches!(pt_q, PtFp2::Inf) {
        return Some(Fp2::ONE);
    }
    let p = curve.p;
    let qnr = curve.qnr;
    for _ in 0..32 {
        let s = curve.random_point_ext(rng);
        let neg_s = curve.neg(s);
        let q_plus_s = curve.add(pt_q, s);
        let p_minus_s = curve.add(pt_p, neg_s);
        let num_a = match miller_eval(curve, n, pt_p, q_plus_s) {
            Some(v) => v,
            None => continue,
        };
        let den_a = match miller_eval(curve, n, pt_p, s) {
            Some(v) => v,
            None => continue,
        };
        let num_b = match miller_eval(curve, n, pt_q, p_minus_s) {
            Some(v) => v,
            None => continue,
        };
        let den_b = match miller_eval(curve, n, pt_q, neg_s) {
            Some(v) => v,
            None => continue,
        };
        let f_p_dq = num_a.mul(den_a.inv(p, qnr)?, p, qnr);
        let f_q_dp = num_b.mul(den_b.inv(p, qnr)?, p, qnr);
        return Some(f_p_dq.mul(f_q_dp.inv(p, qnr)?, p, qnr));
    }
    None
}

/// Reduced Tate pairing t_n(P, Q) = f_{n,P}(Q)^{(p^2 - 1) / n} on E_0(F_{p^2}) for P in E_0(F_p)[n], Q in E_0[n]^-.
/// Fast and exact: because x(Q) = -x(P) never hits any x([m]P) in E_0(F_p), support never collides.
pub fn tate_pairing_e0(curve: &EcFp2, n: u64, pt_p: PtFp2, pt_q: PtFp2) -> Option<Fp2> {
    if matches!(pt_p, PtFp2::Inf) || matches!(pt_q, PtFp2::Inf) {
        return Some(Fp2::ONE);
    }
    let p128 = curve.p as u128;
    let final_exp = (p128 * p128 - 1) / (n as u128);
    let val = miller_eval(curve, n, pt_p, pt_q)?;
    Some(val.pow_u128(final_exp, curve.p, curve.qnr))
}
