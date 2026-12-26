use std::collections::HashMap;

use crate::arith::{add_mod, inv_mod, mul_mod, sub_mod, Ops};
use crate::ec::{Curve, Point, PointExt};
use crate::fpext::{ExtField, FpExt};

/// Exact Miller loop evaluating f_{m, P}(S) in F_{p^k}^*.
/// Works for any P, S in E(F_{p^k}) with S not hitting any intermediate line zero/pole.
pub fn miller_eval_ext(
    curve: &Curve,
    ext: &ExtField,
    p_pt: PointExt,
    m: u64,
    s_pt: PointExt,
) -> Option<FpExt> {
    if m == 0 {
        return Some(FpExt::one());
    }
    let (sx, sy) = match s_pt {
        PointExt::Inf => return None,
        PointExt::Affine(x, y) => (x, y),
    };
    let (px, py) = match p_pt {
        PointExt::Inf => return Some(FpExt::one()),
        PointExt::Affine(x, y) => (x, y),
    };

    let mut t = p_pt;
    let mut f_num = FpExt::one();
    let mut f_den = FpExt::one();
    let bits = 64 - m.leading_zeros();

    for bit_idx in (0..(bits - 1)).rev() {
        // Square f
        f_num = ext.sq(f_num);
        f_den = ext.sq(f_den);

        // Doubling step at T
        match t {
            PointExt::Inf => {}
            PointExt::Affine(tx, ty) => {
                if ty.is_zero(ext.k) {
                    // Vertical tangent x - tx
                    let v = ext.sub(sx, tx);
                    f_num = ext.mul(f_num, v);
                    t = PointExt::Inf;
                } else {
                    let tx2 = ext.sq(tx);
                    let num = ext.add(
                        ext.scale_fp(tx2, 3 % curve.p),
                        FpExt::from_fp(curve.a, curve.p),
                    );
                    let den = ext.add(ty, ty);
                    let lam = ext.mul(num, ext.inv(den)?);
                    let x2 = ext.sub(ext.sub(ext.sq(lam), tx), tx);
                    let y2 = ext.sub(ext.mul(lam, ext.sub(tx, x2)), ty);

                    // l_{T,T}(S) = (sy - ty) - lam*(sx - tx)
                    let line = ext.sub(ext.sub(sy, ty), ext.mul(lam, ext.sub(sx, tx)));
                    // v_{2T}(S) = sx - x2
                    let vert = ext.sub(sx, x2);
                    f_num = ext.mul(f_num, line);
                    f_den = ext.mul(f_den, vert);
                    t = PointExt::Affine(x2, y2);
                }
            }
        }

        // Addition step if bit == 1
        if (m >> bit_idx) & 1 == 1 {
            match t {
                PointExt::Inf => {
                    t = p_pt;
                }
                PointExt::Affine(tx, ty) => {
                    if tx == px {
                        if ext.add(ty, py).is_zero(ext.k) {
                            // T = -P, vertical line x - px, T + P = Inf (no denominator)
                            let v = ext.sub(sx, px);
                            f_num = ext.mul(f_num, v);
                            t = PointExt::Inf;
                        } else {
                            // T = P, tangent line
                            let tx2 = ext.sq(tx);
                            let num = ext.add(
                                ext.scale_fp(tx2, 3 % curve.p),
                                FpExt::from_fp(curve.a, curve.p),
                            );
                            let den = ext.add(ty, ty);
                            let lam = ext.mul(num, ext.inv(den)?);
                            let x3 = ext.sub(ext.sub(ext.sq(lam), tx), tx);
                            let y3 = ext.sub(ext.mul(lam, ext.sub(tx, x3)), ty);
                            let line = ext.sub(ext.sub(sy, ty), ext.mul(lam, ext.sub(sx, tx)));
                            let vert = ext.sub(sx, x3);
                            f_num = ext.mul(f_num, line);
                            f_den = ext.mul(f_den, vert);
                            t = PointExt::Affine(x3, y3);
                        }
                    } else {
                        let num = ext.sub(py, ty);
                        let den = ext.sub(px, tx);
                        let lam = ext.mul(num, ext.inv(den)?);
                        let x3 = ext.sub(ext.sub(ext.sq(lam), tx), px);
                        let y3 = ext.sub(ext.mul(lam, ext.sub(tx, x3)), ty);
                        let line = ext.sub(ext.sub(sy, ty), ext.mul(lam, ext.sub(sx, tx)));
                        let vert = ext.sub(sx, x3);
                        f_num = ext.mul(f_num, line);
                        f_den = ext.mul(f_den, vert);
                        t = PointExt::Affine(x3, y3);
                    }
                }
            }
        }
    }

    if f_num.is_zero(ext.k) || f_den.is_zero(ext.k) {
        return None;
    }
    Some(ext.mul(f_num, ext.inv(f_den)?))
}

/// Reduced Tate pairing e_r(P, Q) = f_{r, P}(Q)^((p^k - 1)/r) in mu_r(F_{p^k}^*)
/// for Q disjoint from <P>.
pub fn reduced_tate_direct(
    curve: &Curve,
    ext: &ExtField,
    p_pt: PointExt,
    q_pt: PointExt,
    r: u64,
) -> Option<FpExt> {
    let raw = miller_eval_ext(curve, ext, p_pt, r, q_pt)?;
    let final_exp = (ext.order_q - 1) / (r as u128);
    Some(ext.pow_u128(raw, final_exp))
}

/// Exact divisor-shifted reduced Tate pairing valid for EVERY Q in E(F_{p^k})[r]
/// (including Q in <P>, e.g., Q = P or Q = psi(P)) using auxiliary shift S not in E(F_p):
///   e_r(P, Q) = (f_{r, P}(Q + S) / f_{r, P}(S))^((p^k - 1)/r).
pub fn reduced_tate_shifted(
    curve: &Curve,
    ext: &ExtField,
    p_pt: PointExt,
    q_pt: PointExt,
    r: u64,
    shift_s: PointExt,
) -> Option<FpExt> {
    if q_pt == PointExt::Inf || p_pt == PointExt::Inf {
        return Some(FpExt::one());
    }
    let qs = curve.add_ext(ext, q_pt, shift_s);
    let num = miller_eval_ext(curve, ext, p_pt, r, qs)?;
    let den = miller_eval_ext(curve, ext, p_pt, r, shift_s)?;
    let ratio = ext.mul(num, ext.inv(den)?);
    let final_exp = (ext.order_q - 1) / (r as u128);
    Some(ext.pow_u128(ratio, final_exp))
}

/// Exact Miller Weil pairing valid for ALL P, Q in E(F_{p^k})[r] (including Q in <P>):
///   w_r(P, Q) = (f_{r, P}(Q + S) / f_{r, P}(S)) / (f_{r, Q}(P - S) / f_{r, Q}(-S)).
pub fn weil_pairing_shifted(
    curve: &Curve,
    ext: &ExtField,
    p_pt: PointExt,
    q_pt: PointExt,
    r: u64,
    shift_s: PointExt,
) -> Option<FpExt> {
    if p_pt == PointExt::Inf || q_pt == PointExt::Inf {
        return Some(FpExt::one());
    }
    let neg_s = curve.neg_ext(ext, shift_s);
    let qs = curve.add_ext(ext, q_pt, shift_s);
    let p_minus_s = curve.add_ext(ext, p_pt, neg_s);

    let fp_qs = miller_eval_ext(curve, ext, p_pt, r, qs)?;
    let fp_s = miller_eval_ext(curve, ext, p_pt, r, shift_s)?;
    let fq_pms = miller_eval_ext(curve, ext, q_pt, r, p_minus_s)?;
    let fq_ms = miller_eval_ext(curve, ext, q_pt, r, neg_s)?;

    let top = ext.mul(fp_qs, ext.inv(fp_s)?);
    let bot = ext.mul(fq_pms, ext.inv(fq_ms)?);
    Some(ext.mul(top, ext.inv(bot)?))
}

/// Live BSGS discrete log inside mu_r(F_{p^k}^*): recover k in [0, r) with g^k == h.
pub fn dlog_mu_r_bsgs(ext: &ExtField, g: FpExt, h: FpExt, r: u64) -> Option<u64> {
    let m = (r as f64).sqrt().ceil() as u64 + 1;
    let mut baby: HashMap<FpExt, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = FpExt::one();
    for j in 0..m {
        baby.insert(cur, j);
        cur = ext.mul(cur, g);
    }
    let g_inv = ext.inv(g)?;
    let factor = ext.pow_u128(g_inv, m as u128);
    let mut gamma = h;
    for i in 0..=m {
        if let Some(&j) = baby.get(&gamma) {
            let k = (i * m + j) % r;
            if ext.pow_u128(g, k as u128) == h {
                return Some(k);
            }
        }
        gamma = ext.mul(gamma, factor);
    }
    None
}

/// Precomputed sequence of F_p Miller line steps for fast, exact raw F_p-only evaluation
/// of truncated / unexponentiated Miller function f_{m, P}(Q) in F_p.
#[derive(Clone, Copy, Debug)]
pub enum FpMillerStep {
    Square,
    Line {
        tx: u64,
        ty: u64,
        lam: u64,
        x_next: u64,
    },
    Vertical {
        x_vert: u64,
    },
}

#[derive(Clone, Debug)]
pub struct FpMillerPlan {
    pub p: u64,
    pub m: u64,
    pub steps: Vec<FpMillerStep>,
}

impl FpMillerPlan {
    pub fn build(curve: &Curve, p_pt: Point, m: u64) -> Self {
        let p = curve.p;
        let mut steps = Vec::new();
        if m <= 1 {
            return Self { p, m, steps };
        }
        let (px, py) = match p_pt {
            Point::Inf => return Self { p, m, steps },
            Point::Affine(x, y) => (x, y),
        };
        let mut t = p_pt;
        let bits = 64 - m.leading_zeros();
        for bit_idx in (0..(bits - 1)).rev() {
            steps.push(FpMillerStep::Square);
            match t {
                Point::Inf => {}
                Point::Affine(tx, ty) => {
                    if ty == 0 {
                        steps.push(FpMillerStep::Vertical { x_vert: tx });
                        t = Point::Inf;
                    } else {
                        let tx2 = mul_mod(tx, tx, p);
                        let num = add_mod(mul_mod(3, tx2, p), curve.a, p);
                        let den = add_mod(ty, ty, p);
                        let lam = mul_mod(num, inv_mod(den, p).unwrap(), p);
                        let x2 = sub_mod(sub_mod(mul_mod(lam, lam, p), tx, p), tx, p);
                        let y2 = sub_mod(mul_mod(lam, sub_mod(tx, x2, p), p), ty, p);
                        steps.push(FpMillerStep::Line {
                            tx,
                            ty,
                            lam,
                            x_next: x2,
                        });
                        t = Point::Affine(x2, y2);
                    }
                }
            }
            if (m >> bit_idx) & 1 == 1 {
                match t {
                    Point::Inf => {
                        t = p_pt;
                    }
                    Point::Affine(tx, ty) => {
                        if tx == px {
                            if add_mod(ty, py, p) == 0 {
                                steps.push(FpMillerStep::Vertical { x_vert: px });
                                t = Point::Inf;
                            } else {
                                let tx2 = mul_mod(tx, tx, p);
                                let num = add_mod(mul_mod(3, tx2, p), curve.a, p);
                                let den = add_mod(ty, ty, p);
                                let lam = mul_mod(num, inv_mod(den, p).unwrap(), p);
                                let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), tx, p), tx, p);
                                let y3 = sub_mod(mul_mod(lam, sub_mod(tx, x3, p), p), ty, p);
                                steps.push(FpMillerStep::Line {
                                    tx,
                                    ty,
                                    lam,
                                    x_next: x3,
                                });
                                t = Point::Affine(x3, y3);
                            }
                        } else {
                            let num = sub_mod(py, ty, p);
                            let den = sub_mod(px, tx, p);
                            let lam = mul_mod(num, inv_mod(den, p).unwrap(), p);
                            let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), tx, p), px, p);
                            let y3 = sub_mod(mul_mod(lam, sub_mod(tx, x3, p), p), ty, p);
                            steps.push(FpMillerStep::Line {
                                tx,
                                ty,
                                lam,
                                x_next: x3,
                            });
                            t = Point::Affine(x3, y3);
                        }
                    }
                }
            }
        }
        Self { p, m, steps }
    }

    /// Evaluate f_{m, P}(Q) purely in F_p, returning None if Q hits a zero/pole of any intermediate line.
    pub fn eval_counted(&self, q: Point, ops: &mut Ops) -> Option<u64> {
        let (qx, qy) = match q {
            Point::Inf => return None,
            Point::Affine(x, y) => (x, y),
        };
        let p = self.p;
        let mut f_num = 1u64;
        let mut f_den = 1u64;
        for &st in &self.steps {
            match st {
                FpMillerStep::Square => {
                    f_num = mul_mod(f_num, f_num, p);
                    f_den = mul_mod(f_den, f_den, p);
                    ops.fmul += 2;
                }
                FpMillerStep::Line {
                    tx,
                    ty,
                    lam,
                    x_next,
                } => {
                    let dx = sub_mod(qx, tx, p);
                    let dy = sub_mod(qy, ty, p);
                    let line = sub_mod(dy, mul_mod(lam, dx, p), p);
                    let vert = sub_mod(qx, x_next, p);
                    f_num = mul_mod(f_num, line, p);
                    f_den = mul_mod(f_den, vert, p);
                    ops.fmul += 3;
                }
                FpMillerStep::Vertical { x_vert } => {
                    let v = sub_mod(qx, x_vert, p);
                    f_num = mul_mod(f_num, v, p);
                    ops.fmul += 1;
                }
            }
        }
        if f_num == 0 || f_den == 0 {
            return None;
        }
        ops.finv += 1;
        ops.fmul += 1;
        Some(mul_mod(f_num, inv_mod(f_den, p)?, p))
    }

    pub fn eval(&self, q: Point) -> Option<u64> {
        let mut dummy = Ops::default();
        self.eval_counted(q, &mut dummy)
    }
}
