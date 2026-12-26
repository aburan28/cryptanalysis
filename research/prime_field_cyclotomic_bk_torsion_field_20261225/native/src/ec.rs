//! Exact elliptic curve arithmetic over F_p, F_{p^2}, F_{p^3}, Frobenius, and Miller Weil pairing.

use crate::fp::{add_mod, inv_mod, mul_mod, sub_mod, Fp2, Fp3, Fp3Ctx};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PtFp {
    Inf,
    Aff(u64, u64),
}

pub fn ec_fp_is_on_curve(pt: PtFp, a: u64, b: u64, p: u64) -> bool {
    match pt {
        PtFp::Inf => true,
        PtFp::Aff(x, y) => {
            let lhs = mul_mod(y, y, p);
            let x2 = mul_mod(x, x, p);
            let rhs = add_mod(add_mod(mul_mod(x2, x, p), mul_mod(a, x, p), p), b, p);
            lhs == rhs
        }
    }
}

pub fn ec_fp_add(p1: PtFp, p2: PtFp, a: u64, p: u64) -> PtFp {
    match (p1, p2) {
        (PtFp::Inf, q) | (q, PtFp::Inf) => q,
        (PtFp::Aff(x1, y1), PtFp::Aff(x2, y2)) => {
            if x1 == x2 {
                if add_mod(y1, y2, p) == 0 {
                    return PtFp::Inf;
                }
                let num = add_mod(mul_mod(3 % p, mul_mod(x1, x1, p), p), a, p);
                let den = add_mod(y1, y1, p);
                let lam = mul_mod(num, inv_mod(den, p).unwrap(), p);
                let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), x1, p), x2, p);
                let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                PtFp::Aff(x3, y3)
            } else {
                let num = sub_mod(y2, y1, p);
                let den = sub_mod(x2, x1, p);
                let lam = mul_mod(num, inv_mod(den, p).unwrap(), p);
                let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), x1, p), x2, p);
                let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                PtFp::Aff(x3, y3)
            }
        }
    }
}

pub fn ec_fp_mul(mut k: u64, mut base: PtFp, a: u64, p: u64) -> PtFp {
    let mut acc = PtFp::Inf;
    while k > 0 {
        if (k & 1) == 1 {
            acc = ec_fp_add(acc, base, a, p);
        }
        base = ec_fp_add(base, base, a, p);
        k >>= 1;
    }
    acc
}

// ============================================================
// E(F_{p^2}) arithmetic and exact shifted Miller Weil pairing
// ============================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PtFp2 {
    Inf,
    Aff(Fp2, Fp2),
}

pub fn ec_fp2_is_on_curve(pt: PtFp2, a: u64, b: u64, p: u64) -> bool {
    match pt {
        PtFp2::Inf => true,
        PtFp2::Aff(x, y) => {
            let lhs = y.sq(p);
            let x3 = x.sq(p).mul(x, p);
            let ax = Fp2::from_fp(a).mul(x, p);
            let rhs = x3.add(ax, p).add(Fp2::from_fp(b), p);
            lhs == rhs
        }
    }
}

pub fn ec_fp2_neg(pt: PtFp2, p: u64) -> PtFp2 {
    match pt {
        PtFp2::Inf => PtFp2::Inf,
        PtFp2::Aff(x, y) => PtFp2::Aff(x, y.neg(p)),
    }
}

pub fn ec_fp2_frob(pt: PtFp2, p: u64) -> PtFp2 {
    match pt {
        PtFp2::Inf => PtFp2::Inf,
        PtFp2::Aff(x, y) => PtFp2::Aff(x.frob(p), y.frob(p)),
    }
}

pub fn ec_fp2_add(p1: PtFp2, p2: PtFp2, a: u64, p: u64) -> PtFp2 {
    match (p1, p2) {
        (PtFp2::Inf, q) | (q, PtFp2::Inf) => q,
        (PtFp2::Aff(x1, y1), PtFp2::Aff(x2, y2)) => {
            if x1 == x2 {
                if y1.add(y2, p).is_zero() {
                    return PtFp2::Inf;
                }
                let num = Fp2::from_fp(3 % p)
                    .mul(x1.sq(p), p)
                    .add(Fp2::from_fp(a), p);
                let den = y1.add(y1, p);
                let lam = num.mul(den.inv(p).unwrap(), p);
                let x3 = lam.sq(p).sub(x1, p).sub(x2, p);
                let y3 = lam.mul(x1.sub(x3, p), p).sub(y1, p);
                PtFp2::Aff(x3, y3)
            } else {
                let lam = y2.sub(y1, p).mul(x2.sub(x1, p).inv(p).unwrap(), p);
                let x3 = lam.sq(p).sub(x1, p).sub(x2, p);
                let y3 = lam.mul(x1.sub(x3, p), p).sub(y1, p);
                PtFp2::Aff(x3, y3)
            }
        }
    }
}

pub fn ec_fp2_mul(mut k: u128, mut base: PtFp2, a: u64, p: u64) -> PtFp2 {
    let mut acc = PtFp2::Inf;
    while k > 0 {
        if (k & 1) == 1 {
            acc = ec_fp2_add(acc, base, a, p);
        }
        base = ec_fp2_add(base, base, a, p);
        k >>= 1;
    }
    acc
}

/// Evaluate line through `p1` and `p2` divided by vertical through `p1 + p2` at `eval_pt`.
/// Returns `None` if evaluation hits zero or a pole.
fn miller_line_fp2(p1: PtFp2, p2: PtFp2, eval_pt: PtFp2, a: u64, p: u64) -> Option<(PtFp2, Fp2)> {
    let PtFp2::Aff(qx, qy) = eval_pt else {
        return None;
    };
    match (p1, p2) {
        (PtFp2::Inf, q) | (q, PtFp2::Inf) => Some((q, Fp2::one())),
        (PtFp2::Aff(x1, y1), PtFp2::Aff(x2, y2)) => {
            if x1 == x2 && y1.add(y2, p).is_zero() {
                let val = qx.sub(x1, p);
                if val.is_zero() {
                    return None;
                }
                return Some((PtFp2::Inf, val));
            }
            let lam = if x1 == x2 {
                let num = Fp2::from_fp(3 % p)
                    .mul(x1.sq(p), p)
                    .add(Fp2::from_fp(a), p);
                let den = y1.add(y1, p);
                num.mul(den.inv(p)?, p)
            } else {
                y2.sub(y1, p).mul(x2.sub(x1, p).inv(p)?, p)
            };
            let x3 = lam.sq(p).sub(x1, p).sub(x2, p);
            let y3 = lam.mul(x1.sub(x3, p), p).sub(y1, p);
            let num = qy.sub(y1, p).sub(lam.mul(qx.sub(x1, p), p), p);
            let den = qx.sub(x3, p);
            if num.is_zero() || den.is_zero() {
                return None;
            }
            Some((PtFp2::Aff(x3, y3), num.mul(den.inv(p)?, p)))
        }
    }
}

fn miller_fp2(n: u64, p_pt: PtFp2, eval_pt: PtFp2, a: u64, p: u64) -> Option<Fp2> {
    let bits = 64 - n.leading_zeros();
    let mut t = p_pt;
    let mut f = Fp2::one();
    for i in (0..(bits - 1)).rev() {
        let (t2, g_dbl) = miller_line_fp2(t, t, eval_pt, a, p)?;
        f = f.sq(p).mul(g_dbl, p);
        t = t2;
        if ((n >> i) & 1) == 1 {
            let (t_add, g_add) = miller_line_fp2(t, p_pt, eval_pt, a, p)?;
            f = f.mul(g_add, p);
            t = t_add;
        }
    }
    Some(f)
}

/// Exact shifted Weil pairing e_N(P, Q) over E(F_{p^2}).
pub fn weil_pairing_fp2(n: u64, p_pt: PtFp2, q_pt: PtFp2, a: u64, b: u64, p: u64) -> Option<Fp2> {
    if p_pt == PtFp2::Inf || q_pt == PtFp2::Inf || p_pt == q_pt {
        return Some(Fp2::one());
    }
    for s_c0 in 1..p {
        for s_c1 in 1..p {
            let sx = Fp2 { c0: s_c0, c1: s_c1 };
            let rhs = sx
                .sq(p)
                .mul(sx, p)
                .add(Fp2::from_fp(a).mul(sx, p), p)
                .add(Fp2::from_fp(b), p);
            if let Some(sy) = rhs.sqrt(p) {
                if sy.is_zero() {
                    continue;
                }
                let s = PtFp2::Aff(sx, sy);
                let neg_s = ec_fp2_neg(s, p);
                let q_plus_s = ec_fp2_add(q_pt, s, a, p);
                let p_minus_s = ec_fp2_add(p_pt, neg_s, a, p);
                if let (Some(f_p_qs), Some(f_p_s), Some(f_q_ps), Some(f_q_ns)) = (
                    miller_fp2(n, p_pt, q_plus_s, a, p),
                    miller_fp2(n, p_pt, s, a, p),
                    miller_fp2(n, q_pt, p_minus_s, a, p),
                    miller_fp2(n, q_pt, neg_s, a, p),
                ) {
                    let num = f_p_qs.mul(f_q_ns, p);
                    let den = f_p_s.mul(f_q_ps, p);
                    if let Some(inv_d) = den.inv(p) {
                        return Some(num.mul(inv_d, p));
                    }
                }
            }
        }
    }
    None
}

// ============================================================
// E(F_{p^3}) arithmetic and exact shifted Miller Weil pairing
// ============================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PtFp3 {
    Inf,
    Aff(Fp3, Fp3),
}

pub fn ec_fp3_is_on_curve(pt: PtFp3, a: u64, b: u64, ctx: &Fp3Ctx) -> bool {
    match pt {
        PtFp3::Inf => true,
        PtFp3::Aff(x, y) => {
            let lhs = y.sq(ctx);
            let x3 = x.sq(ctx).mul(x, ctx);
            let ax = Fp3::from_fp(a).mul(x, ctx);
            let rhs = x3.add(ax, ctx.p).add(Fp3::from_fp(b), ctx.p);
            lhs == rhs
        }
    }
}

pub fn ec_fp3_neg(pt: PtFp3, p: u64) -> PtFp3 {
    match pt {
        PtFp3::Inf => PtFp3::Inf,
        PtFp3::Aff(x, y) => PtFp3::Aff(x, y.neg(p)),
    }
}

pub fn ec_fp3_frob(pt: PtFp3, ctx: &Fp3Ctx) -> PtFp3 {
    match pt {
        PtFp3::Inf => PtFp3::Inf,
        PtFp3::Aff(x, y) => PtFp3::Aff(x.frob(ctx), y.frob(ctx)),
    }
}

pub fn ec_fp3_add(p1: PtFp3, p2: PtFp3, a: u64, ctx: &Fp3Ctx) -> PtFp3 {
    let p = ctx.p;
    match (p1, p2) {
        (PtFp3::Inf, q) | (q, PtFp3::Inf) => q,
        (PtFp3::Aff(x1, y1), PtFp3::Aff(x2, y2)) => {
            if x1 == x2 {
                if y1.add(y2, p).is_zero() {
                    return PtFp3::Inf;
                }
                let num = Fp3::from_fp(3 % p)
                    .mul(x1.sq(ctx), ctx)
                    .add(Fp3::from_fp(a), p);
                let den = y1.add(y1, p);
                let lam = num.mul(den.inv(ctx).unwrap(), ctx);
                let x3 = lam.sq(ctx).sub(x1, p).sub(x2, p);
                let y3 = lam.mul(x1.sub(x3, p), ctx).sub(y1, p);
                PtFp3::Aff(x3, y3)
            } else {
                let lam = y2.sub(y1, p).mul(x2.sub(x1, p).inv(ctx).unwrap(), ctx);
                let x3 = lam.sq(ctx).sub(x1, p).sub(x2, p);
                let y3 = lam.mul(x1.sub(x3, p), ctx).sub(y1, p);
                PtFp3::Aff(x3, y3)
            }
        }
    }
}

pub fn ec_fp3_mul(mut k: u128, mut base: PtFp3, a: u64, ctx: &Fp3Ctx) -> PtFp3 {
    let mut acc = PtFp3::Inf;
    while k > 0 {
        if (k & 1) == 1 {
            acc = ec_fp3_add(acc, base, a, ctx);
        }
        base = ec_fp3_add(base, base, a, ctx);
        k >>= 1;
    }
    acc
}

fn miller_line_fp3(
    p1: PtFp3,
    p2: PtFp3,
    eval_pt: PtFp3,
    a: u64,
    ctx: &Fp3Ctx,
) -> Option<(PtFp3, Fp3)> {
    let p = ctx.p;
    let PtFp3::Aff(qx, qy) = eval_pt else {
        return None;
    };
    match (p1, p2) {
        (PtFp3::Inf, q) | (q, PtFp3::Inf) => Some((q, Fp3::one())),
        (PtFp3::Aff(x1, y1), PtFp3::Aff(x2, y2)) => {
            if x1 == x2 && y1.add(y2, p).is_zero() {
                let val = qx.sub(x1, p);
                if val.is_zero() {
                    return None;
                }
                return Some((PtFp3::Inf, val));
            }
            let lam = if x1 == x2 {
                let num = Fp3::from_fp(3 % p)
                    .mul(x1.sq(ctx), ctx)
                    .add(Fp3::from_fp(a), p);
                let den = y1.add(y1, p);
                num.mul(den.inv(ctx)?, ctx)
            } else {
                y2.sub(y1, p).mul(x2.sub(x1, p).inv(ctx)?, ctx)
            };
            let x3 = lam.sq(ctx).sub(x1, p).sub(x2, p);
            let y3 = lam.mul(x1.sub(x3, p), ctx).sub(y1, p);
            let num = qy.sub(y1, p).sub(lam.mul(qx.sub(x1, p), ctx), p);
            let den = qx.sub(x3, p);
            if num.is_zero() || den.is_zero() {
                return None;
            }
            Some((PtFp3::Aff(x3, y3), num.mul(den.inv(ctx)?, ctx)))
        }
    }
}

fn miller_fp3(n: u64, p_pt: PtFp3, eval_pt: PtFp3, a: u64, ctx: &Fp3Ctx) -> Option<Fp3> {
    let bits = 64 - n.leading_zeros();
    let mut t = p_pt;
    let mut f = Fp3::one();
    for i in (0..(bits - 1)).rev() {
        let (t2, g_dbl) = miller_line_fp3(t, t, eval_pt, a, ctx)?;
        f = f.sq(ctx).mul(g_dbl, ctx);
        t = t2;
        if ((n >> i) & 1) == 1 {
            let (t_add, g_add) = miller_line_fp3(t, p_pt, eval_pt, a, ctx)?;
            f = f.mul(g_add, ctx);
            t = t_add;
        }
    }
    Some(f)
}

/// Exact shifted Weil pairing e_N(P, Q) over E(F_{p^3}).
pub fn weil_pairing_fp3(
    n: u64,
    p_pt: PtFp3,
    q_pt: PtFp3,
    a: u64,
    b: u64,
    ctx: &Fp3Ctx,
) -> Option<Fp3> {
    if p_pt == PtFp3::Inf || q_pt == PtFp3::Inf || p_pt == q_pt {
        return Some(Fp3::one());
    }
    let p = ctx.p;
    for s_c0 in 1..p {
        for s_c1 in 1..p {
            let sx = Fp3 {
                c: [s_c0, s_c1, 1 % p],
            };
            let rhs = sx
                .sq(ctx)
                .mul(sx, ctx)
                .add(Fp3::from_fp(a).mul(sx, ctx), p)
                .add(Fp3::from_fp(b), p);
            if let Some(sy) = rhs.sqrt(ctx) {
                if sy.is_zero() {
                    continue;
                }
                let s = PtFp3::Aff(sx, sy);
                let neg_s = ec_fp3_neg(s, p);
                let q_plus_s = ec_fp3_add(q_pt, s, a, ctx);
                let p_minus_s = ec_fp3_add(p_pt, neg_s, a, ctx);
                if let (Some(f_p_qs), Some(f_p_s), Some(f_q_ps), Some(f_q_ns)) = (
                    miller_fp3(n, p_pt, q_plus_s, a, ctx),
                    miller_fp3(n, p_pt, s, a, ctx),
                    miller_fp3(n, q_pt, p_minus_s, a, ctx),
                    miller_fp3(n, q_pt, neg_s, a, ctx),
                ) {
                    let num = f_p_qs.mul(f_q_ns, ctx);
                    let den = f_p_s.mul(f_q_ps, ctx);
                    if let Some(inv_d) = den.inv(ctx) {
                        return Some(num.mul(inv_d, ctx));
                    }
                }
            }
        }
    }
    None
}
