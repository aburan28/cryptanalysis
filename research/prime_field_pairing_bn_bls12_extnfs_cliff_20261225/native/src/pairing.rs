//! Exact zero-dependency Miller-loop reduced Tate pairings `e_r: E(F_p)[r] x E(F_{p^k})[r] -> mu_r`
//! across `k in {2, 3, 4, 6}`, plus live `Z[i]` Gaussian-integer `F_{p^2}^*` index calculus (`k = 2`)
//! and exact `mu_r \subset F_{p^k}^*` BSGS solvers (`k in {3, 4, 6}`).

use std::collections::HashMap;
use std::time::Instant;

use crate::arith::{add_mod, inv_mod, is_prime_u64, isqrt_u64, mul_mod, neg_mod, sub_mod};
use crate::ec::{CurveFp, PtFp};
use crate::prng::SplitMix64;
use crate::tower::{Fp2, Fp2Ctx, Fp3, Fp3Ctx, Fp4, Fp4Ctx, Fp6, Fp6Ctx};

// ================================ Extension-field EC Points ================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PtFp2 {
    Inf,
    Aff(Fp2, Fp2),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PtFp3 {
    Inf,
    Aff(Fp3, Fp3),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PtFp4 {
    Inf,
    Aff(Fp4, Fp4),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PtFp6 {
    Inf,
    Aff(Fp6, Fp6),
}

// ---- E(F_{p^2}) arithmetic (used for k=4 quadratic twist E'(F_{p^2})) ----

pub fn ec_fp2_dbl(ctx: &Fp2Ctx, a: Fp2, pt: PtFp2) -> PtFp2 {
    let PtFp2::Aff(x, y) = pt else {
        return PtFp2::Inf;
    };
    if ctx.is_zero(y) {
        return PtFp2::Inf;
    }
    let x2 = ctx.sq(x);
    let three_x2 = ctx.add(ctx.add(x2, x2), x2);
    let num = ctx.add(three_x2, a);
    let den = ctx.add(y, y);
    let lam = ctx.mul(num, ctx.inv(den).unwrap());
    let x3 = ctx.sub(ctx.sub(ctx.sq(lam), x), x);
    let y3 = ctx.sub(ctx.mul(lam, ctx.sub(x, x3)), y);
    PtFp2::Aff(x3, y3)
}

pub fn ec_fp2_add(ctx: &Fp2Ctx, a: Fp2, p1: PtFp2, p2: PtFp2) -> PtFp2 {
    match (p1, p2) {
        (PtFp2::Inf, q) => q,
        (p, PtFp2::Inf) => p,
        (PtFp2::Aff(x1, y1), PtFp2::Aff(x2, y2)) => {
            if x1 == x2 {
                if y1 == y2 {
                    return ec_fp2_dbl(ctx, a, p1);
                } else {
                    return PtFp2::Inf;
                }
            }
            let lam = ctx.mul(ctx.sub(y2, y1), ctx.inv(ctx.sub(x2, x1)).unwrap());
            let x3 = ctx.sub(ctx.sub(ctx.sq(lam), x1), x2);
            let y3 = ctx.sub(ctx.mul(lam, ctx.sub(x1, x3)), y1);
            PtFp2::Aff(x3, y3)
        }
    }
}

pub fn ec_fp2_mul(ctx: &Fp2Ctx, a: Fp2, mut base: PtFp2, mut k: u128) -> PtFp2 {
    let mut acc = PtFp2::Inf;
    while k > 0 {
        if k & 1 == 1 {
            acc = ec_fp2_add(ctx, a, acc, base);
        }
        base = ec_fp2_dbl(ctx, a, base);
        k >>= 1;
    }
    acc
}

// ---- E(F_{p^3}) arithmetic (used for k=3 G_2 and k=6 quadratic twist E'(F_{p^3})) ----

pub fn ec_fp3_neg(ctx: &Fp3Ctx, pt: PtFp3) -> PtFp3 {
    match pt {
        PtFp3::Inf => PtFp3::Inf,
        PtFp3::Aff(x, y) => PtFp3::Aff(x, ctx.neg(y)),
    }
}

pub fn ec_fp3_dbl(ctx: &Fp3Ctx, a: Fp3, pt: PtFp3) -> PtFp3 {
    let PtFp3::Aff(x, y) = pt else {
        return PtFp3::Inf;
    };
    if ctx.is_zero(y) {
        return PtFp3::Inf;
    }
    let x2 = ctx.sq(x);
    let three_x2 = ctx.add(ctx.add(x2, x2), x2);
    let num = ctx.add(three_x2, a);
    let den = ctx.add(y, y);
    let lam = ctx.mul(num, ctx.inv(den).unwrap());
    let x3 = ctx.sub(ctx.sub(ctx.sq(lam), x), x);
    let y3 = ctx.sub(ctx.mul(lam, ctx.sub(x, x3)), y);
    PtFp3::Aff(x3, y3)
}

pub fn ec_fp3_add(ctx: &Fp3Ctx, a: Fp3, p1: PtFp3, p2: PtFp3) -> PtFp3 {
    match (p1, p2) {
        (PtFp3::Inf, q) => q,
        (p, PtFp3::Inf) => p,
        (PtFp3::Aff(x1, y1), PtFp3::Aff(x2, y2)) => {
            if x1 == x2 {
                if y1 == y2 {
                    return ec_fp3_dbl(ctx, a, p1);
                } else {
                    return PtFp3::Inf;
                }
            }
            let lam = ctx.mul(ctx.sub(y2, y1), ctx.inv(ctx.sub(x2, x1)).unwrap());
            let x3 = ctx.sub(ctx.sub(ctx.sq(lam), x1), x2);
            let y3 = ctx.sub(ctx.mul(lam, ctx.sub(x1, x3)), y1);
            PtFp3::Aff(x3, y3)
        }
    }
}

pub fn ec_fp3_mul(ctx: &Fp3Ctx, a: Fp3, mut base: PtFp3, mut k: u128) -> PtFp3 {
    let mut acc = PtFp3::Inf;
    while k > 0 {
        if k & 1 == 1 {
            acc = ec_fp3_add(ctx, a, acc, base);
        }
        base = ec_fp3_dbl(ctx, a, base);
        k >>= 1;
    }
    acc
}

pub fn ec_fp3_frob(ctx: &Fp3Ctx, pt: PtFp3) -> PtFp3 {
    match pt {
        PtFp3::Inf => PtFp3::Inf,
        PtFp3::Aff(x, y) => PtFp3::Aff(ctx.frob(x), ctx.frob(y)),
    }
}

// ---- E(F_{p^4}) and E(F_{p^6}) scalar multiplication (used for G_2 bilinearity tests) ----

pub fn ec_fp4_dbl(ctx: &Fp4Ctx, a: u64, pt: PtFp4) -> PtFp4 {
    let PtFp4::Aff(x, y) = pt else {
        return PtFp4::Inf;
    };
    if y == ctx.zero() {
        return PtFp4::Inf;
    }
    let x2 = ctx.sq(x);
    let three_x2 = ctx.add(ctx.add(x2, x2), x2);
    let num = ctx.add(three_x2, ctx.embed_fp(a));
    let den = ctx.add(y, y);
    let lam = ctx.mul(num, ctx.inv(den).unwrap());
    let x3 = ctx.sub(ctx.sub(ctx.sq(lam), x), x);
    let y3 = ctx.sub(ctx.mul(lam, ctx.sub(x, x3)), y);
    PtFp4::Aff(x3, y3)
}

pub fn ec_fp4_add(ctx: &Fp4Ctx, a: u64, p1: PtFp4, p2: PtFp4) -> PtFp4 {
    match (p1, p2) {
        (PtFp4::Inf, q) => q,
        (p, PtFp4::Inf) => p,
        (PtFp4::Aff(x1, y1), PtFp4::Aff(x2, y2)) => {
            if x1 == x2 {
                if y1 == y2 {
                    return ec_fp4_dbl(ctx, a, p1);
                } else {
                    return PtFp4::Inf;
                }
            }
            let lam = ctx.mul(ctx.sub(y2, y1), ctx.inv(ctx.sub(x2, x1)).unwrap());
            let x3 = ctx.sub(ctx.sub(ctx.sq(lam), x1), x2);
            let y3 = ctx.sub(ctx.mul(lam, ctx.sub(x1, x3)), y1);
            PtFp4::Aff(x3, y3)
        }
    }
}

pub fn ec_fp4_mul(ctx: &Fp4Ctx, a: u64, mut base: PtFp4, mut k: u64) -> PtFp4 {
    let mut acc = PtFp4::Inf;
    while k > 0 {
        if k & 1 == 1 {
            acc = ec_fp4_add(ctx, a, acc, base);
        }
        base = ec_fp4_dbl(ctx, a, base);
        k >>= 1;
    }
    acc
}

pub fn ec_fp6_dbl(ctx: &Fp6Ctx, a: u64, pt: PtFp6) -> PtFp6 {
    let PtFp6::Aff(x, y) = pt else {
        return PtFp6::Inf;
    };
    if y == ctx.zero() {
        return PtFp6::Inf;
    }
    let x2 = ctx.sq(x);
    let three_x2 = ctx.add(ctx.add(x2, x2), x2);
    let num = ctx.add(three_x2, ctx.embed_fp(a));
    let den = ctx.add(y, y);
    let lam = ctx.mul(num, ctx.inv(den).unwrap());
    let x3 = ctx.sub(ctx.sub(ctx.sq(lam), x), x);
    let y3 = ctx.sub(ctx.mul(lam, ctx.sub(x, x3)), y);
    PtFp6::Aff(x3, y3)
}

pub fn ec_fp6_add(ctx: &Fp6Ctx, a: u64, p1: PtFp6, p2: PtFp6) -> PtFp6 {
    match (p1, p2) {
        (PtFp6::Inf, q) => q,
        (p, PtFp6::Inf) => p,
        (PtFp6::Aff(x1, y1), PtFp6::Aff(x2, y2)) => {
            if x1 == x2 {
                if y1 == y2 {
                    return ec_fp6_dbl(ctx, a, p1);
                } else {
                    return PtFp6::Inf;
                }
            }
            let lam = ctx.mul(ctx.sub(y2, y1), ctx.inv(ctx.sub(x2, x1)).unwrap());
            let x3 = ctx.sub(ctx.sub(ctx.sq(lam), x1), x2);
            let y3 = ctx.sub(ctx.mul(lam, ctx.sub(x1, x3)), y1);
            PtFp6::Aff(x3, y3)
        }
    }
}

pub fn ec_fp6_mul(ctx: &Fp6Ctx, a: u64, mut base: PtFp6, mut k: u64) -> PtFp6 {
    let mut acc = PtFp6::Inf;
    while k > 0 {
        if k & 1 == 1 {
            acc = ec_fp6_add(ctx, a, acc, base);
        }
        base = ec_fp6_dbl(ctx, a, base);
        k >>= 1;
    }
    acc
}

// ================================ Miller-Loop Tate Pairings ================================

/// `k = 2` Supersingular `y^2 = x^3 + x` (`p == 3 mod 4`, `r | (p + 1)`):
/// Distortion map `psi(x, y) = (-x, i*y)` into `E(F_{p^2})[r]`.
/// Uses denominator elimination (valid since `x(Q) in F_p` raises to `1` under `(p^2 - 1)/r`).
pub fn distortion_k2(p: u64, pt: PtFp) -> PtFp2 {
    match pt {
        PtFp::Inf => PtFp2::Inf,
        PtFp::Aff(x, y) => PtFp2::Aff(
            Fp2 {
                c0: neg_mod(x, p),
                c1: 0,
            },
            Fp2 { c0: 0, c1: y },
        ),
    }
}

pub fn tate_pairing_k2(
    curve: &CurveFp,
    ctx: &Fp2Ctx,
    r: u64,
    p_pt: PtFp,
    q_pt: PtFp2,
) -> Fp2 {
    let (PtFp::Aff(px, py), PtFp2::Aff(qx, qy)) = (p_pt, q_pt) else {
        return ctx.one();
    };
    let p = curve.p;
    let mut f = ctx.one();
    let mut t = p_pt;
    let top_bit = 63 - r.leading_zeros();
    for bit in (0..top_bit).rev() {
        // Double step: f <- f^2 * l_{T, T}(Q)  (vertical v_{2T}(Q) in F_p eliminated!)
        f = ctx.sq(f);
        if let PtFp::Aff(tx, ty) = t {
            if ty != 0 {
                let num = add_mod(mul_mod(3 % p, mul_mod(tx, tx, p), p), curve.a, p);
                let lam = mul_mod(num, inv_mod(add_mod(ty, ty, p), p).unwrap(), p);
                // l(Q) = (qy - ty) - lam * (qx - tx)
                let dy = ctx.sub(qy, ctx.embed_fp(ty));
                let dx = ctx.sub(qx, ctx.embed_fp(tx));
                let line = ctx.sub(dy, ctx.mul(ctx.embed_fp(lam), dx));
                f = ctx.mul(f, line);
            }
        }
        t = curve.dbl(t);

        if ((r >> bit) & 1) == 1 {
            // Add step: f <- f * l_{T, P}(Q)
            if let PtFp::Aff(tx, ty) = t {
                if tx != px {
                    let lam = mul_mod(sub_mod(py, ty, p), inv_mod(sub_mod(px, tx, p), p).unwrap(), p);
                    let dy = ctx.sub(qy, ctx.embed_fp(ty));
                    let dx = ctx.sub(qx, ctx.embed_fp(tx));
                    let line = ctx.sub(dy, ctx.mul(ctx.embed_fp(lam), dx));
                    f = ctx.mul(f, line);
                } else if ty == py && ty != 0 {
                    let num = add_mod(mul_mod(3 % p, mul_mod(tx, tx, p), p), curve.a, p);
                    let lam = mul_mod(num, inv_mod(add_mod(ty, ty, p), p).unwrap(), p);
                    let dy = ctx.sub(qy, ctx.embed_fp(ty));
                    let dx = ctx.sub(qx, ctx.embed_fp(tx));
                    let line = ctx.sub(dy, ctx.mul(ctx.embed_fp(lam), dx));
                    f = ctx.mul(f, line);
                }
                // Note: if T == -P (final step T + P = O), line is vertical x - px in F_p -> eliminated!
            }
            t = curve.add(t, p_pt);
        }
    }
    let exp = (u128::from(p) * u128::from(p) - 1) / u128::from(r);
    ctx.pow(f, exp)
}

/// `k = 3` Full Miller-loop reduced Tate pairing `f_{r, P}(Q)^{(p^3 - 1)/r}` over `F_{p^3}`.
/// Requires `Q in E(F_{p^3})[r] \ E(F_p)`, so `x(Q) notin F_p` and all denominators are nonzero.
pub fn tate_pairing_k3(
    curve: &CurveFp,
    ctx: &Fp3Ctx,
    r: u64,
    p_pt: PtFp,
    q_pt: PtFp3,
) -> Fp3 {
    let (PtFp::Aff(px, py), PtFp3::Aff(qx, qy)) = (p_pt, q_pt) else {
        return ctx.one();
    };
    let p = curve.p;
    let mut num_acc = ctx.one();
    let mut den_acc = ctx.one();
    let mut t = p_pt;
    let top_bit = 63 - r.leading_zeros();
    for bit in (0..top_bit).rev() {
        num_acc = ctx.sq(num_acc);
        den_acc = ctx.sq(den_acc);
        if let PtFp::Aff(tx, ty) = t {
            let t_next = curve.dbl(t);
            if ty == 0 {
                num_acc = ctx.mul(num_acc, ctx.sub(qx, ctx.embed_fp(tx)));
            } else {
                let slope_num = add_mod(mul_mod(3 % p, mul_mod(tx, tx, p), p), curve.a, p);
                let lam = mul_mod(slope_num, inv_mod(add_mod(ty, ty, p), p).unwrap(), p);
                let line = ctx.sub(
                    ctx.sub(qy, ctx.embed_fp(ty)),
                    ctx.scale(ctx.sub(qx, ctx.embed_fp(tx)), lam),
                );
                num_acc = ctx.mul(num_acc, line);
                if let PtFp::Aff(nx, _) = t_next {
                    den_acc = ctx.mul(den_acc, ctx.sub(qx, ctx.embed_fp(nx)));
                }
            }
            t = t_next;
        }
        if ((r >> bit) & 1) == 1 {
            if let PtFp::Aff(tx, ty) = t {
                let t_next = curve.add(t, p_pt);
                if tx == px && ty != py {
                    num_acc = ctx.mul(num_acc, ctx.sub(qx, ctx.embed_fp(tx)));
                } else {
                    let lam = if tx == px {
                        let slope_num = add_mod(mul_mod(3 % p, mul_mod(tx, tx, p), p), curve.a, p);
                        mul_mod(slope_num, inv_mod(add_mod(ty, ty, p), p).unwrap(), p)
                    } else {
                        mul_mod(sub_mod(py, ty, p), inv_mod(sub_mod(px, tx, p), p).unwrap(), p)
                    };
                    let line = ctx.sub(
                        ctx.sub(qy, ctx.embed_fp(ty)),
                        ctx.scale(ctx.sub(qx, ctx.embed_fp(tx)), lam),
                    );
                    num_acc = ctx.mul(num_acc, line);
                    if let PtFp::Aff(nx, _) = t_next {
                        den_acc = ctx.mul(den_acc, ctx.sub(qx, ctx.embed_fp(nx)));
                    }
                }
                t = t_next;
            } else {
                t = p_pt;
            }
        }
    }
    let f = ctx.mul(num_acc, ctx.inv(den_acc).unwrap());
    let p128 = u128::from(p);
    let exp = (p128 * p128 * p128 - 1) / u128::from(r);
    ctx.pow(f, exp)
}

/// `k = 4` Full Miller-loop reduced Tate pairing `f_{r, P}(Q)^{(p^4 - 1)/r}` over `F_{p^4}`.
pub fn tate_pairing_k4(
    curve: &CurveFp,
    ctx: &Fp4Ctx,
    r: u64,
    p_pt: PtFp,
    q_pt: PtFp4,
) -> Fp4 {
    let (PtFp::Aff(px, py), PtFp4::Aff(qx, qy)) = (p_pt, q_pt) else {
        return ctx.one();
    };
    let p = curve.p;
    let mut num_acc = ctx.one();
    let mut den_acc = ctx.one();
    let mut t = p_pt;
    let top_bit = 63 - r.leading_zeros();
    for bit in (0..top_bit).rev() {
        num_acc = ctx.sq(num_acc);
        den_acc = ctx.sq(den_acc);
        if let PtFp::Aff(tx, ty) = t {
            let t_next = curve.dbl(t);
            if ty == 0 {
                num_acc = ctx.mul(num_acc, ctx.sub(qx, ctx.embed_fp(tx)));
            } else {
                let slope_num = add_mod(mul_mod(3 % p, mul_mod(tx, tx, p), p), curve.a, p);
                let lam = mul_mod(slope_num, inv_mod(add_mod(ty, ty, p), p).unwrap(), p);
                let line = ctx.sub(
                    ctx.sub(qy, ctx.embed_fp(ty)),
                    ctx.mul(ctx.embed_fp(lam), ctx.sub(qx, ctx.embed_fp(tx))),
                );
                num_acc = ctx.mul(num_acc, line);
                if let PtFp::Aff(nx, _) = t_next {
                    den_acc = ctx.mul(den_acc, ctx.sub(qx, ctx.embed_fp(nx)));
                }
            }
            t = t_next;
        }
        if ((r >> bit) & 1) == 1 {
            if let PtFp::Aff(tx, ty) = t {
                let t_next = curve.add(t, p_pt);
                if tx == px && ty != py {
                    num_acc = ctx.mul(num_acc, ctx.sub(qx, ctx.embed_fp(tx)));
                } else {
                    let lam = if tx == px {
                        let slope_num = add_mod(mul_mod(3 % p, mul_mod(tx, tx, p), p), curve.a, p);
                        mul_mod(slope_num, inv_mod(add_mod(ty, ty, p), p).unwrap(), p)
                    } else {
                        mul_mod(sub_mod(py, ty, p), inv_mod(sub_mod(px, tx, p), p).unwrap(), p)
                    };
                    let line = ctx.sub(
                        ctx.sub(qy, ctx.embed_fp(ty)),
                        ctx.mul(ctx.embed_fp(lam), ctx.sub(qx, ctx.embed_fp(tx))),
                    );
                    num_acc = ctx.mul(num_acc, line);
                    if let PtFp::Aff(nx, _) = t_next {
                        den_acc = ctx.mul(den_acc, ctx.sub(qx, ctx.embed_fp(nx)));
                    }
                }
                t = t_next;
            } else {
                t = p_pt;
            }
        }
    }
    let f = ctx.mul(num_acc, ctx.inv(den_acc).unwrap());
    let p128 = u128::from(p);
    let p2 = p128 * p128;
    let exp = (p2 * p2 - 1) / u128::from(r);
    ctx.pow(f, exp)
}

/// `k = 6` Full Miller-loop reduced Tate pairing `f_{r, P}(Q)^{(p^6 - 1)/r}` over `F_{p^6}`.
pub fn tate_pairing_k6(
    curve: &CurveFp,
    ctx: &Fp6Ctx,
    r: u64,
    p_pt: PtFp,
    q_pt: PtFp6,
) -> Fp6 {
    let (PtFp::Aff(px, py), PtFp6::Aff(qx, qy)) = (p_pt, q_pt) else {
        return ctx.one();
    };
    let p = curve.p;
    let mut num_acc = ctx.one();
    let mut den_acc = ctx.one();
    let mut t = p_pt;
    let top_bit = 63 - r.leading_zeros();
    for bit in (0..top_bit).rev() {
        num_acc = ctx.sq(num_acc);
        den_acc = ctx.sq(den_acc);
        if let PtFp::Aff(tx, ty) = t {
            let t_next = curve.dbl(t);
            if ty == 0 {
                num_acc = ctx.mul(num_acc, ctx.sub(qx, ctx.embed_fp(tx)));
            } else {
                let slope_num = add_mod(mul_mod(3 % p, mul_mod(tx, tx, p), p), curve.a, p);
                let lam = mul_mod(slope_num, inv_mod(add_mod(ty, ty, p), p).unwrap(), p);
                let line = ctx.sub(
                    ctx.sub(qy, ctx.embed_fp(ty)),
                    ctx.mul(ctx.embed_fp(lam), ctx.sub(qx, ctx.embed_fp(tx))),
                );
                num_acc = ctx.mul(num_acc, line);
                if let PtFp::Aff(nx, _) = t_next {
                    den_acc = ctx.mul(den_acc, ctx.sub(qx, ctx.embed_fp(nx)));
                }
            }
            t = t_next;
        }
        if ((r >> bit) & 1) == 1 {
            if let PtFp::Aff(tx, ty) = t {
                let t_next = curve.add(t, p_pt);
                if tx == px && ty != py {
                    num_acc = ctx.mul(num_acc, ctx.sub(qx, ctx.embed_fp(tx)));
                } else {
                    let lam = if tx == px {
                        let slope_num = add_mod(mul_mod(3 % p, mul_mod(tx, tx, p), p), curve.a, p);
                        mul_mod(slope_num, inv_mod(add_mod(ty, ty, p), p).unwrap(), p)
                    } else {
                        mul_mod(sub_mod(py, ty, p), inv_mod(sub_mod(px, tx, p), p).unwrap(), p)
                    };
                    let line = ctx.sub(
                        ctx.sub(qy, ctx.embed_fp(ty)),
                        ctx.mul(ctx.embed_fp(lam), ctx.sub(qx, ctx.embed_fp(tx))),
                    );
                    num_acc = ctx.mul(num_acc, line);
                    if let PtFp::Aff(nx, _) = t_next {
                        den_acc = ctx.mul(den_acc, ctx.sub(qx, ctx.embed_fp(nx)));
                    }
                }
                t = t_next;
            } else {
                t = p_pt;
            }
        }
    }
    let f = ctx.mul(num_acc, ctx.inv(den_acc).unwrap());
    let p128 = u128::from(p);
    let p3 = p128 * p128 * p128;
    let exp = (p3 * p3 - 1) / u128::from(r);
    ctx.pow(f, exp)
}

// ================================ G_2 Generators for k = 3, 4, 6 ================================

/// Sample a non-trivial `G_2 = ker(Tr) \subset E(F_{p^3})[r]` point for `k = 3`.
pub fn sample_g2_k3(curve: &CurveFp, ctx: &Fp3Ctx, r: u64, trace: i64, rng: &mut SplitMix64) -> PtFp3 {
    let p = i128::from(curve.p);
    let t = i128::from(trace);
    // Frobenius trace t_3 = t^3 - 3 p t
    let t3 = t * t * t - 3 * p * t;
    let mut order_e3 = (p * p * p + 1 - t3) as u128;
    let r128 = u128::from(r);
    while order_e3.is_multiple_of(r128) {
        order_e3 /= r128;
    }
    let a3 = ctx.embed_fp(curve.a);
    let b3 = ctx.embed_fp(curve.b);
    loop {
        let x = Fp3 {
            c0: rng.gen_range(0, curve.p),
            c1: rng.gen_range(1, curve.p),
            c2: rng.gen_range(0, curve.p),
        };
        let x2 = ctx.sq(x);
        let rhs = ctx.add(ctx.add(ctx.mul(x2, x), ctx.mul(a3, x)), b3);
        let Some(y) = ctx.sqrt(rhs) else {
            continue;
        };
        let pt = PtFp3::Aff(x, y);
        // Project into r-power torsion, then descend to exact r-torsion
        let mut q = ec_fp3_mul(ctx, a3, pt, order_e3);
        if q == PtFp3::Inf {
            continue;
        }
        loop {
            let next = ec_fp3_mul(ctx, a3, q, r128);
            if next == PtFp3::Inf {
                break;
            }
            q = next;
        }
        // Anti-trace projection: Q_2 = 3*Q - (Q + pi(Q) + pi^2(Q)) in G_2 = ker(Tr)
        let fq = ec_fp3_frob(ctx, q);
        let f2q = ec_fp3_frob(ctx, fq);
        let tr_q = ec_fp3_add(ctx, a3, ec_fp3_add(ctx, a3, q, fq), f2q);
        let three_q = ec_fp3_mul(ctx, a3, q, 3);
        let g2 = ec_fp3_add(ctx, a3, three_q, ec_fp3_neg(ctx, tr_q));
        if let PtFp3::Aff(gx, _) = g2 {
            if (gx.c1 != 0 || gx.c2 != 0) && ec_fp3_mul(ctx, a3, g2, r128) == PtFp3::Inf {
                return g2;
            }
        }
    }
}

/// Sample a non-trivial `G_2 \subset E(F_{p^4})[r]` via the quadratic twist `E'(F_{p^2})[r]`.
pub fn sample_g2_k4(curve: &CurveFp, ctx: &Fp4Ctx, r: u64, trace: i64, rng: &mut SplitMix64) -> PtFp4 {
    let p = i128::from(curve.p);
    let t = i128::from(trace);
    // t_2 = t^2 - 2p; quadratic twist E'(F_{p^2}) has order p^2 + 1 + t_2 (divisible by r!)
    let t2 = t * t - 2 * p;
    let mut order_tw = (p * p + 1 + t2) as u128;
    let r128 = u128::from(r);
    assert_eq!(order_tw % r128, 0, "k=4 twist order must be divisible by r");
    while order_tw.is_multiple_of(r128) {
        order_tw /= r128;
    }
    let fp2 = &ctx.fp2;
    let xi = ctx.xi;
    let xi2 = fp2.sq(xi);
    let xi3 = fp2.mul(xi2, xi);
    let a_tw = fp2.mul(fp2.embed_fp(curve.a), xi2);
    let b_tw = fp2.mul(fp2.embed_fp(curve.b), xi3);
    let xi_inv = fp2.inv(xi).unwrap();
    let xi2_inv = fp2.sq(xi_inv);
    loop {
        let x = Fp2 {
            c0: rng.gen_range(0, curve.p),
            c1: rng.gen_range(1, curve.p),
        };
        let x2 = fp2.sq(x);
        let rhs = fp2.add(fp2.add(fp2.mul(x2, x), fp2.mul(a_tw, x)), b_tw);
        let Some(y) = fp2.sqrt(rhs) else {
            continue;
        };
        let mut q = ec_fp2_mul(fp2, a_tw, PtFp2::Aff(x, y), order_tw);
        if q == PtFp2::Inf {
            continue;
        }
        loop {
            let next = ec_fp2_mul(fp2, a_tw, q, r128);
            if next == PtFp2::Inf {
                break;
            }
            q = next;
        }
        if let PtFp2::Aff(qx, qy) = q {
            // Lift psi(x', y') = (x'/xi, (y'/xi^2)*v) into E(F_{p^4})[r]
            let lx = Fp4 {
                c0: fp2.mul(qx, xi_inv),
                c1: fp2.zero(),
            };
            let ly = Fp4 {
                c0: fp2.zero(),
                c1: fp2.mul(qy, xi2_inv),
            };
            if lx.c0.c1 != 0 {
                let lifted = PtFp4::Aff(lx, ly);
                debug_assert_eq!(ec_fp4_mul(ctx, curve.a, lifted, r), PtFp4::Inf);
                return lifted;
            }
        }
    }
}

/// Sample a non-trivial `G_2 \subset E(F_{p^6})[r]` via the quadratic twist `E'(F_{p^3})[r]`.
pub fn sample_g2_k6(curve: &CurveFp, ctx: &Fp6Ctx, r: u64, trace: i64, rng: &mut SplitMix64) -> PtFp6 {
    let p = i128::from(curve.p);
    let t = i128::from(trace);
    // t_3 = t^3 - 3pt; quadratic twist E'(F_{p^3}) has order p^3 + 1 + t_3 (divisible by r!)
    let t3 = t * t * t - 3 * p * t;
    let mut order_tw = (p * p * p + 1 + t3) as u128;
    let r128 = u128::from(r);
    assert_eq!(order_tw % r128, 0, "k=6 twist order must be divisible by r");
    while order_tw.is_multiple_of(r128) {
        order_tw /= r128;
    }
    let fp3 = &ctx.fp3;
    let eta = ctx.eta;
    let eta2 = fp3.sq(eta);
    let eta3 = fp3.mul(eta2, eta);
    let a_tw = fp3.mul(fp3.embed_fp(curve.a), eta2);
    let b_tw = fp3.mul(fp3.embed_fp(curve.b), eta3);
    let eta_inv = fp3.inv(eta).unwrap();
    let eta2_inv = fp3.sq(eta_inv);
    loop {
        let x = Fp3 {
            c0: rng.gen_range(0, curve.p),
            c1: rng.gen_range(1, curve.p),
            c2: rng.gen_range(0, curve.p),
        };
        let x2 = fp3.sq(x);
        let rhs = fp3.add(fp3.add(fp3.mul(x2, x), fp3.mul(a_tw, x)), b_tw);
        let Some(y) = fp3.sqrt(rhs) else {
            continue;
        };
        let mut q = ec_fp3_mul(fp3, a_tw, PtFp3::Aff(x, y), order_tw);
        if q == PtFp3::Inf {
            continue;
        }
        loop {
            let next = ec_fp3_mul(fp3, a_tw, q, r128);
            if next == PtFp3::Inf {
                break;
            }
            q = next;
        }
        if let PtFp3::Aff(qx, qy) = q {
            // Lift psi(x', y') = (x'/eta, (y'/eta^2)*v) into E(F_{p^6})[r]
            let lx = Fp6 {
                c0: fp3.mul(qx, eta_inv),
                c1: fp3.zero(),
            };
            let ly = Fp6 {
                c0: fp3.zero(),
                c1: fp3.mul(qy, eta2_inv),
            };
            if lx.c0.c1 != 0 || lx.c0.c2 != 0 {
                let lifted = PtFp6::Aff(lx, ly);
                debug_assert_eq!(ec_fp6_mul(ctx, curve.a, lifted, r), PtFp6::Inf);
                return lifted;
            }
        }
    }
}

// ================================ Live Z[i] Index Calculus in F_{p^2}^* (k = 2) ================================

#[derive(Clone, Debug)]
struct GaussianPrime {
    ell: u64,
    a: i64,
    b: i64,
    beta4: Fp2,
}

fn sum_two_squares_prime(ell: u64) -> (i64, i64) {
    let mut a = 1u64;
    while a * a < ell {
        let rem = ell - a * a;
        let b = isqrt_u64(rem);
        if b * b == rem {
            return (a.max(b) as i64, a.min(b) as i64);
        }
        a += 1;
    }
    unreachable!("prime {ell} == 1 mod 4 always splits as a^2 + b^2")
}

/// Half-GCD projective Cayley lift: find `(u, c) in Z^2` with `u == c*t mod p`, `c > 0`,
/// `gcd(|u|, c) = 1`, minimizing `u^2 + c^2` (guaranteed `u^2 + c^2 <= 2*p`).
fn half_gcd_cayley_lift(t: u64, p: u64) -> (i64, i64) {
    let mut r0 = p as i128;
    let mut r1 = t as i128;
    let mut c0 = 0i128;
    let mut c1 = 1i128;
    let mut best_u = r1;
    let mut best_c = c1;
    let mut best_norm = r1 * r1 + c1 * c1;
    let limit = isqrt_u64(p) as i128;
    while r1 != 0 {
        let n = r1 * r1 + c1 * c1;
        if n < best_norm {
            best_norm = n;
            best_u = r1;
            best_c = c1;
        }
        if r1 <= limit && c1.abs() <= limit {
            break;
        }
        let q = r0 / r1;
        let r2 = r0 - q * r1;
        let c2 = c0 - q * c1;
        r0 = r1;
        r1 = r2;
        c0 = c1;
        c1 = c2;
    }
    if best_c < 0 {
        best_u = -best_u;
        best_c = -best_c;
    }
    (best_u as i64, best_c as i64)
}

/// Factor `u^2 + c^2` over `fb` (stripping powers of `2`, since `(1+i)/(1-i) = i` has `i^4 = 1`).
/// Returns exponent vector `Vec<i64>` if completely `B`-smooth, else `None`.
fn factor_gaussian_norm(u: i64, c: i64, fb: &[GaussianPrime]) -> Option<Vec<i64>> {
    let mut norm = (u as i128 * u as i128 + c as i128 * c as i128) as u64;
    if norm == 0 {
        return None;
    }
    while norm & 1 == 0 {
        norm >>= 1;
    }
    let mut exps = vec![0i64; fb.len()];
    for (idx, gp) in fb.iter().enumerate() {
        if norm == 1 {
            break;
        }
        if norm.is_multiple_of(gp.ell) {
            let mut e = 0i64;
            while norm.is_multiple_of(gp.ell) {
                norm /= gp.ell;
                e += 1;
            }
            // Check whether pi = a + b*i divides u + c*i:
            // (u + c*i)(a - b*i) = (u*a + c*b) + (c*a - u*b)*i divisible by ell
            let re = (u as i128 * gp.a as i128 + c as i128 * gp.b as i128).rem_euclid(gp.ell as i128);
            let im = (c as i128 * gp.a as i128 - u as i128 * gp.b as i128).rem_euclid(gp.ell as i128);
            if re == 0 && im == 0 {
                exps[idx] = e;
            } else {
                exps[idx] = -e;
            }
        }
    }
    if norm == 1 {
        Some(exps)
    } else {
        None
    }
}

/// Exact Gaussian elimination mod prime `r` for `A * x = rhs (mod r)`.
fn solve_linear_mod_r(rows: &[Vec<u64>], rhs: &[u64], ncols: usize, r: u64) -> Option<Vec<u64>> {
    let nrows = rows.len();
    if nrows < ncols {
        return None;
    }
    let mut mat: Vec<Vec<u64>> = rows
        .iter()
        .zip(rhs.iter())
        .map(|(row, &b)| {
            let mut v = row.clone();
            v.push(b % r);
            v
        })
        .collect();
    let mut piv_row = 0usize;
    for col in 0..ncols {
        let mut found = None;
        for (i, row) in mat.iter().enumerate().skip(piv_row) {
            if row[col] != 0 {
                found = Some(i);
                break;
            }
        }
        let p_idx = found?;
        mat.swap(piv_row, p_idx);
        let inv = inv_mod(mat[piv_row][col], r)?;
        for val in &mut mat[piv_row][col..=ncols] {
            *val = mul_mod(*val, inv, r);
        }
        let pivot_snapshot = mat[piv_row].clone();
        for (i, row) in mat.iter_mut().enumerate() {
            if i == piv_row || row[col] == 0 {
                continue;
            }
            let factor = row[col];
            for c in col..=ncols {
                row[c] = sub_mod(row[c], mul_mod(factor, pivot_snapshot[c], r), r);
            }
        }
        piv_row += 1;
    }
    let mut sol = vec![0u64; ncols];
    for i in 0..ncols {
        sol[i] = mat[i][ncols];
    }
    Some(sol)
}

#[derive(Clone, Debug)]
pub struct MovSolveResult {
    pub k_rec: u64,
    pub verified_fpk: bool,
    pub solver_ops: u64,
    pub wall_us: f64,
}

/// Live zero-dep `Z[i]` Gaussian-integer `F_{p^2}^*` index calculus solver for `k = 2` MOV DLP.
/// Solves `g_mu^k == h_mu` in `mu_r \subset T_2(F_p) \subset F_{p^2}^*` (`p == 3 mod 4`, `p + 1 = 4*r`).
pub fn solve_mov_k2_zi_ic(
    ctx: &Fp2Ctx,
    r: u64,
    g_mu: Fp2,
    h_mu: Fp2,
    rng: &mut SplitMix64,
) -> MovSolveResult {
    let t0 = Instant::now();
    let p = ctx.p;
    if h_mu == ctx.one() {
        return MovSolveResult {
            k_rec: 0,
            verified_fpk: true,
            solver_ops: 1,
            wall_us: t0.elapsed().as_secs_f64() * 1e6,
        };
    }

    // Smoothness bound B calibrated to p (for 14..20b, |FB| ~ 7..18)
    let bits = 64 - p.leading_zeros();
    let b_bound: u64 = match bits {
        0..=14 => 53,
        15..=16 => 89,
        17..=18 => 137,
        _ => 197,
    };

    let mut fb = Vec::new();
    for ell in 5..=b_bound {
        if ell % 4 == 1 && is_prime_u64(ell) {
            let (a, b) = sum_two_squares_prime(ell);
            let num = Fp2 {
                c0: (a as u64) % p,
                c1: (b as u64) % p,
            };
            let den = Fp2 {
                c0: (a as u64) % p,
                c1: neg_mod((b as u64) % p, p),
            };
            let beta = ctx.mul(num, ctx.inv(den).unwrap());
            let beta4 = ctx.sq(ctx.sq(beta));
            fb.push(GaussianPrime { ell, a, b, beta4 });
        }
    }
    let fb_len = fb.len();
    let mut ops = 0u64;

    // Collect full-rank smooth relations in T_2(F_p)
    let target_rels = fb_len + 12;
    let mut rows: Vec<Vec<u64>> = Vec::with_capacity(target_rels);
    let mut rhs: Vec<u64> = Vec::with_capacity(target_rels);
    let mut seen_cols = vec![false; fb_len];

    let mut exp = rng.gen_range(2, r - 1);
    let mut alpha = ctx.pow(g_mu, u128::from(exp));
    loop {
        if alpha != ctx.one() && alpha.c0 != 1 {
            // Cayley parameter t = y / (1 - x) mod p
            let one_sub_x = sub_mod(1, alpha.c0, p);
            if let Some(inv_d) = inv_mod(one_sub_x, p) {
                let t = mul_mod(alpha.c1, inv_d, p);
                let (u, c) = half_gcd_cayley_lift(t, p);
                ops += 1;
                if let Some(exps) = factor_gaussian_norm(u, c, &fb) {
                    let mut row = vec![0u64; fb_len];
                    for (j, &e) in exps.iter().enumerate() {
                        if e != 0 {
                            seen_cols[j] = true;
                            row[j] = if e > 0 {
                                (e as u64) % r
                            } else {
                                neg_mod((-e) as u64 % r, r)
                            };
                        }
                    }
                    // alpha^4 = g_mu^{4*exp} = prod_j (beta_j^4)^{e_j}
                    rows.push(row);
                    rhs.push(mul_mod(4 % r, exp, r));
                    if rows.len() >= target_rels && seen_cols.iter().all(|&s| s) {
                        if let Some(logs) = solve_linear_mod_r(&rows, &rhs, fb_len, r) {
                            // Verify factor-base discrete logs exactly
                            let all_ok = fb
                                .iter()
                                .zip(logs.iter())
                                .all(|(gp, &lj)| ctx.pow(g_mu, u128::from(lj)) == gp.beta4);
                            if all_ok {
                                // Individual-log descent: h_mu * g_mu^s smooth over FB
                                let mut s = 1u64;
                                let mut cur = ctx.mul(h_mu, g_mu);
                                let inv4 = inv_mod(4 % r, r).unwrap();
                                loop {
                                    if cur != ctx.one() && cur.c0 != 1 {
                                        let one_sub_x2 = sub_mod(1, cur.c0, p);
                                        if let Some(inv_d2) = inv_mod(one_sub_x2, p) {
                                            let t2 = mul_mod(cur.c1, inv_d2, p);
                                            let (u2, c2) = half_gcd_cayley_lift(t2, p);
                                            ops += 1;
                                            if let Some(exps2) = factor_gaussian_norm(u2, c2, &fb) {
                                                let mut sum_log = 0u64;
                                                for (j, &e) in exps2.iter().enumerate() {
                                                    if e > 0 {
                                                        sum_log = add_mod(
                                                            sum_log,
                                                            mul_mod((e as u64) % r, logs[j], r),
                                                            r,
                                                        );
                                                    } else if e < 0 {
                                                        sum_log = sub_mod(
                                                            sum_log,
                                                            mul_mod((-e) as u64 % r, logs[j], r),
                                                            r,
                                                        );
                                                    }
                                                }
                                                // 4*(k + s) == sum_log (mod r)
                                                let k_plus_s = mul_mod(sum_log, inv4, r);
                                                let k_rec = sub_mod(k_plus_s, s % r, r);
                                                let verified_fpk =
                                                    ctx.pow(g_mu, u128::from(k_rec)) == h_mu;
                                                return MovSolveResult {
                                                    k_rec,
                                                    verified_fpk,
                                                    solver_ops: ops,
                                                    wall_us: t0.elapsed().as_secs_f64() * 1e6,
                                                };
                                            }
                                        }
                                    }
                                    s += 1;
                                    cur = ctx.mul(cur, g_mu);
                                    ops += 1;
                                }
                            }
                        }
                    }
                }
            }
        }
        exp = add_mod(exp, 1, r);
        alpha = ctx.mul(alpha, g_mu);
        ops += 1;
    }
}

/// Exact BSGS in `mu_r \subset F_{p^3}^*` (`k = 3`).
pub fn solve_mov_k3_bsgs(ctx: &Fp3Ctx, r: u64, g_mu: Fp3, h_mu: Fp3) -> MovSolveResult {
    let t0 = Instant::now();
    let m = isqrt_u64(r) + 1;
    let mut baby: HashMap<Fp3, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = ctx.one();
    for j in 0..m {
        baby.insert(cur, j);
        cur = ctx.mul(cur, g_mu);
    }
    let g_inv_m = ctx.inv(cur).unwrap();
    let mut giant = h_mu;
    for i in 0..=m {
        if let Some(&j) = baby.get(&giant) {
            let k_rec = (i * m + j) % r;
            let verified_fpk = ctx.pow(g_mu, u128::from(k_rec)) == h_mu;
            return MovSolveResult {
                k_rec,
                verified_fpk,
                solver_ops: m + i,
                wall_us: t0.elapsed().as_secs_f64() * 1e6,
            };
        }
        giant = ctx.mul(giant, g_inv_m);
    }
    unreachable!("BSGS in F_{{p^3}}* must locate exact discrete log")
}

/// Exact BSGS in `mu_r \subset F_{p^4}^*` (`k = 4`).
pub fn solve_mov_k4_bsgs(ctx: &Fp4Ctx, r: u64, g_mu: Fp4, h_mu: Fp4) -> MovSolveResult {
    let t0 = Instant::now();
    let m = isqrt_u64(r) + 1;
    let mut baby: HashMap<Fp4, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = ctx.one();
    for j in 0..m {
        baby.insert(cur, j);
        cur = ctx.mul(cur, g_mu);
    }
    let g_inv_m = ctx.inv(cur).unwrap();
    let mut giant = h_mu;
    for i in 0..=m {
        if let Some(&j) = baby.get(&giant) {
            let k_rec = (i * m + j) % r;
            let verified_fpk = ctx.pow(g_mu, u128::from(k_rec)) == h_mu;
            return MovSolveResult {
                k_rec,
                verified_fpk,
                solver_ops: m + i,
                wall_us: t0.elapsed().as_secs_f64() * 1e6,
            };
        }
        giant = ctx.mul(giant, g_inv_m);
    }
    unreachable!("BSGS in F_{{p^4}}* must locate exact discrete log")
}

/// Exact BSGS in `mu_r \subset F_{p^6}^*` (`k = 6`).
pub fn solve_mov_k6_bsgs(ctx: &Fp6Ctx, r: u64, g_mu: Fp6, h_mu: Fp6) -> MovSolveResult {
    let t0 = Instant::now();
    let m = isqrt_u64(r) + 1;
    let mut baby: HashMap<Fp6, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = ctx.one();
    for j in 0..m {
        baby.insert(cur, j);
        cur = ctx.mul(cur, g_mu);
    }
    let g_inv_m = ctx.inv(cur).unwrap();
    let mut giant = h_mu;
    for i in 0..=m {
        if let Some(&j) = baby.get(&giant) {
            let k_rec = (i * m + j) % r;
            let verified_fpk = ctx.pow(g_mu, u128::from(k_rec)) == h_mu;
            return MovSolveResult {
                k_rec,
                verified_fpk,
                solver_ops: m + i,
                wall_us: t0.elapsed().as_secs_f64() * 1e6,
            };
        }
        giant = ctx.mul(giant, g_inv_m);
    }
    unreachable!("BSGS in F_{{p^6}}* must locate exact discrete log")
}
