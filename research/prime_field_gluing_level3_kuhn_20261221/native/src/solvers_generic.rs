//! Generic Pure-IC & Pollard `rho` engines over any `FieldCtx` (`Fp`, `Fq2`, `Fq3`):
//! - Stack-allocated `Poly6<E>` (`0` heap allocations in Cantor arithmetic),
//! - 1-inversion fused Harley-Cantor genus-2 probe + exact pair-polynomial lookup (`0` wasted sqrts),
//! - Universal general-`(a, b)` Chebyshev–Kuhn degree-3 genus-2 coset-chain Cantor Pure-IC
//!   `C_{a,b}^{(3)} : V^2 = (U^2 + 12 a)(U^3 + 9 a U - 27 b) -> E_{a,b}` (`0` extra unknowns),
//! - Classic `ICM-23` `C_c : Y^2 = (X^2 - 4)(X^3 - 3 X - c) -> E_1` cross-check,
//! - Generic matched-`|B|` native genus-1 Semaev `S_3` Pure-IC (`2`-core `col_G`-pivot RREF),
//! - Isolated 3-partition Brent/Pollard `rho` baseline.

use std::collections::HashMap;
use std::time::Instant;

use crate::curves_and_torsion::{EcPt, SwCurve};
use crate::fields::{rref_homog_mod_n, splitmix64, FieldCtx, Fp, OpMetrics};

#[derive(Clone, Debug)]
pub struct ArmMetrics {
    pub arm_name: &'static str,
    pub fb_size: usize,
    pub residual_degree: usize,
    pub extra_unknowns: usize,
    pub trials: u64,
    pub rows_collected: usize,
    pub recovered_scalar: u64,
    pub verified: bool,
    pub ops: OpMetrics,
    pub wall_us: u64,
}

// ============================================================================
// Stack-allocated univariate polynomial (degree <= 6, zero heap allocations)
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Poly7<E: Copy + Eq + Default> {
    pub c: [E; 7],
    pub len: usize,
}

impl<E: Copy + Eq + Default> Poly7<E> {
    #[inline]
    pub fn zero<F: FieldCtx<Elem = E>>(ctx: &F) -> Self {
        Self {
            c: [ctx.zero(); 7],
            len: 1,
        }
    }

    #[inline]
    pub fn one<F: FieldCtx<Elem = E>>(ctx: &F) -> Self {
        let mut c = [ctx.zero(); 7];
        c[0] = ctx.one();
        Self { c, len: 1 }
    }

    pub fn from_slice<F: FieldCtx<Elem = E>>(ctx: &F, s: &[E]) -> Self {
        assert!(!s.is_empty() && s.len() <= 7);
        let mut c = [ctx.zero(); 7];
        c[..s.len()].copy_from_slice(s);
        let mut out = Self { c, len: s.len() };
        out.trim(ctx);
        out
    }

    #[inline]
    pub fn trim<F: FieldCtx<Elem = E>>(&mut self, ctx: &F) {
        let z = ctx.zero();
        while self.len > 1 && self.c[self.len - 1] == z {
            self.len -= 1;
        }
    }

    #[inline]
    pub fn is_zero<F: FieldCtx<Elem = E>>(&self, ctx: &F) -> bool {
        self.len == 1 && self.c[0] == ctx.zero()
    }

    #[inline]
    pub fn is_one<F: FieldCtx<Elem = E>>(&self, ctx: &F) -> bool {
        self.len == 1 && self.c[0] == ctx.one()
    }

    #[inline]
    pub fn deg(&self) -> usize {
        self.len - 1
    }

    #[inline]
    pub fn eval<F: FieldCtx<Elem = E>>(&self, ctx: &F, x: E, m: &mut OpMetrics) -> E {
        let mut acc = ctx.zero();
        for i in (0..self.len).rev() {
            acc = ctx.add(ctx.mul(acc, x, m), self.c[i], m);
        }
        acc
    }
}

pub fn p_add<F: FieldCtx>(
    ctx: &F,
    a: &Poly7<F::Elem>,
    b: &Poly7<F::Elem>,
    m: &mut OpMetrics,
) -> Poly7<F::Elem> {
    let len = a.len.max(b.len);
    let z = ctx.zero();
    let mut c = [z; 7];
    for (i, slot) in c.iter_mut().enumerate().take(len) {
        let av = if i < a.len { a.c[i] } else { z };
        let bv = if i < b.len { b.c[i] } else { z };
        *slot = ctx.add(av, bv, m);
    }
    let mut out = Poly7 { c, len };
    out.trim(ctx);
    out
}

pub fn p_sub<F: FieldCtx>(
    ctx: &F,
    a: &Poly7<F::Elem>,
    b: &Poly7<F::Elem>,
    m: &mut OpMetrics,
) -> Poly7<F::Elem> {
    let len = a.len.max(b.len);
    let z = ctx.zero();
    let mut c = [z; 7];
    for (i, slot) in c.iter_mut().enumerate().take(len) {
        let av = if i < a.len { a.c[i] } else { z };
        let bv = if i < b.len { b.c[i] } else { z };
        *slot = ctx.sub(av, bv, m);
    }
    let mut out = Poly7 { c, len };
    out.trim(ctx);
    out
}

pub fn p_neg<F: FieldCtx>(ctx: &F, a: &Poly7<F::Elem>, m: &mut OpMetrics) -> Poly7<F::Elem> {
    let mut c = [ctx.zero(); 7];
    for (i, slot) in c.iter_mut().enumerate().take(a.len) {
        *slot = ctx.neg(a.c[i], m);
    }
    let mut out = Poly7 { c, len: a.len };
    out.trim(ctx);
    out
}

pub fn p_mul<F: FieldCtx>(
    ctx: &F,
    a: &Poly7<F::Elem>,
    b: &Poly7<F::Elem>,
    m: &mut OpMetrics,
) -> Poly7<F::Elem> {
    if a.is_zero(ctx) || b.is_zero(ctx) {
        return Poly7::zero(ctx);
    }
    let len = a.len + b.len - 1;
    assert!(len <= 7);
    let mut c = [ctx.zero(); 7];
    for i in 0..a.len {
        for j in 0..b.len {
            let prod = ctx.mul(a.c[i], b.c[j], m);
            c[i + j] = ctx.add(c[i + j], prod, m);
        }
    }
    let mut out = Poly7 { c, len };
    out.trim(ctx);
    out
}

pub fn p_divmod<F: FieldCtx>(
    ctx: &F,
    a: &Poly7<F::Elem>,
    b: &Poly7<F::Elem>,
    m: &mut OpMetrics,
) -> (Poly7<F::Elem>, Poly7<F::Elem>) {
    assert!(!b.is_zero(ctx));
    let mut rem = *a;
    if rem.len < b.len {
        return (Poly7::zero(ctx), rem);
    }
    let inv_lc = if b.c[b.len - 1] == ctx.one() {
        ctx.one()
    } else {
        ctx.inv(b.c[b.len - 1], m).unwrap()
    };
    let mut quo_c = [ctx.zero(); 7];
    let quo_len = rem.len - b.len + 1;
    while rem.len >= b.len && !rem.is_zero(ctx) {
        let shift = rem.len - b.len;
        let lead = rem.c[rem.len - 1];
        let fac = if inv_lc == ctx.one() {
            lead
        } else {
            ctx.mul(lead, inv_lc, m)
        };
        quo_c[shift] = fac;
        for i in 0..b.len {
            let prod = ctx.mul(fac, b.c[i], m);
            rem.c[shift + i] = ctx.sub(rem.c[shift + i], prod, m);
        }
        rem.trim(ctx);
    }
    let mut quo = Poly7 {
        c: quo_c,
        len: quo_len,
    };
    quo.trim(ctx);
    (quo, rem)
}

pub fn p_monic<F: FieldCtx>(ctx: &F, a: &Poly7<F::Elem>, m: &mut OpMetrics) -> Poly7<F::Elem> {
    if a.is_zero(ctx) || a.c[a.len - 1] == ctx.one() {
        return *a;
    }
    let inv = ctx.inv(a.c[a.len - 1], m).unwrap();
    let mut c = [ctx.zero(); 7];
    for (i, slot) in c.iter_mut().enumerate().take(a.len - 1) {
        *slot = ctx.mul(a.c[i], inv, m);
    }
    c[a.len - 1] = ctx.one();
    Poly7 { c, len: a.len }
}

pub type PolyTriple<E> = (Poly7<E>, Poly7<E>, Poly7<E>);
pub type CantorProbe<E> = (E, E, [E; 4], bool);

pub fn p_xgcd<F: FieldCtx>(
    ctx: &F,
    a: &Poly7<F::Elem>,
    b: &Poly7<F::Elem>,
    m: &mut OpMetrics,
) -> PolyTriple<F::Elem> {
    let mut old_r = *a;
    let mut r = *b;
    let mut old_s = Poly7::one(ctx);
    let mut s = Poly7::zero(ctx);
    let mut old_t = Poly7::zero(ctx);
    let mut t = Poly7::one(ctx);
    while !r.is_zero(ctx) {
        let (quo, rem) = p_divmod(ctx, &old_r, &r, m);
        old_r = r;
        r = rem;
        let qs = p_mul(ctx, &quo, &s, m);
        let ns = p_sub(ctx, &old_s, &qs, m);
        old_s = s;
        s = ns;
        let qt = p_mul(ctx, &quo, &t, m);
        let nt = p_sub(ctx, &old_t, &qt, m);
        old_t = t;
        t = nt;
    }
    if old_r.c[old_r.len - 1] == ctx.one() {
        return (old_r, old_s, old_t);
    }
    let inv = ctx.inv(old_r.c[old_r.len - 1], m).unwrap();
    let scale = |p: &Poly7<F::Elem>, m: &mut OpMetrics| -> Poly7<F::Elem> {
        let mut c = [ctx.zero(); 7];
        for (i, slot) in c.iter_mut().enumerate().take(p.len) {
            *slot = ctx.mul(p.c[i], inv, m);
        }
        let mut out = Poly7 { c, len: p.len };
        out.trim(ctx);
        out
    };
    (scale(&old_r, m), scale(&old_s, m), scale(&old_t, m))
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CantorDiv<E: Copy + Eq + Default> {
    pub u: Poly7<E>,
    pub v: Poly7<E>,
}

impl<E: Copy + Eq + Default> CantorDiv<E> {
    #[inline]
    pub fn zero<F: FieldCtx<Elem = E>>(ctx: &F) -> Self {
        Self {
            u: Poly7::one(ctx),
            v: Poly7::zero(ctx),
        }
    }
}

pub fn cantor_reduce<F: FieldCtx>(
    ctx: &F,
    mut u: Poly7<F::Elem>,
    mut v: Poly7<F::Elem>,
    f5: &Poly7<F::Elem>,
    m: &mut OpMetrics,
) -> CantorDiv<F::Elem> {
    while u.deg() > 2 {
        let v2 = p_mul(ctx, &v, &v, m);
        let num = p_sub(ctx, f5, &v2, m);
        if num.is_zero(ctx) {
            return CantorDiv::zero(ctx);
        }
        let (u_raw, rem) = p_divmod(ctx, &num, &u, m);
        debug_assert!(rem.is_zero(ctx));
        let u_new = p_monic(ctx, &u_raw, m);
        let neg_v = p_neg(ctx, &v, m);
        let (_, v_new) = p_divmod(ctx, &neg_v, &u_new, m);
        u = u_new;
        v = v_new;
    }
    let (_, v_fin) = p_divmod(ctx, &v, &u, m);
    CantorDiv { u, v: v_fin }
}

pub fn cantor_add_full<F: FieldCtx>(
    ctx: &F,
    d1: &CantorDiv<F::Elem>,
    d2: &CantorDiv<F::Elem>,
    f5: &Poly7<F::Elem>,
    m: &mut OpMetrics,
) -> CantorDiv<F::Elem> {
    let (g1, e1, e2) = p_xgcd(ctx, &d1.u, &d2.u, m);
    let (u_comp, v_comp) = if g1.is_one(ctx) {
        let dv = p_sub(ctx, &d2.v, &d1.v, m);
        let (_, tmp) = p_divmod(ctx, &p_mul(ctx, &e1, &dv, m), &d2.u, m);
        let v_out = p_add(ctx, &d1.v, &p_mul(ctx, &d1.u, &tmp, m), m);
        let u_out = p_mul(ctx, &d1.u, &d2.u, m);
        (u_out, v_out)
    } else {
        let v_sum = p_add(ctx, &d1.v, &d2.v, m);
        let (d, c1, c2) = p_xgcd(ctx, &g1, &v_sum, m);
        let s1 = p_mul(ctx, &c1, &e1, m);
        let s2 = p_mul(ctx, &c1, &e2, m);
        let (u1d, _) = p_divmod(ctx, &d1.u, &d, m);
        let (u2d, _) = p_divmod(ctx, &d2.u, &d, m);
        let u_out = p_monic(ctx, &p_mul(ctx, &u1d, &u2d, m), m);
        // Use degree-safe intermediate dividend mod u_out to stay within Poly7
        let (_, s1_m) = p_divmod(ctx, &s1, &u_out, m);
        let (_, s2_m) = p_divmod(ctx, &s2, &u_out, m);
        let (_, c2_m) = p_divmod(ctx, &c2, &u_out, m);
        // Compute ((s1 * u1 * v2 + s2 * u2 * v1 + c2 * (v1 * v2 + f5)) / d) mod u_out:
        // Equivalently: s1 * (u1/d) * v2 + s2 * (u2/d) * v1 + c2 * ((v1 * v2 + f5) / d) mod u_out!
        let v1v2_f5 = p_add(ctx, &p_mul(ctx, &d1.v, &d2.v, m), f5, m);
        let (v1v2_f5_d, _) = p_divmod(ctx, &v1v2_f5, &d, m);
        let (_, t1_a) = p_divmod(ctx, &p_mul(ctx, &s1_m, &u1d, m), &u_out, m);
        let (_, t1) = p_divmod(ctx, &p_mul(ctx, &t1_a, &d2.v, m), &u_out, m);
        let (_, t2_a) = p_divmod(ctx, &p_mul(ctx, &s2_m, &u2d, m), &u_out, m);
        let (_, t2) = p_divmod(ctx, &p_mul(ctx, &t2_a, &d1.v, m), &u_out, m);
        let (_, rem_f) = p_divmod(ctx, &v1v2_f5_d, &u_out, m);
        let (_, t3) = p_divmod(ctx, &p_mul(ctx, &c2_m, &rem_f, m), &u_out, m);
        let v_out = p_add(ctx, &p_add(ctx, &t1, &t2, m), &t3, m);
        (u_out, v_out)
    };
    cantor_reduce(ctx, u_comp, v_comp, f5, m)
}

/// 1-inversion fused Harley-Cantor probe for `d1 + d2` on `Y^2 = X^5 + f3 X^3 + f2 X^2 + f1 X + f0`
/// (`f4 == 0`). When `deg(u1) == deg(u2) == 2` and `gcd(u1, u2) == 1`, computes `(u1_new, u0_new)`
/// of the reduced monic quadratic `u_new(X) = X^2 + u1_new X + u0_new` using **1 single field inversion**
/// and returns `(u1_new, u0_new, [w0, w1, w2, w3])` where `v_new(r) == -v_comp(r)` at any root `r`
/// of `u_new`! Falls back to `cantor_add_full` on degenerate cases (`< 0.1%`).
#[inline]
pub fn cantor_probe_deg2<F: FieldCtx>(
    ctx: &F,
    d1: &CantorDiv<F::Elem>,
    d2: &CantorDiv<F::Elem>,
    f5: &Poly7<F::Elem>,
    m: &mut OpMetrics,
) -> Option<CantorProbe<F::Elem>> {
    let z = ctx.zero();
    if d1.u.len == 3 && d2.u.len == 3 {
        let (a0, a1) = (d1.u.c[0], d1.u.c[1]);
        let (b0, b1) = (d2.u.c[0], d2.u.c[1]);
        let r1 = ctx.sub(a1, b1, m);
        let r0 = ctx.sub(a0, b0, m);
        if r1 != z {
            let r0_sq = ctx.sqr(r0, m);
            let r1_sq = ctx.sqr(r1, m);
            let b1_r1 = ctx.mul(b1, r1, m);
            let s0 = ctx.sub(r0, b1_r1, m); // r0 - b1*r1
            // res = r0*(r0 - b1*r1) + b0*r1^2 = r0^2 - b1*r0*r1 + b0*r1^2
            let res = ctx.add(ctx.mul(r0, s0, m), ctx.mul(b0, r1_sq, m), m);
            let _ = r0_sq;
            if res != z {
                let c0 = d1.v.c[0];
                let c1 = if d1.v.len > 1 { d1.v.c[1] } else { z };
                let e0 = d2.v.c[0];
                let e1 = if d2.v.len > 1 { d2.v.c[1] } else { z };
                let dv1 = ctx.sub(e1, c1, m);
                let dv0 = ctx.sub(e0, c0, m);
                let r1_dv1 = ctx.mul(r1, dv1, m);
                let t1_un = ctx.add(
                    ctx.sub(ctx.mul(s0, dv1, m), ctx.mul(r1, dv0, m), m),
                    ctx.mul(r1_dv1, b1, m),
                    m,
                );
                if t1_un == z {
                    // w3 == 0 => deg(u_new) <= 1, cannot yield 2 distinct factor-base roots!
                    return None;
                }
                let t0_un = ctx.add(ctx.mul(s0, dv0, m), ctx.mul(r1_dv1, b0, m), m);
                // Fused single inversion of (res * t1_un^2)
                let t1_un_sq = ctx.sqr(t1_un, m);
                let prod_den = ctx.mul(res, t1_un_sq, m);
                let inv_all = ctx.inv(prod_den, m).unwrap();
                let inv_res = ctx.mul(t1_un_sq, inv_all, m);
                let res_sq = ctx.sqr(res, m);
                let res_cu = ctx.mul(res_sq, res, m);
                let inv_w3_sq = ctx.mul(res_cu, inv_all, m);
                let inv_k2 = ctx.neg(inv_w3_sq, m);

                let t1 = ctx.mul(t1_un, inv_res, m); // w3
                let t0 = ctx.mul(t0_un, inv_res, m);
                let w3 = t1;
                let w2 = ctx.add(t0, ctx.mul(a1, t1, m), m);
                let w1 = ctx.add(c1, ctx.add(ctx.mul(a0, t1, m), ctx.mul(a1, t0, m), m), m);
                let w0 = ctx.add(c0, ctx.mul(a0, t0, m), m);

                let q3 = ctx.add(a1, b1, m);
                let q2 = ctx.add(ctx.add(a0, b0, m), ctx.mul(a1, b1, m), m);
                let k2 = ctx.neg(ctx.sqr(w3, m), m);
                let two_w3 = ctx.add(w3, w3, m);
                let n5 = ctx.sub(ctx.one(), ctx.mul(two_w3, w2, m), m);
                let n4 = ctx.sub(f5.c[4], ctx.add(ctx.sqr(w2, m), ctx.mul(two_w3, w1, m), m), m);
                let k1 = ctx.sub(n5, ctx.mul(k2, q3, m), m);
                let k0 = ctx.sub(ctx.sub(n4, ctx.mul(k2, q2, m), m), ctx.mul(k1, q3, m), m);

                let u1_new = ctx.mul(k1, inv_k2, m);
                let u0_new = ctx.mul(k0, inv_k2, m);
                return Some((u1_new, u0_new, [w0, w1, w2, w3], true));
            }
        }
    }
    let full = cantor_add_full(ctx, d1, d2, f5, m);
    if full.u.len == 3 {
        let v0 = full.v.c[0];
        let v1 = if full.v.len > 1 { full.v.c[1] } else { z };
        Some((full.u.c[1], full.u.c[0], [v0, v1, z, z], false))
    } else {
        None
    }
}

// ============================================================================
// 1. Universal General-(a, b) Chebyshev–Kuhn Degree-3 Genus-2 Coset-Chain IC
// ============================================================================

/// Solves `[x_secret]G == Q` on *any* certified short-Weierstrass curve `E_{a,b} : y^2 = x^3 + a x + b`
/// (`a != 0` or `a == 0`, over `Fp`, `Fq2`, or `Fq3`) via the universal degree-3 Chebyshev–Kuhn
/// genus-2 cover `C_{a,b}^{(3)} : V^2 = (U^2 + 12 a)(U^3 + 9 a U - 27 b) -> E_{a,b}` with dynamic
/// known factor-base coset offsets (`0` auxiliary-factor unknowns, `deg_residual == 2`).
pub fn solve_kuhn_deg3_coset_ic<F: FieldCtx>(
    curve: &SwCurve<F>,
    target_q: (F::Elem, F::Elem),
    desired_fb: Option<usize>,
    arm_name: &'static str,
) -> ArmMetrics {
    assert!(curve.is_on_curve(Some(target_q)));
    let ctx = &curve.ctx;
    let n = curve.n;
    let card = ctx.card();
    let t0 = Instant::now();
    let mut ops = OpMetrics::default();

    let a = curve.a;
    let b = curve.b;
    // F_5(U) = (U^2 + 12 a)(U^3 + 9 a U - 27 b)
    //        = U^5 + 21 a U^3 - 27 b U^2 + 108 a^2 U - 324 a b
    let a2 = ctx.sqr(a, &mut ops);
    let ab = ctx.mul(a, b, &mut ops);
    let f0 = ctx.neg(ctx.mul(ctx.from_u64(324), ab, &mut ops), &mut ops);
    let f1 = ctx.mul(ctx.from_u64(108), a2, &mut ops);
    let f2 = ctx.neg(ctx.mul(ctx.from_u64(27), b, &mut ops), &mut ops);
    let f3 = ctx.mul(ctx.from_u64(21), a, &mut ops);
    let f5 = Poly7::from_slice(ctx, &[f0, f1, f2, f3, ctx.zero(), ctx.one()]);

    let twelve_a = ctx.mul(ctx.from_u64(12), a, &mut ops);
    let nine_a = ctx.mul(ctx.from_u64(9), a, &mut ops);
    let t27_b = ctx.mul(ctx.from_u64(27), b, &mut ops);
    let w0_div = CantorDiv {
        u: Poly7::from_slice(ctx, &[twelve_a, ctx.zero(), ctx.one()]),
        v: Poly7::zero(ctx),
    };

    let inv9 = ctx.inv(ctx.from_u64(9), &mut ops).unwrap();
    let inv27 = ctx.inv(ctx.from_u64(27), &mut ops).unwrap();

    let max_fb = ((0.43 * (n as f64).sqrt()) as usize).max(6);
    let target_fb = desired_fb.unwrap_or(max_fb).min(max_fb);
    assert!((target_fb as f64) < 0.45 * (n as f64).sqrt());

    let mut c_pts: Vec<(F::Elem, F::Elem)> = Vec::with_capacity(target_fb);
    for idx in 0..card {
        let u_val = ctx.index_to_elem(idx);
        let u2 = ctx.sqr(u_val, &mut ops);
        let u2p12a = ctx.add(u2, twelve_a, &mut ops);
        if u2p12a == ctx.zero() {
            continue;
        }
        let u3 = ctx.mul(u2, u_val, &mut ops);
        let fac2 = ctx.sub(
            ctx.add(u3, ctx.mul(nine_a, u_val, &mut ops), &mut ops),
            t27_b,
            &mut ops,
        );
        let rhs = ctx.mul(u2p12a, fac2, &mut ops);
        if !ctx.is_square_non_zero(rhs, &mut ops) {
            continue;
        }
        let v_val = ctx.sqrt(rhs, &mut ops).unwrap();
        // Certify phi_2(u_val, v_val) lands on E_{a,b}
        let inv_u2p = ctx.inv(u2p12a, &mut ops).unwrap();
        let x_img = ctx.mul(
            ctx.sub(u3, ctx.mul(ctx.from_u64(108), b, &mut ops), &mut ops),
            ctx.mul(inv9, inv_u2p, &mut ops),
            &mut ops,
        );
        let y_fac = ctx.add(
            ctx.add(
                u3,
                ctx.mul(ctx.mul(ctx.from_u64(36), a, &mut ops), u_val, &mut ops),
                &mut ops,
            ),
            ctx.mul(ctx.from_u64(216), b, &mut ops),
            &mut ops,
        );
        let y_img = ctx.mul(
            ctx.mul(y_fac, v_val, &mut ops),
            ctx.mul(inv27, ctx.sqr(inv_u2p, &mut ops), &mut ops),
            &mut ops,
        );
        assert!(curve.is_on_curve(Some((x_img, y_img))));
        c_pts.push((u_val, v_val));
        if c_pts.len() == target_fb {
            break;
        }
    }
    let fb_size = c_pts.len();
    assert!(fb_size >= 6);

    // Pullback homomorphism Phi_2 : E_{a,b} -> Jac(C_{a,b}^{(3)})
    // x0 = (U^3 - 108 b) / (9(U^2 + 12 a)) <=> U^3 - 9 x0 U^2 - 108 (a x0 + b) = 0
    let t36_a = ctx.mul(ctx.from_u64(36), a, &mut ops);
    let t216_b = ctx.mul(ctx.from_u64(216), b, &mut ops);
    let pullback_phi2 = |pt: (F::Elem, F::Elem), m: &mut OpMetrics| -> CantorDiv<F::Elem> {
        let (x0, y0) = pt;
        let ax0_pb = ctx.add(ctx.mul(a, x0, m), b, m);
        let c0 = ctx.neg(ctx.mul(ctx.from_u64(108), ax0_pb, m), m);
        let c2 = ctx.neg(ctx.mul(ctx.from_u64(9), x0, m), m);
        let u3_p = Poly7::from_slice(ctx, &[c0, ctx.zero(), c2, ctx.one()]);
        let denom = Poly7::from_slice(ctx, &[t216_b, t36_a, ctx.zero(), ctx.one()]);
        let (g, inv_d, _) = p_xgcd(ctx, &denom, &u3_p, m);
        assert!(g.is_one(ctx));
        let u2p = Poly7::from_slice(ctx, &[twelve_a, ctx.zero(), ctx.one()]);
        let u2p_sq = p_mul(ctx, &u2p, &u2p, m);
        let scale = Poly7::from_slice(ctx, &[ctx.mul(ctx.from_u64(27), y0, m)]);
        let num_a = p_mul(ctx, &u2p_sq, &scale, m);
        let (_, num_mod) = p_divmod(ctx, &num_a, &u3_p, m);
        let (_, v3_p) = p_divmod(ctx, &p_mul(ctx, &num_mod, &inv_d, m), &u3_p, m);
        let raw = cantor_reduce(ctx, u3_p, v3_p, &f5, m);
        cantor_add_full(ctx, &raw, &w0_div, &f5, m)
    };

    let dg = pullback_phi2(curve.gen, &mut ops);
    let dq = pullback_phi2(target_q, &mut ops);
    let g2 = curve.ec_add(Some(curve.gen), Some(curve.gen), &mut ops).unwrap();
    assert_eq!(
        cantor_add_full(ctx, &dg, &dg, &f5, &mut ops),
        pullback_phi2(g2, &mut ops),
        "Kuhn degree-3 pullback homomorphism check failed"
    );

    // Build 1-pt factor-base divisors & exact pair-polynomial hash table
    // (-(b_i + b_j), b_i * b_j) -> (i, j) (0 discriminant sqrts needed!)
    let mut base_1pt = Vec::with_capacity(fb_size);
    for &(ub, vb) in &c_pts {
        base_1pt.push(CantorDiv {
            u: Poly7::from_slice(ctx, &[ctx.neg(ub, &mut ops), ctx.one()]),
            v: Poly7::from_slice(ctx, &[vb]),
        });
    }
    let npairs = fb_size * (fb_size - 1) / 2;
    let mut pair_map: HashMap<(F::Elem, F::Elem), (usize, usize)> = HashMap::with_capacity(npairs);
    for i in 0..fb_size {
        for j in (i + 1)..fb_size {
            let sum_neg = ctx.neg(ctx.add(c_pts[i].0, c_pts[j].0, &mut ops), &mut ops);
            let prod = ctx.mul(c_pts[i].0, c_pts[j].0, &mut ops);
            pair_map.insert((sum_neg, prod), (i, j));
        }
    }

    let fn_ctx = Fp::new(n);
    let ncols = fb_size + 2;
    let col_g = fb_size;
    let col_q = fb_size + 1;

    // Initial coset bank (512 known factor-base linear combinations) + dynamic extension
    let init_bank = 512usize;
    let mut fb_offsets: Vec<(Vec<u64>, CantorDiv<F::Elem>)> = Vec::with_capacity(init_bank);
    let mut cur_coset_div = CantorDiv::zero(ctx);
    let mut cur_coset_coeffs = vec![0u64; fb_size];
    let mut coset_k = 0usize;
    while fb_offsets.len() < init_bank {
        let idx = (coset_k * 7 + (coset_k / fb_size) + 1) % fb_size;
        coset_k += 1;
        cur_coset_div = cantor_add_full(ctx, &cur_coset_div, &base_1pt[idx], &f5, &mut ops);
        cur_coset_coeffs[idx] = (cur_coset_coeffs[idx] + 1) % n;
        if cur_coset_div.u.len == 3 {
            fb_offsets.push((cur_coset_coeffs.clone(), cur_coset_div));
        }
    }

    let mut rows: Vec<Vec<u64>> = Vec::new();
    let mut trials = 0u64;
    let mut ua = 1u64;
    let mut va = 0u64;
    let mut da = dg;
    let mut ub = 0u64;
    let mut vb = 1u64;
    let mut db = dq;
    let mut step = 0u64;

    let ker = loop {
        step += 1;
        // Periodically refresh coset bank whenever outer walk approaches subgroup period n
        if step.is_multiple_of((n / 2).max(64)) {
            da = cantor_add_full(ctx, &da, &dq, &f5, &mut ops);
            va = (va + 1) % n;
            for slot in fb_offsets.iter_mut() {
                let idx = (coset_k * 11 + (coset_k / fb_size) + 3) % fb_size;
                coset_k += 1;
                cur_coset_div = cantor_add_full(ctx, &cur_coset_div, &base_1pt[idx], &f5, &mut ops);
                cur_coset_coeffs[idx] = (cur_coset_coeffs[idx] + 1) % n;
                if cur_coset_div.u.len == 3 {
                    *slot = (cur_coset_coeffs.clone(), cur_coset_div);
                }
            }
        }
        let (us, vs, d_base) = if (step & 1) == 1 {
            da = cantor_add_full(ctx, &da, &dg, &f5, &mut ops);
            ua = (ua + 1) % n;
            (ua, va, da)
        } else {
            db = cantor_add_full(ctx, &db, &da, &f5, &mut ops);
            ub = (ub + ua) % n;
            vb = (vb + va) % n;
            (ub, vb, db)
        };

        let mut solved = None;
        for (off_coeffs, d_off) in &fb_offsets {
            trials += 1;
            let Some((u1_n, u0_n, w_poly, is_neg_vcomp)) =
                cantor_probe_deg2(ctx, &d_base, d_off, &f5, &mut ops)
            else {
                continue;
            };
            let Some(&(i1, i2)) = pair_map.get(&(u1_n, u0_n)) else {
                continue;
            };
            let eval_v = |r: F::Elem, m: &mut OpMetrics| -> F::Elem {
                if is_neg_vcomp {
                    // v_new(r) = -(((w3 * r + w2) * r + w1) * r + w0)
                    let t = ctx.add(ctx.mul(w_poly[3], r, m), w_poly[2], m);
                    let t = ctx.add(ctx.mul(t, r, m), w_poly[1], m);
                    let val = ctx.add(ctx.mul(t, r, m), w_poly[0], m);
                    ctx.neg(val, m)
                } else {
                    ctx.add(w_poly[0], ctx.mul(w_poly[1], r, m), m)
                }
            };
            let vr1 = eval_v(c_pts[i1].0, &mut ops);
            let vr2 = eval_v(c_pts[i2].0, &mut ops);
            let s1: i128 = if vr1 == c_pts[i1].1 { 1 } else { -1 };
            let s2: i128 = if vr2 == c_pts[i2].1 { 1 } else { -1 };

            let mut row = off_coeffs.clone();
            row.resize(ncols, 0);
            row[i1] = (row[i1] + fn_ctx.norm(-s1)) % n;
            row[i2] = (row[i2] + fn_ctx.norm(-s2)) % n;
            row[col_g] = us % n;
            row[col_q] = vs % n;
            rows.push(row);
            if rows.len() >= ncols - 1 {
                if let (_, Some(kv)) = rref_homog_mod_n(&rows, ncols, col_g, n, &mut ops) {
                    solved = Some(kv);
                    break;
                }
            }
        }
        if let Some(kv) = solved {
            break kv;
        }
    };

    let mut m_ver = OpMetrics::default();
    let x_rec = fn_ctx.mul_u(
        ker[col_q],
        fn_ctx.inv_u(ker[col_g], &mut m_ver).unwrap(),
        &mut m_ver,
    );
    let ok = curve.ec_mul(x_rec, Some(curve.gen), &mut m_ver) == Some(target_q);
    assert!(ok, "Kuhn degree-3 coset-chain [x_rec]G == Q verification failed!");

    ArmMetrics {
        arm_name,
        fb_size,
        residual_degree: 2,
        extra_unknowns: 0,
        trials,
        rows_collected: rows.len(),
        recovered_scalar: x_rec,
        verified: ok,
        ops,
        wall_us: t0.elapsed().as_micros() as u64,
    }
}

// ============================================================================
// 2. Generic Native Genus-1 Semaev S_3 Pure-IC (2-core col_G-pivot RREF)
// ============================================================================

pub fn solve_native_s3_ic<F: FieldCtx>(
    curve: &SwCurve<F>,
    target_q: (F::Elem, F::Elem),
    desired_fb: Option<usize>,
    arm_name: &'static str,
) -> ArmMetrics {
    assert!(curve.is_on_curve(Some(target_q)));
    let ctx = &curve.ctx;
    let n = curve.n;
    let card = ctx.card();
    let t0 = Instant::now();
    let mut ops = OpMetrics::default();

    let max_fb = ((0.43 * (n as f64).sqrt()) as usize).max(6);
    let target_fb = desired_fb.unwrap_or(max_fb).min(max_fb);
    assert!((target_fb as f64) < 0.45 * (n as f64).sqrt());

    let mut fb_pts: Vec<(F::Elem, F::Elem)> = Vec::with_capacity(target_fb);
    let mut x_to_fb: HashMap<F::Elem, (usize, F::Elem)> = HashMap::with_capacity(target_fb);
    for idx in 0..card {
        let xv = ctx.index_to_elem(idx);
        let rhs = curve.eval_f(xv, &mut ops);
        if ctx.is_square_non_zero(rhs, &mut ops) {
            let yv = ctx.sqrt(rhs, &mut ops).unwrap();
            let proj = if curve.cofactor == 1 {
                Some((xv, yv))
            } else {
                curve.ec_mul(curve.cofactor, Some((xv, yv)), &mut ops)
            };
            if let Some((xg, yg)) = proj {
                if yg != ctx.zero() && !x_to_fb.contains_key(&xg) {
                    let i = fb_pts.len();
                    fb_pts.push((xg, yg));
                    x_to_fb.insert(xg, (i, yg));
                    if fb_pts.len() == target_fb {
                        break;
                    }
                }
            }
        }
    }
    let fb_size = fb_pts.len();
    assert!(fb_size >= 6);

    let fn_ctx = Fp::new(n);
    let ncols = fb_size + 2;
    let col_g = fb_size;
    let col_q = fb_size + 1;
    let mut rows: Vec<Vec<u64>> = Vec::new();
    let mut trials = 0u64;
    let mut ua = 1u64;
    let mut va = 0u64;
    let mut pa: EcPt<F::Elem> = Some(curve.gen);
    let mut ub = 0u64;
    let mut vb = 1u64;
    let mut pb: EcPt<F::Elem> = Some(target_q);
    let mut step = 0u64;

    let ker = loop {
        step += 1;
        if step.is_multiple_of((n / 2).max(128)) {
            pa = curve.ec_add(pa, Some(target_q), &mut ops);
            va = (va + 1) % n;
        }
        let (us, vs, r_cur) = if (step & 1) == 1 {
            pa = curve.ec_add(pa, Some(curve.gen), &mut ops);
            ua = (ua + 1) % n;
            (ua, va, pa)
        } else {
            pb = curve.ec_add(pb, pa, &mut ops);
            ub = (ub + ua) % n;
            vb = (vb + va) % n;
            (ub, vb, pb)
        };
        let Some((xr, yr)) = r_cur else {
            continue;
        };
        let mut solved = None;
        for (idx1, &(x1, y1)) in fb_pts.iter().enumerate() {
            if x1 == xr {
                continue;
            }
            let inv_dx = ctx.inv(ctx.sub(x1, xr, &mut ops), &mut ops).unwrap();
            for sgn1 in [1i128, -1i128] {
                trials += 1;
                let y1s = if sgn1 == 1 { y1 } else { ctx.neg(y1, &mut ops) };
                let lam = ctx.mul(ctx.sub(y1s, yr, &mut ops), inv_dx, &mut ops);
                let x2 = ctx.sub(ctx.sub(ctx.sqr(lam, &mut ops), xr, &mut ops), x1, &mut ops);
                if let Some(&(idx2, y2_can)) = x_to_fb.get(&x2) {
                    let y2_sum = ctx.sub(
                        ctx.mul(lam, ctx.sub(xr, x2, &mut ops), &mut ops),
                        yr,
                        &mut ops,
                    );
                    let sgn2: i128 = if y2_sum == y2_can { 1 } else { -1 };
                    let mut row = vec![0u64; ncols];
                    row[col_g] = us % n;
                    row[col_q] = vs % n;
                    row[idx1] = (row[idx1] + fn_ctx.norm(sgn1)) % n;
                    row[idx2] = (row[idx2] + fn_ctx.norm(-sgn2)) % n;
                    rows.push(row);
                    if rows.len() >= ncols - 1 {
                        if let (_, Some(kv)) = rref_homog_mod_n(&rows, ncols, col_g, n, &mut ops) {
                            solved = Some(kv);
                            break;
                        }
                    }
                }
            }
            if solved.is_some() {
                break;
            }
        }
        if let Some(kv) = solved {
            break kv;
        }
    };

    let mut m_ver = OpMetrics::default();
    let x_rec = fn_ctx.mul_u(
        ker[col_q],
        fn_ctx.inv_u(ker[col_g], &mut m_ver).unwrap(),
        &mut m_ver,
    );
    let ok = curve.ec_mul(x_rec, Some(curve.gen), &mut m_ver) == Some(target_q);
    assert!(ok, "Native S_3 [x_rec]G == Q verification failed!");

    ArmMetrics {
        arm_name,
        fb_size,
        residual_degree: 1,
        extra_unknowns: 0,
        trials,
        rows_collected: rows.len(),
        recovered_scalar: x_rec,
        verified: ok,
        ops,
        wall_us: t0.elapsed().as_micros() as u64,
    }
}

// ============================================================================
// 3. Isolated Pollard Rho Baseline (3-Partition Brent Cycle Detection)
// ============================================================================

pub fn solve_pollard_rho<F: FieldCtx>(
    curve: &SwCurve<F>,
    target_q: (F::Elem, F::Elem),
    seed: u64,
    arm_name: &'static str,
) -> ArmMetrics {
    assert!(curve.is_on_curve(Some(target_q)));
    let ctx = &curve.ctx;
    let n = curve.n;
    let fn_ctx = Fp::new(n);
    let t0 = Instant::now();
    let mut ops = OpMetrics::default();
    let mut steps_total = 0u64;

    let step_fn = |pt: EcPt<F::Elem>,
                   a: u64,
                   b: u64,
                   salt: u64,
                   ops: &mut OpMetrics|
     -> (EcPt<F::Elem>, u64, u64) {
        let tag = match pt {
            None => 0u64,
            Some((x, _)) => splitmix64(ctx.elem_to_index(x) ^ salt) % 3,
        };
        match tag {
            0 => (curve.ec_add(pt, Some(curve.gen), ops), (a + 1) % n, b),
            1 => (
                curve.ec_add(pt, pt, ops),
                (2 * a) % n,
                (2 * b) % n,
            ),
            _ => (curve.ec_add(pt, Some(target_q), ops), a, (b + 1) % n),
        }
    };

    let mut attempt = 0u64;
    let x_rec = loop {
        let salt = splitmix64(seed ^ attempt.wrapping_mul(0x9e3779b9));
        attempt += 1;
        let mut a_tort = (splitmix64(salt ^ 1) % (n - 1)) + 1;
        let mut b_tort = splitmix64(salt ^ 2) % n;
        let p_a = curve.ec_mul(a_tort, Some(curve.gen), &mut ops);
        let p_b = curve.ec_mul(b_tort, Some(target_q), &mut ops);
        let mut tort = curve.ec_add(p_a, p_b, &mut ops);

        let mut hare = tort;
        let mut a_hare = a_tort;
        let mut b_hare = b_tort;

        let mut power = 1u64;
        let mut lam = 1u64;
        let solved = loop {
            if power == lam {
                tort = hare;
                a_tort = a_hare;
                b_tort = b_hare;
                power <<= 1;
                lam = 0;
            }
            let (nh, na, nb) = step_fn(hare, a_hare, b_hare, salt, &mut ops);
            hare = nh;
            a_hare = na;
            b_hare = nb;
            lam += 1;
            steps_total += 1;

            if hare == tort {
                let db = fn_ctx.sub_u(b_tort, b_hare, &mut ops);
                if db == 0 {
                    break None;
                }
                let da = fn_ctx.sub_u(a_hare, a_tort, &mut ops);
                let inv_db = fn_ctx.inv_u(db, &mut ops).unwrap();
                break Some(fn_ctx.mul_u(da, inv_db, &mut ops));
            }
        };
        if let Some(ans) = solved {
            break ans;
        }
    };

    let mut m_ver = OpMetrics::default();
    let ok = curve.ec_mul(x_rec, Some(curve.gen), &mut m_ver) == Some(target_q);
    assert!(ok, "Pollard rho [x_rec]G == Q verification failed!");

    ArmMetrics {
        arm_name,
        fb_size: 0,
        residual_degree: 0,
        extra_unknowns: 0,
        trials: steps_total,
        rows_collected: 1,
        recovered_scalar: x_rec,
        verified: ok,
        ops,
        wall_us: t0.elapsed().as_micros() as u64,
    }
}
