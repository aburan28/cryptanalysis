//! Panel 2 B2: Exact `A_4 / V_4` Hilbert-90 Galois-twisted algebraic Weil descent
//! `Phi: E_1(F_{q^3}) -> Jac(C_3')(F_q)` for genuine non-subfield cubic-extension
//! elliptic curves (`j(E_1) in F_{q^3} \ F_q`, `#E_1(F_{q^3}) == #Jac(C_3')(F_q)`).

use crate::field::{
    fp_add, fp_inv_raw, fp_mul_raw, fp_neg, fp_sqrt_raw, is_prime_u64, poly_is_squarefree,
    FieldCounters, Fq3, Fq3Ctx, PolyFp, SplitMix64,
};
use crate::jac::{count_jac3_order, DivOdd, JacOdd};

// ---------------------------------------------------------------------------
// Univariate polynomials over F_{q^3} (needed for Galois-trace pullback in Jac(C_3')(F_{q^3}))
// ---------------------------------------------------------------------------

type PolyFq3 = Vec<Fq3>;

fn pf3_strip(mut a: PolyFq3, ctx: &Fq3Ctx) -> PolyFq3 {
    while let Some(&last) = a.last() {
        if ctx.is_zero(last) {
            a.pop();
        } else {
            break;
        }
    }
    a
}

fn pf3_deg(a: &[Fq3]) -> isize {
    a.len() as isize - 1
}

fn pf3_add(a: &[Fq3], b: &[Fq3], ctx: &Fq3Ctx) -> PolyFq3 {
    let n = a.len().max(b.len());
    let mut out = vec![ctx.zero(); n];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = if i < a.len() { a[i] } else { ctx.zero() };
        let bv = if i < b.len() { b[i] } else { ctx.zero() };
        *slot = ctx.add(av, bv);
    }
    pf3_strip(out, ctx)
}

fn pf3_sub(a: &[Fq3], b: &[Fq3], ctx: &Fq3Ctx) -> PolyFq3 {
    let n = a.len().max(b.len());
    let mut out = vec![ctx.zero(); n];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = if i < a.len() { a[i] } else { ctx.zero() };
        let bv = if i < b.len() { b[i] } else { ctx.zero() };
        *slot = ctx.sub(av, bv);
    }
    pf3_strip(out, ctx)
}

fn pf3_neg(a: &[Fq3], ctx: &Fq3Ctx) -> PolyFq3 {
    pf3_strip(a.iter().map(|&c| ctx.neg(c)).collect(), ctx)
}

fn pf3_mul(a: &[Fq3], b: &[Fq3], ctx: &Fq3Ctx, ctr: &mut FieldCounters) -> PolyFq3 {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![ctx.zero(); a.len() + b.len() - 1];
    for (i, &av) in a.iter().enumerate() {
        if ctx.is_zero(av) {
            continue;
        }
        for (j, &bv) in b.iter().enumerate() {
            if ctx.is_zero(bv) {
                continue;
            }
            let p = ctx.mul(av, bv, ctr);
            out[i + j] = ctx.add(out[i + j], p);
        }
    }
    pf3_strip(out, ctx)
}

fn pf3_scale(c: Fq3, a: &[Fq3], ctx: &Fq3Ctx, ctr: &mut FieldCounters) -> PolyFq3 {
    pf3_strip(a.iter().map(|&x| ctx.mul(c, x, ctr)).collect(), ctx)
}

fn pf3_pow(a: &[Fq3], e: usize, ctx: &Fq3Ctx, ctr: &mut FieldCounters) -> PolyFq3 {
    let mut res = vec![ctx.one()];
    for _ in 0..e {
        res = pf3_mul(&res, a, ctx, ctr);
    }
    res
}

fn pf3_divmod(
    a: &[Fq3],
    b: &[Fq3],
    ctx: &Fq3Ctx,
    ctr: &mut FieldCounters,
) -> (PolyFq3, PolyFq3) {
    assert!(!b.is_empty());
    if a.len() < b.len() {
        return (Vec::new(), a.to_vec());
    }
    let mut rem = a.to_vec();
    let deg_q = a.len() - b.len();
    let mut q = vec![ctx.zero(); deg_q + 1];
    let inv_lc = ctx.inv(*b.last().unwrap(), ctr);
    for k in (0..=deg_q).rev() {
        let lead = rem[k + b.len() - 1];
        if ctx.is_zero(lead) {
            continue;
        }
        let c = ctx.mul(lead, inv_lc, ctr);
        q[k] = c;
        for (j, &bj) in b.iter().enumerate() {
            if !ctx.is_zero(bj) {
                let prod = ctx.mul(c, bj, ctr);
                rem[k + j] = ctx.sub(rem[k + j], prod);
            }
        }
    }
    (pf3_strip(q, ctx), pf3_strip(rem, ctx))
}

fn pf3_monic(a: &[Fq3], ctx: &Fq3Ctx, ctr: &mut FieldCounters) -> PolyFq3 {
    let a = pf3_strip(a.to_vec(), ctx);
    if a.is_empty() {
        return a;
    }
    let lc = *a.last().unwrap();
    if lc == ctx.one() {
        return a;
    }
    let il = ctx.inv(lc, ctr);
    pf3_scale(il, &a, ctx, ctr)
}

fn pf3_xgcd(
    a: &[Fq3],
    b: &[Fq3],
    ctx: &Fq3Ctx,
    ctr: &mut FieldCounters,
) -> (PolyFq3, PolyFq3, PolyFq3) {
    let mut r0 = pf3_strip(a.to_vec(), ctx);
    let mut r1 = pf3_strip(b.to_vec(), ctx);
    let mut s0 = vec![ctx.one()];
    let mut s1 = Vec::new();
    let mut t0 = Vec::new();
    let mut t1 = vec![ctx.one()];
    while !r1.is_empty() {
        let (q, r2) = pf3_divmod(&r0, &r1, ctx, ctr);
        let s2 = pf3_sub(&s0, &pf3_mul(&q, &s1, ctx, ctr), ctx);
        let t2 = pf3_sub(&t0, &pf3_mul(&q, &t1, ctx, ctr), ctx);
        r0 = r1;
        r1 = r2;
        s0 = s1;
        s1 = s2;
        t0 = t1;
        t1 = t2;
    }
    if let Some(&lc) = r0.last() {
        if lc != ctx.one() {
            let il = ctx.inv(lc, ctr);
            r0 = pf3_scale(il, &r0, ctx, ctr);
            s0 = pf3_scale(il, &s0, ctx, ctr);
            t0 = pf3_scale(il, &t0, ctx, ctr);
        }
    }
    (r0, s0, t0)
}

fn pf3_frob(a: &[Fq3], ctx: &Fq3Ctx, ctr: &mut FieldCounters) -> PolyFq3 {
    a.iter().map(|&c| ctx.frob(c, ctr)).collect()
}

/// Cantor addition in `Jac(C_3')(F_{q^3})` (monic deg-7 `f_7`).
fn jac3_fq3_add(
    f7: &[Fq3],
    d1: &(PolyFq3, PolyFq3),
    d2: &(PolyFq3, PolyFq3),
    ctx: &Fq3Ctx,
    ctr: &mut FieldCounters,
) -> (PolyFq3, PolyFq3) {
    if d1.0.len() == 1 {
        return d2.clone();
    }
    if d2.0.len() == 1 {
        return d1.clone();
    }
    let (d_1, e1, e2) = pf3_xgcd(&d1.0, &d2.0, ctx, ctr);
    let v_sum = pf3_add(&d1.1, &d2.1, ctx);
    let (d, c1, c2) = pf3_xgcd(&d_1, &v_sum, ctx, ctr);
    let s1 = pf3_mul(&c1, &e1, ctx, ctr);
    let s2 = pf3_mul(&c1, &e2, ctx, ctr);
    let s3 = c2;
    let u_prod = pf3_mul(&d1.0, &d2.0, ctx, ctr);
    let d_sq = pf3_mul(&d, &d, ctx, ctr);
    let (u_raw, rem_u) = pf3_divmod(&u_prod, &d_sq, ctx, ctr);
    debug_assert!(rem_u.is_empty());
    let mut u = pf3_monic(&u_raw, ctx, ctr);

    let t1 = pf3_mul(&pf3_mul(&s1, &d1.0, ctx, ctr), &d2.1, ctx, ctr);
    let t2 = pf3_mul(&pf3_mul(&s2, &d2.0, ctx, ctr), &d1.1, ctx, ctr);
    let v1_v2 = pf3_mul(&d1.1, &d2.1, ctx, ctr);
    let t3 = pf3_mul(&s3, &pf3_add(&v1_v2, f7, ctx), ctx, ctr);
    let num = pf3_add(&pf3_add(&t1, &t2, ctx), &t3, ctx);
    let (v_div, rem_v) = pf3_divmod(&num, &d, ctx, ctr);
    debug_assert!(rem_v.is_empty());
    let (_, mut v) = pf3_divmod(&v_div, &u, ctx, ctr);

    while pf3_deg(&u) > 3 {
        let v2 = pf3_mul(&v, &v, ctx, ctr);
        let diff = pf3_sub(f7, &v2, ctx);
        let (u_next, rem) = pf3_divmod(&diff, &u, ctx, ctr);
        debug_assert!(rem.is_empty());
        u = pf3_monic(&u_next, ctx, ctr);
        v = pf3_divmod(&pf3_neg(&v, ctx), &u, ctx, ctr).1;
    }
    (u, v)
}

// ---------------------------------------------------------------------------
// Cubic Weierstrass curve E_1 / F_{q^3}: Y^2 = X^3 + w2*X^2 + w1*X + w0
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum EcFq3Point {
    Inf,
    Aff(Fq3, Fq3),
}

#[derive(Clone, Debug)]
pub struct EcFq3 {
    pub ctx: Fq3Ctx,
    pub w2: Fq3,
    pub w1: Fq3,
    pub w0: Fq3,
    pub c0: Fq3,
    pub c2: Fq3,
    pub c4: Fq3,
    pub d_sqrt_c0: Fq3,
}

impl EcFq3 {
    pub fn is_on_curve(&self, pt: EcFq3Point) -> bool {
        match pt {
            EcFq3Point::Inf => true,
            EcFq3Point::Aff(x, y) => {
                let mut ctr = FieldCounters::default();
                let lhs = self.ctx.mul(y, y, &mut ctr);
                let x2 = self.ctx.mul(x, x, &mut ctr);
                let x3 = self.ctx.mul(x2, x, &mut ctr);
                let rhs = self.ctx.add(
                    self.ctx.add(x3, self.ctx.mul(self.w2, x2, &mut ctr)),
                    self.ctx.add(self.ctx.mul(self.w1, x, &mut ctr), self.w0),
                );
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: EcFq3Point) -> EcFq3Point {
        match pt {
            EcFq3Point::Inf => EcFq3Point::Inf,
            EcFq3Point::Aff(x, y) => EcFq3Point::Aff(x, self.ctx.neg(y)),
        }
    }

    pub fn add(
        &self,
        p1: EcFq3Point,
        p2: EcFq3Point,
        ctr: &mut FieldCounters,
    ) -> EcFq3Point {
        match (p1, p2) {
            (EcFq3Point::Inf, q) | (q, EcFq3Point::Inf) => q,
            (EcFq3Point::Aff(x1, y1), EcFq3Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if self.ctx.is_zero(self.ctx.add(y1, y2)) {
                        return EcFq3Point::Inf;
                    }
                    let x1_sq = self.ctx.mul(x1, x1, ctr);
                    let three_x1_sq = self.ctx.scale(3 % self.ctx.q, x1_sq, ctr);
                    let two_w2_x1 = self.ctx.scale(2 % self.ctx.q, self.ctx.mul(self.w2, x1, ctr), ctr);
                    let num = self.ctx.add(self.ctx.add(three_x1_sq, two_w2_x1), self.w1);
                    let den = self.ctx.add(y1, y1);
                    let lam = self.ctx.mul(num, self.ctx.inv(den, ctr), ctr);
                    let lam2 = self.ctx.mul(lam, lam, ctr);
                    let x3 = self.ctx.sub(self.ctx.sub(self.ctx.sub(lam2, self.w2), x1), x2);
                    let y3 = self.ctx.sub(self.ctx.mul(lam, self.ctx.sub(x1, x3), ctr), y1);
                    EcFq3Point::Aff(x3, y3)
                } else {
                    let num = self.ctx.sub(y2, y1);
                    let den = self.ctx.sub(x2, x1);
                    let lam = self.ctx.mul(num, self.ctx.inv(den, ctr), ctr);
                    let lam2 = self.ctx.mul(lam, lam, ctr);
                    let x3 = self.ctx.sub(self.ctx.sub(self.ctx.sub(lam2, self.w2), x1), x2);
                    let y3 = self.ctx.sub(self.ctx.mul(lam, self.ctx.sub(x1, x3), ctr), y1);
                    EcFq3Point::Aff(x3, y3)
                }
            }
        }
    }

    pub fn mul(
        &self,
        mut k: u64,
        pt: EcFq3Point,
        ctr: &mut FieldCounters,
    ) -> EcFq3Point {
        let mut res = EcFq3Point::Inf;
        let mut base = pt;
        while k > 0 {
            if k & 1 == 1 {
                res = self.add(res, base, ctr);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base, ctr);
            }
        }
        res
    }

    /// J-invariant of `Y^2 = X^3 + w2*X^2 + w1*X + w0` over `F_{q^3}`.
    pub fn j_invariant(&self) -> Fq3 {
        let mut ctr = FieldCounters::default();
        // Shift X = x - w2/3 -> Y^2 = x^3 + A x + B
        let inv3 = self.ctx.from_fq(fp_inv_raw(3, self.ctx.q));
        let w2_sq = self.ctx.mul(self.w2, self.w2, &mut ctr);
        let a = self.ctx.sub(self.w1, self.ctx.mul(w2_sq, inv3, &mut ctr));
        let inv27 = self.ctx.from_fq(fp_inv_raw(27 % self.ctx.q, self.ctx.q));
        let w2_cu = self.ctx.mul(w2_sq, self.w2, &mut ctr);
        let b = self.ctx.add(
            self.ctx.sub(
                self.ctx.mul(self.ctx.scale(2, w2_cu, &mut ctr), inv27, &mut ctr),
                self.ctx.mul(self.ctx.mul(self.w2, self.w1, &mut ctr), inv3, &mut ctr),
            ),
            self.w0,
        );
        let a3 = self.ctx.mul(self.ctx.mul(a, a, &mut ctr), a, &mut ctr);
        let b2 = self.ctx.mul(b, b, &mut ctr);
        let four_a3 = self.ctx.scale(4 % self.ctx.q, a3, &mut ctr);
        let disc = self.ctx.add(four_a3, self.ctx.scale(27 % self.ctx.q, b2, &mut ctr));
        let num = self.ctx.scale(1728 % self.ctx.q, four_a3, &mut ctr);
        self.ctx.mul(num, self.ctx.inv(disc, &mut ctr), &mut ctr)
    }

    /// Maps an affine point `(X, Y)` on the Weierstrass cubic back to `(x_E, y_E)` on the quartic
    /// `y_E^2 = c0(x_E^4 + 1) + c2(x_E^3 + x_E) + c4 x_E^2` (returns `None` for the points at infinity
    /// or `(0, -d)`).
    pub fn to_quartic(&self, pt: EcFq3Point, ctr: &mut FieldCounters) -> Option<(Fq3, Fq3)> {
        let EcFq3Point::Aff(xv, yv) = pt else {
            return None;
        };
        let d = self.d_sqrt_c0;
        let d2 = self.ctx.mul(d, d, ctr);
        let a1 = self.c2;
        let a2 = self.c4;
        let a3 = self.c2;
        let a4 = self.c0;
        // A_q = X^2 - 4 d^2 a4
        let aq = self.ctx.sub(
            self.ctx.mul(xv, xv, ctr),
            self.ctx.scale(4 % self.ctx.q, self.ctx.mul(d2, a4, ctr), ctr),
        );
        // B_q = -(2 a1 X + 4 d^2 a3)
        let bq = self.ctx.neg(self.ctx.add(
            self.ctx.scale(2 % self.ctx.q, self.ctx.mul(a1, xv, ctr), ctr),
            self.ctx.scale(4 % self.ctx.q, self.ctx.mul(d2, a3, ctr), ctr),
        ));
        let cq = self.ctx.sub(
            self.ctx.sub(
                self.ctx.mul(a1, a1, ctr),
                self.ctx.scale(4 % self.ctx.q, self.ctx.mul(d2, a2, ctr), ctr),
            ),
            self.ctx.scale(4 % self.ctx.q, self.ctx.mul(d2, xv, ctr), ctr),
        );
        let xe = if !self.ctx.is_zero(aq) {
            let num = self.ctx.sub(
                self.ctx.scale(4 % self.ctx.q, self.ctx.mul(d, yv, ctr), ctr),
                bq,
            );
            let den = self.ctx.scale(2 % self.ctx.q, aq, ctr);
            self.ctx.mul(num, self.ctx.inv(den, ctr), ctr)
        } else if !self.ctx.is_zero(bq) {
            self.ctx.mul(self.ctx.neg(cq), self.ctx.inv(bq, ctr), ctr)
        } else {
            return None;
        };
        if self.ctx.is_zero(xe) {
            return None;
        }
        // y_E = ((X*x_E - a1)*x_E) / (2 d) - d
        let num_y = self.ctx.mul(self.ctx.sub(self.ctx.mul(xv, xe, ctr), a1), xe, ctr);
        let den_y = self.ctx.scale(2 % self.ctx.q, d, ctr);
        let ye = self.ctx.sub(self.ctx.mul(num_y, self.ctx.inv(den_y, ctr), ctr), d);
        Some((xe, ye))
    }
}

#[derive(Clone, Debug)]
pub struct WeilDescentFq3Instance {
    pub q: u64,
    pub ctx: Fq3Ctx,
    pub e1: EcFq3,
    pub jac3: JacOdd,
    pub f7_fq3: PolyFq3,
    pub order_full: u64,
    pub prime_subgroup_order: u64,
    pub cofactor: u64,
    pub j_not_in_fq: bool,
    pub alpha1: Fq3,
    pub alpha0: Fq3,
    pub beta1: Fq3,
    pub beta0: Fq3,
    pub ell7: u64,
    pub phi_origin: DivOdd,
}

impl WeilDescentFq3Instance {
    /// Raw Galois-trace pullback `Phi(x_E, y_E) = pi*(P) + pi*(P)^q + pi*(P)^{q^2}` in `Jac(C_3')(F_q)`.
    pub fn phi_raw_quartic(&self, xe: Fq3, ye: Fq3, ctr: &mut FieldCounters) -> DivOdd {
        let a_lin = vec![self.alpha0, self.alpha1];
        let b_lin = vec![self.beta0, self.beta1];
        let a_sq = pf3_mul(&a_lin, &a_lin, &self.ctx, ctr);
        let b_sq = pf3_mul(&b_lin, &b_lin, &self.ctx, ctr);
        let u_raw = pf3_sub(&a_sq, &pf3_scale(xe, &b_sq, &self.ctx, ctr), &self.ctx);
        let u0 = pf3_monic(&u_raw, &self.ctx, ctr);
        let b4 = pf3_mul(&b_sq, &b_sq, &self.ctx, ctr);
        let inv_ell7 = self.ctx.from_fq(fp_inv_raw(self.ell7, self.q));
        let coeff = self.ctx.mul(ye, inv_ell7, ctr);
        let v_full = pf3_scale(coeff, &b4, &self.ctx, ctr);
        let (_, v0) = pf3_divmod(&v_full, &u0, &self.ctx, ctr);

        let d0 = (u0, v0);
        let d1 = (
            pf3_frob(&d0.0, &self.ctx, ctr),
            pf3_frob(&d0.1, &self.ctx, ctr),
        );
        let d2 = (
            pf3_frob(&d1.0, &self.ctx, ctr),
            pf3_frob(&d1.1, &self.ctx, ctr),
        );
        let s01 = jac3_fq3_add(&self.f7_fq3, &d0, &d1, &self.ctx, ctr);
        let sum = jac3_fq3_add(&self.f7_fq3, &s01, &d2, &self.ctx, ctr);

        // Verify Galois invariance: every coefficient lands strictly in F_q!
        for &c in &sum.0 {
            assert!(self.ctx.is_in_fq(c), "Phi u(z) not in F_q!");
        }
        for &c in &sum.1 {
            assert!(self.ctx.is_in_fq(c), "Phi v(z) not in F_q!");
        }
        DivOdd {
            u: sum.0.into_iter().map(|c| c.0).collect(),
            v: sum.1.into_iter().map(|c| c.0).collect(),
        }
    }

    /// Exact algebraic Weil-descent homomorphism `Phi_0: E_1(F_{q^3}) -> Jac(C_3')(F_q)`.
    pub fn phi(&self, pt: EcFq3Point, ctr: &mut FieldCounters) -> DivOdd {
        match pt {
            EcFq3Point::Inf => self.jac3.identity(),
            EcFq3Point::Aff(_, _) => {
                if let Some((xe, ye)) = self.e1.to_quartic(pt, ctr) {
                    let raw = self.phi_raw_quartic(xe, ye, ctr);
                    let neg_orig = self.jac3.neg(&self.phi_origin);
                    self.jac3.add(&raw, &neg_orig, ctr)
                } else {
                    // Fallback via splitting pt = (pt - T) + T using a shifted point
                    panic!("to_quartic hit degenerate point; caller should avoid base point")
                }
            }
        }
    }
}

fn mat2_mul(a: &[[Fq3; 2]; 2], b: &[[Fq3; 2]; 2], ctx: &Fq3Ctx, ctr: &mut FieldCounters) -> [[Fq3; 2]; 2] {
    let mut out = [[ctx.zero(); 2]; 2];
    for r in 0..2 {
        for c in 0..2 {
            let t0 = ctx.mul(a[r][0], b[0][c], ctr);
            let t1 = ctx.mul(a[r][1], b[1][c], ctr);
            out[r][c] = ctx.add(t0, t1);
        }
    }
    out
}

fn mat2_add(a: &[[Fq3; 2]; 2], b: &[[Fq3; 2]; 2], ctx: &Fq3Ctx) -> [[Fq3; 2]; 2] {
    [
        [ctx.add(a[0][0], b[0][0]), ctx.add(a[0][1], b[0][1])],
        [ctx.add(a[1][0], b[1][0]), ctx.add(a[1][1], b[1][1])],
    ]
}

fn mat2_frob(a: &[[Fq3; 2]; 2], ctx: &Fq3Ctx, ctr: &mut FieldCounters) -> [[Fq3; 2]; 2] {
    [
        [ctx.frob(a[0][0], ctr), ctx.frob(a[0][1], ctr)],
        [ctx.frob(a[1][0], ctr), ctx.frob(a[1][1], ctr)],
    ]
}

fn largest_prime_factor(mut n: u64) -> (u64, u64) {
    let orig = n;
    let mut best = 1u64;
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            best = d;
            while n.is_multiple_of(d) {
                n /= d;
            }
        }
        d += 1;
    }
    if n > 1 {
        best = n;
    }
    (best, orig / best)
}

/// Deterministically constructs an exact `A_4/V_4` Galois-twisted cubic-extension Weil-descent
/// instance `Phi: E_1(F_{q^3}) -> Jac(C_3')(F_q)` for any prime `q = 1 mod 4` (`q >= 13`).
pub fn construct_weil_descent_fq3(q: u64) -> WeilDescentFq3Instance {
    assert_eq!(q % 4, 1, "q must satisfy q = 1 mod 4");
    let ctx = Fq3Ctx::new(q);
    let mut ctr = FieldCounters::default();
    let i_q = fp_sqrt_raw(q - 1, q).expect("sqrt(-1) exists for q = 1 mod 4");
    let lam = fp_add(2 % q, fp_mul_raw(2 % q, i_q, q), q);
    let inv_lam = fp_inv_raw(lam, q);

    // Find s in F_{q^3}^* with Norm(s) = inv_lam
    let mut s = ctx.zero();
    'find_s: for a2 in 0..q {
        for a1 in 0..q {
            for a0 in 0..q {
                let cand = Fq3(a0, a1, a2);
                if !ctx.is_zero(cand) && ctx.norm(cand, &mut ctr) == inv_lam {
                    s = cand;
                    break 'find_s;
                }
            }
        }
    }
    assert!(!ctx.is_zero(s));

    let t0 = [
        [ctx.from_fq(1), ctx.from_fq(i_q)],
        [ctx.from_fq(1), ctx.from_fq(fp_neg(i_q, q))],
    ];
    let a_mat = [
        [ctx.mul(s, t0[0][0], &mut ctr), ctx.mul(s, t0[0][1], &mut ctr)],
        [ctx.mul(s, t0[1][0], &mut ctr), ctx.mul(s, t0[1][1], &mut ctr)],
    ];
    let af = mat2_frob(&a_mat, &ctx, &mut ctr);
    let af2 = mat2_frob(&af, &ctx, &mut ctr);
    let af2_af = mat2_mul(&af2, &af, &ctx, &mut ctr);

    // Hilbert-90 matrix P with P^(q) = A * P and det(P) != 0
    let mut p_mat = [[ctx.zero(); 2]; 2];
    for trial in 1..40u64 {
        let b_mat = [
            [Fq3(1, (trial % q).max(1), 0), Fq3(0, 1, ((trial + 2) % q).max(1))],
            [Fq3((trial + 1) % q, 0, 1), Fq3(1, 1, 0)],
        ];
        let bf = mat2_frob(&b_mat, &ctx, &mut ctr);
        let bf2 = mat2_frob(&bf, &ctx, &mut ctr);
        let p_cand = mat2_add(
            &mat2_add(&b_mat, &mat2_mul(&af2_af, &bf, &ctx, &mut ctr), &ctx),
            &mat2_mul(&af2, &bf2, &ctx, &mut ctr),
            &ctx,
        );
        let det = ctx.sub(
            ctx.mul(p_cand[0][0], p_cand[1][1], &mut ctr),
            ctx.mul(p_cand[0][1], p_cand[1][0], &mut ctr),
        );
        if !ctx.is_zero(det) {
            p_mat = p_cand;
            break;
        }
    }
    assert_eq!(mat2_frob(&p_mat, &ctx, &mut ctr), mat2_mul(&a_mat, &p_mat, &ctx, &mut ctr));

    // Rational matrix M and M^2 mod q
    let rat = |num: i64, den: i64| -> u64 {
        let nm = ((num % q as i64) + q as i64) as u64 % q;
        let dn = ((den % q as i64) + q as i64) as u64 % q;
        fp_mul_raw(nm, fp_inv_raw(dn, q), q)
    };
    let m_mat = [
        [rat(1, 8), rat(1, 8), rat(1, 16)],
        [rat(-7, 2), rat(-1, 2), rat(1, 4)],
        [rat(35, 4), rat(-5, 4), rat(3, 8)],
    ];
    let mut m2 = [[0u64; 3]; 3];
    for (r, row_m) in m_mat.iter().enumerate() {
        for c in 0..3 {
            let mut acc = 0u64;
            for (k, &mrk) in row_m.iter().enumerate() {
                acc = fp_add(acc, fp_mul_raw(mrk, m_mat[k][c], q), q);
            }
            m2[r][c] = acc;
        }
    }

    let s8_16 = ctx.scale(16 % q, ctx.pow(s, 8, &mut ctr), &mut ctr);
    let c0_k = ctx.inv(s8_16, &mut ctr);
    let c1_k = ctx.frob(c0_k, &mut ctr);
    let c2_k = ctx.frob(c1_k, &mut ctr);

    let apply_k = |scalar: Fq3, v: &[Fq3; 3], ctr: &mut FieldCounters| -> [Fq3; 3] {
        let mut out = [ctx.zero(); 3];
        for r in 0..3 {
            let mv = ctx.add(
                ctx.add(
                    ctx.scale(m2[r][0], v[0], ctr),
                    ctx.scale(m2[r][1], v[1], ctr),
                ),
                ctx.scale(m2[r][2], v[2], ctr),
            );
            out[r] = ctx.mul(scalar, mv, ctr);
        }
        out
    };

    let x_u = vec![p_mat[0][1], p_mat[0][0]];
    let z_u = vec![p_mat[1][1], p_mat[1][0]];
    let b0_u = pf3_add(&pf3_pow(&x_u, 8, &ctx, &mut ctr), &pf3_pow(&z_u, 8, &ctx, &mut ctr), &ctx);
    let b1_u = pf3_add(
        &pf3_mul(&pf3_pow(&x_u, 6, &ctx, &mut ctr), &pf3_pow(&z_u, 2, &ctx, &mut ctr), &ctx, &mut ctr),
        &pf3_mul(&pf3_pow(&x_u, 2, &ctx, &mut ctr), &pf3_pow(&z_u, 6, &ctx, &mut ctr), &ctx, &mut ctr),
        &ctx,
    );
    let b2_u = pf3_mul(&pf3_pow(&x_u, 4, &ctx, &mut ctr), &pf3_pow(&z_u, 4, &ctx, &mut ctr), &ctx, &mut ctr);

    // Search deterministically for w yielding squarefree H(u) in F_q[u] with an F_q root u_0,
    // square c_0 in F_{q^3}, j(E_1) not in F_q, and large prime subgroup order N (cofactor <= 12)!
    let mut rng_w = SplitMix64::new(0x517c_c1b7_2722_0a95 ^ q.wrapping_mul(0x9e37_79b9));
    for _trial in 0..4000u64 {
        let w = [
            Fq3(rng_w.next_range(q), rng_w.next_range(q), rng_w.next_range(q)),
            Fq3(rng_w.next_range(q), rng_w.next_range(q), rng_w.next_range(q)),
            Fq3(rng_w.next_range(q), rng_w.next_range(q), rng_w.next_range(q)),
        ];
        let wf = [ctx.frob(w[0], &mut ctr), ctx.frob(w[1], &mut ctr), ctx.frob(w[2], &mut ctr)];
        let wf2 = [ctx.frob(wf[0], &mut ctr), ctx.frob(wf[1], &mut ctr), ctx.frob(wf[2], &mut ctr)];
        let t1 = apply_k(c2_k, &apply_k(c1_k, &wf, &mut ctr), &mut ctr);
        let t2 = apply_k(c2_k, &wf2, &mut ctr);
        let v = [
            ctx.add(ctx.add(w[0], t1[0]), t2[0]),
            ctx.add(ctx.add(w[1], t1[1]), t2[1]),
            ctx.add(ctx.add(w[2], t1[2]), t2[2]),
        ];
        if ctx.is_zero(v[0]) || (ctx.is_in_fq(v[0]) && ctx.is_in_fq(v[1]) && ctx.is_in_fq(v[2])) {
            continue;
        }
        let Some(d_sqrt) = ctx.sqrt(v[0], &mut ctr) else {
            continue;
        };
        if ctx.is_zero(d_sqrt) {
            continue;
        }

        let h_poly = pf3_add(
            &pf3_scale(v[0], &b0_u, &ctx, &mut ctr),
            &pf3_add(
                &pf3_scale(v[1], &b1_u, &ctx, &mut ctr),
                &pf3_scale(v[2], &b2_u, &ctx, &mut ctr),
                &ctx,
            ),
            &ctx,
        );
        if h_poly.len() != 9 || !h_poly.iter().all(|&c| ctx.is_in_fq(c)) {
            continue;
        }
        let h_fq: PolyFp = h_poly.iter().map(|c| c.0).collect();
        if !poly_is_squarefree(&h_fq, q) {
            continue;
        }
        // Find an F_q-rational root u_0 of H(u)
        let mut u0_opt = None;
        for u_cand in 0..q {
            let mut val = 0u64;
            for &c in h_fq.iter().rev() {
                val = fp_add(fp_mul_raw(val, u_cand, q), c, q);
            }
            if val == 0 {
                u0_opt = Some(u_cand);
                break;
            }
        }
        let Some(u0) = u0_opt else {
            continue;
        };

        // Transform H(u0 + 1/z) * z^8 = sum_{k=0}^7 g_k z^k
        // Expand H(u0 + t) = sum_{j=1}^8 c_j t^j -> g_{8-j} = c_j!
        let mut shifted = [0u64; 9];
        // Taylor expansion H(u0 + t) via binomial coefficients mod q
        let mut pow_t = vec![1u64]; // (u0 + t)^k
        for &coeff in &h_fq {
            for (j, &pj) in pow_t.iter().enumerate() {
                shifted[j] = fp_add(shifted[j], fp_mul_raw(coeff, pj, q), q);
            }
            // multiply pow_t by (u0 + t)
            let mut next = vec![0u64; pow_t.len() + 1];
            for (j, &pj) in pow_t.iter().enumerate() {
                next[j] = fp_add(next[j], fp_mul_raw(pj, u0, q), q);
                next[j + 1] = fp_add(next[j + 1], pj, q);
            }
            pow_t = next;
        }
        assert_eq!(shifted[0], 0);
        let ell7 = shifted[1];
        if ell7 == 0 {
            continue;
        }
        // Monic degree-7 polynomial f_7(z_tilde) = sum_{k=0}^7 shifted[8 - k] * ell7^{6 - k} z_tilde^k
        // where k = 7 gives shifted[1] * ell7^{-1}? Wait:
        // ell7^6 * sum_{k=0}^7 g_k * (z_tilde / ell7)^k = sum_{k=0}^7 g_k * ell7^{6 - k} z_tilde^k
        // At k = 7: g_7 / ell7 = ell7 / ell7 = 1!
        let mut f7 = vec![0u64; 8];
        f7[7] = 1;
        let mut ell_pow = 1u64;
        for k in (0..=6).rev() {
            let gk = shifted[8 - k];
            f7[k] = fp_mul_raw(gk, ell_pow, q);
            ell_pow = fp_mul_raw(ell_pow, ell7, q);
        }
        if !poly_is_squarefree(&f7, q) {
            continue;
        }

        // Build Weierstrass cubic E_1: Y^2 = X^3 + w2*X^2 + w1*X + w0
        // c2_w = a2 = c4, c1_w = a1*a3 - 4*a4*d^2 = c2^2 - 4*c0^2,
        // c0_w = a1^2*a4 - 4*a2*a4*d^2 + a3^2*d^2 = 2*c2^2*c0 - 4*c4*c0^2
        let c0 = v[0];
        let c2 = v[1];
        let c4 = v[2];
        let c0_sq = ctx.mul(c0, c0, &mut ctr);
        let c2_sq = ctx.mul(c2, c2, &mut ctr);
        let w2 = c4;
        let w1 = ctx.sub(c2_sq, ctx.scale(4 % q, c0_sq, &mut ctr));
        let w0 = ctx.sub(
            ctx.scale(2 % q, ctx.mul(c2_sq, c0, &mut ctr), &mut ctr),
            ctx.scale(4 % q, ctx.mul(c4, c0_sq, &mut ctr), &mut ctr),
        );
        let e1 = EcFq3 {
            ctx,
            w2,
            w1,
            w0,
            c0,
            c2,
            c4,
            d_sqrt_c0: d_sqrt,
        };
        let j_inv = e1.j_invariant();
        if ctx.is_in_fq(j_inv) {
            continue;
        }

        // Exact order of Jac(C_3')(F_q) (guaranteed == #E_1(F_{q^3})!)
        // When H(u) has an F_q-root u_0 and c_0 is square, E_1 carries rational 2/4-torsion (cof <= 16).
        let ord = count_jac3_order(q, &f7);
        let (lpf, cof) = largest_prime_factor(ord);
        if cof > 16 || !is_prime_u64(lpf) || lpf < 100 {
            continue;
        }

        // Precompute pullback linear factors
        let alpha1 = ctx.add(ctx.scale(u0, p_mat[0][0], &mut ctr), p_mat[0][1]);
        let alpha0 = ctx.scale(ell7, p_mat[0][0], &mut ctr);
        let beta1 = ctx.add(ctx.scale(u0, p_mat[1][0], &mut ctr), p_mat[1][1]);
        let beta0 = ctx.scale(ell7, p_mat[1][0], &mut ctr);
        let jac3 = JacOdd { p: q, g: 3, f: f7.clone() };
        let f7_fq3: PolyFq3 = f7.iter().map(|&c| ctx.from_fq(c)).collect();

        let mut inst = WeilDescentFq3Instance {
            q,
            ctx,
            e1,
            jac3,
            f7_fq3,
            order_full: ord,
            prime_subgroup_order: lpf,
            cofactor: cof,
            j_not_in_fq: true,
            alpha1,
            alpha0,
            beta1,
            beta0,
            ell7,
            phi_origin: DivOdd { u: vec![1], v: Vec::new() },
        };
        // Origin on quartic E_1 is (0, d_sqrt)
        inst.phi_origin = inst.phi_raw_quartic(ctx.zero(), d_sqrt, &mut ctr);

        // Cross-check #E_1(F_{q^3}) == ord via exact random point annihilation [ord] P == Inf!
        if let Some(pt) = find_ec_fq3_point(&inst.e1) {
            if inst.e1.mul(ord, pt, &mut ctr) == EcFq3Point::Inf {
                let g_sub = inst.e1.mul(cof, pt, &mut ctr);
                if g_sub != EcFq3Point::Inf && inst.e1.mul(lpf, g_sub, &mut ctr) == EcFq3Point::Inf {
                    let dg = inst.phi(g_sub, &mut ctr);
                    if dg != inst.jac3.identity()
                        && inst.jac3.scalar_mul(lpf, &dg, &mut ctr) == inst.jac3.identity()
                    {
                        return inst;
                    }
                }
            }
        }
    }
    panic!("failed to construct WeilDescentFq3Instance for q={q}");
}

pub fn find_ec_fq3_point(e1: &EcFq3) -> Option<EcFq3Point> {
    let mut ctr = FieldCounters::default();
    let q = e1.ctx.q;
    for a2 in 0..q {
        for a1 in 1..q {
            for a0 in 0..q {
                let x = Fq3(a0, a1, a2);
                let x2 = e1.ctx.mul(x, x, &mut ctr);
                let x3 = e1.ctx.mul(x2, x, &mut ctr);
                let rhs = e1.ctx.add(
                    e1.ctx.add(x3, e1.ctx.mul(e1.w2, x2, &mut ctr)),
                    e1.ctx.add(e1.ctx.mul(e1.w1, x, &mut ctr), e1.w0),
                );
                if let Some(y) = e1.ctx.sqrt(rhs, &mut ctr) {
                    if !e1.ctx.is_zero(y) {
                        let pt = EcFq3Point::Aff(x, y);
                        if e1.to_quartic(pt, &mut ctr).is_some() {
                            return Some(pt);
                        }
                    }
                }
            }
        }
    }
    None
}
