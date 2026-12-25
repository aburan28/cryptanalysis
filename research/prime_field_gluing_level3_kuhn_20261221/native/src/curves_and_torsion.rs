//! Generic certified ordinary non-special elliptic curves `SwCurve<F>`, `GL_2(F_3)` Frobenius
//! anti-isometry & quadratic-conjugate classifiers, rational-2-torsion Prym odd-order exclusion,
//! and exact Vélu `2`-, `3`-, and `5`-isogeny routers over `F_p`, `F_{q^2}`, and `F_{q^3}`.

use crate::fields::{is_perfect_square_i128, is_prime_u64, FieldCtx, Fp, OpMetrics};

pub type EcPt<E> = Option<(E, E)>;

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum GuardError {
    NonPrimeChar(u64),
    NonPrimeSubgroup(u64),
    SingularDiscriminant,
    ExcludedJZero,
    ExcludedJ1728,
    SubfieldDefinedJ,
    Supersingular,
    Anomalous,
    IsogenousToJ1728,
    IsogenousToJZero,
    LowMovEmbeddingDegree(u64),
    PointCountMismatch { expected: u64, actual: u64 },
    GeneratorInvalid,
}

#[derive(Clone, Debug)]
pub struct SwCurve<F: FieldCtx> {
    pub ctx: F,
    pub a: F::Elem,
    pub b: F::Elem,
    pub full_order: u64,
    pub cofactor: u64,
    pub n: u64,
    pub j: F::Elem,
    pub trace: i64,
    pub gen: (F::Elem, F::Elem),
}

impl<F: FieldCtx> SwCurve<F> {
    pub fn new_certified(
        ctx: F,
        a: F::Elem,
        b: F::Elem,
        full_order: u64,
        n: u64,
        gen: (F::Elem, F::Elem),
        verify_exact_point_count: bool,
    ) -> Result<Self, GuardError> {
        let ch = ctx.base_char();
        if !is_prime_u64(ch) || ch <= 5 {
            return Err(GuardError::NonPrimeChar(ch));
        }
        if !is_prime_u64(n) || (n & 1) == 0 || !full_order.is_multiple_of(n) {
            return Err(GuardError::NonPrimeSubgroup(n));
        }
        let mut m = OpMetrics::default();
        let a2 = ctx.sqr(a, &mut m);
        let a3 = ctx.mul(a2, a, &mut m);
        let four_a3 = ctx.mul(ctx.from_u64(4), a3, &mut m);
        let b2 = ctx.sqr(b, &mut m);
        let t27_b2 = ctx.mul(ctx.from_u64(27), b2, &mut m);
        let denom = ctx.add(four_a3, t27_b2, &mut m);
        if denom == ctx.zero() {
            return Err(GuardError::SingularDiscriminant);
        }
        let inv_den = ctx
            .inv(denom, &mut m)
            .ok_or(GuardError::SingularDiscriminant)?;
        let c1728 = ctx.from_u64(1728);
        let j = ctx.mul(c1728, ctx.mul(four_a3, inv_den, &mut m), &mut m);
        if j == ctx.zero() {
            return Err(GuardError::ExcludedJZero);
        }
        if j == c1728 {
            return Err(GuardError::ExcludedJ1728);
        }
        if ctx.ext_deg() > 1 && ctx.in_base_field(j) {
            return Err(GuardError::SubfieldDefinedJ);
        }

        let card = ctx.card();
        let trace = (card as i128 + 1 - full_order as i128) as i64;
        if (trace as i128).rem_euclid(ch as i128) == 0 {
            return Err(GuardError::Supersingular);
        }
        if full_order == card {
            return Err(GuardError::Anomalous);
        }

        if ctx.ext_deg() == 1 {
            let d_abs = 4 * (card as i128) - (trace as i128) * (trace as i128);
            if d_abs <= 0 || is_perfect_square_i128(d_abs) {
                return Err(GuardError::IsogenousToJ1728);
            }
            if d_abs % 3 == 0 && is_perfect_square_i128(d_abs / 3) {
                return Err(GuardError::IsogenousToJZero);
            }
        }

        let fn_mov = Fp::new(n);
        let k_cap = (n - 1).min(12);
        for k in 1..=k_cap {
            if fn_mov.pow_u(card % n, k, &mut m) == 1 {
                return Err(GuardError::LowMovEmbeddingDegree(k));
            }
        }

        if verify_exact_point_count {
            let actual = count_points_exact(&ctx, a, b, &mut m);
            if actual != full_order {
                return Err(GuardError::PointCountMismatch {
                    expected: full_order,
                    actual,
                });
            }
        }

        let curve = Self {
            ctx,
            a,
            b,
            full_order,
            cofactor: full_order / n,
            n,
            j,
            trace,
            gen,
        };
        if !curve.is_on_curve(Some(gen))
            || gen.1 == curve.ctx.zero()
            || curve.ec_mul(n, Some(gen), &mut m).is_some()
        {
            return Err(GuardError::GeneratorInvalid);
        }
        Ok(curve)
    }

    #[inline]
    pub fn eval_f(&self, x: F::Elem, m: &mut OpMetrics) -> F::Elem {
        let x2 = self.ctx.sqr(x, m);
        let x3 = self.ctx.mul(x2, x, m);
        let ax = self.ctx.mul(self.a, x, m);
        self.ctx.add(self.ctx.add(x3, ax, m), self.b, m)
    }

    pub fn is_on_curve(&self, pt: EcPt<F::Elem>) -> bool {
        match pt {
            None => true,
            Some((x, y)) => {
                let mut m = OpMetrics::default();
                self.ctx.sqr(y, &mut m) == self.eval_f(x, &mut m)
            }
        }
    }

    pub fn ec_add(&self, p1: EcPt<F::Elem>, p2: EcPt<F::Elem>, m: &mut OpMetrics) -> EcPt<F::Elem> {
        let (x1, y1) = match p1 {
            None => return p2,
            Some(v) => v,
        };
        let (x2, y2) = match p2 {
            None => return p1,
            Some(v) => v,
        };
        let lam = if x1 == x2 {
            if self.ctx.add(y1, y2, m) == self.ctx.zero() {
                return None;
            }
            let num = self.ctx.add(
                self.ctx.mul(self.ctx.from_u64(3), self.ctx.sqr(x1, m), m),
                self.a,
                m,
            );
            let den = self.ctx.add(y1, y1, m);
            let inv_den = self.ctx.inv(den, m)?;
            self.ctx.mul(num, inv_den, m)
        } else {
            let num = self.ctx.sub(y2, y1, m);
            let den = self.ctx.sub(x2, x1, m);
            let inv_den = self.ctx.inv(den, m)?;
            self.ctx.mul(num, inv_den, m)
        };
        let x3 = self.ctx.sub(self.ctx.sub(self.ctx.sqr(lam, m), x1, m), x2, m);
        let y3 = self
            .ctx
            .sub(self.ctx.mul(lam, self.ctx.sub(x1, x3, m), m), y1, m);
        Some((x3, y3))
    }

    pub fn ec_neg(&self, p1: EcPt<F::Elem>, m: &mut OpMetrics) -> EcPt<F::Elem> {
        p1.map(|(x, y)| (x, self.ctx.neg(y, m)))
    }

    pub fn ec_mul(&self, mut k: u64, mut cur: EcPt<F::Elem>, m: &mut OpMetrics) -> EcPt<F::Elem> {
        let mut acc: EcPt<F::Elem> = None;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.ec_add(acc, cur, m);
            }
            k >>= 1;
            if k > 0 {
                cur = self.ec_add(cur, cur, m);
            }
        }
        acc
    }
}

pub fn count_points_exact<F: FieldCtx>(ctx: &F, a: F::Elem, b: F::Elem, m: &mut OpMetrics) -> u64 {
    let mut cnt = 1u64;
    let card = ctx.card();
    for idx in 0..card {
        let x = ctx.index_to_elem(idx);
        let rhs = ctx.add(
            ctx.add(ctx.mul(ctx.sqr(x, m), x, m), ctx.mul(a, x, m), m),
            b,
            m,
        );
        if rhs == ctx.zero() {
            cnt += 1;
        } else if ctx.is_square_non_zero(rhs, m) {
            cnt += 2;
        }
    }
    cnt
}

/// Discovers the first strictly ordinary non-special prime-order `a = -3` curve `E_b/F_p`
/// with `3 | t_E` (requires `p == 1 mod 3` so `#E = p + 1 - t_E == 2 mod 3` can be prime!).
pub fn find_first_prime_order_trace3_fp(p: u64) -> SwCurve<Fp> {
    assert!(is_prime_u64(p) && p % 3 == 1);
    let fp = Fp::new(p);
    let a = fp.from_i64(-3);
    let mut m = OpMetrics::default();
    for b in 1..p {
        let cnt = count_points_exact(&fp, a, b, &mut m);
        let tr = (p as i64) + 1 - (cnt as i64);
        if tr.rem_euclid(3) != 0 || !is_prime_u64(cnt) {
            continue;
        }
        let mut gen = None;
        for x in 0..p {
            let rhs = fp.add_u(
                fp.add_u(fp.mul_u(fp.sqr_u(x, &mut m), x, &mut m), fp.mul_u(a, x, &mut m), &mut m),
                b,
                &mut m,
            );
            if rhs != 0 && fp.is_square_non_zero(rhs, &mut m) {
                let y = fp.sqrt_u(rhs, &mut m).unwrap();
                gen = Some((x, y));
                break;
            }
        }
        if let Some(g) = gen {
            if let Ok(c) = SwCurve::new_certified(fp, a, b, cnt, cnt, g, false) {
                return c;
            }
        }
    }
    panic!("No prime-order ordinary trace-div-by-3 curve found at p={p}");
}

// ============================================================================
// GL_2(F_3) Anti-Isometry, Quadratic-Conjugate, & Prym Odd-Order Audit
// ============================================================================

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Gl2F3Census {
    pub gl2_total: usize,
    pub trace_zero_total: usize,
    pub trace_zero_with_det2_anticommutant: usize,
    pub trace_nonzero_with_det2_anticommutant: usize,
    pub quad_conj_q_mod3_eq1_roots: usize,
    pub quad_conj_q_mod3_eq2_roots: usize,
}

pub fn classify_gl2_f3() -> Gl2F3Census {
    let det3 = |a: usize, b: usize, c: usize, d: usize| -> usize { (a * d + 9 - (b * c) % 3) % 3 };
    let mut gl2_total = 0usize;
    let mut tr0_tot = 0usize;
    let mut tr0_hit = 0usize;
    let mut tr_nz_hit = 0usize;
    let mut q1_roots = 0usize;
    let mut q2_roots = 0usize;

    for a in 0..3 {
        for b in 0..3 {
            for c in 0..3 {
                for d in 0..3 {
                    let dm = det3(a, b, c, d);
                    if dm == 0 {
                        continue;
                    }
                    gl2_total += 1;
                    let tr = (a + d) % 3;
                    if tr == 0 {
                        tr0_tot += 1;
                    }
                    // Check existence of X with det(X) = 2 and X M = -M X (mod 3)
                    let mut has_x = false;
                    'x_loop: for x00 in 0..3 {
                        for x01 in 0..3 {
                            for x10 in 0..3 {
                                for x11 in 0..3 {
                                    if det3(x00, x01, x10, x11) != 2 {
                                        continue;
                                    }
                                    let l00 = (x00 * a + x01 * c) % 3;
                                    let l01 = (x00 * b + x01 * d) % 3;
                                    let l10 = (x10 * a + x11 * c) % 3;
                                    let l11 = (x10 * b + x11 * d) % 3;
                                    let r00 = (2 * (a * x00 + b * x10)) % 3;
                                    let r01 = (2 * (a * x01 + b * x11)) % 3;
                                    let r10 = (2 * (c * x00 + d * x10)) % 3;
                                    let r11 = (2 * (c * x01 + d * x11)) % 3;
                                    if l00 == r00 && l01 == r01 && l10 == r10 && l11 == r11 {
                                        has_x = true;
                                        break 'x_loop;
                                    }
                                }
                            }
                        }
                    }
                    if has_x {
                        if tr == 0 {
                            tr0_hit += 1;
                        } else {
                            tr_nz_hit += 1;
                        }
                    }
                    // Quadratic-conjugate V^2 trace test
                    let v2_tr = (a * a + 2 * b * c + d * d) % 3;
                    if v2_tr == 0 {
                        if dm == 2 {
                            q1_roots += 1;
                        } else if dm == 1 {
                            q2_roots += 1;
                        }
                    }
                }
            }
        }
    }

    Gl2F3Census {
        gl2_total,
        trace_zero_total: tr0_tot,
        trace_zero_with_det2_anticommutant: tr0_hit,
        trace_nonzero_with_det2_anticommutant: tr_nz_hit,
        quad_conj_q_mod3_eq1_roots: q1_roots,
        quad_conj_q_mod3_eq2_roots: q2_roots,
    }
}

#[derive(Clone, Debug)]
pub struct PrimeTorsionPrymAuditRow {
    pub p: u64,
    pub p_mod_3: u64,
    pub trace3_curves_scanned: usize,
    pub prime_order_trace3_curves: usize,
    pub cofactor3_odd_order_trace3_curves: usize,
    pub rational_2torsion_prym_odd_order_matches: usize,
}

/// Audits `3 | t_E` curve orders (`p == 2 mod 3` forces `3 | #E`, `p == 1 mod 3` admits strictly
/// prime `#E = n`) and verifies `0` rational-2-torsion bielliptic/Prym odd-order curve matches.
pub fn audit_prime_field_torsion_and_prym(p: u64) -> PrimeTorsionPrymAuditRow {
    let fp = Fp::new(p);
    let a = fp.from_i64(-3);
    let mut m = OpMetrics::default();
    let mut trace3_cnt = 0usize;
    let mut prime_ord_cnt = 0usize;
    let mut cof3_odd_cnt = 0usize;
    let mut prym_odd_matches = 0usize;

    for b in 1..p.min(96) {
        // Check discriminant != 0
        if (b == 2) || (b == p - 2) {
            continue;
        }
        let ord = count_points_exact(&fp, a, b, &mut m);
        let tr = (p as i64) + 1 - (ord as i64);
        let mut has_rat_2tors = false;
        for x in 0..p {
            let fx = fp.add_u(
                fp.add_u(fp.mul_u(fp.sqr_u(x, &mut m), x, &mut m), fp.mul_u(a, x, &mut m), &mut m),
                b,
                &mut m,
            );
            if fx == 0 {
                has_rat_2tors = true;
                break;
            }
        }
        if has_rat_2tors && (ord & 1) == 1 {
            prym_odd_matches += 1;
        }
        if tr.rem_euclid(3) == 0 {
            trace3_cnt += 1;
            if is_prime_u64(ord) {
                prime_ord_cnt += 1;
            } else if (ord & 1) == 1 && ord.is_multiple_of(3) && is_prime_u64(ord / 3) {
                cof3_odd_cnt += 1;
            }
        }
    }

    PrimeTorsionPrymAuditRow {
        p,
        p_mod_3: p % 3,
        trace3_curves_scanned: trace3_cnt,
        prime_order_trace3_curves: prime_ord_cnt,
        cofactor3_odd_order_trace3_curves: cof3_odd_cnt,
        rational_2torsion_prym_odd_order_matches: prym_odd_matches,
    }
}

// ============================================================================
// Generic Vélu 2-, 3-, and 5-Isogeny Router over Any FieldCtx
// ============================================================================

#[derive(Clone, Debug)]
pub struct VeluIsogeny<F: FieldCtx> {
    pub degree: u64,
    pub target: SwCurve<F>,
    /// `(x_Q, v_Q, u_Q)` terms for Vélu's affine rational map.
    pub terms: Vec<(F::Elem, F::Elem, F::Elem)>,
}

pub fn eval_velu_isogeny_pt<F: FieldCtx>(
    ctx: &F,
    terms: &[(F::Elem, F::Elem, F::Elem)],
    pt: (F::Elem, F::Elem),
    m: &mut OpMetrics,
) -> Option<(F::Elem, F::Elem)> {
    let (x, y) = pt;
    let mut x_out = x;
    let mut y_fac = ctx.one();
    for &(xq, vq, uq) in terms {
        let dx = ctx.sub(x, xq, m);
        if dx == ctx.zero() {
            return None;
        }
        let inv_dx = ctx.inv(dx, m)?;
        let inv_dx2 = ctx.sqr(inv_dx, m);
        let inv_dx3 = ctx.mul(inv_dx2, inv_dx, m);
        let x_add = ctx.add(ctx.mul(vq, inv_dx, m), ctx.mul(uq, inv_dx2, m), m);
        x_out = ctx.add(x_out, x_add, m);
        let two_uq = ctx.add(uq, uq, m);
        let y_sub = ctx.add(ctx.mul(vq, inv_dx2, m), ctx.mul(two_uq, inv_dx3, m), m);
        y_fac = ctx.sub(y_fac, y_sub, m);
    }
    Some((x_out, ctx.mul(y, y_fac, m)))
}

/// Builds a Vélu `2`-isogeny from a rational `2`-torsion abscissa `x0` (`f(x0) == 0`) or
/// an odd `ell`-isogeny (`ell in {3, 5}`) from its non-identity `+-P` abscissa set `kernel_xs`
/// (`|kernel_xs| == 1` for `ell = 2` or `ell = 3`, `|kernel_xs| == 2` for `ell = 5`).
pub fn build_velu_isogeny<F: FieldCtx>(
    origin: &SwCurve<F>,
    degree: u64,
    kernel_xs: &[F::Elem],
    m: &mut OpMetrics,
) -> Option<VeluIsogeny<F>> {
    let ctx = &origin.ctx;
    let mut v_sum = ctx.zero();
    let mut w_sum = ctx.zero();
    let mut terms = Vec::with_capacity(kernel_xs.len());

    for &xq in kernel_xs {
        let xq2 = ctx.sqr(xq, m);
        let gxq = ctx.add(ctx.mul(ctx.from_u64(3), xq2, m), origin.a, m);
        let fxq = origin.eval_f(xq, m);
        let (vq, uq) = if degree == 2 {
            // Order-2 point (xq, 0): v_Q = gx_Q, u_Q = gy_Q^2 = 0
            (gxq, ctx.zero())
        } else {
            // Pair {Q, -Q} of order > 2: v_Q = 2 gx_Q, u_Q = 4 f(x_Q)
            let v = ctx.add(gxq, gxq, m);
            let two_f = ctx.add(fxq, fxq, m);
            let u = ctx.add(two_f, two_f, m);
            (v, u)
        };
        let wq = ctx.add(uq, ctx.mul(xq, vq, m), m);
        v_sum = ctx.add(v_sum, vq, m);
        w_sum = ctx.add(w_sum, wq, m);
        terms.push((xq, vq, uq));
    }

    let a_new = ctx.sub(origin.a, ctx.mul(ctx.from_u64(5), v_sum, m), m);
    let b_new = ctx.sub(origin.b, ctx.mul(ctx.from_u64(7), w_sum, m), m);
    let gen_img = eval_velu_isogeny_pt(ctx, &terms, origin.gen, m)?;
    let target = SwCurve::new_certified(
        ctx.clone(),
        a_new,
        b_new,
        origin.full_order,
        origin.n,
        gen_img,
        false,
    )
    .ok()?;
    Some(VeluIsogeny {
        degree,
        target,
        terms,
    })
}

/// Cold scan of all rational `ell`-isogeny neighbors of `origin` for `ell in degrees` (`2, 3, 5`),
/// charging every division-polynomial evaluation into `m`.
pub fn enumerate_velu_neighbors<F: FieldCtx>(
    origin: &SwCurve<F>,
    degrees: &[u64],
    m: &mut OpMetrics,
) -> Vec<VeluIsogeny<F>> {
    let ctx = &origin.ctx;
    let card = ctx.card();
    let a = origin.a;
    let b = origin.b;
    let mut out = Vec::new();

    if degrees.contains(&2) {
        for idx in 0..card {
            let x = ctx.index_to_elem(idx);
            if origin.eval_f(x, m) == ctx.zero() {
                if let Some(iso) = build_velu_isogeny(origin, 2, &[x], m) {
                    out.push(iso);
                }
            }
        }
    }

    if degrees.contains(&3) {
        // psi_3(x) = 3 x^4 + 6 a x^2 + 12 b x - a^2 == 0
        let a2 = ctx.sqr(a, m);
        let six_a = ctx.mul(ctx.from_u64(6), a, m);
        let twelve_b = ctx.mul(ctx.from_u64(12), b, m);
        let three = ctx.from_u64(3);
        for idx in 0..card {
            let x = ctx.index_to_elem(idx);
            let x2 = ctx.sqr(x, m);
            let x4 = ctx.sqr(x2, m);
            let val = ctx.sub(
                ctx.add(
                    ctx.add(ctx.mul(three, x4, m), ctx.mul(six_a, x2, m), m),
                    ctx.mul(twelve_b, x, m),
                    m,
                ),
                a2,
                m,
            );
            if val == ctx.zero() {
                if let Some(iso) = build_velu_isogeny(origin, 3, &[x], m) {
                    out.push(iso);
                }
            }
        }
    }

    if degrees.contains(&5) {
        let three = ctx.from_u64(3);
        let four = ctx.from_u64(4);
        for idx in 0..card {
            let x = ctx.index_to_elem(idx);
            let fx = origin.eval_f(x, m);
            if fx == ctx.zero() {
                continue;
            }
            let x2 = ctx.sqr(x, m);
            let num2 = ctx.sqr(ctx.add(ctx.mul(three, x2, m), a, m), m);
            let Some(inv_4f) = ctx.inv(ctx.mul(four, fx, m), m) else {
                continue;
            };
            let x_2p = ctx.sub(ctx.mul(num2, inv_4f, m), ctx.add(x, x, m), m);
            if x_2p == x {
                continue;
            }
            let f_2p = origin.eval_f(x_2p, m);
            if f_2p == ctx.zero() {
                continue;
            }
            let num4 = ctx.sqr(ctx.add(ctx.mul(three, ctx.sqr(x_2p, m), m), a, m), m);
            let Some(inv_4f2) = ctx.inv(ctx.mul(four, f_2p, m), m) else {
                continue;
            };
            let x_4p = ctx.sub(ctx.mul(num4, inv_4f2, m), ctx.add(x_2p, x_2p, m), m);
            if x_4p == x && ctx.elem_to_index(x) < ctx.elem_to_index(x_2p) {
                if let Some(iso) = build_velu_isogeny(origin, 5, &[x, x_2p], m) {
                    out.push(iso);
                }
            }
        }
    }

    out
}
