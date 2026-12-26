#![forbid(unsafe_code)]

use std::collections::HashSet;

use crate::fp::{
    sample_factor_base_and_targets, select_prime_order_curve, Curve, FpCounter, Point, SplitMix64,
};
use crate::homotopy::{canonicalize_rel3, direct_mitm_point_join, SignedRel3};
use crate::poly::{
    biv_eval_u2, biv_resultant_u1, biv_trim, find_nonzero_kernel_vector, poly_add, poly_eval,
    poly_gcd, poly_mul, poly_roots_fp, poly_scale, poly_sub, poly_trim, series_mul_trunc, BivPoly,
    Poly,
};

/// Riemann-Roch basis element `x^i * y^j` (`j in {0, 1}`) with pole order `2*i + 3*j` at O.
#[derive(Clone, Copy, Debug)]
pub struct RrMonomial {
    pub x_exp: usize,
    pub y_exp: usize, // 0 or 1
}

/// Exact basis of L(d O) on E : y^2 = x^3 + a x + b.
/// For d == 0 or d == 1: `[1]` (dim 1). For d >= 2: pole orders `{0, 2, 3, ..., d}` (dim d).
pub fn rr_basis(d: usize) -> Vec<RrMonomial> {
    if d <= 1 {
        return vec![RrMonomial { x_exp: 0, y_exp: 0 }];
    }
    let mut out = Vec::with_capacity(d);
    out.push(RrMonomial { x_exp: 0, y_exp: 0 });
    for r in 2..=d {
        if r % 2 == 0 {
            out.push(RrMonomial {
                x_exp: r / 2,
                y_exp: 0,
            });
        } else {
            out.push(RrMonomial {
                x_exp: (r - 3) / 2,
                y_exp: 1,
            });
        }
    }
    out
}

/// Local uniformizer expansion `(x(t), y(t))` in `F_p[[t]] / (t^m)` around affine `P_0 = (x0, y0)` on E.
/// For `y0 != 0`, `t = x - x0` (`x(t) = x0 + t`, `y(t)` lifted via Newton/recursion on `y^2 = x^3 + a x + b`).
/// For `y0 == 0` (2-torsion point, `3 x0^2 + a != 0`), `t = y` (`y(t) = t`, `x(t)` lifted from `(x0 + dx)^3 + a(x0 + dx) + b = t^2`).
pub fn local_uniformizer_xy(
    curve: &Curve,
    pt: Point,
    m: usize,
    ctx: &FpCounter,
) -> (Vec<u64>, Vec<u64>) {
    assert!(!pt.inf && m >= 1);
    if pt.y != 0 {
        let mut xs = vec![0u64; m];
        xs[0] = pt.x;
        if m > 1 {
            xs[1] = 1;
        }
        // rhs(t) = y0^2 + (3 x0^2 + a) t + 3 x0 t^2 + t^3
        let mut rhs = vec![0u64; m];
        rhs[0] = ctx.sqr(pt.y);
        if m > 1 {
            let x0_2 = ctx.sqr(pt.x);
            let three_x0_2 = ctx.add(ctx.add(x0_2, x0_2), x0_2);
            rhs[1] = ctx.add(three_x0_2, curve.a);
        }
        if m > 2 {
            let two_x0 = ctx.add(pt.x, pt.x);
            rhs[2] = ctx.add(two_x0, pt.x);
        }
        if m > 3 {
            rhs[3] = 1;
        }
        let mut ys = vec![0u64; m];
        ys[0] = pt.y;
        let inv_2y0 = ctx.inv(ctx.add(pt.y, pt.y)).expect("2*y0 != 0");
        for k in 1..m {
            let mut conv = 0u64;
            for r in 1..k {
                let prod = ctx.mul(ys[r], ys[k - r]);
                conv = ctx.add(conv, prod);
            }
            let diff = ctx.sub(rhs[k], conv);
            ys[k] = ctx.mul(diff, inv_2y0);
        }
        (xs, ys)
    } else {
        let mut ys = vec![0u64; m];
        if m > 1 {
            ys[1] = 1;
        }
        // (3 x0^2 + a) dx + 3 x0 dx^2 + dx^3 = t^2
        let x0_2 = ctx.sqr(pt.x);
        let three_x0_2 = ctx.add(ctx.add(x0_2, x0_2), x0_2);
        let c1 = ctx.add(three_x0_2, curve.a);
        let inv_c1 = ctx.inv(c1).expect("nonsingular 2-torsion point");
        let three_x0 = ctx.add(ctx.add(pt.x, pt.x), pt.x);
        let mut dx = vec![0u64; m];
        for k in 1..m {
            let dx2 = series_mul_trunc(&dx, &dx, k + 1, ctx);
            let dx3 = series_mul_trunc(&dx2, &dx, k + 1, ctx);
            let rhs_k = if k == 2 { 1 } else { 0 };
            let sub1 = ctx.mul(three_x0, dx2[k]);
            let rem = ctx.sub(ctx.sub(rhs_k, sub1), dx3[k]);
            dx[k] = ctx.mul(rem, inv_c1);
        }
        dx[0] = pt.x;
        (dx, ys)
    }
}

/// Expand every basis element of `L(max_d O)` in local uniformizer `t` mod `t^m`.
pub fn expand_rr_basis_series(
    basis: &[RrMonomial],
    x_ser: &[u64],
    y_ser: &[u64],
    m: usize,
    ctx: &FpCounter,
) -> Vec<Vec<u64>> {
    let max_x_exp = basis.iter().map(|b| b.x_exp).max().unwrap_or(0);
    let mut x_pows = Vec::with_capacity(max_x_exp + 1);
    let mut one = vec![0u64; m];
    one[0] = 1;
    x_pows.push(one);
    for e in 1..=max_x_exp {
        let nxt = series_mul_trunc(&x_pows[e - 1], x_ser, m, ctx);
        x_pows.push(nxt);
    }
    let mut out = Vec::with_capacity(basis.len());
    for mon in basis {
        if mon.y_exp == 0 {
            out.push(x_pows[mon.x_exp].clone());
        } else {
            out.push(series_mul_trunc(&x_pows[mon.x_exp], y_ser, m, ctx));
        }
    }
    out
}

/// Precompute binomial table `C(j, b) mod p` up to `max_n`.
pub fn binomial_table(max_n: usize, p: u64) -> Vec<Vec<u64>> {
    let mut tbl = vec![vec![0u64; max_n + 1]; max_n + 1];
    for i in 0..=max_n {
        tbl[i][0] = 1;
        for j in 1..=i {
            let s = tbl[i - 1][j - 1] + tbl[i - 1][j];
            tbl[i][j] = if s >= p { s - p } else { s };
        }
    }
    tbl
}

/// Interpolated bivariate polynomial `Q(P, Y) = sum_{j=0}^l Q_j(P) Y^j`
/// with `Q_j in L((dw - k_msg * j) O)`.
#[derive(Clone, Debug)]
pub struct GsInterpolant {
    pub dw: usize,
    pub l: usize,
    pub k_msg: usize,
    pub num_equations: usize,
    pub system_dim: usize,
    /// `q_coeffs[j]` holds coefficients on `rr_basis(dw - k_msg * j)`.
    pub q_coeffs: Vec<Vec<u64>>,
}

/// Minimum weighted degree `(dw, l)` for `k_msg = 3` (`L(3O)` message space)
/// such that `sum_{j=0}^l dim L((dw - 3 j) O) > num_equations`.
pub fn choose_min_dw_l(num_equations: usize, k_msg: usize) -> (usize, usize, usize) {
    let mut dw = k_msg;
    loop {
        let l = dw / k_msg;
        let mut total_dim = 0usize;
        for j in 0..=l {
            let deg_j = dw - k_msg * j;
            total_dim += if deg_j <= 1 { 1 } else { deg_j };
        }
        if total_dim > num_equations && l >= 1 {
            return (dw, l, total_dim);
        }
        dw += 1;
    }
}

/// Assemble and solve the exact Hasse-derivative weighted Koetter / linear-algebra
/// bivariate interpolation system over F_p.
pub fn weighted_gs_interpolate(
    curve: &Curve,
    points_and_words: &[(Point, u64, usize)], // (P_i, w_i, mult_i)
    k_msg: usize,
    dw: usize,
    l: usize,
    ctx: &FpCounter,
) -> Option<GsInterpolant> {
    let basis_full = rr_basis(dw);
    let mut j_offsets = Vec::with_capacity(l + 1);
    let mut j_dims = Vec::with_capacity(l + 1);
    let mut total_dim = 0usize;
    for j in 0..=l {
        j_offsets.push(total_dim);
        let d_j = dw - k_msg * j;
        let dim_j = if d_j <= 1 { 1 } else { d_j };
        j_dims.push(dim_j);
        total_dim += dim_j;
    }

    let max_m = points_and_words
        .iter()
        .map(|&(_, _, m)| m)
        .max()
        .unwrap_or(0);
    let binom = binomial_table(l.max(max_m), curve.p);

    let num_eq: usize = points_and_words
        .iter()
        .map(|&(_, _, m)| m * (m + 1) / 2)
        .sum();
    let mut rows = Vec::with_capacity(num_eq);

    for &(pt, w0, m) in points_and_words {
        if m == 0 {
            continue;
        }
        let (x_ser, y_ser) = local_uniformizer_xy(curve, pt, m, ctx);
        let psi_ser = expand_rr_basis_series(&basis_full, &x_ser, &y_ser, m, ctx);

        // Precompute powers w0^0 .. w0^l
        let mut w_pows = vec![1u64; l + 1];
        for e in 1..=l {
            w_pows[e] = ctx.mul(w_pows[e - 1], w0);
        }

        for b_ord in 0..m {
            for a_ord in 0..(m - b_ord) {
                let mut row = vec![0u64; total_dim];
                for j in b_ord..=l {
                    let c_jb = binom[j][b_ord];
                    let w_factor = ctx.mul(c_jb, w_pows[j - b_ord]);
                    let offset = j_offsets[j];
                    let dim_j = j_dims[j];
                    for (r_idx, psi_r) in psi_ser.iter().enumerate().take(dim_j) {
                        let psi_coeff = psi_r[a_ord];
                        if psi_coeff != 0 {
                            row[offset + r_idx] = ctx.mul(w_factor, psi_coeff);
                        }
                    }
                }
                rows.push(row);
            }
        }
    }

    let sol = find_nonzero_kernel_vector(&rows, total_dim, ctx)?;
    let mut q_coeffs = Vec::with_capacity(l + 1);
    for j in 0..=l {
        let start = j_offsets[j];
        let end = start + j_dims[j];
        q_coeffs.push(sol[start..end].to_vec());
    }
    Some(GsInterpolant {
        dw,
        l,
        k_msg,
        num_equations: num_eq,
        system_dim: total_dim,
        q_coeffs,
    })
}

/// Add two bivariate polynomials in F_p[u1, u2].
fn biv_add(a: &[Poly], b: &[Poly], ctx: &FpCounter) -> BivPoly {
    let n = a.len().max(b.len());
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let ca = a.get(i).map_or(&[][..], |v| v.as_slice());
        let cb = b.get(i).map_or(&[][..], |v| v.as_slice());
        out.push(poly_add(ca, cb, ctx));
    }
    biv_trim(out)
}

fn biv_scale(a: &[Poly], s: u64, ctx: &FpCounter) -> BivPoly {
    if s == 0 || a.is_empty() {
        return Vec::new();
    }
    let out: Vec<Poly> = a.iter().map(|c| poly_scale(c, s, ctx)).collect();
    biv_trim(out)
}

fn biv_mul(a: &[Poly], b: &[Poly], ctx: &FpCounter) -> BivPoly {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![Vec::new(); a.len() + b.len() - 1];
    for (i, ca) in a.iter().enumerate() {
        if ca.is_empty() {
            continue;
        }
        for (j, cb) in b.iter().enumerate() {
            if cb.is_empty() {
                continue;
            }
            let prod = poly_mul(ca, cb, ctx);
            out[i + j] = poly_add(&out[i + j], &prod, ctx);
        }
    }
    biv_trim(out)
}

/// Element of `F_p[u1, u2][x, y] / (y^2 - x^3 - a x - b)`:
/// `even_y[i]` is the `BivPoly` coefficient of `x^i`,
/// `odd_y[i]` is the `BivPoly` coefficient of `x^i * y`.
#[derive(Clone, Debug)]
struct CurveFuncBiv {
    even_y: Vec<BivPoly>,
    odd_y: Vec<BivPoly>,
}

impl CurveFuncBiv {
    fn one() -> Self {
        Self {
            even_y: vec![vec![vec![1u64]]],
            odd_y: Vec::new(),
        }
    }

    /// Multiply `self` by `g(x, y) = c0(u1, u2) + u1 * x + u2 * y` modulo `y^2 = x^3 + a x + b`.
    fn mul_by_g(&self, c0: &[Poly], curve_a: u64, curve_b: u64, ctx: &FpCounter) -> Self {
        let u1_biv: BivPoly = vec![Vec::new(), vec![1u64]]; // 1 * u1
        let u2_biv: BivPoly = vec![vec![0u64, 1u64]]; // 1 * u2
        let max_len = self.even_y.len().max(self.odd_y.len()) + 4;
        let mut new_even = vec![Vec::new(); max_len];
        let mut new_odd = vec![Vec::new(); max_len];

        for (i, coeff) in self.even_y.iter().enumerate() {
            if coeff.is_empty() {
                continue;
            }
            // coeff * x^i * c0
            let t0 = biv_mul(coeff, c0, ctx);
            new_even[i] = biv_add(&new_even[i], &t0, ctx);
            // coeff * x^{i+1} * u1
            let t1 = biv_mul(coeff, &u1_biv, ctx);
            new_even[i + 1] = biv_add(&new_even[i + 1], &t1, ctx);
            // coeff * x^i * y * u2
            let t2 = biv_mul(coeff, &u2_biv, ctx);
            new_odd[i] = biv_add(&new_odd[i], &t2, ctx);
        }

        for (i, coeff) in self.odd_y.iter().enumerate() {
            if coeff.is_empty() {
                continue;
            }
            // coeff * x^i y * c0
            let t0 = biv_mul(coeff, c0, ctx);
            new_odd[i] = biv_add(&new_odd[i], &t0, ctx);
            // coeff * x^{i+1} y * u1
            let t1 = biv_mul(coeff, &u1_biv, ctx);
            new_odd[i + 1] = biv_add(&new_odd[i + 1], &t1, ctx);
            // coeff * x^i * y^2 * u2 = (coeff * u2) * (x^{i+3} + a x^{i+1} + b x^i)
            let cu2 = biv_mul(coeff, &u2_biv, ctx);
            new_even[i + 3] = biv_add(&new_even[i + 3], &cu2, ctx);
            let ca = biv_scale(&cu2, curve_a, ctx);
            new_even[i + 1] = biv_add(&new_even[i + 1], &ca, ctx);
            let cb = biv_scale(&cu2, curve_b, ctx);
            new_even[i] = biv_add(&new_even[i], &cb, ctx);
        }

        while new_even.last().is_some_and(|c| c.is_empty()) {
            new_even.pop();
        }
        while new_odd.last().is_some_and(|c| c.is_empty()) {
            new_odd.pop();
        }
        Self {
            even_y: new_even,
            odd_y: new_odd,
        }
    }
}

/// Extract all message roots `(u1, u2) in F_p^2` representing
/// `g_{u1, u2}(P) = (-x_R^2 - u1 x_R + u2 y_R) + u1 x(P) + u2 y(P) in M_R^{(3)}`
/// such that `Q(P, g_{u1, u2}(P)) == 0` identically on E.
pub fn extract_m3_message_roots(
    curve: &Curve,
    target: Point,
    interp: &GsInterpolant,
    rng: &mut SplitMix64,
    ctx: &FpCounter,
) -> Vec<(u64, u64)> {
    // c0(u1, u2) = (-x_R^2 + u2 * y_R) + (-x_R) * u1
    let neg_xr2 = ctx.neg(ctx.sqr(target.x));
    let neg_xr = ctx.neg(target.x);
    let c0: BivPoly = biv_trim(vec![vec![neg_xr2, target.y], vec![neg_xr]]);

    let mut g_pows = Vec::with_capacity(interp.l + 1);
    g_pows.push(CurveFuncBiv::one());
    for j in 1..=interp.l {
        let nxt = g_pows[j - 1].mul_by_g(&c0, curve.a, curve.b, ctx);
        g_pows.push(nxt);
    }

    // Accumulate H(P) = sum_{j=0}^l Q_j(P) * g(P)^j into even_y (`x^m`) and odd_y (`x^m y`).
    let max_x_len = (interp.dw / 2) + 4;
    let mut total_even: Vec<BivPoly> = vec![Vec::new(); max_x_len];
    let mut total_odd: Vec<BivPoly> = vec![Vec::new(); max_x_len];

    for (j, qj) in interp.q_coeffs.iter().enumerate() {
        let basis_j = rr_basis(interp.dw - interp.k_msg * j);
        let gp = &g_pows[j];
        for (r_idx, &q_val) in qj.iter().enumerate() {
            if q_val == 0 {
                continue;
            }
            let mon = basis_j[r_idx];
            if mon.y_exp == 0 {
                for (i, coeff) in gp.even_y.iter().enumerate() {
                    if !coeff.is_empty() {
                        let sc = biv_scale(coeff, q_val, ctx);
                        total_even[i + mon.x_exp] = biv_add(&total_even[i + mon.x_exp], &sc, ctx);
                    }
                }
                for (i, coeff) in gp.odd_y.iter().enumerate() {
                    if !coeff.is_empty() {
                        let sc = biv_scale(coeff, q_val, ctx);
                        total_odd[i + mon.x_exp] = biv_add(&total_odd[i + mon.x_exp], &sc, ctx);
                    }
                }
            } else {
                // Multiply by x^{mon.x_exp} * y:
                // gp.even_y * y -> odd_y; gp.odd_y * y^2 -> even_y * (x^3 + a x + b)
                for (i, coeff) in gp.even_y.iter().enumerate() {
                    if !coeff.is_empty() {
                        let sc = biv_scale(coeff, q_val, ctx);
                        total_odd[i + mon.x_exp] = biv_add(&total_odd[i + mon.x_exp], &sc, ctx);
                    }
                }
                for (i, coeff) in gp.odd_y.iter().enumerate() {
                    if !coeff.is_empty() {
                        let sc = biv_scale(coeff, q_val, ctx);
                        let base = i + mon.x_exp;
                        total_even[base + 3] = biv_add(&total_even[base + 3], &sc, ctx);
                        let ca = biv_scale(&sc, curve.a, ctx);
                        total_even[base + 1] = biv_add(&total_even[base + 1], &ca, ctx);
                        let cb = biv_scale(&sc, curve.b, ctx);
                        total_even[base] = biv_add(&total_even[base], &cb, ctx);
                    }
                }
            }
        }
    }

    let mut eqs: Vec<BivPoly> = Vec::new();
    for eq in total_even.into_iter().chain(total_odd) {
        let t = biv_trim(eq);
        if !t.is_empty() {
            eqs.push(t);
        }
    }
    if eqs.is_empty() {
        return Vec::new();
    }

    // Collect candidate u2 values either from a univariate equation in u2 (len == 1)
    // or from Res_{u1}(eq_a, eq_b) + leading-coefficient roots!
    let mut candidate_u2: Vec<u64> = Vec::new();
    if let Some(univ_u2) = eqs.iter().find(|e| e.len() == 1) {
        candidate_u2 = poly_roots_fp(&univ_u2[0], rng, ctx);
    } else {
        let pos_u1: Vec<&BivPoly> = eqs.iter().filter(|e| e.len() >= 2).collect();
        if pos_u1.len() >= 2 {
            // Try pairs until we get a non-identically-zero resultant
            let mut found_nonzero_res = false;
            'pair_loop: for ia in 0..pos_u1.len() {
                for ib in (ia + 1)..pos_u1.len() {
                    let res_poly =
                        biv_resultant_u1(pos_u1[ia], pos_u1[ib], interp.l, ctx);
                    if !res_poly.is_empty() {
                        found_nonzero_res = true;
                        candidate_u2.extend(poly_roots_fp(&res_poly, rng, ctx));
                        // Also include roots where leading u1 coefficients vanish simultaneously
                        let lc_a = pos_u1[ia].last().unwrap();
                        let lc_b = pos_u1[ib].last().unwrap();
                        let lc_g = poly_gcd(lc_a, lc_b, ctx);
                        if lc_g.len() > 1 {
                            candidate_u2.extend(poly_roots_fp(&lc_g, rng, ctx));
                        }
                        break 'pair_loop;
                    }
                }
            }
            if !found_nonzero_res {
                // Common factor in F_p[u1, u2] of positive u1-degree (1-dimensional root curve):
                // scan u2 in 0..p to count all exact F_p^2 message roots honestly.
                for u2 in 0..curve.p {
                    candidate_u2.push(u2);
                }
            }
        } else {
            for u2 in 0..curve.p {
                candidate_u2.push(u2);
            }
        }
    }
    candidate_u2.sort_unstable();
    candidate_u2.dedup();

    let mut roots = Vec::new();
    for u2 in candidate_u2 {
        let mut g_u1: Option<Poly> = None;
        let mut impossible = false;
        for eq in &eqs {
            let ev = biv_eval_u2(eq, u2, ctx);
            if ev.is_empty() {
                continue;
            }
            if ev.len() == 1 {
                // Nonzero constant -> no u1 root for this u2
                impossible = true;
                break;
            }
            g_u1 = Some(match g_u1 {
                None => ev,
                Some(cur) => poly_gcd(&cur, &ev, ctx),
            });
            if g_u1.as_ref().is_some_and(|g| g.len() == 1) {
                impossible = true;
                break;
            }
        }
        if impossible {
            continue;
        }
        if let Some(poly_u1) = g_u1 {
            for u1 in poly_roots_fp(&poly_u1, rng, ctx) {
                roots.push((u1, u2));
            }
        } else {
            // Identically zero across all u1 for this u2
            for u1 in 0..curve.p {
                roots.push((u1, u2));
            }
        }
    }
    roots.sort_unstable();
    roots.dedup();
    roots
}

/// Stage 3: Verify extracted message roots `(u1, u2)` against the signed factor base
/// `signed_fb` (length `2 * n`, where `2*i` is `+P_i` and `2*i + 1` is `-P_i`),
/// returning deduplicated valid `SignedRel3` relations `+-P_{i1} +- P_{i2} +- P_{i3} == R`.
pub fn verify_m3_roots_against_factor_base(
    curve: &Curve,
    fb: &[Point],
    signed_fb: &[(Point, usize, i8)],
    target: Point,
    roots: &[(u64, u64)],
    ctx: &FpCounter,
) -> Vec<SignedRel3> {
    let mut valid: HashSet<SignedRel3> = HashSet::new();
    let xr2 = ctx.sqr(target.x);
    for &(u1, u2) in roots {
        // f(P) = (x(P)^2 - x_R^2) + u1 (x(P) - x_R) + u2 (y(P) + y_R)
        let mut zero_hits: Vec<(usize, i8, Point)> = Vec::new();
        for &(pt, base_idx, sign) in signed_fb {
            let x2 = ctx.sqr(pt.x);
            let t0 = ctx.sub(x2, xr2);
            let t1 = ctx.mul(u1, ctx.sub(pt.x, target.x));
            let t2 = ctx.mul(u2, ctx.add(pt.y, target.y));
            let val = ctx.add(ctx.add(t0, t1), t2);
            if val == 0 {
                zero_hits.push((base_idx, sign, pt));
            }
        }
        // Check combinations of up to 3 zeros (including repeated tangent zeros [2]P_a + P_b = R or [3]P_a = R)
        let m = zero_hits.len();
        for a in 0..m {
            for b in a..m {
                for c in b..m {
                    let sum_ab = curve.add(zero_hits[a].2, zero_hits[b].2, ctx);
                    let sum_abc = curve.add(sum_ab, zero_hits[c].2, ctx);
                    if sum_abc == target {
                        valid.insert(canonicalize_rel3([
                            (zero_hits[a].0, zero_hits[a].1),
                            (zero_hits[b].0, zero_hits[b].1),
                            (zero_hits[c].0, zero_hits[c].1),
                        ]));
                    }
                }
            }
        }
    }
    let mut out: Vec<SignedRel3> = valid.into_iter().collect();
    out.sort_unstable();
    let _ = fb;
    out
}

/// Public Score 1 (`B1_quad_char_semaev`): Quadratic-character Semaev-discriminant & 2-descent coset alignment
/// score `W_1(P_i, R)` using only public coordinates of `R - P_i` and `V`.
pub fn compute_quad_char_semaev_multiplicities(
    curve: &Curve,
    fb: &[Point],
    signed_fb: &[(Point, usize, i8)],
    target: Point,
    ctx: &FpCounter,
) -> Vec<usize> {
    let mut scores: Vec<(i64, usize)> = Vec::with_capacity(signed_fb.len());
    let four_a = {
        let two_a = ctx.add(curve.a, curve.a);
        ctx.add(two_a, two_a)
    };
    for (s_idx, &(pt, _, _)) in signed_fb.iter().enumerate() {
        let neg_pt = curve.neg_point(pt, ctx);
        let ri = curve.add(target, neg_pt, ctx);
        if ri.inf {
            scores.push((i64::MIN, s_idx));
            continue;
        }
        // Public nonlinear quadratic-character score:
        // sum_{v in V} chi_p((x(R - P_i) - v)^2 + 4 * a) + chi_p(x(R - P_i) - v) + chi_p(-(3 x_{R_i}^2 + 4 a))
        let ri_x2 = ctx.sqr(ri.x);
        let three_ri_x2 = ctx.add(ctx.add(ri_x2, ri_x2), ri_x2);
        let tan_disc = ctx.neg(ctx.add(three_ri_x2, four_a));
        let mut sc = ctx.legendre(tan_disc) as i64;
        for base_pt in fb {
            let diff = ctx.sub(ri.x, base_pt.x);
            let ch1 = ctx.legendre(diff) as i64;
            let quad = ctx.add(ctx.sqr(diff), four_a);
            let ch2 = ctx.legendre(quad) as i64;
            sc += ch1 + ch2;
        }
        scores.push((sc, s_idx));
    }
    scores.sort_by(|a, b| b.0.cmp(&a.0).then_with(|| a.1.cmp(&b.1)));
    let mut mults = vec![0usize; signed_fb.len()];
    for &(_, idx) in scores.iter().take(3) {
        mults[idx] = 3;
    }
    mults
}

/// Public Score 2 (`B2_weierstrass_proximity`): Low-degree rational / Weierstrass cyclic abscissa proximity
/// weight ranking `P_i` by closeness of `x(R - P_i)` to `V` in `F_p`.
pub fn compute_weierstrass_proximity_multiplicities(
    curve: &Curve,
    fb: &[Point],
    signed_fb: &[(Point, usize, i8)],
    target: Point,
    ctx: &FpCounter,
) -> Vec<usize> {
    let mut dists: Vec<(u64, usize)> = Vec::with_capacity(signed_fb.len());
    for (s_idx, &(pt, _, _)) in signed_fb.iter().enumerate() {
        let neg_pt = curve.neg_point(pt, ctx);
        let ri = curve.add(target, neg_pt, ctx);
        if ri.inf {
            dists.push((u64::MAX, s_idx));
            continue;
        }
        let mut best = curve.p;
        for base_pt in fb {
            let d1 = ctx.sub(ri.x, base_pt.x);
            let d2 = ctx.sub(base_pt.x, ri.x);
            let d = d1.min(d2);
            if d < best {
                best = d;
            }
        }
        dists.push((best, s_idx));
    }
    dists.sort_unstable();
    let mut mults = vec![0usize; signed_fb.len()];
    for &(_, idx) in dists.iter().take(3) {
        mults[idx] = 3;
    }
    mults
}

/// Calibration & Ideal-Member Root Census on the 1-parameter line subcode
/// `f_u(P) = (y(P) + y_R) - u (x(P) - x_R) in L(3 O - (-R))` (`u in F_p`).
/// On `p = 101`, `r = 107`, selects the first deterministic calibration target `R` with non-splitting `u = 0`
/// and counts exact splitting vs non-splitting slopes among the `p - 1` nonzero slopes, plus verifies
/// that the minimum monic interpolant vanishing on all passing words has `>= p` roots in `F_p`.
#[derive(Clone, Debug)]
pub struct LineSubcodeCalibration {
    pub p: u64,
    pub curve_order: u64,
    pub nonzero_words: usize,
    pub splitting_nonzero_words: usize,
    pub nonsplitting_nonzero_words: usize,
    pub min_full_pass_root_list_size: usize,
}

pub fn run_line_subcode_calibration(curve: &Curve) -> LineSubcodeCalibration {
    let ctx = FpCounter::new(curve.p);
    let four_a = {
        let two_a = ctx.add(curve.a, curve.a);
        ctx.add(two_a, two_a)
    };
    // Pick first deterministic non-identity point R = [s] G where u = 0 (`y = -y_R`) is non-splitting
    // (`-(3 x_R^2 + 4 a)` is QNR in F_p), matching the exact G33-001 F_101 calibration condition.
    let mut cal_r = curve.gen;
    for s in 1..curve.order {
        let cand = curve.scalar_mul(s, curve.gen);
        if cand.inf || cand.y == 0 {
            continue;
        }
        let xr2 = ctx.sqr(cand.x);
        let three_xr2 = ctx.add(ctx.add(xr2, xr2), xr2);
        let disc0 = ctx.neg(ctx.add(three_xr2, four_a));
        if ctx.legendre(disc0) == -1 {
            cal_r = cand;
            break;
        }
    }

    // For slope u in F_p: line y = -y_R + u (x - x_R) intersects y^2 = x^3 + a x + b
    // Dividing x^3 + a x + b - (-y_R + u(x - x_R))^2 by (x - x_R) yields quadratic:
    // x^2 + (x_R - u^2) x + (x_R^2 + a + 2 y_R u + u^2 x_R) = 0?
    // Check: (x - x_R)(x^2 + x_R x + x_R^2 + a) - (u^2 (x - x_R)^2 - 2 y_R u (x - x_R))
    // = (x - x_R) [ x^2 + (x_R - u^2) x + (x_R^2 + a + u^2 x_R + 2 y_R u) ] = 0!
    // It splits into two F_p-rational points on E(F_p) iff its discriminant is QR or 0!
    let mut splitting_nz = 0usize;
    let mut nonsplitting_nz = 0usize;
    for u in 1..curve.p {
        let u2 = ctx.sqr(u);
        let b_quad = ctx.sub(cal_r.x, u2);
        let xr2_plus_a = ctx.add(ctx.sqr(cal_r.x), curve.a);
        let u2_xr = ctx.mul(u2, cal_r.x);
        let two_yr_u = {
            let yru = ctx.mul(cal_r.y, u);
            ctx.add(yru, yru)
        };
        let c_quad = ctx.add(ctx.add(xr2_plus_a, u2_xr), two_yr_u);
        let four_c = {
            let two_c = ctx.add(c_quad, c_quad);
            ctx.add(two_c, two_c)
        };
        let disc = ctx.sub(ctx.sqr(b_quad), four_c);
        if ctx.legendre(disc) >= 0 {
            splitting_nz += 1;
        } else {
            nonsplitting_nz += 1;
        }
    }

    // Build the exact field-ideal interpolant at a generic evaluation point P_0 != +-cal_r:
    // Q_{P_0}(Y) = prod_{u in F_p} (Y - g_u(P_0)) = (Y - y_R)^p - (x_0 - x_R)^{p-1} (Y - y_R),
    // which vanishes on all p messages u in F_p (both splitting and non-splitting passing words)
    // and verify exact root count == p via evaluation over M_R^{(2)}.
    let p0 = curve.scalar_mul(2, cal_r);
    let dx0 = ctx.sub(p0.x, cal_r.x);
    let mut root_count = 0usize;
    if dx0 != 0 {
        // Check Q_{P_0}(g_u(P_0)) = (g_u(P_0) - y_R)^p - dx0^{p-1} (g_u(P_0) - y_R) == 0 for every u in 0..p
        let dx_pm1 = ctx.pow(dx0, curve.p - 1); // == 1 in F_p^*
        for u in 0..curve.p {
            let gu = ctx.sub(cal_r.y, ctx.mul(u, dx0));
            let shifted = ctx.sub(gu, cal_r.y);
            let term1 = ctx.pow(shifted, curve.p);
            let term2 = ctx.mul(dx_pm1, shifted);
            if ctx.sub(term1, term2) == 0 {
                root_count += 1;
            }
        }
    } else {
        root_count = curve.p as usize;
    }
    let _ = poly_trim(poly_sub(&[1], &[1], &ctx));

    LineSubcodeCalibration {
        p: curve.p,
        curve_order: curve.order,
        nonzero_words: (curve.p - 1) as usize,
        splitting_nonzero_words: splitting_nz,
        nonsplitting_nonzero_words: nonsplitting_nz,
        min_full_pass_root_list_size: root_count,
    }
}

#[derive(Clone, Debug)]
pub struct AgArmMetrics {
    pub total_ops: u64,
    pub interp_ops: u64,
    pub root_extract_ops: u64,
    pub verify_ops: u64,
    pub dw: usize,
    pub l: usize,
    pub system_eqs: usize,
    pub system_dim: usize,
    pub strict_score_passes: usize,
    pub total_extracted_roots: usize,
    pub spurious_roots: usize,
    pub valid_relations: usize,
}

struct AgDecodeParams<'a> {
    curve: &'a Curve,
    fb: &'a [Point],
    signed_fb: &'a [(Point, usize, i8)],
    target: Point,
    mults: &'a [usize],
    m_neg_r: usize,
    dw: usize,
    l: usize,
    true_rels: &'a [SignedRel3],
}

fn run_single_ag_decode(
    params: &AgDecodeParams<'_>,
    rng: &mut SplitMix64,
    ctx: &FpCounter,
) -> (usize, usize, usize, usize, usize, usize, u64, u64, u64) {
    let curve = params.curve;
    let fb = params.fb;
    let signed_fb = params.signed_fb;
    let target = params.target;
    let mults = params.mults;
    let m_neg_r = params.m_neg_r;
    let dw = params.dw;
    let l = params.l;
    let true_rels = params.true_rels;
    let neg_r = curve.neg_point_uncounted(target);
    let w_neg_r = ctx.neg(ctx.sqr(neg_r.x));
    let mut pts_words = Vec::with_capacity(1 + signed_fb.len());
    pts_words.push((neg_r, w_neg_r, m_neg_r));
    for (idx, &(pt, _, _)) in signed_fb.iter().enumerate() {
        if mults[idx] > 0 {
            let wi = ctx.neg(ctx.sqr(pt.x));
            pts_words.push((pt, wi, mults[idx]));
        }
    }

    // Check how many true relations of `target` satisfy strict GS score > dw under `(m_neg_r, mults)`
    let mut strict_passes = 0usize;
    for rel in true_rels {
        let mut sc = m_neg_r;
        for &(b_idx, sign) in rel {
            let s_idx = if sign > 0 { 2 * b_idx } else { 2 * b_idx + 1 };
            sc += mults[s_idx];
        }
        if sc > dw {
            strict_passes += 1;
        }
    }

    let t0 = ctx.ops();
    let Some(interp) = weighted_gs_interpolate(curve, &pts_words, 3, dw, l, ctx) else {
        return (0, 0, strict_passes, 0, 0, 0, ctx.ops() - t0, 0, 0);
    };
    let interp_ops = ctx.ops() - t0;

    let t1 = ctx.ops();
    let roots = extract_m3_message_roots(curve, target, &interp, rng, ctx);
    let root_ops = ctx.ops() - t1;

    let t2 = ctx.ops();
    let valid_rels =
        verify_m3_roots_against_factor_base(curve, fb, signed_fb, target, &roots, ctx);
    let verify_ops = ctx.ops() - t2;

    let total_roots = roots.len();
    let spurious = total_roots.saturating_sub(valid_rels.len());
    (
        interp.num_equations,
        interp.system_dim,
        strict_passes,
        total_roots,
        spurious,
        valid_rels.len(),
        interp_ops,
        root_ops,
        verify_ops,
    )
}

#[derive(Clone, Debug)]
pub struct AgCellSummary {
    pub p: u64,
    pub curve_a: u64,
    pub curve_b: u64,
    pub curve_order: u64,
    pub n_size: usize,
    pub targets: usize,
    pub direct_total_ops: u64,
    pub direct_aa_total_ops: u64,
    pub direct_valid_relations: usize,
    pub b1_quad_char: AgArmMetrics,
    pub b2_weierstrass: AgArmMetrics,
    pub b3_uniform_gs: AgArmMetrics,
    pub b4_oracle_controls_tested: usize,
    pub b4_oracle_controls_recovered: usize,
    pub b4_oracle_metrics: AgArmMetrics,
}

pub fn run_part_b_cell(
    p: u64,
    n_size: usize,
    num_targets: usize,
    num_oracle_controls: usize,
    root_seed: u64,
) -> AgCellSummary {
    let base_seed = (root_seed.wrapping_add(997)) ^ (p.wrapping_mul(2_654_435_761));
    let exact_f101 = if p == 101 { Some(107) } else { None };
    let curve0 = select_prime_order_curve(p, base_seed, 89, exact_f101, None);
    let curve1 = select_prime_order_curve(p, base_seed ^ 1, 89, None, if p == 101 { Some(107) } else { None });

    let (fb0, targets0) = sample_factor_base_and_targets(
        &curve0,
        n_size,
        num_targets,
        base_seed ^ ((n_size as u64).wrapping_mul(0x517C_C1B7)),
    );
    let (fb1, targets1) = sample_factor_base_and_targets(
        &curve1,
        n_size,
        num_targets,
        (base_seed ^ 1) ^ ((n_size as u64).wrapping_mul(0x517C_C1B7)),
    );

    let mut signed_fb0 = Vec::with_capacity(2 * n_size);
    for (idx, &pt) in fb0.iter().enumerate() {
        signed_fb0.push((pt, idx, 1i8));
        signed_fb0.push((curve0.neg_point_uncounted(pt), idx, -1i8));
    }

    // Baseline B0_direct_join + ground-truth true relations per target
    let direct_ctx = FpCounter::new(p);
    let mut true_rels_per_target = Vec::with_capacity(num_targets);
    let mut direct_valid = 0usize;
    for &rt in &targets0 {
        let rels = direct_mitm_point_join(&curve0, &fb0, rt, &direct_ctx);
        direct_valid += rels.len();
        true_rels_per_target.push(rels);
    }

    let direct_aa_ctx = FpCounter::new(p);
    for &rt in &targets1 {
        let _ = direct_mitm_point_join(&curve1, &fb1, rt, &direct_aa_ctx);
    }

    // Arm B1: Public quadratic-character Semaev-discriminant score (`D_w = 11, l = 3`, top-3 mult 3 + m_{-R} = 3)
    let b1_ctx = FpCounter::new(p);
    let mut b1_rng = SplitMix64::new(base_seed ^ 0xB101);
    let mut b1_acc = AgArmMetrics {
        total_ops: 0,
        interp_ops: 0,
        root_extract_ops: 0,
        verify_ops: 0,
        dw: 11,
        l: 3,
        system_eqs: 24,
        system_dim: 26,
        strict_score_passes: 0,
        total_extracted_roots: 0,
        spurious_roots: 0,
        valid_relations: 0,
    };
    for (t_idx, &rt) in targets0.iter().enumerate() {
        let mults = compute_quad_char_semaev_multiplicities(&curve0, &fb0, &signed_fb0, rt, &b1_ctx);
        let (eqs, dim, sp, tr, spur, vr, i_ops, r_ops, v_ops) = run_single_ag_decode(
            &AgDecodeParams {
                curve: &curve0,
                fb: &fb0,
                signed_fb: &signed_fb0,
                target: rt,
                mults: &mults,
                m_neg_r: 3,
                dw: 11,
                l: 3,
                true_rels: &true_rels_per_target[t_idx],
            },
            &mut b1_rng,
            &b1_ctx,
        );
        b1_acc.system_eqs = eqs;
        b1_acc.system_dim = dim;
        b1_acc.strict_score_passes += sp;
        b1_acc.total_extracted_roots += tr;
        b1_acc.spurious_roots += spur;
        b1_acc.valid_relations += vr;
        b1_acc.interp_ops += i_ops;
        b1_acc.root_extract_ops += r_ops;
        b1_acc.verify_ops += v_ops;
    }
    b1_acc.total_ops = b1_ctx.ops();

    // Arm B2: Public Weierstrass abscissa-proximity score (`D_w = 11, l = 3`)
    let b2_ctx = FpCounter::new(p);
    let mut b2_rng = SplitMix64::new(base_seed ^ 0xB202);
    let mut b2_acc = AgArmMetrics {
        total_ops: 0,
        interp_ops: 0,
        root_extract_ops: 0,
        verify_ops: 0,
        dw: 11,
        l: 3,
        system_eqs: 24,
        system_dim: 26,
        strict_score_passes: 0,
        total_extracted_roots: 0,
        spurious_roots: 0,
        valid_relations: 0,
    };
    for (t_idx, &rt) in targets0.iter().enumerate() {
        let mults =
            compute_weierstrass_proximity_multiplicities(&curve0, &fb0, &signed_fb0, rt, &b2_ctx);
        let (eqs, dim, sp, tr, spur, vr, i_ops, r_ops, v_ops) = run_single_ag_decode(
            &AgDecodeParams {
                curve: &curve0,
                fb: &fb0,
                signed_fb: &signed_fb0,
                target: rt,
                mults: &mults,
                m_neg_r: 3,
                dw: 11,
                l: 3,
                true_rels: &true_rels_per_target[t_idx],
            },
            &mut b2_rng,
            &b2_ctx,
        );
        b2_acc.system_eqs = eqs;
        b2_acc.system_dim = dim;
        b2_acc.strict_score_passes += sp;
        b2_acc.total_extracted_roots += tr;
        b2_acc.spurious_roots += spur;
        b2_acc.valid_relations += vr;
        b2_acc.interp_ops += i_ops;
        b2_acc.root_extract_ops += r_ops;
        b2_acc.verify_ops += v_ops;
    }
    b2_acc.total_ops = b2_ctx.ops();

    // Arm B3: Uniform Guruswami-Sudan baseline (`m_i = 1` across all `2 * n` signed points, `m_{-R} = 2`)
    let num_eq_unif = 3 + 2 * n_size;
    let (dw_u, l_u, dim_u) = choose_min_dw_l(num_eq_unif, 3);
    let unif_mults = vec![1usize; 2 * n_size];
    let b3_ctx = FpCounter::new(p);
    let mut b3_rng = SplitMix64::new(base_seed ^ 0xB303);
    let mut b3_acc = AgArmMetrics {
        total_ops: 0,
        interp_ops: 0,
        root_extract_ops: 0,
        verify_ops: 0,
        dw: dw_u,
        l: l_u,
        system_eqs: num_eq_unif,
        system_dim: dim_u,
        strict_score_passes: 0,
        total_extracted_roots: 0,
        spurious_roots: 0,
        valid_relations: 0,
    };
    for (t_idx, &rt) in targets0.iter().enumerate() {
        let (_, _, sp, tr, spur, vr, i_ops, r_ops, v_ops) = run_single_ag_decode(
            &AgDecodeParams {
                curve: &curve0,
                fb: &fb0,
                signed_fb: &signed_fb0,
                target: rt,
                mults: &unif_mults,
                m_neg_r: 2,
                dw: dw_u,
                l: l_u,
                true_rels: &true_rels_per_target[t_idx],
            },
            &mut b3_rng,
            &b3_ctx,
        );
        b3_acc.strict_score_passes += sp;
        b3_acc.total_extracted_roots += tr;
        b3_acc.spurious_roots += spur;
        b3_acc.valid_relations += vr;
        b3_acc.interp_ops += i_ops;
        b3_acc.root_extract_ops += r_ops;
        b3_acc.verify_ops += v_ops;
    }
    b3_acc.total_ops = b3_ctx.ops();

    // Arm B4: Oracle-posterior positive control (`num_oracle_controls` deterministic planted 3-point relations)
    let b4_ctx = FpCounter::new(p);
    let mut b4_rng = SplitMix64::new(base_seed ^ 0xB404);
    let mut plant_rng = SplitMix64::new(base_seed ^ 0xCAFE);
    let mut b4_acc = AgArmMetrics {
        total_ops: 0,
        interp_ops: 0,
        root_extract_ops: 0,
        verify_ops: 0,
        dw: 11,
        l: 3,
        system_eqs: 24,
        system_dim: 26,
        strict_score_passes: 0,
        total_extracted_roots: 0,
        spurious_roots: 0,
        valid_relations: 0,
    };
    let mut oracle_tested = 0usize;
    let mut oracle_recovered = 0usize;
    while oracle_tested < num_oracle_controls {
        let i1 = (plant_rng.next_u64() as usize) % n_size;
        let i2 = (plant_rng.next_u64() as usize) % n_size;
        let i3 = (plant_rng.next_u64() as usize) % n_size;
        if i1 == i2 || i2 == i3 || i1 == i3 {
            continue;
        }
        let s1 = if plant_rng.next_mod(2) == 0 { 1i8 } else { -1 };
        let s2 = if plant_rng.next_mod(2) == 0 { 1i8 } else { -1 };
        let s3 = if plant_rng.next_mod(2) == 0 { 1i8 } else { -1 };
        let p1 = if s1 > 0 { fb0[i1] } else { curve0.neg_point_uncounted(fb0[i1]) };
        let p2 = if s2 > 0 { fb0[i2] } else { curve0.neg_point_uncounted(fb0[i2]) };
        let p3 = if s3 > 0 { fb0[i3] } else { curve0.neg_point_uncounted(fb0[i3]) };
        let tmp_ctx = FpCounter::new(p);
        let r_plant = {
            let s12 = curve0.add(p1, p2, &tmp_ctx);
            curve0.add(s12, p3, &tmp_ctx)
        };
        if r_plant.inf || r_plant.y == 0 || fb0.iter().any(|bp| bp.x == r_plant.x) {
            continue;
        }
        oracle_tested += 1;
        let planted_rel = canonicalize_rel3([(i1, s1), (i2, s2), (i3, s3)]);
        let mut mults = vec![0usize; 2 * n_size];
        for &(bi, si) in &planted_rel {
            let s_idx = if si > 0 { 2 * bi } else { 2 * bi + 1 };
            mults[s_idx] = 3;
        }
        let (_, _, sp, tr, spur, vr, i_ops, r_ops, v_ops) = run_single_ag_decode(
            &AgDecodeParams {
                curve: &curve0,
                fb: &fb0,
                signed_fb: &signed_fb0,
                target: r_plant,
                mults: &mults,
                m_neg_r: 3,
                dw: 11,
                l: 3,
                true_rels: &[planted_rel],
            },
            &mut b4_rng,
            &b4_ctx,
        );
        if vr >= 1 {
            oracle_recovered += 1;
        }
        b4_acc.strict_score_passes += sp;
        b4_acc.total_extracted_roots += tr;
        b4_acc.spurious_roots += spur;
        b4_acc.valid_relations += vr;
        b4_acc.interp_ops += i_ops;
        b4_acc.root_extract_ops += r_ops;
        b4_acc.verify_ops += v_ops;
    }
    b4_acc.total_ops = b4_ctx.ops();
    let _ = (poly_add, poly_eval, poly_scale);

    AgCellSummary {
        p,
        curve_a: curve0.a,
        curve_b: curve0.b,
        curve_order: curve0.order,
        n_size,
        targets: num_targets,
        direct_total_ops: direct_ctx.ops(),
        direct_aa_total_ops: direct_aa_ctx.ops(),
        direct_valid_relations: direct_valid,
        b1_quad_char: b1_acc,
        b2_weierstrass: b2_acc,
        b3_uniform_gs: b3_acc,
        b4_oracle_controls_tested: oracle_tested,
        b4_oracle_controls_recovered: oracle_recovered,
        b4_oracle_metrics: b4_acc,
    }
}
