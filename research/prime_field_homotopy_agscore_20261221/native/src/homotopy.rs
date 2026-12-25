#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet};

use crate::fp::{
    sample_factor_base_and_targets, select_cusp_section_curve, select_prime_order_curve, Curve,
    FpCounter, Point,
};
use crate::poly::{
    poly_add, poly_deg, poly_div_rem, poly_eval, poly_gcd, poly_mul, poly_scale, poly_sub,
    poly_trim, series_add_trunc, series_inv_trunc, series_mul_trunc, series_sub_trunc, Poly,
};

/// Canonical sorted signed m = 3 relation `sum_{r=0}^2 sign_r * P_{idx_r} == R`.
pub type SignedRel3 = [(usize, i8); 3];

pub fn canonicalize_rel3(mut terms: [(usize, i8); 3]) -> SignedRel3 {
    terms.sort_unstable();
    terms
}

#[cfg(test)]
pub fn verify_signed_rel3(
    curve: &Curve,
    fb: &[Point],
    target: Point,
    rel: SignedRel3,
    ctx: &FpCounter,
) -> bool {
    let mut acc = Point::infinity();
    for &(idx, sign) in &rel {
        let pt = if sign >= 0 {
            fb[idx]
        } else {
            curve.neg_point(fb[idx], ctx)
        };
        acc = curve.add(acc, pt, ctx);
    }
    acc == target
}

/// Arm A0 / B0: Direct E_1(F_p) Meet-in-the-Middle (MITM) point-join for m = 3 relations.
/// Uses Montgomery batch inversion for the B target-shift chords (2B shifted points)
/// and for the C(B, 2) pair chords + B doublings.
pub fn direct_mitm_point_join(
    curve: &Curve,
    fb: &[Point],
    target: Point,
    ctx: &FpCounter,
) -> Vec<SignedRel3> {
    let b = fb.len();
    // 1. Build shifted-target abscissa table for R - P_k (sign_k = +1) and R + P_k (sign_k = -1).
    let mut shift_denoms = Vec::with_capacity(b);
    for pt in fb {
        shift_denoms.push(ctx.sub(pt.x, target.x));
    }
    let shift_invs = ctx.batch_inv(&shift_denoms);
    let mut table: HashMap<u64, Vec<(usize, i8, Point)>> = HashMap::with_capacity(2 * b);
    for (k, &pt) in fb.iter().enumerate() {
        if pt.x == target.x {
            // Fallback exact additions when x_k == x_R
            let r_minus_p = {
                let neg_p = curve.neg_point(pt, ctx);
                curve.add(target, neg_p, ctx)
            };
            if !r_minus_p.inf {
                table.entry(r_minus_p.x).or_default().push((k, 1, r_minus_p));
            }
            let r_plus_p = curve.add(target, pt, ctx);
            if !r_plus_p.inf {
                table.entry(r_plus_p.x).or_default().push((k, -1, r_plus_p));
            }
            continue;
        }
        let inv_dx = shift_invs[k];
        // R - P_k = R + (x_k, -y_k): slope = (-y_k - y_R) / (x_k - x_R)
        let neg_yk = ctx.neg(pt.y);
        let dy_minus = ctx.sub(neg_yk, target.y);
        let lam_minus = ctx.mul(dy_minus, inv_dx);
        let lam_minus2 = ctx.sqr(lam_minus);
        let x_sum = ctx.add(target.x, pt.x);
        let x_rm = ctx.sub(lam_minus2, x_sum);
        let dx_rm = ctx.sub(target.x, x_rm);
        let y_rm = {
            let t = ctx.mul(lam_minus, dx_rm);
            ctx.sub(t, target.y)
        };
        let pt_rm = Point::affine(x_rm, y_rm);
        table.entry(x_rm).or_default().push((k, 1, pt_rm));

        // R + P_k: slope = (y_k - y_R) / (x_k - x_R)
        let dy_plus = ctx.sub(pt.y, target.y);
        let lam_plus = ctx.mul(dy_plus, inv_dx);
        let lam_plus2 = ctx.sqr(lam_plus);
        let x_rp = ctx.sub(lam_plus2, x_sum);
        let dx_rp = ctx.sub(target.x, x_rp);
        let y_rp = {
            let t = ctx.mul(lam_plus, dx_rp);
            ctx.sub(t, target.y)
        };
        let pt_rp = Point::affine(x_rp, y_rp);
        table.entry(x_rp).or_default().push((k, -1, pt_rp));
    }

    // 2. Batch-invert C(B, 2) pair chord denominators (x_j - x_i) and B doubling denominators (2 * y_i).
    let num_pairs = b * (b - 1) / 2;
    let mut pair_denoms = Vec::with_capacity(num_pairs + b);
    for i in 0..b {
        for j in (i + 1)..b {
            pair_denoms.push(ctx.sub(fb[j].x, fb[i].x));
        }
    }
    for pt in fb {
        pair_denoms.push(ctx.add(pt.y, pt.y));
    }
    let pair_invs = ctx.batch_inv(&pair_denoms);

    let mut found: HashSet<SignedRel3> = HashSet::new();
    let mut idx = 0usize;
    for i in 0..b {
        let pi = fb[i];
        for (j, &pj) in fb.iter().enumerate().skip(i + 1) {
            let inv_dx = pair_invs[idx];
            idx += 1;
            let x_sum = ctx.add(pi.x, pj.x);

            // P_i + P_j
            let dy_add = ctx.sub(pj.y, pi.y);
            let lam_add = ctx.mul(dy_add, inv_dx);
            let lam_add2 = ctx.sqr(lam_add);
            let x_add = ctx.sub(lam_add2, x_sum);
            if let Some(entries) = table.get(&x_add) {
                let dx1 = ctx.sub(pi.x, x_add);
                let y_add = {
                    let t = ctx.mul(lam_add, dx1);
                    ctx.sub(t, pi.y)
                };
                let neg_y_add = ctx.neg(y_add);
                for &(k, sk, r_shifted) in entries {
                    if r_shifted.y == y_add {
                        found.insert(canonicalize_rel3([(i, 1), (j, 1), (k, sk)]));
                    } else if r_shifted.y == neg_y_add {
                        found.insert(canonicalize_rel3([(i, -1), (j, -1), (k, sk)]));
                    }
                }
            }

            // P_i - P_j
            let neg_yj = ctx.neg(pj.y);
            let dy_sub = ctx.sub(neg_yj, pi.y);
            let lam_sub = ctx.mul(dy_sub, inv_dx);
            let lam_sub2 = ctx.sqr(lam_sub);
            let x_sub = ctx.sub(lam_sub2, x_sum);
            if let Some(entries) = table.get(&x_sub) {
                let dx1 = ctx.sub(pi.x, x_sub);
                let y_sub = {
                    let t = ctx.mul(lam_sub, dx1);
                    ctx.sub(t, pi.y)
                };
                let neg_y_sub = ctx.neg(y_sub);
                for &(k, sk, r_shifted) in entries {
                    if r_shifted.y == y_sub {
                        found.insert(canonicalize_rel3([(i, 1), (j, -1), (k, sk)]));
                    } else if r_shifted.y == neg_y_sub {
                        found.insert(canonicalize_rel3([(i, -1), (j, 1), (k, sk)]));
                    }
                }
            }
        }
    }

    // Diagonal 2 * P_i
    for (i, &pi) in fb.iter().enumerate() {
        let inv_2y = pair_invs[num_pairs + i];
        let x2 = ctx.sqr(pi.x);
        let three_x2 = {
            let two_x2 = ctx.add(x2, x2);
            ctx.add(two_x2, x2)
        };
        let num = ctx.add(three_x2, curve.a);
        let lam = ctx.mul(num, inv_2y);
        let lam2 = ctx.sqr(lam);
        let two_x = ctx.add(pi.x, pi.x);
        let x_dbl = ctx.sub(lam2, two_x);
        if let Some(entries) = table.get(&x_dbl) {
            let dx1 = ctx.sub(pi.x, x_dbl);
            let y_dbl = {
                let t = ctx.mul(lam, dx1);
                ctx.sub(t, pi.y)
            };
            let neg_y_dbl = ctx.neg(y_dbl);
            for &(k, sk, r_shifted) in entries {
                if r_shifted.y == y_dbl {
                    found.insert(canonicalize_rel3([(i, 1), (i, 1), (k, sk)]));
                } else if r_shifted.y == neg_y_dbl {
                    found.insert(canonicalize_rel3([(i, -1), (i, -1), (k, sk)]));
                }
            }
        }
    }

    let mut out: Vec<SignedRel3> = found.into_iter().collect();
    out.sort_unstable();
    out
}

/// Evaluate S_3(x1(t), x2(t), x3(t); t*a, t*b) mod t^K as a truncated power series.
pub fn semaev_s3_series(
    x1: &[u64],
    x2: &[u64],
    x3: &[u64],
    a: u64,
    b: u64,
    k: usize,
    ctx: &FpCounter,
) -> Vec<u64> {
    let mut ta = vec![0u64; k];
    let mut tb = vec![0u64; k];
    if k > 1 {
        ta[1] = a % ctx.p;
        tb[1] = b % ctx.p;
    }
    let dx = series_sub_trunc(x1, x2, k, ctx);
    let dx2 = series_mul_trunc(&dx, &dx, k, ctx);
    let x3_2 = series_mul_trunc(x3, x3, k, ctx);
    let term2 = series_mul_trunc(&dx2, &x3_2, k, ctx);

    let sum12 = series_add_trunc(x1, x2, k, ctx);
    let prod12 = series_mul_trunc(x1, x2, k, ctx);
    let prod_plus_a = series_add_trunc(&prod12, &ta, k, ctx);
    let inner1 = series_mul_trunc(&sum12, &prod_plus_a, k, ctx);
    let two_tb = series_add_trunc(&tb, &tb, k, ctx);
    let inner = series_add_trunc(&inner1, &two_tb, k, ctx);
    let two_inner = series_add_trunc(&inner, &inner, k, ctx);
    let term1 = series_mul_trunc(&two_inner, x3, k, ctx);

    let prod_minus_a = series_sub_trunc(&prod12, &ta, k, ctx);
    let c0_a = series_mul_trunc(&prod_minus_a, &prod_minus_a, k, ctx);
    let four_tb = series_add_trunc(&two_tb, &two_tb, k, ctx);
    let c0_b = series_mul_trunc(&four_tb, &sum12, k, ctx);
    let term0 = series_sub_trunc(&c0_a, &c0_b, k, ctx);

    let diff = series_sub_trunc(&term2, &term1, k, ctx);
    series_add_trunc(&diff, &term0, k, ctx)
}

/// Hensel-Newton formal power series lift of x3(t) in F_p[[t]] / (t^K)
/// solving S_3(x1, x2, x3(t); t*a, t*b) == 0 (mod t^K) for fixed x1 != x2.
pub fn newton_lift_fixed_pair(
    x1_0: u64,
    x2_0: u64,
    a: u64,
    b: u64,
    k: usize,
    ctx: &FpCounter,
) -> Option<[Vec<u64>; 2]> {
    if x1_0 == x2_0 || x1_0 == 0 || x2_0 == 0 {
        return None;
    }
    // At t = 0: (x1 - x2)^2 c0^2 - 2 (x1 + x2) x1 x2 c0 + x1^2 x2^2 = 0
    // Discriminant / 4 = ((x1 + x2)^2 - (x1 - x2)^2) x1^2 x2^2 = 4 x1^3 x2^3.
    let prod = ctx.mul(x1_0, x2_0);
    let prod3 = {
        let p2 = ctx.sqr(prod);
        ctx.mul(p2, prod)
    };
    let s = ctx.sqrt(prod3)?;
    if s == 0 {
        return None;
    }
    let dx = ctx.sub(x1_0, x2_0);
    let a2 = ctx.sqr(dx);
    let inv_a2 = ctx.inv(a2)?;
    let sum12 = ctx.add(x1_0, x2_0);
    let mid = ctx.mul(sum12, prod);
    let two_s = ctx.add(s, s);
    let c0_plus = {
        let num = ctx.add(mid, two_s);
        ctx.mul(num, inv_a2)
    };
    let c0_minus = {
        let num = ctx.sub(mid, two_s);
        ctx.mul(num, inv_a2)
    };

    let mut x1_ser = vec![0u64; k];
    let mut x2_ser = vec![0u64; k];
    x1_ser[0] = x1_0;
    x2_ser[0] = x2_0;

    let mut branches = [vec![0u64; k], vec![0u64; k]];
    for (b_idx, &c0) in [c0_plus, c0_minus].iter().enumerate() {
        let mut x3 = vec![0u64; k];
        x3[0] = c0;
        let mut prec = 1usize;
        while prec < k {
            let next_prec = (prec * 2).min(k);
            let f_val =
                semaev_s3_series(&x1_ser, &x2_ser, &x3, a, b, next_prec, ctx);
            // dF/dx3 = 2 (x1 - x2)^2 x3 - 2 ((x1 + x2)(x1 x2 + t a) + 2 t b)
            let two_a2 = ctx.add(a2, a2);
            let mut df = vec![0u64; next_prec];
            for (idx, slot) in df.iter_mut().enumerate() {
                let x3_c = x3.get(idx).copied().unwrap_or(0);
                *slot = ctx.mul(two_a2, x3_c);
            }
            let c1_0 = {
                let t = ctx.mul(sum12, prod);
                ctx.add(t, t)
            };
            df[0] = ctx.sub(df[0], c1_0);
            if next_prec > 1 {
                let sa = ctx.mul(sum12, a);
                let two_b = ctx.add(b, b);
                let inner1 = ctx.add(sa, two_b);
                let c1_1 = ctx.add(inner1, inner1);
                df[1] = ctx.sub(df[1], c1_1);
            }
            let inv_df = series_inv_trunc(&df, next_prec, ctx)?;
            let delta = series_mul_trunc(&f_val, &inv_df, next_prec, ctx);
            x3 = series_sub_trunc(&x3, &delta, next_prec, ctx);
            prec = next_prec;
        }
        branches[b_idx] = x3;
    }
    Some(branches)
}

/// Davidenko ODE formal series integration `x3'(t) = -(dS3/dt)/(dS3/dx3)` up to order K:
/// returns `(coeffs_completed, hit_zero_denom_at_step)` where `c_m = m^-1 * [t^{m-1}] x3'(t)`.
pub fn davidenko_ode_lift_check(
    x1_0: u64,
    x2_0: u64,
    c0: u64,
    a: u64,
    b: u64,
    k: usize,
    ctx: &FpCounter,
) -> (Vec<u64>, Option<usize>) {
    let dx = ctx.sub(x1_0, x2_0);
    let a2 = ctx.sqr(dx);
    let two_a2 = ctx.add(a2, a2);
    let sum12 = ctx.add(x1_0, x2_0);
    let prod = ctx.mul(x1_0, x2_0);
    let c1_0 = {
        let t = ctx.mul(sum12, prod);
        ctx.add(t, t)
    };
    let sa = ctx.mul(sum12, a);
    let two_b = ctx.add(b, b);
    let c1_1 = {
        let t = ctx.add(sa, two_b);
        ctx.add(t, t)
    };
    // dS3/dt = -c1_1 * x3(t) - (2 a x1 x2 + 4 b (x1 + x2)) + 2 a^2 t
    let d0_const = {
        let two_a_prod = {
            let ap = ctx.mul(a, prod);
            ctx.add(ap, ap)
        };
        let four_b_sum = {
            let two_bs = ctx.mul(two_b, sum12);
            ctx.add(two_bs, two_bs)
        };
        ctx.neg(ctx.add(two_a_prod, four_b_sum))
    };
    let two_a_sq = {
        let asq = ctx.sqr(a);
        ctx.add(asq, asq)
    };

    let mut c = vec![0u64; k];
    c[0] = c0;
    for m in 1..k {
        let m_mod = (m as u64) % ctx.p;
        let Some(inv_m) = ctx.inv(m_mod) else {
            return (c[..m].to_vec(), Some(m));
        };
        // Compute [t^{m-1}] x3'(t) from c[0..m]
        let mut num = vec![0u64; m];
        for idx in 0..m {
            let term = ctx.mul(c1_1, c[idx]);
            num[idx] = ctx.neg(term);
        }
        num[0] = ctx.add(num[0], d0_const);
        if m > 1 {
            num[1] = ctx.add(num[1], two_a_sq);
        }
        // -(dS3/dt) = -num
        let neg_num: Vec<u64> = num.into_iter().map(|v| ctx.neg(v)).collect();
        let mut den = vec![0u64; m];
        for idx in 0..m {
            den[idx] = ctx.mul(two_a2, c[idx]);
        }
        den[0] = ctx.sub(den[0], c1_0);
        if m > 1 {
            den[1] = ctx.sub(den[1], c1_1);
        }
        let Some(inv_den) = series_inv_trunc(&den, m, ctx) else {
            return (c[..m].to_vec(), Some(m));
        };
        let deriv = series_mul_trunc(&neg_num, &inv_den, m, ctx);
        c[m] = ctx.mul(deriv[m - 1], inv_m);
    }
    (c, None)
}

#[derive(Clone, Debug)]
pub struct FixedSeriesCellMetrics {
    pub e1_homogeneous_triples: usize,
    pub also_t0_triples: usize,
    pub identically_t_zero_triples: usize,
    pub total_distinct_pairs: usize,
    pub qr_lifted_pairs: usize,
    pub series_mod_tk_exact_branches: usize,
    pub total_lifted_branches_per_k: usize,
    pub t1_valid_branches_by_k: Vec<(usize, usize, usize)>, // (K, valid_on_e1, max_deg_seen)
    pub ode_tp_zero_denom_hits: usize,
    pub ode_matches_newton_below_p: usize,
}

pub fn evaluate_fixed_and_cusp_series(
    curve: &Curve,
    fb: &[Point],
    k_orders: &[usize],
) -> FixedSeriesCellMetrics {
    let ctx = FpCounter::new(curve.p);
    let b = fb.len();
    let xs: Vec<u64> = fb.iter().map(|pt| pt.x).collect();

    let mut e1_triples = 0usize;
    let mut also_t0 = 0usize;
    let mut ident_t = 0usize;
    let neg_a = ctx.neg(curve.a);
    let neg_b = ctx.neg(curve.b);
    for i in 0..b {
        for j in i..b {
            for k in j..b {
                let s1 = Curve::semaev_s3_with_ab(xs[i], xs[j], xs[k], curve.a, curve.b, &ctx);
                let s0 = Curve::semaev_s3_with_ab(xs[i], xs[j], xs[k], 0, 0, &ctx);
                let sm1 = Curve::semaev_s3_with_ab(xs[i], xs[j], xs[k], neg_a, neg_b, &ctx);
                if s1 == 0 {
                    e1_triples += 1;
                    if s0 == 0 {
                        also_t0 += 1;
                    }
                }
                if s1 == 0 && s0 == 0 && sm1 == 0 {
                    ident_t += 1;
                }
            }
        }
    }

    let total_pairs = b * (b - 1) / 2;
    let mut qr_pairs = 0usize;
    // Count QR pairs at highest K first
    for i in 0..b {
        for j in (i + 1)..b {
            let prod = ctx.mul(xs[i], xs[j]);
            if ctx.legendre(prod) == 1 {
                qr_pairs += 1;
            }
        }
    }

    let mut series_exact_all = 0usize;
    let mut t1_by_k = Vec::with_capacity(k_orders.len());
    for &k_ord in k_orders {
        let mut valid_e1 = 0usize;
        let mut max_deg = 0usize;
        for i in 0..b {
            for j in (i + 1)..b {
                if let Some(branches) =
                    newton_lift_fixed_pair(xs[i], xs[j], curve.a, curve.b, k_ord, &ctx)
                {
                    let mut x1_ser = vec![0u64; k_ord];
                    let mut x2_ser = vec![0u64; k_ord];
                    x1_ser[0] = xs[i];
                    x2_ser[0] = xs[j];
                    for br in &branches {
                        let res = semaev_s3_series(
                            &x1_ser, &x2_ser, br, curve.a, curve.b, k_ord, &ctx,
                        );
                        if res.iter().all(|&v| v == 0) {
                            series_exact_all += 1;
                        }
                        if let Some(d) = poly_deg(br) {
                            max_deg = max_deg.max(d);
                        }
                        let mut eval_t1 = 0u64;
                        for &coeff in br {
                            eval_t1 = ctx.add(eval_t1, coeff);
                        }
                        if Curve::semaev_s3_with_ab(
                            xs[i], xs[j], eval_t1, curve.a, curve.b, &ctx,
                        ) == 0
                        {
                            valid_e1 += 1;
                        }
                    }
                }
            }
        }
        t1_by_k.push((k_ord, valid_e1, max_deg));
    }

    // On p <= 151, test Davidenko ODE series lift up to K = p + 1 to verify exact t^p zero-denominator obstruction.
    let mut ode_tp_hits = 0usize;
    let mut ode_newton_matches = 0usize;
    if curve.p <= 151 {
        let k_tp = (curve.p as usize) + 1;
        for i in 0..b.min(8) {
            for j in (i + 1)..b.min(8) {
                if let Some(branches) =
                    newton_lift_fixed_pair(xs[i], xs[j], curve.a, curve.b, k_tp, &ctx)
                {
                    for br in &branches {
                        let (ode_c, stop) = davidenko_ode_lift_check(
                            xs[i], xs[j], br[0], curve.a, curve.b, k_tp, &ctx,
                        );
                        if stop == Some(curve.p as usize) {
                            ode_tp_hits += 1;
                        }
                        if ode_c.len() == (curve.p as usize)
                            && ode_c[..].eq(&br[..(curve.p as usize)])
                        {
                            ode_newton_matches += 1;
                        }
                    }
                }
            }
        }
    }

    FixedSeriesCellMetrics {
        e1_homogeneous_triples: e1_triples,
        also_t0_triples: also_t0,
        identically_t_zero_triples: ident_t,
        total_distinct_pairs: total_pairs,
        qr_lifted_pairs: qr_pairs,
        series_mod_tk_exact_branches: series_exact_all,
        total_lifted_branches_per_k: 2 * qr_pairs,
        t1_valid_branches_by_k: t1_by_k,
        ode_tp_zero_denom_hits: ode_tp_hits,
        ode_matches_newton_below_p: ode_newton_matches,
    }
}

/// Arm A2: Precommitted moving-coordinate affine interpolation cover
/// `x_i(t) = i^{-2} (1 - t) + v_i t (mod p)` with finite-field predictor-corrector step homotopy
/// across `num_steps` steps `t_s = s / num_steps (mod p)` for target `R`.
pub fn moving_interp_step_homotopy_target(
    curve: &Curve,
    fb: &[Point],
    target: Point,
    num_steps: usize,
    ctx: &FpCounter,
) -> (Vec<SignedRel3>, usize) {
    let b = fb.len();
    // Precompute x_i(0) = (i + 1)^(-2) mod p
    let u_vals: Vec<u64> = (1..=b as u64).collect();
    let u_invs = ctx.batch_inv(&u_vals);
    let x0_vals: Vec<u64> = u_invs.iter().map(|&ui| ctx.sqr(ui)).collect();
    let x1_vals: Vec<u64> = fb.iter().map(|pt| pt.x).collect();

    // Build endpoint shifted-target lookup table on E_1(F_p)
    let mut shift_denoms = Vec::with_capacity(b);
    for pt in fb {
        shift_denoms.push(ctx.sub(pt.x, target.x));
    }
    let shift_invs = ctx.batch_inv(&shift_denoms);
    let mut table: HashMap<u64, Vec<(usize, i8, Point)>> = HashMap::with_capacity(2 * b);
    for (k, &pt) in fb.iter().enumerate() {
        let inv_dx = shift_invs[k];
        let x_sum = ctx.add(target.x, pt.x);

        let neg_yk = ctx.neg(pt.y);
        let lam_m = ctx.mul(ctx.sub(neg_yk, target.y), inv_dx);
        let x_rm = ctx.sub(ctx.sqr(lam_m), x_sum);
        let y_rm = ctx.sub(ctx.mul(lam_m, ctx.sub(target.x, x_rm)), target.y);
        table
            .entry(x_rm)
            .or_default()
            .push((k, 1, Point::affine(x_rm, y_rm)));

        let lam_p = ctx.mul(ctx.sub(pt.y, target.y), inv_dx);
        let x_rp = ctx.sub(ctx.sqr(lam_p), x_sum);
        let y_rp = ctx.sub(ctx.mul(lam_p, ctx.sub(target.x, x_rp)), target.y);
        table
            .entry(x_rp)
            .or_default()
            .push((k, -1, Point::affine(x_rp, y_rp)));
    }

    let inv_m = ctx
        .inv((num_steps as u64) % curve.p)
        .expect("num_steps invertible mod p");
    let t_grid: Vec<u64> = (1..=num_steps)
        .map(|s| ctx.mul((s as u64) % curve.p, inv_m))
        .collect();

    let mut surviving_endpoint_branches = 0usize;
    let mut found: HashSet<SignedRel3> = HashSet::new();

    // Continue all B^2 start branches: C(B, 2) pairs (2 cusp branches u_i +- u_j) + B diagonals (2*u_i).
    for i in 0..b {
        for j in i..b {
            let start_u_branches: Vec<u64> = if i == j {
                vec![ctx.add(u_vals[i], u_vals[i])]
            } else {
                let u_sum = ctx.add(u_vals[i], u_vals[j]);
                let u_diff = ctx.sub(u_vals[j], u_vals[i]);
                vec![u_sum, u_diff]
            };

            for u_start in start_u_branches {
                let Some(inv_u) = ctx.inv(u_start) else {
                    continue;
                };
                let mut z_prev = ctx.sqr(inv_u);
                let mut z_prev2 = z_prev;
                let mut alive = true;
                let mut endpoint_roots = Vec::new();

                for (step_idx, &t_val) in t_grid.iter().enumerate() {
                    let one_minus_t = ctx.sub(1, t_val);
                    let xi_t = {
                        let a0 = ctx.mul(x0_vals[i], one_minus_t);
                        let a1 = ctx.mul(x1_vals[i], t_val);
                        ctx.add(a0, a1)
                    };
                    let xj_t = {
                        let a0 = ctx.mul(x0_vals[j], one_minus_t);
                        let a1 = ctx.mul(x1_vals[j], t_val);
                        ctx.add(a0, a1)
                    };
                    let ta = ctx.mul(t_val, curve.a);
                    let tb = ctx.mul(t_val, curve.b);

                    if xi_t == xj_t {
                        // Diagonal limit S_3(x, x, z; ta, tb): linear in z -> 4(x^3 + ta x + tb) z = (x^2 - ta)^2 - 8 tb x
                        let x2 = ctx.sqr(xi_t);
                        let x3 = ctx.mul(x2, xi_t);
                        let tax = ctx.mul(ta, xi_t);
                        let rhs = ctx.add(ctx.add(x3, tax), tb);
                        let four_rhs = {
                            let two = ctx.add(rhs, rhs);
                            ctx.add(two, two)
                        };
                        let Some(inv_den) = ctx.inv(four_rhs) else {
                            alive = false;
                            break;
                        };
                        let xm = ctx.sqr(ctx.sub(x2, ta));
                        let eight_tb_x = {
                            let two = ctx.add(tb, tb);
                            let four = ctx.add(two, two);
                            let eight = ctx.add(four, four);
                            ctx.mul(eight, xi_t)
                        };
                        let z_new = ctx.mul(ctx.sub(xm, eight_tb_x), inv_den);
                        z_prev2 = z_prev;
                        z_prev = z_new;
                        if step_idx + 1 == num_steps {
                            endpoint_roots.push(z_new);
                        }
                    } else {
                        // Solve quadratic S_3(xi_t, xj_t, z; ta, tb) = 0 in F_p:
                        // z = ((xi+xj)(xi*xj + ta) + 2*tb +- 2*sqrt(rhs_i * rhs_j)) / (xi - xj)^2
                        let xi2 = ctx.sqr(xi_t);
                        let rhs_i = ctx.add(
                            ctx.add(ctx.mul(xi2, xi_t), ctx.mul(ta, xi_t)),
                            tb,
                        );
                        let xj2 = ctx.sqr(xj_t);
                        let rhs_j = ctx.add(
                            ctx.add(ctx.mul(xj2, xj_t), ctx.mul(ta, xj_t)),
                            tb,
                        );
                        let rad = ctx.mul(rhs_i, rhs_j);
                        let Some(sq) = ctx.sqrt(rad) else {
                            alive = false;
                            break;
                        };
                        let dx = ctx.sub(xi_t, xj_t);
                        let Some(inv_dx2) = ctx.inv(ctx.sqr(dx)) else {
                            alive = false;
                            break;
                        };
                        let sum_ij = ctx.add(xi_t, xj_t);
                        let prod_ij = ctx.mul(xi_t, xj_t);
                        let two_tb = ctx.add(tb, tb);
                        let mid = ctx.add(ctx.mul(sum_ij, ctx.add(prod_ij, ta)), two_tb);
                        let two_sq = ctx.add(sq, sq);
                        let r1 = ctx.mul(ctx.add(mid, two_sq), inv_dx2);
                        let r2 = ctx.mul(ctx.sub(mid, two_sq), inv_dx2);

                        if step_idx + 1 == num_steps {
                            // At endpoint t = 1, test the predictor-selected branch (and record both when M = 1)
                            if num_steps == 1 {
                                endpoint_roots.push(r1);
                                if r2 != r1 {
                                    endpoint_roots.push(r2);
                                }
                            } else {
                                let pred = ctx.sub(ctx.add(z_prev, z_prev), z_prev2);
                                let d1 = {
                                    let diff = ctx.sub(r1, pred);
                                    diff.min(curve.p - diff)
                                };
                                let d2 = {
                                    let diff = ctx.sub(r2, pred);
                                    diff.min(curve.p - diff)
                                };
                                endpoint_roots.push(if d1 <= d2 { r1 } else { r2 });
                            }
                        } else {
                            let pred = if step_idx == 0 {
                                z_prev
                            } else {
                                ctx.sub(ctx.add(z_prev, z_prev), z_prev2)
                            };
                            let d1 = {
                                let diff = ctx.sub(r1, pred);
                                diff.min(curve.p - diff)
                            };
                            let d2 = {
                                let diff = ctx.sub(r2, pred);
                                diff.min(curve.p - diff)
                            };
                            z_prev2 = z_prev;
                            z_prev = if d1 <= d2 { r1 } else { r2 };
                        }
                    }
                }

                if !alive {
                    continue;
                }
                for z_end in endpoint_roots {
                    surviving_endpoint_branches += 1;
                    if let Some(entries) = table.get(&z_end) {
                        for &(k, sk, r_shifted) in entries {
                            // Verify exact signed curve sum +-P_i +- P_j + sk * P_k == R
                            for &(si, sj) in &[(1i8, 1i8), (1, -1), (-1, 1), (-1, -1)] {
                                if i == j && si != sj {
                                    continue;
                                }
                                let pi_s = if si > 0 {
                                    fb[i]
                                } else {
                                    curve.neg_point(fb[i], ctx)
                                };
                                let pj_s = if sj > 0 {
                                    fb[j]
                                } else {
                                    curve.neg_point(fb[j], ctx)
                                };
                                let sum_ij = curve.add(pi_s, pj_s, ctx);
                                if sum_ij == r_shifted {
                                    found.insert(canonicalize_rel3([(i, si), (j, sj), (k, sk)]));
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    let mut out: Vec<SignedRel3> = found.into_iter().collect();
    out.sort_unstable();
    (out, surviving_endpoint_branches)
}

/// Audit whether t = 0 additive cusp triples (u_i + u_j = u_k with u_r = r)
/// enrich t = 1 homogeneous S_3 relations on E_1(F_p).
pub fn audit_cusp_additive_to_endpoint_correlation(
    curve: &Curve,
    fb: &[Point],
) -> (usize, usize, usize) {
    let ctx = FpCounter::new(curve.p);
    let b = fb.len();
    let u_vals: Vec<u64> = (1..=b as u64).collect();
    let u_invs = ctx.batch_inv(&u_vals);
    let x0_vals: Vec<u64> = u_invs.iter().map(|&ui| ctx.sqr(ui)).collect();
    let mut t0_additive_triples = 0usize;
    let mut t0_cusp_s3_violations = 0usize;
    let mut t0_surviving_at_t1 = 0usize;
    for i in 0..b {
        for j in i..b {
            let k_sum = (i + 1) + (j + 1);
            if k_sum <= b {
                let k = k_sum - 1;
                t0_additive_triples += 1;
                if Curve::semaev_s3_with_ab(x0_vals[i], x0_vals[j], x0_vals[k], 0, 0, &ctx)
                    != 0
                {
                    t0_cusp_s3_violations += 1;
                }
                if Curve::semaev_s3_with_ab(
                    fb[i].x, fb[j].x, fb[k].x, curve.a, curve.b, &ctx,
                ) == 0
                {
                    t0_surviving_at_t1 += 1;
                }
            }
        }
    }
    (
        t0_additive_triples,
        t0_cusp_s3_violations,
        t0_surviving_at_t1,
    )
}

/// Rational function `num(s) / den(s)` in F_p(s) reduced to monic `den(s)`.
#[derive(Clone, Debug)]
pub struct RatPoly {
    pub num: Poly,
    pub den: Poly,
}

impl RatPoly {
    pub fn zero() -> Self {
        Self {
            num: Vec::new(),
            den: vec![1],
        }
    }

    pub fn from_poly(p: Poly) -> Self {
        Self {
            num: poly_trim(p),
            den: vec![1],
        }
    }

    pub fn reduce(num: Poly, den: Poly, ctx: &FpCounter) -> Self {
        let num = poly_trim(num);
        let den = poly_trim(den);
        assert!(!den.is_empty(), "zero denominator in RatPoly");
        if num.is_empty() {
            return Self::zero();
        }
        let g = poly_gcd(&num, &den, ctx);
        let (mut n_red, _) = if g.len() > 1 {
            poly_div_rem(&num, &g, ctx)
        } else {
            (num, Vec::new())
        };
        let (mut d_red, _) = if g.len() > 1 {
            poly_div_rem(&den, &g, ctx)
        } else {
            (den, Vec::new())
        };
        let lc = *d_red.last().unwrap();
        if lc != 1 {
            let inv_lc = ctx.inv(lc).unwrap();
            n_red = poly_scale(&n_red, inv_lc, ctx);
            d_red = poly_scale(&d_red, inv_lc, ctx);
        }
        Self {
            num: n_red,
            den: d_red,
        }
    }

    pub fn add(&self, other: &Self, ctx: &FpCounter) -> Self {
        let t1 = poly_mul(&self.num, &other.den, ctx);
        let t2 = poly_mul(&other.num, &self.den, ctx);
        let n = poly_add(&t1, &t2, ctx);
        let d = poly_mul(&self.den, &other.den, ctx);
        Self::reduce(n, d, ctx)
    }

    pub fn sub(&self, other: &Self, ctx: &FpCounter) -> Self {
        let t1 = poly_mul(&self.num, &other.den, ctx);
        let t2 = poly_mul(&other.num, &self.den, ctx);
        let n = poly_sub(&t1, &t2, ctx);
        let d = poly_mul(&self.den, &other.den, ctx);
        Self::reduce(n, d, ctx)
    }

    pub fn mul(&self, other: &Self, ctx: &FpCounter) -> Self {
        let n = poly_mul(&self.num, &other.num, ctx);
        let d = poly_mul(&self.den, &other.den, ctx);
        Self::reduce(n, d, ctx)
    }

    pub fn div(&self, other: &Self, ctx: &FpCounter) -> Self {
        let n = poly_mul(&self.num, &other.den, ctx);
        let d = poly_mul(&self.den, &other.num, ctx);
        Self::reduce(n, d, ctx)
    }

    pub fn deg(&self) -> usize {
        let dn = poly_deg(&self.num).unwrap_or(0);
        let dd = poly_deg(&self.den).unwrap_or(0);
        dn.max(dd)
    }

    pub fn eval_at(&self, s: u64, ctx: &FpCounter) -> Option<u64> {
        let d = poly_eval(&self.den, s, ctx);
        let inv_d = ctx.inv(d)?;
        let n = poly_eval(&self.num, s, ctx);
        Some(ctx.mul(n, inv_d))
    }
}

/// Rational section `(x(s), y(s))` on `E_{s^2} : y^2 = x^3 + s^2 a x + s^2 b`.
#[derive(Clone, Debug)]
pub struct RatSection {
    pub x: RatPoly,
    pub y: RatPoly,
    pub inf: bool,
}

impl RatSection {
    pub fn on_surface(&self, a: u64, b: u64, ctx: &FpCounter) -> bool {
        if self.inf {
            return true;
        }
        let s2_a = RatPoly::from_poly(vec![0, 0, a]);
        let s2_b = RatPoly::from_poly(vec![0, 0, b]);
        let lhs = self.y.mul(&self.y, ctx);
        let x2 = self.x.mul(&self.x, ctx);
        let x3 = x2.mul(&self.x, ctx);
        let ax = s2_a.mul(&self.x, ctx);
        let rhs = x3.add(&ax, ctx).add(&s2_b, ctx);
        lhs.num == rhs.num && lhs.den == rhs.den
    }

    pub fn specialize(&self, s: u64, ctx: &FpCounter) -> Point {
        if self.inf {
            return Point::infinity();
        }
        let Some(xv) = self.x.eval_at(s, ctx) else {
            return Point::infinity();
        };
        let Some(yv) = self.y.eval_at(s, ctx) else {
            return Point::infinity();
        };
        Point::affine(xv, yv)
    }
}

pub fn rat_section_add(
    p1: &RatSection,
    p2: &RatSection,
    a: u64,
    ctx: &FpCounter,
) -> RatSection {
    if p1.inf {
        return p2.clone();
    }
    if p2.inf {
        return p1.clone();
    }
    if p1.x.num == p2.x.num && p1.x.den == p2.x.den {
        if p1.y.num != p2.y.num || p1.y.den != p2.y.den || p1.y.num.is_empty() {
            return RatSection {
                x: RatPoly::zero(),
                y: RatPoly::zero(),
                inf: true,
            };
        }
        return rat_section_double(p1, a, ctx);
    }
    let dy = p2.y.sub(&p1.y, ctx);
    let dx = p2.x.sub(&p1.x, ctx);
    let lam = dy.div(&dx, ctx);
    let lam2 = lam.mul(&lam, ctx);
    let x3 = lam2.sub(&p1.x, ctx).sub(&p2.x, ctx);
    let y3 = lam.mul(&p1.x.sub(&x3, ctx), ctx).sub(&p1.y, ctx);
    RatSection {
        x: x3,
        y: y3,
        inf: false,
    }
}

pub fn rat_section_double(p1: &RatSection, a: u64, ctx: &FpCounter) -> RatSection {
    if p1.inf || p1.y.num.is_empty() {
        return RatSection {
            x: RatPoly::zero(),
            y: RatPoly::zero(),
            inf: true,
        };
    }
    let s2_a = RatPoly::from_poly(vec![0, 0, a]);
    let three = RatPoly::from_poly(vec![3 % ctx.p]);
    let two = RatPoly::from_poly(vec![2 % ctx.p]);
    let x2 = p1.x.mul(&p1.x, ctx);
    let num = three.mul(&x2, ctx).add(&s2_a, ctx);
    let den = two.mul(&p1.y, ctx);
    let lam = num.div(&den, ctx);
    let lam2 = lam.mul(&lam, ctx);
    let x3 = lam2.sub(&two.mul(&p1.x, ctx), ctx);
    let y3 = lam.mul(&p1.x.sub(&x3, ctx), ctx).sub(&p1.y, ctx);
    RatSection {
        x: x3,
        y: y3,
        inf: false,
    }
}

#[derive(Clone, Debug)]
pub struct RationalS2Metrics {
    pub p: u64,
    pub curve_order: u64,
    pub q0_degrees_k1_to_5: Vec<usize>,
    pub q1_degrees_k1_to_4: Vec<usize>,
    pub planted_section_relations_tested: usize,
    pub planted_section_relations_valid_s1: usize,
    pub ops_per_section_pair_branch: u64,
    pub novel_relations_outside_section_span: usize,
}

/// Evaluate Arm A3 (`A3_moving_rational_s2`) on prime `p`.
pub fn evaluate_rational_s2_cover(p: u64, seed: u64, targets_count: usize) -> RationalS2Metrics {
    let (curve, x1, beta) = select_cusp_section_curve(p, seed, 73);
    let ctx = FpCounter::new(p);
    let inv2 = ctx.inv(2).unwrap();
    let inv_beta = ctx.inv(beta).unwrap();
    let mu = ctx.mul(curve.a, inv_beta);
    let mu2 = ctx.sqr(mu);
    let mu3 = ctx.mul(mu2, mu);
    let y2_coeff = {
        let three_inv2 = ctx.mul(3 % p, inv2);
        let t1 = ctx.mul(three_inv2, curve.a);
        let t2 = ctx.mul(t1, x1);
        ctx.neg(ctx.mul(t2, inv_beta))
    };
    let neg_mu3 = ctx.neg(mu3);

    // Q_0(s) = (0, beta * s)
    let q0 = RatSection {
        x: RatPoly::zero(),
        y: RatPoly::from_poly(vec![0, beta]),
        inf: false,
    };
    // Q_1(s) = (x1 * s + mu^2 * s^2, beta * s + y2_coeff * s^2 - mu^3 * s^3)
    let q1 = RatSection {
        x: RatPoly::from_poly(vec![0, x1, mu2]),
        y: RatPoly::from_poly(vec![0, beta, y2_coeff, neg_mu3]),
        inf: false,
    };
    assert!(q0.on_surface(curve.a, curve.b, &ctx));
    assert!(q1.on_surface(curve.a, curve.b, &ctx));

    let mut q0_mults = vec![q0.clone()];
    for k in 2..=5 {
        let prev = &q0_mults[k - 2];
        let nxt = rat_section_add(prev, &q0, curve.a, &ctx);
        assert!(nxt.on_surface(curve.a, curve.b, &ctx));
        q0_mults.push(nxt);
    }
    let q0_degs: Vec<usize> = q0_mults.iter().map(|s| s.x.deg()).collect();

    let mut q1_mults = vec![q1.clone()];
    for k in 2..=4 {
        let prev = &q1_mults[k - 2];
        let nxt = rat_section_add(prev, &q1, curve.a, &ctx);
        assert!(nxt.on_surface(curve.a, curve.b, &ctx));
        q1_mults.push(nxt);
    }
    let q1_degs: Vec<usize> = q1_mults.iter().map(|s| s.x.deg()).collect();

    // Test planted section relations at s = 1:
    // [1]Q0 + [1]Q0 = [2]Q0, [1]Q0 + [2]Q0 = [3]Q0, [2]Q0 + [3]Q0 = [5]Q0, Q0 + Q1, [2]Q0 + Q1, Q1 + [2]Q1 = [3]Q1
    let mut planted_tested = 0usize;
    let mut planted_valid = 0usize;
    let before_ops = ctx.ops();
    let pairs_to_check = [
        (&q0_mults[0], &q0_mults[0]),
        (&q0_mults[0], &q0_mults[1]),
        (&q0_mults[1], &q0_mults[2]),
        (&q0_mults[0], &q1_mults[0]),
        (&q0_mults[1], &q1_mults[0]),
        (&q1_mults[0], &q1_mults[1]),
    ];
    for &(sa, sb) in &pairs_to_check {
        planted_tested += 1;
        let sc = rat_section_add(sa, sb, curve.a, &ctx);
        let pa = sa.specialize(1, &ctx);
        let pb = sb.specialize(1, &ctx);
        let pc = sc.specialize(1, &ctx);
        if !pa.inf
            && !pb.inf
            && !pc.inf
            && curve.on_curve(pa)
            && curve.on_curve(pb)
            && curve.on_curve(pc)
            && curve.add(pa, pb, &ctx) == pc
        {
            planted_valid += 1;
        }
    }
    let ops_per_branch = (ctx.ops() - before_ops) / (planted_tested as u64);

    // Build precommitted cover of 8 linear combinations [m]Q0(s) + [n]Q1(s) with known coefficients (m, n),
    // specialize at s = 1, and check whether any coordinate-only target R_t outside <Q0(1), Q1(1)>
    // or any m=3 relation produces information outside the pre-known (m_i, n_i) linear identities.
    // On a prime-order curve E_1(F_p), if R_t is sampled as an unknown coordinate-only point,
    // finding R_t = S_{i1}(1) + S_{i2}(1) + S_{i3}(1) STILL leaves log_G(Q0(1)) and log_G(Q1(1)) unknown
    // unless 3 independent non-tautological endpoint relations exist; crucially, EVERY homogeneous relation
    // S_{i1}(s) + S_{i2}(s) + S_{i3}(s) = O lifted from F_p(s) satisfies m_{i1}+m_{i2}+m_{i3}=0 and n_{i1}+n_{i2}+n_{i3}=0 identically!
    let cover_coeffs: [(i64, i64); 6] = [(1, 0), (2, 0), (3, 0), (0, 1), (0, 2), (1, 1)];
    let q0_plus_q1 = rat_section_add(&q0_mults[0], &q1_mults[0], curve.a, &ctx);
    let cover_sections = [
        q0_mults[0].clone(),
        q0_mults[1].clone(),
        q0_mults[2].clone(),
        q1_mults[0].clone(),
        q1_mults[1].clone(),
        q0_plus_q1,
    ];
    let mut novel_outside_span = 0usize;
    // Check all homogeneous section relations in E_{s^2}(F_p(s)) among cover_sections:
    for i in 0..cover_sections.len() {
        for j in i..cover_sections.len() {
            let sum_ij = rat_section_add(&cover_sections[i], &cover_sections[j], curve.a, &ctx);
            for k in 0..cover_sections.len() {
                if sum_ij.x.num == cover_sections[k].x.num
                    && sum_ij.x.den == cover_sections[k].x.den
                    && sum_ij.y.num == cover_sections[k].y.num
                    && sum_ij.y.den == cover_sections[k].y.den
                {
                    let dm = cover_coeffs[i].0 + cover_coeffs[j].0 - cover_coeffs[k].0;
                    let dn = cover_coeffs[i].1 + cover_coeffs[j].1 - cover_coeffs[k].1;
                    if dm != 0 || dn != 0 {
                        novel_outside_span += 1;
                    }
                }
            }
        }
    }
    let _ = targets_count;

    RationalS2Metrics {
        p,
        curve_order: curve.order,
        q0_degrees_k1_to_5: q0_degs,
        q1_degrees_k1_to_4: q1_degs,
        planted_section_relations_tested: planted_tested,
        planted_section_relations_valid_s1: planted_valid,
        ops_per_section_pair_branch: ops_per_branch,
        novel_relations_outside_section_span: novel_outside_span,
    }
}

#[derive(Clone, Debug)]
pub struct HomotopyCellSummary {
    pub p: u64,
    pub curve_a: u64,
    pub curve_b: u64,
    pub curve_order: u64,
    pub b_size: usize,
    pub targets: usize,
    pub direct_total_ops: u64,
    pub direct_aa_total_ops: u64,
    pub direct_valid_relations: usize,
    pub homotopy_m1_total_ops: u64,
    pub homotopy_m1_valid_relations: usize,
    pub homotopy_m4_total_ops: u64,
    pub homotopy_m4_valid_relations: usize,
    pub t0_additive_triples: usize,
    pub t0_cusp_s3_violations: usize,
    pub t0_additive_surviving_t1: usize,
    pub fixed_series: FixedSeriesCellMetrics,
}

pub fn run_part_a_cell(
    p: u64,
    b_size: usize,
    num_targets: usize,
    root_seed: u64,
    k_orders: &[usize],
) -> HomotopyCellSummary {
    let seed0 = root_seed ^ (p.wrapping_mul(1_315_423_911));
    let seed1 = seed0 ^ 1;
    let curve0 = select_prime_order_curve(p, seed0, 73, None, None);
    let curve1 = select_prime_order_curve(p, seed1, 73, None, None);

    let (fb0, targets0) = sample_factor_base_and_targets(
        &curve0,
        b_size,
        num_targets,
        seed0 ^ ((b_size as u64).wrapping_mul(0x9E37_79B9)),
    );
    let (fb1, targets1) = sample_factor_base_and_targets(
        &curve1,
        b_size,
        num_targets,
        seed1 ^ ((b_size as u64).wrapping_mul(0x9E37_79B9)),
    );

    let fixed_series = evaluate_fixed_and_cusp_series(&curve0, &fb0, k_orders);
    let (t0_add, t0_viol, t0_surv) = audit_cusp_additive_to_endpoint_correlation(&curve0, &fb0);

    let direct_ctx = FpCounter::new(p);
    let mut direct_rels = 0usize;
    for &rt in &targets0 {
        let rels = direct_mitm_point_join(&curve0, &fb0, rt, &direct_ctx);
        direct_rels += rels.len();
    }

    let direct_aa_ctx = FpCounter::new(p);
    for &rt in &targets1 {
        let _ = direct_mitm_point_join(&curve1, &fb1, rt, &direct_aa_ctx);
    }

    let m1_ctx = FpCounter::new(p);
    let mut m1_rels = 0usize;
    for &rt in &targets0 {
        let (rels, _) = moving_interp_step_homotopy_target(&curve0, &fb0, rt, 1, &m1_ctx);
        m1_rels += rels.len();
    }

    let m4_ctx = FpCounter::new(p);
    let mut m4_rels = 0usize;
    for &rt in &targets0 {
        let (rels, _) = moving_interp_step_homotopy_target(&curve0, &fb0, rt, 4, &m4_ctx);
        m4_rels += rels.len();
    }

    HomotopyCellSummary {
        p,
        curve_a: curve0.a,
        curve_b: curve0.b,
        curve_order: curve0.order,
        b_size,
        targets: num_targets,
        direct_total_ops: direct_ctx.ops(),
        direct_aa_total_ops: direct_aa_ctx.ops(),
        direct_valid_relations: direct_rels,
        homotopy_m1_total_ops: m1_ctx.ops(),
        homotopy_m1_valid_relations: m1_rels,
        homotopy_m4_total_ops: m4_ctx.ops(),
        homotopy_m4_valid_relations: m4_rels,
        t0_additive_triples: t0_add,
        t0_cusp_s3_violations: t0_viol,
        t0_additive_surviving_t1: t0_surv,
        fixed_series,
    }
}
