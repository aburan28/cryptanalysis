#![forbid(unsafe_code)]

use crate::curve::{Curve, Point};
use crate::field::{FieldCtx, FieldOps, SplitMix64};
use crate::poly::{
    deg, lagrange_interpolate, poly_add, poly_div_rem, poly_eval, poly_mul, poly_neg,
    poly_pow_mod, poly_pseudogcd, poly_roots_fp, poly_scale, poly_sub, trim, Poly,
};

#[derive(Clone, Debug)]
pub struct SplitGraphBase {
    pub h: Poly,
    pub points: Vec<(u64, u64)>,
    pub attempts: u64,
    pub setup_ops: FieldOps,
}

/// Deterministically construct a degree-d split-graph polynomial h(T) such that
/// h(T)^2 - (T^3 + a*T + b) splits into 2d distinct F_p-roots x_i with h(x_i) != 0.
pub fn build_split_graph_base(
    curve: &Curve,
    d: usize,
    seed: u64,
) -> SplitGraphBase {
    let mut ctx = FieldCtx::new(curve.p);
    let mut rng = SplitMix64::new(seed);
    let f_poly = vec![curve.b, curve.a, 0, 1];
    let mut attempts = 0u64;

    loop {
        attempts += 1;
        // Sample d+1 distinct affine points on E(F_p) with distinct x-coords and y != 0.
        let mut interp_pts: Vec<(u64, u64)> = Vec::with_capacity(d + 1);
        while interp_pts.len() < d + 1 {
            let x = rng.next_range(curve.p);
            if interp_pts.iter().any(|&(px, _)| px == x) {
                continue;
            }
            let rhs = curve.eval_rhs(&mut ctx, x);
            if rhs == 0 {
                continue;
            }
            if let Some(r) = ctx.sqrt(rhs) {
                let y = if rng.next_u64() & 1 == 0 {
                    r
                } else {
                    ctx.neg(r)
                };
                interp_pts.push((x, y));
            }
        }
        let h = lagrange_interpolate(&mut ctx, &interp_pts);
        if deg(&h) != d as isize {
            continue;
        }
        // Compute H(T) = h(T)^2 - f(T) of degree 2d.
        let h2 = poly_mul(&mut ctx, &h, &h);
        let big_h = poly_sub(&mut ctx, &h2, &f_poly);
        if deg(&big_h) != (2 * d) as isize {
            continue;
        }
        // Divide out prod_{i=0..d} (T - x_i) to get cofactor of degree d - 1.
        let mut known_fac = vec![1u64];
        for &(xi, _) in &interp_pts {
            let neg_xi = ctx.neg(xi);
            known_fac = poly_mul(&mut ctx, &known_fac, &[neg_xi, 1]);
        }
        let (cofactor, rem) = poly_div_rem(&mut ctx, &big_h, &known_fac);
        if !rem.is_empty() || deg(&cofactor) != (d as isize - 1) {
            continue;
        }
        // Check if cofactor splits completely into d-1 distinct F_p-roots disjoint from interp_pts.
        let xp = poly_pow_mod(&mut ctx, &[0, 1], curve.p, &cofactor);
        let xp_m_x = poly_sub(&mut ctx, &xp, &[0, 1]);
        let g = poly_pseudogcd(&mut ctx, &cofactor, &xp_m_x);
        if deg(&g) != (d as isize - 1) {
            continue;
        }
        let mut extra_roots = poly_roots_fp(&mut ctx, &g);
        if extra_roots.len() != d - 1 {
            continue;
        }
        let mut all_x: Vec<u64> = interp_pts.iter().map(|&(x, _)| x).collect();
        all_x.append(&mut extra_roots);
        all_x.sort_unstable();
        all_x.dedup();
        if all_x.len() != 2 * d {
            continue;
        }
        let mut points = Vec::with_capacity(2 * d);
        let mut ok = true;
        for &x in &all_x {
            let y = poly_eval(&mut ctx, &h, x);
            if y == 0 || !curve.is_on_curve(&mut ctx, Some((x, y))) {
                ok = false;
                break;
            }
            points.push((x, y));
        }
        if ok {
            let setup_ops = ctx.snapshot();
            return SplitGraphBase {
                h,
                points,
                attempts,
                setup_ops,
            };
        }
    }
}

/// Signed factor-base term: (sign in {+1, -1}, index in 0..B).
pub type SignedTerm = (i8, usize);

/// Exact algebraic m = 2 oracle (`qq-horner-pseudogcd`) over a split-graph basis `h(T)`.
/// Finds all unordered pairs {(s1, i1), (s2, i2)} with s1*P_{i1} + s2*P_{i2} == R.
pub fn qq_horner_pseudogcd_m2(
    ctx: &mut FieldCtx,
    curve: &Curve,
    h: &[u64],
    fb: &[(u64, u64)],
    target_r: (u64, u64),
) -> Vec<[SignedTerm; 2]> {
    let (r, s) = target_r;
    // u(m) = m^2 - r
    let neg_r = ctx.neg(r);
    let u_poly = vec![neg_r, 0, 1];
    // v(m) = r*m^2 + 2*s*m + (r^2 + a)
    let r2 = ctx.sq(r);
    let v0 = ctx.add(r2, curve.a);
    let two_s = ctx.add(s, s);
    let mut v_poly = vec![v0, two_s, r];
    trim(&mut v_poly);

    // Horner division of h(T) mod (T^2 - u(m)*T + v(m)):
    // h(T) == A_h(m)*T + B_h(m) mod Q_m(T).
    let d = h.len() - 1;
    let mut a_h: Poly = Vec::new();
    let mut b_h: Poly = vec![h[d]];
    trim(&mut b_h);
    for k in (0..d).rev() {
        let au = poly_mul(ctx, &a_h, &u_poly);
        let new_a = poly_add(ctx, &au, &b_h);
        let av = poly_mul(ctx, &a_h, &v_poly);
        let hk_poly = if h[k] == 0 { Vec::new() } else { vec![h[k]] };
        let new_b = poly_sub(ctx, &hk_poly, &av);
        a_h = new_a;
        b_h = new_b;
    }

    // Delta(m) = u(m)^2 - 4*v(m)
    let u2 = poly_mul(ctx, &u_poly, &u_poly);
    let four_v = poly_scale(ctx, &v_poly, 4 % ctx.p);
    let delta = poly_sub(ctx, &u2, &four_v);

    let m_poly = vec![0u64, 1];
    let mr_plus_s = {
        let mut p = vec![s, r];
        trim(&mut p);
        p
    };

    let mut candidate_slopes: Vec<u64> = Vec::new();

    // 1. Same-sign branches (eps, eps) for eps in {+1, -1}
    for eps in [1i8, -1i8] {
        let eps_a = if eps == 1 {
            a_h.clone()
        } else {
            poly_neg(ctx, &a_h)
        };
        let eps_b = if eps == 1 {
            b_h.clone()
        } else {
            poly_neg(ctx, &b_h)
        };
        let c_eps = poly_sub(ctx, &eps_a, &m_poly);
        let d_eps = poly_add(ctx, &eps_b, &mr_plus_s);

        // Distinct roots: gcd(C_eps, D_eps)
        let g_dist = poly_pseudogcd(ctx, &c_eps, &d_eps);
        if deg(&g_dist) >= 1 {
            candidate_slopes.extend(poly_roots_fp(ctx, &g_dist));
        }

        // Tangent doubling roots (x = z): gcd(Delta, C_eps * u + 2 * D_eps)
        let cu = poly_mul(ctx, &c_eps, &u_poly);
        let two_d = poly_add(ctx, &d_eps, &d_eps);
        let tan_poly = poly_add(ctx, &cu, &two_d);
        let g_tan = poly_pseudogcd(ctx, &delta, &tan_poly);
        if deg(&g_tan) >= 1 {
            candidate_slopes.extend(poly_roots_fp(ctx, &g_tan));
        }
    }

    // 2. Opposite-sign branches (+1, -1) / (-1, +1):
    // R1 = A_h * u + 2 * B_h
    // R2 = m^3 - 3*r*m - 2*s
    let ah_u = poly_mul(ctx, &a_h, &u_poly);
    let two_bh = poly_add(ctx, &b_h, &b_h);
    let r1 = poly_add(ctx, &ah_u, &two_bh);

    let three_r = ctx.mul(3 % ctx.p, r);
    let neg_3r = ctx.neg(three_r);
    let neg_2s = ctx.neg(two_s);
    let mut r2 = vec![neg_2s, neg_3r, 0, 1];
    trim(&mut r2);

    let ah_r1 = poly_mul(ctx, &a_h, &r1);
    let m_r2 = poly_mul(ctx, &m_poly, &r2);
    let eq1 = poly_sub(ctx, &ah_r1, &m_r2);

    let r1_sq = poly_mul(ctx, &r1, &r1);
    let m2_delta = poly_mul(ctx, &[0, 0, 1], &delta);
    let eq2 = poly_sub(ctx, &r1_sq, &m2_delta);

    let g12 = poly_pseudogcd(ctx, &eq1, &eq2);
    if deg(&g12) >= 1 {
        let r2_sq = poly_mul(ctx, &r2, &r2);
        let ah_sq = poly_mul(ctx, &a_h, &a_h);
        let ah2_delta = poly_mul(ctx, &ah_sq, &delta);
        let eq3 = poly_sub(ctx, &r2_sq, &ah2_delta);
        let g123 = poly_pseudogcd(ctx, &g12, &eq3);
        if deg(&g123) >= 1 {
            candidate_slopes.extend(poly_roots_fp(ctx, &g123));
        }
    }

    if candidate_slopes.is_empty() {
        return Vec::new();
    }
    candidate_slopes.sort_unstable();
    candidate_slopes.dedup();

    // Recover (x1, y1), (x2, y2) for each candidate slope m.
    let mut sols: Vec<[SignedTerm; 2]> = Vec::new();
    let inv2 = ctx.inv(2).expect("p > 2");
    for m in candidate_slopes {
        let u_val = poly_eval(ctx, &u_poly, m);
        let d_val = poly_eval(ctx, &delta, m);
        let Some(sd) = ctx.sqrt(d_val) else {
            continue;
        };
        let s1 = ctx.add(u_val, sd);
        let s2 = ctx.sub(u_val, sd);
        let x1 = ctx.mul(s1, inv2);
        let x2 = ctx.mul(s2, inv2);
        let y1 = {
            let dx = ctx.sub(x1, r);
            let mdx = ctx.mul(m, dx);
            ctx.sub(mdx, s)
        };
        let y2 = {
            let dx = ctx.sub(x2, r);
            let mdx = ctx.mul(m, dx);
            ctx.sub(mdx, s)
        };
        if let (Some(t1), Some(t2)) = (match_fb(ctx.p, fb, x1, y1), match_fb(ctx.p, fb, x2, y2)) {
            // Remember line passes through Q1, Q2, -R => Q1 + Q2 = R.
            let mut pair = [t1, t2];
            if pair[0] > pair[1] {
                pair.swap(0, 1);
            }
            if !sols.contains(&pair) {
                sols.push(pair);
            }
        }
    }
    sols.sort_unstable();
    sols
}

fn match_fb(p: u64, fb: &[(u64, u64)], x: u64, y: u64) -> Option<SignedTerm> {
    let idx = fb.binary_search_by_key(&x, |&(px, _)| px).ok()?;
    let (_, py) = fb[idx];
    if y == py {
        Some((1, idx))
    } else if y == (p - py) % p {
        Some((-1, idx))
    } else {
        None
    }
}

#[derive(Clone, Copy, Debug)]
pub struct PairShift {
    pub terms: [SignedTerm; 2],
    pub point: (u64, u64),
}

/// Build all nonzero unordered pair shifts U = s1*P_i + s2*P_j (i <= j, excluding P_i - P_i = O).
pub fn build_pair_shifts(
    ctx: &mut FieldCtx,
    curve: &Curve,
    fb: &[(u64, u64)],
) -> Vec<PairShift> {
    let b = fb.len();
    let mut shifts = Vec::with_capacity(2 * b * b);
    for i in 0..b {
        for s1 in [1i8, -1i8] {
            let p1 = if s1 == 1 {
                Some(fb[i])
            } else {
                curve.neg(ctx, Some(fb[i]))
            };
            for (j, &fb_j) in fb.iter().enumerate().skip(i) {
                let s2_list: &[i8] = if i == j { &[s1] } else { &[1, -1] };
                for &s2 in s2_list {
                    let p2 = if s2 == 1 {
                        Some(fb_j)
                    } else {
                        curve.neg(ctx, Some(fb_j))
                    };
                    if let Some(pt) = curve.add(ctx, p1, p2) {
                        shifts.push(PairShift {
                            terms: [(s1, i), (s2, j)],
                            point: pt,
                        });
                    }
                }
            }
        }
    }
    shifts
}

#[derive(Clone, Debug)]
pub struct DecompWitness {
    pub shift_t: u64,
    pub query_ops: FieldOps,
    pub verify_ops: FieldOps,
    pub verified: bool,
}

pub fn verify_m4_witness(
    ctx: &mut FieldCtx,
    curve: &Curve,
    fb: &[(u64, u64)],
    g: (u64, u64),
    target_q: (u64, u64),
    shift_t: u64,
    terms: &[SignedTerm; 4],
) -> bool {
    let mut sum: Point = None;
    for &(sign, idx) in terms {
        let pt = if sign == 1 {
            Some(fb[idx])
        } else {
            curve.neg(ctx, Some(fb[idx]))
        };
        sum = curve.add(ctx, sum, pt);
    }
    let tg = curve.scalar_mul(ctx, Some(g), shift_t);
    let rhs = curve.add(ctx, Some(target_q), tg);
    sum == rhs
}

/// Family 1 (Structural algebraic): pair-shift m = 4 `qq-horner-pseudogcd`.
#[allow(clippy::too_many_arguments)]
pub fn family1_decompose_m4(
    ctx: &mut FieldCtx,
    curve: &Curve,
    h: &[u64],
    fb: &[(u64, u64)],
    pair_shifts: &[PairShift],
    g: (u64, u64),
    target_q: (u64, u64),
    max_trials: u64,
) -> Option<DecompWitness> {
    let before_q = ctx.snapshot();
    let mut r_t = Some(target_q);
    for t in 0..max_trials {
        if let Some(rt_pt) = r_t {
            for ps in pair_shifts {
                let r_prime = curve.sub(ctx, Some(rt_pt), Some(ps.point));
                let Some(rp_pt) = r_prime else {
                    continue;
                };
                if rp_pt.1 == 0 {
                    continue;
                }
                let hits = qq_horner_pseudogcd_m2(ctx, curve, h, fb, rp_pt);
                if let Some(hit) = hits.first() {
                    let query_ops = ctx.snapshot().delta_since(before_q);
                    let terms = [hit[0], hit[1], ps.terms[0], ps.terms[1]];
                    let before_v = ctx.snapshot();
                    let verified =
                        verify_m4_witness(ctx, curve, fb, g, target_q, t, &terms);
                    let verify_ops = ctx.snapshot().delta_since(before_v);
                    return Some(DecompWitness {
                        shift_t: t,
                        query_ops,
                        verify_ops,
                        verified,
                    });
                }
            }
        }
        r_t = curve.add(ctx, r_t, Some(g));
    }
    None
}
