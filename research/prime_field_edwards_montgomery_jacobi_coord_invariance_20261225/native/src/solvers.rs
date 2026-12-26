#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::time::Instant;

use crate::curves::{EdCurve, EdExt, EdPt, HessCurve, HessPt, MontCurve, MontPt, SwCurve, SwProj, SwPt};
use crate::field::{
    FieldCounter, SplitMix64, fp_add, fp_batch_inv_c, fp_inv, fp_mul, fp_mul_c, fp_neg, fp_sqr_c,
    fp_sub,
};

// ============================================================================
// 1. Exact Semaev S_3 Polynomials & Hessian Collinearity
// ============================================================================

/// Short Weierstrass S_3^W(x1, x2, x3): bi-degree (2, 2, 2), total degree 4.
pub fn s3_weierstrass(c: &SwCurve, x1: u64, x2: u64, x3: u64) -> u64 {
    let p = c.p;
    let d12 = fp_sub(x1, x2, p);
    let d12_sq = fp_mul(d12, d12, p);
    let t2 = fp_mul(d12_sq, fp_mul(x3, x3, p), p);

    let s12 = fp_add(x1, x2, p);
    let p12 = fp_mul(x1, x2, p);
    let mid_inner = fp_add(
        fp_mul(s12, fp_add(p12, c.a, p), p),
        fp_add(c.b, c.b, p),
        p,
    );
    let t1 = fp_mul(fp_add(mid_inner, mid_inner, p), x3, p);

    let pa = fp_sub(p12, c.a, p);
    let t0 = fp_sub(
        fp_mul(pa, pa, p),
        fp_mul(fp_mul(4, c.b, p), s12, p),
        p,
    );
    fp_add(fp_sub(t2, t1, p), t0, p)
}

/// Montgomery S_3^M(u1, u2, u3) for v^2 = u^3 + A u^2 + u: bi-degree (2, 2, 2), total degree 4.
pub fn s3_montgomery(c: &MontCurve, u1: u64, u2: u64, u3: u64) -> u64 {
    let p = c.p;
    let d12 = fp_sub(u1, u2, p);
    let t2 = fp_mul(fp_mul(d12, d12, p), fp_mul(u3, u3, p), p);

    let s12 = fp_add(u1, u2, p);
    let p12 = fp_mul(u1, u2, p);
    let mid_inner = fp_add(
        fp_mul(s12, fp_add(p12, 1, p), p),
        fp_mul(fp_add(c.big_a, c.big_a, p), p12, p),
        p,
    );
    let t1 = fp_mul(fp_add(mid_inner, mid_inner, p), u3, p);

    let pm1 = fp_sub(p12, 1, p);
    let t0 = fp_mul(pm1, pm1, p);
    fp_add(fp_sub(t2, t1, p), t0, p)
}

/// Twisted Edwards y-coordinate `S_3^{E, y}(y1, y2, y3)`:
/// `d (y1^2 y2^2 y3^2 - (y1^2 y2^2 + y1^2 y3^2 + y2^2 y3^2)) + a (y1^2 + y2^2 + y3^2 - 1) - 8 y1 y2 y3`.
///
/// Satisfies `(1-y1)^2 (1-y2)^2 (1-y3)^2 S_3^M(u1, u2, u3) == 4 S_3^{E,y}(y1, y2, y3)`.
/// Exact bi-degree (2, 2, 2) and total degree 6 (leading coefficient `d != 0`).
pub fn s3_edwards_y(c: &EdCurve, y1: u64, y2: u64, y3: u64) -> u64 {
    let p = c.p;
    let y1_2 = fp_mul(y1, y1, p);
    let y2_2 = fp_mul(y2, y2, p);
    let y3_2 = fp_mul(y3, y3, p);
    let y12_2 = fp_mul(y1_2, y2_2, p);
    let y13_2 = fp_mul(y1_2, y3_2, p);
    let y23_2 = fp_mul(y2_2, y3_2, p);
    let y123_2 = fp_mul(y12_2, y3_2, p);

    let sum_pair_sq = fp_add(fp_add(y12_2, y13_2, p), y23_2, p);
    let d_term = fp_mul(c.d, fp_sub(y123_2, sum_pair_sq, p), p);

    let sum_sq = fp_add(fp_add(y1_2, y2_2, p), y3_2, p);
    let a_term = fp_mul(c.a, fp_sub(sum_sq, 1, p), p);

    let two_ad = fp_add(fp_sub(c.a, c.d, p), fp_sub(c.a, c.d, p), p);
    let cross = fp_mul(two_ad, fp_mul(fp_mul(y1, y2, p), y3, p), p);
    fp_sub(fp_add(d_term, a_term, p), cross, p)
}

/// Hessian 3-point collinearity determinant `det([X_i, Y_i, Z_i]) mod p`.
pub fn hessian_collinear_det(p: u64, p1: HessPt, p2: HessPt, p3: HessPt) -> u64 {
    let m1 = fp_sub(fp_mul(p2.y, p3.z, p), fp_mul(p2.z, p3.y, p), p);
    let m2 = fp_sub(fp_mul(p2.x, p3.z, p), fp_mul(p2.z, p3.x, p), p);
    let m3 = fp_sub(fp_mul(p2.x, p3.y, p), fp_mul(p2.y, p3.x, p), p);
    let t1 = fp_mul(p1.x, m1, p);
    let t2 = fp_mul(p1.y, m2, p);
    let t3 = fp_mul(p1.z, m3, p);
    fp_add(fp_sub(t1, t2, p), t3, p)
}

/// Evaluate cubic discriminant of `y^3 - 3 D x y + (x^3 + 1) = 0` over F_p.
/// Nonzero discriminant certifies 3 distinct geometric roots over F_p_bar (cubic fiber).
pub fn hessian_cubic_fiber_disc(c: &HessCurve, x: u64) -> u64 {
    let p = c.p;
    let d3 = fp_mul(fp_mul(c.big_d, c.big_d, p), c.big_d, p);
    let x3 = fp_mul(fp_mul(x, x, p), x, p);
    let t1 = fp_mul(4, fp_mul(d3, x3, p), p);
    let xp1 = fp_add(x3, 1, p);
    let t2 = fp_mul(xp1, xp1, p);
    fp_mul(27 % p, fp_sub(t1, t2, p), p)
}

// ============================================================================
// 2. Unified Native Curve Model Abstraction for Live ECDLP Solvers
// ============================================================================

#[derive(Clone, Debug)]
pub struct EcdlpSolveResult {
    pub k_recovered: u64,
    pub verified: bool,
    pub group_ops: u64,
    pub fmul: u64,
    pub wall_ns: u64,
    pub extra_metric: u64, // restarts for rho; core_cols for IC
    pub extra_metric2: u64, // dp_hits for rho; wiedemann_matvecs for IC
    pub s3_checked: u64,
    pub s3_passed: u64,
}

#[inline]
fn mix_hash(x: u64) -> usize {
    let mut z = x.wrapping_mul(0x9e37_79b9_7f4a_7c15);
    z ^= z >> 30;
    z = z.wrapping_mul(0xbf58_476d_1ce4_e5b9);
    (z ^ (z >> 27)) as usize
}

fn dp_mask_for_r(r: u64) -> u64 {
    let rbits = 64 - r.leading_zeros();
    let dp_bits = (rbits / 2).saturating_sub(4).clamp(1, 5);
    (1u64 << dp_bits) - 1
}

fn mod_r_add(a: u64, b: u64, r: u64) -> u64 {
    let s = a as u128 + b as u128;
    let r128 = r as u128;
    if s >= r128 { (s - r128) as u64 } else { s as u64 }
}

fn mod_r_sub(a: u64, b: u64, r: u64) -> u64 {
    if a >= b { a - b } else { r - (b - a) }
}

fn mod_r_neg(a: u64, r: u64) -> u64 {
    if a == 0 { 0 } else { r - a }
}

fn check_collision(
    a1: u64,
    b1: u64,
    a2: u64,
    b2: u64,
    r: u64,
    verify: &dyn Fn(u64) -> bool,
) -> Option<u64> {
    let db = mod_r_sub(b2, b1, r);
    if db == 0 {
        return None;
    }
    let da = mod_r_sub(a1, a2, r);
    let k = fp_mul(da, fp_inv(db, r), r);
    if verify(k) {
        Some(k)
    } else {
        // Also check sign-flipped relation (a1 + a2) + (b1 + b2) k = 0 mod r
        let sb = mod_r_add(b1, b2, r);
        if sb != 0 {
            let sa = mod_r_neg(mod_r_add(a1, a2, r), r);
            let k2 = fp_mul(sa, fp_inv(sb, r), r);
            if verify(k2) {
                return Some(k2);
            }
        }
        None
    }
}

/// Matched `<-1>`-negation Pollard rho (`W = 16` walk table, 16-lane Montgomery-batched walks)
/// executed natively in **Short Weierstrass projective coordinates**.
pub fn rho_weierstrass(sw: &SwCurve, g: SwPt, q: SwPt, r: u64, seed: u64) -> EcdlpSolveResult {
    const W: usize = 16;
    let t0 = Instant::now();
    let p = sw.p;
    let mut fc = FieldCounter::default();
    let mut rng = SplitMix64::new(seed);
    let dp_mask = dp_mask_for_r(r);
    let max_trail = ((r as f64).sqrt() * 2.5).ceil() as u64 + 64;

    let verify = |k: u64| -> bool {
        let mut dummy = FieldCounter::default();
        sw.scalar_mul_jac(k, g, &mut dummy) == q
    };

    // Build W=16 adding-walk table M_j = u_j G + v_j Q
    let mut u_tab = [0u64; W];
    let mut v_tab = [0u64; W];
    let mut m_tab = [SwProj { x: 0, y: 1, z: 0 }; W];
    for j in 0..W {
        u_tab[j] = 1 + rng.gen_range(r - 1);
        v_tab[j] = 1 + rng.gen_range(r - 1);
        let mut d = FieldCounter::default();
        let pt = sw.add(sw.scalar_mul_jac(u_tab[j], g, &mut d), sw.scalar_mul_jac(v_tab[j], q, &mut d));
        m_tab[j] = sw.to_proj(pt);
    }

    let mut lanes_pt = [SwPt::Inf; W];
    let mut lanes_a = [0u64; W];
    let mut lanes_b = [0u64; W];
    let mut lanes_steps = [0u64; W];
    let mut prev2 = [u64::MAX; W];
    let mut prev1 = [u64::MAX; W];
    let init_lane = |idx: usize,
                     rng: &mut SplitMix64,
                     pts: &mut [SwPt; W],
                     la: &mut [u64; W],
                     lb: &mut [u64; W],
                     ls: &mut [u64; W],
                     p1: &mut [u64; W],
                     p2: &mut [u64; W]| {
        let a = 1 + rng.gen_range(r - 1);
        let b = 1 + rng.gen_range(r - 1);
        let mut d = FieldCounter::default();
        let pt = sw.add(sw.scalar_mul_jac(a, g, &mut d), sw.scalar_mul_jac(b, q, &mut d));
        pts[idx] = match pt {
            SwPt::Inf => SwPt::Inf,
            SwPt::Aff(x, y) => {
                if y > p - y {
                    la[idx] = mod_r_neg(a, r);
                    lb[idx] = mod_r_neg(b, r);
                    SwPt::Aff(x, p - y)
                } else {
                    la[idx] = a;
                    lb[idx] = b;
                    SwPt::Aff(x, y)
                }
            }
        };
        ls[idx] = 0;
        p1[idx] = u64::MAX;
        p2[idx] = u64::MAX;
    };
    for i in 0..W {
        init_lane(i, &mut rng, &mut lanes_pt, &mut lanes_a, &mut lanes_b, &mut lanes_steps, &mut prev1, &mut prev2);
    }

    let mut dp_table: HashMap<u64, (u64, u64)> = HashMap::new();
    let mut group_ops = 0u64;
    let mut restarts = 0u64;
    let mut dp_hits = 0u64;

    loop {
        // One parallel step across all W=16 lanes in Short Weierstrass projective coords
        let mut next_proj = [SwProj { x: 0, y: 1, z: 0 }; W];
        let mut zs = [0u64; W];
        for i in 0..W {
            let key = match lanes_pt[i] {
                SwPt::Inf => 0,
                SwPt::Aff(x, _) => x,
            };
            let j = mix_hash(key) & (W - 1);
            next_proj[i] = sw.add_proj_c(sw.to_proj(lanes_pt[i]), m_tab[j], &mut fc);
            zs[i] = next_proj[i].z;
            lanes_a[i] = mod_r_add(lanes_a[i], u_tab[j], r);
            lanes_b[i] = mod_r_add(lanes_b[i], v_tab[j], r);
            lanes_steps[i] += 1;
            group_ops += 1;
        }
        let inv_zs = fp_batch_inv_c(&zs, p, &mut fc);
        for i in 0..W {
            if next_proj[i].z == 0 {
                restarts += 1;
                init_lane(i, &mut rng, &mut lanes_pt, &mut lanes_a, &mut lanes_b, &mut lanes_steps, &mut prev1, &mut prev2);
                continue;
            }
            let x = fp_mul_c(next_proj[i].x, inv_zs[i], p, &mut fc);
            let mut y = fp_mul_c(next_proj[i].y, inv_zs[i], p, &mut fc);
            // <-1> negation canonicalization
            if y > p - y {
                y = p - y;
                lanes_a[i] = mod_r_neg(lanes_a[i], r);
                lanes_b[i] = mod_r_neg(lanes_b[i], r);
            }
            lanes_pt[i] = SwPt::Aff(x, y);
            if x == prev2[i] || lanes_steps[i] > max_trail {
                restarts += 1;
                init_lane(i, &mut rng, &mut lanes_pt, &mut lanes_a, &mut lanes_b, &mut lanes_steps, &mut prev1, &mut prev2);
                continue;
            }
            prev2[i] = prev1[i];
            prev1[i] = x;

            if (mix_hash(x) as u64) & dp_mask == 0 {
                dp_hits += 1;
                if let Some(&(oa, ob)) = dp_table.get(&x) {
                    if let Some(k) = check_collision(lanes_a[i], lanes_b[i], oa, ob, r, &verify) {
                        return EcdlpSolveResult {
                            k_recovered: k,
                            verified: true,
                            group_ops,
                            fmul: fc.total_fmul(),
                            wall_ns: t0.elapsed().as_nanos() as u64,
                            extra_metric: restarts,
                            extra_metric2: dp_hits,
                            s3_checked: 0,
                            s3_passed: 0,
                        };
                    }
                    restarts += 1;
                    init_lane(i, &mut rng, &mut lanes_pt, &mut lanes_a, &mut lanes_b, &mut lanes_steps, &mut prev1, &mut prev2);
                } else {
                    dp_table.insert(x, (lanes_a[i], lanes_b[i]));
                }
            }
        }
    }
}

/// Matched `<-1>`-negation Pollard rho (`W = 16` walk table, 16-lane Montgomery-batched affine)
/// executed natively in **Montgomery `(u, v)` coordinates**.
pub fn rho_montgomery(mont: &MontCurve, g: MontPt, q: MontPt, r: u64, seed: u64) -> EcdlpSolveResult {
    const W: usize = 16;
    let t0 = Instant::now();
    let p = mont.p;
    let sw = mont.to_sw_curve();
    let gw = mont.to_sw(g);
    let qw = mont.to_sw(q);
    let mut fc = FieldCounter::default();
    let mut rng = SplitMix64::new(seed);
    let dp_mask = dp_mask_for_r(r);
    let max_trail = ((r as f64).sqrt() * 2.5).ceil() as u64 + 64;

    let verify = |k: u64| -> bool {
        let mut d = FieldCounter::default();
        sw.scalar_mul_jac(k, gw, &mut d) == qw
    };

    let mut u_tab = [0u64; W];
    let mut v_tab = [0u64; W];
    let mut m_tab = [(0u64, 0u64); W];
    for j in 0..W {
        u_tab[j] = 1 + rng.gen_range(r - 1);
        v_tab[j] = 1 + rng.gen_range(r - 1);
        let mut d = FieldCounter::default();
        let ptw = sw.add(sw.scalar_mul_jac(u_tab[j], gw, &mut d), sw.scalar_mul_jac(v_tab[j], qw, &mut d));
        if let MontPt::Aff(mu, mv) = mont.from_sw(ptw) {
            m_tab[j] = (mu, mv);
        }
    }

    let mut lanes_pt = [(0u64, 0u64); W];
    let mut lanes_a = [0u64; W];
    let mut lanes_b = [0u64; W];
    let mut lanes_steps = [0u64; W];
    let mut prev1 = [u64::MAX; W];
    let mut prev2 = [u64::MAX; W];
    let init_lane = |idx: usize,
                     rng: &mut SplitMix64,
                     pts: &mut [(u64, u64); W],
                     la: &mut [u64; W],
                     lb: &mut [u64; W],
                     ls: &mut [u64; W],
                     p1: &mut [u64; W],
                     p2: &mut [u64; W]| {
        loop {
            let a = 1 + rng.gen_range(r - 1);
            let b = 1 + rng.gen_range(r - 1);
            let mut d = FieldCounter::default();
            let ptw = sw.add(sw.scalar_mul_jac(a, gw, &mut d), sw.scalar_mul_jac(b, qw, &mut d));
            if let MontPt::Aff(u, v) = mont.from_sw(ptw) {
                if v > p - v {
                    pts[idx] = (u, p - v);
                    la[idx] = mod_r_neg(a, r);
                    lb[idx] = mod_r_neg(b, r);
                } else {
                    pts[idx] = (u, v);
                    la[idx] = a;
                    lb[idx] = b;
                }
                ls[idx] = 0;
                p1[idx] = u64::MAX;
                p2[idx] = u64::MAX;
                break;
            }
        }
    };
    for i in 0..W {
        init_lane(i, &mut rng, &mut lanes_pt, &mut lanes_a, &mut lanes_b, &mut lanes_steps, &mut prev1, &mut prev2);
    }

    let mut dp_table: HashMap<u64, (u64, u64)> = HashMap::new();
    let mut group_ops = 0u64;
    let mut restarts = 0u64;
    let mut dp_hits = 0u64;

    loop {
        let mut js = [0usize; W];
        let mut dens = [0u64; W];
        for i in 0..W {
            let (u1, _) = lanes_pt[i];
            let j = mix_hash(u1) & (W - 1);
            js[i] = j;
            dens[i] = fp_sub(m_tab[j].0, u1, p);
            group_ops += 1;
        }
        let inv_dens = fp_batch_inv_c(&dens, p, &mut fc);
        for i in 0..W {
            let j = js[i];
            if dens[i] == 0 {
                restarts += 1;
                init_lane(i, &mut rng, &mut lanes_pt, &mut lanes_a, &mut lanes_b, &mut lanes_steps, &mut prev1, &mut prev2);
                continue;
            }
            let (u1, v1) = lanes_pt[i];
            let (u2, v2) = m_tab[j];
            let lam = fp_mul_c(fp_sub(v2, v1, p), inv_dens[i], p, &mut fc);
            let lam2 = fp_sqr_c(lam, p, &mut fc);
            let blam2 = if mont.big_b == 1 { lam2 } else { fp_mul_c(mont.big_b, lam2, p, &mut fc) };
            let u3 = fp_sub(fp_sub(fp_sub(blam2, mont.big_a, p), u1, p), u2, p);
            let mut v3 = fp_sub(fp_mul_c(lam, fp_sub(u1, u3, p), p, &mut fc), v1, p);
            lanes_a[i] = mod_r_add(lanes_a[i], u_tab[j], r);
            lanes_b[i] = mod_r_add(lanes_b[i], v_tab[j], r);
            lanes_steps[i] += 1;
            if v3 > p - v3 {
                v3 = p - v3;
                lanes_a[i] = mod_r_neg(lanes_a[i], r);
                lanes_b[i] = mod_r_neg(lanes_b[i], r);
            }
            lanes_pt[i] = (u3, v3);
            if u3 == prev2[i] || lanes_steps[i] > max_trail {
                restarts += 1;
                init_lane(i, &mut rng, &mut lanes_pt, &mut lanes_a, &mut lanes_b, &mut lanes_steps, &mut prev1, &mut prev2);
                continue;
            }
            prev2[i] = prev1[i];
            prev1[i] = u3;

            if (mix_hash(u3) as u64) & dp_mask == 0 {
                dp_hits += 1;
                if let Some(&(oa, ob)) = dp_table.get(&u3) {
                    if let Some(k) = check_collision(lanes_a[i], lanes_b[i], oa, ob, r, &verify) {
                        return EcdlpSolveResult {
                            k_recovered: k,
                            verified: true,
                            group_ops,
                            fmul: fc.total_fmul(),
                            wall_ns: t0.elapsed().as_nanos() as u64,
                            extra_metric: restarts,
                            extra_metric2: dp_hits,
                            s3_checked: 0,
                            s3_passed: 0,
                        };
                    }
                    restarts += 1;
                    init_lane(i, &mut rng, &mut lanes_pt, &mut lanes_a, &mut lanes_b, &mut lanes_steps, &mut prev1, &mut prev2);
                } else {
                    dp_table.insert(u3, (lanes_a[i], lanes_b[i]));
                }
            }
        }
    }
}

/// Matched `<-1>`-negation Pollard rho (`W = 16` walk table, 16-lane batched complete mixed extended)
/// executed natively in **Complete Twisted Edwards extended coordinates** (`7M + 1*a` mixed add!).
pub fn rho_edwards(ed: &EdCurve, g: EdPt, q: EdPt, r: u64, seed: u64) -> EcdlpSolveResult {
    const W: usize = 16;
    let t0 = Instant::now();
    let p = ed.p;
    let mut fc = FieldCounter::default();
    let mut rng = SplitMix64::new(seed);
    let dp_mask = dp_mask_for_r(r);
    let max_trail = ((r as f64).sqrt() * 2.5).ceil() as u64 + 64;

    let verify = |k: u64| -> bool {
        let mut d = FieldCounter::default();
        ed.scalar_mul_ext(k, g, &mut d) == q
    };

    let mut u_tab = [0u64; W];
    let mut v_tab = [0u64; W];
    let mut m_tab = [(0u64, 0u64, 0u64); W]; // (x, y, d*x*y)
    for j in 0..W {
        u_tab[j] = 1 + rng.gen_range(r - 1);
        v_tab[j] = 1 + rng.gen_range(r - 1);
        let mut d = FieldCounter::default();
        let p1 = ed.scalar_mul_ext(u_tab[j], g, &mut d);
        let p2 = ed.scalar_mul_ext(v_tab[j], q, &mut d);
        let pt = ed.add_aff(p1, p2);
        let dt = fp_mul(ed.d, fp_mul(pt.x, pt.y, p), p);
        m_tab[j] = (pt.x, pt.y, dt);
    }

    let mut lanes_pt = [EdCurve::identity(); W];
    let mut lanes_a = [0u64; W];
    let mut lanes_b = [0u64; W];
    let mut lanes_steps = [0u64; W];
    let mut prev1 = [u64::MAX; W];
    let mut prev2 = [u64::MAX; W];
    let init_lane = |idx: usize,
                     rng: &mut SplitMix64,
                     pts: &mut [EdPt; W],
                     la: &mut [u64; W],
                     lb: &mut [u64; W],
                     ls: &mut [u64; W],
                     p1: &mut [u64; W],
                     p2: &mut [u64; W]| {
        let a = 1 + rng.gen_range(r - 1);
        let b = 1 + rng.gen_range(r - 1);
        let mut d = FieldCounter::default();
        let pt = ed.add_aff(ed.scalar_mul_ext(a, g, &mut d), ed.scalar_mul_ext(b, q, &mut d));
        if pt.x > p - pt.x {
            pts[idx] = EdPt { x: p - pt.x, y: pt.y };
            la[idx] = mod_r_neg(a, r);
            lb[idx] = mod_r_neg(b, r);
        } else {
            pts[idx] = pt;
            la[idx] = a;
            lb[idx] = b;
        }
        ls[idx] = 0;
        p1[idx] = u64::MAX;
        p2[idx] = u64::MAX;
    };
    for i in 0..W {
        init_lane(i, &mut rng, &mut lanes_pt, &mut lanes_a, &mut lanes_b, &mut lanes_steps, &mut prev1, &mut prev2);
    }

    let mut dp_table: HashMap<u64, (u64, u64)> = HashMap::new();
    let mut group_ops = 0u64;
    let mut restarts = 0u64;
    let mut dp_hits = 0u64;

    loop {
        let mut next_ext = [EdExt { x: 0, y: 1, t: 0, z: 1 }; W];
        let mut zs = [0u64; W];
        for i in 0..W {
            let key = lanes_pt[i].y;
            let j = mix_hash(key) & (W - 1);
            let cur_ext = EdExt {
                x: lanes_pt[i].x,
                y: lanes_pt[i].y,
                t: fp_mul_c(lanes_pt[i].x, lanes_pt[i].y, p, &mut fc),
                z: 1,
            };
            next_ext[i] = ed.add_ext_mixed_c(cur_ext, m_tab[j].0, m_tab[j].1, m_tab[j].2, &mut fc);
            zs[i] = next_ext[i].z;
            lanes_a[i] = mod_r_add(lanes_a[i], u_tab[j], r);
            lanes_b[i] = mod_r_add(lanes_b[i], v_tab[j], r);
            lanes_steps[i] += 1;
            group_ops += 1;
        }
        let inv_zs = fp_batch_inv_c(&zs, p, &mut fc);
        for i in 0..W {
            let mut x = fp_mul_c(next_ext[i].x, inv_zs[i], p, &mut fc);
            let y = fp_mul_c(next_ext[i].y, inv_zs[i], p, &mut fc);
            if x > p - x {
                x = p - x;
                lanes_a[i] = mod_r_neg(lanes_a[i], r);
                lanes_b[i] = mod_r_neg(lanes_b[i], r);
            }
            lanes_pt[i] = EdPt { x, y };
            if y == prev2[i] || lanes_steps[i] > max_trail {
                restarts += 1;
                init_lane(i, &mut rng, &mut lanes_pt, &mut lanes_a, &mut lanes_b, &mut lanes_steps, &mut prev1, &mut prev2);
                continue;
            }
            prev2[i] = prev1[i];
            prev1[i] = y;

            if (mix_hash(y) as u64) & dp_mask == 0 {
                dp_hits += 1;
                if let Some(&(oa, ob)) = dp_table.get(&y) {
                    if let Some(k) = check_collision(lanes_a[i], lanes_b[i], oa, ob, r, &verify) {
                        return EcdlpSolveResult {
                            k_recovered: k,
                            verified: true,
                            group_ops,
                            fmul: fc.total_fmul(),
                            wall_ns: t0.elapsed().as_nanos() as u64,
                            extra_metric: restarts,
                            extra_metric2: dp_hits,
                            s3_checked: 0,
                            s3_passed: 0,
                        };
                    }
                    restarts += 1;
                    init_lane(i, &mut rng, &mut lanes_pt, &mut lanes_a, &mut lanes_b, &mut lanes_steps, &mut prev1, &mut prev2);
                } else {
                    dp_table.insert(y, (lanes_a[i], lanes_b[i]));
                }
            }
        }
    }
}

/// Matched `<-1>`-negation Pollard rho (`W = 16` walk table, 16-lane batched projective)
/// executed natively in **Hessian `(X:Y:Z)` coordinates** (negation `(x, y) <-> (y, x)`).
pub fn rho_hessian(hess: &HessCurve, g: HessPt, q: HessPt, r: u64, seed: u64) -> EcdlpSolveResult {
    const W: usize = 16;
    let t0 = Instant::now();
    let p = hess.p;
    let mut fc = FieldCounter::default();
    let mut rng = SplitMix64::new(seed);
    let dp_mask = dp_mask_for_r(r);
    let max_trail = ((r as f64).sqrt() * 2.5).ceil() as u64 + 64;

    let verify = |k: u64| -> bool {
        let mut d = FieldCounter::default();
        hess.normalize(hess.scalar_mul_proj(k, g, &mut d)) == hess.normalize(q)
    };

    let mut u_tab = [0u64; W];
    let mut v_tab = [0u64; W];
    let mut m_tab = [hess.identity(); W];
    for j in 0..W {
        u_tab[j] = 1 + rng.gen_range(r - 1);
        v_tab[j] = 1 + rng.gen_range(r - 1);
        let mut d = FieldCounter::default();
        let p1 = hess.scalar_mul_proj(u_tab[j], g, &mut d);
        let p2 = hess.scalar_mul_proj(v_tab[j], q, &mut d);
        m_tab[j] = hess.add(p1, p2);
    }

    let mut lanes_pt = [hess.identity(); W];
    let mut lanes_a = [0u64; W];
    let mut lanes_b = [0u64; W];
    let mut lanes_steps = [0u64; W];
    let mut prev1 = [u64::MAX; W];
    let mut prev2 = [u64::MAX; W];
    let init_lane = |idx: usize,
                     rng: &mut SplitMix64,
                     pts: &mut [HessPt; W],
                     la: &mut [u64; W],
                     lb: &mut [u64; W],
                     ls: &mut [u64; W],
                     p1: &mut [u64; W],
                     p2: &mut [u64; W]| {
        loop {
            let a = 1 + rng.gen_range(r - 1);
            let b = 1 + rng.gen_range(r - 1);
            let mut d = FieldCounter::default();
            let pt = hess.add(hess.scalar_mul_proj(a, g, &mut d), hess.scalar_mul_proj(b, q, &mut d));
            if pt.z == 1 {
                if pt.x > pt.y {
                    pts[idx] = HessPt { x: pt.y, y: pt.x, z: 1 };
                    la[idx] = mod_r_neg(a, r);
                    lb[idx] = mod_r_neg(b, r);
                } else {
                    pts[idx] = pt;
                    la[idx] = a;
                    lb[idx] = b;
                }
                ls[idx] = 0;
                p1[idx] = u64::MAX;
                p2[idx] = u64::MAX;
                break;
            }
        }
    };
    for i in 0..W {
        init_lane(i, &mut rng, &mut lanes_pt, &mut lanes_a, &mut lanes_b, &mut lanes_steps, &mut prev1, &mut prev2);
    }

    let mut dp_table: HashMap<(u64, u64), (u64, u64)> = HashMap::new();
    let mut group_ops = 0u64;
    let mut restarts = 0u64;
    let mut dp_hits = 0u64;

    loop {
        let mut next_proj = [hess.identity(); W];
        let mut zs = [0u64; W];
        for i in 0..W {
            let key = lanes_pt[i].x.wrapping_mul(0x517cc1b727220a95) ^ lanes_pt[i].y;
            let j = mix_hash(key) & (W - 1);
            next_proj[i] = hess.add_proj_c(lanes_pt[i], m_tab[j], &mut fc);
            zs[i] = next_proj[i].z;
            lanes_a[i] = mod_r_add(lanes_a[i], u_tab[j], r);
            lanes_b[i] = mod_r_add(lanes_b[i], v_tab[j], r);
            lanes_steps[i] += 1;
            group_ops += 1;
        }
        let inv_zs = fp_batch_inv_c(&zs, p, &mut fc);
        for i in 0..W {
            if next_proj[i].z == 0 {
                restarts += 1;
                init_lane(i, &mut rng, &mut lanes_pt, &mut lanes_a, &mut lanes_b, &mut lanes_steps, &mut prev1, &mut prev2);
                continue;
            }
            let mut x = fp_mul_c(next_proj[i].x, inv_zs[i], p, &mut fc);
            let mut y = fp_mul_c(next_proj[i].y, inv_zs[i], p, &mut fc);
            if x > y {
                std::mem::swap(&mut x, &mut y);
                lanes_a[i] = mod_r_neg(lanes_a[i], r);
                lanes_b[i] = mod_r_neg(lanes_b[i], r);
            }
            lanes_pt[i] = HessPt { x, y, z: 1 };
            let key = x.wrapping_mul(0x517cc1b727220a95) ^ y;
            if key == prev2[i] || lanes_steps[i] > max_trail {
                restarts += 1;
                init_lane(i, &mut rng, &mut lanes_pt, &mut lanes_a, &mut lanes_b, &mut lanes_steps, &mut prev1, &mut prev2);
                continue;
            }
            prev2[i] = prev1[i];
            prev1[i] = key;

            if (mix_hash(key) as u64) & dp_mask == 0 {
                dp_hits += 1;
                if let Some(&(oa, ob)) = dp_table.get(&(x, y)) {
                    if let Some(k) = check_collision(lanes_a[i], lanes_b[i], oa, ob, r, &verify) {
                        return EcdlpSolveResult {
                            k_recovered: k,
                            verified: true,
                            group_ops,
                            fmul: fc.total_fmul(),
                            wall_ns: t0.elapsed().as_nanos() as u64,
                            extra_metric: restarts,
                            extra_metric2: dp_hits,
                            s3_checked: 0,
                            s3_passed: 0,
                        };
                    }
                    restarts += 1;
                    init_lane(i, &mut rng, &mut lanes_pt, &mut lanes_a, &mut lanes_b, &mut lanes_steps, &mut prev1, &mut prev2);
                } else {
                    dp_table.insert((x, y), (lanes_a[i], lanes_b[i]));
                }
            }
        }
    }
}

// ============================================================================
// 3. Exact 2-Core Pruning + Sparse Wiedemann + Berlekamp–Massey (mod prime r)
// ============================================================================

#[derive(Clone, Debug)]
pub struct SparseRelRow {
    pub c1: usize,
    pub v1: u64, // mod r
    pub c2: usize,
    pub v2: u64, // mod r (if c1 == c2, combined into v1 and v2 == 0)
    pub a: u64,
    pub b: u64,
}

/// Berlekamp–Massey over prime field F_r. Returns connection polynomial `C(z) = sum_{i=0}^L c_i z^i`
/// with `c_0 = 1` such that `sum_{i=0}^L c_i s_{n - i} = 0` for all `n >= L`.
/// The minimal polynomial of the sequence is `f(z) = z^L C(1/z) = sum_{i=0}^L c_{L - i} z^i`.
pub fn berlekamp_massey_mod_r(seq: &[u64], r: u64) -> Vec<u64> {
    let mut c = vec![1u64];
    let mut b = vec![1u64];
    let mut l = 0usize;
    let mut m = 1usize;
    let mut b_disc = 1u64;

    for n in 0..seq.len() {
        let mut d = seq[n] % r;
        for i in 1..=l {
            if i < c.len() {
                d = mod_r_add(d, fp_mul(c[i], seq[n - i], r), r);
            }
        }
        if d == 0 {
            m += 1;
        } else {
            let t = c.clone();
            let coef = fp_mul(d, fp_inv(b_disc, r), r);
            if c.len() < b.len() + m {
                c.resize(b.len() + m, 0);
            }
            for i in 0..b.len() {
                let term = fp_mul(coef, b[i], r);
                c[i + m] = mod_r_sub(c[i + m], term, r);
            }
            if 2 * l <= n {
                l = n + 1 - l;
                b = t;
                b_disc = d;
                m = 1;
            } else {
                m += 1;
            }
        }
    }
    // Minimal polynomial f(z) = sum_{i=0}^l c[l - i] z^i (monic of degree l)
    let mut f = vec![0u64; l + 1];
    for i in 0..=l {
        f[i] = if l - i < c.len() { c[l - i] } else { 0 };
    }
    f
}

/// Exact `2`-core pruning + sparse Wiedemann mod `r` left-kernel solver (`M^T w = 0 mod r`).
/// Returns `Some((k, core_cols, matvecs))` if a verified `k` is found.
pub fn solve_2core_wiedemann(
    rels: &[SparseRelRow],
    n_cols: usize,
    r: u64,
    rng: &mut SplitMix64,
    verify: &dyn Fn(u64) -> bool,
) -> Option<(u64, usize, u64)> {
    // 1. Exact 2-core pruning: remove columns of degree <= 1 iteratively
    let mut active_row = vec![true; rels.len()];
    let mut active_col = vec![true; n_cols];
    let mut col_rows: Vec<Vec<usize>> = vec![Vec::new(); n_cols];
    let mut deg = vec![0usize; n_cols];
    for (ri, row) in rels.iter().enumerate() {
        col_rows[row.c1].push(ri);
        deg[row.c1] += 1;
        if row.v2 != 0 && row.c2 != row.c1 {
            col_rows[row.c2].push(ri);
            deg[row.c2] += 1;
        }
    }
    let mut queue: Vec<usize> = (0..n_cols).filter(|&c| deg[c] <= 1).collect();
    while let Some(c) = queue.pop() {
        if !active_col[c] {
            continue;
        }
        active_col[c] = false;
        for &ri in &col_rows[c] {
            if !active_row[ri] {
                continue;
            }
            active_row[ri] = false;
            let row = &rels[ri];
            for &oc in &[row.c1, row.c2] {
                if oc != c && active_col[oc] && deg[oc] > 0 {
                    deg[oc] -= 1;
                    if deg[oc] <= 1 {
                        queue.push(oc);
                    }
                }
            }
        }
    }

    // Re-index active 2-core columns and rows
    let mut col_map = vec![usize::MAX; n_cols];
    let mut core_cols = 0usize;
    for c in 0..n_cols {
        if active_col[c] {
            col_map[c] = core_cols;
            core_cols += 1;
        }
    }
    let mut core_rows: Vec<SparseRelRow> = Vec::new();
    for (ri, row) in rels.iter().enumerate() {
        if active_row[ri] {
            let nc1 = col_map[row.c1];
            let nc2 = if row.v2 != 0 { col_map[row.c2] } else { nc1 };
            core_rows.push(SparseRelRow {
                c1: nc1,
                v1: row.v1,
                c2: nc2,
                v2: row.v2,
                a: row.a,
                b: row.b,
            });
        }
    }
    if core_cols == 0 || core_rows.len() <= core_cols {
        return None;
    }

    // Restrict to `n_rows = core_cols + 1` rows (guaranteed non-trivial left kernel!)
    // Try up to 6 random row-orderings / preconditioners `A = D1 * M * D2 * M^T`
    let n_rows = core_cols + 1;
    let mut total_matvecs = 0u64;

    for attempt in 0..8 {
        // Pick n_rows rows (rotate start offset on retries so different cycles enter)
        let mut sub_rows: Vec<&SparseRelRow> = Vec::with_capacity(n_rows);
        let shift = (attempt * 3) % core_rows.len();
        for i in 0..n_rows {
            sub_rows.push(&core_rows[(shift + i) % core_rows.len()]);
        }

        // Random nonzero diagonal preconditioners D1 (len n_rows) and D2 (len core_cols)
        let d1: Vec<u64> = (0..n_rows).map(|_| 1 + rng.gen_range(r - 1)).collect();
        let d2: Vec<u64> = (0..core_cols).map(|_| 1 + rng.gen_range(r - 1)).collect();

        // Sparse operator A(v) = D1 * M * (D2 * (M^T * v))
        let apply_a = |v: &[u64], out: &mut [u64]| {
            let mut tmp = vec![0u64; core_cols];
            for (i, row) in sub_rows.iter().enumerate() {
                let vi = v[i];
                if vi == 0 {
                    continue;
                }
                tmp[row.c1] = mod_r_add(tmp[row.c1], fp_mul(row.v1, vi, r), r);
                if row.v2 != 0 {
                    tmp[row.c2] = mod_r_add(tmp[row.c2], fp_mul(row.v2, vi, r), r);
                }
            }
            for c in 0..core_cols {
                tmp[c] = fp_mul(tmp[c], d2[c], r);
            }
            for (i, row) in sub_rows.iter().enumerate() {
                let mut acc = fp_mul(row.v1, tmp[row.c1], r);
                if row.v2 != 0 {
                    acc = mod_r_add(acc, fp_mul(row.v2, tmp[row.c2], r), r);
                }
                out[i] = fp_mul(d1[i], acc, r);
            }
        };

        let u: Vec<u64> = (0..n_rows).map(|_| rng.gen_range(r)).collect();
        let v0: Vec<u64> = (0..n_rows).map(|_| rng.gen_range(r)).collect();

        let seq_len = 2 * n_rows + 2;
        let mut seq = Vec::with_capacity(seq_len);
        let mut cur = v0.clone();
        let mut next = vec![0u64; n_rows];
        for _ in 0..seq_len {
            let mut dot = 0u64;
            for i in 0..n_rows {
                dot = mod_r_add(dot, fp_mul(u[i], cur[i], r), r);
            }
            seq.push(dot);
            apply_a(&cur, &mut next);
            total_matvecs += 1;
            std::mem::swap(&mut cur, &mut next);
        }

        let minpoly = berlekamp_massey_mod_r(&seq, r);
        // Strip leading powers of z: f(z) = z^{k0} * g(z) with g(0) != 0
        let mut k0 = 0usize;
        while k0 < minpoly.len() && minpoly[k0] == 0 {
            k0 += 1;
        }
        if k0 == 0 || k0 >= minpoly.len() {
            continue;
        }
        // Compute w0 = g(A) v0 = sum_{j=0}^{deg g} minpoly[k0 + j] A^j v0
        let mut w = vec![0u64; n_rows];
        let mut cur_v = v0;
        for &coeff in &minpoly[k0..] {
            if coeff != 0 {
                for i in 0..n_rows {
                    w[i] = mod_r_add(w[i], fp_mul(coeff, cur_v[i], r), r);
                }
            }
            apply_a(&cur_v, &mut next);
            total_matvecs += 1;
            std::mem::swap(&mut cur_v, &mut next);
        }
        // Advance w <- A w up to k0 times until A w == 0 and w != 0
        for _ in 0..k0 {
            apply_a(&w, &mut next);
            total_matvecs += 1;
            if next.iter().all(|&x| x == 0) {
                break;
            }
            std::mem::swap(&mut w, &mut next);
        }
        if w.iter().all(|&x| x == 0) {
            continue;
        }
        // Verify exact M^T w == 0 mod r!
        let mut mt_w = vec![0u64; core_cols];
        for (i, row) in sub_rows.iter().enumerate() {
            let wi = w[i];
            if wi == 0 {
                continue;
            }
            mt_w[row.c1] = mod_r_add(mt_w[row.c1], fp_mul(row.v1, wi, r), r);
            if row.v2 != 0 {
                mt_w[row.c2] = mod_r_add(mt_w[row.c2], fp_mul(row.v2, wi, r), r);
            }
        }
        if mt_w.iter().any(|&x| x != 0) {
            continue;
        }
        // Recover k = -(sum w_i a_i) / (sum w_i b_i) mod r
        let mut sum_a = 0u64;
        let mut sum_b = 0u64;
        for (i, row) in sub_rows.iter().enumerate() {
            sum_a = mod_r_add(sum_a, fp_mul(w[i], row.a, r), r);
            sum_b = mod_r_add(sum_b, fp_mul(w[i], row.b, r), r);
        }
        if sum_b == 0 {
            continue;
        }
        let k = fp_mul(mod_r_neg(sum_a, r), fp_inv(sum_b, r), r);
        if verify(k) {
            return Some((k, core_cols, total_matvecs));
        }
    }
    None
}

// ============================================================================
// 4. Native 4-Model Live S_3 m = 2 Index Calculus Solvers (2-core + Wiedemann)
// ============================================================================

fn build_rel_row(c1: usize, s1: i8, c2: usize, s2: i8, r: u64, a: u64, b: u64) -> SparseRelRow {
    let v1 = if s1 >= 0 { 1 } else { r - 1 };
    let v2 = if s2 >= 0 { 1 } else { r - 1 };
    if c1 == c2 {
        SparseRelRow {
            c1,
            v1: mod_r_add(v1, v2, r),
            c2,
            v2: 0,
            a,
            b,
        }
    } else if c1 < c2 {
        SparseRelRow { c1, v1, c2, v2, a, b }
    } else {
        SparseRelRow { c1: c2, v1: v2, c2: c1, v2: v1, a, b }
    }
}

/// Live `S_3` `m = 2` Index Calculus executed natively in **Short Weierstrass** coordinates.
pub fn ic_weierstrass(
    sw: &SwCurve,
    g: SwPt,
    q: SwPt,
    r: u64,
    fb_pts: &[SwPt],
    seed: u64,
) -> EcdlpSolveResult {
    let t0 = Instant::now();
    let p = sw.p;
    let mut fc = FieldCounter::default();
    let mut rng = SplitMix64::new(seed);
    let mut group_ops = 0u64;
    let mut s3_checked = 0u64;
    let mut s3_passed = 0u64;

    let verify = |k: u64| -> bool {
        let mut d = FieldCounter::default();
        sw.scalar_mul_jac(k, g, &mut d) == q
    };

    // Build native 2-sum table using projective additions + batch Z-inversions
    let n_fb = fb_pts.len();
    let fb_proj: Vec<SwProj> = fb_pts.iter().map(|&pt| sw.to_proj(pt)).collect();
    let fb_neg_proj: Vec<SwProj> = fb_pts.iter().map(|&pt| sw.to_proj(sw.neg(pt))).collect();
    let mut pair_table: HashMap<u64, (usize, usize, i8, i8, u64)> = HashMap::with_capacity(n_fb * n_fb);

    let mut batch_proj = Vec::with_capacity(64);
    let mut batch_meta = Vec::with_capacity(64);
    let flush_batch = |bp: &mut Vec<SwProj>,
                       bm: &mut Vec<(usize, usize, i8, i8)>,
                       tbl: &mut HashMap<u64, (usize, usize, i8, i8, u64)>,
                       fc: &mut FieldCounter| {
        if bp.is_empty() {
            return;
        }
        let zs: Vec<u64> = bp.iter().map(|pt| pt.z).collect();
        let inv_zs = fp_batch_inv_c(&zs, p, fc);
        for (idx, pt) in bp.iter().enumerate() {
            if pt.z == 0 {
                continue;
            }
            let x = fp_mul_c(pt.x, inv_zs[idx], p, fc);
            let y = fp_mul_c(pt.y, inv_zs[idx], p, fc);
            let (i, j, s1, s2) = bm[idx];
            let (yc, flip) = if y > p - y { (p - y, -1i8) } else { (y, 1i8) };
            tbl.entry(x).or_insert((i, j, s1 * flip, s2 * flip, yc));
        }
        bp.clear();
        bm.clear();
    };

    for i in 0..n_fb {
        for j in i..n_fb {
            let sum = sw.add_proj_c(fb_proj[i], fb_proj[j], &mut fc);
            group_ops += 1;
            batch_proj.push(sum);
            batch_meta.push((i, j, 1, 1));
            if i < j {
                let diff = sw.add_proj_c(fb_proj[i], fb_neg_proj[j], &mut fc);
                group_ops += 1;
                batch_proj.push(diff);
                batch_meta.push((i, j, 1, -1));
            }
            if batch_proj.len() >= 64 {
                flush_batch(&mut batch_proj, &mut batch_meta, &mut pair_table, &mut fc);
            }
        }
    }
    flush_batch(&mut batch_proj, &mut batch_meta, &mut pair_table, &mut fc);

    // Relation collection via batched incremental native additions (16 lanes)
    const LANE: usize = 16;
    let gp = sw.to_proj(g);
    let qp = sw.to_proj(q);
    let mut lane_p = [SwProj { x: 0, y: 1, z: 0 }; LANE];
    let mut lane_a = [0u64; LANE];
    let mut lane_b = [0u64; LANE];
    for l in 0..LANE {
        lane_a[l] = 1 + rng.gen_range(r - 1);
        lane_b[l] = 1 + rng.gen_range(r - 1);
        let mut d = FieldCounter::default();
        let pt = sw.add(sw.scalar_mul_jac(lane_a[l], g, &mut d), sw.scalar_mul_jac(lane_b[l], q, &mut d));
        lane_p[l] = sw.to_proj(pt);
    }

    let mut rels: Vec<SparseRelRow> = Vec::new();
    let mut seen_pairs: HashMap<(usize, usize, i8, i8), ()> = HashMap::new();
    let mut target_rels = n_fb + (n_fb / 4).max(4);

    loop {
        let mut zs = [0u64; LANE];
        for l in 0..LANE {
            if l & 1 == 0 {
                lane_p[l] = sw.add_proj_c(lane_p[l], gp, &mut fc);
                lane_a[l] = mod_r_add(lane_a[l], 1, r);
            } else {
                lane_p[l] = sw.add_proj_c(lane_p[l], qp, &mut fc);
                lane_b[l] = mod_r_add(lane_b[l], 1, r);
            }
            group_ops += 1;
            zs[l] = lane_p[l].z;
        }
        let inv_zs = fp_batch_inv_c(&zs, p, &mut fc);
        for l in 0..LANE {
            if lane_p[l].z == 0 {
                continue;
            }
            let x = fp_mul_c(lane_p[l].x, inv_zs[l], p, &mut fc);
            let y = fp_mul_c(lane_p[l].y, inv_zs[l], p, &mut fc);
            if let Some(&(i, j, s1, s2, yc)) = pair_table.get(&x) {
                let flip = if y == yc {
                    1i8
                } else if fp_neg(y, p) == yc {
                    -1i8
                } else {
                    continue;
                };
                // Verify exact S_3^W(x_i, x_j, x_R) == 0
                if let (SwPt::Aff(xi, _), SwPt::Aff(xj, _)) = (fb_pts[i], fb_pts[j]) {
                    s3_checked += 1;
                    if s3_weierstrass(sw, xi, xj, x) == 0 {
                        s3_passed += 1;
                    }
                }
                let fs1 = s1 * flip;
                let fs2 = s2 * flip;
                if seen_pairs.insert((i, j, fs1, fs2), ()).is_none() {
                    rels.push(build_rel_row(i, fs1, j, fs2, r, lane_a[l], lane_b[l]));
                }
            }
        }
        if rels.len() >= target_rels {
            if let Some((k, core_cols, matvecs)) =
                solve_2core_wiedemann(&rels, n_fb, r, &mut rng, &verify)
            {
                return EcdlpSolveResult {
                    k_recovered: k,
                    verified: true,
                    group_ops,
                    fmul: fc.total_fmul(),
                    wall_ns: t0.elapsed().as_nanos() as u64,
                    extra_metric: core_cols as u64,
                    extra_metric2: matvecs,
                    s3_checked,
                    s3_passed,
                };
            }
            target_rels += 10;
        }
    }
}

/// Live `S_3` `m = 2` Index Calculus executed natively in **Montgomery `(u, v)`** coordinates.
pub fn ic_montgomery(
    mont: &MontCurve,
    g: MontPt,
    q: MontPt,
    r: u64,
    fb_pts: &[MontPt],
    seed: u64,
) -> EcdlpSolveResult {
    let t0 = Instant::now();
    let p = mont.p;
    let sw = mont.to_sw_curve();
    let gw = mont.to_sw(g);
    let qw = mont.to_sw(q);
    let mut fc = FieldCounter::default();
    let mut rng = SplitMix64::new(seed);
    let mut group_ops = 0u64;
    let mut s3_checked = 0u64;
    let mut s3_passed = 0u64;

    let verify = |k: u64| -> bool {
        let mut d = FieldCounter::default();
        sw.scalar_mul_jac(k, gw, &mut d) == qw
    };

    let n_fb = fb_pts.len();
    let fb_uv: Vec<(u64, u64)> = fb_pts
        .iter()
        .map(|&pt| match pt {
            MontPt::Aff(u, v) => (u, v),
            MontPt::Inf => (0, 0),
        })
        .collect();
    let mut pair_table: HashMap<u64, (usize, usize, i8, i8, u64)> = HashMap::with_capacity(n_fb * n_fb);

    // Batched affine Montgomery additions for 2-sum table
    type MontBatchOp = ((u64, u64), (u64, u64), usize, usize, i8, i8);
    let mut batch_ops: Vec<MontBatchOp> = Vec::with_capacity(64);
    let flush = |bo: &mut Vec<MontBatchOp>,
                 tbl: &mut HashMap<u64, (usize, usize, i8, i8, u64)>,
                 fc: &mut FieldCounter| {
        if bo.is_empty() {
            return;
        }
        let dens: Vec<u64> = bo
            .iter()
            .map(|&((u1, v1), (u2, _), _, _, _, _)| {
                if u1 == u2 { fp_mul(mont.big_b, fp_add(v1, v1, p), p) } else { fp_sub(u2, u1, p) }
            })
            .collect();
        let invs = fp_batch_inv_c(&dens, p, fc);
        for (idx, &((u1, v1), (u2, v2), i, j, s1, s2)) in bo.iter().enumerate() {
            if dens[idx] == 0 {
                continue;
            }
            let lam = if u1 == u2 {
                let u1_2 = fp_sqr_c(u1, p, fc);
                let num = fp_add(
                    fp_add(fp_add(u1_2, u1_2, p), u1_2, p),
                    fp_add(fp_mul_c(fp_add(mont.big_a, mont.big_a, p), u1, p, fc), 1, p),
                    p,
                );
                fp_mul_c(num, invs[idx], p, fc)
            } else {
                fp_mul_c(fp_sub(v2, v1, p), invs[idx], p, fc)
            };
            let lam2 = fp_sqr_c(lam, p, fc);
            let blam2 = if mont.big_b == 1 { lam2 } else { fp_mul_c(mont.big_b, lam2, p, fc) };
            let u3 = fp_sub(fp_sub(fp_sub(blam2, mont.big_a, p), u1, p), u2, p);
            let v3 = fp_sub(fp_mul_c(lam, fp_sub(u1, u3, p), p, fc), v1, p);
            let (vc, flip) = if v3 > p - v3 { (p - v3, -1i8) } else { (v3, 1i8) };
            tbl.entry(u3).or_insert((i, j, s1 * flip, s2 * flip, vc));
        }
        bo.clear();
    };

    for i in 0..n_fb {
        for j in i..n_fb {
            batch_ops.push((fb_uv[i], fb_uv[j], i, j, 1, 1));
            group_ops += 1;
            if i < j {
                batch_ops.push((fb_uv[i], (fb_uv[j].0, fp_neg(fb_uv[j].1, p)), i, j, 1, -1));
                group_ops += 1;
            }
            if batch_ops.len() >= 64 {
                flush(&mut batch_ops, &mut pair_table, &mut fc);
            }
        }
    }
    flush(&mut batch_ops, &mut pair_table, &mut fc);

    const LANE: usize = 16;
    let (gu, gv) = match g { MontPt::Aff(u, v) => (u, v), MontPt::Inf => (0, 0) };
    let (qu, qv) = match q { MontPt::Aff(u, v) => (u, v), MontPt::Inf => (0, 0) };
    let mut lane_p = [(0u64, 0u64); LANE];
    let mut lane_a = [0u64; LANE];
    let mut lane_b = [0u64; LANE];
    for l in 0..LANE {
        loop {
            lane_a[l] = 1 + rng.gen_range(r - 1);
            lane_b[l] = 1 + rng.gen_range(r - 1);
            let mut d = FieldCounter::default();
            let ptw = sw.add(sw.scalar_mul_jac(lane_a[l], gw, &mut d), sw.scalar_mul_jac(lane_b[l], qw, &mut d));
            if let MontPt::Aff(u, v) = mont.from_sw(ptw) {
                lane_p[l] = (u, v);
                break;
            }
        }
    }

    let mut rels: Vec<SparseRelRow> = Vec::new();
    let mut seen_pairs: HashMap<(usize, usize, i8, i8), ()> = HashMap::new();
    let mut target_rels = n_fb + (n_fb / 4).max(4);

    loop {
        let mut dens = [0u64; LANE];
        for l in 0..LANE {
            let su = if l & 1 == 0 { gu } else { qu };
            dens[l] = fp_sub(su, lane_p[l].0, p);
            group_ops += 1;
        }
        let invs = fp_batch_inv_c(&dens, p, &mut fc);
        for l in 0..LANE {
            if dens[l] == 0 {
                let mut d = FieldCounter::default();
                let next_pt = mont.add(MontPt::Aff(lane_p[l].0, lane_p[l].1), if l & 1 == 0 { g } else { q });
                if let MontPt::Aff(u, v) = next_pt {
                    lane_p[l] = (u, v);
                } else {
                    lane_a[l] = 1 + rng.gen_range(r - 1);
                    let ptw = sw.add(sw.scalar_mul_jac(lane_a[l], gw, &mut d), sw.scalar_mul_jac(lane_b[l], qw, &mut d));
                    if let MontPt::Aff(u, v) = mont.from_sw(ptw) { lane_p[l] = (u, v); }
                }
                continue;
            }
            let (u1, v1) = lane_p[l];
            let (u2, v2) = if l & 1 == 0 {
                lane_a[l] = mod_r_add(lane_a[l], 1, r);
                (gu, gv)
            } else {
                lane_b[l] = mod_r_add(lane_b[l], 1, r);
                (qu, qv)
            };
            let lam = fp_mul_c(fp_sub(v2, v1, p), invs[l], p, &mut fc);
            let lam2 = fp_sqr_c(lam, p, &mut fc);
            let blam2 = if mont.big_b == 1 { lam2 } else { fp_mul_c(mont.big_b, lam2, p, &mut fc) };
            let u3 = fp_sub(fp_sub(fp_sub(blam2, mont.big_a, p), u1, p), u2, p);
            let v3 = fp_sub(fp_mul_c(lam, fp_sub(u1, u3, p), p, &mut fc), v1, p);
            lane_p[l] = (u3, v3);

            if let Some(&(i, j, s1, s2, vc)) = pair_table.get(&u3) {
                let flip = if v3 == vc {
                    1i8
                } else if fp_neg(v3, p) == vc {
                    -1i8
                } else {
                    continue;
                };
                s3_checked += 1;
                if s3_montgomery(mont, fb_uv[i].0, fb_uv[j].0, u3) == 0 {
                    s3_passed += 1;
                }
                let fs1 = s1 * flip;
                let fs2 = s2 * flip;
                if seen_pairs.insert((i, j, fs1, fs2), ()).is_none() {
                    rels.push(build_rel_row(i, fs1, j, fs2, r, lane_a[l], lane_b[l]));
                }
            }
        }
        if rels.len() >= target_rels {
            if let Some((k, core_cols, matvecs)) =
                solve_2core_wiedemann(&rels, n_fb, r, &mut rng, &verify)
            {
                return EcdlpSolveResult {
                    k_recovered: k,
                    verified: true,
                    group_ops,
                    fmul: fc.total_fmul(),
                    wall_ns: t0.elapsed().as_nanos() as u64,
                    extra_metric: core_cols as u64,
                    extra_metric2: matvecs,
                    s3_checked,
                    s3_passed,
                };
            }
            target_rels += 10;
        }
    }
}

/// Live `S_3` `m = 2` Index Calculus executed natively in **Complete Twisted Edwards extended** coordinates.
pub fn ic_edwards(
    ed: &EdCurve,
    g: EdPt,
    q: EdPt,
    r: u64,
    fb_pts: &[EdPt],
    seed: u64,
) -> EcdlpSolveResult {
    let t0 = Instant::now();
    let p = ed.p;
    let mut fc = FieldCounter::default();
    let mut rng = SplitMix64::new(seed);
    let mut group_ops = 0u64;
    let mut s3_checked = 0u64;
    let mut s3_passed = 0u64;

    let verify = |k: u64| -> bool {
        let mut d = FieldCounter::default();
        ed.scalar_mul_ext(k, g, &mut d) == q
    };

    let n_fb = fb_pts.len();
    let fb_ext: Vec<EdExt> = fb_pts.iter().map(|&pt| ed.to_ext(pt)).collect();
    let fb_pre: Vec<(u64, u64, u64)> = fb_pts
        .iter()
        .map(|&pt| (pt.x, pt.y, fp_mul(ed.d, fp_mul(pt.x, pt.y, p), p)))
        .collect();
    let mut pair_table: HashMap<u64, (usize, usize, i8, i8, u64)> = HashMap::with_capacity(n_fb * n_fb);

    let mut batch_ext = Vec::with_capacity(64);
    let mut batch_meta = Vec::with_capacity(64);
    let flush = |be: &mut Vec<EdExt>,
                 bm: &mut Vec<(usize, usize, i8, i8)>,
                 tbl: &mut HashMap<u64, (usize, usize, i8, i8, u64)>,
                 fc: &mut FieldCounter| {
        if be.is_empty() {
            return;
        }
        let zs: Vec<u64> = be.iter().map(|pt| pt.z).collect();
        let invs = fp_batch_inv_c(&zs, p, fc);
        for (idx, pt) in be.iter().enumerate() {
            let x = fp_mul_c(pt.x, invs[idx], p, fc);
            let y = fp_mul_c(pt.y, invs[idx], p, fc);
            let (i, j, s1, s2) = bm[idx];
            let (xc, flip) = if x > p - x { (p - x, -1i8) } else { (x, 1i8) };
            tbl.entry(y).or_insert((i, j, s1 * flip, s2 * flip, xc));
        }
        be.clear();
        bm.clear();
    };

    for (i, &fe_i) in fb_ext.iter().enumerate() {
        for (j, &(jx, jy, jdt)) in fb_pre.iter().enumerate().skip(i) {
            let sum = ed.add_ext_mixed_c(fe_i, jx, jy, jdt, &mut fc);
            group_ops += 1;
            batch_ext.push(sum);
            batch_meta.push((i, j, 1, 1));
            if i < j {
                let diff = ed.add_ext_mixed_c(fe_i, fp_neg(jx, p), jy, fp_neg(jdt, p), &mut fc);
                group_ops += 1;
                batch_ext.push(diff);
                batch_meta.push((i, j, 1, -1));
            }
            if batch_ext.len() >= 64 {
                flush(&mut batch_ext, &mut batch_meta, &mut pair_table, &mut fc);
            }
        }
    }
    flush(&mut batch_ext, &mut batch_meta, &mut pair_table, &mut fc);

    const LANE: usize = 16;
    let g_pre = (g.x, g.y, fp_mul(ed.d, fp_mul(g.x, g.y, p), p));
    let q_pre = (q.x, q.y, fp_mul(ed.d, fp_mul(q.x, q.y, p), p));
    let mut lane_p = [EdExt { x: 0, y: 1, t: 0, z: 1 }; LANE];
    let mut lane_a = [0u64; LANE];
    let mut lane_b = [0u64; LANE];
    for l in 0..LANE {
        lane_a[l] = 1 + rng.gen_range(r - 1);
        lane_b[l] = 1 + rng.gen_range(r - 1);
        let mut d = FieldCounter::default();
        let pt = ed.add_aff(ed.scalar_mul_ext(lane_a[l], g, &mut d), ed.scalar_mul_ext(lane_b[l], q, &mut d));
        lane_p[l] = ed.to_ext(pt);
    }

    let mut rels: Vec<SparseRelRow> = Vec::new();
    let mut seen_pairs: HashMap<(usize, usize, i8, i8), ()> = HashMap::new();
    let mut target_rels = n_fb + (n_fb / 4).max(4);

    loop {
        let mut zs = [0u64; LANE];
        for l in 0..LANE {
            if l & 1 == 0 {
                lane_p[l] = ed.add_ext_mixed_c(lane_p[l], g_pre.0, g_pre.1, g_pre.2, &mut fc);
                lane_a[l] = mod_r_add(lane_a[l], 1, r);
            } else {
                lane_p[l] = ed.add_ext_mixed_c(lane_p[l], q_pre.0, q_pre.1, q_pre.2, &mut fc);
                lane_b[l] = mod_r_add(lane_b[l], 1, r);
            }
            group_ops += 1;
            zs[l] = lane_p[l].z;
        }
        let invs = fp_batch_inv_c(&zs, p, &mut fc);
        for l in 0..LANE {
            let x = fp_mul_c(lane_p[l].x, invs[l], p, &mut fc);
            let y = fp_mul_c(lane_p[l].y, invs[l], p, &mut fc);
            if let Some(&(i, j, s1, s2, xc)) = pair_table.get(&y) {
                let flip = if x == xc {
                    1i8
                } else if fp_neg(x, p) == xc {
                    -1i8
                } else {
                    continue;
                };
                s3_checked += 1;
                if s3_edwards_y(ed, fb_pts[i].y, fb_pts[j].y, y) == 0 {
                    s3_passed += 1;
                }
                let fs1 = s1 * flip;
                let fs2 = s2 * flip;
                if seen_pairs.insert((i, j, fs1, fs2), ()).is_none() {
                    rels.push(build_rel_row(i, fs1, j, fs2, r, lane_a[l], lane_b[l]));
                }
            }
        }
        if rels.len() >= target_rels {
            if let Some((k, core_cols, matvecs)) =
                solve_2core_wiedemann(&rels, n_fb, r, &mut rng, &verify)
            {
                return EcdlpSolveResult {
                    k_recovered: k,
                    verified: true,
                    group_ops,
                    fmul: fc.total_fmul(),
                    wall_ns: t0.elapsed().as_nanos() as u64,
                    extra_metric: core_cols as u64,
                    extra_metric2: matvecs,
                    s3_checked,
                    s3_passed,
                };
            }
            target_rels += 10;
        }
    }
}

/// Live `S_3` `m = 2` Index Calculus executed natively in **Hessian `(X:Y:Z)`** coordinates.
pub fn ic_hessian(
    hess: &HessCurve,
    g: HessPt,
    q: HessPt,
    r: u64,
    fb_pts: &[HessPt],
    seed: u64,
) -> EcdlpSolveResult {
    let t0 = Instant::now();
    let p = hess.p;
    let mut fc = FieldCounter::default();
    let mut rng = SplitMix64::new(seed);
    let mut group_ops = 0u64;
    let mut s3_checked = 0u64;
    let mut s3_passed = 0u64;

    let verify = |k: u64| -> bool {
        let mut d = FieldCounter::default();
        hess.normalize(hess.scalar_mul_proj(k, g, &mut d)) == hess.normalize(q)
    };

    let n_fb = fb_pts.len();
    let mut pair_table: HashMap<(u64, u64), (usize, usize, i8, i8)> = HashMap::with_capacity(n_fb * n_fb);

    let mut batch_pts = Vec::with_capacity(64);
    let mut batch_meta = Vec::with_capacity(64);
    let flush = |bp: &mut Vec<HessPt>,
                 bm: &mut Vec<(usize, usize, i8, i8)>,
                 tbl: &mut HashMap<(u64, u64), (usize, usize, i8, i8)>,
                 fc: &mut FieldCounter| {
        if bp.is_empty() {
            return;
        }
        let zs: Vec<u64> = bp.iter().map(|pt| pt.z).collect();
        let invs = fp_batch_inv_c(&zs, p, fc);
        for (idx, pt) in bp.iter().enumerate() {
            if pt.z == 0 {
                continue;
            }
            let x = fp_mul_c(pt.x, invs[idx], p, fc);
            let y = fp_mul_c(pt.y, invs[idx], p, fc);
            let (i, j, s1, s2) = bm[idx];
            let (key, flip) = if x > y { ((y, x), -1i8) } else { ((x, y), 1i8) };
            tbl.entry(key).or_insert((i, j, s1 * flip, s2 * flip));
        }
        bp.clear();
        bm.clear();
    };

    for i in 0..n_fb {
        for j in i..n_fb {
            let sum = hess.add_proj_c(fb_pts[i], fb_pts[j], &mut fc);
            group_ops += 1;
            batch_pts.push(sum);
            batch_meta.push((i, j, 1, 1));
            if i < j {
                let diff = hess.add_proj_c(fb_pts[i], hess.neg(fb_pts[j]), &mut fc);
                group_ops += 1;
                batch_pts.push(diff);
                batch_meta.push((i, j, 1, -1));
            }
            if batch_pts.len() >= 64 {
                flush(&mut batch_pts, &mut batch_meta, &mut pair_table, &mut fc);
            }
        }
    }
    flush(&mut batch_pts, &mut batch_meta, &mut pair_table, &mut fc);

    const LANE: usize = 16;
    let mut lane_p = [hess.identity(); LANE];
    let mut lane_a = [0u64; LANE];
    let mut lane_b = [0u64; LANE];
    for l in 0..LANE {
        lane_a[l] = 1 + rng.gen_range(r - 1);
        lane_b[l] = 1 + rng.gen_range(r - 1);
        let mut d = FieldCounter::default();
        lane_p[l] = hess.add(
            hess.scalar_mul_proj(lane_a[l], g, &mut d),
            hess.scalar_mul_proj(lane_b[l], q, &mut d),
        );
    }

    let mut rels: Vec<SparseRelRow> = Vec::new();
    let mut seen_pairs: HashMap<(usize, usize, i8, i8), ()> = HashMap::new();
    let mut target_rels = n_fb + (n_fb / 4).max(4);

    loop {
        let mut zs = [0u64; LANE];
        for l in 0..LANE {
            if l & 1 == 0 {
                lane_p[l] = hess.add_proj_c(lane_p[l], g, &mut fc);
                lane_a[l] = mod_r_add(lane_a[l], 1, r);
            } else {
                lane_p[l] = hess.add_proj_c(lane_p[l], q, &mut fc);
                lane_b[l] = mod_r_add(lane_b[l], 1, r);
            }
            group_ops += 1;
            zs[l] = lane_p[l].z;
        }
        let invs = fp_batch_inv_c(&zs, p, &mut fc);
        for l in 0..LANE {
            if lane_p[l].z == 0 {
                continue;
            }
            let x = fp_mul_c(lane_p[l].x, invs[l], p, &mut fc);
            let y = fp_mul_c(lane_p[l].y, invs[l], p, &mut fc);
            let (key, flip) = if x > y { ((y, x), -1i8) } else { ((x, y), 1i8) };
            if let Some(&(i, j, s1, s2)) = pair_table.get(&key) {
                let fs1 = s1 * flip;
                let fs2 = s2 * flip;
                // Verify exact Hessian collinearity det([s1*P_i, s2*P_j, -R]) == 0
                let pi = if fs1 > 0 { fb_pts[i] } else { hess.neg(fb_pts[i]) };
                let pj = if fs2 > 0 { fb_pts[j] } else { hess.neg(fb_pts[j]) };
                let neg_r = HessPt { x: y, y: x, z: 1 }; // -(x, y, 1) = (y, x, 1)
                if pi != pj && pi != neg_r && pj != neg_r {
                    s3_checked += 1;
                    if hessian_collinear_det(p, pi, pj, neg_r) == 0 {
                        s3_passed += 1;
                    }
                }
                if seen_pairs.insert((i, j, fs1, fs2), ()).is_none() {
                    rels.push(build_rel_row(i, fs1, j, fs2, r, lane_a[l], lane_b[l]));
                }
            }
        }
        if rels.len() >= target_rels {
            if let Some((k, core_cols, matvecs)) =
                solve_2core_wiedemann(&rels, n_fb, r, &mut rng, &verify)
            {
                return EcdlpSolveResult {
                    k_recovered: k,
                    verified: true,
                    group_ops,
                    fmul: fc.total_fmul(),
                    wall_ns: t0.elapsed().as_nanos() as u64,
                    extra_metric: core_cols as u64,
                    extra_metric2: matvecs,
                    s3_checked,
                    s3_passed,
                };
            }
            target_rels += 10;
        }
    }
}
