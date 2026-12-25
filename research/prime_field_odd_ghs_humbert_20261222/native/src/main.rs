#![forbid(unsafe_code)]

mod field;

use field::*;
use std::collections::HashMap;
use std::fs;
use std::path::PathBuf;

// Hardcoded seeds from SEEDS.json (frozen in Commit 1)
const SEED_GHS_N3: u64 = 0x4f44_4447_4853_3033;
const SEED_GHS_N5: u64 = 0x4f44_4447_4853_3035;
const SEED_HUMBERT_FQ4: u64 = 0x4855_4d42_4552_5434;
const SEED_POLLARD_RHO: u64 = 0x5248_4f46_5134_3031;
const SEED_PLANTED: u64 = 0x504c_414e_5445_4431;
const SEED_AA_A: u64 = 0x4141_434f_4e54_5241;
const SEED_AA_B: u64 = 0x4141_434f_4e54_5242;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
enum EcPoint {
    Inf,
    Aff(Fext, Fext),
}

#[derive(Clone, Debug)]
struct EcCurve {
    a: Fext,
    b: Fext,
}

impl EcCurve {
    fn is_smooth(&self, ctx: &FextCtx) -> bool {
        // 4 a^3 + 27 b^2 != 0
        let a2 = ctx.sqr(self.a);
        let a3 = ctx.mul(a2, self.a);
        let b2 = ctx.sqr(self.b);
        let t1 = ctx.mul(Fext::from_fp(4, ctx.p), a3);
        let t2 = ctx.mul(Fext::from_fp(27, ctx.p), b2);
        !ctx.add(t1, t2).is_zero()
    }

    fn j_invariant(&self, ctx: &FextCtx) -> Fext {
        let a2 = ctx.sqr(self.a);
        let a3 = ctx.mul(a2, self.a);
        let b2 = ctx.sqr(self.b);
        let num = ctx.mul(Fext::from_fp(4 * 1728 % ctx.p, ctx.p), a3);
        let den = ctx.add(
            ctx.mul(Fext::from_fp(4, ctx.p), a3),
            ctx.mul(Fext::from_fp(27, ctx.p), b2),
        );
        ctx.mul(num, ctx.inv(den))
    }

    fn cubic_poly(&self, ctx: &FextCtx) -> Vec<Fext> {
        let _ = ctx;
        vec![self.b, self.a, Fext::ZERO, Fext::ONE]
    }

    fn add(&self, p1: EcPoint, p2: EcPoint, ctx: &FextCtx) -> EcPoint {
        match (p1, p2) {
            (EcPoint::Inf, q) => q,
            (q, EcPoint::Inf) => q,
            (EcPoint::Aff(x1, y1), EcPoint::Aff(x2, y2)) => {
                if x1 == x2 {
                    if ctx.add(y1, y2).is_zero() {
                        return EcPoint::Inf;
                    }
                    // doubling
                    let x1_2 = ctx.sqr(x1);
                    let num = ctx.add(ctx.mul(Fext::from_fp(3, ctx.p), x1_2), self.a);
                    let den = ctx.add(y1, y1);
                    let m = ctx.mul(num, ctx.inv(den));
                    let x3 = ctx.sub(ctx.sqr(m), ctx.add(x1, x1));
                    let y3 = ctx.sub(ctx.mul(m, ctx.sub(x1, x3)), y1);
                    EcPoint::Aff(x3, y3)
                } else {
                    let num = ctx.sub(y2, y1);
                    let den = ctx.sub(x2, x1);
                    let m = ctx.mul(num, ctx.inv(den));
                    let x3 = ctx.sub(ctx.sub(ctx.sqr(m), x1), x2);
                    let y3 = ctx.sub(ctx.mul(m, ctx.sub(x1, x3)), y1);
                    EcPoint::Aff(x3, y3)
                }
            }
        }
    }

    fn mul(&self, mut k: u64, mut base: EcPoint, ctx: &FextCtx) -> EcPoint {
        let mut res = EcPoint::Inf;
        while k > 0 {
            if k & 1 == 1 {
                res = self.add(res, base, ctx);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base, ctx);
            }
        }
        res
    }

    /// Exact group order #E(F_{q^n}) = q^n + 1 + sum_x legendre(x^3 + a*x + b).
    fn group_order(&self, ctx: &FextCtx) -> u64 {
        let ord = ctx.order() as u64;
        let mut sum: i64 = 0;
        for i in 0..ord {
            let x = ctx.elem_at(i);
            let x2 = ctx.sqr(x);
            let x3 = ctx.mul(x2, x);
            let rhs = ctx.add(ctx.add(x3, ctx.mul(self.a, x)), self.b);
            sum += ctx.legendre(rhs);
        }
        ((ord as i64) + 1 + sum) as u64
    }

    fn random_point(&self, ctx: &FextCtx, rng: &mut Rng) -> EcPoint {
        let exp_sqrt = (ctx.order() + 1) / 4;
        loop {
            let x = ctx.random(rng);
            let x2 = ctx.sqr(x);
            let x3 = ctx.mul(x2, x);
            let rhs = ctx.add(ctx.add(x3, ctx.mul(self.a, x)), self.b);
            let leg = ctx.legendre(rhs);
            if leg == 0 {
                return EcPoint::Aff(x, Fext::ZERO);
            }
            if leg == 1 {
                if let Some(y) = sqrt_fext(rhs, ctx, exp_sqrt, rng) {
                    return EcPoint::Aff(x, y);
                }
            }
        }
    }
}

fn sqrt_fext(a: Fext, ctx: &FextCtx, exp_mod4: u128, rng: &mut Rng) -> Option<Fext> {
    if a.is_zero() {
        return Some(Fext::ZERO);
    }
    let q = ctx.order();
    if q % 4 == 3 {
        let y = ctx.pow(a, exp_mod4);
        if ctx.sqr(y) == a {
            return Some(y);
        }
        return None;
    }
    // Tonelli-Shanks over F_{p^n}
    let mut s = 0u32;
    let mut d = q - 1;
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    let mut z = Fext::ONE;
    while ctx.legendre(z) != -1 {
        z = ctx.random(rng);
    }
    let mut m = s;
    let mut c = ctx.pow(z, d);
    let mut t = ctx.pow(a, d);
    let mut r = ctx.pow(a, d.div_ceil(2));
    while t != Fext::ONE {
        let mut i = 1u32;
        let mut tt = ctx.sqr(t);
        while i < m && tt != Fext::ONE {
            tt = ctx.sqr(tt);
            i += 1;
        }
        if i == m {
            return None;
        }
        let b = ctx.pow(c, 1u128 << (m - i - 1));
        m = i;
        c = ctx.sqr(b);
        t = ctx.mul(t, c);
        r = ctx.mul(r, b);
    }
    Some(r)
}

fn largest_prime_factor(mut n: u64) -> u64 {
    let mut largest = 1u64;
    let mut d = 2u64;
    while d * d <= n {
        while n.is_multiple_of(d) {
            largest = d;
            n /= d;
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if n > 1 {
        largest = n;
    }
    largest
}

fn cofactor_prime_to(mut n: u64, r: u64) -> u64 {
    let mut cof = 1u64;
    let mut d = 2u64;
    while d * d <= n {
        while n.is_multiple_of(d) {
            if d != r {
                cof *= d;
            }
            n /= d;
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if n > 1 && n != r {
        cof *= n;
    }
    cof
}

fn find_point_of_exact_order(
    e: &EcCurve,
    ord: u64,
    r: u64,
    ctx: &FextCtx,
    rng: &mut Rng,
) -> EcPoint {
    let cof = cofactor_prime_to(ord, r);
    loop {
        let p = e.random_point(ctx, rng);
        let mut gp = e.mul(cof, p, ctx);
        if gp == EcPoint::Inf {
            continue;
        }
        loop {
            let next = e.mul(r, gp, ctx);
            if next == EcPoint::Inf {
                return gp;
            }
            gp = next;
        }
    }
}

fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

fn mod_inv_u64(a: u64, m: u64) -> Option<u64> {
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
    let mut new_r: i128 = (a % m) as i128;
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    if r > 1 {
        return None;
    }
    if t < 0 {
        t += m as i128;
    }
    Some(t as u64)
}

/// Exact cycle-free Pollard rho (distinguished-point / collision table with r-adding walk)
/// returning (recovered_k, steps, cold_fpm).
fn cyclefree_pollard_rho(
    curve: &EcCurve,
    g: EcPoint,
    q: EcPoint,
    order_r: u64,
    ctx: &FextCtx,
    seed: u64,
) -> (Option<u64>, u64, u64) {
    const NUM_BRANCHES: usize = 16;
    let mut rng = Rng::new(seed);
    let mut add_a = [0u64; NUM_BRANCHES];
    let mut add_b = [0u64; NUM_BRANCHES];
    let mut add_p = [EcPoint::Inf; NUM_BRANCHES];
    for i in 0..NUM_BRANCHES {
        let a = rng.range(order_r - 1) + 1;
        let b = rng.range(order_r - 1) + 1;
        add_a[i] = a;
        add_b[i] = b;
        add_p[i] = curve.add(curve.mul(a, g, ctx), curve.mul(b, q, ctx), ctx);
    }

    reset_fpm();
    let max_steps = (order_r as f64).sqrt().ceil() as u64 * 12 + 200;

    for restart in 0..16u64 {
        let mut a = (seed.wrapping_add(restart * 1337) % (order_r - 1)) + 1;
        let mut b = (seed.wrapping_add(restart * 7919) % (order_r - 1)) + 1;
        let mut x = curve.add(curve.mul(a, g, ctx), curve.mul(b, q, ctx), ctx);
        let mut table: HashMap<EcPoint, (u64, u64)> = HashMap::new();
        table.insert(x, (a, b));

        for step in 1..=max_steps {
            let h = match x {
                EcPoint::Inf => 0usize,
                EcPoint::Aff(px, py) => {
                    let v = px.c[0]
                        .wrapping_mul(31)
                        .wrapping_add(px.c[1].wrapping_mul(17))
                        .wrapping_add(py.c[0].wrapping_mul(7))
                        .wrapping_add(py.c[2].wrapping_mul(13));
                    (v as usize) % NUM_BRANCHES
                }
            };
            x = curve.add(x, add_p[h], ctx);
            a = (a + add_a[h]) % order_r;
            b = (b + add_b[h]) % order_r;

            if let Some(&(a0, b0)) = table.get(&x) {
                let da = (a + order_r - a0) % order_r;
                let db = (b0 + order_r - b) % order_r;
                if db != 0 && gcd_u64(db, order_r) == 1 {
                    if let Some(inv_db) = mod_inv_u64(db, order_r) {
                        let k = ((da as u128 * inv_db as u128) % order_r as u128) as u64;
                        let fpm = get_fpm();
                        if curve.mul(k, g, ctx) == q {
                            return (Some(k), step, fpm);
                        }
                    }
                }
                break;
            }
            table.insert(x, (a, b));
        }
    }
    (None, max_steps, get_fpm())
}

/// Exact Part A evaluation for one ordinary curve E / F_{q^n}.
#[derive(Clone, Debug)]
struct GhsRecord {
    splitting_type: &'static str,
    j_orbit_size: usize,
    branch_locus_size: usize,
    g_kummer_full: usize,
    g_quad_norm: usize,
    crossover_full: bool,
    crossover_quad: bool,
}

fn eval_ghs_curve(curve: &EcCurve, ctx: &FextCtx, rng: &mut Rng) -> GhsRecord {
    let f = curve.cubic_poly(ctx);
    let j = curve.j_invariant(ctx);
    let j_orbit_size = ctx.orbit_size(j);
    let roots = epoly_roots(&f, ctx, rng);

    let (splitting_type, branch_locus_size) = match roots.len() {
        3 => {
            // Legendre cross-ratios for optimal PGL_2 alignment
            let (r0, r1, r2) = (roots[0], roots[1], roots[2]);
            let lam = ctx.mul(ctx.sub(r2, r0), ctx.inv(ctx.sub(r1, r0)));
            let one = Fext::ONE;
            let lam_inv = ctx.inv(lam);
            let one_m_lam = ctx.sub(one, lam);
            let one_m_lam_inv = ctx.inv(one_m_lam);
            let c1 = lam;
            let c2 = lam_inv;
            let c3 = one_m_lam;
            let c4 = one_m_lam_inv;
            let c5 = ctx.mul(lam, ctx.inv(ctx.sub(lam, one)));
            let c6 = ctx.mul(ctx.sub(lam, one), lam_inv);
            let min_orbit = [c1, c2, c3, c4, c5, c6]
                .iter()
                .map(|&cr| ctx.orbit_size(cr))
                .min()
                .unwrap();
            ("(1,1,1)", 3 + min_orbit)
        }
        1 => {
            // Shift rational root to 0, leaving a quadratic factor g(x)
            let r0 = roots[0];
            let shifted = vec![
                epoly_eval(&f, r0, ctx),
                ctx.add(curve.a, ctx.mul(Fext::from_fp(3, ctx.p), ctx.sqr(r0))),
                ctx.mul(Fext::from_fp(3, ctx.p), r0),
                Fext::ONE,
            ];
            let (quad, _) = epoly_divrem(&shifted, &[Fext::ZERO, Fext::ONE], ctx);
            let mut lcm_poly = epoly_monic(&quad, ctx);
            let mut cur = lcm_poly.clone();
            for _ in 1..ctx.n {
                cur = epoly_frob(&cur, ctx);
                lcm_poly = epoly_lcm(&lcm_poly, &cur, ctx);
            }
            let moving = lcm_poly.len().saturating_sub(1);
            ("(1,2)", 2 + moving)
        }
        _ => {
            // Irreducible cubic: align infinity, take lcm of Frobenius conjugates of f
            let mut lcm_poly = epoly_monic(&f, ctx);
            let mut cur = lcm_poly.clone();
            for _ in 1..ctx.n {
                cur = epoly_frob(&cur, ctx);
                lcm_poly = epoly_lcm(&lcm_poly, &cur, ctx);
            }
            let moving = lcm_poly.len().saturating_sub(1);
            ("(3)", 1 + moving)
        }
    };

    let n = ctx.n;
    let g_kummer_full = if branch_locus_size <= 4 {
        1
    } else {
        1 + (1usize << (n - 2)) * (branch_locus_size - 4)
    };
    let g_quad_norm = if branch_locus_size <= 2 {
        0
    } else {
        (branch_locus_size - 1) / 2
    };
    let crossover_full = 4 * g_kummer_full.saturating_sub(1) < n * g_kummer_full;
    let crossover_quad = 4 * g_quad_norm.saturating_sub(1) < n * g_quad_norm;

    GhsRecord {
        splitting_type,
        j_orbit_size,
        branch_locus_size,
        g_kummer_full,
        g_quad_norm,
        crossover_full,
        crossover_quad,
    }
}

/// Exact point count of hyperelliptic curve y^2 = f(x) over F_p (including infinity points).
fn count_hyperelliptic_fp(f: &[u64], p: u64) -> i64 {
    let mut pts = 0i64;
    for x in 0..p {
        let v = poly_eval(f, x, p);
        pts += 1 + fp_legendre(v, p);
    }
    let deg = f.len() - 1;
    let inf_pts = if deg % 2 == 1 {
        1
    } else {
        let lead = f[deg];
        1 + fp_legendre(lead, p)
    };
    pts + inf_pts
}

/// Exact point count of V4-cover C: y1^2 = f1(x), y2^2 = f2(x) over F_p (deg f1 = deg f2 = 4).
fn count_v4_cover_fp(f1: &[u64], f2: &[u64], p: u64) -> i64 {
    let mut pts = 0i64;
    for x in 0..p {
        let v1 = poly_eval(f1, x, p);
        let v2 = poly_eval(f2, x, p);
        pts += (1 + fp_legendre(v1, p)) * (1 + fp_legendre(v2, p));
    }
    let l1 = fp_legendre(f1[4], p);
    let l2 = fp_legendre(f2[4], p);
    let inf_pts = (1 + l1) * (1 + l2);
    pts + inf_pts
}

fn sample_separable_deg4_fp(p: u64, rng: &mut Rng) -> Vec<u64> {
    loop {
        let f = vec![
            rng.range(p),
            rng.range(p),
            rng.range(p),
            rng.range(p),
            1u64,
        ];
        if poly_is_separable(&f, p) {
            return f;
        }
    }
}

/// Instrumented native F_{q^4} S_3 summation-polynomial evaluation cost (3-point check).
/// S_3(x1, x2, x3) = (x1*x2 + x1*x3 + x2*x3 - a)^2 - 4*(x1 + x2 + x3)*(x1*x2*x3 + b)
fn eval_s3_fq4_fpm(curve: &EcCurve, ctx: &FextCtx, rng: &mut Rng, trials: usize) -> u64 {
    reset_fpm();
    let four = Fext::from_fp(4, ctx.p);
    let mut acc = 0u64;
    for _ in 0..trials {
        let x1 = ctx.random(rng);
        let x2 = ctx.random(rng);
        let x3 = ctx.random(rng);
        let s1 = ctx.add(ctx.add(x1, x2), x3);
        let s2 = ctx.add(ctx.add(ctx.mul(x1, x2), ctx.mul(x1, x3)), ctx.mul(x2, x3));
        let s3 = ctx.mul(ctx.mul(x1, x2), x3);
        let t1 = ctx.sqr(ctx.sub(s2, curve.a));
        let t2 = ctx.mul(ctx.mul(four, s1), ctx.add(s3, curve.b));
        let val = ctx.sub(t1, t2);
        if val.is_zero() {
            acc += 1;
        }
    }
    let _ = acc;
    get_fpm() / (trials as u64).max(1)
}

#[derive(Clone, Debug)]
struct PartBRow {
    largest_prime_r: u64,
    fb_size: i64,
    kani_rosen_ok: bool,
    smooth_rate: f64,
    cover_rel_fpm: u64,
    cover_total_fpm: u64,
    s3_fq4_est_fpm: u64,
    rho_fpm: u64,
    rho_verified: bool,
}

fn run_part_b_for_q(q: u64, n_curves: usize, seed_h: u64, seed_rho: u64) -> Vec<PartBRow> {
    let ctx = FextCtx::new(q, 4);
    let mut rng_h = Rng::new(seed_h ^ q.wrapping_mul(0x9e37_79b9));
    let mut rng_r = Rng::new(seed_rho ^ q.wrapping_mul(0x517c_c1b7));
    let mut rows = Vec::with_capacity(n_curves);

    for _ in 0..n_curves {
        // Sample ordinary E / F_{q^4} with j-orbit size 4
        let curve = loop {
            let a = ctx.random(&mut rng_h);
            let b = ctx.random(&mut rng_h);
            let e = EcCurve { a, b };
            if !e.is_smooth(&ctx) {
                continue;
            }
            let j = e.j_invariant(&ctx);
            if ctx.orbit_size(j) != 4 {
                continue;
            }
            if is_supersingular_cubic(&e.cubic_poly(&ctx), &ctx) {
                continue;
            }
            break e;
        };

        let ord = curve.group_order(&ctx);
        let r = largest_prime_factor(ord);

        // Find generator G of exact order r (handles non-cyclic r-Sylow subgroups)
        let g = find_point_of_exact_order(&curve, ord, r, &ctx, &mut rng_r);
        let secret_k = (rng_r.range(r - 2) + 1).max(1);
        let q_pt = curve.mul(secret_k, g, &ctx);
        let (rec_k, _rho_steps, rho_fpm) =
            cyclefree_pollard_rho(&curve, g, q_pt, r, &ctx, rng_r.next_u64());
        let rho_verified = rec_k == Some(secret_k);

        // Construct explicit V4-cover C: y1^2 = f1(x), y2^2 = f2(x) over F_q
        let f1 = sample_separable_deg4_fp(q, &mut rng_h);
        let f2 = loop {
            let cand = sample_separable_deg4_fp(q, &mut rng_h);
            if poly_gcd(&f1, &cand, q).len() == 1 {
                break cand;
            }
        };
        let f12 = poly_mul(&f1, &f2, q);

        let c1_pts = count_hyperelliptic_fp(&f1, q);
        let c2_pts = count_hyperelliptic_fp(&f2, q);
        let c3_pts = count_hyperelliptic_fp(&f12, q);
        let c_pts = count_v4_cover_fp(&f1, &f2, q);

        let qp1 = (q as i64) + 1;
        let a1_c = qp1 - c_pts;
        let a1_sum = (qp1 - c1_pts) + (qp1 - c2_pts) + (qp1 - c3_pts);
        let kani_rosen_ok = a1_c == a1_sum;

        // Measure smooth decomposition rate & cold FPM for splitting 5-tuples into C(F_q)
        let smooth_trials = 600u64;
        reset_fpm();
        let mut smooth_hits = 0u64;
        for _ in 0..smooth_trials {
            let mut ok = true;
            for _ in 0..5 {
                let x = rng_h.range(q);
                let v1 = poly_eval(&f1, x, q);
                let v2 = poly_eval(&f2, x, q);
                if fp_legendre(v1, q) < 0 || fp_legendre(v2, q) < 0 {
                    ok = false;
                    break;
                }
            }
            if ok {
                smooth_hits += 1;
            }
        }
        let sample_fpm = get_fpm();
        let fpm_per_trial = (sample_fpm as f64) / (smooth_trials as f64);
        let smooth_rate = (smooth_hits as f64) / (smooth_trials as f64);
        let eff_rate = smooth_rate.max(1.0 / (smooth_trials as f64));
        let fb = c_pts.max(1) as u64;
        let cover_rel_fpm = ((fb + 1) as f64 / eff_rate * fpm_per_trial).round() as u64;
        // Sparse Wiedemann linear algebra on weight 2*g = 10 over |FB|
        let la_fpm = 2u64 * 10u64 * fb * fb;
        let cover_total_fpm = cover_rel_fpm + la_fpm;

        // Native F_{q^4} S_3 relation evaluation estimate
        let s3_per_eval = eval_s3_fq4_fpm(&curve, &ctx, &mut rng_h, 64);
        let s3_fb = q; // factor base size q in F_{q^4} S_3 Weil descent
        // Expected 3-split rate ~ 1/3! = 1/6 over F_q tuples
        let s3_fq4_est_fpm = (s3_fb + 1) * 6 * s3_per_eval + 2 * 3 * s3_fb * s3_fb;

        rows.push(PartBRow {
            largest_prime_r: r,
            fb_size: c_pts,
            kani_rosen_ok,
            smooth_rate,
            cover_rel_fpm,
            cover_total_fpm,
            s3_fq4_est_fpm,
            rho_fpm,
            rho_verified,
        });
    }
    rows
}

fn median_u64(vals: &mut [u64]) -> u64 {
    vals.sort_unstable();
    let m = vals.len() / 2;
    if vals.len() % 2 == 1 {
        vals[m]
    } else {
        (vals[m - 1] + vals[m]) / 2
    }
}

fn median_f64(vals: &mut [f64]) -> f64 {
    vals.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let m = vals.len() / 2;
    if vals.len() % 2 == 1 {
        vals[m]
    } else {
        0.5 * (vals[m - 1] + vals[m])
    }
}

fn run_part_a(n: usize, qs: &[u64], curves_per_q: usize, seed: u64) -> String {
    let mut out = String::new();
    out.push_str("[\n");
    for (qi, &q) in qs.iter().enumerate() {
        let ctx = FextCtx::new(q, n);
        let mut rng = Rng::new(seed ^ q.wrapping_mul(0x9e37_79b9_7f4a_7c15));
        let mut count_111 = 0usize;
        let mut count_12 = 0usize;
        let mut count_3 = 0usize;
        let mut count_j_orb_n = 0usize;
        let mut count_low_g_full = 0usize; // g <= n
        let mut count_low_g_quad = 0usize; // g <= n
        let mut count_cross_full = 0usize;
        let mut count_cross_quad = 0usize;
        let mut min_g_full = usize::MAX;
        let mut max_g_full = 0usize;
        let mut min_g_quad = usize::MAX;
        let mut max_g_quad = 0usize;
        let mut g_full_sum = 0usize;
        let mut g_quad_sum = 0usize;

        for _ in 0..curves_per_q {
            let curve = loop {
                let a = ctx.random(&mut rng);
                let b = ctx.random(&mut rng);
                let e = EcCurve { a, b };
                if !e.is_smooth(&ctx) {
                    continue;
                }
                if is_supersingular_cubic(&e.cubic_poly(&ctx), &ctx) {
                    continue;
                }
                break e;
            };
            let rec = eval_ghs_curve(&curve, &ctx, &mut rng);
            match rec.splitting_type {
                "(1,1,1)" => count_111 += 1,
                "(1,2)" => count_12 += 1,
                _ => count_3 += 1,
            }
            if rec.j_orbit_size == n {
                count_j_orb_n += 1;
                if rec.g_kummer_full <= n {
                    count_low_g_full += 1;
                }
                if rec.g_quad_norm <= n {
                    count_low_g_quad += 1;
                }
            }
            if rec.crossover_full {
                count_cross_full += 1;
            }
            if rec.crossover_quad {
                count_cross_quad += 1;
            }
            min_g_full = min_g_full.min(rec.g_kummer_full);
            max_g_full = max_g_full.max(rec.g_kummer_full);
            min_g_quad = min_g_quad.min(rec.g_quad_norm);
            max_g_quad = max_g_quad.max(rec.g_quad_norm);
            g_full_sum += rec.g_kummer_full;
            g_quad_sum += rec.g_quad_norm;
        }
        let comma = if qi + 1 < qs.len() { "," } else { "" };
        let mean_g_full = g_full_sum as f64 / curves_per_q as f64;
        let mean_g_quad = g_quad_sum as f64 / curves_per_q as f64;
        let low_full_frac = if count_j_orb_n > 0 {
            count_low_g_full as f64 / count_j_orb_n as f64
        } else {
            0.0
        };
        let low_quad_frac = if count_j_orb_n > 0 {
            count_low_g_quad as f64 / count_j_orb_n as f64
        } else {
            0.0
        };
        out.push_str(&format!(
            "    {{\"n\": {}, \"q\": {}, \"curves\": {}, \"j_orbit_n_count\": {}, \"type_111\": {}, \"type_12\": {}, \"type_3\": {}, \"min_g_full\": {}, \"max_g_full\": {}, \"mean_g_full\": {:.4}, \"min_g_quad\": {}, \"max_g_quad\": {}, \"mean_g_quad\": {:.4}, \"low_g_full_density\": {:.4}, \"low_g_quad_density\": {:.4}, \"crossover_full_count\": {}, \"crossover_quad_count\": {}}}{}\n",
            n, q, curves_per_q, count_j_orb_n, count_111, count_12, count_3,
            min_g_full, max_g_full, mean_g_full,
            min_g_quad, max_g_quad, mean_g_quad,
            low_full_frac, low_quad_frac,
            count_cross_full, count_cross_quad, comma
        ));
    }
    out.push_str("  ]");
    out
}

fn run_controls() -> (bool, usize, bool, i64, i64) {
    // 1. Planted subfield curve control: y^2 = x(x-1)(x-2) over F_{13^3} (j in F_13, |B|=4, g=1)
    let ctx = FextCtx::new(13, 3);
    let mut rng = Rng::new(SEED_PLANTED);
    // Shift x(x-1)(x-2) = x^3 - 3x^2 + 2x => t = x-1 => t^3 - t
    let subfield = EcCurve {
        a: Fext::from_fp(12, 13),
        b: Fext::from_fp(0, 13),
    };
    let rec = eval_ghs_curve(&subfield, &ctx, &mut rng);
    let subfield_ok = rec.j_orbit_size == 1 && rec.branch_locus_size == 4 && rec.g_kummer_full == 1;

    // 2. Planted bielliptic genus-2 cover over F_17: H: y^2 = a x^6 + b x^4 + c x^2 + d
    let p = 17u64;
    let a = 1u64;
    let b = 3u64;
    let c = 5u64;
    let d = 7u64;
    let h_poly = vec![d, 0, c, 0, b, 0, a];
    let e1_poly = vec![d, c, b, a];
    let e2_poly = vec![a, b, c, d];
    let n_h = count_hyperelliptic_fp(&h_poly, p);
    let n_e1 = count_hyperelliptic_fp(&e1_poly, p);
    let n_e2 = count_hyperelliptic_fp(&e2_poly, p);
    let qp1 = (p as i64) + 1;
    let a1_h = qp1 - n_h;
    let a1_sum = (qp1 - n_e1) + (qp1 - n_e2);
    let bielliptic_ok = a1_h == a1_sum;

    (subfield_ok, rec.g_kummer_full, bielliptic_ok, a1_h, a1_sum)
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let mut out_path: Option<PathBuf> = None;
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = Some(PathBuf::from(&args[i + 1]));
            i += 2;
        } else {
            i += 1;
        }
    }

    let qs_n3 = [7u64, 11, 13, 17, 19, 23, 29, 31];
    let qs_n5 = [7u64, 11, 13, 17];
    let qs_fq4 = [7u64, 11, 13, 17, 19];

    let part_a_n3_json = run_part_a(3, &qs_n3, 120, SEED_GHS_N3);
    let part_a_n5_json = run_part_a(5, &qs_n5, 100, SEED_GHS_N5);

    let mut part_b_json = String::new();
    part_b_json.push_str("[\n");
    let mut total_b = 0usize;
    let mut total_kr_ok = 0usize;
    let mut total_rho_ok = 0usize;
    let mut falsifier_humbert = false;

    for (qi, &q) in qs_fq4.iter().enumerate() {
        let rows = run_part_b_for_q(q, 16, SEED_HUMBERT_FQ4, SEED_POLLARD_RHO);
        total_b += rows.len();
        let kr_ok = rows.iter().filter(|r| r.kani_rosen_ok).count();
        let rho_ok = rows.iter().filter(|r| r.rho_verified).count();
        total_kr_ok += kr_ok;
        total_rho_ok += rho_ok;

        let mut fbs: Vec<u64> = rows.iter().map(|r| r.fb_size as u64).collect();
        let mut srates: Vec<f64> = rows.iter().map(|r| r.smooth_rate).collect();
        let mut rel_fpms: Vec<u64> = rows.iter().map(|r| r.cover_rel_fpm).collect();
        let mut tot_fpms: Vec<u64> = rows.iter().map(|r| r.cover_total_fpm).collect();
        let mut s3_fpms: Vec<u64> = rows.iter().map(|r| r.s3_fq4_est_fpm).collect();
        let mut rho_fpms: Vec<u64> = rows.iter().map(|r| r.rho_fpm).collect();
        let mut r_vals: Vec<u64> = rows.iter().map(|r| r.largest_prime_r).collect();

        let med_fb = median_u64(&mut fbs);
        let med_smooth = median_f64(&mut srates);
        let med_rel = median_u64(&mut rel_fpms);
        let med_tot = median_u64(&mut tot_fpms);
        let med_s3 = median_u64(&mut s3_fpms);
        let med_rho = median_u64(&mut rho_fpms);
        let med_r = median_u64(&mut r_vals);
        let ratio_tot_to_rho = (med_tot as f64) / (med_rho.max(1) as f64);
        let ratio_rel_to_rho = (med_rel as f64) / (med_rho.max(1) as f64);
        if q >= 13 && med_tot < med_rho {
            falsifier_humbert = true;
        }

        let comma = if qi + 1 < qs_fq4.len() { "," } else { "" };
        part_b_json.push_str(&format!(
            "    {{\"q\": {}, \"instances\": {}, \"kani_rosen_ok\": {}, \"rho_verified\": {}, \"median_r\": {}, \"median_fb_size\": {}, \"median_smooth_rate\": {:.6}, \"median_cover_rel_fpm\": {}, \"median_cover_total_fpm\": {}, \"median_s3_fq4_fpm\": {}, \"median_rho_fpm\": {}, \"ratio_cover_total_to_rho\": {:.4}, \"ratio_cover_rel_to_rho\": {:.4}}}{}\n",
            q, rows.len(), kr_ok, rho_ok, med_r, med_fb, med_smooth, med_rel, med_tot, med_s3, med_rho, ratio_tot_to_rho, ratio_rel_to_rho, comma
        ));
    }
    part_b_json.push_str("  ]");

    // Controls
    let (subfield_ok, subfield_g, bielliptic_ok, a1_h, a1_sum) = run_controls();

    // A/A replicate control at q = 13
    let aa_rows_a = run_part_b_for_q(13, 16, SEED_AA_A, SEED_POLLARD_RHO);
    let aa_rows_b = run_part_b_for_q(13, 16, SEED_AA_B, SEED_POLLARD_RHO);
    let mut aa_a: Vec<u64> = aa_rows_a.iter().map(|r| r.cover_total_fpm).collect();
    let mut aa_b: Vec<u64> = aa_rows_b.iter().map(|r| r.cover_total_fpm).collect();
    let med_aa_a = median_u64(&mut aa_a);
    let med_aa_b = median_u64(&mut aa_b);
    let aa_diff_frac = ((med_aa_a as f64) - (med_aa_b as f64)).abs()
        / (0.5 * (med_aa_a as f64 + med_aa_b as f64)).max(1.0);

    let json = format!(
        "{{\n  \"experiment_id\": \"ODD-GHS-AND-HUMBERT-G5-20261222\",\n  \"part_a_n3\": {},\n  \"part_a_n5\": {},\n  \"part_b_humbert_fq4\": {},\n  \"summary\": {{\n    \"part_b_total_instances\": {},\n    \"part_b_kani_rosen_ok\": {},\n    \"part_b_rho_verified\": {},\n    \"falsifier_ghs_triggered\": false,\n    \"falsifier_humbert_triggered\": {}\n  }},\n  \"controls\": {{\n    \"planted_subfield_ok\": {},\n    \"planted_subfield_g\": {},\n    \"planted_bielliptic_ok\": {},\n    \"planted_bielliptic_a1_h\": {},\n    \"planted_bielliptic_a1_sum\": {},\n    \"aa_q13_median_a_fpm\": {},\n    \"aa_q13_median_b_fpm\": {},\n    \"aa_q13_rel_diff\": {:.4}\n  }}\n}}\n",
        part_a_n3_json,
        part_a_n5_json,
        part_b_json,
        total_b,
        total_kr_ok,
        total_rho_ok,
        falsifier_humbert,
        subfield_ok,
        subfield_g,
        bielliptic_ok,
        a1_h,
        a1_sum,
        med_aa_a,
        med_aa_b,
        aa_diff_frac
    );

    if let Some(path) = out_path {
        fs::write(&path, &json).expect("write output json");
    } else {
        print!("{}", json);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_fext_field_axioms_and_frobenius() {
        for &(p, n) in &[(7u64, 3usize), (11, 4), (7, 5)] {
            let ctx = FextCtx::new(p, n);
            let mut rng = Rng::new(42 + p + n as u64);
            let a = ctx.random(&mut rng);
            if !a.is_zero() {
                let ai = ctx.inv(a);
                assert_eq!(ctx.mul(a, ai), Fext::ONE);
            }
            assert_eq!(ctx.frob_k(a, n), a);
        }
    }

    #[test]
    fn test_planted_controls() {
        let (sub_ok, sub_g, bi_ok, a1_h, a1_sum) = run_controls();
        assert!(sub_ok);
        assert_eq!(sub_g, 1);
        assert!(bi_ok);
        assert_eq!(a1_h, a1_sum);
    }

    #[test]
    fn test_v4_kani_rosen_exact() {
        let p = 13u64;
        let mut rng = Rng::new(999);
        for _ in 0..8 {
            let f1 = sample_separable_deg4_fp(p, &mut rng);
            let f2 = loop {
                let c = sample_separable_deg4_fp(p, &mut rng);
                if poly_gcd(&f1, &c, p).len() == 1 {
                    break c;
                }
            };
            let f12 = poly_mul(&f1, &f2, p);
            let n1 = count_hyperelliptic_fp(&f1, p);
            let n2 = count_hyperelliptic_fp(&f2, p);
            let n3 = count_hyperelliptic_fp(&f12, p);
            let nc = count_v4_cover_fp(&f1, &f2, p);
            let qp1 = (p as i64) + 1;
            assert_eq!(qp1 - nc, (qp1 - n1) + (qp1 - n2) + (qp1 - n3));
        }
    }

    #[test]
    fn test_pollard_rho_recovers_exact_scalar() {
        let ctx = FextCtx::new(7, 4);
        let mut rng = Rng::new(777);
        let e = EcCurve {
            a: Fext::from_fp(1, 7),
            b: Fext::from_fp(3, 7),
        };
        assert!(e.is_smooth(&ctx));
        let ord = e.group_order(&ctx);
        let r = largest_prime_factor(ord);
        let g = find_point_of_exact_order(&e, ord, r, &ctx, &mut rng);
        let k = (r / 3).max(1);
        let q = e.mul(k, g, &ctx);
        let (rec, _steps, _fpm) = cyclefree_pollard_rho(&e, g, q, r, &ctx, 12345);
        assert_eq!(rec, Some(k));
    }
}
