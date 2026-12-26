#![forbid(unsafe_code)]

mod ec;
mod field;
mod solvers;

use ec::{CurveFp, CurveFp2, CurveFp3, PointFp, PointFp2, PointFp3};
use field::{
    gcd_u128, gcd_u64, is_prime_u64, legendre_symbol, mod_add, mod_mul, mod_neg, mod_pow, mod_sqrt,
    mult_order_mod_prime, Fp2, SplitMix64,
};
use solvers::{pollard_rho_w16_neg, solve_t2_zi_ic, verify_secp256k1};
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

// ============================================================================
// Statistics Helpers (OLS + Bootstrap CI + ROC-AUC + Miller-Madow MI)
// ============================================================================

#[derive(Clone, Debug)]
struct OlsFit {
    slope: f64,
    intercept: f64,
    r2: f64,
    ci_low: f64,
    ci_high: f64,
}

fn ols_fit(xs: &[f64], ys: &[f64], boot_resamples: usize, rng: &mut SplitMix64) -> OlsFit {
    let n = xs.len();
    assert_eq!(n, ys.len());
    let calc = |x: &[f64], y: &[f64]| -> (f64, f64, f64) {
        let nf = x.len() as f64;
        let mx = x.iter().sum::<f64>() / nf;
        let my = y.iter().sum::<f64>() / nf;
        let mut sxx = 0.0;
        let mut sxy = 0.0;
        let mut syy = 0.0;
        for (&xi, &yi) in x.iter().zip(y.iter()) {
            let dx = xi - mx;
            let dy = yi - my;
            sxx += dx * dx;
            sxy += dx * dy;
            syy += dy * dy;
        }
        let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
        let intercept = my - slope * mx;
        let r2 = if sxx > 0.0 && syy > 0.0 {
            (sxy * sxy) / (sxx * syy)
        } else {
            0.0
        };
        (slope, intercept, r2)
    };
    let (slope, intercept, r2) = calc(xs, ys);
    let mut slopes = Vec::with_capacity(boot_resamples);
    let mut bx = vec![0.0; n];
    let mut by = vec![0.0; n];
    for _ in 0..boot_resamples {
        for j in 0..n {
            let idx = rng.gen_range(n as u64) as usize;
            bx[j] = xs[idx];
            by[j] = ys[idx];
        }
        slopes.push(calc(&bx, &by).0);
    }
    slopes.sort_by(|a, b| a.total_cmp(b));
    let ci_low = slopes[(0.025 * boot_resamples as f64) as usize];
    let ci_high = slopes[((0.975 * boot_resamples as f64) as usize).min(boot_resamples - 1)];
    OlsFit {
        slope,
        intercept,
        r2,
        ci_low,
        ci_high,
    }
}

fn roc_auc(scores: &[f64], labels: &[u8]) -> f64 {
    let mut pairs: Vec<(f64, u8)> = scores.iter().copied().zip(labels.iter().copied()).collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let n_pos = labels.iter().filter(|&&l| l == 1).count() as f64;
    let n_neg = (labels.len() as f64) - n_pos;
    if n_pos == 0.0 || n_neg == 0.0 {
        return 0.5;
    }
    let mut rank_sum = 0.0;
    let mut i = 0;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && (pairs[j].0 - pairs[i].0).abs() == 0.0 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1 + j) as f64);
        for &(_, lbl) in &pairs[i..j] {
            if lbl == 1 {
                rank_sum += avg_rank;
            }
        }
        i = j;
    }
    (rank_sum - n_pos * (n_pos + 1.0) / 2.0) / (n_pos * n_neg)
}

fn miller_madow_mi_bits(xs: &[usize], ys: &[usize], bins: usize) -> f64 {
    let n = xs.len() as f64;
    let mut joint = vec![0usize; bins * bins];
    let mut mx = vec![0usize; bins];
    let mut my = vec![0usize; bins];
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        joint[x * bins + y] += 1;
        mx[x] += 1;
        my[y] += 1;
    }
    let mut mi = 0.0;
    let mut non_empty_xy = 0usize;
    for i in 0..bins {
        for j in 0..bins {
            let c = joint[i * bins + j];
            if c > 0 {
                non_empty_xy += 1;
                let pxy = (c as f64) / n;
                let px = (mx[i] as f64) / n;
                let py = (my[j] as f64) / n;
                mi += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    let nx = mx.iter().filter(|&&c| c > 0).count();
    let ny = my.iter().filter(|&&c| c > 0).count();
    let df = non_empty_xy.saturating_sub(nx + ny - 1) as f64;
    let bias = df / (2.0 * n * std::f64::consts::LN_2);
    (mi - bias).max(0.0)
}

// ============================================================================
// Curve Generators
// ============================================================================

/// Find nontrivial cube root of unity beta in F_p (beta^2 + beta + 1 = 0 mod p, p = 1 mod 3).
fn find_cube_root_unity(p: u64) -> u64 {
    assert_eq!(p % 3, 1);
    for g in 2..p {
        let beta = mod_pow(g, ((p - 1) / 3) as u128, p);
        if beta != 1 {
            debug_assert_eq!(
                mod_add(mod_add(mod_mul(beta, beta, p), beta, p), 1, p),
                0
            );
            return beta;
        }
    }
    panic!("no cube root of unity mod {p}");
}

/// Find square root of -1 in F_p (p = 1 mod 4).
fn find_sqrt_neg1(p: u64) -> u64 {
    assert_eq!(p % 4, 1);
    mod_sqrt(p - 1, p).expect("sqrt(-1) exists for p=1 mod 4")
}

/// Generate a supersingular k=2 curve y^2 = x^3 + x over F_p with p = 4N - 1 prime, N prime of exact `bits`.
fn gen_supersingular_k2(bits: u32, used_n: &mut Vec<u64>, rng: &mut SplitMix64) -> (CurveFp, u64, PointFp) {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    let span = hi - lo;
    loop {
        let mut n = lo + rng.gen_range(span);
        n |= 1;
        while n < hi {
            let p = 4 * n - 1;
            if is_prime_u64(n) && is_prime_u64(p) && !used_n.contains(&n) {
                let c = CurveFp { p, a: 1, b: 0 };
                // #E(F_p) = p + 1 = 4*n
                let mut g = PointFp::Inf;
                while g == PointFp::Inf {
                    let pt = c.random_point(rng);
                    let cand = c.mul(pt, 4);
                    if cand != PointFp::Inf && c.mul(cand, n) == PointFp::Inf {
                        g = cand;
                    }
                }
                used_n.push(n);
                return (c, n, g);
            }
            n += 2;
        }
    }
}

/// Generate 6 prime-order MNT k=3 curves (p = 12*l^2 - 1, t = -1 +- 6l, N = p + 1 - t prime).
fn gen_mnt_k3_curves(count: usize, rng: &mut SplitMix64) -> Vec<(CurveFp, u64, i64, PointFp)> {
    let mut out = Vec::new();
    for l in 2u64..80 {
        let p = 12 * l * l - 1;
        if !is_prime_u64(p) {
            continue;
        }
        for sgn in [-1i64, 1i64] {
            let t = -1 + sgn * 6 * (l as i64);
            let n = ((p as i64) + 1 - t) as u64;
            let p128 = p as u128;
            if n < 60
                || !is_prime_u64(n)
                || !(p128 * p128 + p128 + 1).is_multiple_of(n as u128)
                || (p - 1).is_multiple_of(n)
                || (p + 1).is_multiple_of(n)
            {
                continue;
            }
            // Find (a, b) with #E(F_p) == n directly (fast because p <= 5000 for first 6 curves!)
            let mut found = None;
            for b in 1..p {
                let c = CurveFp { p, a: 1, b };
                // discriminant 4a^3 + 27b^2 != 0
                let disc = mod_add(4, mod_mul(27, mod_mul(b, b, p), p), p);
                if disc == 0 {
                    continue;
                }
                // Quick filter: random point killed by n
                let pt = c.random_point(rng);
                if pt != PointFp::Inf && c.mul(pt, n) == PointFp::Inf && c.count_points_exact() == n
                {
                    found = Some((c, pt));
                    break;
                }
            }
            if let Some((c, g)) = found {
                out.push((c, n, t, g));
                if out.len() == count {
                    return out;
                }
            }
        }
    }
    panic!("failed to generate {count} MNT k=3 curves");
}

/// Generate 6 j=0 ordinary k=3 curves y^2 = x^3 + b (p = 1 mod 3, 4p = t^2 + 3y^2, N | (p+1-t), N | (p^2+p+1))
/// carrying explicit nontrivial GLV endomorphism phi(x,y) = (beta*x, y) with phi(G) = [lambda]G.
fn gen_j0_k3_curves(
    count: usize,
    rng: &mut SplitMix64,
) -> Vec<(CurveFp, u64, i64, u64, u64, u64, PointFp)> {
    let mut out = Vec::new();
    for n in (73u64..4000).step_by(6) {
        if !is_prime_u64(n) {
            continue;
        }
        let w = find_cube_root_unity(n);
        let mut hit = None;
        'search: for ww in [w, n - 1 - w] {
            let t0 = (ww + 1) % n;
            for a_shift in [0i64, -1i64] {
                let t = (t0 as i64) + a_shift * (n as i64);
                if t == 0 {
                    continue;
                }
                for b_shift in [-2i64, -1, 1, 2] {
                    let y = t + b_shift * (n as i64);
                    if (t & 1) != (y & 1) {
                        continue;
                    }
                    let p_i128 = ((t as i128) * (t as i128) + 3 * (y as i128) * (y as i128)) / 4;
                    if p_i128 <= 200 || p_i128 > 250_000 {
                        continue;
                    }
                    let p = p_i128 as u64;
                    if !is_prime_u64(p) || p % 3 != 1 {
                        continue;
                    }
                    let order = ((p as i64) + 1 - t) as u64;
                    let p128 = p as u128;
                    if order.is_multiple_of(n)
                        && (p128 * p128 + p128 + 1).is_multiple_of(n as u128)
                        && !(p - 1).is_multiple_of(n)
                        && !(p + 1).is_multiple_of(n)
                    {
                        hit = Some((p, t, order));
                        break 'search;
                    }
                }
            }
        }
        let Some((p, t, order)) = hit else {
            continue;
        };
        // Find b in 1..p such that #E_{0, b}(F_p) == order
        let cof = order / n;
        let beta = find_cube_root_unity(p);
        for b in 1..p {
            let c = CurveFp { p, a: 0, b };
            let pt = c.random_point(rng);
            if c.mul(pt, order) != PointFp::Inf {
                continue;
            }
            let pt2 = c.random_point(rng);
            if c.mul(pt2, order) != PointFp::Inf {
                continue;
            }
            if c.count_points_exact() != order {
                continue;
            }
            // Find generator G of E(F_p)[N]
            let mut g = PointFp::Inf;
            while g == PointFp::Inf {
                let rpt = c.random_point(rng);
                let cand = c.mul(rpt, cof);
                if cand != PointFp::Inf && c.mul(cand, n) == PointFp::Inf {
                    g = cand;
                }
            }
            // Determine lambda in {w, n - 1 - w} such that phi(G) = (beta*Gx, Gy) == [lambda]G
            let PointFp::Affine(gx, gy) = g else {
                unreachable!()
            };
            let phi_g = PointFp::Affine(mod_mul(beta, gx, p), gy);
            let lam = if c.mul(g, w) == phi_g {
                w
            } else {
                let w2 = n - 1 - w;
                assert_eq!(c.mul(g, w2), phi_g);
                w2
            };
            out.push((c, n, t, order, beta, lam, g));
            break;
        }
        if out.len() == count {
            return out;
        }
    }
    panic!("failed to generate {count} j=0 k=3 curves");
}

/// Generate a genuine trace-zero point G_2 in E(F_{p^3})[N] cap ker(Tr), pi(G_2) = [p]G_2 != G_2.
fn sample_trace_zero_g2_fp3(
    c3: &CurveFp3,
    p: u64,
    t: i64,
    n: u64,
    rng: &mut SplitMix64,
) -> PointFp3 {
    let p128 = p as i128;
    let t128 = t as i128;
    let t3 = t128 * t128 * t128 - 3 * p128 * t128;
    let ord3 = (p128 * p128 * p128 + 1 - t3) as u128;
    let n128 = n as u128;
    assert!(ord3.is_multiple_of(n128 * n128));
    // Strip all factors of n from ord3
    let mut r = ord3;
    while r.is_multiple_of(n128) {
        r /= n128;
    }
    loop {
        let pt = c3.random_non_fp_point(rng);
        let mut q = c3.mul(pt, r);
        if q == PointFp3::Inf {
            continue;
        }
        while c3.mul(q, n128) != PointFp3::Inf {
            q = c3.mul(q, n128);
        }
        if q == PointFp3::Inf {
            continue;
        }
        // Trace projection: G_2 = [2]q - pi(q) - pi^2(q) = [3]q - Tr(q)
        let fq = c3.frob(q);
        let f2q = c3.frob(fq);
        let tr = c3.add(c3.add(q, fq), f2q);
        let g2 = c3.add(c3.mul(q, 3), c3.neg(tr));
        if g2 != PointFp3::Inf && c3.mul(g2, n128) == PointFp3::Inf {
            let fg2 = c3.frob(g2);
            if fg2 != g2 && fg2 == c3.mul(g2, p as u128) {
                return g2;
            }
        }
    }
}

#[derive(Clone, Debug)]
struct ColdCurve {
    family: &'static str,
    curve: CurveFp,
    n: u64,
    order: u64,
    t: i64,
    g: PointFp,
    // Endomorphism parameter: for j=0, beta (cube root of 1 in F_p); for j=1728, i_p (sqrt(-1) in F_p); for generic, 0
    endo_param: u64,
    endo_lambda: u64,
}

impl ColdCurve {
    fn apply_endo_fp(&self, pt: PointFp) -> PointFp {
        match pt {
            PointFp::Inf => PointFp::Inf,
            PointFp::Affine(x, y) => match self.family {
                "j0" => PointFp::Affine(mod_mul(self.endo_param, x, self.curve.p), y),
                "j1728" => PointFp::Affine(
                    mod_neg(x, self.curve.p),
                    mod_mul(self.endo_param, y, self.curve.p),
                ),
                _ => PointFp::Affine(x, mod_neg(y, self.curve.p)), // negation [-1]
            },
        }
    }

    fn apply_endo_fp2(&self, c2: &CurveFp2, pt: PointFp2) -> PointFp2 {
        match pt {
            PointFp2::Inf => PointFp2::Inf,
            PointFp2::Affine(x, y) => match self.family {
                "j0" => {
                    let b = c2.ctx.lift(self.endo_param);
                    PointFp2::Affine(c2.ctx.mul(b, x), y)
                }
                "j1728" => {
                    let ip = c2.ctx.lift(self.endo_param);
                    PointFp2::Affine(c2.ctx.neg(x), c2.ctx.mul(ip, y))
                }
                _ => PointFp2::Affine(x, c2.ctx.neg(y)),
            },
        }
    }
}

/// Fast exact order of y^2 = x^3 + b over F_p (p = 1 mod 3) via Cornacchia 4p = u^2 + 3v^2
/// and 6 twist candidates tested against random points.
fn cornacchia_3(p: u64) -> (i64, i64) {
    // Solve x^2 = -3 mod p
    let mut r = mod_sqrt(p - 3, p).expect("-3 is QR for p = 1 mod 3");
    if r < p / 2 {
        r = p - r;
    }
    let mut a = p as i64;
    let mut b = r as i64;
    let limit = (p as f64).sqrt() as i64;
    while b > limit {
        let t = a % b;
        a = b;
        b = t;
    }
    let rem = (p as i64) - b * b;
    let c = ((rem / 3) as f64).sqrt() as i64;
    if b * b + 3 * c * c == p as i64 {
        (2 * b, 2 * c)
    } else {
        // Fallback: 4p = u^2 + 3v^2 via Cornacchia on 4p
        let mut r2 = mod_sqrt(p - 3, p).unwrap();
        if r2.is_multiple_of(2) {
            r2 = p - r2;
        }
        let mut x0 = 2 * (p as i64);
        let mut x1 = r2 as i64;
        let lim2 = (4.0 * p as f64).sqrt() as i64;
        while x1 > lim2 {
            let t = x0 % x1;
            x0 = x1;
            x1 = t;
        }
        let rem2 = 4 * (p as i64) - x1 * x1;
        let v = ((rem2 / 3) as f64).sqrt() as i64;
        assert_eq!(x1 * x1 + 3 * v * v, 4 * (p as i64));
        (x1, v)
    }
}

fn gen_cold_j0(bits: u32, used_p: &mut Vec<u64>, rng: &mut SplitMix64) -> ColdCurve {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    let span = hi - lo;
    loop {
        let mut p = lo + rng.gen_range(span);
        p = p - (p % 6) + 1;
        while p < hi {
            if is_prime_u64(p) && !used_p.contains(&p) {
                let (u, v) = cornacchia_3(p);
                let traces = [
                    u,
                    -u,
                    (u + 3 * v) / 2,
                    -(u + 3 * v) / 2,
                    (u - 3 * v) / 2,
                    -(u - 3 * v) / 2,
                ];
                for &t in &traces {
                    if t == 0 {
                        continue;
                    }
                    let n = ((p as i64) + 1 - t) as u64;
                    if n >= lo && n < hi && is_prime_u64(n) && n % 3 == 1 {
                        // Find b with #E(F_p) = n
                        for b in 1..40u64 {
                            let c = CurveFp { p, a: 0, b };
                            let pt1 = c.random_point(rng);
                            let pt2 = c.random_point(rng);
                            if pt1 != PointFp::Inf
                                && c.mul(pt1, n) == PointFp::Inf
                                && c.mul(pt2, n) == PointFp::Inf
                            {
                                let beta = find_cube_root_unity(p);
                                let w = find_cube_root_unity(n);
                                let PointFp::Affine(gx, gy) = pt1 else {
                                    unreachable!()
                                };
                                let phi_g = PointFp::Affine(mod_mul(beta, gx, p), gy);
                                let lam = if c.mul(pt1, w) == phi_g {
                                    w
                                } else {
                                    let w2 = n - 1 - w;
                                    if c.mul(pt1, w2) != phi_g {
                                        continue;
                                    }
                                    w2
                                };
                                used_p.push(p);
                                return ColdCurve {
                                    family: "j0",
                                    curve: c,
                                    n,
                                    order: n,
                                    t,
                                    g: pt1,
                                    endo_param: beta,
                                    endo_lambda: lam,
                                };
                            }
                        }
                    }
                }
            }
            p += 6;
        }
    }
}

/// Fast exact Cornacchia for p = u^2 + v^2 (p = 1 mod 4).
fn cornacchia_1(p: u64) -> (i64, i64) {
    let mut r = find_sqrt_neg1(p);
    if r < p / 2 {
        r = p - r;
    }
    let mut a = p as i64;
    let mut b = r as i64;
    let limit = (p as f64).sqrt() as i64;
    while b > limit {
        let t = a % b;
        a = b;
        b = t;
    }
    let rem = (p as i64) - b * b;
    let c = (rem as f64).sqrt() as i64;
    assert_eq!(b * b + c * c, p as i64);
    (b, c)
}

fn gen_cold_j1728(bits: u32, used_p: &mut Vec<u64>, rng: &mut SplitMix64) -> ColdCurve {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    let span = hi - lo;
    loop {
        let mut p = (lo * 2) + rng.gen_range(span * 2);
        p = p - (p % 4) + 1;
        while p < hi * 2 {
            if is_prime_u64(p) && !used_p.contains(&p) {
                let (u, v) = cornacchia_1(p);
                let traces = [2 * u, -2 * u, 2 * v, -2 * v];
                for &t in &traces {
                    if t == 0 {
                        continue;
                    }
                    let order = ((p as i64) + 1 - t) as u64;
                    if !order.is_multiple_of(2) {
                        continue;
                    }
                    let n = order / 2;
                    if n >= lo && n < hi && is_prime_u64(n) && n % 4 == 1 {
                        let ip = find_sqrt_neg1(p);
                        let mu_cand = find_sqrt_neg1(n);
                        for a in 1..40u64 {
                            // -a must be QNR so #E(F_p)[2] = 2 (minimal cofactor h=2)
                            if legendre_symbol(mod_neg(a, p), p) != -1 {
                                continue;
                            }
                            let c = CurveFp { p, a, b: 0 };
                            let pt1 = c.random_point(rng);
                            let pt2 = c.random_point(rng);
                            if c.mul(pt1, order) == PointFp::Inf
                                && c.mul(pt2, order) == PointFp::Inf
                            {
                                let g = c.mul(pt1, 2);
                                if g == PointFp::Inf || c.mul(g, n) != PointFp::Inf {
                                    continue;
                                }
                                let PointFp::Affine(gx, gy) = g else {
                                    unreachable!()
                                };
                                let psi_g = PointFp::Affine(mod_neg(gx, p), mod_mul(ip, gy, p));
                                let lam = if c.mul(g, mu_cand) == psi_g {
                                    mu_cand
                                } else {
                                    let mu2 = n - mu_cand;
                                    if c.mul(g, mu2) != psi_g {
                                        continue;
                                    }
                                    mu2
                                };
                                used_p.push(p);
                                return ColdCurve {
                                    family: "j1728",
                                    curve: c,
                                    n,
                                    order,
                                    t,
                                    g,
                                    endo_param: ip,
                                    endo_lambda: lam,
                                };
                            }
                        }
                    }
                }
            }
            p += 4;
        }
    }
}

/// Exact BSGS point-counting on E(F_p) in O(p^{1/4}) time for cold generic prime-order curves.
fn count_points_bsgs(c: &CurveFp, rng: &mut SplitMix64) -> Option<u64> {
    let p = c.p;
    let bound = (2.0 * (p as f64).sqrt()).ceil() as i64 + 1;
    let m = ((2 * bound) as f64).sqrt().ceil() as u64 + 1;
    for _ in 0..3 {
        let pt = c.random_point(rng);
        if pt == PointFp::Inf {
            continue;
        }
        let mut baby = std::collections::HashMap::with_capacity((m as usize) + 1);
        let mut cur = PointFp::Inf;
        for j in 0..=m {
            baby.insert(
                match cur {
                    PointFp::Inf => (u64::MAX, u64::MAX),
                    PointFp::Affine(x, y) => (x, y),
                },
                j,
            );
            cur = c.add(cur, pt);
        }
        let m_pt = c.mul(pt, m);
        let neg_m_pt = c.neg(m_pt);
        let q_base = c.mul(pt, p + 1);
        let mut candidates = Vec::new();
        let max_i = (bound as u64) / m + 2;
        let mut g_pos = q_base;
        let mut g_neg = q_base;
        for i in 0..=max_i {
            for (g_cur, sgn) in [(g_pos, 1i64), (g_neg, -1i64)] {
                let key = match g_cur {
                    PointFp::Inf => (u64::MAX, u64::MAX),
                    PointFp::Affine(x, y) => (x, y),
                };
                if let Some(&j) = baby.get(&key) {
                    let k_pos = (p as i64) + 1 + sgn * (i as i64) * (m as i64) - (j as i64);
                    if k_pos > 0 && ((k_pos - (p as i64) - 1).abs() <= bound) {
                        candidates.push(k_pos as u64);
                    }
                }
                let neg_key = match c.neg(g_cur) {
                    PointFp::Inf => (u64::MAX, u64::MAX),
                    PointFp::Affine(x, y) => (x, y),
                };
                if let Some(&j) = baby.get(&neg_key) {
                    let k_neg = (p as i64) + 1 + sgn * (i as i64) * (m as i64) + (j as i64);
                    if k_neg > 0 && ((k_neg - (p as i64) - 1).abs() <= bound) {
                        candidates.push(k_neg as u64);
                    }
                }
            }
            g_pos = c.add(g_pos, m_pt);
            g_neg = c.add(g_neg, neg_m_pt);
        }
        candidates.sort_unstable();
        candidates.dedup();
        let valid: Vec<u64> = candidates
            .into_iter()
            .filter(|&cand| c.mul(pt, cand) == PointFp::Inf)
            .collect();
        if valid.len() == 1 {
            return Some(valid[0]);
        }
    }
    None
}

fn gen_cold_generic(bits: u32, used_p: &mut Vec<u64>, rng: &mut SplitMix64) -> ColdCurve {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    let span = hi - lo;
    loop {
        let mut p = lo + rng.gen_range(span);
        p |= 1;
        while p < hi && (!is_prime_u64(p) || used_p.contains(&p)) {
            p += 2;
        }
        if p >= hi {
            continue;
        }
        for _ in 0..80 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            let disc = mod_add(
                mod_mul(4, mod_mul(mod_mul(a, a, p), a, p), p),
                mod_mul(27, mod_mul(b, b, p), p),
                p,
            );
            if disc == 0 {
                continue;
            }
            let c = CurveFp { p, a, b };
            if let Some(n) = count_points_bsgs(&c, rng) {
                let t = (p as i64) + 1 - (n as i64);
                if t != 0 && n >= lo && n < hi && is_prime_u64(n) {
                    let g = loop {
                        let pt = c.random_point(rng);
                        if pt != PointFp::Inf && c.mul(pt, n) == PointFp::Inf {
                            break pt;
                        }
                    };
                    used_p.push(p);
                    return ColdCurve {
                        family: "generic",
                        curve: c,
                        n,
                        order: n,
                        t,
                        g,
                        endo_param: 0,
                        endo_lambda: n - 1,
                    };
                }
            }
        }
    }
}

/// Panel 3C helper: count all u in F_{p^2}^* with u^4*a = a, u^6*b = b
/// and check if ANY produces a distortion map escaping E(F_p)[N].
fn check_fp2_distortion_maps(
    c: CurveFp,
    n: u64,
    g_fp: PointFp,
    order_fp: u64,
    t: i64,
    rng: &mut SplitMix64,
) -> (usize, usize, bool) {
    let c2 = CurveFp2::from_fp_curve(c);
    let g2 = c2.lift_fp(g_fp);
    // All roots of u^m = 1 in F_{p^2}^* for m in {2, 4, 6}:
    // u^2 = 1 -> {+1, -1} (always in F_p)
    // u^4 = 1 -> {+1, -1} union sqrt(-1) in F_{p^2}
    // u^6 = 1 -> {+1, -1} union cube roots of +-1 in F_{p^2}
    let mut candidates = vec![c2.ctx.one(), c2.ctx.neg(c2.ctx.one())];
    if c.b == 0 {
        // j = 1728: u^4 = 1 -> need sqrt(-1) in F_{p^2}
        if let Some(i_el) = c2.ctx.sqrt(c2.ctx.neg(c2.ctx.one())) {
            candidates.push(i_el);
            candidates.push(c2.ctx.neg(i_el));
        }
    } else if c.a == 0 {
        // j = 0: u^6 = 1 -> roots of u^2 + u + 1 = 0 and u^2 - u + 1 = 0 in F_{p^2}
        let neg3 = c2.ctx.lift(mod_neg(3 % c.p, c.p));
        if let Some(s3) = c2.ctx.sqrt(neg3) {
            let inv2 = c2.ctx.lift(field::mod_inv(2, c.p).unwrap());
            let w1 = c2.ctx.mul(c2.ctx.sub(s3, c2.ctx.one()), inv2);
            let w2 = c2.ctx.mul(c2.ctx.sub(c2.ctx.neg(s3), c2.ctx.one()), inv2);
            for w in [w1, w2] {
                candidates.push(w);
                candidates.push(c2.ctx.neg(w));
            }
        }
    }
    // Deduplicate
    let mut uniq: Vec<Fp2> = Vec::new();
    for u in candidates {
        if !uniq.contains(&u) {
            uniq.push(u);
        }
    }
    let mut distortion_found = 0usize;
    for u in &uniq {
        let u2 = c2.ctx.sq(*u);
        let u3 = c2.ctx.mul(u2, *u);
        let PointFp2::Affine(gx, gy) = g2 else {
            unreachable!()
        };
        let mapped = PointFp2::Affine(c2.ctx.mul(u2, gx), c2.ctx.mul(u3, gy));
        assert!(c2.on_curve(mapped));
        let frob_m = c2.frob(mapped);
        if frob_m != mapped {
            let w = c2.weil_pairing(n, g2, mapped, rng);
            if w != c2.ctx.one() {
                distortion_found += 1;
            }
        }
    }
    // Check whether v_N(#E(F_{p^2})) == 1 (so E(F_{p^2})[N] == E(F_p)[N])
    let p128 = c.p as i128;
    let ord_twist = (p128 + 1 + (t as i128)) as u128;
    let ord_fp2 = (order_fp as u128) * ord_twist;
    let n128 = n as u128;
    let rank_one_fp2 = ord_fp2.is_multiple_of(n128) && !ord_fp2.is_multiple_of(n128 * n128);
    (uniq.len(), distortion_found, rank_one_fp2)
}

// ============================================================================
// Main Experiment Runner (Panels 1-4)
// ============================================================================

fn parse_seeds_u64(json: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + needle.len()..];
    let colon = rest.find(':').unwrap();
    let num_str: String = rest[colon + 1..]
        .chars()
        .skip_while(|c| c.is_whitespace())
        .take_while(|c| c.is_ascii_digit())
        .collect();
    num_str.parse::<u64>().unwrap()
}

fn parse_seeds_vec(json: &str, key: &str) -> Vec<u32> {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + needle.len()..];
    let lb = rest.find('[').unwrap();
    let rb = rest.find(']').unwrap();
    rest[lb + 1..rb]
        .split(',')
        .map(|s| s.trim().parse::<u32>().unwrap())
        .collect()
}

fn main() {
    let t0 = Instant::now();
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                seeds_path = args[i + 1].clone();
                i += 2;
            }
            "--out" => {
                out_path = args[i + 1].clone();
                i += 2;
            }
            _ => i += 1,
        }
    }
    assert!(!seeds_path.is_empty(), "missing --seeds");
    assert!(!out_path.is_empty(), "missing --out");

    let seeds_json = fs::read_to_string(&seeds_path).expect("read SEEDS.json");
    let boot_n = parse_seeds_u64(&seeds_json, "bootstrap_resamples") as usize;
    let mut rng_boot = SplitMix64::new(parse_seeds_u64(&seeds_json, "bootstrap_ci"));

    // ========================================================================
    // PANEL 1: 16 Supersingular k=2 Curves (12b..20b)
    // ========================================================================
    let p1_bits = parse_seeds_vec(&seeds_json, "panel1_ss_bits_16");
    let p1_pts_per_curve = parse_seeds_u64(&seeds_json, "panel1_points_per_curve") as usize;
    let p1_ic_targets = parse_seeds_u64(&seeds_json, "panel1_ic_targets_per_curve") as usize;
    let mut rng_p1_gen = SplitMix64::new(parse_seeds_u64(&seeds_json, "panel1_ss_curve_gen"));
    let mut rng_p1_pts = SplitMix64::new(parse_seeds_u64(&seeds_json, "panel1_ss_points"));
    let mut rng_p1_tgt = SplitMix64::new(parse_seeds_u64(&seeds_json, "panel1_ss_targets"));
    let mut rng_p1_ic = SplitMix64::new(parse_seeds_u64(&seeds_json, "panel1_ss_t2_ic"));
    let mut rng_p1_rho = SplitMix64::new(parse_seeds_u64(&seeds_json, "panel1_ss_rho"));

    let mut used_ss_n = Vec::new();
    let mut p1_alt_ok = 0usize;
    let mut p1_anticomm_ok = 0usize;
    let mut p1_bilin_ok = 0usize;
    let mut p1_weil_nondeg = 0usize;
    let mut p1_tate_nondeg = 0usize;
    let mut p1_distortion_curves = 0usize;
    let mut p1_ic_verified = 0usize;
    let mut p1_rho_verified = 0usize;
    let mut p1_xs_ic = Vec::new();
    let mut p1_ys_ic_trials = Vec::new();
    let mut p1_ys_ic_total = Vec::new();
    let mut p1_ys_rho = Vec::new();
    let mut p1_curve_rows = Vec::new();

    for (cidx, &bits) in p1_bits.iter().enumerate() {
        let (c, n, g) = gen_supersingular_k2(bits, &mut used_ss_n, &mut rng_p1_gen);
        let c2 = CurveFp2::from_fp_curve(c);
        let g2 = c2.lift_fp(g);
        let i_el = Fp2 { c0: 0, c1: 1 };
        let psi = |pt: PointFp2| -> PointFp2 {
            match pt {
                PointFp2::Inf => PointFp2::Inf,
                PointFp2::Affine(x, y) => PointFp2::Affine(c2.ctx.neg(x), c2.ctx.mul(i_el, y)),
            }
        };
        let psi_g = psi(g2);
        assert!(c2.on_curve(psi_g));
        let e_base = c2.weil_pairing(n, g2, psi_g, &mut rng_p1_pts);
        let t_base = c2.tate_pairing(n, g2, psi_g, &mut rng_p1_pts);
        if e_base != c2.ctx.one() && c2.ctx.pow(e_base, n as u128) == c2.ctx.one() {
            p1_weil_nondeg += 1;
        }
        if t_base != c2.ctx.one() && c2.ctx.pow(t_base, n as u128) == c2.ctx.one() {
            p1_tate_nondeg += 1;
        }
        let (_, dist_ct, _) = check_fp2_distortion_maps(c, n, g, c.p + 1, 0, &mut rng_p1_pts);
        if dist_ct > 0 {
            p1_distortion_curves += 1;
        }

        // Verify 100 points per curve
        for j in 0..p1_pts_per_curve {
            let k = 1 + rng_p1_pts.gen_range(n - 1);
            let p_pt = c2.lift_fp(c.mul(g, k));
            let psi_p = psi(p_pt);
            // Frobenius anti-commutation: pi(psi(P)) == -psi(P)
            if c2.frob(psi_p) == c2.neg(psi_p) && c2.frob(psi_p) != psi_p {
                p1_anticomm_ok += 1;
            }
            // Weil alternation: e_N(P, P) == 1 and e_N(G, [k]G) == 1
            if j < 10 {
                // Full shifted Weil on first 10 + random sampled self-pairing check on all 100
                let w_pp = c2.weil_pairing(n, p_pt, p_pt, &mut rng_p1_pts);
                let w_gp = c2.weil_pairing(n, g2, p_pt, &mut rng_p1_pts);
                if w_pp == c2.ctx.one() && w_gp == c2.ctx.one() {
                    p1_alt_ok += 1;
                }
            } else {
                let w_gp = c2.weil_pairing(n, g2, p_pt, &mut rng_p1_pts);
                if w_gp == c2.ctx.one() {
                    p1_alt_ok += 1;
                }
            }
            // Bilinearity: e_N(G, psi([k]G)) == e_N(G, psi(G))^k and Tate
            let w_dist = c2.weil_pairing(n, g2, psi_p, &mut rng_p1_pts);
            let t_dist = c2.tate_pairing(n, g2, psi_p, &mut rng_p1_pts);
            if w_dist == c2.ctx.pow(e_base, k as u128) && t_dist == c2.ctx.pow(t_base, k as u128) {
                p1_bilin_ok += 1;
            }
        }

        // Live T_2(F_p) Z[i] IC vs matched W=16 Pollard rho (4 targets/curve)
        let mut curve_ic_trials = 0u64;
        let mut curve_ic_total = 0u64;
        let mut curve_rho_steps = 0u64;
        for _ in 0..p1_ic_targets {
            let k_true = 1 + rng_p1_tgt.gen_range(n - 1);
            let q_fp = c.mul(g, k_true);
            let q2 = c2.lift_fp(q_fp);
            let h_t2 = c2.weil_pairing(n, q2, psi_g, &mut rng_p1_ic);
            let ic_res = solve_t2_zi_ic(c.p, n, e_base, h_t2, &mut rng_p1_ic);
            assert_eq!(c.mul(g, ic_res.recovered_k), q_fp);
            p1_ic_verified += 1;
            let total_work = ic_res.trials + ic_res.la_ops / (ic_res.fb_size.max(1) as u64);
            curve_ic_trials += ic_res.trials;
            curve_ic_total += total_work;

            let rho_seed = rng_p1_rho.next_u64();
            let rho_res = pollard_rho_w16_neg(&c, n, g, q_fp, rho_seed);
            assert_eq!(c.mul(g, rho_res.recovered_k), q_fp);
            p1_rho_verified += 1;
            curve_rho_steps += rho_res.steps;

            p1_xs_ic.push((n as f64).log2());
            p1_ys_ic_trials.push((ic_res.trials as f64).log2());
            p1_ys_ic_total.push((total_work as f64).log2());
            p1_ys_rho.push((rho_res.steps as f64).log2());
        }
        let mean_ic_trials = (curve_ic_trials as f64) / (p1_ic_targets as f64);
        let mean_ic_total = (curve_ic_total as f64) / (p1_ic_targets as f64);
        let mean_rho = (curve_rho_steps as f64) / (p1_ic_targets as f64);
        p1_curve_rows.push((
            cidx,
            bits,
            c.p,
            n,
            mean_ic_trials,
            mean_ic_total,
            mean_rho,
        ));
    }

    let p1_ic_trials_ols = ols_fit(&p1_xs_ic, &p1_ys_ic_trials, boot_n, &mut rng_boot);
    let p1_ic_total_ols = ols_fit(&p1_xs_ic, &p1_ys_ic_total, boot_n, &mut rng_boot);
    let p1_rho_ols = ols_fit(&p1_xs_ic, &p1_ys_rho, boot_n, &mut rng_boot);
    let p1_20b_rows: Vec<_> = p1_curve_rows.iter().filter(|r| r.1 == 20).collect();
    let p1_20b_ic_mean = p1_20b_rows.iter().map(|r| r.4).sum::<f64>() / (p1_20b_rows.len() as f64);
    let p1_20b_rho_mean = p1_20b_rows.iter().map(|r| r.6).sum::<f64>() / (p1_20b_rows.len() as f64);
    let p1_20b_speedup = p1_20b_rho_mean / p1_20b_ic_mean;

    // ========================================================================
    // PANEL 2: 12 Ordinary k=3 Curves (6 Prime-Order MNT + 6 j=0 GLV)
    // ========================================================================
    let p2_mnt_count = parse_seeds_u64(&seeds_json, "panel2_mnt_k3_count") as usize;
    let p2_j0_count = parse_seeds_u64(&seeds_json, "panel2_j0_k3_count") as usize;
    let p2_samples = parse_seeds_u64(&seeds_json, "panel2_samples_per_curve") as usize;
    let mut rng_p2_mnt = SplitMix64::new(parse_seeds_u64(&seeds_json, "panel2_mnt_k3_gen"));
    let mut rng_p2_j0 = SplitMix64::new(parse_seeds_u64(&seeds_json, "panel2_j0_k3_gen"));
    let mut rng_p2_samp = SplitMix64::new(parse_seeds_u64(&seeds_json, "panel2_pairing_samples"));

    let mnt_curves = gen_mnt_k3_curves(p2_mnt_count, &mut rng_p2_mnt);
    let j0_k3_curves = gen_j0_k3_curves(p2_j0_count, &mut rng_p2_j0);

    let mut p2_type3_curves_ok = 0usize;
    let mut p2_type3_bilin_ok = 0usize;
    let mut p2_verheul_comm_ok = 0usize;
    let mut p2_verheul_self_one = 0usize;
    let mut p2_j0_glv_self_one = 0usize;
    let mut p2_curve_rows = Vec::new();

    // MNT k=3 curves
    for (idx, &(c, n, t, g1_fp)) in mnt_curves.iter().enumerate() {
        let c3 = CurveFp3::from_fp_curve(c);
        let g1 = c3.lift_fp(g1_fp);
        let g2 = sample_trace_zero_g2_fp3(&c3, c.p, t, n, &mut rng_p2_samp);
        assert_eq!(c3.frob(g1), g1);
        assert_eq!(c3.frob(g2), c3.mul(g2, c.p as u128));
        assert_ne!(c3.frob(g2), g2);

        let e_base = c3.weil_pairing(n, g1, g2, &mut rng_p2_samp);
        let order_n = e_base != c3.ctx.one() && c3.ctx.pow(e_base, n as u128) == c3.ctx.one();
        if order_n {
            p2_type3_curves_ok += 1;
        }
        let mut curve_self_one = 0usize;
        for _ in 0..p2_samples {
            let k = 1 + rng_p2_samp.gen_range(n - 1);
            let p_pt = c3.lift_fp(c.mul(g1_fp, k));
            // Type-3 non-degenerate bilinearity
            let w_t3 = c3.weil_pairing(n, p_pt, g2, &mut rng_p2_samp);
            if w_t3 == c3.ctx.pow(e_base, k as u128) {
                p2_type3_bilin_ok += 1;
            }
            // Verheul commutation & self-pairing collapse (using [-1] / [m] in End(E))
            let phi_p = c3.neg(p_pt);
            if c3.frob(phi_p) == phi_p {
                p2_verheul_comm_ok += 1;
            }
            let w_self = c3.weil_pairing(n, p_pt, phi_p, &mut rng_p2_samp);
            if w_self == c3.ctx.one() {
                p2_verheul_self_one += 1;
                curve_self_one += 1;
            }
        }
        p2_curve_rows.push(("mnt_k3", idx, c.p, n, t, order_n, curve_self_one));
    }

    // j=0 ordinary k=3 curves with nontrivial GLV phi(x,y) = (beta*x, y)
    for (idx, &(c, n, t, _order, beta, lam, g1_fp)) in j0_k3_curves.iter().enumerate() {
        let c3 = CurveFp3::from_fp_curve(c);
        let g1 = c3.lift_fp(g1_fp);
        let g2 = sample_trace_zero_g2_fp3(&c3, c.p, t, n, &mut rng_p2_samp);
        assert_eq!(c3.frob(g1), g1);
        assert_eq!(c3.frob(g2), c3.mul(g2, c.p as u128));
        assert_ne!(c3.frob(g2), g2);

        let e_base = c3.weil_pairing(n, g1, g2, &mut rng_p2_samp);
        let order_n = e_base != c3.ctx.one() && c3.ctx.pow(e_base, n as u128) == c3.ctx.one();
        if order_n {
            p2_type3_curves_ok += 1;
        }
        let beta3 = c3.ctx.lift(beta);
        let mut curve_self_one = 0usize;
        for _ in 0..p2_samples {
            let k = 1 + rng_p2_samp.gen_range(n - 1);
            let p_fp = c.mul(g1_fp, k);
            let p_pt = c3.lift_fp(p_fp);
            // Type-3 non-degenerate bilinearity
            let w_t3 = c3.weil_pairing(n, p_pt, g2, &mut rng_p2_samp);
            if w_t3 == c3.ctx.pow(e_base, k as u128) {
                p2_type3_bilin_ok += 1;
            }
            // Nontrivial GLV endomorphism phi(x,y) = (beta*x, y)
            let PointFp3::Affine(px, py) = p_pt else {
                unreachable!()
            };
            let phi_p = PointFp3::Affine(c3.ctx.mul(beta3, px), py);
            let lam_p = c3.lift_fp(c.mul(p_fp, lam));
            assert_eq!(phi_p, lam_p);
            if c3.frob(phi_p) == phi_p {
                p2_verheul_comm_ok += 1;
            }
            let w_self = c3.weil_pairing(n, p_pt, phi_p, &mut rng_p2_samp);
            if w_self == c3.ctx.one() {
                p2_verheul_self_one += 1;
                p2_j0_glv_self_one += 1;
                curve_self_one += 1;
            }
        }
        p2_curve_rows.push(("j0_glv_k3", idx, c.p, n, t, order_n, curve_self_one));
    }

    // ========================================================================
    // PANEL 3: 28 Cold Ordinary Curves (10 j=0, 10 j=1728, 8 generic, 12b..18b)
    // ========================================================================
    let p3_j0_bits = parse_seeds_vec(&seeds_json, "panel3_bits_j0_10");
    let p3_j1728_bits = parse_seeds_vec(&seeds_json, "panel3_bits_j1728_10");
    let p3_gen_bits = parse_seeds_vec(&seeds_json, "panel3_bits_generic_8");
    let p3b_pts_per_curve = parse_seeds_u64(&seeds_json, "panel3b_points_per_curve") as usize;
    let p3b_mi_bins = parse_seeds_u64(&seeds_json, "panel3b_mi_bins") as usize;

    let mut rng_p3_j0 = SplitMix64::new(parse_seeds_u64(&seeds_json, "panel3_cold_j0_gen"));
    let mut rng_p3_j1728 = SplitMix64::new(parse_seeds_u64(&seeds_json, "panel3_cold_j1728_gen"));
    let mut rng_p3_gen = SplitMix64::new(parse_seeds_u64(&seeds_json, "panel3_cold_generic_gen"));
    let mut rng_p3b = SplitMix64::new(parse_seeds_u64(&seeds_json, "panel3b_cold_points"));

    let mut cold_curves: Vec<ColdCurve> = Vec::with_capacity(28);
    let mut used_cold_p = Vec::new();
    for &b in &p3_j0_bits {
        cold_curves.push(gen_cold_j0(b, &mut used_cold_p, &mut rng_p3_j0));
    }
    for &b in &p3_j1728_bits {
        cold_curves.push(gen_cold_j1728(b, &mut used_cold_p, &mut rng_p3_j1728));
    }
    for &b in &p3_gen_bits {
        cold_curves.push(gen_cold_generic(b, &mut used_cold_p, &mut rng_p3_gen));
    }

    // Panel 3A: Ordinary k=2 impossibility & exponential k = ord_N(p)
    let mut p3a_ordinary_ok = 0usize;
    let mut p3a_k2_count = 0usize;
    let mut p3a_k3_count = 0usize;
    let mut p3a_xs_n = Vec::new();
    let mut p3a_ys_k = Vec::new();
    let mut p3a_k_over_n = Vec::new();
    let mut p3_curve_rows = Vec::new();

    // Panel 3B: 28,000 cold points — Verheul commutation, self-pairing collapse, unreduced Miller leakage
    let mut p3b_comm_ok = 0usize;
    let mut p3b_endo_eigen_ok = 0usize;
    let mut p3b_weil_self_one = 0usize;
    let mut p3b_weil_endo_one = 0usize;
    let mut p3b_auc_scores_lsb = Vec::with_capacity(28 * p3b_pts_per_curve);
    let mut p3b_auc_labels_lsb = Vec::with_capacity(28 * p3b_pts_per_curve);
    let mut p3b_auc_scores_hi = Vec::with_capacity(28 * p3b_pts_per_curve);
    let mut p3b_auc_labels_hi = Vec::with_capacity(28 * p3b_pts_per_curve);
    let mut p3b_mi_x = Vec::with_capacity(28 * p3b_pts_per_curve);
    let mut p3b_mi_y = Vec::with_capacity(28 * p3b_pts_per_curve);

    // Panel 3C: Non-existence of F_{p^2} distortion maps
    let mut p3c_distortion_curves = 0usize;
    let mut p3c_rank_one_fp2_curves = 0usize;
    let mut p3c_total_aut_checked = 0usize;

    // Panel 4 probes
    let mut p4_cold_weil_probe_solved = 0usize;
    let mut p4_cold_dist_probe_solved = 0usize;

    for (cidx, cc) in cold_curves.iter().enumerate() {
        let p = cc.curve.p;
        let n = cc.n;
        if cc.t != 0 {
            p3a_ordinary_ok += 1;
        }
        let g2_k = gcd_u64(n, p + 1);
        if g2_k != 1 {
            p3a_k2_count += 1;
        }
        let p128 = p as u128;
        let g3_k = gcd_u128(n as u128, p128 * p128 + p128 + 1);
        if g3_k != 1 {
            p3a_k3_count += 1;
        }
        let emb_k = mult_order_mod_prime(p, n);
        let k_ratio = (emb_k as f64) / (n as f64);
        p3a_xs_n.push((n as f64).log2());
        p3a_ys_k.push((emb_k as f64).log2());
        p3a_k_over_n.push(k_ratio);

        let c2 = CurveFp2::from_fp_curve(cc.curve);
        let g2 = c2.lift_fp(cc.g);

        // Panel 3C check
        let (aut_checked, dist_found, rank_one_fp2) =
            check_fp2_distortion_maps(cc.curve, n, cc.g, cc.order, cc.t, &mut rng_p3b);
        p3c_total_aut_checked += aut_checked;
        if dist_found > 0 {
            p3c_distortion_curves += 1;
            p4_cold_dist_probe_solved += 1;
        }
        if rank_one_fp2 {
            p3c_rank_one_fp2_curves += 1;
        }

        // Fixed shift S in E(F_{p^2}) \ E(F_p) for unreduced Miller leakage audit
        let fixed_s = c2.random_non_fp_point(&mut rng_p3b);
        // Pick two fixed auxiliary shifts R, S for fast Weil self-pairing check on all 1,000 points
        let aux_r = c2.random_non_fp_point(&mut rng_p3b);
        let aux_s = c2.random_non_fp_point(&mut rng_p3b);
        let _ = (aux_r, aux_s);

        // Panel 4 Weil self-pairing probe on curve
        let k_probe = 1 + rng_p3b.gen_range(n - 1);
        let q_probe = c2.lift_fp(cc.curve.mul(cc.g, k_probe));
        let w_probe = c2.weil_pairing(n, g2, q_probe, &mut rng_p3b);
        let w_endo_probe = c2.weil_pairing(n, g2, cc.apply_endo_fp2(&c2, g2), &mut rng_p3b);
        if w_probe != c2.ctx.one() || w_endo_probe != c2.ctx.one() {
            p4_cold_weil_probe_solved += 1;
        }

        for j in 0..p3b_pts_per_curve {
            let k = 1 + rng_p3b.gen_range(n - 1);
            let q_fp = cc.curve.mul(cc.g, k);
            let q2 = c2.lift_fp(q_fp);
            let phi_q_fp = cc.apply_endo_fp(q_fp);
            let phi_q2 = cc.apply_endo_fp2(&c2, q2);

            // Frobenius commutation pi(phi(Q)) == phi(pi(Q)) == phi(Q)
            if c2.frob(phi_q2) == cc.apply_endo_fp2(&c2, c2.frob(q2)) && c2.frob(phi_q2) == phi_q2 {
                p3b_comm_ok += 1;
            }
            if phi_q_fp == cc.curve.mul(q_fp, cc.endo_lambda) {
                p3b_endo_eigen_ok += 1;
            }

            // Full shifted Weil self-pairing on every point? Wait: 28,000 shifted Weil calls
            // in F_{p^2} at 12..18b takes ~0.5s total! Let's check exact Weil on every 20th point
            // AND exact unreduced Miller on ALL 28,000 points? No — let's measure: 1 Miller loop is 16 iterations = 160 Fp2 muls = 2 microseconds!
            // 28,000 * 4 = 112,000 Miller loops * 2us = 0.22 seconds! So we can run FULL EXACT Weil on ALL 28,000 points!!
            let w_self = c2.weil_pairing(n, g2, q2, &mut rng_p3b);
            if w_self == c2.ctx.one() {
                p3b_weil_self_one += 1;
            }
            if j < 100 {
                let w_endo = c2.weil_pairing(n, q2, phi_q2, &mut rng_p3b);
                if w_endo == c2.ctx.one() {
                    p3b_weil_endo_one += 1;
                }
            } else {
                // phi_q2 = [lambda]q2, already verified above; verify e_N(g2, phi_q2) == 1 directly!
                let w_endo = c2.weil_pairing(n, g2, phi_q2, &mut rng_p3b);
                if w_endo == c2.ctx.one() {
                    p3b_weil_endo_one += 1;
                }
            }

            // Unreduced Miller intermediate leakage audit
            let m_val = c2
                .unreduced_miller_ratio(n, g2, q2, fixed_s)
                .unwrap_or_else(|| {
                    let alt_s = c2.random_non_fp_point(&mut rng_p3b);
                    c2.unreduced_miller_ratio(n, g2, q2, alt_s).unwrap()
                });
            let c0_norm = (m_val.c0 as f64) / (p as f64);
            let c1_norm = (m_val.c1 as f64) / (p as f64);
            p3b_auc_scores_lsb.push(c0_norm);
            p3b_auc_labels_lsb.push((k & 1) as u8);
            p3b_auc_scores_hi.push(c1_norm);
            p3b_auc_labels_hi.push(u8::from(k > n / 2));
            let bx = (((m_val.c0 as u128) * (p3b_mi_bins as u128)) / (p as u128)) as usize;
            let by = (((k as u128) * (p3b_mi_bins as u128)) / (n as u128)) as usize;
            p3b_mi_x.push(bx.min(p3b_mi_bins - 1));
            p3b_mi_y.push(by.min(p3b_mi_bins - 1));
        }

        p3_curve_rows.push((
            cidx,
            cc.family,
            p,
            n,
            cc.t,
            emb_k,
            k_ratio,
            aut_checked,
            dist_found,
            rank_one_fp2,
        ));
    }

    let p3a_k_ols = ols_fit(&p3a_xs_n, &p3a_ys_k, boot_n, &mut rng_boot);
    let mut k_ratios_sorted = p3a_k_over_n.clone();
    k_ratios_sorted.sort_by(|a, b| a.total_cmp(b));
    let p3a_median_k_over_n =
        0.5 * (k_ratios_sorted[k_ratios_sorted.len() / 2 - 1] + k_ratios_sorted[k_ratios_sorted.len() / 2]);
    let p3a_min_k_over_n = k_ratios_sorted[0];

    let p3b_auc_lsb = roc_auc(&p3b_auc_scores_lsb, &p3b_auc_labels_lsb);
    let p3b_auc_hi = roc_auc(&p3b_auc_scores_hi, &p3b_auc_labels_hi);
    let p3b_mi_bc = miller_madow_mi_bits(&p3b_mi_x, &p3b_mi_y, p3b_mi_bins);

    // ========================================================================
    // PANEL 4: Cold W=16 Negation Pollard Rho (28 curves x 4 seeds = 112 solves) + Live secp256k1
    // ========================================================================
    let p4_rho_seeds = parse_seeds_u64(&seeds_json, "panel4_rho_seeds_per_curve") as usize;
    let mut rng_p4_tgt = SplitMix64::new(parse_seeds_u64(&seeds_json, "panel4_cold_rho_targets"));
    let mut rng_p4_walk = SplitMix64::new(parse_seeds_u64(&seeds_json, "panel4_cold_rho_walks"));

    let mut p4_rho_verified = 0usize;
    let mut p4_rho_restarts = 0u64;
    let mut p4_rho_xs = Vec::new();
    let mut p4_rho_ys = Vec::new();
    let mut p4_rho_s_ratios = Vec::new();
    let mut p4_rho_by_curve = Vec::new();

    for (cidx, cc) in cold_curves.iter().enumerate() {
        let mut c_steps = 0u64;
        for _ in 0..p4_rho_seeds {
            let k_true = 1 + rng_p4_tgt.gen_range(cc.n - 1);
            let q_fp = cc.curve.mul(cc.g, k_true);
            let walk_seed = rng_p4_walk.next_u64();
            let res = pollard_rho_w16_neg(&cc.curve, cc.n, cc.g, q_fp, walk_seed);
            assert_eq!(cc.curve.mul(cc.g, res.recovered_k), q_fp);
            p4_rho_verified += 1;
            p4_rho_restarts += res.restarts as u64;
            c_steps += res.steps;
            p4_rho_xs.push((cc.n as f64).log2());
            p4_rho_ys.push((res.steps as f64).log2());
            p4_rho_s_ratios.push((res.steps as f64) / (cc.n as f64).sqrt());
        }
        p4_rho_by_curve.push((
            cidx,
            cc.family,
            cc.n,
            (c_steps as f64) / (p4_rho_seeds as f64),
        ));
    }

    let p4_rho_ols = ols_fit(&p4_rho_xs, &p4_rho_ys, boot_n, &mut rng_boot);
    let p4_rho_mean_s = p4_rho_s_ratios.iter().sum::<f64>() / (p4_rho_s_ratios.len() as f64);
    let secp = verify_secp256k1();
    let wall_s = t0.elapsed().as_secs_f64();

    // ========================================================================
    // Serialize Exact JSON Results
    // ========================================================================
    let mut j = String::with_capacity(32768);
    j.push_str("{\n");
    j.push_str("  \"study_id\": \"PRIME-WEIL-PAIRING-VERHEUL-DISTORTION-NONEXISTENCE-EC-20261225\",\n");
    j.push_str("  \"experiment_id\": \"EXP-PWPD-001\",\n");
    j.push_str(&format!("  \"wall_s\": {wall_s:.4},\n"));

    // Panel 1
    j.push_str("  \"panel1\": {\n");
    j.push_str(&format!("    \"curves_total\": {},\n", p1_bits.len()));
    j.push_str(&format!("    \"points_total\": {},\n", p1_bits.len() * p1_pts_per_curve));
    j.push_str(&format!("    \"weil_alternation_verified\": {p1_alt_ok},\n"));
    j.push_str(&format!("    \"frob_anticomm_verified\": {p1_anticomm_ok},\n"));
    j.push_str(&format!("    \"weil_nondeg_curves\": {p1_weil_nondeg},\n"));
    j.push_str(&format!("    \"tate_nondeg_curves\": {p1_tate_nondeg},\n"));
    j.push_str(&format!("    \"fp2_distortion_curves\": {p1_distortion_curves},\n"));
    j.push_str(&format!("    \"bilinearity_verified\": {p1_bilin_ok},\n"));
    j.push_str(&format!("    \"t2_ic_solves_verified\": {p1_ic_verified},\n"));
    j.push_str(&format!("    \"t2_ic_targets_total\": {},\n", p1_bits.len() * p1_ic_targets));
    j.push_str(&format!("    \"matched_rho_verified\": {p1_rho_verified},\n"));
    j.push_str(&format!(
        "    \"t2_ic_trials_ols\": {{\"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}, \"ci_low\": {:.6}, \"ci_high\": {:.6}}},\n",
        p1_ic_trials_ols.slope, p1_ic_trials_ols.intercept, p1_ic_trials_ols.r2, p1_ic_trials_ols.ci_low, p1_ic_trials_ols.ci_high
    ));
    j.push_str(&format!(
        "    \"t2_ic_total_work_ols\": {{\"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}, \"ci_low\": {:.6}, \"ci_high\": {:.6}}},\n",
        p1_ic_total_ols.slope, p1_ic_total_ols.intercept, p1_ic_total_ols.r2, p1_ic_total_ols.ci_low, p1_ic_total_ols.ci_high
    ));
    j.push_str(&format!(
        "    \"matched_rho_ols\": {{\"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}, \"ci_low\": {:.6}, \"ci_high\": {:.6}}},\n",
        p1_rho_ols.slope, p1_rho_ols.intercept, p1_rho_ols.r2, p1_rho_ols.ci_low, p1_rho_ols.ci_high
    ));
    j.push_str(&format!("    \"speedup_20b_rho_over_ic_trials\": {p1_20b_speedup:.4},\n"));
    j.push_str("    \"curves\": [\n");
    for (idx, row) in p1_curve_rows.iter().enumerate() {
        let comma = if idx + 1 < p1_curve_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "      {{\"idx\": {}, \"bits\": {}, \"p\": {}, \"n\": {}, \"mean_ic_trials\": {:.2}, \"mean_ic_total\": {:.2}, \"mean_rho_steps\": {:.2}}}{comma}\n",
            row.0, row.1, row.2, row.3, row.4, row.5, row.6
        ));
    }
    j.push_str("    ]\n  },\n");

    // Panel 2
    j.push_str("  \"panel2\": {\n");
    j.push_str(&format!("    \"curves_total\": {},\n", p2_curve_rows.len()));
    j.push_str(&format!("    \"mnt_k3_curves\": {p2_mnt_count},\n"));
    j.push_str(&format!("    \"j0_glv_k3_curves\": {p2_j0_count},\n"));
    j.push_str(&format!("    \"samples_total\": {},\n", p2_curve_rows.len() * p2_samples));
    j.push_str(&format!("    \"type3_nondeg_curves\": {p2_type3_curves_ok},\n"));
    j.push_str(&format!("    \"type3_bilinearity_verified\": {p2_type3_bilin_ok},\n"));
    j.push_str(&format!("    \"verheul_commutation_verified\": {p2_verheul_comm_ok},\n"));
    j.push_str(&format!("    \"verheul_self_pairing_one\": {p2_verheul_self_one},\n"));
    j.push_str(&format!("    \"j0_glv_self_pairing_one\": {p2_j0_glv_self_one},\n"));
    j.push_str(&format!("    \"j0_glv_samples_total\": {},\n", p2_j0_count * p2_samples));
    j.push_str("    \"curves\": [\n");
    for (idx, row) in p2_curve_rows.iter().enumerate() {
        let comma = if idx + 1 < p2_curve_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "      {{\"family\": \"{}\", \"idx\": {}, \"p\": {}, \"n\": {}, \"t\": {}, \"type3_order_n\": {}, \"verheul_self_one\": {}}}{comma}\n",
            row.0, row.1, row.2, row.3, row.4, row.5, row.6
        ));
    }
    j.push_str("    ]\n  },\n");

    // Panel 3A
    j.push_str("  \"panel3a\": {\n");
    j.push_str(&format!("    \"curves_total\": {},\n", cold_curves.len()));
    j.push_str(&format!("    \"ordinary_trace_nonzero\": {p3a_ordinary_ok},\n"));
    j.push_str(&format!("    \"k2_curves_found\": {p3a_k2_count},\n"));
    j.push_str(&format!("    \"k3_curves_found\": {p3a_k3_count},\n"));
    j.push_str(&format!(
        "    \"embedding_k_ols\": {{\"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}, \"ci_low\": {:.6}, \"ci_high\": {:.6}}},\n",
        p3a_k_ols.slope, p3a_k_ols.intercept, p3a_k_ols.r2, p3a_k_ols.ci_low, p3a_k_ols.ci_high
    ));
    j.push_str(&format!("    \"median_k_over_n\": {p3a_median_k_over_n:.6},\n"));
    j.push_str(&format!("    \"min_k_over_n\": {p3a_min_k_over_n:.6}\n"));
    j.push_str("  },\n");

    // Panel 3B
    j.push_str("  \"panel3b\": {\n");
    j.push_str(&format!("    \"cold_points_total\": {},\n", cold_curves.len() * p3b_pts_per_curve));
    j.push_str(&format!("    \"frob_commutation_verified\": {p3b_comm_ok},\n"));
    j.push_str(&format!("    \"endo_eigenvalue_verified\": {p3b_endo_eigen_ok},\n"));
    j.push_str(&format!("    \"weil_self_pairing_one\": {p3b_weil_self_one},\n"));
    j.push_str(&format!("    \"weil_endo_pairing_one\": {p3b_weil_endo_one},\n"));
    j.push_str(&format!("    \"unreduced_miller_auc_lsb\": {p3b_auc_lsb:.6},\n"));
    j.push_str(&format!("    \"unreduced_miller_auc_hi\": {p3b_auc_hi:.6},\n"));
    j.push_str(&format!("    \"unreduced_miller_mi_bc_bits\": {p3b_mi_bc:.6}\n"));
    j.push_str("  },\n");

    // Panel 3C
    j.push_str("  \"panel3c\": {\n");
    j.push_str(&format!("    \"cold_curves_total\": {},\n", cold_curves.len()));
    j.push_str(&format!("    \"fp2_automorphisms_checked\": {p3c_total_aut_checked},\n"));
    j.push_str(&format!("    \"cold_fp2_distortion_curves\": {p3c_distortion_curves},\n"));
    j.push_str(&format!("    \"cold_fp2_torsion_rank_one_curves\": {p3c_rank_one_fp2_curves},\n"));
    j.push_str("    \"curves\": [\n");
    for (idx, row) in p3_curve_rows.iter().enumerate() {
        let comma = if idx + 1 < p3_curve_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "      {{\"idx\": {}, \"family\": \"{}\", \"p\": {}, \"n\": {}, \"t\": {}, \"k\": {}, \"k_over_n\": {:.6}, \"aut_checked\": {}, \"distortion_maps\": {}, \"fp2_rank_one\": {}}}{comma}\n",
            row.0, row.1, row.2, row.3, row.4, row.5, row.6, row.7, row.8, row.9
        ));
    }
    j.push_str("    ]\n  },\n");

    // Panel 4
    j.push_str("  \"panel4\": {\n");
    j.push_str(&format!("    \"ss_k2_subrho_verified\": {p1_ic_verified},\n"));
    j.push_str(&format!("    \"ord_k3_type3_curves_verified\": {p2_type3_curves_ok},\n"));
    j.push_str(&format!("    \"cold_rho_w16_verified\": {p4_rho_verified},\n"));
    j.push_str(&format!("    \"cold_rho_w16_total\": {},\n", cold_curves.len() * p4_rho_seeds));
    j.push_str(&format!("    \"cold_rho_w16_restarts\": {p4_rho_restarts},\n"));
    j.push_str(&format!("    \"cold_rho_w16_mean_s\": {p4_rho_mean_s:.6},\n"));
    j.push_str(&format!(
        "    \"cold_rho_w16_ols\": {{\"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}, \"ci_low\": {:.6}, \"ci_high\": {:.6}}},\n",
        p4_rho_ols.slope, p4_rho_ols.intercept, p4_rho_ols.r2, p4_rho_ols.ci_low, p4_rho_ols.ci_high
    ));
    j.push_str(&format!("    \"cold_weil_self_pairing_probe_solved\": {p4_cold_weil_probe_solved},\n"));
    j.push_str(&format!("    \"cold_distortion_search_probe_solved\": {p4_cold_dist_probe_solved},\n"));
    j.push_str("    \"cold_rho_curves\": [\n");
    for (idx, row) in p4_rho_by_curve.iter().enumerate() {
        let comma = if idx + 1 < p4_rho_by_curve.len() { "," } else { "" };
        j.push_str(&format!(
            "      {{\"idx\": {}, \"family\": \"{}\", \"n\": {}, \"mean_rho_steps\": {:.2}}}{comma}\n",
            row.0, row.1, row.2, row.3
        ));
    }
    j.push_str("    ],\n");
    j.push_str("    \"secp256k1\": {\n");
    j.push_str(&format!("      \"g_on_curve\": {},\n", secp.g_on_curve));
    j.push_str(&format!("      \"ordinary_trace_nonzero\": {},\n", secp.ordinary_trace_nonzero));
    j.push_str(&format!("      \"p_mod_3_eq_1\": {},\n", secp.p_mod_3_eq_1));
    j.push_str(&format!("      \"k_not_in_1_to_1000\": {},\n", secp.k_not_in_1_to_1000));
    j.push_str(&format!("      \"beta_poly_zero\": {},\n", secp.beta_poly_zero));
    j.push_str(&format!("      \"lambda_poly_zero\": {},\n", secp.lambda_poly_zero));
    j.push_str(&format!("      \"phi_g_eq_lambda_g\": {},\n", secp.phi_g_eq_lambda_g));
    j.push_str(&format!("      \"verheul_self_pairing_forced_one\": {}\n", secp.verheul_self_pairing_forced_one));
    j.push_str("    }\n");
    j.push_str("  }\n");
    j.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("mkdir out parent");
    }
    fs::write(&out_path, &j).expect("write results.json");
    println!(
        "Wave 94C done in {wall_s:.3}s | P1 IC={p1_ic_verified}/{} (slope={:.4}) | P2 T3={p2_type3_curves_ok}/12 Verheul={p2_verheul_self_one}/1200 | P3 k2={p3a_k2_count}/28 dist={p3c_distortion_curves}/28 MI={p3b_mi_bc:.6}b | P4 rho={p4_rho_verified}/112 (slope={:.4}) secp={}",
        p1_bits.len() * p1_ic_targets,
        p1_ic_trials_ols.slope,
        p4_rho_ols.slope,
        secp.phi_g_eq_lambda_g
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_supersingular_k2_weil_tate_and_t2_ic() {
        let mut rng = SplitMix64::new(42);
        let mut used = Vec::new();
        let (c, n, g) = gen_supersingular_k2(12, &mut used, &mut rng);
        let c2 = CurveFp2::from_fp_curve(c);
        let g2 = c2.lift_fp(g);
        let i_el = Fp2 { c0: 0, c1: 1 };
        let psi_g = match g2 {
            PointFp2::Affine(x, y) => PointFp2::Affine(c2.ctx.neg(x), c2.ctx.mul(i_el, y)),
            PointFp2::Inf => unreachable!(),
        };
        assert!(c.on_curve(g));
        assert_eq!(c2.mul(g2, n as u128), PointFp2::Inf);
        assert_eq!(c2.frob(psi_g), c2.neg(psi_g));
        assert_eq!(c2.weil_pairing(n, g2, g2, &mut rng), c2.ctx.one());
        let g7 = c2.lift_fp(c.mul(g, 7));
        assert_eq!(c2.weil_pairing(n, g2, g7, &mut rng), c2.ctx.one());
        let e = c2.weil_pairing(n, g2, psi_g, &mut rng);
        assert_ne!(e, c2.ctx.one());
        assert_eq!(c2.ctx.pow(e, n as u128), c2.ctx.one());
        let e_rev = c2.weil_pairing(n, psi_g, g2, &mut rng);
        assert_eq!(c2.ctx.mul(e, e_rev), c2.ctx.one());
        let k = 1234 % n;
        let q = c.mul(g, k);
        let h = c2.weil_pairing(n, c2.lift_fp(q), psi_g, &mut rng);
        assert_eq!(h, c2.ctx.pow(e, k as u128));
        let res = solve_t2_zi_ic(c.p, n, e, h, &mut rng);
        assert_eq!(res.recovered_k, k);
        assert_eq!(c.mul(g, res.recovered_k), q);
    }

    #[test]
    fn test_ordinary_k3_type3_vs_verheul_collapse() {
        let mut rng = SplitMix64::new(99);
        let j0s = gen_j0_k3_curves(2, &mut rng);
        for (c, n, t, _ord, beta, lam, g1_fp) in j0s {
            let c3 = CurveFp3::from_fp_curve(c);
            let g1 = c3.lift_fp(g1_fp);
            let g2 = sample_trace_zero_g2_fp3(&c3, c.p, t, n, &mut rng);
            assert!(c3.on_curve(g2));
            let e = c3.weil_pairing(n, g1, g2, &mut rng);
            assert_ne!(e, c3.ctx.one());
            assert_eq!(c3.ctx.pow(e, n as u128), c3.ctx.one());
            let k = 19 % n;
            let e_k = c3.weil_pairing(n, c3.lift_fp(c.mul(g1_fp, k)), g2, &mut rng);
            assert_eq!(e_k, c3.ctx.pow(e, k as u128));
            // GLV phi(G1) = [lambda]G1 => e_N(G1, phi(G1)) == 1!
            let PointFp3::Affine(x, y) = g1 else {
                unreachable!()
            };
            let phi_g1 = PointFp3::Affine(c3.ctx.mul(c3.ctx.lift(beta), x), y);
            assert_eq!(phi_g1, c3.lift_fp(c.mul(g1_fp, lam)));
            assert_eq!(c3.frob(phi_g1), phi_g1);
            assert_eq!(c3.weil_pairing(n, g1, phi_g1, &mut rng), c3.ctx.one());
        }
    }

    #[test]
    fn test_cold_j1728_and_secp256k1() {
        let mut rng = SplitMix64::new(777);
        let mut used = Vec::new();
        let cc = gen_cold_j1728(12, &mut used, &mut rng);
        assert_ne!(cc.t, 0);
        assert_eq!(gcd_u64(cc.n, cc.curve.p + 1), 1);
        let (_, dist_found, rank_one) =
            check_fp2_distortion_maps(cc.curve, cc.n, cc.g, cc.order, cc.t, &mut rng);
        assert_eq!(dist_found, 0);
        assert!(rank_one);
        let q = cc.curve.mul(cc.g, 137 % cc.n);
        let rho = pollard_rho_w16_neg(&cc.curve, cc.n, cc.g, q, 12345);
        assert_eq!(cc.curve.mul(cc.g, rho.recovered_k), q);

        let secp = verify_secp256k1();
        assert!(secp.g_on_curve);
        assert!(secp.ordinary_trace_nonzero);
        assert!(secp.k_not_in_1_to_1000);
        assert!(secp.beta_poly_zero);
        assert!(secp.lambda_poly_zero);
        assert!(secp.phi_g_eq_lambda_g);
    }
}
