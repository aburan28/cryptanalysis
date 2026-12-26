//! Prime-order elliptic curve E(F_p) arithmetic, cold curve sampling,
//! Panel 3 metric/norm obstruction probes, and Panel 4 live ECDLP arms:
//! - cold_ec_pollard_rho_w16_neg (<-1>-reduced W=16 Teske walk, O(1) RAM)
//! - ec_cfrac_step_rho_w16 (continued-fraction partial-quotient partition of x(P)/p)
//! - ec_smooth_x_norm_ic_probe (attempted B-smooth-x index calculus probe)

use crate::infra::{is_prime_u64, isqrt_u64, lag1_autocorrelation, mod_pow_u64, SplitMix64};
use std::time::Instant;

#[derive(Clone, Copy, Debug, Default)]
pub struct FieldCounters {
    pub fmul: u64,
    pub finv: u64,
}

impl FieldCounters {
    #[inline]
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Point {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub bits: u32,
    pub p: u64,
    pub barrett_mu: u128,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub gen: Point,
}

#[inline]
fn barrett_mu(p: u64) -> u128 {
    (1u128 << 64) / (p as u128)
}

#[inline]
pub fn fp_mul_barrett(a: u64, b: u64, p: u64, mu: u128, c: &mut FieldCounters) -> u64 {
    c.fmul += 1;
    let prod = (a as u128) * (b as u128);
    let q = (prod * mu) >> 64;
    let mut r = (prod - q * (p as u128)) as u64;
    if r >= p {
        r -= p;
    }
    if r >= p {
        r -= p;
    }
    r
}

#[inline]
pub fn fp_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p { s - p } else { s }
}

#[inline]
pub fn fp_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { a + p - b }
}

#[inline]
pub fn fp_mul(a: u64, b: u64, p: u64, c: &mut FieldCounters) -> u64 {
    c.fmul += 1;
    if p < (1u64 << 32) {
        (a * b) % p
    } else {
        ((a as u128 * b as u128) % p as u128) as u64
    }
}

/// Fast branchless division-free binary extended GCD modular inverse mod odd prime p.
#[inline]
pub fn fp_inv(a: u64, p: u64, c: &mut FieldCounters) -> u64 {
    debug_assert!(a > 0 && a < p);
    c.finv += 1;
    let mut u = a;
    let mut v = p;
    let mut x1 = 1u64;
    let mut x2 = 0u64;
    while u != 1 && v != 1 {
        while (u & 1) == 0 {
            u >>= 1;
            x1 = (x1 + (x1 & 1) * p) >> 1;
        }
        while (v & 1) == 0 {
            v >>= 1;
            x2 = (x2 + (x2 & 1) * p) >> 1;
        }
        if u >= v {
            u -= v;
            x1 = fp_sub(x1, x2, p);
        } else {
            v -= u;
            x2 = fp_sub(x2, x1, p);
        }
    }
    if u == 1 { x1 } else { x2 }
}

impl Curve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => {
                let mut c = FieldCounters::default();
                let lhs = fp_mul(y, y, self.p, &mut c);
                let x2 = fp_mul(x, x, self.p, &mut c);
                let x3 = fp_mul(x2, x, self.p, &mut c);
                let ax = fp_mul(self.a, x, self.p, &mut c);
                let rhs = fp_add(fp_add(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    #[inline]
    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => {
                if y == 0 {
                    Point::Aff(x, 0)
                } else {
                    Point::Aff(x, self.p - y)
                }
            }
        }
    }

    #[inline]
    pub fn add(&self, p1: Point, p2: Point, c: &mut FieldCounters) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (q, Point::Inf) => q,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if y1 != y2 || y1 == 0 {
                        return Point::Inf;
                    }
                    // Double
                    let x1_2 = fp_mul_barrett(x1, x1, self.p, self.barrett_mu, c);
                    let num = fp_add(fp_add(fp_add(x1_2, x1_2, self.p), x1_2, self.p), self.a, self.p);
                    let den = fp_add(y1, y1, self.p);
                    let inv = fp_inv(den, self.p, c);
                    let lam = fp_mul_barrett(num, inv, self.p, self.barrett_mu, c);
                    let lam2 = fp_mul_barrett(lam, lam, self.p, self.barrett_mu, c);
                    let x3 = fp_sub(fp_sub(lam2, x1, self.p), x1, self.p);
                    let y3 = fp_sub(fp_mul_barrett(lam, fp_sub(x1, x3, self.p), self.p, self.barrett_mu, c), y1, self.p);
                    Point::Aff(x3, y3)
                } else {
                    let num = fp_sub(y2, y1, self.p);
                    let den = fp_sub(x2, x1, self.p);
                    let inv = fp_inv(den, self.p, c);
                    let lam = fp_mul_barrett(num, inv, self.p, self.barrett_mu, c);
                    let lam2 = fp_mul_barrett(lam, lam, self.p, self.barrett_mu, c);
                    let x3 = fp_sub(fp_sub(lam2, x1, self.p), x2, self.p);
                    let y3 = fp_sub(fp_mul_barrett(lam, fp_sub(x1, x3, self.p), self.p, self.barrett_mu, c), y1, self.p);
                    Point::Aff(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, base: Point, c: &mut FieldCounters) -> Point {
        let mut acc = Point::Inf;
        let mut cur = base;
        while k > 0 {
            if (k & 1) != 0 {
                acc = self.add(acc, cur, c);
            }
            k >>= 1;
            if k > 0 {
                cur = self.add(cur, cur, c);
            }
        }
        acc
    }
}

/// Exact Legendre symbol (a / p) for odd prime p via Euler's criterion.
fn legendre_sym(a: u64, p: u64) -> i64 {
    let r = a % p;
    if r == 0 {
        return 0;
    }
    let e = mod_pow_u64(r, (p - 1) / 2, p);
    if e == 1 { 1 } else { -1 }
}

/// Fast quadratic-residue table for exact point counting on 12..18b prime fields.
fn build_qr_table(p: u64) -> Vec<i8> {
    let mut tab = vec![-1i8; p as usize];
    tab[0] = 0;
    let half = (p - 1) / 2;
    for x in 1..=half {
        let sq = ((x as u128 * x as u128) % p as u128) as usize;
        tab[sq] = 1;
    }
    tab
}

fn count_curve_order(p: u64, a: u64, b: u64, qr: &[i8]) -> u64 {
    let mut sum = 0i64;
    let p128 = p as u128;
    let a128 = a as u128;
    let b128 = b as u128;
    for x in 0..p {
        let x128 = x as u128;
        let rhs = ((x128 * x128 % p128) * x128 + a128 * x128 + b128) % p128;
        sum += qr[rhs as usize] as i64;
    }
    ((p as i64) + 1 + sum) as u64
}

fn find_generator(p: u64, a: u64, b: u64, order: u64) -> Option<Point> {
    let p128 = p as u128;
    for x in 1..p {
        let x128 = x as u128;
        let rhs = (((x128 * x128 % p128) * x128 + (a as u128) * x128 + (b as u128)) % p128) as u64;
        if rhs == 0 {
            continue;
        }
        if legendre_sym(rhs, p) == 1 {
            // Find y via Tonelli-Shanks
            let y = sqrt_mod_p(rhs, p)?;
            let curve = Curve {
                bits: 64 - p.leading_zeros(),
                p,
                barrett_mu: barrett_mu(p),
                a,
                b,
                order,
                gen: Point::Aff(x, y),
            };
            let mut c = FieldCounters::default();
            if curve.is_on_curve(curve.gen) && curve.scalar_mul(order, curve.gen, &mut c) == Point::Inf {
                return Some(Point::Aff(x, y));
            }
        }
    }
    None
}

fn sqrt_mod_p(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre_sym(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow_u64(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while legendre_sym(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow_u64(z, q, p);
    let mut t = mod_pow_u64(n, q, p);
    let mut r = mod_pow_u64(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = ((t as u128 * t as u128) % p as u128) as u64;
        while tt != 1 {
            tt = ((tt as u128 * tt as u128) % p as u128) as u64;
            i += 1;
        }
        let b = mod_pow_u64(c, 1u64 << (m - i - 1), p);
        m = i;
        c = ((b as u128 * b as u128) % p as u128) as u64;
        t = ((t as u128 * c as u128) % p as u128) as u64;
        r = ((r as u128 * b as u128) % p as u128) as u64;
    }
    Some(r)
}

/// Deterministically sample a cold non-anomalous prime-order curve E(F_p) of exact bit-length `bits`.
pub fn sample_cold_curve(rng: &mut SplitMix64, bits: u32, used_p: &mut Vec<u64>) -> Curve {
    let lo = 1u64 << (bits - 1);
    let span = lo;
    for _ in 0..10_000 {
        let mut p = lo + rng.gen_range(span);
        p |= 1;
        if !is_prime_u64(p) || used_p.contains(&p) {
            continue;
        }
        let qr = build_qr_table(p);
        for _ in 0..200 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            // Non-singular and j not in {0, 1728} (a != 0 and b != 0 already guarantees j != 0, 1728)
            let p128 = p as u128;
            let a3 = ((a as u128 * a as u128) % p128 * (a as u128)) % p128;
            let b2 = (b as u128 * b as u128) % p128;
            let disc = (4 * a3 + 27 * b2) % p128;
            if disc == 0 {
                continue;
            }
            let order = count_curve_order(p, a, b, &qr);
            if order != p && is_prime_u64(order) {
                if let Some(gen) = find_generator(p, a, b, order) {
                    used_p.push(p);
                    return Curve {
                        bits,
                        p,
                        barrett_mu: barrett_mu(p),
                        a,
                        b,
                        order,
                        gen,
                    };
                }
            }
        }
    }
    panic!("failed to sample cold prime-order curve for bits={bits}");
}

#[derive(Clone, Debug)]
pub struct Panel3CurveStats {
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub step_mean: f64,
    pub step_var: f64,
    pub step_z: f64,
    pub lag1_r1: f64,
    pub ordering_auc: f64,
    pub mi_bc_bits: f64,
    pub exact_int_mult_hits: u64,
    pub mod_p_mult_hits: u64,
    pub smooth_rel_hits: u64,
    pub half_bit_norm_hits: u64,
    pub mean_log_x_over_log_p: f64,
    pub raw_consec_x: Vec<(f64, f64)>,
}

fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

fn is_b_smooth(mut n: u64, primes: &[u64]) -> bool {
    if n == 0 {
        return false;
    }
    for &p in primes {
        while n.is_multiple_of(p) {
            n /= p;
        }
        if n == 1 {
            return true;
        }
    }
    n == 1
}

/// Miller-Madow bias-corrected mutual information in bits on `bins x bins` uniform grid over [0, 1)^2.
pub fn compute_mi_bc_bits(pairs: &[(f64, f64)], bins: usize) -> f64 {
    let n = pairs.len() as f64;
    if n <= 1.0 {
        return 0.0;
    }
    let mut joint = vec![0usize; bins * bins];
    let mut mx = vec![0usize; bins];
    let mut my = vec![0usize; bins];
    for &(u, v) in pairs {
        let ix = ((u * (bins as f64)).floor() as usize).min(bins - 1);
        let iy = ((v * (bins as f64)).floor() as usize).min(bins - 1);
        joint[ix * bins + iy] += 1;
        mx[ix] += 1;
        my[iy] += 1;
    }
    let mut mi_raw = 0.0f64;
    for ix in 0..bins {
        if mx[ix] == 0 {
            continue;
        }
        let px = (mx[ix] as f64) / n;
        for iy in 0..bins {
            let cnt = joint[ix * bins + iy];
            if cnt == 0 {
                continue;
            }
            let pxy = (cnt as f64) / n;
            let py = (my[iy] as f64) / n;
            mi_raw += pxy * (pxy / (px * py)).log2();
        }
    }
    let bias = (((bins - 1) * (bins - 1)) as f64) / (2.0 * n * std::f64::consts::LN_2);
    (mi_raw - bias).max(0.0)
}

/// Panel 3A & 3B measurements for one cold prime-order curve.
pub fn probe_panel3_curve(
    curve: &Curve,
    n_consec: usize,
    n_add: usize,
    mi_bins: usize,
    rng: &mut SplitMix64,
) -> Panel3CurveStats {
    let mut c = FieldCounters::default();
    let k0 = 2 + rng.gen_range(curve.order - 4);
    let mut cur = curve.scalar_mul(k0, curve.gen, &mut c);

    let mut xs_seq = Vec::with_capacity(n_consec + 1);
    let mut step_vals = Vec::with_capacity(n_consec);
    let mut consec_pairs = Vec::with_capacity(n_consec);
    let mut inc_count = 0u64;
    let pf = curve.p as f64;

    while step_vals.len() < n_consec {
        let nxt = curve.add(cur, curve.gen, &mut c);
        if let (Point::Aff(x1, _), Point::Aff(x2, _)) = (cur, nxt) {
            let u1 = (x1 as f64) / pf;
            let u2 = (x2 as f64) / pf;
            xs_seq.push(u1);
            step_vals.push((u2 - u1).abs());
            consec_pairs.push((u1, u2));
            if x2 > x1 {
                inc_count += 1;
            }
        }
        cur = nxt;
    }
    if let Point::Aff(x_last, _) = cur {
        xs_seq.push((x_last as f64) / pf);
    }

    let n_f = step_vals.len() as f64;
    let step_mean = step_vals.iter().sum::<f64>() / n_f;
    let step_var = step_vals
        .iter()
        .map(|&v| (v - step_mean) * (v - step_mean))
        .sum::<f64>()
        / n_f;
    let tri_sd = (1.0f64 / 18.0f64).sqrt();
    let step_z = (step_mean - 1.0 / 3.0) / (tri_sd / n_f.sqrt());
    let lag1_r1 = lag1_autocorrelation(&xs_seq);
    let ordering_auc = (inc_count as f64) / n_f;
    let mi_bc_bits = compute_mi_bc_bits(&consec_pairs, mi_bins);

    // Panel 3B: Random point additions (P, Q) -> P + Q
    let small_primes = small_primes_up_to(67);
    let sqrt_p = isqrt_u64(curve.p);
    let log2_p = pf.log2();
    let mut exact_int_mult_hits = 0u64;
    let mut mod_p_mult_hits = 0u64;
    let mut smooth_rel_hits = 0u64;
    let mut half_bit_norm_hits = 0u64;
    let mut sum_log_ratio = 0.0f64;
    let mut counted_adds = 0u64;

    while (counted_adds as usize) < n_add {
        let k1 = 1 + rng.gen_range(curve.order - 1);
        let k2 = 1 + rng.gen_range(curve.order - 1);
        if (k1 + k2).is_multiple_of(curve.order) {
            continue;
        }
        let p1 = curve.scalar_mul(k1, curve.gen, &mut c);
        let p2 = curve.scalar_mul(k2, curve.gen, &mut c);
        let p3 = curve.add(p1, p2, &mut c);
        if let (Point::Aff(x1, _), Point::Aff(x2, _), Point::Aff(x3, _)) = (p1, p2, p3) {
            if x1 == 0 || x2 == 0 || x3 == 0 {
                continue;
            }
            counted_adds += 1;
            if x3 < sqrt_p {
                half_bit_norm_hits += 1;
            }
            sum_log_ratio += (x3 as f64).log2() / log2_p;

            let g = gcd_u64(x1, x2) as u128;
            let lhs = (x3 as u128) * g * g;
            let rhs = (x1 as u128) * (x2 as u128);
            if lhs == rhs {
                exact_int_mult_hits += 1;
                if is_b_smooth(x1, &small_primes)
                    && is_b_smooth(x2, &small_primes)
                    && is_b_smooth(x3, &small_primes)
                {
                    smooth_rel_hits += 1;
                }
            }
            if ((x1 as u128 * x2 as u128) % curve.p as u128) as u64 == x3 {
                mod_p_mult_hits += 1;
            }
        }
    }

    Panel3CurveStats {
        bits: curve.bits,
        p: curve.p,
        order: curve.order,
        step_mean,
        step_var,
        step_z,
        lag1_r1,
        ordering_auc,
        mi_bc_bits,
        exact_int_mult_hits,
        mod_p_mult_hits,
        smooth_rel_hits,
        half_bit_norm_hits,
        mean_log_x_over_log_p: sum_log_ratio / (counted_adds as f64),
        raw_consec_x: consec_pairs,
    }
}

pub fn small_primes_up_to(bound: u64) -> Vec<u64> {
    (2..=bound).filter(|&x| is_prime_u64(x)).collect()
}

#[derive(Clone, Copy, Debug)]
pub enum RhoPartition {
    Bitwise,
    Cfrac { depth: usize },
}

#[inline]
fn cfrac_partition(x: u64, p: u64, depth: usize, cfrac_divs: &mut u64) -> usize {
    let mut a = p;
    let mut b = if x == 0 { 1 } else { x };
    let mut p_prev: u128 = 0;
    let mut p_cur: u128 = 1;
    let mut q_prev: u128 = 1;
    let mut q_cur: u128 = 0;
    let mut h: u64 = 0x9e3779b97f4a7c15;
    for _ in 0..depth {
        if b == 0 {
            break;
        }
        let q = a / b;
        let r = a % b;
        *cfrac_divs += 1;
        let p_nxt = (q as u128).wrapping_mul(p_cur).wrapping_add(p_prev);
        let q_nxt = (q as u128).wrapping_mul(q_cur).wrapping_add(q_prev);
        p_prev = p_cur;
        p_cur = p_nxt;
        q_prev = q_cur;
        q_cur = q_nxt;
        h = h.wrapping_mul(0xbf58476d1ce4e5b9) ^ q.wrapping_add(p_cur as u64 ^ q_cur as u64);
        a = b;
        b = r;
    }
    ((h ^ (h >> 30)) & 15) as usize
}

#[derive(Clone, Debug)]
pub struct RhoSolveResult {
    pub verified: bool,
    pub recovered_k: u64,
    pub group_steps: u64,
    pub cfrac_divs: u64,
    pub fmul: u64,
    pub finv: u64,
    pub ops30: u64,
    pub wall_ms: f64,
    pub peak_bytes: usize,
    pub restarts: u32,
}

#[inline]
fn add_mod(a: u64, b: u64, n: u64) -> u64 {
    let s = a + b;
    if s >= n { s - n } else { s }
}

#[inline]
fn sub_mod(a: u64, b: u64, n: u64) -> u64 {
    if a >= b { a - b } else { a + n - b }
}

#[inline]
fn neg_mod(a: u64, n: u64) -> u64 {
    if a == 0 { 0 } else { n - a }
}

/// Negation-reduced (`<-1>`) W=16 Teske Pollard rho with Brent cycle detection and 2-cycle escape.
/// Constant O(1) memory (< 2 KiB).
pub fn solve_ec_pollard_rho_w16_neg(
    curve: &Curve,
    target_q: Point,
    partition: RhoPartition,
    walk_seed: u64,
) -> RhoSolveResult {
    let mut rng = SplitMix64::new(walk_seed);
    let mut c = FieldCounters::default();
    let mut cfrac_divs = 0u64;
    let mut total_steps = 0u64;
    let mut walk_wall_s = 0.0f64;

    // Exact O(1) working-set size (16 step entries + Brent state)
    const W: usize = 16;
    let peak_bytes = W * (8 + 8 + 24) + 128;

    let pick_idx = |pt: Point, cfrac_divs: &mut u64| -> usize {
        let x = match pt {
            Point::Inf => 0,
            Point::Aff(xv, _) => xv,
        };
        match partition {
            RhoPartition::Bitwise => (x & 15) as usize,
            RhoPartition::Cfrac { depth } => cfrac_partition(x, curve.p, depth, cfrac_divs),
        }
    };

    let canon_state = |pt: Point, a: u64, b: u64| -> (Point, u64, u64, bool) {
        match pt {
            Point::Inf => (Point::Inf, a, b, false),
            Point::Aff(x, y) => {
                let neg_y = if y == 0 { 0 } else { curve.p - y };
                if y > neg_y {
                    (
                        Point::Aff(x, neg_y),
                        neg_mod(a, curve.order),
                        neg_mod(b, curve.order),
                        true,
                    )
                } else {
                    (Point::Aff(x, y), a, b, false)
                }
            }
        }
    };

    for restart in 0..64u32 {
        // Precompute W = 16 deterministic adding steps R_i = [u_i]G + [v_i]Q (fresh on restart)
        let mut setup_c = FieldCounters::default();
        let mut step_u = [0u64; W];
        let mut step_v = [0u64; W];
        let mut step_pts = [Point::Inf; W];
        for i in 0..W {
            let u = 1 + rng.gen_range(curve.order - 1);
            let v = 1 + rng.gen_range(curve.order - 1);
            let pt = curve.add(
                curve.scalar_mul(u, curve.gen, &mut setup_c),
                curve.scalar_mul(v, target_q, &mut setup_c),
                &mut setup_c,
            );
            step_u[i] = u;
            step_v[i] = v;
            step_pts[i] = pt;
        }

        let step_fn = |pt: Point, a: u64, b: u64, c: &mut FieldCounters, cfrac_divs: &mut u64|
         -> (Point, u64, u64) {
            let idx = pick_idx(pt, cfrac_divs);
            let p_sum = curve.add(pt, step_pts[idx], c);
            let a_sum = add_mod(a, step_u[idx], curve.order);
            let b_sum = add_mod(b, step_v[idx], curve.order);
            let (p_can, a_can, b_can, flipped) = canon_state(p_sum, a_sum, b_sum);
            // Deterministic 2-cycle escape via doubling when <-1> reflection preserves partition index
            if flipped && pick_idx(p_can, cfrac_divs) == idx {
                let p2 = curve.add(p_can, p_can, c);
                let a2 = add_mod(a_can, a_can, curve.order);
                let b2 = add_mod(b_can, b_can, curve.order);
                let (pc2, ac2, bc2, _) = canon_state(p2, a2, b2);
                (pc2, ac2, bc2)
            } else {
                (p_can, a_can, b_can)
            }
        };

        let a0 = 1 + rng.gen_range(curve.order - 1);
        let b0 = 1 + rng.gen_range(curve.order - 1);
        let p0 = curve.add(
            curve.scalar_mul(a0, curve.gen, &mut setup_c),
            curve.scalar_mul(b0, target_q, &mut setup_c),
            &mut setup_c,
        );
        let t_walk = Instant::now();
        let (mut tort_p, mut tort_a, mut tort_b, _) = canon_state(p0, a0, b0);
        let (mut hare_p, mut hare_a, mut hare_b) =
            step_fn(tort_p, tort_a, tort_b, &mut c, &mut cfrac_divs);
        total_steps += 1;

        let mut power = 1u64;
        let mut lam = 1u64;
        let max_iter = 20 * isqrt_u64(curve.order) + 256;

        for _ in 0..max_iter {
            if tort_p == hare_p {
                walk_wall_s += t_walk.elapsed().as_secs_f64();
                let db = sub_mod(hare_b, tort_b, curve.order);
                if db != 0 {
                    let da = sub_mod(tort_a, hare_a, curve.order);
                    let mut tmp_c = FieldCounters::default();
                    let db_inv = fp_inv(db, curve.order, &mut tmp_c);
                    let k_cand = ((da as u128 * db_inv as u128) % curve.order as u128) as u64;
                    let check = curve.scalar_mul(k_cand, curve.gen, &mut tmp_c);
                    if check == target_q {
                        return RhoSolveResult {
                            verified: true,
                            recovered_k: k_cand,
                            group_steps: total_steps,
                            cfrac_divs,
                            fmul: c.fmul,
                            finv: c.finv,
                            ops30: c.ops30(),
                            wall_ms: walk_wall_s * 1000.0,
                            peak_bytes,
                            restarts: restart,
                        };
                    }
                    let k_neg = neg_mod(k_cand, curve.order);
                    if curve.scalar_mul(k_neg, curve.gen, &mut tmp_c) == target_q {
                        return RhoSolveResult {
                            verified: true,
                            recovered_k: k_neg,
                            group_steps: total_steps,
                            cfrac_divs,
                            fmul: c.fmul,
                            finv: c.finv,
                            ops30: c.ops30(),
                            wall_ms: walk_wall_s * 1000.0,
                            peak_bytes,
                            restarts: restart,
                        };
                    }
                }
                break; // degenerate collision, restart with fresh step table
            }
            if power == lam {
                tort_p = hare_p;
                tort_a = hare_a;
                tort_b = hare_b;
                power <<= 1;
                lam = 0;
            }
            let (np, na, nb) = step_fn(hare_p, hare_a, hare_b, &mut c, &mut cfrac_divs);
            hare_p = np;
            hare_a = na;
            hare_b = nb;
            lam += 1;
            total_steps += 1;
        }
    }

    RhoSolveResult {
        verified: false,
        recovered_k: 0,
        group_steps: total_steps,
        cfrac_divs,
        fmul: c.fmul,
        finv: c.finv,
        ops30: c.ops30(),
        wall_ms: walk_wall_s * 1000.0,
        peak_bytes,
        restarts: 64,
    }
}

/// 4-way Montgomery-batched negation-reduced (`<-1>`) W=16 Teske Pollard rho across 4 targets
/// on the same curve E(F_p). Amortizes 1 F_p inversion across 4 active walks using Montgomery's
/// simultaneous inversion trick while executing identical <-1> Brent walks with O(1) RAM (< 2 KiB).
pub fn solve_ec_pollard_rho_w16_neg_batch4(
    curve: &Curve,
    targets: &[(u64, Point)],
    partition: RhoPartition,
    walk_seeds: &[u64],
) -> Vec<RhoSolveResult> {
    let n_lanes = targets.len();
    assert_eq!(n_lanes, walk_seeds.len());
    const W: usize = 16;
    let peak_bytes = W * (8 + 8 + 24) + 128;

    let mut rngs: Vec<SplitMix64> = walk_seeds.iter().map(|&s| SplitMix64::new(s)).collect();
    let mut step_u = vec![[0u64; W]; n_lanes];
    let mut step_v = vec![[0u64; W]; n_lanes];
    let mut step_pts = vec![[Point::Inf; W]; n_lanes];
    let mut tort_p = vec![Point::Inf; n_lanes];
    let mut tort_a = vec![0u64; n_lanes];
    let mut tort_b = vec![0u64; n_lanes];
    let mut hare_p = vec![Point::Inf; n_lanes];
    let mut hare_a = vec![0u64; n_lanes];
    let mut hare_b = vec![0u64; n_lanes];
    let mut power = vec![1u64; n_lanes];
    let mut lam = vec![1u64; n_lanes];
    let mut iters = vec![0u64; n_lanes];
    let mut restarts = vec![0u32; n_lanes];
    let mut done = vec![false; n_lanes];
    let mut rec_k = vec![0u64; n_lanes];
    let mut lane_steps = vec![0u64; n_lanes];
    let mut lane_divs = vec![0u64; n_lanes];

    let max_iter = 20 * isqrt_u64(curve.order) + 256;

    let canon_state = |pt: Point, a: u64, b: u64| -> (Point, u64, u64, bool) {
        match pt {
            Point::Inf => (Point::Inf, a, b, false),
            Point::Aff(x, y) => {
                let neg_y = if y == 0 { 0 } else { curve.p - y };
                if y > neg_y {
                    (
                        Point::Aff(x, neg_y),
                        neg_mod(a, curve.order),
                        neg_mod(b, curve.order),
                        true,
                    )
                } else {
                    (Point::Aff(x, y), a, b, false)
                }
            }
        }
    };

    let pick_idx = |pt: Point, cfrac_divs: &mut u64| -> usize {
        let x = match pt {
            Point::Inf => 0,
            Point::Aff(xv, _) => xv,
        };
        match partition {
            RhoPartition::Bitwise => (x & 15) as usize,
            RhoPartition::Cfrac { depth } => cfrac_partition(x, curve.p, depth, cfrac_divs),
        }
    };

    let init_lane = |lane: usize,
                     rng: &mut SplitMix64,
                     su: &mut [u64; W],
                     sv: &mut [u64; W],
                     sp: &mut [Point; W],
                     tp: &mut Point,
                     ta: &mut u64,
                     tb: &mut u64,
                     hp: &mut Point,
                     ha: &mut u64,
                     hb: &mut u64,
                     pw: &mut u64,
                     lm: &mut u64,
                     it: &mut u64,
                     divs: &mut u64| {
        let mut sc = FieldCounters::default();
        let tq = targets[lane].1;
        for i in 0..W {
            let u = 1 + rng.gen_range(curve.order - 1);
            let v = 1 + rng.gen_range(curve.order - 1);
            su[i] = u;
            sv[i] = v;
            sp[i] = curve.add(
                curve.scalar_mul(u, curve.gen, &mut sc),
                curve.scalar_mul(v, tq, &mut sc),
                &mut sc,
            );
        }
        let a0 = 1 + rng.gen_range(curve.order - 1);
        let b0 = 1 + rng.gen_range(curve.order - 1);
        let p0 = curve.add(
            curve.scalar_mul(a0, curve.gen, &mut sc),
            curve.scalar_mul(b0, tq, &mut sc),
            &mut sc,
        );
        let (cp, ca, cb, _) = canon_state(p0, a0, b0);
        *tp = cp;
        *ta = ca;
        *tb = cb;
        let idx = pick_idx(cp, divs);
        let p1 = curve.add(cp, sp[idx], &mut sc);
        let (h1, ha1, hb1, fl) = canon_state(
            p1,
            add_mod(ca, su[idx], curve.order),
            add_mod(cb, sv[idx], curve.order),
        );
        if fl && pick_idx(h1, divs) == idx {
            let p2 = curve.add(h1, h1, &mut sc);
            let (h2, ha2, hb2, _) = canon_state(
                p2,
                add_mod(ha1, ha1, curve.order),
                add_mod(hb1, hb1, curve.order),
            );
            *hp = h2;
            *ha = ha2;
            *hb = hb2;
        } else {
            *hp = h1;
            *ha = ha1;
            *hb = hb1;
        }
        *pw = 1;
        *lm = 1;
        *it = 0;
    };

    for l in 0..n_lanes {
        init_lane(
            l,
            &mut rngs[l],
            &mut step_u[l],
            &mut step_v[l],
            &mut step_pts[l],
            &mut tort_p[l],
            &mut tort_a[l],
            &mut tort_b[l],
            &mut hare_p[l],
            &mut hare_a[l],
            &mut hare_b[l],
            &mut power[l],
            &mut lam[l],
            &mut iters[l],
            &mut lane_divs[l],
        );
        lane_steps[l] = 1;
    }

    let mut c = FieldCounters::default();
    let t_walk = Instant::now();

    // Scratch arrays for 4-way Montgomery simultaneous inversion (zero heap alloc inside loop)
    let mut act_lanes = [0usize; 8];
    let mut act_idx = [0usize; 8];
    let mut act_num = [0u64; 8];
    let mut act_den = [0u64; 8];
    let mut act_pref = [0u64; 8];
    let mut act_x1 = [0u64; 8];
    let mut act_y1 = [0u64; 8];
    let mut act_x2 = [0u64; 8];

    loop {
        let mut remaining = 0usize;
        let mut batch_m = 0usize;

        for l in 0..n_lanes {
            if done[l] {
                continue;
            }
            if tort_p[l] == hare_p[l] {
                let db = sub_mod(hare_b[l], tort_b[l], curve.order);
                let mut solved = false;
                if db != 0 {
                    let da = sub_mod(tort_a[l], hare_a[l], curve.order);
                    let mut tmp_c = FieldCounters::default();
                    let db_inv = fp_inv(db, curve.order, &mut tmp_c);
                    let k_cand = ((da as u128 * db_inv as u128) % curve.order as u128) as u64;
                    if curve.scalar_mul(k_cand, curve.gen, &mut tmp_c) == targets[l].1 {
                        rec_k[l] = k_cand;
                        done[l] = true;
                        solved = true;
                    } else {
                        let k_neg = neg_mod(k_cand, curve.order);
                        if curve.scalar_mul(k_neg, curve.gen, &mut tmp_c) == targets[l].1 {
                            rec_k[l] = k_neg;
                            done[l] = true;
                            solved = true;
                        }
                    }
                }
                if !solved {
                    restarts[l] += 1;
                    if restarts[l] >= 64 {
                        done[l] = true;
                    } else {
                        init_lane(
                            l,
                            &mut rngs[l],
                            &mut step_u[l],
                            &mut step_v[l],
                            &mut step_pts[l],
                            &mut tort_p[l],
                            &mut tort_a[l],
                            &mut tort_b[l],
                            &mut hare_p[l],
                            &mut hare_a[l],
                            &mut hare_b[l],
                            &mut power[l],
                            &mut lam[l],
                            &mut iters[l],
                            &mut lane_divs[l],
                        );
                    }
                }
                if done[l] {
                    continue;
                }
            } else if iters[l] >= max_iter {
                restarts[l] += 1;
                if restarts[l] >= 64 {
                    done[l] = true;
                    continue;
                }
                init_lane(
                    l,
                    &mut rngs[l],
                    &mut step_u[l],
                    &mut step_v[l],
                    &mut step_pts[l],
                    &mut tort_p[l],
                    &mut tort_a[l],
                    &mut tort_b[l],
                    &mut hare_p[l],
                    &mut hare_a[l],
                    &mut hare_b[l],
                    &mut power[l],
                    &mut lam[l],
                    &mut iters[l],
                    &mut lane_divs[l],
                );
            }

            remaining += 1;
            if power[l] == lam[l] {
                tort_p[l] = hare_p[l];
                tort_a[l] = hare_a[l];
                tort_b[l] = hare_b[l];
                power[l] <<= 1;
                lam[l] = 0;
            }
            let idx = pick_idx(hare_p[l], &mut lane_divs[l]);
            let p2 = step_pts[l][idx];
            match (hare_p[l], p2) {
                (Point::Aff(x1, y1), Point::Aff(x2, y2)) if x1 != x2 => {
                    act_lanes[batch_m] = l;
                    act_idx[batch_m] = idx;
                    act_x1[batch_m] = x1;
                    act_y1[batch_m] = y1;
                    act_x2[batch_m] = x2;
                    act_num[batch_m] = fp_sub(y2, y1, curve.p);
                    act_den[batch_m] = fp_sub(x2, x1, curve.p);
                    batch_m += 1;
                }
                _ => {
                    let p_sum = curve.add(hare_p[l], p2, &mut c);
                    let a_sum = add_mod(hare_a[l], step_u[l][idx], curve.order);
                    let b_sum = add_mod(hare_b[l], step_v[l][idx], curve.order);
                    let (pc, ac, bc, fl) = canon_state(p_sum, a_sum, b_sum);
                    if fl && pick_idx(pc, &mut lane_divs[l]) == idx {
                        let p_dbl = curve.add(pc, pc, &mut c);
                        let (pc2, ac2, bc2, _) = canon_state(
                            p_dbl,
                            add_mod(ac, ac, curve.order),
                            add_mod(bc, bc, curve.order),
                        );
                        hare_p[l] = pc2;
                        hare_a[l] = ac2;
                        hare_b[l] = bc2;
                    } else {
                        hare_p[l] = pc;
                        hare_a[l] = ac;
                        hare_b[l] = bc;
                    }
                    lam[l] += 1;
                    iters[l] += 1;
                    lane_steps[l] += 1;
                }
            }
        }

        if remaining == 0 {
            break;
        }

        if batch_m > 0 {
            // Montgomery simultaneous inversion of act_den[0..batch_m]
            act_pref[0] = act_den[0];
            for j in 1..batch_m {
                act_pref[j] =
                    fp_mul_barrett(act_pref[j - 1], act_den[j], curve.p, curve.barrett_mu, &mut c);
            }
            let mut inv_acc = fp_inv(act_pref[batch_m - 1], curve.p, &mut c);
            for j in (0..batch_m).rev() {
                let inv_j = if j == 0 {
                    inv_acc
                } else {
                    let v = fp_mul_barrett(inv_acc, act_pref[j - 1], curve.p, curve.barrett_mu, &mut c);
                    inv_acc = fp_mul_barrett(inv_acc, act_den[j], curve.p, curve.barrett_mu, &mut c);
                    v
                };
                let l = act_lanes[j];
                let idx = act_idx[j];
                let x1 = act_x1[j];
                let y1 = act_y1[j];
                let x2 = act_x2[j];
                let lam_s = fp_mul_barrett(act_num[j], inv_j, curve.p, curve.barrett_mu, &mut c);
                let lam2 = fp_mul_barrett(lam_s, lam_s, curve.p, curve.barrett_mu, &mut c);
                let x3 = fp_sub(fp_sub(lam2, x1, curve.p), x2, curve.p);
                let y3 = fp_sub(
                    fp_mul_barrett(lam_s, fp_sub(x1, x3, curve.p), curve.p, curve.barrett_mu, &mut c),
                    y1,
                    curve.p,
                );
                let a_sum = add_mod(hare_a[l], step_u[l][idx], curve.order);
                let b_sum = add_mod(hare_b[l], step_v[l][idx], curve.order);
                let (pc, ac, bc, fl) = canon_state(Point::Aff(x3, y3), a_sum, b_sum);
                if fl && pick_idx(pc, &mut lane_divs[l]) == idx {
                    let p_dbl = curve.add(pc, pc, &mut c);
                    let (pc2, ac2, bc2, _) = canon_state(
                        p_dbl,
                        add_mod(ac, ac, curve.order),
                        add_mod(bc, bc, curve.order),
                    );
                    hare_p[l] = pc2;
                    hare_a[l] = ac2;
                    hare_b[l] = bc2;
                } else {
                    hare_p[l] = pc;
                    hare_a[l] = ac;
                    hare_b[l] = bc;
                }
                lam[l] += 1;
                iters[l] += 1;
                lane_steps[l] += 1;
            }
        }
    }

    let total_ms = t_walk.elapsed().as_secs_f64() * 1000.0;
    let total_steps_all: u64 = lane_steps.iter().sum::<u64>().max(1);
    let total_ops30 = c.ops30();

    (0..n_lanes)
        .map(|l| {
            let frac = (lane_steps[l] as f64) / (total_steps_all as f64);
            RhoSolveResult {
                verified: done[l] && rec_k[l] == targets[l].0,
                recovered_k: rec_k[l],
                group_steps: lane_steps[l],
                cfrac_divs: lane_divs[l],
                fmul: ((c.fmul as f64) * frac).round() as u64,
                finv: ((c.finv as f64) * frac).round() as u64,
                ops30: ((total_ops30 as f64) * frac).round() as u64,
                wall_ms: total_ms * frac,
                peak_bytes,
                restarts: restarts[l],
            }
        })
        .collect()
}

#[derive(Clone, Debug)]
pub struct SmoothXProbeResult {
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub fb_size: usize,
    pub smooth_relations_collected: usize,
    pub linear_rank: usize,
    pub extra_rows_checked: usize,
    pub extra_rows_consistent: usize,
    pub recovered: bool,
    pub wall_ms: f64,
}

fn factor_over_primes(mut val: u64, primes: &[u64]) -> Option<Vec<u64>> {
    if val == 0 {
        return None;
    }
    let mut exps = vec![0u64; primes.len()];
    for (i, &p) in primes.iter().enumerate() {
        while val.is_multiple_of(p) {
            val /= p;
            exps[i] += 1;
        }
        if val == 1 {
            return Some(exps);
        }
    }
    if val == 1 { Some(exps) } else { None }
}

/// Panel 4 Arm 5: Attempted B-smooth-x Index Calculus on cold prime-order E(F_p).
/// Collects K + extra smooth-x points [r]G, solves linear system mod N, tests overdetermined
/// consistency & target recovery -> expected 0/28 cold recoveries.
pub fn probe_ec_smooth_x_ic(
    curve: &Curve,
    target_q: Point,
    bound: u64,
    extra: usize,
    rng: &mut SplitMix64,
) -> SmoothXProbeResult {
    let t0 = Instant::now();
    let fb = small_primes_up_to(bound);
    let k = fb.len();
    let n = curve.order;
    let mut c = FieldCounters::default();

    let mut rows: Vec<(Vec<u64>, u64)> = Vec::new();
    let mut trials = 0usize;
    while rows.len() < k + extra && trials < 200_000 {
        trials += 1;
        let r = 1 + rng.gen_range(n - 1);
        if let Point::Aff(x, _) = curve.scalar_mul(r, curve.gen, &mut c) {
            if let Some(exps) = factor_over_primes(x, &fb) {
                rows.push((exps, r));
            }
        }
    }

    // Gaussian elimination mod prime n on first k+extra rows
    let mut mat: Vec<Vec<u64>> = rows
        .iter()
        .map(|(e, r)| {
            let mut row: Vec<u64> = e.iter().map(|&v| v % n).collect();
            row.push(*r % n);
            row
        })
        .collect();

    let m = mat.len();
    let mut piv_row = 0usize;
    let mut piv_cols = Vec::new();
    for col in 0..k {
        let mut found = None;
        for (r, row) in mat.iter().enumerate().skip(piv_row) {
            if row[col] != 0 {
                found = Some(r);
                break;
            }
        }
        let Some(fr) = found else {
            continue;
        };
        mat.swap(piv_row, fr);
        let inv = fp_inv(mat[piv_row][col], n, &mut c);
        for v in &mut mat[piv_row][col..=k] {
            *v = ((u128::from(*v) * u128::from(inv)) % u128::from(n)) as u64;
        }
        let prow = mat[piv_row].clone();
        for (r, row) in mat.iter_mut().enumerate() {
            if r != piv_row && row[col] != 0 {
                let fac = row[col];
                for col2 in col..=k {
                    let sub = ((u128::from(fac) * u128::from(prow[col2])) % u128::from(n)) as u64;
                    row[col2] = sub_mod(row[col2], sub, n);
                }
            }
        }
        piv_cols.push((piv_row, col));
        piv_row += 1;
        if piv_row >= m {
            break;
        }
    }

    let extra_rows_checked = m.saturating_sub(piv_row);
    let extra_rows_consistent = mat[piv_row..m].iter().filter(|row| row[k] == 0).count();

    // Extract purported logs `ell` from solved pivot rows (0 for free vars)
    let mut ell = vec![0u64; k];
    for &(r, col) in &piv_cols {
        ell[col] = mat[r][k];
    }

    // Try shifted target Q + [t]G with smooth x-coordinate
    let mut recovered = false;
    for _ in 0..50_000 {
        let t = 1 + rng.gen_range(n - 1);
        let qt = curve.add(target_q, curve.scalar_mul(t, curve.gen, &mut c), &mut c);
        if let Point::Aff(x, _) = qt {
            if let Some(exps) = factor_over_primes(x, &fb) {
                let mut log_sum = 0u64;
                for i in 0..k {
                    let term = ((u128::from(exps[i] % n) * u128::from(ell[i])) % u128::from(n)) as u64;
                    log_sum = add_mod(log_sum, term, n);
                }
                let k_cand = sub_mod(log_sum, t, n);
                if curve.scalar_mul(k_cand, curve.gen, &mut c) == target_q {
                    recovered = true;
                }
                break;
            }
        }
    }

    SmoothXProbeResult {
        bits: curve.bits,
        p: curve.p,
        order: curve.order,
        fb_size: k,
        smooth_relations_collected: rows.len(),
        linear_rank: piv_row,
        extra_rows_checked,
        extra_rows_consistent,
        recovered,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}
