#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::time::Instant;

// ---------------------------------------------------------------------------
// Deterministic PRNG (splitmix64-v1)
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    pub fn next_range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }

    pub fn next_in(&mut self, lo: u64, hi_inclusive: u64) -> u64 {
        assert!(lo <= hi_inclusive);
        lo + self.next_range(hi_inclusive - lo + 1)
    }
}

// ---------------------------------------------------------------------------
// Counted Prime-Field Arithmetic
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, Default)]
pub struct FieldCounter {
    pub fmul: u64,
    pub finv: u64,
    pub ec_fmul: u64,
    pub ec_finv: u64,
    pub legendre_fmul: u64,
    pub ec_adds: u64,
}

impl FieldCounter {
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }

    pub fn ec_ops30(&self) -> u64 {
        self.ec_fmul + 30 * self.ec_finv
    }
}

#[inline]
pub fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    let s = a as u128 + b as u128;
    if s >= m as u128 {
        (s - m as u128) as u64
    } else {
        s as u64
    }
}

#[inline]
pub fn sub_mod(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % (m as u128)) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut res = 1u64 % m;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mul_mod(res, base, m);
        }
        base = mul_mod(base, base, m);
        exp >>= 1;
    }
    res
}

pub fn inv_mod(a: u64, m: u64) -> Option<u64> {
    let a = a % m;
    if a == 0 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
    let mut new_r: i128 = a as i128;
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    if r != 1 {
        return None;
    }
    if t < 0 {
        t += m as i128;
    }
    Some(t as u64)
}

pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &p in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d.is_multiple_of(2) {
        d /= 2;
        s += 1;
    }
    for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if a >= n {
            continue;
        }
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut comp = true;
        for _ in 1..s {
            x = mul_mod(x, x, n);
            if x == n - 1 {
                comp = false;
                break;
            }
        }
        if comp {
            return false;
        }
    }
    true
}

/// Exact binary Jacobi / Legendre symbol (a / n) in {-1, 0, +1} for odd n >= 3.
pub fn jacobi_symbol(mut a: u64, mut n: u64) -> i8 {
    assert!(n >= 3 && n % 2 == 1);
    a %= n;
    let mut res: i8 = 1;
    while a != 0 {
        let tz = a.trailing_zeros();
        a >>= tz;
        if tz % 2 == 1 {
            let r = n & 7;
            if r == 3 || r == 5 {
                res = -res;
            }
        }
        if (a & 3) == 3 && (n & 3) == 3 {
            res = -res;
        }
        std::mem::swap(&mut a, &mut n);
        a %= n;
    }
    if n == 1 {
        res
    } else {
        0
    }
}

/// Exact Euler criterion Legendre symbol counting every F_p multiplication.
pub fn legendre_euler_counted(a: u64, p: u64, ctr: &mut FieldCounter) -> i8 {
    let mut base = a % p;
    if base == 0 {
        return 0;
    }
    let mut exp = (p - 1) >> 1;
    let mut res = 1u64;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mul_mod(res, base, p);
            ctr.fmul += 1;
            ctr.legendre_fmul += 1;
        }
        exp >>= 1;
        if exp > 0 {
            base = mul_mod(base, base, p);
            ctr.fmul += 1;
            ctr.legendre_fmul += 1;
        }
    }
    if res == 1 {
        1
    } else if res == p - 1 {
        -1
    } else {
        0
    }
}

#[inline]
pub fn legendre_bit(sym: i8) -> u8 {
    if sym == 1 {
        1
    } else {
        0
    }
}

/// O(p) Legendre symbol table chi[x] = (x / p) for all 0 <= x < p.
pub fn build_chi_table(p: u64) -> Vec<i8> {
    let len = p as usize;
    let mut chi = vec![-1i8; len];
    chi[0] = 0;
    let half = (p - 1) / 2;
    for r in 1..=half {
        let sq = ((r as u128 * r as u128) % (p as u128)) as usize;
        chi[sq] = 1;
    }
    chi
}

// ---------------------------------------------------------------------------
// Short-Weierstrass Elliptic Curve E(F_p): y^2 = x^3 + a*x + b
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub g: Point,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Affine(u64, u64),
}

impl Curve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                let lhs = mul_mod(y, y, self.p);
                let x2 = mul_mod(x, x, self.p);
                let x3 = mul_mod(x2, x, self.p);
                let ax = mul_mod(self.a, x, self.p);
                let rhs = add_mod(add_mod(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    #[inline]
    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => {
                if y == 0 {
                    Point::Affine(x, 0)
                } else {
                    Point::Affine(x, self.p - y)
                }
            }
        }
    }

    pub fn add_counted(&self, p1: Point, p2: Point, ctr: &mut FieldCounter) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (p, Point::Inf) => p,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                let p = self.p;
                ctr.ec_adds += 1;
                if x1 == x2 {
                    if add_mod(y1, y2, p) == 0 {
                        return Point::Inf;
                    }
                    // Point doubling: lambda = (3*x1^2 + a) / (2*y1)
                    let x1_sq = mul_mod(x1, x1, p);
                    let num = add_mod(add_mod(add_mod(x1_sq, x1_sq, p), x1_sq, p), self.a, p);
                    let den = add_mod(y1, y1, p);
                    let inv = inv_mod(den, p).expect("non-zero 2*y1");
                    let lam = mul_mod(num, inv, p);
                    let lam2 = mul_mod(lam, lam, p);
                    let x3 = sub_mod(sub_mod(lam2, x1, p), x1, p);
                    let dx = sub_mod(x1, x3, p);
                    let y3 = sub_mod(mul_mod(lam, dx, p), y1, p);
                    ctr.fmul += 4;
                    ctr.ec_fmul += 4;
                    ctr.finv += 1;
                    ctr.ec_finv += 1;
                    Point::Affine(x3, y3)
                } else {
                    // Point addition: lambda = (y2 - y1) / (x2 - x1)
                    let num = sub_mod(y2, y1, p);
                    let den = sub_mod(x2, x1, p);
                    let inv = inv_mod(den, p).expect("non-zero x2 - x1");
                    let lam = mul_mod(num, inv, p);
                    let lam2 = mul_mod(lam, lam, p);
                    let x3 = sub_mod(sub_mod(lam2, x1, p), x2, p);
                    let dx = sub_mod(x1, x3, p);
                    let y3 = sub_mod(mul_mod(lam, dx, p), y1, p);
                    ctr.fmul += 3;
                    ctr.ec_fmul += 3;
                    ctr.finv += 1;
                    ctr.ec_finv += 1;
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn add_uncounted(&self, p1: Point, p2: Point) -> Point {
        let mut dummy = FieldCounter::default();
        self.add_counted(p1, p2, &mut dummy)
    }

    pub fn mul_counted(&self, mut base: Point, mut k: u64, ctr: &mut FieldCounter) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_counted(acc, base, ctr);
            }
            k >>= 1;
            if k > 0 {
                base = self.add_counted(base, base, ctr);
            }
        }
        acc
    }

    pub fn mul_uncounted(&self, base: Point, k: u64) -> Point {
        let mut dummy = FieldCounter::default();
        self.mul_counted(base, k, &mut dummy)
    }
}

pub fn sample_prime_with_mod4(
    rng: &mut SplitMix64,
    bits: u32,
    want_mod4: Option<u64>,
    used: &[u64],
    min_p: u64,
) -> u64 {
    let lo = (1u64 << (bits - 1)).max(min_p);
    let hi = (1u64 << bits) - 1;
    assert!(lo <= hi, "empty prime range [{lo}, {hi}] for {bits}b");
    for _ in 0..100_000 {
        let mut cand = rng.next_in(lo, hi) | 1;
        if let Some(m4) = want_mod4 {
            cand = (cand & !3) | m4;
            if cand < lo {
                cand += 4;
            }
            if cand > hi {
                cand -= 4;
            }
        }
        if cand >= lo && cand <= hi && is_prime(cand) && !used.contains(&cand) {
            return cand;
        }
    }
    panic!("exhausted prime sampling for bits={bits} want_mod4={want_mod4:?}");
}

pub fn sample_prime_order_curve(
    rng: &mut SplitMix64,
    bits: u32,
    want_mod4: Option<u64>,
    min_order: u64,
    max_order: u64,
    used_primes: &mut Vec<u64>,
) -> (Curve, Vec<i8>) {
    let min_p = if min_order > 64 {
        let s = (min_order as f64).sqrt() as u64;
        min_order.saturating_sub(2 * s + 1)
    } else {
        5
    };
    for _attempt in 0..500 {
        let p = sample_prime_with_mod4(rng, bits, want_mod4, used_primes, min_p);
        let chi = build_chi_table(p);
        let tries = if p < 2048 { 400 } else { 80 };
        for _ in 0..tries {
            let a = rng.next_in(1, p - 1);
            let b = rng.next_in(1, p - 1);
            let a3 = mul_mod(mul_mod(a, a, p), a, p);
            let b2 = mul_mod(b, b, p);
            let disc = add_mod(mul_mod(4, a3, p), mul_mod(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            let mut sum: i64 = 0;
            for x in 0..p {
                let x2 = mul_mod(x, x, p);
                let x3 = mul_mod(x2, x, p);
                let rhs = add_mod(add_mod(x3, mul_mod(a, x, p), p), b, p);
                sum += chi[rhs as usize] as i64;
            }
            let order = (p as i64 + 1 + sum) as u64;
            if order < min_order || order > max_order || !is_prime(order) || order == p {
                continue;
            }
            // Find generator G with x != 0 and y != 0
            for _ in 0..200 {
                let x = rng.next_in(1, p - 1);
                let x2 = mul_mod(x, x, p);
                let x3 = mul_mod(x2, x, p);
                let rhs = add_mod(add_mod(x3, mul_mod(a, x, p), p), b, p);
                if chi[rhs as usize] == 1 {
                    if let Some(y) = sqrt_mod_prime(rhs, p) {
                        if y > 0 {
                            let c = Curve {
                                p,
                                a,
                                b,
                                order,
                                g: Point::Affine(x, y),
                            };
                            assert!(c.is_on_curve(c.g));
                            assert_eq!(c.mul_uncounted(c.g, order), Point::Inf);
                            used_primes.push(p);
                            return (c, chi);
                        }
                    }
                }
            }
        }
    }
    panic!("failed to sample prime-order curve for bits={bits}");
}

/// Tonelli-Shanks square root mod odd prime p.
pub fn sqrt_mod_prime(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if jacobi_symbol(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while jacobi_symbol(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(n, q, p);
    let mut r = pow_mod(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mul_mod(t, t, p);
        while tt != 1 {
            tt = mul_mod(tt, tt, p);
            i += 1;
        }
        let b = pow_mod(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_mod(b, b, p);
        t = mul_mod(t, c, p);
        r = mul_mod(r, b, p);
    }
    Some(r)
}

// ---------------------------------------------------------------------------
// Statistical Helpers: OLS, Exact ROC AUC, Miller-Madow Bias-Corrected MI
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
    pub n: usize,
}

fn t_crit_975(df: usize) -> f64 {
    match df {
        1 => 12.7062,
        2 => 4.3027,
        3 => 3.1824,
        4 => 2.7764,
        5 => 2.5706,
        6 => 2.4469,
        7 => 2.3646,
        8 => 2.3060,
        9 => 2.2622,
        10 => 2.2281,
        11 => 2.2010,
        12 => 2.1788,
        13 => 2.1604,
        14 => 2.1448,
        15 => 2.1314,
        16 => 2.1199,
        17 => 2.1098,
        18 => 2.1009,
        19 => 2.0930,
        20 => 2.0860,
        21 => 2.0796,
        22 => 2.0739,
        23 => 2.0687,
        24 => 2.0639,
        25 => 2.0595,
        26 => 2.0555,
        27 => 2.0518,
        28 => 2.0484,
        29 => 2.0452,
        30 => 2.0423,
        _ => 1.96 + 2.4 / (df as f64),
    }
}

pub fn ols_log2(xs: &[f64], ys: &[f64]) -> OlsFit {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len();
    assert!(n >= 3);
    let lx: Vec<f64> = xs.iter().map(|v| v.log2()).collect();
    let ly: Vec<f64> = ys.iter().map(|v| v.log2()).collect();
    let mx = lx.iter().sum::<f64>() / n as f64;
    let my = ly.iter().sum::<f64>() / n as f64;
    let mut sxx = 0.0;
    let mut syy = 0.0;
    let mut sxy = 0.0;
    for i in 0..n {
        let dx = lx[i] - mx;
        let dy = ly[i] - my;
        sxx += dx * dx;
        syy += dy * dy;
        sxy += dx * dy;
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for i in 0..n {
        let resid = ly[i] - (slope * lx[i] + intercept);
        sse += resid * resid;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let df = n - 2;
    let se_slope = (sse / (df as f64) / sxx).sqrt();
    let half_w = t_crit_975(df) * se_slope;
    OlsFit {
        slope,
        intercept,
        r2,
        ci95_lo: slope - half_w,
        ci95_hi: slope + half_w,
        n,
    }
}

/// Exact ROC AUC via Mann-Whitney U on discrete integer scores in [0, num_vals).
pub fn roc_auc_discrete(scores: &[usize], labels: &[u8], num_vals: usize) -> f64 {
    assert_eq!(scores.len(), labels.len());
    let mut cnt0 = vec![0u64; num_vals];
    let mut cnt1 = vec![0u64; num_vals];
    let mut n0 = 0u64;
    let mut n1 = 0u64;
    for (&s, &y) in scores.iter().zip(labels.iter()) {
        if y == 0 {
            cnt0[s] += 1;
            n0 += 1;
        } else {
            cnt1[s] += 1;
            n1 += 1;
        }
    }
    if n0 == 0 || n1 == 0 {
        return 0.5;
    }
    let mut cum0 = 0u64;
    let mut concordant_x2 = 0u128;
    for v in 0..num_vals {
        let c0 = cnt0[v] as u128;
        let c1 = cnt1[v] as u128;
        concordant_x2 += c1 * (2 * (cum0 as u128) + c0);
        cum0 += cnt0[v];
    }
    (concordant_x2 as f64) / (2.0 * (n0 as f64) * (n1 as f64))
}

/// Miller-Madow bias-corrected mutual information in bits (clamped at 0.0).
pub fn mi_bias_corrected_bits(xs: &[usize], ys: &[usize], nx: usize, ny: usize) -> f64 {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    if n == 0.0 {
        return 0.0;
    }
    let mut joint = vec![0u64; nx * ny];
    let mut px = vec![0u64; nx];
    let mut py = vec![0u64; ny];
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        joint[x * ny + y] += 1;
        px[x] += 1;
        py[y] += 1;
    }
    let mut mi_raw = 0.0;
    for x in 0..nx {
        if px[x] == 0 {
            continue;
        }
        for y in 0..ny {
            let c = joint[x * ny + y];
            if c == 0 {
                continue;
            }
            let pxy = c as f64 / n;
            let pxv = px[x] as f64 / n;
            let pyv = py[y] as f64 / n;
            mi_raw += pxy * (pxy / (pxv * pyv)).log2();
        }
    }
    let kx = px.iter().filter(|&&c| c > 0).count();
    let ky = py.iter().filter(|&&c| c > 0).count();
    let bias = ((kx.saturating_sub(1) * ky.saturating_sub(1)) as f64)
        / (2.0 * n * std::f64::consts::LN_2);
    (mi_raw - bias).max(0.0)
}

// ---------------------------------------------------------------------------
// Panel 1: Shifted Legendre PRF Equivariance & Khovratovich/Beullens Attack
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct Panel1PrimeRow {
    pub bits: u32,
    pub p: u64,
    pub mod4: u64,
    pub equivariance_checked: usize,
    pub equivariance_passed: usize,
    pub square_invariance_passed: usize,
    pub t_table: u64,
    pub tmd_verified: bool,
    pub tmd_trials_verified: usize,
    pub tmd_mean_online_probes: f64,
    pub tmd_mean_online_ops: f64,
    pub tmd_wall_ms: f64,
    pub khov_verified: bool,
    pub khov_queries: u64,
    pub khov_extracted_windows: u64,
    pub khov_scan_ops: u64,
    pub khov_total_ops: u64,
    pub naive_verified: bool,
    pub naive_scan_ops: u64,
    pub speedup_tmd_vs_naive: f64,
    pub speedup_khov_vs_naive: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1Summary {
    pub rows: Vec<Panel1PrimeRow>,
    pub total_primes: usize,
    pub total_equivariance_checked: usize,
    pub total_equivariance_passed: usize,
    pub total_square_invariance_passed: usize,
    pub tmd_recovered: usize,
    pub tmd_trials_total: usize,
    pub tmd_trials_recovered: usize,
    pub khov_recovered: usize,
    pub naive_recovered: usize,
    pub tmd_online_probes_ols: OlsFit,
    pub tmd_online_ops_ols: OlsFit,
    pub khov_queries_ols: OlsFit,
    pub khov_total_ops_ols: OlsFit,
    pub naive_ops_ols: OlsFit,
    pub min_speedup_tmd_vs_naive: f64,
    pub max_speedup_tmd_vs_naive: f64,
    pub bits_20_mean_speedup_tmd_vs_naive: f64,
    pub bits_20_mean_speedup_khov_vs_naive: f64,
}

#[inline]
fn legendre_window_24(chi: &[i8], start: u64, p: u64, win_len: usize) -> Option<u32> {
    let mut w = 0u32;
    for j in 0..win_len {
        let idx = ((start + j as u64) % p) as usize;
        let s = chi[idx];
        if s == 0 {
            return None;
        }
        w = (w << 1) | (legendre_bit(s) as u32);
    }
    Some(w)
}

fn verify_prf_key(chi: &[i8], p: u64, k_cand: u64, k_secret: u64, verify_queries: usize) -> bool {
    for t in 0..verify_queries as u64 {
        let a = (t * 97 + 13) % p;
        let v1 = chi[((a + k_cand) % p) as usize];
        let v2 = chi[((a + k_secret) % p) as usize];
        if v1 != v2 {
            return false;
        }
    }
    k_cand == k_secret
}

#[derive(Clone, Copy, Debug)]
pub struct Panel1Config {
    pub equiv_per_prime: usize,
    pub win_len: usize,
    pub verify_queries: usize,
    pub tmd_trials: usize,
    pub seed_primes: u64,
    pub seed_equiv: u64,
    pub seed_keys: u64,
}

pub fn run_panel1(prime_bits: &[u32], cfg: Panel1Config) -> Panel1Summary {
    let Panel1Config {
        equiv_per_prime,
        win_len,
        verify_queries,
        tmd_trials,
        seed_primes,
        seed_equiv,
        seed_keys,
    } = cfg;
    let mut rng_p = SplitMix64::new(seed_primes);
    let mut rng_eq = SplitMix64::new(seed_equiv);
    let mut rng_k = SplitMix64::new(seed_keys);
    let mut used = Vec::new();
    let mut rows = Vec::with_capacity(prime_bits.len());
    let mask_w: u32 = if win_len == 32 {
        u32::MAX
    } else {
        (1u32 << win_len) - 1
    };

    for (idx, &bits) in prime_bits.iter().enumerate() {
        let want_mod4 = if idx % 2 == 0 { Some(3) } else { Some(1) };
        let p = sample_prime_with_mod4(&mut rng_p, bits, want_mod4, &used, 5);
        used.push(p);
        let chi = build_chi_table(p);

        // 1A: Exact multiplicative equivariance & square invariance
        let mut eq_pass = 0usize;
        let mut sq_pass = 0usize;
        for _ in 0..equiv_per_prime {
            let c = rng_eq.next_in(1, p - 1);
            let a = rng_eq.next_in(0, p - 1);
            let k = rng_eq.next_in(0, p - 1);
            let ak = add_mod(a, k, p);
            let cak = mul_mod(c, ak, p);
            let ca_ck = add_mod(mul_mod(c, a, p), mul_mod(c, k, p), p);
            assert_eq!(cak, ca_ck);
            let lhs = chi[ca_ck as usize];
            let rhs = chi[c as usize] * chi[ak as usize];
            if lhs == rhs {
                eq_pass += 1;
            }
            let c2 = mul_mod(c, c, p);
            let c2ak = add_mod(mul_mod(c2, a, p), mul_mod(c2, k, p), p);
            if chi[c2ak as usize] == chi[ak as usize] {
                sq_pass += 1;
            }
        }

        // 1B-1: Khovratovich / Beullens TMD table-collision (key-independent table T = ceil(p^(2/3)))
        let t_table = ((p as f64).powf(2.0 / 3.0).ceil() as u64)
            .max(64)
            .min(p - win_len as u64 - 1);
        let mut table: HashMap<u32, Vec<u64>> = HashMap::with_capacity(t_table as usize + 64);
        for x in 1..=t_table {
            if let Some(w) = legendre_window_24(&chi, x, p, win_len) {
                table.entry(w).or_default().push(x);
            }
        }

        let mut tmd_trials_ok = 0usize;
        let mut khov_trials_ok = 0usize;
        let mut naive_trials_ok = 0usize;
        let mut sum_probes = 0u64;
        let mut sum_online_ops = 0u64;
        let mut sum_khov_scan = 0u64;
        let mut sum_khov_total = 0u64;
        let mut sum_khov_ext = 0u64;
        let mut sum_naive_ops = 0u64;

        let mut trial_keys = Vec::with_capacity(tmd_trials);
        for _ in 0..tmd_trials {
            trial_keys.push(rng_k.next_in(1, p - 1));
        }

        let mut rng_probe = SplitMix64::new(seed_keys ^ p.wrapping_mul(0x9e37_79b9_7f4a_7c15));
        let t0 = Instant::now();
        for &k_secret in &trial_keys {
            let max_probes = (40 * (p / t_table + 1) + 200).min(p);
            let mut probes = 0u64;
            let mut online_ops = 0u64;
            let mut found = None;
            for _ in 0..max_probes {
                probes += 1;
                let s = rng_probe.next_in(1, p - 1);
                let c = mul_mod(s, s, p); // square multiplier: (c / p) == +1 identically
                let c_inv = inv_mod(c, p).unwrap();
                // Query oracle L_k(c_inv * j) for j = 0..win_len
                let mut w = 0u32;
                let mut zero_hit = None;
                for j in 0..win_len as u64 {
                    let a_j = mul_mod(c_inv, j, p);
                    let sym = chi[add_mod(a_j, k_secret, p) as usize];
                    online_ops += 1;
                    if sym == 0 {
                        let k_cand = sub_mod(0, a_j, p);
                        zero_hit = Some(k_cand);
                        break;
                    }
                    w = (w << 1) | (legendre_bit(sym) as u32);
                }
                if let Some(k_cand) = zero_hit {
                    if verify_prf_key(&chi, p, k_cand, k_secret, verify_queries) {
                        found = Some(k_cand);
                        break;
                    }
                } else if let Some(cands) = table.get(&w) {
                    for &x in cands {
                        let k_cand = mul_mod(x, c_inv, p);
                        if verify_prf_key(&chi, p, k_cand, k_secret, verify_queries) {
                            found = Some(k_cand);
                            break;
                        }
                    }
                    if found.is_some() {
                        break;
                    }
                }
            }
            if found == Some(k_secret) {
                tmd_trials_ok += 1;
            }
            sum_probes += probes;
            sum_online_ops += online_ops;
        }
        let tmd_wall_ms = t0.elapsed().as_secs_f64() * 1000.0 / (tmd_trials as f64);
        let tmd_mean_probes = sum_probes as f64 / (tmd_trials as f64);
        let tmd_mean_ops = sum_online_ops as f64 / (tmd_trials as f64);

        // 1B-2: Zero-precomputation Khovratovich balanced attack (M ~ sqrt(2L)*p^(1/4) queries)
        let m_queries = (((2.0 * win_len as f64).sqrt() * (p as f64).powf(0.25)).ceil() as u64)
            .max(win_len as u64 + 2)
            .min(p - 1);
        for &k_secret in &trial_keys {
            let mut q_syms = Vec::with_capacity(m_queries as usize);
            let mut khov_found = None;
            for r in 0..m_queries {
                let sym = chi[add_mod(r, k_secret, p) as usize];
                if sym == 0 && khov_found.is_none() {
                    let k_cand = sub_mod(0, r, p);
                    if verify_prf_key(&chi, p, k_cand, k_secret, verify_queries) {
                        khov_found = Some(k_cand);
                    }
                }
                q_syms.push(sym);
            }
            let mut ext_map: HashMap<u32, Vec<(u64, u64)>> = HashMap::new();
            let max_d = (m_queries / (win_len as u64)).max(1);
            let mut ext_windows = 0u64;
            for d in 1..=max_d {
                let chi_d = chi[d as usize];
                let max_r = m_queries - (win_len as u64 - 1) * d;
                for r in 0..max_r {
                    let mut w = 0u32;
                    let mut has_zero = false;
                    for j in 0..win_len as u64 {
                        let s = q_syms[(r + j * d) as usize];
                        if s == 0 {
                            has_zero = true;
                            break;
                        }
                        let adj = s * chi_d;
                        w = (w << 1) | (legendre_bit(adj) as u32);
                    }
                    if !has_zero {
                        ext_map.entry(w).or_default().push((d, r));
                        ext_windows += 1;
                    }
                }
            }
            let mut khov_scan_ops = 0u64;
            if khov_found.is_none() {
                let mut w = 0u32;
                let mut valid_run = 0usize;
                for pos in 0..(p + win_len as u64) {
                    let sym = chi[(pos % p) as usize];
                    khov_scan_ops += 1;
                    if sym == 0 {
                        w = 0;
                        valid_run = 0;
                        continue;
                    }
                    w = ((w << 1) | (legendre_bit(sym) as u32)) & mask_w;
                    valid_run += 1;
                    if valid_run >= win_len {
                        let x = (pos + 1 - win_len as u64) % p;
                        if let Some(entries) = ext_map.get(&w) {
                            for &(d, r) in entries {
                                let dx = mul_mod(d, x, p);
                                let k_cand = sub_mod(dx, r % p, p);
                                if verify_prf_key(&chi, p, k_cand, k_secret, verify_queries) {
                                    khov_found = Some(k_cand);
                                    break;
                                }
                            }
                            if khov_found.is_some() {
                                break;
                            }
                        }
                    }
                }
            }
            if khov_found == Some(k_secret) {
                khov_trials_ok += 1;
            }
            sum_khov_ext += ext_windows;
            sum_khov_scan += khov_scan_ops;
            sum_khov_total += m_queries + ext_windows + khov_scan_ops;
        }
        let ext_windows = sum_khov_ext / (tmd_trials as u64);
        let khov_scan_ops = sum_khov_scan / (tmd_trials as u64);
        let khov_total_ops = sum_khov_total / (tmd_trials as u64);

        // 1B-3: Naive O(p) key scan baseline (same 4 keys)
        for &k_secret in &trial_keys {
            let target_w = legendre_window_24(&chi, k_secret, p, win_len);
            let mut naive_scan_ops = 0u64;
            let mut naive_found = None;
            if let Some(tw) = target_w {
                let mut w = 0u32;
                let mut valid_run = 0usize;
                for pos in 0..(p + win_len as u64) {
                    let sym = chi[(pos % p) as usize];
                    naive_scan_ops += 1;
                    if sym == 0 {
                        w = 0;
                        valid_run = 0;
                        continue;
                    }
                    w = ((w << 1) | (legendre_bit(sym) as u32)) & mask_w;
                    valid_run += 1;
                    if valid_run >= win_len && w == tw {
                        let x = (pos + 1 - win_len as u64) % p;
                        if verify_prf_key(&chi, p, x, k_secret, verify_queries) {
                            naive_found = Some(x);
                            break;
                        }
                    }
                }
            } else {
                for x in 1..p {
                    naive_scan_ops += 1;
                    if verify_prf_key(&chi, p, x, k_secret, verify_queries) {
                        naive_found = Some(x);
                        break;
                    }
                }
            }
            if naive_found == Some(k_secret) {
                naive_trials_ok += 1;
            }
            sum_naive_ops += naive_scan_ops;
        }
        let naive_scan_ops = sum_naive_ops / (tmd_trials as u64);

        let speedup_tmd = (naive_scan_ops as f64) / tmd_mean_ops.max(1.0);
        let speedup_khov = (naive_scan_ops as f64) / (khov_total_ops as f64).max(1.0);

        rows.push(Panel1PrimeRow {
            bits,
            p,
            mod4: p % 4,
            equivariance_checked: equiv_per_prime,
            equivariance_passed: eq_pass,
            square_invariance_passed: sq_pass,
            t_table,
            tmd_verified: tmd_trials_ok == tmd_trials,
            tmd_trials_verified: tmd_trials_ok,
            tmd_mean_online_probes: tmd_mean_probes,
            tmd_mean_online_ops: tmd_mean_ops,
            tmd_wall_ms,
            khov_verified: khov_trials_ok == tmd_trials,
            khov_queries: m_queries,
            khov_extracted_windows: ext_windows,
            khov_scan_ops,
            khov_total_ops,
            naive_verified: naive_trials_ok == tmd_trials,
            naive_scan_ops,
            speedup_tmd_vs_naive: speedup_tmd,
            speedup_khov_vs_naive: speedup_khov,
        });
    }

    let ps: Vec<f64> = rows.iter().map(|r| r.p as f64).collect();
    let tmd_probes_v: Vec<f64> = rows.iter().map(|r| r.tmd_mean_online_probes).collect();
    let tmd_ops_v: Vec<f64> = rows.iter().map(|r| r.tmd_mean_online_ops).collect();
    let khov_q_v: Vec<f64> = rows.iter().map(|r| r.khov_queries as f64).collect();
    let khov_tot_v: Vec<f64> = rows.iter().map(|r| r.khov_total_ops as f64).collect();
    let naive_v: Vec<f64> = rows.iter().map(|r| r.naive_scan_ops as f64).collect();

    let b20: Vec<&Panel1PrimeRow> = rows.iter().filter(|r| r.bits == 20).collect();
    let bits_20_mean_speedup_tmd =
        b20.iter().map(|r| r.speedup_tmd_vs_naive).sum::<f64>() / (b20.len().max(1) as f64);
    let bits_20_mean_speedup_khov =
        b20.iter().map(|r| r.speedup_khov_vs_naive).sum::<f64>() / (b20.len().max(1) as f64);

    Panel1Summary {
        total_primes: rows.len(),
        total_equivariance_checked: rows.iter().map(|r| r.equivariance_checked).sum(),
        total_equivariance_passed: rows.iter().map(|r| r.equivariance_passed).sum(),
        total_square_invariance_passed: rows.iter().map(|r| r.square_invariance_passed).sum(),
        tmd_recovered: rows.iter().filter(|r| r.tmd_verified).count(),
        tmd_trials_total: rows.len() * tmd_trials,
        tmd_trials_recovered: rows.iter().map(|r| r.tmd_trials_verified).sum(),
        khov_recovered: rows.iter().filter(|r| r.khov_verified).count(),
        naive_recovered: rows.iter().filter(|r| r.naive_verified).count(),
        tmd_online_probes_ols: ols_log2(&ps, &tmd_probes_v),
        tmd_online_ops_ols: ols_log2(&ps, &tmd_ops_v),
        khov_queries_ols: ols_log2(&ps, &khov_q_v),
        khov_total_ops_ols: ols_log2(&ps, &khov_tot_v),
        naive_ops_ols: ols_log2(&ps, &naive_v),
        min_speedup_tmd_vs_naive: rows
            .iter()
            .map(|r| r.speedup_tmd_vs_naive)
            .fold(f64::INFINITY, f64::min),
        max_speedup_tmd_vs_naive: rows
            .iter()
            .map(|r| r.speedup_tmd_vs_naive)
            .fold(0.0, f64::max),
        bits_20_mean_speedup_tmd_vs_naive: bits_20_mean_speedup_tmd,
        bits_20_mean_speedup_khov_vs_naive: bits_20_mean_speedup_khov,
        rows,
    }
}

// ---------------------------------------------------------------------------
// Panel 2: Exact F_2 Berlekamp-Massey (LFSR Collapse vs E(F_p) Legendre Seq)
// ---------------------------------------------------------------------------

/// Exact Berlekamp-Massey over GF(2).
/// Returns `(L, C)` where `C[0] == 1`, `C.len() == L + 1`, and for every `i >= L`:
/// `XOR_{j=0..=L} (C[j] & s[i - j]) == 0`.
pub fn berlekamp_massey_f2(s: &[u8]) -> (usize, Vec<u8>) {
    let n = s.len();
    let mut c = vec![0u8; n + 1];
    let mut b = vec![0u8; n + 1];
    c[0] = 1;
    b[0] = 1;
    let mut l = 0usize;
    let mut m = 1usize;

    for i in 0..n {
        let mut d = s[i] & 1;
        for j in 1..=l {
            d ^= c[j] & s[i - j];
        }
        if d == 1 {
            let t = c[..=n].to_vec();
            let limit = n - m;
            for j in 0..=limit {
                c[j + m] ^= b[j];
            }
            if 2 * l <= i {
                l = i + 1 - l;
                b = t;
                m = 1;
            } else {
                m += 1;
            }
        } else {
            m += 1;
        }
    }
    (l, c[..=l].to_vec())
}

pub fn verify_bm_annihilation(s: &[u8], l: usize, c: &[u8]) -> bool {
    if c.len() != l + 1 || c[0] != 1 {
        return false;
    }
    for i in l..s.len() {
        let mut acc = 0u8;
        for j in 0..=l {
            acc ^= c[j] & s[i - j];
        }
        if acc != 0 {
            return false;
        }
    }
    true
}

/// Predict next bit s[i] from c[1..=l] and history s[i-l..i].
fn predict_next_bit_f2(history: &[u8], l: usize, c: &[u8]) -> u8 {
    let mut acc = 0u8;
    let len = history.len();
    for j in 1..=l {
        acc ^= c[j] & history[len - j];
    }
    acc
}

/// GF(2) polynomial multiplication mod `mod_poly` (degree `d`, bit `d` set).
fn gf2_poly_mul_mod(mut a: u64, mut b: u64, mod_poly: u64, d: usize) -> u64 {
    let mut res = 0u64;
    let top = 1u64 << d;
    while b > 0 {
        if b & 1 == 1 {
            res ^= a;
        }
        a <<= 1;
        if a & top != 0 {
            a ^= mod_poly;
        }
        b >>= 1;
    }
    res
}

fn gf2_poly_gcd(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        if a == 0 {
            return b;
        }
        let da = 63 - a.leading_zeros();
        let db = 63 - b.leading_zeros();
        if da < db {
            std::mem::swap(&mut a, &mut b);
            continue;
        }
        a ^= b << (da - db);
    }
    a
}

fn gf2_poly_pow_x_mod(mut exp: u64, mod_poly: u64, d: usize) -> u64 {
    let mut res = 1u64;
    let mut base = 2u64; // x
    while exp > 0 {
        if exp & 1 == 1 {
            res = gf2_poly_mul_mod(res, base, mod_poly, d);
        }
        base = gf2_poly_mul_mod(base, base, mod_poly, d);
        exp >>= 1;
    }
    res
}

/// Exact Rabin irreducibility test over GF(2) for degree d <= 20.
pub fn is_irreducible_gf2(poly: u64, d: usize) -> bool {
    if (poly & 1) == 0 || (poly >> d) != 1 {
        return false;
    }
    // Check x^(2^d) == x mod poly
    let mut x_pow = 2u64;
    for _ in 0..d {
        x_pow = gf2_poly_mul_mod(x_pow, x_pow, poly, d);
    }
    if x_pow != 2 {
        return false;
    }
    // Check gcd(x^(2^(d/q)) - x, poly) == 1 for prime divisors q of d
    let mut rem = d;
    let mut q = 2usize;
    while q * q <= rem {
        if rem.is_multiple_of(q) {
            while rem.is_multiple_of(q) {
                rem /= q;
            }
            let e = d / q;
            let mut xp = 2u64;
            for _ in 0..e {
                xp = gf2_poly_mul_mod(xp, xp, poly, d);
            }
            if gf2_poly_gcd(xp ^ 2, poly) != 1 {
                return false;
            }
        }
        q += 1;
    }
    if rem > 1 {
        let e = d / rem;
        let mut xp = 2u64;
        for _ in 0..e {
            xp = gf2_poly_mul_mod(xp, xp, poly, d);
        }
        if gf2_poly_gcd(xp ^ 2, poly) != 1 {
            return false;
        }
    }
    true
}

/// Exact primitivity test over GF(2) for degree d <= 20 (period == 2^d - 1).
pub fn is_primitive_gf2(poly: u64, d: usize) -> bool {
    if !is_irreducible_gf2(poly, d) {
        return false;
    }
    let ord = (1u64 << d) - 1;
    let mut rem = ord;
    let mut q = 2u64;
    while q * q <= rem {
        if rem.is_multiple_of(q) {
            while rem.is_multiple_of(q) {
                rem /= q;
            }
            if gf2_poly_pow_x_mod(ord / q, poly, d) == 1 {
                return false;
            }
        }
        q += 1;
    }
    if rem > 1 && gf2_poly_pow_x_mod(ord / rem, poly, d) == 1 {
        return false;
    }
    true
}

/// Generate LFSR sequence of length `seq_len` from connection polynomial `poly` (bit 0 = 1, bit d = 1).
pub fn generate_lfsr_seq(poly: u64, d: usize, init: u64, seq_len: usize) -> Vec<u8> {
    let mut seq = Vec::with_capacity(seq_len);
    for i in 0..d {
        seq.push(((init >> i) & 1) as u8);
    }
    for i in d..seq_len {
        let mut next = 0u8;
        for j in 1..=d {
            if ((poly >> j) & 1) == 1 {
                next ^= seq[i - j];
            }
        }
        seq.push(next);
    }
    seq
}

#[derive(Clone, Debug)]
pub struct Panel2LfsrRow {
    pub degree: usize,
    pub poly_hex: String,
    pub seq_len: usize,
    pub bm_lc_from_2d: usize,
    pub exact_poly_recovered: bool,
    pub predicted_bits: usize,
    pub correct_bits: usize,
    pub next_bit_acc: f64,
    pub auc: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2EcRow {
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub seq_len: usize,
    pub lc_full: usize,
    pub lc_over_n: f64,
    pub lc_over_len: f64,
    pub bm_verified: bool,
    pub half_split_acc: f64,
    pub half_split_auc: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2Summary {
    pub lfsr_rows: Vec<Panel2LfsrRow>,
    pub ec_rows: Vec<Panel2EcRow>,
    pub lfsr_total: usize,
    pub lfsr_exact_recovered: usize,
    pub lfsr_min_auc: f64,
    pub ec_total: usize,
    pub ec_in_band_047_053: usize,
    pub ec_low_complexity_collapses: usize,
    pub ec_min_lc_over_n: f64,
    pub ec_max_lc_over_n: f64,
    pub ec_mean_lc_over_n: f64,
    pub ec_lc_ols: OlsFit,
    pub ec_mean_half_split_auc: f64,
}

pub fn run_panel2(
    lfsr_degrees: &[usize],
    lfsr_seq_len: usize,
    ec_curve_bits: &[u32],
    ec_min_order: u64,
    ec_max_order: u64,
    seed_lfsr: u64,
    seed_ec: u64,
) -> Panel2Summary {
    let mut rng_l = SplitMix64::new(seed_lfsr);
    let mut used_polys: Vec<u64> = Vec::new();
    let mut lfsr_rows = Vec::with_capacity(lfsr_degrees.len());

    for &d in lfsr_degrees {
        // Deterministically find a distinct primitive polynomial of degree d
        let mut poly = 0u64;
        for _ in 0..100_000 {
            let mid = rng_l.next_range(1u64 << (d - 1)) << 1;
            let cand = (1u64 << d) | mid | 1;
            if !used_polys.contains(&cand) && is_primitive_gf2(cand, d) {
                poly = cand;
                used_polys.push(cand);
                break;
            }
        }
        assert!(poly != 0, "failed to find primitive poly of degree {d}");
        let init = rng_l.next_in(1, (1u64 << d) - 1);
        let seq = generate_lfsr_seq(poly, d, init, lfsr_seq_len);
        let (lc, c) = berlekamp_massey_f2(&seq[..2 * d]);
        assert!(verify_bm_annihilation(&seq[..2 * d], lc, &c));
        let mut expected_c = vec![0u8; d + 1];
        for (j, slot) in expected_c.iter_mut().enumerate().take(d + 1) {
            *slot = ((poly >> j) & 1) as u8;
        }
        let exact_poly = lc == d && c == expected_c;

        // Predict remaining seq_len - 2d bits using recovered LFSR
        let mut pred_scores = Vec::with_capacity(lfsr_seq_len - 2 * d);
        let mut true_labels = Vec::with_capacity(lfsr_seq_len - 2 * d);
        let mut correct = 0usize;
        let mut hist = seq[..2 * d].to_vec();
        for &actual in &seq[2 * d..] {
            let pbit = predict_next_bit_f2(&hist, lc, &c);
            if pbit == actual {
                correct += 1;
            }
            pred_scores.push(pbit as usize);
            true_labels.push(actual);
            hist.push(pbit);
        }
        let auc = roc_auc_discrete(&pred_scores, &true_labels, 2);
        lfsr_rows.push(Panel2LfsrRow {
            degree: d,
            poly_hex: format!("0x{poly:x}"),
            seq_len: lfsr_seq_len,
            bm_lc_from_2d: lc,
            exact_poly_recovered: exact_poly,
            predicted_bits: lfsr_seq_len - 2 * d,
            correct_bits: correct,
            next_bit_acc: correct as f64 / (lfsr_seq_len - 2 * d) as f64,
            auc,
        });
    }

    // 16 prime-order E(F_p) curves (9b..11b, N in [500, 2053])
    let mut rng_e = SplitMix64::new(seed_ec);
    let mut used_primes = Vec::new();
    let mut ec_rows = Vec::with_capacity(ec_curve_bits.len());

    for &bits in ec_curve_bits {
        let (curve, chi) = sample_prime_order_curve(
            &mut rng_e,
            bits,
            None,
            ec_min_order,
            ec_max_order,
            &mut used_primes,
        );
        let seq_len = (curve.order - 1) as usize;
        let mut seq = Vec::with_capacity(seq_len);
        let mut cur = curve.g;
        for _ in 1..curve.order {
            let bit = match cur {
                Point::Affine(x, _) => legendre_bit(chi[x as usize]),
                Point::Inf => 0,
            };
            seq.push(bit);
            cur = curve.add_uncounted(cur, curve.g);
        }
        assert_eq!(cur, Point::Inf);

        let (lc_full, c_full) = berlekamp_massey_f2(&seq);
        let bm_ok = verify_bm_annihilation(&seq, lc_full, &c_full);
        assert!(bm_ok);

        // Half-split prediction test
        let half = seq_len / 2;
        let (lc_half, c_half) = berlekamp_massey_f2(&seq[..half]);
        let mut pred_scores = Vec::with_capacity(seq_len - half);
        let mut true_labels = Vec::with_capacity(seq_len - half);
        let mut correct = 0usize;
        for i in half..seq_len {
            let pbit = predict_next_bit_f2(&seq[..i], lc_half, &c_half);
            if pbit == seq[i] {
                correct += 1;
            }
            pred_scores.push(pbit as usize);
            true_labels.push(seq[i]);
        }
        let half_auc = roc_auc_discrete(&pred_scores, &true_labels, 2);

        ec_rows.push(Panel2EcRow {
            bits,
            p: curve.p,
            order: curve.order,
            seq_len,
            lc_full,
            lc_over_n: lc_full as f64 / curve.order as f64,
            lc_over_len: lc_full as f64 / seq_len as f64,
            bm_verified: bm_ok,
            half_split_acc: correct as f64 / (seq_len - half) as f64,
            half_split_auc: half_auc,
        });
    }

    let ns: Vec<f64> = ec_rows.iter().map(|r| r.order as f64).collect();
    let lcs: Vec<f64> = ec_rows.iter().map(|r| r.lc_full as f64).collect();
    let in_band = ec_rows
        .iter()
        .filter(|r| (0.47..=0.53).contains(&r.lc_over_n))
        .count();
    let collapses = ec_rows.iter().filter(|r| r.lc_over_n < 0.40).count();

    Panel2Summary {
        lfsr_total: lfsr_rows.len(),
        lfsr_exact_recovered: lfsr_rows.iter().filter(|r| r.exact_poly_recovered).count(),
        lfsr_min_auc: lfsr_rows
            .iter()
            .map(|r| r.auc)
            .fold(f64::INFINITY, f64::min),
        ec_total: ec_rows.len(),
        ec_in_band_047_053: in_band,
        ec_low_complexity_collapses: collapses,
        ec_min_lc_over_n: ec_rows
            .iter()
            .map(|r| r.lc_over_n)
            .fold(f64::INFINITY, f64::min),
        ec_max_lc_over_n: ec_rows.iter().map(|r| r.lc_over_n).fold(0.0, f64::max),
        ec_mean_lc_over_n: ec_rows.iter().map(|r| r.lc_over_n).sum::<f64>() / ec_rows.len() as f64,
        ec_lc_ols: ols_log2(&ns, &lcs),
        ec_mean_half_split_auc: ec_rows.iter().map(|r| r.half_split_auc).sum::<f64>()
            / ec_rows.len() as f64,
        lfsr_rows,
        ec_rows,
    }
}

// ---------------------------------------------------------------------------
// Panel 3: Core Cold Prime-Field E(F_p) Audit (28 Cold Curves, 12b..18b)
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct ColdCurveBundle {
    pub bits: u32,
    pub curve: Curve,
    pub chi: Vec<i8>,
}

pub fn generate_cold_curves(bits_list: &[u32], seed: u64) -> Vec<ColdCurveBundle> {
    let mut rng = SplitMix64::new(seed);
    let mut used = Vec::new();
    let mut out = Vec::with_capacity(bits_list.len());
    for (idx, &bits) in bits_list.iter().enumerate() {
        let want_mod4 = if idx % 2 == 0 { Some(3) } else { Some(1) };
        let min_ord = (1u64 << (bits - 1)).saturating_sub(1 << ((bits / 2) + 2));
        let max_ord = (1u64 << bits) + (1 << ((bits / 2) + 2));
        let (curve, chi) =
            sample_prime_order_curve(&mut rng, bits, want_mod4, min_ord, max_ord, &mut used);
        out.push(ColdCurveBundle { bits, curve, chi });
    }
    out
}

#[derive(Clone, Debug)]
pub struct Panel3CurveRow {
    pub bits: u32,
    pub p: u64,
    pub mod4: u64,
    pub order: u64,
    pub neg1_checked: usize,
    pub neg1_agreed: usize,
    pub rand_c_checked: usize,
    pub rand_c_agreed: usize,
    pub rand_c_rate: f64,
    pub rand_c_z: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3Summary {
    pub rows: Vec<Panel3CurveRow>,
    pub total_curves: usize,
    pub p3mod4_curves: usize,
    pub total_neg1_checked: usize,
    pub total_neg1_agreed: usize,
    pub total_rand_c_checked: usize,
    pub total_rand_c_agreed: usize,
    pub pooled_rand_c_rate: f64,
    pub pooled_rand_c_z: f64,
    pub max_bit_group_abs_z: f64,
    pub max_curve_abs_z: f64,
    pub rand_c_mi_bc_bits: f64,
    pub total_window_targets: usize,
    pub auc_hw_vs_kmsb: f64,
    pub auc_hw_vs_klsb: f64,
    pub auc_prefix8_vs_kmsb: f64,
    pub auc_prefix8_vs_klsb: f64,
    pub auc_trans_vs_kmsb: f64,
    pub auc_trans_vs_klsb: f64,
    pub mi_bc_hw_vs_kmsb: f64,
    pub mi_bc_hw_vs_klsb: f64,
    pub mi_bc_prefix_vs_kmsb: f64,
    pub mi_bc_prefix_vs_klsb: f64,
    pub mi_bc_trans_vs_kmsb: f64,
    pub mi_bc_trans_vs_klsb: f64,
    pub max_window_mi_bc: f64,
    pub min_window_auc: f64,
    pub max_window_auc: f64,
}

pub fn run_panel3(
    curves: &[ColdCurveBundle],
    pairs_per_curve: usize,
    neg1_per_curve: usize,
    window_targets_per_curve: usize,
    win_len: usize,
    seed_equiv: u64,
    seed_win: u64,
) -> Panel3Summary {
    let mut rng_eq = SplitMix64::new(seed_equiv);
    let mut rng_w = SplitMix64::new(seed_win);

    let mut rows = Vec::with_capacity(curves.len());
    let mut eq_lhs_all = Vec::with_capacity(curves.len() * pairs_per_curve);
    let mut eq_rhs_all = Vec::with_capacity(curves.len() * pairs_per_curve);
    let mut by_bits: HashMap<u32, (usize, usize)> = HashMap::new();

    // Window observables pooled across 28,000 cold targets
    let total_w = curves.len() * window_targets_per_curve;
    let mut hw_scores = Vec::with_capacity(total_w);
    let mut hw_bins = Vec::with_capacity(total_w);
    let mut p8_scores = Vec::with_capacity(total_w);
    let mut p8_bins = Vec::with_capacity(total_w);
    let mut tr_scores = Vec::with_capacity(total_w);
    let mut tr_bins = Vec::with_capacity(total_w);
    let mut kmsb_labels = Vec::with_capacity(total_w);
    let mut klsb_labels = Vec::with_capacity(total_w);
    let mut kmsb_idx = Vec::with_capacity(total_w);
    let mut klsb_idx = Vec::with_capacity(total_w);

    for bundle in curves {
        let c = &bundle.curve;
        let chi = &bundle.chi;

        // 3A-1: c = -1 exact negation contradiction on p == 3 mod 4
        let mut neg1_checked = 0usize;
        let mut neg1_agreed = 0usize;
        if c.p % 4 == 3 {
            let chi_neg1 = chi[(c.p - 1) as usize];
            assert_eq!(chi_neg1, -1);
            while neg1_checked < neg1_per_curve {
                let k = rng_eq.next_in(1, c.order - 1);
                let q = c.mul_uncounted(c.g, k);
                if let Point::Affine(xq, _) = q {
                    if xq == 0 {
                        continue;
                    }
                    let neg_q = c.neg(q);
                    if let Point::Affine(xnq, _) = neg_q {
                        assert_eq!(xnq, xq);
                        let lhs = chi[xnq as usize];
                        let rhs = chi_neg1 * chi[xq as usize];
                        if lhs == rhs {
                            neg1_agreed += 1;
                        }
                        neg1_checked += 1;
                    }
                }
            }
        }

        // 3A-2: random c in [2, min(N, p) - 2]
        let max_c = c.order.min(c.p) - 2;
        let mut rand_checked = 0usize;
        let mut rand_agreed = 0usize;
        while rand_checked < pairs_per_curve {
            let k = rng_eq.next_in(1, c.order - 1);
            let scalar_c = rng_eq.next_in(2, max_c);
            let q = c.mul_uncounted(c.g, k);
            let cq = c.mul_uncounted(q, scalar_c);
            if let (Point::Affine(xq, _), Point::Affine(xcq, _)) = (q, cq) {
                if xq == 0 || xcq == 0 {
                    continue;
                }
                let lhs = chi[xcq as usize];
                let rhs = chi[scalar_c as usize] * chi[xq as usize];
                if lhs == rhs {
                    rand_agreed += 1;
                }
                eq_lhs_all.push(if lhs == 1 { 1 } else { 0 });
                eq_rhs_all.push(if rhs == 1 { 1 } else { 0 });
                rand_checked += 1;
            }
        }
        let rate = rand_agreed as f64 / rand_checked as f64;
        let z = (rand_agreed as f64 - 0.5 * rand_checked as f64)
            / (0.5 * (rand_checked as f64).sqrt());
        let ent = by_bits.entry(bundle.bits).or_insert((0, 0));
        ent.0 += rand_agreed;
        ent.1 += rand_checked;

        rows.push(Panel3CurveRow {
            bits: bundle.bits,
            p: c.p,
            mod4: c.p % 4,
            order: c.order,
            neg1_checked,
            neg1_agreed,
            rand_c_checked: rand_checked,
            rand_c_agreed: rand_agreed,
            rand_c_rate: rate,
            rand_c_z: z,
        });

        // 3B: L = 24-bit Legendre window W_24(Q) zero-leakage audit
        let half_n = c.order / 2;
        for _ in 0..window_targets_per_curve {
            let k = rng_w.next_in(1, c.order - 1);
            let mut cur = c.mul_uncounted(c.g, k);
            let mut w = 0u32;
            for _ in 0..win_len {
                let bit = match cur {
                    Point::Affine(x, _) => legendre_bit(chi[x as usize]),
                    Point::Inf => 0,
                };
                w = (w << 1) | (bit as u32);
                cur = c.add_uncounted(cur, c.g);
            }
            let hw = w.count_ones() as usize;
            let p8 = ((w >> (win_len - 8)) & 0xff) as usize;
            let trans = ((w ^ (w >> 1)) & ((1u32 << (win_len - 1)) - 1)).count_ones() as usize;

            let kmsb = if k >= half_n { 1u8 } else { 0u8 };
            let klsb = (k & 1) as u8;

            hw_scores.push(hw);
            hw_bins.push(if hw <= 10 {
                0
            } else if hw <= 12 {
                1
            } else if hw <= 14 {
                2
            } else {
                3
            });
            p8_scores.push(p8);
            p8_bins.push(p8 >> 6); // 4 top-2-bit quartile bins
            tr_scores.push(trans);
            tr_bins.push(if trans <= 9 {
                0
            } else if trans <= 11 {
                1
            } else if trans <= 13 {
                2
            } else {
                3
            });
            kmsb_labels.push(kmsb);
            klsb_labels.push(klsb);
            kmsb_idx.push(kmsb as usize);
            klsb_idx.push(klsb as usize);
        }
    }

    let total_rand_c_checked: usize = rows.iter().map(|r| r.rand_c_checked).sum();
    let total_rand_c_agreed: usize = rows.iter().map(|r| r.rand_c_agreed).sum();
    let pooled_rate = total_rand_c_agreed as f64 / total_rand_c_checked as f64;
    let pooled_z = (total_rand_c_agreed as f64 - 0.5 * total_rand_c_checked as f64)
        / (0.5 * (total_rand_c_checked as f64).sqrt());
    let max_bit_z = by_bits
        .values()
        .map(|&(ag, ch)| ((ag as f64 - 0.5 * ch as f64) / (0.5 * (ch as f64).sqrt())).abs())
        .fold(0.0, f64::max);
    let max_curve_z = rows.iter().map(|r| r.rand_c_z.abs()).fold(0.0, f64::max);
    let rand_c_mi_bc = mi_bias_corrected_bits(&eq_lhs_all, &eq_rhs_all, 2, 2);

    let auc_hw_msb = roc_auc_discrete(&hw_scores, &kmsb_labels, win_len + 1);
    let auc_hw_lsb = roc_auc_discrete(&hw_scores, &klsb_labels, win_len + 1);
    let auc_p8_msb = roc_auc_discrete(&p8_scores, &kmsb_labels, 256);
    let auc_p8_lsb = roc_auc_discrete(&p8_scores, &klsb_labels, 256);
    let auc_tr_msb = roc_auc_discrete(&tr_scores, &kmsb_labels, win_len);
    let auc_tr_lsb = roc_auc_discrete(&tr_scores, &klsb_labels, win_len);

    let mi_hw_msb = mi_bias_corrected_bits(&hw_bins, &kmsb_idx, 4, 2);
    let mi_hw_lsb = mi_bias_corrected_bits(&hw_bins, &klsb_idx, 4, 2);
    let mi_p8_msb = mi_bias_corrected_bits(&p8_bins, &kmsb_idx, 4, 2);
    let mi_p8_lsb = mi_bias_corrected_bits(&p8_bins, &klsb_idx, 4, 2);
    let mi_tr_msb = mi_bias_corrected_bits(&tr_bins, &kmsb_idx, 4, 2);
    let mi_tr_lsb = mi_bias_corrected_bits(&tr_bins, &klsb_idx, 4, 2);

    let aucs = [
        auc_hw_msb, auc_hw_lsb, auc_p8_msb, auc_p8_lsb, auc_tr_msb, auc_tr_lsb,
    ];
    let mis = [
        mi_hw_msb, mi_hw_lsb, mi_p8_msb, mi_p8_lsb, mi_tr_msb, mi_tr_lsb,
    ];

    Panel3Summary {
        total_curves: rows.len(),
        p3mod4_curves: rows.iter().filter(|r| r.mod4 == 3).count(),
        total_neg1_checked: rows.iter().map(|r| r.neg1_checked).sum(),
        total_neg1_agreed: rows.iter().map(|r| r.neg1_agreed).sum(),
        total_rand_c_checked,
        total_rand_c_agreed,
        pooled_rand_c_rate: pooled_rate,
        pooled_rand_c_z: pooled_z,
        max_bit_group_abs_z: max_bit_z,
        max_curve_abs_z: max_curve_z,
        rand_c_mi_bc_bits: rand_c_mi_bc,
        total_window_targets: total_w,
        auc_hw_vs_kmsb: auc_hw_msb,
        auc_hw_vs_klsb: auc_hw_lsb,
        auc_prefix8_vs_kmsb: auc_p8_msb,
        auc_prefix8_vs_klsb: auc_p8_lsb,
        auc_trans_vs_kmsb: auc_tr_msb,
        auc_trans_vs_klsb: auc_tr_lsb,
        mi_bc_hw_vs_kmsb: mi_hw_msb,
        mi_bc_hw_vs_klsb: mi_hw_lsb,
        mi_bc_prefix_vs_kmsb: mi_p8_msb,
        mi_bc_prefix_vs_klsb: mi_p8_lsb,
        mi_bc_trans_vs_kmsb: mi_tr_msb,
        mi_bc_trans_vs_klsb: mi_tr_lsb,
        max_window_mi_bc: mis.iter().copied().fold(0.0, f64::max),
        min_window_auc: aucs.iter().copied().fold(f64::INFINITY, f64::min),
        max_window_auc: aucs.iter().copied().fold(0.0, f64::max),
        rows,
    }
}

// ---------------------------------------------------------------------------
// Panel 4: End-to-End Live Benchmarks (28 Cold Curves + 24 PRF Controls)
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct SolveStats {
    pub recovered: Option<u64>,
    pub verified: bool,
    pub ctr: FieldCounter,
    pub wall_ms: f64,
    pub peak_bytes: usize,
    pub steps: u64,
}

#[derive(Clone, Copy)]
struct RhoState {
    pt: Point,
    a: u64,
    b: u64,
}

fn same_x(p1: Point, p2: Point) -> bool {
    match (p1, p2) {
        (Point::Inf, Point::Inf) => true,
        (Point::Affine(x1, _), Point::Affine(x2, _)) => x1 == x2,
        _ => false,
    }
}

/// Teske W=16 adding walk with negation-aware x-collision detection (O(1) RAM, zero fruitless cycles).
pub fn solve_pollard_rho_w16_neg(
    c: &Curve,
    q: Point,
    width: usize,
    seed: u64,
) -> SolveStats {
    let t0 = Instant::now();
    let mut rng = SplitMix64::new(seed);
    let mut ctr = FieldCounter::default();
    let n = c.order;
    assert!(width >= 4);

    // Precompute W=16 adding steps in O(W) EC ops (18 EC ops total)
    let mut table: Vec<RhoState> = Vec::with_capacity(width);
    let g2 = c.add_counted(c.g, c.g, &mut ctr);
    let q2 = c.add_counted(q, q, &mut ctr);
    table.push(RhoState {
        pt: c.add_counted(c.g, q, &mut ctr),
        a: 1,
        b: 1,
    });
    table.push(RhoState {
        pt: c.add_counted(g2, q, &mut ctr),
        a: 2,
        b: 1,
    });
    table.push(RhoState {
        pt: c.add_counted(c.g, q2, &mut ctr),
        a: 1,
        b: 2,
    });
    for r in 3..width {
        let i1 = r - 1;
        let i2 = (rng.next_u64() as usize) % (r - 1);
        let r1 = table[i1];
        let r2 = table[i2];
        table.push(RhoState {
            pt: c.add_counted(r1.pt, r2.pt, &mut ctr),
            a: add_mod(r1.a, r2.a, n),
            b: add_mod(r1.b, r2.b, n),
        });
    }
    let peak_bytes = width * std::mem::size_of::<RhoState>() + 4 * std::mem::size_of::<RhoState>();

    let mut steps = 0u64;
    let max_restarts = 64;
    let step_cap_per_restart = ((n as f64).sqrt() * 32.0) as u64 + 1024;

    for restart in 0..max_restarts {
        if restart > 0 {
            let ig = restart % width;
            let iq = (restart + 5) % width;
            table[ig].pt = c.add_counted(table[ig].pt, c.g, &mut ctr);
            table[ig].a = add_mod(table[ig].a, 1, n);
            table[iq].pt = c.add_counted(table[iq].pt, q, &mut ctr);
            table[iq].b = add_mod(table[iq].b, 1, n);
        }
        let start = if restart == 0 {
            let idx = (rng.next_u64() as usize) % (width - 2) + 2;
            table[idx]
        } else {
            let a0 = rng.next_in(1, n - 1);
            let b0 = rng.next_in(1, n - 1);
            let p1 = c.mul_counted(c.g, a0, &mut ctr);
            let p2 = c.mul_counted(q, b0, &mut ctr);
            RhoState {
                pt: c.add_counted(p1, p2, &mut ctr),
                a: a0,
                b: b0,
            }
        };

        let mut tort = start;
        let idx0 = match start.pt {
            Point::Inf => 0usize,
            Point::Affine(x, _) => (x as usize) % width,
        };
        let mut hare = RhoState {
            pt: c.add_counted(start.pt, table[idx0].pt, &mut ctr),
            a: add_mod(start.a, table[idx0].a, n),
            b: add_mod(start.b, table[idx0].b, n),
        };
        steps += 1;

        let mut power = 1u64;
        let mut lam = 1u64;
        let mut local_steps = 1u64;
        while !same_x(tort.pt, hare.pt) && local_steps < step_cap_per_restart {
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            let idx = match hare.pt {
                Point::Inf => 0usize,
                Point::Affine(x, _) => (x as usize) % width,
            };
            let r = table[idx];
            hare = RhoState {
                pt: c.add_counted(hare.pt, r.pt, &mut ctr),
                a: add_mod(hare.a, r.a, n),
                b: add_mod(hare.b, r.b, n),
            };
            lam += 1;
            steps += 1;
            local_steps += 1;
        }
        if same_x(tort.pt, hare.pt) {
            // Check both P_tort == P_hare and negation collision P_tort == -P_hare
            let negated = match (tort.pt, hare.pt) {
                (Point::Affine(_, y1), Point::Affine(_, y2)) => y1 != y2,
                _ => false,
            };
            let (da, db) = if !negated {
                (sub_mod(tort.a, hare.a, n), sub_mod(hare.b, tort.b, n))
            } else {
                // a1 + b1*k == -(a2 + b2*k) => (b1 + b2)*k == -(a1 + a2)
                (
                    sub_mod(0, add_mod(tort.a, hare.a, n), n),
                    add_mod(tort.b, hare.b, n),
                )
            };
            if db != 0 {
                if let Some(inv_db) = inv_mod(db, n) {
                    let k_cand = mul_mod(da, inv_db, n);
                    if c.mul_uncounted(c.g, k_cand) == q {
                        return SolveStats {
                            recovered: Some(k_cand),
                            verified: true,
                            ctr,
                            wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                            peak_bytes,
                            steps,
                        };
                    }
                }
            }
        }
    }

    SolveStats {
        recovered: None,
        verified: false,
        ctr,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        peak_bytes,
        steps,
    }
}

/// Matching L=16-bit Legendre windows W_16(Q) via BSGS (Theta(sqrt N) RAM, >10x fmul overhead).
pub fn solve_ec_legendre_window_bsgs(c: &Curve, q: Point, win_len: usize) -> SolveStats {
    let t0 = Instant::now();
    let mut ctr = FieldCounter::default();
    let b_size = (c.order as f64).sqrt().ceil() as u64;
    let m_steps = c.order.div_ceil(b_size);
    let mask_w = (1u32 << win_len) - 1;

    // Baby steps: sliding W_16([j]G) for j = 1..=b_size
    let mut baby: HashMap<u32, Vec<u64>> = HashMap::with_capacity(b_size as usize + 16);
    let mut cur = c.g;
    let mut w = 0u32;
    let mut steps = 0u64;
    for j in 1..=(b_size + win_len as u64 - 1) {
        let bit = match cur {
            Point::Affine(x, _) => legendre_bit(legendre_euler_counted(x, c.p, &mut ctr)),
            Point::Inf => 0,
        };
        w = ((w << 1) | (bit as u32)) & mask_w;
        if j >= win_len as u64 {
            let start_j = j + 1 - win_len as u64;
            baby.entry(w).or_default().push(start_j);
        }
        cur = c.add_counted(cur, c.g, &mut ctr);
        steps += 1;
    }

    let peak_bytes = baby.len() * (std::mem::size_of::<u32>() + 32)
        + (b_size as usize) * std::mem::size_of::<u64>();

    // Giant steps: R_i = Q - [i * B]G; each giant step computes W_16(R_i) via L points
    let neg_bg = c.neg(c.mul_counted(c.g, b_size, &mut ctr));
    let mut giant = q;
    for i in 0..=m_steps {
        if giant == Point::Inf {
            let k_cand = (i * b_size) % c.order;
            if c.mul_uncounted(c.g, k_cand) == q {
                return SolveStats {
                    recovered: Some(k_cand),
                    verified: true,
                    ctr,
                    wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                    peak_bytes,
                    steps,
                };
            }
        }
        let mut t_pt = giant;
        let mut gw = 0u32;
        for t in 0..win_len {
            let bit = match t_pt {
                Point::Affine(x, _) => legendre_bit(legendre_euler_counted(x, c.p, &mut ctr)),
                Point::Inf => 0,
            };
            gw = (gw << 1) | (bit as u32);
            if t + 1 < win_len {
                t_pt = c.add_counted(t_pt, c.g, &mut ctr);
            }
            steps += 1;
        }
        if let Some(js) = baby.get(&gw) {
            for &j in js {
                let k_cand = (i * b_size + j) % c.order;
                if c.mul_uncounted(c.g, k_cand) == q {
                    return SolveStats {
                        recovered: Some(k_cand),
                        verified: true,
                        ctr,
                        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                        peak_bytes,
                        steps,
                    };
                }
            }
        }
        giant = c.add_counted(giant, neg_bg, &mut ctr);
    }

    SolveStats {
        recovered: None,
        verified: false,
        ctr,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        peak_bytes,
        steps,
    }
}

/// Direct port of Khovratovich/Beullens multiplicative-equivariance window extraction (d >= 2)
/// onto cold prime-order E(F_p): expects 0/28 recoveries because equivariance fails on E(F_p).
pub fn run_ec_mult_equivariance_probe(
    c: &Curve,
    chi: &[i8],
    q: Point,
    win_len: usize,
) -> SolveStats {
    let t0 = Instant::now();
    let mut ctr = FieldCounter::default();
    let mask_w = (1u32 << win_len) - 1;
    let t_table = ((c.order as f64).powf(2.0 / 3.0).ceil() as u64)
        .max(64)
        .min(c.order - win_len as u64 - 1);

    let mut table: HashMap<u32, Vec<u64>> = HashMap::with_capacity(t_table as usize + 16);
    let mut cur = c.g;
    let mut w = 0u32;
    let mut steps = 0u64;
    for j in 1..=(t_table + win_len as u64 - 1) {
        let bit = match cur {
            Point::Affine(x, _) => legendre_bit(chi[x as usize]),
            Point::Inf => 0,
        };
        w = ((w << 1) | (bit as u32)) & mask_w;
        if j >= win_len as u64 {
            let start_x = j + 1 - win_len as u64;
            table.entry(w).or_default().push(start_x);
        }
        cur = c.add_counted(cur, c.g, &mut ctr);
        steps += 1;
    }
    let peak_bytes = table.len() * (std::mem::size_of::<u32>() + 32)
        + (t_table as usize) * std::mem::size_of::<u64>();

    // Collect M contiguous curve-Legendre samples Q + [r]G
    let m_queries = (((2.0 * win_len as f64).sqrt() * (c.order as f64).powf(1.0 / 3.0)).ceil()
        as u64
        + win_len as u64)
        .min(c.order / 2);
    let mut q_syms = Vec::with_capacity(m_queries as usize);
    let mut q_cur = q;
    for _ in 0..m_queries {
        let sym = match q_cur {
            Point::Affine(x, _) => chi[x as usize],
            Point::Inf => 0,
        };
        q_syms.push(sym);
        q_cur = c.add_counted(q_cur, c.g, &mut ctr);
        steps += 1;
    }

    // Apply multiplicative-equivariance stride extraction for d >= 2
    let max_d = (m_queries / (win_len as u64)).clamp(2, 16);
    for d in 2..=max_d {
        let chi_d = chi[(d % c.p) as usize];
        let max_r = m_queries.saturating_sub((win_len as u64 - 1) * d);
        for r in 0..max_r {
            let mut ew = 0u32;
            for j in 0..win_len as u64 {
                let adj = q_syms[(r + j * d) as usize] * chi_d;
                ew = (ew << 1) | (legendre_bit(adj) as u32);
            }
            if let Some(xs) = table.get(&ew) {
                for &x in xs {
                    let k_cand = sub_mod(mul_mod(d, x, c.order), r % c.order, c.order);
                    if k_cand != 0 && c.mul_uncounted(c.g, k_cand) == q {
                        return SolveStats {
                            recovered: Some(k_cand),
                            verified: true,
                            ctr,
                            wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                            peak_bytes,
                            steps,
                        };
                    }
                }
            }
        }
    }

    SolveStats {
        recovered: None,
        verified: false,
        ctr,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        peak_bytes,
        steps,
    }
}

#[derive(Clone, Debug)]
pub struct Panel4CurveRow {
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub rho_verified_count: usize,
    pub rho_mean_fmul: f64,
    pub rho_mean_ops30: f64,
    pub rho_mean_wall_ms: f64,
    pub rho_peak_bytes: usize,
    pub win_bsgs_verified: bool,
    pub win_bsgs_total_fmul: u64,
    pub win_bsgs_ec_fmul: u64,
    pub win_bsgs_ops30: u64,
    pub win_bsgs_wall_ms: f64,
    pub win_bsgs_peak_bytes: usize,
    pub fmul_overhead_vs_rho: f64,
    pub ec_fmul_overhead_vs_rho: f64,
    pub ops30_overhead_vs_rho: f64,
    pub equiv_probe_recovered: bool,
    pub equiv_probe_fmul: u64,
}

#[derive(Clone, Debug)]
pub struct Panel4Summary {
    pub rows: Vec<Panel4CurveRow>,
    pub total_curves: usize,
    pub rho_total_solves: usize,
    pub rho_verified_solves: usize,
    pub rho_fmul_ols: OlsFit,
    pub rho_ops30_ols: OlsFit,
    pub rho_max_peak_bytes: usize,
    pub win_bsgs_verified: usize,
    pub win_bsgs_fmul_ols: OlsFit,
    pub win_bsgs_ops30_ols: OlsFit,
    pub win_bsgs_max_peak_bytes: usize,
    pub rho_wins_all_curves: usize,
    pub mean_fmul_overhead_vs_rho: f64,
    pub min_fmul_overhead_vs_rho: f64,
    pub mean_ec_fmul_overhead_vs_rho: f64,
    pub bits_18_mean_fmul_overhead: f64,
    pub equiv_probe_recoveries: usize,
}

pub fn run_panel4(
    curves: &[ColdCurveBundle],
    rho_width: usize,
    rho_seeds: usize,
    bsgs_win_len: usize,
    probe_win_len: usize,
    seed_targets: u64,
    seed_walks: u64,
) -> Panel4Summary {
    let mut rng_t = SplitMix64::new(seed_targets);
    let mut rng_w = SplitMix64::new(seed_walks);
    let mut rows = Vec::with_capacity(curves.len());

    for bundle in curves {
        let c = &bundle.curve;
        let k_primary = rng_t.next_in(2, c.order - 2);
        let q_primary = c.mul_uncounted(c.g, k_primary);

        // Pollard rho W=16 negation (4 seeds per curve = 112 solves)
        let mut rho_ok = 0usize;
        let mut sum_fmul = 0u64;
        let mut sum_ops30 = 0u64;
        let mut sum_wall = 0.0f64;
        let mut rho_peak = 0usize;
        for s_idx in 0..rho_seeds {
            let k_s = if s_idx == 0 {
                k_primary
            } else {
                rng_t.next_in(2, c.order - 2)
            };
            let q_s = c.mul_uncounted(c.g, k_s);
            let wseed = rng_w.next_u64();
            let st = solve_pollard_rho_w16_neg(c, q_s, rho_width, wseed);
            if st.verified && st.recovered == Some(k_s) {
                rho_ok += 1;
            }
            sum_fmul += st.ctr.fmul;
            sum_ops30 += st.ctr.ops30();
            sum_wall += st.wall_ms;
            rho_peak = rho_peak.max(st.peak_bytes);
        }
        let rho_mean_fmul = sum_fmul as f64 / rho_seeds as f64;
        let rho_mean_ops30 = sum_ops30 as f64 / rho_seeds as f64;
        let rho_mean_wall = sum_wall / rho_seeds as f64;

        // EC Legendre window BSGS (L=16)
        let wb = solve_ec_legendre_window_bsgs(c, q_primary, bsgs_win_len);
        assert!(wb.verified && wb.recovered == Some(k_primary));

        // EC multiplicative-equivariance probe (d >= 2)
        let ep = run_ec_mult_equivariance_probe(c, &bundle.chi, q_primary, probe_win_len);

        let fmul_ov = (wb.ctr.fmul as f64) / rho_mean_fmul.max(1.0);
        let ec_fmul_ov = (wb.ctr.ec_fmul as f64) / rho_mean_fmul.max(1.0);
        let ops30_ov = (wb.ctr.ops30() as f64) / rho_mean_ops30.max(1.0);

        rows.push(Panel4CurveRow {
            bits: bundle.bits,
            p: c.p,
            order: c.order,
            rho_verified_count: rho_ok,
            rho_mean_fmul,
            rho_mean_ops30,
            rho_mean_wall_ms: rho_mean_wall,
            rho_peak_bytes: rho_peak,
            win_bsgs_verified: wb.verified,
            win_bsgs_total_fmul: wb.ctr.fmul,
            win_bsgs_ec_fmul: wb.ctr.ec_fmul,
            win_bsgs_ops30: wb.ctr.ops30(),
            win_bsgs_wall_ms: wb.wall_ms,
            win_bsgs_peak_bytes: wb.peak_bytes,
            fmul_overhead_vs_rho: fmul_ov,
            ec_fmul_overhead_vs_rho: ec_fmul_ov,
            ops30_overhead_vs_rho: ops30_ov,
            equiv_probe_recovered: ep.verified,
            equiv_probe_fmul: ep.ctr.fmul,
        });
    }

    let ns: Vec<f64> = rows.iter().map(|r| r.order as f64).collect();
    let rho_f: Vec<f64> = rows.iter().map(|r| r.rho_mean_fmul).collect();
    let rho_o: Vec<f64> = rows.iter().map(|r| r.rho_mean_ops30).collect();
    let wb_f: Vec<f64> = rows.iter().map(|r| r.win_bsgs_total_fmul as f64).collect();
    let wb_o: Vec<f64> = rows.iter().map(|r| r.win_bsgs_ops30 as f64).collect();

    let b18: Vec<&Panel4CurveRow> = rows.iter().filter(|r| r.bits == 18).collect();
    let bits_18_mean_fmul_ov =
        b18.iter().map(|r| r.fmul_overhead_vs_rho).sum::<f64>() / (b18.len().max(1) as f64);

    Panel4Summary {
        total_curves: rows.len(),
        rho_total_solves: rows.len() * rho_seeds,
        rho_verified_solves: rows.iter().map(|r| r.rho_verified_count).sum(),
        rho_fmul_ols: ols_log2(&ns, &rho_f),
        rho_ops30_ols: ols_log2(&ns, &rho_o),
        rho_max_peak_bytes: rows.iter().map(|r| r.rho_peak_bytes).max().unwrap_or(0),
        win_bsgs_verified: rows.iter().filter(|r| r.win_bsgs_verified).count(),
        win_bsgs_fmul_ols: ols_log2(&ns, &wb_f),
        win_bsgs_ops30_ols: ols_log2(&ns, &wb_o),
        win_bsgs_max_peak_bytes: rows
            .iter()
            .map(|r| r.win_bsgs_peak_bytes)
            .max()
            .unwrap_or(0),
        rho_wins_all_curves: rows
            .iter()
            .filter(|r| {
                r.rho_mean_fmul < r.win_bsgs_total_fmul as f64
                    && r.rho_mean_ops30 < r.win_bsgs_ops30 as f64
            })
            .count(),
        mean_fmul_overhead_vs_rho: rows.iter().map(|r| r.fmul_overhead_vs_rho).sum::<f64>()
            / rows.len() as f64,
        min_fmul_overhead_vs_rho: rows
            .iter()
            .map(|r| r.fmul_overhead_vs_rho)
            .fold(f64::INFINITY, f64::min),
        mean_ec_fmul_overhead_vs_rho: rows.iter().map(|r| r.ec_fmul_overhead_vs_rho).sum::<f64>()
            / rows.len() as f64,
        bits_18_mean_fmul_overhead: bits_18_mean_fmul_ov,
        equiv_probe_recoveries: rows.iter().filter(|r| r.equiv_probe_recovered).count(),
        rows,
    }
}

// ---------------------------------------------------------------------------
// Unit Tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_jacobi_euler_chi_table_parity() {
        for &p in &[1009u64, 4099, 8191, 65521] {
            let chi = build_chi_table(p);
            let mut ctr = FieldCounter::default();
            for x in 0..p.min(500) {
                let j = jacobi_symbol(x, p);
                let e = legendre_euler_counted(x, p, &mut ctr);
                assert_eq!(chi[x as usize], j);
                assert_eq!(j, e);
            }
        }
    }

    #[test]
    fn test_shifted_legendre_equivariance_and_square_invariance() {
        let p = 8191u64; // 3 mod 4
        let chi = build_chi_table(p);
        assert_eq!(chi[(p - 1) as usize], -1);
        let mut rng = SplitMix64::new(42);
        for _ in 0..500 {
            let c = rng.next_in(1, p - 1);
            let a = rng.next_in(0, p - 1);
            let k = rng.next_in(0, p - 1);
            let ca_ck = add_mod(mul_mod(c, a, p), mul_mod(c, k, p), p);
            assert_eq!(chi[ca_ck as usize], chi[c as usize] * chi[add_mod(a, k, p) as usize]);
            let s2 = mul_mod(c, c, p);
            let s2_ak = add_mod(mul_mod(s2, a, p), mul_mod(s2, k, p), p);
            assert_eq!(chi[s2_ak as usize], chi[add_mod(a, k, p) as usize]);
        }
    }

    #[test]
    fn test_berlekamp_massey_lfsr_exact_recovery() {
        // Primitive polynomials of degrees 8, 12, 16, 20
        let cases = [
            (8usize, 0x11du64),
            (12, 0x1053),
            (16, 0x1002d),
            (20, 0x100009),
        ];
        for &(d, poly) in &cases {
            assert!(is_primitive_gf2(poly, d));
            let seq = generate_lfsr_seq(poly, d, 0x5a3 & ((1 << d) - 1) | 1, 512);
            let (lc, c) = berlekamp_massey_f2(&seq[..2 * d]);
            assert_eq!(lc, d);
            assert!(verify_bm_annihilation(&seq, lc, &c));
            for (j, &cj) in c.iter().enumerate().take(d + 1) {
                assert_eq!(cj, ((poly >> j) & 1) as u8);
            }
        }
    }

    #[test]
    fn test_ec_negation_equivariance_impossibility_and_solvers() {
        let mut rng = SplitMix64::new(777);
        let mut used = Vec::new();
        let (curve, chi) = sample_prime_order_curve(&mut rng, 13, Some(3), 3000, 9000, &mut used);
        assert_eq!(curve.p % 4, 3);
        assert_eq!(chi[(curve.p - 1) as usize], -1);

        // Negation contradicts multiplicative equivariance on 100% of nonzero-x points
        for k in 1..200 {
            let pt = curve.mul_uncounted(curve.g, k);
            if let Point::Affine(x, _) = pt {
                if x != 0 {
                    let npt = curve.neg(pt);
                    if let Point::Affine(nx, _) = npt {
                        assert_eq!(nx, x);
                        assert_ne!(chi[nx as usize], -chi[x as usize]);
                    }
                }
            }
        }

        let secret = 1337 % (curve.order - 2) + 1;
        let q = curve.mul_uncounted(curve.g, secret);
        let rho = solve_pollard_rho_w16_neg(&curve, q, 16, 12345);
        assert!(rho.verified && rho.recovered == Some(secret));
        let wb = solve_ec_legendre_window_bsgs(&curve, q, 16);
        assert!(wb.verified && wb.recovered == Some(secret));
        assert!(wb.ctr.fmul > rho.ctr.fmul);
    }

    #[test]
    fn test_roc_auc_and_mi_calibration() {
        let perfect_scores = vec![0, 0, 0, 1, 1, 1];
        let labels = vec![0, 0, 0, 1, 1, 1];
        assert!((roc_auc_discrete(&perfect_scores, &labels, 2) - 1.0).abs() < 1e-12);
        let xs = vec![0, 1, 0, 1, 0, 1, 0, 1];
        let ys = vec![0, 1, 0, 1, 0, 1, 0, 1];
        let mi = mi_bias_corrected_bits(&xs, &ys, 2, 2);
        assert!(mi > 0.8);
    }
}
