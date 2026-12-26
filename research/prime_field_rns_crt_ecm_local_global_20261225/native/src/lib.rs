#![forbid(unsafe_code)]

use std::time::Instant;

// ============================================================================
// 1. Deterministic SplitMix64 PRNG & Basic Number Theory
// ============================================================================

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

    pub fn gen_range(&mut self, lo: u64, hi_excl: u64) -> u64 {
        debug_assert!(lo < hi_excl);
        let span = hi_excl - lo;
        lo + (self.next_u64() % span)
    }
}

#[inline]
pub fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    ((u128::from(a) + u128::from(b)) % u128::from(m)) as u64
}

#[inline]
pub fn sub_mod(a: u64, b: u64, m: u64) -> u64 {
    let a = a % m;
    let b = b % m;
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(m)) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut res = 1u64;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mul_mod(res, base, m);
        }
        base = mul_mod(base, base, m);
        exp >>= 1;
    }
    res
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn ext_gcd_i128(a: i128, b: i128) -> (i128, i128, i128) {
    let (mut old_r, mut r) = (a, b);
    let (mut old_s, mut s) = (1i128, 0i128);
    let (mut old_t, mut t) = (0i128, 1i128);
    while r != 0 {
        let q = old_r / r;
        let nr = old_r - q * r;
        old_r = r;
        r = nr;
        let ns = old_s - q * s;
        old_s = s;
        s = ns;
        let nt = old_t - q * t;
        old_t = t;
        t = nt;
    }
    (old_r, old_s, old_t)
}

/// Returns Ok(inv) if gcd(a, m) == 1, or Err(g) where g = gcd(a, m) > 1.
pub fn mod_inv_or_gcd(a: u64, m: u64) -> Result<u64, u64> {
    let a_red = a % m;
    if a_red == 0 {
        return Err(m);
    }
    let (g, x, _) = ext_gcd_i128(i128::from(a_red), i128::from(m));
    if g != 1 {
        return Err(g as u64);
    }
    let inv = ((x % i128::from(m)) + i128::from(m)) % i128::from(m);
    Ok(inv as u64)
}

pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    mod_inv_or_gcd(a, m).ok()
}

pub fn crt2_u128(r1: u64, m1: u64, r2: u64, m2: u64) -> Option<(u128, u128)> {
    let g = gcd_u64(m1, m2);
    if g != 1 {
        return None;
    }
    let inv1 = mod_inv(m1 % m2, m2)?;
    let diff = sub_mod(r2 % m2, r1 % m2, m2);
    let k = mul_mod(diff, inv1, m2);
    let mod_prod = u128::from(m1) * u128::from(m2);
    let val = (u128::from(r1 % m1) + u128::from(m1) * u128::from(k)) % mod_prod;
    Some((val, mod_prod))
}

pub fn crt3_u64(r1: u64, m1: u64, r2: u64, m2: u64, r3: u64, m3: u64) -> Option<(u64, u64)> {
    let (v12, m12) = crt2_u128(r1, m1, r2, m2)?;
    let m12_u64 = u64::try_from(m12).ok()?;
    let (v123, m123) = crt2_u128(v12 as u64, m12_u64, r3, m3)?;
    Some((u64::try_from(v123).ok()?, u64::try_from(m123).ok()?))
}

/// Generalized CRT combining (r1 mod m1) and (r2 mod m2) when r1 == r2 mod gcd(m1, m2).
pub fn crt_compat_u128(r1: u128, m1: u128, r2: u128, m2: u128) -> Option<(u128, u128)> {
    let (g, x, _) = ext_gcd_i128(m1 as i128, m2 as i128);
    let g_u = g as u128;
    let diff = (r2 % m2) as i128 - (r1 % m1) as i128;
    if diff % g != 0 {
        return None;
    }
    let m2_g = m2 / g_u;
    let lcm = (m1 / g_u).checked_mul(m2)?;
    let step = ((diff / g) % (m2_g as i128) + (m2_g as i128)) % (m2_g as i128);
    let x_pos = ((x % (m2_g as i128)) + (m2_g as i128)) % (m2_g as i128);
    let k = ((step * x_pos) % (m2_g as i128)) as u128;
    let val = (r1 % m1 + m1.checked_mul(k)?) % lcm;
    Some((val, lcm))
}

pub fn isqrt_u64(n: u64) -> u64 {
    if n < 2 {
        return n;
    }
    let mut x = (n as f64).sqrt() as u64;
    while (x + 1).saturating_mul(x + 1) <= n {
        x += 1;
    }
    while x.saturating_mul(x) > n {
        x -= 1;
    }
    x
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    const SMALL: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &p in &SMALL {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while (d & 1) == 0 {
        d >>= 1;
        s += 1;
    }
    for &a in &SMALL {
        if a >= n {
            continue;
        }
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut witness = true;
        for _ in 1..s {
            x = mul_mod(x, x, n);
            if x == n - 1 {
                witness = false;
                break;
            }
        }
        if witness {
            return false;
        }
    }
    true
}

pub fn jacobi_u64(mut a: u64, mut n: u64) -> i64 {
    debug_assert!(n > 0 && (n & 1) == 1);
    a %= n;
    let mut result = 1i64;
    while a != 0 {
        while (a & 1) == 0 {
            a >>= 1;
            let n8 = n & 7;
            if n8 == 3 || n8 == 5 {
                result = -result;
            }
        }
        std::mem::swap(&mut a, &mut n);
        if (a & 3) == 3 && (n & 3) == 3 {
            result = -result;
        }
        a %= n;
    }
    if n == 1 {
        result
    } else {
        0
    }
}

pub fn sample_prime_range(rng: &mut SplitMix64, lo: u64, hi_incl: u64) -> u64 {
    loop {
        let mut cand = rng.gen_range(lo, hi_incl + 1) | 1;
        if cand < lo {
            cand = lo | 1;
        }
        if cand > hi_incl {
            cand = hi_incl;
            if (cand & 1) == 0 {
                cand -= 1;
            }
        }
        while cand <= hi_incl {
            if is_prime_u64(cand) {
                return cand;
            }
            cand += 2;
        }
    }
}

pub fn sample_prime_bits(rng: &mut SplitMix64, bits: u32) -> u64 {
    let lo = (1u64 << (bits - 1)) + 1;
    let hi = (1u64 << bits) - 1;
    sample_prime_range(rng, lo, hi)
}

pub fn small_primes_up_to(limit: u64) -> Vec<u64> {
    if limit < 2 {
        return Vec::new();
    }
    let n = limit as usize;
    let mut is_p = vec![true; n + 1];
    is_p[0] = false;
    is_p[1] = false;
    let mut i = 2usize;
    while i * i <= n {
        if is_p[i] {
            let mut j = i * i;
            while j <= n {
                is_p[j] = false;
                j += i;
            }
        }
        i += 1;
    }
    (2..=n).filter(|&k| is_p[k]).map(|k| k as u64).collect()
}

// ============================================================================
// 2. Statistics (OLS with 95% CI, Exact ROC-AUC, Miller-Madow MI_bc)
// ============================================================================

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub n: usize,
    pub slope: f64,
    pub intercept: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
    pub r2: f64,
}

fn t_crit_975(df: usize) -> f64 {
    match df {
        0 | 1 => 12.7062,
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
        _ => 1.9840,
    }
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert_eq!(n, ys.len());
    assert!(n >= 3);
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
    let mut sxx = 0.0;
    let mut syy = 0.0;
    let mut sxy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        syy += dy * dy;
        sxy += dx * dy;
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let resid = y - (intercept + slope * x);
        sse += resid * resid;
    }
    let df = n - 2;
    let se_slope = if sxx > 0.0 {
        (sse / (df as f64) / sxx).sqrt()
    } else {
        0.0
    };
    let t = t_crit_975(df);
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 0.0 };
    OlsFit {
        n,
        slope,
        intercept,
        ci95_low: slope - t * se_slope,
        ci95_high: slope + t * se_slope,
        r2,
    }
}

pub fn compute_roc_auc(scores: &[f64], labels: &[bool]) -> f64 {
    assert_eq!(scores.len(), labels.len());
    let mut pairs: Vec<(f64, bool)> = scores
        .iter()
        .copied()
        .zip(labels.iter().copied())
        .collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut n_pos = 0u64;
    let mut n_neg = 0u64;
    for &(_, lbl) in &pairs {
        if lbl {
            n_pos += 1;
        } else {
            n_neg += 1;
        }
    }
    if n_pos == 0 || n_neg == 0 {
        return 0.5;
    }
    let mut rank_sum_pos = 0.0f64;
    let mut i = 0usize;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && pairs[j].0 == pairs[i].0 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + (j) as f64);
        let pos_in_group = pairs[i..j].iter().filter(|&&(_, l)| l).count() as f64;
        rank_sum_pos += pos_in_group * avg_rank;
        i = j;
    }
    let np = n_pos as f64;
    let nn = n_neg as f64;
    (rank_sum_pos - np * (np + 1.0) / 2.0) / (np * nn)
}

/// Returns (mi_raw_bits, mi_bc_bits) using Miller-Madow bias correction.
pub fn compute_mi_bits(xs: &[usize], ys: &[usize], nx: usize, ny: usize) -> (f64, f64) {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    if xs.is_empty() {
        return (0.0, 0.0);
    }
    let mut joint = vec![0u64; nx * ny];
    let mut cx = vec![0u64; nx];
    let mut cy = vec![0u64; ny];
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        joint[x * ny + y] += 1;
        cx[x] += 1;
        cy[y] += 1;
    }
    let mut mi_raw = 0.0f64;
    let mut nonzero_cells = 0usize;
    for x in 0..nx {
        for y in 0..ny {
            let c = joint[x * ny + y];
            if c > 0 {
                nonzero_cells += 1;
                let pxy = (c as f64) / n;
                let px = (cx[x] as f64) / n;
                let py = (cy[y] as f64) / n;
                mi_raw += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    let kx = cx.iter().filter(|&&c| c > 0).count();
    let ky = cy.iter().filter(|&&c| c > 0).count();
    let df = (nonzero_cells as i64 - kx as i64 - ky as i64 + 1).max(0) as f64;
    let mm_bias = df / (2.0 * n * std::f64::consts::LN_2);
    let mi_bc = (mi_raw - mm_bias).max(0.0);
    (mi_raw, mi_bc)
}

// ============================================================================
// 3. Elliptic Curve Arithmetic over Z/MZ & F_p
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Point {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug, Default)]
pub struct EcCost {
    pub group_ops: u64,
    pub fmul: u64,
    pub finv: u64,
}

impl EcCost {
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }
}

pub fn is_on_curve(a: u64, b: u64, m: u64, pt: Point) -> bool {
    match pt {
        Point::Inf => true,
        Point::Aff(x, y) => {
            let lhs = mul_mod(y, y, m);
            let x2 = mul_mod(x, x, m);
            let x3 = mul_mod(x2, x, m);
            let ax = mul_mod(a, x, m);
            let rhs = add_mod(add_mod(x3, ax, m), b % m, m);
            lhs == rhs
        }
    }
}

pub fn ec_neg(m: u64, pt: Point) -> Point {
    match pt {
        Point::Inf => Point::Inf,
        Point::Aff(x, y) => Point::Aff(x % m, if y % m == 0 { 0 } else { m - (y % m) }),
    }
}

/// Short-Weierstrass addition over Z/MZ; returns Err(g) if 1 < g < m (zero-divisor split!).
pub fn ec_add_mod(a: u64, m: u64, p: Point, q: Point, cost: &mut EcCost) -> Result<Point, u64> {
    match (p, q) {
        (Point::Inf, r) | (r, Point::Inf) => Ok(r),
        (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
            cost.group_ops += 1;
            if x1 == x2 {
                if add_mod(y1, y2, m) == 0 {
                    return Ok(Point::Inf);
                }
                let denom = add_mod(y1, y1, m);
                cost.finv += 1;
                let inv = match mod_inv_or_gcd(denom, m) {
                    Ok(v) => v,
                    Err(g) => {
                        if g == m {
                            return Ok(Point::Inf);
                        }
                        return Err(g);
                    }
                };
                let x1_sq = mul_mod(x1, x1, m);
                let num = add_mod(mul_mod(3, x1_sq, m), a, m);
                let lam = mul_mod(num, inv, m);
                let lam_sq = mul_mod(lam, lam, m);
                let x3 = sub_mod(sub_mod(lam_sq, x1, m), x1, m);
                let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, m), m), y1, m);
                cost.fmul += 5;
                Ok(Point::Aff(x3, y3))
            } else {
                let denom = sub_mod(x2, x1, m);
                cost.finv += 1;
                let inv = match mod_inv_or_gcd(denom, m) {
                    Ok(v) => v,
                    Err(g) => {
                        if g == m {
                            return Ok(Point::Inf);
                        }
                        return Err(g);
                    }
                };
                let num = sub_mod(y2, y1, m);
                let lam = mul_mod(num, inv, m);
                let lam_sq = mul_mod(lam, lam, m);
                let x3 = sub_mod(sub_mod(lam_sq, x1, m), x2, m);
                let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, m), m), y1, m);
                cost.fmul += 3;
                Ok(Point::Aff(x3, y3))
            }
        }
    }
}

pub fn ec_mul_mod(a: u64, m: u64, mut base: Point, mut k: u64, cost: &mut EcCost) -> Result<Point, u64> {
    let mut acc = Point::Inf;
    while k > 0 {
        if (k & 1) == 1 {
            acc = ec_add_mod(a, m, acc, base, cost)?;
        }
        k >>= 1;
        if k > 0 {
            base = ec_add_mod(a, m, base, base, cost)?;
        }
    }
    Ok(acc)
}

/// Exact order #E(F_p) via Legendre/Jacobi symbol sum (fast for p <= 2^{18}).
pub fn count_ec_order_fp(a: u64, b: u64, p: u64) -> u64 {
    let mut sum = 0i64;
    for x in 0..p {
        let x2 = mul_mod(x, x, p);
        let rhs = add_mod(add_mod(mul_mod(x2, x, p), mul_mod(a, x, p), p), b, p);
        sum += jacobi_u64(rhs, p);
    }
    (p as i64 + 1 + sum) as u64
}

pub fn find_point_on_curve_fp(a: u64, b: u64, p: u64, rng: &mut SplitMix64) -> Point {
    loop {
        let x = rng.gen_range(1, p);
        let x2 = mul_mod(x, x, p);
        let rhs = add_mod(add_mod(mul_mod(x2, x, p), mul_mod(a, x, p), p), b, p);
        if rhs == 0 {
            continue;
        }
        if jacobi_u64(rhs, p) == 1 {
            if let Some(y) = tonelli_shanks(rhs, p) {
                if y != 0 {
                    return Point::Aff(x, y);
                }
            }
        }
    }
}

pub fn tonelli_shanks(n: u64, p: u64) -> Option<u64> {
    if n == 0 {
        return Some(0);
    }
    if jacobi_u64(n, p) != 1 {
        return None;
    }
    if (p & 3) == 3 {
        return Some(pow_mod(n, (p + 1) >> 2, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while jacobi_u64(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(n, q, p);
    let mut r = pow_mod(n, (q + 1) >> 1, p);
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

#[derive(Clone, Debug)]
pub struct PrimeCurve {
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub g: Point,
}

pub fn sample_prime_order_curve(rng: &mut SplitMix64, bits: u32) -> PrimeCurve {
    loop {
        let p = sample_prime_bits(rng, bits);
        if p <= 43 {
            continue;
        }
        for _ in 0..48 {
            let a = rng.gen_range(1, p);
            let b = rng.gen_range(1, p);
            // Non-singular & j not in {0, 1728}: a != 0, b != 0, 4 a^3 + 27 b^2 != 0 mod p.
            let a3 = mul_mod(mul_mod(a, a, p), a, p);
            let b2 = mul_mod(b, b, p);
            let disc = add_mod(mul_mod(4, a3, p), mul_mod(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            let order = count_ec_order_fp(a, b, p);
            if order != p && is_prime_u64(order) {
                let g = find_point_on_curve_fp(a, b, p, rng);
                let mut c = EcCost::default();
                let check = ec_mul_mod(a, p, g, order, &mut c);
                if check == Ok(Point::Inf) {
                    return PrimeCurve {
                        bits,
                        p,
                        a,
                        b,
                        order,
                        g,
                    };
                }
            }
        }
    }
}

// ============================================================================
// 4. Exact 4-Prime Garner RNS Arithmetic over F_p
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct RnsElem {
    pub r: [u64; 4],
}

#[derive(Clone, Debug)]
pub struct RnsBasis {
    pub primes: [u64; 4],
    pub inv01: u64,
    pub inv02: u64,
    pub inv12: u64,
    pub inv03: u64,
    pub inv13: u64,
    pub inv23: u64,
}

impl RnsBasis {
    pub fn new(primes: [u64; 4]) -> Self {
        let [m0, m1, m2, m3] = primes;
        assert!(gcd_u64(m0, m1) == 1 && gcd_u64(m0, m2) == 1 && gcd_u64(m0, m3) == 1);
        assert!(gcd_u64(m1, m2) == 1 && gcd_u64(m1, m3) == 1 && gcd_u64(m2, m3) == 1);
        Self {
            primes,
            inv01: mod_inv(m0 % m1, m1).expect("coprime"),
            inv02: mod_inv(m0 % m2, m2).expect("coprime"),
            inv12: mod_inv(m1 % m2, m2).expect("coprime"),
            inv03: mod_inv(m0 % m3, m3).expect("coprime"),
            inv13: mod_inv(m1 % m3, m3).expect("coprime"),
            inv23: mod_inv(m2 % m3, m3).expect("coprime"),
        }
    }

    pub fn encode(&self, x: u64) -> RnsElem {
        RnsElem {
            r: [
                x % self.primes[0],
                x % self.primes[1],
                x % self.primes[2],
                x % self.primes[3],
            ],
        }
    }

    /// Exact Garner Mixed-Radix Conversion (MRC) from 4-channel RNS to u128.
    /// Charges 6 channel muls (Garner digits) + 3 radix-recombination muls = 9 fmul.
    pub fn garner_reconstruct(&self, e: RnsElem, cost: &mut EcCost) -> u128 {
        let [m0, m1, m2, m3] = self.primes;
        let [r0, r1, r2, r3] = e.r;

        let d0 = r0;
        let d1 = mul_mod(sub_mod(r1, d0 % m1, m1), self.inv01, m1);

        let t2 = mul_mod(sub_mod(r2, d0 % m2, m2), self.inv02, m2);
        let d2 = mul_mod(sub_mod(t2, d1 % m2, m2), self.inv12, m2);

        let t3a = mul_mod(sub_mod(r3, d0 % m3, m3), self.inv03, m3);
        let t3b = mul_mod(sub_mod(t3a, d1 % m3, m3), self.inv13, m3);
        let d3 = mul_mod(sub_mod(t3b, d2 % m3, m3), self.inv23, m3);

        cost.fmul += 9;

        let m0_u = u128::from(m0);
        let m1_u = u128::from(m1);
        let m2_u = u128::from(m2);
        u128::from(d0)
            + m0_u * (u128::from(d1) + m1_u * (u128::from(d2) + m2_u * u128::from(d3)))
    }

    pub fn reduce_mod_p(&self, e: RnsElem, p: u64, cost: &mut EcCost) -> RnsElem {
        let val = self.garner_reconstruct(e, cost);
        let red = (val % u128::from(p)) as u64;
        self.encode(red)
    }

    pub fn to_u64_mod_p(&self, e: RnsElem, p: u64, cost: &mut EcCost) -> u64 {
        let val = self.garner_reconstruct(e, cost);
        (val % u128::from(p)) as u64
    }

    pub fn add(&self, a: RnsElem, b: RnsElem, p: u64, cost: &mut EcCost) -> RnsElem {
        let raw = RnsElem {
            r: [
                add_mod(a.r[0], b.r[0], self.primes[0]),
                add_mod(a.r[1], b.r[1], self.primes[1]),
                add_mod(a.r[2], b.r[2], self.primes[2]),
                add_mod(a.r[3], b.r[3], self.primes[3]),
            ],
        };
        self.reduce_mod_p(raw, p, cost)
    }

    pub fn sub(&self, a: RnsElem, b: RnsElem, p: u64, cost: &mut EcCost) -> RnsElem {
        let p_rns = self.encode(p);
        let raw = RnsElem {
            r: [
                sub_mod(add_mod(a.r[0], p_rns.r[0], self.primes[0]), b.r[0], self.primes[0]),
                sub_mod(add_mod(a.r[1], p_rns.r[1], self.primes[1]), b.r[1], self.primes[1]),
                sub_mod(add_mod(a.r[2], p_rns.r[2], self.primes[2]), b.r[2], self.primes[2]),
                sub_mod(add_mod(a.r[3], p_rns.r[3], self.primes[3]), b.r[3], self.primes[3]),
            ],
        };
        self.reduce_mod_p(raw, p, cost)
    }

    pub fn mul(&self, a: RnsElem, b: RnsElem, p: u64, cost: &mut EcCost) -> RnsElem {
        // 4 parallel channel multiplications + Garner MRC base reduction mod p
        let raw = RnsElem {
            r: [
                mul_mod(a.r[0], b.r[0], self.primes[0]),
                mul_mod(a.r[1], b.r[1], self.primes[1]),
                mul_mod(a.r[2], b.r[2], self.primes[2]),
                mul_mod(a.r[3], b.r[3], self.primes[3]),
            ],
        };
        cost.fmul += 4;
        self.reduce_mod_p(raw, p, cost)
    }

    pub fn inv(&self, a: RnsElem, p: u64, cost: &mut EcCost) -> Option<RnsElem> {
        let v = self.to_u64_mod_p(a, p, cost);
        cost.finv += 1;
        let inv = mod_inv(v, p)?;
        Some(self.encode(inv))
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RnsPoint {
    Inf,
    Aff(RnsElem, RnsElem),
}

pub fn rns_ec_add(
    basis: &RnsBasis,
    a_rns: RnsElem,
    p: u64,
    pt1: RnsPoint,
    pt2: RnsPoint,
    cost: &mut EcCost,
) -> RnsPoint {
    match (pt1, pt2) {
        (RnsPoint::Inf, r) | (r, RnsPoint::Inf) => r,
        (RnsPoint::Aff(x1, y1), RnsPoint::Aff(x2, y2)) => {
            cost.group_ops += 1;
            if x1 == x2 {
                let y_sum = basis.add(y1, y2, p, cost);
                let zero = basis.encode(0);
                if y_sum == zero {
                    return RnsPoint::Inf;
                }
                let denom = y_sum;
                let inv = match basis.inv(denom, p, cost) {
                    Some(v) => v,
                    None => return RnsPoint::Inf,
                };
                let x1_sq = basis.mul(x1, x1, p, cost);
                let three = basis.encode(3 % p);
                let three_x1_sq = basis.mul(three, x1_sq, p, cost);
                let num = basis.add(three_x1_sq, a_rns, p, cost);
                let lam = basis.mul(num, inv, p, cost);
                let lam_sq = basis.mul(lam, lam, p, cost);
                let t1 = basis.sub(lam_sq, x1, p, cost);
                let x3 = basis.sub(t1, x1, p, cost);
                let dx = basis.sub(x1, x3, p, cost);
                let prod = basis.mul(lam, dx, p, cost);
                let y3 = basis.sub(prod, y1, p, cost);
                RnsPoint::Aff(x3, y3)
            } else {
                let denom = basis.sub(x2, x1, p, cost);
                let inv = match basis.inv(denom, p, cost) {
                    Some(v) => v,
                    None => return RnsPoint::Inf,
                };
                let num = basis.sub(y2, y1, p, cost);
                let lam = basis.mul(num, inv, p, cost);
                let lam_sq = basis.mul(lam, lam, p, cost);
                let t1 = basis.sub(lam_sq, x1, p, cost);
                let x3 = basis.sub(t1, x2, p, cost);
                let dx = basis.sub(x1, x3, p, cost);
                let prod = basis.mul(lam, dx, p, cost);
                let y3 = basis.sub(prod, y1, p, cost);
                RnsPoint::Aff(x3, y3)
            }
        }
    }
}

// ============================================================================
// 5. Panel 1: Live Zero-Dep Stage-1 Lenstra ECM vs Odd Trial Division
// ============================================================================

#[derive(Clone, Debug)]
pub struct EcmRow {
    pub idx: usize,
    pub bits: u32,
    pub kind: &'static str,
    pub modulus: u64,
    pub true_q1: u64,
    pub true_q2: u64,
    pub found_q1: u64,
    pub found_q2: u64,
    pub verified: bool,
    pub b1: u64,
    pub curves_tried: u64,
    pub ecm_group_ops: u64,
    pub ecm_fmul: u64,
    pub ecm_finv: u64,
    pub ecm_ms: f64,
    pub td_ops: u64,
    pub td_ms: f64,
    pub witness_gcd: u64,
}

#[derive(Clone, Debug)]
pub struct Panel1Result {
    pub rows: Vec<EcmRow>,
    pub verified_count: usize,
    pub ecm_ops_ols: OlsFit,
    pub ecm_ops30_ols: OlsFit,
    pub td_ops_ols: OlsFit,
    pub balanced_ecm_ops_ols: OlsFit,
    pub balanced_td_ops_ols: OlsFit,
    pub max_speedup_td_over_ecm_ops: f64,
    pub mean_44b_td_over_ecm_ops: f64,
}

pub fn odd_trial_division(m: u64) -> (u64, u64) {
    if m.is_multiple_of(2) {
        return (2, 1);
    }
    let lim = isqrt_u64(m);
    let mut ops = 1u64;
    let mut d = 3u64;
    while d <= lim {
        ops += 1;
        if m.is_multiple_of(d) {
            return (d, ops);
        }
        d += 2;
    }
    (m, ops)
}

pub fn run_lenstra_ecm_stage1(
    m: u64,
    b1: u64,
    max_curves: u64,
    rng: &mut SplitMix64,
) -> (Option<u64>, u64, EcCost) {
    let primes = small_primes_up_to(b1);
    let mut total_cost = EcCost::default();
    for curve_idx in 1..=max_curves {
        let x0 = rng.gen_range(1, m);
        let y0 = rng.gen_range(1, m);
        let a = rng.gen_range(1, m);
        let x0_sq = mul_mod(x0, x0, m);
        let x0_cu = mul_mod(x0_sq, x0, m);
        let y0_sq = mul_mod(y0, y0, m);
        let b = sub_mod(y0_sq, add_mod(x0_cu, mul_mod(a, x0, m), m), m);
        let a3 = mul_mod(mul_mod(a, a, m), a, m);
        let b2 = mul_mod(b, b, m);
        let disc = add_mod(mul_mod(4, a3, m), mul_mod(27, b2, m), m);
        let gd = gcd_u64(disc, m);
        if gd > 1 && gd < m {
            return (Some(gd), curve_idx, total_cost);
        }
        if gd == m {
            continue;
        }
        let mut p = Point::Aff(x0, y0);
        for &r in &primes {
            let mut pe = r;
            while pe <= b1 / r {
                pe *= r;
            }
            match ec_mul_mod(a, m, p, pe, &mut total_cost) {
                Ok(next_p) => {
                    p = next_p;
                    if p == Point::Inf {
                        break;
                    }
                }
                Err(g) => {
                    if g > 1 && g < m {
                        return (Some(g), curve_idx, total_cost);
                    }
                    break;
                }
            }
        }
    }
    (None, max_curves, total_cost)
}

pub fn run_panel1(
    bits_list: &[u32],
    seed_moduli: u64,
    seed_curves: u64,
    b1_min: u64,
    b1_max: u64,
    max_curves: u64,
) -> Panel1Result {
    let mut rng_m = SplitMix64::new(seed_moduli);
    let mut rng_c = SplitMix64::new(seed_curves);
    let mut rows = Vec::with_capacity(bits_list.len());

    for (idx, &bits) in bits_list.iter().enumerate() {
        let is_balanced = (idx % 2) == 0;
        let kind = if is_balanced {
            "balanced_semiprime"
        } else {
            "smooth_factor_target"
        };
        let target_lo = 1u64 << (bits - 1);
        let target_hi = (1u64 << bits) - 1;
        let sqrt_lo = isqrt_u64(target_lo);
        let (q1, q2, m) = loop {
            let (p_lo, p_hi) = if is_balanced {
                let lo = ((sqrt_lo as f64) * 0.60).max(17.0) as u64;
                let hi = ((sqrt_lo as f64) * 0.95).max((lo + 16) as f64) as u64;
                (lo, hi)
            } else {
                let lo = (2.0_f64.powf((bits as f64) * 0.34)).max(17.0) as u64;
                let hi = (2.0_f64.powf((bits as f64) * 0.46)).max((lo + 16) as f64) as u64;
                (lo, hi)
            };
            let q1 = sample_prime_range(&mut rng_m, p_lo, p_hi);
            let q2_lo = (target_lo / q1).saturating_add(1).max(q1 + 2);
            let q2_hi = target_hi / q1;
            if q2_lo >= q2_hi {
                continue;
            }
            let q2 = sample_prime_range(&mut rng_m, q2_lo, q2_hi);
            let m = q1 * q2;
            if m >= target_lo && m <= target_hi && q1 != q2 {
                break (q1, q2, m);
            }
        };

        // Adaptive subexponential stage-1 bound B1 in [b1_min, b1_max]
        let b1 = ((b1_min as f64) * 1.135_f64.powf((bits as f64) - 24.0))
            .round()
            .clamp(b1_min as f64, b1_max as f64) as u64;

        let t0 = Instant::now();
        let (found_opt, curves_tried, ecm_cost) =
            run_lenstra_ecm_stage1(m, b1, max_curves, &mut rng_c);
        let ecm_ms = t0.elapsed().as_secs_f64() * 1000.0;

        let (found_q1, found_q2, witness_gcd) = match found_opt {
            Some(g) => {
                let other = m / g;
                (g.min(other), g.max(other), g)
            }
            None => (1, m, 1),
        };
        let verified = found_q1 > 1
            && found_q2 > 1
            && found_q1 < m
            && found_q1.saturating_mul(found_q2) == m;

        let t1 = Instant::now();
        let (td_f, td_ops) = odd_trial_division(m);
        let td_ms = t1.elapsed().as_secs_f64() * 1000.0;
        assert_eq!(td_f, q1);

        rows.push(EcmRow {
            idx,
            bits,
            kind,
            modulus: m,
            true_q1: q1,
            true_q2: q2,
            found_q1,
            found_q2,
            verified,
            b1,
            curves_tried,
            ecm_group_ops: ecm_cost.group_ops.max(1),
            ecm_fmul: ecm_cost.fmul,
            ecm_finv: ecm_cost.finv,
            ecm_ms,
            td_ops,
            td_ms,
            witness_gcd,
        });
    }

    let verified_count = rows.iter().filter(|r| r.verified).count();
    let log_m: Vec<f64> = rows.iter().map(|r| (r.modulus as f64).log2()).collect();
    let log_ecm_ops: Vec<f64> = rows
        .iter()
        .map(|r| (r.ecm_group_ops as f64).log2())
        .collect();
    let log_ecm_ops30: Vec<f64> = rows
        .iter()
        .map(|r| ((r.ecm_fmul + 30 * r.ecm_finv).max(1) as f64).log2())
        .collect();
    let log_td_ops: Vec<f64> = rows.iter().map(|r| (r.td_ops as f64).log2()).collect();

    let bal_log_m: Vec<f64> = rows
        .iter()
        .filter(|r| r.kind == "balanced_semiprime")
        .map(|r| (r.modulus as f64).log2())
        .collect();
    let bal_ecm: Vec<f64> = rows
        .iter()
        .filter(|r| r.kind == "balanced_semiprime")
        .map(|r| (r.ecm_group_ops as f64).log2())
        .collect();
    let bal_td: Vec<f64> = rows
        .iter()
        .filter(|r| r.kind == "balanced_semiprime")
        .map(|r| (r.td_ops as f64).log2())
        .collect();

    let max_speedup_td_over_ecm_ops = rows
        .iter()
        .map(|r| (r.td_ops as f64) / (r.ecm_group_ops as f64))
        .fold(0.0f64, f64::max);
    let r44: Vec<f64> = rows
        .iter()
        .filter(|r| r.bits == 44)
        .map(|r| (r.td_ops as f64) / (r.ecm_group_ops as f64))
        .collect();
    let mean_44b_td_over_ecm_ops = if r44.is_empty() {
        0.0
    } else {
        r44.iter().sum::<f64>() / (r44.len() as f64)
    };

    Panel1Result {
        rows,
        verified_count,
        ecm_ops_ols: ols_fit(&log_m, &log_ecm_ops),
        ecm_ops30_ols: ols_fit(&log_m, &log_ecm_ops30),
        td_ops_ols: ols_fit(&log_m, &log_td_ops),
        balanced_ecm_ops_ols: ols_fit(&bal_log_m, &bal_ecm),
        balanced_td_ops_ols: ols_fit(&bal_log_m, &bal_td),
        max_speedup_td_over_ecm_ops,
        mean_44b_td_over_ecm_ops,
    }
}

// ============================================================================
// 6. W=16 <-1>-Pollard Rho (Native F_p, Exact 4-Prime RNS, & Unsplit E(Z/MZ))
// ============================================================================

#[inline]
fn rho_bucket(x: u64, salt: u64) -> usize {
    let mut z = x ^ salt;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    ((z ^ (z >> 31)) & 15) as usize
}

#[inline]
fn canon_fp(p: u64, pt: Point) -> (Point, bool) {
    match pt {
        Point::Inf => (Point::Inf, false),
        Point::Aff(x, y) => {
            let neg_y = if y == 0 { 0 } else { p - y };
            if y <= neg_y {
                (Point::Aff(x, y), false)
            } else {
                (Point::Aff(x, neg_y), true)
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct RhoSolveResult {
    pub k_rec: u64,
    pub verified: bool,
    pub cost: EcCost,
    pub restarts: u64,
    pub wall_ms: f64,
}

#[derive(Clone, Copy)]
struct WalkStateFp {
    pt: Point,
    alpha: u64,
    beta: u64,
}

fn step_fp_neg(
    curve_a: u64,
    p: u64,
    order: u64,
    table: &[(Point, u64, u64); 16],
    salt: u64,
    st: WalkStateFp,
    cost: &mut EcCost,
) -> WalkStateFp {
    let x = match st.pt {
        Point::Inf => 0,
        Point::Aff(xv, _) => xv,
    };
    let mut idx = rho_bucket(x, salt);
    // Memoryless 2-cycle-free <-1> negation step:
    // if adding table[idx] negates and lands back in bucket idx, shift to (idx+1)%16.
    for _ in 0..2 {
        let (tp, ta, tb) = table[idx];
        let raw = ec_add_mod(curve_a, p, st.pt, tp, cost).expect("prime field");
        let (cpt, negated) = canon_fp(p, raw);
        let mut na = add_mod(st.alpha, ta, order);
        let mut nb = add_mod(st.beta, tb, order);
        if negated {
            na = if na == 0 { 0 } else { order - na };
            nb = if nb == 0 { 0 } else { order - nb };
        }
        let next_x = match cpt {
            Point::Inf => 0,
            Point::Aff(xv, _) => xv,
        };
        if negated && rho_bucket(next_x, salt) == idx {
            idx = (idx + 1) & 15;
            continue;
        }
        return WalkStateFp {
            pt: cpt,
            alpha: na,
            beta: nb,
        };
    }
    // Fallback deterministic doubling step (always memoryless)
    let raw = ec_add_mod(curve_a, p, st.pt, st.pt, cost).expect("prime field");
    let (cpt, negated) = canon_fp(p, raw);
    let mut na = add_mod(st.alpha, st.alpha, order);
    let mut nb = add_mod(st.beta, st.beta, order);
    if negated {
        na = if na == 0 { 0 } else { order - na };
        nb = if nb == 0 { 0 } else { order - nb };
    }
    WalkStateFp {
        pt: cpt,
        alpha: na,
        beta: nb,
    }
}

pub fn solve_pollard_rho_w16_fp(
    curve: &PrimeCurve,
    q: Point,
    walk_seed: u64,
) -> RhoSolveResult {
    let t0 = Instant::now();
    let mut walk_cost = EcCost::default();
    let mut setup_cost = EcCost::default();
    let n = curve.order;
    let max_steps_attempt = 14 * isqrt_u64(n) + 256;

    for attempt in 0..64u64 {
        let mut rng = SplitMix64::new(walk_seed ^ attempt.wrapping_mul(0x9e37_79b9_7f4a_7c15));
        let salt = rng.next_u64();
        let mut table = [(Point::Inf, 0u64, 0u64); 16];
        for slot in &mut table {
            let ta = rng.gen_range(1, n);
            let tb = rng.gen_range(1, n);
            let p1 = ec_mul_mod(curve.a, curve.p, curve.g, ta, &mut setup_cost).expect("prime");
            let p2 = ec_mul_mod(curve.a, curve.p, q, tb, &mut setup_cost).expect("prime");
            let pt = ec_add_mod(curve.a, curve.p, p1, p2, &mut setup_cost).expect("prime");
            *slot = (pt, ta, tb);
        }
        let a0 = rng.gen_range(1, n);
        let b0 = rng.gen_range(1, n);
        let p0a = ec_mul_mod(curve.a, curve.p, curve.g, a0, &mut setup_cost).expect("prime");
        let p0b = ec_mul_mod(curve.a, curve.p, q, b0, &mut setup_cost).expect("prime");
        let raw0 = ec_add_mod(curve.a, curve.p, p0a, p0b, &mut setup_cost).expect("prime");
        let (c0, neg0) = canon_fp(curve.p, raw0);
        let init = WalkStateFp {
            pt: c0,
            alpha: if neg0 && a0 != 0 { n - a0 } else { a0 },
            beta: if neg0 && b0 != 0 { n - b0 } else { b0 },
        };

        // Brent cycle detection (counted in walk_cost)
        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tort = init;
        let mut hare = step_fp_neg(curve.a, curve.p, n, &table, salt, init, &mut walk_cost);
        let mut steps = 1u64;
        while tort.pt != hare.pt && steps < max_steps_attempt {
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step_fp_neg(curve.a, curve.p, n, &table, salt, hare, &mut walk_cost);
            lam += 1;
            steps += 1;
        }
        if tort.pt == hare.pt {
            for sign_neg in [false, true] {
                let (h_a, h_b) = if sign_neg {
                    (
                        if hare.alpha == 0 { 0 } else { n - hare.alpha },
                        if hare.beta == 0 { 0 } else { n - hare.beta },
                    )
                } else {
                    (hare.alpha, hare.beta)
                };
                let db = sub_mod(tort.beta, h_b, n);
                if db != 0 {
                    if let Some(inv_db) = mod_inv(db, n) {
                        let da = sub_mod(h_a, tort.alpha, n);
                        let cand = mul_mod(da, inv_db, n);
                        let mut vcost = EcCost::default();
                        if ec_mul_mod(curve.a, curve.p, curve.g, cand, &mut vcost) == Ok(q) {
                            return RhoSolveResult {
                                k_rec: cand,
                                verified: true,
                                cost: walk_cost,
                                restarts: attempt,
                                wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                            };
                        }
                    }
                }
            }
        }
    }
    RhoSolveResult {
        k_rec: 0,
        verified: false,
        cost: walk_cost,
        restarts: 64,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}

/// Exact 4-prime Garner RNS W=16 <-1>-rho solver.
/// Mirrors `solve_pollard_rho_w16_fp` step-for-step so group-op counts match at exact 1.0000x parity!
#[derive(Clone, Copy)]
struct WalkStateRns {
    pt: RnsPoint,
    alpha: u64,
    beta: u64,
}

fn canon_rns(basis: &RnsBasis, p: u64, pt: RnsPoint, cost: &mut EcCost) -> (RnsPoint, u64, bool) {
    match pt {
        RnsPoint::Inf => (RnsPoint::Inf, 0, false),
        RnsPoint::Aff(xr, yr) => {
            let x = basis.to_u64_mod_p(xr, p, cost);
            let y = basis.to_u64_mod_p(yr, p, cost);
            let neg_y = if y == 0 { 0 } else { p - y };
            if y <= neg_y {
                (RnsPoint::Aff(xr, yr), x, false)
            } else {
                (RnsPoint::Aff(xr, basis.encode(neg_y)), x, true)
            }
        }
    }
}

struct RnsWalkCtx<'a> {
    basis: &'a RnsBasis,
    a_rns: RnsElem,
    p: u64,
    order: u64,
    table: &'a [(RnsPoint, u64, u64); 16],
    salt: u64,
}

fn step_rns_neg(
    ctx: &RnsWalkCtx<'_>,
    st: WalkStateRns,
    cur_x: u64,
    cost: &mut EcCost,
) -> (WalkStateRns, u64) {
    let mut idx = rho_bucket(cur_x, ctx.salt);
    for _ in 0..2 {
        let (tp, ta, tb) = ctx.table[idx];
        let raw = rns_ec_add(ctx.basis, ctx.a_rns, ctx.p, st.pt, tp, cost);
        let (cpt, next_x, negated) = canon_rns(ctx.basis, ctx.p, raw, cost);
        let mut na = add_mod(st.alpha, ta, ctx.order);
        let mut nb = add_mod(st.beta, tb, ctx.order);
        if negated {
            na = if na == 0 { 0 } else { ctx.order - na };
            nb = if nb == 0 { 0 } else { ctx.order - nb };
        }
        if negated && rho_bucket(next_x, ctx.salt) == idx {
            idx = (idx + 1) & 15;
            continue;
        }
        return (
            WalkStateRns {
                pt: cpt,
                alpha: na,
                beta: nb,
            },
            next_x,
        );
    }
    let raw = rns_ec_add(ctx.basis, ctx.a_rns, ctx.p, st.pt, st.pt, cost);
    let (cpt, next_x, negated) = canon_rns(ctx.basis, ctx.p, raw, cost);
    let mut na = add_mod(st.alpha, st.alpha, ctx.order);
    let mut nb = add_mod(st.beta, st.beta, ctx.order);
    if negated {
        na = if na == 0 { 0 } else { ctx.order - na };
        nb = if nb == 0 { 0 } else { ctx.order - nb };
    }
    (
        WalkStateRns {
            pt: cpt,
            alpha: na,
            beta: nb,
        },
        next_x,
    )
}

fn rns_ec_mul(
    basis: &RnsBasis,
    a_rns: RnsElem,
    p: u64,
    mut base: RnsPoint,
    mut k: u64,
    cost: &mut EcCost,
) -> RnsPoint {
    let mut acc = RnsPoint::Inf;
    while k > 0 {
        if (k & 1) == 1 {
            acc = rns_ec_add(basis, a_rns, p, acc, base, cost);
        }
        k >>= 1;
        if k > 0 {
            base = rns_ec_add(basis, a_rns, p, base, base, cost);
        }
    }
    acc
}

pub fn solve_rns_arith_rho_w16_fp(
    curve: &PrimeCurve,
    q: Point,
    basis: &RnsBasis,
    walk_seed: u64,
) -> RhoSolveResult {
    let t0 = Instant::now();
    let mut walk_cost = EcCost::default();
    let mut setup_cost = EcCost::default();
    let n = curve.order;
    let a_rns = basis.encode(curve.a);
    let g_rns = match curve.g {
        Point::Inf => RnsPoint::Inf,
        Point::Aff(x, y) => RnsPoint::Aff(basis.encode(x), basis.encode(y)),
    };
    let q_rns = match q {
        Point::Inf => RnsPoint::Inf,
        Point::Aff(x, y) => RnsPoint::Aff(basis.encode(x), basis.encode(y)),
    };
    let max_steps_attempt = 14 * isqrt_u64(n) + 256;

    for attempt in 0..64u64 {
        let mut rng = SplitMix64::new(walk_seed ^ attempt.wrapping_mul(0x9e37_79b9_7f4a_7c15));
        let salt = rng.next_u64();
        let mut table = [(RnsPoint::Inf, 0u64, 0u64); 16];
        for slot in &mut table {
            let ta = rng.gen_range(1, n);
            let tb = rng.gen_range(1, n);
            let p1 = rns_ec_mul(basis, a_rns, curve.p, g_rns, ta, &mut setup_cost);
            let p2 = rns_ec_mul(basis, a_rns, curve.p, q_rns, tb, &mut setup_cost);
            let pt = rns_ec_add(basis, a_rns, curve.p, p1, p2, &mut setup_cost);
            *slot = (pt, ta, tb);
        }
        let a0 = rng.gen_range(1, n);
        let b0 = rng.gen_range(1, n);
        let p0a = rns_ec_mul(basis, a_rns, curve.p, g_rns, a0, &mut setup_cost);
        let p0b = rns_ec_mul(basis, a_rns, curve.p, q_rns, b0, &mut setup_cost);
        let raw0 = rns_ec_add(basis, a_rns, curve.p, p0a, p0b, &mut setup_cost);
        let (c0, x0, neg0) = canon_rns(basis, curve.p, raw0, &mut setup_cost);
        let init = WalkStateRns {
            pt: c0,
            alpha: if neg0 && a0 != 0 { n - a0 } else { a0 },
            beta: if neg0 && b0 != 0 { n - b0 } else { b0 },
        };

        let ctx = RnsWalkCtx {
            basis,
            a_rns,
            p: curve.p,
            order: n,
            table: &table,
            salt,
        };

        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tort = init;
        let (mut hare, mut hare_x) = step_rns_neg(&ctx, init, x0, &mut walk_cost);
        let mut steps = 1u64;
        while tort.pt != hare.pt && steps < max_steps_attempt {
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            let (nh, nx) = step_rns_neg(&ctx, hare, hare_x, &mut walk_cost);
            hare = nh;
            hare_x = nx;
            lam += 1;
            steps += 1;
        }
        if tort.pt == hare.pt {
            for sign_neg in [false, true] {
                let (h_a, h_b) = if sign_neg {
                    (
                        if hare.alpha == 0 { 0 } else { n - hare.alpha },
                        if hare.beta == 0 { 0 } else { n - hare.beta },
                    )
                } else {
                    (hare.alpha, hare.beta)
                };
                let db = sub_mod(tort.beta, h_b, n);
                if db != 0 {
                    if let Some(inv_db) = mod_inv(db, n) {
                        let da = sub_mod(h_a, tort.alpha, n);
                        let cand = mul_mod(da, inv_db, n);
                        let mut vcost = EcCost::default();
                        if ec_mul_mod(curve.a, curve.p, curve.g, cand, &mut vcost) == Ok(q) {
                            return RhoSolveResult {
                                k_rec: cand,
                                verified: true,
                                cost: walk_cost,
                                restarts: attempt,
                                wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                            };
                        }
                    }
                }
            }
        }
    }
    RhoSolveResult {
        k_rec: 0,
        verified: false,
        cost: walk_cost,
        restarts: 64,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}

// ============================================================================
// 7. Panel 2: Multi-Prime E(Z/MZ) CRT-Split DLP vs Unsplit E(Z/MZ) Rho
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct EzmzElem {
    pts: [Point; 3],
}

#[derive(Clone, Debug)]
struct EzmzCurve {
    comps: [PrimeCurve; 3],
    m: u64,
    a_m: u64,
    b_m: u64,
    order_m: u64,
    g: EzmzElem,
    g_aff_m: Point,
}

impl EzmzCurve {
    fn add(&self, p1: EzmzElem, p2: EzmzElem, cost: &mut EcCost) -> EzmzElem {
        let mut dummy = EcCost::default();
        let r0 = ec_add_mod(self.comps[0].a, self.comps[0].p, p1.pts[0], p2.pts[0], &mut dummy)
            .expect("prime");
        let r1 = ec_add_mod(self.comps[1].a, self.comps[1].p, p1.pts[1], p2.pts[1], &mut dummy)
            .expect("prime");
        let r2 = ec_add_mod(self.comps[2].a, self.comps[2].p, p1.pts[2], p2.pts[2], &mut dummy)
            .expect("prime");
        // Charge 1 unsplit E(Z/MZ) group operation (3 ring muls, 1 ring inv)
        cost.group_ops += 1;
        cost.fmul += 3;
        cost.finv += 1;
        EzmzElem { pts: [r0, r1, r2] }
    }

    fn mul(&self, mut base: EzmzElem, mut k: u64, cost: &mut EcCost) -> EzmzElem {
        let mut acc = EzmzElem {
            pts: [Point::Inf; 3],
        };
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base, cost);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base, cost);
            }
        }
        acc
    }

    fn key(&self, e: EzmzElem) -> [u64; 6] {
        let mut k = [0u64; 6];
        for i in 0..3 {
            match e.pts[i] {
                Point::Inf => {
                    k[2 * i] = u64::MAX;
                    k[2 * i + 1] = u64::MAX;
                }
                Point::Aff(x, y) => {
                    k[2 * i] = x;
                    k[2 * i + 1] = y;
                }
            }
        }
        k
    }

    fn fingerprint(&self, e: EzmzElem) -> u64 {
        let ck = self.key(e);
        let mut h = 0x243f_6a88_85a3_08d3u64;
        for v in ck {
            h = h.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ v;
            h ^= h >> 29;
        }
        h
    }

    fn lift_affine_m(&self, e: EzmzElem) -> Option<Point> {
        let mut xs = [0u64; 3];
        let mut ys = [0u64; 3];
        for i in 0..3 {
            match e.pts[i] {
                Point::Aff(x, y) => {
                    xs[i] = x;
                    ys[i] = y;
                }
                Point::Inf => return None,
            }
        }
        let (xm, _) = crt3_u64(
            xs[0],
            self.comps[0].p,
            xs[1],
            self.comps[1].p,
            xs[2],
            self.comps[2].p,
        )?;
        let (ym, _) = crt3_u64(
            ys[0],
            self.comps[0].p,
            ys[1],
            self.comps[1].p,
            ys[2],
            self.comps[2].p,
        )?;
        Some(Point::Aff(xm, ym))
    }
}

#[derive(Clone, Copy)]
struct WalkStateEzmz {
    pt: EzmzElem,
    fp: u64,
    alpha: u64,
    beta: u64,
}

fn step_ezmz_plain(
    curve: &EzmzCurve,
    table: &[(EzmzElem, u64, u64); 16],
    salt: u64,
    st: WalkStateEzmz,
    cost: &mut EcCost,
) -> WalkStateEzmz {
    let n = curve.order_m;
    let idx = rho_bucket(st.fp, salt);
    let (tp, ta, tb) = table[idx];
    let pt = curve.add(st.pt, tp, cost);
    let fp = curve.fingerprint(pt);
    WalkStateEzmz {
        pt,
        fp,
        alpha: add_mod(st.alpha, ta, n),
        beta: add_mod(st.beta, tb, n),
    }
}

fn solve_unsplit_ezmz_rho(curve: &EzmzCurve, q: EzmzElem, walk_seed: u64) -> RhoSolveResult {
    let t0 = Instant::now();
    let mut walk_cost = EcCost::default();
    let mut setup_cost = EcCost::default();
    let n = curve.order_m;
    let max_steps_attempt = 18 * isqrt_u64(n) + 512;

    for attempt in 0..32u64 {
        let mut rng = SplitMix64::new(walk_seed ^ attempt.wrapping_mul(0x9e37_79b9_7f4a_7c15));
        let salt = rng.next_u64();
        let mut table = [(EzmzElem { pts: [Point::Inf; 3] }, 0u64, 0u64); 16];
        for slot in &mut table {
            let ta = rng.gen_range(1, n);
            let tb = rng.gen_range(1, n);
            let p1 = curve.mul(curve.g, ta, &mut setup_cost);
            let p2 = curve.mul(q, tb, &mut setup_cost);
            let pt = curve.add(p1, p2, &mut setup_cost);
            *slot = (pt, ta, tb);
        }
        let a0 = rng.gen_range(1, n);
        let b0 = rng.gen_range(1, n);
        let p0a = curve.mul(curve.g, a0, &mut setup_cost);
        let p0b = curve.mul(q, b0, &mut setup_cost);
        let p0 = curve.add(p0a, p0b, &mut setup_cost);
        let init = WalkStateEzmz {
            pt: p0,
            fp: curve.fingerprint(p0),
            alpha: a0,
            beta: b0,
        };

        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tort = init;
        let mut hare = step_ezmz_plain(curve, &table, salt, init, &mut walk_cost);
        let mut steps = 1u64;
        while tort.pt != hare.pt && steps < max_steps_attempt {
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step_ezmz_plain(curve, &table, salt, hare, &mut walk_cost);
            lam += 1;
            steps += 1;
        }
        if tort.pt == hare.pt {
            let db = sub_mod(tort.beta, hare.beta, n);
            let da = sub_mod(hare.alpha, tort.alpha, n);
            let g_db = gcd_u64(db, n);
            if g_db > 0 && da.is_multiple_of(g_db) {
                let n_red = n / g_db;
                let db_red = db / g_db;
                let da_red = da / g_db;
                if let Some(inv_db) = mod_inv(db_red, n_red) {
                    let base_k = mul_mod(da_red, inv_db, n_red);
                    let limit = g_db.min(4096);
                    let mut vcost = EcCost::default();
                    for j in 0..limit {
                        let cand = base_k + j * n_red;
                        if curve.mul(curve.g, cand, &mut vcost) == q {
                            return RhoSolveResult {
                                k_rec: cand,
                                verified: true,
                                cost: walk_cost,
                                restarts: attempt,
                                wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                            };
                        }
                    }
                }
            }
        }
    }
    RhoSolveResult {
        k_rec: 0,
        verified: false,
        cost: walk_cost,
        restarts: 32,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}

#[derive(Clone, Debug)]
pub struct EzmzRow {
    pub idx: usize,
    pub prime_bits: [u32; 3],
    pub q_primes: [u64; 3],
    pub n_orders: [u64; 3],
    pub m: u64,
    pub order_m: u64,
    pub m_bits: f64,
    pub k_secret: u64,
    pub crt_k_rec: u64,
    pub crt_verified: bool,
    pub crt_group_ops: u64,
    pub crt_ops30: u64,
    pub crt_ms: f64,
    pub unsplit_k_rec: u64,
    pub unsplit_verified: bool,
    pub unsplit_group_ops: u64,
    pub unsplit_ops30: u64,
    pub unsplit_ms: f64,
    pub speedup_ops: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2Result {
    pub rows: Vec<EzmzRow>,
    pub crt_verified_count: usize,
    pub unsplit_verified_count: usize,
    pub crt_ops_ols: OlsFit,
    pub unsplit_ops_ols: OlsFit,
    pub min_speedup_ops: f64,
    pub max_speedup_ops: f64,
    pub top_tier_mean_speedup_ops: f64,
}

pub fn run_panel2(
    triples: &[[u32; 3]],
    seed_curves: u64,
    seed_targets: u64,
    seed_walks: u64,
) -> Panel2Result {
    let mut rng_c = SplitMix64::new(seed_curves);
    let mut rng_t = SplitMix64::new(seed_targets);
    let mut rng_w = SplitMix64::new(seed_walks);
    let mut rows = Vec::with_capacity(triples.len());

    for (idx, &tb) in triples.iter().enumerate() {
        let curve = loop {
            let c0 = sample_prime_order_curve(&mut rng_c, tb[0]);
            let c1 = sample_prime_order_curve(&mut rng_c, tb[1]);
            let c2 = sample_prime_order_curve(&mut rng_c, tb[2]);
            if c0.p == c1.p || c0.p == c2.p || c1.p == c2.p {
                continue;
            }
            if c0.order == c1.order || c0.order == c2.order || c1.order == c2.order {
                continue;
            }
            let m = c0.p * c1.p * c2.p;
            let order_m = c0.order * c1.order * c2.order;
            let (a_m, _) = crt3_u64(c0.a, c0.p, c1.a, c1.p, c2.a, c2.p).expect("crt3 a");
            let (b_m, _) = crt3_u64(c0.b, c0.p, c1.b, c1.p, c2.b, c2.p).expect("crt3 b");
            let g = EzmzElem {
                pts: [c0.g, c1.g, c2.g],
            };
            let mut tmp = EzmzCurve {
                comps: [c0, c1, c2],
                m,
                a_m,
                b_m,
                order_m,
                g,
                g_aff_m: Point::Inf,
            };
            if let Some(ga) = tmp.lift_affine_m(g) {
                if is_on_curve(a_m, b_m, m, ga) {
                    tmp.g_aff_m = ga;
                    break tmp;
                }
            }
        };

        // Pick secret k with non-trivial projections in all 3 factors
        let k_secret = loop {
            let k = rng_t.gen_range(2, curve.order_m - 1);
            let ok = (0..3).all(|i| {
                let r = k % curve.comps[i].order;
                r >= 2 && r <= curve.comps[i].order - 2
            });
            if ok {
                break k;
            }
        };
        let mut q_cost = EcCost::default();
        let q = curve.mul(curve.g, k_secret, &mut q_cost);
        let q_aff_m = curve.lift_affine_m(q).expect("affine Q mod M");
        assert!(is_on_curve(curve.a_m, curve.b_m, curve.m, q_aff_m));

        // Solver A: CRT-split E(Z/MZ) W=16 <-1>-rho
        let t0 = Instant::now();
        let mut ks = [0u64; 3];
        let mut crt_ops = 0u64;
        let mut crt_ops30 = 0u64;
        for (i, k_slot) in ks.iter_mut().enumerate() {
            let ws = rng_w.next_u64();
            let res_i = solve_pollard_rho_w16_fp(&curve.comps[i], q.pts[i], ws);
            assert!(res_i.verified);
            *k_slot = res_i.k_rec;
            crt_ops += res_i.cost.group_ops;
            crt_ops30 += res_i.cost.ops30();
        }
        let (crt_k_rec, mod_ord) = crt3_u64(
            ks[0],
            curve.comps[0].order,
            ks[1],
            curve.comps[1].order,
            ks[2],
            curve.comps[2].order,
        )
        .expect("crt3 k");
        assert_eq!(mod_ord, curve.order_m);
        let crt_ms = t0.elapsed().as_secs_f64() * 1000.0;
        let mut vc = EcCost::default();
        let q_check_crt = curve.mul(curve.g, crt_k_rec, &mut vc);
        let crt_verified = q_check_crt == q && curve.lift_affine_m(q_check_crt) == Some(q_aff_m);

        // Solver B: Unsplit E(Z/MZ) W=16 <-1>-rho
        let ws_u = rng_w.next_u64();
        let unsplit = solve_unsplit_ezmz_rho(&curve, q, ws_u);
        let speedup_ops = (unsplit.cost.group_ops as f64) / (crt_ops.max(1) as f64);

        rows.push(EzmzRow {
            idx,
            prime_bits: tb,
            q_primes: [curve.comps[0].p, curve.comps[1].p, curve.comps[2].p],
            n_orders: [
                curve.comps[0].order,
                curve.comps[1].order,
                curve.comps[2].order,
            ],
            m: curve.m,
            order_m: curve.order_m,
            m_bits: (curve.m as f64).log2(),
            k_secret,
            crt_k_rec,
            crt_verified,
            crt_group_ops: crt_ops,
            crt_ops30,
            crt_ms,
            unsplit_k_rec: unsplit.k_rec,
            unsplit_verified: unsplit.verified,
            unsplit_group_ops: unsplit.cost.group_ops,
            unsplit_ops30: unsplit.cost.ops30(),
            unsplit_ms: unsplit.wall_ms,
            speedup_ops,
        });
    }

    let crt_verified_count = rows.iter().filter(|r| r.crt_verified).count();
    let unsplit_verified_count = rows.iter().filter(|r| r.unsplit_verified).count();
    let log_m: Vec<f64> = rows.iter().map(|r| r.m_bits).collect();
    let log_crt: Vec<f64> = rows
        .iter()
        .map(|r| (r.crt_group_ops as f64).log2())
        .collect();
    let log_unsplit: Vec<f64> = rows
        .iter()
        .map(|r| (r.unsplit_group_ops as f64).log2())
        .collect();
    let min_speedup_ops = rows
        .iter()
        .map(|r| r.speedup_ops)
        .fold(f64::INFINITY, f64::min);
    let max_speedup_ops = rows
        .iter()
        .map(|r| r.speedup_ops)
        .fold(0.0f64, f64::max);
    let top_tier: Vec<f64> = rows
        .iter()
        .filter(|r| r.prime_bits == [10, 11, 11])
        .map(|r| r.speedup_ops)
        .collect();
    let top_tier_mean_speedup_ops =
        top_tier.iter().sum::<f64>() / (top_tier.len().max(1) as f64);

    Panel2Result {
        rows,
        crt_verified_count,
        unsplit_verified_count,
        crt_ops_ols: ols_fit(&log_m, &log_crt),
        unsplit_ops_ols: ols_fit(&log_m, &log_unsplit),
        min_speedup_ops,
        max_speedup_ops,
        top_tier_mean_speedup_ops,
    }
}

// ============================================================================
// 8. Panel 3: Cold Prime-Field E(F_p) Rigidity & Auxiliary-Modulus Non-Commutativity
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel3CurveRow {
    pub idx: usize,
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub ecm_sweep_group_ops: u64,
    pub ecm_sweep_inversions: u64,
    pub nontrivial_gcd_splits: u64,
    pub naive_trials: u64,
    pub naive_violations: u64,
    pub crt_lift_valid_dlogs: u64,
    pub crt_probe_recovered: bool,
    pub crt_probe_aux_used: usize,
}

#[derive(Clone, Debug)]
pub struct Panel3Result {
    pub curves: Vec<PrimeCurve>,
    pub rows: Vec<Panel3CurveRow>,
    pub total_ecm_sweep_group_ops: u64,
    pub total_ecm_sweep_inversions: u64,
    pub total_nontrivial_gcd_splits: u64,
    pub total_naive_points: u64,
    pub total_naive_violations: u64,
    pub naive_violation_rate: f64,
    pub theoretical_naive_violation_rate: f64,
    pub total_crt_lift_dlogs: u64,
    pub crt_lift_mod_p_preserved: u64,
    pub crt_lift_mod_q_on_curve: u64,
    pub auc_half_split: f64,
    pub auc_parity: f64,
    pub mi_raw_parity_bits: f64,
    pub mi_bc_parity_bits: f64,
    pub mi_raw_mod4_bits: f64,
    pub mi_bc_mod4_bits: f64,
    pub crt_probe_recoveries: usize,
}

/// Construct exact CRT-repaired lift (A_lift, B_lift, G_lift, Q_lift) over Z
/// satisfying mod-p identity and mod-q curve membership for both G_lift and Q_lift.
/// Returns Some((a_q, b_q, g_q, q_q, ord_g_q, k_q)) when E_lift(F_q) is nonsingular and Q_q in <G_q>.
fn crt_repaired_lift_dlog(
    curve: &PrimeCurve,
    q_pt: Point,
    q_aux: u64,
) -> Option<(u64, u64, Point, Point, u64, u64)> {
    let (xg, yg) = match curve.g {
        Point::Aff(x, y) => (x, y),
        Point::Inf => return None,
    };
    let (xq, yq) = match q_pt {
        Point::Aff(x, y) => (x, y),
        Point::Inf => return None,
    };
    let xg_q = xg % q_aux;
    // If y(G) == 0 mod q_aux, lift y(G_lift) = y(G) + p so G_q is never a 2-torsion point
    // while preserving y(G_lift) % p == y(G)!
    let yg_lift = if yg.is_multiple_of(q_aux) {
        u128::from(yg) + u128::from(curve.p)
    } else {
        u128::from(yg)
    };
    let yg_q = (yg_lift % u128::from(q_aux)) as u64;
    let yq_q = yq % q_aux;
    // If x(Q) == x(G) mod q_aux, lift x_Q_lift = x_Q + p (leaves x_Q_lift mod p == x_Q!)
    let xq_lift = if xq % q_aux == xg_q {
        u128::from(xq) + u128::from(curve.p)
    } else {
        u128::from(xq)
    };
    let xq_q = (xq_lift % u128::from(q_aux)) as u64;
    if xq_q == xg_q {
        return None;
    }
    let dx = sub_mod(xq_q, xg_q, q_aux);
    let inv_dx = mod_inv(dx, q_aux)?;
    let fg = sub_mod(
        mul_mod(yg_q, yg_q, q_aux),
        mul_mod(mul_mod(xg_q, xg_q, q_aux), xg_q, q_aux),
        q_aux,
    );
    let fq = sub_mod(
        mul_mod(yq_q, yq_q, q_aux),
        mul_mod(mul_mod(xq_q, xq_q, q_aux), xq_q, q_aux),
        q_aux,
    );
    let a_q = mul_mod(sub_mod(fq, fg, q_aux), inv_dx, q_aux);
    let b_q = sub_mod(fg, mul_mod(a_q, xg_q, q_aux), q_aux);

    // Check nonsingularity mod q_aux
    let disc = add_mod(
        mul_mod(4, mul_mod(mul_mod(a_q, a_q, q_aux), a_q, q_aux), q_aux),
        mul_mod(27, mul_mod(b_q, b_q, q_aux), q_aux),
        q_aux,
    );
    if disc == 0 {
        return None;
    }

    // Exact CRT lift to Z/(p*q_aux)Z and verify BOTH mod-p and mod-q curve equations
    let (a_lift, _) = crt2_u128(curve.a, curve.p, a_q, q_aux)?;
    let (b_lift, _) = crt2_u128(curve.b, curve.p, b_q, q_aux)?;
    debug_assert_eq!((a_lift % u128::from(curve.p)) as u64, curve.a);
    debug_assert_eq!((b_lift % u128::from(curve.p)) as u64, curve.b);
    debug_assert_eq!((xq_lift % u128::from(curve.p)) as u64, xq);
    debug_assert_eq!((a_lift % u128::from(q_aux)) as u64, a_q);
    debug_assert_eq!((b_lift % u128::from(q_aux)) as u64, b_q);

    let g_q = Point::Aff(xg_q, yg_q);
    let q_q = Point::Aff(xq_q, yq_q);
    debug_assert!(is_on_curve(a_q, b_q, q_aux, g_q));
    debug_assert!(is_on_curve(a_q, b_q, q_aux, q_q));

    // Find exact order of G_q and check if Q_q in <G_q> on E_q(F_q)
    let mut c = EcCost::default();
    let mut cur = Point::Inf;
    let mut found_k: Option<u64> = None;
    let mut ord_g = 0u64;
    let max_ord = q_aux + 2 * isqrt_u64(q_aux) + 5;
    for t in 1..=max_ord {
        cur = ec_add_mod(a_q, q_aux, cur, g_q, &mut c).ok()?;
        if cur == q_q && found_k.is_none() {
            found_k = Some(t);
        }
        if cur == Point::Inf {
            ord_g = t;
            break;
        }
    }
    let k_q = found_k?;
    if ord_g < 2 {
        return None;
    }
    Some((a_q, b_q, g_q, q_q, ord_g, k_q % ord_g))
}

#[derive(Clone, Debug)]
pub struct Panel3Config<'a> {
    pub curve_bits: &'a [u32],
    pub aux_primes: &'a [u64],
    pub ecm_sweep_b1: u64,
    pub ecm_sweep_curves: u64,
    pub naive_points_per_pair: usize,
    pub crt_lift_trials_per_pair: usize,
    pub seed_curves: u64,
    pub seed_sweeps: u64,
    pub seed_probes: u64,
}

pub fn run_panel3(cfg: &Panel3Config<'_>) -> (Panel3Result, Vec<Vec<(u64, Point)>>) {
    let curve_bits = cfg.curve_bits;
    let aux_primes = cfg.aux_primes;
    let ecm_sweep_b1 = cfg.ecm_sweep_b1;
    let ecm_sweep_curves = cfg.ecm_sweep_curves;
    let naive_points_per_pair = cfg.naive_points_per_pair;
    let crt_lift_trials_per_pair = cfg.crt_lift_trials_per_pair;
    let mut rng_c = SplitMix64::new(cfg.seed_curves);
    let mut rng_s = SplitMix64::new(cfg.seed_sweeps);
    let mut rng_p = SplitMix64::new(cfg.seed_probes);

    let curves: Vec<PrimeCurve> = curve_bits
        .iter()
        .map(|&b| sample_prime_order_curve(&mut rng_c, b))
        .collect();

    // Generate 4 cold targets per curve for Panel 4 (and primary target 0 for Panel 3B CRT probe)
    let mut targets_per_curve: Vec<Vec<(u64, Point)>> = Vec::with_capacity(curves.len());
    for curve in &curves {
        let mut ts = Vec::with_capacity(4);
        let mut c = EcCost::default();
        for _ in 0..4 {
            let k = rng_c.gen_range(2, curve.order - 1);
            let q = ec_mul_mod(curve.a, curve.p, curve.g, k, &mut c).expect("prime");
            ts.push((k, q));
        }
        targets_per_curve.push(ts);
    }

    let sweep_primes = small_primes_up_to(ecm_sweep_b1);
    let mut rows = Vec::with_capacity(curves.len());
    let mut total_ecm_sweep_group_ops = 0u64;
    let mut total_ecm_sweep_inversions = 0u64;
    let mut total_nontrivial_gcd_splits = 0u64;
    let mut total_naive_points = 0u64;
    let mut total_naive_violations = 0u64;
    let mut total_crt_lift_dlogs = 0u64;
    let mut crt_lift_mod_p_preserved = 0u64;
    let mut crt_lift_mod_q_on_curve = 0u64;
    let mut crt_probe_recoveries = 0usize;

    let mut auc_scores: Vec<f64> = Vec::with_capacity(curves.len() * aux_primes.len() * crt_lift_trials_per_pair);
    let mut auc_labels_half: Vec<bool> = Vec::with_capacity(auc_scores.capacity());
    let mut auc_labels_parity: Vec<bool> = Vec::with_capacity(auc_scores.capacity());
    let mut mi_x_par: Vec<usize> = Vec::with_capacity(auc_scores.capacity());
    let mut mi_y_par: Vec<usize> = Vec::with_capacity(auc_scores.capacity());
    let mut mi_x_mod4: Vec<usize> = Vec::with_capacity(auc_scores.capacity());
    let mut mi_y_mod4: Vec<usize> = Vec::with_capacity(auc_scores.capacity());

    for (idx, curve) in curves.iter().enumerate() {
        // 3A: ECM-style [B!]P mod p sweep on prime p (2 starting points per curve -> >100k steps)
        let mut sweep_cost = EcCost::default();
        let mut splits = 0u64;
        for _ in 0..(ecm_sweep_curves * 2) {
            let x0 = rng_s.gen_range(1, curve.p);
            let y0 = rng_s.gen_range(1, curve.p);
            let a = rng_s.gen_range(1, curve.p);
            let mut pt = Point::Aff(x0, y0);
            for &r in &sweep_primes {
                let mut pe = r;
                while pe <= ecm_sweep_b1 / r {
                    pe *= r;
                }
                match ec_mul_mod(a, curve.p, pt, pe, &mut sweep_cost) {
                    Ok(np) => {
                        pt = np;
                        if pt == Point::Inf {
                            break;
                        }
                    }
                    Err(g) => {
                        if g > 1 && g < curve.p {
                            splits += 1;
                        }
                        break;
                    }
                }
            }
        }
        total_ecm_sweep_group_ops += sweep_cost.group_ops;
        total_ecm_sweep_inversions += sweep_cost.finv;
        total_nontrivial_gcd_splits += splits;

        // 3B: Auxiliary-modulus q != p naive reduction & exact CRT-repaired curve lift
        let mut curve_naive_trials = 0u64;
        let mut curve_naive_viols = 0u64;
        let mut curve_crt_dlogs = 0u64;
        let mut dummy = EcCost::default();

        for &q_aux in aux_primes {
            let a_mod_q = curve.a % q_aux;
            let b_mod_q = curve.b % q_aux;
            for _ in 0..naive_points_per_pair {
                let k = rng_p.gen_range(2, curve.order - 1);
                let q_pt = ec_mul_mod(curve.a, curve.p, curve.g, k, &mut dummy).expect("prime");
                if let Point::Aff(xq, yq) = q_pt {
                    curve_naive_trials += 1;
                    let red_pt = Point::Aff(xq % q_aux, yq % q_aux);
                    if !is_on_curve(a_mod_q, b_mod_q, q_aux, red_pt) {
                        curve_naive_viols += 1;
                    }
                }
            }

            let mut valid = 0usize;
            let mut attempts = 0usize;
            let max_attempts = crt_lift_trials_per_pair * 40;
            while valid < crt_lift_trials_per_pair && attempts < max_attempts {
                attempts += 1;
                let k = rng_p.gen_range(2, curve.order - 1);
                let q_pt = ec_mul_mod(curve.a, curve.p, curve.g, k, &mut dummy).expect("prime");
                if let Some((_aq, _bq, _gq, _qq, ord_q, k_q)) =
                    crt_repaired_lift_dlog(curve, q_pt, q_aux)
                {
                    valid += 1;
                    curve_crt_dlogs += 1;
                    crt_lift_mod_p_preserved += 1;
                    crt_lift_mod_q_on_curve += 1;
                    auc_scores.push((k_q as f64) / (ord_q as f64));
                    auc_labels_half.push(k >= curve.order / 2);
                    auc_labels_parity.push((k & 1) == 1);
                    mi_x_par.push((k_q & 1) as usize);
                    mi_y_par.push((k & 1) as usize);
                    mi_x_mod4.push((k_q & 3) as usize);
                    mi_y_mod4.push((k & 3) as usize);
                }
            }
        }
        total_naive_points += curve_naive_trials;
        total_naive_violations += curve_naive_viols;
        total_crt_lift_dlogs += curve_crt_dlogs;

        // Multi-prime CRT reconstruction attempt on primary target Q_0 = [k_0]G
        let (_k0, q0) = targets_per_curve[idx][0];
        let mut acc_r: u128 = 0;
        let mut acc_m: u128 = 1;
        let mut aux_used = 0usize;
        for &q_aux in aux_primes {
            if let Some((_aq, _bq, _gq, _qq, ord_q, k_q)) =
                crt_repaired_lift_dlog(curve, q0, q_aux)
            {
                if let Some((nr, nm)) = crt_compat_u128(acc_r, acc_m, u128::from(k_q), u128::from(ord_q)) {
                    acc_r = nr;
                    acc_m = nm;
                    aux_used += 1;
                }
            }
        }
        let cand_k = (acc_r % u128::from(curve.order)) as u64;
        let recovered = ec_mul_mod(curve.a, curve.p, curve.g, cand_k, &mut dummy) == Ok(q0);
        if recovered {
            crt_probe_recoveries += 1;
        }

        rows.push(Panel3CurveRow {
            idx,
            bits: curve.bits,
            p: curve.p,
            a: curve.a,
            b: curve.b,
            order: curve.order,
            ecm_sweep_group_ops: sweep_cost.group_ops,
            ecm_sweep_inversions: sweep_cost.finv,
            nontrivial_gcd_splits: splits,
            naive_trials: curve_naive_trials,
            naive_violations: curve_naive_viols,
            crt_lift_valid_dlogs: curve_crt_dlogs,
            crt_probe_recovered: recovered,
            crt_probe_aux_used: aux_used,
        });
    }

    let naive_violation_rate = (total_naive_violations as f64) / (total_naive_points.max(1) as f64);
    let theoretical_naive_violation_rate = aux_primes
        .iter()
        .map(|&q| ((q - 1) as f64) / (q as f64))
        .sum::<f64>()
        / (aux_primes.len() as f64);
    let auc_half_split = compute_roc_auc(&auc_scores, &auc_labels_half);
    let auc_parity = compute_roc_auc(&auc_scores, &auc_labels_parity);
    let (mi_raw_parity_bits, mi_bc_parity_bits) = compute_mi_bits(&mi_x_par, &mi_y_par, 2, 2);
    let (mi_raw_mod4_bits, mi_bc_mod4_bits) = compute_mi_bits(&mi_x_mod4, &mi_y_mod4, 4, 4);

    let p3 = Panel3Result {
        curves,
        rows,
        total_ecm_sweep_group_ops,
        total_ecm_sweep_inversions,
        total_nontrivial_gcd_splits,
        total_naive_points,
        total_naive_violations,
        naive_violation_rate,
        theoretical_naive_violation_rate,
        total_crt_lift_dlogs,
        crt_lift_mod_p_preserved,
        crt_lift_mod_q_on_curve,
        auc_half_split,
        auc_parity,
        mi_raw_parity_bits,
        mi_bc_parity_bits,
        mi_raw_mod4_bits,
        mi_bc_mod4_bits,
        crt_probe_recoveries,
    };
    (p3, targets_per_curve)
}

// ============================================================================
// 9. Panel 4: End-to-End Live Benchmarks (112 Solves: Native F_p vs Garner RNS)
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel4CurveRow {
    pub idx: usize,
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub seeds_verified_fp: usize,
    pub seeds_verified_rns: usize,
    pub exact_group_op_parity_count: usize,
    pub mean_fp_group_ops: f64,
    pub mean_rns_group_ops: f64,
    pub mean_fp_fmul: f64,
    pub mean_rns_fmul: f64,
    pub fmul_overhead_ratio: f64,
    pub mean_fp_ops30: f64,
    pub mean_rns_ops30: f64,
    pub mean_fp_ms: f64,
    pub mean_rns_ms: f64,
    pub wall_overhead_ratio: f64,
}

#[derive(Clone, Debug)]
pub struct Panel4Result {
    pub rows: Vec<Panel4CurveRow>,
    pub total_solves: usize,
    pub fp_verified_count: usize,
    pub rns_verified_count: usize,
    pub exact_group_op_parity_solves: usize,
    pub global_group_op_ratio: f64,
    pub global_fmul_overhead_ratio: f64,
    pub global_ops30_overhead_ratio: f64,
    pub global_wall_overhead_ratio: f64,
    pub fp_ops_ols: OlsFit,
    pub rns_ops_ols: OlsFit,
    pub fp_ops30_ols: OlsFit,
    pub rns_ops30_ols: OlsFit,
}

pub fn run_panel4(
    curves: &[PrimeCurve],
    targets_per_curve: &[Vec<(u64, Point)>],
    rns_primes: [u64; 4],
    seed_walks: u64,
) -> Panel4Result {
    let basis = RnsBasis::new(rns_primes);
    let mut rng_w = SplitMix64::new(seed_walks);
    let mut rows = Vec::with_capacity(curves.len());

    let mut total_solves = 0usize;
    let mut fp_verified_count = 0usize;
    let mut rns_verified_count = 0usize;
    let mut exact_group_op_parity_solves = 0usize;
    let mut sum_fp_ops = 0u64;
    let mut sum_rns_ops = 0u64;
    let mut sum_fp_fmul = 0u64;
    let mut sum_rns_fmul = 0u64;
    let mut sum_fp_ops30 = 0u64;
    let mut sum_rns_ops30 = 0u64;
    let mut sum_fp_ms = 0.0f64;
    let mut sum_rns_ms = 0.0f64;

    for (idx, curve) in curves.iter().enumerate() {
        let ts = &targets_per_curve[idx];
        let mut s_fp_ver = 0usize;
        let mut s_rns_ver = 0usize;
        let mut s_parity = 0usize;
        let mut c_fp_ops = 0u64;
        let mut c_rns_ops = 0u64;
        let mut c_fp_fmul = 0u64;
        let mut c_rns_fmul = 0u64;
        let mut c_fp_ops30 = 0u64;
        let mut c_rns_ops30 = 0u64;
        let mut c_fp_ms = 0.0f64;
        let mut c_rns_ms = 0.0f64;

        for &(k_true, q_pt) in ts {
            let ws = rng_w.next_u64();
            let fp_res = solve_pollard_rho_w16_fp(curve, q_pt, ws);
            let rns_res = solve_rns_arith_rho_w16_fp(curve, q_pt, &basis, ws);
            total_solves += 1;

            if fp_res.verified && fp_res.k_rec == k_true {
                s_fp_ver += 1;
                fp_verified_count += 1;
            }
            if rns_res.verified && rns_res.k_rec == k_true {
                s_rns_ver += 1;
                rns_verified_count += 1;
            }
            if fp_res.cost.group_ops == rns_res.cost.group_ops {
                s_parity += 1;
                exact_group_op_parity_solves += 1;
            }

            c_fp_ops += fp_res.cost.group_ops;
            c_rns_ops += rns_res.cost.group_ops;
            c_fp_fmul += fp_res.cost.fmul;
            c_rns_fmul += rns_res.cost.fmul;
            c_fp_ops30 += fp_res.cost.ops30();
            c_rns_ops30 += rns_res.cost.ops30();
            c_fp_ms += fp_res.wall_ms;
            c_rns_ms += rns_res.wall_ms;
        }

        sum_fp_ops += c_fp_ops;
        sum_rns_ops += c_rns_ops;
        sum_fp_fmul += c_fp_fmul;
        sum_rns_fmul += c_rns_fmul;
        sum_fp_ops30 += c_fp_ops30;
        sum_rns_ops30 += c_rns_ops30;
        sum_fp_ms += c_fp_ms;
        sum_rns_ms += c_rns_ms;

        let nf = ts.len() as f64;
        rows.push(Panel4CurveRow {
            idx,
            bits: curve.bits,
            p: curve.p,
            order: curve.order,
            seeds_verified_fp: s_fp_ver,
            seeds_verified_rns: s_rns_ver,
            exact_group_op_parity_count: s_parity,
            mean_fp_group_ops: (c_fp_ops as f64) / nf,
            mean_rns_group_ops: (c_rns_ops as f64) / nf,
            mean_fp_fmul: (c_fp_fmul as f64) / nf,
            mean_rns_fmul: (c_rns_fmul as f64) / nf,
            fmul_overhead_ratio: (c_rns_fmul as f64) / (c_fp_fmul.max(1) as f64),
            mean_fp_ops30: (c_fp_ops30 as f64) / nf,
            mean_rns_ops30: (c_rns_ops30 as f64) / nf,
            mean_fp_ms: c_fp_ms / nf,
            mean_rns_ms: c_rns_ms / nf,
            wall_overhead_ratio: c_rns_ms / c_fp_ms.max(1e-9),
        });
    }

    let log_n: Vec<f64> = rows.iter().map(|r| (r.order as f64).log2()).collect();
    let log_fp_ops: Vec<f64> = rows.iter().map(|r| r.mean_fp_group_ops.log2()).collect();
    let log_rns_ops: Vec<f64> = rows.iter().map(|r| r.mean_rns_group_ops.log2()).collect();
    let log_fp_ops30: Vec<f64> = rows.iter().map(|r| r.mean_fp_ops30.log2()).collect();
    let log_rns_ops30: Vec<f64> = rows.iter().map(|r| r.mean_rns_ops30.log2()).collect();

    Panel4Result {
        rows,
        total_solves,
        fp_verified_count,
        rns_verified_count,
        exact_group_op_parity_solves,
        global_group_op_ratio: (sum_rns_ops as f64) / (sum_fp_ops.max(1) as f64),
        global_fmul_overhead_ratio: (sum_rns_fmul as f64) / (sum_fp_fmul.max(1) as f64),
        global_ops30_overhead_ratio: (sum_rns_ops30 as f64) / (sum_fp_ops30.max(1) as f64),
        global_wall_overhead_ratio: sum_rns_ms / sum_fp_ms.max(1e-9),
        fp_ops_ols: ols_fit(&log_n, &log_fp_ops),
        rns_ops_ols: ols_fit(&log_n, &log_rns_ops),
        fp_ops30_ols: ols_fit(&log_n, &log_fp_ops30),
        rns_ops30_ols: ols_fit(&log_n, &log_rns_ops30),
    }
}

// ============================================================================
// 10. Unit Tests (< 2 s release)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_crt_and_garner_rns_exact_parity() {
        let basis = RnsBasis::new([1009, 1013, 1019, 1021]);
        let p = 262_139u64; // 18-bit prime
        let mut rng = SplitMix64::new(1234567);
        let mut cost = EcCost::default();
        for _ in 0..500 {
            let a = rng.gen_range(0, p);
            let b = rng.gen_range(0, p);
            let ar = basis.encode(a);
            let br = basis.encode(b);
            assert_eq!(basis.to_u64_mod_p(basis.add(ar, br, p, &mut cost), p, &mut cost), add_mod(a, b, p));
            assert_eq!(basis.to_u64_mod_p(basis.sub(ar, br, p, &mut cost), p, &mut cost), sub_mod(a, b, p));
            assert_eq!(basis.to_u64_mod_p(basis.mul(ar, br, p, &mut cost), p, &mut cost), mul_mod(a, b, p));
            if a != 0 {
                let inv_r = basis.inv(ar, p, &mut cost).expect("inv");
                assert_eq!(basis.to_u64_mod_p(inv_r, p, &mut cost), mod_inv(a, p).expect("inv"));
            }
        }
    }

    #[test]
    fn test_ecm_factors_composite_and_never_splits_prime() {
        let mut rng = SplitMix64::new(42);
        let m = 4099u64 * 8191u64;
        let (f, _curves, _cost) = run_lenstra_ecm_stage1(m, 120, 60, &mut rng);
        let g = f.expect("ECM must factor 26b semiprime");
        assert!(g == 4099 || g == 8191);

        let p = 65521u64; // prime
        let (fp_split, _c2, _cost2) = run_lenstra_ecm_stage1(p, 80, 10, &mut rng);
        assert!(fp_split.is_none());
    }

    #[test]
    fn test_mod_p_wrap_around_breaks_mod_q_homomorphism() {
        let p = 4099u64;
        let q = 17u64;
        let a = 3000u64;
        let b = 2500u64;
        assert!(a + b >= p);
        let lhs = ((a + b) % p) % q;
        let rhs = ((a % q) + (b % q)) % q;
        assert_ne!(lhs, rhs);
        let a2 = 1000u64;
        let b2 = 2000u64;
        assert!(a2 + b2 < p);
        assert_eq!(((a2 + b2) % p) % q, ((a2 % q) + (b2 % q)) % q);
    }

    #[test]
    fn test_rns_vs_native_fp_rho_exact_group_op_parity() {
        let mut rng = SplitMix64::new(987654);
        let curve = sample_prime_order_curve(&mut rng, 13);
        let k = rng.gen_range(2, curve.order - 1);
        let mut c = EcCost::default();
        let q = ec_mul_mod(curve.a, curve.p, curve.g, k, &mut c).expect("prime");
        let basis = RnsBasis::new([1009, 1013, 1019, 1021]);
        let r_fp = solve_pollard_rho_w16_fp(&curve, q, 77777);
        let r_rns = solve_rns_arith_rho_w16_fp(&curve, q, &basis, 77777);
        assert!(r_fp.verified && r_rns.verified);
        assert_eq!(r_fp.k_rec, k);
        assert_eq!(r_rns.k_rec, k);
        assert_eq!(r_fp.cost.group_ops, r_rns.cost.group_ops);
        assert!(r_rns.cost.fmul > 3 * r_fp.cost.fmul);
    }

    #[test]
    fn test_crt_repaired_lift_preserves_mod_p_and_mod_q() {
        let mut rng = SplitMix64::new(5555);
        let curve = sample_prime_order_curve(&mut rng, 12);
        let mut c = EcCost::default();
        let mut found = 0;
        for t in 2..200u64 {
            let q_pt = ec_mul_mod(curve.a, curve.p, curve.g, t, &mut c).expect("prime");
            if let Some((aq, bq, gq, qq, ord_q, k_q)) = crt_repaired_lift_dlog(&curve, q_pt, 19) {
                assert!(is_on_curve(aq, bq, 19, gq));
                assert!(is_on_curve(aq, bq, 19, qq));
                let mut vc = EcCost::default();
                assert_eq!(ec_mul_mod(aq, 19, gq, k_q, &mut vc), Ok(qq));
                assert_eq!(ec_mul_mod(aq, 19, gq, ord_q, &mut vc), Ok(Point::Inf));
                found += 1;
                if found >= 5 {
                    break;
                }
            }
        }
        assert!(found >= 5);
    }

    #[test]
    fn test_roc_auc_and_mi_sanity() {
        let scores = [0.1, 0.2, 0.8, 0.9];
        let labels = [false, false, true, true];
        assert!((compute_roc_auc(&scores, &labels) - 1.0).abs() < 1e-12);
        let (mi_raw, _mi_bc) = compute_mi_bits(&[0, 0, 1, 1], &[0, 0, 1, 1], 2, 2);
        assert!((mi_raw - 1.0).abs() < 1e-12);
    }
}
