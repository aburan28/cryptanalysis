#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::fmt::Write as _;
use std::time::Instant;

// ============================================================================
// 1. Deterministic PRNG (SplitMix64)
// ============================================================================

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    #[inline]
    pub fn gen_range(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 0);
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }

    #[inline]
    pub fn gen_nonzero(&mut self, n: u64) -> u64 {
        1 + self.gen_range(n - 1)
    }
}

#[inline]
pub fn mix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9e37_79b9_7f4a_7c15);
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

// ============================================================================
// 2. Exact u64 Modular Arithmetic, Primality & Factorization
// ============================================================================

#[inline]
pub fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    let s = (a as u128) + (b as u128);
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

#[inline]
pub fn inv_mod(a: u64, m: u64) -> Option<u64> {
    if a == 0 || m <= 1 {
        return None;
    }
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (m as i128, (a % m) as i128);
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

#[inline]
pub fn legendre_symbol(a: u64, p: u64) -> i8 {
    let x = a % p;
    if x == 0 {
        return 0;
    }
    let r = pow_mod(x, (p - 1) >> 1, p);
    if r == 1 {
        1
    } else {
        -1
    }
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
    'outer: for &a in &SMALL {
        if a >= n {
            continue;
        }
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mul_mod(x, x, n);
            if x == n - 1 {
                continue 'outer;
            }
        }
        return false;
    }
    true
}

pub fn factor_u64(mut n: u64) -> Vec<(u64, u32)> {
    let mut out = Vec::new();
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            let mut e = 0u32;
            while n.is_multiple_of(d) {
                n /= d;
                e += 1;
            }
            out.push((d, e));
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if n > 1 {
        out.push((n, 1));
    }
    out
}

pub fn all_divisors(n: u64) -> Vec<u64> {
    let fac = factor_u64(n);
    let mut divs = vec![1u64];
    for (p, e) in fac {
        let cur_len = divs.len();
        let mut pk = 1u64;
        for _ in 0..e {
            pk *= p;
            for i in 0..cur_len {
                divs.push(divs[i] * pk);
            }
        }
    }
    divs.sort_unstable();
    divs
}

pub fn primitive_root(p: u64) -> u64 {
    let phi = p - 1;
    let primes: Vec<u64> = factor_u64(phi).into_iter().map(|(q, _)| q).collect();
    for g in 2..p {
        if primes.iter().all(|&q| pow_mod(g, phi / q, p) != 1) {
            return g;
        }
    }
    unreachable!("prime must have a primitive root")
}

pub fn random_prime_bits(bits: u32, rng: &mut SplitMix64) -> u64 {
    let lo = 1u64 << (bits - 1);
    let span = 1u64 << (bits - 1);
    loop {
        let cand = (lo + rng.gen_range(span)) | 1;
        if is_prime_u64(cand) {
            return cand;
        }
    }
}

pub fn random_safe_prime_bits(bits: u32, rng: &mut SplitMix64) -> (u64, u64) {
    let lo_r = 1u64 << (bits - 2);
    let span_r = 1u64 << (bits - 2);
    loop {
        let r = (lo_r + rng.gen_range(span_r)) | 1;
        let p = 2 * r + 1;
        if is_prime_u64(r) && is_prime_u64(p) {
            return (p, r);
        }
    }
}

pub fn isqrt_u64(n: u64) -> u64 {
    let mut x = (n as f64).sqrt() as u64;
    while (x + 1).saturating_mul(x + 1) <= n {
        x += 1;
    }
    while x.saturating_mul(x) > n {
        x -= 1;
    }
    x
}

pub fn first_primes(count: usize) -> Vec<u64> {
    let mut res = Vec::with_capacity(count);
    let mut cand = 2u64;
    while res.len() < count {
        if is_prime_u64(cand) {
            res.push(cand);
        }
        cand += if cand == 2 { 1 } else { 2 };
    }
    res
}

// ============================================================================
// 3. Exact Prime-Order Elliptic Curve E(F_p): y^2 = x^3 + a x + b
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub g: Point,
}

impl Curve {
    #[inline]
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => {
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
    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (p, Point::Inf) => p,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    // Point doubling
                    let x1_sq = mul_mod(x1, x1, self.p);
                    let num = add_mod(mul_mod(3, x1_sq, self.p), self.a, self.p);
                    let den = add_mod(y1, y1, self.p);
                    let inv = match inv_mod(den, self.p) {
                        Some(v) => v,
                        None => return Point::Inf,
                    };
                    let lam = mul_mod(num, inv, self.p);
                    let x3 = sub_mod(mul_mod(lam, lam, self.p), add_mod(x1, x1, self.p), self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    Point::Aff(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, self.p);
                    let den = sub_mod(x2, x1, self.p);
                    let inv = inv_mod(den, self.p).expect("distinct x mod prime p");
                    let lam = mul_mod(num, inv, self.p);
                    let x3 = sub_mod(mul_mod(lam, lam, self.p), add_mod(x1, x2, self.p), self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    Point::Aff(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut base: Point, mut k: u64) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn scalar_mul_counted(&self, mut base: Point, mut k: u64) -> (Point, u64) {
        let mut acc = Point::Inf;
        let mut ops = 0u64;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
                ops += 1;
            }
            if k > 1 {
                base = self.add(base, base);
                ops += 1;
            }
            k >>= 1;
        }
        (acc, ops)
    }

    #[inline]
    pub fn pack_point(pt: Point) -> u64 {
        match pt {
            Point::Inf => u64::MAX,
            Point::Aff(x, y) => (x << 32) | y,
        }
    }
}

/// Tonelli-Shanks square root mod odd prime p.
pub fn sqrt_mod_prime(a: u64, p: u64) -> Option<u64> {
    let n = a % p;
    if n == 0 {
        return Some(0);
    }
    if legendre_symbol(n, p) != 1 {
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
    while legendre_symbol(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(n, q, p);
    let mut r = pow_mod(n, (q + 1) >> 1, p);
    loop {
        if t == 1 {
            return Some(r);
        }
        let mut i = 1u32;
        let mut t2i = mul_mod(t, t, p);
        while t2i != 1 {
            t2i = mul_mod(t2i, t2i, p);
            i += 1;
        }
        let b = pow_mod(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_mod(b, b, p);
        t = mul_mod(t, c, p);
        r = mul_mod(r, b, p);
    }
}

/// Exact fast prime-order detection in the Hasse interval via BSGS on a random point.
/// For p >= 200, if [m]P == Inf for prime m in [p+1-2*sqrt(p), p+1+2*sqrt(p)] and P != Inf,
/// then ord(P) = m and 2*m > p+1+2*sqrt(p), so #E(F_p) == m is mathematically guaranteed.
fn find_prime_order_hasse(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<(u64, Point)> {
    // Non-singular check: 4a^3 + 27b^2 != 0 mod p
    let a3 = mul_mod(mul_mod(a, a, p), a, p);
    let b2 = mul_mod(b, b, p);
    let disc = add_mod(mul_mod(4, a3, p), mul_mod(27, b2, p), p);
    if disc == 0 {
        return None;
    }
    let tmp_curve = Curve {
        p,
        a,
        b,
        n: 0,
        g: Point::Inf,
    };
    // Find a random affine point with y != 0
    let mut pt = Point::Inf;
    for _ in 0..32 {
        let x = rng.gen_range(p);
        let rhs = add_mod(
            add_mod(mul_mod(mul_mod(x, x, p), x, p), mul_mod(a, x, p), p),
            b,
            p,
        );
        if rhs != 0 {
            if let Some(y) = sqrt_mod_prime(rhs, p) {
                pt = Point::Aff(x, y);
                break;
            }
        }
    }
    if pt == Point::Inf {
        return None;
    }

    let two_sqrt = 2 * isqrt_u64(p) + 2;
    let lo = (p + 1).saturating_sub(two_sqrt);
    let hi = p + 1 + two_sqrt;
    let width = hi - lo + 1;
    let step = isqrt_u64(width) + 1;

    // Baby steps: [j]pt for j in 0..step
    let mut baby: HashMap<Point, u64> = HashMap::with_capacity(step as usize + 2);
    let mut cur = Point::Inf;
    for j in 0..step {
        baby.entry(cur).or_insert(j);
        cur = tmp_curve.add(cur, pt);
    }
    let giant_step = tmp_curve.neg(cur); // -[step]pt
    let mut gamma = tmp_curve.scalar_mul(pt, lo);
    for i in 0..=step {
        if let Some(&j) = baby.get(&gamma) {
            // [lo + i*step]pt == [j]pt? Wait: gamma = [lo]pt - [i*step]pt!
            // If gamma == [j]pt then [lo - i*step - j]pt == Inf; let's instead step +[step]pt!
            let _ = (i, j);
            break;
        }
        gamma = tmp_curve.add(gamma, giant_step);
    }

    // Cleaner exact positive giant step: gamma = [lo + i*step]pt, match against [-j]pt!
    let mut baby_neg: HashMap<Point, u64> = HashMap::with_capacity(step as usize + 2);
    let neg_pt = tmp_curve.neg(pt);
    let mut cur_n = Point::Inf;
    for j in 0..step {
        baby_neg.entry(cur_n).or_insert(j);
        cur_n = tmp_curve.add(cur_n, neg_pt);
    }
    let pos_step = tmp_curve.scalar_mul(pt, step);
    let mut cur_g = tmp_curve.scalar_mul(pt, lo);
    for i in 0..=step {
        if let Some(&j) = baby_neg.get(&cur_g) {
            let m = lo + i * step + j;
            if m >= lo && m <= hi && m != p && is_prime_u64(m) {
                // Double-check exact [m]pt == Inf
                if tmp_curve.scalar_mul(pt, m) == Point::Inf {
                    return Some((m, pt));
                }
            }
        }
        cur_g = tmp_curve.add(cur_g, pos_step);
    }
    None
}

pub fn generate_cold_prime_curve(bits: u32, rng: &mut SplitMix64) -> Curve {
    loop {
        let p = random_prime_bits(bits, rng);
        for _ in 0..48 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            // Reject j=0 (a=0) and j=1728 (b=0) already ensured; also ensure n has exact bit-length `bits`
            if let Some((n, g)) = find_prime_order_hasse(p, a, b, rng) {
                if n != p && (64 - n.leading_zeros()) == bits {
                    let c = Curve { p, a, b, n, g };
                    debug_assert!(c.is_on_curve(g));
                    debug_assert_eq!(c.scalar_mul(g, n), Point::Inf);
                    return c;
                }
            }
        }
    }
}

/// Generate a prime-order curve E(F_p) whose order N satisfies d | (N - 1) with d close to N^(1/3).
pub fn generate_cheon_curve(bits: u32, rng: &mut SplitMix64) -> (Curve, u64) {
    loop {
        let c = generate_cold_prime_curve(bits, rng);
        let target_d = (c.n as f64).cbrt();
        let lo_d = (0.60 * target_d).max(4.0) as u64;
        let hi_d = (1.65 * target_d) as u64;
        let divs = all_divisors(c.n - 1);
        let mut best_d = 0u64;
        let mut best_err = f64::INFINITY;
        for d in divs {
            if d >= lo_d && d <= hi_d {
                let err = ((d as f64) - target_d).abs();
                if err < best_err {
                    best_err = err;
                    best_d = d;
                }
            }
        }
        if best_d > 0 {
            return (c, best_d);
        }
    }
}

// ============================================================================
// 4. Exact Cycle-Walking Feistel Shoup GGM Oracle
// ============================================================================

#[derive(Clone, Debug)]
pub struct ShoupOracle {
    pub n: u64,
    secret_k: u64,
    half_bits: u32,
    half_mask: u64,
    round_keys: [u64; 6],
    pub queries: u64,
}

impl ShoupOracle {
    pub fn new(n: u64, secret_k: u64, seed: u64) -> Self {
        let bits = 64 - (n - 1).leading_zeros();
        let half_bits = bits.div_ceil(2).max(2);
        let half_mask = (1u64 << half_bits) - 1;
        let mut rng = SplitMix64::new(seed);
        let mut round_keys = [0u64; 6];
        for rk in &mut round_keys {
            *rk = rng.next_u64();
        }
        Self {
            n,
            secret_k: secret_k % n,
            half_bits,
            half_mask,
            round_keys,
            queries: 0,
        }
    }

    #[inline]
    pub fn sigma(&self, mut x: u64) -> u64 {
        debug_assert!(x < self.n);
        loop {
            let mut l = (x >> self.half_bits) & self.half_mask;
            let mut r = x & self.half_mask;
            for &rk in &self.round_keys {
                let f = mix64(r ^ rk) & self.half_mask;
                let next_l = r;
                let next_r = l ^ f;
                l = next_l;
                r = next_r;
            }
            x = (l << self.half_bits) | r;
            if x < self.n {
                return x;
            }
        }
    }

    #[inline]
    pub fn query_linear(&mut self, a: u64, b: u64) -> u64 {
        self.queries += 1;
        let val = add_mod(a % self.n, mul_mod(b % self.n, self.secret_k, self.n), self.n);
        self.sigma(val)
    }
}

// ============================================================================
// 5. Statistics Helpers (OLS, Clopper-Pearson/Wilson CI, Z-scores)
// ============================================================================

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
}

pub fn ols_log2(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert!(n >= 3 && n == ys.len());
    let lx: Vec<f64> = xs.iter().map(|v| v.log2()).collect();
    let ly: Vec<f64> = ys.iter().map(|v| v.log2()).collect();
    let mx = lx.iter().sum::<f64>() / (n as f64);
    let my = ly.iter().sum::<f64>() / (n as f64);
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for i in 0..n {
        let dx = lx[i] - mx;
        let dy = ly[i] - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for i in 0..n {
        let resid = ly[i] - (intercept + slope * lx[i]);
        sse += resid * resid;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let df = (n - 2) as f64;
    let se = (sse / df / sxx).sqrt();
    // t_{0.975, df} approximation (accurate for df >= 3)
    let t_crit = match n - 2 {
        1 => 12.706,
        2 => 4.303,
        3 => 3.182,
        4 => 2.776,
        5 => 2.571,
        6 => 2.447,
        7 => 2.365,
        8 => 2.306,
        9 => 2.262,
        10 => 2.228,
        d if d <= 15 => 2.160,
        d if d <= 25 => 2.086,
        d if d <= 50 => 2.021,
        _ => 1.965,
    };
    OlsFit {
        slope,
        intercept,
        r2,
        ci95_lo: slope - t_crit * se,
        ci95_hi: slope + t_crit * se,
    }
}

pub fn wilson_ci95_lo(wins: u64, trials: u64) -> f64 {
    let n = trials as f64;
    let p = (wins as f64) / n;
    let z = 1.959_963_984_540_054;
    let z2 = z * z;
    let denom = 1.0 + z2 / n;
    let center = p + z2 / (2.0 * n);
    let half = z * ((p * (1.0 - p) + z2 / (4.0 * n)) / n).sqrt();
    ((center - half) / denom).max(0.0)
}

pub fn z_excess_above_bound(wins: u64, trials: u64, bound: f64) -> f64 {
    if bound >= 1.0 {
        return 0.0;
    }
    let p_emp = (wins as f64) / (trials as f64);
    if p_emp <= bound {
        return 0.0;
    }
    let se = (bound * (1.0 - bound) / (trials as f64)).sqrt();
    if se <= 0.0 {
        return 0.0;
    }
    (p_emp - bound) / se
}

pub fn z_vs_prob(wins: u64, trials: u64, p0: f64) -> f64 {
    if p0 <= 0.0 || p0 >= 1.0 {
        return 0.0;
    }
    let p_emp = (wins as f64) / (trials as f64);
    let se = (p0 * (1.0 - p0) / (trials as f64)).sqrt();
    (p_emp - p0) / se
}

pub fn mean_and_std(xs: &[f64]) -> (f64, f64) {
    let n = xs.len() as f64;
    let m = xs.iter().sum::<f64>() / n;
    let var = xs.iter().map(|&x| (x - m) * (x - m)).sum::<f64>() / (n - 1.0).max(1.0);
    (m, var.sqrt())
}

// ============================================================================
// 6. Panel 1: Shoup Oracle Calibration + Positive Controls + Parity
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel1ARow {
    pub bits: u32,
    pub n: u64,
    pub c: f64,
    pub q: u64,
    pub trials: u64,
    pub wins: u64,
    pub verified_wins: u64,
    pub p_emp: f64,
    pub p_bday: f64,
    pub shoup_bound: f64,
    pub z_vs_bday: f64,
    pub z_excess_shoup: f64,
    pub wilson95_lo: f64,
}

pub fn run_panel1a(
    prime_bits: &[u32],
    c_grid: &[f64],
    trials_per_point: u64,
    seed: u64,
) -> Vec<Panel1ARow> {
    let mut rng = SplitMix64::new(seed);
    let mut rows = Vec::new();
    let mut seen: HashMap<u64, (u64, u64)> = HashMap::new();

    for &bits in prime_bits {
        let n = random_prime_bits(bits, &mut rng);
        let sqrt_n = (n as f64).sqrt();
        for &c in c_grid {
            let q = (c * sqrt_n).floor().max(2.0) as u64;
            let mut wins = 0u64;
            let mut verified = 0u64;

            for _ in 0..trials_per_point {
                let k = rng.gen_nonzero(n);
                let oracle_seed = rng.next_u64();
                let mut oracle = ShoupOracle::new(n, k, oracle_seed);
                seen.clear();
                seen.reserve(q as usize);

                for i in 0..q {
                    let a = rng.gen_range(n);
                    let b = (i + 1) % n;
                    let h = oracle.query_linear(a, b);
                    if let Some(&(a0, b0)) = seen.get(&h) {
                        let num = sub_mod(a0, a, n);
                        let den = sub_mod(b, b0, n);
                        if den != 0 {
                            let k_rec = mul_mod(num, inv_mod(den, n).unwrap(), n);
                            wins += 1;
                            if k_rec == k {
                                verified += 1;
                            }
                            break;
                        }
                    } else {
                        seen.insert(h, (a, b));
                    }
                }
            }

            let pairs_over_n = (q as f64) * ((q - 1) as f64) / (2.0 * (n as f64));
            let shoup_bound = pairs_over_n.min(1.0);
            let p_bday = 1.0 - (-pairs_over_n).exp();
            let p_emp = (wins as f64) / (trials_per_point as f64);
            let z_vs_bday = z_vs_prob(wins, trials_per_point, p_bday);
            let z_excess_shoup = z_excess_above_bound(wins, trials_per_point, shoup_bound);
            let wilson95_lo = wilson_ci95_lo(wins, trials_per_point);

            rows.push(Panel1ARow {
                bits,
                n,
                c,
                q,
                trials: trials_per_point,
                wins,
                verified_wins: verified,
                p_emp,
                p_bday,
                shoup_bound,
                z_vs_bday,
                z_excess_shoup,
                wilson95_lo,
            });
        }
    }
    rows
}

#[derive(Clone, Debug)]
pub struct AdditiveRow {
    pub bits: u32,
    pub p: u64,
    pub trials: u64,
    pub verified: u64,
    pub queries: u64,
    pub shatter_vs_q2: f64,
}

pub fn run_additive_control(bits_list: &[u32], trials_per_bit: u64, seed: u64) -> Vec<AdditiveRow> {
    let mut rng = SplitMix64::new(seed);
    let mut rows = Vec::new();
    for &bits in bits_list {
        let p = random_prime_bits(bits, &mut rng);
        let mut verified = 0u64;
        for _ in 0..trials_per_bit {
            let g = rng.gen_nonzero(p);
            let k = rng.gen_nonzero(p);
            let q_val = mul_mod(k, g, p);
            // Non-generic 1-query recovery in (F_p, +)
            let k_rec = mul_mod(q_val, inv_mod(g, p).unwrap(), p);
            if k_rec == k && mul_mod(k_rec, g, p) == q_val {
                verified += 1;
            }
        }
        rows.push(AdditiveRow {
            bits,
            p,
            trials: trials_per_bit,
            verified,
            queries: 1,
            shatter_vs_q2: p as f64,
        });
    }
    rows
}

/// Gaussian elimination over F_r to solve A x = rhs (mod r).
fn solve_linear_system_mod(mut mat: Vec<Vec<u64>>, r: u64) -> Option<Vec<u64>> {
    let rows = mat.len();
    let cols = mat[0].len() - 1;
    let mut piv_row = 0usize;
    for col in 0..cols {
        let mut found = None;
        for (i, row) in mat.iter().enumerate().take(rows).skip(piv_row) {
            if row[col] != 0 {
                found = Some(i);
                break;
            }
        }
        let f = found?;
        mat.swap(piv_row, f);
        let inv_p = inv_mod(mat[piv_row][col], r)?;
        for val in mat[piv_row].iter_mut().skip(col) {
            *val = mul_mod(*val, inv_p, r);
        }
        for i in 0..rows {
            if i == piv_row {
                continue;
            }
            let factor = mat[i][col];
            if factor != 0 {
                let piv_copy: Vec<u64> = mat[piv_row][col..=cols].to_vec();
                for (j, &pv) in piv_copy.iter().enumerate() {
                    let sub = mul_mod(factor, pv, r);
                    mat[i][col + j] = sub_mod(mat[i][col + j], sub, r);
                }
            }
        }
        piv_row += 1;
    }
    let mut x = vec![0u64; cols];
    for i in 0..cols {
        x[i] = mat[i][cols];
    }
    Some(x)
}

fn try_smooth_factor(mut val: u64, fb: &[u64]) -> Option<Vec<u64>> {
    if val == 0 {
        return None;
    }
    let mut exps = vec![0u64; fb.len()];
    for (idx, &pr) in fb.iter().enumerate() {
        while val.is_multiple_of(pr) {
            val /= pr;
            exps[idx] += 1;
        }
        if val == 1 {
            return Some(exps);
        }
    }
    if val == 1 {
        Some(exps)
    } else {
        None
    }
}

#[derive(Clone, Debug)]
pub struct FpStarIcRow {
    pub bits: u32,
    pub p: u64,
    pub r: u64,
    pub fb_size: usize,
    pub trials: u64,
    pub verified: u64,
    pub mean_queries: f64,
    pub mean_q_over_sqrt_r: f64,
    pub shoup_bound_at_mean_q: f64,
    pub shatter_factor: f64,
}

pub fn run_fp_star_ic_control(
    bits_list: &[u32],
    targets_per_bit: u64,
    seed: u64,
) -> Vec<FpStarIcRow> {
    let mut rng = SplitMix64::new(seed);
    let mut rows = Vec::new();

    for &bits in bits_list {
        let (p, r) = random_safe_prime_bits(bits, &mut rng);
        // Generator g of the prime-order-r quadratic residue subgroup of F_p^*
        let mut g = 0u64;
        for cand in 2..p {
            let sq = mul_mod(cand, cand, p);
            if sq != 1 && pow_mod(sq, r, p) == 1 {
                g = sq;
                break;
            }
        }
        let fb_size: usize = match bits {
            16 => 18,
            18 => 24,
            20 => 32,
            22 => 42,
            _ => 54,
        };
        let fb = first_primes(fb_size);
        let mut verified = 0u64;
        let mut total_queries = 0u64;

        for _ in 0..targets_per_bit {
            let k_true = rng.gen_nonzero(r);
            let q_val = pow_mod(g, k_true, p);
            let mut queries = 0u64;
            let mut mat: Vec<Vec<u64>> = Vec::with_capacity(fb_size + 12);

            let fb_logs = loop {
                while mat.len() < fb_size + 6 {
                    let e = rng.gen_nonzero(r);
                    let y = pow_mod(g, e, p);
                    queries += 1;
                    if let Some(exps) = try_smooth_factor(y, &fb) {
                        let mut row = Vec::with_capacity(fb_size + 1);
                        for v in exps {
                            row.push(v % r);
                        }
                        row.push(e % r);
                        mat.push(row);
                    }
                }
                if let Some(sol) = solve_linear_system_mod(mat.clone(), r) {
                    break sol;
                }
                // Collect 4 more relations if rank-deficient
                for _ in 0..4 {
                    loop {
                        let e = rng.gen_nonzero(r);
                        let y = pow_mod(g, e, p);
                        queries += 1;
                        if let Some(exps) = try_smooth_factor(y, &fb) {
                            let mut row = Vec::with_capacity(fb_size + 1);
                            for v in exps {
                                row.push(v % r);
                            }
                            row.push(e % r);
                            mat.push(row);
                            break;
                        }
                    }
                }
            };

            // Individual logarithm descent
            let k_rec = loop {
                let s = rng.gen_nonzero(r);
                let y = mul_mod(q_val, pow_mod(g, s, p), p);
                queries += 1;
                if let Some(exps) = try_smooth_factor(y, &fb) {
                    let mut sum = 0u64;
                    for (idx, &c) in exps.iter().enumerate() {
                        if c > 0 {
                            sum = add_mod(sum, mul_mod(c % r, fb_logs[idx], r), r);
                        }
                    }
                    break sub_mod(sum, s, r);
                }
            };

            total_queries += queries;
            if k_rec == k_true && pow_mod(g, k_rec, p) == q_val {
                verified += 1;
            }
        }

        let mean_q = (total_queries as f64) / (targets_per_bit as f64);
        let sqrt_r = (r as f64).sqrt();
        let shoup_b = (mean_q * (mean_q - 1.0) / (2.0 * (r as f64))).min(1.0);
        rows.push(FpStarIcRow {
            bits,
            p,
            r,
            fb_size,
            trials: targets_per_bit,
            verified,
            mean_queries: mean_q,
            mean_q_over_sqrt_r: mean_q / sqrt_r,
            shoup_bound_at_mean_q: shoup_b,
            shatter_factor: 1.0 / shoup_b,
        });
    }
    rows
}

#[derive(Clone, Debug)]
pub struct CheonRow {
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub d: u64,
    pub m: u64,
    pub targets: u64,
    pub verified: u64,
    pub mean_q_cheon: f64,
    pub mean_ec_adds: f64,
    pub shoup_bound_at_q: f64,
    pub shatter_factor: f64,
}

pub fn solve_cheon_dlog(curve: &Curve, q_pt: Point, q_d_pt: Point, d: u64, zeta: u64) -> (u64, u64, u64) {
    let n = curve.n;
    let m = (n - 1) / d;
    let mut queries = 0u64;
    let mut ec_adds = 0u64;

    // Phase 1: Recover t mod m from Q_d = [k^d]G where k = zeta^t, k^d = g_h^t
    let g_h = pow_mod(zeta, d, n);
    let s1 = isqrt_u64(m) + 1;
    let mut baby1: HashMap<Point, u64> = HashMap::with_capacity(s1 as usize + 2);
    let mut pow_u = 1u64;
    for u in 0..s1 {
        let (pt, ops) = curve.scalar_mul_counted(curve.g, pow_u);
        ec_adds += ops;
        queries += 1;
        baby1.entry(pt).or_insert(u);
        pow_u = mul_mod(pow_u, g_h, n);
    }
    let g_h_inv = inv_mod(g_h, n).unwrap();
    let step1 = pow_mod(g_h_inv, s1, n);
    let mut cur_s = 1u64;
    let mut t_mod_m = 0u64;
    let mut found1 = false;
    for v in 0..=s1 {
        let (pt, ops) = curve.scalar_mul_counted(q_d_pt, cur_s);
        ec_adds += ops;
        queries += 1;
        if let Some(&u) = baby1.get(&pt) {
            t_mod_m = (u + v * s1) % m;
            found1 = true;
            break;
        }
        cur_s = mul_mod(cur_s, step1, n);
    }
    assert!(found1, "Cheon Phase 1 must find t mod m");

    // Phase 2: Recover w in [0, d-1] where k = k0 * omega^w (mod n)
    let k0 = pow_mod(zeta, t_mod_m, n);
    let omega = pow_mod(zeta, m, n);
    let s2 = isqrt_u64(d) + 1;
    let mut baby2: HashMap<Point, u64> = HashMap::with_capacity(s2 as usize + 2);
    let mut cur_k = k0;
    for u2 in 0..s2 {
        let (pt, ops) = curve.scalar_mul_counted(curve.g, cur_k);
        ec_adds += ops;
        queries += 1;
        baby2.entry(pt).or_insert(u2);
        cur_k = mul_mod(cur_k, omega, n);
    }
    let omega_inv = inv_mod(omega, n).unwrap();
    let step2 = pow_mod(omega_inv, s2, n);
    let mut cur_w = 1u64;
    let mut w_rec = 0u64;
    let mut found2 = false;
    for v2 in 0..=s2 {
        let (pt, ops) = curve.scalar_mul_counted(q_pt, cur_w);
        ec_adds += ops;
        queries += 1;
        if let Some(&u2) = baby2.get(&pt) {
            w_rec = (u2 + v2 * s2) % d;
            found2 = true;
            break;
        }
        cur_w = mul_mod(cur_w, step2, n);
    }
    assert!(found2, "Cheon Phase 2 must find w mod d");
    let k_rec = mul_mod(k0, pow_mod(omega, w_rec, n), n);
    (k_rec, queries, ec_adds)
}

pub fn run_cheon_control(
    bits_list: &[u32],
    curves_per_bit: usize,
    targets_per_curve: u64,
    curve_seed: u64,
    target_seed: u64,
) -> Vec<CheonRow> {
    let mut crng = SplitMix64::new(curve_seed);
    let mut trng = SplitMix64::new(target_seed);
    let mut rows = Vec::new();

    for &bits in bits_list {
        for _ in 0..curves_per_bit {
            let (curve, d) = generate_cheon_curve(bits, &mut crng);
            let zeta = primitive_root(curve.n);
            let mut verified = 0u64;
            let mut sum_q = 0u64;
            let mut sum_adds = 0u64;

            for _ in 0..targets_per_curve {
                let k = trng.gen_nonzero(curve.n);
                let q_pt = curve.scalar_mul(curve.g, k);
                let kd = pow_mod(k, d, curve.n);
                let q_d_pt = curve.scalar_mul(curve.g, kd);
                let (k_rec, q_cheon, ec_adds) = solve_cheon_dlog(&curve, q_pt, q_d_pt, d, zeta);
                sum_q += q_cheon;
                sum_adds += ec_adds;
                if k_rec == k && curve.scalar_mul(curve.g, k_rec) == q_pt {
                    verified += 1;
                }
            }
            let mean_q = (sum_q as f64) / (targets_per_curve as f64);
            let mean_adds = (sum_adds as f64) / (targets_per_curve as f64);
            let shoup_b = (mean_q * (mean_q - 1.0) / (2.0 * (curve.n as f64))).min(1.0);
            rows.push(CheonRow {
                bits,
                p: curve.p,
                n: curve.n,
                d,
                m: (curve.n - 1) / d,
                targets: targets_per_curve,
                verified,
                mean_q_cheon: mean_q,
                mean_ec_adds: mean_adds,
                shoup_bound_at_q: shoup_b,
                shatter_factor: 1.0 / shoup_b,
            });
        }
    }
    rows
}

#[derive(Clone, Debug)]
pub struct ParityRow {
    pub bits: u32,
    pub rho_trials_each: u64,
    pub rho_verified_real: u64,
    pub rho_verified_shoup: u64,
    pub rho_mean_real: f64,
    pub rho_mean_shoup: f64,
    pub rho_ratio: f64,
    pub rho_z: f64,
    pub bsgs_trials_each: u64,
    pub bsgs_verified_real: u64,
    pub bsgs_verified_shoup: u64,
    pub bsgs_mean_real: f64,
    pub bsgs_mean_shoup: f64,
    pub bsgs_ratio: f64,
    pub bsgs_z: f64,
}

fn solve_rho_plain_ec(curve: &Curve, q_pt: Point, walk_width: usize, seed: u64) -> (u64, u64) {
    let mut rng = SplitMix64::new(seed);
    let n = curve.n;
    let mut steps = Vec::with_capacity(walk_width);
    for _ in 0..walk_width {
        let u = rng.gen_nonzero(n);
        let v = rng.gen_nonzero(n);
        let s_pt = curve.add(curve.scalar_mul(curve.g, u), curve.scalar_mul(q_pt, v));
        steps.push((u, v, s_pt));
    }
    let mut table: HashMap<u64, (u64, u64)> = HashMap::new();
    let mut adds = 0u64;
    let mask = (walk_width - 1) as u64;
    loop {
        let mut a = rng.gen_nonzero(n);
        let mut b = rng.gen_nonzero(n);
        let mut cur = curve.add(curve.scalar_mul(curve.g, a), curve.scalar_mul(q_pt, b));
        loop {
            let h = Curve::pack_point(cur);
            if let Some(&(a0, b0)) = table.get(&h) {
                let den = sub_mod(b, b0, n);
                if den != 0 {
                    let num = sub_mod(a0, a, n);
                    let k_rec = mul_mod(num, inv_mod(den, n).unwrap(), n);
                    return (k_rec, adds);
                }
                break; // Trivial collision: restart fresh branch
            }
            table.insert(h, (a, b));
            let idx = (mix64(h) & mask) as usize;
            let (du, dv, s_pt) = steps[idx];
            cur = curve.add(cur, s_pt);
            a = add_mod(a, du, n);
            b = add_mod(b, dv, n);
            adds += 1;
        }
    }
}

fn solve_rho_plain_shoup(oracle: &mut ShoupOracle, walk_width: usize, seed: u64) -> (u64, u64) {
    let mut rng = SplitMix64::new(seed);
    let n = oracle.n;
    let mut steps = Vec::with_capacity(walk_width);
    for _ in 0..walk_width {
        let u = rng.gen_nonzero(n);
        let v = rng.gen_nonzero(n);
        steps.push((u, v));
    }
    let mut table: HashMap<u64, (u64, u64)> = HashMap::new();
    let mut adds = 0u64;
    let mask = (walk_width - 1) as u64;
    loop {
        let mut a = rng.gen_nonzero(n);
        let mut b = rng.gen_nonzero(n);
        let mut h = oracle.query_linear(a, b);
        loop {
            if let Some(&(a0, b0)) = table.get(&h) {
                let den = sub_mod(b, b0, n);
                if den != 0 {
                    let num = sub_mod(a0, a, n);
                    let k_rec = mul_mod(num, inv_mod(den, n).unwrap(), n);
                    return (k_rec, adds);
                }
                break;
            }
            table.insert(h, (a, b));
            let idx = (mix64(h) & mask) as usize;
            let (du, dv) = steps[idx];
            a = add_mod(a, du, n);
            b = add_mod(b, dv, n);
            h = oracle.query_linear(a, b);
            adds += 1;
        }
    }
}

fn solve_bsgs_ec(curve: &Curve, q_pt: Point) -> (u64, u64) {
    let n = curve.n;
    let m = isqrt_u64(n) + 1;
    let mut baby: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 2);
    let mut cur = Point::Inf;
    let mut ops = 0u64;
    for j in 0..m {
        baby.insert(cur, j);
        cur = curve.add(cur, curve.g);
        ops += 1;
    }
    let step = curve.neg(cur);
    let mut gamma = q_pt;
    for i in 0..=m {
        if let Some(&j) = baby.get(&gamma) {
            return ((i * m + j) % n, ops);
        }
        gamma = curve.add(gamma, step);
        ops += 1;
    }
    unreachable!("BSGS must solve prime-order ECDLP")
}

fn solve_bsgs_shoup(oracle: &mut ShoupOracle) -> (u64, u64) {
    let n = oracle.n;
    let m = isqrt_u64(n) + 1;
    let mut baby: HashMap<u64, u64> = HashMap::with_capacity(m as usize + 2);
    let mut ops = 0u64;
    for j in 0..m {
        let h = oracle.query_linear(j, 0);
        baby.insert(h, j);
        ops += 1;
    }
    for i in 0..=m {
        let shift = (n - ((i * m) % n)) % n;
        let h = oracle.query_linear(shift, 1);
        if let Some(&j) = baby.get(&h) {
            return ((i * m + j) % n, ops);
        }
        ops += 1;
    }
    unreachable!("Shoup BSGS must solve DLP")
}

pub fn run_parity_control(
    bits_list: &[u32],
    curves_per_bit: usize,
    rho_targets_per_curve: u64,
    bsgs_targets_per_curve: u64,
    walk_width: usize,
    curve_seed: u64,
    trial_seed: u64,
) -> Vec<ParityRow> {
    let mut crng = SplitMix64::new(curve_seed);
    let mut trng = SplitMix64::new(trial_seed);
    let mut rows = Vec::new();

    for &bits in bits_list {
        let mut rho_real_vals = Vec::new();
        let mut rho_shoup_vals = Vec::new();
        let mut bsgs_real_vals = Vec::new();
        let mut bsgs_shoup_vals = Vec::new();
        let mut rho_vr = 0u64;
        let mut rho_vs = 0u64;
        let mut bsgs_vr = 0u64;
        let mut bsgs_vs = 0u64;

        for _ in 0..curves_per_bit {
            let curve = generate_cold_prime_curve(bits, &mut crng);
            let sqrt_n = (curve.n as f64).sqrt();
            for _ in 0..rho_targets_per_curve {
                let k_shared = trng.gen_nonzero(curve.n);
                let q1 = curve.scalar_mul(curve.g, k_shared);
                let s1 = trng.next_u64();
                let (kr, adds_r) = solve_rho_plain_ec(&curve, q1, walk_width, s1);
                if kr == k_shared && curve.scalar_mul(curve.g, kr) == q1 {
                    rho_vr += 1;
                }
                rho_real_vals.push((adds_r as f64) / sqrt_n);

                let oseed = trng.next_u64();
                let s2 = trng.next_u64();
                let mut oracle = ShoupOracle::new(curve.n, k_shared, oseed);
                let (ks, adds_s) = solve_rho_plain_shoup(&mut oracle, walk_width, s2);
                if ks == k_shared {
                    rho_vs += 1;
                }
                rho_shoup_vals.push((adds_s as f64) / sqrt_n);
            }
            for _ in 0..bsgs_targets_per_curve {
                let k_shared = trng.gen_nonzero(curve.n);
                let q1 = curve.scalar_mul(curve.g, k_shared);
                let (kr, ops_r) = solve_bsgs_ec(&curve, q1);
                if kr == k_shared && curve.scalar_mul(curve.g, kr) == q1 {
                    bsgs_vr += 1;
                }
                bsgs_real_vals.push((ops_r as f64) / sqrt_n);

                let oseed = trng.next_u64();
                let mut oracle = ShoupOracle::new(curve.n, k_shared, oseed);
                let (ks, ops_s) = solve_bsgs_shoup(&mut oracle);
                if ks == k_shared {
                    bsgs_vs += 1;
                }
                bsgs_shoup_vals.push((ops_s as f64) / sqrt_n);
            }
        }

        let (rmr, rsr) = mean_and_std(&rho_real_vals);
        let (rms, rss) = mean_and_std(&rho_shoup_vals);
        let nr = rho_real_vals.len() as f64;
        let rho_se = ((rsr * rsr + rss * rss) / nr).sqrt();
        let rho_z = if rho_se > 0.0 { (rmr - rms) / rho_se } else { 0.0 };

        let (bmr, bsr) = mean_and_std(&bsgs_real_vals);
        let (bms, bss) = mean_and_std(&bsgs_shoup_vals);
        let nb = bsgs_real_vals.len() as f64;
        let bsgs_se = ((bsr * bsr + bss * bss) / nb).sqrt();
        let bsgs_z = if bsgs_se > 0.0 { (bmr - bms) / bsgs_se } else { 0.0 };

        rows.push(ParityRow {
            bits,
            rho_trials_each: rho_real_vals.len() as u64,
            rho_verified_real: rho_vr,
            rho_verified_shoup: rho_vs,
            rho_mean_real: rmr,
            rho_mean_shoup: rms,
            rho_ratio: rmr / rms,
            rho_z,
            bsgs_trials_each: bsgs_real_vals.len() as u64,
            bsgs_verified_real: bsgs_vr,
            bsgs_verified_shoup: bsgs_vs,
            bsgs_mean_real: bmr,
            bsgs_mean_shoup: bms,
            bsgs_ratio: bmr / bms,
            bsgs_z,
        });
    }
    rows
}

// ============================================================================
// 7. Panel 2 & Panel 3: Generic Baselines & 6 Non-Generic Coordinate Strategies
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Strategy {
    GenericRhoNegW16,
    GenericRhoPlainW16,
    GreedyMinX,
    LsbZeroForcing,
    HammingMinX,
    QrLegendreSteered,
    XDiffBeam,
    SmoothXBiased,
}

impl Strategy {
    pub const ALL_PANEL2: [Strategy; 8] = [
        Strategy::GenericRhoNegW16,
        Strategy::GenericRhoPlainW16,
        Strategy::GreedyMinX,
        Strategy::LsbZeroForcing,
        Strategy::HammingMinX,
        Strategy::QrLegendreSteered,
        Strategy::XDiffBeam,
        Strategy::SmoothXBiased,
    ];

    pub const ALL_PANEL3: [Strategy; 7] = [
        Strategy::GenericRhoPlainW16,
        Strategy::GreedyMinX,
        Strategy::LsbZeroForcing,
        Strategy::HammingMinX,
        Strategy::QrLegendreSteered,
        Strategy::XDiffBeam,
        Strategy::SmoothXBiased,
    ];

    pub fn name(self) -> &'static str {
        match self {
            Strategy::GenericRhoNegW16 => "generic_rho_neg_w16",
            Strategy::GenericRhoPlainW16 => "generic_rho_plain_w16",
            Strategy::GreedyMinX => "greedy_min_x_walk",
            Strategy::LsbZeroForcing => "lsb_zero_forcing_walk",
            Strategy::HammingMinX => "hamming_min_x_walk",
            Strategy::QrLegendreSteered => "qr_legendre_steered_walk",
            Strategy::XDiffBeam => "x_diff_beam_walk",
            Strategy::SmoothXBiased => "smooth_x_biased_walk",
        }
    }

    pub fn is_non_generic(self) -> bool {
        !matches!(
            self,
            Strategy::GenericRhoNegW16 | Strategy::GenericRhoPlainW16
        )
    }
}

#[derive(Clone, Debug)]
pub struct WalkOutcome {
    pub solved: bool,
    pub k_rec: u64,
    pub verified: bool,
    pub ec_adds: u64,
    pub trajectory_steps: u64,
    pub trivial_collisions: u64,
    pub legendre_evals: u64,
}

#[inline]
fn smooth_score_2357(mut x: u64) -> u32 {
    if x == 0 {
        return 0;
    }
    let mut score = x.trailing_zeros();
    x >>= score;
    for &p in &[3u64, 5u64, 7u64] {
        while x.is_multiple_of(p) {
            x /= p;
            score += 1;
        }
    }
    score
}

#[inline]
fn cyclic_dist(x: u64, target: u64, p: u64) -> u64 {
    let d = x.abs_diff(target);
    d.min(p - d)
}

#[inline]
fn make_steps(curve: &Curve, q_pt: Point, count: usize, rng: &mut SplitMix64) -> Vec<(u64, u64, Point)> {
    let n = curve.n;
    let mut steps = Vec::with_capacity(count);
    for _ in 0..count {
        let u = rng.gen_nonzero(n);
        let v = rng.gen_nonzero(n);
        let pt = curve.add(curve.scalar_mul(curve.g, u), curve.scalar_mul(q_pt, v));
        steps.push((u, v, pt));
    }
    steps
}

#[inline]
fn solve_linear_collision(a0: u64, b0: u64, a1: u64, b1: u64, n: u64) -> Option<u64> {
    let den = sub_mod(b1, b0, n);
    if den == 0 {
        return None;
    }
    let num = sub_mod(a0, a1, n);
    Some(mul_mod(num, inv_mod(den, n)?, n))
}

/// Run any Panel 2/3 strategy on (curve, q_pt) with optional hard query budget `max_queries`.
/// Every curve addition is counted honestly in `ec_adds`.
#[allow(clippy::too_many_arguments)]
pub fn run_strategy(
    strategy: Strategy,
    curve: &Curve,
    q_pt: Point,
    walk_width: usize,
    r_cand: usize,
    beam_width: usize,
    beam_expand_r: usize,
    max_queries: Option<u64>,
    seed: u64,
) -> WalkOutcome {
    let mut rng = SplitMix64::new(seed);
    let n = curve.n;
    let budget = max_queries.unwrap_or(u64::MAX);

    match strategy {
        Strategy::GenericRhoNegW16 => {
            let steps = make_steps(curve, q_pt, walk_width, &mut rng);
            let mask = (walk_width - 1) as u64;
            let mut table: HashMap<u64, (u64, u64, u64)> = HashMap::new();
            let mut adds = 0u64;
            let mut traj = 0u64;
            let mut triv = 0u64;

            loop {
                let mut a = rng.gen_nonzero(n);
                let mut b = rng.gen_nonzero(n);
                let mut cur = curve.add(curve.scalar_mul(curve.g, a), curve.scalar_mul(q_pt, b));
                adds += 1;
                loop {
                    if let Point::Aff(x, y) = cur {
                        // Canonical representative in E / <-1>: choose smaller y
                        let (cy, ca, cb) = if y > curve.p - y {
                            (curve.p - y, (n - a) % n, (n - b) % n)
                        } else {
                            (y, a, b)
                        };
                        if let Some(&(a0, b0, _y0)) = table.get(&x) {
                            // Compare canonical points (both have same canonical y since same x)
                            if let Some(k_rec) = solve_linear_collision(a0, b0, ca, cb, n) {
                                let ver = curve.scalar_mul(curve.g, k_rec) == q_pt;
                                return WalkOutcome {
                                    solved: true,
                                    k_rec,
                                    verified: ver,
                                    ec_adds: adds,
                                    trajectory_steps: traj,
                                    trivial_collisions: triv,
                                    legendre_evals: 0,
                                };
                            }
                            triv += 1;
                            break;
                        }
                        table.insert(x, (ca, cb, cy));
                        if adds >= budget {
                            return WalkOutcome {
                                solved: false,
                                k_rec: 0,
                                verified: false,
                                ec_adds: adds,
                                trajectory_steps: traj,
                                trivial_collisions: triv,
                                legendre_evals: 0,
                            };
                        }
                        let idx = (mix64(x) & mask) as usize;
                        let (du, dv, s_pt) = steps[idx];
                        cur = curve.add(Point::Aff(x, cy), s_pt);
                        a = add_mod(ca, du, n);
                        b = add_mod(cb, dv, n);
                        adds += 1;
                        traj += 1;
                    } else {
                        // Hit Inf: a + b*k == 0 mod n -> k = -a * b^{-1}
                        if b != 0 {
                            let k_rec = mul_mod((n - a) % n, inv_mod(b, n).unwrap(), n);
                            let ver = curve.scalar_mul(curve.g, k_rec) == q_pt;
                            return WalkOutcome {
                                solved: true,
                                k_rec,
                                verified: ver,
                                ec_adds: adds,
                                trajectory_steps: traj,
                                trivial_collisions: triv,
                                legendre_evals: 0,
                            };
                        }
                        break;
                    }
                }
            }
        }

        Strategy::GenericRhoPlainW16 => {
            let steps = make_steps(curve, q_pt, walk_width, &mut rng);
            let mask = (walk_width - 1) as u64;
            let mut table: HashMap<u64, (u64, u64)> = HashMap::new();
            let mut adds = 0u64;
            let mut traj = 0u64;
            let mut triv = 0u64;

            loop {
                let mut a = rng.gen_nonzero(n);
                let mut b = rng.gen_nonzero(n);
                let mut cur = curve.add(curve.scalar_mul(curve.g, a), curve.scalar_mul(q_pt, b));
                adds += 1;
                loop {
                    let h = Curve::pack_point(cur);
                    if let Some(&(a0, b0)) = table.get(&h) {
                        if let Some(k_rec) = solve_linear_collision(a0, b0, a, b, n) {
                            let ver = curve.scalar_mul(curve.g, k_rec) == q_pt;
                            return WalkOutcome {
                                solved: true,
                                k_rec,
                                verified: ver,
                                ec_adds: adds,
                                trajectory_steps: traj,
                                trivial_collisions: triv,
                                legendre_evals: 0,
                            };
                        }
                        triv += 1;
                        break;
                    }
                    table.insert(h, (a, b));
                    if adds >= budget {
                        return WalkOutcome {
                            solved: false,
                            k_rec: 0,
                            verified: false,
                            ec_adds: adds,
                            trajectory_steps: traj,
                            trivial_collisions: triv,
                            legendre_evals: 0,
                        };
                    }
                    let idx = (mix64(h) & mask) as usize;
                    let (du, dv, s_pt) = steps[idx];
                    cur = curve.add(cur, s_pt);
                    a = add_mod(a, du, n);
                    b = add_mod(b, dv, n);
                    adds += 1;
                    traj += 1;
                }
            }
        }

        Strategy::QrLegendreSteered => {
            // 32 non-generic branches steered by Legendre symbol (x(P)|p) and x(P) mod 16
            let steps = make_steps(curve, q_pt, 32, &mut rng);
            let mut table: HashMap<u64, (u64, u64)> = HashMap::new();
            let mut adds = 0u64;
            let mut traj = 0u64;
            let mut triv = 0u64;
            let mut leg_evals = 0u64;

            loop {
                let mut a = rng.gen_nonzero(n);
                let mut b = rng.gen_nonzero(n);
                let mut cur = curve.add(curve.scalar_mul(curve.g, a), curve.scalar_mul(q_pt, b));
                adds += 1;
                loop {
                    let h = Curve::pack_point(cur);
                    if let Some(&(a0, b0)) = table.get(&h) {
                        if let Some(k_rec) = solve_linear_collision(a0, b0, a, b, n) {
                            let ver = curve.scalar_mul(curve.g, k_rec) == q_pt;
                            return WalkOutcome {
                                solved: true,
                                k_rec,
                                verified: ver,
                                ec_adds: adds,
                                trajectory_steps: traj,
                                trivial_collisions: triv,
                                legendre_evals: leg_evals,
                            };
                        }
                        triv += 1;
                        break;
                    }
                    table.insert(h, (a, b));
                    if adds >= budget {
                        return WalkOutcome {
                            solved: false,
                            k_rec: 0,
                            verified: false,
                            ec_adds: adds,
                            trajectory_steps: traj,
                            trivial_collisions: triv,
                            legendre_evals: leg_evals,
                        };
                    }
                    let idx = match cur {
                        Point::Inf => 0,
                        Point::Aff(x, _y) => {
                            leg_evals += 1;
                            let qr_bit = if legendre_symbol(x, curve.p) == 1 { 16 } else { 0 };
                            qr_bit + ((x & 15) as usize)
                        }
                    };
                    let (du, dv, s_pt) = steps[idx];
                    cur = curve.add(cur, s_pt);
                    a = add_mod(a, du, n);
                    b = add_mod(b, dv, n);
                    adds += 1;
                    traj += 1;
                }
            }
        }

        Strategy::GreedyMinX
        | Strategy::LsbZeroForcing
        | Strategy::HammingMinX
        | Strategy::SmoothXBiased => {
            // Non-generic r-candidate coordinate-steered walks (r = 4)
            let steps = make_steps(curve, q_pt, r_cand, &mut rng);
            let mut table: HashMap<u64, (u64, u64)> = HashMap::new();
            let mut adds = 0u64;
            let mut traj = 0u64;
            let mut triv = 0u64;

            loop {
                let mut a = rng.gen_nonzero(n);
                let mut b = rng.gen_nonzero(n);
                let mut cur = curve.add(curve.scalar_mul(curve.g, a), curve.scalar_mul(q_pt, b));
                adds += 1;
                loop {
                    let h = Curve::pack_point(cur);
                    if let Some(&(a0, b0)) = table.get(&h) {
                        if let Some(k_rec) = solve_linear_collision(a0, b0, a, b, n) {
                            let ver = curve.scalar_mul(curve.g, k_rec) == q_pt;
                            return WalkOutcome {
                                solved: true,
                                k_rec,
                                verified: ver,
                                ec_adds: adds,
                                trajectory_steps: traj,
                                trivial_collisions: triv,
                                legendre_evals: 0,
                            };
                        }
                        triv += 1;
                        break;
                    }
                    table.insert(h, (a, b));
                    if adds + (r_cand as u64) > budget {
                        return WalkOutcome {
                            solved: false,
                            k_rec: 0,
                            verified: false,
                            ec_adds: adds,
                            trajectory_steps: traj,
                            trivial_collisions: triv,
                            legendre_evals: 0,
                        };
                    }

                    let mut best_pt = Point::Inf;
                    let mut best_a = 0u64;
                    let mut best_b = 0u64;
                    let mut best_key: (u64, u64) = (u64::MAX, u64::MAX);

                    for &(du, dv, s_pt) in &steps {
                        let cand = curve.add(cur, s_pt);
                        adds += 1;
                        let ca = add_mod(a, du, n);
                        let cb = add_mod(b, dv, n);
                        let key = match cand {
                            Point::Inf => (u64::MAX, u64::MAX),
                            Point::Aff(x, _y) => match strategy {
                                Strategy::GreedyMinX => (x, 0),
                                Strategy::LsbZeroForcing => (u64::MAX - (x.trailing_zeros() as u64), x),
                                Strategy::HammingMinX => (x.count_ones() as u64, x),
                                Strategy::SmoothXBiased => (u64::MAX - (smooth_score_2357(x) as u64), x),
                                _ => unreachable!(),
                            },
                        };
                        if key < best_key {
                            best_key = key;
                            best_pt = cand;
                            best_a = ca;
                            best_b = cb;
                        }
                    }

                    cur = best_pt;
                    a = best_a;
                    b = best_b;
                    traj += 1;
                }
            }
        }

        Strategy::XDiffBeam => {
            // Width-B beam search minimizing |x(P) - x(Q)| while caching all visited points
            let target_x = match q_pt {
                Point::Aff(x, _) => x,
                Point::Inf => 0,
            };
            let steps = make_steps(curve, q_pt, beam_expand_r, &mut rng);
            let mut table: HashMap<u64, (u64, u64)> = HashMap::new();
            let mut adds = 0u64;
            let mut traj = 0u64;
            let mut triv = 0u64;

            let mut beam: Vec<(Point, u64, u64)> = Vec::with_capacity(beam_width);
            for _ in 0..beam_width {
                let a = rng.gen_nonzero(n);
                let b = rng.gen_nonzero(n);
                let pt = curve.add(curve.scalar_mul(curve.g, a), curve.scalar_mul(q_pt, b));
                adds += 1;
                let h = Curve::pack_point(pt);
                if let Some(&(a0, b0)) = table.get(&h) {
                    if let Some(k_rec) = solve_linear_collision(a0, b0, a, b, n) {
                        let ver = curve.scalar_mul(curve.g, k_rec) == q_pt;
                        return WalkOutcome {
                            solved: true,
                            k_rec,
                            verified: ver,
                            ec_adds: adds,
                            trajectory_steps: traj,
                            trivial_collisions: triv,
                            legendre_evals: 0,
                        };
                    }
                }
                table.insert(h, (a, b));
                beam.push((pt, a, b));
            }

            let mut next_cands: Vec<(u64, Point, u64, u64)> =
                Vec::with_capacity(beam_width * beam_expand_r);
            loop {
                next_cands.clear();
                for &(pt, a, b) in &beam {
                    for &(du, dv, s_pt) in &steps {
                        if adds >= budget {
                            return WalkOutcome {
                                solved: false,
                                k_rec: 0,
                                verified: false,
                                ec_adds: adds,
                                trajectory_steps: traj,
                                trivial_collisions: triv,
                                legendre_evals: 0,
                            };
                        }
                        let cand = curve.add(pt, s_pt);
                        adds += 1;
                        let ca = add_mod(a, du, n);
                        let cb = add_mod(b, dv, n);
                        let h = Curve::pack_point(cand);
                        if let Some(&(a0, b0)) = table.get(&h) {
                            if let Some(k_rec) = solve_linear_collision(a0, b0, ca, cb, n) {
                                let ver = curve.scalar_mul(curve.g, k_rec) == q_pt;
                                return WalkOutcome {
                                    solved: true,
                                    k_rec,
                                    verified: ver,
                                    ec_adds: adds,
                                    trajectory_steps: traj,
                                    trivial_collisions: triv,
                                    legendre_evals: 0,
                                };
                            }
                            triv += 1;
                            continue;
                        }
                        table.insert(h, (ca, cb));
                        let dist = match cand {
                            Point::Aff(x, _) => cyclic_dist(x, target_x, curve.p),
                            Point::Inf => u64::MAX,
                        };
                        next_cands.push((dist, cand, ca, cb));
                    }
                }
                traj += 1;
                next_cands.sort_unstable_by_key(|c| c.0);
                beam.clear();
                for &(_, pt, a, b) in next_cands.iter().take(beam_width) {
                    beam.push((pt, a, b));
                }
                // Refill beam if all expansions were trivial diamonds
                while beam.len() < beam_width {
                    let a = rng.gen_nonzero(n);
                    let b = rng.gen_nonzero(n);
                    let pt = curve.add(curve.scalar_mul(curve.g, a), curve.scalar_mul(q_pt, b));
                    let h = Curve::pack_point(pt);
                    if let Some(&(a0, b0)) = table.get(&h) {
                        if let Some(k_rec) = solve_linear_collision(a0, b0, a, b, n) {
                            let ver = curve.scalar_mul(curve.g, k_rec) == q_pt;
                            return WalkOutcome {
                                solved: true,
                                k_rec,
                                verified: ver,
                                ec_adds: adds,
                                trajectory_steps: traj,
                                trivial_collisions: triv,
                                legendre_evals: 0,
                            };
                        }
                    }
                    table.insert(h, (a, b));
                    beam.push((pt, a, b));
                }
            }
        }
    }
}

// ============================================================================
// 8. Panel 2 & Panel 3 Drivers
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel2StrategyBitSummary {
    pub strategy: &'static str,
    pub bits: u32,
    pub solves: u64,
    pub verified: u64,
    pub mean_ec_adds: f64,
    pub mean_t_over_sqrt_n: f64,
    pub ratio_vs_neg_rho: f64,
    pub mean_traj_steps: f64,
    pub total_trivial_collisions: u64,
    pub total_legendre_evals: u64,
}

#[derive(Clone, Debug)]
pub struct Panel2StrategyOverall {
    pub strategy: &'static str,
    pub is_non_generic: bool,
    pub total_solves: u64,
    pub total_verified: u64,
    pub mean_t_over_sqrt_n: f64,
    pub ratio_vs_neg_rho: f64,
    pub ols_ec_adds: OlsFit,
    pub beats_neg_rho: bool,
    pub total_trivial_collisions: u64,
    pub total_legendre_evals: u64,
}

#[derive(Clone, Debug)]
pub struct Panel2Result {
    pub curves: Vec<(u32, u64, u64)>,
    pub per_bit: Vec<Panel2StrategyBitSummary>,
    pub overall: Vec<Panel2StrategyOverall>,
    pub total_solves: u64,
    pub total_verified: u64,
    pub non_generic_beating_neg_rho: usize,
    pub non_generic_below_1x_sqrt_n: usize,
}

#[allow(clippy::too_many_arguments)]
pub fn run_panel2(
    curve_bits: &[u32],
    curves_per_bit: usize,
    targets_per_curve: u64,
    walk_width: usize,
    r_cand: usize,
    beam_width: usize,
    beam_expand_r: usize,
    curve_seed: u64,
    target_seed: u64,
    walk_seed: u64,
) -> Panel2Result {
    let mut crng = SplitMix64::new(curve_seed);
    let mut trng = SplitMix64::new(target_seed);
    let mut wrng = SplitMix64::new(walk_seed);

    let mut curves = Vec::new();
    for &bits in curve_bits {
        for _ in 0..curves_per_bit {
            curves.push((bits, generate_cold_prime_curve(bits, &mut crng)));
        }
    }

    // Generate fixed targets (curve_idx, k, Q) shared across all 8 strategies
    let mut targets: Vec<(usize, u32, u64, Point)> = Vec::new();
    for (ci, &(bits, curve)) in curves.iter().enumerate() {
        for _ in 0..targets_per_curve {
            let k = trng.gen_nonzero(curve.n);
            let q_pt = curve.scalar_mul(curve.g, k);
            targets.push((ci, bits, k, q_pt));
        }
    }

    let mut per_strat_bit_adds: HashMap<(&'static str, u32), Vec<f64>> = HashMap::new();
    let mut per_strat_bit_norm: HashMap<(&'static str, u32), Vec<f64>> = HashMap::new();
    let mut per_strat_bit_traj: HashMap<(&'static str, u32), Vec<f64>> = HashMap::new();
    let mut per_strat_bit_ver: HashMap<(&'static str, u32), u64> = HashMap::new();
    let mut per_strat_bit_triv: HashMap<(&'static str, u32), u64> = HashMap::new();
    let mut per_strat_bit_leg: HashMap<(&'static str, u32), u64> = HashMap::new();

    // Also store curve-level means for clean OLS vs N
    let mut curve_means: HashMap<&'static str, Vec<(f64, f64)>> = HashMap::new();

    for &strat in &Strategy::ALL_PANEL2 {
        let mut by_curve_adds: Vec<Vec<f64>> = vec![Vec::new(); curves.len()];
        for &(ci, bits, k_true, q_pt) in &targets {
            let curve = curves[ci].1;
            let seed = wrng.next_u64();
            let out = run_strategy(
                strat,
                &curve,
                q_pt,
                walk_width,
                r_cand,
                beam_width,
                beam_expand_r,
                None,
                seed,
            );
            assert!(out.solved && out.verified && out.k_rec == k_true);
            let sqrt_n = (curve.n as f64).sqrt();
            by_curve_adds[ci].push(out.ec_adds as f64);
            per_strat_bit_adds
                .entry((strat.name(), bits))
                .or_default()
                .push(out.ec_adds as f64);
            per_strat_bit_norm
                .entry((strat.name(), bits))
                .or_default()
                .push((out.ec_adds as f64) / sqrt_n);
            per_strat_bit_traj
                .entry((strat.name(), bits))
                .or_default()
                .push(out.trajectory_steps as f64);
            *per_strat_bit_ver.entry((strat.name(), bits)).or_insert(0) += 1;
            *per_strat_bit_triv.entry((strat.name(), bits)).or_insert(0) += out.trivial_collisions;
            *per_strat_bit_leg.entry((strat.name(), bits)).or_insert(0) += out.legendre_evals;
        }
        let mut pts = Vec::with_capacity(curves.len());
        for (ci, &(_, curve)) in curves.iter().enumerate() {
            let m = by_curve_adds[ci].iter().sum::<f64>() / (by_curve_adds[ci].len() as f64);
            pts.push((curve.n as f64, m));
        }
        curve_means.insert(strat.name(), pts);
    }

    // Neg-rho reference means per bit and overall
    let mut neg_rho_bit_mean: HashMap<u32, f64> = HashMap::new();
    for &bits in curve_bits {
        let v = &per_strat_bit_norm[&(Strategy::GenericRhoNegW16.name(), bits)];
        let m = v.iter().sum::<f64>() / (v.len() as f64);
        neg_rho_bit_mean.insert(bits, m);
    }

    let mut per_bit = Vec::new();
    for &strat in &Strategy::ALL_PANEL2 {
        for &bits in curve_bits {
            let key = (strat.name(), bits);
            let adds_v = &per_strat_bit_adds[&key];
            let norm_v = &per_strat_bit_norm[&key];
            let traj_v = &per_strat_bit_traj[&key];
            let mean_norm = norm_v.iter().sum::<f64>() / (norm_v.len() as f64);
            per_bit.push(Panel2StrategyBitSummary {
                strategy: strat.name(),
                bits,
                solves: adds_v.len() as u64,
                verified: per_strat_bit_ver[&key],
                mean_ec_adds: adds_v.iter().sum::<f64>() / (adds_v.len() as f64),
                mean_t_over_sqrt_n: mean_norm,
                ratio_vs_neg_rho: mean_norm / neg_rho_bit_mean[&bits],
                mean_traj_steps: traj_v.iter().sum::<f64>() / (traj_v.len() as f64),
                total_trivial_collisions: per_strat_bit_triv[&key],
                total_legendre_evals: per_strat_bit_leg[&key],
            });
        }
    }

    let mut neg_rho_all_norm = Vec::new();
    for &bits in curve_bits {
        neg_rho_all_norm.extend_from_slice(&per_strat_bit_norm[&(Strategy::GenericRhoNegW16.name(), bits)]);
    }
    let neg_rho_overall_norm =
        neg_rho_all_norm.iter().sum::<f64>() / (neg_rho_all_norm.len() as f64);

    let mut overall = Vec::new();
    let mut total_solves = 0u64;
    let mut total_verified = 0u64;
    let mut non_generic_beating_neg_rho = 0usize;
    let mut non_generic_below_1x_sqrt_n = 0usize;

    for &strat in &Strategy::ALL_PANEL2 {
        let mut all_norm = Vec::new();
        let mut ver = 0u64;
        let mut triv = 0u64;
        let mut leg = 0u64;
        for &bits in curve_bits {
            let key = (strat.name(), bits);
            all_norm.extend_from_slice(&per_strat_bit_norm[&key]);
            ver += per_strat_bit_ver[&key];
            triv += per_strat_bit_triv[&key];
            leg += per_strat_bit_leg[&key];
        }
        let m_norm = all_norm.iter().sum::<f64>() / (all_norm.len() as f64);
        let pts = &curve_means[strat.name()];
        let xs: Vec<f64> = pts.iter().map(|p| p.0).collect();
        let ys: Vec<f64> = pts.iter().map(|p| p.1).collect();
        let ols = ols_log2(&xs, &ys);
        let beats = m_norm < neg_rho_overall_norm;
        if strat.is_non_generic() {
            if beats {
                non_generic_beating_neg_rho += 1;
            }
            if m_norm < 1.0 {
                non_generic_below_1x_sqrt_n += 1;
            }
        }
        total_solves += all_norm.len() as u64;
        total_verified += ver;
        overall.push(Panel2StrategyOverall {
            strategy: strat.name(),
            is_non_generic: strat.is_non_generic(),
            total_solves: all_norm.len() as u64,
            total_verified: ver,
            mean_t_over_sqrt_n: m_norm,
            ratio_vs_neg_rho: m_norm / neg_rho_overall_norm,
            ols_ec_adds: ols,
            beats_neg_rho: beats,
            total_trivial_collisions: triv,
            total_legendre_evals: leg,
        });
    }

    Panel2Result {
        curves: curves.into_iter().map(|(b, c)| (b, c.p, c.n)).collect(),
        per_bit,
        overall,
        total_solves,
        total_verified,
        non_generic_beating_neg_rho,
        non_generic_below_1x_sqrt_n,
    }
}

#[derive(Clone, Debug)]
pub struct Panel3Cell {
    pub strategy: &'static str,
    pub bits: u32,
    pub c: f64,
    pub mean_q: f64,
    pub trials: u64,
    pub wins: u64,
    pub verified_wins: u64,
    pub trivial_collisions: u64,
    pub p_emp: f64,
    pub p_bday_mean: f64,
    pub shoup_bound_mean: f64,
    pub z_excess_shoup: f64,
    pub z_vs_bday: f64,
    pub wilson95_lo: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3Result {
    pub cells: Vec<Panel3Cell>,
    pub total_targets_per_strategy: u64,
    pub total_verified_wins: u64,
    pub total_wins: u64,
    pub max_z_excess_shoup: f64,
    pub violating_cells_z_ge_2: usize,
}

#[allow(clippy::too_many_arguments)]
pub fn run_panel3(
    curve_bits: &[u32],
    curves_per_bit: usize,
    targets_per_curve: u64,
    c_grid: &[f64],
    walk_width: usize,
    r_cand: usize,
    beam_width: usize,
    beam_expand_r: usize,
    curve_seed: u64,
    target_seed: u64,
    walk_seed: u64,
) -> Panel3Result {
    let mut crng = SplitMix64::new(curve_seed);
    let mut trng = SplitMix64::new(target_seed);
    let mut wrng = SplitMix64::new(walk_seed);

    let max_c = c_grid.iter().copied().fold(0.0f64, f64::max);
    let mut cells = Vec::new();
    let mut total_wins = 0u64;
    let mut total_verified_wins = 0u64;
    let mut max_z_excess = 0.0f64;
    let mut violating = 0usize;

    type BitTargetBatch = (u32, Vec<(Curve, u64, Point)>);
    let mut targets_by_bit: Vec<BitTargetBatch> = Vec::new();
    for &bits in curve_bits {
        let mut bit_targets = Vec::with_capacity(curves_per_bit * (targets_per_curve as usize));
        for _ in 0..curves_per_bit {
            let curve = generate_cold_prime_curve(bits, &mut crng);
            for _ in 0..targets_per_curve {
                let k = trng.gen_nonzero(curve.n);
                let q_pt = curve.scalar_mul(curve.g, k);
                bit_targets.push((curve, k, q_pt));
            }
        }
        targets_by_bit.push((bits, bit_targets));
    }

    for &strat in &Strategy::ALL_PANEL3 {
        for &(bits, ref bit_targets) in &targets_by_bit {
            let n_trials = bit_targets.len() as u64;
            let mut wins_c = vec![0u64; c_grid.len()];
            let mut ver_c = vec![0u64; c_grid.len()];
            let mut sum_q_c = vec![0.0f64; c_grid.len()];
            let mut sum_shoup_c = vec![0.0f64; c_grid.len()];
            let mut sum_bday_c = vec![0.0f64; c_grid.len()];
            let mut triv_total = 0u64;

            for &(curve, k_true, q_pt) in bit_targets {
                let sqrt_n = (curve.n as f64).sqrt();
                let q_max = (max_c * sqrt_n).floor().max(2.0) as u64;
                let seed = wrng.next_u64();
                let out = run_strategy(
                    strat,
                    &curve,
                    q_pt,
                    walk_width,
                    r_cand,
                    beam_width,
                    beam_expand_r,
                    Some(q_max),
                    seed,
                );
                triv_total += out.trivial_collisions;
                if out.solved {
                    assert!(out.verified && out.k_rec == k_true);
                }

                for (ci, &c) in c_grid.iter().enumerate() {
                    let q_lim = (c * sqrt_n).floor().max(2.0) as u64;
                    let pairs_over_n =
                        (q_lim as f64) * ((q_lim - 1) as f64) / (2.0 * (curve.n as f64));
                    sum_q_c[ci] += q_lim as f64;
                    sum_shoup_c[ci] += pairs_over_n.min(1.0);
                    sum_bday_c[ci] += 1.0 - (-pairs_over_n).exp();
                    if out.solved && out.ec_adds <= q_lim {
                        wins_c[ci] += 1;
                        if out.verified {
                            ver_c[ci] += 1;
                        }
                    }
                }
            }

            for (ci, &c) in c_grid.iter().enumerate() {
                let mean_q = sum_q_c[ci] / (n_trials as f64);
                let mean_shoup = sum_shoup_c[ci] / (n_trials as f64);
                let mean_bday = sum_bday_c[ci] / (n_trials as f64);
                let p_emp = (wins_c[ci] as f64) / (n_trials as f64);
                let z_ex = z_excess_above_bound(wins_c[ci], n_trials, mean_shoup);
                let z_bd = z_vs_prob(wins_c[ci], n_trials, mean_bday);
                let w95 = wilson_ci95_lo(wins_c[ci], n_trials);

                if z_ex > max_z_excess {
                    max_z_excess = z_ex;
                }
                if z_ex >= 2.0 {
                    violating += 1;
                }
                total_wins += wins_c[ci];
                total_verified_wins += ver_c[ci];

                cells.push(Panel3Cell {
                    strategy: strat.name(),
                    bits,
                    c,
                    mean_q,
                    trials: n_trials,
                    wins: wins_c[ci],
                    verified_wins: ver_c[ci],
                    trivial_collisions: triv_total,
                    p_emp,
                    p_bday_mean: mean_bday,
                    shoup_bound_mean: mean_shoup,
                    z_excess_shoup: z_ex,
                    z_vs_bday: z_bd,
                    wilson95_lo: w95,
                });
            }
        }
    }

    let total_targets_per_strategy =
        (curve_bits.len() as u64) * (curves_per_bit as u64) * targets_per_curve;

    Panel3Result {
        cells,
        total_targets_per_strategy,
        total_verified_wins,
        total_wins,
        max_z_excess_shoup: max_z_excess,
        violating_cells_z_ge_2: violating,
    }
}

// ============================================================================
// 9. Minimal Seed Parser & Full Study Runner + JSON Serializer
// ============================================================================

#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub master_seed: u64,
    pub panel1a_shoup_oracle: u64,
    pub panel1b_additive: u64,
    pub panel1b_fp_star_ic: u64,
    pub panel1b_cheon_curves: u64,
    pub panel1b_cheon_targets: u64,
    pub panel1b_parity_curves: u64,
    pub panel1b_parity_trials: u64,
    pub panel2_cold_curves: u64,
    pub panel2_targets: u64,
    pub panel2_walks: u64,
    pub panel3_cold_curves: u64,
    pub panel3_targets: u64,
    pub panel3_walks: u64,
}

fn extract_u64(json: &str, key: &str) -> u64 {
    let needle = format!("\"{}\"", key);
    let idx = json
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &json[idx + needle.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end].parse::<u64>().expect("invalid u64")
}

pub fn parse_seeds_json(text: &str) -> SeedsConfig {
    SeedsConfig {
        master_seed: extract_u64(text, "master_seed"),
        panel1a_shoup_oracle: extract_u64(text, "panel1a_shoup_oracle"),
        panel1b_additive: extract_u64(text, "panel1b_additive"),
        panel1b_fp_star_ic: extract_u64(text, "panel1b_fp_star_ic"),
        panel1b_cheon_curves: extract_u64(text, "panel1b_cheon_curves"),
        panel1b_cheon_targets: extract_u64(text, "panel1b_cheon_targets"),
        panel1b_parity_curves: extract_u64(text, "panel1b_parity_curves"),
        panel1b_parity_trials: extract_u64(text, "panel1b_parity_trials"),
        panel2_cold_curves: extract_u64(text, "panel2_cold_curves"),
        panel2_targets: extract_u64(text, "panel2_targets"),
        panel2_walks: extract_u64(text, "panel2_walks"),
        panel3_cold_curves: extract_u64(text, "panel3_cold_curves"),
        panel3_targets: extract_u64(text, "panel3_targets"),
        panel3_walks: extract_u64(text, "panel3_walks"),
    }
}

pub fn run_full_study_json(seeds: &SeedsConfig) -> (String, String) {
    let t0 = Instant::now();

    // Panel 1A: Exact Shoup opaque-handle oracle calibration
    let p1a_bits = [14u32, 16, 18, 20, 22, 24];
    let p1a_c = [0.25f64, 0.50, 1.00, 1.50, 2.00];
    let p1a_rows = run_panel1a(&p1a_bits, &p1a_c, 1000, seeds.panel1a_shoup_oracle);

    let p1a_total_trials: u64 = p1a_rows.iter().map(|r| r.trials).sum();
    let p1a_total_wins: u64 = p1a_rows.iter().map(|r| r.wins).sum();
    let p1a_total_verified: u64 = p1a_rows.iter().map(|r| r.verified_wins).sum();
    let p1a_max_z_excess = p1a_rows
        .iter()
        .map(|r| r.z_excess_shoup)
        .fold(0.0f64, f64::max);
    let p1a_mean_abs_bday_err = p1a_rows
        .iter()
        .map(|r| (r.p_emp - r.p_bday).abs())
        .sum::<f64>()
        / (p1a_rows.len() as f64);
    let p1a_compliant_cells = p1a_rows
        .iter()
        .filter(|r| r.z_excess_shoup < 2.0 && r.wilson95_lo <= r.shoup_bound + 1e-12)
        .count();

    // Panel 1B-1: Additive (F_p, +)
    let add_rows = run_additive_control(&p1a_bits, 100, seeds.panel1b_additive);
    let add_total: u64 = add_rows.iter().map(|r| r.trials).sum();
    let add_verified: u64 = add_rows.iter().map(|r| r.verified).sum();
    let add_max_shatter = add_rows
        .iter()
        .map(|r| r.shatter_vs_q2)
        .fold(0.0f64, f64::max);

    // Panel 1B-2: Multiplicative F_p^* safe-prime IC
    let ic_bits = [16u32, 18, 20, 22, 24];
    let ic_rows = run_fp_star_ic_control(&ic_bits, 10, seeds.panel1b_fp_star_ic);
    let ic_total: u64 = ic_rows.iter().map(|r| r.trials).sum();
    let ic_verified: u64 = ic_rows.iter().map(|r| r.verified).sum();
    let ic_24b_shatter = ic_rows.last().map(|r| r.shatter_factor).unwrap_or(0.0);

    // Panel 1B-3: Cheon d-DLP auxiliary input on E(F_p)
    let cheon_rows = run_cheon_control(
        &ic_bits,
        2,
        5,
        seeds.panel1b_cheon_curves,
        seeds.panel1b_cheon_targets,
    );
    let cheon_total: u64 = cheon_rows.iter().map(|r| r.targets).sum();
    let cheon_verified: u64 = cheon_rows.iter().map(|r| r.verified).sum();
    let cheon_xs: Vec<f64> = cheon_rows.iter().map(|r| r.n as f64).collect();
    let cheon_qs: Vec<f64> = cheon_rows.iter().map(|r| r.mean_q_cheon).collect();
    let cheon_adds: Vec<f64> = cheon_rows.iter().map(|r| r.mean_ec_adds).collect();
    let cheon_q_ols = ols_log2(&cheon_xs, &cheon_qs);
    let cheon_adds_ols = ols_log2(&cheon_xs, &cheon_adds);
    let cheon_24b_shatter: f64 = cheon_rows
        .iter()
        .filter(|r| r.bits == 24)
        .map(|r| r.shatter_factor)
        .sum::<f64>()
        / 2.0;

    // Panel 1B-4: Real E(F_p) vs Shoup opaque handle parity
    let parity_bits = [14u32, 16, 18, 20];
    let parity_rows = run_parity_control(
        &parity_bits,
        2,
        100,
        50,
        16,
        seeds.panel1b_parity_curves,
        seeds.panel1b_parity_trials,
    );
    let parity_rho_mean_ratio =
        parity_rows.iter().map(|r| r.rho_ratio).sum::<f64>() / (parity_rows.len() as f64);
    let parity_bsgs_mean_ratio =
        parity_rows.iter().map(|r| r.bsgs_ratio).sum::<f64>() / (parity_rows.len() as f64);
    let parity_max_abs_z = parity_rows
        .iter()
        .flat_map(|r| [r.rho_z.abs(), r.bsgs_z.abs()])
        .fold(0.0f64, f64::max);

    // Panel 2: 6 non-generic coordinate-steered adaptive strategies vs generic Pollard rho
    let p2_bits = [14u32, 16, 18, 20];
    let p2 = run_panel2(
        &p2_bits,
        3,
        20,
        16,
        4,
        4,
        2,
        seeds.panel2_cold_curves,
        seeds.panel2_targets,
        seeds.panel2_walks,
    );

    // Panel 3: Adaptive q-query win-probability envelope (12..18b, 1000 targets/bit)
    let p3_bits = [12u32, 14, 16, 18];
    let p3_c = [0.25f64, 0.50, 1.00, 1.50];
    let p3 = run_panel3(
        &p3_bits,
        5,
        200,
        &p3_c,
        16,
        4,
        4,
        2,
        seeds.panel3_cold_curves,
        seeds.panel3_targets,
        seeds.panel3_walks,
    );

    let wall_s = t0.elapsed().as_secs_f64();

    // Emit JSON manually (zero external dependencies)
    let mut s = String::with_capacity(65536);
    let _ = writeln!(s, "{{");
    let _ = writeln!(s, "  \"study_id\": \"PRIME-SHOUP-GGM-ADAPTIVE-NON-GENERIC-AUDIT-20261225\",");
    let _ = writeln!(s, "  \"spec_id\": \"EXP-PSGN-001\",");
    let _ = writeln!(s, "  \"master_seed\": {},", seeds.master_seed);
    let _ = writeln!(s, "  \"wall_s\": {:.6},", wall_s);

    // Panel 1A
    let _ = writeln!(s, "  \"panel1a_summary\": {{");
    let _ = writeln!(s, "    \"grid_points\": {},", p1a_rows.len());
    let _ = writeln!(s, "    \"total_trials\": {},", p1a_total_trials);
    let _ = writeln!(s, "    \"total_wins\": {},", p1a_total_wins);
    let _ = writeln!(s, "    \"total_verified_wins\": {},", p1a_total_verified);
    let _ = writeln!(s, "    \"compliant_cells\": {},", p1a_compliant_cells);
    let _ = writeln!(s, "    \"max_z_excess_shoup\": {:.6},", p1a_max_z_excess);
    let _ = writeln!(s, "    \"mean_abs_bday_err\": {:.6}", p1a_mean_abs_bday_err);
    let _ = writeln!(s, "  }},");

    let _ = writeln!(s, "  \"panel1a_rows\": [");
    for (i, r) in p1a_rows.iter().enumerate() {
        let comma = if i + 1 == p1a_rows.len() { "" } else { "," };
        let _ = writeln!(
            s,
            "    {{\"bits\":{},\"n\":{},\"c\":{:.2},\"q\":{},\"trials\":{},\"wins\":{},\"verified_wins\":{},\"p_emp\":{:.6},\"p_bday\":{:.6},\"shoup_bound\":{:.6},\"z_vs_bday\":{:.4},\"z_excess_shoup\":{:.4},\"wilson95_lo\":{:.6}}}{}",
            r.bits, r.n, r.c, r.q, r.trials, r.wins, r.verified_wins, r.p_emp, r.p_bday, r.shoup_bound, r.z_vs_bday, r.z_excess_shoup, r.wilson95_lo, comma
        );
    }
    let _ = writeln!(s, "  ],");

    // Panel 1B summary & rows
    let _ = writeln!(s, "  \"panel1b_summary\": {{");
    let _ = writeln!(s, "    \"additive_total\": {},", add_total);
    let _ = writeln!(s, "    \"additive_verified\": {},", add_verified);
    let _ = writeln!(s, "    \"additive_queries\": 1,");
    let _ = writeln!(s, "    \"additive_max_shatter_vs_q2\": {:.2},", add_max_shatter);
    let _ = writeln!(s, "    \"fp_star_ic_total\": {},", ic_total);
    let _ = writeln!(s, "    \"fp_star_ic_verified\": {},", ic_verified);
    let _ = writeln!(s, "    \"fp_star_ic_24b_shatter\": {:.4},", ic_24b_shatter);
    let _ = writeln!(s, "    \"cheon_total\": {},", cheon_total);
    let _ = writeln!(s, "    \"cheon_verified\": {},", cheon_verified);
    let _ = writeln!(
        s,
        "    \"cheon_q_ols\": {{\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"ci95_lo\":{:.6},\"ci95_hi\":{:.6}}},",
        cheon_q_ols.slope, cheon_q_ols.intercept, cheon_q_ols.r2, cheon_q_ols.ci95_lo, cheon_q_ols.ci95_hi
    );
    let _ = writeln!(
        s,
        "    \"cheon_ec_adds_ols\": {{\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"ci95_lo\":{:.6},\"ci95_hi\":{:.6}}},",
        cheon_adds_ols.slope, cheon_adds_ols.intercept, cheon_adds_ols.r2, cheon_adds_ols.ci95_lo, cheon_adds_ols.ci95_hi
    );
    let _ = writeln!(s, "    \"cheon_24b_mean_shatter\": {:.4},", cheon_24b_shatter);
    let _ = writeln!(s, "    \"parity_rho_mean_ratio\": {:.6},", parity_rho_mean_ratio);
    let _ = writeln!(s, "    \"parity_bsgs_mean_ratio\": {:.6},", parity_bsgs_mean_ratio);
    let _ = writeln!(s, "    \"parity_max_abs_z\": {:.6}", parity_max_abs_z);
    let _ = writeln!(s, "  }},");

    let _ = writeln!(s, "  \"panel1b_additive_rows\": [");
    for (i, r) in add_rows.iter().enumerate() {
        let comma = if i + 1 == add_rows.len() { "" } else { "," };
        let _ = writeln!(
            s,
            "    {{\"bits\":{},\"p\":{},\"trials\":{},\"verified\":{},\"queries\":{},\"shatter_vs_q2\":{:.2}}}{}",
            r.bits, r.p, r.trials, r.verified, r.queries, r.shatter_vs_q2, comma
        );
    }
    let _ = writeln!(s, "  ],");

    let _ = writeln!(s, "  \"panel1b_fp_star_ic_rows\": [");
    for (i, r) in ic_rows.iter().enumerate() {
        let comma = if i + 1 == ic_rows.len() { "" } else { "," };
        let _ = writeln!(
            s,
            "    {{\"bits\":{},\"p\":{},\"r\":{},\"fb_size\":{},\"trials\":{},\"verified\":{},\"mean_queries\":{:.3},\"mean_q_over_sqrt_r\":{:.5},\"shoup_bound_at_mean_q\":{:.6},\"shatter_factor\":{:.4}}}{}",
            r.bits, r.p, r.r, r.fb_size, r.trials, r.verified, r.mean_queries, r.mean_q_over_sqrt_r, r.shoup_bound_at_mean_q, r.shatter_factor, comma
        );
    }
    let _ = writeln!(s, "  ],");

    let _ = writeln!(s, "  \"panel1b_cheon_rows\": [");
    for (i, r) in cheon_rows.iter().enumerate() {
        let comma = if i + 1 == cheon_rows.len() { "" } else { "," };
        let _ = writeln!(
            s,
            "    {{\"bits\":{},\"p\":{},\"n\":{},\"d\":{},\"m\":{},\"targets\":{},\"verified\":{},\"mean_q_cheon\":{:.3},\"mean_ec_adds\":{:.3},\"shoup_bound_at_q\":{:.6},\"shatter_factor\":{:.4}}}{}",
            r.bits, r.p, r.n, r.d, r.m, r.targets, r.verified, r.mean_q_cheon, r.mean_ec_adds, r.shoup_bound_at_q, r.shatter_factor, comma
        );
    }
    let _ = writeln!(s, "  ],");

    let _ = writeln!(s, "  \"panel1b_parity_rows\": [");
    for (i, r) in parity_rows.iter().enumerate() {
        let comma = if i + 1 == parity_rows.len() { "" } else { "," };
        let _ = writeln!(
            s,
            "    {{\"bits\":{},\"rho_trials_each\":{},\"rho_verified_real\":{},\"rho_verified_shoup\":{},\"rho_mean_real\":{:.5},\"rho_mean_shoup\":{:.5},\"rho_ratio\":{:.5},\"rho_z\":{:.4},\"bsgs_trials_each\":{},\"bsgs_verified_real\":{},\"bsgs_verified_shoup\":{},\"bsgs_mean_real\":{:.5},\"bsgs_mean_shoup\":{:.5},\"bsgs_ratio\":{:.5},\"bsgs_z\":{:.4}}}{}",
            r.bits, r.rho_trials_each, r.rho_verified_real, r.rho_verified_shoup, r.rho_mean_real, r.rho_mean_shoup, r.rho_ratio, r.rho_z, r.bsgs_trials_each, r.bsgs_verified_real, r.bsgs_verified_shoup, r.bsgs_mean_real, r.bsgs_mean_shoup, r.bsgs_ratio, r.bsgs_z, comma
        );
    }
    let _ = writeln!(s, "  ],");

    // Panel 2
    let _ = writeln!(s, "  \"panel2_summary\": {{");
    let _ = writeln!(s, "    \"total_curves\": {},", p2.curves.len());
    let _ = writeln!(s, "    \"total_solves\": {},", p2.total_solves);
    let _ = writeln!(s, "    \"total_verified\": {},", p2.total_verified);
    let _ = writeln!(s, "    \"non_generic_beating_neg_rho\": {},", p2.non_generic_beating_neg_rho);
    let _ = writeln!(s, "    \"non_generic_below_1x_sqrt_n\": {}", p2.non_generic_below_1x_sqrt_n);
    let _ = writeln!(s, "  }},");

    let _ = writeln!(s, "  \"panel2_overall\": [");
    for (i, r) in p2.overall.iter().enumerate() {
        let comma = if i + 1 == p2.overall.len() { "" } else { "," };
        let _ = writeln!(
            s,
            "    {{\"strategy\":\"{}\",\"is_non_generic\":{},\"total_solves\":{},\"total_verified\":{},\"mean_t_over_sqrt_n\":{:.5},\"ratio_vs_neg_rho\":{:.5},\"beats_neg_rho\":{},\"ols_slope\":{:.5},\"ols_ci95_lo\":{:.5},\"ols_ci95_hi\":{:.5},\"ols_r2\":{:.5},\"total_trivial_collisions\":{},\"total_legendre_evals\":{}}}{}",
            r.strategy, r.is_non_generic, r.total_solves, r.total_verified, r.mean_t_over_sqrt_n, r.ratio_vs_neg_rho, r.beats_neg_rho, r.ols_ec_adds.slope, r.ols_ec_adds.ci95_lo, r.ols_ec_adds.ci95_hi, r.ols_ec_adds.r2, r.total_trivial_collisions, r.total_legendre_evals, comma
        );
    }
    let _ = writeln!(s, "  ],");

    let _ = writeln!(s, "  \"panel2_per_bit\": [");
    for (i, r) in p2.per_bit.iter().enumerate() {
        let comma = if i + 1 == p2.per_bit.len() { "" } else { "," };
        let _ = writeln!(
            s,
            "    {{\"strategy\":\"{}\",\"bits\":{},\"solves\":{},\"verified\":{},\"mean_ec_adds\":{:.3},\"mean_t_over_sqrt_n\":{:.5},\"ratio_vs_neg_rho\":{:.5},\"mean_traj_steps\":{:.3},\"total_trivial_collisions\":{},\"total_legendre_evals\":{}}}{}",
            r.strategy, r.bits, r.solves, r.verified, r.mean_ec_adds, r.mean_t_over_sqrt_n, r.ratio_vs_neg_rho, r.mean_traj_steps, r.total_trivial_collisions, r.total_legendre_evals, comma
        );
    }
    let _ = writeln!(s, "  ],");

    // Panel 3
    let _ = writeln!(s, "  \"panel3_summary\": {{");
    let _ = writeln!(s, "    \"total_cells\": {},", p3.cells.len());
    let _ = writeln!(s, "    \"targets_per_strategy\": {},", p3.total_targets_per_strategy);
    let _ = writeln!(s, "    \"total_wins\": {},", p3.total_wins);
    let _ = writeln!(s, "    \"total_verified_wins\": {},", p3.total_verified_wins);
    let _ = writeln!(s, "    \"max_z_excess_shoup\": {:.6},", p3.max_z_excess_shoup);
    let _ = writeln!(s, "    \"violating_cells_z_ge_2\": {}", p3.violating_cells_z_ge_2);
    let _ = writeln!(s, "  }},");

    let _ = writeln!(s, "  \"panel3_cells\": [");
    for (i, c) in p3.cells.iter().enumerate() {
        let comma = if i + 1 == p3.cells.len() { "" } else { "," };
        let _ = writeln!(
            s,
            "    {{\"strategy\":\"{}\",\"bits\":{},\"c\":{:.2},\"mean_q\":{:.2},\"trials\":{},\"wins\":{},\"verified_wins\":{},\"trivial_collisions\":{},\"p_emp\":{:.6},\"p_bday_mean\":{:.6},\"shoup_bound_mean\":{:.6},\"z_excess_shoup\":{:.4},\"z_vs_bday\":{:.4},\"wilson95_lo\":{:.6}}}{}",
            c.strategy, c.bits, c.c, c.mean_q, c.trials, c.wins, c.verified_wins, c.trivial_collisions, c.p_emp, c.p_bday_mean, c.shoup_bound_mean, c.z_excess_shoup, c.z_vs_bday, c.wilson95_lo, comma
        );
    }
    let _ = writeln!(s, "  ]");
    let _ = writeln!(s, "}}");

    let summary = format!(
        "Wave 72B complete in {:.3}s | P1A: {}/{} compliant (max Z_ex={:.3}, bday MAE={:.4}) | P1B: Add {}/{} (1q, {:.1e}x), IC {}/{} (24b {:.1}x), Cheon {}/{} (slope {:.4}, 24b {:.1}x), Parity rho={:.4} bsgs={:.4} max|Z|={:.3} | P2: {}/{} verified, {}/6 beat neg-rho, {}/6 <1x sqrt(N) | P3: {}/{} wins verified, max Z_ex={:.3}, violations={}",
        wall_s,
        p1a_compliant_cells,
        p1a_rows.len(),
        p1a_max_z_excess,
        p1a_mean_abs_bday_err,
        add_verified,
        add_total,
        add_max_shatter,
        ic_verified,
        ic_total,
        ic_24b_shatter,
        cheon_verified,
        cheon_total,
        cheon_q_ols.slope,
        cheon_24b_shatter,
        parity_rho_mean_ratio,
        parity_bsgs_mean_ratio,
        parity_max_abs_z,
        p2.total_verified,
        p2.total_solves,
        p2.non_generic_beating_neg_rho,
        p2.non_generic_below_1x_sqrt_n,
        p3.total_verified_wins,
        p3.total_wins,
        p3.max_z_excess_shoup,
        p3.violating_cells_z_ge_2
    );

    (s, summary)
}

// ============================================================================
// 10. Unit Tests (Zero-Dep, Fast Release Verification)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_shoup_feistel_prp_exact_bijection() {
        for &n in &[257u64, 1009, 4099] {
            let oracle = ShoupOracle::new(n, 42, 0x1234_5678_9abc_def0 ^ n);
            let mut seen = vec![false; n as usize];
            for x in 0..n {
                let y = oracle.sigma(x);
                assert!(y < n);
                assert!(!seen[y as usize], "non-injective sigma at n={n}, x={x}");
                seen[y as usize] = true;
            }
            assert!(seen.iter().all(|&b| b));
        }
    }

    #[test]
    fn test_cold_curve_order_matches_exact_legendre_sum() {
        let mut rng = SplitMix64::new(7201);
        for &bits in &[12u32, 13] {
            let c = generate_cold_prime_curve(bits, &mut rng);
            let mut exact = (c.p as i64) + 1;
            for x in 0..c.p {
                let rhs = add_mod(
                    add_mod(mul_mod(mul_mod(x, x, c.p), x, c.p), mul_mod(c.a, x, c.p), c.p),
                    c.b,
                    c.p,
                );
                exact += legendre_symbol(rhs, c.p) as i64;
            }
            assert_eq!(c.n, exact as u64);
            assert!(c.is_on_curve(c.g));
            assert_eq!(c.scalar_mul(c.g, c.n), Point::Inf);
            assert_ne!(c.n, c.p);
        }
    }

    #[test]
    fn test_positive_controls_additive_ic_and_cheon() {
        let add = run_additive_control(&[16], 10, 7202);
        assert_eq!(add[0].verified, 10);
        assert_eq!(add[0].queries, 1);

        let ic = run_fp_star_ic_control(&[16], 3, 7203);
        assert_eq!(ic[0].verified, 3);

        let cheon = run_cheon_control(&[16], 1, 3, 7204, 7205);
        assert_eq!(cheon[0].verified, 3);
        assert_eq!((cheon[0].n - 1) % cheon[0].d, 0);
    }

    #[test]
    fn test_all_panel2_strategies_verify_exact_recovery() {
        let mut rng = SplitMix64::new(7206);
        let curve = generate_cold_prime_curve(14, &mut rng);
        let k = rng.gen_nonzero(curve.n);
        let q_pt = curve.scalar_mul(curve.g, k);
        for &strat in &Strategy::ALL_PANEL2 {
            let out = run_strategy(strat, &curve, q_pt, 16, 4, 4, 2, None, rng.next_u64());
            assert!(out.solved, "{:?} failed to solve", strat);
            assert!(out.verified, "{:?} failed verification", strat);
            assert_eq!(out.k_rec, k, "{:?} recovered wrong k", strat);
        }
    }

    #[test]
    fn test_panel3_bounded_budget_respects_query_cap() {
        let mut rng = SplitMix64::new(7207);
        let curve = generate_cold_prime_curve(12, &mut rng);
        let k = rng.gen_nonzero(curve.n);
        let q_pt = curve.scalar_mul(curve.g, k);
        let cap = 64u64;
        for &strat in &Strategy::ALL_PANEL3 {
            let out = run_strategy(strat, &curve, q_pt, 16, 4, 4, 2, Some(cap), rng.next_u64());
            assert!(out.ec_adds <= cap, "{:?} exceeded query cap", strat);
            if out.solved {
                assert!(out.verified && out.k_rec == k);
            }
        }
    }
}
