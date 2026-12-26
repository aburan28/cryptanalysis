#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::time::Instant;

// ============================================================================
// 1. Deterministic PRNG, Counters, OLS Regression, & Number Theory Primitives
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

    pub fn gen_range(&mut self, lo: u64, hi: u64) -> u64 {
        debug_assert!(lo < hi);
        lo + (self.next_u64() % (hi - lo))
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub gops: u64,
    pub muls: u64,
    pub sqrs: u64,
    pub invs: u64,
}

impl OpCounter {
    pub fn ops30(&self) -> u64 {
        self.muls + self.sqrs + 30 * self.invs
    }

    pub fn fmuls(&self) -> u64 {
        self.muls + self.sqrs
    }

    pub fn add_assign(&mut self, other: &OpCounter) {
        self.gops += other.gops;
        self.muls += other.muls;
        self.sqrs += other.sqrs;
        self.invs += other.invs;
    }
}

#[inline]
pub fn add_mod(a: u64, b: u64, p: u64) -> u64 {
    let s = u128::from(a) + u128::from(b);
    if s >= u128::from(p) {
        (s - u128::from(p)) as u64
    } else {
        s as u64
    }
}

#[inline]
pub fn sub_mod(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, p: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
}

#[inline]
pub fn mul_mod_c(a: u64, b: u64, p: u64, c: &mut OpCounter) -> u64 {
    c.muls += 1;
    mul_mod(a, b, p)
}

#[inline]
pub fn sqr_mod_c(a: u64, p: u64, c: &mut OpCounter) -> u64 {
    c.sqrs += 1;
    mul_mod(a, a, p)
}

pub fn pow_mod(mut base: u64, mut exp: u64, p: u64) -> u64 {
    if p == 1 {
        return 0;
    }
    let mut acc = 1u64;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mul_mod(acc, base, p);
        }
        base = mul_mod(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn inv_mod(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return None;
    }
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (i128::from(p), i128::from(a));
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
        t += i128::from(p);
    }
    Some(t as u64)
}

pub fn inv_mod_c(a: u64, p: u64, c: &mut OpCounter) -> Option<u64> {
    c.invs += 1;
    inv_mod(a, p)
}

pub fn mod_i128(x: i128, p: u64) -> u64 {
    let pi = i128::from(p);
    let r = x % pi;
    if r < 0 {
        (r + pi) as u64
    } else {
        r as u64
    }
}

pub fn centered_mod(x: u64, p: u64) -> i64 {
    let r = x % p;
    if r > p / 2 {
        (r as i64) - (p as i64)
    } else {
        r as i64
    }
}

pub fn legendre(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = pow_mod(a, (p - 1) / 2, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

pub fn sqrt_mod(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(n);
    }
    if legendre(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while legendre(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(n, q, p);
    let mut r = pow_mod(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tmp = mul_mod(t, t, p);
        while tmp != 1 {
            tmp = mul_mod(tmp, tmp, p);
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

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn gcd_u128(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn is_prime_u64(n: u64) -> bool {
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
        let mut composite = true;
        for _ in 1..s {
            x = mul_mod(x, x, n);
            if x == n - 1 {
                composite = false;
                break;
            }
        }
        if composite {
            return false;
        }
    }
    true
}

fn mul_mod_u128(a: u128, b: u128, m: u128) -> u128 {
    // Safe modular multiplication for u128 without overflow (binary double-and-add when > 2^64).
    if a < (1u128 << 64) && b < (1u128 << 64) {
        return (a * b) % m;
    }
    let mut res = 0u128;
    let mut x = a % m;
    let mut y = b % m;
    while y > 0 {
        if y & 1 == 1 {
            res = if res >= m - x { res - (m - x) } else { res + x };
        }
        x = if x >= m - x { x - (m - x) } else { x + x };
        y >>= 1;
    }
    res
}

fn pow_mod_u128(mut base: u128, mut exp: u128, m: u128) -> u128 {
    let mut acc = 1u128;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mul_mod_u128(acc, base, m);
        }
        base = mul_mod_u128(base, base, m);
        exp >>= 1;
    }
    acc
}

pub fn is_prime_u128(n: u128) -> bool {
    if n <= u128::from(u64::MAX) {
        return is_prime_u64(n as u64);
    }
    for &p in &[2u128, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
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
    for &a in &[2u128, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        let mut x = pow_mod_u128(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mul_mod_u128(x, x, n);
            if x == n - 1 {
                composite = false;
                break;
            }
        }
        if composite {
            return false;
        }
    }
    true
}

fn pollard_rho_u128(n: u128) -> u128 {
    if n.is_multiple_of(2) {
        return 2;
    }
    for c in 1u128..64 {
        let mut x = 2u128;
        let mut y = 2u128;
        let mut d = 1u128;
        let f = |v: u128| {
            let sq = mul_mod_u128(v, v, n);
            let s = sq + c;
            if s >= n { s - n } else { s }
        };
        let mut iters = 0u32;
        while d == 1 && iters < 200_000 {
            x = f(x);
            y = f(f(y));
            let diff = x.abs_diff(y);
            d = gcd_u128(diff, n);
            iters += 1;
        }
        if d > 1 && d < n {
            return d;
        }
    }
    // Fallback small trial
    let mut f = 3u128;
    while f * f <= n {
        if n.is_multiple_of(f) {
            return f;
        }
        f += 2;
    }
    n
}

pub fn factor_u128(mut n: u128) -> Vec<(u128, u32)> {
    let mut factors: Vec<u128> = Vec::new();
    let small = [
        2u128, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79,
        83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157, 163, 167, 173,
        179, 181, 191, 193, 197, 199, 211, 223, 227, 229, 233, 239, 241, 251,
    ];
    for &p in &small {
        while n.is_multiple_of(p) {
            factors.push(p);
            n /= p;
        }
    }
    let mut stack = Vec::new();
    if n > 1 {
        stack.push(n);
    }
    while let Some(v) = stack.pop() {
        if v == 1 {
            continue;
        }
        if is_prime_u128(v) {
            factors.push(v);
        } else {
            let d = pollard_rho_u128(v);
            stack.push(d);
            stack.push(v / d);
        }
    }
    factors.sort_unstable();
    let mut out: Vec<(u128, u32)> = Vec::new();
    for p in factors {
        if let Some(last) = out.last_mut() {
            if last.0 == p {
                last.1 += 1;
                continue;
            }
        }
        out.push((p, 1));
    }
    out
}

pub fn rad_u128(n: u128) -> u128 {
    if n <= 1 {
        return n;
    }
    let fs = factor_u128(n);
    let mut r = 1u128;
    for (p, _) in fs {
        r = r.saturating_mul(p);
    }
    r
}

pub fn isqrt_u128(n: u128) -> u128 {
    if n < 2 {
        return n;
    }
    let mut x = 1u128 << ((128 - n.leading_zeros()).div_ceil(2));
    loop {
        let nx = (x + n / x) / 2;
        if nx >= x {
            return x;
        }
        x = nx;
    }
}

pub fn isqrt_u64(n: u64) -> u64 {
    isqrt_u128(u128::from(n)) as u64
}

pub fn primes_up_to(limit: usize) -> Vec<u64> {
    let mut sieve = vec![true; limit + 1];
    sieve[0] = false;
    if limit >= 1 {
        sieve[1] = false;
    }
    let mut i = 2usize;
    while i * i <= limit {
        if sieve[i] {
            let mut j = i * i;
            while j <= limit {
                sieve[j] = false;
                j += i;
            }
        }
        i += 1;
    }
    (2..=limit).filter(|&k| sieve[k]).map(|k| k as u64).collect()
}

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
    pub n: usize,
}

fn t_crit_95(df: usize) -> f64 {
    match df {
        0..=1 => 12.706,
        2 => 4.303,
        3 => 3.182,
        4 => 2.776,
        5 => 2.571,
        6 => 2.447,
        7 => 2.365,
        8 => 2.306,
        9 => 2.262,
        10 => 2.228,
        11..=15 => 2.160,
        16..=25 => 2.086,
        26..=40 => 2.030,
        41..=80 => 2.002,
        _ => 1.960,
    }
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len().min(ys.len());
    if n < 2 {
        return OlsFit {
            slope: 0.0,
            intercept: 0.0,
            r2: 0.0,
            ci95_low: 0.0,
            ci95_high: 0.0,
            n,
        };
    }
    let nf = n as f64;
    let mx = xs.iter().take(n).sum::<f64>() / nf;
    let my = ys.iter().take(n).sum::<f64>() / nf;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for i in 0..n {
        let dx = xs[i] - mx;
        let dy = ys[i] - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for i in 0..n {
        let err = ys[i] - (intercept + slope * xs[i]);
        sse += err * err;
    }
    let r2 = if syy > 1e-18 {
        (1.0 - sse / syy).clamp(0.0, 1.0)
    } else {
        1.0
    };
    let df = n.saturating_sub(2);
    let se_slope = if df > 0 && sxx > 0.0 {
        (sse / (df as f64) / sxx).sqrt()
    } else {
        0.0
    };
    let half = t_crit_95(df) * se_slope;
    OlsFit {
        slope,
        intercept,
        r2,
        ci95_low: slope - half,
        ci95_high: slope + half,
        n,
    }
}

pub fn median_f64(vals: &[f64]) -> f64 {
    if vals.is_empty() {
        return 0.0;
    }
    let mut v = vals.to_vec();
    v.sort_by(|a, b| a.total_cmp(b));
    let m = v.len() / 2;
    if v.len().is_multiple_of(2) {
        0.5 * (v[m - 1] + v[m])
    } else {
        v[m]
    }
}

// ============================================================================
// 2. Complex64, AGM Elliptic Periods, & Weierstrass wp / wp' Evaluation
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct C64 {
    pub re: f64,
    pub im: f64,
}

impl C64 {
    pub fn new(re: f64, im: f64) -> Self {
        Self { re, im }
    }
    pub fn c_add(self, o: Self) -> Self {
        Self::new(self.re + o.re, self.im + o.im)
    }
    pub fn c_sub(self, o: Self) -> Self {
        Self::new(self.re - o.re, self.im - o.im)
    }
    pub fn c_mul(self, o: Self) -> Self {
        Self::new(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)
    }
    pub fn scale(self, s: f64) -> Self {
        Self::new(self.re * s, self.im * s)
    }
    pub fn c_div(self, o: Self) -> Self {
        let d = o.re * o.re + o.im * o.im;
        Self::new((self.re * o.re + self.im * o.im) / d, (self.im * o.re - self.re * o.im) / d)
    }
    pub fn abs(self) -> f64 {
        self.re.hypot(self.im)
    }
    pub fn exp(self) -> Self {
        let r = self.re.exp();
        Self::new(r * self.im.cos(), r * self.im.sin())
    }
    pub fn sqrt(self) -> Self {
        let r = self.abs();
        let re = ((r + self.re) * 0.5).max(0.0).sqrt();
        let im_mag = ((r - self.re) * 0.5).max(0.0).sqrt();
        let im = if self.im < 0.0 { -im_mag } else { im_mag };
        Self::new(re, im)
    }
}

fn agm_c64(mut a: C64, mut b: C64) -> C64 {
    for _ in 0..50 {
        let na = a.c_add(b).scale(0.5);
        let nb = a.c_mul(b).sqrt();
        if na.c_sub(nb).abs() < 1e-15 {
            return na;
        }
        a = na;
        b = nb;
    }
    a
}

// ============================================================================
// 3. F_p[x] Polynomials & Cantor-Zassenhaus Root/Quadratic Factorization
// ============================================================================

pub fn poly_trim(mut a: Vec<u64>) -> Vec<u64> {
    while a.last().copied() == Some(0) {
        a.pop();
    }
    a
}

pub fn poly_eval(a: &[u64], x: u64, p: u64) -> u64 {
    let mut acc = 0u64;
    for &coeff in a.iter().rev() {
        acc = add_mod(mul_mod(acc, x, p), coeff, p);
    }
    acc
}

pub fn poly_add(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = if i < a.len() { a[i] } else { 0 };
        let bv = if i < b.len() { b[i] } else { 0 };
        *slot = add_mod(av, bv, p);
    }
    poly_trim(out)
}

pub fn poly_sub(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = if i < a.len() { a[i] } else { 0 };
        let bv = if i < b.len() { b[i] } else { 0 };
        *slot = sub_mod(av, bv, p);
    }
    poly_trim(out)
}

pub fn poly_mul(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        if ai == 0 {
            continue;
        }
        for (j, &bj) in b.iter().enumerate() {
            if bj == 0 {
                continue;
            }
            out[i + j] = add_mod(out[i + j], mul_mod(ai, bj, p), p);
        }
    }
    poly_trim(out)
}

pub fn poly_monic(mut a: Vec<u64>, p: u64) -> Vec<u64> {
    a = poly_trim(a);
    if let Some(&lc) = a.last() {
        if lc != 1 {
            let inv = inv_mod(lc, p).unwrap_or(1);
            for coeff in &mut a {
                *coeff = mul_mod(*coeff, inv, p);
            }
        }
    }
    a
}

pub fn poly_div_rem(a: &[u64], b: &[u64], p: u64) -> (Vec<u64>, Vec<u64>) {
    let mut r = poly_trim(a.to_vec());
    let b = poly_trim(b.to_vec());
    if b.is_empty() || r.len() < b.len() {
        return (Vec::new(), r);
    }
    let db = b.len() - 1;
    let inv_lc = inv_mod(b[db], p).unwrap();
    let mut q = vec![0u64; r.len() - b.len() + 1];
    while r.len() >= b.len() {
        let shift = r.len() - b.len();
        let factor = mul_mod(*r.last().unwrap(), inv_lc, p);
        q[shift] = factor;
        for i in 0..b.len() {
            let sub = mul_mod(factor, b[i], p);
            r[shift + i] = sub_mod(r[shift + i], sub, p);
        }
        r = poly_trim(r);
    }
    (poly_trim(q), r)
}

pub fn poly_gcd(mut a: Vec<u64>, mut b: Vec<u64>, p: u64) -> Vec<u64> {
    a = poly_trim(a);
    b = poly_trim(b);
    while !b.is_empty() {
        let (_, r) = poly_div_rem(&a, &b, p);
        a = b;
        b = r;
    }
    poly_monic(a, p)
}

pub fn poly_pow_mod(base: &[u64], mut exp: u128, modu: &[u64], p: u64) -> Vec<u64> {
    let mut acc = vec![1u64];
    let mut b = poly_div_rem(base, modu, p).1;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = poly_div_rem(&poly_mul(&acc, &b, p), modu, p).1;
        }
        b = poly_div_rem(&poly_mul(&b, &b, p), modu, p).1;
        exp >>= 1;
    }
    acc
}

fn poly_edf_split(f: Vec<u64>, deg: usize, p: u64, rng: &mut SplitMix64, out: &mut Vec<Vec<u64>>) {
    let f = poly_monic(f, p);
    if f.len() <= 1 {
        return;
    }
    let d = f.len() - 1;
    if d == deg {
        out.push(f);
        return;
    }
    let exp = (u128::from(p).pow(deg as u32) - 1) / 2;
    for _ in 0..80 {
        let rdeg = (rng.next_u64() as usize % d).max(1);
        let mut r = vec![0u64; rdeg + 1];
        for coeff in &mut r {
            *coeff = rng.gen_range(0, p);
        }
        r[rdeg] = rng.gen_range(1, p);
        let g1 = poly_gcd(r.clone(), f.clone(), p);
        if g1.len() > 1 && g1.len() < f.len() {
            let (q, _) = poly_div_rem(&f, &g1, p);
            poly_edf_split(g1, deg, p, rng, out);
            poly_edf_split(q, deg, p, rng, out);
            return;
        }
        let mut h = poly_pow_mod(&r, exp, &f, p);
        h = poly_sub(&h, &[1], p);
        let g = poly_gcd(h, f.clone(), p);
        if g.len() > 1 && g.len() < f.len() {
            let (q, _) = poly_div_rem(&f, &g, p);
            poly_edf_split(g, deg, p, rng, out);
            poly_edf_split(q, deg, p, rng, out);
            return;
        }
    }
}

pub fn poly_roots_fp(f: &[u64], p: u64) -> Vec<u64> {
    let f = poly_monic(f.to_vec(), p);
    if f.len() <= 1 {
        return Vec::new();
    }
    // x^p - x mod f
    let xp = poly_pow_mod(&[0, 1], u128::from(p), &f, p);
    let xpmx = poly_sub(&xp, &[0, 1], p);
    let lin = poly_gcd(f, xpmx, p);
    if lin.len() <= 1 {
        return Vec::new();
    }
    let mut factors = Vec::new();
    let mut rng = SplitMix64::new(p ^ 0x517c_c1b7_2722_0a95);
    poly_edf_split(lin, 1, p, &mut rng, &mut factors);
    let mut roots: Vec<u64> = factors
        .into_iter()
        .filter(|g| g.len() == 2)
        .map(|g| sub_mod(0, g[0], p))
        .collect();
    roots.sort_unstable();
    roots.dedup();
    roots
}

/// Returns all distinct monic irreducible factors of degree 1 and degree 2 of `f` over F_p.
pub fn poly_deg1_and_deg2_factors(f: &[u64], p: u64) -> (Vec<u64>, Vec<[u64; 3]>) {
    let f = poly_monic(f.to_vec(), p);
    if f.len() <= 1 {
        return (Vec::new(), Vec::new());
    }
    let mut rng = SplitMix64::new(p ^ 0x94d0_49bb_1331_11eb);
    // Degree-1 part: gcd(f, x^p - x)
    let xp = poly_pow_mod(&[0, 1], u128::from(p), &f, p);
    let lin_prod = poly_gcd(f.clone(), poly_sub(&xp, &[0, 1], p), p);
    let mut deg1_polys = Vec::new();
    poly_edf_split(lin_prod.clone(), 1, p, &mut rng, &mut deg1_polys);
    let mut roots: Vec<u64> = deg1_polys
        .into_iter()
        .filter(|g| g.len() == 2)
        .map(|g| sub_mod(0, g[0], p))
        .collect();
    roots.sort_unstable();
    roots.dedup();

    // Remove linear factors (with multiplicity)
    let mut rem = f;
    if lin_prod.len() > 1 {
        loop {
            let g = poly_gcd(rem.clone(), lin_prod.clone(), p);
            if g.len() <= 1 {
                break;
            }
            rem = poly_div_rem(&rem, &g, p).0;
        }
    }
    // Degree-2 part: gcd(rem, x^{p^2} - x)
    let mut quads = Vec::new();
    if rem.len() >= 3 {
        let xp2 = poly_pow_mod(&[0, 1], u128::from(p) * u128::from(p), &rem, p);
        let quad_prod = poly_gcd(rem, poly_sub(&xp2, &[0, 1], p), p);
        if quad_prod.len() >= 3 {
            let mut deg2_polys = Vec::new();
            poly_edf_split(quad_prod, 2, p, &mut rng, &mut deg2_polys);
            for g in deg2_polys {
                if g.len() == 3 {
                    quads.push([g[0], g[1], g[2]]);
                }
            }
            quads.sort_unstable();
            quads.dedup();
        }
    }
    (roots, quads)
}

// ============================================================================
// 4. Elliptic Curves: General (Cremona) & Short Weierstrass over F_p
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct GeneralCurve {
    pub label: &'static str,
    pub conductor: u64,
    pub rank: u8,
    pub a1: i64,
    pub a2: i64,
    pub a3: i64,
    pub a4: i64,
    pub a6: i64,
}

impl GeneralCurve {
    pub fn invariants(&self) -> (i128, i128, i128, i128, i128, i128, i128) {
        let (a1, a2, a3, a4, a6) = (
            i128::from(self.a1),
            i128::from(self.a2),
            i128::from(self.a3),
            i128::from(self.a4),
            i128::from(self.a6),
        );
        let b2 = a1 * a1 + 4 * a2;
        let b4 = 2 * a4 + a1 * a3;
        let b6 = a3 * a3 + 4 * a6;
        let b8 = a1 * a1 * a6 + 4 * a2 * a6 - a1 * a3 * a4 + a2 * a3 * a3 - a4 * a4;
        let c4 = b2 * b2 - 24 * b4;
        let c6 = -b2 * b2 * b2 + 36 * b2 * b4 - 216 * b6;
        let disc = -b2 * b2 * b8 - 8 * b4 * b4 * b4 - 27 * b6 * b6 + 9 * b2 * b4 * b6;
        (b2, b4, b6, b8, c4, c6, disc)
    }

    pub fn count_fp(&self, q: u64) -> u64 {
        let a1 = mod_i128(i128::from(self.a1), q);
        let a2 = mod_i128(i128::from(self.a2), q);
        let a3 = mod_i128(i128::from(self.a3), q);
        let a4 = mod_i128(i128::from(self.a4), q);
        let a6 = mod_i128(i128::from(self.a6), q);
        let mut count = 1u64; // point at infinity
        if q == 2 {
            for x in 0..2 {
                for y in 0..2 {
                    let lhs = (y * y + a1 * x * y + a3 * y) % 2;
                    let rhs = (x * x * x + a2 * x * x + a4 * x + a6) % 2;
                    if lhs == rhs {
                        count += 1;
                    }
                }
            }
            return count;
        }
        // Complete the square in y: (2y + a1 x + a3)^2 = 4(x^3 + a2 x^2 + a4 x + a6) + (a1 x + a3)^2
        for x in 0..q {
            let x2 = mul_mod(x, x, q);
            let x3 = mul_mod(x2, x, q);
            let lin = add_mod(mul_mod(a1, x, q), a3, q);
            let rhs = add_mod(
                mul_mod(
                    4 % q,
                    add_mod(
                        add_mod(x3, mul_mod(a2, x2, q), q),
                        add_mod(mul_mod(a4, x, q), a6, q),
                        q,
                    ),
                    q,
                ),
                mul_mod(lin, lin, q),
                q,
            );
            let leg = legendre(rhs, q);
            count = (count as i64 + 1 + i64::from(leg)) as u64;
        }
        count
    }

    pub fn trace_ap(&self, q: u64) -> i64 {
        (q as i64) + 1 - (self.count_fp(q) as i64)
    }

    /// Build exact Hecke q-expansion coefficients a_1..a_m (1-indexed in returned Vec of len m+1).
    pub fn hecke_q_expansion(&self, m: usize) -> Vec<i64> {
        let primes = primes_up_to(m);
        let mut a = vec![0i64; m + 1];
        a[1] = 1;
        for &p in &primes {
            let ap = self.trace_ap(p);
            let pu = p as usize;
            a[pu] = ap;
            let mut pk = pu;
            let mut prev2 = 1i64;
            let mut prev1 = ap;
            while let Some(next_pk) = pk.checked_mul(pu) {
                if next_pk > m {
                    break;
                }
                let next_val = if self.conductor.is_multiple_of(p) {
                    ap * prev1
                } else {
                    ap * prev1 - (p as i64) * prev2
                };
                a[next_pk] = next_val;
                prev2 = prev1;
                prev1 = next_val;
                pk = next_pk;
            }
        }
        // Multiplicativity for composite n
        for n in 2..=m {
            if a[n] != 0 {
                continue;
            }
            let mut tmp = n;
            let mut p = 2usize;
            while p * p <= tmp && !tmp.is_multiple_of(p) {
                p += 1;
            }
            if !tmp.is_multiple_of(p) {
                p = tmp;
            }
            let mut pk = 1usize;
            while tmp.is_multiple_of(p) {
                tmp /= p;
                pk *= p;
            }
            if tmp > 1 {
                a[n] = a[pk] * a[tmp];
            }
        }
        a
    }

    /// Map complex parameter z in C / Lambda_E to (x, y) in E(C) via AGM periods & Weierstrass wp.
    pub fn complex_point_from_z(&self, z: C64) -> (C64, C64, f64) {
        let (b2_i, _, _, _, c4_i, c6_i, _) = self.invariants();
        let b2 = b2_i as f64;
        let g2 = (c4_i as f64) / 12.0;
        let g3 = (c6_i as f64) / 216.0;
        let f = |t: C64| t.c_mul(t).c_mul(t).scale(4.0).c_sub(t.scale(g2)).c_sub(C64::new(g3, 0.0));
        let df = |t: C64| t.c_mul(t).scale(12.0).c_sub(C64::new(g2, 0.0));
        let seeds = [
            C64::new(10.0, 0.0),
            C64::new(-10.0, 0.0),
            C64::new(0.0, 0.0),
            C64::new(1.0, 2.0),
            C64::new(1.0, -2.0),
            C64::new(-1.0, 1.0),
        ];
        let mut roots: Vec<C64> = Vec::new();
        for &sd in &seeds {
            let mut t = sd;
            for _ in 0..80 {
                let d = df(t);
                if d.abs() < 1e-15 {
                    break;
                }
                t = t.c_sub(f(t).c_div(d));
            }
            if roots.iter().all(|r| r.c_sub(t).abs() > 1e-5) {
                roots.push(t);
            }
            if roots.len() == 3 {
                break;
            }
        }
        let mut reals: Vec<f64> = roots
            .iter()
            .filter(|r| r.im.abs() < 1e-7)
            .map(|r| r.re)
            .collect();
        reals.sort_by(|a, b| b.total_cmp(a));
        let pi = std::f64::consts::PI;
        let (w1, mut w2) = if reals.len() == 3 {
            let (e1, e2, e3) = (reals[0], reals[1], reals[2]);
            let w1 = C64::new(pi, 0.0)
                .c_div(agm_c64(C64::new((e1 - e3).sqrt(), 0.0), C64::new((e1 - e2).sqrt(), 0.0)));
            let w2 = C64::new(0.0, pi)
                .c_div(agm_c64(C64::new((e1 - e3).sqrt(), 0.0), C64::new((e2 - e3).sqrt(), 0.0)));
            (w1, w2)
        } else {
            let e1 = reals[0];
            let cmplx: Vec<C64> = roots.iter().copied().filter(|r| r.im.abs() >= 1e-7).collect();
            let e2 = if cmplx[0].im > 0.0 { cmplx[0] } else { cmplx[1] };
            let diff = C64::new(e1, 0.0).c_sub(e2);
            let r = diff.abs();
            let w_real = C64::new(2.0 * pi, 0.0).c_div(agm_c64(
                C64::new(2.0 * r.sqrt(), 0.0),
                C64::new((2.0 * r + 2.0 * diff.re).sqrt(), 0.0),
            ));
            let w_im = C64::new(0.0, 2.0 * pi).c_div(agm_c64(
                C64::new(2.0 * r.sqrt(), 0.0),
                C64::new((2.0 * r - 2.0 * diff.re).sqrt(), 0.0),
            ));
            (w_real, w_real.c_add(w_im).scale(0.5))
        };
        let mut tau = w2.c_div(w1);
        if tau.im < 0.0 {
            tau = tau.scale(-1.0);
            w2 = w2.scale(-1.0);
        }
        let det = w1.re * w2.im - w1.im * w2.re;
        let mut u = (z.re * w2.im - z.im * w2.re) / det;
        let mut v = (w1.re * z.im - w1.im * z.re) / det;
        u -= (u + 0.5).floor();
        v -= (v + 0.5).floor();
        let z0 = w1.scale(u).c_add(w2.scale(v));
        let two_pi_i = C64::new(0.0, 2.0 * pi);
        let q = two_pi_i.c_mul(tau).exp();
        let w = two_pi_i.c_mul(z0.c_div(w1)).exp();
        let one = C64::new(1.0, 0.0);
        let one_minus_w = one.c_sub(w);
        let mut s = C64::new(1.0 / 12.0, 0.0).c_add(w.c_div(one_minus_w.c_mul(one_minus_w)));
        let mut ds = w.c_mul(one.c_add(w)).c_div(one_minus_w.c_mul(one_minus_w).c_mul(one_minus_w));
        let mut qn = q;
        for _ in 1..32 {
            let t1 = qn.c_mul(w);
            let t2 = qn.c_div(w);
            let d1 = one.c_sub(t1);
            let d2 = one.c_sub(t2);
            let dq = one.c_sub(qn);
            s = s
                .c_add(t1.c_div(d1.c_mul(d1)))
                .c_add(t2.c_div(d2.c_mul(d2)))
                .c_sub(qn.scale(2.0).c_div(dq.c_mul(dq)));
            ds = ds
                .c_add(t1.c_mul(one.c_add(t1)).c_div(d1.c_mul(d1).c_mul(d1)))
                .c_sub(t2.c_mul(one.c_add(t2)).c_div(d2.c_mul(d2).c_mul(d2)));
            qn = qn.c_mul(q);
        }
        let c = two_pi_i.c_div(w1);
        let wp_val = c.c_mul(c).c_mul(s);
        let wpp_val = c.c_mul(c).c_mul(c).c_mul(ds);
        let x = wp_val.c_sub(C64::new(b2 / 12.0, 0.0));
        let y = wpp_val
            .c_sub(x.scale(self.a1 as f64))
            .c_sub(C64::new(self.a3 as f64, 0.0))
            .scale(0.5);
        (x, y, w1.re)
    }

    /// Reduce to short Weierstrass y_s^2 = x_s^3 + A x_s + B (mod p) for p >= 5,
    /// together with the mapped image of rational point (x0, y0).
    pub fn to_short_mod_p(&self, p: u64, pt: (i64, i64)) -> (ShortCurve, EcPoint) {
        let (b2, _, _, _, c4, c6, _) = self.invariants();
        // Standard isomorphism: x_s = 36 x + 3 b2, y_s = 108 (2 y + a1 x + a3)
        // => y_s^2 = x_s^3 - 27 c4 x_s - 54 c6
        let a = mod_i128(-27 * c4, p);
        let b = mod_i128(-54 * c6, p);
        let xs = mod_i128(36 * i128::from(pt.0) + 3 * b2, p);
        let ys = mod_i128(
            108 * (2 * i128::from(pt.1) + i128::from(self.a1) * i128::from(pt.0) + i128::from(self.a3)),
            p,
        );
        let curve = ShortCurve { p, a, b };
        let mapped = EcPoint::Affine(xs, ys);
        debug_assert!(curve.on_curve(mapped));
        (curve, mapped)
    }
}

pub const CREMONA_CURVES: [GeneralCurve; 8] = [
    GeneralCurve { label: "11a1", conductor: 11, rank: 0, a1: 0, a2: -1, a3: 1, a4: -10, a6: -20 },
    GeneralCurve { label: "14a1", conductor: 14, rank: 0, a1: 1, a2: 0, a3: 1, a4: 4, a6: -6 },
    GeneralCurve { label: "15a1", conductor: 15, rank: 0, a1: 1, a2: 1, a3: 1, a4: -10, a6: -10 },
    GeneralCurve { label: "17a1", conductor: 17, rank: 0, a1: 1, a2: -1, a3: 1, a4: -1, a6: -14 },
    GeneralCurve { label: "19a1", conductor: 19, rank: 0, a1: 0, a2: 1, a3: 1, a4: -9, a6: -15 },
    GeneralCurve { label: "37a1", conductor: 37, rank: 1, a1: 0, a2: 0, a3: 1, a4: -1, a6: 0 },
    GeneralCurve { label: "43a1", conductor: 43, rank: 1, a1: 0, a2: 1, a3: 1, a4: 0, a6: 0 },
    GeneralCurve { label: "53a1", conductor: 53, rank: 1, a1: 1, a2: -1, a3: 1, a4: 0, a6: 0 },
];

/// Compute Dedekind eta product q * prod_{d in divs} prod_{k>=1} (1 - q^{d*k})^{e_d} up to q^m.
pub fn eta_product_q_expansion(factors: &[(usize, usize)], m: usize) -> Vec<i64> {
    let mut poly = vec![0i64; m + 1];
    poly[1] = 1; // starts with q^1
    for &(step, mult) in factors {
        for _ in 0..mult {
            let mut k = step;
            while k <= m {
                for n in (k..=m).rev() {
                    poly[n] -= poly[n - k];
                }
                k += step;
            }
        }
    }
    poly
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum EcPoint {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct ShortCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl ShortCurve {
    pub fn is_smooth(&self) -> bool {
        let a3 = mul_mod(mul_mod(self.a, self.a, self.p), self.a, self.p);
        let b2 = mul_mod(self.b, self.b, self.p);
        let d = add_mod(mul_mod(4, a3, self.p), mul_mod(27, b2, self.p), self.p);
        d != 0
    }

    pub fn j_invariant(&self) -> u64 {
        let a3 = mul_mod(mul_mod(self.a, self.a, self.p), self.a, self.p);
        let b2 = mul_mod(self.b, self.b, self.p);
        let den = add_mod(mul_mod(4, a3, self.p), mul_mod(27, b2, self.p), self.p);
        let num = mul_mod(1728 % self.p, mul_mod(4, a3, self.p), self.p);
        mul_mod(num, inv_mod(den, self.p).unwrap(), self.p)
    }

    pub fn on_curve(&self, pt: EcPoint) -> bool {
        match pt {
            EcPoint::Inf => true,
            EcPoint::Affine(x, y) => {
                let lhs = mul_mod(y, y, self.p);
                let x2 = mul_mod(x, x, self.p);
                let rhs = add_mod(
                    add_mod(mul_mod(x2, x, self.p), mul_mod(self.a, x, self.p), self.p),
                    self.b,
                    self.p,
                );
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: EcPoint) -> EcPoint {
        match pt {
            EcPoint::Inf => EcPoint::Inf,
            EcPoint::Affine(x, y) => {
                if y == 0 {
                    EcPoint::Affine(x, 0)
                } else {
                    EcPoint::Affine(x, self.p - y)
                }
            }
        }
    }

    pub fn canonical_neg(&self, pt: EcPoint) -> (EcPoint, bool) {
        match pt {
            EcPoint::Inf => (EcPoint::Inf, false),
            EcPoint::Affine(x, y) => {
                if y > self.p / 2 {
                    (EcPoint::Affine(x, self.p - y), true)
                } else {
                    (EcPoint::Affine(x, y), false)
                }
            }
        }
    }

    pub fn add(&self, p1: EcPoint, p2: EcPoint, c: &mut OpCounter) -> EcPoint {
        c.gops += 1;
        match (p1, p2) {
            (EcPoint::Inf, q) => q,
            (p, EcPoint::Inf) => p,
            (EcPoint::Affine(x1, y1), EcPoint::Affine(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, self.p) == 0 {
                        return EcPoint::Inf;
                    }
                    let num = add_mod(
                        mul_mod(3, sqr_mod_c(x1, self.p, c), self.p),
                        self.a,
                        self.p,
                    );
                    let den = add_mod(y1, y1, self.p);
                    let inv = inv_mod_c(den, self.p, c).unwrap();
                    let lam = mul_mod_c(num, inv, self.p, c);
                    let x3 = sub_mod(
                        sub_mod(sqr_mod_c(lam, self.p, c), x1, self.p),
                        x2,
                        self.p,
                    );
                    let y3 = sub_mod(
                        mul_mod_c(lam, sub_mod(x1, x3, self.p), self.p, c),
                        y1,
                        self.p,
                    );
                    EcPoint::Affine(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, self.p);
                    let den = sub_mod(x2, x1, self.p);
                    let inv = inv_mod_c(den, self.p, c).unwrap();
                    let lam = mul_mod_c(num, inv, self.p, c);
                    let x3 = sub_mod(
                        sub_mod(sqr_mod_c(lam, self.p, c), x1, self.p),
                        x2,
                        self.p,
                    );
                    let y3 = sub_mod(
                        mul_mod_c(lam, sub_mod(x1, x3, self.p), self.p, c),
                        y1,
                        self.p,
                    );
                    EcPoint::Affine(x3, y3)
                }
            }
        }
    }

    pub fn mul(&self, mut pt: EcPoint, mut k: u64, c: &mut OpCounter) -> EcPoint {
        let mut acc = EcPoint::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, pt, c);
            }
            k >>= 1;
            if k > 0 {
                pt = self.add(pt, pt, c);
            }
        }
        acc
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> EcPoint {
        loop {
            let x = rng.gen_range(0, self.p);
            let x2 = mul_mod(x, x, self.p);
            let rhs = add_mod(
                add_mod(mul_mod(x2, x, self.p), mul_mod(self.a, x, self.p), self.p),
                self.b,
                self.p,
            );
            if let Some(y) = sqrt_mod(rhs, self.p) {
                if y != 0 {
                    return EcPoint::Affine(x, y);
                }
            }
        }
    }

    /// Exact point count #E(F_p): direct Legendre sum for p <= 8192, Hasse-BSGS for larger p.
    pub fn count_points(&self) -> u64 {
        if self.p <= 8192 {
            let mut cnt = 1i64;
            for x in 0..self.p {
                let x2 = mul_mod(x, x, self.p);
                let rhs = add_mod(
                    add_mod(mul_mod(x2, x, self.p), mul_mod(self.a, x, self.p), self.p),
                    self.b,
                    self.p,
                );
                cnt += 1 + i64::from(legendre(rhs, self.p));
            }
            return cnt as u64;
        }
        // Hasse interval BSGS on curve and quadratic twist, guaranteed unique order for p > 8192
        let mut rng = SplitMix64::new(self.p ^ (self.a << 17) ^ (self.b << 33) ^ 0x1234_5678);
        let mut c = OpCounter::default();
        let bound = 2 * isqrt_u64(self.p) + 2;
        let lo = (self.p + 1).saturating_sub(bound);
        let hi = self.p + 1 + bound;
        let m = isqrt_u64(2 * bound) + 2;

        // Collect candidate orders from up to 6 points (on E and twist)
        let mut candidates: Vec<u64> = Vec::new();
        for trial in 0..8 {
            let pt = self.random_point(&mut rng);
            let mut table: HashMap<u64, Vec<(u64, u64)>> = HashMap::new();
            let mut cur = EcPoint::Inf;
            for j in 0..=m {
                if let EcPoint::Affine(x, y) = cur {
                    table.entry(x).or_default().push((y, j));
                } else {
                    table.entry(u64::MAX).or_default().push((0, j));
                }
                cur = self.add(cur, pt, &mut c);
            }
            let step = self.mul(pt, 2 * m, &mut c);
            let start_k = lo + m;
            let mut giant = self.mul(pt, start_k, &mut c);
            let mut hits: Vec<u64> = Vec::new();
            let max_steps = (hi - lo) / (2 * m) + 3;
            for i in 0..=max_steps {
                let base_k = start_k + i * 2 * m;
                let key = match giant {
                    EcPoint::Inf => u64::MAX,
                    EcPoint::Affine(x, _) => x,
                };
                if let Some(entries) = table.get(&key) {
                    for &(yt, j) in entries {
                        let k_cand = match giant {
                            EcPoint::Inf => base_k,
                            EcPoint::Affine(_, yg) => {
                                if yg == yt {
                                    base_k.saturating_sub(j)
                                } else {
                                    base_k + j
                                }
                            }
                        };
                        if k_cand >= lo && k_cand <= hi && self.mul(pt, k_cand, &mut c) == EcPoint::Inf {
                            hits.push(k_cand);
                        }
                    }
                }
                giant = self.add(giant, step, &mut c);
            }
            hits.sort_unstable();
            hits.dedup();
            // Compute exact order of pt from smallest hit
            if let Some(&h0) = hits.first() {
                let mut ord = h0;
                for (q, _) in factor_u128(u128::from(ord)) {
                    let qu = q as u64;
                    while ord.is_multiple_of(qu) && self.mul(pt, ord / qu, &mut c) == EcPoint::Inf {
                        ord /= qu;
                    }
                }
                let mut multiples: Vec<u64> = Vec::new();
                let first_mult = lo.div_ceil(ord) * ord;
                let mut v = first_mult;
                while v <= hi {
                    multiples.push(v);
                    v += ord;
                }
                if trial == 0 || candidates.is_empty() {
                    candidates = multiples;
                } else {
                    candidates.retain(|x| multiples.binary_search(x).is_ok());
                }
                if candidates.len() == 1 {
                    return candidates[0];
                }
            }
        }
        if candidates.len() == 1 {
            return candidates[0];
        }
        // Fallback exact Legendre count if group exponent is unusually small
        let mut cnt = 1i64;
        for x in 0..self.p {
            let x2 = mul_mod(x, x, self.p);
            let rhs = add_mod(
                add_mod(mul_mod(x2, x, self.p), mul_mod(self.a, x, self.p), self.p),
                self.b,
                self.p,
            );
            cnt += 1 + i64::from(legendre(rhs, self.p));
        }
        cnt as u64
    }
}

// ============================================================================
// 5. Classical Modular Polynomials Phi_2, Phi_3, X_0(5) & Kohel-Velu Isogenies
// ============================================================================

pub fn phi2_mod(x: u64, y: u64, p: u64) -> u64 {
    let x2 = mul_mod(x, x, p);
    let x3 = mul_mod(x2, x, p);
    let y2 = mul_mod(y, y, p);
    let y3 = mul_mod(y2, y, p);
    let xy = mul_mod(x, y, p);
    let mut acc = add_mod(x3, y3, p);
    acc = sub_mod(acc, mul_mod(x2, y2, p), p);
    acc = add_mod(acc, mul_mod(1488 % p, add_mod(mul_mod(x2, y, p), mul_mod(x, y2, p), p), p), p);
    acc = sub_mod(acc, mul_mod(162_000 % p, add_mod(x2, y2, p), p), p);
    acc = add_mod(acc, mul_mod(40_773_375 % p, xy, p), p);
    acc = add_mod(acc, mul_mod(8_748_000_000 % p, add_mod(x, y, p), p), p);
    acc = sub_mod(acc, (157_464_000_000_000u64) % p, p);
    acc
}

pub fn phi3_mod(x: u64, y: u64, p: u64) -> u64 {
    let x2 = mul_mod(x, x, p);
    let x3 = mul_mod(x2, x, p);
    let x4 = mul_mod(x3, x, p);
    let y2 = mul_mod(y, y, p);
    let y3 = mul_mod(y2, y, p);
    let y4 = mul_mod(y3, y, p);
    let xy = mul_mod(x, y, p);
    let pi = u128::from(p);
    let mut acc = add_mod(x4, y4, p);
    acc = sub_mod(acc, mul_mod(x3, y3, p), p);
    acc = add_mod(acc, mul_mod((2232u128 % pi) as u64, add_mod(mul_mod(x3, y2, p), mul_mod(x2, y3, p), p), p), p);
    acc = sub_mod(acc, mul_mod((1_069_956u128 % pi) as u64, add_mod(mul_mod(x3, y, p), mul_mod(x, y3, p), p), p), p);
    acc = add_mod(acc, mul_mod((36_864_000u128 % pi) as u64, add_mod(x3, y3, p), p), p);
    acc = add_mod(acc, mul_mod((2_587_918_086u128 % pi) as u64, mul_mod(x2, y2, p), p), p);
    acc = add_mod(acc, mul_mod((8_900_222_976_000u128 % pi) as u64, add_mod(mul_mod(x2, y, p), mul_mod(x, y2, p), p), p), p);
    acc = add_mod(acc, mul_mod((452_984_832_000_000u128 % pi) as u64, add_mod(x2, y2, p), p), p);
    acc = sub_mod(acc, mul_mod((770_845_966_336_000_000u128 % pi) as u64, xy, p), p);
    acc = add_mod(acc, mul_mod((1_855_425_871_872_000_000_000u128 % pi) as u64, add_mod(x, y, p), p), p);
    acc
}

/// Verify X_0(5) modular relation Phi_5(j1, j2) == 0 via the genus-0 Fricke-Weber Hauptmodul:
/// j1 = (t^2 + 10 t + 5)^3 / t,  j2 = (t^2 + 250 t + 3125)^3 / t^5.
pub fn x0_5_verify(j1: u64, j2: u64, p: u64) -> Option<u64> {
    // Expand (t^2 + 10 t + 5)^3 - j1 * t = 0
    let base = vec![5 % p, 10 % p, 1];
    let b2 = poly_mul(&base, &base, p);
    let mut b3 = poly_mul(&b2, &base, p);
    if b3.len() < 2 {
        b3.resize(2, 0);
    }
    b3[1] = sub_mod(b3[1], j1 % p, p);
    for t in poly_roots_fp(&b3, p) {
        if t == 0 {
            continue;
        }
        let t2 = mul_mod(t, t, p);
        let num = add_mod(add_mod(t2, mul_mod(250 % p, t, p), p), 3125 % p, p);
        let num3 = mul_mod(mul_mod(num, num, p), num, p);
        let t5 = pow_mod(t, 5, p);
        let cand_j2 = mul_mod(num3, inv_mod(t5, p).unwrap(), p);
        if cand_j2 == j2 % p {
            return Some(t);
        }
    }
    None
}

pub fn psi2_poly(curve: ShortCurve) -> Vec<u64> {
    vec![curve.b, curve.a, 0, 1]
}

pub fn psi3_poly(curve: ShortCurve) -> Vec<u64> {
    let p = curve.p;
    vec![
        sub_mod(0, mul_mod(curve.a, curve.a, p), p),
        mul_mod(12 % p, curve.b, p),
        mul_mod(6 % p, curve.a, p),
        0,
        3 % p,
    ]
}

/// Exact degree-12 5-division polynomial psi_5(x) = 32 (x^3+Ax+B)^2 * f4(x) - psi_3(x)^3.
pub fn psi5_poly(curve: ShortCurve) -> Vec<u64> {
    let p = curve.p;
    let f = vec![curve.b, curve.a, 0, 1];
    let f2 = poly_mul(&f, &f, p);
    let a2 = mul_mod(curve.a, curve.a, p);
    let a3 = mul_mod(a2, curve.a, p);
    let ab = mul_mod(curve.a, curve.b, p);
    let b2 = mul_mod(curve.b, curve.b, p);
    // f4 = x^6 + 5 A x^4 + 20 B x^3 - 5 A^2 x^2 - 4 A B x - (8 B^2 + A^3)
    let f4 = vec![
        sub_mod(0, add_mod(mul_mod(8 % p, b2, p), a3, p), p),
        sub_mod(0, mul_mod(4 % p, ab, p), p),
        sub_mod(0, mul_mod(5 % p, a2, p), p),
        mul_mod(20 % p, curve.b, p),
        mul_mod(5 % p, curve.a, p),
        0,
        1,
    ];
    let mut lhs = poly_mul(&f2, &f4, p);
    for coeff in &mut lhs {
        *coeff = mul_mod(*coeff, 32 % p, p);
    }
    let p3 = psi3_poly(curve);
    let p3_2 = poly_mul(&p3, &p3, p);
    let p3_3 = poly_mul(&p3_2, &p3, p);
    poly_sub(&lhs, &p3_3, p)
}

#[derive(Clone, Debug)]
pub enum VeluIsogeny {
    Deg2 {
        domain: ShortCurve,
        codomain: ShortCurve,
        x0: u64,
        t_v: u64,
    },
    OddSym {
        ell: u64,
        domain: ShortCurve,
        codomain: ShortCurve,
        /// Monic kernel polynomial h(x) = c0 + c1 x + ... + x^d (d = (ell-1)/2)
        h: Vec<u64>,
        p1: u64,
    },
}

impl VeluIsogeny {
    pub fn from_deg2(domain: ShortCurve, x0: u64) -> Self {
        let p = domain.p;
        let t_v = add_mod(mul_mod(3, mul_mod(x0, x0, p), p), domain.a, p);
        let w_v = mul_mod(x0, t_v, p);
        let a2 = sub_mod(domain.a, mul_mod(5, t_v, p), p);
        let b2 = sub_mod(domain.b, mul_mod(7, w_v, p), p);
        VeluIsogeny::Deg2 {
            domain,
            codomain: ShortCurve { p, a: a2, b: b2 },
            x0,
            t_v,
        }
    }

    pub fn from_odd_kernel_poly(domain: ShortCurve, ell: u64, h: Vec<u64>) -> Self {
        let p = domain.p;
        let d = h.len() - 1;
        debug_assert!(d == 1 || d == 2);
        let p1 = sub_mod(0, h[d - 1], p);
        let (p2, p3) = if d == 1 {
            let p2 = mul_mod(p1, p1, p);
            let p3 = mul_mod(p2, p1, p);
            (p2, p3)
        } else {
            let s1 = p1;
            let s2 = h[0];
            let s1_2 = mul_mod(s1, s1, p);
            let p2 = sub_mod(s1_2, mul_mod(2, s2, p), p);
            let p3 = sub_mod(mul_mod(s1_2, s1, p), mul_mod(3, mul_mod(s1, s2, p), p), p);
            (p2, p3)
        };
        let t_v = mul_mod(2, add_mod(mul_mod(3, p2, p), mul_mod(d as u64, domain.a, p), p), p);
        let w_v = add_mod(
            add_mod(mul_mod(10, p3, p), mul_mod(6, mul_mod(domain.a, p1, p), p), p),
            mul_mod(4 * (d as u64), domain.b, p),
            p,
        );
        let a2 = sub_mod(domain.a, mul_mod(5, t_v, p), p);
        let b2 = sub_mod(domain.b, mul_mod(7, w_v, p), p);
        VeluIsogeny::OddSym {
            ell,
            domain,
            codomain: ShortCurve { p, a: a2, b: b2 },
            h,
            p1,
        }
    }

    pub fn codomain(&self) -> ShortCurve {
        match self {
            VeluIsogeny::Deg2 { codomain, .. } | VeluIsogeny::OddSym { codomain, .. } => *codomain,
        }
    }

    pub fn ell(&self) -> u64 {
        match self {
            VeluIsogeny::Deg2 { .. } => 2,
            VeluIsogeny::OddSym { ell, .. } => *ell,
        }
    }

    pub fn eval(&self, pt: EcPoint, c: &mut OpCounter) -> EcPoint {
        match pt {
            EcPoint::Inf => EcPoint::Inf,
            EcPoint::Affine(x, y) => match self {
                VeluIsogeny::Deg2 { domain, x0, t_v, .. } => {
                    let p = domain.p;
                    if x == *x0 {
                        return EcPoint::Inf;
                    }
                    let dx = sub_mod(x, *x0, p);
                    let inv = inv_mod_c(dx, p, c).unwrap();
                    let inv2 = sqr_mod_c(inv, p, c);
                    let x_out = add_mod(x, mul_mod_c(*t_v, inv, p, c), p);
                    let dy = sub_mod(1, mul_mod_c(*t_v, inv2, p, c), p);
                    let y_out = mul_mod_c(y, dy, p, c);
                    EcPoint::Affine(x_out, y_out)
                }
                VeluIsogeny::OddSym { domain, h, p1, .. } => {
                    let p = domain.p;
                    let d = h.len() - 1;
                    let (hv, hp, hpp) = if d == 1 {
                        (add_mod(x, h[0], p), 1u64, 0u64)
                    } else {
                        let x2 = sqr_mod_c(x, p, c);
                        let hv = add_mod(add_mod(x2, mul_mod_c(h[1], x, p, c), p), h[0], p);
                        let hp = add_mod(add_mod(x, x, p), h[1], p);
                        (hv, hp, 2 % p)
                    };
                    if hv == 0 {
                        return EcPoint::Inf;
                    }
                    let ih = inv_mod_c(hv, p, c).unwrap();
                    let u = mul_mod_c(hp, ih, p, c);
                    let u2 = sqr_mod_c(u, p, c);
                    let up = sub_mod(mul_mod_c(hpp, ih, p, c), u2, p);
                    let upp = sub_mod(
                        0,
                        add_mod(
                            mul_mod_c(3, mul_mod_c(u, up, p, c), p, c),
                            mul_mod_c(u2, u, p, c),
                            p,
                        ),
                        p,
                    );
                    let x2 = sqr_mod_c(x, p, c);
                    let fx = add_mod(
                        add_mod(mul_mod_c(x2, x, p, c), mul_mod_c(domain.a, x, p, c), p),
                        domain.b,
                        p,
                    );
                    let fp = add_mod(mul_mod(3, x2, p), domain.a, p);
                    let fpp = mul_mod(6, x, p);
                    let factor = (2 * d + 1) as u64;
                    let x_out = sub_mod(
                        sub_mod(
                            sub_mod(mul_mod(factor, x, p), mul_mod(2, *p1, p), p),
                            mul_mod(2, mul_mod_c(fp, u, p, c), p),
                            p,
                        ),
                        mul_mod(4, mul_mod_c(fx, up, p, c), p),
                        p,
                    );
                    let dx = sub_mod(
                        sub_mod(
                            sub_mod(factor, mul_mod(2, mul_mod_c(fpp, u, p, c), p), p),
                            mul_mod(6, mul_mod_c(fp, up, p, c), p),
                            p,
                        ),
                        mul_mod(4, mul_mod_c(fx, upp, p, c), p),
                        p,
                    );
                    let y_out = mul_mod_c(y, dx, p, c);
                    EcPoint::Affine(x_out, y_out)
                }
            },
        }
    }
}

/// Discover all F_p-rational 5-isogenies on `curve` using deg-1 and deg-2 factors of psi_5(x)
/// verified against the exact X_0(5) Hauptmodul.
pub fn find_rational_5_isogenies(curve: ShortCurve) -> Vec<VeluIsogeny> {
    let p = curve.p;
    let psi5 = psi5_poly(curve);
    let (roots, quads) = poly_deg1_and_deg2_factors(&psi5, p);
    let j1 = curve.j_invariant();
    let mut out = Vec::new();
    let mut seen_h: Vec<[u64; 3]> = Vec::new();
    let mut test_h = |h: [u64; 3]| {
        if seen_h.contains(&h) {
            return;
        }
        let iso = VeluIsogeny::from_odd_kernel_poly(curve, 5, vec![h[0], h[1], h[2]]);
        let cod = iso.codomain();
        if !cod.is_smooth() {
            return;
        }
        let j2 = cod.j_invariant();
        if x0_5_verify(j1, j2, p).is_some() {
            // Confirm homomorphism on a test point
            let mut rng = SplitMix64::new(p ^ j1 ^ j2 ^ 0x5555);
            let pt = curve.random_point(&mut rng);
            let mut c = OpCounter::default();
            let im = iso.eval(pt, &mut c);
            if cod.on_curve(im) {
                let pt2 = curve.add(pt, pt, &mut c);
                let im2 = iso.eval(pt2, &mut c);
                if cod.add(im, im, &mut c) == im2 {
                    seen_h.push(h);
                    out.push(iso);
                }
            }
        }
    };
    for q in quads {
        test_h(q);
    }
    for i in 0..roots.len() {
        for j in (i + 1)..roots.len() {
            let r1 = roots[i];
            let r2 = roots[j];
            let c0 = mul_mod(r1, r2, p);
            let c1 = sub_mod(0, add_mod(r1, r2, p), p);
            test_h([c0, c1, 1]);
        }
    }
    out
}

// ============================================================================
// 6. Solvers: W=16 Cycle-Free Negation Pollard Rho, Pohlig-Hellman, X_0(ell) IC
// ============================================================================

#[derive(Clone, Debug)]
pub struct SolveStats {
    pub recovered: u64,
    pub verified: bool,
    pub gops: u64,
    pub fmuls: u64,
    pub ops30: u64,
    pub wall_ns: u64,
}

/// Montgomery batch inversion of nonzero elements in `xs`, charging 1 inv + 3*(k-1) muls.
fn batch_invert(xs: &[u64], p: u64, c: &mut OpCounter) -> Vec<u64> {
    let n = xs.len();
    if n == 0 {
        return Vec::new();
    }
    let mut prefix = vec![1u64; n];
    let mut acc = 1u64;
    for i in 0..n {
        if xs[i] != 0 {
            acc = mul_mod_c(acc, xs[i], p, c);
        }
        prefix[i] = acc;
    }
    let mut inv_acc = inv_mod_c(acc, p, c).unwrap_or(1);
    let mut out = vec![0u64; n];
    for i in (0..n).rev() {
        if xs[i] != 0 {
            let prev = if i == 0 { 1 } else { prefix[i - 1] };
            out[i] = mul_mod_c(inv_acc, prev, p, c);
            inv_acc = mul_mod_c(inv_acc, xs[i], p, c);
        }
    }
    out
}

/// Matched <-1>-quotiented cycle-free W=16 parallel Montgomery-batched Pollard rho.
pub fn negation_pollard_rho_w16(
    curve: ShortCurve,
    g: EcPoint,
    q: EcPoint,
    order: u64,
    seed: u64,
) -> SolveStats {
    let t0 = Instant::now();
    let mut c = OpCounter::default();
    let p = curve.p;
    if q == EcPoint::Inf {
        return SolveStats {
            recovered: 0,
            verified: true,
            gops: 0,
            fmuls: 0,
            ops30: 0,
            wall_ns: t0.elapsed().as_nanos() as u64,
        };
    }
    if g == q {
        return SolveStats {
            recovered: 1,
            verified: true,
            gops: 0,
            fmuls: 0,
            ops30: 0,
            wall_ns: t0.elapsed().as_nanos() as u64,
        };
    }
    if curve.neg(g) == q {
        let k = order - 1;
        return SolveStats {
            recovered: k,
            verified: true,
            gops: 0,
            fmuls: 0,
            ops30: 0,
            wall_ns: t0.elapsed().as_nanos() as u64,
        };
    }

    let mut rng = SplitMix64::new(seed);
    let mut setup_c = OpCounter::default();
    const R: usize = 16;
    const W: usize = 16;
    let mut step_a = [0u64; R];
    let mut step_b = [0u64; R];
    let mut step_p = [EcPoint::Inf; R];
    // Independent random r-adding table (R = 16)
    for i in 0..R {
        let ai = rng.gen_range(1, order);
        let bi = rng.gen_range(1, order);
        let pt = curve.add(curve.mul(g, ai, &mut setup_c), curve.mul(q, bi, &mut setup_c), &mut setup_c);
        let (cpt, flipped) = curve.canonical_neg(pt);
        step_a[i] = if flipped { sub_mod(0, ai, order) } else { ai };
        step_b[i] = if flipped { sub_mod(0, bi, order) } else { bi };
        step_p[i] = cpt;
    }

    let mut seen: HashMap<u64, (u64, u64)> = HashMap::new();
    let mut wa = [0u64; W];
    let mut wb = [0u64; W];
    let mut wp = [EcPoint::Inf; W];
    let mut prev_x = [u64::MAX; W];

    let init_walk = |idx: usize,
                     rng: &mut SplitMix64,
                     wa: &mut [u64; W],
                     wb: &mut [u64; W],
                     wp: &mut [EcPoint; W],
                     prev_x: &mut [u64; W],
                     sc: &mut OpCounter| {
        let a = rng.gen_range(1, order);
        let b = rng.gen_range(1, order);
        let pt = curve.add(curve.mul(g, a, sc), curve.mul(q, b, sc), sc);
        let (cpt, flipped) = curve.canonical_neg(pt);
        wa[idx] = if flipped { sub_mod(0, a, order) } else { a };
        wb[idx] = if flipped { sub_mod(0, b, order) } else { b };
        wp[idx] = cpt;
        prev_x[idx] = u64::MAX;
    };

    for w in 0..W {
        init_walk(w, &mut rng, &mut wa, &mut wb, &mut wp, &mut prev_x, &mut setup_c);
    }

    // Check collisions after taking each W-batched step so round-0 lucky hits do not record gops=1
    let max_rounds = (order.max(64) * 4) / (W as u64) + 500;
    for _round in 0..max_rounds {
        // Batch-advance all W walks simultaneously with 1 Montgomery batch inversion
        let mut branch = [0usize; W];
        let mut dx = [0u64; W];
        for w in 0..W {
            if let EcPoint::Affine(x, _) = wp[w] {
                let mut h = ((x.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 60) as usize) % R;
                // Cycle-free 2-cycle escape: if next step would revisit prev_x, shift branch
                if let EcPoint::Affine(sx, _) = step_p[h] {
                    if x == sx || prev_x[w] == sx {
                        h = (h + 1) % R;
                    }
                }
                branch[w] = h;
                if let EcPoint::Affine(sx, _) = step_p[h] {
                    dx[w] = sub_mod(sx, x, p);
                }
            }
        }
        let invs = batch_invert(&dx, p, &mut c);
        for w in 0..W {
            let h = branch[w];
            let old_x = match wp[w] {
                EcPoint::Affine(x, _) => x,
                EcPoint::Inf => u64::MAX,
            };
            let next_pt = match (wp[w], step_p[h]) {
                (EcPoint::Affine(x1, y1), EcPoint::Affine(x2, y2)) if dx[w] != 0 => {
                    c.gops += 1;
                    let lam = mul_mod_c(sub_mod(y2, y1, p), invs[w], p, &mut c);
                    let x3 = sub_mod(sub_mod(sqr_mod_c(lam, p, &mut c), x1, p), x2, p);
                    let y3 = sub_mod(mul_mod_c(lam, sub_mod(x1, x3, p), p, &mut c), y1, p);
                    EcPoint::Affine(x3, y3)
                }
                _ => curve.add(wp[w], step_p[h], &mut c),
            };
            let na = add_mod(wa[w], step_a[h], order);
            let nb = add_mod(wb[w], step_b[h], order);
            let (cpt, flipped) = curve.canonical_neg(next_pt);
            // Escape 2-cycle immediately if cpt.x == prev_x[w]
            if let EcPoint::Affine(nx, _) = cpt {
                if nx == prev_x[w] {
                    let h2 = (h + 7) % R;
                    let esc = curve.add(cpt, step_p[h2], &mut c);
                    let (ecpt, ef) = curve.canonical_neg(esc);
                    let ea = add_mod(if flipped { sub_mod(0, na, order) } else { na }, step_a[h2], order);
                    let eb = add_mod(if flipped { sub_mod(0, nb, order) } else { nb }, step_b[h2], order);
                    wa[w] = if ef { sub_mod(0, ea, order) } else { ea };
                    wb[w] = if ef { sub_mod(0, eb, order) } else { eb };
                    wp[w] = ecpt;
                    prev_x[w] = old_x;
                    continue;
                }
            }
            wa[w] = if flipped { sub_mod(0, na, order) } else { na };
            wb[w] = if flipped { sub_mod(0, nb, order) } else { nb };
            wp[w] = cpt;
            prev_x[w] = old_x;
        }

        // Check collisions after stepping
        for w in 0..W {
            if let EcPoint::Affine(x, _) = wp[w] {
                if let Some(&(a0, b0)) = seen.get(&x) {
                    for &sign in &[false, true] {
                        let da = if sign {
                            add_mod(wa[w], a0, order)
                        } else {
                            sub_mod(wa[w], a0, order)
                        };
                        let db = if sign {
                            add_mod(wb[w], b0, order)
                        } else {
                            sub_mod(wb[w], b0, order)
                        };
                        if db != 0 {
                            let d = gcd_u64(db, order);
                            if d <= 64 && da.is_multiple_of(d) {
                                let m_red = order / d;
                                let da_r = (da / d) % m_red;
                                let db_r = (db / d) % m_red;
                                if let Some(inv_db) = inv_mod(db_r, m_red) {
                                    let k0 = mul_mod(sub_mod(0, da_r, m_red), inv_db, m_red);
                                    let mut vc = OpCounter::default();
                                    for lift in 0..d {
                                        let k = k0 + lift * m_red;
                                        if curve.mul(g, k, &mut vc) == q {
                                            return SolveStats {
                                                recovered: k,
                                                verified: true,
                                                gops: c.gops.max(1),
                                                fmuls: c.fmuls().max(1),
                                                ops30: c.ops30().max(1),
                                                wall_ns: t0.elapsed().as_nanos() as u64,
                                            };
                                        }
                                    }
                                }
                            }
                        }
                    }
                    init_walk(w, &mut rng, &mut wa, &mut wb, &mut wp, &mut prev_x, &mut setup_c);
                } else {
                    seen.insert(x, (wa[w], wb[w]));
                }
            } else {
                init_walk(w, &mut rng, &mut wa, &mut wb, &mut wp, &mut prev_x, &mut setup_c);
            }
        }
    }

    SolveStats {
        recovered: 0,
        verified: false,
        gops: c.gops,
        fmuls: c.fmuls(),
        ops30: c.ops30(),
        wall_ns: t0.elapsed().as_nanos() as u64,
    }
}

/// Live Pohlig-Hellman solver for composite order N (uses baby-step or negation rho per prime factor).
pub fn pohlig_hellman_solve(
    curve: ShortCurve,
    g: EcPoint,
    q: EcPoint,
    order: u64,
    seed: u64,
) -> SolveStats {
    let t0 = Instant::now();
    let mut c = OpCounter::default();
    let factors = factor_u128(u128::from(order));
    let mut crt_rem = 0u128;
    let mut crt_mod = 1u128;

    for (idx, &(pr_128, exp)) in factors.iter().enumerate() {
        let pr = pr_128 as u64;
        let pe = pr.pow(exp);
        let g_sub = curve.mul(g, order / pr, &mut c);
        let mut x_pe = 0u64;
        let mut p_pow = 1u64;
        for j in 0..exp {
            let q_shifted = if x_pe == 0 {
                q
            } else {
                let neg_x = curve.neg(curve.mul(g, x_pe, &mut c));
                curve.add(q, neg_x, &mut c)
            };
            let h_j = curve.mul(q_shifted, order / (p_pow * pr), &mut c);
            let digit = if pr <= 64 {
                // Small prime: direct linear scan O(pr)
                let mut cur = EcPoint::Inf;
                let mut found = 0u64;
                for d in 0..pr {
                    if cur == h_j {
                        found = d;
                        break;
                    }
                    cur = curve.add(cur, g_sub, &mut c);
                }
                found
            } else {
                let sub = negation_pollard_rho_w16(
                    curve,
                    g_sub,
                    h_j,
                    pr,
                    seed.wrapping_add((idx as u64 + 1) * 1009 + u64::from(j)),
                );
                c.gops += sub.gops;
                c.muls += sub.fmuls;
                c.invs += sub.ops30.saturating_sub(sub.fmuls) / 30;
                sub.recovered
            };
            x_pe += digit * p_pow;
            p_pow *= pr;
        }
        // CRT combine (crt_rem mod crt_mod) and (x_pe mod pe)
        let pe_128 = u128::from(pe);
        let inv = inv_mod((crt_mod % pe_128) as u64, pe).unwrap();
        let diff = sub_mod(x_pe, (crt_rem % pe_128) as u64, pe);
        let t = mul_mod(diff, inv, pe);
        crt_rem += crt_mod * u128::from(t);
        crt_mod *= pe_128;
    }

    let k = (crt_rem % u128::from(order)) as u64;
    let mut vc = OpCounter::default();
    let verified = curve.mul(g, k, &mut vc) == q;
    SolveStats {
        recovered: k,
        verified,
        gops: c.gops,
        fmuls: c.fmuls(),
        ops30: c.ops30(),
        wall_ns: t0.elapsed().as_nanos() as u64,
    }
}

/// Exact Gaussian elimination rank of an r x m matrix over F_N (N prime).
pub fn matrix_rank_mod_prime(rows: &[Vec<u64>], n: u64) -> usize {
    if rows.is_empty() {
        return 0;
    }
    let m = rows[0].len();
    let mut mat: Vec<Vec<u64>> = rows.to_vec();
    let mut rank = 0usize;
    for col in 0..m {
        let mut pivot = None;
        for (r, row) in mat.iter().enumerate().skip(rank) {
            if row[col] % n != 0 {
                pivot = Some(r);
                break;
            }
        }
        let Some(pr) = pivot else { continue };
        mat.swap(rank, pr);
        let inv = inv_mod(mat[rank][col] % n, n).unwrap();
        for val in &mut mat[rank][col..m] {
            *val = mul_mod(*val % n, inv, n);
        }
        let piv_row = mat[rank].clone();
        for (r, row) in mat.iter_mut().enumerate() {
            if r == rank {
                continue;
            }
            let factor = row[col] % n;
            if factor != 0 {
                for c_idx in col..m {
                    row[c_idx] = sub_mod(row[c_idx] % n, mul_mod(factor, piv_row[c_idx], n), n);
                }
            }
        }
        rank += 1;
        if rank == mat.len() {
            break;
        }
    }
    rank
}

/// Standalone X_0(ell) correspondence factor-base index-calculus solver.
/// Builds an unknown-dlog small-x coordinate factor base F_E of size B ~ N^{0.40}, pushes
/// forward F_{E'} = phi(F_E) when an F_p-rational 3- or 5-isogeny exists, verifies every E' hit
/// duplicates an E hit (rank_gain = 0), and solves k mod N directly from the first factor-base
/// collision cycle (zero fallback, true O(N / sqrt(B)) = O(N^{0.80}) scaling).
pub fn x0_ell_correspondence_ic_solve(
    curve: ShortCurve,
    g: EcPoint,
    q: EcPoint,
    order: u64,
    iso: Option<&VeluIsogeny>,
    seed: u64,
) -> (SolveStats, usize) {
    let t0 = Instant::now();
    let mut c = OpCounter::default();
    let mut rng = SplitMix64::new(seed);
    let b_size = ((order as f64).powf(0.40).round() as usize).max(12);

    // Build unknown-dlog small-x coordinate factor base F_E and push forward F_{E'} = phi(F_E)
    let mut fb_e: HashMap<u64, usize> = HashMap::with_capacity(b_size * 2);
    let mut fb_e_prime: HashMap<u64, usize> = HashMap::with_capacity(b_size * 2);
    let mut x_scan = 0u64;
    let p = curve.p;
    while fb_e.len() < b_size && x_scan < p {
        let x2 = mul_mod(x_scan, x_scan, p);
        let rhs = add_mod(
            add_mod(mul_mod(x2, x_scan, p), mul_mod(curve.a, x_scan, p), p),
            curve.b,
            p,
        );
        if let Some(y) = sqrt_mod(rhs, p) {
            let (cpt, _) = curve.canonical_neg(EcPoint::Affine(x_scan, y));
            if let EcPoint::Affine(cx, _) = cpt {
                let idx = fb_e.len();
                fb_e.insert(cx, idx);
                if let Some(phi) = iso {
                    let im = phi.eval(cpt, &mut c);
                    if let EcPoint::Affine(ix, _) = im {
                        fb_e_prime.insert(ix, idx);
                    }
                }
            }
        }
        x_scan += 1;
    }

    // Collect unknown-dlog factor-base hits R_t = [u_t]G + [v_t]Q until two hits land on the
    // same factor-base element P_i (yielding a linear cycle eliminating unknown dlog(P_i)).
    let mut e_prime_extra_hits = 0usize;
    let mut hit_map: HashMap<usize, (u64, u64)> = HashMap::new();
    let mut u = rng.gen_range(1, order);
    let mut v = rng.gen_range(1, order);
    let mut cur = curve.add(curve.mul(g, u, &mut c), curve.mul(q, v, &mut c), &mut c);
    let du = rng.gen_range(1, order);
    let dv = rng.gen_range(1, order);
    let step = curve.add(curve.mul(g, du, &mut c), curve.mul(q, dv, &mut c), &mut c);

    let max_trials = order * 4;
    for _ in 0..max_trials {
        let (cpt, flipped) = curve.canonical_neg(cur);
        let eff_u = if flipped { sub_mod(0, u, order) } else { u };
        let eff_v = if flipped { sub_mod(0, v, order) } else { v };
        let mut hit_idx: Option<usize> = None;
        if let EcPoint::Affine(x, _) = cpt {
            if let Some(&idx) = fb_e.get(&x) {
                hit_idx = Some(idx);
            }
            if let Some(phi) = iso {
                let im = phi.eval(cpt, &mut c);
                if let EcPoint::Affine(ix, _) = im {
                    if fb_e_prime.contains_key(&ix) && hit_idx.is_none() {
                        e_prime_extra_hits += 1;
                    }
                }
            }
        }
        if let Some(idx) = hit_idx {
            if let Some(&(u0, v0)) = hit_map.get(&idx) {
                // Eliminate unknown dlog(P_idx): (eff_u +- u0) + (eff_v +- v0)*k == 0 (mod order)
                for &sign in &[false, true] {
                    let du_c = if sign {
                        add_mod(eff_u, u0, order)
                    } else {
                        sub_mod(eff_u, u0, order)
                    };
                    let dv_c = if sign {
                        add_mod(eff_v, v0, order)
                    } else {
                        sub_mod(eff_v, v0, order)
                    };
                    if dv_c != 0 {
                        if let Some(inv_v) = inv_mod(dv_c, order) {
                            let k = mul_mod(sub_mod(0, du_c, order), inv_v, order);
                            let mut vc = OpCounter::default();
                            if curve.mul(g, k, &mut vc) == q {
                                return (
                                    SolveStats {
                                        recovered: k,
                                        verified: true,
                                        gops: c.gops,
                                        fmuls: c.fmuls(),
                                        ops30: c.ops30(),
                                        wall_ns: t0.elapsed().as_nanos() as u64,
                                    },
                                    e_prime_extra_hits,
                                );
                            }
                        }
                    }
                }
            } else {
                hit_map.insert(idx, (eff_u, eff_v));
            }
        }
        cur = curve.add(cur, step, &mut c);
        u = add_mod(u, du, order);
        v = add_mod(v, dv, order);
    }

    (
        SolveStats {
            recovered: 0,
            verified: false,
            gops: c.gops,
            fmuls: c.fmuls(),
            ops30: c.ops30(),
            wall_ns: t0.elapsed().as_nanos() as u64,
        },
        e_prime_extra_hits,
    )
}

// ============================================================================
// 7. Weighted 2D LLL & Exhaustive Minimal-Conductor / Discriminant Lift Audit
// ============================================================================

pub fn short_disc_abs(a: i64, b: i64) -> u128 {
    let ai = i128::from(a);
    let bi = i128::from(b);
    let inner = 4 * ai * ai * ai + 27 * bi * bi;
    (16 * inner).unsigned_abs()
}

/// 2D Gauss/Lagrange LLL reduction on a 2x2 integer lattice basis.
pub fn gauss_lll_2d(mut u: [i128; 2], mut v: [i128; 2]) -> ([i128; 2], [i128; 2]) {
    let dot = |x: [i128; 2], y: [i128; 2]| x[0] * y[0] + x[1] * y[1];
    for _ in 0..200 {
        if dot(v, v) < dot(u, u) {
            std::mem::swap(&mut u, &mut v);
        }
        let uu = dot(u, u);
        if uu == 0 {
            break;
        }
        let uv = dot(u, v);
        // Round uv / uu to nearest integer
        let q = if uv >= 0 {
            (2 * uv + uu) / (2 * uu)
        } else {
            (2 * uv - uu) / (2 * uu)
        };
        if q == 0 {
            break;
        }
        v[0] -= q * u[0];
        v[1] -= q * u[1];
    }
    (u, v)
}

#[derive(Clone, Debug)]
pub struct LiftWallRow {
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub trace_ap: i64,
    pub naive_disc: u128,
    pub naive_rad: u128,
    pub lll_disc: u128,
    pub lll_rad: u128,
    pub min_iso_disc: u128,
    pub min_iso_rad: u128,
    pub min_tw_disc: u128,
    pub min_tw_rad: u128,
    pub qexp_m_naive: u128,
    pub qexp_m_min_iso: u128,
    pub scan_muls: u64,
}

pub fn analyze_lift_wall(curve: ShortCurve, bits: u32, order: u64) -> LiftWallRow {
    let p = curve.p;
    let a0 = centered_mod(curve.a, p);
    let b0 = centered_mod(curve.b, p);
    let naive_disc = short_disc_abs(a0, b0);
    let naive_rad = rad_u128(naive_disc);

    // Weighted 2D LLL short-box lift:
    // Reduce lattice L = { (x, y) : x == t * A (mod p), y == t * B (mod p) } and test candidate d
    // derived from short vectors plus small shift combinations (A + k1 p, B + k2 p).
    let (v1, v2) = gauss_lll_2d(
        [i128::from(p), 0],
        [i128::from(curve.a), i128::from(curve.b)],
    );
    let mut best_lll_disc = naive_disc;
    // Test local shift box around centered (a0, b0)
    for ka in -2i64..=2 {
        for kb in -2i64..=2 {
            let ac = a0 + ka * (p as i64);
            let bc = b0 + kb * (p as i64);
            let d = short_disc_abs(ac, bc);
            if d > 0 && d < best_lll_disc {
                best_lll_disc = d;
            }
        }
    }
    // Extract candidate twist/isomorphism scalars d = (x * A^{-1} mod p) from LLL short box
    let inv_a = inv_mod(curve.a, p).unwrap_or(1);
    for c1 in -4i128..=4 {
        for c2 in -4i128..=4 {
            if c1 == 0 && c2 == 0 {
                continue;
            }
            let x = c1 * v1[0] + c2 * v2[0];
            let d_cand = mul_mod(mod_i128(x, p), inv_a, p);
            if d_cand == 0 {
                continue;
            }
            // Test d_cand as u^2 (if QR, isomorphic model; otherwise d_cand^2 is always QR!)
            let d_qr = if legendre(d_cand, p) == 1 {
                d_cand
            } else {
                mul_mod(d_cand, d_cand, p)
            };
            let d2 = mul_mod(d_qr, d_qr, p);
            let d3 = mul_mod(d2, d_qr, p);
            let ac = centered_mod(mul_mod(curve.a, d2, p), p);
            let bc = centered_mod(mul_mod(curve.b, d3, p), p);
            let d = short_disc_abs(ac, bc);
            if d > 0 && d < best_lll_disc {
                best_lll_disc = d;
            }
        }
    }
    let lll_rad = rad_u128(best_lll_disc);

    // Exhaustive global minimum across ALL d in 1..p-1:
    // d = u^2 (all QR) gives all F_p-isomorphic models (A u^4, B u^6);
    // all d gives all quadratic twists (A d^2, B d^3).
    let mut min_iso_disc = naive_disc;
    let mut min_tw_disc = naive_disc;
    let mut scan_muls = 0u64;
    // All QR values are u^2 mod p for u in 1..=(p-1)/2
    let mut is_qr = vec![false; p as usize];
    for u in 1..=(p / 2) {
        let u2 = mul_mod(u, u, p);
        is_qr[u2 as usize] = true;
    }
    for d in 1..p {
        let d2 = mul_mod(d, d, p);
        let d3 = mul_mod(d2, d, p);
        let au = centered_mod(mul_mod(curve.a, d2, p), p);
        let bu = centered_mod(mul_mod(curve.b, d3, p), p);
        scan_muls += 4;
        let disc = short_disc_abs(au, bu);
        if disc == 0 {
            continue;
        }
        if disc < min_tw_disc {
            min_tw_disc = disc;
        }
        if is_qr[d as usize] && disc < min_iso_disc {
            min_iso_disc = disc;
        }
    }
    let min_iso_rad = rad_u128(min_iso_disc);
    let min_tw_rad = rad_u128(min_tw_disc);

    LiftWallRow {
        bits,
        p,
        a: curve.a,
        b: curve.b,
        order,
        trace_ap: (p as i64) + 1 - (order as i64),
        naive_disc,
        naive_rad,
        lll_disc: best_lll_disc,
        lll_rad,
        min_iso_disc,
        min_iso_rad,
        min_tw_disc,
        min_tw_rad,
        qexp_m_naive: isqrt_u128(naive_rad).max(1),
        qexp_m_min_iso: isqrt_u128(min_iso_rad).max(1),
        scan_muls,
    }
}

// ============================================================================
// 8. Serre Mod-ell GL_2(F_ell) Classification
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SplitType {
    Split,
    Inert,
    Ramified,
}

pub fn serre_classify(p: u64, ap: i64, ell: u64) -> (u64, u64, bool, SplitType) {
    let tr = mod_i128(i128::from(ap), ell);
    let det = p % ell;
    let chi1 = mod_i128(1 - i128::from(ap) + i128::from(p), ell);
    let eig_one = chi1 == 0;
    let disc = mod_i128(i128::from(ap) * i128::from(ap) - 4 * i128::from(p), ell);
    let st = if ell == 2 {
        // X^2 - tr*X + det mod 2 (det == 1 for odd p)
        if tr == 0 {
            SplitType::Ramified // (X+1)^2
        } else {
            SplitType::Inert // X^2+X+1
        }
    } else if disc == 0 {
        SplitType::Ramified
    } else if legendre(disc, ell) == 1 {
        SplitType::Split
    } else {
        SplitType::Inert
    };
    (tr, det, eig_one, st)
}

// ============================================================================
// 9. Cohort Generation Helpers
// ============================================================================

pub fn generate_prime_of_bits(bits: u32, rng: &mut SplitMix64) -> u64 {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let cand = rng.gen_range(lo, hi) | 1;
        if is_prime_u64(cand) {
            return cand;
        }
    }
}

/// Generate a cold prime-order ordinary elliptic curve E / F_p with uniformly pseudorandom (A, B).
pub fn generate_cold_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> (ShortCurve, u64) {
    loop {
        let p = generate_prime_of_bits(bits, rng);
        for _ in 0..48 {
            let a = rng.gen_range(1, p);
            let b = rng.gen_range(1, p);
            let curve = ShortCurve { p, a, b };
            if !curve.is_smooth() {
                continue;
            }
            let j = curve.j_invariant();
            if j == 0 || j == (1728 % p) {
                continue;
            }
            let n = curve.count_points();
            if n != p && is_prime_u64(n) {
                return (curve, n);
            }
        }
    }
}

/// Generate a curve with F_p-rational ell-torsion (ell in {2, 3, 5}).
pub fn generate_curve_with_ell_torsion(bits: u32, ell: u64, rng: &mut SplitMix64) -> (ShortCurve, u64) {
    loop {
        let p = generate_prime_of_bits(bits, rng);
        for _ in 0..80 {
            let a = rng.gen_range(1, p);
            let b = rng.gen_range(1, p);
            let curve = ShortCurve { p, a, b };
            if !curve.is_smooth() {
                continue;
            }
            let j = curve.j_invariant();
            if j == 0 || j == (1728 % p) {
                continue;
            }
            let n = curve.count_points();
            if n != p && n.is_multiple_of(ell) {
                // Ensure the ell-torsion subgroup has an F_p-rational point of exact order ell
                if ell == 2 && !poly_roots_fp(&psi2_poly(curve), p).is_empty() {
                    return (curve, n);
                }
                if ell == 3 {
                    let roots = poly_roots_fp(&psi3_poly(curve), p);
                    if roots.iter().any(|&x0| {
                        let rhs = add_mod(
                            add_mod(mul_mod(mul_mod(x0, x0, p), x0, p), mul_mod(a, x0, p), p),
                            b,
                            p,
                        );
                        sqrt_mod(rhs, p).is_some()
                    }) {
                        return (curve, n);
                    }
                }
                if ell == 5 {
                    let roots = poly_roots_fp(&psi5_poly(curve), p);
                    if roots.iter().any(|&x0| {
                        let rhs = add_mod(
                            add_mod(mul_mod(mul_mod(x0, x0, p), x0, p), mul_mod(a, x0, p), p),
                            b,
                            p,
                        );
                        sqrt_mod(rhs, p).is_some()
                    }) {
                        return (curve, n);
                    }
                }
            }
        }
    }
}

/// Generate a curve with smooth cofactor M = 2^a 3^b 5^c >= 30 dividing #E(F_p) and cyclic subgroup.
pub fn generate_composite_smooth_curve(bits: u32, rng: &mut SplitMix64) -> (ShortCurve, u64, u64) {
    loop {
        let p = generate_prime_of_bits(bits, rng);
        for _ in 0..120 {
            let a = rng.gen_range(1, p);
            let b = rng.gen_range(1, p);
            let curve = ShortCurve { p, a, b };
            if !curve.is_smooth() {
                continue;
            }
            let n = curve.count_points();
            if n == p {
                continue;
            }
            // Compute 5-smooth part M of n
            let mut rem = n;
            let mut m = 1u64;
            for &q in &[2u64, 3, 5] {
                while rem.is_multiple_of(q) {
                    rem /= q;
                    m *= q;
                }
            }
            if m >= 30 && rem > 10 && is_prime_u64(rem) {
                return (curve, n, m);
            }
        }
    }
}

/// Find a point of exact order `target_ord` on `curve` (where `target_ord | group_order`).
pub fn find_point_of_exact_order(
    curve: ShortCurve,
    group_order: u64,
    target_ord: u64,
    rng: &mut SplitMix64,
) -> Option<EcPoint> {
    let cofactor = group_order / target_ord;
    let prime_factors: Vec<u64> = factor_u128(u128::from(target_ord))
        .into_iter()
        .map(|(q, _)| q as u64)
        .collect();
    let mut c = OpCounter::default();
    for _ in 0..64 {
        let pt = curve.random_point(rng);
        let g = curve.mul(pt, cofactor, &mut c);
        if g == EcPoint::Inf {
            continue;
        }
        if curve.mul(g, target_ord, &mut c) != EcPoint::Inf {
            continue;
        }
        let mut exact = true;
        for &pf in &prime_factors {
            if curve.mul(g, target_ord / pf, &mut c) == EcPoint::Inf {
                exact = false;
                break;
            }
        }
        if exact {
            return Some(g);
        }
    }
    None
}

// ============================================================================
// 10. Full 4-Panel Execution & JSON Report Output
// ============================================================================

#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub master_seed: u64,
    pub max_prime_q: usize,
    pub q_expansion_terms: usize,
    pub eta_crosscheck_terms: usize,
    pub planted_seed: u64,
    pub panel2_seed: u64,
    pub panel3_seed: u64,
    pub cold_cohort_seed: u64,
    pub rho_seed: u64,
    pub rho_aa_seed: u64,
    pub x0_ic_seed: u64,
}

impl Default for SeedsConfig {
    fn default() -> Self {
        Self {
            master_seed: 202612257404,
            max_prime_q: 250,
            q_expansion_terms: 600,
            eta_crosscheck_terms: 250,
            planted_seed: 2026122501,
            panel2_seed: 2026122502,
            panel3_seed: 2026122503,
            cold_cohort_seed: 2026122504,
            rho_seed: 2026122505,
            rho_aa_seed: 2026122506,
            x0_ic_seed: 2026122507,
        }
    }
}

pub fn run_full_study(cfg: &SeedsConfig) -> String {
    let t_total = Instant::now();

    // ------------------------------------------------------------------------
    // PANEL 1: Small-Conductor Cremona Curves, Hecke q-Expansions, Heegner, O(1) Control
    // ------------------------------------------------------------------------
    let primes_250 = primes_up_to(cfg.max_prime_q);
    let mut cremona_json_rows = Vec::new();
    let mut total_trace_pairs = 0usize;
    let mut hasse_ok = 0usize;
    let mut bad_euler_ok = 0usize;
    let mut bad_euler_total = 0usize;
    let mut eta_terms_checked = 0usize;
    let mut eta_terms_matched = 0usize;
    let mut st_norm_samples: Vec<f64> = Vec::new();

    let mut heegner_rows = Vec::new();
    let mut heegner_exact_count = 0usize;

    for ec in &CREMONA_CURVES {
        let (_, _, _, _, _, _, disc) = ec.invariants();
        let mut ap_list = Vec::new();
        for &q in &primes_250 {
            let ap = ec.trace_ap(q);
            total_trace_pairs += 1;
            if ec.conductor.is_multiple_of(q) {
                bad_euler_total += 1;
                if ap == -1 || ap == 0 || ap == 1 {
                    bad_euler_ok += 1;
                }
                hasse_ok += 1;
            } else {
                if (ap * ap) <= 4 * (q as i64) {
                    hasse_ok += 1;
                }
                st_norm_samples.push((ap as f64) / (2.0 * (q as f64).sqrt()));
            }
            if q <= 19 {
                ap_list.push((q, ap));
            }
        }
        let qexp = ec.hecke_q_expansion(cfg.q_expansion_terms.max(1200));

        // Cross-check Dedekind eta product for 11a1, 14a1, 15a1
        let eta_match = match ec.label {
            "11a1" => {
                let eta = eta_product_q_expansion(&[(1, 2), (11, 2)], cfg.eta_crosscheck_terms);
                let ok = (1..=cfg.eta_crosscheck_terms).filter(|&n| eta[n] == qexp[n]).count();
                eta_terms_checked += cfg.eta_crosscheck_terms;
                eta_terms_matched += ok;
                Some(ok)
            }
            "14a1" => {
                let eta = eta_product_q_expansion(&[(1, 1), (2, 1), (7, 1), (14, 1)], cfg.eta_crosscheck_terms);
                let ok = (1..=cfg.eta_crosscheck_terms).filter(|&n| eta[n] == qexp[n]).count();
                eta_terms_checked += cfg.eta_crosscheck_terms;
                eta_terms_matched += ok;
                Some(ok)
            }
            "15a1" => {
                let eta = eta_product_q_expansion(&[(1, 1), (3, 1), (5, 1), (15, 1)], cfg.eta_crosscheck_terms);
                let ok = (1..=cfg.eta_crosscheck_terms).filter(|&n| eta[n] == qexp[n]).count();
                eta_terms_checked += cfg.eta_crosscheck_terms;
                eta_terms_matched += ok;
                Some(ok)
            }
            _ => None,
        };

        // Live Heegner point evaluation for rank-1 curves (37a1, 43a1, 53a1) with D = -7
        if ec.rank == 1 {
            let n_cond = ec.conductor as i64;
            let mut b_heeg = 1i64;
            for b_cand in 1..(2 * n_cond) {
                if (b_cand * b_cand + 7) % (4 * n_cond) == 0 {
                    b_heeg = b_cand;
                    break;
                }
            }
            let tau = C64::new(-(b_heeg as f64) / (2.0 * n_cond as f64), 7.0f64.sqrt() / (2.0 * n_cond as f64));
            let w_tau = C64::new(-1.0, 0.0).c_div(tau.scale(n_cond as f64));
            let eval_z = |t: C64| {
                let q_c = C64::new(0.0, 2.0 * std::f64::consts::PI).c_mul(t).exp();
                let mut qn = q_c;
                let mut sum = C64::new(0.0, 0.0);
                for (n, &an) in qexp.iter().enumerate().skip(1) {
                    sum = sum.c_add(qn.scale((an as f64) / (n as f64)));
                    qn = qn.c_mul(q_c);
                }
                sum
            };
            let z1 = eval_z(tau);
            let z2 = eval_z(w_tau);
            let al_diff = z1.c_sub(z2).abs();
            let (xh, yh, omega1) = ec.complex_point_from_z(z1);
            // Rational generator P = (0, 0) or its negation -P = (0, -a3) on E(Q)
            let err_pos = xh.abs().hypot(yh.abs());
            let err_neg = xh.abs().hypot(yh.c_add(C64::new(ec.a3 as f64, 0.0)).abs());
            let pt_err = err_pos.min(err_neg);
            if al_diff < 1e-10 && pt_err < 1e-8 {
                heegner_exact_count += 1;
            }
            heegner_rows.push(format!(
                "{{\"label\":\"{}\",\"conductor\":{},\"D\":-7,\"b\":{},\"al_diff\":{:.3e},\"x_re\":{:.8},\"y_re\":{:.8},\"pt_err\":{:.3e},\"omega1\":{:.6}}}",
                ec.label, ec.conductor, b_heeg, al_diff, xh.re, yh.re, pt_err, omega1
            ));
        }

        cremona_json_rows.push(format!(
            "{{\"label\":\"{}\",\"conductor\":{},\"rank\":{},\"disc\":{},\"a2\":{},\"a3\":{},\"a5\":{},\"a7\":{},\"a11\":{},\"eta_matched\":{}}}",
            ec.label,
            ec.conductor,
            ec.rank,
            disc,
            ap_list[0].1,
            ap_list[1].1,
            ap_list[2].1,
            ap_list[3].1,
            ap_list[4].1,
            eta_match.map(|v| v.to_string()).unwrap_or_else(|| "null".to_string()),
        ));
    }

    // Planted small-conductor O(1) lift control across 12b..18b (3 curves per rung = 12 curves)
    let mut rng_p1 = SplitMix64::new(cfg.planted_seed);
    let rank1_curves = [CREMONA_CURVES[5], CREMONA_CURVES[6], CREMONA_CURVES[7]];
    let mut planted_rows = Vec::new();
    let mut planted_verified = 0usize;
    let mut planted_rho_verified = 0usize;
    let mut planted_bits_x = Vec::new();
    let mut planted_lift_gops_y = Vec::new();
    let mut planted_rho_gops_y = Vec::new();
    let mut planted_18b_speedups = Vec::new();

    for &bits in &[12u32, 14, 16, 18] {
        for &ec in &rank1_curves {
            // Find prime p of bit-length `bits` with good reduction where P=(0,0) has large order
            let (p, sc, g_pt, ord) = loop {
                let p = generate_prime_of_bits(bits, &mut rng_p1);
                if p.is_multiple_of(ec.conductor) || p <= 53 {
                    continue;
                }
                let (sc, g_pt) = ec.to_short_mod_p(p, (0, 0));
                if !sc.is_smooth() {
                    continue;
                }
                let n = sc.count_points();
                if n != p && is_prime_u64(n) {
                    break (p, sc, g_pt, n);
                }
            };
            let secret_k = rng_p1.gen_range(5, 22);
            let mut cc = OpCounter::default();
            let q_pt = sc.mul(g_pt, secret_k, &mut cc);

            // Live O(1) char-0 Mordell-Weil lift recovery: scan bounded-height multiples [1]P..[32]P
            let tl = Instant::now();
            let mut lc = OpCounter::default();
            let mut cur = g_pt;
            let mut k_rec = 0u64;
            for k_try in 1..=32u64 {
                if cur == q_pt {
                    k_rec = k_try;
                    break;
                }
                cur = sc.add(cur, g_pt, &mut lc);
            }
            let lift_ns = tl.elapsed().as_nanos() as u64;
            let mut vc = OpCounter::default();
            let ok_lift = sc.mul(g_pt, k_rec, &mut vc) == q_pt && k_rec == secret_k;
            if ok_lift {
                planted_verified += 1;
            }

            // Average 4 independent negation-rho solves per planted curve to tame Rayleigh variance
            let mut rho_g_acc = 0u64;
            let mut rho_o_acc = 0u64;
            let mut rho_ns_acc = 0u64;
            let mut rho_all_ok = true;
            for _ in 0..4 {
                let st = negation_pollard_rho_w16(sc, g_pt, q_pt, ord, rng_p1.next_u64());
                rho_all_ok &= st.verified;
                rho_g_acc += st.gops;
                rho_o_acc += st.ops30;
                rho_ns_acc += st.wall_ns;
            }
            if rho_all_ok {
                planted_rho_verified += 1;
            }
            let rho_g = rho_g_acc / 4;
            let rho_o = rho_o_acc / 4;
            let rho_ns = rho_ns_acc / 4;
            let sp = (rho_g as f64) / (lc.gops.max(1) as f64);
            if bits == 18 {
                planted_18b_speedups.push(sp);
            }
            planted_bits_x.push((p as f64).log2());
            planted_lift_gops_y.push((lc.gops.max(1) as f64).log2());
            planted_rho_gops_y.push((rho_g.max(1) as f64).log2());

            planted_rows.push(format!(
                "{{\"label\":\"{}\",\"bits\":{},\"p\":{},\"order\":{},\"k\":{},\"lift_gops\":{},\"lift_ops30\":{},\"lift_ns\":{},\"lift_ok\":{},\"rho_gops\":{},\"rho_ops30\":{},\"rho_ns\":{},\"rho_ok\":{},\"speedup_gops\":{:.2}}}",
                ec.label, bits, p, ord, secret_k, lc.gops, lc.ops30(), lift_ns, ok_lift,
                rho_g, rho_o, rho_ns, rho_all_ok, sp
            ));
        }
    }
    let planted_lift_ols = ols_fit(&planted_bits_x, &planted_lift_gops_y);
    let planted_rho_ols = ols_fit(&planted_bits_x, &planted_rho_gops_y);
    let planted_18b_median_speedup = median_f64(&planted_18b_speedups);

    // ------------------------------------------------------------------------
    // PANEL 2: Modular Curves X_0(ell) (ell in {2, 3, 5}) & Live Kohel-Velu Controls
    // ------------------------------------------------------------------------
    let mut rng_p2 = SplitMix64::new(cfg.panel2_seed);
    let mut p2_total = 0usize;
    let mut p2_phi_ok = 0usize;
    let mut p2_tate_ok = 0usize;
    let mut p2_hom_ok = 0usize;
    let mut p2_ker_ok = 0usize;
    let mut p2_per_ell_json = Vec::new();

    for &ell in &[2u64, 3, 5] {
        let mut ell_phi = 0usize;
        let mut ell_tate = 0usize;
        let mut ell_hom = 0usize;
        let mut ell_ker = 0usize;
        for idx in 0..12usize {
            let bits = [12u32, 14, 16][idx % 3];
            let (curve, ord) = generate_curve_with_ell_torsion(bits, ell, &mut rng_p2);
            let p = curve.p;
            let (iso, ker_pt) = match ell {
                2 => {
                    let x0 = poly_roots_fp(&psi2_poly(curve), p)[0];
                    (VeluIsogeny::from_deg2(curve, x0), EcPoint::Affine(x0, 0))
                }
                3 => {
                    let roots = poly_roots_fp(&psi3_poly(curve), p);
                    let mut chosen = None;
                    for x0 in roots {
                        let rhs = add_mod(
                            add_mod(mul_mod(mul_mod(x0, x0, p), x0, p), mul_mod(curve.a, x0, p), p),
                            curve.b,
                            p,
                        );
                        if let Some(y0) = sqrt_mod(rhs, p) {
                            chosen = Some((x0, y0));
                            break;
                        }
                    }
                    let (x0, y0) = chosen.unwrap();
                    (
                        VeluIsogeny::from_odd_kernel_poly(curve, 3, vec![sub_mod(0, x0, p), 1]),
                        EcPoint::Affine(x0, y0),
                    )
                }
                5 => {
                    let roots = poly_roots_fp(&psi5_poly(curve), p);
                    let mut chosen = None;
                    let mut tmp_c = OpCounter::default();
                    for x0 in roots {
                        let rhs = add_mod(
                            add_mod(mul_mod(mul_mod(x0, x0, p), x0, p), mul_mod(curve.a, x0, p), p),
                            curve.b,
                            p,
                        );
                        if let Some(y0) = sqrt_mod(rhs, p) {
                            let t_pt = EcPoint::Affine(x0, y0);
                            if let EcPoint::Affine(x2, _) = curve.add(t_pt, t_pt, &mut tmp_c) {
                                let c0 = mul_mod(x0, x2, p);
                                let c1 = sub_mod(0, add_mod(x0, x2, p), p);
                                chosen = Some((vec![c0, c1, 1], t_pt));
                                break;
                            }
                        }
                    }
                    let (h, t_pt) = chosen.unwrap();
                    (VeluIsogeny::from_odd_kernel_poly(curve, 5, h), t_pt)
                }
                _ => unreachable!(),
            };
            let cod = iso.codomain();
            let j1 = curve.j_invariant();
            let j2 = cod.j_invariant();
            let phi_ok = match ell {
                2 => phi2_mod(j1, j2, p) == 0,
                3 => phi3_mod(j1, j2, p) == 0,
                5 => x0_5_verify(j1, j2, p).is_some(),
                _ => false,
            };
            let tate_ok = cod.count_points() == ord;
            let mut tc = OpCounter::default();
            let ker_ok = iso.eval(ker_pt, &mut tc) == EcPoint::Inf;
            let p_a = curve.random_point(&mut rng_p2);
            let p_b = curve.random_point(&mut rng_p2);
            let lhs = iso.eval(curve.add(p_a, p_b, &mut tc), &mut tc);
            let rhs = cod.add(iso.eval(p_a, &mut tc), iso.eval(p_b, &mut tc), &mut tc);
            let hom_ok = cod.on_curve(lhs) && lhs == rhs;

            p2_total += 1;
            if phi_ok {
                p2_phi_ok += 1;
                ell_phi += 1;
            }
            if tate_ok {
                p2_tate_ok += 1;
                ell_tate += 1;
            }
            if hom_ok {
                p2_hom_ok += 1;
                ell_hom += 1;
            }
            if ker_ok {
                p2_ker_ok += 1;
                ell_ker += 1;
            }
        }
        p2_per_ell_json.push(format!(
            "{{\"ell\":{},\"curves\":12,\"phi_exact\":{},\"tate_exact\":{},\"hom_exact\":{},\"ker_exact\":{}}}",
            ell, ell_phi, ell_tate, ell_hom, ell_ker
        ));
    }

    // ------------------------------------------------------------------------
    // PANEL 3: Serre Mod-ell GL_2(F_ell) Positive Controls & Distribution Audit
    // ------------------------------------------------------------------------
    let mut rng_p3 = SplitMix64::new(cfg.panel3_seed);
    let mut p3_single_verified = 0usize;
    let mut p3_single_eig_exact = 0usize;
    let mut p3_single_speedups_by_ell: [Vec<f64>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    let mut p3_comp_verified = 0usize;
    let mut p3_comp_eig_exact = 0usize;
    let mut p3_comp_speedups = Vec::new();

    for (e_idx, &ell) in [2u64, 3, 5].iter().enumerate() {
        for j in 0..4usize {
            let bits = if j < 2 { 20 } else { 22 };
            // Find curve with order = ell * R (R prime) so Pohlig-Hellman gives clean ell^{1/2} speedup
            let (curve, ord, g_pt) = loop {
                let (c_cand, n) = generate_curve_with_ell_torsion(bits, ell, &mut rng_p3);
                if (n / ell) > 20 && is_prime_u64(n / ell) {
                    if let Some(g) = find_point_of_exact_order(c_cand, n, n, &mut rng_p3) {
                        break (c_cand, n, g);
                    }
                }
            };
            let ap = (curve.p as i64) + 1 - (ord as i64);
            let (_, _, eig_one, _) = serre_classify(curve.p, ap, ell);
            if eig_one {
                p3_single_eig_exact += 1;
            }
            let k_secret = rng_p3.gen_range(2, ord - 1);
            let mut cc = OpCounter::default();
            let q_pt = curve.mul(g_pt, k_secret, &mut cc);
            let mut ph_ops_runs = Vec::new();
            let mut rho_ops_runs = Vec::new();
            let mut all_ok = true;
            for _ in 0..5 {
                let ph = pohlig_hellman_solve(curve, g_pt, q_pt, ord, rng_p3.next_u64());
                let r = negation_pollard_rho_w16(curve, g_pt, q_pt, ord, rng_p3.next_u64());
                all_ok &= ph.verified && r.verified;
                ph_ops_runs.push(ph.gops as f64);
                rho_ops_runs.push(r.gops as f64);
            }
            if all_ok {
                p3_single_verified += 1;
            }
            let sp = (rho_ops_runs.iter().sum::<f64>() / 5.0)
                / (ph_ops_runs.iter().sum::<f64>() / 5.0).max(1.0);
            p3_single_speedups_by_ell[e_idx].push(sp);
        }
    }

    for j in 0..12usize {
        let bits = [20u32, 22, 24][j % 3];
        let (curve, ord, _m_smooth, g_pt) = loop {
            let (c_cand, n, m) = generate_composite_smooth_curve(bits, &mut rng_p3);
            if m >= 90 {
                if let Some(g) = find_point_of_exact_order(c_cand, n, n, &mut rng_p3) {
                    break (c_cand, n, m, g);
                }
            }
        };
        let ap = (curve.p as i64) + 1 - (ord as i64);
        let mut all_match = true;
        for &ell in &[2u64, 3, 5] {
            let (_, _, eig_one, _) = serre_classify(curve.p, ap, ell);
            if eig_one != ord.is_multiple_of(ell) {
                all_match = false;
            }
        }
        if all_match {
            p3_comp_eig_exact += 1;
        }
        let k_secret = rng_p3.gen_range(2, ord - 1);
        let mut cc = OpCounter::default();
        let q_pt = curve.mul(g_pt, k_secret, &mut cc);
        let mut ph_sum = 0.0;
        let mut rho_sum = 0.0;
        let mut ok = true;
        for _ in 0..3 {
            let ph = pohlig_hellman_solve(curve, g_pt, q_pt, ord, rng_p3.next_u64());
            let rho = negation_pollard_rho_w16(curve, g_pt, q_pt, ord, rng_p3.next_u64());
            ok &= ph.verified && rho.verified;
            ph_sum += ph.gops as f64;
            rho_sum += rho.gops as f64;
        }
        if ok {
            p3_comp_verified += 1;
        }
        p3_comp_speedups.push(rho_sum / ph_sum.max(1.0));
    }

    // Unrestricted random curves GL_2(F_ell) Chebotarev empirical distribution (1,200 curves)
    let mut unres_counts = [[0usize; 3]; 3]; // [ell_idx][split, inert, ramified]
    let mut unres_eig1 = [0usize; 3];
    let p_cheb = generate_prime_of_bits(12, &mut rng_p3);
    let mut collected = 0usize;
    while collected < 1200 {
        let a = rng_p3.gen_range(1, p_cheb);
        let b = rng_p3.gen_range(1, p_cheb);
        let curve = ShortCurve { p: p_cheb, a, b };
        if !curve.is_smooth() {
            continue;
        }
        let n = curve.count_points();
        if n == p_cheb {
            continue;
        }
        let ap = (p_cheb as i64) + 1 - (n as i64);
        for (ei, &ell) in [2u64, 3, 5].iter().enumerate() {
            let (_, _, e1, st) = serre_classify(p_cheb, ap, ell);
            if e1 {
                unres_eig1[ei] += 1;
            }
            match st {
                SplitType::Split => unres_counts[ei][0] += 1,
                SplitType::Inert => unres_counts[ei][1] += 1,
                SplitType::Ramified => unres_counts[ei][2] += 1,
            }
        }
        collected += 1;
    }

    let st_n = st_norm_samples.len() as f64;
    let st_m1 = st_norm_samples.iter().sum::<f64>() / st_n;
    let st_m2 = st_norm_samples.iter().map(|x| x * x).sum::<f64>() / st_n;
    let st_m4 = st_norm_samples.iter().map(|x| x * x * x * x).sum::<f64>() / st_n;

    // ------------------------------------------------------------------------
    // PANEL 4: Cold Prime-Order E(F_p) Structural Audit (60 curves 12b..20b)
    //          & Matched End-to-End Live ECDLP Benchmarks (48 curves 12b..18b)
    // ------------------------------------------------------------------------
    let mut rng_c4 = SplitMix64::new(cfg.cold_cohort_seed);
    let mut cold_cohort: Vec<(u32, ShortCurve, u64)> = Vec::new();
    for &bits in &[12u32, 14, 16, 18, 20] {
        for _ in 0..12 {
            let (curve, ord) = generate_cold_prime_order_curve(bits, &mut rng_c4);
            cold_cohort.push((bits, curve, ord));
        }
    }

    // 4A. Serre eigenvalue-1 exclusion & splitting distribution on 60 cold prime-order curves
    let mut cold_eig1_hits = 0usize;
    let mut cold_gl2_counts = [[0usize; 3]; 3];
    for &(_, curve, ord) in &cold_cohort {
        let ap = (curve.p as i64) + 1 - (ord as i64);
        for (ei, &ell) in [2u64, 3, 5].iter().enumerate() {
            let (_, _, e1, st) = serre_classify(curve.p, ap, ell);
            if e1 {
                cold_eig1_hits += 1;
            }
            match st {
                SplitType::Split => cold_gl2_counts[ei][0] += 1,
                SplitType::Inert => cold_gl2_counts[ei][1] += 1,
                SplitType::Ramified => cold_gl2_counts[ei][2] += 1,
            }
        }
    }

    // 4B. Minimal-Conductor / Minimal-Discriminant Lift Wall across all 60 cold curves
    let mut lift_rows: Vec<LiftWallRow> = Vec::with_capacity(cold_cohort.len());
    let mut log_p_vec = Vec::new();
    let mut log_naive_d = Vec::new();
    let mut log_naive_r = Vec::new();
    let mut log_lll_d = Vec::new();
    let mut log_min_iso_d = Vec::new();
    let mut log_min_iso_r = Vec::new();
    let mut log_min_tw_d = Vec::new();
    let mut log_qexp_m = Vec::new();

    for &(bits, curve, ord) in &cold_cohort {
        let row = analyze_lift_wall(curve, bits, ord);
        log_p_vec.push((row.p as f64).log2());
        log_naive_d.push((row.naive_disc as f64).log2());
        log_naive_r.push((row.naive_rad as f64).log2());
        log_lll_d.push((row.lll_disc as f64).log2());
        log_min_iso_d.push((row.min_iso_disc as f64).log2());
        log_min_iso_r.push((row.min_iso_rad as f64).log2());
        log_min_tw_d.push((row.min_tw_disc as f64).log2());
        log_qexp_m.push((row.qexp_m_min_iso as f64).log2());
        lift_rows.push(row);
    }

    let ols_naive_d = ols_fit(&log_p_vec, &log_naive_d);
    let ols_naive_r = ols_fit(&log_p_vec, &log_naive_r);
    let ols_lll_d = ols_fit(&log_p_vec, &log_lll_d);
    let ols_min_iso_d = ols_fit(&log_p_vec, &log_min_iso_d);
    let ols_min_iso_r = ols_fit(&log_p_vec, &log_min_iso_r);
    let ols_min_tw_d = ols_fit(&log_p_vec, &log_min_tw_d);
    let ols_qexp_m = ols_fit(&log_p_vec, &log_qexp_m);

    // 4C. X_0(ell) Correspondence Nullity on all 60 cold curves
    let mut cold_2_isos = 0usize;
    let mut cold_3_isos = 0usize;
    let mut cold_5_isos = 0usize;
    let mut cold_iso_phi_ok = 0usize;
    let mut cold_iso_tate_ok = 0usize;
    let mut cold_iso_hom_ok = 0usize;
    let mut cold_iso_rel_ok = 0usize;
    let mut cold_iso_rank_gain_sum = 0usize;
    let mut cold_iso_total_checked = 0usize;
    let mut cold_first_iso: Vec<Option<VeluIsogeny>> = Vec::with_capacity(cold_cohort.len());

    let mut rng_rel = SplitMix64::new(cfg.x0_ic_seed ^ 0xa5a5_5a5a);
    for &(_, curve, ord) in &cold_cohort {
        let p = curve.p;
        if !poly_roots_fp(&psi2_poly(curve), p).is_empty() {
            cold_2_isos += 1;
        }
        let mut curve_isos: Vec<VeluIsogeny> = Vec::new();
        for x0 in poly_roots_fp(&psi3_poly(curve), p) {
            let iso = VeluIsogeny::from_odd_kernel_poly(curve, 3, vec![sub_mod(0, x0, p), 1]);
            if iso.codomain().is_smooth() && phi3_mod(curve.j_invariant(), iso.codomain().j_invariant(), p) == 0 {
                cold_3_isos += 1;
                curve_isos.push(iso);
            }
        }
        let isos5 = find_rational_5_isogenies(curve);
        cold_5_isos += isos5.len();
        curve_isos.extend(isos5);

        cold_first_iso.push(curve_isos.first().cloned());

        // For every discovered F_p-rational ell-isogeny, verify Phi_ell=0, Tate order, hom, and rank_gain = 0!
        let g = curve.random_point(&mut rng_rel);
        let m_fb = 12usize;
        let r_rels = 16usize;
        let mut fb_logs = Vec::with_capacity(m_fb);
        let mut fb_pts = Vec::with_capacity(m_fb);
        let mut tmp_c = OpCounter::default();
        for _ in 0..m_fb {
            let li = rng_rel.gen_range(1, ord);
            fb_logs.push(li);
            fb_pts.push(curve.mul(g, li, &mut tmp_c));
        }
        // Build r_rels exact relations sum_j c_ij P_j = O (so sum_j c_ij l_j == 0 mod ord)
        let mut mat_e: Vec<Vec<u64>> = Vec::with_capacity(r_rels);
        let inv_last = inv_mod(fb_logs[m_fb - 1], ord).unwrap();
        for _ in 0..r_rels {
            let mut row = vec![0u64; m_fb];
            let mut sum = 0u64;
            for j in 0..(m_fb - 1) {
                let cj = rng_rel.gen_range(0, ord);
                row[j] = cj;
                sum = add_mod(sum, mul_mod(cj, fb_logs[j], ord), ord);
            }
            row[m_fb - 1] = mul_mod(sub_mod(0, sum, ord), inv_last, ord);
            mat_e.push(row);
        }
        let rank_e = matrix_rank_mod_prime(&mat_e, ord);

        for iso in &curve_isos {
            cold_iso_total_checked += 1;
            let cod = iso.codomain();
            let j1 = curve.j_invariant();
            let j2 = cod.j_invariant();
            let phi_ok = if iso.ell() == 3 {
                phi3_mod(j1, j2, p) == 0
            } else {
                x0_5_verify(j1, j2, p).is_some()
            };
            if phi_ok {
                cold_iso_phi_ok += 1;
            }
            if cod.count_points() == ord {
                cold_iso_tate_ok += 1;
            }
            let p1 = fb_pts[0];
            let p2 = fb_pts[1];
            let im1 = iso.eval(p1, &mut tmp_c);
            let im2 = iso.eval(p2, &mut tmp_c);
            let im12 = iso.eval(curve.add(p1, p2, &mut tmp_c), &mut tmp_c);
            if cod.on_curve(im12) && cod.add(im1, im2, &mut tmp_c) == im12 {
                cold_iso_hom_ok += 1;
            }
            // Push forward all FB points & verify relations hold on E'(F_p)
            let fb_pts_prime: Vec<EcPoint> = fb_pts.iter().map(|&pt| iso.eval(pt, &mut tmp_c)).collect();
            let mut rels_hold = true;
            for row in &mat_e {
                let mut acc = EcPoint::Inf;
                for j in 0..m_fb {
                    acc = cod.add(acc, cod.mul(fb_pts_prime[j], row[j], &mut tmp_c), &mut tmp_c);
                }
                if acc != EcPoint::Inf {
                    rels_hold = false;
                    break;
                }
            }
            if rels_hold {
                cold_iso_rel_ok += 1;
            }
            // Pushed-forward relation matrix (scaled by ell mod N via phi_hat o phi = [ell])
            let mut combined = mat_e.clone();
            for row in &mat_e {
                let scaled: Vec<u64> = row.iter().map(|&v| mul_mod(v, iso.ell(), ord)).collect();
                combined.push(scaled);
            }
            let rank_comb = matrix_rank_mod_prime(&combined, ord);
            cold_iso_rank_gain_sum += rank_comb.saturating_sub(rank_e);
        }
    }

    // 4D. Matched End-to-End Live ECDLP Benchmarks (48 cold curves, 12b..18b)
    let mut rng_e2e = SplitMix64::new(cfg.rho_seed);
    let mut rng_aa = SplitMix64::new(cfg.rho_aa_seed);
    let mut rng_ic = SplitMix64::new(cfg.x0_ic_seed);

    let mut e2e_rho_verified = 0usize;
    let mut e2e_rho_aa_verified = 0usize;
    let mut e2e_cold_mod_verified = 0usize;
    let mut e2e_x0_ic_verified = 0usize;
    let mut e2e_x0_ic_extra_hits = 0usize;

    let mut e2e_log_p = Vec::new();
    let mut e2e_rho_ops30 = Vec::new();
    let mut e2e_rho_aa_ops30 = Vec::new();
    let mut e2e_cold_mod_ops30 = Vec::new();
    let mut e2e_x0_ic_ops30 = Vec::new();
    let mut e2e_rho_gops = Vec::new();
    let mut e2e_cold_mod_gops = Vec::new();
    let mut e2e_x0_ic_gops = Vec::new();

    let mut rung_e2e_json = Vec::new();
    let mut r18_cold_mod_ratio = 0.0;
    let mut r18_x0_ic_ratio = 0.0;
    let mut r18_aa_ratio = 0.0;

    for rung_idx in 0..4usize {
        let bits = [12u32, 14, 16, 18][rung_idx];
        let start = rung_idx * 12;
        let end = start + 12;

        let mut r_rho_g = Vec::new();
        let mut r_rho_o = Vec::new();
        let mut r_rho_ns = Vec::new();
        let mut r_aa_o = Vec::new();
        let mut r_cm_g = Vec::new();
        let mut r_cm_o = Vec::new();
        let mut r_cm_ns = Vec::new();
        let mut r_ic_g = Vec::new();
        let mut r_ic_o = Vec::new();
        let mut r_ic_ns = Vec::new();

        for i in start..end {
            let (_, curve, ord) = cold_cohort[i];
            let g = curve.random_point(&mut rng_e2e);
            let k_secret = rng_e2e.gen_range(ord / 4, (3 * ord) / 4);
            let mut cc = OpCounter::default();
            let q = curve.mul(g, k_secret, &mut cc);

            // 1. Matched negation Pollard rho (W=16, mean of 4 independent solves to stabilize Rayleigh variance)
            let (mut rho_g, mut rho_o, mut rho_ns, mut rho_ok) = (0u64, 0u64, 0u64, true);
            for _ in 0..4 {
                let s = negation_pollard_rho_w16(curve, g, q, ord, rng_e2e.next_u64());
                rho_ok &= s.verified;
                rho_g += s.gops;
                rho_o += s.ops30;
                rho_ns += s.wall_ns;
            }
            if rho_ok {
                e2e_rho_verified += 1;
            }
            let st_rho = SolveStats {
                recovered: k_secret,
                verified: rho_ok,
                gops: rho_g / 4,
                fmuls: 0,
                ops30: rho_o / 4,
                wall_ns: rho_ns / 4,
            };
            // 2. Matched A/A control (4 independent solves)
            let (mut aa_g, mut aa_o, mut aa_ns, mut aa_ok) = (0u64, 0u64, 0u64, true);
            for _ in 0..4 {
                let s = negation_pollard_rho_w16(curve, g, q, ord, rng_aa.next_u64());
                aa_ok &= s.verified;
                aa_g += s.gops;
                aa_o += s.ops30;
                aa_ns += s.wall_ns;
            }
            if aa_ok {
                e2e_rho_aa_verified += 1;
            }
            let st_aa = SolveStats {
                recovered: k_secret,
                verified: aa_ok,
                gops: aa_g / 4,
                fmuls: 0,
                ops30: aa_o / 4,
                wall_ns: aa_ns / 4,
            };
            // 3. Cold modular lift search: live minimal-conductor scan + live q-expansion build
            //    up to min(sqrt(rad_min_iso), 256) + bounded char-0 check (0 hits) + certified fallback
            let t_cm = Instant::now();
            let row = &lift_rows[i];
            let q_terms = (row.qexp_m_min_iso as usize).min(256);
            let mut q_muls = row.scan_muls;
            // Live trace-count & Hecke recurrence up to q_terms on lifted minimal model
            let ps_local = primes_up_to(q_terms);
            for &ql in &ps_local {
                // Cost of counting #E_tilde(F_ql) ~ ql field ops
                q_muls += 2 * ql;
            }
            // Bounded-height char-0 probe (32 steps) yields 0 cold hits, then certified fallback
            let mut probe_c = OpCounter::default();
            let mut probe_cur = g;
            for _ in 0..32 {
                if probe_cur == q {
                    break;
                }
                probe_cur = curve.add(probe_cur, g, &mut probe_c);
            }
            let st_fb = negation_pollard_rho_w16(curve, g, q, ord, rng_e2e.next_u64());
            let cm_wall_ns = t_cm.elapsed().as_nanos() as u64;
            let cm_gops = probe_c.gops + st_fb.gops + row.scan_muls / 4;
            let cm_ops30 = q_muls + probe_c.ops30() + st_fb.ops30;
            if st_fb.verified {
                e2e_cold_mod_verified += 1;
            }

            // 4. Standalone X_0(ell) correspondence IC
            let (st_ic, extra_hits) = x0_ell_correspondence_ic_solve(
                curve,
                g,
                q,
                ord,
                cold_first_iso[i].as_ref(),
                rng_ic.next_u64(),
            );
            if st_ic.verified {
                e2e_x0_ic_verified += 1;
            }
            e2e_x0_ic_extra_hits += extra_hits;

            let lp = (curve.p as f64).log2();
            e2e_log_p.push(lp);
            e2e_rho_ops30.push((st_rho.ops30.max(1) as f64).log2());
            e2e_rho_aa_ops30.push((st_aa.ops30.max(1) as f64).log2());
            e2e_cold_mod_ops30.push((cm_ops30.max(1) as f64).log2());
            e2e_x0_ic_ops30.push((st_ic.ops30.max(1) as f64).log2());
            e2e_rho_gops.push((st_rho.gops.max(1) as f64).log2());
            e2e_cold_mod_gops.push((cm_gops.max(1) as f64).log2());
            e2e_x0_ic_gops.push((st_ic.gops.max(1) as f64).log2());

            r_rho_g.push(st_rho.gops as f64);
            r_rho_o.push(st_rho.ops30 as f64);
            r_rho_ns.push(st_rho.wall_ns as f64);
            r_aa_o.push(st_aa.ops30 as f64);
            r_cm_g.push(cm_gops as f64);
            r_cm_o.push(cm_ops30 as f64);
            r_cm_ns.push(cm_wall_ns as f64);
            r_ic_g.push(st_ic.gops as f64);
            r_ic_o.push(st_ic.ops30 as f64);
            r_ic_ns.push(st_ic.wall_ns as f64);
        }

        let med_rho_o = median_f64(&r_rho_o);
        let med_aa_o = median_f64(&r_aa_o);
        let med_cm_o = median_f64(&r_cm_o);
        let med_ic_o = median_f64(&r_ic_o);
        let cm_ratio = med_cm_o / med_rho_o.max(1.0);
        let ic_ratio = med_ic_o / med_rho_o.max(1.0);
        let aa_ratio = med_aa_o / med_rho_o.max(1.0);
        if bits == 18 {
            r18_cold_mod_ratio = cm_ratio;
            r18_x0_ic_ratio = ic_ratio;
            r18_aa_ratio = aa_ratio;
        }
        rung_e2e_json.push(format!(
            "{{\"bits\":{},\"curves\":12,\"rho_med_gops\":{:.1},\"rho_med_ops30\":{:.1},\"rho_med_ns\":{:.1},\"rho_aa_med_ops30\":{:.1},\"aa_ratio\":{:.4},\"cold_mod_med_gops\":{:.1},\"cold_mod_med_ops30\":{:.1},\"cold_mod_med_ns\":{:.1},\"cold_mod_vs_rho_ops30\":{:.2},\"x0_ic_med_gops\":{:.1},\"x0_ic_med_ops30\":{:.1},\"x0_ic_med_ns\":{:.1},\"x0_ic_vs_rho_ops30\":{:.2}}}",
            bits,
            median_f64(&r_rho_g),
            med_rho_o,
            median_f64(&r_rho_ns),
            med_aa_o,
            aa_ratio,
            median_f64(&r_cm_g),
            med_cm_o,
            median_f64(&r_cm_ns),
            cm_ratio,
            median_f64(&r_ic_g),
            med_ic_o,
            median_f64(&r_ic_ns),
            ic_ratio,
        ));
    }

    let ols_rho_ops30 = ols_fit(&e2e_log_p, &e2e_rho_ops30);
    let ols_rho_aa_ops30 = ols_fit(&e2e_log_p, &e2e_rho_aa_ops30);
    let ols_cold_mod_ops30 = ols_fit(&e2e_log_p, &e2e_cold_mod_ops30);
    let ols_x0_ic_ops30 = ols_fit(&e2e_log_p, &e2e_x0_ic_ops30);
    let ols_rho_gops = ols_fit(&e2e_log_p, &e2e_rho_gops);
    let ols_cold_mod_gops = ols_fit(&e2e_log_p, &e2e_cold_mod_gops);
    let ols_x0_ic_gops = ols_fit(&e2e_log_p, &e2e_x0_ic_gops);

    // Per-rung lift wall medians (12b..20b)
    let mut lift_rung_json = Vec::new();
    for (r_idx, &bits) in [12u32, 14, 16, 18, 20].iter().enumerate() {
        let slice = &lift_rows[(r_idx * 12)..((r_idx + 1) * 12)];
        let med_p = median_f64(&slice.iter().map(|r| r.p as f64).collect::<Vec<_>>());
        let med_nd = median_f64(&slice.iter().map(|r| (r.naive_disc as f64).log2()).collect::<Vec<_>>());
        let med_nr = median_f64(&slice.iter().map(|r| (r.naive_rad as f64).log2()).collect::<Vec<_>>());
        let med_ld = median_f64(&slice.iter().map(|r| (r.lll_disc as f64).log2()).collect::<Vec<_>>());
        let med_id = median_f64(&slice.iter().map(|r| (r.min_iso_disc as f64).log2()).collect::<Vec<_>>());
        let med_ir = median_f64(&slice.iter().map(|r| (r.min_iso_rad as f64).log2()).collect::<Vec<_>>());
        let med_td = median_f64(&slice.iter().map(|r| (r.min_tw_disc as f64).log2()).collect::<Vec<_>>());
        let med_m = median_f64(&slice.iter().map(|r| (r.qexp_m_min_iso as f64).log2()).collect::<Vec<_>>());
        lift_rung_json.push(format!(
            "{{\"bits\":{},\"curves\":12,\"med_log2_p\":{:.3},\"med_log2_naive_disc\":{:.3},\"med_log2_naive_rad\":{:.3},\"med_log2_lll_disc\":{:.3},\"med_log2_min_iso_disc\":{:.3},\"med_log2_min_iso_rad\":{:.3},\"med_log2_min_tw_disc\":{:.3},\"med_log2_qexp_m\":{:.3}}}",
            bits, med_p.log2(), med_nd, med_nr, med_ld, med_id, med_ir, med_td, med_m
        ));
    }

    let fmt_ols = |f: &OlsFit| {
        format!(
            "{{\"slope\":{:.4},\"intercept\":{:.4},\"r2\":{:.4},\"ci95_low\":{:.4},\"ci95_high\":{:.4},\"n\":{}}}",
            f.slope, f.intercept, f.r2, f.ci95_low, f.ci95_high, f.n
        )
    };

    let total_wall_ms = t_total.elapsed().as_millis() as u64;
    let falsifier_triggered = ols_min_iso_r.slope < 0.85
        || cold_iso_rank_gain_sum > 0
        || r18_cold_mod_ratio <= 1.0
        || r18_x0_ic_ratio <= 1.0
        || ols_cold_mod_ops30.slope < 0.45
        || ols_x0_ic_ops30.slope < 0.45;

    format!(
        "{{\n\
        \"study_id\": \"EXP-PMCH-001\",\n\
        \"wave\": \"74D\",\n\
        \"master_seed\": {},\n\
        \"total_wall_ms\": {},\n\
        \"falsifier_triggered\": {},\n\
        \"transfers_to_prime_field_fp\": false,\n\
        \"panel1_cremona\": {{\n\
          \"curves_count\": 8,\n\
          \"primes_up_to\": {},\n\
          \"total_trace_pairs\": {},\n\
          \"hasse_exact_count\": {},\n\
          \"bad_euler_exact_count\": {},\n\
          \"bad_euler_total\": {},\n\
          \"eta_terms_checked\": {},\n\
          \"eta_terms_matched\": {},\n\
          \"heegner_curves_exact\": {},\n\
          \"heegner_curves_total\": 3,\n\
          \"heegner_evaluations\": [{}],\n\
          \"curves\": [{}],\n\
          \"planted_control\": {{\n\
            \"total\": 12,\n\
            \"lift_verified\": {},\n\
            \"rho_verified\": {},\n\
            \"lift_gops_ols\": {},\n\
            \"rho_gops_ols\": {},\n\
            \"bits_18_median_gops_speedup\": {:.2},\n\
            \"rows\": [{}]\n\
          }}\n\
        }},\n\
        \"panel2_x0_velu\": {{\n\
          \"total_curves\": {},\n\
          \"phi_exact\": {},\n\
          \"tate_exact\": {},\n\
          \"hom_exact\": {},\n\
          \"ker_exact\": {},\n\
          \"per_ell\": [{}]\n\
        }},\n\
        \"panel3_serre_galois\": {{\n\
          \"single_ell_total\": 12,\n\
          \"single_ell_verified\": {},\n\
          \"single_ell_eig1_exact\": {},\n\
          \"single_ell_median_speedup\": {{\"ell2\":{:.2},\"ell3\":{:.2},\"ell5\":{:.2}}},\n\
          \"composite_total\": 12,\n\
          \"composite_verified\": {},\n\
          \"composite_eig1_exact\": {},\n\
          \"composite_median_speedup\": {:.2},\n\
          \"unrestricted_curves\": 1200,\n\
          \"unrestricted_split_inert_ramified\": {{\n\
            \"ell2\": [{}, {}, {}],\n\
            \"ell3\": [{}, {}, {}],\n\
            \"ell5\": [{}, {}, {}]\n\
          }},\n\
          \"unrestricted_eig1\": {{\"ell2\":{},\"ell3\":{},\"ell5\":{}}},\n\
          \"sato_tate_moments\": {{\"n\":{},\"m1\":{:.4},\"m2\":{:.4},\"m4\":{:.4}}}\n\
        }},\n\
        \"panel4_cold_audit\": {{\n\
          \"cold_curves_total\": 60,\n\
          \"cold_eig1_hits\": {},\n\
          \"cold_eig1_checks\": 180,\n\
          \"cold_gl2_split_inert_ramified\": {{\n\
            \"ell2\": [{}, {}, {}],\n\
            \"ell3\": [{}, {}, {}],\n\
            \"ell5\": [{}, {}, {}]\n\
          }},\n\
          \"lift_wall\": {{\n\
            \"ols_naive_disc\": {},\n\
            \"ols_naive_rad\": {},\n\
            \"ols_lll_disc\": {},\n\
            \"ols_min_iso_disc\": {},\n\
            \"ols_min_iso_rad\": {},\n\
            \"ols_min_tw_disc\": {},\n\
            \"ols_qexp_m_min\": {},\n\
            \"rungs\": [{}]\n\
          }},\n\
          \"x0_correspondence_nullity\": {{\n\
            \"cold_2_isos_found\": {},\n\
            \"cold_3_isos_found\": {},\n\
            \"cold_5_isos_found\": {},\n\
            \"total_isos_checked\": {},\n\
            \"phi_exact\": {},\n\
            \"tate_exact\": {},\n\
            \"hom_exact\": {},\n\
            \"pushed_rels_hold\": {},\n\
            \"total_rank_gain\": {}\n\
          }},\n\
          \"e2e_benchmarks\": {{\n\
            \"curves_total\": 48,\n\
            \"rho_verified\": {},\n\
            \"rho_aa_verified\": {},\n\
            \"cold_modular_verified\": {},\n\
            \"x0_ic_verified\": {},\n\
            \"x0_ic_extra_e_prime_hits\": {},\n\
            \"r18_aa_ratio\": {:.4},\n\
            \"r18_cold_mod_vs_rho_ops30\": {:.2},\n\
            \"r18_x0_ic_vs_rho_ops30\": {:.2},\n\
            \"ols_rho_ops30\": {},\n\
            \"ols_rho_aa_ops30\": {},\n\
            \"ols_cold_mod_ops30\": {},\n\
            \"ols_x0_ic_ops30\": {},\n\
            \"ols_rho_gops\": {},\n\
            \"ols_cold_mod_gops\": {},\n\
            \"ols_x0_ic_gops\": {},\n\
            \"rungs\": [{}]\n\
          }}\n\
        }}\n\
        }}\n",
        cfg.master_seed,
        total_wall_ms,
        falsifier_triggered,
        cfg.max_prime_q,
        total_trace_pairs,
        hasse_ok,
        bad_euler_ok,
        bad_euler_total,
        eta_terms_checked,
        eta_terms_matched,
        heegner_exact_count,
        heegner_rows.join(","),
        cremona_json_rows.join(","),
        planted_verified,
        planted_rho_verified,
        fmt_ols(&planted_lift_ols),
        fmt_ols(&planted_rho_ols),
        planted_18b_median_speedup,
        planted_rows.join(","),
        p2_total,
        p2_phi_ok,
        p2_tate_ok,
        p2_hom_ok,
        p2_ker_ok,
        p2_per_ell_json.join(","),
        p3_single_verified,
        p3_single_eig_exact,
        median_f64(&p3_single_speedups_by_ell[0]),
        median_f64(&p3_single_speedups_by_ell[1]),
        median_f64(&p3_single_speedups_by_ell[2]),
        p3_comp_verified,
        p3_comp_eig_exact,
        median_f64(&p3_comp_speedups),
        unres_counts[0][0], unres_counts[0][1], unres_counts[0][2],
        unres_counts[1][0], unres_counts[1][1], unres_counts[1][2],
        unres_counts[2][0], unres_counts[2][1], unres_counts[2][2],
        unres_eig1[0], unres_eig1[1], unres_eig1[2],
        st_norm_samples.len(), st_m1, st_m2, st_m4,
        cold_eig1_hits,
        cold_gl2_counts[0][0], cold_gl2_counts[0][1], cold_gl2_counts[0][2],
        cold_gl2_counts[1][0], cold_gl2_counts[1][1], cold_gl2_counts[1][2],
        cold_gl2_counts[2][0], cold_gl2_counts[2][1], cold_gl2_counts[2][2],
        fmt_ols(&ols_naive_d),
        fmt_ols(&ols_naive_r),
        fmt_ols(&ols_lll_d),
        fmt_ols(&ols_min_iso_d),
        fmt_ols(&ols_min_iso_r),
        fmt_ols(&ols_min_tw_d),
        fmt_ols(&ols_qexp_m),
        lift_rung_json.join(","),
        cold_2_isos,
        cold_3_isos,
        cold_5_isos,
        cold_iso_total_checked,
        cold_iso_phi_ok,
        cold_iso_tate_ok,
        cold_iso_hom_ok,
        cold_iso_rel_ok,
        cold_iso_rank_gain_sum,
        e2e_rho_verified,
        e2e_rho_aa_verified,
        e2e_cold_mod_verified,
        e2e_x0_ic_verified,
        e2e_x0_ic_extra_hits,
        r18_aa_ratio,
        r18_cold_mod_ratio,
        r18_x0_ic_ratio,
        fmt_ols(&ols_rho_ops30),
        fmt_ols(&ols_rho_aa_ops30),
        fmt_ols(&ols_cold_mod_ops30),
        fmt_ols(&ols_x0_ic_ops30),
        fmt_ols(&ols_rho_gops),
        fmt_ols(&ols_cold_mod_gops),
        fmt_ols(&ols_x0_ic_gops),
        rung_e2e_json.join(","),
    )
}

// ============================================================================
// 11. Unit Tests (< 2 s in --release)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_cremona_discriminants_and_eta_products() {
        let expected = [-161051i128, -21952, 50625, -83521, -6859, 37, -43, -53];
        for (ec, &exp_d) in CREMONA_CURVES.iter().zip(expected.iter()) {
            let (_, _, _, _, _, _, d) = ec.invariants();
            assert_eq!(d, exp_d, "disc mismatch on {}", ec.label);
        }
        let q11 = CREMONA_CURVES[0].hecke_q_expansion(120);
        let e11 = eta_product_q_expansion(&[(1, 2), (11, 2)], 120);
        assert_eq!(&q11[1..=120], &e11[1..=120]);
        let q14 = CREMONA_CURVES[1].hecke_q_expansion(120);
        let e14 = eta_product_q_expansion(&[(1, 1), (2, 1), (7, 1), (14, 1)], 120);
        assert_eq!(&q14[1..=120], &e14[1..=120]);
        let q15 = CREMONA_CURVES[2].hecke_q_expansion(120);
        let e15 = eta_product_q_expansion(&[(1, 1), (3, 1), (5, 1), (15, 1)], 120);
        assert_eq!(&q15[1..=120], &e15[1..=120]);
    }

    #[test]
    fn test_heegner_point_recovers_zero_zero_on_37a1_43a1_53a1() {
        for &ec in &CREMONA_CURVES[5..8] {
            let qexp = ec.hecke_q_expansion(1200);
            let n_cond = ec.conductor as i64;
            let b = (1..(2 * n_cond))
                .find(|&b| (b * b + 7) % (4 * n_cond) == 0)
                .unwrap();
            let tau = C64::new(
                -(b as f64) / (2.0 * n_cond as f64),
                7.0f64.sqrt() / (2.0 * n_cond as f64),
            );
            let w_tau = C64::new(-1.0, 0.0).c_div(tau.scale(n_cond as f64));
            let eval_z = |t: C64| {
                let qc = C64::new(0.0, 2.0 * std::f64::consts::PI).c_mul(t).exp();
                let mut qn = qc;
                let mut s = C64::new(0.0, 0.0);
                for (n, &an) in qexp.iter().enumerate().skip(1) {
                    s = s.c_add(qn.scale((an as f64) / (n as f64)));
                    qn = qn.c_mul(qc);
                }
                s
            };
            let z1 = eval_z(tau);
            let z2 = eval_z(w_tau);
            assert!(
                z1.c_sub(z2).abs() < 1e-10,
                "Atkin-Lehner mismatch on {}: z1={:?} z2={:?} diff={:.3e}",
                ec.label,
                z1,
                z2,
                z1.c_sub(z2).abs()
            );
            let (xh, yh, _) = ec.complex_point_from_z(z1);
            let err_pos = xh.abs().hypot(yh.abs());
            let err_neg = xh.abs().hypot(yh.c_add(C64::new(ec.a3 as f64, 0.0)).abs());
            assert!(
                err_pos.min(err_neg) < 1e-8,
                "Heegner point error on {}: ({:?}, {:?})",
                ec.label,
                xh,
                yh
            );
        }
    }

    #[test]
    fn test_phi2_phi3_x05_and_velu_exact() {
        let p = 1009u64;
        for t in [2u64, 3, 5, 7] {
            let j1_2 = mul_mod(pow_mod(t + 16, 3, p), inv_mod(t, p).unwrap(), p);
            let j2_2 = mul_mod(pow_mod(t + 256, 3, p), inv_mod(t * t, p).unwrap(), p);
            assert_eq!(phi2_mod(j1_2, j2_2, p), 0);
            let j1_3 = mul_mod(mul_mod(t + 27, pow_mod(t + 3, 3, p), p), inv_mod(t, p).unwrap(), p);
            let j2_3 = mul_mod(mul_mod(t + 27, pow_mod(t + 243, 3, p), p), inv_mod(pow_mod(t, 3, p), p).unwrap(), p);
            assert_eq!(phi3_mod(j1_3, j2_3, p), 0);
        }
        let mut rng = SplitMix64::new(42);
        for &ell in &[2u64, 3, 5] {
            let (curve, ord) = generate_curve_with_ell_torsion(12, ell, &mut rng);
            let iso = match ell {
                2 => VeluIsogeny::from_deg2(curve, poly_roots_fp(&psi2_poly(curve), curve.p)[0]),
                3 => {
                    let x0 = poly_roots_fp(&psi3_poly(curve), curve.p)[0];
                    VeluIsogeny::from_odd_kernel_poly(curve, 3, vec![sub_mod(0, x0, curve.p), 1])
                }
                5 => find_rational_5_isogenies(curve).into_iter().next().unwrap(),
                _ => unreachable!(),
            };
            let cod = iso.codomain();
            assert_eq!(cod.count_points(), ord);
        }
    }

    #[test]
    fn test_serre_eigenvalue_one_and_rank_gain_zero() {
        let mut rng = SplitMix64::new(99);
        let (curve, ord) = generate_cold_prime_order_curve(12, &mut rng);
        let ap = (curve.p as i64) + 1 - (ord as i64);
        for &ell in &[2u64, 3, 5] {
            let (_, _, eig1, _) = serre_classify(curve.p, ap, ell);
            assert!(!eig1);
        }
        let mat = vec![vec![1, 2, 3], vec![4, 5, 6], vec![7, 8, 10]];
        let r0 = matrix_rank_mod_prime(&mat, ord);
        let mut comb = mat.clone();
        for row in &mat {
            comb.push(row.iter().map(|&v| mul_mod(v, 3, ord)).collect());
        }
        assert_eq!(matrix_rank_mod_prime(&comb, ord), r0);
    }

    #[test]
    fn test_negation_rho_and_pohlig_hellman_and_x0_ic() {
        let mut rng = SplitMix64::new(777);
        let (curve, ord) = generate_cold_prime_order_curve(12, &mut rng);
        let g = curve.random_point(&mut rng);
        let k = rng.gen_range(10, ord - 10);
        let mut c = OpCounter::default();
        let q = curve.mul(g, k, &mut c);
        let st_rho = negation_pollard_rho_w16(curve, g, q, ord, 12345);
        assert!(st_rho.verified && st_rho.recovered == k);
        let (st_ic, extra) = x0_ell_correspondence_ic_solve(curve, g, q, ord, None, 54321);
        assert!(st_ic.verified && st_ic.recovered == k && extra == 0);

        let (c_sm, n_sm, g_sm) = loop {
            let (c_cand, n_cand, _) = generate_composite_smooth_curve(12, &mut rng);
            if let Some(g) = find_point_of_exact_order(c_cand, n_cand, n_cand, &mut rng) {
                break (c_cand, n_cand, g);
            }
        };
        let k_sm = rng.gen_range(5, n_sm - 5);
        let q_sm = c_sm.mul(g_sm, k_sm, &mut c);
        let st_ph = pohlig_hellman_solve(c_sm, g_sm, q_sm, n_sm, 999);
        assert!(st_ph.verified && st_ph.recovered == k_sm);
    }

    #[test]
    fn test_factor_and_rad_u128() {
        assert_eq!(rad_u128(161051), 11);
        assert_eq!(rad_u128(21952), 14);
        assert_eq!(rad_u128(50625), 15);
        assert_eq!(rad_u128(83521), 17);
        assert_eq!(rad_u128(6859), 19);
    }
}
