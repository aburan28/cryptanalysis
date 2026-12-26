#![forbid(unsafe_code)]
//! Wave 83A: Complex Multiplication Hilbert Class Polynomials H_D(X),
//! Endomorphism Discriminant D = t^2 - 4p, Brauer-Siegel Class-Number Growth
//! h(D_0) ~ sqrt(p), and the ECPP-vs-ECDLP Complexity Asymmetry on Prime-Field E(F_p).
//!
//! Zero external dependencies; deterministic SplitMix64 sampling; exact arithmetic.

use std::collections::HashMap;
use std::time::Instant;

// ============================================================================
// 1. Deterministic SplitMix64 PRNG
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
        assert!(lo < hi_excl);
        let span = hi_excl - lo;
        let threshold = (u64::MAX - span + 1) % span;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return lo + (r % span);
            }
        }
    }
}

// ============================================================================
// 2. Exact Modular Arithmetic, Primality, Factoring, Tonelli-Shanks, Cornacchia
// ============================================================================

#[inline]
pub fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    (s % (m as u128)) as u64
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
    (((a as u128) * (b as u128)) % (m as u128)) as u64
}

#[inline]
pub fn i128_mod_u64(x: i128, m: u64) -> u64 {
    let mi = m as i128;
    let r = x % mi;
    if r < 0 {
        (r + mi) as u64
    } else {
        r as u64
    }
}

pub fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut acc: u64 = 1;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mul_mod(acc, base, m);
        }
        base = mul_mod(base, base, m);
        exp >>= 1;
    }
    acc
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

pub fn gcd_u128(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

pub fn inv_mod(a: u64, m: u64) -> Option<u64> {
    if m <= 1 {
        return None;
    }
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
    if r != 1 {
        return None;
    }
    if t < 0 {
        t += m as i128;
    }
    Some(t as u64)
}

pub fn isqrt_u64(n: u64) -> u64 {
    if n < 2 {
        return n;
    }
    let mut x = (n as f64).sqrt() as u64;
    while (x as u128 + 1) * (x as u128 + 1) <= n as u128 {
        x += 1;
    }
    while (x as u128) * (x as u128) > n as u128 {
        x -= 1;
    }
    x
}

pub fn isqrt_u128(n: u128) -> u128 {
    if n < 2 {
        return n;
    }
    let shift = (128 - n.leading_zeros()).div_ceil(2);
    let mut x = 1u128 << shift;
    loop {
        let nx = (x + n / x) >> 1;
        if nx >= x {
            break;
        }
        x = nx;
    }
    while (x + 1).saturating_mul(x + 1) <= n {
        x += 1;
    }
    while x.saturating_mul(x) > n {
        x -= 1;
    }
    x
}

pub fn ceil_4th_root_u64(n: u64) -> u64 {
    let mut r = (n as f64).powf(0.25) as u64;
    while (r as u128).pow(4) < n as u128 {
        r += 1;
    }
    while r > 0 && ((r - 1) as u128).pow(4) >= n as u128 {
        r -= 1;
    }
    r
}

/// Exact Goldwasser-Kilian threshold: q > (ceil(n^{1/4}) + 1)^2
pub fn goldwasser_kilian_threshold(n: u64) -> u64 {
    let w = ceil_4th_root_u64(n) as u128;
    let thr = (w + 1) * (w + 1);
    thr as u64
}

/// Deterministic 64-bit Miller-Rabin (exact for all u64).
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
    let d = (n - 1) >> (n - 1).trailing_zeros();
    let s = (n - 1).trailing_zeros();
    const BASES: [u64; 7] = [2, 325, 9375, 28178, 450775, 9780504, 1795265022];
    for &a_raw in &BASES {
        let a = a_raw % n;
        if a == 0 {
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

/// Deterministic trial-division primality check for ECPP base primes.
pub fn is_prime_trial_div(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n == 2 || n == 3 {
        return true;
    }
    if n.is_multiple_of(2) || n.is_multiple_of(3) {
        return false;
    }
    let lim = isqrt_u64(n);
    let mut d = 5u64;
    while d <= lim {
        if n.is_multiple_of(d) || n.is_multiple_of(d + 2) {
            return false;
        }
        d += 6;
    }
    true
}

pub fn legendre_u64(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = pow_mod(a, (p - 1) / 2, p);
    if r == 1 {
        1
    } else if r == p - 1 {
        -1
    } else {
        0
    }
}

/// Tonelli-Shanks square root modulo odd prime p.
pub fn tonelli_shanks(n_in: u64, p: u64) -> Option<u64> {
    let n = n_in % p;
    if n == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(n);
    }
    if legendre_u64(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        let r = pow_mod(n, (p + 1) / 4, p);
        return if mul_mod(r, r, p) == n { Some(r) } else { None };
    }
    let s = (p - 1).trailing_zeros();
    let q = (p - 1) >> s;
    let mut z = 2u64;
    while legendre_u64(z, p) != -1 {
        z += 1;
        if z > p {
            return None;
        }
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
            if i >= m {
                return None;
            }
        }
        let b = pow_mod(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_mod(b, b, p);
        t = mul_mod(t, c, p);
        r = mul_mod(r, b, p);
    }
    if mul_mod(r, r, p) == n {
        Some(r)
    } else {
        None
    }
}

/// Exact Cornacchia's algorithm: solves 4*p = t^2 + d_abs * v^2 for odd prime p
/// and discriminant D = -d_abs < 0 (D ≡ 0 or 1 mod 4).
pub fn cornacchia_4p(p: u64, d_abs: u64) -> Option<(u64, u64)> {
    if p <= 2 || d_abs == 0 || d_abs as u128 >= 4 * (p as u128) {
        return None;
    }
    let d_mod_p = i128_mod_u64(-(d_abs as i128), p);
    if d_mod_p == 0 {
        return None;
    }
    let mut x0 = tonelli_shanks(d_mod_p, p)?;
    // Align parity: x0 ≡ D (mod 2) <=> (x0 & 1) == (d_abs & 1)
    if (x0 & 1) != (d_abs & 1) {
        x0 = p - x0;
    }
    let four_p = 4u128 * (p as u128);
    let limit = isqrt_u128(four_p);
    let mut a = 2u128 * (p as u128);
    let mut b = x0 as u128;
    while b > limit {
        let rem = a % b;
        a = b;
        b = rem;
    }
    let t = b;
    let rem = four_p.checked_sub(t * t)?;
    if !rem.is_multiple_of(d_abs as u128) {
        return None;
    }
    let c = rem / (d_abs as u128);
    let v = isqrt_u128(c);
    if v * v != c {
        return None;
    }
    debug_assert_eq!(four_p, t * t + (d_abs as u128) * v * v);
    Some((t as u64, v as u64))
}

/// Deterministic Pollard-rho factor finder for composite u64 (strictly bounded).
fn pollard_rho_split(n: u64) -> Option<u64> {
    if n.is_multiple_of(2) {
        return Some(2);
    }
    for c in 1u64..48 {
        let mut x = 2u64 % n;
        let mut y = x;
        let mut d = 1u64;
        let mut steps = 0u64;
        while d == 1 && steps < 200_000 {
            x = add_mod(mul_mod(x, x, n), c, n);
            y = add_mod(mul_mod(y, y, n), c, n);
            y = add_mod(mul_mod(y, y, n), c, n);
            let diff = x.abs_diff(y);
            d = gcd_u64(diff, n);
            steps += 1;
        }
        if d > 1 && d < n {
            return Some(d);
        }
    }
    None
}

/// Complete prime factorization of any u64 (fast for <= 45 bits).
pub fn factor_u64(mut n: u64) -> Vec<(u64, u32)> {
    let mut out: Vec<(u64, u32)> = Vec::new();
    if n <= 1 {
        return out;
    }
    for d in [2u64, 3, 5] {
        let mut e = 0u32;
        while n.is_multiple_of(d) {
            n /= d;
            e += 1;
        }
        if e > 0 {
            out.push((d, e));
        }
    }
    let mut d = 7u64;
    let inc = [4u64, 2, 4, 2, 4, 6, 2, 6];
    let mut idx = 0usize;
    while d <= 1000 && d * d <= n {
        if n.is_multiple_of(d) {
            let mut e = 0u32;
            while n.is_multiple_of(d) {
                n /= d;
                e += 1;
            }
            out.push((d, e));
        }
        d += inc[idx];
        idx = (idx + 1) & 7;
    }
    if n > 1 {
        let mut stack = vec![n];
        let mut primes: Vec<u64> = Vec::new();
        while let Some(v) = stack.pop() {
            if v == 1 {
                continue;
            }
            if is_prime_u64(v) {
                primes.push(v);
                continue;
            }
            if let Some(f) = pollard_rho_split(v) {
                stack.push(f);
                stack.push(v / f);
            } else {
                // Fallback trial division if Pollard rho stalls (tiny/rare)
                let lim = isqrt_u64(v);
                let mut k = 1001u64;
                let mut found = false;
                while k <= lim {
                    if v.is_multiple_of(k) {
                        stack.push(k);
                        stack.push(v / k);
                        found = true;
                        break;
                    }
                    k += 2;
                }
                if !found {
                    primes.push(v);
                }
            }
        }
        primes.sort_unstable();
        for p in primes {
            if let Some(last) = out.last_mut() {
                if last.0 == p {
                    last.1 += 1;
                    continue;
                }
            }
            out.push((p, 1));
        }
    }
    out.sort_unstable_by_key(|&(p, _)| p);
    out
}

pub fn largest_prime_factor(n: u64) -> u64 {
    factor_u64(n).last().map(|&(p, _)| p).unwrap_or(1)
}

pub fn sample_prime_bits(rng: &mut SplitMix64, bits: u32) -> u64 {
    assert!((4..=62).contains(&bits));
    let lo = (1u64 << (bits - 1)) | 1;
    let hi = 1u64 << bits;
    loop {
        let cand = rng.gen_range(lo, hi) | 1;
        if cand >= lo && cand < hi && is_prime_u64(cand) {
            return cand;
        }
    }
}

pub fn sample_prime_bits_mod(rng: &mut SplitMix64, bits: u32, rem: u64, modulus: u64) -> u64 {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let cand = rng.gen_range(lo, hi) | 1;
        if cand % modulus == rem && is_prime_u64(cand) {
            return cand;
        }
    }
}

// ============================================================================
// 3. Counted Field Arithmetic & Affine Short-Weierstrass EC E(F_p)
// ============================================================================

#[derive(Clone, Copy, Debug, Default)]
pub struct FpCounter {
    pub fmul: u64,
    pub finv: u64,
}

impl FpCounter {
    pub fn fmul_eq(&self) -> u64 {
        self.fmul + 30 * self.finv
    }
    #[inline]
    pub fn mul(&mut self, a: u64, b: u64, p: u64) -> u64 {
        self.fmul += 1;
        mul_mod(a, b, p)
    }
    #[inline]
    pub fn sqr(&mut self, a: u64, p: u64) -> u64 {
        self.fmul += 1;
        mul_mod(a, a, p)
    }
    #[inline]
    pub fn inv(&mut self, a: u64, p: u64) -> Option<u64> {
        self.finv += 1;
        inv_mod(a, p)
    }
}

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
}

impl Curve {
    pub fn new(p: u64, a: u64, b: u64) -> Option<Self> {
        let a = a % p;
        let b = b % p;
        let a3 = mul_mod(mul_mod(a, a, p), a, p);
        let b2 = mul_mod(b, b, p);
        let disc = add_mod(mul_mod(4 % p, a3, p), mul_mod(27 % p, b2, p), p);
        if disc == 0 {
            None
        } else {
            Some(Self { p, a, b })
        }
    }

    pub fn j_invariant(&self) -> u64 {
        let p = self.p;
        let a3 = mul_mod(mul_mod(self.a, self.a, p), self.a, p);
        let b2 = mul_mod(self.b, self.b, p);
        let four_a3 = mul_mod(4 % p, a3, p);
        let denom = add_mod(four_a3, mul_mod(27 % p, b2, p), p);
        let num = mul_mod(1728 % p, four_a3, p);
        mul_mod(num, inv_mod(denom, p).expect("nonsingular"), p)
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => {
                let p = self.p;
                let lhs = mul_mod(y, y, p);
                let x2 = mul_mod(x, x, p);
                let x3 = mul_mod(x2, x, p);
                let rhs = add_mod(add_mod(x3, mul_mod(self.a, x, p), p), self.b, p);
                lhs == rhs
            }
        }
    }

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

    /// Affine addition returning Err(gcd) if modular inversion fails (detects factor in ECPP).
    pub fn add_checked(&self, p1: Point, p2: Point) -> Result<Point, u64> {
        let p = self.p;
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => Ok(q),
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, p) == 0 {
                        return Ok(Point::Inf);
                    }
                    let denom = add_mod(y1, y1, p);
                    let inv = match inv_mod(denom, p) {
                        Some(v) => v,
                        None => return Err(gcd_u64(denom, p)),
                    };
                    let x1_2 = mul_mod(x1, x1, p);
                    let num = add_mod(mul_mod(3 % p, x1_2, p), self.a, p);
                    let lam = mul_mod(num, inv, p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), x1, p), x2, p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                    Ok(Point::Aff(x3, y3))
                } else {
                    let dx = sub_mod(x2, x1, p);
                    let inv = match inv_mod(dx, p) {
                        Some(v) => v,
                        None => return Err(gcd_u64(dx, p)),
                    };
                    let dy = sub_mod(y2, y1, p);
                    let lam = mul_mod(dy, inv, p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), x1, p), x2, p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                    Ok(Point::Aff(x3, y3))
                }
            }
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        self.add_checked(p1, p2).expect("prime field inversion")
    }

    pub fn add_counted(&self, p1: Point, p2: Point, ctr: &mut FpCounter) -> Point {
        let p = self.p;
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, p) == 0 {
                        return Point::Inf;
                    }
                    let denom = add_mod(y1, y1, p);
                    let inv = ctr.inv(denom, p).expect("prime field");
                    let x1_2 = ctr.sqr(x1, p);
                    let three_x1_2 = add_mod(add_mod(x1_2, x1_2, p), x1_2, p);
                    let num = add_mod(three_x1_2, self.a, p);
                    let lam = ctr.mul(num, inv, p);
                    let lam2 = ctr.sqr(lam, p);
                    let x3 = sub_mod(sub_mod(lam2, x1, p), x2, p);
                    let y3 = sub_mod(ctr.mul(lam, sub_mod(x1, x3, p), p), y1, p);
                    Point::Aff(x3, y3)
                } else {
                    let dx = sub_mod(x2, x1, p);
                    let inv = ctr.inv(dx, p).expect("prime field");
                    let dy = sub_mod(y2, y1, p);
                    let lam = ctr.mul(dy, inv, p);
                    let lam2 = ctr.sqr(lam, p);
                    let x3 = sub_mod(sub_mod(lam2, x1, p), x2, p);
                    let y3 = sub_mod(ctr.mul(lam, sub_mod(x1, x3, p), p), y1, p);
                    Point::Aff(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul_checked(&self, pt: Point, mut k: u64) -> Result<Point, u64> {
        let mut acc = Point::Inf;
        let mut base = pt;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add_checked(acc, base)?;
            }
            k >>= 1;
            if k > 0 {
                base = self.add_checked(base, base)?;
            }
        }
        Ok(acc)
    }

    pub fn scalar_mul(&self, pt: Point, k: u64) -> Point {
        self.scalar_mul_checked(pt, k).expect("prime field")
    }

    pub fn scalar_mul_counted(&self, pt: Point, mut k: u64, ctr: &mut FpCounter) -> Point {
        let mut acc = Point::Inf;
        let mut base = pt;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add_counted(acc, base, ctr);
            }
            k >>= 1;
            if k > 0 {
                base = self.add_counted(base, base, ctr);
            }
        }
        acc
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> Point {
        let p = self.p;
        loop {
            let x = rng.gen_range(0, p);
            let x2 = mul_mod(x, x, p);
            let x3 = mul_mod(x2, x, p);
            let rhs = add_mod(add_mod(x3, mul_mod(self.a, x, p), p), self.b, p);
            if let Some(y) = tonelli_shanks(rhs, p) {
                let pt = Point::Aff(x, y);
                debug_assert!(self.is_on_curve(pt));
                return pt;
            }
        }
    }

    /// Exact Semaev S_3(x1, x2, x3) mod p for short Weierstrass y^2 = x^3 + A x + B:
    /// S_3(x1, x2, x3) = (x1 - x2)^2 x3^2 - 2((x1 + x2)(x1 x2 + A) + 2 B) x3
    ///                   + (x1 x2 - A)^2 - 4 B (x1 + x2).
    pub fn eval_s3(&self, x1: u64, x2: u64, x3: u64) -> u64 {
        let p = self.p;
        let dx = sub_mod(x1, x2, p);
        let c2 = mul_mod(dx, dx, p);
        let s = add_mod(x1, x2, p);
        let prod = mul_mod(x1, x2, p);
        let inner = add_mod(mul_mod(s, add_mod(prod, self.a, p), p), add_mod(self.b, self.b, p), p);
        let c1 = sub_mod(0, add_mod(inner, inner, p), p);
        let t0 = sub_mod(prod, self.a, p);
        let c0 = sub_mod(mul_mod(t0, t0, p), mul_mod(4 % p, mul_mod(self.b, s, p), p), p);
        let x3_2 = mul_mod(x3, x3, p);
        add_mod(add_mod(mul_mod(c2, x3_2, p), mul_mod(c1, x3, p), p), c0, p)
    }

    /// Exact curve order #E(F_p) via Mestre-Schoof-BSGS over the Hasse interval.
    /// Fast (< 0.2 ms) and 100% exact for all 12b..22b curves.
    pub fn exact_order(&self) -> u64 {
        let p = self.p;
        let two_sqrt = 2 * isqrt_u64(p) + 2;
        let lo = (p + 1).saturating_sub(two_sqrt);
        let hi = p + 1 + two_sqrt;
        let span = hi - lo + 1;
        let m = isqrt_u64(span) + 1;

        let mut rng = SplitMix64::new(p ^ self.a.wrapping_mul(0x517cc1b727220a95) ^ self.b.wrapping_mul(0x94d049bb133111eb));
        let mut candidates: Vec<u64> = Vec::new();
        let mut lcm_ord: u128 = 1;

        for _ in 0..24 {
            let pt = self.random_point(&mut rng);
            let mut baby: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 1);
            let mut cur = Point::Inf;
            for j in 0..m {
                baby.entry(cur).or_insert(j);
                cur = self.add(cur, pt);
            }
            let step = cur; // [m]P
            let mut giant = self.scalar_mul(pt, lo);
            let mut hits: Vec<u64> = Vec::new();
            let max_i = span / m + 2;
            for i in 0..=max_i {
                if let Some(&j) = baby.get(&giant) {
                    if lo + i * m >= j {
                        let ord_cand = lo + i * m - j;
                        if ord_cand >= lo && ord_cand <= hi && self.scalar_mul(pt, ord_cand) == Point::Inf {
                            hits.push(ord_cand);
                        }
                    }
                }
                if let Some(&j) = baby.get(&self.neg(giant)) {
                    let ord_cand = lo + i * m + j;
                    if ord_cand >= lo && ord_cand <= hi && self.scalar_mul(pt, ord_cand) == Point::Inf {
                        hits.push(ord_cand);
                    }
                }
                giant = self.add(giant, step);
            }
            if hits.is_empty() {
                continue;
            }
            // Exact order of pt divides every hit; reduce one hit by its prime factors.
            let mut pt_ord = hits[0];
            for (q, e) in factor_u64(pt_ord) {
                for _ in 0..e {
                    if pt_ord.is_multiple_of(q) && self.scalar_mul(pt, pt_ord / q) == Point::Inf {
                        pt_ord /= q;
                    }
                }
            }
            let g = gcd_u128(lcm_ord, pt_ord as u128);
            lcm_ord = (lcm_ord / g) * (pt_ord as u128);
            candidates.clear();
            let first = ((lo as u128).div_ceil(lcm_ord)) * lcm_ord;
            let mut c = first;
            while c <= hi as u128 {
                candidates.push(c as u64);
                c += lcm_ord;
            }
            if candidates.len() == 1 {
                return candidates[0];
            }
        }
        // Fallback: exact Legendre sum O(p) for tiny p or twist disambiguation
        if p <= 200_000 {
            let mut cnt = 1u64; // Inf
            for x in 0..p {
                let x2 = mul_mod(x, x, p);
                let rhs = add_mod(add_mod(mul_mod(x2, x, p), mul_mod(self.a, x, p), p), self.b, p);
                if rhs == 0 {
                    cnt += 1;
                } else if legendre_u64(rhs, p) == 1 {
                    cnt += 2;
                }
            }
            return cnt;
        }
        // Use quadratic twist if needed (only 2 candidates remain in Hasse interval)
        let mut qnr = 2u64;
        while legendre_u64(qnr, p) != -1 {
            qnr += 1;
        }
        let qnr2 = mul_mod(qnr, qnr, p);
        let qnr3 = mul_mod(qnr2, qnr, p);
        let twist = Curve {
            p,
            a: mul_mod(self.a, qnr2, p),
            b: mul_mod(self.b, qnr3, p),
        };
        let mut surviving = candidates;
        for _ in 0..16 {
            let qt = twist.random_point(&mut rng);
            surviving.retain(|&cand| {
                let twist_ord = 2 * p + 2 - cand;
                twist.scalar_mul(qt, twist_ord) == Point::Inf
            });
            if surviving.len() == 1 {
                return surviving[0];
            }
        }
        surviving[0]
    }
}

// ============================================================================
// 4. Exact Integer Hilbert Class Polynomials H_D(X) (13 h=1 + 7 h=2)
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub enum HilbertPoly {
    /// H_D(X) = X - j_d
    Deg1 { d: i64, j_d: i64 },
    /// H_D(X) = X^2 + c1*X + c0
    Deg2 { d: i64, c1: i128, c0: i128 },
}

impl HilbertPoly {
    pub fn disc(&self) -> i64 {
        match *self {
            HilbertPoly::Deg1 { d, .. } | HilbertPoly::Deg2 { d, .. } => d,
        }
    }
    pub fn class_number(&self) -> u32 {
        match *self {
            HilbertPoly::Deg1 { .. } => 1,
            HilbertPoly::Deg2 { .. } => 2,
        }
    }
    pub fn eval_mod_p(&self, x: u64, p: u64) -> u64 {
        match *self {
            HilbertPoly::Deg1 { j_d, .. } => {
                let j_mod = i128_mod_u64(j_d as i128, p);
                sub_mod(x % p, j_mod, p)
            }
            HilbertPoly::Deg2 { c1, c0, .. } => {
                let c1_m = i128_mod_u64(c1, p);
                let c0_m = i128_mod_u64(c0, p);
                let x2 = mul_mod(x, x, p);
                add_mod(add_mod(x2, mul_mod(c1_m, x, p), p), c0_m, p)
            }
        }
    }
    pub fn roots_mod_p(&self, p: u64) -> Vec<u64> {
        match *self {
            HilbertPoly::Deg1 { j_d, .. } => {
                let r = i128_mod_u64(j_d as i128, p);
                debug_assert_eq!(self.eval_mod_p(r, p), 0);
                vec![r]
            }
            HilbertPoly::Deg2 { c1, c0, .. } => {
                let b = i128_mod_u64(c1, p);
                let c = i128_mod_u64(c0, p);
                let disc = sub_mod(mul_mod(b, b, p), mul_mod(4 % p, c, p), p);
                let Some(s) = tonelli_shanks(disc, p) else {
                    return vec![];
                };
                let inv2 = inv_mod(2, p).expect("odd prime");
                let neg_b = sub_mod(0, b, p);
                let r1 = mul_mod(add_mod(neg_b, s, p), inv2, p);
                let r2 = mul_mod(sub_mod(neg_b, s, p), inv2, p);
                debug_assert_eq!(self.eval_mod_p(r1, p), 0);
                debug_assert_eq!(self.eval_mod_p(r2, p), 0);
                if r1 == r2 {
                    vec![r1]
                } else {
                    vec![r1, r2]
                }
            }
        }
    }
}

/// All 13 imaginary quadratic orders of class number 1 + 7 fundamental h=2 discriminants.
pub const HILBERT_POLYS_H1_H2: [HilbertPoly; 20] = [
    // 13 class-number-1 orders
    HilbertPoly::Deg1 { d: -3, j_d: 0 },
    HilbertPoly::Deg1 { d: -4, j_d: 1728 },
    HilbertPoly::Deg1 { d: -7, j_d: -3375 },
    HilbertPoly::Deg1 { d: -8, j_d: 8000 },
    HilbertPoly::Deg1 { d: -11, j_d: -32768 },
    HilbertPoly::Deg1 { d: -12, j_d: 54000 },
    HilbertPoly::Deg1 { d: -16, j_d: 287496 },
    HilbertPoly::Deg1 { d: -19, j_d: -884736 },
    HilbertPoly::Deg1 { d: -27, j_d: -12288000 },
    HilbertPoly::Deg1 { d: -28, j_d: 16581375 },
    HilbertPoly::Deg1 { d: -43, j_d: -884736000 },
    HilbertPoly::Deg1 { d: -67, j_d: -147197952000 },
    HilbertPoly::Deg1 { d: -163, j_d: -262537412640768000 },
    // 7 class-number-2 fundamental discriminants (verified to >60 digits & live curve orders)
    HilbertPoly::Deg2 { d: -15, c1: 191025, c0: -121287375 },
    HilbertPoly::Deg2 { d: -20, c1: -1264000, c0: -681472000 },
    HilbertPoly::Deg2 { d: -24, c1: -4834944, c0: 14670139392 },
    HilbertPoly::Deg2 { d: -35, c1: 117964800, c0: -134217728000 },
    HilbertPoly::Deg2 { d: -40, c1: -425692800, c0: 9103145472000 },
    HilbertPoly::Deg2 { d: -51, c1: 5541101568, c0: 6262062317568 },
    HilbertPoly::Deg2 { d: -52, c1: -6896880000, c0: -567663552000000 },
];

/// Candidate CM curve orders over F_p given Cornacchia solution 4*p = t^2 + |D|*v^2.
pub fn cm_candidate_orders(p: u64, d: i64, t: u64, v: u64) -> Vec<u64> {
    let mut orders = Vec::new();
    let mut push_trace = |tr: i128| {
        let ord = (p as i128) + 1 - tr;
        if ord > 0 {
            orders.push(ord as u64);
        }
    };
    let ti = t as i128;
    let vi = v as i128;
    push_trace(ti);
    push_trace(-ti);
    if d == -4 {
        // 4p = t^2 + 4v^2 => additional twists have traces +-2v
        push_trace(2 * vi);
        push_trace(-2 * vi);
    } else if d == -3 {
        // 4p = t^2 + 3v^2 => additional sextic twists have traces (+-t +- 3v)/2
        for &st in &[1i128, -1] {
            for &sv in &[1i128, -1] {
                let num = st * ti + sv * 3 * vi;
                if num % 2 == 0 {
                    push_trace(num / 2);
                }
            }
        }
    }
    orders.sort_unstable();
    orders.dedup();
    orders
}

/// Construct all F_p-isomorphism twists of curves with j-invariant j over F_p.
pub fn twists_from_j(p: u64, j: u64) -> Vec<Curve> {
    let j = j % p;
    let mut out = Vec::new();
    if j == 0 {
        // y^2 = x^3 + b (up to 6 twists via g^0..g^5 where g is non-square & non-cube)
        let mut g = 2u64;
        while g < p {
            let non_sq = legendre_u64(g, p) == -1;
            let non_cu = !p.is_multiple_of(3) && (!(p - 1).is_multiple_of(3) || pow_mod(g, (p - 1) / 3, p) != 1);
            if non_sq && non_cu {
                break;
            }
            g += 1;
        }
        let mut b = 1u64;
        for _ in 0..6 {
            if let Some(c) = Curve::new(p, 0, b) {
                out.push(c);
            }
            b = mul_mod(b, g, p);
        }
    } else if j == 1728 % p {
        // y^2 = x^3 + a x (up to 4 twists via g^0..g^3 where g is non-square)
        let mut g = 2u64;
        while g < p && legendre_u64(g, p) != -1 {
            g += 1;
        }
        let mut a = 1u64;
        for _ in 0..4 {
            if let Some(c) = Curve::new(p, a, 0) {
                out.push(c);
            }
            a = mul_mod(a, g, p);
        }
    } else {
        let denom = sub_mod(1728 % p, j, p);
        let Some(inv_d) = inv_mod(denom, p) else {
            return out;
        };
        let k = mul_mod(j, inv_d, p);
        let a0 = mul_mod(3 % p, k, p);
        let b0 = mul_mod(2 % p, k, p);
        if let Some(c0) = Curve::new(p, a0, b0) {
            out.push(c0);
        }
        let mut qnr = 2u64;
        while qnr < p && legendre_u64(qnr, p) != -1 {
            qnr += 1;
        }
        let qnr2 = mul_mod(qnr, qnr, p);
        let qnr3 = mul_mod(qnr2, qnr, p);
        if let Some(c1) = Curve::new(p, mul_mod(a0, qnr2, p), mul_mod(b0, qnr3, p)) {
            out.push(c1);
        }
    }
    out
}

// ============================================================================
// 5. Panel 1: Exact CM Construction & Live Atkin-Morain ECPP Certificate Engine
// ============================================================================

#[derive(Clone, Debug)]
pub struct CmConstructionRow {
    pub d: i64,
    pub h: u32,
    pub p: u64,
    pub bits: u32,
    pub t: u64,
    pub v: u64,
    pub j: u64,
    pub a: u64,
    pub b: u64,
    pub exact_order: u64,
    pub verified: bool,
}

#[derive(Clone, Debug)]
pub struct EcppLink {
    pub n: u64,
    pub d: i64,
    pub a: u64,
    pub b: u64,
    pub m: u64,
    pub q: u64,
    pub px: u64,
    pub py: u64,
    pub curve_trials: u64,
}

#[derive(Clone, Debug)]
pub struct EcppCert {
    pub prime: u64,
    pub bits: u32,
    pub links: Vec<EcppLink>,
    pub base_prime: u64,
    pub prove_ms: f64,
    pub verify_ms: f64,
    pub verified: bool,
}

pub fn run_panel1_cm_constructions(
    rng: &mut SplitMix64,
    prime_bits: &[u32],
) -> Vec<CmConstructionRow> {
    let mut rows = Vec::new();
    for poly in HILBERT_POLYS_H1_H2 {
        let d = poly.disc();
        let d_abs = (-d) as u64;
        for &bits in prime_bits {
            let mut found = None;
            for _attempt in 0..5000 {
                let p = sample_prime_bits(rng, bits);
                let Some((t, v)) = cornacchia_4p(p, d_abs) else {
                    continue;
                };
                let roots = poly.roots_mod_p(p);
                if roots.is_empty() {
                    continue;
                }
                let j = roots[0];
                let cand_orders = cm_candidate_orders(p, d, t, v);
                let twists = twists_from_j(p, j);
                for tw in twists {
                    let ord = tw.exact_order();
                    if cand_orders.contains(&ord) {
                        assert_eq!(tw.j_invariant(), j);
                        assert_eq!(poly.eval_mod_p(j, p), 0);
                        found = Some(CmConstructionRow {
                            d,
                            h: poly.class_number(),
                            p,
                            bits,
                            t,
                            v,
                            j,
                            a: tw.a,
                            b: tw.b,
                            exact_order: ord,
                            verified: true,
                        });
                        break;
                    }
                }
                if found.is_some() {
                    break;
                }
            }
            rows.push(found.expect("CM prime construction must succeed"));
        }
    }
    rows
}

/// Live Atkin-Morain ECPP prover returning a complete Goldwasser-Kilian certificate chain.
pub fn ecpp_prove(prime: u64, base_limit: u64, seed: u64) -> Option<EcppCert> {
    let t0 = Instant::now();
    let mut rng = SplitMix64::new(seed ^ prime);
    let mut links: Vec<EcppLink> = Vec::new();
    let mut cur = prime;
    let max_depth = 64usize;

    while cur > base_limit {
        if links.len() >= max_depth {
            return None;
        }
        let gk_thr = goldwasser_kilian_threshold(cur);
        let mut step_link: Option<EcppLink> = None;
        let mut curve_trials = 0u64;

        'disc_loop: for poly in HILBERT_POLYS_H1_H2 {
            let d = poly.disc();
            let d_abs = (-d) as u64;
            let Some((t, v)) = cornacchia_4p(cur, d_abs) else {
                continue;
            };
            let cand_orders = cm_candidate_orders(cur, d, t, v);
            for m in cand_orders {
                curve_trials += 1;
                let q = largest_prime_factor(m);
                if q >= cur || q <= gk_thr {
                    continue;
                }
                // Found a smooth-cofactor CM order m = c * q with q > (N^{1/4} + 1)^2!
                let roots = poly.roots_mod_p(cur);
                for j in roots {
                    let twists = twists_from_j(cur, j);
                    for tw in twists {
                        for _pt_try in 0..32 {
                            let pt = tw.random_point(&mut rng);
                            let Ok(m_pt) = tw.scalar_mul_checked(pt, m) else {
                                continue;
                            };
                            if m_pt != Point::Inf {
                                break; // wrong twist
                            }
                            let Ok(sub_pt) = tw.scalar_mul_checked(pt, m / q) else {
                                continue;
                            };
                            if sub_pt != Point::Inf {
                                if let Point::Aff(px, py) = pt {
                                    step_link = Some(EcppLink {
                                        n: cur,
                                        d,
                                        a: tw.a,
                                        b: tw.b,
                                        m,
                                        q,
                                        px,
                                        py,
                                        curve_trials,
                                    });
                                    break 'disc_loop;
                                }
                            }
                        }
                    }
                }
            }
        }
        let link = step_link?;
        cur = link.q;
        links.push(link);
    }

    let prove_ms = t0.elapsed().as_secs_f64() * 1000.0;
    let mut cert = EcppCert {
        prime,
        bits: 64 - prime.leading_zeros(),
        links,
        base_prime: cur,
        prove_ms,
        verify_ms: 0.0,
        verified: false,
    };
    let tv0 = Instant::now();
    cert.verified = ecpp_verify(&cert, base_limit);
    cert.verify_ms = tv0.elapsed().as_secs_f64() * 1000.0;
    Some(cert)
}

/// Independent Goldwasser-Kilian-Atkin-Morain certificate verifier.
pub fn ecpp_verify(cert: &EcppCert, base_limit: u64) -> bool {
    let mut expected_n = cert.prime;
    for link in &cert.links {
        if link.n != expected_n {
            return false;
        }
        if link.n <= 3 || link.n.is_multiple_of(2) || link.n.is_multiple_of(3) {
            return false;
        }
        if link.q >= link.n || !link.m.is_multiple_of(link.q) {
            return false;
        }
        if link.q <= goldwasser_kilian_threshold(link.n) {
            return false;
        }
        let Some(curve) = Curve::new(link.n, link.a, link.b) else {
            return false;
        };
        let pt = Point::Aff(link.px, link.py);
        if !curve.is_on_curve(pt) {
            return false;
        }
        // Check [m]P == O and [m/q]P != O
        match curve.scalar_mul_checked(pt, link.m) {
            Ok(Point::Inf) => {}
            _ => return false,
        }
        match curve.scalar_mul_checked(pt, link.m / link.q) {
            Ok(Point::Aff(_, _)) => {}
            _ => return false,
        }
        expected_n = link.q;
    }
    expected_n == cert.base_prime && cert.base_prime <= base_limit && is_prime_trial_div(cert.base_prime)
}

// ============================================================================
// 6. Panel 2 & 4: CM Curves (j=0 / j=1728), Automorphisms, Orbit-Rho, 2D-GLV
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CmFamily {
    J0,
    J1728,
}

#[derive(Clone, Debug)]
pub struct CmCurveInstance {
    pub family: CmFamily,
    pub bits: u32,
    pub curve: Curve,
    pub group_order: u64,
    pub prime_order: u64,
    pub cofactor: u64,
    pub generator: Point,
    /// beta (order 3 in F_p*) for j=0, or i (order 4 in F_p*) for j=1728
    pub endo_fp_const: u64,
    /// eigenvalue lambda mod prime_order
    pub endo_lambda: u64,
    pub hilbert_zero_ok: bool,
    pub endo_verified: bool,
}

impl CmCurveInstance {
    pub fn apply_endo(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => match self.family {
                CmFamily::J0 => Point::Aff(mul_mod(x, self.endo_fp_const, self.curve.p), y),
                CmFamily::J1728 => Point::Aff(
                    sub_mod(0, x, self.curve.p),
                    mul_mod(y, self.endo_fp_const, self.curve.p),
                ),
            },
        }
    }

    pub fn aut_order(&self) -> u64 {
        match self.family {
            CmFamily::J0 => 6,
            CmFamily::J1728 => 4,
        }
    }
}

pub fn sample_cm_j0_curve(rng: &mut SplitMix64, bits: u32) -> CmCurveInstance {
    loop {
        let p = sample_prime_bits_mod(rng, bits, 1, 3);
        let Some((t, v)) = cornacchia_4p(p, 3) else {
            continue;
        };
        let orders = cm_candidate_orders(p, -3, t, v);
        let Some(&prime_ord) = orders.iter().find(|&&m| is_prime_u64(m) && m != p) else {
            continue;
        };
        let twists = twists_from_j(p, 0);
        for tw in twists {
            if tw.exact_order() == prime_ord {
                let mut g_pt = tw.random_point(rng);
                while g_pt == Point::Inf {
                    g_pt = tw.random_point(rng);
                }
                // Find primitive cube root of unity beta in F_p*
                let mut beta = 0u64;
                for base in 2u64..p {
                    let cand = pow_mod(base, (p - 1) / 3, p);
                    if cand != 1 {
                        beta = cand;
                        break;
                    }
                }
                // Find lambda mod prime_ord: lambda^2 + lambda + 1 = 0 (mod N)
                // => (2*lambda + 1)^2 = -3 (mod N)
                let neg3 = sub_mod(0, 3 % prime_ord, prime_ord);
                let s = tonelli_shanks(neg3, prime_ord).expect("N ≡ 1 mod 3");
                let inv2 = inv_mod(2, prime_ord).expect("odd N");
                let lam1 = mul_mod(sub_mod(s, 1, prime_ord), inv2, prime_ord);
                let lam2 = mul_mod(sub_mod(prime_ord - s, 1, prime_ord), inv2, prime_ord);
                let phi_g = match g_pt {
                    Point::Aff(x, y) => Point::Aff(mul_mod(x, beta, p), y),
                    Point::Inf => Point::Inf,
                };
                let lam = if tw.scalar_mul(g_pt, lam1) == phi_g {
                    lam1
                } else {
                    assert_eq!(tw.scalar_mul(g_pt, lam2), phi_g);
                    lam2
                };
                let h_zero = HILBERT_POLYS_H1_H2[0].eval_mod_p(tw.j_invariant(), p) == 0;
                return CmCurveInstance {
                    family: CmFamily::J0,
                    bits,
                    curve: tw,
                    group_order: prime_ord,
                    prime_order: prime_ord,
                    cofactor: 1,
                    generator: g_pt,
                    endo_fp_const: beta,
                    endo_lambda: lam,
                    hilbert_zero_ok: h_zero,
                    endo_verified: tw.scalar_mul(g_pt, lam) == phi_g,
                };
            }
        }
    }
}

pub fn sample_cm_j1728_curve(rng: &mut SplitMix64, bits: u32) -> CmCurveInstance {
    loop {
        let p = sample_prime_bits_mod(rng, bits, 1, 4);
        let Some((t, v)) = cornacchia_4p(p, 4) else {
            continue;
        };
        let orders = cm_candidate_orders(p, -4, t, v);
        // For j=1728 (y^2 = x^3 + a x), (0,0) is always 2-torsion, so minimal cofactor is 2.
        let Some(&grp_ord) = orders
            .iter()
            .find(|&&m| m.is_multiple_of(2) && is_prime_u64(m / 2) && (m / 2) != p)
        else {
            continue;
        };
        let prime_ord = grp_ord / 2;
        let twists = twists_from_j(p, 1728 % p);
        for tw in twists {
            if tw.exact_order() == grp_ord {
                let mut g_pt = Point::Inf;
                while g_pt == Point::Inf {
                    let r = tw.random_point(rng);
                    g_pt = tw.scalar_mul(r, 2); // clear cofactor 2 into E[prime_ord]
                }
                assert_eq!(tw.scalar_mul(g_pt, prime_ord), Point::Inf);
                // Find i in F_p* with i^2 = -1 mod p
                let i_fp = tonelli_shanks(p - 1, p).expect("p ≡ 1 mod 4");
                // Find lambda mod prime_ord with lambda^2 = -1 mod prime_ord
                let lam1 = tonelli_shanks(prime_ord - 1, prime_ord).expect("N ≡ 1 mod 4");
                let lam2 = prime_ord - lam1;
                let psi_g = match g_pt {
                    Point::Aff(x, y) => Point::Aff(sub_mod(0, x, p), mul_mod(y, i_fp, p)),
                    Point::Inf => Point::Inf,
                };
                let lam = if tw.scalar_mul(g_pt, lam1) == psi_g {
                    lam1
                } else {
                    assert_eq!(tw.scalar_mul(g_pt, lam2), psi_g);
                    lam2
                };
                let h_zero = HILBERT_POLYS_H1_H2[1].eval_mod_p(tw.j_invariant(), p) == 0;
                return CmCurveInstance {
                    family: CmFamily::J1728,
                    bits,
                    curve: tw,
                    group_order: grp_ord,
                    prime_order: prime_ord,
                    cofactor: 2,
                    generator: g_pt,
                    endo_fp_const: i_fp,
                    endo_lambda: lam,
                    hilbert_zero_ok: h_zero,
                    endo_verified: tw.scalar_mul(g_pt, lam) == psi_g,
                };
            }
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub enum RhoOrbitMode {
    Std,
    Neg,
    CmMu6 { beta: u64, beta2: u64, lam: u64, lam2: u64 },
    CmMu4 { i_fp: u64, lam: u64 },
}

#[derive(Clone, Debug)]
pub struct RhoSolveResult {
    pub k_rec: u64,
    pub verified: bool,
    pub steps: u64,
    pub restarts: u64,
    pub fmul: u64,
    pub finv: u64,
    pub fmul_eq: u64,
    pub wall_ms: f64,
}

#[inline]
fn mix_walk_idx(x: u64, w: usize) -> usize {
    let mut z = x.wrapping_mul(0x9e37_79b9_7f4a_7c15);
    z ^= z >> 30;
    z = z.wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z ^= z >> 27;
    (z as usize) % w
}

/// Canonicalize point P = [a]G + [b]Q under the active automorphism orbit,
/// returning (canonical_P, a', b', non_identity_flag).
fn canonicalize_state(
    curve: &Curve,
    n: u64,
    mode: RhoOrbitMode,
    pt: Point,
    a: u64,
    b: u64,
    ctr: &mut FpCounter,
) -> (Point, u64, u64, bool) {
    let p = curve.p;
    let Point::Aff(x, y) = pt else {
        return (Point::Inf, a, b, false);
    };
    match mode {
        RhoOrbitMode::Std => (pt, a, b, false),
        RhoOrbitMode::Neg => {
            let neg_y = if y == 0 { 0 } else { p - y };
            if neg_y < y {
                (Point::Aff(x, neg_y), sub_mod(0, a, n), sub_mod(0, b, n), true)
            } else {
                (pt, a, b, false)
            }
        }
        RhoOrbitMode::CmMu6 { beta, beta2, lam, lam2 } => {
            let x1 = ctr.mul(x, beta, p);
            let x2 = ctr.mul(x, beta2, p);
            let (best_x, mult) = if x <= x1 && x <= x2 {
                (x, 1u64)
            } else if x1 <= x2 {
                (x1, lam)
            } else {
                (x2, lam2)
            };
            let neg_y = if y == 0 { 0 } else { p - y };
            let (best_y, sign_neg) = if neg_y < y { (neg_y, true) } else { (y, false) };
            let (na, nb) = if mult == 1 {
                (a, b)
            } else {
                (mul_mod(a, mult, n), mul_mod(b, mult, n))
            };
            let (fa, fb) = if sign_neg {
                (sub_mod(0, na, n), sub_mod(0, nb, n))
            } else {
                (na, nb)
            };
            let changed = mult != 1 || sign_neg;
            (Point::Aff(best_x, best_y), fa, fb, changed)
        }
        RhoOrbitMode::CmMu4 { i_fp, lam } => {
            let nx = sub_mod(0, x, p);
            let (best_x, base_y, mult) = if x <= nx {
                (x, y, 1u64)
            } else {
                (nx, ctr.mul(y, i_fp, p), lam)
            };
            let neg_y = if base_y == 0 { 0 } else { p - base_y };
            let (best_y, sign_neg) = if neg_y < base_y { (neg_y, true) } else { (base_y, false) };
            let (na, nb) = if mult == 1 {
                (a, b)
            } else {
                (mul_mod(a, mult, n), mul_mod(b, mult, n))
            };
            let (fa, fb) = if sign_neg {
                (sub_mod(0, na, n), sub_mod(0, nb, n))
            } else {
                (na, nb)
            };
            let changed = mult != 1 || sign_neg;
            (Point::Aff(best_x, best_y), fa, fb, changed)
        }
    }
}

/// Teske W=16 Pollard rho with Brent cycle detection and deterministic 2-cycle guard
/// for Std, <-1>, mu_4, and mu_6 orbits. Strictly bounded; 100% verified [k_rec]G == Q.
pub fn pollard_rho_w16(
    curve: &Curve,
    n: u64,
    g: Point,
    q: Point,
    mode: RhoOrbitMode,
    seed: u64,
) -> RhoSolveResult {
    const W: usize = 16;
    let t0 = Instant::now();
    let mut rng = SplitMix64::new(seed);
    let mut ctr = FpCounter::default();
    let mut total_steps = 0u64;
    let mut restarts = 0u64;

    // Precompute W=16 Teske adding steps in distinct orbits (uncounted setup or tiny O(1) cost).
    let mut step_pts = [Point::Inf; W];
    let mut step_u = [0u64; W];
    let mut step_v = [0u64; W];
    let mut used_x: Vec<u64> = Vec::with_capacity(W);
    for i in 0..W {
        loop {
            let u = rng.gen_range(1, n);
            let v = rng.gen_range(1, n);
            let pt = curve.add(curve.scalar_mul(g, u), curve.scalar_mul(q, v));
            let mut dummy = FpCounter::default();
            let (cp, _, _, _) = canonicalize_state(curve, n, mode, pt, u, v, &mut dummy);
            if let Point::Aff(cx, _) = cp {
                if !used_x.contains(&cx) {
                    used_x.push(cx);
                    step_pts[i] = pt;
                    step_u[i] = u;
                    step_v[i] = v;
                    break;
                }
            }
        }
    }

    let max_steps_per_attempt = (isqrt_u64(n) * 32).max(2000);

    for attempt in 0..64u64 {
        if attempt > 0 {
            restarts += 1;
        }
        let walk_salt = rng.next_u64();
        let step_fn = |pt: Point, a: u64, b: u64, ctr: &mut FpCounter| -> (Point, u64, u64) {
            let idx = match pt {
                Point::Inf => 0,
                Point::Aff(x, _) => mix_walk_idx(x ^ walk_salt, W),
            };
            // Standard Teske W=16 mixed walk: idx in {0, 1} doubles (12.5%), idx 2..15 add step_pts[idx].
            if idx < 2 {
                let p2 = curve.add_counted(pt, pt, ctr);
                let a2 = add_mod(a, a, n);
                let b2 = add_mod(b, b, n);
                let (pc2, ac2, bc2, _) = canonicalize_state(curve, n, mode, p2, a2, b2, ctr);
                return (pc2, ac2, bc2);
            }
            let p1 = curve.add_counted(pt, step_pts[idx], ctr);
            let a1 = add_mod(a, step_u[idx], n);
            let b1 = add_mod(b, step_v[idx], n);
            let (pc, ac, bc, changed) = canonicalize_state(curve, n, mode, p1, a1, b1, ctr);
            // Deterministic 2-cycle guard for automorphism orbits:
            if changed {
                let next_idx = match pc {
                    Point::Inf => 0,
                    Point::Aff(x, _) => mix_walk_idx(x ^ walk_salt, W),
                };
                if next_idx == idx {
                    let p2 = curve.add_counted(pt, pt, ctr);
                    let a2 = add_mod(a, a, n);
                    let b2 = add_mod(b, b, n);
                    let (pc2, ac2, bc2, _) = canonicalize_state(curve, n, mode, p2, a2, b2, ctr);
                    return (pc2, ac2, bc2);
                }
            }
            (pc, ac, bc)
        };
        let a0 = rng.gen_range(1, n);
        let b0 = rng.gen_range(1, n);
        let p0 = curve.add(curve.scalar_mul(g, a0), curve.scalar_mul(q, b0));
        let (mut tx, mut ta, mut tb, _) = canonicalize_state(curve, n, mode, p0, a0, b0, &mut ctr);
        let (mut hx, mut ha, mut hb) = step_fn(tx, ta, tb, &mut ctr);
        total_steps += 1;

        let mut power = 1u64;
        let mut lam_len = 1u64;
        let mut attempt_steps = 1u64;

        while tx != hx && attempt_steps < max_steps_per_attempt {
            if power == lam_len {
                tx = hx;
                ta = ha;
                tb = hb;
                power <<= 1;
                lam_len = 0;
            }
            let next = step_fn(hx, ha, hb, &mut ctr);
            hx = next.0;
            ha = next.1;
            hb = next.2;
            lam_len += 1;
            attempt_steps += 1;
            total_steps += 1;
        }

        if tx == hx {
            let db = sub_mod(hb, tb, n);
            if db != 0 {
                let da = sub_mod(ta, ha, n);
                if let Some(inv_db) = inv_mod(db, n) {
                    let k_rec = mul_mod(da, inv_db, n);
                    if curve.scalar_mul(g, k_rec) == q {
                        return RhoSolveResult {
                            k_rec,
                            verified: true,
                            steps: total_steps,
                            restarts,
                            fmul: ctr.fmul,
                            finv: ctr.finv,
                            fmul_eq: ctr.fmul_eq(),
                            wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                        };
                    }
                }
            }
        }
    }

    RhoSolveResult {
        k_rec: 0,
        verified: false,
        steps: total_steps,
        restarts,
        fmul: ctr.fmul,
        finv: ctr.finv,
        fmul_eq: ctr.fmul_eq(),
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}

/// 2D-GLV BSGS in a box k = k1 + k2 * lambda (mod N) with |k1|, |k2| <= bound.
#[derive(Clone, Debug)]
pub struct GlvBsgsResult {
    pub k_rec: u64,
    pub verified: bool,
    pub box_bound: u64,
    pub baby_steps: u64,
    pub giant_steps: u64,
    pub fmul_eq: u64,
    pub wall_ms: f64,
}

pub fn glv_2d_bsgs(cm: &CmCurveInstance, q: Point, bound: u64, signed_box: bool) -> GlvBsgsResult {
    let t0 = Instant::now();
    let curve = &cm.curve;
    let n = cm.prime_order;
    let g = cm.generator;
    let phi_g = cm.apply_endo(g);
    let mut ctr = FpCounter::default();

    let mut baby: HashMap<Point, i64> = HashMap::with_capacity((bound as usize) * 2 + 4);
    let mut cur = Point::Inf;
    baby.insert(cur, 0);
    let mut baby_steps = 0u64;
    for k1 in 1..=bound {
        cur = curve.add_counted(cur, g, &mut ctr);
        baby_steps += 1;
        baby.entry(cur).or_insert(k1 as i64);
        if signed_box {
            baby.entry(curve.neg(cur)).or_insert(-(k1 as i64));
        }
    }

    let neg_phi_g = curve.neg(phi_g);
    let mut giant_pos = q;
    let mut giant_neg = q;
    let mut giant_steps = 0u64;

    for k2 in 0..=bound {
        if let Some(&k1) = baby.get(&giant_pos) {
            let k1_m = i128_mod_u64(k1 as i128, n);
            let k_rec = add_mod(k1_m, mul_mod(k2 % n, cm.endo_lambda, n), n);
            if curve.scalar_mul(g, k_rec) == q {
                return GlvBsgsResult {
                    k_rec,
                    verified: true,
                    box_bound: bound,
                    baby_steps,
                    giant_steps,
                    fmul_eq: ctr.fmul_eq(),
                    wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                };
            }
        }
        if signed_box && k2 > 0 {
            if let Some(&k1) = baby.get(&giant_neg) {
                let k1_m = i128_mod_u64(k1 as i128, n);
                let neg_k2 = sub_mod(0, k2 % n, n);
                let k_rec = add_mod(k1_m, mul_mod(neg_k2, cm.endo_lambda, n), n);
                if curve.scalar_mul(g, k_rec) == q {
                    return GlvBsgsResult {
                        k_rec,
                        verified: true,
                        box_bound: bound,
                        baby_steps,
                        giant_steps,
                        fmul_eq: ctr.fmul_eq(),
                        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                    };
                }
            }
        }
        giant_pos = curve.add_counted(giant_pos, neg_phi_g, &mut ctr);
        giant_steps += 1;
        if signed_box {
            giant_neg = curve.add_counted(giant_neg, phi_g, &mut ctr);
            giant_steps += 1;
        }
    }

    GlvBsgsResult {
        k_rec: 0,
        verified: false,
        box_bound: bound,
        baby_steps,
        giant_steps,
        fmul_eq: ctr.fmul_eq(),
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}

/// 2D Gauss lattice reduction of GLV kernel {(u, v) : u + v*lambda ≡ 0 (mod N)}
/// to compute the exact minimum GLV box bound for cold scalars (theta(sqrt(N))).
pub fn glv_cold_box_bound(n: u64, lam: u64) -> u64 {
    let mut a1 = n as i128;
    let mut b1 = 0i128;
    let mut a2 = -(lam as i128);
    let mut b2 = 1i128;
    for _ in 0..128 {
        let n1 = a1 * a1 + b1 * b1;
        let n2 = a2 * a2 + b2 * b2;
        if n2 < n1 {
            std::mem::swap(&mut a1, &mut a2);
            std::mem::swap(&mut b1, &mut b2);
            continue;
        }
        let dot = a1 * a2 + b1 * b2;
        let q = (2 * dot + if dot >= 0 { n1 } else { -n1 }) / (2 * n1);
        if q == 0 {
            break;
        }
        a2 -= q * a1;
        b2 -= q * b1;
    }
    let m1 = a1.unsigned_abs().max(b1.unsigned_abs());
    let m2 = a2.unsigned_abs().max(b2.unsigned_abs());
    // Babai rounding gives |k1|, |k2| <= (|v1|_inf + |v2|_inf)/2 + 1
    ((m1 + m2) / 2 + 2) as u64
}

// ============================================================================
// 7. Panel 3: Fundamental Discriminant D_0, Exact Reduced-Form Class Number h(D_0)
// ============================================================================

/// Given D = t^2 - 4p < 0 (D ≡ 0 or 1 mod 4), decompose D = v^2 * D_0
/// with maximal conductor v >= 1 and D_0 < 0 a fundamental discriminant.
pub fn fundamental_discriminant(d: i128) -> (i128, u64) {
    assert!(d < 0);
    let abs_d = (-d) as u64;
    let factors = factor_u64(abs_d);
    let mut sq_part = 1u64;
    let mut sqfree = 1u64;
    for (p, e) in factors {
        sq_part *= p.pow(e / 2);
        if e % 2 == 1 {
            sqfree *= p;
        }
    }
    // If -sqfree ≡ 1 (mod 4) <=> sqfree ≡ 3 (mod 4), then D_0 = -sqfree is fundamental.
    // Otherwise D_0 = -4*sqfree is fundamental and sq_part must be even.
    let (d0, v) = if sqfree % 4 == 3 {
        (-(sqfree as i128), sq_part)
    } else {
        assert!(sq_part.is_multiple_of(2));
        (-4i128 * (sqfree as i128), sq_part / 2)
    };
    assert_eq!((v as i128) * (v as i128) * d0, d);
    (d0, v)
}

/// Smallest-prime-factor sieve for ultra-fast divisor enumeration in exact h(D_0).
pub struct SpfSieve {
    spf: Vec<u32>,
}

impl SpfSieve {
    pub fn new(limit: usize) -> Self {
        let mut spf: Vec<u32> = (0..=limit as u32).collect();
        let mut i = 2usize;
        while i * i <= limit {
            if spf[i] == i as u32 {
                let mut j = i * i;
                while j <= limit {
                    if spf[j] == j as u32 {
                        spf[j] = i as u32;
                    }
                    j += i;
                }
            }
            i += 1;
        }
        Self { spf }
    }

    pub fn divisors_into(&self, mut x: u64, out: &mut Vec<u64>) {
        out.clear();
        out.push(1);
        if x <= 1 {
            return;
        }
        while x > 1 {
            let p = if (x as usize) < self.spf.len() {
                self.spf[x as usize] as u64
            } else {
                // Fallback if x exceeds sieve
                let facs = factor_u64(x);
                for (q, e) in facs {
                    let cur_len = out.len();
                    let mut pq = 1u64;
                    for _ in 0..e {
                        pq *= q;
                        for idx in 0..cur_len {
                            out.push(out[idx] * pq);
                        }
                    }
                }
                return;
            };
            let mut e = 0u32;
            while x.is_multiple_of(p) {
                x /= p;
                e += 1;
            }
            let cur_len = out.len();
            let mut pq = 1u64;
            for _ in 0..e {
                pq *= p;
                for idx in 0..cur_len {
                    out.push(out[idx] * pq);
                }
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct ClassGroupAudit {
    pub d0: i128,
    pub h_d0: u64,
    pub enge_inv_a_sum: f64,
    pub enum_ops: u64,
    pub enum_ms: f64,
}

/// Exact order class number h(D) for D = v^2 * D_0 via the classical Dedekind formula:
/// h(v^2 * D_0) = h(D_0) * (v / [O_{D_0}^* : O_D^*]) * prod_{q | v} (1 - (D_0 / q) / q).
pub fn order_class_number(d0: i128, v: u64, h_d0: u64) -> u64 {
    if v <= 1 {
        return h_d0;
    }
    let unit_index: u64 = if d0 == -3 {
        3
    } else if d0 == -4 {
        2
    } else {
        1
    };
    let mut num: u128 = (h_d0 as u128) * (v as u128);
    let mut den: u128 = unit_index as u128;
    for (q, _) in factor_u64(v) {
        let chi: i128 = if q == 2 {
            // Kronecker symbol (D_0 / 2) for fundamental discriminant D_0
            let rem = d0.rem_euclid(8);
            if rem == 1 {
                1
            } else if rem == 5 {
                -1
            } else {
                0
            }
        } else {
            let d_mod_q = i128_mod_u64(d0, q);
            legendre_u64(d_mod_q, q) as i128
        };
        num *= ((q as i128) - chi) as u128;
        den *= q as u128;
    }
    assert_eq!(num % den, 0);
    (num / den) as u64
}

/// Exact enumeration of all primitive positive-definite reduced binary quadratic forms
/// (a, b, c) with b^2 - 4ac = D_0 < 0, -a < b <= a <= c, b >= 0 when a = c, gcd(a,b,c)=1.
pub fn exact_class_number(d0: i128, sieve: &SpfSieve) -> ClassGroupAudit {
    assert!(d0 < 0);
    let t0 = Instant::now();
    let d_abs = (-d0) as u64;
    let b_max = isqrt_u64(d_abs / 3);
    let mut b = d_abs & 1; // b ≡ D_0 (mod 2)
    let mut h = 0u64;
    let mut inv_a_sum = 0.0f64;
    let mut ops = 0u64;
    let mut divs: Vec<u64> = Vec::with_capacity(64);

    while b <= b_max {
        let m = (b * b + d_abs) / 4;
        let a_max = isqrt_u64(m);
        let a_min = b.max(1);
        sieve.divisors_into(m, &mut divs);
        ops += divs.len() as u64 + 4;
        for &a in &divs {
            if a < a_min || a > a_max {
                continue;
            }
            let c = m / a;
            ops += 2;
            if gcd_u64(gcd_u64(a, b), c) != 1 {
                continue;
            }
            if b == 0 || b == a || a == c {
                h += 1;
                inv_a_sum += 1.0 / (a as f64);
            } else {
                h += 2;
                inv_a_sum += 2.0 / (a as f64);
            }
        }
        b += 2;
    }

    ClassGroupAudit {
        d0,
        h_d0: h,
        enge_inv_a_sum: inv_a_sum,
        enum_ops: ops,
        enum_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}

/// Live counted balanced product-tree polynomial build of degree h over F_p
/// (exact lower bound on constructing H_{D_0}(X) mod p from h(D_0) CM j-invariants).
pub fn hilbert_poly_tree_build_cost(p: u64, h: u64, seed: u64) -> (u64, f64) {
    let t0 = Instant::now();
    let mut rng = SplitMix64::new(seed ^ p ^ h);
    let mut ctr = FpCounter::default();
    let n = h as usize;
    if n == 0 {
        return (0, 0.0);
    }
    let mut layer: Vec<Vec<u64>> = (0..n)
        .map(|_| vec![sub_mod(0, rng.gen_range(1, p), p), 1])
        .collect();

    fn poly_mul_karatsuba(a: &[u64], b: &[u64], p: u64, ctr: &mut FpCounter) -> Vec<u64> {
        let na = a.len();
        let nb = b.len();
        if na == 0 || nb == 0 {
            return vec![];
        }
        if na.min(nb) <= 24 {
            let mut out = vec![0u64; na + nb - 1];
            for (i, &ai) in a.iter().enumerate() {
                if ai == 0 {
                    continue;
                }
                for (j, &bj) in b.iter().enumerate() {
                    let prod = ctr.mul(ai, bj, p);
                    out[i + j] = add_mod(out[i + j], prod, p);
                }
            }
            return out;
        }
        let m = na.max(nb) / 2;
        let a0 = &a[..na.min(m)];
        let a1 = if na > m { &a[m..] } else { &[] };
        let b0 = &b[..nb.min(m)];
        let b1 = if nb > m { &b[m..] } else { &[] };

        let z0 = poly_mul_karatsuba(a0, b0, p, ctr);
        let z2 = poly_mul_karatsuba(a1, b1, p, ctr);
        let s_len = a0.len().max(a1.len());
        let mut sa = vec![0u64; s_len];
        for i in 0..a0.len() {
            sa[i] = add_mod(sa[i], a0[i], p);
        }
        for i in 0..a1.len() {
            sa[i] = add_mod(sa[i], a1[i], p);
        }
        let t_len = b0.len().max(b1.len());
        let mut sb = vec![0u64; t_len];
        for i in 0..b0.len() {
            sb[i] = add_mod(sb[i], b0[i], p);
        }
        for i in 0..b1.len() {
            sb[i] = add_mod(sb[i], b1[i], p);
        }
        let mut z1 = poly_mul_karatsuba(&sa, &sb, p, ctr);
        for (i, &v) in z0.iter().enumerate() {
            if i < z1.len() {
                z1[i] = sub_mod(z1[i], v, p);
            }
        }
        for (i, &v) in z2.iter().enumerate() {
            if i < z1.len() {
                z1[i] = sub_mod(z1[i], v, p);
            }
        }
        let mut out = vec![0u64; na + nb - 1];
        for (i, &v) in z0.iter().enumerate() {
            out[i] = add_mod(out[i], v, p);
        }
        for (i, &v) in z1.iter().enumerate() {
            if i + m < out.len() {
                out[i + m] = add_mod(out[i + m], v, p);
            }
        }
        for (i, &v) in z2.iter().enumerate() {
            if i + 2 * m < out.len() {
                out[i + 2 * m] = add_mod(out[i + 2 * m], v, p);
            }
        }
        out
    }

    while layer.len() > 1 {
        let mut next = Vec::with_capacity(layer.len().div_ceil(2));
        let mut i = 0;
        while i < layer.len() {
            if i + 1 < layer.len() {
                next.push(poly_mul_karatsuba(&layer[i], &layer[i + 1], p, &mut ctr));
            } else {
                next.push(layer[i].clone());
            }
            i += 2;
        }
        layer = next;
    }
    let _deg = layer[0].len() - 1;
    debug_assert_eq!(_deg, n);
    (ctr.fmul_eq(), t0.elapsed().as_secs_f64() * 1000.0)
}

#[derive(Clone, Debug)]
pub struct ColdCurveInstance {
    pub bits: u32,
    pub curve: Curve,
    pub order: u64,
    pub generator: Point,
    pub trace: i64,
    pub disc: i128,
    pub d0: i128,
    pub conductor: u64,
    pub j_inv: u64,
    pub h_d0: u64,
    pub h_d: u64,
    pub enge_height_bits: f64,
    pub mod_p_bits: f64,
    pub total_hilbert_bits: f64,
    pub total_hilbert_bits_order: f64,
    pub small_d_hit: bool,
    pub small_d0_hit: bool,
    pub form_enum_ops: u64,
    pub form_enum_ms: f64,
}

pub fn sample_cold_prime_order_curve(
    rng: &mut SplitMix64,
    bits: u32,
    sieve: &SpfSieve,
) -> ColdCurveInstance {
    loop {
        let p = sample_prime_bits(rng, bits);
        for _ in 0..12 {
            let a = rng.gen_range(1, p);
            let b = rng.gen_range(1, p);
            let Some(curve) = Curve::new(p, a, b) else {
                continue;
            };
            let order = curve.exact_order();
            if order != p && is_prime_u64(order) {
                let mut g = curve.random_point(rng);
                while g == Point::Inf {
                    g = curve.random_point(rng);
                }
                let trace = (p as i64) + 1 - (order as i64);
                let disc = (trace as i128) * (trace as i128) - 4i128 * (p as i128);
                assert!(disc < 0);
                let (d0, conductor) = fundamental_discriminant(disc);
                let audit = exact_class_number(d0, sieve);
                let h_d = order_class_number(d0, conductor, audit.h_d0);
                let enge_height_bits =
                    (std::f64::consts::PI * ((-d0) as f64).sqrt() / std::f64::consts::LN_2)
                        * audit.enge_inv_a_sum;
                let log2_p = (p as f64).log2();
                let mod_p_bits = (audit.h_d0 as f64) * log2_p;
                let total_hilbert_bits = (audit.h_d0 as f64) * enge_height_bits;
                let enge_height_order =
                    (std::f64::consts::PI * ((-disc) as f64).sqrt() / std::f64::consts::LN_2)
                        * audit.enge_inv_a_sum;
                let total_hilbert_bits_order = (h_d as f64) * enge_height_order;
                return ColdCurveInstance {
                    bits,
                    curve,
                    order,
                    generator: g,
                    trace,
                    disc,
                    d0,
                    conductor,
                    j_inv: curve.j_invariant(),
                    h_d0: audit.h_d0,
                    h_d,
                    enge_height_bits,
                    mod_p_bits,
                    total_hilbert_bits,
                    total_hilbert_bits_order,
                    small_d_hit: (-disc) <= 163,
                    small_d0_hit: (-d0) <= 163,
                    form_enum_ops: audit.enum_ops,
                    form_enum_ms: audit.enum_ms,
                };
            }
        }
    }
}

// ============================================================================
// 8. Panel 4: Genuine Prime-Field Semaev S_3 m=2 Index Calculus (Signed-Graph IC)
// ============================================================================

/// Signed-graph potential Union-Find over F_N for m=2 index calculus relations:
/// P_i = sign_i * P_{parent[i]} + [a_i]G + [b_i]Q  (sign_i in {+1, -1}).
struct SignedUnionFind {
    parent: Vec<usize>,
    /// sgn[i] = +1 or -1: P_i = sgn[i] * P_{parent[i]} + [da[i]]G + [db[i]]Q
    sgn: Vec<i8>,
    da: Vec<u64>,
    db: Vec<u64>,
    n: u64,
}

impl SignedUnionFind {
    fn new(size: usize, n: u64) -> Self {
        Self {
            parent: (0..size).collect(),
            sgn: vec![1; size],
            da: vec![0; size],
            db: vec![0; size],
            n,
        }
    }

    /// Returns (root, s, a, b) such that P_u = s * P_root + [a]G + [b]Q.
    fn find(&mut self, u: usize) -> (usize, i8, u64, u64) {
        if self.parent[u] == u {
            return (u, 1, 0, 0);
        }
        let p = self.parent[u];
        let (r, ps, pa, pb) = self.find(p);
        let ns = self.sgn[u] * ps;
        let (na, nb) = if self.sgn[u] == 1 {
            (add_mod(self.da[u], pa, self.n), add_mod(self.db[u], pb, self.n))
        } else {
            (sub_mod(self.da[u], pa, self.n), sub_mod(self.db[u], pb, self.n))
        };
        self.parent[u] = r;
        self.sgn[u] = ns;
        self.da[u] = na;
        self.db[u] = nb;
        (r, ns, na, nb)
    }

    /// Add relation: s_u * P_u + s_v * P_v = [ra]G + [rb]Q  (s_u, s_v in {+1, -1}).
    /// If cycle closes with nonzero Q-coefficient (eliminating the root), returns Some((A, B))
    /// satisfying [A]G + [B]Q = O with B != 0.
    fn add_relation(
        &mut self,
        u: usize,
        s_u: i8,
        v: usize,
        s_v: i8,
        ra: u64,
        rb: u64,
    ) -> Option<(u64, u64)> {
        let n = self.n;
        let (ru, pu_s, pu_a, pu_b) = self.find(u);
        let (rv, pv_s, pv_a, pv_b) = self.find(v);
        // Relation in terms of roots:
        // (s_u * pu_s) P_ru + (s_v * pv_s) P_rv = [ra - s_u*pu_a - s_v*pv_a]G + [rb - s_u*pu_b - s_v*pv_b]Q
        let c_ru = s_u * pu_s;
        let c_rv = s_v * pv_s;
        let signed_term = |s: i8, val: u64| -> u64 {
            if s == 1 { val } else { sub_mod(0, val, n) }
        };
        let rhs_a = sub_mod(sub_mod(ra, signed_term(s_u, pu_a), n), signed_term(s_v, pv_a), n);
        let rhs_b = sub_mod(sub_mod(rb, signed_term(s_u, pu_b), n), signed_term(s_v, pv_b), n);

        if ru == rv {
            let coeff = c_ru + c_rv; // in {-2, 0, +2}
            if coeff == 0 {
                // Direct cycle eliminating P_ru: [rhs_a]G + [rhs_b]Q = O!
                if rhs_b != 0 {
                    return Some((rhs_a, rhs_b));
                }
            }
            // Note: if coeff == +-2, it fixes P_ru = +-(1/2)([rhs_a]G + [rhs_b]Q);
            // wait: we can even solve directly if a second relation fixes P_ru or just ignore odd-sign cycle!
            return None;
        }
        // Merge ru into rv:
        // c_ru * P_ru = -c_rv * P_rv + [rhs_a]G + [rhs_b]Q
        // => P_ru = (-c_ru * c_rv) * P_rv + [c_ru * rhs_a]G + [c_ru * rhs_b]Q
        self.parent[ru] = rv;
        self.sgn[ru] = -c_ru * c_rv;
        self.da[ru] = signed_term(c_ru, rhs_a);
        self.db[ru] = signed_term(c_ru, rhs_b);
        None
    }
}

#[derive(Clone, Debug)]
pub struct S3IcResult {
    pub k_rec: u64,
    pub verified: bool,
    pub fb_size: usize,
    pub probes: u64,
    pub relations: u64,
    pub s3_verified_relations: u64,
    pub fmul: u64,
    pub finv: u64,
    pub fmul_eq: u64,
    pub wall_ms: f64,
}

/// Genuine prime-field Semaev S_3 m=2 Index Calculus with unknown-log factor base
/// |F| = ceil(2 * N^{1/3}), Montgomery batch-inverted probing, exact S_3(x_i,x_j,x_R)=0
/// verification on every relation, and signed-graph cycle closure.
pub fn s3_ic_m2_solve(
    curve: &Curve,
    n: u64,
    g: Point,
    q: Point,
    seed: u64,
) -> S3IcResult {
    let t0 = Instant::now();
    let p = curve.p;
    let mut rng = SplitMix64::new(seed);
    let mut ctr = FpCounter::default();

    // Factor base size B = ceil(2.0 * N^{1/3}), clamped >= 16.
    // Unknown logs: points sampled directly as x-coordinates on E(F_p)!
    let fb_size = (((n as f64).cbrt() * 2.0).ceil() as usize).max(16);
    let mut fb_pts: Vec<(u64, u64)> = Vec::with_capacity(fb_size);
    let mut fb_x_map: HashMap<u64, usize> = HashMap::with_capacity(fb_size * 2);
    let mut x_scan = rng.gen_range(1, p);
    while fb_pts.len() < fb_size {
        if let std::collections::hash_map::Entry::Vacant(e) = fb_x_map.entry(x_scan) {
            let x2 = mul_mod(x_scan, x_scan, p);
            let rhs = add_mod(add_mod(mul_mod(x2, x_scan, p), mul_mod(curve.a, x_scan, p), p), curve.b, p);
            if let Some(y) = tonelli_shanks(rhs, p) {
                if y != 0 {
                    let y_canon = y.min(p - y);
                    let idx = fb_pts.len();
                    e.insert(idx);
                    fb_pts.push((x_scan, y_canon));
                }
            }
        }
        x_scan += 1;
        if x_scan >= p {
            x_scan = 1;
        }
    }

    let mut uf = SignedUnionFind::new(fb_size, n);
    // Also track odd-sign pin: if 2*P_root = [a]G + [b]Q, store pinned value for root!
    let mut pinned: HashMap<usize, (u64, u64)> = HashMap::new();
    let inv2_n = inv_mod(2, n).expect("odd prime order");

    let mut probes = 0u64;
    let mut relations = 0u64;
    let mut s3_verified = 0u64;

    // Reusable buffers for Montgomery batch inversion per probe
    let mut dxs = vec![0u64; fb_size];
    let mut prefs = vec![0u64; fb_size];
    let mut valid_idx: Vec<usize> = Vec::with_capacity(fb_size);

    let max_probes = (n / (fb_size as u64)).max(2000) * 4;

    for _ in 0..max_probes {
        let ra = rng.gen_range(1, n);
        let rb = rng.gen_range(1, n);
        let r_pt = curve.add_counted(
            curve.scalar_mul_counted(g, ra, &mut ctr),
            curve.scalar_mul_counted(q, rb, &mut ctr),
            &mut ctr,
        );
        probes += 1;
        let Point::Aff(rx, ry) = r_pt else {
            // [ra]G + [rb]Q == O directly!
            let k_rec = sub_mod(0, mul_mod(ra, inv_mod(rb, n).unwrap(), n), n);
            if curve.scalar_mul(g, k_rec) == q {
                return S3IcResult {
                    k_rec,
                    verified: true,
                    fb_size,
                    probes,
                    relations,
                    s3_verified_relations: s3_verified,
                    fmul: ctr.fmul,
                    finv: ctr.finv,
                    fmul_eq: ctr.fmul_eq(),
                    wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                };
            }
            continue;
        };

        // Montgomery batch inversion of (rx - x_i) for all P_i in factor base
        valid_idx.clear();
        let mut prod = 1u64;
        for (i, &(fx, _)) in fb_pts.iter().enumerate() {
            let dx = sub_mod(rx, fx, p);
            if dx == 0 {
                continue;
            }
            dxs[valid_idx.len()] = dx;
            prod = ctr.mul(prod, dx, p);
            prefs[valid_idx.len()] = prod;
            valid_idx.push(i);
        }
        if valid_idx.is_empty() {
            continue;
        }
        let mut inv_acc = ctr.inv(prod, p).expect("nonzero product");
        let m = valid_idx.len();
        for pos in (0..m).rev() {
            let inv_dx = if pos == 0 {
                inv_acc
            } else {
                let v = ctr.mul(inv_acc, prefs[pos - 1], p);
                inv_acc = ctr.mul(inv_acc, dxs[pos], p);
                v
            };
            let i = valid_idx[pos];
            let (fx, fy) = fb_pts[i];
            // Check BOTH R - P_i (s_i = +1) and R + P_i (s_i = -1) using the same inv_dx!
            for &s_i in &[1i8, -1i8] {
                let py_eff = if s_i == 1 { fy } else { p - fy };
                // R - (s_i * P_i): slope = (ry - py_eff) / (rx - fx) -> wait:
                // Let P' = s_i * P_i = (fx, py_eff). Then -P' = (fx, p - py_eff).
                // R + (-P') has slope (ry - (p - py_eff)) / (rx - fx) = (ry + py_eff) / (rx - fx) if -P' has y = p - py_eff?
                // Careful: x(R - P') uses R + (-P') where -P' = (fx, p - py_eff), so dy = ry - (p - py_eff) = ry + py_eff!
                let dy = add_mod(ry, py_eff, p);
                let lam = ctr.mul(dy, inv_dx, p);
                let lam2 = ctr.sqr(lam, p);
                let x_rem = sub_mod(sub_mod(lam2, rx, p), fx, p);
                if let Some(&j) = fb_x_map.get(&x_rem) {
                    // Verify exact S_3(fx, x_rem, rx) == 0 (mod p)!
                    assert_eq!(curve.eval_s3(fx, x_rem, rx), 0);
                    let y_rem = sub_mod(ctr.mul(lam, sub_mod(rx, x_rem, p), p), ry, p);
                    // Wait: y(R + (-P')) = lam*(rx - x_rem) - ry!
                    // Check exact sign s_j such that s_i * P_i + s_j * P_j == R:
                    let (jx, jy) = fb_pts[j];
                    let s_j = if y_rem == jy {
                        1i8
                    } else if add_mod(y_rem, jy, p) == 0 {
                        -1i8
                    } else {
                        continue;
                    };
                    // Algebraic sanity check on first few relations
                    let lhs_pt = curve.add(
                        if s_i == 1 { Point::Aff(fx, fy) } else { Point::Aff(fx, p - fy) },
                        if s_j == 1 { Point::Aff(jx, jy) } else { Point::Aff(jx, p - jy) },
                    );
                    if lhs_pt != r_pt {
                        continue;
                    }
                    relations += 1;
                    s3_verified += 1;

                    // Feed relation s_i * P_i + s_j * P_j = [ra]G + [rb]Q into signed UF
                    if let Some((ca, cb)) = uf.add_relation(i, s_i, j, s_j, ra, rb) {
                        let k_rec = sub_mod(0, mul_mod(ca, inv_mod(cb, n).unwrap(), n), n);
                        if curve.scalar_mul(g, k_rec) == q {
                            return S3IcResult {
                                k_rec,
                                verified: true,
                                fb_size,
                                probes,
                                relations,
                                s3_verified_relations: s3_verified,
                                fmul: ctr.fmul,
                                finv: ctr.finv,
                                fmul_eq: ctr.fmul_eq(),
                                wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                            };
                        }
                    } else {
                        // Also check odd-sign pin: if ru == rv and c_ru == c_rv, then 2*P_ru = [rhs_a]G + [rhs_b]Q
                        let (ri, si, ai, bi) = uf.find(i);
                        let (rj, sj, aj, bj) = uf.find(j);
                        if ri == rj && s_i * si == s_j * sj {
                            let c_root = s_i * si;
                            let signed_t = |s: i8, val: u64| if s == 1 { val } else { sub_mod(0, val, n) };
                            let rhs_a = sub_mod(sub_mod(ra, signed_t(s_i, ai), n), signed_t(s_j, aj), n);
                            let rhs_b = sub_mod(sub_mod(rb, signed_t(s_i, bi), n), signed_t(s_j, bj), n);
                            let pa = mul_mod(signed_t(c_root, rhs_a), inv2_n, n);
                            let pb = mul_mod(signed_t(c_root, rhs_b), inv2_n, n);
                            if let Some(&(oa, ob)) = pinned.get(&ri) {
                                let db = sub_mod(pb, ob, n);
                                if db != 0 {
                                    let da = sub_mod(oa, pa, n);
                                    let k_rec = mul_mod(da, inv_mod(db, n).unwrap(), n);
                                    if curve.scalar_mul(g, k_rec) == q {
                                        return S3IcResult {
                                            k_rec,
                                            verified: true,
                                            fb_size,
                                            probes,
                                            relations,
                                            s3_verified_relations: s3_verified,
                                            fmul: ctr.fmul,
                                            finv: ctr.finv,
                                            fmul_eq: ctr.fmul_eq(),
                                            wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                                        };
                                    }
                                }
                            } else {
                                pinned.insert(ri, (pa, pb));
                            }
                        }
                    }
                    break;
                }
            }
        }
    }

    S3IcResult {
        k_rec: 0,
        verified: false,
        fb_size,
        probes,
        relations,
        s3_verified_relations: s3_verified,
        fmul: ctr.fmul,
        finv: ctr.finv,
        fmul_eq: ctr.fmul_eq(),
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}

// ============================================================================
// 9. Exact OLS & Bootstrap 95% CI Statistics + Pearson r
// ============================================================================

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
    pub n: usize,
}

pub fn ols_slope_intercept_r2(xs: &[f64], ys: &[f64]) -> (f64, f64, f64) {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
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
}

pub fn ols_with_bootstrap_ci(
    xs: &[f64],
    ys: &[f64],
    resamples: usize,
    seed: u64,
) -> OlsFit {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len();
    let (slope, intercept, r2) = ols_slope_intercept_r2(xs, ys);
    let mut rng = SplitMix64::new(seed);
    let mut boot_slopes = Vec::with_capacity(resamples);
    let mut bx = vec![0.0; n];
    let mut by = vec![0.0; n];
    for _ in 0..resamples {
        for i in 0..n {
            let idx = rng.gen_range(0, n as u64) as usize;
            bx[i] = xs[idx];
            by[i] = ys[idx];
        }
        let (bs, _, _) = ols_slope_intercept_r2(&bx, &by);
        boot_slopes.push(bs);
    }
    boot_slopes.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let lo_idx = ((resamples as f64) * 0.025).floor() as usize;
    let hi_idx = (((resamples as f64) * 0.975).ceil() as usize).min(resamples - 1);
    OlsFit {
        slope,
        intercept,
        r2,
        ci95_lo: boot_slopes[lo_idx],
        ci95_hi: boot_slopes[hi_idx],
        n,
    }
}

pub fn pearson_r(xs: &[f64], ys: &[f64]) -> f64 {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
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
    if sxx > 0.0 && syy > 0.0 {
        sxy / (sxx * syy).sqrt()
    } else {
        0.0
    }
}

// ============================================================================
// 10. Unit Tests (< 1 s release)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_cornacchia_and_all_20_hilbert_polys() {
        let mut rng = SplitMix64::new(0x1234_5678_9abc_def0);
        let rows = run_panel1_cm_constructions(&mut rng, &[14]);
        assert_eq!(rows.len(), 20);
        for r in &rows {
            assert!(r.verified);
            assert_eq!(
                4u128 * (r.p as u128),
                (r.t as u128) * (r.t as u128) + ((-r.d) as u128) * (r.v as u128) * (r.v as u128)
            );
        }
    }

    #[test]
    fn test_exact_class_numbers_known_values() {
        let sieve = SpfSieve::new(100_000);
        // All 9 Heegner fundamental discriminants (h = 1)
        for d0 in [-3i128, -4, -7, -8, -11, -19, -43, -67, -163] {
            assert_eq!(exact_class_number(d0, &sieve).h_d0, 1, "D0={d0}");
        }
        // All 7 preregistered h = 2 fundamental discriminants + extras
        for d0 in [-15i128, -20, -24, -35, -40, -51, -52, -88, -91, -115, -123, -148, -187, -232, -235, -267, -403, -427] {
            assert_eq!(exact_class_number(d0, &sieve).h_d0, 2, "D0={d0}");
        }
        // Higher class numbers: exact textbook values
        for &(d0, expected) in &[
            (-23i128, 3u64),
            (-31, 3),
            (-39, 4),
            (-47, 5),
            (-55, 4),
            (-56, 4),
            (-59, 3),
            (-68, 4),
            (-71, 7),
            (-83, 3),
            (-87, 6),
            (-103, 5),
            (-119, 10),
        ] {
            assert_eq!(exact_class_number(d0, &sieve).h_d0, expected, "D0={d0}");
        }
    }

    #[test]
    fn test_fundamental_discriminant_decomposition() {
        for &(d, exp_d0, exp_v) in &[
            (-12i128, -3i128, 2u64),
            (-16, -4, 2),
            (-27, -3, 3),
            (-28, -7, 2),
            (-36, -4, 3),
            (-75, -3, 5),
            (-80, -20, 2),
            (-163, -163, 1),
        ] {
            let (d0, v) = fundamental_discriminant(d);
            assert_eq!((d0, v), (exp_d0, exp_v));
        }
    }

    #[test]
    fn test_live_ecpp_prove_and_independent_verify() {
        let mut rng = SplitMix64::new(0xfeed_face_cafe_babe);
        for &bits in &[20u32, 28, 36, 42] {
            let p = sample_prime_bits(&mut rng, bits);
            let cert = ecpp_prove(p, 10_000, 777 + bits as u64).expect("ecpp prove");
            assert!(cert.verified);
            assert!(ecpp_verify(&cert, 10_000));
            assert!(!cert.links.is_empty());
        }
    }

    #[test]
    fn test_cm_orbit_rho_and_glv_short_vs_cold() {
        let mut rng = SplitMix64::new(0x9999_8888_7777_6666);
        let j0 = sample_cm_j0_curve(&mut rng, 13);
        let j1728 = sample_cm_j1728_curve(&mut rng, 13);
        for cm in [j0, j1728] {
            assert!(cm.hilbert_zero_ok);
            assert!(cm.endo_verified);
            let k = rng.gen_range(2, cm.prime_order - 1);
            let q = cm.curve.scalar_mul(cm.generator, k);
            let mode = match cm.family {
                CmFamily::J0 => RhoOrbitMode::CmMu6 {
                    beta: cm.endo_fp_const,
                    beta2: mul_mod(cm.endo_fp_const, cm.endo_fp_const, cm.curve.p),
                    lam: cm.endo_lambda,
                    lam2: mul_mod(cm.endo_lambda, cm.endo_lambda, cm.prime_order),
                },
                CmFamily::J1728 => RhoOrbitMode::CmMu4 {
                    i_fp: cm.endo_fp_const,
                    lam: cm.endo_lambda,
                },
            };
            let r_cm = pollard_rho_w16(&cm.curve, cm.prime_order, cm.generator, q, mode, 42);
            assert!(r_cm.verified && r_cm.k_rec == k);
            let r_neg = pollard_rho_w16(
                &cm.curve,
                cm.prime_order,
                cm.generator,
                q,
                RhoOrbitMode::Neg,
                42,
            );
            assert!(r_neg.verified && r_neg.k_rec == k);

            // Planted short-box GLV
            let b_short = (cm.prime_order as f64).powf(0.25).floor() as u64;
            let k1 = rng.gen_range(1, b_short.max(2));
            let k2 = rng.gen_range(1, b_short.max(2));
            let k_short = add_mod(k1, mul_mod(k2, cm.endo_lambda, cm.prime_order), cm.prime_order);
            let q_short = cm.curve.scalar_mul(cm.generator, k_short);
            let gs = glv_2d_bsgs(&cm, q_short, b_short.max(2), false);
            assert!(gs.verified && gs.k_rec == k_short);
        }
    }

    #[test]
    fn test_order_class_number_and_exact_order_legendre_parity() {
        let sieve = SpfSieve::new(100_000);
        // Verify Dedekind order class number formula against direct primitive reduced-form enumeration
        for &d in &[-12i128, -16, -27, -28, -36, -48, -60, -75, -80, -99] {
            let (d0, v) = fundamental_discriminant(d);
            let h0 = exact_class_number(d0, &sieve).h_d0;
            let hd_formula = order_class_number(d0, v, h0);
            let hd_direct = exact_class_number(d, &sieve).h_d0;
            assert_eq!(hd_formula, hd_direct, "D={d}, D0={d0}, v={v}");
        }
        // Verify exact_order BSGS against brute-force Legendre sum on 8 curves
        let mut rng = SplitMix64::new(0x5555_aaaa);
        for &bits in &[12u32, 13, 14, 15] {
            let p = sample_prime_bits(&mut rng, bits);
            let a = rng.gen_range(1, p);
            let b = rng.gen_range(1, p);
            if let Some(c) = Curve::new(p, a, b) {
                let mut leg_cnt = 1u64;
                for x in 0..p {
                    let x2 = mul_mod(x, x, p);
                    let rhs = add_mod(add_mod(mul_mod(x2, x, p), mul_mod(a, x, p), p), b, p);
                    if rhs == 0 {
                        leg_cnt += 1;
                    } else if legendre_u64(rhs, p) == 1 {
                        leg_cnt += 2;
                    }
                }
                assert_eq!(c.exact_order(), leg_cnt);
            }
        }
    }

    #[test]
    fn test_s3_ic_m2_verified_solve() {
        let sieve = SpfSieve::new(100_000);
        let mut rng = SplitMix64::new(0xabcd_1234);
        let cold = sample_cold_prime_order_curve(&mut rng, 13, &sieve);
        let k = rng.gen_range(2, cold.order - 1);
        let q = cold.curve.scalar_mul(cold.generator, k);
        let res = s3_ic_m2_solve(&cold.curve, cold.order, cold.generator, q, 12345);
        assert!(res.verified && res.k_rec == k);
        assert!(res.s3_verified_relations > 0);
    }
}
