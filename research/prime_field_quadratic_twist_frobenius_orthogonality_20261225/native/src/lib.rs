#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::time::Instant;

// ---------------------------------------------------------------------------
// Deterministic SplitMix64 PRNG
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

    pub fn gen_range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        let threshold = (0u64.wrapping_sub(bound)) % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Exact F_p arithmetic (u64 with u128 intermediates)
// ---------------------------------------------------------------------------

#[inline]
pub fn add_mod(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 + b as u128) % (p as u128)) as u64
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
    (((a as u128) * (b as u128)) % (p as u128)) as u64
}

#[inline]
pub fn mul_mod_counted(a: u64, b: u64, p: u64, muls: &mut u64) -> u64 {
    *muls += 1;
    mul_mod(a, b, p)
}

pub fn pow_mod(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mul_mod(res, base, p);
        }
        base = mul_mod(base, base, p);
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

pub fn inv_mod(a: u64, m: u64) -> Option<u64> {
    if a == 0 || m <= 1 {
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

pub fn smallest_qnr(p: u64) -> u64 {
    let mut d = 2u64;
    while d < p {
        if legendre(d, p) == -1 {
            return d;
        }
        d += 1;
    }
    panic!("no QNR found for prime {p}");
}

pub fn sqrt_mod(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if legendre(a, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        let r = pow_mod(a, (p + 1) / 4, p);
        debug_assert_eq!(mul_mod(r, r, p), a);
        return Some(r);
    }
    // Tonelli-Shanks
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let z = smallest_qnr(p);
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(a, q, p);
    let mut r = pow_mod(a, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut t2 = mul_mod(t, t, p);
        while t2 != 1 {
            t2 = mul_mod(t2, t2, p);
            i += 1;
        }
        let b = pow_mod(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_mod(b, b, p);
        t = mul_mod(t, c, p);
        r = mul_mod(r, b, p);
    }
    debug_assert_eq!(mul_mod(r, r, p), a);
    Some(r)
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

pub fn isqrt_u64(n: u64) -> u64 {
    if n < 2 {
        return n;
    }
    let mut x = (n as f64).sqrt() as u64;
    while (x as u128) * (x as u128) > n as u128 {
        x -= 1;
    }
    while ((x + 1) as u128) * ((x + 1) as u128) <= n as u128 {
        x += 1;
    }
    x
}

fn pollard_factor_step(n: u64) -> u64 {
    if n.is_multiple_of(2) {
        return 2;
    }
    for c in 1u64..1000 {
        let f = |x: u64| -> u64 { add_mod(mul_mod(x, x, n), c, n) };
        let mut x = 2u64;
        let mut y = 2u64;
        let mut d = 1u64;
        while d == 1 {
            x = f(x);
            y = f(f(y));
            let diff = x.abs_diff(y);
            d = gcd_u64(diff, n);
        }
        if d != n {
            return d;
        }
    }
    // Fallback trial division
    let lim = isqrt_u64(n);
    let mut f = 3u64;
    while f <= lim {
        if n.is_multiple_of(f) {
            return f;
        }
        f += 2;
    }
    n
}

fn factor_recursive(n: u64, out: &mut Vec<u64>) {
    if n <= 1 {
        return;
    }
    if is_prime_u64(n) {
        out.push(n);
        return;
    }
    let d = pollard_factor_step(n);
    factor_recursive(d, out);
    factor_recursive(n / d, out);
}

pub fn factor_u64(mut n: u64) -> Vec<(u64, u32)> {
    let mut primes = Vec::new();
    for d in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        while n.is_multiple_of(d) {
            primes.push(d);
            n /= d;
        }
    }
    if n > 1 {
        factor_recursive(n, &mut primes);
    }
    primes.sort_unstable();
    let mut res: Vec<(u64, u32)> = Vec::new();
    for p in primes {
        if let Some(last) = res.last_mut() {
            if last.0 == p {
                last.1 += 1;
                continue;
            }
        }
        res.push((p, 1));
    }
    res
}

pub fn max_prime_factor(n: u64) -> u64 {
    factor_u64(n).last().map(|&(p, _)| p).unwrap_or(1)
}

pub fn crt_pair(r1: u64, m1: u64, r2: u64, m2: u64) -> (u64, u64) {
    debug_assert_eq!(gcd_u64(m1, m2), 1);
    let inv = inv_mod(m1 % m2, m2).expect("moduli must be coprime");
    let diff = sub_mod(r2 % m2, r1 % m2, m2);
    let t = mul_mod(diff, inv, m2);
    let m = (m1 as u128) * (m2 as u128);
    let r = (r1 as u128) + (m1 as u128) * (t as u128);
    ((r % m) as u64, m as u64)
}

pub fn crt_pair_u128(r1: u128, m1: u128, r2: u64, m2: u64) -> (u128, u128) {
    let m2_128 = m2 as u128;
    let m1_mod = (m1 % m2_128) as u64;
    let inv = inv_mod(m1_mod, m2).expect("moduli must be coprime") as u128;
    let r1_mod = (r1 % m2_128) as u64;
    let diff = sub_mod(r2 % m2, r1_mod, m2) as u128;
    let t = (diff * inv) % m2_128;
    let m = m1 * m2_128;
    let r = (r1 + m1 * t) % m;
    (r, m)
}

// ---------------------------------------------------------------------------
// Short Weierstrass Elliptic Curve E(F_p): y^2 = x^3 + a*x + b
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PointFp {
    Infinity,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct CurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl CurveFp {
    pub fn discriminant_nonzero(&self) -> bool {
        let a3 = mul_mod(mul_mod(self.a, self.a, self.p), self.a, self.p);
        let b2 = mul_mod(self.b, self.b, self.p);
        let d = add_mod(mul_mod(4, a3, self.p), mul_mod(27, b2, self.p), self.p);
        d != 0
    }

    pub fn rhs(&self, x: u64) -> u64 {
        let x2 = mul_mod(x, x, self.p);
        let x3 = mul_mod(x2, x, self.p);
        add_mod(add_mod(x3, mul_mod(self.a, x, self.p), self.p), self.b, self.p)
    }

    pub fn on_curve(&self, pt: PointFp) -> bool {
        match pt {
            PointFp::Infinity => true,
            PointFp::Affine(x, y) => {
                x < self.p && y < self.p && mul_mod(y, y, self.p) == self.rhs(x)
            }
        }
    }

    pub fn neg(&self, pt: PointFp) -> PointFp {
        match pt {
            PointFp::Infinity => PointFp::Infinity,
            PointFp::Affine(x, y) => PointFp::Affine(x, sub_mod(0, y, self.p)),
        }
    }

    pub fn add(&self, p1: PointFp, p2: PointFp) -> PointFp {
        add_fp_unvalidated(self.p, self.a, p1, p2)
    }

    pub fn add_counted(
        &self,
        p1: PointFp,
        p2: PointFp,
        muls: &mut u64,
        invs: &mut u64,
    ) -> PointFp {
        add_fp_unvalidated_counted(self.p, self.a, p1, p2, muls, invs)
    }

    pub fn scalar_mul(&self, pt: PointFp, k: u64) -> PointFp {
        scalar_mul_fp_unvalidated(self.p, self.a, pt, k)
    }

    pub fn twist(&self, d: u64) -> CurveFp {
        let d2 = mul_mod(d, d, self.p);
        let d3 = mul_mod(d2, d, self.p);
        CurveFp {
            p: self.p,
            a: mul_mod(d2, self.a, self.p),
            b: mul_mod(d3, self.b, self.p),
        }
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> PointFp {
        loop {
            let x = rng.gen_range(self.p);
            let rhs = self.rhs(x);
            if let Some(y) = sqrt_mod(rhs, self.p) {
                if y == 0 {
                    continue;
                }
                let y = if (rng.next_u64() & 1) == 0 {
                    y
                } else {
                    sub_mod(0, y, self.p)
                };
                return PointFp::Affine(x, y);
            }
        }
    }
}

/// Unvalidated short-Weierstrass addition: notice `b` is NEVER read!
pub fn add_fp_unvalidated(p: u64, a: u64, p1: PointFp, p2: PointFp) -> PointFp {
    match (p1, p2) {
        (PointFp::Infinity, q) => q,
        (q, PointFp::Infinity) => q,
        (PointFp::Affine(x1, y1), PointFp::Affine(x2, y2)) => {
            if x1 == x2 {
                if add_mod(y1, y2, p) == 0 {
                    return PointFp::Infinity;
                }
                // Tangent slope: (3*x1^2 + a) / (2*y1)
                let num = add_mod(mul_mod(3, mul_mod(x1, x1, p), p), a, p);
                let den = add_mod(y1, y1, p);
                let lam = mul_mod(num, inv_mod(den, p).expect("2*y1 != 0"), p);
                let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), x1, p), x2, p);
                let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                PointFp::Affine(x3, y3)
            } else {
                // Chord slope: (y2 - y1) / (x2 - x1)
                let num = sub_mod(y2, y1, p);
                let den = sub_mod(x2, x1, p);
                let lam = mul_mod(num, inv_mod(den, p).expect("x2 != x1"), p);
                let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), x1, p), x2, p);
                let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                PointFp::Affine(x3, y3)
            }
        }
    }
}

pub fn add_fp_unvalidated_counted(
    p: u64,
    a: u64,
    p1: PointFp,
    p2: PointFp,
    muls: &mut u64,
    invs: &mut u64,
) -> PointFp {
    match (p1, p2) {
        (PointFp::Infinity, q) => q,
        (q, PointFp::Infinity) => q,
        (PointFp::Affine(x1, y1), PointFp::Affine(x2, y2)) => {
            if x1 == x2 {
                if add_mod(y1, y2, p) == 0 {
                    return PointFp::Infinity;
                }
                let x1_sq = mul_mod_counted(x1, x1, p, muls);
                let three_x1_sq = add_mod(add_mod(x1_sq, x1_sq, p), x1_sq, p);
                let num = add_mod(three_x1_sq, a, p);
                let den = add_mod(y1, y1, p);
                *invs += 1;
                let inv = inv_mod(den, p).expect("2*y1 != 0");
                let lam = mul_mod_counted(num, inv, p, muls);
                let lam_sq = mul_mod_counted(lam, lam, p, muls);
                let x3 = sub_mod(sub_mod(lam_sq, x1, p), x2, p);
                let y3 = sub_mod(mul_mod_counted(lam, sub_mod(x1, x3, p), p, muls), y1, p);
                PointFp::Affine(x3, y3)
            } else {
                let num = sub_mod(y2, y1, p);
                let den = sub_mod(x2, x1, p);
                *invs += 1;
                let inv = inv_mod(den, p).expect("x2 != x1");
                let lam = mul_mod_counted(num, inv, p, muls);
                let lam_sq = mul_mod_counted(lam, lam, p, muls);
                let x3 = sub_mod(sub_mod(lam_sq, x1, p), x2, p);
                let y3 = sub_mod(mul_mod_counted(lam, sub_mod(x1, x3, p), p, muls), y1, p);
                PointFp::Affine(x3, y3)
            }
        }
    }
}

/// Unvalidated short-Weierstrass scalar multiplication oracle (never reads `b`!).
pub fn scalar_mul_fp_unvalidated(p: u64, a: u64, pt: PointFp, mut k: u64) -> PointFp {
    let mut acc = PointFp::Infinity;
    let mut base = pt;
    while k > 0 {
        if (k & 1) == 1 {
            acc = add_fp_unvalidated(p, a, acc, base);
        }
        base = add_fp_unvalidated(p, a, base, base);
        k >>= 1;
    }
    acc
}

// ---------------------------------------------------------------------------
// Exact x-only Brier-Joye Weierstrass scalar-multiplication oracle
// Operates identically on E(F_p) and E^d_1: d*Y^2 = x^3 + a*x + b
// ---------------------------------------------------------------------------

#[inline]
fn x_only_double(p: u64, a: u64, b: u64, pt: (u64, u64)) -> (u64, u64) {
    let (x, z) = pt;
    if z == 0 {
        return (1, 0);
    }
    let x2 = mul_mod(x, x, p);
    let z2 = mul_mod(z, z, p);
    let az2 = mul_mod(a, z2, p);
    let t = sub_mod(x2, az2, p);
    let t2 = mul_mod(t, t, p);
    let z3 = mul_mod(z2, z, p);
    let bz3 = mul_mod(b, z3, p);
    let eight_b_x_z3 = mul_mod(8, mul_mod(x, bz3, p), p);
    let x_out = sub_mod(t2, eight_b_x_z3, p);

    let x3 = mul_mod(x2, x, p);
    let axz2 = mul_mod(x, az2, p);
    let poly = add_mod(add_mod(x3, axz2, p), bz3, p);
    let z_out = mul_mod(4, mul_mod(z, poly, p), p);
    if z_out == 0 {
        (1, 0)
    } else {
        (x_out, z_out)
    }
}

#[inline]
fn x_only_diff_add(p: u64, a: u64, b: u64, p1: (u64, u64), p2: (u64, u64), x0: u64) -> (u64, u64) {
    let (x1, z1) = p1;
    let (x2, z2) = p2;
    if z1 == 0 {
        return p2;
    }
    if z2 == 0 {
        return p1;
    }
    let x1z2 = mul_mod(x1, z2, p);
    let x2z1 = mul_mod(x2, z1, p);
    let diff = sub_mod(x1z2, x2z1, p);
    if diff == 0 {
        return (1, 0);
    }
    let d_sum = mul_mod(diff, diff, p);
    let sum_xz = add_mod(x1z2, x2z1, p);
    let x1x2 = mul_mod(x1, x2, p);
    let z1z2 = mul_mod(z1, z2, p);
    let az1z2 = mul_mod(a, z1z2, p);
    let term1 = mul_mod(2, mul_mod(sum_xz, add_mod(x1x2, az1z2, p), p), p);
    let term2 = mul_mod(4, mul_mod(b, mul_mod(z1z2, z1z2, p), p), p);
    let n_sum = add_mod(term1, term2, p);
    let x_out = sub_mod(n_sum, mul_mod(x0, d_sum, p), p);
    (x_out, d_sum)
}

/// Unvalidated x-only scalar multiplication oracle on y^2 = x^3 + a*x + b.
/// Returns None for point at infinity, Some(x([k]P)) otherwise.
pub fn x_only_scalar_mul(p: u64, a: u64, b: u64, x0: u64, k: u64) -> Option<u64> {
    if k == 0 {
        return None;
    }
    let mut r0 = (1u64, 0u64); // Infinity
    let mut r1 = (x0 % p, 1u64); // P_0
    let bits = 64 - k.leading_zeros();
    for i in (0..bits).rev() {
        let bit = (k >> i) & 1;
        if bit == 0 {
            r1 = x_only_diff_add(p, a, b, r0, r1, x0 % p);
            r0 = x_only_double(p, a, b, r0);
        } else {
            r0 = x_only_diff_add(p, a, b, r0, r1, x0 % p);
            r1 = x_only_double(p, a, b, r1);
        }
    }
    if r0.1 == 0 {
        None
    } else {
        Some(mul_mod(r0.0, inv_mod(r0.1, p).expect("z != 0"), p))
    }
}

// ---------------------------------------------------------------------------
// Explicit F_{p^2} = F_p[u]/(u^2 - d) and E^d(F_{p^2}) arithmetic
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Fp2 {
    pub c0: u64,
    pub c1: u64,
}

impl Fp2 {
    pub const ZERO: Fp2 = Fp2 { c0: 0, c1: 0 };
    pub const ONE: Fp2 = Fp2 { c0: 1, c1: 0 };

    #[inline]
    pub fn from_fp(x: u64) -> Self {
        Self { c0: x, c1: 0 }
    }

    #[inline]
    pub fn is_zero(&self) -> bool {
        self.c0 == 0 && self.c1 == 0
    }

    #[inline]
    pub fn add(self, o: Self, p: u64) -> Self {
        Self {
            c0: add_mod(self.c0, o.c0, p),
            c1: add_mod(self.c1, o.c1, p),
        }
    }

    #[inline]
    pub fn sub(self, o: Self, p: u64) -> Self {
        Self {
            c0: sub_mod(self.c0, o.c0, p),
            c1: sub_mod(self.c1, o.c1, p),
        }
    }

    #[inline]
    pub fn neg(self, p: u64) -> Self {
        Self {
            c0: sub_mod(0, self.c0, p),
            c1: sub_mod(0, self.c1, p),
        }
    }

    /// Karatsuba F_{p^2} multiplication: exact 3 general F_p multiplications.
    #[inline]
    pub fn mul(self, o: Self, p: u64, d: u64) -> Self {
        let ac = mul_mod(self.c0, o.c0, p);
        let bd = mul_mod(self.c1, o.c1, p);
        let s1 = add_mod(self.c0, self.c1, p);
        let s2 = add_mod(o.c0, o.c1, p);
        let cross = sub_mod(sub_mod(mul_mod(s1, s2, p), ac, p), bd, p);
        let re = add_mod(ac, mul_mod(d, bd, p), p);
        Self { c0: re, c1: cross }
    }

    #[inline]
    pub fn mul_counted(self, o: Self, p: u64, d: u64, muls: &mut u64) -> Self {
        let ac = mul_mod_counted(self.c0, o.c0, p, muls);
        let bd = mul_mod_counted(self.c1, o.c1, p, muls);
        let s1 = add_mod(self.c0, self.c1, p);
        let s2 = add_mod(o.c0, o.c1, p);
        let cross = sub_mod(sub_mod(mul_mod_counted(s1, s2, p, muls), ac, p), bd, p);
        let re = add_mod(ac, mul_mod(d, bd, p), p);
        Self { c0: re, c1: cross }
    }

    #[inline]
    pub fn sqr_counted(self, p: u64, d: u64, muls: &mut u64) -> Self {
        let a2 = mul_mod_counted(self.c0, self.c0, p, muls);
        let b2 = mul_mod_counted(self.c1, self.c1, p, muls);
        let ab = mul_mod_counted(self.c0, self.c1, p, muls);
        let re = add_mod(a2, mul_mod(d, b2, p), p);
        let im = add_mod(ab, ab, p);
        Self { c0: re, c1: im }
    }

    #[inline]
    pub fn inv(self, p: u64, d: u64) -> Option<Self> {
        let norm = sub_mod(
            mul_mod(self.c0, self.c0, p),
            mul_mod(d, mul_mod(self.c1, self.c1, p), p),
            p,
        );
        let inv_n = inv_mod(norm, p)?;
        Some(Self {
            c0: mul_mod(self.c0, inv_n, p),
            c1: mul_mod(sub_mod(0, self.c1, p), inv_n, p),
        })
    }

    #[inline]
    pub fn inv_counted(self, p: u64, d: u64, muls: &mut u64, invs: &mut u64) -> Option<Self> {
        let a2 = mul_mod_counted(self.c0, self.c0, p, muls);
        let b2 = mul_mod_counted(self.c1, self.c1, p, muls);
        let norm = sub_mod(a2, mul_mod(d, b2, p), p);
        *invs += 1;
        let inv_n = inv_mod(norm, p)?;
        let c0 = mul_mod_counted(self.c0, inv_n, p, muls);
        let c1 = mul_mod_counted(sub_mod(0, self.c1, p), inv_n, p, muls);
        Some(Self { c0, c1 })
    }

    /// Genuine p-th power Frobenius via binary exponentiation in F_{p^2}.
    pub fn pow(self, mut exp: u64, p: u64, d: u64) -> Self {
        let mut res = Fp2::ONE;
        let mut base = self;
        while exp > 0 {
            if (exp & 1) == 1 {
                res = res.mul(base, p, d);
            }
            base = base.mul(base, p, d);
            exp >>= 1;
        }
        res
    }

    pub fn frob_pow(self, p: u64, d: u64) -> Self {
        self.pow(p, p, d)
    }

    pub fn conj(self, p: u64) -> Self {
        Self {
            c0: self.c0,
            c1: sub_mod(0, self.c1, p),
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PointFp2 {
    Infinity,
    Affine(Fp2, Fp2),
}

#[derive(Clone, Copy, Debug)]
pub struct CurveFp2 {
    pub p: u64,
    pub d: u64,
    pub a: Fp2,
    pub b: Fp2,
}

impl CurveFp2 {
    pub fn from_curve_fp(c: CurveFp, d: u64) -> Self {
        Self {
            p: c.p,
            d,
            a: Fp2::from_fp(c.a),
            b: Fp2::from_fp(c.b),
        }
    }

    pub fn on_curve(&self, pt: PointFp2) -> bool {
        match pt {
            PointFp2::Infinity => true,
            PointFp2::Affine(x, y) => {
                let lhs = y.mul(y, self.p, self.d);
                let x2 = x.mul(x, self.p, self.d);
                let x3 = x2.mul(x, self.p, self.d);
                let rhs = x3.add(self.a.mul(x, self.p, self.d), self.p).add(self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: PointFp2) -> PointFp2 {
        match pt {
            PointFp2::Infinity => PointFp2::Infinity,
            PointFp2::Affine(x, y) => PointFp2::Affine(x, y.neg(self.p)),
        }
    }

    pub fn frob_pow(&self, pt: PointFp2) -> PointFp2 {
        match pt {
            PointFp2::Infinity => PointFp2::Infinity,
            PointFp2::Affine(x, y) => {
                PointFp2::Affine(x.frob_pow(self.p, self.d), y.frob_pow(self.p, self.d))
            }
        }
    }

    pub fn add(&self, p1: PointFp2, p2: PointFp2) -> PointFp2 {
        let mut m = 0u64;
        let mut i = 0u64;
        self.add_counted(p1, p2, &mut m, &mut i)
    }

    pub fn add_counted(
        &self,
        p1: PointFp2,
        p2: PointFp2,
        muls: &mut u64,
        invs: &mut u64,
    ) -> PointFp2 {
        let p = self.p;
        let d = self.d;
        match (p1, p2) {
            (PointFp2::Infinity, q) => q,
            (q, PointFp2::Infinity) => q,
            (PointFp2::Affine(x1, y1), PointFp2::Affine(x2, y2)) => {
                if x1 == x2 {
                    if y1.add(y2, p).is_zero() {
                        return PointFp2::Infinity;
                    }
                    let x1_sq = x1.sqr_counted(p, d, muls);
                    let three_x1_sq = x1_sq.add(x1_sq, p).add(x1_sq, p);
                    let num = three_x1_sq.add(self.a, p);
                    let den = y1.add(y1, p);
                    let inv = den.inv_counted(p, d, muls, invs).expect("2*y1 != 0");
                    let lam = num.mul_counted(inv, p, d, muls);
                    let lam_sq = lam.sqr_counted(p, d, muls);
                    let x3 = lam_sq.sub(x1, p).sub(x2, p);
                    let y3 = lam.mul_counted(x1.sub(x3, p), p, d, muls).sub(y1, p);
                    PointFp2::Affine(x3, y3)
                } else {
                    let num = y2.sub(y1, p);
                    let den = x2.sub(x1, p);
                    let inv = den.inv_counted(p, d, muls, invs).expect("x2 != x1");
                    let lam = num.mul_counted(inv, p, d, muls);
                    let lam_sq = lam.sqr_counted(p, d, muls);
                    let x3 = lam_sq.sub(x1, p).sub(x2, p);
                    let y3 = lam.mul_counted(x1.sub(x3, p), p, d, muls).sub(y1, p);
                    PointFp2::Affine(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, pt: PointFp2, mut k: u64) -> PointFp2 {
        let mut acc = PointFp2::Infinity;
        let mut base = pt;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn scalar_mul_u128(&self, pt: PointFp2, mut k: u128) -> PointFp2 {
        let mut acc = PointFp2::Infinity;
        let mut base = pt;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }
}

/// Explicit F_{p^2}-isomorphism psi: E(F_p) -> E^d(F_{p^2}) given by psi(x, y) = (d*x, d*u*y).
pub fn psi_iso(pt: PointFp, p: u64, d: u64) -> PointFp2 {
    match pt {
        PointFp::Infinity => PointFp2::Infinity,
        PointFp::Affine(x, y) => PointFp2::Affine(
            Fp2 {
                c0: mul_mod(d, x, p),
                c1: 0,
            },
            Fp2 {
                c0: 0,
                c1: mul_mod(d, y, p),
            },
        ),
    }
}

pub fn psi_iso_inv(pt: PointFp2, p: u64, d: u64) -> Option<PointFp> {
    match pt {
        PointFp2::Infinity => Some(PointFp::Infinity),
        PointFp2::Affine(x, y) => {
            if x.c1 != 0 || y.c0 != 0 {
                return None;
            }
            let d_inv = inv_mod(d, p)?;
            Some(PointFp::Affine(
                mul_mod(d_inv, x.c0, p),
                mul_mod(d_inv, y.c1, p),
            ))
        }
    }
}

// ---------------------------------------------------------------------------
// Exact Hasse-interval Shanks BSGS order computation
// ---------------------------------------------------------------------------

/// Find a Hasse-interval multiple `m` of `ord(pt)` such that `[m]pt == O`.
pub fn hasse_bsgs_multiple(curve: &CurveFp, pt: PointFp) -> Option<u64> {
    let p = curve.p;
    let bound = 2 * isqrt_u64(p) + 1;
    let m_step = isqrt_u64(bound) + 1;

    let mut baby: HashMap<PointFp, u64> = HashMap::with_capacity((m_step + 2) as usize);
    let mut cur = PointFp::Infinity;
    for j in 0..=m_step {
        baby.entry(cur).or_insert(j);
        cur = curve.add(cur, pt);
    }

    let q0 = curve.scalar_mul(pt, p + 1);
    let giant = curve.scalar_mul(pt, m_step);
    let neg_giant = curve.neg(giant);

    // Search t in [-bound, +bound]: [p + 1 - t]P = O <=> Q0 = [t]P.
    // Q0 - i*giant = j*P => t = i*m_step + j => order = p + 1 - t
    // Q0 + i*giant = j*P => t = -i*m_step + j => order = p + 1 - t
    let mut cur_pos = q0;
    let mut cur_neg = q0;
    for i in 0..=m_step {
        if let Some(&j) = baby.get(&cur_pos) {
            let t = (i as i128) * (m_step as i128) + (j as i128);
            let cand = (p as i128) + 1 - t;
            if cand > 0 && curve.scalar_mul(pt, cand as u64) == PointFp::Infinity {
                return Some(cand as u64);
            }
        }
        if let Some(&j) = baby.get(&cur_neg) {
            let t = -(i as i128) * (m_step as i128) + (j as i128);
            let cand = (p as i128) + 1 - t;
            if cand > 0 && curve.scalar_mul(pt, cand as u64) == PointFp::Infinity {
                return Some(cand as u64);
            }
        }
        cur_pos = curve.add(cur_pos, neg_giant);
        cur_neg = curve.add(cur_neg, giant);
    }
    None
}

/// Exact order of a point `pt` given a known multiple `mult` with `[mult]pt == O`.
pub fn exact_point_order(curve: &CurveFp, pt: PointFp, mult: u64) -> u64 {
    let mut ord = mult;
    let factors = factor_u64(mult);
    for (q, e) in factors {
        for _ in 0..e {
            if curve.scalar_mul(pt, ord / q) == PointFp::Infinity {
                ord /= q;
            } else {
                break;
            }
        }
    }
    debug_assert_eq!(curve.scalar_mul(pt, ord), PointFp::Infinity);
    ord
}

/// Verify prime-order curve: returns exact prime order `N = #E(F_p)` if prime.
pub fn prime_curve_order(curve: &CurveFp, rng: &mut SplitMix64) -> Option<u64> {
    let pt = curve.random_point(rng);
    let cand = hasse_bsgs_multiple(curve, pt)?;
    if !is_prime_u64(cand) {
        return None;
    }
    // For p >= 64, p + 1 - 2*sqrt(p) > 4*sqrt(p), so a prime in the Hasse
    // interval is uniquely equal to #E(F_p).
    let two_sqrt = 2 * isqrt_u64(curve.p) + 1;
    let lo = (curve.p + 1).saturating_sub(two_sqrt);
    let hi = curve.p + 1 + two_sqrt;
    if cand < lo || cand > hi {
        return None;
    }
    if curve.scalar_mul(pt, cand) != PointFp::Infinity {
        return None;
    }
    // Cross-check a second independent point
    let pt2 = curve.random_point(rng);
    if curve.scalar_mul(pt2, cand) != PointFp::Infinity {
        return None;
    }
    Some(cand)
}

#[derive(Clone, Debug)]
pub struct CertifiedCurve {
    pub bits: u32,
    pub curve: CurveFp,
    pub d: u64,
    pub twist: CurveFp,
    pub n_order: u64,
    pub m_twist_order: u64,
    pub twist_lpf: u64,
    pub g: PointFp,
    pub twist_gen: PointFp,
    pub twist_gen_order: u64,
}

fn sample_prime_of_bits(bits: u32, rng: &mut SplitMix64) -> u64 {
    let lo = 1u64 << (bits - 1);
    let span = 1u64 << (bits - 1);
    loop {
        let cand = (lo + rng.gen_range(span)) | 1;
        if cand > 3 && is_prime_u64(cand) {
            return cand;
        }
    }
}

/// Generate a prime-order curve whose quadratic twist is cyclic and B-smooth.
pub fn generate_smooth_twist_curve(
    bits: u32,
    smooth_bound: u64,
    rng: &mut SplitMix64,
) -> CertifiedCurve {
    loop {
        let p = sample_prime_of_bits(bits, rng);
        let d = smallest_qnr(p);
        let a = 1 + rng.gen_range(p - 1);
        for _ in 0..128 {
            let b = 1 + rng.gen_range(p - 1);
            let curve = CurveFp { p, a, b };
            if !curve.discriminant_nonzero() {
                continue;
            }
            let Some(n_order) = prime_curve_order(&curve, rng) else {
                continue;
            };
            let m_twist = 2 * (p + 1) - n_order;
            let lpf = max_prime_factor(m_twist);
            if lpf > smooth_bound {
                continue;
            }
            let twist = curve.twist(d);
            // Find a twist generator of full order M (cyclic twist)
            let mut found_gen = None;
            for _ in 0..24 {
                let t = twist.random_point(rng);
                if twist.scalar_mul(t, m_twist) != PointFp::Infinity {
                    continue;
                }
                let ord_t = exact_point_order(&twist, t, m_twist);
                if ord_t == m_twist {
                    found_gen = Some((t, ord_t));
                    break;
                }
            }
            if let Some((twist_gen, twist_gen_order)) = found_gen {
                let g = curve.random_point(rng);
                assert_eq!(curve.scalar_mul(g, n_order), PointFp::Infinity);
                return CertifiedCurve {
                    bits,
                    curve,
                    d,
                    twist,
                    n_order,
                    m_twist_order: m_twist,
                    twist_lpf: lpf,
                    g,
                    twist_gen,
                    twist_gen_order,
                };
            }
        }
    }
}

/// Generate a twist-secure curve where BOTH #E(F_p) and #E^d(F_p) are strictly prime.
pub fn generate_twist_prime_curve(bits: u32, rng: &mut SplitMix64) -> CertifiedCurve {
    loop {
        let p = sample_prime_of_bits(bits, rng);
        let d = smallest_qnr(p);
        let a = 1 + rng.gen_range(p - 1);
        for _ in 0..128 {
            let b = 1 + rng.gen_range(p - 1);
            let curve = CurveFp { p, a, b };
            if !curve.discriminant_nonzero() {
                continue;
            }
            let Some(n_order) = prime_curve_order(&curve, rng) else {
                continue;
            };
            let m_twist = 2 * (p + 1) - n_order;
            if !is_prime_u64(m_twist) {
                continue;
            }
            let twist = curve.twist(d);
            let twist_gen = twist.random_point(rng);
            assert_eq!(twist.scalar_mul(twist_gen, m_twist), PointFp::Infinity);
            let g = curve.random_point(rng);
            assert_eq!(curve.scalar_mul(g, n_order), PointFp::Infinity);
            return CertifiedCurve {
                bits,
                curve,
                d,
                twist,
                n_order,
                m_twist_order: m_twist,
                twist_lpf: m_twist,
                g,
                twist_gen,
                twist_gen_order: m_twist,
            };
        }
    }
}

// ---------------------------------------------------------------------------
// Live W = 16 Brent Pollard Rho on E(F_p) and T_2 = psi(E(F_p)) \subset E^d(F_{p^2})
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub recovered_k: u64,
    pub verified: bool,
    pub group_ops: u64,
    pub fp_muls: u64,
    pub fp_invs: u64,
    pub restarts: u64,
    pub wall_ns: u64,
    pub s_norm: f64,
}

pub fn pollard_rho_fp(
    curve: &CurveFp,
    n: u64,
    g: PointFp,
    q: PointFp,
    seed: u64,
) -> RhoResult {
    let t0 = Instant::now();
    let mut rng = SplitMix64::new(seed);
    let mut group_ops = 0u64;
    let mut fp_muls = 0u64;
    let mut fp_invs = 0u64;
    let mut restarts = 0u64;

    const W: usize = 16;
    let mut step_pts = [PointFp::Infinity; W];
    let mut step_u = [0u64; W];
    let mut step_v = [0u64; W];
    for j in 0..W {
        let u = 1 + rng.gen_range(n - 1);
        let v = 1 + rng.gen_range(n - 1);
        step_u[j] = u;
        step_v[j] = v;
        step_pts[j] = curve.add(curve.scalar_mul(g, u), curve.scalar_mul(q, v));
    }

    let step = |pt: PointFp,
                a: u64,
                b: u64,
                g_ops: &mut u64,
                muls: &mut u64,
                invs: &mut u64|
     -> (PointFp, u64, u64) {
        let idx = match pt {
            PointFp::Infinity => 0,
            PointFp::Affine(x, _) => (x as usize) & (W - 1),
        };
        *g_ops += 1;
        let next_pt = curve.add_counted(pt, step_pts[idx], muls, invs);
        let next_a = add_mod(a, step_u[idx], n);
        let next_b = add_mod(b, step_v[idx], n);
        (next_pt, next_a, next_b)
    };

    loop {
        let a0 = 1 + rng.gen_range(n - 1);
        let b0 = 1 + rng.gen_range(n - 1);
        let p0 = curve.add(curve.scalar_mul(g, a0), curve.scalar_mul(q, b0));

        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tort = (p0, a0, b0);
        let mut hare = step(p0, a0, b0, &mut group_ops, &mut fp_muls, &mut fp_invs);

        while hare.0 != tort.0 {
            if lam == power {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step(hare.0, hare.1, hare.2, &mut group_ops, &mut fp_muls, &mut fp_invs);
            lam += 1;
        }

        let db = sub_mod(tort.2, hare.2, n);
        if db == 0 {
            restarts += 1;
            continue;
        }
        let da = sub_mod(hare.1, tort.1, n);
        let inv_db = inv_mod(db, n).expect("N is prime and db != 0");
        let k_rec = mul_mod(da, inv_db, n);
        let verified = curve.scalar_mul(g, k_rec) == q;
        let wall_ns = t0.elapsed().as_nanos() as u64;
        let s_norm = (group_ops as f64) / (n as f64).sqrt();
        return RhoResult {
            recovered_k: k_rec,
            verified,
            group_ops,
            fp_muls,
            fp_invs,
            restarts,
            wall_ns,
            s_norm,
        };
    }
}

pub fn pollard_rho_fp2_trace_zero(
    curve_fp: &CurveFp,
    d: u64,
    n: u64,
    g_fp: PointFp,
    q_fp: PointFp,
    seed: u64,
) -> RhoResult {
    let t0 = Instant::now();
    let twist_fp = curve_fp.twist(d);
    let twist_fp2 = CurveFp2::from_curve_fp(twist_fp, d);
    let g2 = psi_iso(g_fp, curve_fp.p, d);
    let q2 = psi_iso(q_fp, curve_fp.p, d);

    let mut rng = SplitMix64::new(seed);
    let mut group_ops = 0u64;
    let mut fp_muls = 0u64;
    let mut fp_invs = 0u64;
    let mut restarts = 0u64;

    const W: usize = 16;
    let mut step_pts = [PointFp2::Infinity; W];
    let mut step_u = [0u64; W];
    let mut step_v = [0u64; W];
    for j in 0..W {
        let u = 1 + rng.gen_range(n - 1);
        let v = 1 + rng.gen_range(n - 1);
        step_u[j] = u;
        step_v[j] = v;
        step_pts[j] = twist_fp2.add(twist_fp2.scalar_mul(g2, u), twist_fp2.scalar_mul(q2, v));
    }

    let step = |pt: PointFp2,
                a: u64,
                b: u64,
                g_ops: &mut u64,
                muls: &mut u64,
                invs: &mut u64|
     -> (PointFp2, u64, u64) {
        let idx = match pt {
            PointFp2::Infinity => 0,
            PointFp2::Affine(x, _) => (x.c0 as usize) & (W - 1),
        };
        *g_ops += 1;
        let next_pt = twist_fp2.add_counted(pt, step_pts[idx], muls, invs);
        let next_a = add_mod(a, step_u[idx], n);
        let next_b = add_mod(b, step_v[idx], n);
        (next_pt, next_a, next_b)
    };

    loop {
        let a0 = 1 + rng.gen_range(n - 1);
        let b0 = 1 + rng.gen_range(n - 1);
        let p0 = twist_fp2.add(twist_fp2.scalar_mul(g2, a0), twist_fp2.scalar_mul(q2, b0));

        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tort = (p0, a0, b0);
        let mut hare = step(p0, a0, b0, &mut group_ops, &mut fp_muls, &mut fp_invs);

        while hare.0 != tort.0 {
            if lam == power {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step(hare.0, hare.1, hare.2, &mut group_ops, &mut fp_muls, &mut fp_invs);
            lam += 1;
        }

        let db = sub_mod(tort.2, hare.2, n);
        if db == 0 {
            restarts += 1;
            continue;
        }
        let da = sub_mod(hare.1, tort.1, n);
        let inv_db = inv_mod(db, n).expect("N is prime and db != 0");
        let k_rec = mul_mod(da, inv_db, n);
        let verified =
            twist_fp2.scalar_mul(g2, k_rec) == q2 && curve_fp.scalar_mul(g_fp, k_rec) == q_fp;
        let wall_ns = t0.elapsed().as_nanos() as u64;
        let s_norm = (group_ops as f64) / (n as f64).sqrt();
        return RhoResult {
            recovered_k: k_rec,
            verified,
            group_ops,
            fp_muls,
            fp_invs,
            restarts,
            wall_ns,
            s_norm,
        };
    }
}

// ---------------------------------------------------------------------------
// Small-order BSGS (exact & x-only) for active Pohlig-Hellman / CRT attacks
// ---------------------------------------------------------------------------

/// Solve `[r]P = Q` on `curve` given `ord(P) = order` (returns `(r, ops)`).
fn bsgs_small_full(curve: &CurveFp, base: PointFp, target: PointFp, order: u64) -> (u64, u64) {
    let m = isqrt_u64(order) + 1;
    let mut ops = 0u64;
    let mut table: HashMap<PointFp, u64> = HashMap::with_capacity((m + 1) as usize);
    let mut cur = PointFp::Infinity;
    for j in 0..m {
        table.insert(cur, j);
        cur = curve.add(cur, base);
        ops += 1;
    }
    let giant = curve.neg(cur); // -[m]base
    let mut gamma = target;
    for i in 0..=m {
        if let Some(&j) = table.get(&gamma) {
            let r = i * m + j;
            if r < order {
                return (r, ops);
            }
        }
        gamma = curve.add(gamma, giant);
        ops += 1;
    }
    panic!("bsgs_small_full failed for order {order}");
}

/// Pohlig-Hellman for prime power q^e on full affine curve (used in Control 1B).
fn pohlig_hellman_prime_power_full(
    curve: &CurveFp,
    base: PointFp,
    target: PointFp,
    q: u64,
    e: u32,
) -> (u64, u64) {
    let mut total_ops = 0u64;
    let qe = q.pow(e);
    let base_q = curve.scalar_mul(base, qe / q);
    let mut x = 0u64;
    let mut q_pow = 1u64;
    for i in 0..e {
        let shift = curve.neg(curve.scalar_mul(base, x));
        let rem = curve.add(target, shift);
        let h = curve.scalar_mul(rem, qe / (q_pow * q));
        let (digit, ops) = bsgs_small_full(curve, base_q, h, q);
        total_ops += ops + 2;
        x += digit * q_pow;
        q_pow *= q;
        let _ = i;
    }
    (x, total_ops)
}

/// Pohlig-Hellman up to +-1 sign on prime power q^e from x-only oracle (Control 1A).
/// Uses a single x-only oracle query on `base` (order q^e), lifts to affine point on twist,
/// and solves full Pohlig-Hellman locally (which gives +k or -k mod q^e!).
fn pohlig_hellman_prime_power_from_x_only(
    twist: &CurveFp,
    d: u64,
    base: PointFp,
    oracle_x_unscaled: Option<u64>,
    q: u64,
    e: u32,
) -> (u64, u64) {
    let Some(ox) = oracle_x_unscaled else {
        return (0, 1);
    };
    let target_x_twist = mul_mod(ox, d, twist.p);
    let y = sqrt_mod(twist.rhs(target_x_twist), twist.p).expect("oracle x must lie on twist");
    let target_pt = PointFp::Affine(target_x_twist, y);
    // Note: choosing +y vs -y on target_pt flips the discrete log from +k to -k mod q^e!
    // So full Pohlig-Hellman on target_pt returns r in {+k mod q^e, -k mod q^e} in O(e * sqrt(q))!
    pohlig_hellman_prime_power_full(twist, base, target_pt, q, e)
}

// ---------------------------------------------------------------------------
// Panel 1A: Live Smooth-Twist x-Only Oracle Attack
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct ActiveAttackResult {
    pub recovered_k: u64,
    pub verified: bool,
    pub oracle_queries: u64,
    pub attacker_ops: u64,
    pub crt_modulus: u128,
    pub wall_ns: u64,
}

pub fn active_smooth_twist_x_only_attack(
    cc: &CertifiedCurve,
    secret_k: u64,
    q_pub: PointFp,
) -> ActiveAttackResult {
    let t0 = Instant::now();
    let p = cc.curve.p;
    let a = cc.curve.a;
    let b = cc.curve.b;
    let d = cc.d;
    let d_inv = inv_mod(d, p).unwrap();
    let m_twist = cc.m_twist_order;
    let factors = factor_u64(m_twist);

    let mut oracle_queries = 0u64;
    let mut attacker_ops = 0u64;

    // Step 1: Query x-only oracle on each prime-power generator P_i of order q_i^{e_i}
    let mut comps: Vec<(u64, PointFp, u64)> = Vec::new(); // (q^e, P_i on twist, r_i up to +-1)
    for &(q, e) in &factors {
        let qe = q.pow(e);
        let p_i = cc.twist.scalar_mul(cc.twist_gen, m_twist / qe);
        let PointFp::Affine(x_twist, _) = p_i else {
            panic!("prime power generator cannot be infinity");
        };
        let x_unscaled = mul_mod(x_twist, d_inv, p);
        let resp = x_only_scalar_mul(p, a, b, x_unscaled, secret_k);
        oracle_queries += 1;
        let (r_i, ops) = pohlig_hellman_prime_power_from_x_only(&cc.twist, d, p_i, resp, q, e);
        attacker_ops += ops;
        comps.push((qe, p_i, r_i));
    }

    // Step 2: Resolve relative +-1 signs via O(r) pairwise sum queries on anchor P_a + P_i
    let anchor_idx = comps
        .iter()
        .position(|&(qe, _, r)| (2 * r) % qe != 0);

    let mut signed_res: Vec<(u64, u64)> = Vec::with_capacity(comps.len());
    if let Some(a_idx) = anchor_idx {
        let (qa, pa, ra) = comps[a_idx];
        for (idx, &(qi, pi, ri)) in comps.iter().enumerate() {
            if idx == a_idx || (2 * ri) % qi == 0 {
                signed_res.push((ri, qi));
            } else {
                let sum_pt = cc.twist.add(pa, pi);
                attacker_ops += 1;
                let PointFp::Affine(xs_twist, _) = sum_pt else {
                    panic!("coprime prime-power points cannot sum to infinity");
                };
                let xs_unscaled = mul_mod(xs_twist, d_inv, p);
                let resp = x_only_scalar_mul(p, a, b, xs_unscaled, secret_k);
                oracle_queries += 1;

                // Candidate +ri: [ra]P_a + [ri]P_i
                let cand_plus = cc
                    .twist
                    .add(cc.twist.scalar_mul(pa, ra), cc.twist.scalar_mul(pi, ri));
                let cand_minus = cc.twist.add(
                    cc.twist.scalar_mul(pa, ra),
                    cc.twist.scalar_mul(pi, (qi - ri) % qi),
                );
                attacker_ops += 4;
                let x_plus = match cand_plus {
                    PointFp::Infinity => None,
                    PointFp::Affine(x, _) => Some(mul_mod(x, d_inv, p)),
                };
                let x_minus = match cand_minus {
                    PointFp::Infinity => None,
                    PointFp::Affine(x, _) => Some(mul_mod(x, d_inv, p)),
                };
                if resp == x_plus {
                    signed_res.push((ri, qi));
                } else if resp == x_minus {
                    signed_res.push(((qi - ri) % qi, qi));
                } else {
                    panic!("pairwise sign alignment mismatch (qa={qa}, qi={qi})");
                }
            }
        }
    } else {
        for &(qi, _, ri) in &comps {
            signed_res.push((ri, qi));
        }
    }

    // Step 3: Lift via CRT modulo M = #E^d(F_p)
    let mut r_crt = 0u128;
    let mut m_crt = 1u128;
    for &(ri, qi) in &signed_res {
        let (nr, nm) = crt_pair_u128(r_crt, m_crt, ri, qi);
        r_crt = nr;
        m_crt = nm;
    }

    // Step 4: Check global sign (+r_crt, -r_crt) and small shifts + j*M < N against [k]G == Q
    let base_cands = [r_crt, (m_crt - r_crt) % m_crt];
    let mut recovered_k = 0u64;
    let mut verified = false;
    'outer: for &base_r in &base_cands {
        let mut cand = base_r;
        while cand < cc.n_order as u128 {
            attacker_ops += 1;
            if cc.curve.scalar_mul(cc.g, cand as u64) == q_pub {
                recovered_k = cand as u64;
                verified = true;
                break 'outer;
            }
            cand += m_crt;
        }
    }

    let wall_ns = t0.elapsed().as_nanos() as u64;
    ActiveAttackResult {
        recovered_k,
        verified,
        oracle_queries,
        attacker_ops,
        crt_modulus: m_crt,
        wall_ns,
    }
}

// ---------------------------------------------------------------------------
// Panel 1B: Live Invalid-Curve B'-Variation Attack on Twist-Prime Curves
// ---------------------------------------------------------------------------

pub fn active_invalid_curve_attack(
    cc: &CertifiedCurve,
    secret_k: u64,
    q_pub: PointFp,
    small_prime_bound: u64,
    seed: u64,
) -> ActiveAttackResult {
    let t0 = Instant::now();
    let p = cc.curve.p;
    let a = cc.curve.a;
    let b_true = cc.curve.b;
    let mut rng = SplitMix64::new(seed);

    let mut oracle_queries = 0u64;
    let mut attacker_ops = 0u64;
    let mut r_crt = 0u128;
    let mut m_crt = 1u128;
    let mut used_primes: Vec<u64> = Vec::new();

    let mut b_prime = 1u64;
    while m_crt <= cc.n_order as u128 {
        if b_prime == b_true {
            b_prime += 1;
            continue;
        }
        let inv_curve = CurveFp { p, a, b: b_prime };
        b_prime += 1;
        if !inv_curve.discriminant_nonzero() {
            continue;
        }
        let pt = inv_curve.random_point(&mut rng);
        let Some(mult) = hasse_bsgs_multiple(&inv_curve, pt) else {
            continue;
        };
        let ord = exact_point_order(&inv_curve, pt, mult);
        let facs = factor_u64(ord);
        for (q, e) in facs {
            if q > small_prime_bound || used_primes.contains(&q) {
                continue;
            }
            let qe = q.pow(e);
            let p_q = inv_curve.scalar_mul(pt, ord / qe);
            if p_q == PointFp::Infinity {
                continue;
            }
            // Query unvalidated short-Weierstrass oracle (never reads b!)
            let resp = scalar_mul_fp_unvalidated(p, a, p_q, secret_k);
            oracle_queries += 1;
            let (r_q, ops) = pohlig_hellman_prime_power_full(&inv_curve, p_q, resp, q, e);
            attacker_ops += ops;
            let (nr, nm) = crt_pair_u128(r_crt, m_crt, r_q, qe);
            r_crt = nr;
            m_crt = nm;
            used_primes.push(q);
            if m_crt > cc.n_order as u128 {
                break;
            }
        }
    }

    let recovered_k = r_crt as u64;
    let verified = cc.curve.scalar_mul(cc.g, recovered_k) == q_pub;
    let wall_ns = t0.elapsed().as_nanos() as u64;
    ActiveAttackResult {
        recovered_k,
        verified,
        oracle_queries,
        attacker_ops,
        crt_modulus: m_crt,
        wall_ns,
    }
}

// ---------------------------------------------------------------------------
// Panel 2A: Exact F_{p^2}-Isomorphism & Frobenius Eigenspace Orthogonality
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct Panel2ACurveStats {
    pub bits: u32,
    pub cohort: &'static str,
    pub p: u64,
    pub d: u64,
    pub n_order: u64,
    pub m_twist_order: u64,
    pub twist_lpf: u64,
    pub order_sum_ok: bool,
    pub ext_order_ok: bool,
    pub gcd_one_ok: bool,
    pub points_checked: u64,
    pub psi_on_curve_ok: u64,
    pub psi_inv_ok: u64,
    pub psi_hom_pairs: u64,
    pub psi_hom_ok: u64,
    pub frob_neg_ok: u64,
    pub trace_zero_ok: u64,
    pub order_n_annihilates_ok: u64,
    pub order_m_nonvanishing_ok: u64,
    pub twist_points_checked: u64,
    pub twist_frob_pos_ok: u64,
    pub twist_order_m_ok: u64,
}

pub fn audit_panel2a_curve(
    cc: &CertifiedCurve,
    cohort: &'static str,
    n_points: u64,
    n_pairs: u64,
    seed: u64,
) -> Panel2ACurveStats {
    let p = cc.curve.p;
    let d = cc.d;
    let n = cc.n_order;
    let m = cc.m_twist_order;
    let twist_fp2 = CurveFp2::from_curve_fp(cc.twist, d);
    let mut rng = SplitMix64::new(seed);

    let order_sum_ok = n + m == 2 * (p + 1);
    let gcd_one_ok = gcd_u64(n, m) == 1;
    // Algebraic #E(F_{p^2}) identity: (p+1)^2 - t^2 = (p+1-t)(p+1+t) = N*M
    let t_e: i128 = (p as i128) + 1 - (n as i128);
    let ext_order_formula: i128 = (p as i128) * (p as i128) + 1 - (t_e * t_e - 2 * (p as i128));
    let ext_order_prod: u128 = (n as u128) * (m as u128);
    let mut ext_order_ok = ext_order_formula == ext_order_prod as i128;

    let mut psi_on_curve_ok = 0u64;
    let mut psi_inv_ok = 0u64;
    let mut frob_neg_ok = 0u64;
    let mut trace_zero_ok = 0u64;
    let mut order_n_annihilates_ok = 0u64;
    let mut order_m_nonvanishing_ok = 0u64;

    for i in 0..n_points {
        let k = 1 + rng.gen_range(n - 1);
        let pt = cc.curve.scalar_mul(cc.g, k);
        let q = psi_iso(pt, p, d);
        if twist_fp2.on_curve(q) {
            psi_on_curve_ok += 1;
        }
        if psi_iso_inv(q, p, d) == Some(pt) {
            psi_inv_ok += 1;
        }
        let fq = twist_fp2.frob_pow(q);
        if fq == twist_fp2.neg(q) {
            frob_neg_ok += 1;
        }
        if twist_fp2.add(q, fq) == PointFp2::Infinity {
            trace_zero_ok += 1;
        }
        if twist_fp2.scalar_mul(q, n) == PointFp2::Infinity {
            order_n_annihilates_ok += 1;
        }
        if twist_fp2.scalar_mul(q, m) != PointFp2::Infinity {
            order_m_nonvanishing_ok += 1;
        }
        if i < 4 {
            // Also verify mixed point psi(P) + T in E^d(F_{p^2}) has order dividing N*M
            let t_pt = cc.twist.random_point(&mut rng);
            let t_fp2 = match t_pt {
                PointFp::Infinity => PointFp2::Infinity,
                PointFp::Affine(x, y) => PointFp2::Affine(Fp2::from_fp(x), Fp2::from_fp(y)),
            };
            let mix = twist_fp2.add(q, t_fp2);
            if twist_fp2.scalar_mul_u128(mix, ext_order_prod) != PointFp2::Infinity {
                ext_order_ok = false;
            }
        }
    }

    let mut psi_hom_ok = 0u64;
    for _ in 0..n_pairs {
        let k1 = 1 + rng.gen_range(n - 1);
        let k2 = 1 + rng.gen_range(n - 1);
        let p1 = cc.curve.scalar_mul(cc.g, k1);
        let p2 = cc.curve.scalar_mul(cc.g, k2);
        let lhs = psi_iso(cc.curve.add(p1, p2), p, d);
        let rhs = twist_fp2.add(psi_iso(p1, p, d), psi_iso(p2, p, d));
        if lhs == rhs {
            psi_hom_ok += 1;
        }
    }

    let mut twist_frob_pos_ok = 0u64;
    let mut twist_order_m_ok = 0u64;
    for _ in 0..n_points {
        let t_pt = cc.twist.random_point(&mut rng);
        let t_fp2 = match t_pt {
            PointFp::Infinity => PointFp2::Infinity,
            PointFp::Affine(x, y) => PointFp2::Affine(Fp2::from_fp(x), Fp2::from_fp(y)),
        };
        if twist_fp2.frob_pow(t_fp2) == t_fp2 {
            twist_frob_pos_ok += 1;
        }
        if twist_fp2.scalar_mul(t_fp2, m) == PointFp2::Infinity {
            twist_order_m_ok += 1;
        }
    }

    Panel2ACurveStats {
        bits: cc.bits,
        cohort,
        p,
        d,
        n_order: n,
        m_twist_order: m,
        twist_lpf: cc.twist_lpf,
        order_sum_ok,
        ext_order_ok,
        gcd_one_ok,
        points_checked: n_points,
        psi_on_curve_ok,
        psi_inv_ok,
        psi_hom_pairs: n_pairs,
        psi_hom_ok,
        frob_neg_ok,
        trace_zero_ok,
        order_n_annihilates_ok,
        order_m_nonvanishing_ok,
        twist_points_checked: n_points,
        twist_frob_pos_ok,
        twist_order_m_ok,
    }
}

// ---------------------------------------------------------------------------
// Panel 2B: Semaev S_3 Cross-Twist Root-Splitting & m=2 Relation Parity Audit
// ---------------------------------------------------------------------------

/// Solve S_3(x1, x2, x3) = 0 for x3 in F_p when x1 != x2.
/// Returns Some((r1, r2)) if it splits over F_p, None if irreducible over F_p.
pub fn semaev_s3_roots(curve: &CurveFp, x1: u64, x2: u64) -> Option<(u64, u64)> {
    let p = curve.p;
    if x1 == x2 {
        return None;
    }
    let diff = sub_mod(x1, x2, p);
    let c_a = mul_mod(diff, diff, p); // (x1 - x2)^2
    let x1x2 = mul_mod(x1, x2, p);
    let x1_plus_x2 = add_mod(x1, x2, p);
    // -b_half = (x1 + x2)(x1*x2 + a) + 2*b
    let neg_b_half = add_mod(
        mul_mod(x1_plus_x2, add_mod(x1x2, curve.a, p), p),
        add_mod(curve.b, curve.b, p),
        p,
    );
    // Discriminant/4 = 4 * f(x1) * f(x2)
    let f1 = curve.rhs(x1);
    let f2 = curve.rhs(x2);
    let disc_quarter = mul_mod(4, mul_mod(f1, f2, p), p);
    let sqrt_dq = sqrt_mod(disc_quarter, p)?;
    let inv_ca = inv_mod(c_a, p)?;
    let r1 = mul_mod(add_mod(neg_b_half, sqrt_dq, p), inv_ca, p);
    let r2 = mul_mod(sub_mod(neg_b_half, sqrt_dq, p), inv_ca, p);
    Some((r1, r2))
}

#[derive(Clone, Debug)]
pub struct Panel2BCurveStats {
    pub bits: u32,
    pub cohort: &'static str,
    pub random_pairs: u64,
    pub split_pairs: u64,
    pub irred_pairs: u64,
    pub e_root_pairs: u64,
    pub twist_root_pairs: u64,
    pub galois_parity_exact: u64,
    pub root_legendre_sum: i64,
    pub root_legendre_count: u64,
    pub rel_pairs_probed: u64,
    pub rel_hits: u64,
}

pub fn audit_panel2b_s3_curve(
    cc: &CertifiedCurve,
    cohort: &'static str,
    n_random_pairs: u64,
    n_rel_pairs: u64,
    fb_divisor: u64,
    seed: u64,
) -> Panel2BCurveStats {
    let mut rng = SplitMix64::new(seed);
    let p = cc.curve.p;

    let mut split_pairs = 0u64;
    let mut irred_pairs = 0u64;
    let mut e_root_pairs = 0u64;
    let mut twist_root_pairs = 0u64;
    let mut galois_parity_exact = 0u64;
    let mut root_legendre_sum = 0i64;
    let mut root_legendre_count = 0u64;

    for _ in 0..n_random_pairs {
        let mut x1 = rng.gen_range(p);
        let mut x2 = rng.gen_range(p);
        while x1 == x2 || cc.curve.rhs(x1) == 0 || cc.curve.rhs(x2) == 0 {
            x1 = rng.gen_range(p);
            x2 = rng.gen_range(p);
        }
        let l1 = legendre(cc.curve.rhs(x1), p);
        let l2 = legendre(cc.curve.rhs(x2), p);
        match semaev_s3_roots(&cc.curve, x1, x2) {
            Some((r1, r2)) => {
                split_pairs += 1;
                let lr1 = legendre(cc.curve.rhs(r1), p);
                let lr2 = legendre(cc.curve.rhs(r2), p);
                root_legendre_sum += (lr1 as i64) + (lr2 as i64);
                root_legendre_count += 2;
                if l1 == 1 && l2 == 1 {
                    e_root_pairs += 1;
                    if lr1 == 1 && lr2 == 1 {
                        galois_parity_exact += 1;
                    }
                } else if l1 == -1 && l2 == -1 {
                    twist_root_pairs += 1;
                    if lr1 == -1 && lr2 == -1 {
                        galois_parity_exact += 1;
                    }
                }
            }
            None => {
                irred_pairs += 1;
                if l1 * l2 == -1 {
                    galois_parity_exact += 1;
                }
            }
        }
    }

    // m = 2 Semaev relation density over factor base B = {1..H} with f(x) in QR
    let h_bound = (p / fb_divisor).max(16);
    let mut fb_xs: Vec<u64> = Vec::new();
    for x in 1..=h_bound {
        if legendre(cc.curve.rhs(x), p) == 1 {
            fb_xs.push(x);
        }
    }
    let fb_len = fb_xs.len() as u64;
    let mut rel_hits = 0u64;
    for _ in 0..n_rel_pairs {
        let i1 = rng.gen_range(fb_len) as usize;
        let mut i2 = rng.gen_range(fb_len) as usize;
        while i2 == i1 {
            i2 = rng.gen_range(fb_len) as usize;
        }
        let x1 = fb_xs[i1];
        let x2 = fb_xs[i2];
        if let Some((r1, r2)) = semaev_s3_roots(&cc.curve, x1, x2) {
            if (1..=h_bound).contains(&r1) || (1..=h_bound).contains(&r2) {
                rel_hits += 1;
            }
        }
    }

    Panel2BCurveStats {
        bits: cc.bits,
        cohort,
        random_pairs: n_random_pairs,
        split_pairs,
        irred_pairs,
        e_root_pairs,
        twist_root_pairs,
        galois_parity_exact,
        root_legendre_sum,
        root_legendre_count,
        rel_pairs_probed: n_rel_pairs,
        rel_hits,
    }
}

// ---------------------------------------------------------------------------
// Statistical helpers (OLS log-log slope + 95% CI, Welch Z, two-proportion Z)
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
    pub r2: f64,
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        sxx += (x - mx) * (x - mx);
        sxy += (x - mx) * (y - my);
        syy += (y - my) * (y - my);
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let e = y - (intercept + slope * x);
        sse += e * e;
    }
    let se_slope = if xs.len() > 2 {
        ((sse / (n - 2.0)) / sxx).sqrt()
    } else {
        0.0
    };
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    OlsFit {
        slope,
        intercept,
        ci95_low: slope - 1.96 * se_slope,
        ci95_high: slope + 1.96 * se_slope,
        r2,
    }
}

pub fn two_prop_z(k1: u64, n1: u64, k2: u64, n2: u64) -> f64 {
    let p1 = (k1 as f64) / (n1 as f64);
    let p2 = (k2 as f64) / (n2 as f64);
    let p_pool = ((k1 + k2) as f64) / ((n1 + n2) as f64);
    let se = (p_pool * (1.0 - p_pool) * (1.0 / (n1 as f64) + 1.0 / (n2 as f64))).sqrt();
    if se == 0.0 {
        0.0
    } else {
        (p1 - p2) / se
    }
}

pub fn welch_z(xs: &[f64], ys: &[f64]) -> f64 {
    let n1 = xs.len() as f64;
    let n2 = ys.len() as f64;
    let m1 = xs.iter().sum::<f64>() / n1;
    let m2 = ys.iter().sum::<f64>() / n2;
    let v1 = xs.iter().map(|&x| (x - m1) * (x - m1)).sum::<f64>() / (n1 - 1.0).max(1.0);
    let v2 = ys.iter().map(|&y| (y - m2) * (y - m2)).sum::<f64>() / (n2 - 1.0).max(1.0);
    let se = (v1 / n1 + v2 / n2).sqrt();
    if se == 0.0 {
        0.0
    } else {
        (m1 - m2) / se
    }
}

// ---------------------------------------------------------------------------
// Unit tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_x_only_ladder_matches_curve_and_twist() {
        let mut rng = SplitMix64::new(42);
        let cc = generate_smooth_twist_curve(14, 128, &mut rng);
        let p = cc.curve.p;
        let a = cc.curve.a;
        let b = cc.curve.b;
        let d_inv = inv_mod(cc.d, p).unwrap();

        // Check on E(F_p)
        let PointFp::Affine(gx, _) = cc.g else {
            panic!()
        };
        for k in 0u64..120 {
            let full = cc.curve.scalar_mul(cc.g, k);
            let expected = match full {
                PointFp::Infinity => None,
                PointFp::Affine(x, _) => Some(x),
            };
            assert_eq!(x_only_scalar_mul(p, a, b, gx, k), expected);
        }

        // Check on quadratic twist E^d_1: d*Y^2 = x^3 + a*x + b
        let PointFp::Affine(tx_twist, _) = cc.twist_gen else {
            panic!()
        };
        let tx_unscaled = mul_mod(tx_twist, d_inv, p);
        for k in 0u64..120 {
            let full_t = cc.twist.scalar_mul(cc.twist_gen, k);
            let expected = match full_t {
                PointFp::Infinity => None,
                PointFp::Affine(x_tw, _) => Some(mul_mod(x_tw, d_inv, p)),
            };
            assert_eq!(x_only_scalar_mul(p, a, b, tx_unscaled, k), expected);
        }
    }

    #[test]
    fn test_fp2_frobenius_and_psi_orthogonality() {
        let mut rng = SplitMix64::new(1337);
        let cc = generate_smooth_twist_curve(14, 128, &mut rng);
        let stats = audit_panel2a_curve(&cc, "smooth_twist", 64, 64, 999);
        assert!(stats.order_sum_ok);
        assert!(stats.ext_order_ok);
        assert!(stats.gcd_one_ok);
        assert_eq!(stats.psi_on_curve_ok, 64);
        assert_eq!(stats.psi_inv_ok, 64);
        assert_eq!(stats.psi_hom_ok, 64);
        assert_eq!(stats.frob_neg_ok, 64);
        assert_eq!(stats.trace_zero_ok, 64);
        assert_eq!(stats.order_n_annihilates_ok, 64);
        assert_eq!(stats.order_m_nonvanishing_ok, 64);
        assert_eq!(stats.twist_frob_pos_ok, 64);
        assert_eq!(stats.twist_order_m_ok, 64);
    }

    #[test]
    fn test_active_controls_1a_and_1b() {
        let mut rng = SplitMix64::new(777);
        let cc_s = generate_smooth_twist_curve(16, 256, &mut rng);
        let k1 = 12345 % (cc_s.n_order - 2) + 2;
        let q1 = cc_s.curve.scalar_mul(cc_s.g, k1);
        let res1 = active_smooth_twist_x_only_attack(&cc_s, k1, q1);
        assert!(res1.verified);
        assert_eq!(res1.recovered_k, k1);

        let cc_p = generate_twist_prime_curve(16, &mut rng);
        let k2 = 23456 % (cc_p.n_order - 2) + 2;
        let q2 = cc_p.curve.scalar_mul(cc_p.g, k2);
        let res2 = active_invalid_curve_attack(&cc_p, k2, q2, 256, 888);
        assert!(res2.verified);
        assert_eq!(res2.recovered_k, k2);
    }

    #[test]
    fn test_rho_fp_and_fp2_trace_zero() {
        let mut rng = SplitMix64::new(2026);
        let cc = generate_smooth_twist_curve(14, 128, &mut rng);
        let k = 1 + rng.gen_range(cc.n_order - 2);
        let q = cc.curve.scalar_mul(cc.g, k);
        let r1 = pollard_rho_fp(&cc.curve, cc.n_order, cc.g, q, 101);
        assert!(r1.verified);
        assert_eq!(r1.recovered_k, k);

        let r2 = pollard_rho_fp2_trace_zero(&cc.curve, cc.d, cc.n_order, cc.g, q, 102);
        assert!(r2.verified);
        assert_eq!(r2.recovered_k, k);
        // Check >= 3x F_p-mul overhead per group op
        let muls_per_op_fp = r1.fp_muls as f64 / r1.group_ops as f64;
        let muls_per_op_fp2 = r2.fp_muls as f64 / r2.group_ops as f64;
        assert!(muls_per_op_fp2 / muls_per_op_fp >= 3.0);
    }

    #[test]
    fn test_s3_galois_parity() {
        let mut rng = SplitMix64::new(555);
        let cc = generate_smooth_twist_curve(14, 128, &mut rng);
        let st = audit_panel2b_s3_curve(&cc, "smooth_twist", 256, 256, 16, 444);
        assert_eq!(st.galois_parity_exact, 256);
    }
}
