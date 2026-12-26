#![forbid(unsafe_code)]

//! Wave 93D: Higher power-residue characters (chi_2, chi_3, chi_4, chi_5, chi_7),
//! Gauss quartic (Z[i]) & Eisenstein cubic (Z[omega]) reciprocity,
//! Tate-Lichtenbaum 2-/3-/5-descent on cofactor-divisible E(F_p),
//! and prime-order E(F_p) character-vanishing & r-divisibility wall.

use std::collections::{HashMap, HashSet};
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

    pub fn gen_range(&mut self, lo: u64, hi_excl: u64) -> u64 {
        debug_assert!(lo < hi_excl);
        let span = hi_excl - lo;
        lo + (self.next_u64() % span)
    }
}

// ---------------------------------------------------------------------------
// Exact Modular Arithmetic (u64 with u128 intermediates)
// ---------------------------------------------------------------------------

#[inline]
pub fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    ((u128::from(a) + u128::from(b)) % u128::from(m)) as u64
}

#[inline]
pub fn sub_mod(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        (a - b) % m
    } else {
        m - ((b - a) % m)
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
    let mut acc: u64 = 1;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mul_mod(acc, base, m);
        }
        exp >>= 1;
        if exp > 0 {
            base = mul_mod(base, base, m);
        }
    }
    acc
}

pub fn pow_mod_counted(mut base: u64, mut exp: u64, m: u64, ops: &mut u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut acc: u64 = 1;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mul_mod(acc, base, m);
            *ops += 1;
        }
        exp >>= 1;
        if exp > 0 {
            base = mul_mod(base, base, m);
            *ops += 1;
        }
    }
    acc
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
    if m <= 1 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = i128::from(m);
    let mut new_r: i128 = i128::from(a % m);
    while new_r != 0 {
        let q = r / new_r;
        let next_t = t - q * new_t;
        t = new_t;
        new_t = next_t;
        let next_r = r - q * new_r;
        r = new_r;
        new_r = next_r;
    }
    if r != 1 {
        return None;
    }
    if t < 0 {
        t += i128::from(m);
    }
    Some(t as u64)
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
    while (d & 1) == 0 {
        d >>= 1;
        s += 1;
    }
    for &a in &[2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        if a.is_multiple_of(n) {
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

pub fn distinct_prime_factors(mut n: u64) -> Vec<u64> {
    let mut factors = Vec::new();
    if n.is_multiple_of(2) {
        factors.push(2);
        while n.is_multiple_of(2) {
            n /= 2;
        }
    }
    let mut d = 3u64;
    while d.saturating_mul(d) <= n {
        if n.is_multiple_of(d) {
            factors.push(d);
            while n.is_multiple_of(d) {
                n /= d;
            }
        }
        d += 2;
    }
    if n > 1 {
        factors.push(n);
    }
    factors
}

pub fn is_primitive_root(g: u64, p: u64, pm1_factors: &[u64]) -> bool {
    if g <= 1 || g >= p {
        return false;
    }
    for &q in pm1_factors {
        if pow_mod(g, (p - 1) / q, p) == 1 {
            return false;
        }
    }
    true
}

pub fn find_primitive_root(p: u64) -> u64 {
    let factors = distinct_prime_factors(p - 1);
    for g in 2..p {
        if is_primitive_root(g, p, &factors) {
            return g;
        }
    }
    unreachable!("prime field always has a primitive root")
}

/// Tonelli-Shanks square root modulo odd prime p.
pub fn sqrt_mod_p(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(a);
    }
    if pow_mod(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(a, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while pow_mod(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(a, q, p);
    let mut r = pow_mod(a, q.div_ceil(2), p);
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

pub fn crt_pair(r1: u64, m1: u64, r2: u64, m2: u64) -> (u64, u64) {
    let inv = inv_mod(m1 % m2, m2).expect("coprime CRT moduli");
    let diff = sub_mod(r2 % m2, r1 % m2, m2);
    let k = mul_mod(diff, inv, m2);
    (r1 + m1 * k, m1 * m2)
}

pub fn crt_mod_420(r4: u64, r3: u64, r5: u64, r7: u64) -> u64 {
    let (r12, m12) = crt_pair(r4, 4, r3, 3);
    let (r60, m60) = crt_pair(r12, m12, r5, 5);
    let (r420, _) = crt_pair(r60, m60, r7, 7);
    r420
}

// ---------------------------------------------------------------------------
// Power-Residue Character chi_r(x) = x^{(p-1)/r} mod p
// ---------------------------------------------------------------------------

pub fn chi_r(x: u64, r: u64, p: u64, ops: &mut u64) -> u64 {
    debug_assert_eq!((p - 1) % r, 0);
    pow_mod_counted(x, (p - 1) / r, p, ops)
}

/// Recover e in [0, r-1] such that base_zeta^e == val (mod p).
pub fn dlog_mu_r(base_zeta: u64, val: u64, r: u64, p: u64, ops: &mut u64) -> Option<u64> {
    let mut cur = 1u64;
    for e in 0..r {
        if cur == val {
            return Some(e);
        }
        cur = mul_mod(cur, base_zeta, p);
        *ops += 1;
    }
    None
}

// ---------------------------------------------------------------------------
// Gauss Quartic Reciprocity in Z[i] & Eisenstein Cubic Reciprocity in Z[omega]
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct GaussInt {
    pub a: i64,
    pub b: i64,
}

impl GaussInt {
    pub fn norm(self) -> u64 {
        (i128::from(self.a) * i128::from(self.a) + i128::from(self.b) * i128::from(self.b)) as u64
    }

    pub fn mul_g(self, rhs: Self) -> Self {
        Self {
            a: self.a * rhs.a - self.b * rhs.b,
            b: self.a * rhs.b + self.b * rhs.a,
        }
    }

    /// Primary odd Gaussian integer: pi === 1 (mod (1+i)^3) <=> b even and a + b === 1 (mod 4).
    pub fn is_primary(self) -> bool {
        self.b.rem_euclid(2) == 0 && (self.a + self.b).rem_euclid(4) == 1
    }
}

/// Cornacchia's algorithm for x^2 + d*y^2 = m (m prime or 4*prime).
fn cornacchia(d: u64, m: u64, r0: u64) -> Option<(u64, u64)> {
    let mut r_prev = m;
    let mut r_cur = r0;
    let limit = (m as f64).sqrt() as u64;
    while r_cur > limit {
        let next = r_prev % r_cur;
        r_prev = r_cur;
        r_cur = next;
    }
    let rem = m.checked_sub(r_cur.checked_mul(r_cur)?)?;
    if !rem.is_multiple_of(d) {
        return None;
    }
    let y2 = rem / d;
    let y = (y2 as f64).sqrt().round() as u64;
    if y.checked_mul(y)? == y2 {
        Some((r_cur, y))
    } else {
        None
    }
}

/// Generate `count` distinct odd primary Gaussian primes pi = a + b*i with prime norm p === 1 (mod 4).
pub fn generate_primary_gaussian_primes(count: usize, start_p: u64) -> Vec<GaussInt> {
    let mut out = Vec::with_capacity(count);
    let mut p = start_p + ((4 + 1 - (start_p % 4)) % 4);
    while out.len() < count {
        if is_prime_u64(p) {
            if let Some(root) = sqrt_mod_p(p - 1, p) {
                let r0 = root.max(p - root);
                if let Some((u, v)) = cornacchia(1, p, r0) {
                    let cand_raw = if v.is_multiple_of(2) {
                        GaussInt {
                            a: u as i64,
                            b: v as i64,
                        }
                    } else {
                        GaussInt {
                            a: v as i64,
                            b: u as i64,
                        }
                    };
                    let units = [
                        GaussInt { a: 1, b: 0 },
                        GaussInt { a: -1, b: 0 },
                        GaussInt { a: 0, b: 1 },
                        GaussInt { a: 0, b: -1 },
                    ];
                    if let Some(prim) = units
                        .iter()
                        .map(|&u_g| cand_raw.mul_g(u_g))
                        .find(|g| g.is_primary())
                    {
                        debug_assert_eq!(prim.norm(), p);
                        out.push(prim);
                    }
                }
            }
        }
        p += 4;
    }
    out
}

/// Quartic residue symbol (alpha / pi)_4 returned as e in {0, 1, 2, 3} representing i^e.
pub fn quartic_residue_symbol(alpha: GaussInt, pi: GaussInt) -> u8 {
    let p = pi.norm();
    debug_assert!(p % 4 == 1);
    let a_mod = pi.a.rem_euclid(p as i64) as u64;
    let b_mod = pi.b.rem_euclid(p as i64) as u64;
    // a + b*i === 0 (mod pi) => i === -a * b^{-1} (mod p)
    let b_inv = inv_mod(b_mod, p).expect("b invertible mod p");
    let i_p = mul_mod(sub_mod(0, a_mod, p), b_inv, p);
    debug_assert_eq!(mul_mod(i_p, i_p, p), p - 1);

    let c_mod = alpha.a.rem_euclid(p as i64) as u64;
    let d_mod = alpha.b.rem_euclid(p as i64) as u64;
    let val = add_mod(c_mod, mul_mod(d_mod, i_p, p), p);
    let sym = pow_mod(val, (p - 1) / 4, p);
    if sym == 1 {
        0
    } else if sym == i_p {
        1
    } else if sym == p - 1 {
        2
    } else if sym == sub_mod(0, i_p, p) {
        3
    } else {
        panic!("invalid quartic symbol value {sym} mod {p}")
    }
}

pub fn verify_gauss_quartic_reciprocity(pi1: GaussInt, pi2: GaussInt) -> bool {
    let e12 = quartic_residue_symbol(pi1, pi2);
    let e21 = quartic_residue_symbol(pi2, pi1);
    let sign_exp = (((pi1.norm() - 1) / 4) * ((pi2.norm() - 1) / 4)) & 1;
    let rhs = (e21 + 2 * (sign_exp as u8)) % 4;
    e12 == rhs
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct EisenInt {
    pub a: i64,
    pub b: i64,
}

impl EisenInt {
    pub fn norm(self) -> u64 {
        let a = i128::from(self.a);
        let b = i128::from(self.b);
        (a * a - a * b + b * b) as u64
    }

    /// Multiply in Z[omega] where omega^2 = -omega - 1.
    pub fn mul_e(self, rhs: Self) -> Self {
        let ac = self.a * rhs.a;
        let bd = self.b * rhs.b;
        let ad_bc = self.a * rhs.b + self.b * rhs.a;
        Self {
            a: ac - bd,
            b: ad_bc - bd,
        }
    }

    /// Primary Eisenstein prime (Ireland & Rosen Ch. 9): pi === 2 (mod 3), i.e., a === 2 (mod 3), 3 | b.
    pub fn is_primary(self) -> bool {
        self.a.rem_euclid(3) == 2 && self.b.rem_euclid(3) == 0
    }
}

/// Generate `count` distinct primary Eisenstein primes pi = a + b*omega with prime norm p === 1 (mod 3).
pub fn generate_primary_eisenstein_primes(count: usize, start_p: u64) -> Vec<EisenInt> {
    let mut out = Vec::with_capacity(count);
    let mut p = start_p + ((3 + 1 - (start_p % 3)) % 3);
    if p.is_multiple_of(2) {
        p += 3;
    }
    let units = [
        EisenInt { a: 1, b: 0 },
        EisenInt { a: -1, b: 0 },
        EisenInt { a: 0, b: 1 },
        EisenInt { a: 0, b: -1 },
        EisenInt { a: -1, b: -1 },
        EisenInt { a: 1, b: 1 },
    ];
    while out.len() < count {
        if is_prime_u64(p) {
            // Solve x^2 + 3*y^2 = 4*p using square root of -3 mod p.
            if let Some(root) = sqrt_mod_p(p - 3, p) {
                let r_odd = if (root & 1) == 1 { root } else { p - root };
                let r_start = r_odd.max(2 * p - r_odd);
                if let Some((x, y)) = cornacchia(3, 4 * p, r_start) {
                    // (x + y) is even since x^2 + 3 y^2 = 4p => x === y (mod 2)
                    let a = ((x + y) / 2) as i64;
                    let b = y as i64;
                    let raw = EisenInt { a, b };
                    debug_assert_eq!(raw.norm(), p);
                    if let Some(prim) = units
                        .iter()
                        .map(|&u_e| raw.mul_e(u_e))
                        .find(|e| e.is_primary())
                    {
                        debug_assert_eq!(prim.norm(), p);
                        out.push(prim);
                    }
                }
            }
        }
        p += 6;
    }
    out
}

/// Cubic residue symbol (alpha / pi)_3 returned as e in {0, 1, 2} representing omega^e.
pub fn cubic_residue_symbol(alpha: EisenInt, pi: EisenInt) -> u8 {
    let p = pi.norm();
    debug_assert_eq!(p % 3, 1);
    let a_mod = pi.a.rem_euclid(p as i64) as u64;
    let b_mod = pi.b.rem_euclid(p as i64) as u64;
    // a + b*omega === 0 (mod pi) => omega === -a * b^{-1} (mod p)
    let b_inv = inv_mod(b_mod, p).expect("b invertible mod p");
    let w_p = mul_mod(sub_mod(0, a_mod, p), b_inv, p);
    let w2_p = mul_mod(w_p, w_p, p);
    debug_assert_eq!(add_mod(add_mod(w2_p, w_p, p), 1, p), 0);

    let c_mod = alpha.a.rem_euclid(p as i64) as u64;
    let d_mod = alpha.b.rem_euclid(p as i64) as u64;
    let val = add_mod(c_mod, mul_mod(d_mod, w_p, p), p);
    let sym = pow_mod(val, (p - 1) / 3, p);
    if sym == 1 {
        0
    } else if sym == w_p {
        1
    } else if sym == w2_p {
        2
    } else {
        panic!("invalid cubic symbol value {sym} mod {p}")
    }
}

pub fn verify_eisenstein_cubic_reciprocity(pi1: EisenInt, pi2: EisenInt) -> bool {
    cubic_residue_symbol(pi1, pi2) == cubic_residue_symbol(pi2, pi1)
}

// ---------------------------------------------------------------------------
// Elliptic Curve E(F_p): y^2 = x^3 + a*x + b
// ---------------------------------------------------------------------------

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
    pub fn is_smooth(&self) -> bool {
        let a3 = mul_mod(mul_mod(self.a, self.a, self.p), self.a, self.p);
        let b2 = mul_mod(self.b, self.b, self.p);
        let disc = add_mod(mul_mod(4, a3, self.p), mul_mod(27, b2, self.p), self.p);
        disc != 0
    }

    pub fn rhs(&self, x: u64) -> u64 {
        let x2 = mul_mod(x, x, self.p);
        let x3 = mul_mod(x2, x, self.p);
        add_mod(add_mod(x3, mul_mod(self.a, x, self.p), self.p), self.b, self.p)
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => mul_mod(y, y, self.p) == self.rhs(x),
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

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (q, Point::Inf) => q,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    // Double
                    let num = add_mod(mul_mod(3, mul_mod(x1, x1, self.p), self.p), self.a, self.p);
                    let den = mul_mod(2, y1, self.p);
                    let lam = mul_mod(num, inv_mod(den, self.p).expect("nonzero 2y"), self.p);
                    let x3 = sub_mod(mul_mod(lam, lam, self.p), mul_mod(2, x1, self.p), self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    Point::Aff(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, self.p);
                    let den = sub_mod(x2, x1, self.p);
                    let lam = mul_mod(num, inv_mod(den, self.p).expect("distinct x"), self.p);
                    let x3 = sub_mod(
                        sub_mod(mul_mod(lam, lam, self.p), x1, self.p),
                        x2,
                        self.p,
                    );
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    Point::Aff(x3, y3)
                }
            }
        }
    }

    pub fn mul_scalar(&self, mut k: u64, mut base: Point) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base);
            }
        }
        acc
    }

    pub fn tangent_slope(&self, pt: Point) -> Option<u64> {
        match pt {
            Point::Inf => None,
            Point::Aff(x, y) => {
                if y == 0 {
                    return None;
                }
                let num = add_mod(mul_mod(3, mul_mod(x, x, self.p), self.p), self.a, self.p);
                let den = mul_mod(2, y, self.p);
                Some(mul_mod(num, inv_mod(den, self.p)?, self.p))
            }
        }
    }

    /// Evaluate tangent line L_T(Q) = y_Q - y_T - lam_T * (x_Q - x_T) mod p.
    pub fn eval_tangent_line(&self, t: Point, lam_t: u64, q: Point) -> Option<u64> {
        match (t, q) {
            (Point::Aff(xt, yt), Point::Aff(xq, yq)) => {
                let dy = sub_mod(yq, yt, self.p);
                let dx = sub_mod(xq, xt, self.p);
                Some(sub_mod(dy, mul_mod(lam_t, dx, self.p), self.p))
            }
            _ => None,
        }
    }

    /// Exact point count via Hasse-interval BSGS on E and its quadratic twist E^d.
    pub fn count_order(&self, rng: &mut SplitMix64) -> u64 {
        let p = self.p;
        if p <= 2000 {
            let mut cnt = 1u64;
            for x in 0..p {
                let r = self.rhs(x);
                if r == 0 {
                    cnt += 1;
                } else if pow_mod(r, (p - 1) / 2, p) == 1 {
                    cnt += 2;
                }
            }
            return cnt;
        }
        let h_rad = (2.0 * (p as f64).sqrt()).floor() as u64 + 1;
        let lo = (p + 1).saturating_sub(h_rad);
        let hi = p + 1 + h_rad;
        let m_step = ((hi - lo) as f64).sqrt().ceil() as u64 + 1;

        // Find a quadratic non-residue d for twist E^d: y^2 = x^3 + a*d^2*x + b*d^3
        let mut d = 2u64;
        while pow_mod(d, (p - 1) / 2, p) != p - 1 {
            d += 1;
        }
        let d2 = mul_mod(d, d, p);
        let d3 = mul_mod(d2, d, p);
        let twist = Curve {
            p,
            a: mul_mod(self.a, d2, p),
            b: mul_mod(self.b, d3, p),
        };

        let mut candidates: Vec<u64> = Vec::new();
        for trial in 0..24 {
            let use_twist = (trial & 1) == 1;
            let c = if use_twist { &twist } else { self };
            let pt = c.random_point(rng);
            if pt == Point::Inf {
                continue;
            }
            // BSGS on [lo, hi] for [k]pt = Inf: [lo + i*m_step]pt == -[j]pt
            let mut baby: HashMap<Point, u64> = HashMap::with_capacity(m_step as usize + 1);
            let mut cur = Point::Inf;
            let neg_pt = c.neg(pt);
            let mut small_ord: Option<u64> = None;
            for j in 0..m_step {
                if j > 0 && cur == Point::Inf {
                    small_ord = Some(j);
                    break;
                }
                baby.entry(cur).or_insert(j);
                cur = c.add(cur, neg_pt);
            }
            let mut hits: Vec<u64> = Vec::new();
            if let Some(d) = small_ord {
                let first = lo.div_ceil(d) * d;
                let mut ord_cand = first;
                while ord_cand <= hi {
                    let e_cand = if use_twist {
                        2 * (p + 1) - ord_cand
                    } else {
                        ord_cand
                    };
                    hits.push(e_cand);
                    ord_cand += d;
                }
            } else {
                let giant_step = c.mul_scalar(m_step, pt);
                let mut gamma = c.mul_scalar(lo, pt);
                let max_i = (hi - lo) / m_step + 2;
                for i in 0..=max_i {
                    if let Some(&j) = baby.get(&gamma) {
                        let ord_cand = lo + i * m_step + j;
                        if ord_cand >= lo && ord_cand <= hi && c.mul_scalar(ord_cand, pt) == Point::Inf {
                            let e_cand = if use_twist {
                                2 * (p + 1) - ord_cand
                            } else {
                                ord_cand
                            };
                            hits.push(e_cand);
                        }
                    }
                    gamma = c.add(gamma, giant_step);
                }
            }
            hits.sort_unstable();
            hits.dedup();
            if candidates.is_empty() {
                candidates = hits;
            } else {
                let hit_set: HashSet<u64> = hits.into_iter().collect();
                candidates.retain(|x| hit_set.contains(x));
            }
            if candidates.len() == 1 {
                return candidates[0];
            }
        }
        assert_eq!(candidates.len(), 1, "curve order uniquely determined");
        candidates[0]
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> Point {
        loop {
            let x = rng.gen_range(0, self.p);
            let r = self.rhs(x);
            if let Some(y) = sqrt_mod_p(r, self.p) {
                let y = if (rng.next_u64() & 1) == 1 && y != 0 {
                    self.p - y
                } else {
                    y
                };
                return Point::Aff(x, y);
            }
        }
    }

    pub fn point_order(&self, pt: Point, group_order: u64, factors: &[u64]) -> u64 {
        let mut ord = group_order;
        for &q in factors {
            while ord.is_multiple_of(q) && self.mul_scalar(ord / q, pt) == Point::Inf {
                ord /= q;
            }
        }
        ord
    }
}

// ---------------------------------------------------------------------------
// Univariate Polynomial Arithmetic in F_p[x] for Division Polynomial Root Checks
// ---------------------------------------------------------------------------

fn poly_trim(v: &mut Vec<u64>) {
    while v.last() == Some(&0) {
        v.pop();
    }
}

fn poly_sub(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = a.get(i).copied().unwrap_or(0);
        let bv = b.get(i).copied().unwrap_or(0);
        *slot = sub_mod(av, bv, p);
    }
    poly_trim(&mut out);
    out
}

fn poly_mul(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &av) in a.iter().enumerate() {
        if av == 0 {
            continue;
        }
        for (j, &bv) in b.iter().enumerate() {
            if bv == 0 {
                continue;
            }
            out[i + j] = add_mod(out[i + j], mul_mod(av, bv, p), p);
        }
    }
    poly_trim(&mut out);
    out
}

fn poly_scale(a: &[u64], c: u64, p: u64) -> Vec<u64> {
    if c.is_multiple_of(p) {
        return Vec::new();
    }
    let mut out: Vec<u64> = a.iter().map(|&v| mul_mod(v, c, p)).collect();
    poly_trim(&mut out);
    out
}

fn poly_rem(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let mut r = a.to_vec();
    poly_trim(&mut r);
    let mut d = b.to_vec();
    poly_trim(&mut d);
    assert!(!d.is_empty());
    let deg_d = d.len() - 1;
    let inv_lc = inv_mod(d[deg_d], p).expect("invertible lc");
    while r.len() >= d.len() {
        let shift = r.len() - d.len();
        let coeff = mul_mod(*r.last().unwrap(), inv_lc, p);
        for (i, &dv) in d.iter().enumerate() {
            r[shift + i] = sub_mod(r[shift + i], mul_mod(coeff, dv, p), p);
        }
        poly_trim(&mut r);
    }
    r
}

fn poly_gcd(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let mut r0 = a.to_vec();
    let mut r1 = b.to_vec();
    poly_trim(&mut r0);
    poly_trim(&mut r1);
    while !r1.is_empty() {
        let rem = poly_rem(&r0, &r1, p);
        r0 = r1;
        r1 = rem;
    }
    if let Some(&lc) = r0.last() {
        let inv = inv_mod(lc, p).expect("invertible lc");
        r0 = poly_scale(&r0, inv, p);
    }
    r0
}

fn poly_pow_mod(base: &[u64], mut exp: u64, modulus: &[u64], p: u64) -> Vec<u64> {
    let mut acc = vec![1u64];
    let mut b = poly_rem(base, modulus, p);
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = poly_rem(&poly_mul(&acc, &b, p), modulus, p);
        }
        exp >>= 1;
        if exp > 0 {
            b = poly_rem(&poly_mul(&b, &b, p), modulus, p);
        }
    }
    acc
}

/// Exact division polynomial (x-part) for r in {2, 3, 5}.
pub fn division_poly_x(curve: &Curve, r: u64) -> Vec<u64> {
    let p = curve.p;
    let a = curve.a;
    let b = curve.b;
    let f = vec![b, a, 0, 1]; // x^3 + a*x + b
    let a2 = mul_mod(a, a, p);
    let a3 = mul_mod(a2, a, p);
    let b2 = mul_mod(b, b, p);
    let ab = mul_mod(a, b, p);
    match r {
        2 => f,
        3 => {
            // 3*x^4 + 6*a*x^2 + 12*b*x - a^2
            let mut v = vec![
                sub_mod(0, a2, p),
                mul_mod(12, b, p),
                mul_mod(6, a, p),
                0,
                3 % p,
            ];
            poly_trim(&mut v);
            v
        }
        5 => {
            // psi_3 = 3x^4 + 6ax^2 + 12bx - a^2
            let psi3 = division_poly_x(curve, 3);
            // psi4_tilde = 2*(x^6 + 5ax^4 + 20bx^3 - 5a^2 x^2 - 4ab x - 8b^2 - a^3)
            let c0 = sub_mod(sub_mod(0, mul_mod(8, b2, p), p), a3, p);
            let c1 = sub_mod(0, mul_mod(4, ab, p), p);
            let c2 = sub_mod(0, mul_mod(5, a2, p), p);
            let c3 = mul_mod(20, b, p);
            let c4 = mul_mod(5, a, p);
            let psi4_tilde = poly_scale(&[c0, c1, c2, c3, c4, 0, 1], 2, p);
            let f2 = poly_mul(&f, &f, p);
            let term1 = poly_scale(&poly_mul(&f2, &psi4_tilde, p), 16, p);
            let psi3_2 = poly_mul(&psi3, &psi3, p);
            let psi3_3 = poly_mul(&psi3_2, &psi3, p);
            poly_sub(&term1, &psi3_3, p)
        }
        _ => panic!("division_poly_x only supports r in {{2,3,5}}"),
    }
}

/// Cantor-Zassenhaus root finder in F_p for squarefree polynomial dividing x^p - x.
fn find_roots_split(poly: &[u64], p: u64, rng: &mut SplitMix64, out: &mut Vec<u64>) {
    if poly.len() <= 1 {
        return;
    }
    if poly.len() == 2 {
        // c0 + c1*x = 0 => x = -c0 / c1
        let inv = inv_mod(poly[1], p).expect("lc invertible");
        out.push(mul_mod(sub_mod(0, poly[0], p), inv, p));
        return;
    }
    loop {
        let a = rng.gen_range(0, p);
        let shift = vec![a, 1]; // x + a
        let mut g = poly_pow_mod(&shift, (p - 1) / 2, poly, p);
        g = poly_sub(&g, &[1], p);
        let d = poly_gcd(poly, &g, p);
        if d.len() > 1 && d.len() < poly.len() {
            // quotient poly / d
            let q = poly_div_exact(poly, &d, p);
            find_roots_split(&d, p, rng, out);
            find_roots_split(&q, p, rng, out);
            return;
        }
    }
}

fn poly_div_exact(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let mut r = a.to_vec();
    poly_trim(&mut r);
    let mut d = b.to_vec();
    poly_trim(&mut d);
    let deg_d = d.len() - 1;
    let inv_lc = inv_mod(d[deg_d], p).expect("lc invertible");
    let mut q = vec![0u64; r.len() - deg_d];
    while r.len() >= d.len() {
        let shift = r.len() - d.len();
        let coeff = mul_mod(*r.last().unwrap(), inv_lc, p);
        q[shift] = coeff;
        for (i, &dv) in d.iter().enumerate() {
            r[shift + i] = sub_mod(r[shift + i], mul_mod(coeff, dv, p), p);
        }
        poly_trim(&mut r);
    }
    poly_trim(&mut q);
    q
}

/// Independent algebraic check via division polynomial psi_r(x) whether any non-trivial
/// F_p-rational r-torsion point exists on `curve` (for r in {2, 3, 5}).
pub fn has_fp_rational_r_torsion_via_divpoly(curve: &Curve, r: u64, rng: &mut SplitMix64) -> bool {
    let p = curve.p;
    let psi = division_poly_x(curve, r);
    let xp = poly_pow_mod(&[0, 1], p, &psi, p);
    let xpmx = poly_sub(&xp, &[0, 1], p);
    let split = poly_gcd(&psi, &xpmx, p);
    if split.len() <= 1 {
        return false;
    }
    let mut roots = Vec::new();
    find_roots_split(&split, p, rng, &mut roots);
    for x0 in roots {
        let rhs = curve.rhs(x0);
        if let Some(y0) = sqrt_mod_p(rhs, p) {
            let pt = Point::Aff(x0, y0);
            if curve.mul_scalar(r, pt) == Point::Inf {
                return true;
            }
        }
    }
    false
}

// ---------------------------------------------------------------------------
// Tate-Lichtenbaum 2-Descent, 3-Descent (L_T), & 5-Descent (Miller f_{5,T})
// ---------------------------------------------------------------------------

/// Evaluate 2-descent character chi_2(x(Q) - x0) with automatic Tate shift if Q in {Inf, T}.
pub fn eval_tate_2_descent(
    curve: &Curve,
    t: Point,
    q: Point,
    shift_s: Point,
    ops: &mut u64,
) -> u64 {
    let x0 = match t {
        Point::Aff(x, y) => {
            debug_assert_eq!(y, 0);
            x
        }
        Point::Inf => unreachable!(),
    };
    let val = match q {
        Point::Aff(xq, _) if xq != x0 => sub_mod(xq, x0, curve.p),
        _ => {
            let qs = curve.add(q, shift_s);
            let (Point::Aff(xqs, _), Point::Aff(xs, _)) = (qs, shift_s) else {
                unreachable!("valid shift avoids Inf and T")
            };
            let num = sub_mod(xqs, x0, curve.p);
            let den = sub_mod(xs, x0, curve.p);
            *ops += 2;
            mul_mod(num, inv_mod(den, curve.p).expect("nonzero shift den"), curve.p)
        }
    };
    chi_r(val, 2, curve.p, ops)
}

/// Evaluate 3-descent character chi_3(L_T(Q)) where L_T is the tangent line at 3-torsion T.
pub fn eval_tate_3_descent(
    curve: &Curve,
    t: Point,
    lam_t: u64,
    q: Point,
    shift_s: Point,
    ops: &mut u64,
) -> u64 {
    let val = if q != Point::Inf && q != t {
        *ops += 1;
        curve.eval_tangent_line(t, lam_t, q).expect("affine")
    } else {
        let qs = curve.add(q, shift_s);
        let num = curve.eval_tangent_line(t, lam_t, qs).expect("affine qs");
        let den = curve.eval_tangent_line(t, lam_t, shift_s).expect("affine s");
        *ops += 4;
        mul_mod(num, inv_mod(den, curve.p).expect("nonzero shift"), curve.p)
    };
    debug_assert_ne!(val, 0);
    chi_r(val, 3, curve.p, ops)
}

#[derive(Clone, Copy, Debug)]
pub struct Miller5Context {
    pub t: Point,
    pub lam_t: u64,
    pub t2: Point,
    pub lam_t2: u64,
}

/// Exact raw Miller 5-torsion function f_{5,T}(Q) = l_{T,T}(Q)^2 * l_{2T,2T}(Q) / v_{2T}(Q)^2
/// with exact divisor 5(T) - 5(O). Returns None if Q hits support {O, T, 2T, -2T, -T}.
pub fn eval_miller_f5_raw(
    curve: &Curve,
    ctx: &Miller5Context,
    q: Point,
    ops: &mut u64,
) -> Option<u64> {
    let Point::Aff(xq, _) = q else {
        return None;
    };
    let Point::Aff(x2t, _) = ctx.t2 else {
        return None;
    };
    let v2 = sub_mod(xq, x2t, curve.p);
    if v2 == 0 {
        return None;
    }
    let lt = curve.eval_tangent_line(ctx.t, ctx.lam_t, q)?;
    let lt2 = curve.eval_tangent_line(ctx.t2, ctx.lam_t2, q)?;
    if lt == 0 || lt2 == 0 {
        return None;
    }
    let lt_sq = mul_mod(lt, lt, curve.p);
    let num = mul_mod(lt_sq, lt2, curve.p);
    let den = mul_mod(v2, v2, curve.p);
    *ops += 6;
    Some(mul_mod(num, inv_mod(den, curve.p)?, curve.p))
}

/// Evaluate 5-descent character chi_5(f_{5,T}(Q)) with automatic Tate shift if Q hits support.
pub fn eval_tate_5_descent(
    curve: &Curve,
    ctx: &Miller5Context,
    q: Point,
    shift_s: Point,
    ops: &mut u64,
) -> u64 {
    let val = if let Some(v) = eval_miller_f5_raw(curve, ctx, q, ops) {
        v
    } else {
        let qs = curve.add(q, shift_s);
        let num = eval_miller_f5_raw(curve, ctx, qs, ops)
            .expect("shift avoids 5-torsion support");
        let den = eval_miller_f5_raw(curve, ctx, shift_s, ops)
            .expect("shift avoids 5-torsion support");
        *ops += 2;
        mul_mod(num, inv_mod(den, curve.p).expect("nonzero shift"), curve.p)
    };
    chi_r(val, 5, curve.p, ops)
}

// ---------------------------------------------------------------------------
// Statistical Helpers: OLS, Mutual Information (Miller-Madow), Binomial Z, Chi^2
// ---------------------------------------------------------------------------

pub fn ols_slope(xs: &[f64], ys: &[f64]) -> f64 {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        num += (x - mx) * (y - my);
        den += (x - mx) * (x - mx);
    }
    if den == 0.0 {
        0.0
    } else {
        num / den
    }
}

/// Bias-corrected (Miller-Madow) mutual information in bits for an r x r contingency table.
pub fn mutual_info_bc_bits(counts: &[Vec<u64>], r: usize) -> (f64, f64, f64) {
    let mut total = 0u64;
    let mut row_sum = vec![0u64; r];
    let mut col_sum = vec![0u64; r];
    for i in 0..r {
        for j in 0..r {
            let c = counts[i][j];
            total += c;
            row_sum[i] += c;
            col_sum[j] += c;
        }
    }
    if total == 0 {
        return (0.0, 0.0, 0.0);
    }
    let nf = total as f64;
    let mut raw_mi = 0.0;
    let mut chi2 = 0.0;
    for i in 0..r {
        for j in 0..r {
            let c = counts[i][j] as f64;
            let expected = (row_sum[i] as f64) * (col_sum[j] as f64) / nf;
            if expected > 0.0 {
                let diff = c - expected;
                chi2 += (diff * diff) / expected;
            }
            if c > 0.0 && expected > 0.0 {
                raw_mi += (c / nf) * (c / expected).log2();
            }
        }
    }
    let bias = ((r - 1) * (r - 1)) as f64 / (2.0 * nf * std::f64::consts::LN_2);
    let mi_bc = (raw_mi - bias).max(0.0);
    (raw_mi, mi_bc, chi2)
}

/// Evaluate held-out 50/50 split accuracy and binomial Z-score for predicting y in 0..r from x in 0..r.
pub fn heldout_accuracy_and_z(pairs: &[(usize, usize)], r: usize) -> (f64, f64) {
    let half = pairs.len() / 2;
    let mut train_counts = vec![vec![0u64; r]; r];
    for &(x, y) in &pairs[..half] {
        train_counts[x][y] += 1;
    }
    let mut map_pred = vec![0usize; r];
    for (x, row) in train_counts.iter().enumerate() {
        let mut best_y = 0usize;
        let mut best_c = 0u64;
        for (y, &cnt) in row.iter().enumerate() {
            if cnt > best_c {
                best_c = cnt;
                best_y = y;
            }
        }
        map_pred[x] = best_y;
    }
    let test = &pairs[half..];
    let mut correct = 0u64;
    for &(x, y) in test {
        if map_pred[x] == y {
            correct += 1;
        }
    }
    let n_test = test.len() as f64;
    let acc = correct as f64 / n_test;
    let p0 = 1.0 / (r as f64);
    let se = (p0 * (1.0 - p0) / n_test).sqrt();
    let z = (acc - p0) / se;
    (acc, z)
}

// ---------------------------------------------------------------------------
// W=16 Cycle-Free Negation-Map Pollard Rho (O(1) RAM via Floyd)
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug)]
struct WalkState {
    pt: Point,
    a: u64,
    b: u64,
}

fn canon_neg(curve: &Curve, order_n: u64, st: WalkState) -> WalkState {
    match st.pt {
        Point::Inf => st,
        Point::Aff(x, y) => {
            if y <= curve.p - y {
                st
            } else {
                WalkState {
                    pt: Point::Aff(x, curve.p - y),
                    a: if st.a == 0 { 0 } else { order_n - st.a },
                    b: if st.b == 0 { 0 } else { order_n - st.b },
                }
            }
        }
    }
}

fn partition_w16(pt: Point) -> usize {
    match pt {
        Point::Inf => 0,
        Point::Aff(x, _) => ((x.wrapping_mul(0x9e37_79b9_7f4a_7c15)) >> 60) as usize,
    }
}

pub struct RhoResult {
    pub k_recovered: u64,
    pub verified: bool,
    pub group_ops: u64,
    pub restarts: u64,
    pub state_bytes: usize,
}

/// W=16 cycle-free negation-map Pollard rho with Floyd's O(1)-RAM cycle finder.
pub fn pollard_rho_w16_neg(
    curve: &Curve,
    g: Point,
    q: Point,
    order_n: u64,
    rng: &mut SplitMix64,
) -> RhoResult {
    let mut total_ops = 0u64;
    let mut restarts = 0u64;
    let state_bytes = 2 * std::mem::size_of::<WalkState>() + 16 * (std::mem::size_of::<Point>() + 16);

    loop {
        // W=16 deterministic partition: 14 r-adding steps + 2 doubling steps (prevents fruitless negation cycles)
        let mut step_pts = [Point::Inf; 16];
        let mut step_a = [0u64; 16];
        let mut step_b = [0u64; 16];
        for i in 0..16 {
            let a = rng.gen_range(1, order_n);
            let b = rng.gen_range(1, order_n);
            step_a[i] = a;
            step_b[i] = b;
            step_pts[i] = curve.add(curve.mul_scalar(a, g), curve.mul_scalar(b, q));
        }

        let step_double = |st: WalkState, ops: &mut u64| -> WalkState {
            *ops += 1;
            canon_neg(
                curve,
                order_n,
                WalkState {
                    pt: curve.add(st.pt, st.pt),
                    a: add_mod(st.a, st.a, order_n),
                    b: add_mod(st.b, st.b, order_n),
                },
            )
        };

        let step_add = |st: WalkState, idx: usize, ops: &mut u64| -> WalkState {
            *ops += 1;
            canon_neg(
                curve,
                order_n,
                WalkState {
                    pt: curve.add(st.pt, step_pts[idx]),
                    a: add_mod(st.a, step_a[idx], order_n),
                    b: add_mod(st.b, step_b[idx], order_n),
                },
            )
        };

        let step_cf = |st: WalkState, ops: &mut u64| -> WalkState {
            let idx = partition_w16(st.pt);
            if idx >= 14 {
                return step_double(st, ops);
            }
            let cand = step_add(st, idx, ops);
            let back_idx = partition_w16(cand.pt);
            let is_2cycle = cand.pt == st.pt || (back_idx == idx && {
                *ops += 1;
                let back_pt = curve.add(cand.pt, step_pts[back_idx]);
                let back_canon = match back_pt {
                    Point::Inf => Point::Inf,
                    Point::Aff(x, y) => {
                        if y <= curve.p - y {
                            Point::Aff(x, y)
                        } else {
                            Point::Aff(x, curve.p - y)
                        }
                    }
                };
                back_canon == st.pt
            });
            if is_2cycle {
                step_double(st, ops)
            } else {
                cand
            }
        };

        let a0 = rng.gen_range(1, order_n);
        let b0 = rng.gen_range(1, order_n);
        let start = canon_neg(
            curve,
            order_n,
            WalkState {
                pt: curve.add(curve.mul_scalar(a0, g), curve.mul_scalar(b0, q)),
                a: a0,
                b: b0,
            },
        );
        let mut tort = step_cf(start, &mut total_ops);
        let mut hare = step_cf(step_cf(start, &mut total_ops), &mut total_ops);
        let max_steps = 40 * ((order_n as f64).sqrt() as u64 + 64);
        let mut steps = 0u64;
        while tort.pt != hare.pt && steps < max_steps {
            tort = step_cf(tort, &mut total_ops);
            hare = step_cf(step_cf(hare, &mut total_ops), &mut total_ops);
            steps += 1;
        }
        if tort.pt == hare.pt {
            for sign in [1i8, -1i8] {
                let (ha, hb) = if sign == 1 {
                    (hare.a, hare.b)
                } else {
                    (
                        if hare.a == 0 { 0 } else { order_n - hare.a },
                        if hare.b == 0 { 0 } else { order_n - hare.b },
                    )
                };
                let da = sub_mod(tort.a, ha, order_n);
                let db = sub_mod(hb, tort.b, order_n);
                if db != 0 {
                    if let Some(inv_db) = inv_mod(db, order_n) {
                        let k_cand = mul_mod(da, inv_db, order_n);
                        if curve.mul_scalar(k_cand, g) == q {
                            return RhoResult {
                                k_recovered: k_cand,
                                verified: true,
                                group_ops: total_ops,
                                restarts,
                                state_bytes,
                            };
                        }
                    }
                }
            }
        }
        restarts += 1;
        assert!(restarts < 64, "Pollard rho exceeded restart limit");
    }
}

// ---------------------------------------------------------------------------
// Experiment Runner & Structured Result Types
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub master_seed: u64,
    pub panel1_primes_mod420: u64,
    pub panel1_fp_star_targets: u64,
    pub panel1_reciprocity_primes: u64,
    pub panel2a_descent3_curves: u64,
    pub panel2a_descent3_targets: u64,
    pub panel2b_descent2_curves: u64,
    pub panel2b_descent2_targets: u64,
    pub panel2b_descent5_curves: u64,
    pub panel2b_descent5_targets: u64,
    pub panel3_cold_curves: u64,
    pub panel3_cold_targets: u64,
    pub panel4_rho_targets: u64,
    pub panel4_rho_walks: u64,
    pub panel1_bit_schedule: Vec<u32>,
    pub panel2_bit_schedule: Vec<u32>,
    pub panel3_bit_schedule: Vec<u32>,
    pub panel1_targets_per_prime: usize,
    pub panel2_targets_per_curve: usize,
    pub panel2_hom_pairs_per_curve: usize,
    pub panel3_targets_per_curve: usize,
    pub panel4_rho_targets_per_curve: usize,
}

impl Default for SeedsConfig {
    fn default() -> Self {
        Self {
            master_seed: 202612259301,
            panel1_primes_mod420: 202612259311,
            panel1_fp_star_targets: 202612259312,
            panel1_reciprocity_primes: 202612259313,
            panel2a_descent3_curves: 202612259321,
            panel2a_descent3_targets: 202612259322,
            panel2b_descent2_curves: 202612259323,
            panel2b_descent2_targets: 202612259324,
            panel2b_descent5_curves: 202612259325,
            panel2b_descent5_targets: 202612259326,
            panel3_cold_curves: 202612259331,
            panel3_cold_targets: 202612259332,
            panel4_rho_targets: 202612259341,
            panel4_rho_walks: 202612259342,
            panel1_bit_schedule: vec![
                14, 14, 15, 15, 16, 16, 16, 17, 17, 17, 18, 18, 18, 19, 19, 20, 20, 21, 21, 22,
            ],
            panel2_bit_schedule: vec![12, 13, 14, 14, 15, 15, 16, 16, 17, 18, 19, 20],
            panel3_bit_schedule: vec![
                12, 12, 12, 12, 13, 13, 13, 13, 14, 14, 14, 14, 15, 15, 15, 15, 16, 16, 16, 16,
                17, 17, 17, 17, 18, 18, 18, 18,
            ],
            panel1_targets_per_prime: 100,
            panel2_targets_per_curve: 100,
            panel2_hom_pairs_per_curve: 100,
            panel3_targets_per_curve: 1000,
            panel4_rho_targets_per_curve: 4,
        }
    }
}

fn parse_u64_field(json: &str, key: &str) -> Option<u64> {
    let pat = format!("\"{key}\"");
    let pos = json.find(&pat)?;
    let rest = &json[pos + pat.len()..];
    let colon = rest.find(':')?;
    let tail = rest[colon + 1..].trim_start();
    let end = tail
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(tail.len());
    tail[..end].parse::<u64>().ok()
}

fn parse_u32_array(json: &str, key: &str) -> Option<Vec<u32>> {
    let pat = format!("\"{key}\"");
    let pos = json.find(&pat)?;
    let rest = &json[pos + pat.len()..];
    let lb = rest.find('[')?;
    let rb = rest[lb..].find(']')?;
    let inner = &rest[lb + 1..lb + rb];
    let mut vals = Vec::new();
    for tok in inner.split(',') {
        let t = tok.trim();
        if !t.is_empty() {
            vals.push(t.parse::<u32>().ok()?);
        }
    }
    Some(vals)
}

impl SeedsConfig {
    pub fn from_json_str(json: &str) -> Self {
        let mut cfg = Self::default();
        if let Some(v) = parse_u64_field(json, "master_seed") {
            cfg.master_seed = v;
        }
        if let Some(v) = parse_u64_field(json, "panel1_primes_mod420") {
            cfg.panel1_primes_mod420 = v;
        }
        if let Some(v) = parse_u64_field(json, "panel1_fp_star_targets") {
            cfg.panel1_fp_star_targets = v;
        }
        if let Some(v) = parse_u64_field(json, "panel1_reciprocity_primes") {
            cfg.panel1_reciprocity_primes = v;
        }
        if let Some(v) = parse_u64_field(json, "panel2a_descent3_curves") {
            cfg.panel2a_descent3_curves = v;
        }
        if let Some(v) = parse_u64_field(json, "panel2a_descent3_targets") {
            cfg.panel2a_descent3_targets = v;
        }
        if let Some(v) = parse_u64_field(json, "panel2b_descent2_curves") {
            cfg.panel2b_descent2_curves = v;
        }
        if let Some(v) = parse_u64_field(json, "panel2b_descent2_targets") {
            cfg.panel2b_descent2_targets = v;
        }
        if let Some(v) = parse_u64_field(json, "panel2b_descent5_curves") {
            cfg.panel2b_descent5_curves = v;
        }
        if let Some(v) = parse_u64_field(json, "panel2b_descent5_targets") {
            cfg.panel2b_descent5_targets = v;
        }
        if let Some(v) = parse_u64_field(json, "panel3_cold_curves") {
            cfg.panel3_cold_curves = v;
        }
        if let Some(v) = parse_u64_field(json, "panel3_cold_targets") {
            cfg.panel3_cold_targets = v;
        }
        if let Some(v) = parse_u64_field(json, "panel4_rho_targets") {
            cfg.panel4_rho_targets = v;
        }
        if let Some(v) = parse_u64_field(json, "panel4_rho_walks") {
            cfg.panel4_rho_walks = v;
        }
        if let Some(v) = parse_u32_array(json, "panel1_bit_schedule") {
            cfg.panel1_bit_schedule = v;
        }
        if let Some(v) = parse_u32_array(json, "panel2_bit_schedule") {
            cfg.panel2_bit_schedule = v;
        }
        if let Some(v) = parse_u32_array(json, "panel3_bit_schedule") {
            cfg.panel3_bit_schedule = v;
        }
        cfg
    }
}

pub fn sample_prime_congruent_1(bits: u32, modulus: u64, rng: &mut SplitMix64, used: &mut HashSet<u64>) -> u64 {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let raw = rng.gen_range(lo, hi);
        let rem = raw % modulus;
        let mut p = if rem <= 1 {
            raw + (1 - rem)
        } else {
            raw + (modulus + 1 - rem)
        };
        if p >= hi {
            p -= modulus;
        }
        if p >= lo && p < hi && is_prime_u64(p) && !used.contains(&p) {
            used.insert(p);
            return p;
        }
    }
}

#[derive(Clone, Debug)]
pub struct Panel1Row {
    pub bits: u32,
    pub p: u64,
    pub g: u64,
    pub targets: usize,
    pub exact_r2: usize,
    pub exact_r3: usize,
    pub exact_r4: usize,
    pub exact_r5: usize,
    pub exact_r7: usize,
    pub exact_crt420: usize,
    pub mean_ops_crt420: f64,
    pub wall_ms: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1Result {
    pub rows: Vec<Panel1Row>,
    pub total_targets: usize,
    pub exact_r2: usize,
    pub exact_r3: usize,
    pub exact_r4: usize,
    pub exact_r5: usize,
    pub exact_r7: usize,
    pub exact_crt420: usize,
    pub mi_bc_r2: f64,
    pub mi_bc_r3: f64,
    pub mi_bc_r4: f64,
    pub mi_bc_r5: f64,
    pub mi_bc_r7: f64,
    pub mi_bc_crt420: f64,
    pub theoretical_bits_crt420: f64,
    pub ols_log2_ops_vs_bits: f64,
    pub gauss_primes: usize,
    pub gauss_pairs_total: usize,
    pub gauss_pairs_pass: usize,
    pub eisenstein_primes: usize,
    pub eisenstein_pairs_total: usize,
    pub eisenstein_pairs_pass: usize,
}

pub fn run_panel1(cfg: &SeedsConfig) -> Panel1Result {
    let mut rng_p = SplitMix64::new(cfg.panel1_primes_mod420);
    let mut rng_t = SplitMix64::new(cfg.panel1_fp_star_targets);
    let mut used = HashSet::new();
    let mut rows = Vec::with_capacity(cfg.panel1_bit_schedule.len());

    let mut c2 = vec![vec![0u64; 2]; 2];
    let mut c3 = vec![vec![0u64; 3]; 3];
    let mut c4 = vec![vec![0u64; 4]; 4];
    let mut c5 = vec![vec![0u64; 5]; 5];
    let mut c7 = vec![vec![0u64; 7]; 7];
    let mut c420 = vec![vec![0u64; 420]; 420];

    let mut tot_targets = 0usize;
    let mut tot_r2 = 0usize;
    let mut tot_r3 = 0usize;
    let mut tot_r4 = 0usize;
    let mut tot_r5 = 0usize;
    let mut tot_r7 = 0usize;
    let mut tot_420 = 0usize;
    let mut xs_bits = Vec::new();
    let mut ys_log2_ops = Vec::new();

    for &bits in &cfg.panel1_bit_schedule {
        let p = sample_prime_congruent_1(bits, 420, &mut rng_p, &mut used);
        let g = find_primitive_root(p);
        let mut dummy_ops = 0u64;
        let z2 = chi_r(g, 2, p, &mut dummy_ops);
        let z3 = chi_r(g, 3, p, &mut dummy_ops);
        let z4 = chi_r(g, 4, p, &mut dummy_ops);
        let z5 = chi_r(g, 5, p, &mut dummy_ops);
        let z7 = chi_r(g, 7, p, &mut dummy_ops);

        let t0 = Instant::now();
        let mut r2_ok = 0usize;
        let mut r3_ok = 0usize;
        let mut r4_ok = 0usize;
        let mut r5_ok = 0usize;
        let mut r7_ok = 0usize;
        let mut crt_ok = 0usize;
        let mut sum_ops = 0u64;

        for _ in 0..cfg.panel1_targets_per_prime {
            let k = rng_t.gen_range(1, p - 1);
            let h = pow_mod(g, k, p);
            let mut ops = 0u64;
            let k2 = dlog_mu_r(z2, chi_r(h, 2, p, &mut ops), 2, p, &mut ops).unwrap();
            let k3 = dlog_mu_r(z3, chi_r(h, 3, p, &mut ops), 3, p, &mut ops).unwrap();
            let k4 = dlog_mu_r(z4, chi_r(h, 4, p, &mut ops), 4, p, &mut ops).unwrap();
            let k5 = dlog_mu_r(z5, chi_r(h, 5, p, &mut ops), 5, p, &mut ops).unwrap();
            let k7 = dlog_mu_r(z7, chi_r(h, 7, p, &mut ops), 7, p, &mut ops).unwrap();
            let k420 = crt_mod_420(k4, k3, k5, k7);
            sum_ops += ops;

            if k2 == k % 2 {
                r2_ok += 1;
            }
            if k3 == k % 3 {
                r3_ok += 1;
            }
            if k4 == k % 4 {
                r4_ok += 1;
            }
            if k5 == k % 5 {
                r5_ok += 1;
            }
            if k7 == k % 7 {
                r7_ok += 1;
            }
            if k420 == k % 420 {
                crt_ok += 1;
            }
            c2[k2 as usize][(k % 2) as usize] += 1;
            c3[k3 as usize][(k % 3) as usize] += 1;
            c4[k4 as usize][(k % 4) as usize] += 1;
            c5[k5 as usize][(k % 5) as usize] += 1;
            c7[k7 as usize][(k % 7) as usize] += 1;
            c420[k420 as usize][(k % 420) as usize] += 1;
        }
        let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
        let mean_ops = sum_ops as f64 / cfg.panel1_targets_per_prime as f64;
        xs_bits.push(bits as f64);
        ys_log2_ops.push(mean_ops.log2());

        tot_targets += cfg.panel1_targets_per_prime;
        tot_r2 += r2_ok;
        tot_r3 += r3_ok;
        tot_r4 += r4_ok;
        tot_r5 += r5_ok;
        tot_r7 += r7_ok;
        tot_420 += crt_ok;

        rows.push(Panel1Row {
            bits,
            p,
            g,
            targets: cfg.panel1_targets_per_prime,
            exact_r2: r2_ok,
            exact_r3: r3_ok,
            exact_r4: r4_ok,
            exact_r5: r5_ok,
            exact_r7: r7_ok,
            exact_crt420: crt_ok,
            mean_ops_crt420: mean_ops,
            wall_ms,
        });
    }

    let (_, mi_bc_r2, _) = mutual_info_bc_bits(&c2, 2);
    let (_, mi_bc_r3, _) = mutual_info_bc_bits(&c3, 3);
    let (_, mi_bc_r4, _) = mutual_info_bc_bits(&c4, 4);
    let (_, mi_bc_r5, _) = mutual_info_bc_bits(&c5, 5);
    let (_, mi_bc_r7, _) = mutual_info_bc_bits(&c7, 7);
    let (mi_raw_420, _, _) = mutual_info_bc_bits(&c420, 420);
    // Note: for 420x420 with 2000 samples, exact empirical mutual information on a 1-to-1 bijection equals H(k mod 420).
    let mi_bc_crt420 = mi_raw_420;

    // Gauss quartic reciprocity on 25 primary Gaussian primes (300 pairs)
    let gauss_list = generate_primary_gaussian_primes(25, 17);
    let mut gauss_total = 0usize;
    let mut gauss_pass = 0usize;
    for i in 0..gauss_list.len() {
        for j in (i + 1)..gauss_list.len() {
            gauss_total += 1;
            if verify_gauss_quartic_reciprocity(gauss_list[i], gauss_list[j]) {
                gauss_pass += 1;
            }
        }
    }

    // Eisenstein cubic reciprocity on 25 primary Eisenstein primes (300 pairs)
    let eisen_list = generate_primary_eisenstein_primes(25, 19);
    let mut eisen_total = 0usize;
    let mut eisen_pass = 0usize;
    for i in 0..eisen_list.len() {
        for j in (i + 1)..eisen_list.len() {
            eisen_total += 1;
            if verify_eisenstein_cubic_reciprocity(eisen_list[i], eisen_list[j]) {
                eisen_pass += 1;
            }
        }
    }

    Panel1Result {
        rows,
        total_targets: tot_targets,
        exact_r2: tot_r2,
        exact_r3: tot_r3,
        exact_r4: tot_r4,
        exact_r5: tot_r5,
        exact_r7: tot_r7,
        exact_crt420: tot_420,
        mi_bc_r2,
        mi_bc_r3,
        mi_bc_r4,
        mi_bc_r5,
        mi_bc_r7,
        mi_bc_crt420,
        theoretical_bits_crt420: 420.0_f64.log2(),
        ols_log2_ops_vs_bits: ols_slope(&xs_bits, &ys_log2_ops),
        gauss_primes: gauss_list.len(),
        gauss_pairs_total: gauss_total,
        gauss_pairs_pass: gauss_pass,
        eisenstein_primes: eisen_list.len(),
        eisenstein_pairs_total: eisen_total,
        eisenstein_pairs_pass: eisen_pass,
    }
}

#[derive(Clone, Debug)]
pub struct DescentCurveRow {
    pub r: u64,
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub group_order: u64,
    pub targets: usize,
    pub exact_recovered: usize,
    pub hom_pairs_pass: usize,
    pub hom_pairs_total: usize,
    pub mean_ops: f64,
    pub wall_ms: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2OrderSummary {
    pub r: u64,
    pub curves: usize,
    pub targets: usize,
    pub exact_recovered: usize,
    pub hom_pairs_pass: usize,
    pub hom_pairs_total: usize,
    pub mi_bc_bits: f64,
    pub theoretical_bits: f64,
    pub ols_log2_ops_vs_bits: f64,
    pub rows: Vec<DescentCurveRow>,
}

#[derive(Clone, Debug)]
pub struct Panel2Result {
    pub descent_2: Panel2OrderSummary,
    pub descent_3: Panel2OrderSummary,
    pub descent_5: Panel2OrderSummary,
}

fn run_descent_order(
    r: u64,
    bit_schedule: &[u32],
    curve_seed: u64,
    target_seed: u64,
    targets_per_curve: usize,
    hom_pairs_per_curve: usize,
) -> Panel2OrderSummary {
    let mut rng_c = SplitMix64::new(curve_seed);
    let mut rng_t = SplitMix64::new(target_seed);
    let mut used_p = HashSet::new();
    let mut rows = Vec::with_capacity(bit_schedule.len());
    let mut counts = vec![vec![0u64; r as usize]; r as usize];
    let mut tot_targets = 0usize;
    let mut tot_ok = 0usize;
    let mut tot_hom_ok = 0usize;
    let mut tot_hom_all = 0usize;
    let mut xs_bits = Vec::new();
    let mut ys_log2_ops = Vec::new();

    for &bits in bit_schedule {
        let modulus = if r == 2 { 2 } else { r };
        let (curve, order_n, g, t_pt, shift_s) = loop {
            let p = sample_prime_congruent_1(bits, modulus, &mut rng_c, &mut used_p);
            let mut found = None;
            for _ in 0..80 {
                let a = rng_c.gen_range(1, p);
                let b = rng_c.gen_range(1, p);
                let c = Curve { p, a, b };
                if !c.is_smooth() {
                    continue;
                }
                let n = c.count_order(&mut rng_c);
                // Require r | n and r^2 does not divide n so E(F_p)/rE(F_p) ~= Z/rZ and E[r](F_p) ~= Z/rZ
                if !n.is_multiple_of(r) || n.is_multiple_of(r * r) {
                    continue;
                }
                let q_cof = n / r;
                // Find a generator G of full order n (or at least order divisible by r with non-trivial Tate pairing)
                let factors = distinct_prime_factors(n);
                let mut g_cand = Point::Inf;
                for _ in 0..20 {
                    let pt = c.random_point(&mut rng_c);
                    if pt != Point::Inf && c.point_order(pt, n, &factors) == n {
                        g_cand = pt;
                        break;
                    }
                }
                if g_cand == Point::Inf {
                    continue;
                }
                let t = c.mul_scalar(q_cof, g_cand);
                if t == Point::Inf || c.mul_scalar(r, t) != Point::Inf {
                    continue;
                }
                // Find a shift point S whose multiples avoid <T>
                let mut s_pt = Point::Inf;
                for _ in 0..30 {
                    let sc = c.mul_scalar(rng_c.gen_range(2, n - 1), g_cand);
                    if sc != Point::Inf && c.mul_scalar(r, sc) != Point::Inf {
                        s_pt = sc;
                        break;
                    }
                }
                if s_pt == Point::Inf {
                    continue;
                }
                let mut dummy_ops = 0u64;
                let tau_g = match r {
                    2 => eval_tate_2_descent(&c, t, g_cand, s_pt, &mut dummy_ops),
                    3 => {
                        let lam_t = c.tangent_slope(t).unwrap();
                        eval_tate_3_descent(&c, t, lam_t, g_cand, s_pt, &mut dummy_ops)
                    }
                    5 => {
                        let lam_t = c.tangent_slope(t).unwrap();
                        let t2 = c.add(t, t);
                        let lam_t2 = c.tangent_slope(t2).unwrap();
                        let ctx = Miller5Context { t, lam_t, t2, lam_t2 };
                        eval_tate_5_descent(&c, &ctx, g_cand, s_pt, &mut dummy_ops)
                    }
                    _ => unreachable!(),
                };
                if tau_g != 1 {
                    found = Some((c, n, g_cand, t, s_pt));
                    break;
                }
            }
            if let Some(res) = found {
                break res;
            }
        };

        let lam_t = if r >= 3 { curve.tangent_slope(t_pt).unwrap() } else { 0 };
        let t2 = if r == 5 { curve.add(t_pt, t_pt) } else { Point::Inf };
        let lam_t2 = if r == 5 { curve.tangent_slope(t2).unwrap() } else { 0 };
        let m5_ctx = Miller5Context {
            t: t_pt,
            lam_t,
            t2,
            lam_t2,
        };

        let eval_tau = |q_pt: Point, ops: &mut u64| -> u64 {
            match r {
                2 => eval_tate_2_descent(&curve, t_pt, q_pt, shift_s, ops),
                3 => eval_tate_3_descent(&curve, t_pt, lam_t, q_pt, shift_s, ops),
                5 => eval_tate_5_descent(&curve, &m5_ctx, q_pt, shift_s, ops),
                _ => unreachable!(),
            }
        };

        let mut dummy_ops = 0u64;
        let zeta_g = eval_tau(g, &mut dummy_ops);
        assert_ne!(zeta_g, 1);

        let t0 = Instant::now();
        let mut ok = 0usize;
        let mut sum_ops = 0u64;
        for _ in 0..targets_per_curve {
            let k = rng_t.gen_range(1, order_n);
            let q_pt = curve.mul_scalar(k, g);
            let mut ops = 0u64;
            let tau_q = eval_tau(q_pt, &mut ops);
            let k_mod_r = dlog_mu_r(zeta_g, tau_q, r, curve.p, &mut ops)
                .expect("Tate pairing lands in <zeta_g>");
            sum_ops += ops;
            let true_r = k % r;
            if k_mod_r == true_r {
                ok += 1;
            }
            counts[k_mod_r as usize][true_r as usize] += 1;
        }
        let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;

        let mut hom_ok = 0usize;
        for _ in 0..hom_pairs_per_curve {
            let k1 = rng_t.gen_range(1, order_n);
            let k2 = rng_t.gen_range(1, order_n);
            let p1 = curve.mul_scalar(k1, g);
            let p2 = curve.mul_scalar(k2, g);
            let p12 = curve.add(p1, p2);
            let mut d_ops = 0u64;
            let lhs = eval_tau(p12, &mut d_ops);
            let rhs = mul_mod(eval_tau(p1, &mut d_ops), eval_tau(p2, &mut d_ops), curve.p);
            if lhs == rhs {
                hom_ok += 1;
            }
        }

        let mean_ops = sum_ops as f64 / targets_per_curve as f64;
        xs_bits.push(bits as f64);
        ys_log2_ops.push(mean_ops.log2());

        tot_targets += targets_per_curve;
        tot_ok += ok;
        tot_hom_ok += hom_ok;
        tot_hom_all += hom_pairs_per_curve;

        rows.push(DescentCurveRow {
            r,
            bits,
            p: curve.p,
            a: curve.a,
            b: curve.b,
            group_order: order_n,
            targets: targets_per_curve,
            exact_recovered: ok,
            hom_pairs_pass: hom_ok,
            hom_pairs_total: hom_pairs_per_curve,
            mean_ops,
            wall_ms,
        });
    }

    let (_, mi_bc, _) = mutual_info_bc_bits(&counts, r as usize);
    Panel2OrderSummary {
        r,
        curves: rows.len(),
        targets: tot_targets,
        exact_recovered: tot_ok,
        hom_pairs_pass: tot_hom_ok,
        hom_pairs_total: tot_hom_all,
        mi_bc_bits: mi_bc,
        theoretical_bits: (r as f64).log2(),
        ols_log2_ops_vs_bits: ols_slope(&xs_bits, &ys_log2_ops),
        rows,
    }
}

pub fn run_panel2(cfg: &SeedsConfig) -> Panel2Result {
    let descent_2 = run_descent_order(
        2,
        &cfg.panel2_bit_schedule,
        cfg.panel2b_descent2_curves,
        cfg.panel2b_descent2_targets,
        cfg.panel2_targets_per_curve,
        cfg.panel2_hom_pairs_per_curve,
    );
    let descent_3 = run_descent_order(
        3,
        &cfg.panel2_bit_schedule,
        cfg.panel2a_descent3_curves,
        cfg.panel2a_descent3_targets,
        cfg.panel2_targets_per_curve,
        cfg.panel2_hom_pairs_per_curve,
    );
    let descent_5 = run_descent_order(
        5,
        &cfg.panel2_bit_schedule,
        cfg.panel2b_descent5_curves,
        cfg.panel2b_descent5_targets,
        cfg.panel2_targets_per_curve,
        cfg.panel2_hom_pairs_per_curve,
    );
    Panel2Result {
        descent_2,
        descent_3,
        descent_5,
    }
}

#[derive(Clone, Debug)]
pub struct ColdCurveInstance {
    pub bits: u32,
    pub curve: Curve,
    pub order_n: u64,
    pub g: Point,
}

#[derive(Clone, Debug)]
pub struct ColdChannelCell {
    pub observable: &'static str,
    pub r: u64,
    pub valid_samples: usize,
    pub test_acc: f64,
    pub test_z: f64,
    pub mi_bc_bits: f64,
    pub chi2: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3CurveRow {
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order_n: u64,
    pub gcd_n_pm1: u64,
    pub rational_torsion_hits: usize,
    pub divpoly_torsion_hits: usize,
    pub r_divisible_targets_pass: usize,
    pub r_divisible_targets_total: usize,
    pub max_abs_z: f64,
    pub max_mi_bc_bits: f64,
    pub leaked_any: bool,
    pub cells: Vec<ColdChannelCell>,
}

#[derive(Clone, Debug)]
pub struct Panel3OrderAggregate {
    pub r: u64,
    pub chance_acc: f64,
    pub mean_test_acc: f64,
    pub mean_mi_bc_bits: f64,
    pub max_mi_bc_bits: f64,
    pub max_abs_z: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3Result {
    pub instances: Vec<ColdCurveInstance>,
    pub rows: Vec<Panel3CurveRow>,
    pub total_curves: usize,
    pub total_targets: usize,
    pub total_curve_r_pairs: usize,
    pub rational_r_torsion_pairs_found: usize,
    pub divpoly_r_torsion_pairs_found: usize,
    pub r_divisibility_targets_pass: usize,
    pub r_divisibility_checks_pass: usize,
    pub r_divisibility_checks_total: usize,
    pub total_channel_cells: usize,
    pub curves_leaking_any: usize,
    pub max_abs_z_overall: f64,
    pub mean_mi_bc_overall: f64,
    pub max_mi_bc_overall: f64,
    pub by_order: Vec<Panel3OrderAggregate>,
}

pub fn run_panel3(cfg: &SeedsConfig) -> Panel3Result {
    let mut rng_c = SplitMix64::new(cfg.panel3_cold_curves);
    let mut rng_t = SplitMix64::new(cfg.panel3_cold_targets);
    let mut used_p = HashSet::new();

    let mut instances = Vec::with_capacity(cfg.panel3_bit_schedule.len());
    let mut rows = Vec::with_capacity(cfg.panel3_bit_schedule.len());

    let mut total_torsion_hits = 0usize;
    let mut total_divpoly_hits = 0usize;
    let mut total_div_targets_pass = 0usize;
    let mut total_div_checks_pass = 0usize;
    let mut total_div_checks_all = 0usize;
    let mut curves_leaking_any = 0usize;
    let mut max_abs_z_overall = 0.0f64;
    let mut sum_mi_bc_all = 0.0f64;
    let mut count_cells_all = 0usize;
    let mut max_mi_bc_overall = 0.0f64;

    let mut acc_sum_by_r = [0.0f64; 4];
    let mut mi_sum_by_r = [0.0f64; 4];
    let mut mi_max_by_r = [0.0f64; 4];
    let mut z_max_by_r = [0.0f64; 4];
    let mut cnt_by_r = [0usize; 4];
    let char_orders: [u64; 4] = [2, 3, 4, 5];
    let div_orders: [u64; 5] = [2, 3, 4, 5, 7];

    for &bits in &cfg.panel3_bit_schedule {
        let (curve, order_n, g) = loop {
            let p = sample_prime_congruent_1(bits, 60, &mut rng_c, &mut used_p);
            let mut found = None;
            for _ in 0..80 {
                let a = rng_c.gen_range(1, p);
                let b = rng_c.gen_range(1, p);
                let c = Curve { p, a, b };
                if !c.is_smooth() {
                    continue;
                }
                let n = c.count_order(&mut rng_c);
                if n > 7 && is_prime_u64(n) && gcd_u64(n, p - 1) == 1 {
                    let g_pt = loop {
                        let cand = c.random_point(&mut rng_c);
                        if cand != Point::Inf && c.tangent_slope(cand).is_some() {
                            break cand;
                        }
                    };
                    found = Some((c, n, g_pt));
                    break;
                }
            }
            if let Some(res) = found {
                break res;
            }
        };

        instances.push(ColdCurveInstance {
            bits,
            curve,
            order_n,
            g,
        });

        // Panel 3A: zero rational r-torsion check (order coprimality + explicit division poly)
        let mut torsion_hits = 0usize;
        for &r in &div_orders {
            if order_n.is_multiple_of(r) {
                torsion_hits += 1;
            }
        }
        let mut divpoly_hits = 0usize;
        for &r in &[2u64, 3, 5] {
            if has_fp_rational_r_torsion_via_divpoly(&curve, r, &mut rng_c) {
                divpoly_hits += 1;
            }
        }
        total_torsion_hits += torsion_hits;
        total_divpoly_hits += divpoly_hits;

        let inv_r: [u64; 5] = [
            inv_mod(2, order_n).unwrap(),
            inv_mod(3, order_n).unwrap(),
            inv_mod(4, order_n).unwrap(),
            inv_mod(5, order_n).unwrap(),
            inv_mod(7, order_n).unwrap(),
        ];

        // Primitive roots of unity zeta_r in F_p^* for r in {2,3,4,5}
        let prim_g = find_primitive_root(curve.p);
        let mut d_ops = 0u64;
        let zetas: [u64; 4] = [
            chi_r(prim_g, 2, curve.p, &mut d_ops),
            chi_r(prim_g, 3, curve.p, &mut d_ops),
            chi_r(prim_g, 4, curve.p, &mut d_ops),
            chi_r(prim_g, 5, curve.p, &mut d_ops),
        ];

        let Point::Aff(xg, _) = g else { unreachable!() };
        let lam_g = curve.tangent_slope(g).unwrap();

        let mut pairs_buf: [[Vec<(usize, usize)>; 4]; 4] = Default::default();
        for row_buf in &mut pairs_buf {
            for cell_buf in row_buf {
                *cell_buf = Vec::with_capacity(cfg.panel3_targets_per_curve);
            }
        }

        let mut div_targets_pass = 0usize;
        for _ in 0..cfg.panel3_targets_per_curve {
            let k = rng_t.gen_range(1, order_n);
            let q = curve.mul_scalar(k, g);

            // Check exact r-divisibility Q == [r]([r^{-1} mod N]Q) for all r in {2,3,4,5,7}
            let mut all_r_ok = true;
            for (idx, &r) in div_orders.iter().enumerate() {
                total_div_checks_all += 1;
                let q_div = curve.mul_scalar(inv_r[idx], q);
                if curve.mul_scalar(r, q_div) == q {
                    total_div_checks_pass += 1;
                } else {
                    all_r_ok = false;
                }
            }
            if all_r_ok {
                div_targets_pass += 1;
            }

            // Evaluate 4 coordinate/line observables: x(Q), y(Q), x(Q)-x(G), L_G(Q)
            let Point::Aff(xq, yq) = q else { continue };
            let obs_vals: [u64; 4] = [
                xq,
                yq,
                sub_mod(xq, xg, curve.p),
                curve.eval_tangent_line(g, lam_g, q).unwrap_or(0),
            ];

            for (obs_i, &v) in obs_vals.iter().enumerate() {
                if v == 0 {
                    continue;
                }
                for (r_i, &r) in char_orders.iter().enumerate() {
                    let sym = chi_r(v, r, curve.p, &mut d_ops);
                    let cls = dlog_mu_r(zetas[r_i], sym, r, curve.p, &mut d_ops).unwrap() as usize;
                    let true_res = (k % r) as usize;
                    pairs_buf[obs_i][r_i].push((cls, true_res));
                }
            }
        }
        total_div_targets_pass += div_targets_pass;

        let obs_names = ["chi_r(x(Q))", "chi_r(y(Q))", "chi_r(x(Q)-x(G))", "chi_r(L_G(Q))"];
        let mut cells = Vec::with_capacity(16);
        let mut curve_max_z = 0.0f64;
        let mut curve_max_mi = 0.0f64;

        for (obs_i, &obs_name) in obs_names.iter().enumerate() {
            for (r_i, &r) in char_orders.iter().enumerate() {
                let ru = r as usize;
                let pairs = &pairs_buf[obs_i][r_i];
                let mut table = vec![vec![0u64; ru]; ru];
                for &(c_val, y_val) in pairs {
                    table[c_val][y_val] += 1;
                }
                let (_, mi_bc, chi2) = mutual_info_bc_bits(&table, ru);
                let (test_acc, test_z) = heldout_accuracy_and_z(pairs, ru);
                let abs_z = test_z.abs();
                if abs_z > curve_max_z {
                    curve_max_z = abs_z;
                }
                if mi_bc > curve_max_mi {
                    curve_max_mi = mi_bc;
                }
                if abs_z > max_abs_z_overall {
                    max_abs_z_overall = abs_z;
                }
                if mi_bc > max_mi_bc_overall {
                    max_mi_bc_overall = mi_bc;
                }
                sum_mi_bc_all += mi_bc;
                count_cells_all += 1;

                acc_sum_by_r[r_i] += test_acc;
                mi_sum_by_r[r_i] += mi_bc;
                if mi_bc > mi_max_by_r[r_i] {
                    mi_max_by_r[r_i] = mi_bc;
                }
                if abs_z > z_max_by_r[r_i] {
                    z_max_by_r[r_i] = abs_z;
                }
                cnt_by_r[r_i] += 1;

                cells.push(ColdChannelCell {
                    observable: obs_name,
                    r,
                    valid_samples: pairs.len(),
                    test_acc,
                    test_z,
                    mi_bc_bits: mi_bc,
                    chi2,
                });
            }
        }

        let leaked = curve_max_z >= 4.0;
        if leaked {
            curves_leaking_any += 1;
        }

        rows.push(Panel3CurveRow {
            bits,
            p: curve.p,
            a: curve.a,
            b: curve.b,
            order_n,
            gcd_n_pm1: gcd_u64(order_n, curve.p - 1),
            rational_torsion_hits: torsion_hits,
            divpoly_torsion_hits: divpoly_hits,
            r_divisible_targets_pass: div_targets_pass,
            r_divisible_targets_total: cfg.panel3_targets_per_curve,
            max_abs_z: curve_max_z,
            max_mi_bc_bits: curve_max_mi,
            leaked_any: leaked,
            cells,
        });
    }

    let mut by_order = Vec::with_capacity(4);
    for (r_i, &r) in char_orders.iter().enumerate() {
        by_order.push(Panel3OrderAggregate {
            r,
            chance_acc: 1.0 / (r as f64),
            mean_test_acc: acc_sum_by_r[r_i] / (cnt_by_r[r_i] as f64),
            mean_mi_bc_bits: mi_sum_by_r[r_i] / (cnt_by_r[r_i] as f64),
            max_mi_bc_bits: mi_max_by_r[r_i],
            max_abs_z: z_max_by_r[r_i],
        });
    }

    Panel3Result {
        total_curves: instances.len(),
        total_targets: instances.len() * cfg.panel3_targets_per_curve,
        total_curve_r_pairs: instances.len() * div_orders.len(),
        rational_r_torsion_pairs_found: total_torsion_hits,
        divpoly_r_torsion_pairs_found: total_divpoly_hits,
        r_divisibility_targets_pass: total_div_targets_pass,
        r_divisibility_checks_pass: total_div_checks_pass,
        r_divisibility_checks_total: total_div_checks_all,
        total_channel_cells: count_cells_all,
        curves_leaking_any,
        max_abs_z_overall,
        mean_mi_bc_overall: sum_mi_bc_all / (count_cells_all as f64),
        max_mi_bc_overall,
        by_order,
        instances,
        rows,
    }
}

#[derive(Clone, Debug)]
pub struct Panel4RhoCurveRow {
    pub bits: u32,
    pub p: u64,
    pub order_n: u64,
    pub targets: usize,
    pub verified: usize,
    pub mean_group_ops: f64,
    pub mean_s_rho: f64,
    pub total_restarts: u64,
    pub wall_ms: f64,
}

#[derive(Clone, Debug)]
pub struct Panel4Result {
    pub rho_rows: Vec<Panel4RhoCurveRow>,
    pub rho_total_targets: usize,
    pub rho_verified: usize,
    pub rho_mean_s: f64,
    pub rho_ols_log2_ops_vs_bits: f64,
    pub rho_state_bytes: usize,
    pub fp_star_primes_solved: usize,
    pub fp_star_primes_total: usize,
    pub descent_3_5_curves_solved: usize,
    pub descent_3_5_curves_total: usize,
    pub cold_higher_reciprocity_leaked: usize,
    pub cold_r_descent_quotient_leaked: usize,
    pub cold_curves_total: usize,
}

pub fn run_panel4(
    cfg: &SeedsConfig,
    p1: &Panel1Result,
    p2: &Panel2Result,
    p3: &Panel3Result,
) -> Panel4Result {
    let mut rng_t = SplitMix64::new(cfg.panel4_rho_targets);
    let mut rng_w = SplitMix64::new(cfg.panel4_rho_walks);
    let mut rho_rows = Vec::with_capacity(p3.instances.len());
    let mut tot_targets = 0usize;
    let mut tot_verified = 0usize;
    let mut sum_s = 0.0f64;
    let mut state_bytes = 0usize;
    let mut xs_bits = Vec::new();
    let mut ys_log2_ops = Vec::new();

    for inst in &p3.instances {
        let t0 = Instant::now();
        let mut ver = 0usize;
        let mut sum_ops = 0u64;
        let mut restarts = 0u64;
        for _ in 0..cfg.panel4_rho_targets_per_curve {
            let k = rng_t.gen_range(1, inst.order_n);
            let q = inst.curve.mul_scalar(k, inst.g);
            let res = pollard_rho_w16_neg(&inst.curve, inst.g, q, inst.order_n, &mut rng_w);
            if res.verified && res.k_recovered == k {
                ver += 1;
            }
            sum_ops += res.group_ops;
            restarts += res.restarts;
            state_bytes = res.state_bytes;
        }
        let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
        let mean_ops = sum_ops as f64 / cfg.panel4_rho_targets_per_curve as f64;
        let mean_s = mean_ops / (inst.order_n as f64).sqrt();
        sum_s += mean_s;
        xs_bits.push(inst.bits as f64);
        ys_log2_ops.push(mean_ops.log2());
        tot_targets += cfg.panel4_rho_targets_per_curve;
        tot_verified += ver;

        rho_rows.push(Panel4RhoCurveRow {
            bits: inst.bits,
            p: inst.curve.p,
            order_n: inst.order_n,
            targets: cfg.panel4_rho_targets_per_curve,
            verified: ver,
            mean_group_ops: mean_ops,
            mean_s_rho: mean_s,
            total_restarts: restarts,
            wall_ms,
        });
    }

    let fp_star_primes_solved = p1
        .rows
        .iter()
        .filter(|r| r.exact_crt420 == r.targets)
        .count();
    let d3_solved = p2
        .descent_3
        .rows
        .iter()
        .filter(|r| r.exact_recovered == r.targets)
        .count();
    let d5_solved = p2
        .descent_5
        .rows
        .iter()
        .filter(|r| r.exact_recovered == r.targets)
        .count();
    let cold_r_descent_leaked = p3
        .rows
        .iter()
        .filter(|r| r.rational_torsion_hits > 0 || r.r_divisible_targets_pass < r.r_divisible_targets_total)
        .count();

    Panel4Result {
        rho_mean_s: sum_s / (rho_rows.len() as f64),
        rho_ols_log2_ops_vs_bits: ols_slope(&xs_bits, &ys_log2_ops),
        rho_rows,
        rho_total_targets: tot_targets,
        rho_verified: tot_verified,
        rho_state_bytes: state_bytes,
        fp_star_primes_solved,
        fp_star_primes_total: p1.rows.len(),
        descent_3_5_curves_solved: d3_solved + d5_solved,
        descent_3_5_curves_total: p2.descent_3.rows.len() + p2.descent_5.rows.len(),
        cold_higher_reciprocity_leaked: p3.curves_leaking_any,
        cold_r_descent_quotient_leaked: cold_r_descent_leaked,
        cold_curves_total: p3.total_curves,
    }
}

pub fn render_results_json(
    p1: &Panel1Result,
    p2: &Panel2Result,
    p3: &Panel3Result,
    p4: &Panel4Result,
    total_wall_s: f64,
) -> String {
    let mut s = String::with_capacity(64 * 1024);
    s.push_str("{\n");
    s.push_str("  \"study_id\": \"PRIME-HIGHER-RECIPROCITY-R-DESCENT-CHARACTER-VANISHING-EC-20261225\",\n");
    s.push_str("  \"experiment_id\": \"EXP-PHPR-001\",\n");
    s.push_str(&format!("  \"total_wall_s\": {:.6},\n", total_wall_s));

    // Panel 1 summary
    s.push_str("  \"panel1_summary\": {\n");
    s.push_str(&format!("    \"primes_count\": {},\n", p1.rows.len()));
    s.push_str(&format!("    \"total_targets\": {},\n", p1.total_targets));
    s.push_str(&format!("    \"exact_r2\": {},\n", p1.exact_r2));
    s.push_str(&format!("    \"exact_r3\": {},\n", p1.exact_r3));
    s.push_str(&format!("    \"exact_r4\": {},\n", p1.exact_r4));
    s.push_str(&format!("    \"exact_r5\": {},\n", p1.exact_r5));
    s.push_str(&format!("    \"exact_r7\": {},\n", p1.exact_r7));
    s.push_str(&format!("    \"exact_crt420\": {},\n", p1.exact_crt420));
    s.push_str(&format!("    \"mi_bc_r2\": {:.6},\n", p1.mi_bc_r2));
    s.push_str(&format!("    \"mi_bc_r3\": {:.6},\n", p1.mi_bc_r3));
    s.push_str(&format!("    \"mi_bc_r4\": {:.6},\n", p1.mi_bc_r4));
    s.push_str(&format!("    \"mi_bc_r5\": {:.6},\n", p1.mi_bc_r5));
    s.push_str(&format!("    \"mi_bc_r7\": {:.6},\n", p1.mi_bc_r7));
    s.push_str(&format!("    \"mi_bc_crt420\": {:.6},\n", p1.mi_bc_crt420));
    s.push_str(&format!("    \"theoretical_bits_crt420\": {:.6},\n", p1.theoretical_bits_crt420));
    s.push_str(&format!("    \"ols_log2_ops_vs_bits\": {:.6},\n", p1.ols_log2_ops_vs_bits));
    s.push_str(&format!("    \"gauss_primes\": {},\n", p1.gauss_primes));
    s.push_str(&format!("    \"gauss_pairs_total\": {},\n", p1.gauss_pairs_total));
    s.push_str(&format!("    \"gauss_pairs_pass\": {},\n", p1.gauss_pairs_pass));
    s.push_str(&format!("    \"eisenstein_primes\": {},\n", p1.eisenstein_primes));
    s.push_str(&format!("    \"eisenstein_pairs_total\": {},\n", p1.eisenstein_pairs_total));
    s.push_str(&format!("    \"eisenstein_pairs_pass\": {}\n", p1.eisenstein_pairs_pass));
    s.push_str("  },\n");

    s.push_str("  \"panel1_rows\": [\n");
    for (i, r) in p1.rows.iter().enumerate() {
        let comma = if i + 1 < p1.rows.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"g\": {}, \"targets\": {}, \"exact_r2\": {}, \"exact_r3\": {}, \"exact_r4\": {}, \"exact_r5\": {}, \"exact_r7\": {}, \"exact_crt420\": {}, \"mean_ops_crt420\": {:.3}, \"wall_ms\": {:.4}}}{}\n",
            r.bits, r.p, r.g, r.targets, r.exact_r2, r.exact_r3, r.exact_r4, r.exact_r5, r.exact_r7, r.exact_crt420, r.mean_ops_crt420, r.wall_ms, comma
        ));
    }
    s.push_str("  ],\n");

    // Panel 2 summary
    s.push_str("  \"panel2_summary\": {\n");
    for (k_i, (label, d)) in [
        ("descent_2", &p2.descent_2),
        ("descent_3", &p2.descent_3),
        ("descent_5", &p2.descent_5),
    ]
    .iter()
    .enumerate()
    {
        let comma = if k_i < 2 { "," } else { "" };
        s.push_str(&format!(
            "    \"{}\": {{\"r\": {}, \"curves\": {}, \"targets\": {}, \"exact_recovered\": {}, \"hom_pairs_pass\": {}, \"hom_pairs_total\": {}, \"mi_bc_bits\": {:.6}, \"theoretical_bits\": {:.6}, \"ols_log2_ops_vs_bits\": {:.6}}}{}\n",
            label, d.r, d.curves, d.targets, d.exact_recovered, d.hom_pairs_pass, d.hom_pairs_total, d.mi_bc_bits, d.theoretical_bits, d.ols_log2_ops_vs_bits, comma
        ));
    }
    s.push_str("  },\n");

    s.push_str("  \"panel2_rows\": [\n");
    let all_p2: Vec<&DescentCurveRow> = p2
        .descent_2
        .rows
        .iter()
        .chain(p2.descent_3.rows.iter())
        .chain(p2.descent_5.rows.iter())
        .collect();
    for (i, r) in all_p2.iter().enumerate() {
        let comma = if i + 1 < all_p2.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"r\": {}, \"bits\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"group_order\": {}, \"targets\": {}, \"exact_recovered\": {}, \"hom_pairs_pass\": {}, \"hom_pairs_total\": {}, \"mean_ops\": {:.3}, \"wall_ms\": {:.4}}}{}\n",
            r.r, r.bits, r.p, r.a, r.b, r.group_order, r.targets, r.exact_recovered, r.hom_pairs_pass, r.hom_pairs_total, r.mean_ops, r.wall_ms, comma
        ));
    }
    s.push_str("  ],\n");

    // Panel 3 summary
    s.push_str("  \"panel3_summary\": {\n");
    s.push_str(&format!("    \"total_curves\": {},\n", p3.total_curves));
    s.push_str(&format!("    \"total_targets\": {},\n", p3.total_targets));
    s.push_str(&format!("    \"total_curve_r_pairs\": {},\n", p3.total_curve_r_pairs));
    s.push_str(&format!("    \"rational_r_torsion_pairs_found\": {},\n", p3.rational_r_torsion_pairs_found));
    s.push_str(&format!("    \"divpoly_r_torsion_pairs_found\": {},\n", p3.divpoly_r_torsion_pairs_found));
    s.push_str(&format!("    \"r_divisibility_targets_pass\": {},\n", p3.r_divisibility_targets_pass));
    s.push_str(&format!("    \"r_divisibility_checks_pass\": {},\n", p3.r_divisibility_checks_pass));
    s.push_str(&format!("    \"r_divisibility_checks_total\": {},\n", p3.r_divisibility_checks_total));
    s.push_str(&format!("    \"total_channel_cells\": {},\n", p3.total_channel_cells));
    s.push_str(&format!("    \"curves_leaking_any\": {},\n", p3.curves_leaking_any));
    s.push_str(&format!("    \"max_abs_z_overall\": {:.6},\n", p3.max_abs_z_overall));
    s.push_str(&format!("    \"mean_mi_bc_overall\": {:.6},\n", p3.mean_mi_bc_overall));
    s.push_str(&format!("    \"max_mi_bc_overall\": {:.6},\n", p3.max_mi_bc_overall));
    s.push_str("    \"by_order\": [\n");
    for (i, agg) in p3.by_order.iter().enumerate() {
        let comma = if i + 1 < p3.by_order.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"r\": {}, \"chance_acc\": {:.6}, \"mean_test_acc\": {:.6}, \"mean_mi_bc_bits\": {:.6}, \"max_mi_bc_bits\": {:.6}, \"max_abs_z\": {:.6}}}{}\n",
            agg.r, agg.chance_acc, agg.mean_test_acc, agg.mean_mi_bc_bits, agg.max_mi_bc_bits, agg.max_abs_z, comma
        ));
    }
    s.push_str("    ]\n");
    s.push_str("  },\n");

    s.push_str("  \"panel3_rows\": [\n");
    for (i, r) in p3.rows.iter().enumerate() {
        let comma = if i + 1 < p3.rows.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"order_n\": {}, \"gcd_n_pm1\": {}, \"rational_torsion_hits\": {}, \"divpoly_torsion_hits\": {}, \"r_divisible_targets_pass\": {}, \"r_divisible_targets_total\": {}, \"max_abs_z\": {:.6}, \"max_mi_bc_bits\": {:.6}, \"leaked_any\": {}}}{}\n",
            r.bits, r.p, r.a, r.b, r.order_n, r.gcd_n_pm1, r.rational_torsion_hits, r.divpoly_torsion_hits, r.r_divisible_targets_pass, r.r_divisible_targets_total, r.max_abs_z, r.max_mi_bc_bits, r.leaked_any, comma
        ));
    }
    s.push_str("  ],\n");

    // Panel 4 summary
    s.push_str("  \"panel4_summary\": {\n");
    s.push_str(&format!("    \"fp_star_crt_power_residue_mod420_o1_solved\": {},\n", p4.fp_star_primes_solved));
    s.push_str(&format!("    \"fp_star_crt_power_residue_mod420_o1_total\": {},\n", p4.fp_star_primes_total));
    s.push_str(&format!("    \"ec_3descent_5descent_tate_o1_solved\": {},\n", p4.descent_3_5_curves_solved));
    s.push_str(&format!("    \"ec_3descent_5descent_tate_o1_total\": {},\n", p4.descent_3_5_curves_total));
    s.push_str(&format!("    \"cold_ec_pollard_rho_w16_neg_verified\": {},\n", p4.rho_verified));
    s.push_str(&format!("    \"cold_ec_pollard_rho_w16_neg_total\": {},\n", p4.rho_total_targets));
    s.push_str(&format!("    \"cold_ec_pollard_rho_w16_neg_mean_s\": {:.6},\n", p4.rho_mean_s));
    s.push_str(&format!("    \"cold_ec_pollard_rho_w16_neg_ols_slope\": {:.6},\n", p4.rho_ols_log2_ops_vs_bits));
    s.push_str(&format!("    \"cold_ec_pollard_rho_w16_neg_state_bytes\": {},\n", p4.rho_state_bytes));
    s.push_str(&format!("    \"cold_ec_higher_reciprocity_probe_leaked\": {},\n", p4.cold_higher_reciprocity_leaked));
    s.push_str(&format!("    \"cold_ec_r_descent_quotient_probe_leaked\": {},\n", p4.cold_r_descent_quotient_leaked));
    s.push_str(&format!("    \"cold_curves_total\": {}\n", p4.cold_curves_total));
    s.push_str("  },\n");

    s.push_str("  \"panel4_rho_rows\": [\n");
    for (i, r) in p4.rho_rows.iter().enumerate() {
        let comma = if i + 1 < p4.rho_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"order_n\": {}, \"targets\": {}, \"verified\": {}, \"mean_group_ops\": {:.3}, \"mean_s_rho\": {:.6}, \"total_restarts\": {}, \"wall_ms\": {:.4}}}{}\n",
            r.bits, r.p, r.order_n, r.targets, r.verified, r.mean_group_ops, r.mean_s_rho, r.total_restarts, r.wall_ms, comma
        ));
    }
    s.push_str("  ]\n");
    s.push_str("}\n");
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_power_residue_crt_mod420() {
        let p = 4201u64; // 4200 = 10 * 420
        assert!(is_prime_u64(p));
        assert_eq!((p - 1) % 420, 0);
        let g = find_primitive_root(p);
        let mut ops = 0u64;
        let z3 = chi_r(g, 3, p, &mut ops);
        let z4 = chi_r(g, 4, p, &mut ops);
        let z5 = chi_r(g, 5, p, &mut ops);
        let z7 = chi_r(g, 7, p, &mut ops);
        for k in [1u64, 17, 419, 420, 421, 2025, 4199] {
            let h = pow_mod(g, k, p);
            let k3 = dlog_mu_r(z3, chi_r(h, 3, p, &mut ops), 3, p, &mut ops).unwrap();
            let k4 = dlog_mu_r(z4, chi_r(h, 4, p, &mut ops), 4, p, &mut ops).unwrap();
            let k5 = dlog_mu_r(z5, chi_r(h, 5, p, &mut ops), 5, p, &mut ops).unwrap();
            let k7 = dlog_mu_r(z7, chi_r(h, 7, p, &mut ops), 7, p, &mut ops).unwrap();
            assert_eq!(crt_mod_420(k4, k3, k5, k7), k % 420);
        }
    }

    #[test]
    fn test_gauss_and_eisenstein_reciprocity() {
        let g_primes = generate_primary_gaussian_primes(12, 17);
        assert_eq!(g_primes.len(), 12);
        for i in 0..g_primes.len() {
            assert!(g_primes[i].is_primary());
            for j in (i + 1)..g_primes.len() {
                assert!(verify_gauss_quartic_reciprocity(g_primes[i], g_primes[j]));
            }
        }
        let e_primes = generate_primary_eisenstein_primes(12, 19);
        assert_eq!(e_primes.len(), 12);
        for i in 0..e_primes.len() {
            assert!(e_primes[i].is_primary());
            for j in (i + 1)..e_primes.len() {
                assert!(verify_eisenstein_cubic_reciprocity(e_primes[i], e_primes[j]));
            }
        }
    }

    #[test]
    fn test_tate_2_3_5_descent_exactness() {
        for r in [2u64, 3, 5] {
            let sum = run_descent_order(r, &[12, 13], 12345 + r, 54321 + r, 25, 25);
            assert_eq!(sum.exact_recovered, sum.targets);
            assert_eq!(sum.hom_pairs_pass, sum.hom_pairs_total);
        }
    }

    #[test]
    fn test_divpoly_matches_torsion_on_cofactor_and_prime_curves() {
        let sum3 = run_descent_order(3, &[12], 7771, 7772, 10, 10);
        let row3 = &sum3.rows[0];
        let c3 = Curve {
            p: row3.p,
            a: row3.a,
            b: row3.b,
        };
        let mut rng = SplitMix64::new(999);
        assert!(has_fp_rational_r_torsion_via_divpoly(&c3, 3, &mut rng));

        let sum5 = run_descent_order(5, &[12], 8881, 8882, 10, 10);
        let row5 = &sum5.rows[0];
        let c5 = Curve {
            p: row5.p,
            a: row5.a,
            b: row5.b,
        };
        assert!(has_fp_rational_r_torsion_via_divpoly(&c5, 5, &mut rng));
    }

    #[test]
    fn test_pollard_rho_w16_neg_verified() {
        let mut rng = SplitMix64::new(4242);
        let mut used = HashSet::new();
        let p = sample_prime_congruent_1(13, 60, &mut rng, &mut used);
        let (curve, n, g) = loop {
            let a = rng.gen_range(1, p);
            let b = rng.gen_range(1, p);
            let c = Curve { p, a, b };
            if !c.is_smooth() {
                continue;
            }
            let ord = c.count_order(&mut rng);
            if is_prime_u64(ord) && ord > 100 {
                let pt = c.random_point(&mut rng);
                if pt != Point::Inf {
                    break (c, ord, pt);
                }
            }
        };
        for _ in 0..4 {
            let k = rng.gen_range(1, n);
            let q = curve.mul_scalar(k, g);
            let res = pollard_rho_w16_neg(&curve, g, q, n, &mut rng);
            assert!(res.verified);
            assert_eq!(res.k_recovered, k);
        }
    }
}
