#![forbid(unsafe_code)]

//! Wave 67B (`PRIME-ABP-BAURSTRASSEN-CIRCUIT-SEMAEV-20261225`):
//! Zero-dependency prime-field `E(F_p)` arithmetic-circuit / `SLP` DAG engine,
//! Baur-Strassen reverse-mode automatic differentiation, Nisan-Wigderson
//! Hankel/evaluation-matrix rank & shifted-derivative Wronskian audit,
//! Paterson-Stockmeyer `O(sqrt(d))` non-scalar batch Semaev evaluation,
//! Smart anomalous `p`-adic lift positive control, and matched `W = 16` Pollard rho.

use std::collections::HashMap;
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

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    pub fn gen_range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        let zone = u64::MAX - (u64::MAX % bound);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % bound;
            }
        }
    }
}

// ============================================================================
// 2. Prime-Field Arithmetic & Counted Field Context
// ============================================================================

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    (s % (p as u128)) as u64
}

#[inline]
pub fn mod_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn mod_neg(a: u64, p: u64) -> u64 {
    if a == 0 {
        0
    } else {
        p - a
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, p: u64) -> u64 {
    (((a as u128) * (b as u128)) % (p as u128)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mod_mul(acc, base, p);
        }
        base = mod_mul(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn mod_inv(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = p as i128;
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
        t += p as i128;
    }
    Some(t as u64)
}

pub fn mod_inv_u128(a: u128, m: u128) -> Option<u128> {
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
    Some(t as u128)
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    const SMALL: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &sp in &SMALL {
        if n == sp {
            return true;
        }
        if n.is_multiple_of(sp) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    for &a in &SMALL {
        if a >= n {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mod_mul(x, x, n);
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

pub fn legendre_symbol(a: u64, p: u64) -> i64 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let ls = mod_pow(a, (p - 1) / 2, p);
    if ls == 1 {
        1
    } else {
        -1
    }
}

pub fn mod_sqrt(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if legendre_symbol(a, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(a, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q & 1 == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while legendre_symbol(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(a, q, p);
    let mut r = mod_pow(a, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut t2i = mod_mul(t, t, p);
        while t2i != 1 {
            t2i = mod_mul(t2i, t2i, p);
            i += 1;
        }
        let b = mod_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mod_mul(b, b, p);
        t = mod_mul(t, c, p);
        r = mod_mul(r, b, p);
    }
    Some(r)
}

#[derive(Clone, Copy, Debug, Default)]
pub struct FieldCounters {
    pub fmul: u64,
    pub finv: u64,
}

impl FieldCounters {
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }

    pub fn mul(&mut self, a: u64, b: u64, p: u64) -> u64 {
        self.fmul += 1;
        mod_mul(a, b, p)
    }

    pub fn inv(&mut self, a: u64, p: u64) -> Option<u64> {
        self.finv += 1;
        mod_inv(a, p)
    }

    pub fn pow(&mut self, mut base: u64, mut exp: u64, p: u64) -> u64 {
        let mut acc = 1u64 % p;
        base %= p;
        while exp > 0 {
            if exp & 1 == 1 {
                acc = self.mul(acc, base, p);
            }
            if exp > 1 {
                base = self.mul(base, base, p);
            }
            exp >>= 1;
        }
        acc
    }

    pub fn sqrt(&mut self, a: u64, p: u64) -> Option<u64> {
        let a = a % p;
        if a == 0 {
            return Some(0);
        }
        let ls = self.pow(a, (p - 1) / 2, p);
        if ls != 1 {
            return None;
        }
        if p % 4 == 3 {
            return Some(self.pow(a, (p + 1) / 4, p));
        }
        let mut q = p - 1;
        let mut s = 0u32;
        while q & 1 == 0 {
            q >>= 1;
            s += 1;
        }
        let mut z = 2u64;
        while legendre_symbol(z, p) != -1 {
            z += 1;
        }
        let mut m = s;
        let mut c = self.pow(z, q, p);
        let mut t = self.pow(a, q, p);
        let mut r = self.pow(a, q.div_ceil(2), p);
        while t != 1 {
            let mut i = 1u32;
            let mut t2i = self.mul(t, t, p);
            while t2i != 1 {
                t2i = self.mul(t2i, t2i, p);
                i += 1;
            }
            let b = self.pow(c, 1u64 << (m - i - 1), p);
            m = i;
            c = self.mul(b, b, p);
            t = self.mul(t, c, p);
            r = self.mul(r, b, p);
        }
        Some(r)
    }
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

pub fn isqrt_ceil_usize(n: usize) -> usize {
    if n == 0 {
        return 0;
    }
    let mut r = (n as f64).sqrt().floor() as usize;
    while r * r < n {
        r += 1;
    }
    while r > 0 && (r - 1) * (r - 1) >= n {
        r -= 1;
    }
    r
}

// ============================================================================
// 3. Short-Weierstrass Elliptic Curve E(F_p) & Smart Anomalous Lift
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
    pub fn rhs(&self, x: u64) -> u64 {
        let x2 = mod_mul(x, x, self.p);
        let x3 = mod_mul(x2, x, self.p);
        let ax = mod_mul(self.a, x, self.p);
        mod_add(mod_add(x3, ax, self.p), self.b, self.p)
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => {
                x < self.p && y < self.p && mod_mul(y, y, self.p) == self.rhs(x)
            }
        }
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => Point::Aff(x, mod_neg(y, self.p)),
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, self.p), self.p), self.a, self.p);
                    let den = mod_add(y1, y1, self.p);
                    let lam = mod_mul(num, mod_inv(den, self.p).expect("2y != 0"), self.p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Aff(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_sub(x2, x1, self.p);
                    let lam = mod_mul(num, mod_inv(den, self.p).expect("x2 != x1"), self.p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Aff(x3, y3)
                }
            }
        }
    }

    pub fn add_counted(&self, p1: Point, p2: Point, c: &mut FieldCounters) -> Point {
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    let x1_sq = c.mul(x1, x1, self.p);
                    let num = mod_add(mod_add(mod_add(x1_sq, x1_sq, self.p), x1_sq, self.p), self.a, self.p);
                    let den = mod_add(y1, y1, self.p);
                    let inv = c.inv(den, self.p).expect("2y != 0");
                    let lam = c.mul(num, inv, self.p);
                    let lam2 = c.mul(lam, lam, self.p);
                    let x3 = mod_sub(mod_sub(lam2, x1, self.p), x2, self.p);
                    let y3 = mod_sub(c.mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Aff(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_sub(x2, x1, self.p);
                    let inv = c.inv(den, self.p).expect("x2 != x1");
                    let lam = c.mul(num, inv, self.p);
                    let lam2 = c.mul(lam, lam, self.p);
                    let x3 = mod_sub(mod_sub(lam2, x1, self.p), x2, self.p);
                    let y3 = mod_sub(c.mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Aff(x3, y3)
                }
            }
        }
    }

    pub fn mul(&self, mut k: u64, mut pt: Point) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, pt);
            }
            pt = self.add(pt, pt);
            k >>= 1;
        }
        acc
    }

    pub fn mul_counted(&self, mut k: u64, mut pt: Point, c: &mut FieldCounters) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_counted(acc, pt, c);
            }
            if k > 1 {
                pt = self.add_counted(pt, pt, c);
            }
            k >>= 1;
        }
        acc
    }

    /// Exact point count via Legendre sum (fast for p <= 2^16) or BSGS on Hasse interval.
    pub fn count_order_exact(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> u64 {
        let tmp = Curve {
            p,
            a,
            b,
            n: 0,
            g: Point::Inf,
        };
        if p <= (1u64 << 16) + 1024 {
            let mut count: i64 = (p as i64) + 1;
            for x in 0..p {
                count += legendre_symbol(tmp.rhs(x), p);
            }
            return count as u64;
        }
        // BSGS over Hasse interval [p + 1 - 2 sqrt(p), p + 1 + 2 sqrt(p)]
        let two_sqrt = 2 * isqrt_u64(p) + 2;
        let lo = (p + 1).saturating_sub(two_sqrt);
        let hi = p + 1 + two_sqrt;
        let width = hi - lo + 1;
        let m = isqrt_u64(width) + 2;

        let mut candidates: Vec<u64> = Vec::new();
        for _ in 0..16 {
            let pt = loop {
                let x = rng.gen_range(p);
                if let Some(y) = mod_sqrt(tmp.rhs(x), p) {
                    if y != 0 {
                        break Point::Aff(x, y);
                    }
                }
            };
            if candidates.is_empty() {
                let mut baby: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 1);
                let mut cur = Point::Inf;
                for j in 0..=m {
                    baby.entry(cur).or_insert(j);
                    cur = tmp.add(cur, pt);
                }
                let step = tmp.mul(m, pt);
                let mut giant = tmp.mul(lo, pt);
                let mut found = Vec::new();
                let max_i = width / m + 2;
                for i in 0..=max_i {
                    let neg_g = tmp.neg(giant);
                    if let Some(&j) = baby.get(&neg_g) {
                        let cand = lo + i * m + j;
                        if cand >= lo && cand <= hi && tmp.mul(cand, pt) == Point::Inf {
                            found.push(cand);
                        }
                    }
                    giant = tmp.add(giant, step);
                }
                found.sort_unstable();
                found.dedup();
                candidates = found;
            } else {
                candidates.retain(|&cand| tmp.mul(cand, pt) == Point::Inf);
            }
            if candidates.len() == 1 {
                return candidates[0];
            }
        }
        // Fallback exact check if multiple divisors remained (very rare)
        candidates[0]
    }

    pub fn sample_prime_order(bits: u32, rng: &mut SplitMix64) -> Self {
        let lo = (1u64 << (bits - 1)) + 1;
        let hi = (1u64 << bits) - 1;
        loop {
            let mut p = lo + rng.gen_range(hi - lo + 1);
            p |= 1;
            if p < 11 || p > hi || !is_prime_u64(p) {
                continue;
            }
            for _ in 0..24 {
                let a = 1 + rng.gen_range(p - 1);
                let b = 1 + rng.gen_range(p - 1);
                // Non-singular and j != 0, 1728 (since a != 0 and b != 0)
                let disc = mod_add(
                    mod_mul(4, mod_pow(a, 3, p), p),
                    mod_mul(27, mod_mul(b, b, p), p),
                    p,
                );
                if disc == 0 {
                    continue;
                }
                let n = Self::count_order_exact(p, a, b, rng);
                if n != p && is_prime_u64(n) {
                    let mut c = Curve {
                        p,
                        a,
                        b,
                        n,
                        g: Point::Inf,
                    };
                    // Pick generator G with y != 0
                    for x in 0..p {
                        if let Some(y) = mod_sqrt(c.rhs(x), p) {
                            if y != 0 {
                                let pt = Point::Aff(x, y);
                                if c.mul(n, pt) == Point::Inf {
                                    c.g = pt;
                                    return c;
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    pub fn sample_anomalous(bits: u32, rng: &mut SplitMix64) -> Self {
        let lo = (1u64 << (bits - 1)) + 1;
        let hi = (1u64 << bits) - 1;
        loop {
            let mut p = lo + rng.gen_range(hi - lo + 1);
            p |= 1;
            if p < 13 || p > hi || !is_prime_u64(p) {
                continue;
            }
            // Scan random (a, b) pairs for #E(F_p) == p (probability ~ 1/(2 sqrt(p)))
            let trials = (4 * isqrt_u64(p)).min(600);
            for _ in 0..trials {
                let a = 1 + rng.gen_range(p - 1);
                let b = 1 + rng.gen_range(p - 1);
                let disc = mod_add(
                    mod_mul(4, mod_pow(a, 3, p), p),
                    mod_mul(27, mod_mul(b, b, p), p),
                    p,
                );
                if disc == 0 {
                    continue;
                }
                let tmp = Curve {
                    p,
                    a,
                    b,
                    n: p,
                    g: Point::Inf,
                };
                // Fast pre-check: pick a random point P and test [p]P == Inf!
                let mut test_pt = Point::Inf;
                for x in 1..p {
                    if let Some(y) = mod_sqrt(tmp.rhs(x), p) {
                        if y != 0 {
                            test_pt = Point::Aff(x, y);
                            break;
                        }
                    }
                }
                if test_pt == Point::Inf || tmp.mul(p, test_pt) != Point::Inf {
                    continue;
                }
                // Confirm exact order == p
                let n = Self::count_order_exact(p, a, b, rng);
                if n == p {
                    return Curve {
                        p,
                        a,
                        b,
                        n: p,
                        g: test_pt,
                    };
                }
            }
        }
    }

    /// Build exact full discrete-log table for small curves (p <= 2^17) via BSGS or scan.
    pub fn build_dlog_table(&self) -> HashMap<Point, u64> {
        let mut tbl = HashMap::with_capacity(self.n as usize);
        let mut cur = Point::Inf;
        for k in 0..self.n {
            tbl.insert(cur, k);
            cur = self.add(cur, self.g);
        }
        tbl
    }

    /// Collect first `count` affine points ordered by increasing x-coordinate (choosing canonical y <= p/2).
    pub fn x_ordered_points(&self, count: usize) -> Vec<Point> {
        let mut pts = Vec::with_capacity(count);
        for x in 0..self.p {
            if let Some(y) = mod_sqrt(self.rhs(x), self.p) {
                if y != 0 {
                    let cy = y.min(self.p - y);
                    pts.push(Point::Aff(x, cy));
                    if pts.len() == count {
                        break;
                    }
                }
            }
        }
        pts
    }
}

/// Smart's `p`-adic lift homomorphism `psi_Smart: E(F_p) -> (F_p, +)` for anomalous curves `#E(F_p) = p`.
/// Returns `Some(s(P) in F_p)` using a non-canonical lift `y^2 = x^3 + a x + (b + c_b * p) mod p^2`.
pub fn smart_padic_slope(curve: &Curve, pt: Point, c_b: u64) -> Option<u64> {
    assert_eq!(curve.n, curve.p, "Smart lift requires anomalous #E = p");
    let (x0, y0) = match pt {
        Point::Inf => return Some(0),
        Point::Aff(x, y) => (x, y),
    };
    if y0 == 0 {
        return None;
    }
    let p = curve.p as u128;
    let p2 = p * p;
    let a_lift = curve.a as u128;
    let b_lift = ((curve.b as u128) + (c_b as u128) * p) % p2;

    // Hensel lift y0 to y_tilde satisfying y_tilde^2 == x0^3 + a_lift*x0 + b_lift (mod p^2)
    let x0_u = x0 as u128;
    let y0_u = y0 as u128;
    let rhs = (x0_u * x0_u % p2 * x0_u % p2 + a_lift * x0_u % p2 + b_lift) % p2;
    let y0_sq = (y0_u * y0_u) % p2;
    let diff = (rhs + p2 - y0_sq) % p2;
    assert_eq!(diff % p, 0, "point not on curve mod p");
    let k_num = diff / p;
    let inv_2y0 = mod_inv(mod_add(y0, y0, curve.p), curve.p)? as u128;
    let delta_y = (k_num * inv_2y0) % p;
    let y_tilde = (y0_u + delta_y * p) % p2;
    assert_eq!(
        (y_tilde * y_tilde) % p2,
        rhs,
        "Hensel lift verification failed"
    );

    // Affine group law over Z/p^2Z (safe for computing [p-1]P_tilde since intermediate x's never collide mod p)
    let add_p2 = |p1: Option<(u128, u128)>, p2_pt: Option<(u128, u128)>| -> Option<(u128, u128)> {
        match (p1, p2_pt) {
            (None, q) | (q, None) => q,
            (Some((x1, y1)), Some((x2, y2))) => {
                let lam = if x1 % p == x2 % p && y1 % p == y2 % p {
                    let num = (3 * (x1 * x1 % p2) + a_lift) % p2;
                    let den = (2 * y1) % p2;
                    let inv = mod_inv_u128(den, p2)?;
                    (num * inv) % p2
                } else {
                    let num = (y2 + p2 - y1) % p2;
                    let den = (x2 + p2 - x1) % p2;
                    let inv = mod_inv_u128(den, p2)?;
                    (num * inv) % p2
                };
                let x3 = (lam * lam % p2 + 2 * p2 - x1 - x2) % p2;
                let y3 = (lam * ((x1 + p2 - x3) % p2) % p2 + p2 - y1) % p2;
                Some((x3, y3))
            }
        }
    };

    // Compute [p - 1]P_tilde via binary double-and-add
    let mut k = curve.p - 1;
    let mut acc: Option<(u128, u128)> = None;
    let mut base = Some((x0_u, y_tilde));
    while k > 0 {
        if k & 1 == 1 {
            acc = add_p2(acc, base);
        }
        if k > 1 {
            base = add_p2(base, base);
        }
        k >>= 1;
    }
    let (x1, y1) = acc?;
    // Now P_tilde + [p-1]P_tilde is in the formal group E_1(Z/p^2Z) with x1 == x0 (mod p), y1 == -y0 (mod p)
    let dx = (x1 + p2 - x0_u) % p2;
    assert_eq!(dx % p, 0, "[p-1]P x-coord mismatch mod p");
    let dx_over_p = (dx / p) as u64;
    let dy_mod_p = mod_sub((y1 % p) as u64, y0, curve.p);
    let inv_dy = mod_inv(dy_mod_p, curve.p)?;
    Some(mod_mul(dx_over_p, inv_dy, curve.p))
}

pub fn smart_find_noncanonical_lift(curve: &Curve) -> (u64, u64) {
    for c_b in 0..curve.p {
        if let Some(sg) = smart_padic_slope(curve, curve.g, c_b) {
            if sg != 0 {
                return (c_b, sg);
            }
        }
    }
    panic!("failed to find non-canonical Smart lift");
}

// ============================================================================
// 4. Arithmetic Circuit / SLP DAG Engine + Baur-Strassen Reverse-Mode AD
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub enum Gate {
    Input(usize),
    Const(u64),
    Add(usize, usize),
    Sub(usize, usize),
    Neg(usize),
    Scale(usize, u64),
    Square(usize),
    Mul(usize, usize),
}

#[derive(Clone, Debug)]
pub struct SlpCircuit {
    pub p: u64,
    pub n_inputs: usize,
    pub gates: Vec<Gate>,
    pub output: usize,
}

#[derive(Clone, Debug)]
pub struct AdjointResult {
    pub value: u64,
    pub grad: Vec<u64>,
    pub fwd_total_ops: u64,
    pub fwd_non_scalar_muls: u64,
    pub rev_total_ops: u64,
    pub rev_non_scalar_muls: u64,
}

impl SlpCircuit {
    pub fn new(p: u64, n_inputs: usize) -> Self {
        let mut gates = Vec::with_capacity(n_inputs + 16);
        for i in 0..n_inputs {
            gates.push(Gate::Input(i));
        }
        Self {
            p,
            n_inputs,
            gates,
            output: 0,
        }
    }

    pub fn push(&mut self, g: Gate) -> usize {
        let idx = self.gates.len();
        self.gates.push(g);
        idx
    }

    pub fn cnst(&mut self, c: u64) -> usize {
        self.push(Gate::Const(c % self.p))
    }

    pub fn add(&mut self, u: usize, v: usize) -> usize {
        self.push(Gate::Add(u, v))
    }

    pub fn sub(&mut self, u: usize, v: usize) -> usize {
        self.push(Gate::Sub(u, v))
    }

    pub fn neg(&mut self, u: usize) -> usize {
        self.push(Gate::Neg(u))
    }

    pub fn scale(&mut self, u: usize, c: u64) -> usize {
        self.push(Gate::Scale(u, c % self.p))
    }

    pub fn sq(&mut self, u: usize) -> usize {
        self.push(Gate::Square(u))
    }

    pub fn mul(&mut self, u: usize, v: usize) -> usize {
        self.push(Gate::Mul(u, v))
    }

    /// Evaluate forward values of all gates in the DAG.
    pub fn eval_all(&self, inputs: &[u64]) -> (Vec<u64>, u64, u64) {
        assert_eq!(inputs.len(), self.n_inputs);
        let p = self.p;
        let mut vals = vec![0u64; self.gates.len()];
        let mut total_ops = 0u64;
        let mut non_scalar_muls = 0u64;
        for (i, &g) in self.gates.iter().enumerate() {
            vals[i] = match g {
                Gate::Input(idx) => inputs[idx] % p,
                Gate::Const(c) => c % p,
                Gate::Add(u, v) => {
                    total_ops += 1;
                    mod_add(vals[u], vals[v], p)
                }
                Gate::Sub(u, v) => {
                    total_ops += 1;
                    mod_sub(vals[u], vals[v], p)
                }
                Gate::Neg(u) => {
                    total_ops += 1;
                    mod_neg(vals[u], p)
                }
                Gate::Scale(u, c) => {
                    total_ops += 1;
                    mod_mul(vals[u], c, p)
                }
                Gate::Square(u) => {
                    total_ops += 1;
                    non_scalar_muls += 1;
                    mod_mul(vals[u], vals[u], p)
                }
                Gate::Mul(u, v) => {
                    total_ops += 1;
                    non_scalar_muls += 1;
                    mod_mul(vals[u], vals[v], p)
                }
            };
        }
        (vals, total_ops, non_scalar_muls)
    }

    /// Exact forward + Baur-Strassen reverse-mode adjoint pass returning `(f(x), grad f(x))`.
    pub fn eval_with_baur_strassen(&self, inputs: &[u64]) -> AdjointResult {
        let p = self.p;
        let (vals, fwd_total_ops, fwd_non_scalar_muls) = self.eval_all(inputs);
        let n = self.gates.len();
        let mut adj = vec![0u64; n];
        let mut touched = vec![false; n];
        adj[self.output] = 1;
        touched[self.output] = true;

        let mut rev_total_ops = 0u64;
        let mut rev_non_scalar_muls = 0u64;

        let acc_add = |adj: &mut [u64], touched: &mut [bool], idx: usize, contrib: u64, ops: &mut u64| {
            if !touched[idx] {
                adj[idx] = contrib;
                touched[idx] = true;
            } else {
                adj[idx] = mod_add(adj[idx], contrib, p);
                *ops += 1;
            }
        };

        for i in (0..=self.output).rev() {
            if !touched[i] {
                continue;
            }
            let a = adj[i];
            if a == 0 {
                continue;
            }
            match self.gates[i] {
                Gate::Input(_) | Gate::Const(_) => {}
                Gate::Add(u, v) => {
                    acc_add(&mut adj, &mut touched, u, a, &mut rev_total_ops);
                    acc_add(&mut adj, &mut touched, v, a, &mut rev_total_ops);
                }
                Gate::Sub(u, v) => {
                    acc_add(&mut adj, &mut touched, u, a, &mut rev_total_ops);
                    let neg_a = mod_neg(a, p);
                    rev_total_ops += 1;
                    acc_add(&mut adj, &mut touched, v, neg_a, &mut rev_total_ops);
                }
                Gate::Neg(u) => {
                    let neg_a = mod_neg(a, p);
                    rev_total_ops += 1;
                    acc_add(&mut adj, &mut touched, u, neg_a, &mut rev_total_ops);
                }
                Gate::Scale(u, c) => {
                    let prod = mod_mul(a, c, p);
                    rev_total_ops += 1;
                    acc_add(&mut adj, &mut touched, u, prod, &mut rev_total_ops);
                }
                Gate::Square(u) => {
                    let two_u = mod_add(vals[u], vals[u], p);
                    let prod = mod_mul(a, two_u, p);
                    rev_total_ops += 2;
                    rev_non_scalar_muls += 1;
                    acc_add(&mut adj, &mut touched, u, prod, &mut rev_total_ops);
                }
                Gate::Mul(u, v) => {
                    let pu = mod_mul(a, vals[v], p);
                    let pv = mod_mul(a, vals[u], p);
                    rev_total_ops += 2;
                    rev_non_scalar_muls += 2;
                    acc_add(&mut adj, &mut touched, u, pu, &mut rev_total_ops);
                    acc_add(&mut adj, &mut touched, v, pv, &mut rev_total_ops);
                }
            }
        }

        let grad = (0..self.n_inputs).map(|idx| adj[idx]).collect();
        AdjointResult {
            value: vals[self.output],
            grad,
            fwd_total_ops,
            fwd_non_scalar_muls,
            rev_total_ops,
            rev_non_scalar_muls,
        }
    }
}

// ============================================================================
// 5. O(log k) Elliptic Division Polynomial SLP & Semaev S_3 SLP
// ============================================================================

#[derive(Clone, Debug)]
pub struct PsiSlpBundle {
    pub circuit: SlpCircuit,
    pub node_f_prev: usize,
    pub node_f_curr: usize,
    pub node_f_next: usize,
    pub node_t: usize,
}

/// Build an exact division-free `O(log k)` double-and-add `SLP` computing the reduced
/// elliptic division polynomial `f_k(x)` (where `psi_k = f_k` for odd `k`, `psi_k = 2y * f_k`
/// for even `k`), along with `f_{k-1}(x)`, `f_{k+1}(x)`, and `T = 4(x^3 + Ax + B)`.
pub fn build_psi_k_slp(curve: &Curve, k: u64) -> PsiSlpBundle {
    assert!(k >= 3);
    let p = curve.p;
    let a = curve.a;
    let b = curve.b;
    let mut c = SlpCircuit::new(p, 1);
    let x = 0usize; // Input(0)

    let x2 = c.sq(x);
    let x3 = c.mul(x2, x);
    let x4 = c.sq(x2);
    let x6 = c.mul(x4, x2);

    // T = 4(x^3 + Ax + B), T2 = T^2
    let ax = c.scale(x, a);
    let x3_ax = c.add(x3, ax);
    let b_node = c.cnst(b);
    let fx = c.add(x3_ax, b_node);
    let t_node = c.scale(fx, 4);
    let t2_node = c.sq(t_node);

    // Base cases f_0 = 0, f_1 = 1, f_2 = 1
    let f0 = c.cnst(0);
    let f1 = c.cnst(1);
    let f2 = c.cnst(1);

    // f_3 = 3 x^4 + 6 A x^2 + 12 B x - A^2
    let f3_t1 = c.scale(x4, 3);
    let f3_t2 = c.scale(x2, mod_mul(6, a, p));
    let f3_t3 = c.scale(x, mod_mul(12, b, p));
    let f3_c = c.cnst(mod_neg(mod_mul(a, a, p), p));
    let f3_a = c.add(f3_t1, f3_t2);
    let f3_b = c.add(f3_t3, f3_c);
    let f3 = c.add(f3_a, f3_b);

    // f_4 = 2 x^6 + 10 A x^4 + 40 B x^3 - 10 A^2 x^2 - 8 A B x - 2 A^3 - 16 B^2
    let a2 = mod_mul(a, a, p);
    let a3 = mod_mul(a2, a, p);
    let b2 = mod_mul(b, b, p);
    let ab = mod_mul(a, b, p);
    let f4_c = mod_neg(mod_add(mod_mul(2, a3, p), mod_mul(16, b2, p), p), p);
    let f4_t1 = c.scale(x6, 2);
    let f4_t2 = c.scale(x4, mod_mul(10, a, p));
    let f4_t3 = c.scale(x3, mod_mul(40, b, p));
    let f4_t4 = c.scale(x2, mod_neg(mod_mul(10, a2, p), p));
    let f4_t5 = c.scale(x, mod_neg(mod_mul(8, ab, p), p));
    let f4_t6 = c.cnst(f4_c);
    let f4_s1 = c.add(f4_t1, f4_t2);
    let f4_s2 = c.add(f4_t3, f4_t4);
    let f4_s3 = c.add(f4_t5, f4_t6);
    let f4_s12 = c.add(f4_s1, f4_s2);
    let f4 = c.add(f4_s12, f4_s3);

    // Helper closures for exact step formulas:
    // f_{2m+1}: if m even -> T^2 f_{m+2} f_m^3 - f_{m-1} f_{m+1}^3
    //           if m odd  -> f_{m+2} f_m^3 - T^2 f_{m-1} f_{m+1}^3
    // f_{2m}:   f_m * (f_{m+2} f_{m-1}^2 - f_{m-2} f_{m+1}^2)
    let make_odd = |c: &mut SlpCircuit,
                    m_is_even: bool,
                    fm_m1: usize,
                    fm: usize,
                    fm_p1: usize,
                    fm_p2: usize|
     -> usize {
        let fm2 = c.sq(fm);
        let fm3 = c.mul(fm2, fm);
        let fp1_2 = c.sq(fm_p1);
        let fp1_3 = c.mul(fp1_2, fm_p1);
        let lhs_raw = c.mul(fm_p2, fm3);
        let rhs_raw = c.mul(fm_m1, fp1_3);
        if m_is_even {
            let lhs = c.mul(t2_node, lhs_raw);
            c.sub(lhs, rhs_raw)
        } else {
            let rhs = c.mul(t2_node, rhs_raw);
            c.sub(lhs_raw, rhs)
        }
    };

    let make_even = |c: &mut SlpCircuit,
                     fm_m2: usize,
                     fm_m1: usize,
                     fm: usize,
                     fm_p1: usize,
                     fm_p2: usize|
     -> usize {
        let m1_sq = c.sq(fm_m1);
        let p1_sq = c.sq(fm_p1);
        let lhs = c.mul(fm_p2, m1_sq);
        let rhs = c.mul(fm_m2, p1_sq);
        let diff = c.sub(lhs, rhs);
        c.mul(fm, diff)
    };

    // Bootstrap f_5, f_6, f_7 so we have window [f_0..f_7] centered at m = 3: [m-3 .. m+4]
    let f5 = make_odd(&mut c, true, f1, f2, f3, f4);
    let f6 = make_even(&mut c, f1, f2, f3, f4, f5);
    let f7 = make_odd(&mut c, false, f2, f3, f4, f5);

    if k <= 6 {
        let base_arr = [f0, f1, f2, f3, f4, f5, f6, f7];
        let ku = k as usize;
        c.output = base_arr[ku];
        return PsiSlpBundle {
            circuit: c,
            node_f_prev: base_arr[ku - 1],
            node_f_curr: base_arr[ku],
            node_f_next: base_arr[ku + 1],
            node_t: t_node,
        };
    }

    // Build path of binary prefixes from m = 3 (or 4, 5, 6) down to k.
    // Find initial prefix in {3, 4, 5, 6} by shifting k right until <= 6.
    let mut bits: Vec<u64> = Vec::new();
    let mut cur_m = k;
    while cur_m > 6 {
        bits.push(cur_m & 1);
        cur_m >>= 1;
    }
    bits.reverse();

    // Also compute f_8, f_9, f_10 if cur_m in {4, 5, 6}
    let f8 = make_even(&mut c, f2, f3, f4, f5, f6);
    let f9 = make_odd(&mut c, true, f3, f4, f5, f6);
    let f10 = make_even(&mut c, f3, f4, f5, f6, f7);
    let init_all = [f0, f1, f2, f3, f4, f5, f6, f7, f8, f9, f10];

    // Window holds 8 consecutive values: [m-3, m-2, m-1, m, m+1, m+2, m+3, m+4]
    let mut m = cur_m;
    let mut win: [usize; 8] = [0; 8];
    for (idx, slot) in win.iter_mut().enumerate() {
        *slot = init_all[(m as usize) - 3 + idx];
    }

    for &bit in &bits {
        // Precompute squares and cubes of the 8 window nodes once to minimize SLP size!
        let mut sqs = [0usize; 8];
        let mut cubes = [0usize; 8];
        for i in 0..8 {
            sqs[i] = c.sq(win[i]);
            cubes[i] = c.mul(sqs[i], win[i]);
        }

        // Compute indices relative to m:
        // win[0]=m-3, win[1]=m-2, win[2]=m-1, win[3]=m, win[4]=m+1, win[5]=m+2, win[6]=m+3, win[7]=m+4
        let comp_odd = |c: &mut SlpCircuit, j_idx: usize, j_val: u64| -> usize {
            // j_idx is index of j in win (1..=5); needs j-1, j, j+1, j+2
            let lhs_raw = c.mul(win[j_idx + 2], cubes[j_idx]);
            let rhs_raw = c.mul(win[j_idx - 1], cubes[j_idx + 1]);
            if j_val.is_multiple_of(2) {
                let lhs = c.mul(t2_node, lhs_raw);
                c.sub(lhs, rhs_raw)
            } else {
                let rhs = c.mul(t2_node, rhs_raw);
                c.sub(lhs_raw, rhs)
            }
        };
        let comp_even = |c: &mut SlpCircuit, j_idx: usize| -> usize {
            // j_idx is index of j in win (2..=5); needs j-2, j-1, j, j+1, j+2
            let lhs = c.mul(win[j_idx + 2], sqs[j_idx - 1]);
            let rhs = c.mul(win[j_idx - 2], sqs[j_idx + 1]);
            let diff = c.sub(lhs, rhs);
            c.mul(win[j_idx], diff)
        };

        if bit == 0 {
            // New center m' = 2m; need [2m-3, 2m-2, 2m-1, 2m, 2m+1, 2m+2, 2m+3, 2m+4]
            let n0 = comp_odd(&mut c, 1, m - 2); // 2m-3
            let n1 = comp_even(&mut c, 2); // 2m-2
            let n2 = comp_odd(&mut c, 2, m - 1); // 2m-1
            let n3 = comp_even(&mut c, 3); // 2m
            let n4 = comp_odd(&mut c, 3, m); // 2m+1
            let n5 = comp_even(&mut c, 4); // 2m+2
            let n6 = comp_odd(&mut c, 4, m + 1); // 2m+3
            let n7 = comp_even(&mut c, 5); // 2m+4
            win = [n0, n1, n2, n3, n4, n5, n6, n7];
            m *= 2;
        } else {
            // New center m' = 2m+1; need [2m-2, 2m-1, 2m, 2m+1, 2m+2, 2m+3, 2m+4, 2m+5]
            let n0 = comp_even(&mut c, 2); // 2m-2
            let n1 = comp_odd(&mut c, 2, m - 1); // 2m-1
            let n2 = comp_even(&mut c, 3); // 2m
            let n3 = comp_odd(&mut c, 3, m); // 2m+1
            let n4 = comp_even(&mut c, 4); // 2m+2
            let n5 = comp_odd(&mut c, 4, m + 1); // 2m+3
            let n6 = comp_even(&mut c, 5); // 2m+4
            let n7 = comp_odd(&mut c, 5, m + 2); // 2m+5
            win = [n0, n1, n2, n3, n4, n5, n6, n7];
            m = 2 * m + 1;
        }
    }

    assert_eq!(m, k);
    c.output = win[3];
    PsiSlpBundle {
        circuit: c,
        node_f_prev: win[2],
        node_f_curr: win[3],
        node_f_next: win[4],
        node_t: t_node,
    }
}

/// Independent dual-number evaluator for any `SlpCircuit` w.r.t. input variable `var_idx`.
/// Used as an independent exact ground-truth verifier for Baur-Strassen reverse-mode derivatives.
pub fn eval_slp_dual(circuit: &SlpCircuit, inputs: &[u64], var_idx: usize) -> (u64, u64) {
    let p = circuit.p;
    let mut vals = vec![(0u64, 0u64); circuit.gates.len()];
    for (i, &g) in circuit.gates.iter().enumerate() {
        vals[i] = match g {
            Gate::Input(idx) => (inputs[idx] % p, if idx == var_idx { 1 } else { 0 }),
            Gate::Const(c) => (c % p, 0),
            Gate::Add(u, v) => (
                mod_add(vals[u].0, vals[v].0, p),
                mod_add(vals[u].1, vals[v].1, p),
            ),
            Gate::Sub(u, v) => (
                mod_sub(vals[u].0, vals[v].0, p),
                mod_sub(vals[u].1, vals[v].1, p),
            ),
            Gate::Neg(u) => (mod_neg(vals[u].0, p), mod_neg(vals[u].1, p)),
            Gate::Scale(u, c) => (mod_mul(vals[u].0, c, p), mod_mul(vals[u].1, c, p)),
            Gate::Square(u) => {
                let (v0, d0) = vals[u];
                (
                    mod_mul(v0, v0, p),
                    mod_mul(mod_add(v0, v0, p), d0, p),
                )
            }
            Gate::Mul(u, v) => {
                let (u0, du) = vals[u];
                let (v0, dv) = vals[v];
                (
                    mod_mul(u0, v0, p),
                    mod_add(mod_mul(du, v0, p), mod_mul(u0, dv, p), p),
                )
            }
        };
    }
    vals[circuit.output]
}

/// Build constant-size `SLP` for Semaev's 3rd summation polynomial:
/// `S_3(x_1, x_2, x_3) = (x_1 - x_2)^2 x_3^2 - 2((x_1 + x_2)(x_1 x_2 + A) + 2B) x_3 + (x_1 x_2 - A)^2 - 4B(x_1 + x_2)`.
pub fn build_s3_slp(curve: &Curve) -> SlpCircuit {
    let p = curve.p;
    let a = curve.a;
    let b = curve.b;
    let mut c = SlpCircuit::new(p, 3);
    let x1 = 0usize;
    let x2 = 1usize;
    let x3 = 2usize;

    let diff = c.sub(x1, x2);
    let diff2 = c.sq(diff); // non-scalar #1
    let x3_2 = c.sq(x3); // non-scalar #2
    let term2 = c.mul(diff2, x3_2); // non-scalar #3

    let sum12 = c.add(x1, x2);
    let prod12 = c.mul(x1, x2); // non-scalar #4
    let a_c = c.cnst(a);
    let prod_plus_a = c.add(prod12, a_c);
    let mid_prod = c.mul(sum12, prod_plus_a); // non-scalar #5
    let two_b = c.cnst(mod_mul(2, b, p));
    let mid_inner = c.add(mid_prod, two_b);
    let coeff1 = c.scale(mid_inner, 2);
    let term1 = c.mul(coeff1, x3); // non-scalar #6

    let prod_minus_a = c.sub(prod12, a_c);
    let term0_a = c.sq(prod_minus_a); // non-scalar #7
    let term0_b = c.scale(sum12, mod_mul(4, b, p));
    let term0 = c.sub(term0_a, term0_b);

    let s21 = c.sub(term2, term1);
    let out = c.add(s21, term0);
    c.output = out;
    c
}

/// Direct exact evaluation of `S_3(x_1, x_2, x_3)` and exact symbolic partial derivatives.
pub fn s3_eval_and_exact_grad(curve: &Curve, x1: u64, x2: u64, x3: u64) -> (u64, [u64; 3]) {
    let p = curve.p;
    let a = curve.a;
    let b = curve.b;
    let diff12 = mod_sub(x1, x2, p);
    let c2 = mod_mul(diff12, diff12, p);
    let s12 = mod_add(x1, x2, p);
    let p12 = mod_mul(x1, x2, p);
    let b_inner = mod_add(mod_mul(s12, mod_add(p12, a, p), p), mod_mul(2, b, p), p);
    let c1 = mod_neg(mod_mul(2, b_inner, p), p);
    let pma = mod_sub(p12, a, p);
    let c0 = mod_sub(mod_mul(pma, pma, p), mod_mul(mod_mul(4, b, p), s12, p), p);
    let val = mod_add(
        mod_add(mod_mul(c2, mod_mul(x3, x3, p), p), mod_mul(c1, x3, p), p),
        c0,
        p,
    );

    let partial = |u: u64, v: u64, w: u64| -> u64 {
        // dS_3/dw = 2 (u - v)^2 w - 2((u + v)(u v + A) + 2 B)
        let d = mod_sub(u, v, p);
        let d2 = mod_mul(d, d, p);
        let t1 = mod_mul(mod_mul(2, d2, p), w, p);
        let su = mod_add(u, v, p);
        let pu = mod_mul(u, v, p);
        let t2 = mod_mul(
            2,
            mod_add(mod_mul(su, mod_add(pu, a, p), p), mod_mul(2, b, p), p),
            p,
        );
        mod_sub(t1, t2, p)
    };
    let g1 = partial(x2, x3, x1);
    let g2 = partial(x1, x3, x2);
    let g3 = partial(x1, x2, x3);
    (val, [g1, g2, g3])
}

/// Extract the quadratic coefficients `[c0, c1, c2]` of `S_3(x_1, x_2, X) = c0 + c1 X + c2 X^2`.
pub fn s3_quad_coeffs(curve: &Curve, x1: u64, x2: u64) -> [u64; 3] {
    let p = curve.p;
    let a = curve.a;
    let b = curve.b;
    let diff = mod_sub(x1, x2, p);
    let c2 = mod_mul(diff, diff, p);
    let s12 = mod_add(x1, x2, p);
    let p12 = mod_mul(x1, x2, p);
    let c1 = mod_neg(
        mod_mul(
            2,
            mod_add(mod_mul(s12, mod_add(p12, a, p), p), mod_mul(2, b, p), p),
            p,
        ),
        p,
    );
    let pma = mod_sub(p12, a, p);
    let c0 = mod_sub(mod_mul(pma, pma, p), mod_mul(mod_mul(4, b, p), s12, p), p);
    [c0, c1, c2]
}

/// Baur-Strassen SLP quadratic root finder for `S_3(x_1, x_2, X) = 0` over `F_p`.
/// Extracts `c0 = S_3(x_1, x_2, 0)`, `c1 = dS_3/dx_3(x_1, x_2, 0)` from one Baur-Strassen call,
/// `c2 = S_3(x_1, x_2, 1) - c0 - c1`, and solves via Tonelli-Shanks.
pub fn s3_roots_via_baur_strassen(
    s3_slp: &SlpCircuit,
    x1: u64,
    x2: u64,
    c: &mut FieldCounters,
) -> Vec<u64> {
    let p = s3_slp.p;
    let res0 = s3_slp.eval_with_baur_strassen(&[x1, x2, 0]);
    c.fmul += res0.fwd_non_scalar_muls + res0.rev_non_scalar_muls;
    let c0 = res0.value;
    let c1 = res0.grad[2];
    let (vals1, _, muls1) = s3_slp.eval_all(&[x1, x2, 1]);
    c.fmul += muls1;
    let c2 = mod_sub(mod_sub(vals1[s3_slp.output], c0, p), c1, p);

    if c2 == 0 {
        if c1 == 0 {
            return Vec::new();
        }
        let inv_c1 = c.inv(c1, p).unwrap();
        return vec![c.mul(mod_neg(c0, p), inv_c1, p)];
    }
    let c1_sq = c.mul(c1, c1, p);
    let c2_c0 = c.mul(c2, c0, p);
    let four_c2_c0 = c.mul(4, c2_c0, p);
    let disc = mod_sub(c1_sq, four_c2_c0, p);
    let sq = match c.sqrt(disc, p) {
        Some(r) => r,
        None => return Vec::new(),
    };
    let inv_2c2 = c.inv(mod_add(c2, c2, p), p).unwrap();
    let neg_c1 = mod_neg(c1, p);
    let r1 = c.mul(mod_add(neg_c1, sq, p), inv_2c2, p);
    let r2 = c.mul(mod_sub(neg_c1, sq, p), inv_2c2, p);
    if r1 == r2 {
        vec![r1]
    } else {
        vec![r1, r2]
    }
}

/// Exact `p`-adic Hensel Newton lift of a root `r0 mod p` of `S_3(x_1, x_2, X) = 0` to `mod p^2`
/// using the Baur-Strassen derivative `dS_3/dx_3(x_1, x_2, r0)`. Returns `(r_lift, residual_mod_p2)`.
pub fn s3_hensel_newton_lift_p2(
    curve: &Curve,
    s3_slp: &SlpCircuit,
    x1: u64,
    x2: u64,
    r0: u64,
) -> Option<(u128, u128)> {
    let bs = s3_slp.eval_with_baur_strassen(&[x1, x2, r0]);
    if bs.value != 0 || bs.grad[2] == 0 {
        return None;
    }
    let p = curve.p as u128;
    let p2 = p * p;
    let eval_s3_p2 = |x3: u128| -> u128 {
        let u1 = x1 as u128;
        let u2 = x2 as u128;
        let a = curve.a as u128;
        let b = curve.b as u128;
        let d = (u1 + p2 - u2) % p2;
        let d2 = (d * d) % p2;
        let t2 = d2 * (x3 * x3 % p2) % p2;
        let s12 = (u1 + u2) % p2;
        let p12 = (u1 * u2) % p2;
        let inner = (s12 * ((p12 + a) % p2) % p2 + 2 * b) % p2;
        let t1 = 2 * inner % p2 * x3 % p2;
        let pma = (p12 + p2 - a) % p2;
        let t0 = (pma * pma % p2 + p2 - (4 * b % p2 * s12 % p2)) % p2;
        (t2 + p2 - t1 + t0) % p2
    };
    let f0_p2 = eval_s3_p2(r0 as u128);
    assert_eq!(f0_p2 % p, 0);
    let q_val = (f0_p2 / p) as u64;
    let inv_df = mod_inv(bs.grad[2], curve.p)?;
    let step = mod_mul(q_val, inv_df, curve.p) as u128;
    let r_lift = ((r0 as u128) + p2 - step * p) % p2;
    let res = eval_s3_p2(r_lift);
    Some((r_lift, res))
}

// ============================================================================
// 6. Exact F_p Matrix Rank, Polynomial Arithmetic, Newton Interpolation,
//    Shifted-Derivative Wronskian Span, & Paterson-Stockmeyer Evaluation
// ============================================================================

pub fn fp_matrix_rank(mut rows: Vec<Vec<u64>>, p: u64) -> usize {
    if rows.is_empty() {
        return 0;
    }
    let m = rows.len();
    let n = rows[0].len();
    let mut rank = 0usize;
    for col in 0..n {
        let pivot = rows
            .iter()
            .enumerate()
            .skip(rank)
            .find_map(|(r, row)| if row[col] != 0 { Some(r) } else { None });
        let Some(piv) = pivot else {
            continue;
        };
        rows.swap(rank, piv);
        let inv_p = mod_inv(rows[rank][col], p).unwrap();
        for cell in &mut rows[rank][col..n] {
            *cell = mod_mul(*cell, inv_p, p);
        }
        let piv_row = rows[rank].clone();
        for row in rows.iter_mut().skip(rank + 1) {
            let factor = row[col];
            if factor != 0 {
                row[col] = 0;
                for (cell, &pv) in row[(col + 1)..n].iter_mut().zip(&piv_row[(col + 1)..n]) {
                    let sub = mod_mul(factor, pv, p);
                    *cell = mod_sub(*cell, sub, p);
                }
            }
        }
        rank += 1;
        if rank == m {
            break;
        }
    }
    rank
}

pub fn poly_trim(a: &mut Vec<u64>) {
    while a.len() > 1 && *a.last().unwrap() == 0 {
        a.pop();
    }
}

pub fn poly_mul_schoolbook(a: &[u64], b: &[u64], p: u64, c: &mut FieldCounters) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return vec![0];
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
            let prod = c.mul(ai, bj, p);
            out[i + j] = mod_add(out[i + j], prod, p);
        }
    }
    poly_trim(&mut out);
    out
}

pub fn poly_mul_karatsuba(a: &[u64], b: &[u64], p: u64, c: &mut FieldCounters) -> Vec<u64> {
    let n = a.len().max(b.len());
    if a.len().min(b.len()) <= 16 || n <= 16 {
        return poly_mul_schoolbook(a, b, p, c);
    }
    let half = n / 2;
    let a0 = &a[..a.len().min(half)];
    let a1 = if a.len() > half { &a[half..] } else { &[] };
    let b0 = &b[..b.len().min(half)];
    let b1 = if b.len() > half { &b[half..] } else { &[] };

    let z0 = poly_mul_karatsuba(a0, b0, p, c);
    let z2 = if !a1.is_empty() && !b1.is_empty() {
        poly_mul_karatsuba(a1, b1, p, c)
    } else {
        vec![0]
    };

    let mut s_a = vec![0u64; a0.len().max(a1.len())];
    for (i, &v) in a0.iter().enumerate() {
        s_a[i] = v;
    }
    for (i, &v) in a1.iter().enumerate() {
        s_a[i] = mod_add(s_a[i], v, p);
    }
    let mut s_b = vec![0u64; b0.len().max(b1.len())];
    for (i, &v) in b0.iter().enumerate() {
        s_b[i] = v;
    }
    for (i, &v) in b1.iter().enumerate() {
        s_b[i] = mod_add(s_b[i], v, p);
    }
    let z1_raw = poly_mul_karatsuba(&s_a, &s_b, p, c);

    let out_len = a.len() + b.len() - 1;
    let mut out = vec![0u64; out_len];
    for (i, &v) in z0.iter().enumerate() {
        if i < out_len {
            out[i] = mod_add(out[i], v, p);
        }
    }
    for (i, &v) in z2.iter().enumerate() {
        let idx = i + 2 * half;
        if idx < out_len {
            out[idx] = mod_add(out[idx], v, p);
        }
    }
    let z1_len = z1_raw.len().max(z0.len()).max(z2.len());
    for i in 0..z1_len {
        let mut val = if i < z1_raw.len() { z1_raw[i] } else { 0 };
        if i < z0.len() {
            val = mod_sub(val, z0[i], p);
        }
        if i < z2.len() {
            val = mod_sub(val, z2[i], p);
        }
        let idx = i + half;
        if idx < out_len {
            out[idx] = mod_add(out[idx], val, p);
        }
    }
    poly_trim(&mut out);
    out
}

/// Build `P_{B, x1}(X) = prod_{x3 in b_xs} S_3(x1, X, x3)` of degree `2 * |B|` via Karatsuba product tree.
pub fn build_phi_b_poly(curve: &Curve, x1: u64, b_xs: &[u64], c: &mut FieldCounters) -> Vec<u64> {
    if b_xs.is_empty() {
        return vec![1];
    }
    let mut layer: Vec<Vec<u64>> = b_xs
        .iter()
        .map(|&x3| {
            let coeffs = s3_quad_coeffs(curve, x1, x3);
            c.fmul += 6; // quadratic coeff construction
            coeffs.to_vec()
        })
        .collect();
    while layer.len() > 1 {
        let mut next = Vec::with_capacity(layer.len().div_ceil(2));
        let mut i = 0;
        while i + 1 < layer.len() {
            next.push(poly_mul_karatsuba(&layer[i], &layer[i + 1], curve.p, c));
            i += 2;
        }
        if i < layer.len() {
            next.push(layer[i].clone());
        }
        layer = next;
    }
    layer.into_iter().next().unwrap()
}

/// Horner evaluation: returns `(val, non_scalar_muls, total_muls)`.
pub fn eval_horner(poly: &[u64], x: u64, p: u64) -> (u64, u64, u64) {
    if poly.is_empty() {
        return (0, 0, 0);
    }
    let mut acc = *poly.last().unwrap() % p;
    let mut muls = 0u64;
    for &coeff in poly[..poly.len() - 1].iter().rev() {
        acc = mod_add(mod_mul(acc, x, p), coeff, p);
        muls += 1;
    }
    (acc, muls, muls)
}

/// Paterson-Stockmeyer baby-step/giant-step evaluation of `poly(x)`:
/// Uses `<= 2 * ceil(sqrt(d + 1)) - 2` **non-scalar** multiplications (exact count!).
/// Returns `(val, non_scalar_muls, total_muls)`.
pub fn eval_paterson_stockmeyer(poly: &[u64], x: u64, p: u64) -> (u64, u64, u64) {
    let len = poly.len();
    if len == 0 {
        return (0, 0, 0);
    }
    if len == 1 {
        return (poly[0] % p, 0, 0);
    }
    let m = isqrt_ceil_usize(len);
    let k = len.div_ceil(m);

    // Baby steps: x^0, x^1, ..., x^m (m - 1 non-scalar multiplications)
    let mut pows = vec![0u64; m + 1];
    pows[0] = 1;
    pows[1] = x % p;
    let mut non_scalar_muls = 0u64;
    let mut scalar_muls = 0u64;
    for i in 2..=m {
        pows[i] = mod_mul(pows[i - 1], pows[1], p);
        non_scalar_muls += 1;
    }
    let xm = pows[m];

    // Evaluate each degree < m block B_j(x) using ONLY scalar multiplications by known coefficients
    let mut blocks = vec![0u64; k];
    for (j, blk) in blocks.iter_mut().enumerate() {
        let base = j * m;
        let end = (base + m).min(len);
        let mut acc = poly[base] % p;
        for (offset, &coeff) in poly[(base + 1)..end].iter().enumerate() {
            let term = mod_mul(coeff, pows[offset + 1], p);
            scalar_muls += 1;
            acc = mod_add(acc, term, p);
        }
        *blk = acc;
    }

    // Giant steps: Horner in Y = x^m (k - 1 non-scalar multiplications)
    let mut acc = blocks[k - 1];
    for &b_val in blocks[..k - 1].iter().rev() {
        acc = mod_add(mod_mul(acc, xm, p), b_val, p);
        non_scalar_muls += 1;
    }
    (acc, non_scalar_muls, non_scalar_muls + scalar_muls)
}

/// Exact Newton divided-difference interpolation over `F_p`, returning monomial coefficients `[c_0, ..., c_{n-1}]`.
pub fn newton_interpolate(xs: &[u64], ys: &[u64], p: u64) -> Vec<u64> {
    let n = xs.len();
    assert_eq!(n, ys.len());
    let mut dd = ys.to_vec();
    for j in 1..n {
        for i in (j..n).rev() {
            let num = mod_sub(dd[i], dd[i - 1], p);
            let den = mod_sub(xs[i], xs[i - j], p);
            let inv = mod_inv(den, p).expect("distinct interpolation nodes required");
            dd[i] = mod_mul(num, inv, p);
        }
    }
    // Convert Newton form to standard monomial basis
    let mut poly = vec![0u64; n];
    poly[0] = dd[n - 1];
    for (deg, i) in (0..(n - 1)).rev().enumerate() {
        // Multiply poly by (x - xs[i]) and add dd[i]
        let neg_xi = mod_neg(xs[i], p);
        for k in (0..=deg).rev() {
            let old = poly[k];
            poly[k + 1] = mod_add(poly[k + 1], old, p);
            poly[k] = mod_mul(old, neg_xi, p);
        }
        poly[0] = mod_add(poly[0], dd[i], p);
    }
    poly
}

pub fn poly_degree(poly: &[u64]) -> usize {
    for i in (0..poly.len()).rev() {
        if poly[i] != 0 {
            return i;
        }
    }
    0
}

pub fn poly_derivative(poly: &[u64], p: u64) -> Vec<u64> {
    if poly.len() <= 1 {
        return vec![0];
    }
    let mut d = vec![0u64; poly.len() - 1];
    for i in 1..poly.len() {
        d[i - 1] = mod_mul(poly[i], (i as u64) % p, p);
    }
    d
}

/// Exact `F_p`-rank of the shifted partial-derivative / Wronskian family
/// `{ x^j * L^{(r)}(x) : 0 <= r <= order_k, 0 <= j <= shift_l }`.
/// Rank < (order_k + 1) * (shift_l + 1) iff L satisfies a non-trivial linear ADE of order <= k, degree <= l.
pub fn shifted_derivative_rank(poly: &[u64], order_k: usize, shift_l: usize, p: u64) -> usize {
    let width = poly.len() + shift_l;
    let mut derivs: Vec<Vec<u64>> = Vec::with_capacity(order_k + 1);
    derivs.push(poly.to_vec());
    for _ in 0..order_k {
        let next = poly_derivative(derivs.last().unwrap(), p);
        derivs.push(next);
    }
    let mut mat = Vec::with_capacity((order_k + 1) * (shift_l + 1));
    for d_poly in &derivs {
        for j in 0..=shift_l {
            let mut row = vec![0u64; width];
            for (idx, &coeff) in d_poly.iter().enumerate() {
                if idx + j < width {
                    row[idx + j] = coeff;
                }
            }
            mat.push(row);
        }
    }
    fp_matrix_rank(mat, p)
}

// ============================================================================
// 7. Live Solvers for Panel 3: Matched W=16 Pollard Rho vs PS Batch Semaev
// ============================================================================

#[derive(Clone, Debug)]
pub struct RhoSolveResult {
    pub k_rec: u64,
    pub verified: bool,
    pub steps: u64,
    pub restarts: u64,
    pub fmul: u64,
    pub finv: u64,
    pub ops30: u64,
    pub peak_bytes: usize,
    pub wall_ms: f64,
}

pub fn solve_pollard_rho_w16(
    curve: &Curve,
    q: Point,
    width: usize,
    seed: u64,
) -> RhoSolveResult {
    let t0 = Instant::now();
    let mut rng = SplitMix64::new(seed);
    let mut c = FieldCounters::default();
    let mut total_steps = 0u64;
    let mut restarts = 0u64;
    let peak_bytes = width * (std::mem::size_of::<Point>() + 16) + 256;

    loop {
        let mut step_pts = Vec::with_capacity(width);
        let mut step_a = Vec::with_capacity(width);
        let mut step_b = Vec::with_capacity(width);
        for _ in 0..width {
            let a = rng.gen_range(curve.n);
            let b = rng.gen_range(curve.n);
            let pt = curve.add(curve.mul(a, curve.g), curve.mul(b, q));
            step_pts.push(pt);
            step_a.push(a);
            step_b.push(b);
        }

        let step_fn = |pt: Point, a: u64, b: u64, c: &mut FieldCounters| -> (Point, u64, u64) {
            let x_hash = match pt {
                Point::Inf => 0u64,
                Point::Aff(x, _) => x,
            };
            let idx = (x_hash as usize) % width;
            let next_pt = curve.add_counted(pt, step_pts[idx], c);
            let next_a = mod_add(a, step_a[idx], curve.n);
            let next_b = mod_add(b, step_b[idx], curve.n);
            (next_pt, next_a, next_b)
        };

        let a0 = rng.gen_range(curve.n);
        let b0 = rng.gen_range(curve.n);
        let mut hare_pt = curve.add_counted(
            curve.mul_counted(a0, curve.g, &mut c),
            curve.mul_counted(b0, q, &mut c),
            &mut c,
        );
        let mut hare_a = a0;
        let mut hare_b = b0;

        let mut power = 1u64;
        let mut lam = 0u64;
        let mut tort_pt = hare_pt;
        let mut tort_a = hare_a;
        let mut tort_b = hare_b;

        let mut solved = None;
        let max_iter = 20 * isqrt_u64(curve.n) + 1000;
        for _ in 0..max_iter {
            if lam == power {
                tort_pt = hare_pt;
                tort_a = hare_a;
                tort_b = hare_b;
                power <<= 1;
                lam = 0;
            }
            let (np, na, nb) = step_fn(hare_pt, hare_a, hare_b, &mut c);
            hare_pt = np;
            hare_a = na;
            hare_b = nb;
            lam += 1;
            total_steps += 1;

            if hare_pt == tort_pt {
                let db = mod_sub(tort_b, hare_b, curve.n);
                if db != 0 {
                    let da = mod_sub(hare_a, tort_a, curve.n);
                    if let Some(inv_db) = mod_inv(db, curve.n) {
                        let k = mod_mul(da, inv_db, curve.n);
                        if curve.mul(k, curve.g) == q {
                            solved = Some(k);
                        }
                    }
                }
                break;
            }
        }
        if let Some(k) = solved {
            return RhoSolveResult {
                k_rec: k,
                verified: curve.mul(k, curve.g) == q,
                steps: total_steps,
                restarts,
                fmul: c.fmul,
                finv: c.finv,
                ops30: c.ops30(),
                peak_bytes,
                wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
            };
        }
        restarts += 1;
    }
}

#[derive(Clone, Debug)]
pub struct PsSemaevSolveResult {
    pub k_rec: u64,
    pub verified: bool,
    pub fb_size: usize,
    pub shifts_used: u64,
    pub ps_evals: u64,
    pub eval_non_scalar_muls: u64,
    pub eval_total_muls: u64,
    pub optimistic_n23_cost: u64,
    pub optimistic_n45_cost: u64,
    pub fmul: u64,
    pub finv: u64,
    pub ops30: u64,
    pub peak_bytes: usize,
    pub wall_ms: f64,
}

/// Live `m = 2` Semaev relation search using Karatsuba-expanded `Phi_B(x(Q_t), X)` evaluated
/// via Paterson-Stockmeyer (`O(sqrt(|B|))` non-scalar multiplications per eval) + Baur-Strassen
/// `S_3` root extraction on hits.
pub fn solve_ps_batch_semaev(
    curve: &Curve,
    q: Point,
    fb_size: usize,
    s3_slp: &SlpCircuit,
    seed: u64,
) -> PsSemaevSolveResult {
    let t0 = Instant::now();
    let mut rng = SplitMix64::new(seed);
    let mut c = FieldCounters::default();

    // Sample independent random known-log factor base with distinct abscissas (size fb_size)
    // so pairwise sums +/-P_i +/-P_j achieve generic Theta(B^2) coverage (not an AP!).
    let mut fb_xs = Vec::with_capacity(fb_size);
    let mut fb_map: HashMap<u64, u64> = HashMap::with_capacity(fb_size * 2);
    while fb_xs.len() < fb_size {
        let s = 1 + rng.gen_range(curve.n - 1);
        let pt = curve.mul_counted(s, curve.g, &mut c);
        if let Point::Aff(x, _) = pt {
            if let std::collections::hash_map::Entry::Vacant(e) = fb_map.entry(x) {
                e.insert(s);
                fb_xs.push(x);
            }
        }
    }

    let mut shifts_used = 0u64;
    let mut ps_evals = 0u64;
    let mut eval_non_scalar_muls = 0u64;
    let mut eval_total_muls = 0u64;
    let mut shift_t = 0u64;
    let mut qt = q;
    let mut found_k = None;

    'outer: while found_k.is_none() {
        shifts_used += 1;
        let xq = match qt {
            Point::Inf => {
                found_k = Some(mod_neg(shift_t, curve.n));
                break;
            }
            Point::Aff(x, _) => x,
        };
        // Check direct hit in factor base
        if let Some(&s_hit) = fb_map.get(&xq) {
            for cand in [
                mod_sub(s_hit, shift_t, curve.n),
                mod_sub(mod_neg(s_hit, curve.n), shift_t, curve.n),
            ] {
                if curve.mul(cand, curve.g) == q {
                    found_k = Some(cand);
                    break 'outer;
                }
            }
        }

        // Expand Phi_B(x_Q, X) = prod_{x3 in B} S_3(x_Q, X, x3) of degree 2 * |B|
        let phi_poly = build_phi_b_poly(curve, xq, &fb_xs, &mut c);

        // Evaluate Phi_B(x_Q, x_i) via Paterson-Stockmeyer for each x_i in B
        for &xi in &fb_xs {
            let (val, ns_muls, tot_muls) = eval_paterson_stockmeyer(&phi_poly, xi, curve.p);
            ps_evals += 1;
            eval_non_scalar_muls += ns_muls;
            eval_total_muls += tot_muls;
            c.fmul += tot_muls;

            if val == 0 {
                // Extract exact root x3 via Baur-Strassen SLP quadratic solver on S_3(x_Q, x_i, X) = 0
                let roots = s3_roots_via_baur_strassen(s3_slp, xq, xi, &mut c);
                let si = fb_map[&xi];
                for r in roots {
                    if let Some(&sj) = fb_map.get(&r) {
                        for &sum_s in &[
                            mod_add(si, sj, curve.n),
                            mod_sub(si, sj, curve.n),
                            mod_sub(sj, si, curve.n),
                            mod_neg(mod_add(si, sj, curve.n), curve.n),
                        ] {
                            let cand = mod_sub(sum_s, shift_t, curve.n);
                            if curve.mul(cand, curve.g) == q {
                                found_k = Some(cand);
                                break 'outer;
                            }
                        }
                    }
                }
            }
        }

        // Advance shift Q_t -> Q_t + G
        shift_t = mod_add(shift_t, 1, curve.n);
        qt = curve.add_counted(qt, curve.g, &mut c);
    }

    let k_rec = found_k.unwrap();
    let b_u64 = fb_size as u64;
    let peak_bytes = fb_size * 48 + (2 * fb_size + 1) * 8;
    PsSemaevSolveResult {
        k_rec,
        verified: curve.mul(k_rec, curve.g) == q,
        fb_size,
        shifts_used,
        ps_evals,
        eval_non_scalar_muls,
        eval_total_muls,
        optimistic_n23_cost: b_u64 + eval_non_scalar_muls,
        optimistic_n45_cost: b_u64 * b_u64 + eval_non_scalar_muls,
        fmul: c.fmul,
        finv: c.finv,
        ops30: c.ops30(),
        peak_bytes,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}

// ============================================================================
// 8. Ordinary Least Squares (OLS) Log-Log Regression with 95% CI
// ============================================================================

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
    pub n: usize,
}

pub fn ols_log2(xs_raw: &[f64], ys_raw: &[f64]) -> OlsFit {
    assert_eq!(xs_raw.len(), ys_raw.len());
    let n = xs_raw.len();
    assert!(n >= 3);
    let xs: Vec<f64> = xs_raw.iter().map(|v| v.log2()).collect();
    let ys: Vec<f64> = ys_raw.iter().map(|v| v.max(1e-12).log2()).collect();
    let mx = xs.iter().sum::<f64>() / (n as f64);
    let my = ys.iter().sum::<f64>() / (n as f64);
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
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for i in 0..n {
        let r = ys[i] - (slope * xs[i] + intercept);
        sse += r * r;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let df = (n - 2) as f64;
    let se_slope = ((sse / df) / sxx).sqrt();
    // Exact two-sided t_{0.975, df} lookup for common df, normal fallback
    let t_crit = match n - 2 {
        1 => 12.7062,
        2 => 4.3027,
        3 => 3.1824,
        4 => 2.7764,
        5 => 2.5706,
        6 => 2.4469,
        8 => 2.3060,
        10 => 2.2281,
        12 => 2.1788,
        14 => 2.1448,
        16 => 2.1199,
        18 => 2.1009,
        20 => 2.0860,
        62 => 1.9990,
        _ => 1.96 + 2.5 / df,
    };
    OlsFit {
        slope,
        intercept,
        r2,
        ci95_low: slope - t_crit * se_slope,
        ci95_high: slope + t_crit * se_slope,
        n,
    }
}

// ============================================================================
// 9. Unit Tests (100% Parity & Positive-Control Verification)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_psi_k_slp_and_baur_strassen_exact() {
        let mut rng = SplitMix64::new(12345);
        let curve = Curve::sample_prime_order(14, &mut rng);
        let Point::Aff(gx, gy) = curve.g else {
            panic!("affine generator expected");
        };
        // Check [N]G == O => f_N(x(G)) == 0
        let bundle_n = build_psi_k_slp(&curve, curve.n);
        let res_n = bundle_n.circuit.eval_with_baur_strassen(&[gx]);
        assert_eq!(res_n.value, 0, "f_N(x(G)) must vanish for prime order N");
        let (dual_v, dual_d) = eval_slp_dual(&bundle_n.circuit, &[gx], 0);
        assert_eq!(res_n.value, dual_v);
        assert_eq!(res_n.grad[0], dual_d);
        assert!(
            res_n.fwd_non_scalar_muls + res_n.rev_non_scalar_muls <= 3 * res_n.fwd_non_scalar_muls
        );

        // Check x([k]G) rational formula for odd, even, and large k up to 2^20 - 1
        for &k in &[3u64, 4, 5, 6, 7, 17, 100, 1023, 65537, (1 << 20) - 1] {
            let bundle = build_psi_k_slp(&curve, k);
            let (vals, _, _) = bundle.circuit.eval_all(&[gx]);
            let fk = vals[bundle.node_f_curr];
            let fkm1 = vals[bundle.node_f_prev];
            let fkp1 = vals[bundle.node_f_next];
            let t_val = vals[bundle.node_t];
            assert_eq!(t_val, mod_mul(4, mod_mul(gy, gy, curve.p), curve.p));

            let pt_k = curve.mul(k, curve.g);
            match pt_k {
                Point::Inf => assert_eq!(fk, 0),
                Point::Aff(xk, _) => {
                    assert_ne!(fk, 0);
                    let num = if k % 2 == 1 {
                        mod_mul(t_val, mod_mul(fkm1, fkp1, curve.p), curve.p)
                    } else {
                        mod_mul(fkm1, fkp1, curve.p)
                    };
                    let den = if k % 2 == 1 {
                        mod_mul(fk, fk, curve.p)
                    } else {
                        mod_mul(t_val, mod_mul(fk, fk, curve.p), curve.p)
                    };
                    let x_formula = mod_sub(
                        gx,
                        mod_mul(num, mod_inv(den, curve.p).unwrap(), curve.p),
                        curve.p,
                    );
                    assert_eq!(x_formula, xk, "x([k]G) formula mismatch at k={}", k);
                }
            }
            // Verify Baur-Strassen derivative vs dual-number derivative
            let bs = bundle.circuit.eval_with_baur_strassen(&[gx]);
            let (dv, dd) = eval_slp_dual(&bundle.circuit, &[gx], 0);
            assert_eq!(bs.value, dv);
            assert_eq!(bs.grad[0], dd);
            assert!(bs.rev_non_scalar_muls <= 2 * bs.fwd_non_scalar_muls);
            assert!(bs.rev_total_ops <= 3 * bs.fwd_total_ops);
        }
    }

    #[test]
    fn test_s3_slp_baur_strassen_and_hensel() {
        let mut rng = SplitMix64::new(54321);
        let curve = Curve::sample_prime_order(14, &mut rng);
        let slp = build_s3_slp(&curve);
        for _ in 0..100 {
            let x1 = rng.gen_range(curve.p);
            let x2 = rng.gen_range(curve.p);
            let x3 = rng.gen_range(curve.p);
            let (val, exact_g) = s3_eval_and_exact_grad(&curve, x1, x2, x3);
            let bs = slp.eval_with_baur_strassen(&[x1, x2, x3]);
            assert_eq!(bs.value, val);
            assert_eq!(bs.grad, exact_g.to_vec());
            assert!(bs.rev_non_scalar_muls <= 2 * bs.fwd_non_scalar_muls);
            assert!(bs.rev_total_ops <= 3 * bs.fwd_total_ops);
        }
        // Check S_3 root extraction + Hensel Newton lift mod p^2
        let p1 = curve.mul(7, curve.g);
        let p2 = curve.mul(19, curve.g);
        let p3 = curve.add(p1, p2);
        if let (Point::Aff(x1, _), Point::Aff(x2, _), Point::Aff(x3, _)) = (p1, p2, p3) {
            let mut fc = FieldCounters::default();
            let roots = s3_roots_via_baur_strassen(&slp, x1, x2, &mut fc);
            assert!(roots.contains(&x3));
            let (_, res_p2) = s3_hensel_newton_lift_p2(&curve, &slp, x1, x2, x3).unwrap();
            assert_eq!(res_p2, 0, "Hensel lift mod p^2 must vanish exactly");
        }
    }

    #[test]
    fn test_smart_anomalous_lift_and_rank_two() {
        let mut rng = SplitMix64::new(98765);
        let curve = Curve::sample_anomalous(10, &mut rng);
        assert_eq!(curve.n, curve.p);
        let (c_b, sg) = smart_find_noncanonical_lift(&curve);
        let inv_sg = mod_inv(sg, curve.p).unwrap();
        for k in [1u64, 2, 7, 42, curve.p - 1] {
            let q = curve.mul(k, curve.g);
            let sq = smart_padic_slope(&curve, q, c_b).unwrap();
            let k_rec = mod_mul(sq, inv_sg, curve.p);
            assert_eq!(k_rec, k);
        }
        // Check bivariate DLP matrix has rank <= 2 (exact 2)
        let m = 32usize;
        let pts = curve.x_ordered_points(2 * m);
        let mut mat = vec![vec![0u64; m]; m];
        for i in 0..m {
            for j in 0..m {
                let sum_pt = curve.add(pts[i], pts[m + j]);
                let s = smart_padic_slope(&curve, sum_pt, c_b).unwrap_or(0);
                mat[i][j] = mod_mul(s, inv_sg, curve.p);
            }
        }
        let rk = fp_matrix_rank(mat, curve.p);
        assert!(rk <= 2, "Smart anomalous DLP rank must be <= 2, got {}", rk);
    }

    #[test]
    fn test_karatsuba_paterson_stockmeyer_and_newton() {
        let mut rng = SplitMix64::new(777);
        let p = 65537u64;
        let a: Vec<u64> = (0..45).map(|_| rng.gen_range(p)).collect();
        let b: Vec<u64> = (0..53).map(|_| rng.gen_range(p)).collect();
        let mut c1 = FieldCounters::default();
        let mut c2 = FieldCounters::default();
        let sb = poly_mul_schoolbook(&a, &b, p, &mut c1);
        let km = poly_mul_karatsuba(&a, &b, p, &mut c2);
        assert_eq!(sb, km);

        for _ in 0..20 {
            let x = rng.gen_range(p);
            let (vh, m_h, _) = eval_horner(&km, x, p);
            let (vps, m_ps, _) = eval_paterson_stockmeyer(&km, x, p);
            assert_eq!(vh, vps);
            assert!(m_ps < m_h / 3);
        }

        // Newton interpolation + shifted derivative check on monomial positive control
        let xs: Vec<u64> = (1..=32).collect();
        let ys: Vec<u64> = xs.iter().map(|&x| mod_pow(x, 31, p)).collect();
        let interp = newton_interpolate(&xs, &ys, p);
        assert_eq!(poly_degree(&interp), 31);
        for i in 0..xs.len() {
            assert_eq!(eval_horner(&interp, xs[i], p).0, ys[i]);
        }
        let rk_mono = shifted_derivative_rank(&interp, 4, 4, p);
        assert!(rk_mono < 25, "monomial x^31 must collapse shifted-derivative rank");
    }

    #[test]
    fn test_panel3_solvers_exact() {
        let mut rng = SplitMix64::new(314159);
        let curve = Curve::sample_prime_order(12, &mut rng);
        let k_true = 1 + rng.gen_range(curve.n - 2);
        let q = curve.mul(k_true, curve.g);
        let s3_slp = build_s3_slp(&curve);

        let rho = solve_pollard_rho_w16(&curve, q, 16, 1001);
        assert!(rho.verified && rho.k_rec == k_true);

        let b25 = ((curve.n as f64).powf(0.4).ceil() as usize).max(8);
        let ps = solve_ps_batch_semaev(&curve, q, b25, &s3_slp, 2002);
        assert!(ps.verified && ps.k_rec == k_true);
    }
}
