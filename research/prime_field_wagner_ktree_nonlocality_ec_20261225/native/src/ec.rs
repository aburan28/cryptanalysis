#![forbid(unsafe_code)]

use crate::prng::{is_prime_u64, isqrt_u64, mod_mul, mod_pow, next_prime_at_bits, SplitMix64};
use std::collections::HashMap;

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    if s >= (p as u128) {
        (s - (p as u128)) as u64
    } else {
        s as u64
    }
}

#[inline]
pub fn mod_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

pub fn mod_inv(a: u64, p: u64) -> Option<u64> {
    if a == 0 {
        return None;
    }
    let mut t: i128 = 0;
    let mut newt: i128 = 1;
    let mut r: i128 = p as i128;
    let mut newr: i128 = (a % p) as i128;
    while newr != 0 {
        let q = r / newr;
        let tmp_t = t - q * newt;
        t = newt;
        newt = tmp_t;
        let tmp_r = r - q * newr;
        r = newr;
        newr = tmp_r;
    }
    if r != 1 {
        return None;
    }
    if t < 0 {
        t += p as i128;
    }
    Some(t as u64)
}

/// Legendre symbol (a / p) for odd prime p: returns 0, 1, or -1.
pub fn legendre(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = mod_pow(a, (p - 1) >> 1, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

/// Tonelli-Shanks square root modulo odd prime p.
pub fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(n, (p + 1) >> 2, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q & 1 == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while legendre(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(n, q, p);
    let mut r = mod_pow(n, (q + 1) >> 1, p);
    while t != 1 {
        let mut i = 1u32;
        let mut t2 = mod_mul(t, t, p);
        while t2 != 1 {
            t2 = mod_mul(t2, t2, p);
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

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub g: Point,
    pub bits: u32,
}

impl Curve {
    pub fn rhs(&self, x: u64) -> u64 {
        let x2 = mod_mul(x, x, self.p);
        let x3 = mod_mul(x2, x, self.p);
        let ax = mod_mul(self.a, x, self.p);
        mod_add(mod_add(x3, ax, self.p), self.b, self.p)
    }

    #[cfg(test)]
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => {
                x < self.p && y < self.p && mod_mul(y, y, self.p) == self.rhs(x)
            }
        }
    }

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

    pub fn double(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => {
                if y == 0 {
                    return Point::Inf;
                }
                let x2 = mod_mul(x, x, self.p);
                let num = mod_add(mod_mul(3, x2, self.p), self.a, self.p);
                let den = mod_add(y, y, self.p);
                let inv = match mod_inv(den, self.p) {
                    Some(v) => v,
                    None => return Point::Inf,
                };
                let lam = mod_mul(num, inv, self.p);
                let lam2 = mod_mul(lam, lam, self.p);
                let xr = mod_sub(mod_sub(lam2, x, self.p), x, self.p);
                let yr = mod_sub(mod_mul(lam, mod_sub(x, xr, self.p), self.p), y, self.p);
                Point::Affine(xr, yr)
            }
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (p, Point::Inf) => p,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    return self.double(p1);
                }
                let num = mod_sub(y2, y1, self.p);
                let den = mod_sub(x2, x1, self.p);
                let inv = match mod_inv(den, self.p) {
                    Some(v) => v,
                    None => return Point::Inf,
                };
                let lam = mod_mul(num, inv, self.p);
                let lam2 = mod_mul(lam, lam, self.p);
                let xr = mod_sub(mod_sub(lam2, x1, self.p), x2, self.p);
                let yr = mod_sub(mod_mul(lam, mod_sub(x1, xr, self.p), self.p), y1, self.p);
                Point::Affine(xr, yr)
            }
        }
    }

    pub fn mul(&self, pt: Point, mut k: u64) -> Point {
        let mut res = Point::Inf;
        let mut base = pt;
        while k > 0 {
            if k & 1 == 1 {
                res = self.add(res, base);
            }
            base = self.double(base);
            k >>= 1;
        }
        res
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> Point {
        loop {
            let x = rng.next_range(self.p);
            let y2 = self.rhs(x);
            if let Some(y) = mod_sqrt(y2, self.p) {
                let y = if rng.next_u64() & 1 == 1 && y != 0 {
                    self.p - y
                } else {
                    y
                };
                return Point::Affine(x, y);
            }
        }
    }
}

/// Exact O(p) point counting for small primes p <= 2048.
pub fn count_points_exact(p: u64, a: u64, b: u64) -> u64 {
    let mut sum: i64 = 0;
    for x in 0..p {
        let x2 = mod_mul(x, x, p);
        let x3 = mod_mul(x2, x, p);
        let ax = mod_mul(a, x, p);
        let rhs = mod_add(mod_add(x3, ax, p), b, p);
        sum += legendre(rhs, p) as i64;
    }
    ((p as i64) + 1 + sum) as u64
}

/// Fast exact Hasse-interval BSGS prime-order verifier for p >= 64.
/// Returns Some(N) iff #E(F_p) = N is prime and N != p (non-anomalous).
fn verify_prime_order_bsgs(p: u64, a: u64, b: u64, pt: Point) -> Option<u64> {
    let tmp = Curve {
        p,
        a,
        b,
        n: 0,
        g: pt,
        bits: 0,
    };
    let bound = 2 * isqrt_u64(p);
    let lo = (p + 1).saturating_sub(bound);
    let hi = p + 1 + bound;
    let span = hi - lo + 1;
    let m = isqrt_u64(span) + 1;

    let mut baby: HashMap<Point, u64> = HashMap::with_capacity((m + 2) as usize);
    let mut cur = Point::Inf;
    for j in 0..m {
        baby.entry(tmp.neg(cur)).or_insert(j);
        cur = tmp.add(cur, pt);
    }

    let giant_step = tmp.mul(pt, m);
    let mut gamma = tmp.mul(pt, lo);
    let mut hits = Vec::new();
    for i in 0..=m {
        if let Some(&j) = baby.get(&gamma) {
            let cand = lo + i * m + j;
            if cand >= lo && cand <= hi && tmp.mul(pt, cand) == Point::Inf {
                hits.push(cand);
            }
        }
        gamma = tmp.add(gamma, giant_step);
    }
    hits.sort_unstable();
    hits.dedup();
    if hits.len() != 1 {
        return None;
    }
    let n = hits[0];
    if n == p || !is_prime_u64(n) {
        return None;
    }
    // Check uniqueness guarantee: no divisor < n can exist because n is prime and pt != Inf
    if pt == Point::Inf {
        return None;
    }
    // Double check: 4*sqrt(p) < n guarantees Hasse interval contains at most one multiple of n
    if 2 * bound >= n && count_points_exact(p, a, b) != n {
        return None;
    }
    Some(n)
}

/// Generate a deterministic cold prime-order non-anomalous short Weierstrass curve at exact `bits`.
pub fn generate_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> Curve {
    loop {
        let p = next_prime_at_bits(bits, rng);
        if p <= 5 {
            continue;
        }
        for _ in 0..64 {
            let a = rng.next_range(p);
            let b = 1 + rng.next_range(p - 1);
            // Smoothness: 4a^3 + 27b^2 != 0 mod p
            let a3 = mod_mul(mod_mul(a, a, p), a, p);
            let b2 = mod_mul(b, b, p);
            let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            let tmp = Curve {
                p,
                a,
                b,
                n: 0,
                g: Point::Inf,
                bits,
            };
            let g = tmp.random_point(rng);
            if g == Point::Inf {
                continue;
            }
            let n_opt = if p <= 512 {
                let n = count_points_exact(p, a, b);
                if n != p && is_prime_u64(n) && tmp.mul(g, n) == Point::Inf {
                    Some(n)
                } else {
                    None
                }
            } else {
                verify_prime_order_bsgs(p, a, b, g)
            };
            if let Some(n) = n_opt {
                return Curve { p, a, b, n, g, bits };
            }
        }
    }
}

/// Centered signed distance to 0 modulo p: min(v, p - v).
#[inline]
pub fn centered_abs(v: u64, p: u64) -> u64 {
    let rem = v % p;
    rem.min(p - rem)
}
