//! Short-Weierstrass elliptic curves E(F_p): y^2 = x^3 + ax + b (mod p),
//! exact point arithmetic, exact order finding, and prime-order curve generation.

use crate::prng::{add_mod, gen_prime_bits, inv_mod, is_prime, mul_mod, pow_mod, sub_mod, SplitMix64};
use std::collections::HashMap;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Infinity,
    Affine(u64, u64),
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub g: Point,
}

impl Curve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Infinity => true,
            Point::Affine(x, y) => {
                let lhs = mul_mod(y, y, self.p);
                let x2 = mul_mod(x, x, self.p);
                let x3 = mul_mod(x2, x, self.p);
                let ax = mul_mod(self.a, x, self.p);
                let rhs = add_mod(add_mod(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine(x, y) => {
                if y == 0 {
                    Point::Affine(x, 0)
                } else {
                    Point::Affine(x, self.p - y)
                }
            }
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Infinity, q) | (q, Point::Infinity) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, self.p) == 0 {
                        return Point::Infinity;
                    }
                    let num = add_mod(mul_mod(3, mul_mod(x1, x1, self.p), self.p), self.a, self.p);
                    let den = add_mod(y1, y1, self.p);
                    let inv = match inv_mod(den, self.p) {
                        Some(v) => v,
                        None => return Point::Infinity,
                    };
                    let lam = mul_mod(num, inv, self.p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, self.p);
                    let den = sub_mod(x2, x1, self.p);
                    let inv = match inv_mod(den, self.p) {
                        Some(v) => v,
                        None => return Point::Infinity,
                    };
                    let lam = mul_mod(num, inv, self.p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn mul(&self, mut k: u64, mut base: Point) -> Point {
        let mut acc = Point::Infinity;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    /// Affine x-coordinate, mapping Infinity -> 0.
    #[inline]
    pub fn x_or_zero(pt: Point) -> u64 {
        match pt {
            Point::Infinity => 0,
            Point::Affine(x, _) => x,
        }
    }

    /// Affine y-coordinate, mapping Infinity -> 0.
    #[inline]
    pub fn y_or_zero(pt: Point) -> u64 {
        match pt {
            Point::Infinity => 0,
            Point::Affine(_, y) => y,
        }
    }
}

pub fn legendre_symbol(a: u64, p: u64) -> i64 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let v = pow_mod(a, (p - 1) / 2, p);
    if v == 1 {
        1
    } else {
        -1
    }
}

/// Tonelli-Shanks modular square root mod odd prime p.
pub fn sqrt_mod(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre_symbol(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(n, (p + 1) / 4, p));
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

/// Exact point count via Legendre sum (fast for small primes p <= 2000).
pub fn exact_curve_order_small(p: u64, a: u64, b: u64) -> u64 {
    let mut count = 1i64; // point at infinity
    for x in 0..p {
        let x2 = mul_mod(x, x, p);
        let x3 = mul_mod(x2, x, p);
        let rhs = add_mod(add_mod(x3, mul_mod(a, x, p), p), b, p);
        count += 1 + legendre_symbol(rhs, p);
    }
    count as u64
}

pub fn random_affine_point(rng: &mut SplitMix64, p: u64, a: u64, b: u64) -> Point {
    loop {
        let x = rng.gen_range(p);
        let x2 = mul_mod(x, x, p);
        let x3 = mul_mod(x2, x, p);
        let rhs = add_mod(add_mod(x3, mul_mod(a, x, p), p), b, p);
        if let Some(y) = sqrt_mod(rhs, p) {
            if y != 0 {
                return Point::Affine(x, y);
            }
        }
    }
}

/// Find a prime-order non-anomalous curve over a small prime p with N < p (exact Legendre count).
pub fn gen_small_prime_order_curve(rng: &mut SplitMix64, p: u64) -> Curve {
    loop {
        let a = rng.gen_range_inclusive(1, p - 1);
        let b = rng.gen_range_inclusive(1, p - 1);
        let disc = add_mod(
            mul_mod(4, pow_mod(a, 3, p), p),
            mul_mod(27, mul_mod(b, b, p), p),
            p,
        );
        if disc == 0 {
            continue;
        }
        let n = exact_curve_order_small(p, a, b);
        if n < p && n != p && is_prime(n) {
            let g = random_affine_point(rng, p, a, b);
            let curve = Curve { p, a, b, n, g };
            if curve.is_on_curve(g) && curve.mul(n, g) == Point::Infinity {
                return curve;
            }
        }
    }
}

/// Fast BSGS inside the Hasse interval [p + 1 - 2*sqrt(p), p + 1 + 2*sqrt(p)]
/// to determine if a curve has prime order N != p (exact for all p >= 37).
fn find_prime_order_bsgs(p: u64, a: u64, b: u64, g: Point) -> Option<u64> {
    let tmp = Curve { p, a, b, n: 0, g };
    let two_sqrt = (2.0 * (p as f64).sqrt()).ceil() as u64 + 1;
    let lo = (p + 1).saturating_sub(two_sqrt);
    let hi = p + 1 + two_sqrt;
    let width = hi - lo + 1;
    let m = ((width as f64).sqrt().ceil() as u64).max(2);

    let mut baby: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = Point::Infinity;
    for j in 0..m {
        baby.entry(cur).or_insert(j);
        cur = tmp.add(cur, g);
    }

    // We want k in [lo, hi] with [k]g = O, i.e., [lo + i*m + j]g = O => [-(lo + i*m)]g = [j]g.
    let step = tmp.neg(tmp.mul(m, g));
    let mut gamma = tmp.neg(tmp.mul(lo, g));
    let mut candidates = Vec::new();
    let max_i = (width / m) + 2;
    for i in 0..=max_i {
        if let Some(&j) = baby.get(&gamma) {
            let k = lo + i * m + j;
            if k >= lo && k <= hi && k != p && is_prime(k) && tmp.mul(k, g) == Point::Infinity {
                candidates.push(k);
            }
        }
        gamma = tmp.add(gamma, step);
    }
    if candidates.len() == 1 {
        Some(candidates[0])
    } else {
        None
    }
}

/// Generate a non-anomalous prime-order curve of target prime bit-size (12..18b).
pub fn gen_prime_order_curve_bits(rng: &mut SplitMix64, bits: u32, used_primes: &mut Vec<u64>) -> Curve {
    loop {
        let p = gen_prime_bits(rng, bits, used_primes);
        for _ in 0..64 {
            let a = rng.gen_range_inclusive(1, p - 1);
            let b = rng.gen_range_inclusive(1, p - 1);
            let disc = add_mod(
                mul_mod(4, pow_mod(a, 3, p), p),
                mul_mod(27, mul_mod(b, b, p), p),
                p,
            );
            if disc == 0 {
                continue;
            }
            let g = random_affine_point(rng, p, a, b);
            if let Some(n) = find_prime_order_bsgs(p, a, b, g) {
                // Double-check on a second independent affine point P2.
                let curve = Curve { p, a, b, n, g };
                let p2 = random_affine_point(rng, p, a, b);
                if curve.mul(n, p2) == Point::Infinity {
                    used_primes.push(p);
                    return curve;
                }
            }
        }
    }
}
