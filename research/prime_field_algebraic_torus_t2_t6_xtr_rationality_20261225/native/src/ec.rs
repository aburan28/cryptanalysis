#![forbid(unsafe_code)]

use std::collections::HashMap;

use crate::arith::{add_mod, inv_mod, is_prime_u64, isqrt_u64, mul_mod, sqrt_mod_prime, sub_mod};
use crate::prng::SplitMix64;

/// Short Weierstrass elliptic curve `E(F_p): y^2 = x^3 + a x + b`.
#[derive(Copy, Clone, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub g: Point,
}

#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash)]
pub struct Point {
    pub x: u64,
    pub y: u64,
    pub inf: bool,
}

impl Point {
    pub const fn infinity() -> Self {
        Self {
            x: 0,
            y: 0,
            inf: true,
        }
    }

    pub const fn new(x: u64, y: u64) -> Self {
        Self { x, y, inf: false }
    }
}

impl Curve {
    pub fn is_non_singular(p: u64, a: u64, b: u64) -> bool {
        let a3 = mul_mod(mul_mod(a, a, p), a, p);
        let b2 = mul_mod(b, b, p);
        let disc = add_mod(mul_mod(4, a3, p), mul_mod(27, b2, p), p);
        disc != 0
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        if pt.inf {
            return true;
        }
        let lhs = mul_mod(pt.y, pt.y, self.p);
        let x2 = mul_mod(pt.x, pt.x, self.p);
        let rhs = add_mod(
            add_mod(mul_mod(x2, pt.x, self.p), mul_mod(self.a, pt.x, self.p), self.p),
            self.b,
            self.p,
        );
        lhs == rhs
    }

    #[inline]
    pub fn neg(&self, pt: Point) -> Point {
        if pt.inf || pt.y == 0 {
            pt
        } else {
            Point::new(pt.x, self.p - pt.y)
        }
    }

    pub fn double(&self, pt: Point) -> Point {
        if pt.inf || pt.y == 0 {
            return Point::infinity();
        }
        let p = self.p;
        let x2 = mul_mod(pt.x, pt.x, p);
        let num = add_mod(mul_mod(3, x2, p), self.a, p);
        let den = add_mod(pt.y, pt.y, p);
        let Some(den_inv) = inv_mod(den, p) else {
            return Point::infinity();
        };
        let lam = mul_mod(num, den_inv, p);
        let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), pt.x, p), pt.x, p);
        let y3 = sub_mod(mul_mod(lam, sub_mod(pt.x, x3, p), p), pt.y, p);
        Point::new(x3, y3)
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        if p1.inf {
            return p2;
        }
        if p2.inf {
            return p1;
        }
        if p1.x == p2.x {
            if p1.y == p2.y {
                return self.double(p1);
            }
            return Point::infinity();
        }
        let p = self.p;
        let num = sub_mod(p2.y, p1.y, p);
        let den = sub_mod(p2.x, p1.x, p);
        let Some(den_inv) = inv_mod(den, p) else {
            return Point::infinity();
        };
        let lam = mul_mod(num, den_inv, p);
        let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), p1.x, p), p2.x, p);
        let y3 = sub_mod(mul_mod(lam, sub_mod(p1.x, x3, p), p), p1.y, p);
        Point::new(x3, y3)
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: Point) -> Point {
        let mut res = Point::infinity();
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
            let x = rng.gen_range(self.p);
            let x2 = mul_mod(x, x, self.p);
            let rhs = add_mod(
                add_mod(mul_mod(x2, x, self.p), mul_mod(self.a, x, self.p), self.p),
                self.b,
                self.p,
            );
            if let Some(y) = sqrt_mod_prime(rhs, self.p) {
                let y = if rng.next_u64() & 1 == 0 || y == 0 {
                    y
                } else {
                    self.p - y
                };
                return Point::new(x, y);
            }
        }
    }
}

/// Fast BSGS over the Hasse interval `[p + 1 - 2 sqrt(p), p + 1 + 2 sqrt(p)]`
/// to find the exact order of `pt` if unique in the interval.
fn bsgs_hasse_order(curve: &Curve, pt: Point) -> Option<u64> {
    let p = curve.p;
    let bound = 2 * isqrt_u64(p) + 2;
    let m = isqrt_u64(2 * bound) + 1;
    let mut baby: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 2);
    let mut cur = Point::infinity();
    for j in 0..=m {
        baby.entry(cur).or_insert(j);
        cur = curve.add(cur, pt);
    }
    let step = curve.scalar_mul(2 * m, pt);
    let center = p + 1;
    let base = curve.scalar_mul(center, pt);
    let mut candidates = Vec::new();
    let max_i = (bound / (2 * m)) + 2;
    let mut g_pos = base;
    let mut g_neg = base;
    let neg_step = curve.neg(step);
    for i in 0..=max_i {
        let delta = i * (2 * m);
        // Check center + delta +/- j
        if let Some(&j) = baby.get(&g_pos) {
            if center + delta >= j {
                candidates.push(center + delta - j);
            }
        }
        let neg_g_pos = curve.neg(g_pos);
        if let Some(&j) = baby.get(&neg_g_pos) {
            candidates.push(center + delta + j);
        }
        if i > 0 {
            if let Some(&j) = baby.get(&g_neg) {
                if center >= delta + j {
                    candidates.push(center - delta - j);
                }
            }
            let neg_g_neg = curve.neg(g_neg);
            if let Some(&j) = baby.get(&neg_g_neg) {
                if center + j >= delta {
                    candidates.push(center - delta + j);
                }
            }
        }
        g_pos = curve.add(g_pos, step);
        g_neg = curve.add(g_neg, neg_step);
    }
    candidates.sort_unstable();
    candidates.dedup();
    // Filter to candidates inside Hasse interval that actually kill pt.
    let lo = (p + 1).saturating_sub(bound);
    let hi = p + 1 + bound;
    let valid: Vec<u64> = candidates
        .into_iter()
        .filter(|&cand| cand >= lo && cand <= hi && cand > 0 && curve.scalar_mul(cand, pt).inf)
        .collect();
    // If there is a unique candidate in the Hasse interval and it's prime, then #E(F_p) = cand!
    if valid.len() == 1 {
        Some(valid[0])
    } else {
        None
    }
}

/// Generate a certified cold prime-order elliptic curve `E(F_p)` over the given prime `p`.
pub fn gen_prime_order_curve(p: u64, rng: &mut SplitMix64) -> Curve {
    loop {
        let a = rng.gen_in(1, p);
        let b = rng.gen_in(1, p);
        if !Curve::is_non_singular(p, a, b) {
            continue;
        }
        let mut c = Curve {
            p,
            a,
            b,
            order: 0,
            g: Point::infinity(),
        };
        let g = c.random_point(rng);
        if g.inf {
            continue;
        }
        if let Some(n) = bsgs_hasse_order(&c, g) {
            if is_prime_u64(n) {
                // Double-check with a second independent point to certify exact prime order.
                let g2 = c.random_point(rng);
                if c.scalar_mul(n, g2).inf && c.scalar_mul(n, g).inf && !g.inf {
                    c.order = n;
                    c.g = g;
                    return c;
                }
            }
        }
    }
}
