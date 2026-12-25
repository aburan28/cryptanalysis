//! Short Weierstrass elliptic curves over F_p with exact operation counting.

use std::collections::HashMap;

use crate::arith::{
    is_prime_u64, legendre, mod_add, mod_inv, mod_mul, mod_neg, mod_sqrt, mod_sub, OpCounter,
    SplitMix64,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Point {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub r: u64,
    pub g: Point,
}

impl Curve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let ax = mod_mul(self.a, x, self.p);
                let rhs = mod_add(mod_add(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => Point::Affine(x, mod_neg(y, self.p)),
        }
    }

    /// Affine point addition with exact group and F_p operation counting.
    pub fn add(&self, p1: Point, p2: Point, ops: &mut OpCounter) -> Point {
        ops.group_ops += 1;
        match (p1, p2) {
            (Point::Inf, q) => q,
            (q, Point::Inf) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                let p = self.p;
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        ops.fp_adds += 1;
                        return Point::Inf;
                    }
                    // Point doubling: lam = (3*x1^2 + a) / (2*y1)
                    let x1_sq = mod_mul(x1, x1, p);
                    let three_x1_sq = mod_mul(3, x1_sq, p);
                    let num = mod_add(three_x1_sq, self.a, p);
                    let den = mod_add(y1, y1, p);
                    let inv_den = mod_inv(den, p).expect("2*y1 invertible on odd prime-order curve");
                    let lam = mod_mul(num, inv_den, p);
                    let lam_sq = mod_mul(lam, lam, p);
                    let two_x1 = mod_add(x1, x1, p);
                    let x3 = mod_sub(lam_sq, two_x1, p);
                    let dx = mod_sub(x1, x3, p);
                    let y3 = mod_sub(mod_mul(lam, dx, p), y1, p);
                    ops.fp_muls += 5;
                    ops.fp_invs += 1;
                    ops.fp_adds += 6;
                    Point::Affine(x3, y3)
                } else {
                    // Point addition: lam = (y2 - y1) / (x2 - x1)
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    let inv_den = mod_inv(den, p).expect("x2 != x1 invertible");
                    let lam = mod_mul(num, inv_den, p);
                    let lam_sq = mod_mul(lam, lam, p);
                    let x3 = mod_sub(mod_sub(lam_sq, x1, p), x2, p);
                    let dx = mod_sub(x1, x3, p);
                    let y3 = mod_sub(mod_mul(lam, dx, p), y1, p);
                    ops.fp_muls += 3;
                    ops.fp_invs += 1;
                    ops.fp_adds += 6;
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn sub(&self, p1: Point, p2: Point, ops: &mut OpCounter) -> Point {
        self.add(p1, self.neg(p2), ops)
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: Point, ops: &mut OpCounter) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base, ops);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base, ops);
            }
        }
        acc
    }

    /// Exact point count #E(F_p) via Legendre symbol sum.
    pub fn count_points(p: u64, a: u64, b: u64) -> u64 {
        let mut count = 1i64; // point at infinity
        for x in 0..p {
            let x2 = mod_mul(x, x, p);
            let x3 = mod_mul(x2, x, p);
            let rhs = mod_add(mod_add(x3, mod_mul(a, x, p), p), b, p);
            count += 1 + (legendre(rhs, p) as i64);
        }
        count as u64
    }

    /// Deterministic curve selection: y^2 = x^3 + 3x + b over F_p, smallest b >= 1
    /// with nonsingular discriminant, j != 0, 1728, prime order r != p.
    pub fn find_ordinary_prime_curve(p: u64) -> Self {
        let a = 3u64 % p;
        for b in 1..p {
            // Discriminant check: 4*a^3 + 27*b^2 != 0 (mod p)
            let a3 = mod_mul(mod_mul(a, a, p), a, p);
            let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, mod_mul(b, b, p), p), p);
            if disc == 0 {
                continue;
            }
            // j != 0 (since a = 3 != 0 mod p for p >= 5) and j != 1728 (since b != 0 mod p)
            let r = Self::count_points(p, a, b);
            if r == p || !is_prime_u64(r) {
                continue;
            }
            // Find deterministic generator G: smallest x >= 0 with 0 < y <= (p-1)/2
            let mut g = None;
            for x in 0..p {
                let x2 = mod_mul(x, x, p);
                let x3 = mod_mul(x2, x, p);
                let rhs = mod_add(mod_add(x3, mod_mul(a, x, p), p), b, p);
                if let Some(mut y) = mod_sqrt(rhs, p) {
                    if y == 0 {
                        continue;
                    }
                    if y > (p - 1) / 2 {
                        y = p - y;
                    }
                    g = Some(Point::Affine(x, y));
                    break;
                }
            }
            if let Some(g_pt) = g {
                let curve = Self {
                    p,
                    a,
                    b,
                    r,
                    g: g_pt,
                };
                let mut dummy = OpCounter::default();
                assert_eq!(curve.scalar_mul(r, g_pt, &mut dummy), Point::Inf);
                return curve;
            }
        }
        panic!("no ordinary prime-order curve found for p={p}");
    }

    /// Build oracle discrete-log table Point -> log_G(P) in [0, r) for the NTT oracle-ceiling control.
    pub fn build_oracle_dlog_table(&self) -> HashMap<Point, u64> {
        let mut map = HashMap::with_capacity(self.r as usize);
        let mut cur = Point::Inf;
        let mut dummy = OpCounter::default();
        for k in 0..self.r {
            map.insert(cur, k);
            cur = self.add(cur, self.g, &mut dummy);
        }
        assert_eq!(cur, Point::Inf);
        assert_eq!(map.len(), self.r as usize);
        map
    }

    /// Deterministic seeded factor base V of size B: distinct x-coordinates, 0 < y <= (p-1)/2.
    pub fn sample_factor_base(&self, b_size: usize, rng: &mut SplitMix64) -> Vec<Point> {
        let mut seen_x = HashMap::with_capacity(b_size * 2);
        let mut fb = Vec::with_capacity(b_size);
        while fb.len() < b_size {
            let x = rng.gen_range(self.p);
            if seen_x.contains_key(&x) {
                continue;
            }
            let x2 = mod_mul(x, x, self.p);
            let x3 = mod_mul(x2, x, self.p);
            let rhs = mod_add(mod_add(x3, mod_mul(self.a, x, self.p), self.p), self.b, self.p);
            if let Some(mut y) = mod_sqrt(rhs, self.p) {
                if y == 0 {
                    continue;
                }
                if y > (self.p - 1) / 2 {
                    y = self.p - y;
                }
                seen_x.insert(x, ());
                fb.push(Point::Affine(x, y));
            }
        }
        fb
    }
}
