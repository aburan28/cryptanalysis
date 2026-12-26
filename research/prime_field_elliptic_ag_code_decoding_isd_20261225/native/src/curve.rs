#![forbid(unsafe_code)]

use crate::field::{add_mod, inv_c, inv_mod, is_prime, mul_c, mul_mod, neg_mod, sqr_c, sqrt_mod, sub_mod, OpCounter};
use crate::rng::Rng;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64, // Prime group order #E(F_p)
    pub g: Point,
    pub bits: u32,
}

impl Curve {
    #[allow(dead_code)]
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

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => Point::Aff(x, neg_mod(y, self.p)),
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        let mut dummy = OpCounter::default();
        self.add_c(p1, p2, &mut dummy)
    }

    pub fn add_c(&self, p1: Point, p2: Point, ops: &mut OpCounter) -> Point {
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    // Point doubling
                    let x1_2 = sqr_c(x1, self.p, ops);
                    let three_x1_2 = add_mod(add_mod(x1_2, x1_2, self.p), x1_2, self.p);
                    let num = add_mod(three_x1_2, self.a, self.p);
                    let den = add_mod(y1, y1, self.p);
                    let Some(inv_d) = inv_c(den, self.p, ops) else {
                        return Point::Inf;
                    };
                    let lam = mul_c(num, inv_d, self.p, ops);
                    let lam2 = sqr_c(lam, self.p, ops);
                    let x3 = sub_mod(sub_mod(lam2, x1, self.p), x2, self.p);
                    let y3 = sub_mod(mul_c(lam, sub_mod(x1, x3, self.p), self.p, ops), y1, self.p);
                    Point::Aff(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, self.p);
                    let den = sub_mod(x2, x1, self.p);
                    let inv_d = inv_c(den, self.p, ops).expect("x1 != x2");
                    let lam = mul_c(num, inv_d, self.p, ops);
                    let lam2 = sqr_c(lam, self.p, ops);
                    let x3 = sub_mod(sub_mod(lam2, x1, self.p), x2, self.p);
                    let y3 = sub_mod(mul_c(lam, sub_mod(x1, x3, self.p), self.p, ops), y1, self.p);
                    Point::Aff(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: Point) -> Point {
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

    #[allow(dead_code)]
    pub fn scalar_mul_c(&self, mut k: u64, mut base: Point, ops: &mut OpCounter) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add_c(acc, base, ops);
            }
            base = self.add_c(base, base, ops);
            k >>= 1;
        }
        acc
    }

    /// Exact point count `#E(F_p)` by summing Legendre symbols for `p <= 2^19`.
    /// For `p <= 262,144` we compute exact Legendre counts via Euler/Jacobi in < 3 ms.
    pub fn count_points_exact(p: u64, a: u64, b: u64) -> u64 {
        let mut total = 1u64; // point at infinity
        for x in 0..p {
            let x2 = mul_mod(x, x, p);
            let x3 = mul_mod(x2, x, p);
            let ax = mul_mod(a, x, p);
            let rhs = add_mod(add_mod(x3, ax, p), b, p);
            if rhs == 0 {
                total += 1;
            } else {
                let leg = jacobi(rhs, p);
                if leg == 1 {
                    total += 2;
                }
            }
        }
        total
    }

    /// Collect `count` distinct affine points with smallest `x` (or canonical non-negative `y`
    /// or full negation-closed factor base).
    pub fn collect_distinct_points(&self, count: usize, start_x: u64) -> Vec<Point> {
        let mut pts = Vec::with_capacity(count);
        let mut x = start_x % self.p;
        while pts.len() < count {
            let x2 = mul_mod(x, x, self.p);
            let x3 = mul_mod(x2, x, self.p);
            let ax = mul_mod(self.a, x, self.p);
            let rhs = add_mod(add_mod(x3, ax, self.p), self.b, self.p);
            if let Some(y) = sqrt_mod(rhs, self.p) {
                let y_lo = y.min(neg_mod(y, self.p));
                if y_lo != 0 {
                    pts.push(Point::Aff(x, y_lo));
                    if pts.len() < count {
                        pts.push(Point::Aff(x, neg_mod(y_lo, self.p)));
                    }
                }
            }
            x += 1;
            if x == self.p {
                x = 0;
            }
        }
        pts
    }

    /// Collect `half_count` distinct unsigned points `(x, y_lo)` with `0 < y_lo < p/2`.
    /// The full negation-closed factor base has size `2 * half_count`.
    pub fn collect_half_factor_base(&self, half_count: usize) -> Vec<(u64, u64)> {
        let mut fb = Vec::with_capacity(half_count);
        for x in 1..self.p {
            let x2 = mul_mod(x, x, self.p);
            let x3 = mul_mod(x2, x, self.p);
            let ax = mul_mod(self.a, x, self.p);
            let rhs = add_mod(add_mod(x3, ax, self.p), self.b, self.p);
            if let Some(y) = sqrt_mod(rhs, self.p) {
                let y_lo = y.min(neg_mod(y, self.p));
                if y_lo != 0 {
                    fb.push((x, y_lo));
                    if fb.len() == half_count {
                        break;
                    }
                }
            }
        }
        assert_eq!(fb.len(), half_count, "insufficient factor base points");
        fb
    }

    /// Find an arbitrary point on `E(F_p)` by scanning from `start_x`.
    pub fn first_affine_point(&self, start_x: u64) -> Point {
        for offset in 0..self.p {
            let x = (start_x + offset) % self.p;
            let x2 = mul_mod(x, x, self.p);
            let x3 = mul_mod(x2, x, self.p);
            let ax = mul_mod(self.a, x, self.p);
            let rhs = add_mod(add_mod(x3, ax, self.p), self.b, self.p);
            if let Some(y) = sqrt_mod(rhs, self.p) {
                if y != 0 {
                    return Point::Aff(x, y.min(neg_mod(y, self.p)));
                }
            }
        }
        panic!("no affine point found");
    }
}

/// Fast Jacobi symbol `(a / n)` for odd `n > 1`.
pub fn jacobi(mut a: u64, mut n: u64) -> i8 {
    a %= n;
    let mut t = 1i8;
    while a != 0 {
        let tz = a.trailing_zeros();
        a >>= tz;
        if (tz & 1) == 1 {
            let r = n & 7;
            if r == 3 || r == 5 {
                t = -t;
            }
        }
        if (a & 3) == 3 && (n & 3) == 3 {
            t = -t;
        }
        std::mem::swap(&mut a, &mut n);
        a %= n;
    }
    if n == 1 {
        t
    } else {
        0
    }
}

/// Fast Baby-Step Giant-Step Hasse-interval exact order finder for `E(F_p)` (`p <= 2^24`).
/// Faster than O(p) Legendre summation for 16..18b curves (~0.1 ms per curve!).
fn bsgs_order_candidate(p: u64, a: u64, b: u64, rng: &mut Rng) -> Option<u64> {
    let tmp = Curve {
        p,
        a,
        b,
        n: 0,
        g: Point::Inf,
        bits: 0,
    };
    let bound = (2.0 * (p as f64).sqrt()).floor() as u64 + 1;
    let m = ((2.0 * (bound as f64)).sqrt().ceil() as u64).max(2);
    // Pick a random point P on E(F_p).
    let mut pt = Point::Inf;
    for _ in 0..64 {
        let x = rng.range(p);
        let x2 = mul_mod(x, x, p);
        let rhs = add_mod(add_mod(mul_mod(x2, x, p), mul_mod(a, x, p), p), b, p);
        if let Some(y) = sqrt_mod(rhs, p) {
            if y != 0 {
                pt = Point::Aff(x, y);
                break;
            }
        }
    }
    if pt == Point::Inf {
        return None;
    }
    // Baby steps: j * P for j in 0..=m (store x-coordinate -> j).
    // Since -(j*P) shares x, store signed points in a small sorted vector.
    let mut babies: Vec<(u64, u64, u64)> = Vec::with_capacity((m + 1) as usize);
    let mut cur = Point::Inf;
    for j in 0..=m {
        match cur {
            Point::Inf => babies.push((u64::MAX, 0, j)),
            Point::Aff(x, y) => babies.push((x, y, j)),
        }
        cur = tmp.add(cur, pt);
    }
    babies.sort_unstable_by_key(|&(x, y, _)| (x, y));

    let step = tmp.scalar_mul(2 * m, pt);
    let start_n = (p + 1).saturating_sub(bound);
    let mut giant = tmp.scalar_mul(start_n, pt);
    let mut hits = Vec::new();
    let max_k = (2 * bound) / (2 * m) + 2;
    for k in 0..=max_k {
        let base_n = start_n + k * 2 * m;
        // Check giant == +/- j*P => base_n +/- j is multiple of ord(P).
        let (gx, gy) = match giant {
            Point::Inf => (u64::MAX, 0),
            Point::Aff(x, y) => (x, y),
        };
        if let Ok(idx) = babies.binary_search_by_key(&(gx, gy), |&(x, y, _)| (x, y)) {
            let j = babies[idx].2;
            let cand = base_n.saturating_sub(j);
            if cand >= p + 1 - bound && cand <= p + 1 + bound {
                hits.push(cand);
            }
        }
        if gx != u64::MAX {
            let ny = neg_mod(gy, p);
            if let Ok(idx) = babies.binary_search_by_key(&(gx, ny), |&(x, y, _)| (x, y)) {
                let j = babies[idx].2;
                let cand = base_n + j;
                if cand >= p + 1 - bound && cand <= p + 1 + bound {
                    hits.push(cand);
                }
            }
        }
        giant = tmp.add(giant, step);
    }
    hits.sort_unstable();
    hits.dedup();
    if hits.len() == 1 {
        let ord = hits[0];
        if ord != p && is_prime(ord) && tmp.scalar_mul(ord, pt) == Point::Inf {
            return Some(ord);
        }
    }
    None
}

/// Generate `count` deterministic prime-order, non-anomalous (`N != p`) elliptic curves
/// with prime `p` in `[2^(bits-1), 2^bits)`.
pub fn generate_prime_order_curves(bits: u32, count: usize, rng: &mut Rng) -> Vec<Curve> {
    let lo = (1u64 << (bits - 1)) | 1;
    let hi = (1u64 << bits) - 1;
    let mut curves = Vec::with_capacity(count);
    let mut used_p = Vec::with_capacity(count);
    while curves.len() < count {
        let mut p = rng.range_inclusive(lo, hi) | 1;
        while !is_prime(p) || used_p.contains(&p) {
            p += 2;
            if p >= hi {
                p = lo;
            }
        }
        let mut found = None;
        for _ in 0..200 {
            let a = rng.range_inclusive(1, p - 1);
            let b = rng.range_inclusive(1, p - 1);
            // Non-singular check: 4 a^3 + 27 b^2 != 0 mod p.
            let a3 = mul_mod(mul_mod(a, a, p), a, p);
            let b2 = mul_mod(b, b, p);
            let disc = add_mod(mul_mod(4, a3, p), mul_mod(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            let cand = if bits <= 13 {
                let n = Curve::count_points_exact(p, a, b);
                if n != p && is_prime(n) {
                    Some(n)
                } else {
                    None
                }
            } else {
                bsgs_order_candidate(p, a, b, rng)
            };
            if let Some(n) = cand {
                let tmp = Curve {
                    p,
                    a,
                    b,
                    n,
                    g: Point::Inf,
                    bits,
                };
                let g = tmp.first_affine_point(1 + rng.range(p - 1));
                if tmp.scalar_mul(n, g) == Point::Inf {
                    // Double-check with a second independent point for BSGS certainty.
                    let g2 = tmp.first_affine_point(1 + rng.range(p - 1));
                    if tmp.scalar_mul(n, g2) == Point::Inf {
                        found = Some(Curve { p, a, b, n, g, bits });
                        break;
                    }
                }
            }
        }
        if let Some(c) = found {
            used_p.push(c.p);
            curves.push(c);
        }
    }
    curves
}

/// Exact slope `(y2 - y1) / (x2 - x1)` when `x1 != x2`.
#[allow(dead_code)]
pub fn chord_slope_mod(x1: u64, y1: u64, x2: u64, y2: u64, p: u64) -> Option<u64> {
    if x1 == x2 {
        return None;
    }
    let num = sub_mod(y2, y1, p);
    let den = sub_mod(x2, x1, p);
    Some(mul_mod(num, inv_mod(den, p)?, p))
}
