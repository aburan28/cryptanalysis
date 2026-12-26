#![forbid(unsafe_code)]

use std::collections::HashMap;

use crate::fp::{
    is_prime, jacobi_symbol, mod_add, mod_inv, mod_inv_raw, mod_mul, mod_mul_raw, mod_neg,
    mod_sqrt, mod_sub, FmulCounter,
};
use crate::prng::SplitMix64;

/// Affine point on short Weierstrass curve `y^2 = x^3 + a x + b (mod p)`.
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
    pub n: u64,
    pub g: Point,
}

impl Curve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => {
                let lhs = mod_mul_raw(y, y, self.p);
                let x2 = mod_mul_raw(x, x, self.p);
                let x3 = mod_mul_raw(x2, x, self.p);
                let ax = mod_mul_raw(self.a, x, self.p);
                let rhs = mod_add(mod_add(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    #[inline]
    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => Point::Aff(x, mod_neg(y, self.p)),
        }
    }

    /// Affine point addition (uncounted).
    pub fn add_raw(&self, p1: Point, p2: Point) -> Point {
        let p = self.p;
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return Point::Inf;
                    }
                    // Point doubling
                    let x1_sq = mod_mul_raw(x1, x1, p);
                    let num = mod_add(mod_mul_raw(3, x1_sq, p), self.a, p);
                    let den = mod_add(y1, y1, p);
                    let inv = mod_inv_raw(den, p).expect("nonzero 2y");
                    let lam = mod_mul_raw(num, inv, p);
                    let x3 = mod_sub(mod_sub(mod_mul_raw(lam, lam, p), x1, p), x2, p);
                    let y3 = mod_sub(mod_mul_raw(lam, mod_sub(x1, x3, p), p), y1, p);
                    Point::Aff(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    let inv = mod_inv_raw(den, p).expect("distinct x");
                    let lam = mod_mul_raw(num, inv, p);
                    let x3 = mod_sub(mod_sub(mod_mul_raw(lam, lam, p), x1, p), x2, p);
                    let y3 = mod_sub(mod_mul_raw(lam, mod_sub(x1, x3, p), p), y1, p);
                    Point::Aff(x3, y3)
                }
            }
        }
    }

    /// Affine point addition with exact `FmulCounter`.
    pub fn add_counted(&self, p1: Point, p2: Point, cnt: &mut FmulCounter) -> Point {
        let p = self.p;
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return Point::Inf;
                    }
                    let x1_sq = mod_mul(x1, x1, p, cnt);
                    let num = mod_add(mod_mul(3, x1_sq, p, cnt), self.a, p);
                    let den = mod_add(y1, y1, p);
                    let inv = mod_inv(den, p, cnt).expect("nonzero 2y");
                    let lam = mod_mul(num, inv, p, cnt);
                    let lam2 = mod_mul(lam, lam, p, cnt);
                    let x3 = mod_sub(mod_sub(lam2, x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p, cnt), y1, p);
                    Point::Aff(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    let inv = mod_inv(den, p, cnt).expect("distinct x");
                    let lam = mod_mul(num, inv, p, cnt);
                    let lam2 = mod_mul(lam, lam, p, cnt);
                    let x3 = mod_sub(mod_sub(lam2, x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p, cnt), y1, p);
                    Point::Aff(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul_raw(&self, mut k: u64, mut base: Point) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add_raw(acc, base);
            }
            k >>= 1;
            if k > 0 {
                base = self.add_raw(base, base);
            }
        }
        acc
    }

    /// Canonical `<-1>`-quotient point representative `(x, min(y, p - y))`.
    #[inline]
    pub fn canonical_neg(&self, pt: Point) -> (Point, bool) {
        match pt {
            Point::Inf => (Point::Inf, false),
            Point::Aff(x, y) => {
                let ny = mod_neg(y, self.p);
                if ny < y {
                    (Point::Aff(x, ny), true)
                } else {
                    (Point::Aff(x, y), false)
                }
            }
        }
    }

    /// Lift an abscissa `x in F_p` to its canonical curve point `(x, min(y, p - y))` if on curve.
    pub fn lift_x_canonical(&self, x: u64) -> Option<Point> {
        let x2 = mod_mul_raw(x, x, self.p);
        let x3 = mod_mul_raw(x2, x, self.p);
        let rhs = mod_add(mod_add(x3, mod_mul_raw(self.a, x, self.p), self.p), self.b, self.p);
        let y = mod_sqrt(rhs, self.p)?;
        let ny = mod_neg(y, self.p);
        Some(Point::Aff(x, y.min(ny)))
    }
}

/// Exact group order `#E(F_p) = 1 + p + sum_{x=0}^{p-1} (x^3 + a x + b / p)`.
pub fn count_curve_order(p: u64, a: u64, b: u64) -> u64 {
    let mut sum: i64 = 1 + (p as i64);
    for x in 0..p {
        let x2 = mod_mul_raw(x, x, p);
        let x3 = mod_mul_raw(x2, x, p);
        let rhs = mod_add(mod_add(x3, mod_mul_raw(a, x, p), p), b, p);
        sum += jacobi_symbol(rhs, p);
    }
    sum as u64
}

/// Generate a deterministic prime-order non-anomalous curve `E(F_p)` for a given prime `p`.
pub fn gen_prime_order_curve_for_p(p: u64, rng: &mut SplitMix64) -> Option<Curve> {
    for _ in 0..2000 {
        let a = rng.gen_inclusive(1, p - 1);
        let b = rng.gen_inclusive(1, p - 1);
        // Check non-singular: 4a^3 + 27b^2 != 0 mod p.
        let a2 = mod_mul_raw(a, a, p);
        let a3 = mod_mul_raw(a2, a, p);
        let b2 = mod_mul_raw(b, b, p);
        let disc = mod_add(mod_mul_raw(4, a3, p), mod_mul_raw(27, b2, p), p);
        if disc == 0 {
            continue;
        }
        let n = count_curve_order(p, a, b);
        if n == p || n <= 5 || !is_prime(n) {
            continue;
        }
        // Find a generator G (any non-infinity point since N is prime).
        for x in 1..p {
            let x2 = mod_mul_raw(x, x, p);
            let x3 = mod_mul_raw(x2, x, p);
            let rhs = mod_add(mod_add(x3, mod_mul_raw(a, x, p), p), b, p);
            if rhs == 0 {
                continue;
            }
            if let Some(y) = mod_sqrt(rhs, p) {
                let g = Point::Aff(x, y.min(mod_neg(y, p)));
                let c = Curve { p, a, b, n, g };
                debug_assert!(c.is_on_curve(g));
                debug_assert_eq!(c.scalar_mul_raw(n, g), Point::Inf);
                return Some(c);
            }
        }
    }
    None
}

/// Generate `count` deterministic prime-order curves with distinct primes in `[p_lo, p_hi]`.
pub fn gen_curves_in_range(
    p_lo: u64,
    p_hi: u64,
    count: usize,
    rng: &mut SplitMix64,
) -> Vec<Curve> {
    let mut curves = Vec::with_capacity(count);
    let mut used_p = Vec::new();
    while curves.len() < count {
        let cand = rng.gen_inclusive(p_lo, p_hi) | 1;
        if cand < p_lo || cand > p_hi || !is_prime(cand) || used_p.contains(&cand) {
            continue;
        }
        if let Some(c) = gen_prime_order_curve_for_p(cand, rng) {
            used_p.push(cand);
            curves.push(c);
        }
    }
    curves.sort_by_key(|c| c.p);
    curves
}

/// Exact BSGS table for fast exact `dlog_G(P)` evaluation on `12b..18b` curves.
pub struct BsgsTable {
    m: u64,
    baby: HashMap<Point, u64>,
    neg_m_g: Point,
}

impl BsgsTable {
    pub fn build(curve: &Curve) -> Self {
        let m = ((curve.n as f64).sqrt().ceil() as u64).max(1);
        let mut baby = HashMap::with_capacity(m as usize + 1);
        let mut cur = Point::Inf;
        for j in 0..m {
            baby.insert(cur, j);
            cur = curve.add_raw(cur, curve.g);
        }
        let neg_m_g = curve.neg(cur); // -m G
        Self { m, baby, neg_m_g }
    }

    pub fn dlog(&self, curve: &Curve, q: Point) -> u64 {
        let mut gamma = q;
        for i in 0..=self.m {
            if let Some(&j) = self.baby.get(&gamma) {
                let k = (i * self.m + j) % curve.n;
                debug_assert_eq!(curve.scalar_mul_raw(k, curve.g), q);
                return k;
            }
            gamma = curve.add_raw(gamma, self.neg_m_g);
        }
        unreachable!("BSGS must find exact dlog on prime-order curve");
    }
}

/// Result of a live `W = 16` negation-map (`<-1>`) Pollard rho solve.
#[derive(Clone, Debug)]
pub struct RhoResult {
    pub k_rec: u64,
    pub steps: u64,
    pub fmuls: u64,
    pub restarts: u64,
}

/// `W = 16` negation-map (`<-1>`) Brent Pollard rho with `O(1)` memory and fruitless-cycle escape.
pub fn pollard_rho_w16_neg(
    curve: &Curve,
    target: Point,
    rng: &mut SplitMix64,
) -> RhoResult {
    const W: usize = 16;
    let n = curve.n;
    let mut total_steps = 0u64;
    let mut cnt = FmulCounter::default();
    let mut restarts = 0u64;

    loop {
        // Build W = 16 random linear-combination walk steps: R_i = u_i G + v_i Q.
        let mut u = [0u64; W];
        let mut v = [0u64; W];
        let mut r_pts = [Point::Inf; W];
        for i in 0..W {
            u[i] = rng.gen_inclusive(1, n - 1);
            v[i] = rng.gen_inclusive(1, n - 1);
            let ug = curve.scalar_mul_raw(u[i], curve.g);
            let vq = curve.scalar_mul_raw(v[i], target);
            r_pts[i] = curve.add_counted(ug, vq, &mut cnt);
        }

        let step_fn = |pt: Point, a: u64, b: u64, cnt: &mut FmulCounter| -> (Point, u64, u64) {
            let idx = match pt {
                Point::Inf => 0,
                Point::Aff(x, _) => (x as usize) & (W - 1),
            };
            let nxt_raw = curve.add_counted(pt, r_pts[idx], cnt);
            let na_raw = mod_add(a, u[idx], n);
            let nb_raw = mod_add(b, v[idx], n);
            let (nxt, flipped) = curve.canonical_neg(nxt_raw);
            let nxt_idx = match nxt {
                Point::Inf => 0,
                Point::Aff(x, _) => (x as usize) & (W - 1),
            };
            // Memoryless Bos-Kleinjung-Lenstra 2-cycle escape under <-1> negation map:
            // if canonical_neg flipped sign AND landed in the same bucket `idx`,
            // `nxt + R_idx` would return to `-pt ~ pt`. Escape deterministically via 2*pt.
            if flipped && nxt_idx == idx {
                let dbl_raw = curve.add_counted(pt, pt, cnt);
                let da_raw = mod_add(a, a, n);
                let db_raw = mod_add(b, b, n);
                let (dbl, dfl) = curve.canonical_neg(dbl_raw);
                if dfl {
                    (dbl, mod_neg(da_raw, n), mod_neg(db_raw, n))
                } else {
                    (dbl, da_raw, db_raw)
                }
            } else if flipped {
                (nxt, mod_neg(na_raw, n), mod_neg(nb_raw, n))
            } else {
                (nxt, na_raw, nb_raw)
            }
        };

        // Random starting point.
        let mut a0 = rng.gen_inclusive(1, n - 1);
        let mut b0 = rng.gen_inclusive(1, n - 1);
        let start_raw = curve.add_counted(
            curve.scalar_mul_raw(a0, curve.g),
            curve.scalar_mul_raw(b0, target),
            &mut cnt,
        );
        let (mut x_t, fl0) = curve.canonical_neg(start_raw);
        if fl0 {
            a0 = mod_neg(a0, n);
            b0 = mod_neg(b0, n);
        }
        let mut a_t = a0;
        let mut b_t = b0;

        // Brent cycle detection on canonical <-1>-quotient states.
        let (mut x_h, mut a_h, mut b_h) = step_fn(x_t, a_t, b_t, &mut cnt);
        total_steps += 1;
        let mut power = 1u64;
        let mut lam = 1u64;
        let max_steps_this_walk = ((n as f64).sqrt() * 24.0) as u64 + 512;
        let mut walk_steps = 1u64;
        let mut found = None;

        while walk_steps < max_steps_this_walk {
            if x_t == x_h {
                // Collision in <-1>-quotient: either (a_t - a_h)G = (b_h - b_t)Q or (a_t + a_h)G = -(b_t + b_h)Q.
                let db1 = mod_sub(b_h, b_t, n);
                if db1 != 0 {
                    let da1 = mod_sub(a_t, a_h, n);
                    let cand = mod_mul_raw(da1, mod_inv_raw(db1, n).expect("prime N"), n);
                    if curve.scalar_mul_raw(cand, curve.g) == target {
                        found = Some(cand);
                        break;
                    }
                }
                let db2 = mod_add(b_h, b_t, n);
                if db2 != 0 {
                    let da2 = mod_neg(mod_add(a_t, a_h, n), n);
                    let cand = mod_mul_raw(da2, mod_inv_raw(db2, n).expect("prime N"), n);
                    if curve.scalar_mul_raw(cand, curve.g) == target {
                        found = Some(cand);
                        break;
                    }
                }
                // Fruitless cycle (e.g. 2-cycle under <-1>): escape via fresh walk seed.
                break;
            }
            if power == lam {
                x_t = x_h;
                a_t = a_h;
                b_t = b_h;
                power <<= 1;
                lam = 0;
            }
            let (nx, na, nb) = step_fn(x_h, a_h, b_h, &mut cnt);
            x_h = nx;
            a_h = na;
            b_h = nb;
            lam += 1;
            walk_steps += 1;
            total_steps += 1;
        }

        if let Some(k_rec) = found {
            debug_assert_eq!(curve.scalar_mul_raw(k_rec, curve.g), target);
            return RhoResult {
                k_rec,
                steps: total_steps,
                fmuls: cnt.fmuls,
                restarts,
            };
        }
        restarts += 1;
    }
}
