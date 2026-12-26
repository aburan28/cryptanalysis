//! Short Weierstrass prime-order curves E(F_p), exact point counting, BSGS, and cycle-free Pollard rho.

use std::collections::HashMap;

use crate::arith::{
    is_prime_u64, legendre, mod_add, mod_inv, mod_mul, mod_neg, mod_sqrt, mod_sub,
    sample_prime_bits, SplitMix64,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub gen: Point,
    pub is_j0: bool,
}

impl Curve {
    pub fn on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => {
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let rhs = mod_add(mod_add(x3, mod_mul(self.a, x, self.p), self.p), self.b, self.p);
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

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, self.p), self.p), self.a, self.p);
                    let den = mod_mul(2, y1, self.p);
                    let lam = mod_mul(num, mod_inv(den, self.p).expect("nonzero 2y"), self.p);
                    let x3 = mod_sub(mod_mul(lam, lam, self.p), mod_mul(2, x1, self.p), self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_sub(x2, x1, self.p);
                    let lam = mod_mul(num, mod_inv(den, self.p).expect("x1 != x2"), self.p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn mul(&self, mut k: u64, pt: Point) -> Point {
        let mut res = Point::Inf;
        let mut base = pt;
        while k > 0 {
            if (k & 1) == 1 {
                res = self.add(res, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        res
    }
}

pub fn count_points_exact(p: u64, a: u64, b: u64) -> u64 {
    let mut cnt = 1i64; // point at infinity
    for x in 0..p {
        let x2 = mod_mul(x, x, p);
        let x3 = mod_mul(x2, x, p);
        let rhs = mod_add(mod_add(x3, mod_mul(a, x, p), p), b, p);
        cnt += 1 + i64::from(legendre(rhs, p));
    }
    cnt as u64
}

pub fn find_first_point(p: u64, a: u64, b: u64) -> Option<Point> {
    for x in 1..p {
        let x2 = mod_mul(x, x, p);
        let x3 = mod_mul(x2, x, p);
        let rhs = mod_add(mod_add(x3, mod_mul(a, x, p), p), b, p);
        if let Some(y) = mod_sqrt(rhs, p) {
            if y != 0 {
                return Some(Point::Affine(x, y));
            }
        }
    }
    None
}

/// Fast exact prime-order certification for `p > 16384` using BSGS in the Hasse interval.
/// Because `2 * (p + 1 - 2*sqrt(p)) > p + 1 + 2*sqrt(p)` for all `p > 37`, if a nonzero
/// point `P` satisfies `[N]P = O` for a prime `N` in `[p + 1 - 2*sqrt(p), p + 1 + 2*sqrt(p)]`,
/// then `ord(P) = N` and `#E(F_p) = N` unconditionally!
pub fn fast_prime_order_check(p: u64, a: u64, b: u64, gen: Point) -> Option<u64> {
    if p <= 16384 {
        let ord = count_points_exact(p, a, b);
        return if is_prime_u64(ord) { Some(ord) } else { None };
    }
    let c = Curve {
        p,
        a,
        b,
        order: 0,
        gen,
        is_j0: a == 0,
    };
    let bound = (2.0 * (p as f64).sqrt()).ceil() as u64 + 1;
    let lo = (p + 1).saturating_sub(bound);
    let hi = p + 1 + bound;
    let span = hi - lo + 1;
    let m = (span as f64).sqrt().ceil() as u64;
    let m = m.max(1);

    let mut table: HashMap<Point, u64> = HashMap::with_capacity((m + 1) as usize);
    let mut cur = Point::Inf;
    for j in 0..m {
        table.entry(cur).or_insert(j);
        cur = c.add(cur, gen);
    }
    let giant = c.neg(cur); // -[m]P
    let mut gamma = c.mul(lo, gen);
    // Note: `[lo + i*m + j]P == O` <=> `[lo + i*m]P == -[j]P`, so check `c.neg(gamma)` in table!
    let steps = span.div_ceil(m);
    for i in 0..=steps {
        let neg_gamma = c.neg(gamma);
        if let Some(&j) = table.get(&neg_gamma) {
            let cand = lo + i * m + j;
            if cand >= lo && cand <= hi && is_prime_u64(cand) && c.mul(cand, gen) == Point::Inf {
                return Some(cand);
            }
        }
        gamma = c.add(gamma, cur); // +[m]P
    }
    let _ = giant;
    None
}

/// Sample a strictly prime-order curve (`h = 1`) over a prime of bit-length `prime_bits`
/// with prime order `order > min_order`.
pub fn sample_prime_order_curve(
    rng: &mut SplitMix64,
    prime_bits: u32,
    min_order: u64,
    j0: bool,
) -> Curve {
    loop {
        let p = sample_prime_bits(rng, prime_bits, false, j0);
        for _ in 0..64 {
            let a = if j0 { 0 } else { 1 + rng.gen_range(p - 1) };
            let b = 1 + rng.gen_range(p - 1);
            // Discriminant: 4 a^3 + 27 b^2 != 0 mod p
            let a3 = mod_mul(mod_mul(a, a, p), a, p);
            let b2 = mod_mul(b, b, p);
            let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            let Some(gen) = find_first_point(p, a, b) else {
                continue;
            };
            let Some(order) = fast_prime_order_check(p, a, b, gen) else {
                continue;
            };
            if order <= min_order || order == p {
                continue;
            }
            let c = Curve {
                p,
                a,
                b,
                order,
                gen,
                is_j0: j0,
            };
            if c.on_curve(gen) && c.mul(order, gen) == Point::Inf {
                return c;
            }
        }
    }
}

/// Exact Baby-Step Giant-Step on prime-order subgroup <P> for target Q.
/// Returns `(k_recovered, group_ops)`.
pub fn bsgs_solve(curve: &Curve, target: Point, bound_n: u64) -> (u64, u64) {
    let m = (bound_n as f64).sqrt().ceil() as u64;
    let m = m.max(1);
    let mut table: HashMap<Point, u64> = HashMap::with_capacity((m + 1) as usize);
    let mut cur = Point::Inf;
    let mut ops = 0u64;
    for j in 0..m {
        table.insert(cur, j);
        cur = curve.add(cur, curve.gen);
        ops += 1;
    }
    let giant = curve.neg(cur); // -[m]P
    let mut gamma = target;
    for i in 0..=m {
        if let Some(&j) = table.get(&gamma) {
            let k = i * m + j;
            let k_mod = k % curve.order;
            if curve.mul(k_mod, curve.gen) == target {
                return (k_mod, ops);
            }
        }
        gamma = curve.add(gamma, giant);
        ops += 1;
    }
    panic!("BSGS failed to find discrete log");
}

/// Cycle-free Teske W=16 Pollard rho with Brent cycle detection and deterministic restart.
/// Returns `(k_recovered, total_group_ops, restarts)`.
pub fn pollard_rho_solve(
    curve: &Curve,
    target: Point,
    width: usize,
    rng: &mut SplitMix64,
) -> (u64, u64, u32) {
    let n = curve.order;
    let mut total_ops = 0u64;
    let mut restarts = 0u32;

    loop {
        let mut step_u = Vec::with_capacity(width);
        let mut step_v = Vec::with_capacity(width);
        let mut step_pt = Vec::with_capacity(width);
        for _ in 0..width {
            let u = 1 + rng.gen_range(n - 1);
            let v = 1 + rng.gen_range(n - 1);
            let pt = curve.add(curve.mul(u, curve.gen), curve.mul(v, target));
            step_u.push(u);
            step_v.push(v);
            step_pt.push(pt);
        }
        // Charge 2*W ops for step-table setup.
        total_ops += (2 * width) as u64;

        let step = |pt: Point, a: u64, b: u64| -> (Point, u64, u64) {
            let idx = match pt {
                Point::Inf => 0,
                Point::Affine(x, _) => (x as usize) % width,
            };
            let npt = curve.add(pt, step_pt[idx]);
            let na = mod_add(a, step_u[idx], n);
            let nb = mod_add(b, step_v[idx], n);
            (npt, na, nb)
        };

        let a0 = 1 + rng.gen_range(n - 1);
        let b0 = 1 + rng.gen_range(n - 1);
        let p0 = curve.add(curve.mul(a0, curve.gen), curve.mul(b0, target));

        // Brent cycle detection
        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tort = (p0, a0, b0);
        let mut hare = step(p0, a0, b0);
        total_ops += 1;

        while tort.0 != hare.0 {
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step(hare.0, hare.1, hare.2);
            total_ops += 1;
            lam += 1;
        }

        let da = mod_sub(tort.1, hare.1, n);
        let db = mod_sub(hare.2, tort.2, n);
        if db != 0 {
            if let Some(inv_db) = mod_inv(db, n) {
                let k = mod_mul(da, inv_db, n);
                if curve.mul(k, curve.gen) == target {
                    return (k, total_ops, restarts);
                }
            }
        }
        restarts += 1;
    }
}
