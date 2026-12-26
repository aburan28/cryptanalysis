//! Short Weierstrass elliptic curves E(F_p): y^2 = x^3 + a*x + b,
//! exact prime-order curve generation via Shanks-Mestre BSGS, and
//! O(1)-RAM W = 16 negation-aware cycle-free Pollard rho.

use std::collections::HashMap;

use crate::arith::{
    is_prime_u64, mod_add, mod_inv, mod_mul, mod_neg, mod_sqrt, mod_sub, SplitMix64,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub gen: Point,
}

impl Curve {
    pub fn discriminant_core(&self) -> u64 {
        let a3 = mod_mul(mod_mul(self.a, self.a, self.p), self.a, self.p);
        let b2 = mod_mul(self.b, self.b, self.p);
        mod_add(mod_mul(4, a3, self.p), mod_mul(27, b2, self.p), self.p)
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => {
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let rhs = mod_add(
                    mod_add(mod_mul(x2, x, self.p), mod_mul(self.a, x, self.p), self.p),
                    self.b,
                    self.p,
                );
                lhs == rhs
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
                    let num = mod_add(
                        mod_mul(3, mod_mul(x1, x1, self.p), self.p),
                        self.a,
                        self.p,
                    );
                    let den = mod_add(y1, y1, self.p);
                    let Some(inv_den) = mod_inv(den, self.p) else {
                        return Point::Inf;
                    };
                    let lam = mod_mul(num, inv_den, self.p);
                    let x3 = mod_sub(mod_mul(lam, lam, self.p), mod_add(x1, x2, self.p), self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Aff(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_sub(x2, x1, self.p);
                    let inv_den = mod_inv(den, self.p).expect("distinct x mod prime p");
                    let lam = mod_mul(num, inv_den, self.p);
                    let x3 = mod_sub(mod_mul(lam, lam, self.p), mod_add(x1, x2, self.p), self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Aff(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: Point) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> Point {
        loop {
            let x = rng.gen_range(1, self.p);
            let x2 = mod_mul(x, x, self.p);
            let rhs = mod_add(
                mod_add(mod_mul(x2, x, self.p), mod_mul(self.a, x, self.p), self.p),
                self.b,
                self.p,
            );
            if let Some(y) = mod_sqrt(rhs, self.p) {
                if y != 0 {
                    let pt = Point::Aff(x, y);
                    debug_assert!(self.is_on_curve(pt));
                    return pt;
                }
            }
        }
    }
}

/// Find unique prime order N in the Hasse interval [p+1-2*sqrt(p), p+1+2*sqrt(p)]
/// using Shanks-Mestre BSGS on point P. Valid whenever p >= 2048 so N > 4*sqrt(p).
fn shanks_mestre_prime_order(curve: &Curve, pt: Point) -> Option<u64> {
    let p = curve.p;
    let bound = (2.0 * (p as f64).sqrt()).floor() as u64 + 1;
    let lo = (p + 1).saturating_sub(bound);
    let hi = p + 1 + bound;
    let span = hi - lo + 1;
    let m = ((span as f64).sqrt().ceil() as u64).max(2);

    let mut baby: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = Point::Inf;
    for j in 0..m {
        baby.entry(cur).or_insert(j);
        cur = curve.add(cur, pt);
    }
    let giant_step = cur; // +[m]P
    let mut g_cur = curve.scalar_mul(lo, pt);
    let mut found: Option<u64> = None;
    let steps = span / m + 2;
    for i in 0..=steps {
        if let Some(&j) = baby.get(&curve.neg(g_cur)) {
            let cand = lo + i * m + j;
            if cand >= lo
                && cand <= hi
                && cand != p
                && is_prime_u64(cand)
                && curve.scalar_mul(cand, pt) == Point::Inf
            {
                if found.is_some() {
                    return None;
                }
                found = Some(cand);
            }
        }
        g_cur = curve.add(g_cur, giant_step);
    }
    found
}

/// Generate a deterministic cold ordinary prime-order curve over a b-bit prime p
/// with N != p and j not in {0, 1728}.
pub fn generate_cold_prime_curve(bits: u32, rng: &mut SplitMix64) -> Curve {
    let lo_p = 1u64 << (bits - 1);
    let hi_p = 1u64 << bits;
    loop {
        let cand_p = rng.gen_range(lo_p, hi_p) | 1;
        if !is_prime_u64(cand_p) || cand_p % 4 != 3 {
            continue;
        }
        for _ in 0..48 {
            let a = rng.gen_range(1, cand_p);
            let b = rng.gen_range(1, cand_p);
            let mut c = Curve {
                bits,
                p: cand_p,
                a,
                b,
                order: 0,
                gen: Point::Inf,
            };
            if c.discriminant_core() == 0 {
                continue;
            }
            let pt = c.random_point(rng);
            if let Some(n) = shanks_mestre_prime_order(&c, pt) {
                c.order = n;
                c.gen = pt;
                return c;
            }
        }
    }
}

/// O(1)-RAM W = 16 negation-aware cycle-free Pollard rho (14 adding + 2 doubling
/// Teske walk with negation canonicalization & 2-cycle escape) using Brent's algorithm.
/// Returns (recovered_k, total_ec_ops, restarts).
pub fn pollard_rho_w16_neg(
    curve: &Curve,
    target: Point,
    rng: &mut SplitMix64,
) -> (u64, u64, u64) {
    let n = curve.order;
    let p = curve.p;
    let mut total_ops = 0u64;
    let mut restarts = 0u64;

    loop {
        let mut step_pts = [Point::Inf; 16];
        let mut step_a = [0u64; 16];
        let mut step_b = [0u64; 16];
        for i in 0..16 {
            let sa = rng.gen_range(1, n);
            let sb = rng.gen_range(1, n);
            step_a[i] = sa;
            step_b[i] = sb;
            step_pts[i] = curve.add(curve.scalar_mul(sa, curve.gen), curve.scalar_mul(sb, target));
        }

        let canon = |pt: Point, ca: u64, cb: u64| -> (Point, u64, u64) {
            match pt {
                Point::Inf => (Point::Inf, ca, cb),
                Point::Aff(x, y) => {
                    let ny = mod_neg(y, p);
                    if ny < y {
                        (Point::Aff(x, ny), mod_neg(ca, n), mod_neg(cb, n))
                    } else {
                        (pt, ca, cb)
                    }
                }
            }
        };

        let raw_step = |pt: Point, ca: u64, cb: u64, idx: usize, ops: &mut u64| -> (Point, u64, u64) {
            if idx >= 14 {
                // Doubling step breaks fruitless negation adding 4-cycles.
                let next = curve.add(pt, pt);
                *ops += 1;
                canon(next, mod_add(ca, ca, n), mod_add(cb, cb, n))
            } else {
                let next = curve.add(pt, step_pts[idx]);
                *ops += 1;
                canon(
                    next,
                    mod_add(ca, step_a[idx], n),
                    mod_add(cb, step_b[idx], n),
                )
            }
        };

        let walk_step = |pt: Point, ca: u64, cb: u64, ops: &mut u64| -> (Point, u64, u64) {
            let idx = match pt {
                Point::Inf => 0usize,
                Point::Aff(x, _) => ((x.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 60) as usize) & 15,
            };
            let (cp, cna, cnb) = raw_step(pt, ca, cb, idx, ops);
            let next_idx = match cp {
                Point::Inf => 0usize,
                Point::Aff(x, _) => ((x.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 60) as usize) & 15,
            };
            if idx < 14 && next_idx == idx {
                let alt = (idx + 1) % 14;
                raw_step(cp, cna, cnb, alt, ops)
            } else {
                (cp, cna, cnb)
            }
        };

        let init_a = rng.gen_range(1, n);
        let init_b = rng.gen_range(1, n);
        let init_pt = curve.add(
            curve.scalar_mul(init_a, curve.gen),
            curve.scalar_mul(init_b, target),
        );
        let (mut tort_p, mut tort_a, mut tort_b) = canon(init_pt, init_a, init_b);
        let (mut hare_p, mut hare_a, mut hare_b) =
            walk_step(tort_p, tort_a, tort_b, &mut total_ops);

        let mut power = 1u64;
        let mut lam = 1u64;
        let max_steps = 12 * ((n as f64).sqrt().ceil() as u64).max(16);
        let mut steps = 0u64;

        while tort_p != hare_p && steps < max_steps {
            if power == lam {
                tort_p = hare_p;
                tort_a = hare_a;
                tort_b = hare_b;
                power <<= 1;
                lam = 0;
            }
            let (np, na, nb) = walk_step(hare_p, hare_a, hare_b, &mut total_ops);
            hare_p = np;
            hare_a = na;
            hare_b = nb;
            lam += 1;
            steps += 1;
        }

        if tort_p == hare_p {
            // Try both + and - signs (due to negation canonicalization).
            for sign in [true, false] {
                let da = if sign {
                    mod_sub(tort_a, hare_a, n)
                } else {
                    mod_add(tort_a, hare_a, n)
                };
                let db = if sign {
                    mod_sub(hare_b, tort_b, n)
                } else {
                    mod_neg(mod_add(tort_b, hare_b, n), n)
                };
                if let Some(inv_db) = mod_inv(db, n) {
                    let k_cand = mod_mul(da, inv_db, n);
                    if curve.scalar_mul(k_cand, curve.gen) == target {
                        return (k_cand, total_ops, restarts);
                    }
                }
            }
        }
        restarts += 1;
    }
}
