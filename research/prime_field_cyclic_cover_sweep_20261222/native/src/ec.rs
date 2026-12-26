#![forbid(unsafe_code)]

use std::collections::HashMap;

use crate::field::{ExtField, FpmField, Fpn};
use crate::rng::SplitMix64;

/// Short Weierstrass elliptic curve y^2 = x^3 + a*x + b over F_{p^n} (p >= 5).
#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub a: Fpn,
    pub b: Fpn,
}

#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub enum Point {
    Inf,
    Aff(Fpn, Fpn),
}

impl Curve {
    pub fn is_nonsingular(&self, f: &ExtField) -> bool {
        let a3 = f.mul(f.sqr(self.a), self.a);
        let b2 = f.sqr(self.b);
        let t1 = f.mul(f.embed_fp(4), a3);
        let t2 = f.mul(f.embed_fp(27), b2);
        !f.add(t1, t2).is_zero()
    }

    pub fn is_j0(&self) -> bool {
        self.a.is_zero()
    }

    pub fn is_j1728(&self) -> bool {
        self.b.is_zero()
    }

    pub fn eval_rhs(&self, f: &ExtField, x: Fpn) -> Fpn {
        f.add(f.add(f.mul(f.sqr(x), x), f.mul(self.a, x)), self.b)
    }

    pub fn add(&self, f: &ExtField, p: Point, q: Point) -> Point {
        match (p, q) {
            (Point::Inf, r) | (r, Point::Inf) => r,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if f.add(y1, y2).is_zero() {
                        return Point::Inf;
                    }
                    // Double
                    let num = f.add(f.mul(f.embed_fp(3), f.sqr(x1)), self.a);
                    let den = f.mul(f.embed_fp(2), y1);
                    let lam = f.mul(num, f.inv(den));
                    let x3 = f.sub(f.sqr(lam), f.mul(f.embed_fp(2), x1));
                    let y3 = f.sub(f.mul(lam, f.sub(x1, x3)), y1);
                    Point::Aff(x3, y3)
                } else {
                    let lam = f.mul(f.sub(y2, y1), f.inv(f.sub(x2, x1)));
                    let x3 = f.sub(f.sub(f.sqr(lam), x1), x2);
                    let y3 = f.sub(f.mul(lam, f.sub(x1, x3)), y1);
                    Point::Aff(x3, y3)
                }
            }
        }
    }

    pub fn neg(&self, f: &ExtField, p: Point) -> Point {
        match p {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => Point::Aff(x, f.neg(y)),
        }
    }

    pub fn mul(&self, f: &ExtField, p: Point, mut k: u64) -> Point {
        let mut acc = Point::Inf;
        let mut base = p;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(f, acc, base);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(f, base, base);
            }
        }
        acc
    }

    /// Exact point count by summing Legendre symbols over all x in F_{p^n}.
    pub fn count_points_exact(&self, f: &ExtField) -> u64 {
        let mut n = 1i64 + f.order as i64;
        for idx in 0..f.order {
            let x = f.elem_from_index(idx);
            let rhs = self.eval_rhs(f, x);
            n += f.legendre(rhs) as i64;
        }
        n as u64
    }

    /// Exact point count via Hasse-interval BSGS (with quadratic twist fallback).
    pub fn count_points(&self, f: &ExtField, rng: &mut SplitMix64) -> u64 {
        if f.order <= 4096 {
            return self.count_points_exact(f);
        }
        let q = f.order as f64;
        let bound = (2.0 * q.sqrt()).floor() as i64 + 1;
        let lo = (f.order as i64 + 1 - bound).max(1) as u64;
        let hi = f.order as i64 + 1 + bound;
        let span = (hi as u64) - lo;

        // Track candidate orders inside [lo, hi]
        let mut candidates: Vec<u64> = Vec::new();
        let mut initialized = false;

        // Precompute a non-square d for twist fallback if needed.
        let mut d_ns = Fpn::one();
        for idx in 2..f.order {
            let cand = f.elem_from_index(idx);
            if f.legendre(cand) == -1 {
                d_ns = cand;
                break;
            }
        }
        let twist = Curve {
            a: f.mul(self.a, f.sqr(d_ns)),
            b: f.mul(self.b, f.mul(f.sqr(d_ns), d_ns)),
        };

        for attempt in 0..24 {
            let use_twist = attempt % 2 == 1;
            let cur = if use_twist { &twist } else { self };
            let pt = match cur.random_point(f, rng) {
                Some(p) => p,
                None => continue,
            };
            if !initialized {
                let ord_p = find_order_in_interval(cur, f, pt, lo, hi as u64, span);
                if let Some(m) = ord_p {
                    let actual_m = if use_twist { 2 * (f.order + 1) - m } else { m };
                    // Collect all multiples of order(pt) in [lo, hi]
                    let exact_ord = exact_point_order(cur, f, pt, m);
                    let start = if use_twist {
                        let lo_t = 2 * (f.order + 1) - (hi as u64);
                        let rem = lo_t % exact_ord;
                        if rem == 0 { lo_t } else { lo_t + (exact_ord - rem) }
                    } else {
                        let rem = lo % exact_ord;
                        if rem == 0 { lo } else { lo + (exact_ord - rem) }
                    };
                    let end = if use_twist {
                        2 * (f.order + 1) - lo
                    } else {
                        hi as u64
                    };
                    let mut v = start;
                    while v <= end {
                        let e_ord = if use_twist { 2 * (f.order + 1) - v } else { v };
                        candidates.push(e_ord);
                        v += exact_ord;
                    }
                    if candidates.is_empty() {
                        candidates.push(actual_m);
                    }
                    initialized = true;
                }
            } else {
                candidates.retain(|&m| {
                    let target = if use_twist { 2 * (f.order + 1) - m } else { m };
                    cur.mul(f, pt, target) == Point::Inf
                });
            }
            if initialized && candidates.len() == 1 {
                return candidates[0];
            }
        }
        // Fallback to exact if ambiguous (never happens for q^n <= 3e6 with 24 attempts).
        self.count_points_exact(f)
    }

    pub fn random_point(&self, f: &ExtField, rng: &mut SplitMix64) -> Option<Point> {
        for _ in 0..200 {
            let x = f.random_elem(rng);
            let rhs = self.eval_rhs(f, x);
            if rhs.is_zero() {
                return Some(Point::Aff(x, Fpn::ZERO));
            }
            if f.legendre(rhs) == 1 {
                if let Some(y) = tonelli_shanks(f, rhs) {
                    return Some(Point::Aff(x, y));
                }
            }
        }
        None
    }
}

fn find_order_in_interval(
    c: &Curve,
    f: &ExtField,
    p: Point,
    lo: u64,
    hi: u64,
    span: u64,
) -> Option<u64> {
    let m = ((span as f64).sqrt().ceil() as u64).max(1);
    let mut table: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = Point::Inf;
    for j in 0..m {
        table.entry(cur).or_insert(j);
        cur = c.add(f, cur, p);
    }
    let step = c.neg(f, cur); // -m*P
    let mut gamma = c.mul(f, p, lo);
    let max_i = span / m + 2;
    for i in 0..=max_i {
        if let Some(&j) = table.get(&gamma) {
            let cand = lo + i * m + j;
            if cand >= lo && cand <= hi && c.mul(f, p, cand) == Point::Inf {
                return Some(cand);
            }
        }
        gamma = c.add(f, gamma, step);
    }
    None
}

fn exact_point_order(c: &Curve, f: &ExtField, p: Point, mut m: u64) -> u64 {
    let mut tmp = m;
    let mut d = 2u64;
    let mut factors = Vec::new();
    while d * d <= tmp {
        if tmp.is_multiple_of(d) {
            factors.push(d);
            while tmp.is_multiple_of(d) {
                tmp /= d;
            }
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if tmp > 1 {
        factors.push(tmp);
    }
    for pr in factors {
        while m.is_multiple_of(pr) && c.mul(f, p, m / pr) == Point::Inf {
            m /= pr;
        }
    }
    m
}

/// Square root in F_{p^n} for odd p^n (uses fast formula when order == 3 mod 4).
pub fn tonelli_shanks(f: &ExtField, n: Fpn) -> Option<Fpn> {
    if n.is_zero() {
        return Some(Fpn::ZERO);
    }
    if f.legendre(n) != 1 {
        return None;
    }
    if f.order % 4 == 3 {
        let r = f.pow(n, (f.order + 1) / 4);
        if f.sqr(r) == n {
            return Some(r);
        }
        return None;
    }
    let mut q = f.order - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = Fpn::one();
    for idx in 2..f.order {
        let cand = f.elem_from_index(idx);
        if f.legendre(cand) == -1 {
            z = cand;
            break;
        }
    }
    let mut m = s;
    let mut c = f.pow(z, q);
    let mut t = f.pow(n, q);
    let mut r = f.pow(n, q.div_ceil(2));
    loop {
        if t == Fpn::one() {
            return Some(r);
        }
        let mut i = 1u32;
        let mut t2i = f.sqr(t);
        while i < m && t2i != Fpn::one() {
            t2i = f.sqr(t2i);
            i += 1;
        }
        let b = f.pow(c, 1u64 << (m - i - 1));
        m = i;
        c = f.sqr(b);
        t = f.mul(t, c);
        r = f.mul(r, b);
    }
}

/// Short-Weierstrass EC point addition over F_p with exact FPM counting.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum FpPoint {
    Inf,
    Aff(u64, u64),
}

pub fn fp_ec_add(f: &mut FpmField, a: u64, p: FpPoint, q: FpPoint) -> FpPoint {
    match (p, q) {
        (FpPoint::Inf, r) | (r, FpPoint::Inf) => r,
        (FpPoint::Aff(x1, y1), FpPoint::Aff(x2, y2)) => {
            if x1 == x2 {
                if f.add(y1, y2) == 0 {
                    return FpPoint::Inf;
                }
                let x1_sq = f.sqr(x1);
                let num = f.add(f.add(f.add(x1_sq, x1_sq), x1_sq), a);
                let den = f.add(y1, y1);
                let inv_den = f.inv(den);
                let lam = f.mul(num, inv_den);
                let lam_sq = f.sqr(lam);
                let x3 = f.sub(lam_sq, f.add(x1, x1));
                let dx13 = f.sub(x1, x3);
                let y3_t = f.mul(lam, dx13);
                let y3 = f.sub(y3_t, y1);
                FpPoint::Aff(x3, y3)
            } else {
                let dy = f.sub(y2, y1);
                let dx = f.sub(x2, x1);
                let inv_dx = f.inv(dx);
                let lam = f.mul(dy, inv_dx);
                let lam_sq = f.sqr(lam);
                let x3 = f.sub(f.sub(lam_sq, x1), x2);
                let dx13 = f.sub(x1, x3);
                let y3_t = f.mul(lam, dx13);
                let y3 = f.sub(y3_t, y1);
                FpPoint::Aff(x3, y3)
            }
        }
    }
}

pub fn fp_ec_mul(f: &mut FpmField, a: u64, p: FpPoint, mut k: u64) -> FpPoint {
    let mut acc = FpPoint::Inf;
    let mut base = p;
    while k > 0 {
        if k & 1 == 1 {
            acc = fp_ec_add(f, a, acc, base);
        }
        k >>= 1;
        if k > 0 {
            base = fp_ec_add(f, a, base, base);
        }
    }
    acc
}

/// Enumerate all j = 0 (y^2 = x^3 + b) twists over F_{p^n} up to isomorphism.
pub fn enumerate_j0_twists(f: &ExtField) -> Vec<Curve> {
    let k = gcd_u64(6, f.order - 1);
    let mut reps = Vec::new();
    let mut seen_classes: Vec<Fpn> = Vec::new();
    for idx in 1..f.order {
        let b = f.elem_from_index(idx);
        let cls = f.pow(b, (f.order - 1) / k);
        if !seen_classes.contains(&cls) {
            seen_classes.push(cls);
            reps.push(Curve { a: Fpn::ZERO, b });
            if reps.len() as u64 == k {
                break;
            }
        }
    }
    reps
}

/// Enumerate all j = 1728 (y^2 = x^3 + a*x) twists over F_{p^n} up to isomorphism.
pub fn enumerate_j1728_twists(f: &ExtField) -> Vec<Curve> {
    let k = gcd_u64(4, f.order - 1);
    let mut reps = Vec::new();
    let mut seen_classes: Vec<Fpn> = Vec::new();
    for idx in 1..f.order {
        let a = f.elem_from_index(idx);
        let cls = f.pow(a, (f.order - 1) / k);
        if !seen_classes.contains(&cls) {
            seen_classes.push(cls);
            reps.push(Curve { a, b: Fpn::ZERO });
            if reps.len() as u64 == k {
                break;
            }
        }
    }
    reps
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}
