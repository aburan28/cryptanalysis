#![forbid(unsafe_code)]

use crate::field::{is_prime_u64, CostCounter, Fp};
use crate::rng::Rng;

/// Affine point on short Weierstrass curve `E(F_p): y^2 = x^3 + A x + B`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Point {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub f: Fp,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub gen: Point,
}

impl Curve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => {
                let lhs = self.f.sqr_raw(y);
                let rhs = self.eval_rhs_raw(x);
                lhs == rhs
            }
        }
    }

    #[inline]
    pub fn eval_rhs_raw(&self, x: u64) -> u64 {
        let x2 = self.f.sqr_raw(x);
        let x3 = self.f.mul_raw(x2, x);
        let ax = self.f.mul_raw(self.a, x);
        self.f.add(self.f.add(x3, ax), self.b)
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => Point::Aff(x, self.f.neg(y)),
        }
    }

    pub fn add(&self, p: Point, q: Point, c: &mut CostCounter) -> Point {
        match (p, q) {
            (Point::Inf, r) | (r, Point::Inf) => r,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if self.f.add(y1, y2) == 0 {
                        return Point::Inf;
                    }
                    // Point doubling
                    let x1_2 = self.f.sqr(x1, c);
                    let num = self.f.add(self.f.add(self.f.add(x1_2, x1_2), x1_2), self.a);
                    let den = self.f.add(y1, y1);
                    let Some(inv_d) = self.f.inv(den, c) else {
                        return Point::Inf;
                    };
                    let lam = self.f.mul(num, inv_d, c);
                    let lam2 = self.f.sqr(lam, c);
                    let x3 = self.f.sub(self.f.sub(lam2, x1), x1);
                    let y3 = self.f.sub(self.f.mul(lam, self.f.sub(x1, x3), c), y1);
                    Point::Aff(x3, y3)
                } else {
                    let num = self.f.sub(y2, y1);
                    let den = self.f.sub(x2, x1);
                    let inv_d = self.f.inv(den, c).expect("x1 != x2");
                    let lam = self.f.mul(num, inv_d, c);
                    let lam2 = self.f.sqr(lam, c);
                    let x3 = self.f.sub(self.f.sub(lam2, x1), x2);
                    let y3 = self.f.sub(self.f.mul(lam, self.f.sub(x1, x3), c), y1);
                    Point::Aff(x3, y3)
                }
            }
        }
    }

    pub fn add_raw(&self, p: Point, q: Point) -> Point {
        let mut dummy = CostCounter::default();
        self.add(p, q, &mut dummy)
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: Point, c: &mut CostCounter) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base, c);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base, c);
            }
        }
        acc
    }

    pub fn scalar_mul_raw(&self, k: u64, base: Point) -> Point {
        let mut dummy = CostCounter::default();
        self.scalar_mul(k, base, &mut dummy)
    }

    pub fn sum_points_raw(&self, pts: &[Point]) -> Point {
        let mut acc = Point::Inf;
        for &pt in pts {
            acc = self.add_raw(acc, pt);
        }
        acc
    }

    /// Enumerates all canonical positive-y affine points `(x, y)` with `y <= p/2` (and `y != 0`).
    pub fn list_canonical_points(&self) -> Vec<Point> {
        let mut pts = Vec::new();
        let half = self.f.p / 2;
        let mut dummy = CostCounter::default();
        for x in 0..self.f.p {
            let rhs = self.eval_rhs_raw(x);
            if rhs == 0 {
                continue;
            }
            if let Some(y) = self.f.sqrt(rhs, &mut dummy) {
                let cy = if y <= half { y } else { self.f.neg(y) };
                pts.push(Point::Aff(x, cy));
            }
        }
        pts
    }
}

/// Exact group order `#E(F_p)` via Legendre-symbol sum (fast for `p < 2^17`).
pub fn count_curve_order(f: Fp, a: u64, b: u64) -> u64 {
    let mut sum: i64 = 0;
    for x in 0..f.p {
        let x2 = f.sqr_raw(x);
        let x3 = f.mul_raw(x2, x);
        let ax = f.mul_raw(a, x);
        let rhs = f.add(f.add(x3, ax), b);
        sum += f.legendre_raw(rhs) as i64;
    }
    ((f.p as i64) + 1 + sum) as u64
}

pub fn discriminant_nonzero(f: Fp, a: u64, b: u64) -> bool {
    let a2 = f.sqr_raw(a);
    let a3 = f.mul_raw(a2, a);
    let b2 = f.sqr_raw(b);
    let t1 = f.mul_raw(4, a3);
    let t2 = f.mul_raw(27, b2);
    f.add(t1, t2) != 0
}

pub fn random_prime_in_bits(bits: u32, rng: &mut Rng) -> u64 {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    loop {
        let cand = (lo + rng.gen_range(hi - lo + 1)) | 1;
        if cand > 5 && is_prime_u64(cand) {
            return cand;
        }
    }
}

/// Deterministically generates a cold prime-order non-anomalous `E(F_p)` curve of `bits`-bit prime `p`.
pub fn generate_prime_order_curve(bits: u32, rng: &mut Rng) -> Curve {
    loop {
        let p = random_prime_in_bits(bits, rng);
        let f = Fp::new(p);
        for _ in 0..40 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            if !discriminant_nonzero(f, a, b) {
                continue;
            }
            let order = count_curve_order(f, a, b);
            if order != p && is_prime_u64(order) {
                // Find first affine generator
                let mut dummy = CostCounter::default();
                let mut gen = Point::Inf;
                for x in 1..p {
                    let x2 = f.sqr_raw(x);
                    let x3 = f.mul_raw(x2, x);
                    let rhs = f.add(f.add(x3, f.mul_raw(a, x)), b);
                    if rhs != 0 {
                        if let Some(y) = f.sqrt(rhs, &mut dummy) {
                            gen = Point::Aff(x, y);
                            break;
                        }
                    }
                }
                let curve = Curve { f, a, b, order, gen };
                debug_assert_eq!(curve.scalar_mul_raw(order, gen), Point::Inf);
                return curve;
            }
        }
    }
}

/// Deterministically generates an elliptic curve `E_sub(F_p)` containing a planted odd-order
/// cyclic subgroup `H` of index `h in [16, 64]` and order `|H| >= 61` (for Panel 1 positive control).
pub fn generate_planted_subgroup_curve(bits: u32, rng: &mut Rng) -> (Curve, Vec<Point>, u64) {
    loop {
        let p = random_prime_in_bits(bits, rng);
        let f = Fp::new(p);
        for _ in 0..80 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            if !discriminant_nonzero(f, a, b) {
                continue;
            }
            let order = count_curve_order(f, a, b);
            // Look for cofactor h in [16, 64] such that sub_ord = order / h is an odd prime >= 61.
            let mut found_sub = None;
            for h in 16u64..=64 {
                if order.is_multiple_of(h) {
                    let sub_ord = order / h;
                    if sub_ord >= 61 && sub_ord % 2 == 1 && is_prime_u64(sub_ord) {
                        found_sub = Some((h, sub_ord));
                        break;
                    }
                }
            }
            let Some((cofactor, sub_ord)) = found_sub else {
                continue;
            };
            let mut dummy = CostCounter::default();
            let mut h_gen = Point::Inf;
            let curve_tmp = Curve {
                f,
                a,
                b,
                order,
                gen: Point::Inf,
            };
            for x in 1..p {
                let rhs = curve_tmp.eval_rhs_raw(x);
                if rhs != 0 {
                    if let Some(y) = f.sqrt(rhs, &mut dummy) {
                        let cand = curve_tmp.scalar_mul_raw(cofactor, Point::Aff(x, y));
                        if cand != Point::Inf
                            && curve_tmp.scalar_mul_raw(sub_ord, cand) == Point::Inf
                        {
                            h_gen = cand;
                            break;
                        }
                    }
                }
            }
            if h_gen == Point::Inf {
                continue;
            }
            // Enumerate H \ {O}.
            let mut subgroup_pts = Vec::with_capacity((sub_ord - 1) as usize);
            let mut cur = h_gen;
            for _ in 1..sub_ord {
                subgroup_pts.push(cur);
                cur = curve_tmp.add_raw(cur, h_gen);
            }
            debug_assert_eq!(cur, Point::Inf);
            let curve = Curve {
                f,
                a,
                b,
                order,
                gen: h_gen,
            };
            return (curve, subgroup_pts, sub_ord);
        }
    }
}

/// Genus-0 Pell conic `C(F_p): u^2 - D v^2 = 1` with group law
/// `(u1, v1) * (u2, v2) = (u1 u2 + D v1 v2, u1 v2 + v1 u2)` and identity `(1, 0)`.
#[derive(Clone, Copy, Debug)]
pub struct PellConic {
    pub f: Fp,
    pub d_param: u64,
    pub order: u64,
}

impl PellConic {
    pub fn mul(&self, p: (u64, u64), q: (u64, u64)) -> (u64, u64) {
        let u = self.f.add(
            self.f.mul_raw(p.0, q.0),
            self.f.mul_raw(self.d_param, self.f.mul_raw(p.1, q.1)),
        );
        let v = self
            .f
            .add(self.f.mul_raw(p.0, q.1), self.f.mul_raw(p.1, q.0));
        (u, v)
    }

    pub fn pow(&self, mut base: (u64, u64), mut exp: u64) -> (u64, u64) {
        let mut acc = (1u64, 0u64);
        while exp > 0 {
            if exp & 1 == 1 {
                acc = self.mul(acc, base);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.mul(base, base);
            }
        }
        acc
    }

    pub fn is_on(&self, pt: (u64, u64)) -> bool {
        let u2 = self.f.sqr_raw(pt.0);
        let dv2 = self.f.mul_raw(self.d_param, self.f.sqr_raw(pt.1));
        self.f.sub(u2, dv2) == 1
    }
}

/// Generates a genus-0 Pell conic `u^2 - D v^2 = 1` (with `D` QNR so `#C(F_p) = p + 1`)
/// containing a planted subgroup `H` of index `h in [16, 64]` and odd prime order `|H| >= 61`.
pub fn generate_planted_conic_subgroup(
    bits: u32,
    rng: &mut Rng,
) -> (PellConic, Vec<(u64, u64)>, u64) {
    loop {
        let p = random_prime_in_bits(bits, rng);
        let order = p + 1;
        let mut found = None;
        for h in 16u64..=64 {
            if order.is_multiple_of(h) {
                let sub_ord = order / h;
                if sub_ord >= 61 && sub_ord % 2 == 1 && is_prime_u64(sub_ord) {
                    found = Some((h, sub_ord));
                    break;
                }
            }
        }
        let Some((cofactor, sub_ord)) = found else {
            continue;
        };
        let f = Fp::new(p);
        // Find a QNR D
        let mut d_param = 2u64;
        while f.legendre_raw(d_param) != -1 {
            d_param += 1;
        }
        let conic = PellConic { f, d_param, order };
        // Parametrize points via stereographic projection t -> ((t^2 + D)/(t^2 - D), 2t/(t^2 - D))
        let mut h_gen = (1u64, 0u64);
        for t in 1..p {
            let t2 = f.sqr_raw(t);
            let den = f.sub(t2, d_param);
            let Some(inv_den) = f.inv_raw(den) else {
                continue;
            };
            let u = f.mul_raw(f.add(t2, d_param), inv_den);
            let v = f.mul_raw(f.add(t, t), inv_den);
            let pt = (u, v);
            debug_assert!(conic.is_on(pt));
            let cand = conic.pow(pt, cofactor);
            if cand != (1, 0) && conic.pow(cand, sub_ord) == (1, 0) {
                h_gen = cand;
                break;
            }
        }
        if h_gen == (1, 0) {
            continue;
        }
        let mut pts = Vec::with_capacity((sub_ord - 1) as usize);
        let mut cur = h_gen;
        for _ in 1..sub_ord {
            pts.push(cur);
            cur = conic.mul(cur, h_gen);
        }
        debug_assert_eq!(cur, (1, 0));
        return (conic, pts, sub_ord);
    }
}
