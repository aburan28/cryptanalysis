//! Short-Weierstrass elliptic curves over prime fields `F_p`, counted affine & Jacobian
//! arithmetic, and deterministic synthetic curve generators (prime-order & composite-order).

use std::collections::HashMap;

use crate::fp::{
    distinct_prime_factors, gcd, is_prime, isqrt_ceil, legendre, mod_add, mod_inv_c, mod_mul,
    mod_mul_c, mod_sqr_c, mod_sqrt, mod_sub, FieldCounter, SplitMix64,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct JacPoint {
    pub x: u64,
    pub y: u64,
    pub z: u64,
}

impl JacPoint {
    #[inline]
    pub fn inf() -> Self {
        Self { x: 0, y: 1, z: 0 }
    }

    #[inline]
    pub fn from_affine(pt: Point) -> Self {
        match pt {
            Point::Inf => Self::inf(),
            Point::Affine(x, y) => Self { x, y, z: 1 },
        }
    }

    #[inline]
    pub fn is_inf(&self) -> bool {
        self.z == 0
    }
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub generator: Point,
    pub bits: u32,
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

    #[inline]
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

    #[inline]
    pub fn add(&self, p1: Point, p2: Point, c: &mut FieldCounter) -> Point {
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                let p = self.p;
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return Point::Inf;
                    }
                    // Doubling
                    let x1_sq = mod_sqr_c(x1, p, c);
                    let num = mod_add(mod_add(mod_add(x1_sq, x1_sq, p), x1_sq, p), self.a, p);
                    let den = mod_add(y1, y1, p);
                    let inv = match mod_inv_c(den, p, c) {
                        Some(v) => v,
                        None => return Point::Inf,
                    };
                    let lam = mod_mul_c(num, inv, p, c);
                    let lam2 = mod_sqr_c(lam, p, c);
                    let x3 = mod_sub(mod_sub(lam2, x1, p), x1, p);
                    let y3 = mod_sub(mod_mul_c(lam, mod_sub(x1, x3, p), p, c), y1, p);
                    Point::Affine(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    let inv = match mod_inv_c(den, p, c) {
                        Some(v) => v,
                        None => return Point::Inf,
                    };
                    let lam = mod_mul_c(num, inv, p, c);
                    let lam2 = mod_sqr_c(lam, p, c);
                    let x3 = mod_sub(mod_sub(lam2, x1, p), x2, p);
                    let y3 = mod_sub(mod_mul_c(lam, mod_sub(x1, x3, p), p, c), y1, p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    /// Affine scalar multiplication `[k]P` (counted).
    pub fn mul_affine(&self, pt: Point, mut k: u64, c: &mut FieldCounter) -> Point {
        let mut res = Point::Inf;
        let mut base = pt;
        while k > 0 {
            if (k & 1) == 1 {
                res = self.add(res, base, c);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base, c);
            }
        }
        res
    }

    /// Uncounted fast verification scalar multiplication `[k]P`.
    pub fn mul_verify(&self, pt: Point, k: u64) -> Point {
        let mut dummy = FieldCounter::default();
        self.mul_affine(pt, k, &mut dummy)
    }

    /// Jacobian doubling (counted).
    pub fn jac_dbl(&self, p1: JacPoint, c: &mut FieldCounter) -> JacPoint {
        if p1.is_inf() || p1.y == 0 {
            return JacPoint::inf();
        }
        let p = self.p;
        let y2 = mod_sqr_c(p1.y, p, c);
        let s = {
            let t = mod_mul_c(p1.x, y2, p, c);
            let t2 = mod_add(t, t, p);
            mod_add(t2, t2, p)
        };
        let x2 = mod_sqr_c(p1.x, p, c);
        let z2 = mod_sqr_c(p1.z, p, c);
        let z4 = mod_sqr_c(z2, p, c);
        let az4 = mod_mul_c(self.a, z4, p, c);
        let m = mod_add(mod_add(mod_add(x2, x2, p), x2, p), az4, p);
        let m2 = mod_sqr_c(m, p, c);
        let x3 = mod_sub(m2, mod_add(s, s, p), p);
        let y4 = mod_sqr_c(y2, p, c);
        let y4_8 = {
            let t2 = mod_add(y4, y4, p);
            let t4 = mod_add(t2, t2, p);
            mod_add(t4, t4, p)
        };
        let y3 = mod_sub(mod_mul_c(m, mod_sub(s, x3, p), p, c), y4_8, p);
        let yz = mod_mul_c(p1.y, p1.z, p, c);
        let z3 = mod_add(yz, yz, p);
        JacPoint {
            x: x3,
            y: y3,
            z: z3,
        }
    }

    /// Jacobian + Affine mixed addition (counted).
    pub fn jac_add_mixed(&self, p1: JacPoint, q: Point, c: &mut FieldCounter) -> JacPoint {
        let (qx, qy) = match q {
            Point::Inf => return p1,
            Point::Affine(x, y) => (x, y),
        };
        if p1.is_inf() {
            return JacPoint {
                x: qx,
                y: qy,
                z: 1,
            };
        }
        let p = self.p;
        let z1z1 = mod_sqr_c(p1.z, p, c);
        let u2 = mod_mul_c(qx, z1z1, p, c);
        let s2 = mod_mul_c(qy, mod_mul_c(p1.z, z1z1, p, c), p, c);
        let h = mod_sub(u2, p1.x, p);
        let r = mod_sub(s2, p1.y, p);
        if h == 0 {
            if r == 0 {
                return self.jac_dbl(p1, c);
            }
            return JacPoint::inf();
        }
        let hh = mod_sqr_c(h, p, c);
        let hhh = mod_mul_c(h, hh, p, c);
        let v = mod_mul_c(p1.x, hh, p, c);
        let r2 = mod_sqr_c(r, p, c);
        let x3 = mod_sub(mod_sub(r2, hhh, p), mod_add(v, v, p), p);
        let y3 = mod_sub(
            mod_mul_c(r, mod_sub(v, x3, p), p, c),
            mod_mul_c(p1.y, hhh, p, c),
            p,
        );
        let z3 = mod_mul_c(p1.z, h, p, c);
        JacPoint {
            x: x3,
            y: y3,
            z: z3,
        }
    }

    /// General Jacobian + Jacobian addition (counted).
    pub fn jac_add(&self, p1: JacPoint, p2: JacPoint, c: &mut FieldCounter) -> JacPoint {
        if p1.is_inf() {
            return p2;
        }
        if p2.is_inf() {
            return p1;
        }
        if p2.z == 1 {
            return self.jac_add_mixed(p1, Point::Affine(p2.x, p2.y), c);
        }
        let p = self.p;
        let z1z1 = mod_sqr_c(p1.z, p, c);
        let z2z2 = mod_sqr_c(p2.z, p, c);
        let u1 = mod_mul_c(p1.x, z2z2, p, c);
        let u2 = mod_mul_c(p2.x, z1z1, p, c);
        let s1 = mod_mul_c(p1.y, mod_mul_c(p2.z, z2z2, p, c), p, c);
        let s2 = mod_mul_c(p2.y, mod_mul_c(p1.z, z1z1, p, c), p, c);
        let h = mod_sub(u2, u1, p);
        let r = mod_sub(s2, s1, p);
        if h == 0 {
            if r == 0 {
                return self.jac_dbl(p1, c);
            }
            return JacPoint::inf();
        }
        let hh = mod_sqr_c(h, p, c);
        let hhh = mod_mul_c(h, hh, p, c);
        let v = mod_mul_c(u1, hh, p, c);
        let r2 = mod_sqr_c(r, p, c);
        let x3 = mod_sub(mod_sub(r2, hhh, p), mod_add(v, v, p), p);
        let y3 = mod_sub(
            mod_mul_c(r, mod_sub(v, x3, p), p, c),
            mod_mul_c(s1, hhh, p, c),
            p,
        );
        let z3 = mod_mul_c(mod_mul_c(p1.z, p2.z, p, c), h, p, c);
        JacPoint {
            x: x3,
            y: y3,
            z: z3,
        }
    }

    /// Convert a single Jacobian point to affine (1 inversion).
    pub fn jac_to_affine(&self, pt: JacPoint, c: &mut FieldCounter) -> Point {
        if pt.is_inf() {
            return Point::Inf;
        }
        let p = self.p;
        let zinv = match mod_inv_c(pt.z, p, c) {
            Some(v) => v,
            None => return Point::Inf,
        };
        let zinv2 = mod_sqr_c(zinv, p, c);
        let zinv3 = mod_mul_c(zinv2, zinv, p, c);
        Point::Affine(mod_mul_c(pt.x, zinv2, p, c), mod_mul_c(pt.y, zinv3, p, c))
    }

    /// Montgomery batch inversion converting a slice of Jacobian points to affine (1 inversion total).
    pub fn batch_jac_to_affine(&self, pts: &[JacPoint], c: &mut FieldCounter) -> Vec<Point> {
        let p = self.p;
        let mut non_inf_idx = Vec::with_capacity(pts.len());
        let mut prefix = Vec::with_capacity(pts.len());
        let mut prod = 1u64;
        for (i, pt) in pts.iter().enumerate() {
            if !pt.is_inf() {
                non_inf_idx.push(i);
                prefix.push(prod);
                prod = mod_mul_c(prod, pt.z, p, c);
            }
        }
        let mut out = vec![Point::Inf; pts.len()];
        if non_inf_idx.is_empty() {
            return out;
        }
        let mut inv_prod = mod_inv_c(prod, p, c).unwrap_or(0);
        for k in (0..non_inf_idx.len()).rev() {
            let idx = non_inf_idx[k];
            let pt = pts[idx];
            let zinv = mod_mul_c(inv_prod, prefix[k], p, c);
            inv_prod = mod_mul_c(inv_prod, pt.z, p, c);
            let zinv2 = mod_sqr_c(zinv, p, c);
            let zinv3 = mod_mul_c(zinv2, zinv, p, c);
            out[idx] = Point::Affine(mod_mul_c(pt.x, zinv2, p, c), mod_mul_c(pt.y, zinv3, p, c));
        }
        out
    }

    /// Shamir simultaneous scalar multiplication `[a]Q + [b]G` returning Jacobian point.
    pub fn shamir_jac(&self, q: Point, a: u64, b: u64, c: &mut FieldCounter) -> JacPoint {
        let g = self.generator;
        let q_plus_g = self.add(q, g, c);
        let max_ab = a.max(b);
        if max_ab == 0 {
            return JacPoint::inf();
        }
        let top_bit = 63 - max_ab.leading_zeros();
        let mut acc = JacPoint::inf();
        for bit in (0..=top_bit).rev() {
            if !acc.is_inf() {
                acc = self.jac_dbl(acc, c);
            }
            let ba = (a >> bit) & 1;
            let bb = (b >> bit) & 1;
            match (ba, bb) {
                (1, 0) => acc = self.jac_add_mixed(acc, q, c),
                (0, 1) => acc = self.jac_add_mixed(acc, g, c),
                (1, 1) => acc = self.jac_add_mixed(acc, q_plus_g, c),
                _ => {}
            }
        }
        acc
    }

    /// Shamir simultaneous scalar multiplication `[a]Q + [b]G` returning affine point (counted).
    pub fn shamir_affine(&self, q: Point, a: u64, b: u64, c: &mut FieldCounter) -> Point {
        let j = self.shamir_jac(q, a, b, c);
        self.jac_to_affine(j, c)
    }

    /// Exact point-counting via Legendre sum (`O(p)`), suitable for `p <= 2^16`.
    pub fn count_points_exact(p: u64, a: u64, b: u64) -> u64 {
        let mut sum: i64 = 0;
        for x in 0..p {
            let x2 = mod_mul(x, x, p);
            let x3 = mod_mul(x2, x, p);
            let rhs = mod_add(mod_add(x3, mod_mul(a, x, p), p), b, p);
            sum += legendre(rhs, p) as i64;
        }
        ((p as i64) + 1 + sum) as u64
    }
}

fn find_point_on_curve(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<Point> {
    for _ in 0..256 {
        let x = rng.gen_range(p);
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

/// Fast exact Hasse-BSGS prime-order detector: returns `Some((order, pt))` iff `#E(F_p)` is prime.
fn detect_prime_order_bsgs(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<(u64, Point)> {
    let pt = find_point_on_curve(p, a, b, rng)?;
    let tmp = Curve {
        p,
        a,
        b,
        order: 0,
        generator: pt,
        bits: 64 - p.leading_zeros(),
    };
    let s = (2.0 * (p as f64).sqrt()).floor() as u64;
    let lo = (p + 1).saturating_sub(s);
    let hi = p + 1 + s;
    let width = hi - lo + 1;
    let m = isqrt_ceil(width) + 1;

    let mut baby: HashMap<u64, (u64, u64)> = HashMap::with_capacity(m as usize + 1);
    let mut cur = Point::Inf;
    let mut dummy = FieldCounter::default();
    for j in 0..m {
        if let Point::Affine(x, y) = cur {
            baby.entry(x).or_insert((j, y));
        } else {
            baby.entry(u64::MAX).or_insert((j, 0));
        }
        cur = tmp.add(cur, pt, &mut dummy);
    }
    let step = tmp.mul_affine(pt, m, &mut dummy);
    let mut giant = tmp.mul_affine(pt, lo, &mut dummy);
    let mut candidates = Vec::new();
    for i in 0..=m {
        let key = match giant {
            Point::Inf => u64::MAX,
            Point::Affine(x, _) => x,
        };
        if let Some(&(j, by)) = baby.get(&key) {
            let base = lo + i * m;
            match giant {
                Point::Inf => {
                    if j == 0 && base >= lo && base <= hi {
                        candidates.push(base);
                    }
                }
                Point::Affine(_, gy) => {
                    if gy == by {
                        if base >= j && base - j >= lo && base - j <= hi {
                            candidates.push(base - j);
                        }
                    } else if base + j >= lo && base + j <= hi {
                        candidates.push(base + j);
                    }
                }
            }
        }
        giant = tmp.add(giant, step, &mut dummy);
    }
    candidates.sort_unstable();
    candidates.dedup();
    for cand in candidates {
        if cand <= 4 * isqrt_ceil(p) {
            continue;
        }
        if is_prime(cand) && tmp.mul_verify(pt, cand) == Point::Inf {
            // Confirm cand is the unique multiple of cand in the Hasse interval.
            let mult_lo = lo.div_ceil(cand);
            let mult_hi = hi / cand;
            if mult_lo == 1 && mult_hi == 1 {
                return Some((cand, pt));
            }
        }
    }
    None
}

fn sample_prime_of_bits(bits: u32, rng: &mut SplitMix64) -> u64 {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    loop {
        let cand = rng.gen_inclusive(lo, hi) | 1;
        if cand >= lo && cand <= hi && is_prime(cand) {
            return cand;
        }
    }
}

/// Generate a synthetic ordinary prime-order curve (`#E = N` prime, `N != p`, `j not in {0, 1728}`).
pub fn generate_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> Curve {
    loop {
        let p = sample_prime_of_bits(bits, rng);
        for _ in 0..64 {
            let a = rng.gen_inclusive(1, p - 1);
            let b = rng.gen_inclusive(1, p - 1);
            // Non-singular: 4a^3 + 27b^2 != 0 mod p (and a != 0, b != 0 excludes j=0, 1728).
            let a3 = mod_mul(mod_mul(a, a, p), a, p);
            let b2 = mod_mul(b, b, p);
            let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            if bits <= 14 {
                let order = Curve::count_points_exact(p, a, b);
                if order != p && is_prime(order) {
                    if let Some(g) = find_point_on_curve(p, a, b, rng) {
                        let curve = Curve {
                            p,
                            a,
                            b,
                            order,
                            generator: g,
                            bits,
                        };
                        if curve.mul_verify(g, order) == Point::Inf {
                            return curve;
                        }
                    }
                }
            } else if let Some((order, g)) = detect_prime_order_bsgs(p, a, b, rng) {
                if order != p {
                    return Curve {
                        p,
                        a,
                        b,
                        order,
                        generator: g,
                        bits,
                    };
                }
            }
        }
    }
}

/// Generate a synthetic composite-order curve `#E = d * r` with `gcd(d, r) == 1`, `r > 100`,
/// plus a verified full-order point `Q` (`ord(Q) == d * r`) and a `d`-torsion point `T = [r]Q`.
pub fn generate_composite_order_curve(
    bits: u32,
    target_d: u64,
    rng: &mut SplitMix64,
) -> (Curve, Point, Point, u64) {
    loop {
        let p = sample_prime_of_bits(bits, rng);
        for _ in 0..48 {
            let a = rng.gen_inclusive(1, p - 1);
            let b = rng.gen_inclusive(1, p - 1);
            let a3 = mod_mul(mod_mul(a, a, p), a, p);
            let b2 = mod_mul(b, b, p);
            if mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p) == 0 {
                continue;
            }
            let order = Curve::count_points_exact(p, a, b);
            if !order.is_multiple_of(target_d) {
                continue;
            }
            let r = order / target_d;
            if r <= 100 || gcd(target_d, r) != 1 {
                continue;
            }
            let factors = distinct_prime_factors(order);
            for _ in 0..32 {
                if let Some(q) = find_point_on_curve(p, a, b, rng) {
                    let curve = Curve {
                        p,
                        a,
                        b,
                        order,
                        generator: q,
                        bits,
                    };
                    if curve.mul_verify(q, order) != Point::Inf {
                        continue;
                    }
                    let mut is_full = true;
                    for &f in &factors {
                        if curve.mul_verify(q, order / f) == Point::Inf {
                            is_full = false;
                            break;
                        }
                    }
                    if is_full {
                        let t_pt = curve.mul_verify(q, r);
                        if t_pt != Point::Inf && curve.mul_verify(t_pt, target_d) == Point::Inf {
                            return (curve, q, t_pt, r);
                        }
                    }
                }
            }
        }
    }
}
