//! Short Weierstrass elliptic curve E: y^2 = x^3 - 3x + b over F_p and negation-aware Pollard rho.

use std::collections::HashMap;
use crate::field::*;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64, // p - 3 for NIST-form
    pub b: u64,
    pub n: u64,
    pub g: Point,
}

impl Curve {
    pub fn new(p: u64, b: u64, n: u64, g: Point) -> Self {
        Self { p, a: p - 3, b: b % p, n, g }
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => {
                let mut oc = OpCounter::default();
                let lhs = sqr_mod(y, self.p, &mut oc);
                let x2 = sqr_mod(x, self.p, &mut oc);
                let x3 = mul_mod(x2, x, self.p, &mut oc);
                let ax = mul_mod(self.a, x, self.p, &mut oc);
                let rhs = add_mod(add_mod(x3, ax, self.p, &mut oc), self.b, self.p, &mut oc);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => if y == 0 { Point::Aff(x, 0) } else { Point::Aff(x, self.p - y) },
        }
    }

    pub fn add(&self, p1: Point, p2: Point, oc: &mut OpCounter) -> Point {
        let p = self.p;
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, p, oc) == 0 {
                        return Point::Inf;
                    }
                    let x1_2 = sqr_mod(x1, p, oc);
                    let num = add_mod(mul_mod(3, x1_2, p, oc), self.a, p, oc);
                    let den = add_mod(y1, y1, p, oc);
                    let lam = mul_mod(num, inv_mod(den, p, oc), p, oc);
                    let lam2 = sqr_mod(lam, p, oc);
                    let x3 = sub_mod(sub_mod(lam2, x1, p, oc), x2, p, oc);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p, oc), p, oc), y1, p, oc);
                    Point::Aff(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, p, oc);
                    let den = sub_mod(x2, x1, p, oc);
                    let lam = mul_mod(num, inv_mod(den, p, oc), p, oc);
                    let lam2 = sqr_mod(lam, p, oc);
                    let x3 = sub_mod(sub_mod(lam2, x1, p, oc), x2, p, oc);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p, oc), p, oc), y1, p, oc);
                    Point::Aff(x3, y3)
                }
            }
        }
    }

    pub fn mul(&self, mut k: u64, mut base: Point, oc: &mut OpCounter) -> Point {
        let mut r = Point::Inf;
        while k > 0 {
            if k & 1 == 1 {
                r = self.add(r, base, oc);
            }
            base = self.add(base, base, oc);
            k >>= 1;
        }
        r
    }

    pub fn count_points_naive(p: u64, b: u64) -> u64 {
        let mut cnt = 1u64;
        let mut oc = OpCounter::default();
        for x in 0..p {
            let x3 = (((x as u128 * x as u128) % p as u128) * x as u128) % p as u128;
            let rhs = ((x3 + (p as u128 - 3) * x as u128 + b as u128) % p as u128) as u64;
            if rhs == 0 {
                cnt += 1;
            } else if legendre(rhs, p, &mut oc) == 1 {
                cnt += 2;
            }
        }
        cnt
    }
}

/// SplitMix64 deterministic PRNG for reproducible paired benchmarks.
#[derive(Clone)]
pub struct Rng64(pub u64);
impl Rng64 {
    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }
    pub fn range(&mut self, lo: u64, hi: u64) -> u64 {
        lo + (self.next_u64() % (hi - lo))
    }
}

/// Arm A: Coordinate-only negation-aware Teske Pollard rho (16 r-adding steps).
pub fn arm_pollard_rho(curve: &Curve, q_pt: Point, seed: u64) -> (Option<u64>, OpCounter, usize) {
    let mut oc = OpCounter::default();
    let mut rng = Rng64(seed);
    let mut steps = Vec::with_capacity(16);
    for _ in 0..16 {
        let ca = rng.range(1, curve.n);
        let cb = rng.range(1, curve.n);
        let p1 = curve.mul(ca, curve.g, &mut oc);
        let p2 = curve.mul(cb, q_pt, &mut oc);
        let pt = curve.add(p1, p2, &mut oc);
        steps.push((ca, cb, pt));
    }
    let mut seen: HashMap<Point, (u64, u64)> = HashMap::new();
    let max_steps = (12.0 * (curve.n as f64).sqrt()) as usize + 500;
    let half_p = curve.p >> 1;

    for _restart in 0..256 {
        let mut ca = rng.range(1, curve.n);
        let mut cb = rng.range(1, curve.n);
        let p1 = curve.mul(ca, curve.g, &mut oc);
        let p2 = curve.mul(cb, q_pt, &mut oc);
        let mut cur = curve.add(p1, p2, &mut oc);
        if let Point::Aff(x, y) = cur {
            if y > half_p {
                cur = Point::Aff(x, curve.p - y);
                ca = (curve.n - ca) % curve.n;
                cb = (curve.n - cb) % curve.n;
            }
        }
        for _ in 0..max_steps {
            if let Some(&(oa, ob)) = seen.get(&cur) {
                let db = (cb + curve.n - ob) % curve.n;
                if db != 0 {
                    let da = (oa + curve.n - ca) % curve.n;
                    let d = ((da as u128 * inv_mod_raw(db, curve.n) as u128) % curve.n as u128) as u64;
                    if curve.mul(d, curve.g, &mut oc) == q_pt {
                        return (Some(d), oc, seen.len());
                    }
                    let d2 = (curve.n - d) % curve.n;
                    if curve.mul(d2, curve.g, &mut oc) == q_pt {
                        return (Some(d2), oc, seen.len());
                    }
                }
                break;
            }
            seen.insert(cur, (ca, cb));
            let idx = match cur {
                Point::Inf => 0,
                Point::Aff(x, _) => (x & 15) as usize,
            };
            let (sa, sb, sp) = steps[idx];
            cur = curve.add(cur, sp, &mut oc);
            ca = (ca + sa) % curve.n;
            cb = (cb + sb) % curve.n;
            if let Point::Aff(x, y) = cur {
                if y > half_p {
                    cur = Point::Aff(x, curve.p - y);
                    ca = (curve.n - ca) % curve.n;
                    cb = (curve.n - cb) % curve.n;
                }
            }
        }
    }
    (None, oc, seen.len())
}
