#![forbid(unsafe_code)]

use crate::fp::{is_prime, Fp, OpCounts, Rng};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Aff { x: u64, y: u64 },
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub fp: Fp,
    pub a: u64,
    pub b: u64,
    pub n: u64, // prime group order
    pub g: Point,
}

impl Curve {
    /// Count exact order #E(F_p) = p + 1 + sum_{x=0}^{p-1} legendre(x^3 + a x + b).
    pub fn count_order(fp: Fp, a: u64, b: u64) -> u64 {
        let mut sum: i64 = 0;
        for x in 0..fp.p {
            let x2 = fp.mul_raw(x, x);
            let x3 = fp.mul_raw(x2, x);
            let ax = fp.mul_raw(a, x);
            let rhs = fp.add_raw(fp.add_raw(x3, ax), b);
            sum += fp.legendre_raw(rhs) as i64;
        }
        ((fp.p as i64) + 1 + sum) as u64
    }

    pub fn is_nonsingular_ordinary_j_ok(fp: Fp, a: u64, b: u64) -> bool {
        if a == 0 || b == 0 {
            return false;
        }
        let a3 = fp.mul_raw(fp.mul_raw(a, a), a);
        let b2 = fp.mul_raw(b, b);
        let t1 = fp.mul_raw(4, a3);
        let t2 = fp.mul_raw(27, b2);
        fp.add_raw(t1, t2) != 0
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff { x, y } => {
                let lhs = self.fp.mul_raw(y, y);
                let x2 = self.fp.mul_raw(x, x);
                let x3 = self.fp.mul_raw(x2, x);
                let rhs = self
                    .fp
                    .add_raw(self.fp.add_raw(x3, self.fp.mul_raw(self.a, x)), self.b);
                lhs == rhs
            }
        }
    }

    /// Generate a deterministic ordinary prime-order curve with j != 0, 1728.
    pub fn generate(bits: u32, seed: u64) -> Self {
        let mut rng = Rng::new(seed);
        let low = 1u64 << (bits - 1);
        let span = 1u64 << (bits - 1);
        loop {
            let mut p = low + (rng.next_range(span));
            p |= 1;
            if !is_prime(p) || p < 100 {
                continue;
            }
            let fp = Fp::new(p);
            for _ in 0..64 {
                let a = 1 + rng.next_range(p - 1);
                let b = 1 + rng.next_range(p - 1);
                if !Self::is_nonsingular_ordinary_j_ok(fp, a, b) {
                    continue;
                }
                let n = Self::count_order(fp, a, b);
                // Ordinary: n != p + 1 and n != p
                if n == p || n == p + 1 || !is_prime(n) {
                    continue;
                }
                // Find a generator G (any non-identity point works since n is prime)
                let mut g = Point::Inf;
                let mut ops = OpCounts::default();
                for _ in 0..200 {
                    let x = rng.next_range(p);
                    let rhs = fp.add_raw(
                        fp.add_raw(fp.mul_raw(fp.mul_raw(x, x), x), fp.mul_raw(a, x)),
                        b,
                    );
                    if let Some(y) = fp.sqrt(rhs, &mut ops) {
                        if y != 0 {
                            g = Point::Aff { x, y };
                            break;
                        }
                    }
                }
                if g != Point::Inf {
                    let c = Self { fp, a, b, n, g };
                    debug_assert!(c.is_on_curve(g));
                    return c;
                }
            }
        }
    }

    #[inline]
    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff { x, y } => Point::Aff {
                x,
                y: self.fp.neg(y),
            },
        }
    }

    #[inline]
    pub fn add(&self, p1: Point, p2: Point, ops: &mut OpCounts) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (q, Point::Inf) => q,
            (Point::Aff { x: x1, y: y1 }, Point::Aff { x: x2, y: y2 }) => {
                if x1 == x2 {
                    if y1 == y2 && y1 != 0 {
                        // Doubling
                        let x1_sq = self.fp.sqr(x1, ops);
                        let three_x1_sq = self
                            .fp
                            .add(self.fp.add(x1_sq, x1_sq, ops), x1_sq, ops);
                        let num = self.fp.add(three_x1_sq, self.a, ops);
                        let den = self.fp.add(y1, y1, ops);
                        let inv_den = self.fp.inv(den, ops).expect("y1 != 0");
                        let lam = self.fp.mul(num, inv_den, ops);
                        let lam2 = self.fp.sqr(lam, ops);
                        let two_x1 = self.fp.add(x1, x1, ops);
                        let x3 = self.fp.sub(lam2, two_x1, ops);
                        let dx = self.fp.sub(x1, x3, ops);
                        let y3 = self.fp.sub(self.fp.mul(lam, dx, ops), y1, ops);
                        Point::Aff { x: x3, y: y3 }
                    } else {
                        Point::Inf
                    }
                } else {
                    let num = self.fp.sub(y2, y1, ops);
                    let den = self.fp.sub(x2, x1, ops);
                    let inv_den = self.fp.inv(den, ops).expect("x1 != x2");
                    let lam = self.fp.mul(num, inv_den, ops);
                    let lam2 = self.fp.sqr(lam, ops);
                    let x3 = self.fp.sub(self.fp.sub(lam2, x1, ops), x2, ops);
                    let dx = self.fp.sub(x1, x3, ops);
                    let y3 = self.fp.sub(self.fp.mul(lam, dx, ops), y1, ops);
                    Point::Aff { x: x3, y: y3 }
                }
            }
        }
    }

    #[inline]
    pub fn sub(&self, p1: Point, p2: Point, ops: &mut OpCounts) -> Point {
        self.add(p1, self.neg(p2), ops)
    }

    pub fn scalar_mul(&self, mut k: u64, pt: Point, ops: &mut OpCounts) -> Point {
        k %= self.n;
        let mut acc = Point::Inf;
        let mut base = pt;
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

    pub fn verify_dlog(&self, x: u64, q: Point) -> bool {
        let mut dummy = OpCounts::default();
        self.scalar_mul(x % self.n, self.g, &mut dummy) == q
    }

    pub fn mod_add(&self, u: u64, v: u64) -> u64 {
        let s = (u as u128) + (v as u128);
        if s >= self.n as u128 {
            (s - self.n as u128) as u64
        } else {
            s as u64
        }
    }

    pub fn mod_sub(&self, u: u64, v: u64) -> u64 {
        if u >= v {
            u - v
        } else {
            self.n - (v - u)
        }
    }

    pub fn mod_neg(&self, u: u64) -> u64 {
        if u == 0 {
            0
        } else {
            self.n - u
        }
    }

    pub fn mod_inv(&self, u: u64) -> Option<u64> {
        let u = u % self.n;
        if u == 0 {
            return None;
        }
        Some(Fp::new(self.n).inv_raw(u))
    }
}
