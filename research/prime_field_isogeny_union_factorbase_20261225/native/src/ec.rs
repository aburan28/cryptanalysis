#![forbid(unsafe_code)]

use crate::fp::{
    fp_add, fp_inv, fp_inv_c, fp_mul, fp_mul_c, fp_neg, fp_sqr, fp_sqr_c, fp_sqrt, fp_sub,
    is_prime_u64, jacobi_u64, legendre_i128, FieldCost,
};
use crate::rng::SplitMix64;

/// Short Weierstrass elliptic curve E: y^2 = x^3 + a*x + b over F_p (p > 3).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub t: i64,
    pub j: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Point {
    pub inf: bool,
    pub x: u64,
    pub y: u64,
}

impl Point {
    pub const INF: Point = Point {
        inf: true,
        x: 0,
        y: 0,
    };

    #[inline]
    pub fn affine(x: u64, y: u64) -> Self {
        Self { inf: false, x, y }
    }

    #[inline]
    pub fn is_inf(&self) -> bool {
        self.inf
    }
}

impl Curve {
    pub fn j_invariant(a: u64, b: u64, p: u64) -> Option<u64> {
        let a3 = fp_mul(fp_sqr(a, p), a, p);
        let b2 = fp_sqr(b, p);
        let disc_term = fp_add(fp_mul(4, a3, p), fp_mul(27, b2, p), p);
        if disc_term == 0 {
            return None;
        }
        let num = fp_mul(1728 % p, fp_mul(4, a3, p), p);
        Some(fp_mul(num, fp_inv(disc_term, p), p))
    }

    /// Exact point count #E(F_p) by fast Jacobi sum (fast for p <= 2^19).
    pub fn count_points(a: u64, b: u64, p: u64) -> u64 {
        let mut count = 1u64; // point at infinity
        for x in 0..p {
            let rhs = fp_add(fp_add(fp_mul(fp_sqr(x, p), x, p), fp_mul(a, x, p), p), b, p);
            if rhs == 0 {
                count += 1;
            } else if jacobi_u64(rhs, p) == 1 {
                count += 2;
            }
        }
        count
    }

    pub fn from_ab_known_order(p: u64, a: u64, b: u64, n: u64) -> Option<Self> {
        let j = Self::j_invariant(a, b, p)?;
        let t = (p as i64) + 1 - (n as i64);
        Some(Self { p, a, b, n, t, j })
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        if pt.inf {
            return true;
        }
        let lhs = fp_sqr(pt.y, self.p);
        let rhs = fp_add(
            fp_add(
                fp_mul(fp_sqr(pt.x, self.p), pt.x, self.p),
                fp_mul(self.a, pt.x, self.p),
                self.p,
            ),
            self.b,
            self.p,
        );
        lhs == rhs
    }

    #[inline]
    pub fn neg(&self, pt: Point) -> Point {
        if pt.inf {
            Point::INF
        } else {
            Point::affine(pt.x, fp_neg(pt.y, self.p))
        }
    }

    #[inline]
    pub fn canonical(&self, pt: Point) -> Point {
        if pt.inf {
            return Point::INF;
        }
        let ny = fp_neg(pt.y, self.p);
        Point::affine(pt.x, pt.y.min(ny))
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        if p1.inf {
            return p2;
        }
        if p2.inf {
            return p1;
        }
        let p = self.p;
        if p1.x == p2.x {
            if fp_add(p1.y, p2.y, p) == 0 {
                return Point::INF;
            }
            let num = fp_add(fp_mul(3, fp_sqr(p1.x, p), p), self.a, p);
            let den = fp_add(p1.y, p1.y, p);
            let lam = fp_mul(num, fp_inv(den, p), p);
            let x3 = fp_sub(fp_sqr(lam, p), fp_add(p1.x, p2.x, p), p);
            let y3 = fp_sub(fp_mul(lam, fp_sub(p1.x, x3, p), p), p1.y, p);
            Point::affine(x3, y3)
        } else {
            let num = fp_sub(p2.y, p1.y, p);
            let den = fp_sub(p2.x, p1.x, p);
            let lam = fp_mul(num, fp_inv(den, p), p);
            let x3 = fp_sub(fp_sqr(lam, p), fp_add(p1.x, p2.x, p), p);
            let y3 = fp_sub(fp_mul(lam, fp_sub(p1.x, x3, p), p), p1.y, p);
            Point::affine(x3, y3)
        }
    }

    /// Charged affine EC addition (recording exact `fmul` and `finv`).
    pub fn add_charged(&self, p1: Point, p2: Point, cost: &mut FieldCost) -> Point {
        if p1.inf {
            return p2;
        }
        if p2.inf {
            return p1;
        }
        let p = self.p;
        if p1.x == p2.x {
            if fp_add(p1.y, p2.y, p) == 0 {
                return Point::INF;
            }
            let x2 = fp_sqr_c(p1.x, p, cost);
            let num = fp_add(fp_add(fp_add(x2, x2, p), x2, p), self.a, p);
            let den = fp_add(p1.y, p1.y, p);
            let inv = fp_inv_c(den, p, cost);
            let lam = fp_mul_c(num, inv, p, cost);
            let lam2 = fp_sqr_c(lam, p, cost);
            let x3 = fp_sub(lam2, fp_add(p1.x, p2.x, p), p);
            let y3 = fp_sub(fp_mul_c(lam, fp_sub(p1.x, x3, p), p, cost), p1.y, p);
            Point::affine(x3, y3)
        } else {
            let num = fp_sub(p2.y, p1.y, p);
            let den = fp_sub(p2.x, p1.x, p);
            let inv = fp_inv_c(den, p, cost);
            let lam = fp_mul_c(num, inv, p, cost);
            let lam2 = fp_sqr_c(lam, p, cost);
            let x3 = fp_sub(lam2, fp_add(p1.x, p2.x, p), p);
            let y3 = fp_sub(fp_mul_c(lam, fp_sub(p1.x, x3, p), p, cost), p1.y, p);
            Point::affine(x3, y3)
        }
    }

    pub fn sub(&self, p1: Point, p2: Point) -> Point {
        self.add(p1, self.neg(p2))
    }

    pub fn sub_charged(&self, p1: Point, p2: Point, cost: &mut FieldCost) -> Point {
        self.add_charged(p1, self.neg(p2), cost)
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: Point) -> Point {
        let mut acc = Point::INF;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    /// Deterministically pick a generator of prime-order E(F_p).
    pub fn find_generator(&self) -> Point {
        for x in 0..self.p {
            let rhs = fp_add(
                fp_add(
                    fp_mul(fp_sqr(x, self.p), x, self.p),
                    fp_mul(self.a, x, self.p),
                    self.p,
                ),
                self.b,
                self.p,
            );
            if let Some(y) = fp_sqrt(rhs, self.p) {
                let pt = Point::affine(x, y);
                if !pt.inf && self.scalar_mul(self.n, pt).inf {
                    return pt;
                }
            }
        }
        panic!("no generator found on prime-order curve");
    }

    /// Enumerate all canonical `(x, y)` pairs (`y <= (p-1)/2`) with `y != 0` in ascending `x` order.
    pub fn enumerate_canonical_pairs(&self) -> Vec<Point> {
        let mut pts = Vec::with_capacity((self.n as usize) / 2);
        for x in 0..self.p {
            let rhs = fp_add(
                fp_add(
                    fp_mul(fp_sqr(x, self.p), x, self.p),
                    fp_mul(self.a, x, self.p),
                    self.p,
                ),
                self.b,
                self.p,
            );
            if let Some(y) = fp_sqrt(rhs, self.p) {
                if y != 0 {
                    pts.push(Point::affine(x, y));
                }
            }
        }
        pts
    }

    /// Frobenius discriminant `t^2 - 4p`.
    pub fn frob_disc(&self) -> i128 {
        let t = self.t as i128;
        t * t - 4 * (self.p as i128)
    }
}

/// Generate a random prime in `[2^(bits-1), 2^bits)` with `p > 3`.
pub fn gen_prime_bits(bits: u32, rng: &mut SplitMix64) -> u64 {
    let lo = 1u64 << (bits - 1);
    let span = lo;
    loop {
        let cand = (lo + rng.gen_range(span)) | 1;
        if cand > 11 && is_prime_u64(cand) {
            return cand;
        }
    }
}

/// Deterministically generate an ordinary non-anomalous prime-order curve `E_0(F_p)`
/// of `bits` bits where every prime in `split_primes` splits in `End(E_0)`.
pub fn gen_prime_order_curve_splitting(
    bits: u32,
    split_primes: &[u64],
    rng: &mut SplitMix64,
) -> Curve {
    loop {
        let p = gen_prime_bits(bits, rng);
        for _ in 0..40 {
            let a = rng.gen_nonzero(p);
            let b = rng.gen_nonzero(p);
            let Some(j) = Curve::j_invariant(a, b, p) else {
                continue;
            };
            if j == 0 || j == 1728 % p {
                continue;
            }
            let n = Curve::count_points(a, b, p);
            if n == p || n <= 11 || !is_prime_u64(n) {
                continue;
            }
            let t = (p as i64) + 1 - (n as i64);
            if t == 0 {
                continue;
            }
            let disc = (t as i128) * (t as i128) - 4 * (p as i128);
            if split_primes.iter().all(|&ell| legendre_i128(disc, ell) >= 0) {
                return Curve { p, a, b, n, t, j };
            }
        }
    }
}

/// Generate an ordinary non-anomalous prime-order curve over a fixed prime `p`
/// that splits a required isogeny prime `ell`.
pub fn gen_curve_for_fixed_prime(p: u64, ell: u64, rng: &mut SplitMix64) -> Curve {
    loop {
        let a = rng.gen_nonzero(p);
        let b = rng.gen_nonzero(p);
        let Some(j) = Curve::j_invariant(a, b, p) else {
            continue;
        };
        if j == 0 || j == 1728 % p {
            continue;
        }
        let n = Curve::count_points(a, b, p);
        if n == p || n <= ell || !is_prime_u64(n) {
            continue;
        }
        let t = (p as i64) + 1 - (n as i64);
        if t == 0 {
            continue;
        }
        let disc = (t as i128) * (t as i128) - 4 * (p as i128);
        if legendre_i128(disc, ell) >= 0 {
            return Curve { p, a, b, n, t, j };
        }
    }
}
