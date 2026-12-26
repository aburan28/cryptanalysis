//! Short Weierstrass elliptic curves E(F_p): y^2 = x^3 + a*x + b (p > 5),
//! exact group arithmetic, Hasse-interval BSGS point counting, j-invariant
//! construction, and exact division polynomials psi_3(x) and psi_5(x).

use std::collections::HashMap;

use crate::field::{
    isqrt_u64, legendre, mod_add, mod_inv, mod_mul, mod_neg, mod_sqrt, mod_sub, Poly, SplitMix64,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Point {
    pub inf: bool,
    pub x: u64,
    pub y: u64,
}

impl Point {
    pub const INF: Self = Self {
        inf: true,
        x: 0,
        y: 0,
    };

    pub fn affine(x: u64, y: u64) -> Self {
        Self { inf: false, x, y }
    }
}

impl Curve {
    pub fn new(p: u64, a: u64, b: u64) -> Option<Self> {
        let a = a % p;
        let b = b % p;
        let a3 = mod_mul(mod_mul(a, a, p), a, p);
        let b2 = mod_mul(b, b, p);
        let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
        if disc == 0 {
            None
        } else {
            Some(Self { p, a, b })
        }
    }

    pub fn j_invariant(&self) -> u64 {
        let p = self.p;
        let a3 = mod_mul(mod_mul(self.a, self.a, p), self.a, p);
        let b2 = mod_mul(self.b, self.b, p);
        let num = mod_mul(1728 % p, mod_mul(4, a3, p), p);
        let den = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
        mod_mul(num, mod_inv(den, p).expect("non-singular curve"), p)
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        if pt.inf {
            return true;
        }
        let p = self.p;
        let lhs = mod_mul(pt.y, pt.y, p);
        let x2 = mod_mul(pt.x, pt.x, p);
        let rhs = mod_add(
            mod_add(mod_mul(x2, pt.x, p), mod_mul(self.a, pt.x, p), p),
            self.b,
            p,
        );
        lhs == rhs
    }

    pub fn neg(&self, pt: Point) -> Point {
        if pt.inf {
            Point::INF
        } else {
            Point::affine(pt.x, mod_neg(pt.y, self.p))
        }
    }

    pub fn double(&self, pt: Point) -> Point {
        if pt.inf || pt.y == 0 {
            return Point::INF;
        }
        let p = self.p;
        let num = mod_add(mod_mul(3, mod_mul(pt.x, pt.x, p), p), self.a, p);
        let den = mod_mul(2, pt.y, p);
        let lam = mod_mul(num, mod_inv(den, p).expect("2y != 0"), p);
        let x3 = mod_sub(mod_mul(lam, lam, p), mod_mul(2, pt.x, p), p);
        let y3 = mod_sub(mod_mul(lam, mod_sub(pt.x, x3, p), p), pt.y, p);
        Point::affine(x3, y3)
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        if p1.inf {
            return p2;
        }
        if p2.inf {
            return p1;
        }
        if p1.x == p2.x {
            if mod_add(p1.y, p2.y, self.p) == 0 {
                return Point::INF;
            }
            return self.double(p1);
        }
        let p = self.p;
        let num = mod_sub(p2.y, p1.y, p);
        let den = mod_sub(p2.x, p1.x, p);
        let lam = mod_mul(num, mod_inv(den, p).expect("x2 != x1"), p);
        let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), p1.x, p), p2.x, p);
        let y3 = mod_sub(mod_mul(lam, mod_sub(p1.x, x3, p), p), p1.y, p);
        Point::affine(x3, y3)
    }

    pub fn mul(&self, mut k: u64, mut pt: Point) -> Point {
        let mut acc = Point::INF;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, pt);
            }
            pt = self.double(pt);
            k >>= 1;
        }
        acc
    }

    pub fn mul_signed(&self, k: i128, pt: Point) -> Point {
        if k == 0 {
            Point::INF
        } else if k > 0 {
            self.mul(k as u64, pt)
        } else {
            self.neg(self.mul((-k) as u64, pt))
        }
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> Point {
        let p = self.p;
        loop {
            let x = rng.gen_range(p);
            let x2 = mod_mul(x, x, p);
            let rhs = mod_add(
                mod_add(mod_mul(x2, x, p), mod_mul(self.a, x, p), p),
                self.b,
                p,
            );
            if let Some(y) = mod_sqrt(rhs, p) {
                let pt = if (rng.next_u64() & 1) == 0 {
                    Point::affine(x, y)
                } else {
                    Point::affine(x, mod_neg(y, p))
                };
                if !pt.inf {
                    return pt;
                }
            }
        }
    }

    pub fn quadratic_twist(&self) -> Self {
        let p = self.p;
        let mut d = 2u64;
        while legendre(d, p) != -1 {
            d += 1;
        }
        let d2 = mod_mul(d, d, p);
        let d3 = mod_mul(d2, d, p);
        Self {
            p,
            a: mod_mul(self.a, d2, p),
            b: mod_mul(self.b, d3, p),
        }
    }

    /// Construct a curve over F_p with the given j-invariant (for j != 0, 1728),
    /// or canonical representatives for j = 0 (y^2 = x^3 + 1) and j = 1728 (y^2 = x^3 + x).
    pub fn from_j(p: u64, j: u64) -> Self {
        let j = j % p;
        if j == 0 {
            return Self { p, a: 0, b: 1 };
        }
        let j1728 = 1728 % p;
        if j == j1728 {
            return Self { p, a: 1, b: 0 };
        }
        // k = j / (1728 - j), A = 3 k, B = 2 k => j(E) = 1728 * 4*(27 k^3) / (4*27 k^3 + 27*4 k^2) = 1728 k / (k + 1) = j!
        let k = mod_mul(j, mod_inv(mod_sub(j1728, j, p), p).unwrap(), p);
        Self {
            p,
            a: mod_mul(3, k, p),
            b: mod_mul(2, k, p),
        }
    }

    /// Exact #E(F_p) via Hasse-interval BSGS on E and its quadratic twist.
    pub fn count_points_bsgs(&self) -> u64 {
        let p = self.p;
        if p <= 2000 {
            let mut cnt = 1u64;
            for x in 0..p {
                let x2 = mod_mul(x, x, p);
                let rhs = mod_add(
                    mod_add(mod_mul(x2, x, p), mod_mul(self.a, x, p), p),
                    self.b,
                    p,
                );
                if rhs == 0 {
                    cnt += 1;
                } else if legendre(rhs, p) == 1 {
                    cnt += 2;
                }
            }
            return cnt;
        }
        let bound = 2 * isqrt_u64(p) + 2;
        let lo = (p + 1).saturating_sub(bound);
        let hi = p + 1 + bound;
        let m = isqrt_u64(2 * bound) + 1;
        let mut rng = SplitMix64::new(0x1234_5678_9abc_def0 ^ p ^ self.a.rotate_left(17) ^ self.b);

        let find_candidates_for_point = |curve: &Curve, pt: Point| -> Vec<u64> {
            let mut table: HashMap<u64, Vec<u64>> = HashMap::with_capacity((m as usize) + 2);
            let mut cur = Point::INF;
            for j in 0..=m {
                let key = if cur.inf { u64::MAX } else { cur.x };
                table.entry(key).or_default().push(j);
                cur = curve.add(cur, pt);
            }
            let step = curve.mul(2 * m, pt);
            let mut base = curve.mul(lo, pt);
            let mut cands = Vec::new();
            let mut k_base = lo;
            while k_base <= hi + m {
                let key = if base.inf { u64::MAX } else { base.x };
                if let Some(js) = table.get(&key) {
                    for &j in js {
                        if k_base + j <= hi && k_base + j >= lo && curve.mul(k_base + j, pt).inf {
                            cands.push(k_base + j);
                        }
                        if k_base >= j
                            && k_base - j >= lo
                            && k_base - j <= hi
                            && curve.mul(k_base - j, pt).inf
                        {
                            cands.push(k_base - j);
                        }
                    }
                }
                base = curve.add(base, step);
                k_base += 2 * m;
            }
            cands.sort_unstable();
            cands.dedup();
            cands
        };

        let twist = self.quadratic_twist();
        let mut candidates: Vec<u64> = Vec::new();
        for trial in 0..16 {
            let use_twist = (trial & 1) == 1;
            let c_ref = if use_twist { &twist } else { self };
            let pt = c_ref.random_point(&mut rng);
            let mut raw = find_candidates_for_point(c_ref, pt);
            if use_twist {
                raw = raw
                    .into_iter()
                    .filter_map(|nt| (2 * p + 2).checked_sub(nt))
                    .filter(|&n| n >= lo && n <= hi)
                    .collect();
                raw.sort_unstable();
                raw.dedup();
            }
            if candidates.is_empty() {
                candidates = raw;
            } else {
                candidates.retain(|x| raw.binary_search(x).is_ok());
            }
            if candidates.len() == 1 {
                return candidates[0];
            }
        }
        // Fallback: filter remaining candidates with extra random points on E and twist
        for _ in 0..32 {
            let pt = self.random_point(&mut rng);
            candidates.retain(|&n| self.mul(n, pt).inf);
            if candidates.len() == 1 {
                return candidates[0];
            }
            let pt2 = twist.random_point(&mut rng);
            candidates.retain(|&n| twist.mul(2 * p + 2 - n, pt2).inf);
            if candidates.len() == 1 {
                return candidates[0];
            }
        }
        // Deterministic fallback if group exponent is tiny (e.g. small p)
        let mut cnt = 1u64;
        for x in 0..p {
            let x2 = mod_mul(x, x, p);
            let rhs = mod_add(
                mod_add(mod_mul(x2, x, p), mod_mul(self.a, x, p), p),
                self.b,
                p,
            );
            if rhs == 0 {
                cnt += 1;
            } else if legendre(rhs, p) == 1 {
                cnt += 2;
            }
        }
        cnt
    }

    /// Cubic curve polynomial f(x) = x^3 + a*x + b.
    pub fn cubic_poly(&self) -> Poly {
        Poly::from_coeffs(vec![self.b, self.a, 0, 1], self.p)
    }

    /// Exact 3-division polynomial psi_3(x) = 3 x^4 + 6 A x^2 + 12 B x - A^2.
    pub fn psi_3(&self) -> Poly {
        let p = self.p;
        let a2 = mod_mul(self.a, self.a, p);
        Poly::from_coeffs(
            vec![
                mod_neg(a2, p),
                mod_mul(12, self.b, p),
                mod_mul(6, self.a, p),
                0,
                3 % p,
            ],
            p,
        )
    }

    /// Exact 5-division polynomial psi_5(x) of degree 12:
    /// psi_5 = (psi_4 / 2y) * 16 * f(x)^2 - psi_3(x)^3.
    pub fn psi_5(&self) -> Poly {
        let p = self.p;
        let a = self.a;
        let b = self.b;
        let a2 = mod_mul(a, a, p);
        let a3 = mod_mul(a2, a, p);
        let b2 = mod_mul(b, b, p);
        let ab = mod_mul(a, b, p);
        // phi_4_tilde = 2 x^6 + 10 A x^4 + 40 B x^3 - 10 A^2 x^2 - 8 A B x - 2 A^3 - 16 B^2
        let c0 = mod_neg(mod_add(mod_mul(2, a3, p), mod_mul(16, b2, p), p), p);
        let c1 = mod_neg(mod_mul(8, ab, p), p);
        let c2 = mod_neg(mod_mul(10, a2, p), p);
        let c3 = mod_mul(40, b, p);
        let c4 = mod_mul(10, a, p);
        let c6 = 2 % p;
        let phi4 = Poly::from_coeffs(vec![c0, c1, c2, c3, c4, 0, c6], p);
        let f = self.cubic_poly();
        let f2 = f.mul(&f, p);
        let term1 = phi4.mul(&f2, p).mul(&Poly::constant(16, p), p);
        let psi3 = self.psi_3();
        let term2 = psi3.mul(&psi3, p).mul(&psi3, p);
        term1.sub(&term2, p)
    }
}
