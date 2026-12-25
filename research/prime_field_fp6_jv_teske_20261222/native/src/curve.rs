//! Short Weierstrass elliptic curves E: y^2 = x^3 + a*x + b over F_{p^6}.

use crate::field::{Fp2, Fp6, Tower};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Curve {
    pub a: Fp6,
    pub b: Fp6,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Point {
    Inf,
    Aff(Fp6, Fp6),
}

impl Curve {
    pub fn from_j(t: &mut Tower, j: Fp6) -> Option<Self> {
        let j1728 = t.fp6_from_i64(1728);
        if j.is_zero() || j == j1728 {
            return None;
        }
        let k = t.fp6_sub(j1728, j);
        let c3 = t.fp6_from_i64(3);
        let c2 = t.fp6_from_i64(2);
        let jk = t.fp6_mul(j, k);
        let a = t.fp6_mul(c3, jk);
        let jk_k = t.fp6_mul(jk, k);
        let b = t.fp6_mul(c2, jk_k);
        Some(Curve { a, b })
    }

    pub fn from_legendre(t: &mut Tower, lam: Fp6) -> Option<Self> {
        if lam.is_zero() || lam == Fp6::ONE {
            return None;
        }
        // y^2 = x(x-1)(x-lam) = x^3 - (1+lam)x^2 + lam*x
        // Shift x = X + (1+lam)/3 -> X^3 + a*X + b
        let s = t.fp6_add(Fp6::ONE, lam);
        let three_inv = t.fp6_inv(t.fp6_from_i64(3))?;
        let shift = t.fp6_mul(s, three_inv);
        let s2 = t.fp6_sqr(s);
        let s2_3 = t.fp6_mul(s2, three_inv);
        let a = t.fp6_sub(lam, s2_3);
        let s3 = t.fp6_mul(s2, s);
        let two_s3 = t.fp6_mul(t.fp6_from_i64(2), s3);
        let inv27 = t.fp6_inv(t.fp6_from_i64(27))?;
        let ls = t.fp6_mul(lam, shift);
        let t27 = t.fp6_mul(two_s3, inv27);
        let b = t.fp6_sub(ls, t27);
        let c = Curve { a, b };
        if c.discriminant(t).is_zero() {
            return None;
        }
        Some(c)
    }

    pub fn discriminant(&self, t: &mut Tower) -> Fp6 {
        let a2 = t.fp6_sqr(self.a);
        let a3 = t.fp6_mul(self.a, a2);
        let b2 = t.fp6_sqr(self.b);
        let t1 = t.fp6_mul(t.fp6_from_i64(4), a3);
        let t2 = t.fp6_mul(t.fp6_from_i64(27), b2);
        t.fp6_add(t1, t2)
    }

    pub fn j_invariant(&self, t: &mut Tower) -> Fp6 {
        let a2 = t.fp6_sqr(self.a);
        let a3 = t.fp6_mul(self.a, a2);
        let num = t.fp6_mul(t.fp6_from_i64(4), a3);
        let b2 = t.fp6_sqr(self.b);
        let t27 = t.fp6_mul(t.fp6_from_i64(27), b2);
        let den = t.fp6_add(num, t27);
        let den_inv = t.fp6_inv(den).expect("singular curve");
        let nd = t.fp6_mul(num, den_inv);
        t.fp6_mul(t.fp6_from_i64(1728), nd)
    }

    pub fn rhs(&self, t: &mut Tower, x: Fp6) -> Fp6 {
        let x2 = t.fp6_sqr(x);
        let x3 = t.fp6_mul(x2, x);
        let ax = t.fp6_mul(self.a, x);
        t.fp6_add(t.fp6_add(x3, ax), self.b)
    }

    #[cfg(test)]
    pub fn is_on_curve(&self, t: &mut Tower, p: Point) -> bool {
        match p {
            Point::Inf => true,
            Point::Aff(x, y) => t.fp6_sqr(y) == self.rhs(t, x),
        }
    }

    /// Return all rational 2-torsion x-coordinates (roots of x^3 + a*x + b = 0 in F_{p^6}).
    pub fn two_torsion_roots(&self, t: &mut Tower) -> Vec<Fp6> {
        let poly = [self.b, self.a, Fp6::ZERO, Fp6::ONE];
        t.poly_roots(&poly)
    }

    pub fn has_full_two_torsion(&self, t: &mut Tower) -> bool {
        self.two_torsion_roots(t).len() == 3
    }

    pub fn neg(&self, t: &Tower, p: Point) -> Point {
        match p {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => Point::Aff(x, t.fp6_neg(y)),
        }
    }

    pub fn add(&self, t: &mut Tower, p: Point, q: Point) -> Point {
        match (p, q) {
            (Point::Inf, r) | (r, Point::Inf) => r,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if y1 == y2 && !y1.is_zero() {
                        let x1_2 = t.fp6_sqr(x1);
                        let three_x1_2 = t.fp6_mul(t.fp6_from_i64(3), x1_2);
                        let num = t.fp6_add(three_x1_2, self.a);
                        let den = t.fp6_add(y1, y1);
                        let den_inv = t.fp6_inv(den).unwrap();
                        let lam = t.fp6_mul(num, den_inv);
                        let lam2 = t.fp6_sqr(lam);
                        let x3 = t.fp6_sub(t.fp6_sub(lam2, x1), x2);
                        let dx = t.fp6_sub(x1, x3);
                        let ldx = t.fp6_mul(lam, dx);
                        let y3 = t.fp6_sub(ldx, y1);
                        Point::Aff(x3, y3)
                    } else {
                        Point::Inf
                    }
                } else {
                    let num = t.fp6_sub(y2, y1);
                    let den = t.fp6_sub(x2, x1);
                    let den_inv = t.fp6_inv(den).unwrap();
                    let lam = t.fp6_mul(num, den_inv);
                    let lam2 = t.fp6_sqr(lam);
                    let x3 = t.fp6_sub(t.fp6_sub(lam2, x1), x2);
                    let dx = t.fp6_sub(x1, x3);
                    let ldx = t.fp6_mul(lam, dx);
                    let y3 = t.fp6_sub(ldx, y1);
                    Point::Aff(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, t: &mut Tower, mut k: u128, mut p: Point) -> Point {
        let mut res = Point::Inf;
        while k > 0 {
            if k & 1 == 1 {
                res = self.add(t, res, p);
            }
            k >>= 1;
            if k > 0 {
                p = self.add(t, p, p);
            }
        }
        res
    }

    /// Exact quadratic twist by a non-square d in F_{p^6}.
    #[allow(dead_code)]
    pub fn twist(&self, t: &mut Tower, d: Fp6) -> Curve {
        let d2 = t.fp6_sqr(d);
        let d3 = t.fp6_mul(d2, d);
        Curve {
            a: t.fp6_mul(self.a, d2),
            b: t.fp6_mul(self.b, d3),
        }
    }

    /// Exact cardinality #E(F_{p^2}) for a subfield curve with a, b in F_{p^2}.
    pub fn count_fp2_points(&self, t: &mut Tower) -> u64 {
        assert!(self.a.is_in_fp2() && self.b.is_in_fp2());
        let a2 = self.a.c0;
        let b2 = self.b.c0;
        let p = t.p;
        let p2 = p * p;
        let exp = (p2 - 1) / 2;
        let mut count = 1u64; // point at infinity
        for a0 in 0..p {
            for a1 in 0..p {
                let x = Fp2 { a0, a1 };
                let x2 = t.fp2_sqr(x);
                let x3 = t.fp2_mul(x2, x);
                let ax = t.fp2_mul(a2, x);
                let rhs = t.fp2_add(t.fp2_add(x3, ax), b2);
                if rhs.is_zero() {
                    count += 1;
                } else {
                    // Euler criterion in F_{p^2}
                    let mut base = rhs;
                    let mut e = exp;
                    let mut res = Fp2::ONE;
                    while e > 0 {
                        if e & 1 == 1 {
                            res = t.fp2_mul(res, base);
                        }
                        e >>= 1;
                        if e > 0 {
                            base = t.fp2_sqr(base);
                        }
                    }
                    if res == Fp2::ONE {
                        count += 2;
                    }
                }
            }
        }
        count
    }

    /// Exact Weil lift from #E(F_{p^2}) to #E(F_{p^6}) = N_2 * Q_3.
    /// Returns (n2, q3, n6).
    pub fn weil_order_from_fp2(&self, t: &mut Tower) -> (u64, u128, u128) {
        let n2 = self.count_fp2_points(t);
        let p2 = (t.p as i128) * (t.p as i128);
        let t2 = p2 + 1 - n2 as i128;
        let q3 = p2 * p2 + (t2 - 1) * p2 + t2 * t2 + t2 + 1;
        let q3_u = q3 as u128;
        let n6 = (n2 as u128) * q3_u;
        (n2, q3_u, n6)
    }
}

    /// Largest prime factor of n.
pub fn largest_prime_factor(mut n: u128) -> u128 {
    let mut best = 1u128;
    while n.is_multiple_of(2) {
        best = 2;
        n /= 2;
    }
    let mut d = 3u128;
    while d * d <= n {
        while n.is_multiple_of(d) {
            best = d;
            n /= d;
        }
        d += 2;
    }
    if n > 1 {
        best = n;
    }
    best
}

/// Find a deterministic non-square in F_{p^6}.
pub fn find_nonsquare(t: &mut Tower) -> Fp6 {
    let mut idx = 2u64;
    loop {
        let cand = t.fp6_from_index(idx);
        if !cand.is_zero() && !t.fp6_is_square(cand) {
            return cand;
        }
        idx += 1;
    }
}

/// Compute modular inverse a^{-1} mod r (r prime, 0 < a < r).
pub fn mod_inv(a: u128, r: u128) -> u128 {
    let mut t = 0i128;
    let mut newt = 1i128;
    let mut rr = r as i128;
    let mut newr = (a % r) as i128;
    while newr != 0 {
        let q = rr / newr;
        let tmp_t = t - q * newt;
        t = newt;
        newt = tmp_t;
        let tmp_r = rr - q * newr;
        rr = newr;
        newr = tmp_r;
    }
    assert!(rr == 1, "not invertible mod r");
    if t < 0 {
        (t + r as i128) as u128
    } else {
        t as u128
    }
}

pub fn mod_add(a: u128, b: u128, r: u128) -> u128 {
    let s = a + b;
    if s >= r { s - r } else { s }
}

pub fn mod_sub(a: u128, b: u128, r: u128) -> u128 {
    if a >= b { a - b } else { a + r - b }
}

pub fn mod_mul(a: u128, b: u128, r: u128) -> u128 {
    (a * b) % r
}
