#![forbid(unsafe_code)]

use crate::field::{add_mod, inv_mod, mul_mod, neg_mod, sqrt_mod, sub_mod};

/// Affine or projective infinity point on short Weierstrass curve E(F_p): y^2 = x^3 + a*x + b.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum EcPoint {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct ShortWeierstrass {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl ShortWeierstrass {
    pub fn new(p: u64, a: u64, b: u64) -> Self {
        Self {
            p,
            a: a % p,
            b: b % p,
        }
    }

    pub fn discriminant_nonzero(&self) -> bool {
        let a3 = mul_mod(mul_mod(self.a, self.a, self.p), self.a, self.p);
        let b2 = mul_mod(self.b, self.b, self.p);
        let term1 = mul_mod(4, a3, self.p);
        let term2 = mul_mod(27, b2, self.p);
        add_mod(term1, term2, self.p) != 0
    }

    #[inline]
    pub fn is_on_curve(&self, pt: EcPoint) -> bool {
        match pt {
            EcPoint::Inf => true,
            EcPoint::Affine(x, y) => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                let lhs = mul_mod(y, y, self.p);
                let x2 = mul_mod(x, x, self.p);
                let x3 = mul_mod(x2, x, self.p);
                let ax = mul_mod(self.a, x, self.p);
                let rhs = add_mod(add_mod(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    #[inline]
    pub fn neg(&self, pt: EcPoint) -> EcPoint {
        match pt {
            EcPoint::Inf => EcPoint::Inf,
            EcPoint::Affine(x, y) => EcPoint::Affine(x, neg_mod(y, self.p)),
        }
    }

    /// Affine point addition; increments `ops_count` by 1 EC op if provided.
    #[inline]
    pub fn add(&self, p1: EcPoint, p2: EcPoint) -> EcPoint {
        let p = self.p;
        match (p1, p2) {
            (EcPoint::Inf, q) | (q, EcPoint::Inf) => q,
            (EcPoint::Affine(x1, y1), EcPoint::Affine(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, p) == 0 {
                        return EcPoint::Inf;
                    }
                    // Point doubling
                    let num = add_mod(mul_mod(3, mul_mod(x1, x1, p), p), self.a, p);
                    let den = add_mod(y1, y1, p);
                    let lam = mul_mod(num, inv_mod(den, p).expect("y1 != 0"), p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), x1, p), x2, p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                    EcPoint::Affine(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, p);
                    let den = sub_mod(x2, x1, p);
                    let lam = mul_mod(num, inv_mod(den, p).expect("x1 != x2"), p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), x1, p), x2, p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                    EcPoint::Affine(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, pt: EcPoint, mut k: u64) -> EcPoint {
        let mut acc = EcPoint::Inf;
        let mut base = pt;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    /// Exhaustive O(p) enumeration of all points of E(F_p) including Inf.
    pub fn enumerate_points(&self) -> Vec<EcPoint> {
        let p = self.p;
        let mut pts = Vec::with_capacity(p as usize + 64);
        pts.push(EcPoint::Inf);
        for x in 0..p {
            let x2 = mul_mod(x, x, p);
            let x3 = mul_mod(x2, x, p);
            let rhs = add_mod(add_mod(x3, mul_mod(self.a, x, p), p), self.b, p);
            if rhs == 0 {
                pts.push(EcPoint::Affine(x, 0));
            } else if let Some(y) = sqrt_mod(rhs, p) {
                pts.push(EcPoint::Affine(x, y));
                pts.push(EcPoint::Affine(x, p - y));
            }
        }
        pts
    }

    /// Find deterministic generator of prime-order subgroup <G> of order `r` (with cofactor `h`).
    pub fn find_subgroup_generator(&self, pts: &[EcPoint], h: u64, r: u64) -> Option<EcPoint> {
        for &pt in pts {
            if pt == EcPoint::Inf {
                continue;
            }
            let g = self.scalar_mul(pt, h);
            if g != EcPoint::Inf && self.scalar_mul(g, r) == EcPoint::Inf {
                return Some(g);
            }
        }
        None
    }

    /// Coefficients (p2, p1, p0) of Semaev's 3-variable summation polynomial
    /// S_3(x1, x2, X) = p2 * X^2 + p1 * X + p0 mod p.
    pub fn semaev_s3_coeffs(&self, x1: u64, x2: u64) -> (u64, u64, u64) {
        let p = self.p;
        let a = self.a;
        let b = self.b;
        let diff = sub_mod(x1, x2, p);
        let p2 = mul_mod(diff, diff, p);

        let sum = add_mod(x1, x2, p);
        let prod = mul_mod(x1, x2, p);
        let inner = add_mod(mul_mod(sum, add_mod(prod, a, p), p), add_mod(b, b, p), p);
        let p1 = neg_mod(add_mod(inner, inner, p), p);

        let prod_minus_a = sub_mod(prod, a, p);
        let term1 = mul_mod(prod_minus_a, prod_minus_a, p);
        let term2 = mul_mod(mul_mod(4, b, p), sum, p);
        let p0 = sub_mod(term1, term2, p);
        (p2, p1, p0)
    }

    /// Evaluate Semaev's 4-variable summation polynomial S_4(x1, x2, x3, x4) mod p
    /// via exact 4x4 Sylvester resultant Res_X(S_3(x1, x2, X), S_3(x3, x4, X)).
    pub fn semaev_s4_eval(&self, x1: u64, x2: u64, x3: u64, x4: u64) -> u64 {
        let p = self.p;
        let (p2, p1, p0) = self.semaev_s3_coeffs(x1, x2);
        let (q2, q1, q0) = self.semaev_s3_coeffs(x3, x4);

        let t1 = sub_mod(mul_mod(p2, q0, p), mul_mod(p0, q2, p), p);
        let t2 = sub_mod(mul_mod(p2, q1, p), mul_mod(p1, q2, p), p);
        let t3 = sub_mod(mul_mod(p1, q0, p), mul_mod(p0, q1, p), p);
        sub_mod(mul_mod(t1, t1, p), mul_mod(t2, t3, p), p)
    }
}
