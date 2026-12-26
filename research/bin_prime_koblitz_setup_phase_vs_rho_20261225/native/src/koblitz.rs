//! Exact binary Koblitz curve E_a(F_{2^n}): y^2 + x*y = x^3 + a*x^2 + 1 (a in {0, 1}),
//! with Frobenius endomorphism tau(x, y) = (x^2, y^2) and exact 2n-orbit canonicalization.

use crate::gf2n::Gf2n;

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum KPoint {
    Inf,
    Aff { x: u32, y: u32 },
}

#[derive(Clone, Copy, Debug)]
pub struct KoblitzCurve {
    pub field: Gf2n,
    pub a: u32, // 0 or 1
    pub mu: i64,
    pub cofactor: u64,
    pub r: u64,
    pub g: KPoint,
    pub lambda_tau: u64,
}

impl KoblitzCurve {
    pub fn is_on_curve(&self, p: KPoint) -> bool {
        match p {
            KPoint::Inf => true,
            KPoint::Aff { x, y } => {
                let f = self.field;
                let lhs = f.add(f.sq(y), f.mul(x, y));
                let x2 = f.sq(x);
                let rhs = f.add(f.mul(x2, f.add(x, self.a)), 1);
                lhs == rhs
            }
        }
    }

    #[inline]
    pub fn neg(&self, p: KPoint) -> KPoint {
        match p {
            KPoint::Inf => KPoint::Inf,
            KPoint::Aff { x, y } => KPoint::Aff { x, y: x ^ y },
        }
    }

    #[inline]
    pub fn frob(&self, p: KPoint) -> KPoint {
        match p {
            KPoint::Inf => KPoint::Inf,
            KPoint::Aff { x, y } => KPoint::Aff {
                x: self.field.sq(x),
                y: self.field.sq(y),
            },
        }
    }

    pub fn add(&self, p: KPoint, q: KPoint, ops: &mut u64) -> KPoint {
        *ops += 1;
        match (p, q) {
            (KPoint::Inf, r) | (r, KPoint::Inf) => r,
            (KPoint::Aff { x: x1, y: y1 }, KPoint::Aff { x: x2, y: y2 }) => {
                let f = self.field;
                if x1 == x2 {
                    if (y1 ^ y2) == x1 || x1 == 0 {
                        return KPoint::Inf;
                    }
                    // Point doubling
                    let lam = x1 ^ f.mul(y1, f.inv(x1));
                    let x3 = f.sq(lam) ^ lam ^ self.a;
                    let y3 = f.sq(x1) ^ f.mul(lam ^ 1, x3);
                    KPoint::Aff { x: x3, y: y3 }
                } else {
                    let lam = f.mul(y1 ^ y2, f.inv(x1 ^ x2));
                    let x3 = f.sq(lam) ^ lam ^ x1 ^ x2 ^ self.a;
                    let y3 = f.mul(lam, x1 ^ x3) ^ x3 ^ y1;
                    KPoint::Aff { x: x3, y: y3 }
                }
            }
        }
    }

    #[inline]
    pub fn sub(&self, p: KPoint, q: KPoint, ops: &mut u64) -> KPoint {
        self.add(p, self.neg(q), ops)
    }

    pub fn mul(&self, mut k: u64, mut base: KPoint, ops: &mut u64) -> KPoint {
        let mut acc = KPoint::Inf;
        while k != 0 {
            if (k & 1) != 0 {
                acc = self.add(acc, base, ops);
            }
            k >>= 1;
            if k != 0 {
                base = self.add(base, base, ops);
            }
        }
        acc
    }

    /// Canonicalize P modulo <tau, -1> (order 2n).
    /// Returns (P_canon, sign, j) such that P_canon = sign * tau^j(P), sign in {+1, -1}, j in 0..n.
    pub fn canon_orbit(&self, p: KPoint) -> (KPoint, i8, u32) {
        match p {
            KPoint::Inf => (KPoint::Inf, 1, 0),
            KPoint::Aff { .. } => {
                let mut cur = p;
                let mut best = p;
                let mut best_s = 1i8;
                let mut best_j = 0u32;
                for j in 0..self.field.deg {
                    if cur < best {
                        best = cur;
                        best_s = 1;
                        best_j = j;
                    }
                    let neg_cur = self.neg(cur);
                    if neg_cur < best {
                        best = neg_cur;
                        best_s = -1;
                        best_j = j;
                    }
                    cur = self.frob(cur);
                }
                (best, best_s, best_j)
            }
        }
    }

    /// Precompute lambda_tau^j mod r for j in 0..n.
    pub fn lambda_powers(&self) -> Vec<u64> {
        let n = self.field.deg as usize;
        let mut pows = Vec::with_capacity(n);
        let mut cur = 1u64;
        for _ in 0..n {
            pows.push(cur);
            cur = (cur * self.lambda_tau) % self.r;
        }
        pows
    }

    /// Lift sequential x in F_{2^n} to a point in <G> \ {O} without knowing its discrete log.
    pub fn lift_x_to_subgroup(&self, x: u32, ops: &mut u64) -> Option<KPoint> {
        if x == 0 || x > self.field.mask {
            return None;
        }
        let f = self.field;
        let x2 = f.sq(x);
        let rhs = f.add(f.mul(x2, f.add(x, self.a)), 1);
        let rhs_norm = f.mul(rhs, f.inv(x2));
        if f.trace(rhs_norm) != 0 {
            return None;
        }
        let z = f.half_trace(rhs_norm);
        let y = f.mul(x, z);
        let p = KPoint::Aff { x, y };
        debug_assert!(self.is_on_curve(p));
        let sub = self.mul(self.cofactor, p, ops);
        if sub == KPoint::Inf {
            None
        } else {
            Some(sub)
        }
    }
}
