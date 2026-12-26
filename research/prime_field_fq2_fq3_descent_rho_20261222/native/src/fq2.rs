//! Quadratic extension field `F_{q^2} = F_q[t] / (t^2 - delta)` where `delta` is a non-square in `F_q`.
//! All base-field multiplications are counted accurately in `FpmCounter`.

use crate::fp::{fp_add, fp_inv, fp_legendre, fp_mul, fp_neg, fp_sqr, fp_sqrt, fp_sub, FpmCounter};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fq2Field {
    pub q: u64,
    pub delta: u64,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Fq2 {
    pub c0: u64,
    pub c1: u64,
}

impl Fq2 {
    #[inline]
    pub const fn zero() -> Self {
        Self { c0: 0, c1: 0 }
    }

    #[cfg(test)]
    #[inline]
    pub const fn one() -> Self {
        Self { c0: 1, c1: 0 }
    }

    #[inline]
    pub const fn from_fp(a: u64) -> Self {
        Self { c0: a, c1: 0 }
    }

    #[inline]
    pub const fn new(c0: u64, c1: u64) -> Self {
        Self { c0, c1 }
    }

    #[inline]
    pub fn is_zero(&self) -> bool {
        self.c0 == 0 && self.c1 == 0
    }
}

impl Fq2Field {
    pub fn new(q: u64, delta: u64) -> Self {
        Self { q, delta }
    }

    #[inline]
    pub fn add(&self, a: Fq2, b: Fq2) -> Fq2 {
        Fq2 {
            c0: fp_add(a.c0, b.c0, self.q),
            c1: fp_add(a.c1, b.c1, self.q),
        }
    }

    #[inline]
    pub fn sub(&self, a: Fq2, b: Fq2) -> Fq2 {
        Fq2 {
            c0: fp_sub(a.c0, b.c0, self.q),
            c1: fp_sub(a.c1, b.c1, self.q),
        }
    }

    #[inline]
    pub fn neg(&self, a: Fq2) -> Fq2 {
        Fq2 {
            c0: fp_neg(a.c0, self.q),
            c1: fp_neg(a.c1, self.q),
        }
    }

    /// Karatsuba multiplication in `F_{q^2}`: 3 `F_q` muls + 1 mul by `delta` = 4 `FPM`.
    #[inline]
    pub fn mul(&self, a: Fq2, b: Fq2, c: &mut FpmCounter) -> Fq2 {
        let q = self.q;
        let a0b0 = fp_mul(a.c0, b.c0, q, c);
        let a1b1 = fp_mul(a.c1, b.c1, q, c);
        let s = fp_mul(fp_add(a.c0, a.c1, q), fp_add(b.c0, b.c1, q), q, c);
        let d_a1b1 = fp_mul(self.delta, a1b1, q, c);
        Fq2 {
            c0: fp_add(a0b0, d_a1b1, q),
            c1: fp_sub(fp_sub(s, a0b0, q), a1b1, q),
        }
    }

    /// Squaring in `F_{q^2}`: 3 `FPM` (complex squaring).
    #[inline]
    pub fn sqr(&self, a: Fq2, c: &mut FpmCounter) -> Fq2 {
        let q = self.q;
        let a0_sq = fp_sqr(a.c0, q, c);
        let a1_sq = fp_sqr(a.c1, q, c);
        let d_a1 = fp_mul(self.delta, a1_sq, q, c);
        let cross = fp_mul(a.c0, a.c1, q, c);
        Fq2 {
            c0: fp_add(a0_sq, d_a1, q),
            c1: fp_add(cross, cross, q),
        }
    }

    /// Exact inversion in `F_{q^2}` via norm `a0^2 - delta * a1^2`.
    #[inline]
    pub fn inv(&self, a: Fq2, c: &mut FpmCounter) -> Fq2 {
        debug_assert!(!a.is_zero(), "inversion of zero in F_q2");
        let q = self.q;
        let a0_sq = fp_sqr(a.c0, q, c);
        let a1_sq = fp_sqr(a.c1, q, c);
        let d_a1 = fp_mul(self.delta, a1_sq, q, c);
        let norm = fp_sub(a0_sq, d_a1, q);
        let inv_norm = fp_inv(norm, q, c);
        Fq2 {
            c0: fp_mul(a.c0, inv_norm, q, c),
            c1: fp_mul(fp_neg(a.c1, q), inv_norm, q, c),
        }
    }

    /// Exact square root in `F_{q^2}` via norm reduction to `F_q`.
    pub fn sqrt(&self, a: Fq2, c: &mut FpmCounter) -> Option<Fq2> {
        let q = self.q;
        if a.is_zero() {
            return Some(Fq2::zero());
        }
        if a.c1 == 0 {
            if let Some(s) = fp_sqrt(a.c0, q, c) {
                return Some(Fq2::from_fp(s));
            }
            let d_inv = fp_inv(self.delta, q, c);
            let s = fp_sqrt(fp_mul(a.c0, d_inv, q, c), q, c)?;
            return Some(Fq2::new(0, s));
        }
        let a0_sq = fp_sqr(a.c0, q, c);
        let a1_sq = fp_sqr(a.c1, q, c);
        let d_a1 = fp_mul(self.delta, a1_sq, q, c);
        let norm = fp_sub(a0_sq, d_a1, q);
        if fp_legendre(norm, q, c) != 1 {
            return None;
        }
        let gamma = fp_sqrt(norm, q, c)?;
        let inv2 = fp_inv(2 % q, q, c);
        let x0_sq_pos = fp_mul(fp_add(a.c0, gamma, q), inv2, q, c);
        let x0_sq = if fp_legendre(x0_sq_pos, q, c) == 1 {
            x0_sq_pos
        } else {
            fp_mul(fp_sub(a.c0, gamma, q), inv2, q, c)
        };
        let x0 = fp_sqrt(x0_sq, q, c)?;
        let two_x0 = fp_add(x0, x0, q);
        let x1 = fp_mul(a.c1, fp_inv(two_x0, q, c), q, c);
        let cand = Fq2::new(x0, x1);
        if self.sqr(cand, c) == a {
            Some(cand)
        } else {
            None
        }
    }

    pub fn is_square(&self, a: Fq2, c: &mut FpmCounter) -> bool {
        if a.is_zero() {
            return true;
        }
        let q = self.q;
        let a0_sq = fp_sqr(a.c0, q, c);
        let a1_sq = fp_sqr(a.c1, q, c);
        let d_a1 = fp_mul(self.delta, a1_sq, q, c);
        let norm = fp_sub(a0_sq, d_a1, q);
        fp_legendre(norm, q, c) == 1
    }
}
