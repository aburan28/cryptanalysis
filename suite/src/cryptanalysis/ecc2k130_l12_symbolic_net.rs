//! Symbolic (generic) rank-2 elliptic-net evaluator for the ECC2K-130
//! height-barrier investigation.
//!
//! The Lean certificate decomposition (`ECSolve.QuotientHalve.common`) says
//! the recovered denominator is `D = D0^(8*H^2)`, where `D0` is the common
//! denominator of the `13*3^(r-1)` *short* net values (one axis in
//! `[-6,6]`, the rest in `[-1,1]`).  The degree bound for `D0` is
//! `2*cap(4r+6)*13*3^(r-1)` (~2^224 bits), independent of the radius `H`.
//! That bound is a worst case; the *actual* degree of `D0` is the open
//! question this module probes.
//!
//! The concrete F2m net evaluator (`Ecc2k130Net2::w`) returns characteristic-2
//! field elements, so it carries no denominator information.  The net values
//! are nevertheless genuine rational functions of the curve coordinates:
//! the confluent determinant base case gives `W = det*z_factor/denom` with
//! `denom = prod (x_i+x_j)^(m_i*m_j)`, and the parity recurrence divides by
//! `Z(P)`.  This module evaluates the same recurrence over a multivariate
//! polynomial ring `F2[x1,y1,z1,x2,y2,z2]` with the values carried as
//! numerator/denominator polynomial pairs, so the common denominator `D0` of a
//! set of net values can be computed exactly and its true degree compared to
//! the Lean worst-case bound.
//!
//! Scope: this is the generic rational evaluator used only for the height
//! investigation (small generic instances).  It is *not* the production
//! recovery path, which stays on the exact F2m evaluator.

use std::collections::BTreeMap;

/// A monomial is an exponent vector, one entry per ring variable.
type Mono = Vec<u32>;

/// One multivariate polynomial over F2: a sparse map from monomials to
/// coefficients (always reduced to 0 or 1; zero coefficients are absent).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Poly2 {
    /// `nvars` is the number of ring variables (fixed for the whole type
    /// within one evaluation); monomials are exponent vectors of length
    /// `nvars`.
    nvars: usize,
    terms: BTreeMap<Mono, u8>,
}

impl Poly2 {
    pub fn zero(nvars: usize) -> Self {
        Self { nvars, terms: BTreeMap::new() }
    }

    pub fn one(nvars: usize) -> Self {
        let mut t = BTreeMap::new();
        t.insert(vec![0u32; nvars], 1);
        Self { nvars, terms: t }
    }

    /// The variable at index `i` (exponent 1 in slot `i`).
    pub fn var(nvars: usize, i: usize) -> Self {
        assert!(i < nvars, "variable index out of range");
        let mut m = vec![0u32; nvars];
        m[i] = 1;
        let mut t = BTreeMap::new();
        t.insert(m, 1);
        Self { nvars, terms: t }
    }

    pub fn nvars(&self) -> usize {
        self.nvars
    }

    pub fn is_zero(&self) -> bool {
        self.terms.is_empty()
    }

    pub fn is_one(&self) -> bool {
        self.terms.len() == 1
            && self.terms.values().next() == Some(&1)
            && self.terms.keys().next().map(|m| m.iter().all(|&e| e == 0)) == Some(true)
    }

    /// Total degree (max over monomials of the sum of exponents).
    pub fn total_degree(&self) -> u32 {
        self.terms
            .keys()
            .map(|m| m.iter().map(|&e| e).sum())
            .max()
            .unwrap_or(0)
    }

    fn add_term(&mut self, m: Mono, c: u8) {
        if c == 0 {
            return;
        }
        match self.terms.get_mut(&m) {
            Some(existing) => {
                let s = *existing ^ c;
                if s == 0 {
                    self.terms.remove(&m);
                } else {
                    *existing = s;
                }
            }
            None => {
                self.terms.insert(m, c);
            }
        }
    }

    pub fn add(&self, other: &Self) -> Self {
        assert_eq!(self.nvars, other.nvars, "Poly2::add: nvars mismatch");
        let mut out = self.clone();
        for (m, c) in &other.terms {
            out.add_term(m.clone(), *c);
        }
        out
    }

    pub fn mul(&self, other: &Self) -> Self {
        assert_eq!(self.nvars, other.nvars, "Poly2::mul: nvars mismatch");
        let mut out = Self::zero(self.nvars);
        for (m1, c1) in &self.terms {
            for (m2, c2) in &other.terms {
                // F2 coefficient product (stored coefficients are always 1).
                let c = *c1 & *c2;
                if c == 0 {
                    continue;
                }
                let m: Mono = m1.iter().zip(m2.iter()).map(|(&a, &b)| a + b).collect();
                out.add_term(m, c);
            }
        }
        out
    }

    pub fn pow(&self, e: u32) -> Self {
        let mut base = self.clone();
        let mut acc = Self::one(self.nvars);
        let mut n = e;
        while n > 0 {
            if n & 1 == 1 {
                acc = acc.mul(&base);
            }
            base = base.mul(&base);
            n >>= 1;
        }
        acc
    }
}

/// A rational function `num/den` over `F2[x_0..x_{nvars-1}]`.  The denominator
/// is normalised to be non-zero; no cancellation between numerator and
/// denominator is performed (the height probe only needs the denominator
/// ideal's generators, and over-estimating by common factors is harmless for
/// an upper-bound degree reading — but the recurrence is built to keep
/// numerators/denominators coprime in practice because the base-case
/// determinant is coprime to the `(x_i+x_j)` denominator).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RatFn {
    pub num: Poly2,
    pub den: Poly2,
}

impl RatFn {
    pub fn poly(p: Poly2) -> Self {
        let n = p.nvars();
        Self { num: p, den: Poly2::one(n) }
    }

    pub fn zero(nvars: usize) -> Self {
        Self { num: Poly2::zero(nvars), den: Poly2::one(nvars) }
    }

    pub fn one(nvars: usize) -> Self {
        Self { num: Poly2::one(nvars), den: Poly2::one(nvars) }
    }

    pub fn var(nvars: usize, i: usize) -> Self {
        Self::poly(Poly2::var(nvars, i))
    }

    pub fn is_zero(&self) -> bool {
        self.num.is_zero()
    }

    pub fn add(&self, other: &Self) -> Self {
        // (a.num*b.den + b.num*a.den) / (a.den*b.den)
        let num = self.num.mul(&other.den).add(&other.num.mul(&self.den));
        let den = self.den.mul(&other.den);
        Self { num, den }
    }

    pub fn mul(&self, other: &Self) -> Self {
        Self { num: self.num.mul(&other.num), den: self.den.mul(&other.den) }
    }

    pub fn square(&self) -> Self {
        self.mul(self)
    }

    pub fn inv(&self) -> Self {
        assert!(!self.is_zero(), "RatFn::inv of zero");
        Self { num: self.den.clone(), den: self.num.clone() }
    }

    /// Total degree of the denominator (a proxy for the height contribution).
    pub fn den_degree(&self) -> u32 {
        self.den.total_degree()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn poly2_f2_arithmetic_is_correct() {
        let n = 2;
        let x = Poly2::var(n, 0);
        let y = Poly2::var(n, 1);
        // x + x = 0 in F2.
        assert!(x.add(&x).is_zero());
        // x*y has total degree 2.
        let xy = x.mul(&y);
        assert_eq!(xy.total_degree(), 2);
        // (x+y)^2 = x^2 + y^2 in F2 (Frobenius).
        let s = x.add(&y);
        let sq = s.mul(&s);
        let x2 = x.mul(&x);
        let y2 = y.mul(&y);
        assert_eq!(sq, x2.add(&y2));
    }

    #[test]
    fn ratfn_field_laws() {
        let n = 2;
        let x = RatFn::var(n, 0);
        let y = RatFn::var(n, 1);
        // x * (1/x) = x/x (uncancelled: numerator x, denominator x).
        let inv_x = x.inv();
        let prod = x.mul(&inv_x);
        assert_eq!(prod.num, x.num);
        assert_eq!(prod.den, x.num);
        // (x+y) + (x+y) = 0 in F2 (char 2).
        let s = x.add(&y);
        assert!(s.add(&s).is_zero());
        // x + x = 0 (additive inverse is self in char 2).
        assert!(x.add(&x).is_zero());
        // multiplication distributes: x*(y+1) = x*y + x.
        let one = RatFn::one(n);
        let lhs = x.mul(&y.add(&one));
        let rhs = x.mul(&y).add(&x);
        assert_eq!(lhs.num, rhs.num);
        assert_eq!(lhs.den, rhs.den);
    }
}