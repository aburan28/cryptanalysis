//! Sparse multivariate polynomials over `F_p`, just enough to *build* the
//! decomposition systems and emit them in msolve's input format. No Groebner
//! arithmetic lives here: the solving is done by msolve 0.9.4, the allowed
//! external baseline.

use crate::field::Field;
use std::collections::BTreeMap;

/// Exponent vector over a fixed number of variables.
pub type Mono = Vec<u32>;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Poly {
    pub nvars: usize,
    pub terms: BTreeMap<Mono, u64>,
}

/// A slot of an abstract polynomial: either a variable of the target ring or a
/// field constant.
#[derive(Debug, Clone, Copy)]
pub enum Slot {
    Var(usize),
    Const(u64),
}

impl Poly {
    pub fn zero(nvars: usize) -> Self {
        Poly { nvars, terms: BTreeMap::new() }
    }

    pub fn constant(nvars: usize, c: u64) -> Self {
        let mut p = Poly::zero(nvars);
        if c != 0 {
            p.terms.insert(vec![0; nvars], c);
        }
        p
    }

    pub fn var(nvars: usize, i: usize) -> Self {
        assert!(i < nvars);
        let mut m = vec![0u32; nvars];
        m[i] = 1;
        let mut p = Poly::zero(nvars);
        p.terms.insert(m, 1);
        p
    }

    pub fn is_zero(&self) -> bool {
        self.terms.is_empty()
    }

    pub fn n_terms(&self) -> usize {
        self.terms.len()
    }

    /// Total degree; the zero polynomial has degree 0 by convention here.
    pub fn total_degree(&self) -> u32 {
        self.terms.keys().map(|m| m.iter().sum::<u32>()).max().unwrap_or(0)
    }

    pub fn degree_in(&self, i: usize) -> u32 {
        self.terms.keys().map(|m| m[i]).max().unwrap_or(0)
    }

    fn insert(&mut self, m: Mono, c: u64, f: &Field) {
        if c == 0 {
            return;
        }
        match self.terms.get_mut(&m) {
            Some(v) => {
                let s = f.add(*v, c);
                if s == 0 {
                    self.terms.remove(&m);
                } else {
                    *v = s;
                }
            }
            None => {
                self.terms.insert(m, c);
            }
        }
    }

    pub fn add(&self, other: &Poly, f: &Field) -> Poly {
        assert_eq!(self.nvars, other.nvars);
        let mut out = self.clone();
        for (m, c) in &other.terms {
            out.insert(m.clone(), *c, f);
        }
        out
    }

    pub fn scale(&self, k: u64, f: &Field) -> Poly {
        let mut out = Poly::zero(self.nvars);
        for (m, c) in &self.terms {
            out.insert(m.clone(), f.mul(*c, k), f);
        }
        out
    }

    pub fn sub(&self, other: &Poly, f: &Field) -> Poly {
        self.add(&other.scale(f.p - 1, f), f)
    }

    pub fn mul(&self, other: &Poly, f: &Field) -> Poly {
        assert_eq!(self.nvars, other.nvars);
        let mut out = Poly::zero(self.nvars);
        for (m1, c1) in &self.terms {
            for (m2, c2) in &other.terms {
                let m: Mono = m1.iter().zip(m2.iter()).map(|(a, b)| a + b).collect();
                out.insert(m, f.mul(*c1, *c2), f);
            }
        }
        out
    }

    pub fn pow(&self, e: u32, f: &Field) -> Poly {
        let mut acc = Poly::constant(self.nvars, 1);
        for _ in 0..e {
            acc = acc.mul(self, f);
        }
        acc
    }

    /// Evaluate at a full assignment.
    pub fn eval(&self, xs: &[u64], f: &Field) -> u64 {
        assert_eq!(xs.len(), self.nvars);
        let mut acc = 0u64;
        for (m, c) in &self.terms {
            let mut t = *c;
            for (i, e) in m.iter().enumerate() {
                for _ in 0..*e {
                    t = f.mul(t, xs[i]);
                }
            }
            acc = f.add(acc, t);
        }
        acc
    }

    /// Re-interpret an abstract polynomial in `self.nvars` slots inside a ring
    /// with `nvars_out` variables, mapping slot `i` through `slots[i]`.
    pub fn substitute(&self, slots: &[Slot], nvars_out: usize, f: &Field) -> Poly {
        assert_eq!(slots.len(), self.nvars);
        let mut out = Poly::zero(nvars_out);
        for (m, c) in &self.terms {
            let mut coeff = *c;
            let mut mono = vec![0u32; nvars_out];
            for (i, e) in m.iter().enumerate() {
                if *e == 0 {
                    continue;
                }
                match slots[i] {
                    Slot::Var(v) => mono[v] += e,
                    Slot::Const(k) => {
                        for _ in 0..*e {
                            coeff = f.mul(coeff, k);
                        }
                    }
                }
            }
            out.insert(mono, coeff, f);
        }
        out
    }

    /// msolve input syntax, e.g. `3*x1^2*x2+786430`.
    pub fn to_msolve(&self, names: &[String]) -> String {
        assert_eq!(names.len(), self.nvars);
        if self.terms.is_empty() {
            return "0".to_string();
        }
        // Descending degree then descending exponent vector: stable and readable.
        let mut keys: Vec<&Mono> = self.terms.keys().collect();
        keys.sort_by(|a, b| {
            let da: u32 = a.iter().sum();
            let db: u32 = b.iter().sum();
            db.cmp(&da).then_with(|| b.cmp(a))
        });
        let mut parts: Vec<String> = Vec::with_capacity(keys.len());
        for m in keys {
            let c = self.terms[m];
            let mut factors: Vec<String> = Vec::new();
            let deg: u32 = m.iter().sum();
            if c != 1 || deg == 0 {
                factors.push(c.to_string());
            }
            for (i, e) in m.iter().enumerate() {
                match e {
                    0 => {}
                    1 => factors.push(names[i].clone()),
                    _ => factors.push(format!("{}^{}", names[i], e)),
                }
            }
            parts.push(factors.join("*"));
        }
        parts.join("+")
    }
}

/// Expand `prod_{v in roots} (X - v)` as a dense univariate coefficient vector,
/// lowest degree first. The result is monic of degree `roots.len()`.
pub fn vanishing_poly(roots: &[u64], f: &Field) -> Vec<u64> {
    let mut coeffs = vec![1u64];
    for &v in roots {
        let mut next = vec![0u64; coeffs.len() + 1];
        for (i, &c) in coeffs.iter().enumerate() {
            next[i + 1] = f.add(next[i + 1], c);
            next[i] = f.sub(next[i], f.mul(c, v));
        }
        coeffs = next;
    }
    coeffs
}

pub fn eval_univariate(coeffs: &[u64], x: u64, f: &Field) -> u64 {
    let mut acc = 0u64;
    for &c in coeffs.iter().rev() {
        acc = f.add(f.mul(acc, x), c);
    }
    acc
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::SplitMix64;

    const P: u64 = 786433;

    #[test]
    fn ring_axioms() {
        let f = Field::new(P);
        let x = Poly::var(3, 0);
        let y = Poly::var(3, 1);
        let z = Poly::var(3, 2);
        let lhs = x.add(&y, &f).mul(&x.sub(&y, &f), &f);
        let rhs = x.pow(2, &f).sub(&y.pow(2, &f), &f);
        assert_eq!(lhs, rhs, "(x+y)(x-y) = x^2 - y^2");
        let d = x.add(&y, &f).add(&z, &f).pow(3, &f);
        assert_eq!(d.total_degree(), 3);
        // 10 monomials of degree 3 in 3 variables
        assert_eq!(d.n_terms(), 10);
    }

    #[test]
    fn eval_matches_construction() {
        let f = Field::new(P);
        let mut rng = SplitMix64::new(5);
        let p = Poly::var(2, 0)
            .pow(2, &f)
            .mul(&Poly::var(2, 1), &f)
            .add(&Poly::constant(2, 7), &f);
        for _ in 0..50 {
            let a = rng.below(P);
            let b = rng.below(P);
            let want = f.add(f.mul(f.mul(a, a), b), 7);
            assert_eq!(p.eval(&[a, b], &f), want);
        }
    }

    #[test]
    fn vanishing_poly_has_exactly_the_given_roots() {
        let f = Field::new(P);
        let roots = vec![3u64, 17, 2048, 786432, 99991];
        let cs = vanishing_poly(&roots, &f);
        assert_eq!(cs.len(), roots.len() + 1);
        assert_eq!(*cs.last().unwrap(), 1, "must be monic");
        for &r in &roots {
            assert_eq!(eval_univariate(&cs, r, &f), 0);
        }
        let mut rng = SplitMix64::new(11);
        for _ in 0..50 {
            let z = rng.below(P);
            if !roots.contains(&z) {
                assert_ne!(eval_univariate(&cs, z, &f), 0);
            }
        }
    }

    #[test]
    fn substitution_specialises_slots() {
        let f = Field::new(P);
        // abstract s(u0,u1) = u0^2 + u1
        let s = Poly::var(2, 0).pow(2, &f).add(&Poly::var(2, 1), &f);
        let out = s.substitute(&[Slot::Var(1), Slot::Const(5)], 3, &f);
        // becomes x1^2 + 5 in a 3-variable ring
        assert_eq!(out.eval(&[0, 4, 0], &f), f.add(16, 5));
        assert_eq!(out.degree_in(1), 2);
        assert_eq!(out.degree_in(0), 0);
    }

    #[test]
    fn msolve_rendering() {
        let f = Field::new(P);
        let names: Vec<String> = vec!["x1".into(), "x2".into()];
        let p = Poly::var(2, 0).pow(2, &f).mul(&Poly::var(2, 1), &f).add(&Poly::constant(2, 3), &f);
        assert_eq!(p.to_msolve(&names), "x1^2*x2+3");
        assert_eq!(Poly::zero(2).to_msolve(&names), "0");
    }
}
