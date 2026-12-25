#![forbid(unsafe_code)]

//! Compact stack-monomial sparse multivariate polynomial ring over `F_p[x_0, ..., x_11]`
//! (`MAX_VARS = 12`) with exact `msolve 0.11.0` serializer and point evaluator.

use std::collections::BTreeMap;
use crate::fp::{add_mod, mul_mod, neg_mod, sub_mod};

pub const MAX_VARS: usize = 12;
pub type Monom = [u8; MAX_VARS];

#[derive(Clone, Debug)]
pub struct MPoly {
    pub p: u64,
    pub terms: BTreeMap<Monom, u64>,
}

impl MPoly {
    pub fn zero(p: u64) -> Self {
        Self { p, terms: BTreeMap::new() }
    }

    pub fn constant(c: u64, p: u64) -> Self {
        let mut terms = BTreeMap::new();
        let v = c % p;
        if v != 0 {
            terms.insert([0u8; MAX_VARS], v);
        }
        Self { p, terms }
    }

    pub fn var(idx: usize, p: u64) -> Self {
        assert!(idx < MAX_VARS);
        let mut m = [0u8; MAX_VARS];
        m[idx] = 1;
        let mut terms = BTreeMap::new();
        terms.insert(m, 1);
        Self { p, terms }
    }

    pub fn is_zero(&self) -> bool {
        self.terms.is_empty()
    }

    pub fn total_degree(&self) -> u32 {
        self.terms
            .keys()
            .map(|m| m.iter().map(|&e| e as u32).sum())
            .max()
            .unwrap_or(0)
    }

    pub fn add(&self, other: &Self) -> Self {
        assert_eq!(self.p, other.p);
        let mut terms = self.terms.clone();
        for (&m, &c) in &other.terms {
            let entry = terms.entry(m).or_insert(0);
            *entry = add_mod(*entry, c, self.p);
            if *entry == 0 {
                terms.remove(&m);
            }
        }
        Self { p: self.p, terms }
    }

    pub fn sub(&self, other: &Self) -> Self {
        assert_eq!(self.p, other.p);
        let mut terms = self.terms.clone();
        for (&m, &c) in &other.terms {
            let entry = terms.entry(m).or_insert(0);
            *entry = sub_mod(*entry, c, self.p);
            if *entry == 0 {
                terms.remove(&m);
            }
        }
        Self { p: self.p, terms }
    }

    pub fn neg(&self) -> Self {
        let mut terms = BTreeMap::new();
        for (&m, &c) in &self.terms {
            let nc = neg_mod(c, self.p);
            if nc != 0 {
                terms.insert(m, nc);
            }
        }
        Self { p: self.p, terms }
    }

    pub fn scale(&self, s: u64) -> Self {
        let s = s % self.p;
        if s == 0 {
            return Self::zero(self.p);
        }
        let mut terms = BTreeMap::new();
        for (&m, &c) in &self.terms {
            let sc = mul_mod(c, s, self.p);
            if sc != 0 {
                terms.insert(m, sc);
            }
        }
        Self { p: self.p, terms }
    }

    pub fn mul(&self, other: &Self) -> Self {
        assert_eq!(self.p, other.p);
        if self.is_zero() || other.is_zero() {
            return Self::zero(self.p);
        }
        let mut terms = BTreeMap::new();
        for (&m1, &c1) in &self.terms {
            for (&m2, &c2) in &other.terms {
                let mut m = [0u8; MAX_VARS];
                for k in 0..MAX_VARS {
                    m[k] = m1[k].checked_add(m2[k]).expect("exponent overflow u8");
                }
                let prod = mul_mod(c1, c2, self.p);
                if prod != 0 {
                    let e = terms.entry(m).or_insert(0);
                    *e = add_mod(*e, prod, self.p);
                    if *e == 0 {
                        terms.remove(&m);
                    }
                }
            }
        }
        Self { p: self.p, terms }
    }

    pub fn pow(&self, mut exp: u32) -> Self {
        let mut acc = Self::constant(1, self.p);
        let mut base = self.clone();
        while exp > 0 {
            if exp & 1 == 1 {
                acc = acc.mul(&base);
            }
            exp >>= 1;
            if exp > 0 {
                base = base.mul(&base);
            }
        }
        acc
    }

    pub fn eval(&self, vals: &[u64]) -> u64 {
        let p = self.p;
        let mut acc = 0u64;
        for (m, &c) in &self.terms {
            let mut term = c;
            for (i, &e) in m.iter().enumerate() {
                if e > 0 {
                    let v = vals[i] % p;
                    let mut pw = 1u64;
                    for _ in 0..e {
                        pw = mul_mod(pw, v, p);
                    }
                    term = mul_mod(term, pw, p);
                }
            }
            acc = add_mod(acc, term, p);
        }
        acc
    }

    pub fn to_msolve(&self, names: &[String]) -> String {
        if self.terms.is_empty() {
            return "0".to_string();
        }
        let mut parts = Vec::with_capacity(self.terms.len());
        for (m, &c) in self.terms.iter().rev() {
            let mut factors = Vec::new();
            for (i, &e) in m.iter().enumerate().take(names.len()) {
                if e == 1 {
                    factors.push(names[i].clone());
                } else if e > 1 {
                    factors.push(format!("{}^{}", names[i], e));
                }
            }
            if factors.is_empty() {
                parts.push(format!("{c}"));
            } else if c == 1 {
                parts.push(factors.join("*"));
            } else {
                parts.push(format!("{c}*{}", factors.join("*")));
            }
        }
        parts.join(" + ")
    }
}

#[derive(Clone, Debug)]
pub struct PolySystem {
    pub p: u64,
    pub names: Vec<String>,
    pub eqs: Vec<MPoly>,
}

impl PolySystem {
    pub fn new(p: u64) -> Self {
        Self { p, names: Vec::new(), eqs: Vec::new() }
    }

    pub fn add_var(&mut self, name: &str) -> MPoly {
        let idx = self.names.len();
        assert!(idx < MAX_VARS);
        self.names.push(name.to_string());
        MPoly::var(idx, self.p)
    }

    pub fn push(&mut self, eq: MPoly) {
        if !eq.is_zero() {
            self.eqs.push(eq);
        }
    }

    pub fn eval_all_zero(&self, witness: &[u64]) -> bool {
        assert_eq!(witness.len(), self.names.len());
        self.eqs.iter().all(|eq| eq.eval(witness) == 0)
    }

    pub fn msolve_input(&self) -> String {
        let polys: Vec<String> = self.eqs.iter().map(|e| e.to_msolve(&self.names)).collect();
        format!("{}\n{}\n{}\n", self.names.join(", "), self.p, polys.join(",\n"))
    }
}
