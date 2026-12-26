#![forbid(unsafe_code)]

use std::collections::BTreeMap;

#[inline]
pub fn mod_norm(x: i128, p: u64) -> u64 {
    let m = i128::from(p);
    let r = x % m;
    if r < 0 {
        (r + m) as u64
    } else {
        r as u64
    }
}

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = u128::from(a) + u128::from(b);
    (s % u128::from(p)) as u64
}

#[inline]
pub fn mod_sub(a: u64, b: u64, p: u64) -> u64 {
    let a = a % p;
    let b = b % p;
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn mod_neg(a: u64, p: u64) -> u64 {
    let a = a % p;
    if a == 0 {
        0
    } else {
        p - a
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, p: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mod_mul(acc, base, p);
        }
        base = mod_mul(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn mod_inv(a: u64, p: u64) -> u64 {
    let a = a % p;
    assert!(a != 0, "mod_inv(0) mod {p}");
    mod_pow(a, p - 2, p)
}

/// Tonelli–Shanks square root modulo an odd prime `p`.
pub fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if mod_pow(n, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while mod_pow(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(n, q, p);
    let mut r = mod_pow(n, q.div_ceil(2), p);
    for _ in 0..64 {
        if t == 1 {
            return Some(r);
        }
        let mut i = 1u32;
        let mut tmp = mod_mul(t, t, p);
        while tmp != 1 && i < m {
            tmp = mod_mul(tmp, tmp, p);
            i += 1;
        }
        let b = mod_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mod_mul(b, b, p);
        t = mod_mul(t, c, p);
        r = mod_mul(r, b, p);
    }
    None
}

/// Sparse multivariate polynomial over `F_p` in `nvars` variables.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct MultiPoly {
    pub nvars: usize,
    pub p: u64,
    pub terms: BTreeMap<Vec<u16>, u64>,
}

impl MultiPoly {
    pub fn zero(nvars: usize, p: u64) -> Self {
        Self {
            nvars,
            p,
            terms: BTreeMap::new(),
        }
    }

    pub fn constant(nvars: usize, c: u64, p: u64) -> Self {
        let mut mp = Self::zero(nvars, p);
        let c = c % p;
        if c != 0 {
            mp.terms.insert(vec![0u16; nvars], c);
        }
        mp
    }

    pub fn var(nvars: usize, idx: usize, p: u64) -> Self {
        let mut mp = Self::zero(nvars, p);
        let mut exp = vec![0u16; nvars];
        exp[idx] = 1;
        mp.terms.insert(exp, 1);
        mp
    }

    pub fn add_term(&mut self, exp: Vec<u16>, coeff: u64) {
        let c = coeff % self.p;
        if c == 0 {
            return;
        }
        let entry = self.terms.entry(exp).or_insert(0);
        *entry = mod_add(*entry, c, self.p);
        if *entry == 0 {
            self.terms.retain(|_, v| *v != 0);
        }
    }

    pub fn add(&self, other: &Self) -> Self {
        assert_eq!(self.nvars, other.nvars);
        assert_eq!(self.p, other.p);
        let mut out = self.clone();
        for (exp, &c) in &other.terms {
            let entry = out.terms.entry(exp.clone()).or_insert(0);
            *entry = mod_add(*entry, c, self.p);
        }
        out.terms.retain(|_, v| *v != 0);
        out
    }

    pub fn sub(&self, other: &Self) -> Self {
        assert_eq!(self.nvars, other.nvars);
        assert_eq!(self.p, other.p);
        let mut out = self.clone();
        for (exp, &c) in &other.terms {
            let entry = out.terms.entry(exp.clone()).or_insert(0);
            *entry = mod_sub(*entry, c, self.p);
        }
        out.terms.retain(|_, v| *v != 0);
        out
    }

    pub fn scale(&self, s: u64) -> Self {
        let s = s % self.p;
        if s == 0 {
            return Self::zero(self.nvars, self.p);
        }
        let mut out = Self::zero(self.nvars, self.p);
        for (exp, &c) in &self.terms {
            let nc = mod_mul(c, s, self.p);
            if nc != 0 {
                out.terms.insert(exp.clone(), nc);
            }
        }
        out
    }

    pub fn mul(&self, other: &Self) -> Self {
        assert_eq!(self.nvars, other.nvars);
        assert_eq!(self.p, other.p);
        let mut out = Self::zero(self.nvars, self.p);
        for (e1, &c1) in &self.terms {
            for (e2, &c2) in &other.terms {
                let mut e = vec![0u16; self.nvars];
                for i in 0..self.nvars {
                    e[i] = e1[i] + e2[i];
                }
                let prod = mod_mul(c1, c2, self.p);
                let entry = out.terms.entry(e).or_insert(0);
                *entry = mod_add(*entry, prod, self.p);
            }
        }
        out.terms.retain(|_, v| *v != 0);
        out
    }

    pub fn sq(&self) -> Self {
        self.mul(self)
    }

    pub fn format_msolve(&self, var_names: &[&str]) -> String {
        assert_eq!(var_names.len(), self.nvars);
        if self.terms.is_empty() {
            return "0".to_string();
        }
        let mut parts = Vec::with_capacity(self.terms.len());
        for (exp, &c) in &self.terms {
            let mut factors = Vec::new();
            factors.push(c.to_string());
            for (v, &e) in var_names.iter().zip(exp.iter()) {
                if e == 1 {
                    factors.push((*v).to_string());
                } else if e > 1 {
                    factors.push(format!("{v}^{e}"));
                }
            }
            parts.push(factors.join("*"));
        }
        parts.join(" + ")
    }

    pub fn eval(&self, vals: &[u64]) -> u64 {
        assert_eq!(vals.len(), self.nvars);
        let mut acc = 0u64;
        for (exp, &c) in &self.terms {
            let mut term = c;
            for (&v, &e) in vals.iter().zip(exp.iter()) {
                if e == 1 {
                    term = mod_mul(term, v, self.p);
                } else if e > 1 {
                    term = mod_mul(term, mod_pow(v, u64::from(e), self.p), self.p);
                }
            }
            acc = mod_add(acc, term, self.p);
        }
        acc
    }

    pub fn is_constant_one(&self) -> bool {
        if self.terms.len() != 1 {
            return false;
        }
        if let Some((exp, &c)) = self.terms.iter().next() {
            c != 0 && exp.iter().all(|&e| e == 0)
        } else {
            false
        }
    }
}

/// Exact vanishing univariate polynomial `prod_{r in roots} (var - r)` embedded in `nvars`.
pub fn vanishing_poly(nvars: usize, var_idx: usize, roots: &[u64], p: u64) -> MultiPoly {
    let mut coeffs = vec![1u64];
    for &r in roots {
        let mut next = vec![0u64; coeffs.len() + 1];
        for (i, &c) in coeffs.iter().enumerate() {
            next[i + 1] = mod_add(next[i + 1], c, p);
            next[i] = mod_sub(next[i], mod_mul(c, r % p, p), p);
        }
        coeffs = next;
    }
    let mut mp = MultiPoly::zero(nvars, p);
    for (deg, &c) in coeffs.iter().enumerate() {
        if c != 0 {
            let mut exp = vec![0u16; nvars];
            exp[var_idx] = deg as u16;
            mp.terms.insert(exp, c);
        }
    }
    mp
}

/// Exact Semaev `S_3(u, v, w)` for `y^2 = x^3 + A x + B` over `F_p`.
pub fn semaev_s3(u: &MultiPoly, v: &MultiPoly, w: &MultiPoly, a: u64, b: u64) -> MultiPoly {
    let nvars = u.nvars;
    let p = u.p;
    let c_a = MultiPoly::constant(nvars, a, p);
    let c_2b = MultiPoly::constant(nvars, mod_mul(2, b, p), p);
    let diff = u.sub(v);
    let sum = u.add(v);
    let prod = u.mul(v);

    let t1 = diff.sq().mul(&w.sq());
    let inner = sum.mul(&prod.add(&c_a)).add(&c_2b);
    let t2 = inner.mul(w).scale(mod_neg(2, p));
    let t3 = prod.sub(&c_a).sq();
    let t4 = sum.scale(mod_neg(mod_mul(4, b, p), p));
    t1.add(&t2).add(&t3).add(&t4)
}

/// Exact Semaev `S_4(x1, x2, x3, xq)` in 3 variables `(x1, x2, x3)` via quadratic resultant
/// `Res_t(S_3(x1, x2, t), S_3(x3, xq, t))`.
pub fn semaev_s4_fixed_q(a: u64, b: u64, xq: u64, p: u64) -> MultiPoly {
    let x1 = MultiPoly::var(3, 0, p);
    let x2 = MultiPoly::var(3, 1, p);
    let x3 = MultiPoly::var(3, 2, p);
    let c_xq = MultiPoly::constant(3, xq, p);
    let c_a = MultiPoly::constant(3, a, p);
    let c_2b = MultiPoly::constant(3, mod_mul(2, b, p), p);

    let quad = |u: &MultiPoly, v: &MultiPoly| -> (MultiPoly, MultiPoly, MultiPoly) {
        let diff = u.sub(v);
        let sum = u.add(v);
        let prod = u.mul(v);
        let c2 = diff.sq();
        let c1 = sum
            .mul(&prod.add(&c_a))
            .add(&c_2b)
            .scale(mod_neg(2, p));
        let c0 = prod
            .sub(&c_a)
            .sq()
            .add(&sum.scale(mod_neg(mod_mul(4, b, p), p)));
        (c2, c1, c0)
    };

    let (a2, a1, a0) = quad(&x1, &x2);
    let (b2, b1, b0) = quad(&x3, &c_xq);

    let m0 = a2.mul(&b0).sub(&a0.mul(&b2));
    let m1 = a2.mul(&b1).sub(&a1.mul(&b2));
    let m2 = a1.mul(&b0).sub(&a0.mul(&b1));
    m0.sq().sub(&m1.mul(&m2))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sqrt_and_inv_roundtrip() {
        for &p in &[103u64, 307, 1009, 4099] {
            for x in 1..20u64 {
                let ix = mod_inv(x, p);
                assert_eq!(mod_mul(x, ix, p), 1);
                let sq = mod_mul(x, x, p);
                let r = mod_sqrt(sq, p).expect("square must have root");
                assert_eq!(mod_mul(r, r, p), sq);
            }
        }
    }

    #[test]
    fn vanishing_poly_roots() {
        let p = 307u64;
        let roots = [5u64, 19, 102, 299];
        let poly = vanishing_poly(3, 1, &roots, p);
        for &r in &roots {
            assert_eq!(poly.eval(&[12, r, 44]), 0);
        }
        assert_ne!(poly.eval(&[12, 7, 44]), 0);
    }
}
