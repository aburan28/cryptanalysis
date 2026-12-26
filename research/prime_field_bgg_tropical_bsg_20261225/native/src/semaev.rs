//! Exact multivariate polynomial arithmetic over F_p and exact construction of
//! Semaev summation polynomials S_3, S_4 (raw and elementary-symmetric) and
//! symmetric factor-base remainder equations.

use crate::fp::{mod_add, mod_mul, mod_neg, mod_pow, mod_sub, Curve};
use std::collections::BTreeMap;

/// Sparse multivariate polynomial over F_p with fixed variable count `nvars`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct MPoly {
    pub nvars: usize,
    pub p: u64,
    pub terms: BTreeMap<Vec<u8>, u64>,
}

impl MPoly {
    pub fn zero(nvars: usize, p: u64) -> Self {
        Self {
            nvars,
            p,
            terms: BTreeMap::new(),
        }
    }

    pub fn constant(nvars: usize, p: u64, c: u64) -> Self {
        let mut poly = Self::zero(nvars, p);
        let c = c % p;
        if c != 0 {
            poly.terms.insert(vec![0u8; nvars], c);
        }
        poly
    }

    pub fn var(nvars: usize, p: u64, idx: usize) -> Self {
        let mut poly = Self::zero(nvars, p);
        let mut e = vec![0u8; nvars];
        e[idx] = 1;
        poly.terms.insert(e, 1);
        poly
    }

    pub fn add_term(&mut self, exp: Vec<u8>, coeff: u64) {
        debug_assert_eq!(exp.len(), self.nvars);
        let c = coeff % self.p;
        if c == 0 {
            return;
        }
        let entry = self.terms.entry(exp).or_insert(0);
        *entry = mod_add(*entry, c, self.p);
        if *entry == 0 {
            // cleanup zero entry
            let zero_keys: Vec<Vec<u8>> = self
                .terms
                .iter()
                .filter(|(_, &v)| v == 0)
                .map(|(k, _)| k.clone())
                .collect();
            for k in zero_keys {
                self.terms.remove(&k);
            }
        }
    }

    pub fn add(&self, other: &Self) -> Self {
        debug_assert_eq!(self.nvars, other.nvars);
        debug_assert_eq!(self.p, other.p);
        let mut out = self.clone();
        for (k, &v) in &other.terms {
            let e = out.terms.entry(k.clone()).or_insert(0);
            *e = mod_add(*e, v, self.p);
            if *e == 0 {
                out.terms.remove(k);
            }
        }
        out
    }

    pub fn sub(&self, other: &Self) -> Self {
        debug_assert_eq!(self.nvars, other.nvars);
        debug_assert_eq!(self.p, other.p);
        let mut out = self.clone();
        for (k, &v) in &other.terms {
            let e = out.terms.entry(k.clone()).or_insert(0);
            *e = mod_sub(*e, v, self.p);
            if *e == 0 {
                out.terms.remove(k);
            }
        }
        out
    }

    pub fn scale(&self, c: u64) -> Self {
        let c = c % self.p;
        if c == 0 {
            return Self::zero(self.nvars, self.p);
        }
        let mut out = Self::zero(self.nvars, self.p);
        for (k, &v) in &self.terms {
            let nv = mod_mul(v, c, self.p);
            if nv != 0 {
                out.terms.insert(k.clone(), nv);
            }
        }
        out
    }

    pub fn mul(&self, other: &Self) -> Self {
        debug_assert_eq!(self.nvars, other.nvars);
        debug_assert_eq!(self.p, other.p);
        let mut out = Self::zero(self.nvars, self.p);
        for (k1, &v1) in &self.terms {
            for (k2, &v2) in &other.terms {
                let mut k = vec![0u8; self.nvars];
                for i in 0..self.nvars {
                    k[i] = k1[i] + k2[i];
                }
                let prod = mod_mul(v1, v2, self.p);
                let e = out.terms.entry(k).or_insert(0);
                *e = mod_add(*e, prod, self.p);
            }
        }
        out.terms.retain(|_, v| *v != 0);
        out
    }

    pub fn pow(&self, exp: u32) -> Self {
        let mut res = Self::constant(self.nvars, self.p, 1);
        let mut base = self.clone();
        let mut e = exp;
        while e > 0 {
            if e & 1 == 1 {
                res = res.mul(&base);
            }
            base = base.mul(&base);
            e >>= 1;
        }
        res
    }

    pub fn total_degree(&self) -> usize {
        self.terms
            .keys()
            .map(|k| k.iter().map(|&d| usize::from(d)).sum())
            .max()
            .unwrap_or(0)
    }

    pub fn support(&self) -> Vec<Vec<i64>> {
        self.terms
            .keys()
            .map(|k| k.iter().map(|&d| i64::from(d)).collect())
            .collect()
    }

    pub fn eval(&self, vals: &[u64]) -> u64 {
        debug_assert_eq!(vals.len(), self.nvars);
        let mut acc = 0u64;
        for (exp, &c) in &self.terms {
            let mut term = c;
            for (i, &e) in exp.iter().enumerate() {
                if e > 0 {
                    term = mod_mul(term, mod_pow(vals[i], u64::from(e), self.p), self.p);
                }
            }
            acc = mod_add(acc, term, self.p);
        }
        acc
    }

    /// Homogenize by prepending variable x_0 at index 0 to reach total degree `target_deg`.
    pub fn homogenize(&self, target_deg: usize) -> Self {
        let mut out = Self::zero(self.nvars + 1, self.p);
        for (k, &v) in &self.terms {
            let d: usize = k.iter().map(|&x| usize::from(x)).sum();
            assert!(d <= target_deg);
            let mut hk = Vec::with_capacity(self.nvars + 1);
            hk.push((target_deg - d) as u8);
            hk.extend_from_slice(k);
            out.terms.insert(hk, v);
        }
        out
    }

    /// Specialize the last variable `nvars - 1` to constant `val`, returning a `(nvars - 1)`-var poly.
    pub fn specialize_last(&self, val: u64) -> Self {
        let new_n = self.nvars - 1;
        let mut out = Self::zero(new_n, self.p);
        for (k, &v) in &self.terms {
            let e_last = k[new_n];
            let c = mod_mul(v, mod_pow(val, u64::from(e_last), self.p), self.p);
            if c != 0 {
                let key = k[..new_n].to_vec();
                let entry = out.terms.entry(key).or_insert(0);
                *entry = mod_add(*entry, c, self.p);
            }
        }
        out.terms.retain(|_, v| *v != 0);
        out
    }

    /// Format as an expanded polynomial accepted by `msolve 0.11.0`.
    pub fn to_msolve_string(&self, var_names: &[&str]) -> String {
        debug_assert_eq!(var_names.len(), self.nvars);
        if self.terms.is_empty() {
            return "0".to_string();
        }
        let mut parts = Vec::with_capacity(self.terms.len());
        for (exp, &c) in &self.terms {
            let mut factors = Vec::new();
            let is_const = exp.iter().all(|&e| e == 0);
            if c != 1 || is_const {
                factors.push(c.to_string());
            }
            for (i, &e) in exp.iter().enumerate() {
                if e == 1 {
                    factors.push(var_names[i].to_string());
                } else if e > 1 {
                    factors.push(format!("{}^{}", var_names[i], e));
                }
            }
            parts.push(factors.join("*"));
        }
        parts.join(" + ")
    }
}

/// Exact affine 3rd Semaev summation polynomial S_3(x_1, x_2, x_3) for y^2 = x^3 + a*x + b.
pub fn semaev_s3_raw(curve: Curve) -> MPoly {
    let p = curve.p;
    let x1 = MPoly::var(3, p, 0);
    let x2 = MPoly::var(3, p, 1);
    let x3 = MPoly::var(3, p, 2);
    let a = MPoly::constant(3, p, curve.a);
    let b = MPoly::constant(3, p, curve.b);

    let x1_m_x2 = x1.sub(&x2);
    let x1_p_x2 = x1.add(&x2);
    let x1x2 = x1.mul(&x2);

    let t1 = x1_m_x2.mul(&x1_m_x2).mul(&x3.mul(&x3));
    let t2 = x1_p_x2
        .mul(&x1x2.add(&a))
        .add(&b.scale(2))
        .scale(mod_neg(2, p))
        .mul(&x3);
    let t3 = x1x2.sub(&a).pow(2).sub(&x1_p_x2.mul(&b).scale(4));
    t1.add(&t2).add(&t3)
}

/// Exact elementary-symmetric S_3(e_1, e_2, e_3) = e_2^2 - 4*e_1*e_3 - 2*a*e_2 - 4*b*e_1 + a^2.
pub fn semaev_s3_sym(curve: Curve) -> MPoly {
    let p = curve.p;
    let e1 = MPoly::var(3, p, 0);
    let e2 = MPoly::var(3, p, 1);
    let e3 = MPoly::var(3, p, 2);
    let a2 = MPoly::constant(3, p, mod_mul(curve.a, curve.a, p));
    e2.pow(2)
        .sub(&e1.mul(&e3).scale(4))
        .sub(&e2.scale(mod_mul(2, curve.a, p)))
        .sub(&e1.scale(mod_mul(4, curve.b, p)))
        .add(&a2)
}

fn s3_quad_coeffs_4var(curve: Curve, u: &MPoly, v: &MPoly) -> (MPoly, MPoly, MPoly) {
    let p = curve.p;
    let a = MPoly::constant(4, p, curve.a);
    let b = MPoly::constant(4, p, curve.b);
    let umv = u.sub(v);
    let upv = u.add(v);
    let uv = u.mul(v);
    let cap_a = umv.pow(2);
    let cap_b = upv.mul(&uv.add(&a)).add(&b.scale(2)).scale(mod_neg(2, p));
    let cap_c = uv.sub(&a).pow(2).sub(&upv.mul(&b).scale(4));
    (cap_a, cap_b, cap_c)
}

/// Exact affine 4th Semaev summation polynomial S_4(x_1, x_2, x_3, x_4) = Res_z(S_3(x_1,x_2,z), S_3(x_3,x_4,z)).
pub fn semaev_s4_raw(curve: Curve) -> MPoly {
    let p = curve.p;
    let x1 = MPoly::var(4, p, 0);
    let x2 = MPoly::var(4, p, 1);
    let x3 = MPoly::var(4, p, 2);
    let x4 = MPoly::var(4, p, 3);
    let (a1, b1, c1) = s3_quad_coeffs_4var(curve, &x1, &x2);
    let (a2, b2, c2) = s3_quad_coeffs_4var(curve, &x3, &x4);
    let t1 = a1.mul(&c2).sub(&a2.mul(&c1));
    let t2 = a1.mul(&b2).sub(&a2.mul(&b1));
    let t3 = b1.mul(&c2).sub(&b2.mul(&c1));
    t1.pow(2).sub(&t2.mul(&t3))
}

/// Exact elementary-symmetric S_4^sym(e_1, e_2, e_3, e_4) by greedy lex reduction of S_4_raw.
pub fn semaev_s4_sym(curve: Curve) -> MPoly {
    let p = curve.p;
    let s4 = semaev_s4_raw(curve);
    let x = [
        MPoly::var(4, p, 0),
        MPoly::var(4, p, 1),
        MPoly::var(4, p, 2),
        MPoly::var(4, p, 3),
    ];
    let e1 = x[0].add(&x[1]).add(&x[2]).add(&x[3]);
    let e2 = x[0]
        .mul(&x[1])
        .add(&x[0].mul(&x[2]))
        .add(&x[0].mul(&x[3]))
        .add(&x[1].mul(&x[2]))
        .add(&x[1].mul(&x[3]))
        .add(&x[2].mul(&x[3]));
    let e3 = x[0]
        .mul(&x[1])
        .mul(&x[2])
        .add(&x[0].mul(&x[1]).mul(&x[3]))
        .add(&x[0].mul(&x[2]).mul(&x[3]))
        .add(&x[1].mul(&x[2]).mul(&x[3]));
    let e4 = x[0].mul(&x[1]).mul(&x[2]).mul(&x[3]);

    let mut e_pows: Vec<Vec<MPoly>> = Vec::with_capacity(4);
    for ei in [&e1, &e2, &e3, &e4] {
        let mut pw = Vec::with_capacity(5);
        for d in 0..=4 {
            pw.push(ei.pow(d));
        }
        e_pows.push(pw);
    }

    let mut rem = s4;
    let mut sym = MPoly::zero(4, p);
    while let Some((lm, &c)) = rem.terms.iter().next_back() {
        let d1 = lm[0];
        let d2 = lm[1];
        let d3 = lm[2];
        let d4 = lm[3];
        assert!(d1 >= d2 && d2 >= d3 && d3 >= d4, "S_4 must be symmetric");
        let a1 = (d1 - d2) as usize;
        let a2 = (d2 - d3) as usize;
        let a3 = (d3 - d4) as usize;
        let a4 = d4 as usize;
        sym.add_term(vec![a1 as u8, a2 as u8, a3 as u8, a4 as u8], c);
        let term = e_pows[0][a1]
            .mul(&e_pows[1][a2])
            .mul(&e_pows[2][a3])
            .mul(&e_pows[3][a4])
            .scale(c);
        rem = rem.sub(&term);
    }
    sym
}

/// Build univariate factor-base vanishing polynomial f_B(x_var) = prod_{r in roots} (x_var - r)
/// embedded in an `nvars`-variable polynomial ring.
pub fn fb_vanishing_poly(nvars: usize, var_idx: usize, roots: &[u64], p: u64) -> MPoly {
    let x = MPoly::var(nvars, p, var_idx);
    let mut poly = MPoly::constant(nvars, p, 1);
    for &r in roots {
        let lin = x.sub(&MPoly::constant(nvars, p, r));
        poly = poly.mul(&lin);
    }
    poly
}

/// Compute symmetric factor-base remainder polynomials `(c0, c1, c2)` in `(e_1, e_2, e_3)`
/// such that `f_B(t) = c2(e)*t^2 + c1(e)*t + c0(e) (mod t^3 - e_1*t^2 + e_2*t - e_3)`.
/// A triple `(x_1, x_2, x_3)` has all three roots in `B` iff `c0 = c1 = c2 = 0`.
pub fn fb_symmetric_remainders_3(roots: &[u64], p: u64) -> (MPoly, MPoly, MPoly) {
    // First compute univariate coefficients of f_B(t) = sum_{d=0}^k f_d t^d
    let mut f = vec![1u64];
    for &r in roots {
        let mut nf = vec![0u64; f.len() + 1];
        for (i, &c) in f.iter().enumerate() {
            nf[i] = mod_sub(nf[i], mod_mul(c, r, p), p);
            nf[i + 1] = mod_add(nf[i + 1], c, p);
        }
        f = nf;
    }
    // Precompute t^d mod (t^3 - e1*t^2 + e2*t - e3) as [r0, r1, r2] in MPoly(3 vars)
    let e1 = MPoly::var(3, p, 0);
    let e2 = MPoly::var(3, p, 1);
    let e3 = MPoly::var(3, p, 2);
    let mut cur = [
        MPoly::constant(3, p, 1),
        MPoly::zero(3, p),
        MPoly::zero(3, p),
    ];
    let mut c0 = MPoly::zero(3, p);
    let mut c1 = MPoly::zero(3, p);
    let mut c2 = MPoly::zero(3, p);
    for &fd in &f {
        if fd != 0 {
            c0 = c0.add(&cur[0].scale(fd));
            c1 = c1.add(&cur[1].scale(fd));
            c2 = c2.add(&cur[2].scale(fd));
        }
        // Multiply by t and reduce t^3 -> e1*t^2 - e2*t + e3
        let top = cur[2].clone();
        let next0 = top.mul(&e3);
        let next1 = cur[0].sub(&top.mul(&e2));
        let next2 = cur[1].add(&top.mul(&e1));
        cur = [next0, next1, next2];
    }
    (c0, c1, c2)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_s3_s4_supports_and_eval() {
        let p = 1009;
        let gen_c = Curve::new(p, 7, 11).unwrap();
        let j0_c = Curve::new(p, 0, 11).unwrap();
        let j1728_c = Curve::new(p, 7, 0).unwrap();

        assert_eq!(semaev_s3_raw(gen_c).terms.len(), 13);
        assert_eq!(semaev_s3_raw(j0_c).terms.len(), 9);
        assert_eq!(semaev_s3_raw(j1728_c).terms.len(), 10);
        assert_eq!(semaev_s3_sym(gen_c).terms.len(), 5);
        assert_eq!(semaev_s3_sym(j0_c).terms.len(), 3);
        assert_eq!(semaev_s3_sym(j1728_c).terms.len(), 4);

        let s4_gen = semaev_s4_raw(gen_c);
        assert_eq!(s4_gen.terms.len(), 439);
        assert_eq!(s4_gen.total_degree(), 12);
        let s4_sym = semaev_s4_sym(gen_c);
        assert_eq!(s4_sym.terms.len(), 43);
        assert_eq!(s4_sym.total_degree(), 4);
        assert_eq!(semaev_s4_sym(j0_c).terms.len(), 18);
        assert_eq!(semaev_s4_sym(j1728_c).terms.len(), 20);

        // Verify S_3(x(P1), x(P2), x(P1+P2)) == 0 and symmetric identity
        let valid: Vec<crate::fp::Point> = (1..p)
            .filter_map(|x| gen_c.lift_x_canonical(x))
            .take(3)
            .collect();
        let p1 = valid[0];
        let p2 = valid[1];
        let p3 = gen_c.add(p1, p2);
        if let (crate::fp::Point::Affine(x1, _), crate::fp::Point::Affine(x2, _), crate::fp::Point::Affine(x3, _)) = (p1, p2, p3) {
            assert_eq!(semaev_s3_raw(gen_c).eval(&[x1, x2, x3]), 0);
            let e1 = mod_add(mod_add(x1, x2, p), x3, p);
            let e2 = mod_add(mod_add(mod_mul(x1, x2, p), mod_mul(x1, x3, p), p), mod_mul(x2, x3, p), p);
            let e3 = mod_mul(mod_mul(x1, x2, p), x3, p);
            assert_eq!(semaev_s3_sym(gen_c).eval(&[e1, e2, e3]), 0);
        }
    }
}
