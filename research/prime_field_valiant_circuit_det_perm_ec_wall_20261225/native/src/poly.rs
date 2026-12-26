//! Exact univariate polynomials over F_p, exact reduced division polynomials
//! psi_k(x), phi_k(x) verifying deg([k]P) = k^2, and exact Newton interpolation.

use crate::ec::Curve;
use crate::fp::{add_mod, inv_mod, mul_mod, sub_mod};

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PolyFp {
    pub coeffs: Vec<u64>,
    pub p: u64,
}

impl PolyFp {
    pub fn zero(p: u64) -> Self {
        Self { coeffs: Vec::new(), p }
    }

    pub fn constant(c: u64, p: u64) -> Self {
        let c = c % p;
        if c == 0 {
            Self::zero(p)
        } else {
            Self { coeffs: vec![c], p }
        }
    }

    pub fn from_coeffs(mut coeffs: Vec<u64>, p: u64) -> Self {
        for c in &mut coeffs {
            *c %= p;
        }
        while coeffs.last() == Some(&0) {
            coeffs.pop();
        }
        Self { coeffs, p }
    }

    pub fn is_zero(&self) -> bool {
        self.coeffs.is_empty()
    }

    pub fn degree(&self) -> Option<usize> {
        if self.coeffs.is_empty() {
            None
        } else {
            Some(self.coeffs.len() - 1)
        }
    }

    pub fn lead(&self) -> u64 {
        self.coeffs.last().copied().unwrap_or(0)
    }

    pub fn add(&self, other: &Self) -> Self {
        let p = self.p;
        let len = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; len];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = self.coeffs.get(i).copied().unwrap_or(0);
            let b = other.coeffs.get(i).copied().unwrap_or(0);
            *slot = add_mod(a, b, p);
        }
        Self::from_coeffs(out, p)
    }

    pub fn sub(&self, other: &Self) -> Self {
        let p = self.p;
        let len = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; len];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = self.coeffs.get(i).copied().unwrap_or(0);
            let b = other.coeffs.get(i).copied().unwrap_or(0);
            *slot = sub_mod(a, b, p);
        }
        Self::from_coeffs(out, p)
    }

    pub fn scale(&self, s: u64) -> Self {
        let p = self.p;
        let s = s % p;
        if s == 0 || self.is_zero() {
            return Self::zero(p);
        }
        let out = self.coeffs.iter().map(|&c| mul_mod(c, s, p)).collect();
        Self::from_coeffs(out, p)
    }

    pub fn mul(&self, other: &Self) -> Self {
        let p = self.p;
        if self.is_zero() || other.is_zero() {
            return Self::zero(p);
        }
        let mut out = vec![0u64; self.coeffs.len() + other.coeffs.len() - 1];
        for (i, &a) in self.coeffs.iter().enumerate() {
            if a == 0 {
                continue;
            }
            for (j, &b) in other.coeffs.iter().enumerate() {
                if b == 0 {
                    continue;
                }
                let prod = mul_mod(a, b, p);
                out[i + j] = add_mod(out[i + j], prod, p);
            }
        }
        Self::from_coeffs(out, p)
    }

    pub fn square(&self) -> Self {
        self.mul(self)
    }

    pub fn cube(&self) -> Self {
        self.square().mul(self)
    }

    pub fn eval(&self, x: u64) -> u64 {
        let p = self.p;
        let mut acc = 0u64;
        for &c in self.coeffs.iter().rev() {
            acc = add_mod(mul_mod(acc, x, p), c, p);
        }
        acc
    }

    pub fn make_monic(&self) -> Self {
        if self.is_zero() {
            return self.clone();
        }
        let inv_l = inv_mod(self.lead(), self.p).expect("nonzero lead");
        self.scale(inv_l)
    }

    pub fn div_rem(&self, divisor: &Self) -> (Self, Self) {
        assert!(!divisor.is_zero());
        let p = self.p;
        let mut rem = self.clone();
        let d_deg = divisor.degree().unwrap();
        let inv_ld = inv_mod(divisor.lead(), p).expect("nonzero lead");
        if rem.degree().is_none() || rem.degree().unwrap() < d_deg {
            return (Self::zero(p), rem);
        }
        let mut quot = vec![0u64; rem.degree().unwrap() - d_deg + 1];
        while let Some(r_deg) = rem.degree() {
            if r_deg < d_deg {
                break;
            }
            let shift = r_deg - d_deg;
            let factor = mul_mod(rem.lead(), inv_ld, p);
            quot[shift] = factor;
            for (i, &dc) in divisor.coeffs.iter().enumerate() {
                let sub_val = mul_mod(factor, dc, p);
                rem.coeffs[shift + i] = sub_mod(rem.coeffs[shift + i], sub_val, p);
            }
            while rem.coeffs.last() == Some(&0) {
                rem.coeffs.pop();
            }
        }
        (Self::from_coeffs(quot, p), rem)
    }

    pub fn gcd(&self, other: &Self) -> Self {
        let mut a = self.clone();
        let mut b = other.clone();
        while !b.is_zero() {
            let (_, r) = a.div_rem(&b);
            a = b;
            b = r;
        }
        a.make_monic()
    }
}

/// Compute exact (phi_k(x), den_k(x)) where x([k]P) = phi_k(x) / den_k(x)
/// and den_k(x) = psi_k(x)^2 for k = 1..=max_k over F_p[x].
pub fn division_poly_rational_maps(curve: &Curve, max_k: usize) -> Vec<(usize, PolyFp, PolyFp)> {
    let p = curve.p;
    let a = curve.a;
    let b = curve.b;

    let poly_x = PolyFp::from_coeffs(vec![0, 1], p);
    let f_poly = PolyFp::from_coeffs(vec![b, a, 0, 1], p); // x^3 + a*x + b
    let four_f = f_poly.scale(4);
    let sixteen_f2 = four_f.square();

    let need = (max_k + 2).max(5);
    let mut tpsi: Vec<PolyFp> = vec![PolyFp::zero(p); need + 1];
    tpsi[0] = PolyFp::zero(p);
    tpsi[1] = PolyFp::constant(1, p);
    tpsi[2] = PolyFp::constant(1, p);

    // psi_3 = 3 x^4 + 6 a x^2 + 12 b x - a^2
    let a2 = mul_mod(a, a, p);
    let neg_a2 = sub_mod(0, a2, p);
    tpsi[3] = PolyFp::from_coeffs(
        vec![neg_a2, mul_mod(12, b, p), mul_mod(6, a, p), 0, 3],
        p,
    );

    // tilde_psi_4 = 2*(x^6 + 5 a x^4 + 20 b x^3 - 5 a^2 x^2 - 4 a b x - 8 b^2 - a^3)
    let a3 = mul_mod(a2, a, p);
    let b2 = mul_mod(b, b, p);
    let ab = mul_mod(a, b, p);
    let c0 = sub_mod(0, add_mod(mul_mod(8, b2, p), a3, p), p);
    let c1 = sub_mod(0, mul_mod(4, ab, p), p);
    let c2 = sub_mod(0, mul_mod(5, a2, p), p);
    let c3 = mul_mod(20, b, p);
    let c4 = mul_mod(5, a, p);
    tpsi[4] = PolyFp::from_coeffs(vec![c0, c1, c2, c3, c4, 0, 1], p).scale(2);

    for n in 5..=need {
        if n % 2 == 1 {
            let m = n / 2;
            let lhs = tpsi[m + 2].mul(&tpsi[m].cube());
            let rhs = tpsi[m - 1].mul(&tpsi[m + 1].cube());
            if m % 2 == 0 {
                tpsi[n] = sixteen_f2.mul(&lhs).sub(&rhs);
            } else {
                tpsi[n] = lhs.sub(&sixteen_f2.mul(&rhs));
            }
        } else {
            let m = n / 2;
            let term1 = tpsi[m + 2].mul(&tpsi[m - 1].square());
            let term2 = tpsi[m - 2].mul(&tpsi[m + 1].square());
            tpsi[n] = tpsi[m].mul(&term1.sub(&term2));
        }
    }

    let mut out = Vec::with_capacity(max_k);
    for k in 1..=max_k {
        let tpsi_k_sq = tpsi[k].square();
        let (phi_k, den_k) = if k % 2 == 1 {
            // k odd: den = tpsi_k^2, phi = x*tpsi_k^2 - 4*f*tpsi_{k+1}*tpsi_{k-1}
            let den = tpsi_k_sq;
            let prod = four_f.mul(&tpsi[k + 1]).mul(&tpsi[k - 1]);
            let phi = poly_x.mul(&den).sub(&prod);
            (phi, den)
        } else {
            // k even: den = 4*f*tpsi_k^2, phi = x*den - tpsi_{k+1}*tpsi_{k-1}
            let den = four_f.mul(&tpsi_k_sq);
            let prod = tpsi[k + 1].mul(&tpsi[k - 1]);
            let phi = poly_x.mul(&den).sub(&prod);
            (phi, den)
        };
        out.push((k, phi_k, den_k));
    }
    out
}

/// Exact Newton divided-difference interpolation over F_p for m distinct points (xs[i], ys[i]).
pub fn interpolate_fp(xs: &[u64], ys: &[u64], p: u64) -> PolyFp {
    let m = xs.len();
    assert_eq!(m, ys.len());
    if m == 0 {
        return PolyFp::zero(p);
    }
    let mut dd = ys.to_vec();
    for j in 1..m {
        for i in (j..m).rev() {
            let num = sub_mod(dd[i], dd[i - 1], p);
            let den = sub_mod(xs[i], xs[i - j], p);
            let inv_d = inv_mod(den, p).expect("distinct x coordinates required");
            dd[i] = mul_mod(num, inv_d, p);
        }
    }
    // Expand Newton form using Horner-like accumulation in O(m^2)
    let mut poly = PolyFp::constant(dd[m - 1], p);
    for i in (0..(m - 1)).rev() {
        let neg_xi = sub_mod(0, xs[i], p);
        let lin = PolyFp::from_coeffs(vec![neg_xi, 1], p);
        poly = poly.mul(&lin).add(&PolyFp::constant(dd[i], p));
    }
    poly
}
