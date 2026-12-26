//! Univariate polynomial ring F_p[x], Kozen-Landau polynomial functional
//! decomposition, and exact elliptic-curve Lattes rational maps L_k(x) = phi_k(x)/psi_k(x)^2.

use crate::arith::{mod_add, mod_inv, mod_mul, mod_neg, mod_sub};

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Poly {
    pub c: Vec<u64>,
}

impl Poly {
    pub fn zero() -> Self {
        Self { c: Vec::new() }
    }

    pub fn from_coeffs(mut c: Vec<u64>, p: u64) -> Self {
        for v in &mut c {
            *v %= p;
        }
        while c.last() == Some(&0) {
            c.pop();
        }
        Self { c }
    }

    pub fn constant(v: u64, p: u64) -> Self {
        Self::from_coeffs(vec![v % p], p)
    }

    pub fn x_poly() -> Self {
        Self { c: vec![0, 1] }
    }

    pub fn is_zero(&self) -> bool {
        self.c.is_empty()
    }

    pub fn deg(&self) -> Option<usize> {
        if self.c.is_empty() {
            None
        } else {
            Some(self.c.len() - 1)
        }
    }

    pub fn coeff(&self, i: usize) -> u64 {
        self.c.get(i).copied().unwrap_or(0)
    }

    pub fn eval(&self, x: u64, p: u64) -> u64 {
        let mut acc = 0u64;
        for &coeff in self.c.iter().rev() {
            acc = mod_add(mod_mul(acc, x, p), coeff, p);
        }
        acc
    }

    pub fn add(&self, rhs: &Self, p: u64) -> Self {
        let n = self.c.len().max(rhs.c.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            *slot = mod_add(self.coeff(i), rhs.coeff(i), p);
        }
        Self::from_coeffs(out, p)
    }

    pub fn sub(&self, rhs: &Self, p: u64) -> Self {
        let n = self.c.len().max(rhs.c.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            *slot = mod_sub(self.coeff(i), rhs.coeff(i), p);
        }
        Self::from_coeffs(out, p)
    }

    pub fn scale(&self, s: u64, p: u64) -> Self {
        let s = s % p;
        if s == 0 || self.is_zero() {
            return Self::zero();
        }
        let out = self.c.iter().map(|&v| mod_mul(v, s, p)).collect();
        Self::from_coeffs(out, p)
    }

    pub fn mul(&self, rhs: &Self, p: u64) -> Self {
        if self.is_zero() || rhs.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u64; self.c.len() + rhs.c.len() - 1];
        for (i, &a) in self.c.iter().enumerate() {
            if a == 0 {
                continue;
            }
            for (j, &b) in rhs.c.iter().enumerate() {
                if b == 0 {
                    continue;
                }
                out[i + j] = mod_add(out[i + j], mod_mul(a, b, p), p);
            }
        }
        Self::from_coeffs(out, p)
    }

    pub fn make_monic(&self, p: u64) -> Self {
        let Some(&lc) = self.c.last() else {
            return Self::zero();
        };
        let inv_lc = mod_inv(lc, p).expect("nonzero lc over prime field");
        self.scale(inv_lc, p)
    }

    pub fn div_rem(&self, divisor: &Self, p: u64) -> (Self, Self) {
        assert!(!divisor.is_zero(), "division by zero polynomial");
        let d_deg = divisor.c.len() - 1;
        let inv_lc = mod_inv(divisor.c[d_deg], p).expect("invertible lc");
        let mut rem = self.c.clone();
        if rem.len() < divisor.c.len() {
            return (Self::zero(), self.clone());
        }
        let mut q = vec![0u64; rem.len() - d_deg];
        while rem.len() >= divisor.c.len() {
            let r_deg = rem.len() - 1;
            let factor = mod_mul(rem[r_deg], inv_lc, p);
            let shift = r_deg - d_deg;
            q[shift] = factor;
            for (j, &dc) in divisor.c.iter().enumerate() {
                let prod = mod_mul(factor, dc, p);
                rem[shift + j] = mod_sub(rem[shift + j], prod, p);
            }
            while rem.last() == Some(&0) {
                rem.pop();
            }
        }
        (Self::from_coeffs(q, p), Self::from_coeffs(rem, p))
    }

    pub fn gcd(&self, other: &Self, p: u64) -> Self {
        let mut a = self.clone();
        let mut b = other.clone();
        while !b.is_zero() {
            let (_, r) = a.div_rem(&b, p);
            a = b;
            b = r;
        }
        a.make_monic(p)
    }

    pub fn deriv(&self, p: u64) -> Self {
        if self.c.len() <= 1 {
            return Self::zero();
        }
        let mut out = vec![0u64; self.c.len() - 1];
        for (i, slot) in out.iter_mut().enumerate() {
            *slot = mod_mul(self.c[i + 1], (i as u64 + 1) % p, p);
        }
        Self::from_coeffs(out, p)
    }

    pub fn compose(&self, inner: &Self, p: u64) -> Self {
        let mut acc = Self::zero();
        for &coeff in self.c.iter().rev() {
            acc = acc.mul(inner, p).add(&Self::constant(coeff, p), p);
        }
        acc
    }
}

/// Exact Dickson polynomial D_6(x, 1) = x^6 - 6 x^4 + 9 x^2 - 2 in F_p[x].
pub fn dickson_poly_d6(p: u64) -> Poly {
    Poly::from_coeffs(
        vec![mod_neg(2, p), 0, 9 % p, 0, mod_neg(6, p), 0, 1],
        p,
    )
}

/// Exact power polynomial x^6 in F_p[x].
pub fn power_poly_x6(p: u64) -> Poly {
    Poly::from_coeffs(vec![0, 0, 0, 0, 0, 0, 1], p)
}

/// Exact Kozen-Landau O(1) polynomial functional decomposition of a monic
/// degree-6 polynomial f(x) into g(h(x)) with deg(g) = 2 and deg(h) = 3, h(0) = 0.
/// Returns Some((g, h, field_ops)) if f decomposes, None otherwise.
pub fn kozen_landau_decompose_2_3(f: &Poly, p: u64) -> Option<(Poly, Poly, u64)> {
    if f.deg() != Some(6) || f.coeff(6) != 1 {
        return None;
    }
    let inv2 = mod_inv(2, p)?;
    let mut ops = 1u64;
    // Match top coefficients of h(x)^2 = (x^3 + a2*x^2 + a1*x)^2 against f(x):
    let a2 = mod_mul(f.coeff(5), inv2, p);
    ops += 1;
    let a2_sq = mod_mul(a2, a2, p);
    let a1 = mod_mul(mod_sub(f.coeff(4), a2_sq, p), inv2, p);
    ops += 3;

    let h = Poly::from_coeffs(vec![0, a1, a2, 1], p);
    // Compute residual r(x) = f(x) - h(x)^2 - c1*h(x) - c0 directly from low terms:
    let h_sq = h.mul(&h, p);
    let r = f.sub(&h_sq, p);
    if r.deg().is_some_and(|d| d > 3) {
        return None;
    }
    let c1 = r.coeff(3);
    let rem = r.sub(&h.scale(c1, p), p);
    ops += 4;
    if rem.deg().is_some_and(|d| d > 0) {
        return None;
    }
    let c0 = rem.coeff(0);
    let g = Poly::from_coeffs(vec![c0, c1, 1], p);
    ops += 1;
    if &g.compose(&h, p) == f {
        Some((g, h, ops))
    } else {
        None
    }
}

/// Exact univariate Lattes rational map L_k(x) = phi_k(x) / psi_k(x)^2 for k in {2, 3, 4, 5}
/// on E: y^2 = x^3 + a*x + b over F_p.
pub struct LattesMap {
    pub k: usize,
    pub phi: Poly,
    pub psi_sq: Poly,
}

impl LattesMap {
    pub fn eval_x(&self, x: u64, p: u64) -> Option<u64> {
        let den = self.psi_sq.eval(x, p);
        let inv_den = mod_inv(den, p)?;
        let num = self.phi.eval(x, p);
        Some(mod_mul(num, inv_den, p))
    }
}

pub fn build_lattes_maps_2_to_5(a: u64, b: u64, p: u64) -> [LattesMap; 4] {
    let f = Poly::from_coeffs(vec![b % p, a % p, 0, 1], p);
    let four_f = f.scale(4, p);
    let sixteen_f2 = four_f.mul(&four_f, p);
    let x = Poly::x_poly();

    let a2 = mod_mul(a, a, p);
    let a3 = mod_mul(a2, a, p);
    let b2 = mod_mul(b, b, p);
    let ab = mod_mul(a, b, p);

    let f1 = Poly::constant(1, p);
    let f2 = Poly::constant(1, p);
    let f3 = Poly::from_coeffs(
        vec![
            mod_neg(a2, p),
            mod_mul(12, b, p),
            mod_mul(6, a, p),
            0,
            3 % p,
        ],
        p,
    );
    let f4 = Poly::from_coeffs(
        vec![
            mod_neg(mod_add(mod_mul(2, a3, p), mod_mul(16, b2, p), p), p),
            mod_neg(mod_mul(8, ab, p), p),
            mod_neg(mod_mul(10, a2, p), p),
            mod_mul(40, b, p),
            mod_mul(10, a, p),
            0,
            2 % p,
        ],
        p,
    );
    let f3_sq = f3.mul(&f3, p);
    let f3_cube = f3_sq.mul(&f3, p);
    let f5 = sixteen_f2.mul(&f4, p).sub(&f3_cube, p);
    let f4_sq = f4.mul(&f4, p);
    let f6 = f3.mul(&f5.sub(&f4_sq, p), p);

    let psi2_sq = four_f.clone();
    let phi2 = x.mul(&psi2_sq, p).sub(&f1.mul(&f3, p), p);

    let psi3_sq = f3_sq;
    let phi3 = x.mul(&psi3_sq, p).sub(&four_f.mul(&f2, p).mul(&f4, p), p);

    let psi4_sq = four_f.mul(&f4_sq, p);
    let phi4 = x.mul(&psi4_sq, p).sub(&f3.mul(&f5, p), p);

    let psi5_sq = f5.mul(&f5, p);
    let phi5 = x.mul(&psi5_sq, p).sub(&four_f.mul(&f4, p).mul(&f6, p), p);

    [
        LattesMap {
            k: 2,
            phi: phi2,
            psi_sq: psi2_sq,
        },
        LattesMap {
            k: 3,
            phi: phi3,
            psi_sq: psi3_sq,
        },
        LattesMap {
            k: 4,
            phi: phi4,
            psi_sq: psi4_sq,
        },
        LattesMap {
            k: 5,
            phi: phi5,
            psi_sq: psi5_sq,
        },
    ]
}

/// Exact Lattes L_2 Bezout resultant check:
/// (3*x^2 + 4*a) * phi_2(x) + (-3*x^3 + 5*a*x + 27*b) * (x^3 + a*x + b) == 4*a^3 + 27*b^2 (mod p).
pub fn verify_lattes_l2_bezout(a: u64, b: u64, p: u64) -> bool {
    let f = Poly::from_coeffs(vec![b % p, a % p, 0, 1], p);
    let maps = build_lattes_maps_2_to_5(a, b, p);
    let phi2 = &maps[0].phi;
    let big_a = Poly::from_coeffs(vec![mod_mul(4, a, p), 0, 3 % p], p);
    let big_b = Poly::from_coeffs(
        vec![mod_mul(27, b, p), mod_mul(5, a, p), 0, mod_neg(3, p)],
        p,
    );
    let lhs = big_a.mul(phi2, p).add(&big_b.mul(&f, p), p);
    let a3 = mod_mul(mod_mul(a, a, p), a, p);
    let b2 = mod_mul(b, b, p);
    let disc_core = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
    disc_core != 0 && lhs == Poly::constant(disc_core, p)
}

/// Exact squarefree Bezout check for f(x) = x^3 + a*x + b and f'(x) = 3*x^2 + a:
/// (-18*a*x + 27*b)*f(x) + (6*a*x^2 - 9*b*x + 4*a^2)*f'(x) == 4*a^3 + 27*b^2 (mod p).
pub fn verify_cubic_squarefree_bezout(a: u64, b: u64, p: u64) -> bool {
    let f = Poly::from_coeffs(vec![b % p, a % p, 0, 1], p);
    let fp = f.deriv(p);
    let u = Poly::from_coeffs(vec![mod_mul(27, b, p), mod_neg(mod_mul(18, a, p), p)], p);
    let a2 = mod_mul(a, a, p);
    let v = Poly::from_coeffs(
        vec![
            mod_mul(4, a2, p),
            mod_neg(mod_mul(9, b, p), p),
            mod_mul(6, a, p),
        ],
        p,
    );
    let lhs = u.mul(&f, p).add(&v.mul(&fp, p), p);
    let a3 = mod_mul(a2, a, p);
    let b2 = mod_mul(b, b, p);
    let disc_core = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
    disc_core != 0 && lhs == Poly::constant(disc_core, p) && f.gcd(&fp, p) == Poly::constant(1, p)
}
