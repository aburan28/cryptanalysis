#![forbid(unsafe_code)]

use crate::arith::{
    add_mod, inv_mod, inv_mod_c, mul_mod, mul_mod_c, neg_mod, sub_mod, OpCounter, SplitMix64,
};

/// Univariate polynomial over F_p (`coeffs[i]` is the coefficient of `x^i`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Poly {
    pub coeffs: Vec<u64>,
    pub p: u64,
}

impl Poly {
    pub fn zero(p: u64) -> Self {
        Self {
            coeffs: Vec::new(),
            p,
        }
    }

    pub fn constant(c: u64, p: u64) -> Self {
        let c = c % p;
        if c == 0 {
            Self::zero(p)
        } else {
            Self {
                coeffs: vec![c],
                p,
            }
        }
    }

    pub fn x_var(p: u64) -> Self {
        Self {
            coeffs: vec![0, 1 % p],
            p,
        }
    }

    pub fn new(mut coeffs: Vec<u64>, p: u64) -> Self {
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

    pub fn deg(&self) -> Option<usize> {
        if self.coeffs.is_empty() {
            None
        } else {
            Some(self.coeffs.len() - 1)
        }
    }

    pub fn deg_or_zero(&self) -> usize {
        self.deg().unwrap_or(0)
    }

    pub fn lead(&self) -> u64 {
        *self.coeffs.last().unwrap_or(&0)
    }

    pub fn coeff(&self, i: usize) -> u64 {
        self.coeffs.get(i).copied().unwrap_or(0)
    }

    pub fn eval(&self, x: u64) -> u64 {
        let mut acc = 0u64;
        for &c in self.coeffs.iter().rev() {
            acc = add_mod(mul_mod(acc, x, self.p), c, self.p);
        }
        acc
    }

    pub fn eval_c(&self, x: u64, ops: &mut OpCounter) -> u64 {
        let mut acc = 0u64;
        for &c in self.coeffs.iter().rev() {
            acc = add_mod(mul_mod_c(acc, x, self.p, ops), c, self.p);
        }
        acc
    }

    pub fn monic(&self) -> Self {
        if self.is_zero() {
            return self.clone();
        }
        let inv = inv_mod(self.lead(), self.p).expect("lead nonzero");
        self.scale(inv)
    }

    pub fn scale(&self, s: u64) -> Self {
        let s = s % self.p;
        if s == 0 || self.is_zero() {
            return Self::zero(self.p);
        }
        let coeffs = self.coeffs.iter().map(|&c| mul_mod(c, s, self.p)).collect();
        Self::new(coeffs, self.p)
    }

    pub fn add(&self, other: &Self) -> Self {
        assert_eq!(self.p, other.p);
        let n = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            *slot = add_mod(self.coeff(i), other.coeff(i), self.p);
        }
        Self::new(out, self.p)
    }

    pub fn sub(&self, other: &Self) -> Self {
        assert_eq!(self.p, other.p);
        let n = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            *slot = sub_mod(self.coeff(i), other.coeff(i), self.p);
        }
        Self::new(out, self.p)
    }

    pub fn mul(&self, other: &Self, ops: &mut OpCounter) -> Self {
        assert_eq!(self.p, other.p);
        if self.is_zero() || other.is_zero() {
            return Self::zero(self.p);
        }
        let mut out = vec![0u64; self.coeffs.len() + other.coeffs.len() - 1];
        for (i, &a) in self.coeffs.iter().enumerate() {
            if a == 0 {
                continue;
            }
            for (j, &b) in other.coeffs.iter().enumerate() {
                if b != 0 {
                    let prod = mul_mod_c(a, b, self.p, ops);
                    out[i + j] = add_mod(out[i + j], prod, self.p);
                }
            }
        }
        Self::new(out, self.p)
    }

    pub fn div_rem(&self, divisor: &Self, ops: &mut OpCounter) -> (Self, Self) {
        assert_eq!(self.p, divisor.p);
        assert!(!divisor.is_zero(), "division by zero polynomial");
        let p = self.p;
        if self.is_zero() || self.coeffs.len() < divisor.coeffs.len() {
            return (Self::zero(p), self.clone());
        }
        let d_deg = divisor.coeffs.len() - 1;
        let inv_lead = inv_mod_c(divisor.lead(), p, ops).expect("divisor lead nonzero");
        let mut rem = self.coeffs.clone();
        let mut quot = vec![0u64; rem.len() - d_deg];
        for i in (d_deg..rem.len()).rev() {
            let coeff = rem[i];
            if coeff == 0 {
                continue;
            }
            let q = mul_mod_c(coeff, inv_lead, p, ops);
            quot[i - d_deg] = q;
            for j in 0..=d_deg {
                let prod = mul_mod_c(q, divisor.coeffs[j], p, ops);
                rem[i - d_deg + j] = sub_mod(rem[i - d_deg + j], prod, p);
            }
        }
        (Self::new(quot, p), Self::new(rem, p))
    }

    pub fn rem(&self, divisor: &Self, ops: &mut OpCounter) -> Self {
        self.div_rem(divisor, ops).1
    }

    pub fn gcd(a: &Self, b: &Self, ops: &mut OpCounter) -> Self {
        assert_eq!(a.p, b.p);
        let mut x = a.clone();
        let mut y = b.clone();
        while !y.is_zero() {
            let r = x.rem(&y, ops);
            x = y;
            y = r;
        }
        x.monic()
    }

    /// Compute `base^exp mod modulus` in F_p[x].
    pub fn pow_mod_poly(base: &Self, mut exp: u64, modulus: &Self, ops: &mut OpCounter) -> Self {
        let p = base.p;
        let mut res = Self::constant(1, p).rem(modulus, ops);
        let mut b = base.rem(modulus, ops);
        while exp > 0 {
            if exp & 1 == 1 {
                res = res.mul(&b, ops).rem(modulus, ops);
            }
            b = b.mul(&b, ops).rem(modulus, ops);
            exp >>= 1;
        }
        res
    }

    /// Build monic defining polynomial `Phi_B(x) = prod_{r in roots} (x - r)`.
    pub fn from_roots(roots: &[u64], p: u64, ops: &mut OpCounter) -> Self {
        let mut poly = Self::constant(1, p);
        for &r in roots {
            let lin = Self::new(vec![neg_mod(r % p, p), 1], p);
            poly = poly.mul(&lin, ops);
        }
        poly
    }

    /// Exact Newton divided-difference interpolation through distinct `(xs[i], ys[i])` over F_p.
    pub fn interpolate(xs: &[u64], ys: &[u64], p: u64, ops: &mut OpCounter) -> Self {
        assert_eq!(xs.len(), ys.len());
        let n = xs.len();
        if n == 0 {
            return Self::zero(p);
        }
        let mut dd = ys.iter().map(|&y| y % p).collect::<Vec<_>>();
        for j in 1..n {
            for i in (j..n).rev() {
                let num = sub_mod(dd[i], dd[i - 1], p);
                let den = sub_mod(xs[i] % p, xs[i - j] % p, p);
                let inv = inv_mod_c(den, p, ops).expect("distinct interpolation nodes");
                dd[i] = mul_mod_c(num, inv, p, ops);
            }
        }
        // Convert Newton form to standard monomial basis via Horner-like expansion.
        let mut poly = Self::constant(dd[n - 1], p);
        for i in (0..(n - 1)).rev() {
            let lin = Self::new(vec![neg_mod(xs[i] % p, p), 1], p);
            poly = poly.mul(&lin, ops).add(&Self::constant(dd[i], p));
        }
        poly
    }

    /// Extract all distinct roots in F_p via `gcd(f, x^p - x)` and Cantor-Zassenhaus splitting.
    pub fn find_roots_fp(&self, rng: &mut SplitMix64, ops: &mut OpCounter) -> Vec<u64> {
        let p = self.p;
        if self.is_zero() {
            return Vec::new();
        }
        let f = self.monic();
        if f.deg_or_zero() == 0 {
            return Vec::new();
        }
        // Compute x^p - x mod f
        let x_poly = Self::x_var(p);
        let xp = Self::pow_mod_poly(&x_poly, p, &f, ops);
        let xp_minus_x = xp.sub(&x_poly).rem(&f, ops);
        let split_f = Self::gcd(&f, &xp_minus_x, ops);
        let mut roots = Vec::new();
        let mut stack = vec![split_f];
        while let Some(cur) = stack.pop() {
            let d = cur.deg_or_zero();
            if d == 0 {
                continue;
            }
            if d == 1 {
                roots.push(neg_mod(cur.coeff(0), p));
                continue;
            }
            if cur.eval(0) == 0 {
                roots.push(0);
                let (q, _) = cur.div_rem(&x_poly, ops);
                stack.push(q.monic());
                continue;
            }
            // Cantor-Zassenhaus split: gcd(cur, (x + a)^((p-1)/2) - 1)
            let half = (p - 1) / 2;
            loop {
                let a = rng.gen_range(p);
                let shift = Self::new(vec![a, 1], p);
                let pow = Self::pow_mod_poly(&shift, half, &cur, ops);
                let minus_one = pow.sub(&Self::constant(1, p));
                let g = Self::gcd(&cur, &minus_one, ops);
                let gd = g.deg_or_zero();
                if gd > 0 && gd < d {
                    let (q, _) = cur.div_rem(&g, ops);
                    stack.push(g.monic());
                    stack.push(q.monic());
                    break;
                }
            }
        }
        roots.sort_unstable();
        roots.dedup();
        roots
    }

    /// True if `self` and `other` agree up to a nonzero scalar in F_p (both zero counts as true).
    pub fn proportional_eq(&self, other: &Self) -> bool {
        if self.p != other.p {
            return false;
        }
        if self.is_zero() && other.is_zero() {
            return true;
        }
        if self.is_zero() || other.is_zero() {
            return false;
        }
        self.monic() == other.monic()
    }
}

/// Bivariate polynomial in F_p[x, y], represented as a polynomial in `y` with coefficients in F_p[x].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BiPoly {
    /// `y_coeffs[j]` is the polynomial in `x` multiplying `y^j`.
    pub y_coeffs: Vec<Poly>,
    pub p: u64,
}

impl BiPoly {
    pub fn new(mut y_coeffs: Vec<Poly>, p: u64) -> Self {
        while y_coeffs.last().is_some_and(Poly::is_zero) {
            y_coeffs.pop();
        }
        Self { y_coeffs, p }
    }

    pub fn from_grid(grid: &[Vec<u64>], p: u64) -> Self {
        // grid[iy][ix] = coeff of x^ix * y^iy
        let y_coeffs = grid.iter().map(|row| Poly::new(row.clone(), p)).collect();
        Self::new(y_coeffs, p)
    }

    pub fn deg_y(&self) -> usize {
        if self.y_coeffs.is_empty() {
            0
        } else {
            self.y_coeffs.len() - 1
        }
    }

    pub fn deg_x(&self) -> usize {
        self.y_coeffs
            .iter()
            .filter_map(Poly::deg)
            .max()
            .unwrap_or(0)
    }

    /// Evaluate at `x = a`, yielding a univariate polynomial in `y`.
    pub fn eval_x(&self, a: u64, ops: &mut OpCounter) -> Poly {
        let coeffs: Vec<u64> = self
            .y_coeffs
            .iter()
            .map(|px| px.eval_c(a, ops))
            .collect();
        Poly::new(coeffs, self.p)
    }

    /// Evaluate at `(x, y) = (a, b)`.
    pub fn eval_xy(&self, a: u64, b: u64) -> u64 {
        let mut dummy = OpCounter::default();
        self.eval_x(a, &mut dummy).eval(b)
    }
}
