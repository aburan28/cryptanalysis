/// Univariate polynomial ring `F_p[X]` and deterministic Cantor-Zassenhaus factorizer.
use crate::fp::{FpOpCounter, SplitMix64, fp_add, fp_add_c, fp_inv, fp_mul, fp_mul_c, fp_sub};

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Poly {
    /// Coefficients `[c_0, c_1, ..., c_d]`, trimmed so the highest stored entry is non-zero.
    pub coeffs: Vec<u64>,
}

impl Poly {
    pub fn zero() -> Self {
        Self { coeffs: Vec::new() }
    }

    pub fn constant(c: u64, p: u64) -> Self {
        let c = c % p;
        if c == 0 {
            Self::zero()
        } else {
            Self { coeffs: vec![c] }
        }
    }

    pub fn x() -> Self {
        Self {
            coeffs: vec![0, 1],
        }
    }

    pub fn from_coeffs(mut coeffs: Vec<u64>, p: u64) -> Self {
        for c in &mut coeffs {
            *c %= p;
        }
        while coeffs.last() == Some(&0) {
            coeffs.pop();
        }
        Self { coeffs }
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

    pub fn leading_coeff(&self) -> u64 {
        *self.coeffs.last().unwrap_or(&0)
    }

    pub fn coeff(&self, i: usize) -> u64 {
        self.coeffs.get(i).copied().unwrap_or(0)
    }

    pub fn eval(&self, x: u64, p: u64) -> u64 {
        let mut acc = 0u64;
        for &c in self.coeffs.iter().rev() {
            acc = fp_add(fp_mul(acc, x, p), c, p);
        }
        acc
    }

    pub fn eval_c(&self, x: u64, p: u64, counter: &mut FpOpCounter) -> u64 {
        if self.coeffs.is_empty() {
            return 0;
        }
        let mut acc = *self.coeffs.last().expect("non-empty coeffs");
        for &c in self.coeffs[..self.coeffs.len() - 1].iter().rev() {
            acc = fp_mul_c(acc, x, p, counter);
            acc = fp_add_c(acc, c, p, counter);
        }
        acc
    }

    pub fn add(&self, rhs: &Self, p: u64) -> Self {
        let n = self.coeffs.len().max(rhs.coeffs.len());
        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            out.push(fp_add(self.coeff(i), rhs.coeff(i), p));
        }
        Self::from_coeffs(out, p)
    }

    pub fn sub(&self, rhs: &Self, p: u64) -> Self {
        let n = self.coeffs.len().max(rhs.coeffs.len());
        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            out.push(fp_sub(self.coeff(i), rhs.coeff(i), p));
        }
        Self::from_coeffs(out, p)
    }

    pub fn scale(&self, s: u64, p: u64) -> Self {
        let s = s % p;
        if s == 0 || self.is_zero() {
            return Self::zero();
        }
        let out = self.coeffs.iter().map(|&c| fp_mul(c, s, p)).collect();
        Self::from_coeffs(out, p)
    }

    pub fn mul(&self, rhs: &Self, p: u64) -> Self {
        if self.is_zero() || rhs.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u64; self.coeffs.len() + rhs.coeffs.len() - 1];
        for (i, &a) in self.coeffs.iter().enumerate() {
            if a == 0 {
                continue;
            }
            for (j, &b) in rhs.coeffs.iter().enumerate() {
                out[i + j] = fp_add(out[i + j], fp_mul(a, b, p), p);
            }
        }
        Self::from_coeffs(out, p)
    }

    pub fn deriv(&self, p: u64) -> Self {
        if self.coeffs.len() <= 1 {
            return Self::zero();
        }
        let mut out = Vec::with_capacity(self.coeffs.len() - 1);
        for (i, &c) in self.coeffs.iter().enumerate().skip(1) {
            out.push(fp_mul(i as u64 % p, c, p));
        }
        Self::from_coeffs(out, p)
    }

    pub fn make_monic(&self, p: u64) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        let inv_lc = fp_inv(self.leading_coeff(), p).expect("non-zero leading coeff");
        self.scale(inv_lc, p)
    }

    pub fn div_rem(&self, divisor: &Self, p: u64) -> (Self, Self) {
        assert!(!divisor.is_zero(), "polynomial division by zero");
        let d_deg = divisor.degree().expect("non-zero divisor");
        if self.is_zero() || self.degree().expect("non-zero") < d_deg {
            return (Self::zero(), self.clone());
        }
        let mut rem = self.coeffs.clone();
        let s_deg = rem.len() - 1;
        let mut quot = vec![0u64; s_deg - d_deg + 1];
        let inv_lc = fp_inv(divisor.leading_coeff(), p).expect("invertible lc");
        for k in (d_deg..=s_deg).rev() {
            let coeff = rem[k];
            if coeff == 0 {
                continue;
            }
            let q = fp_mul(coeff, inv_lc, p);
            let shift = k - d_deg;
            quot[shift] = q;
            for (j, &dc) in divisor.coeffs.iter().enumerate() {
                rem[shift + j] = fp_sub(rem[shift + j], fp_mul(q, dc, p), p);
            }
        }
        (Self::from_coeffs(quot, p), Self::from_coeffs(rem, p))
    }

    pub fn rem_mod(&self, modulus: &Self, p: u64) -> Self {
        self.div_rem(modulus, p).1
    }

    pub fn gcd(a: &Self, b: &Self, p: u64) -> Self {
        let mut x = a.clone();
        let mut y = b.clone();
        while !y.is_zero() {
            let r = x.rem_mod(&y, p);
            x = y;
            y = r;
        }
        x.make_monic(p)
    }

    pub fn pow_mod(&self, mut exp: u64, modulus: &Self, p: u64) -> Self {
        let mut base = self.rem_mod(modulus, p);
        let mut acc = Self::constant(1, p).rem_mod(modulus, p);
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = acc.mul(&base, p).rem_mod(modulus, p);
            }
            base = base.mul(&base, p).rem_mod(modulus, p);
            exp >>= 1;
        }
        acc
    }

    /// Computes `a^{p^d} mod modulus` by iterating `x -> x^p mod modulus` `d` times,
    /// followed by `(a^{p^d})^((p - 1)/2)`? Wait: `(p^d - 1)/2 = ((p - 1)/2) * (1 + p + ... + p^{d-1})`!
    /// That identity evaluates `r^((p^d - 1)/2) mod g` for arbitrary `d` WITHOUT `u64` exponent overflow!
    pub fn pow_half_pd_minus_1(&self, d: usize, modulus: &Self, p: u64) -> Self {
        assert!(d >= 1);
        // Step 1: r_half = self^((p - 1)/2) mod modulus
        let r_half = self.pow_mod((p - 1) / 2, modulus, p);
        // Step 2: product_{j=0}^{d-1} (r_half)^{p^j} mod modulus
        let mut acc = r_half.clone();
        let mut cur = r_half;
        for _ in 1..d {
            cur = cur.pow_mod(p, modulus, p);
            acc = acc.mul(&cur, p).rem_mod(modulus, p);
        }
        acc
    }
}

/// Complete monic factorization over `F_p[X]` (for `char(F_p) > deg(f)`), returning
/// `(irreducible_monic_factor, multiplicity)` sorted deterministically.
pub fn factor_monic(poly: &Poly, p: u64, rng: &mut SplitMix64) -> Vec<(Poly, usize)> {
    let f = poly.make_monic(p);
    let Some(deg_f) = f.degree() else {
        return Vec::new();
    };
    if deg_f == 0 {
        return Vec::new();
    }
    assert!((deg_f as u64) < p, "require char(F_p) > deg(f)");

    let mut raw_factors: Vec<Poly> = Vec::new();
    collect_irreducibles_with_mult(&f, p, rng, &mut raw_factors);
    raw_factors.sort();

    let mut grouped: Vec<(Poly, usize)> = Vec::new();
    for fac in raw_factors {
        if let Some(last) = grouped.last_mut()
            && last.0 == fac
        {
            last.1 += 1;
            continue;
        }
        grouped.push((fac, 1));
    }
    grouped
}

fn collect_irreducibles_with_mult(
    f: &Poly,
    p: u64,
    rng: &mut SplitMix64,
    out: &mut Vec<Poly>,
) {
    let Some(deg_f) = f.degree() else {
        return;
    };
    if deg_f == 0 {
        return;
    }
    if deg_f == 1 {
        out.push(f.make_monic(p));
        return;
    }
    let df = f.deriv(p);
    let g = Poly::gcd(f, &df, p);
    if g.degree().unwrap_or(0) > 0 {
        let (rad, rem) = f.div_rem(&g, p);
        assert!(rem.is_zero());
        factor_squarefree(&rad.make_monic(p), p, rng, out);
        collect_irreducibles_with_mult(&g, p, rng, out);
    } else {
        factor_squarefree(f, p, rng, out);
    }
}

fn factor_squarefree(f: &Poly, p: u64, rng: &mut SplitMix64, out: &mut Vec<Poly>) {
    let mut rem = f.make_monic(p);
    let x = Poly::x();
    let mut x_pow = x.rem_mod(&rem, p);
    let mut d = 1usize;
    while let Some(rem_deg) = rem.degree() {
        if rem_deg == 0 {
            break;
        }
        if rem_deg < 2 * d {
            out.push(rem);
            break;
        }
        x_pow = x_pow.pow_mod(p, &rem, p);
        let diff = x_pow.sub(&x, p);
        let g_d = Poly::gcd(&diff, &rem, p);
        if let Some(gd_deg) = g_d.degree()
            && gd_deg > 0
        {
            equal_degree_split(&g_d, d, p, rng, out);
            let (q, r) = rem.div_rem(&g_d, p);
            assert!(r.is_zero());
            rem = q.make_monic(p);
            if rem.degree().unwrap_or(0) > 0 {
                x_pow = x_pow.rem_mod(&rem, p);
            }
        }
        d += 1;
    }
}

fn equal_degree_split(g: &Poly, d: usize, p: u64, rng: &mut SplitMix64, out: &mut Vec<Poly>) {
    let deg_g = g.degree().expect("non-zero");
    if deg_g == 0 {
        return;
    }
    if deg_g == d {
        out.push(g.make_monic(p));
        return;
    }
    assert!(deg_g.is_multiple_of(d));
    let one = Poly::constant(1, p);
    loop {
        let mut coeffs = Vec::with_capacity(deg_g);
        for _ in 0..deg_g {
            coeffs.push(rng.range(0, p));
        }
        let rand_poly = Poly::from_coeffs(coeffs, p);
        if rand_poly.degree().unwrap_or(0) == 0 {
            continue;
        }
        let g1 = Poly::gcd(&rand_poly, g, p);
        if let Some(dg1) = g1.degree()
            && dg1 > 0
            && dg1 < deg_g
        {
            let (g2, r) = g.div_rem(&g1, p);
            assert!(r.is_zero());
            equal_degree_split(&g1, d, p, rng, out);
            equal_degree_split(&g2.make_monic(p), d, p, rng, out);
            return;
        }
        let pow = rand_poly.pow_half_pd_minus_1(d, g, p);
        let cand = pow.sub(&one, p);
        let h = Poly::gcd(&cand, g, p);
        if let Some(dh) = h.degree()
            && dh > 0
            && dh < deg_g
        {
            let (q, r) = g.div_rem(&h, p);
            assert!(r.is_zero());
            equal_degree_split(&h, d, p, rng, out);
            equal_degree_split(&q.make_monic(p), d, p, rng, out);
            return;
        }
    }
}
