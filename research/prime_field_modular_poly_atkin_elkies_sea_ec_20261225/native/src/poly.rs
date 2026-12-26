//! Exact dense F_p[X] polynomial arithmetic, GCD, X^p mod f,
//! Cantor-Zassenhaus root-finding over F_p, and exact irreducible quadratic
//! factor extraction over F_p.

use crate::field::{
    fp_add, fp_inv, fp_inv_c, fp_mul, fp_mul_c, fp_neg, fp_sub, OpCounter, SplitMix64,
};

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Poly {
    /// Coefficients in ascending degree: coeffs[i] is coeff of X^i.
    /// Invariant: no trailing zeros (zero polynomial is empty vec).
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
        let mut s = Self {
            coeffs: vec![c % p],
            p,
        };
        s.trim();
        s
    }

    pub fn x(p: u64) -> Self {
        Self {
            coeffs: vec![0, 1 % p],
            p,
        }
    }

    pub fn from_coeffs(mut coeffs: Vec<u64>, p: u64) -> Self {
        for c in &mut coeffs {
            *c %= p;
        }
        let mut s = Self { coeffs, p };
        s.trim();
        s
    }

    pub fn trim(&mut self) {
        while matches!(self.coeffs.last(), Some(&0)) {
            self.coeffs.pop();
        }
    }

    pub fn is_zero(&self) -> bool {
        self.coeffs.is_empty()
    }

    pub fn deg(&self) -> usize {
        if self.coeffs.is_empty() {
            0
        } else {
            self.coeffs.len() - 1
        }
    }

    pub fn lead(&self) -> u64 {
        *self.coeffs.last().unwrap_or(&0)
    }

    pub fn eval(&self, x: u64) -> u64 {
        let mut acc = 0u64;
        for &c in self.coeffs.iter().rev() {
            acc = fp_add(fp_mul(acc, x, self.p), c, self.p);
        }
        acc
    }

    pub fn deriv(&self) -> Self {
        if self.coeffs.len() <= 1 {
            return Self::zero(self.p);
        }
        let mut out = Vec::with_capacity(self.coeffs.len() - 1);
        for (i, &c) in self.coeffs.iter().enumerate().skip(1) {
            out.push(fp_mul(c, (i as u64) % self.p, self.p));
        }
        Self::from_coeffs(out, self.p)
    }

    pub fn scale(&self, s: u64) -> Self {
        let s = s % self.p;
        if s == 0 || self.is_zero() {
            return Self::zero(self.p);
        }
        let coeffs = self.coeffs.iter().map(|&c| fp_mul(c, s, self.p)).collect();
        Self::from_coeffs(coeffs, self.p)
    }

    pub fn make_monic(&self, counter: Option<&mut OpCounter>) -> Self {
        if self.is_zero() {
            return self.clone();
        }
        let lc = self.lead();
        if lc == 1 {
            return self.clone();
        }
        let inv = match counter {
            Some(c) => fp_inv_c(lc, self.p, c).expect("nonzero lead"),
            None => fp_inv(lc, self.p).expect("nonzero lead"),
        };
        let coeffs = self
            .coeffs
            .iter()
            .map(|&v| fp_mul(v, inv, self.p))
            .collect();
        Self::from_coeffs(coeffs, self.p)
    }

    pub fn add(&self, other: &Self) -> Self {
        let n = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = *self.coeffs.get(i).unwrap_or(&0);
            let b = *other.coeffs.get(i).unwrap_or(&0);
            *slot = fp_add(a, b, self.p);
        }
        Self::from_coeffs(out, self.p)
    }

    pub fn sub(&self, other: &Self) -> Self {
        let n = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = *self.coeffs.get(i).unwrap_or(&0);
            let b = *other.coeffs.get(i).unwrap_or(&0);
            *slot = fp_sub(a, b, self.p);
        }
        Self::from_coeffs(out, self.p)
    }

    pub fn mul_c(&self, other: &Self, mut counter: Option<&mut OpCounter>) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero(self.p);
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
                let prod = match counter.as_deref_mut() {
                    Some(c) => fp_mul_c(a, b, self.p, c),
                    None => fp_mul(a, b, self.p),
                };
                out[i + j] = fp_add(out[i + j], prod, self.p);
            }
        }
        Self::from_coeffs(out, self.p)
    }

    pub fn mul(&self, other: &Self) -> Self {
        self.mul_c(other, None)
    }

    pub fn div_rem_c(&self, rhs: &Self, mut counter: Option<&mut OpCounter>) -> (Self, Self) {
        assert!(!rhs.is_zero(), "poly division by zero");
        if self.is_zero() || self.coeffs.len() < rhs.coeffs.len() {
            return (Self::zero(self.p), self.clone());
        }
        let inv_lc = match counter.as_deref_mut() {
            Some(c) => fp_inv_c(rhs.lead(), self.p, c).expect("nonzero lead"),
            None => fp_inv(rhs.lead(), self.p).expect("nonzero lead"),
        };
        let mut rem = self.coeffs.clone();
        let d_rhs = rhs.deg();
        let mut quot = vec![0u64; self.deg() - d_rhs + 1];
        for i in (d_rhs..rem.len()).rev() {
            let coef = rem[i];
            if coef == 0 {
                continue;
            }
            let q = match counter.as_deref_mut() {
                Some(c) => fp_mul_c(coef, inv_lc, self.p, c),
                None => fp_mul(coef, inv_lc, self.p),
            };
            quot[i - d_rhs] = q;
            for j in 0..=d_rhs {
                let prod = match counter.as_deref_mut() {
                    Some(c) => fp_mul_c(q, rhs.coeffs[j], self.p, c),
                    None => fp_mul(q, rhs.coeffs[j], self.p),
                };
                rem[i - d_rhs + j] = fp_sub(rem[i - d_rhs + j], prod, self.p);
            }
        }
        (
            Self::from_coeffs(quot, self.p),
            Self::from_coeffs(rem, self.p),
        )
    }

    pub fn rem_c(&self, rhs: &Self, counter: Option<&mut OpCounter>) -> Self {
        self.div_rem_c(rhs, counter).1
    }

    pub fn gcd_c(&self, other: &Self, mut counter: Option<&mut OpCounter>) -> Self {
        let mut a = self.clone();
        let mut b = other.clone();
        while !b.is_zero() {
            let r = a.rem_c(&b, counter.as_deref_mut());
            a = b;
            b = r;
        }
        a.make_monic(counter)
    }

    pub fn pow_mod_u128_c(
        &self,
        mut exp: u128,
        modulus: &Self,
        mut counter: Option<&mut OpCounter>,
    ) -> Self {
        let mut res = Self::constant(1, self.p);
        let mut base = self.rem_c(modulus, counter.as_deref_mut());
        while exp > 0 {
            if (exp & 1) == 1 {
                let prod = res.mul_c(&base, counter.as_deref_mut());
                res = prod.rem_c(modulus, counter.as_deref_mut());
            }
            exp >>= 1;
            if exp > 0 {
                let sq = base.mul_c(&base, counter.as_deref_mut());
                base = sq.rem_c(modulus, counter.as_deref_mut());
            }
        }
        res
    }

    /// Modular inverse of self modulo modulus (returns None if gcd != 1).
    pub fn inv_mod(&self, modulus: &Self) -> Option<Self> {
        let mut t = Self::zero(self.p);
        let mut new_t = Self::constant(1, self.p);
        let mut r = modulus.clone();
        let mut new_r = self.rem_c(modulus, None);
        while !new_r.is_zero() {
            let (q, rem) = r.div_rem_c(&new_r, None);
            let next_t = t.sub(&q.mul(&new_t));
            t = new_t;
            new_t = next_t;
            r = new_r;
            new_r = rem;
        }
        if r.is_zero() || r.deg() != 0 {
            return None;
        }
        let inv_lc = fp_inv(r.lead(), self.p)?;
        Some(t.scale(inv_lc).rem_c(modulus, None))
    }
}

/// Distinct roots of f(X) in F_p via gcd(f, X^p - X) + Cantor-Zassenhaus.
pub fn find_roots_fp(f: &Poly, rng: &mut SplitMix64, mut counter: Option<&mut OpCounter>) -> Vec<u64> {
    if f.is_zero() || f.deg() == 0 {
        return Vec::new();
    }
    let p = f.p;
    let f_monic = f.make_monic(counter.as_deref_mut());
    let x = Poly::x(p);
    let xp = x.pow_mod_u128_c(p as u128, &f_monic, counter.as_deref_mut());
    let xp_minus_x = xp.sub(&x);
    let split = f_monic.gcd_c(&xp_minus_x, counter.as_deref_mut());
    if split.is_zero() || split.deg() == 0 {
        return Vec::new();
    }
    let mut roots = Vec::new();
    let mut stack = vec![split];
    let exp = ((p - 1) / 2) as u128;
    while let Some(g) = stack.pop() {
        if g.deg() == 1 {
            let root = fp_neg(g.coeffs[0], p);
            roots.push(root);
            continue;
        }
        if g.deg() == 0 {
            continue;
        }
        loop {
            let a = rng.gen_range(p);
            let lin = Poly::from_coeffs(vec![a, 1], p);
            let u = g.gcd_c(&lin, counter.as_deref_mut());
            if u.deg() >= 1 && u.deg() < g.deg() {
                let (q, _) = g.div_rem_c(&u, counter.as_deref_mut());
                stack.push(u);
                stack.push(q);
                break;
            }
            let pw = lin.pow_mod_u128_c(exp, &g, counter.as_deref_mut());
            let pw_m1 = pw.sub(&Poly::constant(1, p));
            let d = g.gcd_c(&pw_m1, counter.as_deref_mut());
            if d.deg() >= 1 && d.deg() < g.deg() {
                let (q, _) = g.div_rem_c(&d, counter.as_deref_mut());
                stack.push(d);
                stack.push(q);
                break;
            }
        }
    }
    roots.sort_unstable();
    roots.dedup();
    roots
}

/// Extract all distinct monic irreducible quadratic factors of f(X) over F_p.
pub fn find_irred_quadratics_fp(
    f: &Poly,
    rng: &mut SplitMix64,
    mut counter: Option<&mut OpCounter>,
) -> Vec<Poly> {
    if f.is_zero() || f.deg() < 2 {
        return Vec::new();
    }
    let p = f.p;
    // Square-free part of f (since deg <= 12 < p for all our primes p >= 2^11)
    let df = f.deriv();
    let sqfree = if df.is_zero() {
        f.make_monic(counter.as_deref_mut())
    } else {
        let g = f.gcd_c(&df, counter.as_deref_mut());
        f.div_rem_c(&g, counter.as_deref_mut())
            .0
            .make_monic(counter.as_deref_mut())
    };
    let x = Poly::x(p);
    let xp = x.pow_mod_u128_c(p as u128, &sqfree, counter.as_deref_mut());
    let lin_part = sqfree.gcd_c(&xp.sub(&x), counter.as_deref_mut());
    let rem = sqfree
        .div_rem_c(&lin_part, counter.as_deref_mut())
        .0
        .make_monic(counter.as_deref_mut());
    if rem.deg() < 2 {
        return Vec::new();
    }
    let xp2 = x.pow_mod_u128_c((p as u128) * (p as u128), &rem, counter.as_deref_mut());
    let quad_prod = rem.gcd_c(&xp2.sub(&x), counter.as_deref_mut());
    if quad_prod.deg() < 2 {
        return Vec::new();
    }
    let exp2 = ((p as u128) * (p as u128) - 1) / 2;
    let mut out = Vec::new();
    let mut stack = vec![quad_prod];
    while let Some(g) = stack.pop() {
        if g.deg() == 2 {
            out.push(g.make_monic(counter.as_deref_mut()));
            continue;
        }
        if g.deg() < 2 {
            continue;
        }
        loop {
            let mut rnd_coeffs = Vec::with_capacity(g.deg());
            for _ in 0..g.deg() {
                rnd_coeffs.push(rng.gen_range(p));
            }
            let h = Poly::from_coeffs(rnd_coeffs, p);
            if h.deg() < 1 {
                continue;
            }
            let u = g.gcd_c(&h, counter.as_deref_mut());
            if u.deg() >= 2 && u.deg() < g.deg() {
                let (q, _) = g.div_rem_c(&u, counter.as_deref_mut());
                stack.push(u);
                stack.push(q);
                break;
            }
            let pw = h.pow_mod_u128_c(exp2, &g, counter.as_deref_mut());
            let d = g.gcd_c(&pw.sub(&Poly::constant(1, p)), counter.as_deref_mut());
            if d.deg() >= 2 && d.deg() < g.deg() {
                let (q, _) = g.div_rem_c(&d, counter.as_deref_mut());
                stack.push(d);
                stack.push(q);
                break;
            }
        }
    }
    out.sort_by(|a, b| a.coeffs.cmp(&b.coeffs));
    out
}
