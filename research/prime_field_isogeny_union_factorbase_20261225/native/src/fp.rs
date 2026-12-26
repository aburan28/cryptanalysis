#![forbid(unsafe_code)]

use crate::rng::SplitMix64;

/// Charged F_p operation counters.
#[derive(Clone, Copy, Debug, Default)]
pub struct FieldCost {
    pub fmul: u64,
    pub finv: u64,
}

impl FieldCost {
    #[inline]
    pub fn ops30(&self, inv_weight: u64) -> u64 {
        self.fmul + inv_weight * self.finv
    }

    #[inline]
    pub fn add_assign(&mut self, other: FieldCost) {
        self.fmul += other.fmul;
        self.finv += other.finv;
    }
}

#[inline]
pub fn fp_add(a: u64, b: u64, p: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    (s % (p as u128)) as u64
}

#[inline]
pub fn fp_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn fp_neg(a: u64, p: u64) -> u64 {
    if a == 0 {
        0
    } else {
        p - a
    }
}

#[inline]
pub fn fp_mul(a: u64, b: u64, p: u64) -> u64 {
    (((a as u128) * (b as u128)) % (p as u128)) as u64
}

#[inline]
pub fn fp_mul_c(a: u64, b: u64, p: u64, cost: &mut FieldCost) -> u64 {
    cost.fmul += 1;
    fp_mul(a, b, p)
}

#[inline]
pub fn fp_sqr(a: u64, p: u64) -> u64 {
    fp_mul(a, a, p)
}

#[inline]
pub fn fp_sqr_c(a: u64, p: u64, cost: &mut FieldCost) -> u64 {
    cost.fmul += 1;
    fp_mul(a, a, p)
}

pub fn fp_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = fp_mul(res, base, p);
        }
        base = fp_sqr(base, p);
        exp >>= 1;
    }
    res
}

/// Extended Euclidean modular inverse mod `m` (works for prime or coprime `m`).
pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
    let mut new_r: i128 = (a % m) as i128;
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    if r != 1 {
        return None;
    }
    if t < 0 {
        t += m as i128;
    }
    Some(t as u64)
}

#[inline]
pub fn fp_inv(a: u64, p: u64) -> u64 {
    mod_inv(a, p).expect("division by zero in F_p")
}

#[inline]
pub fn fp_inv_c(a: u64, p: u64, cost: &mut FieldCost) -> u64 {
    cost.finv += 1;
    fp_inv(a, p)
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

/// Deterministic Miller-Rabin primality test for all 64-bit unsigned integers.
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for small in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == small {
            return true;
        }
        if n.is_multiple_of(small) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    for &a in &[2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        if a % n == 0 {
            continue;
        }
        let mut x = fp_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = fp_sqr(x, n);
            if x == n - 1 {
                composite = false;
                break;
            }
        }
        if composite {
            return false;
        }
    }
    true
}

/// Fast binary Jacobi symbol (a | n) in {-1, 0, 1} for odd n > 1 (exact Legendre for prime n).
#[inline]
pub fn jacobi_u64(mut a: u64, mut n: u64) -> i8 {
    a %= n;
    let mut t: i8 = 1;
    while a != 0 {
        let tz = a.trailing_zeros();
        a >>= tz;
        if (tz & 1) == 1 {
            let r = n & 7;
            if r == 3 || r == 5 {
                t = -t;
            }
        }
        std::mem::swap(&mut a, &mut n);
        if (a & 3) == 3 && (n & 3) == 3 {
            t = -t;
        }
        a %= n;
    }
    if n == 1 {
        t
    } else {
        0
    }
}

/// Legendre symbol (a | p) in {-1, 0, 1} for odd prime `p`.
pub fn legendre_i128(a: i128, p: u64) -> i8 {
    let m = p as i128;
    let mut r = a % m;
    if r < 0 {
        r += m;
    }
    if r == 0 {
        return 0;
    }
    let v = fp_pow(r as u64, (p - 1) / 2, p);
    if v == 1 {
        1
    } else {
        -1
    }
}

/// Tonelli-Shanks square root in F_p, returning the canonical root `y <= (p-1)/2`.
pub fn fp_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if fp_pow(n, (p - 1) / 2, p) != 1 {
        return None;
    }
    let y = if p % 4 == 3 {
        fp_pow(n, (p + 1) / 4, p)
    } else {
        let mut q = p - 1;
        let mut s = 0u32;
        while q & 1 == 0 {
            q >>= 1;
            s += 1;
        }
        let mut z = 2u64;
        while fp_pow(z, (p - 1) / 2, p) != p - 1 {
            z += 1;
        }
        let mut m = s;
        let mut c = fp_pow(z, q, p);
        let mut t = fp_pow(n, q, p);
        let mut r = fp_pow(n, q.div_ceil(2), p);
        while t != 1 {
            let mut i = 1u32;
            let mut tt = fp_sqr(t, p);
            while tt != 1 {
                tt = fp_sqr(tt, p);
                i += 1;
            }
            let b = fp_pow(c, 1u64 << (m - i - 1), p);
            m = i;
            c = fp_sqr(b, p);
            t = fp_mul(t, c, p);
            r = fp_mul(r, b, p);
        }
        r
    };
    let y_alt = fp_neg(y, p);
    Some(y.min(y_alt))
}

/// Univariate polynomial over F_p stored in ascending degree order.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Poly {
    pub coeffs: Vec<u64>,
    pub p: u64,
}

impl Poly {
    pub fn new(mut coeffs: Vec<u64>, p: u64) -> Self {
        for c in &mut coeffs {
            *c %= p;
        }
        while coeffs.last() == Some(&0) {
            coeffs.pop();
        }
        Self { coeffs, p }
    }

    pub fn zero(p: u64) -> Self {
        Self {
            coeffs: Vec::new(),
            p,
        }
    }

    pub fn one(p: u64) -> Self {
        Self {
            coeffs: vec![1],
            p,
        }
    }

    pub fn constant(c: u64, p: u64) -> Self {
        Self::new(vec![c % p], p)
    }

    pub fn x(p: u64) -> Self {
        Self {
            coeffs: vec![0, 1],
            p,
        }
    }

    pub fn is_zero(&self) -> bool {
        self.coeffs.is_empty()
    }

    pub fn deg(&self) -> isize {
        self.coeffs.len() as isize - 1
    }

    pub fn lc(&self) -> u64 {
        *self.coeffs.last().unwrap_or(&0)
    }

    pub fn coeff(&self, i: usize) -> u64 {
        *self.coeffs.get(i).unwrap_or(&0)
    }

    pub fn make_monic(&self) -> Self {
        if self.is_zero() {
            return self.clone();
        }
        let inv = fp_inv(self.lc(), self.p);
        self.scale(inv)
    }

    pub fn scale(&self, c: u64) -> Self {
        let c = c % self.p;
        if c == 0 {
            return Self::zero(self.p);
        }
        Self::new(
            self.coeffs.iter().map(|&x| fp_mul(x, c, self.p)).collect(),
            self.p,
        )
    }

    pub fn add(&self, other: &Self) -> Self {
        let n = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            *slot = fp_add(self.coeff(i), other.coeff(i), self.p);
        }
        Self::new(out, self.p)
    }

    pub fn sub(&self, other: &Self) -> Self {
        let n = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            *slot = fp_sub(self.coeff(i), other.coeff(i), self.p);
        }
        Self::new(out, self.p)
    }

    pub fn mul(&self, other: &Self) -> Self {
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
                out[i + j] = fp_add(out[i + j], fp_mul(a, b, self.p), self.p);
            }
        }
        Self::new(out, self.p)
    }

    pub fn div_rem(&self, divisor: &Self) -> (Self, Self) {
        assert!(!divisor.is_zero(), "poly division by zero");
        let mut rem = self.clone();
        let d_deg = divisor.deg();
        if rem.deg() < d_deg {
            return (Self::zero(self.p), rem);
        }
        let inv_lc = fp_inv(divisor.lc(), self.p);
        let q_len = (rem.deg() - d_deg + 1) as usize;
        let mut q = vec![0u64; q_len];
        while !rem.is_zero() && rem.deg() >= d_deg {
            let shift = (rem.deg() - d_deg) as usize;
            let factor = fp_mul(rem.lc(), inv_lc, self.p);
            q[shift] = factor;
            for (i, &dc) in divisor.coeffs.iter().enumerate() {
                let idx = shift + i;
                rem.coeffs[idx] = fp_sub(rem.coeffs[idx], fp_mul(factor, dc, self.p), self.p);
            }
            while rem.coeffs.last() == Some(&0) {
                rem.coeffs.pop();
            }
        }
        (Self::new(q, self.p), rem)
    }

    pub fn rem(&self, divisor: &Self) -> Self {
        self.div_rem(divisor).1
    }

    pub fn gcd(&self, other: &Self) -> Self {
        let mut a = self.clone();
        let mut b = other.clone();
        while !b.is_zero() {
            let r = a.rem(&b);
            a = b;
            b = r;
        }
        a.make_monic()
    }

    pub fn deriv(&self) -> Self {
        if self.coeffs.len() <= 1 {
            return Self::zero(self.p);
        }
        let mut out = Vec::with_capacity(self.coeffs.len() - 1);
        for (i, &c) in self.coeffs.iter().enumerate().skip(1) {
            out.push(fp_mul(c, (i as u64) % self.p, self.p));
        }
        Self::new(out, self.p)
    }

    pub fn eval(&self, x: u64) -> u64 {
        let mut acc = 0u64;
        for &c in self.coeffs.iter().rev() {
            acc = fp_add(fp_mul(acc, x, self.p), c, self.p);
        }
        acc
    }

    /// Charged Horner evaluation of a polynomial at `x` in F_p.
    pub fn eval_charged(&self, x: u64, cost: &mut FieldCost) -> u64 {
        if self.coeffs.is_empty() {
            return 0;
        }
        let mut acc = *self.coeffs.last().unwrap();
        for &c in self.coeffs.iter().rev().skip(1) {
            acc = fp_add(fp_mul_c(acc, x, self.p, cost), c, self.p);
        }
        acc
    }

    pub fn pow_mod(&self, mut exp: u128, modulus: &Self) -> Self {
        let mut res = Self::one(self.p);
        let mut base = self.rem(modulus);
        while exp > 0 {
            if exp & 1 == 1 {
                res = res.mul(&base).rem(modulus);
            }
            base = base.mul(&base).rem(modulus);
            exp >>= 1;
        }
        res
    }

    /// Square-free part of `self` over F_p (for p > deg(self)).
    pub fn squarefree_part(&self) -> Self {
        if self.deg() <= 0 {
            return self.make_monic();
        }
        let g = self.gcd(&self.deriv());
        self.div_rem(&g).0.make_monic()
    }

    /// Distinct-degree factorization of a monic square-free polynomial over F_p,
    /// returning `(factor, irreducible_degree)` pairs for degrees `<= max_deg`.
    pub fn ddf_up_to(&self, max_deg: usize) -> Vec<(Poly, usize)> {
        let p = self.p;
        let mut f = self.make_monic();
        let mut out = Vec::new();
        let x_poly = Poly::x(p);
        let mut x_pow = x_poly.clone();
        for d in 1..=max_deg {
            if f.deg() < (d as isize) {
                break;
            }
            x_pow = x_pow.pow_mod(p as u128, &f);
            let g = f.gcd(&x_pow.sub(&x_poly));
            if g.deg() > 0 {
                out.push((g.clone(), d));
                f = f.div_rem(&g).0.make_monic();
                x_pow = x_pow.rem(&f);
            }
        }
        out
    }

    /// Cantor-Zassenhaus equal-degree factorization of monic square-free `self`
    /// where every irreducible factor has exact degree `d`.
    pub fn edf(&self, d: usize, rng: &mut SplitMix64) -> Vec<Poly> {
        let p = self.p;
        let mut stack = vec![self.make_monic()];
        let mut factors = Vec::new();
        let exp: u128 = ((p as u128).pow(d as u32) - 1) / 2;
        while let Some(cur) = stack.pop() {
            let deg = cur.deg() as usize;
            if deg == d {
                factors.push(cur);
                continue;
            }
            let mut split_found = None;
            for _ in 0..256 {
                let mut r_coeffs = Vec::with_capacity(deg);
                for _ in 0..deg {
                    r_coeffs.push(rng.gen_range(p));
                }
                let a = Poly::new(r_coeffs, p);
                if a.deg() <= 0 {
                    continue;
                }
                let g1 = a.gcd(&cur);
                if g1.deg() > 0 && (g1.deg() as usize) < deg {
                    split_found = Some(g1);
                    break;
                }
                let b = a.pow_mod(exp, &cur).sub(&Poly::one(p));
                let g2 = b.gcd(&cur);
                if g2.deg() > 0 && (g2.deg() as usize) < deg {
                    split_found = Some(g2);
                    break;
                }
            }
            let g = split_found.expect("Cantor-Zassenhaus split failed");
            let q = cur.div_rem(&g).0.make_monic();
            stack.push(g);
            stack.push(q);
        }
        factors.sort_by(|a, b| a.coeffs.cmp(&b.coeffs));
        factors
    }
}
