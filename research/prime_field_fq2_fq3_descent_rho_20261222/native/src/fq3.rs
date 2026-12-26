//! Cubic extension field `F_{q^3} = F_q[z] / (z^3 - c1*z - c0)` where `z^3 - c1*z - c0`
//! is irreducible over `F_q`. Also provides univariate polynomials over `F_{q^3}` and
//! exact `O(log q)` Cantor-Zassenhaus root finding for the 2-division polynomial `x^3 + a*x + b = 0`.

use crate::fp::{
    fp_add, fp_inv, fp_legendre, fp_mul, fp_neg, fp_sqrt, fp_sub, FpmCounter, Rng,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fq3Field {
    pub q: u64,
    pub c0: u64,
    pub c1: u64,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Fq3 {
    pub a0: u64,
    pub a1: u64,
    pub a2: u64,
}

impl Fq3 {
    #[inline]
    pub const fn zero() -> Self {
        Self {
            a0: 0,
            a1: 0,
            a2: 0,
        }
    }

    #[inline]
    pub const fn one() -> Self {
        Self {
            a0: 1,
            a1: 0,
            a2: 0,
        }
    }

    #[inline]
    pub const fn from_fp(a: u64) -> Self {
        Self {
            a0: a,
            a1: 0,
            a2: 0,
        }
    }

    #[inline]
    pub const fn new(a0: u64, a1: u64, a2: u64) -> Self {
        Self { a0, a1, a2 }
    }

    #[inline]
    pub fn is_zero(&self) -> bool {
        self.a0 == 0 && self.a1 == 0 && self.a2 == 0
    }

    #[inline]
    pub fn is_in_fp(&self) -> bool {
        self.a1 == 0 && self.a2 == 0
    }
}

impl Fq3Field {
    /// Find the smallest irreducible cubic `z^3 - c1*z - c0` over `F_q`.
    pub fn find_irreducible(q: u64) -> Self {
        for c1 in 0..q {
            for c0 in 1..q {
                let mut has_root = false;
                for x in 0..q {
                    let x2 = ((x as u128 * x as u128) % q as u128) as u64;
                    let x3 = ((x2 as u128 * x as u128) % q as u128) as u64;
                    let c1x = ((c1 as u128 * x as u128) % q as u128) as u64;
                    let val = fp_sub(fp_sub(x3, c1x, q), c0, q);
                    if val == 0 {
                        has_root = true;
                        break;
                    }
                }
                if !has_root {
                    return Self { q, c0, c1 };
                }
            }
        }
        unreachable!("every prime field F_q has an irreducible cubic")
    }

    #[inline]
    pub fn add(&self, x: Fq3, y: Fq3) -> Fq3 {
        Fq3 {
            a0: fp_add(x.a0, y.a0, self.q),
            a1: fp_add(x.a1, y.a1, self.q),
            a2: fp_add(x.a2, y.a2, self.q),
        }
    }

    #[inline]
    pub fn sub(&self, x: Fq3, y: Fq3) -> Fq3 {
        Fq3 {
            a0: fp_sub(x.a0, y.a0, self.q),
            a1: fp_sub(x.a1, y.a1, self.q),
            a2: fp_sub(x.a2, y.a2, self.q),
        }
    }

    #[inline]
    pub fn neg(&self, x: Fq3) -> Fq3 {
        Fq3 {
            a0: fp_neg(x.a0, self.q),
            a1: fp_neg(x.a1, self.q),
            a2: fp_neg(x.a2, self.q),
        }
    }

    /// Schoolbook multiplication in `F_{q^3}` reduced by `z^3 = c1*z + c0`.
    #[inline]
    pub fn mul(&self, x: Fq3, y: Fq3, c: &mut FpmCounter) -> Fq3 {
        let q = self.q;
        let t0 = fp_mul(x.a0, y.a0, q, c);
        let t1 = fp_add(
            fp_mul(x.a0, y.a1, q, c),
            fp_mul(x.a1, y.a0, q, c),
            q,
        );
        let t2 = fp_add(
            fp_add(fp_mul(x.a0, y.a2, q, c), fp_mul(x.a1, y.a1, q, c), q),
            fp_mul(x.a2, y.a0, q, c),
            q,
        );
        let t3 = fp_add(
            fp_mul(x.a1, y.a2, q, c),
            fp_mul(x.a2, y.a1, q, c),
            q,
        );
        let t4 = fp_mul(x.a2, y.a2, q, c);
        // Reduce z^4 = c1*z^2 + c0*z and z^3 = c1*z + c0
        let r0 = fp_add(t0, fp_mul(self.c0, t3, q, c), q);
        let r1 = fp_add(
            fp_add(t1, fp_mul(self.c1, t3, q, c), q),
            fp_mul(self.c0, t4, q, c),
            q,
        );
        let r2 = fp_add(t2, fp_mul(self.c1, t4, q, c), q);
        Fq3 {
            a0: r0,
            a1: r1,
            a2: r2,
        }
    }

    #[inline]
    pub fn sqr(&self, x: Fq3, c: &mut FpmCounter) -> Fq3 {
        self.mul(x, x, c)
    }

    pub fn pow(&self, mut base: Fq3, mut exp: u128, c: &mut FpmCounter) -> Fq3 {
        let mut res = Fq3::one();
        while exp > 0 {
            if exp & 1 == 1 {
                res = self.mul(res, base, c);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.sqr(base, c);
            }
        }
        res
    }

    /// Exact inversion in `F_{q^3}` via 3x3 adjugate/determinant of multiplication matrix.
    pub fn inv(&self, x: Fq3, c: &mut FpmCounter) -> Fq3 {
        debug_assert!(!x.is_zero(), "inversion of zero in F_q3");
        // Multiplication matrix of x on basis {1, z, z^2}:
        // col0 = x, col1 = z*x, col2 = z^2*x
        let q = self.q;
        let z = Fq3::new(0, 1, 0);
        let zx = self.mul(z, x, c);
        let z2x = self.mul(z, zx, c);
        let m = [
            [x.a0, zx.a0, z2x.a0],
            [x.a1, zx.a1, z2x.a1],
            [x.a2, zx.a2, z2x.a2],
        ];
        // Compute first column of adjugate (since we solve M * y = [1, 0, 0]^T)
        let c00 = fp_sub(fp_mul(m[1][1], m[2][2], q, c), fp_mul(m[1][2], m[2][1], q, c), q);
        let c10 = fp_sub(fp_mul(m[1][2], m[2][0], q, c), fp_mul(m[1][0], m[2][2], q, c), q);
        let c20 = fp_sub(fp_mul(m[1][0], m[2][1], q, c), fp_mul(m[1][1], m[2][0], q, c), q);
        let det = fp_add(
            fp_add(fp_mul(m[0][0], c00, q, c), fp_mul(m[0][1], c10, q, c), q),
            fp_mul(m[0][2], c20, q, c),
            q,
        );
        let inv_det = fp_inv(det, q, c);
        Fq3 {
            a0: fp_mul(c00, inv_det, q, c),
            a1: fp_mul(c10, inv_det, q, c),
            a2: fp_mul(c20, inv_det, q, c),
        }
    }

    pub fn q3(&self) -> u128 {
        let q = self.q as u128;
        q * q * q
    }

    /// Legendre symbol in `F_{q^3}` (since N(a) = a^{(q^3-1)/(q-1)} in F_q, square iff N(a) is square in F_q).
    pub fn is_square(&self, x: Fq3, c: &mut FpmCounter) -> bool {
        if x.is_zero() {
            return true;
        }
        let q3 = self.q3();
        let v = self.pow(x, (q3 - 1) / 2, c);
        v == Fq3::one()
    }

    /// Exact square root in `F_{q^3}` (uses direct power for q^3 = 3 mod 4, else Tonelli-Shanks).
    pub fn sqrt(&self, x: Fq3, c: &mut FpmCounter) -> Option<Fq3> {
        if x.is_zero() {
            return Some(Fq3::zero());
        }
        if x.is_in_fp() {
            if let Some(s) = fp_sqrt(x.a0, self.q, c) {
                return Some(Fq3::from_fp(s));
            }
        }
        let q3 = self.q3();
        if q3 % 4 == 3 {
            let r = self.pow(x, (q3 + 1) / 4, c);
            return if self.sqr(r, c) == x { Some(r) } else { None };
        }
        if !self.is_square(x, c) {
            return None;
        }
        // Tonelli-Shanks in F_{q^3}
        let mut s = 0u64;
        let mut d = q3 - 1;
        while d.is_multiple_of(2) {
            d /= 2;
            s += 1;
        }
        // Find a non-square z in F_q (remains non-square in odd-degree extension F_{q^3}!)
        let mut z_fp = 2u64;
        while fp_legendre(z_fp, self.q, c) != -1 {
            z_fp += 1;
        }
        let z = Fq3::from_fp(z_fp);
        let mut m = s;
        let mut cc = self.pow(z, d, c);
        let mut t = self.pow(x, d, c);
        let mut r = self.pow(x, d.div_ceil(2), c);
        while t != Fq3::one() {
            let mut i = 1u64;
            let mut t2 = self.sqr(t, c);
            while t2 != Fq3::one() {
                t2 = self.sqr(t2, c);
                i += 1;
                if i >= m {
                    return None;
                }
            }
            let mut b = cc;
            for _ in 0..(m - i - 1) {
                b = self.sqr(b, c);
            }
            m = i;
            cc = self.sqr(b, c);
            t = self.mul(t, cc, c);
            r = self.mul(r, b, c);
        }
        Some(r)
    }
}

/// Univariate polynomial over `F_{q^3}`, low-to-high coefficients.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PolyFq3 {
    pub coeffs: Vec<Fq3>,
}

impl PolyFq3 {
    pub fn trim(mut coeffs: Vec<Fq3>) -> Self {
        while coeffs.last().map(|x| x.is_zero()).unwrap_or(false) {
            coeffs.pop();
        }
        Self { coeffs }
    }

    pub fn zero() -> Self {
        Self { coeffs: vec![] }
    }

    pub fn one() -> Self {
        Self {
            coeffs: vec![Fq3::one()],
        }
    }

    pub fn x() -> Self {
        Self {
            coeffs: vec![Fq3::zero(), Fq3::one()],
        }
    }

    pub fn is_zero(&self) -> bool {
        self.coeffs.is_empty()
    }

    pub fn deg(&self) -> isize {
        self.coeffs.len() as isize - 1
    }

    pub fn monic(&self, f: &Fq3Field, c: &mut FpmCounter) -> Self {
        if self.is_zero() {
            return self.clone();
        }
        let lc = *self.coeffs.last().unwrap();
        if lc == Fq3::one() {
            return self.clone();
        }
        let inv = f.inv(lc, c);
        Self::trim(self.coeffs.iter().map(|&a| f.mul(a, inv, c)).collect())
    }

    pub fn sub(&self, other: &Self, f: &Fq3Field) -> Self {
        let n = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![Fq3::zero(); n];
        for (i, v) in out.iter_mut().enumerate() {
            let a = self.coeffs.get(i).copied().unwrap_or(Fq3::zero());
            let b = other.coeffs.get(i).copied().unwrap_or(Fq3::zero());
            *v = f.sub(a, b);
        }
        Self::trim(out)
    }

    pub fn mul(&self, other: &Self, f: &Fq3Field, c: &mut FpmCounter) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        let mut out = vec![Fq3::zero(); self.coeffs.len() + other.coeffs.len() - 1];
        for (i, &a) in self.coeffs.iter().enumerate() {
            if a.is_zero() {
                continue;
            }
            for (j, &b) in other.coeffs.iter().enumerate() {
                if b.is_zero() {
                    continue;
                }
                let prod = f.mul(a, b, c);
                out[i + j] = f.add(out[i + j], prod);
            }
        }
        Self::trim(out)
    }

    pub fn div_rem(&self, other: &Self, f: &Fq3Field, c: &mut FpmCounter) -> (Self, Self) {
        let mut r = self.coeffs.clone();
        let d_b = other.deg();
        assert!(d_b >= 0, "division by zero polynomial over F_q3");
        let inv_lc = f.inv(*other.coeffs.last().unwrap(), c);
        if (r.len() as isize - 1) < d_b {
            return (Self::zero(), Self::trim(r));
        }
        let q_len = r.len() - other.coeffs.len() + 1;
        let mut quot = vec![Fq3::zero(); q_len];
        for i in (0..q_len).rev() {
            let lead = r[i + other.coeffs.len() - 1];
            if lead.is_zero() {
                continue;
            }
            let factor = f.mul(lead, inv_lc, c);
            quot[i] = factor;
            for (j, &b) in other.coeffs.iter().enumerate() {
                if !b.is_zero() {
                    let sub_v = f.mul(factor, b, c);
                    r[i + j] = f.sub(r[i + j], sub_v);
                }
            }
        }
        (Self::trim(quot), Self::trim(r))
    }

    pub fn gcd(mut a: Self, mut b: Self, f: &Fq3Field, c: &mut FpmCounter) -> Self {
        while !b.is_zero() {
            let (_, r) = a.div_rem(&b, f, c);
            a = b;
            b = r;
        }
        a.monic(f, c)
    }

    pub fn pow_mod(&self, mut exp: u128, modulus: &Self, f: &Fq3Field, c: &mut FpmCounter) -> Self {
        let mut res = Self::one();
        let (_, mut base) = self.div_rem(modulus, f, c);
        while exp > 0 {
            if exp & 1 == 1 {
                let prod = res.mul(&base, f, c);
                res = prod.div_rem(modulus, f, c).1;
            }
            exp >>= 1;
            if exp > 0 {
                let sq = base.mul(&base, f, c);
                base = sq.div_rem(modulus, f, c).1;
            }
        }
        res
    }

    /// Exact `O(log q)` Cantor-Zassenhaus root finder for the 2-division polynomial
    /// `x^3 + a*x + b = 0` over `F_{q^3}` (returns all distinct roots in `F_{q^3}`).
    pub fn roots_in_fq3(&self, f: &Fq3Field, c: &mut FpmCounter, rng: &mut Rng) -> Vec<Fq3> {
        if self.is_zero() || self.deg() <= 0 {
            return vec![];
        }
        let q3 = f.q3();
        let m = self.monic(f, c);
        let xq3 = Self::x().pow_mod(q3, &m, f, c);
        let g = Self::gcd(m, xq3.sub(&Self::x(), f), f, c);
        let mut roots = Vec::new();
        if g.deg() <= 0 {
            return roots;
        }
        let mut stack = vec![g];
        let half = (q3 - 1) / 2;
        while let Some(h) = stack.pop() {
            let d = h.deg();
            if d == 1 {
                roots.push(f.neg(h.coeffs[0]));
                continue;
            }
            if d == 2 {
                let b = h.coeffs[1];
                let c0 = h.coeffs[0];
                let b2 = f.sqr(b, c);
                let four_c = f.mul(Fq3::from_fp(4 % f.q), c0, c);
                let disc = f.sub(b2, four_c);
                if let Some(s) = f.sqrt(disc, c) {
                    let inv2 = Fq3::from_fp(fp_inv(2 % f.q, f.q, c));
                    let r1 = f.mul(f.sub(s, b), inv2, c);
                    let r2 = f.mul(f.sub(f.neg(s), b), inv2, c);
                    roots.push(r1);
                    if r2 != r1 {
                        roots.push(r2);
                    }
                }
                continue;
            }
            loop {
                let a = Fq3::new(rng.next_mod(f.q), rng.next_mod(f.q), rng.next_mod(f.q));
                let shift = Self::trim(vec![a, Fq3::one()]);
                let g1 = Self::gcd(h.clone(), shift.clone(), f, c);
                if g1.deg() > 0 && g1.deg() < d {
                    let (q_part, _) = h.div_rem(&g1, f, c);
                    stack.push(g1);
                    stack.push(q_part);
                    break;
                }
                let p = shift.pow_mod(half, &h, f, c).sub(&Self::one(), f);
                let s = Self::gcd(h.clone(), p, f, c);
                if s.deg() > 0 && s.deg() < d {
                    let (q_part, _) = h.div_rem(&s, f, c);
                    stack.push(s);
                    stack.push(q_part);
                    break;
                }
            }
        }
        roots
    }
}
