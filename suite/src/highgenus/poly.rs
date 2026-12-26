//! Dense univariate polynomials over a prime field [`Fp`].
//!
//! Coefficients are ascending, canonical in `[0, p)`, and always
//! normalized (no trailing zeros; the zero polynomial is the empty
//! vector). The field is passed explicitly to every operation.
//!
//! Multiplication accumulates products in `u128` and reduces once per
//! output coefficient (schoolbook), switching to Karatsuba above
//! [`KARATSUBA_THRESHOLD`]. Division uses one Barrett reduction per
//! multiply-add. Factorization is Yun-style square-free decomposition,
//! distinct-degree factorization and Cantor-Zassenhaus equal-degree
//! splitting (the trace map for `p = 2`).

use super::fp::{Fe, Fp};
use num_bigint::BigUint;
use num_traits::{One, Zero};
use rand::rngs::StdRng;
use rand::{RngCore, SeedableRng};
use std::fmt;

/// Operand length at or below which multiplication is schoolbook.
pub const KARATSUBA_THRESHOLD: usize = 32;

/// A polynomial over `F_p` (see the module documentation for invariants).
#[derive(Clone, Debug, PartialEq, Eq, Hash, Default)]
pub struct Poly {
    /// Ascending canonical coefficients, no trailing zero.
    pub c: Vec<Fe>,
}

fn trim(v: &mut Vec<Fe>) {
    while v.last().is_some_and(|x| x.is_zero()) {
        v.pop();
    }
}

fn school(a: &[Fe], b: &[Fe], f: &Fp) -> Vec<Fe> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let (na, nb) = (a.len(), b.len());
    let mut out = Vec::with_capacity(na + nb - 1);
    let small = f.is_small();
    for k in 0..na + nb - 1 {
        let lo = k.saturating_sub(nb - 1);
        let hi = k.min(na - 1);
        if small {
            // p < 2^32: products fit in a u64; one reduction per output.
            let mut acc: u128 = 0;
            for (x, y) in a[lo..=hi].iter().zip(b[k - hi..=k - lo].iter().rev()) {
                acc += (x.lo() * y.lo()) as u128;
            }
            super::fp::count_muls((hi - lo + 1) as u64);
            out.push(f.reduce_u128(acc));
        } else {
            let mut acc = Fe::ZERO;
            for (x, y) in a[lo..=hi].iter().zip(b[k - hi..=k - lo].iter().rev()) {
                acc = f.mul_add(*x, *y, acc);
            }
            out.push(acc);
        }
    }
    out
}

fn add_into(res: &mut [Fe], off: usize, v: &[Fe], f: &Fp) {
    if f.is_single_limb() {
        for (r, &x) in res[off..off + v.len()].iter_mut().zip(v) {
            r.0[0] = f.add_small(r.0[0], x.0[0]);
        }
        return;
    }
    for (r, &x) in res[off..off + v.len()].iter_mut().zip(v) {
        *r = f.add(*r, x);
    }
}

fn sub_into(res: &mut [Fe], off: usize, v: &[Fe], f: &Fp) {
    if f.is_single_limb() {
        for (r, &x) in res[off..off + v.len()].iter_mut().zip(v) {
            r.0[0] = f.sub_small(r.0[0], x.0[0]);
        }
        return;
    }
    for (r, &x) in res[off..off + v.len()].iter_mut().zip(v) {
        *r = f.sub(*r, x);
    }
}

fn sum_slices(a: &[Fe], b: &[Fe], f: &Fp) -> Vec<Fe> {
    let (long, short) = if a.len() >= b.len() { (a, b) } else { (b, a) };
    let mut r = long.to_vec();
    add_into(&mut r, 0, short, f);
    r
}

/// Product of raw coefficient slices, exact length `a.len()+b.len()-1`
/// (not normalized).
fn kara(a: &[Fe], b: &[Fe], f: &Fp) -> Vec<Fe> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let (a, b) = if a.len() >= b.len() { (a, b) } else { (b, a) };
    let (la, lb) = (a.len(), b.len());
    if lb <= KARATSUBA_THRESHOLD {
        return school(a, b, f);
    }
    if la >= 2 * lb {
        let mut res = vec![Fe::ZERO; la + lb - 1];
        for (i, chunk) in a.chunks(lb).enumerate() {
            let prod = kara(chunk, b, f);
            add_into(&mut res, i * lb, &prod, f);
        }
        return res;
    }
    let h = la / 2;
    let (a0, a1) = a.split_at(h);
    let (b0, b1) = b.split_at(h);
    let z0 = kara(a0, b0, f);
    let z2 = kara(a1, b1, f);
    let mut z1 = kara(&sum_slices(a0, a1, f), &sum_slices(b0, b1, f), f);
    sub_into(&mut z1, 0, &z0, f);
    sub_into(&mut z1, 0, &z2, f);
    let mut res = vec![Fe::ZERO; la + lb - 1];
    add_into(&mut res, 0, &z0, f);
    add_into(&mut res, h, &z1, f);
    add_into(&mut res, 2 * h, &z2, f);
    res
}

/// Reduces `r` modulo `d` (nonempty, normalized, with `inv` the inverse of
/// its leading coefficient) in place; fills `q` (length
/// `r.len() - d.len() + 1` beforehand) when given. `r` is normalized after.
fn divrem_raw(r: &mut Vec<Fe>, d: &[Fe], inv: Fe, f: &Fp, mut q: Option<&mut [Fe]>) {
    let dn = d.len() - 1;
    if r.len() > dn {
        let qn = r.len() - dn;
        for i in (0..qn).rev() {
            let top = r[i + dn];
            if top.is_zero() {
                continue;
            }
            let qc = f.mul(top, inv);
            if let Some(q) = q.as_deref_mut() {
                q[i] = qc;
            }
            let nq = f.neg(qc);
            if f.is_small() {
                let nq = nq.0[0];
                for (rj, &dj) in r[i..i + dn].iter_mut().zip(&d[..dn]) {
                    rj.0[0] = f.mul_add_small(nq, dj.0[0], rj.0[0]);
                }
            } else {
                for (rj, &dj) in r[i..i + dn].iter_mut().zip(&d[..dn]) {
                    *rj = f.mul_add(nq, dj, *rj);
                }
            }
            r[i + dn] = Fe::ZERO;
        }
        r.truncate(dn);
    }
    trim(r);
}

/// `a*b mod m` with `inv` the inverse of `m`'s leading coefficient.
fn mm(a: &Poly, b: &Poly, m: &Poly, inv: Fe, f: &Fp) -> Poly {
    let mut r = kara(&a.c, &b.c, f);
    trim(&mut r);
    divrem_raw(&mut r, &m.c, inv, f, None);
    Poly { c: r }
}

fn small_factor_primes(mut n: usize) -> Vec<usize> {
    let mut v = Vec::new();
    let mut q = 2;
    while q * q <= n {
        if n.rem_euclid(q) == 0 {
            v.push(q);
            while n.rem_euclid(q) == 0 {
                n /= q;
            }
        }
        q += 1;
    }
    if n > 1 {
        v.push(n);
    }
    v
}

impl Poly {
    /// The zero polynomial.
    pub fn zero() -> Poly {
        Poly { c: Vec::new() }
    }
    /// The constant polynomial `1`.
    pub fn one() -> Poly {
        Poly { c: vec![Fe::ONE] }
    }
    /// The polynomial `x`.
    pub fn x() -> Poly {
        Poly {
            c: vec![Fe::ZERO, Fe::ONE],
        }
    }
    /// The constant `a` (canonical); `constant(0)` is zero.
    pub fn constant(a: impl Into<Fe>) -> Poly {
        let a = a.into();
        if a.is_zero() {
            Poly::zero()
        } else {
            Poly { c: vec![a] }
        }
    }
    /// `coeff * x^deg` (coefficient canonical).
    pub fn monomial(deg: usize, coeff: impl Into<Fe>) -> Poly {
        let coeff = coeff.into();
        if coeff.is_zero() {
            return Poly::zero();
        }
        let mut c = vec![Fe::ZERO; deg + 1];
        c[deg] = coeff;
        Poly { c }
    }
    /// Builds from ascending coefficients, reducing each mod `p`.
    /// Builds from ascending integers, each read as an element as in
    /// [`Fp::canon`] (residues mod `p` in a prime field).
    pub fn from_coeffs(v: Vec<u64>, f: &Fp) -> Poly {
        let mut c: Vec<Fe> = v
            .into_iter()
            .map(|a| {
                if f.is_prime_field() {
                    f.reduce_u64(a)
                } else {
                    f.canon(Fe::from_u64(a))
                }
            })
            .collect();
        trim(&mut c);
        Poly { c }
    }
    /// Builds from ascending field elements (any `Fe`, made canonical with
    /// [`Fp::canon`]: reduced mod `p` in a prime field, slot by slot in an
    /// extension field).
    pub fn from_fe(v: Vec<Fe>, f: &Fp) -> Poly {
        let mut c: Vec<Fe> = v.into_iter().map(|a| f.canon(a)).collect();
        trim(&mut c);
        Poly { c }
    }
    /// Builds from signed ascending coefficients.
    pub fn from_i64(v: &[i64], f: &Fp) -> Poly {
        let mut c: Vec<Fe> = v.iter().map(|&a| f.reduce_i64(a)).collect();
        trim(&mut c);
        Poly { c }
    }
    /// Removes trailing zero coefficients.
    pub fn normalize(&mut self) {
        trim(&mut self.c);
    }
    /// Degree, `None` for zero.
    pub fn degree(&self) -> Option<usize> {
        if self.c.is_empty() {
            None
        } else {
            Some(self.c.len() - 1)
        }
    }
    /// Degree, `-1` for zero.
    pub fn deg(&self) -> isize {
        self.c.len() as isize - 1
    }
    /// Whether this is the zero polynomial.
    pub fn is_zero(&self) -> bool {
        self.c.is_empty()
    }
    /// Whether this is the constant `1`.
    pub fn is_one(&self) -> bool {
        self.c.len() == 1 && self.c[0].is_one()
    }
    /// Whether the degree is `<= 0` (zero counts as constant).
    pub fn is_constant(&self) -> bool {
        self.c.len() <= 1
    }
    /// Leading coefficient (`0` for zero).
    pub fn leading(&self) -> Fe {
        self.c.last().copied().unwrap_or(Fe::ZERO)
    }
    /// Whether the leading coefficient is `1`.
    pub fn is_monic(&self) -> bool {
        self.leading().is_one()
    }
    /// Coefficient of `x^i` (`0` beyond the length).
    pub fn coeff(&self, i: usize) -> Fe {
        self.c.get(i).copied().unwrap_or(Fe::ZERO)
    }

    /// `self + o`.
    pub fn add(&self, o: &Poly, f: &Fp) -> Poly {
        let mut r = self.clone();
        r.add_assign(o, f);
        r
    }
    /// `self - o`.
    pub fn sub(&self, o: &Poly, f: &Fp) -> Poly {
        let mut r = self.clone();
        r.sub_assign(o, f);
        r
    }
    /// `-self`.
    pub fn neg(&self, f: &Fp) -> Poly {
        Poly {
            c: self.c.iter().map(|&a| f.neg(a)).collect(),
        }
    }
    /// `self += o`.
    pub fn add_assign(&mut self, o: &Poly, f: &Fp) {
        if self.c.len() < o.c.len() {
            self.c.resize(o.c.len(), Fe::ZERO);
        }
        add_into(&mut self.c, 0, &o.c, f);
        trim(&mut self.c);
    }
    /// `self -= o`.
    pub fn sub_assign(&mut self, o: &Poly, f: &Fp) {
        if self.c.len() < o.c.len() {
            self.c.resize(o.c.len(), Fe::ZERO);
        }
        sub_into(&mut self.c, 0, &o.c, f);
        trim(&mut self.c);
    }

    /// `self * o` (schoolbook below [`KARATSUBA_THRESHOLD`], Karatsuba above).
    pub fn mul(&self, o: &Poly, f: &Fp) -> Poly {
        let mut c = kara(&self.c, &o.c, f);
        trim(&mut c);
        Poly { c }
    }
    /// `self * o` by schoolbook only (reference implementation).
    pub fn mul_schoolbook(&self, o: &Poly, f: &Fp) -> Poly {
        let mut c = school(&self.c, &o.c, f);
        trim(&mut c);
        Poly { c }
    }
    /// `s * self`.
    pub fn mul_scalar(&self, s: impl Into<Fe>, f: &Fp) -> Poly {
        let s = s.into();
        if s.is_zero() {
            return Poly::zero();
        }
        Poly {
            c: self.c.iter().map(|&a| f.mul(a, s)).collect(),
        }
    }
    /// `x^k * self`.
    pub fn mul_xk(&self, k: usize) -> Poly {
        if self.is_zero() {
            return Poly::zero();
        }
        let mut c = vec![Fe::ZERO; k];
        c.extend_from_slice(&self.c);
        Poly { c }
    }
    /// `self^2`.
    pub fn sqr(&self, f: &Fp) -> Poly {
        self.mul(self, f)
    }

    /// Quotient and remainder, `self = q*d + r`, `deg r < deg d`.
    ///
    /// # Panics
    /// If `d` is zero.
    pub fn divrem(&self, d: &Poly, f: &Fp) -> (Poly, Poly) {
        assert!(!d.is_zero(), "polynomial division by zero");
        if self.c.len() < d.c.len() {
            return (Poly::zero(), self.clone());
        }
        let inv = f.inv(d.leading()).expect("leading coefficient is nonzero");
        let mut r = self.c.clone();
        let mut q = vec![Fe::ZERO; self.c.len() - d.c.len() + 1];
        divrem_raw(&mut r, &d.c, inv, f, Some(&mut q));
        trim(&mut q);
        (Poly { c: q }, Poly { c: r })
    }
    /// Remainder of `self` modulo `d` (panics if `d` is zero).
    pub fn rem(&self, d: &Poly, f: &Fp) -> Poly {
        assert!(!d.is_zero(), "polynomial division by zero");
        if self.c.len() < d.c.len() {
            return self.clone();
        }
        let inv = f.inv(d.leading()).expect("leading coefficient is nonzero");
        let mut r = self.c.clone();
        divrem_raw(&mut r, &d.c, inv, f, None);
        Poly { c: r }
    }
    /// Quotient of `self` by `d` (panics if `d` is zero).
    pub fn quo(&self, d: &Poly, f: &Fp) -> Poly {
        self.divrem(d, f).0
    }
    /// The quotient if `d` divides `self` exactly, else `None`.
    pub fn div_exact(&self, d: &Poly, f: &Fp) -> Option<Poly> {
        let (q, r) = self.divrem(d, f);
        if r.is_zero() {
            Some(q)
        } else {
            None
        }
    }
    /// Whether `self` divides `o` (`false` for `self = 0` unless `o = 0`).
    pub fn divides(&self, o: &Poly, f: &Fp) -> bool {
        if self.is_zero() {
            return o.is_zero();
        }
        o.rem(self, f).is_zero()
    }
    /// Monic gcd (`gcd(0, 0) = 0`).
    pub fn gcd(&self, o: &Poly, f: &Fp) -> Poly {
        let (mut x, mut y) = (self.clone(), o.clone());
        while !y.is_zero() {
            let r = x.rem(&y, f);
            x = y;
            y = r;
        }
        x.monic(f)
    }
    /// Extended Euclid: `(g, s, t)` with `s*self + t*o = g`, `g` monic.
    pub fn xgcd(&self, o: &Poly, f: &Fp) -> (Poly, Poly, Poly) {
        let (mut r0, mut r1) = (self.clone(), o.clone());
        let (mut s0, mut s1) = (Poly::one(), Poly::zero());
        let (mut t0, mut t1) = (Poly::zero(), Poly::one());
        while !r1.is_zero() {
            let (q, r) = r0.divrem(&r1, f);
            let s2 = s0.sub(&q.mul(&s1, f), f);
            let t2 = t0.sub(&q.mul(&t1, f), f);
            r0 = r1;
            r1 = r;
            s0 = s1;
            s1 = s2;
            t0 = t1;
            t1 = t2;
        }
        if r0.is_zero() {
            return (Poly::zero(), Poly::zero(), Poly::zero());
        }
        let inv = f.inv(r0.leading()).expect("nonzero");
        (
            r0.mul_scalar(inv, f),
            s0.mul_scalar(inv, f),
            t0.mul_scalar(inv, f),
        )
    }
    /// `self` scaled to leading coefficient `1` (zero stays zero).
    pub fn monic(&self, f: &Fp) -> Poly {
        if self.is_zero() || self.is_monic() {
            return self.clone();
        }
        self.mul_scalar(f.inv(self.leading()).expect("nonzero"), f)
    }
    /// Formal derivative.
    pub fn derivative(&self, f: &Fp) -> Poly {
        let mut c: Vec<Fe> = (1..self.c.len())
            .map(|i| f.mul(self.c[i], f.reduce_u64(i as u64)))
            .collect();
        trim(&mut c);
        Poly { c }
    }
    /// Horner evaluation at `x`.
    pub fn eval(&self, x: impl Into<Fe>, f: &Fp) -> Fe {
        let x = x.into();
        let mut acc = Fe::ZERO;
        for &a in self.c.iter().rev() {
            acc = f.mul_add(acc, x, a);
        }
        acc
    }
    /// `p(x + a)` (Taylor shift, quadratic time).
    pub fn shift(&self, a: impl Into<Fe>, f: &Fp) -> Poly {
        let a = a.into();
        if self.c.len() <= 1 || a.is_zero() {
            return self.clone();
        }
        let mut c = self.c.clone();
        let n = c.len() - 1;
        for i in 0..n {
            for j in (i..n).rev() {
                c[j] = f.mul_add(a, c[j + 1], c[j]);
            }
        }
        trim(&mut c);
        Poly { c }
    }

    /// `a*b mod m` (panics if `m` is zero).
    pub fn mulmod(a: &Poly, b: &Poly, m: &Poly, f: &Fp) -> Poly {
        assert!(!m.is_zero(), "modulus is zero");
        let inv = f.inv(m.leading()).expect("nonzero");
        mm(a, b, m, inv, f)
    }

    fn powmod_bits(&self, bits: impl Iterator<Item = bool>, m: &Poly, f: &Fp) -> Poly {
        assert!(!m.is_zero(), "modulus is zero");
        if m.is_constant() {
            return Poly::zero();
        }
        let inv = f.inv(m.leading()).expect("nonzero");
        let base = self.rem(m, f);
        let mut r = Poly::one();
        for bit in bits {
            r = mm(&r, &r, m, inv, f);
            if bit {
                r = mm(&r, &base, m, inv, f);
            }
        }
        r
    }

    /// `self^e mod m` (`m` nonzero; the result is zero if `m` is constant).
    pub fn powmod(&self, e: &BigUint, m: &Poly, f: &Fp) -> Poly {
        let n = e.bits();
        self.powmod_bits((0..n).rev().map(|i| e.bit(i)), m, f)
    }
    /// `self^e mod m`, 64-bit exponent.
    pub fn powmod_u64(&self, e: u64, m: &Poly, f: &Fp) -> Poly {
        let n = 64 - e.leading_zeros() as u64;
        self.powmod_bits((0..n).rev().map(|i| (e >> i) & 1 == 1), m, f)
    }
    /// `self^e mod m`, 256-bit exponent.
    pub fn powmod_fe(&self, e: Fe, m: &Poly, f: &Fp) -> Poly {
        let n = e.bits();
        self.powmod_bits((0..n).rev().map(|i| e.bit(i)), m, f)
    }
    /// `self^q mod m` (`q` the field size).
    pub fn frobenius_mod(&self, m: &Poly, f: &Fp) -> Poly {
        if f.is_prime_field() {
            self.powmod_fe(f.p(), m, f)
        } else {
            self.powmod(&f.q_big(), m, f)
        }
    }
    /// Inverse of `self` modulo `m` when `gcd = 1`, reduced mod `m`.
    pub fn inv_mod(&self, m: &Poly, f: &Fp) -> Option<Poly> {
        let (g, s, _) = self.rem(m, f).xgcd(m, f);
        if g.is_one() {
            Some(s.rem(m, f))
        } else {
            None
        }
    }

    /// Whether `gcd(self, self') = 1`. Nonzero constants are squarefree,
    /// zero is not; a nonconstant `p`-th power is not.
    pub fn is_squarefree(&self, f: &Fp) -> bool {
        if self.is_zero() {
            return false;
        }
        if self.is_constant() {
            return true;
        }
        let d = self.derivative(f);
        if d.is_zero() {
            return false;
        }
        self.gcd(&d, f).is_constant()
    }

    /// Rabin's irreducibility test (degree `>= 1`; the leading
    /// coefficient is irrelevant).
    pub fn is_irreducible(&self, f: &Fp) -> bool {
        let n = match self.degree() {
            None | Some(0) => return false,
            Some(1) => return true,
            Some(n) => n,
        };
        let m = self.monic(f);
        let checks = small_factor_primes(n)
            .into_iter()
            .map(|q| n / q)
            .collect::<Vec<_>>();
        let x = Poly::x();
        let mut h = x.clone();
        for k in 1..=n {
            h = h.frobenius_mod(&m, f);
            if k == n {
                return h == x;
            }
            if checks.contains(&k) && !h.sub(&x, f).gcd(&m, f).is_one() {
                return false;
            }
        }
        unreachable!()
    }

    /// Distinct roots in `F_q`, ascending (empty for the zero polynomial).
    /// Brute force for `q <= 64`; otherwise `gcd(x^q - x, self)` then
    /// Cantor-Zassenhaus splitting (a trace split in characteristic 2) with
    /// a fixed internal seed.
    pub fn roots(&self, f: &Fp) -> Vec<Fe> {
        if self.is_constant() {
            return Vec::new();
        }
        if let Some(q) = f.q_u64().filter(|&q| q <= 64) {
            let mut out: Vec<Fe> = (0..q)
                .map(|i| f.element(i))
                .filter(|&x| self.eval(x, f).is_zero())
                .collect();
            out.sort_unstable();
            return out;
        }
        let xp = Poly::x().frobenius_mod(self, f);
        let g = xp.sub(&Poly::x(), f).gcd(self, f);
        let mut out = Vec::new();
        let mut rng = StdRng::seed_from_u64(0x5eed_0000 ^ f.p().lo());
        split_roots(&g, f, &mut rng, &mut out);
        out.sort_unstable();
        out
    }

    /// Square-free decomposition: monic pairs `(g, e)` (sorted by `e`,
    /// each `g` squarefree, pairwise coprime) with `self = lc * ∏ g^e`.
    /// Empty for zero and constants.
    pub fn squarefree_decomposition(&self, f: &Fp) -> Vec<(Poly, usize)> {
        let mut out = Vec::new();
        if !self.is_constant() {
            sfd_rec(&self.monic(f), 1, f, &mut out);
        }
        out.sort_by(|a, b| (a.1, a.0.degree(), &a.0.c).cmp(&(b.1, b.0.degree(), &b.0.c)));
        out
    }

    /// Distinct-degree factorization of a monic squarefree polynomial:
    /// `(d, product of the irreducible factors of degree d)`, ascending `d`.
    pub fn distinct_degree_factorization(&self, f: &Fp) -> Vec<(usize, Poly)> {
        self.ddf_impl(f, None).expect("no bound")
    }

    /// DDF with an optional smoothness bound: `None` as soon as a factor
    /// of degree `> bound` is certain.
    fn ddf_impl(&self, f: &Fp, bound: Option<usize>) -> Option<Vec<(usize, Poly)>> {
        let mut out = Vec::new();
        let mut g = self.clone();
        let mut h = Poly::x();
        let x = Poly::x();
        let mut d = 1;
        while g.deg() >= 2 * d as isize {
            if let Some(b) = bound {
                if g.deg() <= b as isize {
                    return Some(out);
                }
                if d > b {
                    return None;
                }
            }
            h = h.frobenius_mod(&g, f);
            let fac = h.sub(&x, f).gcd(&g, f);
            if !fac.is_constant() {
                g = g.quo(&fac, f);
                h = h.rem(&g, f);
                out.push((d, fac));
            }
            d += 1;
        }
        if g.deg() > 0 {
            if let Some(b) = bound {
                if g.deg() > b as isize {
                    return None;
                }
            }
            out.push((g.deg() as usize, g));
        }
        Some(out)
    }

    /// Equal-degree factorization of a monic squarefree product of
    /// irreducibles of degree `d` (Cantor-Zassenhaus; trace map for
    /// `p = 2`). The factors are returned in no particular order.
    pub fn equal_degree_factorization(
        &self,
        d: usize,
        f: &Fp,
        rng: &mut impl RngCore,
    ) -> Vec<Poly> {
        let mut out = Vec::new();
        edf_rec(self, d, f, rng, &mut out);
        out
    }

    /// Full factorization: monic irreducible factors with multiplicities,
    /// sorted by `(degree, coefficients)`. The leading coefficient is
    /// discarded; zero and constants give an empty list.
    pub fn factor(&self, f: &Fp, rng: &mut impl RngCore) -> Vec<(Poly, usize)> {
        let mut out = Vec::new();
        for (w, e) in self.squarefree_decomposition(f) {
            for (d, prod) in w.distinct_degree_factorization(f) {
                for g in prod.equal_degree_factorization(d, f, rng) {
                    out.push((g, e));
                }
            }
        }
        out.sort_by(|a, b| (a.0.degree(), &a.0.c).cmp(&(b.0.degree(), &b.0.c)));
        out
    }

    /// Largest degree of an irreducible factor (SFD + DDF, no splitting);
    /// `None` for zero and constants.
    pub fn max_irreducible_degree(&self, f: &Fp) -> Option<usize> {
        let mut best = None;
        for (w, _) in self.squarefree_decomposition(f) {
            for (d, _) in w.distinct_degree_factorization(f) {
                best = best.max(Some(d));
            }
        }
        best
    }

    /// Whether every irreducible factor has degree `<= bound` (SFD + DDF
    /// with early exit). Zero is not smooth; constants are.
    pub fn is_smooth(&self, bound: usize, f: &Fp) -> bool {
        if self.is_zero() {
            return false;
        }
        for (w, _) in self.squarefree_decomposition(f) {
            if w.deg() <= bound as isize {
                continue;
            }
            if w.ddf_impl(f, Some(bound)).is_none() {
                return false;
            }
        }
        true
    }

    /// Exact staged smoothness test (`G8-R`): returns the exact same boolean as
    /// [`Self::is_smooth`], but avoids full Yun squarefree decomposition on
    /// squarefree inputs (`gcd(u, u') == 1`), uses the single Frobenius check
    /// `x^q == x (mod u)` for `bound == 1`, and rejects immediately after stage
    /// `d` whenever the remaining factor satisfies `bound < rem_deg < 2*(d+1)`
    /// (which forces irreducibility of degree `rem_deg > bound`).
    pub fn is_smooth_staged(&self, bound: usize, f: &Fp) -> bool {
        if self.is_zero() {
            return false;
        }
        if self.is_constant() {
            return true;
        }
        if bound == 0 {
            return false;
        }
        if self.degree().unwrap_or(0) <= bound {
            return true;
        }
        let m = self.monic(f);
        let deriv = m.derivative(f);
        if !deriv.is_zero() && m.gcd(&deriv, f).is_one() {
            return m.ddf_staged_smooth(bound, f);
        }
        for (w, _) in self.squarefree_decomposition(f) {
            if w.deg() <= bound as isize {
                continue;
            }
            if !w.ddf_staged_smooth(bound, f) {
                return false;
            }
        }
        true
    }

    /// Staged distinct-degree smoothness check for a monic squarefree
    /// polynomial `self`.
    fn ddf_staged_smooth(&self, bound: usize, f: &Fp) -> bool {
        if self.deg() <= bound as isize {
            return true;
        }
        if bound == 1 {
            return Poly::x().frobenius_mod(self, f) == Poly::x();
        }
        let mut g = self.clone();
        let mut h = Poly::x();
        let x = Poly::x();
        for d in 1..=bound {
            let g_deg = g.deg() as usize;
            if g_deg <= bound {
                return true;
            }
            if g_deg < 2 * d {
                return false;
            }
            h = h.frobenius_mod(&g, f);
            let fac = h.sub(&x, f).gcd(&g, f);
            if !fac.is_constant() {
                g = g.quo(&fac, f);
                h = h.rem(&g, f);
            }
            let rem_deg = g.deg() as usize;
            if rem_deg <= bound {
                return true;
            }
            if rem_deg < 2 * (d + 1) {
                return false;
            }
        }
        g.deg() <= bound as isize
    }

    /// A cheaper equivalent of `self.is_smooth(1, f)` for a polynomial of
    /// degree `<= 3` over an odd prime field `F_p` with `p >= 5`, or `None`
    /// when this fast path does not apply (the caller then uses the generic
    /// [`Self::is_smooth`]). When it returns `Some`, the boolean is **exactly**
    /// `self.is_smooth(1, f)` — whether every irreducible factor of `self` is
    /// linear (equivalently `self` splits completely over `F_p`) — but it
    /// avoids the generic squarefree + distinct-degree Frobenius (`x^p mod u`)
    /// on the cases a discriminant settles:
    ///
    /// * degree `0` (a nonzero constant) or `1`: linear by inspection;
    /// * degree `2`, monic `x^2 + b x + c`: two linear factors iff the
    ///   discriminant `b^2 - 4c` is a square in `F_p` (a double root when it
    ///   is `0`) — one Legendre symbol, no `x^p mod u`;
    /// * degree `3`, monic `x^3 + a x^2 + b x + c`: if the cubic discriminant
    ///   is `0` the polynomial is not squarefree and the generic path decides
    ///   (`None`); otherwise, by Stickelberger's theorem, a **non-square**
    ///   discriminant forces the `linear x irreducible-quadratic` type (not
    ///   `1`-smooth, rejected with one Legendre symbol and no Frobenius), and a
    ///   **square** discriminant admits only the fully-split and the
    ///   irreducible-cubic types, told apart by the single Frobenius test
    ///   `x^p == x (mod self)` (valid because the polynomial is squarefree).
    ///
    /// The zero polynomial is not smooth (matching `is_smooth`). No randomness
    /// is consumed, so substituting this for `is_smooth` in the relation path
    /// leaves the walk's random stream, and hence every relation, untouched.
    pub fn is_1_smooth_fast(&self, f: &Fp) -> Option<bool> {
        if self.is_zero() {
            return Some(false);
        }
        let p = f.q_u64()?;
        if !f.is_prime_field() || !f.is_odd() || p < 5 {
            return None;
        }
        match self.degree()? {
            0 | 1 => Some(true),
            2 => {
                let m = self.monic(f);
                let (b, c) = (m.c[1], m.c[0]);
                // b^2 - 4c
                let disc = f.sub(f.mul(b, b), f.mul(f.element(4), c));
                Some(f.is_square(disc))
            }
            3 => {
                let m = self.monic(f);
                let (a, b, c) = (m.c[2], m.c[1], m.c[0]);
                // Delta = 18abc - 4a^3 c + a^2 b^2 - 4 b^3 - 27 c^2.
                let a2 = f.mul(a, a);
                let a3 = f.mul(a2, a);
                let b2 = f.mul(b, b);
                let b3 = f.mul(b2, b);
                let c2 = f.mul(c, c);
                let t1 = f.mul(f.mul(f.element(18), f.mul(a, b)), c);
                let t2 = f.mul(f.element(4), f.mul(a3, c));
                let t3 = f.mul(a2, b2);
                let t4 = f.mul(f.element(4), b3);
                let t5 = f.mul(f.element(27), c2);
                let disc = f.sub(f.sub(f.add(f.sub(t1, t2), t3), t4), t5);
                if disc.is_zero() {
                    // Repeated factor: the generic squarefree path decides.
                    return None;
                }
                if !f.is_square(disc) {
                    // linear x irreducible quadratic: not 1-smooth.
                    return Some(false);
                }
                // Square discriminant and squarefree: fully split (3 roots) or
                // an irreducible cubic. Fully split iff x^p == x (mod self).
                let xp = Poly::x().frobenius_mod(&m, f);
                Some(xp == Poly::x())
            }
            _ => None,
        }
    }

    /// Uniformly random polynomial of degree `<= deg`.
    pub fn random(deg: usize, f: &Fp, rng: &mut impl RngCore) -> Poly {
        let mut c: Vec<Fe> = (0..=deg).map(|_| f.random(rng)).collect();
        trim(&mut c);
        Poly { c }
    }
    /// Random monic polynomial of exact degree `deg`.
    pub fn random_monic(deg: usize, f: &Fp, rng: &mut impl RngCore) -> Poly {
        let mut c: Vec<Fe> = (0..deg).map(|_| f.random(rng)).collect();
        c.push(Fe::ONE);
        Poly { c }
    }
    /// Random monic irreducible polynomial of degree `deg >= 1`
    /// (rejection sampling; expected `deg` trials).
    pub fn random_irreducible(deg: usize, f: &Fp, rng: &mut impl RngCore) -> Poly {
        assert!(deg >= 1, "no irreducible polynomial of degree 0");
        loop {
            let g = Poly::random_monic(deg, f, rng);
            if g.is_irreducible(f) {
                return g;
            }
        }
    }
    /// Random monic squarefree polynomial of exact degree `deg`.
    pub fn random_squarefree_monic(deg: usize, f: &Fp, rng: &mut impl RngCore) -> Poly {
        loop {
            let g = Poly::random_monic(deg, f, rng);
            if g.is_squarefree(f) {
                return g;
            }
        }
    }
    /// All monic irreducibles of degree `deg`, sorted (high coefficient
    /// first, by element index). Cost: enumerates all `q^deg` monic
    /// polynomials and runs Rabin's test on each; intended for
    /// `q^deg <= 2^26`.
    pub fn all_monic_irreducibles(deg: usize, f: &Fp) -> Vec<Poly> {
        let p = f
            .q_u64()
            .expect("enumerating polynomials needs a small field");
        let mut out = Vec::new();
        if deg == 0 {
            return out;
        }
        let mut c = vec![0u64; deg + 1];
        c[deg] = 1;
        'outer: loop {
            if deg == 1 || c[0] != 0 {
                let g = Poly {
                    c: c.iter().map(|&v| f.element(v)).collect(),
                };
                if g.is_irreducible(f) {
                    out.push(g);
                }
            }
            // increment the low coefficients like an odometer
            for ci in c.iter_mut().take(deg) {
                *ci += 1;
                if *ci < p {
                    continue 'outer;
                }
                *ci = 0;
            }
            break;
        }
        out.sort_by(|a, b| {
            a.c.iter()
                .rev()
                .map(|&x| f.index(x))
                .cmp(b.c.iter().rev().map(|&x| f.index(x)))
        });
        out
    }
    /// Number of monic irreducibles of degree `deg` over `F_q` (pass `q`):
    /// `(1/d) Σ_{e|d} μ(e) p^{d/e}`. Saturates at `u128::MAX` on overflow.
    pub fn count_monic_irreducibles(deg: usize, p: u64) -> u128 {
        if deg == 0 {
            return 0;
        }
        let mut pos = BigUint::zero();
        let mut neg = BigUint::zero();
        for e in 1..=deg {
            if deg.rem_euclid(e) != 0 {
                continue;
            }
            let mu = mobius(e);
            if mu == 0 {
                continue;
            }
            let t = BigUint::from(p).pow((deg / e) as u32);
            if mu > 0 {
                pos += t;
            } else {
                neg += t;
            }
        }
        let r = (pos - neg) / BigUint::from(deg);
        num_traits::ToPrimitive::to_u128(&r).unwrap_or(u128::MAX)
    }

    /// Pretty printing in variable `var`, e.g. `x^3 + 2*x + 1`.
    pub fn to_string_pretty(&self, var: &str) -> String {
        if self.is_zero() {
            return "0".to_string();
        }
        let mut parts = Vec::new();
        for (i, &a) in self.c.iter().enumerate().rev() {
            if a.is_zero() {
                continue;
            }
            let s = match (i, a.is_one()) {
                (0, _) => a.to_string(),
                (1, true) => var.to_string(),
                (1, false) => format!("{a}*{var}"),
                (_, true) => format!("{var}^{i}"),
                _ => format!("{a}*{var}^{i}"),
            };
            parts.push(s);
        }
        parts.join(" + ")
    }
}

impl fmt::Display for Poly {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(out, "{}", self.to_string_pretty("x"))
    }
}

/// The Möbius function.
pub fn mobius(n: usize) -> i32 {
    let ps = small_factor_primes(n);
    let prod: usize = ps.iter().product();
    if prod != n {
        0
    } else if ps.len().rem_euclid(2) == 0 {
        1
    } else {
        -1
    }
}

fn split_roots(g: &Poly, f: &Fp, rng: &mut StdRng, out: &mut Vec<Fe>) {
    match g.degree() {
        None | Some(0) => {}
        Some(1) => out.push(f.neg(g.c[0])),
        Some(n) => {
            let half = (f.q_big() - 1u32) >> 1usize;
            loop {
                let a = f.random(rng);
                let h = if f.char_two() {
                    // Tr(a·x) = Σ_{i<k} (a x)^{2^i} mod g, k = log₂ q.
                    let mut t = Poly {
                        c: vec![Fe::ZERO, if a.is_zero() { Fe::ONE } else { a }],
                    }
                    .rem(g, f);
                    let mut acc = t.clone();
                    for _ in 1..f.degree() {
                        t = t.mul(&t, f).rem(g, f);
                        acc = acc.add(&t, f);
                    }
                    acc
                } else {
                    let base = Poly {
                        c: vec![a, Fe::ONE],
                    };
                    base.powmod(&half, g, f).sub(&Poly::one(), f)
                };
                let d = h.gcd(g, f);
                if let Some(k) = d.degree() {
                    if k > 0 && k < n {
                        let rest = g.quo(&d, f);
                        split_roots(&d, f, rng, out);
                        split_roots(&rest, f, rng, out);
                        return;
                    }
                }
            }
        }
    }
}

/// `w` is monic nonconstant; multiplicities are scaled by `mult`.
fn sfd_rec(w: &Poly, mult: usize, f: &Fp, out: &mut Vec<(Poly, usize)>) {
    if w.is_constant() {
        return;
    }
    // A zero derivative (or a p-th power left in c) needs deg ≥ p: small p.
    let small_p = || f.p_u64().expect("a p-th power needs a small field") as usize;
    let d = w.derivative(f);
    if d.is_zero() {
        let p = small_p();
        sfd_rec(&p_th_root(w, p, f), mult * p, f, out);
        return;
    }
    let mut c = w.gcd(&d, f);
    let mut wq = w.quo(&c, f);
    let mut i = 1;
    while !wq.is_constant() {
        let y = wq.gcd(&c, f);
        let fac = wq.quo(&y, f);
        if !fac.is_constant() {
            out.push((fac, i * mult));
        }
        c = c.quo(&y, f);
        wq = y;
        i += 1;
    }
    if !c.is_constant() {
        let p = small_p();
        sfd_rec(&p_th_root(&c, p, f), mult * p, f, out);
    }
}

/// `p`-th root of a polynomial in `x^p` over `F_q` (coefficients at
/// multiples of `p`, each replaced by its `p`-th root; `a^p = a` on `F_p`).
fn p_th_root(w: &Poly, p: usize, f: &Fp) -> Poly {
    let mut c: Vec<Fe> = w.c.iter().step_by(p).map(|&a| f.pth_root(a)).collect();
    trim(&mut c);
    Poly { c }
}

fn edf_rec<R: RngCore>(w: &Poly, d: usize, f: &Fp, rng: &mut R, out: &mut Vec<Poly>) {
    let n = match w.degree() {
        None | Some(0) => return,
        Some(n) => n,
    };
    if n == d {
        out.push(w.clone());
        return;
    }
    debug_assert!(n % d == 0);
    let exp = if !f.char_two() {
        let e = (f.q_big().pow(d as u32) - BigUint::one()) >> 1usize;
        Some(e)
    } else {
        None
    };
    // Trace from F_{q^d} to F_2: k·d terms (q = 2^k).
    let trace_terms = d * f.degree() as usize;
    loop {
        let a = Poly::random(n - 1, f, rng);
        let g = match &exp {
            Some(e) => {
                let b = a.powmod(e, w, f);
                b.sub(&Poly::one(), f).gcd(w, f)
            }
            None => {
                // trace map a + a^2 + ... + a^(2^(kd-1)) to F_2
                let mut t = a.rem(w, f);
                let mut acc = t.clone();
                let inv = f.inv(w.leading()).expect("nonzero");
                for _ in 1..trace_terms {
                    t = mm(&t, &t, w, inv, f);
                    acc.add_assign(&t, f);
                }
                acc.gcd(w, f)
            }
        };
        if let Some(k) = g.degree() {
            if k > 0 && k < n {
                let rest = w.quo(&g, f);
                edf_rec(&g, d, f, rng, out);
                edf_rec(&rest, d, f, rng, out);
                return;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::rngs::StdRng;
    use rand::Rng;
    use rand::SeedableRng;

    const TEST_PRIMES: [u64; 7] = [2, 3, 5, 7, 23, 1579, 2147483647];

    fn field(p: u64) -> Fp {
        Fp::new(p).unwrap()
    }

    fn product(fs: &[(Poly, usize)], f: &Fp) -> Poly {
        let mut r = Poly::one();
        for (g, e) in fs {
            for _ in 0..*e {
                r = r.mul(g, f);
            }
        }
        r
    }

    #[test]
    fn is_1_smooth_fast_matches_is_smooth() {
        // The fast path must return the SAME boolean as `is_smooth(1, .)` for
        // every input on which it decides (returns `Some`), and must decide
        // every nonzero squarefree polynomial of degree <= 3 over F_p, p >= 5.
        let mut some_count = 0usize;
        let mut linear_decided = 0usize;
        for &p in &[5u64, 7, 23, 1579, 2147483647] {
            let f = field(p);
            let mut rng = StdRng::seed_from_u64(0xf5_7001 ^ p);
            for _ in 0..400 {
                // Degrees 0..=4 so degree >= 4 (the `None` fall-through) is
                // exercised alongside the handled degrees.
                let deg = (rng.next_u32() % 5) as usize;
                let u = Poly::random(deg, &f, &mut rng);
                if u.is_zero() {
                    assert_eq!(u.is_1_smooth_fast(&f), Some(false));
                    continue;
                }
                let generic = u.is_smooth(1, &f);
                match u.is_1_smooth_fast(&f) {
                    Some(fast) => {
                        assert_eq!(
                            fast, generic,
                            "p={p} u={u:?} fast={fast} generic={generic}"
                        );
                        some_count += 1;
                        if u.deg() <= 1 {
                            linear_decided += 1;
                        }
                    }
                    None => {
                        // Only degree >= 4, or a non-squarefree degree-3
                        // (cubic discriminant 0), may be deferred.
                        let d = u.deg();
                        assert!(
                            d >= 4 || (d == 3 && !u.is_squarefree(&f)),
                            "fast path deferred a case it should decide: p={p} deg={d} u={u:?}"
                        );
                    }
                }
                // Every nonzero squarefree polynomial of degree <= 3 is decided.
                if u.deg() >= 1 && u.deg() <= 3 && u.is_squarefree(&f) {
                    assert!(
                        u.is_1_smooth_fast(&f).is_some(),
                        "squarefree deg<=3 not decided: p={p} u={u:?}"
                    );
                }
            }
        }
        assert!(some_count > 500, "too few decided cases: {some_count}");
        assert!(linear_decided > 0, "no degree<=1 cases seen");

        // Constructed factorization types over F_23 (one Legendre settles the
        // 1+2 type without a Frobenius; the square-discriminant cubics need it).
        let f = field(23);
        let lin = |r: u64| Poly::from_fe(vec![f.sub(Fe::ZERO, f.element(r)), Fe::ONE], &f); // x - r
        let fully = product(&[(lin(1), 1), (lin(4), 1), (lin(9), 1)], &f);
        assert_eq!(fully.is_1_smooth_fast(&f), Some(true));
        assert!(fully.is_smooth(1, &f));
        let mut rng = StdRng::seed_from_u64(7);
        let q = Poly::random_irreducible(2, &f, &mut rng);
        let one_two = product(&[(lin(2), 1), (q.clone(), 1)], &f);
        assert_eq!(one_two.is_1_smooth_fast(&f), Some(false));
        assert!(!one_two.is_smooth(1, &f));
        let cub = Poly::random_irreducible(3, &f, &mut rng);
        assert_eq!(cub.is_1_smooth_fast(&f), Some(false));
        assert!(!cub.is_smooth(1, &f));
        // Repeated root (discriminant 0): deferred to the generic path, which
        // reports it smooth (all factors linear).
        let rep = product(&[(lin(3), 2), (lin(5), 1)], &f);
        assert_eq!(rep.is_1_smooth_fast(&f), None);
        assert!(rep.is_smooth(1, &f));
        // Split vs non-split quadratic.
        let qsplit = product(&[(lin(6), 1), (lin(8), 1)], &f);
        assert_eq!(qsplit.is_1_smooth_fast(&f), Some(true));
        assert_eq!(q.is_1_smooth_fast(&f), Some(false));

        // Small / even characteristic is deferred (p < 5 or not an odd prime).
        for &p in &[2u64, 3] {
            let f = field(p);
            let u = Poly::random_monic(3, &f, &mut rng);
            assert_eq!(u.is_1_smooth_fast(&f), None, "p={p} must defer");
        }
    }

    #[test]
    fn basics_and_display() {
        let f = field(7);
        let a = Poly::from_i64(&[1, 2, 0, 1], &f);
        assert_eq!(a.to_string(), "x^3 + 2*x + 1");
        assert_eq!(Poly::zero().to_string(), "0");
        assert_eq!(Poly::from_coeffs(vec![7, 14, 21], &f), Poly::zero());
        assert_eq!(Poly::from_i64(&[-1, 0, 0], &f).c, vec![6]);
        assert_eq!(a.deg(), 3);
        assert_eq!(Poly::zero().deg(), -1);
        assert_eq!(Poly::monomial(4, 3).to_string_pretty("t"), "3*t^4");
        assert_eq!(Poly::constant(0u64), Poly::zero());
        assert_eq!(a.eval(2, &f), (8 + 4 + 1) % 7);
        assert_eq!(a.derivative(&f).c, vec![2, 0, 3]);
        assert_eq!(a.coeff(10), 0);
        assert!(Poly::x().is_monic() && Poly::one().is_one() && Poly::zero().is_constant());
        assert_eq!(a.mul_xk(2).c, vec![0, 0, 1, 2, 0, 1]);
    }

    #[test]
    fn ring_axioms() {
        let mut rng = StdRng::seed_from_u64(10);
        for &p in &TEST_PRIMES {
            let f = field(p);
            for _ in 0..30 {
                let a = Poly::random(rng.gen_range(0..25), &f, &mut rng);
                let b = Poly::random(rng.gen_range(0..25), &f, &mut rng);
                let c = Poly::random(rng.gen_range(0..25), &f, &mut rng);
                assert_eq!(a.mul(&b, &f), b.mul(&a, &f));
                assert_eq!(a.mul(&b, &f).mul(&c, &f), a.mul(&b.mul(&c, &f), &f));
                assert_eq!(
                    a.mul(&b.add(&c, &f), &f),
                    a.mul(&b, &f).add(&a.mul(&c, &f), &f)
                );
                assert_eq!(a.add(&b, &f).sub(&b, &f), a);
                assert_eq!(a.add(&a.neg(&f), &f), Poly::zero());
                assert_eq!(a.sqr(&f), a.mul(&a, &f));
                if !b.is_zero() {
                    let prod = a.mul(&b, &f);
                    let (q, r) = prod.divrem(&b, &f);
                    assert_eq!(q, a);
                    assert!(r.is_zero());
                    assert_eq!(prod.div_exact(&b, &f), Some(a.clone()));
                    assert!(b.divides(&prod, &f));
                    let (q, r) = a.divrem(&b, &f);
                    assert_eq!(q.mul(&b, &f).add(&r, &f), a);
                    assert!(r.deg() < b.deg());
                    assert_eq!(a.rem(&b, &f), r);
                    assert_eq!(a.quo(&b, &f), q);
                    // xgcd identity
                    let (g, s, t) = a.xgcd(&b, &f);
                    assert_eq!(s.mul(&a, &f).add(&t.mul(&b, &f), &f), g);
                    assert!(g.is_monic());
                    assert_eq!(g, a.gcd(&b, &f));
                    assert!(g.divides(&a, &f) && g.divides(&b, &f));
                }
            }
        }
        let f = field(5);
        assert_eq!(Poly::zero().gcd(&Poly::zero(), &f), Poly::zero());
        let (g, s, t) = Poly::zero().xgcd(&Poly::from_i64(&[2, 2], &f), &f);
        assert_eq!(g, Poly::from_i64(&[1, 1], &f));
        assert_eq!(s, Poly::zero());
        assert_eq!(t, Poly::constant(3));
    }

    #[test]
    fn karatsuba_vs_schoolbook() {
        let mut rng = StdRng::seed_from_u64(11);
        for &p in &[2u64, 3, 65537, 4294967291] {
            let f = field(p);
            for da in (0..300).step_by(7) {
                for db in (0..300).step_by(13) {
                    let a = Poly::random(da, &f, &mut rng);
                    let b = Poly::random(db, &f, &mut rng);
                    assert_eq!(a.mul(&b, &f), a.mul_schoolbook(&b, &f), "p={p} {da} {db}");
                }
            }
            // all-maximal coefficients stress the lazy accumulation
            let m = Poly {
                c: vec![Fe::from_u64(p - 1); 300],
            };
            assert_eq!(m.mul(&m, &f), m.mul_schoolbook(&m, &f));
        }
    }

    #[test]
    fn shift_powmod_inv() {
        let mut rng = StdRng::seed_from_u64(12);
        for &p in &[3u64, 1579, 4294967291] {
            let f = field(p);
            for _ in 0..20 {
                let a = Poly::random(15, &f, &mut rng);
                let s = f.random(&mut rng);
                let sh = a.shift(s, &f);
                for _ in 0..5 {
                    let x = f.random(&mut rng);
                    assert_eq!(sh.eval(x, &f), a.eval(f.add(x, s), &f));
                }
                let m = Poly::random_monic(9, &f, &mut rng);
                let e = rng.gen_range(0..2000u64);
                let mut r = Poly::one().rem(&m, &f);
                for _ in 0..e {
                    r = Poly::mulmod(&r, &a, &m, &f);
                }
                assert_eq!(a.powmod_u64(e, &m, &f), r);
                assert_eq!(a.powmod(&BigUint::from(e), &m, &f), r);
                assert_eq!(a.frobenius_mod(&m, &f), a.powmod_u64(p, &m, &f));
                if let Some(i) = a.inv_mod(&m, &f) {
                    assert!(Poly::mulmod(&a, &i, &m, &f).is_one());
                } else {
                    assert!(!a.gcd(&m, &f).is_one());
                }
            }
        }
    }

    #[test]
    fn roots_recovered() {
        let mut rng = StdRng::seed_from_u64(13);
        for &p in &[2u64, 3, 7, 65537, 4294967291] {
            let f = field(p);
            for _ in 0..10 {
                let k = rng.gen_range(1..=(p.min(25) as usize));
                let mut rs: Vec<Fe> = Vec::new();
                while rs.len() < k {
                    let r = f.random(&mut rng);
                    if !rs.contains(&r) {
                        rs.push(r);
                    }
                }
                let mut g = Poly::one();
                for &r in &rs {
                    g = g.mul(&Poly::from_fe(vec![f.neg(r), Fe::ONE], &f), &f);
                }
                // an extra irreducible quadratic-or-higher factor and a repeated root
                let extra = Poly::random_irreducible(3, &f, &mut rng);
                let h = g
                    .mul(&extra, &f)
                    .mul(&Poly::from_fe(vec![f.neg(rs[0]), Fe::ONE], &f), &f);
                rs.sort_unstable();
                assert_eq!(g.roots(&f), rs, "p={p}");
                assert_eq!(h.roots(&f), rs, "p={p} with extras");
            }
        }
        let f = field(7);
        assert!(Poly::zero().roots(&f).is_empty());
        assert!(Poly::one().roots(&f).is_empty());
    }

    #[test]
    fn irreducibility_and_counts() {
        let f = field(2);
        // x^2+x+1 irreducible, x^4+x+1 irreducible, x^4+x^2+1 = (x^2+x+1)^2
        assert!(Poly::from_i64(&[1, 1, 1], &f).is_irreducible(&f));
        assert!(Poly::from_i64(&[1, 1, 0, 0, 1], &f).is_irreducible(&f));
        assert!(!Poly::from_i64(&[1, 0, 1, 0, 1], &f).is_irreducible(&f));
        for (p, dmax) in [(2u64, 10usize), (3, 6), (7, 4)] {
            let f = field(p);
            for d in 1..=dmax {
                let all = Poly::all_monic_irreducibles(d, &f);
                assert_eq!(
                    all.len() as u128,
                    Poly::count_monic_irreducibles(d, p),
                    "p={p} d={d}"
                );
                let mut sorted = all.clone();
                sorted.sort_by(|a, b| a.c.iter().rev().cmp(b.c.iter().rev()));
                assert_eq!(sorted, all);
                assert!(all.iter().all(|g| g.deg() == d as isize && g.is_monic()));
            }
        }
        assert_eq!(Poly::count_monic_irreducibles(1, 5), 5);
        assert_eq!(Poly::count_monic_irreducibles(6, 2), 9);
    }

    #[test]
    fn squarefree_and_factor() {
        let mut rng = StdRng::seed_from_u64(14);
        for &p in &TEST_PRIMES {
            let f = field(p);
            for trial in 0..12 {
                // random product of random irreducibles with repeated factors
                let mut facs: Vec<(Poly, usize)> = Vec::new();
                let mut total = 0usize;
                while total < 60 && facs.len() < 8 {
                    let d = rng.gen_range(1..=14usize);
                    let e = rng.gen_range(1..=if p == 2 { 5 } else { 3 }) as usize;
                    if total + d * e > 60 {
                        break;
                    }
                    let g = Poly::random_irreducible(d, &f, &mut rng);
                    if facs.iter().any(|(h, _)| *h == g) {
                        continue;
                    }
                    total += d * e;
                    facs.push((g, e));
                }
                let lc = f.random_nonzero(&mut rng);
                let prod = product(&facs, &f).mul_scalar(lc, &f);
                let mut want = facs.clone();
                want.sort_by(|a, b| (a.0.degree(), &a.0.c).cmp(&(b.0.degree(), &b.0.c)));
                let got = prod.factor(&f, &mut rng);
                assert_eq!(got, want, "p={p} trial={trial}");
                for (g, _) in &got {
                    assert!(g.is_irreducible(&f));
                }
                assert_eq!(product(&got, &f).mul_scalar(lc, &f), prod);

                // SFD reconstructs
                let sfd = prod.squarefree_decomposition(&f);
                assert_eq!(product(&sfd, &f).mul_scalar(lc, &f), prod);
                for (g, _) in &sfd {
                    assert!(g.is_squarefree(&f) && g.is_monic());
                }

                // DDF degrees agree with the known factorization
                let sqf = product(
                    &facs.iter().map(|(g, _)| (g.clone(), 1)).collect::<Vec<_>>(),
                    &f,
                );
                let ddf = sqf.distinct_degree_factorization(&f);
                let mut prev = 0;
                for (d, g) in &ddf {
                    assert!(*d > prev);
                    prev = *d;
                    let expect: usize = facs
                        .iter()
                        .filter(|(h, _)| h.deg() == *d as isize)
                        .map(|_| *d)
                        .sum();
                    assert_eq!(g.deg() as usize, expect);
                    assert!(expect > 0);
                }
                let tot: usize = ddf.iter().map(|(_, g)| g.deg() as usize).sum();
                assert_eq!(tot, sqf.deg() as usize);

                // smoothness and max degree agree with factor()
                let maxd = got.iter().map(|(g, _)| g.degree().unwrap()).max();
                assert_eq!(prod.max_irreducible_degree(&f), maxd);
                if let Some(m) = maxd {
                    for b in 0..=m + 1 {
                        assert_eq!(prod.is_smooth(b, &f), m <= b, "p={p} bound={b}");
                    }
                }
            }
        }
        let f = field(5);
        let mut rng = StdRng::seed_from_u64(1);
        assert!(Poly::constant(3).factor(&f, &mut rng).is_empty());
        assert!(Poly::zero().factor(&f, &mut rng).is_empty());
        assert!(Poly::constant(3).is_smooth(0, &f));
        assert!(!Poly::zero().is_smooth(100, &f));
        assert_eq!(Poly::constant(3).max_irreducible_degree(&f), None);
    }

    #[test]
    fn p_th_powers() {
        // (x^2+x+1)^p in char p is a p-th power with zero derivative
        let mut rng = StdRng::seed_from_u64(15);
        for &p in &[2u64, 3, 5, 7] {
            let f = field(p);
            let g = Poly::random_irreducible(3, &f, &mut rng);
            let mut h = Poly::one();
            for _ in 0..p {
                h = h.mul(&g, &f);
            }
            assert!(h.derivative(&f).is_zero());
            assert!(!h.is_squarefree(&f));
            assert_eq!(
                h.squarefree_decomposition(&f),
                vec![(g.clone(), p as usize)]
            );
            assert_eq!(h.factor(&f, &mut rng), vec![(g.clone(), p as usize)]);
            let g2 = g.mul(&g, &f);
            assert!(!g2.is_squarefree(&f));
        }
    }

    #[test]
    fn random_helpers() {
        let mut rng = StdRng::seed_from_u64(16);
        for &p in &[2u64, 3, 1579] {
            let f = field(p);
            for d in 1..12 {
                assert_eq!(Poly::random_monic(d, &f, &mut rng).deg(), d as isize);
                assert!(Poly::random(d, &f, &mut rng).deg() <= d as isize);
                let s = Poly::random_squarefree_monic(d, &f, &mut rng);
                assert!(s.is_squarefree(&f) && s.is_monic() && s.deg() == d as isize);
                let g = Poly::random_irreducible(d, &f, &mut rng);
                assert!(g.is_irreducible(&f) && g.deg() == d as isize);
            }
        }
    }

    #[test]
    fn edf_direct() {
        let mut rng = StdRng::seed_from_u64(17);
        for &p in &[2u64, 3, 1579] {
            let f = field(p);
            for d in [1usize, 2, 3, 5] {
                let want_n = Poly::count_monic_irreducibles(d, p).min(4) as usize;
                let mut facs: Vec<Poly> = Vec::new();
                while facs.len() < want_n {
                    let g = Poly::random_irreducible(d, &f, &mut rng);
                    if !facs.contains(&g) {
                        facs.push(g);
                    }
                }
                let mut prod = Poly::one();
                for g in &facs {
                    prod = prod.mul(g, &f);
                }
                let mut got = prod.equal_degree_factorization(d, &f, &mut rng);
                got.sort_by(|a, b| a.c.cmp(&b.c));
                facs.sort_by(|a, b| a.c.cmp(&b.c));
                assert_eq!(got, facs, "p={p} d={d}");
            }
        }
    }

    #[test]
    fn is_smooth_staged_matches_is_smooth_exhaustively() {
        let mut rng = StdRng::seed_from_u64(808);
        // Zero and constants across fields.
        for f in [
            field(2),
            field(3),
            field(5),
            field(17),
            Fp::new_ext(&BigUint::from(2u32), 3).unwrap(),
            Fp::new_ext(&BigUint::from(3u32), 2).unwrap(),
        ] {
            for b in 0..=4 {
                assert_eq!(Poly::zero().is_smooth_staged(b, &f), Poly::zero().is_smooth(b, &f));
                assert_eq!(Poly::one().is_smooth_staged(b, &f), Poly::one().is_smooth(b, &f));
            }
        }
        // Exhaustive over all monic polynomials of degree 1..=6 over F_2 and F_3.
        for &p in &[2u64, 3u64] {
            let f = field(p);
            for deg in 1..=6usize {
                let total = p.pow(deg as u32);
                for mask in 0..total {
                    let mut c = Vec::with_capacity(deg + 1);
                    let mut x = mask;
                    for _ in 0..deg {
                        c.push(f.element(x % p));
                        x /= p;
                    }
                    c.push(Fe::ONE);
                    let poly = Poly { c };
                    for b in 0..=4 {
                        assert_eq!(
                            poly.is_smooth_staged(b, &f),
                            poly.is_smooth(b, &f),
                            "p={p} deg={deg} b={b} poly={poly:?}"
                        );
                    }
                }
            }
        }
        // Random (including non-squarefree) polynomials of degree 1..=9 over prime & extension fields.
        for f in [
            field(5),
            field(17),
            Fp::new_ext(&BigUint::from(2u32), 3).unwrap(),
            Fp::new_ext(&BigUint::from(3u32), 2).unwrap(),
        ] {
            for deg in 1..=9usize {
                for trial in 0..40 {
                    let poly = if trial % 4 == 0 && deg >= 3 {
                        // Force repeated factor (non-squarefree).
                        let base = Poly::random_monic(deg / 2, &f, &mut rng);
                        let rem = Poly::random_monic(deg - 2 * (deg / 2), &f, &mut rng);
                        base.sqr(&f).mul(&rem, &f)
                    } else {
                        Poly::random_monic(deg, &f, &mut rng)
                    };
                    for b in 1..=5 {
                        assert_eq!(
                            poly.is_smooth_staged(b, &f),
                            poly.is_smooth(b, &f),
                            "field={} deg={deg} b={b}",
                            f.name()
                        );
                    }
                }
            }
        }
    }
}
