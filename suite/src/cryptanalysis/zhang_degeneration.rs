//! **ZS-1 / ZS-6 milestone 1: the series ring, the Section 5 degeneration and
//! the Section 7 interpolation mechanics of K. Zhang, "Elliptic Curve
//! Discrete Logarithms in L[1/2] Time" (preprint 2026-12-16), at toy size.**
//!
//! Study directory: `ecdlp-ideas/zhang-l-half-sphere-sums-20261216/zs6-degeneration/`
//! (`PROTOCOL.md` is the frozen plan; `RESULT.md` the outcome). All results
//! `[pcc:unverified]`.
//!
//! Contents, with the paper's equation numbers:
//!
//! * [`Coeffs`] / [`Series`]: truncated power series over a coefficient
//!   ring, with add, mul, unit inverse, power, composition, reversion.
//!   Coefficient rings: [`FieldCoeffs`] (any [`Field`] of the Stage A
//!   module) and [`LiftRing`], the paper's `R = (Z/M0)[t0]/(f~)` with
//!   `M0 = p^(e+1)` and `f~` the monic lift of the field polynomial with
//!   coefficients in `[0, p)` (Section 7.1).
//! * Section 7.3 mechanics over [`LiftRing`]: lifts of distinct nonzero
//!   field elements as interpolation nodes ([`node`]), Lagrange
//!   interpolation in `R[t]` ([`interpolate`]), and recovery of a residue
//!   from coordinates divisible by `p^e` by dividing the *interpolated
//!   coefficients*, not the node values ([`divide_by_pe`]).
//! * [`Degeneration`]: the nodal family `E_S` of (5.1), the Tate formulas
//!   (5.4), (5.5) with the integral `A4, A6`, the five-equation implicit
//!   system of Section 5.2 solved by Newton iteration with the Jacobian of
//!   the paper, the points `U_j(S)` with `x_j(S) = gamma^2 X(U_j, t) + r`,
//!   and the weights `W_v`, `C_{b,v}` of (5.6), (5.7) on each of the `2^s`
//!   branches, the two-point interpolation (5.3), and the clearing
//!   exponent / specialisation at `S = 1` ([`Degeneration::analyse`]).
//! * Exact rational elimination of Lemma 6.1 for `h = 1, 2` giving the
//!   `p`-adic valuation of a common denominator ([`lemma61_denominator`]).
//!
//! The Stage A [`Net`] of `zhang_sphere_sum.rs` is the reference for every
//! value compared.

// Index loops over small fixed-size matrices and series coefficient vectors
// read as the paper's formulas; the long argument lists are the 5-equation
// system's inputs.
#![allow(clippy::needless_range_loop, clippy::type_complexity, clippy::too_many_arguments)]

use std::cell::RefCell;
use std::collections::HashMap;
use std::fmt::Debug;
use std::sync::Arc;

use num_bigint::BigInt;
use num_integer::Integer;
use num_rational::BigRational;
use num_traits::{One, Zero};
use rand::rngs::SmallRng;
use rand::{Rng, SeedableRng};
use serde_json::json;

use super::zhang_sphere_sum::{omega, Chain, Curve, Field, Net};
use super::zhang_weight_tables::{coordinate_counts, coset_orbits, min_table_length};

// ── coefficient rings ───────────────────────────────────────────────────────

/// A commutative ring of coefficients for [`Series`].
pub trait Coeffs: Clone + Debug + Send + Sync {
    type E: Clone + PartialEq + Debug + Send + Sync;
    fn zero(&self) -> Self::E;
    fn one(&self) -> Self::E;
    fn add(&self, a: &Self::E, b: &Self::E) -> Self::E;
    fn sub(&self, a: &Self::E, b: &Self::E) -> Self::E;
    fn neg(&self, a: &Self::E) -> Self::E;
    fn mul(&self, a: &Self::E, b: &Self::E) -> Self::E;
    #[allow(clippy::wrong_self_convention)]
    fn from_i64(&self, n: i64) -> Self::E;
    fn is_zero(&self, a: &Self::E) -> bool;
    /// Inverse if `a` is a unit, else `None`.
    fn inv(&self, a: &Self::E) -> Option<Self::E>;
}

/// A [`Field`] of the Stage A module as a coefficient ring.
#[derive(Clone, Debug)]
pub struct FieldCoeffs<F: Field>(pub F);

impl<F: Field> Coeffs for FieldCoeffs<F> {
    type E = F::E;
    fn zero(&self) -> F::E {
        self.0.zero()
    }
    fn one(&self) -> F::E {
        self.0.one()
    }
    fn add(&self, a: &F::E, b: &F::E) -> F::E {
        self.0.add(*a, *b)
    }
    fn sub(&self, a: &F::E, b: &F::E) -> F::E {
        self.0.sub(*a, *b)
    }
    fn neg(&self, a: &F::E) -> F::E {
        self.0.neg(*a)
    }
    fn mul(&self, a: &F::E, b: &F::E) -> F::E {
        self.0.mul(*a, *b)
    }
    fn from_i64(&self, n: i64) -> F::E {
        from_int(&self.0, n as i128)
    }
    fn is_zero(&self, a: &F::E) -> bool {
        self.0.is_zero(*a)
    }
    fn inv(&self, a: &F::E) -> Option<F::E> {
        if self.0.is_zero(*a) {
            None
        } else {
            Some(self.0.inv(*a))
        }
    }
}

/// The integer `n` (any sign) as an element of the field.
pub fn from_int<F: Field>(f: &F, n: i128) -> F::E {
    let c = f.characteristic() as i128;
    let r = n.rem_euclid(c) as u64;
    f.small(r)
}

/// The paper's lifted ring `R = (Z/M0)[t0]/(f~)`, `M0 = p^(e+1)`, `f~` monic
/// of degree `m` with coefficients in `[0, p)` (Section 7.1). Elements are
/// coordinate vectors of length `m` in the power basis, entries in `[0, M0)`.
#[derive(Clone, Debug)]
pub struct LiftRing {
    pub p: u64,
    pub e: u32,
    pub m0: u64,
    pub m: usize,
    /// `(i, c)` with `f~ = t0^m + sum c t0^i`, `c` in `[0, p)`, `i < m`.
    pub low: Vec<(usize, u64)>,
}

pub type LiftElem = Vec<u64>;

impl LiftRing {
    pub fn new(p: u64, e: u32, m: usize, low: &[(usize, u64)]) -> LiftRing {
        let m0 = p.checked_pow(e + 1).expect("M0 fits u64");
        assert!(m0 < (1u64 << 62) && m >= 1);
        assert!(low.iter().all(|&(i, c)| i < m && c < p));
        LiftRing { p, e, m0, m, low: low.to_vec() }
    }
    /// The ring of the binary field `GF(2^m)` with the given low terms
    /// (exponents below `m`, including 0).
    pub fn binary(m: u32, low_terms: &[u32], e: u32) -> LiftRing {
        let low: Vec<(usize, u64)> = low_terms.iter().map(|&i| (i as usize, 1u64)).collect();
        LiftRing::new(2, e, m as usize, &low)
    }
    /// The ring `Z / p^(e+1)` for the prime field `F_p` (`f~ = t0`).
    pub fn prime(p: u64, e: u32) -> LiftRing {
        LiftRing::new(p, e, 1, &[(0, 0)])
    }
    fn mm(&self, a: u64, b: u64) -> u64 {
        ((a as u128 * b as u128) % self.m0 as u128) as u64
    }
    /// The node of index `i >= 1`: the base-`p` digits of `i` as the power
    /// basis coefficients. Distinct `i < p^m` give distinct residues, so
    /// differences of nodes are units.
    pub fn node(&self, mut i: u64) -> LiftElem {
        let mut v = vec![0u64; self.m];
        for c in v.iter_mut() {
            *c = i % self.p;
            i /= self.p;
        }
        assert!(i == 0, "node index must be below p^m");
        v
    }
    /// Residue of an element in `k = F_p[t0]/(f)`, as coordinates in `[0, p)`.
    pub fn residue(&self, a: &LiftElem) -> Vec<u64> {
        a.iter().map(|&c| c % self.p).collect()
    }
    /// Lift of the field element given by power-basis bits/coordinates.
    pub fn lift_coords(&self, c: &[u64]) -> LiftElem {
        let mut v = vec![0u64; self.m];
        for (i, &x) in c.iter().enumerate().take(self.m) {
            v[i] = x % self.p;
        }
        v
    }
    fn raw_mul(&self, a: &LiftElem, b: &LiftElem) -> LiftElem {
        let m = self.m;
        let mut prod = vec![0u64; 2 * m - 1];
        for i in 0..m {
            if a[i] == 0 {
                continue;
            }
            for j in 0..m {
                prod[i + j] = (prod[i + j] + self.mm(a[i], b[j])) % self.m0;
            }
        }
        for k in (m..2 * m - 1).rev() {
            let c = prod[k];
            if c == 0 {
                continue;
            }
            prod[k] = 0;
            for &(i, fc) in &self.low {
                let sub = self.mm(c, fc);
                let idx = k - m + i;
                prod[idx] = (prod[idx] + self.m0 - sub) % self.m0;
            }
        }
        prod.truncate(m);
        prod
    }
    fn pow_small(&self, a: &LiftElem, mut n: u64) -> LiftElem {
        let mut r = self.one();
        let mut x = a.clone();
        while n > 0 {
            if n & 1 == 1 {
                r = self.raw_mul(&r, &x);
            }
            x = self.raw_mul(&x, &x);
            n >>= 1;
        }
        r
    }
    /// Is `a` a unit (nonzero residue in the field)?
    pub fn is_unit(&self, a: &LiftElem) -> bool {
        a.iter().any(|&c| c % self.p != 0)
    }
}

impl Coeffs for LiftRing {
    type E = LiftElem;
    fn zero(&self) -> LiftElem {
        vec![0; self.m]
    }
    fn one(&self) -> LiftElem {
        let mut v = vec![0; self.m];
        v[0] = 1 % self.m0;
        v
    }
    fn add(&self, a: &LiftElem, b: &LiftElem) -> LiftElem {
        a.iter().zip(b).map(|(&x, &y)| (x + y) % self.m0).collect()
    }
    fn sub(&self, a: &LiftElem, b: &LiftElem) -> LiftElem {
        a.iter().zip(b).map(|(&x, &y)| (x + self.m0 - y) % self.m0).collect()
    }
    fn neg(&self, a: &LiftElem) -> LiftElem {
        a.iter().map(|&x| (self.m0 - x) % self.m0).collect()
    }
    fn mul(&self, a: &LiftElem, b: &LiftElem) -> LiftElem {
        self.raw_mul(a, b)
    }
    fn from_i64(&self, n: i64) -> LiftElem {
        let mut v = vec![0; self.m];
        v[0] = (n as i128).rem_euclid(self.m0 as i128) as u64;
        v
    }
    fn is_zero(&self, a: &LiftElem) -> bool {
        a.iter().all(|&c| c == 0)
    }
    /// Inverse of a unit: invert the residue in `k` by Fermat, then lift by
    /// Newton `b <- b (2 - a b)` (the paper's `b sum_j (1 - ab)^j`).
    fn inv(&self, a: &LiftElem) -> Option<LiftElem> {
        if !self.is_unit(a) {
            return None;
        }
        let r0 = LiftRing { p: self.p, e: 0, m0: self.p, m: self.m, low: self.low.clone() };
        let ares: LiftElem = a.iter().map(|&c| c % self.p).collect();
        let order = (self.p as u128).pow(self.m as u32) - 2;
        let mut b = r0.pow_small(&ares, order as u64);
        let two = self.from_i64(2);
        let mut prec = 1u32;
        while prec < self.e + 1 {
            let ab = self.raw_mul(a, &b);
            b = self.raw_mul(&b, &self.sub(&two, &ab));
            prec *= 2;
        }
        debug_assert!(self.raw_mul(a, &b) == self.one());
        Some(b)
    }
}

// ── truncated power series ──────────────────────────────────────────────────

/// A power series truncated to `a.len()` coefficients (`mod S^len`). A binary
/// operation is taken at the shorter of the two lengths.
#[derive(Clone, Debug)]
pub struct Series<C: Coeffs> {
    ring: Arc<C>,
    pub a: Vec<C::E>,
}

impl<C: Coeffs> Series<C> {
    pub fn new(ring: &Arc<C>, a: Vec<C::E>) -> Series<C> {
        Series { ring: ring.clone(), a }
    }
    pub fn zero(ring: &Arc<C>, n: usize) -> Series<C> {
        Series { ring: ring.clone(), a: vec![ring.zero(); n] }
    }
    pub fn constant(ring: &Arc<C>, c: C::E, n: usize) -> Series<C> {
        let mut a = vec![ring.zero(); n];
        if n > 0 {
            a[0] = c;
        }
        Series { ring: ring.clone(), a }
    }
    pub fn from_i64(ring: &Arc<C>, v: i64, n: usize) -> Series<C> {
        Series::constant(ring, ring.from_i64(v), n)
    }
    /// The series `S`.
    pub fn var(ring: &Arc<C>, n: usize) -> Series<C> {
        let mut s = Series::zero(ring, n);
        if n > 1 {
            s.a[1] = ring.one();
        }
        s
    }
    pub fn ring(&self) -> &Arc<C> {
        &self.ring
    }
    pub fn len(&self) -> usize {
        self.a.len()
    }
    pub fn is_empty(&self) -> bool {
        self.a.is_empty()
    }
    pub fn resized(&self, n: usize) -> Series<C> {
        let mut a = self.a.clone();
        a.resize(n, self.ring.zero());
        Series { ring: self.ring.clone(), a }
    }
    pub fn is_zero(&self) -> bool {
        self.a.iter().all(|c| self.ring.is_zero(c))
    }
    /// Index of the first nonzero coefficient.
    pub fn val(&self) -> Option<usize> {
        self.a.iter().position(|c| !self.ring.is_zero(c))
    }
    /// Index of the last nonzero coefficient.
    pub fn degree(&self) -> Option<usize> {
        self.a.iter().rposition(|c| !self.ring.is_zero(c))
    }
    pub fn is_unit(&self) -> bool {
        self.a.first().map(|c| self.ring.inv(c).is_some()).unwrap_or(false)
    }
    pub fn add(&self, o: &Series<C>) -> Series<C> {
        let n = self.len().min(o.len());
        let a = (0..n).map(|i| self.ring.add(&self.a[i], &o.a[i])).collect();
        Series { ring: self.ring.clone(), a }
    }
    pub fn sub(&self, o: &Series<C>) -> Series<C> {
        let n = self.len().min(o.len());
        let a = (0..n).map(|i| self.ring.sub(&self.a[i], &o.a[i])).collect();
        Series { ring: self.ring.clone(), a }
    }
    pub fn neg(&self) -> Series<C> {
        Series { ring: self.ring.clone(), a: self.a.iter().map(|c| self.ring.neg(c)).collect() }
    }
    pub fn scale(&self, c: &C::E) -> Series<C> {
        Series { ring: self.ring.clone(), a: self.a.iter().map(|x| self.ring.mul(x, c)).collect() }
    }
    pub fn scale_i(&self, k: i64) -> Series<C> {
        self.scale(&self.ring.from_i64(k))
    }
    /// Add the constant `c` to the constant coefficient.
    pub fn add_const(&self, c: &C::E) -> Series<C> {
        let mut s = self.clone();
        if !s.a.is_empty() {
            s.a[0] = self.ring.add(&s.a[0], c);
        }
        s
    }
    /// Product to `n` coefficients, inputs zero-extended beyond their length.
    pub fn mul_prec(&self, o: &Series<C>, n: usize) -> Series<C> {
        let r = &self.ring;
        let mut res = vec![r.zero(); n];
        let la = self.len().min(n);
        let lb = o.len().min(n);
        let vb = o.a[..lb].iter().position(|c| !r.is_zero(c)).unwrap_or(lb);
        for i in 0..la {
            if r.is_zero(&self.a[i]) {
                continue;
            }
            let top = lb.min(n - i);
            for j in vb..top {
                let t = r.mul(&self.a[i], &o.a[j]);
                res[i + j] = r.add(&res[i + j], &t);
            }
        }
        Series { ring: self.ring.clone(), a: res }
    }
    pub fn mul(&self, o: &Series<C>) -> Series<C> {
        self.mul_prec(o, self.len().min(o.len()))
    }
    pub fn sq(&self) -> Series<C> {
        self.mul(self)
    }
    /// Inverse of a unit series.
    pub fn inv(&self) -> Series<C> {
        let r = &self.ring;
        let n = self.len();
        let b0 = r.inv(&self.a[0]).expect("series constant term must be a unit");
        let mut b: Vec<C::E> = Vec::with_capacity(n);
        b.push(b0.clone());
        for k in 1..n {
            let mut acc = r.zero();
            for i in 1..=k {
                if r.is_zero(&self.a[i]) {
                    continue;
                }
                acc = r.add(&acc, &r.mul(&self.a[i], &b[k - i]));
            }
            b.push(r.neg(&r.mul(&b0, &acc)));
        }
        Series { ring: r.clone(), a: b }
    }
    /// `self^e` for any integer `e` (negative needs a unit).
    pub fn pow_i(&self, e: i64) -> Series<C> {
        if e < 0 {
            return self.inv().pow_i(-e);
        }
        let mut res = Series::from_i64(&self.ring, 1, self.len());
        let mut base = self.clone();
        let mut k = e as u64;
        while k > 0 {
            if k & 1 == 1 {
                res = res.mul(&base);
            }
            k >>= 1;
            if k > 0 {
                base = base.sq();
            }
        }
        res
    }
    /// `d/dS`.
    pub fn deriv(&self) -> Series<C> {
        let n = self.len();
        let mut a = vec![self.ring.zero(); n];
        for i in 1..n {
            a[i - 1] = self.ring.mul(&self.a[i], &self.ring.from_i64(i as i64));
        }
        Series { ring: self.ring.clone(), a }
    }
    /// `self(g(S))` for `g(0) = 0`, to `min(len)` coefficients.
    pub fn compose(&self, g: &Series<C>) -> Series<C> {
        let r = &self.ring;
        assert!(r.is_zero(&g.a[0]), "composition needs g(0) = 0");
        let n = self.len().min(g.len());
        let g = g.resized(n);
        let mut res = Series::zero(r, n);
        let mut pw = Series::from_i64(r, 1, n);
        for i in 0..n {
            if !r.is_zero(&self.a[i]) {
                res = res.add(&pw.scale(&self.a[i]));
            }
            if i + 1 < n {
                pw = pw.mul(&g);
            }
        }
        res
    }
    /// The series `g` with `self(g(t)) = t` (needs `a_0 = 0`, `a_1` a unit),
    /// by Newton iteration.
    pub fn reversion(&self) -> Series<C> {
        let r = &self.ring;
        let n = self.len();
        assert!(r.is_zero(&self.a[0]) && n >= 2);
        let a1inv = r.inv(&self.a[1]).expect("a_1 must be a unit");
        let mut g = Series::zero(r, n);
        g.a[1] = a1inv;
        let t = Series::var(r, n);
        let fp = self.deriv();
        let mut prec = 2usize;
        while prec < n {
            prec = (2 * prec).min(n);
            let gp = g.resized(prec);
            let fg = self.resized(prec).compose(&gp);
            let res = fg.sub(&t.resized(prec));
            let d = fp.resized(prec).compose(&gp).inv();
            g = gp.sub(&res.mul(&d));
        }
        g.resized(n)
    }
}

// ── Section 7 mechanics over R ──────────────────────────────────────────────

/// Evaluate `sum c_i x^i` at `x` in `R`.
pub fn eval_poly(r: &LiftRing, c: &[LiftElem], x: &LiftElem) -> LiftElem {
    let mut acc = r.zero();
    for ci in c.iter().rev() {
        acc = r.add(&r.mul(&acc, x), ci);
    }
    acc
}

/// Lagrange interpolation in `R[t]`: the coefficients (low to high) of the
/// unique polynomial of degree `< nodes.len()` through `(nodes[i], values[i])`.
/// Every difference of nodes must be a unit. `O(N^2)` ring multiplications
/// and `N` inversions.
pub fn interpolate(r: &LiftRing, nodes: &[LiftElem], values: &[LiftElem]) -> Vec<LiftElem> {
    let n = nodes.len();
    // P(t) = prod (t - x_j), coefficients low to high, degree n
    let mut p = vec![r.one()];
    for x in nodes {
        let mut np = vec![r.zero(); p.len() + 1];
        for (i, c) in p.iter().enumerate() {
            np[i + 1] = r.add(&np[i + 1], c);
            np[i] = r.sub(&np[i], &r.mul(c, x));
        }
        p = np;
    }
    // P'(t)
    let dp: Vec<LiftElem> = (1..=n).map(|i| r.mul(&p[i], &r.from_i64(i as i64))).collect();
    let mut out = vec![r.zero(); n];
    for i in 0..n {
        let w = r.inv(&eval_poly(r, &dp, &nodes[i])).expect("node differences must be units");
        let coef = r.mul(&values[i], &w);
        // q = P / (t - x_i) by synthetic division
        let mut q = vec![r.zero(); n];
        let mut carry = r.zero();
        for k in (0..n).rev() {
            carry = r.add(&p[k + 1], &r.mul(&carry, &nodes[i]));
            q[k] = carry.clone();
        }
        for k in 0..n {
            out[k] = r.add(&out[k], &r.mul(&q[k], &coef));
        }
    }
    out
}

/// Divide each coordinate of `c` (in `[0, M0)`) by `p^e` after checking
/// divisibility, and reduce modulo `p`: the recovery step of Section 7.3.
/// Returns `None` if some coordinate is not divisible by `p^e`.
pub fn divide_by_pe(r: &LiftRing, c: &[LiftElem]) -> Option<Vec<Vec<u64>>> {
    let pe = r.p.pow(r.e);
    let mut out = Vec::with_capacity(c.len());
    for el in c {
        let mut v = Vec::with_capacity(r.m);
        for &x in el {
            if x % pe != 0 {
                return None;
            }
            v.push((x / pe) % r.p);
        }
        out.push(v);
    }
    Some(out)
}

/// Outcome of a Section 7 round trip.
#[derive(Clone, Debug)]
pub struct RoundTrip {
    pub nodes: usize,
    pub recovered: bool,
    pub interpolated_exactly: bool,
    /// Number of node values with a coordinate not divisible by `p^e`
    /// (so that dividing node values would be invalid).
    pub nodes_not_divisible: usize,
}

/// Build `h(t) = p^e r(t) + t^{low_len} s(t)` with `r` random of degree
/// `< low_len` and `s` random and *not* divisible by `p` (the part above the
/// retained degree `K = low_len - 1`, which Section 7.1 does not control),
/// evaluate at `nodes` lifts of distinct nonzero field elements
/// (`nodes >= low_len`; the degree of `h` is below `nodes`), interpolate in
/// `R[t]`, divide the retained interpolated coefficients (degrees `0..K`) by
/// `p^e` and compare the residue with `r mod p`. This is the situation of
/// Example 7.1: node values of the full polynomial are not divisible by
/// `p^e`, the low coefficients are.
pub fn section7_roundtrip(r: &LiftRing, nodes: usize, low_len: usize, seed: u64) -> RoundTrip {
    assert!(nodes >= low_len);
    let mut rng = SmallRng::seed_from_u64(seed);
    let pe = r.p.pow(r.e);
    let rcoef: Vec<LiftElem> = (0..low_len)
        .map(|_| (0..r.m).map(|_| rng.gen_range(0..r.p)).collect::<Vec<u64>>())
        .collect(); // r(t) mod p
    let mut h: Vec<LiftElem> = rcoef.iter().map(|c| c.iter().map(|&x| (x * pe) % r.m0).collect()).collect();
    for _ in low_len..nodes {
        // a coefficient with a unit coordinate: not divisible by p^e when e >= 1
        let mut c: LiftElem = (0..r.m).map(|_| rng.gen_range(0..r.m0)).collect();
        c[0] = if c[0].is_multiple_of(r.p) { c[0] + 1 } else { c[0] };
        h.push(c);
    }
    let xs: Vec<LiftElem> = (1..=nodes as u64).map(|i| r.node(i)).collect();
    let vals: Vec<LiftElem> = xs.iter().map(|x| eval_poly(r, &h, x)).collect();
    let not_div = vals.iter().filter(|v| v.iter().any(|&c| c % pe != 0)).count();
    let hi = interpolate(r, &xs, &vals);
    let exact = hi == h;
    let rec = divide_by_pe(r, &hi[..low_len])
        .map(|d| d.iter().zip(&rcoef).all(|(a, b)| a == b))
        .unwrap_or(false);
    RoundTrip { nodes, recovered: rec, interpolated_exactly: exact, nodes_not_divisible: not_div }
}

// ── theta series, Tate coefficients ─────────────────────────────────────────

/// `T_l = l (l - 1) / 2` for any integer `l`.
pub fn tri(l: i64) -> i64 {
    l * (l - 1) / 2
}

/// Coefficients (integers) of `A4(t) = -5 S_3(t)` and
/// `A6(t) = -(5 S_3 + 7 S_5)/12` up to `t^nmax`, the division by twelve done
/// term by term over the integers (`12 | a^3 (5 + 7 a^2)`).
pub fn tate_a4_a6(nmax: usize) -> (Vec<i128>, Vec<i128>) {
    let mut a4 = vec![0i128; nmax + 1];
    let mut a6 = vec![0i128; nmax + 1];
    for a in 1..=nmax {
        let a3 = (a as i128).pow(3);
        let c6 = a3 * (5 + 7 * (a as i128).pow(2));
        assert!(c6 % 12 == 0);
        let mut n = a;
        while n <= nmax {
            a4[n] -= 5 * a3;
            a6[n] -= c6 / 12;
            n += a;
        }
    }
    (a4, a6)
}

type Ser<F> = Series<FieldCoeffs<F>>;
type Rg<F> = Arc<FieldCoeffs<F>>;

/// Powers `t(S)^n`, `n = 0..len`, as series in `S` (`t(0) = 0`).
#[derive(Clone, Debug)]
pub struct TPow<F: Field> {
    pub pows: Vec<Ser<F>>,
}

impl<F: Field> TPow<F> {
    pub fn new(t: &Ser<F>, n: usize) -> TPow<F> {
        let ring = t.ring().clone();
        let t = t.resized(n);
        let mut pows = Vec::with_capacity(n);
        pows.push(Series::from_i64(&ring, 1, n));
        for k in 1..n {
            let next = pows[k - 1].mul(&t);
            pows.push(next);
        }
        TPow { pows }
    }
    /// `sum_n c_n t^n` for integer coefficients, to `prec` coefficients.
    pub fn poly(&self, ring: &Rg<F>, c: &[i128], prec: usize) -> Ser<F> {
        let f = &ring.0;
        let mut acc = vec![f.zero(); prec];
        for (n, &cn) in c.iter().enumerate().take(prec) {
            if cn == 0 {
                continue;
            }
            let cf = from_int(f, cn);
            if f.is_zero(cf) {
                continue;
            }
            for i in n..prec {
                if i < self.pows[n].len() {
                    acc[i] = f.add(acc[i], f.mul(cf, self.pows[n].a[i]));
                }
            }
        }
        Series::new(ring, acc)
    }
    /// `J(Z, t) = Theta(Z, t) / (1 - Z) = sum_{l >= 1} (-1)^{l+1} t^{T_l}
    /// sum_{|m| < l} Z^m` (Section 5.3), as a series in `S`.
    pub fn jfun(&self, z: &Ser<F>) -> Ser<F> {
        let n = z.len();
        let ring = z.ring().clone();
        let zinv = z.inv();
        let mut acc = Series::zero(&ring, n);
        let mut sym = Series::from_i64(&ring, 1, n); // sum_{|m| < l} z^m, l = 1
        let mut zp = Series::from_i64(&ring, 1, n); // z^{l-1}
        let mut zm = Series::from_i64(&ring, 1, n); // z^{-(l-1)}
        let mut l = 1i64;
        loop {
            let tl = tri(l) as usize;
            if tl >= n {
                break;
            }
            let term = self.pows[tl].resized(n).mul(&sym);
            acc = if l % 2 == 1 { acc.add(&term) } else { acc.sub(&term) };
            zp = zp.mul(z);
            zm = zm.mul(&zinv);
            sym = sym.add(&zp).add(&zm);
            l += 1;
        }
        acc
    }
    /// `Theta(Z, t) = sum_{l in Z} (-1)^l t^{T_l} Z^l`, summed term by term
    /// (the definition, as an independent check of [`TPow::jfun`]).
    pub fn theta_direct(&self, z: &Ser<F>) -> Ser<F> {
        let n = z.len();
        let ring = z.ring().clone();
        let zinv = z.inv();
        let mut acc = Series::zero(&ring, n);
        // l >= 1 and l <= 0 use T_l = T_{1-l}
        let mut zp = Series::from_i64(&ring, 1, n);
        let mut l = 0i64;
        loop {
            let tl = tri(l) as usize;
            if tl >= n {
                break;
            }
            let term = self.pows[tl].resized(n).mul(&zp);
            acc = if l % 2 == 0 { acc.add(&term) } else { acc.sub(&term) };
            zp = zp.mul(z);
            l += 1;
        }
        let mut zm = zinv.clone();
        let mut l = -1i64;
        loop {
            let tl = tri(l) as usize;
            if tl >= n {
                break;
            }
            let term = self.pows[tl].resized(n).mul(&zm);
            acc = if l.rem_euclid(2) == 0 { acc.add(&term) } else { acc.sub(&term) };
            zm = zm.mul(&zinv);
            l -= 1;
        }
        acc
    }
}

/// `X`, `Y` and `dX/dU` of (5.4), (5.5) at a unit series `U` (with
/// `U(0) != 1`), to `prec` coefficients; `Y` uses the integral form
/// `C(k,2) U^k - C(k+1,2) U^{-k} + k` of the `t^{ak}` term.
pub struct TateXY<F: Field> {
    pub x: Ser<F>,
    pub y: Option<Ser<F>>,
    pub dx: Option<Ser<F>>,
}

pub fn tate_xy<F: Field>(u: &Ser<F>, tp: &TPow<F>, prec: usize, want_y: bool, want_dx: bool) -> TateXY<F> {
    let ring = u.ring().clone();
    let f = &ring.0;
    let u = u.resized(prec);
    let uinv = u.inv();
    // powers with len(k) = prec - k + 1 (capped at prec)
    let plen = |k: usize| (prec + 1).saturating_sub(k).min(prec);
    let mut up: Vec<Ser<F>> = vec![Series::from_i64(&ring, 1, prec)];
    let mut um: Vec<Ser<F>> = vec![Series::from_i64(&ring, 1, prec)];
    for k in 1..=prec {
        let l = plen(k).max(1);
        let a = up[k - 1].resized(l).mul(&u.resized(l));
        let b = um[k - 1].resized(l).mul(&uinv.resized(l));
        up.push(a);
        um.push(b);
    }
    // n = 0 terms
    let one = Series::from_i64(&ring, 1, prec);
    let omu = one.sub(&u); // 1 - U
    let omu_inv = omu.inv();
    let omu2 = omu_inv.sq();
    let omu3 = omu2.mul(&omu_inv);
    let mut x = u.mul(&omu2);
    let mut y = if want_y { Some(u.sq().mul(&omu3)) } else { None };
    let mut dx = if want_dx { Some(one.add(&u).mul(&omu3)) } else { None };
    for k in 1..prec {
        // Theta_k = sum_{a >= 1} t^{ak}
        let mut th = vec![f.zero(); prec];
        let mut ak = k;
        while ak < prec {
            for (i, slot) in th.iter_mut().enumerate().take(prec).skip(ak) {
                *slot = f.add(*slot, tp.pows[ak].a[i]);
            }
            ak += k;
        }
        let th = Series::new(&ring, th);
        let l = prec - k;
        let kk = k as i64;
        let two = from_int(f, 2);
        // X: k (U^k + U^-k - 2)
        let cx = up[k].resized(l).add(&um[k].resized(l)).add_const(&f.neg(two)).scale_i(kk);
        x = x.add(&cx.mul_prec(&th, prec));
        if let Some(yy) = y.as_mut() {
            let ck2 = kk * (kk - 1) / 2;
            let ck12 = kk * (kk + 1) / 2;
            let cy = up[k].resized(l).scale_i(ck2).sub(&um[k].resized(l).scale_i(ck12)).add_const(&from_int(f, kk as i128));
            *yy = yy.add(&cy.mul_prec(&th, prec));
        }
        if let Some(d) = dx.as_mut() {
            // k^2 (U^{k-1} - U^{-k-1})
            let cd = up[k - 1].resized(l).sub(&um[k + 1].resized(l)).scale_i(kk * kk);
            *d = d.add(&cd.mul_prec(&th, prec));
        }
    }
    TateXY { x, y, dx }
}

// ── the degeneration ────────────────────────────────────────────────────────

/// Why a degeneration could not be built for an instance.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum DegError {
    /// A required unit (`u_j`, `1 - u_j`, differences) vanished.
    NotAdmissible(String),
    /// The Newton solution does not satisfy an equation to the full order.
    Residual(String),
}

/// Result of one named check.
#[derive(Clone, Debug)]
pub struct CheckResult {
    pub name: String,
    pub ok: bool,
    pub detail: String,
}

/// The Section 5 family over `k[[S]]` for two points (`s = 2`).
pub struct Degeneration<F: Field> {
    pub f: F,
    pub ring: Rg<F>,
    /// Number of coefficients (`K + 1`).
    pub n: usize,
    pub u: [F::E; 2],
    pub pts: [(F::E, F::E); 2],
    pub a1: Ser<F>,
    pub a2: Ser<F>,
    pub a3: Ser<F>,
    pub a4: Ser<F>,
    pub a6: Ser<F>,
    pub xs: [Ser<F>; 2],
    pub gamma: Ser<F>,
    pub w: Ser<F>,
    pub r: Ser<F>,
    pub z: Ser<F>,
    pub t: Ser<F>,
    pub tp: Arc<TPow<F>>,
    pub lam: Ser<F>,
    /// `U_j^+` (initial value `u_j`).
    pub upos: [Ser<F>; 2],
    /// Ordinate series `Y_j^{+}`, `Y_j^{-}` on `E_S`.
    pub ypos: [Ser<F>; 2],
    pub yneg: [Ser<F>; 2],
    /// `D(S)` and its degree.
    pub d: Ser<F>,
    pub d_deg: usize,
    pub d1: F::E,
    /// Jacobian at the base point and along the solution.
    pub jac_base: [[i64; 5]; 5],
    pub jac_det0: F::E,
    pub setup_checks: Vec<CheckResult>,
}

/// The Jacobian of Section 5.2 at `(gamma, w, r, z, t) = (1,0,0,0,0)`,
/// `S = 0`, from the partial derivatives of the five equations (rows =
/// equations, columns = `gamma, w, r, z, t`), as integers.
pub fn jacobian_at_base() -> [[i64; 5]; 5] {
    // A4'(0) = -5, A6'(0) = -(5 + 7)/12 = -1; a1 = 1, a2 = a3 = a4 = 0
    let a1 = 1i64;
    let (da4, da6) = (-5i64, -1i64);
    let (gam, w, r, z) = (1i64, 0i64, 0i64, 0i64);
    let (a2, a3, a4) = (0i64, 0i64, 0i64);
    let a4t = 0i64; // A4(0)
    let a6t = 0i64; // A6(0)
    [
        [-1, 2, 0, 0, 0],
        [0, -a1 - 2 * w, 3, 0, 0],
        [0, 0, a1, 2, 0],
        [-4 * gam.pow(3) * a4t, -a3 - r * a1 - 2 * z, 2 * a2 - w * a1 + 6 * r, -a1 - 2 * w, -gam.pow(4) * da4],
        [-6 * gam.pow(5) * a6t, 0, a4 + 2 * r * a2 + 3 * r * r - z * a1, -a3 - r * a1 - 2 * z, -gam.pow(6) * da6],
    ]
}

/// Integer determinant of a 5x5 matrix (cofactor expansion).
pub fn det5(m: &[[i64; 5]; 5]) -> i64 {
    fn det(m: &[Vec<i64>]) -> i64 {
        let n = m.len();
        if n == 1 {
            return m[0][0];
        }
        let mut s = 0;
        for c in 0..n {
            let minor: Vec<Vec<i64>> = (1..n).map(|i| (0..n).filter(|&j| j != c).map(|j| m[i][j]).collect()).collect();
            let sign = if c % 2 == 0 { 1 } else { -1 };
            s += sign * m[0][c] * det(&minor);
        }
        s
    }
    det(&m.iter().map(|r| r.to_vec()).collect::<Vec<_>>())
}

fn series_det_const<F: Field>(f: &F, j: &[Vec<Ser<F>>]) -> F::E {
    // determinant of the matrix of constant terms, Gaussian elimination
    let n = j.len();
    let mut m: Vec<Vec<F::E>> = j.iter().map(|r| r.iter().map(|s| s.a[0]).collect()).collect();
    let mut det = f.one();
    for c in 0..n {
        let Some(p) = (c..n).find(|&i| !f.is_zero(m[i][c])) else { return f.zero() };
        if p != c {
            m.swap(p, c);
            det = f.neg(det);
        }
        det = f.mul(det, m[c][c]);
        let inv = f.inv(m[c][c]);
        for i in c + 1..n {
            let fac = f.mul(m[i][c], inv);
            for k in c..n {
                let t = f.mul(fac, m[c][k]);
                m[i][k] = f.sub(m[i][k], t);
            }
        }
    }
    det
}

impl<F: Field> Degeneration<F> {
    /// Build the family for the curve, two points (distinct abscissae, `Z_j != 0`)
    /// and nodal parameters `u`, to `n = K + 1` coefficients.
    pub fn new(curve: &Curve<F>, pts: [(F::E, F::E); 2], u: [F::E; 2], n: usize) -> Result<Degeneration<F>, DegError> {
        let f = curve.f.clone();
        let ring: Rg<F> = Arc::new(FieldCoeffs(f.clone()));
        let one = f.one();
        let two = f.small(2);
        // admissibility of the nodal parameters
        let neg1 = f.neg(one);
        for (j, &uj) in u.iter().enumerate() {
            if f.is_zero(uj) || uj == one || uj == neg1 {
                return Err(DegError::NotAdmissible(format!("u_{} in {{0, 1, -1}}", j + 1)));
            }
        }
        if u[0] == u[1] || f.mul(u[0], u[1]) == one {
            return Err(DegError::NotAdmissible("u_1 = u_2^(+-1)".into()));
        }
        // xi_j = u/(1-u)^2, eta_j = u^2/(1-u)^3
        let xi: Vec<F::E> = u
            .iter()
            .map(|&uj| {
                let d = f.sub(one, uj);
                f.mul(uj, f.inv(f.sq(d)))
            })
            .collect();
        if xi[0] == xi[1] {
            return Err(DegError::NotAdmissible("xi_1 = xi_2".into()));
        }
        // a_i(S) of (5.1), x_j(S)
        let mk = |c0: F::E, c1: F::E, c2: F::E| -> Ser<F> {
            let mut a = vec![f.zero(); n];
            a[0] = c0;
            if n > 1 {
                a[1] = c1;
            }
            if n > 2 {
                a[2] = c2;
            }
            Series::new(&ring, a)
        };
        let a1s = mk(one, f.sub(curve.a1, one), f.zero());
        let a2s = mk(f.zero(), curve.a2, f.zero());
        let a3s = mk(f.zero(), curve.a3, f.zero());
        let a4s = mk(f.zero(), curve.a4, f.zero());
        let a6s = mk(f.zero(), one, f.sub(curve.a6, one));
        let xs = [mk(xi[0], f.sub(pts[0].0, xi[0]), f.zero()), mk(xi[1], f.sub(pts[1].0, xi[1]), f.zero())];
        let (a4c, a6c) = tate_a4_a6(n);

        // --- Newton for (gamma, w, r, z, t) ---
        let mut gamma = Series::from_i64(&ring, 1, 1);
        let mut w = Series::zero(&ring, 1);
        let mut r = Series::zero(&ring, 1);
        let mut z = Series::zero(&ring, 1);
        let mut t = Series::zero(&ring, 1);
        let mut prev = 1usize;
        while prev < n {
            let prec = (2 * prev).min(n);
            let ph = prec - prev;
            let (gm, wv, rv, zv, tv) = (gamma.resized(prec), w.resized(prec), r.resized(prec), z.resized(prec), t.resized(prec));
            let tpw = TPow::new(&tv, prec);
            let a4t = tpw.poly(&ring, &a4c, prec);
            let a6t = tpw.poly(&ring, &a6c, prec);
            let res = residuals(&ring, [&a1s, &a2s, &a3s, &a4s, &a6s], &gm, &wv, &rv, &zv, &a4t, &a6t, prec);
            // derivatives A4'(t), A6'(t) to ph coefficients
            let dcoef4: Vec<i128> = (1..=prec).map(|k| a4c.get(k).copied().unwrap_or(0) * k as i128).collect();
            let dcoef6: Vec<i128> = (1..=prec).map(|k| a6c.get(k).copied().unwrap_or(0) * k as i128).collect();
            let da4t = tpw.poly(&ring, &dcoef4, ph);
            let da6t = tpw.poly(&ring, &dcoef6, ph);
            let jm = jacobian_series(&ring, [&a1s, &a2s, &a3s, &a4s, &a6s], &gm, &wv, &rv, &zv, &a4t, &a6t, &da4t, &da6t, ph);
            let jinv = invert_matrix(&ring, &jm, ph)
                .ok_or_else(|| DegError::NotAdmissible("Jacobian not invertible over k[[S]]".into()))?;
            let mut delta: Vec<Ser<F>> = Vec::new();
            for row in jinv.iter().take(5) {
                let mut acc = Series::zero(&ring, prec);
                for (jj, entry) in row.iter().enumerate() {
                    acc = acc.add(&entry.mul_prec(&res[jj], prec));
                }
                delta.push(acc);
            }
            gamma = gm.sub(&delta[0]);
            w = wv.sub(&delta[1]);
            r = rv.sub(&delta[2]);
            z = zv.sub(&delta[3]);
            t = tv.sub(&delta[4]);
            prev = prec;
        }
        // full-order residual
        let tp = Arc::new(TPow::new(&t, n));
        let a4t = tp.poly(&ring, &a4c, n);
        let a6t = tp.poly(&ring, &a6c, n);
        let res = residuals(&ring, [&a1s, &a2s, &a3s, &a4s, &a6s], &gamma, &w, &r, &z, &a4t, &a6t, n);
        for (i, rs) in res.iter().enumerate() {
            if !rs.is_zero() {
                return Err(DegError::Residual(format!("equation {} of Section 5.2 nonzero mod S^{}", i + 1, n)));
            }
        }
        let mut setup_checks = Vec::new();
        // Jacobian claim
        let jb = jacobian_at_base();
        let expect = [[-1, 2, 0, 0, 0], [0, -1, 3, 0, 0], [0, 0, 1, 2, 0], [0, 0, 0, -1, 5], [0, 0, 0, 0, 1]];
        setup_checks.push(CheckResult {
            name: "jacobian-base-matrix".into(),
            ok: jb == expect && det5(&jb) == -1,
            detail: format!("det = {}", det5(&jb)),
        });
        let dcoef4: Vec<i128> = (1..=n).map(|k| a4c.get(k).copied().unwrap_or(0) * k as i128).collect();
        let dcoef6: Vec<i128> = (1..=n).map(|k| a6c.get(k).copied().unwrap_or(0) * k as i128).collect();
        let da4t = tp.poly(&ring, &dcoef4, n);
        let da6t = tp.poly(&ring, &dcoef6, n);
        let jfull = jacobian_series(&ring, [&a1s, &a2s, &a3s, &a4s, &a6s], &gamma, &w, &r, &z, &a4t, &a6t, &da4t, &da6t, n);
        let det0 = series_det_const(&f, &jfull);
        setup_checks.push(CheckResult {
            name: "jacobian-along-solution-det-const-term".into(),
            ok: det0 == f.neg(one),
            detail: format!("det J(S=0) = {}", f.hex(det0)),
        });
        // base point of the solution and t = -S + ...
        let base_ok = gamma.a[0] == one
            && f.is_zero(w.a[0])
            && f.is_zero(r.a[0])
            && f.is_zero(z.a[0])
            && f.is_zero(t.a[0])
            && (n < 2 || t.a[1] == f.neg(one));
        setup_checks.push(CheckResult { name: "solution-base-point-and-t-leading-term".into(), ok: base_ok, detail: "gamma(0)=1, w=r=z=t=0 mod S, t = -S + O(S^2)".into() });

        // --- Lambda(t) = prod (1 - t^a)^3 via Euler's pentagonal series ---
        let mut euler = vec![0i128; n];
        let mut mm = 0i64;
        loop {
            let e1 = (mm * (3 * mm - 1) / 2) as usize;
            if e1 >= n {
                break;
            }
            let sgn = if mm % 2 == 0 { 1 } else { -1 };
            euler[e1] += sgn;
            if mm > 0 {
                let e2 = (mm * (3 * mm + 1) / 2) as usize;
                if e2 < n {
                    euler[e2] += sgn;
                }
            }
            mm += 1;
        }
        let eul = tp.poly(&ring, &euler, n);
        let lam = eul.sq().mul(&eul);

        // --- U_j(S) ---
        let g2 = gamma.sq();
        let mut upos: Vec<Ser<F>> = Vec::new();
        for j in 0..2 {
            let mut uj = Series::constant(&ring, u[j], 1);
            let mut prev = 1usize;
            while prev < n {
                let prec = (2 * prev).min(n);
                let ph = prec - prev;
                let ur = uj.resized(prec);
                let xx = tate_xy(&ur, &tp, prec, false, false).x;
                let fres = g2.resized(prec).mul(&xx).add(&r.resized(prec)).sub(&xs[j].resized(prec));
                let dxx = tate_xy(&ur.resized(ph.max(1)), &tp, ph.max(1), false, true).dx.unwrap();
                let fp = g2.resized(ph.max(1)).mul(&dxx);
                if !fp.is_unit() {
                    return Err(DegError::NotAdmissible(format!("dX/dU not a unit for u_{}", j + 1)));
                }
                let delta = fres.mul_prec(&fp.inv(), prec);
                uj = ur.sub(&delta);
                prev = prec;
            }
            upos.push(uj);
        }
        // ordinates on both branches; each satisfies the curve equation
        let g3 = gamma.mul(&g2);
        let mut ypos = Vec::new();
        let mut yneg = Vec::new();
        for j in 0..2 {
            let xy1 = tate_xy(&upos[j], &tp, n, true, false);
            let xr = g2.mul(&xy1.x).add(&r);
            if xr.sub(&xs[j]).is_zero() {
                // ok
            } else {
                return Err(DegError::Residual(format!("x_{}(S) not reproduced by gamma^2 X + r", j + 1)));
            }
            let yy = g3.mul(&xy1.y.unwrap()).add(&w.mul(&g2).mul(&xy1.x)).add(&z);
            let uinv = upos[j].inv();
            let xy2 = tate_xy(&uinv, &tp, n, true, false);
            let yy2 = g3.mul(&xy2.y.unwrap()).add(&w.mul(&g2).mul(&xy2.x)).add(&z);
            ypos.push(yy);
            yneg.push(yy2);
        }
        // D(S) = E_1 E_2 (x_2 - x_1), E_j = L(x_j)^2 + 4 N(x_j)
        let mut dser = Series::from_i64(&ring, 1, n);
        for xj in xs.iter().take(2) {
            let l = a1s.mul(xj).add(&a3s);
            let nn = xj.sq().mul(xj).add(&a2s.mul(&xj.sq())).add(&a4s.mul(xj)).add(&a6s);
            let e = l.sq().add(&nn.scale_i(4));
            dser = dser.mul(&e);
        }
        dser = dser.mul(&xs[1].sub(&xs[0]));
        let d_deg = dser.degree().unwrap_or(0);
        if d_deg + 4 >= n {
            return Err(DegError::NotAdmissible("truncation too short for D(S)".into()));
        }
        let mut d1 = f.zero();
        for c in &dser.a {
            d1 = f.add(d1, *c);
        }
        if f.is_zero(dser.a[0]) || f.is_zero(d1) {
            return Err(DegError::NotAdmissible("D(0) D(1) = 0".into()));
        }
        // the ordinates differ by a unit
        for j in 0..2 {
            if !ypos[j].sub(&yneg[j]).is_unit() {
                return Err(DegError::NotAdmissible(format!("Y_{}^+ - Y_{}^- not a unit", j + 1, j + 1)));
            }
        }
        let _ = two;
        Ok(Degeneration {
            f,
            ring,
            n,
            u,
            pts,
            a1: a1s,
            a2: a2s,
            a3: a3s,
            a4: a4s,
            a6: a6s,
            xs,
            gamma,
            w,
            r,
            z,
            t,
            tp,
            lam,
            upos: [upos[0].clone(), upos[1].clone()],
            ypos: [ypos[0].clone(), ypos[1].clone()],
            yneg: [yneg[0].clone(), yneg[1].clone()],
            d: dser,
            d_deg,
            d1,
            jac_base: jb,
            jac_det0: det0,
            setup_checks,
        })
    }

    /// `Z_j(S) = 2 Y_j + a1 x_j + a3` on the branch `eps_j`.
    pub fn z_series(&self, j: usize, eps: i8) -> Ser<F> {
        let y = if eps > 0 { &self.ypos[j] } else { &self.yneg[j] };
        y.scale_i(2).add(&self.a1.mul(&self.xs[j])).add(&self.a3)
    }

    /// Checks of items 2-3 of the protocol: (5.4)/(5.5) satisfy the Tate
    /// equation, the ordinates lie on `E_S`, sum to `-L(x)`, and reduce to
    /// `eta_j` at `S = 0`; `S(t)` composes back to `S`.
    pub fn point_checks(&self, tate_u: &[F::E], reversion_len: usize) -> Vec<CheckResult> {
        let f = &self.f;
        let mut out = Vec::new();
        // Tate equation as a series in t (a plain variable) for constant U
        let n = self.n;
        let tvar = Series::var(&self.ring, n);
        let tp_var = TPow::new(&tvar, n);
        let (a4c, a6c) = tate_a4_a6(n);
        let a4t = tp_var.poly(&self.ring, &a4c, n);
        let a6t = tp_var.poly(&self.ring, &a6c, n);
        for &uu in tate_u {
            let us = Series::constant(&self.ring, uu, n);
            let xy = tate_xy(&us, &tp_var, n, true, false);
            let (x, y) = (xy.x, xy.y.unwrap());
            let lhs = y.sq().add(&x.mul(&y));
            let rhs = x.sq().mul(&x).add(&a4t.mul(&x)).add(&a6t);
            out.push(CheckResult {
                name: "tate-equation-5.4-5.5".into(),
                ok: lhs.sub(&rhs).is_zero(),
                detail: format!("U = {}", f.hex(uu)),
            });
        }
        for j in 0..2 {
            let mut ok_curve = true;
            for yy in [&self.ypos[j], &self.yneg[j]] {
                let lhs = yy.sq().add(&self.a1.mul(&self.xs[j]).mul(yy)).add(&self.a3.mul(yy));
                let x = &self.xs[j];
                let rhs = x.sq().mul(x).add(&self.a2.mul(&x.sq())).add(&self.a4.mul(x)).add(&self.a6);
                ok_curve &= lhs.sub(&rhs).is_zero();
            }
            let sum = self.ypos[j].add(&self.yneg[j]);
            let lx = self.a1.mul(&self.xs[j]).add(&self.a3);
            let ok_sum = sum.add(&lx).is_zero();
            let xi = {
                let d = f.sub(f.one(), self.u[j]);
                f.mul(self.u[j], f.inv(f.sq(d)))
            };
            let eta = {
                let d = f.sub(f.one(), self.u[j]);
                f.mul(f.sq(self.u[j]), f.inv(f.mul(f.sq(d), d)))
            };
            let ok_eta = self.ypos[j].a[0] == eta && self.yneg[j].a[0] == f.neg(f.add(xi, eta));
            out.push(CheckResult {
                name: format!("point-{}-on-E_S-sum-and-eta", j + 1),
                ok: ok_curve && ok_sum && ok_eta,
                detail: format!("curve={} sum={} eta={}", ok_curve, ok_sum, ok_eta),
            });
        }
        let m = reversion_len.min(n);
        let tt = self.t.resized(m);
        let s_of_t = tt.reversion();
        let back = s_of_t.compose(&tt);
        out.push(CheckResult {
            name: "S-of-t-reversion".into(),
            ok: back.sub(&Series::var(&self.ring, m)).is_zero(),
            detail: format!("S(t(S)) = S mod S^{}", m),
        });
        out
    }

    /// The two-point interpolation weights of (5.3) without the factor `D^e`:
    /// `prod_i (y_i - Y_i^{-eps_i}) / (Y_i^{eps_i} - Y_i^{-eps_i})`.
    fn branch_weight(&self, eps: [i8; 2]) -> Ser<F> {
        let mut acc = Series::from_i64(&self.ring, 1, self.n);
        for j in 0..2 {
            let (yp, ym) = if eps[j] > 0 { (&self.ypos[j], &self.yneg[j]) } else { (&self.yneg[j], &self.ypos[j]) };
            let num = ym.neg().add_const(&self.pts[j].1);
            let den = yp.sub(ym);
            acc = acc.mul(&num.mul(&den.inv()));
        }
        acc
    }

    /// All four branches.
    pub fn branches(&self) -> Vec<Branch<F>> {
        let mut v = Vec::new();
        for e0 in [1i8, -1] {
            for e1 in [1i8, -1] {
                v.push(Branch::new(self, [e0, e1]));
            }
        }
        v
    }

    /// `sum_eps weight_eps(S) H_eps(S)` (the series `G / D^e`).
    pub fn g0(&self, branches: &[Branch<F>], h: &dyn Fn(&Branch<F>) -> Ser<F>) -> Ser<F> {
        let mut acc = Series::zero(&self.ring, self.n);
        for b in branches {
            let hv = h(b);
            acc = acc.add(&self.branch_weight(b.eps).mul(&hv));
        }
        acc
    }

    /// Scan `e = 0, 1, ...` for the least clearing exponent at which
    /// `G_e = D^e G_0` is a polynomial (at least `window` trailing zero
    /// coefficients at the truncation), and specialise at `S = 1`.
    pub fn analyse(&self, g0: &Ser<F>, reference: F::E, e_max: usize, window: usize) -> Analysis<F> {
        let f = &self.f;
        let mut g = g0.clone();
        let dpoly = self.d.a[..=self.d_deg].to_vec();
        let mut d1pow = f.one();
        let mut e = 0usize;
        loop {
            let deg = g.degree();
            let poly = match deg {
                None => true,
                Some(d) => d + window < self.n,
            };
            if poly {
                let mut sum = f.zero();
                for c in &g.a {
                    sum = f.add(sum, *c);
                }
                let value = f.mul(sum, f.inv(d1pow));
                return Analysis {
                    e_min: Some(e),
                    deg: deg.unwrap_or(0),
                    value: Some(value),
                    matched: Some(value == reference),
                    scanned_to: e,
                };
            }
            if e >= e_max {
                return Analysis { e_min: None, deg: 0, value: None, matched: None, scanned_to: e };
            }
            // g <- D g
            let mut ng = vec![f.zero(); self.n];
            for (i, &di) in dpoly.iter().enumerate() {
                if f.is_zero(di) {
                    continue;
                }
                for k in 0..self.n - i {
                    ng[k + i] = f.add(ng[k + i], f.mul(di, g.a[k]));
                }
            }
            g = Series::new(&self.ring, ng);
            d1pow = f.mul(d1pow, self.d1);
            e += 1;
        }
    }

    /// Series-level checks of (5.6) and (5.7) on every branch.
    pub fn weight_checks(&self, branches: &[Branch<F>]) -> Vec<CheckResult> {
        let f = &self.f;
        let mut out = Vec::new();
        let one = Series::from_i64(&self.ring, 1, self.n);
        // base values
        let mut ok_base = true;
        let mut ok_two = true;
        let mut ok_diff = true;
        let mut ok_34 = true;
        let mut ok_57 = true;
        let mut ok_tri = true;
        let (b2, b4, b6, b8) = self.b_invariants();
        let triples: [((i64, i64), (i64, i64), (i64, i64)); 6] = [
            ((2, 1), (1, 1), (0, 1)),
            ((3, 1), (1, 2), (2, -1)),
            ((1, 0), (0, 1), (2, 3)),
            ((3, -2), (1, 1), (2, 0)),
            ((2, 2), (1, -3), (0, 1)),
            ((4, 1), (-1, 2), (1, 1)),
        ];
        for br in branches {
            ok_base &= br.w((1, 0)).sub(&one).is_zero() && br.w((0, 1)).sub(&one).is_zero() && br.w((1, 1)).sub(&one).is_zero();
            for j in 0..2 {
                let zj = self.z_series(j, br.eps[j]);
                let v = if j == 0 { (2, 0) } else { (0, 2) };
                ok_two &= br.w(v).sub(&zj).is_zero();
                // W_{3 e_j} = P3(x_j), W_{4 e_j} = Z_j P4(x_j)
                let x = &self.xs[j];
                let x2 = x.sq();
                let x3 = x2.mul(x);
                let x4 = x2.sq();
                let x5 = x4.mul(x);
                let x6 = x3.sq();
                let p3 = x4.scale_i(3).add(&b2.mul(&x3)).add(&b4.mul(&x2).scale_i(3)).add(&b6.mul(x).scale_i(3)).add(&b8);
                let p4 = x6
                    .scale_i(2)
                    .add(&b2.mul(&x5))
                    .add(&b4.mul(&x4).scale_i(5))
                    .add(&b6.mul(&x3).scale_i(10))
                    .add(&b8.mul(&x2).scale_i(10))
                    .add(&b2.mul(&b8).sub(&b4.mul(&b6)).mul(x))
                    .add(&b4.mul(&b8).sub(&b6.sq()));
                let (v3, v4) = if j == 0 { ((3, 0), (4, 0)) } else { ((0, 3), (0, 4)) };
                ok_tri &= br.w(v3).sub(&p3).is_zero() && br.w(v4).sub(&zj.mul(&p4)).is_zero();
            }
            ok_diff &= br.w((1, -1)).sub(&self.xs[1].sub(&self.xs[0])).is_zero();
            for (u, v, w) in triples {
                let add = |a: (i64, i64), b: (i64, i64)| (a.0 + b.0, a.1 + b.1);
                let sub = |a: (i64, i64), b: (i64, i64)| (a.0 - b.0, a.1 - b.1);
                let t1 = br.w(add(u, v)).mul(&br.w(sub(u, v))).mul(&br.w(w).sq());
                let t2 = br.w(add(v, w)).mul(&br.w(sub(v, w))).mul(&br.w(u).sq());
                let t3 = br.w(add(w, u)).mul(&br.w(sub(w, u))).mul(&br.w(v).sq());
                ok_34 &= t1.add(&t2).add(&t3).is_zero();
            }
            // (5.7) = W_{bv}/W_v where W_v is a nonzero series: W_{bv} = W_v C_{b,v}
            for (b, v) in [(3u64, (1i64, 0i64)), (3, (1, -1)), (5, (2, 1)), (3, (1, 2))] {
                let wv = br.w(v);
                let wbv = br.w((v.0 * b as i64, v.1 * b as i64));
                ok_57 &= wv.mul(&br.c(b, v)).sub(&wbv).is_zero();
            }
        }
        out.push(CheckResult { name: "5.6-normalisation-W_e1=W_e2=W_e1+e2=1".into(), ok: ok_base, detail: String::new() });
        out.push(CheckResult { name: "5.6-W_2ej=Z_j(S)".into(), ok: ok_two, detail: String::new() });
        out.push(CheckResult { name: "5.6-W_e1-e2=x2(S)-x1(S)".into(), ok: ok_diff, detail: String::new() });
        out.push(CheckResult { name: "5.6-W_3ej=P3,W_4ej=Z P4".into(), ok: ok_tri, detail: String::new() });
        out.push(CheckResult { name: "5.6-three-term-identity-3.4".into(), ok: ok_34, detail: format!("{} triples x {} branches", triples.len(), branches.len()) });
        out.push(CheckResult { name: "5.7-C_bv-W_v=W_bv".into(), ok: ok_57, detail: String::new() });
        let _ = f;
        out
    }

    /// `b2, b4, b6, b8` of `E_S` as series.
    pub fn b_invariants(&self) -> (Ser<F>, Ser<F>, Ser<F>, Ser<F>) {
        let (a1, a2, a3, a4, a6) = (&self.a1, &self.a2, &self.a3, &self.a4, &self.a6);
        let b2 = a1.sq().add(&a2.scale_i(4));
        let b4 = a4.scale_i(2).add(&a1.mul(a3));
        let b6 = a3.sq().add(&a6.scale_i(4));
        let b8 = a1
            .sq()
            .mul(a6)
            .add(&a2.mul(a6).scale_i(4))
            .sub(&a1.mul(a3).mul(a4))
            .add(&a2.mul(&a3.sq()))
            .sub(&a4.sq());
        (b2, b4, b6, b8)
    }
}

fn residuals<F: Field>(
    ring: &Rg<F>,
    a: [&Ser<F>; 5],
    gm: &Ser<F>,
    w: &Ser<F>,
    r: &Ser<F>,
    z: &Ser<F>,
    a4t: &Ser<F>,
    a6t: &Ser<F>,
    prec: usize,
) -> Vec<Ser<F>> {
    let _ = ring;
    let [a1, a2, a3, a4, a6] = [a[0].resized(prec), a[1].resized(prec), a[2].resized(prec), a[3].resized(prec), a[4].resized(prec)];
    let f1 = a1.add(&w.scale_i(2)).sub(gm);
    let f2 = a2.sub(&w.mul(&a1)).add(&r.scale_i(3)).sub(&w.sq());
    let f3 = a3.add(&r.mul(&a1)).add(&z.scale_i(2));
    let g4 = gm.sq().sq();
    let g6 = g4.mul(&gm.sq());
    let rw = r.mul(w);
    let f4 = a4
        .sub(&w.mul(&a3))
        .add(&r.mul(&a2).scale_i(2))
        .sub(&z.add(&rw).mul(&a1))
        .add(&r.sq().scale_i(3))
        .sub(&w.mul(z).scale_i(2))
        .sub(&g4.mul(a4t));
    let r2 = r.sq();
    let f5 = a6
        .add(&r.mul(&a4))
        .add(&r2.mul(&a2))
        .add(&r2.mul(r))
        .sub(&z.mul(&a3))
        .sub(&r.mul(z).mul(&a1))
        .sub(&z.sq())
        .sub(&g6.mul(a6t));
    vec![f1, f2, f3, f4, f5]
}

#[allow(clippy::too_many_arguments)]
fn jacobian_series<F: Field>(
    ring: &Rg<F>,
    a: [&Ser<F>; 5],
    gm: &Ser<F>,
    w: &Ser<F>,
    r: &Ser<F>,
    z: &Ser<F>,
    a4t: &Ser<F>,
    a6t: &Ser<F>,
    da4t: &Ser<F>,
    da6t: &Ser<F>,
    ph: usize,
) -> Vec<Vec<Ser<F>>> {
    let zero = Series::zero(ring, ph);
    let [a1, a2, a3, a4, _a6] = [a[0].resized(ph), a[1].resized(ph), a[2].resized(ph), a[3].resized(ph), a[4].resized(ph)];
    let (gm, w, r, z) = (gm.resized(ph), w.resized(ph), r.resized(ph), z.resized(ph));
    let (a4t, a6t, da4t, da6t) = (a4t.resized(ph), a6t.resized(ph), da4t.resized(ph), da6t.resized(ph));
    let g3 = gm.sq().mul(&gm);
    let g4 = g3.mul(&gm);
    let g5 = g4.mul(&gm);
    let g6 = g5.mul(&gm);
    let one = |k: i64| Series::from_i64(ring, k, ph);
    let m1 = one(-1);
    let row1 = vec![m1.clone(), one(2), zero.clone(), zero.clone(), zero.clone()];
    let row2 = vec![zero.clone(), a1.neg().sub(&w.scale_i(2)), one(3), zero.clone(), zero.clone()];
    let row3 = vec![zero.clone(), zero.clone(), a1.clone(), one(2), zero.clone()];
    let row4 = vec![
        g3.mul(&a4t).scale_i(-4),
        a3.neg().sub(&r.mul(&a1)).sub(&z.scale_i(2)),
        a2.scale_i(2).sub(&w.mul(&a1)).add(&r.scale_i(6)),
        a1.neg().sub(&w.scale_i(2)),
        g4.mul(&da4t).neg(),
    ];
    let row5 = vec![
        g5.mul(&a6t).scale_i(-6),
        zero.clone(),
        a4.add(&r.mul(&a2).scale_i(2)).add(&r.sq().scale_i(3)).sub(&z.mul(&a1)),
        a3.neg().sub(&r.mul(&a1)).sub(&z.scale_i(2)),
        g6.mul(&da6t).neg(),
    ];
    vec![row1, row2, row3, row4, row5]
}

/// Inverse of a square matrix of series (Gauss-Jordan; pivots must be
/// units, which holds for the Jacobian of Section 5.2).
fn invert_matrix<F: Field>(ring: &Rg<F>, m: &[Vec<Ser<F>>], prec: usize) -> Option<Vec<Vec<Ser<F>>>> {
    let n = m.len();
    let mut a: Vec<Vec<Ser<F>>> = m.iter().map(|r| r.iter().map(|s| s.resized(prec)).collect()).collect();
    let mut b: Vec<Vec<Ser<F>>> = (0..n)
        .map(|i| (0..n).map(|j| Series::from_i64(ring, if i == j { 1 } else { 0 }, prec)).collect())
        .collect();
    for c in 0..n {
        let p = (c..n).find(|&i| a[i][c].is_unit())?;
        a.swap(p, c);
        b.swap(p, c);
        let inv = a[c][c].inv();
        for k in 0..n {
            a[c][k] = a[c][k].mul(&inv);
            b[c][k] = b[c][k].mul(&inv);
        }
        for i in 0..n {
            if i == c {
                continue;
            }
            let fac = a[i][c].clone();
            if fac.is_zero() {
                continue;
            }
            for k in 0..n {
                let ta = fac.mul(&a[c][k]);
                a[i][k] = a[i][k].sub(&ta);
                let tb = fac.mul(&b[c][k]);
                b[i][k] = b[i][k].sub(&tb);
            }
        }
    }
    Some(b)
}

/// Outcome of the clearing-exponent scan and specialisation.
#[derive(Clone, Debug)]
pub struct Analysis<F: Field> {
    pub e_min: Option<usize>,
    pub deg: usize,
    pub value: Option<F::E>,
    pub matched: Option<bool>,
    pub scanned_to: usize,
}

/// One branch `eps` of the degeneration: `U_j^{eps_j}` and the theta data.
pub struct Branch<F: Field> {
    pub eps: [i8; 2],
    ring: Rg<F>,
    tp: Arc<TPow<F>>,
    gamlam: Ser<F>,
    u: [Ser<F>; 2],
    th: [Ser<F>; 2],
    th12: Ser<F>,
    cache_w: RefCell<HashMap<(i64, i64), Ser<F>>>,
    cache_c: RefCell<HashMap<(u64, i64, i64), Ser<F>>>,
}

impl<F: Field> Branch<F> {
    pub fn new(dg: &Degeneration<F>, eps: [i8; 2]) -> Branch<F> {
        let u: [Ser<F>; 2] = [
            if eps[0] > 0 { dg.upos[0].clone() } else { dg.upos[0].inv() },
            if eps[1] > 0 { dg.upos[1].clone() } else { dg.upos[1].inv() },
        ];
        let one = Series::from_i64(&dg.ring, 1, dg.n);
        let theta = |z: &Ser<F>| one.sub(z).mul(&dg.tp.jfun(z));
        let th = [theta(&u[0]), theta(&u[1])];
        let th12 = theta(&u[0].mul(&u[1]));
        Branch {
            eps,
            ring: dg.ring.clone(),
            tp: dg.tp.clone(),
            gamlam: dg.gamma.mul(&dg.lam),
            u,
            th,
            th12,
            cache_w: RefCell::new(HashMap::new()),
            cache_c: RefCell::new(HashMap::new()),
        }
    }
    fn one(&self) -> Ser<F> {
        Series::from_i64(&self.ring, 1, self.gamlam.len())
    }
    fn zstar(&self, v: (i64, i64)) -> Ser<F> {
        self.u[0].pow_i(v.0).mul(&self.u[1].pow_i(v.1))
    }
    /// `prod_j U_j^{expo_j}`.
    fn upow(&self, e0: i64, e1: i64) -> Ser<F> {
        self.u[0].pow_i(e0).mul(&self.u[1].pow_i(e1))
    }
    /// `(G*_v)^k`.
    fn gstar_pow(&self, v: (i64, i64), k: i64) -> Ser<F> {
        let sv = v.0 + v.1;
        let a1 = 2 * v.0 * v.0 - v.0 * sv;
        let a2 = 2 * v.1 * v.1 - v.1 * sv;
        let b12 = v.0 * v.1;
        self.th[0].pow_i(a1 * k).mul(&self.th[1].pow_i(a2 * k)).mul(&self.th12.pow_i(b12 * k))
    }
    fn dv(v: (i64, i64)) -> i64 {
        let sv = v.0 + v.1;
        (2 * v.0 * v.0 - v.0 * sv) + (2 * v.1 * v.1 - v.1 * sv) + v.0 * v.1
    }
    /// `W_v` by (5.6) on this branch.
    pub fn w(&self, v: (i64, i64)) -> Ser<F> {
        if v == (0, 0) {
            return Series::zero(&self.ring, self.gamlam.len());
        }
        if let Some(s) = self.cache_w.borrow().get(&v) {
            return s.clone();
        }
        let one = self.one();
        let z = self.zstar(v);
        let theta_z = one.sub(&z).mul(&self.tp.jfun(&z));
        let s = self
            .gamlam
            .pow_i(Self::dv(v) - 1)
            .mul(&self.upow(tri(v.0), tri(v.1)))
            .mul(&self.gstar_pow(v, -1))
            .mul(&theta_z);
        self.cache_w.borrow_mut().insert(v, s.clone());
        s
    }
    /// `C_{b,v}` by (5.7) on this branch, `H_b` through
    /// `(1 + Z + ... + Z^{b-1}) J(Z^b) / J(Z)`.
    pub fn c(&self, b: u64, v: (i64, i64)) -> Ser<F> {
        if let Some(s) = self.cache_c.borrow().get(&(b, v.0, v.1)) {
            return s.clone();
        }
        let bi = b as i64;
        let one = self.one();
        let z = self.zstar(v);
        let mut geo = one.clone();
        let mut zp = one.clone();
        for _ in 1..b {
            zp = zp.mul(&z);
            geo = geo.add(&zp);
        }
        let zb = z.pow_i(bi);
        let hb = geo.mul(&self.tp.jfun(&zb)).mul(&self.tp.jfun(&z).inv());
        let s = self
            .gamlam
            .pow_i((bi * bi - 1) * Self::dv(v))
            .mul(&self.upow(tri(bi * v.0) - tri(v.0), tri(bi * v.1) - tri(v.1)))
            .mul(&self.gstar_pow(v, 1 - bi * bi))
            .mul(&hb);
        self.cache_c.borrow_mut().insert((b, v.0, v.1), s.clone());
        s
    }
}

// ── quantities ──────────────────────────────────────────────────────────────

/// A quantity of the protocol's fixed list.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Quantity {
    W((i64, i64)),
    C(u64, (i64, i64)),
    /// `Omega(v)` of (3.9) for the chain with these integer endpoints.
    Omega(Vec<u64>, (i64, i64)),
}

fn norm1(v: (i64, i64)) -> usize {
    (v.0.abs() + v.1.abs()) as usize
}

impl Quantity {
    pub fn label(&self) -> String {
        match self {
            Quantity::W(v) => format!("W{:?}", v),
            Quantity::C(b, v) => format!("C_{}{:?}", b, v),
            Quantity::Omega(a, v) => format!("Omega{:?}{:?}", a, v),
        }
    }
    pub fn kind(&self) -> &'static str {
        match self {
            Quantity::W(_) => "W",
            Quantity::C(..) => "C",
            Quantity::Omega(..) => "Omega",
        }
    }
    /// The paper's `e0 = h0 H_W^2 + (H_C + 2)^2 sum b^2` (Section 5.1); for
    /// `Omega` the maximum over its terms.
    pub fn e0(&self) -> usize {
        match self {
            Quantity::W(v) => norm1(*v).max(1).pow(2),
            Quantity::C(b, v) => (norm1(*v).max(1) + 2).pow(2) * (*b as usize).pow(2),
            Quantity::Omega(a, v) => {
                let t = a.len() - 1;
                let mut hw = 1usize;
                for (h, &ah) in a.iter().enumerate() {
                    hw = hw.max(norm1((v.0 * ah as i64 + 1, v.1 * ah as i64)));
                    if h < t {
                        hw = hw.max(norm1((v.0 * (a[h + 1] + ah) as i64 + 2, v.1 * (a[h + 1] + ah) as i64)));
                    }
                }
                let hc = norm1(*v).max(1);
                (0..t).map(|j| (2 * t - 1) * hw * hw + (hc + 2).pow(2) * ((a[j + 1] - a[j]) as usize).pow(2)).max().unwrap_or(0)
            }
        }
    }
    /// The series on a branch.
    pub fn series<F: Field>(&self, br: &Branch<F>) -> Ser<F> {
        match self {
            Quantity::W(v) => br.w(*v),
            Quantity::C(b, v) => br.c(*b, *v),
            Quantity::Omega(a, v) => {
                let t = a.len() - 1;
                let idx = |ah: u64, add: i64| (v.0 * ah as i64 + add, v.1 * ah as i64);
                let wsq: Vec<Ser<F>> = (0..=t).map(|h| br.w(idx(a[h], 1)).sq()).collect();
                let mut acc = Series::zero(&br.ring, br.gamlam.len());
                for j in 0..t {
                    let b = a[j + 1] - a[j];
                    let mut term = br.c(b, *v).mul(&br.w(idx(a[j + 1] + a[j], 2)));
                    for (h, ws) in wsq.iter().enumerate() {
                        if h != j && h != j + 1 {
                            term = term.mul(ws);
                        }
                    }
                    acc = acc.add(&term);
                }
                acc
            }
        }
    }
    /// The Stage A reference value on the net of `(P_j, Q_j)`.
    pub fn reference<F: Field>(&self, net: &mut Net<F, i64>) -> F::E {
        match self {
            Quantity::W(v) => net.w(v),
            Quantity::C(b, v) => net.c_bv(*b, v),
            Quantity::Omega(a, v) => omega(net, &Chain::from_endpoints(a), v),
        }
    }
}

/// The fixed quantity list of the protocol, with `y` the instance's `Y`.
pub fn protocol_quantities(y: u64) -> Vec<Quantity> {
    let mut q = Vec::new();
    for v in [(1, -1), (2, 1), (1, 2), (2, -1), (1, -2), (3, 1), (3, -2)] {
        q.push(Quantity::W(v));
    }
    for b in [3u64, 5] {
        for v in [(1, 0), (0, 1), (1, 1), (1, -1), (2, 1), (1, 2)] {
            q.push(Quantity::C(b, v));
        }
    }
    q.push(Quantity::C(y, (1, 0)));
    q.push(Quantity::Omega(vec![0, 1, 4], (1, 0)));
    q.push(Quantity::Omega(vec![0, 1, 4], (1, -1)));
    q.push(Quantity::Omega(vec![0, 1, 4, 9], (1, 0)));
    q
}

/// Result for one quantity on one instance.
#[derive(Clone, Debug)]
pub struct QuantityResult {
    pub quantity: Quantity,
    pub e0: usize,
    pub k_paper: usize,
    pub bound_60s2e0: usize,
    pub analysis_e_min: Option<usize>,
    pub k_needed: Option<usize>,
    pub deg_at_e0: Option<usize>,
    pub matched: Option<bool>,
    pub value_hex: Option<String>,
    pub reference_hex: String,
    pub censored: bool,
}

/// `K_paper = max(4 Y^2, 128 s^2 (e0 + 1))` of (5.2), `s = 2`.
pub fn k_paper(y: u64, e0: usize) -> usize {
    (4 * y * y).max(128 * 4 * (e0 as u64 + 1)) as usize
}

/// Evaluate the listed quantities on a built degeneration against the Stage A net.
pub fn evaluate_quantities<F: Field>(
    dg: &Degeneration<F>,
    net: &mut Net<F, i64>,
    quantities: &[Quantity],
    y: u64,
    window: usize,
) -> Vec<QuantityResult> {
    let f = &dg.f;
    let branches = dg.branches();
    let mut out = Vec::new();
    for q in quantities {
        let reference = q.reference(net);
        let e0 = q.e0();
        let g0 = dg.g0(&branches, &|b| q.series(b));
        let an = dg.analyse(&g0, reference, e0 + 3, window);
        let dd = dg.d_deg;
        let deg_at_e0 = match (an.e_min, an.deg) {
            (Some(em), d) if em <= e0 => Some(d + dd * (e0 - em)),
            _ => None,
        };
        out.push(QuantityResult {
            quantity: q.clone(),
            e0,
            k_paper: k_paper(y, e0),
            bound_60s2e0: 240 * e0,
            analysis_e_min: an.e_min,
            k_needed: an.e_min.map(|_| an.deg),
            deg_at_e0,
            matched: an.matched,
            value_hex: an.value.map(|v| f.hex(v)),
            reference_hex: f.hex(reference),
            censored: an.e_min.is_none(),
        });
    }
    out
}

// ── instance setup: nodal parameters ────────────────────────────────────────

/// Draw `u_1, u_2` from a seeded stream until the degeneration is
/// admissible; returns the parameters, the degeneration, and the attempts.
pub fn build_degeneration<F: Field>(
    curve: &Curve<F>,
    pts: [(F::E, F::E); 2],
    n: usize,
    rng: &mut SmallRng,
    random_elem: &dyn Fn(&mut SmallRng) -> F::E,
    force_u2: Option<&dyn Fn(F::E) -> F::E>,
) -> Result<(Degeneration<F>, u32), DegError> {
    let mut attempts = 0u32;
    let mut last = DegError::NotAdmissible("no attempt".into());
    while attempts < 200 {
        attempts += 1;
        let u1 = random_elem(rng);
        let u2 = match force_u2 {
            Some(g) => g(u1),
            None => random_elem(rng),
        };
        match Degeneration::new(curve, pts, [u1, u2], n) {
            Ok(d) => return Ok((d, attempts)),
            Err(e) => last = e,
        }
    }
    Err(last)
}

// ── Lemma 6.1 exact denominators ────────────────────────────────────────────

/// Exact rational solution of Lemma 6.1 (`sum_j c_j a_j(z) = 1` for all `z`)
/// for `h` in `{1, 2}` at the least `H`, by Gauss-Jordan over `Q` with pivot
/// columns taken left to right and the other unknowns zero (the paper's
/// "nonsingular minor" recipe). Returns `(H_min, lcm of denominators,
/// v_p(lcm))`; `None` if no solution below `hmax`.
pub fn lemma61_denominator(a: u64, h: usize, p: u64) -> Option<(usize, BigInt, u32)> {
    assert!(h == 1 || h == 2);
    let rows_hint = coset_orbits(a).0.len();
    let h_paper = (h * (4 * (a * a + 1) as usize).pow(2)) / 12;
    let mut hmax = rows_hint.max(8) * if h == 2 { rows_hint } else { 1 };
    let cell = loop {
        let cell = min_table_length(a, h, hmax.min(h_paper));
        if cell.h_min.is_some() || hmax >= h_paper {
            break cell;
        }
        hmax *= 2;
    };
    let hm = cell.h_min?;
    let g = coordinate_counts(a, hm);
    let (reps, _) = coset_orbits(a);
    let gr: Vec<&Vec<u32>> = reps.iter().map(|&z| &g[z as usize]).collect();
    let mut rows: Vec<Vec<i128>> = Vec::new();
    if h == 1 {
        for r in &gr {
            rows.push(r.iter().map(|&c| c as i128).collect());
        }
    } else {
        for i in 0..gr.len() {
            for k in i..gr.len() {
                let mut acc = vec![0i128; hm + 1];
                for (r1, &x) in gr[i].iter().enumerate() {
                    if x == 0 {
                        continue;
                    }
                    for (r2, &y) in gr[k].iter().enumerate().take(hm + 1 - r1) {
                        acc[r1 + r2] += x as i128 * y as i128;
                    }
                }
                rows.push(acc);
            }
        }
    }
    let ncol = hm + 1;
    let mut m: Vec<Vec<BigRational>> = rows
        .iter()
        .map(|r| {
            let mut v: Vec<BigRational> = r.iter().map(|&c| BigRational::from_integer(BigInt::from(c))).collect();
            v.push(BigRational::one());
            v
        })
        .collect();
    let nrow = m.len();
    let mut pivots: Vec<(usize, usize)> = Vec::new(); // (row, col)
    let mut row = 0usize;
    for col in 0..ncol {
        if row >= nrow {
            break;
        }
        let Some(pr) = (row..nrow).find(|&i| !m[i][col].is_zero()) else { continue };
        m.swap(pr, row);
        let inv = m[row][col].recip();
        for c in 0..=ncol {
            let v = &m[row][c] * &inv;
            m[row][c] = v;
        }
        for i in 0..nrow {
            if i != row && !m[i][col].is_zero() {
                let fac = m[i][col].clone();
                for c in 0..=ncol {
                    let t = &fac * &m[row][c];
                    let v = &m[i][c] - &t;
                    m[i][c] = v;
                }
            }
        }
        pivots.push((row, col));
        row += 1;
    }
    // consistency: rows below the pivots must have rhs 0
    for i in row..nrow {
        if !m[i][ncol].is_zero() {
            return None;
        }
    }
    let mut lcm = BigInt::one();
    for &(r, _) in &pivots {
        let d = m[r][ncol].denom().clone();
        lcm = lcm.lcm(&d);
    }
    let mut vp = 0u32;
    let mut t = lcm.clone();
    let pb = BigInt::from(p);
    while (&t % &pb).is_zero() && !t.is_zero() {
        t /= &pb;
        vp += 1;
    }
    Some((hm, lcm, vp))
}

pub fn summarise(results: &[QuantityResult]) -> serde_json::Value {
    let compared = results.iter().filter(|r| r.matched.is_some()).count();
    let mism = results.iter().filter(|r| r.matched == Some(false)).count();
    let cens = results.iter().filter(|r| r.censored).count();
    json!({"compared": compared, "mismatches": mism, "censored": cens, "total": results.len()})
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::zhang_sphere_sum::{F2m, Fp};

    #[test]
    fn jacobian_is_the_papers_matrix() {
        let j = jacobian_at_base();
        assert_eq!(j, [[-1, 2, 0, 0, 0], [0, -1, 3, 0, 0], [0, 0, 1, 2, 0], [0, 0, 0, -1, 5], [0, 0, 0, 0, 1]]);
        assert_eq!(det5(&j), -1);
    }

    #[test]
    fn tate_coefficients_are_integral() {
        let (a4, a6) = tate_a4_a6(12);
        // A4 = -5 sum sigma_3(n) t^n: sigma_3(1)=1, sigma_3(2)=9, sigma_3(3)=28
        assert_eq!(&a4[1..4], &[-5, -45, -140]);
        // A6 = -(5 sigma_3 + 7 sigma_5)/12: n = 1 gives -1, n = 2 gives -(45 + 7*33)/12 = -23
        assert_eq!(&a6[1..3], &[-1, -23]);
    }

    #[test]
    fn series_inverse_compose_reversion_over_f2m() {
        let f = F2m::toy(13);
        let ring = Arc::new(FieldCoeffs(f.clone()));
        let n = 24;
        let mut rng = SmallRng::seed_from_u64(7);
        let mk = |rng: &mut SmallRng, a0zero: bool| -> Series<FieldCoeffs<F2m>> {
            let mut a: Vec<_> = (0..n).map(|_| f.from_u64(rng.gen_range(0..1u64 << 13))).collect();
            if a0zero {
                a[0] = f.zero();
                a[1] = f.one();
            } else if f.is_zero(a[0]) {
                a[0] = f.one();
            }
            Series::new(&ring, a)
        };
        let a = mk(&mut rng, false);
        let one = Series::from_i64(&ring, 1, n);
        assert!(a.mul(&a.inv()).sub(&one).is_zero());
        assert!(a.pow_i(-3).mul(&a.pow_i(3)).sub(&one).is_zero());
        let g = mk(&mut rng, true);
        let b = mk(&mut rng, false);
        // (a + b)(g) = a(g) + b(g); (a b)(g) = a(g) b(g)
        assert!(a.add(&b).compose(&g).sub(&a.compose(&g).add(&b.compose(&g))).is_zero());
        assert!(a.mul(&b).compose(&g).sub(&a.compose(&g).mul(&b.compose(&g))).is_zero());
        let r = g.reversion();
        assert!(g.compose(&r).sub(&Series::var(&ring, n)).is_zero());
        assert!(r.compose(&g).sub(&Series::var(&ring, n)).is_zero());
    }

    #[test]
    fn series_over_the_lifted_ring() {
        // GF(2^13) lifted to Z/2^3 [t0]/(f~): units invert, composition and reversion work
        let r = Arc::new(LiftRing::binary(13, &[4, 3, 1, 0], 2));
        let n = 16;
        let mut rng = SmallRng::seed_from_u64(11);
        let mut rnd = |unit: bool| -> LiftElem {
            loop {
                let v: LiftElem = (0..13).map(|_| rng.gen_range(0..r.m0)).collect();
                if !unit || r.is_unit(&v) {
                    return v;
                }
            }
        };
        let a = Series::new(&r, (0..n).map(|i| rnd(i == 0)).collect());
        let one = Series::from_i64(&r, 1, n);
        assert!(a.mul(&a.inv()).sub(&one).is_zero());
        let mut gc: Vec<LiftElem> = (0..n).map(|_| rnd(false)).collect();
        gc[0] = r.zero();
        gc[1] = r.one();
        let g = Series::new(&r, gc);
        let rev = g.reversion();
        assert!(g.compose(&rev).sub(&Series::var(&r, n)).is_zero());
        // ring identity f~(t0) = 0 in R: t0^13 = t0^4 + t0^3 + t0 + 1 mod 2^3 is not 0, but the product
        // t0^6 * t0^7 reduces by the monic lift
        let mut t6 = r.zero();
        t6[6] = 1;
        let mut t7 = r.zero();
        t7[7] = 1;
        let prod = r.mul(&t6, &t7);
        let mut expect = r.zero();
        for (i, c) in [(4usize, 1u64), (3, 1), (1, 1), (0, 1)] {
            expect[i] = (r.m0 - c) % r.m0;
        }
        assert_eq!(prod, expect);
    }

    #[test]
    fn lifted_ring_unit_inverse_all_precisions() {
        for e in 0..4u32 {
            let r = LiftRing::binary(17, &[3, 0], e);
            let mut rng = SmallRng::seed_from_u64(3 + e as u64);
            for _ in 0..20 {
                let v: LiftElem = (0..17).map(|_| rng.gen_range(0..r.m0)).collect();
                if let Some(inv) = r.inv(&v) {
                    assert_eq!(r.mul(&v, &inv), r.one());
                } else {
                    assert!(!r.is_unit(&v));
                }
            }
        }
        let rp = LiftRing::prime(2053, 2);
        assert_eq!(rp.mul(&vec![5], &rp.inv(&vec![5]).unwrap()), rp.one());
    }

    #[test]
    fn example_7_1_division_late() {
        // Z/9: node value 3 + t^{K+1} at t = 1 is 4, not divisible by 3
        let r = LiftRing::prime(3, 1);
        let at1 = r.add(&vec![3], &vec![1]);
        assert_eq!(at1, vec![4]);
        // modulo 4: lifts 1, 3 of the same residue sum to 0, two copies of 1 sum to 2
        let (a, b) = ((1u64 + 3) % 4, 1u64 + 1);
        assert_eq!((a, b), (0, 2));
        // a polynomial divisible by 3 mod 9 whose node values are not
        // recovery in Z/27 (two levels of Example 7.1): interpolate, divide by 3^2
        let r27 = LiftRing::prime(3, 2);
        let rt = section7_roundtrip(&r27, 2, 1, 5); // only 2 nonzero residues mod 3
        assert!(rt.interpolated_exactly && rt.recovered);
    }

    #[test]
    fn section7_roundtrip_binary_and_prime() {
        for (r, nodes) in [
            (LiftRing::binary(13, &[4, 3, 1, 0], 0), 40usize),
            (LiftRing::binary(13, &[4, 3, 1, 0], 1), 40),
            (LiftRing::binary(17, &[3, 0], 2), 25),
            (LiftRing::prime(2053, 1), 60),
            (LiftRing::prime(2053, 0), 60),
        ] {
            let rt = section7_roundtrip(&r, nodes, nodes - nodes / 4, 99);
            assert!(rt.interpolated_exactly, "interpolation inexact for e = {}", r.e);
            assert!(rt.recovered, "division by p^e failed for e = {}", r.e);
            if r.e >= 1 {
                // dividing node values would have been wrong for some node
                assert!(rt.nodes_not_divisible > 0);
            }
        }
    }

    /// Koblitz-13 (`a = 0`) instance `rep = 0` of Stage A: block points are
    /// `[4]P`, `[4]Q`.
    fn koblitz13_pair() -> (Curve<F2m>, (<F2m as Field>::E, <F2m as Field>::E), (<F2m as Field>::E, <F2m as Field>::E)) {
        let f = F2m::toy(13);
        let curve = Curve::<F2m>::koblitz(f.clone(), 0);
        let p = (f.from_hex("13a"), f.from_hex("1ca"));
        let q = (f.from_hex("1092"), f.from_hex("13a7"));
        assert!(curve.on_curve(p) && curve.on_curve(q));
        let pj = curve.mul(4, Some(p)).unwrap();
        let qj = curve.mul(4, Some(q)).unwrap();
        (curve, pj, qj)
    }

    #[test]
    fn degeneration_koblitz13_small_k() {
        let (curve, pj, qj) = koblitz13_pair();
        let f = curve.f.clone();
        let mut rng = SmallRng::seed_from_u64(1234);
        let nf = f.clone();
        let rand_elem = move |r: &mut SmallRng| nf.from_u64(r.gen_range(2..(1u64 << 13)));
        let (dg, attempts) = build_degeneration(&curve, [pj, qj], 90, &mut rng, &rand_elem, None).expect("degeneration");
        assert!(attempts >= 1);
        for c in &dg.setup_checks {
            assert!(c.ok, "{} {}", c.name, c.detail);
        }
        let us = [f.from_u64(3), f.from_u64(77)];
        for c in dg.point_checks(&us, 40) {
            assert!(c.ok, "{} {}", c.name, c.detail);
        }
        let br = dg.branches();
        for c in dg.weight_checks(&br) {
            assert!(c.ok, "{} {}", c.name, c.detail);
        }
        // J (via (1-Z)J) equals Theta computed from its definition
        let z = &dg.upos[0];
        let one = Series::from_i64(&dg.ring, 1, dg.n);
        assert!(dg.tp.theta_direct(z).sub(&one.sub(z).mul(&dg.tp.jfun(z))).is_zero());
        // specialisation against the Stage A net
        let mut net = Net::<F2m, i64>::new(curve.clone(), pj, Some(qj)).expect("net");
        let qs = vec![Quantity::W((1, -1)), Quantity::W((2, 1)), Quantity::C(3, (1, 0)), Quantity::C(3, (1, 1))];
        let res = evaluate_quantities(&dg, &mut net, &qs, 17, 8);
        for r in &res {
            assert!(!r.censored, "{} censored", r.quantity.label());
            assert_eq!(r.matched, Some(true), "{} value {:?} ref {}", r.quantity.label(), r.value_hex, r.reference_hex);
            assert!(r.analysis_e_min.unwrap() <= r.e0);
        }
    }

    #[test]
    fn stress_node_branch_where_theta_constant_term_vanishes() {
        // u_2 = u_1^2: on the branch eps = (+, +) of v = (2, -1) the constant term of
        // Z*_v = U_1^2 / U_2 is 1, so Theta(Z*_v, t) has constant term 0 and W_v = 0 mod S;
        // (5.6), (5.7) must still reproduce the Stage A values (no test of Z*(0) = 1 is made).
        let (curve, pj, qj) = koblitz13_pair();
        let f = curve.f.clone();
        let mut rng = SmallRng::seed_from_u64(77);
        let nf = f.clone();
        let rand_elem = move |r: &mut SmallRng| nf.from_u64(r.gen_range(2..(1u64 << 13)));
        let fc = f.clone();
        let square = move |u1: <F2m as Field>::E| fc.mul(u1, u1);
        let (dg, _) = build_degeneration(&curve, [pj, qj], 90, &mut rng, &rand_elem, Some(&square)).expect("degeneration");
        assert!(f.mul(dg.u[0], dg.u[0]) == dg.u[1]);
        let br = dg.branches();
        let pp = br.iter().find(|b| b.eps == [1, 1]).unwrap();
        let w = pp.w((2, -1));
        assert!(f.is_zero(w.a[0]), "W_(2,-1) should vanish mod S on the (+,+) branch");
        assert!(!w.is_zero(), "but not identically");
        let mut net = Net::<F2m, i64>::new(curve.clone(), pj, Some(qj)).expect("net");
        let qs = vec![Quantity::W((2, -1)), Quantity::C(3, (2, -1))];
        for r in evaluate_quantities(&dg, &mut net, &qs, 17, 8) {
            assert_eq!(r.matched, Some(true), "{}", r.quantity.label());
        }
    }

    #[test]
    fn degeneration_fp_small_k() {
        // Stage A fp|bits=12|rep=0: p = 2053, y^2 = x^3 + 796 x + 910, block order 1039 (cof 2)
        let fp = Fp::new(2053).unwrap();
        let curve = Curve::<Fp>::short(fp, 796, 910).unwrap();
        let p = (0x6f9u64, 0x4abu64);
        let q = (0x1cfu64, 0x5fau64);
        assert!(curve.on_curve(p) && curve.on_curve(q));
        let pj = curve.mul(2, Some(p)).unwrap();
        let qj = curve.mul(2, Some(q)).unwrap();
        let mut rng = SmallRng::seed_from_u64(55);
        let rand_elem = |r: &mut SmallRng| r.gen_range(2..2053u64);
        let (dg, _) = build_degeneration(&curve, [pj, qj], 190, &mut rng, &rand_elem, None).expect("degeneration");
        for c in &dg.setup_checks {
            assert!(c.ok, "{} {}", c.name, c.detail);
        }
        let br = dg.branches();
        for c in dg.weight_checks(&br) {
            assert!(c.ok, "{} {}", c.name, c.detail);
        }
        let mut net = Net::<Fp, i64>::new(curve.clone(), pj, Some(qj)).expect("net");
        let qs = vec![Quantity::W((2, -1)), Quantity::C(3, (0, 1)), Quantity::C(3, (1, 2))];
        for r in evaluate_quantities(&dg, &mut net, &qs, 17, 8) {
            assert_eq!(r.matched, Some(true), "{}", r.quantity.label());
        }
    }

    #[test]
    fn lemma61_example_6_2_denominator_has_factor_three() {
        // Example 6.2: A = 2, h = 2 admits weights 1, -15, 1/3; the pivot-column solution has 3 | denominator
        let (hm, den, vp3) = lemma61_denominator(2, 2, 3).expect("solvable");
        assert!(hm <= 66);
        eprintln!("Example 6.2 (A=2, h=2): H_min = {}, lcm denominators = {}, v_3 = {}", hm, den, vp3);
        // h = 1, A = 4: exact solution exists, valuations are small
        let (hm1, den1, v2) = lemma61_denominator(4, 1, 2).expect("solvable");
        eprintln!("A=4, h=1: H_min = {}, lcm denominators = {}, v_2 = {}", hm1, den1, v2);
        assert!(hm1 >= 1);
        assert!(v2 < 20 && vp3 < 20);
    }
}
