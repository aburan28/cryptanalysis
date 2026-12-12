//! # Horizontal ℓ-isogeny class walker for prime-field curves, with Vélu
//! transport of an ECDLP instance and a pullback of a factor base.
//!
//! Owner question (2026-12-12): do the horizontal isogenies of a
//! P-256-shaped toy curve, of S59 or of a curve over the Goldilocks prime
//! `2^64 − 2^32 + 1` reach a curve whose degree or arithmetic makes an
//! index-calculus factor base yield more?  This module is the instrument
//! for that question.  It is deliberately independent of the single-word
//! engines in `ic_boundary` (which stop at `p < 2^63`): everything here is
//! `u64` field elements with `u128` products, so the walk and the
//! transport also run over the Goldilocks prime.  The index-calculus
//! measurement itself (the `isogeny-pullback` factor base in
//! `ic_framework::plugins`) hands the curves back to `ic_boundary` and is
//! therefore limited to `p < 2^63`.
//!
//! ## What is computed
//!
//! For `E: y² = x³ + ax + b` over `F_p` with `#E(F_p) = n`, trace
//! `t = p + 1 − n` and Frobenius discriminant `D = t² − 4p`:
//!
//! * **Census** ([`class_census`]): for each odd prime `ℓ` up to a bound,
//!   the Legendre symbol `(D/ℓ)` and whether `ℓ² | D`.  For `ℓ ∤ D` and
//!   `(D/ℓ) = 1` there are exactly two horizontal `ℓ`-isogenies (Kohel,
//!   thesis Prop. 23; Galbraith, *Mathematics of Public Key Cryptography*,
//!   Thm 25.4.6; Sutherland, *Isogeny volcanoes*, §2.9); their kernels
//!   are the two eigenlines of Frobenius on `E[ℓ]`, with eigenvalues the
//!   roots of `λ² − tλ + p ≡ 0 (mod ℓ)`.  `ℓ = 2` is never horizontal for
//!   a curve of odd order (`t` odd gives `D ≡ 5 (mod 8)`), and a rational
//!   2-isogeny would need a rational 2-torsion point anyway.
//! * **Kernel polynomial** ([`kernel_polynomial`]): the degree-`(ℓ−1)/2`
//!   factor of the division polynomial `ψ_ℓ` whose roots are the
//!   abscissae of `{P ∈ E[ℓ] : π(P) = [λ]P}`, found as
//!   `gcd(ψ_ℓ, numerator(x^p − x([λ]P)))` refined by the `y`-condition
//!   `y^p = y([λ]P)` (needed when `−λ` is also an eigenvalue, i.e.
//!   `ℓ | t`).  Division polynomials are the `x`-only `f_n` with
//!   `ψ_n = f_n` (`n` odd) and `ψ_n = 2y·f_n` (`n` even).
//! * **Vélu / Kohel isogeny** ([`Isogeny::from_kernel`]): for a monic
//!   kernel polynomial `ψ = x^d − s₁x^{d−1} + s₂x^{d−2} − s₃x^{d−3} + …`
//!   with `d = (ℓ−1)/2`, power sums `p₂ = s₁² − 2s₂`,
//!   `p₃ = s₁³ − 3s₁s₂ + 3s₃`, `t = 6p₂ + 2da`, `w = 10p₃ + 6as₁ + 4bd`,
//!   the codomain is `E': y² = x³ + (a − 5t)x + (b − 7w)` and the map is
//!   `x' = N(x)/ψ(x)²` with
//!   `N = (ℓx − 2s₁)ψ² − 2(3x² + a)ψ'ψ − 4F(ψ''ψ − ψ'²)`, `F = x³ + ax + b`
//!   (Kohel's form of Vélu's formulas, Galbraith Lemma 25.1.16 with
//!   `b₂ = 0, b₄ = 2a, b₆ = 4b`), and `y' = y·(dx'/dx)` because Vélu's
//!   isogeny is normalised.  Every isogeny this module returns has been
//!   checked on random points: images lie on `E'`, `φ(P + Q) = φ(P) + φ(Q)`,
//!   and `[n]φ(P) = O`.
//! * **Transport** ([`Isogeny::apply`]): `(P, Q) ↦ (φ(P), φ(Q))` keeps the
//!   logarithm because `φ` is a group isomorphism `E(F_p) → E'(F_p)` when
//!   `gcd(ℓ, n) = 1`.
//! * **Pullback** ([`Isogeny::pullback`]): `φ⁻¹(P') = [ℓ⁻¹ mod n]·ι(φ̂(P'))`
//!   with `φ̂` the dual (the Vélu isogeny of `E'` with kernel the image of
//!   the other eigenline) and `ι` the isomorphism from the dual's codomain
//!   back to the model of `E`.  Checked by `φ(φ⁻¹(P')) = P'` on every
//!   point it is applied to.
//! * **Model census** ([`model_census`]): whether `E'` has an `F_p`-model
//!   with `a = −3` (is `−3/a'` a fourth power?), the smallest `|a|`
//!   reachable by an `F_p`-isomorphism, the `j`-invariant and the twist
//!   class.  Montgomery and Edwards models need rational 2-torsion, which
//!   a curve of odd order has not, on any curve of its isogeny class.
//!
//! ## What it does not claim
//!
//! Nothing here is an index-calculus result.  The transport-invariance
//! lemma (workspace note `isogeny-factor-base-yield-20261212`) says the
//! relation yield of a factor base `F` on `E` equals the yield of `φ(F)`
//! on `E'` exactly; what an isogeny can change is only how a base is
//! *defined* and what the curve model costs per operation.  The
//! measurement that uses this module compares `prime-abscissa` on `E`
//! against the pullback of `prime-abscissa` on `E'` under the lead-sweep
//! protocol, and reports the per-curve spread against isomorphic controls.

use serde::Serialize;

// ─────────────────────────── the prime field ───────────────────────────

/// `F_p` for any odd prime `p < 2^64`, products through `u128`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
pub struct Fp {
    pub p: u64,
}

impl Fp {
    pub fn new(p: u64) -> Result<Self, String> {
        if p < 3 || p.is_multiple_of(2) || !is_prime_u64(p) {
            return Err(format!("Fp: {p} is not an odd prime"));
        }
        Ok(Self { p })
    }
    #[inline]
    pub fn reduce(&self, a: u128) -> u64 {
        (a % self.p as u128) as u64
    }
    #[inline]
    pub fn add(&self, a: u64, b: u64) -> u64 {
        let s = a as u128 + b as u128;
        if s >= self.p as u128 {
            (s - self.p as u128) as u64
        } else {
            s as u64
        }
    }
    #[inline]
    pub fn sub(&self, a: u64, b: u64) -> u64 {
        if a >= b {
            a - b
        } else {
            a + (self.p - b)
        }
    }
    #[inline]
    pub fn neg(&self, a: u64) -> u64 {
        if a == 0 {
            0
        } else {
            self.p - a
        }
    }
    #[inline]
    pub fn mul(&self, a: u64, b: u64) -> u64 {
        ((a as u128 * b as u128) % self.p as u128) as u64
    }
    pub fn pow(&self, mut a: u64, mut e: u128) -> u64 {
        let mut r = 1u64;
        a %= self.p;
        while e > 0 {
            if e & 1 == 1 {
                r = self.mul(r, a);
            }
            a = self.mul(a, a);
            e >>= 1;
        }
        r
    }
    pub fn inv(&self, a: u64) -> Result<u64, String> {
        if a.is_multiple_of(self.p) {
            return Err("Fp: inverse of 0".into());
        }
        Ok(self.pow(a, (self.p - 2) as u128))
    }
    /// Signed integer `i` reduced into `F_p`.
    pub fn from_i128(&self, i: i128) -> u64 {
        let m = i.rem_euclid(self.p as i128);
        m as u64
    }
    /// Balanced representative in `(−p/2, p/2]`, as a signed integer.
    pub fn balanced(&self, a: u64) -> i128 {
        if a as u128 * 2 > self.p as u128 {
            a as i128 - self.p as i128
        } else {
            a as i128
        }
    }
    /// Legendre symbol: `1`, `−1`, or `0`.
    pub fn legendre(&self, a: u64) -> i32 {
        let a = a % self.p;
        if a == 0 {
            return 0;
        }
        let r = self.pow(a, ((self.p - 1) / 2) as u128);
        if r == 1 {
            1
        } else {
            -1
        }
    }
    /// Is `a` a `k`-th power in `F_p^*`?  (`a^{(p−1)/gcd(k,p−1)} = 1`.)
    pub fn is_kth_power(&self, a: u64, k: u64) -> bool {
        let a = a % self.p;
        if a == 0 {
            return true;
        }
        let g = gcd_u64(k, self.p - 1);
        self.pow(a, ((self.p - 1) / g) as u128) == 1
    }
    /// Tonelli–Shanks square root; `None` for a non-residue.
    pub fn sqrt(&self, n: u64) -> Option<u64> {
        let p = self.p;
        let n = n % p;
        if n == 0 {
            return Some(0);
        }
        if self.legendre(n) != 1 {
            return None;
        }
        if p % 4 == 3 {
            let r = self.pow(n, ((p + 1) / 4) as u128);
            return (self.mul(r, r) == n).then_some(r);
        }
        let mut q = p - 1;
        let mut s = 0u32;
        while q.is_multiple_of(2) {
            q /= 2;
            s += 1;
        }
        let mut z = 2u64;
        while self.legendre(z) != -1 {
            z += 1;
        }
        let mut m = s;
        let mut c = self.pow(z, q as u128);
        let mut t = self.pow(n, q as u128);
        let mut r = self.pow(n, q.div_ceil(2) as u128);
        while t != 1 {
            let mut i = 0u32;
            let mut tt = t;
            while tt != 1 {
                tt = self.mul(tt, tt);
                i += 1;
                if i == m {
                    return None;
                }
            }
            let mut b = c;
            for _ in 0..(m - i - 1) {
                b = self.mul(b, b);
            }
            m = i;
            c = self.mul(b, b);
            t = self.mul(t, c);
            r = self.mul(r, b);
        }
        (self.mul(r, r) == n).then_some(r)
    }
}

fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

/// Deterministic Miller–Rabin for `u64` (the first twelve prime bases
/// are a proof for every `n < 2^64`).
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for q in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n.is_multiple_of(q) {
            return n == q;
        }
    }
    let mut d = n - 1;
    let mut s = 0;
    while d.is_multiple_of(2) {
        d /= 2;
        s += 1;
    }
    let f = Fp { p: n };
    'outer: for a in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        let mut x = f.pow(a, d as u128);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = f.mul(x, x);
            if x == n - 1 {
                continue 'outer;
            }
        }
        return false;
    }
    true
}

/// `(a/n)` Jacobi symbol for odd `n > 0` and any signed `a`.
pub fn jacobi(a: i128, n: u128) -> i32 {
    debug_assert!(n % 2 == 1);
    let mut a = a.rem_euclid(n as i128) as u128;
    let mut n = n;
    let mut result = 1i32;
    while a != 0 {
        while a.is_multiple_of(2) {
            a /= 2;
            let r = n % 8;
            if r == 3 || r == 5 {
                result = -result;
            }
        }
        std::mem::swap(&mut a, &mut n);
        if a % 4 == 3 && n % 4 == 3 {
            result = -result;
        }
        a %= n;
    }
    if n == 1 {
        result
    } else {
        0
    }
}

// ─────────────────────────── polynomials over F_p ───────────────────────────

/// Dense polynomial over `F_p`, little-endian coefficients, no trailing
/// zeros (the zero polynomial is the empty vector).
pub type Poly = Vec<u64>;

/// Polynomial arithmetic over one field.
#[derive(Clone, Copy, Debug)]
pub struct PolyRing {
    pub f: Fp,
}

impl PolyRing {
    pub fn trim(mut a: Poly) -> Poly {
        while a.last() == Some(&0) {
            a.pop();
        }
        a
    }
    pub fn degree(a: &Poly) -> Option<usize> {
        if a.is_empty() {
            None
        } else {
            Some(a.len() - 1)
        }
    }
    pub fn constant(c: u64) -> Poly {
        Self::trim(vec![c])
    }
    pub fn x() -> Poly {
        vec![0, 1]
    }
    pub fn add(&self, a: &Poly, b: &Poly) -> Poly {
        let n = a.len().max(b.len());
        let mut r = vec![0u64; n];
        for (i, slot) in r.iter_mut().enumerate() {
            let x = a.get(i).copied().unwrap_or(0);
            let y = b.get(i).copied().unwrap_or(0);
            *slot = self.f.add(x, y);
        }
        Self::trim(r)
    }
    pub fn sub(&self, a: &Poly, b: &Poly) -> Poly {
        let n = a.len().max(b.len());
        let mut r = vec![0u64; n];
        for (i, slot) in r.iter_mut().enumerate() {
            let x = a.get(i).copied().unwrap_or(0);
            let y = b.get(i).copied().unwrap_or(0);
            *slot = self.f.sub(x, y);
        }
        Self::trim(r)
    }
    pub fn scale(&self, a: &Poly, c: u64) -> Poly {
        Self::trim(a.iter().map(|&x| self.f.mul(x, c)).collect())
    }
    pub fn mul(&self, a: &Poly, b: &Poly) -> Poly {
        if a.is_empty() || b.is_empty() {
            return Vec::new();
        }
        let p = self.f.p as u128;
        let mut r = vec![0u128; a.len() + b.len() - 1];
        // Accumulate in u128 with a lazy reduction: each product is < p², and
        // we reduce after every addition to stay well inside u128.
        for (i, &x) in a.iter().enumerate() {
            if x == 0 {
                continue;
            }
            for (j, &y) in b.iter().enumerate() {
                let v = (x as u128 * y as u128) % p;
                let s = r[i + j] + v;
                r[i + j] = if s >= p { s - p } else { s };
            }
        }
        Self::trim(r.into_iter().map(|v| v as u64).collect())
    }
    pub fn derivative(&self, a: &Poly) -> Poly {
        if a.len() <= 1 {
            return Vec::new();
        }
        Self::trim(
            a.iter()
                .enumerate()
                .skip(1)
                .map(|(i, &c)| self.f.mul(c, self.f.reduce(i as u128)))
                .collect(),
        )
    }
    pub fn eval(&self, a: &Poly, x: u64) -> u64 {
        let mut r = 0u64;
        for &c in a.iter().rev() {
            r = self.f.add(self.f.mul(r, x), c);
        }
        r
    }
    pub fn monic(&self, a: &Poly) -> Result<Poly, String> {
        let a = Self::trim(a.clone());
        let Some(&lead) = a.last() else {
            return Err("monic of the zero polynomial".into());
        };
        let inv = self.f.inv(lead)?;
        Ok(self.scale(&a, inv))
    }
    /// `(quotient, remainder)` of `a` by `b`, `b ≠ 0`.
    pub fn divmod(&self, a: &Poly, b: &Poly) -> Result<(Poly, Poly), String> {
        let b = Self::trim(b.clone());
        let Some(&lead) = b.last() else {
            return Err("division by the zero polynomial".into());
        };
        let mut r = Self::trim(a.clone());
        if r.len() < b.len() {
            return Ok((Vec::new(), r));
        }
        let inv = self.f.inv(lead)?;
        let mut q = vec![0u64; r.len() - b.len() + 1];
        while r.len() >= b.len() && !r.is_empty() {
            let shift = r.len() - b.len();
            let c = self.f.mul(*r.last().unwrap(), inv);
            q[shift] = c;
            for (i, &bc) in b.iter().enumerate() {
                let t = self.f.mul(bc, c);
                r[i + shift] = self.f.sub(r[i + shift], t);
            }
            r = Self::trim(r);
        }
        Ok((Self::trim(q), r))
    }
    pub fn rem(&self, a: &Poly, m: &Poly) -> Result<Poly, String> {
        Ok(self.divmod(a, m)?.1)
    }
    pub fn mulmod(&self, a: &Poly, b: &Poly, m: &Poly) -> Result<Poly, String> {
        self.rem(&self.mul(a, b), m)
    }
    /// `base^e mod m`.
    pub fn powmod(&self, base: &Poly, mut e: u128, m: &Poly) -> Result<Poly, String> {
        let mut result = self.rem(&Self::constant(1), m)?;
        let mut b = self.rem(base, m)?;
        while e > 0 {
            if e & 1 == 1 {
                result = self.mulmod(&result, &b, m)?;
            }
            e >>= 1;
            if e > 0 {
                b = self.mulmod(&b, &b, m)?;
            }
        }
        Ok(result)
    }
    /// Monic gcd.
    pub fn gcd(&self, a: &Poly, b: &Poly) -> Result<Poly, String> {
        let mut a = Self::trim(a.clone());
        let mut b = Self::trim(b.clone());
        while !b.is_empty() {
            let r = self.rem(&a, &b)?;
            a = b;
            b = r;
        }
        if a.is_empty() {
            Ok(a)
        } else {
            self.monic(&a)
        }
    }
}

// ─────────────────────────── the curve ───────────────────────────

/// Affine point or the point at infinity.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
pub struct Pt {
    pub x: u64,
    pub y: u64,
    pub inf: bool,
}

impl Pt {
    pub const O: Pt = Pt {
        x: 0,
        y: 0,
        inf: true,
    };
    pub fn new(x: u64, y: u64) -> Pt {
        Pt { x, y, inf: false }
    }
}

/// `y² = x³ + ax + b` over `F_p`, `p < 2^64`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
pub struct Curve {
    pub f: Fp,
    pub a: u64,
    pub b: u64,
}

impl Curve {
    pub fn new(p: u64, a: u64, b: u64) -> Result<Self, String> {
        let f = Fp::new(p)?;
        let a = a % p;
        let b = b % p;
        let c = Self { f, a, b };
        if c.discriminant() == 0 {
            return Err(format!("singular curve: 4a³ + 27b² = 0 over F_{p}"));
        }
        Ok(c)
    }
    pub fn p(&self) -> u64 {
        self.f.p
    }
    /// `4a³ + 27b²`.
    pub fn discriminant(&self) -> u64 {
        let f = self.f;
        let a3 = f.mul(f.mul(self.a, self.a), self.a);
        f.add(f.mul(4, a3), f.mul(27, f.mul(self.b, self.b)))
    }
    /// `j = 1728 · 4a³ / (4a³ + 27b²)`.
    pub fn j_invariant(&self) -> u64 {
        let f = self.f;
        let a3 = f.mul(f.mul(self.a, self.a), self.a);
        let num = f.mul(f.reduce(1728), f.mul(4, a3));
        f.mul(num, f.inv(self.discriminant()).expect("non-singular"))
    }
    /// `x³ + ax + b`.
    pub fn rhs(&self, x: u64) -> u64 {
        let f = self.f;
        f.add(f.add(f.mul(f.mul(x, x), x), f.mul(self.a, x)), self.b)
    }
    pub fn is_on_curve(&self, pt: Pt) -> bool {
        pt.inf || self.f.mul(pt.y, pt.y) == self.rhs(pt.x)
    }
    pub fn neg(&self, pt: Pt) -> Pt {
        if pt.inf {
            pt
        } else {
            Pt::new(pt.x, self.f.neg(pt.y))
        }
    }
    pub fn add(&self, a: Pt, b: Pt) -> Pt {
        if a.inf {
            return b;
        }
        if b.inf {
            return a;
        }
        let f = self.f;
        if a.x == b.x {
            if f.add(a.y, b.y) == 0 {
                return Pt::O;
            }
            return self.double(a);
        }
        let lambda = f.mul(
            f.sub(b.y, a.y),
            f.inv(f.sub(b.x, a.x)).expect("prime field"),
        );
        let x3 = f.sub(f.sub(f.mul(lambda, lambda), a.x), b.x);
        let y3 = f.sub(f.mul(lambda, f.sub(a.x, x3)), a.y);
        Pt::new(x3, y3)
    }
    pub fn double(&self, a: Pt) -> Pt {
        if a.inf || a.y == 0 {
            return Pt::O;
        }
        let f = self.f;
        let num = f.add(f.mul(3, f.mul(a.x, a.x)), self.a);
        let lambda = f.mul(num, f.inv(f.mul(2, a.y)).expect("prime field"));
        let x3 = f.sub(f.mul(lambda, lambda), f.mul(2, a.x));
        let y3 = f.sub(f.mul(lambda, f.sub(a.x, x3)), a.y);
        Pt::new(x3, y3)
    }
    pub fn mul(&self, mut pt: Pt, mut k: u128) -> Pt {
        let mut r = Pt::O;
        while k > 0 {
            if k & 1 == 1 {
                r = self.add(r, pt);
            }
            pt = self.double(pt);
            k >>= 1;
        }
        r
    }
    /// The point with the smallest abscissa `x ≥ start` that lies on the
    /// curve, with the smaller of its two ordinates.
    pub fn first_point(&self, start: u64) -> Option<Pt> {
        let mut x = start;
        while x < self.f.p {
            let v = self.rhs(x);
            if let Some(y) = self.f.sqrt(v) {
                let y = y.min(self.f.neg(y));
                return Some(Pt::new(x, y));
            }
            x += 1;
        }
        None
    }
    /// Deterministic pseudo-random point: the first point at or after the
    /// abscissa derived from `seed` and `index` by SplitMix64.
    pub fn seeded_point(&self, seed: u64, index: u64) -> Pt {
        let x = splitmix64(seed ^ index.wrapping_mul(0x9E37_79B9_7F4A_7C15)) % self.f.p;
        self.first_point(x)
            .or_else(|| self.first_point(0))
            .expect("a curve over F_p with p ≥ 3 has an affine point")
    }
    /// `#E(F_p)` by baby-step giant-step in the Hasse interval, `O(p^{1/4})`
    /// group operations: for successive points `P`, every `M` in the
    /// interval with `[M]P = O` is kept; the intersection over the points
    /// is `{#E}` as soon as it has one element.  `None` if eight points do
    /// not pin it down (only possible on tiny fields with much 2-torsion).
    pub fn point_count(&self) -> Option<u128> {
        let p = self.f.p as u128;
        let w = 2 * isqrt_u128(p) + 2; // half-width, generous
        let lo = p + 1 - w;
        let hi = p + 1 + w;
        let mut candidates: Option<Vec<u128>> = None;
        for i in 0..8u64 {
            let pt = self.seeded_point(0xC0FFEE ^ i, i);
            let found = self.annihilators_in(pt, lo, hi);
            let next: Vec<u128> = match &candidates {
                None => found,
                Some(c) => c.iter().copied().filter(|m| found.contains(m)).collect(),
            };
            if next.len() == 1 {
                return Some(next[0]);
            }
            if next.is_empty() {
                return None;
            }
            candidates = Some(next);
        }
        None
    }
    /// Every `M ∈ [lo, hi]` with `[M]P = O`, by baby-step giant-step.
    fn annihilators_in(&self, pt: Pt, lo: u128, hi: u128) -> Vec<u128> {
        let width = hi - lo + 1;
        let m = (isqrt_u128(width) + 1) as u64;
        // baby steps: j·P for j in 0..m
        let mut baby: std::collections::HashMap<(u64, u64, bool), u64> =
            std::collections::HashMap::with_capacity(m as usize);
        let mut cur = Pt::O;
        for j in 0..m {
            baby.entry((cur.x, cur.y, cur.inf)).or_insert(j);
            cur = self.add(cur, pt);
        }
        let step = self.mul(pt, m as u128); // m·P
        let neg_step = self.neg(step);
        // giant: lo·P + i·m·P; find j with lo·P + i·m·P = −j·P ... use
        // standard form: want M = lo + i·m + j with [M]P = O, i.e.
        // [lo + i·m]P = −[j]P = [j](−P).  Store baby steps of −P instead:
        // we stored j·P, so compare [lo + i·m]P against −(j·P) by negating.
        let mut out = Vec::new();
        let mut giant = self.mul(pt, lo);
        let mut i = 0u128;
        while lo + i * (m as u128) <= hi {
            let key = self.neg(giant);
            if let Some(&j) = baby.get(&(key.x, key.y, key.inf)) {
                let cand = lo + i * (m as u128) + j as u128;
                if cand <= hi && self.mul(pt, cand).inf {
                    out.push(cand);
                }
                // Several j may match when P has small order: scan the
                // whole baby range for that case.
                if baby.len() < m as usize {
                    for jj in 0..m {
                        let cand = lo + i * (m as u128) + jj as u128;
                        if cand <= hi && !out.contains(&cand) && self.mul(pt, cand).inf {
                            out.push(cand);
                        }
                    }
                }
            }
            giant = self.add(giant, step);
            i += 1;
            let _ = neg_step;
        }
        out.sort_unstable();
        out.dedup();
        out
    }
}

fn isqrt_u128(n: u128) -> u128 {
    if n < 2 {
        return n;
    }
    let mut x = (n as f64).sqrt() as u128;
    while x * x > n {
        x -= 1;
    }
    while (x + 1) * (x + 1) <= n {
        x += 1;
    }
    x
}

pub fn splitmix64(mut z: u64) -> u64 {
    z = z.wrapping_add(0x9E37_79B9_7F4A_7C15);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

// ─────────────────────────── division polynomials ───────────────────────────

/// The `x`-only division polynomials `f_0 … f_max` of `E`:
/// `ψ_n = f_n` for odd `n`, `ψ_n = 2y·f_n` for even `n`.
pub fn division_polynomials(e: &Curve, max: usize) -> Vec<Poly> {
    let r = PolyRing { f: e.f };
    let f = e.f;
    let a = e.a;
    let b = e.b;
    // F = x³ + ax + b ; 16F²
    let big_f: Poly = PolyRing::trim(vec![b, a, 0, 1]);
    let f2 = r.mul(&big_f, &big_f);
    let sixteen_f2 = r.scale(&f2, 16 % f.p);
    let mut d: Vec<Poly> = Vec::with_capacity(max + 1);
    d.push(Vec::new()); // f_0 = 0
    d.push(PolyRing::constant(1)); // f_1
    d.push(PolyRing::constant(1)); // f_2  (ψ_2 = 2y)
                                   // f_3 = 3x⁴ + 6a x² + 12 b x − a²
    let a2 = f.mul(a, a);
    d.push(PolyRing::trim(vec![
        f.neg(a2),
        f.mul(12, b),
        f.mul(6, a),
        0,
        3 % f.p,
    ]));
    // f_4 = 2(x⁶ + 5a x⁴ + 20 b x³ − 5a² x² − 4ab x − 8b² − a³)
    let b2 = f.mul(b, b);
    let a3 = f.mul(a2, a);
    let inner = vec![
        f.neg(f.add(f.mul(8, b2), a3)),
        f.neg(f.mul(4, f.mul(a, b))),
        f.neg(f.mul(5, a2)),
        f.mul(20, b),
        f.mul(5, a),
        0,
        1,
    ];
    d.push(r.scale(&PolyRing::trim(inner), 2));
    for n in 5..=max {
        let m = n / 2;
        let poly = if n % 2 == 1 {
            // f_{2m+1}
            let fm3 = r.mul(&r.mul(&d[m], &d[m]), &d[m]);
            let fm1_3 = r.mul(&r.mul(&d[m + 1], &d[m + 1]), &d[m + 1]);
            let t1 = r.mul(&d[m + 2], &fm3);
            let t2 = r.mul(&d[m - 1], &fm1_3);
            if m % 2 == 1 {
                r.sub(&t1, &r.mul(&sixteen_f2, &t2))
            } else {
                r.sub(&r.mul(&sixteen_f2, &t1), &t2)
            }
        } else {
            // f_{2m} = f_m (f_{m+2} f_{m−1}² − f_{m−2} f_{m+1}²)
            let t1 = r.mul(&d[m + 2], &r.mul(&d[m - 1], &d[m - 1]));
            let t2 = r.mul(&d[m - 2], &r.mul(&d[m + 1], &d[m + 1]));
            r.mul(&d[m], &r.sub(&t1, &t2))
        };
        d.push(poly);
    }
    d
}

// ─────────────────────────── class data ───────────────────────────

/// Trace and Frobenius discriminant of `E`, with the small-prime census.
#[derive(Clone, Debug, Serialize)]
pub struct ClassData {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub j: u64,
    pub order: u128,
    pub order_is_prime: bool,
    /// `t = p + 1 − #E`.
    pub trace: i128,
    /// `D = t² − 4p < 0`.
    pub disc: i128,
    /// `D = f² D_K` with `D_K` fundamental, when the square part could be
    /// found by trial division; `None` otherwise.
    pub conductor: Option<u64>,
    pub fundamental_disc: Option<i128>,
    pub conductor_search_bound: u64,
    pub primes: Vec<PrimeCensus>,
}

/// One odd prime of the census.
#[derive(Clone, Debug, Serialize)]
pub struct PrimeCensus {
    pub ell: u64,
    /// `(D/ℓ)`: `1` split, `−1` inert, `0` ramified or `ℓ | f`.
    pub kronecker: i32,
    /// `ℓ² | D`: `ℓ` may divide the conductor (vertical edges exist).
    pub ell_squared_divides_disc: bool,
    pub divides_order: bool,
    /// Number of horizontal `ℓ`-isogenies from `E`: `1 + (D/ℓ)` when
    /// `ℓ ∤ f`, else `0`.
    pub horizontal_degree: u32,
    /// Frobenius eigenvalues mod `ℓ` (roots of `λ² − tλ + p`), when split
    /// or ramified.
    pub eigenvalues: Vec<u64>,
    /// Where `E` sits on its `ℓ`-volcano, for `ℓ² | D` (height ≥ 1).
    /// `None` when `ℓ² ∤ D` (no vertical edges at `ℓ`).
    pub volcano: Option<VolcanoLevel>,
}

/// The level of `E` on an `ℓ`-volcano of height ≥ 1 (`ℓ² | D_π`).  The
/// Frobenius discriminant alone fixes the height `⌊v_ℓ(D_π)/2⌋` and the
/// crater shape `1 + (D_K/ℓ)`, not the level: the level is read off the
/// number of `F_p`-rational `ℓ`-subgroups (`1` on the floor, whose one
/// edge ascends; `ℓ + 1` on the crater or an interior level).  Counted
/// here for `ℓ = 3` only, where a rational 3-subgroup is a rational root
/// of `ψ_3`; other `ℓ` stay `unclassified`.
#[derive(Clone, Debug, Serialize)]
pub struct VolcanoLevel {
    pub v_ell_disc: u32,
    pub height: u32,
    /// `(D_π / ℓ^{2·height}  over  ℓ)`: the crater has `1 + this` horizontal edges.
    pub kronecker_core: i32,
    pub rational_subgroups: Option<u64>,
    /// `floor`, `crater`, `crater-or-interior`, `unclassified` or `unexpected`.
    pub level: &'static str,
    /// Horizontal `ℓ`-isogenies from `E` itself, when the level is known.
    pub horizontal_here: Option<u32>,
}

impl ClassData {
    pub fn horizontal_primes(&self) -> impl Iterator<Item = &PrimeCensus> {
        self.primes
            .iter()
            .filter(|c| c.kronecker == 1 && !c.ell_squared_divides_disc && !c.divides_order)
    }

    /// Ramified primes `ℓ | D` with `ℓ² ∤ D` (so `ℓ ∤ f`): exactly one
    /// horizontal `ℓ`-isogeny, along the double Frobenius eigenline
    /// `λ = t/2 mod ℓ` (`1 + (D/ℓ) = 1`).
    pub fn ramified_primes(&self) -> impl Iterator<Item = &PrimeCensus> {
        self.primes
            .iter()
            .filter(|c| c.kronecker == 0 && !c.ell_squared_divides_disc && !c.divides_order)
    }
}

/// Trace, discriminant and the odd-prime census up to `ell_bound`, given
/// `#E` (counted here when `order` is `None`, which needs `p + 1 + 2√p`
/// group operations of baby-step giant-step: fine below about 2^62).
pub fn class_census(e: &Curve, order: Option<u128>, ell_bound: u64) -> Result<ClassData, String> {
    let p = e.f.p as u128;
    let order = match order {
        Some(n) => n,
        None => e
            .point_count()
            .ok_or("point count not pinned down by eight points")?,
    };
    // Hasse check.
    let w = 2 * isqrt_u128(p) + 2;
    if order + w < p + 1 || order > p + 1 + w {
        return Err(format!(
            "order {order} outside the Hasse interval of p = {p}"
        ));
    }
    let trace = (p as i128) + 1 - (order as i128);
    let disc = trace * trace - 4 * (p as i128);
    // Square part of D by trial division up to a bound.
    let bound: u64 = 1 << 20;
    let (conductor, fundamental_disc) = square_part(disc, bound);
    let mut primes = Vec::new();
    let mut ell = 3u64;
    while ell <= ell_bound {
        if is_prime_u64(ell) {
            let kron = jacobi(disc, ell as u128);
            let ell2 = (ell as i128) * (ell as i128);
            let ell_sq = disc.rem_euclid(ell2) == 0;
            let divides_order = order % (ell as u128) == 0;
            let mut eig = Vec::new();
            if kron >= 0 {
                let t_mod = trace.rem_euclid(ell as i128) as u64;
                let p_mod = (p % ell as u128) as u64;
                for lam in 0..ell {
                    // λ² − tλ + p ≡ 0
                    let v =
                        (lam as u128 * lam as u128 + p_mod as u128 + (ell as u128) * (ell as u128)
                            - (t_mod as u128 * lam as u128) % (ell as u128))
                            % ell as u128;
                    if v == 0 {
                        eig.push(lam);
                    }
                }
            }
            let horizontal = if ell_sq { 0 } else { (1 + kron) as u32 };
            let volcano = if ell_sq {
                Some(volcano_level(e, disc, ell)?)
            } else {
                None
            };
            primes.push(PrimeCensus {
                ell,
                kronecker: kron,
                ell_squared_divides_disc: ell_sq,
                divides_order,
                horizontal_degree: horizontal,
                eigenvalues: eig,
                volcano,
            });
        }
        ell += 2;
    }
    Ok(ClassData {
        p: e.f.p,
        a: e.a,
        b: e.b,
        j: e.j_invariant(),
        order,
        order_is_prime: order < (1u128 << 64) && is_prime_u64(order as u64),
        trace,
        disc,
        conductor,
        fundamental_disc,
        conductor_search_bound: bound,
        primes,
    })
}

/// The number of `F_p`-rational subgroups of order 3 of `E`: a 3-subgroup
/// `{O, P, −P}` is rational iff `x(P) ∈ F_p`, so this is the number of
/// roots of `ψ_3` in `F_p`, `deg gcd(ψ_3, x^p − x)`.
pub fn rational_3_subgroups(e: &Curve) -> Result<u64, String> {
    let r = PolyRing { f: e.f };
    let divs = division_polynomials(e, 3);
    let psi3 = r.monic(&divs[3])?;
    let x = PolyRing::x();
    let xp = r.powmod(&x, e.f.p as u128, &psi3)?;
    let g = r.gcd(&r.sub(&xp, &x), &psi3)?;
    Ok(PolyRing::degree(&g).unwrap_or(0) as u64)
}

/// [`VolcanoLevel`] of `E` at an odd prime `ℓ` with `ℓ² | disc`.
fn volcano_level(e: &Curve, disc: i128, ell: u64) -> Result<VolcanoLevel, String> {
    let l = ell as i128;
    let mut v = 0u32;
    let mut core = disc;
    while core.rem_euclid(l) == 0 {
        core /= l;
        v += 1;
    }
    let height = v / 2;
    // D_K-side part: strip exactly 2·height powers (one ℓ may remain when v is odd).
    let mut dk_side = disc;
    for _ in 0..2 * height {
        dk_side /= l;
    }
    let kronecker_core = jacobi(dk_side, ell as u128);
    let rational_subgroups = if ell == 3 {
        Some(rational_3_subgroups(e)?)
    } else {
        None
    };
    let (level, horizontal_here) = match rational_subgroups {
        None => ("unclassified", None),
        Some(1) => ("floor", Some(0)),
        Some(c) if c == ell + 1 && height == 1 => ("crater", Some((1 + kronecker_core) as u32)),
        Some(c) if c == ell + 1 => ("crater-or-interior", None),
        Some(_) => ("unexpected", None),
    };
    Ok(VolcanoLevel {
        v_ell_disc: v,
        height,
        kronecker_core,
        rational_subgroups,
        level,
        horizontal_here,
    })
}

/// `D = f²·D_K` with `D_K` fundamental, by trial division of `|D|` up to
/// `bound`.  Returns `None` when a cofactor above `bound²` remains whose
/// squarefreeness cannot be decided.
fn square_part(disc: i128, bound: u64) -> (Option<u64>, Option<i128>) {
    let mut n = disc.unsigned_abs();
    let mut f: u128 = 1;
    let mut core: u128 = 1;
    // factor 2 separately
    let mut e2 = 0u32;
    while n.is_multiple_of(2) {
        n /= 2;
        e2 += 1;
    }
    let mut q = 3u128;
    while q <= bound as u128 && q * q <= n {
        let mut e = 0u32;
        while n.is_multiple_of(q) {
            n /= q;
            e += 1;
        }
        if e > 0 {
            for _ in 0..(e / 2) {
                f *= q;
            }
            if e % 2 == 1 {
                core *= q;
            }
        }
        q += 2;
    }
    if n > 1 {
        if n < (bound as u128) * (bound as u128) {
            // the remaining cofactor is prime (all factors ≤ bound removed)
            core *= n;
        } else {
            let r = isqrt_u128(n);
            if r * r == n {
                f *= r; // a perfect square beyond the bound
            } else {
                return (None, None);
            }
        }
    }
    // odd part done; D_K ≡ 0 or 1 mod 4 decides how 2 splits between f and D_K
    let mut d_k: i128 = -(core as i128); // D < 0 always here
    let mut f2 = 0u32;
    let mut rem2 = e2;
    // d_k must be a fundamental discriminant: either d_k ≡ 1 mod 4 (odd), or 4·m with m ≡ 2,3 mod 4.
    // Peel off factors of 4 into f while the remaining discriminant stays ≡ 0 or 1 mod 4.
    while rem2 >= 2 {
        let candidate = d_k * (1i128 << rem2);
        let smaller = d_k * (1i128 << (rem2 - 2));
        let smaller_ok = smaller.rem_euclid(4) == 1
            || (smaller.rem_euclid(4) == 0 && matches!((smaller / 4).rem_euclid(4), 2 | 3));
        if smaller_ok {
            rem2 -= 2;
            f2 += 1;
        } else {
            let _ = candidate;
            break;
        }
    }
    d_k *= 1i128 << rem2;
    if d_k.rem_euclid(4) == 0 {
        let m = d_k / 4;
        if !matches!(m.rem_euclid(4), 2 | 3) {
            // not fundamental with this split; fall back to None rather than guess
            return (None, None);
        }
    } else if d_k.rem_euclid(4) != 1 {
        return (None, None);
    }
    let f_total = f * (1u128 << f2);
    (u64::try_from(f_total).ok(), Some(d_k))
}

// ─────────────────────────── kernel polynomials ───────────────────────────

/// The monic kernel polynomial of the `F_p`-rational subgroup
/// `{P ∈ E[ℓ] : π(P) = [λ]P}` for an odd prime `ℓ` and an eigenvalue `λ`
/// of Frobenius on `E[ℓ]`.  `divs` are the division polynomials
/// `f_0 … f_{2ℓ}` of `E`.
pub fn kernel_polynomial(e: &Curve, ell: u64, lambda: u64, divs: &[Poly]) -> Result<Poly, String> {
    if ell < 3 || ell.is_multiple_of(2) || !is_prime_u64(ell) {
        return Err(format!("ℓ = {ell} must be an odd prime"));
    }
    if ell as usize * 2 >= divs.len() {
        return Err(format!("need division polynomials up to f_{}", 2 * ell));
    }
    if lambda == 0 || lambda >= ell {
        return Err(format!("eigenvalue λ = {lambda} must lie in 1..ℓ"));
    }
    let r = PolyRing { f: e.f };
    let f = e.f;
    let p = f.p as u128;
    let d = (ell as usize - 1) / 2;
    let fl = r.monic(&divs[ell as usize])?;
    if PolyRing::degree(&fl) != Some((ell as usize * ell as usize - 1) / 2) {
        return Err(format!(
            "f_{ell} has degree {:?}, expected {}",
            PolyRing::degree(&fl),
            (ell * ell - 1) / 2
        ));
    }
    let big_f: Poly = PolyRing::trim(vec![e.b, e.a, 0, 1]);
    let x = PolyRing::x();
    let xp = r.powmod(&x, p, &fl)?;
    let xp_minus_x = r.sub(&xp, &x);
    let lam = lambda as usize;
    let fl_lam_sq = r.mulmod(&divs[lam], &divs[lam], &fl)?;
    let f_lm1_lp1 = r.mulmod(&divs[lam - 1], &divs[lam + 1], &fl)?;
    let four_f = r.scale(&big_f, 4);
    let num = if lam % 2 == 1 {
        // x_λ = x − 4F f_{λ−1} f_{λ+1} / f_λ²  ⇒  (x^p − x) f_λ² + 4F f_{λ−1} f_{λ+1}
        r.add(
            &r.mulmod(&xp_minus_x, &fl_lam_sq, &fl)?,
            &r.mulmod(&four_f, &f_lm1_lp1, &fl)?,
        )
    } else {
        // x_λ = x − f_{λ−1} f_{λ+1} / (4F f_λ²)  ⇒  (x^p − x)·4F·f_λ² + f_{λ−1} f_{λ+1}
        r.add(
            &r.mulmod(&r.mulmod(&xp_minus_x, &four_f, &fl)?, &fl_lam_sq, &fl)?,
            &f_lm1_lp1,
        )
    };
    let g = r.gcd(&fl, &num)?;
    let gdeg = PolyRing::degree(&g).unwrap_or(0);
    if gdeg == 0 {
        return Err(format!(
            "λ = {lambda} is not a Frobenius eigenvalue on E[{ell}] (gcd trivial)"
        ));
    }
    // y-refinement: y^p = y·F^{(p−1)/2}; y([λ]P) = y f_{2λ} / f_λ⁴ (λ odd),
    // y f_{2λ} / (16F² f_λ⁴) (λ even).
    let f_half = r.powmod(&big_f, (p - 1) / 2, &g)?;
    let fl4 = r.mulmod(
        &r.mulmod(&divs[lam], &divs[lam], &g)?,
        &r.mulmod(&divs[lam], &divs[lam], &g)?,
        &g,
    )?;
    let f2lam = r.rem(&divs[2 * lam], &g)?;
    let cond = if lam % 2 == 1 {
        r.sub(&r.mulmod(&f_half, &fl4, &g)?, &f2lam)
    } else {
        let f2 = r.mul(&big_f, &big_f);
        let sixteen_f2 = r.scale(&f2, 16 % f.p);
        r.sub(
            &r.mulmod(&r.mulmod(&f_half, &sixteen_f2, &g)?, &fl4, &g)?,
            &f2lam,
        )
    };
    let kernel = if cond.is_empty() {
        g
    } else {
        r.gcd(&g, &cond)?
    };
    if PolyRing::degree(&kernel) != Some(d) {
        return Err(format!(
            "kernel polynomial for λ = {lambda} has degree {:?}, expected {d} (x-gcd degree {gdeg})",
            PolyRing::degree(&kernel)
        ));
    }
    Ok(kernel)
}

// ─────────────────────────── the isogeny ───────────────────────────

/// A separable isogeny `φ: E → E'` of odd prime degree `ℓ` given by its
/// kernel polynomial, in Kohel's form of Vélu's formulas.
#[derive(Clone, Debug, Serialize)]
pub struct Isogeny {
    pub domain: Curve,
    pub codomain: Curve,
    pub ell: u64,
    /// The Frobenius eigenvalue whose eigenline is the kernel, when known.
    pub eigenvalue: Option<u64>,
    pub kernel: Poly,
    /// `x' = num / kernel²`.
    pub num: Poly,
    /// `dx'/dx = dnum / kernel³`, so `y' = y · dnum / kernel³`.
    pub dnum: Poly,
}

impl Isogeny {
    /// Vélu/Kohel from a monic kernel polynomial of degree `(ℓ−1)/2`.
    pub fn from_kernel(
        domain: Curve,
        ell: u64,
        kernel: Poly,
        eigenvalue: Option<u64>,
    ) -> Result<Self, String> {
        let r = PolyRing { f: domain.f };
        let f = domain.f;
        let d = (ell as usize - 1) / 2;
        let kernel = r.monic(&kernel)?;
        if PolyRing::degree(&kernel) != Some(d) {
            return Err(format!(
                "kernel polynomial degree {:?} ≠ (ℓ−1)/2 = {d}",
                PolyRing::degree(&kernel)
            ));
        }
        let coef = |i: usize| -> u64 { kernel.get(i).copied().unwrap_or(0) };
        // ψ = x^d − s1 x^{d−1} + s2 x^{d−2} − s3 x^{d−3} + …
        let s1 = if d >= 1 { f.neg(coef(d - 1)) } else { 0 };
        let s2 = if d >= 2 { coef(d - 2) } else { 0 };
        let s3 = if d >= 3 { f.neg(coef(d - 3)) } else { 0 };
        let p2 = f.sub(f.mul(s1, s1), f.mul(2, s2));
        let p3 = f.add(
            f.sub(f.mul(f.mul(s1, s1), s1), f.mul(3, f.mul(s1, s2))),
            f.mul(3, s3),
        );
        let dd = f.reduce(d as u128);
        let a = domain.a;
        let b = domain.b;
        let t = f.add(f.mul(6, p2), f.mul(f.mul(2, dd), a));
        let w = f.add(
            f.add(f.mul(10, p3), f.mul(6, f.mul(a, s1))),
            f.mul(4, f.mul(b, dd)),
        );
        let a2 = f.sub(a, f.mul(5, t));
        let b2 = f.sub(b, f.mul(7, w));
        let codomain = Curve::new(f.p, a2, b2)?;
        // N = (ℓx − 2s1)ψ² − 2(3x²+a)ψ'ψ − 4F(ψ''ψ − ψ'²)
        let psi = &kernel;
        let psi1 = r.derivative(psi);
        let psi2 = r.derivative(&psi1);
        let psi_sq = r.mul(psi, psi);
        let lin = PolyRing::trim(vec![f.neg(f.mul(2, s1)), f.reduce(ell as u128)]);
        let quad = PolyRing::trim(vec![a, 0, 3 % f.p]);
        let big_f: Poly = PolyRing::trim(vec![b, a, 0, 1]);
        let term1 = r.mul(&lin, &psi_sq);
        let term2 = r.scale(&r.mul(&quad, &r.mul(&psi1, psi)), 2);
        let term3 = r.scale(
            &r.mul(&big_f, &r.sub(&r.mul(&psi2, psi), &r.mul(&psi1, &psi1))),
            4,
        );
        let num = r.sub(&r.sub(&term1, &term2), &term3);
        // d(N/ψ²)/dx = (N'ψ − 2Nψ')/ψ³
        let dnum = r.sub(
            &r.mul(&r.derivative(&num), psi),
            &r.scale(&r.mul(&num, &psi1), 2),
        );
        Ok(Self {
            domain,
            codomain,
            ell,
            eigenvalue,
            kernel,
            num,
            dnum,
        })
    }

    /// The horizontal `ℓ`-isogeny with kernel the `λ`-eigenline, built from
    /// the division polynomials of the domain.
    pub fn horizontal(domain: Curve, ell: u64, lambda: u64) -> Result<Self, String> {
        let divs = division_polynomials(&domain, 2 * ell as usize);
        let kernel = kernel_polynomial(&domain, ell, lambda, &divs)?;
        Self::from_kernel(domain, ell, kernel, Some(lambda))
    }

    /// `φ(P)`.  Errors if `P` is in the kernel (`ψ(x_P) = 0`), which an
    /// `F_p`-point of order coprime to `ℓ` never is.
    pub fn apply(&self, pt: Pt) -> Result<Pt, String> {
        if pt.inf {
            return Ok(Pt::O);
        }
        let r = PolyRing { f: self.domain.f };
        let f = self.domain.f;
        let psi = r.eval(&self.kernel, pt.x);
        if psi == 0 {
            return Err("point lies in the kernel".into());
        }
        let inv = f.inv(psi)?;
        let inv2 = f.mul(inv, inv);
        let inv3 = f.mul(inv2, inv);
        let x2 = f.mul(r.eval(&self.num, pt.x), inv2);
        let y2 = f.mul(f.mul(pt.y, r.eval(&self.dnum, pt.x)), inv3);
        let out = Pt::new(x2, y2);
        if !self.codomain.is_on_curve(out) {
            return Err(format!(
                "φ({}, {}) = ({x2}, {y2}) is not on the codomain: the isogeny is wrong",
                pt.x, pt.y
            ));
        }
        Ok(out)
    }

    /// Checks on seeded points: images on `E'`, additivity, and
    /// `[n]φ(P) = O` for the given group order.  Returns the number of
    /// checks performed.
    pub fn verify(&self, order: u128, seed: u64, samples: u64) -> Result<u64, String> {
        let mut checks = 0u64;
        for i in 0..samples {
            let p1 = self.domain.seeded_point(seed, 2 * i);
            let p2 = self.domain.seeded_point(seed, 2 * i + 1);
            let q1 = self.apply(p1)?;
            let q2 = self.apply(p2)?;
            let sum = self.apply(self.domain.add(p1, p2))?;
            if sum != self.codomain.add(q1, q2) {
                return Err(format!("φ(P+Q) ≠ φ(P)+φ(Q) at sample {i}"));
            }
            if !self.codomain.mul(q1, order).inf {
                return Err(format!(
                    "[#E]φ(P) ≠ O at sample {i}: codomain order differs"
                ));
            }
            checks += 3;
        }
        Ok(checks)
    }

    /// The pullback `φ⁻¹: E'(F_p) → E(F_p)` on a group of prime order `n`
    /// coprime to `ℓ`: `[ℓ⁻¹]·ι(φ̂(P'))`, built from the dual isogeny
    /// (kernel = the image of the other eigenline, i.e. the `μ = p/λ`
    /// eigenline on `E'`) and the isomorphism `ι` from its codomain back
    /// to `E`.  Requires `eigenvalue` to be set.
    pub fn pullback(&self, order: u128) -> Result<Pullback, String> {
        let lam = self
            .eigenvalue
            .ok_or("pullback needs the kernel eigenvalue")?;
        let f = self.domain.f;
        let ell = self.ell;
        if order.is_multiple_of(ell as u128) {
            return Err("ℓ divides the group order: φ is not injective on E(F_p)".into());
        }
        // μ = p·λ⁻¹ mod ℓ
        let lam_inv = (1..ell)
            .find(|&x| (x * lam) % ell == 1)
            .ok_or("λ not invertible mod ℓ")?;
        let mu = ((f.p % ell) * lam_inv) % ell;
        let dual = Isogeny::horizontal(self.codomain, ell, mu)?;
        // isomorphism dual.codomain → self.domain: a'' = u⁴ a, b'' = u⁶ b
        let (a, b) = (self.domain.a, self.domain.b);
        let (a2, b2) = (dual.codomain.a, dual.codomain.b);
        if a == 0 || b == 0 {
            return Err("pullback through j = 0 or j = 1728 models is not implemented".into());
        }
        // u² = (b''·a)/(b·a'')
        let u_sq = f.mul(f.mul(b2, a), f.inv(f.mul(b, a2))?);
        if f.mul(f.mul(u_sq, u_sq), a) != a2 || f.mul(f.mul(f.mul(u_sq, u_sq), u_sq), b) != b2 {
            return Err(
                "dual codomain is not isomorphic to the domain by a scaling (u² inconsistent)"
                    .into(),
            );
        }
        let u = f
            .sqrt(u_sq)
            .ok_or("dual codomain is the quadratic twist of the domain: inconsistent")?;
        let u2_inv = f.inv(u_sq)?;
        let u3_inv = f.mul(u2_inv, f.inv(u)?);
        // ℓ⁻¹ mod n
        let n = order;
        let ell_inv = mod_inverse_u128(ell as u128, n).ok_or("ℓ not invertible mod n")?;
        // ι∘φ̂∘φ is [±ℓ] (the only automorphisms of a j ∉ {0, 1728} curve
        // are ±1, and the square root u of u² fixes ι only up to sign):
        // settle the sign on one seeded point, then every apply() re-checks.
        let mut pb = Pullback {
            forward: self.clone(),
            dual,
            u2_inv,
            u3_inv,
            ell_inv,
            order: n,
            negate: false,
        };
        let probe = self.codomain.seeded_point(0x5EED, 0);
        let back = pb.raw_apply(probe)?;
        let img = self.apply(back)?;
        if img == probe {
            Ok(pb)
        } else if img == self.codomain.neg(probe) {
            pb.negate = true;
            Ok(pb)
        } else {
            Err("ι∘φ̂∘φ is not [±ℓ]: dual or isomorphism wrong".into())
        }
    }
}

/// `φ⁻¹` as the composition `[ℓ⁻¹] ∘ ι ∘ φ̂`.
#[derive(Clone, Debug, Serialize)]
pub struct Pullback {
    pub forward: Isogeny,
    pub dual: Isogeny,
    pub u2_inv: u64,
    pub u3_inv: u64,
    pub ell_inv: u128,
    pub order: u128,
    /// `ι∘φ̂∘φ = [−ℓ]` rather than `[ℓ]`.
    pub negate: bool,
}

impl Pullback {
    fn raw_apply(&self, pt: Pt) -> Result<Pt, String> {
        let f = self.forward.domain.f;
        let q = self.dual.apply(pt)?;
        let iota = Pt::new(f.mul(q.x, self.u2_inv), f.mul(q.y, self.u3_inv));
        if !self.forward.domain.is_on_curve(iota) {
            return Err("ι(φ̂(P')) is not on E".into());
        }
        let back = self.forward.domain.mul(iota, self.ell_inv);
        Ok(if self.negate {
            self.forward.domain.neg(back)
        } else {
            back
        })
    }

    /// `φ⁻¹(P')`, checked by `φ(φ⁻¹(P')) = P'`.
    pub fn apply(&self, pt: Pt) -> Result<Pt, String> {
        if pt.inf {
            return Ok(Pt::O);
        }
        let back = self.raw_apply(pt)?;
        if self.forward.apply(back)? != pt {
            return Err("φ(φ⁻¹(P')) ≠ P'".into());
        }
        Ok(back)
    }
}

fn mod_inverse_u128(a: u128, m: u128) -> Option<u128> {
    // extended Euclid in i128 (m < 2^127 in practice here: orders are ≤ 2^65)
    let (mut old_r, mut r) = (a as i128, m as i128);
    let (mut old_s, mut s) = (1i128, 0i128);
    while r != 0 {
        let q = old_r / r;
        (old_r, r) = (r, old_r - q * r);
        (old_s, s) = (s, old_s - q * s);
    }
    if old_r != 1 {
        return None;
    }
    Some(old_s.rem_euclid(m as i128) as u128)
}

// ─────────────────────────── model census ───────────────────────────

/// What an `F_p`-isomorphism can do to the model of a curve.
#[derive(Clone, Debug, Serialize)]
pub struct ModelCensus {
    pub j: u64,
    /// `a = −3` reachable by `(x, y) ↦ (u²x, u³y)`: `−3/a` is a fourth power.
    pub a_minus_3_model: bool,
    /// The smallest `|a|` (balanced) reachable, searched over `|a| ≤ bound`.
    pub smallest_abs_a: Option<i128>,
    pub smallest_abs_a_bound: u64,
    /// `a = 0` (`j = 0`) or `b = 0` (`j = 1728`).
    pub j_is_0: bool,
    pub j_is_1728: bool,
    /// Bits of the balanced coefficients of the model as given.
    pub a_bits: u32,
    pub b_bits: u32,
    /// Rational 2-torsion exists iff `x³ + ax + b` has a root: needed for
    /// Montgomery and Edwards models; always false for odd order.
    pub has_rational_2_torsion: bool,
}

pub fn model_census(e: &Curve, bound: u64) -> ModelCensus {
    let f = e.f;
    let j = e.j_invariant();
    let a_minus_3 = if e.a == 0 {
        false
    } else {
        let ratio = f.mul(f.neg(3 % f.p), f.inv(e.a).expect("a ≠ 0"));
        f.is_kth_power(ratio, 4)
    };
    let mut smallest: Option<i128> = None;
    if e.a != 0 {
        let a_inv = f.inv(e.a).expect("a ≠ 0");
        'search: for mag in 1..=bound {
            for sign in [1i128, -1] {
                let target = f.from_i128(sign * mag as i128);
                if f.is_kth_power(f.mul(target, a_inv), 4) {
                    smallest = Some(sign * mag as i128);
                    break 'search;
                }
            }
        }
    } else {
        smallest = Some(0);
    }
    // rational 2-torsion: does x³ + ax + b have a root?  gcd(F, x^p − x) non-trivial.
    let r = PolyRing { f };
    let big_f: Poly = PolyRing::trim(vec![e.b, e.a, 0, 1]);
    let xp = r
        .powmod(&PolyRing::x(), f.p as u128, &big_f)
        .unwrap_or_default();
    let g = r
        .gcd(&big_f, &r.sub(&xp, &PolyRing::x()))
        .unwrap_or_default();
    let has_2tors = PolyRing::degree(&g).unwrap_or(0) >= 1;
    let bits = |v: u64| -> u32 {
        let bal = f.balanced(v).unsigned_abs();
        128 - bal.leading_zeros()
    };
    ModelCensus {
        j,
        a_minus_3_model: a_minus_3,
        smallest_abs_a: smallest,
        smallest_abs_a_bound: bound,
        j_is_0: e.a == 0,
        j_is_1728: e.b == 0,
        a_bits: bits(e.a),
        b_bits: bits(e.b),
        has_rational_2_torsion: has_2tors,
    }
}

// ─────────────────────────── curve generators ───────────────────────────

/// The P-256-shaped toy curve at `bits` bits: `p` the largest prime below
/// `2^bits` with `p ≡ 3 (mod 4)` (as for P-256), `a = −3`, and `b` the
/// smallest positive integer giving a prime group order whose Frobenius
/// discriminant is not `−3·□` or `−4·□` (so the curve is not isogenous to
/// a `j ∈ {0, 1728}` curve: no automorphism shortcut in the class).
pub fn p256_shaped_toy(bits: u32) -> Result<(Curve, u128), String> {
    if !(10..=62).contains(&bits) {
        return Err("bits must lie in 10..=62".into());
    }
    let mut p = (1u64 << bits) - 1;
    while !(p % 4 == 3 && is_prime_u64(p)) {
        p -= 2;
    }
    p256_shaped_over(p)
}

/// The P-256-shaped curve over a given prime `p`: `a = −3` and the
/// smallest `b ≥ 1` with prime order and a Frobenius discriminant that is
/// not `−3·□` or `−4·□`.  Point counting is `O(p^{1/4})` per candidate, so
/// this is fine up to `p < 2^64` (about `ln p` candidates are tried).
pub fn p256_shaped_over(p: u64) -> Result<(Curve, u128), String> {
    let f = Fp::new(p)?;
    let a = f.neg(3);
    for b in 1u64..p {
        let Ok(e) = Curve::new(p, a, b) else { continue };
        let Some(n) = e.point_count() else { continue };
        if n >= (1u128 << 64) || !is_prime_u64(n as u64) {
            continue;
        }
        let t = p as i128 + 1 - n as i128;
        let d_pos = (4 * p as i128 - t * t) as u128;
        let sq = |m: u128| {
            let r = isqrt_u128(m);
            r * r == m
        };
        if sq(d_pos) || (d_pos.is_multiple_of(3) && sq(d_pos / 3)) {
            continue;
        }
        return Ok((e, n));
    }
    Err(format!("no prime-order a = −3 curve over F_{p}"))
}

// ─────────────────────────── the walk ───────────────────────────

/// One horizontal neighbour of a curve, fully verified.
#[derive(Clone, Debug, Serialize)]
pub struct Neighbour {
    pub ell: u64,
    pub eigenvalue: u64,
    pub codomain: Curve,
    pub j: u64,
    pub model: ModelCensus,
    pub checks: u64,
    /// The transported generator and target, when an instance was given.
    pub generator: Option<Pt>,
    pub target: Option<Pt>,
}

/// The horizontal neighbours of `e` across the first `count` split odd
/// primes of the census (both eigenlines each), with the ECDLP instance
/// `(generator, target)` transported along every isogeny and every
/// isogeny verified on `samples` seeded point pairs.
pub fn horizontal_neighbours(
    e: &Curve,
    census: &ClassData,
    count: usize,
    instance: Option<(Pt, Pt)>,
    seed: u64,
    samples: u64,
    model_bound: u64,
) -> Result<Vec<Neighbour>, String> {
    let mut out = Vec::new();
    for pc in census.horizontal_primes().take(count) {
        for &lam in &pc.eigenvalues {
            let iso = Isogeny::horizontal(*e, pc.ell, lam)?;
            let checks = iso.verify(census.order, seed ^ pc.ell, samples)?;
            let (g, q) = match instance {
                Some((g, q)) => (Some(iso.apply(g)?), Some(iso.apply(q)?)),
                None => (None, None),
            };
            out.push(Neighbour {
                ell: pc.ell,
                eigenvalue: lam,
                codomain: iso.codomain,
                j: iso.codomain.j_invariant(),
                model: model_census(&iso.codomain, model_bound),
                checks,
                generator: g,
                target: q,
            });
        }
    }
    Ok(out)
}

// ─────────────────────────── helpers for the measurement ───────────────────────────

/// The `F_p`-isomorphic model `E_u: y² = x³ + u⁴a x + u⁶b` with the map
/// `(x, y) ↦ (u²x, u³y)`: the "same curve, new coordinates" control.
pub fn rescale(e: &Curve, u: u64) -> Result<(Curve, impl Fn(Pt) -> Pt), String> {
    let f = e.f;
    let u = u % f.p;
    if u == 0 {
        return Err("rescaling needs u ≠ 0".into());
    }
    let u2 = f.mul(u, u);
    let u3 = f.mul(u2, u);
    let u4 = f.mul(u2, u2);
    let u6 = f.mul(u3, u3);
    let eu = Curve::new(f.p, f.mul(u4, e.a), f.mul(u6, e.b))?;
    Ok((eu, move |pt: Pt| {
        if pt.inf {
            Pt::O
        } else {
            Pt::new(f.mul(u2, pt.x), f.mul(u3, pt.y))
        }
    }))
}

/// The `size` smallest abscissae carrying a point, both signs: the
/// `prime-abscissa` base of `ic_boundary`, on any `p < 2^64`.
pub fn abscissa_base(e: &Curve, size: usize) -> Vec<Pt> {
    let mut out = Vec::with_capacity(2 * size);
    let mut x = 1u64;
    let mut n = 0usize;
    while n < size && x < e.f.p {
        if let Some(y) = e.f.sqrt(e.rhs(x)) {
            let y = y.min(e.f.neg(y));
            out.push(Pt::new(x, y));
            if y != 0 {
                out.push(Pt::new(x, e.f.neg(y)));
            }
            n += 1;
        }
        x += 1;
    }
    out
}

/// How many targets decompose as a sum of `m ∈ {2, 3}` signed base points
/// (with repetition allowed, as the `mitm`/`rep-join` oracles count), by
/// exhaustive lookup.  Returns per-target flags so two curves can be
/// compared target by target.
pub fn decomposable(e: &Curve, base: &[Pt], targets: &[Pt], m: u32) -> Vec<bool> {
    use std::collections::HashSet;
    let key = |p: Pt| (p.x, p.y, p.inf);
    let set: HashSet<(u64, u64, bool)> = base.iter().map(|&p| key(p)).collect();
    match m {
        2 => targets
            .iter()
            .map(|&r| base.iter().any(|&p| set.contains(&key(e.add(r, e.neg(p))))))
            .collect(),
        3 => {
            let mut pairs: HashSet<(u64, u64, bool)> =
                HashSet::with_capacity(base.len() * base.len() / 2);
            for (i, &p) in base.iter().enumerate() {
                for &q in &base[i..] {
                    pairs.insert(key(e.add(p, q)));
                }
            }
            targets
                .iter()
                .map(|&r| {
                    base.iter()
                        .any(|&p| pairs.contains(&key(e.add(r, e.neg(p)))))
                })
                .collect()
        }
        _ => vec![false; targets.len()],
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn pullback_of_a_far_base_preserves_decomposability_exactly() {
        // transport-invariance lemma, checked target by target on the 12-bit toy
        let (e0, n) = super::p256_shaped_toy(12).unwrap();
        let census = super::class_census(&e0, Some(n), 60).unwrap();
        let pc = census.horizontal_primes().next().expect("a split prime");
        let iso = super::Isogeny::horizontal(e0, pc.ell, pc.eigenvalues[0]).unwrap();
        let pb = iso.pullback(n).unwrap();
        let g = e0.first_point(1).unwrap();
        let targets: Vec<super::Pt> = (1..40u128).map(|k| e0.mul(g, 7 * k + 3)).collect();
        let far_base = super::abscissa_base(&iso.codomain, 12);
        let pulled: Vec<super::Pt> = far_base.iter().map(|&p| pb.apply(p).unwrap()).collect();
        let far_targets: Vec<super::Pt> = targets.iter().map(|&r| iso.apply(r).unwrap()).collect();
        for m in [2, 3] {
            let a = super::decomposable(&iso.codomain, &far_base, &far_targets, m);
            let b = super::decomposable(&e0, &pulled, &targets, m);
            assert_eq!(a, b, "m = {m}");
        }
        // the isomorphic control keeps the logarithm and the curve
        let (eu, map) = super::rescale(&e0, 5).unwrap();
        assert_eq!(eu.j_invariant(), e0.j_invariant());
        assert_eq!(map(e0.mul(g, 1234)), eu.mul(map(g), 1234));
    }

    use super::*;

    fn small_curve() -> (Curve, u128) {
        // y² = x³ − 3x + 7 over F_10007
        let e = Curve::new(10007, 10004, 7).unwrap();
        let n = e.point_count().unwrap();
        // brute-force check of the count
        let mut brute = 1u128;
        for x in 0..10007u64 {
            brute += (1 + e.f.legendre(e.rhs(x))) as u128;
        }
        assert_eq!(n, brute);
        (e, n)
    }

    #[test]
    fn field_basics() {
        let f = Fp::new(1_000_003).unwrap();
        for a in [1u64, 2, 12345, 999_999] {
            assert_eq!(f.mul(a, f.inv(a).unwrap()), 1);
            let sq = f.mul(a, a);
            let r = f.sqrt(sq).unwrap();
            assert!(r == a || r == f.neg(a));
        }
        assert!(is_prime_u64(18446744069414584321));
        assert!(!is_prime_u64(18446744069414584323));
        assert_eq!(jacobi(-3, 7), 1); // −3 ≡ 4 = 2² mod 7
        assert_eq!(jacobi(2, 5), -1);
    }

    #[test]
    fn point_count_matches_brute_force() {
        let (_, _) = small_curve();
    }

    /// S59 (p = 2^58 − 27, prime order): `v_3(D_π) = 2` and `D_π/9 ≡ 1 (mod 3)`,
    /// so 3 splits in `K` and the 3-volcano has height one with a two-edge
    /// crater; the census must find exactly one rational 3-subgroup, i.e.
    /// S59 on the floor: its one 3-isogeny ascends and no horizontal
    /// 3-isogeny leaves S59 itself.
    #[test]
    fn s59_sits_on_the_floor_of_its_height_one_3_volcano() {
        let p = 288_230_376_151_711_813u64;
        let e = Curve::new(p, p - 3, 45).unwrap();
        let census = class_census(&e, Some(288_230_376_812_331_673u128), 3).unwrap();
        let three = &census.primes[0];
        assert_eq!(three.ell, 3);
        assert!(three.ell_squared_divides_disc);
        let v = three.volcano.as_ref().expect("3² | D gives a volcano level");
        assert_eq!((v.v_ell_disc, v.height, v.kronecker_core), (2, 1, 1));
        assert_eq!(v.rational_subgroups, Some(1));
        assert_eq!((v.level, v.horizontal_here), ("floor", Some(0)));
    }

    /// Over small fields both levels occur: every curve with `9 | D_π` has
    /// one rational 3-subgroup (floor) or four (crater/interior), and the
    /// gcd count matches evaluating `ψ_3` at every `x ∈ F_p`.
    #[test]
    fn three_volcano_levels_match_brute_force_over_small_fields() {
        let (mut floors, mut craters) = (0, 0);
        for p in [67u64, 79, 103, 127, 151, 163, 199, 211, 223, 271] {
            for a in 1..p {
                for b in 1..p {
                    let Ok(e) = Curve::new(p, a, b) else { continue };
                    let Some(n) = e.point_count() else { continue };
                    let t = p as i128 + 1 - n as i128;
                    let d = t * t - 4 * p as i128;
                    if d.rem_euclid(9) != 0 || n % 3 == 0 {
                        continue;
                    }
                    let census = class_census(&e, Some(n), 3).unwrap();
                    let v = census.primes[0].volcano.as_ref().unwrap();
                    // brute force: a 3-subgroup {O, P, −P} is Galois-stable iff
                    // x(P) ∈ F_p (P itself may live on the twist), i.e. iff
                    // ψ_3(x) = 0 has that root in F_p: evaluate ψ_3 at every x.
                    let r = PolyRing { f: e.f };
                    let psi3 = division_polynomials(&e, 3)[3].clone();
                    let brute = (0..p).filter(|&x| r.eval(&psi3, x) == 0).count() as u64;
                    assert_eq!(v.rational_subgroups, Some(brute), "p={p} a={a} b={b}");
                    match v.level {
                        "floor" => floors += 1,
                        "crater" | "crater-or-interior" => craters += 1,
                        other => panic!("unexpected level {other} at p={p} a={a} b={b}"),
                    }
                    if floors > 0 && craters > 0 && floors + craters > 12 {
                        return;
                    }
                }
            }
        }
        assert!(floors > 0 && craters > 0, "floors {floors} craters {craters}");
    }

    #[test]
    fn division_polynomial_roots_are_torsion() {
        let (e, _) = small_curve();
        let divs = division_polynomials(&e, 10);
        let r = PolyRing { f: e.f };
        // every F_p-root x of f_n with (x, y) on the curve is an n-torsion abscissa
        for n in [3usize, 5, 7] {
            assert_eq!(PolyRing::degree(&divs[n]), Some((n * n - 1) / 2));
            for x in 0..e.p() {
                if r.eval(&divs[n], x) == 0 {
                    if let Some(y) = e.f.sqrt(e.rhs(x)) {
                        let pt = Pt::new(x, y);
                        assert!(
                            e.mul(pt, n as u128).inf,
                            "f_{n} root {x} is not {n}-torsion"
                        );
                    }
                }
            }
        }
        // f_4 = 2(x⁶ + …) has degree 6
        assert_eq!(PolyRing::degree(&divs[4]), Some(6));
        assert_eq!(PolyRing::degree(&divs[6]), Some(16));
    }

    #[test]
    fn two_is_inert_for_odd_order() {
        let (e, n) = small_curve();
        let c = class_census(&e, Some(n), 3).unwrap();
        if n % 2 == 1 {
            assert_eq!(c.disc.rem_euclid(8), 5);
        }
    }

    #[test]
    fn horizontal_isogeny_is_a_verified_homomorphism() {
        let (e, n) = p256_shaped_toy(16).unwrap();
        let c = class_census(&e, Some(n), 60).unwrap();
        assert!(c.order_is_prime);
        let mut tested = 0;
        for pc in c.horizontal_primes().take(3) {
            assert_eq!(pc.eigenvalues.len(), 2, "split ℓ has two eigenvalues");
            for &lam in &pc.eigenvalues {
                let iso = Isogeny::horizontal(e, pc.ell, lam).unwrap();
                iso.verify(n, 7, 8).unwrap();
                assert_ne!(iso.codomain.j_invariant(), e.j_invariant());
                // the codomain has the same number of points (checked by annihilation
                // of transported points in verify); its census has the same discriminant
                let c2 = class_census(&iso.codomain, Some(n), 10).unwrap();
                assert_eq!(c2.disc, c.disc);
                // pullback round trip on a few points
                let pb = iso.pullback(n).unwrap();
                for i in 0..5u64 {
                    let q = iso.codomain.seeded_point(99, i);
                    let back = pb.apply(q).unwrap();
                    assert_eq!(iso.apply(back).unwrap(), q);
                }
                // transport preserves the logarithm
                let g = e.seeded_point(1, 0);
                let k = 12345u128 % n;
                let q = e.mul(g, k);
                let g2 = iso.apply(g).unwrap();
                let q2 = iso.apply(q).unwrap();
                assert_eq!(iso.codomain.mul(g2, k), q2);
                tested += 1;
            }
        }
        assert!(tested >= 2, "at least one split prime below 60");
    }

    #[test]
    fn kernel_polynomial_rejects_non_eigenvalue() {
        let (e, n) = p256_shaped_toy(14).unwrap();
        let c = class_census(&e, Some(n), 40).unwrap();
        let pc = c.horizontal_primes().next().unwrap();
        let divs = division_polynomials(&e, 2 * pc.ell as usize);
        let bad = (1..pc.ell).find(|l| !pc.eigenvalues.contains(l)).unwrap();
        assert!(kernel_polynomial(&e, pc.ell, bad, &divs).is_err());
    }

    #[test]
    fn modular_polynomial_cross_check_small_levels() {
        use crate::cryptanalysis::modular_polynomial::phi_prime;
        use num_bigint::BigInt;
        use num_traits::{ToPrimitive, Zero};
        let (e, n) = p256_shaped_toy(14).unwrap();
        let c = class_census(&e, Some(n), 8).unwrap();
        let f = e.f;
        for pc in c.horizontal_primes() {
            if pc.ell > 7 {
                continue;
            }
            let phi = phi_prime(pc.ell as u32).unwrap();
            for &lam in &pc.eigenvalues {
                let iso = Isogeny::horizontal(e, pc.ell, lam).unwrap();
                let (j1, j2) = (e.j_invariant(), iso.codomain.j_invariant());
                let mut acc = 0u64;
                let deg = (pc.ell + 1) as u32;
                for i in 0..=deg {
                    for jj in 0..=deg {
                        let cij: BigInt = phi.coeff(i, jj);
                        if cij.is_zero() {
                            continue;
                        }
                        let cm = (cij % BigInt::from(f.p) + BigInt::from(f.p)) % BigInt::from(f.p);
                        let cm = cm.to_u64().unwrap();
                        let term = f.mul(cm, f.mul(f.pow(j1, i as u128), f.pow(j2, jj as u128)));
                        acc = f.add(acc, term);
                    }
                }
                assert_eq!(acc, 0, "Φ_{}(j, j') ≠ 0 mod p", pc.ell);
            }
        }
    }

    #[test]
    fn goldilocks_field_arithmetic_and_census() {
        let p = 18446744069414584321u64;
        let f = Fp::new(p).unwrap();
        let a = p - 12345;
        assert_eq!(f.mul(a, f.inv(a).unwrap()), 1);
        // a small curve over Goldilocks is too large to count here; the
        // census only needs the order, so feed a fake Hasse-valid one and
        // check the arithmetic of the census itself.
        let e = Curve::new(p, p - 3, 5).unwrap();
        let fake_order = p as u128 + 1 - 7; // trace 7
        let c = class_census(&e, Some(fake_order), 30).unwrap();
        assert_eq!(c.trace, 7);
        assert_eq!(c.disc, 49 - 4 * p as i128);
    }
}
