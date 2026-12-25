//! Genus-generic hyperelliptic Jacobian arithmetic over any finite field
//! [`Fp`] (prime, binary or odd extension): Mumford representation and
//! Cantor's algorithm on dense [`Poly`]s.
//!
//! Model: `C : y² + h(x) y = f(x)`, `f` monic of degree `2g + 1`,
//! `deg h ≤ g` (imaginary model, one rational point `∞`); `h = 0` in odd
//! characteristic as a rule, `h ≠ 0` in characteristic 2. A reduced divisor
//! is a pair `(u, v)` with `u` monic, `deg v < deg u ≤ g`,
//! `u | v² + hv − f`; the identity is `(1, 0)`, negation is
//! `(u, −h − v mod u)`. Every class has exactly one reduced representative,
//! so structural equality is class equality.
//!
//! Composition (Cantor, Koblitz's form for any characteristic):
//! ```text
//!   d₁ = gcd(u₁, u₂) = e₁u₁ + e₂u₂
//!   d  = gcd(d₁, v₁ + v₂ + h) = c₁d₁ + c₂(v₁ + v₂ + h)
//!   s₁ = c₁e₁, s₂ = c₁e₂, s₃ = c₂
//!   u  = u₁u₂ / d²
//!   v  = (s₁u₁v₂ + s₂u₂v₁ + s₃(v₁v₂ + f)) / d   mod u
//! ```
//! Reduction, while `deg u > g`: `u ← monic((f − hv − v²)/u)`,
//! `v ← (−h − v) mod u`. Nonsingularity: `4f + h²` squarefree in odd
//! characteristic; `gcd(h, f'² + h'² f) = 1` in characteristic 2.
//!
//! Costs grow like `O(g²)` field multiplications per polynomial operation
//! and `O(g)` reduction steps, i.e. `O(g³)` per group operation at genus
//! `g` with schoolbook polynomials (Karatsuba above the threshold in
//! [`Poly::mul`]). At `g = 131` a group operation is a few million field
//! multiplications; this is the reference path, not a tuned one.
//!
//! Compared with [`crate::prime_hyperelliptic`] (BigUint coefficients,
//! genus-2 counting utilities), this engine is the `p < 2^32` fast path
//! for any genus; both implement the same mathematics and the tests check
//! them against each other.

use std::cell::Cell;

use rand::RngCore;

use super::ext::{mth_roots, Fq};
use super::fp::{Fe, Fp};
use super::poly::Poly;
use super::{HgError, JacobianGroup};

/// `C : y² + h y = f(x)` over `F_q`, `deg f = 2g + 1` monic, `deg h ≤ g`.
#[derive(Clone, Debug)]
pub struct HyperellipticCurve {
    pub field: Fp,
    pub f: Poly,
    /// `h(x)`; zero for the odd-characteristic model `y² = f`.
    pub h: Poly,
    pub genus: u32,
    ops: Cell<u64>,
    /// Enumerate the degree-1 places by Euler's criterion and a square root
    /// instead of the generic extension-polynomial root finder (`--fast-places`;
    /// see [`HyperellipticCurve::fast_degree_one_places`]). Same places, same
    /// random draws; off by default.
    fast_places: Cell<bool>,
    /// Test whether a reduced divisor's Mumford `u(x)` is `1`-smooth with the
    /// discriminant-accelerated [`Poly::is_1_smooth_fast`] instead of the
    /// generic squarefree + distinct-degree Frobenius (`--fast-smooth`). The
    /// same accept/reject decision and no random draws, so the relations, the
    /// logarithm and the counted group operations are identical; only the
    /// field operations and time of the per-trial smoothness test change.
    /// Off by default.
    fast_smooth: Cell<bool>,
    /// Exact staged smoothness test (`--staged-smooth`, G8-R): uses
    /// [`Poly::is_smooth_staged`] with squarefree fast-path and early
    /// irreducibility rejection. Off by default.
    staged_smooth: Cell<bool>,
    /// Use the explicit genus-3 addition and doubling formulas
    /// ([`super::explicit_add`]) for the generic weight-3 case of
    /// `y² = f(x)`, `deg f = 7`, `h = 0`, instead of generic Cantor
    /// composition and reduction (`--explicit-add`). Same divisors, same
    /// `group_ops`; off by default.
    explicit_add: Cell<bool>,
    /// Number of times the explicit path declined (non-generic configuration)
    /// and fell back to Cantor, while [`Self::explicit_add`] was on.
    explicit_fallbacks: Cell<u64>,
}

/// A reduced Mumford divisor `(u, v)`.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct Divisor {
    pub u: Poly,
    pub v: Poly,
}

impl Divisor {
    pub fn identity() -> Self {
        Self {
            u: Poly::one(),
            v: Poly::zero(),
        }
    }

    pub fn is_identity(&self) -> bool {
        self.u.is_one()
    }

    /// Degree of the effective part (`deg u`).
    pub fn degree(&self) -> usize {
        self.u.degree().unwrap_or(0)
    }
}

impl HyperellipticCurve {
    /// Checked construction of `y² = f(x)` (odd characteristic), `f` monic
    /// squarefree of odd degree `2g + 1 ≥ 3`.
    pub fn new(field: Fp, f: Poly) -> Result<Self, HgError> {
        Self::with_h(field, Poly::zero(), f)
    }

    /// Checked construction of `y² + h y = f(x)`: `f` monic of odd degree
    /// `2g + 1 ≥ 3`, `deg h ≤ g`, the affine curve nonsingular; `h ≠ 0` in
    /// characteristic 2.
    pub fn with_h(field: Fp, h: Poly, f: Poly) -> Result<Self, HgError> {
        let d = f.degree().ok_or(HgError::BadCurve("f is zero"))?;
        if d < 3 || d.is_multiple_of(2) {
            return Err(HgError::BadCurve("deg f must be odd and at least 3"));
        }
        if !f.is_monic() {
            return Err(HgError::BadCurve("f must be monic"));
        }
        let g = (d - 1) / 2;
        if h.deg() > g as isize {
            return Err(HgError::BadCurve("deg h must be at most the genus"));
        }
        if field.char_two() {
            if h.is_zero() {
                return Err(HgError::BadCurve(
                    "characteristic 2 needs y^2 + h(x) y = f(x) with h nonzero",
                ));
            }
            // Singular points: h(x) = 0 and f'(x)² + h'(x)² f(x) = 0.
            let fd = f.derivative(&field);
            let hd = h.derivative(&field);
            let test = fd.sqr(&field).add(&hd.sqr(&field).mul(&f, &field), &field);
            if !h.gcd(&test, &field).is_constant() {
                return Err(HgError::BadCurve("the curve is singular"));
            }
        } else {
            // 4f + h² squarefree.
            let four = field.reduce_u64(4);
            let disc = f.mul_scalar(four, &field).add(&h.sqr(&field), &field);
            if !disc.is_squarefree(&field) {
                return Err(HgError::BadCurve(if h.is_zero() {
                    "f must be squarefree"
                } else {
                    "4f + h^2 must be squarefree"
                }));
            }
        }
        Ok(Self {
            field,
            f,
            h,
            genus: g as u32,
            ops: Cell::new(0),
            fast_places: Cell::new(false),
            fast_smooth: Cell::new(false),
            staged_smooth: Cell::new(false),
            explicit_add: Cell::new(false),
            explicit_fallbacks: Cell::new(0),
        })
    }

    /// A random curve of the requested genus: random monic squarefree `f`
    /// with `h = 0` in odd characteristic; in characteristic 2 a random
    /// nonzero `h` of degree `≤ g` and a random monic `f`, redrawn until
    /// nonsingular.
    pub fn random(field: Fp, genus: u32, rng: &mut impl RngCore) -> Result<Self, HgError> {
        if genus == 0 {
            return Err(HgError::BadCurve("genus must be positive"));
        }
        let n = 2 * genus as usize + 1;
        if field.char_two() {
            for _ in 0..1000 {
                let h = Poly::random(genus as usize, &field, rng);
                if h.is_zero() {
                    continue;
                }
                let f = Poly::random_monic(n, &field, rng);
                if let Ok(c) = Self::with_h(field, h, f) {
                    return Ok(c);
                }
            }
            return Err(HgError::BadCurve("no nonsingular curve drawn"));
        }
        let f = Poly::random_squarefree_monic(n, &field, rng);
        Self::new(field, f)
    }

    /// `v² + h v − f`.
    fn curve_poly(&self, v: &Poly) -> Poly {
        let k = &self.field;
        let mut r = v.sqr(k);
        if !self.h.is_zero() {
            r = r.add(&self.h.mul(v, k), k);
        }
        r.sub(&self.f, k)
    }

    /// Validate a reduced divisor against this curve.
    pub fn validate(&self, d: &Divisor) -> Result<(), HgError> {
        if d.u.is_zero() || !d.u.is_monic() {
            return Err(HgError::BadDivisor("u must be monic and nonzero"));
        }
        if d.degree() > self.genus as usize {
            return Err(HgError::BadDivisor("deg u exceeds the genus"));
        }
        if d.v.deg() >= d.u.deg() {
            return Err(HgError::BadDivisor("deg v must be below deg u"));
        }
        let rhs = self.curve_poly(&d.v);
        if !rhs.rem(&d.u, &self.field).is_zero() {
            return Err(HgError::BadDivisor("u does not divide v² + hv − f"));
        }
        Ok(())
    }

    fn bump(&self) {
        self.ops.set(self.ops.get() + 1);
    }

    /// Switch the degree-1 place enumeration of the factor base (and of the
    /// plan's count of places) to [`Self::fast_degree_one_places`].
    pub fn set_fast_places(&self, on: bool) {
        self.fast_places.set(on);
    }

    /// Switch the group law to the explicit genus-3 formulas
    /// ([`super::explicit_add`]) for the generic weight-3 case.
    pub fn set_explicit_add(&self, on: bool) {
        self.explicit_add.set(on);
    }

    /// Whether the explicit genus-3 group law is enabled.
    pub fn explicit_add_enabled(&self) -> bool {
        self.explicit_add.get()
    }

    /// Count of additions/doublings that fell back from the explicit path to
    /// Cantor because the configuration was not generic (weight below 3,
    /// non-coprime `u`'s, or a non-weight-3 result). Zero when the flag is off.
    pub fn explicit_fallbacks(&self) -> u64 {
        self.explicit_fallbacks.get()
    }

    /// Whether the fast degree-1 enumeration is on and applies to this curve
    /// (`y² = f(x)` over a field `F_q` of odd characteristic whose size `q`
    /// fits a machine word — a prime field `F_p` or an odd extension field
    /// `F_{p^k}`, e.g. `F_{p²}`).
    ///
    /// The enumeration ([`Self::fast_degree_one_places`]) is already written
    /// in terms of the field API (`q_u64`, `element`, `neg`, `sqrt`,
    /// `is_square`, `legendre`, `random`), and the equal-degree-splitting
    /// replay by Legendre symbols matches the generic path's random stream for
    /// any odd `q`: in the `a² = c` branch the drawn element carries its own
    /// sign, so `legendre(2a)` decides the split with no dependence on
    /// `legendre(−1)` (which is `+1` only for even extension degree). Odd
    /// characteristic is required (characteristic 2 uses a trace split in the
    /// generic path, which this does not reproduce).
    pub fn fast_places_applies(&self) -> bool {
        let k = &self.field;
        self.fast_places.get()
            && self.h.is_zero()
            && k.is_odd()
            && k.q_u64().is_some()
    }

    /// Switch the per-trial `1`-smoothness test of the decomposition relation
    /// path to [`Poly::is_1_smooth_fast`] (see [`Self::fast_smooth_applies`]).
    pub fn set_fast_smooth(&self, on: bool) {
        self.fast_smooth.set(on);
    }

    /// Switch the per-trial smoothness test to [`Poly::is_smooth_staged`]
    /// (`--staged-smooth`, G8-R).
    pub fn set_staged_smooth(&self, on: bool) {
        self.staged_smooth.set(on);
    }

    /// Whether the exact staged smoothness test is enabled.
    pub fn staged_smooth_enabled(&self) -> bool {
        self.staged_smooth.get()
    }

    /// Whether the fast `1`-smoothness test is on and applies to this curve:
    /// `y² = f(x)` over a prime field `F_p` of odd characteristic with
    /// `p >= 5` (the discriminant classification of degree-2 and degree-3
    /// polynomials used by [`Poly::is_1_smooth_fast`]). A no-op otherwise.
    pub fn fast_smooth_applies(&self) -> bool {
        let k = &self.field;
        self.fast_smooth.get()
            && self.h.is_zero()
            && k.is_prime_field()
            && k.is_odd()
            && k.q_u64().is_some_and(|p| p >= 5)
    }

    /// The places of degree 1, in the order and with the random draws of the
    /// generic path ([`Self::places_above`] over each monic irreducible
    /// `x − a`, `a` ascending as `Poly::all_monic_irreducibles` sorts them).
    ///
    /// Over `F_q` (prime or odd extension, `q = p^k`) the generic path splits
    /// `t² − c`, `c = f(a)`, by `ExtPoly::split_linear`: `c = 0` gives the
    /// single root `0` and a non-square gives none, neither drawing anything;
    /// a nonzero square draws `u ∈ F_q` until `gcd(t² − c, (t + u)^((q−1)/2) −
    /// 1)` is a proper factor. With roots `±r` that holds iff exactly one of
    /// `u + r`, `u − r` is a nonzero square: if `u² ≠ c` iff `(u² − c)` is a
    /// non-square, and if `u² = c` (the roots are `±u`, and `t + u` vanishes
    /// at one of them) iff `2u` is a square (the drawn `u = ±r` carries its
    /// sign, so this holds for any odd `q`). So the draws are made with the
    /// same call on the same stream and tested by Legendre symbols, with one
    /// square root for the places themselves; no polynomial arithmetic over
    /// `F_q[x]/(π)`. The draw `u = k.random(rng)` matches `Fq::random` on the
    /// degree-1 modulus (one base-field element), so the stream is identical.
    pub fn fast_degree_one_places(
        &self,
        rng: &mut impl RngCore,
    ) -> Vec<(Poly, Vec<Poly>)> {
        let k = &self.field;
        let q = k.q_u64().expect("fast_places_applies checked the field");
        let mut out = Vec::new();
        for c0 in 0..q {
            // π = x + c0 = x − a, root a = −c0 of the place's x-coordinate.
            let c0e = k.element(c0);
            let pi = Poly::from_fe(vec![c0e, Fe::ONE], k);
            let a = k.neg(c0e);
            let c = self.f.eval(a, k);
            let roots = if c.is_zero() {
                vec![Poly::zero()]
            } else if !k.is_square(c) {
                Vec::new()
            } else {
                let r = k.sqrt(c).expect("c is a square");
                let mut attempts = 0;
                loop {
                    attempts += 1;
                    assert!(attempts < 10_000, "equal-degree splitting did not converge");
                    let u = k.random(rng);
                    let d = k.sub(k.sqr(u), c);
                    let proper = if d.is_zero() {
                        k.legendre(k.add(u, u)) == 1
                    } else {
                        k.legendre(d) == -1
                    };
                    if proper {
                        break;
                    }
                }
                let (r1, r2) = (k.canon(r), k.canon(k.neg(r)));
                let (lo, hi) = if r1 < r2 { (r1, r2) } else { (r2, r1) };
                vec![Poly::constant(lo), Poly::constant(hi)]
            };
            out.push((pi, roots));
        }
        out
    }

    /// Divisor of the rational point `(x0, y0)` as `[P] − [∞]`.
    pub fn from_point(&self, x0: Fe, y0: Fe) -> Result<Divisor, HgError> {
        let k = &self.field;
        let lhs = k.add(k.sqr(y0), k.mul(self.h.eval(x0, k), y0));
        if self.f.eval(x0, k) != lhs {
            return Err(HgError::BadDivisor("point is not on the curve"));
        }
        Ok(Divisor {
            u: Poly::from_fe(vec![k.neg(x0), Fe::ONE], k),
            v: Poly::constant(y0),
        })
    }

    /// The semi-reduced divisor of a place of degree `deg π` above the
    /// monic irreducible `π`: `(π, v)` with `v² + hv ≡ f (mod π)`, when
    /// that has a root in `F_q[x]/π`. Returns both roots when they differ.
    pub fn places_above(&self, pi: &Poly, rng: &mut impl RngCore) -> Vec<Divisor> {
        let k = &self.field;
        let fq = Fq::new(*k, pi.clone());
        let fbar = fq.reduce(&self.f);
        let roots = if self.h.is_zero() {
            mth_roots(&fbar, 2, &fq, rng)
        } else {
            let hbar = fq.reduce(&self.h);
            let neg_f = fq.sub(&Poly::zero(), &fbar);
            super::ext::ExtPoly::from_coeffs(vec![neg_f, hbar, Poly::one()], &fq).roots(&fq, rng)
        };
        roots
            .into_iter()
            .map(|v| Divisor { u: pi.clone(), v })
            .collect()
    }

    /// Cantor composition followed by reduction.
    pub fn add_divisors(&self, a: &Divisor, b: &Divisor) -> Divisor {
        self.bump();
        let k = &self.field;
        if a.is_identity() {
            return b.clone();
        }
        if b.is_identity() {
            return a.clone();
        }
        if self.explicit_add.get() {
            let res = if a == b {
                super::explicit_add::explicit_double(self, a, k)
            } else {
                super::explicit_add::explicit_add(self, a, b)
            };
            match res {
                Some(d) => return d,
                None => self.explicit_fallbacks.set(self.explicit_fallbacks.get() + 1),
            }
        }
        let (d1, e1, e2) = a.u.xgcd(&b.u, k);
        let (u, v) = if d1.is_one() {
            // Common case: coprime u's. u = u₁u₂, v = CRT of v₁, v₂.
            let u = a.u.mul(&b.u, k);
            // v ≡ v₁ (mod u₁), v ≡ v₂ (mod u₂): v = v₁ + u₁·e₁·(v₂ − v₁) mod u
            // since e₁u₁ ≡ 1 (mod u₂).
            let diff = b.v.sub(&a.v, k);
            let t = Poly::mulmod(&e1.mul(&a.u, k), &diff, &u, k);
            let v = a.v.add(&t, k).rem(&u, k);
            (u, v)
        } else {
            let vsum = a.v.add(&b.v, k).add(&self.h, k);
            let (d, c1, c2) = d1.xgcd(&vsum, k);
            let s1 = c1.mul(&e1, k);
            let s2 = c1.mul(&e2, k);
            let s3 = c2;
            let dd = d.sqr(k);
            let u = a.u.mul(&b.u, k).div_exact(&dd, k).expect("d² | u₁u₂");
            let t1 = s1.mul(&a.u, k).mul(&b.v, k);
            let t2 = s2.mul(&b.u, k).mul(&a.v, k);
            let t3 = s3.mul(&a.v.mul(&b.v, k).add(&self.f, k), k);
            let num = t1.add(&t2, k).add(&t3, k);
            let v = num.div_exact(&d, k).expect("d | v numerator").rem(&u, k);
            (u, v)
        };
        self.reduce(u, v)
    }

    /// Reduce a semi-reduced pair `(u, v)` (`u | v² − f`, `deg v < deg u`)
    /// to the unique reduced representative.
    pub fn reduce(&self, mut u: Poly, mut v: Poly) -> Divisor {
        let k = &self.field;
        let g = self.genus as usize;
        while u.degree().unwrap_or(0) > g {
            let num = self.curve_poly(&v).neg(k);
            let u_new = num.div_exact(&u, k).expect("u | f − hv − v²").monic(k);
            let v_new = v.add(&self.h, k).neg(k).rem(&u_new, k);
            u = u_new;
            v = v_new;
        }
        if !u.is_monic() {
            u = u.monic(k);
        }
        Divisor { u, v }
    }

    /// Doubling via the general composition (specialised later if needed).
    pub fn double_divisor(&self, a: &Divisor) -> Divisor {
        self.add_divisors(a, a)
    }

    pub fn neg_divisor(&self, a: &Divisor) -> Divisor {
        let k = &self.field;
        let v = if self.h.is_zero() {
            a.v.neg(k)
        } else {
            a.v.add(&self.h, k).neg(k).rem(&a.u, k)
        };
        Divisor { u: a.u.clone(), v }
    }

    /// A random element of the group generated by the rational places of
    /// degree `≤ max_place_degree`: a random sum of random places, reduced.
    /// With `max_place_degree ≥ g` this samples the whole Jacobian uniformly
    /// enough for walks and planted instances (it is not a proof of
    /// uniformity, and the tests only need a random-looking element).
    pub fn random_element(&self, max_place_degree: usize, rng: &mut impl RngCore) -> Divisor {
        let k = &self.field;
        let mut acc = Divisor::identity();
        let mut total = 0usize;
        let g = self.genus as usize;
        let mut guard = 0;
        while total < g {
            guard += 1;
            if guard > 10_000 {
                break;
            }
            let d = 1 + (rng.next_u64() as usize) % max_place_degree.max(1);
            let pi = Poly::random_irreducible(d, k, rng);
            let places = self.places_above(&pi, rng);
            if places.is_empty() {
                continue;
            }
            let pick = (rng.next_u64() as usize) % places.len();
            let place = self.reduce(places[pick].u.clone(), places[pick].v.clone());
            acc = self.add_divisors(&acc, &place);
            total += d;
        }
        acc
    }
}

fn mix64(mut h: u64) -> u64 {
    h ^= h >> 33;
    h = h.wrapping_mul(0xff51_afd7_ed55_8ccd);
    h ^= h >> 33;
    h = h.wrapping_mul(0xc4ce_b9fe_1a85_ec53);
    h ^= h >> 33;
    h
}

/// A fast structural hash of coefficient vectors.
pub fn hash_polys(polys: &[&Poly]) -> u64 {
    let mut h = 0x9e37_79b9_7f4a_7c15u64;
    for p in polys {
        h = mix64(h ^ (p.c.len() as u64).wrapping_mul(0x1000_0000_01b3));
        for &c in &p.c {
            // Small fields keep their historical hash (one limb).
            h = mix64(h ^ c.0[0]);
            if !c.fits_u64() {
                for &limb in &c.0[1..] {
                    h = mix64(h ^ limb);
                }
            }
        }
    }
    h
}

impl JacobianGroup for HyperellipticCurve {
    type Elem = Divisor;

    fn identity(&self) -> Divisor {
        Divisor::identity()
    }

    fn add(&self, a: &Divisor, b: &Divisor) -> Divisor {
        self.add_divisors(a, b)
    }

    fn neg(&self, a: &Divisor) -> Divisor {
        self.neg_divisor(a)
    }

    fn is_identity(&self, a: &Divisor) -> bool {
        a.is_identity()
    }

    fn hash64(&self, a: &Divisor) -> u64 {
        hash_polys(&[&a.u, &a.v])
    }

    fn negation_class_key(&self, a: &Divisor) -> u64 {
        // (u, ±v): hash u and the sign-normalised v.
        let v = if self.is_negation_representative(a) {
            a.v.clone()
        } else {
            self.neg_divisor(a).v
        };
        hash_polys(&[&a.u, &v])
    }

    fn is_negation_representative(&self, a: &Divisor) -> bool {
        if self.h.is_zero() && self.field.is_prime_field() {
            // v = 0 or leading coefficient of v in the lower half.
            a.v.is_zero() || a.v.leading() <= self.field.p().shr_bits(1)
        } else {
            // The smaller of v and its negative, coefficients low first.
            a.v.c <= self.neg_divisor(a).v.c
        }
    }

    fn group_ops(&self) -> u64 {
        self.ops.get()
    }

    fn set_group_ops(&self, n: u64) {
        self.ops.set(n);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::prime_hyperelliptic::{FpPoly, HyperellipticCurveP, MumfordDivisorP};
    use num_bigint::BigUint;
    use num_traits::{One, Zero};
    use rand::rngs::StdRng;
    use rand::SeedableRng;

    fn to_big(c: &HyperellipticCurve, cb: &HyperellipticCurveP, d: &Divisor) -> MumfordDivisorP {
        let p = c.field.p_big();
        let u = FpPoly::from_coeffs(d.u.c.iter().map(|x| x.to_biguint()).collect(), p.clone());
        let v = FpPoly::from_coeffs(d.v.c.iter().map(|x| x.to_biguint()).collect(), p.clone());
        MumfordDivisorP::try_from_polynomials(cb, u, v).unwrap()
    }

    fn from_big(c: &HyperellipticCurve, d: &MumfordDivisorP) -> Divisor {
        let k = &c.field;
        let conv = |f: &FpPoly| {
            Poly::from_coeffs(
                f.coeffs
                    .iter()
                    .map(|b| b.iter_u64_digits().next().unwrap_or(0))
                    .collect(),
                k,
            )
        };
        Divisor {
            u: conv(&d.u),
            v: conv(&d.v),
        }
    }

    #[test]
    fn agrees_with_the_biguint_reference_at_genus_two_three_five() {
        let mut rng = StdRng::seed_from_u64(1);
        for &(p, g) in &[(23u64, 2u32), (31, 3), (101, 5), (1009, 7)] {
            let k = Fp::new(p).unwrap();
            let c = HyperellipticCurve::random(k, g, &mut rng).unwrap();
            let big_f = FpPoly::from_coeffs(
                c.f.c.iter().map(|x| x.to_biguint()).collect(),
                BigUint::from(p),
            );
            let cb = HyperellipticCurveP::try_new(BigUint::from(p), big_f, g).unwrap();
            for _ in 0..20 {
                let a = c.random_element(g as usize, &mut rng);
                let b = c.random_element(g as usize, &mut rng);
                c.validate(&a).unwrap();
                c.validate(&b).unwrap();
                let s = c.add_divisors(&a, &b);
                c.validate(&s).unwrap();
                let sb = to_big(&c, &cb, &a).add(&to_big(&c, &cb, &b), &cb);
                assert_eq!(s, from_big(&c, &sb), "p={p} g={g}");
                let dbl = c.double_divisor(&a);
                assert_eq!(dbl, from_big(&c, &to_big(&c, &cb, &a).double(&cb)));
                let k7 = BigUint::from(12345u32);
                let m = c.scalar_mul(&k7, &a);
                assert_eq!(m, from_big(&c, &to_big(&c, &cb, &a).scalar_mul(&k7, &cb)));
            }
        }
    }

    #[test]
    fn group_axioms_at_sampled_genera() {
        let mut rng = StdRng::seed_from_u64(2);
        for &(p, g) in &[
            (3u64, 5u32),
            (7, 11),
            (1579, 23),
            (3, 47),
            (5, 97),
            (3, 131),
        ] {
            let k = Fp::new(p).unwrap();
            let c = HyperellipticCurve::random(k, g, &mut rng).unwrap();
            assert_eq!(c.genus, g);
            let a = c.random_element(6, &mut rng);
            let b = c.random_element(6, &mut rng);
            let d = c.random_element(6, &mut rng);
            c.validate(&a).unwrap();
            c.validate(&b).unwrap();
            c.validate(&d).unwrap();
            let ab = c.add_divisors(&a, &b);
            let ba = c.add_divisors(&b, &a);
            assert_eq!(ab, ba, "commutative p={p} g={g}");
            let abd = c.add_divisors(&ab, &d);
            let adb = c.add_divisors(&a, &c.add_divisors(&b, &d));
            assert_eq!(abd, adb, "associative p={p} g={g}");
            let zero = c.add_divisors(&a, &c.neg_divisor(&a));
            assert!(zero.is_identity(), "inverse p={p} g={g}");
            assert_eq!(c.add_divisors(&a, &Divisor::identity()), a);
            // (m + n) a = m a + n a
            let m = BigUint::from(97u32);
            let n = BigUint::from(1_000_003u32);
            let lhs = c.scalar_mul(&(&m + &n), &a);
            let rhs = c.add_divisors(&c.scalar_mul(&m, &a), &c.scalar_mul(&n, &a));
            assert_eq!(lhs, rhs, "distributive p={p} g={g}");
            assert!(c.group_ops() > 0);
            assert!(!BigUint::zero().is_one());
        }
    }

    #[test]
    fn explicit_add_matches_cantor_over_1e5_pairs_and_special_cases() {
        use crate::highgenus::fp::field_ops;
        let mut rng = StdRng::seed_from_u64(0x3c0ffee_u64);
        // Large primes: generic configurations dominate. Small primes:
        // non-coprime / low-weight configurations (fallback to Cantor) are
        // common, so both paths are exercised.
        let primes = [1_000_003u64, 1_048_583, 15_485_863, 11, 13, 101, 1009];
        let mut total_pairs = 0u64;
        let mut fallbacks_seen = 0u64;
        let mut generic_add_checked = false;
        let mut generic_dbl_checked = false;
        for &p in &primes {
            let k = Fp::new(p).unwrap();
            let c = HyperellipticCurve::random(k, 3, &mut rng).unwrap();
            // pool of reduced divisors of mixed weight
            let mut pool: Vec<Divisor> = Vec::new();
            for _ in 0..160 {
                pool.push(c.random_element(3, &mut rng));
            }
            // a few deliberately low-weight divisors (weight 1 and 2)
            for _ in 0..40 {
                let d = c.random_element(1, &mut rng);
                pool.push(d);
            }
            let iters = if p > 100_000 { 40_000 } else { 4_000 };
            for _ in 0..iters {
                let a = &pool[(rng.next_u64() as usize) % pool.len()];
                let b = &pool[(rng.next_u64() as usize) % pool.len()];
                // reference (Cantor)
                c.set_explicit_add(false);
                let g0 = c.group_ops();
                let fb0 = c.explicit_fallbacks();
                let f0 = field_ops();
                let want = c.add_divisors(a, b);
                let g1 = c.group_ops();
                let ref_ops = field_ops().since(f0);
                // explicit
                c.set_explicit_add(true);
                let f1 = field_ops();
                let got = c.add_divisors(a, b);
                let g2 = c.group_ops();
                let exp_ops = field_ops().since(f1);
                let fb1 = c.explicit_fallbacks();
                assert_eq!(want, got, "p={p}: explicit != cantor for {a:?} + {b:?}");
                // identity gate: exactly one group op charged on each path
                assert_eq!(g1 - g0, 1);
                assert_eq!(g2 - g1, 1);
                c.validate(&got).unwrap();
                if fb1 > fb0 {
                    fallbacks_seen += 1;
                } else {
                    // genuine explicit path was taken
                    assert!(
                        exp_ops.inv <= ref_ops.inv,
                        "p={p}: explicit used more inversions ({}) than cantor ({})",
                        exp_ops.inv,
                        ref_ops.inv
                    );
                    if a.degree() == 3 && b.degree() == 3 && a != b && got.degree() == 3 {
                        // generic addition: exactly three field inversions
                        assert_eq!(exp_ops.inv, 3, "p={p}: generic explicit add inv count");
                        assert!(ref_ops.inv >= 5, "p={p}: cantor add inv count {}", ref_ops.inv);
                        generic_add_checked = true;
                    }
                }
                total_pairs += 1;
            }
            // doubling: every pool element, both paths
            for a in &pool {
                c.set_explicit_add(false);
                let want = c.double_divisor(a);
                c.set_explicit_add(true);
                let f1 = field_ops();
                let fb0 = c.explicit_fallbacks();
                let got = c.double_divisor(a);
                let exp_ops = field_ops().since(f1);
                let fb1 = c.explicit_fallbacks();
                assert_eq!(want, got, "p={p}: explicit double != cantor for {a:?}");
                if fb1 == fb0 && a.degree() == 3 && got.degree() == 3 {
                    assert_eq!(exp_ops.inv, 3, "p={p}: generic explicit double inv count");
                    generic_dbl_checked = true;
                }
            }
            // explicit special cases, both paths, must agree
            c.set_explicit_add(true);
            let id = Divisor::identity();
            let a = &pool[0];
            assert_eq!(c.add_divisors(&id, a), a.clone());
            assert_eq!(c.add_divisors(a, &id), a.clone());
            let nega = c.neg_divisor(a);
            // a + (-a) = identity (non-coprime u's: explicit declines -> Cantor)
            c.set_explicit_add(false);
            let want = c.add_divisors(a, &nega);
            c.set_explicit_add(true);
            assert_eq!(c.add_divisors(a, &nega), want);
            assert!(want.is_identity());
        }
        assert!(total_pairs >= 100_000, "checked {total_pairs} pairs");
        assert!(fallbacks_seen > 0, "no fallback configuration exercised");
        assert!(generic_add_checked, "no generic addition exercised");
        assert!(generic_dbl_checked, "no generic doubling exercised");
    }

    #[test]
    fn explicit_op_counts_calibration() {
        // Exact field-operation counts for the generic weight-3 case at a
        // word-size prime (constant for both paths because the explicit path is
        // branch-free and the Cantor path's degrees are fixed here). A
        // regression anchor and the feasibility number cited in the study.
        use crate::highgenus::fp::field_ops;
        let mut rng = StdRng::seed_from_u64(0xCA11B_u64);
        let k = Fp::new(1_000_003).unwrap();
        let c = HyperellipticCurve::random(k, 3, &mut rng).unwrap();
        // two coprime weight-3 divisors
        let (mut a, mut b);
        loop {
            a = c.random_element(3, &mut rng);
            b = c.random_element(3, &mut rng);
            if a.degree() == 3 && b.degree() == 3 && a.u.gcd(&b.u, &k).is_constant() && a != b {
                let s = c.add_divisors(&a, &b);
                if s.degree() == 3 {
                    break;
                }
            }
        }
        let measure = |explicit: bool, f: &dyn Fn()| {
            c.set_explicit_add(explicit);
            let before = field_ops();
            f();
            field_ops().since(before)
        };
        let cantor_add = measure(false, &|| {
            c.add_divisors(&a, &b);
        });
        let explicit_add = measure(true, &|| {
            c.add_divisors(&a, &b);
        });
        let cantor_dbl = measure(false, &|| {
            c.double_divisor(&a);
        });
        let explicit_dbl = measure(true, &|| {
            c.double_divisor(&a);
        });
        // Pinned exact counts (mul, inv):
        assert_eq!(
            (cantor_add.mul, cantor_add.inv, explicit_add.mul, explicit_add.inv),
            (CANTOR_ADD_MUL, CANTOR_ADD_INV, EXPLICIT_ADD_MUL, 3),
            "add: cantor={cantor_add:?} explicit={explicit_add:?}"
        );
        assert_eq!(
            (cantor_dbl.mul, cantor_dbl.inv, explicit_dbl.mul, explicit_dbl.inv),
            (CANTOR_DBL_MUL, CANTOR_DBL_INV, EXPLICIT_DBL_MUL, 3),
            "double: cantor={cantor_dbl:?} explicit={explicit_dbl:?}"
        );
    }
    // Calibration sentinels (replaced after the first run):
    const CANTOR_ADD_MUL: u64 = 234;
    const CANTOR_ADD_INV: u64 = 11;
    const EXPLICIT_ADD_MUL: u64 = 199;
    const CANTOR_DBL_MUL: u64 = 292;
    const CANTOR_DBL_INV: u64 = 14;
    const EXPLICIT_DBL_MUL: u64 = 242;

    #[test]
    fn explicit_add_leaves_random_stream_and_logarithm_unchanged() {
        // The explicit path is deterministic and touches no RNG, so a scalar
        // multiplication and a sequence of operations give the same result and
        // the same group-op count with the flag on or off.
        use num_bigint::BigUint;
        let mut rng = StdRng::seed_from_u64(77);
        let k = Fp::new(1_000_003).unwrap();
        let c = HyperellipticCurve::random(k, 3, &mut rng).unwrap();
        let a = c.random_element(3, &mut rng);
        let scalar = BigUint::from(0x9e3779b97f4a7c15u64);
        c.set_explicit_add(false);
        let g0 = c.group_ops();
        let r_cantor = c.scalar_mul(&scalar, &a);
        let ops_cantor = c.group_ops() - g0;
        c.set_explicit_add(true);
        let g1 = c.group_ops();
        let r_explicit = c.scalar_mul(&scalar, &a);
        let ops_explicit = c.group_ops() - g1;
        assert_eq!(r_cantor, r_explicit);
        assert_eq!(ops_cantor, ops_explicit);
    }

    #[test]
    fn rejects_bad_curves() {
        let k = Fp::new(7).unwrap();
        // x^5 is not squarefree.
        let f = Poly::monomial(5, 1);
        assert!(HyperellipticCurve::new(k, f).is_err());
        // even degree
        let f = Poly::from_coeffs(vec![1, 0, 0, 0, 0, 0, 1], &k);
        assert!(HyperellipticCurve::new(k, f).is_err());
        assert!(HyperellipticCurve::new(
            Fp::new(2).unwrap(),
            Poly::from_coeffs(vec![1, 1, 0, 1], &Fp::new(2).unwrap())
        )
        .is_err());
    }
}
