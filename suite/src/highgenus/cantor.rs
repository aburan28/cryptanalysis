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
