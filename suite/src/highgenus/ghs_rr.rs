//! Explicit genus-3 Weierstrass model `Y² = A(t)·B(t)` for the GHS cover of
//! `E / F_{p^6}` constructed in [`super::ghs_cover`].
//!
//! # What this module computes
//!
//! [`super::ghs_cover`] establishes that the normalisation `H` of the fibre
//! product of the three Frobenius-conjugate double covers
//! `C_i : y_i² = x(x−α_i)(x−α_{i+1})` is a genus-3 hyperelliptic curve over
//! `k = F_{p²}` with `Jac(H) ~ Res_{K/k}(E)`. It leaves `H` in the symmetric
//! chart `(x, e₂)`, in which seven of the eight Weierstrass points sit at
//! infinity, so there is no Mumford model to compute with.
//!
//! That is a chart artefact, not a geometric obstruction. The Weierstrass
//! points are the zeros of `G₂ + 2e₂` on the genus-0 quotient `Q = H/ι`, and
//! `Q → P¹_x` is the degree-4 `(ℤ/2)²`-cover of `P¹_x` branched exactly over
//! `{α₀, α₁, α₂}` with cycle type `2+2` over each. Parametrising `Q ≅ P¹_t`
//! therefore writes `x = A(t)/B(t)` with `max(deg A, deg B) = 4` and
//!
//! ```text
//!     A − α_i·B = c_i · q_i²       (i = 0, 1, 2)
//! ```
//!
//! for quadratics `q_i` and constants `c_i`, with `σ : z ↦ z^{p²}` permuting
//! the three relations cyclically: `q_1 = σ(q_0)`, `c_1 = σ(c_0)`, and so on.
//! That is the *three-squares condition*; [`solve_three_squares`] is the staged
//! search for it.
//!
//! # The closed form
//!
//! Writing `γ_i² = c_i` and `P = γ₀q₀`, `Q_ = γ₁q₁`, `R = γ₂q₂`, substituting
//! `x = A/B` into the two pieces of the hyperelliptic equation gives
//!
//! ```text
//!     G₂(x)  = A·[ (P·Q_)² + (Q_·R)² + (R·P)² ] / B³
//!     e₂     = A·  P·Q_·R·(P + Q_ + R)         / B³
//! ```
//!
//! and since `(ab+bc+ca)² = a²b² + b²c² + c²a² + 2abc(a+b+c)`, the sum
//! collapses to a perfect square:
//!
//! ```text
//!     G₂ + 2e₂ = A·(P·Q_ + Q_·R + R·P)² / B³
//! ```
//!
//! So `e₁² = G₂ + 2e₂` becomes, after absorbing the square factor into `Y`,
//!
//! ```text
//!     H :  Y² = A(t)·B(t)
//! ```
//!
//! with `deg(A·B) = 3 + 4 = 7`, i.e. genus 3, and with no `γ_i` left in it —
//! the square roots cancel, which is why the model is `F_{p²}`-rational
//! whenever `A` and `B` are. Seven of the eight Weierstrass points are the
//! roots of `A·B`; the eighth is the single point at infinity of an odd-degree
//! model. The chart obstruction is gone.
//!
//! # `F_{p²}`-rationality and `V₁`
//!
//! `B = (Φ − σΦ)/(α₁ − α₀)` and `A = Φ + α₀·B` for `Φ = A − α₀B = c₀q₀²`, so
//! `A, B ∈ F_{p²}[t]` exactly when every coefficient of `Φ` lies in
//!
//! ```text
//!     V₁ = F_{p²} ⊕ F_{p²}·α₀ ⊂ F_{p^6},
//! ```
//!
//! the `F_{p²}`-span of `1` and `α₀`. Since the Frobenius orbit of `α` has
//! size three, `{1, α₀, α₀²}` is an `F_{p²}`-basis of `F_{p^6}`, and `V₁` is
//! the plane where the `α₀²` coordinate vanishes. That coordinate is the
//! second divided difference of `z` over the nodes `(α₀, α₁, α₂)`, giving the
//! constant-time membership test of [`V1Test`] — no enumeration of `V₁`.
//!
//! Imposing it on all five coefficients of `Φ = c₀(t² + b·t + c)²` is what
//! makes the search staged rather than a sweep of `F_{p^6}⁵`.
//!
//! # What is checked here, and what is not
//!
//! [`WeierstrassModel::checks`] checks the three-squares identity for all
//! three `i` (only `i = 0` holds by construction), the degree and
//! squarefreeness of `f = A·B`, that `A` and `B` really are `F_{p²}`-rational,
//! and `#H(F_{p²})`. The last is a *necessary* condition only: the quadratic
//! twist of `H` has the same point count over `F_{p²}` when that count is
//! `p² + 1`, so it cannot by itself distinguish `H` from its twist. The
//! sharper test, `#Jac(H)(F_{p²}) = #E(F_{p^6})` via the genus-3
//! `L`-polynomial, needs point counts over `F_{p^4}` as well and is not in
//! this module.

use std::collections::HashSet;

use num_bigint::BigUint;
use num_traits::One;

use super::ext::{ExtPoly, Fq};
use super::ghs_cover::GhsCoverFq6;
use super::poly::Poly;

/// Why an explicit model could not be built.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum RrError {
    /// The Frobenius orbit of `α` is not of size three, so `{1, α₀, α₀²}` is
    /// not an `F_{p²}`-basis and `V₁` is not a plane.
    OrbitDegenerate,
    /// `p` does not fit the toy-parameter bound this module works under.
    PrimeOutOfRange,
    /// No element of `F_{p²} \ F_p` was found, so `F_{p²}` could not be
    /// enumerated.
    Fp2BasisNotFound,
    /// The staged three-squares search hit its iteration cap without finding a
    /// non-degenerate solution.
    SolveExhausted {
        /// How many `(c₀, b, c)` triples were tested before giving up.
        inner_tests: u64,
    },
}

/// Constant-time test for membership of `V₁ = F_{p²} ⊕ F_{p²}·α₀`.
///
/// `z` lies in `V₁` exactly when its `α₀²` coordinate in the `F_{p²}`-basis
/// `{1, α₀, α₀²}` vanishes, and that coordinate is the second divided
/// difference of `z` over `(α₀, α₁, α₂)`:
///
/// ```text
///   ψ(z) = ( (σ²z − σz)/(α₂ − α₁) − (σz − z)/(α₁ − α₀) ) / (α₂ − α₀).
/// ```
pub struct V1Test<'a> {
    fq: &'a Fq,
    /// `p²`, the exponent of `σ`.
    p2: BigUint,
    i01: Poly,
    i12: Poly,
    i02: Poly,
}

impl<'a> V1Test<'a> {
    /// Build the test from a cover instance.
    pub fn new(cover: &'a GhsCoverFq6) -> Result<Self, RrError> {
        let fq = &cover.fq6;
        let p = cover.p;
        let [a0, a1, a2] = &cover.orbit;
        // Orbit of size three: all three differences invertible.
        let d01 = fq.sub(a1, a0);
        let d12 = fq.sub(a2, a1);
        let d02 = fq.sub(a2, a0);
        let i01 = fq.inv(&d01).ok_or(RrError::OrbitDegenerate)?;
        let i12 = fq.inv(&d12).ok_or(RrError::OrbitDegenerate)?;
        let i02 = fq.inv(&d02).ok_or(RrError::OrbitDegenerate)?;
        Ok(Self {
            fq,
            p2: BigUint::from(p) * BigUint::from(p),
            i01,
            i12,
            i02,
        })
    }

    /// `σ(z) = z^{p²}`.
    pub fn frob(&self, z: &Poly) -> Poly {
        self.fq.pow(z, &self.p2)
    }

    /// The `α₀²` coordinate of `z`.
    pub fn psi(&self, z: &Poly) -> Poly {
        let sz = self.frob(z);
        let s2z = self.frob(&sz);
        let d01 = self.fq.mul(&self.fq.sub(&sz, z), &self.i01);
        let d12 = self.fq.mul(&self.fq.sub(&s2z, &sz), &self.i12);
        self.fq.mul(&self.fq.sub(&d12, &d01), &self.i02)
    }

    /// Whether `z ∈ V₁`.
    pub fn contains(&self, z: &Poly) -> bool {
        self.psi(z).is_zero()
    }
}

/// A solution `Φ = c₀·(t² + b·t + c)²` of the three-squares condition whose
/// five coefficients all lie in `V₁`.
#[derive(Clone, Debug)]
pub struct ThreeSquares {
    /// The leading constant `c₀`.
    pub c0: Poly,
    /// The `t¹` coefficient of the monic quadratic `q₀`.
    pub b: Poly,
    /// The `t⁰` coefficient of `q₀`.
    pub c: Poly,
    /// How many triples the staged search tested before this one.
    pub inner_tests: u64,
}

/// The explicit model `Y² = A(t)·B(t)` together with the data it came from.
#[derive(Clone, Debug)]
pub struct WeierstrassModel {
    /// `A ∈ F_{p²}[t]`, the numerator of `x = A/B`.
    pub a: ExtPoly,
    /// `B ∈ F_{p²}[t]`, the denominator of `x = A/B`.
    pub b: ExtPoly,
    /// `f = A·B`, the right-hand side of `Y² = f(t)`.
    pub f: ExtPoly,
    /// `q₀ = t² + b·t + c`.
    pub q0: ExtPoly,
    /// The three-squares solution behind it.
    pub three_squares: ThreeSquares,
}

/// Exact checks on an explicit model.
#[derive(Clone, Debug)]
pub struct ModelChecks {
    /// `deg f`.
    pub deg_f: isize,
    /// Genus of `Y² = f(t)`.
    pub genus: u32,
    /// `A − α_i·B = c_i·q_i²` for **all three** `i` (`i = 0` by construction).
    pub w0_three_squares: bool,
    /// `deg f ∈ {7, 8}`.
    pub w1_degree: bool,
    /// `f` is squarefree.
    pub w1_squarefree: bool,
    /// Every coefficient of `A` and `B` is fixed by `σ`, i.e. lies in `F_{p²}`.
    pub w2_coeffs_in_fp2: bool,
    /// `gcd(A, B)` is constant, so `x = A/B` really has degree 4.
    pub gcd_ab_trivial: bool,
    /// `#H(F_{p²})`, counted on this model.
    pub w3_points_fp2: u64,
    /// `p² + 1`, the prediction from `Jac(H) ~ Res_{K/k}(E)`.
    pub w3_predicted: u64,
    /// Whether the two agree. **Necessary, not sufficient**: the quadratic
    /// twist also has `p² + 1` points when this holds.
    pub w3_points_match: bool,
    /// Every check above passed.
    pub all_pass: bool,
}

/// Digits of `m` in base `p`, as an element of `F_q`.
fn small_elt(mut m: u64, fq: &Fq, p: u64) -> Poly {
    let d = fq.degree();
    let mut c = Vec::with_capacity(d);
    for _ in 0..d {
        c.push(m % p);
        m /= p;
    }
    Poly::from_coeffs(c, &fq.f)
}

/// An element `θ ∈ F_{p²} \ F_p`, found as a norm `z^{1 + p² + p⁴}` from
/// `F_{p^6}` down to `F_{p²}`.
fn fp2_generator(fq: &Fq, p: u64) -> Result<Poly, RrError> {
    let pb = BigUint::from(p);
    let e = pb.pow(4) + pb.pow(2) + BigUint::one();
    let pe = BigUint::from(p);
    // A constant fraction of z work; the cap only bounds a pathological field.
    let cap = 1000u64.min(p.saturating_mul(p).saturating_mul(p));
    for m in 1..=cap {
        let z = small_elt(m, fq, p);
        if z.is_zero() {
            continue;
        }
        let w = fq.pow(&z, &e);
        if !w.is_zero() && fq.pow(&w, &pe) != w {
            return Ok(w);
        }
    }
    Err(RrError::Fp2BasisNotFound)
}

/// The `p²` elements of `F_{p²} = F_p ⊕ F_p·θ`, as elements of `F_{p^6}`.
fn fp2_elements(fq: &Fq, p: u64, theta: &Poly) -> Vec<Poly> {
    let mut out = Vec::with_capacity((p as usize) * (p as usize));
    for u in 0..p {
        let uu = Poly::from_coeffs(vec![u], &fq.f);
        for v in 0..p {
            let vv = Poly::from_coeffs(vec![v], &fq.f);
            out.push(fq.add(&uu, &fq.mul(&vv, theta)));
        }
    }
    out
}

/// Apply `σ` coefficientwise to a polynomial in `t`.
fn frob_extpoly(v: &V1Test<'_>, a: &ExtPoly, fq: &Fq) -> ExtPoly {
    ExtPoly::from_coeffs(a.c.iter().map(|z| v.frob(z)).collect(), fq)
}

/// Solve the three-squares condition by the staged search.
///
/// The five coefficients of `Φ = c₀(t² + bt + c)²` are
/// `c₀`, `2c₀b`, `c₀(b² + 2c)`, `2c₀bc`, `c₀c²`, and each must lie in `V₁`.
/// Since `V₁` is an `F_{p²}`-subspace, the second condition is `c₀b ∈ V₁`,
/// i.e. `b ∈ c₀⁻¹V₁`, and the third puts `c` in a coset of `(2c₀)⁻¹V₁`. The
/// search enumerates `c₀` up to `F_{p²}*`-scaling — which does not change the
/// map `x = A/B` — then `b`, then `c`, and tests the remaining two conditions.
///
/// A solution is rejected as degenerate unless `q₀` is squarefree and
/// `gcd(q₀, σq₀, σ²q₀) = 1`; otherwise `gcd(A, B) ≠ 1` and `x = A/B` drops
/// below degree 4. (`q₀ = t²` satisfies every coefficient condition vacuously
/// and is exactly this kind of degenerate solution.)
pub fn solve_three_squares(
    cover: &GhsCoverFq6,
    max_inner_tests: u64,
) -> Result<ThreeSquares, RrError> {
    let fq = &cover.fq6;
    let p = cover.p;
    assert!(
        (3..(1u64 << 31)).contains(&p),
        "toy odd prime out of supported range"
    );
    assert!(
        cover.orbit_size_three(),
        "three-squares solve needs a Frobenius orbit of size three"
    );
    let v1 = V1Test::new(cover)?;
    let theta = fp2_generator(fq, p)?;
    let fp2 = fp2_elements(fq, p, &theta);
    assert_eq!(
        fp2.len(),
        (p as usize) * (p as usize),
        "F_{{p^2}} enumeration size"
    );

    let a0 = &cover.orbit[0];
    // V₁ = { u + v·α₀ : u, v ∈ F_{p²} }.
    let mut v1_elts: Vec<Poly> = Vec::with_capacity(fp2.len() * fp2.len());
    for u in &fp2 {
        for vv in &fp2 {
            v1_elts.push(fq.add(u, &fq.mul(vv, a0)));
        }
    }

    // c₀ up to F_{p²}*-scaling: scaling (A, B) by μ ∈ F_{p²}* leaves x = A/B
    // alone, so only the class of c₀ matters.
    let mut seen: HashSet<Poly> = HashSet::new();
    let mut reps: Vec<Poly> = Vec::new();
    for z in &v1_elts {
        if z.is_zero() || seen.contains(z) {
            continue;
        }
        for mu in &fp2 {
            if !mu.is_zero() {
                seen.insert(fq.mul(mu, z));
            }
        }
        reps.push(z.clone());
    }

    let two = Poly::from_coeffs(vec![2], &fq.f);
    let four = Poly::from_coeffs(vec![4], &fq.f);
    let one_t = Poly::from_coeffs(vec![1], &fq.f);
    let mut inner: u64 = 0;

    for c0 in &reps {
        let ic0 = match fq.inv(c0) {
            Some(z) => z,
            None => continue,
        };
        let i2c0 = match fq.inv(&fq.mul(&two, c0)) {
            Some(z) => z,
            None => continue,
        };
        for v0 in &v1_elts {
            // φ₃ = 2c₀b ∈ V₁  ⟺  b ∈ c₀⁻¹V₁.
            let b = fq.mul(&ic0, v0);
            let c0b2 = fq.mul(c0, &fq.mul(&b, &b));
            for vv in &v1_elts {
                // φ₂ = c₀b² + 2c₀c ∈ V₁  ⟺  c ∈ (2c₀)⁻¹(V₁ − c₀b²).
                let c = fq.mul(&i2c0, &fq.sub(vv, &c0b2));
                inner += 1;
                if inner > max_inner_tests {
                    return Err(RrError::SolveExhausted { inner_tests: inner });
                }
                // φ₁ = 2c₀bc ∈ V₁.
                if !v1.contains(&fq.mul(&two, &fq.mul(c0, &fq.mul(&b, &c)))) {
                    continue;
                }
                // φ₀ = c₀c² ∈ V₁.
                if !v1.contains(&fq.mul(c0, &fq.mul(&c, &c))) {
                    continue;
                }
                // q₀ squarefree: its discriminant b² − 4c is nonzero, so the
                // ramification over α₀ is 2+2 and not 4.
                if fq.sub(&fq.mul(&b, &b), &fq.mul(&four, &c)).is_zero() {
                    continue;
                }
                // Non-degenerate: q₀, σq₀, σ²q₀ share no root. Any common
                // factor of A and B divides gcd(q₀, q₁, q₂)².
                let q0 = ExtPoly::from_coeffs(vec![c.clone(), b.clone(), one_t.clone()], fq);
                let q1 = frob_extpoly(&v1, &q0, fq);
                let q2 = frob_extpoly(&v1, &q1, fq);
                let g = q0.gcd(&q1, fq).gcd(&q2, fq);
                if g.deg() > 0 {
                    continue;
                }
                return Ok(ThreeSquares {
                    c0: c0.clone(),
                    b,
                    c,
                    inner_tests: inner,
                });
            }
        }
    }
    Err(RrError::SolveExhausted { inner_tests: inner })
}

impl WeierstrassModel {
    /// Build the model from a three-squares solution:
    /// `Φ = c₀q₀²`, `B = (Φ − σΦ)/(α₁ − α₀)`, `A = Φ + α₀B`, `f = A·B`.
    pub fn from_solution(
        cover: &GhsCoverFq6,
        sol: ThreeSquares,
    ) -> Result<WeierstrassModel, RrError> {
        let fq = &cover.fq6;
        let v1 = V1Test::new(cover)?;
        let [a0, a1, _] = &cover.orbit;
        let one_t = Poly::from_coeffs(vec![1], &fq.f);
        let q0 = ExtPoly::from_coeffs(
            vec![sol.c.clone(), sol.b.clone(), one_t],
            fq,
        );
        let phi = q0.mul(&q0, fq).mul_scalar(&sol.c0, fq);
        let sphi = frob_extpoly(&v1, &phi, fq);
        let iden = fq
            .inv(&fq.sub(a1, a0))
            .ok_or(RrError::OrbitDegenerate)?;
        let b = phi.sub(&sphi, fq).mul_scalar(&iden, fq);
        let a = phi.add(&b.mul_scalar(a0, fq), fq);
        let f = a.mul(&b, fq);
        Ok(WeierstrassModel {
            a,
            b,
            f,
            q0,
            three_squares: sol,
        })
    }

    /// Run every exact check on the model.
    pub fn checks(&self, cover: &GhsCoverFq6) -> Result<ModelChecks, RrError> {
        let fq = &cover.fq6;
        let p = cover.p;
        let v1 = V1Test::new(cover)?;
        let theta = fp2_generator(fq, p)?;
        let fp2 = fp2_elements(fq, p, &theta);

        // W0: A − α_i·B = c_i·q_i² for i = 0, 1, 2.
        let mut w0 = true;
        let mut qi = self.q0.clone();
        let mut ci = self.three_squares.c0.clone();
        for i in 0..3 {
            let lhs = self.a.sub(&self.b.mul_scalar(&cover.orbit[i], fq), fq);
            let rhs = qi.mul(&qi, fq).mul_scalar(&ci, fq);
            if lhs.sub(&rhs, fq).deg() >= 0 {
                w0 = false;
            }
            qi = frob_extpoly(&v1, &qi, fq);
            ci = v1.frob(&ci);
        }

        // W1: degree and squarefreeness.
        let deg_f = self.f.deg();
        let w1_degree = deg_f == 7 || deg_f == 8;
        let genus = if deg_f >= 1 {
            ((deg_f as u32) - 1) / 2
        } else {
            0
        };
        let mut dc: Vec<Poly> = Vec::new();
        for (i, co) in self.f.c.iter().enumerate().skip(1) {
            let m = Poly::from_coeffs(vec![i as u64], &fq.f);
            dc.push(fq.mul(&m, co));
        }
        let fprime = ExtPoly::from_coeffs(dc, fq);
        let w1_squarefree = !fprime.is_zero() && self.f.gcd(&fprime, fq).deg() <= 0;

        // W2: A and B are F_{p²}-rational.
        let in_fp2 = |z: &Poly| v1.frob(z) == *z;
        let w2 = self.a.c.iter().all(in_fp2) && self.b.c.iter().all(in_fp2);

        // gcd(A, B) constant.
        let gcd_ab_trivial = self.a.gcd(&self.b, fq).deg() <= 0;

        // W3: #H(F_{p²}) on this model. deg f = 7 is odd, so there is exactly
        // one point at infinity; deg f = 8 would need the leading coefficient's
        // quadratic character instead.
        let p2 = (p as u128) * (p as u128);
        let half = (BigUint::from(p) * BigUint::from(p) - BigUint::one()) / 2u32;
        let mut n = 0u64;
        for t in &fp2 {
            let y2 = self.f.eval(t, fq);
            if y2.is_zero() {
                n += 1;
            } else if fq.pow(&y2, &half) == Poly::from_coeffs(vec![1], &fq.f) {
                n += 2;
            }
        }
        let at_infinity = if deg_f % 2 == 1 {
            1
        } else {
            let lead = self.f.c.last().cloned().unwrap_or_else(Poly::zero);
            if fq.pow(&lead, &half) == Poly::from_coeffs(vec![1], &fq.f) {
                2
            } else {
                0
            }
        };
        n += at_infinity;
        let w3_predicted = u64::try_from(p2 + 1).map_err(|_| RrError::PrimeOutOfRange)?;
        let w3_points_match = n == w3_predicted;

        let all_pass = w0
            && w1_degree
            && w1_squarefree
            && w2
            && gcd_ab_trivial
            && w3_points_match;
        Ok(ModelChecks {
            deg_f,
            genus,
            w0_three_squares: w0,
            w1_degree,
            w1_squarefree,
            w2_coeffs_in_fp2: w2,
            gcd_ab_trivial,
            w3_points_fp2: n,
            w3_predicted,
            w3_points_match,
            all_pass,
        })
    }
}

/// Build the explicit model for a cover instance end to end.
pub fn explicit_model(
    cover: &GhsCoverFq6,
    max_inner_tests: u64,
) -> Result<WeierstrassModel, RrError> {
    let sol = solve_three_squares(cover, max_inner_tests)?;
    WeierstrassModel::from_solution(cover, sol)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::rngs::StdRng;
    use rand::SeedableRng;

    /// Build a reproducible p = 5 cover instance.
    fn cover_p5(seed: u64) -> GhsCoverFq6 {
        let mut rng = StdRng::seed_from_u64(seed);
        GhsCoverFq6::random(5, 64, &mut rng).expect("p = 5 cover")
    }

    /// ψ(z) = 0 must agree with membership of the enumerated `V₁` on **every**
    /// element of `F_{p^6}`, and `V₁` must have exactly `p⁴` elements.
    #[test]
    fn v1_test_matches_enumeration() {
        let cover = cover_p5(1);
        let fq = &cover.fq6;
        let p = cover.p;
        let v1 = V1Test::new(&cover).expect("V1 test");
        let theta = fp2_generator(fq, p).expect("theta");
        let fp2 = fp2_elements(fq, p, &theta);
        assert_eq!(fp2.len(), 25);
        let a0 = &cover.orbit[0];
        let mut set: HashSet<Poly> = HashSet::new();
        for u in &fp2 {
            for vv in &fp2 {
                set.insert(fq.add(u, &fq.mul(vv, a0)));
            }
        }
        assert_eq!(set.len(), 625, "|V_1| = p^4");
        let n = 5u64.pow(6);
        let mut kernel = 0usize;
        for m in 0..n {
            let z = small_elt(m, fq, p);
            let inside = set.contains(&z);
            assert_eq!(inside, v1.contains(&z), "psi disagrees with V_1 at {z:?}");
            if v1.contains(&z) {
                kernel += 1;
            }
        }
        assert_eq!(kernel, 625, "ker(psi) = V_1");
    }

    /// `F_{p²}` as enumerated really is the fixed field of `σ`.
    #[test]
    fn fp2_elements_are_sigma_fixed() {
        let cover = cover_p5(2);
        let fq = &cover.fq6;
        let v1 = V1Test::new(&cover).expect("V1 test");
        let theta = fp2_generator(fq, cover.p).expect("theta");
        let fp2 = fp2_elements(fq, cover.p, &theta);
        assert_eq!(fp2.len(), 25);
        let uniq: HashSet<Poly> = fp2.iter().cloned().collect();
        assert_eq!(uniq.len(), 25, "F_{{p^2}} elements distinct");
        for z in &fp2 {
            assert_eq!(v1.frob(z), *z, "sigma fixes F_{{p^2}}");
        }
    }

    /// The end-to-end model passes every exact check, at genus 3.
    #[test]
    fn explicit_model_p5_passes_all_checks() {
        for seed in 1..=4u64 {
            let cover = cover_p5(seed);
            let model = explicit_model(&cover, 50_000_000).expect("explicit model");
            let ch = model.checks(&cover).expect("checks");
            assert_eq!(ch.deg_f, 7, "seed {seed}: deg f");
            assert_eq!(ch.genus, 3, "seed {seed}: genus");
            assert!(ch.w0_three_squares, "seed {seed}: three-squares identity");
            assert!(ch.w1_degree, "seed {seed}: degree");
            assert!(ch.w1_squarefree, "seed {seed}: squarefree");
            assert!(ch.w2_coeffs_in_fp2, "seed {seed}: F_{{p^2}}-rational");
            assert!(ch.gcd_ab_trivial, "seed {seed}: gcd(A, B) constant");
            assert_eq!(ch.w3_points_fp2, 26, "seed {seed}: #H(F_25)");
            assert!(ch.w3_points_match, "seed {seed}: point count");
            assert!(ch.all_pass, "seed {seed}: all checks");
        }
    }

    /// `A` has degree 3 and `B` degree 4, so `x = A/B` is a degree-4 map and
    /// `f = A·B` has degree 7.
    #[test]
    fn model_degrees() {
        let cover = cover_p5(3);
        let model = explicit_model(&cover, 50_000_000).expect("explicit model");
        assert_eq!(model.a.deg(), 3);
        assert_eq!(model.b.deg(), 4);
        assert_eq!(model.f.deg(), 7);
    }

    /// The solver never returns the degenerate `q₀ = t²` family: `q₀` is
    /// squarefree and shares no root with its Frobenius conjugates.
    #[test]
    fn solution_is_non_degenerate() {
        let cover = cover_p5(4);
        let fq = &cover.fq6;
        let v1 = V1Test::new(&cover).expect("V1 test");
        let sol = solve_three_squares(&cover, 50_000_000).expect("solve");
        let four = Poly::from_coeffs(vec![4], &fq.f);
        let disc = fq.sub(&fq.mul(&sol.b, &sol.b), &fq.mul(&four, &sol.c));
        assert!(!disc.is_zero(), "q_0 squarefree");
        let one_t = Poly::from_coeffs(vec![1], &fq.f);
        let q0 = ExtPoly::from_coeffs(vec![sol.c.clone(), sol.b.clone(), one_t], fq);
        let q1 = frob_extpoly(&v1, &q0, fq);
        let q2 = frob_extpoly(&v1, &q1, fq);
        assert!(q0.gcd(&q1, fq).gcd(&q2, fq).deg() <= 0, "conjugates coprime");
    }

    /// A cap below the cost of the first hit is reported, not hidden.
    #[test]
    fn exhausted_search_is_reported() {
        let cover = cover_p5(1);
        match solve_three_squares(&cover, 5) {
            Err(RrError::SolveExhausted { inner_tests }) => {
                assert!(inner_tests > 5, "cap reported with its count");
            }
            other => panic!("expected SolveExhausted, got {other:?}"),
        }
    }
}
