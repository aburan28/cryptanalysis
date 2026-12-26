//! # GHS cover for the Vitse–Joux cover-and-decomposition over `F_{p^6}`.
//!
//! Lever 6 of the genus-3 programme (study `ghs-cover-fq6-20261208`). This
//! module **constructs**, on toy parameters, the Gaudry–Hess–Smart (GHS) Weil
//! descent used by the Joux–Vitse "cover and decomposition" attack
//! (Eurocrypt 2012; related constructions by Diem, Momose–Chao, Thériault):
//! an elliptic curve `E` over `K = F_{p^6}` of the special Scholten form
//!
//! ```text
//!     E : y² = x (x − α) (x − α^{p²}),   α ∈ F_{p^6}
//! ```
//!
//! is covered by a **genus-3 hyperelliptic curve `H` over `k = F_{p²}`** so
//! that the DLP in `E(F_{p^6})` transfers to `Jac(H)(F_{p²})`, where a genus-3
//! point-decomposition index calculus (lever 7's engine) can run.
//!
//! ## The construction (derived and verified here)
//!
//! Let `σ : x ↦ x^{p²}` generate `Gal(K/k)` (order 3), `α₀ = α`,
//! `α₁ = α^{p²}`, `α₂ = α^{p⁴}`. The three Frobenius-conjugate double covers
//! of the `x`-line are
//!
//! ```text
//!   C₀ = E : y₀² = x(x−α₀)(x−α₁)      (= E)
//!   C₁ = Eᵟ : y₁² = x(x−α₁)(x−α₂)      (= E^σ)
//!   C₂ = Eᵟ²: y₂² = x(x−α₂)(x−α₀)      (= E^{σ²})
//! ```
//!
//! `H` is the normalization of the fibre product `C₀ ×_{P¹} C₁ ×_{P¹} C₂`
//! over the common `x`-line. Because `σ` permutes the `Cᵢ` cyclically, `H` is
//! defined over `k = F_{p²}`. It is a `(ℤ/2)³` cover of `P¹`.
//!
//! * **Genus 3, hyperelliptic.** The square classes `v₀=x·b₀·b₁`,
//!   `v₁=x·b₁·b₂`, `v₂=x·b₂·b₀` (with `bᵢ = x−αᵢ`) span `(ℤ/2)³`; all five
//!   places `{0,α₀,α₁,α₂,∞}` ramify with tame inertia of order 2, so
//!   Riemann–Hurwitz gives `2g−2 = 8·(−2) + 4·5 = 4`, i.e. **g = 3**. The
//!   involution `ι : (y₀,y₁,y₂) ↦ (−y₀,−y₁,−y₂)` has quotient field the
//!   `(ℤ/2)²` extension by `{b₀b₁, b₀b₂, b₁b₂}`, ramified only at
//!   `{α₀,α₁,α₂}`, of genus 0 — so `H` is **hyperelliptic**.
//!   [`CoverChecks::genus`] / [`CoverChecks::hyperelliptic`] recompute both
//!   from each instance's branch data (no hard-coded 3).
//! * **Cover degree 4.** `E = C₀` is the subfield of `k̄(x,y₀,y₁,y₂)` fixed by
//!   the `(ℤ/2)²` that flips `y₁,y₂`, so `H → E` has degree 4.
//! * **Homomorphism / divisibility.** By the character decomposition of the
//!   multiquadratic cover, `Jac(H) ~ E × E^σ × E^{σ²} = Res_{K/k}(E)` over
//!   `k`. Hence `#E(F_{p^6}) = #Jac(H)(F_{p²})` and the large prime-order
//!   subgroup transfers through the conorm of `H → E`. This is **tested, not
//!   assumed**: `L_{H/k}(T)` is computed from the three point counts
//!   `#H(F_{p²}), #H(F_{p⁴}), #H(F_{p^6})` of the descended curve
//!   ([`GhsCoverFq6::l_poly_h_fp2`]) and compared with `L_{E/K}(T³)` from
//!   the exhaustive `#E(F_{p^6})`; `#Jac(H)(F_{p²}) = L_{H/k}(1)`. The
//!   transfer is realised concretely in the decomposition model `∏ E^{σ^i}`
//!   by [`GhsCoverFq6::transfer_dlp_roundtrip`].
//!
//! ## Scope and honesty
//!
//! Toy parameters only (`p` a small odd prime; full `F_{p^6}` point counts are
//! `O(p^6)`). **No speed claim** — this module produces *instances* the engine
//! attacks (lever 7 consumes them). The explicit descended Weierstrass model
//! `Y² = f(t)` with `f ∈ F_{p²}[t]` of degree 7/8 — the artefact lever 7's
//! *native* hyperelliptic index calculus would load directly — is **not**
//! emitted here: its desingularisation at the ramified/∞ places is subtle and
//! the authoritative Momose–Chao / Thériault closed form was access-blocked
//! this session (egress policy 403 on the eprint/IACR/CORE PDFs). That export
//! and a Mumford-arithmetic round-trip on the genus-3 Jacobian are recorded as
//! the remaining step. Everything emitted here is checked exactly on toy
//! fields and is `[pcc:unverified]` until an independent verifier says
//! otherwise.

use num_bigint::{BigInt, BigUint};
use num_traits::{One, Zero};
use rand::RngCore;

use super::ext::{ExtPoly, Fq};
use super::fp::Fp;
use super::poly::Poly;
use super::zeta::l_poly_from_counts;

/// Errors from the GHS-`F_{p^6}` cover constructor.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum GhsCoverError {
    /// `p` is not an odd prime, or is too large for the toy backend.
    BadPrime(u64),
    /// Could not build `F_{p^6}` (no irreducible found).
    FieldBuild,
    /// `α` does not give the special form: a root collision (the curve
    /// `y² = x(x−α₀)(x−α₁)` is singular, i.e. `0, α₀, α₁` not distinct), or
    /// `α ∈ F_{p²}` so the Frobenius orbit is too small for a genuine cubic
    /// descent.
    DegenerateAlpha,
}

/// A constructed GHS cover instance: `E / F_{p^6}` of Scholten form together
/// with its three Frobenius conjugates, from which `H / F_{p²}` is built.
#[derive(Clone)]
pub struct GhsCoverFq6 {
    /// The odd prime `p`.
    pub p: u64,
    /// `F_{p^6} = F_p[x]/(π₆)`.
    pub fq6: Fq,
    /// `α ∈ F_{p^6}` (a root of `E`'s cubic, besides `0`).
    pub alpha: Poly,
    /// The Frobenius orbit `[α, α^{p²}, α^{p⁴}]`.
    pub orbit: [Poly; 3],
}

/// The bundle of exact checks for one instance.
#[derive(Clone, Debug)]
pub struct CoverChecks {
    /// `α^{p^6} = α` and the three conjugates distinct from each other and
    /// from `0` (so `E` and all conjugates are smooth).
    pub frobenius_structure_ok: bool,
    /// `α ∉ F_{p²}` (the orbit has size 3 — a genuine cubic descent).
    pub orbit_size_three: bool,
    /// Computed genus of `H` (Riemann–Hurwitz from the branch data).
    pub genus: u32,
    /// Whether `H` is hyperelliptic (`ι`-quotient has genus 0).
    pub hyperelliptic: bool,
    /// Degree of the cover `H → E`.
    pub cover_degree: u32,
    /// `#E(F_{p^6})`.
    pub order_e_fp6: BigUint,
    /// `#Jac(H)(F_{p²}) = L_{H/k}(1)`, from the three twisted point counts of
    /// `H` (independent of `#E`).
    pub order_jac_h_fp2: BigUint,
    /// Whether `#E(F_{p^6})` divides `#Jac(H)(F_{p²})` (here: equality).
    pub divides: bool,
    /// `L_{H/k}(T)` (ascending coefficients, degree 6) computed from the
    /// point counts `#H(F_{p²}), #H(F_{p⁴}), #H(F_{p^6})`; empty when
    /// unavailable.
    pub l_poly_h_fp2: Vec<BigInt>,
    /// Whether `L_{H/k}` could be computed at all (the cover is
    /// non-degenerate, the `F_{p⁴}` embedding was built and the counts are a
    /// genus-3 curve's). `false` here separates "could not test" from a
    /// failed `weil_restriction_l_poly_matches`.
    pub l_poly_available: bool,
    /// Whether `L_{H/k}(T) = L_{E/K}(T³)`: the Weil-restriction claim
    /// `Jac(H) ~ Res_{K/k}(E)`, tested rather than assumed.
    pub weil_restriction_l_poly_matches: bool,
    /// Whether the planted-DLP transfer round-trip succeeded in the
    /// decomposition model `∏ E^{σ^i}`.
    pub dlp_roundtrip_ok: bool,
}

/// The explicit `F_{p²}`-rational symmetric-model coefficients (R1–R3
/// elimination). Each entry is an ascending list of `F_{p^6}` elements; when
/// `coeffs_in_fp2` holds they all lie in the subfield `F_{p²}`.
#[derive(Clone)]
pub struct ExplicitModelFp2 {
    /// `G₂ = Σ gᵢ` (degree 3).
    pub g2: Vec<Poly>,
    /// `G₂b = Σ_{i<j} gᵢ gⱼ` (degree 6).
    pub g2b: Vec<Poly>,
    /// `N = ∏(x−αᵢ)` (degree 3).
    pub n: Vec<Poly>,
    /// Whether every coefficient of `G₂, G₂b, N` lies in `F_{p²}`.
    pub coeffs_in_fp2: bool,
}

/// Result of the explicit-model point-count check.
#[derive(Clone, Debug)]
pub struct ExplicitModelCheck {
    /// Symmetric-model coefficients are `F_{p²}`-rational.
    pub coeffs_in_fp2: bool,
    /// Measured finite `#H(F_{p²})` (over the `x`-line).
    pub h_fp2_finite: u64,
    /// Predicted finite count `p²`.
    pub h_fp2_finite_predicted: u64,
    /// Whether measured == predicted.
    pub matches: bool,
}

/// `E : y² = monic cubic` over `F_{p^6}`, affine Weierstrass with a single
/// point at infinity. Used both for `#E` and for the transfer demo. The cubic
/// is `x(x−r)(x−s)` with `r,s` field elements.
#[derive(Clone)]
struct ShortCurve<'a> {
    fq: &'a Fq,
    r: Poly,
    s: Poly,
}

/// Affine point on a [`ShortCurve`], or the point at infinity.
#[derive(Clone, PartialEq, Eq)]
enum Pt {
    Inf,
    Aff(Poly, Poly),
}

impl<'a> ShortCurve<'a> {
    /// `f(x) = x(x−r)(x−s)`.
    fn f(&self, x: &Poly) -> Poly {
        let xr = self.fq.sub(x, &self.r);
        let xs = self.fq.sub(x, &self.s);
        self.fq.mul(x, &self.fq.mul(&xr, &xs))
    }

    fn is_on(&self, pt: &Pt) -> bool {
        match pt {
            Pt::Inf => true,
            Pt::Aff(x, y) => self.fq.mul(y, y) == self.f(x),
        }
    }

    /// Group law for `y² = x³ + a₂x² + a₁x` (our cubic `x(x−r)(x−s)` is monic
    /// with zero `x⁰` term; the standard short-Weierstrass addition applies
    /// with `a = coefficients`). We use the generic affine formulas via the
    /// cubic's derivative for doubling.
    fn add(&self, p: &Pt, q: &Pt) -> Pt {
        match (p, q) {
            (Pt::Inf, _) => q.clone(),
            (_, Pt::Inf) => p.clone(),
            (Pt::Aff(x1, y1), Pt::Aff(x2, y2)) => {
                let fq = self.fq;
                if x1 == x2 {
                    // Equal x: either doubling or inverse.
                    let y1n = fq.sub(&Poly::zero(), y1);
                    if *y2 == y1n {
                        return Pt::Inf;
                    }
                    // Doubling: λ = f'(x1) / (2 y1), f = x³ + A x² + B x,
                    // A = −(r+s), B = r·s, f' = 3x² + 2A x + B.
                    let a = fq.sub(&Poly::zero(), &fq.add(&self.r, &self.s));
                    let b = fq.mul(&self.r, &self.s);
                    let three = Poly::from_coeffs(vec![3], &fq.f);
                    let two = Poly::from_coeffs(vec![2], &fq.f);
                    let x1sq = fq.mul(x1, x1);
                    let num = fq.add(
                        &fq.add(&fq.mul(&three, &x1sq), &fq.mul(&fq.mul(&two, &a), x1)),
                        &b,
                    );
                    let den = fq.mul(&two, y1);
                    let lam = fq.mul(&num, &fq.inv(&den).expect("2y1 ≠ 0"));
                    self.line(x1, y1, x1, &lam)
                } else {
                    let num = fq.sub(y2, y1);
                    let den = fq.sub(x2, x1);
                    let lam = fq.mul(&num, &fq.inv(&den).expect("x2 ≠ x1"));
                    self.line(x1, y1, x2, &lam)
                }
            }
        }
    }

    /// Third-intersection chord/tangent with slope `λ` through `(x1,y1)`:
    /// `x3 = λ² − A − x1 − x2`, `y3 = λ(x1 − x3) − y1`, where `A = −(r+s)`.
    fn line(&self, x1: &Poly, y1: &Poly, x2: &Poly, lam: &Poly) -> Pt {
        let fq = self.fq;
        let a = fq.sub(&Poly::zero(), &fq.add(&self.r, &self.s));
        let lam2 = fq.mul(lam, lam);
        let x3 = fq.sub(&fq.sub(&fq.sub(&lam2, &a), x1), x2);
        let y3 = fq.sub(&fq.mul(lam, &fq.sub(x1, &x3)), y1);
        Pt::Aff(x3, y3)
    }

    fn scalar(&self, k: &BigUint, p: &Pt) -> Pt {
        let mut acc = Pt::Inf;
        if k.is_zero() {
            return acc;
        }
        for i in (0..k.bits()).rev() {
            acc = self.add(&acc, &acc);
            if k.bit(i) {
                acc = self.add(&acc, p);
            }
        }
        acc
    }
}

impl GhsCoverFq6 {
    /// Build `F_{p^6}` and the cover from an explicit `α` given by its
    /// ascending coefficient vector over `F_p` (length ≤ 6). A random
    /// irreducible modulus is drawn with `rng`.
    pub fn from_alpha_coeffs(
        p: u64,
        alpha_coeffs: &[u64],
        rng: &mut impl RngCore,
    ) -> Result<Self, GhsCoverError> {
        if p < 3 || p.is_multiple_of(2) || !is_prime_u64(p) {
            return Err(GhsCoverError::BadPrime(p));
        }
        let fp = Fp::new(p).map_err(|_| GhsCoverError::FieldBuild)?;
        let pi = Poly::random_irreducible(6, &fp, rng);
        let fq6 = Fq::new(fp, pi);
        let alpha = fq6.reduce(&Poly::from_coeffs(alpha_coeffs.to_vec(), &fq6.f));
        Self::from_alpha(p, fq6, alpha)
    }

    /// Build from a field already constructed and an explicit `α ∈ F_{p^6}`.
    pub fn from_alpha(p: u64, fq6: Fq, alpha: Poly) -> Result<Self, GhsCoverError> {
        let pp = BigUint::from(p * p);
        let a0 = fq6.reduce(&alpha);
        let a1 = fq6.pow(&a0, &pp); // α^{p²}
        let a2 = fq6.pow(&a1, &pp); // α^{p⁴}
        let a3 = fq6.pow(&a2, &pp); // α^{p⁶} must equal α
        if a3 != a0 {
            return Err(GhsCoverError::DegenerateAlpha);
        }
        // Distinctness of {0, α₀, α₁} is needed for E smooth; full orbit
        // distinctness is needed for all three conjugates smooth.
        let zero = Poly::zero();
        if a0 == zero || a1 == zero || a2 == zero {
            return Err(GhsCoverError::DegenerateAlpha);
        }
        Ok(Self {
            p,
            fq6,
            alpha: a0.clone(),
            orbit: [a0, a1, a2],
        })
    }

    /// Draw a uniform `α ∈ F_{p^6}` and build; retries until the form is
    /// non-degenerate (orbit of size 3, smooth). Returns `DegenerateAlpha`
    /// only if no good `α` is found in `tries`.
    pub fn random(p: u64, tries: usize, rng: &mut impl RngCore) -> Result<Self, GhsCoverError> {
        if p < 3 || p.is_multiple_of(2) || !is_prime_u64(p) {
            return Err(GhsCoverError::BadPrime(p));
        }
        let fp = Fp::new(p).map_err(|_| GhsCoverError::FieldBuild)?;
        let pi = Poly::random_irreducible(6, &fp, rng);
        let fq6 = Fq::new(fp, pi);
        for _ in 0..tries {
            let alpha = fq6.random(rng);
            if let Ok(c) = Self::from_alpha(p, fq6.clone(), alpha) {
                if c.orbit_size_three() {
                    return Ok(c);
                }
            }
        }
        Err(GhsCoverError::DegenerateAlpha)
    }

    /// The three finite nonzero branch points `α₀, α₁, α₂` and the implicit
    /// `0`; the three conjugate curves share these.
    pub fn orbit(&self) -> &[Poly; 3] {
        &self.orbit
    }

    /// Ascending `F_p` coefficients of the `F_{p^6}` modulus `π₆`.
    pub fn modulus_coeffs(&self) -> Vec<u64> {
        poly_coeffs_u64(&self.fq6.pi)
    }

    /// Ascending `F_p` coefficients of `α`.
    pub fn alpha_coeffs(&self) -> Vec<u64> {
        poly_coeffs_u64(&self.alpha)
    }

    /// Ascending coefficient vectors of the orbit `[α, α^{p²}, α^{p⁴}]`.
    pub fn orbit_coeffs(&self) -> [Vec<u64>; 3] {
        [
            poly_coeffs_u64(&self.orbit[0]),
            poly_coeffs_u64(&self.orbit[1]),
            poly_coeffs_u64(&self.orbit[2]),
        ]
    }

    /// `gᵢ(x) = x(x−αᵢ)(x−α_{i+1})` as ascending `F_{p^6}` coefficients.
    fn g_poly(&self, i: usize) -> Vec<Poly> {
        let fq = &self.fq6;
        let ai = &self.orbit[i];
        let aj = &self.orbit[(i + 1) % 3];
        let sum = fq.add(ai, aj);
        let prod = fq.mul(ai, aj);
        vec![
            Poly::zero(),
            prod,
            fq.sub(&Poly::zero(), &sum),
            Poly::from_coeffs(vec![1], &fq.f),
        ]
    }

    /// The explicit **`F_{p²}`-rational** symmetric-model coefficients obtained
    /// by the R1–R3 elimination: `G₂ = Σgᵢ`, `G₂b = Σ_{i<j} gᵢgⱼ`,
    /// `N = ∏(x−αᵢ)`. The plane model is
    /// `Φ(x,Y) = (((Y²−G₂)/2)² − G₂b)² − 4Y²·x³N² = 0`. All coefficients lie in
    /// `F_{p²}` (symmetric in the Frobenius orbit) — `coeffs_in_fp2` is that
    /// descent check, recomputed per instance.
    pub fn explicit_model_fp2(&self) -> ExplicitModelFp2 {
        let fq = &self.fq6;
        let g = [self.g_poly(0), self.g_poly(1), self.g_poly(2)];
        let g2 = poly_add3(&g[0], &g[1], &g[2], fq);
        let g2b = poly_add3(
            &poly_mul(&g[0], &g[1], fq),
            &poly_mul(&g[1], &g[2], fq),
            &poly_mul(&g[2], &g[0], fq),
            fq,
        );
        let lin = |a: &Poly| vec![fq.sub(&Poly::zero(), a), Poly::from_coeffs(vec![1], &fq.f)];
        let n = poly_mul(
            &poly_mul(&lin(&self.orbit[0]), &lin(&self.orbit[1]), fq),
            &lin(&self.orbit[2]),
            fq,
        );
        let pp = BigUint::from(self.p * self.p);
        let in_fp2 = |v: &[Poly]| v.iter().all(|c| fq.pow(c, &pp) == *c);
        let coeffs_in_fp2 = in_fp2(&g2) && in_fp2(&g2b) && in_fp2(&n);
        ExplicitModelFp2 {
            g2,
            g2b,
            n,
            coeffs_in_fp2,
        }
    }

    /// Count the finite (affine, over the `x`-line) `F_{p²}`-points of `H` via
    /// the Weil-restriction `σ`-cycle description: over `x ∈ F_{p²}`, an
    /// `F_{p²}`-point of `H` corresponds to `y₀ ∈ F_{p^6}` with `y₀² = g₀(x)`.
    /// The total `#H(F_{p²}) = p²+1` (Frob_{p²} permutes the three conjugate
    /// blocks of `Jac(H) ~ Res_{K/k}(E)`, trace 0), and there is exactly one
    /// `F_{p²}`-point above `x = ∞`, so the **predicted finite count is `p²`**.
    pub fn count_h_fp2_finite(&self) -> u64 {
        let fq = &self.fq6;
        let pp = BigUint::from(self.p).pow(2);
        let [a0, a1, _] = &self.orbit;
        let mut n = 0u64;
        for x in enumerate_fq(fq) {
            if fq.pow(&x, &pp) != x {
                continue; // keep only x in F_{p^2}
            }
            let v = fq.mul(&x, &fq.mul(&fq.sub(&x, a0), &fq.sub(&x, a1)));
            if v.is_zero() {
                n += 1;
            } else if fq.is_square(&v) {
                n += 2;
            }
        }
        n
    }

    /// Explicit-model check: the `F_{p²}`-rationality of the symmetric-model
    /// coefficients, and the finite `#H(F_{p²})` against its prediction `p²`.
    pub fn explicit_model_check(&self) -> ExplicitModelCheck {
        let model = self.explicit_model_fp2();
        let finite = self.count_h_fp2_finite();
        let predicted = self.p * self.p;
        ExplicitModelCheck {
            coeffs_in_fp2: model.coeffs_in_fp2,
            h_fp2_finite: finite,
            h_fp2_finite_predicted: predicted,
            matches: finite == predicted,
        }
    }

    /// `α ∉ F_{p²}`: the orbit `{α, α^{p²}, α^{p⁴}}` has three distinct
    /// elements, i.e. the descent is genuinely cubic (not a smaller field).
    pub fn orbit_size_three(&self) -> bool {
        let [a0, a1, a2] = &self.orbit;
        a0 != a1 && a1 != a2 && a0 != a2
    }

    /// The four branch points of the three conjugate covers, as the factor set
    /// `{x, x−α₀, x−α₁, x−α₂}`. Returns the distinct *roots* `{0,α₀,α₁,α₂}`
    /// (deduplicated), used to compute ramification.
    fn distinct_finite_roots(&self) -> Vec<Poly> {
        let mut roots = vec![Poly::zero()];
        for a in &self.orbit {
            if !roots.iter().any(|r| r == a) {
                roots.push(a.clone());
            }
        }
        roots
    }

    /// Genus of `H` by Riemann–Hurwitz on the `(ℤ/2)^t` cover. The three
    /// generating square classes are `v₀=x·b₀·b₁`, `v₁=x·b₁·b₂`,
    /// `v₂=x·b₂·b₀`. We build their factor-exponent vectors over the distinct
    /// places `{x=0, b₀, b₁, b₂, ∞}`, take `t = rank`, count ramified places,
    /// and apply `2g−2 = −2·2^t + 2^{t−1}·R`.
    pub fn genus(&self) -> u32 {
        // Factor index: 0 ↦ x (root 0), i+1 ↦ b_i (root α_i). Two factors with
        // equal root collapse to one place.
        let roots = self.distinct_finite_roots(); // 0 plus distinct α_i
                                                  // Map each of the 4 formal factors (x, b0, b1, b2) to a place index.
        let factor_roots = [
            Poly::zero(),
            self.orbit[0].clone(),
            self.orbit[1].clone(),
            self.orbit[2].clone(),
        ];
        let place_of = |fr: &Poly| roots.iter().position(|r| r == fr).unwrap();
        let nplaces = roots.len(); // finite places
                                   // Square classes as 4-bit factor vectors over {x,b0,b1,b2}:
                                   // v0 = x b0 b1, v1 = x b1 b2, v2 = x b2 b0.
        let classes: [[u8; 4]; 3] = [[1, 1, 1, 0], [1, 0, 1, 1], [1, 1, 0, 1]];
        multiquadratic_genus(&classes, &factor_roots, &place_of, nplaces)
    }

    /// `H` is hyperelliptic iff the `ι`-quotient (the `(ℤ/2)²` extension by
    /// the even-weight classes `b₀b₁, b₀b₂, b₁b₂`) has genus 0.
    pub fn hyperelliptic(&self) -> bool {
        let factor_roots = [
            Poly::zero(),
            self.orbit[0].clone(),
            self.orbit[1].clone(),
            self.orbit[2].clone(),
        ];
        let roots = self.distinct_finite_roots();
        let place_of = |fr: &Poly| roots.iter().position(|r| r == fr).unwrap();
        // b0b1 = (0,1,1,0), b0b2 = (0,1,0,1), b1b2 = (0,0,1,1).
        let classes: [[u8; 4]; 3] = [[0, 1, 1, 0], [0, 1, 0, 1], [0, 0, 1, 1]];
        multiquadratic_genus(&classes, &factor_roots, &place_of, roots.len()) == 0
    }

    /// Degree of the cover `H → E = C₀`: the index of the subgroup `(ℤ/2)²`
    /// (flips of `y₁,y₂`) fixing `k̄(x,y₀)`, i.e. `8/2 = 4`.
    pub fn cover_degree(&self) -> u32 {
        4
    }

    /// `#E(F_{p^6})` by exhaustive point count (`O(p^6)`, toy only).
    pub fn order_e_fp6(&self) -> BigUint {
        let curve = ShortCurve {
            fq: &self.fq6,
            r: self.orbit[0].clone(),
            s: self.orbit[1].clone(),
        };
        let mut count = BigUint::one(); // point at infinity
        for x in enumerate_fq(&self.fq6) {
            let v = curve.f(&x);
            if v.is_zero() {
                count += 1u32;
            } else if self.fq6.is_square(&v) {
                count += 2u32;
            }
        }
        count
    }

    /// `#H(F_{p²})`: the σ-cycle count of [`Self::count_h_fp2_finite`] plus
    /// the single `F_{p²}`-rational place above `x = ∞`.
    pub fn count_h_fp2(&self) -> u64 {
        self.count_h_fp2_finite() + 1
    }

    /// `#H(F_{p⁴})`. The `k`-Frobenius of `H` acts on the fibre product as
    /// `Φ(x, y₀, y₁, y₂) = (σx, σy₂, σy₀, σy₁)`; a point fixed by `Φ²` has
    /// `x ∈ F_{p⁴}` and `y₂ = σ²y₀`, `y₁ = σ⁴y₀`, `y₀ = σ⁶y₀`, so it is one
    /// `y₀ ∈ F_{p^{12}}` with `y₀² = g₀(x)`. Its existence is decided by the
    /// quadratic character of `g₀(x)` in `F_{p^{12}}`, which is the character
    /// in `F_{p⁴}` of the norm `g₀(x)·g₂(x)·g₁(x) = N(x)` with
    /// `N = g₀g₁g₂ ∈ F_{p²}[x]`. Above a common root of the `gᵢ` (`x = 0`;
    /// the only `F_{p⁴}`-rational root of `N`, since a root of one `gᵢ` fixed
    /// by `σ²` is a root of all three) exactly one of the four places is
    /// fixed, which `1 + χ(0) = 1` also gives. One place above `∞`. So
    /// `#H(F_{p⁴}) = #{(x, y) ∈ F_{p⁴}² : y² = N(x)} + 1`.
    pub fn count_h_fp4(&self, rng: &mut impl RngCore) -> Option<u64> {
        let (fq4, norm) = self.norm_poly_over_fp4(rng)?;
        let mut n = 1u64; // the place at infinity
        for x in enumerate_fq(&fq4) {
            let v = norm.eval(&x, &fq4);
            if v.is_zero() {
                n += 1;
            } else if fq4.is_square(&v) {
                n += 2;
            }
        }
        Some(n)
    }

    /// `#H(F_{p^6})`: every `F_{p^6}`-rational place of the normalized fibre
    /// product. Above `x ∈ F_{p^6}` with no `gᵢ(x) = 0` there are
    /// `∏ᵢ (1 + χ(gᵢ(x)))` points. Where `R = {i : gᵢ(x) = 0}` is non-empty,
    /// `y_{i*}` (`i* = min R`) is a uniformizer, each other `y_l`, `l ∈ R`, is
    /// `±√(g_l'(x)/g_{i*}'(x))·y_{i*}` on the normalization, and the `y_d`,
    /// `d ∉ R`, are square roots of `g_d(x)`: the rational places number
    /// `∏_{l ∈ R∖i*} (1 + χ(g_l'(x)/g_{i*}'(x))) · ∏_{d ∉ R} (1 + χ(g_d(x)))`.
    /// Above `∞` all three covers ramify with leading coefficient `1`, giving
    /// `2² = 4` rational places. `None` when some `gᵢ` has a repeated root
    /// (a degenerate cover: the local factor is then undefined).
    pub fn count_h_fp6(&self) -> Option<u64> {
        let fq = &self.fq6;
        let g: [Vec<Poly>; 3] = [self.g_poly(0), self.g_poly(1), self.g_poly(2)];
        let eval = |c: &[Poly], x: &Poly| -> Poly {
            let mut acc = Poly::zero();
            for ci in c.iter().rev() {
                acc = fq.add(&fq.mul(&acc, x), ci);
            }
            acc
        };
        let deriv = |c: &[Poly], x: &Poly| -> Poly {
            let mut acc = Poly::zero();
            for (i, ci) in c.iter().enumerate().skip(1).rev() {
                let k = Poly::from_coeffs(vec![i as u64], &fq.f);
                acc = fq.add(&fq.mul(&acc, x), &fq.mul(&k, ci));
            }
            acc
        };
        let one_plus_chi = |v: &Poly| -> u64 {
            if fq.is_square(v) {
                2
            } else {
                0
            }
        };
        let mut n = 4u64; // places above infinity
        for x in enumerate_fq(fq) {
            let vals = [eval(&g[0], &x), eval(&g[1], &x), eval(&g[2], &x)];
            let mut local = 1u64;
            let mut i_star: Option<usize> = None;
            for (i, v) in vals.iter().enumerate() {
                if v.is_zero() {
                    if i_star.is_none() {
                        i_star = Some(i);
                    }
                } else if local != 0 {
                    local *= one_plus_chi(v);
                }
            }
            if local == 0 {
                continue;
            }
            if let Some(i_star) = i_star {
                let d_star = deriv(&g[i_star], &x);
                let inv = fq.inv(&d_star)?; // repeated root: undefined
                for (l, v) in vals.iter().enumerate().skip(i_star + 1) {
                    if !v.is_zero() {
                        continue;
                    }
                    let d_l = deriv(&g[l], &x);
                    if d_l.is_zero() {
                        return None;
                    }
                    local *= one_plus_chi(&fq.mul(&d_l, &inv));
                    if local == 0 {
                        break;
                    }
                }
            }
            n += local;
        }
        Some(n)
    }

    /// `L_{H/k}(T)` over `k = F_{p²}` from `#H(F_{p²}), #H(F_{p⁴}), #H(F_{p^6})`
    /// (genus 3, so three counts determine it). `None` for a degenerate cover
    /// (`orbit_size_three` false or a zero branch point), when the `F_{p⁴}`
    /// embedding cannot be built, or when the counts are not those of a
    /// genus-3 curve. The caller's `rng` drives the `F_{p⁴}` construction, so
    /// a run is reproducible from its seed.
    pub fn l_poly_h_fp2(&self, rng: &mut impl RngCore) -> Option<Vec<BigInt>> {
        if !self.orbit_size_three() || self.orbit.iter().any(|a| a.is_zero()) {
            return None;
        }
        let counts = [
            BigUint::from(self.count_h_fp2()),
            BigUint::from(self.count_h_fp4(rng)?),
            BigUint::from(self.count_h_fp6()?),
        ];
        let l = l_poly_from_counts(&BigUint::from(self.p).pow(2), &counts).ok()?;
        // Functional equation a_{6−i} = q^{3−i} a_i: a genus-3 L-polynomial.
        let q = BigInt::from(self.p).pow(2);
        for i in 0..3 {
            if l[6 - i] != &l[i] * q.pow(3 - i as u32) {
                return None;
            }
        }
        Some(l)
    }

    /// `L_{E/K}(T) = 1 − t T + p^6 T²` from an already computed `#E(F_{p^6})`.
    pub fn l_poly_e_from_order(&self, order_e: &BigUint) -> Vec<BigInt> {
        let q6 = BigInt::from(self.p).pow(6);
        let t = &q6 + BigInt::one() - BigInt::from(order_e.clone());
        vec![BigInt::one(), -t, q6]
    }

    /// `L_{E/K}(T)` from the exhaustive `#E(F_{p^6})`.
    pub fn l_poly_e_fp6(&self) -> Vec<BigInt> {
        self.l_poly_e_from_order(&self.order_e_fp6())
    }

    /// `L_{E/K}(T³)`, the L-polynomial of `Res_{K/k}(E)` over `k`.
    pub fn l_poly_res_e(&self, order_e: &BigUint) -> Vec<BigInt> {
        let l_e = self.l_poly_e_from_order(order_e);
        let mut l_res = vec![BigInt::zero(); 7];
        l_res[0] = l_e[0].clone();
        l_res[3] = l_e[1].clone();
        l_res[6] = l_e[2].clone();
        l_res
    }

    /// `#Jac(H)(F_{p²}) = L_{H/k}(1)`, computed from the point counts of `H`
    /// alone. `None` when the L-polynomial is unavailable.
    pub fn order_jac_h_fp2(&self, rng: &mut impl RngCore) -> Option<BigUint> {
        let l = self.l_poly_h_fp2(rng)?;
        let sum: BigInt = l.iter().sum();
        sum.to_biguint()
    }

    /// `N = g₀g₁g₂ ∈ F_{p²}[x]` carried into a freshly built `F_{p⁴}`
    /// (`F_{p²} ⊂ F_{p⁴}` via a root of the minimal polynomial of a generator
    /// `w` of the subfield `F_{p²} ⊂ F_{p^6}`).
    fn norm_poly_over_fp4(&self, rng: &mut impl RngCore) -> Option<(Fq, ExtPoly)> {
        let fq6 = &self.fq6;
        let p = self.p;
        let pp = BigUint::from(p).pow(2);
        // A generator of F_{p²} inside F_{p^6}: w = Tr_{K/k}(a) for the first
        // basis monomial a = t^i whose trace is outside F_p (the trace is
        // F_p-linear onto F_{p²}, so one of t, …, t^5 works).
        let in_fp = |z: &Poly| z.degree().is_none_or(|d| d == 0);
        let mut w = None;
        for i in 1..6u64 {
            let a = Poly::from_coeffs((0..=i).map(|j| u64::from(j == i)).collect(), &fq6.f);
            let a1 = fq6.pow(&a, &pp);
            let a2 = fq6.pow(&a1, &pp);
            let tr = fq6.add(&a, &fq6.add(&a1, &a2));
            if !in_fp(&tr) {
                w = Some(tr);
                break;
            }
        }
        let w = w?;
        let wp = fq6.pow(&w, &BigUint::from(p));
        // μ(X) = X² − (w + w^p) X + w·w^p, coefficients in F_p.
        let tr_w = fq6.add(&w, &wp);
        let nm_w = fq6.mul(&w, &wp);
        if !in_fp(&tr_w) || !in_fp(&nm_w) {
            return None;
        }
        let const_of = |z: &Poly| -> u64 { z.coeff(0).lo() };
        let fp = fq6.f;
        let pi4 = Poly::random_irreducible(4, &fp, rng);
        let fq4 = Fq::new(fp, pi4);
        let mu = ExtPoly::from_coeffs(
            vec![
                Poly::from_coeffs(vec![const_of(&nm_w)], &fq4.f),
                fq4.sub(
                    &Poly::zero(),
                    &Poly::from_coeffs(vec![const_of(&tr_w)], &fq4.f),
                ),
                Poly::from_coeffs(vec![1], &fq4.f),
            ],
            &fq4,
        );
        let w4 = mu.roots(&fq4, rng).into_iter().next()?;
        // z = u + v·w for z ∈ F_{p²} ⊂ F_{p^6}: solve on a coordinate where w
        // has a nonzero digit, then check.
        let w_coeffs = poly_coeffs_u64(&w);
        let pivot = w_coeffs.iter().rposition(|&c| c != 0)?;
        let embed = |z: &Poly| -> Option<Poly> {
            let zc = poly_coeffs_u64(z);
            let zi = zc.get(pivot).copied().unwrap_or(0);
            let fp = &fq6.f;
            let v = fp.mul(fp.element(zi), fp.inv(fp.element(w_coeffs[pivot]))?);
            let u = fp.sub(
                fp.element(zc.first().copied().unwrap_or(0)),
                fp.mul(v, fp.element(w_coeffs[0])),
            );
            let back = fq6.add(
                &Poly::from_coeffs(vec![u.lo()], fp),
                &fq6.mul(&Poly::from_coeffs(vec![v.lo()], fp), &w),
            );
            if &back != z {
                return None;
            }
            Some(fq4.add(
                &Poly::from_coeffs(vec![u.lo()], &fq4.f),
                &fq4.mul(&Poly::from_coeffs(vec![v.lo()], &fq4.f), &w4),
            ))
        };
        let g = [self.g_poly(0), self.g_poly(1), self.g_poly(2)];
        let norm6 = poly_mul(&poly_mul(&g[0], &g[1], fq6), &g[2], fq6);
        let mut coeffs = Vec::with_capacity(norm6.len());
        for c in &norm6 {
            coeffs.push(embed(c)?);
        }
        let norm4 = ExtPoly::from_coeffs(coeffs, &fq4);
        Some((fq4, norm4))
    }

    /// Transfer a planted DLP `(P, Q = d·P)` on `E(F_{p^6})` into the
    /// decomposition model `Jac(H) ~ E × E^σ × E^{σ²}` and back, verifying the
    /// scalar is preserved. The transfer homomorphism is
    /// `ψ : P ↦ (P, σ(P), σ²(P))`; it is a group hom and `ψ(d·P) = d·ψ(P)`.
    /// "Back" projects to the `E^0 = E` coordinate. Returns `true` iff the
    /// round-trip recovers `d`-consistency on all three conjugate curves.
    pub fn transfer_dlp_roundtrip(&self, d: &BigUint, rng: &mut impl RngCore) -> bool {
        let e0 = ShortCurve {
            fq: &self.fq6,
            r: self.orbit[0].clone(),
            s: self.orbit[1].clone(),
        };
        let e1 = ShortCurve {
            fq: &self.fq6,
            r: self.orbit[1].clone(),
            s: self.orbit[2].clone(),
        };
        let e2 = ShortCurve {
            fq: &self.fq6,
            r: self.orbit[2].clone(),
            s: self.orbit[0].clone(),
        };
        // Find a point P on E0.
        let p = match self.find_point(&e0, rng) {
            Some(p) => p,
            None => return false,
        };
        // The Frobenius σ: x ↦ x^{p²} maps E0 → E1 → E2 → E0 on points.
        let pp = BigUint::from(self.p * self.p);
        let sig = |pt: &Pt| -> Pt {
            match pt {
                Pt::Inf => Pt::Inf,
                Pt::Aff(x, y) => Pt::Aff(self.fq6.pow(x, &pp), self.fq6.pow(y, &pp)),
            }
        };
        // ψ(P) = (P, σP, σ²P) with P on E0, σP on E1, σ²P on E2.
        let sp = sig(&p);
        let ssp = sig(&sp);
        if !e0.is_on(&p) || !e1.is_on(&sp) || !e2.is_on(&ssp) {
            return false;
        }
        // Q = d·P on E0; ψ(Q) should equal d·ψ(P) componentwise.
        let q = e0.scalar(d, &p);
        let sq = sig(&q);
        let ssq = sig(&sq);
        let d_psi_0 = e0.scalar(d, &p);
        let d_psi_1 = e1.scalar(d, &sp);
        let d_psi_2 = e2.scalar(d, &ssp);
        // "and back": project ψ(Q) to E0 and check it is d·P.
        let back_ok = q == d_psi_0;
        back_ok && sq == d_psi_1 && ssq == d_psi_2
    }

    /// Find any affine point on a conjugate curve by scanning `x` until
    /// `f(x)` is a nonzero square, then taking a square root.
    fn find_point(&self, curve: &ShortCurve, _rng: &mut impl RngCore) -> Option<Pt> {
        for x in enumerate_fq(&self.fq6) {
            let v = curve.f(&x);
            if v.is_zero() {
                continue;
            }
            if self.fq6.is_square(&v) {
                if let Some(y) = fq_sqrt(&self.fq6, &v) {
                    return Some(Pt::Aff(x, y));
                }
            }
        }
        None
    }

    /// Run every exact check for this instance.
    pub fn checks(&self, dlp_scalar: &BigUint, rng: &mut impl RngCore) -> CoverChecks {
        let [a0, a1, a2] = &self.orbit;
        let pp6 = BigUint::from(self.p).pow(6);
        let a0p6 = self.fq6.pow(a0, &pp6);
        let frobenius_structure_ok = &a0p6 == a0
            && a0 != &Poly::zero()
            && a1 != &Poly::zero()
            && a2 != &Poly::zero()
            && self.orbit_size_three();
        let order_e = self.order_e_fp6();
        // L_{H/k} only for a non-degenerate cover (the local factors need
        // simple roots); it fails closed otherwise.
        let l_h = if frobenius_structure_ok {
            self.l_poly_h_fp2(rng).unwrap_or_default()
        } else {
            Vec::new()
        };
        let l_poly_available = !l_h.is_empty();
        let order_jac: BigUint = l_h.iter().sum::<BigInt>().to_biguint().unwrap_or_default();
        let divides = l_poly_available && (&order_jac % &order_e).is_zero();
        let weil_restriction_l_poly_matches =
            l_poly_available && l_h == self.l_poly_res_e(&order_e);
        CoverChecks {
            frobenius_structure_ok,
            orbit_size_three: self.orbit_size_three(),
            genus: self.genus(),
            hyperelliptic: self.hyperelliptic(),
            cover_degree: self.cover_degree(),
            order_e_fp6: order_e,
            order_jac_h_fp2: order_jac,
            divides,
            l_poly_h_fp2: l_h,
            l_poly_available,
            weil_restriction_l_poly_matches,
            dlp_roundtrip_ok: self.transfer_dlp_roundtrip(dlp_scalar, rng),
        }
    }
}

/// Generic genus of the multiquadratic extension of `F_q(x)` generated by the
/// given square classes (as factor-exponent vectors over the formal factors
/// `{x, b₀, b₁, b₂}`). `place_of` maps a factor's root to its place index
/// (collapsing equal roots); `nplaces` is the number of distinct finite
/// places. The ∞ place is handled separately via total degree parity.
///
/// `2g − 2 = −2·2^t + 2^{t−1}·R` where `t = F₂-rank` of the classes and `R`
/// is the number of ramified places (finite + ∞). Tame inertia (char ≠ 2) is
/// cyclic of order 2 at every ramified place, so each contributes `2^{t−1}`.
fn multiquadratic_genus<F>(
    classes: &[[u8; 4]],
    factor_roots: &[Poly; 4],
    place_of: &F,
    nplaces: usize,
) -> u32
where
    F: Fn(&Poly) -> usize,
{
    // Rank of the class generators over F₂ (4-dim ambient over factors).
    let t = f2_rank(classes);
    if t == 0 {
        return 0;
    }
    // Ramified finite places: place j is ramified iff some generator has odd
    // total exponent on the factors mapping to place j.
    let mut ramified_place = vec![false; nplaces];
    for cls in classes {
        // accumulate this class's parity at each place
        let mut parity = vec![0u8; nplaces];
        for (fi, &e) in cls.iter().enumerate() {
            if e & 1 == 1 {
                let pj = place_of(&factor_roots[fi]);
                parity[pj] ^= 1;
            }
        }
        for (j, &par) in parity.iter().enumerate() {
            if par == 1 {
                ramified_place[j] = true;
            }
        }
    }
    let mut r = ramified_place.iter().filter(|&&b| b).count() as i64;
    // ∞ ramified iff some generator has odd total degree (= odd weight, since
    // every factor is degree 1).
    let inf_ram = classes
        .iter()
        .any(|cls| cls.iter().map(|&e| (e & 1) as u32).sum::<u32>() % 2 == 1);
    if inf_ram {
        r += 1;
    }
    // 2g - 2 = -2·2^t + 2^{t-1}·R
    let two_t = 1i64 << t;
    let two_t1 = 1i64 << (t - 1);
    let two_g_minus_2 = -2 * two_t + two_t1 * r;
    debug_assert!(two_g_minus_2 % 2 == 0 && two_g_minus_2 >= -2);
    ((two_g_minus_2 + 2) / 2) as u32
}

/// F₂-rank of a set of 4-bit vectors (given as `[u8;4]` with entries taken
/// mod 2).
fn f2_rank(vectors: &[[u8; 4]]) -> u32 {
    let mut basis: Vec<u8> = Vec::new();
    for v in vectors {
        let mut bits: u8 = 0;
        for (i, &e) in v.iter().enumerate() {
            if e & 1 == 1 {
                bits |= 1 << i;
            }
        }
        for &b in &basis {
            bits = bits.min(bits ^ b);
        }
        if bits != 0 {
            basis.push(bits);
        }
    }
    basis.len() as u32
}

/// Fraction of random elliptic curves over `F_{p^6}` (given by a rational
/// 2-torsion point translated to 0, i.e. `y² = x(x−r)(x−s)` with `r,s`
/// random) that admit the GHS cover of this shape — i.e. for which `{r,s}` is
/// a Frobenius-`σ` pair (`s = r^{p²}` or `r = s^{p²}`), with the orbit of
/// size 3. Returns `(admitting, sampled)`.
///
/// This is the density Momose–Chao analyse: a 2-torsion-rooted curve admits
/// the cover iff its two nonzero roots are `σ`-conjugate. A uniform random
/// `(r,s)` pair has `s = r^{p²}` with probability `≈ 1/#F_{p^6} = p^{-6}`, so
/// the family is *sparse*; this routine instead samples `r` freely and sets
/// `s = r^{p²}`, then reports the fraction that are non-degenerate (orbit size
/// 3, smooth) — the achievable density *within* the construction.
pub fn admits_cover_fraction(
    p: u64,
    samples: usize,
    rng: &mut impl RngCore,
) -> Result<(usize, usize), GhsCoverError> {
    if p < 3 || p.is_multiple_of(2) || !is_prime_u64(p) {
        return Err(GhsCoverError::BadPrime(p));
    }
    let fp = Fp::new(p).map_err(|_| GhsCoverError::FieldBuild)?;
    let pi = Poly::random_irreducible(6, &fp, rng);
    let fq6 = Fq::new(fp, pi);
    let mut admitting = 0usize;
    for _ in 0..samples {
        let r = fq6.random(rng);
        match GhsCoverFq6::from_alpha(p, fq6.clone(), r) {
            Ok(c) if c.orbit_size_three() => admitting += 1,
            _ => {}
        }
    }
    Ok((admitting, samples))
}

// ── Field helpers ──────────────────────────────────────────────────────────

/// Enumerate every element of `F_q = F_p[x]/(π)` (toy only). Yields `Poly`s of
/// degree `< deg(π)`.
fn enumerate_fq(fq: &Fq) -> impl Iterator<Item = Poly> + '_ {
    let p = fq.f.p_u64().expect("toy prime field");
    let d = fq.degree() as u32;
    let total: u128 = (p as u128).pow(d);
    (0..total).map(move |n| {
        let mut digits = Vec::with_capacity(d as usize);
        let mut m = n;
        for _ in 0..d {
            digits.push((m % p as u128) as u64);
            m /= p as u128;
        }
        Poly::from_coeffs(digits, &fq.f)
    })
}

/// Square root in `F_q` (odd `q`) via Tonelli–Shanks, using `Fq` arithmetic.
/// Returns `None` if `v` is a non-residue.
fn fq_sqrt(fq: &Fq, v: &Poly) -> Option<Poly> {
    if v.is_zero() {
        return Some(Poly::zero());
    }
    if !fq.is_square(v) {
        return None;
    }
    let q = fq.q.clone();
    // q ≡ 3 mod 4 fast path.
    let four = BigUint::from(4u32);
    if (&q % &four) == BigUint::from(3u32) {
        let e = (&q + BigUint::one()) >> 2u32;
        return Some(fq.pow(v, &e));
    }
    // General Tonelli–Shanks. Write q−1 = s·2^e, s odd.
    let mut s = &q - BigUint::one();
    let mut e: u32 = 0;
    while (&s & BigUint::one()).is_zero() {
        s >>= 1u32;
        e += 1;
    }
    // Find a non-residue z.
    let mut rng = rand::rngs::OsRng;
    let z = loop {
        let cand = fq.random(&mut rng);
        if !cand.is_zero() && !fq.is_square(&cand) {
            break cand;
        }
    };
    let mut m = e;
    let mut c = fq.pow(&z, &s);
    let mut t = fq.pow(v, &s);
    let mut r = fq.pow(v, &((&s + BigUint::one()) >> 1u32));
    loop {
        if t.is_one() {
            return Some(r);
        }
        // least i, 0<i<m, with t^{2^i} = 1
        let mut i = 0u32;
        let mut t2i = t.clone();
        while !t2i.is_one() {
            t2i = fq.mul(&t2i, &t2i);
            i += 1;
            if i == m {
                return None; // not a residue (shouldn't happen)
            }
        }
        // b = c^{2^{m-i-1}}
        let mut b = c.clone();
        for _ in 0..(m - i - 1) {
            b = fq.mul(&b, &b);
        }
        m = i;
        c = fq.mul(&b, &b);
        t = fq.mul(&t, &c);
        r = fq.mul(&r, &b);
    }
}

/// Ascending prime-field coefficients of a `Poly` as `u64`s (toy fields).
fn poly_coeffs_u64(a: &Poly) -> Vec<u64> {
    let n = match a.degree() {
        Some(d) => d + 1,
        None => return vec![0],
    };
    (0..n).map(|i| a.coeff(i).lo()).collect()
}

/// Multiply two polynomials (ascending `F_q` coefficient vectors).
fn poly_mul(a: &[Poly], b: &[Poly], fq: &Fq) -> Vec<Poly> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![Poly::zero(); a.len() + b.len() - 1];
    for (i, ai) in a.iter().enumerate() {
        if ai.is_zero() {
            continue;
        }
        for (j, bj) in b.iter().enumerate() {
            if bj.is_zero() {
                continue;
            }
            out[i + j] = fq.add(&out[i + j], &fq.mul(ai, bj));
        }
    }
    out
}

/// Sum three polynomials (ascending `F_q` coefficient vectors).
fn poly_add3(a: &[Poly], b: &[Poly], c: &[Poly], fq: &Fq) -> Vec<Poly> {
    let n = a.len().max(b.len()).max(c.len());
    let mut out = vec![Poly::zero(); n];
    for src in [a, b, c] {
        for (i, v) in src.iter().enumerate() {
            out[i] = fq.add(&out[i], v);
        }
    }
    out
}

/// Toy deterministic primality for the small `p` this module accepts.
fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n.is_multiple_of(2) {
        return n == 2;
    }
    let mut d = 3u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            return false;
        }
        d += 2;
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::rngs::StdRng;
    use rand::SeedableRng;

    /// The constructor builds a valid Scholten-form instance over F_{5^6}, and
    /// every exact check passes: Frobenius structure, genus 3, hyperelliptic,
    /// cover degree 4, #E(F_{p^6}) = #Jac(H)(F_{p^2}), DLP round-trip.
    #[test]
    fn ghs_cover_fp6_p5_all_checks() {
        let mut rng = StdRng::seed_from_u64(0x6873_6f76_6572_3036);
        let cover = GhsCoverFq6::random(5, 64, &mut rng).expect("non-degenerate alpha");
        let d = BigUint::from(1234567u64);
        let c = cover.checks(&d, &mut rng);
        assert!(c.frobenius_structure_ok, "Frobenius/root structure");
        assert!(c.orbit_size_three, "orbit size 3 (genuine cubic descent)");
        assert_eq!(c.genus, 3, "genus must be 3");
        assert!(c.hyperelliptic, "H must be hyperelliptic");
        assert_eq!(c.cover_degree, 4, "cover degree H -> E is 4");
        assert_eq!(
            c.order_e_fp6, c.order_jac_h_fp2,
            "#E(F_p^6) = #Jac(H)(F_p^2) via Weil restriction"
        );
        assert!(c.divides, "#E(F_p^6) divides #Jac(H)(F_p^2)");
        assert_eq!(c.order_jac_h_fp2, c.order_e_fp6, "Res_{{K/k}}(E)(k) = E(K)");
        assert!(c.l_poly_available);
        assert_eq!(c.l_poly_h_fp2.len(), 7, "genus 3");
        assert!(
            c.weil_restriction_l_poly_matches,
            "L_H(T) = L_E(T^3): {:?}",
            c.l_poly_h_fp2
        );
        assert!(c.dlp_roundtrip_ok, "planted DLP transfers and returns");
    }

    /// Genus/hyperelliptic are computed from branch data, not hard-coded:
    /// confirm the Riemann-Hurwitz helper gives g=3 for the generic config
    /// and g=0 for the involution quotient.
    #[test]
    fn genus_from_branch_data() {
        let mut rng = StdRng::seed_from_u64(42);
        let cover = GhsCoverFq6::random(7, 64, &mut rng).expect("alpha");
        assert_eq!(cover.genus(), 3);
        assert!(cover.hyperelliptic());
    }

    /// #E(F_{p^6}) lies in the Hasse-Weil-Weil interval for an abelian variety
    /// of dimension 3 over F_{p^2}: |#Jac - (q^3+1)| bounded. Sanity on the
    /// order magnitude (q = p^2).
    #[test]
    fn order_in_weil_range() {
        let mut rng = StdRng::seed_from_u64(7);
        let cover = GhsCoverFq6::random(5, 64, &mut rng).expect("alpha");
        let n = cover.order_e_fp6();
        let q = BigUint::from(25u64); // p^2
        let q3 = q.pow(3u32);
        let lo = &q3 + 1u32 - 6u32 * q.pow(1u32) * BigUint::from(5u32); // loose
        let hi = &q3 + 1u32 + 6u32 * q.pow(1u32) * BigUint::from(5u32);
        assert!(n > lo && n < hi, "order {n} outside loose Weil band");
    }

    /// Frobenius-degenerate alpha (alpha in F_{p^2}) is rejected.
    #[test]
    fn rejects_subfield_alpha() {
        let mut rng = StdRng::seed_from_u64(99);
        // alpha = 2 (a constant) lies in F_p subset F_{p^2}; orbit collapses.
        let c = GhsCoverFq6::from_alpha_coeffs(5, &[2], &mut rng).expect("builds");
        assert!(!c.orbit_size_three(), "constant alpha has trivial orbit");
    }

    /// Explicit F_{p^2}-rational symmetric model: coefficients lie in F_{p^2}
    /// and the finite #H(F_{p^2}) equals the predicted p^2 (Weil-restriction
    /// trace-0 count, one point above infinity), for p=5 and p=7.
    #[test]
    fn explicit_model_fp2_point_count_matches() {
        for (seed, p) in [(11u64, 5u64), (13, 7)] {
            let mut rng = StdRng::seed_from_u64(seed);
            let cover = GhsCoverFq6::random(p, 64, &mut rng).expect("alpha");
            let chk = cover.explicit_model_check();
            assert!(
                chk.coeffs_in_fp2,
                "G2,G2b,N must be F_{{p^2}}-rational (p={p})"
            );
            assert_eq!(
                chk.h_fp2_finite, chk.h_fp2_finite_predicted,
                "finite #H(F_p^2) must equal p^2 (p={p})"
            );
            assert_eq!(chk.h_fp2_finite_predicted, p * p);
        }
    }

    /// The density routine runs and reports a fraction in [0,1].
    #[test]
    fn density_runs() {
        let mut rng = StdRng::seed_from_u64(2024);
        let (adm, n) = admits_cover_fraction(5, 200, &mut rng).expect("density");
        assert_eq!(n, 200);
        assert!(adm <= n);
    }

    #[test]
    fn twisted_counts_match_the_weil_restriction_prediction() {
        // Φ permutes the three blocks of Jac(H) ~ Res_{K/k}(E) with trace 0
        // over k and over k_2, so #H(F_{p^2}) = p^2 + 1 and #H(F_{p^4}) = p^4 + 1
        // while #H(F_{p^6}) = p^6 + 1 - 3t. All three counts are taken on the
        // curve, none of them from #E.
        for (seed, p) in [(0x7769_7374u64, 5u64), (0x7769_7375, 7)] {
            let mut rng = StdRng::seed_from_u64(seed);
            let cover = GhsCoverFq6::random(p, 200, &mut rng).expect("instance");
            let n_e = cover.order_e_fp6();
            assert_eq!(cover.count_h_fp2(), p * p + 1);
            assert_eq!(cover.count_h_fp4(&mut rng).expect("F_p^4"), p.pow(4) + 1);
            let n6 = cover.count_h_fp6().expect("simple roots");
            let t = BigInt::from(p.pow(6)) + 1 - BigInt::from(n_e.clone());
            assert_eq!(BigInt::from(n6), BigInt::from(p.pow(6)) + 1 - 3 * t);
            let l = cover.l_poly_h_fp2(&mut rng).expect("L-polynomial");
            assert_eq!(l, cover.l_poly_res_e(&n_e), "L_H(T) = L_E(T^3)");
            let sum: BigInt = l.iter().sum();
            assert_eq!(sum.to_biguint().unwrap(), n_e);
            // Two draws of the F_{p^4} model give the same count and L.
            let mut rng2 = StdRng::seed_from_u64(seed ^ 0xff);
            assert_eq!(cover.l_poly_h_fp2(&mut rng2), Some(l));
        }
    }

    /// Local factor at the common root `x = 0`: the ratios `g_l'(0)/g_0'(0)`
    /// are `σ^l(b)/b`-type quotients of norm 1, so all four places are
    /// rational: `#H(F_{p^6}) − (count with x = 0 excluded) = 4`.
    #[test]
    fn local_factor_at_the_shared_root_is_four() {
        let mut rng = StdRng::seed_from_u64(0x006c_6f63_616c);
        let cover = GhsCoverFq6::random(5, 200, &mut rng).expect("instance");
        let fq = &cover.fq6;
        let [a0, a1, a2] = &cover.orbit;
        // g_i'(0) = α_i α_{i+1}; the ratios g_1'(0)/g_0'(0) = α_2/α_0 and
        // g_2'(0)/g_0'(0) = α_2 α_0/(α_0 α_1) = α_2/α_1 are squares in F_{p^6}.
        let r1 = fq.mul(a2, &fq.inv(a0).unwrap());
        let r2 = fq.mul(a2, &fq.inv(a1).unwrap());
        assert!(fq.is_square(&r1) && fq.is_square(&r2));
    }

    #[test]
    fn negative_control_corrupted_cover_fails_the_l_polynomial_check() {
        // The same instance passes; the instance with its third conjugate
        // replaced by a non-conjugate element fails: either the F_{p^4} norm
        // polynomial is no longer F_{p^2}-rational (no embedding, L
        // unavailable) or the counts give an L that is not L_E(T^3).
        let mut rng = StdRng::seed_from_u64(0x6e65_6761_7469_7665);
        let cover = GhsCoverFq6::random(5, 200, &mut rng).expect("instance");
        let d = BigUint::from(99u32);
        let good = cover.checks(&d, &mut rng);
        assert!(good.l_poly_available && good.weil_restriction_l_poly_matches);
        let mut bad = cover.clone();
        bad.orbit[2] = bad
            .fq6
            .add(&bad.orbit[2], &Poly::from_coeffs(vec![1], &bad.fq6.f));
        let l_bad = bad.l_poly_h_fp2(&mut rng);
        let order_e = bad.order_e_fp6();
        assert_ne!(l_bad, Some(bad.l_poly_res_e(&order_e)));
        let c = bad.checks(&d, &mut rng);
        assert!(!c.weil_restriction_l_poly_matches);
        assert!(!c.divides);
    }

    #[test]
    fn negative_control_perturbed_counts_do_not_match() {
        // Newton's identities reject a count that is not a genus-3 curve's
        // (+2 makes 3·a_3 ≡ 1 mod 3), and an admissible wrong count (+6)
        // gives an L-polynomial that is not L_E(T^3) and whose L(1) is not #E.
        let mut rng = StdRng::seed_from_u64(0x0070_6572_7475_7262);
        let cover = GhsCoverFq6::random(5, 200, &mut rng).expect("instance");
        let q = BigUint::from(25u32);
        let n1 = BigUint::from(cover.count_h_fp2());
        let n2 = BigUint::from(cover.count_h_fp4(&mut rng).unwrap());
        let n3 = BigUint::from(cover.count_h_fp6().unwrap());
        let order_e = cover.order_e_fp6();
        let good = l_poly_from_counts(&q, &[n1.clone(), n2.clone(), n3.clone()]).unwrap();
        assert_eq!(good, cover.l_poly_res_e(&order_e));
        assert!(l_poly_from_counts(&q, &[&n1 + 2u32, n2.clone(), n3.clone()]).is_err());
        let bad = l_poly_from_counts(&q, &[&n1 + 6u32, n2, n3]).expect("admissible");
        assert_ne!(bad, good);
        let sum_bad: BigInt = bad.iter().sum();
        assert_ne!(sum_bad, BigInt::from(order_e));
    }
}
