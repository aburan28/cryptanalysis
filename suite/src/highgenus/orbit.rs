//! The order-14 automorphism fold for point decomposition on `y² = f(x)`
//! with `f(ζ₇ x) = f(x)` (for example `y² = x⁷ + a`, genus 3).
//!
//! Two commuting automorphisms fix the point at infinity: the hyperelliptic
//! involution `ι : (x, y) ↦ (x, −y)` (order 2) and `ρ : (x, y) ↦ (ζ₇ x, y)`
//! (order 7, `ζ₇ ∈ F_q` a primitive 7th root of unity). Their product
//! `σ = ι∘ρ : (x, y) ↦ (ζ₇ x, −y)` has order 14. On the Jacobian `J(F_q)` of
//! prime order `N` it acts as multiplication by a scalar `μ`: `ι` is `−1`, `ρ`
//! satisfies `Φ₇(ρ) = 0` (the differentials `xⁱ dx / y` are eigenvectors with
//! eigenvalues `ζ₇^{i+1} ≠ 1`), so `μ = −λ` is a primitive 14th root of unity
//! mod `N`, and `N ≡ 1 (mod 14)`. For a degree-1 place `P = (a, b)`,
//!
//! ```text
//!     class(σ^k P) = μ^k · class(P)        (mod N),
//!     σ^k (a, b)   = (ζ₇^k a, (−1)^k b).
//! ```
//!
//! A place has a trivial stabiliser (an orbit of exactly 14 places). A place
//! fixed by some `σ^j`, `0 < j < 14`, would have `(μ^j − 1)·class(P) = 0`
//! with `μ^j ≠ 1`, so `class(P) = 0` and `P` would be the point at infinity:
//! no such affine place exists on a curve whose Jacobian has prime order. The
//! code still checks it and refuses a relation that would need one.
//!
//! Folding replaces every place by its orbit representative and multiplies the
//! coefficient by `μ^k mod N`, so each relation row lives in about `|FB|/14`
//! columns. The recovered logarithm is still verified by a scalar
//! multiplication in the group, so an invalid fold cannot pass as a result.
//! This is the idea of Faugère–Gaudry–Huot–Renault (symmetries in the index
//! calculus) and Tsakou–Ionica (endomorphisms shrink the factor base) applied
//! to this family; it is not claimed as new. `[pcc:unverified]`.

use num_bigint::BigUint;
use num_traits::ToPrimitive;
use serde_json::{json, Value};

use super::cantor::{Divisor, HyperellipticCurve};
use super::fp::{is_prime_u64, Fe, Fp};
use super::ic::PlaceKey;
use super::poly::Poly;
use super::JacobianGroup;

/// Order of the `x`-scaling `ρ` (a prime).
pub const X_ORDER: usize = 7;
/// Order of `σ = ι∘ρ`.
pub const FOLD_ORDER: usize = 14;
/// Moduli below this keep every product and sum of residues inside `i64`.
const MAX_N: u64 = 1 << 60;

fn mulmod(a: u64, b: u64, n: u64) -> u64 {
    ((a as u128 * b as u128) % n as u128) as u64
}

fn powmod(mut a: u64, mut e: u64, n: u64) -> u64 {
    let mut r = 1u64 % n;
    a %= n;
    while e > 0 {
        if e & 1 == 1 {
            r = mulmod(r, a, n);
        }
        a = mulmod(a, a, n);
        e >>= 1;
    }
    r
}

/// The order-14 fold of one instance: `ζ₇` and its powers, `μ` and its powers.
#[derive(Clone, Debug)]
pub struct OrbitFold {
    /// The prime group order `N` (below `2^60`).
    pub n: u64,
    /// The primitive 7th root of unity `ζ₇ ∈ F_q` that defines `σ`.
    pub zeta: Fe,
    zeta_pows: [Fe; X_ORDER],
    /// `σ(D) = [μ]D` on the group.
    pub mu: u64,
    mu_pows: [u64; FOLD_ORDER],
}

impl OrbitFold {
    /// Find `ζ₇` and `μ` for `curve`, the prime group order `n` and a
    /// non-trivial `d1` of that order, or say why the fold does not apply.
    /// Costs at most six scalar multiplications (counted with the other
    /// factor-base phase work).
    pub fn detect(curve: &HyperellipticCurve, n: &BigUint, d1: &Divisor) -> Result<Self, String> {
        let f = &curve.field;
        if !curve.h.is_zero() {
            return Err("the curve has h ≠ 0 (an Artin–Schreier model); the fold needs y² = f(x)".into());
        }
        if !f.is_prime_field() || f.char_two() {
            return Err("the fold needs a prime field of odd characteristic".into());
        }
        let q = f
            .q_u64()
            .ok_or("the field is too large for the order-14 fold (q must fit in 64 bits)")?;
        if (q - 1) % X_ORDER as u64 != 0 {
            return Err(format!("q = {q} is not 1 mod {X_ORDER}, so F_q has no primitive 7th root of unity"));
        }
        let n64 = n
            .to_u64()
            .filter(|&v| v < MAX_N && is_prime_u64(v))
            .ok_or("the group order N must be a prime below 2^60")?;
        if (n64 - 1) % FOLD_ORDER as u64 != 0 {
            return Err(format!("N = {n64} is not 1 mod {FOLD_ORDER}, so there is no primitive 14th root of unity mod N"));
        }
        if curve.is_identity(d1) {
            return Err("D1 is the identity".into());
        }
        // A primitive 7th root of unity ζ in F_q.
        let e = (q - 1) / X_ORDER as u64;
        let mut zeta = Fe::ONE;
        for a in 2u64..q {
            let z = f.pow(Fe::from_u64(a), e);
            if !z.is_one() {
                zeta = z;
                break;
            }
        }
        if zeta.is_one() {
            return Err("no primitive 7th root of unity found in F_q".into());
        }
        let mut zeta_pows = [Fe::ONE; X_ORDER];
        for i in 1..X_ORDER {
            zeta_pows[i] = f.mul(zeta_pows[i - 1], zeta);
        }
        // f(ζ x) = f(x): every non-zero coefficient sits at an exponent divisible by 7.
        for (j, c) in curve.f.c.iter().enumerate() {
            if !c.is_zero() && j % X_ORDER != 0 {
                return Err(format!("f has a non-zero coefficient at x^{j}, so f(ζ₇x) ≠ f(x)"));
            }
        }
        // A primitive 14th root of unity ω mod N, and the six primitive ones ω^k, k ∈ {1,3,5,9,11,13}.
        let cof = (n64 - 1) / FOLD_ORDER as u64;
        let mut omega = 0u64;
        for g in 2u64..1000 {
            let w = powmod(g, cof, n64);
            if powmod(w, 2, n64) != 1 && powmod(w, X_ORDER as u64, n64) != 1 {
                omega = w;
                break;
            }
        }
        if omega == 0 {
            return Err("no primitive 14th root of unity found mod N".into());
        }
        let mut this = OrbitFold {
            n: n64,
            zeta,
            zeta_pows,
            mu: 1,
            mu_pows: [1; FOLD_ORDER],
        };
        let target = this.sigma(f, d1);
        let mut found = None;
        for k in [1u64, 3, 5, 9, 11, 13] {
            let mu = powmod(omega, k, n64);
            if curve.scalar_mul(&BigUint::from(mu), d1) == target {
                found = Some(mu);
                break;
            }
        }
        let mu = found.ok_or(
            "σ(D1) is not a primitive 14th-root-of-unity multiple of D1 (σ does not act as a scalar here)",
        )?;
        this.mu = mu;
        for k in 1..FOLD_ORDER {
            this.mu_pows[k] = mulmod(this.mu_pows[k - 1], mu, n64);
        }
        Ok(this)
    }

    /// `μ^k mod N`.
    pub fn weight(&self, k: usize) -> u64 {
        self.mu_pows[k % FOLD_ORDER]
    }

    /// `σ(D)` for a reduced Mumford divisor `(u, v)`:
    /// `u'(x) = ζ^{deg u} u(ζ⁻¹x)`, `v'(x) = −v(ζ⁻¹x)`.
    pub fn sigma(&self, f: &Fp, e: &Divisor) -> Divisor {
        let d = e.u.degree().unwrap_or(0);
        let uc: Vec<Fe> = (0..=d)
            .map(|j| f.mul(e.u.coeff(j), self.zeta_pows[(d % X_ORDER + X_ORDER - j % X_ORDER) % X_ORDER]))
            .collect();
        let vd = e.v.degree();
        let vc: Vec<Fe> = match vd {
            None => Vec::new(),
            Some(vd) => (0..=vd)
                .map(|j| f.neg(f.mul(e.v.coeff(j), self.zeta_pows[(X_ORDER - j % X_ORDER) % X_ORDER])))
                .collect(),
        };
        Divisor {
            u: Poly::from_fe(uc, f),
            v: Poly::from_fe(vc, f),
        }
    }

    /// The 14 images `σ^i(P)` of a degree-1 place as `(−x₀', y₀')` pairs,
    /// where `x₀' = ζ^i x₀` (so the first entry is the constant coefficient of
    /// the new prime `x − x₀'`), `y₀' = (−1)^i y₀`.
    fn images(&self, f: &Fp, key: &PlaceKey) -> Option<[(Fe, Fe); FOLD_ORDER]> {
        if key.pi.c.len() != 2 || !key.pi.c[1].is_one() || key.r.c.len() > 1 {
            return None;
        }
        let c0 = key.pi.c[0];
        let b = key.r.c.first().copied().unwrap_or(Fe::ZERO);
        let nb = f.neg(b);
        let mut out = [(Fe::ZERO, Fe::ZERO); FOLD_ORDER];
        for i in 0..X_ORDER {
            let ci = if i == 0 { c0 } else { f.mul(self.zeta_pows[i], c0) };
            out[i] = (ci, if i % 2 == 0 { b } else { nb });
            // σ^{i+7} = ι∘σ^i flips the sign of y: (i+7) has the other parity.
            out[i + X_ORDER] = (ci, if (i + X_ORDER) % 2 == 0 { b } else { nb });
        }
        Some(out)
    }

    /// Canonical representative of the orbit of a degree-1 place and the
    /// exponent `k` with `P = σ^k(rep)`, so `class(P) = μ^k · class(rep)`.
    /// `None` for a place of another degree or one with a non-trivial stabiliser.
    pub fn canonical(&self, f: &Fp, key: &PlaceKey) -> Option<(PlaceKey, usize)> {
        let imgs = self.images(f, key)?;
        let mut best = 0usize;
        for i in 1..FOLD_ORDER {
            if imgs[i] < imgs[best] {
                best = i;
            }
        }
        if (0..FOLD_ORDER).any(|i| i != best && imgs[i] == imgs[best]) {
            return None;
        }
        let (c0, b) = imgs[best];
        let rep = PlaceKey {
            pi: Poly { c: vec![c0, Fe::ONE] },
            r: if b.is_zero() { Poly::zero() } else { Poly { c: vec![b] } },
        };
        Some((rep, (FOLD_ORDER - best) % FOLD_ORDER))
    }

    /// Report fragment: the data that define this fold.
    pub fn describe(&self) -> Value {
        json!({
            "order": FOLD_ORDER,
            "x_order": X_ORDER,
            "zeta": self.zeta.to_string(),
            "mu": self.mu,
            "n": self.n,
        })
    }
}

#[cfg(test)]
pub(crate) mod testkit {
    use super::*;
    use crate::highgenus::jacobi::{is_probable_prime_big, jacobian_order, JacobiSumCurve};
    use rand::rngs::StdRng;
    use rand::{RngCore, SeedableRng};

    /// A toy `y² = x⁷ + a` over a prime `p ≡ 1 (mod 14)` whose Jacobian has
    /// prime order `N ≥ 20 p` (so every degree-1 place has a non-trivial class
    /// of order `N`), with `D₁` of order `N` and `D₂ = k·D₁`.
    pub(crate) fn toy_orbit_instance(
        min_p: u64,
        seed: u64,
    ) -> (HyperellipticCurve, BigUint, Divisor, Divisor, BigUint, u64) {
        let mut p = min_p.max(29);
        loop {
            p += 1;
            if !is_prime_u64(p) || (p - 1) % 14 != 0 {
                continue;
            }
            for a in 1..p {
                let spec = JacobiSumCurve::PowerSum { m: 2, n: 7, a };
                let Ok(order) = jacobian_order(&spec, p) else { continue };
                if !is_probable_prime_big(&order) || order < BigUint::from(20 * p) {
                    continue;
                }
                let k = Fp::new(p).unwrap();
                let c = HyperellipticCurve::new(k, Poly::from_coeffs(spec.rhs_poly(p), &k)).unwrap();
                let mut rng = StdRng::seed_from_u64(seed ^ p);
                let d1 = loop {
                    let d = c.random_element(3, &mut rng);
                    if !c.is_identity(&d) {
                        break d;
                    }
                };
                let kk = BigUint::from(rng.next_u64() % 1_000_003 + 2) % &order;
                let d2 = c.scalar_mul(&kk, &d1);
                return (c, order, d1, d2, kk, p);
            }
        }
    }

}

#[cfg(test)]
mod tests {
    use super::testkit::toy_orbit_instance;
    use super::*;
    use crate::highgenus::fp::Fp;
    use crate::highgenus::ic::{build_factor_base, IndexCalculusCurve};
    use rand::rngs::StdRng;
    use rand::SeedableRng;

    #[test]
    fn sigma_is_a_group_automorphism_of_order_14_acting_as_mu() {
        let (c, n, d1, _d2, _kk, _p) = toy_orbit_instance(29, 0x14);
        let of = OrbitFold::detect(&c, &n, &d1).expect("the fold applies to y² = x⁷ + a");
        let f = c.field();
        assert_eq!(of.weight(14), 1);
        // μ has order exactly 14 mod N.
        assert_eq!(powmod(of.mu, 14, of.n), 1);
        assert_ne!(powmod(of.mu, 2, of.n), 1);
        assert_ne!(powmod(of.mu, 7, of.n), 1);
        assert_eq!(powmod(of.mu, 7, of.n), of.n - 1, "σ⁷ = ι acts as −1");
        let mut rng = StdRng::seed_from_u64(77);
        for _ in 0..12 {
            let a = c.random_element(3, &mut rng);
            let b = c.random_element(3, &mut rng);
            // σ is additive.
            assert_eq!(of.sigma(f, &c.add(&a, &b)), c.add(&of.sigma(f, &a), &of.sigma(f, &b)));
            // σ⁷ = −1 and σ¹⁴ = 1.
            let mut s = a.clone();
            for _ in 0..7 {
                s = of.sigma(f, &s);
            }
            assert_eq!(s, c.neg(&a), "σ^7 = ι");
            for _ in 0..7 {
                s = of.sigma(f, &s);
            }
            assert_eq!(s, a, "σ^14 = id");
            // σ acts as the scalar μ on the whole group.
            assert_eq!(of.sigma(f, &a), c.scalar_mul(&BigUint::from(of.mu), &a));
        }
    }

    #[test]
    fn orbits_of_degree_one_places_have_14_members_and_class_mu_k() {
        let (c, n, d1, _d2, _kk, _p) = toy_orbit_instance(29, 0x15);
        let of = OrbitFold::detect(&c, &n, &d1).unwrap();
        let f = c.field();
        let mut rng = StdRng::seed_from_u64(5);
        let fb = build_factor_base(&c, 1, &mut rng).unwrap();
        let mut reps = std::collections::HashSet::new();
        for pl in &fb.places {
            let (rep, k) = of.canonical(f, &pl.key).expect("no stabiliser places");
            let rp = &fb.places[fb.index[&rep]];
            assert_eq!(
                pl.elem,
                c.scalar_mul(&BigUint::from(of.weight(k)), &rp.elem),
                "class(P) = μ^k · class(rep)"
            );
            // The representative is its own canonical form with k = 0.
            assert_eq!(of.canonical(f, &rep).unwrap(), (rep.clone(), 0));
            reps.insert(rep);
        }
        assert_eq!(reps.len() * FOLD_ORDER, fb.len(), "every orbit has exactly 14 places");
    }

    #[test]
    fn detect_refuses_curves_without_the_automorphism() {
        // y² = x⁷ + x + 1 over F_29 has no x ↦ ζx symmetry.
        let k = Fp::new(29).unwrap();
        let mut f = vec![0u64; 8];
        f[7] = 1;
        f[1] = 1;
        f[0] = 1;
        let c = HyperellipticCurve::new(k, Poly::from_coeffs(f, &k)).unwrap();
        let d1 = c.random_element(3, &mut StdRng::seed_from_u64(1));
        let err = OrbitFold::detect(&c, &BigUint::from(113u32), &d1).unwrap_err();
        assert!(!err.is_empty());
    }
}
