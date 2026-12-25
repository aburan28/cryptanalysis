//! Hess's variation of the x-function for the Frobenius fibre product.
//!
//! The descent genus depends on the branch configuration of `(F, σ)`, and
//! every degree-2 function on `E` is a Möbius transform `x' = μ(x)` of the
//! Weierstrass `x`. With `θ = μ^{-1}` the base model becomes the quartic
//! `G(x') = den(θ)⁴ · F(θ(x'))`, whose conjugates `G_i = σ^i(G)` have branch
//! sets `σ^i(θ)^{-1}(σ^i B_E)`, `B_E = {roots of F} ∪ {∞}`. A coincidence
//! between the branch sets of `G₀` and `G₁` is `ν(b) = σ(b')` for
//! `ν = σ(θ) ∘ θ^{-1} ∈ PGL₂(K)` and `b, b' ∈ B_E`. So the search runs over
//! `ν` prescribed on up to three `K`-rational branch points (a 1-parameter
//! scan when only two are rational), keeps the `ν` that satisfy the cocycle
//! condition `σ^{n−1}(ν) ⋯ σ(ν) ν = 1`, solves `σ(θ) = ν θ` by Lang's
//! theorem (`θ = Σ_i P_i σ^i(A)`, `P₀ = 1`, `P_{i+1} = ν^{-1} σ(P_i)`), and
//! prices every resulting base model with the Kummer genus oracle.

use std::collections::HashSet;

use serde::Serialize;

use crate::highgenus::fp::{Fe, Fp};
use crate::highgenus::poly::Poly;
use crate::highgenus::HgError;

/// A point of `P¹(K)`: `None` is `∞`.
pub type P1 = Option<Fe>;

/// A `2×2` matrix over `K` acting on `P¹` as `z ↦ (a z + b)/(c z + d)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Mobius {
    pub a: Fe,
    pub b: Fe,
    pub c: Fe,
    pub d: Fe,
}

impl Mobius {
    pub fn identity() -> Self {
        Self {
            a: Fe::ONE,
            b: Fe::ZERO,
            c: Fe::ZERO,
            d: Fe::ONE,
        }
    }

    pub fn det(&self, f: &Fp) -> Fe {
        f.sub(f.mul(self.a, self.d), f.mul(self.b, self.c))
    }

    pub fn compose(&self, o: &Self, f: &Fp) -> Self {
        Self {
            a: f.add(f.mul(self.a, o.a), f.mul(self.b, o.c)),
            b: f.add(f.mul(self.a, o.b), f.mul(self.b, o.d)),
            c: f.add(f.mul(self.c, o.a), f.mul(self.d, o.c)),
            d: f.add(f.mul(self.c, o.b), f.mul(self.d, o.d)),
        }
    }

    /// Adjugate: the inverse in `PGL₂`.
    pub fn adjugate(&self, f: &Fp) -> Self {
        Self {
            a: self.d,
            b: f.neg(self.b),
            c: f.neg(self.c),
            d: self.a,
        }
    }

    pub fn scale(&self, s: Fe, f: &Fp) -> Self {
        Self {
            a: f.mul(self.a, s),
            b: f.mul(self.b, s),
            c: f.mul(self.c, s),
            d: f.mul(self.d, s),
        }
    }

    pub fn frobenius(&self, f: &Fp, q: u64) -> Self {
        Self {
            a: f.pow(self.a, q),
            b: f.pow(self.b, q),
            c: f.pow(self.c, q),
            d: f.pow(self.d, q),
        }
    }

    pub fn apply(&self, z: P1, f: &Fp) -> P1 {
        match z {
            None => {
                if self.c.is_zero() {
                    None
                } else {
                    f.div(self.a, self.c)
                }
            }
            Some(z) => {
                let num = f.add(f.mul(self.a, z), self.b);
                let den = f.add(f.mul(self.c, z), self.d);
                if den.is_zero() {
                    None
                } else {
                    f.div(num, den)
                }
            }
        }
    }

    /// Representative with the first nonzero entry equal to `1`.
    pub fn normalized(&self, f: &Fp) -> Self {
        for e in [self.a, self.b, self.c, self.d] {
            if !e.is_zero() {
                let inv = f.inv(e).expect("nonzero");
                return self.scale(inv, f);
            }
        }
        *self
    }

    pub fn is_scalar(&self) -> bool {
        self.b.is_zero() && self.c.is_zero() && self.a == self.d && !self.a.is_zero()
    }

    pub fn hex(&self, _f: &Fp) -> [String; 4] {
        let h = |e: Fe| format!("0x{:x}", e.to_biguint());
        [h(self.a), h(self.b), h(self.c), h(self.d)]
    }
}

/// The Möbius map sending `(z₁, z₂, z₃) ↦ (0, 1, ∞)` (distinct points).
fn to_standard_triple(z: [P1; 3], f: &Fp) -> Mobius {
    match z {
        [None, Some(z2), Some(z3)] => Mobius {
            a: Fe::ZERO,
            b: f.sub(z2, z3),
            c: Fe::ONE,
            d: f.neg(z3),
        },
        [Some(z1), None, Some(z3)] => Mobius {
            a: Fe::ONE,
            b: f.neg(z1),
            c: Fe::ONE,
            d: f.neg(z3),
        },
        [Some(z1), Some(z2), None] => Mobius {
            a: Fe::ONE,
            b: f.neg(z1),
            c: Fe::ZERO,
            d: f.sub(z2, z1),
        },
        [Some(z1), Some(z2), Some(z3)] => {
            let p = f.sub(z2, z3);
            let r = f.sub(z2, z1);
            Mobius {
                a: p,
                b: f.neg(f.mul(z1, p)),
                c: r,
                d: f.neg(f.mul(z3, r)),
            }
        }
        _ => Mobius::identity(),
    }
}

/// The Möbius map sending `(z₁, z₂) ↦ (0, ∞)`.
fn to_standard_pair(z: [P1; 2], f: &Fp) -> Mobius {
    match z {
        [None, Some(z2)] => Mobius {
            a: Fe::ZERO,
            b: Fe::ONE,
            c: Fe::ONE,
            d: f.neg(z2),
        },
        [Some(z1), None] => Mobius {
            a: Fe::ONE,
            b: f.neg(z1),
            c: Fe::ZERO,
            d: Fe::ONE,
        },
        [Some(z1), Some(z2)] => Mobius {
            a: Fe::ONE,
            b: f.neg(z1),
            c: Fe::ONE,
            d: f.neg(z2),
        },
        _ => Mobius::identity(),
    }
}

/// `den(θ)⁴ · F(θ(x'))` for a cubic `F`: the quartic (or cubic) base model
/// of `E` for the x-function `x' = θ^{-1}(x)`.
pub fn transformed_model(cubic: &Poly, theta: &Mobius, f: &Fp) -> Poly {
    let num = Poly::from_fe(vec![theta.b, theta.a], f); // a x' + b
    let den = Poly::from_fe(vec![theta.d, theta.c], f); // c x' + d
    let mut acc = Poly::zero();
    for k in 0..=3 {
        let ck = cubic.coeff(k);
        if ck.is_zero() {
            continue;
        }
        let mut term = Poly::from_fe(vec![ck], f);
        for _ in 0..k {
            term = term.mul(&num, f);
        }
        for _ in 0..(4 - k) {
            term = term.mul(&den, f);
        }
        acc = acc.add(&term, f);
    }
    acc
}

/// `σ^{n−1}(ν) ⋯ σ(ν) ν`, the cocycle product.
fn cocycle_product(nu: &Mobius, f: &Fp, q: u64, n: u32) -> Mobius {
    let mut prod = *nu;
    let mut cur = *nu;
    for _ in 1..n {
        cur = cur.frobenius(f, q);
        prod = cur.compose(&prod, f);
    }
    prod
}

/// Rescale `ν` so that the cocycle product is exactly the identity:
/// find `c ∈ K` with `N_{K/F_q}(c) · λ = 1` (`λ ∈ F_q^*`). When
/// `gcd(n, q−1) = 1` take `c ∈ F_q` with `c^n = λ^{-1}` directly; otherwise
/// a pseudo-random walk over `K^*` hits a preimage with probability
/// `1/(q−1)` per trial, and `None` after the cap means the candidate is
/// dropped (counted by the caller).
fn make_exact_cocycle(nu: &Mobius, lambda: Fe, f: &Fp, q: u64, n: u32) -> Option<Mobius> {
    if lambda == Fe::ONE {
        return Some(*nu);
    }
    let lambda_inv = f.inv(lambda)?;
    let qn = f.q_u64()?;
    let norm_exp = (qn - 1) / (q - 1);
    let n64 = u64::from(n);
    if gcd_u64(n64, q - 1) == 1 {
        // c = λ^{-1/n} in F_q: exponent n^{-1} mod (q − 1).
        let e = mod_inverse(n64, q - 1)?;
        let c = f.pow(lambda_inv, e);
        if f.pow(c, norm_exp) == lambda_inv {
            return Some(nu.scale(c, f));
        }
    }
    let mut state: u64 = 0x9e37_79b9_7f4a_7c15;
    let cap = (1u64 << 18).min(qn.saturating_mul(4));
    for _ in 0..cap {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        let i = 1 + state % (qn - 1);
        let c = f.element(i);
        if f.pow(c, norm_exp) == lambda_inv {
            return Some(nu.scale(c, f));
        }
    }
    None
}

fn gcd_u64(a: u64, b: u64) -> u64 {
    if b == 0 {
        a
    } else {
        gcd_u64(b, a % b)
    }
}

/// `a^{-1} mod m` by the extended Euclidean algorithm.
fn mod_inverse(a: u64, m: u64) -> Option<u64> {
    let (mut old_r, mut r) = (i128::from(a), i128::from(m));
    let (mut old_s, mut s) = (1i128, 0i128);
    while r != 0 {
        let qt = old_r / r;
        (old_r, r) = (r, old_r - qt * r);
        (old_s, s) = (s, old_s - qt * s);
    }
    if old_r != 1 {
        return None;
    }
    Some(old_s.rem_euclid(i128::from(m)) as u64)
}

/// Lang's theorem: `θ` with `σ(θ) = ν θ` for an exact cocycle `ν`.
fn lang_solution(nu: &Mobius, f: &Fp, q: u64, n: u32) -> Option<Mobius> {
    let nu_inv = nu.adjugate(f).scale(f.inv(nu.det(f))?, f);
    // P_0 = 1, P_{i+1} = ν^{-1} σ(P_i).
    let mut ps = vec![Mobius::identity()];
    for i in 0..(n as usize - 1) {
        let next = nu_inv.compose(&ps[i].frobenius(f, q), f);
        ps.push(next);
    }
    let qn = f.q_u64()?;
    // Deterministic pseudo-random trial matrices A over all of K (entries
    // with index below p would lie in F_p ⊂ F_q and be Frobenius-fixed, which
    // collapses θ to (Σ P_i) A, singular for e.g. involutions at n = 2).
    let mut state: u64 = 0x2545_f491_4f6c_dd1d;
    let mut draw = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        f.element(state % qn)
    };
    for _ in 0..256 {
        let a = Mobius {
            a: draw(),
            b: draw(),
            c: draw(),
            d: draw(),
        };
        let mut theta = Mobius {
            a: Fe::ZERO,
            b: Fe::ZERO,
            c: Fe::ZERO,
            d: Fe::ZERO,
        };
        let mut a_i = a;
        for p_i in &ps {
            let term = p_i.compose(&a_i, f);
            theta.a = f.add(theta.a, term.a);
            theta.b = f.add(theta.b, term.b);
            theta.c = f.add(theta.c, term.c);
            theta.d = f.add(theta.d, term.d);
            a_i = a_i.frobenius(f, q);
        }
        if !theta.det(f).is_zero() {
            // Check σ(θ) = ν θ.
            let lhs = theta.frobenius(f, q);
            let rhs = nu.compose(&theta, f);
            if lhs == rhs {
                return Some(theta);
            }
        }
    }
    None
}

/// One candidate x-function and the genus oracle's verdict on it.
#[derive(Clone, Debug, Serialize)]
pub struct MobiusRow {
    /// `θ` with `x = θ(x')`, entries `[a, b, c, d]` in hex.
    pub theta: [String; 4],
    /// The cocycle `ν = σ(θ) θ^{-1}`.
    pub cocycle: [String; 4],
    /// Which branch points were identified: `(b, b')` with `ν(b) = σ(b')`.
    pub identifications: Vec<(String, String)>,
    pub base_model: Vec<String>,
    pub base_degree: usize,
    pub magic_number: u32,
    pub branch_points: u32,
    pub genus: u32,
}

/// Candidate cocycles from the `K`-rational branch points of `E`.
/// Returns `(ν, identifications)` pairs, deduplicated in `PGL₂(K)`.
pub fn candidate_cocycles(
    cubic: &Poly,
    f: &Fp,
    q: u64,
    n: u32,
    max_candidates: usize,
) -> (Vec<(Mobius, Vec<(P1, P1)>)>, &'static str) {
    let mut points: Vec<P1> = vec![None];
    for r in cubic.roots(f) {
        points.push(Some(r));
    }
    let sigma = |z: P1| z.map(|v| f.pow(v, q));
    let mut seen: HashSet<Mobius> = HashSet::new();
    let mut out = Vec::new();
    // `max_candidates` bounds the distinct cocycles kept, not the maps tried:
    // singular maps, repeats and non-cocycles are discarded here.
    let mut push = |nu: Mobius, ids: Vec<(P1, P1)>, out: &mut Vec<_>| {
        if nu.det(f).is_zero() {
            return;
        }
        let key = nu.normalized(f);
        if !seen.insert(key) {
            return;
        }
        if cocycle_product(&key, f, q, n).is_scalar() {
            out.push((key, ids));
        }
    };
    push(Mobius::identity(), Vec::new(), &mut out);
    let note = match points.len() {
        1 => "F has no K-rational root: only the identity x-function is tried",
        2 => "one K-rational branch point besides infinity: 1-parameter cocycle scan",
        _ => "three or more K-rational branch points: cocycles fixed by three identifications",
    };
    let m = points.len();
    if m >= 3 {
        for i1 in 0..m {
            for i2 in 0..m {
                for i3 in 0..m {
                    if i1 == i2 || i1 == i3 || i2 == i3 {
                        continue;
                    }
                    for j1 in 0..m {
                        for j2 in 0..m {
                            for j3 in 0..m {
                                if j1 == j2 || j1 == j3 || j2 == j3 {
                                    continue;
                                }
                                if out.len() >= max_candidates {
                                    return (out, note);
                                }
                                let src = [points[i1], points[i2], points[i3]];
                                let dst = [sigma(points[j1]), sigma(points[j2]), sigma(points[j3])];
                                let t1 = to_standard_triple(src, f);
                                let t2 = to_standard_triple(dst, f);
                                let nu = t2.adjugate(f).compose(&t1, f);
                                let ids = vec![
                                    (points[i1], points[j1]),
                                    (points[i2], points[j2]),
                                    (points[i3], points[j3]),
                                ];
                                push(nu, ids, &mut out);
                            }
                        }
                    }
                }
            }
        }
    } else if m == 2 {
        // Two pairings (∞ ↦ σ∞ or ∞ ↦ σr; swapping the source as well gives
        // the same family with the dilation inverted), interleaved over the
        // dilation parameter so a small budget still sees both.
        let qn = f.q_u64().unwrap_or(0);
        let src = [points[0], points[1]];
        let t1 = to_standard_pair(src, f);
        let pairings: Vec<(usize, Mobius)> = (0..2)
            .map(|j1| {
                let dst = [sigma(points[j1]), sigma(points[1 - j1])];
                (j1, to_standard_pair(dst, f))
            })
            .collect();
        'scan: for l in 1..qn {
            for (j1, t2) in &pairings {
                if out.len() >= max_candidates {
                    break 'scan;
                }
                let dil = Mobius {
                    a: f.element(l),
                    b: Fe::ZERO,
                    c: Fe::ZERO,
                    d: Fe::ONE,
                };
                let nu = t2.adjugate(f).compose(&dil.compose(&t1, f), f);
                push(
                    nu,
                    vec![(points[0], points[*j1]), (points[1], points[1 - *j1])],
                    &mut out,
                );
            }
        }
    }
    (out, note)
}

/// What became of one cocycle candidate.
#[derive(Clone, Debug)]
pub enum CocycleOutcome {
    /// `σ^{n−1}(ν)⋯ν` is not scalar: not a cocycle.
    NotCocycle,
    /// The norm equation for the exact rescaling was not solved within the
    /// trial cap (large `q` with `gcd(n, q−1) > 1`); the candidate is dropped.
    NormUnsolved,
    /// Lang's equation was not solved or the base model is degenerate.
    Degenerate,
    /// `(θ, G)` with `G = den(θ)⁴ F(θ(x'))` squarefree of degree 3 or 4.
    Model(Mobius, Poly),
}

/// For a cocycle candidate, the base model it induces: checks the cocycle
/// condition, rescales, solves for `θ`, and builds `G`.
pub fn base_model_for_cocycle(
    cubic: &Poly,
    nu: &Mobius,
    f: &Fp,
    q: u64,
    n: u32,
) -> Result<CocycleOutcome, HgError> {
    let prod = cocycle_product(nu, f, q, n);
    if !prod.is_scalar() {
        return Ok(CocycleOutcome::NotCocycle);
    }
    let Some(exact) = make_exact_cocycle(nu, prod.a, f, q, n) else {
        return Ok(CocycleOutcome::NormUnsolved);
    };
    let Some(theta) = lang_solution(&exact, f, q, n) else {
        return Ok(CocycleOutcome::Degenerate);
    };
    let g = transformed_model(cubic, &theta, f);
    match g.degree() {
        Some(3) | Some(4) if g.is_squarefree(f) => Ok(CocycleOutcome::Model(theta, g)),
        _ => Ok(CocycleOutcome::Degenerate),
    }
}

pub fn p1_hex(z: P1, _f: &Fp) -> String {
    match z {
        None => "inf".into(),
        Some(v) => format!("0x{:x}", v.to_biguint()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use num_bigint::BigUint;

    #[test]
    fn standard_triple_maps_points() {
        let f = Fp::new(13).unwrap();
        let z = [Some(f.element(2)), Some(f.element(5)), Some(f.element(9))];
        let t = to_standard_triple(z, &f);
        assert_eq!(t.apply(z[0], &f), Some(Fe::ZERO));
        assert_eq!(t.apply(z[1], &f), Some(Fe::ONE));
        assert_eq!(t.apply(z[2], &f), None);
        let z = [None, Some(f.element(5)), Some(f.element(9))];
        let t = to_standard_triple(z, &f);
        assert_eq!(t.apply(None, &f), Some(Fe::ZERO));
        assert_eq!(t.apply(z[1], &f), Some(Fe::ONE));
        assert_eq!(t.apply(z[2], &f), None);
    }

    #[test]
    fn lang_solves_a_translation_cocycle() {
        // ν = translation by σ(s) − s is the cocycle of θ = translation by s.
        let f = Fp::new_ext(&BigUint::from(7u64), 3).unwrap();
        let q = 7;
        let s = f.element(10);
        let nu = Mobius {
            a: Fe::ONE,
            b: f.sub(f.pow(s, q), s),
            c: Fe::ZERO,
            d: Fe::ONE,
        };
        let prod = cocycle_product(&nu, &f, q, 3);
        assert!(prod.is_scalar());
        let exact = make_exact_cocycle(&nu, prod.a, &f, q, 3).unwrap();
        let theta = lang_solution(&exact, &f, q, 3).unwrap();
        assert_eq!(theta.frobenius(&f, q), exact.compose(&theta, &f));
    }

    #[test]
    fn norm_equation_solved_directly_when_n_is_prime_to_q_minus_one() {
        // F_{7^3} over F_7: gcd(3, 6) = 3, so the walk is used; F_{5^3}:
        // gcd(3, 4) = 1, the direct n-th root. Both must give an exact cocycle.
        for (p, q) in [(7u64, 7u64), (5, 5)] {
            let f = Fp::new_ext(&BigUint::from(p), 3).unwrap();
            let lambda = f.element(p - 1); // an element of F_q^* ⊂ K
            let nu = Mobius::identity().scale(f.element(2), &f);
            let scaled = make_exact_cocycle(&nu, lambda, &f, q, 3).unwrap();
            let c = f.div(scaled.a, nu.a).unwrap();
            let norm_exp = (p.pow(3) - 1) / (q - 1);
            assert_eq!(f.mul(f.pow(c, norm_exp), lambda), Fe::ONE);
        }
        assert_eq!(mod_inverse(3, 4), Some(3));
        assert_eq!(mod_inverse(3, 6), None);
    }

    #[test]
    fn lang_solves_an_involution_cocycle_over_a_large_prime() {
        // ν = (0 1; 1 0) over F_{p²}, p > 2000: Σ P_i = 1 + ν^{-1} is singular,
        // so a Frobenius-fixed trial matrix can never work. ν is a cocycle
        // since ν² = 1 and σ(ν) = ν.
        let f = Fp::new_ext(&BigUint::from(2003u64), 2).unwrap();
        let nu = Mobius {
            a: Fe::ZERO,
            b: Fe::ONE,
            c: Fe::ONE,
            d: Fe::ZERO,
        };
        assert!(cocycle_product(&nu, &f, 2003, 2).is_scalar());
        let theta = lang_solution(&nu, &f, 2003, 2).expect("Lang's theorem");
        assert_eq!(theta.frobenius(&f, 2003), nu.compose(&theta, &f));
        assert!(!theta.det(&f).is_zero());
    }

    #[test]
    fn two_rational_branch_points_interleave_both_pairings() {
        // A cubic x³ + x + c over F_{7²} with exactly one rational root: the
        // two K-rational branch points are ∞ and r. At n = 2 both pairings
        // (∞ ↦ ∞ dilations, and ∞ ↦ r swaps x ↦ l/x with l ∈ F_q) give
        // cocycles; a swap cocycle needs n even, so n = 3 would show none.
        let f = Fp::new_ext(&BigUint::from(7u64), 2).unwrap();
        let cubic = (1..49u64)
            .map(|c| Poly::from_fe(vec![f.element(c), Fe::ONE, Fe::ZERO, Fe::ONE], &f))
            .find(|c| c.roots(&f).len() == 1 && c.is_squarefree(&f))
            .expect("a cubic with one rational root");
        let (cands, _) = candidate_cocycles(&cubic, &f, 7, 2, 12);
        assert!(cands.len() > 1);
        let swaps = cands
            .iter()
            .filter(|(_, ids)| ids.first().is_some_and(|(s, d)| s.is_none() && d.is_some()))
            .count();
        let fixes = cands
            .iter()
            .filter(|(_, ids)| ids.first().is_some_and(|(s, d)| s.is_none() && d.is_none()))
            .count();
        assert!(
            swaps >= 1 && fixes >= 1,
            "swaps {swaps} fixes {fixes}: {cands:?}"
        );
        for (nu, _) in &cands {
            assert!(cocycle_product(nu, &f, 7, 2).is_scalar());
        }
    }

    #[test]
    fn transformed_model_of_identity_is_the_cubic_times_one() {
        let f = Fp::new(11).unwrap();
        let cubic = Poly::from_fe(vec![f.element(3), f.element(1), Fe::ZERO, Fe::ONE], &f);
        let g = transformed_model(&cubic, &Mobius::identity(), &f);
        assert_eq!(g, cubic);
        // x ↦ 1/x sends the model to its reversal x·(reversed cubic).
        let inv = Mobius {
            a: Fe::ZERO,
            b: Fe::ONE,
            c: Fe::ONE,
            d: Fe::ZERO,
        };
        let g = transformed_model(&cubic, &inv, &f);
        assert_eq!(g.degree(), Some(4));
        assert!(g.coeff(0).is_zero());
    }
}
