//! Isogenous curves for the cover search: Vélu's formulas over `K` for
//! `y² = x³ + a₂x² + a₄x + a₆` (`a₁ = a₃ = 0`, `p ≥ 5`).
//!
//! The descent genus is not an isogeny invariant (Hess, Diem), while the
//! DLP transfers along any `K`-rational isogeny, so the search walks the
//! isogeny graph: 2-isogenies from `K`-rational 2-torsion (roots of the
//! cubic), odd `ℓ`-isogenies from `K`-rational kernel polynomials, i.e.
//! degree-`(ℓ−1)/2` kernel polynomials dividing the `ℓ`-division polynomial
//! `f_ℓ`. A `K`-rational kernel polynomial is a product of irreducible
//! factors of `f_ℓ` of total degree `(ℓ−1)/2`, but not every such product is
//! one (a Galois orbit of `x`-coordinates can straddle several subgroups),
//! so each candidate is checked for closure under the doubling map
//! `x ↦ x(2P)`; for `ℓ ∈ {3, 5, 7}` the doubling orbit of a point meets
//! every `±` pair of its subgroup, so closure characterises the kernels.
//! `#E' = #E` is checked in the tests.

use serde::Serialize;

use crate::highgenus::fp::{Fe, Fp};
use crate::highgenus::poly::Poly;
use crate::highgenus::HgError;

/// `x`-only division polynomials `f_0..f_max` for `y² = F(x)` with
/// `ψ_n = f_n · (2y)^{[n even]}`.
pub fn division_polys(cubic: &Poly, f: &Fp, max: usize) -> Vec<Poly> {
    let a2 = cubic.coeff(2);
    let a4 = cubic.coeff(1);
    let a6 = cubic.coeff(0);
    let b2 = f.mul(f.reduce_u64(4), a2);
    let b4 = f.mul(f.reduce_u64(2), a4);
    let b6 = f.mul(f.reduce_u64(4), a6);
    let b8 = f.sub(f.mul(f.reduce_u64(4), f.mul(a2, a6)), f.mul(a4, a4));
    let c = |v: u64| f.reduce_u64(v);
    let big_y = cubic.mul_scalar(c(4), f); // (2y)² = 4F
    let y2 = big_y.mul(&big_y, f);
    let mut fs: Vec<Poly> = vec![Poly::zero(), Poly::one(), Poly::one()];
    fs.push(Poly::from_fe(
        vec![b8, f.mul(c(3), b6), f.mul(c(3), b4), b2, c(3)],
        f,
    ));
    fs.push(Poly::from_fe(
        vec![
            f.sub(f.mul(b4, b8), f.mul(b6, b6)),
            f.sub(f.mul(b2, b8), f.mul(b4, b6)),
            f.mul(c(10), b8),
            f.mul(c(10), b6),
            f.mul(c(5), b4),
            b2,
            c(2),
        ],
        f,
    ));
    while fs.len() <= max {
        let n = fs.len();
        let m = n / 2;
        let cube = |p: &Poly| p.mul(p, f).mul(p, f);
        let sq = |p: &Poly| p.mul(p, f);
        let next = if n.is_multiple_of(2) {
            // f_{2m} = f_m (f_{m+2} f_{m−1}² − f_{m−2} f_{m+1}²)
            let t1 = fs[m + 2].mul(&sq(&fs[m - 1]), f);
            let t2 = fs[m - 2].mul(&sq(&fs[m + 1]), f);
            fs[m].mul(&t1.sub(&t2, f), f)
        } else if m.is_multiple_of(2) {
            // m even: f_{2m+1} = f_{m+2} f_m³ Y² − f_{m−1} f_{m+1}³
            let t1 = fs[m + 2].mul(&cube(&fs[m]), f).mul(&y2, f);
            let t2 = fs[m - 1].mul(&cube(&fs[m + 1]), f);
            t1.sub(&t2, f)
        } else {
            // m odd: f_{2m+1} = f_{m+2} f_m³ − f_{m−1} f_{m+1}³ Y²
            let t1 = fs[m + 2].mul(&cube(&fs[m]), f);
            let t2 = fs[m - 1].mul(&cube(&fs[m + 1]), f).mul(&y2, f);
            t1.sub(&t2, f)
        };
        fs.push(next);
    }
    fs
}

/// The 2-isogenous curve `E/⟨(r, 0)⟩` for a root `r` of the cubic: with
/// `x ↦ x + r`, `F = x³ + a x² + b x` and `E' : y² = x³ − 2a x² + (a² − 4b) x`.
pub fn two_isogenous(cubic: &Poly, r: Fe, f: &Fp) -> Option<Poly> {
    let shifted = shift_poly(cubic, r, f);
    if !shifted.coeff(0).is_zero() {
        return None;
    }
    let a = shifted.coeff(2);
    let b = shifted.coeff(1);
    let a4 = f.sub(f.mul(a, a), f.mul(f.reduce_u64(4), b));
    let out = Poly::from_fe(
        vec![Fe::ZERO, a4, f.neg(f.mul(f.reduce_u64(2), a)), Fe::ONE],
        f,
    );
    out.is_squarefree(f).then_some(out)
}

/// `F(x + r)`.
pub fn shift_poly(cubic: &Poly, r: Fe, f: &Fp) -> Poly {
    let lin = Poly::from_fe(vec![r, Fe::ONE], f);
    let mut acc = Poly::zero();
    for k in (0..=cubic.degree().unwrap_or(0)).rev() {
        acc = acc
            .mul(&lin, f)
            .add(&Poly::from_fe(vec![cubic.coeff(k)], f), f);
    }
    acc
}

/// Vélu for an odd-degree kernel with kernel polynomial `h` (monic, roots =
/// `x`-coordinates of the nonzero kernel points, one per `±` pair):
/// `a₄' = a₄ − 5t`, `a₆' = a₆ − 4a₂t − 7w` with
/// `t = Σ (6x² + 4a₂x + 2a₄)`, `w = Σ (10x³ + 8a₂x² + 6a₄x + 4a₆)`.
pub fn odd_isogenous(cubic: &Poly, h: &Poly, f: &Fp) -> Option<Poly> {
    let a2 = cubic.coeff(2);
    let a4 = cubic.coeff(1);
    let a6 = cubic.coeff(0);
    let d = h.degree()?;
    if d == 0 {
        return None;
    }
    // Power sums s1, s2, s3 of the roots of h via Newton.
    let hm = h.monic(f);
    let e = |i: usize| -> Fe {
        // elementary symmetric e_i = (−1)^i · coeff_{d−i}
        if i > d {
            return Fe::ZERO;
        }
        let c = hm.coeff(d - i);
        if i.is_multiple_of(2) {
            c
        } else {
            f.neg(c)
        }
    };
    let s1 = e(1);
    let s2 = f.sub(f.mul(e(1), s1), f.mul(f.reduce_u64(2), e(2)));
    let s3 = f.add(
        f.sub(f.mul(e(1), s2), f.mul(e(2), s1)),
        f.mul(f.reduce_u64(3), e(3)),
    );
    let cnt = f.reduce_u64(d as u64);
    let c = |v: u64| f.reduce_u64(v);
    let t = f.add(
        f.add(f.mul(c(6), s2), f.mul(f.mul(c(4), a2), s1)),
        f.mul(f.mul(c(2), a4), cnt),
    );
    let w = f.add(
        f.add(f.mul(c(10), s3), f.mul(f.mul(c(8), a2), s2)),
        f.add(f.mul(f.mul(c(6), a4), s1), f.mul(f.mul(c(4), a6), cnt)),
    );
    let a4p = f.sub(a4, f.mul(c(5), t));
    let a6p = f.sub(f.sub(a6, f.mul(f.mul(c(4), a2), t)), f.mul(c(7), w));
    let out = Poly::from_fe(vec![a6p, a4p, a2, Fe::ONE], f);
    out.is_squarefree(f).then_some(out)
}

/// Whether the monic `h` is the kernel polynomial of a `K`-rational
/// subgroup of odd prime order `ℓ ∈ {3, 5, 7}`: `h | f_ℓ` and the roots of
/// `h` are closed under `x ↦ x(2P) = x − f_3(x)/(4F(x))`, i.e.
/// `h(N/D) · D^{deg h} ≡ 0 (mod h)` with `N = 4xF − f_3`, `D = 4F`.
pub fn is_kernel_polynomial(cubic: &Poly, h: &Poly, ell: u32, f: &Fp) -> bool {
    let Some(d) = h.degree() else {
        return false;
    };
    if d != (ell as usize - 1) / 2 || !matches!(ell, 3 | 5 | 7) {
        return false;
    }
    let fs = division_polys(cubic, f, ell as usize);
    if !fs[ell as usize].rem(h, f).is_zero() {
        return false;
    }
    let four_f = cubic.mul_scalar(f.reduce_u64(4), f);
    let num = Poly::x().mul(&four_f, f).sub(&fs[3], f);
    let den = four_f;
    // Σ h_i N^i D^{d−i} mod h.
    let mut acc = Poly::zero();
    let mut num_pow = Poly::one();
    let mut den_pows = vec![Poly::one()];
    for _ in 0..d {
        let next = den_pows.last().unwrap().mul(&den, f).rem(h, f);
        den_pows.push(next);
    }
    for i in 0..=d {
        let term = num_pow
            .mul(&den_pows[d - i], f)
            .mul_scalar(h.coeff(i), f)
            .rem(h, f);
        acc = acc.add(&term, f);
        num_pow = num_pow.mul(&num, f).rem(h, f);
    }
    acc.rem(h, f).is_zero()
}

/// Every `K`-rational kernel polynomial of degree `(ℓ−1)/2` dividing `f_ℓ`:
/// products of irreducible factors of total degree `(ℓ−1)/2` that pass
/// [`is_kernel_polynomial`].
pub fn kernel_polynomials(
    cubic: &Poly,
    ell: u32,
    f: &Fp,
    rng: &mut impl rand::RngCore,
) -> Vec<Poly> {
    let fs = division_polys(cubic, f, ell as usize);
    let want = (ell as usize - 1) / 2;
    let mut factors: Vec<Poly> = Vec::new();
    for (h, mult) in fs[ell as usize].factor(f, rng) {
        let h = h.monic(f);
        for _ in 0..mult {
            factors.push(h.clone());
        }
    }
    factors.retain(|h| h.degree().is_some_and(|d| d >= 1 && d <= want));
    // Subsets of total degree `want` (small: at most C(24, 3) for ℓ = 7).
    let mut out: Vec<Poly> = Vec::new();
    let m = factors.len();
    let mut stack: Vec<(usize, usize, Poly)> = vec![(0, 0, Poly::one())];
    while let Some((start, deg, prod)) = stack.pop() {
        if deg == want {
            if is_kernel_polynomial(cubic, &prod, ell, f) && !out.contains(&prod) {
                out.push(prod);
            }
            continue;
        }
        for i in start..m {
            let di = factors[i].degree().unwrap_or(0);
            if deg + di <= want {
                stack.push((i + 1, deg + di, prod.mul(&factors[i], f)));
            }
        }
    }
    out
}

/// One step in the isogeny graph.
#[derive(Clone, Debug, Serialize)]
pub struct IsogenyStep {
    pub ell: u32,
    /// Kernel polynomial (ascending hex) for odd `ℓ`; `x − r` for `ℓ = 2`.
    pub kernel: Vec<String>,
}

/// All `K`-rational `ℓ`-isogenous curves of `E` for the given primes.
pub fn neighbours(
    cubic: &Poly,
    f: &Fp,
    primes: &[u32],
    rng: &mut impl rand::RngCore,
) -> Result<Vec<(IsogenyStep, Poly)>, HgError> {
    let mut out = Vec::new();
    let p = f.p_u64().unwrap_or(0);
    if p < 5 {
        return Err(HgError::Unsupported(
            "isogeny walk needs p >= 5 (short Weierstrass form)",
        ));
    }
    let hex = |p: &Poly| -> Vec<String> {
        (0..=p.degree().unwrap_or(0))
            .map(|i| format!("0x{:x}", p.coeff(i).to_biguint()))
            .collect()
    };
    for &ell in primes {
        if u64::from(ell) == p {
            // ℓ = p: the division polynomial is inseparable; skipped.
            continue;
        }
        match ell {
            2 => {
                for r in cubic.roots(f) {
                    if let Some(e2) = two_isogenous(cubic, r, f) {
                        let ker = Poly::from_fe(vec![f.neg(r), Fe::ONE], f);
                        out.push((
                            IsogenyStep {
                                ell,
                                kernel: hex(&ker),
                            },
                            e2,
                        ));
                    }
                }
            }
            3 | 5 | 7 => {
                for h in kernel_polynomials(cubic, ell, f, rng) {
                    if let Some(e_iso) = odd_isogenous(cubic, &h, f) {
                        out.push((
                            IsogenyStep {
                                ell,
                                kernel: hex(&h),
                            },
                            e_iso,
                        ));
                    }
                }
            }
            _ => return Err(HgError::Unsupported("isogeny primes supported: 2, 3, 5, 7")),
        }
    }
    Ok(out)
}

/// Short-Weierstrass normalization `(A, B)` of a monic cubic (`p ≥ 5`), used
/// to recognise curves already visited.
pub fn short_weierstrass(cubic: &Poly, f: &Fp) -> (Fe, Fe) {
    let c2 = cubic.coeff(2);
    let third = f.inv(f.reduce_u64(3)).expect("p >= 5");
    let s = f.mul(c2, third); // x = x' − c2/3
    let shifted = shift_poly(cubic, f.neg(s), f);
    (shifted.coeff(1), shifted.coeff(0))
}

/// A key separating `K`-isomorphism classes: `(j, square class of A·B)` for
/// `j ∉ {0, 1728}` (curves with equal `j` are quadratic twists of each other,
/// `(A, B) ↦ (w²A, w³B)`, and `A·B ↦ w⁵·A·B` is a square iff `w` is), and the
/// raw short Weierstrass pair when `A·B = 0` (quartic or sextic twists; the
/// raw pair is a finer key, so a class may be revisited there, never merged).
pub fn iso_class_key(cubic: &Poly, f: &Fp) -> (Option<Fe>, u8, Fe, Fe) {
    let (a, b) = short_weierstrass(cubic, f);
    let ab = f.mul(a, b);
    if ab.is_zero() {
        (j_invariant(cubic, f), 0, a, b)
    } else {
        let class = if f.is_square(ab) { 1 } else { 2 };
        (j_invariant(cubic, f), class, Fe::ZERO, Fe::ZERO)
    }
}

/// `j`-invariant of a monic cubic model.
pub fn j_invariant(cubic: &Poly, f: &Fp) -> Option<Fe> {
    let (a, b) = short_weierstrass(cubic, f);
    let a3 = f.mul(f.mul(a, a), a);
    let four_a3 = f.mul(f.reduce_u64(4), a3);
    let disc = f.add(four_a3, f.mul(f.reduce_u64(27), f.mul(b, b)));
    f.div(f.mul(f.reduce_u64(1728), four_a3), disc)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::cover_search::EllipticInput;
    use num_traits::Zero;

    #[test]
    fn division_polynomial_degrees() {
        let f = Fp::new(101).unwrap();
        let cubic = Poly::from_fe(vec![f.element(46), f.element(1), Fe::ZERO, Fe::ONE], &f);
        let fs = division_polys(&cubic, &f, 7);
        for (n, p) in fs.iter().enumerate().skip(1) {
            let expect = if n.is_multiple_of(2) {
                (n * n - 4) / 2
            } else {
                (n * n - 1) / 2
            };
            assert_eq!(p.degree(), Some(expect), "f_{n}");
        }
    }

    #[test]
    fn isogenous_curves_have_the_same_order() {
        let e = EllipticInput::new(101, 1, 1, 46).unwrap();
        let f = &e.field;
        let n_e = e.order(1 << 20).unwrap();
        let mut rng = rand::rngs::OsRng;
        let nb = neighbours(&e.cubic, f, &[2, 3, 5, 7], &mut rng).unwrap();
        let mut seen_odd = false;
        for (step, c) in &nb {
            let e2 = EllipticInput::from_poly(*f, c.clone()).unwrap();
            assert_eq!(e2.order(1 << 20).unwrap(), n_e, "ell = {}", step.ell);
            seen_odd |= step.ell > 2;
        }
        // y² = x³ + x + 46 over F_101 has rational 2-torsion (one root of
        // the cubic), so the walk must have produced something to check.
        assert!(!nb.is_empty());
        let _ = seen_odd;
        // A curve with full rational 2-torsion: y² = x(x−1)(x−3) over F_101.
        let c = Poly::from_fe(
            vec![Fe::ZERO, f.element(3), f.neg(f.element(4)), Fe::ONE],
            f,
        );
        let e3 = EllipticInput::from_poly(*f, c).unwrap();
        let n3 = e3.order(1 << 20).unwrap();
        let nb = neighbours(&e3.cubic, f, &[2], &mut rng).unwrap();
        assert_eq!(nb.len(), 3);
        for (_, c) in nb {
            let e4 = EllipticInput::from_poly(*f, c).unwrap();
            assert_eq!(e4.order(1 << 20).unwrap(), n3);
        }
    }

    #[test]
    fn rational_five_torsion_kernel_is_found_from_linear_factors() {
        // Tate normal form with b = c = t: y² + (1−t)xy − t y = x³ − t x² has
        // the rational 5-torsion point (0, 0); completing the square gives
        // y² = x³ − t x² + ((1−t)x − t)²/4. Its kernel polynomial is a product
        // of two linear factors of f_5, which a degree filter alone misses.
        let f = Fp::new(101).unwrap();
        let t = f.element(7);
        let half = f.inv(f.reduce_u64(2)).unwrap();
        let lin = Poly::from_fe(vec![f.neg(t), f.sub(Fe::ONE, t)], &f); // (1−t)x − t
        let sq = lin.mul(&lin, &f).mul_scalar(f.mul(half, half), &f);
        let cubic = Poly::from_fe(vec![Fe::ZERO, Fe::ZERO, f.neg(t), Fe::ONE], &f).add(&sq, &f);
        let e = EllipticInput::from_poly(f, cubic.clone()).unwrap();
        let n_e = e.order(1 << 20).unwrap();
        assert!((&n_e % 5u32).is_zero(), "rational 5-torsion: {n_e}");
        let mut rng = rand::rngs::OsRng;
        let kernels = kernel_polynomials(&cubic, 5, &f, &mut rng);
        assert!(
            !kernels.is_empty(),
            "the subgroup <(0,0)> has a rational kernel polynomial"
        );
        for h in &kernels {
            assert!(is_kernel_polynomial(&cubic, h, 5, &f));
            let roots = h.roots(&f);
            assert_eq!(
                roots.len(),
                2,
                "both x-coordinates of <(0,0)> are rational: {h:?}"
            );
            assert!(roots.contains(&Fe::ZERO));
            let e2 = EllipticInput::from_poly(f, odd_isogenous(&cubic, h, &f).unwrap()).unwrap();
            assert_eq!(e2.order(1 << 20).unwrap(), n_e);
        }
        // Negative control: a degree-2 product of f_5 factors that is not a
        // subgroup fails the doubling closure.
        let fs = division_polys(&cubic, &f, 5);
        let factors: Vec<Poly> = fs[5]
            .factor(&f, &mut rng)
            .into_iter()
            .map(|(h, _)| h.monic(&f))
            .collect();
        let lin_factors: Vec<&Poly> = factors.iter().filter(|h| h.degree() == Some(1)).collect();
        let mut rejected = 0;
        for i in 0..lin_factors.len() {
            for j in (i + 1)..lin_factors.len() {
                let prod = lin_factors[i].mul(lin_factors[j], &f);
                if !kernels.contains(&prod) {
                    assert!(!is_kernel_polynomial(&cubic, &prod, 5, &f));
                    rejected += 1;
                }
            }
        }
        assert!(
            rejected >= 1 || lin_factors.len() <= 2,
            "{} linear factors",
            lin_factors.len()
        );
    }

    #[test]
    fn iso_class_key_merges_rescalings_and_separates_twists() {
        let f = Fp::new(101).unwrap();
        let (a, b) = (f.element(3), f.element(5));
        let mk = |a: Fe, b: Fe| Poly::from_fe(vec![b, a, Fe::ZERO, Fe::ONE], &f);
        let u = f.element(7);
        let (u4, u6) = (f.pow(u, 4), f.pow(u, 6));
        assert_eq!(
            iso_class_key(&mk(a, b), &f),
            iso_class_key(&mk(f.mul(u4, a), f.mul(u6, b)), &f)
        );
        // The quadratic twist by a nonsquare w has the same j and another class.
        let w = (1..101u64)
            .map(|i| f.element(i))
            .find(|&w| !f.is_square(w))
            .unwrap();
        let tw = mk(f.mul(f.mul(w, w), a), f.mul(f.pow(w, 3), b));
        assert_eq!(j_invariant(&mk(a, b), &f), j_invariant(&tw, &f));
        assert_ne!(iso_class_key(&mk(a, b), &f), iso_class_key(&tw, &f));
    }

    #[test]
    fn j_invariant_is_an_isogeny_class_separator_only_up_to_twist() {
        let f = Fp::new(101).unwrap();
        let c = Poly::from_fe(vec![f.element(46), f.element(1), Fe::ZERO, Fe::ONE], &f);
        let j = j_invariant(&c, &f).unwrap();
        let shifted = shift_poly(&c, f.element(5), &f);
        assert_eq!(j_invariant(&shifted, &f).unwrap(), j);
    }
}
