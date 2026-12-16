//! The four factor-base *sets* `V` of matched size `N`.
//!
//! The study's controlled variable is the pair (set structure, presentation).
//! This module produces only the sets; `present.rs` turns a set into a
//! polynomial system under one of the two presentations.
//!
//! Declared and recorded per arm: the *on-curve fraction* of `V`, i.e. how many
//! elements of `V` are abscissae of rational points of the measured curve. It
//! differs between arms by construction and is a known confound for any
//! relation-yield statement; this study measures the algebraic wall, not yield.

use crate::curve::{Curve, Point};
use crate::field::{Field, SplitMix64};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BaseKind {
    /// Smallest abscissae of rational points: the repository's A1 interval
    /// control, 100% on-curve by construction.
    Flat,
    /// `mu_N`, the `N`-th roots of unity (`N | p - 1`): the Petit-Kosters-
    /// Messeng Kummer base.
    Kummer,
    /// Abscissae of the kernel of a rational `(2N+1)`-isogeny on an auxiliary
    /// curve over the same field: `x([i]T)` for `i = 1..N`, `ord(T) = 2N + 1`.
    AuxKernel,
    /// `N` distinct uniform field elements from the frozen `factor_base`
    /// stream: the unstructured null.
    Random,
}

impl BaseKind {
    pub fn tag(&self) -> &'static str {
        match self {
            BaseKind::Flat => "flat",
            BaseKind::Kummer => "kummer",
            BaseKind::AuxKernel => "kernel",
            BaseKind::Random => "random",
        }
    }
    pub fn all() -> [BaseKind; 4] {
        [BaseKind::Flat, BaseKind::Kummer, BaseKind::AuxKernel, BaseKind::Random]
    }
}

#[derive(Debug, Clone)]
pub struct FactorBase {
    pub kind: BaseKind,
    /// The abscissa set, sorted, with `|v| = n`.
    pub v: Vec<u64>,
    /// Elements of `v` that are abscissae of rational points of the *measured*
    /// curve (so points are available for planting).
    pub on_curve: Vec<u64>,
    /// Provenance note recorded in the receipts.
    pub note: String,
}

impl FactorBase {
    pub fn n(&self) -> usize {
        self.v.len()
    }
    pub fn on_curve_fraction(&self) -> f64 {
        self.on_curve.len() as f64 / self.v.len() as f64
    }
}

fn finish(kind: BaseKind, mut v: Vec<u64>, curve: &Curve, note: String) -> FactorBase {
    v.sort_unstable();
    v.dedup();
    let on_curve: Vec<u64> = v
        .iter()
        .copied()
        .filter(|&x| matches!(curve.lift_x(x), Some(Point::Affine { .. })))
        .collect();
    FactorBase { kind, v, on_curve, note }
}

/// `N` smallest abscissae `x >= 1` of rational points of `curve`.
pub fn flat(curve: &Curve, n: usize) -> FactorBase {
    let mut v = Vec::with_capacity(n);
    let mut x = 1u64;
    while v.len() < n {
        assert!(x < curve.f.p, "ran out of field elements building the flat base");
        if matches!(curve.lift_x(x), Some(Point::Affine { .. })) {
            v.push(x);
        }
        x += 1;
    }
    let note = format!("smallest {n} abscissae x >= 1 of rational points (A1 interval control)");
    finish(BaseKind::Flat, v, curve, note)
}

/// `mu_N` for `N | p - 1`.
pub fn kummer(curve: &Curve, n: usize, pm1_factors: &[u64]) -> FactorBase {
    let f = curve.f;
    assert!((f.p - 1).is_multiple_of(n as u64), "N must divide p - 1 for a Kummer base");
    let g = f.generator(pm1_factors);
    let zeta = f.pow(g, (f.p - 1) / n as u64);
    let mut v = Vec::with_capacity(n);
    let mut acc = 1u64;
    for _ in 0..n {
        v.push(acc);
        acc = f.mul(acc, zeta);
    }
    assert_eq!(acc, 1, "zeta does not have order N");
    let note = format!("mu_{n} = roots of x^{n} - 1, zeta = g^((p-1)/{n}) with g = {g}");
    finish(BaseKind::Kummer, v, curve, note)
}

/// Abscissae of a cyclic subgroup of order `2N + 1` on an auxiliary curve:
/// the kernel of a rational isogeny of that degree.
pub fn aux_kernel(curve: &Curve, aux: &Curve, t: &Point, n: usize) -> FactorBase {
    let order = aux.point_order(t);
    assert_eq!(order, 2 * n as u64 + 1, "T must have order exactly 2N + 1");
    let mut v = Vec::with_capacity(n);
    let mut acc = *t;
    for i in 1..=n {
        v.push(acc.x().expect("kernel point is not O"));
        if i < n {
            acc = aux.add(&acc, t);
        }
    }
    let note = format!(
        "x([i]T), i = 1..{n}, ord(T) = {order} on aux curve y^2 = x^3 + {}x + {} (kernel polynomial of a degree-{order} rational isogeny)",
        aux.a, aux.b
    );
    finish(BaseKind::AuxKernel, v, curve, note)
}

/// `N` distinct uniform elements from the frozen `factor_base` stream.
pub fn random(curve: &Curve, n: usize, rng: &mut SplitMix64) -> FactorBase {
    let f = curve.f;
    let mut v: Vec<u64> = Vec::with_capacity(n);
    while v.len() < n {
        let x = rng.below(f.p);
        if !v.contains(&x) {
            v.push(x);
        }
    }
    let note = format!("{n} distinct uniform elements of F_p from the frozen factor_base stream");
    finish(BaseKind::Random, v, curve, note)
}

/// Search the frozen `aux_curve` stream for a smooth ordinary auxiliary curve
/// carrying a point of exact order `2N + 1`.
pub fn find_aux_curve(f: &Field, n: usize, rng: &mut SplitMix64, tries: usize) -> Option<(u64, u64, u64, u64)> {
    let want = 2 * n as u64 + 1;
    for _ in 0..tries {
        let a = rng.below(f.p);
        let b = rng.below(f.p);
        let c = Curve::new(f, a, b);
        if !c.is_smooth() || !c.is_ordinary_shape() {
            continue;
        }
        for _ in 0..4 {
            let p = c.random_point(rng);
            let ord = c.point_order(&p);
            if ord.is_multiple_of(want) {
                let t = c.mul(ord / want, &p);
                if c.point_order(&t) == want {
                    if let Point::Affine { x, y } = t {
                        return Some((a, b, x, y));
                    }
                }
            }
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::poly::{eval_univariate, vanishing_poly};

    const P: u64 = 786433;
    const PM1: [u64; 2] = [2, 3];

    #[test]
    fn flat_base_is_fully_on_curve() {
        let f = Field::new(P);
        let c = Curve::new(&f, 3, 5);
        let fb = flat(&c, 8);
        assert_eq!(fb.n(), 8);
        assert_eq!(fb.on_curve.len(), 8);
        assert_eq!(fb.on_curve_fraction(), 1.0);
    }

    #[test]
    fn kummer_base_is_the_root_set_of_x_pow_n_minus_one() {
        let f = Field::new(P);
        let c = Curve::new(&f, 3, 5);
        for n in [4usize, 8, 16] {
            let fb = kummer(&c, n, &PM1);
            assert_eq!(fb.n(), n);
            for &v in &fb.v {
                assert_eq!(f.pow(v, n as u64), 1);
            }
            // The vanishing polynomial is exactly x^n - 1.
            let cs = vanishing_poly(&fb.v, &f);
            assert_eq!(cs[0], P - 1, "constant term must be -1");
            assert_eq!(cs[n], 1, "must be monic of degree n");
            for cj in cs.iter().take(n).skip(1) {
                assert_eq!(*cj, 0, "x^n - 1 has no intermediate terms");
            }
        }
    }

    #[test]
    fn aux_kernel_base_has_the_right_size_and_vanishing_degree() {
        let f = Field::new(P);
        let c = Curve::new(&f, 3, 5);
        let mut rng = SplitMix64::new(crate::sha256::stream_seed("aux_curve", "00"));
        for n in [4usize, 8] {
            let found = find_aux_curve(&f, n, &mut rng, 400);
            let (a, b, x, y) = found.unwrap_or_else(|| panic!("no aux curve for N = {n}"));
            let aux = Curve::new(&f, a, b);
            let t = Point::Affine { x, y };
            assert!(aux.is_on_curve(&t));
            let fb = aux_kernel(&c, &aux, &t, n);
            assert_eq!(fb.n(), n, "the N nonzero pairs give N distinct abscissae");
            let cs = vanishing_poly(&fb.v, &f);
            assert_eq!(cs.len(), n + 1);
            for &v in &fb.v {
                assert_eq!(eval_univariate(&cs, v, &f), 0);
            }
        }
    }

    #[test]
    fn random_base_is_reproducible_from_its_seed() {
        let f = Field::new(P);
        let c = Curve::new(&f, 3, 5);
        let mut r1 = SplitMix64::new(1234);
        let mut r2 = SplitMix64::new(1234);
        assert_eq!(random(&c, 16, &mut r1).v, random(&c, 16, &mut r2).v);
        let mut r3 = SplitMix64::new(1235);
        assert_ne!(random(&c, 16, &mut r1).v, random(&c, 16, &mut r3).v);
    }
}
