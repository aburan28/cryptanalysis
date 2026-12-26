//! Deterministic derivation of the frozen instance set from the seed root.
//!
//! Every object below is a function of the root alone, so SEEDS.json can be
//! written - and committed - before any outcome exists. Re-running `freeze`
//! with the same root must reproduce it byte for byte; that is checked by
//! `selftest`.

use crate::bases::find_aux_curve;
use crate::curve::{Curve, Point};
use crate::field::{factor, is_prime, Field, SplitMix64};
use crate::sha256::stream_seed;

/// Primes of the frozen shape `k * 2^18 + 1`, so that `mu_{2^t}` lives in
/// `F_p` for every `t <= 18` and a Kummer base exists at every `|V|` used.
pub fn frozen_primes(count: usize) -> Vec<u64> {
    let mut out = Vec::new();
    let mut k = 3u64;
    while out.len() < count {
        let p = k * (1u64 << 18) + 1;
        if is_prime(p) {
            out.push(p);
        }
        k += 1;
    }
    out
}

#[derive(Debug, Clone)]
pub struct Instance {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub gx: u64,
    pub gy: u64,
    /// Prime order of `G`.
    pub r: u64,
    pub point_order: u64,
    pub j: u64,
    /// `(N, a_aux, b_aux, Tx, Ty)` per factor-base size.
    pub aux: Vec<(usize, u64, u64, u64, u64)>,
}

/// Draw the measured curve from the `curve` stream: smooth, `j != 0, 1728`,
/// and carrying a prime-order point with `r > r_min` so the rho reference
/// completes inside the frozen budget.
pub fn derive_instance(p: u64, root_hex: &str, sizes: &[usize], r_min: u64) -> Instance {
    let f = Field::new(p);
    let mut rng = SplitMix64::new(stream_seed(&format!("curve:{p}"), root_hex));
    let (a, b, gx, gy, r, ord) = loop {
        let a = rng.below(p);
        let b = rng.below(p);
        let c = Curve::new(&f, a, b);
        if !c.is_smooth() || !c.is_ordinary_shape() {
            continue;
        }
        let mut hit = None;
        for _ in 0..6 {
            let pt = c.random_point(&mut rng);
            let ord = c.point_order(&pt);
            let fac = factor(ord);
            let (big, _) = *fac.last().unwrap();
            if big > r_min {
                let g = c.mul(ord / big, &pt);
                if let Point::Affine { x, y } = g {
                    if c.point_order(&g) == big {
                        hit = Some((x, y, big, ord));
                        break;
                    }
                }
            }
        }
        if let Some((x, y, big, ord)) = hit {
            break (a, b, x, y, big, ord);
        }
    };
    let c = Curve::new(&f, a, b);
    let j = c.j_invariant();

    let mut aux = Vec::new();
    for &nn in sizes {
        let mut arng = SplitMix64::new(stream_seed(&format!("aux_curve:{p}:{nn}"), root_hex));
        let found = find_aux_curve(&f, nn, &mut arng, 4000);
        if let Some((aa, bb, tx, ty)) = found {
            aux.push((nn, aa, bb, tx, ty));
        }
    }

    Instance { p, a, b, gx, gy, r, point_order: ord, j, aux }
}

#[cfg(test)]
mod tests {
    use super::*;

    const ROOT: &str = "9f1c0b7a5e3d2648a1b4c7d0e9f28356473a1c5b9d0e2f4860a7b3c5d9e1f024";

    #[test]
    fn frozen_primes_have_the_declared_shape() {
        let ps = frozen_primes(3);
        assert_eq!(ps[0], 786433, "k = 3 is the PKM pilot prime");
        for p in &ps {
            assert!(is_prime(*p));
            assert_eq!((p - 1) % (1 << 18), 0);
            for t in 2..=4u32 {
                assert_eq!((p - 1) % (1u64 << t), 0, "mu_{} must exist in F_{p}", 1 << t);
            }
        }
    }

    #[test]
    fn instance_derivation_is_deterministic_and_in_scope() {
        let sizes = [4usize, 8];
        let i1 = derive_instance(786433, ROOT, &sizes, 10_000);
        let i2 = derive_instance(786433, ROOT, &sizes, 10_000);
        assert_eq!(i1.a, i2.a);
        assert_eq!(i1.b, i2.b);
        assert_eq!((i1.gx, i1.gy, i1.r), (i2.gx, i2.gy, i2.r));
        assert_eq!(i1.aux.len(), i2.aux.len());
        for (x, y) in i1.aux.iter().zip(i2.aux.iter()) {
            assert_eq!(x, y);
        }

        let f = Field::new(i1.p);
        let c = Curve::new(&f, i1.a, i1.b);
        assert!(c.is_smooth());
        assert!(c.is_ordinary_shape(), "scope rule: j must not be 0 or 1728");
        assert_ne!(i1.j, 0);
        assert_ne!(i1.j, f.red(1728));
        let g = Point::Affine { x: i1.gx, y: i1.gy };
        assert!(c.is_on_curve(&g));
        assert_eq!(c.mul(i1.r, &g), Point::Infinity);
        assert!(is_prime(i1.r) && i1.r > 10_000);
        assert_eq!(i1.aux.len(), sizes.len(), "every size must have an aux curve");
        for &(nn, aa, bb, tx, ty) in &i1.aux {
            let aux = Curve::new(&f, aa, bb);
            let t = Point::Affine { x: tx, y: ty };
            assert!(aux.is_on_curve(&t));
            assert_eq!(aux.point_order(&t), 2 * nn as u64 + 1);
            assert!(aux.is_ordinary_shape());
        }
    }
}
