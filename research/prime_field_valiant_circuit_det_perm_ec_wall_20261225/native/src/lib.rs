#![forbid(unsafe_code)]

pub mod ec;
pub mod fp;
pub mod panel1;
pub mod panel2;
pub mod panel3a;
pub mod panel3b;
pub mod panel4;
pub mod poly;
pub mod stats;

use ec::{Curve, Point};
use fp::{inv_mod, mul_mod, sub_mod};

/// Canonical cold point-evaluation oracle for discrete Jacobian D1(Q) = (x(Q+G) - x(Q)) / x(G) mod p.
pub fn eval_point(e: &Curve, g: Point, q: Point) -> u64 {
    let Point::Affine { x: xg, .. } = g else {
        return 0;
    };
    let Point::Affine { x: xq, .. } = q else {
        return 0;
    };
    let Point::Affine { x: xqg, .. } = e.add(q, g) else {
        return 0;
    };
    let inv_xg = inv_mod(xg.max(1), e.p).unwrap_or(1);
    mul_mod(sub_mod(xqg, xq, e.p), inv_xg, e.p)
}

#[cfg(test)]
mod tests {
    use super::*;
    use ec::{generate_prime_order_curve, generate_small_prime_order_curves, pollard_rho_w16};
    use fp::{det_gaussian_f2, det_gaussian_fp, perm_ryser_direct_fp, perm_ryser_gray_fp, SplitMix64};
    use poly::{division_poly_rational_maps, interpolate_fp};

    #[test]
    fn test_det_perm_exact_identities() {
        let p = 2_305_843_009_213_693_951u64; // 2^61 - 1
        for n in [2usize, 4, 6, 8] {
            let jn = vec![vec![1u64; n]; n];
            assert_eq!(det_gaussian_fp(&jn, p).0, 0);
            let mut fact = 1u64;
            for k in 2..=(n as u64) {
                fact *= k;
            }
            assert_eq!(perm_ryser_gray_fp(&jn, p).0, fact);
            assert_eq!(perm_ryser_direct_fp(&jn, p).0, fact);
        }
        let mut rng = SplitMix64::new(42);
        for n in [3usize, 5, 7] {
            let mut m2 = vec![vec![0u8; n]; n];
            let mut mp = vec![vec![0u64; n]; n];
            for i in 0..n {
                for j in 0..n {
                    let b = (rng.next_u64() & 1) as u8;
                    m2[i][j] = b;
                    mp[i][j] = b as u64;
                }
            }
            assert_eq!(det_gaussian_f2(&m2), (perm_ryser_gray_fp(&mp, p).0 & 1) as u8);
        }
    }

    #[test]
    fn test_montgomery_ladder_and_rho_parity() {
        let mut rng = SplitMix64::new(1337);
        let curve = generate_prime_order_curve(14, &mut rng);
        for k in [1u64, 2, 3, 7, (curve.order - 1) / 2, curve.order - 2, curve.order - 1] {
            let (pt, _, _, _, _) = curve.scalar_mul_daa(k, curve.gen);
            let (xm, _, _, _) = curve.scalar_mul_montgomery_xonly(k, curve.gen);
            match pt {
                Point::Affine { x, .. } => assert_eq!(x, xm, "k={k}"),
                Point::Inf => panic!("unexpected Inf"),
            }
        }
        let k_secret = 1 + rng.gen_range(curve.order - 1);
        let q = curve.scalar_mul(k_secret, curve.gen);
        let res = pollard_rho_w16(&curve, q, &mut rng);
        assert!(res.verified);
        assert_eq!(res.recovered_k, k_secret);
        let _ = eval_point(&curve, curve.gen, q);
    }

    #[test]
    fn test_division_poly_and_interpolation_exact() {
        let mut rng = SplitMix64::new(9001);
        let curves = generate_small_prime_order_curves(101, 211, 2, &mut rng);
        for c in &curves {
            let maps = division_poly_rational_maps(c, 12);
            let Point::Affine { x: xg, .. } = c.gen else { unreachable!() };
            for (k, phi_k, den_k) in &maps {
                assert_eq!(phi_k.degree(), Some(k * k));
                assert_eq!(den_k.degree(), Some(k * k - 1));
                assert_eq!(phi_k.gcd(den_k).degree(), Some(0));
                let x_poly = fp::mul_mod(phi_k.eval(xg), fp::inv_mod(den_k.eval(xg), c.p).unwrap(), c.p);
                let Point::Affine { x: x_ec, .. } = c.scalar_mul(*k as u64, c.gen) else {
                    unreachable!()
                };
                assert_eq!(x_poly, x_ec);
            }
            let xs = vec![1, 2, 3, 4, 5];
            let ys = vec![7, 13, 29, 3, 19];
            let poly = interpolate_fp(&xs, &ys, c.p);
            for (&x, &y) in xs.iter().zip(ys.iter()) {
                assert_eq!(poly.eval(x), y % c.p);
            }
        }
    }
}
