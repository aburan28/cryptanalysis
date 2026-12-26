#![forbid(unsafe_code)]

pub mod bigint;
pub mod coppersmith;
pub mod ec;

#[cfg(test)]
mod tests {
    use crate::bigint::BigInt;
    use crate::coppersmith::{
        build_deg2_planted_poly, build_rectangular_bideg2_lattice, build_s3_direct_poly,
        build_s3_sym_poly, build_triangular_deg2_lattice, extract_integer_roots_resultant,
        howgrave_graham_norm_check, lll_reduce, recover_x1_x2_from_uv, row_to_bivpoly,
    };
    use crate::ec::{sample_prime_order_curve, solve_pollard_rho_w16, Point, SplitMix64};

    #[test]
    fn test_bigint_arithmetic_and_exact_div() {
        let a = BigInt::from_i128(-987_654_321_012_345_678_901_234_567i128);
        let b = BigInt::from_i128(123_456_789_012_345_678i128);
        let prod = &a * &b;
        let q = prod.div_exact(&b.abs());
        assert_eq!(q, a);
        let sum = &a + &b;
        assert_eq!(&sum - &b, a);
    }

    #[test]
    fn test_s3_sym_coppersmith_positive_control_32b() {
        let mut rng = SplitMix64::new(123456789);
        let curve = sample_prime_order_curve(32, &mut rng, 4, 24);
        let x_bound = ((curve.p as f64).powf(0.115)).floor() as u64;
        let mut small_pts = Vec::new();
        for x in 1..x_bound.max(12) {
            if let Some(pt @ Point::Affine(_, y)) = curve.lift_x(x) {
                if y != 0 {
                    small_pts.push(pt);
                }
            }
        }
        assert!(small_pts.len() >= 2);
        let p1 = small_pts[0];
        let p2 = small_pts[small_pts.len() - 1];
        let q = curve.add(p1, p2);
        let (x1, x2, xq) = match (p1, p2, q) {
            (Point::Affine(a, _), Point::Affine(b, _), Point::Affine(c, _)) => (a, b, c),
            _ => panic!("expected affine points"),
        };
        assert_eq!(curve.eval_s3_mod_p(x1, x2, xq), 0);

        let u_star = (x1 as u128) + (x2 as u128);
        let v_star = (x1 as u128) * (x2 as u128);
        let x_cap = (x1.max(x2) + 1) as u128;
        let u0 = x_cap as u64;
        let v0 = ((x_cap * x_cap) / 2) as u64;
        let u_eff = x_cap;
        let v_eff = (x_cap * x_cap) / 2 + 1;

        let poly = build_s3_sym_poly(curve.p, curve.a, curve.b, xq);
        let shifted = poly.shift_mod_p(u0, v0, curve.p);
        let mut lat = build_triangular_deg2_lattice(&shifted, curve.p, u_eff, v_eff, 3, 2);
        lll_reduce(&mut lat.basis, 0.99);

        let (ratio1, ok1) = howgrave_graham_norm_check(&lat.basis[0], curve.p, 3);
        assert!(ok1 && ratio1 < 1.0, "HG ratio was {ratio1}");

        let polys: Vec<_> = lat
            .basis
            .iter()
            .take(8)
            .map(|r| row_to_bivpoly(&lat, r))
            .collect();
        let u_p = BigInt::from_i128((u_star as i128) - (u0 as i128));
        let v_p = BigInt::from_i128((v_star as i128) - (v0 as i128));
        assert!(polys[0].eval_exact(&u_p, &v_p).is_zero());
        assert!(polys[1].eval_exact(&u_p, &v_p).is_zero());

        let (roots, _, _) =
            extract_integer_roots_resultant(&polys, u_eff as i128, v_eff as i128, &mut rng);
        let mut recovered = false;
        for (ru, rv) in roots {
            let uu = ru + (u0 as i128);
            let vv = rv + (v0 as i128);
            if let Some((rx1, rx2)) = recover_x1_x2_from_uv(uu, vv) {
                if (rx1 == x1 && rx2 == x2) && curve.verify_s3_decomposition(rx1, rx2, q) {
                    recovered = true;
                }
            }
        }
        assert!(recovered, "failed to recover exact planted S_3 root");
    }

    #[test]
    fn test_s3_direct_bideg22_positive_control() {
        let mut rng = SplitMix64::new(987654321);
        let curve = sample_prime_order_curve(32, &mut rng, 4, 20);
        let mut small_pts = Vec::new();
        for x in 1..10u64 {
            if let Some(pt @ Point::Affine(_, y)) = curve.lift_x(x) {
                if y != 0 {
                    small_pts.push(pt);
                }
            }
        }
        let p1 = small_pts[0];
        let p2 = small_pts[1];
        let q = curve.add(p1, p2);
        let (x1, x2, xq) = match (p1, p2, q) {
            (Point::Affine(a, _), Point::Affine(b, _), Point::Affine(c, _)) => (a, b, c),
            _ => panic!("expected affine"),
        };
        let x_cap = (x1.max(x2) + 1) as u128;
        let x0 = (x_cap / 2) as u64;
        let x_eff = (x_cap / 2) + 1;
        let poly = build_s3_direct_poly(curve.p, curve.a, curve.b, xq);
        let shifted = poly.shift_mod_p(x0, x0, curve.p);
        let mut lat = build_rectangular_bideg2_lattice(&shifted, curve.p, x_eff, x_eff, 2, 1);
        lll_reduce(&mut lat.basis, 0.99);
        let (ratio1, ok1) = howgrave_graham_norm_check(&lat.basis[0], curve.p, 2);
        assert!(ok1 && ratio1 < 1.0, "direct HG ratio was {ratio1}");
        let h1 = row_to_bivpoly(&lat, &lat.basis[0]);
        let h2 = row_to_bivpoly(&lat, &lat.basis[1]);
        let x1p = BigInt::from_i128((x1 as i128) - (x0 as i128));
        let x2p = BigInt::from_i128((x2 as i128) - (x0 as i128));
        assert!(h1.eval_exact(&x1p, &x2p).is_zero());
        assert!(h2.eval_exact(&x1p, &x2p).is_zero());
    }

    #[test]
    fn test_deg2_calibration_beta_021() {
        let mut rng = SplitMix64::new(55555);
        let p = 4_294_967_291u64; // 32-bit prime
        let x_bound = ((p as f64).powf(0.21)).floor() as u64;
        let x_star = rng.gen_range(2, x_bound);
        let y_star = rng.gen_range(2, x_bound);
        let poly = build_deg2_planted_poly(p, x_star, y_star, &mut rng);
        let x0 = x_bound / 2;
        let x_eff = ((x_bound / 2) + 1) as u128;
        let shifted = poly.shift_mod_p(x0, x0, p);
        let mut lat = build_triangular_deg2_lattice(&shifted, p, x_eff, x_eff, 4, 2);
        lll_reduce(&mut lat.basis, 0.99);
        let (ratio1, ok1) = howgrave_graham_norm_check(&lat.basis[0], p, 4);
        assert!(ok1 && ratio1 < 1.0, "deg2 ratio at 0.21 was {ratio1}");
        let polys: Vec<_> = lat
            .basis
            .iter()
            .take(8)
            .map(|r| row_to_bivpoly(&lat, r))
            .collect();
        let (roots, _, _) =
            extract_integer_roots_resultant(&polys, x_eff as i128, x_eff as i128, &mut rng);
        assert!(
            roots.contains(&(
                (x_star as i128) - (x0 as i128),
                (y_star as i128) - (x0 as i128)
            )),
            "failed deg2 calibration recovery at beta=0.21"
        );
    }

    #[test]
    fn test_pollard_rho_w16_exact_verify() {
        let mut rng = SplitMix64::new(77777);
        let curve = sample_prime_order_curve(16, &mut rng, 0, 0);
        let k_secret = rng.gen_range(2, curve.order - 1);
        let q = curve.scalar_mul(k_secret, curve.g);
        let res = solve_pollard_rho_w16(&curve, q, &mut rng);
        assert!(res.verified);
        assert_eq!(res.recovered_k, k_secret);
        assert!(res.peak_bytes < 2048);
    }
}
