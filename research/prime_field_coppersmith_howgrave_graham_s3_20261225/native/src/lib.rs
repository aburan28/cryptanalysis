#![forbid(unsafe_code)]

pub mod bigint;
pub mod coppersmith;
pub mod ec;
pub mod lll;
pub mod panels;
pub mod roots;

#[cfg(test)]
mod tests {
    use super::bigint::{BigInt, hg_certified_exact};
    use super::coppersmith::{
        run_bivar_s3_coppersmith, solve_rsa_e3_coppersmith, solve_rsa_partial_p_coppersmith,
    };
    use super::ec::{SplitMix64, add_mod, pollard_rho_w16_neg, pow_mod, sample_prime_order_curve};
    use super::roots::{eval_univariate_bigint, find_int_roots_univariate};

    #[test]
    fn test_bigint_arithmetic_and_hg_cert() {
        let a = BigInt::from_i64(-123_456_789);
        let b = BigInt::from_i64(987_654_321);
        assert_eq!(a.add(&b), BigInt::from_i64(864_197_532));
        let p = a.mul(&b);
        assert_eq!(p, BigInt::from_i128(-123_456_789i128 * 987_654_321i128));
        assert_eq!(p.div_exact_u64(123_456_789), BigInt::from_i64(-987_654_321));
        let v = vec![BigInt::from_i64(3), BigInt::from_i64(-4)];
        // ||v||^2 = 25, w = 2 -> 50 < 100 = 10^2
        assert!(hg_certified_exact(&v, &BigInt::from_i64(10), 2));
        assert!(!hg_certified_exact(&v, &BigInt::from_i64(7), 2));
    }

    #[test]
    fn test_univariate_root_finder() {
        // (x - 17)(x + 23)(x - 500) = x^3 - 494 x^2 - 3391 x + 195500
        let h = vec![
            BigInt::from_i64(195_500),
            BigInt::from_i64(-3_391),
            BigInt::from_i64(-494),
            BigInt::from_i64(1),
        ];
        assert!(eval_univariate_bigint(&h, 17).is_zero());
        assert!(eval_univariate_bigint(&h, -23).is_zero());
        assert!(eval_univariate_bigint(&h, 500).is_zero());
        let roots = find_int_roots_univariate(&h, 1000);
        assert_eq!(roots, vec![-23, 17, 500]);
    }

    #[test]
    fn test_rsa_e3_and_partial_p_coppersmith() {
        let p = 167_772_161u64;
        let q = 134_217_757u64;
        let m = p * q;
        let x1 = (m as f64).powf(0.22).floor() as u64;
        let x0 = x1 * 7 / 10;
        let m0 = (m / 5) & !((1u64 << (64 - x1.leading_zeros())) - 1);
        let c = pow_mod(add_mod(m0, x0, m), 3, m);
        let r1 = solve_rsa_e3_coppersmith(m, m0, c, x1, x0, 3, 2, 0.99, 20_000);
        assert!(r1.verified);
        assert!(r1.hg_certified);
        assert!(r1.h_vanishes_over_z);
        assert!(!r1.lll.hit_max_swaps);

        let x2 = (m as f64).powf(0.20).floor() as u64;
        let x0_p = p % x2;
        let p0 = p - x0_p;
        let r2 = solve_rsa_partial_p_coppersmith(m, p, q, p0, x2, 6, 6, 0.99, 20_000);
        assert!(r2.verified);
        assert!(r2.hg_certified);
        assert!(r2.h_vanishes_over_z);
        assert!(!r2.lll.hit_max_swaps);
    }

    #[test]
    fn test_planted_bivar_s3_coppersmith_and_cold_breakdown() {
        let mut rng = SplitMix64::new(1234567);
        let curve = sample_prime_order_curve(&mut rng, 32, Some((7, 2)));
        let x_bound = (curve.p as f64).powf(0.10).floor() as u64;
        let mut pts = Vec::new();
        for x in 1..x_bound {
            if let Some(pt) = curve.lift_x(x) {
                pts.push((x, pt));
            }
        }
        let (x1, p1) = pts[0];
        let (x2, p2) = pts[1];
        let q = curve.add(p1, p2);
        let res = run_bivar_s3_coppersmith(&curve, q, x_bound, Some((x1, x2)), true, 0.99, 20_000);
        assert!(res.hg_cert_1);
        assert!(res.hg_cert_2);
        assert!(res.h1_vanishes_planted);
        assert!(res.h2_vanishes_planted);
        assert!(res.verified_ec);
        assert_eq!(res.recovered_pair, Some((x1, x2)));

        // Cold beta=0.50 must fail Howgrave-Graham
        let q_cold = curve.mul_scalar(curve.g, 123_456_789 % curve.n);
        let x50 = (curve.p as f64).powf(0.50).ceil() as u64;
        let cold = run_bivar_s3_coppersmith(&curve, q_cold, x50, None, true, 0.99, 20_000);
        assert!(!cold.hg_cert_1);
        assert!(!cold.verified_ec);
    }

    #[test]
    fn test_pollard_rho_w16_neg_exact() {
        let mut rng = SplitMix64::new(777);
        let curve = sample_prime_order_curve(&mut rng, 14, None);
        let k = 12345 % (curve.n - 2) + 1;
        let q = curve.mul_scalar(curve.g, k);
        let rr = pollard_rho_w16_neg(&curve, q, 999);
        assert!(rr.verified);
        assert_eq!(rr.k_rec, k);
        assert!(rr.peak_bytes < 2048);
    }
}
