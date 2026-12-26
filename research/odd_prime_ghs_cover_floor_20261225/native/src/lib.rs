#![forbid(unsafe_code)]

pub mod census;
pub mod cost;
pub mod field;
pub mod isogeny;
pub mod spectrum;

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_f2_factorizations_and_orders() {
        assert_eq!(spectrum::ord2_mod(3), 2);
        assert_eq!(spectrum::ord2_mod(5), 4);
        assert_eq!(spectrum::ord2_mod(7), 3);
        assert_eq!(spectrum::ord2_mod(11), 10);

        let f7 = spectrum::factor_xn_sub_1_f2(7);
        assert_eq!(f7, vec![0b11, 0b1011, 0b1101]);

        let s3 = spectrum::compute_prime_n_spectrum(3);
        assert_eq!(s3.divisor_degrees, vec![0, 1, 2, 3]);
        assert_eq!(s3.types[0].floor, 3);
        assert_eq!(s3.non_x_line_split_t_floor, 3);

        let s5 = spectrum::compute_prime_n_spectrum(5);
        assert_eq!(s5.divisor_degrees, vec![0, 1, 4, 5]);
        assert_eq!(s5.types[0].floor, 5);
        assert_eq!(s5.types[1].floor, 25);
        assert_eq!(s5.types[2].floor, 33);
        assert_eq!(s5.non_x_line_split_t_floor, 25);

        let s7 = spectrum::compute_prime_n_spectrum(7);
        assert_eq!(s7.divisor_degrees, vec![0, 1, 3, 4, 6, 7]);
        assert_eq!(s7.types[0].floor, 7);
        assert_eq!(s7.types[0].floor_m_r, vec![(3, 7)]);
        assert_eq!(s7.types[1].floor, 161);
        assert_eq!(s7.types[2].genera, vec![193, 577, 769]);
        assert_eq!(s7.non_x_line_split_t_floor, 161);

        let s11 = spectrum::compute_prime_n_spectrum(11);
        assert_eq!(s11.divisor_degrees, vec![0, 1, 10, 11]);
        assert_eq!(s11.types[0].floor, 1793);
        assert_eq!(s11.types[0].floor_m_r, vec![(10, 11)]);
        assert_eq!(s11.non_x_line_split_t_floor, 4609);
    }

    #[test]
    fn test_char2_control_l1_l2() {
        let r1 = spectrum::run_char2_control(1);
        assert!(r1.matches_prediction);
        assert_eq!(r1.ord_lcm_mismatches, 0);
        let r2 = spectrum::run_char2_control(2);
        assert!(r2.matches_prediction);
        assert_eq!(r2.ord_lcm_mismatches, 0);
    }

    #[test]
    fn test_fast_matches_bruteforce_n3_q3() {
        let r3 = census::run_regression_field(3, 3);
        assert_eq!(r3.classes_checked, 56);
        assert_eq!(r3.min_g_mismatches, 0);
        assert_eq!(r3.m1_mismatches, 0);
        assert_eq!(r3.floor_violations, 0);
        assert_eq!(r3.nonsplit_4div_errors, 0);
        assert_eq!(r3.non4div_floor_hits, 0);
    }

    #[test]
    fn test_construct_n7_q3_exact_147_of_365() {
        let row = census::construct_n7_small(3);
        assert_eq!(row.x_orbit_reps, 91);
        assert_eq!(row.total_configs, 91 * 14);
        assert_eq!(row.configs_m3_r7, 91 * 14);
        assert_eq!(row.configs_other, 0);
        assert_eq!(row.configs_hyperelliptic, 0);
        assert_eq!(row.j_genus7, 147);
        assert_eq!(row.j_split, 365);
    }

    #[test]
    fn test_poly_field_11_arithmetic_and_cubic_roots() {
        let f = field::PolyField7::build(11);
        let a = f.decode(123456);
        let b = f.decode(654321);
        let ainv = f.inv(a);
        assert_eq!(f.mul(a, ainv), field::PolyField7::ONE);
        let prod = f.mul(a, b);
        assert_eq!(f.div(prod, a), b);
        // Frob^7 == identity
        let mut cur = a;
        for _ in 0..7 {
            cur = f.frob(cur);
        }
        assert_eq!(cur, a);
        // x^3 - x = x(x-1)(x+1) has 3 roots
        assert_eq!(
            f.cubic_root_count(f.from_i64(-1), field::PolyField7::ZERO),
            3
        );
    }

    #[test]
    fn test_velu_odd_isogeny_preserves_order() {
        let f = field::SmallField::build(5, 3);
        let mut rng = field::Rng::new(42);
        let mut tested = 0;
        for a in 1..20 {
            for b in 1..20 {
                let c = census::Curve {
                    a2: 0,
                    a4: a,
                    a6: b,
                };
                if c.disc(&f) == 0 {
                    continue;
                }
                let ord = c.order(&f);
                if ord.is_multiple_of(3) {
                    let cof = ord / 3;
                    for _ in 0..20 {
                        let p = isogeny::random_point(&f, &c, &mut rng);
                        let q = isogeny::pt_mul(&f, &c, p, cof);
                        if q != isogeny::Point::Inf {
                            let c2 = isogeny::velu_odd_isogeny_codomain(&f, &c, q, 3);
                            assert_ne!(c2.disc(&f), 0);
                            assert_eq!(c2.order(&f), ord);
                            tested += 1;
                            break;
                        }
                    }
                }
                if tested >= 5 {
                    break;
                }
            }
            if tested >= 5 {
                break;
            }
        }
        assert!(tested >= 5);
    }
}
