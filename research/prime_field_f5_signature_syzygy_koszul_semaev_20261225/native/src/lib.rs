#![forbid(unsafe_code)]

pub mod ec;
pub mod field;
pub mod panels;
pub mod poly;

#[cfg(test)]
mod tests {
    use crate::ec::{
        eval_s4_fp3, factor_base_vanishing, gen_curve_fp3, gen_prime_order_curve_fp,
        pollard_rho_neg_w16_fp, pollard_rho_neg_w16_fp3, semaev_s3_2var, semaev_s3_3var,
        semaev_s3_sym_2var, semaev_s3_sym_3var, vieta_fb_ideal_2var, weil_descent_s3_sym_fp2,
        weil_descent_s3_sym_fp3_2var, weil_descent_s3_sym_fp3_3var, PointFp, S4SymInterpolator,
    };
    use crate::field::{add_mod, mul_mod, Fp2, Fp3, Fp3Ctx, OpCounter, SplitMix64, UniPoly};
    use crate::poly::{
        buchberger_gb, extract_fp_roots_from_gb, f5_gb, froberg_bardet_semi_regular,
        macaulay_homogeneous_hf, Mon, MonomialOrder, Poly,
    };

    fn rand_dense_poly(
        nvars: usize,
        deg: u16,
        p: u64,
        order: MonomialOrder,
        rng: &mut SplitMix64,
    ) -> Poly {
        let mut terms = Vec::new();
        for d in 0..=deg {
            let mons = crate::poly::monomials_of_exact_deg(nvars, d as usize);
            for m in mons {
                let c = 1 + rng.gen_range(p - 1);
                terms.push((m, c));
            }
        }
        Poly::from_terms(terms, p, order)
    }

    #[test]
    fn f5_vs_buchberger_regular_and_degenerate_parity() {
        let p = 10007u64;
        let order = MonomialOrder::Grevlex;
        let mut rng = SplitMix64::new(0x1234_5678);

        // Regular quadratic m=3
        let f0 = rand_dense_poly(3, 2, p, order, &mut rng);
        let f1 = rand_dense_poly(3, 2, p, order, &mut rng);
        let f2 = rand_dense_poly(3, 2, p, order, &mut rng);
        let gens = vec![f0.clone(), f1.clone(), f2.clone()];

        let gb_b = buchberger_gb(&gens, p, order);
        let gb_f5 = f5_gb(&gens, p, order);
        assert_eq!(gb_b.basis, gb_f5.basis, "F5 reduced GB must match Buchberger");
        assert_eq!(gb_f5.zero_reductions, 0, "Regular sequence must have 0 F5 zero reductions");
        assert!(gb_b.zero_reductions >= 5, "Buchberger must hit Koszul zero reductions");

        // Degenerate system: f3 = 3*f0 + 7*f1
        let mut ops = OpCounter::default();
        let f3 = f0
            .mul_term(3, Mon::ONE, p, &mut ops)
            .add(&f1.mul_term(7, Mon::ONE, p, &mut ops), p, order);
        let deg_gens = vec![f0, f1, f3, f2];
        let gb_b2 = buchberger_gb(&deg_gens, p, order);
        let gb_f52 = f5_gb(&deg_gens, p, order);
        assert_eq!(gb_b2.basis, gb_f52.basis, "Degenerate F5 reduced GB must match Buchberger");
    }

    #[test]
    fn semaev_s3_symmetric_identity_and_froberg_bardet_match() {
        let mut rng = SplitMix64::new(0x9988_7766);
        let curve = gen_prime_order_curve_fp(13, &mut rng);
        let p = curve.p;
        let mut ops = OpCounter::default();
        let p1 = curve.mul_scalar(curve.gen, 11, &mut ops);
        let p2 = curve.mul_scalar(curve.gen, 29, &mut ops);
        let p3 = curve.neg(curve.add(p1, p2, &mut ops));
        let (PointFp::Aff(x1, _), PointFp::Aff(x2, _), PointFp::Aff(x3, _)) = (p1, p2, p3) else {
            panic!("expected affine points");
        };

        let s3_2 = semaev_s3_2var(curve.a, curve.b, x3, p, MonomialOrder::Grevlex);
        assert_eq!(s3_2.eval(&[x1, x2], p), 0);

        let e1_2 = add_mod(x1, x2, p);
        let e2_2 = mul_mod(x1, x2, p);
        let s3_sym2 = semaev_s3_sym_2var(curve.a, curve.b, x3, p, MonomialOrder::Grevlex);
        assert_eq!(s3_sym2.eval(&[e1_2, e2_2], p), 0);

        let s3_3 = semaev_s3_3var(curve.a, curve.b, p, MonomialOrder::Grevlex);
        let s3_sym3 = semaev_s3_sym_3var(curve.a, curve.b, p, MonomialOrder::Grevlex);
        let e1_3 = add_mod(add_mod(x1, x2, p), x3, p);
        let e2_3 = add_mod(
            add_mod(mul_mod(x1, x2, p), mul_mod(x1, x3, p), p),
            mul_mod(x2, x3, p),
            p,
        );
        let e3_3 = mul_mod(mul_mod(x1, x2, p), x3, p);
        assert_eq!(s3_3.eval(&[x1, x2, x3], p), 0);
        assert_eq!(s3_sym3.eval(&[e1_3, e2_3, e3_3], p), 0);

        // Check Froberg-Bardet exact match for raw (4, 6, 6) and symmetric (2, 5, 5)
        let fb_xs = vec![x1, x2, 5, 17, 43, 99];
        let pb1 = factor_base_vanishing(&fb_xs, 0, p, MonomialOrder::Grevlex);
        let pb2 = factor_base_vanishing(&fb_xs, 1, p, MonomialOrder::Grevlex);
        let raw_sys = vec![pb1, pb2, s3_2];
        let mac_raw = macaulay_homogeneous_hf(&raw_sys, 2, p, 9, &mut ops);
        let (_, d_sr_raw) = froberg_bardet_semi_regular(&[6, 6, 4], 2, 9);
        assert_eq!(mac_raw.d_reg, Some(7));
        assert_eq!(mac_raw.d_reg, d_sr_raw);

        let (r1, r0) = vieta_fb_ideal_2var(&fb_xs, p, MonomialOrder::Grevlex);
        assert_eq!(r1.eval(&[e1_2, e2_2], p), 0);
        assert_eq!(r0.eval(&[e1_2, e2_2], p), 0);
        let sym_sys = vec![s3_sym2, r1, r0];
        let mac_sym = macaulay_homogeneous_hf(&sym_sys, 2, p, 9, &mut ops);
        let (_, d_sr_sym) = froberg_bardet_semi_regular(&[2, 5, 5], 2, 9);
        assert_eq!(mac_sym.d_reg, Some(5));
        assert_eq!(mac_sym.d_reg, d_sr_sym);
    }

    #[test]
    fn weil_descent_fp2_fp3_and_s4_interpolator_exact() {
        let p = 31u64;
        let order = MonomialOrder::Grevlex;
        let mut ops = OpCounter::default();

        // F_{p^2} S_3^sym(e1, e2; xQ): d_reg == 3 <= 4
        let (sys2, _) = weil_descent_s3_sym_fp2(
            Fp2 { c0: 3, c1: 5 },
            Fp2 { c0: 7, c1: 11 },
            Fp2 { c0: 2, c1: 13 },
            p,
            order,
        );
        let mac2 = macaulay_homogeneous_hf(&sys2, 2, p, 5, &mut ops);
        assert_eq!(mac2.d_reg, Some(3));
        let gb2 = f5_gb(&sys2, p, order);
        assert_eq!(gb2.zero_reductions, 0);

        // F_{p^3} S_3^sym(e1, e2; xQ): d_reg == 2 <= 4
        let ctx = Fp3Ctx::new(p);
        let a = Fp3 { c0: 2, c1: 3, c2: 5 };
        let b = Fp3 { c0: 7, c1: 11, c2: 13 };
        let xq = Fp3 { c0: 4, c1: 9, c2: 17 };
        let sys3_2 = weil_descent_s3_sym_fp3_2var(&ctx, a, b, xq, order);
        let mac3 = macaulay_homogeneous_hf(&sys3_2, 2, p, 5, &mut ops);
        assert_eq!(mac3.d_reg, Some(2));

        let sys3_3 = weil_descent_s3_sym_fp3_3var(&ctx, a, b, order);
        let gb3_3 = f5_gb(&sys3_3, p, order);
        let gb3_3_b = buchberger_gb(&sys3_3, p, order);
        assert_eq!(gb3_3.basis, gb3_3_b.basis);

        // S_4^sym interpolator exactness check
        let interp = S4SymInterpolator::new(p);
        let sys4 = interp.build_fp3_system(&ctx, a, b, xq, order, &mut ops);
        let (x1, x2, x3) = (5u64, 12u64, 27u64);
        let e1 = (x1 + x2 + x3) % p;
        let e2 = (x1 * x2 + x1 * x3 + x2 * x3) % p;
        let e3 = (x1 * x2 * x3) % p;
        let direct = eval_s4_fp3(&ctx, a, b, [x1, x2, x3], xq, &mut ops);
        assert_eq!(sys4[0].eval(&[e1, e2, e3], p), direct.c0);
        assert_eq!(sys4[1].eval(&[e1, e2, e3], p), direct.c1);
        assert_eq!(sys4[2].eval(&[e1, e2, e3], p), direct.c2);
    }

    #[test]
    fn root_extraction_and_rho_verify_exact() {
        let mut rng = SplitMix64::new(0xdead_beef);
        let curve = gen_prime_order_curve_fp(12, &mut rng);
        let mut ops = OpCounter::default();
        let secret = 1234 % (curve.order - 1) + 1;
        let target = curve.mul_scalar(curve.gen, secret, &mut ops);
        let res = pollard_rho_neg_w16_fp(&curve, target, 0x5555);
        assert!(res.verified);
        assert_eq!(res.recovered_k, secret);

        // Also test F_{p^3} curve and rho
        let c3 = gen_curve_fp3(13, &mut rng);
        let s3 = 777 % (c3.sub_order - 1) + 1;
        let t3 = c3.mul_scalar(c3.gen, s3, &mut ops);
        let r3 = pollard_rho_neg_w16_fp3(&c3, t3, 0x6666);
        assert!(r3.verified);
        assert_eq!(r3.recovered_k, s3);

        // Test univariate Cantor-Zassenhaus & GB root extraction
        let p = 10007u64;
        let up = UniPoly::from_coeffs(vec![(p - 6) % p, 11, (p - 6) % p, 1], p); // (t-1)(t-2)(t-3)
        let rts = up.distinct_fp_roots(p, &mut ops);
        assert_eq!(rts, vec![1, 2, 3]);

        let order = MonomialOrder::Grevlex;
        let g1 = Poly::from_terms(
            vec![(Mon::var(0).mul(&Mon::var(0)), 1), (Mon::ONE, p - 4)],
            p,
            order,
        );
        let g2 = Poly::from_terms(
            vec![(Mon::var(1), 1), (Mon::var(0), p - 1), (Mon::ONE, p - 3)],
            p,
            order,
        );
        let gb = f5_gb(&[g1.clone(), g2.clone()], p, order);
        let sols = extract_fp_roots_from_gb(&gb.basis, &[g1, g2], 2, p, order, &mut ops);
        assert_eq!(sols, vec![vec![2, 5], vec![10005, 1]]);
    }
}
