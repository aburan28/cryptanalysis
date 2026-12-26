#![forbid(unsafe_code)]

pub mod ec;
pub mod field;
pub mod panels;
pub mod poly;

#[cfg(test)]
mod tests {
    use crate::ec::{
        direct_s3_x2_roots, gen_cold_prime_curve_fp, gen_curve_fp3, pollard_rho_neg_w16_fp,
        pollard_rho_neg_w16_fp3, semaev_s3_poly_fp, PointFp, SemaevSlice,
    };
    use crate::field::{berlekamp_massey, mul_mod, Fp3Ctx, OpCounter, SplitMix64, UniPoly};
    use crate::poly::{
        buchberger_gb, build_mul_matrices, extract_roots_from_lex_gb, fglm_convert_and_solve,
        gen_regular_poly_with_root, sparse_wiedemann_rur, staircase_basis, verify_commutativity,
        verify_stickelberger_root, DenseSliceMulOps, Mon, MonomialOrder, Poly,
    };

    #[test]
    fn test_cantor_zassenhaus_and_berlekamp_massey() {
        let p = 65521u64;
        let roots = vec![3u64, 17, 1001, 4099, 50000];
        let mut ops = OpCounter::default();
        let f = UniPoly::from_roots(&roots, p, &mut ops);
        let found = f.distinct_fp_roots(p, &mut ops);
        assert_eq!(found, roots);

        // Linear recurrence with characteristic poly T^3 - 2 T^2 + 5 T - 7
        let mut seq = vec![1u64, 3, 11];
        for _ in 0..10 {
            let n = seq.len();
            let nxt = (2 * seq[n - 1] + (p - 5) * seq[n - 2] + 7 * seq[n - 3]) % p;
            seq.push(nxt);
        }
        let chi = berlekamp_massey(&seq, p, &mut ops);
        assert_eq!(chi.deg(), Some(3));
        assert_eq!(chi.coeff(0), p - 7);
        assert_eq!(chi.coeff(1), 5);
        assert_eq!(chi.coeff(2), p - 2);
        assert_eq!(chi.coeff(3), 1);
    }

    #[test]
    fn test_fglm_rur_commutativity_stickelberger_parity() {
        let p = 65521u64;
        let mut rng = SplitMix64::new(0x1234_5678_9abc_def0);
        let planted = vec![123u64, 456];
        let gens = vec![
            gen_regular_poly_with_root(2, 0, 2, &planted, p, MonomialOrder::Grevlex, &mut rng),
            gen_regular_poly_with_root(2, 1, 3, &planted, p, MonomialOrder::Grevlex, &mut rng),
        ];
        let mut ops = OpCounter::default();
        let gb_g = buchberger_gb(&gens, p, MonomialOrder::Grevlex, &mut ops);
        let basis = staircase_basis(&gb_g, 2, 32).expect("zero-dim");
        assert_eq!(basis.len(), 6);
        let mats = build_mul_matrices(&gb_g, &basis, 2, p, MonomialOrder::Grevlex, &mut ops);
        assert!(verify_commutativity(&mats, p));

        let fglm = fglm_convert_and_solve(&mats, 2, p, MonomialOrder::Lex, true);
        let rur = sparse_wiedemann_rur(&DenseSliceMulOps { mats: &mats, p }, p, 999);
        let gb_lex = buchberger_gb(&gens, p, MonomialOrder::Lex, &mut ops);
        let lex_roots = extract_roots_from_lex_gb(&gb_lex, 2, p, MonomialOrder::Lex, &mut ops);

        assert!(rur.separating_found);
        assert_eq!(fglm.roots, rur.roots);
        assert_eq!(fglm.roots, lex_roots);
        assert!(fglm.roots.contains(&planted));
        for r in &fglm.roots {
            assert!(verify_stickelberger_root(&mats, &basis, r, p));
        }
    }

    #[test]
    fn test_semaev_slice_exact_2b_and_sparse_dense_parity() {
        let mut rng = SplitMix64::new(0xfeed_face_81b0);
        let curve = gen_cold_prime_curve_fp(13, &mut rng);
        let mut ops = OpCounter::default();
        let PointFp::Aff(x_q, _) = curve.mul_scalar(curve.gen, 77, &mut ops) else {
            panic!();
        };
        let mut fb_xs = Vec::new();
        let mut cur = curve.gen;
        while fb_xs.len() < 6 {
            if let PointFp::Aff(x, _) = cur {
                if x != x_q && !fb_xs.contains(&x) {
                    fb_xs.push(x);
                }
            }
            cur = curve.add(cur, curve.gen, &mut ops);
        }
        let pb = UniPoly::from_roots(&fb_xs, curve.p, &mut ops);
        let slice = SemaevSlice::new(&curve, x_q, &pb, &mut ops).expect("slice");
        assert_eq!(slice.dim, 12);

        // Cross-check exact grevlex GB dimension
        let s3 = semaev_s3_poly_fp(&curve, x_q, MonomialOrder::Grevlex);
        let pb_mv = Poly::from_terms(
            pb.coeffs
                .iter()
                .enumerate()
                .filter(|&(_, &c)| c != 0)
                .map(|(i, &c)| (Mon { e: [i as u16, 0, 0] }, c))
                .collect(),
            curve.p,
            MonomialOrder::Grevlex,
        );
        let gb = buchberger_gb(&[s3, pb_mv], curve.p, MonomialOrder::Grevlex, &mut ops);
        let st = staircase_basis(&gb, 2, 32).expect("zero-dim");
        assert_eq!(st.len(), 12);

        let mats = slice.build_mul_matrices(&mut ops);
        assert!(verify_commutativity(&mats, curve.p));

        let fglm = fglm_convert_and_solve(&mats, 2, curve.p, MonomialOrder::Lex, true);
        let rur = sparse_wiedemann_rur(&slice, curve.p, 42);
        let mut direct_roots = Vec::new();
        for &x1 in &fb_xs {
            for x2 in direct_s3_x2_roots(&curve, x1, x_q, &mut ops) {
                direct_roots.push(vec![x1, x2]);
            }
        }
        direct_roots.sort();
        direct_roots.dedup();
        assert_eq!(fglm.roots, rur.roots);
        assert_eq!(fglm.roots, direct_roots);
    }

    #[test]
    fn test_fp3_arithmetic_and_rho_solves() {
        for &p in &[11u64, 13, 23, 29, 47] {
            let ctx = Fp3Ctx::new(p);
            let mut ops = OpCounter::default();
            let a = crate::field::Fp3 {
                c0: 2 % p,
                c1: 5 % p,
                c2: 7 % p,
            };
            let inv_a = ctx.inv(a, &mut ops).expect("invertible");
            assert_eq!(ctx.mul(a, inv_a, &mut ops), crate::field::Fp3::ONE);
            let sq = ctx.sqr(a, &mut ops);
            let sr = ctx.sqrt(sq, &mut ops).expect("square");
            assert_eq!(ctx.sqr(sr, &mut ops), sq);
        }
        let mut rng = SplitMix64::new(0x1122_3344_5566);
        let c_fp = gen_cold_prime_curve_fp(12, &mut rng);
        let mut ops = OpCounter::default();
        let k = 1 + rng.gen_range(c_fp.order - 2);
        let q = c_fp.mul_scalar(c_fp.gen, k, &mut ops);
        let r = pollard_rho_neg_w16_fp(&c_fp, q, 777);
        assert!(r.verified && r.recovered_k == k);

        let c_fp3 = gen_curve_fp3(11, &mut rng);
        let k3 = 1 + rng.gen_range(c_fp3.sub_order - 2);
        let q3 = c_fp3.mul_scalar(c_fp3.gen, k3, &mut ops);
        let r3 = pollard_rho_neg_w16_fp3(&c_fp3, q3, 888);
        assert!(r3.verified && r3.recovered_k == k3);
        assert_eq!(mul_mod(1, 1, 11), 1);
    }
}
