#![forbid(unsafe_code)]

pub mod ec;
pub mod fp;
pub mod msolve_panel;
pub mod rng;
pub mod solvers;
pub mod velu;

#[cfg(test)]
mod tests {
    use crate::ec::gen_prime_order_curve_splitting;
    use crate::fp::FieldCost;
    use crate::rng::SplitMix64;
    use crate::solvers::{k_curve_union_ic_solve, pollard_rho_w16_brent, UnionFactorBase};
    use crate::velu::{
        build_isogeny_neighborhood, eval_chains_x_batched_charged, find_dual_isogeny,
        find_velu_isogenies,
    };

    #[test]
    fn test_velu_deg_3_5_7_homomorphism_and_dual() {
        let mut rng = SplitMix64::new(123456789);
        let e0 = gen_prime_order_curve_splitting(12, &[3, 5, 7], &mut rng);
        let g0 = e0.find_generator();

        for &ell in &[3u64, 5, 7] {
            let isos = find_velu_isogenies(&e0, ell, &mut rng);
            assert!(!isos.is_empty(), "expected F_p-rational {ell}-isogeny");
            let st = &isos[0];
            let dual = find_dual_isogeny(st, g0, &mut rng);
            for _ in 0..32 {
                let k1 = rng.gen_nonzero(e0.n);
                let k2 = rng.gen_nonzero(e0.n);
                let p1 = e0.scalar_mul(k1, g0);
                let p2 = e0.scalar_mul(k2, g0);
                let q1 = st.eval(p1);
                let q2 = st.eval(p2);
                assert!(st.codomain.is_on_curve(q1));
                assert!(st.codomain.is_on_curve(q2));
                assert_eq!(st.eval(e0.add(p1, p2)), st.codomain.add(q1, q2));
                assert_eq!(dual.eval(q1), e0.scalar_mul(ell, p1));
            }
        }
    }

    #[test]
    fn test_neighborhood_and_batched_x_eval_parity() {
        let mut rng = SplitMix64::new(987654321);
        let e0 = gen_prime_order_curve_splitting(12, &[3, 5, 7], &mut rng);
        let g0 = e0.find_generator();
        let nb = build_isogeny_neighborhood(e0, g0, 8, &[3, 5, 7], &mut rng)
            .expect("expected 8 distinct isogenous neighbors");
        assert_eq!(nb.len(), 8);

        let pt = e0.scalar_mul(42, g0);
        let non_id: Vec<&_> = nb[1..].iter().collect();
        let mut batch_cost = FieldCost::default();
        let batched_xs = eval_chains_x_batched_charged(&non_id, pt.x, e0.p, &mut batch_cost);
        for (i, ch) in nb[1..].iter().enumerate() {
            let full = ch.eval(pt);
            assert_eq!(batched_xs[i], Some(full.x));
            assert_eq!(ch.eval_inverse(full), pt);
        }
        assert!(batch_cost.fmul > 0 && batch_cost.finv > 0);
    }

    #[test]
    fn test_rho_and_k_curve_union_ic_solvers() {
        let mut rng = SplitMix64::new(20261225);
        let e0 = gen_prime_order_curve_splitting(12, &[3, 5, 7], &mut rng);
        let g0 = e0.find_generator();
        let nb = build_isogeny_neighborhood(e0, g0, 8, &[3, 5, 7], &mut rng).unwrap();
        let pts = e0.enumerate_canonical_pairs();

        let k_secret = rng.gen_nonzero(e0.n);
        let q = e0.scalar_mul(k_secret, g0);

        let rho = pollard_rho_w16_brent(&e0, g0, q, 16, &mut rng);
        assert!(rho.verified && rho.k_recovered == k_secret);

        let fb1 = UnionFactorBase::build(&pts, &nb, 1, 32);
        let res1 = k_curve_union_ic_solve(&e0, &nb, &fb1, g0, q, 8, &mut rng);
        assert!(res1.verified && res1.k_recovered == k_secret);

        let fb4 = UnionFactorBase::build(&pts, &nb, 4, 8);
        let res4 = k_curve_union_ic_solve(&e0, &nb, &fb4, g0, q, 8, &mut rng);
        assert!(res4.verified && res4.k_recovered == k_secret);
        assert!(res4.cost_unbatched.ops30(30) > res1.cost_unbatched.ops30(30));
    }
}
