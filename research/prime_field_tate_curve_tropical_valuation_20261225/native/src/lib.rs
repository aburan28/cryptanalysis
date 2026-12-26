#![forbid(unsafe_code)]

pub mod field;
pub mod panel1_singular;
pub mod panel2_tate;
pub mod panel3_cold;

#[cfg(test)]
mod tests {
    use super::field::{crt_pair, legendre, mod_add, mod_mul, OpCounter, Rng};
    use super::panel1_singular::{
        find_subgroup_generator_fpstar, gen_prime_with_large_subgroup, CuspCurve, CuspPoint,
        NodeCurve, NodePoint,
    };
    use super::panel2_tate::{Qp, TateCurve};
    use super::panel3_cold::{count_points_bsgs, gen_cold_prime_order_curve, SplitMultLift};

    #[test]
    fn test_cusp_homomorphism_and_o1_dlp() {
        let curve = CuspCurve { p: 65537 };
        let mut ops = OpCounter::default();
        for u in 1..25u64 {
            for v in 1..25u64 {
                let pu = curve.phi_inv(u);
                let pv = curve.phi_inv(v);
                assert!(curve.is_on_nonsingular(pu) && curve.is_on_nonsingular(pv));
                let sum = curve.add(pu, pv, &mut ops);
                assert_eq!(curve.phi(sum, &mut ops), (u + v) % curve.p);
            }
        }
        let g = curve.phi_inv(7);
        let q = curve.scalar_mul(g, 12345);
        let (k_o1, ops_o1, _) = curve.solve_dlp_o1(g, q);
        assert_eq!(k_o1, 12345);
        assert_eq!(ops_o1.invs, 1);
        assert_eq!(curve.scalar_mul(g, k_o1), q);
        let (k_rho, _, _) = curve.solve_dlp_rho(g, q, 42);
        assert_eq!(k_rho, 12345);
        assert_eq!(curve.scalar_mul(curve.neg(g), 1), curve.phi_inv(curve.p - 7));
        assert_eq!(curve.add(g, curve.neg(g), &mut ops), CuspPoint::Inf);
    }

    #[test]
    fn test_node_homomorphism_and_fpstar_ic_dlp() {
        let mut rng = Rng::new(999);
        let (p, ell) = gen_prime_with_large_subgroup(&mut rng, 18, &[]);
        let curve = NodeCurve::new(p, 3, ell);
        let mut ops = OpCounter::default();
        for u in 2..20u64 {
            for v in 2..20u64 {
                let pu = curve.psi_inv(u);
                let pv = curve.psi_inv(v);
                assert!(curve.is_on_nonsingular(pu) && curve.is_on_nonsingular(pv));
                let sum = curve.add(pu, pv, &mut ops);
                assert_eq!(curve.psi(sum, &mut ops), mod_mul(u, v, p));
            }
        }
        let g_val = find_subgroup_generator_fpstar(p, ell, &mut rng);
        let g_pt = curve.psi_inv(g_val);
        let k_true = 1 + rng.gen_range(ell - 1);
        let q_pt = curve.scalar_mul(g_pt, k_true);
        let (k_ic, _, _, _, _) = curve.solve_dlp_fpstar_ic(g_pt, q_pt, 101);
        assert_eq!(k_ic, k_true);
        let (k_rho, _, _) = curve.solve_dlp_rho(g_pt, q_pt, 202);
        assert_eq!(k_rho, k_true);
        assert_eq!(curve.add(g_pt, curve.neg(g_pt), &mut ops), NodePoint::Inf);
    }

    #[test]
    fn test_tate_curve_exact_uniformization_and_neron_component() {
        for &ell in &[5u64, 7, 11] {
            for &n in &[2u32, 3, 4, 5] {
                let tc = TateCurve::new(ell, n, 2);
                assert_eq!(tc.delta_weierstrass, tc.delta_product);
                assert_eq!(tc.ctx.val(tc.delta_weierstrass), n);
                for v in 0..n {
                    let unit = if v == 0 { 2 } else { 3 };
                    let u = Qp::from_val_unit(&tc.ctx, v as i32, unit);
                    let pt = tc.uniformize(u);
                    assert!(tc.satisfies_curve_eq(pt, tc.ctx.k as i32));
                    assert_eq!(tc.neron_component(pt), v);
                }
                let u1 = Qp::from_val_unit(&tc.ctx, 1, 2);
                let u2 = Qp::from_val_unit(&tc.ctx, (n - 1) as i32, 3);
                let p1 = tc.uniformize(u1);
                let p2 = tc.uniformize(u2);
                let p_sum = tc.add(p1, p2);
                let p_prod = tc.uniformize(u1.mul(u2, &tc.ctx));
                assert!(tc.points_eq(p_sum, p_prod, (tc.ctx.k as i32) - 2));
                assert_eq!(tc.neron_component(p_sum), 0);
            }
        }
    }

    #[test]
    fn test_cold_curve_bsgs_parity_crt_lift_and_s3() {
        let mut rng = Rng::new(777);
        let curve = gen_cold_prime_order_curve(&mut rng, 12, &[]);
        // Cross-check exact Legendre sum vs BSGS
        let mut leg_sum = (curve.p as i64) + 1;
        for x in 0..curve.p {
            let rhs = mod_add(
                mod_add(
                    mod_mul(mod_mul(x, x, curve.p), x, curve.p),
                    mod_mul(curve.a, x, curve.p),
                    curve.p,
                ),
                curve.b,
                curve.p,
            );
            leg_sum += legendre(rhs, curve.p) as i64;
        }
        assert_eq!(leg_sum as u64, curve.order);
        assert_eq!(count_points_bsgs(curve.p, curve.a, curve.b, &mut rng), curve.order);

        // Verify CRT pair bijection
        let x = crt_pair(17, 97, 31, 125).unwrap();
        assert_eq!(x % 97, 17);
        assert_eq!(x % 125, 31);

        // Verify split-multiplicative bad-prime lift
        let lift = SplitMultLift::construct(&curve, 5, 3);
        assert_eq!(lift.delta_val_ell, 3);
        assert_eq!(lift.c4_val_ell, 0);

        // Verify S_3(x1, x2, x3) == 0 on true P1 + P2 = P3 and trop(S_3)(0,0,0) has >= 6 zero terms
        let g = curve.random_point(&mut rng);
        let p1 = curve.scalar_mul(g, 11);
        let p2 = curve.scalar_mul(g, 29);
        let mut ops = OpCounter::default();
        let p3 = curve.add(p1, p2, &mut ops);
        if let (
            super::panel3_cold::EcPoint::Affine(x1, _),
            super::panel3_cold::EcPoint::Affine(x2, _),
            super::panel3_cold::EcPoint::Affine(x3, _),
        ) = (p1, p2, p3)
        {
            assert_eq!(curve.semaev_s3(x1, x2, x3, &mut ops), 0);
            let (mv, cnt, on_trop) = curve.trop_s3(x1, x2, x3);
            assert_eq!(mv, 0);
            assert!(cnt >= 6);
            assert!(on_trop);
        }

        // Verify both cold DLP solvers recover exact k
        let k_true = 1 + rng.gen_range(curve.order - 1);
        let q = curve.scalar_mul(g, k_true);
        let (k_rho, _, _) = curve.solve_dlp_neg_rho(g, q, 333);
        assert_eq!(k_rho, k_true);
        let (k_s3, _, _, _, tc, tp, _) = curve.solve_dlp_tropical_s3_ic(g, q, 444);
        assert_eq!(k_s3, k_true);
        assert!(tc > 0 && tp == 0);
    }
}
