#![forbid(unsafe_code)]

pub mod curve;
pub mod field;
pub mod gaudry_s4;
pub mod panels;
pub mod solvers;

#[cfg(test)]
mod tests {
    use crate::curve::{
        count_points_fp_exhaustive, gen_prime_order_curve_for_p, weil_zeta_tower, CurveFp,
        CurveFp2, CurveFp3, CurveFp4, PtFp, PtFp2, PtFp3, PtFp4,
    };
    use crate::field::{
        add_mod, legendre, mul_mod, neg_mod, sqrt_mod, Fp2, Fp2Ctx, Fp3, Fp3Ctx, Fp4, Fp4Ctx,
        SplitMix64,
    };
    use crate::gaudry_s4::{
        charpoly_hessenberg, s4_sym_coeffs, solve_gaudry_s4_fp3, solve_s4_weil_descent_trial,
        MacaulayPlan, S4_MONS,
    };
    use crate::solvers::{
        eval_s3_fp, pollard_rho_w16_fp, pollard_rho_w16_fp2, pollard_rho_w16_fp3, solve_s3_ic_fp,
    };

    #[test]
    fn test_extension_towers_and_norm_square_parity() {
        for &p in &[11u64, 13, 17, 19, 23] {
            let ctx2 = Fp2Ctx::new(p);
            let ctx3 = Fp3Ctx::new(p);
            let ctx4 = Fp4Ctx::new(p);
            let mut rng = SplitMix64::new(0x1234_5678 ^ p);

            // Fp2: Frobenius^2 = id, inv, is_square parity vs z^((p^2-1)/2), sqrt^2 == z
            let e2 = ((p as u128) * (p as u128) - 1) / 2;
            for _ in 0..32 {
                let z = Fp2 {
                    c0: rng.gen_range(p),
                    c1: rng.gen_range(p),
                };
                assert_eq!(ctx2.frob(ctx2.frob(z)), z);
                assert_eq!(ctx2.frob(z), ctx2.pow(z, p as u128));
                if z != ctx2.zero() {
                    let iz = ctx2.inv(z).unwrap();
                    assert_eq!(ctx2.mul(z, iz), ctx2.one());
                    let euler_sq = ctx2.pow(z, e2) == ctx2.one();
                    assert_eq!(ctx2.is_square(z), euler_sq);
                    if euler_sq {
                        let r = ctx2.sqrt(z).unwrap();
                        assert_eq!(ctx2.mul(r, r), z);
                    }
                }
            }

            // Fp3: Frobenius^3 = id, norm == z * z^p * z^{p^2}, is_square parity vs z^((p^3-1)/2)
            let e3 = ((p as u128).pow(3) - 1) / 2;
            for _ in 0..32 {
                let z = Fp3 {
                    c: [rng.gen_range(p), rng.gen_range(p), rng.gen_range(p)],
                };
                let fz = ctx3.frob(z);
                assert_eq!(fz, ctx3.pow(z, p as u128));
                assert_eq!(ctx3.frob(ctx3.frob(fz)), z);
                let norm_direct = ctx3.mul(ctx3.mul(z, fz), ctx3.frob(fz));
                assert_eq!(norm_direct, ctx3.from_fp(ctx3.norm_to_fp(z)));
                if z != ctx3.zero() {
                    let iz = ctx3.inv(z).unwrap();
                    assert_eq!(ctx3.mul(z, iz), ctx3.one());
                    let euler_sq = ctx3.pow(z, e3) == ctx3.one();
                    assert_eq!(ctx3.is_square(z), euler_sq);
                    if euler_sq {
                        let r = ctx3.sqrt(z).unwrap();
                        assert_eq!(ctx3.mul(r, r), z);
                    }
                }
            }

            // Fp4: Frobenius^4 = id, sqrt^2 == z
            for _ in 0..16 {
                let z = Fp4 {
                    d0: Fp2 {
                        c0: rng.gen_range(p),
                        c1: rng.gen_range(p),
                    },
                    d1: Fp2 {
                        c0: rng.gen_range(p),
                        c1: rng.gen_range(p),
                    },
                };
                let f1 = ctx4.frob(z);
                assert_eq!(f1, ctx4.pow(z, p as u128));
                assert_eq!(ctx4.frob(ctx4.frob(ctx4.frob(f1))), z);
                if z != ctx4.zero() {
                    let iz = ctx4.inv(z).unwrap();
                    assert_eq!(ctx4.mul(z, iz), ctx4.one());
                    if ctx4.is_square(z) {
                        let r = ctx4.sqrt(z).unwrap();
                        assert_eq!(ctx4.mul(r, r), z);
                    }
                }
            }
        }
    }

    #[test]
    fn test_weil_zeta_exact_counts_and_divisibility() {
        let mut rng = SplitMix64::new(42);
        for &p in &[11u64, 13, 17, 19, 23] {
            let c = gen_prime_order_curve_for_p(p, &mut rng);
            assert_eq!(count_points_fp_exhaustive(p, c.a, c.b), c.order);
            let tower = weil_zeta_tower(p, c.trace, 6);
            assert_eq!(tower[1].1 as u64, c.order);
            for &(_, mn) in tower.iter().skip(1) {
                assert_eq!(mn % (c.order as i128), 0);
            }
            let c2 = CurveFp2::base_change(&c, Fp2Ctx::new(p));
            let c3 = CurveFp3::base_change(&c, Fp3Ctx::new(p));
            assert_eq!(c2.count_points_exhaustive(), tower[2].1 as u64);
            assert_eq!(c3.count_points_exhaustive(), tower[3].1 as u64);
        }
    }

    #[test]
    fn test_hessenberg_charpoly_cayley_hamilton() {
        let p = 17u64;
        let mut rng = SplitMix64::new(999);
        let n = 12usize;
        let mut mat = vec![vec![0u64; n]; n];
        for row in &mut mat {
            for cell in row.iter_mut() {
                *cell = rng.gen_range(p);
            }
        }
        let mut muls = 0u64;
        let chi = charpoly_hessenberg(&mat, p, &mut muls);
        assert_eq!(chi.len(), n + 1);
        assert_eq!(chi[n], 1);

        // Verify Cayley-Hamilton: chi(M) == 0
        let mat_mul = |a: &[Vec<u64>], b: &[Vec<u64>]| -> Vec<Vec<u64>> {
            let mut out = vec![vec![0u64; n]; n];
            for i in 0..n {
                for k in 0..n {
                    if a[i][k] == 0 {
                        continue;
                    }
                    for j in 0..n {
                        out[i][j] = add_mod(out[i][j], mul_mod(a[i][k], b[k][j], p), p);
                    }
                }
            }
            out
        };
        let mut acc = vec![vec![0u64; n]; n];
        let mut pow = vec![vec![0u64; n]; n];
        for (i, row) in pow.iter_mut().enumerate() {
            row[i] = 1;
        }
        for &c in &chi {
            for i in 0..n {
                for j in 0..n {
                    acc[i][j] = add_mod(acc[i][j], mul_mod(c, pow[i][j], p), p);
                }
            }
            pow = mat_mul(&pow, &mat);
        }
        for row in &acc {
            assert!(row.iter().all(|&v| v == 0));
        }
    }

    #[test]
    fn test_s4_vanishing_and_live_gaudry_diem_solve() {
        let p = 13u64;
        let mut rng = SplitMix64::new(20261225);
        let (curve, order) = CurveFp3::gen_native_prime_order(p, &mut rng);
        assert!(!curve.ctx.is_in_fp(curve.j_invariant().unwrap()));

        // Collect F_p-abscissa factor base points and check S_4(e1,e2,e3; x(P1+P2+P3)) == 0
        let mut fb = Vec::new();
        for x in 0..p {
            let xf = curve.ctx.from_fp(x);
            let rhs = curve.rhs(xf);
            if rhs.c != [0, 0, 0] {
                if let Some(y) = curve.ctx.sqrt(rhs) {
                    fb.push((x, PtFp3::Aff(xf, y)));
                }
            }
        }
        assert!(fb.len() >= 3);
        let r_pt = curve.add(curve.add(fb[0].1, fb[1].1), fb[2].1);
        let x_r = match r_pt {
            PtFp3::Aff(x, _) => x,
            PtFp3::Inf => panic!("unexpected Inf"),
        };
        let (x1, x2, x3) = (fb[0].0, fb[1].0, fb[2].0);
        let e1 = (x1 + x2 + x3) % p;
        let e2 = (x1 * x2 + x2 * x3 + x3 * x1) % p;
        let e3 = (x1 * x2 * x3) % p;

        let mut muls = 0u64;
        let coeffs = s4_sym_coeffs(&curve.ctx, curve.a, curve.b, x_r, &mut muls);
        let mut eval = curve.ctx.zero();
        for (t, &cf) in coeffs.iter().enumerate() {
            let (a, b, c) = S4_MONS[t];
            let mut mv = 1u64;
            for _ in 0..a {
                mv = mul_mod(mv, e1, p);
            }
            for _ in 0..b {
                mv = mul_mod(mv, e2, p);
            }
            for _ in 0..c {
                mv = mul_mod(mv, e3, p);
            }
            eval = curve.ctx.add(eval, curve.ctx.scale_fp(cf, mv));
        }
        assert_eq!(eval, curve.ctx.zero());

        // Verify Macaulay Weil-descent recovers (e1, e2, e3)
        let plan = MacaulayPlan::new();
        let roots = solve_s4_weil_descent_trial(&curve, x_r, &plan, &mut rng, &mut muls);
        assert!(roots.contains(&(e1, e2, e3)));

        // Verify full live Gaudry-Diem S_4 ECDLP solve on E(F_{13^3})
        let g_pt = fb[0].1;
        let k_sec = 777 % (order - 2) + 2;
        let q_pt = curve.scalar_mul(g_pt, k_sec as u128);
        let res = solve_gaudry_s4_fp3(&curve, order, g_pt, q_pt, 4, &plan, &mut rng);
        assert!(res.verified);
        assert_eq!(res.k_rec, k_sec);
        assert_eq!(res.frob_fixed_count, 0);
    }

    #[test]
    fn test_basechange_subfield_splitting_and_rho_parity() {
        let mut rng = SplitMix64::new(7777);
        let curve = gen_prime_order_curve_for_p(101, &mut rng);
        let ctx2 = Fp2Ctx::new(curve.p);
        let ctx3 = Fp3Ctx::new(curve.p);
        let ctx4 = Fp4Ctx::new(curve.p);
        let c2 = CurveFp2::base_change(&curve, ctx2);
        let c3 = CurveFp3::base_change(&curve, ctx3);
        let c4 = CurveFp4::base_change(&curve, ctx4);

        // Verify exact Frobenius splitting across ALL x in F_p
        let twist_ord = ((curve.p as i64) + 1 + curve.trace) as u64;
        for x in 0..curve.p {
            let rhs = curve.rhs(x);
            match legendre(rhs, curve.p) {
                1 => {
                    let y = sqrt_mod(rhs, curve.p).unwrap();
                    let p2 = PtFp2::Aff(ctx2.from_fp(x), ctx2.from_fp(y));
                    let p3 = PtFp3::Aff(ctx3.from_fp(x), ctx3.from_fp(y));
                    let p4 = PtFp4::Aff(ctx4.from_fp(x), ctx4.from_fp(y));
                    assert_eq!(c2.frob(p2), p2);
                    assert_eq!(c3.frob(p3), p3);
                    assert_eq!(c4.frob(p4), p4);
                }
                -1 => {
                    assert!(!ctx3.is_square(c3.rhs(ctx3.from_fp(x))));
                    let y2 = ctx2.sqrt(c2.rhs(ctx2.from_fp(x))).unwrap();
                    let p2 = PtFp2::Aff(ctx2.from_fp(x), y2);
                    assert_eq!(c2.frob(p2), c2.neg(p2));
                    assert_eq!(c2.add(p2, c2.frob(p2)), PtFp2::Inf);
                    assert_eq!(c2.scalar_mul(p2, twist_ord as u128), PtFp2::Inf);
                }
                _ => {}
            }
        }

        // Verify bit-for-bit identical group ops for rho across E(F_p), E(F_{p^2}), E(F_{p^3})
        let g1 = curve.generator();
        let k_sec = 43 % (curve.order - 2) + 2;
        let q1 = curve.scalar_mul(g1, k_sec as u128);
        let emb2 = |pt: PtFp| match pt {
            PtFp::Inf => PtFp2::Inf,
            PtFp::Aff(x, y) => PtFp2::Aff(ctx2.from_fp(x), ctx2.from_fp(y)),
        };
        let emb3 = |pt: PtFp| match pt {
            PtFp::Inf => PtFp3::Inf,
            PtFp::Aff(x, y) => PtFp3::Aff(ctx3.from_fp(x), ctx3.from_fp(y)),
        };
        let r1 = pollard_rho_w16_fp(&curve, g1, q1, 12345);
        let r2 = pollard_rho_w16_fp2(&c2, curve.order, emb2(g1), emb2(q1), 12345);
        let r3 = pollard_rho_w16_fp3(&c3, curve.order, emb3(g1), emb3(q1), 12345);
        assert!(r1.verified && r2.verified && r3.verified);
        assert_eq!(r1.k_rec, k_sec);
        assert_eq!(r2.k_rec, k_sec);
        assert_eq!(r3.k_rec, k_sec);
        assert_eq!(r1.group_ops, r2.group_ops);
        assert_eq!(r1.group_ops, r3.group_ops);
        assert!(r2.fp_muls > 2 * r1.fp_muls);
        assert!(r3.fp_muls > 4 * r1.fp_muls);

        // Verify native m=2 S_3 IC solver and S_3 == 0 check
        let s3 = solve_s3_ic_fp(&curve, g1, q1, 54321);
        assert!(s3.verified);
        assert_eq!(s3.k_rec, k_sec);
        assert_eq!(s3.s3_zero_verified, s3.relations);
        let p_a = curve.scalar_mul(g1, 3);
        let p_b = curve.scalar_mul(g1, 7);
        let p_c = curve.add(p_a, p_b);
        if let (PtFp::Aff(x1, _), PtFp::Aff(x2, _), PtFp::Aff(x3, _)) = (p_a, p_b, p_c) {
            assert_eq!(eval_s3_fp(&curve, x1, x2, x3), 0);
        }
        let _ = neg_mod(1, curve.p);
        let _ = CurveFp::is_smooth(curve.p, curve.a, curve.b);
    }
}
