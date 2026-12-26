#![forbid(unsafe_code)]

pub mod arith;
pub mod curves;
pub mod la;
pub mod panel1_fp_star;
pub mod panel2_ec_lp;
pub mod panel3_batch_portfolio;
pub mod rng;

#[cfg(test)]
mod tests {
    use crate::arith::{
        add_mod, first_primes, generate_safe_prime, inv_mod, is_prime_u64, mul_mod, pow_mod,
        split_semiprime_2lp, Gf2n,
    };
    use crate::curves::{generate_prime_order_ep_curve, EllipticGroup, KoblitzCurve};
    use crate::la::{solve_sparse_system, BaseExpr, FullRel, LargePrimeGraph};
    use crate::panel1_fp_star::solve_fp_pollard_rho;
    use crate::panel2_ec_lp::{run_ec_ic, solve_ec_pollard_rho};
    use crate::panel3_batch_portfolio::solve_kuhn_struik_batch_rho;
    use crate::rng::{KoblitzSpec, SplitMix64};

    #[test]
    fn test_arith_and_gf2n() {
        assert!(is_prime_u64(65587));
        assert!(is_prime_u64(4196903));
        assert!(!is_prime_u64(130972));
        let p = 65587;
        for a in 1..200u64 {
            let inv = inv_mod(a, p).unwrap();
            assert_eq!(mul_mod(a, inv, p), 1);
        }
        let (q1, q2) = split_semiprime_2lp(1009 * 2003, 5000).unwrap();
        assert_eq!((q1, q2), (1009, 2003));

        let f = Gf2n::new(17, 0x20009);
        for x in 1..50u64 {
            let ix = f.inv(x);
            assert_eq!(f.mul(x, ix), 1);
            let c = f.sq(x) ^ x;
            let z = f.solve_quadratic(c).unwrap();
            assert_eq!(f.sq(z) ^ z, c);
        }
    }

    #[test]
    fn test_koblitz_aut_quotient_and_ep_curve() {
        let spec = KoblitzSpec {
            id: "K17_a1_t3".to_string(),
            n: 17,
            a: 1,
            poly: 0x20009,
            cofactor: 2,
            r: 65587,
        };
        let kc = KoblitzCurve::from_spec(&spec);
        assert!(kc.is_on_curve(kc.generator()));
        assert!(kc.is_infinity(kc.mul(kc.order_r(), kc.generator())));
        let mut rng = SplitMix64::new(12345);
        for _ in 0..32 {
            let k = rng.gen_range_inclusive(1, kc.order_r() - 1);
            let pt = kc.mul(k, kc.generator());
            let (_, cpt, coeff) = kc.canonicalize(pt);
            assert_eq!(kc.mul(coeff, cpt), pt);
        }

        let ep = generate_prime_order_ep_curve("Ep14_test".to_string(), 14, &mut rng);
        assert!(ep.is_on_curve(ep.generator()));
        assert!(ep.is_infinity(ep.mul(ep.order_r(), ep.generator())));
        for _ in 0..32 {
            let k = rng.gen_range_inclusive(1, ep.order_r() - 1);
            let pt = ep.mul(k, ep.generator());
            let (_, cpt, coeff) = ep.canonicalize(pt);
            assert_eq!(ep.mul(coeff, cpt), pt);
        }
    }

    #[test]
    fn test_lp_graph_cycle_extraction_and_wiedemann() {
        let r = 65587u64;
        let mut rng = SplitMix64::new(777);
        let nvars = 12usize;
        let secret_x: Vec<u64> = (0..nvars).map(|_| rng.gen_range_inclusive(1, r - 1)).collect();
        let lp_logs: Vec<u64> = (0..20).map(|_| rng.gen_range_inclusive(1, r - 1)).collect();

        let mut g = LargePrimeGraph::new(r, 20);
        // Generate synthetic 1LP and 2LP relations consistent with secret_x and lp_logs
        for _ in 0..60 {
            let i = rng.gen_range(nvars as u64) as usize;
            let u = rng.gen_range(20) as usize;
            let v = rng.gen_range(20) as usize;
            if (rng.next_u64() & 3) == 0 {
                let c1 = rng.gen_range_inclusive(1, r - 1);
                let rhs = add_mod(mul_mod(c1, lp_logs[u], r), secret_x[i], r);
                g.add_1lp(u as u64, c1, BaseExpr::from_terms(vec![(i, r - 1)], rhs, r));
            } else {
                let c1 = rng.gen_range_inclusive(1, r - 1);
                let c2 = rng.gen_range_inclusive(1, r - 1);
                let rhs = add_mod(
                    add_mod(mul_mod(c1, lp_logs[u], r), mul_mod(c2, lp_logs[v], r), r),
                    secret_x[i],
                    r,
                );
                g.add_2lp(
                    u as u64,
                    c1,
                    v as u64,
                    c2,
                    BaseExpr::from_terms(vec![(i, r - 1)], rhs, r),
                );
            }
        }
        // Verify every extracted full relation holds at secret_x!
        assert!(!g.full_rels.is_empty());
        for rel in &g.full_rels {
            let mut lhs = 0u64;
            for &(idx, c) in &rel.terms {
                lhs = add_mod(lhs, mul_mod(c, secret_x[idx], r), r);
            }
            assert_eq!(lhs, rel.rhs);
        }

        // Also ensure full-rank sparse Wiedemann recovers exact secret_x
        for i in 0..nvars {
            let j = (i + 1) % nvars;
            let rhs = add_mod(secret_x[i], mul_mod(3, secret_x[j], r), r);
            g.add_0lp(FullRel {
                terms: vec![(i, 1), (j, 3)],
                rhs,
            });
        }
        let res = solve_sparse_system(&g.full_rels, nvars, r, &mut rng).unwrap();
        assert_eq!(res.solution, secret_x);
    }

    #[test]
    fn test_live_fp_ec_koblitz_and_kuhn_struik_solvers() {
        let mut rng = SplitMix64::new(20261225);
        // 1. Live F_p^* Pollard rho on a 20b safe prime
        let (p, q) = generate_safe_prime(20, &mut rng);
        let g = mul_mod(3, 3, p);
        let k = rng.gen_range_inclusive(2, q - 2);
        let h = pow_mod(g, k, p);
        let (k_rec, _) = solve_fp_pollard_rho(p, q, g, h, &mut rng);
        assert_eq!(pow_mod(g, k_rec, p), h);
        let _ = first_primes(10);

        // 2. Live E(F_p) 0LP/1LP/2LP + Pollard rho + Kuhn-Struik batch (L=4)
        let ep = generate_prime_order_ep_curve("Ep14_unit".to_string(), 14, &mut rng);
        let targets: Vec<_> = (0..4)
            .map(|_| {
                let s = rng.gen_range_inclusive(2, ep.order_r() - 2);
                ep.mul(s, ep.generator())
            })
            .collect();
        let a2 = run_ec_ic(&ep, 2, 8, 16, &targets[..2], &mut rng);
        assert_eq!(a2.verified, 2);
        let (kr, _) = solve_ec_pollard_rho(&ep, targets[0], 16, &mut rng);
        assert_eq!(ep.mul(kr, ep.generator()), targets[0]);
        let (ks_keys, _, ks_ver) = solve_kuhn_struik_batch_rho(&ep, &targets, &mut rng);
        assert_eq!(ks_ver, 4);
        assert_eq!(ks_keys.len(), 4);

        // 3. Live Koblitz K17_a1 2LP + <-1, tau> Pollard rho + Kuhn-Struik batch (L=4)
        let kc = KoblitzCurve::from_spec(&KoblitzSpec {
            id: "K17_a1_t3".to_string(),
            n: 17,
            a: 1,
            poly: 0x20009,
            cofactor: 2,
            r: 65587,
        });
        let kt: Vec<_> = (0..4)
            .map(|_| {
                let s = rng.gen_range_inclusive(2, kc.order_r() - 2);
                kc.mul(s, kc.generator())
            })
            .collect();
        let ka2 = run_ec_ic(&kc, 2, 6, 12, &kt[..2], &mut rng);
        assert_eq!(ka2.verified, 2);
        let (kkr, _) = solve_ec_pollard_rho(&kc, kt[0], 16, &mut rng);
        assert_eq!(kc.mul(kkr, kc.generator()), kt[0]);
        let (_, _, kks_ver) = solve_kuhn_struik_batch_rho(&kc, &kt, &mut rng);
        assert_eq!(kks_ver, 4);
    }
}
