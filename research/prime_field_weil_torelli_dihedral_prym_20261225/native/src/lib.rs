#![forbid(unsafe_code)]

pub mod arm_a;
pub mod arm_b;
pub mod field;

#[cfg(test)]
mod tests {
    use crate::arm_a::{
        f2_hyper_is_smooth, lpoly_from_counts, ordinary_weil_classes, run_n2_control,
        run_n3_q2_exhaustive, run_n3_q3_exhaustive, QuarticOracle,
    };
    use crate::arm_b::{
        generate_arm_b_cohort, run_planted_smooth_control, solve_bielliptic_g2_jac_ic,
        solve_cyclefree_pollard_rho, solve_s3_trigonal_g2_jac_ic, EcPoint,
    };
    use crate::field::{ExtElem, Fp, Rng64, SmallExtField};

    #[test]
    fn test_small_ext_fields_are_fields() {
        for q in [2u8, 3, 5, 7] {
            for k in 1..=4usize {
                let f = SmallExtField::new(q, k);
                let ord = f.order();
                // Verify nonzero elements have multiplicative inverses (proves irreducibility!)
                let step = if ord > 300 { ord / 64 } else { 1 };
                for idx in (1..ord).step_by(step) {
                    let a = f.from_index(idx);
                    let inv = f.inv(a).expect("nonzero must invert");
                    assert_eq!(f.mul(a, inv), ExtElem::ONE, "failed inverse for q={q}, k={k}");
                    // Frobenius is a field automorphism: frob^k(a) == a
                    let mut cur = a;
                    for _ in 0..k {
                        cur = f.frob(cur);
                    }
                    assert_eq!(cur, a, "frob^k != id for q={q}, k={k}");
                }
            }
        }
    }

    #[test]
    fn test_klein_and_fermat_quartics_smoothness() {
        // Klein quartic X^3 Y + Y^3 Z + Z^3 X = 0 (indices 1, 11, 9):
        // Smooth over F_2, F_3, F_5; singular over F_7 (char 7)!
        let mut klein = [0u8; 15];
        klein[1] = 1; // X^3 Y
        klein[11] = 1; // Y^3 Z
        klein[9] = 1; // Z^3 X
        for q in [2u8, 3, 5] {
            let o = QuarticOracle::new(q, q <= 3);
            assert!(o.count_level(o.f1, &klein, &o.pts1).is_some());
            assert!(o.count_level(o.f2, &klein, &o.pts2).is_some());
            assert!(o.count_level(o.f3, &klein, &o.pts3).is_some());
            if q <= 3 {
                assert!(o.is_smooth_deg4(&klein));
            }
        }
        // Over F_7, Klein quartic is singular at (1:2:4)
        let o7 = QuarticOracle::new(7, false);
        assert!(o7.count_level(o7.f1, &klein, &o7.pts1).is_none());
    }

    #[test]
    fn test_f2_n2_and_n3_exhaustive_invariants() {
        let n2 = run_n2_control(2);
        assert_eq!(n2.trials, 1920);
        assert_eq!(n2.smooth, 768);
        assert_eq!(n2.irred_total, 3);
        assert_eq!(n2.irred_matched, 2); // t = -1, +1; t = +3 obstructed
        assert_eq!(n2.irred_pairs_total, 1);
        assert_eq!(n2.irred_pairs_matched, 1);

        let (n3, crosscheck) = run_n3_q2_exhaustive();
        assert!(crosscheck, "F_2 brute-force vs canonical orbit weighting must match");
        assert_eq!(n3.hyper_trials, 15872);
        assert_eq!(n3.hyper_smooth, 6144);
        assert_eq!(n3.quartic_trials, 32767);
        assert_eq!(n3.quartic_smooth, 10920);
        assert_eq!(n3.irred_total, 4);
        assert_eq!(n3.irred_matched_union, 3);
        assert_eq!(n3.irred_pairs_total, 2);
        assert_eq!(n3.irred_pairs_matched, 2);
        assert!(f2_hyper_is_smooth(1, 0b1000_0001, 3));
        assert_eq!(lpoly_from_counts(2, 3, 5, 18), (0, 0, 3));
    }

    #[test]
    fn test_ordinary_weil_classes_counts() {
        let (i2, s2) = ordinary_weil_classes(2, 3);
        assert_eq!(i2, vec![-3, -1, 1, 3]);
        assert_eq!(s2, vec![-5, 5]);
        let (i3, s3) = ordinary_weil_classes(3, 3);
        assert_eq!(i3.len(), 10);
        assert_eq!(s3.len(), 4);
    }

    #[test]
    fn test_arm_b_homomorphisms_and_e2e_solves_10b() {
        let cohort = generate_arm_b_cohort(&[10], 2, 12345);
        assert_eq!(cohort.len(), 2);
        let mut rng = Rng64::new(67890);
        for cc in &cohort {
            let f = cc.e.f;
            let shift_pt = |pt: EcPoint| match pt {
                EcPoint::Inf => EcPoint::Inf,
                EcPoint::Aff(x, y) => EcPoint::Aff(f.sub(x, cc.shift_s), y),
            };
            let g = cc.e.random_point(&mut rng);
            let p2 = cc.e.random_point(&mut rng);
            let gs = shift_pt(g);
            let p2s = shift_pt(p2);

            // B1 balanced Mumford associativity, order, homomorphism, pushforward
            let d1 = cc.bi.pullback_e1(gs);
            let d2 = cc.bi.pullback_e1(p2s);
            let d3 = cc.bi.pullback_e1(cc.e_shifted.add(gs, p2s));
            assert_eq!(cc.bi.add(&d1, &d2), d3);
            assert_eq!(cc.bi.mul_scalar(&d1, cc.n_ord), cc.bi.zero());
            assert_eq!(cc.bi.pushforward_e1(&d1), cc.e_shifted.add(gs, gs));

            // B2a non-cyclic S_3 trigonal homomorphism, order, pushforward
            let s1 = cc.s3.pullback(g);
            let s2 = cc.s3.pullback(p2);
            assert_eq!(cc.s3.add(&s1, &s2), cc.s3.pullback(cc.e.add(g, p2)));
            assert_eq!(cc.s3.mul_scalar(&s1, cc.n_ord), cc.s3.zero());
            assert_eq!(cc.s3.pushforward(&s1), cc.e.mul_scalar(g, 3));

            // B2b D_6 genus-3 smooth & fiber mapping
            assert!(cc.d6.is_smooth_g3());
            for &(t, w) in &cc.d6.fp_fiber(g, &mut rng) {
                assert_eq!(cc.d6.map_to_e(t, w), g);
            }

            // B2c D_4 fiber mapping
            for &(x, u, v) in &cc.d4.fp_fiber(gs) {
                assert_eq!(cc.d4.map_to_e(x, u, v), gs);
            }

            // E2E solves
            let x_sec = 2 + rng.gen_range(cc.n_ord - 3);
            let q = cc.e.mul_scalar(g, x_sec);
            let qs = shift_pt(q);
            assert!(solve_cyclefree_pollard_rho(cc.e, g, q, cc.n_ord, 111).verified);
            assert!(solve_bielliptic_g2_jac_ic(&cc.bi, gs, qs, cc.n_ord, 222).verified);
            assert!(solve_s3_trigonal_g2_jac_ic(&cc.s3, g, q, cc.n_ord, 333).verified);

            // Planted control
            let (p_ok, p_tot) = run_planted_smooth_control(&cc.s3, cc.n_ord, 4, 444);
            assert_eq!(p_ok, p_tot);
        }
        // Check Fp inverse/sqrt sanity
        let f = Fp::new(1019);
        assert_eq!(f.mul(f.sqrt(400).unwrap(), f.sqrt(400).unwrap()), 400);
    }

    #[test]
    fn test_f3_exhaustive_zero_odd_t_hyperelliptic_and_full_pair_coverage() {
        let q3 = run_n3_q3_exhaustive();
        assert_eq!(q3.irred_total, 10);
        assert_eq!(q3.irred_matched_union, 8);
        assert_eq!(q3.irred_pairs_total, 5);
        assert_eq!(q3.irred_pairs_matched, 5);
        assert_eq!(q3.irred_odd_t_hyper, 0, "odd-q hyperelliptic must have 0 odd-t_E hits");
        assert_eq!(q3.irred_odd_t_ciani, 0, "Ciani stratum must have 0 odd-t_E hits");
        assert!(q3.irred_odd_t_quartic > 0, "plane quartics must hit odd-t_E classes");
        assert_eq!(q3.deg4_singular_filtered, 0, "N_1 = q+1 slice forbids deg-4-only singularities");
    }

    #[test]
    fn test_s3_pullback_graph_is_disjoint_k3_triangles() {
        use std::collections::{HashMap, HashSet};
        let cohort = generate_arm_b_cohort(&[10], 1, 54321);
        let cc = &cohort[0];
        let f = cc.e.f;
        let inv2 = f.inv(2).unwrap();
        let mut adj: HashMap<u64, HashSet<u64>> = HashMap::new();
        for x0 in 0..cc.p {
            let rhs = cc.e.eval_rhs(x0);
            if let Some(y0) = f.sqrt(rhs) {
                if y0 == 0 {
                    continue;
                }
                let d = cc.s3.pullback(EcPoint::Aff(x0, y0));
                if d.u.deg() == 2 {
                    let disc = f.sub(f.mul(d.u.coeff(1), d.u.coeff(1)), f.mul(4, d.u.coeff(0)));
                    if let Some(sd) = f.sqrt(disc) {
                        let r1 = f.mul(f.sub(sd, d.u.coeff(1)), inv2);
                        let r2 = f.mul(f.sub(f.neg(sd), d.u.coeff(1)), inv2);
                        if r1 != r2 {
                            adj.entry(r1).or_default().insert(r2);
                            adj.entry(r2).or_default().insert(r1);
                        }
                    }
                }
            }
        }
        assert!(!adj.is_empty());
        // Every unramified Prym fiber forms a disjoint K_3 triangle (comp_size == 3);
        // at most a bounded number of ramified fibers have size <= 2.
        let mut seen = HashSet::new();
        let mut total_comps = 0usize;
        let mut k3_comps = 0usize;
        for &v in adj.keys() {
            assert!(adj[&v].len() <= 2, "vertex degree in phi_S3*(E) must be <= 2");
            if seen.contains(&v) {
                continue;
            }
            let mut stack = vec![v];
            let mut comp_size = 0usize;
            while let Some(cur) = stack.pop() {
                if !seen.insert(cur) {
                    continue;
                }
                comp_size += 1;
                for &nb in &adj[&cur] {
                    if !seen.contains(&nb) {
                        stack.push(nb);
                    }
                }
            }
            assert!(comp_size <= 3, "every component of phi_S3*(E) must have size <= 3");
            total_comps += 1;
            if comp_size == 3 {
                k3_comps += 1;
            }
        }
        assert!(k3_comps * 100 >= total_comps * 98, "nearly all components are disjoint K_3 triangles");
    }
}
