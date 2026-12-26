#![forbid(unsafe_code)]

pub mod ec;
pub mod ecdlp;
pub mod field;
pub mod isogeny;

/// Ordinary least squares linear regression of y on x with R^2 and 95% CI (t_{0.975}).
#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
    pub n: usize,
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len();
    assert!(n >= 2);
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let r = y - (intercept + slope * x);
        sse += r * r;
    }
    let r2 = if syy > 0.0 {
        (1.0 - sse / syy).clamp(0.0, 1.0)
    } else {
        1.0
    };
    let se_slope = if n > 2 && sxx > 0.0 {
        (sse / ((n - 2) as f64) / sxx).sqrt()
    } else {
        0.0
    };
    // Exact Student-t 97.5% quantile for small df, normal 1.96 for larger df
    let t_crit = match n.saturating_sub(2) {
        0 => 0.0,
        1 => 12.706,
        2 => 4.303,
        3 => 3.182,
        4 => 2.776,
        5 => 2.571,
        6 => 2.447,
        7 => 2.365,
        8 => 2.306,
        9 => 2.262,
        10..=15 => 2.160,
        16..=30 => 2.048,
        _ => 1.960,
    };
    OlsFit {
        slope,
        intercept,
        r2,
        ci95_lo: slope - t_crit * se_slope,
        ci95_hi: slope + t_crit * se_slope,
        n,
    }
}

#[cfg(test)]
mod tests {
    use super::ec::Curve;
    use super::ecdlp::{
        build_fb_phi_closed, solve_bsgs_2d_endo, solve_pollard_rho_w16,
        verify_phi_push_rank_invariance, RhoMode,
    };
    use super::field::{
        find_roots_fp, fundamental_discriminant, mod_add, mod_mul, mod_neg, mod_sub, Poly,
        SplitMix64,
    };
    use super::isogeny::{
        build_cm_curve, build_volcano_curve, find_velu5_isogenies, hilbert_class_eval, map_volcano,
        phi_ell_eval, EndoMap, Velu2Map, VeluOddMap,
    };

    #[test]
    fn test_phi2_phi3_phi5_identities() {
        // Known exact j-invariant identities over Z mod p:
        let p = 1009u64;
        // j=1728 has norm-2 endomorphism => Phi_2(1728, 1728) == 0 mod p
        assert_eq!(phi_ell_eval(2, 1728 % p, 1728 % p, p), 0);
        // j=0 descends to 54000 under 2-isogeny => Phi_2(0, 54000) == 0 mod p
        assert_eq!(phi_ell_eval(2, 0, 54_000 % p, p), 0);
        // j=0 has norm-3 endomorphism => Phi_3(0, 0) == 0 mod p
        assert_eq!(phi_ell_eval(3, 0, 0, p), 0);
        // Verified 5-isogeny pair over F_1009: E: y^2 = x^3 + 7x + 3 -> j=116, j'=460
        assert_eq!(phi_ell_eval(5, 116, 460, p), 0);
        assert_eq!(phi_ell_eval(5, 460, 116, p), 0);
    }

    #[test]
    fn test_velu_2_3_5_and_modular_polys() {
        // Explicit curve y^2 = x^3 + 7x + 3 over F_1009 has #E = 980 (divisible by 2 and 5)
        let p = 1009u64;
        let c = Curve::new(p, 7, 3).unwrap();
        assert_eq!(c.count_points_bsgs(), 980);
        let mut rng = SplitMix64::new(42);
        let pts: Vec<_> = (0..6).map(|_| c.random_point(&mut rng)).collect();
        // 2-isogeny
        let r2 = find_roots_fp(&c.cubic_poly(), p);
        assert!(!r2.is_empty());
        let v2 = Velu2Map::build(c, r2[0]);
        assert_eq!(
            phi_ell_eval(2, c.j_invariant(), v2.codomain.j_invariant(), p),
            0
        );
        // 5-isogeny
        let v5s = find_velu5_isogenies(c, &pts);
        assert!(!v5s.is_empty());
        for v5 in &v5s {
            assert_eq!(
                phi_ell_eval(5, c.j_invariant(), v5.codomain.j_invariant(), p),
                0
            );
        }
        // 3-isogeny on a curve over F_1009 with an F_p-root of psi_3
        let mut checked_3 = false;
        for b3 in 1..50 {
            let c3 = Curve::new(1009, 7, b3).unwrap();
            let r3 = find_roots_fp(&c3.psi_3(), 1009);
            if let Some(&x0) = r3.first() {
                let h = Poly::from_coeffs(vec![mod_neg(x0, 1009), 1], 1009);
                let v3 = VeluOddMap::build(c3, &h).unwrap();
                assert_eq!(
                    phi_ell_eval(3, c3.j_invariant(), v3.codomain.j_invariant(), 1009),
                    0
                );
                checked_3 = true;
                break;
            }
        }
        assert!(checked_3);
    }

    #[test]
    fn test_complete_volcano_heights() {
        let mut rng = SplitMix64::new(0x1122_3344_5566_7788);
        for &(ell, target_h) in &[(2u64, 1u32), (2, 2), (3, 1), (3, 2)] {
            let (curve, n, t, f, dk) = build_volcano_curve(ell, target_h, &mut rng);
            let vs = map_volcano(curve.p, curve.j_invariant(), ell, n, t, f, dk).unwrap();
            assert!(vs.all_phi_verified);
            assert_eq!(vs.theoretical_height, target_h);
            assert_eq!(vs.empirical_height, target_h);
        }
    }

    #[test]
    fn test_all_seven_small_discriminants_and_babai() {
        let mut rng = SplitMix64::new(0x9988_7766_5544_3322);
        for &d_abs in &[3u64, 4, 7, 8, 11, 15, 19] {
            let cm = build_cm_curve(d_abs, 14, &mut rng);
            assert_eq!(hilbert_class_eval(d_abs, cm.j, cm.curve.p), 0);
            // Verify lambda^2 - tr*lambda + deg == 0 mod N
            let lam2 = mod_mul(cm.lambda, cm.lambda, cm.n);
            let tr_term = if cm.endo_tr >= 0 {
                mod_mul(cm.endo_tr as u64, cm.lambda, cm.n)
            } else {
                mod_neg(mod_mul((-cm.endo_tr) as u64, cm.lambda, cm.n), cm.n)
            };
            let poly_val = mod_add(mod_sub(lam2, tr_term, cm.n), cm.endo_deg % cm.n, cm.n);
            assert_eq!(poly_val, 0, "char poly failed for |D|={d_abs}");
            // Verify phi(P) == [lambda]P on 5 random multiples of G
            for _ in 0..5 {
                let s = 1 + rng.gen_range(cm.n - 1);
                let pt = cm.curve.mul(s, cm.g);
                assert_eq!(cm.endo.eval(pt), cm.curve.mul(cm.lambda, pt));
            }
            // Verify Babai 2D decomposition
            let sqrt_n = (cm.n as f64).sqrt();
            for _ in 0..10 {
                let k = 1 + rng.gen_range(cm.n - 1);
                let (k1, k2) = cm.babai.decompose(k);
                let p1 = cm.curve.mul_signed(k1, cm.g);
                let p2 = cm.curve.mul_signed(k2, cm.endo.eval(cm.g));
                assert_eq!(cm.curve.add(p1, p2), cm.curve.mul(k, cm.g));
                let max_coord = k1.abs().max(k2.abs()) as f64;
                assert!(max_coord < 2.0 * sqrt_n);
            }
        }
    }

    #[test]
    fn test_phi_push_zero_new_rank_and_ecdlp_solvers() {
        let mut rng = SplitMix64::new(0xabcd_ef01_2345_6789);
        let cm3 = build_cm_curve(3, 14, &mut rng);
        let (fb, reps) = build_fb_phi_closed(&cm3, 40);
        let ri = verify_phi_push_rank_invariance(&cm3, &fb, &reps, &mut rng);
        assert!(ri.relations_collected > 0);
        assert_eq!(ri.phi_push_exact_matches, ri.relations_collected);
        assert_eq!(ri.delta_rank, 0);

        let k_true = 1 + rng.gen_range(cm3.n - 1);
        let q = cm3.curve.mul(k_true, cm3.g);
        let zeta3 = match cm3.endo {
            EndoMap::AutZeta3 { zeta3, .. } => zeta3,
            _ => unreachable!(),
        };
        let r_aut6 = solve_pollard_rho_w16(
            cm3.curve,
            cm3.g,
            q,
            cm3.n,
            RhoMode::Aut6 {
                zeta3,
                lam_z: cm3.lambda,
            },
            None,
            777,
        );
        assert!(r_aut6.verified && r_aut6.k_rec == k_true);
        let r_bsgs = solve_bsgs_2d_endo(cm3.curve, cm3.g, cm3.endo.eval(cm3.g), q, &cm3.babai);
        assert!(r_bsgs.verified && r_bsgs.k_rec == k_true);

        // Fundamental discriminant split check
        let (f, dk) = fundamental_discriminant(4 * 1009 - 25); // 4011 = 1^2 * 4011 (4011 == 3 mod 4)
        assert_eq!(f * f * dk, 4011);
    }
}
