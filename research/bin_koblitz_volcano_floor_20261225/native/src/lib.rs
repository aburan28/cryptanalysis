#![forbid(unsafe_code)]

pub mod bigint;
pub mod ec_velu;
pub mod gf2m;
pub mod volcano_rho;

#[cfg(test)]
mod tests {
    use crate::bigint::{koblitz_trace_conductor, min_nonint_endo_deg, trial_factor_small, BigUint};
    use crate::ec_velu::{
        construct_dual_velu64_from_crater, construct_ecc2k130_263_maps, construct_velu64_in_tower,
        koblitz_ext_cofactor, verify_velu320_pair, verify_velu64_pair, Ec320, Ec64, SplitMix64,
        Tower64,
    };
    use crate::gf2m::{Gf320Ctx, Gf64Ctx, F320};
    use crate::volcano_rho::{
        evaluate_aa, evaluate_tost_3pct, kruskal_wallis, run_crater_tau_rho_solves,
        run_neg_rho_solves,
    };

    #[test]
    fn test_koblitz_traces_and_conductors() {
        let cases: &[(usize, u8, u64)] = &[
            (29, 0, 8641),
            (37, 0, 73),
            (41, 0, 409),
            (51, 0, 271),
            (131, 0, 263),
            (163, 1, 45641),
            (233, 0, 5610641),
            (283, 0, 1697),
        ];
        for &(m, a, small_ell) in cases {
            let (_t, v, _n) = koblitz_trace_conductor(m, a);
            assert_eq!(v.rem_u64(small_ell), 0, "m={} expected {} | v", m, small_ell);
        }
        let (_t51, v51, n51) = koblitz_trace_conductor(51, 0);
        assert_eq!(v51.to_dec_string(), "32756041");
        assert_eq!(n51.to_dec_string(), "2251799852369764");
        let (facs, rem) = trial_factor_small(&v51, 200_000);
        assert_eq!(facs, vec![(271, 1), (120871, 1)]);
        assert!(rem.is_one());
    }

    #[test]
    fn test_min_nonint_endo_deg() {
        assert_eq!(min_nonint_endo_deg(&BigUint::from_u64(1)).to_dec_string(), "2");
        assert_eq!(min_nonint_endo_deg(&BigUint::from_u64(73)).to_dec_string(), "9326");
        assert_eq!(min_nonint_endo_deg(&BigUint::from_u64(263)).to_dec_string(), "121046");
        assert_eq!(min_nonint_endo_deg(&BigUint::from_u64(271)).to_dec_string(), "128522");
        assert_eq!(min_nonint_endo_deg(&BigUint::from_u64(1697)).to_dec_string(), "5039666");
        assert_eq!(min_nonint_endo_deg(&BigUint::from_u64(6473)).to_dec_string(), "73324526");
        assert_eq!(
            min_nonint_endo_deg(&BigUint::from_u64(45641)).to_dec_string(),
            "3645426542"
        );
    }

    #[test]
    fn test_gf64_and_gf320_field_laws() {
        for f in [Gf64Ctx::k29(), Gf64Ctx::k37(), Gf64Ctx::k41(), Gf64Ctx::k51()] {
            let mut rng = SplitMix64(0x1234_5678 ^ (f.m as u64));
            for _ in 0..64 {
                let a = (rng.next_u64() & f.mask).max(1);
                let b = (rng.next_u64() & f.mask).max(1);
                assert_eq!(f.mul(a, f.inv(a)), 1);
                assert_eq!(f.sqr(a), f.mul(a, a));
                assert_eq!(f.mul(a, b), f.mul(b, a));
                let h = f.half_trace(a);
                assert_eq!(f.sqr(h) ^ h, a ^ f.trace(a));
            }
        }
        for f in [
            Gf320Ctx::ecc2k130(),
            Gf320Ctx::k163(),
            Gf320Ctx::k233(),
            Gf320Ctx::k283(),
        ] {
            let mut rng = SplitMix64(0xCAFE_BABE ^ (f.m as u64));
            for _ in 0..16 {
                let mut a = F320::ZERO;
                let mut b = F320::ZERO;
                for i in 0..f.nwords {
                    a.w[i] = rng.next_u64();
                    b.w[i] = rng.next_u64();
                }
                a.w[f.nwords - 1] &= f.top_mask;
                b.w[f.nwords - 1] &= f.top_mask;
                if a.is_zero() {
                    a = F320::ONE;
                }
                assert_eq!(f.mul(a, f.inv(a)), F320::ONE);
                assert_eq!(f.sqr(a), f.mul(a, a));
                assert_eq!(f.mul(a, b), f.mul(b, a));
                let h = f.half_trace(a);
                let mut tr_e = F320::ZERO;
                tr_e.w[0] = f.trace(a);
                assert_eq!(f.sqr(h).add(&h), a.add(&tr_e));
            }
        }
    }

    #[test]
    fn test_velu64_m37_ell73_exact() {
        let f = Gf64Ctx::k37();
        let e0 = Ec64::new(f, 0, 1);
        let tower = Tower64::new(f, 9, vec![(1, 1), (0, 1)]);
        let cof = koblitz_ext_cofactor(37, 0, 9, 73);
        let (fwd, xp) = construct_velu64_in_tower(&e0, &tower, 73, 41, &cof, 0x7300_0001, Some(1));
        let dual = construct_dual_velu64_from_crater(&f, &tower, &fwd, &xp, 41);
        let ver = verify_velu64_pair(
            &f,
            &fwd,
            &dual,
            137_439_487_532,
            137_439_487_532 / 230_603_167,
            230_603_167,
            0x7300_0002,
            32,
            16,
        );
        assert!(ver.all_passed(), "ver={:?}", ver);
    }

    #[test]
    fn test_velu320_ecc2k130_ell263_exact() {
        let f = Gf320Ctx::ecc2k130();
        let (_t, _v, n_order) = koblitz_trace_conductor(131, 0);
        let r = n_order.div_rem_u64(4).0;
        let (fwd, dual) = construct_ecc2k130_263_maps(0x1310_0001);
        let e_floor = Ec320::new(f, F320::ZERO, fwd.b_cod);
        assert_ne!(e_floor.b, F320::ONE);
        let ver = verify_velu320_pair(&f, &fwd, &dual, &n_order, 4, &r, 0x1310_0002, 16, 8);
        assert!(ver.all_passed(), "ver={:?}", ver);
    }

    #[test]
    fn test_neg_and_tau_rho_m29_exact() {
        let f = Gf64Ctx::k29();
        let e0 = Ec64::new(f, 0, 1);
        let n_order = 536_830_604u64;
        let r = 16_067u64;
        let cof = n_order / r;
        let (s1, st1) = run_neg_rho_solves(e0, cof, r, 128, 0xAA01, 1);
        let (s2, st2) = run_neg_rho_solves(e0, cof, r, 128, 0xAA02, 1);
        assert_eq!(s1.solves_verified, 128);
        assert_eq!(s2.solves_verified, 128);
        let aa = evaluate_aa(&s1, &s2);
        assert!(aa.ratio > 0.7 && aa.ratio < 1.3);
        let (_h, p) = kruskal_wallis(&[&st1, &st2]);
        assert!((0.0..=1.0).contains(&p));
        let tost = evaluate_tost_3pct("test", &s1, &s2);
        assert!((0.0..=1.0).contains(&tost.p_tost_3pct));
        let (tau_s, _) = run_crater_tau_rho_solves(e0, cof, r, 128, 0xBB01, 0);
        assert_eq!(tau_s.solves_verified, 128);
        assert!(s1.mean_steps / tau_s.mean_steps > 3.5);
    }

    #[test]
    fn test_k283_1697_persisted_map_verified() {
        let path = "../data/k283_1697_kernels.txt";
        if !std::path::Path::new(path).exists() {
            return;
        }
        let f = Gf320Ctx::k283();
        let (_t, _v, n_order) = koblitz_trace_conductor(283, 0);
        let r = n_order.div_rem_u64(4).0;
        let (fwd, dual) = crate::ec_velu::load_k283_1697_maps(path);
        assert_ne!(fwd.b_cod, F320::ONE);
        assert_eq!(dual.b_cod, F320::ONE);
        let ver = verify_velu320_pair(&f, &fwd, &dual, &n_order, 4, &r, 0x2830_0001, 8, 4);
        assert!(ver.all_passed(), "K-283 ver={:?}", ver);
    }

    #[test]
    fn test_m41_409_persisted_map_verified() {
        let path = "../data/m41_409_kernels.txt";
        if !std::path::Path::new(path).exists() {
            return;
        }
        let f = Gf64Ctx::k41();
        let (fwd, dual, b_l1b, b_floor) = crate::ec_velu::load_m41_409_maps(path);
        assert_ne!(fwd.b_cod, 1);
        assert_ne!(b_l1b, 1);
        assert_ne!(b_floor, 1);
        let ver = verify_velu64_pair(
            &f,
            &fwd,
            &dual,
            2_199_025_563_772,
            4,
            549_756_390_943,
            0x4100_0001,
            32,
            16,
        );
        assert!(ver.all_passed(), "m=41 ver={:?}", ver);
    }
}