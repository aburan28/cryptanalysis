#![forbid(unsafe_code)]

pub mod gf2;
pub mod koblitz;
pub mod prime_fp;
pub mod stats;

#[cfg(test)]
mod tests {
    use crate::gf2::{BasisIso131, Fe131, FieldCounters, Gf2Small, Onb131, Poly131};
    use crate::koblitz::{
        solve_koblitz_single, Ecc2k130, KoblitzCurveSmall, Scalar131, WalkKind,
    };
    use crate::prime_fp::{is_prime_u64, PrimeCurve};
    use crate::stats::{parse_hex_131, SplitMix64};

    #[test]
    fn test_gf2_small_arithmetic_and_batch_inv() {
        let specs = [
            (23u32, 0x80_0021u64),
            (29, 0x2000_0005),
            (37, 0x20_0000_0053),
            (43, 0x800_0000_0059),
        ];
        let mut rng = SplitMix64::new(0x1234_5678);
        for (n, poly) in specs {
            let f = Gf2Small::new(n, poly);
            let mut inputs = [0u64; 32];
            for slot in &mut inputs {
                let v = (rng.next_u64() & f.low_mask).max(1);
                *slot = v;
                let inv = f.inv(v);
                assert_eq!(f.mul(v, inv), 1, "inv failed for n={n}");
                assert_eq!(f.mul(v, v), f.sqr(v), "sqr failed for n={n}");
            }
            let mut out = [0u64; 32];
            let mut scratch = [0u64; 32];
            let mut cnt = FieldCounters::default();
            f.batch_inv(&inputs, &mut out, &mut scratch, &mut cnt);
            assert_eq!(cnt.fmul, 3 * 31);
            assert_eq!(cnt.finv, 1);
            for i in 0..32 {
                assert_eq!(f.mul(inputs[i], out[i]), 1);
            }
        }
    }

    #[test]
    fn test_ecc2k130_poly_onb_isomorphism_and_canon() {
        let (glo, ghi) = parse_hex_131("0x85425218439633925eb07b25668eee8f");
        let gamma = Fe131::new(glo, ghi);
        let iso = BasisIso131::from_gamma_poly(gamma);
        let onb = Onb131::new();
        let mut rng = SplitMix64::new(0x2026_1225);

        for _ in 0..128 {
            let a_p = Fe131::new(rng.next_u128(), (rng.next_u64() & 7) as u8);
            let b_p = Fe131::new(rng.next_u128(), (rng.next_u64() & 7) as u8);
            let a_o = iso.poly_to_onb(a_p);
            let b_o = iso.poly_to_onb(b_p);

            assert_eq!(iso.onb_to_poly(a_o), a_p);
            assert_eq!(iso.poly_to_onb(Poly131::mul(a_p, b_p)), onb.mul(a_o, b_o));
            assert_eq!(iso.poly_to_onb(Poly131::sqr(a_p)), onb.sqr(a_o));
            assert_eq!(onb.canon_x(a_o), onb.canon_x_exhaustive(a_o));
            if !a_o.is_zero() {
                assert_eq!(onb.mul(a_o, onb.inv(a_o)), Fe131::ONE_ONB);
                assert_eq!(Poly131::mul(a_p, Poly131::inv(a_p)), Fe131::ONE_POLY);
            }
        }
    }

    #[test]
    fn test_ecc2k130_curve_and_equivariance() {
        let (glo, ghi) = parse_hex_131("0x85425218439633925eb07b25668eee8f");
        let (rlo, rhi) = parse_hex_131("0x200000000000000004d4fdd5703a3f269");
        let (llo, lhi) = parse_hex_131("0x93d6a7fd020366557433410c5eef6bf4");
        let (gxlo, gxhi) = parse_hex_131("0xe3bbbbbbbbbbbbbbbbbbbbbbbbbbb824");
        let (gylo, gyhi) = parse_hex_131("0x5021d9dcaf37270b913070bade35f8401");
        let curve = Ecc2k130::new(
            Fe131::new(glo, ghi),
            Scalar131::new(rlo, rhi),
            Scalar131::new(llo, lhi),
            Fe131::new(gxlo, gxhi),
            Fe131::new(gylo, gyhi),
        );
        let mut rng = SplitMix64::new(0x7777);
        let q = curve.mul_scalar_onb(Scalar131::random_nonzero(&mut rng, curve.order_r), curve.g_onb);
        let mut m_u = Vec::new();
        let mut m_v = Vec::new();
        let mut m_pts = Vec::new();
        for _ in 0..32 {
            let u = Scalar131::random_nonzero(&mut rng, curve.order_r);
            let v = Scalar131::random_nonzero(&mut rng, curve.order_r);
            m_pts.push(curve.add_onb(
                curve.mul_scalar_onb(u, curve.g_onb),
                curve.mul_scalar_onb(v, q),
            ));
            m_u.push(u);
            m_v.push(v);
        }
        let mut p = curve.g_onb;
        for j in 1..33u32 {
            let (ap, _, _, _, _, _) = curve.step_choice_onb(&m_pts, &m_u, &m_v, p);
            let np = curve.add_onb(p, ap);

            let tp = curve.tau_k_onb(p, j * 3);
            let (atp, _, _, _, _, _) = curve.step_choice_onb(&m_pts, &m_u, &m_v, tp);
            assert_eq!(curve.add_onb(tp, atp), curve.tau_k_onb(np, j * 3));

            let mp = curve.neg_onb(p);
            let (amp, _, _, _, _, _) = curve.step_choice_onb(&m_pts, &m_u, &m_v, mp);
            assert_eq!(curve.add_onb(mp, amp), curve.neg_onb(np));

            p = np;
        }
    }

    #[test]
    fn test_koblitz_n23_all_arms_verified() {
        let curve = KoblitzCurveSmall::new(
            23, 0x80_0021, 2_095_853, 0x727a76, 0x5e8aa9, 0x16c0a, 6, 3, 3, 2,
        );
        for kind in [WalkKind::Plain, WalkKind::Negation, WalkKind::SignedFrob] {
            let res = solve_koblitz_single(&curve, 1_234_567, kind, 32, 32, 0xCAFE_BABE);
            assert!(res.verified_k, "solve failed for {kind:?}");
            assert!(res.replay_verified, "replay failed for {kind:?}");
            assert_eq!(res.recovered_k, 1_234_567);
        }
    }

    #[test]
    fn test_prime_curve_validation() {
        assert!(is_prime_u64(10_487_773));
        assert!(is_prime_u64(10_489_777));
        let c = PrimeCurve::new(
            24, 0, 10_487_773, 102, 188, 10_489_777, 1, 3_111_247, 7_072_270, 4,
        );
        assert!(c.is_on_curve(c.g));
    }
}
