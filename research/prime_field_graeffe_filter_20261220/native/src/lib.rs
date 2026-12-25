#![forbid(unsafe_code)]

pub mod field;
pub mod poly;
pub mod tower;

#[cfg(test)]
mod tests {
    use crate::field::{Fp, SplitMix64};
    use crate::poly;
    use crate::tower::{
        arm_cz_unfiltered, arm_graeffe_std_cz, arm_graeffe_sym_cz, arm_qring_cz,
        build_candidate_stream, build_factor_base, build_sat_repeated_stream,
        prefilter_graeffe_std, prefilter_graeffe_sym, prefilter_qring, Kind, INSTANCES,
    };

    #[test]
    fn exact_per_step_multiplication_formulas() {
        let mut f = Fp::new(12289);
        for m in [2usize, 3, 4, 5, 6] {
            let roots: Vec<u64> = (1..=(m as u64)).collect();
            let c = poly::from_roots_raw(&f, &roots);

            // Standard Graeffe: (m + 1)^2 muls/step
            let b0 = f.snapshot().mul;
            let g_std = poly::graeffe_std(&mut f, &c).expect("odd coeffs zero");
            let mul_std = f.snapshot().mul - b0;
            assert_eq!(mul_std, ((m + 1) * (m + 1)) as u64, "graeffe_std m={m}");

            // Symmetric Graeffe: (m + 1) + floor(m^2 / 4) muls/step
            let b1 = f.snapshot().mul;
            let g_sym = poly::graeffe_sym(&mut f, &c);
            let mul_sym = f.snapshot().mul - b1;
            assert_eq!(
                mul_sym,
                ((m + 1) + (m * m) / 4) as u64,
                "graeffe_sym m={m}"
            );
            assert_eq!(g_std, g_sym, "graeffe_sym must equal graeffe_std at m={m}");

            // Quotient-ring step: (3 m^2 - m) / 2 muls/step
            let r = poly::rem_monic(&mut f, &[0, 1], &c);
            let b2 = f.snapshot().mul;
            let s = poly::square(&mut f, &r);
            let _r2 = poly::rem_monic(&mut f, &s, &c);
            let mul_qr = f.snapshot().mul - b2;
            assert_eq!(mul_qr, ((3 * m * m - m) / 2) as u64, "qring m={m}");

            // Dickson Taylor shift: m(m + 1) / 2 muls/step
            let b3 = f.snapshot().mul;
            let _sh = poly::taylor_shift(&mut f, &c, 2);
            let mul_sh = f.snapshot().mul - b3;
            assert_eq!(mul_sh, ((m * (m + 1)) / 2) as u64, "taylor_shift m={m}");
        }
    }

    #[test]
    fn exact_closed_form_prefilter_totals() {
        for inst in INSTANCES {
            let mut f = Fp::new(inst.p);
            for t in [4u32, 5, 6] {
                let fb = build_factor_base(&f, inst, t);
                assert_eq!(fb.v.len(), 1usize << t);
                for m in [3usize, 4] {
                    let c = poly::from_roots_raw(&f, &fb.v[..m]);
                    let shift = if inst.kind == Kind::Dickson {
                        (m * (m + 1)) / 2
                    } else {
                        0
                    };
                    let target_cost = (m * (m + 1)) / 2;

                    let b0 = f.snapshot().mul;
                    let (p0, d0) = prefilter_graeffe_std(&mut f, &c, &fb);
                    let m0 = f.snapshot().mul - b0;
                    assert!(p0 && !d0);
                    assert_eq!(
                        m0,
                        (t as usize * ((m + 1) * (m + 1) + shift) + target_cost) as u64
                    );

                    let b1 = f.snapshot().mul;
                    let p1 = prefilter_graeffe_sym(&mut f, &c, &fb);
                    let m1 = f.snapshot().mul - b1;
                    assert!(p1);
                    assert_eq!(
                        m1,
                        (t as usize * ((m + 1) + (m * m) / 4 + shift) + target_cost) as u64
                    );

                    let b2 = f.snapshot().mul;
                    let p2 = prefilter_qring(&mut f, &c, &fb);
                    let m2 = f.snapshot().mul - b2;
                    assert!(p2);
                    assert_eq!(m2, (t as usize * ((3 * m * m - m) / 2)) as u64);
                }
            }
        }
    }

    #[test]
    fn exact_bijection_on_squarefree_and_repeated_discriminator() {
        for inst in INSTANCES {
            let mut f = Fp::new(inst.p);
            for t in [4u32, 5] {
                let fb = build_factor_base(&f, inst, t);
                for m in [3usize, 4] {
                    let mut stream_rng = SplitMix64::from_seed(inst.p ^ (t as u64 * 17) ^ (m as u64 * 31));
                    let stream = build_candidate_stream(&f, &fb, m, 8, 20, 12, &mut stream_rng);
                    let mut cz_rng0 = SplitMix64::from_seed(1111);
                    let mut cz_rng1 = SplitMix64::from_seed(2222);
                    let mut cz_rng2 = SplitMix64::from_seed(3333);
                    let mut cz_rng3 = SplitMix64::from_seed(4444);

                    for (c, expected) in &stream {
                        let o0 = arm_cz_unfiltered(&mut f, c, &fb, &mut cz_rng0);
                        let o1 = arm_graeffe_std_cz(&mut f, c, &fb, &mut cz_rng1);
                        let o2 = arm_graeffe_sym_cz(&mut f, c, &fb, &mut cz_rng2);
                        let o3 = arm_qring_cz(&mut f, c, &fb, &mut cz_rng3);

                        assert_eq!(o0.accept, *expected);
                        assert_eq!(o1.accept, *expected);
                        assert_eq!(o2.accept, *expected);
                        assert_eq!(o3.accept, *expected);
                        assert!(!o1.defect);
                        assert_eq!(o0.roots, o1.roots);
                        assert_eq!(o0.roots, o2.roots);
                        assert_eq!(o0.roots, o3.roots);
                    }

                    // Repeated-root edge-case control: Graeffe & CZ accept, qring rejects.
                    let rep_stream = build_sat_repeated_stream(&f, &fb, m, 8, &mut stream_rng);
                    for c in &rep_stream {
                        let o0 = arm_cz_unfiltered(&mut f, c, &fb, &mut cz_rng0);
                        let o1 = arm_graeffe_std_cz(&mut f, c, &fb, &mut cz_rng1);
                        let o2 = arm_graeffe_sym_cz(&mut f, c, &fb, &mut cz_rng2);
                        let o3 = arm_qring_cz(&mut f, c, &fb, &mut cz_rng3);

                        assert!(o0.accept, "cz accepts sat_repeated");
                        assert!(o1.accept && !o1.defect, "graeffe_std accepts sat_repeated");
                        assert!(o2.accept, "graeffe_sym accepts sat_repeated");
                        assert!(!o3.accept, "qring rejects sat_repeated");
                        assert_eq!(o0.roots, o1.roots);
                        assert_eq!(o0.roots, o2.roots);
                    }
                }
            }
        }
    }
}
