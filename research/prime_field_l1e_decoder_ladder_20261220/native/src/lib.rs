#![forbid(unsafe_code)]

pub mod arith;
pub mod decoders;
pub mod ec;
pub mod experiment;
pub mod ntt;
pub mod rho;

#[cfg(test)]
mod tests {
    use crate::arith::{is_prime_u64, mod_pow, OpCounter, SplitMix64};
    use crate::decoders::{
        DirectEnumDecoder, NttConvDecoder, PairMitmDecoder, SplitHornerM3Decoder,
    };
    use crate::ec::{Curve, Point};
    use crate::experiment::generate_targets;
    use crate::ntt::{NTT_PRIME, NTT_ROOT};
    use crate::rho::solve_teske_brent_rho;

    #[test]
    fn ntt_prime_and_root_valid() {
        assert!(is_prime_u64(NTT_PRIME));
        assert_eq!(NTT_PRIME, 29 * (1u64 << 57) + 1);
        assert_eq!(mod_pow(NTT_ROOT, NTT_PRIME - 1, NTT_PRIME), 1);
        assert_ne!(mod_pow(NTT_ROOT, (NTT_PRIME - 1) / 2, NTT_PRIME), 1);
        assert_ne!(mod_pow(NTT_ROOT, (NTT_PRIME - 1) / 29, NTT_PRIME), 1);
    }

    #[test]
    fn exact_bijection_and_ntt_identity_m3_and_m4() {
        for &p in &[1031u64, 4099u64] {
            let curve = Curve::find_ordinary_prime_curve(p);
            let dlog = curve.build_oracle_dlog_table();
            for &m in &[3usize, 4usize] {
                let b = (curve.r as f64).powf(1.0 / (m as f64)).round() as usize;
                let mut rng = SplitMix64::new(42 ^ p ^ (m as u64));
                let fb = curve.sample_factor_base(b, &mut rng);
                let fb_logs: Vec<u64> = fb.iter().map(|pt| *dlog.get(pt).unwrap()).collect();
                let targets = generate_targets(&curve, &fb, m, &mut rng, 8, 4);

                let d_enum = DirectEnumDecoder::new(&fb);
                let d_mitm = PairMitmDecoder::new(&curve, &fb);
                let d_ntt = NttConvDecoder::new(&fb_logs, curve.r as usize, m);
                assert_eq!(d_ntt.verify_conv2_identity(&fb_logs, curve.r as usize), 0);

                let d_horner = if m == 3 {
                    Some(SplitHornerM3Decoder::new(&curve, &fb))
                } else {
                    None
                };

                let mut dummy = OpCounter::default();
                for &t in &targets {
                    let re = if m == 3 {
                        d_enum.decode_m3(&curve, &fb, t)
                    } else {
                        d_enum.decode_m4(&curve, &fb, t)
                    };
                    let rm = if m == 3 {
                        d_mitm.decode_m3(&curve, &fb, t)
                    } else {
                        d_mitm.decode_m4(&curve, t)
                    };
                    let rn = d_ntt.decode(*dlog.get(&t).unwrap());
                    assert_eq!(re.count, rm.count);
                    assert_eq!(re.count, rn.count);
                    if let Some(ref w) = re.witness {
                        let mut acc = Point::Inf;
                        for &i in w {
                            acc = curve.add(acc, fb[i], &mut dummy);
                        }
                        assert_eq!(acc, t);
                    }
                    if let Some(ref dh) = d_horner {
                        let rh = dh.decode_m3(&curve, &fb, t);
                        assert_eq!(rh.count, re.count);
                    }
                }
            }
        }
    }

    #[test]
    fn pollard_rho_recovers_exact_dlog() {
        let curve = Curve::find_ordinary_prime_curve(1031);
        let mut rng = SplitMix64::new(12345);
        let mut dummy = OpCounter::default();
        for i in 0..5u64 {
            let k = 1 + rng.gen_range(curve.r - 1);
            let q = curve.scalar_mul(k, curve.g, &mut dummy);
            let res = solve_teske_brent_rho(&curve, q, k, 999 + i);
            assert!(res.verified);
            assert_eq!(res.recovered_k, k);
            assert!(res.ops.group_ops > 0);
        }
    }
}
