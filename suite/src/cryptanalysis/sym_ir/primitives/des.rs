//! DES (FIPS 46-3) as a [`Primitive`], matching `symmetric::des`.
//!
//! **No IR extension is needed for the 6-to-4-bit S-boxes.** Each DES S-box
//! is embedded as a 6-in, 6-out [`Layer::SboxParallel`] table whose two high
//! output bits are zero, so the layer's difference distribution is exactly
//! the real S-box's with 4-bit output differences (the table is not
//! bijective, which [`Layer::SboxParallel`] allows). The following linear
//! layer reads only the low four bits of each 6-bit field.
//!
//! **Layout.** State (112 bits): bits 0..32 are `L` and bits 32..64 are
//! `R` (as integers, FIPS bit 1 being the most significant bit), bits 64..112
//! are eight 6-bit scratch fields `T`. Block and key are big-endian 64-bit
//! words ([`Codec::big`]`(64)`). Field `j` holds the six S-box input bits
//! `b1..b6` so that state bit `64 + 6j + k` is `b_{6-k}` (the S-box input
//! value, least-significant bit first, is the reference's six-bit group).
//!
//! **Round** `[LinearGf2 (T = E(R)), AddRoundKey, SboxParallel x8,
//! LinearGf2 (L, R = R, L ^ P(S))]`. Round 1 starts with the initial
//! permutation `IP` ([`Layer::Permute`]) and the last round ends with the
//! swap and `IP^-1` in one [`Layer::Permute`]. The round matrices are not
//! invertible (`E` copies bits), and the initial/final permutations sit
//! inside the first and last round, so the generic decryption bridge
//! reports no inverse for this description.
//!
//! The key schedule (`PC1`, rotations, `PC2`) is GF(2)-linear, a
//! [`KeySchedule::Linear`] matrix of 48-bit round keys whose bit `t` is the
//! field-layout bit `t = 6j + (5 - m)` of the reference's round-key bit
//! `6j + m` (MSB-first).

use super::round;
use crate::cryptanalysis::sbox::Sbox;
use crate::cryptanalysis::sym_ir::{
    Codec, FeedForward, Gf2Matrix, KeySchedule, Kind, Layer, Primitive, SboxId,
};
use crate::symmetric::des::{E, IP, IP_INV, P, PC1, PC2, SBOX, SHIFTS};

/// State bit of MSB-first position `q` of `L` (`half = 0`) or `R`
/// (`half = 1`).
fn lr_bit(half: usize, q: usize) -> usize {
    32 * half + 31 - q
}

/// State bit of the scratch field `j`, S-box input bit `b_{6-k}` (`k` in
/// 0..6): `64 + 6j + k`; `q` is the MSB-first position `6j + m` of the
/// 48-bit string, so `k = 5 - m`.
fn t_bit(q: usize) -> usize {
    64 + 6 * (q / 6) + (5 - q % 6)
}

/// State bit holding S-box output MSB-first position `q` (`0..32`).
fn s_out_bit(q: usize) -> usize {
    64 + 6 * (q / 4) + (3 - q % 4)
}

fn sboxes() -> Vec<Sbox> {
    (0..8)
        .map(|j| {
            let t = (0..64u32)
                .map(|six| {
                    let row = ((six & 0b10_0000) >> 4) | (six & 1);
                    let col = (six >> 1) & 0xF;
                    SBOX[j][row as usize][col as usize] as u32
                })
                .collect();
            Sbox::new(6, 6, t).expect("DES S-box")
        })
        .collect()
}

/// DES with `n` rounds (`1..=16`), then the swap and final permutation;
/// `reduced(16)` is the full cipher.
pub fn reduced(n: usize) -> Primitive {
    assert!((1..=16).contains(&n), "n must be in 1..=16");
    // Expansion: T = E(R); L, R, identity.
    let mut expand = Gf2Matrix::identity(112);
    for i in 0..48 {
        let row = t_bit(i);
        for c in 0..112 {
            expand.set(row, c, false);
        }
        expand.set(row, lr_bit(1, E[i] as usize - 1), true);
    }
    // Feistel step: L' = R; R' = L ^ P(S); T unchanged.
    let mut step = Gf2Matrix::identity(112);
    for q in 0..32 {
        let l_row = lr_bit(0, q);
        step.set(l_row, l_row, false);
        step.set(l_row, lr_bit(1, q), true);
        let r_row = lr_bit(1, q);
        step.set(r_row, r_row, false);
        step.set(r_row, lr_bit(0, q), true);
        step.set(r_row, s_out_bit(P[q] as usize - 1), true);
    }
    // IP on the block (state bit 63 - q is MSB-first position q), landing in
    // L (first 32 positions) and R.
    let mut ip_perm: Vec<usize> = (0..112).collect();
    for q in 0..32 {
        ip_perm[lr_bit(0, q)] = 63 - (IP[q] as usize - 1);
        ip_perm[lr_bit(1, q)] = 63 - (IP[32 + q] as usize - 1);
    }
    // Swap and IP^-1: output position q reads x[IP_INV[q]-1] with
    // x = R || L.
    let mut fp_perm: Vec<usize> = (0..112).collect();
    for q in 0..64 {
        let s = IP_INV[q] as usize - 1;
        fp_perm[63 - q] = if s < 32 {
            lr_bit(1, s)
        } else {
            lr_bit(0, s - 32)
        };
    }
    let rounds = (0..n)
        .map(|i| {
            let mut l = Vec::new();
            if i == 0 {
                l.push(Layer::Permute {
                    perm: ip_perm.clone(),
                });
            }
            l.push(Layer::LinearGf2 {
                matrix: expand.clone(),
            });
            l.push(Layer::AddRoundKey {
                round_key: i,
                bit_offset: 64,
            });
            for j in 0..8 {
                l.push(Layer::SboxParallel {
                    sbox: SboxId(j),
                    width_bits: 6,
                    count: 1,
                    bit_offset: 64 + 6 * j,
                });
            }
            l.push(Layer::LinearGf2 {
                matrix: step.clone(),
            });
            if i == n - 1 {
                l.push(Layer::Permute {
                    perm: fp_perm.clone(),
                });
            }
            round(l)
        })
        .collect();
    // Linear key schedule: round key r bit t(i) = key bit PC1-composed.
    let mut km = Gf2Matrix::zero(n * 48, 64);
    let mut shift = 0usize;
    for r in 0..n {
        shift += SHIFTS[r] as usize;
        for i in 0..48 {
            let p = PC2[i] as usize - 1;
            let keypos = if p < 28 {
                PC1[(p + shift) % 28] as usize - 1
            } else {
                PC1[28 + (p - 28 + shift) % 28] as usize - 1
            };
            km.set(r * 48 + (t_bit(i) - 64), 63 - keypos, true);
        }
    }
    Primitive {
        name: format!("DES-{n}r"),
        block_bits: 64,
        key_bits: 64,
        scratch_bits: 48,
        block_codec: Codec::big(64),
        key_codec: Codec::big(64),
        sboxes: sboxes(),
        rounds,
        key_schedule: KeySchedule::Linear {
            matrix: km,
            round_key_bits: 48,
        },
        feed_forward: FeedForward::None,
        kind: Kind::Feistel,
    }
}

/// Full DES (16 rounds; the key's parity bits are ignored).
pub fn des() -> Primitive {
    reduced(16)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::sym_ir::eval;
    use crate::cryptanalysis::sym_ir::primitives::testutil::{h, rand_vec, rng, RANDOM_PAIRS};
    use crate::symmetric::des as r;

    /// Reduced-round reference with a round parameter, from the reference
    /// module's `feistel_f` and `key_schedule`.
    fn reference(key: &[u8], pt: &[u8], n: usize) -> Vec<u8> {
        let rks = r::key_schedule(key.try_into().unwrap());
        let x = r::permute(r::block_to_u64(pt.try_into().unwrap()), 64, &r::IP);
        let (mut l, mut rr) = ((x >> 32) as u32, (x & 0xFFFF_FFFF) as u32);
        for rk in rks.iter().take(n) {
            let nr = l ^ r::feistel_f(rr, *rk);
            l = rr;
            rr = nr;
        }
        let x = ((rr as u64) << 32) | l as u64;
        r::u64_to_block(r::permute(x, 64, &r::IP_INV)).to_vec()
    }

    #[test]
    fn des_known_answers_and_random() {
        let p = des();
        p.validate().unwrap();
        // Corner cases against the reference function.
        for (k, b) in [([0u8; 8], [0u8; 8]), ([0xFF; 8], [0xFF; 8])] {
            assert_eq!(
                eval(&p, &k, &b),
                r::encrypt_block(&k, &b).to_vec(),
                "corner"
            );
        }
        // The two vectors pinned by symmetric/des.rs tests (FIPS 81 example
        // and NIST SP 800-17 example).
        for (k, b, c) in [
            ("0123456789ABCDEF", "0123456789ABCDEF", "56CC09E7CFDC4CEF"),
            ("752878397493CB70", "1122334455667788", "B5219EE81AA7499D"),
        ] {
            assert_eq!(eval(&p, &h(k), &h(b)), h(c));
        }
        let mut g = rng(0x2101);
        for _ in 0..RANDOM_PAIRS {
            let (k, b) = (rand_vec(&mut g, 8), rand_vec(&mut g, 8));
            let want = r::encrypt_block(
                &k.as_slice().try_into().unwrap(),
                &b.as_slice().try_into().unwrap(),
            );
            assert_eq!(eval(&p, &k, &b), want.to_vec());
        }
    }

    #[test]
    fn reduced_matches_round_parameterised_reference() {
        let mut g = rng(0x2102);
        // the reference loop reproduces full DES
        let (k, b) = (rand_vec(&mut g, 8), rand_vec(&mut g, 8));
        let want = r::encrypt_block(
            &k.as_slice().try_into().unwrap(),
            &b.as_slice().try_into().unwrap(),
        );
        assert_eq!(reference(&k, &b, 16), want.to_vec());
        for n in 1..=16usize {
            let p = reduced(n);
            p.validate().unwrap();
            for _ in 0..100 {
                let (k, b) = (rand_vec(&mut g, 8), rand_vec(&mut g, 8));
                assert_eq!(eval(&p, &k, &b), reference(&k, &b, n), "n={n}");
            }
        }
    }

    /// The embedded 6-in/6-out DES S-boxes have two constant-zero output
    /// bits; the analysis must report the metrics of the real 6-to-4-bit
    /// S-boxes of `symmetric/des.rs`, computed here independently.
    #[test]
    fn embedded_sbox_metrics_equal_native_6_to_4() {
        let p = des();
        let mut seen_s5_s6 = 0;
        for j in 0..8usize {
            let f = |x: usize| -> i32 {
                let row = ((x & 0b10_0000) >> 4) | (x & 1);
                let col = (x >> 1) & 0xF;
                r::SBOX[j][row][col] as i32
            };
            let par = |v: i32| (v.count_ones() & 1) as i32;
            // LAT / DLCT over the 4 real output bits only.
            let (mut lat_max, mut dlct_max) = (0i32, 0i32);
            for a in 0..64i32 {
                for b in 0..16i32 {
                    let c: i32 = (0..64usize)
                        .map(|x| (par(a & x as i32) == par(b & f(x))) as i32)
                        .sum();
                    if !(a == 0 && b == 0) {
                        lat_max = lat_max.max((c - 32).abs());
                    }
                }
            }
            let mut nl_max = 0i32;
            for a in 0..64i32 {
                for b in 1..16i32 {
                    let c: i32 = (0..64usize)
                        .map(|x| (par(a & x as i32) == par(b & f(x))) as i32)
                        .sum();
                    nl_max = nl_max.max((c - 32).abs());
                }
            }
            for d in 1..64usize {
                for l in 1..16i32 {
                    let c: i32 = (0..64usize)
                        .map(|x| (par(l & f(x)) == par(l & f(x ^ d))) as i32)
                        .sum();
                    dlct_max = dlct_max.max((c - 32).abs());
                }
            }
            let balanced =
                (0..4).all(|bit| (0..64usize).filter(|&x| (f(x) >> bit) & 1 == 1).count() == 32);
            assert!(balanced, "S{} natively balanced", j + 1);

            let s = &p.sboxes[j];
            assert_eq!(
                s.max_linear_bias(),
                lat_max as f64 / 64.0,
                "S{} lin bias",
                j + 1
            );
            assert_eq!(s.nonlinearity(), (32 - nl_max) as u32, "S{} NL", j + 1);
            assert_eq!(s.max_dlct_bias(), dlct_max as f64 / 64.0, "S{} dlct", j + 1);
            assert!(s.is_balanced(), "S{} balanced", j + 1);
            let rep = s.report();
            assert_eq!(rep.max_linear_bias, lat_max as f64 / 64.0);
            assert_eq!(rep.nonlinearity, (32 - nl_max) as u32);
            assert!(rep.balanced && !rep.bijective);
            // Published figures: S5 bias 0.3125 / NL 12, S6 0.21875 / NL 18,
            // the others 0.25-0.28 / NL 14-16.
            match j {
                4 => {
                    assert_eq!((s.max_linear_bias(), s.nonlinearity()), (0.3125, 12));
                    seen_s5_s6 += 1;
                }
                5 => {
                    assert_eq!((s.max_linear_bias(), s.nonlinearity()), (0.21875, 18));
                    seen_s5_s6 += 1;
                }
                _ => {
                    assert!((0.25..=0.29).contains(&s.max_linear_bias()), "S{}", j + 1);
                    assert!((14..=16).contains(&s.nonlinearity()), "S{}", j + 1);
                }
            }
        }
        assert_eq!(seen_s5_s6, 2);
    }
}
