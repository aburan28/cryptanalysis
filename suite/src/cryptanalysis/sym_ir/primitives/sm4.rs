//! SM4 (GB/T 32907-2016) as a [`Primitive`], matching `symmetric::sm4`.
//!
//! Block and key are four big-endian 32-bit words ([`Codec::big`]`(32)`),
//! state words `X0..X3` being words 0..3; word 4 (scratch) holds the
//! round-function input. Round `i`: `t = X1 ^ X2 ^ X3 ^ rk`, `tau` (four
//! 8-bit S-boxes on the scratch word), `L` (a [`Layer::LinearGf2`] on the
//! scratch word), `X0 ^= t` and a word shift. The cipher's final reverse
//! transform `(X3, X2, X1, X0)` is the last layer of the last round of every
//! description, so `reduced(32)` is the full cipher.
//!
//! The key schedule is a [`KeySchedule::Nonlinear`] register of words
//! `k0..k3` plus a scratch word. The first update XORs the system parameter
//! `FK` into the key; step `s` computes `rk_{s-1}` and leaves it in word 3.
//! Round-key index `s` therefore holds the reference's `rk_{s-1}` and index 0
//! is unused.

use super::{round, sbox_from_u8};
use crate::cryptanalysis::sym_ir::{
    ArxOp, Codec, FeedForward, Gf2Matrix, KeySchedule, Kind, Layer, Primitive, SboxId,
};
use crate::symmetric::sm4::{CK, FK, SBOX};

/// `b ^ (b <<< r) for r in rots` on the scratch word (bits 128..160) of a
/// 160-bit state, identity elsewhere.
fn word4_linear(rots: &[usize]) -> Gf2Matrix {
    let mut m = Gf2Matrix::identity(160);
    for i in 0..32 {
        for &r in rots {
            // output bit (i + r) mod 32 receives input bit i
            let o = 128 + (i + r) % 32;
            let cur = m.get(o, 128 + i);
            m.set(o, 128 + i, !cur);
        }
    }
    m
}

/// SM4 with `n` rounds (`1..=32`) followed by the reverse transform.
pub fn reduced(n: usize) -> Primitive {
    assert!((1..=32).contains(&n), "n must be in 1..=32");
    let l = word4_linear(&[2, 10, 18, 24]);
    let lp = word4_linear(&[13, 23]);
    let rounds = (0..n)
        .map(|i| {
            let mut layers = vec![
                Layer::Arx {
                    word_bits: 32,
                    ops: vec![
                        ArxOp::Xor { dst: 4, a: 1, b: 2 },
                        ArxOp::Xor { dst: 4, a: 4, b: 3 },
                        ArxOp::XorKey {
                            dst: 4,
                            round_key: i + 1,
                            word: 0,
                        },
                    ],
                },
                Layer::SboxParallel {
                    sbox: SboxId(0),
                    width_bits: 8,
                    count: 4,
                    bit_offset: 128,
                },
                Layer::LinearGf2 { matrix: l.clone() },
                Layer::Arx {
                    word_bits: 32,
                    ops: vec![
                        ArxOp::Xor { dst: 4, a: 4, b: 0 },
                        ArxOp::Copy { dst: 0, src: 1 },
                        ArxOp::Copy { dst: 1, src: 2 },
                        ArxOp::Copy { dst: 2, src: 3 },
                        ArxOp::Copy { dst: 3, src: 4 },
                    ],
                },
            ];
            if i + 1 == n {
                layers.push(Layer::Arx {
                    word_bits: 32,
                    ops: vec![
                        ArxOp::Copy { dst: 4, src: 0 },
                        ArxOp::Copy { dst: 0, src: 3 },
                        ArxOp::Copy { dst: 3, src: 4 },
                        ArxOp::Copy { dst: 4, src: 1 },
                        ArxOp::Copy { dst: 1, src: 2 },
                        ArxOp::Copy { dst: 2, src: 4 },
                    ],
                });
            }
            round(layers)
        })
        .collect();
    let steps = (1..=n)
        .map(|s| {
            let mut ops = Vec::new();
            if s == 1 {
                for (j, &fk) in FK.iter().enumerate() {
                    ops.push(ArxOp::XorConst {
                        dst: j,
                        value: fk as u64,
                    });
                }
            }
            ops.push(ArxOp::Xor { dst: 4, a: 1, b: 2 });
            ops.push(ArxOp::Xor { dst: 4, a: 4, b: 3 });
            ops.push(ArxOp::XorConst {
                dst: 4,
                value: CK[s - 1] as u64,
            });
            vec![
                Layer::Arx { word_bits: 32, ops },
                Layer::SboxParallel {
                    sbox: SboxId(0),
                    width_bits: 8,
                    count: 4,
                    bit_offset: 128,
                },
                Layer::LinearGf2 { matrix: lp.clone() },
                Layer::Arx {
                    word_bits: 32,
                    ops: vec![
                        ArxOp::Xor { dst: 4, a: 4, b: 0 },
                        ArxOp::Copy { dst: 0, src: 1 },
                        ArxOp::Copy { dst: 1, src: 2 },
                        ArxOp::Copy { dst: 2, src: 3 },
                        ArxOp::Copy { dst: 3, src: 4 },
                    ],
                },
            ]
        })
        .collect();
    Primitive {
        name: format!("SM4-{n}r"),
        block_bits: 128,
        key_bits: 128,
        scratch_bits: 32,
        block_codec: Codec::big(32),
        key_codec: Codec::big(32),
        sboxes: vec![sbox_from_u8(8, &SBOX)],
        rounds,
        key_schedule: KeySchedule::Nonlinear {
            state_bits: 160,
            steps,
            extract_offset: 96,
            round_key_bits: 32,
        },
        feed_forward: FeedForward::None,
        kind: Kind::Feistel,
    }
}

/// Full SM4 (32 rounds).
pub fn sm4() -> Primitive {
    reduced(32)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::sym_ir::eval;
    use crate::cryptanalysis::sym_ir::primitives::testutil::{h, rand_vec, rng, RANDOM_PAIRS};
    use crate::symmetric::sm4 as r;

    /// Independent reduced-round reference (round parameter) from the
    /// reference module's `t`, `t_prime`, `FK`, `CK` helpers.
    fn reference(key: &[u8], pt: &[u8], n: usize) -> Vec<u8> {
        let w = |b: &[u8], i: usize| u32::from_be_bytes(b[4 * i..4 * i + 4].try_into().unwrap());
        let mut k = [0u32; 4];
        for (i, ki) in k.iter_mut().enumerate() {
            *ki = w(key, i) ^ r::FK[i];
        }
        let mut rk = Vec::new();
        for i in 0..n {
            let nk = k[0] ^ r::t_prime(k[1] ^ k[2] ^ k[3] ^ r::CK[i]);
            rk.push(nk);
            k = [k[1], k[2], k[3], nk];
        }
        let mut x = [w(pt, 0), w(pt, 1), w(pt, 2), w(pt, 3)];
        for key in rk {
            let nx = x[0] ^ r::t(x[1] ^ x[2] ^ x[3] ^ key);
            x = [x[1], x[2], x[3], nx];
        }
        [x[3], x[2], x[1], x[0]]
            .iter()
            .flat_map(|v| v.to_be_bytes())
            .collect()
    }

    #[test]
    fn standard_vector() {
        // GB/T 32907-2016 Appendix A.1 (key = plaintext), as pinned by
        // symmetric/sm4.rs tests.
        let k = h("0123456789abcdeffedcba9876543210");
        assert_eq!(eval(&sm4(), &k, &k), h("681edf34d206965e86b3e94f536e4246"));
    }

    #[test]
    fn full_matches_symmetric_sm4_random() {
        let p = sm4();
        p.validate().unwrap();
        let mut g = rng(0x8101);
        for _ in 0..RANDOM_PAIRS {
            let (k, pt) = (rand_vec(&mut g, 16), rand_vec(&mut g, 16));
            let want = r::encrypt_block(
                &k.as_slice().try_into().unwrap(),
                &pt.as_slice().try_into().unwrap(),
            );
            assert_eq!(eval(&p, &k, &pt), want.to_vec());
        }
    }

    #[test]
    fn reduced_matches_independent_round_reference() {
        let mut g = rng(0x8102);
        for n in [1usize, 2, 3, 4, 5, 8, 16, 31, 32] {
            let p = reduced(n);
            p.validate().unwrap();
            for _ in 0..200 {
                let (k, pt) = (rand_vec(&mut g, 16), rand_vec(&mut g, 16));
                assert_eq!(eval(&p, &k, &pt), reference(&k, &pt, n), "n={n}");
            }
        }
    }

    /// draft-ribose-cfrg-sm4-10, A.2.1 ECB examples 1 and 2 (first block).
    #[test]
    fn draft_ribose_ecb_examples() {
        let pt = h("aaaaaaaabbbbbbbbccccccccdddddddd");
        assert_eq!(
            eval(&sm4(), &h("0123456789abcdeffedcba9876543210"), &pt),
            h("5ec8143de509cff7b5179f8f474b8619")
        );
        assert_eq!(
            eval(&sm4(), &h("fedcba98765432100123456789abcdef"), &pt),
            h("c5876897e4a59bbba72a10c83872245b")
        );
    }
}
