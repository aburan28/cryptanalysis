//! AES-192 and AES-256 as [`Primitive`]s (FIPS 197), sharing the round
//! structure of [`aes128`](super::aes128): round `i` is `[AddRoundKey(0) if
//! i = 1, SubBytes, ShiftRows, MixColumns (omitted in the last round unless
//! requested), AddRoundKey(i)]`.
//!
//! The key schedule is a [`KeySchedule::Nonlinear`] register of the `nk`-word
//! sliding window `w_j..w_{j+nk-1}` (words 0..nk), the four newly computed
//! words (words nk..nk+4) and one scratch word. Step `s` computes
//! `w_{j+nk..j+nk+3}` (`j = 4(s-1)`, `w_i = w_{i-nk} ^ f(w_{i-1})` with `f` =
//! RotWord, SubWord and `Rcon` when `nk | i`, SubWord alone when `nk = 8`
//! and `i = 4 mod 8`) and slides the window by four words, so after `s`
//! steps the first four words are round key `s`.
//!
//! `symmetric::aes` has no AES-192 (it supports 16- and 32-byte keys only),
//! so AES-192 is gated against a size-generic reference in this file's
//! tests, which is itself checked against `symmetric::aes` for AES-128 and
//! AES-256.

use super::aes128::{mix_columns_matrix, shift_rows_perm};
use super::{round, sbox_from_u8};
use crate::cryptanalysis::aes::reduced::{RCON, SBOX};
use crate::cryptanalysis::sym_ir::{
    ArxOp, Codec, FeedForward, KeySchedule, Kind, Layer, Primitive, SboxId,
};

/// AES with an `nk`-word key (`nk` = 6 or 8) and `nr` rounds
/// (`1..=nk + 6`); the last round omits MixColumns unless
/// `last_round_mix_columns`.
fn build(nk: usize, nr: usize, last_round_mix_columns: bool) -> Primitive {
    assert!(nk == 6 || nk == 8, "nk must be 6 or 8");
    assert!((1..=nk + 6).contains(&nr), "nr must be in 1..={}", nk + 6);
    let mc = mix_columns_matrix();
    let sr = shift_rows_perm();
    let mut rounds = Vec::new();
    for i in 1..=nr {
        let mut layers = Vec::new();
        if i == 1 {
            layers.push(Layer::AddRoundKey {
                round_key: 0,
                bit_offset: 0,
            });
        }
        layers.push(Layer::SboxParallel {
            sbox: SboxId(0),
            width_bits: 8,
            count: 16,
            bit_offset: 0,
        });
        layers.push(Layer::Permute { perm: sr.clone() });
        if i < nr || last_round_mix_columns {
            layers.push(Layer::LinearGf2 { matrix: mc.clone() });
        }
        layers.push(Layer::AddRoundKey {
            round_key: i,
            bit_offset: 0,
        });
        rounds.push(round(layers));
    }
    let scratch = nk + 4;
    let sub = Layer::SboxParallel {
        sbox: SboxId(0),
        width_bits: 8,
        count: 4,
        bit_offset: 32 * scratch,
    };
    let steps = (1..=nr)
        .map(|s| {
            let j = 4 * (s - 1);
            let mut layers = Vec::new();
            let mut ops: Vec<ArxOp> = Vec::new();
            for t in 0..4 {
                let i = j + nk + t;
                let prev = if t == 0 { nk - 1 } else { nk + t - 1 };
                let rot = i.is_multiple_of(nk);
                if rot || (nk == 8 && i % 8 == 4) {
                    ops.push(ArxOp::Copy {
                        dst: scratch,
                        src: prev,
                    });
                    if rot {
                        ops.push(ArxOp::Rotl {
                            dst: scratch,
                            src: scratch,
                            k: 24,
                        });
                    }
                    layers.push(Layer::Arx {
                        word_bits: 32,
                        ops: std::mem::take(&mut ops),
                    });
                    layers.push(sub.clone());
                    if rot {
                        ops.push(ArxOp::XorConst {
                            dst: scratch,
                            value: RCON[i / nk] as u64,
                        });
                    }
                    ops.push(ArxOp::Xor {
                        dst: nk + t,
                        a: t,
                        b: scratch,
                    });
                } else {
                    ops.push(ArxOp::Xor {
                        dst: nk + t,
                        a: t,
                        b: prev,
                    });
                }
            }
            for t in 0..nk {
                ops.push(ArxOp::Copy { dst: t, src: t + 4 });
            }
            layers.push(Layer::Arx { word_bits: 32, ops });
            layers
        })
        .collect();
    Primitive {
        name: format!(
            "AES-{}-{nr}r{}",
            32 * nk,
            if last_round_mix_columns { "-mc" } else { "" }
        ),
        block_bits: 128,
        key_bits: 32 * nk,
        scratch_bits: 0,
        block_codec: Codec::BYTES,
        key_codec: Codec::BYTES,
        sboxes: vec![sbox_from_u8(8, &SBOX)],
        rounds,
        key_schedule: KeySchedule::Nonlinear {
            state_bits: 32 * (nk + 5),
            steps,
            extract_offset: 0,
            round_key_bits: 128,
        },
        feed_forward: FeedForward::None,
        kind: Kind::Spn,
    }
}

/// AES-192 with `nr` rounds (`1..=12`); the last round omits MixColumns
/// unless `last_round_mix_columns`. `reduced_192(12, false)` is FIPS 197
/// AES-192.
pub fn reduced_192(nr: usize, last_round_mix_columns: bool) -> Primitive {
    build(6, nr, last_round_mix_columns)
}

/// AES-256 with `nr` rounds (`1..=14`), as [`reduced_192`].
pub fn reduced_256(nr: usize, last_round_mix_columns: bool) -> Primitive {
    build(8, nr, last_round_mix_columns)
}

/// Full AES-192 (12 rounds).
pub fn aes192() -> Primitive {
    reduced_192(12, false)
}

/// Full AES-256 (14 rounds, `symmetric::aes` with a 32-byte key).
pub fn aes256() -> Primitive {
    reduced_256(14, false)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::aes::reduced::{bytes_to_state, state_to_bytes, RoundOps};
    use crate::cryptanalysis::sym_ir::eval;
    use crate::cryptanalysis::sym_ir::primitives::testutil::{h, rand_vec, rng, RANDOM_PAIRS};
    use crate::symmetric::aes as r;

    /// Size-generic AES with a round parameter, from the textbook key
    /// expansion and the shared round operations.
    fn generic(nk: usize, nr: usize, mc: bool, key: &[u8], pt: &[u8]) -> Vec<u8> {
        let total = 4 * (nr + 1);
        let mut w: Vec<[u8; 4]> = (0..nk)
            .map(|i| key[4 * i..4 * i + 4].try_into().unwrap())
            .collect();
        for i in nk..total {
            let mut t = w[i - 1];
            if i % nk == 0 {
                t = [t[1], t[2], t[3], t[0]].map(|b| SBOX[b as usize]);
                t[0] ^= RCON[i / nk];
            } else if nk == 8 && i % 8 == 4 {
                t = t.map(|b| SBOX[b as usize]);
            }
            let p = w[i - nk];
            w.push([p[0] ^ t[0], p[1] ^ t[1], p[2] ^ t[2], p[3] ^ t[3]]);
        }
        let rk = |i: usize| [w[4 * i], w[4 * i + 1], w[4 * i + 2], w[4 * i + 3]];
        let mut s = bytes_to_state(pt.try_into().unwrap());
        RoundOps::add_round_key(&mut s, &rk(0));
        for i in 1..=nr {
            RoundOps::sub_bytes(&mut s);
            RoundOps::shift_rows(&mut s);
            if i < nr || mc {
                RoundOps::mix_columns(&mut s);
            }
            RoundOps::add_round_key(&mut s, &rk(i));
        }
        state_to_bytes(&s).to_vec()
    }

    #[test]
    fn generic_reference_reproduces_symmetric_aes() {
        let mut g = rng(0xD101);
        for _ in 0..RANDOM_PAIRS {
            let pt = rand_vec(&mut g, 16);
            let k = rand_vec(&mut g, 16);
            let want = r::encrypt_block(
                pt.as_slice().try_into().unwrap(),
                &r::AesKey::Aes128(k.clone().try_into().unwrap()),
            );
            assert_eq!(generic(4, 10, false, &k, &pt), want.to_vec());
            let k = rand_vec(&mut g, 32);
            let want = r::encrypt_block(
                pt.as_slice().try_into().unwrap(),
                &r::AesKey::Aes256(k.clone().try_into().unwrap()),
            );
            assert_eq!(generic(8, 14, false, &k, &pt), want.to_vec());
        }
    }

    #[test]
    fn aes256_matches_symmetric_aes_vectors_and_random() {
        let p = aes256();
        p.validate().unwrap();
        // FIPS 197 C.3, as pinned by symmetric/aes.rs tests.
        let key = h("000102030405060708090a0b0c0d0e0f101112131415161718191a1b1c1d1e1f");
        assert_eq!(
            eval(&p, &key, &h("00112233445566778899aabbccddeeff")),
            h("8ea2b7ca516745bfeafc49904b496089")
        );
        let mut g = rng(0xD102);
        for _ in 0..RANDOM_PAIRS {
            let (k, pt) = (rand_vec(&mut g, 32), rand_vec(&mut g, 16));
            let want = r::encrypt_block(
                pt.as_slice().try_into().unwrap(),
                &r::AesKey::Aes256(k.clone().try_into().unwrap()),
            );
            assert_eq!(eval(&p, &k, &pt), want.to_vec());
        }
    }

    /// AES-192 has no in-repo implementation; it is gated against the
    /// generic reference (validated above for nk = 4 and 8). The reference
    /// outputs are self-generated; FIPS 197 C.2 is pinned in
    /// `fips197_appendix_c2_aes192`.
    #[test]
    fn aes192_matches_generic_reference() {
        let p = aes192();
        p.validate().unwrap();
        let mut g = rng(0xD103);
        for _ in 0..RANDOM_PAIRS {
            let (k, pt) = (rand_vec(&mut g, 24), rand_vec(&mut g, 16));
            assert_eq!(eval(&p, &k, &pt), generic(6, 12, false, &k, &pt));
        }
    }

    #[test]
    fn reduced_round_variants_match_generic_reference() {
        let mut g = rng(0xD104);
        for (nk, max) in [(6usize, 12usize), (8, 14)] {
            for nr in 1..=max {
                for mc in [false, true] {
                    let p = build(nk, nr, mc);
                    p.validate().unwrap();
                    for _ in 0..50 {
                        let (k, pt) = (rand_vec(&mut g, 4 * nk), rand_vec(&mut g, 16));
                        assert_eq!(
                            eval(&p, &k, &pt),
                            generic(nk, nr, mc, &k, &pt),
                            "nk={nk} nr={nr} mc={mc}"
                        );
                    }
                }
            }
        }
    }

    /// AES-192 example vector of FIPS-197 (2001), Appendix C.2.
    #[test]
    fn fips197_appendix_c2_aes192() {
        let k = h("000102030405060708090a0b0c0d0e0f1011121314151617");
        let pt = h("00112233445566778899aabbccddeeff");
        assert_eq!(
            eval(&aes192(), &k, &pt),
            h("dda97ca4864cdfe06eaf70a0ec0d7191")
        );
    }
}
