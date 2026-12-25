//! GIFT-64 and GIFT-128 as [`Primitive`]s (Banik et al., CHES 2017, eprint
//! 2017/622), matching `symmetric::gift`.
//!
//! Block and key are read as big-endian integers so that state bit `i` is
//! the paper's `b_i` and key bit `i` is `K_i`. Round: `SubCells`
//! (4-bit S-box), `PermBits` ([`Layer::Permute`]), `AddRoundKey` (the round
//! key has block-width bits, with the `U`/`V` words in bit positions
//! `4i+1`/`4i` for GIFT-64 and `4i+2`/`4i+1` for GIFT-128 and zeros
//! elsewhere), then the round constant and the fixed top bit
//! ([`Layer::AddConst`]).
//!
//! The key schedule rotates eight 16-bit words and is GF(2)-linear in the
//! key, so it is a [`KeySchedule::Linear`] matrix derived by running the
//! word-level update on unit vectors. There is no final-round variation, so
//! `reduced(n)` is the first `n` rounds.

use super::{round, sbox_from_u8};
use crate::cryptanalysis::sym_ir::{
    Codec, FeedForward, Gf2Matrix, KeySchedule, Kind, Layer, Primitive, SboxId,
};
use crate::symmetric::gift::{GS, P128, P64, RC};

/// One step of the key-state update `K <- (k1>>>2) || (k0>>>12) || k7..k2`.
fn update(w: [u16; 8]) -> [u16; 8] {
    [
        w[2],
        w[3],
        w[4],
        w[5],
        w[6],
        w[7],
        w[0].rotate_right(12),
        w[1].rotate_right(2),
    ]
}

fn build(name: &str, n_bits: usize, total_rounds: usize, n: usize) -> Primitive {
    assert!(
        (1..=total_rounds).contains(&n),
        "n must be in 1..={total_rounds}"
    );
    let p: &[u8] = if n_bits == 64 { &P64 } else { &P128 };
    let mut perm = vec![0usize; n_bits];
    for (i, &d) in p.iter().enumerate() {
        perm[d as usize] = i;
    }
    let top = n_bits - 1;
    let rounds = (0..n)
        .map(|r| {
            let rc = RC[r] as u64;
            // rc bit 0..5 -> state bits 3, 7, 11, 15, 19, 23.
            let mut v = 0u64;
            for t in 0..6 {
                v |= ((rc >> t) & 1) << (4 * t + 3);
            }
            round(vec![
                Layer::SboxParallel {
                    sbox: SboxId(0),
                    width_bits: 4,
                    count: n_bits / 4,
                    bit_offset: 0,
                },
                Layer::Permute { perm: perm.clone() },
                Layer::AddRoundKey {
                    round_key: r,
                    bit_offset: 0,
                },
                Layer::AddConst {
                    bit_offset: 0,
                    bits: 24,
                    value: v,
                },
                Layer::AddConst {
                    bit_offset: top,
                    bits: 1,
                    value: 1,
                },
            ])
        })
        .collect();
    let mut matrix = Gf2Matrix::zero(n * n_bits, 128);
    for b in 0..128 {
        let mut w = [0u16; 8];
        w[b / 16] = 1 << (b % 16);
        for r in 0..n {
            let (u_words, v_words): (&[usize], &[usize]) = if n_bits == 64 {
                (&[1], &[0])
            } else {
                (&[4, 5], &[0, 1])
            };
            let (uo, vo) = if n_bits == 64 { (1, 0) } else { (2, 1) };
            for (words, off) in [(u_words, uo), (v_words, vo)] {
                for (k, &wi) in words.iter().enumerate() {
                    for t in 0..16 {
                        if (w[wi] >> t) & 1 == 1 {
                            let i = 16 * k + t;
                            matrix.set(r * n_bits + 4 * i + off, b, true);
                        }
                    }
                }
            }
            w = update(w);
        }
    }
    Primitive {
        name: format!("{name}-{n}r"),
        block_bits: n_bits,
        key_bits: 128,
        scratch_bits: 0,
        block_codec: Codec::big(n_bits),
        key_codec: Codec::big(128),
        sboxes: vec![sbox_from_u8(4, &GS)],
        rounds,
        key_schedule: KeySchedule::Linear {
            matrix,
            round_key_bits: n_bits,
        },
        feed_forward: FeedForward::None,
        kind: Kind::Spn,
    }
}

/// GIFT-64-128 reduced to its first `n` rounds (`1..=28`).
pub fn reduced_64(n: usize) -> Primitive {
    build("GIFT-64", 64, 28, n)
}

/// GIFT-128-128 reduced to its first `n` rounds (`1..=40`).
pub fn reduced_128(n: usize) -> Primitive {
    build("GIFT-128", 128, 40, n)
}

/// Full GIFT-64 (`symmetric::gift::Gift64`, 28 rounds).
pub fn gift64() -> Primitive {
    reduced_64(28)
}

/// Full GIFT-128 (`symmetric::gift::Gift128`, 40 rounds).
pub fn gift128() -> Primitive {
    reduced_128(40)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::sym_ir::eval;
    use crate::cryptanalysis::sym_ir::primitives::testutil::{h, rand_vec, rng, RANDOM_PAIRS};
    use crate::symmetric::gift as r;

    /// Reduced-round reference over the reference module's helpers, with a
    /// round parameter (`n_bits` = 64 or 128).
    fn reference(key: &[u8], pt: &[u8], n: usize, n_bits: usize) -> Vec<u8> {
        let mut w = r::key_to_words(key.try_into().unwrap());
        let mut bits = vec![0u8; n_bits];
        for i in 0..n_bits {
            let pos = n_bits - 1 - i;
            bits[i] = (pt[pos / 8] >> (7 - (pos % 8))) & 1;
        }
        for rd in 0..n {
            for i in 0..n_bits / 4 {
                let x = (bits[4 * i + 3] << 3)
                    | (bits[4 * i + 2] << 2)
                    | (bits[4 * i + 1] << 1)
                    | bits[4 * i];
                let y = r::GS[x as usize];
                for t in 0..4 {
                    bits[4 * i + t] = (y >> t) & 1;
                }
            }
            let p: &[u8] = if n_bits == 64 { &r::P64 } else { &r::P128 };
            let mut nb = vec![0u8; n_bits];
            for i in 0..n_bits {
                nb[p[i] as usize] = bits[i];
            }
            bits = nb;
            if n_bits == 64 {
                for i in 0..16 {
                    bits[4 * i + 1] ^= ((w[1] >> i) & 1) as u8;
                    bits[4 * i] ^= ((w[0] >> i) & 1) as u8;
                }
            } else {
                let u = ((w[5] as u32) << 16) | w[4] as u32;
                let v = ((w[1] as u32) << 16) | w[0] as u32;
                for i in 0..32 {
                    bits[4 * i + 2] ^= ((u >> i) & 1) as u8;
                    bits[4 * i + 1] ^= ((v >> i) & 1) as u8;
                }
            }
            r::update_key(&mut w);
            let rc = r::RC[rd];
            bits[n_bits - 1] ^= 1;
            for (t, pos) in [3usize, 7, 11, 15, 19, 23].into_iter().enumerate() {
                bits[pos] ^= (rc >> t) & 1;
            }
        }
        let mut out = vec![0u8; n_bits / 8];
        for i in 0..n_bits {
            if bits[i] != 0 {
                let pos = n_bits - 1 - i;
                out[pos / 8] |= 1 << (7 - (pos % 8));
            }
        }
        out
    }

    #[test]
    fn zero_vectors() {
        // Vectors pinned by symmetric/gift.rs tests (zero key, zero block).
        assert_eq!(
            eval(&gift64(), &[0u8; 16], &[0u8; 8]),
            h("f62bc3ef34f775ac")
        );
        assert_eq!(
            eval(&gift128(), &[0u8; 16], &[0u8; 16]),
            h("cd0bd738388ad3f668b15a36ceb6ff92")
        );
    }

    #[test]
    fn full_matches_symmetric_gift_random() {
        let (p64, p128) = (gift64(), gift128());
        p64.validate().unwrap();
        p128.validate().unwrap();
        let mut g = rng(0x6101);
        for _ in 0..RANDOM_PAIRS {
            let k = rand_vec(&mut g, 16);
            let pt = rand_vec(&mut g, 8);
            let mut b: [u8; 8] = pt.clone().try_into().unwrap();
            r::Gift64::new(k.as_slice().try_into().unwrap()).encrypt_block(&mut b);
            assert_eq!(eval(&p64, &k, &pt), b.to_vec());
            let pt = rand_vec(&mut g, 16);
            let mut b: [u8; 16] = pt.clone().try_into().unwrap();
            r::Gift128::new(k.as_slice().try_into().unwrap()).encrypt_block(&mut b);
            assert_eq!(eval(&p128, &k, &pt), b.to_vec());
        }
    }

    #[test]
    fn reduced_matches_independent_round_reference() {
        let mut g = rng(0x6102);
        // The reference loop itself reproduces the full cipher.
        let k = rand_vec(&mut g, 16);
        let pt = rand_vec(&mut g, 8);
        let mut b: [u8; 8] = pt.clone().try_into().unwrap();
        r::Gift64::new(k.as_slice().try_into().unwrap()).encrypt_block(&mut b);
        assert_eq!(reference(&k, &pt, 28, 64), b.to_vec());
        for n in [1usize, 2, 3, 5, 8, 13, 27, 28] {
            let p = reduced_64(n);
            p.validate().unwrap();
            for _ in 0..200 {
                let (k, pt) = (rand_vec(&mut g, 16), rand_vec(&mut g, 8));
                assert_eq!(eval(&p, &k, &pt), reference(&k, &pt, n, 64), "64 n={n}");
            }
        }
        for n in [1usize, 2, 3, 5, 8, 21, 39, 40] {
            let p = reduced_128(n);
            p.validate().unwrap();
            for _ in 0..200 {
                let (k, pt) = (rand_vec(&mut g, 16), rand_vec(&mut g, 16));
                assert_eq!(eval(&p, &k, &pt), reference(&k, &pt, n, 128), "128 n={n}");
            }
        }
    }
}
