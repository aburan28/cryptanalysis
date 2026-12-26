//! PRESENT-128 as a [`Primitive`] (Bogdanov et al., CHES 2007), matching
//! `symmetric::present::Present128`.
//!
//! Same data path as [`present80`](super::present80): block and key are
//! big-endian integers, round `i` is `[AddRoundKey(i-1), sBoxLayer, pLayer]`
//! with the final key addition in round 31. The key register is 128 bits:
//! rotate left by 61, S-boxes on bits 124..128 and 120..124, round counter
//! XORed into bits 62..67; round key `i` is register bits 64..128.
//! `reduced(n)` keeps the first `n` rounds and adds round key `n` as
//! post-whitening (the form `cipher_registry::primitive_by_name` produces for
//! `present80-Nr`).

use super::present80::p_layer_perm;
use super::{round, sbox_from_u8};
use crate::cryptanalysis::sym_ir::{
    Codec, FeedForward, KeySchedule, Kind, Layer, Primitive, SboxId,
};
use crate::symmetric::present::SBOX;

/// PRESENT-128 reduced to `n` rounds (`1..=31`) plus post-whitening with
/// round key `n`; `reduced(31)` is the full cipher.
pub fn reduced(n: usize) -> Primitive {
    assert!((1..=31).contains(&n), "n must be in 1..=31");
    let sbox_layer = Layer::SboxParallel {
        sbox: SboxId(0),
        width_bits: 4,
        count: 16,
        bit_offset: 0,
    };
    let rounds = (1..=n)
        .map(|i| {
            let mut l = vec![
                Layer::AddRoundKey {
                    round_key: i - 1,
                    bit_offset: 0,
                },
                sbox_layer.clone(),
                Layer::Permute {
                    perm: p_layer_perm(),
                },
            ];
            if i == n {
                l.push(Layer::AddRoundKey {
                    round_key: n,
                    bit_offset: 0,
                });
            }
            round(l)
        })
        .collect();
    let rot61: Vec<usize> = (0..128).map(|j| (j + 128 - 61) % 128).collect();
    let steps = (1..=n as u64)
        .map(|i| {
            vec![
                Layer::Permute {
                    perm: rot61.clone(),
                },
                Layer::SboxParallel {
                    sbox: SboxId(0),
                    width_bits: 4,
                    count: 2,
                    bit_offset: 120,
                },
                Layer::AddConst {
                    bit_offset: 62,
                    bits: 5,
                    value: i,
                },
            ]
        })
        .collect();
    Primitive {
        name: format!("PRESENT-128-{n}r"),
        block_bits: 64,
        key_bits: 128,
        scratch_bits: 0,
        block_codec: Codec::big(64),
        key_codec: Codec::big(128),
        sboxes: vec![sbox_from_u8(4, &SBOX)],
        rounds,
        key_schedule: KeySchedule::Nonlinear {
            state_bits: 128,
            steps,
            extract_offset: 64,
            round_key_bits: 64,
        },
        feed_forward: FeedForward::None,
        kind: Kind::Spn,
    }
}

/// Full PRESENT-128 (31 rounds plus post-whitening).
pub fn present128() -> Primitive {
    reduced(31)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::sym_ir::eval;
    use crate::cryptanalysis::sym_ir::primitives::testutil::{rand_vec, rng, RANDOM_PAIRS};
    use crate::symmetric::present as r;

    /// Reference with a round parameter: the reference module's layers over
    /// its own round keys.
    fn reference(key: &[u8], pt: &[u8], n: usize) -> Vec<u8> {
        let c = r::Present128::new(key.try_into().unwrap());
        let mut s = u64::from_be_bytes(pt.try_into().unwrap());
        for i in 0..n {
            s ^= c.round_keys[i];
            s = r::p_layer(r::s_layer(s));
        }
        s ^= c.round_keys[n];
        s.to_be_bytes().to_vec()
    }

    #[test]
    fn full_matches_symmetric_present128_random() {
        let p = present128();
        p.validate().unwrap();
        let mut g = rng(0xE101);
        for _ in 0..RANDOM_PAIRS {
            let (k, pt) = (rand_vec(&mut g, 16), rand_vec(&mut g, 8));
            let mut b: [u8; 8] = pt.clone().try_into().unwrap();
            r::Present128::new(k.as_slice().try_into().unwrap()).encrypt_block(&mut b);
            assert_eq!(eval(&p, &k, &pt), b.to_vec());
        }
        // All-zero and all-one key/block corners.
        for (k, b) in [
            ([0u8; 16], [0u8; 8]),
            ([0xFF; 16], [0xFF; 8]),
            ([0xFF; 16], [0u8; 8]),
            ([0u8; 16], [0xFF; 8]),
        ] {
            let mut want = b;
            r::Present128::new(&k).encrypt_block(&mut want);
            assert_eq!(eval(&p, &k, &b), want.to_vec());
        }
    }

    #[test]
    fn reduced_matches_round_parameterised_reference() {
        let mut g = rng(0xE102);
        for n in [1usize, 2, 3, 5, 10, 20, 30, 31] {
            let p = reduced(n);
            p.validate().unwrap();
            for _ in 0..200 {
                let (k, pt) = (rand_vec(&mut g, 16), rand_vec(&mut g, 8));
                assert_eq!(eval(&p, &k, &pt), reference(&k, &pt, n), "n={n}");
            }
        }
    }
}
