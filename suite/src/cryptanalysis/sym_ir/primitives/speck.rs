//! Speck (Beaulieu et al., 2013) as [`Primitive`]s.
//!
//! Block bytes are two little-endian `n`-bit words, `y` first then `x`
//! (state words 0 and 1); the key is `m` little-endian words `k_0, l_0,
//! ..., l_{m-2}` (key-register words `0..m`). Round: `x = (x >>> 8) + y`,
//! `x ^= k`, `y = (y <<< 3) ^ x`; the round-key XOR is a
//! [`Layer::AddRoundKey`] at bit offset `n`. The key register has one
//! scratch word.

use super::round;
use crate::cryptanalysis::sym_ir::{
    ArxOp, Codec, FeedForward, KeySchedule, Kind, Layer, Primitive,
};

fn build(name: &str, n: usize, m: usize, t: usize, alpha: usize, beta: usize) -> Primitive {
    let rounds = (0..t)
        .map(|i| {
            round(vec![
                Layer::Arx {
                    word_bits: n,
                    ops: vec![
                        ArxOp::Rotl {
                            dst: 1,
                            src: 1,
                            k: n - alpha,
                        },
                        ArxOp::Add { dst: 1, a: 1, b: 0 },
                    ],
                },
                Layer::AddRoundKey {
                    round_key: i,
                    bit_offset: n,
                },
                Layer::Arx {
                    word_bits: n,
                    ops: vec![
                        ArxOp::Rotl {
                            dst: 0,
                            src: 0,
                            k: beta,
                        },
                        ArxOp::Xor { dst: 0, a: 0, b: 1 },
                    ],
                },
            ])
        })
        .collect();
    // Register words: 0 = k, 1..m = l_0..l_{m-2}, m = scratch.
    let steps = (0..t - 1)
        .map(|i| {
            let mut ops = vec![
                ArxOp::Rotl {
                    dst: m,
                    src: 1,
                    k: n - alpha,
                },
                ArxOp::Add { dst: m, a: 0, b: m },
                ArxOp::XorConst {
                    dst: m,
                    value: i as u64,
                },
                ArxOp::Rotl {
                    dst: 0,
                    src: 0,
                    k: beta,
                },
                ArxOp::Xor { dst: 0, a: 0, b: m },
            ];
            for j in 1..m - 1 {
                ops.push(ArxOp::Copy { dst: j, src: j + 1 });
            }
            ops.push(ArxOp::Copy { dst: m - 1, src: m });
            vec![Layer::Arx { word_bits: n, ops }]
        })
        .collect();
    Primitive {
        name: name.into(),
        block_bits: 2 * n,
        key_bits: m * n,
        scratch_bits: 0,
        block_codec: Codec::little(n),
        key_codec: Codec::little(n),
        sboxes: vec![],
        rounds,
        key_schedule: KeySchedule::Nonlinear {
            state_bits: (m + 1) * n,
            steps,
            extract_offset: 0,
            round_key_bits: n,
        },
        feed_forward: FeedForward::None,
        kind: Kind::Arx,
    }
}

/// Speck64/128: 64-bit block, 128-bit key, 27 rounds
/// (`symmetric::speck::Speck64_128`).
pub fn speck64_128() -> Primitive {
    build("SPECK64/128", 32, 4, 27, 8, 3)
}

/// Speck128/128: 128-bit block, 128-bit key, 32 rounds
/// (`symmetric::speck::Speck128_128`).
pub fn speck128_128() -> Primitive {
    build("SPECK128/128", 64, 2, 32, 8, 3)
}

/// Speck128/256: 128-bit block, 256-bit key, 34 rounds
/// (`symmetric::speck::Speck128_256`).
pub fn speck128_256() -> Primitive {
    build("SPECK128/256", 64, 4, 34, 8, 3)
}

/// Speck32/64: 32-bit block, 64-bit key (`m = 4` words), 22 rounds, rotation
/// amounts `(alpha, beta) = (7, 2)`. There is no implementation of this size
/// in `symmetric::speck`; the description is gated against an independent
/// size-generic reference written in this file's tests (see there for the
/// provenance of the parameters and vectors).
pub fn speck32_64() -> Primitive {
    build("SPECK32/64", 16, 4, 22, 7, 2)
}

/// Speck48/72: 48-bit block, 72-bit key (`m = 3`), 22 rounds,
/// `(alpha, beta) = (8, 3)`; gated like [`speck32_64`].
pub fn speck48_72() -> Primitive {
    build("SPECK48/72", 24, 3, 22, 8, 3)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::sym_ir::eval;
    use crate::cryptanalysis::sym_ir::primitives::testutil::{rand_vec, rev, rng, RANDOM_PAIRS};
    use crate::symmetric::speck as r;

    /// Size-generic Speck written from the algorithm (words are `n`-bit,
    /// bytes little-endian; block `(y, x)`, key `(k_0, l_0, .. l_{m-2})`),
    /// with `t` rounds.
    fn generic(n: usize, m: usize, t: usize, a: usize, b: usize, key: &[u8], pt: &[u8]) -> Vec<u8> {
        let nb = n / 8;
        let mask = if n == 64 { u64::MAX } else { (1u64 << n) - 1 };
        let rd = |v: &[u8], i: usize| {
            let mut w = [0u8; 8];
            w[..nb].copy_from_slice(&v[i * nb..(i + 1) * nb]);
            u64::from_le_bytes(w)
        };
        let ror = |x: u64, k: usize| ((x >> k) | (x << (n - k))) & mask;
        let rol = |x: u64, k: usize| ((x << k) | (x >> (n - k))) & mask;
        let mut ks = vec![rd(key, 0)];
        let mut l: Vec<u64> = (1..m).map(|i| rd(key, i)).collect();
        for i in 0..t - 1 {
            let new_l = (ks[i].wrapping_add(ror(l[i], a)) & mask) ^ i as u64;
            l.push(new_l);
            ks.push(rol(ks[i], b) ^ new_l);
        }
        let (mut y, mut x) = (rd(pt, 0), rd(pt, 1));
        for k in ks {
            x = (ror(x, a).wrapping_add(y) & mask) ^ k;
            y = rol(y, b) ^ x;
        }
        let mut out = Vec::new();
        for w in [y, x] {
            out.extend_from_slice(&w.to_le_bytes()[..nb]);
        }
        out
    }

    #[test]
    fn generic_reference_reproduces_existing_speck() {
        // The size-generic reference is itself checked against the in-repo
        // 64/128 and 128/128 implementations before it gates new sizes.
        let mut g = rng(0xB101);
        for _ in 0..RANDOM_PAIRS {
            let (k, pt) = (rand_vec(&mut g, 16), rand_vec(&mut g, 8));
            let mut b: [u8; 8] = pt.clone().try_into().unwrap();
            r::Speck64_128::new(k.as_slice().try_into().unwrap()).encrypt_block(&mut b);
            assert_eq!(generic(32, 4, 27, 8, 3, &k, &pt), b.to_vec());
            let pt = rand_vec(&mut g, 16);
            let mut b: [u8; 16] = pt.clone().try_into().unwrap();
            r::Speck128_128::new(k.as_slice().try_into().unwrap()).encrypt_block(&mut b);
            assert_eq!(generic(64, 2, 32, 8, 3, &k, &pt), b.to_vec());
        }
    }

    /// Speck32/64 and Speck48/72 against the generic reference: 1,000
    /// seeded random pairs and every reduced round count. The parameters
    /// (`n, m, T, alpha, beta`) are the Speck paper's. The generic
    /// reference outputs are self-generated; the published vectors are pinned
    /// separately in `paper_vectors_small_sizes`.
    #[test]
    fn small_sizes_match_generic_reference() {
        let mut g = rng(0xB102);
        for (p, n, m, t, a, b) in [
            (speck32_64(), 16usize, 4usize, 22usize, 7usize, 2usize),
            (speck48_72(), 24, 3, 22, 8, 3),
        ] {
            p.validate().unwrap();
            assert_eq!(p.rounds.len(), t);
            for _ in 0..RANDOM_PAIRS {
                let (k, pt) = (rand_vec(&mut g, m * n / 8), rand_vec(&mut g, n / 4));
                assert_eq!(
                    eval(&p, &k, &pt),
                    generic(n, m, t, a, b, &k, &pt),
                    "{}",
                    p.name
                );
            }
            for rr in 1..t {
                let (k, pt) = (rand_vec(&mut g, m * n / 8), rand_vec(&mut g, n / 4));
                let want = generic(n, m, rr, a, b, &k, &pt);
                assert_eq!(
                    crate::cryptanalysis::sym_ir::eval_rounds(&p, &k, &pt, rr),
                    want
                );
            }
        }
    }

    /// Published vectors of Beaulieu et al., "The SIMON and SPECK families
    /// of lightweight block ciphers", ePrint 2013/404 (appendix), as
    /// transcribed in inmcm/Simon_Speck_Ciphers `test_simonspeck.py`. The
    /// paper writes big-endian integers; the whole byte string reversed is the
    /// little-endian word layout of this description (`y` first).
    #[test]
    fn paper_vectors_small_sizes() {
        assert_eq!(
            eval(&speck32_64(), &rev("1918111009080100"), &rev("6574694c")),
            rev("a86842f2")
        );
        assert_eq!(
            eval(
                &speck48_72(),
                &rev("1211100a0908020100"),
                &rev("20796c6c6172")
            ),
            rev("c049a5385adc")
        );
    }
}
