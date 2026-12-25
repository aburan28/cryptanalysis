//! Simon (Beaulieu et al., 2013) as [`Primitive`]s.
//!
//! Block bytes are two little-endian `n`-bit words, `y` first then `x`
//! (state words 0 and 1); two further state words are scratch. Round:
//! `(x, y) <- (y ^ f(x) ^ k, x)` with `f(x) = (x<<<1 & x<<<8) ^ x<<<2`; the
//! round-key XOR is a [`Layer::AddRoundKey`] on scratch word 2 (the new
//! `x`). The key is `m` little-endian words `k_0..k_{m-1}`; the key register
//! holds them plus two scratch words and each step appends the next key word
//! with the `z_j` bit and constant `2^n - 4` XORed in.

use super::round;
use crate::cryptanalysis::sym_ir::{
    ArxOp, Codec, FeedForward, KeySchedule, Kind, Layer, Primitive,
};
use crate::symmetric::simon::Z_SIMON;

fn build(name: &str, n: usize, m: usize, t: usize, zj: usize) -> Primitive {
    assert!(
        (2..=4).contains(&m),
        "only m = 2, 3 and 4 key schedules are described"
    );
    let rounds = (0..t)
        .map(|i| {
            round(vec![
                Layer::Arx {
                    word_bits: n,
                    ops: vec![
                        ArxOp::Rotl {
                            dst: 2,
                            src: 1,
                            k: 1,
                        },
                        ArxOp::Rotl {
                            dst: 3,
                            src: 1,
                            k: 8,
                        },
                        ArxOp::And { dst: 2, a: 2, b: 3 },
                        ArxOp::Rotl {
                            dst: 3,
                            src: 1,
                            k: 2,
                        },
                        ArxOp::Xor { dst: 2, a: 2, b: 3 },
                        ArxOp::Xor { dst: 2, a: 2, b: 0 },
                    ],
                },
                Layer::AddRoundKey {
                    round_key: i,
                    bit_offset: 2 * n,
                },
                Layer::Arx {
                    word_bits: n,
                    ops: vec![
                        ArxOp::Copy { dst: 0, src: 1 },
                        ArxOp::Copy { dst: 1, src: 2 },
                    ],
                },
            ])
        })
        .collect();
    let c: u64 = if n == 64 {
        !3u64
    } else {
        ((1u64 << n) - 1) & !3
    };
    let z = Z_SIMON[zj];
    // Register words: 0..m = window k_i..k_{i+m-1}; m, m+1 = scratch.
    let steps = (0..t - 1)
        .map(|i| {
            let zbit = (z >> (i % 62)) & 1;
            let mut ops = vec![ArxOp::Rotl {
                dst: m,
                src: m - 1,
                k: n - 3,
            }];
            if m == 4 {
                ops.push(ArxOp::Xor { dst: m, a: m, b: 1 });
            }
            ops.push(ArxOp::Rotl {
                dst: m + 1,
                src: m,
                k: n - 1,
            });
            ops.push(ArxOp::Xor {
                dst: m,
                a: m,
                b: m + 1,
            });
            ops.push(ArxOp::Xor { dst: m, a: m, b: 0 });
            ops.push(ArxOp::XorConst {
                dst: m,
                value: c ^ zbit,
            });
            for j in 0..m {
                ops.push(ArxOp::Copy { dst: j, src: j + 1 });
            }
            vec![Layer::Arx { word_bits: n, ops }]
        })
        .collect();
    Primitive {
        name: name.into(),
        block_bits: 2 * n,
        key_bits: m * n,
        scratch_bits: 2 * n,
        block_codec: Codec::little(n),
        key_codec: Codec::little(n),
        sboxes: vec![],
        rounds,
        key_schedule: KeySchedule::Nonlinear {
            state_bits: (m + 2) * n,
            steps,
            extract_offset: 0,
            round_key_bits: n,
        },
        feed_forward: FeedForward::None,
        kind: Kind::Feistel,
    }
}

/// Simon64/128: 64-bit block, 128-bit key, 44 rounds, `z_3`
/// (`symmetric::simon::Simon64_128`).
pub fn simon64_128() -> Primitive {
    build("SIMON64/128", 32, 4, 44, 3)
}

/// Simon128/128: 128-bit block, 128-bit key, 68 rounds, `z_2`
/// (`symmetric::simon::Simon128_128`).
pub fn simon128_128() -> Primitive {
    build("SIMON128/128", 64, 2, 68, 2)
}

/// Simon128/256: 128-bit block, 256-bit key, 72 rounds, `z_4`
/// (`symmetric::simon::Simon128_256`).
pub fn simon128_256() -> Primitive {
    build("SIMON128/256", 64, 4, 72, 4)
}

/// Simon32/64: 32-bit block, 64-bit key (`m = 4`), 32 rounds, `z_0`. There
/// is no implementation of this size in `symmetric::simon`; the description
/// is gated against an independent size-generic reference written in this
/// file's tests.
pub fn simon32_64() -> Primitive {
    build("SIMON32/64", 16, 4, 32, 0)
}

/// Simon48/72: 48-bit block, 72-bit key (`m = 3`), 36 rounds, `z_0`; gated
/// like [`simon32_64`].
pub fn simon48_72() -> Primitive {
    build("SIMON48/72", 24, 3, 36, 0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::sym_ir::eval;
    use crate::cryptanalysis::sym_ir::primitives::testutil::{rand_vec, rev, rng, RANDOM_PAIRS};
    use crate::symmetric::simon as r;

    /// Size-generic Simon written from the algorithm: block `(y, x)`
    /// (state words 0 and 1) and key `k_0..k_{m-1}`, little-endian `n`-bit
    /// words, `t` rounds, sequence `z_zj`.
    fn generic(n: usize, m: usize, t: usize, zj: usize, key: &[u8], pt: &[u8]) -> Vec<u8> {
        let nb = n / 8;
        let mask = if n == 64 { u64::MAX } else { (1u64 << n) - 1 };
        let rd = |v: &[u8], i: usize| {
            let mut w = [0u8; 8];
            w[..nb].copy_from_slice(&v[i * nb..(i + 1) * nb]);
            u64::from_le_bytes(w)
        };
        let rol = |x: u64, k: usize| ((x << k) | (x >> (n - k))) & mask;
        let ror = |x: u64, k: usize| rol(x, n - k);
        let z = Z_SIMON[zj];
        let mut k: Vec<u64> = (0..m).map(|i| rd(key, i)).collect();
        for i in m..t {
            let mut tmp = ror(k[i - 1], 3);
            if m == 4 {
                tmp ^= k[i - 3];
            }
            tmp ^= ror(tmp, 1);
            let zb = (z >> ((i - m) % 62)) & 1;
            k.push(k[i - m] ^ (mask ^ 3) ^ tmp ^ zb);
        }
        let (mut y, mut x) = (rd(pt, 0), rd(pt, 1));
        for rk in k.iter().take(t) {
            let f = (rol(x, 1) & rol(x, 8)) ^ rol(x, 2);
            let nx = y ^ f ^ rk;
            y = x;
            x = nx;
        }
        let mut out = Vec::new();
        for w in [y, x] {
            out.extend_from_slice(&w.to_le_bytes()[..nb]);
        }
        out
    }

    #[test]
    fn generic_reference_reproduces_existing_simon() {
        let mut g = rng(0xC101);
        for _ in 0..RANDOM_PAIRS {
            let (k, pt) = (rand_vec(&mut g, 16), rand_vec(&mut g, 8));
            let mut b: [u8; 8] = pt.clone().try_into().unwrap();
            r::Simon64_128::new(k.as_slice().try_into().unwrap()).encrypt_block(&mut b);
            assert_eq!(generic(32, 4, 44, 3, &k, &pt), b.to_vec());
            let pt = rand_vec(&mut g, 16);
            let mut b: [u8; 16] = pt.clone().try_into().unwrap();
            r::Simon128_128::new(k.as_slice().try_into().unwrap()).encrypt_block(&mut b);
            assert_eq!(generic(64, 2, 68, 2, &k, &pt), b.to_vec());
        }
    }

    /// Simon32/64 and Simon48/72 against the generic reference. Parameters
    /// `(n, m, T, z_j)` are the Simon paper's. The generic reference outputs
    /// are self-generated; the published vectors are pinned separately in
    /// `paper_vectors_small_sizes`.
    #[test]
    fn small_sizes_match_generic_reference() {
        let mut g = rng(0xC102);
        for (p, n, m, t, zj) in [
            (simon32_64(), 16usize, 4usize, 32usize, 0usize),
            (simon48_72(), 24, 3, 36, 0),
        ] {
            p.validate().unwrap();
            assert_eq!(p.rounds.len(), t);
            for _ in 0..RANDOM_PAIRS {
                let (k, pt) = (rand_vec(&mut g, m * n / 8), rand_vec(&mut g, n / 4));
                assert_eq!(
                    eval(&p, &k, &pt),
                    generic(n, m, t, zj, &k, &pt),
                    "{}",
                    p.name
                );
            }
            for rr in 1..t {
                let (k, pt) = (rand_vec(&mut g, m * n / 8), rand_vec(&mut g, n / 4));
                let want = generic(n, m, rr, zj, &k, &pt);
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
            eval(&simon32_64(), &rev("1918111009080100"), &rev("65656877")),
            rev("c69be9bb")
        );
        assert_eq!(
            eval(
                &simon48_72(),
                &rev("1211100a0908020100"),
                &rev("6120676e696c")
            ),
            rev("dae5ac292cac")
        );
    }
}
