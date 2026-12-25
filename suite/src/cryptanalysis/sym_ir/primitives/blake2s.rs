//! The BLAKE2s compression function F (RFC 7693 section 3.2) as a
//! [`Primitive`], the 32-bit counterpart of [`blake2b`](super::blake2b)
//! with the same conventions.
//!
//! The *block* is the 256-bit chaining value `h` (eight little-endian
//! 32-bit words) and the *key* is the 64-byte message block (sixteen
//! little-endian words, one [`KeySchedule::Independent`] round key). The
//! 16-word working vector `v` is the state (words 8..16 scratch);
//! round 1 begins with `v[8..16] = IV`, `v[12] ^= t_lo`, `v[13] ^= t_hi`,
//! `v[14] ^= !0` if last, where `t` and the flag are constructor
//! parameters. `G` rotates right by 16, 12, 8, 7. The last listed round ends
//! with the fold `v[i] ^= v[i+8]` and the feed-forward XORs `h`, so
//! `eval(&rounds(10), m, h)` equals `hash::blake2s::compress` (`t = 0`,
//! not last).

use super::round;
use crate::cryptanalysis::sym_ir::{
    ArxOp, Codec, FeedForward, KeySchedule, Kind, Layer, Primitive,
};
use crate::hash::blake2s::{IV, SIGMA};

/// `G` on registers `[a, b, c, d]` with message words `x`, `y`.
fn g(ops: &mut Vec<ArxOp>, [a, b, c, d]: [usize; 4], x: usize, y: usize) {
    let key = |dst, word| ArxOp::AddKey {
        dst,
        round_key: 0,
        word,
    };
    ops.push(ArxOp::Add { dst: a, a, b });
    ops.push(key(a, x));
    ops.push(ArxOp::Xor { dst: d, a: d, b: a });
    ops.push(ArxOp::Rotl {
        dst: d,
        src: d,
        k: 16,
    });
    ops.push(ArxOp::Add { dst: c, a: c, b: d });
    ops.push(ArxOp::Xor { dst: b, a: b, b: c });
    ops.push(ArxOp::Rotl {
        dst: b,
        src: b,
        k: 20,
    });
    ops.push(ArxOp::Add { dst: a, a, b });
    ops.push(key(a, y));
    ops.push(ArxOp::Xor { dst: d, a: d, b: a });
    ops.push(ArxOp::Rotl {
        dst: d,
        src: d,
        k: 24,
    });
    ops.push(ArxOp::Add { dst: c, a: c, b: d });
    ops.push(ArxOp::Xor { dst: b, a: b, b: c });
    ops.push(ArxOp::Rotl {
        dst: b,
        src: b,
        k: 25,
    });
}

fn round_ops(r: usize) -> Vec<ArxOp> {
    let s = &SIGMA[r % 10];
    let mut ops = Vec::new();
    let cols = [[0, 4, 8, 12], [1, 5, 9, 13], [2, 6, 10, 14], [3, 7, 11, 15]];
    let diag = [[0, 5, 10, 15], [1, 6, 11, 12], [2, 7, 8, 13], [3, 4, 9, 14]];
    for (q, regs) in cols.iter().chain(diag.iter()).enumerate() {
        g(&mut ops, *regs, s[2 * q], s[2 * q + 1]);
    }
    ops
}

fn init_ops(t: u64, last: bool) -> Vec<ArxOp> {
    let mut ops = Vec::new();
    for (i, &iv) in IV.iter().enumerate() {
        let mut v = iv;
        if i == 4 {
            v ^= t as u32;
        }
        if i == 5 {
            v ^= (t >> 32) as u32;
        }
        if i == 6 && last {
            v ^= u32::MAX;
        }
        ops.push(ArxOp::Xor {
            dst: 8 + i,
            a: 8 + i,
            b: 8 + i,
        });
        ops.push(ArxOp::XorConst {
            dst: 8 + i,
            value: v as u64,
        });
    }
    ops
}

/// BLAKE2s compression with `n` rounds (`1..=10`), byte counter `t` and
/// last-block flag `last`.
pub fn rounds_with(n: usize, t: u64, last: bool) -> Primitive {
    assert!((1..=10).contains(&n), "n must be in 1..=10");
    let rs = (0..n)
        .map(|r| {
            let mut layers = Vec::new();
            if r == 0 {
                layers.push(Layer::Arx {
                    word_bits: 32,
                    ops: init_ops(t, last),
                });
            }
            layers.push(Layer::Arx {
                word_bits: 32,
                ops: round_ops(r),
            });
            if r == n - 1 {
                layers.push(Layer::Arx {
                    word_bits: 32,
                    ops: (0..8)
                        .map(|i| ArxOp::Xor {
                            dst: i,
                            a: i,
                            b: i + 8,
                        })
                        .collect(),
                });
            }
            round(layers)
        })
        .collect();
    Primitive {
        name: if n == 10 {
            "BLAKE2s-compress".into()
        } else {
            format!("BLAKE2s-compress-{n}r")
        },
        block_bits: 256,
        key_bits: 512,
        scratch_bits: 256,
        block_codec: Codec::little(32),
        key_codec: Codec::little(32),
        sboxes: vec![],
        rounds: rs,
        key_schedule: KeySchedule::Independent {
            round_keys: 1,
            round_key_bits: 512,
        },
        feed_forward: FeedForward::Xor,
        kind: Kind::Arx,
    }
}

/// BLAKE2s compression with `n` rounds, `t = 0`, not the last block.
pub fn rounds(n: usize) -> Primitive {
    rounds_with(n, 0, false)
}

/// The full 10-round BLAKE2s compression function (`t = 0`, not last).
pub fn blake2s_compress() -> Primitive {
    rounds(10)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::sym_ir::eval;
    use crate::cryptanalysis::sym_ir::primitives::testutil::{rand_vec, rng, RANDOM_PAIRS};
    use crate::hash::blake2s as reference;
    use rand::Rng;

    fn h_bytes(h: &[u32; 8]) -> Vec<u8> {
        h.iter().flat_map(|w| w.to_le_bytes()).collect()
    }

    #[test]
    fn compress_matches_reference_1000_random() {
        let mut r = rng(0xF101);
        for k in 0..RANDOM_PAIRS {
            let t: u64 = if k % 3 == 0 { 0 } else { r.gen() };
            let last = k % 2 == 1;
            let p = rounds_with(10, t, last);
            let mut h: [u32; 8] = std::array::from_fn(|_| r.gen());
            let blk: [u8; 64] = rand_vec(&mut r, 64).try_into().unwrap();
            let got = eval(&p, &blk, &h_bytes(&h));
            reference::compress(&mut h, &blk, t, last);
            assert_eq!(got, h_bytes(&h));
        }
    }

    /// One-block BLAKE2s-256 of `abc` through the IR against the hash
    /// module's digest.
    #[test]
    fn one_block_digest_matches_hash_module() {
        let mut h = reference::IV;
        h[0] ^= 0x0101_0020; // digest 32, key 0, fanout 1, depth 1
        let mut blk = [0u8; 64];
        blk[..3].copy_from_slice(b"abc");
        let out = eval(&rounds_with(10, 3, true), &blk, &h_bytes(&h));
        assert_eq!(out, reference::blake2s(b"abc", 32));
    }

    /// Independent reduced-round reference (straight from RFC 7693).
    fn reduced_reference(n: usize, h: &[u32; 8], blk: &[u8; 64]) -> [u32; 8] {
        let m: [u32; 16] =
            std::array::from_fn(|i| u32::from_le_bytes(blk[4 * i..4 * i + 4].try_into().unwrap()));
        let mut v = [0u32; 16];
        v[..8].copy_from_slice(h);
        v[8..].copy_from_slice(&reference::IV);
        let gg = |v: &mut [u32; 16], a: usize, b: usize, c: usize, d: usize, x: u32, y: u32| {
            v[a] = v[a].wrapping_add(v[b]).wrapping_add(x);
            v[d] = (v[d] ^ v[a]).rotate_right(16);
            v[c] = v[c].wrapping_add(v[d]);
            v[b] = (v[b] ^ v[c]).rotate_right(12);
            v[a] = v[a].wrapping_add(v[b]).wrapping_add(y);
            v[d] = (v[d] ^ v[a]).rotate_right(8);
            v[c] = v[c].wrapping_add(v[d]);
            v[b] = (v[b] ^ v[c]).rotate_right(7);
        };
        for r in 0..n {
            let s = &reference::SIGMA[r];
            gg(&mut v, 0, 4, 8, 12, m[s[0]], m[s[1]]);
            gg(&mut v, 1, 5, 9, 13, m[s[2]], m[s[3]]);
            gg(&mut v, 2, 6, 10, 14, m[s[4]], m[s[5]]);
            gg(&mut v, 3, 7, 11, 15, m[s[6]], m[s[7]]);
            gg(&mut v, 0, 5, 10, 15, m[s[8]], m[s[9]]);
            gg(&mut v, 1, 6, 11, 12, m[s[10]], m[s[11]]);
            gg(&mut v, 2, 7, 8, 13, m[s[12]], m[s[13]]);
            gg(&mut v, 3, 4, 9, 14, m[s[14]], m[s[15]]);
        }
        std::array::from_fn(|i| h[i] ^ v[i] ^ v[i + 8])
    }

    #[test]
    fn reduced_rounds_match_independent_reference() {
        let mut r = rng(0xF102);
        for n in 1..=10usize {
            let p = rounds(n);
            p.validate().unwrap();
            for _ in 0..50 {
                let h: [u32; 8] = std::array::from_fn(|_| r.gen());
                let blk: [u8; 64] = rand_vec(&mut r, 64).try_into().unwrap();
                assert_eq!(
                    eval(&p, &blk, &h_bytes(&h)),
                    h_bytes(&reduced_reference(n, &h, &blk)),
                    "rounds({n})"
                );
            }
        }
    }
}
