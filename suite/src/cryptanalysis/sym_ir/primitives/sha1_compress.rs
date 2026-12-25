//! The SHA-1 compression function (FIPS 180-4 section 6.1) as a
//! [`Primitive`] in Davies-Meyer form, the 32-bit counterpart of
//! [`sha256_compress`](super::sha256_compress).
//!
//! The *block* is the 160-bit chaining value (five big-endian words
//! `a..e`, state words 0..5) and the *key* is the 512-bit message block
//! (sixteen big-endian words). The message schedule is a
//! [`KeySchedule::Nonlinear`] 16-word sliding window plus one scratch word,
//! `W_{t+16} = (W_{t+13} ^ W_{t+8} ^ W_{t+2} ^ W_t) <<< 1`; round key `t` is
//! `W_t`. Step `t` is one [`Layer::Arx`] layer with the stage constant `K`
//! as an [`ArxOp::AddConst`] and `Ch`, `Parity`, `Maj`, `Parity` for the four
//! 20-step stages. Three scratch words (state words 5..8) hold temporaries.
//! The feed-forward adds the chaining value word-wise, so
//! `eval(&steps(80), msg, h)` equals `hash::sha1::sha1_compress`.

use super::round;
use crate::cryptanalysis::sym_ir::{
    ArxOp, Codec, FeedForward, KeySchedule, Kind, Layer, Primitive,
};

const A: usize = 0;
const B: usize = 1;
const C: usize = 2;
const D: usize = 3;
const E: usize = 4;
const T1: usize = 5;
const T2: usize = 6;
const T3: usize = 7;

const KCONST: [u32; 4] = [0x5a82_7999, 0x6ed9_eba1, 0x8f1b_bcdc, 0xca62_c1d6];

fn step_ops(t: usize) -> Vec<ArxOp> {
    let mut ops = vec![ArxOp::Rotl {
        dst: T1,
        src: A,
        k: 5,
    }];
    match t / 20 {
        0 => {
            // Ch(b,c,d) = d ^ (b & (c ^ d))
            ops.push(ArxOp::Xor {
                dst: T2,
                a: C,
                b: D,
            });
            ops.push(ArxOp::And {
                dst: T2,
                a: B,
                b: T2,
            });
            ops.push(ArxOp::Xor {
                dst: T2,
                a: T2,
                b: D,
            });
        }
        2 => {
            // Maj(b,c,d) = (b & c) ^ (d & (b ^ c))
            ops.push(ArxOp::And {
                dst: T3,
                a: B,
                b: C,
            });
            ops.push(ArxOp::Xor {
                dst: T2,
                a: B,
                b: C,
            });
            ops.push(ArxOp::And {
                dst: T2,
                a: D,
                b: T2,
            });
            ops.push(ArxOp::Xor {
                dst: T2,
                a: T2,
                b: T3,
            });
        }
        _ => {
            ops.push(ArxOp::Xor {
                dst: T2,
                a: B,
                b: C,
            });
            ops.push(ArxOp::Xor {
                dst: T2,
                a: T2,
                b: D,
            });
        }
    }
    ops.push(ArxOp::Add {
        dst: T1,
        a: T1,
        b: T2,
    });
    ops.push(ArxOp::Add {
        dst: T1,
        a: T1,
        b: E,
    });
    ops.push(ArxOp::AddConst {
        dst: T1,
        value: KCONST[t / 20] as u64,
    });
    ops.push(ArxOp::AddKey {
        dst: T1,
        round_key: t,
        word: 0,
    });
    ops.push(ArxOp::Copy { dst: E, src: D });
    ops.push(ArxOp::Copy { dst: D, src: C });
    ops.push(ArxOp::Rotl {
        dst: C,
        src: B,
        k: 30,
    });
    ops.push(ArxOp::Copy { dst: B, src: A });
    ops.push(ArxOp::Copy { dst: A, src: T1 });
    ops
}

fn schedule_ops() -> Vec<ArxOp> {
    let mut ops = vec![
        ArxOp::Xor {
            dst: 16,
            a: 13,
            b: 8,
        },
        ArxOp::Xor {
            dst: 16,
            a: 16,
            b: 2,
        },
        ArxOp::Xor {
            dst: 16,
            a: 16,
            b: 0,
        },
        ArxOp::Rotl {
            dst: 16,
            src: 16,
            k: 1,
        },
    ];
    for j in 0..15 {
        ops.push(ArxOp::Copy { dst: j, src: j + 1 });
    }
    ops.push(ArxOp::Copy { dst: 15, src: 16 });
    ops
}

/// The first `n` steps (`1..=80`) of the SHA-1 compression function,
/// Davies-Meyer feed-forward included. `steps(80)` is the full function.
pub fn steps(n: usize) -> Primitive {
    assert!((1..=80).contains(&n), "n must be in 1..=80");
    let rounds = (0..n)
        .map(|t| {
            round(vec![Layer::Arx {
                word_bits: 32,
                ops: step_ops(t),
            }])
        })
        .collect();
    Primitive {
        name: if n == 80 {
            "SHA-1-compress".into()
        } else {
            format!("SHA-1-compress-{n}step")
        },
        block_bits: 160,
        key_bits: 512,
        scratch_bits: 96,
        block_codec: Codec::big(32),
        key_codec: Codec::big(32),
        sboxes: vec![],
        rounds,
        key_schedule: KeySchedule::Nonlinear {
            state_bits: 17 * 32,
            steps: vec![
                vec![Layer::Arx {
                    word_bits: 32,
                    ops: schedule_ops(),
                }];
                n - 1
            ],
            extract_offset: 0,
            round_key_bits: 32,
        },
        feed_forward: FeedForward::AddWords { word_bits: 32 },
        kind: Kind::Arx,
    }
}

/// The full 80-step SHA-1 compression function.
pub fn sha1_compress() -> Primitive {
    steps(80)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::sym_ir::eval;
    use crate::cryptanalysis::sym_ir::primitives::testutil::{h, rand_vec, rng, RANDOM_PAIRS};
    use crate::hash::sha1 as r;
    use rand::Rng;

    fn st_bytes(s: &[u32; 5]) -> Vec<u8> {
        s.iter().flat_map(|w| w.to_be_bytes()).collect()
    }

    fn via_ir(msg: &[u8]) -> Vec<u8> {
        let p = sha1_compress();
        let mut st = st_bytes(&r::H0);
        for blk in r::sha1_pad(msg).chunks_exact(64) {
            st = eval(&p, blk, &st);
        }
        st
    }

    #[test]
    fn fips_known_answers_via_ir() {
        // FIPS 180-4 A.1, A.2 and the empty message, as pinned by
        // hash/sha1.rs tests.
        assert_eq!(via_ir(b""), h("da39a3ee5e6b4b0d3255bfef95601890afd80709"));
        assert_eq!(
            via_ir(b"abc"),
            h("a9993e364706816aba3e25717850c26c9cd0d89d")
        );
        assert_eq!(
            via_ir(b"abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq"),
            h("84983e441c3bd26ebaae4aa1f95129e5e54670f1")
        );
        let mut g = rng(0x1101);
        for len in [0usize, 1, 55, 56, 63, 64, 65, 119, 200] {
            let msg = rand_vec(&mut g, len);
            assert_eq!(via_ir(&msg), r::sha1(&msg).to_vec(), "len {len}");
        }
    }

    #[test]
    fn compress_matches_reference_1000_random() {
        let p = sha1_compress();
        p.validate().unwrap();
        let mut g = rng(0x1102);
        for _ in 0..RANDOM_PAIRS {
            let mut st: [u32; 5] = std::array::from_fn(|_| g.gen());
            let blk = rand_vec(&mut g, 64);
            let got = eval(&p, &blk, &st_bytes(&st));
            r::sha1_compress(&mut st, &blk);
            assert_eq!(got, st_bytes(&st));
        }
    }

    /// Independent reference for the first `n` steps with feed-forward
    /// (the reference compression has no step parameter).
    fn steps_reference(n: usize, st: &[u32; 5], blk: &[u8]) -> [u32; 5] {
        let mut w = [0u32; 80];
        for i in 0..16 {
            w[i] = u32::from_be_bytes(blk[4 * i..4 * i + 4].try_into().unwrap());
        }
        for t in 16..80 {
            w[t] = (w[t - 3] ^ w[t - 8] ^ w[t - 14] ^ w[t - 16]).rotate_left(1);
        }
        let [mut a, mut b, mut c, mut d, mut e] = *st;
        for (t, wt) in w.iter().enumerate().take(n) {
            let (f, k) = match t / 20 {
                0 => (r::ch(b, c, d), KCONST[0]),
                1 => (r::parity(b, c, d), KCONST[1]),
                2 => (r::maj(b, c, d), KCONST[2]),
                _ => (r::parity(b, c, d), KCONST[3]),
            };
            let tmp = a
                .rotate_left(5)
                .wrapping_add(f)
                .wrapping_add(e)
                .wrapping_add(k)
                .wrapping_add(*wt);
            e = d;
            d = c;
            c = b.rotate_left(30);
            b = a;
            a = tmp;
        }
        [
            st[0].wrapping_add(a),
            st[1].wrapping_add(b),
            st[2].wrapping_add(c),
            st[3].wrapping_add(d),
            st[4].wrapping_add(e),
        ]
    }

    #[test]
    fn reduced_steps_match_independent_reference() {
        let mut g = rng(0x1103);
        // the reference loop reproduces the full compression
        let st: [u32; 5] = std::array::from_fn(|_| g.gen());
        let blk = rand_vec(&mut g, 64);
        let mut full = st;
        r::sha1_compress(&mut full, &blk);
        assert_eq!(steps_reference(80, &st, &blk), full);
        for n in 1..=80usize {
            let p = steps(n);
            p.validate().unwrap();
            for _ in 0..10 {
                let st: [u32; 5] = std::array::from_fn(|_| g.gen());
                let blk = rand_vec(&mut g, 64);
                assert_eq!(
                    eval(&p, &blk, &st_bytes(&st)),
                    st_bytes(&steps_reference(n, &st, &blk)),
                    "steps({n})"
                );
            }
        }
    }
}
