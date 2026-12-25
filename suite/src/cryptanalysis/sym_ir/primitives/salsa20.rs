//! **Salsa20/20** (Bernstein 2005 — eSTREAM portfolio, the direct
//! ancestor of ChaCha20) as a [`Primitive`], under the established
//! **ChaCha block-function convention** ([`super::chacha`]): the
//! primitive IS the block function. The 16-word state — the σ
//! constants on the *diagonal* (positions 0/5/10/15), the key in the
//! first and fourth columns (positions 1-4, 11-14), the nonce at
//! 6-7, the counter at 8-9 — is the 512-bit **block**; there is no
//! separate key ([`KeySchedule::Independent`] with zero round keys,
//! `key_bits = 0`).
//!
//! The rounds are the reference's `salsa20_core`: 10 double rounds,
//! each 4 column quarter-rounds + 4 row quarter-rounds, with the
//! quarter-round
//!
//! ```text
//!     b ^= ROL(a + d,  7)
//!     c ^= ROL(b + a,  9)
//!     d ^= ROL(c + b, 13)
//!     a ^= ROL(d + c, 18)
//! ```
//!
//! — 3 Arx ops (`Add` / `Rotl` / `Xor`) through one shared temp word
//! per step. Round `i` (0-based) is the column round `i/2` if `i` is
//! even and the row round `i/2` if odd (a "double round" is two
//! entries, the chacha convention), so 20 single-round entries.
//!
//! The output is the working state plus the input state, word by word
//! ([`FeedForward::AddWords`] — the reference's `state[i] + initial[i]`),
//! [`Codec::little`]`(32)` (Salsa20 reads LE words), `Kind::Permutation`
//! (the unkeyed-permutation-with-feed-forward family, as ChaCha).
//!
//! **Usage.** `eval(p, &[], state)` is one Salsa20/20 keystream block
//! for the state packed per the layout above; `eval_rounds(p, &[],
//! state, n)` is Salsa20 with `n` single rounds (the reduced-round
//! attack surface). The cipher's `salsa20_xor` (keystream XOR over
//! blocks) is the reference's composition layer, out of scope here as
//! decryption is for every Primitive in this module.
//!
//! **Security.** Salsa20/12 and /20 remain unbroken at full strength;
//! for new designs prefer ChaCha20 (better diffusion per round, RFC
//! 8439). This Primitive is the cryptanalysis-facing description of
//! the same core.

use super::round;
use crate::cryptanalysis::sym_ir::{
    ArxOp, Codec, FeedForward, KeySchedule, Kind, Layer, Primitive,
};

/// The quarter-round step tuples per half-round: each `(tgt, x, y,
/// rot)` is `tgt ^= ROL(x + y, rot)` (the reference's `qr` on its
/// `(a, b, c, d)` tuples).
const COLUMN_QRS: [[usize; 4]; 4] = [[0, 4, 8, 12], [5, 9, 13, 1], [10, 14, 2, 6], [15, 3, 7, 11]];
const ROW_QRS: [[usize; 4]; 4] = [[0, 1, 2, 3], [5, 6, 7, 4], [10, 11, 8, 9], [15, 12, 13, 14]];

/// The quarter-round rotation distances and step order (the reference's
/// `qr`: `b ^= ROL(a+d,7); c ^= ROL(b+a,9); d ^= ROL(c+b,13);
/// a ^= ROL(d+c,18)` — expressed as `(which target, first, second,
/// rot)` within the `(a,b,c,d)` tuple).
const QR_STEPS: [(usize, usize, usize, usize); 4] =
    [(1, 0, 3, 7), (2, 1, 0, 9), (3, 2, 1, 13), (0, 3, 2, 18)];

/// The temp word index (the 17th word; the block is words 0..16).
const TEMP: usize = 16;

/// Salsa20/20 (512-bit block function, 20 rounds) as a [`Primitive`].
pub fn salsa20() -> Primitive {
    let rounds = (0..20usize)
        .map(|i| {
            let qrs = if i.is_multiple_of(2) {
                &COLUMN_QRS
            } else {
                &ROW_QRS
            };
            let mut ops = Vec::with_capacity(48);
            for &[a, b, c, d] in qrs {
                let tuple = [a, b, c, d];
                for &(ti, x, y, rot) in &QR_STEPS {
                    // tuple[ti] ^= ROL(tuple[x] + tuple[y], rot)
                    ops.push(ArxOp::Add {
                        dst: TEMP,
                        a: tuple[x],
                        b: tuple[y],
                    });
                    ops.push(ArxOp::Rotl {
                        dst: TEMP,
                        src: TEMP,
                        k: rot,
                    });
                    ops.push(ArxOp::Xor {
                        dst: tuple[ti],
                        a: tuple[ti],
                        b: TEMP,
                    });
                }
            }
            round(vec![Layer::Arx { word_bits: 32, ops }])
        })
        .collect();

    Primitive {
        name: "SALSA20".into(),
        block_bits: 16 * 32,
        key_bits: 0,
        scratch_bits: 32,
        block_codec: Codec::little(32),
        key_codec: Codec::little(32),
        sboxes: vec![],
        rounds,
        key_schedule: KeySchedule::Independent {
            round_keys: 0,
            round_key_bits: 0,
        },
        feed_forward: FeedForward::AddWords { word_bits: 32 },
        kind: Kind::Permutation,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::sym_ir::eval;
    use crate::cryptanalysis::sym_ir::primitives::testutil::{h, rand_vec, rng, RANDOM_PAIRS};
    use crate::symmetric::salsa20::{salsa20_block, SIGMA};

    /// Pack (key, nonce, counter) into the 512-bit block per the
    /// Salsa20 state layout: σ on the diagonal, key in columns 1-4 /
    /// 11-14, nonce at 6-7, counter at 8-9 (all LE words).
    fn pack_block(key: &[u8; 32], nonce: &[u8; 8], counter: u64) -> Vec<u8> {
        let mut words = [0u32; 16];
        words[0] = SIGMA[0];
        words[5] = SIGMA[1];
        words[10] = SIGMA[2];
        words[15] = SIGMA[3];
        for i in 0..4 {
            words[1 + i] = u32::from_le_bytes(key[i * 4..i * 4 + 4].try_into().unwrap());
            words[11 + i] = u32::from_le_bytes(key[16 + i * 4..16 + i * 4 + 4].try_into().unwrap());
        }
        words[6] = u32::from_le_bytes(nonce[0..4].try_into().unwrap());
        words[7] = u32::from_le_bytes(nonce[4..8].try_into().unwrap());
        words[8] = counter as u32;
        words[9] = (counter >> 32) as u32;
        let mut block = vec![0u8; 64];
        for (i, w) in words.iter().enumerate() {
            block[i * 4..i * 4 + 4].copy_from_slice(&w.to_le_bytes());
        }
        block
    }

    /// The eSTREAM Salsa20/20 256-bit-key Set 1 vector #0 documented
    /// in `symmetric/salsa20.rs` (key `0x80` in byte 0, rest zero;
    /// zero nonce; counter 0).
    #[test]
    fn salsa20_estream_vector() {
        let p = salsa20();
        p.validate().expect("primitive validates");
        let mut key = [0u8; 32];
        key[0] = 0x80;
        let nonce = [0u8; 8];
        let block = pack_block(&key, &nonce, 0);
        assert_eq!(
            eval(&p, &[], &block),
            salsa20_block(&key, &nonce, 0),
            "eSTREAM Set 1 vector #0"
        );
        // And the official 64-byte value itself (drift protection).
        assert_eq!(
            eval(&p, &[], &block),
            h("e3be8fdd8beca2e3ea8ef9475b29a6e7003951e1097a5c38d23b7a5fad9f6844b22c97559e2723c7cbbd3fe4fc8d9a0744652a83e72a9c461876af4d7ef1a117"),
            "official stream bytes"
        );
    }

    /// Fidelity gate: `RANDOM_PAIRS` seeded random (key, nonce,
    /// counter) triples against the reference block function.
    #[test]
    fn salsa20_matches_reference_on_random_blocks() {
        let p = salsa20();
        let mut r = rng(0x5A15A);
        for i in 0..RANDOM_PAIRS {
            let key = rand_vec(&mut r, 32);
            let nonce = rand_vec(&mut r, 8);
            let counter = u64::from_le_bytes(rand_vec(&mut r, 8).try_into().unwrap());
            let k32: &[u8; 32] = key.as_slice().try_into().unwrap();
            let n8: &[u8; 8] = nonce.as_slice().try_into().unwrap();
            let want = salsa20_block(k32, n8, counter);
            let block = pack_block(k32, n8, counter);
            let got = eval(&p, &[], &block);
            assert_eq!(got, want, "reference mismatch on block {i}");
        }
    }

    /// Deterministic spot checks beyond the random loop (fixed
    /// key/nonce/counter triples).
    #[test]
    fn salsa20_matches_reference_on_fixed_blocks() {
        let p = salsa20();
        for (kh, nh, counter) in [
            (
                "0000000000000000000000000000000000000000000000000000000000000000",
                "0000000000000000",
                0u64,
            ),
            (
                "ffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff",
                "ffffffffffffffff",
                u64::MAX,
            ),
            (
                "0123456789abcdeffedcba98765432100123456789abcdeffedcba9876543210",
                "0001020304050607",
                1,
            ),
            (
                "1b27556473e985d462cd51197a9a46c76009549eac6474f206c4ee0844f68389",
                "69696ee955b62b73",
                0,
            ),
        ] {
            let key = h(kh);
            let nonce = h(nh);
            let k32: &[u8; 32] = key.as_slice().try_into().unwrap();
            let n8: &[u8; 8] = nonce.as_slice().try_into().unwrap();
            let want = salsa20_block(k32, n8, counter);
            let block = pack_block(k32, n8, counter);
            assert_eq!(
                eval(&p, &[], &block),
                want,
                "key {kh} nonce {nh} counter {counter}"
            );
        }
    }

    /// Structure and registry integration: the registered name resolves,
    /// the metadata matches (keyless block function), and the registry
    /// default (empty) key evaluates the block function exactly like
    /// the reference.
    #[test]
    fn salsa20_registry_entry_works() {
        use crate::cryptanalysis::cipher_registry::{primitive_by_name, RegisteredCipher};
        use crate::cryptanalysis::sym_ir::Kind;
        let p = salsa20();
        assert_eq!(p.name, "SALSA20");
        assert_eq!(p.block_bytes(), 64);
        assert_eq!(p.key_bytes(), 0, "the block function is keyless");
        assert_eq!(p.num_rounds(), 20, "10 double rounds");
        assert_eq!(p.kind, Kind::Permutation);
        assert!(p.sboxes.is_empty());

        let (rp, key) = primitive_by_name("salsa20").expect("salsa20 registered");
        assert_eq!(rp.name, "SALSA20");
        assert!(key.is_empty());
        let rc = RegisteredCipher::from_name("salsa20").expect("from_name");
        let mut key = [0u8; 32];
        key[0] = 0x80;
        let nonce = [0u8; 8];
        let block = pack_block(&key, &nonce, 0);
        assert_eq!(
            rc.encrypt(&block),
            salsa20_block(&key, &nonce, 0),
            "registry default key matches reference"
        );
    }
}
