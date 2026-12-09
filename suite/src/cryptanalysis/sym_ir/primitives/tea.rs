//! **TEA** — Tiny Encryption Algorithm (Wheeler & Needham, 1994) as a
//! [`Primitive`], matching `symmetric::tea::Tea` for the standard
//! parameterization (64-bit block, 128-bit key, 32 cycles = 64 rounds).
//!
//! TEA is one of the smallest published block ciphers: each cycle
//! accumulates `sum ← sum + δ` (δ = 0x9E3779B9, the golden-ratio
//! constant) and applies the two half-rounds
//!
//! ```text
//!     v0 ← v0 + (((v1 << 4) + k0) ⊕ (v1 + sum) ⊕ ((v1 >> 5) + k1))
//!     v1 ← v1 + (((v0 << 4) + k2) ⊕ (v0 + sum) ⊕ ((v0 >> 5) + k3))
//! ```
//!
//! — a textbook **ARX** design (`Kind::Arx`): adds, fixed rotations,
//! shifts and xors only. Like XTEA it is fully within the current
//! vocabulary; no IR extension is needed.
//!
//! **Key schedule** — there is none: the 128-bit key (big-endian, so
//! [`Codec::big`] `(32)` loads it as the four subkeys k0..k3 for free)
//! IS the round-key material — [`KeySchedule::Independent`] with four
//! 32-bit round keys. Unlike XTEA (whose subkey *selections* depend on
//! the running sum), TEA's subkey pairs are **fixed** per half-round:
//! the v0 round always reads k0/k1 (round-key indices 0/1) and the v1
//! round always reads k2/k3 (indices 2/3) — the four indices cycle
//! across the 64 rounds with no computation at all.
//!
//! **The missing `Shl`.** As in XTEA, the IR has [`ArxOp::Shr`] but no
//! left shift; `(v << 4) mod 2^32` is expressed as
//! `Rotl(v, 4) & 0xFFFF_FFF0` (the rotate's low four bits are exactly
//! the shifted-out high bits, so the mask clears them). The mask lives
//! in a state register [`r::MASK`], initialized once in round 0 by
//! [`ArxOp::AddConst`] (scratch registers start at zero) and persisting
//! across all 64 rounds.
//!
//! **State** (word_bits 32, 224 bits): `v0`, `v1` (the block), `sum`
//! (the running δ accumulator — starts at zero, correct by construction)
//! and the three term registers `ta`/`tb`/`tc` (the three XOR
//! summands of a half-round) plus the mask register. Each cycle is two
//! rounds: the v0 round (the `sum += δ` increment folds in first, then
//! the three terms and the Feistel-style add) and the v1 round (the
//! same shape without the increment).
//!
//! **Security note** (from the reference): TEA has equivalent keys
//! (Kelsey, Schneier & Wagner, 1996 — every key has three others that
//! encrypt identically, reducing effective strength to 126 bits) and
//! the famous Xbox-boot-ROM TEA-as-hash second-preimage break. Use
//! XTEA (or AES/ChaCha20) for new designs; the reference exists for
//! interoperability and this Primitive is the cryptanalysis-facing
//! description of the same cipher. Decryption is the documented inverse
//! in the reference and out of scope here, as for every Primitive in
//! this module.

use super::round;
use crate::cryptanalysis::sym_ir::{
    ArxOp, Codec, FeedForward, KeySchedule, Kind, Layer, Primitive,
};

/// The TEA magic constant δ = 0x9E3779B9 (= ⌊2³²/φ⌋).
const DELTA: u32 = 0x9E37_79B9;

/// The `0xFFFF_FFF0` mask clearing the rotate's low four bits (the
/// `(v << 4)` expression; see the module docs).
const SHL4_MASK: u32 = 0xFFFF_FFF0;

/// State register indices (word_bits = 32).
mod r {
    /// The left half `v0` (block bits 0..32).
    pub const V0: usize = 0;
    /// The right half `v1` (block bits 32..64).
    pub const V1: usize = 1;
    /// The running sum accumulator (starts at zero).
    pub const SUM: usize = 2;
    /// The first XOR summand / accumulator.
    pub const TA: usize = 3;
    /// The `(v + sum)` term.
    pub const TB: usize = 4;
    /// The `(v >> 5) + k` term.
    pub const TC: usize = 5;
    /// The `0xFFFF_FFF0` mask (initialized in round 0, persists).
    pub const MASK: usize = 6;
    /// The full state width.
    pub const STATE_BITS: usize = 7 * 32;
}

/// TEA (64-bit block, 128-bit key, 32 cycles) as a [`Primitive`].
pub fn tea() -> Primitive {
    let mut rounds: Vec<_> = Vec::with_capacity(64);
    for c in 0..32usize {
        // ── The v0 half-round: sum += δ, then
        //    v0 += ((v1 << 4) + k0) ^ (v1 + sum) ^ ((v1 >> 5) + k1).
        let mut ops: Vec<ArxOp> = Vec::with_capacity(13);
        if c == 0 {
            // The mask register is scratch (starts at zero); the first
            // AddConst initializes it. It persists across all rounds.
            ops.push(ArxOp::AddConst {
                dst: r::MASK,
                value: u64::from(SHL4_MASK),
            });
        }
        // The reference increments sum before both updates.
        ops.push(ArxOp::AddConst {
            dst: r::SUM,
            value: u64::from(DELTA),
        });
        // ta = (v1 <<< 4) & mask = v1 << 4; ta += k0.
        ops.push(ArxOp::Rotl {
            dst: r::TA,
            src: r::V1,
            k: 4,
        });
        ops.push(ArxOp::And {
            dst: r::TA,
            a: r::TA,
            b: r::MASK,
        });
        ops.push(ArxOp::AddKey {
            dst: r::TA,
            round_key: 0,
            word: 0,
        });
        // tb = v1 + sum.
        ops.push(ArxOp::Copy {
            dst: r::TB,
            src: r::V1,
        });
        ops.push(ArxOp::Add {
            dst: r::TB,
            a: r::TB,
            b: r::SUM,
        });
        // tc = (v1 >> 5) + k1.
        ops.push(ArxOp::Shr {
            dst: r::TC,
            src: r::V1,
            k: 5,
        });
        ops.push(ArxOp::AddKey {
            dst: r::TC,
            round_key: 1,
            word: 0,
        });
        // ta = ta ^ tb ^ tc; v0 += ta.
        ops.push(ArxOp::Xor {
            dst: r::TA,
            a: r::TA,
            b: r::TB,
        });
        ops.push(ArxOp::Xor {
            dst: r::TA,
            a: r::TA,
            b: r::TC,
        });
        ops.push(ArxOp::Add {
            dst: r::V0,
            a: r::V0,
            b: r::TA,
        });
        rounds.push(round(vec![Layer::Arx { word_bits: 32, ops }]));

        // ── The v1 half-round:
        //    v1 += ((v0 << 4) + k2) ^ (v0 + sum) ^ ((v0 >> 5) + k3).
        let mut ops: Vec<ArxOp> = Vec::with_capacity(11);
        ops.push(ArxOp::Rotl {
            dst: r::TA,
            src: r::V0,
            k: 4,
        });
        ops.push(ArxOp::And {
            dst: r::TA,
            a: r::TA,
            b: r::MASK,
        });
        ops.push(ArxOp::AddKey {
            dst: r::TA,
            round_key: 2,
            word: 0,
        });
        ops.push(ArxOp::Copy {
            dst: r::TB,
            src: r::V0,
        });
        ops.push(ArxOp::Add {
            dst: r::TB,
            a: r::TB,
            b: r::SUM,
        });
        ops.push(ArxOp::Shr {
            dst: r::TC,
            src: r::V0,
            k: 5,
        });
        ops.push(ArxOp::AddKey {
            dst: r::TC,
            round_key: 3,
            word: 0,
        });
        ops.push(ArxOp::Xor {
            dst: r::TA,
            a: r::TA,
            b: r::TB,
        });
        ops.push(ArxOp::Xor {
            dst: r::TA,
            a: r::TA,
            b: r::TC,
        });
        ops.push(ArxOp::Add {
            dst: r::V1,
            a: r::V1,
            b: r::TA,
        });
        rounds.push(round(vec![Layer::Arx { word_bits: 32, ops }]));
    }

    Primitive {
        name: "TEA".into(),
        block_bits: 64,
        key_bits: 128,
        scratch_bits: r::STATE_BITS - 64,
        block_codec: Codec::big(32),
        key_codec: Codec::big(32),
        sboxes: vec![],
        rounds,
        key_schedule: KeySchedule::Independent {
            round_keys: 4,
            round_key_bits: 32,
        },
        feed_forward: FeedForward::None,
        kind: Kind::Arx,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::sym_ir::eval;
    use crate::cryptanalysis::sym_ir::primitives::testutil::{h, rand_vec, rng, RANDOM_PAIRS};
    use crate::symmetric::tea::Tea;

    /// The reference's two documented vectors (`symmetric/tea.rs`):
    /// zero key + zero plaintext, and key `000102…0f` +
    /// `123456789abcdef0`.
    #[test]
    fn tea_known_vectors() {
        let p = tea();
        p.validate().expect("primitive validates");
        let key = h("00000000000000000000000000000000");
        let pt = h("0000000000000000");
        assert_eq!(
            eval(&p, &key, &pt),
            h("41ea3a0a94baa940"),
            "zero/zero vector"
        );
        let key = h("000102030405060708090a0b0c0d0e0f");
        let pt = h("123456789abcdef0");
        assert_eq!(eval(&p, &key, &pt), h("3319b624c46c3de8"), "known vector");
    }

    /// Fidelity gate: `RANDOM_PAIRS` seeded random (16-byte key, block)
    /// pairs against the reference implementation.
    #[test]
    fn tea_matches_reference_on_random_pairs() {
        let p = tea();
        let mut r = rng(0x7EA1);
        for i in 0..RANDOM_PAIRS {
            let key = rand_vec(&mut r, 16);
            let pt = rand_vec(&mut r, 8);
            let k16: &[u8; 16] = key.as_slice().try_into().unwrap();
            let mut block = [0u8; 8];
            block.copy_from_slice(&pt);
            Tea::new(k16).encrypt_block(&mut block);
            let got = eval(&p, &key, &pt);
            assert_eq!(got, block, "reference mismatch on pair {i}");
        }
    }

    /// Deterministic spot checks beyond the random loop (fixed keys).
    #[test]
    fn tea_matches_reference_on_fixed_keys() {
        let p = tea();
        for key_hex in [
            "00000000000000000000000000000000",
            "ffffffffffffffffffffffffffffffff",
            "000102030405060708090a0b0c0d0e0f",
            "0123456712345678234567893456789a",
        ] {
            let key = h(key_hex);
            for pt_hex in [
                "0000000000000000",
                "ffffffffffffffff",
                "123456789abcdef0",
                "0123456789abcdef",
            ] {
                let pt = h(pt_hex);
                let k16: &[u8; 16] = key.as_slice().try_into().unwrap();
                let mut block = [0u8; 8];
                block.copy_from_slice(&pt);
                Tea::new(k16).encrypt_block(&mut block);
                assert_eq!(eval(&p, &key, &pt), block, "key {key_hex} pt {pt_hex}");
            }
        }
    }

    /// Structure and registry integration: the registered name resolves,
    /// the metadata matches, and the registry default key encrypts
    /// exactly like the reference implementation.
    #[test]
    fn tea_registry_entry_works() {
        use crate::cryptanalysis::cipher_registry::{primitive_by_name, RegisteredCipher};
        use crate::cryptanalysis::sym_ir::Kind;
        let p = tea();
        assert_eq!(p.name, "TEA");
        assert_eq!(p.block_bytes(), 8);
        assert_eq!(p.key_bytes(), 16);
        assert_eq!(p.num_rounds(), 64, "32 cycles × 2 rounds");
        assert_eq!(p.kind, Kind::Arx);
        assert!(p.sboxes.is_empty(), "TEA has no S-boxes");

        let (rp, key) = primitive_by_name("tea").expect("tea registered");
        assert_eq!(rp.name, "TEA");
        let rc = RegisteredCipher::from_name("tea").expect("from_name");
        let pt = h("0123456789abcdef");
        let k16: &[u8; 16] = key.as_slice().try_into().unwrap();
        let mut block = [0u8; 8];
        block.copy_from_slice(&pt);
        Tea::new(k16).encrypt_block(&mut block);
        assert_eq!(
            rc.encrypt(&pt),
            block,
            "registry default key matches reference"
        );
    }
}
