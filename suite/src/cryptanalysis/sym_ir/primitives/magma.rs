//! GOST Magma (GOST 28147-89 / GOST R 34.12-2015 param-Z / RFC 8891)
//! as a [`Primitive`], matching `symmetric::gost_magma::Magma` exactly.
//!
//! Magma is the Soviet/Russian 64-bit Feistel cipher: 32 rounds of
//! `g(K, x) = rotl_11(τ(x ⊞ K))`, where ⊞ is mod-2^32 addition and τ
//! applies eight independent 4-bit S-boxes (one per nibble, LSB-first).
//! It follows the Skipjack pattern — and like Skipjack, **there is no
//! key derivation**: the 256-bit key *is* the eight 32-bit subkeys
//! `K_1..K_8` (big-endian, RFC 8891 §A.2), so the schedule is
//! [`KeySchedule::Independent`] with eight 32-bit round keys. Rounds
//! 1–24 cycle `K_1..K_8` three times; rounds 25–32 reverse (`K_8..K_1`).
//!
//! **State layout** (`Codec::big(32)`: word bit `t` = state bit `t`):
//! `n2` (block bytes 0..4, big-endian) at bits `0..32` (register 0 at
//! word_bits 32), `n1` (bytes 4..8) at `32..64` (register 1), and a
//! 32-bit scratch (register 2) for the Feistel save. The reference's
//! round is `(n1, n2) ← (n2 ⊕ g(n1, K), n1)`:
//!
//! 1. `Copy` the old `n1` to the scratch; `AddKey` the subkey into
//!    `n1` (mod 2^32 — [`ArxOp::AddKey`] against the round-key word);
//! 2. eight `SboxParallel` layers (width 4, count 1, nibble offsets
//!    `32 + 4t` — `SBOX[t]` on nibble `t` from the LSB);
//! 3. `Rotl 11`, then `Xor` into `n2`'s register (the new `n1`), then
//!    `Copy` the scratch back (the new `n2`).
//!
//! Ten layers per round, 32 rounds.
//!
//! **The output swap.** The reference writes `bytes[0..4] = n1` and
//! `bytes[4..8] = n2` after the 32 swapped rounds (the code's comment:
//! equivalent to the spec's "no swap on round 32") — so a closing Arx
//! layer exchanges the two 32-bit state registers. (The module doc of
//! the reference phrases it "bytes[0..4] = n2 ‖ bytes[4..8] = n1"; the
//! *code* writes n1 first, and the code is what this description
//! matches, byte-for-byte, via the KATs.)
//!
//! **KATs.** The RFC 8891 §A.2 vector documented in
//! `symmetric/gost_magma.rs` (key `ffeeddcc…feff`, PT `fedcba9876543210`
//! → CT `4ee901e5c2d8ca3d`), a 1000-pair seeded fidelity gate against
//! `Magma::encrypt_block`, fixed-key spot checks, the trivial
//! round-key KAT (the round keys *are* the key words), and the
//! registry integration.

use super::{round, sbox_from_u8};
use crate::cryptanalysis::sbox::Sbox;
use crate::cryptanalysis::sym_ir::{
    ArxOp, Codec, FeedForward, KeySchedule, Kind, Layer, Primitive, SboxId,
};
use crate::symmetric::gost_magma::SBOX;

/// Cipher register indices (word_bits = 32).
mod r {
    pub const N2: usize = 0; // block bytes 0..4
    pub const N1: usize = 1; // block bytes 4..8
    pub const T: usize = 2; // scratch
}

/// One Arx layer with the given ops (word_bits = 32).
fn arx32(ops: Vec<ArxOp>) -> Layer {
    Layer::Arx { word_bits: 32, ops }
}

/// GOST Magma (64-bit block, 256-bit key, 32 rounds) as a [`Primitive`].
pub fn magma() -> Primitive {
    let mut rounds = Vec::with_capacity(33);
    for i in 0..32usize {
        // Rounds 1–24 cycle K_1..K_8; rounds 25–32 reverse.
        let rk = if i < 24 { i % 8 } else { 31 - i };
        // Save the old n1; n1 ⊞= K.
        let mut layers = vec![arx32(vec![
            ArxOp::Copy {
                dst: r::T,
                src: r::N1,
            },
            ArxOp::AddKey {
                round_key: rk,
                word: 0,
                dst: r::N1,
            },
        ])];
        // τ: the eight nibble S-boxes (LSB-first).
        layers.extend((0..8).map(|t| Layer::SboxParallel {
            sbox: SboxId(t),
            width_bits: 4,
            count: 1,
            bit_offset: 32 + 4 * t,
        }));
        // rotl_11; new n1 = n2 ⊕ g; new n2 = old n1.
        layers.push(arx32(vec![
            ArxOp::Rotl {
                dst: r::N1,
                src: r::N1,
                k: 11,
            },
            ArxOp::Xor {
                dst: r::N1,
                a: r::N2,
                b: r::N1,
            },
            ArxOp::Copy {
                dst: r::N2,
                src: r::T,
            },
        ]));
        rounds.push(round(layers));
    }
    // The output swap: bytes[0..4] = n1, bytes[4..8] = n2.
    rounds.push(round(vec![arx32(vec![
        ArxOp::Copy {
            dst: r::T,
            src: r::N2,
        },
        ArxOp::Copy {
            dst: r::N2,
            src: r::N1,
        },
        ArxOp::Copy {
            dst: r::N1,
            src: r::T,
        },
    ])]));

    Primitive {
        name: "MAGMA".into(),
        block_bits: 64,
        key_bits: 256,
        scratch_bits: 32,
        block_codec: Codec::big(32),
        key_codec: Codec::big(32),
        sboxes: (0..8)
            .map(|t| sbox_from_u8(4, &SBOX[t]))
            .collect::<Vec<Sbox>>(),
        rounds,
        key_schedule: KeySchedule::Independent {
            round_keys: 8,
            round_key_bits: 32,
        },
        feed_forward: FeedForward::None,
        kind: Kind::Feistel,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::sym_ir::primitives::testutil::{h, rand_vec, rng, RANDOM_PAIRS};
    use crate::cryptanalysis::sym_ir::{eval, expand_key_count};
    use crate::symmetric::gost_magma::Magma;

    /// The RFC 8891 §A.2 vector documented in `symmetric/gost_magma.rs`
    /// (and pinned by its in-file test).
    #[test]
    fn magma_known_vector() {
        let p = magma();
        p.validate().expect("primitive validates");
        let key = h("ffeeddccbbaa99887766554433221100f0f1f2f3f4f5f6f7f8f9fafbfcfdfeff");
        let pt = h("fedcba9876543210");
        let ct = eval(&p, &key, &pt);
        assert_eq!(ct, h("4ee901e5c2d8ca3d"), "Magma known vector");
    }

    /// Fidelity gate: `RANDOM_PAIRS` seeded random (key, block) pairs
    /// against the reference implementation.
    #[test]
    fn magma_matches_reference_on_random_pairs() {
        let p = magma();
        let mut r = rng(0x4D2A);
        for i in 0..RANDOM_PAIRS {
            let key = rand_vec(&mut r, 32);
            let pt = rand_vec(&mut r, 8);
            let k32: &[u8; 32] = key.as_slice().try_into().unwrap();
            let mut block = [0u8; 8];
            block.copy_from_slice(&pt);
            Magma::new(k32).encrypt_block(&mut block);
            let got = eval(&p, &key, &pt);
            assert_eq!(got, block, "reference mismatch on pair {i}");
        }
    }

    /// Deterministic spot checks beyond the random loop (fixed keys).
    #[test]
    fn magma_matches_reference_on_fixed_keys() {
        let p = magma();
        for key_hex in [
            "0000000000000000000000000000000000000000000000000000000000000000",
            "ffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff",
            "ffeeddccbbaa99887766554433221100f0f1f2f3f4f5f6f7f8f9fafbfcfdfeff",
        ] {
            let key = h(key_hex);
            for pt_hex in ["0000000000000000", "ffffffffffffffff", "fedcba9876543210"] {
                let pt = h(pt_hex);
                let k32: &[u8; 32] = key.as_slice().try_into().unwrap();
                let mut block = [0u8; 8];
                block.copy_from_slice(&pt);
                Magma::new(k32).encrypt_block(&mut block);
                assert_eq!(eval(&p, &key, &pt), block, "key {key_hex} pt {pt_hex}");
            }
        }
    }

    /// The schedule is trivial: the eight round keys *are* the big-endian
    /// key words (RFC 8891 §A.2: K_1 = key[0..4]).
    #[test]
    fn magma_round_keys_are_the_key_words() {
        let p = magma();
        let key = h("ffeeddccbbaa99887766554433221100f0f1f2f3f4f5f6f7f8f9fafbfcfdfeff");
        let rks = expand_key_count(&p, &key, 8);
        assert_eq!(rks.len(), 8, "eight subkeys");
        for j in 0..8 {
            assert_eq!(
                rks[j],
                vec![u32::from_be_bytes(key[4 * j..4 * j + 4].try_into().unwrap()) as u64],
                "round key {j} = K_{}",
                j + 1
            );
        }
    }

    /// Structure and registry integration: the registered name resolves,
    /// the metadata matches, and the registry default key encrypts
    /// exactly like the reference implementation.
    #[test]
    fn magma_registry_entry_works() {
        use crate::cryptanalysis::cipher_registry::{primitive_by_name, RegisteredCipher};
        use crate::cryptanalysis::sym_ir::Kind;
        let p = magma();
        assert_eq!(p.name, "MAGMA");
        assert_eq!(p.block_bytes(), 8);
        assert_eq!(p.key_bytes(), 32);
        assert_eq!(
            p.num_rounds(),
            33,
            "32 Feistel rounds + the output-swap round"
        );
        assert_eq!(p.kind, Kind::Feistel);
        assert_eq!(p.sboxes.len(), 8);

        let (rp, key) = primitive_by_name("magma").expect("magma registered");
        assert_eq!(rp.name, "MAGMA");
        let rc = RegisteredCipher::from_name("magma").expect("from_name");
        let pt = h("fedcba9876543210");
        let k32: &[u8; 32] = key.as_slice().try_into().unwrap();
        let mut block = [0u8; 8];
        block.copy_from_slice(&pt);
        Magma::new(k32).encrypt_block(&mut block);
        assert_eq!(
            rc.encrypt(&pt),
            block,
            "registry default key matches reference"
        );
    }
}
