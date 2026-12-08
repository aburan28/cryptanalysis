//! Skipjack (NSA, 1993; declassified 1998) as a [`Primitive`], matching
//! `symmetric::skipjack::Skipjack` exactly.
//!
//! Skipjack is the Clipper/Fortezza cipher: a 64-bit block, an 80-bit
//! key and 32 rounds running `A^8 B^8 A^8 B^8` (Rules A and B of the NIST
//! v2.0 spec), built on the `G` permutation — a 4-round byte Feistel over
//! the 256-entry table `F`.
//!
//! **No key schedule.** Uniquely in this registry's legacy family,
//! `Skipjack::new` uses the 80-bit key *directly* as the 10-byte
//! cryptovariable (`cv = *key`), so the schedule is
//! [`KeySchedule::Independent`] with a single 80-bit round key: the master
//! key *is* the round key, and the cipher rounds pull the cv bytes out of
//! it with [`ArxOp::XorKey`] (word `j` of round key 0 = cv byte `j`, the
//! layer's word_bits being 8). The Rule A/B counter constants (`k` as a
//! u16, `k ≤ 32` — one byte) are [`ArxOp::XorConst`].
//!
//! **State layout (word_bits = 8, `Codec::BYTES` — register `r` = byte
//! `r` of the state).** Registers 0..7 hold the block bytes; with the
//! reference's big-endian word views (`w1 = bytes[0..2]` MSB-first) that
//! is `0 = w1 hi, 1 = w1 lo, 2 = w2 hi, 3 = w2 lo, 4 = w3 hi, 5 = w3 lo,
//! 6 = w4 hi, 7 = w4 lo`. Scratch 8..15: `8` is G's F-input temporary,
//! `9..12` hold the Feistel chain values `g3..g6`, and the rule tails
//! reuse `8..11` as save slots (G is finished by then).
//!
//! **G (per round counter `k`, base `b = (4(k-1)) mod 10`).** The four
//! cv bytes are `cv[b], cv[b+1], cv[b+2], cv[b+3]` (indices mod 10), and
//! the chain is
//!
//! ```text
//! g3 = F[g2 ⊕ cv[b]]   ⊕ g1
//! g4 = F[g3 ⊕ cv[b+1]] ⊕ g2
//! g5 = F[g4 ⊕ cv[b+2]] ⊕ g3
//! g6 = F[g5 ⊕ cv[b+3]] ⊕ g4        output w1' = (g5, g6)
//! ```
//!
//! with `(g1, g2)` the input word. Each F lookup is one
//! [`Layer::SboxParallel`] (8→8, count 1, at the scratch register's bit
//! offset); the `⊕ cv` steps are `XorKey`, the `⊕ g` steps plain `Xor`,
//! and the word moves `Copy` — nine layers per G (five Arx, four S-box).
//!
//! **Rule tails.** Rule A (`w' = [G(w1) ⊕ w4 ⊕ k, G(w1), w2, w3]`) is 11
//! ops in one Arx layer; Rule B (`w' = [w4, G(w1), w1 ⊕ w2 ⊕ k, w3]`) is
//! 13 — both save `G(w1)` (and, for B, old `w3`) before the shuffling
//! overwrites the live registers, and G itself saves the *input* `w1` to
//! registers 13, 14 in Rule B rounds, because `w3' = w1 ⊕ w2 ⊕ k` needs
//! the input word, not `G(w1)`. The counter XOR touches only the low
//! byte (`k ≤ 32 < 256`, so the high byte of `k as u16` is zero).
//!
//! **Rounds.** Round `k` (1-indexed) is Rule A for `k ∈ 1..=8 ∪ 17..=24`
//! and Rule B for `k ∈ 9..=16 ∪ 25..=32`, matching `encrypt_block`'s four
//! loops. `Kind::Feistel`, `FeedForward::None`.
//!
//! **KATs.** The NIST appendix vector documented in `symmetric/skipjack.rs`
//! (key `00998877665544332211`, PT `33221100ddccbbaa` → CT
//! `2587cae27a12d300`), a 1000-pair seeded fidelity gate against
//! `Skipjack::encrypt_block`, fixed-key spot checks, the trivial
//! round-key KAT (the single round key *is* the master key), and the
//! registry integration.

use super::{round, sbox_from_u8};
use crate::cryptanalysis::sym_ir::{
    ArxOp, Codec, FeedForward, KeySchedule, Kind, Layer, Primitive, SboxId,
};
use crate::symmetric::skipjack::F;

/// Scratch register indices (word_bits = 8).
mod s {
    pub const T: usize = 8; // G's F-input temporary
    pub const G3: usize = 9;
    pub const G4: usize = 10;
    pub const G5: usize = 11;
    pub const G6: usize = 12;
}

/// One Arx layer with the given ops (word_bits = 8).
fn arx8(ops: Vec<ArxOp>) -> Layer {
    Layer::Arx { word_bits: 8, ops }
}

/// The F lookup on scratch register 8 (bits 64..72).
fn f_layer() -> Layer {
    Layer::SboxParallel {
        sbox: SboxId(0),
        width_bits: 8,
        count: 1,
        bit_offset: 64,
    }
}

/// The G permutation on `w1` (registers 0, 1) with cv words
/// `[b0, b1, b2, b3]` (the four round-key word indices, already reduced
/// mod 10): nine layers, ending with `w1 = (g5, g6)`. When `save_old_w1`
/// is set (Rule B rounds), the pre-G `w1` is additionally saved to
/// registers 13, 14 — Rule B's `w3' = w1 ⊕ w2 ⊕ k` needs the *input*
/// word, not `G(w1)`.
fn g_layers(b: [usize; 4], save_old_w1: bool) -> Vec<Layer> {
    vec![
        // t = g2 ⊕ cv[b0]
        arx8(vec![
            ArxOp::Copy { dst: s::T, src: 1 },
            ArxOp::XorKey {
                dst: s::T,
                round_key: 0,
                word: b[0],
            },
        ]),
        f_layer(),
        // g3 = F[g2 ⊕ cv[b0]] ⊕ g1 ;  t = g3 ⊕ cv[b1]
        arx8(vec![
            ArxOp::Xor {
                dst: s::G3,
                a: s::T,
                b: 0,
            },
            ArxOp::Copy {
                dst: s::T,
                src: s::G3,
            },
            ArxOp::XorKey {
                dst: s::T,
                round_key: 0,
                word: b[1],
            },
        ]),
        f_layer(),
        // g4 = F[g3 ⊕ cv[b1]] ⊕ g2 ;  t = g4 ⊕ cv[b2]
        arx8(vec![
            ArxOp::Xor {
                dst: s::G4,
                a: s::T,
                b: 1,
            },
            ArxOp::Copy {
                dst: s::T,
                src: s::G4,
            },
            ArxOp::XorKey {
                dst: s::T,
                round_key: 0,
                word: b[2],
            },
        ]),
        f_layer(),
        // g5 = F[g4 ⊕ cv[b2]] ⊕ g3 ;  t = g5 ⊕ cv[b3]
        arx8(vec![
            ArxOp::Xor {
                dst: s::G5,
                a: s::T,
                b: s::G3,
            },
            ArxOp::Copy {
                dst: s::T,
                src: s::G5,
            },
            ArxOp::XorKey {
                dst: s::T,
                round_key: 0,
                word: b[3],
            },
        ]),
        f_layer(),
        // g6 = F[g5 ⊕ cv[b3]] ⊕ g4 ;  w1 = (g5, g6)
        arx8({
            let mut ops = vec![ArxOp::Xor {
                dst: s::G6,
                a: s::T,
                b: s::G4,
            }];
            if save_old_w1 {
                ops.push(ArxOp::Copy { dst: 13, src: 0 });
                ops.push(ArxOp::Copy { dst: 14, src: 1 });
            }
            ops.push(ArxOp::Copy { dst: 0, src: s::G5 });
            ops.push(ArxOp::Copy { dst: 1, src: s::G6 });
            ops
        }),
    ]
}

/// Rule A tail: `w' = [G(w1) ⊕ w4 ⊕ k, G(w1), w2, w3]` (registers 0, 1
/// already hold `G(w1)`).
fn rule_a_tail(k: u64) -> Layer {
    arx8(vec![
        // save G(w1)
        ArxOp::Copy { dst: s::T, src: 0 },
        ArxOp::Copy { dst: s::G3, src: 1 },
        // new w1 = G(w1) ⊕ old w4 ⊕ k (registers 6, 7 still hold old w4)
        ArxOp::Xor {
            dst: 0,
            a: s::T,
            b: 6,
        },
        ArxOp::Xor {
            dst: 1,
            a: s::G3,
            b: 7,
        },
        ArxOp::XorConst { dst: 1, value: k },
        // new w4 = old w3
        ArxOp::Copy { dst: 6, src: 4 },
        ArxOp::Copy { dst: 7, src: 5 },
        // new w3 = old w2
        ArxOp::Copy { dst: 4, src: 2 },
        ArxOp::Copy { dst: 5, src: 3 },
        // new w2 = G(w1)
        ArxOp::Copy { dst: 2, src: s::T },
        ArxOp::Copy { dst: 3, src: s::G3 },
    ])
}

/// Rule B tail: `w' = [w4, G(w1), w1 ⊕ w2 ⊕ k, w3]` (registers 0, 1
/// already hold `G(w1)`; registers 13, 14 hold the *input* `w1` saved by
/// G — the `w3'` XOR needs it, not `G(w1)`).
fn rule_b_tail(k: u64) -> Layer {
    arx8(vec![
        // save G(w1) and old w3
        ArxOp::Copy { dst: s::T, src: 0 },
        ArxOp::Copy { dst: s::G3, src: 1 },
        ArxOp::Copy { dst: s::G4, src: 4 },
        ArxOp::Copy { dst: s::G5, src: 5 },
        // new w1 = old w4
        ArxOp::Copy { dst: 0, src: 6 },
        ArxOp::Copy { dst: 1, src: 7 },
        // new w3 = input w1 ⊕ old w2 ⊕ k (registers 2, 3 still hold old w2)
        ArxOp::Xor {
            dst: 4,
            a: 13,
            b: 2,
        },
        ArxOp::Xor {
            dst: 5,
            a: 14,
            b: 3,
        },
        ArxOp::XorConst { dst: 5, value: k },
        // new w2 = G(w1)
        ArxOp::Copy { dst: 2, src: s::T },
        ArxOp::Copy { dst: 3, src: s::G3 },
        // new w4 = old w3
        ArxOp::Copy { dst: 6, src: s::G4 },
        ArxOp::Copy { dst: 7, src: s::G5 },
    ])
}

/// Skipjack (64-bit block, 80-bit key, 32 rounds) as a [`Primitive`].
pub fn skipjack() -> Primitive {
    let mut rounds = Vec::with_capacity(32);
    for k in 1..=32usize {
        let base = 4 * (k - 1);
        let b = [base % 10, (base + 1) % 10, (base + 2) % 10, (base + 3) % 10];
        let rule_a = (1..=8).contains(&k) || (17..=24).contains(&k);
        let mut layers = g_layers(b, !rule_a);
        layers.push(if rule_a {
            rule_a_tail(k as u64)
        } else {
            rule_b_tail(k as u64)
        });
        rounds.push(round(layers));
    }

    Primitive {
        name: "SKIPJACK".into(),
        block_bits: 64,
        key_bits: 80,
        scratch_bits: 64,
        block_codec: Codec::BYTES,
        key_codec: Codec::BYTES,
        sboxes: vec![sbox_from_u8(8, &F)],
        rounds,
        key_schedule: KeySchedule::Independent {
            round_keys: 1,
            round_key_bits: 80,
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
    use crate::symmetric::skipjack::Skipjack;

    /// The NIST appendix vector documented in `symmetric/skipjack.rs`
    /// (and pinned by its in-file test).
    #[test]
    fn skipjack_known_vector() {
        let p = skipjack();
        p.validate().expect("primitive validates");
        let key = h("00998877665544332211");
        let pt = h("33221100ddccbbaa");
        let ct = eval(&p, &key, &pt);
        assert_eq!(ct, h("2587cae27a12d300"), "Skipjack known vector");
    }

    /// Fidelity gate: `RANDOM_PAIRS` seeded random (key, block) pairs
    /// against the reference implementation.
    #[test]
    fn skipjack_matches_reference_on_random_pairs() {
        let p = skipjack();
        let mut r = rng(0x54C17);
        for i in 0..RANDOM_PAIRS {
            let key = rand_vec(&mut r, 10);
            let pt = rand_vec(&mut r, 8);
            let k10: &[u8; 10] = key.as_slice().try_into().unwrap();
            let mut block = [0u8; 8];
            block.copy_from_slice(&pt);
            Skipjack::new(k10).encrypt_block(&mut block);
            let got = eval(&p, &key, &pt);
            assert_eq!(got, block, "reference mismatch on pair {i}");
        }
    }

    /// Deterministic spot checks beyond the random loop (fixed keys).
    #[test]
    fn skipjack_matches_reference_on_fixed_keys() {
        let p = skipjack();
        let keys: [Vec<u8>; 3] = [vec![0u8; 10], vec![0xff; 10], h("00998877665544332211")];
        let pts: [Vec<u8>; 3] = [vec![0u8; 8], vec![0xff; 8], h("33221100ddccbbaa")];
        for (ki, key) in keys.iter().enumerate() {
            for (pi, pt) in pts.iter().enumerate() {
                let k10: &[u8; 10] = key.as_slice().try_into().unwrap();
                let mut block = [0u8; 8];
                block.copy_from_slice(pt);
                Skipjack::new(k10).encrypt_block(&mut block);
                assert_eq!(eval(&p, key, pt), block, "key #{ki} pt #{pi}");
            }
        }
    }

    /// The schedule is trivial: the single round key *is* the master key
    /// (`cv = key`), pinned here against the codec encoding.
    #[test]
    fn skipjack_round_key_is_the_master_key() {
        let p = skipjack();
        let key = h("00998877665544332211");
        let rks = expand_key_count(&p, &key, 1);
        assert_eq!(rks.len(), 1, "one round key");
        assert_eq!(rks[0], p.key_codec.encode(&key), "round key 0 = master key");
    }

    /// Structure and registry integration: the registered name resolves,
    /// the metadata matches, and the registry default key encrypts
    /// exactly like the reference implementation.
    #[test]
    fn skipjack_registry_entry_works() {
        use crate::cryptanalysis::cipher_registry::{primitive_by_name, RegisteredCipher};
        use crate::cryptanalysis::sym_ir::Kind;
        let p = skipjack();
        assert_eq!(p.name, "SKIPJACK");
        assert_eq!(p.block_bytes(), 8);
        assert_eq!(p.key_bytes(), 10);
        assert_eq!(p.num_rounds(), 32);
        assert_eq!(p.kind, Kind::Feistel);
        assert_eq!(p.sboxes.len(), 1);

        let (rp, key) = primitive_by_name("skipjack").expect("skipjack registered");
        assert_eq!(rp.name, "SKIPJACK");
        let rc = RegisteredCipher::from_name("skipjack").expect("from_name");
        let pt = h("33221100ddccbbaa");
        let k10: &[u8; 10] = key.as_slice().try_into().unwrap();
        let mut block = [0u8; 8];
        block.copy_from_slice(&pt);
        Skipjack::new(k10).encrypt_block(&mut block);
        assert_eq!(
            rc.encrypt(&pt),
            block,
            "registry default key matches reference"
        );
    }
}
