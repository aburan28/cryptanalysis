//! **Trivium** (De Cannière & Preneel 2005 — the eSTREAM hardware
//! portfolio finalist) as a [`Primitive`], matching
//! `symmetric::trivium::Trivium` exactly under the Salsa20
//! block-function convention ([`super::salsa20`]).
//!
//! The registered object is Trivium's **1152-clock (4×288) warm-up**:
//! an unkeyed permutation of the 288-bit internal state. The 80-bit
//! key and 80-bit IV placement (and the `s_286 = s_287 = s_288 = 1`
//! constants) are external, as ChaCha/Salsa keep their key schedules
//! out of the primitive: `key_bits = 0`, block = the placed state,
//! `Kind::Permutation`, `FeedForward::None`. One round = one clock,
//! 1152 round entries.
//!
//! **Bit level.** This is the first bit-level primitive: `word_bits =
//! 1` Arx layers (the MISTY1 fi-field precedent) over a 295-bit state
//! (288 block bits + 7 scratch: the zeroed head sources `Z0/Z1/Z2`,
//! the feedback terms `T1/T2/T3`, and the `And` temp `TMP`). The
//! clock of the reference is
//!
//! ```text
//! t1 = s_66 ⊕ s_93      t1n = t1 ⊕ s_91·s_92 ⊕ s_171
//! t2 = s_162 ⊕ s_177    t2n = t2 ⊕ s_175·s_176 ⊕ s_264
//! t3 = s_243 ⊕ s_288    t3n = t3 ⊕ s_286·s_287 ⊕ s_69
//! (s_1..s_93)   ← (t3n, s_1..s_92)
//! (s_94..s_177) ← (t1n, s_94..s_176)
//! (s_178..s_288)← (t2n, s_178..s_287)
//! ```
//!
//! in three layers: (1) the feedback terms (`Xor`/`And` into the
//! scratch registers, the heads' zero sources zeroed by `Xor{Z,Z,Z}`
//! full writes); (2) the three NLFSR shifts as one `Permute` — each
//! non-head bit `k ← k-1`, bijective over the 295 bits (285 shift
//! sources + the three free old bits `s_93`/`s_177`/`s_288` filling
//! the Z registers' own positions + the `T`/`TMP` identities — the
//! `Permute` gate rejects the naive "head reads a zero register"
//! design, which reads one register three times); (3) the three head
//! `Xor`s — each head bit holds `Z = 0` after the permutation, so the
//! XOR injects exactly the feedback term.
//!
//! The keystream output bit `z = t1 ⊕ t2 ⊕ t3` is *not* part of the
//! state update (the reference returns it from `clock()`); the
//! primitive models the state transition only.
//!
//! **Codec.** `Codec::BYTES` — byte `j`'s bit `b` is state bit `8j+b`
//! (the LSB-first packing the eSTREAM conventions use for the
//! keystream; the state packs the same way). Decryption is out of
//! scope, as for every Primitive in this module (Trivium is
//! self-inverse: the same state transition runs both ways — only the
//! output extraction differs).

use super::round;
use crate::cryptanalysis::sym_ir::{
    ArxOp, Codec, FeedForward, KeySchedule, Kind, Layer, Primitive,
};

/// Scratch register indices (word_bits = 1; block bits 0..288).
mod s {
    /// The zeroed head sources (the NLFSR heads read these through
    /// the permutation, then XOR with the feedback terms).
    pub const Z0: usize = 288;
    pub const Z1: usize = 289;
    pub const Z2: usize = 290;
    /// The feedback terms t1n, t2n, t3n.
    pub const T1: usize = 291;
    pub const T2: usize = 292;
    pub const T3: usize = 293;
    /// The `And` temp.
    pub const TMP: usize = 294;
    /// The full state width.
    pub const STATE_BITS: usize = 295;
}

/// One Arx layer with the given ops (word_bits = 1).
fn arx1(ops: Vec<ArxOp>) -> Layer {
    Layer::Arx { word_bits: 1, ops }
}

/// The clock's shift `Permute` (identical every clock): the three
/// heads read the zeroed sources, every other bit shifts up one
/// position within its NLFSR segment, the free old bits
/// `s_93`/`s_177`/`s_288` (spec indices 92/176/287 — consumed by the
/// feedback terms, discarded by the shift) fill the Z registers' own
/// positions, and the scratch registers map to themselves.
fn shift_perm() -> Vec<usize> {
    let mut perm = vec![0usize; s::STATE_BITS];
    // The heads: s_1 ← t3n, s_94 ← t1n, s_178 ← t2n via the zero
    // sources (the head XORs in layer 3 add the terms).
    perm[0] = s::Z0;
    perm[93] = s::Z1;
    perm[177] = s::Z2;
    // The shifts: non-head k ← k-1.
    for k in 1..288usize {
        if k == 93 || k == 177 {
            continue;
        }
        perm[k] = k - 1;
    }
    // The Z registers' own positions take the free old bits.
    perm[s::Z0] = 92;
    perm[s::Z1] = 176;
    perm[s::Z2] = 287;
    // The scratch identities (T1/T2/T3 survive for layer 3; TMP is
    // dead after layer 1).
    perm[s::T1] = s::T1;
    perm[s::T2] = s::T2;
    perm[s::T3] = s::T3;
    perm[s::TMP] = s::TMP;
    perm
}

/// One Trivium clock as three layers: the feedback terms, the shift,
/// the head injections.
fn clock_layers(perm: &[usize]) -> Vec<Layer> {
    vec![
        arx1(vec![
            // Zero the head sources (full writes).
            ArxOp::Xor {
                dst: s::Z0,
                a: s::Z0,
                b: s::Z0,
            },
            ArxOp::Xor {
                dst: s::Z1,
                a: s::Z1,
                b: s::Z1,
            },
            ArxOp::Xor {
                dst: s::Z2,
                a: s::Z2,
                b: s::Z2,
            },
            // t1n = (s_66 ⊕ s_93) ⊕ s_91·s_92 ⊕ s_171
            ArxOp::Xor {
                dst: s::T1,
                a: 65,
                b: 92,
            },
            ArxOp::And {
                dst: s::TMP,
                a: 90,
                b: 91,
            },
            ArxOp::Xor {
                dst: s::T1,
                a: s::T1,
                b: s::TMP,
            },
            ArxOp::Xor {
                dst: s::T1,
                a: s::T1,
                b: 170,
            },
            // t2n = (s_162 ⊕ s_177) ⊕ s_175·s_176 ⊕ s_264
            ArxOp::Xor {
                dst: s::T2,
                a: 161,
                b: 176,
            },
            ArxOp::And {
                dst: s::TMP,
                a: 174,
                b: 175,
            },
            ArxOp::Xor {
                dst: s::T2,
                a: s::T2,
                b: s::TMP,
            },
            ArxOp::Xor {
                dst: s::T2,
                a: s::T2,
                b: 263,
            },
            // t3n = (s_243 ⊕ s_288) ⊕ s_286·s_287 ⊕ s_69
            ArxOp::Xor {
                dst: s::T3,
                a: 242,
                b: 287,
            },
            ArxOp::And {
                dst: s::TMP,
                a: 285,
                b: 286,
            },
            ArxOp::Xor {
                dst: s::T3,
                a: s::T3,
                b: s::TMP,
            },
            ArxOp::Xor {
                dst: s::T3,
                a: s::T3,
                b: 68,
            },
        ]),
        Layer::Permute {
            perm: perm.to_vec(),
        },
        arx1(vec![
            // s_1 = 0 ⊕ t3n, s_94 = 0 ⊕ t1n, s_178 = 0 ⊕ t2n.
            ArxOp::Xor {
                dst: 0,
                a: 0,
                b: s::T3,
            },
            ArxOp::Xor {
                dst: 93,
                a: 93,
                b: s::T1,
            },
            ArxOp::Xor {
                dst: 177,
                a: 177,
                b: s::T2,
            },
        ]),
    ]
}

/// Trivium's 1152-clock warm-up (288-bit state permutation) as a
/// [`Primitive`].
pub fn trivium() -> Primitive {
    let perm = shift_perm();
    let layers = clock_layers(&perm);
    Primitive {
        name: "TRIVIUM".into(),
        block_bits: 288,
        key_bits: 0,
        scratch_bits: s::STATE_BITS - 288,
        block_codec: Codec::BYTES,
        key_codec: Codec::BYTES,
        sboxes: vec![],
        rounds: (0..1152).map(|_| round(layers.clone())).collect(),
        key_schedule: KeySchedule::Independent {
            round_keys: 0,
            round_key_bits: 0,
        },
        feed_forward: FeedForward::None,
        kind: Kind::Permutation,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::sym_ir::eval;
    use crate::cryptanalysis::sym_ir::primitives::testutil::{h, rand_vec, rng, RANDOM_PAIRS};
    use crate::symmetric::trivium::Trivium;

    /// The eSTREAM Set 1 vector#0 key/IV, placed into the state per
    /// the reference's convention (the test-local placement mirrors
    /// `Trivium::new`: the integer's MSB at `s_73`).
    fn estream_placed_state() -> [u8; 288] {
        let key: [u8; 10] = h("80000000000000000000").try_into().unwrap();
        let iv: [u8; 10] = [0u8; 10];
        let mut s = [0u8; 288];
        for p in 0..80usize {
            let byte_idx = 9 - p / 8;
            let bit_pos = 7 - (p % 8);
            s[p] = (key[byte_idx] >> bit_pos) & 1;
            s[93 + p] = (iv[byte_idx] >> bit_pos) & 1;
        }
        s[285] = 1;
        s[286] = 1;
        s[287] = 1;
        s
    }

    /// Pack a reference state into a block (byte `j` bit `b` = state
    /// bit `8j+b` — the LSB-first packing `Codec::BYTES` uses) and
    /// unpack back.
    fn pack(s: &[u8; 288]) -> Vec<u8> {
        let mut out = vec![0u8; 36];
        for (j, byte) in out.iter_mut().enumerate() {
            for b in 0..8 {
                *byte |= s[8 * j + b] << b;
            }
        }
        out
    }

    fn unpack(block: &[u8]) -> [u8; 288] {
        let mut s = [0u8; 288];
        for (j, &byte) in block.iter().enumerate().take(36) {
            for b in 0..8 {
                s[8 * j + b] = (byte >> b) & 1;
            }
        }
        s
    }

    /// The warm-up matches the reference clock-by-clock: the placed
    /// eSTREAM state through 1152 primitive rounds equals the
    /// reference state after 1152 `clock()` calls.
    #[test]
    fn trivium_warmup_matches_reference() {
        let p = trivium();
        p.validate().expect("primitive validates");
        let placed = estream_placed_state();
        let got = unpack(&eval(&p, &[], &pack(&placed)));
        let mut tr = Trivium { s: placed };
        for _ in 0..1152 {
            tr.clock();
        }
        assert_eq!(got, tr.s, "warm-up state after 1152 clocks");
    }

    /// The eSTREAM Set 1 vector#0 tied through the primitive: the
    /// warm-up output state, then 512 reference clocks (64 keystream
    /// bytes, LSB-first) reproduce the official KAT prefix.
    #[test]
    fn trivium_estream_vector_through_primitive() {
        let p = trivium();
        let placed = estream_placed_state();
        let state1 = unpack(&eval(&p, &[], &pack(&placed)));
        let mut tr = Trivium { s: state1 };
        let mut ks = vec![0u8; 64];
        for byte in ks.iter_mut() {
            let mut b = 0u8;
            for j in 0..8 {
                b |= tr.clock() << j;
            }
            *byte = b;
        }
        let expected = h("38EB86FF730D7A9CAF8DF13A4420540DBB7B651464C87501552041C249F29A64D2FBF515610921EBE06C8F92CECF7F8098FF20CCCC6A62B97BE8EF7454FC80F9");
        assert_eq!(ks, expected, "eSTREAM Set 1 vector#0 through the primitive");
    }

    /// Fidelity gate: `RANDOM_PAIRS` random 36-byte states through
    /// the primitive vs 1152 reference clocks.
    #[test]
    fn trivium_matches_reference_on_random_states() {
        let p = trivium();
        let mut r = rng(0x71a4);
        for i in 0..RANDOM_PAIRS {
            let block = rand_vec(&mut r, 36);
            let got = unpack(&eval(&p, &[], &block));
            let mut s = [0u8; 288];
            for (j, &byte) in block.iter().enumerate() {
                for b in 0..8 {
                    s[8 * j + b] = (byte >> b) & 1;
                }
            }
            let mut tr = Trivium { s };
            for _ in 0..1152 {
                tr.clock();
            }
            assert_eq!(got, tr.s, "reference mismatch on state {i}");
        }
    }

    /// Structure and registry integration: the registered name resolves,
    /// the metadata matches, and the registry default (empty) key
    /// encrypts exactly like the reference.
    #[test]
    fn trivium_registry_entry_works() {
        use crate::cryptanalysis::cipher_registry::{primitive_by_name, RegisteredCipher};
        use crate::cryptanalysis::sym_ir::Kind;
        let p = trivium();
        assert_eq!(p.name, "TRIVIUM");
        assert_eq!(p.block_bytes(), 36);
        assert_eq!(p.key_bytes(), 0, "the key/IV placement is external");
        assert_eq!(p.num_rounds(), 1152, "one round per clock");
        assert_eq!(p.kind, Kind::Permutation);
        assert!(p.sboxes.is_empty());

        let (rp, key) = primitive_by_name("trivium").expect("trivium registered");
        assert_eq!(rp.name, "TRIVIUM");
        assert!(key.is_empty());
        let rc = RegisteredCipher::from_name("trivium").expect("from_name");
        let placed = estream_placed_state();
        let block = pack(&placed);
        let mut tr = Trivium { s: placed };
        for _ in 0..1152 {
            tr.clock();
        }
        assert_eq!(rc.encrypt(&block), pack(&tr.s), "registry default key");
    }
}
