//! **SAFER-K-64** — *Secure And Fast Encryption Routine*, key length 64
//! (Massey, FSE 1993) as a [`Primitive`], matching
//! `symmetric::safer::SaferK64::new` (the default **6-round**
//! parameterization) exactly.
//!
//! SAFER is the byte-oriented substitution-permutation network that
//! predated and influenced AES. Each round (state = eight bytes
//! `a..h`):
//!
//! 1. **Mixed XOR/add** with round key 1 — XOR on bytes `a,d,e,h`,
//!    modular add (mod 256) on bytes `b,c,f,g`;
//! 2. **Nonlinear layer** with round key 2 — `a,d,e,h` through `EXP`
//!    (`EXP[x] = 45^x mod 257`, Massey's table) then add the key byte;
//!    `b,c,f,g` through `LOG` then XOR the key byte;
//! 3. **3-level pseudo-Hadamard transform** (PHT) — twelve
//!    `pht(x, y)` pairs (`y += x; x += y`, mod 256) over the pairs
//!    `(a,b) (c,d) (e,f) (g,h)`, `(a,c) (e,g) (b,d) (f,h)`,
//!    `(a,e) (b,f) (c,g) (d,h)`, with the byte permutation
//!    `b↔e via c`, `d↔f via g` between the levels;
//!
//! and after the last round one more mixed XOR/add with the trailing
//! half-key (no nonlinear layer / PHT).
//!
//! **Encoding.** The byte-parallel mod-256 arithmetic is the reason
//! SAFER needs a **`word_bits = 8` register file** (the MISTY1
//! `word_bits = 1` precedent at larger width): every Arx `Add`/`Xor`
//! then works per byte with no carry across bytes. The EXP/LOG tables
//! are square 8→8 [`Layer::SboxLookup`]s applied **in place** (the eval
//! reads the input bits before writing the output bits). The PHT is 24
//! 8-bit adds; the inter-level permutation is a 64-bit [`Layer::Permute`].
//! `Codec::little(32)` for block and key (SAFER reads the bytes
//! directly — `block[0]` is the least-significant byte of state
//! register 0). `Kind::Spn`.
//!
//! **Key schedule** (the De Moliner reference, non-strengthened). Two
//! rolling 8-byte registers: `KA` pre-rotated left 5 from the key,
//! `KB` the key itself; each outer round rotates both left 6 and emits
//! two half-keys,
//!
//! ```text
//!     K_{2i}[j]   = KA[j] + EXP[EXP[(18i + j + 1)  mod 256]]
//!     K_{2i+1}[j] = KB[j] + EXP[EXP[(18i + j + 10) mod 256]]
//! ```
//!
//! The biases are **construction-time constants** (computed from the
//! reference's `EXP_TAB`). The extraction window IS the K region, so
//! `rk0` = the loaded key = `K_1` for free (the CAST5/RC5 convention);
//! 12 steps produce the remaining 12 half-keys (`rk_0..rk_12`, 13 in
//! all). Step 1 initializes both banks from the loaded key before the
//! K region is overwritten (KA: rol5∘rol6 = rol11; KB: copied — its
//! rol6 happens in step 2), steps 2..12 roll the active bank by 6.
//! Round `r` (0-based) mixes with `rk_{2r}`, applies the nonlinear
//! layer with `rk_{2r+1}`; the final mix uses `rk_{12}`.
//!
//! **Parameterization.** The reference's `with_rounds` (6..=10 rounds)
//! is a runtime behavior the static Primitive cannot encode — this is
//! the 6-round default (Massey's original recommendation); the reduced
//! and extended arms would be WP6-style `cut_rounds` views. The
//! K-variant's key-schedule weaknesses (Knudsen 1995) and SAFER+'s
//! Bluetooth-E0 history are documented in the reference; the Primitive
//! is the cryptanalysis-facing description. Decryption is out of scope,
//! as for every Primitive in this module.

use super::round;
use crate::cryptanalysis::sym_ir::{
    ArxOp, Codec, FeedForward, KeySchedule, Kind, Layer, Primitive, SboxId,
};
use crate::symmetric::safer::{EXP_TAB, LOG_TAB};

/// The S-box ids in [`Primitive::sboxes`]: 0 = EXP, 1 = LOG.
const EXP_ID: usize = 0;
const LOG_ID: usize = 1;

/// Cipher state register indices (word_bits = 8): the eight bytes
/// `a..h` at registers 0..8 (bits 0..64). The SboxLookups are in
/// place, so no scratch is needed.
mod c {
    pub const A: usize = 0;
    pub const B: usize = 1;
    pub const C: usize = 2;
    pub const D: usize = 3;
    pub const E: usize = 4;
    pub const F: usize = 5;
    pub const G: usize = 6;
    pub const H: usize = 7;
}

/// Key-schedule register indices (word_bits = 8): the K window (the
/// extracted half-key) at registers 0..8, KA at 8..16, KB at 16..24.
mod k {
    pub const K: usize = 0;
    pub const KA: usize = 8;
    pub const KB: usize = 16;
    pub const STATE_BITS: usize = 24 * 8;
}

/// The construction-time bias `EXP[EXP[(18i + j + offset) & 0xFF]]`
/// (`offset` = 1 for the KA half-keys, 10 for the KB ones).
fn bias(offset: usize, i: usize, j: usize) -> u8 {
    let idx = (18 * i + j + offset) & 0xFF;
    EXP_TAB[EXP_TAB[idx] as usize]
}

/// The 64-bit `Permute` of the inter-level byte permutation
/// `b↔e via c`, `d↔f via g`: new byte `j` ← old byte `src[j]`.
fn byte_perm(src: [usize; 8]) -> Vec<usize> {
    let mut perm = vec![0usize; 64];
    for j in 0..8 {
        for t in 0..8 {
            perm[8 * j + t] = 8 * src[j] + t;
        }
    }
    perm
}

/// The twelve PHT pairs in order (3 levels).
const PHT_PAIRS: [(usize, usize); 12] = [
    (c::A, c::B),
    (c::C, c::D),
    (c::E, c::F),
    (c::G, c::H),
    (c::A, c::C),
    (c::E, c::G),
    (c::B, c::D),
    (c::F, c::H),
    (c::A, c::E),
    (c::B, c::F),
    (c::C, c::G),
    (c::D, c::H),
];

/// SAFER-K-64 (64-bit block, 64-bit key, 6 rounds) as a [`Primitive`].
pub fn safer64() -> Primitive {
    // ── key schedule ────────────────────────────────────────────────
    let mut steps: Vec<Vec<Layer>> = Vec::with_capacity(12);
    for s in 1..=12usize {
        let even = s % 2 == 1; // odd step → the KA bank (K_{2i})
        let i = s.div_ceil(2);
        let mut ops: Vec<ArxOp> = Vec::with_capacity(32);
        let bank = if even { k::KA } else { k::KB };
        if s == 1 {
            // Step 1: initialize both banks from the loaded key before
            // the K region is overwritten. KA = rol5∘rol6 = rol11 of
            // the key; KB = the key (its rol6 happens in step 2).
            for j in 0..8 {
                ops.push(ArxOp::Rotl {
                    dst: k::KA + j,
                    src: k::K + j,
                    k: 11,
                });
                ops.push(ArxOp::Copy {
                    dst: k::KB + j,
                    src: k::K + j,
                });
            }
        } else {
            // Roll the active bank left 6.
            for j in 0..8 {
                ops.push(ArxOp::Rotl {
                    dst: bank + j,
                    src: bank + j,
                    k: 6,
                });
            }
        }
        // Emit: K[j] = bank[j] + bias.
        for j in 0..8 {
            ops.push(ArxOp::Copy {
                dst: k::K + j,
                src: bank + j,
            });
            ops.push(ArxOp::AddConst {
                dst: k::K + j,
                value: u64::from(bias(if even { 1 } else { 10 }, i, j)),
            });
        }
        steps.push(vec![Layer::Arx { word_bits: 8, ops }]);
    }

    // ── cipher rounds ───────────────────────────────────────────────
    let perm = byte_perm([0, 4, 1, 5, 2, 6, 3, 7]);
    let mut rounds: Vec<_> = Vec::with_capacity(25);
    for r in 0..6usize {
        let rk_mix = 2 * r;
        let rk_nl = 2 * r + 1;
        // 1. The mixed XOR/add key layer (XOR on a,d,e,h; add on b,c,f,g).
        let ops = vec![
            ArxOp::XorKey {
                dst: c::A,
                round_key: rk_mix,
                word: 0,
            },
            ArxOp::AddKey {
                dst: c::B,
                round_key: rk_mix,
                word: 1,
            },
            ArxOp::AddKey {
                dst: c::C,
                round_key: rk_mix,
                word: 2,
            },
            ArxOp::XorKey {
                dst: c::D,
                round_key: rk_mix,
                word: 3,
            },
            ArxOp::XorKey {
                dst: c::E,
                round_key: rk_mix,
                word: 4,
            },
            ArxOp::AddKey {
                dst: c::F,
                round_key: rk_mix,
                word: 5,
            },
            ArxOp::AddKey {
                dst: c::G,
                round_key: rk_mix,
                word: 6,
            },
            ArxOp::XorKey {
                dst: c::H,
                round_key: rk_mix,
                word: 7,
            },
        ];
        rounds.push(round(vec![Layer::Arx { word_bits: 8, ops }]));
        // 2. The in-place EXP/LOG nonlinear layer.
        let lookups: Vec<Layer> = [
            (c::A, EXP_ID),
            (c::B, LOG_ID),
            (c::C, LOG_ID),
            (c::D, EXP_ID),
            (c::E, EXP_ID),
            (c::F, LOG_ID),
            (c::G, LOG_ID),
            (c::H, EXP_ID),
        ]
        .iter()
        .map(|&(reg, id)| Layer::SboxLookup {
            sbox: SboxId(id),
            in_offset: reg * 8,
            out_offset: reg * 8,
        })
        .collect();
        rounds.push(round(lookups));
        // 3. The key-2 combine + the 3-level PHT (one layer).
        let mut ops: Vec<ArxOp> = vec![
            ArxOp::AddKey {
                dst: c::A,
                round_key: rk_nl,
                word: 0,
            },
            ArxOp::XorKey {
                dst: c::B,
                round_key: rk_nl,
                word: 1,
            },
            ArxOp::XorKey {
                dst: c::C,
                round_key: rk_nl,
                word: 2,
            },
            ArxOp::AddKey {
                dst: c::D,
                round_key: rk_nl,
                word: 3,
            },
            ArxOp::AddKey {
                dst: c::E,
                round_key: rk_nl,
                word: 4,
            },
            ArxOp::XorKey {
                dst: c::F,
                round_key: rk_nl,
                word: 5,
            },
            ArxOp::XorKey {
                dst: c::G,
                round_key: rk_nl,
                word: 6,
            },
            ArxOp::AddKey {
                dst: c::H,
                round_key: rk_nl,
                word: 7,
            },
        ];
        for &(x, y) in &PHT_PAIRS {
            // pht(x, y): y += x; x += y.
            ops.push(ArxOp::Add { dst: y, a: y, b: x });
            ops.push(ArxOp::Add { dst: x, a: x, b: y });
        }
        rounds.push(round(vec![Layer::Arx { word_bits: 8, ops }]));
        // 4. The inter-level byte permutation.
        rounds.push(round(vec![Layer::Permute { perm: perm.clone() }]));
    }
    // The final mixed XOR/add with the trailing half-key.
    let ops = vec![
        ArxOp::XorKey {
            dst: c::A,
            round_key: 12,
            word: 0,
        },
        ArxOp::AddKey {
            dst: c::B,
            round_key: 12,
            word: 1,
        },
        ArxOp::AddKey {
            dst: c::C,
            round_key: 12,
            word: 2,
        },
        ArxOp::XorKey {
            dst: c::D,
            round_key: 12,
            word: 3,
        },
        ArxOp::XorKey {
            dst: c::E,
            round_key: 12,
            word: 4,
        },
        ArxOp::AddKey {
            dst: c::F,
            round_key: 12,
            word: 5,
        },
        ArxOp::AddKey {
            dst: c::G,
            round_key: 12,
            word: 6,
        },
        ArxOp::XorKey {
            dst: c::H,
            round_key: 12,
            word: 7,
        },
    ];
    rounds.push(round(vec![Layer::Arx { word_bits: 8, ops }]));

    Primitive {
        name: "SAFER-K-64".into(),
        block_bits: 64,
        key_bits: 64,
        scratch_bits: 0,
        block_codec: Codec::little(32),
        key_codec: Codec::little(32),
        sboxes: vec![
            super::sbox_from_u8(8, &EXP_TAB),
            super::sbox_from_u8(8, &LOG_TAB),
        ],
        rounds,
        key_schedule: KeySchedule::Nonlinear {
            state_bits: k::STATE_BITS,
            steps,
            extract_offset: 0,
            round_key_bits: 64,
        },
        feed_forward: FeedForward::None,
        kind: Kind::Spn,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::sym_ir::primitives::testutil::{h, rand_vec, rng, RANDOM_PAIRS};
    use crate::cryptanalysis::sym_ir::{eval, expand_key_count};
    use crate::symmetric::safer::{expand_userkey, SaferK64};

    /// The libtomcrypt `safer_k64_test` vector documented in
    /// `symmetric/safer.rs` (Massey/De Moliner reference, 6 rounds).
    #[test]
    fn safer_known_vector() {
        let p = safer64();
        p.validate().expect("primitive validates");
        let key = h("0807060504030201");
        let pt = h("0102030405060708");
        let ct = eval(&p, &key, &pt);
        assert_eq!(ct, h("c8f29cdd87783ed9"), "SAFER-K-64 known vector");
    }

    /// Fidelity gate: `RANDOM_PAIRS` seeded random (8-byte key, block)
    /// pairs against the reference implementation (the 6-round default).
    #[test]
    fn safer_matches_reference_on_random_pairs() {
        let p = safer64();
        let mut r = rng(0x5AF37);
        for i in 0..RANDOM_PAIRS {
            let key = rand_vec(&mut r, 8);
            let pt = rand_vec(&mut r, 8);
            let k8: &[u8; 8] = key.as_slice().try_into().unwrap();
            let mut block = [0u8; 8];
            block.copy_from_slice(&pt);
            SaferK64::new(k8).encrypt_block(&mut block);
            let got = eval(&p, &key, &pt);
            assert_eq!(got, block, "reference mismatch on pair {i}");
        }
    }

    /// Deterministic spot checks beyond the random loop (fixed keys).
    #[test]
    fn safer_matches_reference_on_fixed_keys() {
        let p = safer64();
        for key_hex in [
            "0000000000000000",
            "ffffffffffffffff",
            "0807060504030201",
            "0123456789abcdef",
        ] {
            let key = h(key_hex);
            for pt_hex in [
                "0000000000000000",
                "ffffffffffffffff",
                "0102030405060708",
                "123456789abcdef0",
            ] {
                let pt = h(pt_hex);
                let k8: &[u8; 8] = key.as_slice().try_into().unwrap();
                let mut block = [0u8; 8];
                block.copy_from_slice(&pt);
                SaferK64::new(k8).encrypt_block(&mut block);
                assert_eq!(eval(&p, &key, &pt), block, "key {key_hex} pt {pt_hex}");
            }
        }
    }

    /// The round-key KAT: the 13 expanded half-keys must equal the
    /// reference's `expand_userkey` output directly (the reference is
    /// the authority for the rolling KA/KB registers and the bias
    /// constants).
    #[test]
    fn safer_round_keys_match_reference_schedule() {
        let p = safer64();
        let key = h("0807060504030201");
        let k8: &[u8; 8] = key.as_slice().try_into().unwrap();
        let expanded = expand_userkey(k8, 6);
        assert_eq!(expanded[0], 6, "the leading byte stores the round count");
        let rks = expand_key_count(&p, &key, 13);
        assert_eq!(rks.len(), 13, "rk0 (K_1, the loaded key) + 12 steps");
        for i in 0..13usize {
            // Half-key i = expanded[1 + 8i .. 1 + 8(i+1)], little-endian
            // in the 64-bit window (byte j at bits 8j..8j+8).
            let mut want = 0u64;
            for j in 0..8 {
                want |= u64::from(expanded[1 + 8 * i + j]) << (8 * j);
            }
            assert_eq!(rks[i], vec![want], "half-key {i}");
        }
    }

    /// Structure and registry integration: the registered name resolves,
    /// the metadata matches, and the registry default key encrypts
    /// exactly like the reference implementation.
    #[test]
    fn safer_registry_entry_works() {
        use crate::cryptanalysis::cipher_registry::{primitive_by_name, RegisteredCipher};
        use crate::cryptanalysis::sym_ir::Kind;
        let p = safer64();
        assert_eq!(p.name, "SAFER-K-64");
        assert_eq!(p.block_bytes(), 8);
        assert_eq!(p.key_bytes(), 8);
        assert_eq!(p.num_rounds(), 25, "6 rounds × 4 layers + the final mix");
        assert_eq!(p.kind, Kind::Spn);
        assert_eq!(p.sboxes.len(), 2, "EXP and LOG");

        let (rp, key) = primitive_by_name("safer64").expect("safer64 registered");
        assert_eq!(rp.name, "SAFER-K-64");
        let rc = RegisteredCipher::from_name("safer64").expect("from_name");
        let pt = h("0102030405060708");
        let k8: &[u8; 8] = key.as_slice().try_into().unwrap();
        let mut block = [0u8; 8];
        block.copy_from_slice(&pt);
        SaferK64::new(k8).encrypt_block(&mut block);
        assert_eq!(
            rc.encrypt(&pt),
            block,
            "registry default key matches reference"
        );
    }
}
