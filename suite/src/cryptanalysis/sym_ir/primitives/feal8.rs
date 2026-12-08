//! FEAL-8 (Miyaguchi, CRYPTO 1990; 64-bit key variant) as a [`Primitive`],
//! matching `symmetric::feal::Feal8` exactly.
//!
//! **Why a `Nonlinear` key schedule.** FEAL-8's schedule runs the keyless
//! round function `fk` through a rotating `(A, B, D)` state — it is not
//! GF(2)-linear, so [`KeySchedule::Linear`] cannot express it. The
//! [`KeySchedule::Nonlinear`] variant does: the key register is loaded with
//! the 64-bit master key at bit 0 (rest zero — which also gives the initial
//! `(A, B, D) = (K_L, K_R, 0)` for free), updated by 16 step-layer
//! sequences, and round key `i+1` is the 16-bit window extracted after step
//! `i`. The 16 subkeys `K_0..K_15` are produced two per `fk` computation:
//! step `2r` computes `out_r = fk(A_r, B_r ⊕ D_r)` and extracts its high
//! half; step `2r+1` rotates the state `(D, A, B) ← (A, B, out_r)` and
//! extracts the low half. Round key 0 (extracted before any step) is the
//! zero dummy — the loaded register's window region is zero — and is never
//! referenced by the cipher.
//!
//! **Positional round-key convention.** The IR carries round keys as bit
//! vectors and consumes them positionally: `AddRoundKey` XORs window bit
//! `j` into state bit `offset + j`. The reference implementation reads a
//! subkey `K` as a u16 (`K >> 8` high byte, `K & 0xFF` low byte). This
//! description places the subkey's HIGH byte at window bits `0..8`, so the
//! u16-value reading of a round key is byte-swapped relative to the
//! reference's `sk[]` array — the cipher consumption is exact either way
//! (verified byte-for-byte by the KATs below), and the subkey KAT compares
//! positionally: window bits `0..8` = `K >> 8`, bits `8..16` = `K & 0xFF`.
//!
//! **Cipher state (word_bits = 8, `Codec::BYTES` — byte register `j` =
//! state bits `8j..8j+8`, register value = byte value).** Registers 0..3
//! hold `L` (big-endian block bytes 0..3), 4..7 hold `R` (bytes 4..7), so
//! `a0..a3` (the MSB-first bytes of `R`) are registers 4..7. Scratch:
//! 8 = `a0` (receives `β0`), 9 = `a2` (receives `β1`), 10 = `a1`, 11 =
//! `a3`, 12 = raw `a0`, 13 = `t1`, 14 = `t2`, 15 = `u`/`f1`, 16 = `f2`,
//! 17 = `f0`, 18 = `f3`, 19..22 = combine temporaries, 23 spare.
//!
//! **The `β` placement trick.** `f` consumes the 16-bit round key as
//! `t1 = a0 ⊕ a1 ⊕ β0`, `t2 = a2 ⊕ a3 ⊕ β1`. One `AddRoundKey` at offset
//! 64 XORs the window's 16 bits into registers 8 and 9 — so registers 8/9
//! are laid out as (`a0`, `a2`): β0 (window bits `0..8`, the subkey high
//! byte) lands on `a0`, β1 on `a2`, and `t1 = reg8 ⊕ reg10`, `t2 = reg9 ⊕
//! reg11`. The same positional convention makes the whitening exact:
//! `AddRoundKey(K8)` at offset 0 XORs `K8 >> 8` into `L0` and `K8 & 0xFF`
//! into `L1`, matching `l ^= (K8 << 16) | K9` byte-for-byte.
//!
//! **Round function.** `s0(x, y) = ROL2((x + y) mod 256)` and
//! `s1(x, y) = ROL2((x + y + 1) mod 256)` are pure byte-register Arx:
//! `Add` (mod 2^8 at word_bits 8), `AddConst 1` (for `s1`), `Rotl 2` — no
//! S-box tables, so no DDT/LAT width explosion for the technique panels.
//! The serial chain `f1 → (f2, f0) → f3` is one ordered Arx op sequence;
//! the Feistel combine `(L, R) ← (R, L ⊕ f)` and swap are the trailing
//! `Xor`/`Copy` ops of the same layer.
//!
//! **Key register (216 bits, word_bits = 8).** 0..3 = `A`, 4..7 = `B`,
//! 8..11 = `D`, 12..15 = `out` bytes (`fk0..fk3`, MSB-first), 16..17 = the
//! extraction window (`extract_offset = 128`), 18..21 = `B ⊕ D` bytes,
//! 22 = `t1k`, 23 = `t2k`, 24..26 = fk temporaries.
//!
//! **Structure.** Pre-whitening (`K8..K11`) and `R ^= L` are round 0's
//! layers; the 8 Feistel rounds follow; round 9 is the post-mix (swap,
//! `R ^= L`) plus post-whitening (`K12..K15`) — mirroring the reference's
//! "FEAL omits the last swap" comment exactly. `Kind::Feistel`,
//! `FeedForward::None`. As with the DES description, the initial/final
//! structure sits inside the first/last round, so the generic decryption
//! bridge reports no inverse for this description.
//!
//! **KATs.** The known vector is the Cryptol formal-verification value
//! (key `0123456789abcdef`, PT `0000000000000000` → CT
//! `ceef2c86f2490752`, derived from Miyaguchi 1990) documented in
//! `symmetric/feal.rs`, together with the 16 subkeys that implementation
//! must produce for that key (`df3b ca36 … 0cb5`), checked positionally.
//! A round-trip KAT compares `eval` against `Feal8::encrypt_block` on
//! random pairs.

use super::round;
use crate::cryptanalysis::sym_ir::{
    ArxOp, Codec, FeedForward, KeySchedule, Kind, Layer, Primitive,
};

/// Scratch register indices of the cipher state (word_bits = 8).
mod c {
    pub const A0: usize = 8; // receives β0
    pub const A2: usize = 9; // receives β1
    pub const A1: usize = 10;
    pub const A3: usize = 11;
    pub const RAW_A0: usize = 12;
    pub const T1: usize = 13;
    pub const T2: usize = 14;
    pub const U: usize = 15; // u → f1
    pub const F2: usize = 16;
    pub const F0: usize = 17;
    pub const F3: usize = 18;
    pub const C0: usize = 19;
    pub const C1: usize = 20;
    pub const C2: usize = 21;
    pub const C3: usize = 22;
}

/// Key-register indices of the nonlinear schedule (word_bits = 8).
mod k {
    pub const A0: usize = 0; // A = K_L bytes (big-endian)
    pub const B0: usize = 4; // B = K_R bytes
    pub const D0: usize = 8; // D (zero at load)
    pub const OUT0: usize = 12; // out bytes fk0..fk3
    pub const E0: usize = 16; // window (extract_offset = 128)
    pub const BD0: usize = 18; // B ⊕ D bytes
    pub const T1K: usize = 22;
    pub const T2K: usize = 23;
    pub const FK0: usize = 24;
    pub const FK1: usize = 25;
    pub const FK3: usize = 26;
    pub const EXTRACT_OFFSET: usize = 128;
    pub const STATE_BITS: usize = 216;
}

fn arx8(ops: Vec<ArxOp>) -> Layer {
    Layer::Arx { word_bits: 8, ops }
}

/// The `fk(A, B ⊕ D)` computation shared by both steps of one subkey pair:
/// `bd = B ⊕ D`, then the fk chain into the out registers, then the
/// rotation of the (A, B, D) state is done by the caller (step 2r+1).
fn fk_chain_and_high_half() -> Vec<ArxOp> {
    vec![
        // bd = B ⊕ D (4 bytes)
        ArxOp::Xor {
            dst: k::BD0,
            a: k::B0,
            b: k::D0,
        },
        ArxOp::Xor {
            dst: k::BD0 + 1,
            a: k::B0 + 1,
            b: k::D0 + 1,
        },
        ArxOp::Xor {
            dst: k::BD0 + 2,
            a: k::B0 + 2,
            b: k::D0 + 2,
        },
        ArxOp::Xor {
            dst: k::BD0 + 3,
            a: k::B0 + 3,
            b: k::D0 + 3,
        },
        // t1k = a0 ⊕ a1, t2k = a2 ⊕ a3
        ArxOp::Xor {
            dst: k::T1K,
            a: k::A0,
            b: k::A0 + 1,
        },
        ArxOp::Xor {
            dst: k::T2K,
            a: k::A0 + 2,
            b: k::A0 + 3,
        },
        // fk1 = s1(t1k, t2k ⊕ b0) = ROL2(t1k + (t2k ⊕ b0) + 1)
        ArxOp::Xor {
            dst: k::FK0,
            a: k::T2K,
            b: k::BD0,
        },
        ArxOp::Add {
            dst: k::FK1,
            a: k::T1K,
            b: k::FK0,
        },
        ArxOp::AddConst {
            dst: k::FK1,
            value: 1,
        },
        ArxOp::Rotl {
            dst: k::FK1,
            src: k::FK1,
            k: 2,
        },
        // fk0 = s0(a0, fk1 ⊕ b2)
        ArxOp::Xor {
            dst: k::FK3,
            a: k::FK1,
            b: k::BD0 + 2,
        },
        ArxOp::Add {
            dst: k::FK0,
            a: k::A0,
            b: k::FK3,
        },
        ArxOp::Rotl {
            dst: k::FK0,
            src: k::FK0,
            k: 2,
        },
        // fk2 = s0(t2k, fk1 ⊕ b1)
        ArxOp::Xor {
            dst: k::FK3,
            a: k::FK1,
            b: k::BD0 + 1,
        },
        ArxOp::Add {
            dst: k::T2K,
            a: k::T2K,
            b: k::FK3,
        },
        ArxOp::Rotl {
            dst: k::T2K,
            src: k::T2K,
            k: 2,
        },
        // fk3 = s1(a3, fk2 ⊕ b3) = ROL2(a3 + (fk2 ⊕ b3) + 1)
        ArxOp::Xor {
            dst: k::FK3,
            a: k::T2K,
            b: k::BD0 + 3,
        },
        ArxOp::Add {
            dst: k::FK3,
            a: k::A0 + 3,
            b: k::FK3,
        },
        ArxOp::AddConst {
            dst: k::FK3,
            value: 1,
        },
        ArxOp::Rotl {
            dst: k::FK3,
            src: k::FK3,
            k: 2,
        },
        // out = (fk0, fk1, fk2, fk3)
        ArxOp::Copy {
            dst: k::OUT0,
            src: k::FK0,
        },
        ArxOp::Copy {
            dst: k::OUT0 + 1,
            src: k::FK1,
        },
        ArxOp::Copy {
            dst: k::OUT0 + 2,
            src: k::T2K,
        },
        ArxOp::Copy {
            dst: k::OUT0 + 3,
            src: k::FK3,
        },
        // window ← high16(out) = (fk0, fk1): window bits 0..8 = subkey high byte
        ArxOp::Copy {
            dst: k::E0,
            src: k::OUT0,
        },
        ArxOp::Copy {
            dst: k::E0 + 1,
            src: k::OUT0 + 1,
        },
    ]
}

/// The state rotation `(D, A, B) ← (A, B, out)` plus the low-half window.
fn rotate_and_low_half() -> Vec<ArxOp> {
    let mut ops = Vec::with_capacity(14);
    // D ← A (A still intact)
    for i in 0..4 {
        ops.push(ArxOp::Copy {
            dst: k::D0 + i,
            src: k::A0 + i,
        });
    }
    // A ← B
    for i in 0..4 {
        ops.push(ArxOp::Copy {
            dst: k::A0 + i,
            src: k::B0 + i,
        });
    }
    // B ← out
    for i in 0..4 {
        ops.push(ArxOp::Copy {
            dst: k::B0 + i,
            src: k::OUT0 + i,
        });
    }
    // window ← low16(out) = (fk2, fk3)
    ops.push(ArxOp::Copy {
        dst: k::E0,
        src: k::OUT0 + 2,
    });
    ops.push(ArxOp::Copy {
        dst: k::E0 + 1,
        src: k::OUT0 + 3,
    });
    ops
}

/// One Feistel round: arrange R into the β-receiving layout, add the round
/// key, run the f-chain, combine and swap.
fn feistel_round(round_key: usize) -> Vec<Layer> {
    vec![
        // Arrange: reg8 ← a0, reg9 ← a2, reg10 ← a1, reg11 ← a3, reg12 ← raw a0
        arx8(vec![
            ArxOp::Copy { dst: c::A0, src: 4 },
            ArxOp::Copy { dst: c::A2, src: 6 },
            ArxOp::Copy { dst: c::A1, src: 5 },
            ArxOp::Copy { dst: c::A3, src: 7 },
            ArxOp::Copy {
                dst: c::RAW_A0,
                src: 4,
            },
        ]),
        Layer::AddRoundKey {
            round_key,
            bit_offset: 64,
        },
        arx8(vec![
            // t1 = (a0⊕β0) ⊕ a1 ; t2 = (a2⊕β1) ⊕ a3
            ArxOp::Xor {
                dst: c::T1,
                a: c::A0,
                b: c::A1,
            },
            ArxOp::Xor {
                dst: c::T2,
                a: c::A2,
                b: c::A3,
            },
            // f1 = ROL2(t1 + t2 + 1)
            ArxOp::Add {
                dst: c::U,
                a: c::T1,
                b: c::T2,
            },
            ArxOp::AddConst {
                dst: c::U,
                value: 1,
            },
            ArxOp::Rotl {
                dst: c::U,
                src: c::U,
                k: 2,
            },
            // f2 = ROL2(t2 + f1)
            ArxOp::Add {
                dst: c::F2,
                a: c::T2,
                b: c::U,
            },
            ArxOp::Rotl {
                dst: c::F2,
                src: c::F2,
                k: 2,
            },
            // f0 = ROL2(a0_raw + f1)
            ArxOp::Add {
                dst: c::F0,
                a: c::RAW_A0,
                b: c::U,
            },
            ArxOp::Rotl {
                dst: c::F0,
                src: c::F0,
                k: 2,
            },
            // f3 = ROL2(a3 + f2 + 1)
            ArxOp::Add {
                dst: c::F3,
                a: c::A3,
                b: c::F2,
            },
            ArxOp::AddConst {
                dst: c::F3,
                value: 1,
            },
            ArxOp::Rotl {
                dst: c::F3,
                src: c::F3,
                k: 2,
            },
            // combine: R' = L ⊕ f  (into temporaries; L still intact)
            ArxOp::Xor {
                dst: c::C0,
                a: 0,
                b: c::F0,
            },
            ArxOp::Xor {
                dst: c::C1,
                a: 1,
                b: c::U,
            },
            ArxOp::Xor {
                dst: c::C2,
                a: 2,
                b: c::F2,
            },
            ArxOp::Xor {
                dst: c::C3,
                a: 3,
                b: c::F3,
            },
            // swap: L ← R ; R ← combine
            ArxOp::Copy { dst: 0, src: 4 },
            ArxOp::Copy { dst: 1, src: 5 },
            ArxOp::Copy { dst: 2, src: 6 },
            ArxOp::Copy { dst: 3, src: 7 },
            ArxOp::Copy { dst: 4, src: c::C0 },
            ArxOp::Copy { dst: 5, src: c::C1 },
            ArxOp::Copy { dst: 6, src: c::C2 },
            ArxOp::Copy { dst: 7, src: c::C3 },
        ]),
    ]
}

/// FEAL-8 (64-bit key, 8 rounds) as a [`Primitive`].
pub fn feal8() -> Primitive {
    // 16 schedule steps: per subkey pair, fk+high-half then rotate+low-half.
    let mut steps: Vec<Vec<Layer>> = Vec::with_capacity(16);
    for _ in 0..8 {
        steps.push(vec![arx8(fk_chain_and_high_half())]);
        steps.push(vec![arx8(rotate_and_low_half())]);
    }

    let mut rounds = Vec::with_capacity(10);
    // Round 0: pre-whitening (K8..K11 = rk9..rk12) then R ^= L.
    rounds.push(round(vec![
        Layer::AddRoundKey {
            round_key: 9,
            bit_offset: 0,
        },
        Layer::AddRoundKey {
            round_key: 10,
            bit_offset: 16,
        },
        Layer::AddRoundKey {
            round_key: 11,
            bit_offset: 32,
        },
        Layer::AddRoundKey {
            round_key: 12,
            bit_offset: 48,
        },
        arx8(vec![
            ArxOp::Xor { dst: 4, a: 4, b: 0 },
            ArxOp::Xor { dst: 5, a: 5, b: 1 },
            ArxOp::Xor { dst: 6, a: 6, b: 2 },
            ArxOp::Xor { dst: 7, a: 7, b: 3 },
        ]),
    ]));
    // Rounds 1..8: Feistel rounds with K_0..K_7 = rk1..rk8.
    for i in 0..8 {
        rounds.push(round(feistel_round(1 + i)));
    }
    // Round 9: post-mix (swap, R ^= L) then post-whitening (K12..K15 = rk13..rk16).
    rounds.push(round(vec![
        arx8(vec![
            ArxOp::Xor {
                dst: c::C0,
                a: 0,
                b: 4,
            },
            ArxOp::Xor {
                dst: c::C1,
                a: 1,
                b: 5,
            },
            ArxOp::Xor {
                dst: c::C2,
                a: 2,
                b: 6,
            },
            ArxOp::Xor {
                dst: c::C3,
                a: 3,
                b: 7,
            },
            ArxOp::Copy { dst: 0, src: 4 },
            ArxOp::Copy { dst: 1, src: 5 },
            ArxOp::Copy { dst: 2, src: 6 },
            ArxOp::Copy { dst: 3, src: 7 },
            ArxOp::Copy { dst: 4, src: c::C0 },
            ArxOp::Copy { dst: 5, src: c::C1 },
            ArxOp::Copy { dst: 6, src: c::C2 },
            ArxOp::Copy { dst: 7, src: c::C3 },
        ]),
        Layer::AddRoundKey {
            round_key: 13,
            bit_offset: 0,
        },
        Layer::AddRoundKey {
            round_key: 14,
            bit_offset: 16,
        },
        Layer::AddRoundKey {
            round_key: 15,
            bit_offset: 32,
        },
        Layer::AddRoundKey {
            round_key: 16,
            bit_offset: 48,
        },
    ]));

    Primitive {
        name: "FEAL-8".into(),
        block_bits: 64,
        key_bits: 64,
        scratch_bits: 128,
        block_codec: Codec::BYTES,
        key_codec: Codec::BYTES,
        sboxes: Vec::new(),
        rounds,
        key_schedule: KeySchedule::Nonlinear {
            state_bits: k::STATE_BITS,
            steps,
            extract_offset: k::EXTRACT_OFFSET,
            round_key_bits: 16,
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
    use crate::symmetric::feal::Feal8;

    /// The Cryptol/Miyaguchi known vector documented in `symmetric/feal.rs`.
    #[test]
    fn feal8_known_vector() {
        let p = feal8();
        p.validate().expect("primitive validates");
        let key = h("0123456789abcdef");
        let pt = h("0000000000000000");
        let ct = eval(&p, &key, &pt);
        assert_eq!(ct, h("ceef2c86f2490752"), "FEAL-8 known vector");
    }

    /// The 16 subkeys the reference must produce for the known key, checked
    /// positionally (window bits 0..8 = subkey high byte — the IR's
    /// positional convention; see the module docs).
    #[test]
    fn feal8_subkeys_match_documented() {
        let p = feal8();
        let key = h("0123456789abcdef");
        let documented: [u16; 16] = [
            0xdf3b, 0xca36, 0xf17c, 0x1aec, 0x45a5, 0xb9c7, 0x26eb, 0xad25, 0x8b2a, 0xecb7, 0xac50,
            0x9d4c, 0x22cd, 0x479b, 0xa8d5, 0x0cb5,
        ];
        let rks = expand_key_count(&p, &key, 17);
        assert_eq!(rks.len(), 17, "rk0 dummy + 16 subkeys");
        // rk0: the window before any step — the loaded register's window
        // region is zero.
        assert!(
            rks[0].iter().all(|&w| w == 0),
            "round key 0 is the zero dummy"
        );
        for (i, k) in documented.iter().enumerate() {
            let rk = &rks[1 + i];
            let lo = (rk[0] & 0xFF) as u8; // window bits 0..8 = subkey HIGH byte
            let hi = ((rk[0] >> 8) & 0xFF) as u8; // window bits 8..16 = subkey LOW byte
            assert_eq!(lo, (k >> 8) as u8, "subkey {i} high byte");
            assert_eq!(hi, (k & 0xFF) as u8, "subkey {i} low byte");
        }
    }

    /// Fidelity gate: `RANDOM_PAIRS` seeded random (key, block) pairs against
    /// the reference implementation.
    #[test]
    fn feal8_matches_reference_on_random_pairs() {
        let p = feal8();
        let mut r = rng(0xFE1A108);
        for i in 0..RANDOM_PAIRS {
            let key = rand_vec(&mut r, 8);
            let pt = rand_vec(&mut r, 8);
            let k8: &[u8; 8] = key.as_slice().try_into().unwrap();
            let mut block = [0u8; 8];
            block.copy_from_slice(&pt);
            Feal8::new(k8).encrypt_block(&mut block);
            let got = eval(&p, &key, &pt);
            assert_eq!(got, block, "reference mismatch on pair {i}");
        }
    }

    /// Deterministic spot checks beyond the random loop (fixed keys).
    #[test]
    fn feal8_matches_reference_on_fixed_keys() {
        let p = feal8();
        for key_hex in ["0000000000000000", "ffffffffffffffff", "0123456789abcdef"] {
            let key = h(key_hex);
            for pt_hex in ["0000000000000000", "ffffffffffffffff", "0123456789abcdef"] {
                let pt = h(pt_hex);
                let k8: &[u8; 8] = key.as_slice().try_into().unwrap();
                let mut block = [0u8; 8];
                block.copy_from_slice(&pt);
                Feal8::new(k8).encrypt_block(&mut block);
                assert_eq!(eval(&p, &key, &pt), block, "key {key_hex} pt {pt_hex}");
            }
        }
    }

    /// The registry integration: `primitive_by_name("feal8")` and
    /// `RegisteredCipher::from_name` work end to end, and the registry's
    /// default key encrypts exactly like the reference implementation.
    #[test]
    fn feal8_registry_entry_works() {
        use crate::cryptanalysis::cipher_registry::{primitive_by_name, RegisteredCipher};
        let (p, key) = primitive_by_name("feal8").expect("feal8 registered");
        assert_eq!(p.name, "FEAL-8");
        assert_eq!(p.block_bytes(), 8);
        assert_eq!(p.key_bytes(), 8);
        let rc = RegisteredCipher::from_name("feal8").expect("from_name");
        let pt = h("0000000000000000");
        let k8: &[u8; 8] = key.as_slice().try_into().unwrap();
        let mut block = [0u8; 8];
        block.copy_from_slice(&pt);
        Feal8::new(k8).encrypt_block(&mut block);
        assert_eq!(
            rc.encrypt(&pt),
            block,
            "registry default key matches reference"
        );
        // The alias resolves identically.
        assert!(primitive_by_name("feal-8").is_some());
    }
}
