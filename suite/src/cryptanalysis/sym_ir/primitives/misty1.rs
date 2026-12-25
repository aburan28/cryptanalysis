//! MISTY1 (Matsui, Mitsubishi 1996; RFC 2994) as a [`Primitive`], matching
//! `symmetric::misty1::Misty1` exactly.
//!
//! MISTY1 is the recursive-Feistel 64-bit cipher: FL pairs bracket four
//! rounds of two FO calls each, and both FO and the key schedule recurse
//! into FI — a 3-round network on 16 bits built from the **7→7** S-box
//! `S7` and the **9→9** S-box `S9`. It is the hardest expressibility fit
//! in this registry's legacy family, and it needs **no IR extension** —
//! but it does use the full bit-register vocabulary.
//!
//! **Why word_bits = 1.** The fi S-box fields are not byte-aligned: the
//! 16-bit fi input splits into a 7-bit low field `d7` (bits 0..7) and a
//! 9-bit high field `d9` (bits 7..16), and the cross-field XORs
//! (`d9 = S9[d9] ⊕ d7` puts a 7-bit value into a 9-bit field's low 7
//! bits) move bits between non-congruent positions. Only bit-level
//! registers express that uniformly, so the whole cipher and the whole
//! key schedule run on `word_bits = 1` Arx layers: every `Xor`/`Copy`/
//! `XorKey` is one bit, and the 7/9-bit `SboxParallel` layers sit on
//! top of the same state.
//!
//! **Block codec.** [`Codec::big(32)`]: `d0` = block bytes 0..4 as a
//! big-endian u32 occupies state bits `0..32` with the word value's bit
//! `t` at state bit `t` (LSB-first within the word), `d1` = bytes 4..8
//! at `32..64` — so the 16-bit fi/fo/fl windows are contiguous bit
//! ranges and the reference's byte-level arithmetic maps positionally.
//!
//! **Cipher state layout** (block 0..64, then scratch):
//! - `64..96` — the fo working field: `t1` (fo's low half) at `64..80`,
//!   `t0` (fo's high half) at `80..96`. fo copies its input in, runs the
//!   chain, and its closing layer XORs the swapped result `(t1, t0)`
//!   straight into the target half (no separate result field).
//! - `96..112` — the fl temporary `U` (the `And` outputs and the
//!   `¬r ∧ ek` emulation scratch; `And`/`Copy` overwrite, so no
//!   zero-init is needed).
//! - `112..368` — the **ek registers**: sixteen 16-bit slots, `ek[i]` at
//!   `112 + 16i`. The schedule cannot put key material into cipher
//!   registers (steps reject key operands, and there is no `AndKey`),
//!   and fl needs the ek values as *register* operands for its `And`/Or
//!   emulation — so round 1 opens with sixteen `AddRoundKey` layers that
//!   load `rk1..rk16 = ek[0..16]` into the slots (the scratch is zero at
//!   eval start, so `AddRoundKey` acts as a load). The slots are
//!   write-once and persist for all nine rounds.
//!
//! **fl** (input `[in, in+32)`, `l` = high half, `r` = low half; one Arx
//! layer of 112 ops): `r ⊕= l ∧ ek_a` is 16 `And` + 16 `Xor` against the
//! ek registers; `l ⊕= r ∨ ek_b` uses the standard emulation
//! `x ∨ y = x ⊕ (¬x ∧ y)` — `U ← r`, `XorConst 1` (bitwise NOT), `And`
//! with `ek_b`, then `l ⊕= r`, `l ⊕= U`.
//!
//! **fi** (field `[F, F+16)`, eight layers): `S9` at `F+7` (width 9);
//! cross1 (`d9` low 7 ⊞= `d7`, 7 `Xor`); `S7` at `F` (width 7); cross2
//! (`d7` ⊞= `d9` low 7 — the `& 0x7F` of the reference is automatic, the
//! field is 7 bits); the key XORs (7 + 9 `XorKey` from the 16-bit
//! subkey round key — in the cipher; plain `Xor` from an ek slot in the
//! key schedule, where key operands are rejected); `S9` at `F+7`;
//! cross3; and the output re-packing — the reference returns
//! `(d7 << 9) | d9`, i.e. d7 in the HIGH 7 bits and d9 in the LOW 9
//! bits, the opposite of the input layout, which on the field is exactly
//! a left rotation by 7 (a whole-state `Permute`, identity outside the
//! window).
//!
//! **fo** (input `[in, in+32)`, thirty-three layers): copy in (32 `Copy`),
//! then the reference chain — `t0 ⊕= ek[k]`, fi(`t0`, `ek[(k+5)%8+8]`),
//! `t0 ⊕= t1`; `t1 ⊕= ek[(k+2)%8]`, fi(`t1`, `ek[(k+1)%8+8]`),
//! `t1 ⊕= t0`; `t0 ⊕= ek[(k+7)%8]`, fi(`t0`, `ek[(k+3)%8+8]`),
//! `t0 ⊕= t1`; `t1 ⊕= ek[(k+4)%8]` — with the final layer XORing the
//! swapped result `(t1, t0)` into the cipher's target half (fo's output
//! is `(t1 << 16) | t0`, i.e. the halves swap).
//!
//! **Key schedule** (`KeySchedule::Nonlinear`, 400-bit register: key at
//! `0..128`, sixteen ek slots at `128..384`, 16-bit extraction window at
//! `384..400`). The reference schedule is `ek[i] = key[2i..2i+2]` (big-
//! endian u16) for `i < 8`, then `ek[8+i] = fi(ek[i], ek[(i+1) mod 8])`.
//! Steps 0..7 copy the key halves into the slots (16 `Copy` each, with
//! the byte-swap the BE u16 reading implies) and the window; steps
//! 8..15 copy `ek[i]` into slot `8+i`, run the schedule fi (subkey read
//! as plain `Xor` from slot `(i+1) mod 8`) and the window. The loaded
//! register's window region is zero, so **rk0 is the zero dummy** and
//! `rk_{i+1} = ek[i]` — the cipher references round key `ek index + 1`
//! (the FEAL/SQUARE convention).
//!
//! **Rounds.** Nine IR rounds: round 1 = the sixteen ek loads + the
//! initial FL pair; rounds 2/4/6/8 = the four FO pairs (`d1 ⊕= fo(d0,
//! 2p)`, `d0 ⊕= fo(d1, 2p+1)`); rounds 3/5/7 = the interleaved FL pairs
//! after pairs 0..2; round 9 = the final FL pair + the output swap
//! (`C = (d1 || d0)`, a closing `Permute` exchanging the two 32-bit
//! block halves). `Kind::Feistel`, `FeedForward::None`.
//!
//! **KATs.** The RFC 2994 §A.3 vector documented in `symmetric/misty1.rs`
//! (key `00112233445566778899aabbccddeeff`, PT `0123456789abcdef` → CT
//! `8b1da5f56ab3d07c`), a 1000-pair seeded fidelity gate against
//! `Misty1::encrypt_block`, a round-key KAT against a test-local
//! byte-level reconstruction of the reference schedule (independent of
//! the bit machinery), and the registry integration.

use super::{round, sbox_from_u8};
use crate::cryptanalysis::sbox::Sbox;
use crate::cryptanalysis::sym_ir::{
    ArxOp, Codec, FeedForward, KeySchedule, Kind, Layer, Primitive, SboxId,
};
use crate::symmetric::misty1::{S7, S9};

/// Cipher scratch register indices (word_bits = 1).
mod c {
    pub const W1: usize = 64; // fo working field: t1 at 64..80
    pub const W0: usize = 80; // fo working field: t0 at 80..96
    pub const U: usize = 96; // fl temporary, 96..112
    pub const EK: usize = 112; // ek registers: ek[i] at 112 + 16i
    pub const D0: usize = 0; // block halves
    pub const D1: usize = 32;
    pub const STATE_BITS: usize = 368;
}

/// Key-schedule register indices (word_bits = 1).
mod k {
    pub const EK: usize = 128; // ek slots: slot i at 128 + 16i
    pub const WIN: usize = 384; // extraction window, 384..400
    pub const STATE_BITS: usize = 400;
}

/// One Arx layer with the given ops (word_bits = 1).
fn arx1(ops: Vec<ArxOp>) -> Layer {
    Layer::Arx { word_bits: 1, ops }
}

/// The fi output re-packing: the reference returns `(d7 << 9) | d9` —
/// d7 in the HIGH 7 bits and d9 in the LOW 9 bits, the opposite of the
/// input layout (d7 low, d9 high). On the 16-bit field that is exactly a
/// left rotation by 7 (`out bit t = in bit (t + 7) mod 16`), as a
/// whole-state `Permute` (identity outside the window).
fn fi_rotate_perm(f: usize, state_bits: usize) -> Vec<usize> {
    let mut perm = vec![0usize; state_bits];
    for i in 0..state_bits {
        perm[i] = i;
    }
    for t in 0..16 {
        perm[f + t] = f + (t + 7) % 16;
    }
    perm
}

/// The fi network on field `[F, F+16)` with the subkey taken from round
/// key `rk` (the cipher variant — key operands are allowed in rounds):
/// eight layers. `state_bits` sizes the rotate permute.
fn fi_round_layers(f: usize, rk: usize, state_bits: usize) -> Vec<Layer> {
    let s9 = |off: usize| Layer::SboxParallel {
        sbox: SboxId(1),
        width_bits: 9,
        count: 1,
        bit_offset: off,
    };
    let s7 = |off: usize| Layer::SboxParallel {
        sbox: SboxId(0),
        width_bits: 7,
        count: 1,
        bit_offset: off,
    };
    // cross1: d9 low 7 bits ^= d7.
    let cross1 = arx1(
        (0..7)
            .map(|j| ArxOp::Xor {
                dst: f + 7 + j,
                a: f + 7 + j,
                b: f + j,
            })
            .collect(),
    );
    // cross2: d7 ^= d9 low 7 bits (the reference's `& 0x7F` is automatic:
    // the d7 field is 7 bits).
    let cross2 = arx1(
        (0..7)
            .map(|j| ArxOp::Xor {
                dst: f + j,
                a: f + j,
                b: f + 7 + j,
            })
            .collect(),
    );
    // key: d7 ^= ki >> 9 (7 bits), d9 ^= ki & 0x1FF (9 bits).
    let key = arx1(
        (0..7)
            .map(|j| ArxOp::XorKey {
                dst: f + j,
                round_key: rk,
                word: 9 + j,
            })
            .chain((0..9).map(|j| ArxOp::XorKey {
                dst: f + 7 + j,
                round_key: rk,
                word: j,
            }))
            .collect(),
    );
    // cross3 = cross1.
    vec![
        s9(f + 7),
        cross1,
        s7(f),
        cross2,
        key,
        s9(f + 7),
        arx1(
            (0..7)
                .map(|j| ArxOp::Xor {
                    dst: f + 7 + j,
                    a: f + 7 + j,
                    b: f + j,
                })
                .collect(),
        ),
        Layer::Permute {
            perm: fi_rotate_perm(f, state_bits),
        },
    ]
}

/// The schedule variant of fi: the subkey lives in ek slot `ki` (plain
/// `Xor` — key operands are rejected inside key-schedule steps).
fn fi_schedule_layers(f: usize, ki: usize) -> Vec<Layer> {
    let mut layers = fi_round_layers(f, 0, k::STATE_BITS);
    // Replace the key layer (index 4) with slot-based Xors.
    layers[4] = arx1(
        (0..7)
            .map(|j| ArxOp::Xor {
                dst: f + j,
                a: f + j,
                b: ki + 9 + j,
            })
            .chain((0..9).map(|j| ArxOp::Xor {
                dst: f + 7 + j,
                a: f + 7 + j,
                b: ki + j,
            }))
            .collect(),
    );
    layers
}

/// One fo call reading input half `input` (D0 or D1) and XORing the
/// swapped result `(t1, t0)` into target half `target`: the reference
/// chain, thirty layers.
fn fo_layers(k: usize, input: usize, target: usize) -> Vec<Layer> {
    let (w0, w1) = (c::W0, c::W1);
    // L1: copy the input halves into the working field (t0 = high, t1 = low).
    let layers_init = arx1(
        (0..16)
            .map(|j| ArxOp::Copy {
                dst: w1 + j,
                src: input + j,
            })
            .chain((0..16).map(|j| ArxOp::Copy {
                dst: w0 + j,
                src: input + 16 + j,
            }))
            .collect(),
    );
    let mut layers = vec![layers_init];

    // The chain steps: (round key of the `⊕= ek` step, fi subkey round
    // key; 0 = no fi). `ek[j]` is round key `j + 1` (the rk0 dummy).
    let steps: [(usize, usize); 4] = [
        (k + 1, (k + 5) % 8 + 9), // t0 ^= ek[k];        fi(t0, ek[(k+5)%8+8])
        ((k + 2) % 8 + 1, (k + 1) % 8 + 9), // t1 ^= ek[(k+2)%8]; fi(t1, ek[(k+1)%8+8])
        ((k + 7) % 8 + 1, (k + 3) % 8 + 9), // t0 ^= ek[(k+7)%8]; fi(t0, ek[(k+3)%8+8])
        ((k + 4) % 8 + 1, 0),     // t1 ^= ek[(k+4)%8]; (no fi after)
    ];
    for (i, &(rk, fi_rk)) in steps.iter().enumerate() {
        // Steps 0, 2 operate on t0 (w0); steps 1, 3 on t1 (w1).
        let dst_base = if i == 1 || i == 3 { w1 } else { w0 };
        layers.push(arx1(
            (0..16)
                .map(|j| ArxOp::XorKey {
                    dst: dst_base + j,
                    round_key: rk,
                    word: j,
                })
                .collect(),
        ));
        if i < 3 {
            // fi on the half just keyed, then the half XOR:
            // t0 ^= t1 after fi(t0); t1 ^= t0 after fi(t1).
            layers.extend(fi_round_layers(dst_base, fi_rk, c::STATE_BITS));
            let (dst, other) = if dst_base == w0 { (w0, w1) } else { (w1, w0) };
            layers.push(arx1(
                (0..16)
                    .map(|j| ArxOp::Xor {
                        dst: dst + j,
                        a: dst + j,
                        b: other + j,
                    })
                    .collect(),
            ));
        }
    }
    // Closing layer: XOR the swapped result into the target half.
    // result low 16 = t0 (w0), result high 16 = t1 (w1).
    layers.push(arx1(
        (0..16)
            .map(|j| ArxOp::Xor {
                dst: target + j,
                a: target + j,
                b: w0 + j,
            })
            .chain((0..16).map(|j| ArxOp::Xor {
                dst: target + 16 + j,
                a: target + 16 + j,
                b: w1 + j,
            }))
            .collect(),
    ));
    layers
}

/// One fl call on `[in, in+32)` with FL index `k` (0..10) and ek-register
/// slots `a`, `b`: one Arx layer of 112 ops.
fn fl_layers(k: usize, into: usize) -> Layer {
    // ek slot indices per the reference (fl even/odd branches).
    let (a, b) = if k.is_multiple_of(2) {
        (k / 2, (k / 2 + 6) % 8 + 8)
    } else {
        (((k - 1) / 2 + 2) % 8 + 8, ((k - 1) / 2 + 4) % 8)
    };
    let l = into + 16; // high half
    let r = into; // low half
    let u = c::U;
    let ea = c::EK + 16 * a;
    let eb = c::EK + 16 * b;
    let mut ops: Vec<ArxOp> = Vec::with_capacity(112);
    // r ^= l & ek_a
    ops.extend((0..16).map(|j| ArxOp::And {
        dst: u + j,
        a: l + j,
        b: ea + j,
    }));
    ops.extend((0..16).map(|j| ArxOp::Xor {
        dst: r + j,
        a: r + j,
        b: u + j,
    }));
    // l ^= r | ek_b  ==  l ^= r ^ (¬r ∧ ek_b)
    ops.extend((0..16).map(|j| ArxOp::Copy {
        dst: u + j,
        src: r + j,
    }));
    ops.extend((0..16).map(|j| ArxOp::XorConst {
        dst: u + j,
        value: 1,
    }));
    ops.extend((0..16).map(|j| ArxOp::And {
        dst: u + j,
        a: u + j,
        b: eb + j,
    }));
    ops.extend((0..16).map(|j| ArxOp::Xor {
        dst: l + j,
        a: l + j,
        b: r + j,
    }));
    ops.extend((0..16).map(|j| ArxOp::Xor {
        dst: l + j,
        a: l + j,
        b: u + j,
    }));
    arx1(ops)
}

/// MISTY1 (64-bit block, 128-bit key, 8 rounds) as a [`Primitive`].
pub fn misty1() -> Primitive {
    // ── key schedule ────────────────────────────────────────────────
    let mut steps: Vec<Vec<Layer>> = Vec::with_capacity(16);
    // Steps 0..7: key half i → ek slot i (BE u16 byte-swap) → window.
    for t in 0..8usize {
        let slot = k::EK + 16 * t;
        let mut ops: Vec<ArxOp> = Vec::with_capacity(32);
        // ek bit j (j < 8)  = key bit 16t + 8 + j  (key[2t+1])
        // ek bit 8+j (j < 8) = key bit 16t + j      (key[2t])
        ops.extend((0..8).map(|j| ArxOp::Copy {
            dst: slot + j,
            src: 16 * t + 8 + j,
        }));
        ops.extend((0..8).map(|j| ArxOp::Copy {
            dst: slot + 8 + j,
            src: 16 * t + j,
        }));
        ops.extend((0..16).map(|j| ArxOp::Copy {
            dst: k::WIN + j,
            src: slot + j,
        }));
        steps.push(vec![arx1(ops)]);
    }
    // Steps 8..15: ek[8+i] = fi(ek[i], ek[(i+1) mod 8]) → window.
    for i in 0..8usize {
        let src = k::EK + 16 * i;
        let dst = k::EK + 16 * (8 + i);
        let ki = k::EK + 16 * ((i + 1) % 8);
        let mut layers: Vec<Layer> = Vec::with_capacity(9);
        layers.push(arx1(
            (0..16)
                .map(|j| ArxOp::Copy {
                    dst: dst + j,
                    src: src + j,
                })
                .collect(),
        ));
        layers.extend(fi_schedule_layers(dst, ki));
        layers.push(arx1(
            (0..16)
                .map(|j| ArxOp::Copy {
                    dst: k::WIN + j,
                    src: dst + j,
                })
                .collect(),
        ));
        steps.push(layers);
    }

    // ── cipher rounds ───────────────────────────────────────────────
    let mut rounds = Vec::with_capacity(9);
    // Round 1: load the ek registers, then the initial FL pair (0, 1).
    let mut r1: Vec<Layer> = (0..16)
        .map(|i| Layer::AddRoundKey {
            round_key: i + 1,
            bit_offset: c::EK + 16 * i,
        })
        .collect();
    r1.push(fl_layers(0, c::D0));
    r1.push(fl_layers(1, c::D1));
    rounds.push(round(r1));
    // Rounds 2..8: FO pairs and interleaved FL pairs.
    for pair in 0..4usize {
        let mut layers = fo_layers(2 * pair, c::D0, c::D1); // d1 ^= fo(d0, 2p)
        layers.extend(fo_layers(2 * pair + 1, c::D1, c::D0)); // d0 ^= fo(d1, 2p+1)
        rounds.push(round(layers));
        if pair < 3 {
            rounds.push(round(vec![
                fl_layers(2 * pair + 2, c::D0),
                fl_layers(2 * pair + 3, c::D1),
            ]));
        }
    }
    // Round 9: final FL pair + the output swap (C = (d1 || d0)).
    let mut perm = vec![0usize; c::STATE_BITS];
    for i in 0..32 {
        perm[i] = 32 + i;
        perm[32 + i] = i;
    }
    for i in 64..c::STATE_BITS {
        perm[i] = i;
    }
    rounds.push(round(vec![
        fl_layers(8, c::D0),
        fl_layers(9, c::D1),
        Layer::Permute { perm },
    ]));

    Primitive {
        name: "MISTY1".into(),
        block_bits: 64,
        key_bits: 128,
        scratch_bits: c::STATE_BITS - 64,
        block_codec: Codec::big(32),
        key_codec: Codec::BYTES,
        sboxes: vec![
            sbox_from_u8(7, &S7),
            Sbox::new(9, 9, S9.iter().map(|&v| v as u32).collect()).expect("S9 table"),
        ],
        rounds,
        key_schedule: KeySchedule::Nonlinear {
            state_bits: k::STATE_BITS,
            steps,
            extract_offset: k::WIN,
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
    use crate::symmetric::misty1::Misty1;

    /// The RFC 2994 §A.3 reference vector documented in
    /// `symmetric/misty1.rs` (and pinned by its in-file test).
    #[test]
    fn misty1_known_vector() {
        let p = misty1();
        p.validate().expect("primitive validates");
        let key = h("00112233445566778899aabbccddeeff");
        let pt = h("0123456789abcdef");
        let ct = eval(&p, &key, &pt);
        assert_eq!(ct, h("8b1da5f56ab3d07c"), "MISTY1 known vector");
    }

    /// Fidelity gate: `RANDOM_PAIRS` seeded random (key, block) pairs
    /// against the reference implementation.
    #[test]
    fn misty1_matches_reference_on_random_pairs() {
        let p = misty1();
        let mut r = rng(0x4D157);
        for i in 0..RANDOM_PAIRS {
            let key = rand_vec(&mut r, 16);
            let pt = rand_vec(&mut r, 8);
            let k16: &[u8; 16] = key.as_slice().try_into().unwrap();
            let mut block = [0u8; 8];
            block.copy_from_slice(&pt);
            Misty1::new(k16).encrypt_block(&mut block);
            let got = eval(&p, &key, &pt);
            assert_eq!(got, block, "reference mismatch on pair {i}");
        }
    }

    /// Deterministic spot checks beyond the random loop (fixed keys).
    #[test]
    fn misty1_matches_reference_on_fixed_keys() {
        let p = misty1();
        for key_hex in [
            "00000000000000000000000000000000",
            "ffffffffffffffffffffffffffffffff",
            "00112233445566778899aabbccddeeff",
        ] {
            let key = h(key_hex);
            for pt_hex in ["0000000000000000", "ffffffffffffffff", "0123456789abcdef"] {
                let pt = h(pt_hex);
                let k16: &[u8; 16] = key.as_slice().try_into().unwrap();
                let mut block = [0u8; 8];
                block.copy_from_slice(&pt);
                Misty1::new(k16).encrypt_block(&mut block);
                assert_eq!(eval(&p, &key, &pt), block, "key {key_hex} pt {pt_hex}");
            }
        }
    }

    /// The round-key KAT: `expand_key_count` must produce, for every
    /// round, exactly the reference's expanded key — the test-local
    /// reconstruction below is independent of the IR's bit machinery
    /// (byte-level fi + the BE-u16 key halves).
    #[test]
    fn misty1_round_keys_match_reference_schedule() {
        fn fi_ref(input: u16, ki: u16) -> u16 {
            let mut d9: u16 = (input >> 7) & 0x1FF;
            let mut d7: u16 = input & 0x7F;
            d9 = S9[d9 as usize] ^ d7;
            d7 = (S7[d7 as usize] as u16) ^ d9;
            d7 &= 0x7F;
            d7 ^= ki >> 9;
            d9 ^= ki & 0x1FF;
            d9 = S9[d9 as usize] ^ d7;
            (d7 << 9) | d9
        }
        let p = misty1();
        let key = h("00112233445566778899aabbccddeeff");
        let mut expected = [0u16; 16];
        for i in 0..8 {
            expected[i] = u16::from_be_bytes([key[2 * i], key[2 * i + 1]]);
        }
        for i in 0..8 {
            expected[i + 8] = fi_ref(expected[i], expected[(i + 1) % 8]);
        }
        let rks = expand_key_count(&p, &key, 17);
        assert_eq!(rks.len(), 17, "rk0 dummy + 16 ek entries");
        assert!(
            rks[0].iter().all(|&w| w == 0),
            "round key 0 is the zero dummy"
        );
        for i in 0..16 {
            // The slot holds ek[i]'s bit j at bit j (LSB-first — the
            // convention XorKey and AddRoundKey consume), so the expected
            // bit-vector is the LE-byte encoding of ek[i].
            let want = p.key_codec.encode(&expected[i].to_le_bytes());
            assert_eq!(rks[1 + i], want, "round key {} (= ek[{}])", 1 + i, i);
        }
    }

    /// Structure and registry integration: the registered name resolves,
    /// the metadata matches, and the registry default key encrypts
    /// exactly like the reference implementation.
    #[test]
    fn misty1_registry_entry_works() {
        use crate::cryptanalysis::cipher_registry::{primitive_by_name, RegisteredCipher};
        use crate::cryptanalysis::sym_ir::Kind;
        let p = misty1();
        assert_eq!(p.name, "MISTY1");
        assert_eq!(p.block_bytes(), 8);
        assert_eq!(p.key_bytes(), 16);
        assert_eq!(p.num_rounds(), 9);
        assert_eq!(p.kind, Kind::Feistel);
        assert_eq!(p.sboxes.len(), 2);

        let (rp, key) = primitive_by_name("misty1").expect("misty1 registered");
        assert_eq!(rp.name, "MISTY1");
        let rc = RegisteredCipher::from_name("misty1").expect("from_name");
        let pt = h("0123456789abcdef");
        let k16: &[u8; 16] = key.as_slice().try_into().unwrap();
        let mut block = [0u8; 8];
        block.copy_from_slice(&pt);
        Misty1::new(k16).encrypt_block(&mut block);
        assert_eq!(
            rc.encrypt(&pt),
            block,
            "registry default key matches reference"
        );
    }
}
