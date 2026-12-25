//! RC5-32/12/16 (Rivest 1994) as a [`Primitive`], matching
//! `symmetric::rc5::Rc5` exactly.
//!
//! RC5 is the canonical parameterized ARX cipher — registered here in
//! its canonical form (32-bit words, 12 rounds, 16-byte key, 64-bit
//! block). It is the first **`ArxOp::RotlReg`** user: its signature
//! data-dependent rotations (`rotate_left(b & 31)` / `rotate_left(a &
//! 31)`, amounts from the other half's state) are exactly the new op.
//!
//! **Block codec.** `Codec::little(32)` — RC5 reads the halves as
//! little-endian u32 (`a = block[0..4]`, `b = block[4..8]`), and the
//! 128-bit key loads as the four little-endian schedule words `l[0..4]`
//! for free (the reference's key loading `l[i/4] |= key[i] << 8*(i%4)`
//! *is* the LE-u32 word read).
//!
//! **Cipher** (state 96 bits: `a` at 0..32, `b` at 32..64, scratch `T`
//! at 64..96; word_bits 32). The reference is
//!
//! ```text
//! a ⊞= s[0];  b ⊞= s[1];
//! for i = 1..=12:
//!     a = (a ⊕ b) <<< (b & 31) ⊞ s[2i]
//!     b = (b ⊕ a) <<< (a & 31) ⊞ s[2i+1]
//! ```
//!
//! with no output swap. Twelve IR rounds: round 1 folds the
//! whitening (`AddKey` words 0/1 of round key 1 = the pair
//! `(s[0], s[1])`) into the first round's layer; rounds 2..12 are
//! `[Xor T←a⊕b, RotlReg T by b, AddKey T word 0, Copy a←T, Xor
//! T←b⊕a, RotlReg T by a, AddKey T word 1, Copy b←T]` — the A side
//! reads the old `b`, the B side the new `a`, exactly as the reference
//! orders them. Round `i` references round key `i + 1` (the pair
//! `(s[2i], s[2i+1])`, words 0/1 — the SEED/Kuznyechik window-pair
//! convention).
//!
//! **Key schedule** (`KeySchedule::Nonlinear`, 1152-bit register: `l`
//! at 0..128 — the loaded key; `s[0..26]` at 128..960; `a`, `b` at
//! 960..1024; the shift temp and the `31` mask register at 1024..1088;
//! the 64-bit window at 1088..1152). The schedule is re-phased into
//! **thirteen steps**:
//!
//! - Step 0 — one 80-layer mega-step: the s-init (`s[0] = P32`,
//!   `s[i] = s[i-1] + Q32` via `Copy` + `AddConst`; the `31` mask
//!   register via `AddConst`), then the 78 mixing iterations (each one
//!   10-op layer: `s[i] = rotl3(s[i] + a + b)`; `a = s[i]`;
//!   `sh = (a + b) & 31` via `Add` + `And`;
//!   `l[j] = rotl_sh(l[j] + a + b)` via two `Add`s and **`RotlReg`** —
//!   the data-dependent rotation amount in a register; `b = l[j]`;
//!   the cyclic `i`/`j` indices are compile-time constants), ending
//!   with the pair-0 copy into the window.
//! - Steps 1..12 — the pair-`j` copies (`(s[2j], s[2j+1])` → window).
//!
//! The loaded register's window is zero, so **rk0 is the zero dummy**
//! and `rk_{j+1}` = the pair `j` — the whitening references round key
//! 1, round `i` references round key `i + 1` (the FEAL/SQUARE/MISTY1/
//! ARIA/Kuznyechik/HIGHT/SEED convention).
//!
//! **KATs.** The Rivest 1994 vector documented in `symmetric/rc5.rs`
//! (key `915f4619be41b2516355a50110a9ce91`, PT `21a5dbee154b8f6d` → CT
//! `f7c013ac5b2b8952`), a 1000-pair seeded fidelity gate against
//! `Rc5::encrypt_block`, fixed-key spot checks, a round-key KAT against
//! a test-local reconstruction of the key expansion (independent of the
//! IR's layer machinery), and the registry integration.

use super::round;
use crate::cryptanalysis::sym_ir::{
    ArxOp, Codec, FeedForward, KeySchedule, Kind, Layer, Primitive,
};
use crate::symmetric::rc5::{P32, Q32};

/// Key-schedule register indices (word_bits = 32).
mod k {
    pub const L: usize = 0; // l[0..4] at regs 0..4 (bits 0..128)
    pub const S: usize = 4; // s[i] at reg 4+i (bits 128..960)
    pub const A: usize = 30; // bits 960..992
    pub const B: usize = 31; // bits 992..1024
    pub const SH: usize = 32; // shift temp, bits 1024..1056
    pub const MASK: usize = 33; // the 31 mask register, bits 1056..1088
    pub const WIN: usize = 34; // window regs 34, 35 (bits 1088..1152)
    pub const STATE_BITS: usize = 1152;
}

/// Cipher register indices (word_bits = 32).
mod c {
    pub const A: usize = 0;
    pub const B: usize = 1;
    pub const T: usize = 2; // scratch
}

/// One Arx layer with the given ops (word_bits = 32).
fn arx32(ops: Vec<ArxOp>) -> Layer {
    Layer::Arx { word_bits: 32, ops }
}

/// RC5-32/12/16 (64-bit block, 128-bit key, 12 rounds) as a [`Primitive`].
pub fn rc5() -> Primitive {
    // ── key schedule ────────────────────────────────────────────────
    let mut steps: Vec<Vec<Layer>> = Vec::with_capacity(13);
    // Step 0: the mega-step — s-init, mask register, 78 mixing
    // iterations, pair-0 copy.
    let mut step0: Vec<Layer> = Vec::with_capacity(80);
    let mut init: Vec<ArxOp> = vec![ArxOp::AddConst {
        dst: k::S,
        value: P32 as u64,
    }];
    for i in 1..26usize {
        init.push(ArxOp::Copy {
            dst: k::S + i,
            src: k::S + i - 1,
        });
        init.push(ArxOp::AddConst {
            dst: k::S + i,
            value: Q32 as u64,
        });
    }
    init.push(ArxOp::AddConst {
        dst: k::MASK,
        value: 31,
    });
    step0.push(arx32(init));
    // The 78 mixing iterations: iteration u uses i = u % 26, j = u % 4.
    for u in 0..78usize {
        let i = u % 26;
        let j = u % 4;
        let si = k::S + i;
        let lj = k::L + j;
        step0.push(arx32(vec![
            // s[i] = rotl3(s[i] + a + b)
            ArxOp::Add {
                dst: si,
                a: si,
                b: k::A,
            },
            ArxOp::Add {
                dst: si,
                a: si,
                b: k::B,
            },
            ArxOp::Rotl {
                dst: si,
                src: si,
                k: 3,
            },
            ArxOp::Copy { dst: k::A, src: si },
            // sh = (a + b) & 31
            ArxOp::Add {
                dst: k::SH,
                a: k::A,
                b: k::B,
            },
            ArxOp::And {
                dst: k::SH,
                a: k::SH,
                b: k::MASK,
            },
            // l[j] = rotl_sh(l[j] + a + b);  b = l[j]
            ArxOp::Add {
                dst: lj,
                a: lj,
                b: k::A,
            },
            ArxOp::Add {
                dst: lj,
                a: lj,
                b: k::B,
            },
            ArxOp::RotlReg {
                dst: lj,
                src: lj,
                amt: k::SH,
            },
            ArxOp::Copy { dst: k::B, src: lj },
        ]));
    }
    // Pair 0 into the window (rk1).
    step0.push(arx32(vec![
        ArxOp::Copy {
            dst: k::WIN,
            src: k::S,
        },
        ArxOp::Copy {
            dst: k::WIN + 1,
            src: k::S + 1,
        },
    ]));
    steps.push(step0);
    // Steps 1..12: the pair-j copies (rk_{j+1} = pair j).
    for j in 1..13usize {
        steps.push(vec![arx32(vec![
            ArxOp::Copy {
                dst: k::WIN,
                src: k::S + 2 * j,
            },
            ArxOp::Copy {
                dst: k::WIN + 1,
                src: k::S + 2 * j + 1,
            },
        ])]);
    }

    // ── cipher rounds ───────────────────────────────────────────────
    let mut rounds = Vec::with_capacity(12);
    for i in 1..=12usize {
        // Round i consumes the pair (s[2i], s[2i+1]) = round key i + 1;
        // the whitening (folded into round 1) consumes pair 0 = round
        // key 1.
        let rk = i + 1;
        let mut ops: Vec<ArxOp> = Vec::with_capacity(10);
        if i == 1 {
            // The whitening: a ⊞= s[0], b ⊞= s[1].
            ops.push(ArxOp::AddKey {
                dst: c::A,
                round_key: 1,
                word: 0,
            });
            ops.push(ArxOp::AddKey {
                dst: c::B,
                round_key: 1,
                word: 1,
            });
        }
        // a = (a ⊕ b) <<< (b & 31) ⊞ s[2i]   (reads the old b)
        ops.extend(vec![
            ArxOp::Xor {
                dst: c::T,
                a: c::A,
                b: c::B,
            },
            ArxOp::RotlReg {
                dst: c::T,
                src: c::T,
                amt: c::B,
            },
            ArxOp::AddKey {
                dst: c::T,
                round_key: rk,
                word: 0,
            },
            ArxOp::Copy {
                dst: c::A,
                src: c::T,
            },
        ]);
        // b = (b ⊕ a) <<< (a & 31) ⊞ s[2i+1]  (reads the new a)
        ops.extend(vec![
            ArxOp::Xor {
                dst: c::T,
                a: c::B,
                b: c::A,
            },
            ArxOp::RotlReg {
                dst: c::T,
                src: c::T,
                amt: c::A,
            },
            ArxOp::AddKey {
                dst: c::T,
                round_key: rk,
                word: 1,
            },
            ArxOp::Copy {
                dst: c::B,
                src: c::T,
            },
        ]);
        rounds.push(round(vec![arx32(ops)]));
    }

    Primitive {
        name: "RC5-32/12/16".into(),
        block_bits: 64,
        key_bits: 128,
        scratch_bits: 32,
        block_codec: Codec::little(32),
        key_codec: Codec::little(32),
        sboxes: Vec::new(),
        rounds,
        key_schedule: KeySchedule::Nonlinear {
            state_bits: k::STATE_BITS,
            steps,
            extract_offset: k::WIN * 32,
            round_key_bits: 64,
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
    use crate::symmetric::rc5::Rc5;

    /// The Rivest 1994 vector documented in `symmetric/rc5.rs` (and
    /// pinned by its in-file test).
    #[test]
    fn rc5_known_vector() {
        let p = rc5();
        p.validate().expect("primitive validates");
        let key = h("915f4619be41b2516355a50110a9ce91");
        let pt = h("21a5dbee154b8f6d");
        let ct = eval(&p, &key, &pt);
        assert_eq!(ct, h("f7c013ac5b2b8952"), "RC5 known vector");
    }

    /// Fidelity gate: `RANDOM_PAIRS` seeded random (key, block) pairs
    /// against the reference implementation.
    #[test]
    fn rc5_matches_reference_on_random_pairs() {
        let p = rc5();
        let mut r = rng(0x5C1A5);
        for i in 0..RANDOM_PAIRS {
            let key = rand_vec(&mut r, 16);
            let pt = rand_vec(&mut r, 8);
            let k16: &[u8; 16] = key.as_slice().try_into().unwrap();
            let mut block = [0u8; 8];
            block.copy_from_slice(&pt);
            Rc5::new(k16).encrypt_block(&mut block);
            let got = eval(&p, &key, &pt);
            assert_eq!(got, block, "reference mismatch on pair {i}");
        }
    }

    /// Deterministic spot checks beyond the random loop (fixed keys).
    #[test]
    fn rc5_matches_reference_on_fixed_keys() {
        let p = rc5();
        for key_hex in [
            "00000000000000000000000000000000",
            "ffffffffffffffffffffffffffffffff",
            "915f4619be41b2516355a50110a9ce91",
        ] {
            let key = h(key_hex);
            for pt_hex in ["0000000000000000", "ffffffffffffffff", "21a5dbee154b8f6d"] {
                let pt = h(pt_hex);
                let k16: &[u8; 16] = key.as_slice().try_into().unwrap();
                let mut block = [0u8; 8];
                block.copy_from_slice(&pt);
                Rc5::new(k16).encrypt_block(&mut block);
                assert_eq!(eval(&p, &key, &pt), block, "key {key_hex} pt {pt_hex}");
            }
        }
    }

    /// The round-key KAT: `expand_key_count` must produce, for every
    /// round, exactly the reference's subkey pairs — the test-local
    /// reconstruction below is independent of the IR's layer machinery.
    #[test]
    fn rc5_round_keys_match_reference_schedule() {
        fn subkeys(key: &[u8; 16]) -> [u32; 26] {
            let mut l = [0u32; 4];
            for i in 0..16 {
                l[i / 4] |= (key[i] as u32) << (8 * (i % 4));
            }
            let mut s = [0u32; 26];
            s[0] = P32;
            for i in 1..26 {
                s[i] = s[i - 1].wrapping_add(Q32);
            }
            let (mut a, mut b) = (0u32, 0u32);
            let (mut i, mut j) = (0usize, 0usize);
            for _ in 0..78 {
                s[i] = s[i].wrapping_add(a).wrapping_add(b).rotate_left(3);
                a = s[i];
                let shift = (a.wrapping_add(b)) & 31;
                l[j] = l[j].wrapping_add(a).wrapping_add(b).rotate_left(shift);
                b = l[j];
                i = (i + 1) % 26;
                j = (j + 1) % 4;
            }
            s
        }
        let p = rc5();
        let key = h("915f4619be41b2516355a50110a9ce91");
        let k16: &[u8; 16] = key.as_slice().try_into().unwrap();
        let s = subkeys(k16);
        let rks = expand_key_count(&p, &key, 14);
        assert_eq!(rks.len(), 14, "rk0 dummy + 13 pairs");
        assert!(
            rks[0].iter().all(|&w| w == 0),
            "round key 0 is the zero dummy"
        );
        for j in 0..13usize {
            // The window holds (s[2j], s[2j+1]) as one 64-bit bit-vector,
            // LSB-first within each 32-bit half (the Codec::little(32)
            // convention).
            let want = vec![(s[2 * j] as u64) | ((s[2 * j + 1] as u64) << 32)];
            assert_eq!(rks[1 + j], want, "round key {} (pair {j})", 1 + j);
        }
    }

    /// Structure and registry integration: the registered name resolves,
    /// the metadata matches, and the registry default key encrypts
    /// exactly like the reference implementation.
    #[test]
    fn rc5_registry_entry_works() {
        use crate::cryptanalysis::cipher_registry::{primitive_by_name, RegisteredCipher};
        use crate::cryptanalysis::sym_ir::Kind;
        let p = rc5();
        assert_eq!(p.name, "RC5-32/12/16");
        assert_eq!(p.block_bytes(), 8);
        assert_eq!(p.key_bytes(), 16);
        assert_eq!(p.num_rounds(), 12);
        assert_eq!(p.kind, Kind::Feistel);
        assert_eq!(p.sboxes.len(), 0, "RC5 is pure ARX");

        let (rp, key) = primitive_by_name("rc5").expect("rc5 registered");
        assert_eq!(rp.name, "RC5-32/12/16");
        let rc = RegisteredCipher::from_name("rc5").expect("from_name");
        let pt = h("21a5dbee154b8f6d");
        let k16: &[u8; 16] = key.as_slice().try_into().unwrap();
        let mut block = [0u8; 8];
        block.copy_from_slice(&pt);
        Rc5::new(k16).encrypt_block(&mut block);
        assert_eq!(
            rc.encrypt(&pt),
            block,
            "registry default key matches reference"
        );
    }
}
