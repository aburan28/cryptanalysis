//! **RC6-32/20/16** (Rivest, Robshaw, Sidney, Yin 1998 — the AES
//! finalist; 128-bit block, 128-bit key, 20 rounds) as a [`Primitive`],
//! matching `symmetric::rc6::Rc6` exactly.
//!
//! The four-register generalization of the RC5 structure
//! ([`super::rc5`]) and the first user of [`ArxOp::Mul`]: the
//! quadratic `f(x) = x·(2x+1) mod 2^32` is `Mul(x, AddConst(Add(x, x),
//! 1))` — ×2 is truncating addition `Add(x, x)` (a rotation would fold
//! the top bit into bit 0, which is *not* ×2 mod `2^w`), the +1 the
//! existing `AddConst`, the state×state multiply the new op. The
//! signature data-dependent rotations `<<< (u & 31)` /
//! `<<< (t & 31)` are [`ArxOp::RotlReg`] (the amount register reduces
//! mod `w` = the low 5 bits); the fixed `<<< 5` (= `lg w`) is
//! [`ArxOp::Rotl`]. `word_bits = 32`, `Codec::little(32)` — the
//! 128-bit key loads as the four LE schedule words `l[0..4]` for free
//! (the RC5 pattern), `Kind::Feistel` (the reference's "Type-3
//! Feistel" four-register family).
//!
//! **Cipher** (state 224 bits: `A,B,C,D` at 0..128, scratch `T, T2,
//! T3` at 128..224). The whitening (`B ⊞= S[0]`, `D ⊞= S[1]`) folds
//! into round 1; each round `i` (`1..=20`, subkey pair `(S[2i],
//! S[2i+1])` from round key `i+1`) computes
//!
//! ```text
//! t = ROL(B·(2B+1), 5)     u = ROL(D·(2D+1), 5)
//! A = ROL(A ⊕ t, u) ⊞ S[2i]     C = ROL(C ⊕ u, t) ⊞ S[2i+1]
//! (A, B, C, D) ← (B, C, D, A)
//! ```
//!
//! — the rotation reads the updated `A`/`C` and the old `B`/`C`/`D`,
//! and the final `(A,B,C,D)` rotation consumes the new `A` through
//! `T3`. RC6's `t = 2r+4` subkeys add the final whitening RC5 lacks
//! (`A ⊞= S[42]`, `C ⊞= S[43]`, round key 22) as a separate round
//! entry: 21 rounds total.
//!
//! **Key schedule** ([`KeySchedule::Nonlinear`], 1728-bit register:
//! `l` at 0-3 — the loaded key; `S[0..44]` at 4-47; `a`, `b`, the
//! shift temp and the `31` mask register at 48-51; the 64-bit window
//! at 52-53). Re-phased like RC5 into **22 steps**: step 0 is one
//! mega-step (the s-init `S[0] = P32`, `S[i] = S[i-1] + Q32` via
//! `Copy` + `AddConst`; the `31` mask register; the 132 =
//! 3·max(44, 4) mixing iterations — each a 10-op layer with
//! [`ArxOp::RotlReg`] for the data-dependent `l` rotation, the cyclic
//! `i = u mod 44` / `j = u mod 4` indices compile-time constants —
//! ending with the pair-0 window copy), steps 1-21 are the pair-`j`
//! copies. The loaded register's window is zero, so **rk0 is the zero
//! dummy** and `rk_{j+1}` = the pair `j`: the whitening references
//! round key 1, round `i` round key `i+1`, the final round key 22.
//!
//! **Parameterization.** The reference accepts 16/24/32-byte keys;
//! this is the canonical RC6-32/20/16 registration (128-bit key), as
//! RC5 is registered at 16 bytes. Decryption is out of scope, as for
//! every Primitive in this module.

use super::round;
use crate::cryptanalysis::sym_ir::{
    ArxOp, Codec, FeedForward, KeySchedule, Kind, Layer, Primitive,
};
use crate::symmetric::rc6::{P32, Q32};

/// Key-schedule register indices (word_bits = 32).
mod k {
    pub const L: usize = 0; // l[0..4] at regs 0..4 (bits 0..128)
    pub const S: usize = 4; // S[i] at reg 4+i (bits 128..1536)
    pub const A: usize = 48; // bits 1536..1568
    pub const B: usize = 49; // bits 1568..1600
    pub const SH: usize = 50; // shift temp, bits 1600..1632
    pub const MASK: usize = 51; // the 31 mask register, bits 1632..1664
    pub const WIN: usize = 52; // window regs 52, 53 (bits 1664..1728)
    pub const STATE_BITS: usize = 54 * 32;
    /// The subkey count: `t = 2·r + 4 = 44`.
    pub const T_WORDS: usize = 44;
}

/// Cipher register indices (word_bits = 32).
mod c {
    pub const A: usize = 0;
    pub const B: usize = 1;
    pub const C: usize = 2;
    pub const D: usize = 3;
    pub const T: usize = 4; // t, and the (A,B,C,D) rotation temp
    pub const T2: usize = 5; // u, and the 2x+1 scratch
    pub const T3: usize = 6; // the new A for the rotation
}

/// One Arx layer with the given ops (word_bits = 32).
fn arx32(ops: Vec<ArxOp>) -> Layer {
    Layer::Arx { word_bits: 32, ops }
}

/// RC6-32/20/16 (128-bit block, 128-bit key, 20 rounds) as a
/// [`Primitive`].
pub fn rc6() -> Primitive {
    // ── key schedule ────────────────────────────────────────────────
    let mut steps: Vec<Vec<Layer>> = Vec::with_capacity(22);
    // Step 0: the mega-step — s-init, mask register, 132 mixing
    // iterations, pair-0 copy.
    let mut step0: Vec<Layer> = Vec::with_capacity(135);
    let mut init: Vec<ArxOp> = vec![ArxOp::AddConst {
        dst: k::S,
        value: P32 as u64,
    }];
    for i in 1..k::T_WORDS {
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
    // The 132 mixing iterations: iteration u uses i = u % 44, j = u % 4.
    for u in 0..132usize {
        let i = u % k::T_WORDS;
        let j = u % 4; // c = 4 (the 16-byte key)
        let si = k::S + i;
        let lj = k::L + j;
        step0.push(arx32(vec![
            // S[i] = rotl3(S[i] + a + b)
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
    // Steps 1..21: the pair-j copies (rk_{j+1} = pair j).
    for j in 1..22usize {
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
    let mut rounds = Vec::with_capacity(21);
    for i in 1..=20usize {
        // Round i consumes the pair (S[2i], S[2i+1]) = round key i + 1;
        // the whitening (folded into round 1) consumes pair 0 = round
        // key 1.
        let rk = i + 1;
        let mut ops: Vec<ArxOp> = Vec::with_capacity(21);
        if i == 1 {
            // The whitening: B ⊞= S[0], D ⊞= S[1].
            ops.push(ArxOp::AddKey {
                dst: c::B,
                round_key: 1,
                word: 0,
            });
            ops.push(ArxOp::AddKey {
                dst: c::D,
                round_key: 1,
                word: 1,
            });
        }
        ops.extend(vec![
            // t = ROL(B·(2B+1), 5)  — ×2 is truncating (Add(B,B)), not a
            // rotation: Rotl would fold the top bit into bit 0.
            ArxOp::Add {
                dst: c::T2,
                a: c::B,
                b: c::B,
            },
            ArxOp::AddConst {
                dst: c::T2,
                value: 1,
            },
            ArxOp::Mul {
                dst: c::T,
                a: c::B,
                b: c::T2,
            },
            ArxOp::Rotl {
                dst: c::T,
                src: c::T,
                k: 5,
            },
            // u = ROL(D·(2D+1), 5)
            ArxOp::Add {
                dst: c::T2,
                a: c::D,
                b: c::D,
            },
            ArxOp::AddConst {
                dst: c::T2,
                value: 1,
            },
            ArxOp::Mul {
                dst: c::T2,
                a: c::D,
                b: c::T2,
            },
            ArxOp::Rotl {
                dst: c::T2,
                src: c::T2,
                k: 5,
            },
            // A = ROL(A ⊕ t, u) ⊞ S[2i]   (t stays in T for the C side)
            ArxOp::Xor {
                dst: c::A,
                a: c::A,
                b: c::T,
            },
            ArxOp::RotlReg {
                dst: c::A,
                src: c::A,
                amt: c::T2,
            },
            ArxOp::AddKey {
                dst: c::A,
                round_key: rk,
                word: 0,
            },
            // C = ROL(C ⊕ u, t) ⊞ S[2i+1]
            ArxOp::Xor {
                dst: c::C,
                a: c::C,
                b: c::T2,
            },
            ArxOp::RotlReg {
                dst: c::C,
                src: c::C,
                amt: c::T,
            },
            ArxOp::AddKey {
                dst: c::C,
                round_key: rk,
                word: 1,
            },
            // (A, B, C, D) ← (B, C, D, A) — the new A through T3.
            ArxOp::Copy {
                dst: c::T3,
                src: c::A,
            },
            ArxOp::Copy {
                dst: c::A,
                src: c::B,
            },
            ArxOp::Copy {
                dst: c::B,
                src: c::C,
            },
            ArxOp::Copy {
                dst: c::C,
                src: c::D,
            },
            ArxOp::Copy {
                dst: c::D,
                src: c::T3,
            },
        ]);
        rounds.push(round(vec![arx32(ops)]));
    }
    // The final whitening: A ⊞= S[42], C ⊞= S[43] (pair 21 = rk22).
    rounds.push(round(vec![arx32(vec![
        ArxOp::AddKey {
            dst: c::A,
            round_key: 22,
            word: 0,
        },
        ArxOp::AddKey {
            dst: c::C,
            round_key: 22,
            word: 1,
        },
    ])]));

    Primitive {
        name: "RC6-32/20/16".into(),
        block_bits: 128,
        key_bits: 128,
        scratch_bits: 224 - 128,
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
    use crate::symmetric::rc6::Rc6;

    /// The two 128-bit Appendix B vectors documented in
    /// `symmetric/rc6.rs` (zero key, and the structured key/plaintext).
    #[test]
    fn rc6_known_vectors() {
        let p = rc6();
        p.validate().expect("primitive validates");
        // Vector 1: zero key, zero plaintext.
        assert_eq!(
            eval(&p, &h(&"0".repeat(32)), &h(&"0".repeat(32))),
            h("8fc3a53656b1f778c129df4e9848a41e"),
            "Appendix B vector 1"
        );
        // Vector 2: structured key and plaintext.
        assert_eq!(
            eval(
                &p,
                &h("0123456789abcdef0112233445566778"),
                &h("02132435465768798a9bacbdcedfe0f1")
            ),
            h("524e192f4715c6231f51f6367ea43f18"),
            "Appendix B vector 2"
        );
    }

    /// The subkey KAT: the 22 expanded round keys must equal the
    /// reference's expanded `S` pairs (rk0 dummy, `rk_{j+1}` = the
    /// pair `(S[2j], S[2j+1])`).
    #[test]
    fn rc6_subkeys_match_reference_schedule() {
        let p = rc6();
        let key = h("0123456789abcdef0112233445566778");
        let k16: &[u8; 16] = key[0..16].try_into().unwrap();
        let rc = Rc6::new(k16).unwrap();
        let rks = expand_key_count(&p, &key, 23);
        assert_eq!(rks.len(), 23, "rk0 dummy + 22 pairs");
        assert!(
            rks[0].iter().all(|&w| w == 0),
            "round key 0 is the zero dummy"
        );
        for j in 0..22usize {
            // 64 bits = one u64 word: S[2j] in the low half, S[2j+1]
            // in the high half (the window's little-endian bit order).
            let mut want = [0u64; 1];
            want[0] = rc.s[2 * j] as u64;
            want[0] |= (rc.s[2 * j + 1] as u64) << 32;
            assert_eq!(rks[j + 1], want, "round key pair {j}");
        }
    }

    /// Fidelity gate: `RANDOM_PAIRS` seeded random (16-byte key,
    /// block) pairs against the reference implementation.
    #[test]
    fn rc6_matches_reference_on_random_pairs() {
        let p = rc6();
        let mut r = rng(0x0c6e);
        for i in 0..RANDOM_PAIRS {
            let key = rand_vec(&mut r, 16);
            let pt = rand_vec(&mut r, 16);
            let k16: &[u8; 16] = key[0..16].try_into().unwrap();
            let mut block = [0u8; 16];
            block.copy_from_slice(&pt);
            Rc6::new(k16).unwrap().encrypt_block(&mut block);
            let got = eval(&p, &key, &pt);
            assert_eq!(got, block, "reference mismatch on pair {i}");
        }
    }

    /// Deterministic spot checks beyond the random loop (fixed keys).
    #[test]
    fn rc6_matches_reference_on_fixed_keys() {
        let p = rc6();
        for key_hex in [
            "0".repeat(32),
            "f".repeat(32),
            "0123456789abcdef0112233445566778".to_string(),
        ] {
            let key = h(&key_hex);
            for pt_hex in ["0".repeat(32), "f".repeat(32)] {
                let pt = h(&pt_hex);
                let k16: &[u8; 16] = key[0..16].try_into().unwrap();
                let mut block = [0u8; 16];
                block.copy_from_slice(&pt);
                Rc6::new(k16).unwrap().encrypt_block(&mut block);
                assert_eq!(eval(&p, &key, &pt), block, "pt {pt_hex}");
            }
        }
    }

    /// Structure and registry integration: the registered name resolves,
    /// the metadata matches, and the registry default key encrypts
    /// exactly like the reference implementation.
    #[test]
    fn rc6_registry_entry_works() {
        use crate::cryptanalysis::cipher_registry::{primitive_by_name, RegisteredCipher};
        use crate::cryptanalysis::sym_ir::Kind;
        let p = rc6();
        assert_eq!(p.name, "RC6-32/20/16");
        assert_eq!(p.block_bytes(), 16);
        assert_eq!(p.key_bytes(), 16);
        assert_eq!(p.num_rounds(), 21, "20 rounds + the final whitening");
        assert_eq!(p.kind, Kind::Feistel);
        assert!(p.sboxes.is_empty(), "pure ARX + one Mul");

        let (rp, key) = primitive_by_name("rc6").expect("rc6 registered");
        assert_eq!(rp.name, "RC6-32/20/16");
        let rc = RegisteredCipher::from_name("rc6").expect("from_name");
        let pt = h("00112233445566778899aabbccddeeff");
        let k16: &[u8; 16] = key[0..16].try_into().unwrap();
        let mut block = [0u8; 16];
        block.copy_from_slice(&pt);
        Rc6::new(k16).unwrap().encrypt_block(&mut block);
        assert_eq!(
            rc.encrypt(&pt),
            block,
            "registry default key matches reference"
        );
    }
}
