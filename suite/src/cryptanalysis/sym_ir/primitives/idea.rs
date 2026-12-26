//! **IDEA — International Data Encryption Algorithm** (Lai & Massey
//! 1991) as a [`Primitive`], matching `symmetric::idea::Idea` exactly
//! (64-bit block, 128-bit key, 8 full rounds + the output
//! transformation).
//!
//! The first user of [`ArxOp::MulMod65537`]: IDEA's mixed-group round
//! combines ⊕ ([`ArxOp::Xor`]), ⊞ ([`ArxOp::Add`] at `word_bits = 16`)
//! and ⊙ ([`ArxOp::MulMod65537`], multiply mod the prime 2^16 + 1 with
//! the `0 ↔ 2^16` convention). `word_bits = 16`, `Codec::big(16)` for
//! block and key — the state holds the reference's big-endian 16-bit
//! words. `Kind::Arx`: the mixed-group ARX family with the ⊙ extension
//! (the technique lanes refuse `MulMod65537` — the designed behaviour,
//! see the extension's docs).
//!
//! **Rounds.** Each full round on `(x1, x2, x3, x4)` (subkeys
//! `k0..k5` from the round-key window):
//!
//! ```text
//!   x1 ⊙= k0   x2 ⊞= k1   x3 ⊞= k2   x4 ⊙= k3
//!   t = k4 ⊙ (x1 ⊕ x3)      u = k5 ⊙ (t ⊞ (x2 ⊕ x4))
//!   v = t ⊞ u
//!   (x1, x2, x3, x4) ← (x1 ⊕ u,  x3 ⊕ u,  x2 ⊕ v,  x4 ⊕ v)
//! ```
//!
//! — the last line carries the per-round implicit x2/x3 swap (the
//! reference writes `new_x2 = x3 ⊕ u`, `new_x3 = x2 ⊕ v`). The output
//! transformation undoes that swap and applies `⊙/⊞/⊞/⊙` with the
//! four remaining subkeys. 9 round entries (8 + the output round).
//!
//! **Key words as multiplication operands.** ⊙ needs its subkey in a
//! state register, and the only route from a round-key word to a
//! register is [`ArxOp::AddKey`] (read-modify-write). The idiom: zero
//! a scratch register with `Xor { dst: A, a: A, b: A }` (a full write,
//! result always 0 regardless of the old value), then `AddKey` loads
//! the word (`0 + k_w = k_w`). Two scratch registers (A, B) are
//! re-zeroed before each of the four multiplicative loads per round.
//!
//! **Key schedule** ([`KeySchedule::Linear`], selection matrix).  IDEA's
//! schedule is pure bit-selection: subkey `q` (`q < 52`) is the 16-bit
//! window `[16w, 16w+16)` of the `u128` rotated left by `25·s` bits,
//! `s = q/8`, `w = q%8` — every round-key bit is exactly one master-key
//! bit, so the whole schedule is a GF(2)-linear selection matrix (DES's
//! PC1/PC2 tables are the same shape).  960 rows = 10 round keys × 96
//! bits; round key 0 is the zero dummy, round key `j+1` holds subkeys
//! `6j..6j+5`, and round key 9 pads with two zero words (the output
//! transformation uses words 0-3 only).  The state-bit ↔ `u128`-bit
//! byte-reversal ([`f`]/[`f_inv`]) maps each subkey bit to its
//! encoded-key column.  10 round keys.
//!
//! Decryption is out of scope, as for every Primitive in this module.

use super::round;
use crate::cryptanalysis::sym_ir::{
    ArxOp, Codec, FeedForward, Gf2Matrix, KeySchedule, Kind, Layer, Primitive,
};

/// Cipher register indices (word_bits = 16).
mod c {
    /// The block words x1..x4 (registers 0-3).
    pub const X1: usize = 0;
    pub const X2: usize = 1;
    pub const X3: usize = 2;
    pub const X4: usize = 3;
    /// Scratch: multiplicative key-word load (re-zeroed per load).
    pub const A: usize = 4;
    /// Scratch: second multiplicative key-word load.
    pub const B: usize = 5;
    /// Scratch: `t`, later `v`.
    pub const T: usize = 6;
    /// Scratch: `u`.
    pub const S: usize = 7;
    /// Scratch: the old x3 for the round's implicit swap.
    pub const X3OLD: usize = 8;
    /// The full cipher state width.
    pub const STATE_BITS: usize = 9 * 16;
}

/// The state-bit ↔ `u128`-bit correspondence.  The key codec stores the
/// key as big-endian 16-bit words (word `i` at encoded-key bits
/// `16i..16i+16`), while the reference assembles `k = Σ w_i · 2^(112-16i)`
/// (word `i` at `k` bits `112-16i..127-16i`), so encoded-key bit
/// `q = 16i + b` is `k` bit `112 - 16i + b` — a byte-reversing bijection
/// on 0..128.
fn f(q: usize) -> usize {
    112 - 16 * (q / 16) + (q % 16)
}

/// The inverse of [`f`] on 0..128.
fn f_inv(r: usize) -> usize {
    let i = (127 - r) / 16;
    16 * i + (r - 112 + 16 * i)
}

/// IDEA (64-bit block, 128-bit key, 8.5 rounds) as a [`Primitive`].
pub fn idea() -> Primitive {
    // ── key schedule ────────────────────────────────────────────────
    // Pure bit-selection: subkey q (q < 52) is the 16-bit window
    // [16w, 16w+16) of the u128 rotated left by 25·s bits, s = q/8,
    // w = q%8 — every round-key bit is exactly one master-key bit.
    // Build the selection matrix directly: 960 rows = 10 round keys ×
    // 96 bits.  Round key 0 is the zero dummy; round key j+1 (j = 0..8)
    // holds subkeys 6j..6j+5; round key 9's words 4-5 stay zero (the
    // output transformation uses words 0-3 only).
    let mut rows: Vec<Vec<bool>> = Vec::with_capacity(960);
    for _ in 0..96 {
        rows.push(vec![false; 128]); // rk0: zero dummy
    }
    for j in 0..9usize {
        for i in 0..6usize {
            let q = 6 * j + i;
            for t in 0..16usize {
                let mut row = vec![false; 128];
                if q < 52 {
                    let (s, w) = (q / 8, q % 8);
                    // Subkey q bit t = u128 bit (f(16w + t) - 25s) mod
                    // 128 of the key (−25 ≡ 103 mod 128); the
                    // encoded-key column is f_inv of that.
                    let kbit = (f(16 * w + t) + 103 * s) % 128;
                    row[f_inv(kbit)] = true;
                }
                rows.push(row);
            }
        }
    }
    let matrix = Gf2Matrix::from_bool_rows(&rows);

    // ── cipher rounds ───────────────────────────────────────────────
    let mut rounds: Vec<_> = Vec::with_capacity(9);
    for r in 0..8usize {
        let rk = r + 1; // round key r+1 = subkeys 6r..6r+5
        let ops = vec![
            // x1 ⊙= k0 (A zeroed, then loaded).
            ArxOp::Xor {
                dst: c::A,
                a: c::A,
                b: c::A,
            },
            ArxOp::AddKey {
                dst: c::A,
                round_key: rk,
                word: 0,
            },
            ArxOp::MulMod65537 {
                dst: c::X1,
                a: c::X1,
                b: c::A,
            },
            // x2 ⊞= k1, x3 ⊞= k2.
            ArxOp::AddKey {
                dst: c::X2,
                round_key: rk,
                word: 1,
            },
            ArxOp::AddKey {
                dst: c::X3,
                round_key: rk,
                word: 2,
            },
            // x4 ⊙= k3.
            ArxOp::Xor {
                dst: c::B,
                a: c::B,
                b: c::B,
            },
            ArxOp::AddKey {
                dst: c::B,
                round_key: rk,
                word: 3,
            },
            ArxOp::MulMod65537 {
                dst: c::X4,
                a: c::X4,
                b: c::B,
            },
            // t = k4 ⊙ (x1 ⊕ x3).
            ArxOp::Xor {
                dst: c::T,
                a: c::X1,
                b: c::X3,
            },
            ArxOp::Xor {
                dst: c::A,
                a: c::A,
                b: c::A,
            },
            ArxOp::AddKey {
                dst: c::A,
                round_key: rk,
                word: 4,
            },
            ArxOp::MulMod65537 {
                dst: c::T,
                a: c::T,
                b: c::A,
            },
            // u = k5 ⊙ (t ⊞ (x2 ⊕ x4)).
            ArxOp::Xor {
                dst: c::S,
                a: c::X2,
                b: c::X4,
            },
            ArxOp::Add {
                dst: c::S,
                a: c::S,
                b: c::T,
            },
            ArxOp::Xor {
                dst: c::B,
                a: c::B,
                b: c::B,
            },
            ArxOp::AddKey {
                dst: c::B,
                round_key: rk,
                word: 5,
            },
            ArxOp::MulMod65537 {
                dst: c::S,
                a: c::S,
                b: c::B,
            },
            // v = t ⊞ u.
            ArxOp::Add {
                dst: c::T,
                a: c::T,
                b: c::S,
            },
            // x1 ⊕= u; the implicit x2/x3 swap (consume old x3 first).
            ArxOp::Xor {
                dst: c::X1,
                a: c::X1,
                b: c::S,
            },
            ArxOp::Copy {
                dst: c::X3OLD,
                src: c::X3,
            },
            ArxOp::Xor {
                dst: c::X3,
                a: c::X2,
                b: c::T,
            },
            ArxOp::Xor {
                dst: c::X2,
                a: c::X3OLD,
                b: c::S,
            },
            // x4 ⊕= v.
            ArxOp::Xor {
                dst: c::X4,
                a: c::X4,
                b: c::T,
            },
        ];
        rounds.push(round(vec![Layer::Arx { word_bits: 16, ops }]));
    }
    // The output transformation: undo the last round's implicit swap,
    // then ⊙/⊞/⊞/⊙ with subkeys 48-51 (round-key words 0-3).
    let ops = vec![
        ArxOp::Copy {
            dst: c::S,
            src: c::X2,
        },
        ArxOp::Copy {
            dst: c::X2,
            src: c::X3,
        },
        ArxOp::Copy {
            dst: c::X3,
            src: c::S,
        },
        ArxOp::Xor {
            dst: c::A,
            a: c::A,
            b: c::A,
        },
        ArxOp::AddKey {
            dst: c::A,
            round_key: 9,
            word: 0,
        },
        ArxOp::MulMod65537 {
            dst: c::X1,
            a: c::X1,
            b: c::A,
        },
        ArxOp::AddKey {
            dst: c::X2,
            round_key: 9,
            word: 1,
        },
        ArxOp::AddKey {
            dst: c::X3,
            round_key: 9,
            word: 2,
        },
        ArxOp::Xor {
            dst: c::B,
            a: c::B,
            b: c::B,
        },
        ArxOp::AddKey {
            dst: c::B,
            round_key: 9,
            word: 3,
        },
        ArxOp::MulMod65537 {
            dst: c::X4,
            a: c::X4,
            b: c::B,
        },
    ];
    rounds.push(round(vec![Layer::Arx { word_bits: 16, ops }]));

    Primitive {
        name: "IDEA".into(),
        block_bits: 64,
        key_bits: 128,
        scratch_bits: c::STATE_BITS - 64,
        block_codec: Codec::big(16),
        key_codec: Codec::big(16),
        sboxes: vec![],
        rounds,
        key_schedule: KeySchedule::Linear {
            matrix,
            round_key_bits: 96,
        },
        feed_forward: FeedForward::None,
        kind: Kind::Arx,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::sym_ir::primitives::testutil::{h, rand_vec, rng, RANDOM_PAIRS};
    use crate::cryptanalysis::sym_ir::{eval, expand_key_count};
    use crate::symmetric::idea::{expand_encryption_key, Idea};

    /// The canonical IDEA vector (PGP / Lai-Massey paper), as pinned in
    /// `symmetric/idea.rs`.
    #[test]
    fn idea_known_vector() {
        let p = idea();
        p.validate().expect("primitive validates");
        let key = h("00010002000300040005000600070008");
        let pt = h("0000000100020003");
        assert_eq!(
            eval(&p, &key, &pt),
            h("11fbed2b01986de5"),
            "canonical IDEA vector"
        );
    }

    /// The subkey KAT: the 10 expanded round keys must equal the
    /// reference's 52 subkeys regrouped six per round key (round key
    /// `j+1` = subkeys `6j..6j+5`; the last round key pads with two
    /// zero words).
    #[test]
    fn idea_subkeys_match_reference_schedule() {
        let p = idea();
        let key = h("0123456789abcdeffedcba9876543210");
        let k16: &[u8; 16] = key[0..16].try_into().unwrap();
        let sk = expand_encryption_key(k16);
        let rks = expand_key_count(&p, &key, 10);
        assert_eq!(rks.len(), 10, "rk0 dummy + 9 round keys");
        assert!(
            rks[0].iter().all(|&w| w == 0),
            "round key 0 is the zero-window dummy"
        );
        for j in 0..9usize {
            let mut want = [0u64; 2]; // 96 bits = 2 u64 words
            for i in 0..6 {
                let q = 6 * j + i;
                let v = if q < 52 { sk[q] as u64 } else { 0 };
                want[i / 4] |= v << (16 * (i % 4));
            }
            assert_eq!(rks[j + 1], want, "round key {}", j + 1);
        }
    }

    /// Fidelity gate: `RANDOM_PAIRS` seeded random (16-byte key,
    /// 8-byte block) pairs against the reference implementation.
    #[test]
    fn idea_matches_reference_on_random_pairs() {
        let p = idea();
        let mut r = rng(0x4d3a);
        for i in 0..RANDOM_PAIRS {
            let key = rand_vec(&mut r, 16);
            let pt = rand_vec(&mut r, 8);
            let k16: &[u8; 16] = key[0..16].try_into().unwrap();
            let mut block = [0u8; 8];
            block.copy_from_slice(&pt);
            Idea::new(k16).encrypt_block(&mut block);
            let got = eval(&p, &key, &pt);
            assert_eq!(got, block, "reference mismatch on pair {i}");
        }
    }

    /// Deterministic spot checks beyond the random loop (fixed keys).
    #[test]
    fn idea_matches_reference_on_fixed_keys() {
        let p = idea();
        for key_hex in [
            "0".repeat(32),
            "f".repeat(32),
            "00010002000300040005000600070008".to_string(),
        ] {
            let key = h(&key_hex);
            for pt_hex in [
                "0".repeat(16),
                "f".repeat(16),
                "0000000100020003".to_string(),
            ] {
                let pt = h(&pt_hex);
                let k16: &[u8; 16] = key[0..16].try_into().unwrap();
                let mut block = [0u8; 8];
                block.copy_from_slice(&pt);
                Idea::new(k16).encrypt_block(&mut block);
                assert_eq!(eval(&p, &key, &pt), block, "pt {pt_hex}");
            }
        }
    }

    /// Structure and registry integration: the registered name resolves,
    /// the metadata matches, and the registry default key encrypts
    /// exactly like the reference implementation.
    #[test]
    fn idea_registry_entry_works() {
        use crate::cryptanalysis::cipher_registry::{primitive_by_name, RegisteredCipher};
        use crate::cryptanalysis::sym_ir::Kind;
        let p = idea();
        assert_eq!(p.name, "IDEA");
        assert_eq!(p.block_bytes(), 8);
        assert_eq!(p.key_bytes(), 16);
        assert_eq!(p.num_rounds(), 9, "8 full rounds + the output round");
        assert_eq!(p.kind, Kind::Arx);
        assert!(p.sboxes.is_empty(), "no S-boxes");

        let (rp, key) = primitive_by_name("idea").expect("idea registered");
        assert_eq!(rp.name, "IDEA");
        let rc = RegisteredCipher::from_name("idea").expect("from_name");
        let pt = h("0011223344556677");
        let k16: &[u8; 16] = key[0..16].try_into().unwrap();
        let mut block = [0u8; 8];
        block.copy_from_slice(&pt);
        Idea::new(k16).encrypt_block(&mut block);
        assert_eq!(
            rc.encrypt(&pt),
            block,
            "registry default key matches reference"
        );
    }
}
