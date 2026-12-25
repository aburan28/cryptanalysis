//! **Lucifer** (Sorkin, *Cryptologia* 8(1):22–42, 1984 — IBM's
//! pre-DES cipher, Feistel's ancestor) as a [`Primitive`], matching
//! `symmetric::lucifer::Lucifer` exactly (128-bit block, 128-bit key,
//! 16 rounds).
//!
//! Lucifer is a Feistel cipher whose S-box layer is **key-dependent** —
//! but not the Blowfish kind of key-dependent. Each source byte goes
//! through
//!
//! ```text
//!     v = (1 − icb) · ( S0[lo] | (S1[hi] << 4) )
//!       + icb       · ( S0[hi] | (S1[lo] << 4) )
//! ```
//!
//! — a mux of **two fixed 8→8 functions** selected by one key bit (the
//! ICB, an interchangeable-control bit from the rotating key window).
//! A mux of two fixed functions is a single lookup with the selector as
//! an extra input bit: the Primitive uses one **9→8 [`Layer::SboxLookup`]**
//! (512 entries, `table[src + 256·icb] = F_icb(src)`) per source byte,
//! with the source byte's 8 bits and the ICB bit copied into 9
//! contiguous state bits by one Arx-copy layer per round (a true
//! `Copy` — the source bits survive; a `Permute` gather would not be a
//! bijection, which `validate()` rejects).
//!
//! **Key handling.** The reference uses the 128-bit key directly as a
//! rotating bit window (the `tcbcontrol` pointer advances 7 per round —
//! "rotate 56 bits left" of the 128-bit register; gcd(56, 128) = 8, so
//! the window cycles). The Primitive loads the key into state scratch
//! once — 128 [`ArxOp::XorKey`] ops against [`KeySchedule::Independent`]
//! `{ 1, 128 }` (the Skipjack key-as-cryptovariable pattern) — and the
//! rotating window becomes **static per-round bit offsets** in the
//! generated layers: the ICB for (round `r`, byte `b`) is key bit
//! `8·(7r mod 16) + b`; the diffusion key bit for (round `r`, byte
//! `b`, bit `t`) is key bit `8·((7r + b) mod 16) + PR[t]`.
//!
//! **The half-swap needs no layer.** The reference's conceptual
//! `swap(h_0, h_1)` only flips which half is source/destination — the
//! bits stay put. The generated offsets alternate: round `r` reads the
//! source half `(r+1) mod 2` and writes the destination half `r mod 2`.
//! Only the final output swap (which moves actual bits) is a
//! [`Layer::Permute`].
//!
//! **Diffusion.** For each (byte `b`, bit `t`): the destination bit
//! `dest·64 + 8·((O[t] + b) & 7) + t` XORs the S-box output bit
//! `tr[PR[t]]` and the key bit — 128 [`ArxOp::Xor`] ops per round in
//! one Arx layer. The target map is a bijection on the 64 destination
//! bits (each written exactly once per round), so the ops never
//! conflict.
//!
//! **Encoding.** `word_bits = 1` (the MISTY1 precedent): the state is
//! the 128 message bits (LSB-first within each byte, matching the
//! reference's `bytes_to_bits` — [`Codec::little`]`(32)`), the 128 key
//! bits, 8 gather slots of 9 bits, and 8 S-box-output slots of 8 bits
//! (392 bits total). `Kind::Feistel`; 50 round entries (key load +
//! 16 rounds × 3 + the final swap).
//!
//! **Security note** (from the reference): Lucifer is a historical
//! artefact — Ben-Aroya & Biham (1996) recovered the full 128-bit key
//! with 2^36 chosen-plaintext queries via differential cryptanalysis.
//! The Primitive is the cryptanalysis-facing description. Decryption
//! is out of scope, as for every Primitive in this module.

use super::round;
use crate::cryptanalysis::sbox::Sbox;
use crate::cryptanalysis::sym_ir::{
    ArxOp, Codec, FeedForward, KeySchedule, Kind, Layer, Primitive, SboxId,
};
use crate::symmetric::lucifer::{O, PR, S0, S1};

/// State layout (word_bits = 1): the 128 message bits, the 128 key
/// bits, 8 gather slots of 9 bits, 8 S-box-output slots of 8 bits.
mod s {
    /// The key bits `k[0..128]` (loaded in round 0; the message bits
    /// occupy bits 0..128).
    pub const K: usize = 128;
    /// The gather slots: slot `b` at `GATHER + 9b` (8 src bits + ICB).
    pub const GATHER: usize = 256;
    /// The S-box output slots: slot `b` at `V + 8b` (the `v`/`tr` bits).
    pub const V: usize = 328;
    /// The full state width.
    pub const STATE_BITS: usize = 392;
}

/// The combined 512-entry table: `table[src + 256·icb] = F_icb(src)`
/// with `lo = (src >> 4) & 0xF`, `hi = src & 0xF` (the reference's
/// nibble extraction).
fn combined_table() -> Vec<u32> {
    (0..512u32)
        .map(|x| {
            let src = (x & 0xFF) as usize;
            let icb = (x >> 8) & 1;
            let lo = (src >> 4) & 0xF;
            let hi = src & 0xF;
            let v = if icb == 0 {
                S0[lo] | (S1[hi] << 4)
            } else {
                S0[hi] | (S1[lo] << 4)
            };
            v as u32
        })
        .collect()
}

/// Lucifer (128-bit block, 128-bit key, 16 rounds) as a [`Primitive`].
pub fn lucifer() -> Primitive {
    let mut rounds: Vec<_> = Vec::with_capacity(50);
    // Round 0: load the 128 key bits into scratch (each starts at zero,
    // so XorKey copies the key bit in).
    let ops: Vec<ArxOp> = (0..128usize)
        .map(|j| ArxOp::XorKey {
            dst: s::K + j,
            round_key: 0,
            word: j,
        })
        .collect();
    rounds.push(round(vec![Layer::Arx { word_bits: 1, ops }]));

    // The 16 cipher rounds.
    for r in 0..16usize {
        let source_half = (r + 1) % 2;
        let dest_half = r % 2;
        // The ICB window index at the round start: 7 advances per round.
        let tcbindex = (7 * r) % 16;
        // The gather: slot b's 8 source bits + its ICB key bit, copied
        // into 9 contiguous state bits (Arx Copy — a true copy, the
        // source bits survive; a Permute gather would not be a
        // bijection, which validate() rejects).
        let mut ops: Vec<ArxOp> = Vec::with_capacity(72);
        for b in 0..8usize {
            for i in 0..8usize {
                ops.push(ArxOp::Copy {
                    dst: s::GATHER + 9 * b + i,
                    src: source_half * 64 + 8 * b + i,
                });
            }
            ops.push(ArxOp::Copy {
                dst: s::GATHER + 9 * b + 8,
                src: s::K + 8 * tcbindex + b,
            });
        }
        rounds.push(round(vec![Layer::Arx { word_bits: 1, ops }]));
        // The 8 combined 9→8 S-box lookups.
        let lookups: Vec<Layer> = (0..8usize)
            .map(|b| Layer::SboxLookup {
                sbox: SboxId(0),
                in_offset: s::GATHER + 9 * b,
                out_offset: s::V + 8 * b,
            })
            .collect();
        rounds.push(round(lookups));
        // The diffusion: 128 Xor ops (each dest bit written once).
        let mut ops: Vec<ArxOp> = Vec::with_capacity(128);
        for b in 0..8usize {
            for t in 0..8usize {
                let target = dest_half * 64 + 8 * ((O[t] + b) & 7) + t;
                let trbit = s::V + 8 * b + PR[t];
                let keybit = s::K + 8 * ((7 * r + b) % 16) + PR[t];
                ops.push(ArxOp::Xor {
                    dst: target,
                    a: target,
                    b: trbit,
                });
                ops.push(ArxOp::Xor {
                    dst: target,
                    a: target,
                    b: keybit,
                });
            }
        }
        rounds.push(round(vec![Layer::Arx { word_bits: 1, ops }]));
    }

    // The final output swap: exchange the two 64-bit halves.
    let mut perm: Vec<usize> = (0..s::STATE_BITS).collect();
    for i in 0..64 {
        perm[i] = i + 64;
        perm[64 + i] = i;
    }
    rounds.push(round(vec![Layer::Permute { perm }]));

    Primitive {
        name: "LUCIFER".into(),
        block_bits: 128,
        key_bits: 128,
        scratch_bits: s::STATE_BITS - 128,
        block_codec: Codec::little(32),
        key_codec: Codec::little(32),
        sboxes: vec![Sbox::new(9, 8, combined_table()).expect("Lucifer S-box")],
        rounds,
        key_schedule: KeySchedule::Independent {
            round_keys: 1,
            round_key_bits: 128,
        },
        feed_forward: FeedForward::None,
        kind: Kind::Feistel,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::sym_ir::eval;
    use crate::cryptanalysis::sym_ir::primitives::testutil::{h, rand_vec, rng, RANDOM_PAIRS};
    use crate::symmetric::lucifer::Lucifer;

    /// The Sorkin spec has no published test vectors (the reference
    /// documents this: it pins Smith-1991 C-reference consistency via
    /// round-trip tests). These pin the reference's own outputs for
    /// fixed (key, block) pairs — drift protection for both
    /// implementations.
    #[test]
    fn lucifer_known_vectors() {
        let p = lucifer();
        p.validate().expect("primitive validates");
        for (key_hex, pt_hex, ct_hex) in [
            (
                "00000000000000000000000000000000",
                "00000000000000000000000000000000",
                "5353535353535353f2f2f2f2f2f2f2f2",
            ),
            (
                "000102030405060708090a0b0c0d0e0f",
                "00112233445566778899aabbccddeeff",
                "4846225e723aba02aaef1fed2ffeb7e6",
            ),
            (
                "0123456712345678234567893456789a",
                "0123456789abcdef0123456789abcdef",
                "4742d463e5d51b2855fc87ba5c8f0f42",
            ),
        ] {
            assert_eq!(
                eval(&p, &h(key_hex), &h(pt_hex)),
                h(ct_hex),
                "key {key_hex} pt {pt_hex}"
            );
        }
    }

    /// Fidelity gate: `RANDOM_PAIRS` seeded random (16-byte key, block)
    /// pairs against the reference implementation.
    #[test]
    fn lucifer_matches_reference_on_random_pairs() {
        let p = lucifer();
        p.validate().expect("primitive validates");
        let mut r = rng(0x13CE7);
        for i in 0..RANDOM_PAIRS {
            let key = rand_vec(&mut r, 16);
            let pt = rand_vec(&mut r, 16);
            let k16: &[u8; 16] = key.as_slice().try_into().unwrap();
            let mut block = [0u8; 16];
            block.copy_from_slice(&pt);
            Lucifer::new(k16).encrypt_block(&mut block);
            let got = eval(&p, &key, &pt);
            assert_eq!(got, block, "reference mismatch on pair {i}");
        }
    }

    /// Deterministic spot checks beyond the random loop (fixed keys).
    #[test]
    fn lucifer_matches_reference_on_fixed_keys() {
        let p = lucifer();
        for key_hex in [
            "00000000000000000000000000000000",
            "ffffffffffffffffffffffffffffffff",
            "000102030405060708090a0b0c0d0e0f",
            "0123456712345678234567893456789a",
        ] {
            let key = h(key_hex);
            for pt_hex in [
                "00000000000000000000000000000000",
                "ffffffffffffffffffffffffffffffff",
                "0123456789abcdef0123456789abcdef",
                "00112233445566778899aabbccddeeff",
            ] {
                let pt = h(pt_hex);
                let k16: &[u8; 16] = key.as_slice().try_into().unwrap();
                let mut block = [0u8; 16];
                block.copy_from_slice(&pt);
                Lucifer::new(k16).encrypt_block(&mut block);
                assert_eq!(eval(&p, &key, &pt), block, "key {key_hex} pt {pt_hex}");
            }
        }
    }

    /// Structure and registry integration: the registered name resolves,
    /// the metadata matches, and the registry default key encrypts
    /// exactly like the reference implementation.
    #[test]
    fn lucifer_registry_entry_works() {
        use crate::cryptanalysis::cipher_registry::{primitive_by_name, RegisteredCipher};
        use crate::cryptanalysis::sym_ir::Kind;
        let p = lucifer();
        assert_eq!(p.name, "LUCIFER");
        assert_eq!(p.block_bytes(), 16);
        assert_eq!(p.key_bytes(), 16);
        assert_eq!(p.num_rounds(), 50, "key load + 16×3 + the final swap");
        assert_eq!(p.kind, Kind::Feistel);
        assert_eq!(p.sboxes.len(), 1, "the combined 9→8 S-box");

        let (rp, key) = primitive_by_name("lucifer").expect("lucifer registered");
        assert_eq!(rp.name, "LUCIFER");
        let rc = RegisteredCipher::from_name("lucifer").expect("from_name");
        let pt = h("0123456789abcdef0123456789abcdef");
        let k16: &[u8; 16] = key.as_slice().try_into().unwrap();
        let mut block = [0u8; 16];
        block.copy_from_slice(&pt);
        Lucifer::new(k16).encrypt_block(&mut block);
        assert_eq!(
            rc.encrypt(&pt),
            block,
            "registry default key matches reference"
        );
    }
}
