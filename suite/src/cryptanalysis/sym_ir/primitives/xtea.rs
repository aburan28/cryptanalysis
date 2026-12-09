//! **XTEA** — eXtended TEA (Needham & Wheeler, 1997) as a [`Primitive`],
//! matching `symmetric::xtea::Xtea` for the standard parameterization
//! (64-bit block, 128-bit key, 32 cycles = 64 rounds).
//!
//! XTEA is the TEA retrofit: it repairs the equivalent-key weakness and
//! reorders the operations so the key schedule mixes all four subkeys
//! more thoroughly. Each cycle updates the two 32-bit halves
//!
//! ```text
//!     v0 ← v0 + ((((v1 << 4) ⊕ (v1 >> 5)) + v1) ⊕ (sum + k[sum & 3]))
//!     sum ← sum + δ                      (δ = 0x9E3779B9)
//!     v1 ← v1 + ((((v0 << 4) ⊕ (v0 >> 5)) + v0) ⊕ (sum + k[(sum >> 11) & 3]))
//! ```
//!
//! and is a textbook **ARX** design (`Kind::Arx`, the Speck family):
//! adds, fixed rotations, shifts and xors only — no S-boxes, no
//! multiplication, no data-dependent rotation. It is fully within the
//! current vocabulary; no IR extension is needed.
//!
//! **Key schedule** — there is none: the 128-bit key (big-endian, so
//! [`Codec::big`] `(32)` loads it as the four subkeys k0..k3 for free)
//! IS the round-key material — [`KeySchedule::Independent`] with four
//! 32-bit round keys. The two subkey *selections* per cycle are
//! deterministic: in cycle `c` the running sum is `c·δ mod 2^32`, so
//! the v0 update reads `k[(c·δ) & 3]` and the v1 update (after the
//! increment) reads `k[((c+1)·δ >> 11) & 3]` — both computable at
//! construction time ([`idx_v0`] / [`idx_v1`]) and referenced directly
//! by the rounds (the Magma cyclic-subkey pattern: round-key indices
//! 0..3, reused across the 64 rounds).
//!
//! **The missing `Shl`.** The IR's [`ArxOp`] has [`ArxOp::Shr`] but no
//! left shift; `(v << 4) mod 2^32` is expressed as
//! `Rotl(v, 4) & 0xFFFF_FFF0` (the rotate's low four bits are exactly
//! the shifted-out high bits, so the mask clears them). The mask lives
//! in a state register [`r::MASK`], initialized once in round 0 by
//! [`ArxOp::AddConst`] (scratch registers start at zero) and persisting
//! across all 64 rounds.
//!
//! **State** (word_bits 32, 224 bits): `v0`, `v1` (the block), `sum`
//! (the running δ accumulator — starts at zero, correct by construction)
//! and the scratch registers `t0` (the F/mix value), `t1`, `t2` (the
//! `sum + k` temporary) plus the mask register. Each cycle is two
//! rounds: the v0 round (9 ops + the one-time mask init) computes
//! F(v1), folds in `sum + k[idx]` and updates `sum`; the v1 round (9
//! ops) computes F(v0) and folds in `sum + k[idx]`.
//!
//! **Security note** (from the reference): reduced-round XTEA falls to
//! related-key and impossible-differential attacks; the 64-bit block is
//! the bigger problem in practice (the Sweet32 boundary). The reference
//! implementation exists for interoperability; this Primitive is the
//! cryptanalysis-facing description of the same cipher. Decryption is
//! the documented inverse in the reference and out of scope here, as
//! for every Primitive in this module.

use super::round;
use crate::cryptanalysis::sym_ir::{
    ArxOp, Codec, FeedForward, KeySchedule, Kind, Layer, Primitive,
};

/// The XTEA magic constant δ = 0x9E3779B9 (the golden-ratio constant).
const DELTA: u32 = 0x9E37_79B9;

/// The `0xFFFF_FFF0` mask clearing the rotate's low four bits (the
/// `(v << 4)` expression; see the module docs).
const SHL4_MASK: u32 = 0xFFFF_FFF0;

/// State register indices (word_bits = 32).
mod r {
    /// The left half `v0` (block bits 0..32).
    pub const V0: usize = 0;
    /// The right half `v1` (block bits 32..64).
    pub const V1: usize = 1;
    /// The running sum accumulator (starts at zero).
    pub const SUM: usize = 2;
    /// The F/mix scratch.
    pub const T0: usize = 3;
    /// The shift scratch.
    pub const T1: usize = 4;
    /// The `sum + k` temporary.
    pub const T2: usize = 5;
    /// The `0xFFFF_FFF0` mask (initialized in round 0, persists).
    pub const MASK: usize = 6;
    /// The full state width.
    pub const STATE_BITS: usize = 7 * 32;
}

/// The subkey index of the v0 update in cycle `c`: `k[sum & 3]` with
/// `sum = c·δ mod 2^32` (the sum before the increment).
fn idx_v0(c: usize) -> usize {
    let sum = DELTA.wrapping_mul(c as u32);
    (sum & 3) as usize
}

/// The subkey index of the v1 update in cycle `c`:
/// `k[(sum >> 11) & 3]` with `sum = (c+1)·δ mod 2^32` (after the
/// increment).
fn idx_v1(c: usize) -> usize {
    let sum = DELTA.wrapping_mul((c + 1) as u32);
    ((sum >> 11) & 3) as usize
}

/// XTEA (64-bit block, 128-bit key, 32 cycles) as a [`Primitive`].
pub fn xtea() -> Primitive {
    let mut rounds: Vec<_> = Vec::with_capacity(64);
    for c in 0..32usize {
        // ── The v0 update: v0 += F(v1) ^ (sum + k[sum & 3]); sum += δ.
        let mut ops: Vec<ArxOp> = Vec::with_capacity(13);
        if c == 0 {
            // The mask register is scratch (starts at zero); the first
            // AddConst initializes it. It persists across all rounds.
            ops.push(ArxOp::AddConst {
                dst: r::MASK,
                value: u64::from(SHL4_MASK),
            });
        }
        // t1 = v1; t0 = (v1 <<< 4) & mask  =  v1 << 4.
        ops.push(ArxOp::Copy {
            dst: r::T1,
            src: r::V1,
        });
        ops.push(ArxOp::Rotl {
            dst: r::T0,
            src: r::T1,
            k: 4,
        });
        ops.push(ArxOp::And {
            dst: r::T0,
            a: r::T0,
            b: r::MASK,
        });
        // t0 ^= v1 >> 5 (into t2 — t1 must survive for the add);
        // t0 += t1  →  t0 = F(v1).
        ops.push(ArxOp::Shr {
            dst: r::T2,
            src: r::T1,
            k: 5,
        });
        ops.push(ArxOp::Xor {
            dst: r::T0,
            a: r::T0,
            b: r::T2,
        });
        ops.push(ArxOp::Add {
            dst: r::T0,
            a: r::T0,
            b: r::T1,
        });
        // t2 = sum + k[idx]; t0 ^= t2; v0 += t0.
        ops.push(ArxOp::Copy {
            dst: r::T2,
            src: r::SUM,
        });
        ops.push(ArxOp::AddKey {
            dst: r::T2,
            round_key: idx_v0(c),
            word: 0,
        });
        ops.push(ArxOp::Xor {
            dst: r::T0,
            a: r::T0,
            b: r::T2,
        });
        ops.push(ArxOp::Add {
            dst: r::V0,
            a: r::V0,
            b: r::T0,
        });
        // sum += δ (the v1 round of this cycle reads the new sum).
        ops.push(ArxOp::AddConst {
            dst: r::SUM,
            value: u64::from(DELTA),
        });
        rounds.push(round(vec![Layer::Arx { word_bits: 32, ops }]));

        // ── The v1 update: v1 += F(v0) ^ (sum + k[(sum >> 11) & 3]).
        let mut ops: Vec<ArxOp> = Vec::with_capacity(11);
        ops.push(ArxOp::Copy {
            dst: r::T1,
            src: r::V0,
        });
        ops.push(ArxOp::Rotl {
            dst: r::T0,
            src: r::T1,
            k: 4,
        });
        ops.push(ArxOp::And {
            dst: r::T0,
            a: r::T0,
            b: r::MASK,
        });
        ops.push(ArxOp::Shr {
            dst: r::T2,
            src: r::T1,
            k: 5,
        });
        ops.push(ArxOp::Xor {
            dst: r::T0,
            a: r::T0,
            b: r::T2,
        });
        ops.push(ArxOp::Add {
            dst: r::T0,
            a: r::T0,
            b: r::T1,
        });
        ops.push(ArxOp::Copy {
            dst: r::T2,
            src: r::SUM,
        });
        ops.push(ArxOp::AddKey {
            dst: r::T2,
            round_key: idx_v1(c),
            word: 0,
        });
        ops.push(ArxOp::Xor {
            dst: r::T0,
            a: r::T0,
            b: r::T2,
        });
        ops.push(ArxOp::Add {
            dst: r::V1,
            a: r::V1,
            b: r::T0,
        });
        rounds.push(round(vec![Layer::Arx { word_bits: 32, ops }]));
    }

    Primitive {
        name: "XTEA".into(),
        block_bits: 64,
        key_bits: 128,
        scratch_bits: r::STATE_BITS - 64,
        block_codec: Codec::big(32),
        key_codec: Codec::big(32),
        sboxes: vec![],
        rounds,
        key_schedule: KeySchedule::Independent {
            round_keys: 4,
            round_key_bits: 32,
        },
        feed_forward: FeedForward::None,
        kind: Kind::Arx,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::sym_ir::eval;
    use crate::cryptanalysis::sym_ir::primitives::testutil::{h, rand_vec, rng, RANDOM_PAIRS};
    use crate::symmetric::xtea::Xtea;

    /// The reference's two documented vectors (`symmetric/xtea.rs`):
    /// zero key + zero plaintext, and key `000102…0f` + `"ABCDEFGH"`.
    #[test]
    fn xtea_known_vectors() {
        let p = xtea();
        p.validate().expect("primitive validates");
        let key = h("00000000000000000000000000000000");
        let pt = h("0000000000000000");
        assert_eq!(
            eval(&p, &key, &pt),
            h("dee9d4d8f7131ed9"),
            "zero/zero vector"
        );
        let key = h("000102030405060708090a0b0c0d0e0f");
        let pt = h("4142434445464748");
        assert_eq!(
            eval(&p, &key, &pt),
            h("497df3d072612cb5"),
            "ABCDEFGH vector"
        );
    }

    /// Fidelity gate: `RANDOM_PAIRS` seeded random (16-byte key, block)
    /// pairs against the reference implementation.
    #[test]
    fn xtea_matches_reference_on_random_pairs() {
        let p = xtea();
        let mut r = rng(0x7EA);
        for i in 0..RANDOM_PAIRS {
            let key = rand_vec(&mut r, 16);
            let pt = rand_vec(&mut r, 8);
            let k16: &[u8; 16] = key.as_slice().try_into().unwrap();
            let mut block = [0u8; 8];
            block.copy_from_slice(&pt);
            Xtea::new(k16).encrypt_block(&mut block);
            let got = eval(&p, &key, &pt);
            assert_eq!(got, block, "reference mismatch on pair {i}");
        }
    }

    /// Deterministic spot checks beyond the random loop (fixed keys).
    #[test]
    fn xtea_matches_reference_on_fixed_keys() {
        let p = xtea();
        for key_hex in [
            "00000000000000000000000000000000",
            "ffffffffffffffffffffffffffffffff",
            "000102030405060708090a0b0c0d0e0f",
            "0123456712345678234567893456789a",
        ] {
            let key = h(key_hex);
            for pt_hex in [
                "0000000000000000",
                "ffffffffffffffff",
                "4142434445464748",
                "0123456789abcdef",
            ] {
                let pt = h(pt_hex);
                let k16: &[u8; 16] = key.as_slice().try_into().unwrap();
                let mut block = [0u8; 8];
                block.copy_from_slice(&pt);
                Xtea::new(k16).encrypt_block(&mut block);
                assert_eq!(eval(&p, &key, &pt), block, "key {key_hex} pt {pt_hex}");
            }
        }
    }

    /// Structure and registry integration: the registered name resolves,
    /// the metadata matches, and the registry default key encrypts
    /// exactly like the reference implementation.
    #[test]
    fn xtea_registry_entry_works() {
        use crate::cryptanalysis::cipher_registry::{primitive_by_name, RegisteredCipher};
        use crate::cryptanalysis::sym_ir::Kind;
        let p = xtea();
        assert_eq!(p.name, "XTEA");
        assert_eq!(p.block_bytes(), 8);
        assert_eq!(p.key_bytes(), 16);
        assert_eq!(p.num_rounds(), 64, "32 cycles × 2 rounds");
        assert_eq!(p.kind, Kind::Arx);
        assert!(p.sboxes.is_empty(), "XTEA has no S-boxes");

        let (rp, key) = primitive_by_name("xtea").expect("xtea registered");
        assert_eq!(rp.name, "XTEA");
        let rc = RegisteredCipher::from_name("xtea").expect("from_name");
        let pt = h("0123456789abcdef");
        let k16: &[u8; 16] = key.as_slice().try_into().unwrap();
        let mut block = [0u8; 8];
        block.copy_from_slice(&pt);
        Xtea::new(k16).encrypt_block(&mut block);
        assert_eq!(
            rc.encrypt(&pt),
            block,
            "registry default key matches reference"
        );
    }
}
