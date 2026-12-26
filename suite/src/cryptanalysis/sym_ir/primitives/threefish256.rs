//! **ThreeFish-256** (Ferguson, Lucas, Schneier, Whiting, Bellare,
//! Kohno, Callas, Walker 2008 — the Skein hash's round function;
//! tweakable pure-ARX block cipher) as a [`Primitive`], matching
//! `symmetric::threefish::Threefish256` exactly (32-byte block,
//! 32-byte key + 16-byte tweak, 72 rounds).
//!
//! ThreeFish is pure ARX — every round is modular additions, fixed
//! rotations and XORs (no S-boxes, no tables). The round:
//!
//! 1. **Subkey injection** every 4 rounds: `v[i] += s_{d/4}[i]`
//!    (`AddKey` against the schedule window).
//! 2. **Mix**: two pairs — `(v0, v1)` and `(v2, v3)` — each through
//!    `mix(x0, x1, r) = (x0 + x1, ROL(x1, r) ⊕ (x0 + x1))` with
//!    `r = R_256[d mod 8]` (4 Arx ops through one shared temp each).
//! 3. **Permutation** `PI_256 = [0, 3, 2, 1]` — an involution that
//!    swaps words 1 and 3, folded into the round's Arx layer as three
//!    `Copy`s (no `Permute` layer needed).
//!
//! After the 72 rounds, the final subkey `s_18` is injected (its own
//! round entry). 73 round entries total.
//!
//! **Key schedule** ([`KeySchedule::Nonlinear`], 768-bit state,
//! word_bits 64). The 48-byte key input is key‖tweak — 6 LE words
//! (`Codec::little(64)`): k0..k3 at registers 0-3, t0/t1 at 4-5. The
//! Skein 1.3 §3.3.2 extensions (`k_4 = C240 ⊕ k_0⊕…⊕k_3`,
//! `t_2 = t_0 ⊕ t_1`) are computed in step 1 (registers 6/7). Each of
//! the 19 steps emits subkey `s_d` into the 256-bit window (registers
//! 8-11): the rotating 5-word key window `k[(d+i) mod 5]` selections
//! plus the tweak adds (`+ t[d mod 3]`, `+ t[(d+1) mod 3]`) and the
//! `+ d` constant. The key⊕tweak **additions** are why the schedule
//! is Nonlinear, not Linear. rk0 is the zero dummy; `rk_{j+1} = s_j`.
//!
//! **Parameterization.** The 512/1024 variants are parallel structures
//! in the reference (8/16-word blocks, 8-word/16-word subkeys with
//! three tweak mixes, 80 rounds for the 1024) — follow-up increments.
//! Decryption is out of scope, as for every Primitive in this module.

use super::round;
use crate::cryptanalysis::sym_ir::{
    ArxOp, Codec, FeedForward, KeySchedule, Kind, Layer, Primitive,
};
use crate::symmetric::threefish::{C240, R_256};

/// Key-schedule register indices (word_bits = 64).
mod k {
    /// The loaded key words k0..k3 (registers 0-3).
    pub const KEY: usize = 0;
    /// The loaded tweak words t0, t1 (registers 4-5).
    pub const TWEAK: usize = 4;
    /// The key extension k_4 = C240 ⊕ k_0⊕…⊕k_3 (register 6).
    pub const K4: usize = 6;
    /// The tweak extension t_2 = t_0 ⊕ t_1 (register 7).
    pub const T2: usize = 7;
    /// The 256-bit subkey window (registers 8-11, bits 512..768).
    pub const WIN: usize = 8;
    /// The full schedule state width.
    pub const STATE_BITS: usize = 12 * 64;
}

/// Cipher register indices (word_bits = 64).
mod c {
    /// The block words v0..v3 (registers 0-3).
    pub const V: usize = 0;
    /// The mix-sum temp (register 4).
    pub const T: usize = 4;
    /// The rotated temp (register 5).
    pub const S: usize = 5;
    /// The full cipher state width.
    pub const STATE_BITS: usize = 6 * 64;
}

/// The key register for a 5-word-window index (0-3 → registers 0-3,
/// 4 → the k_4 extension register).
fn k_reg(i: usize) -> usize {
    if i < 4 {
        k::KEY + i
    } else {
        k::K4
    }
}

/// The tweak register for an index 0-2 (t_2 is the extension register).
fn t_reg(i: usize) -> usize {
    if i < 2 {
        k::TWEAK + i
    } else {
        k::T2
    }
}

/// ThreeFish-256 (32-byte block, 48-byte key‖tweak, 72 rounds) as a
/// [`Primitive`].
pub fn threefish256() -> Primitive {
    // ── key schedule ────────────────────────────────────────────────
    let mut steps: Vec<Vec<Layer>> = Vec::with_capacity(19);
    for d in 0..19usize {
        let mut ops: Vec<ArxOp> = Vec::with_capacity(16);
        if d == 0 {
            // The Skein extensions: k_4 = C240 ⊕ k_0⊕k_1⊕k_2⊕k_3 and
            // t_2 = t_0 ⊕ t_1 (the scratch registers start at zero).
            ops.push(ArxOp::XorConst {
                dst: k::K4,
                value: C240,
            });
            for i in 0..4 {
                ops.push(ArxOp::Xor {
                    dst: k::K4,
                    a: k::K4,
                    b: k::KEY + i,
                });
            }
            ops.push(ArxOp::Copy {
                dst: k::T2,
                src: k::TWEAK,
            });
            ops.push(ArxOp::Xor {
                dst: k::T2,
                a: k::T2,
                b: k::TWEAK + 1,
            });
        }
        // s_d[0] = k[d mod 5]
        ops.push(ArxOp::Copy {
            dst: k::WIN,
            src: k_reg(d % 5),
        });
        // s_d[1] = k[(d+1) mod 5] + t[d mod 3]
        ops.push(ArxOp::Copy {
            dst: k::WIN + 1,
            src: k_reg((d + 1) % 5),
        });
        ops.push(ArxOp::Add {
            dst: k::WIN + 1,
            a: k::WIN + 1,
            b: t_reg(d % 3),
        });
        // s_d[2] = k[(d+2) mod 5] + t[(d+1) mod 3]
        ops.push(ArxOp::Copy {
            dst: k::WIN + 2,
            src: k_reg((d + 2) % 5),
        });
        ops.push(ArxOp::Add {
            dst: k::WIN + 2,
            a: k::WIN + 2,
            b: t_reg((d + 1) % 3),
        });
        // s_d[3] = k[(d+3) mod 5] + d
        ops.push(ArxOp::Copy {
            dst: k::WIN + 3,
            src: k_reg((d + 3) % 5),
        });
        ops.push(ArxOp::AddConst {
            dst: k::WIN + 3,
            value: d as u64,
        });
        steps.push(vec![Layer::Arx { word_bits: 64, ops }]);
    }

    // ── cipher rounds ───────────────────────────────────────────────
    let mut rounds: Vec<_> = Vec::with_capacity(73);
    for d in 0..72usize {
        let mut ops: Vec<ArxOp> = Vec::with_capacity(15);
        // Subkey injection every 4 rounds.
        if d % 4 == 0 {
            let rk = d / 4 + 1; // rk_{j+1} = s_j
            for i in 0..4 {
                ops.push(ArxOp::AddKey {
                    dst: c::V + i,
                    round_key: rk,
                    word: i,
                });
            }
        }
        // The two mix pairs with R_256[d mod 8].
        let r = &R_256[d % 8];
        for (pair, rot) in [([0usize, 1], r[0]), ([2, 3], r[1])] {
            let (x0, x1) = (c::V + pair[0], c::V + pair[1]);
            // T = x0 + x1; S = ROL(x1, rot); x1 = S ⊕ T; x0 = T.
            ops.push(ArxOp::Add {
                dst: c::T,
                a: x0,
                b: x1,
            });
            ops.push(ArxOp::Rotl {
                dst: c::S,
                src: x1,
                k: rot as usize,
            });
            ops.push(ArxOp::Xor {
                dst: x1,
                a: c::S,
                b: c::T,
            });
            ops.push(ArxOp::Copy { dst: x0, src: c::T });
        }
        // PI_256 = [0, 3, 2, 1]: swap words 1 and 3.
        ops.push(ArxOp::Copy {
            dst: c::T,
            src: c::V + 1,
        });
        ops.push(ArxOp::Copy {
            dst: c::V + 1,
            src: c::V + 3,
        });
        ops.push(ArxOp::Copy {
            dst: c::V + 3,
            src: c::T,
        });
        rounds.push(round(vec![Layer::Arx { word_bits: 64, ops }]));
    }
    // The final subkey injection (s_18 = rk_19).
    let ops: Vec<ArxOp> = (0..4)
        .map(|i| ArxOp::AddKey {
            dst: c::V + i,
            round_key: 19,
            word: i,
        })
        .collect();
    rounds.push(round(vec![Layer::Arx { word_bits: 64, ops }]));

    Primitive {
        name: "THREEFISH-256".into(),
        block_bits: 256,
        key_bits: 48 * 8,
        scratch_bits: c::STATE_BITS - 256,
        block_codec: Codec::little(64),
        key_codec: Codec::little(64),
        sboxes: vec![],
        rounds,
        key_schedule: KeySchedule::Nonlinear {
            state_bits: k::STATE_BITS,
            steps,
            extract_offset: k::WIN * 64,
            round_key_bits: 256,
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
    use crate::symmetric::threefish::Threefish256;

    /// The Skein 1.3 all-zero vector documented in
    /// `symmetric/threefish.rs` (cross-checked there against the Skein
    /// reference and RustCrypto/Crypto++).
    #[test]
    fn threefish256_known_vector() {
        let p = threefish256();
        p.validate().expect("primitive validates");
        let key =
            h("000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000");
        let pt = h("0000000000000000000000000000000000000000000000000000000000000000");
        assert_eq!(
            eval(&p, &key, &pt),
            h("84da2a1f8beaee947066ae3e3103f1ad536db1f4a1192495116b9f3ce6133fd8"),
            "Skein 1.3 all-zero vector"
        );
    }

    /// The subkey KAT: the 19 expanded subkeys must equal the
    /// reference's expanded k/t through the Skein 1.3 §3.3.2 formulas
    /// (the schedule is the complex half — validated before the cipher
    /// rounds, the CAST5 pattern).
    #[test]
    fn threefish256_subkeys_match_reference_schedule() {
        let p = threefish256();
        let key =
            h("0123456789abcdeffedcba98765432100123456789abcdeffedcba987654321000112233445566778899aabbccddeeff");
        let k32: &[u8; 32] = key[0..32].try_into().unwrap();
        let t16: &[u8; 16] = key[32..48].try_into().unwrap();
        let tw = Threefish256::new(k32, t16);
        let rks = expand_key_count(&p, &key, 20);
        assert_eq!(rks.len(), 20, "rk0 dummy + 19 subkeys");
        assert!(
            rks[0].iter().all(|&w| w == 0),
            "round key 0 is the zero dummy"
        );
        for d in 0..19usize {
            let want = [
                tw.k[d % 5],
                tw.k[(d + 1) % 5].wrapping_add(tw.t[d % 3]),
                tw.k[(d + 2) % 5].wrapping_add(tw.t[(d + 1) % 3]),
                tw.k[(d + 3) % 5].wrapping_add(d as u64),
            ];
            assert_eq!(rks[1 + d], want.to_vec(), "subkey s_{d}");
        }
    }

    /// Fidelity gate: `RANDOM_PAIRS` seeded random (48-byte key‖tweak,
    /// block) pairs against the reference implementation.
    #[test]
    fn threefish256_matches_reference_on_random_pairs() {
        let p = threefish256();
        let mut r = rng(0x7343);
        for i in 0..RANDOM_PAIRS {
            let key = rand_vec(&mut r, 48);
            let pt = rand_vec(&mut r, 32);
            let k32: &[u8; 32] = key[0..32].try_into().unwrap();
            let t16: &[u8; 16] = key[32..48].try_into().unwrap();
            let mut block = [0u8; 32];
            block.copy_from_slice(&pt);
            Threefish256::new(k32, t16).encrypt(&mut block);
            let got = eval(&p, &key, &pt);
            assert_eq!(got, block, "reference mismatch on pair {i}");
        }
    }

    /// Deterministic spot checks beyond the random loop (fixed keys).
    #[test]
    fn threefish256_matches_reference_on_fixed_keys() {
        let p = threefish256();
        for key_hex in [
            "000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000",
            "ffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff",
            "0123456789abcdeffedcba98765432100123456789abcdeffedcba987654321000112233445566778899aabbccddeeff",
            "000102030405060708090a0b0c0d0e0f000102030405060708090a0b0c0d0e0f000102030405060708090a0b0c0d0e0f",
        ] {
            let key = h(key_hex);
            for pt_hex in [
                "0000000000000000000000000000000000000000000000000000000000000000",
                "ffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff",
                "0123456789abcdeffedcba98765432100123456789abcdeffedcba9876543210",
                "00112233445566778899aabbccddeeff00112233445566778899aabbccddeeff",
            ] {
                let pt = h(pt_hex);
                let k32: &[u8; 32] = key[0..32].try_into().unwrap();
                let t16: &[u8; 16] = key[32..48].try_into().unwrap();
                let mut block = [0u8; 32];
                block.copy_from_slice(&pt);
                Threefish256::new(k32, t16).encrypt(&mut block);
                assert_eq!(eval(&p, &key, &pt), block, "key {key_hex} pt {pt_hex}");
            }
        }
    }

    /// Structure and registry integration: the registered name resolves,
    /// the metadata matches, and the registry default key encrypts
    /// exactly like the reference implementation.
    #[test]
    fn threefish256_registry_entry_works() {
        use crate::cryptanalysis::cipher_registry::{primitive_by_name, RegisteredCipher};
        use crate::cryptanalysis::sym_ir::Kind;
        let p = threefish256();
        assert_eq!(p.name, "THREEFISH-256");
        assert_eq!(p.block_bytes(), 32);
        assert_eq!(p.key_bytes(), 48, "key‖tweak");
        assert_eq!(p.num_rounds(), 73, "72 rounds + the final injection");
        assert_eq!(p.kind, Kind::Arx);
        assert!(p.sboxes.is_empty(), "pure ARX");

        let (rp, key) = primitive_by_name("threefish256").expect("threefish256 registered");
        assert_eq!(rp.name, "THREEFISH-256");
        let rc = RegisteredCipher::from_name("threefish256").expect("from_name");
        let pt = h("0123456789abcdeffedcba98765432100123456789abcdeffedcba9876543210");
        let k32: &[u8; 32] = key[0..32].try_into().unwrap();
        let t16: &[u8; 16] = key[32..48].try_into().unwrap();
        let mut block = [0u8; 32];
        block.copy_from_slice(&pt);
        Threefish256::new(k32, t16).encrypt(&mut block);
        assert_eq!(
            rc.encrypt(&pt),
            block,
            "registry default key matches reference"
        );
    }
}
