//! **ThreeFish-512** (Ferguson, Lucas, Schneier, Whiting, Bellare,
//! Kohno, Callas, Walker 2008 — the Skein hash's round function;
//! tweakable pure-ARX block cipher) as a [`Primitive`], matching
//! `symmetric::threefish::Threefish512` exactly (64-byte block,
//! 64-byte key + 16-byte tweak, 72 rounds).
//!
//! The 512 variant of the pure-ARX structure described in
//! [`super::threefish256`]: `word_bits = 64`, [`Codec::little`]`(64)`,
//! the 80-byte key input = key‖tweak (10 LE words), `Kind::Arx`. Each
//! round: subkey injection every 4 rounds (`AddKey` ×8 from the
//! schedule window), the **four** `mix` pairs `(v0,v1) (v2,v3) (v4,v5)
//! (v6,v7)` — each `mix(x0,x1,r) = (x0+x1, ROL(x1,r) ⊕ (x0+x1))`, 4
//! Arx ops through the shared temps — then the `PI_512 =
//! [2,1,4,7,6,5,0,3]` word permutation (a `Permute` layer; unlike the
//! 256 involution it is not an involution, so it gets its own layer).
//! The final `s_18` injection is its own round. 145 round entries.
//!
//! **Key schedule** ([`KeySchedule::Nonlinear`], 1280-bit state,
//! word_bits 64). The 80-byte key input is key‖tweak — 10 LE words
//! (`Codec::little(64)`): k0..k7 at registers 0-7, t0/t1 at 8-9. The
//! Skein 1.3 §3.3.2 extensions (`k_8 = C240 ⊕ k_0⊕…⊕k_7`,
//! `t_2 = t_0 ⊕ t_1`) are computed in step 1 (registers 10/11). Each
//! of the 19 steps emits subkey `s_d` into the 512-bit window
//! (registers 12-19): the rotating 9-word key window `k[(d+i) mod 9]`
//! selections plus the tweak adds and the `+ d` constant. rk0 is the
//! zero dummy; `rk_{j+1} = s_j`.
//!
//! **Parameterization.** The 256/1024 variants are parallel structures
//! (the 256 is [`super::threefish256`]; the 1024 runs 80 rounds with 8
//! mix pairs). Decryption is out of scope, as for every Primitive in
//! this module.

use super::round;
use crate::cryptanalysis::sym_ir::{
    ArxOp, Codec, FeedForward, KeySchedule, Kind, Layer, Primitive,
};
use crate::symmetric::threefish::{C240, PI_512, R_512};

/// Key-schedule register indices (word_bits = 64).
mod k {
    /// The loaded key words k0..k7 (registers 0-7).
    pub const KEY: usize = 0;
    /// The loaded tweak words t0, t1 (registers 8-9).
    pub const TWEAK: usize = 8;
    /// The key extension k_8 = C240 ⊕ k_0⊕…⊕k_7 (register 10).
    pub const K8: usize = 10;
    /// The tweak extension t_2 = t_0 ⊕ t_1 (register 11).
    pub const T2: usize = 11;
    /// The 512-bit subkey window (registers 12-19, bits 768..1280).
    pub const WIN: usize = 12;
    /// The full schedule state width.
    pub const STATE_BITS: usize = 20 * 64;
}

/// Cipher register indices (word_bits = 64).
mod c {
    /// The block words v0..v7 (registers 0-7).
    pub const V: usize = 0;
    /// The mix-sum temp (register 8).
    pub const T: usize = 8;
    /// The rotated temp (register 9).
    pub const S: usize = 9;
    /// The full cipher state width.
    pub const STATE_BITS: usize = 10 * 64;
}

/// The key register for a 9-word-window index (0-7 → registers 0-7,
/// 8 → the k_8 extension register).
fn k_reg(i: usize) -> usize {
    if i < 8 {
        k::KEY + i
    } else {
        k::K8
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

/// ThreeFish-512 (64-byte block, 80-byte key‖tweak, 72 rounds) as a
/// [`Primitive`].
pub fn threefish512() -> Primitive {
    // ── key schedule ────────────────────────────────────────────────
    let mut steps: Vec<Vec<Layer>> = Vec::with_capacity(19);
    for d in 0..19usize {
        let mut ops: Vec<ArxOp> = Vec::with_capacity(40);
        if d == 0 {
            // The Skein extensions: k_8 = C240 ⊕ k_0⊕…⊕k_7 and
            // t_2 = t_0 ⊕ t_1 (the scratch registers start at zero).
            ops.push(ArxOp::XorConst {
                dst: k::K8,
                value: C240,
            });
            for i in 0..8 {
                ops.push(ArxOp::Xor {
                    dst: k::K8,
                    a: k::K8,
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
        // s_d[i] = k[(d+i) mod 9] for i in 0..5.
        for i in 0..5 {
            ops.push(ArxOp::Copy {
                dst: k::WIN + i,
                src: k_reg((d + i) % 9),
            });
        }
        // s_d[5] = k[(d+5) mod 9] + t[d mod 3].
        ops.push(ArxOp::Copy {
            dst: k::WIN + 5,
            src: k_reg((d + 5) % 9),
        });
        ops.push(ArxOp::Add {
            dst: k::WIN + 5,
            a: k::WIN + 5,
            b: t_reg(d % 3),
        });
        // s_d[6] = k[(d+6) mod 9] + t[(d+1) mod 3].
        ops.push(ArxOp::Copy {
            dst: k::WIN + 6,
            src: k_reg((d + 6) % 9),
        });
        ops.push(ArxOp::Add {
            dst: k::WIN + 6,
            a: k::WIN + 6,
            b: t_reg((d + 1) % 3),
        });
        // s_d[7] = k[(d+7) mod 9] + d.
        ops.push(ArxOp::Copy {
            dst: k::WIN + 7,
            src: k_reg((d + 7) % 9),
        });
        ops.push(ArxOp::AddConst {
            dst: k::WIN + 7,
            value: d as u64,
        });
        steps.push(vec![Layer::Arx { word_bits: 64, ops }]);
    }

    // ── cipher rounds ───────────────────────────────────────────────
    // The PI_512 word permutation (new[i] = old[PI_512[i]]), identity
    // over the scratch registers.
    let mut perm = vec![0usize; c::STATE_BITS];
    for w in 0..8 {
        for b in 0..64 {
            perm[64 * w + b] = 64 * PI_512[w] + b;
        }
    }
    for i in 512..c::STATE_BITS {
        perm[i] = i;
    }

    let mut rounds: Vec<_> = Vec::with_capacity(145);
    for d in 0..72usize {
        let mut ops: Vec<ArxOp> = Vec::with_capacity(24);
        // Subkey injection every 4 rounds.
        if d % 4 == 0 {
            let rk = d / 4 + 1; // rk_{j+1} = s_j
            for i in 0..8 {
                ops.push(ArxOp::AddKey {
                    dst: c::V + i,
                    round_key: rk,
                    word: i,
                });
            }
        }
        // The four mix pairs with R_512[d mod 8].
        let r = &R_512[d % 8];
        for (pair, rot) in [
            ([0usize, 1], r[0]),
            ([2, 3], r[1]),
            ([4, 5], r[2]),
            ([6, 7], r[3]),
        ] {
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
        rounds.push(round(vec![Layer::Arx { word_bits: 64, ops }]));
        // The PI_512 word permutation.
        rounds.push(round(vec![Layer::Permute { perm: perm.clone() }]));
    }
    // The final subkey injection (s_18 = rk_19).
    let ops: Vec<ArxOp> = (0..8)
        .map(|i| ArxOp::AddKey {
            dst: c::V + i,
            round_key: 19,
            word: i,
        })
        .collect();
    rounds.push(round(vec![Layer::Arx { word_bits: 64, ops }]));

    Primitive {
        name: "THREEFISH-512".into(),
        block_bits: 512,
        key_bits: 80 * 8,
        scratch_bits: c::STATE_BITS - 512,
        block_codec: Codec::little(64),
        key_codec: Codec::little(64),
        sboxes: vec![],
        rounds,
        key_schedule: KeySchedule::Nonlinear {
            state_bits: k::STATE_BITS,
            steps,
            extract_offset: k::WIN * 64,
            round_key_bits: 512,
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
    use crate::symmetric::threefish::Threefish512;

    /// The Skein 1.3 all-zero vector documented in
    /// `symmetric/threefish.rs` (cross-checked there against the Skein
    /// reference and RustCrypto/Crypto++).
    #[test]
    fn threefish512_known_vector() {
        let p = threefish512();
        p.validate().expect("primitive validates");
        let key = h(&"0".repeat(160));
        let pt = h(&"0".repeat(128));
        assert_eq!(
            eval(&p, &key, &pt),
            h("b1a2bbc6ef6025bc40eb3822161f36e375d1bb0aee3186fbd19e47c5d479947b7bc2f8586e35f0cff7e7f03084b0b7b1f1ab3961a580a3e97eb41ea14a6d7bbe"),
            "Skein 1.3 all-zero vector"
        );
    }

    /// The subkey KAT: the 19 expanded subkeys must equal the
    /// reference's expanded k/t through the Skein 1.3 §3.3.2 formulas.
    #[test]
    fn threefish512_subkeys_match_reference_schedule() {
        let p = threefish512();
        let key = h(&"0123456789abcdeffedcba9876543210".repeat(5));
        let k64: &[u8; 64] = key[0..64].try_into().unwrap();
        let t16: &[u8; 16] = key[64..80].try_into().unwrap();
        let tw = Threefish512::new(k64, t16);
        let rks = expand_key_count(&p, &key, 20);
        assert_eq!(rks.len(), 20, "rk0 dummy + 19 subkeys");
        assert!(
            rks[0].iter().all(|&w| w == 0),
            "round key 0 is the zero dummy"
        );
        for d in 0..19usize {
            let mut want = Vec::with_capacity(8);
            for i in 0..5 {
                want.push(tw.k[(d + i) % 9]);
            }
            want.push(tw.k[(d + 5) % 9].wrapping_add(tw.t[d % 3]));
            want.push(tw.k[(d + 6) % 9].wrapping_add(tw.t[(d + 1) % 3]));
            want.push(tw.k[(d + 7) % 9].wrapping_add(d as u64));
            assert_eq!(rks[1 + d], want, "subkey s_{d}");
        }
    }

    /// Fidelity gate: `RANDOM_PAIRS` seeded random (80-byte key‖tweak,
    /// block) pairs against the reference implementation.
    #[test]
    fn threefish512_matches_reference_on_random_pairs() {
        let p = threefish512();
        let mut r = rng(0x5152);
        for i in 0..RANDOM_PAIRS {
            let key = rand_vec(&mut r, 80);
            let pt = rand_vec(&mut r, 64);
            let k64: &[u8; 64] = key[0..64].try_into().unwrap();
            let t16: &[u8; 16] = key[64..80].try_into().unwrap();
            let mut block = [0u8; 64];
            block.copy_from_slice(&pt);
            Threefish512::new(k64, t16).encrypt(&mut block);
            let got = eval(&p, &key, &pt);
            assert_eq!(got, block, "reference mismatch on pair {i}");
        }
    }

    /// Deterministic spot checks beyond the random loop (fixed keys).
    #[test]
    fn threefish512_matches_reference_on_fixed_keys() {
        let p = threefish512();
        for key_hex in [
            "0".repeat(160),
            "f".repeat(160),
            "0123456789abcdeffedcba9876543210".repeat(5),
        ] {
            let key = h(&key_hex);
            for pt_hex in ["0".repeat(128), "f".repeat(128)] {
                let pt = h(&pt_hex);
                let k64: &[u8; 64] = key[0..64].try_into().unwrap();
                let t16: &[u8; 16] = key[64..80].try_into().unwrap();
                let mut block = [0u8; 64];
                block.copy_from_slice(&pt);
                Threefish512::new(k64, t16).encrypt(&mut block);
                assert_eq!(eval(&p, &key, &pt), block, "pt {pt_hex}");
            }
        }
    }

    /// Structure and registry integration: the registered name resolves,
    /// the metadata matches, and the registry default key encrypts
    /// exactly like the reference implementation.
    #[test]
    fn threefish512_registry_entry_works() {
        use crate::cryptanalysis::cipher_registry::{primitive_by_name, RegisteredCipher};
        use crate::cryptanalysis::sym_ir::Kind;
        let p = threefish512();
        assert_eq!(p.name, "THREEFISH-512");
        assert_eq!(p.block_bytes(), 64);
        assert_eq!(p.key_bytes(), 80, "key‖tweak");
        assert_eq!(p.num_rounds(), 145, "72×2 + the final injection");
        assert_eq!(p.kind, Kind::Arx);
        assert!(p.sboxes.is_empty(), "pure ARX");

        let (rp, key) = primitive_by_name("threefish512").expect("threefish512 registered");
        assert_eq!(rp.name, "THREEFISH-512");
        let rc = RegisteredCipher::from_name("threefish512").expect("from_name");
        let pt = h(&"0".repeat(128));
        let k64: &[u8; 64] = key[0..64].try_into().unwrap();
        let t16: &[u8; 16] = key[64..80].try_into().unwrap();
        let mut block = [0u8; 64];
        block.copy_from_slice(&pt);
        Threefish512::new(k64, t16).encrypt(&mut block);
        assert_eq!(
            rc.encrypt(&pt),
            block,
            "registry default key matches reference"
        );
    }
}
