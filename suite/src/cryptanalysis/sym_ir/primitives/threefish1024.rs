//! **ThreeFish-1024** (Ferguson, Lucas, Schneier, Whiting, Bellare,
//! Kohno, Callas, Walker 2008 — the Skein hash's round function;
//! tweakable pure-ARX block cipher) as a [`Primitive`], matching
//! `symmetric::threefish::Threefish1024` exactly (128-byte block,
//! 128-byte key + 16-byte tweak, 80 rounds).
//!
//! The 1024 variant of the pure-ARX structure described in
//! [`super::threefish256`]: `word_bits = 64`, [`Codec::little`]`(64)`,
//! the 144-byte key input = key‖tweak (18 LE words), `Kind::Arx`. Each
//! round: subkey injection every 4 rounds (`AddKey` ×16 from the
//! schedule window), the **eight** `mix` pairs `(v0,v1) (v2,v3) …
//! (v14,v15)` — each `mix(x0,x1,r) = (x0+x1, ROL(x1,r) ⊕ (x0+x1))`, 4
//! Arx ops through the shared temps — then the
//! `PI_1024 = [0,9,2,13,6,11,4,15,10,7,12,3,14,5,8,1]` word
//! permutation (a `Permute` layer; not an involution, so it gets its
//! own layer). The final `s_20` injection is its own round. 161 round
//! entries.
//!
//! **Key schedule** ([`KeySchedule::Nonlinear`], 2304-bit state,
//! word_bits 64). The 144-byte key input is key‖tweak — 18 LE words
//! (`Codec::little(64)`): k0..k15 at registers 0-15, t0/t1 at 16-17.
//! The Skein 1.3 §3.3.2 extensions (`k_16 = C240 ⊕ k_0⊕…⊕k_15`,
//! `t_2 = t_0 ⊕ t_1`) are computed in step 1 (registers 18/19). Each
//! of the 21 steps emits subkey `s_d` into the 1024-bit window
//! (registers 20-35): the rotating 17-word key window `k[(d+i) mod 17]`
//! selections (13 plain copies) plus the two tweak adds, the `+ d`
//! constant, and the last key word. rk0 is the zero dummy;
//! `rk_{j+1} = s_j`.
//!
//! **Parameterization.** The 256/512 variants are parallel structures
//! (the 256 is [`super::threefish256`]; the 512 runs 72 rounds with 4
//! mix pairs and a 9-word key window). Decryption is out of scope, as
//! for every Primitive in this module.

use super::round;
use crate::cryptanalysis::sym_ir::{
    ArxOp, Codec, FeedForward, KeySchedule, Kind, Layer, Primitive,
};
use crate::symmetric::threefish::{C240, PI_1024, R_1024};

/// Key-schedule register indices (word_bits = 64).
mod k {
    /// The loaded key words k0..k15 (registers 0-15).
    pub const KEY: usize = 0;
    /// The loaded tweak words t0, t1 (registers 16-17).
    pub const TWEAK: usize = 16;
    /// The key extension k_16 = C240 ⊕ k_0⊕…⊕k_15 (register 18).
    pub const K16: usize = 18;
    /// The tweak extension t_2 = t_0 ⊕ t_1 (register 19).
    pub const T2: usize = 19;
    /// The 1024-bit subkey window (registers 20-35, bits 1280..2304).
    pub const WIN: usize = 20;
    /// The full schedule state width.
    pub const STATE_BITS: usize = 36 * 64;
}

/// Cipher register indices (word_bits = 64).
mod c {
    /// The block words v0..v15 (registers 0-15).
    pub const V: usize = 0;
    /// The mix-sum temp (register 16).
    pub const T: usize = 16;
    /// The rotated temp (register 17).
    pub const S: usize = 17;
    /// The full cipher state width.
    pub const STATE_BITS: usize = 18 * 64;
}

/// The key register for a 17-word-window index (0-15 → registers 0-15,
/// 16 → the k_16 extension register).
fn k_reg(i: usize) -> usize {
    if i < 16 {
        k::KEY + i
    } else {
        k::K16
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

/// ThreeFish-1024 (128-byte block, 144-byte key‖tweak, 80 rounds) as a
/// [`Primitive`].
pub fn threefish1024() -> Primitive {
    // ── key schedule ────────────────────────────────────────────────
    let mut steps: Vec<Vec<Layer>> = Vec::with_capacity(21);
    for d in 0..21usize {
        let mut ops: Vec<ArxOp> = Vec::with_capacity(48);
        if d == 0 {
            // The Skein extensions: k_16 = C240 ⊕ k_0⊕…⊕k_15 and
            // t_2 = t_0 ⊕ t_1 (the scratch registers start at zero).
            ops.push(ArxOp::XorConst {
                dst: k::K16,
                value: C240,
            });
            for i in 0..16 {
                ops.push(ArxOp::Xor {
                    dst: k::K16,
                    a: k::K16,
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
        // s_d[i] = k[(d+i) mod 17] for i in 0..13.
        for i in 0..13 {
            ops.push(ArxOp::Copy {
                dst: k::WIN + i,
                src: k_reg((d + i) % 17),
            });
        }
        // s_d[13] = k[(d+13) mod 17] + t[d mod 3].
        ops.push(ArxOp::Copy {
            dst: k::WIN + 13,
            src: k_reg((d + 13) % 17),
        });
        ops.push(ArxOp::Add {
            dst: k::WIN + 13,
            a: k::WIN + 13,
            b: t_reg(d % 3),
        });
        // s_d[14] = k[(d+14) mod 17] + t[(d+1) mod 3].
        ops.push(ArxOp::Copy {
            dst: k::WIN + 14,
            src: k_reg((d + 14) % 17),
        });
        ops.push(ArxOp::Add {
            dst: k::WIN + 14,
            a: k::WIN + 14,
            b: t_reg((d + 1) % 3),
        });
        // s_d[15] = k[(d+15) mod 17] + d.
        ops.push(ArxOp::Copy {
            dst: k::WIN + 15,
            src: k_reg((d + 15) % 17),
        });
        ops.push(ArxOp::AddConst {
            dst: k::WIN + 15,
            value: d as u64,
        });
        steps.push(vec![Layer::Arx { word_bits: 64, ops }]);
    }

    // ── cipher rounds ───────────────────────────────────────────────
    // The PI_1024 word permutation (new[i] = old[PI_1024[i]]), identity
    // over the scratch registers.
    let mut perm = vec![0usize; c::STATE_BITS];
    for w in 0..16 {
        for b in 0..64 {
            perm[64 * w + b] = 64 * PI_1024[w] + b;
        }
    }
    for i in 1024..c::STATE_BITS {
        perm[i] = i;
    }

    let mut rounds: Vec<_> = Vec::with_capacity(161);
    for d in 0..80usize {
        let mut ops: Vec<ArxOp> = Vec::with_capacity(40);
        // Subkey injection every 4 rounds.
        if d % 4 == 0 {
            let rk = d / 4 + 1; // rk_{j+1} = s_j
            for i in 0..16 {
                ops.push(ArxOp::AddKey {
                    dst: c::V + i,
                    round_key: rk,
                    word: i,
                });
            }
        }
        // The eight mix pairs with R_1024[d mod 8].
        let r = &R_1024[d % 8];
        for j in 0..8usize {
            let x0 = c::V + 2 * j;
            let x1 = c::V + 2 * j + 1;
            // T = x0 + x1; S = ROL(x1, rot); x1 = S ⊕ T; x0 = T.
            ops.push(ArxOp::Add {
                dst: c::T,
                a: x0,
                b: x1,
            });
            ops.push(ArxOp::Rotl {
                dst: c::S,
                src: x1,
                k: r[j] as usize,
            });
            ops.push(ArxOp::Xor {
                dst: x1,
                a: c::S,
                b: c::T,
            });
            ops.push(ArxOp::Copy { dst: x0, src: c::T });
        }
        rounds.push(round(vec![Layer::Arx { word_bits: 64, ops }]));
        // The PI_1024 word permutation.
        rounds.push(round(vec![Layer::Permute { perm: perm.clone() }]));
    }
    // The final subkey injection (s_20 = rk_21).
    let ops: Vec<ArxOp> = (0..16)
        .map(|i| ArxOp::AddKey {
            dst: c::V + i,
            round_key: 21,
            word: i,
        })
        .collect();
    rounds.push(round(vec![Layer::Arx { word_bits: 64, ops }]));

    Primitive {
        name: "THREEFISH-1024".into(),
        block_bits: 1024,
        key_bits: 144 * 8,
        scratch_bits: c::STATE_BITS - 1024,
        block_codec: Codec::little(64),
        key_codec: Codec::little(64),
        sboxes: vec![],
        rounds,
        key_schedule: KeySchedule::Nonlinear {
            state_bits: k::STATE_BITS,
            steps,
            extract_offset: k::WIN * 64,
            round_key_bits: 1024,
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
    use crate::symmetric::threefish::Threefish1024;

    /// The Skein 1.3 all-zero vector documented in
    /// `symmetric/threefish.rs` (cross-checked there against the Skein
    /// reference and RustCrypto/Crypto++).
    #[test]
    fn threefish1024_known_vector() {
        let p = threefish1024();
        p.validate().expect("primitive validates");
        let key = h(&"0".repeat(288));
        let pt = h(&"0".repeat(256));
        assert_eq!(
            eval(&p, &key, &pt),
            h("f05c3d0a3d05b304f785ddc7d1e036015c8aa76e2f217b06c6e1544c0bc1a90df0accb9473c24e0fd54fea68057f43329cb454761d6df5cf7b2e9b3614fbd5a20b2e4760b40603540d82eabc5482c171c832afbe68406bc39500367a592943fa9a5b4a43286ca3c4cf46104b443143d560a4b230488311df4feef7e1dfe8391e"),
            "Skein 1.3 all-zero vector"
        );
    }

    /// The subkey KAT: the 21 expanded subkeys must equal the
    /// reference's expanded k/t through the Skein 1.3 §3.3.2 formulas.
    #[test]
    fn threefish1024_subkeys_match_reference_schedule() {
        let p = threefish1024();
        let key = h(&"0123456789abcdeffedcba9876543210".repeat(9));
        let k128: &[u8; 128] = key[0..128].try_into().unwrap();
        let t16: &[u8; 16] = key[128..144].try_into().unwrap();
        let tw = Threefish1024::new(k128, t16);
        let rks = expand_key_count(&p, &key, 22);
        assert_eq!(rks.len(), 22, "rk0 dummy + 21 subkeys");
        assert!(
            rks[0].iter().all(|&w| w == 0),
            "round key 0 is the zero dummy"
        );
        for d in 0..21usize {
            let mut want = Vec::with_capacity(16);
            for i in 0..13 {
                want.push(tw.k[(d + i) % 17]);
            }
            want.push(tw.k[(d + 13) % 17].wrapping_add(tw.t[d % 3]));
            want.push(tw.k[(d + 14) % 17].wrapping_add(tw.t[(d + 1) % 3]));
            want.push(tw.k[(d + 15) % 17].wrapping_add(d as u64));
            assert_eq!(rks[1 + d], want, "subkey s_{d}");
        }
    }

    /// Fidelity gate: `RANDOM_PAIRS` seeded random (144-byte key‖tweak,
    /// block) pairs against the reference implementation.
    #[test]
    fn threefish1024_matches_reference_on_random_pairs() {
        let p = threefish1024();
        let mut r = rng(0x5153);
        for i in 0..RANDOM_PAIRS {
            let key = rand_vec(&mut r, 144);
            let pt = rand_vec(&mut r, 128);
            let k128: &[u8; 128] = key[0..128].try_into().unwrap();
            let t16: &[u8; 16] = key[128..144].try_into().unwrap();
            let mut block = [0u8; 128];
            block.copy_from_slice(&pt);
            Threefish1024::new(k128, t16).encrypt(&mut block);
            let got = eval(&p, &key, &pt);
            assert_eq!(got, block, "reference mismatch on pair {i}");
        }
    }

    /// Deterministic spot checks beyond the random loop (fixed keys).
    #[test]
    fn threefish1024_matches_reference_on_fixed_keys() {
        let p = threefish1024();
        for key_hex in [
            "0".repeat(288),
            "f".repeat(288),
            "0123456789abcdeffedcba9876543210".repeat(9),
        ] {
            let key = h(&key_hex);
            for pt_hex in ["0".repeat(256), "f".repeat(256)] {
                let pt = h(&pt_hex);
                let k128: &[u8; 128] = key[0..128].try_into().unwrap();
                let t16: &[u8; 16] = key[128..144].try_into().unwrap();
                let mut block = [0u8; 128];
                block.copy_from_slice(&pt);
                Threefish1024::new(k128, t16).encrypt(&mut block);
                assert_eq!(eval(&p, &key, &pt), block, "pt {pt_hex}");
            }
        }
    }

    /// Structure and registry integration: the registered name resolves,
    /// the metadata matches, and the registry default key encrypts
    /// exactly like the reference implementation.
    #[test]
    fn threefish1024_registry_entry_works() {
        use crate::cryptanalysis::cipher_registry::{primitive_by_name, RegisteredCipher};
        use crate::cryptanalysis::sym_ir::Kind;
        let p = threefish1024();
        assert_eq!(p.name, "THREEFISH-1024");
        assert_eq!(p.block_bytes(), 128);
        assert_eq!(p.key_bytes(), 144, "key‖tweak");
        assert_eq!(p.num_rounds(), 161, "80×2 + the final injection");
        assert_eq!(p.kind, Kind::Arx);
        assert!(p.sboxes.is_empty(), "pure ARX");

        let (rp, key) = primitive_by_name("threefish1024").expect("threefish1024 registered");
        assert_eq!(rp.name, "THREEFISH-1024");
        let rc = RegisteredCipher::from_name("threefish1024").expect("from_name");
        let pt = h(&"0".repeat(256));
        let k128: &[u8; 128] = key[0..128].try_into().unwrap();
        let t16: &[u8; 16] = key[128..144].try_into().unwrap();
        let mut block = [0u8; 128];
        block.copy_from_slice(&pt);
        Threefish1024::new(k128, t16).encrypt(&mut block);
        assert_eq!(
            rc.encrypt(&pt),
            block,
            "registry default key matches reference"
        );
    }
}
