//! SEED (KISA 1998; TTAS.KO-12.0004 / RFC 4269) as a [`Primitive`],
//! matching `symmetric::seed::Seed` exactly.
//!
//! SEED is the Korean 128-bit balanced Feistel: 16 rounds over two
//! 64-bit halves, with the round function
//!
//! ```text
//! F(R0, R1, k0, k1):  c = R0 ⊕ k0;  d = R1 ⊕ k1;  then
//!     d ⊕= c;  d = g(d);  c ⊞= d;  c = g(c);  d ⊞= c;  d = g(d);  c ⊞= d
//! ```
//!
//! built from `G` — and `G` is where the registry's expressibility
//! question lived: the reference's four S-box tables `SS0..SS3` are
//! **8→32** (a byte in, a 32-bit spread out), which the square-only
//! `SboxParallel` cannot take. But the SS tables are *constructed*, not
//! arbitrary: `SS0 = spread₀∘S1`, `SS1 = spread₁∘S2`, `SS2 =
//! spread₂∘S1`, `SS3 = spread₃∘S2`, where each spread maps the masked
//! S-box result across the four output bytes — mask `mi` of input byte
//! `ib` lands at byte position `(mi − ib) mod 4`. So
//!
//! ```text
//! G(x) = spread₀(S1[b0]) ⊕ spread₁(S2[b1]) ⊕ spread₂(S1[b2]) ⊕ spread₃(S2[b3])
//! ```
//!
//! is four square 8→8 `SboxParallel` layers (S1/S2/S1/S2 on the four
//! bytes, writing in place) followed by ONE 32×32 GF(2)-linear
//! [`Layer::LinearGf2`] — the composite spread map, embedded per window
//! (identity outside it). Five layers per G, no IR extension.
//!
//! **Cipher layout** (`Codec::big(32)`: word bit `t` = state bit `t`;
//! state 256 bits = block 0..128 + scratch 128..256, registers at
//! word_bits 32): `L0, L1, R0, R1` at 0..4; the F temporaries `c, d`
//! at 4, 5; `s0, s1` at 6, 7. Each round (20 layers): the F setup
//! (`c = R0 ⊕ k0`, `d = R1 ⊕ k1`, `d ⊞= ...` — `XorKey` against the
//! 64-bit round-key words 0/1), then the reference chain
//! `d = g(d); c ⊞= d; c = g(c); d ⊞= d...` — precisely: `d ^= c`,
//! `d = g(d)`, `c += d`, `c = g(c)`, `d += c`, `d = g(d)`, `c += d`
//! (mod-2^32 `Add`), and the Feistel combine (save old R, `new R = old
//! L ⊕ (c, d)`, `new L = old R`). Sixteen rounds, then the output
//! `Permute` swapping the two 64-bit block halves (`C = (R, L)`).
//!
//! **Key schedule** (`KeySchedule::Nonlinear`, 288-bit register: the
//! key halves `a, b, c, d` at 0..128 — the 128-bit key loads as four
//! big-endian words for free; working `t0, t1, t2` at 128..224; the
//! 64-bit extraction window at 224..288 holding the subkey pair).
//! Sixteen steps, each: `t0 = g(a + c − KC[i])` (`Add` + `AddConst` of
//! the two's-complement constant), `t1 = g(b − d + KC[i])` — the
//! register subtraction via the two's-complement identity `−d = (~d) +
//! 1` (`XorConst 0xFFFFFFFF` + `AddConst 1`; `ArxOp` has no Sub/Neg) —
//! the window copy, and the state rotation (`(a, b)` rotate-right-8 for
//! even `i`, `(c, d)` rotate-left-8 for odd `i`, each a `Permute` bit
//! permutation). The loaded register's window is zero, so **rk0 is the
//! zero dummy** and round `i` references round key `i + 1` (words 0/1 =
//! the subkey pair — the FEAL/SQUARE/MISTY1/ARIA/Kuznyechik/HIGHT
//! convention).
//!
//! **KATs.** The two RFC 4269 Appendix B vectors documented in
//! `symmetric/seed.rs`, a 1000-pair seeded fidelity gate against
//! `Seed::encrypt_block`, fixed-key spot checks, a round-key KAT
//! against a test-local reconstruction of the schedule (the `g`
//! reimplemented from the raw tables — pinning the spread-matrix
//! build), and the registry integration.

use super::{round, sbox_from_u8};
use crate::cryptanalysis::sym_ir::{
    ArxOp, Codec, FeedForward, Gf2Matrix, KeySchedule, Kind, Layer, Primitive, SboxId,
};
use crate::symmetric::seed::{KC, M0, M1, M2, M3, S1_TABLE, S2_TABLE};

/// Cipher register indices (word_bits = 32).
mod c {
    pub const L0: usize = 0;
    pub const L1: usize = 1;
    pub const R0: usize = 2;
    pub const R1: usize = 3;
    pub const FC: usize = 4; // F temporary c
    pub const FD: usize = 5; // F temporary d
    pub const S0: usize = 6; // Feistel save
    pub const S1: usize = 7;
    pub const STATE_BITS: usize = 256;
}

/// Key-schedule register indices (word_bits = 32).
mod k {
    pub const A: usize = 0;
    pub const B: usize = 1;
    pub const CC: usize = 2;
    pub const D: usize = 3;
    pub const T0: usize = 4;
    pub const T1: usize = 5;
    pub const T2: usize = 6;
    pub const WIN: usize = 7; // 64-bit window (two words)
    pub const STATE_BITS: usize = 288;
}

/// The four masks, in `mi` order.
const MASKS: [u8; 4] = [M0, M1, M2, M3];

/// One Arx layer with the given ops (word_bits = 32).
fn arx32(ops: Vec<ArxOp>) -> Layer {
    Layer::Arx { word_bits: 32, ops }
}

/// The 32 × 32 composite spread map: input bit `8·ib + m` (byte `ib`
/// of the post-S-box window) feeds output bit `8·pos + m`, where mask
/// `mi` (holding bit `m`) lands at byte position `pos = (mi − ib) mod 4`.
fn spread_matrix() -> Gf2Matrix {
    let mut m = Gf2Matrix::zero(32, 32);
    for ib in 0..4 {
        for (mi, &mask) in MASKS.iter().enumerate() {
            let pos = (mi + 4 - ib) % 4;
            for bit in 0..8 {
                if mask >> bit & 1 == 1 {
                    m.set(8 * pos + bit, 8 * ib + bit, true);
                }
            }
        }
    }
    m
}

/// The spread matrix embedded in a `state_bits`-square register matrix
/// at window offset `off` (identity outside the window — the window
/// rows carry exactly the spread map, no identity terms, which would
/// compose as `I + spread`).
fn spread_matrix_reg(off: usize, state_bits: usize) -> Gf2Matrix {
    let mut m = Gf2Matrix::zero(state_bits, state_bits);
    for i in 0..state_bits {
        if !(off..off + 32).contains(&i) {
            m.set(i, i, true);
        }
    }
    let s = spread_matrix();
    for i in 0..32 {
        for j in 0..32 {
            if s.get(i, j) {
                m.set(off + i, off + j, true);
            }
        }
    }
    m
}

/// The G network on window `[off, off+32)`: S1/S2/S1/S2 on the four
/// bytes (in place), then the composite spread — five layers.
fn g_layers(off: usize, state_bits: usize) -> Vec<Layer> {
    let s1 = |o: usize| Layer::SboxParallel {
        sbox: SboxId(0),
        width_bits: 8,
        count: 1,
        bit_offset: o,
    };
    let s2 = |o: usize| Layer::SboxParallel {
        sbox: SboxId(1),
        width_bits: 8,
        count: 1,
        bit_offset: o,
    };
    vec![
        s1(off),
        s2(off + 8),
        s1(off + 16),
        s2(off + 24),
        Layer::LinearGf2 {
            matrix: spread_matrix_reg(off, state_bits),
        },
    ]
}

/// SEED (128-bit block/key, 16 rounds) as a [`Primitive`].
pub fn seed() -> Primitive {
    // ── key schedule ────────────────────────────────────────────────
    let mut steps: Vec<Vec<Layer>> = Vec::with_capacity(16);
    for i in 0..16usize {
        let neg_kc = (KC[i] as i64).wrapping_neg() as u32 as u64;
        let mut layers: Vec<Layer> = Vec::with_capacity(14);
        // t0 = a + c − KC[i]
        layers.push(arx32(vec![
            ArxOp::Add {
                dst: k::T0,
                a: k::A,
                b: k::CC,
            },
            ArxOp::AddConst {
                dst: k::T0,
                value: neg_kc,
            },
        ]));
        layers.extend(g_layers(k::T0 * 32, k::STATE_BITS));
        // t1 = b − d + KC[i]   (−d = (~d) + 1)
        layers.push(arx32(vec![
            ArxOp::Copy {
                dst: k::T2,
                src: k::D,
            },
            ArxOp::XorConst {
                dst: k::T2,
                value: 0xFFFF_FFFF,
            },
            ArxOp::AddConst {
                dst: k::T2,
                value: 1,
            },
            ArxOp::Add {
                dst: k::T1,
                a: k::B,
                b: k::T2,
            },
            ArxOp::AddConst {
                dst: k::T1,
                value: KC[i] as u64,
            },
        ]));
        layers.extend(g_layers(k::T1 * 32, k::STATE_BITS));
        // window ← (t0, t1)
        layers.push(arx32(vec![
            ArxOp::Copy {
                dst: k::WIN,
                src: k::T0,
            },
            ArxOp::Copy {
                dst: k::WIN + 1,
                src: k::T1,
            },
        ]));
        // Rotate (a, b) right by 8 (even i) / (c, d) left by 8 (odd i).
        let mut perm = vec![0usize; k::STATE_BITS];
        for j in 0..k::STATE_BITS {
            perm[j] = j;
        }
        if i % 2 == 0 {
            for j in 0..64 {
                perm[j] = (j + 8) % 64;
            }
        } else {
            for j in 0..64 {
                perm[64 + j] = 64 + (j + 56) % 64;
            }
        }
        layers.push(Layer::Permute { perm });
        steps.push(layers);
    }

    // ── cipher rounds ───────────────────────────────────────────────
    let mut rounds = Vec::with_capacity(17);
    for i in 0..16usize {
        let rk = i + 1;
        let mut layers: Vec<Layer> = Vec::with_capacity(20);
        // c = R0 ⊕ k0; d = R1 ⊕ k1; d ⊞= ... d ^= c
        layers.push(arx32(vec![
            ArxOp::Copy {
                dst: c::FC,
                src: c::R0,
            },
            ArxOp::XorKey {
                dst: c::FC,
                round_key: rk,
                word: 0,
            },
            ArxOp::Copy {
                dst: c::FD,
                src: c::R1,
            },
            ArxOp::XorKey {
                dst: c::FD,
                round_key: rk,
                word: 1,
            },
            ArxOp::Xor {
                dst: c::FD,
                a: c::FD,
                b: c::FC,
            },
        ]));
        // d = g(d); c += d; c = g(c); d += c; d = g(d); c += d
        layers.extend(g_layers(c::FD * 32, c::STATE_BITS));
        layers.push(arx32(vec![ArxOp::Add {
            dst: c::FC,
            a: c::FC,
            b: c::FD,
        }]));
        layers.extend(g_layers(c::FC * 32, c::STATE_BITS));
        layers.push(arx32(vec![ArxOp::Add {
            dst: c::FD,
            a: c::FD,
            b: c::FC,
        }]));
        layers.extend(g_layers(c::FD * 32, c::STATE_BITS));
        layers.push(arx32(vec![ArxOp::Add {
            dst: c::FC,
            a: c::FC,
            b: c::FD,
        }]));
        // Feistel: save old R; new R = old L ⊕ (c, d); new L = old R.
        layers.push(arx32(vec![
            ArxOp::Copy {
                dst: c::S0,
                src: c::R0,
            },
            ArxOp::Copy {
                dst: c::S1,
                src: c::R1,
            },
            ArxOp::Xor {
                dst: c::R0,
                a: c::L0,
                b: c::FC,
            },
            ArxOp::Xor {
                dst: c::R1,
                a: c::L1,
                b: c::FD,
            },
            ArxOp::Copy {
                dst: c::L0,
                src: c::S0,
            },
            ArxOp::Copy {
                dst: c::L1,
                src: c::S1,
            },
        ]));
        rounds.push(round(layers));
    }
    // The output: C = (R, L) — swap the two 64-bit block halves.
    let mut perm = vec![0usize; c::STATE_BITS];
    for i in 0..64 {
        perm[i] = 64 + i;
        perm[64 + i] = i;
    }
    for i in 128..c::STATE_BITS {
        perm[i] = i;
    }
    rounds.push(round(vec![Layer::Permute { perm }]));

    Primitive {
        name: "SEED".into(),
        block_bits: 128,
        key_bits: 128,
        scratch_bits: 128,
        block_codec: Codec::big(32),
        key_codec: Codec::big(32),
        sboxes: vec![sbox_from_u8(8, &S1_TABLE), sbox_from_u8(8, &S2_TABLE)],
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
    use crate::symmetric::seed::Seed;

    /// The RFC 4269 Appendix B vector #1 documented in
    /// `symmetric/seed.rs` (zero key, sequential PT).
    #[test]
    fn seed_known_vector_1() {
        let p = seed();
        p.validate().expect("primitive validates");
        let key = h("00000000000000000000000000000000");
        let pt = h("000102030405060708090a0b0c0d0e0f");
        let ct = eval(&p, &key, &pt);
        assert_eq!(
            ct,
            h("5ebac6e0054e166819aff1cc6d346cdb"),
            "SEED known vector 1"
        );
    }

    /// The RFC 4269 Appendix B vector #2 (sequential key, zero PT).
    #[test]
    fn seed_known_vector_2() {
        let p = seed();
        let key = h("000102030405060708090a0b0c0d0e0f");
        let pt = h("00000000000000000000000000000000");
        let ct = eval(&p, &key, &pt);
        assert_eq!(
            ct,
            h("c11f22f20140505084483597e4370f43"),
            "SEED known vector 2"
        );
    }

    /// Fidelity gate: `RANDOM_PAIRS` seeded random (key, block) pairs
    /// against the reference implementation.
    #[test]
    fn seed_matches_reference_on_random_pairs() {
        let p = seed();
        let mut r = rng(0x5EED);
        for i in 0..RANDOM_PAIRS {
            let key = rand_vec(&mut r, 16);
            let pt = rand_vec(&mut r, 16);
            let k16: &[u8; 16] = key.as_slice().try_into().unwrap();
            let mut block = [0u8; 16];
            block.copy_from_slice(&pt);
            Seed::new(k16).encrypt_block(&mut block);
            let got = eval(&p, &key, &pt);
            assert_eq!(got, block, "reference mismatch on pair {i}");
        }
    }

    /// Deterministic spot checks beyond the random loop (fixed keys).
    #[test]
    fn seed_matches_reference_on_fixed_keys() {
        let p = seed();
        for key_hex in [
            "00000000000000000000000000000000",
            "ffffffffffffffffffffffffffffffff",
            "000102030405060708090a0b0c0d0e0f",
        ] {
            let key = h(key_hex);
            for pt_hex in [
                "00000000000000000000000000000000",
                "ffffffffffffffffffffffffffffffff",
                "000102030405060708090a0b0c0d0e0f",
            ] {
                let pt = h(pt_hex);
                let k16: &[u8; 16] = key.as_slice().try_into().unwrap();
                let mut block = [0u8; 16];
                block.copy_from_slice(&pt);
                Seed::new(k16).encrypt_block(&mut block);
                assert_eq!(eval(&p, &key, &pt), block, "key {key_hex} pt {pt_hex}");
            }
        }
    }

    /// The round-key KAT: `expand_key_count` must produce, for every
    /// round, exactly the reference's subkey pair — the test-local
    /// reconstruction below runs the reference's schedule with `g`
    /// reimplemented from the raw tables (pinning the spread-matrix
    /// build and the rotation permutes).
    #[test]
    fn seed_round_keys_match_reference_schedule() {
        fn g_ref(x: u32) -> u32 {
            let masks = [M0, M1, M2, M3];
            let b = [
                (x & 0xff) as u8,
                ((x >> 8) & 0xff) as u8,
                ((x >> 16) & 0xff) as u8,
                ((x >> 24) & 0xff) as u8,
            ];
            let s = [
                S1_TABLE[b[0] as usize],
                S2_TABLE[b[1] as usize],
                S1_TABLE[b[2] as usize],
                S2_TABLE[b[3] as usize],
            ];
            let mut out = 0u32;
            for ib in 0..4 {
                for (mi, &mask) in masks.iter().enumerate() {
                    let pos = (mi + 4 - ib) % 4;
                    for bit in 0..8 {
                        if mask >> bit & 1 == 1 && s[ib] >> bit & 1 == 1 {
                            out ^= 1u32 << (8 * pos + bit);
                        }
                    }
                }
            }
            out
        }
        let p = seed();
        let key = h("000102030405060708090a0b0c0d0e0f");
        let mut a = u32::from_be_bytes(key[0..4].try_into().unwrap());
        let mut b = u32::from_be_bytes(key[4..8].try_into().unwrap());
        let mut cc = u32::from_be_bytes(key[8..12].try_into().unwrap());
        let mut d = u32::from_be_bytes(key[12..16].try_into().unwrap());
        let rks = expand_key_count(&p, &key, 17);
        assert_eq!(rks.len(), 17, "rk0 dummy + 16 subkey pairs");
        assert!(
            rks[0].iter().all(|&w| w == 0),
            "round key 0 is the zero dummy"
        );
        for i in 0..16usize {
            let t0 = g_ref(a.wrapping_add(cc).wrapping_sub(KC[i]));
            let t1 = g_ref(b.wrapping_sub(d).wrapping_add(KC[i]));
            let want = vec![t0 as u64 | ((t1 as u64) << 32)];
            assert_eq!(rks[1 + i], want, "round key {} (subkey pair {i})", 1 + i);
            if i % 2 == 0 {
                // (a, b) rotate right by 8 as a 64-bit unit.
                let ab = ((a as u64) << 32) | (b as u64);
                let ab = ab.rotate_right(8);
                a = (ab >> 32) as u32;
                b = ab as u32;
            } else {
                // (c, d) rotate left by 8 as a 64-bit unit.
                let cd = ((cc as u64) << 32) | (d as u64);
                let cd = cd.rotate_left(8);
                cc = (cd >> 32) as u32;
                d = cd as u32;
            }
        }
    }

    /// Structure and registry integration: the registered name resolves,
    /// the metadata matches, and the registry default key encrypts
    /// exactly like the reference implementation.
    #[test]
    fn seed_registry_entry_works() {
        use crate::cryptanalysis::cipher_registry::{primitive_by_name, RegisteredCipher};
        use crate::cryptanalysis::sym_ir::Kind;
        let p = seed();
        assert_eq!(p.name, "SEED");
        assert_eq!(p.block_bytes(), 16);
        assert_eq!(p.key_bytes(), 16);
        assert_eq!(p.num_rounds(), 17, "16 Feistel rounds + the output swap");
        assert_eq!(p.kind, Kind::Feistel);
        assert_eq!(p.sboxes.len(), 2);

        let (rp, key) = primitive_by_name("seed").expect("seed registered");
        assert_eq!(rp.name, "SEED");
        let rc = RegisteredCipher::from_name("seed").expect("from_name");
        let pt = h("000102030405060708090a0b0c0d0e0f");
        let k16: &[u8; 16] = key.as_slice().try_into().unwrap();
        let mut block = [0u8; 16];
        block.copy_from_slice(&pt);
        Seed::new(k16).encrypt_block(&mut block);
        assert_eq!(
            rc.encrypt(&pt),
            block,
            "registry default key matches reference"
        );
    }
}
