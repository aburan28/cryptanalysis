//! ARIA-128 (KS X 1213 / RFC 5794; Korean national standard) as a
//! [`Primitive`], matching `symmetric::aria::Aria128` exactly.
//!
//! ARIA is the AES-alike of the registry: a 128-bit SPN with byte-wise
//! 8→8 S-boxes, a GF(2) diffusion matrix, and round-key XORs — but with
//! two alternating substitution layers and a nonlinear key schedule.
//!
//! **Round structure** (12 rounds; `encrypt_with_keys`): rounds 0..10
//! are `fo`/`fe` alternating (`fo(D, rk) = A ∘ SL_1(D ⊕ rk)`,
//! `fe(D, rk) = A ∘ SL_2(D ⊕ rk)`), and the final round is
//! `SL_2(D ⊕ ek_11) ⊕ ek_12` — no diffusion. `SL_1` applies
//! `(S1, S2, S1⁻¹, S2⁻¹)` to each group of four bytes (byte `j` takes
//! the table `j mod 4`), `SL_2` applies `(S1⁻¹, S2⁻¹, S1, S2)`.
//!
//! **The strided-S-box problem.** `SboxParallel` applies its copies to
//! *adjacent* fields, but SL's table selection is strided (bytes
//! `j ≡ 0 mod 4` all take `S1`, etc.). The fix is a fixed byte
//! regrouping: `Permute` groups the four tables' bytes into adjacent
//! 4-byte runs (`byte j → position 4·(j mod 4) + j/4`), then four
//! contiguous `SboxParallel` layers (count 4 each), then the inverse
//! `Permute` — six layers per SL, state in the natural byte layout
//! everywhere else.
//!
//! **Diffusion A** — the involutory 16×16 GF(2) matrix of RFC 5794
//! §2.4.3 (each output byte = XOR of seven input bytes — pure byte-wise
//! XOR, no bit mixing) as a 128×128 [`Layer::LinearGf2`], built from the
//! reference's index lists.
//!
//! **Key schedule** (`KeySchedule::Nonlinear`, 768-bit register). For
//! ARIA-128 the 128-bit key *is* `KL` and `KR = 0`, so the register
//! loads `W0 = KL` at bit 0 for free. Layout: `W0` 0..128, `W1`
//! 128..256, `W2` 256..384, `W3` 384..512, working `X` 512..640,
//! extraction window 640..768. Steps 0..2 compute the `fo`/`fe` chain
//! (`W1 = fo(W0, CK1)`, `W2 = fe(W1, CK2) ⊕ W0`, `W3 = fo(W2, CK3) ⊕
//! W1` — each: copy `X ← source`, `XorConst` the CK constant, the SL
//! layers at the X offset, the diffusion matrix restricted to X, and
//! the partner XOR + copy into the W slot); steps 3..15 derive the
//! thirteen encryption keys `ek_j = W_a ⊕ rot(W_b, s)` (128 bit-level
//! `Copy` ops rotate `W_b` into X — `rotl128`/`rotr128` mix bits across
//! byte boundaries, and a `Permute` cannot duplicate the source bits —
//! then the partner XOR and a copy into the window). The loaded
//! register's window is zero, so **rk0..rk3 are zero dummies** and
//! `ek_j = rk_{4+j}` — the cipher references round keys 4..16 (the
//! FEAL/SQUARE/MISTY1 convention).
//!
//! **KATs.** The RFC 5794 appendix vector documented in
//! `symmetric/aria.rs` (key `000102030405060708090a0b0c0d0e0f`, PT
//! `00112233445566778899aabbccddeeff` → CT `d718fbd6ab644c739da95f3be6451778`),
//! a 1000-pair seeded fidelity gate against `Aria128::encrypt_block`,
//! fixed-key spot checks, a round-key KAT against a test-local
//! byte-level reconstruction of the reference schedule (independent of
//! the IR's layer machinery), and the registry integration. ARIA-192/256
//! (14/16 rounds, `KR ≠ 0`) are follow-ups.

use super::{round, sbox_from_u8};
use crate::cryptanalysis::sym_ir::{
    ArxOp, Codec, FeedForward, Gf2Matrix, KeySchedule, Kind, Layer, Primitive, SboxId,
};
use crate::symmetric::aria::{S1, S1_INV, S2, S2_INV};

/// Key-schedule register layout (bits).
mod k {
    pub const W0: usize = 0; // the loaded key
    pub const W1: usize = 128;
    pub const W2: usize = 256;
    pub const W3: usize = 384;
    pub const X: usize = 512; // working field
    pub const WIN: usize = 640; // extraction window
    pub const STATE_BITS: usize = 768;
}

/// The diffusion matrix A's input-byte lists (RFC 5794 §2.4.3, as in
/// `symmetric::aria::diffusion`).
const DIFF: [[usize; 7]; 16] = [
    [3, 4, 6, 8, 9, 13, 14],
    [2, 5, 7, 8, 9, 12, 15],
    [1, 4, 6, 10, 11, 12, 15],
    [0, 5, 7, 10, 11, 13, 14],
    [0, 2, 5, 8, 11, 14, 15],
    [1, 3, 4, 9, 10, 14, 15],
    [0, 2, 7, 9, 10, 12, 13],
    [1, 3, 6, 8, 11, 12, 13],
    [0, 1, 4, 7, 10, 13, 15],
    [0, 1, 5, 6, 11, 12, 14],
    [2, 3, 5, 6, 8, 13, 15],
    [2, 3, 4, 7, 9, 12, 14],
    [1, 2, 6, 7, 9, 11, 12],
    [0, 3, 6, 7, 8, 10, 13],
    [0, 3, 4, 5, 9, 11, 14],
    [1, 2, 4, 5, 8, 10, 15],
];

/// The CK constants (binary expansion of 1/π), RFC 5794 §2.2 — ARIA-128
/// uses `CK[0], CK[1], CK[2]` in order.
const CK: [[u8; 16]; 3] = [
    [
        0x51, 0x7c, 0xc1, 0xb7, 0x27, 0x22, 0x0a, 0x94, 0xfe, 0x13, 0xab, 0xe8, 0xfa, 0x9a, 0x6e,
        0xe0,
    ],
    [
        0x6d, 0xb1, 0x4a, 0xcc, 0x9e, 0x21, 0xc8, 0x20, 0xff, 0x28, 0xb1, 0xd5, 0xef, 0x5d, 0xe2,
        0xb0,
    ],
    [
        0xdb, 0x92, 0x37, 0x1d, 0x21, 0x26, 0xe9, 0x70, 0x03, 0x24, 0x97, 0x75, 0x04, 0xe8, 0xc9,
        0x0e,
    ],
];

/// The ek derivation table: `ek_j = W_{a} ⊕ rotl128(W_{b}, s)` —
/// `(a, b, s)` per `j` (the reference's four-key rotation pattern with
/// `s ∈ {rotr19, rotr31, rotl61}`, and the thirteenth key `w0 ⊕
/// rotl(w1, 31)`).
const EK: [(usize, usize, usize); 13] = [
    (0, 1, 109),
    (1, 2, 109),
    (2, 3, 109),
    (3, 0, 109), // rotr 19
    (0, 1, 97),
    (1, 2, 97),
    (2, 3, 97),
    (3, 0, 97), // rotr 31
    (0, 1, 61),
    (1, 2, 61),
    (2, 3, 61),
    (3, 0, 61), // rotl 61
    (0, 1, 31), // rotl 31 (ARIA-128's thirteenth key)
];

/// One Arx layer with the given ops (word_bits = 8).
fn arx8(ops: Vec<ArxOp>) -> Layer {
    Layer::Arx { word_bits: 8, ops }
}

/// The byte regrouping that makes SL's strided tables contiguous:
/// `Permute` at `[off, off+128)` mapping output byte `p` to input byte
/// `4·(p mod 4) + p/4` (identity outside the window).
fn regroup_perm(off: usize, state_bits: usize) -> Vec<usize> {
    let mut perm = vec![0usize; state_bits];
    for i in 0..state_bits {
        perm[i] = i;
    }
    for p in 0..16 {
        let j = 4 * (p % 4) + p / 4;
        for kb in 0..8 {
            perm[off + 8 * p + kb] = off + 8 * j + kb;
        }
    }
    perm
}

/// The inverse regrouping (output byte `j` receives input byte
/// `4·(j mod 4) + j/4`).
fn unregroup_perm(off: usize, state_bits: usize) -> Vec<usize> {
    let mut perm = vec![0usize; state_bits];
    for i in 0..state_bits {
        perm[i] = i;
    }
    for j in 0..16 {
        let p = 4 * (j % 4) + j / 4;
        for kb in 0..8 {
            perm[off + 8 * j + kb] = off + 8 * p + kb;
        }
    }
    perm
}

/// One substitution layer at `[off, off+128)`: regroup, the four
/// contiguous S-box layers (table ids in order), unregroup. `sl1` =
/// `(S1, S2, S1_INV, S2_INV)`, `sl2` = `(S1_INV, S2_INV, S1, S2)`.
fn sl_layers(off: usize, state_bits: usize, tables: [usize; 4]) -> Vec<Layer> {
    let mut layers = vec![Layer::Permute {
        perm: regroup_perm(off, state_bits),
    }];
    for (t, &id) in tables.iter().enumerate() {
        layers.push(Layer::SboxParallel {
            sbox: SboxId(id),
            width_bits: 8,
            count: 4,
            bit_offset: off + 32 * t,
        });
    }
    layers.push(Layer::Permute {
        perm: unregroup_perm(off, state_bits),
    });
    layers
}

const SL1_TABLES: [usize; 4] = [0, 1, 2, 3]; // S1, S2, S1_INV, S2_INV
const SL2_TABLES: [usize; 4] = [2, 3, 0, 1]; // S1_INV, S2_INV, S1, S2

/// The diffusion matrix A: output byte `r` bit `s` = XOR of input bytes
/// `DIFF[r]` bit `s` (pure byte-wise XOR). For `size == 128` the matrix
/// *is* A; for the schedule register it is the identity outside the X
/// field and A restricted to X.
fn a_matrix(size: usize) -> Gf2Matrix {
    let mut m = Gf2Matrix::zero(size, size);
    if size == 128 {
        for r in 0..16 {
            for &c in &DIFF[r] {
                for s in 0..8 {
                    m.set(8 * r + s, 8 * c + s, true);
                }
            }
        }
    } else {
        for i in 0..size {
            m.set(i, i, true);
        }
        for r in 0..16 {
            for s in 0..8 {
                // Clear the identity bit of the X row (no DIFF[r]
                // contains r, so the A entries below are the whole row).
                m.set(k::X + 8 * r + s, k::X + 8 * r + s, false);
                for &c in &DIFF[r] {
                    m.set(k::X + 8 * r + s, k::X + 8 * c + s, true);
                }
            }
        }
    }
    m
}

/// One Arx layer with the given ops (word_bits = 1).
fn arx1(ops: Vec<ArxOp>) -> Layer {
    Layer::Arx { word_bits: 1, ops }
}

/// `X = rotl128(W_b, n)` as 128 bit-level `Copy` ops (the rotation
/// mixes bits across byte boundaries — `bs ≠ 0` — so whole-word copies
/// won't do, and a `Permute` cannot duplicate the W_b source bits).
/// The reference semantics: `tmp[i] = b[(i + n/8) % 16]`, then
/// `out[i] = (tmp[i] << bs | tmp[(i+1) % 16] >> (8 - bs)) & 0xFF` —
/// in the `Codec::BYTES` convention (byte `i` = bits `8i..8i+8`,
/// LSB-first), output bit `kb` of byte `i` comes from
/// - `kb < bs`: byte `(i + 1 + n/8) % 16`, bit `kb + 8 - bs`;
/// - `kb ≥ bs`: byte `(i + n/8) % 16`, bit `kb - bs`.
fn rotl128_copies(x: usize, wb: usize, n: usize) -> Vec<ArxOp> {
    let bs_byte = n / 8;
    let bs = n % 8;
    let mut ops = Vec::with_capacity(128);
    for i in 0..16 {
        for kb in 0..8 {
            let (src_byte, src_bit) = if bs == 0 {
                ((i + bs_byte) % 16, kb)
            } else if kb < bs {
                ((i + 1 + bs_byte) % 16, kb + 8 - bs)
            } else {
                ((i + bs_byte) % 16, kb - bs)
            };
            ops.push(ArxOp::Copy {
                dst: x + 8 * i + kb,
                src: wb + 8 * src_byte + src_bit,
            });
        }
    }
    ops
}

/// ARIA-128 (128-bit block/key, 12 rounds) as a [`Primitive`].
pub fn aria128() -> Primitive {
    // ── key schedule ────────────────────────────────────────────────
    let a_sched = a_matrix(k::STATE_BITS);
    let mut steps: Vec<Vec<Layer>> = Vec::with_capacity(16);
    // Steps 0..2: the fo/fe chain W1, W2, W3.
    let chain: [(usize, usize, [usize; 4], usize); 3] = [
        (k::W0, 0, SL1_TABLES, k::W1), // W1 = fo(W0, CK0)          (KR = 0)
        (k::W1, 1, SL2_TABLES, k::W2), // W2 = fe(W1, CK1) ⊕ W0
        (k::W2, 2, SL1_TABLES, k::W3), // W3 = fo(W2, CK2) ⊕ W1
    ];
    for (step, &(src, ck, tables, dst)) in chain.iter().enumerate() {
        let mut layers = Vec::with_capacity(9);
        // X = source ⊕ CK (the scratch X is zero only in step 0; the
        // copy makes all three steps uniform).
        let mut ops: Vec<ArxOp> = Vec::with_capacity(32);
        ops.extend((0..16).map(|i| ArxOp::Copy {
            dst: k::X / 8 + i,
            src: src / 8 + i,
        }));
        ops.extend((0..16).map(|i| ArxOp::XorConst {
            dst: k::X / 8 + i,
            value: CK[ck][i] as u64,
        }));
        layers.push(arx8(ops));
        layers.extend(sl_layers(k::X, k::STATE_BITS, tables));
        layers.push(Layer::LinearGf2 {
            matrix: a_sched.clone(),
        });
        // X ⊕= partner (steps 1, 2) and copy X → dst.
        let mut ops: Vec<ArxOp> = Vec::with_capacity(32);
        if step > 0 {
            // The partner: step 1 XORs W0, step 2 XORs W1.
            let partner = if step == 1 { k::W0 } else { k::W1 };
            ops.extend((0..16).map(|i| ArxOp::Xor {
                dst: k::X / 8 + i,
                a: k::X / 8 + i,
                b: partner / 8 + i,
            }));
        }
        ops.extend((0..16).map(|i| ArxOp::Copy {
            dst: dst / 8 + i,
            src: k::X / 8 + i,
        }));
        layers.push(arx8(ops));
        steps.push(layers);
    }
    // Steps 3..15: ek_j = W_a ⊕ rotl128(W_b, s) → window.
    for &(a, b, s) in &EK {
        steps.push(vec![
            arx1(rotl128_copies(k::X, [k::W0, k::W1, k::W2, k::W3][b], s)),
            arx8(
                (0..16)
                    .map(|i| ArxOp::Xor {
                        dst: k::X / 8 + i,
                        a: k::X / 8 + i,
                        b: [k::W0, k::W1, k::W2, k::W3][a] / 8 + i,
                    })
                    .chain((0..16).map(|i| ArxOp::Copy {
                        dst: k::WIN / 8 + i,
                        src: k::X / 8 + i,
                    }))
                    .collect(),
            ),
        ]);
    }

    // ── cipher rounds ───────────────────────────────────────────────
    let a_cipher = a_matrix(128);
    let mut rounds = Vec::with_capacity(12);
    for i in 0..11usize {
        // Rounds 0..10: fo/fe alternating (SL_1 for even i).
        let tables = if i % 2 == 0 { SL1_TABLES } else { SL2_TABLES };
        let mut layers = vec![Layer::AddRoundKey {
            round_key: 4 + i,
            bit_offset: 0,
        }];
        layers.extend(sl_layers(0, 128, tables));
        layers.push(Layer::LinearGf2 {
            matrix: a_cipher.clone(),
        });
        rounds.push(round(layers));
    }
    // Final round: SL_2(D ⊕ ek_11) ⊕ ek_12.
    let mut final_layers = vec![Layer::AddRoundKey {
        round_key: 15,
        bit_offset: 0,
    }];
    final_layers.extend(sl_layers(0, 128, SL2_TABLES));
    final_layers.push(Layer::AddRoundKey {
        round_key: 16,
        bit_offset: 0,
    });
    rounds.push(round(final_layers));

    Primitive {
        name: "ARIA-128".into(),
        block_bits: 128,
        key_bits: 128,
        scratch_bits: 0,
        block_codec: Codec::BYTES,
        key_codec: Codec::BYTES,
        sboxes: vec![
            sbox_from_u8(8, &S1),
            sbox_from_u8(8, &S2),
            sbox_from_u8(8, &S1_INV),
            sbox_from_u8(8, &S2_INV),
        ],
        rounds,
        key_schedule: KeySchedule::Nonlinear {
            state_bits: k::STATE_BITS,
            steps,
            extract_offset: k::WIN,
            round_key_bits: 128,
        },
        feed_forward: FeedForward::None,
        kind: Kind::Spn,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::sym_ir::primitives::testutil::{h, rand_vec, rng, RANDOM_PAIRS};
    use crate::cryptanalysis::sym_ir::{eval, expand_key_count};
    use crate::symmetric::aria::Aria128;

    /// The RFC 5794 appendix vector documented in `symmetric/aria.rs`
    /// (and pinned by its in-file test).
    #[test]
    fn aria128_known_vector() {
        let p = aria128();
        p.validate().expect("primitive validates");
        let key = h("000102030405060708090a0b0c0d0e0f");
        let pt = h("00112233445566778899aabbccddeeff");
        let ct = eval(&p, &key, &pt);
        assert_eq!(
            ct,
            h("d718fbd6ab644c739da95f3be6451778"),
            "ARIA-128 known vector"
        );
    }

    /// Fidelity gate: `RANDOM_PAIRS` seeded random (key, block) pairs
    /// against the reference implementation.
    #[test]
    fn aria128_matches_reference_on_random_pairs() {
        let p = aria128();
        let mut r = rng(0x4A1A);
        for i in 0..RANDOM_PAIRS {
            let key = rand_vec(&mut r, 16);
            let pt = rand_vec(&mut r, 16);
            let k16: &[u8; 16] = key.as_slice().try_into().unwrap();
            let mut block = [0u8; 16];
            block.copy_from_slice(&pt);
            Aria128::new(k16).encrypt_block(&mut block);
            let got = eval(&p, &key, &pt);
            assert_eq!(got, block, "reference mismatch on pair {i}");
        }
    }

    /// Deterministic spot checks beyond the random loop (fixed keys).
    #[test]
    fn aria128_matches_reference_on_fixed_keys() {
        let p = aria128();
        for key_hex in [
            "00000000000000000000000000000000",
            "ffffffffffffffffffffffffffffffff",
            "000102030405060708090a0b0c0d0e0f",
        ] {
            let key = h(key_hex);
            for pt_hex in [
                "00000000000000000000000000000000",
                "ffffffffffffffffffffffffffffffff",
                "00112233445566778899aabbccddeeff",
            ] {
                let pt = h(pt_hex);
                let k16: &[u8; 16] = key.as_slice().try_into().unwrap();
                let mut block = [0u8; 16];
                block.copy_from_slice(&pt);
                Aria128::new(k16).encrypt_block(&mut block);
                assert_eq!(eval(&p, &key, &pt), block, "key {key_hex} pt {pt_hex}");
            }
        }
    }

    /// The round-key KAT: `expand_key_count` must produce, for every
    /// round, exactly the reference's encryption keys — the test-local
    /// reconstruction below is independent of the IR's layer machinery
    /// (byte-level SL/diffusion/rotation + the fo/fe chain).
    #[test]
    fn aria128_round_keys_match_reference_schedule() {
        use crate::symmetric::aria::{key_words, rotl128, rotr128, xor16_3};
        let p = aria128();
        let key = h("000102030405060708090a0b0c0d0e0f");
        let k16: &[u8; 16] = key.as_slice().try_into().unwrap();
        let (w, rounds) = key_words(k16);
        assert_eq!(rounds, 12, "ARIA-128 round count");
        let mut ek_ref: Vec<[u8; 16]> = Vec::new();
        ek_ref.push(xor16_3(&w[0], &rotr128(&w[1], 19)));
        ek_ref.push(xor16_3(&w[1], &rotr128(&w[2], 19)));
        ek_ref.push(xor16_3(&w[2], &rotr128(&w[3], 19)));
        ek_ref.push(xor16_3(&rotr128(&w[0], 19), &w[3]));
        ek_ref.push(xor16_3(&w[0], &rotr128(&w[1], 31)));
        ek_ref.push(xor16_3(&w[1], &rotr128(&w[2], 31)));
        ek_ref.push(xor16_3(&w[2], &rotr128(&w[3], 31)));
        ek_ref.push(xor16_3(&rotr128(&w[0], 31), &w[3]));
        ek_ref.push(xor16_3(&w[0], &rotl128(&w[1], 61)));
        ek_ref.push(xor16_3(&w[1], &rotl128(&w[2], 61)));
        ek_ref.push(xor16_3(&w[2], &rotl128(&w[3], 61)));
        ek_ref.push(xor16_3(&rotl128(&w[0], 61), &w[3]));
        ek_ref.push(xor16_3(&w[0], &rotl128(&w[1], 31)));
        let rks = expand_key_count(&p, &key, 17);
        assert_eq!(rks.len(), 17, "rk0..rk3 dummies + 13 ek");
        for d in 0..4 {
            assert!(
                rks[d].iter().all(|&w| w == 0),
                "round key {d} is a zero dummy"
            );
        }
        for (j, ek) in ek_ref.iter().enumerate() {
            let want = p.key_codec.encode(ek);
            assert_eq!(rks[4 + j], want, "round key {} (= ek[{j}])", 4 + j);
        }
    }

    /// Structure and registry integration: the registered name resolves,
    /// the metadata matches, and the registry default key encrypts
    /// exactly like the reference implementation.
    #[test]
    fn aria128_registry_entry_works() {
        use crate::cryptanalysis::cipher_registry::{primitive_by_name, RegisteredCipher};
        use crate::cryptanalysis::sym_ir::Kind;
        let p = aria128();
        assert_eq!(p.name, "ARIA-128");
        assert_eq!(p.block_bytes(), 16);
        assert_eq!(p.key_bytes(), 16);
        assert_eq!(p.num_rounds(), 12);
        assert_eq!(p.kind, Kind::Spn);
        assert_eq!(p.sboxes.len(), 4);

        let (rp, key) = primitive_by_name("aria128").expect("aria128 registered");
        assert_eq!(rp.name, "ARIA-128");
        let rc = RegisteredCipher::from_name("aria128").expect("from_name");
        let pt = h("00112233445566778899aabbccddeeff");
        let k16: &[u8; 16] = key.as_slice().try_into().unwrap();
        let mut block = [0u8; 16];
        block.copy_from_slice(&pt);
        Aria128::new(k16).encrypt_block(&mut block);
        assert_eq!(
            rc.encrypt(&pt),
            block,
            "registry default key matches reference"
        );
    }
}
