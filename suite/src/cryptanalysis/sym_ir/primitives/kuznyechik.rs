//! Kuznyechik (GOST R 34.12-2015; the Russian national standard) as a
//! [`Primitive`], matching `symmetric::kuznyechik::Kuznyechik` exactly.
//!
//! Kuznyechik is a 128-bit SPN over 16 bytes: 9 rounds of
//! `X[K_i] ∘ L ∘ S` plus a final `X[K_9]`, where `S` is the 16-parallel
//! π S-box and `L` is the LFSR-style linear transform `r^16` over
//! `F_2^128`. It is the cleanest fit in the registry since SQUARE —
//! every layer is native vocabulary.
//!
//! **Cipher rounds.** π is a native square 8→8 table: one
//! [`Layer::SboxParallel`] (width 8, count 16) per round. `L = r^16`
//! is GF(2)-linear (`r`: `s = ⊕ l_i·a_i`, rotate the bytes right,
//! insert `s` — `gmul` is linear in the second argument, the rotation
//! is a permutation), so `L` is a 128×128 [`Layer::LinearGf2`] built by
//! applying `r` sixteen times to each basis bit (column `t` = `L(e_t)`).
//! Ten IR rounds: rounds 1..9 are `[AddRoundKey(i), S, L]`, round 10 is
//! `[AddRoundKey(10)]` — the final key XOR. `Kind::Spn`,
//! `FeedForward::None`, no scratch.
//!
//! **Key schedule** (`KeySchedule::Nonlinear`, 512-bit register: `k1`
//! at 0..128, `k2` at 128..256, temporary `T` at 256..384, extraction
//! window at 384..512). The 256-bit key loads at bit 0, so `k1` =
//! `key[0..16]` and `k2` = `key[16..32]` for free. The reference
//! schedule runs 4 blocks × 8 Feistel-like steps
//! (`T = S(L(k1 ⊕ C_j)) ⊕ k2`, then `k2 = k1`, `k1 = T`, with the 32
//! round constants `C_j = L((j+1)·e_15)`), emitting the round keys
//! `K_0 = k1`, `K_1 = k2` and, after each block `i`, `K_{2+2i} = k1`,
//! `K_{2+2i+1} = k2` (the `k2` of a block is the `k1` from before its
//! last step). The extraction is one window per step, so the schedule
//! is re-phased into ten steps around that constraint: the loaded
//! register's window is zero (**rk0 is the zero dummy**); step 0 loads
//! `K_0`, step 1 `K_1`; then per block one 33-layer step (the eight
//! Feistel sub-steps — each `Copy`+`XorConst` the constant, `S`, the
//! `L` matrix restricted to `T`, and `T ⊕= k2` plus the two swap
//! copies — followed by `window ← k1`) alternating with a one-layer
//! `window ← k2` step. The cipher references round keys 1..10
//! (`K_i = rk_{i+1}` — the FEAL/SQUARE/MISTY1/ARIA convention).
//!
//! **KATs.** The GOST R 34.12-2015 Annex A.1 vector documented in
//! `symmetric/kuznyechik.rs` (key `8899aabb…abcdef`, PT
//! `1122334455667700ffeeddccbbaa9988` → CT
//! `7f679d90bebc24305a468d42b9d4edcd`), a 1000-pair seeded fidelity
//! gate against `Kuznyechik::encrypt_block`, fixed-key spot checks, a
//! round-key KAT against a test-local reconstruction of the reference
//! schedule (the `r`-step reimplemented in the test — pins the `L`
//! matrix build and the re-phased extraction), and the registry
//! integration.

use super::{round, sbox_from_u8};
use crate::cryptanalysis::sym_ir::{
    ArxOp, Codec, FeedForward, Gf2Matrix, KeySchedule, Kind, Layer, Primitive, SboxId,
};
use crate::symmetric::kuznyechik::{gmul, round_constants, L_COEFFS, PI};

/// Key-schedule register layout (bits).
mod k {
    pub const K1: usize = 0; // key[0..16] — the loaded low half
    pub const K2: usize = 128; // key[16..32] — the loaded high half
    pub const T: usize = 256; // Feistel temporary
    pub const WIN: usize = 384; // extraction window
    pub const STATE_BITS: usize = 512;
}

/// One Arx layer with the given ops (word_bits = 8).
fn arx8(ops: Vec<ArxOp>) -> Layer {
    Layer::Arx { word_bits: 8, ops }
}

/// One `r` step on a 16-byte state (the reference's `r`: `s = ⊕ l_i·a_i`
/// over GF(2^8) mod `x^8 + x^7 + x^6 + x + 1`, rotate the bytes right,
/// insert `s` at the front).
fn r_step(block: &mut [u8; 16]) {
    let mut s_val: u8 = 0;
    for i in 0..16 {
        s_val ^= gmul(L_COEFFS[i], block[i]);
    }
    block.rotate_right(1);
    block[0] = s_val;
}

/// `L = r^16` as a 128 × 128 GF(2) matrix: column `t` = `L(e_t)`.
fn l_matrix() -> Gf2Matrix {
    let mut m = Gf2Matrix::zero(128, 128);
    for t in 0..128 {
        let mut v = [0u8; 16];
        v[t / 8] |= 1 << (t % 8);
        for _ in 0..16 {
            r_step(&mut v);
        }
        for (byte, &b) in v.iter().enumerate() {
            for bit in 0..8 {
                if (b >> bit) & 1 == 1 {
                    m.set(8 * byte + bit, t, true);
                }
            }
        }
    }
    m
}

/// `L` restricted to the schedule's temporary field `[T, T+128)`
/// (identity elsewhere) — a 512 × 512 matrix. The T rows are exactly
/// `L` (no identity terms — they would compose as `I + L`).
fn l_matrix_register(l128: &Gf2Matrix) -> Gf2Matrix {
    let mut m = Gf2Matrix::zero(k::STATE_BITS, k::STATE_BITS);
    for i in 0..k::STATE_BITS {
        if !(k::T..k::T + 128).contains(&i) {
            m.set(i, i, true);
        }
    }
    for i in 0..128 {
        for j in 0..128 {
            if l128.get(i, j) {
                m.set(k::T + i, k::T + j, true);
            }
        }
    }
    m
}

/// Kuznyechik (128-bit block, 256-bit key, 10 rounds) as a [`Primitive`].
pub fn kuznyechik() -> Primitive {
    let l128 = l_matrix();
    let l_reg = l_matrix_register(&l128);
    let cs = round_constants();

    // ── key schedule ────────────────────────────────────────────────
    let mut steps: Vec<Vec<Layer>> = Vec::with_capacity(10);
    // Step 0: window ← k1 (rk1 = K_0). Step 1: window ← k2 (rk2 = K_1).
    steps.push(vec![arx8(
        (0..16)
            .map(|i| ArxOp::Copy {
                dst: k::WIN / 8 + i,
                src: k::K1 / 8 + i,
            })
            .collect(),
    )]);
    steps.push(vec![arx8(
        (0..16)
            .map(|i| ArxOp::Copy {
                dst: k::WIN / 8 + i,
                src: k::K2 / 8 + i,
            })
            .collect(),
    )]);
    // Steps 2, 4, 6, 8: block i — eight Feistel sub-steps + window ← k1.
    // Steps 3, 5, 7, 9: window ← k2.
    for i in 0..4usize {
        let mut layers: Vec<Layer> = Vec::with_capacity(33);
        for jj in 0..8usize {
            // Inline the sub-step with the real register matrix.
            let c = &cs[8 * i + jj];
            layers.push(arx8(
                (0..16)
                    .map(|b| ArxOp::Copy {
                        dst: k::T / 8 + b,
                        src: k::K1 / 8 + b,
                    })
                    .chain((0..16).map(|b| ArxOp::XorConst {
                        dst: k::T / 8 + b,
                        value: c[b] as u64,
                    }))
                    .collect(),
            ));
            layers.push(Layer::SboxParallel {
                sbox: SboxId(0),
                width_bits: 8,
                count: 16,
                bit_offset: k::T,
            });
            layers.push(Layer::LinearGf2 {
                matrix: l_reg.clone(),
            });
            layers.push(arx8(
                (0..16)
                    .map(|b| ArxOp::Xor {
                        dst: k::T / 8 + b,
                        a: k::T / 8 + b,
                        b: k::K2 / 8 + b,
                    })
                    .chain((0..16).map(|b| ArxOp::Copy {
                        dst: k::K2 / 8 + b,
                        src: k::K1 / 8 + b,
                    }))
                    .chain((0..16).map(|b| ArxOp::Copy {
                        dst: k::K1 / 8 + b,
                        src: k::T / 8 + b,
                    }))
                    .collect(),
            ));
        }
        layers.push(arx8(
            (0..16)
                .map(|b| ArxOp::Copy {
                    dst: k::WIN / 8 + b,
                    src: k::K1 / 8 + b,
                })
                .collect(),
        ));
        steps.push(layers);
        steps.push(vec![arx8(
            (0..16)
                .map(|b| ArxOp::Copy {
                    dst: k::WIN / 8 + b,
                    src: k::K2 / 8 + b,
                })
                .collect(),
        )]);
    }

    // ── cipher rounds ───────────────────────────────────────────────
    let mut rounds = Vec::with_capacity(10);
    for r in 1..=9usize {
        // Round r: X[K_{r-1}] ∘ S ∘ L — K_{r-1} = rk_r.
        rounds.push(round(vec![
            Layer::AddRoundKey {
                round_key: r,
                bit_offset: 0,
            },
            Layer::SboxParallel {
                sbox: SboxId(0),
                width_bits: 8,
                count: 16,
                bit_offset: 0,
            },
            Layer::LinearGf2 {
                matrix: l128.clone(),
            },
        ]));
    }
    // Round 10: the final X[K_9] — K_9 = rk_10.
    rounds.push(round(vec![Layer::AddRoundKey {
        round_key: 10,
        bit_offset: 0,
    }]));

    Primitive {
        name: "KUZNYECHIK".into(),
        block_bits: 128,
        key_bits: 256,
        scratch_bits: 0,
        block_codec: Codec::BYTES,
        key_codec: Codec::BYTES,
        sboxes: vec![sbox_from_u8(8, &PI)],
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
    use crate::symmetric::kuznyechik::Kuznyechik;

    /// The GOST R 34.12-2015 Annex A.1 vector documented in
    /// `symmetric/kuznyechik.rs` (and pinned by its in-file test).
    #[test]
    fn kuznyechik_known_vector() {
        let p = kuznyechik();
        p.validate().expect("primitive validates");
        let key = h("8899aabbccddeeff0011223344556677fedcba98765432100123456789abcdef");
        let pt = h("1122334455667700ffeeddccbbaa9988");
        let ct = eval(&p, &key, &pt);
        assert_eq!(
            ct,
            h("7f679d90bebc24305a468d42b9d4edcd"),
            "Kuznyechik known vector"
        );
    }

    /// Fidelity gate: `RANDOM_PAIRS` seeded random (key, block) pairs
    /// against the reference implementation.
    #[test]
    fn kuznyechik_matches_reference_on_random_pairs() {
        let p = kuznyechik();
        let mut r = rng(0x4B2A1);
        for i in 0..RANDOM_PAIRS {
            let key = rand_vec(&mut r, 32);
            let pt = rand_vec(&mut r, 16);
            let k32: &[u8; 32] = key.as_slice().try_into().unwrap();
            let mut block = [0u8; 16];
            block.copy_from_slice(&pt);
            Kuznyechik::new(k32).encrypt_block(&mut block);
            let got = eval(&p, &key, &pt);
            assert_eq!(got, block, "reference mismatch on pair {i}");
        }
    }

    /// Deterministic spot checks beyond the random loop (fixed keys).
    #[test]
    fn kuznyechik_matches_reference_on_fixed_keys() {
        let p = kuznyechik();
        for key_hex in [
            "0000000000000000000000000000000000000000000000000000000000000000",
            "ffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff",
            "8899aabbccddeeff0011223344556677fedcba98765432100123456789abcdef",
        ] {
            let key = h(key_hex);
            for pt_hex in [
                "00000000000000000000000000000000",
                "ffffffffffffffffffffffffffffffff",
                "1122334455667700ffeeddccbbaa9988",
            ] {
                let pt = h(pt_hex);
                let k32: &[u8; 32] = key.as_slice().try_into().unwrap();
                let mut block = [0u8; 16];
                block.copy_from_slice(&pt);
                Kuznyechik::new(k32).encrypt_block(&mut block);
                assert_eq!(eval(&p, &key, &pt), block, "key {key_hex} pt {pt_hex}");
            }
        }
    }

    /// The round-key KAT: `expand_key_count` must produce, for every
    /// round, exactly the reference's round keys — the test-local
    /// reconstruction below runs the reference's Feistel chain with the
    /// `r`-step reimplemented here (pinning the `L` matrix build and
    /// the re-phased extraction).
    #[test]
    fn kuznyechik_round_keys_match_reference_schedule() {
        let p = kuznyechik();
        let key = h("8899aabbccddeeff0011223344556677fedcba98765432100123456789abcdef");
        let k32: &[u8; 32] = key.as_slice().try_into().unwrap();
        let cs = round_constants();
        let mut k1: [u8; 16] = k32[0..16].try_into().unwrap();
        let mut k2: [u8; 16] = k32[16..32].try_into().unwrap();
        let mut expected: Vec<[u8; 16]> = Vec::new();
        expected.push(k1);
        expected.push(k2);
        for i in 0..4usize {
            for j in 0..8usize {
                let mut tmp = k1;
                for b in 0..16 {
                    tmp[b] ^= cs[8 * i + j][b];
                }
                for b in tmp.iter_mut() {
                    *b = PI[*b as usize];
                }
                for _ in 0..16 {
                    r_step(&mut tmp);
                }
                for b in 0..16 {
                    tmp[b] ^= k2[b];
                }
                k2 = k1;
                k1 = tmp;
            }
            expected.push(k1);
            expected.push(k2);
        }
        let rks = expand_key_count(&p, &key, 11);
        assert_eq!(rks.len(), 11, "rk0 dummy + 10 round keys");
        assert!(
            rks[0].iter().all(|&w| w == 0),
            "round key 0 is the zero dummy"
        );
        for (i, ek) in expected.iter().enumerate() {
            let want = p.key_codec.encode(ek);
            assert_eq!(rks[1 + i], want, "round key {} (= K_{})", 1 + i, i);
        }
    }

    /// Structure and registry integration: the registered name resolves,
    /// the metadata matches, and the registry default key encrypts
    /// exactly like the reference implementation.
    #[test]
    fn kuznyechik_registry_entry_works() {
        use crate::cryptanalysis::cipher_registry::{primitive_by_name, RegisteredCipher};
        use crate::cryptanalysis::sym_ir::Kind;
        let p = kuznyechik();
        assert_eq!(p.name, "KUZNYECHIK");
        assert_eq!(p.block_bytes(), 16);
        assert_eq!(p.key_bytes(), 32);
        assert_eq!(p.num_rounds(), 10);
        assert_eq!(p.kind, Kind::Spn);
        assert_eq!(p.sboxes.len(), 1);

        let (rp, key) = primitive_by_name("kuznyechik").expect("kuznyechik registered");
        assert_eq!(rp.name, "KUZNYECHIK");
        let rc = RegisteredCipher::from_name("kuznyechik").expect("from_name");
        let pt = h("1122334455667700ffeeddccbbaa9988");
        let k32: &[u8; 32] = key.as_slice().try_into().unwrap();
        let mut block = [0u8; 16];
        block.copy_from_slice(&pt);
        Kuznyechik::new(k32).encrypt_block(&mut block);
        assert_eq!(
            rc.encrypt(&pt),
            block,
            "registry default key matches reference"
        );
    }
}
