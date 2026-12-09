//! HIGHT (Hong et al., CHES 2006; ISO/IEC 18033-3) as a [`Primitive`],
//! matching `symmetric::hight::Hight` exactly.
//!
//! HIGHT is the Korean lightweight 64-bit cipher: a 32-round
//! "8-branch unbalanced Feistel" over eight state bytes — each round
//! copies four positions and updates the other four through the
//! rotation-XOR mixers
//!
//! ```text
//! F₀(x) = ROL(x,1) ⊕ ROL(x,2) ⊕ ROL(x,7)
//! F₁(x) = ROL(x,3) ⊕ ROL(x,4) ⊕ ROL(x,6)
//! ```
//!
//! with mod-2^8 addition — **no S-boxes at all**, the quickest remaining
//! fit in the registry. The KISA reference expresses each round's byte
//! rotation as an index permutation (`PERMS[round_idx]`, period 8:
//! `perm[r][t] = (7 - r - t) mod 8`); in the IR the permutation is
//! compile-time, so the round's reads (`p1, p3, p5, p7`) and writes
//! (`p0, p2, p4, p6`) are disjoint register indices — the whole round
//! is one 28-op Arx layer with two scratch registers, no temporaries.
//!
//! **Round keys.** Round `k` consumes `SK[4k..4k+4]`, where
//! `SK[16i + j] = key[(j - i) mod 8] + DELTA[16i + j]` and
//! `SK[16i + j + 8] = key[((j - i) mod 8) + 8] + DELTA[16i + j + 8]`
//! (mod-2^8). The schedule is therefore
//! [`KeySchedule::Nonlinear`] on a 160-bit register (the 128-bit master
//! key at bit 0, a 32-bit extraction window at 128..160) with 34
//! one-layer steps: step 0 loads the pre-whitening keys
//! `WK[0..4] = key[12..16]`; steps 1..32 load the SK groups (source key
//! byte + `XorConst`-free `AddConst` of the DELTA constant — mod-2^8
//! addition is `ArxOp::AddConst` on a copy); step 33 loads the output
//! whitening keys `WK[4..8] = key[0..4]`. The loaded register's window
//! is zero, so **rk0 is the zero dummy**; the cipher references
//! round_key 1 (pre-whitening), `k + 2` (round `k`), and 34 (output
//! whitening) — the FEAL/SQUARE/MISTY1/ARIA/Kuznyechik convention.
//!
//! **Whitening.** Pre-whitening mixes `WK[0..4]` into bytes 0, 2, 4, 6
//! as add/xor/add/xor (`ArxOp::AddKey`/`XorKey` against the round-key
//! words); the output stage is a rotate `Permute` (block byte `j` ←
//! state byte `(j+1) mod 8`) plus the same add/xor/add/xor whitening
//! with `WK[4..8]`. 33 IR rounds: round 1 = pre-whitening + round 0;
//! rounds 2..32 = rounds 1..31; round 33 = the output stage. `Kind::
//! Feistel`, `FeedForward::None`, scratch = the two F-mixer registers.
//!
//! **KATs.** The KISA/Crypto++ vectors documented in
//! `symmetric/hight.rs` — the reference records the KISA-published
//! vectors as the authority (the paper vector disagrees with both the
//! KISA C source and Crypto++) — a 1000-pair seeded fidelity gate
//! against `Hight::encrypt_block`, fixed-key spot checks, a round-key
//! KAT against a test-local reconstruction of the WK/SK derivation, and
//! the registry integration.

use super::round;
use crate::cryptanalysis::sym_ir::{
    ArxOp, Codec, FeedForward, KeySchedule, Kind, Layer, Primitive,
};
use crate::symmetric::hight::DELTA;

/// Cipher scratch register indices (word_bits = 8).
mod c {
    pub const T1: usize = 8; // F-mixer temporary
    pub const T2: usize = 9;
}

/// Key-schedule register layout (bits).
mod k {
    pub const WIN: usize = 128; // 32-bit extraction window (regs 16..20)
    pub const STATE_BITS: usize = 160;
}

/// One Arx layer with the given ops (word_bits = 8).
fn arx8(ops: Vec<ArxOp>) -> Layer {
    Layer::Arx { word_bits: 8, ops }
}

/// The KISA `PERMS` table: `PERMS[r][t] = (7 - r - t) mod 8` for
/// `r = round_idx mod 8` (the table has period 8 over the 32 rounds).
fn perms(round_idx: usize) -> [usize; 8] {
    let r = round_idx % 8;
    std::array::from_fn(|t| (7 + 8 - r + 8 - t) % 8)
}

/// The F-mixer ops for `f0`/`f1` on source register `src` into the
/// temporaries, then the round-key combine and the target update.
/// `which`: 0 = f0 (ROL 1, 2, 7 — combined with the round key by
/// `AddKey`), 1 = f1 (ROL 3, 4, 6 — `XorKey`); `rk` is the round's
/// round-key index, `rk_word` the SK byte within it; `add`: the target
/// update is `+=` (f1 updates) or `^=` (f0 updates).
fn mixer_ops(
    src: usize,
    which: u32,
    rk: usize,
    rk_word: usize,
    target: usize,
    add: bool,
) -> Vec<ArxOp> {
    let rots: [usize; 3] = if which == 0 { [1, 2, 7] } else { [3, 4, 6] };
    let mut ops = vec![
        ArxOp::Rotl {
            dst: c::T1,
            src,
            k: rots[0],
        },
        ArxOp::Rotl {
            dst: c::T2,
            src,
            k: rots[1],
        },
        ArxOp::Xor {
            dst: c::T1,
            a: c::T1,
            b: c::T2,
        },
        ArxOp::Rotl {
            dst: c::T2,
            src,
            k: rots[2],
        },
        ArxOp::Xor {
            dst: c::T1,
            a: c::T1,
            b: c::T2,
        },
    ];
    if which == 0 {
        ops.push(ArxOp::AddKey {
            dst: c::T1,
            round_key: rk,
            word: rk_word,
        });
    } else {
        ops.push(ArxOp::XorKey {
            dst: c::T1,
            round_key: rk,
            word: rk_word,
        });
    }
    if add {
        ops.push(ArxOp::Add {
            dst: target,
            a: target,
            b: c::T1,
        });
    } else {
        ops.push(ArxOp::Xor {
            dst: target,
            a: target,
            b: c::T1,
        });
    }
    ops
}

/// HIGHT (64-bit block, 128-bit key, 32 rounds) as a [`Primitive`].
pub fn hight() -> Primitive {
    // ── key schedule ────────────────────────────────────────────────
    let mut steps: Vec<Vec<Layer>> = Vec::with_capacity(34);
    // Step 0: window ← WK[0..4] = key[12..16].
    steps.push(vec![arx8(
        (0..4)
            .map(|j| ArxOp::Copy {
                dst: k::WIN / 8 + j,
                src: 12 + j,
            })
            .collect(),
    )]);
    // Steps 1..32: window ← SK group (k-1): SK[4m + j] =
    // key[(src index)] + DELTA[4m + j].
    for m in 0..32usize {
        let mut ops = Vec::with_capacity(8);
        for j in 0..4usize {
            let sk_idx = 4 * m + j;
            let i = sk_idx / 16;
            let jj = sk_idx % 16;
            let src = if jj < 8 {
                (jj + 8 - i) % 8
            } else {
                ((jj - 8 + 8 - i) % 8) + 8
            };
            ops.push(ArxOp::Copy {
                dst: k::WIN / 8 + j,
                src,
            });
            ops.push(ArxOp::AddConst {
                dst: k::WIN / 8 + j,
                value: DELTA[sk_idx] as u64,
            });
        }
        steps.push(vec![arx8(ops)]);
    }
    // Step 33: window ← WK[4..8] = key[0..4].
    steps.push(vec![arx8(
        (0..4)
            .map(|j| ArxOp::Copy {
                dst: k::WIN / 8 + j,
                src: j,
            })
            .collect(),
    )]);

    // ── cipher rounds ───────────────────────────────────────────────
    let mut rounds = Vec::with_capacity(33);
    for round_idx in 0..32usize {
        let p = perms(round_idx);
        let rk = round_idx + 2;
        // The round's four updates (reads p1,p3,p5,p7; writes p0,p2,p4,p6
        // — disjoint, so one layer suffices). Round 0's layer opens with
        // the pre-whitening (rk1 = WK[0..4]).
        let mut ops: Vec<ArxOp> = Vec::with_capacity(32);
        if round_idx == 0 {
            ops.extend(vec![
                ArxOp::AddKey {
                    dst: 0,
                    round_key: 1,
                    word: 0,
                },
                ArxOp::XorKey {
                    dst: 2,
                    round_key: 1,
                    word: 1,
                },
                ArxOp::AddKey {
                    dst: 4,
                    round_key: 1,
                    word: 2,
                },
                ArxOp::XorKey {
                    dst: 6,
                    round_key: 1,
                    word: 3,
                },
            ]);
        }
        // xx[i0] ^= f0(xx[i1]) + sk[base+3]
        ops.extend(mixer_ops(p[1], 0, rk, 3, p[0], false));
        // xx[i2] = xx[i2] + (f1(xx[i3]) ^ sk[base+2])
        ops.extend(mixer_ops(p[3], 1, rk, 2, p[2], true));
        // xx[i4] ^= f0(xx[i5]) + sk[base+1]
        ops.extend(mixer_ops(p[5], 0, rk, 1, p[4], false));
        // xx[i6] = xx[i6] + (f1(xx[i7]) ^ sk[base])
        ops.extend(mixer_ops(p[7], 1, rk, 0, p[6], true));
        rounds.push(round(vec![arx8(ops)]));
    }
    // Round 33: the output stage — rotate (block byte j ← state byte
    // (j+1) mod 8) + whitening with WK[4..8] (rk34). The permute is a
    // bijection on the whole state (scratch identity).
    let mut perm = vec![0usize; 64 + 16];
    for j in 0..8 {
        for kb in 0..8 {
            perm[8 * j + kb] = 8 * ((j + 1) % 8) + kb;
        }
    }
    for i in 64..perm.len() {
        perm[i] = i;
    }
    rounds.push(round(vec![
        Layer::Permute { perm },
        arx8(vec![
            ArxOp::AddKey {
                dst: 0,
                round_key: 34,
                word: 0,
            },
            ArxOp::XorKey {
                dst: 2,
                round_key: 34,
                word: 1,
            },
            ArxOp::AddKey {
                dst: 4,
                round_key: 34,
                word: 2,
            },
            ArxOp::XorKey {
                dst: 6,
                round_key: 34,
                word: 3,
            },
        ]),
    ]));

    Primitive {
        name: "HIGHT".into(),
        block_bits: 64,
        key_bits: 128,
        scratch_bits: 16,
        block_codec: Codec::BYTES,
        key_codec: Codec::BYTES,
        sboxes: Vec::new(),
        rounds,
        key_schedule: KeySchedule::Nonlinear {
            state_bits: k::STATE_BITS,
            steps,
            extract_offset: k::WIN,
            round_key_bits: 32,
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
    use crate::symmetric::hight::Hight;

    /// The KISA-published vector 1 documented in `symmetric/hight.rs`
    /// (the reference records KISA as the authority — the paper vector
    /// disagrees with the KISA C source and Crypto++).
    #[test]
    fn hight_known_vector() {
        let p = hight();
        p.validate().expect("primitive validates");
        let key = h("88e34f8f081779f1e9f394370ad40589");
        let pt = h("d76d0d18327ec562");
        let ct = eval(&p, &key, &pt);
        assert_eq!(ct, h("e4bc2e312277e4dd"), "HIGHT known vector");
    }

    /// Fidelity gate: `RANDOM_PAIRS` seeded random (key, block) pairs
    /// against the reference implementation.
    #[test]
    fn hight_matches_reference_on_random_pairs() {
        let p = hight();
        let mut r = rng(0x4C1C5);
        for i in 0..RANDOM_PAIRS {
            let key = rand_vec(&mut r, 16);
            let pt = rand_vec(&mut r, 8);
            let k16: &[u8; 16] = key.as_slice().try_into().unwrap();
            let mut block = [0u8; 8];
            block.copy_from_slice(&pt);
            Hight::new(k16).encrypt_block(&mut block);
            let got = eval(&p, &key, &pt);
            assert_eq!(got, block, "reference mismatch on pair {i}");
        }
    }

    /// Deterministic spot checks beyond the random loop (fixed keys).
    #[test]
    fn hight_matches_reference_on_fixed_keys() {
        let p = hight();
        for key_hex in [
            "00000000000000000000000000000000",
            "ffffffffffffffffffffffffffffffff",
            "88e34f8f081779f1e9f394370ad40589",
        ] {
            let key = h(key_hex);
            for pt_hex in ["0000000000000000", "ffffffffffffffff", "d76d0d18327ec562"] {
                let pt = h(pt_hex);
                let k16: &[u8; 16] = key.as_slice().try_into().unwrap();
                let mut block = [0u8; 8];
                block.copy_from_slice(&pt);
                Hight::new(k16).encrypt_block(&mut block);
                assert_eq!(eval(&p, &key, &pt), block, "key {key_hex} pt {pt_hex}");
            }
        }
    }

    /// The round-key KAT: rk1 = WK[0..4], rk_{k+2} = SK[4k..4k+4],
    /// rk34 = WK[4..8] — against a test-local reconstruction of the
    /// reference's WK/SK derivation.
    #[test]
    fn hight_round_keys_match_reference_schedule() {
        let p = hight();
        let key = h("88e34f8f081779f1e9f394370ad40589");
        let k16: &[u8; 16] = key.as_slice().try_into().unwrap();
        let mut expected: Vec<[u8; 4]> = Vec::new();
        // Pre-whitening: WK[0..4] = key[12..16].
        expected.push([k16[12], k16[13], k16[14], k16[15]]);
        // SK groups.
        for m in 0..32usize {
            let mut grp = [0u8; 4];
            for j in 0..4usize {
                let sk_idx = 4 * m + j;
                let i = sk_idx / 16;
                let jj = sk_idx % 16;
                let src = if jj < 8 {
                    (jj + 8 - i) % 8
                } else {
                    ((jj - 8 + 8 - i) % 8) + 8
                };
                grp[j] = k16[src].wrapping_add(DELTA[sk_idx]);
            }
            expected.push(grp);
        }
        // Output whitening: WK[4..8] = key[0..4].
        expected.push([k16[0], k16[1], k16[2], k16[3]]);
        let rks = expand_key_count(&p, &key, 35);
        assert_eq!(rks.len(), 35, "rk0 dummy + 34 windows");
        assert!(
            rks[0].iter().all(|&w| w == 0),
            "round key 0 is the zero dummy"
        );
        for (i, want4) in expected.iter().enumerate() {
            let want = p.key_codec.encode(want4);
            assert_eq!(rks[1 + i], want, "round key {} (window {i})", 1 + i);
        }
    }

    /// Structure and registry integration: the registered name resolves,
    /// the metadata matches, and the registry default key encrypts
    /// exactly like the reference implementation.
    #[test]
    fn hight_registry_entry_works() {
        use crate::cryptanalysis::cipher_registry::{primitive_by_name, RegisteredCipher};
        use crate::cryptanalysis::sym_ir::Kind;
        let p = hight();
        assert_eq!(p.name, "HIGHT");
        assert_eq!(p.block_bytes(), 8);
        assert_eq!(p.key_bytes(), 16);
        assert_eq!(p.num_rounds(), 33, "32 rounds + the output stage");
        assert_eq!(p.kind, Kind::Feistel);
        assert_eq!(p.sboxes.len(), 0, "HIGHT has no S-boxes");

        let (rp, key) = primitive_by_name("hight").expect("hight registered");
        assert_eq!(rp.name, "HIGHT");
        let rc = RegisteredCipher::from_name("hight").expect("from_name");
        let pt = h("d76d0d18327ec562");
        let k16: &[u8; 16] = key.as_slice().try_into().unwrap();
        let mut block = [0u8; 8];
        block.copy_from_slice(&pt);
        Hight::new(k16).encrypt_block(&mut block);
        assert_eq!(
            rc.encrypt(&pt),
            block,
            "registry default key matches reference"
        );
    }
}
