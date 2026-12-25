//! **Twofish** (Schneier, Kelsey, Whiting, Wagner, Hall, Ferguson — AES
//! finalist, 1998) as a [`Primitive`], matching
//! `symmetric::twofish::Twofish` for the **128-bit-key** variant
//! (128-bit block, 16 rounds).
//!
//! Twofish is a Feistel cipher whose round function `g` is built from
//! four key-dependent 8×8 S-boxes. The reference precomputes those
//! tables (`s[t][i] = mds_col(q_t(i), t)`); the Primitive does **not**
//! materialize them — that is the Blowfish wall, and Twofish does not
//! hit it. The decomposition:
//!
//! ```text
//!     g(X) = ⊕_t mds_col( q_t(X_t), t )
//!     q_0(b) = Q1[Q0[Q0[b] ^ svec[0]] ^ svec[4]]   (and analogously q_1..q_3)
//! ```
//!
//! — three chained Q0/Q1 lookups per byte with **key-dependent XOR
//! offsets** (the RS-encoded `s_vec` bytes) between the stages. The
//! Q0/Q1 permutations are fixed 8→8 [`Layer::SboxLookup`]s; the s_vec
//! XORs are one byte per 32-bit lane, so each stage's four lane XORs
//! are a **whole-word `XorKey`** against the `svec_lo`/`svec_hi`
//! round keys (extracted by the schedule). The `mds_col` mixing (an
//! MDS matrix over GF(2^8)/0x169) is GF(2)-linear — and so is the
//! Reed–Solomon `s_vec` encoding (over GF(2^8)/0x14D) — so both are
//! single [`Layer::LinearGf2`]s: dense GF(2) bit matrices built at
//! construction from the reference's own `mds_column_mult` / `gf_mult`
//! applied to basis vectors (the reference stays the single authority;
//! those helpers, Q0/Q1, RS and the subkey array go `pub(crate)`).
//!
//! **Key schedule** ([`KeySchedule::Nonlinear`], word_bits 32). The
//! reference expands 40 subkeys via 20 iterations of
//! `A = h(2i,·) + B`, `B = h(2i+1,·) <<< 8`, emitting
//! `k[2i] = A + B` and `k[2i+1] = (A + B + B) <<< 9`, where `h` runs
//! the same Q-chain structure as `g` over a **constant** input byte
//! (the innermost stage folds into a construction-time constant word
//! `CA = (Q0[c], Q1[c], Q0[c], Q1[c])`) XORed with key-word slices
//! (the key loads as four LE words — `h`'s stage XORs are whole-word
//! `Xor`s against registers 0..4, no permutation needed) — then the
//! MDS `LinearGf2`. 42 steps: 20 compute steps (evaluate the h-pair,
//! emit `k[2i]` into the window, keep `A`/`B`), 20 pair-copy steps
//! (emit `k[2i+1]`), and 2 s_vec steps (the RS `LinearGf2` fills the
//! svec registers; the window copies them out). The window is the
//! 32-bit register 11; `rk0` is the zero dummy; the cipher references
//! `rk_1..rk_42` (`rk_{j+1}` = subkey `k[j]`, `rk_41`/`rk_42` =
//! `svec_lo`/`svec_hi`).
//!
//! **Cipher.** `Codec::little(32)` (Twofish reads LE words). Input
//! whitening (`k[0..4]`), 16 half-rounds — each: `g(B<<<8)` (the
//! `t2`), saved to `t2`; `g(A)`, `t1 = g(A) + t2`; the Feistel/PHT
//! update in one Arx layer — then the output whitening (`k[4..8]`)
//! with the reference's baked-in pair swap (out = `(c⊕k4, d⊕k5,
//! a⊕k6, b⊕k7)` — four `XorKey`s, since each target register is
//! whitened in place). `Kind::Feistel`.
//!
//! **Parameterization.** The reference's 192-/256-bit-key variants are
//! runtime behaviors (`Twofish::new` accepts a slice) the static
//! Primitive cannot encode — this is the 128-bit variant (the CAST5
//! short-variant precedent). Decryption is out of scope, as for every
//! Primitive in this module.

use super::{round, sbox_from_u8};
use crate::cryptanalysis::sym_ir::{
    ArxOp, Codec, FeedForward, Gf2Matrix, KeySchedule, Kind, Layer, Primitive, SboxId,
};
use crate::symmetric::twofish::{gf_mult, mds_column_mult, Q0, Q1, RS, RS_POLY};

/// The S-box ids in [`Primitive::sboxes`]: 0 = Q0, 1 = Q1.
const Q0_ID: usize = 0;
const Q1_ID: usize = 1;

/// The three Q-chain stage tables per byte lane (identical for `g` and
/// `h`: innermost `(Q0,Q1,Q0,Q1)`, middle `(Q0,Q0,Q1,Q1)`, outer
/// `(Q1,Q0,Q1,Q0)`).
const INNER_TABLES: [(usize, usize); 4] = [(0, Q0_ID), (1, Q1_ID), (2, Q0_ID), (3, Q1_ID)];
const MIDDLE_TABLES: [(usize, usize); 4] = [(0, Q0_ID), (1, Q0_ID), (2, Q1_ID), (3, Q1_ID)];
const OUTER_TABLES: [(usize, usize); 4] = [(0, Q1_ID), (1, Q0_ID), (2, Q1_ID), (3, Q0_ID)];

/// Key-schedule register indices (word_bits = 32).
mod k {
    /// The loaded key's four LE words (registers 0..4).
    pub const KW: usize = 0;
    /// `svec_lo` (bits 128..160).
    pub const SVEC_LO: usize = 4;
    /// `svec_hi` (bits 160..192).
    pub const SVEC_HI: usize = 5;
    /// The h/g scratch (the Q-chain word).
    pub const S: usize = 6;
    /// The MDS output (`GOUT`).
    pub const GOUT: usize = 7;
    /// `A` = h(2i,·) saved.
    pub const A: usize = 8;
    /// `B` = h(2i+1,·) <<< 8 saved.
    pub const B: usize = 9;
    /// The pair-copy temporary.
    pub const T: usize = 10;
    /// The extraction window (bits 352..384).
    pub const WIN: usize = 11;
    /// The full schedule state width.
    pub const STATE_BITS: usize = 12 * 32;
}

/// Cipher register indices (word_bits = 32).
mod c {
    /// The block words `a`, `b`, `c`, `d` (LE).
    pub const A: usize = 0;
    pub const B: usize = 1;
    pub const C: usize = 2;
    pub const D: usize = 3;
    /// The g scratch (the Q-chain word).
    pub const S: usize = 4;
    /// The g output (post-MDS).
    pub const GOUT: usize = 5;
    /// `t1` (saved g output + t2).
    pub const T1: usize = 6;
    /// `t2` (saved across the two g calls).
    pub const T2: usize = 7;
    /// The Feistel temporary.
    pub const T: usize = 8;
    /// The full cipher state width.
    pub const STATE_BITS: usize = 9 * 32;
}

/// The MDS mixing as a plain function (the reference's `h` tail):
/// `out = ⊕_i mds_column_mult(byte_i(q), i)`.
fn mds_word(q: u32) -> u32 {
    let mut out = 0u32;
    for i in 0..4 {
        out ^= mds_column_mult(((q >> (8 * i)) & 0xFF) as u8, i);
    }
    out
}

/// One byte of the RS-encoded s_vec (the reference's `Twofish::new`
/// head): `s_vec[4i + j] = ⊕_col gf_mult(key[8i + col], RS[j][col],
/// 0x14D)`.
fn s_vec_byte(key: &[u8; 16], j: usize) -> u8 {
    let i = j / 4;
    let row = &RS[j % 4];
    let mut acc = 0u8;
    for col in 0..8 {
        acc ^= gf_mult(key[8 * i + col], row[col], RS_POLY);
    }
    acc
}

/// The `svec_lo`/`svec_hi` words for a 128-bit key (bytes 0..4 and
/// 4..8 of the s_vec, little-endian in the word).
fn svec_words(key: &[u8; 16]) -> (u32, u32) {
    let mut lo = 0u32;
    let mut hi = 0u32;
    for j in 0..4 {
        lo |= u32::from(s_vec_byte(key, j)) << (8 * j);
        hi |= u32::from(s_vec_byte(key, 4 + j)) << (8 * j);
    }
    (lo, hi)
}

/// The MDS `LinearGf2`: identity over the state except the `GOUT`
/// register, whose bits are the MDS image of the `S` register's bits
/// (built from the reference's `mds_word` on basis vectors).
fn mds_matrix(q_off: usize, o_off: usize, state_bits: usize) -> Gf2Matrix {
    let mut m = Gf2Matrix::identity(state_bits);
    for t in 0..32 {
        m.set(o_off + t, o_off + t, false);
    }
    for r in 0..32 {
        let out = mds_word(1u32 << r);
        for t in 0..32 {
            if (out >> t) & 1 == 1 {
                m.set(o_off + t, q_off + r, true);
            }
        }
    }
    m
}

/// The RS `LinearGf2`: identity over the state except the svec
/// registers (bits 128..192), whose bits are the RS encoding of the
/// key register's 128 bits (built from the reference's `svec_words`
/// on basis vectors).
fn rs_matrix(state_bits: usize) -> Gf2Matrix {
    let mut m = Gf2Matrix::identity(state_bits);
    for t in 0..64 {
        m.set(128 + t, 128 + t, false);
    }
    for r in 0..128 {
        let mut key = [0u8; 16];
        key[r / 8] = 1u8 << (r % 8);
        let (lo, hi) = svec_words(&key);
        let out = u64::from(lo) | (u64::from(hi) << 32);
        for t in 0..64 {
            if (out >> t) & 1 == 1 {
                m.set(128 + t, r, true);
            }
        }
    }
    m
}

/// The in-place Q-stage lookups for one stage table.
fn stage_lookups(base: usize, tables: &[(usize, usize)]) -> Vec<Layer> {
    tables
        .iter()
        .map(|&(lane, id)| Layer::SboxLookup {
            sbox: SboxId(id),
            in_offset: base + 8 * lane,
            out_offset: base + 8 * lane,
        })
        .collect()
}

/// The construction-time innermost-stage constant for `h`'s constant
/// input byte `c`: `(Q0[c], Q1[c], Q0[c], Q1[c])` little-endian.
fn ca_word(c: u8) -> u32 {
    let b0 = Q0[c as usize] as u32;
    let b1 = Q1[c as usize] as u32;
    b0 | (b1 << 8) | (b0 << 16) | (b1 << 24)
}

/// One `h` evaluation (the reference's `h` for the 128-bit key): the
/// constant input folds into `CA`, the two key-word XORs are whole-word
/// `Xor`s against the key registers (`kw1` = word 2+off, `kw2` = word
/// off), then the middle/outer Q stages and the MDS `LinearGf2`. Ends
/// with `GOUT` = h(...).
fn h_layers(off: usize, c: u8, mds: &Gf2Matrix) -> Vec<Layer> {
    let mut layers = vec![Layer::Arx {
        word_bits: 32,
        ops: vec![
            // Reset S, load CA, XOR the first key-word slice.
            ArxOp::Xor {
                dst: k::S,
                a: k::S,
                b: k::S,
            },
            ArxOp::XorConst {
                dst: k::S,
                value: u64::from(ca_word(c)),
            },
            ArxOp::Xor {
                dst: k::S,
                a: k::S,
                b: k::KW + 2 + off,
            },
        ],
    }];
    layers.extend(stage_lookups(k::S * 32, &MIDDLE_TABLES));
    layers.push(Layer::Arx {
        word_bits: 32,
        ops: vec![ArxOp::Xor {
            dst: k::S,
            a: k::S,
            b: k::KW + off,
        }],
    });
    layers.extend(stage_lookups(k::S * 32, &OUTER_TABLES));
    layers.push(Layer::LinearGf2 {
        matrix: mds.clone(),
    });
    layers
}

/// Twofish-128 (128-bit block, 128-bit key, 16 rounds) as a
/// [`Primitive`].
pub fn twofish128() -> Primitive {
    // The MDS matrix is the same placement everywhere in the schedule
    // (S register → GOUT register).
    let sched_mds = mds_matrix(k::S * 32, k::GOUT * 32, k::STATE_BITS);
    let rs = rs_matrix(k::STATE_BITS);

    // ── key schedule ────────────────────────────────────────────────
    let mut steps: Vec<Vec<Layer>> = Vec::with_capacity(42);
    for i in 0..20usize {
        // The compute step: h(2i, off0) → A; h(2i+1, off1) → B; window
        // = A + B = k[2i].
        let mut step: Vec<Layer> = Vec::with_capacity(25);
        step.extend(h_layers(0, (2 * i) as u8, &sched_mds));
        step.push(Layer::Arx {
            word_bits: 32,
            ops: vec![ArxOp::Copy {
                dst: k::A,
                src: k::GOUT,
            }],
        });
        step.extend(h_layers(1, (2 * i + 1) as u8, &sched_mds));
        step.push(Layer::Arx {
            word_bits: 32,
            ops: vec![
                ArxOp::Rotl {
                    dst: k::B,
                    src: k::GOUT,
                    k: 8,
                },
                ArxOp::Copy {
                    dst: k::WIN,
                    src: k::A,
                },
                ArxOp::Add {
                    dst: k::WIN,
                    a: k::WIN,
                    b: k::B,
                },
            ],
        });
        steps.push(step);
        // The pair-copy step: window = (A + B + B) <<< 9 = k[2i+1].
        steps.push(vec![Layer::Arx {
            word_bits: 32,
            ops: vec![
                ArxOp::Copy {
                    dst: k::T,
                    src: k::A,
                },
                ArxOp::Add {
                    dst: k::T,
                    a: k::T,
                    b: k::B,
                },
                ArxOp::Add {
                    dst: k::T,
                    a: k::T,
                    b: k::B,
                },
                ArxOp::Rotl {
                    dst: k::WIN,
                    src: k::T,
                    k: 9,
                },
            ],
        }]);
    }
    // The s_vec steps: the RS LinearGf2 fills the svec registers (step
    // 41 also copies svec_lo into the window); step 42 copies svec_hi.
    steps.push(vec![
        Layer::LinearGf2 { matrix: rs },
        Layer::Arx {
            word_bits: 32,
            ops: vec![ArxOp::Copy {
                dst: k::WIN,
                src: k::SVEC_LO,
            }],
        },
    ]);
    steps.push(vec![Layer::Arx {
        word_bits: 32,
        ops: vec![ArxOp::Copy {
            dst: k::WIN,
            src: k::SVEC_HI,
        }],
    }]);

    // ── cipher rounds ───────────────────────────────────────────────
    let cipher_mds = mds_matrix(c::S * 32, c::GOUT * 32, c::STATE_BITS);
    let mut rounds: Vec<_> = Vec::with_capacity(50);
    // Input whitening: k[0..4] = rk 1..4.
    rounds.push(round(vec![Layer::Arx {
        word_bits: 32,
        ops: vec![
            ArxOp::XorKey {
                dst: c::A,
                round_key: 1,
                word: 0,
            },
            ArxOp::XorKey {
                dst: c::B,
                round_key: 2,
                word: 0,
            },
            ArxOp::XorKey {
                dst: c::C,
                round_key: 3,
                word: 0,
            },
            ArxOp::XorKey {
                dst: c::D,
                round_key: 4,
                word: 0,
            },
        ],
    }]));
    // One g evaluation: load the input into S, the three Q stages with
    // the svec XorKeys between, the MDS LinearGf2; optionally save the
    // output to T2 (the t2 of the half-round).
    let g_round = |load: ArxOp, save: bool| -> Vec<Layer> {
        let mut layers = vec![Layer::Arx {
            word_bits: 32,
            ops: vec![load],
        }];
        layers.extend(stage_lookups(c::S * 32, &INNER_TABLES));
        layers.push(Layer::Arx {
            word_bits: 32,
            ops: vec![ArxOp::XorKey {
                dst: c::S,
                round_key: 41,
                word: 0,
            }],
        });
        layers.extend(stage_lookups(c::S * 32, &MIDDLE_TABLES));
        layers.push(Layer::Arx {
            word_bits: 32,
            ops: vec![ArxOp::XorKey {
                dst: c::S,
                round_key: 42,
                word: 0,
            }],
        });
        layers.extend(stage_lookups(c::S * 32, &OUTER_TABLES));
        layers.push(Layer::LinearGf2 {
            matrix: cipher_mds.clone(),
        });
        if save {
            layers.push(Layer::Arx {
                word_bits: 32,
                ops: vec![ArxOp::Copy {
                    dst: c::T2,
                    src: c::GOUT,
                }],
            });
        }
        layers
    };
    // The 16 half-rounds. Iteration i = r/2, position p = r%2: the
    // subkey pair is (k[8+4i+2p], k[9+4i+2p]) → rk (subkey+1). Even r
    // (the first half-round) updates (c, d) from g(B<<<8), g(A); odd r
    // updates (a, b) from g(D<<<8), g(C).
    for r in 0..16usize {
        let i = r / 2;
        let p = r % 2;
        let sk0 = 9 + 4 * i + 2 * p; // round-key index of k[8+4i+2p]
        let sk1 = 10 + 4 * i + 2 * p;
        let (x1, x2, tgt1, tgt2) = if r % 2 == 0 {
            (c::B, c::A, c::C, c::D)
        } else {
            (c::D, c::C, c::A, c::B)
        };
        // g1: t2 = g(x1 <<< 8), saved to T2.
        rounds.push(round(g_round(
            ArxOp::Rotl {
                dst: c::S,
                src: x1,
                k: 8,
            },
            true,
        )));
        // g2: t1raw = g(x2).
        rounds.push(round(g_round(ArxOp::Copy { dst: c::S, src: x2 }, false)));
        // The Feistel/PHT update: t1 = t1raw + t2;
        // tgt1 = (tgt1 ^ (t1 + k0)) >>> 1;
        // tgt2 = (tgt2 <<< 1) ^ (t2 + t1 + k1).
        rounds.push(round(vec![Layer::Arx {
            word_bits: 32,
            ops: vec![
                ArxOp::Add {
                    dst: c::T1,
                    a: c::GOUT,
                    b: c::T2,
                },
                ArxOp::Copy {
                    dst: c::T,
                    src: c::T1,
                },
                ArxOp::AddKey {
                    dst: c::T,
                    round_key: sk0,
                    word: 0,
                },
                ArxOp::Xor {
                    dst: c::T,
                    a: c::T,
                    b: tgt1,
                },
                ArxOp::Rotl {
                    dst: tgt1,
                    src: c::T,
                    k: 31,
                },
                ArxOp::Add {
                    dst: c::T2,
                    a: c::T2,
                    b: c::T1,
                },
                ArxOp::AddKey {
                    dst: c::T2,
                    round_key: sk1,
                    word: 0,
                },
                ArxOp::Rotl {
                    dst: c::T,
                    src: tgt2,
                    k: 1,
                },
                ArxOp::Xor {
                    dst: c::T,
                    a: c::T,
                    b: c::T2,
                },
                ArxOp::Copy {
                    dst: tgt2,
                    src: c::T,
                },
            ],
        }]));
    }
    // Output whitening with the baked-in pair swap: the reference
    // emits (c⊕k4, d⊕k5, a⊕k6, b⊕k7) — swap the (a,b) and (c,d) word
    // pairs first, then whiten in place.
    let mut swap = vec![0usize; c::STATE_BITS];
    for (j, &src) in [2usize, 3, 0, 1].iter().enumerate() {
        for t in 0..32 {
            swap[32 * j + t] = 32 * src + t;
        }
    }
    // Identity over the scratch registers (the permute spans the state).
    for i in 128..c::STATE_BITS {
        swap[i] = i;
    }
    rounds.push(round(vec![
        Layer::Permute { perm: swap },
        Layer::Arx {
            word_bits: 32,
            ops: vec![
                ArxOp::XorKey {
                    dst: c::A,
                    round_key: 5,
                    word: 0,
                },
                ArxOp::XorKey {
                    dst: c::B,
                    round_key: 6,
                    word: 0,
                },
                ArxOp::XorKey {
                    dst: c::C,
                    round_key: 7,
                    word: 0,
                },
                ArxOp::XorKey {
                    dst: c::D,
                    round_key: 8,
                    word: 0,
                },
            ],
        },
    ]));

    Primitive {
        name: "TWOFISH".into(),
        block_bits: 128,
        key_bits: 128,
        scratch_bits: c::STATE_BITS - 128,
        block_codec: Codec::little(32),
        key_codec: Codec::little(32),
        sboxes: vec![sbox_from_u8(8, &Q0), sbox_from_u8(8, &Q1)],
        rounds,
        key_schedule: KeySchedule::Nonlinear {
            state_bits: k::STATE_BITS,
            steps,
            extract_offset: k::WIN * 32,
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
    use crate::symmetric::twofish::Twofish;

    /// The Twofish paper vectors documented in `symmetric/twofish.rs`:
    /// zero key + zero plaintext, and the reference's nonzero pair.
    #[test]
    fn twofish_known_vectors() {
        let p = twofish128();
        p.validate().expect("primitive validates");
        let key = h("00000000000000000000000000000000");
        let pt = h("00000000000000000000000000000000");
        assert_eq!(
            eval(&p, &key, &pt),
            h("9f589f5cf6122c32b6bfec2f2ae8c35a"),
            "zero/zero vector"
        );
        let key = h("0123456789abcdeffedcba9876543210");
        let pt = h("00112233445566778899aabbccddeeff");
        assert_eq!(
            eval(&p, &key, &pt),
            h("568124261c4164dcb4dcbeeb440cf19b"),
            "nonzero vector"
        );
    }

    /// Fidelity gate: `RANDOM_PAIRS` seeded random (16-byte key, block)
    /// pairs against the reference implementation.
    #[test]
    fn twofish_matches_reference_on_random_pairs() {
        let p = twofish128();
        let mut r = rng(0x70F15);
        for i in 0..RANDOM_PAIRS {
            let key = rand_vec(&mut r, 16);
            let pt = rand_vec(&mut r, 16);
            let k16: &[u8; 16] = key.as_slice().try_into().unwrap();
            let mut block = [0u8; 16];
            block.copy_from_slice(&pt);
            Twofish::new(k16).unwrap().encrypt_block(&mut block);
            let got = eval(&p, &key, &pt);
            assert_eq!(got, block, "reference mismatch on pair {i}");
        }
    }

    /// Deterministic spot checks beyond the random loop (fixed keys).
    #[test]
    fn twofish_matches_reference_on_fixed_keys() {
        let p = twofish128();
        for key_hex in [
            "00000000000000000000000000000000",
            "ffffffffffffffffffffffffffffffff",
            "0123456789abcdeffedcba9876543210",
            "0123456712345678234567893456789a",
        ] {
            let key = h(key_hex);
            for pt_hex in [
                "00000000000000000000000000000000",
                "ffffffffffffffffffffffffffffffff",
                "00112233445566778899aabbccddeeff",
                "0123456789abcdef0123456789abcdef",
            ] {
                let pt = h(pt_hex);
                let k16: &[u8; 16] = key.as_slice().try_into().unwrap();
                let mut block = [0u8; 16];
                block.copy_from_slice(&pt);
                Twofish::new(k16).unwrap().encrypt_block(&mut block);
                assert_eq!(eval(&p, &key, &pt), block, "key {key_hex} pt {pt_hex}");
            }
        }
    }

    /// The subkey KAT: the 40 expanded subkeys must equal the
    /// reference's `k` array directly (the schedule is the complex
    /// half — validated before the cipher rounds, the CAST5 pattern).
    /// The window is 32 bits, so each round key is one word.
    #[test]
    fn twofish_subkeys_match_reference_schedule() {
        let p = twofish128();
        let key = h("0123456789abcdeffedcba9876543210");
        let k16: &[u8; 16] = key.as_slice().try_into().unwrap();
        let tw = Twofish::new(k16).unwrap();
        let rks = expand_key_count(&p, &key, 43);
        assert_eq!(rks.len(), 43, "rk0 dummy + 40 subkeys + 2 svec words");
        assert!(
            rks[0].iter().all(|&w| w == 0),
            "round key 0 is the zero dummy"
        );
        for j in 0..40usize {
            assert_eq!(rks[1 + j], vec![u64::from(tw.k[j])], "subkey k[{j}]");
        }
    }

    /// Structure and registry integration: the registered name resolves,
    /// the metadata matches, and the registry default key encrypts
    /// exactly like the reference implementation.
    #[test]
    fn twofish_registry_entry_works() {
        use crate::cryptanalysis::cipher_registry::{primitive_by_name, RegisteredCipher};
        use crate::cryptanalysis::sym_ir::Kind;
        let p = twofish128();
        assert_eq!(p.name, "TWOFISH");
        assert_eq!(p.block_bytes(), 16);
        assert_eq!(p.key_bytes(), 16);
        assert_eq!(p.num_rounds(), 50, "whitening + 16×3 + output whitening");
        assert_eq!(p.kind, Kind::Feistel);
        assert_eq!(p.sboxes.len(), 2, "Q0 and Q1");

        let (rp, key) = primitive_by_name("twofish128").expect("twofish128 registered");
        assert_eq!(rp.name, "TWOFISH");
        let rc = RegisteredCipher::from_name("twofish128").expect("from_name");
        let pt = h("0123456789abcdef0123456789abcdef");
        let k16: &[u8; 16] = key.as_slice().try_into().unwrap();
        let mut block = [0u8; 16];
        block.copy_from_slice(&pt);
        Twofish::new(k16).unwrap().encrypt_block(&mut block);
        assert_eq!(
            rc.encrypt(&pt),
            block,
            "registry default key matches reference"
        );
    }
}
