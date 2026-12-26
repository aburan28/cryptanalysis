//! **Grain v1** (Hell, Johansson & Meier 2005 — the eSTREAM hardware
//! portfolio finalist) as a [`Primitive`], matching
//! `symmetric::grain::Grain` exactly under the Trivium/Salsa20
//! block-function convention ([`super::trivium`]).
//!
//! The registered object is Grain's **160-clock initialisation** —
//! the z-feedback mode, the only fixed clock count. During init the
//! keystream bit `z` is computed internally and XORed into both
//! feedback bits (`s_80 ⊞= z`, `b_80 ⊞= z`) and not emitted, so the
//! init is a well-defined unkeyed permutation of the 160-bit state:
//! block = the loaded state (the key/IV placement — NFSR LSB-first
//! within key bytes, LFSR from the IV with `s_64..s_79 = 1` — is
//! external, as ChaCha/Salsa/Trivium keep their key schedules out),
//! `key_bits = 0`, `Kind::Permutation`, `FeedForward::None`. One
//! round = one init clock, 160 round entries. The output clocks
//! (`step(false)`, no z feedback, one emitted bit per clock) are the
//! variable-length streaming mode and out of scope.
//!
//! **Bit level.** The second bit-level primitive (`word_bits = 1`
//! Arx layers — the Trivium/MISTY1 machinery, no IR extension). The
//! state packs the NFSR at bits 0..80 (`n[i]` = bit `i`) and the
//! LFSR at bits 80..160 (`l[i]` = bit `80+i`). Each clock in three
//! layers:
//!
//! 1. The feedback terms into scratch: the 5-input filter
//!    `h(x0,x1,x2,x3,x4) = x1 ⊕ x4 ⊕ x0x3 ⊕ x2x3 ⊕ x3x4 ⊕ x0x1x2 ⊕
//!    x0x2x3 ⊕ x0x2x4 ⊕ x1x2x4 ⊕ x2x3x4` at `(l3, l25, l46, l64,
//!    b63)`, then `z = h ⊕ b1 ⊕ b2 ⊕ b4 ⊕ b10 ⊕ b31 ⊕ b43 ⊕ b56`
//!    (the running `Xor`/`And` chains, the `And` temp reused); the
//!    linear LFSR feedback `s_62 ⊕ s_51 ⊕ s_38 ⊕ s_23 ⊕ s_13 ⊕ s_0`;
//!    the NFSR feedback (12 linear taps + the 11 nonlinear monomials
//!    per spec); and the init's `⊞= z` into both feedback bits. The
//!    heads' zero sources `Z0`/`Z1` zeroed by `Xor{Z,Z,Z}` full
//!    writes.
//! 2. The two register shifts as one **bijective** 166-bit `Permute`:
//!    position `i ← i+1` within each register, the two head positions
//!    (79, 159) reading the zeroed sources, the free old bits `b_0`
//!    (`s_0`) — consumed by the filter/taps, discarded by the shift —
//!    filling the Z registers' own positions, and the scratch
//!    identities.
//! 3. The two head `Xor`s injecting `nbit`/`lbit` into the zeroed
//!    heads.
//!
//! **Codec.** `Codec::BYTES` — byte `j`'s bit `b` is state bit `8j+b`
//! (the LSB-first packing the ECRYPT conventions use for the key/IV
//! load and the keystream). Decryption is out of scope, as for every
//! Primitive in this module.

use super::round;
use crate::cryptanalysis::sym_ir::{
    ArxOp, Codec, FeedForward, KeySchedule, Kind, Layer, Primitive,
};

/// Scratch register indices (word_bits = 1; block bits 0..160: NFSR
/// 0..80, LFSR 80..160).
mod s {
    /// The zeroed head sources (nfsr bit 79, lfsr bit 79).
    pub const Z0: usize = 160;
    pub const Z1: usize = 161;
    /// The NFSR feedback bit.
    pub const T_N: usize = 162;
    /// The LFSR feedback bit.
    pub const T_L: usize = 163;
    /// The filter/z temp.
    pub const T_H: usize = 164;
    /// The `And` temp (reused by every monomial).
    pub const T_M: usize = 165;
    /// The full state width.
    pub const STATE_BITS: usize = 166;
}

/// One Arx layer with the given ops (word_bits = 1).
fn arx1(ops: Vec<ArxOp>) -> Layer {
    Layer::Arx { word_bits: 1, ops }
}

/// One init clock as three layers: the feedback terms, the shifts,
/// the head injections.
fn clock_layers(perm: &[usize]) -> Vec<Layer> {
    // n[i] = bit i, l[i] = bit 80+i; x0 = l3 = 83, x1 = l25 = 105,
    // x2 = l46 = 126, x3 = l64 = 144, x4 = b63 = 63.
    let mut ops: Vec<ArxOp> = vec![
        // Zero the head sources (full writes).
        ArxOp::Xor {
            dst: s::Z0,
            a: s::Z0,
            b: s::Z0,
        },
        ArxOp::Xor {
            dst: s::Z1,
            a: s::Z1,
            b: s::Z1,
        },
        // h = x1 ⊕ x4 ⊕ x0x3 ⊕ x2x3 ⊕ x3x4 ⊕ x0x1x2 ⊕ x0x2x3 ⊕
        //     x0x2x4 ⊕ x1x2x4 ⊕ x2x3x4
        ArxOp::Xor {
            dst: s::T_H,
            a: 105,
            b: 63,
        },
        ArxOp::And {
            dst: s::T_M,
            a: 83,
            b: 144,
        },
        ArxOp::Xor {
            dst: s::T_H,
            a: s::T_H,
            b: s::T_M,
        },
        ArxOp::And {
            dst: s::T_M,
            a: 126,
            b: 144,
        },
        ArxOp::Xor {
            dst: s::T_H,
            a: s::T_H,
            b: s::T_M,
        },
        ArxOp::And {
            dst: s::T_M,
            a: 144,
            b: 63,
        },
        ArxOp::Xor {
            dst: s::T_H,
            a: s::T_H,
            b: s::T_M,
        },
        ArxOp::And {
            dst: s::T_M,
            a: 83,
            b: 105,
        },
        ArxOp::And {
            dst: s::T_M,
            a: s::T_M,
            b: 126,
        },
        ArxOp::Xor {
            dst: s::T_H,
            a: s::T_H,
            b: s::T_M,
        },
        ArxOp::And {
            dst: s::T_M,
            a: 83,
            b: 126,
        },
        ArxOp::And {
            dst: s::T_M,
            a: s::T_M,
            b: 144,
        },
        ArxOp::Xor {
            dst: s::T_H,
            a: s::T_H,
            b: s::T_M,
        },
        ArxOp::And {
            dst: s::T_M,
            a: 83,
            b: 126,
        },
        ArxOp::And {
            dst: s::T_M,
            a: s::T_M,
            b: 63,
        },
        ArxOp::Xor {
            dst: s::T_H,
            a: s::T_H,
            b: s::T_M,
        },
        ArxOp::And {
            dst: s::T_M,
            a: 105,
            b: 126,
        },
        ArxOp::And {
            dst: s::T_M,
            a: s::T_M,
            b: 63,
        },
        ArxOp::Xor {
            dst: s::T_H,
            a: s::T_H,
            b: s::T_M,
        },
        ArxOp::And {
            dst: s::T_M,
            a: 126,
            b: 144,
        },
        ArxOp::And {
            dst: s::T_M,
            a: s::T_M,
            b: 63,
        },
        ArxOp::Xor {
            dst: s::T_H,
            a: s::T_H,
            b: s::T_M,
        },
        // z = h ⊕ b1 ⊕ b2 ⊕ b4 ⊕ b10 ⊕ b31 ⊕ b43 ⊕ b56 (T_H = z).
        ArxOp::Xor {
            dst: s::T_H,
            a: s::T_H,
            b: 1,
        },
        ArxOp::Xor {
            dst: s::T_H,
            a: s::T_H,
            b: 2,
        },
        ArxOp::Xor {
            dst: s::T_H,
            a: s::T_H,
            b: 4,
        },
        ArxOp::Xor {
            dst: s::T_H,
            a: s::T_H,
            b: 10,
        },
        ArxOp::Xor {
            dst: s::T_H,
            a: s::T_H,
            b: 31,
        },
        ArxOp::Xor {
            dst: s::T_H,
            a: s::T_H,
            b: 43,
        },
        ArxOp::Xor {
            dst: s::T_H,
            a: s::T_H,
            b: 56,
        },
        // lbit = s_62 ⊕ s_51 ⊕ s_38 ⊕ s_23 ⊕ s_13 ⊕ s_0 ⊞= z.
        ArxOp::Xor {
            dst: s::T_L,
            a: 142,
            b: 131,
        },
        ArxOp::Xor {
            dst: s::T_L,
            a: s::T_L,
            b: 118,
        },
        ArxOp::Xor {
            dst: s::T_L,
            a: s::T_L,
            b: 103,
        },
        ArxOp::Xor {
            dst: s::T_L,
            a: s::T_L,
            b: 93,
        },
        ArxOp::Xor {
            dst: s::T_L,
            a: s::T_L,
            b: 80,
        },
        ArxOp::Xor {
            dst: s::T_L,
            a: s::T_L,
            b: s::T_H,
        },
    ];
    // nbit: the 12 linear taps (the first a full-write Copy — the
    // scratch carries the previous clock's nbit), the 11 nonlinear
    // monomials, ⊞= z.
    ops.push(ArxOp::Copy {
        dst: s::T_N,
        src: 80,
    });
    for &b in &[62usize, 60, 52, 45, 37, 33, 28, 21, 14, 9, 0] {
        ops.push(ArxOp::Xor {
            dst: s::T_N,
            a: s::T_N,
            b,
        });
    }
    // The monomials (spec order): each is a left-associated And chain
    // into T_M, XORed into T_N.
    let monomials: [&[usize]; 11] = [
        &[63, 60],
        &[37, 33],
        &[15, 9],
        &[60, 52, 45],
        &[33, 28, 21],
        &[63, 45, 28, 9],
        &[60, 52, 37, 33],
        &[63, 60, 21, 15],
        &[63, 60, 52, 45, 37],
        &[33, 28, 21, 15, 9],
        &[52, 45, 37, 33, 28, 21],
    ];
    for m in monomials {
        ops.push(ArxOp::And {
            dst: s::T_M,
            a: m[0],
            b: m[1],
        });
        for &bit in &m[2..] {
            ops.push(ArxOp::And {
                dst: s::T_M,
                a: s::T_M,
                b: bit,
            });
        }
        ops.push(ArxOp::Xor {
            dst: s::T_N,
            a: s::T_N,
            b: s::T_M,
        });
    }
    // The init's output feedback: lbit ⊞= z, nbit ⊞= z.
    ops.push(ArxOp::Xor {
        dst: s::T_N,
        a: s::T_N,
        b: s::T_H,
    });

    vec![
        arx1(ops),
        Layer::Permute {
            perm: perm.to_vec(),
        },
        arx1(vec![
            // n_79 = 0 ⊕ nbit, l_79 = 0 ⊕ lbit.
            ArxOp::Xor {
                dst: 79,
                a: 79,
                b: s::T_N,
            },
            ArxOp::Xor {
                dst: 159,
                a: 159,
                b: s::T_L,
            },
        ]),
    ]
}

/// The init clock's shift `Permute` (identical every clock): each
/// register's position `i ← i+1`, the two head positions reading the
/// zeroed sources, the free old bits `b_0`/`s_0` filling the Z
/// registers' own positions, the scratch identities.
fn shift_perm() -> Vec<usize> {
    let mut perm = vec![0usize; s::STATE_BITS];
    for i in 0..79usize {
        perm[i] = i + 1; // nfsr: n_i ← n_{i+1}
        perm[80 + i] = 81 + i; // lfsr: l_i ← l_{i+1}
    }
    perm[79] = s::Z0; // nfsr head ← zeroed source
    perm[159] = s::Z1; // lfsr head ← zeroed source
    perm[s::Z0] = 0; // the Z registers' own positions take b_0
    perm[s::Z1] = 80; // and s_0
    perm[s::T_N] = s::T_N;
    perm[s::T_L] = s::T_L;
    perm[s::T_H] = s::T_H;
    perm[s::T_M] = s::T_M;
    perm
}

/// Grain v1's 160-clock initialisation (160-bit state permutation) as
/// a [`Primitive`].
pub fn grain() -> Primitive {
    let perm = shift_perm();
    let layers = clock_layers(&perm);
    Primitive {
        name: "GRAIN-V1".into(),
        block_bits: 160,
        key_bits: 0,
        scratch_bits: s::STATE_BITS - 160,
        block_codec: Codec::BYTES,
        key_codec: Codec::BYTES,
        sboxes: vec![],
        rounds: (0..160).map(|_| round(layers.clone())).collect(),
        key_schedule: KeySchedule::Independent {
            round_keys: 0,
            round_key_bits: 0,
        },
        feed_forward: FeedForward::None,
        kind: Kind::Permutation,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::sym_ir::eval;
    use crate::cryptanalysis::sym_ir::primitives::testutil::{h, rand_vec, rng, RANDOM_PAIRS};
    use crate::symmetric::grain::Grain;

    /// The all-zero key/IV state per the ECRYPT convention (NFSR all
    /// zero; LFSR zero in 0..64, ones in 64..80).
    fn zero_loaded_state() -> ([u8; 80], [u8; 80]) {
        let nfsr = [0u8; 80];
        let mut lfsr = [0u8; 80];
        for s in lfsr.iter_mut().skip(64) {
            *s = 1;
        }
        (nfsr, lfsr)
    }

    /// Pack the state (NFSR bits 0..80, LFSR bits 80..160) into the
    /// LSB-first `Codec::BYTES` block and back.
    fn pack(nfsr: &[u8; 80], lfsr: &[u8; 80]) -> Vec<u8> {
        let mut out = vec![0u8; 20];
        for j in 0..20 {
            for b in 0..8 {
                let bit = if 8 * j + b < 80 {
                    nfsr[8 * j + b]
                } else {
                    lfsr[8 * j + b - 80]
                };
                out[j] |= bit << b;
            }
        }
        out
    }

    fn unpack(block: &[u8]) -> ([u8; 80], [u8; 80]) {
        let mut nfsr = [0u8; 80];
        let mut lfsr = [0u8; 80];
        for j in 0..20 {
            for b in 0..8 {
                let bit = (block[j] >> b) & 1;
                if 8 * j + b < 80 {
                    nfsr[8 * j + b] = bit;
                } else {
                    lfsr[8 * j + b - 80] = bit;
                }
            }
        }
        (nfsr, lfsr)
    }

    /// The initialisation matches the reference clock-by-clock: the
    /// loaded state through 160 primitive rounds equals the reference
    /// after 160 `step(true)` calls.
    #[test]
    fn grain_init_matches_reference() {
        let p = grain();
        p.validate().expect("primitive validates");
        let (nfsr, lfsr) = zero_loaded_state();
        let (gn, gl) = unpack(&eval(&p, &[], &pack(&nfsr, &lfsr)));
        let mut g = Grain { nfsr, lfsr };
        for _ in 0..160 {
            g.step(true);
        }
        assert_eq!((gn, gl), (g.nfsr, g.lfsr), "init state after 160 clocks");
    }

    /// The all-zero key/IV vector tied through the primitive: the init
    /// output state, then 10 reference keystream bytes reproduce the
    /// pinned ECRYPT-convention vector.
    #[test]
    fn grain_zero_vector_through_primitive() {
        let p = grain();
        let (nfsr, lfsr) = zero_loaded_state();
        let (gn, gl) = unpack(&eval(&p, &[], &pack(&nfsr, &lfsr)));
        let mut g = Grain { nfsr: gn, lfsr: gl };
        let mut ks = vec![0u8; 10];
        for byte in ks.iter_mut() {
            let mut b = 0u8;
            for j in 0..8 {
                b |= g.step(false) << j;
            }
            *byte = b;
        }
        assert_eq!(ks, h("DEE931CF1662A72F77D0"), "Grain v1 zero vector");
    }

    /// Fidelity gate: `RANDOM_PAIRS` random 20-byte states through the
    /// primitive vs 160 reference init clocks.
    #[test]
    fn grain_matches_reference_on_random_states() {
        let p = grain();
        let mut r = rng(0x9a4e);
        for i in 0..RANDOM_PAIRS {
            let block = rand_vec(&mut r, 20);
            let (bn, bl) = unpack(&block);
            let got = unpack(&eval(&p, &[], &block));
            let mut g = Grain { nfsr: bn, lfsr: bl };
            for _ in 0..160 {
                g.step(true);
            }
            assert_eq!(got, (g.nfsr, g.lfsr), "reference mismatch on state {i}");
        }
    }

    /// Structure and registry integration: the registered name resolves,
    /// the metadata matches, and the registry default (empty) key
    /// encrypts exactly like the reference.
    #[test]
    fn grain_registry_entry_works() {
        use crate::cryptanalysis::cipher_registry::{primitive_by_name, RegisteredCipher};
        use crate::cryptanalysis::sym_ir::Kind;
        let p = grain();
        assert_eq!(p.name, "GRAIN-V1");
        assert_eq!(p.block_bytes(), 20);
        assert_eq!(p.key_bytes(), 0, "the key/IV placement is external");
        assert_eq!(p.num_rounds(), 160, "one round per init clock");
        assert_eq!(p.kind, Kind::Permutation);
        assert!(p.sboxes.is_empty());

        let (rp, key) = primitive_by_name("grain").expect("grain registered");
        assert_eq!(rp.name, "GRAIN-V1");
        assert!(key.is_empty());
        let rc = RegisteredCipher::from_name("grain").expect("from_name");
        let (nfsr, lfsr) = zero_loaded_state();
        let block = pack(&nfsr, &lfsr);
        let mut g = Grain { nfsr, lfsr };
        for _ in 0..160 {
            g.step(true);
        }
        assert_eq!(
            rc.encrypt(&block),
            pack(&g.nfsr, &g.lfsr),
            "registry default key"
        );
    }
}
