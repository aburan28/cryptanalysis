//! KASUMI (3GPP TS 35.202; the 3G `f8`/`f9` core) as a [`Primitive`],
//! matching `symmetric::kasumi::Kasumi` exactly.
//!
//! KASUMI is MISTY1's hardware-tuned cousin: the same 7→7 (`S7`) and 9→9
//! (`S9`) S-boxes inside a recursive FI, but a different FL (16-bit
//! rotations instead of MISTY1's masks), a different FO (three FI calls
//! with `koi`/`kii` subkeys), and a different eight-round structure:
//! rounds alternate `FL(left) → FO → right ⊕= t` (even `n`) and
//! `FO(right) → FL → left ⊕= t` (odd `n`), with **no final swap**.
//!
//! MISTY1 unlocked it: the fi bit-machinery transfers directly (the
//! 7/9-bit `SboxParallel` fields, the cross-field XORs, the rot-7 output
//! repack — KASUMI's fi has one extra S7 pair, ten layers). The
//! differences are the schedule and the FL rotations.
//!
//! **Why `KeySchedule::Independent`.** The KASUMI schedule is *affine*:
//! `k[i]` = the big-endian u16 key halves, `kprime[i] = k[i] ⊕ C[i]`
//! (fixed constants), and every one of the sixty-four subkey entries is
//! either a rotation of a `k` entry or an index-selection of a `kprime`
//! entry. So the master key *is* the single 128-bit round key
//! (`Independent { round_keys: 1, round_key_bits: 128 }`), and a round-1
//! setup derives everything else **inside the cipher state** — no
//! key-schedule steps, no `XorKey` plumbing beyond the setup load.
//!
//! **Cipher state layout** (word_bits = 1, `Codec::big(32)`: `left` =
//! block bytes 0..4 at bits `0..32`, `right` at `32..64`, word bit `t`
//! at state bit `t`):
//! - `64..192` — the `k[i]` slots (`k[i]` bit `j` at `64 + 16i + j`).
//! - `192..320` — the `kprime[i]` slots.
//! - `320..448` — `kli1[i] = rol16(k[i], 1)`; `448..576` —
//!   `koi1[i] = rol16(k[(i+1)&7], 5)`; `576..704` —
//!   `koi2[i] = rol16(k[(i+5)&7], 8)`; `704..832` —
//!   `koi3[i] = rol16(k[(i+6)&7], 13)`. The `kli2`/`kii1`/`kii2`/`kii3`
//!   subkeys are index-selections of `kprime` and need no slots — the
//!   rounds reference the `kprime` slot `(n + offset) & 7` directly.
//! - `832..864` — the round working field `W` (`Wr` = low 16, `Wl` =
//!   high 16, mirroring a 32-bit half's layout).
//! - `864..880` / `880..896` — the FL temporaries `A`, `N`.
//!
//! **Round-1 setup** (seven layers, before anything else):
//! `AddRoundKey{0, 64}` loads the key into the `k` region (the scratch
//! is zero at eval start, so `AddRoundKey` acts as a load — the MISTY1
//! ek-register pattern); a `Permute` byte-swaps each 16-bit `k` word
//! (the BE-u16 reading); one Arx layer computes `kprime` (copy + `XorConst`
//! of the constant bit); four Arx layers materialise the 32 rotated
//! subkeys (16 `Copy` each — a rotation is just a bit-index permutation,
//! `out bit j = in bit (j + 16 - r) mod 16`).
//!
//! **fi** (field `[F, F+16)`, subkey slot `KS`, ten layers): `S9` at
//! `F+7`; cross1 (`nine` low 7 ⊞= `seven`); `S7` at `F`; cross2
//! (`seven` ⊞= `nine` low 7); the key XORs (7 + 9 `Xor` from the
//! `kprime` slot — plain register reads, no round keys); `S9` at `F+7`;
//! cross1′; `S7` at `F`; cross2′; and the rot-7 output repack (the
//! reference returns `(seven << 9) | nine` — the halves swap vs the
//! input layout, exactly as in MISTY1).
//!
//! **fl** (working field `[WB, WB+32)`, `kli1`/`kli2` slots, one Arx
//! layer of 112 ops): `A = l ∧ kli1`; `r ⊕= rol16(A, 1)` folds the
//! rotation into the XOR's bit index (`r_j ⊞= A_(j+15) mod 16`); the OR
//! `b = r ∨ kli2` uses MISTY1's emulation `x ∨ y = x ⊕ (¬x ∧ y)`
//! (`N = r`, `XorConst 1`, `And`, `A = r ⊕ N`); `l ⊕= rol16(b, 1)` folds
//! the rotation the same way. In **odd** rounds fl consumes fo's
//! *swapped* output (`(right << 16) | left`: fo leaves `left_f` in the
//! high slot, `right_f` in the low one, while the reference's fl reads
//! `l` = high = `right_f`), so there the l/r roles flip — `l` is the low
//! slot, `r` the high one.
//!
//! **fo** (working field, round index `n`, thirty-six layers): the
//! reference chain — `left ⊕= koi1[n]`, fi(`left`, `kii1[n]`),
//! `left ⊕= right`; `right ⊕= koi2[n]`, fi(`right`, `kii2[n]`),
//! `right ⊕= left`; `left ⊕= koi3[n]`, fi(`left`, `kii3[n]`),
//! `left ⊕= right` — with the fi subkeys read as plain `Xor` from the
//! `kprime` slots. The closing target XOR (folded into the swapped
//! `(right, left)` output) is appended by the round builder.
//!
//! **Rounds.** Eight: even `n` = copy `left` → W, fl(W, n) (normal
//! roles), fo(W, n), `right ⊕= result` (the swap folded: `right` high
//! ⊞= `Wr`, low ⊞= `Wl`); odd `n` = copy `right` → W, fo(W, n), fl(W, n)
//! (swapped roles — see above), `left ⊕= W` with the swap mapping (the
//! closing XOR takes `l'` — the left half's high — from the low slot).
//! `Kind::Feistel`, `FeedForward::None`, no final permutation.
//!
//! **KATs.** The 3GPP TS 35.203 §4.1 `kasumi_testset_1` vector documented
//! in `symmetric/kasumi.rs` (key `2bd6459f82c5b300952c49104881ff48`, PT
//! `ea024714ad5c4d84` → CT `df1f9b251c0bf45f`), a 1000-pair seeded
//! fidelity gate against `Kasumi::encrypt_block`, fixed-key spot checks,
//! and the registry integration. The affine schedule is internal to the
//! cipher state (not observable through `expand_key_count`), so the
//! cipher-level KATs are the schedule's gate.

use super::{round, sbox_from_u8};
use crate::cryptanalysis::sbox::Sbox;
use crate::cryptanalysis::sym_ir::{
    ArxOp, Codec, FeedForward, KeySchedule, Kind, Layer, Primitive, SboxId,
};
use crate::symmetric::kasumi::{S7, S9};

/// State layout (word_bits = 1).
mod l {
    pub const K: usize = 64; // k[i] at K + 16i
    pub const KP: usize = 192; // kprime[i] at KP + 16i
    pub const KLI1: usize = 320; // kli1[i] at KLI1 + 16i
    pub const KOI1: usize = 448;
    pub const KOI2: usize = 576;
    pub const KOI3: usize = 704;
    pub const W: usize = 832; // working field: Wr at W..W+16, Wl at W+16..W+32
    pub const A: usize = 864; // fl temporaries
    pub const N: usize = 880;
    pub const STATE_BITS: usize = 896;
}

/// The FL/FO round constants `C[i]` (3GPP TS 35.202).
const C: [u16; 8] = [
    0x0123, 0x4567, 0x89AB, 0xCDEF, 0xFEDC, 0xBA98, 0x7654, 0x3210,
];

/// One Arx layer with the given ops (word_bits = 1).
fn arx1(ops: Vec<ArxOp>) -> Layer {
    Layer::Arx { word_bits: 1, ops }
}

/// The fi network on field `[F, F+16)` with the subkey in slot `KS`
/// (plain register `Xor` — the schedule is cipher-internal): ten layers.
fn fi_layers(f: usize, ks: usize) -> Vec<Layer> {
    let s9 = Layer::SboxParallel {
        sbox: SboxId(1),
        width_bits: 9,
        count: 1,
        bit_offset: f + 7,
    };
    let s7 = Layer::SboxParallel {
        sbox: SboxId(0),
        width_bits: 7,
        count: 1,
        bit_offset: f,
    };
    // cross: `nine` low 7 bits ^= `seven` (seven bits into nine's low 7).
    let cross_up = || {
        arx1(
            (0..7)
                .map(|j| ArxOp::Xor {
                    dst: f + 7 + j,
                    a: f + 7 + j,
                    b: f + j,
                })
                .collect(),
        )
    };
    // cross: `seven` ^= `nine` low 7 bits (the `& 0x7F` is automatic: the
    // seven field is 7 bits).
    let cross_down = || {
        arx1(
            (0..7)
                .map(|j| ArxOp::Xor {
                    dst: f + j,
                    a: f + j,
                    b: f + 7 + j,
                })
                .collect(),
        )
    };
    // key: seven ^= subkey >> 9 (7 bits); nine ^= subkey & 0x1FF (9 bits).
    let key = arx1(
        (0..7)
            .map(|j| ArxOp::Xor {
                dst: f + j,
                a: f + j,
                b: ks + 9 + j,
            })
            .chain((0..9).map(|j| ArxOp::Xor {
                dst: f + 7 + j,
                a: f + 7 + j,
                b: ks + j,
            }))
            .collect(),
    );
    // The rot-7 output repack: `(seven << 9) | nine` swaps the halves vs
    // the input layout — a left rotation by 7 on the 16-bit field.
    let mut perm = vec![0usize; l::STATE_BITS];
    for i in 0..l::STATE_BITS {
        perm[i] = i;
    }
    for t in 0..16 {
        perm[f + t] = f + (t + 7) % 16;
    }
    vec![
        s9.clone(),
        cross_up(),
        s7.clone(),
        cross_down(),
        key,
        s9,
        cross_up(),
        s7,
        cross_down(),
        Layer::Permute { perm },
    ]
}

/// The subkey slot references per the reference schedule:
/// `kli2[n] = kprime[(n+2)&7]`, `kii1[n] = kprime[(n+4)&7]`,
/// `kii2[n] = kprime[(n+3)&7]`, `kii3[n] = kprime[(n+7)&7]`.
fn kli2_slot(n: usize) -> usize {
    l::KP + 16 * ((n + 2) & 7)
}
fn kii1_slot(n: usize) -> usize {
    l::KP + 16 * ((n + 4) & 7)
}
fn kii2_slot(n: usize) -> usize {
    l::KP + 16 * ((n + 3) & 7)
}
fn kii3_slot(n: usize) -> usize {
    l::KP + 16 * ((n + 7) & 7)
}

/// One fl call on the working field `[WB, WB+32)` with round index `n`:
/// one Arx layer of 112 ops. `swap` flips the l/r roles: in odd rounds
/// fl consumes fo's *swapped* output (`(right << 16) | left` — fo leaves
/// `left_f` in the high slot and `right_f` in the low one, while the
/// reference's fl reads `l` = high = `right_f`), so there `l` is the low
/// slot and `r` the high one.
fn fl_layer(n: usize, swap: bool) -> Layer {
    let wb = l::W;
    let (wl, wr) = if swap {
        (wb, wb + 16) // l = low slot, r = high slot
    } else {
        (wb + 16, wb) // l = high slot, r = low slot
    };
    let a = l::A;
    let np = l::N;
    let kli1 = l::KLI1 + 16 * n;
    let kli2 = kli2_slot(n);
    let mut ops: Vec<ArxOp> = Vec::with_capacity(112);
    // A = l & kli1[n]
    ops.extend((0..16).map(|j| ArxOp::And {
        dst: a + j,
        a: wl + j,
        b: kli1 + j,
    }));
    // r ^= rol16(A, 1): r_j ^= A_(j+15) mod 16
    ops.extend((0..16).map(|j| ArxOp::Xor {
        dst: wr + j,
        a: wr + j,
        b: a + (j + 15) % 16,
    }));
    // b = r | kli2[n] = r ⊕ (¬r ∧ kli2): N = r, N ^= 1, N &= kli2, A = r ⊕ N
    ops.extend((0..16).map(|j| ArxOp::Copy {
        dst: np + j,
        src: wr + j,
    }));
    ops.extend((0..16).map(|j| ArxOp::XorConst {
        dst: np + j,
        value: 1,
    }));
    ops.extend((0..16).map(|j| ArxOp::And {
        dst: np + j,
        a: np + j,
        b: kli2 + j,
    }));
    ops.extend((0..16).map(|j| ArxOp::Xor {
        dst: a + j,
        a: wr + j,
        b: np + j,
    }));
    // l ^= rol16(b, 1): l_j ^= A_(j+15) mod 16
    ops.extend((0..16).map(|j| ArxOp::Xor {
        dst: wl + j,
        a: wl + j,
        b: a + (j + 15) % 16,
    }));
    arx1(ops)
}

/// One fo call on the working field with round index `n`: thirty-six
/// layers, ending with `left ⊕= right` (the closing target XOR is the
/// round builder's).
fn fo_layers(n: usize) -> Vec<Layer> {
    let wb = l::W;
    let wl = wb + 16; // left16 = high
    let wr = wb; // right16 = low
    let koi1 = l::KOI1 + 16 * n;
    let koi2 = l::KOI2 + 16 * n;
    let koi3 = l::KOI3 + 16 * n;
    let mut layers = Vec::with_capacity(36);
    // left ^= koi1[n]
    layers.push(arx1(
        (0..16)
            .map(|j| ArxOp::Xor {
                dst: wl + j,
                a: wl + j,
                b: koi1 + j,
            })
            .collect(),
    ));
    layers.extend(fi_layers(wl, kii1_slot(n)));
    // left ^= right
    layers.push(arx1(
        (0..16)
            .map(|j| ArxOp::Xor {
                dst: wl + j,
                a: wl + j,
                b: wr + j,
            })
            .collect(),
    ));
    // right ^= koi2[n]
    layers.push(arx1(
        (0..16)
            .map(|j| ArxOp::Xor {
                dst: wr + j,
                a: wr + j,
                b: koi2 + j,
            })
            .collect(),
    ));
    layers.extend(fi_layers(wr, kii2_slot(n)));
    // right ^= left
    layers.push(arx1(
        (0..16)
            .map(|j| ArxOp::Xor {
                dst: wr + j,
                a: wr + j,
                b: wl + j,
            })
            .collect(),
    ));
    // left ^= koi3[n]
    layers.push(arx1(
        (0..16)
            .map(|j| ArxOp::Xor {
                dst: wl + j,
                a: wl + j,
                b: koi3 + j,
            })
            .collect(),
    ));
    layers.extend(fi_layers(wl, kii3_slot(n)));
    // left ^= right
    layers.push(arx1(
        (0..16)
            .map(|j| ArxOp::Xor {
                dst: wl + j,
                a: wl + j,
                b: wr + j,
            })
            .collect(),
    ));
    layers
}

/// The copy-in layer: W ← the 32-bit half at `[half, half+32)`.
fn copy_in_layer(half: usize) -> Layer {
    arx1(
        (0..32)
            .map(|j| ArxOp::Copy {
                dst: l::W + j,
                src: half + j,
            })
            .collect(),
    )
}

/// The closing XOR of the working field into a target half. `swap` folds
/// fo's `(right << 16) | left` output (even rounds, target = right);
/// `false` is the plain layout (odd rounds: fo → fl, target = left).
fn xor_out_layer(target: usize, swap: bool) -> Layer {
    let (lo_src, hi_src) = if swap {
        (l::W + 16, l::W) // target low ^= left_final (Wl), high ^= right_final (Wr)
    } else {
        (l::W, l::W + 16) // target low ^= W low, high ^= W high
    };
    arx1(
        (0..16)
            .map(|j| ArxOp::Xor {
                dst: target + j,
                a: target + j,
                b: lo_src + j,
            })
            .chain((0..16).map(|j| ArxOp::Xor {
                dst: target + 16 + j,
                a: target + 16 + j,
                b: hi_src + j,
            }))
            .collect(),
    )
}

/// The round-1 setup: load the key, byte-swap into the `k` slots,
/// derive `kprime`, materialise the 32 rotated subkeys.
fn setup_layers() -> Vec<Layer> {
    let mut layers = Vec::with_capacity(7);
    // Load: the scratch is zero at eval start, so AddRoundKey loads.
    layers.push(Layer::AddRoundKey {
        round_key: 0,
        bit_offset: l::K,
    });
    // Byte-swap each 16-bit k word (the BE-u16 reading).
    let mut perm = vec![0usize; l::STATE_BITS];
    for i in 0..l::STATE_BITS {
        perm[i] = i;
    }
    for i in 0..8 {
        for j in 0..8 {
            perm[l::K + 16 * i + j] = l::K + 16 * i + 8 + j;
            perm[l::K + 16 * i + 8 + j] = l::K + 16 * i + j;
        }
    }
    layers.push(Layer::Permute { perm });
    // kprime = k ⊕ C.
    let mut ops: Vec<ArxOp> = Vec::with_capacity(256);
    for i in 0..8 {
        for j in 0..16 {
            ops.push(ArxOp::Copy {
                dst: l::KP + 16 * i + j,
                src: l::K + 16 * i + j,
            });
            ops.push(ArxOp::XorConst {
                dst: l::KP + 16 * i + j,
                value: ((C[i] >> j) & 1) as u64,
            });
        }
    }
    layers.push(arx1(ops));
    // The rotated subkey materialisations: out bit j = in bit (j + 16 - r) mod 16.
    let rotations: [(usize, usize, fn(usize) -> usize, u32); 4] = [
        (l::KLI1, 8, |i| i, 1),
        (l::KOI1, 8, |i| (i + 1) & 7, 5),
        (l::KOI2, 8, |i| (i + 5) & 7, 8),
        (l::KOI3, 8, |i| (i + 6) & 7, 13),
    ];
    for &(base, count, src_idx, rot) in &rotations {
        let mut ops: Vec<ArxOp> = Vec::with_capacity(16 * count);
        for i in 0..count {
            for j in 0..16 {
                ops.push(ArxOp::Copy {
                    dst: base + 16 * i + j,
                    src: l::K + 16 * src_idx(i) + (j + 16 - (rot as usize)) % 16,
                });
            }
        }
        layers.push(arx1(ops));
    }
    layers
}

/// KASUMI (64-bit block, 128-bit key, 8 rounds) as a [`Primitive`].
pub fn kasumi() -> Primitive {
    let mut rounds = Vec::with_capacity(8);
    for n in 0..8usize {
        let mut layers = Vec::with_capacity(40);
        if n.is_multiple_of(2) {
            // Even round: t = fl(left, n); t = fo(t, n); right ^= t.
            layers.push(copy_in_layer(0)); // left half
            layers.push(fl_layer(n, false));
            layers.extend(fo_layers(n));
            layers.push(xor_out_layer(32, true)); // right half, fo swap folded
        } else {
            // Odd round: t = fo(right, n); t = fl(t, n); left ^= t.
            // fo's output is `(right << 16) | left`, so fl reads its `l`
            // from the low slot (`swap`), and the closing XOR takes `l'`
            // (left half's high) from the low slot too — the swap mapping.
            layers.push(copy_in_layer(32)); // right half
            layers.extend(fo_layers(n));
            layers.push(fl_layer(n, true));
            layers.push(xor_out_layer(0, true)); // left half
        }
        if n == 0 {
            // The setup runs before everything in round 1.
            let mut setup = setup_layers();
            setup.append(&mut layers);
            layers = setup;
        }
        rounds.push(round(layers));
    }

    Primitive {
        name: "KASUMI".into(),
        block_bits: 64,
        key_bits: 128,
        scratch_bits: l::STATE_BITS - 64,
        block_codec: Codec::big(32),
        key_codec: Codec::BYTES,
        sboxes: vec![
            sbox_from_u8(7, &S7),
            Sbox::new(9, 9, S9.iter().map(|&v| v as u32).collect()).expect("S9 table"),
        ],
        rounds,
        key_schedule: KeySchedule::Independent {
            round_keys: 1,
            round_key_bits: 128,
        },
        feed_forward: FeedForward::None,
        kind: Kind::Feistel,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::sym_ir::eval;
    use crate::cryptanalysis::sym_ir::primitives::testutil::{h, rand_vec, rng, RANDOM_PAIRS};
    use crate::symmetric::kasumi::Kasumi;

    /// The 3GPP TS 35.203 §4.1 `kasumi_testset_1` vector documented in
    /// `symmetric/kasumi.rs` (and pinned by its in-file test).
    #[test]
    fn kasumi_known_vector() {
        let p = kasumi();
        p.validate().expect("primitive validates");
        let key = h("2bd6459f82c5b300952c49104881ff48");
        let pt = h("ea024714ad5c4d84");
        let ct = eval(&p, &key, &pt);
        assert_eq!(ct, h("df1f9b251c0bf45f"), "KASUMI known vector");
    }

    /// Fidelity gate: `RANDOM_PAIRS` seeded random (key, block) pairs
    /// against the reference implementation.
    #[test]
    fn kasumi_matches_reference_on_random_pairs() {
        let p = kasumi();
        let mut r = rng(0x4A5C0B1);
        for i in 0..RANDOM_PAIRS {
            let key = rand_vec(&mut r, 16);
            let pt = rand_vec(&mut r, 8);
            let k16: &[u8; 16] = key.as_slice().try_into().unwrap();
            let mut block = [0u8; 8];
            block.copy_from_slice(&pt);
            Kasumi::new(k16).encrypt_block(&mut block);
            let got = eval(&p, &key, &pt);
            assert_eq!(got, block, "reference mismatch on pair {i}");
        }
    }

    /// Deterministic spot checks beyond the random loop (fixed keys).
    #[test]
    fn kasumi_matches_reference_on_fixed_keys() {
        let p = kasumi();
        for key_hex in [
            "00000000000000000000000000000000",
            "ffffffffffffffffffffffffffffffff",
            "2bd6459f82c5b300952c49104881ff48",
        ] {
            let key = h(key_hex);
            for pt_hex in ["0000000000000000", "ffffffffffffffff", "ea024714ad5c4d84"] {
                let pt = h(pt_hex);
                let k16: &[u8; 16] = key.as_slice().try_into().unwrap();
                let mut block = [0u8; 8];
                block.copy_from_slice(&pt);
                Kasumi::new(k16).encrypt_block(&mut block);
                assert_eq!(eval(&p, &key, &pt), block, "key {key_hex} pt {pt_hex}");
            }
        }
    }

    /// Structure and registry integration: the registered name resolves,
    /// the metadata matches, and the registry default key encrypts
    /// exactly like the reference implementation.
    #[test]
    fn kasumi_registry_entry_works() {
        use crate::cryptanalysis::cipher_registry::{primitive_by_name, RegisteredCipher};
        use crate::cryptanalysis::sym_ir::Kind;
        let p = kasumi();
        assert_eq!(p.name, "KASUMI");
        assert_eq!(p.block_bytes(), 8);
        assert_eq!(p.key_bytes(), 16);
        assert_eq!(p.num_rounds(), 8);
        assert_eq!(p.kind, Kind::Feistel);
        assert_eq!(p.sboxes.len(), 2);

        let (rp, key) = primitive_by_name("kasumi").expect("kasumi registered");
        assert_eq!(rp.name, "KASUMI");
        let rc = RegisteredCipher::from_name("kasumi").expect("from_name");
        let pt = h("ea024714ad5c4d84");
        let k16: &[u8; 16] = key.as_slice().try_into().unwrap();
        let mut block = [0u8; 8];
        block.copy_from_slice(&pt);
        Kasumi::new(k16).encrypt_block(&mut block);
        assert_eq!(
            rc.encrypt(&pt),
            block,
            "registry default key matches reference"
        );
    }
}
