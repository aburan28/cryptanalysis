//! Camellia-128 (RFC 3713) as a [`Primitive`], matching
//! `symmetric::camellia::Camellia128`.
//!
//! **Layout.** State (192 bits): `L` = bits 0..64 and `R` = bits 64..128
//! (big-endian 64-bit words, [`Codec::big`]`(64)`), 64 scratch bits `T`.
//! The `F` function is `Copy T <- X`, `XorKey` of the subkey, eight byte
//! S-boxes on `T` ([`Layer::SboxParallel`], the four tables `s1..s4`
//! in the reference's lane order), and one [`Layer::LinearGf2`] that applies
//! the `P` byte-mixing and XORs the result into the other half. The Feistel
//! rounds are written without swaps (round `i` of a group of six is
//! `R ^= F(L)` for even `i`, `L ^= F(R)` for odd `i`, which after an even
//! number of rounds equals the reference's swapped form and after an odd
//! number holds its halves swapped). `FL` / `FL^-1`
//! are 32-bit [`Layer::Arx`] layers (AND, rotate and XOR; the OR is
//! `a ^ b ^ (a & b)`) after rounds 6 and 12. The last round of any
//! description ends with the post-whitening, preceded by the output swap
//! when the round count is even.
//!
//! **Cut semantics (FL layers).** The FL/FL^-1 layers are part of the
//! round group that ends at round 6 (resp. 12), so `reduced(6)` and
//! `reduced(12)` (registry `camellia128-6r`, `-12r`) *include* the
//! corresponding FL/FL^-1 layer before the post-whitening, and every cut
//! with `n >= 6` (resp. `n >= 12`) includes the first (resp. both) layers.
//! A cut that stops "just before FL" is not expressible; `-5r` and `-11r` are
//! the closest. Behaviour is deliberate and unchanged.
//!
//! **Round keys.** Each 128-bit round key is a pair of 64-bit subkeys
//! (word 0 first): index 0 = `kw1,kw2`, 1 = `k1,k2`, 2 = `k3,k4`, 3 =
//! `k5,k6`, 4 = `ke1,ke2`, 5 = `k7,k8`, 6 = `k9,k10`, 7 = `k11,k12`, 8 =
//! `ke3,ke4`, 9 = `k13,k14`, 10 = `k15,k16`, 11 = `k17,k18`, 12 =
//! `kw3,kw4`. The key schedule is a [`KeySchedule::Nonlinear`] 448-bit
//! register holding the current round key (words 0,1), `KL` (words 2,3),
//! `KA` (words 4,5) and a scratch word; the first update copies `KL`,
//! derives `KA` by four Feistel rounds with `Sigma1..Sigma4`, and every
//! later update loads the next round key as a rotation of `KL` / `KA`.

use super::round;
use crate::cryptanalysis::sbox::Sbox;
use crate::cryptanalysis::sym_ir::{
    ArxOp, Codec, FeedForward, Gf2Matrix, KeySchedule, Kind, Layer, Primitive, SboxId,
};
use crate::symmetric::camellia::{s1, s2, s3, s4};

const SIGMA: [u64; 4] = [
    0xA09E667F3BCC908B,
    0xB67AE8584CAA73B2,
    0xC6EF372FE94F82BE,
    0x54FF53A5F1D36F1C,
];

/// S-box table (`s1`..`s4` as ids 0..3) used by byte lane `lane` of `F`'s
/// input (lane 0 = least significant byte).
const LANE_SBOX: [usize; 8] = [0, 3, 2, 1, 3, 2, 1, 0];

/// `P`: output byte `y_i` is the XOR of the input bytes `t_j`, `j` in the
/// list (byte `t_j` is lane `7 - j`).
const P_ROWS: [&[usize]; 8] = [
    &[0, 2, 3, 5, 6, 7],
    &[0, 1, 3, 4, 6, 7],
    &[0, 1, 2, 4, 5, 7],
    &[1, 2, 3, 4, 5, 6],
    &[0, 1, 5, 6, 7],
    &[1, 2, 4, 6, 7],
    &[2, 3, 4, 5, 7],
    &[0, 3, 4, 5, 6],
];

/// The S-box layers on the 64-bit field at `t_off` (eight single boxes).
fn sbox_layers(t_off: usize) -> Vec<Layer> {
    (0..8)
        .map(|lane| Layer::SboxParallel {
            sbox: SboxId(LANE_SBOX[lane]),
            width_bits: 8,
            count: 1,
            bit_offset: t_off + 8 * lane,
        })
        .collect()
}

/// `state ^= P(T)` into the 64-bit field at `y_off`, `T` at `t_off`, on a
/// `n`-bit state (identity elsewhere).
fn p_matrix(n: usize, t_off: usize, y_off: usize) -> Gf2Matrix {
    let mut m = Gf2Matrix::identity(n);
    for (i, row) in P_ROWS.iter().enumerate() {
        for &j in row.iter() {
            for b in 0..8 {
                let out = y_off + 8 * (7 - i) + b;
                let inp = t_off + 8 * (7 - j) + b;
                let cur = m.get(out, inp);
                m.set(out, inp, !cur);
            }
        }
    }
    m
}

/// `FL` (`inverse = false`) or `FL^-1` on the 64-bit half at 32-bit words
/// `lo`, `lo + 1` of a six-word state, with key words from round key `rk`
/// (32-bit word `kw` = `kr`, `kw + 1` = `kl`). Scratch words 4 and 5.
fn fl_ops(lo: usize, rk: usize, kw: usize, inverse: bool) -> Vec<ArxOp> {
    let (xr, xl) = (lo, lo + 1);
    let load_key = |reg, word| {
        vec![
            ArxOp::Xor {
                dst: reg,
                a: reg,
                b: reg,
            },
            ArxOp::XorKey {
                dst: reg,
                round_key: rk,
                word,
            },
        ]
    };
    // xr ^= (xl & kl) <<< 1
    let mut and_part = vec![ArxOp::Copy { dst: 4, src: xl }];
    and_part.extend(load_key(5, kw + 1));
    and_part.extend([
        ArxOp::And { dst: 4, a: 4, b: 5 },
        ArxOp::Rotl {
            dst: 4,
            src: 4,
            k: 1,
        },
        ArxOp::Xor {
            dst: xr,
            a: xr,
            b: 4,
        },
    ]);
    // xl ^= xr | kr, with a | b = a ^ b ^ (a & b)
    let mut or_part = load_key(5, kw);
    or_part.extend([
        ArxOp::Copy { dst: 4, src: xr },
        ArxOp::And { dst: 4, a: 4, b: 5 },
        ArxOp::Xor {
            dst: 4,
            a: 4,
            b: xr,
        },
        ArxOp::Xor { dst: 4, a: 4, b: 5 },
        ArxOp::Xor {
            dst: xl,
            a: xl,
            b: 4,
        },
    ]);
    if inverse {
        or_part.extend(and_part);
        or_part
    } else {
        and_part.extend(or_part);
        and_part
    }
}

/// Rotate a 128-bit value (`hi || lo`) left by `n`: output bit `p` is input
/// bit `(p - n) mod 128`. Returns, for each output bit `p`, the input bit.
fn rot_src(n: usize, p: usize) -> usize {
    (p + 128 - n % 128) % 128
}

/// Subkey location: (round-key index, 64-bit word).
fn subkey(j: usize) -> (usize, usize) {
    // k_j, j = 1..=18
    const IDX: [usize; 9] = [1, 2, 3, 5, 6, 7, 9, 10, 11];
    (IDX[(j - 1) / 2], (j - 1) % 2)
}

/// Camellia-128 with `n` Feistel rounds (`1..=18`), the output swap (even `n`) and the
/// post-whitening after the last kept round; `reduced(18)` is the full
/// cipher.
pub fn reduced(n: usize) -> Primitive {
    assert!((1..=18).contains(&n), "n must be in 1..=18");
    let sbl = sbox_layers(128);
    let pm_into_r = p_matrix(192, 128, 64);
    let pm_into_l = p_matrix(192, 128, 0);
    // swap halves of the block, identity on T
    let mut swap: Vec<usize> = (0..192).collect();
    for i in 0..64 {
        swap[i] = 64 + i;
        swap[64 + i] = i;
    }
    let mut rounds = Vec::new();
    for j in 1..=n {
        let mut layers = Vec::new();
        if j == 1 {
            layers.push(Layer::AddRoundKey {
                round_key: 0,
                bit_offset: 0,
            });
        }
        let (rk, word) = subkey(j);
        // odd round numbers (1-based) act on R from L
        let (src, into) = if j % 2 == 1 {
            (0, &pm_into_r)
        } else {
            (1, &pm_into_l)
        };
        layers.push(Layer::Arx {
            word_bits: 64,
            ops: vec![
                ArxOp::Copy { dst: 2, src },
                ArxOp::XorKey {
                    dst: 2,
                    round_key: rk,
                    word,
                },
            ],
        });
        layers.extend(sbl.iter().cloned());
        layers.push(Layer::LinearGf2 {
            matrix: into.clone(),
        });
        if j == 6 || j == 12 {
            let rk = if j == 6 { 4 } else { 8 };
            layers.push(Layer::Arx {
                word_bits: 32,
                ops: fl_ops(0, rk, 0, false),
            });
            layers.push(Layer::Arx {
                word_bits: 32,
                ops: fl_ops(2, rk, 2, true),
            });
        }
        if j == n {
            // The swap-free form holds the reference's (L, R) swapped after
            // an odd number of rounds, which cancels the output swap.
            if n.is_multiple_of(2) {
                layers.push(Layer::Permute { perm: swap.clone() });
            }
            layers.push(Layer::AddRoundKey {
                round_key: 12,
                bit_offset: 0,
            });
        }
        rounds.push(round(layers));
    }

    // Key schedule register: regs (64-bit) 0,1 = round key; 2,3 = KL;
    // 4,5 = KA (D1, D2 while deriving); 6 = T.
    let sb = sbox_layers(384);
    let pk = |y: usize| p_matrix(448, 384, 64 * y);
    let mut step1 = vec![Layer::Arx {
        word_bits: 64,
        ops: vec![
            ArxOp::Copy { dst: 2, src: 0 },
            ArxOp::Copy { dst: 3, src: 1 },
            ArxOp::Copy { dst: 4, src: 0 },
            ArxOp::Copy { dst: 5, src: 1 },
        ],
    }];
    // d2 ^= F(d1, S1); d1 ^= F(d2, S2); d1 ^= KLh; d2 ^= KLl;
    // d2 ^= F(d1, S3); d1 ^= F(d2, S4)
    let f_round = |step: &mut Vec<Layer>, src: usize, dst: usize, sigma: u64| {
        step.push(Layer::Arx {
            word_bits: 64,
            ops: vec![
                ArxOp::Copy { dst: 6, src },
                ArxOp::XorConst {
                    dst: 6,
                    value: sigma,
                },
            ],
        });
        step.extend(sb.iter().cloned());
        step.push(Layer::LinearGf2 { matrix: pk(dst) });
    };
    f_round(&mut step1, 4, 5, SIGMA[0]);
    f_round(&mut step1, 5, 4, SIGMA[1]);
    step1.push(Layer::Arx {
        word_bits: 64,
        ops: vec![
            ArxOp::Xor { dst: 4, a: 4, b: 2 },
            ArxOp::Xor { dst: 5, a: 5, b: 3 },
        ],
    });
    f_round(&mut step1, 4, 5, SIGMA[2]);
    f_round(&mut step1, 5, 4, SIGMA[3]);
    step1.push(Layer::Arx {
        word_bits: 64,
        ops: vec![
            ArxOp::Copy { dst: 0, src: 4 },
            ArxOp::Copy { dst: 1, src: 5 },
        ],
    });
    // Later steps: round key = rotation of KL (bits 128..256) or KA
    // (bits 256..384) as a matrix.
    // The round key's word 0 (hi) is state bits 0..64 and word 1 (lo) is
    // bits 64..128; a 128-bit value `hi || lo` stored at base bit `b` has
    // integer position `q` at state bit `b + (q + 64) % 128` (hi word first).
    let loader = |hi: (usize, usize), lo: (usize, usize)| {
        let mut m = Gf2Matrix::identity(448);
        for p in 0..128 {
            m.set(p, p, false);
        }
        // round-key word 0 = hi 64 bits of the rotated value, stored at
        // bits 0..64 as integer bits 0..64; word 1 = lo at bits 64..128.
        for b in 0..64 {
            // hi word bit b is 128-bit position 64 + b of the rotated value
            m.set(b, src_bit(hi, 64 + b), true);
            m.set(64 + b, src_bit(lo, b), true);
        }
        m
    };
    let kl = |n: usize| (128usize, n);
    let ka = |n: usize| (256usize, n);
    let mut steps = vec![step1];
    for (hi, lo) in [
        (kl(15), kl(15)),   // 2: k3,k4
        (ka(15), ka(15)),   // 3: k5,k6
        (ka(30), ka(30)),   // 4: ke1,ke2
        (kl(45), kl(45)),   // 5: k7,k8
        (ka(45), kl(60)),   // 6: k9 (KA<<<45 hi), k10 (KL<<<60 lo)
        (ka(60), ka(60)),   // 7: k11,k12
        (kl(77), kl(77)),   // 8: ke3,ke4
        (kl(94), kl(94)),   // 9: k13,k14
        (ka(94), ka(94)),   // 10: k15,k16
        (kl(111), kl(111)), // 11: k17,k18
        (ka(111), ka(111)), // 12: kw3,kw4
    ] {
        steps.push(vec![Layer::LinearGf2 {
            matrix: loader(hi, lo),
        }]);
    }
    let sboxes = [s1 as fn(u8) -> u8, s2, s3, s4]
        .iter()
        .map(|f| {
            Sbox::new(8, 8, (0..=255u8).map(|x| f(x) as u32).collect()).expect("Camellia S-box")
        })
        .collect();
    Primitive {
        name: format!("Camellia-128-{n}r"),
        block_bits: 128,
        key_bits: 128,
        scratch_bits: 64,
        block_codec: Codec::big(64),
        key_codec: Codec::big(64),
        sboxes,
        rounds,
        key_schedule: KeySchedule::Nonlinear {
            state_bits: 448,
            steps,
            extract_offset: 0,
            round_key_bits: 128,
        },
        feed_forward: FeedForward::None,
        kind: Kind::Feistel,
    }
}

/// `src` is `(base bit of a 128-bit value, rotation)`: the state bit that
/// supplies integer position `q` of the value rotated left by `rot`.
fn src_bit(src: (usize, usize), q: usize) -> usize {
    src.0 + (rot_src(src.1, q) + 64) % 128
}

/// Full Camellia-128 (18 rounds, two `FL` layers).
pub fn camellia128() -> Primitive {
    reduced(18)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::sym_ir::eval;
    use crate::cryptanalysis::sym_ir::primitives::testutil::{h, rand_vec, rng, RANDOM_PAIRS};
    use crate::symmetric::camellia as r;

    /// Reduced-round reference with a round parameter: the reference
    /// module's `f`, `fl`, `fl_inv` over its own subkeys.
    fn reference(key: &[u8], pt: &[u8], n: usize) -> Vec<u8> {
        let c = r::Camellia128::new(key.try_into().unwrap());
        let mut l = u64::from_be_bytes(pt[0..8].try_into().unwrap()) ^ c.kw[0];
        let mut rr = u64::from_be_bytes(pt[8..16].try_into().unwrap()) ^ c.kw[1];
        for j in 1..=n {
            let nl = rr ^ r::f(l, c.k[j - 1]);
            rr = l;
            l = nl;
            if j == 6 {
                l = r::fl(l, c.ke[0]);
                rr = r::fl_inv(rr, c.ke[1]);
            }
            if j == 12 {
                l = r::fl(l, c.ke[2]);
                rr = r::fl_inv(rr, c.ke[3]);
            }
        }
        let mut out = (rr ^ c.kw[2]).to_be_bytes().to_vec();
        out.extend((l ^ c.kw[3]).to_be_bytes());
        out
    }

    #[test]
    fn rfc3713_vector_and_random() {
        let p = camellia128();
        p.validate().unwrap();
        // RFC 3713 Appendix A, as pinned by symmetric/camellia.rs tests.
        let k = h("0123456789abcdeffedcba9876543210");
        assert_eq!(eval(&p, &k, &k), h("67673138549669730857065648eabe43"));
        let mut g = rng(0x3101);
        for _ in 0..RANDOM_PAIRS {
            let (k, b) = (rand_vec(&mut g, 16), rand_vec(&mut g, 16));
            let mut blk: [u8; 16] = b.clone().try_into().unwrap();
            r::Camellia128::new(k.as_slice().try_into().unwrap()).encrypt_block(&mut blk);
            assert_eq!(eval(&p, &k, &b), blk.to_vec());
        }
    }

    #[test]
    fn reduced_matches_round_parameterised_reference() {
        let mut g = rng(0x3102);
        let (k, b) = (rand_vec(&mut g, 16), rand_vec(&mut g, 16));
        let mut blk: [u8; 16] = b.clone().try_into().unwrap();
        r::Camellia128::new(k.as_slice().try_into().unwrap()).encrypt_block(&mut blk);
        assert_eq!(reference(&k, &b, 18), blk.to_vec());
        for n in 1..=18usize {
            let p = reduced(n);
            p.validate().unwrap();
            for _ in 0..100 {
                let (k, b) = (rand_vec(&mut g, 16), rand_vec(&mut g, 16));
                assert_eq!(eval(&p, &k, &b), reference(&k, &b, n), "n={n}");
            }
        }
    }
}
