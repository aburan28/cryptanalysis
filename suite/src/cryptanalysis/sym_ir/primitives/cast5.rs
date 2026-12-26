//! CAST-128 / CAST5 (RFC 2144; Adams 1997) as a [`Primitive`], matching
//! `symmetric::cast5::Cast5` for the 16-byte-key / 16-round
//! parameterization.
//!
//! CAST5 is the last cipher unlocked by the two vocabulary extensions:
//! its round function mixes a 32-bit half with a 32-bit masking subkey
//! `Km` and a 5-bit rotation subkey `Kr`, then runs the result through
//! **four 8→32 S-boxes** (`S1..S4` — arbitrary tables, the `SboxLookup`
//! capability) combined with add/xor/sub (mod 2^32), and rotates by
//! `Kr` — a **key-dependent rotation amount** (`RotlKey`). Three round
//! functions cycle: `f1 = add/xor/sub`, `f2 = xor/sub/add`, `f3 =
//! sub/add/xor` (round `i` uses type `i mod 3`).
//!
//! **Key schedule** — the complex one. The reference (RFC 2144 §2.4)
//! runs two outer iterations over four 32-bit words `x` (the key, loaded
//! big-endian — the key codec gives this for free) and `z`, each
//! iteration: Phase A (z from x), K1..K4 (from z), Phase B (x from z),
//! K5..K8 (from x), Phase A′ (the same equations repeated), K9..K12
//! (different taps), Phase B′ (repeated), K13..K16 (different taps).
//! Every formula is `base ⊕ S5[t1] ⊕ S6[t2] ⊕ S7[t3] ⊕ S8[t4] ⊕ S?[t5]`
//! (the K formulas have no base term), where `S?[ti]` is an 8→32
//! lookup at a **byte tap** — byte `ti` of the 16 big-endian bytes of
//! the `x` or `z` bank. The whole schedule is transcribed below as a
//! formula table ([`FORMULAS`]) and generated: per formula, five
//! `SboxLookup` layers (each writing its 32-bit result to one of five
//! scratch slots) plus one Arx layer accumulating the XOR chain into
//! the accumulator and the target. The `kr[i] = all[16+i] & 0x1f`
//! masking happens at extraction (an `And` against a `31` mask
//! register).
//!
//! **Schedule register** (word_bits 32, 1600 bits): `x[0..4]` at 0..128
//! (the loaded key), `z[0..4]` at 128..256, the accumulator at
//! 256..288, five lookup scratch slots at 288..448, the `31` mask
//! register at 448..480, `all_km[0..16]` at 480..1008, `all_kr[0..16]`
//! at 1008..1536, and the 64-bit extraction window at 1536..1600.
//! Step 0 is the mega-step (mask init + both outer iterations, ~385
//! layers); steps 1..16 extract the round-key pairs `(Km[j], Kr[j] &
//! 31)`. The loaded register's window is zero, so **rk0 is the zero
//! dummy** and round `i` references round key `i + 1` (words 0/1 =
//! `Km[i]`/`Kr[i]` — the SEED/RC5 window-pair convention).
//!
//! **Cipher** (`Codec::big(32)`; `l` at 0..32, `r` at 32..64; scratch:
//! the mix register, four S-box output slots, the accumulator and the
//! two's-complement register). Each round: the mix (`Copy` + `AddKey` /
//! `XorKey` for f1/f2; the two's-complement identity `−r = (~r) + 1` +
//! `AddKey` for f3) and the `RotlKey` by `Kr[i]` fold into one layer;
//! four `SboxLookup` layers tap the four bytes of the rotated value
//! (MSB-first: `a`, `b`, `c`, `dd`); one layer combines per the f type
//! (the subtractions via two's complement) and runs the Feistel
//! (save old `r`, `new r = old l ⊕ f`, `new l = old r`). Sixteen
//! rounds, then the output `Permute` swapping the halves (`C = (R, L)`).
//!
//! **KATs.** The reference's test vectors, a 1000-pair seeded fidelity
//! gate against `Cast5::encrypt_block` (16-byte keys), a round-key KAT
//! comparing the expanded window pairs against the reference's
//! `key_schedule` output directly (the reference is the authority for
//! the 160-lookup transcription), and the registry integration.

use super::round;
use crate::cryptanalysis::sbox::Sbox;
use crate::cryptanalysis::sym_ir::{
    ArxOp, Codec, FeedForward, KeySchedule, Kind, Layer, Primitive, SboxId,
};
use crate::symmetric::cast5::{S1, S2, S3, S4, S5, S6, S7, S8};

/// The S-box id order in [`Primitive::sboxes`]: `S1..S8` = ids 0..8.
const S1_ID: usize = 0;
const S2_ID: usize = 1;
const S3_ID: usize = 2;
const S4_ID: usize = 3;
const S5_ID: usize = 4;
const S6_ID: usize = 5;
const S7_ID: usize = 6;
const S8_ID: usize = 7;

/// The schedule banks: `X` = the key words, `Z` = the working words.
const X_BANK: usize = 0;
const Z_BANK: usize = 1;

/// Schedule register layout (bits).
mod k {
    pub const X: usize = 0; // x[0..4], the loaded key
    pub const Z: usize = 128; // z[0..4]
    pub const ACC: usize = 256;
    pub const T0: usize = 288; // five lookup scratch slots (T0..T0+160)
    pub const MASK: usize = 448; // the 31 mask register
    pub const KM: usize = 480; // all_km[0..16] at 480..992
    pub const KR: usize = 992; // all_kr[0..16] at 992..1504
    pub const WIN: usize = 1504; // 64-bit window at 1504..1568 (regs 47, 48)
    pub const STATE_BITS: usize = 1568;
}

/// Cipher register indices (word_bits = 32).
mod c {
    pub const L: usize = 0;
    pub const R: usize = 1;
    pub const T: usize = 2; // the mix register
    pub const V1: usize = 3; // S1 output
    pub const V2: usize = 4;
    pub const V3: usize = 5;
    pub const V4: usize = 6;
    pub const ACC: usize = 7;
    pub const NEG: usize = 8;
    pub const STATE_BITS: usize = 288 + 64;
}

/// One formula: the target within an outer iteration (`None` = the
/// phase writes go to the bank word given by `tgt`), its base source
/// (`None` for the K formulas), and the five `(sbox id, bank, byte
/// tap)` lookups. `tgt` encodes: `(bank, word)` for the phase formulas
/// (z[i] / x[i]) and `K(n)` for the K formulas (all[base + n]).
#[derive(Clone, Copy)]
struct Formula {
    /// Target: `Some((bank, word))` for phase formulas; `None` for K
    /// formulas, which carry `k_index` instead.
    phase_target: Option<(usize, usize)>,
    /// The K-formula index 0..16 (target all[base + k_index]).
    k_index: Option<usize>,
    /// The base source: `Some((bank, word))`, or `None` (K formulas).
    base: Option<(usize, usize)>,
    lookups: [(usize, usize, usize); 5],
}

/// The 32 formulas of one outer iteration, in execution order (both
/// outer iterations run the same table; the K targets shift by 16).
/// Transcribed from RFC 2144 §2.4 / `symmetric::cast5::key_schedule`.
fn formulas() -> Vec<Formula> {
    let f = |phase_target, k_index, base, lookups| Formula {
        phase_target,
        k_index,
        base,
        lookups,
    };
    let z = |w: usize| Some((Z_BANK, w));
    let x = |w: usize| Some((X_BANK, w));
    vec![
        // Phase A: z from x.
        f(
            z(0),
            None,
            x(0),
            [
                (S5_ID, X_BANK, 13),
                (S6_ID, X_BANK, 15),
                (S7_ID, X_BANK, 12),
                (S8_ID, X_BANK, 14),
                (S7_ID, X_BANK, 8),
            ],
        ),
        f(
            z(1),
            None,
            x(2),
            [
                (S5_ID, Z_BANK, 0),
                (S6_ID, Z_BANK, 2),
                (S7_ID, Z_BANK, 1),
                (S8_ID, Z_BANK, 3),
                (S8_ID, X_BANK, 10),
            ],
        ),
        f(
            z(2),
            None,
            x(3),
            [
                (S5_ID, Z_BANK, 7),
                (S6_ID, Z_BANK, 6),
                (S7_ID, Z_BANK, 5),
                (S8_ID, Z_BANK, 4),
                (S5_ID, X_BANK, 9),
            ],
        ),
        f(
            z(3),
            None,
            x(1),
            [
                (S5_ID, Z_BANK, 10),
                (S6_ID, Z_BANK, 9),
                (S7_ID, Z_BANK, 11),
                (S8_ID, Z_BANK, 8),
                (S6_ID, X_BANK, 11),
            ],
        ),
        // K1..K4 (from z).
        f(
            None,
            Some(0),
            None,
            [
                (S5_ID, Z_BANK, 8),
                (S6_ID, Z_BANK, 9),
                (S7_ID, Z_BANK, 7),
                (S8_ID, Z_BANK, 6),
                (S5_ID, Z_BANK, 2),
            ],
        ),
        f(
            None,
            Some(1),
            None,
            [
                (S5_ID, Z_BANK, 10),
                (S6_ID, Z_BANK, 11),
                (S7_ID, Z_BANK, 5),
                (S8_ID, Z_BANK, 4),
                (S6_ID, Z_BANK, 6),
            ],
        ),
        f(
            None,
            Some(2),
            None,
            [
                (S5_ID, Z_BANK, 12),
                (S6_ID, Z_BANK, 13),
                (S7_ID, Z_BANK, 3),
                (S8_ID, Z_BANK, 2),
                (S7_ID, Z_BANK, 9),
            ],
        ),
        f(
            None,
            Some(3),
            None,
            [
                (S5_ID, Z_BANK, 14),
                (S6_ID, Z_BANK, 15),
                (S7_ID, Z_BANK, 1),
                (S8_ID, Z_BANK, 0),
                (S8_ID, Z_BANK, 12),
            ],
        ),
        // Phase B: x from z.
        f(
            x(0),
            None,
            z(2),
            [
                (S5_ID, Z_BANK, 5),
                (S6_ID, Z_BANK, 7),
                (S7_ID, Z_BANK, 4),
                (S8_ID, Z_BANK, 6),
                (S7_ID, Z_BANK, 0),
            ],
        ),
        f(
            x(1),
            None,
            z(0),
            [
                (S5_ID, X_BANK, 0),
                (S6_ID, X_BANK, 2),
                (S7_ID, X_BANK, 1),
                (S8_ID, X_BANK, 3),
                (S8_ID, Z_BANK, 2),
            ],
        ),
        f(
            x(2),
            None,
            z(1),
            [
                (S5_ID, X_BANK, 7),
                (S6_ID, X_BANK, 6),
                (S7_ID, X_BANK, 5),
                (S8_ID, X_BANK, 4),
                (S5_ID, Z_BANK, 1),
            ],
        ),
        f(
            x(3),
            None,
            z(3),
            [
                (S5_ID, X_BANK, 10),
                (S6_ID, X_BANK, 9),
                (S7_ID, X_BANK, 11),
                (S8_ID, X_BANK, 8),
                (S6_ID, Z_BANK, 3),
            ],
        ),
        // K5..K8 (from x).
        f(
            None,
            Some(4),
            None,
            [
                (S5_ID, X_BANK, 3),
                (S6_ID, X_BANK, 2),
                (S7_ID, X_BANK, 12),
                (S8_ID, X_BANK, 13),
                (S5_ID, X_BANK, 8),
            ],
        ),
        f(
            None,
            Some(5),
            None,
            [
                (S5_ID, X_BANK, 1),
                (S6_ID, X_BANK, 0),
                (S7_ID, X_BANK, 14),
                (S8_ID, X_BANK, 15),
                (S6_ID, X_BANK, 13),
            ],
        ),
        f(
            None,
            Some(6),
            None,
            [
                (S5_ID, X_BANK, 7),
                (S6_ID, X_BANK, 6),
                (S7_ID, X_BANK, 8),
                (S8_ID, X_BANK, 9),
                (S7_ID, X_BANK, 3),
            ],
        ),
        f(
            None,
            Some(7),
            None,
            [
                (S5_ID, X_BANK, 5),
                (S6_ID, X_BANK, 4),
                (S7_ID, X_BANK, 10),
                (S8_ID, X_BANK, 11),
                (S8_ID, X_BANK, 7),
            ],
        ),
        // Phase A' (the same equations as Phase A).
        f(
            z(0),
            None,
            x(0),
            [
                (S5_ID, X_BANK, 13),
                (S6_ID, X_BANK, 15),
                (S7_ID, X_BANK, 12),
                (S8_ID, X_BANK, 14),
                (S7_ID, X_BANK, 8),
            ],
        ),
        f(
            z(1),
            None,
            x(2),
            [
                (S5_ID, Z_BANK, 0),
                (S6_ID, Z_BANK, 2),
                (S7_ID, Z_BANK, 1),
                (S8_ID, Z_BANK, 3),
                (S8_ID, X_BANK, 10),
            ],
        ),
        f(
            z(2),
            None,
            x(3),
            [
                (S5_ID, Z_BANK, 7),
                (S6_ID, Z_BANK, 6),
                (S7_ID, Z_BANK, 5),
                (S8_ID, Z_BANK, 4),
                (S5_ID, X_BANK, 9),
            ],
        ),
        f(
            z(3),
            None,
            x(1),
            [
                (S5_ID, Z_BANK, 10),
                (S6_ID, Z_BANK, 9),
                (S7_ID, Z_BANK, 11),
                (S8_ID, Z_BANK, 8),
                (S6_ID, X_BANK, 11),
            ],
        ),
        // K9..K12 (from z, different taps).
        f(
            None,
            Some(8),
            None,
            [
                (S5_ID, Z_BANK, 3),
                (S6_ID, Z_BANK, 2),
                (S7_ID, Z_BANK, 12),
                (S8_ID, Z_BANK, 13),
                (S5_ID, Z_BANK, 9),
            ],
        ),
        f(
            None,
            Some(9),
            None,
            [
                (S5_ID, Z_BANK, 1),
                (S6_ID, Z_BANK, 0),
                (S7_ID, Z_BANK, 14),
                (S8_ID, Z_BANK, 15),
                (S6_ID, Z_BANK, 12),
            ],
        ),
        f(
            None,
            Some(10),
            None,
            [
                (S5_ID, Z_BANK, 7),
                (S6_ID, Z_BANK, 6),
                (S7_ID, Z_BANK, 8),
                (S8_ID, Z_BANK, 9),
                (S7_ID, Z_BANK, 2),
            ],
        ),
        f(
            None,
            Some(11),
            None,
            [
                (S5_ID, Z_BANK, 5),
                (S6_ID, Z_BANK, 4),
                (S7_ID, Z_BANK, 10),
                (S8_ID, Z_BANK, 11),
                (S8_ID, Z_BANK, 6),
            ],
        ),
        // Phase B' (the same equations as Phase B).
        f(
            x(0),
            None,
            z(2),
            [
                (S5_ID, Z_BANK, 5),
                (S6_ID, Z_BANK, 7),
                (S7_ID, Z_BANK, 4),
                (S8_ID, Z_BANK, 6),
                (S7_ID, Z_BANK, 0),
            ],
        ),
        f(
            x(1),
            None,
            z(0),
            [
                (S5_ID, X_BANK, 0),
                (S6_ID, X_BANK, 2),
                (S7_ID, X_BANK, 1),
                (S8_ID, X_BANK, 3),
                (S8_ID, Z_BANK, 2),
            ],
        ),
        f(
            x(2),
            None,
            z(1),
            [
                (S5_ID, X_BANK, 7),
                (S6_ID, X_BANK, 6),
                (S7_ID, X_BANK, 5),
                (S8_ID, X_BANK, 4),
                (S5_ID, Z_BANK, 1),
            ],
        ),
        f(
            x(3),
            None,
            z(3),
            [
                (S5_ID, X_BANK, 10),
                (S6_ID, X_BANK, 9),
                (S7_ID, X_BANK, 11),
                (S8_ID, X_BANK, 8),
                (S6_ID, Z_BANK, 3),
            ],
        ),
        // K13..K16 (from x, different taps).
        f(
            None,
            Some(12),
            None,
            [
                (S5_ID, X_BANK, 8),
                (S6_ID, X_BANK, 9),
                (S7_ID, X_BANK, 7),
                (S8_ID, X_BANK, 6),
                (S5_ID, X_BANK, 3),
            ],
        ),
        f(
            None,
            Some(13),
            None,
            [
                (S5_ID, X_BANK, 10),
                (S6_ID, X_BANK, 11),
                (S7_ID, X_BANK, 5),
                (S8_ID, X_BANK, 4),
                (S6_ID, X_BANK, 7),
            ],
        ),
        f(
            None,
            Some(14),
            None,
            [
                (S5_ID, X_BANK, 12),
                (S6_ID, X_BANK, 13),
                (S7_ID, X_BANK, 3),
                (S8_ID, X_BANK, 2),
                (S7_ID, X_BANK, 8),
            ],
        ),
        f(
            None,
            Some(15),
            None,
            [
                (S5_ID, X_BANK, 14),
                (S6_ID, X_BANK, 15),
                (S7_ID, X_BANK, 1),
                (S8_ID, X_BANK, 0),
                (S8_ID, X_BANK, 13),
            ],
        ),
    ]
}

/// The bit offset of byte tap `t` (0..16, the 16 big-endian bytes of a
/// bank) in a bank at `bank_base`: word `t/4`, byte `3 - t%4` of it.
fn tap_offset(bank_base: usize, t: usize) -> usize {
    bank_base + (t / 4) * 32 + 8 * (3 - t % 4)
}

/// The layers computing one formula (five `SboxLookup`s into the
/// scratch slots + the XOR-accumulate layer writing the target).
fn formula_layers(form: &Formula, k_base: usize) -> Vec<Layer> {
    let mut layers = Vec::with_capacity(6);
    for (i, &(id, bank, tap)) in form.lookups.iter().enumerate() {
        let bank_base = if bank == X_BANK { k::X } else { k::Z };
        layers.push(Layer::SboxLookup {
            sbox: SboxId(id),
            in_offset: tap_offset(bank_base, tap),
            out_offset: k::T0 + 32 * i,
        });
    }
    // The target register.
    let target = if let Some((bank, w)) = form.phase_target {
        let base = if bank == X_BANK { k::X } else { k::Z };
        base + 32 * w
    } else {
        // K formula: the outer iteration's all[] base.
        k_base + 32 * form.k_index.expect("K formula")
    };
    let mut ops: Vec<ArxOp> = Vec::with_capacity(7);
    match form.base {
        Some((bank, w)) => {
            let base = if bank == X_BANK { k::X } else { k::Z };
            ops.push(ArxOp::Copy {
                dst: k::ACC / 32,
                src: (base + 32 * w) / 32,
            });
            // t0..t3 into the accumulator; t4 lands via the final XOR
            // (which writes the target directly — XORing t4 twice would
            // cancel it).
            for i in 0..4 {
                ops.push(ArxOp::Xor {
                    dst: k::ACC / 32,
                    a: k::ACC / 32,
                    b: (k::T0 + 32 * i) / 32,
                });
            }
        }
        None => {
            // No base: the accumulator starts at the first lookup.
            ops.push(ArxOp::Copy {
                dst: k::ACC / 32,
                src: k::T0 / 32,
            });
            for i in 1..4 {
                ops.push(ArxOp::Xor {
                    dst: k::ACC / 32,
                    a: k::ACC / 32,
                    b: (k::T0 + 32 * i) / 32,
                });
            }
        }
    }
    // The final XOR writes the target directly.
    ops.push(ArxOp::Xor {
        dst: target / 32,
        a: k::ACC / 32,
        b: (k::T0 + 32 * 4) / 32,
    });
    layers.push(Layer::Arx { word_bits: 32, ops });
    layers
}

/// CAST5 (64-bit block, 128-bit key, 16 rounds) as a [`Primitive`].
pub fn cast5() -> Primitive {
    // ── key schedule ────────────────────────────────────────────────
    let mut steps: Vec<Vec<Layer>> = Vec::with_capacity(17);
    let mut mega: Vec<Layer> = Vec::with_capacity(400);
    // The 31 mask register.
    mega.push(Layer::Arx {
        word_bits: 32,
        ops: vec![ArxOp::AddConst {
            dst: k::MASK / 32,
            value: 31,
        }],
    });
    // Both outer iterations run the same formula table; the K targets
    // shift by 16 (all_km at k::KM, all_kr at k::KR).
    for k_base in [k::KM, k::KR] {
        for form in formulas() {
            mega.extend(formula_layers(&form, k_base));
        }
    }
    // The mega-step ends with the pair-0 copy into the window (rk1).
    mega.push(Layer::Arx {
        word_bits: 32,
        ops: vec![
            ArxOp::Copy {
                dst: k::WIN / 32,
                src: k::KM / 32,
            },
            ArxOp::Copy {
                dst: (k::WIN + 32) / 32,
                src: k::KR / 32,
            },
            ArxOp::And {
                dst: (k::WIN + 32) / 32,
                a: (k::WIN + 32) / 32,
                b: k::MASK / 32,
            },
        ],
    });
    steps.push(mega);
    // Steps 1..15: extract the round-key pairs (Km[j], Kr[j] & 31) for
    // j = 1..16 (rk_{j+1} = pair j; pair 0 came with the mega-step).
    for j in 1..16usize {
        steps.push(vec![Layer::Arx {
            word_bits: 32,
            ops: vec![
                ArxOp::Copy {
                    dst: k::WIN / 32,
                    src: (k::KM + 32 * j) / 32,
                },
                ArxOp::Copy {
                    dst: (k::WIN + 32) / 32,
                    src: (k::KR + 32 * j) / 32,
                },
                ArxOp::And {
                    dst: (k::WIN + 32) / 32,
                    a: (k::WIN + 32) / 32,
                    b: k::MASK / 32,
                },
            ],
        }]);
    }

    // ── cipher rounds ───────────────────────────────────────────────
    let mut rounds = Vec::with_capacity(17);
    for i in 0..16usize {
        let rk = i + 1;
        let ft = i % 3;
        let mut layers: Vec<Layer> = Vec::with_capacity(6);
        // The mix + the RotlKey by Kr[i] (one layer).
        let mut ops: Vec<ArxOp> = Vec::with_capacity(6);
        ops.push(ArxOp::Copy {
            dst: c::T,
            src: c::R,
        });
        match ft {
            0 => ops.push(ArxOp::AddKey {
                dst: c::T,
                round_key: rk,
                word: 0,
            }),
            1 => ops.push(ArxOp::XorKey {
                dst: c::T,
                round_key: rk,
                word: 0,
            }),
            // f3: t = km − r = (−r) + km, via the two's-complement identity.
            _ => {
                ops.push(ArxOp::XorConst {
                    dst: c::T,
                    value: 0xFFFF_FFFF,
                });
                ops.push(ArxOp::AddConst {
                    dst: c::T,
                    value: 1,
                });
                ops.push(ArxOp::AddKey {
                    dst: c::T,
                    round_key: rk,
                    word: 0,
                });
            }
        }
        ops.push(ArxOp::RotlKey {
            dst: c::T,
            src: c::T,
            round_key: rk,
            word: 1,
        });
        layers.push(Layer::Arx { word_bits: 32, ops });
        // The four S-box taps (MSB-first: a, b, c, dd at bits 88, 80,
        // 72, 64 of the mix register at 64..96).
        for (id, v) in [
            (S1_ID, c::V1),
            (S2_ID, c::V2),
            (S3_ID, c::V3),
            (S4_ID, c::V4),
        ] {
            layers.push(Layer::SboxLookup {
                sbox: SboxId(id),
                in_offset: 88 - 8 * (v - c::V1),
                out_offset: v * 32,
            });
        }
        // The combine (per f type, subtractions via two's complement)
        // + the Feistel (save old r; new r = old l ⊕ f; new l = old r).
        let mut ops: Vec<ArxOp> = Vec::with_capacity(11);
        match ft {
            // f1: ((S1 ^ S2) − S3) + S4
            0 => {
                ops.push(ArxOp::Copy {
                    dst: c::ACC,
                    src: c::V1,
                });
                ops.push(ArxOp::Xor {
                    dst: c::ACC,
                    a: c::ACC,
                    b: c::V2,
                });
                ops.push(ArxOp::Copy {
                    dst: c::NEG,
                    src: c::V3,
                });
                ops.push(ArxOp::XorConst {
                    dst: c::NEG,
                    value: 0xFFFF_FFFF,
                });
                ops.push(ArxOp::AddConst {
                    dst: c::NEG,
                    value: 1,
                });
                ops.push(ArxOp::Add {
                    dst: c::ACC,
                    a: c::ACC,
                    b: c::NEG,
                });
                ops.push(ArxOp::Add {
                    dst: c::ACC,
                    a: c::ACC,
                    b: c::V4,
                });
            }
            // f2: ((S1 − S2) + S3) ^ S4
            1 => {
                ops.push(ArxOp::Copy {
                    dst: c::ACC,
                    src: c::V1,
                });
                ops.push(ArxOp::Copy {
                    dst: c::NEG,
                    src: c::V2,
                });
                ops.push(ArxOp::XorConst {
                    dst: c::NEG,
                    value: 0xFFFF_FFFF,
                });
                ops.push(ArxOp::AddConst {
                    dst: c::NEG,
                    value: 1,
                });
                ops.push(ArxOp::Add {
                    dst: c::ACC,
                    a: c::ACC,
                    b: c::NEG,
                });
                ops.push(ArxOp::Add {
                    dst: c::ACC,
                    a: c::ACC,
                    b: c::V3,
                });
                ops.push(ArxOp::Xor {
                    dst: c::ACC,
                    a: c::ACC,
                    b: c::V4,
                });
            }
            // f3: ((S1 + S2) ^ S3) − S4
            _ => {
                ops.push(ArxOp::Copy {
                    dst: c::ACC,
                    src: c::V1,
                });
                ops.push(ArxOp::Add {
                    dst: c::ACC,
                    a: c::ACC,
                    b: c::V2,
                });
                ops.push(ArxOp::Xor {
                    dst: c::ACC,
                    a: c::ACC,
                    b: c::V3,
                });
                ops.push(ArxOp::Copy {
                    dst: c::NEG,
                    src: c::V4,
                });
                ops.push(ArxOp::XorConst {
                    dst: c::NEG,
                    value: 0xFFFF_FFFF,
                });
                ops.push(ArxOp::AddConst {
                    dst: c::NEG,
                    value: 1,
                });
                ops.push(ArxOp::Add {
                    dst: c::ACC,
                    a: c::ACC,
                    b: c::NEG,
                });
            }
        }
        // Feistel: save old r; new r = old l ⊕ f; new l = old r.
        ops.push(ArxOp::Copy {
            dst: c::T,
            src: c::R,
        });
        ops.push(ArxOp::Xor {
            dst: c::R,
            a: c::L,
            b: c::ACC,
        });
        ops.push(ArxOp::Copy {
            dst: c::L,
            src: c::T,
        });
        layers.push(Layer::Arx { word_bits: 32, ops });
        rounds.push(round(layers));
    }
    // The output: C = (R, L) — swap the two 32-bit block halves.
    let mut perm = vec![0usize; c::STATE_BITS];
    for i in 0..32 {
        perm[i] = 32 + i;
        perm[32 + i] = i;
    }
    for i in 64..c::STATE_BITS {
        perm[i] = i;
    }
    rounds.push(round(vec![Layer::Permute { perm }]));

    Primitive {
        name: "CAST5".into(),
        block_bits: 64,
        key_bits: 128,
        scratch_bits: 288,
        block_codec: Codec::big(32),
        key_codec: Codec::big(32),
        sboxes: vec![
            Sbox::new(8, 32, S1.to_vec()).expect("S1"),
            Sbox::new(8, 32, S2.to_vec()).expect("S2"),
            Sbox::new(8, 32, S3.to_vec()).expect("S3"),
            Sbox::new(8, 32, S4.to_vec()).expect("S4"),
            Sbox::new(8, 32, S5.to_vec()).expect("S5"),
            Sbox::new(8, 32, S6.to_vec()).expect("S6"),
            Sbox::new(8, 32, S7.to_vec()).expect("S7"),
            Sbox::new(8, 32, S8.to_vec()).expect("S8"),
        ],
        rounds,
        key_schedule: KeySchedule::Nonlinear {
            state_bits: k::STATE_BITS,
            steps,
            extract_offset: k::WIN,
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
    use crate::symmetric::cast5::{key_schedule, Cast5};

    /// The RFC 2144 Appendix B.1 128-bit-key vector documented in
    /// `symmetric/cast5.rs` (and pinned by its in-file test). The
    /// Primitive is the 16-round / 128-bit-key parameterization; the
    /// 80-/40-bit vectors use the 12-round short variant.
    #[test]
    fn cast5_known_vector() {
        let p = cast5();
        p.validate().expect("primitive validates");
        let key = h("0123456712345678234567893456789a");
        let pt = h("0123456789abcdef");
        let ct = eval(&p, &key, &pt);
        assert_eq!(ct, h("238b4fe5847e44b2"), "CAST5 known vector");
    }

    /// Fidelity gate: `RANDOM_PAIRS` seeded random (16-byte key, block)
    /// pairs against the reference implementation (the 16-round path).
    #[test]
    fn cast5_matches_reference_on_random_pairs() {
        let p = cast5();
        let mut r = rng(0xC457);
        for i in 0..RANDOM_PAIRS {
            let key = rand_vec(&mut r, 16);
            let pt = rand_vec(&mut r, 8);
            let k16: &[u8; 16] = key.as_slice().try_into().unwrap();
            let mut block = [0u8; 8];
            block.copy_from_slice(&pt);
            Cast5::new(k16).unwrap().encrypt_block(&mut block);
            let got = eval(&p, &key, &pt);
            assert_eq!(got, block, "reference mismatch on pair {i}");
        }
    }

    /// Deterministic spot checks beyond the random loop (fixed keys).
    #[test]
    fn cast5_matches_reference_on_fixed_keys() {
        let p = cast5();
        for key_hex in [
            "00000000000000000000000000000000",
            "ffffffffffffffffffffffffffffffff",
            "0123456712345678234567893456789a",
        ] {
            let key = h(key_hex);
            for pt_hex in ["0000000000000000", "ffffffffffffffff", "0123456789abcdef"] {
                let pt = h(pt_hex);
                let k16: &[u8; 16] = key.as_slice().try_into().unwrap();
                let mut block = [0u8; 8];
                block.copy_from_slice(&pt);
                Cast5::new(k16).unwrap().encrypt_block(&mut block);
                assert_eq!(eval(&p, &key, &pt), block, "key {key_hex} pt {pt_hex}");
            }
        }
    }

    /// The round-key KAT: the expanded window pairs must equal the
    /// reference's `key_schedule` output directly — the reference is the
    /// authority for the 160-lookup formula transcription.
    #[test]
    fn cast5_round_keys_match_reference_schedule() {
        let p = cast5();
        let key = h("0123456712345678234567893456789a");
        let k16: &[u8; 16] = key.as_slice().try_into().unwrap();
        let (km, kr) = key_schedule(k16);
        let rks = expand_key_count(&p, &key, 17);
        assert_eq!(rks.len(), 17, "rk0 dummy + 16 pairs");
        assert!(
            rks[0].iter().all(|&w| w == 0),
            "round key 0 is the zero dummy"
        );
        for j in 0..16usize {
            let want = vec![(km[j] as u64) | ((kr[j] as u64) << 32)];
            assert_eq!(rks[1 + j], want, "round key {} (round {j})", 1 + j);
        }
    }

    /// Structure and registry integration: the registered name resolves,
    /// the metadata matches, and the registry default key encrypts
    /// exactly like the reference implementation.
    #[test]
    fn cast5_registry_entry_works() {
        use crate::cryptanalysis::cipher_registry::{primitive_by_name, RegisteredCipher};
        use crate::cryptanalysis::sym_ir::Kind;
        let p = cast5();
        assert_eq!(p.name, "CAST5");
        assert_eq!(p.block_bytes(), 8);
        assert_eq!(p.key_bytes(), 16);
        assert_eq!(p.num_rounds(), 17, "16 rounds + the output swap");
        assert_eq!(p.kind, Kind::Feistel);
        assert_eq!(p.sboxes.len(), 8);

        let (rp, key) = primitive_by_name("cast5").expect("cast5 registered");
        assert_eq!(rp.name, "CAST5");
        let rc = RegisteredCipher::from_name("cast5").expect("from_name");
        let pt = h("0123456789abcdef");
        let k16: &[u8; 16] = key.as_slice().try_into().unwrap();
        let mut block = [0u8; 8];
        block.copy_from_slice(&pt);
        Cast5::new(k16).unwrap().encrypt_block(&mut block);
        assert_eq!(
            rc.encrypt(&pt),
            block,
            "registry default key matches reference"
        );
    }
}
