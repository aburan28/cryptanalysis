//! R3a: minimum number of active S-boxes of SKINNY-64 and GIFT-64 from both
//! trail engines, per round count, differential and linear.
//!
//! Engines compared (all read the same [`TrailModel`] of the IR, so they
//! share the IR's description of the cipher, not the search code):
//!
//! * **value**: [`Engine::Value`], the explicit-vector Matsui branch and
//!   bound over the DDT/LAT support (exact for 4-bit S-boxes);
//! * **word**: [`Engine::Word`], the truncated word-level branch and bound
//!   (a relaxation: a lower bound that need not be tight for non-MDS
//!   diffusion such as SKINNY's MixColumns or GIFT's bit permutation);
//! * **sat**: [`sat::min_active_sboxes`] with [`sat::Level::Bit`], the
//!   bit-level DDT/LAT-support CNF with a sequential-counter bound
//!   (exact).
//!
//! Independent control (no use of the trail module and none of the IR): the
//! `indep` module below recomputes the 1-, 2- and 3-round minima with a
//! hand-written DDT, LAT, GF(2) inverse-transpose and exhaustive
//! enumeration. Its inputs are typed into this file from the specifications:
//! the SKINNY-64 and GIFT S-boxes as nibble tables, SKINNY's ShiftRows and
//! MixColumns by hand, and GIFT-64's bit permutation from the closed formula
//! of the GIFT paper. A separate test asserts that these typed tables equal
//! the crate constants the IR imports, so a wrong crate constant is caught
//! instead of silently shared.
//!
//! No published figure is asserted here; every result is `[pcc:unverified]`.
//! The long table is `table_skinny_gift_two_engines` (`#[ignore]`).
//!
//! Measured table (this repository's engines, release build, one core, one
//! cell per process with a 600 s limit; `[pcc:unverified]`, not compared
//! with any published figure). Minimum active S-boxes; `-` = no result
//! inside 600 s (SAT) or 600 s / the node budget (value):
//!
//! | r | SKINNY diff (value / word / SAT) | SKINNY lin | GIFT diff | GIFT lin |
//! |---|---|---|---|---|
//! | 1 | 1 | 1 | 1 | 1 |
//! | 2 | 2 | 2 | 2 | 2 |
//! | 3 | 5 | 5 | 3 | 3 |
//! | 4 | 8 / 8 / 8 | 8 / 8 / 8 | 5 (word 4) | 5 (word 4) |
//! | 5 | - / 12 / 12 | - / 13 / 13 | 7 (word 5) | 7 (word 5) |
//! | 6 | - / 16 / 16 | - / 18 / 19 | 10 (word 6) | 9 (word 6) |
//! | 7 | - / 19 / 26 | - / 21 / 25 | 13 | 12 |
//! | 8 | - / 22 / 36 | - / 23 / 32 | 16 | 15 |
//! | 9 | - / 26 / 41 | - / 26 / 38 | 18 | 18 (value; SAT -) |
//! | 10 | - / 30 / - | - / 30 / 43 | 20 (value; SAT -) | 20 (value) |
//!
//! Beyond r = 10 only the value engine (GIFT) and the word engine finish:
//! GIFT value grows by 2 per round (r = 28: 56 diff, 56 lin); the word
//! engine gives r = 32: 106 (SKINNY diff), 111 (SKINNY lin) and exactly r
//! for GIFT. Where value and SAT both finished they agree in every cell
//! (GIFT r <= 9 diff, r <= 8 lin; SKINNY r = 4). They never disagree. The
//! word engine is a relaxation: equal to SAT for SKINNY differential through
//! r = 6 (16 = 16) and strictly below it from r = 7 (19 < 26); for SKINNY
//! linear it is equal through r = 5 and already below at r = 6 (18 < 19);
//! for GIFT it is strictly below from r = 4. The reason is in the model: it
//! keeps only which cells are active and ignores the DDT/LAT restrictions
//! of the S-box and the value-level cancellations across rounds (in
//! MixColumns and in the bit permutation).

use super::*;
use crate::cryptanalysis::sym_ir::primitives::{gift, skinny};
use crate::cryptanalysis::sym_ir::Primitive;
use crate::cryptanalysis::sym_techniques::trails::{differential, linear, sat};
use std::time::Instant;

// ── Independent exhaustive / DP control ────────────────────────────────

mod indep {
    //! Minimum active S-boxes for 1..=3 rounds of a 64-bit SPN with sixteen
    //! 4-bit S-boxes (cell `c` is bits `4c..4c+4` of a `u64`), by direct
    //! enumeration.
    //!
    //! Let `y1` be the output difference (mask) of the first S-box layer
    //! and `M` the linear map to the next S-box input (`M = L` for
    //! differentials, `M = L^{-T}` for linear masks). Since the S-box is
    //! bijective, cell `c` of the first layer is active iff `y1[c] != 0`,
    //! and every nonzero `y1[c]` has some compatible input. So
    //!
    //! * 2 rounds: `min over y1 != 0 of wt(y1) + wt(M y1)`;
    //! * 3 rounds: `x2 = M y1`; layer 2 has `wt(x2)` active cells whose
    //!   output values `y2[c]` range over the DDT row (LAT row) of
    //!   `x2[c]`; `x3 = M y2`; total `wt(y1) + wt(x2) + wt(x3)`.

    /// `cols[i]` = image of unit bit `i` under a GF(2)-linear map of `u64`.
    pub type Cols = [u64; 64];

    pub fn apply(cols: &Cols, x: u64) -> u64 {
        let mut o = 0;
        let mut v = x;
        while v != 0 {
            let i = v.trailing_zeros() as usize;
            o ^= cols[i];
            v &= v - 1;
        }
        o
    }

    pub fn transpose(cols: &Cols) -> Cols {
        let mut t = [0u64; 64];
        for (i, &c) in cols.iter().enumerate() {
            for (r, row) in t.iter_mut().enumerate() {
                if (c >> r) & 1 == 1 {
                    *row |= 1u64 << i;
                }
            }
        }
        t
    }

    /// Inverse by Gauss-Jordan on `[A | I]` stored as row pairs.
    pub fn inverse(cols: &Cols) -> Cols {
        // rows[r] = row r of A (bit i = A[r][i]) = transpose of `cols`.
        let rows = transpose(cols);
        let mut a: Vec<(u64, u64)> = (0..64).map(|r| (rows[r], 1u64 << r)).collect();
        for col in 0..64 {
            let piv = (col..64)
                .find(|&r| (a[r].0 >> col) & 1 == 1)
                .expect("singular linear layer");
            a.swap(col, piv);
            for r in 0..64 {
                if r != col && (a[r].0 >> col) & 1 == 1 {
                    let (x, y) = a[col];
                    a[r].0 ^= x;
                    a[r].1 ^= y;
                }
            }
        }
        // a[r].1 = row r of A^{-1}; convert to columns.
        let inv_rows: Cols = std::array::from_fn(|r| a[r].1);
        transpose(&inv_rows)
    }

    /// `post[a]` for `a in 1..16`: nonzero outputs `b` with a nonzero DDT
    /// (differential) or LAT (linear) entry, from the table `s` directly.
    pub fn post(s: &[u8; 16], linear: bool) -> Vec<Vec<u8>> {
        let par = |v: u32| (v.count_ones() & 1) as i32;
        (0..16u32)
            .map(|a| {
                if a == 0 {
                    return vec![];
                }
                (1..16u32)
                    .filter(|&b| {
                        if linear {
                            let t: i32 = (0..16u32)
                                .map(|z| 1 - 2 * (par(a & z) ^ par(b & s[z as usize] as u32)))
                                .sum();
                            t != 0
                        } else {
                            (0..16u32).any(|z| s[z as usize] ^ s[(z ^ a) as usize] == b as u8)
                        }
                    })
                    .map(|b| b as u8)
                    .collect()
            })
            .collect()
    }

    pub fn wt(x: u64) -> u32 {
        (0..16).filter(|c| (x >> (4 * c)) & 0xF != 0).count() as u32
    }

    /// All nonzero vectors with exactly `w` active cells, as a callback.
    fn for_each_weight(w: usize, f: &mut dyn FnMut(u64)) {
        fn rec(start: usize, left: usize, acc: u64, f: &mut dyn FnMut(u64)) {
            if left == 0 {
                f(acc);
                return;
            }
            for c in start..=(16 - left) {
                for v in 1..16u64 {
                    rec(c + 1, left - 1, acc | (v << (4 * c)), f);
                }
            }
        }
        rec(0, w, 0, f);
    }

    /// Two-round minimum.
    pub fn min2(m: &Cols) -> u32 {
        for total in 2u32.. {
            for w in 1..total {
                let mut hit = false;
                for_each_weight(w as usize, &mut |y1| {
                    if wt(y1) + wt(apply(m, y1)) <= total {
                        hit = true;
                    }
                });
                if hit {
                    return total;
                }
            }
        }
        unreachable!()
    }

    /// Three-round minimum, exhaustive over trails of total weight at most
    /// `cap` (so `y1` has weight at most `cap - 2`); `None` if none exists.
    pub fn min3(m: &Cols, post: &[Vec<u8>], cap: u32) -> Option<u32> {
        let mut best: Option<u32> = None;
        for w1 in 1..=cap.saturating_sub(2) {
            for_each_weight(w1 as usize, &mut |y1| {
                let x2 = apply(m, y1);
                let w2 = wt(x2);
                if w1 + w2 + 1 > best.map_or(cap, |b| b - 1) {
                    return;
                }
                // Enumerate y2 over the DDT (LAT) rows of the active cells of x2.
                let cells: Vec<usize> = (0..16).filter(|c| (x2 >> (4 * c)) & 0xF != 0).collect();
                let mut stack = vec![(0usize, 0u64)];
                while let Some((i, acc)) = stack.pop() {
                    if i == cells.len() {
                        let tot = w1 + w2 + wt(apply(m, acc));
                        if tot <= best.map_or(cap, |b| b - 1) {
                            best = Some(tot);
                        }
                        continue;
                    }
                    let c = cells[i];
                    let a = ((x2 >> (4 * c)) & 0xF) as usize;
                    for &b in &post[a] {
                        stack.push((i + 1, acc | ((b as u64) << (4 * c))));
                    }
                }
            });
            // Any trail with a larger y1 weight costs at least w1 + 3.
            if let Some(b) = best {
                if b <= w1 + 3 {
                    break;
                }
            }
        }
        best
    }
}

/// SKINNY linear layer `MixColumns * ShiftRows` on cell `c = 4 row + col`
/// (cell `c` at bits `4c..4c+4`): ShiftRows rotates row `r` right by `r`,
/// MixColumns maps a column `(a, b, c, d)` to `(a^c^d, a, b^c, a^c)`
/// (SKINNY, Beierle et al., eprint 2016/660, as implemented by
/// `symmetric::skinny`).
fn skinny_layer() -> indep::Cols {
    let mut cols = [0u64; 64];
    for (i, col) in cols.iter_mut().enumerate() {
        let (cell, k) = (i / 4, i % 4);
        let (r, c) = (cell / 4, cell % 4);
        // ShiftRows: old (r, c) moves to (r, (c + r) % 4).
        let c1 = (c + r) % 4;
        // MixColumns on column c1: output rows fed by input row r.
        let outs: &[usize] = match r {
            0 => &[0, 1, 3],
            1 => &[2],
            2 => &[0, 2, 3],
            _ => &[0],
        };
        for &o in outs {
            *col ^= 1u64 << (4 * (4 * o + c1) + k);
        }
    }
    cols
}

/// SKINNY-64 S-box S4, typed from the specification (`c6901a2b385d4e7f`).
const SKINNY_S4: [u8; 16] = [
    0xc, 0x6, 0x9, 0x0, 0x1, 0xa, 0x2, 0xb, 0x3, 0x8, 0x5, 0xd, 0x4, 0xe, 0x7, 0xf,
];

/// GIFT S-box GS, typed from the specification (`1a4c6f392db7508e`).
const GIFT_GS: [u8; 16] = [
    0x1, 0xa, 0x4, 0xc, 0x6, 0xf, 0x3, 0x9, 0x2, 0xd, 0xb, 0x7, 0x5, 0x0, 0x8, 0xe,
];

/// GIFT-64 bit permutation from the closed formula of the GIFT paper:
/// `P64(i) = 4 floor(i/16) + 16 ((3 floor((i mod 16)/4) + (i mod 4)) mod 4)
/// + (i mod 4)`.
fn gift64_perm(i: usize) -> usize {
    4 * (i / 16) + 16 * ((3 * ((i % 16) / 4) + (i % 4)) % 4) + (i % 4)
}

/// The independent tables equal the crate constants (the only place this
/// file reads them), so a wrong crate constant is caught, not shared.
#[test]
fn skinny_gift_typed_constants_match_crate() {
    assert_eq!(SKINNY_S4, crate::symmetric::skinny::S4);
    assert_eq!(GIFT_GS, crate::symmetric::gift::GS);
    for i in 0..64 {
        assert_eq!(
            gift64_perm(i),
            crate::symmetric::gift::P64[i] as usize,
            "P64[{i}]"
        );
    }
}

fn gift_layer() -> indep::Cols {
    std::array::from_fn(|i| 1u64 << gift64_perm(i))
}

/// Linear map applied between S-box layers in direction `dir`: `L` for
/// differentials, `L^{-T}` for linear masks.
fn indep_map(l: &indep::Cols, dir: Direction) -> indep::Cols {
    match dir {
        Direction::Differential => *l,
        Direction::Linear => indep::transpose(&indep::inverse(l)),
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Eng {
    Value,
    Word,
    SatBit,
}

fn primitive(cipher: &str, r: usize) -> Primitive {
    match cipher {
        "skinny64" => skinny::reduced_64_64(r),
        "gift64" => gift::reduced_64(r),
        _ => panic!("unknown cipher {cipher}"),
    }
}

/// One cell of the table: minimum (or the error text) and wall seconds.
fn run_cell(
    cipher: &str,
    r: usize,
    dir: Direction,
    eng: Eng,
    node_budget: u64,
    conflict_budget: u64,
) -> (Result<u32, String>, f64) {
    let p = primitive(cipher, r);
    let t = Instant::now();
    let res = match eng {
        Eng::Value | Eng::Word => {
            let opts = SearchOptions {
                engine: if eng == Eng::Value {
                    Engine::Value
                } else {
                    Engine::Word
                },
                node_budget,
                with_concrete: false,
            };
            let f = if dir == Direction::Differential {
                differential::min_active_sboxes
            } else {
                linear::min_active_sboxes
            };
            f(&p, r, &opts).map(|x| x.min_active)
        }
        Eng::SatBit => sat::min_active_sboxes(
            &p,
            r,
            dir,
            &sat::SatOptions {
                level: sat::Level::Bit,
                conflict_budget,
            },
        )
        .map(|x| x.min_active),
    };
    (res.map_err(|e| e.to_string()), t.elapsed().as_secs_f64())
}

/// Rounds for which all engines finish in seconds in release mode.
/// (Chosen from the measured table; see the PR report.)
const QUICK_ROUNDS: usize = 3;

#[test]
fn skinny_gift_two_engines_agree_on_small_rounds() {
    for cipher in ["skinny64", "gift64"] {
        for dir in [Direction::Differential, Direction::Linear] {
            for r in 1..=QUICK_ROUNDS {
                let (v, tv) = run_cell(cipher, r, dir, Eng::Value, 200_000_000, 0);
                let (s, ts) = run_cell(cipher, r, dir, Eng::SatBit, 0, 5_000_000);
                eprintln!(
                    "{cipher} {dir:?} r={r}: value {v:?} ({tv:.2}s) sat-bit {s:?} ({ts:.2}s)"
                );
                assert_eq!(v, s, "{cipher} {dir:?} r={r}: value vs SAT");
            }
        }
    }
}

/// The word-level engine is a relaxation: never above the exact value, and
/// reported here (not required to be tight).
#[test]
fn skinny_gift_word_engine_is_a_lower_bound() {
    for cipher in ["skinny64", "gift64"] {
        for dir in [Direction::Differential, Direction::Linear] {
            for r in 1..=QUICK_ROUNDS {
                let (v, _) = run_cell(cipher, r, dir, Eng::Value, 200_000_000, 0);
                let (w, tw) = run_cell(cipher, r, dir, Eng::Word, 200_000_000, 0);
                eprintln!("{cipher} {dir:?} r={r}: value {v:?} word {w:?} ({tw:.2}s)");
                assert!(w.unwrap() <= v.unwrap(), "{cipher} {dir:?} r={r}");
            }
        }
    }
}

/// Hand-written enumeration against the value engine and SAT for 1, 2 and 3
/// rounds, differential and linear.
#[test]
fn skinny_gift_small_rounds_match_independent_enumeration() {
    for (cipher, l) in [("skinny64", skinny_layer()), ("gift64", gift_layer())] {
        let s: [u8; 16] = if cipher == "skinny64" {
            SKINNY_S4
        } else {
            GIFT_GS
        };
        for dir in [Direction::Differential, Direction::Linear] {
            let m = indep_map(&l, dir);
            let post = indep::post(&s, dir == Direction::Linear);
            let (v1, _) = run_cell(cipher, 1, dir, Eng::Value, 1_000_000, 0);
            assert_eq!(v1, Ok(1));
            let e2 = indep::min2(&m);
            let e3 = indep::min3(&m, &post, 6);
            let (v2, _) = run_cell(cipher, 2, dir, Eng::Value, 100_000_000, 0);
            let (s2, _) = run_cell(cipher, 2, dir, Eng::SatBit, 0, 5_000_000);
            let (v3, _) = run_cell(cipher, 3, dir, Eng::Value, 200_000_000, 0);
            let (s3, _) = run_cell(cipher, 3, dir, Eng::SatBit, 0, 5_000_000);
            eprintln!(
                "{cipher} {dir:?}: indep r2={e2} r3={e3:?}; value r2={v2:?} r3={v3:?}; sat r2={s2:?} r3={s3:?}"
            );
            assert_eq!(v2, Ok(e2), "{cipher} {dir:?} r=2 value vs enumeration");
            assert_eq!(s2, Ok(e2), "{cipher} {dir:?} r=2 SAT vs enumeration");
            let e3 = e3.expect("3-round minimum above the enumeration cap");
            assert_eq!(v3, Ok(e3), "{cipher} {dir:?} r=3 value vs enumeration");
            assert_eq!(s3, Ok(e3), "{cipher} {dir:?} r=3 SAT vs enumeration");
        }
    }
}

/// Measured values (see the module docs; not published figures): rounds 4..=6
/// are cheap enough to pin. GIFT: value and SAT agree; SKINNY: SAT only
/// (the value engine needs minutes), with the word relaxation never above.
#[test]
fn skinny_gift_rounds_4_to_6_pinned_measurements() {
    let gift = [
        (Direction::Differential, [5u32, 7, 10]),
        (Direction::Linear, [5, 7, 9]),
    ];
    for (dir, want) in gift {
        for (i, r) in (4..=6).enumerate() {
            let (v, _) = run_cell("gift64", r, dir, Eng::Value, 1_000_000_000, 0);
            let (s, _) = run_cell("gift64", r, dir, Eng::SatBit, 0, 20_000_000);
            assert_eq!(v, Ok(want[i]), "gift64 {dir:?} r={r} value");
            assert_eq!(s, Ok(want[i]), "gift64 {dir:?} r={r} SAT");
        }
    }
    let skinny = [
        (Direction::Differential, [8u32, 12, 16]),
        (Direction::Linear, [8, 13, 19]),
    ];
    for (dir, want) in skinny {
        for (i, r) in (4..=6).enumerate() {
            let (s, _) = run_cell("skinny64", r, dir, Eng::SatBit, 0, 20_000_000);
            let (w, _) = run_cell("skinny64", r, dir, Eng::Word, 1_000_000_000, 0);
            assert_eq!(s, Ok(want[i]), "skinny64 {dir:?} r={r} SAT");
            assert!(w.unwrap() <= want[i], "skinny64 {dir:?} r={r} word");
        }
    }
}

/// Long table. Environment: `TRAILS_CELLS=cipher:dir:engine:r[,...]` with
/// cipher `skinny64|gift64`, dir `diff|lin`, engine `value|word|sat`;
/// `TRAILS_NODES` (default 6e9) and `TRAILS_CONFLICTS` (default 2e7) bound
/// the value/word and SAT searches. Prints one `CELL` line per cell.
#[test]
#[ignore = "long: run cells with TRAILS_CELLS, see the doc comment"]
fn table_skinny_gift_two_engines() {
    let env_u64 = |k: &str, d: u64| {
        std::env::var(k)
            .ok()
            .and_then(|v| v.parse::<f64>().ok())
            .map_or(d, |v| v as u64)
    };
    let nodes = env_u64("TRAILS_NODES", 6_000_000_000);
    let conflicts = env_u64("TRAILS_CONFLICTS", 20_000_000);
    let cells = std::env::var("TRAILS_CELLS").unwrap_or_else(|_| {
        "skinny64:diff:value:4,skinny64:diff:sat:4,gift64:diff:value:4,gift64:diff:sat:4".into()
    });
    for cell in cells.split(',') {
        let f: Vec<&str> = cell.split(':').collect();
        let dir = if f[1] == "diff" {
            Direction::Differential
        } else {
            Direction::Linear
        };
        let eng = match f[2] {
            "value" => Eng::Value,
            "word" => Eng::Word,
            _ => Eng::SatBit,
        };
        let r: usize = f[3].parse().unwrap();
        let (res, secs) = run_cell(f[0], r, dir, eng, nodes, conflicts);
        println!("CELL {cell} -> {res:?} in {secs:.1}s [pcc:unverified]");
    }
}
