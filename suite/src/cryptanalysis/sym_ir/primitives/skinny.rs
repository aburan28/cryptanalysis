//! SKINNY-64/128 and SKINNY-128/128 as [`Primitive`]s (Beierle et al.,
//! CRYPTO 2016, eprint 2016/660), in the "key-only" usage of
//! `symmetric::skinny`: for the 64-bit block (SKINNY-64/128) the supplied
//! 128-bit key is `TK1 || TK2` with TK1 = key bytes 0..8 and TK2 = bytes
//! 8..16; for the 128-bit block the 128-bit key is TK1 alone.
//!
//! The 16 cells of the state are indexed `j = 4*row + col`. For 8-bit cells
//! cell `j` is state bits `8j..8j+8` and the codec is [`Codec::BYTES`]. For
//! 4-bit cells the reference reads a byte high nibble first, so cell `j` sits
//! at state bits `4*(j ^ 1)..+4` under [`Codec::BYTES`]; round-key cells use
//! the same layout. Round: `SubCells`, `AddConstants` (three
//! [`Layer::AddConst`]), `AddRoundTweakey` (round key = first eight cells of
//! `TK1 xor TK2`), `ShiftRows` ([`Layer::Permute`]), `MixColumns`
//! ([`Layer::LinearGf2`]).
//!
//! The tweakey schedule (cell permutation `P_T` and the 4-bit LFSR on
//! TK2) is GF(2)-linear in the tweakey, so it is a
//! [`KeySchedule::Linear`] matrix, derived here by running the schedule on
//! unit vectors.

use super::{round, sbox_from_u8};
use crate::cryptanalysis::sym_ir::{
    Codec, FeedForward, Gf2Matrix, KeySchedule, Kind, Layer, Primitive, SboxId,
};
use crate::symmetric::skinny::{P_T, S4, S8};

/// Bit offset of cell `j` for `w`-bit cells.
fn pos(j: usize, w: usize) -> usize {
    if w == 4 {
        4 * (j ^ 1)
    } else {
        8 * j
    }
}

/// The six-bit round-constant LFSR, `rc_1, rc_2, ...` (`rc_0 = 0`).
fn rcs(n: usize) -> Vec<u8> {
    let mut rc = 0u8;
    (0..n)
        .map(|_| {
            rc = ((rc << 1) ^ ((rc >> 5) & 1) ^ ((rc >> 4) & 1) ^ 1) & 0x3F;
            rc
        })
        .collect()
}

/// ShiftRows as a bit permutation: new cell `(r, c)` is old `(r, c - r)`.
fn shift_rows_perm(w: usize) -> Vec<usize> {
    let mut perm = vec![0usize; 16 * w];
    for r in 0..4 {
        for c in 0..4 {
            let (dst, src) = (4 * r + c, 4 * r + (c + 4 - r) % 4);
            for k in 0..w {
                perm[pos(dst, w) + k] = pos(src, w) + k;
            }
        }
    }
    perm
}

/// MixColumns `(a, b, c, d) -> (a^c^d, a, b^c, a^c)` per column.
fn mix_columns_matrix(w: usize) -> Gf2Matrix {
    let mut m = Gf2Matrix::zero(16 * w, 16 * w);
    // out row -> list of input rows
    let rows: [&[usize]; 4] = [&[0, 2, 3], &[0], &[1, 2], &[0, 2]];
    for col in 0..4 {
        for (orow, ins) in rows.iter().enumerate() {
            for &irow in *ins {
                for k in 0..w {
                    m.set(pos(4 * orow + col, w) + k, pos(4 * irow + col, w) + k, true);
                }
            }
        }
    }
    m
}

/// Tweakey schedule on cell arrays: `tks` holds TK1 (and TK2) as 16 cells
/// each; returns the first eight cells of the cell-wise XOR for `n` rounds.
fn schedule(tks: &mut [[u8; 16]], w: usize, n: usize) -> Vec<[u8; 8]> {
    let mut out = Vec::with_capacity(n);
    for _ in 0..n {
        let mut rk = [0u8; 8];
        for t in tks.iter() {
            for (i, c) in rk.iter_mut().enumerate() {
                *c ^= t[i];
            }
        }
        out.push(rk);
        for (z, t) in tks.iter_mut().enumerate() {
            let old = *t;
            for i in 0..16 {
                t[i] = old[P_T[i]];
            }
            if z == 1 {
                // 4-bit LFSR on the first two rows of TK2.
                for c in t.iter_mut().take(8) {
                    debug_assert_eq!(w, 4);
                    *c = ((*c << 1) & 0xF) | (((*c >> 3) ^ (*c >> 2)) & 1);
                }
            }
        }
    }
    out
}

fn build(name: &str, w: usize, tk_words: usize, total_rounds: usize, n: usize) -> Primitive {
    assert!(
        (1..=total_rounds).contains(&n),
        "n must be in 1..={total_rounds}"
    );
    let block_bits = 16 * w;
    let key_bits = block_bits * tk_words;
    let rkb = 8 * w;
    let sr = shift_rows_perm(w);
    let mc = mix_columns_matrix(w);
    let rounds = rcs(n)
        .into_iter()
        .enumerate()
        .map(|(i, rc)| {
            round(vec![
                Layer::SboxParallel {
                    sbox: SboxId(0),
                    width_bits: w,
                    count: 16,
                    bit_offset: 0,
                },
                Layer::AddConst {
                    bit_offset: pos(0, w),
                    bits: w,
                    value: (rc & 0xF) as u64,
                },
                Layer::AddConst {
                    bit_offset: pos(4, w),
                    bits: w,
                    value: ((rc >> 4) & 3) as u64,
                },
                Layer::AddConst {
                    bit_offset: pos(8, w),
                    bits: w,
                    value: 2,
                },
                Layer::AddRoundKey {
                    round_key: i,
                    bit_offset: 0,
                },
                Layer::Permute { perm: sr.clone() },
                Layer::LinearGf2 { matrix: mc.clone() },
            ])
        })
        .collect();
    // Linear schedule: run the cell-level schedule on each key bit.
    let mut matrix = Gf2Matrix::zero(n * rkb, key_bits);
    for b in 0..key_bits {
        let (cell_pos, bit) = (b / w, b % w);
        let cell = if w == 4 { cell_pos ^ 1 } else { cell_pos };
        let mut tks = vec![[0u8; 16]; tk_words];
        tks[cell / 16][cell % 16] = 1 << bit;
        for (r, rk) in schedule(&mut tks, w, n).iter().enumerate() {
            for (j, &c) in rk.iter().enumerate() {
                for t in 0..w {
                    if (c >> t) & 1 == 1 {
                        matrix.set(r * rkb + pos(j, w) + t, b, true);
                    }
                }
            }
        }
    }
    Primitive {
        name: format!("{name}-{n}r"),
        block_bits,
        key_bits,
        scratch_bits: 0,
        block_codec: Codec::BYTES,
        key_codec: Codec::BYTES,
        sboxes: vec![if w == 4 {
            sbox_from_u8(4, &S4)
        } else {
            sbox_from_u8(8, &S8)
        }],
        rounds,
        key_schedule: KeySchedule::Linear {
            matrix,
            round_key_bits: rkb,
        },
        feed_forward: FeedForward::None,
        kind: Kind::Spn,
    }
}

/// SKINNY-64/128 (TK2 key-only usage, 36 rounds) reduced to its first `n`
/// rounds (`1..=36`); `reduced_64_128(36)` is the full cipher of
/// `symmetric::skinny::Skinny64_128`.
pub fn reduced_64_128(n: usize) -> Primitive {
    build("SKINNY-64/128", 4, 2, 36, n)
}

/// SKINNY-128/128 (TK1 key-only usage, 40 rounds) reduced to its first `n`
/// rounds (`1..=40`).
pub fn reduced_128_128(n: usize) -> Primitive {
    build("SKINNY-128/128", 8, 1, 40, n)
}

/// SKINNY-64/64 (TK1 only, 32 rounds) reduced to its first `n` rounds
/// (`1..=32`). `symmetric::skinny` has no 64/64 variant; the description is
/// gated against a reference derived from that module's cell helpers (TK1
/// schedule only); the paper's SKINNY-64/64 vector is pinned in the tests
/// (`paper_vector_skinny64_64`).
pub fn reduced_64_64(n: usize) -> Primitive {
    build("SKINNY-64/64", 4, 1, 32, n)
}

/// Full SKINNY-64/64 (32 rounds), see [`reduced_64_64`].
pub fn skinny64_64() -> Primitive {
    reduced_64_64(32)
}

/// Full SKINNY-64/128 (`symmetric::skinny::Skinny64_128`).
pub fn skinny64_128() -> Primitive {
    reduced_64_128(36)
}

/// Full SKINNY-128/128 (`symmetric::skinny::Skinny128_128`).
pub fn skinny128_128() -> Primitive {
    reduced_128_128(40)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::sym_ir::primitives::testutil::{h, rand_vec, rng, RANDOM_PAIRS};
    use crate::cryptanalysis::sym_ir::{eval, eval_rounds};
    use crate::symmetric::skinny as r;

    const KEY64: &str = "9eb93640d088da6376a39d1c8bea71e1";
    const KEY128: &str = "4f55cfb0520cac52fd92c15f37073e93";

    #[test]
    fn paper_vectors() {
        // Appendix B vectors, as in symmetric/skinny.rs tests.
        assert_eq!(
            eval(&skinny64_128(), &h(KEY64), &h("cf16cfe8fd0f98aa")),
            h("6ceda1f43de92b9e")
        );
        assert_eq!(
            eval(
                &skinny128_128(),
                &h(KEY128),
                &h("f20adb0eb08b648a3b2eeed1f0adda14")
            ),
            h("22ff30d498ea62d7e45b476e33675b74")
        );
    }

    /// Independent reduced-round reference built from the reference
    /// module's cell helpers, with a round parameter.
    fn ref64(key: &[u8], pt: &[u8], n: usize) -> Vec<u8> {
        let mut st = r::bytes_to_nibbles(pt.try_into().unwrap());
        let mut tk1 = r::bytes_to_nibbles(key[..8].try_into().unwrap());
        let mut tk2 = r::bytes_to_nibbles(key[8..].try_into().unwrap());
        let mut rc = 0u8;
        for _ in 0..n {
            for c in st.iter_mut() {
                *c = r::S4[*c as usize];
            }
            rc = r::next_rc(rc);
            st[0] ^= rc & 0xF;
            st[4] ^= (rc >> 4) & 3;
            st[8] ^= 2;
            for i in 0..8 {
                st[i] ^= tk1[i] ^ tk2[i];
            }
            tk1 = r::permute_tk(&tk1);
            tk2 = r::permute_tk(&tk2);
            for c in tk2.iter_mut().take(8) {
                *c = r::lfsr2_4(*c);
            }
            r::shift_rows(&mut st);
            r::mix_columns(&mut st);
        }
        r::nibbles_to_bytes(&st).to_vec()
    }

    fn ref128(key: &[u8], pt: &[u8], n: usize) -> Vec<u8> {
        let mut st: [u8; 16] = pt.try_into().unwrap();
        let mut tk: [u8; 16] = key.try_into().unwrap();
        let mut rc = 0u8;
        for _ in 0..n {
            for c in st.iter_mut() {
                *c = r::S8[*c as usize];
            }
            rc = r::next_rc(rc);
            st[0] ^= rc & 0xF;
            st[4] ^= (rc >> 4) & 3;
            st[8] ^= 2;
            for i in 0..8 {
                st[i] ^= tk[i];
            }
            tk = r::permute_tk(&tk);
            r::shift_rows(&mut st);
            r::mix_columns(&mut st);
        }
        st.to_vec()
    }

    /// SKINNY-64/64: the TK1-only round function with the reference
    /// module's helpers, `n` rounds (these outputs are self-generated; the
    /// paper vector is pinned in `paper_vector_skinny64_64`).
    fn ref64_64(key: &[u8], pt: &[u8], n: usize) -> Vec<u8> {
        let mut st = r::bytes_to_nibbles(pt.try_into().unwrap());
        let mut tk = r::bytes_to_nibbles(key.try_into().unwrap());
        let mut rc = 0u8;
        for _ in 0..n {
            for c in st.iter_mut() {
                *c = r::S4[*c as usize];
            }
            rc = r::next_rc(rc);
            st[0] ^= rc & 0xF;
            st[4] ^= (rc >> 4) & 3;
            st[8] ^= 2;
            for i in 0..8 {
                st[i] ^= tk[i];
            }
            tk = r::permute_tk(&tk);
            r::shift_rows(&mut st);
            r::mix_columns(&mut st);
        }
        r::nibbles_to_bytes(&st).to_vec()
    }

    #[test]
    fn skinny64_64_matches_derived_reference() {
        let mut g = rng(0x5103);
        for n in [1usize, 2, 3, 8, 31, 32] {
            let p = reduced_64_64(n);
            p.validate().unwrap();
            for _ in 0..300 {
                let (k, pt) = (rand_vec(&mut g, 8), rand_vec(&mut g, 8));
                assert_eq!(eval(&p, &k, &pt), ref64_64(&k, &pt, n), "n={n}");
            }
        }
    }

    #[test]
    fn full_matches_symmetric_skinny_random() {
        let (p64, p128) = (skinny64_128(), skinny128_128());
        p64.validate().unwrap();
        p128.validate().unwrap();
        let mut g = rng(0x5101);
        for _ in 0..RANDOM_PAIRS {
            let (k, pt) = (rand_vec(&mut g, 16), rand_vec(&mut g, 8));
            let mut b: [u8; 8] = pt.clone().try_into().unwrap();
            r::Skinny64_128::new(k.as_slice().try_into().unwrap()).encrypt_block(&mut b);
            assert_eq!(eval(&p64, &k, &pt), b.to_vec());
            let pt = rand_vec(&mut g, 16);
            let mut b: [u8; 16] = pt.clone().try_into().unwrap();
            r::Skinny128_128::new(k.as_slice().try_into().unwrap()).encrypt_block(&mut b);
            assert_eq!(eval(&p128, &k, &pt), b.to_vec());
        }
    }

    #[test]
    fn reduced_matches_independent_round_reference() {
        let mut g = rng(0x5102);
        for n in [1usize, 2, 3, 4, 5, 8, 16, 35, 36] {
            let p = reduced_64_128(n);
            p.validate().unwrap();
            for _ in 0..200 {
                let (k, pt) = (rand_vec(&mut g, 16), rand_vec(&mut g, 8));
                assert_eq!(eval(&p, &k, &pt), ref64(&k, &pt, n), "64 n={n}");
            }
        }
        for n in [1usize, 2, 3, 4, 5, 8, 16, 39, 40] {
            let p = reduced_128_128(n);
            p.validate().unwrap();
            for _ in 0..200 {
                let (k, pt) = (rand_vec(&mut g, 16), rand_vec(&mut g, 16));
                assert_eq!(eval(&p, &k, &pt), ref128(&k, &pt, n), "128 n={n}");
            }
        }
        // eval_rounds on the full description agrees with the n-round one.
        let (k, pt) = (rand_vec(&mut g, 16), rand_vec(&mut g, 8));
        assert_eq!(
            eval_rounds(&skinny64_128(), &k, &pt, 7),
            eval(&reduced_64_128(7), &k, &pt)
        );
    }

    /// SKINNY-64/64 test vector of the SKINNY paper (Beierle et al., ePrint
    /// 2016/660), as transcribed in rweather/skinny-c `test/test-skinny.c`.
    #[test]
    fn paper_vector_skinny64_64() {
        assert_eq!(
            eval(
                &skinny64_64(),
                &h("f5269826fc681238"),
                &h("06034f957724d19d")
            ),
            h("bb39dfb2429b8ac7")
        );
    }
}
