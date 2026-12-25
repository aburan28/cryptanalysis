//! Serpent-128 (128-bit key, 32 rounds) as a [`Primitive`]: the standard
//! cipher, bit-exact with the fixed `symmetric::serpent` and with the
//! published vectors (NESSIE set 1 vector 0: key
//! `80000000000000000000000000000000`, plaintext 0, ciphertext
//! `264E5481EFF42A4606ABDA06C0BFDA3D`; the other pinned vectors and their
//! source are in `symmetric::serpent`'s tests).
//!
//! History: until 2026-11-29 `symmetric::serpent` applied the IP/FP
//! permutations on top of the bitsliced round, which is not Serpent (it gave
//! `722730aadcdbeae3e0e12dcd698e8812` for that vector), and this description
//! was named `serpent128-repo`. Both were fixed together; the registry keeps
//! `serpent128-repo` only as a documented alias of `serpent128`.
//!
//! **Layout.** The S-box layer of the bitslice description reads nibble `j`
//! as bit `j` of each of the four little-endian words. Here the state is held
//! in the *nibble layout* (state bit `4 j + w` is bit `j` of word `w`, i.e.
//! block bit `32 w + j`), in which the S-box layer is an ordinary
//! [`Layer::SboxParallel`] of 32 four-bit S-boxes. A [`Layer::Permute`] at the
//! start of the first round moves the block into this layout and one at the
//! end of the last round moves it back (the trails engine ignores both: they
//! sit before the first and after the last S-box layer; the
//! impossible-differential prefix skips only the exit one, so that
//! `DropTrailingLinear` still reaches the last linear transform); the linear transform is
//! the matrix `FP * LT * IP` of the word formulas in the nibble layout, and
//! round keys are produced in that layout. (The matrix is the same one the
//! old description used; only the entry and exit permutations are new.)
//!
//! **Rounds.** Round `r` (0-based) is `[AddRoundKey(r+1), S_{r mod 8}, LT]`;
//! the full cipher's last round is `[AddRoundKey(32), S7, AddRoundKey(33)]`.
//! Round-key index `s` holds the reference's key `K_{s-1}`: the key register
//! produces `K_i` after `i+1` updates, so index 0 (the register before any
//! update) is unused.
//!
//! **Key schedule.** A 512-bit [`KeySchedule::Nonlinear`] register: words
//! 0..8 are the sliding window of the prekey recurrence
//! `w_i = (w_{i-8} ^ w_{i-5} ^ w_{i-3} ^ w_{i-1} ^ phi ^ (i-8)) <<< 11`,
//! words 8..12 the four new prekeys of a step, words 12..16 their S-box
//! image (the round key). The 128-bit key is padded by the spec's `1` bit
//! (an XOR of register bit 128 in the first step).

use super::round;
use crate::cryptanalysis::sbox::Sbox;
use crate::cryptanalysis::sym_ir::{
    ArxOp, Codec, FeedForward, Gf2Matrix, KeySchedule, Kind, Layer, Primitive, SboxId,
};
use crate::symmetric::serpent::{PHI, SBOX};

/// IP: block bit `i` moves to bit `(i % 4) * 32 + i / 4`.
fn ip(i: usize) -> usize {
    (i % 4) * 32 + i / 4
}

/// The linear transform on four words (Anderson-Biham-Shamir section 3).
fn lt_words(mut x: [u32; 4]) -> [u32; 4] {
    x[0] = x[0].rotate_left(13);
    x[2] = x[2].rotate_left(3);
    x[1] ^= x[0] ^ x[2];
    x[3] ^= x[2] ^ (x[0] << 3);
    x[1] = x[1].rotate_left(1);
    x[3] = x[3].rotate_left(7);
    x[0] ^= x[1] ^ x[3];
    x[2] ^= x[3] ^ (x[1] << 7);
    x[0] = x[0].rotate_left(5);
    x[2] = x[2].rotate_left(22);
    x
}

/// Block bit `b = 32 w + j` sits at nibble-layout bit `4 j + w`, so output
/// block bit `i` reads nibble-layout bit `4 (i % 32) + i / 32`.
fn fp(i: usize) -> usize {
    4 * (i % 32) + i / 32
}

/// Permutation layer moving the block into the nibble layout.
fn to_nibble_layer() -> Layer {
    Layer::Permute {
        perm: (0..128).map(ip).collect(),
    }
}

/// Permutation layer moving the nibble layout back to the block.
fn to_block_layer() -> Layer {
    Layer::Permute {
        perm: (0..128).map(fp).collect(),
    }
}

/// `FP * LT * IP` as a 128 x 128 matrix in the nibble layout.
fn lt_matrix() -> Gf2Matrix {
    let mut m = Gf2Matrix::zero(128, 128);
    for i in 0..128 {
        let q = ip(i);
        let mut w = [0u32; 4];
        w[q / 32] = 1 << (q % 32);
        let out = lt_words(w);
        for (wi, word) in out.iter().enumerate() {
            for b in 0..32 {
                if (word >> b) & 1 == 1 {
                    let q2 = 32 * wi + b; // IP-domain position
                    let o = 4 * (q2 % 32) + q2 / 32; // FP(q2)
                    m.set(o, i, true);
                }
            }
        }
    }
    m
}

/// Serpent-128 with `n` rounds (`1..=32`). With `final_lt` every round is
/// `[AddRoundKey, S, LT]` (the cut round stays whole, no post-whitening);
/// without it the last round has the cipher's final form (no `LT`, a second
/// key addition), so `reduced(32, false)` is the full cipher.
pub fn reduced(n: usize, final_lt: bool) -> Primitive {
    assert!((1..=32).contains(&n), "n must be in 1..=32");
    assert!(
        !(final_lt && n == 32),
        "the 32-round cipher has no linear transform in its last round"
    );
    let lt = lt_matrix();
    let rounds = (0..n)
        .map(|r| {
            let mut l = Vec::new();
            if r == 0 {
                l.push(to_nibble_layer());
            }
            l.extend([
                Layer::AddRoundKey {
                    round_key: r + 1,
                    bit_offset: 0,
                },
                Layer::SboxParallel {
                    sbox: SboxId(r % 8),
                    width_bits: 4,
                    count: 32,
                    bit_offset: 0,
                },
            ]);
            if final_lt || r + 1 < n {
                l.push(Layer::LinearGf2 { matrix: lt.clone() });
            } else {
                l.push(Layer::AddRoundKey {
                    round_key: r + 2,
                    bit_offset: 0,
                });
            }
            if r + 1 == n {
                l.push(to_block_layer());
            }
            round(l)
        })
        .collect();
    let need = if final_lt { n } else { n + 1 };
    // Key register: window 0..8, new words 8..12, round key 12..16.
    let mut to_nibble: Vec<usize> = (0..512).collect();
    for (i, slot) in to_nibble[384..512].iter_mut().enumerate() {
        *slot = 384 + ip(i);
    }
    let steps = (1..=need)
        .map(|s| {
            let mut ops = Vec::new();
            if s == 1 {
                ops.push(ArxOp::XorConst { dst: 4, value: 1 });
            }
            for t in 0..4usize {
                let dst = 8 + t;
                ops.push(ArxOp::Xor {
                    dst,
                    a: t,
                    b: t + 3,
                });
                ops.push(ArxOp::Xor {
                    dst,
                    a: dst,
                    b: t + 5,
                });
                ops.push(ArxOp::Xor {
                    dst,
                    a: dst,
                    b: t + 7,
                });
                ops.push(ArxOp::XorConst {
                    dst,
                    value: (PHI ^ (4 * (s as u32 - 1) + t as u32)) as u64,
                });
                ops.push(ArxOp::Rotl {
                    dst,
                    src: dst,
                    k: 11,
                });
            }
            for t in 0..4 {
                ops.push(ArxOp::Copy {
                    dst: 12 + t,
                    src: 8 + t,
                });
            }
            for t in 0..8 {
                ops.push(ArxOp::Copy { dst: t, src: t + 4 });
            }
            vec![
                Layer::Arx { word_bits: 32, ops },
                Layer::Permute {
                    perm: to_nibble.clone(),
                },
                Layer::SboxParallel {
                    sbox: SboxId((35 - (s - 1)) % 8),
                    width_bits: 4,
                    count: 32,
                    bit_offset: 384,
                },
            ]
        })
        .collect();
    let sboxes = SBOX
        .iter()
        .map(|t| Sbox::new(4, 4, t.iter().map(|&v| v as u32).collect()).expect("Serpent S-box"))
        .collect();
    Primitive {
        name: format!("Serpent-128-{n}r{}", if final_lt { "-lt" } else { "" }),
        block_bits: 128,
        key_bits: 128,
        scratch_bits: 0,
        block_codec: Codec::little(32),
        key_codec: Codec::little(32),
        sboxes,
        rounds,
        key_schedule: KeySchedule::Nonlinear {
            state_bits: 512,
            steps,
            extract_offset: 384,
            round_key_bits: 128,
        },
        feed_forward: FeedForward::None,
        kind: Kind::Spn,
    }
}

/// Full standard Serpent-128 (`symmetric::serpent`, 32 rounds, 128-bit key).
pub fn serpent128() -> Primitive {
    reduced(32, false)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::sym_ir::eval;
    use crate::cryptanalysis::sym_ir::primitives::testutil::{rand_vec, rng, RANDOM_PAIRS};
    use crate::symmetric::serpent as r;

    /// Reduced-round reference with a round parameter, from the reference
    /// module's own round helpers (bitslice form, no IP/FP).
    fn reference(key: &[u8], pt: &[u8], n: usize, final_lt: bool) -> Vec<u8> {
        let k = r::SerpentKey::new(key).unwrap();
        let mut st: [u32; 4] =
            std::array::from_fn(|i| u32::from_le_bytes(pt[4 * i..4 * i + 4].try_into().unwrap()));
        for i in 0..n {
            r::xor_round_key(&mut st, &k.round_keys[i]);
            r::sbox(i, &mut st);
            if i + 1 < n || final_lt {
                r::lt(&mut st);
            } else {
                r::xor_round_key(&mut st, &k.round_keys[i + 1]);
            }
        }
        st.iter().flat_map(|w| w.to_le_bytes()).collect()
    }

    #[test]
    fn full_matches_symmetric_serpent_random() {
        let p = serpent128();
        p.validate().unwrap();
        let mut g = rng(0x7101);
        let k0 = [0u8; 16];
        let want = r::serpent_encrypt(&r::SerpentKey::new(&k0).unwrap(), &[0u8; 16]);
        assert_eq!(eval(&p, &k0, &[0u8; 16]), want.to_vec());
        for _ in 0..RANDOM_PAIRS {
            let (k, pt) = (rand_vec(&mut g, 16), rand_vec(&mut g, 16));
            let want = r::serpent_encrypt(
                &r::SerpentKey::new(&k).unwrap(),
                pt.as_slice().try_into().unwrap(),
            );
            assert_eq!(eval(&p, &k, &pt), want.to_vec());
        }
    }

    /// The IR equals the published vectors with a 128-bit key (five lines
    /// of the Crypto++ `serpentv.dat`, see `symmetric::serpent` tests),
    /// including NESSIE set 1 vector 0.
    #[test]
    fn full_matches_published_128_bit_vectors() {
        let p = serpent128();
        let mut n = 0;
        for line in r::tests::PUBLISHED.lines() {
            let f: Vec<&str> = line.split_whitespace().collect();
            let key = hex::decode(f[0]).unwrap();
            if key.len() != 16 {
                continue;
            }
            let (pt, ct) = (hex::decode(f[1]).unwrap(), hex::decode(f[2]).unwrap());
            assert_eq!(eval(&p, &key, &pt), ct, "key {}", f[0]);
            n += 1;
        }
        assert_eq!(n, 5);
        let mut k = [0u8; 16];
        k[0] = 0x80;
        assert_eq!(
            hex::encode_upper(eval(&p, &k, &[0u8; 16])),
            "264E5481EFF42A4606ABDA06C0BFDA3D"
        );
    }

    #[test]
    fn reduced_matches_independent_round_reference() {
        let mut g = rng(0x7102);
        // Reference loop reproduces the full cipher.
        let (k, pt) = (rand_vec(&mut g, 16), rand_vec(&mut g, 16));
        let full = r::serpent_encrypt(
            &r::SerpentKey::new(&k).unwrap(),
            pt.as_slice().try_into().unwrap(),
        );
        assert_eq!(reference(&k, &pt, 32, false), full.to_vec());
        for n in [1usize, 2, 3, 4, 7, 8, 9, 16, 31, 32] {
            for lt in [false, true] {
                if lt && n == 32 {
                    continue;
                }
                let p = reduced(n, lt);
                p.validate().unwrap();
                for _ in 0..100 {
                    let (k, pt) = (rand_vec(&mut g, 16), rand_vec(&mut g, 16));
                    assert_eq!(
                        eval(&p, &k, &pt),
                        reference(&k, &pt, n, lt),
                        "n={n} lt={lt}"
                    );
                }
            }
        }
    }
}
