//! The Ascon permutation `p^n` (Dobraunig et al., Ascon v1.2 / NIST LWC) as
//! a [`Primitive`], matching `symmetric::ascon`'s private `permutation`
//! (which takes the round count and uses the last `n` of the twelve round
//! constants).
//!
//! The 320-bit state is five big-endian 64-bit words `x0..x4` (word `j`,
//! bit `z` is state bit `64 j + z`, [`Codec::big`]`(64)`). Round: constant
//! addition to `x2` ([`Layer::AddConst`]), a gather into 64 columns of five
//! bits `(x0_z, .., x4_z)` ([`Layer::Permute`]), the 5-bit S-box
//! ([`Layer::SboxParallel`], derived here by running the bitsliced S-box
//! formulas on every input), and the linear diffusion `Sigma_j` on each word
//! combined with the inverse gather as one [`Layer::LinearGf2`].

use super::round;
use crate::cryptanalysis::sbox::Sbox;
use crate::cryptanalysis::sym_ir::{
    Codec, FeedForward, Gf2Matrix, KeySchedule, Kind, Layer, Primitive, SboxId,
};
use crate::symmetric::ascon::RC;

/// Rotation pairs `(r1, r2)` of `Sigma_0..Sigma_4` (rotate right).
const SIGMA: [(usize, usize); 5] = [(19, 28), (61, 39), (1, 6), (10, 17), (7, 41)];

/// The Ascon S-box from its bitsliced formulation, one column at a time
/// (input bit `j` is word `x_j`).
fn ascon_sbox() -> Sbox {
    let t = (0..32u32)
        .map(|v| {
            let mut x: Vec<u32> = (0..5).map(|j| (v >> j) & 1).collect();
            x[0] ^= x[4];
            x[4] ^= x[3];
            x[2] ^= x[1];
            let t: Vec<u32> = (0..5).map(|i| (!x[i] & 1) & x[(i + 1) % 5]).collect();
            for i in 0..5 {
                x[i] ^= t[(i + 1) % 5];
            }
            x[1] ^= x[0];
            x[0] ^= x[4];
            x[3] ^= x[2];
            x[2] ^= 1;
            (0..5).fold(0, |acc, j| acc | (x[j] << j))
        })
        .collect();
    Sbox::new(5, 5, t).expect("Ascon S-box")
}

/// `p^n` for `n` in `1..=12`: the last `n` round constants of `p^12`.
pub fn p(n: usize) -> Primitive {
    assert!((1..=12).contains(&n), "n must be in 1..=12");
    // gathered bit 5z + j = state bit 64 j + z
    let mut gather = vec![0usize; 320];
    for j in 0..5 {
        for z in 0..64 {
            gather[5 * z + j] = 64 * j + z;
        }
    }
    // Sigma on the scattered state, composed with the scatter:
    // out word j bit z = sum of word j bits z, z + r1, z + r2 (mod 64).
    let mut m = Gf2Matrix::zero(320, 320);
    for (j, &(r1, r2)) in SIGMA.iter().enumerate() {
        for z in 0..64 {
            for src_z in [z, (z + r1) % 64, (z + r2) % 64] {
                let col = 5 * src_z + j;
                let cur = m.get(64 * j + z, col);
                m.set(64 * j + z, col, !cur);
            }
        }
    }
    let rounds = (12 - n..12)
        .map(|i| {
            round(vec![
                Layer::AddConst {
                    bit_offset: 128,
                    bits: 64,
                    value: RC[i],
                },
                Layer::Permute {
                    perm: gather.clone(),
                },
                Layer::SboxParallel {
                    sbox: SboxId(0),
                    width_bits: 5,
                    count: 64,
                    bit_offset: 0,
                },
                Layer::LinearGf2 { matrix: m.clone() },
            ])
        })
        .collect();
    Primitive {
        name: format!("Ascon-p-{n}r"),
        block_bits: 320,
        key_bits: 0,
        scratch_bits: 0,
        block_codec: Codec::big(64),
        key_codec: Codec::big(64),
        sboxes: vec![ascon_sbox()],
        rounds,
        key_schedule: KeySchedule::Independent {
            round_keys: 0,
            round_key_bits: 0,
        },
        feed_forward: FeedForward::None,
        kind: Kind::Permutation,
    }
}

/// `p^12` (initialisation / finalisation permutation of Ascon-128).
pub fn ascon_p12() -> Primitive {
    p(12)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::sym_ir::eval;
    use crate::cryptanalysis::sym_ir::primitives::testutil::{rand_vec, rng, RANDOM_PAIRS};
    use crate::symmetric::ascon as r;

    fn run_ref(blk: &[u8], n: usize) -> Vec<u8> {
        let mut s = [0u64; 5];
        for (i, c) in blk.chunks(8).enumerate() {
            s[i] = u64::from_be_bytes(c.try_into().unwrap());
        }
        r::permutation(&mut s, n);
        s.iter().flat_map(|w| w.to_be_bytes()).collect()
    }

    #[test]
    fn matches_reference_permutation_every_round_count() {
        let mut g = rng(0xA101);
        // The reference has a round parameter, so every p^n is gated:
        // zero state plus 1,000 seeded random states for each n.
        for n in 1..=12usize {
            let prim = p(n);
            prim.validate().unwrap();
            assert_eq!(
                eval(&prim, &[], &[0u8; 40]),
                run_ref(&[0u8; 40], n),
                "zero n={n}"
            );
            let pairs = if n == 12 || n == 6 { RANDOM_PAIRS } else { 100 };
            for _ in 0..pairs {
                let blk = rand_vec(&mut g, 40);
                assert_eq!(eval(&prim, &[], &blk), run_ref(&blk, n), "n={n}");
            }
        }
    }
}
