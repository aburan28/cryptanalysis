//! Keccak-f\[1600\] and a one-block SHA3-256 wrapper as [`Primitive`]s
//! (Bertoni et al.; FIPS 202), matching `hash::sha3::keccak_f` and
//! `hash::sha3::sha3_256`.
//!
//! The 1600-bit state is 25 little-endian 64-bit lanes (lane `x + 5y`, bit
//! `z` is state bit `64 (x + 5y) + z`). Round: `theta` ([`Layer::LinearGf2`]),
//! `rho` and `pi` together with a gather into 5-bit rows (one
//! [`Layer::Permute`]), `chi` as 320 parallel 5-bit S-boxes
//! ([`Layer::SboxParallel`], `out_x = b_x ^ (!b_{x+1} & b_{x+2})` on the row
//! bits `b_0..b_4`, LSB first), the inverse gather ([`Layer::Permute`]) and
//! `iota` ([`Layer::AddConst`]). Describing `chi` as a 5-bit S-box rather
//! than AND/XOR on lanes is a deliberate choice: it exposes the S-box
//! layer to the S-box techniques. `reduced(n)` is the first `n` rounds of
//! Keccak-f (round constants `RC[0..n]`).
//!
//! [`sha3_256_block`] is a [`Kind::Permutation`] whose block is the 136-byte
//! padded rate block (17 lanes) and whose 512 capacity bits are scratch
//! state; its output is the first 136 bytes of the permuted state, of which
//! the SHA3-256 digest is the first 32.

use super::round;
use crate::cryptanalysis::sbox::Sbox;
use crate::cryptanalysis::sym_ir::{
    Codec, FeedForward, Gf2Matrix, KeySchedule, Kind, Layer, Primitive, SboxId,
};
use crate::hash::sha3::{RC, RHO_OFFSETS};

const N: usize = 1600;

/// `theta` as a 1600 x 1600 matrix.
fn theta_matrix() -> Gf2Matrix {
    let mut m = Gf2Matrix::identity(N);
    for x in 0..5usize {
        for y in 0..5usize {
            for z in 0..64usize {
                let out = 64 * (x + 5 * y) + z;
                for y2 in 0..5usize {
                    // + C[x-1][z]
                    let a = 64 * ((x + 4) % 5 + 5 * y2) + z;
                    let cur = m.get(out, a);
                    m.set(out, a, !cur);
                    // + C[x+1][z-1]
                    let b = 64 * ((x + 1) % 5 + 5 * y2) + (z + 63) % 64;
                    let cur = m.get(out, b);
                    m.set(out, b, !cur);
                }
            }
        }
    }
    m
}

/// `rho`, `pi` and the gather into rows `(y, z)` of five bits `x = 0..5`:
/// gathered bit `5 (64 y + z) + x`.
fn rho_pi_gather() -> Vec<usize> {
    let mut perm = vec![0usize; N];
    for x in 0..5usize {
        for y in 0..5usize {
            let dst = y + 5 * ((2 * x + 3 * y) % 5);
            let r = RHO_OFFSETS[x][y] as usize;
            for z in 0..64usize {
                let (nx, ny, nz) = (dst % 5, dst / 5, (z + r) % 64);
                perm[5 * (ny * 64 + nz) + nx] = 64 * (x + 5 * y) + z;
            }
        }
    }
    perm
}

/// Inverse of the gather: output bit `64 (x + 5y) + z` is gathered bit
/// `5 (64 y + z) + x`.
fn scatter() -> Vec<usize> {
    let mut perm = vec![0usize; N];
    for x in 0..5usize {
        for y in 0..5usize {
            for z in 0..64usize {
                perm[64 * (x + 5 * y) + z] = 5 * (64 * y + z) + x;
            }
        }
    }
    perm
}

fn chi_sbox() -> Sbox {
    let t = (0..32u32)
        .map(|v| {
            let b = |i: u32| (v >> (i % 5)) & 1;
            (0..5u32).fold(0, |acc, x| acc | ((b(x) ^ (!b(x + 1) & 1 & b(x + 2))) << x))
        })
        .collect();
    Sbox::new(5, 5, t).expect("chi S-box")
}

fn build(name: String, block_bits: usize, n: usize) -> Primitive {
    assert!((1..=24).contains(&n), "n must be in 1..=24");
    let theta = theta_matrix();
    let rp = rho_pi_gather();
    let sc = scatter();
    let rounds = (0..n)
        .map(|i| {
            round(vec![
                Layer::LinearGf2 {
                    matrix: theta.clone(),
                },
                Layer::Permute { perm: rp.clone() },
                Layer::SboxParallel {
                    sbox: SboxId(0),
                    width_bits: 5,
                    count: 320,
                    bit_offset: 0,
                },
                Layer::Permute { perm: sc.clone() },
                Layer::AddConst {
                    bit_offset: 0,
                    bits: 64,
                    value: RC[i],
                },
            ])
        })
        .collect();
    Primitive {
        name,
        block_bits,
        key_bits: 0,
        scratch_bits: N - block_bits,
        block_codec: Codec::little(64),
        key_codec: Codec::little(64),
        sboxes: vec![chi_sbox()],
        rounds,
        key_schedule: KeySchedule::Independent {
            round_keys: 0,
            round_key_bits: 0,
        },
        feed_forward: FeedForward::None,
        kind: Kind::Permutation,
    }
}

/// Keccak-f\[1600\] reduced to its first `n` rounds (`1..=24`).
pub fn reduced(n: usize) -> Primitive {
    build(format!("Keccak-f1600-{n}r"), N, n)
}

/// The full 24-round Keccak-f\[1600\] (`hash::sha3::keccak_f`).
pub fn keccak_f1600() -> Primitive {
    reduced(24)
}

/// One-block SHA3-256: input is the padded 136-byte rate block, output the
/// first 136 bytes of the permuted state (digest = first 32 bytes), `n`
/// rounds (`1..=24`).
pub fn sha3_256_block_reduced(n: usize) -> Primitive {
    build(format!("SHA3-256-block-{n}r"), 1088, n)
}

/// One-block SHA3-256 (24 rounds), see [`sha3_256_block_reduced`].
pub fn sha3_256_block() -> Primitive {
    sha3_256_block_reduced(24)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::sym_ir::eval;
    use crate::cryptanalysis::sym_ir::primitives::testutil::{h, rand_vec, rng};
    use crate::hash::sha3 as r;

    fn lanes(b: &[u8]) -> [u64; 25] {
        let mut s = [0u64; 25];
        for (i, c) in b.chunks(8).enumerate() {
            s[i] = u64::from_le_bytes(c.try_into().unwrap());
        }
        s
    }

    fn bytes(s: &[u64; 25]) -> Vec<u8> {
        s.iter().flat_map(|l| l.to_le_bytes()).collect()
    }

    /// Reduced-round reference written from the Keccak step mappings with a
    /// round parameter (tables from the reference module).
    fn reference(state: &mut [u64; 25], n: usize) {
        for rc in r::RC.iter().take(n) {
            let mut c = [0u64; 5];
            for x in 0..5 {
                c[x] = (0..5).fold(0, |a, y| a ^ state[x + 5 * y]);
            }
            for x in 0..5 {
                let d = c[(x + 4) % 5] ^ c[(x + 1) % 5].rotate_left(1);
                for y in 0..5 {
                    state[x + 5 * y] ^= d;
                }
            }
            let mut b = [0u64; 25];
            for x in 0..5 {
                for y in 0..5 {
                    b[y + 5 * ((2 * x + 3 * y) % 5)] =
                        state[x + 5 * y].rotate_left(r::RHO_OFFSETS[x][y]);
                }
            }
            for x in 0..5 {
                for y in 0..5 {
                    state[x + 5 * y] =
                        b[x + 5 * y] ^ (!b[(x + 1) % 5 + 5 * y] & b[(x + 2) % 5 + 5 * y]);
                }
            }
            state[0] ^= rc;
        }
    }

    #[test]
    fn full_matches_keccak_f_zero_and_random() {
        let p = keccak_f1600();
        p.validate().unwrap();
        let mut g = rng(0x9101);
        // Zero state against the in-repo implementation.
        let mut z = [0u64; 25];
        r::keccak_f(&mut z);
        assert_eq!(eval(&p, &[], &[0u8; 200]), bytes(&z));
        for _ in 0..1000 {
            let blk = rand_vec(&mut g, 200);
            let mut s = lanes(&blk);
            r::keccak_f(&mut s);
            assert_eq!(eval(&p, &[], &blk), bytes(&s));
        }
    }

    #[test]
    fn reduced_matches_independent_round_reference() {
        let mut g = rng(0x9102);
        // The reference loop reproduces the full permutation.
        let blk = rand_vec(&mut g, 200);
        let (mut a, mut b) = (lanes(&blk), lanes(&blk));
        r::keccak_f(&mut a);
        reference(&mut b, 24);
        assert_eq!(a, b);
        for n in [1usize, 2, 3, 5, 12, 23, 24] {
            let p = reduced(n);
            p.validate().unwrap();
            for _ in 0..20 {
                let blk = rand_vec(&mut g, 200);
                let mut s = lanes(&blk);
                reference(&mut s, n);
                assert_eq!(eval(&p, &[], &blk), bytes(&s), "n={n}");
            }
        }
    }

    #[test]
    fn sha3_256_one_block_matches_hash_module() {
        let p = sha3_256_block();
        p.validate().unwrap();
        assert_eq!(p.block_bits, 1088);
        let mut g = rng(0x9103);
        let pad = |msg: &[u8]| {
            let mut b = vec![0u8; 136];
            b[..msg.len()].copy_from_slice(msg);
            b[msg.len()] ^= 0x06;
            b[135] ^= 0x80;
            b
        };
        // FIPS 202 empty-message digest, then assorted lengths.
        assert_eq!(
            &eval(&p, &[], &pad(&[]))[..32],
            &h("a7ffc6f8bf1ed76651c14756a061d662f580ff4de43b49fa82d80a4b80f8434a")[..]
        );
        for len in (0..136).step_by(7).chain([135]) {
            let msg = rand_vec(&mut g, len);
            assert_eq!(
                &eval(&p, &[], &pad(&msg))[..32],
                &r::sha3_256(&msg)[..],
                "len {len}"
            );
        }
    }
}
