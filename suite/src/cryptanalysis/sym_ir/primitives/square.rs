//! SQUARE (Daemen, Knudsen, Rijmen, FSE 1997) as a [`Primitive`], matching
//! `symmetric::square::Square` exactly.
//!
//! SQUARE is the direct precursor of AES — same designers, same
//! byte-oriented SPN shape (`σ; (γ π θ σ)^7; γ π σ`), but with SQUARE's
//! S-box `Se`, its own GF(2^8) (reduction `0x1F5`) circulant `[2, 3, 1, 1]`
//! diffusion `θ`, and a transposition `π` instead of ShiftRows. So the
//! [AES-128 description](self::super::aes128) is the structural template
//! and every round layer maps one-to-one:
//!
//! * `γ` — [`Layer::SboxParallel`] 8→8, 16 copies over the 128-bit state,
//!   table `SE` reused from `symmetric::square` (the libmcrypt / ESAT-KU
//!   `square.tab` values).
//! * `π` — [`Layer::Permute`]: output byte `4i + j` is input byte `4j + i`
//!   (the state is column-major: byte `4j + i` is row `i`, column `j`).
//! * `θ` — [`Layer::LinearGf2`]: the same circulant coefficient pattern as
//!   AES's MixColumns (`coef[(i + 4 - r) % 4]`, `[2, 3, 1, 1]`), but
//!   multiplication is in GF(2^8) modulo `0x1F5` instead of `0x11B` — an
//!   independent `gmul` here, cross-checked by the KATs.
//! * `σ` — [`Layer::AddRoundKey`] over the whole 128-bit state.
//!
//! **Round structure** (matching `Square::encrypt_block`): round 1 is
//! `[σ(k0), γ, π, θ, σ(k1)]`, rounds 2..7 are `[γ, π, θ, σ(kr)]`, and the
//! last round is `[γ, π, σ(k8)]` — θ omitted, mirroring AES's final round.
//! `Kind::Spn`, `FeedForward::None`, cipher scratch 0 (no Arx needed: γ,
//! π, θ and σ are all native layers).
//!
//! **Why a `Nonlinear` key schedule.** The reference schedule is *affine*,
//! not linear: each raw chain key is `w0' = w0 ⊕ rotr8(w3) ⊕ offset_r`
//! with cumulative XORs, where `offset_r` is a GF(2^8)-doubling constant
//! (`1, 2, 4, …, 128`), and then θ is applied to every chain key except
//! the last (`ke[0..7] = θ(f^t(key))`, `ke[8] = f^8(key)` — the reference
//! applies θ to `ke[t-1]` at the end of loop iteration `t`, so `ke[8]`
//! never gets transformed). [`KeySchedule::Linear`] cannot carry the
//! constant offsets, and the offsets are exactly what `ArxOp::XorConst`
//! is for (the AES description uses it for Rcon). So the schedule is a
//! [`KeySchedule::Nonlinear`] register machine.
//!
//! **Two-region register (256 bits).** The register loads the 128-bit
//! master key at bit 0; bits `0..128` (the *raw* region) then carry the
//! chain `R_t`, and bits `128..256` (the *window*, `extract_offset = 128`)
//! carry the extracted round keys. Step 0 loads `θ(key)` into the window
//! (a [`Layer::LinearGf2`] with identity on the raw region — the same
//! θ matrix as the cipher rounds, offset by 128 rows), so the window is
//! never extracted before it holds a real subkey. Steps 1..7 run one
//! affine `f` step (word_bits 32: `Copy`/`Rotl 24`/`XorConst`/cumulative
//! `Xor`s — the AES step pattern minus the S-box, plus the offset
//! constant) and reload the window with θ. Step 8 runs the last `f` step
//! and copies the raw region into the window verbatim (the last subkey is
//! *not* θ-transformed). The f step's scratch word is register 4 (word
//! bits 32), which overlaps the window — harmless, because the window is
//! rewritten wholesale after every f step.
//!
//! **Round-key indexing.** The loaded register's window region is zero,
//! so round key 0 is the zero dummy (never referenced — the same
//! convention as the FEAL-8 description); the cipher references round
//! keys 1..9: `rk1 = θ(key) = ke[0]` (whitening), `rk_{r+1} = ke[r]` for
//! the seven `γπθσ` rounds, `rk9 = ke[8]` (final round). The 10th
//! extracted key (after step 8) duplicates `rk8` and is unused.
//!
//! **Positional convention.** Unlike the FEAL-8 description there is no
//! byte-swap subtlety: the window holds θ(RAW) as a bit-vector under the
//! same `Codec::BYTES` bit positions the cipher state uses, and
//! `AddRoundKey` consumes round keys positionally, so the round-key
//! bit-vectors equal `key_codec.encode(ke[r])` exactly — pinned by the
//! schedule KAT below against a test-local reconstruction of the
//! reference's byte-level schedule.
//!
//! **KATs.** The libmcrypt / ESAT-KU Leuven reference vector documented
//! in `symmetric/square.rs` (key = plaintext = `000102…0f` → ciphertext
//! `7c3491d94994e70f0ec2e7a5ccb5a14f`), a 1000-pair seeded fidelity gate
//! against `Square::encrypt_block`, fixed-key spot checks, the
//! round-key-position KAT described above, and the registry integration.

use super::{round, sbox_from_u8};
use crate::cryptanalysis::sym_ir::{
    ArxOp, Codec, FeedForward, Gf2Matrix, KeySchedule, Kind, Layer, Primitive, SboxId,
};
use crate::symmetric::square::SE;

/// SQUARE's GF(2^8) reduction constant: `x^8 + x^7 + x^6 + x^5 + x^4 +
/// x^2 + 1` (`0x1F5`), low byte `0xF5`. Different from AES's `0x11B`.
const ROOT_LOW: u8 = 0xF5;

/// Multiply by `x` in SQUARE's GF(2^8) (independent of the reference
/// code, like the AES description's `xtime`).
fn xtime(a: u8) -> u8 {
    (a << 1) ^ if a & 0x80 != 0 { ROOT_LOW } else { 0 }
}

/// Multiply two bytes in SQUARE's GF(2^8).
fn gmul(mut a: u8, mut b: u8) -> u8 {
    let mut p = 0;
    while b != 0 {
        if b & 1 != 0 {
            p ^= a;
        }
        a = xtime(a);
        b >>= 1;
    }
    p
}

/// The 8 key-schedule offset constants: `offset[0] = 1`,
/// `offset[i] = 2 · offset[i-1]` in GF(2^8), each a single byte XORed
/// into the low byte of the `w0` word.
fn schedule_offsets() -> [u64; 8] {
    let mut out = [0u64; 8];
    let mut o: u8 = 1;
    out[0] = o as u64;
    for i in 1..8 {
        o = gmul(2, o);
        out[i] = o as u64;
    }
    out
}

/// π (transposition) as a bit permutation: output byte `4i + j` is input
/// byte `4j + i` (column-major state).
fn pi_perm() -> Vec<usize> {
    let mut perm = vec![0usize; 128];
    for i in 0..4 {
        for j in 0..4 {
            let dst = 4 * i + j;
            let src = 4 * j + i;
            for k in 0..8 {
                perm[8 * dst + k] = 8 * src + k;
            }
        }
    }
    perm
}

/// θ as the GF(2) bit pairs `(out_bit, in_bit)` of the 128 × 128
/// circulant-`[2, 3, 1, 1]` matrix over SQUARE's GF(2^8) — the same
/// coefficient pattern as AES's MixColumns, a different field.
fn theta_pairs() -> Vec<(usize, usize)> {
    let coef = [2u8, 3, 1, 1];
    let mut pairs = Vec::new();
    for c in 0..4 {
        for r in 0..4 {
            for i in 0..4 {
                let k = coef[(i + 4 - r) % 4];
                for t in 0..8 {
                    let out = gmul(k, 1 << t);
                    for s in 0..8 {
                        if (out >> s) & 1 == 1 {
                            pairs.push((8 * (4 * c + r) + s, 8 * (4 * c + i) + t));
                        }
                    }
                }
            }
        }
    }
    pairs
}

/// The cipher-round θ: a 128 × 128 GF(2) matrix.
fn theta_cipher() -> Gf2Matrix {
    let mut m = Gf2Matrix::zero(128, 128);
    for &(row, col) in &theta_pairs() {
        m.set(row, col, true);
    }
    m
}

/// The key-schedule θ: identity on the raw region (bits `0..128` pass
/// through) and the cipher θ writing into the window (bits `128..256`).
fn theta_register() -> Gf2Matrix {
    let mut m = Gf2Matrix::zero(256, 256);
    for i in 0..128 {
        m.set(i, i, true);
    }
    for &(row, col) in &theta_pairs() {
        m.set(128 + row, col, true);
    }
    m
}

/// One affine key-chain step `f` on the raw region (word_bits 32):
/// `w0' = w0 ⊕ rotr8(w3) ⊕ offset`, then the cumulative XORs. Register 4
/// is the scratch word. Matches the reference's
/// `new_w0 = w0 ^ w3.rotate_right(8) ^ offsets[t]` chain on the
/// little-endian word views of the column bytes.
fn f_step(offset: u64) -> Layer {
    Layer::Arx {
        word_bits: 32,
        ops: vec![
            ArxOp::Copy { dst: 4, src: 3 },
            ArxOp::Rotl {
                dst: 4,
                src: 4,
                k: 24,
            }, // rotr8 on a little-endian word
            ArxOp::XorConst {
                dst: 4,
                value: offset,
            },
            ArxOp::Xor { dst: 0, a: 0, b: 4 },
            ArxOp::Xor { dst: 1, a: 1, b: 0 },
            ArxOp::Xor { dst: 2, a: 2, b: 1 },
            ArxOp::Xor { dst: 3, a: 3, b: 2 },
        ],
    }
}

/// The window reload copying the raw region verbatim (word_bits 8):
/// window byte `16 + i` ← raw byte `i`. Used by the last step, whose
/// subkey is the raw chain key (not θ-transformed).
fn copy_raw_to_window() -> Layer {
    Layer::Arx {
        word_bits: 8,
        ops: (0..16)
            .map(|i| ArxOp::Copy {
                dst: 16 + i,
                src: i,
            })
            .collect(),
    }
}

/// SQUARE (128-bit block/key, 8 rounds) as a [`Primitive`].
pub fn square() -> Primitive {
    let theta_c = theta_cipher();
    let theta_r = theta_register();
    let pi = pi_perm();
    let offsets = schedule_offsets();

    // Key register: raw chain in bits 0..128, extraction window in
    // bits 128..256. Step 0 loads θ(key) into the window (rk0 is the
    // zero dummy of the loaded register); steps 1..8 advance the raw
    // chain and reload the window (θ for r ≤ 7, verbatim for r = 8).
    let mut steps: Vec<Vec<Layer>> = Vec::with_capacity(9);
    steps.push(vec![Layer::LinearGf2 {
        matrix: theta_r.clone(),
    }]);
    for r in 1..=7 {
        steps.push(vec![
            f_step(offsets[r - 1]),
            Layer::LinearGf2 {
                matrix: theta_r.clone(),
            },
        ]);
    }
    steps.push(vec![f_step(offsets[7]), copy_raw_to_window()]);

    let gamma = || Layer::SboxParallel {
        sbox: SboxId(0),
        width_bits: 8,
        count: 16,
        bit_offset: 0,
    };
    let permute = || Layer::Permute { perm: pi.clone() };
    let theta = || Layer::LinearGf2 {
        matrix: theta_c.clone(),
    };
    let add_rk = |round_key: usize| Layer::AddRoundKey {
        round_key,
        bit_offset: 0,
    };

    let mut rounds = Vec::with_capacity(8);
    // Round 1: whitening σ(ke[0] = rk1), then γ π θ σ(ke[1] = rk2).
    rounds.push(round(vec![
        add_rk(1),
        gamma(),
        permute(),
        theta(),
        add_rk(2),
    ]));
    // Rounds 2..7: γ π θ σ(ke[r] = rk_{r+1}).
    for r in 2..=7 {
        rounds.push(round(vec![gamma(), permute(), theta(), add_rk(r + 1)]));
    }
    // Round 8 (final): γ π σ(ke[8] = rk9), no θ.
    rounds.push(round(vec![gamma(), permute(), add_rk(9)]));

    Primitive {
        name: "SQUARE".into(),
        block_bits: 128,
        key_bits: 128,
        scratch_bits: 0,
        block_codec: Codec::BYTES,
        key_codec: Codec::BYTES,
        sboxes: vec![sbox_from_u8(8, &SE)],
        rounds,
        key_schedule: KeySchedule::Nonlinear {
            state_bits: 256,
            steps,
            extract_offset: 128,
            round_key_bits: 128,
        },
        feed_forward: FeedForward::None,
        kind: Kind::Spn,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::sym_ir::primitives::testutil::{h, rand_vec, rng, RANDOM_PAIRS};
    use crate::cryptanalysis::sym_ir::{eval, expand_key_count};
    use crate::symmetric::square::Square;

    /// The libmcrypt / ESAT-KU Leuven reference vector documented in
    /// `symmetric/square.rs` (and pinned by its in-file test).
    #[test]
    fn square_known_vector() {
        let p = square();
        p.validate().expect("primitive validates");
        let key = h("000102030405060708090a0b0c0d0e0f");
        let pt = h("000102030405060708090a0b0c0d0e0f");
        let ct = eval(&p, &key, &pt);
        assert_eq!(
            ct,
            h("7c3491d94994e70f0ec2e7a5ccb5a14f"),
            "SQUARE known vector"
        );
    }

    /// Fidelity gate: `RANDOM_PAIRS` seeded random (key, block) pairs
    /// against the reference implementation.
    #[test]
    fn square_matches_reference_on_random_pairs() {
        let p = square();
        let mut r = rng(0x5A1E7);
        for i in 0..RANDOM_PAIRS {
            let key = rand_vec(&mut r, 16);
            let pt = rand_vec(&mut r, 16);
            let k16: &[u8; 16] = key.as_slice().try_into().unwrap();
            let mut block = [0u8; 16];
            block.copy_from_slice(&pt);
            Square::new(k16).encrypt_block(&mut block);
            let got = eval(&p, &key, &pt);
            assert_eq!(got, block, "reference mismatch on pair {i}");
        }
    }

    /// Deterministic spot checks beyond the random loop (fixed keys).
    #[test]
    fn square_matches_reference_on_fixed_keys() {
        let p = square();
        for key_hex in [
            "00000000000000000000000000000000",
            "ffffffffffffffffffffffffffffffff",
            "000102030405060708090a0b0c0d0e0f",
        ] {
            let key = h(key_hex);
            for pt_hex in [
                "00000000000000000000000000000000",
                "ffffffffffffffffffffffffffffffff",
                "000102030405060708090a0b0c0d0e0f",
            ] {
                let pt = h(pt_hex);
                let k16: &[u8; 16] = key.as_slice().try_into().unwrap();
                let mut block = [0u8; 16];
                block.copy_from_slice(&pt);
                Square::new(k16).encrypt_block(&mut block);
                assert_eq!(eval(&p, &key, &pt), block, "key {key_hex} pt {pt_hex}");
            }
        }
    }

    /// The round-key KAT: `expand_key_count` must produce, for every
    /// round, exactly the reference's byte-level subkey — the test-local
    /// reconstruction below is independent of the IR's matrix machinery
    /// (direct byte θ + the affine chain, mirroring the reference).
    #[test]
    fn square_round_keys_match_reference_schedule() {
        fn theta_ref(s: &mut [u8; 16]) {
            let mut new = [0u8; 16];
            for c in 0..4 {
                let (a, b, cc, d) = (s[4 * c], s[4 * c + 1], s[4 * c + 2], s[4 * c + 3]);
                new[4 * c] = gmul(2, a) ^ gmul(3, b) ^ gmul(1, cc) ^ gmul(1, d);
                new[4 * c + 1] = gmul(1, a) ^ gmul(2, b) ^ gmul(3, cc) ^ gmul(1, d);
                new[4 * c + 2] = gmul(1, a) ^ gmul(1, b) ^ gmul(2, cc) ^ gmul(3, d);
                new[4 * c + 3] = gmul(3, a) ^ gmul(1, b) ^ gmul(1, cc) ^ gmul(2, d);
            }
            *s = new;
        }
        fn reference_schedule(key: &[u8; 16]) -> Vec<[u8; 16]> {
            let mut ke = vec![[0u8; 16]; 9];
            ke[0].copy_from_slice(key);
            let offsets = schedule_offsets();
            for t in 1..=8 {
                let prev = ke[t - 1];
                let word =
                    |i: usize| u32::from_le_bytes(prev[4 * i..4 * i + 4].try_into().unwrap());
                let (w0, w1, w2, w3) = (word(0), word(1), word(2), word(3));
                let n0 = w0 ^ w3.rotate_right(8) ^ offsets[t - 1] as u32;
                let n1 = w1 ^ n0;
                let n2 = w2 ^ n1;
                let n3 = w3 ^ n2;
                ke[t][0..4].copy_from_slice(&n0.to_le_bytes());
                ke[t][4..8].copy_from_slice(&n1.to_le_bytes());
                ke[t][8..12].copy_from_slice(&n2.to_le_bytes());
                ke[t][12..16].copy_from_slice(&n3.to_le_bytes());
                if t - 1 < 8 {
                    theta_ref(&mut ke[t - 1]);
                }
            }
            ke
        }

        let p = square();
        let key = h("000102030405060708090a0b0c0d0e0f");
        let k16: &[u8; 16] = key.as_slice().try_into().unwrap();
        let expected = reference_schedule(k16);
        let rks = expand_key_count(&p, &key, 10);
        assert_eq!(rks.len(), 10, "rk0 dummy + 9 subkeys");
        assert!(
            rks[0].iter().all(|&w| w == 0),
            "round key 0 is the zero dummy"
        );
        for r in 0..9 {
            let want = p.key_codec.encode(&expected[r]);
            assert_eq!(rks[1 + r], want, "round key {} (= ke[{}])", 1 + r, r);
        }
    }

    /// Structure and registry integration: the registered name resolves,
    /// the metadata matches, and the registry default key encrypts
    /// exactly like the reference implementation.
    #[test]
    fn square_registry_entry_works() {
        use crate::cryptanalysis::cipher_registry::{primitive_by_name, RegisteredCipher};
        use crate::cryptanalysis::sym_ir::Kind;
        let p = square();
        assert_eq!(p.name, "SQUARE");
        assert_eq!(p.block_bytes(), 16);
        assert_eq!(p.key_bytes(), 16);
        assert_eq!(p.num_rounds(), 8);
        assert_eq!(p.kind, Kind::Spn);
        assert_eq!(p.sboxes.len(), 1);

        let (rp, key) = primitive_by_name("square").expect("square registered");
        assert_eq!(rp.name, "SQUARE");
        let rc = RegisteredCipher::from_name("square").expect("from_name");
        let pt = h("000102030405060708090a0b0c0d0e0f");
        let k16: &[u8; 16] = key.as_slice().try_into().unwrap();
        let mut block = [0u8; 16];
        block.copy_from_slice(&pt);
        Square::new(k16).encrypt_block(&mut block);
        assert_eq!(
            rc.encrypt(&pt),
            block,
            "registry default key matches reference"
        );
    }
}
