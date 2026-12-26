//! **The single AES round function** (SubBytes + ShiftRows +
//! MixColumns + AddRoundKey — the transformation
//! `symmetric::aes::encrypt_block` iterates) as a [`Primitive`].
//!
//! The round-function registry category follows the compression
//! functions (`sha1`, `sha256`, `blake2s`, `keccakf1600`): block =
//! the 128-bit state in FIPS 197 byte order (byte `4c + r` = row `r`,
//! column `c` — the layout [`super::aes128`] documents), key = the
//! 128-bit round key used directly
//! (`KeySchedule::Independent { round_keys: 1, round_key_bits: 128 }`),
//! `Codec::BYTES`, `Kind::Spn`, one round of four layers:
//!
//! 1. `SboxParallel` — 16 parallel 8-bit AES S-boxes (the registered
//!    table, as in `aes128`),
//! 2. `Permute` — ShiftRows (`aes128::shift_rows_perm`),
//! 3. `LinearGf2` — MixColumns as the proven 128×128 GF(2) matrix
//!    (`aes128::mix_columns_matrix`, the GF(2⁸) multiply-by-2/3
//!    tabled over the state bits),
//! 4. `AddRoundKey` — byte `i` ^= round-key byte `i`, matching
//!    `aes::add_round_key`'s column-major XOR.
//!
//! **Why this exists.** `symmetric::aegis::aes_round` (the AEGIS-128L
//! / AEGIS-256 state update is built from it + XOR/AND composition)
//! is exactly this function; with the round primitive verified, the
//! AEGIS state updates become composition rather than ground-up
//! construction. The full AES-128 stays [`super::aes128`] (whitening +
//! 10 rounds + the final round's omitted MixColumns + the key
//! schedule); this primitive is the pure round, keyed by its round
//! key. Decryption is out of scope, as for every Primitive in this
//! module.

use super::aes128::{mix_columns_matrix, shift_rows_perm};
use super::{round, sbox_from_u8};
use crate::cryptanalysis::aes::reduced::SBOX;
use crate::cryptanalysis::sym_ir::{
    Codec, FeedForward, KeySchedule, Kind, Layer, Primitive, SboxId,
};

/// The single AES round function (128-bit block, 128-bit round key)
/// as a [`Primitive`].
pub fn aes_round() -> Primitive {
    Primitive {
        name: "AES-ROUND".into(),
        block_bits: 128,
        key_bits: 128,
        scratch_bits: 0,
        block_codec: Codec::BYTES,
        key_codec: Codec::BYTES,
        sboxes: vec![sbox_from_u8(8, &SBOX)],
        rounds: vec![round(vec![
            Layer::SboxParallel {
                sbox: SboxId(0),
                width_bits: 8,
                count: 16,
                bit_offset: 0,
            },
            Layer::Permute {
                perm: shift_rows_perm(),
            },
            Layer::LinearGf2 {
                matrix: mix_columns_matrix(),
            },
            Layer::AddRoundKey {
                round_key: 0,
                bit_offset: 0,
            },
        ])],
        key_schedule: KeySchedule::Independent {
            round_keys: 1,
            round_key_bits: 128,
        },
        feed_forward: FeedForward::None,
        kind: Kind::Spn,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::sym_ir::eval;
    use crate::cryptanalysis::sym_ir::primitives::testutil::{h, rand_vec, rng, RANDOM_PAIRS};
    use crate::symmetric::aes::{aes_round as ref_round, AesKey, State};

    /// The reference round key format: four column words of four bytes
    /// each (byte `4c + r` = column `c`, row `r` — `add_round_key`
    /// XORs `s[c][r] ^= round_key[c][r]`, i.e. byte `i` ^= key byte
    /// `i` on the FIPS 197-ordered block bytes).
    fn round_key_words(rk: &[u8; 16]) -> [[u8; 4]; 4] {
        let mut w = [[0u8; 4]; 4];
        for c in 0..4 {
            w[c].copy_from_slice(&rk[4 * c..4 * c + 4]);
        }
        w
    }

    fn ref_eval(state: &[u8; 16], rk: &[u8; 16]) -> [u8; 16] {
        // `bytes_to_state`: s[c][r] = block[4c + r] (column-major).
        let mut s: State = [
            [state[0], state[1], state[2], state[3]],
            [state[4], state[5], state[6], state[7]],
            [state[8], state[9], state[10], state[11]],
            [state[12], state[13], state[14], state[15]],
        ];
        ref_round(&mut s, &round_key_words(rk));
        // `state_to_bytes`: block[4c + r] = s[c][r].
        [
            s[0][0], s[0][1], s[0][2], s[0][3], s[1][0], s[1][1], s[1][2], s[1][3], s[2][0],
            s[2][1], s[2][2], s[2][3], s[3][0], s[3][1], s[3][2], s[3][3],
        ]
    }

    /// Fixed vectors against the reference round.
    #[test]
    fn aes_round_known_vectors() {
        let p = aes_round();
        p.validate().expect("primitive validates");
        for (key_hex, state_hex) in [
            (
                "000102030405060708090a0b0c0d0e0f",
                "00112233445566778899aabbccddeeff",
            ),
            (
                "ffffffffffffffffffffffffffffffff",
                "ffffffffffffffffffffffffffffffff",
            ),
            (
                "00000000000000000000000000000000",
                "00000000000000000000000000000000",
            ),
        ] {
            let rk = h(&key_hex);
            let pt = h(&state_hex);
            let rk16: &[u8; 16] = rk[0..16].try_into().unwrap();
            let pt16: &[u8; 16] = pt[0..16].try_into().unwrap();
            assert_eq!(
                eval(&p, &rk, &pt),
                ref_eval(pt16, rk16).to_vec(),
                "rk {key_hex}"
            );
        }
    }

    /// The cross-check against the registered AES-128 primitive:
    /// AES-128 round 1 = whiten with `w[0..4]`, then this primitive
    /// with `w[4..8]`; `aes128::reduced(1, false)` must agree.
    #[test]
    fn aes_round_matches_aes128_reduced_first_round() {
        use crate::cryptanalysis::sym_ir::primitives::aes128;
        use crate::symmetric::aes::{encrypt_block, key_expansion};
        let key_bytes: [u8; 16] = std::array::from_fn(|i| i as u8);
        let pt: [u8; 16] = std::array::from_fn(|i| 0xa0 + i as u8);
        let key = AesKey::new(&key_bytes).unwrap();
        let w = key_expansion(&key);
        // w[0..4] = the whitening key, w[4..8] = round 1's key.
        let mut whitened = [0u8; 16];
        for i in 0..16 {
            whitened[i] = pt[i] ^ w[i / 4][i % 4];
        }
        let mut rk1 = [0u8; 16];
        for i in 0..16 {
            rk1[i] = w[4 + i / 4][i % 4];
        }
        let p = aes_round();
        let got = eval(&p, &rk1, &whitened);
        // reduced(1) = whitening + round 1; its output must equal
        // round 1 applied to the whitened state — and the whitened
        // state + round 1 key through the FULL cipher's first-round
        // structure is exactly `encrypt_block`'s intermediate state,
        // which reduced(1) reproduces.
        let reduced = aes128::reduced(1, false);
        assert_eq!(eval(&reduced, &key_bytes, &pt), got, "round 1 cross-check");
        // And the full AES-128 continues past round 1 (sanity that
        // reduced(1) is really one round, not the whole cipher).
        assert_ne!(eval(&reduced, &key_bytes, &pt), encrypt_block(&pt, &key));
    }

    /// Fidelity gate: `RANDOM_PAIRS` seeded random (round-key, state)
    /// pairs against the reference round.
    #[test]
    fn aes_round_matches_reference_on_random_pairs() {
        let p = aes_round();
        let mut r = rng(0xa35d);
        for i in 0..RANDOM_PAIRS {
            let rk = rand_vec(&mut r, 16);
            let pt = rand_vec(&mut r, 16);
            let rk16: &[u8; 16] = rk[0..16].try_into().unwrap();
            let pt16: &[u8; 16] = pt[0..16].try_into().unwrap();
            assert_eq!(
                eval(&p, &rk, &pt),
                ref_eval(pt16, rk16).to_vec(),
                "pair {i}"
            );
        }
    }

    /// Structure and registry integration: the registered name resolves,
    /// the metadata matches, and the registry default key encrypts
    /// exactly like the reference round.
    #[test]
    fn aes_round_registry_entry_works() {
        use crate::cryptanalysis::cipher_registry::{primitive_by_name, RegisteredCipher};
        let p = aes_round();
        assert_eq!(p.name, "AES-ROUND");
        assert_eq!(p.block_bytes(), 16);
        assert_eq!(p.key_bytes(), 16);
        assert_eq!(p.num_rounds(), 1);
        assert_eq!(p.kind, Kind::Spn);
        assert_eq!(p.sboxes.len(), 1);

        let (rp, key) = primitive_by_name("aes-round").expect("aes-round registered");
        assert_eq!(rp.name, "AES-ROUND");
        let rc = RegisteredCipher::from_name("aes-round").expect("from_name");
        let pt = h("00112233445566778899aabbccddeeff");
        let pt16: &[u8; 16] = pt[0..16].try_into().unwrap();
        let k16: &[u8; 16] = key[0..16].try_into().unwrap();
        assert_eq!(
            rc.encrypt(&pt),
            ref_eval(pt16, k16).to_vec(),
            "registry default key"
        );
    }
}
