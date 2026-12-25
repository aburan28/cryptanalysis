//! **3DES / TDEA** (NIST SP 800-67; triple DES in EDE3 mode) as a
//! [`Primitive`], matching `symmetric::des3::TripleDes` for the
//! three-key 192-bit parameterization (`K1||K2||K3`,
//! `C = E_K3(D_K2(E_K1(P)))`).
//!
//! **The composition falls out of the registered DES primitive** — no
//! new cipher machinery. [`des::reduced`]`(16)`'s 16 rounds already
//! fold the initial permutation into round 0 and the swap + inverse
//! permutation into round 15, so three full DES calls compose exactly:
//! the Primitive is those 16 rounds re-keyed per phase (a small
//! `AddRoundKey`-index rewrite), 48 rounds in all:
//!
//! - **Phase 1** (`E_K1`): rounds 0..15 reference `rk 0..15` (K1's
//!   subkeys 1..16, in order);
//! - **Phase 2** (`D_K2`): round 16+j references `rk 16+(15−j)` —
//!   K2's subkeys **reversed** (decryption);
//! - **Phase 3** (`E_K3`): rounds 32..47 reference `rk 32..47`.
//!
//! Each phase keeps its own IP at the start and IP_INV at the end —
//! exactly the three independent `encrypt_block`/`decrypt_block`
//! calls of the reference.
//!
//! **Key schedule.** PC1, the rotations and PC2 are bit permutations,
//! so every 48-bit subkey is a pure GF(2)-linear bit-selection of one
//! 64-bit key word: one [`KeySchedule::Linear`] matrix (2304 rows ×
//! 192 columns). Under the three-word [`Codec::big`]`(64)` key layout
//! (the 24-byte key as three big-endian u64 words, bits LSB-first per
//! word), phase `p`'s MSB-first keypos `q` maps to column
//! `64p + 63 − q`. The round-key bit layout is the DES field layout
//! (word bit `6j + (5 − m)` ↔ MSB-first round-key position `6j + m`),
//! identical per phase — the same construction as `primitives/des.rs`
//! (whose own round-key KATs pin it against the reference).
//!
//! **Parameterization.** The reference's two-key 3DES (`K3 = K1`,
//! deprecated by NIST since 2017) is a runtime specialization the
//! static Primitive cannot encode — this is the three-key variant
//! (the CAST5 short-variant precedent). Decryption is out of scope,
//! as for every Primitive in this module.

use super::round;
use crate::cryptanalysis::sym_ir::primitives::des;
use crate::cryptanalysis::sym_ir::{
    Codec, FeedForward, Gf2Matrix, KeySchedule, Kind, Layer, Primitive,
};
use crate::symmetric::des::{PC1, PC2, SHIFTS};

/// State bit of the scratch field holding S-box input MSB-first
/// position `q` (`0..48`) — the DES field layout (see
/// `primitives/des.rs`; duplicated here to keep that file untouched).
fn t_bit(q: usize) -> usize {
    64 + 6 * (q / 6) + (5 - q % 6)
}

/// Rewrite one DES round's `AddRoundKey` round-key index (every other
/// layer passes through unchanged).
fn rekey(layers: &[Layer], rk: usize) -> Vec<Layer> {
    layers
        .iter()
        .map(|l| match l {
            Layer::AddRoundKey {
                round_key: _,
                bit_offset,
            } => Layer::AddRoundKey {
                round_key: rk,
                bit_offset: *bit_offset,
            },
            other => other.clone(),
        })
        .collect()
}

/// 3DES / TDEA (64-bit block, 192-bit three-key, EDE3) as a
/// [`Primitive`].
pub fn des3() -> Primitive {
    // The registered DES primitive's 16 rounds: IP inside round 0,
    // swap + IP_INV inside round 15, AddRoundKey indices 0..15.
    let base = des::reduced(16);
    let mut rounds: Vec<_> = Vec::with_capacity(48);
    // Phase 1 (E_K1): subkeys in order.
    for j in 0..16usize {
        rounds.push(round(rekey(&base.rounds[j].layers, j)));
    }
    // Phase 2 (D_K2): subkeys reversed (round 16+j uses K2 subkey 16−j).
    for j in 0..16usize {
        rounds.push(round(rekey(&base.rounds[j].layers, 16 + (15 - j))));
    }
    // Phase 3 (E_K3): subkeys in order.
    for j in 0..16usize {
        rounds.push(round(rekey(&base.rounds[j].layers, 32 + j)));
    }

    // The linear key schedule: 48 round keys × 48 bits over the
    // 192-bit key. Phase p, subkey s: the DES PC1/rotation/PC2
    // selection with the cumulative shift, keyed into the phase's
    // 64-bit column window.
    let mut km = Gf2Matrix::zero(48 * 48, 192);
    for p in 0..3usize {
        let mut shift = 0usize;
        for s in 0..16usize {
            shift += SHIFTS[s] as usize;
            for i in 0..48usize {
                let pos = PC2[i] as usize - 1;
                let keypos = if pos < 28 {
                    PC1[(pos + shift) % 28] as usize - 1
                } else {
                    PC1[28 + (pos - 28 + shift) % 28] as usize - 1
                };
                km.set(
                    (16 * p + s) * 48 + (t_bit(i) - 64),
                    64 * p + 63 - keypos,
                    true,
                );
            }
        }
    }

    Primitive {
        name: "3DES".into(),
        block_bits: 64,
        key_bits: 192,
        scratch_bits: 48,
        block_codec: Codec::big(64),
        key_codec: Codec::big(64),
        sboxes: base.sboxes.clone(),
        rounds,
        key_schedule: KeySchedule::Linear {
            matrix: km,
            round_key_bits: 48,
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
    use crate::symmetric::des as r;
    use crate::symmetric::des3::TripleDes;

    /// The NIST CAVS / Schneier canonical vector documented in
    /// `symmetric/des3.rs`, plus the single-DES compatibility vector
    /// (K1 = K2 = K3 collapses 3DES to DES).
    #[test]
    fn des3_known_vectors() {
        let p = des3();
        p.validate().expect("primitive validates");
        let key = h("0123456789ABCDEF23456789ABCDEF01456789ABCDEF0123");
        let pt = h("5468652071756663");
        assert_eq!(
            eval(&p, &key, &pt),
            h("A826FD8CE53B855F"),
            "canonical three-key vector"
        );
        let key = h("0123456789ABCDEF0123456789ABCDEF0123456789ABCDEF");
        let pt = h("0123456789ABCDEF");
        assert_eq!(
            eval(&p, &key, &pt),
            h("56CC09E7CFDC4CEF"),
            "single-DES compatibility vector"
        );
    }

    /// Fidelity gate: `RANDOM_PAIRS` seeded random (24-byte key, block)
    /// pairs against the reference implementation.
    #[test]
    fn des3_matches_reference_on_random_pairs() {
        let p = des3();
        let mut r = rng(0xDE53);
        for i in 0..RANDOM_PAIRS {
            let key = rand_vec(&mut r, 24);
            let pt = rand_vec(&mut r, 8);
            let k24: &[u8; 24] = key.as_slice().try_into().unwrap();
            let mut block = [0u8; 8];
            block.copy_from_slice(&pt);
            let mut k1 = [0u8; 8];
            let mut k2 = [0u8; 8];
            let mut k3 = [0u8; 8];
            k1.copy_from_slice(&k24[0..8]);
            k2.copy_from_slice(&k24[8..16]);
            k3.copy_from_slice(&k24[16..24]);
            TripleDes::new(&k1, &k2, &k3).encrypt_block(&mut block);
            let got = eval(&p, &key, &pt);
            assert_eq!(got, block, "reference mismatch on pair {i}");
        }
    }

    /// Deterministic spot checks beyond the random loop (fixed keys).
    #[test]
    fn des3_matches_reference_on_fixed_keys() {
        let p = des3();
        for key_hex in [
            "000000000000000000000000000000000000000000000000",
            "ffffffffffffffffffffffffffffffffffffffffffffffff",
            "0123456789ABCDEF23456789ABCDEF01456789ABCDEF0123",
            "0123456789ABCDEF0123456789ABCDEF0123456789ABCDEF",
        ] {
            let key = h(key_hex);
            for pt_hex in [
                "0000000000000000",
                "ffffffffffffffff",
                "0123456789abcdef",
                "5468652071756663",
            ] {
                let pt = h(pt_hex);
                let k24: &[u8; 24] = key.as_slice().try_into().unwrap();
                let mut block = [0u8; 8];
                block.copy_from_slice(&pt);
                let mut k1 = [0u8; 8];
                let mut k2 = [0u8; 8];
                let mut k3 = [0u8; 8];
                k1.copy_from_slice(&k24[0..8]);
                k2.copy_from_slice(&k24[8..16]);
                k3.copy_from_slice(&k24[16..24]);
                TripleDes::new(&k1, &k2, &k3).encrypt_block(&mut block);
                assert_eq!(eval(&p, &key, &pt), block, "key {key_hex} pt {pt_hex}");
            }
        }
    }

    /// The round-key KAT: all 48 expanded subkeys must equal the
    /// reference's `des::key_schedule` output per phase, through the
    /// DES field-layout bit mapping (word bit `6j + (5 − m)` ↔
    /// MSB-first round-key position `6j + m`).
    #[test]
    fn des3_round_keys_match_reference_schedule() {
        let p = des3();
        let key = h("0123456789ABCDEF23456789ABCDEF01456789ABCDEF0123");
        let rks = expand_key_count(&p, &key, 48);
        assert_eq!(rks.len(), 48, "16 subkeys per phase");
        for ph in 0..3usize {
            let mut k8 = [0u8; 8];
            k8.copy_from_slice(&key[8 * ph..8 * ph + 8]);
            let want_rks = r::key_schedule(&k8);
            for s in 0..16usize {
                let mut want = 0u64;
                for q in 0..48usize {
                    let m = q % 6;
                    let j = q / 6;
                    if (want_rks[s] >> (47 - q)) & 1 == 1 {
                        want |= 1u64 << (6 * j + (5 - m));
                    }
                }
                assert_eq!(rks[16 * ph + s], vec![want], "phase {ph} subkey {s}");
            }
        }
    }

    /// Structure and registry integration: the registered name resolves,
    /// the metadata matches, and the registry default key encrypts
    /// exactly like the reference implementation.
    #[test]
    fn des3_registry_entry_works() {
        use crate::cryptanalysis::cipher_registry::{primitive_by_name, RegisteredCipher};
        use crate::cryptanalysis::sym_ir::Kind;
        let p = des3();
        assert_eq!(p.name, "3DES");
        assert_eq!(p.block_bytes(), 8);
        assert_eq!(p.key_bytes(), 24);
        assert_eq!(p.num_rounds(), 48, "3 phases × 16 rounds");
        assert_eq!(p.kind, Kind::Feistel);
        assert_eq!(p.sboxes.len(), 8);

        let (rp, key) = primitive_by_name("des3").expect("des3 registered");
        assert_eq!(rp.name, "3DES");
        let rc = RegisteredCipher::from_name("des3").expect("from_name");
        let pt = h("0123456789abcdef");
        let k24: &[u8; 24] = key.as_slice().try_into().unwrap();
        let mut block = [0u8; 8];
        block.copy_from_slice(&pt);
        let mut k1 = [0u8; 8];
        let mut k2 = [0u8; 8];
        let mut k3 = [0u8; 8];
        k1.copy_from_slice(&k24[0..8]);
        k2.copy_from_slice(&k24[8..16]);
        k3.copy_from_slice(&k24[16..24]);
        TripleDes::new(&k1, &k2, &k3).encrypt_block(&mut block);
        assert_eq!(
            rc.encrypt(&pt),
            block,
            "registry default key matches reference"
        );
    }
}
