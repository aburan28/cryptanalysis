//! **AEGIS-128L state update** (Wu & Preneel's AEGIS, the CAESAR
//! finalist / IETF AEAD; the `symmetric::aegis::AEGIS-128L` variant
//! whose state is 8 × 16-byte words) — one `update_128l` call as a
//! [`Primitive`], under the block convention ([`super::trivium`], and
//! the aes-round primitive of PR #2526).
//!
//! Block = the 1024-bit state (word `w` = bytes `16w..16w+16`); key =
//! the 256-bit message pair `m0‖m1` — the message *is* the round-key
//! input (`KeySchedule::Independent { round_keys: 1, round_key_bits:
//! 256 }`), `Codec::BYTES`, `Kind::Spn`. One round = one update.
//!
//! **The update is a simultaneous assignment**: with
//! `Round(x, k) = AddRoundKey(SubBytes ∘ ShiftRows ∘ MixColumns(x), k)`
//! (the aes-round primitive's function, PR #2526),
//!
//! ```text
//! new_i = Round(old_{(i+7) mod 8}, old_i)      for i = 1..7
//! new_0 = Round(old_7, old_0 ⊕ m0)
//! new_4 = Round(old_3, old_4 ⊕ m1)
//! ```
//!
//! Every read is of the *old* state, so the AES rounds transform a
//! 1024-bit **copy region** (bits 1024..2048) while the originals feed
//! the final XORs. One round of five layers over the 2048-bit state:
//!
//! 1. 1024 `Copy` ops, state byte `j` → copy byte `128 + j`;
//! 2. `SboxParallel` — SubBytes on the 128 contiguous copy bytes (one
//!    layer; the registered AES S-box);
//! 3. `Permute` — ShiftRows within each copy word (identity on the
//!    state region; composed from `aes128::shift_rows_perm`);
//! 4. `LinearGf2` — MixColumns as the 2048×2048 block-diagonal GF(2)
//!    matrix (identity + 8 copies of the AES MixColumns pattern —
//!    the same `coef = [2, 3, 1, 1]` construction as
//!    `aes128::mix_columns_matrix`, placed at the copy-word offsets);
//! 5. the assembly `Arx` — 128 `Xor`s (`new_i` byte `r` = copy byte
//!    `128 + 16·((i+7) mod 8) + r` ⊕ state byte `16i + r`) + 32
//!    `XorKey`s (the `m0`/`m1` bytes into words 0 and 4).
//!
//! **No vocabulary extension**: the reference AEGIS-128L uses AES
//! rounds over GF(2⁸) — not the GF(2^64) multiply of the original
//! CAESAR AEGIS-128/192/256 (which `symmetric/` does not implement;
//! see `problems/symmetric-cipher-vocabulary-blockers.md`). The
//! init (key/nonce placement + 10 updates) and the keystream/finalize
//! framing stay external, as for every block-convention primitive.
//! Decryption is out of scope, as for every Primitive in this module.

use super::aes128::shift_rows_perm;
use super::{round, sbox_from_u8};
use crate::cryptanalysis::aes::reduced::SBOX;
use crate::cryptanalysis::sym_ir::{
    ArxOp, Codec, FeedForward, Gf2Matrix, KeySchedule, Kind, Layer, Primitive, SboxId,
};

/// The state width (block) and the copy-region width.
const STATE_BYTES: usize = 128; // 8 words × 16 bytes
const STATE_BITS: usize = 1024;
const TOTAL_BITS: usize = 2048;

/// GF(2⁸) multiply modulo `x^8 + x^4 + x^3 + x + 1` (the AES field —
/// the same routine `aes128` tabs over for its MixColumns matrix).
fn gmul(a: u8, b: u8) -> u8 {
    let mut r = 0u8;
    let mut a = a;
    let mut b = b;
    for _ in 0..8 {
        if b & 1 != 0 {
            r ^= a;
        }
        let hi = a & 0x80;
        a <<= 1;
        if hi != 0 {
            a ^= 0x1b;
        }
        b >>= 1;
    }
    r
}

/// The 2048×2048 block-diagonal MixColumns matrix: identity on the
/// state region, the AES MixColumns pattern (coefs `[2, 3, 1, 1]`,
/// the `aes128::mix_columns_matrix` construction) on each of the 8
/// copy words.
fn mix_columns_block_diag() -> Gf2Matrix {
    let coef = [2u8, 3, 1, 1];
    let mut rows = vec![vec![false; TOTAL_BITS]; TOTAL_BITS];
    for i in 0..STATE_BITS {
        rows[i][i] = true;
    }
    for w in 0..8usize {
        let base = STATE_BITS + 128 * w;
        for c in 0..4usize {
            for r in 0..4usize {
                for i in 0..4usize {
                    let k = coef[(i + 4 - r) % 4];
                    for t in 0..8usize {
                        let out = gmul(k, 1u8 << t);
                        for s in 0..8usize {
                            if (out >> s) & 1 == 1 {
                                rows[base + 8 * (4 * c + r) + s][base + 8 * (4 * c + i) + t] = true;
                            }
                        }
                    }
                }
            }
        }
    }
    Gf2Matrix::from_bool_rows(&rows)
}

/// The 2048-bit ShiftRows permutation: identity on the state region,
/// `aes128::shift_rows_perm` within each copy word.
fn shift_rows_perm_2048() -> Vec<usize> {
    let sr = shift_rows_perm();
    let mut perm: Vec<usize> = (0..TOTAL_BITS).collect();
    for w in 0..8usize {
        let base = STATE_BITS + 128 * w;
        for i in 0..128 {
            perm[base + i] = base + sr[i];
        }
    }
    perm
}

/// The AEGIS-128L state update (1024-bit state, 256-bit message pair)
/// as a [`Primitive`].
pub fn aegis128l() -> Primitive {
    // Layer 1: state → copy region.
    let copy_ops: Vec<ArxOp> = (0..STATE_BYTES)
        .map(|j| ArxOp::Copy {
            dst: STATE_BYTES + j,
            src: j,
        })
        .collect();
    // Layer 5: the assembly — new_i = copy_{(i+7) mod 8} ⊕ old_i,
    // plus the message bytes for words 0 (m0) and 4 (m1).
    let mut asm_ops: Vec<ArxOp> = Vec::with_capacity(160);
    for i in 0..8usize {
        let src_word = (i + 7) % 8;
        for r in 0..16usize {
            asm_ops.push(ArxOp::Xor {
                dst: 16 * i + r,
                a: STATE_BYTES + 16 * src_word + r,
                b: 16 * i + r,
            });
        }
    }
    for r in 0..16usize {
        // m0 (key bytes 0..16) into word 0.
        asm_ops.push(ArxOp::XorKey {
            dst: r,
            round_key: 0,
            word: r,
        });
        // m1 (key bytes 16..32) into word 4.
        asm_ops.push(ArxOp::XorKey {
            dst: 64 + r,
            round_key: 0,
            word: 16 + r,
        });
    }

    Primitive {
        name: "AEGIS-128L".into(),
        block_bits: STATE_BITS,
        key_bits: 256,
        scratch_bits: STATE_BITS,
        block_codec: Codec::BYTES,
        key_codec: Codec::BYTES,
        sboxes: vec![sbox_from_u8(8, &SBOX)],
        rounds: vec![round(vec![
            Layer::Arx {
                word_bits: 8,
                ops: copy_ops,
            },
            Layer::SboxParallel {
                sbox: SboxId(0),
                width_bits: 8,
                count: STATE_BYTES,
                bit_offset: STATE_BITS,
            },
            Layer::Permute {
                perm: shift_rows_perm_2048(),
            },
            Layer::LinearGf2 {
                matrix: mix_columns_block_diag(),
            },
            Layer::Arx {
                word_bits: 8,
                ops: asm_ops,
            },
        ])],
        key_schedule: KeySchedule::Independent {
            round_keys: 1,
            round_key_bits: 256,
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
    use crate::symmetric::aegis::{init_128l, update_128l, State128L};

    /// Pack a reference state into the block (byte `16w + r` = word
    /// `w`, byte `r`) and the message pair into the key (`m0‖m1`).
    fn pack(s: &State128L, m0: &[u8; 16], m1: &[u8; 16]) -> (Vec<u8>, Vec<u8>) {
        let mut block = vec![0u8; 128];
        for w in 0..8 {
            block[16 * w..16 * w + 16].copy_from_slice(&s[w]);
        }
        let mut key = Vec::with_capacity(32);
        key.extend_from_slice(m0);
        key.extend_from_slice(m1);
        (block, key)
    }

    fn unpack(block: &[u8]) -> State128L {
        let mut s: State128L = [[0u8; 16]; 8];
        for w in 0..8 {
            s[w].copy_from_slice(&block[16 * w..16 * w + 16]);
        }
        s
    }

    /// Fixed (state, m0, m1) vectors against the reference update.
    #[test]
    fn aegis128l_known_vectors() {
        let p = aegis128l();
        p.validate().expect("primitive validates");
        let mut s: State128L = [
            h("000102030405060708090a0b0c0d0e0f").try_into().unwrap(),
            h("101112131415161718191a1b1c1d1e1f").try_into().unwrap(),
            h("202122232425262728292a2b2c2d2e2f").try_into().unwrap(),
            h("303132333435363738393a3b3c3d3e3f").try_into().unwrap(),
            h("404142434445464748494a4b4c4d4e4f").try_into().unwrap(),
            h("505152535455565758595a5b5c5d5e5f").try_into().unwrap(),
            h("606162636465666768696a6b6c6d6e6f").try_into().unwrap(),
            h("707172737475767778797a7b7c7d7e7f").try_into().unwrap(),
        ];
        let m0: [u8; 16] = h("808182838485868788898a8b8c8d8e8f").try_into().unwrap();
        let m1: [u8; 16] = h("909192939495969798999a9b9c9d9e9f").try_into().unwrap();
        let want = {
            let mut t = s;
            update_128l(&mut t, &m0, &m1);
            t
        };
        let (block, key) = pack(&s, &m0, &m1);
        let got = unpack(&eval(&p, &key, &block));
        assert_eq!(got, want, "fixed-state update");
    }

    /// The init-anchored check: `init_128l`'s state through 10
    /// primitive updates (m0 = nonce, m1 = key — the reference init's
    /// own calls) equals the reference state after its 10 updates.
    #[test]
    fn aegis128l_init_anchored() {
        let p = aegis128l();
        let key: [u8; 16] = std::array::from_fn(|i| i as u8);
        let nonce: [u8; 16] = std::array::from_fn(|i| 0x80 + i as u8);
        let mut s = init_128l(&key, &nonce);
        let mut key_in = Vec::with_capacity(32);
        key_in.extend_from_slice(&nonce);
        key_in.extend_from_slice(&key);
        let mut block = vec![0u8; 128];
        for w in 0..8 {
            block[16 * w..16 * w + 16].copy_from_slice(&s[w]);
        }
        for _ in 0..10 {
            let out = eval(&p, &key_in, &block);
            block.copy_from_slice(&out);
            update_128l(&mut s, &nonce, &key);
        }
        assert_eq!(unpack(&block), s, "10 init updates through the primitive");
    }

    /// Fidelity gate: `RANDOM_PAIRS` random (state, message) pairs
    /// against the reference update.
    #[test]
    fn aegis128l_matches_reference_on_random_pairs() {
        let p = aegis128l();
        let mut r = rng(0xa3d1);
        for i in 0..RANDOM_PAIRS {
            let block = rand_vec(&mut r, 128);
            let msg = rand_vec(&mut r, 32);
            let s: State128L = {
                let mut t = [[0u8; 16]; 8];
                for w in 0..8 {
                    t[w].copy_from_slice(&block[16 * w..16 * w + 16]);
                }
                t
            };
            let m0: [u8; 16] = msg[0..16].try_into().unwrap();
            let m1: [u8; 16] = msg[16..32].try_into().unwrap();
            let mut want = s;
            update_128l(&mut want, &m0, &m1);
            let got = unpack(&eval(&p, &msg, &block));
            assert_eq!(got, want, "reference mismatch on pair {i}");
        }
    }

    /// Structure and registry integration: the registered name resolves,
    /// the metadata matches, and the registry default key encrypts
    /// exactly like the reference update.
    #[test]
    fn aegis128l_registry_entry_works() {
        use crate::cryptanalysis::cipher_registry::{primitive_by_name, RegisteredCipher};
        let p = aegis128l();
        assert_eq!(p.name, "AEGIS-128L");
        assert_eq!(p.block_bytes(), 128);
        assert_eq!(p.key_bytes(), 32);
        assert_eq!(p.num_rounds(), 1, "one update per round");
        assert_eq!(p.kind, Kind::Spn);
        assert_eq!(p.sboxes.len(), 1);

        let (rp, key) = primitive_by_name("aegis128l").expect("aegis128l registered");
        assert_eq!(rp.name, "AEGIS-128L");
        let rc = RegisteredCipher::from_name("aegis128l").expect("from_name");
        let block = h(&"00".repeat(128));
        let m0: [u8; 16] = key[0..16].try_into().unwrap();
        let m1: [u8; 16] = key[16..32].try_into().unwrap();
        let mut s: State128L = [[0u8; 16]; 8];
        update_128l(&mut s, &m0, &m1);
        assert_eq!(rc.encrypt(&block), pack_zero(&s), "registry default key");
    }

    fn pack_zero(s: &State128L) -> Vec<u8> {
        let mut block = vec![0u8; 128];
        for w in 0..8 {
            block[16 * w..16 * w + 16].copy_from_slice(&s[w]);
        }
        block
    }
}
