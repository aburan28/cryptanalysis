//! **AEGIS-256 state update** (Wu & Preneel's AEGIS, the CAESAR
//! finalist / IETF AEAD; the `symmetric::aegis::AEGIS-256` variant
//! whose state is 6 × 16-byte words) — one `update_256` call as a
//! [`Primitive`], under the block convention and mirroring
//! [`super::aegis128l`] (PR #2527) at 6-word scale.
//!
//! Block = the 768-bit state (word `w` = bytes `16w..16w+16`); key =
//! the 128-bit message block `m` — the message *is* the round-key
//! input (`KeySchedule::Independent { round_keys: 1, round_key_bits:
//! 128 }`), `Codec::BYTES`, `Kind::Spn`. One round = one update.
//!
//! **The update is a simultaneous assignment**: with
//! `Round(x, k) = AddRoundKey(SubBytes ∘ ShiftRows ∘ MixColumns(x), k)`
//! (the aes-round primitive's function, PR #2526),
//!
//! ```text
//! new_i = Round(old_{(i+5) mod 6}, old_i)      for i = 1..5
//! new_0 = Round(old_5, old_0 ⊕ m)
//! ```
//!
//! — the single message block enters word 0 only. Every read is of
//! the *old* state, so the AES rounds transform a 768-bit **copy
//! region** (bits 768..1536) while the originals feed the final XORs.
//! One round of five layers over the 1536-bit state:
//!
//! 1. 768 `Copy` ops, state byte `j` → copy byte `96 + j`;
//! 2. `SboxParallel` — SubBytes on the 96 contiguous copy bytes (one
//!    layer; the registered AES S-box);
//! 3. `Permute` — ShiftRows within each copy word (identity on the
//!    state region; composed from `aes128::shift_rows_perm`);
//! 4. `LinearGf2` — MixColumns as the 1536×1536 block-diagonal GF(2)
//!    matrix (identity + 6 copies of the AES MixColumns pattern);
//! 5. the assembly `Arx` — 96 `Xor`s (`new_i` byte `r` = copy byte
//!    `96 + 16·((i+5) mod 6) + r` ⊕ state byte `16i + r`) + 16
//!    `XorKey`s (the `m` bytes into word 0).
//!
//! **No vocabulary extension**: the reference AEGIS-256 uses AES
//! rounds over GF(2⁸) — not the GF(2^64) multiply of the original
//! CAESAR AEGIS (which `symmetric/` does not implement; see
//! `problems/symmetric-cipher-vocabulary-blockers.md`). The init
//! (key/nonce placement + 16 updates) and the keystream/finalize
//! framing stay external, as for every block-convention primitive.
//! Decryption is out of scope, as for every Primitive in this module.

use super::aes128::shift_rows_perm;
use super::{round, sbox_from_u8};
use crate::cryptanalysis::aes::reduced::SBOX;
use crate::cryptanalysis::sym_ir::{
    ArxOp, Codec, FeedForward, Gf2Matrix, KeySchedule, Kind, Layer, Primitive, SboxId,
};

/// The state width (block, bytes) and the copy-region placement.
const STATE_BYTES: usize = 96; // 6 words × 16 bytes
const STATE_BITS: usize = 768;
const TOTAL_BITS: usize = 1536;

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

/// The 1536×1536 block-diagonal MixColumns matrix: identity on the
/// state region, the AES MixColumns pattern (coefs `[2, 3, 1, 1]`,
/// the `aes128::mix_columns_matrix` construction) on each of the 6
/// copy words.
fn mix_columns_block_diag() -> Gf2Matrix {
    let coef = [2u8, 3, 1, 1];
    let mut rows = vec![vec![false; TOTAL_BITS]; TOTAL_BITS];
    for i in 0..STATE_BITS {
        rows[i][i] = true;
    }
    for w in 0..6usize {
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

/// The 1536-bit ShiftRows permutation: identity on the state region,
/// `aes128::shift_rows_perm` within each copy word.
fn shift_rows_perm_1536() -> Vec<usize> {
    let sr = shift_rows_perm();
    let mut perm: Vec<usize> = (0..TOTAL_BITS).collect();
    for w in 0..6usize {
        let base = STATE_BITS + 128 * w;
        for i in 0..128 {
            perm[base + i] = base + sr[i];
        }
    }
    perm
}

/// The AEGIS-256 state update (768-bit state, 128-bit message block)
/// as a [`Primitive`].
pub fn aegis256() -> Primitive {
    // Layer 1: state → copy region.
    let copy_ops: Vec<ArxOp> = (0..STATE_BYTES)
        .map(|j| ArxOp::Copy {
            dst: STATE_BYTES + j,
            src: j,
        })
        .collect();
    // Layer 5: the assembly — new_i = copy_{(i+5) mod 6} ⊕ old_i,
    // plus the message bytes into word 0.
    let mut asm_ops: Vec<ArxOp> = Vec::with_capacity(112);
    for i in 0..6usize {
        let src_word = (i + 5) % 6;
        for r in 0..16usize {
            asm_ops.push(ArxOp::Xor {
                dst: 16 * i + r,
                a: STATE_BYTES + 16 * src_word + r,
                b: 16 * i + r,
            });
        }
    }
    for r in 0..16usize {
        // m (key bytes 0..16) into word 0.
        asm_ops.push(ArxOp::XorKey {
            dst: r,
            round_key: 0,
            word: r,
        });
    }

    Primitive {
        name: "AEGIS-256".into(),
        block_bits: STATE_BITS,
        key_bits: 128,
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
                perm: shift_rows_perm_1536(),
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
    use crate::symmetric::aegis::{init_256, update_256, State256, C0, C1};

    fn unpack(block: &[u8]) -> State256 {
        let mut s: State256 = [[0u8; 16]; 6];
        for w in 0..6 {
            s[w].copy_from_slice(&block[16 * w..16 * w + 16]);
        }
        s
    }

    fn pack(s: &State256) -> Vec<u8> {
        let mut block = vec![0u8; 96];
        for w in 0..6 {
            block[16 * w..16 * w + 16].copy_from_slice(&s[w]);
        }
        block
    }

    /// Fixed (state, m) vectors against the reference update.
    #[test]
    fn aegis256_known_vectors() {
        let p = aegis256();
        p.validate().expect("primitive validates");
        let mut s: State256 = [
            h("000102030405060708090a0b0c0d0e0f").try_into().unwrap(),
            h("101112131415161718191a1b1c1d1e1f").try_into().unwrap(),
            h("202122232425262728292a2b2c2d2e2f").try_into().unwrap(),
            h("303132333435363738393a3b3c3d3e3f").try_into().unwrap(),
            h("404142434445464748494a4b4c4d4e4f").try_into().unwrap(),
            h("505152535455565758595a5b5c5d5e5f").try_into().unwrap(),
        ];
        let m: [u8; 16] = h("808182838485868788898a8b8c8d8e8f").try_into().unwrap();
        let want = {
            let mut t = s;
            update_256(&mut t, &m);
            t
        };
        let got = unpack(&eval(&p, &m, &pack(&s)));
        assert_eq!(got, want, "fixed-state update");
    }

    /// The init-anchored check: `init_256`'s initial state through 16
    /// primitive updates with the (k0, k1, k0n0, k1n1) × 4 message
    /// sequence equals `init_256`'s output.
    #[test]
    fn aegis256_init_anchored() {
        let p = aegis256();
        let key: [u8; 32] = std::array::from_fn(|i| i as u8);
        let nonce: [u8; 32] = std::array::from_fn(|i| 0x80 + i as u8);
        let k0: [u8; 16] = key[0..16].try_into().unwrap();
        let k1: [u8; 16] = key[16..32].try_into().unwrap();
        let n0: [u8; 16] = nonce[0..16].try_into().unwrap();
        let n1: [u8; 16] = nonce[16..32].try_into().unwrap();
        let x = |a: &[u8; 16], b: &[u8; 16]| -> [u8; 16] { std::array::from_fn(|i| a[i] ^ b[i]) };
        let k0n0 = x(&k0, &n0);
        let k1n1 = x(&k1, &n1);
        let mut s: State256 = [k0n0, k1n1, C1, C0, x(&k0, &C0), x(&k1, &C1)];
        let mut block = pack(&s);
        let messages = [k0, k1, k0n0, k1n1];
        for round in 0..4 {
            for j in 0..4 {
                let m = messages[j];
                let out = eval(&p, &m, &block);
                block.copy_from_slice(&out);
                if round == 3 && j == 3 {
                    // the final state must equal init_256's output
                    let want = init_256(&key, &nonce);
                    assert_eq!(unpack(&block), want, "init chain through the primitive");
                }
                update_256(&mut s, &m);
            }
        }
        assert_eq!(unpack(&block), s, "init chain state-by-state");
    }

    /// Fidelity gate: `RANDOM_PAIRS` random (state, message) pairs
    /// against the reference update.
    #[test]
    fn aegis256_matches_reference_on_random_pairs() {
        let p = aegis256();
        let mut r = rng(0xa3e2);
        for i in 0..RANDOM_PAIRS {
            let block = rand_vec(&mut r, 96);
            let msg = rand_vec(&mut r, 16);
            let m: [u8; 16] = msg[0..16].try_into().unwrap();
            let mut want = unpack(&block);
            update_256(&mut want, &m);
            let got = unpack(&eval(&p, &msg, &block));
            assert_eq!(got, want, "reference mismatch on pair {i}");
        }
    }

    /// Structure and registry integration: the registered name resolves,
    /// the metadata matches, and the registry default key encrypts
    /// exactly like the reference update.
    #[test]
    fn aegis256_registry_entry_works() {
        use crate::cryptanalysis::cipher_registry::{primitive_by_name, RegisteredCipher};
        let p = aegis256();
        assert_eq!(p.name, "AEGIS-256");
        assert_eq!(p.block_bytes(), 96);
        assert_eq!(p.key_bytes(), 16);
        assert_eq!(p.num_rounds(), 1, "one update per round");
        assert_eq!(p.kind, Kind::Spn);
        assert_eq!(p.sboxes.len(), 1);

        let (rp, key) = primitive_by_name("aegis256").expect("aegis256 registered");
        assert_eq!(rp.name, "AEGIS-256");
        let rc = RegisteredCipher::from_name("aegis256").expect("from_name");
        let block = h(&"00".repeat(96));
        let m: [u8; 16] = key[0..16].try_into().unwrap();
        let mut s: State256 = [[0u8; 16]; 6];
        update_256(&mut s, &m);
        assert_eq!(rc.encrypt(&block), pack(&s), "registry default key");
    }
}
