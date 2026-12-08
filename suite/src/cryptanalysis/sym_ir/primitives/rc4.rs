//! **RC4** (Rivest 1987 — the alleged-RC4 stream cipher;
//! `symmetric::rc4::Rc4`) as a [`Primitive`], covering the **full
//! state machine**: 256 KSA rounds + 256 PRGA rounds = 512 rounds.
//! The first real user of the [`ArxOp::LoadDyn`] / [`ArxOp::StoreDyn`]
//! op class (#2529) — the data-dependent swaps the #2525 entry asked
//! about.
//!
//! **Block layout** (2072 bits, `Codec::BYTES`): the 256-byte
//! permutation `S` at bytes 0..256, then `j` (byte 256), `i` (byte
//! 257), `K` (byte 258 — the current keystream byte, a designated
//! register the caller reads statically). The caller supplies the
//! standard KSA start: `S` = the identity permutation `00 01 … FF`,
//! `j = i = K = 0` — the identity init has no absolute-set op in the
//! IR, so it is external, as Trivium's key/IV placement is.
//!
//! **Key**: 16 bytes (`key_bits = 128`, `KeySchedule::Independent` —
//! rk0 = the key, read by `AddKey` word `i mod 16` per KSA round).
//! The reference accepts 1..256-byte keys; the canonical registration
//! is 128-bit (the registry pattern), and the published RFC 6229
//! vectors (5/7-byte keys) run through the reference, which is itself
//! RFC-6229-KAT'd — the primitive's KATs compare against the
//! reference at 16-byte keys, transitively anchored.
//!
//! **KSA round `i`** (6 ops — `j ⊞= S[i]`, then the key byte, the
//! swap, and the i-register advance in lockstep with the round index;
//! the reference KSA's `i` is the loop variable, not a state counter):
//!
//! ```text
//! j ⊞= S[i];  j ⊞= key[i mod 16];
//! T = S[j];  S[j] = S[i];  S[I] = T;  I ⊞= 1
//! ```
//!
//! **PRGA round** (8 ops — one keystream byte; `i` wraps mod 256 via
//! the layer mask, and the first PRGA round resets `j = 0` — the
//! reference's post-KSA convention):
//!
//! ```text
//! i ⊞= 1;  T2 = S[i];  j ⊞= T2;
//! T = S[j];  S[j] = T2;  S[i] = T;           (the swap)
//! T = T2 + T;  K = S[T]
//! ```
//!
//! The `LoadDyn`/`StoreDyn` addresses are registers, so any initial
//! `i`/`j` work; the keystream extracts by running the PRGA rounds
//! incrementally (one `K` byte per round) — `eval_rounds` from the
//! current state. `Kind::Arx` (the byte-level add/rotate/xor family;
//! the technique lanes refuse the dynamic ops — the designed
//! behaviour). Decryption is out of scope (RC4 is XOR-symmetric; the
//! keystream extraction above serves both).

use super::round;
use crate::cryptanalysis::sym_ir::{
    ArxOp, Codec, FeedForward, KeySchedule, Kind, Layer, Primitive,
};

/// Register indices (word_bits = 8).
mod r {
    /// The table base (S = 256 cells at bits 0..2048).
    pub const S_BASE: usize = 0;
    pub const CELLS: usize = 256;
    pub const J: usize = 256;
    pub const I: usize = 257;
    pub const K: usize = 258;
    pub const T: usize = 259;
    pub const T2: usize = 260;
    pub const STATE_BITS: usize = 261 * 8;
    pub const BLOCK_BITS: usize = 259 * 8;
}

/// RC4's full state machine (256 KSA + 256 PRGA rounds, 2072-bit
/// block, 128-bit key) as a [`Primitive`].
pub fn rc4() -> Primitive {
    let mut rounds: Vec<_> = Vec::with_capacity(512);
    // ── KSA: 256 rounds ─────────────────────────────────────────────
    for i in 0..256usize {
        rounds.push(round(vec![Layer::Arx {
            word_bits: 8,
            ops: vec![
                // j ⊞= S[i]  (static register read — i is the round index)
                ArxOp::Add {
                    dst: r::J,
                    a: r::J,
                    b: i,
                },
                // j ⊞= key[i mod 16]  (rk0 = the key)
                ArxOp::AddKey {
                    dst: r::J,
                    round_key: 0,
                    word: i % 16,
                },
                // T = S[j]; S[j] = S[i]; S[i] = T  (the swap)
                ArxOp::LoadDyn {
                    dst: r::T,
                    table_base: r::S_BASE,
                    index_reg: r::J,
                    cells: r::CELLS,
                },
                ArxOp::StoreDyn {
                    table_base: r::S_BASE,
                    index_reg: r::J,
                    src: i,
                    cells: r::CELLS,
                },
                ArxOp::StoreDyn {
                    table_base: r::S_BASE,
                    index_reg: r::I,
                    src: r::T,
                    cells: r::CELLS,
                },
                // The KSA's i is the loop variable, not a state
                // counter — advance the i register in lockstep so the
                // store above addresses S[i]; after 256 rounds it wraps
                // to 0, matching the reference's post-KSA reset.
                ArxOp::AddConst {
                    dst: r::I,
                    value: 1,
                },
            ],
        }]));
    }
    // ── PRGA: 256 rounds (one keystream byte each) ──────────────────
    for s in 0..256usize {
        let mut ops: Vec<ArxOp> = Vec::with_capacity(9);
        if s == 0 {
            // The reference's post-KSA convention: j resets to 0 (the
            // self-Xor is the full write of zero).
            ops.push(ArxOp::Xor {
                dst: r::J,
                a: r::J,
                b: r::J,
            });
        }
        ops.extend(vec![
            // i ⊞= 1 (mod 256 via the layer mask)
            ArxOp::AddConst {
                dst: r::I,
                value: 1,
            },
            // T2 = S[i]  (dynamic — any initial i)
            ArxOp::LoadDyn {
                dst: r::T2,
                table_base: r::S_BASE,
                index_reg: r::I,
                cells: r::CELLS,
            },
            // j ⊞= T2
            ArxOp::Add {
                dst: r::J,
                a: r::J,
                b: r::T2,
            },
            // T = S[j]; S[j] = T2 (old S[i]); S[i] = T (old S[j])
            ArxOp::LoadDyn {
                dst: r::T,
                table_base: r::S_BASE,
                index_reg: r::J,
                cells: r::CELLS,
            },
            ArxOp::StoreDyn {
                table_base: r::S_BASE,
                index_reg: r::J,
                src: r::T2,
                cells: r::CELLS,
            },
            ArxOp::StoreDyn {
                table_base: r::S_BASE,
                index_reg: r::I,
                src: r::T,
                cells: r::CELLS,
            },
            // T = old S[i] + old S[j]  (the post-swap sum is the same)
            ArxOp::Add {
                dst: r::T,
                a: r::T2,
                b: r::T,
            },
            // K = S[T]
            ArxOp::LoadDyn {
                dst: r::K,
                table_base: r::S_BASE,
                index_reg: r::T,
                cells: r::CELLS,
            },
        ]);
        rounds.push(round(vec![Layer::Arx { word_bits: 8, ops }]));
    }

    Primitive {
        name: "RC4-128".into(),
        block_bits: r::BLOCK_BITS,
        key_bits: 128,
        scratch_bits: r::STATE_BITS - r::BLOCK_BITS,
        block_codec: Codec::BYTES,
        key_codec: Codec::BYTES,
        sboxes: vec![],
        rounds,
        key_schedule: KeySchedule::Independent {
            round_keys: 1,
            round_key_bits: 128,
        },
        feed_forward: FeedForward::None,
        kind: Kind::Arx,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::sym_ir::primitives::testutil::{rand_vec, rng, RANDOM_PAIRS};
    use crate::cryptanalysis::sym_ir::{eval, eval_rounds};
    use crate::symmetric::rc4::Rc4;

    /// The standard KSA start: S = the identity permutation, j = i = K = 0.
    fn identity_block() -> Vec<u8> {
        let mut block: Vec<u8> = (0..=255u8).collect();
        block.extend_from_slice(&[0, 0, 0]);
        block
    }

    /// The KSA phase: the identity block + key through 256 rounds
    /// gives the reference's post-KSA permutation.
    #[test]
    fn rc4_ksa_phase_matches_reference() {
        let p = rc4();
        p.validate().expect("primitive validates");
        for key in [
            vec![0u8; 16],
            (0..16u8).collect::<Vec<u8>>(),
            (0xA0..0xB0u8).collect::<Vec<u8>>(),
        ] {
            let state = eval_rounds(&p, &key, &identity_block(), 256);
            let want = Rc4::new(&key).unwrap();
            assert_eq!(&state[0..256], &want.s[..], "KSA phase, key {key:02x?}");
        }
    }

    /// The PRGA keystream: after the KSA phase, 16 incremental PRGA
    /// rounds (via `apply_round` from the mid-cipher state — the
    /// scratch registers need not persist; every round reloads them)
    /// reproduce 16 `next_byte` values.
    #[test]
    fn rc4_keystream_matches_reference() {
        use crate::cryptanalysis::sym_ir::{apply_round, expand_key_count};
        let p = rc4();
        let key: Vec<u8> = (1..=16u8).collect();
        let state = eval_rounds(&p, &key, &identity_block(), 256);
        let mut rc = Rc4::new(&key).unwrap();
        let rks = expand_key_count(&p, &key, 1);
        let mut words = p.block_codec.encode(&state);
        let mut ks = Vec::new();
        for s in 0..16 {
            apply_round(&p, 256 + s, &mut words, &rks);
            let out = p.block_codec.decode(&words, p.block_bits);
            ks.push(out[258]);
        }
        let mut want = Vec::new();
        for _ in 0..16 {
            want.push(rc.next_byte());
        }
        assert_eq!(ks, want, "16-byte keystream");
    }

    /// Fidelity gate: `RANDOM_PAIRS` random 16-byte keys — the KSA
    /// phase + a 16-byte keystream against the reference.
    #[test]
    fn rc4_matches_reference_on_random_keys() {
        use crate::cryptanalysis::sym_ir::{apply_round, expand_key_count};
        let p = rc4();
        let mut r = rng(0x0c4e);
        for i in 0..RANDOM_PAIRS {
            let key = rand_vec(&mut r, 16);
            let state = eval_rounds(&p, &key, &identity_block(), 256);
            let mut rc = Rc4::new(&key).unwrap();
            let rks = expand_key_count(&p, &key, 1);
            let mut words = p.block_codec.encode(&state);
            for byte in 0..16 {
                apply_round(&p, 256 + byte, &mut words, &rks);
                let out = p.block_codec.decode(&words, p.block_bits);
                assert_eq!(out[258], rc.next_byte(), "keystream byte {byte}, key {i}");
            }
        }
    }

    /// Structure and registry integration: the registered name resolves,
    /// the metadata matches, and the registry default key reproduces
    /// the reference keystream.
    #[test]
    fn rc4_registry_entry_works() {
        use crate::cryptanalysis::cipher_registry::{primitive_by_name, RegisteredCipher};
        let p = rc4();
        assert_eq!(p.name, "RC4-128");
        assert_eq!(p.block_bytes(), 259);
        assert_eq!(p.key_bytes(), 16);
        assert_eq!(p.num_rounds(), 512, "256 KSA + 256 PRGA");
        assert_eq!(p.kind, Kind::Arx);
        assert!(p.sboxes.is_empty());

        let (rp, key) = primitive_by_name("rc4").expect("rc4 registered");
        assert_eq!(rp.name, "RC4-128");
        let rc = RegisteredCipher::from_name("rc4").expect("from_name");
        let block = identity_block();
        // The registry wrapper runs the full 512-round machine: the
        // final state must equal the reference after the KSA + 256
        // next_byte calls.
        let state = rc.encrypt(&block);
        let mut want = Rc4::new(&key).unwrap();
        let mut ks = vec![0u8; 256];
        for b in ks.iter_mut() {
            *b = want.next_byte();
        }
        assert_eq!(&state[0..256], &want.s[..], "registry default final S");
        assert_eq!(state[258], ks[255], "registry default final K byte");
    }
}
