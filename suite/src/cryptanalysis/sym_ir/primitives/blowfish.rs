//! **Blowfish** (Schneier 1993 — the variable-key-length Feistel
//! block cipher; `symmetric::blowfish::Blowfish`) as a [`Primitive`],
//! covering the **full cipher**: the key schedule (P XOR-in + 521
//! running zero-block encryptions) + the 16-round Feistel encryption.
//! The thirty-third and last registry slice — with the
//! [`ArxOp::LoadDyn`] op class (#2529) hosting the S-box lookups, the
//! `symmetric/` surface is complete.
//!
//! **Block layout** (33 408 bits, `Codec::BYTES`): the P-array (18 ×
//! 32-bit, registers 0-17), the four S-boxes (4 × 256 × 32-bit,
//! registers 18-1041 — S0 at 18-273, S1 at 274-529, S2 at 530-785,
//! S3 at 786-1041), then `L` (register 1042) and `R` (1043) — the
//! plaintext in, the ciphertext out. The caller supplies the
//! π-initialized tables (`P_INIT` ‖ `S_INIT`, packed little-endian
//! per register) — the IR has no absolute-set op, so the constant
//! initialization is external, as RC4's identity block and Trivium's
//! key/IV placement are. The output block carries the mutated tables
//! (the key schedule's result) + the ciphertext.
//!
//! **Key**: 16 bytes canonical (`key_bits = 128`, `Codec::big(32)`,
//! `KeySchedule::Independent` — rk0 = the key). At 16 bytes the
//! reference's byte-cycled P XOR-in is word-aligned: `p[i] ^= BE32(key
//! [(i*4+j) mod 16])` = `XorKey` word `i mod 4` (the big-endian codec
//! words match the reference's BE32 assembly). The reference's
//! 1..56-byte key flexibility stays in the reference API.
//!
//! **Phases** (539 round entries):
//!
//! 1. Round 0: the `0xff` mask register + the 18 `XorKey` P XOR-ins.
//! 2. Rounds 1-521: the 521 KSA encryptions — `l`, `r` are the
//!    zero-initialized scratch registers (the reference's running
//!    pair starts at 0 — the scratch zero-init gives it for free);
//!    each encryption = 16 Feistel rounds of `l ^= p[i]; r ^= f(s, l);
//!    swap(l, r)` — `f` = the four `LoadDyn` S-box lookups at the
//!    byte-extracted indices of the *new* `l` (Shr/And extraction
//!    against the mask register) + the add/xor/add chain — + the
//!    epilogue (`swap; r ^= p[16]; l ^= p[17]`), then the running
//!    `(l, r)` copied into the static P/S targets (P[2e], P[2e+1] for
//!    e < 9; S[sb][2i], S[sb][2i+1] after).
//! 3. Rounds 522-538: the cipher phase — the same 16 rounds +
//!    epilogue on the block's `L`, `R` with the final tables; the
//!    ciphertext lands in `L`, `R`.
//!
//! `word_bits = 32` throughout (the S-box cells are 32-bit — the
//! `LoadDyn` cell = the layer width). `Kind::Feistel`, name
//! `BLOWFISH-128`. Decryption is out of scope, as for every Primitive
//! in this module.

use super::round;
use crate::cryptanalysis::sym_ir::{
    ArxOp, Codec, FeedForward, KeySchedule, Kind, Layer, Primitive, Round,
};

/// Register indices (word_bits = 32).
mod r {
    pub const P: usize = 0; // p[0..18] at regs 0-17
    pub const S0: usize = 18; // s[0] at regs 18-273; s[1..4] follow at +256 each
    pub const L: usize = 1042; // the block plaintext/ciphertext words
    pub const R: usize = 1043;
    pub const BLOCK_BITS: usize = 1044 * 32;
    // Scratch.
    pub const LK: usize = 1044; // the KSA's running l (zero-init = the reference's l = 0)
    pub const RK: usize = 1045; // the KSA's running r
    pub const A: usize = 1046; // f's byte indices
    pub const B: usize = 1047;
    pub const C: usize = 1048;
    pub const D: usize = 1049;
    pub const T: usize = 1050; // f temps
    pub const T2: usize = 1051;
    pub const MASK: usize = 1052; // the 0xff register
    pub const SW: usize = 1053; // the swap temp
    pub const STATE_BITS: usize = 1054 * 32;
    /// The S-box table bases in bits (for `LoadDyn`).
    pub const S0_BASE: usize = 18 * 32;
    pub const S1_BASE: usize = 274 * 32;
    pub const S2_BASE: usize = 530 * 32;
    pub const S3_BASE: usize = 786 * 32;
}

/// One Arx layer (word_bits = 32).
fn arx(ops: Vec<ArxOp>) -> Layer {
    Layer::Arx { word_bits: 32, ops }
}

/// The 18 ops of Feistel round `i` on the (l, r) register pair,
/// reading the P/S tables at their block offsets: `l ^= p[i]`, the
/// byte extraction + the four `LoadDyn` S-box lookups + the add/xor/add
/// chain of `f`, `r ^= f`, and the swap.
fn feistel_round_ops(l_reg: usize, r_reg: usize, i: usize) -> Vec<ArxOp> {
    vec![
        // l ^= p[i]  (P[i] = register i, static)
        ArxOp::Xor {
            dst: l_reg,
            a: l_reg,
            b: r::P + i,
        },
        // Extract the new l's bytes: a = l >> 24; b = (l >> 16) &
        // 0xff; c = (l >> 8) & 0xff; d = l & 0xff.
        ArxOp::Shr {
            dst: r::A,
            src: l_reg,
            k: 24,
        },
        ArxOp::Shr {
            dst: r::B,
            src: l_reg,
            k: 16,
        },
        ArxOp::And {
            dst: r::B,
            a: r::B,
            b: r::MASK,
        },
        ArxOp::Shr {
            dst: r::C,
            src: l_reg,
            k: 8,
        },
        ArxOp::And {
            dst: r::C,
            a: r::C,
            b: r::MASK,
        },
        ArxOp::And {
            dst: r::D,
            a: l_reg,
            b: r::MASK,
        },
        // F = ((S0[a] + S1[b]) ^ S2[c]) + S3[d].
        ArxOp::LoadDyn {
            dst: r::T,
            table_base: r::S0_BASE,
            index_reg: r::A,
            cells: 256,
        },
        ArxOp::LoadDyn {
            dst: r::T2,
            table_base: r::S1_BASE,
            index_reg: r::B,
            cells: 256,
        },
        ArxOp::Add {
            dst: r::T,
            a: r::T,
            b: r::T2,
        },
        ArxOp::LoadDyn {
            dst: r::T2,
            table_base: r::S2_BASE,
            index_reg: r::C,
            cells: 256,
        },
        ArxOp::Xor {
            dst: r::T,
            a: r::T,
            b: r::T2,
        },
        ArxOp::LoadDyn {
            dst: r::T2,
            table_base: r::S3_BASE,
            index_reg: r::D,
            cells: 256,
        },
        ArxOp::Add {
            dst: r::T,
            a: r::T,
            b: r::T2,
        },
        // r ^= F; swap(l, r).
        ArxOp::Xor {
            dst: r_reg,
            a: r_reg,
            b: r::T,
        },
        ArxOp::Copy {
            dst: r::SW,
            src: l_reg,
        },
        ArxOp::Copy {
            dst: l_reg,
            src: r_reg,
        },
        ArxOp::Copy {
            dst: r_reg,
            src: r::SW,
        },
    ]
}

/// The epilogue ops: undo the final swap, XOR in the last two P
/// entries, and (for the KSA) copy the running pair into the static
/// target.
fn epilogue_ops(l_reg: usize, r_reg: usize, target: Option<(usize, usize)>) -> Vec<ArxOp> {
    let mut ops = vec![
        ArxOp::Copy {
            dst: r::SW,
            src: l_reg,
        },
        ArxOp::Copy {
            dst: l_reg,
            src: r_reg,
        },
        ArxOp::Copy {
            dst: r_reg,
            src: r::SW,
        },
        ArxOp::Xor {
            dst: r_reg,
            a: r_reg,
            b: r::P + 16,
        },
        ArxOp::Xor {
            dst: l_reg,
            a: l_reg,
            b: r::P + 17,
        },
    ];
    if let Some((t0, t1)) = target {
        ops.push(ArxOp::Copy {
            dst: t0,
            src: l_reg,
        });
        ops.push(ArxOp::Copy {
            dst: t1,
            src: r_reg,
        });
    }
    ops
}

/// One KSA encryption as a single fat round entry: the 16 Feistel
/// rounds + the epilogue + the target write, ~295 ops in one Arx
/// layer.
fn ksa_encryption(l_reg: usize, r_reg: usize, target: (usize, usize)) -> Round {
    let mut ops: Vec<ArxOp> = Vec::with_capacity(300);
    for i in 0..16usize {
        ops.extend(feistel_round_ops(l_reg, r_reg, i));
    }
    ops.extend(epilogue_ops(l_reg, r_reg, Some(target)));
    round(vec![arx(ops)])
}

/// The cipher phase: 16 round entries (one Feistel round each) + 1
/// epilogue entry, operating on the block's L, R with no target write.
fn cipher_rounds() -> Vec<Round> {
    let mut layers: Vec<Round> = Vec::with_capacity(17);
    for i in 0..16usize {
        layers.push(round(vec![arx(feistel_round_ops(r::L, r::R, i))]));
    }
    layers.push(round(vec![arx(epilogue_ops(r::L, r::R, None))]));
    layers
}

/// Blowfish's full cipher (key schedule + encryption, ~154 K ops) as a
/// [`Primitive`].
pub fn blowfish() -> Primitive {
    let mut rounds: Vec<_> = Vec::with_capacity(539);
    // ── Round 0: the mask register + the 18 P XOR-ins ───────────────
    let mut init_ops = vec![ArxOp::AddConst {
        dst: r::MASK,
        value: 0xff,
    }];
    for i in 0..18usize {
        init_ops.push(ArxOp::XorKey {
            dst: r::P + i,
            round_key: 0,
            word: i % 4,
        });
    }
    rounds.push(round(vec![arx(init_ops)]));
    // ── Rounds 1-521: the 521 KSA encryptions ───────────────────────
    // e < 9: the P targets; e >= 9: the S-box targets (sb = (e-9)/128,
    // pair (e-9) % 128).
    for e in 0..521usize {
        let target = if e < 9 {
            (r::P + 2 * e, r::P + 2 * e + 1)
        } else {
            let k = e - 9;
            let sb = k / 128;
            let pos = 2 * (k % 128);
            (r::S0 + 256 * sb + pos, r::S0 + 256 * sb + pos + 1)
        };
        rounds.push(ksa_encryption(r::LK, r::RK, target));
    }
    // ── Rounds 522-538: the cipher phase on the block's L, R ────────
    rounds.extend(cipher_rounds());

    Primitive {
        name: "BLOWFISH-128".into(),
        block_bits: r::BLOCK_BITS,
        key_bits: 128,
        scratch_bits: r::STATE_BITS - r::BLOCK_BITS,
        block_codec: Codec::BYTES,
        key_codec: Codec::big(32),
        sboxes: vec![],
        rounds,
        key_schedule: KeySchedule::Independent {
            round_keys: 1,
            round_key_bits: 128,
        },
        feed_forward: FeedForward::None,
        kind: Kind::Feistel,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::sym_ir::eval_rounds;
    use crate::cryptanalysis::sym_ir::primitives::testutil::{rand_vec, rng, RANDOM_PAIRS};
    use crate::symmetric::blowfish::{Blowfish, P_INIT, S_INIT};

    /// Pack the π-initialized tables + (l, r) into the block: the
    /// tables little-endian per 32-bit register (the IR's byte order),
    /// (l, r) as the caller sets them.
    fn init_block() -> Vec<u8> {
        let mut block = Vec::with_capacity(4176);
        for &w in P_INIT.iter() {
            block.extend_from_slice(&w.to_le_bytes());
        }
        for sbox in S_INIT.iter() {
            for &w in sbox.iter() {
                block.extend_from_slice(&w.to_le_bytes());
            }
        }
        block.extend_from_slice(&0u32.to_le_bytes()); // L
        block.extend_from_slice(&0u32.to_le_bytes()); // R
        block
    }

    /// Unpack the block's P/S into the reference shapes.
    fn unpack_ps(block: &[u8]) -> ([u32; 18], [[u32; 256]; 4]) {
        let rd = |off: usize| u32::from_le_bytes(block[off..off + 4].try_into().unwrap());
        let mut p = [0u32; 18];
        for i in 0..18 {
            p[i] = rd(4 * i);
        }
        let mut s = [[0u32; 256]; 4];
        for sb in 0..4 {
            for i in 0..256 {
                s[sb][i] = rd(4 * (18 + 256 * sb + i));
            }
        }
        (p, s)
    }

    /// The key schedule: the π tables + key through the 521 KSA
    /// encryptions (rounds 0-521) give the reference's P/S.
    #[test]
    fn blowfish_key_schedule_matches_reference() {
        let p = blowfish();
        p.validate().expect("primitive validates");
        for key in [
            vec![0u8; 16],
            (0..16u8).collect::<Vec<u8>>(),
            b"Blowfish key!!!!".to_vec(),
        ] {
            let block = init_block();
            let state = eval_rounds(&p, &key, &block, 522);
            let (got_p, got_s) = unpack_ps(&state);
            let want = Blowfish::new(&key).unwrap();
            assert_eq!(got_p, want.p, "KSA phase P, key {key:02x?}");
            assert_eq!(got_s, want.s, "KSA phase S, key {key:02x?}");
        }
    }

    /// The encryption: the full 539-round run's L, R equal the
    /// reference's `encrypt_block` (big-endian halves).
    #[test]
    fn blowfish_encryption_matches_reference() {
        let p = blowfish();
        let key: Vec<u8> = (7..23u8).collect();
        let pt_bytes: [u8; 8] = std::array::from_fn(|i| 0x10 + i as u8);
        let l = u32::from_be_bytes(pt_bytes[0..4].try_into().unwrap());
        let rr = u32::from_be_bytes(pt_bytes[4..8].try_into().unwrap());
        let mut block = init_block();
        block[4168..4172].copy_from_slice(&l.to_le_bytes());
        block[4172..4176].copy_from_slice(&rr.to_le_bytes());
        let state = eval_rounds(&p, &key, &block, 539);
        let got_l = u32::from_le_bytes(state[4168..4172].try_into().unwrap());
        let got_r = u32::from_le_bytes(state[4172..4176].try_into().unwrap());
        let mut blk = pt_bytes;
        Blowfish::new(&key).unwrap().encrypt_block(&mut blk);
        let want_l = u32::from_be_bytes(blk[0..4].try_into().unwrap());
        let want_r = u32::from_be_bytes(blk[4..8].try_into().unwrap());
        assert_eq!((got_l, got_r), (want_l, want_r), "encryption");
    }

    /// Fidelity gate: `RANDOM_PAIRS` random 16-byte keys × random
    /// plaintexts — the full cipher against the reference.
    #[test]
    fn blowfish_matches_reference_on_random_pairs() {
        let p = blowfish();
        let mut r = rng(0x815f);
        for i in 0..RANDOM_PAIRS {
            let key = rand_vec(&mut r, 16);
            let pt: [u8; 8] = rand_vec(&mut r, 8).try_into().unwrap();
            let l = u32::from_be_bytes(pt[0..4].try_into().unwrap());
            let rr = u32::from_be_bytes(pt[4..8].try_into().unwrap());
            let mut block = init_block();
            block[4168..4172].copy_from_slice(&l.to_le_bytes());
            block[4172..4176].copy_from_slice(&rr.to_le_bytes());
            let state = eval_rounds(&p, &key, &block, 539);
            let got_l = u32::from_le_bytes(state[4168..4172].try_into().unwrap());
            let got_r = u32::from_le_bytes(state[4172..4176].try_into().unwrap());
            let mut blk = pt;
            Blowfish::new(&key).unwrap().encrypt_block(&mut blk);
            let want_l = u32::from_be_bytes(blk[0..4].try_into().unwrap());
            let want_r = u32::from_be_bytes(blk[4..8].try_into().unwrap());
            assert_eq!((got_l, got_r), (want_l, want_r), "pair {i}");
        }
    }

    /// Structure and registry integration: the registered name resolves,
    /// the metadata matches, and the registry default key reproduces
    /// the reference.
    #[test]
    fn blowfish_registry_entry_works() {
        use crate::cryptanalysis::cipher_registry::{primitive_by_name, RegisteredCipher};
        let p = blowfish();
        assert_eq!(p.name, "BLOWFISH-128");
        assert_eq!(p.block_bytes(), 4176);
        assert_eq!(p.key_bytes(), 16);
        assert_eq!(p.num_rounds(), 539, "init + 521 KSA + 16 cipher + epilogue");
        assert_eq!(p.kind, Kind::Feistel);
        assert!(p.sboxes.is_empty(), "the S-boxes are state, not tables");

        let (rp, key) = primitive_by_name("blowfish").expect("blowfish registered");
        assert_eq!(rp.name, "BLOWFISH-128");
        let rc = RegisteredCipher::from_name("blowfish").expect("from_name");
        let pt: [u8; 8] = std::array::from_fn(|i| 0x30 + i as u8);
        let l = u32::from_be_bytes(pt[0..4].try_into().unwrap());
        let rr = u32::from_be_bytes(pt[4..8].try_into().unwrap());
        let mut block = init_block();
        block[4168..4172].copy_from_slice(&l.to_le_bytes());
        block[4172..4176].copy_from_slice(&rr.to_le_bytes());
        let state = rc.encrypt(&block);
        let got_l = u32::from_le_bytes(state[4168..4172].try_into().unwrap());
        let got_r = u32::from_le_bytes(state[4172..4176].try_into().unwrap());
        let mut blk = pt;
        Blowfish::new(&key).unwrap().encrypt_block(&mut blk);
        let want_l = u32::from_be_bytes(blk[0..4].try_into().unwrap());
        let want_r = u32::from_be_bytes(blk[4..8].try_into().unwrap());
        assert_eq!((got_l, got_r), (want_l, want_r), "registry default key");
    }
}
#[cfg(test)]
mod ksa_debug_tests {
    use super::*;
    use crate::cryptanalysis::sym_ir::eval_rounds;
    use crate::symmetric::blowfish::{Blowfish, P_INIT, S_INIT};

    /// Test-local copy of the reference `f` + `encrypt_lr` + key
    /// schedule (the reference fns are private), returning the running
    /// (l, r) after each of the 521 encryptions.
    fn ref_ksa_trace(key: &[u8]) -> Vec<(u32, u32)> {
        fn f(s: &[[u32; 256]; 4], x: u32) -> u32 {
            let a = (x >> 24) as usize;
            let b = ((x >> 16) & 0xff) as usize;
            let c = ((x >> 8) & 0xff) as usize;
            let d = (x & 0xff) as usize;
            (s[0][a].wrapping_add(s[1][b]) ^ s[2][c]).wrapping_add(s[3][d])
        }
        fn encrypt_lr(p: &[u32; 18], s: &[[u32; 256]; 4], l: u32, r: u32) -> (u32, u32) {
            let mut l = l;
            let mut r = r;
            for i in 0..16 {
                l ^= p[i];
                r ^= f(s, l);
                core::mem::swap(&mut l, &mut r);
            }
            core::mem::swap(&mut l, &mut r);
            r ^= p[16];
            l ^= p[17];
            (l, r)
        }
        let mut p = P_INIT;
        let mut s = S_INIT;
        let klen = key.len();
        for i in 0..18 {
            let mut data: u32 = 0;
            for j in 0..4 {
                data = (data << 8) | (key[(i * 4 + j) % klen] as u32);
            }
            p[i] ^= data;
        }
        let mut trace = Vec::with_capacity(521);
        let mut l: u32 = 0;
        let mut r: u32 = 0;
        for i in (0..18).step_by(2) {
            let (nl, nr) = encrypt_lr(&p, &s, l, r);
            l = nl;
            r = nr;
            p[i] = l;
            p[i + 1] = r;
            trace.push((l, r));
        }
        for sb in 0..4 {
            for i in (0..256).step_by(2) {
                let (nl, nr) = encrypt_lr(&p, &s, l, r);
                l = nl;
                r = nr;
                s[sb][i] = l;
                s[sb][i + 1] = r;
                trace.push((l, r));
            }
        }
        trace
    }

    #[test]
    fn ksa_trace_bisection() {
        let p = blowfish();
        let key = vec![0u8; 16];
        let block = {
            let mut b = Vec::with_capacity(4176);
            for &w in P_INIT.iter() {
                b.extend_from_slice(&w.to_le_bytes());
            }
            for sbox in S_INIT.iter() {
                for &w in sbox.iter() {
                    b.extend_from_slice(&w.to_le_bytes());
                }
            }
            b.extend_from_slice(&0u32.to_le_bytes());
            b.extend_from_slice(&0u32.to_le_bytes());
            b
        };
        let trace = ref_ksa_trace(&key);
        // Run the KSA encryption-by-encryption: after round 1 + e
        // rounds, (LK, RK) = the trace's e-th entry. The scratch
        // registers are not in the block, so compare via the P/S
        // writes: after round 1 + (e+1), the target pair = (LK, RK).
        // For e < 9 the target is P[2e], P[2e+1]; for e >= 9 it is the
        // S pair. Compare the written pair against the trace.
        let rd = |off: usize| u32::from_le_bytes(block[off..off + 4].try_into().unwrap());
        let _ = rd;
        for e in 0..521usize {
            let state = eval_rounds(&p, &key, &block, 1 + e + 1);
            // The written (l, r) pair for encryption e:
            let (got_l, got_r) = if e < 9 {
                (
                    u32::from_le_bytes(state[8 * e..8 * e + 4].try_into().unwrap()),
                    u32::from_le_bytes(state[8 * e + 4..8 * e + 8].try_into().unwrap()),
                )
            } else {
                let k = e - 9;
                let sb = k / 128;
                let pos = 2 * (k % 128);
                let base = 4 * (18 + 256 * sb + pos);
                (
                    u32::from_le_bytes(state[base..base + 4].try_into().unwrap()),
                    u32::from_le_bytes(state[base + 4..base + 8].try_into().unwrap()),
                )
            };
            let (want_l, want_r) = trace[e];
            if (got_l, got_r) != (want_l, want_r) {
                panic!("encryption {e} diverges: got ({got_l:#010x}, {got_r:#010x}) want ({want_l:#010x}, {want_r:#010x})");
            }
        }
        println!("all 521 KSA encryptions match");
    }
}
