//! Serpent — 128-bit block cipher with 32 rounds.
//!
//! Designed by Anderson, Biham, and Shamir (1998); a finalist in the
//! AES competition where it placed second to Rijndael, primarily on
//! performance grounds (Serpent is ~2× slower than AES in software).
//! It has a substantially larger security margin than AES — 32 rounds
//! vs. 10–14 — and is widely regarded as one of the most conservative
//! block-cipher designs from that era.
//!
//! # Structure
//! - 128-bit blocks (4 x little-endian u32 words)
//! - 256-bit master key (shorter keys are padded per the spec: append a
//!   `0x01` bit, then zero-pad to 256 bits)
//! - 32 rounds, each: `AddRoundKey -> S-box -> LinearTransform`, except the
//!   final round which replaces `LinearTransform` with one extra
//!   `AddRoundKey`
//! - 33 round keys derived via the prekey recurrence
//!   `w_i = ((w_{i-8} ^ w_{i-5} ^ w_{i-3} ^ w_{i-1} ^ phi ^ i) <<< 11)`
//!   where `phi = 0x9e3779b9` (the fractional part of the golden ratio).
//! - The eight 4-bit S-boxes (S0..S7) are applied in the *bitslice* form of
//!   the specification: nibble `j` is `(bit j of W0, bit j of W1, bit j of
//!   W2, bit j of W3)`, the block is loaded as four little-endian words
//!   and the round keys are used as computed, with **no** IP / FP.
//!
//! # Conformance and the earlier bug
//!
//! This implementation is the standard Serpent: it reproduces NESSIE set 1
//! vector 0 (key `80000000000000000000000000000000`, plaintext 0, ciphertext
//! `264E5481EFF42A4606ABDA06C0BFDA3D`) and the published vectors pinned in
//! the tests (source: the Crypto++ `TestData/serpentv.dat`, see the test
//! docs).
//!
//! Root cause of the earlier mismatch (it gave `722730aadcdbeae3e0e12dcd698e8812`
//! for that vector): the block was passed through an initial permutation IP
//! (and the result through FP) *and* the bitsliced S-boxes and linear
//! transform were then run, while the round keys were left in bitslice form.
//! In the specification the IP/FP permutations exist only to convert the
//! plain description (contiguous-nibble S-boxes) to the bitslice one; the
//! bitslice description applies neither. Applying IP to the data but not to
//! the round keys is a different cipher. The S-boxes, linear transform, key
//! schedule and round structure were already correct. The earlier KAT tests
//! also compared against the Monte-Carlo file `ecb_e_m.txt`, which is the
//! wrong kind of vector for a single-block check (its entries are the result
//! of 10000 chained encryptions); they were never a fair test.
//!
//! # Side-channel posture
//!
//! S-box lookups go through a constant-time scan-and-select pattern
//! (`ct_sbox4`) instead of a direct `table[idx]` lookup, on the same
//! reasoning that motivated the AES `sbox_ct` rewrite earlier in this
//! crate: a 16-byte table fits in one cache line on every modern
//! CPU, so the cache-line channel is closed automatically — but a
//! direct index would still expose the secret nibble through other
//! micro-architectural channels (port contention, speculation).
//! The CT scan costs ~16× per S-box call but keeps the access
//! pattern uniform.
//!
//! The linear transform and the key schedule operate over the full state
//! with no input-dependent branching.
//!
//! # Caveats
//! - Serpent has no standardised AEAD construction in this crate;
//!   pair it with an independent MAC (e.g. HMAC-SHA-256) if you
//!   need authentication.

use subtle::{ConditionallySelectable, ConstantTimeEq};

// ── Constants ─────────────────────────────────────────────────────────────────

/// Golden-ratio fractional constant `(√5 − 1)/2 · 2^32`, used in the prekey
/// recurrence as a "nothing-up-my-sleeve" mixing value.
pub(crate) const PHI: u32 = 0x9e37_79b9;

/// The eight Serpent 4-bit S-boxes (S0..S7), as nibble-permutation tables.
/// Values are taken verbatim from Anderson–Biham–Shamir 1998, Appendix A.
#[rustfmt::skip]
pub(crate) const SBOX: [[u8; 16]; 8] = [
    [ 3,  8, 15,  1, 10,  6,  5, 11, 14, 13,  4,  2,  7,  0,  9, 12], // S0
    [15, 12,  2,  7,  9,  0,  5, 10,  1, 11, 14,  8,  6, 13,  3,  4], // S1
    [ 8,  6,  7,  9,  3, 12, 10, 15, 13,  1, 14,  4,  0, 11,  5,  2], // S2
    [ 0, 15, 11,  8, 12,  9,  6,  3, 13,  1,  2,  4, 10,  7,  5, 14], // S3
    [ 1, 15,  8,  3, 12,  0, 11,  6,  2,  5,  4, 10,  9, 14,  7, 13], // S4
    [15,  5,  2, 11,  4, 10,  9, 12,  0,  3, 14,  8, 13,  6,  7,  1], // S5
    [ 7,  2, 12,  5,  8,  4,  6, 11, 14,  9,  1, 15, 13,  3, 10,  0], // S6
    [ 1, 13, 15,  0, 14,  8,  2, 11,  7,  4, 12, 10,  9,  3,  5,  6], // S7
];

/// Per-S-box inverse, computed at compile time from `SBOX`.
const INV_SBOX: [[u8; 16]; 8] = compute_inv_sbox();

const fn compute_inv_sbox() -> [[u8; 16]; 8] {
    let mut out = [[0u8; 16]; 8];
    let mut s = 0;
    while s < 8 {
        let mut i = 0;
        while i < 16 {
            out[s][SBOX[s][i] as usize] = i as u8;
            i += 1;
        }
        s += 1;
    }
    out
}

// ── Constant-time 4-bit S-box lookup ─────────────────────────────────────────
//
// The full 16-entry scan keeps the access pattern uniform, mirroring
// the AES `sbox_ct` strategy.  A 16-byte table fits inside a single L1
// cache line on every modern CPU, so the *cache-line* channel is closed
// even with a direct lookup; the scan additionally closes the
// port-contention and speculation channels at the cost of a 16× per-
// call overhead.  Per encryption that is 32 nibbles × 32 rounds × 16 ≈
// 16k extra ops, comfortably under any practical bandwidth budget for
// non-bulk uses.

#[inline(always)]
fn ct_sbox4(table: &[u8; 16], idx: u8) -> u8 {
    let mut out: u8 = 0;
    let mut i: u8 = 0;
    while i < 16 {
        // `ct_eq` compiles to a constant-time equality compare;
        // `conditional_select` is volatile-cmov.  No branch on `idx`.
        let choice = i.ct_eq(&idx);
        out = u8::conditional_select(&out, &table[i as usize], choice);
        i += 1;
    }
    out
}

// ── Block / word helpers ─────────────────────────────────────────────────────

#[inline]
fn block_to_words(block: &[u8; 16]) -> [u32; 4] {
    [
        u32::from_le_bytes(block[0..4].try_into().unwrap()),
        u32::from_le_bytes(block[4..8].try_into().unwrap()),
        u32::from_le_bytes(block[8..12].try_into().unwrap()),
        u32::from_le_bytes(block[12..16].try_into().unwrap()),
    ]
}

#[inline]
fn words_to_block(words: &[u32; 4]) -> [u8; 16] {
    let mut out = [0u8; 16];
    out[0..4].copy_from_slice(&words[0].to_le_bytes());
    out[4..8].copy_from_slice(&words[1].to_le_bytes());
    out[8..12].copy_from_slice(&words[2].to_le_bytes());
    out[12..16].copy_from_slice(&words[3].to_le_bytes());
    out
}

// ── S-box (bit-sliced) ───────────────────────────────────────────────────────

fn apply_sbox_bitslice(table: &[u8; 16], state: &mut [u32; 4]) {
    let mut new_state = [0u32; 4];
    for bit_pos in 0..32 {
        let nibble = ((state[0] >> bit_pos) & 1) as u8
            | (((state[1] >> bit_pos) & 1) as u8) << 1
            | (((state[2] >> bit_pos) & 1) as u8) << 2
            | (((state[3] >> bit_pos) & 1) as u8) << 3;
        let s = ct_sbox4(table, nibble) as u32;
        new_state[0] |= (s & 1) << bit_pos;
        new_state[1] |= ((s >> 1) & 1) << bit_pos;
        new_state[2] |= ((s >> 2) & 1) << bit_pos;
        new_state[3] |= ((s >> 3) & 1) << bit_pos;
    }
    *state = new_state;
}

#[inline]
pub(crate) fn sbox(round: usize, state: &mut [u32; 4]) {
    apply_sbox_bitslice(&SBOX[round % 8], state);
}

#[inline]
fn sbox_inv(round: usize, state: &mut [u32; 4]) {
    apply_sbox_bitslice(&INV_SBOX[round % 8], state);
}

// ── Linear Transform ─────────────────────────────────────────────────────────
//
// Verbatim from Anderson–Biham–Shamir §3 — the bit-rotation and shift
// constants are the published values; no operand-dependent branching.

pub(crate) fn lt(state: &mut [u32; 4]) {
    state[0] = state[0].rotate_left(13);
    state[2] = state[2].rotate_left(3);
    state[1] ^= state[0] ^ state[2];
    state[3] ^= state[2] ^ (state[0] << 3);
    state[1] = state[1].rotate_left(1);
    state[3] = state[3].rotate_left(7);
    state[0] ^= state[1] ^ state[3];
    state[2] ^= state[3] ^ (state[1] << 7);
    state[0] = state[0].rotate_left(5);
    state[2] = state[2].rotate_left(22);
}

fn lt_inv(state: &mut [u32; 4]) {
    state[2] = state[2].rotate_right(22);
    state[0] = state[0].rotate_right(5);
    state[2] ^= state[3] ^ (state[1] << 7);
    state[0] ^= state[1] ^ state[3];
    state[3] = state[3].rotate_right(7);
    state[1] = state[1].rotate_right(1);
    state[3] ^= state[2] ^ (state[0] << 3);
    state[1] ^= state[0] ^ state[2];
    state[2] = state[2].rotate_right(3);
    state[0] = state[0].rotate_right(13);
}

// ── Key schedule ─────────────────────────────────────────────────────────────

/// 33 round keys of 4 × `u32` each (one per round plus a final post-
/// whitening key).  The struct is `Drop`-zeroized to scrub round keys
/// from memory after use; this is best-effort (Rust's stack-spill /
/// register-spill semantics are not guaranteed) but matches the
/// `RsaPrivateKey` policy elsewhere in the crate.
#[derive(Clone)]
pub struct SerpentKey {
    pub(crate) round_keys: [[u32; 4]; 33],
}

impl Drop for SerpentKey {
    fn drop(&mut self) {
        for rk in &mut self.round_keys {
            for w in rk.iter_mut() {
                *w = 0;
            }
        }
    }
}

impl SerpentKey {
    /// Build a Serpent key.  Accepts any key length up to 32 bytes; if
    /// shorter than 32 bytes, the spec's padding (`0x01` then zero-pad
    /// to 256 bits) is applied.
    pub fn new(key: &[u8]) -> Result<Self, &'static str> {
        if key.len() > 32 {
            return Err("Serpent key must be at most 32 bytes");
        }

        // Step 1: pad to 256 bits with the canonical "1 then 0s" suffix.
        let mut padded = [0u8; 32];
        padded[..key.len()].copy_from_slice(key);
        if key.len() < 32 {
            padded[key.len()] = 0x01;
        }

        // Step 2: prekeys w_{-8} .. w_{131}, indexed in `prek` as 0..140.
        let mut prek = [0u32; 140];
        for i in 0..8 {
            prek[i] = u32::from_le_bytes(padded[i * 4..i * 4 + 4].try_into().unwrap());
        }
        for i in 8..140 {
            // The recurrence's index `j = i - 8` (i.e. `w_j`) is mixed in
            // via XOR.  Rotation is by 11 bits — fixed per step.
            let j = (i - 8) as u32;
            let v = prek[i - 8] ^ prek[i - 5] ^ prek[i - 3] ^ prek[i - 1] ^ PHI ^ j;
            prek[i] = v.rotate_left(11);
        }

        // Step 3: derive round keys K_0..K_32.  S-box used for K_i is
        // S_{(35 - i) mod 8}, applied bit-sliced.  No operand-dependent
        // path — just a fixed sequence of 33 `apply_sbox_bitslice`
        // calls with statically determined S-box indices.
        let mut round_keys = [[0u32; 4]; 33];
        for i in 0..33 {
            let s_idx = (35 - i) % 8;
            let mut nibble_state = [
                prek[8 + 4 * i],
                prek[8 + 4 * i + 1],
                prek[8 + 4 * i + 2],
                prek[8 + 4 * i + 3],
            ];
            apply_sbox_bitslice(&SBOX[s_idx], &mut nibble_state);
            round_keys[i] = nibble_state;
        }

        // Scrub the prekey scratch buffer; `padded` will be dropped at
        // function end and the compiler is free to reuse its stack
        // slot, but we still wipe it to reduce the residual window.
        for w in prek.iter_mut() {
            *w = 0;
        }

        Ok(SerpentKey { round_keys })
    }
}

// ── Block encryption / decryption ────────────────────────────────────────────

#[inline(always)]
pub(crate) fn xor_round_key(state: &mut [u32; 4], rk: &[u32; 4]) {
    state[0] ^= rk[0];
    state[1] ^= rk[1];
    state[2] ^= rk[2];
    state[3] ^= rk[3];
}

/// Encrypt one 16-byte block under `key`.  Pure block primitive — for
/// streams of multiple blocks, wrap in a mode (CTR, etc.).
pub fn serpent_encrypt(key: &SerpentKey, block: &[u8; 16]) -> [u8; 16] {
    let mut state = block_to_words(block);

    // Rounds 0..30: AddRoundKey → S → LT
    for i in 0..31 {
        xor_round_key(&mut state, &key.round_keys[i]);
        sbox(i, &mut state);
        lt(&mut state);
    }
    // Round 31 (final): AddRoundKey → S7 → AddRoundKey (no LT)
    xor_round_key(&mut state, &key.round_keys[31]);
    sbox(31, &mut state); // S_{31 mod 8} = S_7
    xor_round_key(&mut state, &key.round_keys[32]);

    words_to_block(&state)
}

/// Decrypt one 16-byte block under `key`.  Inverse of `serpent_encrypt`.
pub fn serpent_decrypt(key: &SerpentKey, block: &[u8; 16]) -> [u8; 16] {
    let mut state = block_to_words(block);

    // Reverse the final round.
    xor_round_key(&mut state, &key.round_keys[32]);
    sbox_inv(31, &mut state);
    xor_round_key(&mut state, &key.round_keys[31]);

    // Reverse rounds 30 down to 0.
    for i in (0..31).rev() {
        lt_inv(&mut state);
        sbox_inv(i, &mut state);
        xor_round_key(&mut state, &key.round_keys[i]);
    }

    words_to_block(&state)
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    fn hex_block(s: &str) -> [u8; 16] {
        let bytes = hex::decode(s).unwrap();
        bytes.try_into().unwrap()
    }

    #[test]
    fn sbox_inverses_are_consistent() {
        // For every (s_idx, nibble), INV_SBOX[s_idx][SBOX[s_idx][n]] == n.
        for s in 0..8 {
            for n in 0..16 {
                let f = SBOX[s][n] as usize;
                assert_eq!(
                    INV_SBOX[s][f] as usize, n,
                    "SBOX{} inverse broken at {}",
                    s, n
                );
            }
        }
    }

    #[test]
    fn ct_sbox4_matches_direct_lookup() {
        // The CT scan must produce identical results to direct table indexing.
        for s in 0..8 {
            for n in 0..16u8 {
                assert_eq!(ct_sbox4(&SBOX[s], n), SBOX[s][n as usize]);
                assert_eq!(ct_sbox4(&INV_SBOX[s], n), INV_SBOX[s][n as usize]);
            }
        }
    }

    #[test]
    fn lt_is_invertible() {
        // Apply LT then LT^(-1); must recover the input.
        let mut state = [0xdeadbeefu32, 0xcafebabe, 0x12345678, 0xfedcba98];
        let original = state;
        lt(&mut state);
        assert_ne!(state, original, "LT must mix the state");
        lt_inv(&mut state);
        assert_eq!(state, original, "LT^(-1) must recover input");
    }

    #[test]
    fn round_trip_short_key() {
        let key = SerpentKey::new(b"0123456789abcdef").unwrap(); // 128-bit key, padded
        let pt = *b"sensitive block!";
        let ct = serpent_encrypt(&key, &pt);
        assert_ne!(ct, pt, "encryption is not identity");
        let recovered = serpent_decrypt(&key, &ct);
        assert_eq!(recovered, pt);
    }

    #[test]
    fn round_trip_full_key() {
        let key_bytes = [0x42u8; 32];
        let key = SerpentKey::new(&key_bytes).unwrap();
        let pt = [0xa5u8; 16];
        let ct = serpent_encrypt(&key, &pt);
        assert_ne!(ct, pt);
        assert_eq!(serpent_decrypt(&key, &ct), pt);
    }

    #[test]
    fn round_trip_zero_key_zero_block() {
        let key = SerpentKey::new(&[0u8; 32]).unwrap();
        let pt = [0u8; 16];
        let ct = serpent_encrypt(&key, &pt);
        assert_ne!(ct, pt, "zero-key, zero-block must not stay zero");
        assert_eq!(serpent_decrypt(&key, &ct), pt);
    }

    #[test]
    fn distinct_plaintexts_diverge() {
        let key = SerpentKey::new(b"sample key 32 bytes long......!!").unwrap();
        let pt1 = [0u8; 16];
        let mut pt2 = [0u8; 16];
        pt2[0] = 1; // single-bit difference
        let c1 = serpent_encrypt(&key, &pt1);
        let c2 = serpent_encrypt(&key, &pt2);
        assert_ne!(c1, c2);
        // Avalanche sanity: ≥ ~50% of bits should differ.  The lower
        // bound of 32 bits is well below the expected 64 and avoids
        // flakiness; one-bit-difference encryptions in any well-
        // designed cipher must change roughly half the output bits.
        let differing = c1
            .iter()
            .zip(c2.iter())
            .map(|(a, b)| (a ^ b).count_ones() as usize)
            .sum::<usize>();
        assert!(
            differing >= 32,
            "too few output bits flipped: {}",
            differing
        );
    }

    #[test]
    fn distinct_keys_diverge() {
        let pt = *b"plaintext block!";
        let k1 = SerpentKey::new(&[0u8; 32]).unwrap();
        let mut k2_bytes = [0u8; 32];
        k2_bytes[0] = 1; // single-bit different key
        let k2 = SerpentKey::new(&k2_bytes).unwrap();
        let c1 = serpent_encrypt(&k1, &pt);
        let c2 = serpent_encrypt(&k2, &pt);
        assert_ne!(c1, c2);
    }

    #[test]
    fn rejects_oversize_key() {
        assert!(SerpentKey::new(&[0u8; 33]).is_err());
        assert!(SerpentKey::new(&[0u8; 32]).is_ok());
        assert!(SerpentKey::new(&[]).is_ok()); // padding fills to 256 bits
    }

    /// Published vectors, one `key  plaintext  ciphertext` line each (hex),
    /// copied verbatim from the Crypto++ test data
    /// <https://raw.githubusercontent.com/weidai11/cryptopp/master/TestData/serpentv.dat>
    /// (fetched 2026-11-29, 12 lines). Line 5 (128-bit key
    /// `8000...00`, plaintext 0, ciphertext `264E5481...BFDA3D`) is NESSIE
    /// set 1 vector 0; lines 9 and 12 are the AES-submission key/plaintext
    /// pair `000102...`/`00112233...`. 5 vectors have a 128-bit key, 4 a
    /// 192-bit key, 3 a 256-bit key. (These are single-block known-answer
    /// vectors, unlike the Monte-Carlo file `ecb_e_m.txt` that the previous
    /// tests used.)
    pub(crate) const PUBLISHED: &str = "\
00000000000000000000000000000000  d29d576fcea3a3a7ed9099f29273d78e  b2288b968ae8b08648d1ce9606fd992d
00000000000000000000000000000000  d29d576fcea3a3a7ed9099f26d8c2871  563a8403ff5309d62370b1dcf5a11edd
ffeeddccbbaa99887766554433221100  1032547698badcfeefcdab8967452301  d5baa00a4bb9d8a7c981c8dc90d89d92
ffeeddccbbaa99887766554433221100  145f0b8b663176b95dcab7e9dcd5cc24  1032547698badcfeefcdab8967452301
80000000000000000000000000000000  00000000000000000000000000000000  264E5481EFF42A4606ABDA06C0BFDA3D
000000000000000000000000000000000000000000000000  d29d576fceaba3a7ed9899f2927bd78e  130e353e1037c22405e8faefb2c3c3e9
8899aabbccddeeffffeeddccbbaa99887766554433221100  1032547698badcfeefcdab8967452301  da860842b720802bf404a4c71034879a
8899aabbccddeeffffeeddccbbaa99887766554433221100  b2696bd0d98c17953e4239225d27202c  1032547698badcfeefcdab8967452301
000102030405060708090A0B0C0D0E0F1011121314151617  4528CACCB954D450655E8CFD71CBFAC7  00112233445566778899AABBCCDDEEFF
0000000000000000000000000000000000000000000000000000000000000000  92074732d84e1841a013a0034c52bf50  81c4eb7b8ad9a8d0f2aa5d7bd626b560
00112233445566778899aabbccddeeffffeeddccbbaa99887766554433221100  1032547698badcfeefcdab8967452301  93df9a3cafe387bd999eebe393a17fca
000102030405060708090A0B0C0D0E0F101112131415161718191A1B1C1D1E1F  3DA46FFA6F4D6F30CD258333E5A61369  00112233445566778899AABBCCDDEEFF
";

    fn published() -> Vec<(Vec<u8>, [u8; 16], [u8; 16])> {
        PUBLISHED
            .lines()
            .map(|l| {
                let f: Vec<&str> = l.split_whitespace().collect();
                assert_eq!(f.len(), 3);
                (hex::decode(f[0]).unwrap(), hex_block(f[1]), hex_block(f[2]))
            })
            .collect()
    }

    /// Every line, as `(key, column 2) -> column 3`; decryption inverts.
    #[test]
    fn published_vectors_all_key_sizes() {
        let v = published();
        let mut by_len = std::collections::BTreeMap::new();
        for (k, pt, ct) in &v {
            let key = SerpentKey::new(k).unwrap();
            assert_eq!(&serpent_encrypt(&key, pt), ct, "key {}", hex::encode(k));
            assert_eq!(&serpent_decrypt(&key, ct), pt, "key {}", hex::encode(k));
            *by_len.entry(k.len() * 8).or_insert(0) += 1;
        }
        assert_eq!(by_len.get(&128), Some(&5));
        assert_eq!(by_len.get(&192), Some(&4));
        assert_eq!(by_len.get(&256), Some(&3));
    }

    /// NESSIE set 1 vector 0, the case the previous implementation failed
    /// (it produced `722730aadcdbeae3e0e12dcd698e8812`).
    #[test]
    fn nessie_set1_vector0() {
        let mut k = [0u8; 16];
        k[0] = 0x80;
        let key = SerpentKey::new(&k).unwrap();
        let ct = serpent_encrypt(&key, &[0u8; 16]);
        assert_eq!(ct, hex_block("264E5481EFF42A4606ABDA06C0BFDA3D"));
        assert_ne!(ct, hex_block("722730aadcdbeae3e0e12dcd698e8812"));
    }

    // ── Independent reference ────────────────────────────────────────────
    //
    // Written from the specification and sharing no code with the
    // implementation above: the *plain* (non-bitsliced) description. The
    // state is a 128-bit integer; IP/FP are applied to data and to every
    // round key; the S-boxes act on contiguous nibbles; the linear
    // transform is derived by tracking, for each bit of the four words,
    // which input bits it depends on.

    /// Serpent S-boxes S0..S7 (Anderson-Biham-Shamir 1998, Appendix A,
    /// restated here as a second copy for the reference).
    #[rustfmt::skip]
    const REF_S: [[u8; 16]; 8] = [
        [3, 8,15, 1,10, 6, 5,11,14,13, 4, 2, 7, 0, 9,12],
        [15,12, 2, 7, 9, 0, 5,10, 1,11,14, 8, 6,13, 3, 4],
        [8, 6, 7, 9, 3,12,10,15,13, 1,14, 4, 0,11, 5, 2],
        [0,15,11, 8,12, 9, 6, 3,13, 1, 2, 4,10, 7, 5,14],
        [1,15, 8, 3,12, 0,11, 6, 2, 5, 4,10, 9,14, 7,13],
        [15, 5, 2,11, 4,10, 9,12, 0, 3,14, 8,13, 6, 7, 1],
        [7, 2,12, 5, 8, 4, 6,11,14, 9, 1,15,13, 3,10, 0],
        [1,13,15, 0,14, 8, 2,11, 7, 4,12,10, 9, 3, 5, 6],
    ];

    fn bit(x: u128, i: usize) -> u128 {
        (x >> i) & 1
    }

    /// IP: bit `32 w + j` of the little-endian block (word `w`, bit `j`)
    /// goes to position `4 j + w`, so that the S-box `j` of the plain
    /// description reads the bits `(j of W0, j of W1, j of W2, j of W3)`.
    fn ref_ip(x: u128) -> u128 {
        let mut o = 0u128;
        for w in 0..4 {
            for j in 0..32 {
                o |= bit(x, 32 * w + j) << (4 * j + w);
            }
        }
        o
    }

    fn ref_fp(x: u128) -> u128 {
        let mut o = 0u128;
        for w in 0..4 {
            for j in 0..32 {
                o |= bit(x, 4 * j + w) << (32 * w + j);
            }
        }
        o
    }

    /// Row masks of the linear transform in the plain domain: output bit
    /// `o` of `LT(x)` is the parity of `x & rows[o]`.
    fn ref_lt_rows() -> Vec<u128> {
        // words[w][j]: mask of plain-domain input bits that bit j of word w
        // currently equals (word w, bit j is plain bit 4 j + w).
        let mut x: Vec<Vec<u128>> = (0..4)
            .map(|w| (0..32).map(|j| 1u128 << (4 * j + w)).collect())
            .collect();
        fn rotl(v: &[u128], n: usize) -> Vec<u128> {
            (0..32).map(|j| v[(j + 32 - n) % 32]).collect()
        }
        fn shl(v: &[u128], n: usize) -> Vec<u128> {
            (0..32).map(|j| if j >= n { v[j - n] } else { 0 }).collect()
        }
        fn xor(a: &[u128], b: &[u128]) -> Vec<u128> {
            a.iter().zip(b).map(|(p, q)| p ^ q).collect()
        }
        x[0] = rotl(&x[0], 13);
        x[2] = rotl(&x[2], 3);
        x[1] = xor(&xor(&x[1], &x[0]), &x[2]);
        x[3] = xor(&xor(&x[3], &x[2]), &shl(&x[0], 3));
        x[1] = rotl(&x[1], 1);
        x[3] = rotl(&x[3], 7);
        x[0] = xor(&xor(&x[0], &x[1]), &x[3]);
        x[2] = xor(&xor(&x[2], &x[3]), &shl(&x[1], 7));
        x[0] = rotl(&x[0], 5);
        x[2] = rotl(&x[2], 22);
        let mut rows = vec![0u128; 128];
        for w in 0..4 {
            for j in 0..32 {
                rows[4 * j + w] = x[w][j];
            }
        }
        rows
    }

    fn ref_sub(x: u128, s: usize) -> u128 {
        let mut o = 0u128;
        for j in 0..32 {
            let n = ((x >> (4 * j)) & 15) as usize;
            o |= (REF_S[s][n] as u128) << (4 * j);
        }
        o
    }

    /// Round keys `K^_0..K^_32` (already in the plain domain).
    fn ref_round_keys(key: &[u8]) -> Vec<u128> {
        let mut pad = key.to_vec();
        if pad.len() < 32 {
            pad.push(0x01);
            pad.resize(32, 0);
        }
        // w[0..8] are w_{-8}..w_{-1}; w[8 + i] is w_i.
        let mut w: Vec<u32> = pad
            .chunks(4)
            .map(|c| u32::from_le_bytes(c.try_into().unwrap()))
            .collect();
        for i in 0..132u32 {
            let n = w.len();
            let v = w[n - 8] ^ w[n - 5] ^ w[n - 3] ^ w[n - 1] ^ 0x9e37_79b9 ^ i;
            w.push(v.rotate_left(11));
        }
        let w = &w[8..];
        (0..33)
            .map(|i| {
                // Key words K_i = S_{(3 - i) mod 8} applied across
                // (w_{4i}, w_{4i+1}, w_{4i+2}, w_{4i+3}), bit by bit.
                let s = (3 + 8 * 5 - i) % 8;
                let mut k = 0u128;
                for j in 0..32 {
                    let mut nib = 0usize;
                    for t in 0..4 {
                        nib |= (((w[4 * i + t] >> j) & 1) as usize) << t;
                    }
                    let o = REF_S[s][nib] as u128;
                    for t in 0..4 {
                        k |= ((o >> t) & 1) << (32 * t + j);
                    }
                }
                ref_ip(k)
            })
            .collect()
    }

    fn ref_encrypt(key: &[u8], pt: &[u8; 16]) -> [u8; 16] {
        let ks = ref_round_keys(key);
        let rows = ref_lt_rows();
        let mut x = ref_ip(u128::from_le_bytes(*pt));
        for r in 0..32 {
            x = ref_sub(x ^ ks[r], r % 8);
            if r < 31 {
                let mut o = 0u128;
                for (b, m) in rows.iter().enumerate() {
                    o |= (((x & m).count_ones() & 1) as u128) << b;
                }
                x = o;
            } else {
                x ^= ks[32];
            }
        }
        ref_fp(x).to_le_bytes()
    }

    #[test]
    fn reference_matches_published_vectors() {
        for (k, pt, ct) in published() {
            assert_eq!(
                ref_encrypt(&k, &pt),
                ct,
                "reference, key {}",
                hex::encode(&k)
            );
        }
    }

    /// 1000 seeded key/plaintext pairs (key length cycling 16, 24, 32
    /// bytes): implementation == independent reference, and the decryption
    /// inverts. Seed 0x5e29e47 (SplitMix64 stream).
    #[test]
    fn implementation_matches_independent_reference_1000() {
        let mut st: u64 = 0x05e2_9e47;
        let mut next = || {
            st = st.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = st;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            z ^ (z >> 31)
        };
        for n in 0..1000usize {
            let klen = [16usize, 24, 32][n % 3];
            let key: Vec<u8> = (0..klen).map(|_| next() as u8).collect();
            let pt: [u8; 16] = std::array::from_fn(|_| next() as u8);
            let k = SerpentKey::new(&key).unwrap();
            let ct = serpent_encrypt(&k, &pt);
            assert_eq!(ct, ref_encrypt(&key, &pt), "pair {n}");
            assert_eq!(serpent_decrypt(&k, &ct), pt, "pair {n}");
        }
    }

    #[test]
    fn round_trip_many_random() {
        // Round-trip across a large number of random key/block pairs:
        // catches subtle bugs in the round structure (off-by-one in
        // round count, wrong S-box index, etc.) that single-vector
        // tests can miss.  Uses a deterministic LCG so failures
        // reproduce.
        let mut s: u64 = 0xdead_beef_cafe_babe;
        for _ in 0..32 {
            let mut key = [0u8; 32];
            let mut pt = [0u8; 16];
            for b in &mut key {
                s = s
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                *b = (s >> 56) as u8;
            }
            for b in &mut pt {
                s = s
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                *b = (s >> 56) as u8;
            }
            let k = SerpentKey::new(&key).unwrap();
            let ct = serpent_encrypt(&k, &pt);
            assert_eq!(serpent_decrypt(&k, &ct), pt);
        }
    }
}
