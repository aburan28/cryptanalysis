//! **Named-primitive registry** for the auto-attack CLI.
//!
//! Maps short identifiers (`toyspn-2r`, `aes-2r`, `present80-4r`,
//! `speck64-128-6r`, `chacha-w16-8r`, `sha256-16steps`, ...) to a
//! [`Primitive`] of the [`sym_ir`](crate::cryptanalysis::sym_ir) cipher IR, bound to a fixed key as a
//! [`KeyedPrimitive`]. The structural metadata in [`CipherEntry`] (block and
//! key size, kind, S-box, ARX presence) is read off the IR; which techniques
//! apply is decided by
//! [`applicable_techniques`](crate::cryptanalysis::sym_techniques::applicable_techniques),
//! not by a per-name flag.
//!
//! ## Names
//!
//! A base name with an optional `-Nr` (rounds) or `-Nsteps` suffix:
//!
//! | name | primitive |
//! |---|---|
//! | `aes-Nr` (`N` in 1..=10) | AES-128 cut to `N` rounds, last round keeps MixColumns, all-zero key (the historical `ReducedAes128` behaviour) |
//! | `aes128` | FIPS 197 AES-128, 10 rounds, no final MixColumns |
//! | `aes-small-Nr` (1..=15) | small-scale AES `SR(N,2,2,4)` |
//! | `present80`, `present80-Nr` (1..=31) | PRESENT-80; a cut version adds the post-whitening key after round `N` |
//! | `toyspn-Nr`, `toyspn-present-Nr` | 16-bit ToySpn with the Serpent-S0 / PRESENT S-box, master key `0xC0FFEE` |
//! | `speck64-128`, `speck128-128`, `speck128-256` (`-Nr`) | Speck |
//! | `simon64-128`, `simon128-128`, `simon128-256` (`-Nr`) | Simon |
//! | `chacha8`, `chacha12`, `chacha20` | ChaCha block function |
//! | `salsa20` | Salsa20/20 block function |
//! | `chacha-w8-Nr`, `chacha-w16-Nr`, `chacha-w32-Nr` | reduced-width ChaCha with `N` single rounds |
//! | `sha256`, `sha256-Nsteps` (1..=64) | SHA-256 compression, first `N` steps; the "key" is the 512-bit message block |
//!
//! Round 2 (WP6) families, all with an optional `-Nr` suffix:
//!
//! | name | primitive |
//! |---|---|
//! | `skinny64-128`, `skinny128-128` (`-Nr`) | SKINNY with the 128-bit key-only tweakey of `symmetric::skinny` (36 / 40 rounds) |
//! | `skinny64-64` (`-Nr`) | SKINNY-64/64, 32 rounds (not in `symmetric::skinny`; gated against a derived reference) |
//! | `camellia128` (`-Nr`) | Camellia-128 (18 rounds; post-whitening follows the last kept round). The FL/FL^-1 layers sit after rounds 6 and 12, so a cut with `N` >= 6 (resp. >= 12) includes the first (resp. both) FL/FL^-1 layer: `camellia128-6r` and `-12r` end with FL/FL^-1 and then post-whitening |
//! | `gift64`, `gift128` (`-Nr`) | GIFT-64-128 (28 rounds), GIFT-128-128 (40 rounds) |
//! | `serpent128` (`-Nr`) | Standard Serpent-128 (bitslice form, 32 rounds), bit-exact with `symmetric::serpent` and gated against NESSIE set 1 vector 0 (key `80000000000000000000000000000000`, pt 0, ct `264E5481EFF42A4606ABDA06C0BFDA3D`) and four more published vectors. A cut version keeps the cut round whole, no post-whitening. `serpent128-repo` (`-Nr`) is kept as a deprecated alias of the same primitive: it named the earlier non-standard implementation (fixed 2026-11-29), so old scripts keep running but now get the standard cipher |
//! | `sm4` (`-Nr`) | SM4 (32 rounds; the output reverse transform stays after the last kept round) |
//! | `keccakf1600` (`-Nr`) | Keccak-f\[1600\], first `N` of 24 rounds |
//! | `sha3-256` (`-Nr`) | one-block SHA3-256 permutation: input is the padded 136-byte rate block, output the first 136 bytes of the state |
//! | `ascon-p` (`-Nr`, `N` in 1..=12) | the Ascon permutation `p^N` (`ascon-p` is `p^12`) |
//! | `simon32-64`, `simon48-72`, `speck32-64`, `speck48-72` (`-Nr`) | Simon / Speck small sizes (no implementation in `symmetric/`; gated against an in-file reference) |
//! | `present128` (`-Nr`) | PRESENT-128; a cut version adds post-whitening like `present80-Nr` |
//! | `aes192`, `aes256` (`-Nr`) | FIPS 197; a cut version keeps MixColumns in the last round like `aes-Nr` |
//! | `des` (`-Nr`) | DES (16 rounds; IP in round 1, swap and IP^-1 in the last kept round); the 6-to-4-bit S-boxes are embedded as 6-in 6-out tables with zero high bits |
//! | `sha1`, `sha1-Nsteps` (1..=80) | SHA-1 compression; the "key" is the 512-bit message block |
//! | `blake2s` (`-Nr`, `N` in 1..=10) | BLAKE2s compression (`t = 0`, not last); the "key" is the 64-byte message block |
//! | `feal8` (`-Nr`, `N` in 1..=8) | FEAL-8 (Miyaguchi 1990, 64-bit key); round 1 is the pre-whitening + `R ^= L`, the last round the post-mix + post-whitening — `-Nr` keeps the first `N` rounds as described |
//! | `square` (`-Nr`, `N` in 1..=8) | SQUARE (FSE 1997; 8 rounds; the last round omits θ — `-Nr` keeps the first `N` rounds as described) |
//! | `skipjack` (`-Nr`, `N` in 1..=32) | Skipjack (NSA 1993; 32 rounds A^8 B^8 A^8 B^8; no key schedule — the 80-bit key *is* the cryptovariable) |
//! | `misty1` (`-Nr`, `N` in 1..=9) | MISTY1 (RFC 2994; 9 IR rounds: ek loads + FL pair, FO pair, interleaved FL pairs, final FL pair + output swap) |
//! | `kasumi` (`-Nr`, `N` in 1..=8) | KASUMI (3GPP TS 35.202; 8 rounds alternating FL/FO; the affine schedule is cipher-internal) |
//!
//! A name followed by `-Nr` cuts the primitive's round list to its first `N`
//! rounds when it has more than `N`; for the fixed-round names above the
//! suffix is the only way to ask for a reduced version. Cuts keep whole
//! round groups: `camellia128-6r` and `-12r` include the FL/FL^-1 layer that
//! follows round 6 / 12, and `des-Nr` / `serpent128-Nr` / `aes*-Nr` keep
//! the round-specific tails described in the table.
//!
//! Keys are [`default_key`] except where noted (AES: zero key; ToySpn:
//! `0xC0FFEE`), so repeated runs see the same instance.

use crate::cryptanalysis::boomerang::BlockCipher;
use crate::cryptanalysis::sbox::Sbox;
use crate::cryptanalysis::sym_bridge::{default_key, KeyedPrimitive};
use crate::cryptanalysis::sym_ir::primitives::{
aegis128l, aegis256, aes128, aes_ext, aes_round, aria, ascon, blake2s, blowfish, camellia, cast5, chacha, des, des3, feal8, gift, grain, hight, idea, kasumi, keccak, kuznyechik, lucifer, magma, mars, misty1, present128, present80, rc4, rc5, rc6, safer, salsa20, seed, serpent, sha1_compress, sha256_compress, simon, skinny, skipjack, sm4, speck, square, tea, threefish1024, threefish256, threefish512, toyspn, trivium, twofish, xtea
};
use crate::cryptanalysis::sym_ir::{Kind, Layer, Primitive, SboxId};
use crate::cryptanalysis::sym_techniques::ir_facts;

/// Structural metadata of a registered primitive, derived from its IR.
#[derive(Clone, Debug)]
pub struct CipherEntry {
    /// The registered name, normalised (e.g. `"toyspn-2r"`).
    pub name: String,
    /// One-line description generated from the IR.
    pub description: String,
    /// Block size in bytes.
    pub block_bytes: usize,
    /// Block size in bits.
    pub block_bits: usize,
    /// Key size in bits (0 for unkeyed permutations).
    pub key_bits: usize,
    /// Number of rounds in the IR description.
    pub rounds: usize,
    /// Structural family.
    pub kind: Kind,
    /// Whether some round contains an ARX layer.
    pub has_arx: bool,
    /// Common width of the S-box layers, if they all share one.
    pub sbox_width: Option<usize>,
    /// The first S-box of the description, if any.
    pub sbox: Option<Sbox>,
    /// A canonical `(alpha, delta)` pair for differential demos: bit 0 of
    /// byte 0 set.
    pub canonical_alpha: Vec<u8>,
    /// Canonical output difference (same value as `canonical_alpha`).
    pub canonical_delta: Vec<u8>,
}

impl CipherEntry {
    /// Derive the metadata from `p`, labelled `name`.
    pub fn from_primitive(name: &str, p: &Primitive) -> CipherEntry {
        let facts = ir_facts(p);
        let sbox_width = match facts.sbox_widths.as_slice() {
            [w] => Some(*w),
            _ => None,
        };
        let mut unit = vec![0u8; p.block_bytes()];
        unit[0] = 1;
        CipherEntry {
            name: name.to_string(),
            description: format!(
                "{} ({:?}, {}-bit block, {}-bit key, {} rounds{}{})",
                p.name,
                p.kind,
                p.block_bits,
                p.key_bits,
                p.rounds.len(),
                match sbox_width {
                    Some(w) => format!(", {w}-bit S-boxes"),
                    None => String::new(),
                },
                if facts.has_arx { ", ARX" } else { "" },
            ),
            block_bytes: p.block_bytes(),
            block_bits: p.block_bits,
            key_bits: p.key_bits,
            rounds: p.rounds.len(),
            kind: p.kind,
            has_arx: facts.has_arx,
            sbox_width,
            sbox: p.sboxes.first().cloned(),
            canonical_alpha: unit.clone(),
            canonical_delta: unit,
        }
    }
}

fn serpent_s0() -> Sbox {
    Sbox::new(
        4,
        4,
        vec![3, 8, 15, 1, 10, 6, 5, 11, 14, 13, 4, 2, 7, 0, 9, 12],
    )
    .unwrap()
}

fn present_sbox() -> Sbox {
    Sbox::new(
        4,
        4,
        vec![0xC, 5, 6, 0xB, 9, 0, 0xA, 0xD, 3, 0xE, 0xF, 8, 4, 7, 1, 2],
    )
    .unwrap()
}

/// Keep the first `n` rounds of `p`, renaming it `"{name}-{n}r"`. For
/// PRESENT-style descriptions the cut round receives the next round key as
/// post-whitening, so the output is not the raw S-box/pLayer state. Returns
/// `None` if `n` is 0 or exceeds the number of rounds.
fn cut_rounds(mut p: Primitive, n: usize, post_whiten: bool) -> Option<Primitive> {
    if n == 0 || n > p.rounds.len() {
        return None;
    }
    let had = p.rounds.len();
    p.rounds.truncate(n);
    if post_whiten && n < had {
        p.rounds[n - 1].layers.push(Layer::AddRoundKey {
            round_key: n,
            bit_offset: 0,
        });
    }
    p.name = format!("{}-{n}r", p.name);
    Some(p)
}

/// Split `"base-12r"` into `("base", 12, "r")` and `"base-12steps"` into
/// `("base", 12, "steps")`.
fn split_suffix(name: &str) -> Option<(&str, usize, &'static str)> {
    let (base, tail) = name.rsplit_once('-')?;
    for unit in ["steps", "r"] {
        if let Some(num) = tail.strip_suffix(unit) {
            if !num.is_empty() && num.bytes().all(|b| b.is_ascii_digit()) {
                return Some((
                    base,
                    num.parse().ok()?,
                    if unit == "r" { "r" } else { "steps" },
                ));
            }
        }
    }
    None
}

/// The all-zero key of `n` bytes (AES-192/256, like the zero AES-128 key).
fn default_key_bytes(n: usize) -> Vec<u8> {
    vec![0u8; n]
}

/// Build the [`Primitive`] and key registered under `name`, or `None`.
/// See the [module docs](self) for the grammar.
pub fn primitive_by_name(name: &str) -> Option<(Primitive, Vec<u8>)> {
    let with_default = |p: Primitive| {
        let k = default_key(&p);
        Some((p, k))
    };
    // Fixed names first.
    match name {
        "aes128" => return Some((aes128::aes128(), vec![0u8; 16])),
        "aegis256" => return with_default(aegis256::aegis256()),
        "aegis128l" => return with_default(aegis128l::aegis128l()),
        "aes-round" => return with_default(aes_round::aes_round()),
        "present80" => return with_default(present80::present80()),
        "speck64-128" => return with_default(speck::speck64_128()),
        "speck128-128" => return with_default(speck::speck128_128()),
        "speck128-256" => return with_default(speck::speck128_256()),
        "simon64-128" => return with_default(simon::simon64_128()),
        "simon128-128" => return with_default(simon::simon128_128()),
        "simon128-256" => return with_default(simon::simon128_256()),
        "chacha8" => return with_default(chacha::chacha8()),
        "chacha12" => return with_default(chacha::chacha12()),
        "chacha20" => return with_default(chacha::chacha20()),
        "sha256" => return with_default(sha256_compress::sha256_compress()),
        "skinny64-128" => return with_default(skinny::skinny64_128()),
        "skinny128-128" => return with_default(skinny::skinny128_128()),
        "gift64" => return with_default(gift::gift64()),
        "gift128" => return with_default(gift::gift128()),
        "grain" => return with_default(grain::grain()),
        "hight" => return with_default(hight::hight()),
        "idea" => return with_default(idea::idea()),
        "seed" => return with_default(seed::seed()),
        "rc5" => return with_default(rc5::rc5()),
        "safer64" => return with_default(safer::safer64()),
        "cast5" => return with_default(cast5::cast5()),
        "kasumi" => return with_default(kasumi::kasumi()),
        "serpent128" | "serpent128-repo" => return with_default(serpent::serpent128()),
        "sm4" => return with_default(sm4::sm4()),
        "square" => return with_default(square::square()),
        "rc4" => return with_default(rc4::rc4()),
        "threefish256" => return with_default(threefish256::threefish256()),
        "rc6" => return with_default(rc6::rc6()),
        "trivium" => return with_default(trivium::trivium()),
        "threefish1024" => return with_default(threefish1024::threefish1024()),
        "threefish512" => return with_default(threefish512::threefish512()),
        "salsa20" => return with_default(salsa20::salsa20()),
        "twofish128" => return with_default(twofish::twofish128()),
        "tea" => return with_default(tea::tea()),
        "xtea" => return with_default(xtea::xtea()),
        "keccakf1600" => return with_default(keccak::keccak_f1600()),
        "kuznyechik" => return with_default(kuznyechik::kuznyechik()),
        "lucifer" => return with_default(lucifer::lucifer()),
        "magma" => return with_default(magma::magma()),
        "mars" => return with_default(mars::mars()),
        "sha3-256" => return with_default(keccak::sha3_256_block()),
        "ascon-p" => return with_default(ascon::ascon_p12()),
        "simon32-64" => return with_default(simon::simon32_64()),
        "simon48-72" => return with_default(simon::simon48_72()),
        "speck32-64" => return with_default(speck::speck32_64()),
        "speck48-72" => return with_default(speck::speck48_72()),
        "present128" => return with_default(present128::present128()),
        "aes192" => return Some((aes_ext::aes192(), default_key_bytes(24))),
        "aes256" => return Some((aes_ext::aes256(), default_key_bytes(32))),
        "sha1" => return with_default(sha1_compress::sha1_compress()),
        "des" => return with_default(des::des()),
        "des3" => return with_default(des3::des3()),
        "feal8" | "feal-8" => return with_default(feal8::feal8()),
        "aria128" => return with_default(aria::aria128()),
        "camellia128" => return with_default(camellia::camellia128()),
        "misty1" => return with_default(misty1::misty1()),
        "skipjack" => return with_default(skipjack::skipjack()),
        "skinny64-64" => return with_default(skinny::skinny64_64()),
        "blake2s" => return with_default(blake2s::blake2s_compress()),
        "blowfish" => return with_default(blowfish::blowfish()),
        _ => {}
    }
    let (base, n, unit) = split_suffix(name)?;
    if n == 0 {
        return None;
    }
    if unit == "steps" {
        return match base {
            "sha256" if n <= 64 => with_default(sha256_compress::steps(n)),
            "sha1" if n <= 80 => with_default(sha1_compress::steps(n)),
            _ => None,
        };
    }
    let toy_key = || 0xC0FFEEu64.to_le_bytes().to_vec();
    match base {
        "aes" if n <= 10 => Some((aes128::reduced(n, true), vec![0u8; 16])),
        "aes-small" if n <= 15 => with_default(aes128::small_scale(n)),
        "toyspn" => Some((toyspn::toyspn(&serpent_s0(), n), toy_key())),
        "toyspn-present" => Some((toyspn::toyspn(&present_sbox(), n), toy_key())),
        "present80" => cut_rounds(present80::present80(), n, true).and_then(with_default),
        "speck64-128" => cut_rounds(speck::speck64_128(), n, false).and_then(with_default),
        "speck128-128" => cut_rounds(speck::speck128_128(), n, false).and_then(with_default),
        "speck128-256" => cut_rounds(speck::speck128_256(), n, false).and_then(with_default),
        "simon64-128" => cut_rounds(simon::simon64_128(), n, false).and_then(with_default),
        "simon128-128" => cut_rounds(simon::simon128_128(), n, false).and_then(with_default),
        "simon128-256" => cut_rounds(simon::simon128_256(), n, false).and_then(with_default),
        "chacha8" | "chacha12" | "chacha20" => {
            let full = match base {
                "chacha8" => chacha::chacha8(),
                "chacha12" => chacha::chacha12(),
                _ => chacha::chacha20(),
            };
            cut_rounds(full, n, false).and_then(with_default)
        }
        "skinny64-128" if n <= 36 => with_default(skinny::reduced_64_128(n)),
        "skinny128-128" if n <= 40 => with_default(skinny::reduced_128_128(n)),
        "gift64" if n <= 28 => with_default(gift::reduced_64(n)),
        "gift128" if n <= 40 => with_default(gift::reduced_128(n)),
        "serpent128" | "serpent128-repo" if n < 32 => with_default(serpent::reduced(n, true)),
        "serpent128" | "serpent128-repo" if n == 32 => with_default(serpent::serpent128()),
        "sm4" if n <= 32 => with_default(sm4::reduced(n)),
        "keccakf1600" if n <= 24 => with_default(keccak::reduced(n)),
        "sha3-256" if n <= 24 => with_default(keccak::sha3_256_block_reduced(n)),
        "ascon-p" if n <= 12 => with_default(ascon::p(n)),
        "simon32-64" => cut_rounds(simon::simon32_64(), n, false).and_then(with_default),
        "simon48-72" => cut_rounds(simon::simon48_72(), n, false).and_then(with_default),
        "speck32-64" => cut_rounds(speck::speck32_64(), n, false).and_then(with_default),
        "speck48-72" => cut_rounds(speck::speck48_72(), n, false).and_then(with_default),
        "present128" if n <= 31 => with_default(present128::reduced(n)),
        "aes192" if n <= 12 => Some((aes_ext::reduced_192(n, true), default_key_bytes(24))),
        "aes256" if n <= 14 => Some((aes_ext::reduced_256(n, true), default_key_bytes(32))),
        "camellia128" if n <= 18 => with_default(camellia::reduced(n)),
        "skinny64-64" if n <= 32 => with_default(skinny::reduced_64_64(n)),
        "des" if n <= 16 => with_default(des::reduced(n)),
        "blake2s" if n <= 10 => with_default(blake2s::rounds(n)),
        "feal8" if n <= 8 => cut_rounds(feal8::feal8(), n, false).and_then(with_default),
        "square" if n <= 8 => cut_rounds(square::square(), n, false).and_then(with_default),
        "skipjack" if n <= 32 => cut_rounds(skipjack::skipjack(), n, false).and_then(with_default),
        "misty1" if n <= 9 => cut_rounds(misty1::misty1(), n, false).and_then(with_default),
        "kasumi" if n <= 8 => cut_rounds(kasumi::kasumi(), n, false).and_then(with_default),
        "aria128" if n <= 12 => cut_rounds(aria::aria128(), n, false).and_then(with_default),
        "kuznyechik" if n <= 10 => {
            cut_rounds(kuznyechik::kuznyechik(), n, false).and_then(with_default)
        }
        "magma" if n <= 33 => cut_rounds(magma::magma(), n, false).and_then(with_default),
        "hight" if n <= 33 => cut_rounds(hight::hight(), n, false).and_then(with_default),
        "seed" if n <= 17 => cut_rounds(seed::seed(), n, false).and_then(with_default),
        "chacha-w8" | "chacha-w16" | "chacha-w32" if n >= 1 => {
            let w: usize = base["chacha-w".len()..].parse().ok()?;
            with_default(chacha::reduced_width(w, n))
        }
        _ => None,
    }
}

/// A registered primitive bound to its key, with derived metadata.
pub struct RegisteredCipher {
    name: String,
    keyed: KeyedPrimitive,
}

impl RegisteredCipher {
    /// Look a primitive up by name; `None` if the name is not recognised.
    pub fn from_name(name: &str) -> Option<Self> {
        let (p, key) = primitive_by_name(name)?;
        Some(RegisteredCipher {
            name: name.to_string(),
            keyed: KeyedPrimitive::new(p, key),
        })
    }

    /// The registered name.
    pub fn name(&self) -> &str {
        &self.name
    }

    /// The IR description.
    pub fn primitive(&self) -> &Primitive {
        self.keyed.primitive()
    }

    /// The keyed oracle.
    pub fn keyed(&self) -> &KeyedPrimitive {
        &self.keyed
    }

    /// Structural metadata derived from the IR.
    pub fn entry(&self) -> CipherEntry {
        CipherEntry::from_primitive(&self.name, self.keyed.primitive())
    }

    /// Encrypt one block.
    pub fn encrypt(&self, block: &[u8]) -> Vec<u8> {
        self.keyed.eval(block)
    }

    /// Decrypt one block. Panics if [`RegisteredCipher::can_decrypt`] is
    /// false.
    pub fn decrypt(&self, block: &[u8]) -> Vec<u8> {
        BlockCipher::decrypt(&self.keyed, block)
    }

    /// Whether a decryption oracle exists for this primitive.
    pub fn can_decrypt(&self) -> bool {
        self.keyed.is_invertible()
    }

    /// The first S-box of the description, if it has one.
    pub fn sbox(&self) -> Option<Sbox> {
        first_sbox(self.keyed.primitive())
    }
}

/// The S-box used by the first S-box layer of `p`'s rounds, if any.
pub fn first_sbox(p: &Primitive) -> Option<Sbox> {
    p.rounds
        .iter()
        .flat_map(|r| &r.layers)
        .find_map(|l| match l {
            Layer::SboxParallel {
                sbox: SboxId(i), ..
            } => Some(p.sboxes[*i].clone()),
            _ => None,
        })
}

/// Lets every generic consumer (`boomerang_distinguisher`,
/// `rectangle_attack`, ...) run on a registered primitive. `decrypt` panics
/// for primitives without a decryption oracle.
impl BlockCipher for RegisteredCipher {
    fn block_bytes(&self) -> usize {
        self.keyed.primitive().block_bytes()
    }
    fn encrypt(&self, block: &[u8]) -> Vec<u8> {
        self.keyed.eval(block)
    }
    fn decrypt(&self, block: &[u8]) -> Vec<u8> {
        BlockCipher::decrypt(&self.keyed, block)
    }
}

/// Construct the AES S-box as an `Sbox` (the standard FIPS-197 table).
pub fn aes_sbox() -> Sbox {
    #[rustfmt::skip]
    let t: Vec<u32> = vec![
        0x63,0x7c,0x77,0x7b,0xf2,0x6b,0x6f,0xc5,0x30,0x01,0x67,0x2b,0xfe,0xd7,0xab,0x76,
        0xca,0x82,0xc9,0x7d,0xfa,0x59,0x47,0xf0,0xad,0xd4,0xa2,0xaf,0x9c,0xa4,0x72,0xc0,
        0xb7,0xfd,0x93,0x26,0x36,0x3f,0xf7,0xcc,0x34,0xa5,0xe5,0xf1,0x71,0xd8,0x31,0x15,
        0x04,0xc7,0x23,0xc3,0x18,0x96,0x05,0x9a,0x07,0x12,0x80,0xe2,0xeb,0x27,0xb2,0x75,
        0x09,0x83,0x2c,0x1a,0x1b,0x6e,0x5a,0xa0,0x52,0x3b,0xd6,0xb3,0x29,0xe3,0x2f,0x84,
        0x53,0xd1,0x00,0xed,0x20,0xfc,0xb1,0x5b,0x6a,0xcb,0xbe,0x39,0x4a,0x4c,0x58,0xcf,
        0xd0,0xef,0xaa,0xfb,0x43,0x4d,0x33,0x85,0x45,0xf9,0x02,0x7f,0x50,0x3c,0x9f,0xa8,
        0x51,0xa3,0x40,0x8f,0x92,0x9d,0x38,0xf5,0xbc,0xb6,0xda,0x21,0x10,0xff,0xf3,0xd2,
        0xcd,0x0c,0x13,0xec,0x5f,0x97,0x44,0x17,0xc4,0xa7,0x7e,0x3d,0x64,0x5d,0x19,0x73,
        0x60,0x81,0x4f,0xdc,0x22,0x2a,0x90,0x88,0x46,0xee,0xb8,0x14,0xde,0x5e,0x0b,0xdb,
        0xe0,0x32,0x3a,0x0a,0x49,0x06,0x24,0x5c,0xc2,0xd3,0xac,0x62,0x91,0x95,0xe4,0x79,
        0xe7,0xc8,0x37,0x6d,0x8d,0xd5,0x4e,0xa9,0x6c,0x56,0xf4,0xea,0x65,0x7a,0xae,0x08,
        0xba,0x78,0x25,0x2e,0x1c,0xa6,0xb4,0xc6,0xe8,0xdd,0x74,0x1f,0x4b,0xbd,0x8b,0x8a,
        0x70,0x3e,0xb5,0x66,0x48,0x03,0xf6,0x0e,0x61,0x35,0x57,0xb9,0x86,0xc1,0x1d,0x9e,
        0xe1,0xf8,0x98,0x11,0x69,0xd9,0x8e,0x94,0x9b,0x1e,0x87,0xe9,0xce,0x55,0x28,0xdf,
        0x8c,0xa1,0x89,0x0d,0xbf,0xe6,0x42,0x68,0x41,0x99,0x2d,0x0f,0xb0,0x54,0xbb,0x16,
    ];
    Sbox::new(8, 8, t).unwrap()
}

/// Example names, one or more per family, for CLI discovery. Any name
/// accepted by [`primitive_by_name`] (the grammar in the module docs) also
/// works; this list is not exhaustive.
pub fn list_ciphers() -> Vec<&'static str> {
    vec![
        "toyspn-1r",
        "toyspn-2r",
        "toyspn-3r",
        "toyspn-4r",
        "toyspn-present-2r",
        "aes-1r",
        "aes-2r",
        "aes-3r",
        "aes-4r",
        "aes-small-4r",
        "present80-4r",
        "speck64-128-6r",
        "simon64-128-8r",
        "chacha-w16-4r",
        "chacha8",
        "sha256-8steps",
    ]
}

// ── Tests ────────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::aes::reduced::ReducedAes128;
    use crate::cryptanalysis::boomerang::ToySpn;
    use crate::cryptanalysis::sym_ir::eval;
    use crate::symmetric::{present, simon as simon_ref, speck as speck_ref};

    /// Every name in the grammar resolves, validates and evaluates.
    #[test]
    fn registry_resolves_every_family() {
        let mut names: Vec<String> = Vec::new();
        for n in 1..=10 {
            names.push(format!("aes-{n}r"));
        }
        for n in 1..=15 {
            names.push(format!("aes-small-{n}r"));
        }
        for n in [1, 5, 31] {
            names.push(format!("present80-{n}r"));
        }
        for b in [
            "speck64-128",
            "speck128-128",
            "speck128-256",
            "simon64-128",
            "simon128-128",
            "simon128-256",
        ] {
            names.push(b.to_string());
            names.push(format!("{b}-3r"));
        }
        for b in ["chacha8", "chacha12", "chacha20"] {
            names.push(b.to_string());
            names.push(format!("{b}-4r"));
        }
        for w in [8, 16, 32] {
            names.push(format!("chacha-w{w}-6r"));
        }
        for n in [1, 16, 64] {
            names.push(format!("sha256-{n}steps"));
        }
        names.extend(
            [
                "aes128",
                "present80",
                "sha256",
                "toyspn-5r",
                "toyspn-present-1r",
                "feal8",
                "feal8-3r",
                "square",
                "square-3r",
                "skipjack",
                "skipjack-4r",
                "misty1",
                "misty1-3r",
                "kasumi",
                "kasumi-3r",
                "aria128",
                "aria128-4r",
                "kuznyechik",
                "kuznyechik-3r",
                "magma",
                "magma-8r",
                "hight",
                "hight-8r",
                "seed",
                "seed-4r",
            ]
            .map(String::from),
        );
        names.extend(list_ciphers().into_iter().map(String::from));
        for name in names {
            let (p, key) = primitive_by_name(&name).unwrap_or_else(|| panic!("{name} unresolved"));
            p.validate().unwrap_or_else(|e| panic!("{name}: {e}"));
            let block = vec![0x42u8; p.block_bytes()];
            let out = eval(&p, &key, &block);
            assert_eq!(out.len(), p.block_bytes(), "{name}");
            let e = CipherEntry::from_primitive(&name, &p);
            assert_eq!(e.block_bits, p.block_bits);
        }
    }

    #[test]
    fn unknown_or_out_of_range_names_return_none() {
        for n in [
            "not-a-cipher",
            "aes-0r",
            "aes-11r",
            "aes-small-16r",
            "present80-32r",
            "toyspn-0r",
            "speck64-128-28r",
            "sha256-65steps",
            "chacha-w64-4r",
            "aes-r",
            "aes-2x",
        ] {
            assert!(RegisteredCipher::from_name(n).is_none(), "{n}");
        }
    }

    /// `eval` through the registry equals the independent implementation.
    #[test]
    fn registry_eval_matches_symmetric_implementations() {
        // Old-registry behaviour: ReducedAes128 with a zero key, MixColumns kept.
        for n in 1..=4 {
            let c = RegisteredCipher::from_name(&format!("aes-{n}r")).unwrap();
            let reference = ReducedAes128::new(&[0u8; 16], n, true);
            let pt: Vec<u8> = (0..16).map(|i| (i * 17) as u8).collect();
            assert_eq!(
                c.encrypt(&pt),
                BlockCipher::encrypt(&reference, &pt),
                "aes-{n}r"
            );
        }
        // ToySpn: same instance as the historical registry.
        for n in 1..=4 {
            let c = RegisteredCipher::from_name(&format!("toyspn-{n}r")).unwrap();
            let reference = ToySpn::new(serpent_s0(), n, 0xC0FFEE);
            for x in [0x0000u16, 0x1234, 0xBEEF, 0xFFFF] {
                let b = x.to_le_bytes();
                assert_eq!(c.encrypt(&b), BlockCipher::encrypt(&reference, &b));
            }
        }
        // Full-round PRESENT-80, Speck64/128, Simon64/128 against symmetric/.
        let key80 = default_key(&present80::present80());
        let mut b = [0x01u8, 0x23, 0x45, 0x67, 0x89, 0xAB, 0xCD, 0xEF];
        let c = RegisteredCipher::from_name("present80").unwrap();
        let got = c.encrypt(&b);
        present::Present80::new(key80.as_slice().try_into().unwrap()).encrypt_block(&mut b);
        assert_eq!(got, b.to_vec());
        // The registry's default key goes through the same path for the
        // ARX ciphers.
        let k = default_key(&speck::speck64_128());
        let mut b8 = [9u8, 8, 7, 6, 5, 4, 3, 2];
        let got = RegisteredCipher::from_name("speck64-128")
            .unwrap()
            .encrypt(&b8);
        speck_ref::Speck64_128::new(k.as_slice().try_into().unwrap()).encrypt_block(&mut b8);
        assert_eq!(got, b8.to_vec());
        let k = default_key(&simon::simon64_128());
        let mut b8 = [9u8, 8, 7, 6, 5, 4, 3, 2];
        let got = RegisteredCipher::from_name("simon64-128")
            .unwrap()
            .encrypt(&b8);
        simon_ref::Simon64_128::new(k.as_slice().try_into().unwrap()).encrypt_block(&mut b8);
        assert_eq!(got, b8.to_vec());
    }

    /// Decrypt inverts encrypt wherever a decryption oracle exists.
    #[test]
    fn registered_ciphers_round_trip_when_invertible() {
        for name in list_ciphers() {
            let c = RegisteredCipher::from_name(name).unwrap();
            let p: Vec<u8> = (0..c.entry().block_bytes).map(|i| i as u8).collect();
            let e = c.encrypt(&p);
            assert_eq!(e.len(), p.len());
            if c.can_decrypt() {
                assert_eq!(c.decrypt(&e), p, "round-trip failed for {name}");
            }
        }
        for n in [
            "toyspn-2r",
            "aes-2r",
            "present80-4r",
            "speck64-128-6r",
            "simon64-128-8r",
        ] {
            assert!(RegisteredCipher::from_name(n).unwrap().can_decrypt(), "{n}");
        }
        for n in ["chacha8", "sha256-8steps"] {
            assert!(
                !RegisteredCipher::from_name(n).unwrap().can_decrypt(),
                "{n}"
            );
        }
    }

    /// The metadata is read off the IR.
    #[test]
    fn entry_metadata_comes_from_the_ir() {
        let e = RegisteredCipher::from_name("toyspn-2r").unwrap().entry();
        assert_eq!((e.block_bits, e.key_bits, e.sbox_width), (16, 64, Some(4)));
        assert_eq!(e.kind, Kind::Spn);
        assert!(!e.has_arx && e.sbox.is_some());
        let e = RegisteredCipher::from_name("aes-2r").unwrap().entry();
        assert_eq!((e.block_bits, e.sbox_width), (128, Some(8)));
        let e = RegisteredCipher::from_name("speck64-128-6r")
            .unwrap()
            .entry();
        assert!(e.has_arx && e.sbox.is_none() && e.rounds == 6);
    }

    /// The AES S-box helper returns the canonical FIPS-197 table.
    #[test]
    fn aes_sbox_helper_matches_fips197() {
        let s = aes_sbox();
        assert_eq!(s.lookup(0), 0x63);
        assert_eq!(s.lookup(0x53), 0xed);
        assert!(s.is_bijective());
        assert_eq!(
            RegisteredCipher::from_name("aes-2r")
                .unwrap()
                .sbox()
                .unwrap()
                .lookup(0x53),
            0xed
        );
    }

    /// Instances of the WP6 families used by the registry and panel tests.
    const WP6_INSTANCES: [&str; 31] = [
        "skinny64-128-2r",
        "skinny64-64-2r",
        "skinny128-128-2r",
        "gift64-3r",
        "gift128-2r",
        "serpent128-2r",
        "sm4-3r",
        "keccakf1600-1r",
        "sha3-256-1r",
        "ascon-p-2r",
        "simon32-64-8r",
        "simon48-72-6r",
        "speck32-64-5r",
        "speck48-72-5r",
        "present128-3r",
        "aes192-2r",
        "aes256-2r",
        "sha1-12steps",
        "blake2s-2r",
        "des-3r",
        "camellia128-3r",
        "feal8-4r",
        "square-4r",
        "skipjack-4r",
        "misty1-3r",
        "kasumi-3r",
        "aria128-4r",
        "kuznyechik-3r",
        "magma-8r",
        "hight-8r",
        "seed-4r",
    ];

    /// Every WP6 name resolves, validates, evaluates, and the full-round
    /// names equal the existing implementations.
    #[test]
    fn registry_resolves_wp6_families() {
        let mut names: Vec<String> = WP6_INSTANCES.iter().map(|s| s.to_string()).collect();
        for b in [
            "skinny64-128",
            "skinny128-128",
            "skinny64-64",
            "camellia128",
            "gift64",
            "gift128",
            "serpent128",
            "serpent128-repo",
            "sm4",
            "keccakf1600",
            "sha3-256",
            "ascon-p",
            "simon32-64",
            "simon48-72",
            "speck32-64",
            "speck48-72",
            "present128",
            "aes192",
            "aes256",
            "des",
            "blake2s",
        ] {
            names.push(b.to_string());
            names.push(format!("{b}-1r"));
        }
        names.push("sha1".into());
        for edge in [
            "gift64-28r",
            "ascon-p-12r",
            "serpent128-32r",
            "sm4-32r",
            "des-16r",
        ] {
            names.push(edge.into());
        }
        names.push("sha1-1steps".into());
        names.push("sha1-80steps".into());
        for name in names {
            let (p, key) = primitive_by_name(&name).unwrap_or_else(|| panic!("{name} unresolved"));
            p.validate().unwrap_or_else(|e| panic!("{name}: {e}"));
            let out = eval(&p, &key, &vec![0x42u8; p.block_bytes()]);
            assert_eq!(out.len(), p.block_bytes(), "{name}");
        }
        // Full-round registry names against the existing implementations.
        let run = |name: &str| {
            let c = RegisteredCipher::from_name(name).unwrap();
            let pt: Vec<u8> = (0..c.entry().block_bytes)
                .map(|i| (i * 7 + 1) as u8)
                .collect();
            (c.encrypt(&pt), pt, c.keyed().key().to_vec())
        };
        let (ct, pt, k) = run("gift64");
        let mut b: [u8; 8] = pt.clone().try_into().unwrap();
        crate::symmetric::gift::Gift64::new(k.as_slice().try_into().unwrap()).encrypt_block(&mut b);
        assert_eq!(ct, b.to_vec());
        let (ct, pt, k) = run("sm4");
        let want = crate::symmetric::sm4::encrypt_block(
            &k.as_slice().try_into().unwrap(),
            &pt.as_slice().try_into().unwrap(),
        );
        assert_eq!(ct, want.to_vec());
        let (ct, pt, k) = run("aes256");
        let want = crate::symmetric::aes::encrypt_block(
            pt.as_slice().try_into().unwrap(),
            &crate::symmetric::aes::AesKey::Aes256(k.try_into().unwrap()),
        );
        assert_eq!(ct, want.to_vec());
    }

    /// `serpent128` is the standard cipher: NESSIE set 1 vector 0 through the
    /// registry, equality with `symmetric::serpent`, and the deprecated
    /// `serpent128-repo` alias resolving to the same primitive.
    #[test]
    fn serpent128_is_standard_and_repo_is_alias() {
        let (p, _) = primitive_by_name("serpent128").unwrap();
        let mut k = [0u8; 16];
        k[0] = 0x80;
        assert_eq!(
            hex::encode_upper(eval(&p, &k, &[0u8; 16])),
            "264E5481EFF42A4606ABDA06C0BFDA3D"
        );
        let key = crate::symmetric::serpent::SerpentKey::new(&k).unwrap();
        assert_eq!(
            eval(&p, &k, &[0u8; 16]),
            crate::symmetric::serpent::serpent_encrypt(&key, &[0u8; 16]).to_vec()
        );
        for suffix in ["", "-5r", "-31r", "-32r"] {
            let a = primitive_by_name(&format!("serpent128{suffix}")).unwrap();
            let b = primitive_by_name(&format!("serpent128-repo{suffix}")).unwrap();
            assert_eq!(a.0.name, b.0.name);
            assert_eq!(a.1, b.1);
            assert_eq!(eval(&a.0, &k, &[7u8; 16]), eval(&b.0, &k, &[7u8; 16]));
        }
        assert!(primitive_by_name("serpent128-33r").is_none());
    }

    /// Reduced-round arms of the ten new ciphers (FEAL-8, SQUARE,
    /// Skipjack, MISTY1, KASUMI, ARIA-128, Kuznyechik, Magma, HIGHT,
    /// SEED): `eval(reduced-nr)` equals the first `n` rounds of the
    /// full description, on fixed and random blocks.
    #[test]
    fn wp6_new_ciphers_reduced_fidelity() {
        use crate::cryptanalysis::sym_ir::primitives::testutil::{rand_vec, rng};
        use crate::cryptanalysis::sym_ir::{eval, eval_rounds};
        let cases: [(&str, &str, usize); 10] = [
            ("feal8", "feal8-4r", 4),
            ("square", "square-4r", 4),
            ("skipjack", "skipjack-4r", 4),
            ("misty1", "misty1-3r", 3),
            ("kasumi", "kasumi-3r", 3),
            ("aria128", "aria128-4r", 4),
            ("kuznyechik", "kuznyechik-3r", 3),
            ("magma", "magma-8r", 8),
            ("hight", "hight-8r", 8),
            ("seed", "seed-4r", 4),
        ];
        for (full_name, reduced_name, n) in cases {
            let (full, key) = primitive_by_name(full_name).expect(full_name);
            let (reduced, rkey) = primitive_by_name(reduced_name).expect(reduced_name);
            assert_eq!(key, rkey, "{reduced_name}: same default key");
            assert_eq!(reduced.num_rounds(), n, "{reduced_name}: round count");
            let mut blocks: Vec<Vec<u8>> = vec![
                vec![0u8; full.block_bytes()],
                vec![0xA5; full.block_bytes()],
            ];
            let mut r = rng(0x9C0DE);
            for _ in 0..8 {
                blocks.push(rand_vec(&mut r, full.block_bytes()));
            }
            for block in &blocks {
                let got = eval(&reduced, &rkey, block);
                let want = eval_rounds(&full, &key, block, n);
                assert_eq!(got, want, "{reduced_name} on {block:02x?}");
            }
        }
    }

    #[test]
    fn wp6_out_of_range_names_return_none() {
        for n in [
            "skinny64-128-37r",
            "skinny128-128-41r",
            "gift64-29r",
            "gift128-41r",
            "serpent128-33r",
            "sm4-33r",
            "keccakf1600-25r",
            "sha3-256-25r",
            "ascon-p-13r",
            "simon32-64-33r",
            "speck32-64-23r",
            "present128-32r",
            "aes192-13r",
            "aes256-15r",
            "sha1-81steps",
            "blake2s-11r",
            "des-17r",
            "camellia128-19r",
            "skinny64-64-33r",
            "sha1-0steps",
        ] {
            assert!(RegisteredCipher::from_name(n).is_none(), "{n}");
        }
    }

    /// `ca-suite auto` (the default panel) runs on a reduced instance of each
    /// WP6 family within 60 s and no technique cell reports an `error`
    /// status.
    #[test]
    fn wp6_panel_runs_without_error_rows() {
        use crate::cryptanalysis::auto_attack::{auto_attack_with, AutoAttackOptions};
        let opts = AutoAttackOptions {
            boomerang_pairs: 256,
            rectangle_pool: 64,
            trail_threshold: 2f64.powi(-8),
            trail_top_k: 3,
        };
        // `WP6_PANEL_NAMES=a,b,c` overrides the instance list (exploration).
        let override_names = std::env::var("WP6_PANEL_NAMES").ok();
        let names: Vec<String> = match &override_names {
            Some(v) => v.split(',').map(String::from).collect(),
            None => WP6_INSTANCES.iter().map(|s| s.to_string()).collect(),
        };
        for name in names.iter().map(String::as_str) {
            eprintln!("panel {name}: start");
            let report = auto_attack_with(name, opts.clone())
                .unwrap_or_else(|e| panic!("panel failed for {name}: {e}"));
            eprintln!("panel {name}: {} ms", report.elapsed_ms);
            assert!(
                report.elapsed_ms < 60_000,
                "{name}: {} ms",
                report.elapsed_ms
            );
            assert!(report.sections_run >= 1, "{name}");
            for row in &report.rows {
                let status = row["result"]["outcome"]["status"].as_str();
                assert_ne!(status, Some("error"), "{name}: error row {row}");
            }
        }
    }

    /// The registry-coverage guard: every cipher module in
    /// `suite/src/symmetric/` must have at least one registered arm.
    ///
    /// The module→arm mapping is hand-curated (the cross-branch audit's
    /// table); the test checks both directions: every mapped module file
    /// exists, and every cipher module file is mapped (a new module fails
    /// here until it gains a mapping entry — the documented checklist).
    /// Each expected arm must actually resolve through `primitive_by_name`,
    /// so the guard catches arm removals and renames, not just
    /// source-level presence.
    ///
    /// Modules whose arms arrive with unmerged lineage PRs are listed in
    /// `PENDING` (with the PR number) and skipped with a note; when a
    /// lineage lands, its entry goes stale (the arm resolves) and the test
    /// prints a cleanup reminder. The five non-cipher modules (modes/MACs/
    /// utilities) are outside the registry's block-cipher scope and are
    /// listed explicitly.
    #[test]
    fn every_symmetric_cipher_module_has_a_registry_arm() {
        /// Cipher module → registered arm names (any one resolves).
        const MODULE_ARMS: &[(&str, &[&str])] = &[
            ("aegis", &["aegis128l", "aegis256"]),
            ("aes", &["aes128", "aes192", "aes256"]),
            ("aria", &["aria128"]),
            ("ascon", &["ascon-p"]),
            ("blowfish", &["blowfish"]),
            ("camellia", &["camellia128"]),
            ("cast5", &["cast5"]),
            ("chacha20", &["chacha20", "chacha12", "chacha8"]),
            ("des", &["des"]),
            ("des3", &["des3"]),
            ("feal", &["feal8", "feal-8"]),
            ("gift", &["gift128", "gift64"]),
            ("gost_magma", &["magma"]),
            ("grain", &["grain"]),
            ("hight", &["hight"]),
            ("idea", &["idea"]),
            ("kasumi", &["kasumi"]),
            ("kuznyechik", &["kuznyechik"]),
            ("lucifer", &["lucifer"]),
            ("mars", &["mars"]),
            ("misty1", &["misty1"]),
            ("present", &["present128", "present80"]),
            ("rc4", &["rc4"]),
            ("rc5", &["rc5"]),
            ("rc6", &["rc6"]),
            ("safer", &["safer64"]),
            ("salsa20", &["salsa20"]),
            ("seed", &["seed"]),
            ("serpent", &["serpent128", "serpent128-repo"]),
            ("simon", &["simon128-128", "simon64-128"]),
            ("skinny", &["skinny128-128", "skinny64-128"]),
            ("skipjack", &["skipjack"]),
            ("sm4", &["sm4"]),
            ("speck", &["speck128-128", "speck64-128"]),
            ("square", &["square"]),
            ("tea", &["tea"]),
            (
                "threefish",
                &["threefish1024", "threefish256", "threefish512"],
            ),
            ("trivium", &["trivium"]),
            ("twofish", &["twofish128"]),
            ("xtea", &["xtea"]),
        ];
        /// Modules whose arms arrive with unmerged lineage PRs — skipped
        /// with a note; remove the entry when the PR lands (the test prints
        /// a reminder once the arm resolves).
        const PENDING: &[(&str, &str)] = &[
            ("aegis", "#2527/#2528"),
            ("blowfish", "#2531"),
            ("cast5", "#2503"),
            ("des3", "#2508"),
            ("grain", "#2523"),
            ("idea", "#2516"),
            ("lucifer", "#2509"),
            ("mars", "#2524"),
            ("rc4", "#2530"),
            ("rc5", "#2502"),
            ("rc6", "#2521"),
            ("safer", "#2506"),
            ("salsa20", "#2510"),
            ("tea", "#2505"),
            ("threefish", "#2511/#2513/#2514"),
            ("trivium", "#2522"),
            ("twofish", "#2507"),
            ("xtea", "#2504"),
        ];
        /// Non-cipher modules: modes/MACs/utilities, outside the registry's
        /// block-cipher scope.
        const NON_CIPHER: &[&str] = &["aes_cbc", "cmac", "pmac", "visualize", "mod"];

        // 1. Every mapped module's arms resolve — except pending lineages.
        for (module, arms) in MODULE_ARMS {
            let resolved = arms.iter().any(|a| primitive_by_name(a).is_some());
            if let Some((_, pr)) = PENDING.iter().find(|(m, _)| m == module) {
                if resolved {
                    eprintln!(
                        "note: {module} is PENDING ({pr}) but its arms resolve — remove the PENDING entry"
                    );
                }
                continue;
            }
            assert!(
                resolved,
                "module {module}: no arm resolves (expected one of {arms:?})"
            );
        }

        // 2. Every PENDING entry is still a mapped module.
        for (module, _) in PENDING {
            assert!(
                MODULE_ARMS.iter().any(|(m, _)| m == module),
                "PENDING entry {module} is not in the mapping"
            );
        }

        // 3. The module files on disk match the mapping in both directions.
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("src/symmetric");
        let mut files: Vec<String> = std::fs::read_dir(&dir)
            .unwrap_or_else(|e| panic!("read {}: {e}", dir.display()))
            .filter_map(|e| e.ok())
            .map(|e| e.path())
            .filter(|p| p.extension().map(|x| x == "rs").unwrap_or(false))
            .filter_map(|p| p.file_stem().map(|s| s.to_string_lossy().into_owned()))
            .collect();
        files.sort();
        for f in &files {
            let mapped = MODULE_ARMS.iter().any(|(m, _)| m == f);
            assert!(
                mapped || NON_CIPHER.contains(&f.as_str()),
                "module {f} is neither mapped nor listed as non-cipher — add it to the \
                 registry-coverage guard (and a registry arm if it's a cipher)"
            );
        }
        for (module, _) in MODULE_ARMS {
            assert!(
                files.contains(&module.to_string()),
                "mapped module {module} has no file in symmetric/"
            );
        }
    }
}
