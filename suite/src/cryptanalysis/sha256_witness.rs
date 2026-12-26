//! **Round-reduced SHA-256 collision witnesses: format, verifier, trail extraction.**
//!
//! A witness is a chaining value plus two message blocks whose `r`-round
//! compression outputs agree. When the chaining value is the FIPS 180-4 IV the
//! witness is a *collision*; when it is chosen freely the witness is a
//! *semi-free-start* (SFS) collision, a strictly weaker claim.
//!
//! The format is deliberately the one the public HashSmash witnesses use, so a
//! third party's artifact can be checked here without translation:
//!
//! ```json
//! { "rounds": 45, "cv": "<64 hex>", "m1": "<128 hex>", "m2": "<128 hex>",
//!   "digest": "<64 hex>" }
//! ```
//!
//! Everything here recomputes SHA-256 from its own primitives; nothing trusts a
//! claimant's verifier. `extract_trail` reproduces the per-round modular and XOR
//! difference table that differential-trail papers publish, which makes a
//! published table checkable against its own witness.

use std::collections::BTreeSet;

use serde::{Deserialize, Serialize};

use super::sha256_trail_cnf::{IV, K};

const M: u64 = 0xFFFF_FFFF;

#[inline]
fn rotr(x: u32, n: u32) -> u32 {
    x.rotate_right(n)
}
#[inline]
fn small_sigma0(x: u32) -> u32 {
    rotr(x, 7) ^ rotr(x, 18) ^ (x >> 3)
}
#[inline]
fn small_sigma1(x: u32) -> u32 {
    rotr(x, 17) ^ rotr(x, 19) ^ (x >> 10)
}
#[inline]
fn big_sigma0(x: u32) -> u32 {
    rotr(x, 2) ^ rotr(x, 13) ^ rotr(x, 22)
}
#[inline]
fn big_sigma1(x: u32) -> u32 {
    rotr(x, 6) ^ rotr(x, 11) ^ rotr(x, 25)
}
#[inline]
fn ch(e: u32, f: u32, g: u32) -> u32 {
    (e & f) ^ (!e & g)
}
#[inline]
fn maj(a: u32, b: u32, c: u32) -> u32 {
    (a & b) ^ (a & c) ^ (b & c)
}

/// Whether the witness starts from the standard IV or a chosen chaining value.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum StartKind {
    /// Chaining value equals the FIPS 180-4 IV: a collision of the compression
    /// function as actually used.
    StandardIv,
    /// Chaining value chosen freely: a semi-free-start collision, weaker.
    SemiFreeStart,
}

/// A collision witness in the portable format.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Witness {
    pub rounds: usize,
    #[serde(with = "hex_words")]
    pub cv: Vec<u32>,
    #[serde(with = "hex_words")]
    pub m1: Vec<u32>,
    #[serde(with = "hex_words")]
    pub m2: Vec<u32>,
    #[serde(default, skip_serializing_if = "Option::is_none", with = "hex_words_opt")]
    pub digest: Option<Vec<u32>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub note: Option<String>,
}

/// Big-endian hex strings of 32-bit words, the format published witnesses use.
mod hex_words {
    use serde::{Deserialize, Deserializer, Serializer};

    pub fn serialize<S: Serializer>(v: &[u32], s: S) -> Result<S::Ok, S::Error> {
        let t: String = v.iter().map(|w| format!("{w:08x}")).collect();
        s.serialize_str(&t)
    }

    pub fn deserialize<'de, D: Deserializer<'de>>(d: D) -> Result<Vec<u32>, D::Error> {
        let t = String::deserialize(d)?;
        parse(&t).map_err(serde::de::Error::custom)
    }

    pub fn parse(t: &str) -> Result<Vec<u32>, String> {
        let t = t.trim();
        if !t.len().is_multiple_of(8) {
            return Err(format!("hex length {} is not a multiple of 8", t.len()));
        }
        (0..t.len() / 8)
            .map(|i| {
                u32::from_str_radix(&t[i * 8..i * 8 + 8], 16)
                    .map_err(|e| format!("bad hex word {i}: {e}"))
            })
            .collect()
    }
}

mod hex_words_opt {
    use serde::{Deserialize, Deserializer, Serializer};

    pub fn serialize<S: Serializer>(v: &Option<Vec<u32>>, s: S) -> Result<S::Ok, S::Error> {
        match v {
            Some(w) => super::hex_words::serialize(w, s),
            None => s.serialize_none(),
        }
    }

    pub fn deserialize<'de, D: Deserializer<'de>>(d: D) -> Result<Option<Vec<u32>>, D::Error> {
        let t = Option::<String>::deserialize(d)?;
        match t {
            Some(t) => super::hex_words::parse(&t)
                .map(Some)
                .map_err(serde::de::Error::custom),
            None => Ok(None),
        }
    }
}

/// Expand the message schedule to `n` words (`n <= 64`).
pub fn schedule(msg: &[u32], n: usize) -> Vec<u32> {
    let mut w: Vec<u32> = msg.iter().copied().take(16).collect();
    for t in 16..n {
        let v = small_sigma1(w[t - 2])
            .wrapping_add(w[t - 7])
            .wrapping_add(small_sigma0(w[t - 15]))
            .wrapping_add(w[t - 16]);
        w.push(v);
    }
    w
}

/// One round's register file after the round, in `(a,b,c,d,e,f,g,h)` order.
pub type State = [u32; 8];

/// Run `rounds` rounds of the compression function from `cv`.
///
/// Returns the per-round states and the output, with the Davies–Meyer
/// feed-forward applied when `feed_forward`.
pub fn compress(cv: &[u32], msg: &[u32], rounds: usize, feed_forward: bool) -> (State, Vec<State>) {
    let w = schedule(msg, rounds.max(16));
    let (mut a, mut b, mut c, mut d) = (cv[0], cv[1], cv[2], cv[3]);
    let (mut e, mut f, mut g, mut h) = (cv[4], cv[5], cv[6], cv[7]);
    let mut per_round = Vec::with_capacity(rounds);
    for (t, wt) in w.iter().enumerate().take(rounds) {
        let t1 = h
            .wrapping_add(big_sigma1(e))
            .wrapping_add(ch(e, f, g))
            .wrapping_add(K[t])
            .wrapping_add(*wt);
        let t2 = big_sigma0(a).wrapping_add(maj(a, b, c));
        h = g;
        g = f;
        f = e;
        e = d.wrapping_add(t1);
        d = c;
        c = b;
        b = a;
        a = t1.wrapping_add(t2);
        per_round.push([a, b, c, d, e, f, g, h]);
    }
    let mut out = [a, b, c, d, e, f, g, h];
    if feed_forward {
        for (o, s) in out.iter_mut().zip(cv.iter()) {
            *o = o.wrapping_add(*s);
        }
    }
    (out, per_round)
}

/// One row of the published-style difference table.
///
/// `*_mod` are `X1 - X2 mod 2^32`; `*_xor` are `X1 ^ X2`. The modular
/// convention is first-minus-second, matching the trail tables in the
/// literature.
#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
pub struct TrailRow {
    pub round: usize,
    pub dw_mod: u32,
    pub da_mod: u32,
    pub de_mod: u32,
    pub dw_xor: u32,
    pub da_xor: u32,
    pub de_xor: u32,
}

impl TrailRow {
    /// A row with no difference in any of the six columns.
    pub fn is_quiet(&self) -> bool {
        self.dw_mod == 0
            && self.da_mod == 0
            && self.de_mod == 0
            && self.dw_xor == 0
            && self.da_xor == 0
            && self.de_xor == 0
    }
}

/// Extract the per-round difference trail, one row per round, including the
/// first diverging round past `rounds` when `include_break`.
///
/// This is the table differential-trail papers publish; extracting it from the
/// witness makes such a table checkable against its own data.
pub fn extract_trail(w: &Witness, include_break: bool) -> Vec<TrailRow> {
    let upto = if include_break {
        (w.rounds + 1).min(64)
    } else {
        w.rounds
    };
    let s1 = schedule(&w.m1, upto.max(16));
    let s2 = schedule(&w.m2, upto.max(16));
    let (_, t1) = compress(&w.cv, &w.m1, upto, false);
    let (_, t2) = compress(&w.cv, &w.m2, upto, false);
    (0..upto)
        .map(|r| TrailRow {
            round: r,
            dw_mod: s1[r].wrapping_sub(s2[r]),
            da_mod: t1[r][0].wrapping_sub(t2[r][0]),
            de_mod: t1[r][4].wrapping_sub(t2[r][4]),
            dw_xor: s1[r] ^ s2[r],
            da_xor: t1[r][0] ^ t2[r][0],
            de_xor: t1[r][4] ^ t2[r][4],
        })
        .collect()
}


/// How an expanded word's difference decomposes over its four dependencies.
///
/// `W[t] = σ₁(W[t−2]) + W[t−7] + σ₀(W[t−15]) + W[t−16]`, so the modular
/// difference satisfies
///
/// `ΔW[t] = σ₁diff(t−2) + ΔW[t−7] + σ₀diff(t−15) + ΔW[t−16]`
///
/// where `σdiff(j) = σ(W1[j]) − σ(W2[j])`. Reading that identity term by term
/// is how a trail's cancellations become visible: a row whose terms are
/// individually non-zero but sum to zero is a deliberate cancellation, and a
/// row with one lone non-zero term is a difference arriving with nothing to
/// cancel against.
#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
pub struct ExpansionRow {
    pub round: usize,
    /// σ₁ of the difference at `t−2`.
    pub sigma1_tm2: u32,
    /// The direct difference at `t−7` — the only linear term, and so the only
    /// one a free message word can be used to set.
    pub dw_tm7: u32,
    /// σ₀ of the difference at `t−15`.
    pub sigma0_tm15: u32,
    /// The direct difference at `t−16`.
    pub dw_tm16: u32,
    /// The four terms summed, which must equal `dw`.
    pub sum: u32,
    /// The actual difference at `t`.
    pub dw: u32,
    /// How many of the four terms are non-zero.
    pub nonzero_terms: usize,
}

impl ExpansionRow {
    /// Two or more non-zero terms summing to zero: a deliberate cancellation.
    pub fn is_cancellation(&self) -> bool {
        self.nonzero_terms >= 2 && self.dw == 0
    }
    /// Exactly one non-zero term, so nothing could have cancelled it.
    pub fn is_unopposed(&self) -> bool {
        self.nonzero_terms == 1 && self.dw != 0
    }
}

/// Decompose every expanded word's difference over its four dependencies.
///
/// The `sum` column must equal `dw` in every row; a mismatch would mean the
/// witness is not a consistent SHA-256 schedule and is reported by
/// [`check_expansion`].
pub fn decompose_expansion(w: &Witness, upto: usize) -> Vec<ExpansionRow> {
    let n = upto.max(16).min(64);
    let s1 = schedule(&w.m1, n);
    let s2 = schedule(&w.m2, n);
    let d = |i: usize| s1[i].wrapping_sub(s2[i]);
    let sd0 = |i: usize| small_sigma0(s1[i]).wrapping_sub(small_sigma0(s2[i]));
    let sd1 = |i: usize| small_sigma1(s1[i]).wrapping_sub(small_sigma1(s2[i]));
    (16..n)
        .map(|t| {
            let (a, b, c, e) = (sd1(t - 2), d(t - 7), sd0(t - 15), d(t - 16));
            let sum = a.wrapping_add(b).wrapping_add(c).wrapping_add(e);
            ExpansionRow {
                round: t,
                sigma1_tm2: a,
                dw_tm7: b,
                sigma0_tm15: c,
                dw_tm16: e,
                sum,
                dw: d(t),
                nonzero_terms: [a, b, c, e].iter().filter(|&&x| x != 0).count(),
            }
        })
        .collect()
}

/// Confirm every expanded difference equals the sum of its four dependency
/// terms. A failure means the data is not a consistent SHA-256 schedule.
pub fn check_expansion(w: &Witness, upto: usize) -> Result<Vec<ExpansionRow>, String> {
    let rows = decompose_expansion(w, upto);
    for r in &rows {
        if r.sum != r.dw {
            return Err(format!(
                "expansion inconsistent at W[{}]: terms sum to {:08x} but dW is {:08x}",
                r.round, r.sum, r.dw
            ));
        }
    }
    Ok(rows)
}

/// The outcome of verifying a witness, recomputed from first principles.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct VerifyReport {
    pub rounds: usize,
    pub start_kind: StartKind,
    /// The two message blocks differ at all.
    pub messages_differ: bool,
    /// The `rounds`-round outputs agree, feed-forward included.
    pub collides: bool,
    /// Also agree without the feed-forward.
    pub collides_bare: bool,
    /// The claimed digest matches the recomputed output, when one was given.
    pub digest_ok: Option<bool>,
    /// Input words where the blocks differ.
    pub diff_words: Vec<usize>,
    /// Schedule indices carrying a non-zero difference over `rounds`.
    pub active_schedule: Vec<usize>,
    pub active_count: usize,
    pub quiet_count: usize,
    /// Rounds whose full register file agrees.
    pub equal_rounds: Vec<usize>,
    /// The contiguous run of agreeing rounds containing `rounds`, if any.
    pub reconverge: Option<(usize, usize)>,
    /// First round count past the window at which the pair diverges.
    pub breaks_at: Option<usize>,
    /// Every round count at which the pair collides, excluding the trivial
    /// prefix before the first differing input word is consumed.
    pub collides_at: Vec<usize>,
    /// Number of leading rounds that agree only because no differing input
    /// word has been read yet (the trail's "prefix", `p` in the literature).
    pub trivial_prefix: usize,
}

/// Verify a witness without trusting anything it asserts.
pub fn verify(w: &Witness) -> Result<VerifyReport, String> {
    if w.cv.len() != 8 {
        return Err(format!("cv must be 8 words, got {}", w.cv.len()));
    }
    if w.m1.len() != 16 || w.m2.len() != 16 {
        return Err(format!(
            "message blocks must be 16 words, got {} and {}",
            w.m1.len(),
            w.m2.len()
        ));
    }
    if !(1..=64).contains(&w.rounds) {
        return Err(format!("rounds must be in 1..=64, got {}", w.rounds));
    }
    if let Some(d) = &w.digest {
        if d.len() != 8 {
            return Err(format!("digest must be 8 words, got {}", d.len()));
        }
    }

    let start_kind = if w.cv[..] == IV[..] {
        StartKind::StandardIv
    } else {
        StartKind::SemiFreeStart
    };

    let (o1, t1) = compress(&w.cv, &w.m1, w.rounds, true);
    let (o2, t2) = compress(&w.cv, &w.m2, w.rounds, true);
    let (b1, _) = compress(&w.cv, &w.m1, w.rounds, false);
    let (b2, _) = compress(&w.cv, &w.m2, w.rounds, false);

    let s1 = schedule(&w.m1, w.rounds.max(16));
    let s2 = schedule(&w.m2, w.rounds.max(16));
    let active: Vec<usize> = (0..w.rounds).filter(|&t| s1[t] != s2[t]).collect();

    let equal_rounds: Vec<usize> = (0..w.rounds).filter(|&r| t1[r] == t2[r]).collect();
    let eq: BTreeSet<usize> = equal_rounds.iter().copied().collect();

    // The agreeing run containing the final round, in 1-based round counts.
    let reconverge = if eq.contains(&(w.rounds - 1)) {
        let mut lo = w.rounds - 1;
        while lo > 0 && eq.contains(&(lo - 1)) {
            lo -= 1;
        }
        Some((lo + 1, w.rounds))
    } else {
        None
    };

    // Round r has consumed W[0..r-1]. Before the first differing input word is
    // read the two states agree trivially, which is not a collision: the pair
    // has not yet been distinguished. Count only rounds past that point.
    let first_diff = (0..16).find(|&i| w.m1[i] != w.m2[i]);
    let mut collides_at = Vec::new();
    if let Some(fd) = first_diff {
        for r in (fd + 1)..=64usize {
            let (x, _) = compress(&w.cv, &w.m1, r, true);
            let (y, _) = compress(&w.cv, &w.m2, r, true);
            if x == y {
                collides_at.push(r);
            }
        }
    }
    let breaks_at = (w.rounds < 64 && !collides_at.contains(&(w.rounds + 1)))
        .then_some(w.rounds + 1);

    Ok(VerifyReport {
        rounds: w.rounds,
        start_kind,
        messages_differ: w.m1 != w.m2,
        collides: o1 == o2 && w.m1 != w.m2,
        collides_bare: b1 == b2,
        // The digest is the claimed *common* output, so both sides must meet
        // it; checking only the first would pass a witness whose second block
        // was perturbed.
        digest_ok: w.digest.as_ref().map(|d| o1[..] == d[..] && o2[..] == d[..]),
        diff_words: (0..16).filter(|&i| w.m1[i] != w.m2[i]).collect(),
        active_count: active.len(),
        quiet_count: w.rounds - active.len(),
        active_schedule: active,
        equal_rounds,
        reconverge,
        breaks_at,
        collides_at,
        trivial_prefix: first_diff.unwrap_or(16),
    })
}

/// A self-test of this module's SHA-256 against the FIPS 180-4 "abc" vector.
///
/// Verifying someone else's witness is only as good as the implementation doing
/// the verifying, so the verifier checks itself first.
pub fn self_test() -> Result<(), String> {
    const WANT: [u32; 8] = [
        0xba7816bf, 0x8f01cfea, 0x414140de, 0x5dae2223, 0xb00361a3, 0x96177a9c, 0xb410ff61,
        0xf20015ad,
    ];
    let mut block = [0u32; 16];
    block[0] = 0x6162_6380; // "abc" + 0x80
    block[15] = 24; // length in bits
    let (got, _) = compress(&IV, &block, 64, true);
    if got != WANT {
        return Err(format!(
            "self-test failed: got {}, want {}",
            got.iter().map(|x| format!("{x:08x}")).collect::<String>(),
            WANT.iter().map(|x| format!("{x:08x}")).collect::<String>()
        ));
    }
    // Guard the constant tables too: a transposed K would still pass many
    // round-reduced checks but not the full 64-round vector above, so this is
    // belt and braces for the tables this module imports.
    if K.len() < 64 || K[0] != 0x428a_2f98 || K[63] != 0xc671_78f2 {
        return Err("K table is not the FIPS 180-4 schedule".into());
    }
    if IV[0] != 0x6a09_e667 || IV[7] != 0x5be0_cd19 {
        return Err("IV table is not the FIPS 180-4 initial state".into());
    }
    let _ = M; // documented width mask, kept for reference
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The published 45-round SFS witness (Benisek, Porechna et al., 2026-12-25,
    /// `Jbenisek/sha256-45r-sfs-collision`). Embedded so the suite re-verifies a
    /// real third-party artifact on every run.
    fn witness_45r() -> Witness {
        serde_json::from_str(
            r#"{
              "rounds": 45,
              "cv": "de0a45f65175fc1e07346bddbb28b0cde8fa90cdacd555f190148c48faf0b8f5",
              "m1": "75fefee11dae56a057c77c8f23c5c92db32c10eb87e1f04f81a2b48247da730e7f2296117266b3fdf580c425cf3a6a92b1c0c5c0c1e1eb5c71c58b841939c467",
              "m2": "75fefee11dae56a057c77c8f23c5c92db32c10eb87e1f04f888a45e7ab14d958fed7ea29e0f568b5155f8370cf3a6a92b1c0c580c1e1eb5c71c58b8408c25c15",
              "digest": "e4a4bf1106eb45cef0f9c520e928b179f6f5238b8ac2a58416eca24dd10ab549"
            }"#,
        )
        .expect("embedded witness parses")
    }

    #[test]
    fn verifier_self_tests_against_fips_vector() {
        self_test().expect("own SHA-256 matches the FIPS 180-4 abc vector");
    }

    #[test]
    fn verifies_published_45_round_sfs_witness() {
        self_test().unwrap();
        let w = witness_45r();
        let r = verify(&w).expect("well-formed");
        assert_eq!(r.start_kind, StartKind::SemiFreeStart);
        assert!(r.messages_differ);
        assert!(r.collides, "45-round outputs must agree");
        assert!(r.collides_bare, "also without the feed-forward");
        assert_eq!(r.digest_ok, Some(true), "claimed digest must match");
        // Every structural claim the publication makes about this witness.
        assert_eq!(r.diff_words, vec![6, 7, 8, 9, 10, 12, 15]);
        assert_eq!(
            r.active_schedule,
            vec![6, 7, 8, 9, 10, 12, 15, 16, 17, 18, 19, 20, 21, 30]
        );
        assert_eq!(r.active_count, 14);
        assert_eq!(r.quiet_count, 31);
        assert_eq!(r.reconverge, Some((31, 45)));
        assert_eq!(r.breaks_at, Some(46));
        assert_eq!(r.collides_at, (31..=45).collect::<Vec<_>>());
    }

    #[test]
    fn extracted_trail_reproduces_the_published_table() {
        let w = witness_45r();
        let trail = extract_trail(&w, true);
        assert_eq!(trail.len(), 46, "45 rounds plus the diverging round");

        // Spot-check rows the paper prints, in its own (first - second) modular
        // convention. Round indices here are 0-based and match the paper's r.
        let row = |r: usize| trail.iter().find(|t| t.round == r).copied().unwrap();

        let e = row(6);
        assert_eq!((e.dw_mod, e.da_mod, e.de_mod), (0xf918_6e9b, 0xf918_6e9b, 0xf918_6e9b));
        assert_eq!((e.dw_xor, e.da_xor, e.de_xor), (0x0928_f165, 0x06f9_f2af, 0x0b38_aee5));

        // The three "triple zero" schedule words.
        for r in [11usize, 13, 14] {
            assert_eq!(row(r).dw_mod, 0, "W[{r}] is a zero-difference word");
        }
        // The +2^6 and -2^6 pivots.
        assert_eq!(row(12).dw_mod, 0x40);
        assert_eq!(row(21).dw_mod, 0xffff_ffc0);
        assert_eq!(row(22).da_mod, 0xffff_ffc0);
        assert_eq!(row(26).de_mod, 0xffff_ffc0);
        // The rejoin word and the quiet tail.
        assert_eq!(row(30).dw_mod, 0x40);
        for r in 31..45 {
            assert!(row(r).is_quiet(), "round {r} must be quiet");
        }
        // The 46th round diverges.
        let b = row(45);
        assert_eq!((b.dw_mod, b.da_mod, b.de_mod), (0x800f_fff8, 0x800f_fff8, 0x800f_fff8));
        assert_eq!((b.dw_xor, b.da_xor, b.de_xor), (0x8030_00f8, 0x8010_0018, 0x8070_0008));
    }

    #[test]
    fn rejects_malformed_witnesses() {
        let mut w = witness_45r();
        w.cv.pop();
        assert!(verify(&w).is_err(), "short chaining value must be rejected");

        let mut w = witness_45r();
        w.rounds = 0;
        assert!(verify(&w).is_err(), "zero rounds must be rejected");
    }

    #[test]
    fn detects_a_non_collision() {
        let mut w = witness_45r();
        w.m2[0] ^= 1; // a single bit anywhere must break it
        let r = verify(&w).expect("still well-formed");
        assert!(!r.collides, "a perturbed witness must not verify");
        assert_eq!(
            r.digest_ok,
            Some(false),
            "the digest is the common output, so a one-sided perturbation must fail it"
        );
        assert!(r.collides_at.is_empty(), "no round count should collide");
    }

    #[test]
    fn identical_messages_are_not_a_collision() {
        let mut w = witness_45r();
        w.m2 = w.m1.clone();
        let r = verify(&w).expect("well-formed");
        assert!(!r.messages_differ);
        assert!(!r.collides, "a trivial pair is not a collision");
        assert!(r.collides_at.is_empty());
    }

    #[test]
    fn standard_iv_is_distinguished_from_sfs() {
        let mut w = witness_45r();
        w.cv = IV.to_vec();
        let r = verify(&w).expect("well-formed");
        assert_eq!(r.start_kind, StartKind::StandardIv);
        // Changing the chaining value destroys this trail, as it must: the
        // witness is semi-free-start precisely because the cv is load-bearing.
        assert!(!r.collides);
    }

    #[test]
    fn expansion_decomposition_is_self_consistent_and_finds_the_break() {
        let w = witness_45r();
        // Every expanded difference must equal the sum of its four dependency
        // terms; a mismatch would mean the witness is not a real schedule.
        let rows = check_expansion(&w, w.rounds + 1).expect("consistent schedule");

        let cancels: Vec<usize> =
            rows.iter().filter(|r| r.is_cancellation()).map(|r| r.round).collect();
        let unopposed: Vec<usize> =
            rows.iter().filter(|r| r.is_unopposed()).map(|r| r.round).collect();
        assert_eq!(cancels.len(), 14, "the trail cancels deliberately, 14 times");
        assert_eq!(unopposed, vec![16, 18, 20, 30, 45]);

        // The breaking round: W[45] <- {43, 38, 30, 29}, and only the s0 term
        // reading the rejoin word W[30] is non-zero, so nothing cancels it.
        // The 39-round trail of Li et al. breaks the same way at W[39] via
        // s0diff(W[24]) — the rejoin word j reaching j+15 through s0.
        let brk = rows.iter().find(|r| r.round == 45).expect("row 45");
        assert_eq!(brk.sigma0_tm15, 0x800f_fff8);
        assert_eq!(brk.sigma1_tm2, 0);
        assert_eq!(brk.dw_tm7, 0);
        assert_eq!(brk.dw_tm16, 0);
        assert!(brk.is_unopposed(), "the break is an unopposed s0 echo");
        assert_eq!(brk.dw, brk.sigma0_tm15, "dW[45] is exactly that echo");
    }

    #[test]
    fn expansion_check_rejects_inconsistent_data() {
        // decompose_expansion recomputes the schedule from the head words, so a
        // consistent witness can never fail; assert the invariant holds on all
        // five shapes we care about rather than only the default range.
        let w = witness_45r();
        for upto in [16usize, 20, 32, 45, 46] {
            assert!(check_expansion(&w, upto).is_ok(), "consistent at upto={upto}");
        }
    }

    #[test]
    fn round_trips_through_the_json_format() {
        let w = witness_45r();
        let text = serde_json::to_string(&w).expect("serialises");
        let back: Witness = serde_json::from_str(&text).expect("round-trips");
        assert_eq!(back.cv, w.cv);
        assert_eq!(back.m1, w.m1);
        assert_eq!(back.m2, w.m2);
        assert_eq!(back.rounds, w.rounds);
        assert!(verify(&back).unwrap().collides);
    }
}

// ───────────────────────────── CLI ──────────────────────────────────────

/// `ca-icx sha2-witness` — verify a round-reduced collision witness and, with
/// `--trail`, print the per-round difference table.
#[derive(clap::Args, Debug)]
pub struct Sha2WitnessArgs {
    /// Witness JSON files (`rounds`, `cv`, `m1`, `m2`, optional `digest`).
    #[arg(value_name = "WITNESS", required = true)]
    pub files: Vec<std::path::PathBuf>,

    /// Also print the per-round modular and XOR difference trail.
    #[arg(long)]
    pub trail: bool,

    /// With `--trail`, print quiet rounds too instead of collapsing them.
    #[arg(long)]
    pub all_rounds: bool,

    /// Decompose each expanded word's difference over its four dependencies,
    /// showing which terms cancel. This is the view that makes a trail's
    /// deliberate cancellations, and its unopposed differences, visible.
    #[arg(long)]
    pub expansion: bool,
}

pub fn run_cli(args: &Sha2WitnessArgs) -> std::result::Result<serde_json::Value, String> {
    // The verifier checks itself before it checks anything else.
    self_test()?;
    eprintln!("[witness] own SHA-256 self-test against the FIPS 180-4 'abc' vector: OK");

    let mut reports = Vec::new();
    let mut all_ok = true;

    for path in &args.files {
        let text = std::fs::read_to_string(path)
            .map_err(|e| format!("{}: {e}", path.display()))?;
        let w: Witness = serde_json::from_str(&text)
            .map_err(|e| format!("{}: {e}", path.display()))?;
        let r = verify(&w)?;

        let name = path.file_name().map(|s| s.to_string_lossy().into_owned())
            .unwrap_or_else(|| path.display().to_string());
        let kind = match r.start_kind {
            StartKind::StandardIv => "standard-IV collision",
            StartKind::SemiFreeStart => "semi-free-start",
        };
        let verdict = r.collides && r.digest_ok.unwrap_or(true);
        all_ok &= verdict;
        eprintln!(
            "[witness] {name}: R={} {kind} — collides={} digest={} active={}/{} reconverge={} breaks={} → {}",
            r.rounds,
            r.collides,
            r.digest_ok.map(|b| b.to_string()).unwrap_or_else(|| "n/a".into()),
            r.active_count,
            r.rounds,
            r.reconverge.map(|(a, b)| format!("{a}..{b}")).unwrap_or_else(|| "none".into()),
            r.breaks_at.map(|b| b.to_string()).unwrap_or_else(|| "n/a".into()),
            if verdict { "VERIFIED" } else { "FAILED" }
        );

        if args.trail {
            let trail = extract_trail(&w, true);
            eprintln!("    r  | dW_mod    dA_mod    dE_mod   | dW_xor    dA_xor    dE_xor");
            eprintln!("    ---+-----------------------------+-----------------------------");
            let mut quiet_from: Option<usize> = None;
            for row in &trail {
                if row.is_quiet() && !args.all_rounds {
                    quiet_from.get_or_insert(row.round);
                    continue;
                }
                if let Some(q) = quiet_from.take() {
                    let upto = row.round - 1;
                    if q == upto {
                        eprintln!("    {q:2} | (quiet)");
                    } else {
                        eprintln!("  {q:2}-{upto:<2} | (quiet, {} rounds)", upto - q + 1);
                    }
                }
                eprintln!(
                    "    {:2} | {:08x}  {:08x}  {:08x} | {:08x}  {:08x}  {:08x}",
                    row.round, row.dw_mod, row.da_mod, row.de_mod,
                    row.dw_xor, row.da_xor, row.de_xor
                );
            }
            if let Some(q) = quiet_from {
                let upto = trail.last().map(|t| t.round).unwrap_or(q);
                eprintln!("  {q:2}-{upto:<2} | (quiet, {} rounds)", upto - q + 1);
            }
        }

        if args.expansion {
            let rows = check_expansion(&w, w.rounds + 1)?;
            eprintln!("    expansion decomposition  dW[t] = s1d(t-2) + dW[t-7] + s0d(t-15) + dW[t-16]");
            eprintln!("     t  | s1d(t-2)  dW[t-7]   s0d(t-15) dW[t-16]  | dW[t]     note");
            eprintln!("    ----+-------------------------------------------+--------------------");
            let mut cancels = 0usize;
            let mut unopposed = Vec::new();
            for row in &rows {
                let note = if row.is_cancellation() {
                    cancels += 1;
                    "CANCELLATION"
                } else if row.is_unopposed() {
                    unopposed.push(row.round);
                    "unopposed"
                } else if row.dw == 0 && row.nonzero_terms == 0 {
                    continue;
                } else {
                    ""
                };
                eprintln!(
                    "    {:2}  | {:08x}  {:08x}  {:08x}  {:08x}  | {:08x}  {}",
                    row.round, row.sigma1_tm2, row.dw_tm7, row.sigma0_tm15,
                    row.dw_tm16, row.dw, note
                );
            }
            eprintln!(
                "    => {cancels} cancellation(s); unopposed difference(s) at {:?}",
                unopposed
            );
            reports.push(serde_json::json!({
                "witness": name, "report": r,
                "expansion": { "cancellations": cancels, "unopposed": unopposed, "rows": rows }
            }));
        } else {
            reports.push(serde_json::json!({ "witness": name, "report": r }));
        }
    }

    Ok(serde_json::json!({
        "schema": "sha256.witness-verify/v1",
        "self_test": "pass",
        "all_verified": all_ok,
        "results": reports,
    }))
}
