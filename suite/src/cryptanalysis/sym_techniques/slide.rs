//! Slide-attack structure detection over the
//! [`sym_ir`](crate::cryptanalysis::sym_ir) cipher IR.
//!
//! The slide attack (Alex Biryukov and Adi Shamir, *Advanced Slide
//! Attacks*, FSE 1999) applies to an iterated cipher whose round
//! function **repeats** — round `r+1` computes the same function of
//! its input as round `r`, only under a different subkey — *and* whose
//! key schedule is **self-similar**: the expanded round keys repeat
//! with a short period `p`, so two plaintexts an arbitrary distance
//! apart can be fed through the cipher under two keys whose subkey
//! sequences coincide over the repeated stretch (a *slide pair*). When
//! both hold, the cipher reduces to a single-round problem with
//! roughly `2^(n/2)` chosen-plaintext cost instead of full key-recovery
//! work.
//!
//! Both conditions are checkable directly off the [`Primitive`]
//! description, with no search:
//!
//! * **Repetition.** Two rounds are *equivalent* when their layer lists
//!   are structurally equal after erasing round-key indices
//!   ([`round_skeleton`]) — the slide attacker relabels subkeys, so
//!   which round key a round reads is irrelevant; the round function's
//!   structure is what must repeat. Constants inside a round
//!   ([`ArxOp::AddConst`], [`ArxOp::XorConst`]) must agree: a
//!   per-round constant (RC5's `i`, say) is part of the round function
//!   and breaks equivalence. Ordinary state operands are structure
//!   too: a cipher-internal sliding key schedule (KASUMI reads its
//!   subkey bits from registers `KLI1 + 16n`) leaves every round
//!   structurally distinct under strict equality — a relaxed
//!   "equal up to a key-register shift" equivalence is future work.
//! * **Self-similar schedule.** [`schedule_period`] expands the round
//!   keys under a given key and reports the smallest period `p ≤ 64`
//!   with at least two overlapping comparisons (`rk_{i+p} = rk_i`).
//!   The period is *observed under the tested key*, not proved in
//!   general — a linear schedule's periodicity is key-independent, but
//!   the check itself is empirical.
//!
//! [`analyze`] combines the two: repetition without a short period
//! (AES, Kuznyechik) is reported as such — the full slide attack needs
//! both. "Not found" proves nothing about the cipher's security.

use crate::cryptanalysis::sym_ir::{expand_key_count, ArxOp, Layer, Primitive, Round};

/// Erase the round-key index of one Arx op (the structural skeleton
/// keeps everything else, including every constant).
fn erase_key(op: ArxOp) -> ArxOp {
    match op {
        ArxOp::AddKey { dst, word, .. } => ArxOp::AddKey {
            dst,
            round_key: 0,
            word,
        },
        ArxOp::XorKey { dst, word, .. } => ArxOp::XorKey {
            dst,
            round_key: 0,
            word,
        },
        ArxOp::RotlKey { dst, src, word, .. } => ArxOp::RotlKey {
            dst,
            src,
            round_key: 0,
            word,
        },
        other => other,
    }
}

/// Erase the round-key index of one layer (all other fields, including
/// [`Layer::AddConst`] constants and [`Layer::AddRoundKey`] bit
/// offsets, are part of the structure).
fn erase_key_layer(l: &Layer) -> Layer {
    match l {
        Layer::AddRoundKey {
            round_key: _,
            bit_offset,
        } => Layer::AddRoundKey {
            round_key: 0,
            bit_offset: *bit_offset,
        },
        Layer::Arx { word_bits, ops } => Layer::Arx {
            word_bits: *word_bits,
            ops: ops.iter().copied().map(erase_key).collect(),
        },
        other => other.clone(),
    }
}

/// The key-erased skeleton of a round: the layer list that must repeat
/// for the slide attack.
pub fn round_skeleton(r: &Round) -> Vec<Layer> {
    r.layers.iter().map(erase_key_layer).collect()
}

/// Whether two rounds are structurally equivalent (identical layer
/// skeletons modulo round-key indices).
pub fn rounds_equivalent(a: &Round, b: &Round) -> bool {
    round_skeleton(a) == round_skeleton(b)
}

/// The smallest period `p ≤ max_period` with `rk_{i+p} = rk_i` for all
/// valid `i` (at least two overlapping comparisons), observed under
/// `key`; `None` when no such period exists or the schedule has fewer
/// than 3 round keys.
pub fn schedule_period(p: &Primitive, key: &[u8], max_period: usize) -> Option<usize> {
    let n = p.key_schedule.num_round_keys();
    if n < 3 {
        return None;
    }
    let limit = max_period.min(n - 2);
    let rks = expand_key_count(p, key, n);
    (1..=limit).find(|&period| {
        rks[..n - period]
            .iter()
            .zip(rks[period..].iter())
            .all(|(a, b)| a == b)
    })
}

/// The slide-structure report of [`analyze`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SlideReport {
    /// Number of rounds examined.
    pub rounds: usize,
    /// Number of distinct round skeletons.
    pub distinct_skeletons: usize,
    /// Adjacent round pairs `(r, r+1)` that are equivalent (0-based).
    pub adjacent_equivalent_pairs: Vec<(usize, usize)>,
    /// The longest run of consecutive equivalent rounds (1 = no
    /// adjacent repetition).
    pub longest_adjacent_run: usize,
    /// The largest equivalence class over all round pairs.
    pub largest_equivalence_class: usize,
    /// The smallest observed key-schedule period, if any.
    pub period: Option<usize>,
    /// Whether the full slide-attack structure is present: adjacent
    /// repetition (`longest_adjacent_run >= 2`) *and* a self-similar
    /// schedule (`period.is_some()`).
    pub slide_structure: bool,
}

/// Analyze `p` for slide-attack structure: round equivalence classes,
/// the longest adjacent-equivalent run, and the smallest observed
/// key-schedule period under `key` (capped at `max_period`).
pub fn analyze(p: &Primitive, key: &[u8], max_period: usize) -> SlideReport {
    let rounds = p.rounds.len();
    let skeletons: Vec<Vec<Layer>> = p.rounds.iter().map(round_skeleton).collect();

    // Equivalence classes over all rounds (the round counts are small;
    // the quadratic pass keeps the code simple).
    let mut classes: Vec<Vec<usize>> = Vec::new();
    for (i, s) in skeletons.iter().enumerate() {
        match classes.iter().position(|c| skeletons[c[0]] == *s) {
            Some(c) => classes[c].push(i),
            None => classes.push(vec![i]),
        }
    }

    let adjacent_equivalent_pairs: Vec<(usize, usize)> = (0..rounds.saturating_sub(1))
        .filter(|&r| skeletons[r] == skeletons[r + 1])
        .map(|r| (r, r + 1))
        .collect();

    let mut longest_adjacent_run = if rounds == 0 { 0 } else { 1 };
    let mut run = 1usize;
    for r in 0..rounds.saturating_sub(1) {
        if skeletons[r] == skeletons[r + 1] {
            run += 1;
            longest_adjacent_run = longest_adjacent_run.max(run);
        } else {
            run = 1;
        }
    }

    let largest_equivalence_class = classes.iter().map(|c| c.len()).max().unwrap_or(0);

    let period = schedule_period(p, key, max_period);
    let slide_structure = longest_adjacent_run >= 2 && period.is_some();

    SlideReport {
        rounds,
        distinct_skeletons: classes.len(),
        adjacent_equivalent_pairs,
        longest_adjacent_run,
        largest_equivalence_class,
        period,
        slide_structure,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::sym_bridge::default_key;
    use crate::cryptanalysis::sym_ir::primitives::{aes128, kasumi, kuznyechik, magma};
    use crate::cryptanalysis::sym_ir::{Codec, FeedForward, KeySchedule, Kind, Round};

    /// A synthetic iterated primitive whose rounds are structurally
    /// identical modulo the round-key index, under an Independent
    /// schedule whose four 16-bit keys repeat with period 2
    /// (`[A, B, A, B]`).
    fn synthetic_periodic() -> Primitive {
        let round = |rk: usize| Round {
            layers: vec![Layer::Arx {
                word_bits: 16,
                ops: vec![
                    ArxOp::AddKey {
                        dst: 0,
                        round_key: rk,
                        word: 0,
                    },
                    ArxOp::Xor { dst: 0, a: 0, b: 1 },
                    ArxOp::Rotl {
                        dst: 1,
                        src: 1,
                        k: 5,
                    },
                ],
            }],
        };
        Primitive {
            name: "SLIDE-TEST".into(),
            block_bits: 32,
            key_bits: 64,
            scratch_bits: 0,
            block_codec: Codec::little(16),
            key_codec: Codec::little(16),
            sboxes: vec![],
            rounds: (0..4).map(round).collect(),
            key_schedule: KeySchedule::Independent {
                round_keys: 4,
                round_key_bits: 16,
            },
            feed_forward: FeedForward::None,
            kind: Kind::Arx,
        }
    }

    /// Positive control: repeating rounds + a period-2 schedule give
    /// the full slide structure; every adjacent pair is equivalent and
    /// the run covers all four rounds.
    #[test]
    fn synthetic_periodic_schedule_has_slide_structure() {
        let p = synthetic_periodic();
        p.validate().expect("test primitive validates");
        let r = analyze(&p, &[0x11, 0x22, 0x33, 0x44, 0x11, 0x22, 0x33, 0x44], 64);
        assert_eq!(r.rounds, 4);
        assert_eq!(r.distinct_skeletons, 1, "all rounds equivalent");
        assert_eq!(r.adjacent_equivalent_pairs, vec![(0, 1), (1, 2), (2, 3)]);
        assert_eq!(r.longest_adjacent_run, 4);
        assert_eq!(r.largest_equivalence_class, 4);
        assert_eq!(r.period, Some(2), "rk = [A, B, A, B]");
        assert!(r.slide_structure);
    }

    /// A schedule without a short period reports `None` even when the
    /// rounds repeat — repetition alone is not the slide structure.
    #[test]
    fn synthetic_nonperiodic_schedule_has_no_structure() {
        let mut p = synthetic_periodic();
        // Four distinct round keys: no period <= 64 over 4 keys.
        p.key_schedule = KeySchedule::Independent {
            round_keys: 4,
            round_key_bits: 16,
        };
        let r = analyze(&p, &[1, 2, 3, 4, 5, 6, 7, 8], 64);
        assert_eq!(r.longest_adjacent_run, 4, "rounds still repeat");
        assert_eq!(r.period, None);
        assert!(!r.slide_structure);
    }

    /// Kuznyechik: 9 of the 10 rounds are the same round function
    /// under different round keys (the last round differs); the
    /// nonlinear schedule has no short period under the default key —
    /// repetition without self-similarity, reported as such.
    #[test]
    fn kuznyechik_rounds_repeat() {
        let p = kuznyechik::kuznyechik();
        let r = analyze(&p, &default_key(&p), 64);
        println!("Kuznyechik slide report: {r:?}");
        assert_eq!(r.rounds, 10, "9 rounds + the distinct last round");
        assert_eq!(r.distinct_skeletons, 2);
        assert_eq!(r.longest_adjacent_run, 9);
        assert_eq!(r.largest_equivalence_class, 9);
        assert_eq!(r.period, None);
        assert!(!r.slide_structure);
    }

    /// Magma: 32 identical rounds modulo the key + a final key round.
    #[test]
    fn magma_rounds_repeat() {
        let p = magma::magma();
        let r = analyze(&p, &default_key(&p), 64);
        println!("Magma slide report: {r:?}");
        assert_eq!(r.rounds, 33);
        assert_eq!(r.distinct_skeletons, 2);
        assert_eq!(r.longest_adjacent_run, 32);
        assert_eq!(r.largest_equivalence_class, 32);
        assert!(!r.slide_structure);
    }

    /// AES-128: 10 round entries — the initial-whitening round, 8
    /// adjacent-equivalent pairs (the full rounds), and the last round
    /// (no MixColumns) — but the key schedule has no short period: the
    /// honest negative, repetition without self-similarity.
    #[test]
    fn aes_repeats_without_a_period() {
        let p = aes128::aes128();
        let r = analyze(&p, &default_key(&p), 64);
        println!("AES slide report: {r:?}");
        assert_eq!(r.rounds, 10);
        assert_eq!(r.distinct_skeletons, 3);
        assert_eq!(r.longest_adjacent_run, 8);
        assert_eq!(r.largest_equivalence_class, 8);
        assert_eq!(r.period, None);
        assert!(!r.slide_structure);
    }

    /// KASUMI: 8 distinct skeletons under strict equality. The key
    /// schedule is cipher-internal — a window that slides through the
    /// state registers — so each round reads its subkey bits from a
    /// different register position (`KLI1 + 16n`), and the skeleton
    /// (which erases only the IR's `AddKey`-style round-key indices,
    /// not ordinary state operands) keeps every round distinct. Strict
    /// equivalence thus misses window-schedule ciphers; a relaxed
    /// "equal up to a key-register shift" equivalence is future work.
    #[test]
    fn kasumi_window_schedule_defeats_strict_equivalence() {
        let p = kasumi::kasumi();
        let r = analyze(&p, &default_key(&p), 64);
        println!("KASUMI slide report: {r:?}");
        assert_eq!(r.rounds, 8);
        assert_eq!(r.distinct_skeletons, 8);
        assert_eq!(r.longest_adjacent_run, 1);
        assert_eq!(r.largest_equivalence_class, 1);
        assert!(!r.slide_structure);
    }
}
