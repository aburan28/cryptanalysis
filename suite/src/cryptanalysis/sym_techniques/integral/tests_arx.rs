//! Controls for modular addition in the bit-based division property and for
//! the three-subset division property without unknown subset (WP7).
//!
//! The controls are internal cross-checks (exhaustive summation on reduced
//! instances), not published figures. The SIMON32 section (c) states round
//! counts in the analysis frame (output of the `N`-th round function); the
//! Todo-Morii headlines of 14 (conventional) and 15 (three-subset) include
//! one free prepended round and are 13 and 14 here, see
//! `docs/symmetric-source-check.md`.

use super::division_property::*;
use super::three_subset::*;
use crate::cryptanalysis::sym_ir::primitives::{chacha, sha256_compress, toyspn};
use crate::cryptanalysis::sym_ir::{
    eval_rounds_with_keys, expand_key, ArxOp, Codec, FeedForward, KeySchedule, Kind, Layer,
    Primitive, Round,
};

// ── Local primitives ────────────────────────────────────────────────────

/// Speck-structured primitive with `n`-bit words, rotations `(alpha, beta)`
/// and independent round keys: `x = (x >>> alpha) + y; x ^= k; y = (y <<<
/// beta) ^ x`. State words: 0 = y, 1 = x (as in the IR Speck). Speck32/64
/// is `n = 16, alpha = 7, beta = 2` (Beaulieu et al., "The SIMON and SPECK
/// families of lightweight block ciphers", 2013); only the round function
/// is used, the key schedule is replaced by independent keys (a superset of
/// the real ones, and the division property is key independent).
fn speck_like(n: usize, alpha: usize, beta: usize, rounds: usize) -> Primitive {
    let rs = (0..rounds)
        .map(|i| Round {
            layers: vec![
                Layer::Arx {
                    word_bits: n,
                    ops: vec![
                        ArxOp::Rotl {
                            dst: 1,
                            src: 1,
                            k: n - alpha,
                        },
                        ArxOp::Add { dst: 1, a: 1, b: 0 },
                    ],
                },
                Layer::AddRoundKey {
                    round_key: i,
                    bit_offset: n,
                },
                Layer::Arx {
                    word_bits: n,
                    ops: vec![
                        ArxOp::Rotl {
                            dst: 0,
                            src: 0,
                            k: beta,
                        },
                        ArxOp::Xor { dst: 0, a: 0, b: 1 },
                    ],
                },
            ],
        })
        .collect();
    Primitive {
        name: format!("Speck-like-{}-{}-{}", 2 * n, alpha, beta),
        block_bits: 2 * n,
        key_bits: n * rounds,
        scratch_bits: 0,
        block_codec: Codec::little(n),
        key_codec: Codec::little(n),
        sboxes: vec![],
        rounds: rs,
        key_schedule: KeySchedule::Independent {
            round_keys: rounds,
            round_key_bits: n,
        },
        feed_forward: FeedForward::None,
        kind: Kind::Arx,
    }
}

/// Simon-structured primitive with `n`-bit words, rotations `(a, b, c)`
/// (`f(x) = (x<<<a & x<<<b) ^ x<<<c`) and independent round keys.
fn simon_keyed(n: usize, (a, b, c): (usize, usize, usize), rounds: usize) -> Primitive {
    let rs = (0..rounds)
        .map(|i| Round {
            layers: vec![
                Layer::Arx {
                    word_bits: n,
                    ops: vec![
                        ArxOp::Rotl {
                            dst: 2,
                            src: 1,
                            k: a,
                        },
                        ArxOp::Rotl {
                            dst: 3,
                            src: 1,
                            k: b,
                        },
                        ArxOp::And { dst: 2, a: 2, b: 3 },
                        ArxOp::Rotl {
                            dst: 3,
                            src: 1,
                            k: c,
                        },
                        ArxOp::Xor { dst: 2, a: 2, b: 3 },
                        ArxOp::Xor { dst: 2, a: 2, b: 0 },
                    ],
                },
                Layer::AddRoundKey {
                    round_key: i,
                    bit_offset: 2 * n,
                },
                Layer::Arx {
                    word_bits: n,
                    ops: vec![
                        ArxOp::Copy { dst: 0, src: 1 },
                        ArxOp::Copy { dst: 1, src: 2 },
                    ],
                },
            ],
        })
        .collect();
    Primitive {
        name: format!("Simon-keyed-{}", 2 * n),
        block_bits: 2 * n,
        key_bits: n * rounds,
        scratch_bits: 2 * n,
        block_codec: Codec::little(n),
        key_codec: Codec::little(n),
        sboxes: vec![],
        rounds: rs,
        key_schedule: KeySchedule::Independent {
            round_keys: rounds,
            round_key_bits: n,
        },
        feed_forward: FeedForward::None,
        kind: Kind::Feistel,
    }
}

fn present_sbox() -> crate::cryptanalysis::sbox::Sbox {
    crate::cryptanalysis::sbox::Sbox::new(
        4,
        4,
        vec![0xC, 5, 6, 0xB, 9, 0, 0xA, 0xD, 3, 0xE, 0xF, 8, 4, 7, 1, 2],
    )
    .unwrap()
}

// ── Exhaustive evaluation ───────────────────────────────────────────────

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
}

fn set_bit(bits: &mut [u64], i: usize, v: bool) {
    if v {
        bits[i / 64] |= 1 << (i % 64);
    } else {
        bits[i / 64] &= !(1 << (i % 64));
    }
}

/// XOR over all `2^|active|` blocks (active bits take every value, the other
/// state bits are taken from `base`, a bit vector in state-bit numbering) of
/// the output of the first `rounds` rounds (feed-forward included) under the
/// round keys `rks`. Bit `i` of the result is output state bit `i`.
fn exhaustive_sum(
    p: &Primitive,
    rks: &[Vec<u64>],
    rounds: usize,
    active: &[usize],
    base: &[u64],
) -> Vec<bool> {
    let mut acc = vec![0u64; base.len()];
    let mut st = base.to_vec();
    for v in 0u64..(1 << active.len()) {
        for (j, &pos) in active.iter().enumerate() {
            set_bit(&mut st, pos, v >> j & 1 == 1);
        }
        let blk = p.block_codec.decode(&st, p.block_bits);
        let o = eval_rounds_with_keys(p, rks, &blk, rounds);
        for (a, b) in acc.iter_mut().zip(p.block_codec.encode(&o)) {
            *a ^= b;
        }
    }
    (0..p.block_bits)
        .map(|i| acc[i / 64] >> (i % 64) & 1 == 1)
        .collect()
}

fn random_rks(p: &Primitive, rng: &mut Rng, rounds: usize) -> Vec<Vec<u64>> {
    let rkb = p.key_schedule.round_key_bits();
    (0..rounds)
        .map(|_| {
            let mut v = vec![rng.next()];
            if rkb < 64 {
                v[0] &= (1u64 << rkb) - 1;
            }
            v
        })
        .collect()
}

fn random_block(p: &Primitive, rng: &mut Rng) -> Vec<u64> {
    let mut v: Vec<u64> = (0..p.block_bits.div_ceil(64)).map(|_| rng.next()).collect();
    for i in p.block_bits..v.len() * 64 {
        set_bit(&mut v, i, false);
    }
    v
}

/// Soundness control: for each round count, the DP-balanced bits must be
/// balanced in every sampled (key, constant) pair. Returns, per round, the
/// triple (DP balanced, always-balanced over the samples among dependent
/// bits, dependent bits).
fn soundness_table(
    p: &Primitive,
    max_rounds: usize,
    active: &[usize],
    opts: &DpOptions,
    samples: usize,
    seed: u64,
) -> Vec<(usize, usize, usize)> {
    let mut rng = Rng(seed);
    let setups: Vec<(Vec<Vec<u64>>, Vec<u64>)> = (0..samples)
        .map(|_| {
            (
                random_rks(p, &mut rng, p.key_schedule.num_round_keys()),
                random_block(p, &mut rng),
            )
        })
        .collect();
    let mut rows = Vec::new();
    for r in 1..=max_rounds {
        let dp = bit_division_property_with(p, r, active, 50_000_000, opts).unwrap();
        let sums: Vec<Vec<bool>> = setups
            .iter()
            .map(|(rks, base)| exhaustive_sum(p, rks, r, active, base))
            .collect();
        for &b in &dp.balanced {
            for (s, sum) in sums.iter().enumerate() {
                assert!(
                    !sum[b],
                    "{}: {r} rounds, DP says output bit {b} balanced but sample {s} sums to 1 \
                     (carry {:?})",
                    p.name, opts.carry
                );
            }
        }
        let dependent: Vec<usize> = dp
            .balanced
            .iter()
            .chain(dp.unproven.iter())
            .copied()
            .collect();
        let always = dependent
            .iter()
            .filter(|&&b| sums.iter().all(|s| !s[b]))
            .count();
        rows.push((dp.balanced.len(), always, dependent.len()));
    }
    rows
}

fn carry_models() -> [CarryModel; 2] {
    [CarryModel::Majority, CarryModel::SharedXor]
}

fn opts_for(carry: CarryModel) -> DpOptions {
    DpOptions {
        carry,
        ..DpOptions::default()
    }
}

// ── (a) modular addition ────────────────────────────────────────────────

/// A single 8-bit addition: DP balanced is a subset of the true balanced
/// set, for a set of input families, under both carry decompositions.
#[test]
fn adder_alone_is_sound_exhaustively() {
    let p = speck_like(8, 3, 1, 2);
    // Each round contains one 8-bit addition after a rotation.
    for carry in carry_models() {
        for active in [
            vec![0usize, 1, 2, 3],
            vec![8, 9, 10, 11, 12, 13, 14, 15],
            vec![0, 1, 8, 9, 10],
        ] {
            let t = soundness_table(&p, 2, &active, &opts_for(carry), 8, 1);
            eprintln!("adder 8-bit {carry:?} active {active:?}: {t:?}");
        }
    }
}

/// Toy Speck with 8-bit words, rotations scaled from Speck32's (7, 2)
/// by `floor(r * 8 / 16)` = (3, 1) (this crate's convention for the control;
/// not a published variant): soundness at every round count r = 1..=8 for a
/// word-active, a bit-pair-active and an all-but-one-bit input set, under
/// both carry decompositions, by exhaustive summation over 8 (key,
/// constant) samples. Prints the completeness gap per round.
#[test]
fn speck8_toy_dp_balanced_is_subset_of_true_balanced() {
    let p = speck_like(8, 3, 1, 8);
    let sets: Vec<(&str, Vec<usize>)> = vec![
        ("word y active", (0..8).collect()),
        ("word x active", (8..16).collect()),
        ("all but bit 0", (1..16).collect()),
        ("all but bit 8", (0..16).filter(|&b| b != 8).collect()),
    ];
    for carry in carry_models() {
        for (name, act) in &sets {
            let t = soundness_table(&p, 8, act, &opts_for(carry), 8, 7);
            let line: Vec<String> = t
                .iter()
                .enumerate()
                .map(|(r, (d, a, n))| format!("r{}: dp {d} / true {a} / dep {n}", r + 1))
                .collect();
            eprintln!("Speck8-toy {carry:?} {name}: {}", line.join("; "));
        }
    }
}

/// ChaCha with 8-bit words (this crate's reduced-width convention): the
/// counter words 12 and 13 active (16 bits), 4 (constants) samples, rounds
/// 1..=5, soundness against exhaustive summation.
#[test]
fn chacha_w8_dp_balanced_is_subset_of_true_balanced() {
    let p = chacha::reduced_width(8, 5);
    let active: Vec<usize> = (12 * 8..14 * 8).collect();
    for carry in carry_models() {
        let t = soundness_table(&p, 5, &active, &opts_for(carry), 3, 11);
        let line: Vec<String> = t
            .iter()
            .enumerate()
            .map(|(r, (d, a, n))| format!("r{}: dp {d} / true {a} / dep {n}", r + 1))
            .collect();
        eprintln!(
            "ChaCha-w8 {carry:?} words 12,13 active: {}",
            line.join("; ")
        );
    }
}

/// Key variables in the netlist do not change the conventional result.
#[test]
fn conventional_result_is_the_same_with_key_variables() {
    let p = speck_like(8, 3, 1, 4);
    let act: Vec<usize> = (1..16).collect();
    for r in 1..=4 {
        let a = bit_division_property_with(&p, r, &act, 10_000_000, &DpOptions::default()).unwrap();
        let b = bit_division_property_with(
            &p,
            r,
            &act,
            10_000_000,
            &DpOptions {
                keys: KeyModel::Variables,
                ..DpOptions::default()
            },
        )
        .unwrap();
        assert_eq!(a.balanced, b.balanced, "round {r}");
    }
}

/// SHA-256 steps with the message words as unknown additive constants and
/// the Davies-Meyer feed-forward: soundness against exhaustive summation over
/// 12 active bits of the chaining value (word `a`, then word `e`), 3 random
/// (message, constant) samples, steps 1..=8.
#[test]
fn sha256_steps_dp_balanced_is_subset_of_true_balanced() {
    let p = sha256_compress::steps(8);
    for (name, active) in [
        ("word a low 12 bits", (0..12).collect::<Vec<usize>>()),
        ("word e low 12 bits", (128..140).collect::<Vec<usize>>()),
    ] {
        let t = soundness_table(&p, 8, &active, &DpOptions::default(), 3, 5);
        let line: Vec<String> = t
            .iter()
            .enumerate()
            .map(|(r, (d, a, n))| format!("s{}: dp {d} / true {a} / dep {n}", r + 1))
            .collect();
        eprintln!("SHA-256 {name}: {}", line.join("; "));
    }
}

// ── (b) three-subset division property without unknown subset ──────────

fn toy_opts() -> ThreeSubsetOptions {
    ThreeSubsetOptions {
        max_trails: 3_000,
        ..ThreeSubsetOptions::default()
    }
}

fn eval_poly(poly: &[Vec<KeyVar>], rks: &[Vec<u64>]) -> bool {
    poly.iter().fold(false, |acc, mono| {
        acc ^ mono
            .iter()
            .all(|kv| rks[kv.round_key][0] >> kv.bit & 1 == 1)
    })
}

/// Exactness check: for every output bit the exact key polynomial from
/// [`three_subset_dp`] evaluated at the actual round keys equals the
/// brute-force cube sum, for several keys, every output bit and both values
/// of the constant bit. Returns (bits checked, bits proven balanced, bits
/// unbalanced, bits unknown).
fn exactness(
    p: &Primitive,
    rounds: usize,
    active: &[usize],
    ones: &[usize],
    expand: bool,
    seed: u64,
) -> (usize, usize, usize, usize) {
    let mut rng = Rng(seed);
    let res = three_subset_dp(p, rounds, active, ones, &toy_opts()).unwrap();
    let mut base = random_block(p, &mut rng);
    for b in 0..p.block_bits {
        set_bit(&mut base, b, ones.contains(&b));
    }
    let (mut checked, mut bal, mut unb, mut unk) = (0, 0, 0, 0);
    for _ in 0..4 {
        let rks = if expand {
            let key: Vec<u8> = (0..p.key_bytes()).map(|_| rng.next() as u8).collect();
            expand_key(p, &key)
        } else {
            random_rks(p, &mut rng, p.key_schedule.num_round_keys())
        };
        let sum = exhaustive_sum(p, &rks, rounds, active, &base);
        checked = 0;
        bal = 0;
        unb = 0;
        unk = 0;
        for i in 0..p.block_bits {
            match &res.verdicts[i] {
                BitVerdict::Balanced { .. } => {
                    assert!(!sum[i], "{}: bit {i} claimed balanced, sum is 1", p.name);
                    bal += 1;
                }
                BitVerdict::Unbalanced { polynomial, .. } => {
                    assert_eq!(
                        eval_poly(polynomial, &rks),
                        sum[i],
                        "{} {rounds}r: polynomial of bit {i} disagrees with the cube sum",
                        p.name
                    );
                    unb += 1;
                }
                BitVerdict::Unknown | BitVerdict::Skipped => {
                    unk += 1;
                    continue;
                }
            }
            checked += 1;
        }
    }
    (checked, bal, unb, unk)
}

/// Simon-like toy with 8-bit words (rotations (1, 4, 2); the real Simon
/// rotation 8 is the identity on 8 bits): the exact polynomial equals the
/// exhaustive cube sum for r = 1..=5, all-but-one-bit active sets with the
/// constant bit in either half and equal to 0 or 1.
#[test]
fn three_subset_is_exact_on_simon_like_toy() {
    let p = simon_keyed(8, (1, 4, 2), 8);
    let mut unbalanced_seen = 0;
    let (mut unknown_seen, mut checked_total) = (0usize, 0usize);
    let sets: Vec<(Vec<usize>, Vec<usize>)> = vec![
        // (active, constant bits that are tried at 0 and at 1)
        ((0..16).filter(|&b| b != 0).collect(), vec![0]),
        ((0..16).filter(|&b| b != 8).collect(), vec![8]),
        ((0..7).collect(), vec![8]),
        ((8..15).collect(), vec![0]),
        ((0..10).collect(), vec![15]),
    ];
    for (act, cb) in sets {
        for ones in [vec![], cb.clone()] {
            let rmax = if act.len() > 12 { 8 } else { 5 };
            for r in 1..=rmax {
                let (n, bal, unb, unk) = exactness(&p, r, &act, &ones, false, 5 + r as u64);
                unbalanced_seen += unb;
                eprintln!(
                    "Simon-8 toy active {} bits const {:?}={} r={r}: {n} checked, {bal} balanced, \
                     {unb} unbalanced(exact), {unk} unknown",
                    act.len(),
                    cb,
                    ones.len()
                );
                unknown_seen += unk;
                checked_total += n;
            }
        }
    }
    eprintln!("checked {checked_total} bit verdicts, {unknown_seen} unknown (skipped)");
    assert!(checked_total > 0);
    assert!(
        unbalanced_seen > 0,
        "the control must exercise unbalanced bits"
    );
}

/// 4-bit S-box toy SPN (`toyspn` with the PRESENT S-box, 16-bit block, real
/// key schedule): exactness for r = 1..=3.
#[test]
fn three_subset_is_exact_on_sbox_toy_spn() {
    let p = toyspn::toyspn(&present_sbox(), 3);
    let mut unbalanced_seen = 0;
    let (mut unknown_seen, mut checked_total) = (0usize, 0usize);
    let sets: Vec<(Vec<usize>, Vec<usize>)> = vec![
        ((0..16).filter(|&b| b != 0).collect(), vec![0]),
        ((0..16).filter(|&b| b != 5).collect(), vec![5]),
        (vec![0, 1, 2], vec![15]),
        (vec![0, 5, 10], vec![3]),
        (vec![0, 4, 8, 12, 2], vec![7]),
    ];
    for (act, cb) in sets {
        for ones in [vec![], cb.clone()] {
            for r in 1..=3usize {
                let (n, bal, unb, unk) = exactness(&p, r, &act, &ones, true, 21 + r as u64);
                unbalanced_seen += unb;
                eprintln!(
                    "ToySpn active {} bits const {:?}={} r={r}: {n} checked, {bal} balanced, \
                     {unb} unbalanced(exact), {unk} unknown",
                    act.len(),
                    cb,
                    ones.len()
                );
                unknown_seen += unk;
                checked_total += n;
            }
        }
    }
    eprintln!("checked {checked_total} bit verdicts, {unknown_seen} unknown (skipped)");
    assert!(checked_total > 0);
    assert!(
        unbalanced_seen > 0,
        "the control must exercise unbalanced bits"
    );
}

/// Exactness also on the carry circuit: Speck-like toy with 8-bit words
/// (rotations (3, 1)), both carry decompositions, r = 1..=3.
#[test]
fn three_subset_is_exact_through_modular_addition() {
    let p = speck_like(8, 3, 1, 3);
    let mut unbalanced_seen = 0;
    for act in [
        (0..8).collect::<Vec<_>>(),
        (8..16).collect::<Vec<_>>(),
        (0..5).chain(8..13).collect::<Vec<_>>(),
    ] {
        for ones in [vec![], vec![15usize]] {
            if ones.iter().any(|o| act.contains(o)) {
                continue;
            }
            for carry in carry_models() {
                for r in 1..=3usize {
                    let res = three_subset_dp(
                        &p,
                        r,
                        &act,
                        &ones,
                        &ThreeSubsetOptions {
                            dp: opts_for(carry),
                            ..toy_opts()
                        },
                    )
                    .unwrap();
                    let mut rng = Rng(99 + r as u64);
                    let mut base = random_block(&p, &mut rng);
                    for b in 0..16 {
                        set_bit(&mut base, b, ones.contains(&b));
                    }
                    let mut unb = 0;
                    for _ in 0..4 {
                        let rks = random_rks(&p, &mut rng, 3);
                        let sum = exhaustive_sum(&p, &rks, r, &act, &base);
                        unb = 0;
                        for i in 0..16 {
                            match &res.verdicts[i] {
                                BitVerdict::Balanced { .. } => assert!(!sum[i]),
                                BitVerdict::Unbalanced { polynomial, .. } => {
                                    unb += 1;
                                    assert_eq!(eval_poly(polynomial, &rks), sum[i], "r{r} bit {i}")
                                }
                                BitVerdict::Unknown | BitVerdict::Skipped => {}
                            }
                        }
                    }
                    unbalanced_seen += unb;
                    eprintln!(
                        "Speck8 3SDP {carry:?} active {} const {:?} r={r}: {unb} exactly unbalanced \
                         bits, {} trails",
                        act.len(),
                        ones,
                        res.trails
                    );
                }
            }
        }
    }
    assert!(unbalanced_seen > 0);
}

/// Consistency between the two models on the toy: a bit the conventional
/// model proves balanced is never exactly unbalanced for any constant.
#[test]
fn conventional_balanced_is_never_exactly_unbalanced() {
    let p = simon_keyed(8, (1, 4, 2), 8);
    let act: Vec<usize> = (0..16).filter(|&b| b != 8).collect();
    for r in 1..=8usize {
        let conv = bit_division_property(&p, r, &act, 10_000_000).unwrap();
        let exact =
            three_subset_all_constants(&p, r, &act, &ThreeSubsetOptions::default()).unwrap();
        let all = balanced_for_all(&exact);
        eprintln!(
            "Simon-8 toy r={r}: conv balanced {}, 3SDP balanced(all constants) {}, unknown {:?}",
            conv.balanced.len(),
            all.len(),
            exact.iter().map(|e| e.unknown().len()).collect::<Vec<_>>()
        );
        for &b in &conv.balanced {
            for e in &exact {
                assert!(
                    !matches!(e.verdicts[b], BitVerdict::Unbalanced { .. }),
                    "conv balanced bit {b} exactly unbalanced at r={r}"
                );
            }
        }
    }
}

// ── Heavy runs (ignored; run manually, numbers reported) ───────────────

/// Result of the longest-integral search: the best round count, the family
/// that reached it and that family's balanced output bits.
struct Longest {
    rounds: usize,
    family: String,
    balanced: Vec<usize>,
}

fn longest_for(
    p: &Primitive,
    families: &[(String, Vec<usize>)],
    max_rounds: usize,
    budget: u64,
    opts: &DpOptions,
) -> Longest {
    let mut best = Longest {
        rounds: 0,
        family: String::new(),
        balanced: Vec::new(),
    };
    for (name, act) in families {
        let mut r = best.rounds + 1;
        while r <= max_rounds {
            match bit_division_property_with(p, r, act, budget, opts) {
                Ok(d) if !d.balanced.is_empty() => {
                    best = Longest {
                        rounds: r,
                        family: name.clone(),
                        balanced: d.balanced.clone(),
                    };
                    r += 1;
                }
                Ok(_) => break,
                Err(e) => {
                    eprintln!("  {name} r={r}: {e}");
                    break;
                }
            }
        }
    }
    best
}

/// Negative check at `r`: runs every family at exactly `r` rounds with the
/// same budget. Returns `(families with a balanced bit, families whose run
/// exceeded the budget and are therefore undecided)`. The first count being
/// 0 with the second also 0 means "no integral of `r` rounds in these
/// families" is decided, not merely unfound.
fn count_at(
    p: &Primitive,
    families: &[(String, Vec<usize>)],
    r: usize,
    budget: u64,
    opts: &DpOptions,
) -> (usize, usize) {
    let (mut found, mut undecided) = (0, 0);
    for (_, act) in families {
        match bit_division_property_with(p, r, act, budget, opts) {
            Ok(d) if !d.balanced.is_empty() => found += 1,
            Ok(_) => {}
            Err(_) => undecided += 1,
        }
    }
    (found, undecided)
}

/// Speck32/64 longest integral. Not `#[ignore]`d: about 1.3 s in release.
/// Asserted: 6 rounds, family "all but bit 5", balanced output set exactly
/// {16} (state bit 16 = bit 0 of word x), under both carry models. The negative check is
/// decided: at 7 rounds every one of the 34 families completes within the
/// 2,000,000 budget and none has a balanced bit.
#[test]
fn speck32_longest_integral() {
    let p = speck_like(16, 7, 2, 12);
    let mut fams: Vec<(String, Vec<usize>)> = vec![
        ("word y active".into(), (0..16).collect()),
        ("word x active".into(), (16..32).collect()),
    ];
    for c in 0..32 {
        fams.push((
            format!("all but bit {c}"),
            (0..32).filter(|&b| b != c).collect(),
        ));
    }
    for carry in carry_models() {
        let t = std::time::Instant::now();
        let l = longest_for(&p, &fams, 12, 2_000_000, &opts_for(carry));
        let neg = count_at(&p, &fams, l.rounds + 1, 2_000_000, &opts_for(carry));
        eprintln!(
            "Speck32 {carry:?}: longest {} rounds ({}: balanced {:?}), r+1 (found, undecided) {neg:?}, {:?}",
            l.rounds,
            l.family,
            l.balanced,
            t.elapsed()
        );
        assert_eq!(l.rounds, 6, "{carry:?}");
        assert_eq!(l.family, "all but bit 5", "{carry:?}");
        assert_eq!(l.balanced, vec![16], "{carry:?}");
        assert_eq!(neg, (0, 0), "{carry:?}: 7 rounds must be decided empty");
    }
}

/// ChaCha full width (word 12 active). Asserted: 2 rounds; 26 balanced bits
/// without feed-forward and 13 with. Negative check at 3 rounds, same
/// budget, on every family.
#[test]
fn chacha_longest_integral() {
    let p = chacha::chacha(8);
    let mut fams: Vec<(String, Vec<usize>)> = Vec::new();
    for j in 12..16 {
        fams.push((format!("word {j} active"), (j * 32..(j + 1) * 32).collect()));
    }
    fams.push(("bit 12*32 only".into(), vec![12 * 32]));
    let low13: Vec<usize> = (0..13).collect();
    let mut no_ff = low13.clone();
    no_ff.extend(488..501);
    for (ff, want) in [(false, no_ff), (true, low13)] {
        let o = DpOptions {
            feed_forward: ff,
            ..DpOptions::default()
        };
        let t = std::time::Instant::now();
        let l = longest_for(&p, &fams, 8, 1_000_000, &o);
        let neg = count_at(&p, &fams, l.rounds + 1, 1_000_000, &o);
        eprintln!(
            "ChaCha32 ff={ff}: longest {} rounds ({}: balanced {:?}), r+1 (found, undecided) {neg:?}, {:?}",
            l.rounds,
            l.family,
            l.balanced,
            t.elapsed()
        );
        assert_eq!(l.rounds, 2, "ff={ff}");
        assert_eq!(l.family, "word 12 active", "ff={ff}");
        assert_eq!(l.balanced, want, "ff={ff}");
        assert_eq!(l.balanced.len(), if ff { 13 } else { 26 }, "ff={ff}");
        assert_eq!(neg.0, 0, "ff={ff}: no family balanced at r+1");
    }
}

/// SHA-256 compression steps, one chaining word active. Asserted: 8 steps,
/// word 0 active, 8 balanced bits (reported figure; run with feed-forward
/// off and on). The negative check at 9 steps is decided: all 8 families
/// complete within the budget and none has a balanced bit.
#[test]
#[ignore = "heavy: SHA-256 steps"]
fn sha256_longest_integral() {
    let mut fams: Vec<(String, Vec<usize>)> = Vec::new();
    for j in 0..8 {
        fams.push((
            format!("chaining word {j} active"),
            (j * 32..(j + 1) * 32).collect(),
        ));
    }
    for ff in [false, true] {
        let o = DpOptions {
            feed_forward: ff,
            ..DpOptions::default()
        };
        let p = sha256_compress::steps(12);
        let t = std::time::Instant::now();
        let l = longest_for(&p, &fams, 12, 1_000_000, &o);
        let neg = count_at(&p, &fams, l.rounds + 1, 1_000_000, &o);
        eprintln!(
            "SHA-256 ff={ff}: longest {} steps ({}: balanced {:?}), r+1 (found, undecided) {neg:?}, {:?}",
            l.rounds,
            l.family,
            l.balanced,
            t.elapsed()
        );
        assert_eq!(l.rounds, 8, "ff={ff}");
        assert_eq!(l.family, "chaining word 0 active", "ff={ff}");
        assert_eq!(l.balanced, (224..232).collect::<Vec<_>>(), "ff={ff}");
        assert_eq!(neg.0, 0, "ff={ff}: no family balanced at r+1");
    }
}

// ── (c) SIMON32: 13 vs 14 ──────────────────────────────────────────────

/// Block-bit positions: the IR (and `simon_keyed`) numbers state word 0 =
/// `y` (bits 0..16, the register that is XORed with `f`) and word 1 = `x`
/// (bits 16..32, the register that enters `f`). After a round the old `x`
/// becomes word 0.
///
/// Against Todo-Morii (FSE 2016): their `L` (enters `f`) is our `x` and their
/// `R` is our `y`; their constant bit is the MSB of `L` (our block bit 31)
/// and their balanced bits after 14 rounds are bits {14, 7, 0} of `R`. Our
/// constant bit 16 with balanced {1, 8, 15} is that pattern rotated by +1 in
/// both halves, an inference and not a statement in the paper. Round counts
/// here are analysis-frame (paper headline minus the one free round).
fn simon32() -> Primitive {
    simon_keyed(16, (1, 8, 2), 16)
}

fn all_but(block: usize, c: usize) -> Vec<usize> {
    (0..block).filter(|&b| b != c).collect()
}

/// Conventional bit-based DP, every single-constant-bit input set, rounds
/// 12, 13 and 14. Reports where 13 is reached and whether 14 is. Trying all
/// 32 constant positions is this crate's own sweep; Todo-Morii test only
/// the MSB of the half that enters `f` (block bit 31 here), which is among
/// the positions reaching 13.
#[test]
#[ignore = "heavy: SIMON32, 32 positions"]
fn simon32_conventional_all_constant_positions() {
    let p = simon32();
    let mut best = vec![0usize; 32];
    for c in 0..32 {
        let act = all_but(32, c);
        let t = std::time::Instant::now();
        for r in 12..=15usize {
            let d = bit_division_property(&p, r, &act, 50_000_000).unwrap();
            if d.balanced.is_empty() {
                break;
            }
            best[c] = r;
            if r == 13 {
                eprintln!("  c={c} r=13 balanced bits {:?}", d.balanced);
            }
        }
        eprintln!(
            "SIMON32 conv const bit {c}: longest {} ({:?})",
            best[c],
            t.elapsed()
        );
    }
    eprintln!("SIMON32 conv longest per position: {best:?}");
    // Reported figure: 13 rounds at best, over the 32 single-constant
    // positions. Decided, not merely unfound: every run completes within the
    // 50,000,000 budget (`unwrap`), and no position has a balanced bit at 14.
    assert_eq!(best.iter().copied().max(), Some(13));
    assert!(best.iter().all(|&b| b <= 13), "{best:?}");
    // Per-position profile observed in this run: constant bits 0..16 (word
    // y) reach 12, constant bits 16..32 (word x) reach 13.
    let want: Vec<usize> = (0..32).map(|c| if c < 16 { 12 } else { 13 }).collect();
    assert_eq!(best, want);
}

/// Joint (whole-round-function) conventional division trails versus the
/// gate-level model, on a Simon-like toy with 6-bit words (12-bit block,
/// rotations (1, 3, 2)): the division trail table of the entire round
/// function (exact for the conventional model, no gate decomposition) is
/// computed from the ANF and iterated; the unit vectors it reaches are
/// compared with those the netlist (independent COPY branches, AND gates)
/// reaches. The netlist can only reach more.
#[test]
fn simon_gate_model_versus_joint_round_table() {
    let (n, rots) = (6usize, (1usize, 3usize, 2usize));
    let m = 2 * n;
    let mask = (1usize << n) - 1;
    let rotl = |v: usize, k: usize| ((v << k) | (v >> (n - k))) & mask;
    let round = |s: usize| -> usize {
        let (y, x) = (s & mask, s >> n);
        let f = (rotl(x, rots.0) & rotl(x, rots.1)) ^ rotl(x, rots.2);
        x | ((y ^ f) << n)
    };
    // Division trail table of the round function: dt[k][u].
    let size = 1usize << m;
    let mut dt = vec![vec![false; size]; size];
    for u in 0..size {
        let mut anf: Vec<u8> = (0..size).map(|s| u8::from((round(s) & u) == u)).collect();
        for i in 0..m {
            for s in 0..size {
                if s >> i & 1 == 1 {
                    anf[s] ^= anf[s ^ (1 << i)];
                }
            }
        }
        let mut cover: Vec<bool> = anf.iter().map(|&a| a == 1).collect();
        for i in 0..m {
            for k in 0..size {
                if k >> i & 1 == 0 && cover[k | (1 << i)] {
                    cover[k] = true;
                }
            }
        }
        for k in 0..size {
            dt[k][u] = cover[k];
        }
    }
    let p = simon_keyed(n, rots, 8);
    // `simon_keyed` requires byte words; the netlist does not evaluate, so
    // the codec is irrelevant here.
    let mut total_extra = 0;
    for c in [0usize, n, 3, n + 4] {
        let act = all_but(m, c);
        let mut k0 = 0usize;
        for &b in &act {
            k0 |= 1 << b;
        }
        let mut set = vec![false; size];
        set[k0] = true;
        for r in 1..=8usize {
            let mut next = vec![false; size];
            for k in 0..size {
                if set[k] {
                    for u in 0..size {
                        if dt[k][u] {
                            next[u] = true;
                        }
                    }
                }
            }
            set = next;
            let joint: Vec<usize> = (0..m).filter(|&i| set[1 << i]).collect();
            let g = bit_division_property(&p, r, &act, 50_000_000).unwrap();
            for &i in &joint {
                assert!(g.unproven.contains(&i), "joint reaches {i}, gates do not");
            }
            let extra = g.unproven.len() - joint.len();
            total_extra += extra;
            eprintln!(
                "Simon-6 toy const bit {c} r={r}: joint reaches {} unit vectors, gate model {} \
                 (extra {extra})",
                joint.len(),
                g.unproven.len()
            );
        }
    }
    eprintln!("total unit vectors only the gate model reaches: {total_extra}");
}

/// 3SDP-wo-U on SIMON32 (this crate's exact monomial-trail counting), with
/// a small enumeration cap so that the run is bounded: bits whose trail
/// count exceeds the cap are reported unknown. The 14-round figure is
/// consistent with Todo-Morii's three-subset headline of 15 (analysis frame
/// 14); Hao et al. (EUROCRYPT 2020) report no SIMON32 result of their own.
#[test]
#[ignore = "heavy: SIMON32 three-subset"]
fn simon32_three_subset() {
    let p = simon32();
    let opts = ThreeSubsetOptions {
        max_trails: 3_000,
        conflict_budget: 2_000_000,
        ..ThreeSubsetOptions::default()
    };
    for c in [16usize, 0] {
        let act = all_but(32, c);
        for r in 12..=15usize {
            let t = std::time::Instant::now();
            let res = three_subset_all_constants(&p, r, &act, &opts).unwrap();
            let all = balanced_for_all(&res);
            let kinds = |x: &ThreeSubsetResult| {
                let mut b = 0;
                let mut u = 0;
                let mut k = 0;
                for v in &x.verdicts {
                    match v {
                        BitVerdict::Balanced { .. } => b += 1,
                        BitVerdict::Unbalanced { .. } => u += 1,
                        BitVerdict::Unknown | BitVerdict::Skipped => k += 1,
                    }
                }
                (b, u, k)
            };
            eprintln!(
                "SIMON32 3SDP const bit {c} r={r}: balanced for all constants {} bits {:?}; per constant (balanced, exactly unbalanced, unknown): {:?}; trails {:?} ({:?})",
                all.len(),
                all,
                res.iter().map(kinds).collect::<Vec<_>>(),
                res.iter().map(|x| x.trails).collect::<Vec<_>>(),
                t.elapsed()
            );
            // Reported figure: constant bit 16, r = 14, the bits balanced for
            // all constants are exactly {1, 8, 15}; at r = 15 none is proven
            // (all 32 bits are Unknown under the trail cap, an undecided
            // outcome, not a proof of imbalance).
            if c == 16 && r == 14 {
                assert_eq!(all, vec![1, 8, 15]);
            }
            if c == 16 && r == 15 {
                assert!(all.is_empty());
                for x in &res {
                    assert!(x.verdicts.iter().all(|v| matches!(v, BitVerdict::Unknown)));
                }
            }
        }
    }
}

/// Targeted 3SDP-wo-U on SIMON32 at the output bits that the ground-truth
/// summation (10 random keys, see `simon32_true_cube_sums`) found balanced
/// at 13 and 14 rounds although the conventional model does not: state bits
/// 17, 24, 31 after 13 rounds (register 1, bits 1, 8, 15), which are bits
/// 1, 8, 15 of register 0 after round 14 (the Feistel swap copies them).
#[test]
#[ignore = "heavy: SIMON32 targeted three-subset"]
fn simon32_three_subset_targeted() {
    let p = simon32();
    let act = all_but(32, 16);
    let opts13 = ThreeSubsetOptions {
        max_trails: 2_000_000,
        max_blocking_literals: u64::MAX,
        conflict_budget: 200_000_000,
        only_outputs: &[17, 24, 31],
        ..ThreeSubsetOptions::default()
    };
    let opts14 = ThreeSubsetOptions {
        only_outputs: &[1, 8, 15],
        ..opts13
    };
    for (r, o) in [(13usize, opts13), (14, opts14)] {
        let t = std::time::Instant::now();
        let res = three_subset_all_constants(&p, r, &act, &o).unwrap();
        assert_eq!(res.len(), 2, "constant bit 16 takes both values 0 and 1");
        // Reported figure (r = 14: bits 1, 8, 15; r = 13: the same bits as
        // state bits 17, 24, 31): Balanced with 16 trails each, for both
        // values of the constant bit. Decided within budget: the run
        // completes with 16 trails, far below `max_trails`.
        let bits: [usize; 3] = if r == 14 { [1, 8, 15] } else { [17, 24, 31] };
        for (ci, x) in res.iter().enumerate() {
            for b in bits {
                assert_eq!(
                    x.verdicts[b],
                    BitVerdict::Balanced { trails: 16 },
                    "r={r} constant assignment {ci} bit {b}"
                );
            }
        }
        for (ci, x) in res.iter().enumerate() {
            let sel: Vec<(usize, &BitVerdict)> = x
                .verdicts
                .iter()
                .enumerate()
                .filter(|(_, v)| **v != BitVerdict::Skipped)
                .collect();
            eprintln!(
                "SIMON32 3SDP targeted r={r} constant assignment {ci}: {:?} ({:?})",
                sel.iter()
                    .map(|(i, v)| match v {
                        BitVerdict::Balanced { trails } =>
                            format!("bit {i}: balanced, {trails} trails"),
                        BitVerdict::Unbalanced { polynomial, trails } => {
                            format!(
                                "bit {i}: UNBALANCED ({} key monomials, {trails} trails)",
                                polynomial.len()
                            )
                        }
                        v => format!("bit {i}: {v:?}"),
                    })
                    .collect::<Vec<_>>(),
                t.elapsed()
            );
        }
    }
}

/// Native SIMON32 round function on the block `(reg1 << 16) | reg0` with
/// register 0 = `y`, register 1 = `x` (as `simon_keyed`): `(y, x) -> (x,
/// y ^ f(x) ^ k)`.
fn simon32_native_round(s: u32, k: u16) -> u32 {
    let (y, x) = ((s & 0xffff) as u16, (s >> 16) as u16);
    let f = (x.rotate_left(1) & x.rotate_left(8)) ^ x.rotate_left(2);
    (x as u32) | (((y ^ f ^ k) as u32) << 16)
}

/// Ground truth by summation over all 2^31 inputs: for 10 random
/// independent round-key sets and constant bit 16 (resp. 0) equal to 0, the
/// XOR over the cube (every bit but the constant one active) of the state
/// after `r` rounds, `r = 12..=16`; reports the output bits whose cube sum is
/// 0 for every key set. (A run with constant value 1 and two key sets gave
/// identical sums.) A key-independent distinguisher needs a bit balanced for
/// all keys, so this is evidence (10 keys), not a proof.
#[test]
#[ignore = "heavy: 2^31 evaluations per (position, constant, key)"]
fn simon32_true_cube_sums() {
    // The native round function agrees with the IR description.
    let p = simon32();
    let mut rng = Rng(1234);
    let rks = random_rks(&p, &mut rng, 16);
    for _ in 0..20 {
        let blk = p.block_codec.decode(&random_block(&p, &mut rng), 32);
        let mut s = u32::from_le_bytes([blk[0], blk[1], blk[2], blk[3]]);
        for (i, rk) in rks.iter().enumerate().take(13) {
            s = simon32_native_round(s, rk[0] as u16);
            let o = eval_rounds_with_keys(&p, &rks, &blk, i + 1);
            assert_eq!(s.to_le_bytes().to_vec(), o, "native vs IR, round {}", i + 1);
        }
    }
    // 10 random independent key sets, constant value 0, one pass over the
    // 2^31 inputs per constant position; a bit counts as balanced only if its
    // cube sum is 0 for every key set.
    for c in [16usize, 0] {
        let mut r2 = Rng(42 + c as u64);
        let keys: Vec<Vec<u16>> = (0..10)
            .map(|_| (0..16).map(|_| r2.next() as u16).collect())
            .collect();
        let t = std::time::Instant::now();
        let threads = 4u64;
        let total = 1u64 << 31;
        let handles: Vec<_> = (0..threads)
            .map(|th| {
                let keys = keys.clone();
                std::thread::spawn(move || {
                    let mut acc = vec![[0u32; 17]; keys.len()];
                    for v in total / threads * th..total / threads * (th + 1) {
                        let low = (v & ((1u64 << c) - 1)) as u32;
                        let high = (v >> c) as u32;
                        let s0 = low | (high << (c + 1));
                        for (ki, k) in keys.iter().enumerate() {
                            let mut s = s0;
                            for r in 1..=16usize {
                                s = simon32_native_round(s, k[r - 1]);
                                if r >= 12 {
                                    acc[ki][r] ^= s;
                                }
                            }
                        }
                    }
                    acc
                })
            })
            .collect();
        let mut acc = vec![[0u32; 17]; keys.len()];
        for h in handles {
            let a = h.join().unwrap();
            for (k, row) in a.iter().enumerate() {
                for r in 12..=16 {
                    acc[k][r] ^= row[r];
                }
            }
        }
        for r in 12..=16usize {
            let union = acc.iter().fold(0u32, |u, a| u | a[r]);
            eprintln!(
                "SIMON32 true cube sums, const bit {c}=0, {} keys, r={r}: balanced for all keys: {} bits, mask {:08x} ({:?})",
                keys.len(),
                (!union).count_ones(),
                !union,
                t.elapsed()
            );
            // Reported figure (10 keys: evidence, not a proof): for constant
            // bit 16, state bits 17, 24, 31 after 13 rounds and bits 1, 8,
            // 15 after 14 rounds have a zero cube sum for every key.
            if c == 16 && r == 13 {
                let m = 1u32 << 17 | 1 << 24 | 1 << 31;
                assert_eq!(!union & m, m, "r=13 mask {:08x}", !union);
            }
            if c == 16 && r == 14 {
                let m = 1u32 << 1 | 1 << 8 | 1 << 15;
                assert_eq!(!union & m, m, "r=14 mask {:08x}", !union);
            }
        }
    }
}

/// The memory cap maps to `Unknown`, never to `Balanced`, even when the
/// uncapped run finds many trails (and is exact).
#[test]
fn three_subset_blocking_literal_cap_gives_unknown() {
    let p = simon_keyed(8, (1, 4, 2), 8);
    let act: Vec<usize> = (0..16).filter(|&b| b != 0).collect();
    let full = three_subset_dp(&p, 8, &act, &[], &toy_opts()).unwrap();
    assert!(full.trails > 1, "toy must need several trails");
    let capped = three_subset_dp(
        &p,
        8,
        &act,
        &[],
        &ThreeSubsetOptions {
            max_blocking_literals: 1,
            ..toy_opts()
        },
    )
    .unwrap();
    let mut seen_unknown = 0;
    for (i, v) in capped.verdicts.iter().enumerate() {
        match (&full.verdicts[i], v) {
            (BitVerdict::Balanced { trails }, BitVerdict::Balanced { .. }) => {
                assert_eq!(*trails, 0, "bit {i}: capped Balanced needs zero trails")
            }
            (_, BitVerdict::Unknown) => seen_unknown += 1,
            (a, b) => assert_eq!(a, b, "bit {i}"),
        }
    }
    assert!(seen_unknown > 0, "the cap must produce Unknown verdicts");
}

#[test]
fn three_subset_rejects_empty_active_set() {
    let p = simon_keyed(8, (1, 4, 2), 8);
    assert!(three_subset_dp(&p, 2, &[], &[], &toy_opts()).is_err());
}
