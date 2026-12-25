//! Controls for the pattern-split trail search. No published figure is
//! asserted: the AES values for 1 to 3 rounds are fixed by the word-level
//! bound (weight `>= 6 * active`) meeting a trail that is re-checked by an
//! evaluator written here from FIPS 197, and the small-scale values come from
//! the independent dynamic program of `weighted_tests.rs`.

use super::*;
use crate::cryptanalysis::sym_ir::primitives::aes128;
use crate::cryptanalysis::sym_techniques::trails::weighted::tests::dp_small_scale;
use crate::cryptanalysis::sym_techniques::trails::Direction;

// ── Independent AES evaluator (FIPS 197; shares nothing with the model) ──

fn gf_mul(mut a: u8, mut b: u8) -> u8 {
    let mut p = 0u8;
    while b != 0 {
        if b & 1 == 1 {
            p ^= a;
        }
        let hi = a & 0x80 != 0;
        a <<= 1;
        if hi {
            a ^= 0x1b;
        }
        b >>= 1;
    }
    p
}

/// The AES S-box from its definition: inversion in GF(2^8), then the affine
/// map `b_i ^ b_{i+4} ^ b_{i+5} ^ b_{i+6} ^ b_{i+7} ^ c_i`, `c = 0x63`.
fn spec_sbox() -> [u8; 256] {
    let mut s = [0u8; 256];
    for x in 0..=255u8 {
        let inv = (1..=255u8).find(|&y| gf_mul(x, y) == 1).unwrap_or(0);
        let mut v = 0u8;
        for i in 0..8 {
            let bit = (inv >> i)
                ^ (inv >> ((i + 4) % 8))
                ^ (inv >> ((i + 5) % 8))
                ^ (inv >> ((i + 6) % 8))
                ^ (inv >> ((i + 7) % 8))
                ^ (0x63 >> i);
            v |= (bit & 1) << i;
        }
        s[x as usize] = v;
    }
    s
}

fn spec_ddt(s: &[u8; 256]) -> Vec<[u16; 256]> {
    let mut d = vec![[0u16; 256]; 256];
    for a in 0..256usize {
        for x in 0..256usize {
            d[a][(s[x] ^ s[x ^ a]) as usize] += 1;
        }
    }
    d
}

/// ShiftRows then MixColumns on a state in FIPS order (byte `4c + r`).
fn spec_sr_mc(st: [u8; 16]) -> [u8; 16] {
    let mut sr = [0u8; 16];
    for c in 0..4 {
        for r in 0..4 {
            sr[4 * c + r] = st[4 * ((c + r) % 4) + r];
        }
    }
    let mut out = [0u8; 16];
    for c in 0..4 {
        let a = &sr[4 * c..4 * c + 4];
        out[4 * c] = gf_mul(2, a[0]) ^ gf_mul(3, a[1]) ^ a[2] ^ a[3];
        out[4 * c + 1] = a[0] ^ gf_mul(2, a[1]) ^ gf_mul(3, a[2]) ^ a[3];
        out[4 * c + 2] = a[0] ^ a[1] ^ gf_mul(2, a[2]) ^ gf_mul(3, a[3]);
        out[4 * c + 3] = gf_mul(3, a[0]) ^ a[1] ^ a[2] ^ gf_mul(2, a[3]);
    }
    out
}

fn bytes(v: u128) -> [u8; 16] {
    v.to_le_bytes()
}

fn hex(b: &[u8; 16]) -> String {
    b.iter().map(|x| format!("{x:02x}")).collect()
}

/// Check an AES differential trail given as per-round (SubBytes input,
/// SubBytes output) differences: every active transition has a non-zero DDT
/// entry, inactive bytes stay inactive, consecutive rounds are linked by
/// ShiftRows and MixColumns exactly. Returns the weight (sum of
/// `8 - log2 DDT`, which is an integer for this S-box) and the per-round
/// lists of `(byte, weight)`.
fn evaluate_aes_trail(inputs: &[u128], outputs: &[u128]) -> (u32, Vec<Vec<(usize, u32)>>) {
    let s = spec_sbox();
    assert_eq!((s[0], s[1], s[0x53]), (0x63, 0x7c, 0xed), "FIPS 197 values");
    let ddt = spec_ddt(&s);
    assert_eq!(inputs.len(), outputs.len());
    assert!(inputs[0] != 0, "first-round input difference is non-zero");
    let mut total = 0u32;
    let mut per_round = Vec::new();
    for r in 0..inputs.len() {
        let (x, y) = (bytes(inputs[r]), bytes(outputs[r]));
        if r > 0 {
            assert_eq!(x, spec_sr_mc(bytes(outputs[r - 1])), "linear layer {r}");
        }
        let mut ws = Vec::new();
        for i in 0..16 {
            if x[i] == 0 {
                assert_eq!(y[i], 0, "inactive S-box with non-zero output");
                continue;
            }
            let n = ddt[x[i] as usize][y[i] as usize];
            assert!(n > 0, "impossible transition {:02x}->{:02x}", x[i], y[i]);
            assert!(n.is_power_of_two());
            let w = 8 - n.trailing_zeros();
            total += w;
            ws.push((i, w));
        }
        per_round.push(ws);
    }
    (total, per_round)
}

fn print_trail(t: &ConcreteTrail) -> u32 {
    let (w, per) = evaluate_aes_trail(&t.inputs, &t.outputs);
    for (r, ws) in per.iter().enumerate() {
        eprintln!(
            "  round {}: SB in {}  SB out {}  active {} weights {:?}",
            r + 1,
            hex(&bytes(t.inputs[r])),
            hex(&bytes(t.outputs[r])),
            ws.len(),
            ws
        );
    }
    eprintln!("  evaluator weight {w}");
    w
}

#[test]
fn evaluator_rejects_wrong_trails() {
    // A one-round trail 01 -> S-box DDT row of 01: take a valid output, then
    // break it.
    let s = spec_sbox();
    let good = u128::from(s[0] ^ s[1]);
    let (w, _) = evaluate_aes_trail(&[1], &[good]);
    assert!(w == 6 || w == 7);
    let ddt = spec_ddt(&s);
    let bad = (1..256usize).find(|&b| ddt[1][b] == 0).unwrap() as u128;
    assert!(std::panic::catch_unwind(|| evaluate_aes_trail(&[1], &[bad])).is_err());
    // A two-round trail whose second input is not SR/MC of the first output.
    assert!(std::panic::catch_unwind(|| evaluate_aes_trail(&[1, 1], &[good, good])).is_err());
    // DDT shape used in the module docs: entries 0, 2, 4 with one 4 per row.
    for row in ddt.iter().skip(1) {
        assert!(row.iter().all(|&n| n == 0 || n == 2 || n == 4));
        assert_eq!(row.iter().filter(|&&n| n == 4).count(), 1);
    }
    // One 4 per non-zero column as well, although the DDT is not symmetric.
    for col in 1..256 {
        assert_eq!(ddt.iter().filter(|row| row[col] == 4).count(), 1);
    }
    assert!((0..256).any(|a| (0..256).any(|b| ddt[a][b] != ddt[b][a])));
}

// ── Symmetries ──────────────────────────────────────────────────────────

fn aes_model(rounds: usize) -> TrailModel {
    TrailModel::from_primitive(&aes128::aes128(), rounds, Direction::Differential).unwrap()
}

#[test]
fn aes_grid_symmetries_are_verified_and_wrong_ones_rejected() {
    let m = aes_model(4);
    let g = grid_symmetries(&m, 4, 4);
    assert_eq!(g.len(), 16);
    assert!(g.iter().all(|s| verify_symmetry(&m, s)));
    // The row rotation needs a column offset that moves by one per layer.
    let col = |s: &WordSymmetry, l: usize| s.perms[l][0] / 4;
    let row = |s: &WordSymmetry| s.perms[0][0] % 4;
    for s in &g {
        let d = (col(s, 1) + 4 - col(s, 0)) % 4;
        for l in 1..4 {
            assert_eq!((col(s, l) + 4 - col(s, l - 1)) % 4, d);
        }
        if row(s) == 0 {
            assert_eq!(d, 0);
        } else {
            assert_ne!(
                d, 0,
                "a row rotation with a fixed column offset is not a symmetry"
            );
        }
    }
    // Rejected: the row rotation alone, a row transposition, a column
    // transposition.
    let same = |f: &dyn Fn(usize, usize) -> (usize, usize)| WordSymmetry {
        perms: vec![
            (0..16)
                .map(|w| {
                    let (r, c) = f(w % 4, w / 4);
                    4 * c + r
                })
                .collect();
            4
        ],
    };
    assert!(verify_symmetry(&m, &same(&|r, c| (r, (c + 1) % 4))));
    assert!(!verify_symmetry(&m, &same(&|r, c| ((r + 1) % 4, c))));
    assert!(!verify_symmetry(&m, &same(&|r, c| ([1, 0, 2, 3][r], c))));
    assert!(!verify_symmetry(&m, &same(&|r, c| (r, [1, 0, 2, 3][c]))));
    assert!(!verify_symmetry(&m, &WordSymmetry { perms: vec![] }));
}

/// A verified symmetry maps real trails to real trails of the same weight:
/// checked on the trail the 3-round search returns, with the evaluator.
#[test]
fn aes_symmetry_images_of_a_trail_are_trails() {
    let m = aes_model(3);
    let g = grid_symmetries(&m, 4, 4);
    let o = pattern_split_search(&m, &g, &SplitBudget::default()).unwrap();
    let (t, w, _) = o.best.unwrap();
    let image = |v: u128, perm: &[usize]| -> u128 {
        let b = bytes(v);
        let mut o = [0u8; 16];
        for i in 0..16 {
            o[perm[i]] = b[i];
        }
        u128::from_le_bytes(o)
    };
    for s in &g {
        let xi: Vec<u128> = (0..3).map(|l| image(t.inputs[l], &s.perms[l])).collect();
        let yo: Vec<u128> = (0..3).map(|l| image(t.outputs[l], &s.perms[l])).collect();
        assert_eq!(evaluate_aes_trail(&xi, &yo).0, w);
    }
}

// ── Pattern enumeration ─────────────────────────────────────────────────

/// Independent enumeration from the AES rule: per MixColumns column (after
/// ShiftRows) active inputs + active outputs is 0 or at least 5; pruning by
/// the running count only.
fn aes_patterns_direct(rounds: usize, max_active: u32) -> Vec<Pattern> {
    fn rec(cur: &mut Pattern, rounds: usize, left: u32, out: &mut Vec<Pattern>) {
        if cur.len() == rounds {
            out.push(cur.clone());
            return;
        }
        let p = *cur.last().unwrap();
        // Column c of MixColumns takes byte (r, c + r) for each row r.
        let ins: Vec<u32> = (0..4)
            .map(|c| {
                (0..4)
                    .filter(|&r| p >> (4 * ((c + r) % 4) + r) & 1 == 1)
                    .count() as u32
            })
            .collect();
        let need = (rounds - cur.len() - 1) as u32;
        let mut qs = vec![0u32];
        for (c, &a) in ins.iter().enumerate() {
            let mut next = Vec::new();
            for &q in &qs {
                for m in 0..16u32 {
                    let b = m.count_ones();
                    let ok = if a == 0 { b == 0 } else { a + b >= 5 };
                    let q2 = q | m << (4 * c);
                    if ok && q2.count_ones() + need <= left {
                        next.push(q2);
                    }
                }
            }
            qs = next;
        }
        for q in qs {
            cur.push(q);
            rec(cur, rounds, left - q.count_ones(), out);
            cur.pop();
        }
    }
    let mut out = Vec::new();
    for p in 1..1u32 << 16 {
        let need = rounds as u32 - 1;
        if p.count_ones() + need <= max_active {
            rec(&mut vec![p], rounds, max_active - p.count_ones(), &mut out);
        }
    }
    out.sort();
    out
}

fn enumeration_control(rounds: usize, max_active: u32) -> (usize, usize) {
    let m = aes_model(rounds);
    let (mut pats, _) = enumerate_patterns(&m, max_active, 10_000_000).unwrap();
    pats.sort();
    let direct = aes_patterns_direct(rounds, max_active);
    assert_eq!(pats, direct, "{rounds} rounds, at most {max_active} active");
    let g = grid_symmetries(&m, 4, 4);
    let reps = orbit_representatives(&pats, &g);
    assert_eq!(reps.iter().map(|r| r.1).sum::<usize>(), pats.len());
    // The pattern set is closed under every symmetry, and orbits have at
    // most 16 elements.
    let set: std::collections::HashSet<&Pattern> = pats.iter().collect();
    assert!(pats
        .iter()
        .all(|p| g.iter().all(|s| set.contains(&s.apply(p)))));
    assert!(reps.iter().all(|r| r.1 <= 16 && 16 % r.1 == 0));
    (pats.len(), reps.len())
}

#[test]
fn aes_pattern_enumeration_matches_direct_rule() {
    for (rounds, amax, min) in [(1, 2, 1), (2, 6, 5), (3, 10, 9)] {
        let (_, ma) = enumerate_patterns(&aes_model(rounds), amax, 10_000_000).unwrap();
        assert_eq!(ma, min);
        let (raw, reps) = enumeration_control(rounds, amax);
        eprintln!("AES {rounds}r, <= {amax} active: {raw} patterns, {reps} classes");
        assert!(raw > 0);
    }
}

// ── Optimum controls ────────────────────────────────────────────────────

fn report(name: &str, o: &SplitOutcome) {
    eprintln!(
        "{name}: optimal {} lower bound {} best {:?} min active {} symmetries {} calls {} conflicts {} wall {:?}",
        o.optimal,
        o.lower_bound_scaled,
        o.best.as_ref().map(|b| b.1),
        o.min_active,
        o.symmetries,
        o.solver_calls,
        o.conflicts,
        o.wall
    );
    for l in &o.levels {
        eprintln!(
            "  level {}: A <= {}, {} patterns, {} classes: SAT {} UNSAT {} Unknown {} skipped {}, {} conflicts, {:?}",
            l.bound, l.max_active, l.patterns, l.classes, l.sat, l.unsat, l.unknown, l.skipped,
            l.conflicts, l.wall
        );
    }
}

fn aes_control(rounds: usize, expect: u32, active: u32) {
    let m = aes_model(rounds);
    let g = grid_symmetries(&m, 4, 4);
    let o = pattern_split_search(&m, &g, &SplitBudget::default()).unwrap();
    report(&format!("AES-128 {rounds}r differential"), &o);
    assert!(o.optimal && o.exact && o.scale == 1);
    assert!(o.open.is_empty());
    assert_eq!(o.lower_bound_scaled, expect);
    assert_eq!(o.min_active, active);
    let (t, w, p) = o.best.unwrap();
    assert_eq!(w, expect);
    assert_eq!(print_trail(&t), expect);
    assert_eq!(pattern_active(&p), active);
    // The optimum equals the word-level bound, so it is optimal whatever the
    // SAT answers of other patterns were.
    assert_eq!(expect, 6 * active);
}

#[test]
fn aes_one_round_pattern_split_is_exactly_6() {
    aes_control(1, 6, 1);
}

#[test]
fn aes_two_round_pattern_split_is_exactly_30() {
    aes_control(2, 30, 5);
}

#[test]
fn aes_three_round_pattern_split_is_exactly_54() {
    aes_control(3, 54, 9);
}

fn small_scale_split(nr: usize, dir: Direction, with_syms: bool) -> SplitOutcome {
    let m = TrailModel::from_primitive(&aes128::small_scale(nr), nr, dir).unwrap();
    let g = if with_syms {
        let g = grid_symmetries(&m, 2, 2);
        assert_eq!(g.len(), 4, "SR(n,2,2,4) grid symmetries");
        g
    } else {
        Vec::new()
    };
    let o = pattern_split_search(&m, &g, &SplitBudget::default()).unwrap();
    report(
        &format!("SR({nr},2,2,4) {dir:?} symmetries {with_syms}"),
        &o,
    );
    o
}

fn small_scale_control(nr: usize, dir: Direction) -> u32 {
    let o = small_scale_split(nr, dir, true);
    assert!(o.optimal && o.open.is_empty());
    let dp = dp_small_scale(nr, dir, o.scale);
    assert_eq!(o.lower_bound_scaled, dp, "SR({nr},2,2,4) {dir:?}");
    assert_eq!(o.best.as_ref().unwrap().1, dp);
    // Symmetry reduction does not change the answer.
    let plain = small_scale_split(nr, dir, false);
    assert!(plain.optimal);
    assert_eq!(plain.lower_bound_scaled, dp);
    dp
}

#[test]
fn small_scale_differential_matches_dp() {
    for nr in 1..=3 {
        small_scale_control(nr, Direction::Differential);
    }
}

#[test]
fn small_scale_linear_matches_dp() {
    for nr in 1..=3 {
        small_scale_control(nr, Direction::Linear);
    }
}

#[test]
fn small_scale_four_rounds_differential_is_18() {
    assert_eq!(small_scale_control(4, Direction::Differential), 18);
}

#[test]
fn small_scale_deeper_rounds_match_dp() {
    for nr in 5..=6 {
        small_scale_control(nr, Direction::Differential);
        small_scale_control(nr, Direction::Linear);
    }
}

/// With a query budget of zero conflicts nothing can be proven: the search
/// must report a lower bound and open patterns, never optimality.
#[test]
fn unknown_answers_never_give_optimality() {
    let m =
        TrailModel::from_primitive(&aes128::small_scale(4), 4, Direction::Differential).unwrap();
    let o = pattern_split_search(
        &m,
        &[],
        &SplitBudget {
            conflicts_per_query: 0,
            ..Default::default()
        },
    )
    .unwrap();
    assert!(!o.optimal);
    assert!(!o.open.is_empty());
    assert!(o.best.is_none());
    assert_eq!(o.lower_bound_scaled, o.levels.last().unwrap().bound);
}

/// SR(5,2,2,4) differential has optimum 22 above the word-level bound 20, so
/// the staircase proves levels 20 and 21 UNSAT. With `max_level = 21` it
/// stops there with the proven bound 22 and no SAT answer from the staircase;
/// the trail comes from the fallback upper-bound pass. Reaching the proven
/// bound there is an optimality certificate.
#[test]
fn fallback_reaching_the_proven_bound_is_optimal() {
    let m =
        TrailModel::from_primitive(&aes128::small_scale(5), 5, Direction::Differential).unwrap();
    let g = grid_symmetries(&m, 2, 2);
    let run = |max_level| {
        pattern_split_search(
            &m,
            &g,
            &SplitBudget {
                max_level: Some(max_level),
                ..Default::default()
            },
        )
        .unwrap()
    };
    let o = run(21);
    report("SR(5,2,2,4) differential, max_level 21 (fallback)", &o);
    // The staircase ran, answered only UNSAT, and was stopped by max_level.
    assert_eq!(o.levels.len(), 2);
    assert!(o
        .levels
        .iter()
        .all(|l| l.sat == 0 && l.unknown == 0 && l.unsat > 0));
    assert_eq!(o.lower_bound_scaled, 22);
    // So `best` is from the fallback, at exactly the proven bound.
    let (_, w, _) = o.best.as_ref().unwrap();
    assert_eq!(*w, 22);
    assert!(o.optimal);
    assert!(o.open.is_empty());
    // One level earlier the bound 21 is not reached by any trail: not optimal,
    // and the fallback trail (if any) is above the bound.
    let o = run(20);
    assert_eq!(o.lower_bound_scaled, 21);
    assert!(o.best.as_ref().is_none_or(|b| b.1 > 21));
    assert!(!o.optimal);
}

// ── AES-128, 4 rounds ───────────────────────────────────────────────────

/// `R3C_CENSUS=1` also queries the remaining classes of the final level
/// (statistics only); `R3C_WALL_S=<seconds>` caps the search wall time.
#[test]
#[ignore = "AES 4 rounds: pattern enumeration up to 25 active S-boxes and the staircase; numbers reported"]
fn aes_four_round_pattern_split_report() {
    let m = aes_model(4);
    let g = grid_symmetries(&m, 4, 4);
    let t = std::time::Instant::now();
    let (pats, min_active) = enumerate_patterns(&m, 25, 10_000_000).unwrap();
    let reps = orbit_representatives(&pats, &g);
    eprintln!(
        "AES 4r: min active {min_active}; {} patterns with <= 25 active, {} classes under {} symmetries ({:?})",
        pats.len(),
        reps.len(),
        g.len(),
        t.elapsed()
    );
    let mut by_counts: std::collections::BTreeMap<Vec<u32>, (usize, usize)> = Default::default();
    for (p, size) in &reps {
        let e = by_counts
            .entry(p.iter().map(|x| x.count_ones()).collect())
            .or_default();
        e.0 += 1;
        e.1 += size;
    }
    for (k, (c, n)) in &by_counts {
        eprintln!("  per-round active {k:?}: {n} patterns, {c} classes");
    }
    let t = std::time::Instant::now();
    let (raw, classes) = enumeration_control(4, 25);
    eprintln!(
        "  direct-rule enumeration agrees: {raw} patterns, {classes} classes ({:?})",
        t.elapsed()
    );
    assert_eq!((raw, classes), (pats.len(), reps.len()));
    assert_eq!(min_active, 25);
    assert!(pats.iter().all(|p| pattern_active(p) == 25));
    assert!(reps.iter().all(|r| r.1 == 16));
    let o = pattern_split_search(
        &m,
        &g,
        &SplitBudget {
            conflicts_per_query: 2_000_000,
            exhaust_final_level: std::env::var("R3C_CENSUS").is_ok(),
            max_wall: std::env::var("R3C_WALL_S")
                .ok()
                .and_then(|s| s.parse().ok())
                .map(std::time::Duration::from_secs),
            ..Default::default()
        },
    )
    .unwrap();
    report("AES-128 4r differential", &o);
    let mut sat_by: std::collections::BTreeMap<Vec<u32>, usize> = Default::default();
    for p in o.levels.iter().flat_map(|l| &l.sat_classes) {
        *sat_by
            .entry(p.iter().map(|x| x.count_ones()).collect())
            .or_default() += 1;
    }
    eprintln!("SAT classes by per-round active counts: {sat_by:?}");
    if let Some((t, w, p)) = &o.best {
        eprintln!(
            "best trail: weight {w}, per-round active {:?}",
            p.iter().map(|x| x.count_ones()).collect::<Vec<_>>()
        );
        assert_eq!(print_trail(t), *w);
        assert!(pattern_active(p) * 6 <= *w);
    }
    for (p, a) in &o.open {
        eprintln!("open pattern ({a} active): {p:04x?}");
    }
    assert!(o.lower_bound_scaled >= 150);
    assert_eq!(
        o.optimal,
        o.best.as_ref().map(|b| b.1) == Some(o.lower_bound_scaled)
    );
}

/// Cheap witness for the AES-128 4-round differential optimum of weight 150
/// (the ignored `aes_four_round_pattern_split_report` derives the optimality
/// by full enumeration). Builds the concrete trail of pattern `4,1,4,16` with
/// the module's own single-pattern query, re-checks it with the independent
/// FIPS 197 evaluator, and asserts the wide-trail bound `25 * 6 == 150`
/// (at least 25 active S-boxes in four rounds, Daemen-Rijmen; the AES S-box
/// has maximal differential probability 2^-6). No staircase and no other
/// pattern class is queried.
#[test]
fn aes_four_round_weight_150_trail_witness() {
    let m = aes_model(4);
    let (pats, min_active) = enumerate_patterns(&m, 25, 10_000_000).unwrap();
    assert_eq!(min_active, 25);
    let wanted = [4u32, 1, 4, 16];
    let cands: Vec<&Pattern> = pats
        .iter()
        .filter(|p| p.iter().map(|x| x.count_ones()).collect::<Vec<_>>() == wanted)
        .collect();
    // 16 patterns of this shape, one orbit under the 16 grid symmetries.
    assert_eq!(cands.len(), 16);
    let p = cands[0];
    assert_eq!(pattern_active(p), 25);
    let sboxes = stage_sboxes(&m, None).unwrap();
    let inst = build_inst(&m, &sboxes, p, XorMode::Split);
    let mut effort = Effort {
        calls: 0,
        conflicts: 0,
        deadline: None,
    };
    let Answer::Sat(trail, scaled) = solve_inst(&m, &sboxes, &inst, 150, 2_000_000, &mut effort)
    else {
        panic!("pattern 4,1,4,16 has no trail of scaled weight 150");
    };
    assert_eq!(effort.calls, 1);
    assert_eq!(scaled, 150);
    assert_eq!(trail.inputs.len(), 4);
    // Independent evaluator: valid 4-round trail (linear layers link the
    // rounds, every active transition has a non-zero DDT entry).
    let (w, per_round) = evaluate_aes_trail(&trail.inputs, &trail.outputs);
    assert_eq!(w, 150);
    assert_eq!(trail.weight, 150.0);
    assert_eq!(
        per_round.iter().map(Vec::len).collect::<Vec<_>>(),
        vec![4, 1, 4, 16]
    );
    // Each active S-box transition has DDT entry 4, i.e. probability 2^-6.
    let ddt = spec_ddt(&spec_sbox());
    let mut active = 0u32;
    for (r, ws) in per_round.iter().enumerate() {
        let (x, y) = (bytes(trail.inputs[r]), bytes(trail.outputs[r]));
        for &(i, wt) in ws {
            assert_eq!(wt, 6, "round {r} byte {i}");
            assert_eq!(ddt[x[i] as usize][y[i] as usize], 4);
            active += 1;
        }
    }
    assert_eq!(active, 25);
    // Wide-trail lower bound: 25 active S-boxes of weight at least 6.
    let max_dp_weight = 8 - spec_ddt(&spec_sbox())
        .iter()
        .skip(1)
        .flat_map(|row| row.iter().copied())
        .max()
        .unwrap()
        .trailing_zeros();
    assert_eq!(max_dp_weight, 6);
    assert_eq!(25 * 6, 150);
    assert_eq!(min_active * max_dp_weight, w);
}
