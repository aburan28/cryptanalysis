//! Controls for the weighted SAT trail search. Every control is an internal
//! cross-check (an independent dynamic program or the round-1 value engine);
//! no published figure is asserted.

use super::*;
use crate::cryptanalysis::aes::reduced::SBOX;
use crate::cryptanalysis::aes::small_scale::{gf16_mul, SBOX4};
use crate::cryptanalysis::sbox::Sbox;
use crate::cryptanalysis::sym_ir::primitives::{aes128, present80, toyspn};
use crate::cryptanalysis::sym_techniques::trails::sbox_cnf::SboxCnf;
use crate::cryptanalysis::sym_techniques::trails::{best_concrete_trail, Direction};

fn aes_sbox() -> Sbox {
    Sbox::new(8, 8, SBOX.iter().map(|&v| u32::from(v)).collect()).unwrap()
}

fn sbox4() -> Sbox {
    Sbox::new(4, 4, SBOX4.iter().map(|&v| u32::from(v)).collect()).unwrap()
}

fn serpent_s0() -> Sbox {
    Sbox::new(
        4,
        4,
        vec![3, 8, 15, 1, 10, 6, 5, 11, 14, 13, 4, 2, 7, 0, 9, 12],
    )
    .unwrap()
}

#[test]
fn sbox_cnf_covers_are_consistent_4bit() {
    for sb in [sbox4(), serpent_s0()] {
        for dir in [Direction::Differential, Direction::Linear] {
            let c = SboxCnf::build(&sb, dir, None).unwrap();
            assert!(c.cover_is_consistent());
            eprintln!(
                "4-bit {dir:?}: scale {} exact {} classes {:?} support clauses {} total {}",
                c.scale,
                c.exact,
                c.classes,
                c.support.len(),
                c.clause_count()
            );
        }
    }
}

#[test]
fn sbox_cnf_aes_8bit_sizes_and_consistency() {
    let sb = aes_sbox();
    for dir in [Direction::Differential, Direction::Linear] {
        let t = std::time::Instant::now();
        let c = SboxCnf::build(&sb, dir, None).unwrap();
        assert!(c.cover_is_consistent());
        eprintln!(
            "AES 8-bit {dir:?}: scale {} exact {} max rounding err {:.4} classes {:?} support clauses {} class clauses {:?} total clauses {} ({:?})",
            c.scale,
            c.exact,
            c.max_rounding_error,
            c.classes,
            c.support.len(),
            c.class_cubes.iter().map(Vec::len).collect::<Vec<_>>(),
            c.clause_count(),
            t.elapsed()
        );
        if dir == Direction::Differential {
            // DDT entries 2 and 4 give weights 7 and 6 at scale 1.
            assert_eq!(c.scale, 1);
            assert!(c.exact);
            assert_eq!(c.classes, vec![6, 7]);
        }
    }
}

// ── Independent dynamic program for SR(nr, 2, 2, 4) ─────────────────────

/// State linear layer of small-scale AES between two S-box layers
/// (ShiftRows then MixColumns), written from the cell description, not the
/// IR matrices. Cell `c` is nibble `c` of the 16-bit value; cell `2*col+row`.
fn sr_mc(x: u16) -> u16 {
    let mut c: Vec<u8> = (0..4).map(|i| ((x >> (4 * i)) & 15) as u8).collect();
    c.swap(1, 3);
    let mut out = [0u8; 4];
    for col in 0..2 {
        let (c0, c1) = (c[2 * col], c[2 * col + 1]);
        out[2 * col] = gf16_mul(3, c0) ^ gf16_mul(2, c1);
        out[2 * col + 1] = gf16_mul(2, c0) ^ gf16_mul(3, c1);
    }
    (0..4).fold(0u16, |a, i| a | (u16::from(out[i]) << (4 * i)))
}

/// Transition lists `(b, scaled weight)` per input `a`, from the S-box
/// table directly.
fn transitions(dir: Direction, scale: u32) -> Vec<Vec<(usize, u16)>> {
    let par = |v: usize| (v.count_ones() & 1) as usize;
    (0..16usize)
        .map(|a| {
            (0..16usize)
                .filter_map(|b| {
                    let w = match dir {
                        Direction::Differential => {
                            let c = (0..16usize)
                                .filter(|&x| (SBOX4[x] ^ SBOX4[x ^ a]) as usize == b)
                                .count();
                            if c == 0 {
                                return None;
                            }
                            4.0 - (c as f64).log2()
                        }
                        Direction::Linear => {
                            let agree = (0..16usize)
                                .filter(|&x| par(a & x) == par(b & SBOX4[x] as usize))
                                .count() as i32;
                            let c = (agree - 8).abs();
                            if c == 0 {
                                return None;
                            }
                            -(f64::from(c) / 8.0).log2()
                        }
                    };
                    if a == 0 && b == 0 {
                        return Some((0, 0));
                    }
                    if a == 0 || b == 0 {
                        return None;
                    }
                    Some((b, (w * f64::from(scale)).round() as u16))
                })
                .collect()
        })
        .collect()
}

/// Minimum over all characteristics of the sum of scaled S-box weights over
/// `nr` S-box layers with a non-zero first-layer input, by dynamic
/// programming over all 2^16 states.
fn dp_small_scale(nr: usize, dir: Direction, scale: u32) -> u32 {
    let tr = transitions(dir, scale);
    // Map from S-box-layer output (difference or mask) to next layer input.
    let next: Vec<u16> = match dir {
        Direction::Differential => (0..=u16::MAX).map(sr_mc).collect(),
        Direction::Linear => {
            // input mask a' satisfies (L^T a') = b; tabulate L^T a' for all a'
            // and invert.
            let col: Vec<u16> = (0..16).map(|j| sr_mc(1 << j)).collect();
            let lt = |a: u16| -> u16 {
                (0..16).fold(0u16, |r, j| {
                    r | ((((a & col[j]).count_ones() & 1) as u16) << j)
                })
            };
            let mut inv = vec![0u16; 1 << 16];
            for a in 0..=u16::MAX {
                inv[lt(a) as usize] = a;
            }
            (0..=u16::MAX).map(|b| inv[b as usize]).collect()
        }
    };
    let cell = |x: u16, c: usize| ((x >> (4 * c)) & 15) as usize;
    // Last layer: no continuation.
    let mut v: Vec<u32> = (0..=u16::MAX)
        .map(|x| {
            (0..4)
                .map(|c| {
                    let a = cell(x, c);
                    tr[a].iter().map(|&(_, w)| u32::from(w)).min().unwrap()
                })
                .sum()
        })
        .collect();
    for _ in 1..nr {
        let prev = v;
        v = (0..=u16::MAX)
            .map(|x| {
                let l: Vec<&Vec<(usize, u16)>> = (0..4).map(|c| &tr[cell(x, c)]).collect();
                let mut best = u32::MAX;
                for &(b0, w0) in l[0] {
                    for &(b1, w1) in l[1] {
                        for &(b2, w2) in l[2] {
                            for &(b3, w3) in l[3] {
                                let y = (b0 | (b1 << 4) | (b2 << 8) | (b3 << 12)) as u16;
                                let t = u32::from(w0)
                                    + u32::from(w1)
                                    + u32::from(w2)
                                    + u32::from(w3)
                                    + prev[next[y as usize] as usize];
                                best = best.min(t);
                            }
                        }
                    }
                }
                best
            })
            .collect();
    }
    (1..=u16::MAX).map(|x| v[x as usize]).min().unwrap()
}

fn small_scale_control(nr: usize, dir: Direction) {
    let p = aes128::small_scale(nr);
    let t = std::time::Instant::now();
    let b = best_trail_probability(&p, nr, dir, &TrailBudget::default()).unwrap();
    let t_sat = t.elapsed();
    let t = std::time::Instant::now();
    let dp = dp_small_scale(nr, dir, b.scale);
    let t_dp = t.elapsed();
    eprintln!(
        "SR({nr},2,2,4) {dir:?}: SAT scaled {} (real {:.4}, scale {}, exact {}, active {}, calls {}, conflicts {}, {:?}); DP scaled {} ({:?})",
        b.scaled_weight, b.trail.weight, b.scale, b.exact_scaling, b.active_sboxes,
        b.stats.solver_calls, b.stats.conflicts, t_sat, dp, t_dp
    );
    assert_eq!(b.scaled_weight, dp);
    if b.exact_scaling {
        assert!((b.trail.weight - f64::from(dp) / f64::from(b.scale)).abs() < 1e-9);
    } else {
        let tol = b.max_rounding_error * b.active_sboxes as f64 + 1e-9;
        assert!((b.trail.weight - f64::from(dp) / f64::from(b.scale)).abs() <= tol);
    }
}

#[test]
fn small_scale_aes_differential_matches_dp() {
    for nr in 1..=3 {
        small_scale_control(nr, Direction::Differential);
    }
}

#[test]
fn small_scale_aes_linear_matches_dp() {
    for nr in 1..=3 {
        small_scale_control(nr, Direction::Linear);
    }
}

#[test]
#[ignore = "heavier: 4-round DP and SAT"]
fn small_scale_aes_four_rounds_matches_dp() {
    small_scale_control(4, Direction::Differential);
    small_scale_control(4, Direction::Linear);
}

#[test]
fn xor_modes_agree() {
    let p = aes128::small_scale(2);
    for dir in [Direction::Differential, Direction::Linear] {
        let a = best_trail_probability(&p, 2, dir, &TrailBudget::default()).unwrap();
        let b = best_trail_probability(
            &p,
            2,
            dir,
            &TrailBudget {
                xor: XorMode::Native,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(a.scaled_weight, b.scaled_weight);
    }
}

// ── 4-bit controls against the round-1 value engine ─────────────────────

fn vs_value_engine(p: &Primitive, name: &str, max_rounds: usize) {
    for rounds in 1..=max_rounds {
        for dir in [Direction::Differential, Direction::Linear] {
            let m = TrailModel::from_primitive(p, rounds, dir).unwrap();
            let v = best_concrete_trail(&m, 2_000_000_000).unwrap();
            let t = std::time::Instant::now();
            let b = best_trail_probability_model(&m, &TrailBudget::default()).unwrap();
            eprintln!(
                "{name} {rounds}r {dir:?}: SAT real {:.4} scaled {}/{} exact {} ({:?}); value engine {:.4}",
                b.trail.weight, b.scaled_weight, b.scale, b.exact_scaling, t.elapsed(), v.weight
            );
            let tol = b.max_rounding_error * b.active_sboxes as f64 + 1e-9;
            assert!((b.trail.weight - v.weight).abs() <= tol);
            if b.exact_scaling {
                assert!((b.trail.weight - v.weight).abs() < 1e-9);
            }
        }
    }
}

#[test]
fn toyspn_matches_value_engine() {
    let p = toyspn::toyspn(&serpent_s0(), 3);
    vs_value_engine(&p, "ToySpn(serpent S0)", 3);
}

#[test]
fn present_matches_value_engine() {
    vs_value_engine(&present80::present80(), "PRESENT-80", 3);
}

// ── AES-128 ─────────────────────────────────────────────────────────────

fn aes_run(rounds: usize, dir: Direction, conflicts: u64) -> Result<BestTrail, TrailError> {
    let p = aes128::aes128();
    let t = std::time::Instant::now();
    let o = search_best_trail(
        &TrailModel::from_primitive(&p, rounds, dir).unwrap(),
        &TrailBudget {
            max_conflicts: conflicts,
            ..Default::default()
        },
    )
    .unwrap();
    eprintln!(
        "AES-128 {rounds}r {dir:?}: finished {} lower bound {} (scale {}) best {:?} stats {:?} ({:?})",
        o.finished,
        o.lower_bound_scaled,
        o.scale,
        o.best
            .as_ref()
            .map(|b| (b.scaled_weight, b.trail.weight, b.active_sboxes)),
        o.stats,
        t.elapsed()
    );
    match (o.finished, o.best) {
        (true, Some(b)) => Ok(b),
        _ => Err(TrailError::BudgetExceeded),
    }
}

#[test]
fn aes_one_round_differential_weight_is_six() {
    let b = aes_run(1, Direction::Differential, 5_000_000).unwrap();
    assert_eq!(b.scaled_weight, 6);
    assert_eq!(b.active_sboxes, 1);
}

#[test]
fn aes_two_round_differential_is_consistent_with_word_bound() {
    let b = aes_run(2, Direction::Differential, 20_000_000).unwrap();
    // The word engine's minimum is 5 active S-boxes, each of weight at
    // least 6.
    assert!(b.active_sboxes >= 5);
    assert!(b.scaled_weight >= 30);
    assert!(b.trail.weight >= 6.0 * b.active_sboxes as f64 - 1e-9);
}

#[test]
#[ignore = "heavy: AES 3 and 4 rounds, linear 1-2 rounds; numbers reported"]
fn aes_deeper_rounds_report() {
    let _ = aes_run(3, Direction::Differential, 30_000_000);
    let _ = aes_run(4, Direction::Differential, 3_000_000);
    let _ = aes_run(1, Direction::Linear, 5_000_000);
    let _ = aes_run(2, Direction::Linear, 3_000_000);
}

#[test]
fn panel_technique_runs_on_aes_and_present() {
    use crate::cryptanalysis::sym_techniques::panel::BestTrailProbabilityTechnique;
    use crate::cryptanalysis::sym_techniques::{Budget, Technique};
    for p in [aes128::reduced(4, false), present80::present80()] {
        let t = std::time::Instant::now();
        let r = BestTrailProbabilityTechnique.run(&p, &Budget::default());
        eprintln!(
            "panel BestTrailProbability on {}: {:?}: {}",
            p.name,
            t.elapsed(),
            r.outcome
        );
        assert_eq!(r.outcome["status"], "ok");
    }
}
