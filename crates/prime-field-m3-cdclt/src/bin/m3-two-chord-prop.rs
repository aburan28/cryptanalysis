//! Selector-prioritized native propagation for the s=5 two-chord encoding.
//!
//! Frozen protocol `EXP-PRIME-M3-SELECTOR-PROPAGATION-20261220-V1`: search
//! over the 18 selector variables only, with an `F_p` chord-coefficient
//! theory propagator. No CNF is emitted and no external solver is called.
//!
//! Modes:
//! - `solve IR [--block HEX]`: CDCL(F_p) solve; SAT models are replayed by
//!   the independent group law `P0 + P1 + P2 == Q`.
//! - `enumerate IR`: count models under both the chord-coefficient and
//!   group-law evaluators over all `2^18` selectors; the counts must agree.
//! - `check IR HEX`: evaluate one selector under both evaluators.

use prime_field_m3_cdclt::cdclt::{CdclOutcome, CdcltStats, FpTheoryPropagator, NullProofSink};
use prime_field_m3_cdclt::field::{is_prime_u64, sqrt_mod_canonical, FpOps};
use prime_field_m3_cdclt::selector::Lit;
use prime_field_m3_cdclt::{CdclSolver, CurveFp, PointFp};
use std::collections::{HashMap, HashSet};
use std::env;
use std::fs;

struct Instance {
    curve: CurveFp,
    target: PointFp,
    points: [Vec<PointFp>; 3],
}

fn field<'a>(fields: &HashMap<&str, &'a str>, name: &str) -> Result<&'a str, String> {
    fields
        .get(name)
        .copied()
        .ok_or_else(|| format!("missing IR field {name}"))
}

fn number(fields: &HashMap<&str, &str>, name: &str) -> Result<u64, String> {
    field(fields, name)?
        .parse()
        .map_err(|_| format!("invalid integer in IR field {name}"))
}

fn parse_ir(ir: &str) -> Result<Instance, String> {
    let mut lines = ir.lines();
    if lines.next() != Some("prime-field-m3-ir/v2") {
        return Err("wrong canonical IR version".into());
    }
    let mut fields = HashMap::new();
    for line in lines {
        let (key, value) = line
            .split_once('=')
            .ok_or_else(|| format!("malformed IR line {line}"))?;
        if fields.insert(key, value).is_some() {
            return Err(format!("duplicate IR field {key}"));
        }
    }
    if number(&fields, "rung_s")? != 5
        || field(&fields, "selector_semantics")?
            != "compact-binary-radix-index-plus-rational-lift-sign"
    {
        return Err("unsupported rung or selector semantics".into());
    }
    let curve = CurveFp {
        p: number(&fields, "p")?,
        a: number(&fields, "a")?,
        b: number(&fields, "b")?,
    };
    if !is_prime_u64(curve.p)
        || !is_prime_u64(number(&fields, "group_order")?)
        || !curve.is_nonsingular()
    {
        return Err("invalid prime-field curve or group order".into());
    }
    let (qx, qy) = field(&fields, "target")?
        .split_once(',')
        .ok_or("invalid target coordinates")?;
    let target = PointFp::affine(
        qx.parse().map_err(|_| "invalid target x")?,
        qy.parse().map_err(|_| "invalid target y")?,
    );
    let mut ops = FpOps::default();
    if !curve.on_curve(target, &mut ops) {
        return Err("target is not on the IR curve".into());
    }
    let mut points: [Vec<PointFp>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    let mut seen_x = HashSet::new();
    for (w, window_points) in points.iter_mut().enumerate() {
        let name = format!("window{w}");
        let xs: Vec<u64> = field(&fields, &name)?
            .split(',')
            .map(|x| x.parse().map_err(|_| format!("invalid {name} abscissa")))
            .collect::<Result<_, _>>()?;
        if xs.len() != 32 || xs.windows(2).any(|pair| pair[0] >= pair[1]) {
            return Err(format!("{name} must have 32 sorted distinct abscissae"));
        }
        for x in xs {
            if x >= curve.p || !seen_x.insert(x) {
                return Err(format!("{name} has an out-of-field or repeated abscissa"));
            }
            let y = sqrt_mod_canonical(curve.rhs(x, &mut ops), curve.p, &mut ops)
                .ok_or_else(|| format!("{name} contains a non-rational abscissa"))?;
            if y == 0 {
                return Err(format!("{name} contains a one-lift abscissa"));
            }
            window_points.push(curve.point_from_canonical_lift(x, y, 0));
            window_points.push(curve.point_from_canonical_lift(x, y, 1));
        }
    }
    if points[2].iter().any(|point| point.x == target.x) {
        return Err("target and third window must have disjoint abscissae".into());
    }
    Ok(Instance {
        curve,
        target,
        points,
    })
}

// --- F_p arithmetic (plain u128 intermediates; p < 2^20 for the frozen IRs) ---

fn addm(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 + b as u128) % p as u128) as u64
}

fn subm(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 + p as u128 - b as u128) % p as u128) as u64
}

fn mulm(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

/// Chord coefficients `(a, b, d2, d3)` for the line through `u` and `v`,
/// matching `m3-functional-cnf::chord`.
fn chord(u: PointFp, v: PointFp, p: u64) -> (u64, u64, u64, u64) {
    let d = subm(v.x, u.x, p);
    let n = subm(v.y, u.y, p);
    let d2 = mulm(d, d, p);
    let d3 = mulm(d2, d, p);
    let a = subm(mulm(n, n, p), mulm(addm(u.x, v.x, p), d2, p), p);
    let b = subm(
        mulm(n, subm(mulm(u.x, d2, p), a, p), p),
        mulm(u.y, d3, p),
        p,
    );
    (a, b, d2, d3)
}

fn chord_condition(c1: (u64, u64, u64, u64), c2: (u64, u64, u64, u64), p: u64) -> bool {
    mulm(c1.0, c2.2, p) == mulm(c2.0, c1.2, p) && mulm(c1.1, c2.3, p) == mulm(c2.1, c1.3, p)
}

/// Selector bits: index bits `5w+1..=5w+5` (LSB first), sign bit `16+w`.
/// A selector integer's bit `var - 1` holds the value of 1-based var `var`.
fn decode_selector(sel: u32, w: usize) -> (usize, u8) {
    let mut index = 0usize;
    for k in 0..5 {
        if (sel >> (5 * w + k)) & 1 != 0 {
            index |= 1 << k;
        }
    }
    (index, ((sel >> (15 + w)) & 1) as u8)
}

fn selected_point(inst: &Instance, w: usize, index: usize, sign: u8) -> PointFp {
    inst.points[w][2 * index + sign as usize]
}

fn chord_ok(inst: &Instance, sel: u32) -> bool {
    let (i0, s0) = decode_selector(sel, 0);
    let (i1, s1) = decode_selector(sel, 1);
    let (i2, s2) = decode_selector(sel, 2);
    let p0 = selected_point(inst, 0, i0, s0);
    let p1 = selected_point(inst, 1, i1, s1);
    let p2 = selected_point(inst, 2, i2, s2);
    let mut ops = FpOps::default();
    let neg_p2 = inst.curve.neg(p2, &mut ops);
    chord_condition(
        chord(p0, p1, inst.curve.p),
        chord(inst.target, neg_p2, inst.curve.p),
        inst.curve.p,
    )
}

/// Independent evaluator: `P0 + P1 + P2 == Q` by the group law.
fn group_law_ok(inst: &Instance, sel: u32) -> bool {
    let (i0, s0) = decode_selector(sel, 0);
    let (i1, s1) = decode_selector(sel, 1);
    let (i2, s2) = decode_selector(sel, 2);
    let mut ops = FpOps::default();
    let sum = inst.curve.add(
        inst.curve.add(
            selected_point(inst, 0, i0, s0),
            selected_point(inst, 1, i1, s1),
            &mut ops,
        ),
        selected_point(inst, 2, i2, s2),
        &mut ops,
    );
    sum == inst.target
}

fn model_to_selector(model: &[bool]) -> u32 {
    model
        .iter()
        .enumerate()
        .fold(0u32, |acc, (i, &bit)| acc | (u32::from(bit) << i))
}

fn selector_to_model(sel: u32) -> Vec<bool> {
    (0..18).map(|i| (sel >> i) & 1 != 0).collect()
}

/// Decode a window from a partial assignment: `(index, sign)`, or `None`
/// when any of the window's six selector bits is unassigned.
fn decode_partial(assign: &[Option<bool>], w: usize) -> Option<(usize, u8)> {
    let mut index = 0usize;
    for k in 0..5 {
        let var = 5 * w + 1 + k;
        index |= usize::from(assign[var - 1]?) << k;
    }
    let sign = u8::from(assign[16 + w - 1]?);
    Some((index, sign))
}

fn consistent_with(assign: &[Option<bool>], w: usize, index: usize, sign: u8) -> bool {
    for k in 0..5 {
        if let Some(bit) = assign[5 * w + 1 + k - 1] {
            if bit != (((index >> k) & 1) != 0) {
                return false;
            }
        }
    }
    match assign[16 + w - 1] {
        Some(bit) => bit == (sign != 0),
        None => true,
    }
}

fn chord1_of(inst: &Instance, i0: usize, s0: u8, i1: usize, s1: u8) -> (u64, u64, u64, u64) {
    chord(
        selected_point(inst, 0, i0, s0),
        selected_point(inst, 1, i1, s1),
        inst.curve.p,
    )
}

fn chord2_of(inst: &Instance, i2: usize, s2: u8) -> (u64, u64, u64, u64) {
    let mut ops = FpOps::default();
    let neg_p2 = inst.curve.neg(selected_point(inst, 2, i2, s2), &mut ops);
    chord(inst.target, neg_p2, inst.curve.p)
}

fn neg_all_assigned(assign: &[Option<bool>]) -> Vec<Lit> {
    (1..=18)
        .filter_map(|var| match assign[var - 1] {
            Some(true) => Some(-(var as i32)),
            Some(false) => Some(var as i32),
            None => None,
        })
        .collect()
}

struct TwoChordTheory<'a> {
    inst: &'a Instance,
}

impl<'a> FpTheoryPropagator for TwoChordTheory<'a> {
    fn propagate_trail(
        &mut self,
        assign: &[Option<bool>],
        stats: &mut CdcltStats,
    ) -> Vec<Vec<Lit>> {
        stats.theory_calls += 1;
        let d0 = decode_partial(assign, 0);
        let d1 = decode_partial(assign, 1);
        let d2 = decode_partial(assign, 2);
        let p = self.inst.curve.p;

        if let (Some((i0, s0)), Some((i1, s1))) = (d0, d1) {
            let c1 = chord1_of(self.inst, i0, s0, i1, s1);
            match d2 {
                Some((i2, s2)) => {
                    if chord_condition(c1, chord2_of(self.inst, i2, s2), p) {
                        Vec::new()
                    } else {
                        vec![neg_all_assigned(assign)]
                    }
                }
                None => {
                    let has_completion = (0..32).any(|i2| {
                        (0..2u8).any(|s2| {
                            consistent_with(assign, 2, i2, s2)
                                && chord_condition(c1, chord2_of(self.inst, i2, s2), p)
                        })
                    });
                    if has_completion {
                        Vec::new()
                    } else {
                        vec![neg_all_assigned(assign)]
                    }
                }
            }
        } else if let Some((i2, s2)) = d2 {
            let c2 = chord2_of(self.inst, i2, s2);
            let has_completion = (0..32).any(|i0| {
                (0..2u8).any(|s0| {
                    consistent_with(assign, 0, i0, s0)
                        && (0..32).any(|i1| {
                            (0..2u8).any(|s1| {
                                consistent_with(assign, 1, i1, s1)
                                    && chord_condition(chord1_of(self.inst, i0, s0, i1, s1), c2, p)
                            })
                        })
                })
            });
            if has_completion {
                Vec::new()
            } else {
                vec![neg_all_assigned(assign)]
            }
        } else {
            Vec::new()
        }
    }

    fn check_model(
        &mut self,
        assign: &[Option<bool>],
        stats: &mut CdcltStats,
    ) -> Result<(), Vec<Lit>> {
        stats.theory_calls += 1;
        let model: Vec<bool> = assign.iter().map(|v| v.unwrap_or(false)).collect();
        let sel = model_to_selector(&model);
        if chord_ok(self.inst, sel) && group_law_ok(self.inst, sel) {
            Ok(())
        } else {
            Err(neg_all_assigned(
                &assign
                    .iter()
                    .map(|v| Some(v.unwrap_or(false)))
                    .collect::<Vec<_>>(),
            ))
        }
    }
}

/// Branch priority from the frozen instrument: chord-1 windows first.
const BRANCH_PRIORITY: [usize; 18] = [
    1, 2, 3, 4, 5, 16, 6, 7, 8, 9, 10, 17, 11, 12, 13, 14, 15, 18,
];

fn solve_instance(inst: &Instance, block: Option<u32>) -> (CdclOutcome, CdcltStats) {
    let mut solver = CdclSolver::new(18);
    let ordered: Vec<usize> = BRANCH_PRIORITY.iter().map(|v| v - 1).collect();
    solver.set_branch_priority(&ordered.clone(), &ordered);
    if let Some(sel) = block {
        let model = selector_to_model(sel);
        let blocking: Vec<Lit> = (1..=18)
            .map(|var| {
                if model[var - 1] {
                    -(var as i32)
                } else {
                    var as i32
                }
            })
            .collect();
        assert!(
            solver.add_initial_clause(blocking),
            "blocked selector must be satisfiable"
        );
    }
    let mut stats = CdcltStats::default();
    let mut theory = TwoChordTheory { inst };
    let mut sink = NullProofSink;
    let outcome = solver.solve_with_theory(&mut theory, &mut sink, &mut stats);
    (outcome, stats)
}

fn print_stats(stats: &CdcltStats) {
    println!(
        "decisions={} conflicts={} propagations={} restarts={} learned_clauses={} theory_calls={} theory_propagations={} theory_conflicts={} theory_clauses_emitted={}",
        stats.decisions,
        stats.conflicts,
        stats.propagations,
        stats.restarts,
        stats.learned_clauses,
        stats.theory_calls,
        stats.theory_propagations,
        stats.theory_conflicts,
        stats.theory_clauses_emitted
    );
}

fn main() {
    let args: Vec<String> = env::args().skip(1).collect();
    if args.len() < 2 {
        panic!("usage: m3-two-chord-prop solve IR [--block HEX] | enumerate IR | check IR HEX");
    }
    let inst = parse_ir(&fs::read_to_string(&args[1]).expect("read IR")).expect("valid IR");
    match args[0].as_str() {
        "solve" => {
            let block = if args.len() >= 4 && args[2] == "--block" {
                Some(
                    u32::from_str_radix(args[3].trim_start_matches("0x"), 16)
                        .expect("block selector"),
                )
            } else {
                None
            };
            let (outcome, stats) = solve_instance(&inst, block);
            match outcome {
                CdclOutcome::Sat(model) => {
                    let sel = model_to_selector(&model);
                    assert!(
                        chord_ok(&inst, sel) && group_law_ok(&inst, sel),
                        "SAT model failed chord/group-law replay"
                    );
                    println!("outcome=SAT selector=0x{sel:05x}");
                }
                CdclOutcome::Unsat => println!("outcome=UNSAT"),
            }
            print_stats(&stats);
        }
        "enumerate" => {
            let mut chord_models = 0u64;
            let mut group_models = 0u64;
            for sel in 0..(1u32 << 18) {
                if chord_ok(&inst, sel) {
                    chord_models += 1;
                }
                if group_law_ok(&inst, sel) {
                    group_models += 1;
                }
            }
            println!("chord_models={chord_models} group_models={group_models}");
            assert_eq!(
                chord_models, group_models,
                "chord and group-law model counts disagree"
            );
        }
        "check" => {
            let sel = u32::from_str_radix(args[2].trim_start_matches("0x"), 16).expect("selector");
            println!(
                "selector=0x{sel:05x} chord={} group_law={}",
                chord_ok(&inst, sel),
                group_law_ok(&inst, sel)
            );
        }
        other => panic!("unknown mode {other}"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const PLANTED: &str = include_str!("../../fixtures/s5/lead2b-s5-planted.ir");
    const NATURAL: &str = include_str!("../../fixtures/s5/lead2b-s5-natural.ir");
    const EXACT_UNSAT: &str = include_str!("../../fixtures/s5/lead2b-s5-exact-unsat.ir");

    fn planted_inst() -> Instance {
        parse_ir(PLANTED).expect("planted IR")
    }

    #[test]
    fn planted_and_mutated_selectors_agree_under_both_evaluators() {
        let inst = planted_inst();
        assert!(chord_ok(&inst, 0x2eddf) && group_law_ok(&inst, 0x2eddf));
        assert!(!chord_ok(&inst, 0x2edde) && !group_law_ok(&inst, 0x2edde));
    }

    #[test]
    fn exhaustive_chord_agrees_with_group_law_on_planted() {
        let inst = planted_inst();
        let mut models = 0u64;
        for sel in 0..(1u32 << 18) {
            let chord = chord_ok(&inst, sel);
            assert_eq!(chord, group_law_ok(&inst, sel), "selector 0x{sel:05x}");
            if chord {
                models += 1;
                assert_eq!(sel, 0x2eddf);
            }
        }
        assert_eq!(models, 1);
    }

    #[test]
    fn solver_finds_planted_and_blocked_resolve_is_unsat() {
        let inst = planted_inst();
        let (outcome, _stats) = solve_instance(&inst, None);
        match outcome {
            CdclOutcome::Sat(model) => assert_eq!(model_to_selector(&model), 0x2eddf),
            CdclOutcome::Unsat => panic!("planted IR must be SAT"),
        }
        let (blocked, _stats) = solve_instance(&inst, Some(0x2eddf));
        assert!(
            matches!(blocked, CdclOutcome::Unsat),
            "blocked planted must be UNSAT"
        );
    }

    #[test]
    fn solver_returns_unsat_for_natural_and_exact_unsat() {
        for (name, ir) in [("natural", NATURAL), ("exact-unsat", EXACT_UNSAT)] {
            let inst = parse_ir(ir).expect("IR");
            let (outcome, _stats) = solve_instance(&inst, None);
            assert!(
                matches!(outcome, CdclOutcome::Unsat),
                "{name} must be UNSAT"
            );
        }
    }

    #[test]
    fn partial_propagation_prunes_chord1_without_completion() {
        let inst = planted_inst();
        // Find a chord-1 assignment with no chord-2 completion.
        let mut found: Option<(usize, u8, usize, u8)> = None;
        'outer: for i0 in 0..32 {
            for s0 in 0..2u8 {
                for i1 in 0..32 {
                    for s1 in 0..2u8 {
                        let c1 = chord1_of(&inst, i0, s0, i1, s1);
                        if (0..32).all(|i2| {
                            (0..2u8).all(|s2| {
                                !chord_condition(c1, chord2_of(&inst, i2, s2), inst.curve.p)
                            })
                        }) {
                            found = Some((i0, s0, i1, s1));
                            break 'outer;
                        }
                    }
                }
            }
        }
        let (i0, s0, i1, s1) = found.expect("a chord-1 assignment with no completion exists");
        let mut assign = vec![None; 18];
        let set = |assign: &mut Vec<Option<bool>>, w: usize, index: usize, sign: u8| {
            for k in 0..5 {
                assign[5 * w + 1 + k - 1] = Some(((index >> k) & 1) != 0);
            }
            assign[16 + w - 1] = Some(sign != 0);
        };
        set(&mut assign, 0, i0, s0);
        set(&mut assign, 1, i1, s1);
        let mut theory = TwoChordTheory { inst: &inst };
        let mut stats = CdcltStats::default();
        let clauses = theory.propagate_trail(&assign, &mut stats);
        assert_eq!(clauses.len(), 1, "partial propagation must conflict");
        assert!(clauses[0].iter().all(|lit| lit.unsigned_abs() <= 18));
    }
}
