//! Mod-prime Mazur certification screen for the Cheon rational tail.
//!
//! Study `CHEON-CERT-SCREEN-20261215`
//! (`research/prime_field_relation_next_20261211/cheon_cert_screen_20261215/`).
//! The merged tail screen made the dependency search cheap to skip for
//! cells without a `|a|,|b|<=8` dependency; the remaining fixed cost on
//! surviving cells is the rational non-torsion certification (Mazur
//! orders, ~140-280 rational operations per cell).  This module replaces
//! part of that cost with an exact screen:
//!
//! reduction modulo a good prime `ell_c` is a group homomorphism on the
//! integer lift points, so a rational torsion point of order `n` reduces
//! to a point of order dividing `n`.  Mazur's finite list caps rational
//! torsion orders at 12.  Therefore, if `[k]P_bar != O` and `[k]Q_bar
//! != O` for every `k` in `{2,...,10,12}`, both points are non-torsion
//! -- proved, not heuristed.  The screen costs ~22 small-field additions
//! per cell and skips the rational certification when it fires.
//!
//! Arms: A = the frozen tail-screen configuration (continuity control,
//! must equal the frozen reference row-for-row); B = + certification
//! screen at `ell_c = 1009`; C = third dependency prime `{1009,1013,
//! 1019}`.  The screen changes certification cost, never relation
//! output.  Charged API operations only; the screen's small-field work
//! is a separate counter class.  No timing claim.

use std::error::Error;
use std::fs;

use num_bigint::{BigInt, BigUint};
use num_integer::Integer;
use num_traits::{One, ToPrimitive, Zero};
use serde::Deserialize;
use serde_json::{json, Value};

use crate::cryptanalysis::cheon_lift::{
    alias_system, build_lift, find_dependencies, from_short, representatives, search_arm,
    select_cell, setup_for_generator, source_sum, to_short, AliasMode, CheonStudyInput,
    PairSearchOutcome, RationalWork, RelationRecorder, SearchConfig, SearchTotals, SourcePoint,
};
use crate::cryptanalysis::cheon_selector::{
    compare_targets, evaluate_cell_selector, evaluate_targets_selector, selector_cell_set,
    SelectorStats,
};
use crate::cryptanalysis::cheon_tail_screen::{mod_add, screen_cell, ScreenRuntime, ScreenStats};
use crate::cryptanalysis::residual_walk::RelationSystem;
use crate::cryptanalysis::weak_curves::arith::AffinePoint;
use crate::cryptanalysis::xedni_lift::recover_shifted_source_discrete_log;

/// Mazur's rational torsion orders (1 is the identity, excluded because
/// the lifted points are affine and nonzero).
const MAZUR_ORDERS: [u64; 10] = [2, 3, 4, 5, 6, 7, 8, 9, 10, 12];

/// Screen-side charged accounting (separate counter class).
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct CertStats {
    pub(crate) cells_screened: u64,
    pub(crate) fires: u64,
    pub(crate) inconclusive: u64,
    pub(crate) skips: u64,
    pub(crate) mod_add_calls: u64,
    /// Dev-phase controls only: implication-certified cells whose two
    /// points were independently re-certified rationally; every recheck
    /// must agree (frozen soundness control).
    pub(crate) dev_rational_rechecks: u64,
    pub(crate) dev_rational_agreements: u64,
}

impl CertStats {
    pub(crate) fn to_json(self) -> Value {
        json!({
            "cells_screened": self.cells_screened,
            "fires": self.fires,
            "inconclusive": self.inconclusive,
            "skips": self.skips,
            "mod_add_calls": self.mod_add_calls,
            "dev_rational_rechecks": self.dev_rational_rechecks,
            "dev_rational_agreements": self.dev_rational_agreements,
        })
    }
}

/// The certification screen for one cell.  Returns `true` when both
/// points are proved non-torsion by the Mazur reductions (the rational
/// certification may be skipped); `false` when the screen is inconclusive
/// (the cell takes the rational certification).
pub(crate) fn cert_screen_cell(
    a: &BigInt,
    b: &BigInt,
    px: i64,
    py: i64,
    qx: i64,
    qy: i64,
    ell: u64,
    stats: &mut CertStats,
) -> Result<bool, String> {
    stats.cells_screened += 1;
    let ell_big = BigInt::from(ell);
    let disc = b.clone() * (a.clone() * a.clone() - BigInt::from(4) * b.clone());
    if (disc % &ell_big).is_zero() {
        // Good reduction fails: the screen cannot decide.
        stats.skips += 1;
        return Ok(false);
    }
    let a_mod = a
        .mod_floor(&ell_big)
        .to_u64()
        .ok_or_else(|| "cert screen coefficient exceeds u64".to_string())?;
    let b_mod = b
        .mod_floor(&ell_big)
        .to_u64()
        .ok_or_else(|| "cert screen coefficient exceeds u64".to_string())?;
    let p_pt = (
        (px as i128).rem_euclid(ell as i128) as u64,
        (py as i128).rem_euclid(ell as i128) as u64,
    );
    let q_pt = (
        (qx as i128).rem_euclid(ell as i128) as u64,
        (qy as i128).rem_euclid(ell as i128) as u64,
    );
    // [k]P_bar for k = 2..=12 by iterated addition; any O at a Mazur
    // order -> inconclusive.  k=11 is computed (to reach [12]P) but not
    // checked (11 is not a Mazur torsion order).  The arithmetic's
    // charged calls land in a local ScreenStats and fold into the
    // cert-side counter on every exit path.
    let mut arith = ScreenStats::default();
    let fired = cert_screen_mazur(a_mod, b_mod, p_pt, q_pt, ell, &mut arith, &MAZUR_ORDERS)?;
    stats.mod_add_calls += arith.mod_add_calls;
    if fired {
        stats.fires += 1;
    } else {
        stats.inconclusive += 1;
    }
    Ok(fired)
}

/// The Mazur reduction test proper; `arith` charges the small-field
/// additions.  Returns `true` when no Mazur order annihilates either
/// reduction (both points certified non-torsion by implication).
fn cert_screen_mazur(
    a_mod: u64,
    b_mod: u64,
    p_pt: (u64, u64),
    q_pt: (u64, u64),
    ell: u64,
    arith: &mut ScreenStats,
    orders: &[u64],
) -> Result<bool, String> {
    // k = 11 is computed (it is the penultimate step to [12]P) but is not
    // a Mazur torsion order, so it is not checked.
    let mut pk = Some(p_pt);
    for k in 2..=12u64 {
        pk = mod_add(pk, Some(p_pt), a_mod, b_mod, ell, arith)?;
        if orders.contains(&k) && pk.is_none() {
            return Ok(false);
        }
    }
    let mut qk = Some(q_pt);
    for k in 2..=12u64 {
        qk = mod_add(qk, Some(q_pt), a_mod, b_mod, ell, arith)?;
        if orders.contains(&k) && qk.is_none() {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Rational-tail ops of a cell's `search` totals (same definition as the
/// tail-screen study).
fn tail_ops(search: &Value) -> u64 {
    search["rational_add_calls"].as_u64().unwrap_or(0)
        + search["rational_scalar_mul_calls"].as_u64().unwrap_or(0)
        + search["rational_on_curve_checks"].as_u64().unwrap_or(0)
        + search["xedni_replay_calls"].as_u64().unwrap_or(0)
}

/// Pair search with the certification screen (arm B).  Mirrors
/// `cheon_selector::search_pair_selector` with the certification screen
/// inserted after the dependency screen and before the rational
/// certification; mixed-sign arms go through the unchanged box fallback
/// without the certification screen (as in the frozen tail-screen study,
/// where the fallback is unscreened).
#[allow(clippy::too_many_arguments)]
pub(crate) fn search_pair_cert_screen(
    p: u64,
    source_p: SourcePoint,
    source_q: SourcePoint,
    config: SearchConfig,
    stats: &mut SelectorStats,
    cert_stats: &mut CertStats,
    screen: &mut ScreenRuntime,
    ell_c: u64,
    dev_recheck: bool,
) -> Result<(PairSearchOutcome, Vec<bool>), String> {
    let mut totals = SearchTotals::default();
    let mut arms = Vec::new();
    let mut dependencies = Vec::new();
    let mut first_nonsingular = None;
    // Per-dependency certification path, aligned with `dependencies`.
    let mut cert_paths: Vec<bool> = Vec::new();
    for (sigma, tau) in [(1, 1), (1, -1), (-1, 1), (-1, -1)] {
        if sigma != tau {
            let arm = search_arm(
                p,
                source_p,
                source_q,
                sigma,
                tau,
                config,
                &mut totals,
                &mut dependencies,
                &mut first_nonsingular,
            )?;
            // Box-fallback dependencies are rationally certified.
            let n_before = dependencies.len();
            cert_paths.resize(n_before, false);
            arms.push(arm);
            continue;
        }
        let p_reps = representatives(p, source_p, sigma, config, &mut totals)?;
        let q_reps = representatives(p, source_q, tau, config, &mut totals)?;
        let before_nonsingular = totals.nonsingular_candidates;
        let before_two = totals.two_nontorsion_candidates;
        let before_deps = dependencies.len();
        let before_emitted = stats.accepted_cells;
        let before_probes = stats.selector_probes;
        let before_divs = stats.u0v0_exact_divisions;
        let before_verify = stats.verification_cells;
        for &(t, w0) in &p_reps {
            for &(u, z0) in &q_reps {
                let set = selector_cell_set(p, sigma, tau, t, w0, u, z0, config.shift, stats)?;
                if set.zero_denominator {
                    continue;
                }
                for &(j, k) in &set.accepted {
                    stats.accepted_cells += 1;
                    let w = w0 + p as i64 * j;
                    let z = z0 + p as i64 * k;
                    let Some(lift) =
                        build_lift(p, source_p, source_q, sigma, t, w, tau, u, z, &mut totals)?
                    else {
                        return Err(format!(
                            "selector emitted a cell the box rejects: p={p} t={t} u={u} j={j} k={k}"
                        ));
                    };
                    let curve = lift.curve();
                    let (global_p, global_q) = lift.points();
                    let mut check_work = RationalWork::default();
                    if !curve.on_curve(&global_p, &mut check_work)
                        || !curve.on_curve(&global_q, &mut check_work)
                    {
                        return Err("exact global incidence failed before screening".into());
                    }
                    totals.rational_on_curve_checks += check_work.on_curve_checks;
                    if !curve.nonsingular() {
                        totals.singular_curves += 1;
                        continue;
                    }
                    if first_nonsingular.is_none() {
                        first_nonsingular = Some(lift.clone());
                    }
                    // Dependency screen (frozen two-prime set).
                    let px = sigma * (t as i64) * (t as i64);
                    let py = (t as i64) * w;
                    let qx = tau * (u as i64) * (u as i64);
                    let qy = (u as i64) * z;
                    let dep_passed = screen_cell(
                        &curve.a,
                        &curve.b,
                        px,
                        py,
                        qx,
                        qy,
                        config.relation_bound,
                        screen,
                    )?;
                    if !dep_passed {
                        continue;
                    }
                    // Certification screen (arm B).
                    let certified =
                        cert_screen_cell(&curve.a, &curve.b, px, py, qx, qy, ell_c, cert_stats)?;
                    if dev_recheck && certified {
                        // Frozen soundness control: implication-certified
                        // dev-phase cells are independently re-certified
                        // rationally; disagreement is a hard failure.
                        // Recheck work is control-only, never charged.
                        cert_stats.dev_rational_rechecks += 1;
                        let mut recert_work = RationalWork::default();
                        let agree = curve.is_nontorsion(&global_p, &mut recert_work)?
                            && curve.is_nontorsion(&global_q, &mut recert_work)?;
                        if !agree {
                            return Err(format!(
                                "certification screen fired but rational certification rejects at p={p} t={t} u={u}"
                            ));
                        }
                        cert_stats.dev_rational_agreements += 1;
                    }
                    let deps =
                        find_dependencies(lift, config.relation_bound, &mut totals, certified)?;
                    cert_paths.resize(dependencies.len() + deps.len(), false);
                    for idx in dependencies.len()..dependencies.len() + deps.len() {
                        cert_paths[idx] = certified;
                    }
                    dependencies.extend(deps);
                }
            }
        }
        arms.push(json!({
            "signs": [sigma, tau],
            "eligible": !p_reps.is_empty() && !q_reps.is_empty(),
            "mode": "selector+cert-screen",
            "p_representatives": p_reps.iter().map(|v| v.0).collect::<Vec<_>>(),
            "q_representatives": q_reps.iter().map(|v| v.0).collect::<Vec<_>>(),
            "emitted_cells": stats.accepted_cells - before_emitted,
            "nonsingular_candidates": totals.nonsingular_candidates - before_nonsingular,
            "two_nontorsion_candidates": totals.two_nontorsion_candidates - before_two,
            "dependencies": dependencies.len() - before_deps,
            "selector_probes": stats.selector_probes - before_probes,
            "u0v0_exact_divisions": stats.u0v0_exact_divisions - before_divs,
            "verification_cells": stats.verification_cells - before_verify,
        }));
    }
    Ok((
        PairSearchOutcome {
            totals,
            arms,
            dependencies,
            first_nonsingular,
        },
        cert_paths,
    ))
}
/// Cell evaluation with the certification screen (arm B).  Mirrors
/// `cheon_selector::evaluate_cell_selector` with the certification screen
/// active: relation rows record their certification path, and the cell
/// JSON carries the screen's stats block.
pub(crate) fn evaluate_cell_cert_screen(
    input: &CheonStudyInput,
    phase: &str,
    p: u64,
    screen: &mut ScreenRuntime,
    ell_c: u64,
    cert_stats: &mut CertStats,
) -> Result<Value, String> {
    let setup = select_cell(p, input.base_size)?;
    let config = SearchConfig::from(input);
    let q = setup.r;
    let logs = (1..=setup.base.len() as u64).collect::<Vec<_>>();
    let mut geometric_points = setup.short_base.clone();
    geometric_points.push(AffinePoint::Infinity);
    let mut geometric_logs = logs.clone();
    geometric_logs.push(0);
    let line = alias_system(
        &setup.ec,
        &geometric_points,
        &geometric_logs,
        setup.base.len(),
        3,
        q,
        AliasMode::DirectEc,
        RelationSystem::new(q, setup.base.len()),
    )?;
    let conic = alias_system(
        &setup.ec,
        &geometric_points,
        &geometric_logs,
        setup.base.len(),
        6,
        q,
        AliasMode::DirectEc,
        line.system.clone().unwrap(),
    )?;
    let higher = alias_system(
        &setup.ec,
        &geometric_points,
        &geometric_logs,
        setup.base.len(),
        9,
        q,
        AliasMode::LogScreen,
        conic.system.clone().unwrap(),
    )?;
    let line_system = line.system.clone().unwrap();
    let conic_system = conic.system.clone().unwrap();
    let higher_system = higher.system.clone().unwrap();
    let direct_cost =
        line.ec_add_calls + line.rank_insert_calls + conic.ec_add_calls + conic.rank_insert_calls;
    let direct_rank = conic_system.rank();

    let mut totals = SearchTotals::default();
    let mut sel_stats = SelectorStats::default();
    let mut pair_rows = Vec::new();
    let mut recorder = RelationRecorder::new(
        q,
        setup.base.len(),
        conic_system.clone(),
        higher_system.clone(),
    );
    let mut all_global_replays = true;
    let mut first_nonsingular = None;

    for i in 0..setup.base.len() {
        for j in (i + 1)..setup.base.len() {
            let before_selector_ops = sel_stats.selector_probes + sel_stats.u0v0_exact_divisions;
            let (outcome, cert_paths) = search_pair_cert_screen(
                p,
                setup.base[i],
                setup.base[j],
                config,
                &mut sel_stats,
                cert_stats,
                screen,
                ell_c,
                phase == "development",
            )?;
            totals.add(&outcome.totals);
            if first_nonsingular.is_none() {
                first_nonsingular = outcome.first_nonsingular.clone();
            }
            let selector_pair_ops =
                sel_stats.selector_probes + sel_stats.u0v0_exact_divisions - before_selector_ops;
            pair_rows.push(json!({
                "base_positions": [i, j],
                "arms": outcome.arms,
                "dependencies": outcome.dependencies.len(),
                "charged_ops": outcome.totals.charged_ops() + selector_pair_ops,
            }));
            for (k, dependency) in outcome.dependencies.iter().enumerate() {
                all_global_replays &= dependency.global_replay;
                let path = if cert_paths.get(k).copied().unwrap_or(false) {
                    "mod_prime_mazur"
                } else {
                    "rational"
                };
                recorder.record(
                    dependency,
                    i,
                    j,
                    &setup.ec,
                    &setup.short_base,
                    q,
                    &line_system,
                    &conic_system,
                    &higher_system,
                    Some(path),
                );
            }
        }
    }
    let mut off_curve = setup.short_generator.clone();
    if let AffinePoint::Affine(x, y) = off_curve.clone() {
        off_curve = AffinePoint::Affine(x, (y + BigUint::one()) % &setup.ec.p);
    }
    let off_curve_rejected = !setup.ec.is_on_curve(&off_curve);
    let lift_cost = setup.setup_ec_ops
        + totals.charged_ops()
        + sel_stats.charged_ops()
        + recorder.source_replay_ops
        + recorder.rank_insert_ops;
    let below_direct_total = lift_cost < direct_cost;
    let below_direct_per_relation = recorder.novel_higher > 0
        && direct_rank > 0
        && (lift_cost as u128) * (direct_rank as u128)
            < (direct_cost as u128) * (recorder.novel_higher as u128);
    let valid = all_global_replays
        && recorder.all_source_replays
        && recorder.all_mutations
        && off_curve_rejected;
    let promotable =
        valid && recorder.novel_higher > 0 && below_direct_total && below_direct_per_relation;
    Ok(json!({
        "phase": phase,
        "p": p,
        "curve_order": setup.curve_order,
        "generator_order": q,
        "cofactor": setup.curve_order / q,
        "generator": [setup.generator.x, setup.generator.y],
        "base": setup.base.iter().map(|point| [point.x, point.y]).collect::<Vec<_>>(),
        "base_public_logs": logs,
        "setup_ec_ops": setup.setup_ec_ops,
        "first_nonsingular_lift": first_nonsingular.as_ref().map(|lift| lift.to_json()),
        "pairs": pair_rows,
        "search": totals.to_json(),
        "selector": {
            "representative_pairs": sel_stats.representative_pairs,
            "selector_probes": sel_stats.selector_probes,
            "u0v0_exact_divisions": sel_stats.u0v0_exact_divisions,
            "accepted_cells": sel_stats.accepted_cells,
            "zero_denominator_rep_pairs": sel_stats.zero_denominator_rep_pairs,
            "verification_cells": sel_stats.verification_cells,
            "verified": false,
        },
        "screen": {
            "primes": screen.config.primes,
            "cells_rejected": screen.stats.cells_rejected,
            "cells_passed": screen.stats.cells_passed,
        },
        "cert": cert_stats.to_json(),
        "alias_reference": {
            "line": {"multisets": line.multisets, "zero_sum_rows": line.zero_sum_rows, "rank": line_system.rank()},
            "line_conic": {"conic_multisets": conic.multisets, "conic_zero_sum_rows": conic.zero_sum_rows, "rank": direct_rank},
            "degree_through_three": {"cubic_multisets": higher.multisets, "cubic_zero_sum_rows": higher.zero_sum_rows, "rank": higher_system.rank()},
        },
        "summary": {
            "certified_global_relations": recorder.rows.len(),
            "source_nonzero_relations": recorder.source_nonzero,
            "source_line_aliases": recorder.line_aliases,
            "source_line_or_conic_aliases": recorder.conic_aliases,
            "source_degree_through_three_aliases": recorder.higher_aliases,
            "source_relation_rank": recorder.total_system.rank(),
            "rank_beyond_line_conic": recorder.novel_line_conic,
            "rank_beyond_degree_through_three": recorder.novel_higher,
            "all_global_replays": all_global_replays,
            "all_source_replays": recorder.all_source_replays,
            "coefficient_mutations_rejected": recorder.all_mutations,
            "off_curve_mutation_rejected": off_curve_rejected,
            "valid": valid,
        },
        "cost": {
            "model": "charged API operations; not wall time or field-operation counts",
            "lift_charged_ops": lift_cost,
            "selector_extra_ops": sel_stats.charged_ops(),
            "source_replay_ops": recorder.source_replay_ops,
            "rank_insert_ops": recorder.rank_insert_ops,
            "direct_line_conic_charged_ops": direct_cost,
            "direct_line_conic_rank": direct_rank,
            "below_direct_total_cost": below_direct_total,
            "below_direct_cost_per_independent_relation": below_direct_per_relation,
            "promotable": promotable,
        },
        "status": if recorder.novel_higher > 0 { "geometrically_positive" } else { "negative_bounded_zero_non_alias" },
        "relations": recorder.rows,
    }))
}

/// Coordinate-only selector target interface with the certification
/// screen (arm B).  Same contract as the frozen selector interface: the
/// solver receives only `p` and the coordinates of `G` and `Q`; a
/// candidate is returned only after `[x]G=Q`.
pub(crate) fn solve_coordinate_only_selector_cert(
    p: u64,
    generator_xy: [u64; 2],
    target_xy: [u64; 2],
    base_size: usize,
    t_max: u64,
    representatives_per_point: usize,
    ordinate_shift: i64,
    relation_bound: i64,
    screen: &mut ScreenRuntime,
    ell_c: u64,
    cert_stats: &mut CertStats,
) -> Result<Value, String> {
    let generator = SourcePoint {
        x: generator_xy[0],
        y: generator_xy[1],
    };
    let target = SourcePoint {
        x: target_xy[0],
        y: target_xy[1],
    };
    let setup = setup_for_generator(p, generator, base_size)?;
    if !setup.ec.is_on_curve(&to_short(p, target)) {
        return Err("target is not on the source curve".into());
    }
    let config = SearchConfig {
        t_max,
        representatives: representatives_per_point,
        shift: ordinate_shift,
        relation_bound,
    };
    let mut totals = SearchTotals::default();
    let mut sel_stats = SelectorStats::default();
    let mut relations_seen = 0usize;
    let mut target_source_ops = 0u64;
    for (index, base_point) in setup.base.iter().enumerate() {
        let (outcome, _cert_paths) = search_pair_cert_screen(
            p,
            target,
            *base_point,
            config,
            &mut sel_stats,
            cert_stats,
            screen,
            ell_c,
            false,
        )?;
        totals.add(&outcome.totals);
        for dependency in outcome.dependencies {
            relations_seen += 1;
            let short_target = to_short(p, target);
            let source = source_sum(
                &setup.ec,
                &[dependency.a, dependency.b],
                &[short_target, setup.short_base[index].clone()],
            );
            target_source_ops += source.mul_calls + source.add_calls + source.neg_calls;
            if source.point != AffinePoint::Infinity {
                continue;
            }
            let scalars = [BigInt::from(dependency.a), BigInt::from(dependency.b)];
            let known_multipliers: [Option<BigInt>; 2] = [None, Some(BigInt::from(index + 1))];
            let Some(candidate_big) = recover_shifted_source_discrete_log(
                &scalars,
                &known_multipliers,
                &BigInt::zero(),
                &BigInt::from(setup.r),
            )?
            else {
                continue;
            };
            let candidate = candidate_big
                .to_u64()
                .ok_or("recovered target residue does not fit u64")?;
            target_source_ops += 1;
            if setup
                .ec
                .mul(&setup.short_generator, &BigUint::from(candidate))
                == to_short(p, target)
            {
                return Ok(json!({
                    "recovered": true,
                    "candidate": candidate,
                    "coordinate_verified": true,
                    "relations_seen": relations_seen,
                    "target_source_ops": target_source_ops,
                    "charged_ops": setup.setup_ec_ops + totals.charged_ops() + sel_stats.charged_ops() + target_source_ops,
                }));
            }
        }
    }
    Ok(json!({
        "recovered": false,
        "candidate": null,
        "coordinate_verified": false,
        "relations_seen": relations_seen,
        "target_source_ops": target_source_ops,
        "charged_ops": setup.setup_ec_ops + totals.charged_ops() + sel_stats.charged_ops() + target_source_ops,
    }))
}

/// Selector target control with the certification screen (arm B).
pub(crate) fn evaluate_targets_selector_cert(
    input: &CheonStudyInput,
    phase: &str,
    p: u64,
    screen: &mut ScreenRuntime,
    ell_c: u64,
    cert_stats: &mut CertStats,
) -> Result<Value, String> {
    let setup = select_cell(p, input.base_size)?;
    let mut rows = Vec::new();
    for d in 1..setup.r {
        let target_short = setup.ec.mul(&setup.short_generator, &BigUint::from(d));
        let target = from_short(p, &target_short)?;
        let answer = solve_coordinate_only_selector_cert(
            p,
            [setup.generator.x, setup.generator.y],
            [target.x, target.y],
            input.base_size,
            input.t_max,
            input.t_representatives_per_point,
            input.ordinate_shift,
            input.relation_coefficient_bound,
            screen,
            ell_c,
            cert_stats,
        )?;
        let recovered = answer["recovered"].as_bool() == Some(true);
        let candidate = answer["candidate"].as_u64();
        rows.push(json!({
            "evaluator_scalar": d,
            "target": [target.x, target.y],
            "recovered": recovered,
            "returned_candidate": candidate,
            "coordinate_verified": answer["coordinate_verified"],
            "correct": recovered && candidate == Some(d),
            "relations_seen": answer["relations_seen"],
            "target_source_ops": answer["target_source_ops"],
            "charged_ops": answer["charged_ops"],
        }));
    }
    let recovered = rows
        .iter()
        .filter(|row| row["correct"].as_bool() == Some(true))
        .count();
    Ok(json!({
        "phase": phase,
        "p": p,
        "generator_order": setup.r,
        "targets": rows.len(),
        "recovered": recovered,
        "all_recovered": recovered == rows.len(),
        "all_returned_candidates_correct": rows.iter().all(|row| {
            row["recovered"].as_bool() != Some(true) || row["correct"].as_bool() == Some(true)
        }),
        "rows": rows,
    }))
}

/// Input for the certification-screen study.
#[derive(Deserialize)]
struct CertScreenInput {
    #[serde(flatten)]
    study: CheonStudyInput,
    #[serde(rename = "dependency_screen_primes_arm_a")]
    dep_screen_primes_a: Vec<u64>,
    #[serde(rename = "dependency_screen_primes_arm_c")]
    dep_screen_primes_c: Vec<u64>,
    #[serde(rename = "certification_screen_prime")]
    cert_prime: u64,
}

/// Execute the frozen certification-screen study and write its canonical
/// pretty JSON.  Arms A/B/C run on every prime, paired on identical
/// inputs; the validation script compares arm A against the frozen
/// tail-screen reference.
pub fn run_cert_screen_study(input_path: &str, output_path: &str) -> Result<(), Box<dyn Error>> {
    let input: CertScreenInput = serde_json::from_slice(&fs::read(input_path)?)?;
    let study = &input.study;
    if study.base_size != 6
        || study.t_max != 64
        || study.t_representatives_per_point != 4
        || study.ordinate_shift != 8
        || study.relation_coefficient_bound != 8
    {
        return Err("frozen certification-screen parameters changed".into());
    }
    for &ell in input
        .dep_screen_primes_a
        .iter()
        .chain(input.dep_screen_primes_c.iter())
    {
        if ell < 3
            || ell.is_multiple_of(2)
            || !crate::cryptanalysis::residual_walk::is_prime_u64(ell)
        {
            return Err("dependency screen primes must be odd primes".into());
        }
    }
    if input.cert_prime < 3
        || input.cert_prime.is_multiple_of(2)
        || !crate::cryptanalysis::residual_walk::is_prime_u64(input.cert_prime)
    {
        return Err("certification prime must be an odd prime".into());
    }

    let mut per_prime_rows = Vec::new();
    let mut target_rows = Vec::new();

    for (phase, primes) in [
        ("development", &study.development_primes),
        ("held_out", &study.held_out_primes),
    ] {
        for &p in primes {
            // Arm A: the frozen tail-screen configuration.
            let mut rt_a = ScreenRuntime::new(input.dep_screen_primes_a.clone());
            let (cell_a, _) = evaluate_cell_selector(study, phase, p, false, Some(&mut rt_a))?;
            // Arm C: third dependency prime.
            let mut rt_c = ScreenRuntime::new(input.dep_screen_primes_c.clone());
            let (cell_c, _) = evaluate_cell_selector(study, phase, p, false, Some(&mut rt_c))?;
            // Arm B: certification screen on top of arm A's screen set.
            let mut rt_b = ScreenRuntime::new(input.dep_screen_primes_a.clone());
            let mut cert_stats = CertStats::default();
            let cell_b = evaluate_cell_cert_screen(
                study,
                phase,
                p,
                &mut rt_b,
                input.cert_prime,
                &mut cert_stats,
            )?;

            // Hard controls: identical ordered relation rows across arms.
            // Arm B's rows carry the extra `certification_path` field the
            // frozen schema does not; comparisons strip it (the field is
            // provenance, not mathematics).
            let strip_paths = |cell: &Value| -> Vec<Value> {
                cell["relations"]
                    .as_array()
                    .cloned()
                    .unwrap_or_default()
                    .into_iter()
                    .map(|row| {
                        let mut row = row;
                        if let Some(obj) = row.as_object_mut() {
                            obj.remove("certification_path");
                        }
                        row
                    })
                    .collect()
            };
            let relations_identical = strip_paths(&cell_a) == strip_paths(&cell_b)
                && strip_paths(&cell_a) == strip_paths(&cell_c);
            let summary_identical = {
                let fields = [
                    "certified_global_relations",
                    "source_relation_rank",
                    "rank_beyond_line_conic",
                    "rank_beyond_degree_through_three",
                    "all_global_replays",
                    "all_source_replays",
                    "coefficient_mutations_rejected",
                    "valid",
                ];
                fields.iter().all(|f| {
                    cell_a["summary"][f] == cell_b["summary"][f]
                        && cell_a["summary"][f] == cell_c["summary"][f]
                })
            };
            if !(relations_identical && summary_identical) {
                return Err(format!(
                    "certification-screen arms disagree at p={p} (relations={relations_identical}, summary={summary_identical})"
                )
                .into());
            }
            for (name, cell) in [("A", &cell_a), ("B", &cell_b), ("C", &cell_c)] {
                if cell["summary"]["valid"].as_bool() != Some(true) {
                    return Err(format!("arm {name} has a failed control at p={p}").into());
                }
            }
            if phase == "development"
                && cert_stats.dev_rational_rechecks != cert_stats.dev_rational_agreements
            {
                return Err(
                    format!("dev-phase rational re-certification disagrees at p={p}").into(),
                );
            }

            // Targets on arms A and B (P5).
            let mut rt_a_t = ScreenRuntime::new(input.dep_screen_primes_a.clone());
            let targets_a = evaluate_targets_selector(study, phase, p, Some(&mut rt_a_t))?;
            let mut rt_b_t = ScreenRuntime::new(input.dep_screen_primes_a.clone());
            let mut cert_stats_t = CertStats::default();
            let targets_b = evaluate_targets_selector_cert(
                study,
                phase,
                p,
                &mut rt_b_t,
                input.cert_prime,
                &mut cert_stats_t,
            )?;
            let targets_identical = compare_targets(&targets_a, &targets_b);
            if !targets_identical {
                return Err(format!("target recovery sets differ between arms at p={p}").into());
            }
            if targets_a["all_returned_candidates_correct"].as_bool() != Some(true)
                || targets_b["all_returned_candidates_correct"].as_bool() != Some(true)
            {
                return Err(format!("an invalid target candidate at p={p}").into());
            }
            target_rows.push(json!({
                "phase": phase,
                "p": p,
                "arm_a": targets_a,
                "arm_b": targets_b,
                "identical": targets_identical,
            }));

            per_prime_rows.push(json!({
                "phase": phase,
                "p": p,
                "relations_identical_across_arms": relations_identical,
                "summary_identical_across_arms": summary_identical,
                // Full relation rows for independent validation: arm A
                // verbatim (frozen continuity), arms B and C with the
                // provenance-only `certification_path` field stripped.
                "arm_a_relations": cell_a["relations"],
                "arm_b_relations_stripped": strip_paths(&cell_b),
                "arm_c_relations_stripped": strip_paths(&cell_c),
                "arm_a": {
                    "relations": cell_a["summary"]["certified_global_relations"],
                    "non_alias_rank": cell_a["summary"]["rank_beyond_degree_through_three"],
                    "tail_rational_ops": tail_ops(&cell_a["search"]),
                    "screen_rejections": rt_a.stats.cells_rejected,
                    "screen_passed": rt_a.stats.cells_passed,
                },
                "arm_b": {
                    "relations": cell_b["summary"]["certified_global_relations"],
                    "non_alias_rank": cell_b["summary"]["rank_beyond_degree_through_three"],
                    "tail_rational_ops": tail_ops(&cell_b["search"]),
                    "cert": cert_stats.to_json(),
                },
                "arm_c": {
                    "relations": cell_c["summary"]["certified_global_relations"],
                    "non_alias_rank": cell_c["summary"]["rank_beyond_degree_through_three"],
                    "tail_rational_ops": tail_ops(&cell_c["search"]),
                    "screen_rejections": rt_c.stats.cells_rejected,
                    "screen_passed": rt_c.stats.cells_passed,
                },
            }));
        }
    }

    // Verdicts.
    let p1_arms = per_prime_rows.iter().all(|row| {
        row["relations_identical_across_arms"].as_bool() == Some(true)
            && row["summary_identical_across_arms"].as_bool() == Some(true)
    });
    // P2: firing rate >= 90% on every prime with dependency-screen passes.
    let p2_fires = per_prime_rows.iter().all(|row| {
        let screened = row["arm_b"]["cert"]["cells_screened"].as_u64().unwrap_or(0);
        let fires = row["arm_b"]["cert"]["fires"].as_u64().unwrap_or(0);
        screened == 0 || fires * 10 >= screened * 9
    });
    // P3: tail strictly reduced where the screen fired; equal otherwise.
    let p3_tail = per_prime_rows.iter().all(|row| {
        let fires = row["arm_b"]["cert"]["fires"].as_u64().unwrap_or(0);
        let tail_a = row["arm_a"]["tail_rational_ops"].as_u64().unwrap_or(0);
        let tail_b = row["arm_b"]["tail_rational_ops"].as_u64().unwrap_or(0);
        if fires > 0 {
            tail_b < tail_a
        } else {
            tail_b == tail_a
        }
    });
    // P4: arm C rejection >= arm A everywhere, and >= 60% at p=103.
    let p4_third = per_prime_rows.iter().all(|row| {
        let rej_a = row["arm_a"]["screen_rejections"].as_u64().unwrap_or(0);
        let pass_a = row["arm_a"]["screen_passed"].as_u64().unwrap_or(0);
        let rej_c = row["arm_c"]["screen_rejections"].as_u64().unwrap_or(0);
        let pass_c = row["arm_c"]["screen_passed"].as_u64().unwrap_or(0);
        let screened_a = rej_a + pass_a;
        let screened_c = rej_c + pass_c;
        if screened_a == 0 || screened_c == 0 {
            return rej_c >= rej_a;
        }
        rej_c * screened_a >= rej_a * screened_c
    }) && per_prime_rows.iter().any(|row| {
        row["p"].as_u64() == Some(103) && {
            let rej_c = row["arm_c"]["screen_rejections"].as_u64().unwrap_or(0);
            let pass_c = row["arm_c"]["screen_passed"].as_u64().unwrap_or(0);
            let screened = rej_c + pass_c;
            screened > 0 && rej_c * 10 >= screened * 6
        }
    });
    let p5_targets = target_rows
        .iter()
        .all(|row| row["identical"].as_bool() == Some(true));
    let all_valid = per_prime_rows
        .iter()
        .all(|row| row["relations_identical_across_arms"].as_bool() == Some(true));

    let report = json!({
        "schema": "cheon-cert-screen.compact-evidence/v1",
        "study_id": study.study_id,
        "source_curve": "y^2=x(x^2-x+16)",
        "dep_screen_primes_arm_a": input.dep_screen_primes_a,
        "dep_screen_primes_arm_c": input.dep_screen_primes_c,
        "cert_prime": input.cert_prime,
        "summary": {
            "P1_arms_identical_holds": p1_arms,
            "P1_frozen_continuity": "delegated to the committed validation script against the frozen tail-screen reference",
            "P2_cert_screen_fires_holds": p2_fires,
            "P3_tail_reduction_holds": p3_tail,
            "P4_third_prime_holds": p4_third,
            "P5_targets_identical_holds": p5_targets,
            "all_valid": all_valid,
            "primes": per_prime_rows.len(),
        },
        "per_prime": per_prime_rows,
        "target_controls": target_rows,
        "scope": "Deterministic certification-screen successor to the tail screen; the screen changes certification cost, never relation output; not an asymptotic or deployed-target claim.",
        "standing": "[pcc:unverified]",
    });
    let mut bytes = serde_json::to_vec_pretty(&report)?;
    bytes.push(b'\n');
    fs::write(output_path, bytes)?;
    if !p1_arms || !p5_targets || !all_valid {
        return Err("an arm-disagreement, target or control failure".into());
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Brute-force oracle: does any Mazur order annihilate the reduced
    /// point?  Independent of `cert_screen_mazur` (recomputed from
    /// `mod_add` with an explicit loop over the order list).
    fn brute_force_annihilates(
        a_mod: u64,
        b_mod: u64,
        pt: (u64, u64),
        ell: u64,
        orders: &[u64],
    ) -> bool {
        let mut arith = ScreenStats::default();
        let mut acc = Some(pt);
        for k in 2..=12u64 {
            acc = mod_add(acc, Some(pt), a_mod, b_mod, ell, &mut arith).unwrap();
            if orders.contains(&k) && acc.is_none() {
                return true;
            }
        }
        false
    }

    /// Table mapping each residue to a square root (some `y` with
    /// `y*y % ell == v`), so point search is O(ell) not O(ell^2).
    fn residue_table(ell: u64) -> Vec<Option<u64>> {
        let mut table = vec![None; ell as usize];
        for y in 0..ell {
            let v = (y * y % ell) as usize;
            if table[v].is_none() {
                table[v] = Some(y);
            }
        }
        table
    }

    /// Find an affine point on `Y^2 = X^3 + a*X^2 + b*X` mod `ell` with
    /// the given exact order, scanning x upward.
    fn find_point_of_order(a_mod: u64, b_mod: u64, ell: u64, want: u64) -> Option<(u64, u64)> {
        let table = residue_table(ell);
        let mut arith = ScreenStats::default();
        for x in 1..ell {
            let rhs = (x * x % ell * x + a_mod * x % ell * x + b_mod * x) % ell;
            let Some(y) = table[rhs as usize] else {
                continue;
            };
            let pt = (x, y);
            // Compute the exact order by iteration (capped at 2*want).
            // Invariant: acc is [k]P at the start of iteration k, so the
            // first identity at iteration k has order k+1.
            let mut acc = Some(pt);
            let mut ord = 0u64;
            for k in 1..=2 * want {
                acc = mod_add(acc, Some(pt), a_mod, b_mod, ell, &mut arith).unwrap();
                if acc.is_none() {
                    ord = k + 1;
                    break;
                }
            }
            if ord == want {
                return Some(pt);
            }
        }
        None
    }

    #[test]
    fn two_torsion_reduction_is_inconclusive() {
        // (0,0) lies on every curve of the form Y^2 = X(X^2+aX+b) and is
        // 2-torsion, so the screen must not fire for any Q.
        let a = BigInt::from(7);
        let b = BigInt::from(13);
        let mut stats = CertStats::default();
        let fired = cert_screen_cell(&a, &b, 0, 0, 1, 1, 1009, &mut stats).unwrap();
        assert!(!fired, "(0,0) is 2-torsion: the screen must not fire");
        assert_eq!(stats.inconclusive, 1);
        assert_eq!(stats.fires, 0);
        assert!(stats.mod_add_calls > 0);
    }

    #[test]
    fn bad_reduction_is_a_skip() {
        // b = 1009 makes the reduction mod 1009 singular: skip, no fire.
        let a = BigInt::from(7);
        let b = BigInt::from(1009);
        let mut stats = CertStats::default();
        let fired = cert_screen_cell(&a, &b, 1, 1, 1, 1, 1009, &mut stats).unwrap();
        assert!(!fired);
        assert_eq!(stats.skips, 1);
        assert_eq!(stats.inconclusive, 0);
        assert_eq!(stats.mod_add_calls, 0, "a skip runs no additions");
    }

    #[test]
    fn screen_agrees_with_brute_force_on_fixtures() {
        // Good-reduction fixtures over ell = 1009, checked against the
        // brute-force oracle for both a generic point and a 2-torsion one.
        let ell = 1009u64;
        for (a_mod, b_mod) in [(1u64, 1u64), (2, 3), (5, 11)] {
            let a = BigInt::from(a_mod);
            let b = BigInt::from(b_mod);
            // Generic point: first affine point found by scanning.
            let table = residue_table(ell);
            let mut generic = None;
            'outer: for x in 1..ell {
                let rhs = (x * x % ell * x + a_mod * x % ell * x + b_mod * x) % ell;
                if let Some(y) = table[rhs as usize] {
                    generic = Some((x, y));
                    break 'outer;
                }
            }
            let (gx, gy) = generic.unwrap();
            let mut stats = CertStats::default();
            let fired = cert_screen_cell(
                &a, &b, gx as i64, gy as i64, gx as i64, gy as i64, ell, &mut stats,
            )
            .unwrap();
            let oracle = brute_force_annihilates(a_mod, b_mod, (gx, gy), ell, &MAZUR_ORDERS);
            assert_eq!(
                fired, !oracle,
                "screen/oracle disagreement at a={a_mod} b={b_mod}"
            );
            if fired {
                assert_eq!(stats.fires, 1);
            } else {
                assert_eq!(stats.inconclusive, 1);
            }
        }
    }

    #[test]
    fn order_list_mutation_changes_the_fired_set() {
        // A point of exact order 12 mod 1009: the frozen list (which
        // contains 12) leaves it inconclusive; the mutated list without 12
        // fires.  The firing set must change.
        let ell = 1009u64;
        let mut found = None;
        for (a_mod, b_mod) in [
            (1u64, 1u64),
            (1, 2),
            (2, 1),
            (1, 3),
            (3, 1),
            (2, 3),
            (3, 2),
            (1, 5),
            (5, 1),
            (2, 5),
            (5, 2),
            (1, 7),
            (7, 1),
            (3, 5),
            (5, 3),
            (1, 6),
            (6, 1),
            (4, 1),
            (1, 4),
            (2, 2),
        ] {
            if let Some(pt) = find_point_of_order(a_mod, b_mod, ell, 12) {
                found = Some((a_mod, b_mod, pt));
                break;
            }
        }
        let (a_mod, b_mod, pt) = found.expect("no order-12 point across the fixture curves");
        let mut arith = ScreenStats::default();
        let full = cert_screen_mazur(a_mod, b_mod, pt, pt, ell, &mut arith, &MAZUR_ORDERS).unwrap();
        assert!(!full, "order 12 is a Mazur order: must not fire");
        let mutated: [u64; 9] = [2, 3, 4, 5, 6, 7, 8, 9, 10];
        let mut arith2 = ScreenStats::default();
        let without12 =
            cert_screen_mazur(a_mod, b_mod, pt, pt, ell, &mut arith2, &mutated).unwrap();
        assert!(
            without12,
            "dropping order 12 from the list must change the verdict"
        );
        assert_ne!(full, without12);
    }

    #[test]
    fn small_run_continuity_p43() {
        // Full pipeline at p=43, bound 8: the certification-screen arm and
        // the frozen selector arm must produce identical relation rows
        // (after stripping the provenance-only `certification_path` field),
        // the screen must fire somewhere, and the dev-phase rational
        // re-certification control must agree on every recheck.
        let input = CheonStudyInput {
            study_id: "CHEON-CERT-SCREEN-TEST".into(),
            development_primes: vec![43],
            held_out_primes: Vec::new(),
            base_size: 6,
            t_max: 64,
            t_representatives_per_point: 4,
            ordinate_shift: 8,
            relation_coefficient_bound: 8,
        };
        let mut rt_a = ScreenRuntime::new(vec![1009, 1013]);
        let (cell_a, _) =
            evaluate_cell_selector(&input, "development", 43, false, Some(&mut rt_a)).unwrap();
        let mut rt_b = ScreenRuntime::new(vec![1009, 1013]);
        let mut cert_stats = CertStats::default();
        let cell_b =
            evaluate_cell_cert_screen(&input, "development", 43, &mut rt_b, 1009, &mut cert_stats)
                .unwrap();
        assert_eq!(cell_a["summary"]["valid"], json!(true));
        assert_eq!(cell_b["summary"]["valid"], json!(true));
        let strip = |cell: &Value| -> Vec<Value> {
            cell["relations"]
                .as_array()
                .cloned()
                .unwrap_or_default()
                .into_iter()
                .map(|row| {
                    let mut row = row;
                    if let Some(obj) = row.as_object_mut() {
                        obj.remove("certification_path");
                    }
                    row
                })
                .collect()
        };
        assert_eq!(
            strip(&cell_a),
            strip(&cell_b),
            "relation rows must be identical"
        );
        let rows_a = cell_a["relations"].as_array().unwrap().len();
        assert!(
            rows_a > 0,
            "p=43 must yield relations for the control to bite"
        );
        assert!(
            cert_stats.fires > 0,
            "the screen must fire somewhere at p=43"
        );
        assert!(cert_stats.dev_rational_rechecks > 0);
        assert_eq!(
            cert_stats.dev_rational_rechecks, cert_stats.dev_rational_agreements,
            "every implication-certified cell must survive rational re-certification"
        );
    }
}
